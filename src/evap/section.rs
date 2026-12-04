//! EVAP 5.0 heat-exchange section model: series resistances, ε-NTU
//! effectiveness, two-phase section and quality iteration.

use crate::evap::refrig::{jung_didion_mf, msh_dp};

/// Single precision (REAL*4) constant converted to f64.
const fn f32c(x: f32) -> f64 {
    x as f64
}
use crate::evap::table::Table;

/// Air state as seen by a section.
#[derive(Clone, Copy, Debug)]
pub struct AirSection {
    /// Inlet temperature (K).
    pub t: f64,
    /// Air mass flow rate of the section (kg/s).
    pub m_dot: f64,
    /// Specific heat (kJ/kg K).
    pub cp: f64,
    /// Effective air-side heat transfer coefficient, based on the total area
    /// (kW/m² K).
    pub h: f64,
    /// Air-side area of the section (m²).
    pub area: f64,
}

/// Geometry of a section.
#[derive(Clone, Copy, Debug)]
pub struct SectionGeom {
    /// Refrigerant-side area (m²).
    pub area_ref: f64,
    /// Wall area at the mean diameter (m²).
    pub area_wall: f64,
    /// Wall conductance (kW/m² K).
    pub h_wall: f64,
    /// Section length (m).
    pub length: f64,
    /// Inside diameter (m).
    pub d: f64,
    /// EVAP tube type.
    pub tube_type: i32,
    /// Microfin height (m), type 3 branch.
    pub mf_height: f64,
    /// Microfin angle/characteristic, type 3 branch.
    pub mf_angle: f64,
    /// Refrigerant coefficient multiplier (`.DAT`, default 1).
    pub h_ref_mult: f64,
    /// Boiling correlation: 1 = Jung, 2 = Thome.
    pub htc: i32,
    /// Fraction of the tube length handled by the section.
    pub frac: f64,
    /// Row condensate/frost film conductance (kW/m² K),
    /// set before each section.
    /// 1e30 for a dry row.
    pub h_film: f64,
}

/// Result of a two-phase section.
#[derive(Clone, Copy, Debug)]
pub struct SectionResult {
    /// Heat exchanged (kW).
    pub q: f64,
    /// Refrigerant outlet enthalpy (kJ/kg).
    pub h_out: f64,
    /// Outlet quality.
    pub x_out: f64,
    /// Saturation temperature (K).
    pub t_sat: f64,
    /// Total pressure drop (kPa).
    pub dp: f64,
    /// Mean refrigerant coefficient (kW/m² K).
    pub h_ref: f64,
    /// Overall conductance (kW/K).
    pub ua: f64,
    /// Conductance without the final air resistance.
    pub ua4: f64,
    /// Refrigerant + wall conductance (2nd output of the series UA,
    /// summed over the tube).
    pub ua2: f64,
    /// Number of iterations.
    pub n_iter: usize,
}

/// UA of a section from the series resistances.
/// Exact port of EVAP: five UAs obtained from series resistances.
///
/// `area1` is the reference area; the outputs are `[UA1, UA2, UA3,
/// UA4, UA5]` in the order of parameters 11 to 15 of the original function.
/// `h6`, `h9` and `h10` are the film/fouling conductances (1e11 in
/// EVAP, hence negligible).
#[allow(clippy::too_many_arguments)]
pub fn ua_series(
    area1: f64,
    area2: f64,
    area3: f64,
    area4: f64,
    h5: f64,
    h6: f64,
    h7: f64,
    h8: f64,
    h9: f64,
    h10: f64,
) -> [f64; 5] {
    let t3 = area1 / (h5 * area2) + area1 / (area2 * h6);
    let t4 = t3 + area1 / (area3 * h7);
    let t2 = area1 / (area4 * h8) + t4;
    let ua2 = area1 / t4;
    let t4b = t2 + 1.0 / h9;
    [
        area1 / t3,
        ua2,
        area1 / t2,
        area1 / t4b,
        area1 / (t4b + 1.0 / h10),
    ]
}

/// Film conductance (kW/m² K) measured on EVAP, used for the superheated
/// sections and the series UA.
/// `FILM=<value>` allows testing another value.
pub fn h_film() -> f64 {
    crate::knob_var!("FILM")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(25.733006966110825)
}

fn section_ua_values(air: &AirSection, geom: &SectionGeom, h_ref: f64) -> [f64; 5] {
    // Same split as EVAP: reference, film, wall, air.
    // EVAP mapping of the series UA:
    // A1 = air, A2 = refrigerant, A3 = wall, A4 = refrigerant,
    // h5 = h_ref, h7 = wall, h9 = film, h10 = effective air, output 5.
    let h_film = geom.h_film;
    ua_series(
        air.area,
        geom.area_ref,
        geom.area_wall,
        geom.area_ref,
        h_ref * geom.h_ref_mult,
        1.0e11,
        geom.h_wall,
        1.0e5,
        h_film,
        air.h,
    )
}

fn section_ua(air: &AirSection, geom: &SectionGeom, h_ref: f64) -> f64 {
    section_ua_values(air, geom, h_ref)[4]
}

fn section_ua4(air: &AirSection, geom: &SectionGeom, h_ref: f64) -> f64 {
    section_ua_values(air, geom, h_ref)[3]
}

/// ε-NTU effectiveness, EVAP type 1: refrigerant at constant
/// temperature, air at finite capacity.
fn epsilon_type1(ua: f64, c_air: f64) -> f64 {
    let ntu = ua / c_air;
    1.0 - (-ntu).exp()
}

/// Two-phase section (streamlined version).
///
/// `h_in` in kJ/kg, `x_in` inlet quality, `p` pressure (kPa),
/// `mdot` refrigerant flow rate (kg/s).
#[allow(clippy::too_many_arguments)]
fn two_phase_core(
    table: &Table,
    p: f64,
    h_in: f64,
    x_in: f64,
    mdot: f64,
    air: &AirSection,
    geom: &SectionGeom,
) -> Result<SectionResult, String> {
    let c_air = air.m_dot * air.cp;
    let t_sat = table
        .bblpth(p, true)
        .map_err(|e| format!("BBLPTH: {}", e.0))?
        .t;

    // First estimate: outlet quality 0.02 ahead.
    let mut x_out = (x_in + 0.02).min(0.999);
    let mut h_out = h_in;
    let mut q = 0.0;
    let mut h_ref = 0.0;
    let mut ua = 0.0;
    let mut eps_bar = 0.0;
    let mut n_iter = 0;

    for i in 1..=30 {
        n_iter = i;
        let (hr, _xtt) = if geom.htc == 2 {
            crate::evap::thome::thome(
                table,
                p,
                x_in,
                x_out,
                mdot,
                geom.d,
                geom.length,
                geom.tube_type,
            )?
        } else {
            jung_didion_mf(
                table,
                p,
                x_in,
                x_out,
                mdot,
                geom.d,
                geom.length,
                geom.tube_type,
                geom.mf_height,
                geom.mf_angle,
            )?
        };
        if !hr.is_finite() {
            return Err(format!(
                "h_ref NaN: x_in={x_in:.5} x_out={x_out:.5} h_in={h_in:.2} mdot={mdot:.5}"
            ));
        }
        h_ref = hr;
        ua = section_ua(air, geom, h_ref);
        let eps = epsilon_type1(ua, c_air);

        // EVAP averages ε from the 6th iteration: ε̄ = (ε + (i-5)ε̄)/(i-4).
        let eps_used = if i < 6 {
            eps
        } else {
            (eps + (i as f64 - 5.0) * eps_bar) / (i as f64 - 4.0)
        };
        eps_bar = eps_used;

        let t_cold = t_sat.min(air.t);
        q = eps_used * c_air * (air.t - t_cold);
        let h_new = h_in + q / mdot;
        if !q.is_finite() || !h_new.is_finite() {
            return Err(format!(
                "q/h NaN: q={q} ua={ua} c_air={c_air} eps={eps_used} tsat={t_sat} tair={} h_in={h_in}",
                air.t
            ));
        }

        let f = table
            .ph_flash(p, h_new * table.mm, table.pc)
            .map_err(|e| format!("PHFLSH 2ph(h={h_new:.1},p={p:.1}): {}", e.0))?;
        let x_new = f.q.clamp(0.0, 0.999);
        let dh = (h_new - h_out).abs();
        h_out = h_new;
        x_out = x_new;
        if dh < 0.002 && i > 1 {
            break;
        }
    }

    let g = mdot / (0.25 * std::f64::consts::PI * geom.d * geom.d);
    let dp_f = msh_dp(
        table,
        p,
        t_sat,
        x_in,
        x_out,
        g,
        geom.d,
        geom.length,
        geom.tube_type,
    )?;
    // Acceleration is added by the coil solver, as EVAP does
    // after the two-phase section.
    let ua4 = section_ua4(air, geom, h_ref);
    let ua2 = section_ua_values(air, geom, h_ref)[1];
    Ok(SectionResult {
        q,
        h_out,
        x_out,
        t_sat,
        dp: dp_f,
        h_ref,
        ua,
        ua4,
        ua2,
        n_iter,
    })
}

/// Two-phase section. The EVAP split at x = 0.8 is not
/// enabled: the version tested with a geometric subdivision degraded Q.
/// The function remains the single entry point to allow this later port.
#[allow(clippy::too_many_arguments)]
pub fn two_phase(
    table: &Table,
    p: f64,
    h_in: f64,
    x_in: f64,
    mdot: f64,
    air: &AirSection,
    geom: &SectionGeom,
) -> Result<SectionResult, String> {
    // In EVAP the two sub-section fractions weight the UA, they do not
    // add two independent ε-NTU balances. The section Q is that of the
    // single-section model: on the reference section, it is 0.069 kW
    // versus 0.068 kW in EVAP.
    // Adding two sub-sections gave 0.111 kW, too high.
    two_phase_core(table, p, h_in, x_in, mdot, air, geom)
}

/// Inputs of [`two_phase_evap`].
#[derive(Clone, Copy, Debug)]
pub struct EvapSectionIn {
    /// Inlet pressure (kPa).
    pub p_in: f64,
    /// Estimated outlet pressure (kPa): P_in + ΔP of the tube at the
    /// previous pass / n_sections.
    pub p_out_est: f64,
    /// Inlet enthalpy (kJ/kg).
    pub h_in: f64,
    /// Refrigerant inlet temperature (K).
    pub t_in: f64,
    /// Inlet quality.
    pub x_in: f64,
    /// Refrigerant flow rate of the circuit (kg/s).
    pub mdot: f64,
    /// Tube air temperature (K), constant over all its sections.
    pub t_air: f64,
    /// Air specific heat (kJ/kg K).
    pub cp_air: f64,
    /// Air flow rate of the **tube** (kg/s).
    pub m_air: f64,
    /// Effective air-side coefficient (kW/m² K) and air area of the **tube**.
    pub h_air: f64,
    pub a_air: f64,
    /// Fraction of the tube available to the section.
    pub frac: f64,
    /// Pressure drop multiplier.
    pub dp_mult: f64,
}

/// Output of [`two_phase_evap`].
#[derive(Clone, Copy, Debug)]
pub struct EvapSectionOut {
    pub r: SectionResult,
    /// Fraction of the tube actually handled as two-phase.
    pub frac_used: f64,
    /// Refrigerant outlet temperature (K).
    pub t_out: f64,
}

/// Evaporator two-phase section.
///
/// Branch A (x ≤ 0.8): ε-NTU iteration over the section (ε averaged from
/// the 16th iteration); if the quality exceeds 0.8, the section is cut at
/// x = 0.8 and the rest is handled by branch B.
/// Branch B (x > 0.8): h_ref interpolated linearly between Jung at x = 0.8
/// and the vapor coefficient at x = 1; ε averaged from
/// the 6th iteration; if the vapor becomes saturated, the dryout
/// fraction is computed and the remainder of the section is returned to
/// the caller (superheat). `geom` describes the **whole tube** (areas,
/// length L, row film).
/// Whether the dryout enthalpy comes from the equation of state
/// (REFPROP ENTHAL in EVAP), only ported for R32. `DRYOUT_H_TABLE=1`
/// forces the table value.
fn eos_dryout(table: &Table) -> bool {
    table.fluid.eq_ignore_ascii_case("R32") && !crate::knob_set!("DRYOUT_H_TABLE")
}

/// Saturated vapor enthalpy (kJ/kg) used at dryout by EVAP's two-phase
/// section: the equation of state at the dew point (T, ρ_v) of the table. The EOS value
/// differs from the table h_g by a few 1e-3 kJ/kg, enough to put the
/// state after the section pressure drop on the superheated side of the
/// table (T well above T_dew, DOE 194).
fn h_dew_dryout(table: &Table, dew: &crate::evap::table::SatP) -> f64 {
    if eos_dryout(table) {
        crate::evap::eos::h_tr(dew.t, 1.0 / dew.vv) / table.mm
    } else {
        dew.h / table.mm
    }
}

pub fn two_phase_evap(
    table: &Table,
    inp: &EvapSectionIn,
    geom: &SectionGeom,
) -> Result<EvapSectionOut, String> {
    let mm = table.mm;
    let pc = table.pc;
    let x08 = 0.8;
    let mdot = inp.mdot;
    let g = mdot / (f32c(std::f32::consts::FRAC_PI_4) * geom.d * geom.d);
    let p_avg = 0.5 * (inp.p_in + inp.p_out_est);
    let p_out = inp.p_out_est;
    let frac = inp.frac;
    let ua_tube = |h_ref: f64| -> [f64; 5] {
        ua_series(
            inp.a_air,
            geom.area_ref,
            geom.area_wall,
            geom.area_ref,
            h_ref * geom.h_ref_mult,
            1.0e11,
            geom.h_wall,
            1.0e5,
            geom.h_film,
            inp.h_air,
        )
    };
    // Thome flux: heat of the previous iteration (kW) over the area of the
    // whole tube (EVAP: q=0.952 kW/m² for a 0.222 m section). Deriving it
    // from Δx·h_fg instead gives the same value except at the iteration
    // that follows the forcing of x_out to 0.8 (section crossing x = 0.8):
    // Δx = 0.02 there, and h_ref was 18 % low on DOE 283 (section Q −4 %).
    // `THOME_DX_FLUX=1` restores it.
    let thome_dx = crate::knob_set!("THOME_DX_FLUX");
    let a_tube = std::f64::consts::PI * geom.d * geom.length.max(1.0e-12);
    let h_2ph = |xa: f64, xb: f64, len: f64, q_prev: f64| -> Result<f64, String> {
        let (h, _) = if geom.htc == 2 {
            if thome_dx {
                crate::evap::thome::thome(
                    table, p_avg, xa, xb, mdot, geom.d, geom.length, geom.tube_type,
                )?
            } else {
                crate::evap::thome::thome_flux(
                    table,
                    p_avg,
                    0.5 * (xa + xb),
                    mdot,
                    geom.d,
                    q_prev / a_tube,
                    geom.tube_type,
                )?
            }
        } else {
            jung_didion_mf(
                table,
                p_avg,
                xa,
                xb,
                mdot,
                geom.d,
                len,
                geom.tube_type,
                geom.mf_height,
                geom.mf_angle,
            )?
        };
        Ok(h)
    };
    let flash = |h_kj: f64| {
        table
            .ph_flash(p_out, h_kj * mm, pc)
            .map_err(|e| format!("PHFLSH 4cfea0 (h={h_kj:.2}, p={p_out:.2}): {}", e.0))
    };
    let pq = |p: f64, x: f64| {
        table
            .pq_flash(p, x, pc)
            .map_err(|e| format!("PQFLSH 4cfea0 (x={x:.4}, p={p:.2}): {}", e.0))
    };
    // Fraction of a section needed to exchange q_need, inverse of
    // ε-NTU type 2 (C_air < C_ref) with the UA of the whole section.
    let frac_for = |q_need: f64, q: f64, t_in: f64, t_end: f64, dh: f64, ua: f64, c_air: f64| {
        if (t_end - t_in).abs() <= 0.1 {
            q_need / q
        } else {
            let c_ref = mdot * (dh / (t_end - t_in)).abs();
            let a = 1.0 - q_need / ((inp.t_air - t_in) * c_ref);
            -(a.ln()) / ((1.0 - (-ua / c_air).exp()) * c_air / c_ref)
        }
    };

    let x_first = inp.x_in;
    let mut xin = inp.x_in;
    let mut hin = inp.h_in;
    let mut tin = inp.t_in;
    let mut h_out = inp.h_in;
    let mut t_out;
    let mut x_out = inp.x_in;
    let mut x_end;
    let mut f_a = 0.0;
    let mut f_b = 0.0;
    let mut q_a = 0.0;
    let mut q_b = 0.0;
    let mut ua_a = [0.0; 5];
    let mut ua_b = [0.0; 5];
    let mut h_ref_last = 0.0;
    let mut n_iter = 0;
    let mut h_prev = 0.0;
    let mut go_b = xin > x08;
    if go_b {
        f_b = frac;
    }

    if !go_b {
        // ---------------- Branch A ----------------
        let len = geom.length * frac;
        let c_air = inp.m_air * frac * inp.cp_air;
        x_out = xin + f32c(0.02);
        let s = pq(p_out, x_out)?;
        h_out = s.h / mm;
        t_out = s.t;
        let mut q = (s.hv - s.hl) * f32c(0.02) * mdot / mm;
        let mut eps_avg = 0.0;
        for i in 1..=30 {
            n_iter = i;
            let h = h_2ph(xin, x_out, len, q)?;
            h_ref_last = h;
            ua_a = ua_tube(h);
            let ua = ua_a[4] * frac;
            let (eps, cmin) = if (t_out - tin).abs() <= 0.1 {
                (1.0 - (-ua / c_air).exp(), c_air)
            } else {
                let cpe = ((h_out - hin) / (t_out - tin)).abs();
                epsilon_type2(ua, c_air, cpe * mdot)
            };
            eps_avg = if i < 16 {
                eps
            } else {
                (eps + (i as f64 - 5.0) * eps_avg) / (i as f64 - 4.0)
            };
            q = eps_avg * cmin * (inp.t_air - t_out.min(tin));
            h_out = q / mdot + hin;
            let f = flash(h_out)?;
            if crate::knob_set!("SEC_TRACE") {
                eprintln!("secA i={i} h={h:.5} ua={ua:.6} eps={eps:.6} eps_avg={eps_avg:.6} cmin={cmin:.6} t_out_prev={t_out:.4} tin={tin:.4} q={q:.6} h_out={h_out:.4} xq={:.5} t={:.4}", f.q, f.t);
            }
            t_out = f.t;
            let xq = f.q;
            if i == 1 {
                if xq <= x08 {
                    x_out = xq;
                } else {
                    x_out = (xin + f32c(0.02)).max(x08);
                    let s8 = pq(p_out, x08)?;
                    h_out = s8.h / mm;
                    t_out = s8.t;
                }
                h_prev = h_out;
                continue;
            }
            x_out = xq;
            if x08 < xq {
                let s8 = pq(p_out, x08)?;
                let h08 = s8.h / mm;
                let t08 = s8.t;
                if (h_out - h08).abs() >= 0.002 {
                    let q1 = (mdot * (h08 - hin)).max(0.0);
                    let fr = if (t_out - tin).abs() <= 0.1 || (tin - t08).abs() <= 0.001 {
                        q1 / q
                    } else {
                        frac_for(q1, q, tin, t08, h08 - hin, ua, c_air)
                    };
                    if crate::knob_set!("SEC_TRACE") {
                        eprintln!("secA split i={i} q={q:.6} q1={q1:.6} fr={fr:.5} hin={hin:.4} h08={h08:.4} tin={tin:.4} t08={t08:.4} t_out={t_out:.4} ua={ua:.6} c_air={c_air:.6}");
                    }
                    if fr <= 1.0 {
                        f_a = fr * frac;
                        q_a = q1;
                        f_b = frac - f_a;
                        hin = h08;
                        tin = t08;
                        xin = x08;
                        go_b = true;
                        break;
                    }
                }
            }
            f_a = frac;
            q_a = q;
            if (h_out - h_prev).abs() < 0.002 {
                break;
            }
            h_prev = h_out;
        }
        if !go_b {
            f_a = frac;
            q_a = q;
            f_b = 0.0;
        }
    }

    x_end = x_out;
    if go_b && f_b > 0.0 {
        // ---------------- Branch B ----------------
        let len_b = geom.length * f_b;
        let c_air_b = inp.m_air * f_b * inp.cp_air;
        let s = pq(p_out, x_out.min(1.0))?;
        // Initial heat (0.02 h_fg ṁ): Thome flux of the first evaluation,
        // then the heat of the previous iteration.
        let mut q = f32c(0.02) * (s.hv - s.hl) * mdot / mm;
        let dew = table
            .bblpth(p_avg, false)
            .map_err(|e| format!("BBLPTH 4cfea0: {}", e.0))?;
        let cp_v = if table.fluid.eq_ignore_ascii_case("R32") {
            crate::evap::eos::cvcp(dew.t, 1.0 / dew.vv).1 / mm
        } else {
            table
                .cp_sat(p_avg, true)
                .ok_or_else(|| format!("vapor CP out of table ({})", table.fluid))?
        };
        let (mu_v, k_v) = table
            .trnprp(dew.t, p_avg, pc, true)
            .map_err(|e| format!("TRNPRP vapeur 4cfea0: {}", e.0))?;
        let h_vap = crate::evap::refrig::h_single_mf(
            mu_v,
            cp_v,
            k_v,
            mdot,
            geom.d,
            geom.length,
            geom.tube_type,
            geom.mf_height,
            geom.mf_angle,
        ) * crate::knob_var!("HVAP_MULT")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or(1.0);
        x_out = (xin + f32c(0.02)).min(1.0);
        t_out = (dew.t - tin) * (x_out - xin) / (1.0 - xin) + tin;
        let mut flag_cp = false;
        let mut flag_dry = false;
        let mut cp_e = cp_v;
        let mut eps_avg = 0.0;
        for i in 1..=25 {
            n_iter += 1;
            // As in EVAP, the first iteration does
            // not compute any exchange (h_out = h_in) but sets x_out from the
            // flash of h_in before the first real evaluation.
            if i == 1 {
                h_out = hin;
                let f0 = flash(hin)?;
                t_out = f0.t;
                x_out = f0.q.min(1.0);
                h_prev = hin;
                continue;
            }
            let mut dx = x_out - xin;
            if dx < f32c(1.0e-4) {
                dx = 0.0;
            }
            let xavg = 0.5 * (xin + x_out);
            let h = if geom.htc == 2 {
                // Thome correlation (htc option 2): Thome at x̄ below 0.98
                // (f32 constant); above, Thome at min(x_in, 0.98)
                // interpolated linearly toward h_vap at x = 1, the microfin
                // factor being applied after the interpolation. Without the
                // interpolation, the dryout fraction was 0.144 instead of
                // 0.209 (DOE 283). `THOME_NO_DRY_INTERP=1` restores it.
                if thome_dx || crate::knob_set!("THOME_NO_DRY_INTERP") || xavg < f32c(0.98) {
                    h_2ph(xavg - 0.5 * dx, xavg + 0.5 * dx, len_b, q)?
                } else {
                    let x_t = xin.min(0.98);
                    let (h_t, _) = crate::evap::thome::thome_flux(
                        table, p_avg, x_t, mdot, geom.d, q / a_tube, 1,
                    )?;
                    let mut h = h_t - (xavg - x_t) * (h_t - h_vap) / (1.0 - x_t);
                    if geom.tube_type == 2 {
                        h *= crate::evap::thome::microfin_factor(g);
                    }
                    h
                }
            } else {
                let h08 = h_2ph(x08 - 0.5 * dx, x08 + 0.5 * dx, len_b, q)?;
                h08 - (xavg - x08) * (h08 - h_vap) / (1.0 - x08)
            };
            h_ref_last = h;
            ua_b = ua_tube(h);
            let ua = ua_b[4] * f_b;
            let type2 = if i < 2 || (t_out - tin).abs() <= 0.1 {
                flag_cp
            } else {
                if !flag_cp || i < 6 {
                    flag_cp = true;
                    let cpe = ((h_out - hin) / (t_out - tin)).abs();
                    // Safety check: if h_out == hin and t_out == tin (0/0),
                    // do not propagate NaN (a converged section would require
                    // a PHFLSH). Stay in type 1 for this iteration.
                    if cpe.is_finite() && cpe > 0.0 {
                        cp_e = cpe;
                    } else {
                        flag_cp = false;
                    }
                }
                flag_cp
            };
            let eps = if type2 {
                epsilon_type2(ua, c_air_b, cp_e * mdot).0
            } else {
                1.0 - (-ua / c_air_b).exp()
            };
            eps_avg = if i < 6 {
                eps
            } else {
                (eps + (i as f64 - 5.0) * eps_avg) / (i as f64 - 4.0)
            };
            q = c_air_b * eps_avg * (inp.t_air - t_out.min(tin));
            h_out = q / mdot + hin;
            let f = flash(h_out)?;
            t_out = f.t;
            // EVAP (4cfea0) stores the RAW quality at the first crossing
            // of 0.998 (F9AF0, no clamp to 1.0) and only snaps at the second
            // consecutive crossing. Clamping to 1.0 on the first pass
            // collapses h toward h_vap (Jung), makes Q drop again and pins the tube
            // at x=0.998 (case 200/43: +0.4 kPa). We only bound to 1.0.
            let xq = if f.q.is_finite() { f.q.min(1.0) } else { 1.0 };
            if xq <= 0.998 {
                x_out = xq;
            } else if flag_dry {
                let dew_o = table
                    .bblpth(p_out, false)
                    .map_err(|e| format!("BBLPTH 4cfea0: {}", e.0))?;
                let h_g = h_dew_dryout(table, &dew_o);
                let q_need = mdot * (h_g - hin);
                let fr = frac_for(q_need, q, tin, dew_o.t, h_g - hin, ua, c_air_b).clamp(0.0, 1.0);
                f_b *= fr;
                h_out = h_g;
                x_out = 1.0;
                x_end = 1.0;
                q_b = q_need;
                break;
            } else {
                flag_dry = true;
                x_out = xq;
            }
            let dh = h_prev - h_out;
            if crate::knob_set!("SEC_TRACE") {
                eprintln!("secB i={i} xin={xin:.5} x_out={x_out:.5} xq={:.5} h_out={h_out:.4} dh={dh:.5} flag_dry={flag_dry} q={q:.6}", f.q);
            }
            let t_dew_o = table
                .bblpth(p_out, false)
                .map_err(|e| format!("BBLPTH 4cfea0: {}", e.0))?
                .t;
            t_out = t_out.min(t_dew_o);
            q_b = q;
            if i > 1 && dh.abs() < 0.002 {
                break;
            }
            h_prev = h_out;
        }
        if x_end < 1.0 {
            x_end = x_out;
        }
    }

    // End: weighted UAs, MSH pressure drop over the handled length.
    let mut ua_w = [0.0; 5];
    for k in 0..5 {
        ua_w[k] = ua_a[k] * f_a + ua_b[k] * f_b;
    }
    let f_used = f_a + f_b;
    let len = geom.length * f_used;
    let x_avg = 0.5 * (x_first + x_end);
    let t_dp = pq(p_avg, x_avg.min(1.0))?.t;
    let dp = msh_dp(
        table,
        p_avg,
        t_dp,
        x_first,
        x_end,
        g,
        geom.d,
        len,
        geom.tube_type,
    )? * inp.dp_mult;
    let p_new = inp.p_in - dp;
    // Dryout: the EVAP iteration concludes on fractions
    // (wet/dry lengths) and sets x = 1 exactly; the re-flash at the
    // pressure after friction can fall back to 0.9999 (h_out slightly below
    // hg), which would make the next bend take the two-phase branch
    // (+1.9 kPa on case 226) instead of the single-phase branch
    // (x > 0.99999). We set h_out to hg(p_new), as the dryout
    // completion (flag_dry) already does at the section pressure.
    let (h_out, x_fin, t_fin) = if x_out >= 1.0 {
        let dew = table
            .bblpth(p_new, false)
            .map_err(|e| format!("BBLPTH fin 4cfea0: {}", e.0))?;
        // EVAP ends the two-phase section with a (P_new, h_out) flash and
        // the caller starts the superheated
        // remainder of the tube at that temperature. Just above the dew
        // line, the table interpolation gives a temperature well above
        // T_dew (DOE 194: h_g(P) − h_g(P_new) = 0,003 kJ/kg → 286,352 K
        // for T_dew 284,719 K in EVAP). We keep x = 1 and h_g(P_new)
        // (case 226) but take that temperature when the state is
        // superheated. `DRYOUT_T_DEW=1` restores T_dew.
        let t = if crate::knob_set!("DRYOUT_T_DEW") {
            dew.t
        } else {
                match table.ph_flash(p_new, h_out * mm, pc) {
                Ok(f) if f.q >= 1.0 && f.t.is_finite() => f.t,
                _ => dew.t,
            }
        };
        // h_out: EVAP keeps the dryout enthalpy (h_g at the section
        // pressure, from the equation of state for R32); the table h_g at
        // P_new is kept for the other fluids (no EOS ported).
        let h_keep = if eos_dryout(table) { h_out } else { dew.h / mm };
        (h_keep, 1.0, t)
    } else {
        let f = table
            .ph_flash(p_new, h_out * mm, pc)
            .map_err(|e| format!("PHFLSH fin 4cfea0: {}", e.0))?;
        (h_out, f.q.min(1.0), f.t)
    };
    let t_sat = table
        .bblpth(p_new, true)
        .map(|s| s.t)
        .unwrap_or(t_fin);
    Ok(EvapSectionOut {
        r: SectionResult {
            q: q_a + q_b,
            h_out,
            x_out: x_fin,
            t_sat,
            dp,
            h_ref: h_ref_last,
            ua: ua_w[4],
            ua4: ua_w[3],
            ua2: ua_w[1],
            n_iter,
        },
        frac_used: f_used,
        t_out: t_fin,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evap::table::Table;

    #[test]
    fn two_phase_reference_section() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let air = AirSection {
            t: 289.8999969482421,
            m_dot: 0.04438860343580334 / 4.0,
            cp: 1.0128547213586012,
            h: 0.053405008589548025,
            area: 0.7650755639271011 / 4.0,
        };
        let geom = SectionGeom {
            area_ref: 0.03325061757087707 / 4.0,
            area_wall: 0.03457008652210235 / 4.0,
            h_wall: 1102.857142857144,
            length: 0.3,
            d: 0.00882,
            tube_type: 1,
            mf_height: 0.0,
            mf_angle: 0.0,
            h_ref_mult: 1.0,
            htc: 1,
            frac: 0.25,
            h_film: crate::evap::section::h_film(),
        };
        let r = two_phase(
            &tb,
            1226.6468590504442,
            149.4264724306418,
            0.19999999999999996,
            0.01728888888888889,
            &air,
            &geom,
        )
        .expect("section");
        eprintln!(
            "Q={:.6} (attendu 0.017729) h_out={:.3} (150.452) x_out={:.6} (0.203502) dp={:.6} (0.248596) UA={:.6} (0.007466)",
            r.q, r.h_out, r.x_out, r.dp, r.ua
        );
        assert!((r.q - 0.0177479).abs() / 0.0177479 < 0.05);
        assert!((r.h_out - 150.4530).abs() < 1.0);
        assert!((r.x_out - 0.203541).abs() < 1e-3);
        assert!((r.dp - 0.248596).abs() / 0.248596 < 1e-4);
    }

    #[test]
    fn epsilon_types_match_evap() {
        // Type 1 : 1 − e^(−NTU), Cmin = C_air.
        let (e1, c1) = epsilon_evap(1, 2.0, 5.0, 1.0e30);
        assert!((e1 - (1.0 - (-0.4_f64).exp())).abs() < 1e-15);
        assert!((c1 - 5.0).abs() < 1e-15);

        // Type 2: cross-flow, one fluid mixed.
        let (e2, c2) = epsilon_evap(2, 2.0, 5.0, 10.0);
        let ntu: f64 = 2.0 / 5.0;
        let cr: f64 = 5.0 / 10.0;
        let want2 = (1.0 - (-cr * (1.0 - (-ntu).exp())).exp()) / cr;
        assert!((e2 - want2).abs() < 1e-15);
        assert!((c2 - 5.0).abs() < 1e-15);

        // Type 3: two unmixed fluids.
        let (e3, c3) = epsilon_evap(3, 2.0, 5.0, 10.0);
        let want3 = 1.0
            / (1.0 / (1.0 - (-ntu).exp()) + cr / (1.0 - (-ntu * cr).exp()) - 1.0 / ntu);
        assert!((e3 - want3).abs() < 1e-15);
        assert!((c3 - 5.0).abs() < 1e-15);
    }
}

/// EVAP ε-NTU type 3 (cross-flow, two unmixed
/// fluids, Bowman et al. form):
///
/// ```text
/// ε = 1 / (1/(1−e^(−NTU)) + Cr/(1−e^(−NTU·Cr)) − 1/NTU)
/// ```
fn epsilon_type3(ua: f64, c_air: f64, c_ref: f64) -> (f64, f64) {
    let c_min = c_air.min(c_ref);
    let c_max = c_air.max(c_ref);
    let ntu = ua / c_min;
    let cr = c_min / c_max;
    let eps = 1.0
        / (1.0 / (1.0 - (-ntu).exp()) + cr / (1.0 - (-ntu * cr).exp()) - 1.0 / ntu);
    (eps, c_min)
}

/// EVAP ε-NTU dispatch: type 1, 2 or 3.
#[allow(dead_code)]
fn epsilon_evap(kind: i32, ua: f64, c_air: f64, c_ref: f64) -> (f64, f64) {
    match kind {
        2 => epsilon_type2(ua, c_air, c_ref),
        3 => epsilon_type3(ua, c_air, c_ref),
        _ => (epsilon_type1(ua, c_air), c_air),
    }
}

/// EVAP ε-NTU type 2 (cross-flow, one fluid mixed).
fn epsilon_type2(ua: f64, c_air: f64, c_ref: f64) -> (f64, f64) {
    let ntu = ua / c_air.min(c_ref);
    if c_air < c_ref {
        let cr = c_air / c_ref;
        let eps = (1.0 - (-cr * (1.0 - (-ntu).exp())).exp()) / cr;
        (eps, c_air)
    } else {
        let cr = c_ref / c_air;
        let eps = 1.0 - (-(1.0 / cr) * (1.0 - (-cr * ntu).exp())).exp();
        (eps, c_ref)
    }
}

fn cp_at(table: &Table, p: f64, t: f64) -> Result<(f64, f64, f64), String> {
    // Near saturation, TPFLSH may reject the point (two-phase dome).
    // We then fall back to the saturated vapor state.
    let (t_use, v) = match table.tp_flash(t, p, table.pc) {
        Ok(f) => (t, f.v),
        Err(_) => {
            let sat = table
                .bblpth(p, false)
                .map_err(|e| format!("BBLPTH: {}", e.0))?;
            (sat.t, sat.vv)
        }
    };
    let cp = if table.fluid.eq_ignore_ascii_case("R32") {
        crate::evap::eos::cvcp(t_use, 1.0 / v).1 / table.mm
    } else {
        table
            .cp(p, t_use, true)
            .or_else(|| table.cp_sat(p, true))
            .ok_or_else(|| format!("CP hors table ({})", table.fluid))?
    };
    let (mu, k) = table
        .trnprp(t_use, p, table.pc, true)
        .map_err(|e| format!("TRNPRP: {}", e.0))?;
    Ok((cp, mu, k))
}

/// Superheated section.
///
/// `h_in` in kJ/kg, `p` in kPa, `mdot` in kg/s. `h_film` is the film
/// conductance (kW/m² K); use a large value if the surface is dry.
#[allow(clippy::too_many_arguments)]
pub fn supht(
    table: &Table,
    p: f64,
    h_in: f64,
    t_in: f64,
    _x_in: f64,
    mdot: f64,
    air: &AirSection,
    geom: &SectionGeom,
    h_film: f64,
) -> Result<SectionResult, String> {
    let sat = table
        .bblpth(p, false)
        .map_err(|e| format!("BBLPTH: {}", e.0))?;
    let t_sat = sat.t;

    let t_min = t_sat + 0.05;
    let mut t_out = (t_in + 1.0).max(t_min);
    let mut h_out = h_in;
    let mut q = 0.0;
    let mut h_ref = 0.0;
    let mut ua = 0.0;
    let mut ua2_s = 0.0;
    let mut ua4_s = 0.0;
    let mut n_iter = 0;
    let mut cp_prev = 0.0;
    let mut h_prev = h_in;
    // Mean viscosity of the last iteration and vapor volume of the last
    // (P, h_out) flash: the inputs of EVAP's superheated pressure drop.
    let mut mu_dp = f64::NAN;
    let mut vv_dp = f64::NAN;

    for iter in 1..=400 {
        n_iter = iter;
        let nsub = (2.0 * (t_in - t_out).abs()) as usize;
        let nsub = nsub.max(4);
        let d_t = (t_in - t_out) / nsub as f64;

        let t_in_c = t_in.max(t_min);
        let (cp0, mu0, k0) = cp_at(table, p, t_in_c)?;
        let (mut cp_sum, mut mu_sum, mut k_sum) = (cp0, mu0, k0);
        let mut n = 1usize;
        for i in 1..=nsub {
            let t_i = (t_in - d_t * i as f64).max(t_min);
            let (cp_i, mu_i, k_i) = cp_at(table, p, t_i)?;
            if cp_i > 0.0 {
                cp_sum += cp_i;
                n += 1;
            }
            mu_sum += mu_i;
            k_sum += k_i;
        }
        let cp_avg = cp_sum / n as f64;
        let mu_avg = mu_sum / (nsub + 1) as f64;
        mu_dp = mu_avg;
        let k_avg = k_sum / (nsub + 1) as f64;
        let cp_use = if iter < 11 {
            cp_avg
        } else {
            ((iter - 10) as f64 * cp_prev + cp_avg) / (iter - 9) as f64
        };
        cp_prev = cp_use;

        h_ref = crate::evap::refrig::h_single_mf(
            mu_avg,
            cp_use,
            k_avg,
            mdot,
            geom.d,
            geom.length / geom.frac.max(1.0e-12),
            geom.tube_type,
            geom.mf_height,
            geom.mf_angle,
        );

        // EVAP computes the series UA with the row film here too, like the
        // other sections.
        let v = ua_series(
            air.area,
            geom.area_ref,
            geom.area_wall,
            geom.area_ref,
            h_ref * geom.h_ref_mult,
            1.0e11,
            geom.h_wall,
            1.0e5,
            h_film,
            air.h,
        );
        ua = v[4];
        ua2_s = v[1];
        ua4_s = v[3];

        let c_air = air.m_dot * air.cp;
        let c_ref = cp_use * mdot;
        let (eps, cmin) = epsilon_type2(ua, c_air, c_ref);
        q = (air.t - t_in) * cmin * eps;
        let h_new = h_in + q / mdot;

        h_out = h_new;
        let f = table
            .ph_flash(p, h_out * table.mm, table.pc)
            .map_err(|e| format!("PHFLSH(h={h_out:.1},p={p:.1}): {}", e.0))?;
        t_out = f.t;
        vv_dp = f.vv;
        let dh = (h_new - h_prev).abs();
        h_prev = h_new;
        if dh < 0.002 {
            break;
        }
    }

    let g = mdot / (0.25 * std::f64::consts::PI * geom.d * geom.d);
    // EVAP evaluates the superheated pressure drop with the mean viscosity
    // of the last iteration and the vapor volume returned by the (P, h_out)
    // flash, not the state at T_out: checked on DOE 246 (30 sections,
    // 0,0697-0,4601 kPa) to 1e-6. The volume at T_out gave a
    // pressure drop up to 7 % too high in long superheated circuits.
    // `SUPHT_DP_TOUT=1` restores the former evaluation.
    let (mu, v_out) = if crate::knob_set!("SUPHT_DP_TOUT") || !(mu_dp.is_finite() && vv_dp.is_finite() && vv_dp > 0.0) {
        let (_, mu, _) = cp_at(table, p, t_out)?;
        let v = match table.tp_flash(t_out, p, table.pc) {
            Ok(f) => f.v,
            Err(_) => table
                .bblpth(p, false)
                .map(|s| s.vv)
                .map_err(|e| format!("BBLPTH: {}", e.0))?,
        };
        (mu, v)
    } else {
        (mu_dp, vv_dp)
    };
    let re = g * geom.d / mu;
    let fric = 0.079 * re.powf(-0.25);
    let rho = table.mm / v_out;
    let dp = 4.0 * fric * geom.length * g * g / (2.0 * rho * geom.d) / 1000.0
        * crate::evap::refrig::single_phase_groove_mult(geom.d, geom.tube_type);

    if crate::knob_set!("SUPHT_TRACE") {
        eprintln!("supht p={p:.3} h_in={h_in:.3} t_in={t_in:.3} t_out={t_out:.3} mu={mu:.4e} rho={rho:.4} g={g:.3} len={:.4} dp={dp:.5} mdot={mdot:.6}", geom.length);
    }
    Ok(SectionResult {
        q,
        h_out,
        x_out: 1.0,
        t_sat,
        dp,
        h_ref,
        ua,
        ua4: ua4_s,
        ua2: ua2_s,
        n_iter,
    })
}

/// Single-phase section (superheated or liquid).
///
/// The refrigerant coefficient is computed with Dittus-Boelter using the
/// fluid properties at the mean temperature.
#[allow(clippy::too_many_arguments)]
pub fn single_phase(
    table: &Table,
    p: f64,
    h_in: f64,
    mdot: f64,
    air: &AirSection,
    geom: &SectionGeom,
    vapor: bool,
) -> Result<SectionResult, String> {
    let f = table
        .ph_flash(p, h_in * table.mm, table.pc)
        .map_err(|e| format!("PHFLSH: {}", e.0))?;
    // EVAP evaluates μ, k and cp at the SATURATED state of the phase, not
    // at the actual temperature of the
    // subcooled liquid; only the inlet temperature (Q = ε·C·(T_air − T_in))
    // comes from the actual state.
    let sat = table
        .bblpth(p, !vapor)
        .map_err(|e| format!("BBLPTH single_phase: {}", e.0))?;
    let t_props = if crate::knob_set!("SP_ACTUAL_T") { f.t } else { sat.t };
    let (mu, k) = table
        .trnprp(t_props, p, table.pc, vapor)
        .map_err(|e| format!("TRNPRP: {}", e.0))?;
    let cp = if table.fluid.eq_ignore_ascii_case("R32") {
        crate::evap::eos::cvcp(t_props, if vapor { 1.0 / sat.vv } else { 1.0 / sat.vl }).1 / table.mm
    } else {
        table
            .cp(p, f.t, vapor)
            .or_else(|| table.cp_sat(p, vapor))
            .ok_or_else(|| format!("CP hors table ({})", table.fluid))?
    };
    let h_ref = crate::evap::refrig::h_single_mf(
        mu,
        cp,
        k,
        mdot,
        geom.d,
        geom.length / geom.frac.max(1.0e-12),
        geom.tube_type,
        geom.mf_height,
        geom.mf_angle,
    );
    let ua = section_ua(air, geom, h_ref);
    let ua4 = section_ua4(air, geom, h_ref);
    let ua2 = section_ua_values(air, geom, h_ref)[1];
    let c_air = air.m_dot * air.cp;
    let eps = epsilon_type1(ua, c_air);
    let q = eps * c_air * (air.t - f.t);
    let h_out = h_in + q / mdot;
    let dp = {
        let g = mdot / (0.25 * std::f64::consts::PI * geom.d * geom.d);
        let re = g * geom.d / mu;
        // 2·f·G²·L/(ρ·d), Fanning f, no laminar branch.
        let fric = 0.079 * re.powf(-0.25);
        let v = if vapor { f.vv } else { f.vl };
        let rho = table.mm / v;
        4.0 * fric * geom.length / geom.d * g * g / (2.0 * rho) / 1000.0
            * crate::evap::refrig::single_phase_groove_mult(geom.d, geom.tube_type)
    };
    Ok(SectionResult {
        q,
        h_out,
        x_out: if vapor { 1.0 } else { 0.0 },
        t_sat: f.t,
        dp,
        h_ref,
        ua,
        ua4,
        ua2,
        n_iter: 1,
    })
}

#[cfg(test)]
mod ua_series_tests {
    use super::ua_series;

    #[test]
    fn series_ua_unit_case() {
        let ua = ua_series(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);
        for (got, want) in ua.iter().zip([0.5, 1.0 / 3.0, 0.25, 0.2, 1.0 / 6.0]) {
            assert!((got - want).abs() < 1e-15, "got {got}, want {want}");
        }
    }
}
