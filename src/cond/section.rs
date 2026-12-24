//! Refrigerant sections of a condenser tube.
//!
//! Sign convention: `q` is the heat rejected by the refrigerant (kW,
//! positive in a condenser), as in EVAP-COND. Enthalpies are mass enthalpies
//! (kJ/kg), pressures in kPa, temperatures in K.

use crate::evap::geom::CoilGeometry;
use crate::evap::refrig::{h_single_mf, msh_dp, msh_dp_phases, single_phase_groove_mult};
use crate::evap::section::{cp_at, gen_eos, ua_series};
use crate::evap::table::Table;

/// REAL*4 constant widened to REAL*8, as in EVAP-COND.
const fn f32c(x: f32) -> f64 {
    x as f64
}

/// π/4 as stored by EVAP-COND (REAL*4).
const PI_4: f64 = 0.7853981852531433;
/// π as stored by EVAP-COND (REAL*4).
const PI32: f64 = 3.1415927410125732;

/// Fin-to-tube contact conductance (kW/m² K).
///
/// Empirical correlation in inch units: fins per inch, outside diameter
/// and fin thickness; the result in Btu/(h ft² °F) is converted to SI
/// and divided by 0.625.
pub fn contact_conductance(d_out: f64, fin_pitch: f64, fin_thick: f64) -> f64 {
    let inch = f32c(0.0254);
    let fpi = 1.0 / (fin_pitch / inch);
    let a = (f32c(0.009) * fpi * f32c(44.2) / (d_out / inch)).powf(0.75);
    let b = (fin_thick / inch * fpi).powf(1.25);
    let hc = (f32c(2.889) * a * b + f32c(6.902)).exp() * 0.005678263;
    1.0 / ((10.0 / hc) * 0.0625)
}

/// Tube geometry and options of the condenser sections (whole tube).
#[derive(Clone, Copy, Debug)]
pub struct CondGeom {
    /// Inside diameter (m).
    pub d: f64,
    /// Tube length (m).
    pub length: f64,
    /// Refrigerant-side area (m²), π·L·Di.
    pub a_ref: f64,
    /// Wall area at the mean diameter (m²).
    pub a_wall: f64,
    /// Bare outside area between fins (m²).
    pub a_bare: f64,
    /// Total air-side area (m²).
    pub a_air: f64,
    /// Wall conductance 2k/(Do − Di) (kW/m² K).
    pub h_wall: f64,
    /// Fin-to-tube contact conductance (kW/m² K).
    pub h_contact: f64,
    pub tube_type: i32,
    pub mf_height: f64,
    pub mf_angle: f64,
    /// Refrigerant heat transfer multiplier (`.dat`).
    pub h_ref_mult: f64,
    /// Refrigerant pressure drop multiplier (`.dat`).
    pub dp_mult: f64,
    /// Condensation correlation: 1 Travis, 2 Shah, 3 Hajal/Thome/Cavallini.
    pub corr: i32,
}

impl CondGeom {
    /// Areas of the coil solver set-up.
    pub fn new(geo: &CoilGeometry, corr: i32) -> Self {
        let a_ref = PI32 * geo.length * geo.d_in;
        let a_out = PI32 * geo.d_out * geo.length;
        let a_wall = (a_ref + a_out) * 0.5;
        let a_bare = (geo.fin_pitch - geo.fin_thick) * a_out / geo.fin_pitch;
        // Fin area: both faces of each fin, Pt·Pl minus the tube hole.
        let a_fin = 2.0 * (geo.pt * geo.pl - PI_4 * geo.d_out * geo.d_out) * geo.length
            / geo.fin_pitch;
        CondGeom {
            d: geo.d_in,
            length: geo.length,
            a_ref,
            a_wall,
            a_bare,
            a_air: a_bare + a_fin,
            h_wall: 2.0 * geo.tube_k / (geo.d_out - geo.d_in),
            h_contact: contact_conductance(geo.d_out, geo.fin_pitch, geo.fin_thick),
            tube_type: geo.tube_type,
            mf_height: geo.microfin_height,
            mf_angle: geo.microfin_angle,
            h_ref_mult: geo.h_ref_mult,
            dp_mult: geo.dp_ref_mult,
            corr,
        }
    }

    /// Overall conductance of a fraction `f` of the tube (kW/K),
    /// as the coil solver computes it.
    pub fn ua(&self, f: f64, h_ref: f64, h_air: f64) -> f64 {
        ua_series(
            self.a_air * f,
            self.a_ref * f,
            self.a_wall * f,
            self.a_bare * f,
            h_ref,
            1.0e10,
            self.h_wall,
            self.h_contact,
            1.0e10,
            h_air,
        )[4]
    }

    fn mass_flux(&self, mdot: f64) -> f64 {
        mdot / (PI_4 * self.d * self.d)
    }
}

/// Air seen by a tube.
#[derive(Clone, Copy, Debug)]
pub struct CondAir {
    /// Inlet air temperature (K).
    pub t: f64,
    /// Air heat capacity (kJ/kg K).
    pub cp: f64,
    /// Air mass flow through the whole tube (kg/s).
    pub m: f64,
    /// Effective air-side coefficient on the total air area (kW/m² K).
    pub h: f64,
}

/// Inlet state of a section.
#[derive(Clone, Copy, Debug)]
pub struct SectionIn {
    pub p_in: f64,
    /// Inlet enthalpy (kJ/kg).
    pub h_in: f64,
    pub t_in: f64,
    pub x_in: f64,
    /// Refrigerant flow (kg/s).
    pub mdot: f64,
    /// Outlet pressure estimate (previous pass).
    pub p_out_est: f64,
    /// Outlet temperature estimate.
    pub t_out_est: f64,
    /// Outlet quality estimate (condensing section): x_in − Δx of the
    /// tube on the previous pass / n. EVAP-COND hands it to the friction of a
    /// section whose enthalpy iteration does not converge.
    pub x_out_est: f64,
    /// Fraction of the tube carried by the section (areas, length).
    pub frac_sec: f64,
    /// Fraction of the tube air flow seen by the section.
    pub frac_air: f64,
    /// Inner section of a tube (not its first): EVAP-COND hands the MSH
    /// friction the **molar** inlet quality of the (P, h) flash there, the
    /// mass one at the tube inlet.
    pub inner: bool,
}

/// Outlet of a section.
#[derive(Clone, Copy, Debug, Default)]
pub struct SectionOut {
    /// Heat rejected (kW).
    pub q: f64,
    pub p_out: f64,
    /// Outlet enthalpy (kJ/kg).
    pub h_out: f64,
    pub t_out: f64,
    pub x_out: f64,
    /// Fraction of `frac_sec` actually used (< 1 when the section
    /// reaches the dew point or the bubble point).
    pub frac_used: f64,
    /// Friction pressure drop, multiplier applied (kPa).
    pub dp: f64,
    pub h_ref: f64,
    pub ua: f64,
}

/// ε-NTU effectiveness: returns (C_min, ε).
///
/// Type 1: refrigerant at constant temperature. Type 2: cross-flow, one
/// stream mixed. Type 3: cross-flow, both streams mixed.
pub fn effectiveness(kind: i32, cp_ref: f64, cp_air: f64, mdot: f64, m_air: f64, ua: f64) -> (f64, f64) {
    let c_air = cp_air * m_air;
    let c_ref = cp_ref * mdot;
    match kind {
        2 => {
            if c_air < c_ref {
                let cr = c_air / c_ref;
                let e1 = (-(ua / c_air)).exp();
                (c_air, (1.0 - (-cr * (1.0 - e1)).exp()) / cr)
            } else {
                let cr = c_ref / c_air;
                let e1 = (-(ua / c_air)).exp();
                (c_ref, 1.0 - ((-1.0 / cr) * (1.0 - e1)).exp())
            }
        }
        3 => {
            let c_min = c_air.min(c_ref);
            let c_max = c_air.max(c_ref);
            let ntu = ua / c_min;
            let cr = c_min / c_max;
            let eps = 1.0 / (1.0 / (1.0 - (-ntu).exp()) + cr / (1.0 - (-ntu * cr).exp()) - 1.0 / ntu);
            (c_min, eps)
        }
        _ => (c_air, 1.0 - (-(ua / c_air)).exp()),
    }
}

/// Molar heat capacity divided by the molar mass at (T, v) of a phase.
pub fn cp_tv(table: &Table, p: f64, t: f64, v: f64, vapor: bool) -> Result<f64, String> {
    if table.fluid.eq_ignore_ascii_case("R32") {
        Ok(crate::evap::eos::cvcp(t, 1.0 / v).1 / table.mm)
    } else if let Some(eos) = gen_eos(table) {
        Ok(eos.cvcp(t, 1.0 / v).1 / table.mm)
    } else if !crate::knob_set!("COND_CP_SATROW") {
        // EVAP-COND evaluates the cp of the fluid's equation of state at
        // (T, ρ); without one here, the table's node cp interpolated in
        // (P, T). The saturation-row value alone (`Table::cp`) kept the
        // vapor cp at its dew value: 1.64 instead of 1.39 mean on a
        // 65 → 45 °C R404A desuperheat.
        table
            .cp_nodes(p, t, vapor)
            .or_else(|| table.cp(p, t, vapor))
            .or_else(|| table.cp_sat(p, vapor))
            .ok_or_else(|| format!("CP out of table ({})", table.fluid))
    } else {
        table
            .cp(p, t, vapor)
            .or_else(|| table.cp_sat(p, vapor))
            .ok_or_else(|| format!("CP out of table ({})", table.fluid))
    }
}

/// cp (kJ/kg K) of a saturated phase at (P, T_sat, v): without an
/// equation of state, the saturation rows of the table interpolated in P
/// (the node interpolation of `cp_tv` would mix two rows lying on either
/// side of the saturation temperature).
pub fn cp_tv_sat(table: &Table, p: f64, t: f64, v: f64, vapor: bool) -> Result<f64, String> {
    if table.fluid.eq_ignore_ascii_case("R32") || gen_eos(table).is_some() {
        return cp_tv(table, p, t, v, vapor);
    }
    table
        .cp(p, t, vapor)
        .or_else(|| table.cp_sat(p, vapor))
        .ok_or_else(|| format!("CP out of table ({})", table.fluid))
}

/// Vapor properties of the superheat section at (P, T): cp (kJ/kg K) from
/// the equation of state at the vapor volume of the table (the
/// table's (P, T) volumes, not the TP flash), μ and k from the table.
fn vapor_at(table: &Table, p: f64, t: f64) -> Result<(f64, f64, f64), String> {
    if crate::knob_set!("COND_CP_TP") {
        return cp_at(table, p, t);
    }
    let (_, vv) = table
        .vols_pt(p, t, table.pc)
        .ok_or_else(|| format!("vapor volume at P={p:.2}, T={t:.3}"))?;
    let cp = cp_tv(table, p, t, vv, true)?;
    let (mu, k) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;
    Ok((cp, mu, k))
}

/// Liquid properties at (P, T): cp (kJ/kg K), μ, k, molar volume.
///
/// EVAP-COND reads the liquid heat capacity from the property table
/// and the liquid volume at saturation.
/// Liquid cp (kJ/kg K) and volume (m³/kmol) interpolated in T along the
/// table rows bracketing P, as EVAP-COND does: the search runs over
/// every node of the row, so between the last subcooled node and the
/// first two-phase node (whose cp column is zero) the cp falls towards 0.
fn liquid_row_lookup(table: &Table, p: f64, t: f64) -> Option<(f64, f64)> {
    if crate::knob_set!("COND_CP_SAT") || table.low_at(p).is_some() || !(table.pmin <= p && p < table.pc) {
        return None;
    }
    let i = table.p_index(p, table.pc);
    let nh = table.nh;
    let row = |i: usize| -> Option<(f64, f64)> {
        let at = |j: usize| Table::idx(i, j);
        if !(table.t[at(1)] <= t && t <= table.t[at(nh)]) {
            return None;
        }
        let mut j = (1..=nh).find(|&j| table.t[at(j)] >= t)?;
        let mut j0 = j.saturating_sub(1).max(1);
        while j0 > 1 && table.x[at(j0)] >= 998.0 {
            j0 -= 1;
        }
        while j < nh && table.x[at(j)] >= 998.0 {
            j += 1;
        }
        if j == j0 {
            return Some((table.s3[at(j)], table.vl[at(j)]));
        }
        let w = (t - table.t[at(j0)]) / (table.t[at(j)] - table.t[at(j0)]);
        let cp = table.s3[at(j0)] + (table.s3[at(j)] - table.s3[at(j0)]) * w;
        let vl = table.vl[at(j0)] + (table.vl[at(j)] - table.vl[at(j0)]) * w;
        Some((cp, vl))
    };
    let (c0, v0) = row(i)?;
    let (c1, v1) = row(i + 1)?;
    let wp = (p - table.pgrid[i]) / (table.pgrid[i + 1] - table.pgrid[i]);
    Some(((c0 + (c1 - c0) * wp) / table.mm, v0 + (v1 - v0) * wp))
}

fn liquid_at(table: &Table, p: f64, t: f64) -> Result<(f64, f64, f64, f64), String> {
    if let Some((cp, vl)) = liquid_row_lookup(table, p, t) {
        let (mu, k) = table
            .trnprp(t, p, table.pc, false)
            .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
        return Ok((cp, mu, k, vl));
    }
    let (vl, _) = table
        .vols_pt(p, t, table.pc)
        .ok_or_else(|| format!("liquid volume at P={p:.2}, T={t:.3}"))?;
    let cp = table
        .cp(p, t, false)
        .or_else(|| table.cp_sat(p, false))
        .ok_or_else(|| format!("liquid CP out of table ({})", table.fluid))?;
    let (mu, k) = table
        .trnprp(t, p, table.pc, false)
        .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
    Ok((cp, mu, k, vl))
}

/// Shah condensation coefficient (kW/m² K).
///
/// Liquid-only Dittus-Boelter times
/// `(1−x)^0.8 + 3.8 x^0.76 (1−x)^0.04 / p_r^0.38`, blended linearly with
/// the single-phase liquid coefficient below x = 0.1 and with the vapor
/// coefficient above x = 0.95. Grooved tubes (type 2) get an enhancement
/// factor quadratic in x and G, at least 1.3.
#[allow(clippy::too_many_arguments)]
pub fn shah_h(table: &Table, p: f64, t: f64, x: f64, xv: &[f64; 6], mdot: f64, g: &CondGeom, length: f64) -> Result<f64, String> {
    if g.tube_type == 3 {
        return Err("Shah correlation: tube type 3 not supported".into());
    }
    let gm = mdot / (PI32 * g.d * g.d * 0.25);
    let (vl, vv) = table
        .vols_pt(p, t, table.pc)
        .ok_or_else(|| format!("saturated volumes at P={p:.2}, T={t:.3}"))?;
    let PhaseCp { cp_l, cp_v, .. } = phase_cp(table, p, t, vl, vv, xv)?;
    let (mu_l, k_l) = table
        .trnprp(t, p, table.pc, false)
        .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
    let (mu_v, k_v) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;
    let pr_l = cp_l * mu_l / k_l;
    let re_l = g.d * gm / mu_l;
    let h_lo = (k_l / g.d) * f32c(0.023) * re_l.powf(f32c(0.8)) * pr_l.powf(f32c(0.4));
    let pr = p / shah_pc(table);
    let mut h = h_lo
        * ((1.0 - x).powf(f32c(0.8))
            + f32c(3.8) * x.powf(f32c(0.76)) * (1.0 - x).powf(f32c(0.04)) / pr.powf(f32c(0.38)));
    let h_liq = || h_single_mf(mu_l, cp_l, k_l, mdot, g.d, length, g.tube_type, g.mf_height, g.mf_angle);
    let h_vap = || h_single_mf(mu_v, cp_v, k_v, mdot, g.d, length, g.tube_type, g.mf_height, g.mf_angle);
    let x10 = f32c(0.1);
    let x95 = f32c(0.95);
    if (0.0..x10).contains(&x) {
        h = (h * x + (x10 - x) * h_liq()) / x10;
    }
    if x > x95 && x <= 1.0 {
        h = (h * (1.0 - x) + (x - x95) * h_vap()) / f32c(0.05);
    }
    if x < 0.0 {
        h = h_liq();
    }
    if x > 1.0 {
        h = h_vap();
    }
    if g.tube_type == 2 {
        let a = (f32c(-0.64) * x + f32c(1.08)) * x + f32c(1.48);
        let b = (f32c(-4.4) * x + f32c(7.66)) * x + f32c(0.56);
        let c = (f32c(-0.88) * x + f32c(1.62)) * x + f32c(1.56);
        let e = ((b / 66797.5 + a / 53611.5) - c / 29741.25) * ((gm - 601.5) * gm + f32c(8448.3))
            + a
            + (c - a) * (gm - 223.5) / 154.5;
        h *= e.max(f32c(1.3));
    }
    Ok(h)
}

/// Critical pressure (kPa) of the reduced pressure of Shah: REFPROP's
/// CRITP at the bulk composition, as EVAP-COND uses it. It is the table's
/// Pc except for the blends whose table carries a rounded value.
/// `COND_SHAH_PC_TABLE=1` = table value.
fn shah_pc(table: &Table) -> f64 {
    if crate::knob_set!("COND_SHAH_PC_TABLE") {
        return table.pc;
    }
    match table.fluid.to_ascii_uppercase().as_str() {
        "R450A" => 3823.410403834216,
        "R444A" => 4180.979761834299,
        _ => table.pc,
    }
}

/// Traviss condensation coefficient (kW/m² K).
///
/// With x clamped to [0.1, 0.95]: Lockhart-Martinelli
/// `X_tt = ((1−x)/x)^0.9 (μ_l/μ_v)^0.1 (v_l/v_v)^0.5`,
/// `F1 = 0.15 (1/X_tt + 2.85 / X_tt^0.476)`, the liquid Reynolds number
/// `Re_l = G (1−x) d / μ_l` and the film function
/// `F2 = 0.707 Pr √Re` (Re < 50),
/// `5 [Pr + ln(1 + Pr (0.09636 Re^0.585 − 1))]` (Re < 1125),
/// `5 Pr + 5 ln(1 + 5 Pr) + 2.5 ln(0.0031 Re^0.812)` otherwise;
/// `h = k_l Pr Re^0.9 F1^e / (F2 d)` with e = 1.15 when F1 > 2, else 1.
/// Same single-phase blends as Shah below 0.1 and above 0.95, no
/// grooved-tube factor.
#[allow(clippy::too_many_arguments)]
pub fn travis_h(table: &Table, p: f64, t: f64, x: f64, xv: &[f64; 6], mdot: f64, g: &CondGeom, length: f64) -> Result<f64, String> {
    if g.tube_type == 3 {
        return Err("Traviss correlation: tube type 3 not supported".into());
    }
    let x10 = f32c(0.1);
    let x95 = f32c(0.95);
    let xc = x.max(x10).min(x95);
    let gm = mdot / (PI32 * g.d * g.d * 0.25);
    let (vl, vv) = table
        .vols_pt(p, t, table.pc)
        .ok_or_else(|| format!("saturated volumes at P={p:.2}, T={t:.3}"))?;
    let PhaseCp { cp_l, cp_v, mm_l, mm_v } = phase_cp(table, p, t, vl, vv, xv)?;
    let (mu_l, k_l) = table
        .trnprp(t, p, table.pc, false)
        .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
    let (mu_v, k_v) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;
    let pr = cp_l * mu_l / k_l;
    let re = gm * (1.0 - xc) * g.d / mu_l;
    // Specific volumes with the phase molar masses.
    let xtt = ((1.0 - xc) / xc).powf(f32c(0.9)) * (mu_l / mu_v).powf(f32c(0.1)) * ((vl / mm_l) / (vv / mm_v)).sqrt();
    let f1 = (f32c(2.85) / xtt.powf(f32c(0.476)) + 1.0 / xtt) * f32c(0.15);
    let mut f2 = f32c(0.707) * pr * re.sqrt();
    if (50.0..1125.0).contains(&re) {
        f2 = (pr + ((re.powf(f32c(0.585)) * f32c(0.09636) - 1.0) * pr + 1.0).ln()) * 5.0;
    }
    if re >= 1125.0 {
        f2 = (5.0 * pr + 1.0).ln() * 5.0 + pr * 5.0 + (re.powf(f32c(0.812)) * f32c(0.0031)).ln() * 2.5;
    }
    let e = if f1 > 2.0 { f32c(1.15) } else { 1.0 };
    let mut h = k_l * pr * re.powf(f32c(0.9)) * f1.powf(e) / (f2 * g.d);
    if x < x10 {
        let hl = h_single_mf(mu_l, cp_l, k_l, mdot, g.d, length, g.tube_type, g.mf_height, g.mf_angle);
        h = (h * x + (x10 - x) * hl) / x10;
    }
    if x > x95 {
        let hv = h_single_mf(mu_v, cp_v, k_v, mdot, g.d, length, g.tube_type, g.mf_height, g.mf_angle);
        h = ((1.0 - x) * h + (x - x95) * hv) / f32c(0.05);
    }
    Ok(h)
}

/// Surface tension (N/m) of the fluid of `table` at `t` (K), from the
/// Mulero et al. (2012) terms of the fluid files:
/// `σ = Σ σ0_i (1 − T/Tc)^n_i`. Blends: mole-fraction average of the
/// constituents' values at the same temperature.
pub fn surface_tension(table: &Table, t: f64) -> Result<f64, String> {
    fn pure(name: &str) -> Option<(f64, &'static [(f64, f64)])> {
        Some(match name {
            "R32" => (351.255, &[(0.07147, 1.246)]),
            "R125" => (339.173, &[(0.05252, 1.237)]),
            "R134A" => (374.21, &[(0.05801, 1.241)]),
            "R143A" => (345.857, &[(0.0537, 1.25)]),
            "R1234YF" => (367.85, &[(0.06274, 1.394)]),
            "R1234ZE" | "R1234ZEE" => (382.51, &[(0.06158, 1.281)]),
            "R152A" => (386.411, &[(0.05808, 1.2115)]),
            "BUTANE" | "R600" => (425.125, &[(0.05138, 1.209)]),
            "PROPANE" | "R290" => (369.89, &[(0.05334, 1.235), (-0.01748, 4.404)]),
            "ISOBUTANE" | "R600A" => (407.81, &[(-0.01639, 2.102), (0.06121, 1.304)]),
            "R22" => (369.295, &[(3.0587, 1.41809), (-2.99856, 1.42291)]),
            "CO2" | "R744" => (304.128, &[(0.07863, 1.254)]),
            "AMMONIA" | "R717" => (405.4, &[(0.1028, 1.211), (-0.09453, 5.585)]),
            _ => return None,
        })
    }
    fn sigma(tc: f64, terms: &[(f64, f64)], t: f64) -> f64 {
        let tau = (1.0 - t / tc).max(0.0);
        terms.iter().map(|(s0, n)| s0 * tau.powf(*n)).sum()
    }
    let name = table.fluid.to_ascii_uppercase();
    if let Some((tc, terms)) = pure(&name) {
        return Ok(sigma(tc, terms, t));
    }
    // Blends: constituents with their mass fractions.
    let blend: &[(&str, f64, f64)] = match name.as_str() {
        "R410A" => &[("R32", 0.5, 52.024), ("R125", 0.5, 120.022)],
        "R407C" => &[("R32", 0.23, 52.024), ("R125", 0.25, 120.022), ("R134A", 0.52, 102.032)],
        "R404A" => &[("R125", 0.44, 120.022), ("R134A", 0.04, 102.032), ("R143A", 0.52, 84.041)],
        "R507A" => &[("R125", 0.5, 120.022), ("R143A", 0.5, 84.041)],
        "R454B" => &[("R32", 0.689, 52.024), ("R1234YF", 0.311, 114.042)],
        "R513A" => &[("R1234YF", 0.56, 114.042), ("R134A", 0.44, 102.032)],
        _ => return Err(format!("surface tension of {} unknown", table.fluid)),
    };
    let n_tot: f64 = blend.iter().map(|(_, w, m)| w / m).sum();
    let mut s = 0.0;
    for (c, w, m) in blend {
        let (tc, terms) = pure(c).ok_or_else(|| format!("surface tension of {c} unknown"))?;
        s += (w / m) / n_tot * sigma(tc, terms, t);
    }
    Ok(s)
}

/// Thome - El Hajal - Cavallini coefficient (kW/m² K) at the mean state
/// `f` of the section (see `cond::thome`); `q_flux` in kW/m².
pub fn thome_h(table: &Table, p: f64, f: &crate::evap::table::PhOut, x: f64, gm: f64, d: f64, q_flux: f64) -> Result<f64, String> {
    let t = f.t;
    let (mu_l, k_l) = table
        .trnprp(t, p, table.pc, false)
        .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
    let (mu_v, _) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;
    let st = crate::cond::thome::State {
        x,
        g: gm,
        q_flux,
        h_l: f.hl,
        h_v: f.hv,
        rho_l: 1.0 / f.vl,
        rho_v: 1.0 / f.vv,
        mu_l,
        mu_v,
        k_l: k_l * 1000.0,
        cp_l: cp_tv_sat(table, p, t, f.vl, false)? * table.mm,
        sigma: surface_tension(table, t)?,
        mm: table.mm,
        d,
    };
    let (h, map) = crate::cond::thome::htc(&st);
    if crate::knob_set!("THOME_TRACE") {
        eprintln!("THOME x={x:.4} G={gm:.1} q={q_flux:.4} {:?} xIA={:.4} Gw={:.2} Gs={:.2} Gm={:.2} Gb={:.2} h={h:.5}",
            map.regime, map.x_ia, map.g_wavy, map.g_strat, map.g_mist, map.g_bubbly);
    }
    if !h.is_finite() {
        return Err(format!("Thome coefficient not finite at x={x:.4}, {:?}", map.regime));
    }
    Ok(h)
}

/// Condensing section.
///
/// Iterates on the outlet enthalpy with ε-NTU (type 1 while the
/// refrigerant temperature is constant, type 2 with the apparent heat
/// capacity otherwise). If the outlet falls below the bubble point twice,
/// the section stops at the bubble point and returns the fraction of the
/// section actually used.
pub fn condense(table: &Table, g: &CondGeom, air: &CondAir, s: &SectionIn) -> Result<SectionOut, String> {
    if !(1..=3).contains(&g.corr) {
        return Err(format!("condensation correlation {} unknown (Traviss 1, Shah 2, Thome 3)", g.corr));
    }
    let mm = table.mm;
    let gm = g.mass_flux(s.mdot);
    let len = g.length * s.frac_sec;
    let p_avg = 0.5 * (s.p_in + s.p_out_est);
    let p_out = s.p_out_est;
    let m_air = air.m * s.frac_air;
    let c_air = m_air * air.cp;
    let bub = table
        .sat_at_p(p_out, true)
        .map_err(|e| format!("SAT_P(cond): {}", e.0))?;

    let mut q;
    let mut h_out = s.h_in;
    let mut t_out = s.t_out_est;
    let mut x_out = s.x_out_est;
    let mut frac_used = 1.0;
    let mut cut = false;
    let mut h_cut = 0.0;
    let mut cp_ref = 0.0;
    let mut cp_avg = 0.0;
    let mut n_cp = 0;
    let mut eps_avg = 0.0;
    let mut h_prev = 0.0;
    let mut h_ref = 0.0;
    let mut ua = 0.0;
    let mut q_out = 0.0;
    let mut q_prev = f32c(0.02) * s.mdot * s.h_in;

    let x_in_c = if !s.inner || crate::knob_set!("COND_MSH_XIN_MASS") || crate::knob_set!("COND_MASS_X") {
        s.x_in
    } else {
        table
            .ph_flash_mole(s.p_in, s.h_in * mm, table.pc)
            .ok()
            .map(|f| f.q)
            .filter(|q| q.is_finite() && (0.0..=1.0).contains(q))
            .unwrap_or(s.x_in)
    };
    for it in 1..=40usize {
        // The quality handed to the correlations is the **molar** one, as
        // in EVAP-COND, the tube qualities being mass ones (R410A at
        // x 0.095: 0.0954 against 0.0943). `COND_MASS_X=1` = mass quality.
        let f = if crate::knob_set!("COND_MASS_X") {
            flash(table, p_avg, 0.5 * (h_out + s.h_in) * mm)
        } else {
            table.ph_flash_mole(p_avg, 0.5 * (h_out + s.h_in) * mm, table.pc)
        }
        .map_err(|e| format!("PHFLSH(cond avg): {}", e.0))?;
        let x = if f.q <= s.x_in * 0.5 { s.x_in * 0.5 } else { f.q };
        h_ref = if g.corr == 3 {
            // Heat flux of the previous iteration on the section area; a
            // negligible flux keeps the 1e-5 placeholder of EVAP-COND.
            let q_flux = q_prev / (g.a_ref * s.frac_sec);
            if q_flux > 1.0e-5 {
                thome_h(table, p_avg, &f, x.clamp(1.0e-4, 0.9999), gm, g.d, q_flux)?
            } else {
                1.0e-5
            }
        } else if g.corr == 1 {
            travis_h(table, p_avg, f.t, x, &f.xv, s.mdot, g, len)?
        } else {
            shah_h(table, p_avg, f.t, x, &f.xv, s.mdot, g, len)?
        } * g.h_ref_mult;
        ua = g.ua(s.frac_sec, h_ref, air.h);

        let dt = s.t_in - t_out;
        let kind = if dt.abs() <= f32c(0.005) || it < 2 {
            1
        } else {
            n_cp += 1;
            let c = ((s.h_in - h_out) / dt).abs();
            cp_ref = if n_cp > 2 {
                ((it - 2) as f64 * cp_avg + c) / (it - 1) as f64
            } else {
                c
            };
            cp_avg = cp_ref;
            2
        };
        let (_, eps) = effectiveness(kind, cp_ref, air.cp, s.mdot, m_air, ua);
        eps_avg = if it < 11 {
            eps
        } else {
            (eps + (it - 10) as f64 * eps_avg) / (it - 9) as f64
        };
        let dt_air = s.t_in - air.t;
        q = eps_avg * m_air * dt_air * air.cp;
        q_prev = q;
        let h_new = s.h_in - q / s.mdot;
        if bub.h < h_new * mm {
            q_out = q;
            h_out = h_new;
            let fo = flash(table, p_out, h_out * mm)
                .map_err(|e| format!("PHFLSH(cond out): {}", e.0))?;
            t_out = fo.t;
            if it > 1 && (h_prev - h_out).abs() < f32c(0.002) {
                x_out = fo.q;
                break;
            }
            cut = false;
            h_prev = h_out;
        } else if cut {
            // Second time below the bubble point: stop there and size the
            // fraction of the section needed to reach it.
            x_out = 0.0;
            q_out = (s.h_in - h_cut) * s.mdot;
            t_out = bub.t;
            h_out = h_cut;
            let e_ua = (-(ua / c_air)).exp();
            let f = if kind == 2 {
                let c_ref = s.mdot * cp_ref;
                -(1.0 - q_out / (dt_air * c_ref)).ln() / ((1.0 - e_ua) * (c_air / c_ref))
            } else {
                q_out / (c_air * dt_air * (1.0 - e_ua))
            };
            frac_used = if f < 1.0 { f } else { 1.0 };
            break;
        } else {
            cut = true;
            q_out = q;
            h_cut = bub.h / mm;
            h_out = h_cut;
            t_out = bub.t;
            h_prev = h_out;
        }
    }

    // Friction (Müller-Steinhagen & Heck) over the used length.
    let p_mid = 0.5 * (s.p_in + p_out);
    let f_mid = flash(table, p_mid, 0.5 * (h_out + s.h_in) * mm)
        .map_err(|e| format!("PHFLSH(cond dp): {}", e.0))?;
    let dp = if crate::knob_set!("COND_MASS_X") || crate::knob_set!("COND_MSH_PQ") {
        msh_dp(table, p_mid, f_mid.t, s.x_in, x_out, gm, g.d, len * frac_used, g.tube_type)?
    } else {
        msh_dp_phases(table, p_mid, f_mid.t, f_mid.vl, f_mid.vv, &f_mid.xl, &f_mid.xv, x_in_c, x_out, gm, g.d, len * frac_used, g.tube_type)?
    } * g.dp_mult;
    let p_new = s.p_in - dp;
    if p_new >= 0.0 {
        let fo = flash(table, p_new, h_out * mm)
            .map_err(|e| format!("PHFLSH(cond final): {}", e.0))?;
        t_out = fo.t;
        x_out = fo.q;
    }
    Ok(SectionOut {
        q: q_out,
        p_out: p_new,
        h_out,
        t_out,
        x_out,
        frac_used,
        dp,
        h_ref,
        ua,
    })
}

/// Superheated vapor section with the dew point cut (same code as the evaporator superheat section).
///
/// When the outlet enthalpy would fall below the dew point, the section
/// stops at the dew point and returns the fraction of the section used;
/// the caller condenses on the rest.
pub fn desuperheat(table: &Table, g: &CondGeom, air: &CondAir, s: &SectionIn) -> Result<SectionOut, String> {
    let mm = table.mm;
    // Dew point at the outlet pressure estimate, not at the inlet
    // pressure.
    let p_dew = if crate::knob_set!("COND_DEW_PIN") { s.p_in } else { s.p_out_est };
    let dew = table
        .sat_at_p(p_dew, false)
        .map_err(|e| format!("SAT_P(dew): {}", e.0))?;
    let t_dew = dew.t;
    let h_dew = dew.h / mm;
    let m_air = air.m * s.frac_air;
    let c_air = m_air * air.cp;
    let len = g.length * s.frac_sec;

    let mut t_out = if s.t_in <= t_dew {
        air.t + (s.t_in - air.t) * 0.5
    } else {
        s.t_out_est.max(t_dew)
    };
    let t_min = t_dew + 0.05;
    let mut h_out = s.h_in;
    let mut q = 0.0;
    let mut h_ref = 0.0;
    let mut ua = 0.0;
    let mut cp_prev = 0.0;
    let mut cp_use = 0.0;
    let mut mu_avg = f64::NAN;
    let mut v_dp = f64::NAN;
    let mut h_prev = -999.0;
    let mut at_dew = false;
    let p_out = s.p_out_est;

    for iter in 1..=400usize {
        let nsub = ((2.0 * (s.t_in - t_out).abs()) as usize).max(4);
        let d_t = (s.t_in - t_out) / nsub as f64;
        let (cp0, mu0, k0) = vapor_at(table, p_out, s.t_in.max(t_min))?;
        let (mut cp_sum, mut mu_sum, mut k_sum) = (cp0, mu0, k0);
        let mut n = 1usize;
        for i in 1..=nsub {
            let t_i = (s.t_in - d_t * i as f64).max(t_min);
            let (cp_i, mu_i, k_i) = vapor_at(table, p_out, t_i)?;
            if cp_i > 0.0 {
                cp_sum += cp_i;
                n += 1;
            }
            mu_sum += mu_i;
            k_sum += k_i;
        }
        let cp_avg = cp_sum / n as f64;
        mu_avg = mu_sum / (nsub + 1) as f64;
        let k_avg = k_sum / (nsub + 1) as f64;
        cp_use = if iter < 11 {
            cp_avg
        } else {
            ((iter - 10) as f64 * cp_prev + cp_avg) / (iter - 9) as f64
        };
        cp_prev = cp_use;
        h_ref = h_single_mf(mu_avg, cp_use, k_avg, s.mdot, g.d, g.length, g.tube_type, g.mf_height, g.mf_angle)
            * g.h_ref_mult;
        ua = g.ua(s.frac_sec, h_ref, air.h);
        let (c_min, eps) = effectiveness(2, cp_use, air.cp, s.mdot, m_air, ua);
        if crate::knob_set!("SH_TRACE") {
            eprintln!("SH it={iter} nsub={nsub} t_out={t_out:.4} cp={cp_use:.6} mu={mu_avg:.6e} k={k_avg:.6e} href={h_ref:.5} ua={ua:.6} eps={eps:.6} cmin={c_min:.6}");
        }
        q = (s.t_in - air.t) * c_min * eps;
        let h_new = s.h_in - q / s.mdot;
        let supercritical = s.p_in >= table.pc - 1.0 && (p_out >= table.pc - 1.0 || s.h_in <= h_dew);
        if supercritical || h_dew <= h_new {
            h_out = h_new;
            let f = flash(table, p_out, h_out * mm)
                .map_err(|e| format!("PHFLSH(desuperheat): {}", e.0))?;
            t_out = f.t;
            v_dp = f.vv;
            at_dew = false;
        } else {
            h_out = h_dew;
            t_out = t_dew;
            // Mean of the inlet and dew vapor volumes.
            let v_in = table
                .vols_pt(s.p_in, s.t_in, table.pc)
                .map(|(_, vv)| vv)
                .unwrap_or(dew.vv);
            v_dp = if crate::knob_set!("COND_DEW_VDEW") { dew.vv } else { 0.5 * (v_in + dew.vv) };
            at_dew = true;
        }
        if (h_prev - h_out).abs() < f32c(0.002) {
            break;
        }
        h_prev = h_out;
    }

    let mut frac_used = 1.0;
    if at_dew {
        // Fraction of the section that brings the vapor to the dew point.
        q = (s.h_in - h_dew) * s.mdot;
        let need = (q / ((s.t_in - air.t) * cp_use * s.mdot)).abs();
        let eps = if need < 1.0 { need } else { 0.99 };
        let e_ua = (-(ua / c_air)).exp();
        let f = cp_use * s.mdot * (1.0 - eps).ln() / -((1.0 - e_ua) * c_air);
        frac_used = if f <= 1.0 { f } else { 1.0 };
        if crate::knob_set!("SH_TRACE") {
            eprintln!("SHCUT m={:.6} q={q:.5} need={need:.6} cp={cp_use:.6} ua={ua:.6} c_air={c_air:.6} f={f:.5}", s.mdot);
        }
    }

    let gm = g.mass_flux(s.mdot);
    let re = gm * g.d / mu_avg;
    let fric = 0.079 * re.powf(-0.25);
    let rho = mm / v_dp;
    let dp = 4.0 * fric * len * frac_used * gm * gm / (2.0 * rho * g.d) / 1000.0
        * single_phase_groove_mult(g.d, g.tube_type)
        * g.dp_mult;
    let p_new = s.p_in - dp;
    let (t_fin, x_fin) = if frac_used > f32c(0.999) {
        let f = flash(table, p_new, h_out * mm)
            .map_err(|e| format!("PHFLSH(desuperheat out): {}", e.0))?;
        (f.t, if f.q.is_finite() { f.q.min(1.0) } else { 1.0 })
    } else {
        let d2 = table
            .sat_at_p(p_new, false)
            .map_err(|e| format!("SAT_P(dew out): {}", e.0))?;
        h_out = d2.h / mm;
        (d2.t, 1.0)
    };
    Ok(SectionOut {
        q,
        p_out: p_new,
        h_out,
        t_out: t_fin,
        x_out: x_fin,
        frac_used,
        dp,
        h_ref,
        ua: ua * frac_used,
    })
}

/// Subcooled liquid section.
///
/// Properties averaged along the temperature drop (one step per kelvin
/// of approach to the air), ε-NTU type 2, liquid friction at
/// the mean state.
pub fn subcool(table: &Table, g: &CondGeom, air: &CondAir, s: &SectionIn) -> Result<SectionOut, String> {
    let mm = table.mm;
    let m_air = air.m * s.frac_air;
    let len = g.length * s.frac_sec;
    let p_out = s.p_out_est;
    let n = ((s.t_in - air.t) as i64).max(1) as usize;
    let (cp0, mu0, k0, _) = liquid_at(table, s.p_in, s.t_in)?;
    // First guess of the outlet: 5 K below the inlet as EVAP-COND, unless that
    // leaves the table (liquid close to a cool air). The outlet lies between
    // the inlet and the air.
    let mut t_lo = s.t_in - 5.0;
    if liquid_at(table, p_out, t_lo).is_err() {
        t_lo = t_lo.max(air.t).min(s.t_in);
    }
    let mut cp_run = 0.0;
    let mut mu_run = 0.0;
    let mut k_run = 0.0;
    let mut h_out = s.h_in;
    let mut q = 0.0;
    let mut h_ref = 0.0;
    let mut ua = 0.0;
    let mut h_prev = -999.0;
    let mut x_out = 0.0;
    for it in 1..=31usize {
        let (mut cp_s, mut mu_s, mut k_s) = (cp0, mu0, k0);
        let dt = (s.t_in - t_lo) / n as f64;
        let dp_step = (s.p_in - p_out) / n as f64;
        for i in 1..=n {
            let t_i = s.t_in - dt * i as f64;
            let p_i = s.p_in - dp_step * i as f64;
            let (cp_i, _, _, v_i) = liquid_at(table, p_out, t_i)?;
            let _ = v_i;
            let (mu_i, k_i) = table
                .trnprp(t_i, p_i, table.pc, false)
                .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
            cp_s += cp_i;
            mu_s += mu_i;
            k_s += k_i;
        }
        let np1 = (n + 1) as f64;
        if it < 11 {
            cp_run = cp_s / np1;
            mu_run = mu_s / np1;
            k_run = k_s / np1;
        } else {
            let a = (it - 10) as f64;
            let b = (it - 9) as f64;
            cp_run = (cp_s / np1 + cp_run * a) / b;
            k_run = (k_run * a + k_s / np1) / b;
            mu_run = (mu_run * a + mu_s / np1) / b;
        }
        h_ref = h_single_mf(mu_run, cp_run, k_run, s.mdot, g.d, g.length, g.tube_type, g.mf_height, g.mf_angle)
            * g.h_ref_mult;
        ua = g.ua(s.frac_sec, h_ref, air.h);
        let (c_min, eps) = effectiveness(2, cp_run, air.cp, s.mdot, m_air, ua);
        q = c_min * eps * (s.t_in - air.t);
        h_out = s.h_in - q / s.mdot;
        let f = flash(table, p_out, h_out * mm)
            .map_err(|e| format!("PHFLSH(subcool p={p_out:.2} h={h_out:.3} q={q:.4} cp={cp_run:.4} ua={ua:.5} n={n} tin={:.3} tair={:.3}): {}", s.t_in, air.t, e.0))?;
        t_lo = f.t;
        x_out = f.q;
        if (h_prev - h_out).abs() < f32c(0.002) {
            break;
        }
        h_prev = h_out;
    }
    // Liquid friction at the mean state.
    let gm = g.mass_flux(s.mdot);
    let t_mid = 0.5 * (s.t_in + t_lo);
    let p_mid = 0.5 * (s.p_in + p_out);
    let (_, mu_m, _, v_m) = liquid_at(table, p_mid, t_mid)?;
    let fric = 0.079 * (gm * g.d / mu_m).powf(-0.25);
    let rho = mm / v_m;
    let dp = fric * 0.5 * 4.0 * gm * gm * len / (rho * g.d) / 1000.0
        * single_phase_groove_mult(g.d, g.tube_type)
        * g.dp_mult;
    let p_new = s.p_in - dp;
    let mut t_out = t_lo;
    if p_new >= 0.0 {
        let f = flash(table, p_new, h_out * mm)
            .map_err(|e| format!("PHFLSH(subcool out): {}", e.0))?;
        t_out = f.t;
        x_out = f.q;
    }
    Ok(SectionOut {
        q,
        p_out: p_new,
        h_out,
        t_out,
        x_out,
        frac_used: 1.0,
        dp,
        h_ref,
        ua,
    })
}

/// Liquid friction over `len` at (P, T), single-phase friction with
/// liquid properties (kPa, multiplier not applied).
pub fn liquid_dp(table: &Table, p: f64, t: f64, gm: f64, d: f64, len: f64, tube_type: i32) -> Result<f64, String> {
    let (_, mu, _, v) = liquid_at(table, p, t)?;
    let fric = 0.079 * (gm * d / mu).powf(-0.25);
    let rho = table.mm / v;
    Ok(fric * 0.5 * 4.0 * gm * gm * len / (rho * d) / 1000.0 * single_phase_groove_mult(d, tube_type))
}

/// One tube of a condenser: desuperheating, condensation and subcooling
/// in sequence over each of the `n_sections` sections.
pub struct TubeOut {
    pub q: f64,
    pub p_out: f64,
    pub h_out: f64,
    pub t_out: f64,
    pub x_out: f64,
    pub dp: f64,
}

/// Phase heat capacities (kJ/kg K) and molar masses (g/mol) of the
/// two-phase correlations of EVAP-COND (Shah, Traviss). For a mixture, the
/// liquid composition is overwritten by the table SATT at T on the dew
/// line: the liquid
/// incipient to the bulk vapor, not the flash liquid (R454B at 316.9 K:
/// 0.7698 against 0.8143 mol/mol of R32). The heat capacities come from
/// REFPROP at (T, table volume of the phase, that composition) and are
/// divided by the molar mass of that composition; the vapor keeps the
/// flash composition. Pure fluids and mixtures without an equation of
/// state: [`cp_tv_sat`] and the bulk molar mass. `COND_MIX_BULK=1` = bulk
/// composition.
pub struct PhaseCp {
    pub cp_l: f64,
    pub cp_v: f64,
    pub mm_l: f64,
    pub mm_v: f64,
}

pub fn phase_cp(table: &Table, p: f64, t: f64, vl: f64, vv: f64, xv: &[f64; 6]) -> Result<PhaseCp, String> {
    if table.comp_mm.len() >= 2 && !crate::knob_set!("COND_MIX_BULK") {
        if let Some(eos) = gen_eos(table) {
            let sat = table.sat_t(t, false).map_err(|e| format!("SATT: {}", e.0))?;
            let (mm_l, mm_v) = table.phase_mm(&sat.comp, xv);
            let liq = eos.at_x(&sat.comp).ok_or("liquid composition")?;
            let vap = eos.at_x(xv).ok_or("vapor composition")?;
            return Ok(PhaseCp {
                cp_l: liq.cvcp(t, 1.0 / vl).1 / mm_l,
                cp_v: vap.cvcp(t, 1.0 / vv).1 / mm_v,
                mm_l,
                mm_v,
            });
        }
    }
    Ok(PhaseCp {
        cp_l: cp_tv_sat(table, p, t, vl, false)?,
        cp_v: cp_tv_sat(table, p, t, vv, true)?,
        mm_l: table.mm,
        mm_v: table.mm,
    })
}

/// (P, h) flash of the condenser: h molar (J/mol), mass quality, as the
/// tube and section qualities of EVAP-COND (`q_mol · M_v / M`).
pub fn flash(table: &Table, p: f64, h: f64) -> crate::evap::table::R<crate::evap::table::PhOut> {
    table.ph_flash(p, h, table.pc)
}

/// Regime thresholds of the condenser tube loop.
const X_LIQ: f64 = 1.0e-5;
const X_VAP: f64 = 0.99999999;

/// Evaluates one tube. `dp_prev` is the tube pressure drop of the
/// previous pass (outlet pressure estimate).
#[allow(clippy::too_many_arguments)]
pub fn tube(
    table: &Table,
    g: &CondGeom,
    air: &CondAir,
    p_in: f64,
    h_in: f64,
    t_in: f64,
    x_in: f64,
    mdot: f64,
    n_sections: usize,
    dp_prev: f64,
    dt_prev: f64,
    dx_prev: f64,
) -> Result<TubeOut, String> {
    let frac = 1.0 / n_sections as f64;
    let (mut p, mut h, mut t, mut x) = (p_in, h_in, t_in, x_in);
    // Section temperature as EVAP-COND carries it: the liquid section does
    // not return its outlet temperature, so the next section starts from
    // the estimate T − ΔT_tube(previous pass)/n, or, after a partial
    // condensation, from the condensation outlet (bubble point). The tube
    // outlet is flashed again by the caller. `COND_SUB_TOUT=1` = outlet of
    // the liquid section.
    let stale = !crate::knob_set!("COND_SUB_TOUT");
    let mut q = 0.0;
    let mut t_tube_out = t_in;
    for i_sec in 0..n_sections {
        let mut f_sec = frac;
        let mut f_air = frac;
        let p_est = p - dp_prev / n_sections as f64;
        let t_est = if stale { t - dt_prev / n_sections as f64 } else { t };
        let mut s = SectionIn {
            p_in: p,
            h_in: h,
            t_in: t,
            x_in: x,
            mdot,
            p_out_est: p_est,
            t_out_est: t_est,
            x_out_est: x,
            frac_sec: f_sec,
            frac_air: f_air,
            inner: i_sec > 0,
        };
        let mut need_liquid = x < X_LIQ;
        let mut from_tp = false;
        if x >= X_LIQ {
            let mut two_phase = x < X_VAP;
            let mut from_vapor = false;
            if !two_phase {
                let o = desuperheat(table, g, air, &s)?;
                if crate::knob_set!("COND_TRACE") {
                    eprintln!("  desuper  m={:.6} in p={:.2} h={:.3} t={:.3} -> q={:.4} h={:.3} t={:.3} used={:.4} href={:.4} ua={:.5} tair={:.2} mair={:.4} hair={:.5} dp={:.3}", s.mdot, s.p_in, s.h_in, s.t_in, o.q, o.h_out, o.t_out, o.frac_used, o.h_ref, o.ua, air.t, air.m, air.h, o.dp);
                }
                q += o.q;
                p = o.p_out;
                h = o.h_out;
                t = o.t_out;
                x = o.x_out;
                if o.frac_used <= f32c(0.999) {
                    f_sec *= 1.0 - o.frac_used;
                    f_air *= 1.0 - o.frac_used;
                    x = 1.0;
                    two_phase = true;
                    from_vapor = true;
                }
            }
            if two_phase {
                // After a partial desuperheat EVAP-COND jumps straight to the
                // condensing call: the outlet pressure estimate is the
                // section inlet pressure, not the previous pass's drop.
                let p_est = if from_vapor { p } else { p - dp_prev / n_sections as f64 };
                s = SectionIn {
                    p_in: p,
                    h_in: h,
                    t_in: t,
                    x_in: x,
                    mdot,
                    p_out_est: p_est,
                    t_out_est: t,
                    // After a partial desuperheat EVAP-COND leaves 1.
                    x_out_est: if from_vapor || crate::knob_set!("COND_NO_XEST") { x } else { x - dx_prev / n_sections as f64 },
                    frac_sec: f_sec,
                    frac_air: f_air,
                    inner: i_sec > 0 && !from_vapor,
                };
                let o = condense(table, g, air, &s)?;
                if crate::knob_set!("COND_TRACE") {
                    eprintln!("  condense in p={:.2} h={:.3} t={:.3} x={:.4} f={:.4} -> q={:.4} h={:.3} x={:.4} used={:.4} href={:.4} ua={:.5}", s.p_in, s.h_in, s.t_in, s.x_in, s.frac_sec, o.q, o.h_out, o.x_out, o.frac_used, o.h_ref, o.ua);
                }
                q += o.q;
                p = o.p_out;
                h = o.h_out;
                t = o.t_out;
                x = o.x_out;
                let used = o.frac_used * f_sec;
                if f_sec - used >= f32c(0.001) {
                    f_sec -= used;
                    f_air = f_sec;
                    need_liquid = true;
                    from_tp = true;
                }
            }
        }
        if need_liquid {
            // Same after a partial condensation.
            let p_est = if from_tp && !crate::knob_set!("COND_SUB_PEST") { p } else { p - dp_prev / n_sections as f64 };
            s = SectionIn {
                p_in: p,
                h_in: h,
                t_in: t,
                x_in: x,
                mdot,
                p_out_est: p_est,
                t_out_est: t,
                x_out_est: x,
                frac_sec: f_sec,
                frac_air: f_air,
                inner: false,
            };
            let o = subcool(table, g, air, &s)?;
            if crate::knob_set!("COND_TRACE") {
                eprintln!("  subcool  in p={:.2} h={:.3} t={:.3} f={:.4} -> q={:.4} h={:.3} t={:.3} p={:.2}", s.p_in, s.h_in, s.t_in, s.frac_sec, o.q, o.h_out, o.t_out, o.p_out);
            }
            q += o.q;
            p = o.p_out;
            h = o.h_out;
            t_tube_out = o.t_out;
            t = if !stale {
                o.t_out
            } else if from_tp {
                t
            } else {
                t_est
            };
            x = o.x_out;
            continue;
        }
        t_tube_out = t;
    }
    Ok(TubeOut {
        q,
        p_out: p,
        h_out: h,
        t_out: t_tube_out,
        x_out: x,
        dp: p_in - p,
    })
}
