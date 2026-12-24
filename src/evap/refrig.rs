//! Refrigerant side of EVAP 5.0: in-tube boiling (Jung & Didion 1989),
//! single-phase (Dittus-Boelter) and pressure drops.

use crate::evap::eos;
use crate::evap::table::{PqOut, Table};

pub const TC_R32: f64 = 351.255;
pub const VC_R32: f64 = 0.12269811285;

const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Local properties of a two-phase point.
#[derive(Clone, Copy, Debug)]
pub struct TwoPhaseProps {
    pub t: f64,
    pub rho_l: f64,
    pub rho_v: f64,
    pub h_fg: f64,
    pub cp_l: f64,
    pub cp_v: f64,
    pub mu_l: f64,
    pub k_l: f64,
    pub mu_v: f64,
    pub k_v: f64,
    /// Surface tension (N/m).
    pub sigma: f64,
}


impl TwoPhaseProps {
    /// Properties as EVAP passes them to Thome: molar
    /// densities, enthalpies and heat capacities converted with the BULK
    /// molar mass of a mixture, not those of the phases (Jung-Didion uses
    /// the phase ones). On the R410A sections of DOE 128 this
    /// conversion gives EVAP's h exactly (5.8972); the phase conversion was
    /// 0.6-1 % low near dryout. Pure fluid: same as [`at`](Self::at).
    /// `THOME_PHASE_MM=1` keeps the phase conversion.
    pub fn at_thome(table: &Table, p: f64, x: f64) -> Result<Self, String> {
        let (mut c, f) = Self::at_flash(table, p, x)?;
        c.sigma = surface_tension(table, c.t, &f.xl);
        if table.comp_mm.is_empty()
            || crate::evap::section::gen_eos(table).is_none()
            || crate::knob_set!("THOME_PHASE_MM")
        {
            return Ok(c);
        }
        let (ml, mv) = table.phase_mm(&f.xl, &f.xv);
        let mm = table.mm;
        c.rho_l = mm / f.vl;
        c.rho_v = mm / f.vv;
        c.h_fg = (f.hv - f.hl) / mm;
        c.cp_l *= ml / mm;
        c.cp_v *= mv / mm;
        Ok(c)
    }
}

/// Corresponding-states surface tension [N/m] (Jung-Didion bubble
/// departure diameter).
pub fn sigma_cs(table: &Table, t: f64) -> f64 {
    5.7 * 1.381e-23 * (6.022e26 / table.vc).powf(2.0 / 3.0) * ((table.tc - t) / table.tc).powf(1.26) * table.tc
}

/// Surface tension passed to Thome. It receives the REFPROP one (SURTEN):
/// Mulero et al. (2012) model of the fluid file, 0.0131987 N/m for R32 at
/// 260.71 K (DOE 187) against 0.01447 by corresponding states (h −0.4 %).
/// `SIGMA_CS=1` keeps the corresponding-states value; fluids without
/// coefficients too. `xl`: liquid composition of a mixture.
fn surface_tension(table: &Table, t: f64, xl: &[f64; 6]) -> f64 {
    if crate::knob_set!("SIGMA_CS") {
        return sigma_cs(table, t);
    }
    crate::evap::eos_gen::surface_tension(&table.fluid, t)
        .or_else(|| crate::evap::eos_gen::surface_tension_mix(&table.fluid, t, xl))
        .unwrap_or_else(|| sigma_cs(table, t))
}

impl TwoPhaseProps {
    pub fn at(table: &Table, p: f64, x: f64) -> Result<Self, String> {
        let (mut c, f) = Self::at_flash(table, p, x)?;
        c.sigma = surface_tension(table, c.t, &f.xl);
        Ok(c)
    }

    /// [`at`](Self::at) without the surface tension (left NaN), which
    /// Jung-Didion does not use: it takes the corresponding-states value.
    /// Also returns the flash of the point.
    fn at_flash(table: &Table, p: f64, x: f64) -> Result<(Self, PqOut), String> {
        let f: PqOut = table
            .pq_flash(p, x, table.pc)
            .map_err(|e| format!("PQFLSH: {}", e.0))?;
        let (ml, mv) = table.phase_mm(&f.xl, &f.xv);
        let rho_l = ml / f.vl;
        let rho_v = mv / f.vv;
        // EVAP mass h_fg: h_v/M_v − h_l/M_l (phase molar masses).
        let h_fg = f.hv / mv - f.hl / ml;
        let is_r32 = table.fluid.eq_ignore_ascii_case("R32");
        let gen = crate::evap::section::gen_eos(table);
        let cp_l = if is_r32 {
            eos::cvcp(f.t, 1.0 / f.vl).1 / table.mm
        } else if let Some(e) = gen {
            // EVAP divides the molar cp by the PHASE molar mass: differs
            // from `mm` for mixtures. cp is evaluated at the liquid
            // composition.
            let ph = e.at_x(&f.xl).filter(|_| !crate::knob_set!("CP_BULK_MM"));
            ph.as_ref().unwrap_or(e).cvcp(f.t, 1.0 / f.vl).1 / if crate::knob_set!("CP_BULK_MM") { table.mm } else { ml }
        } else {
            table
                .cp_sat(p, false)
                .ok_or_else(|| format!("CPL outside table ({})", table.fluid))?
        };
        let cp_v = if is_r32 {
            eos::cvcp(f.t, 1.0 / f.vv).1 / table.mm
        } else if let Some(e) = gen {
            let ph = e.at_x(&f.xv).filter(|_| !crate::knob_set!("CP_BULK_MM"));
            ph.as_ref().unwrap_or(e).cvcp(f.t, 1.0 / f.vv).1 / if crate::knob_set!("CP_BULK_MM") { table.mm } else { mv }
        } else {
            table
                .cp_sat(p, true)
                .ok_or_else(|| format!("CPV outside table ({})", table.fluid))?
        };
        let (mu_l, k_l) = table
            .trnprp(f.t, p, table.pc, false)
            .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
        let (mu_v, k_v) = table
            .trnprp(f.t, p, table.pc, true)
            .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;
        Ok((Self {
            t: f.t,
            rho_l,
            rho_v,
            h_fg,
            cp_l,
            cp_v,
            mu_l,
            k_l,
            mu_v,
            k_v,
            sigma: f64::NAN,
        }, f))
    }
}


/// Mixture factor F of the EVAP Jung-Didion routine: the nucleate term is divided by F².
/// Inputs: molar compositions of the key constituent (no. 1) in the liquid `xl` and the vapor `xv`,
/// P/Pc with Pc of constituent no. 1. F = 1 for a pure fluid.
pub fn mixture_factor(xl: f64, xv: f64, p_over_pc: f64) -> f64 {
    let d = (xv - xl).abs();
    let ratio = if xl.abs() < 1.0e-8 || xv.abs() < 1.0e-8 { 1.0 } else { xl / xv };
    let c160 = if xl < 0.01 { (xl / xv).powf(f32c(0.1)) } else { 0.0 };
    let a = d.powf(f32c(0.001));
    let b = p_over_pc.powf(f32c(0.66));
    let c = p_over_pc.powf(f32c(3.9));
    let ln1 = ((f32c(1.01) - xl) / (f32c(1.01) - xv)).ln();
    let ln2 = ratio.ln();
    let inner = d.sqrt() * d + (1.0 - xl) * ln1 + xl * ln2 + c160;
    (f32c(0.92) * a * b + 1.0) * ((152.0 * c + 1.0) * inner + 1.0)
}

/// Two-phase heat transfer coefficient of Jung & Didion (1989).
///
/// `t` saturation temperature (K), `p` pressure (kPa), `x_in`/`x_out`
/// section inlet/outlet qualities, `mdot` mass flow rate (kg/s),
/// `d` inside diameter (m), `length` section length (m),
/// `tube_type` EVAP tube type (1 = smooth, 2 = rifled / grooved,
/// 3 = micro-fin with explicit height and angle, not read from the `.DAT`).
///
/// Returns `(h, Xtt)` with h in kW/(m² K).
pub fn jung_didion(
    table: &Table,
    p: f64,
    x_in: f64,
    x_out: f64,
    mdot: f64,
    d: f64,
    length: f64,
    tube_type: i32,
) -> Result<(f64, f64), String> {
    jung_didion_mf(table, p, x_in, x_out, mdot, d, length, tube_type, 0.0, 0.0)
}

/// Variant of [`jung_didion`] that carries the microfin parameters
/// of the type 3 branch.
#[allow(clippy::too_many_arguments)]
pub fn jung_didion_mf(
    table: &Table,
    p: f64,
    x_in: f64,
    x_out: f64,
    mdot: f64,
    d: f64,
    length: f64,
    tube_type: i32,
    mf_height: f64,
    mf_angle: f64,
) -> Result<(f64, f64), String> {
    let x_bar = 0.5 * (x_in + x_out);
    let dx = (x_out - x_in).abs();
    let (cfg, _) = TwoPhaseProps::at_flash(table, p, x_bar)?;

    let g = mdot / (0.25 * std::f64::consts::PI * d * d);
    let pr_l = cfg.mu_l * cfg.cp_l / cfg.k_l;
    let re_l = g * d / cfg.mu_l;
    let bo = d * dx / (4.0 * length);

    // Lockhart-Martinelli parameter.
    let xtt = ((1.0 - x_bar) / x_bar).powf(0.9)
        * (cfg.rho_v / cfg.rho_l).sqrt()
        * (cfg.mu_l / cfg.mu_v).powf(0.1);

    let h_jung = |xbar: f64| -> f64 {
        let xtt = ((1.0 - xbar) / xbar).powf(0.9)
            * (cfg.rho_v / cfg.rho_l).sqrt()
            * (cfg.mu_l / cfg.mu_v).powf(0.1);
        if dx < 0.001 {
            (cfg.k_l / d) * f32c(0.07406) * re_l.powf(0.8) * pr_l.powf(0.4) / xtt.powf(0.3)
        } else {
            let db =
                f32c(0.0146) * 35.0 * (2.0 * sigma_cs(table, cfg.t) / ((cfg.rho_l - cfg.rho_v) * 9.81)).sqrt();
            let n = if xtt < 1.0 {
                4048.0 * xtt.powf(1.22) * bo.powf(1.13)
            } else {
                2.0 - 0.1 / (xtt.powf(0.28) * bo.powf(0.33))
            };
            let q = dx * cfg.h_fg * mdot / (length * d * std::f64::consts::PI);
            let conv = (cfg.k_l / d)
                * f32c(0.05451)
                * (g * (1.0 - xbar) * d / cfg.mu_l).powf(0.8)
                * pr_l.powf(0.4)
                * (1.0 / xtt + 0.29).powf(0.85);
            let nucl = 207.0
                * (q * db / (cfg.k_l * cfg.t)).powf(0.745)
                * (cfg.rho_v / cfg.rho_l).powf(0.581)
                * pr_l.powf(0.533)
                * (cfg.k_l / db)
                * n;
            if table.comp_mm.is_empty() {
                return conv + nucl;
            }
            let fl = match table.pq_flash(p, xbar.clamp(1.0e-4, 0.9999), table.pc) {
                Ok(fl) => fl,
                Err(_) => return conv + nucl,
            };
            let fmix = mixture_factor(fl.xl[0], fl.xv[0], p / table.pc_key);
            if table.comp_jung_c.is_empty() || crate::knob_set!("JUNG_MIX_OLD") {
                return conv + nucl / (fmix * fmix);
            }
            // Mixture branch of EVAP's Jung-Didion correlation:
            // convective term × (1 − 0.35 Δ^1.56), Δ = |y − x| of the key
            // component; nucleate term N (q/T)^0.745 / Σ(x_l,i / C_i) / F²
            // (ideal mixture coefficient of the pure-constituent constants
            // C_i, no Stephan-Abdelsalam property group). On R404A
            // (DOE 212): h 1.66335 for EVAP's 1.66347 (pure-fluid form: 1.959).
            let n_c = table.comp_jung_c.len();
            let mut s = 0.0;
            let mut sum_x = 0.0;
            for (i, c) in table.comp_jung_c.iter().enumerate() {
                let xi = if i + 1 < n_c { fl.xl[i] } else { 1.0 - sum_x };
                sum_x += xi;
                s += xi / c;
            }
            let dk = (fl.xv[0] - fl.xl[0]).abs();
            let conv_mix = conv * (1.0 - f32c(0.35) * dk.powf(f32c(1.56)));
            let nucl_mix = n * (q / cfg.t).powf(f32c(0.745)) / s / fmix / fmix;
            conv_mix + nucl_mix
        }
    };

    let h = h_jung(x_bar);
    // No fallback to h_vap here: EVAP returns raw Jung-Didion even beyond
    // x̄ = 0.8 (3.897 at 0.806 to within 5e-7 over 300 calls); the capping
    // toward vapor is done by the caller (section interpolation), never
    // found off by more than 1e-3 against EVAP.

    let h = match tube_type {
        2 => h * (g / 350.0).powf(-0.32) * f32c(1.9),
        3 => {
            // Micro-fin tube branch. EVAP never reads the micro-fin
            // height and angle from a `.DAT`: EVAP never takes
            // this branch. It is kept here with the same exponents.
            if mf_height <= 0.0 || mf_angle <= 0.0 {
                return Err("tube type 3: microfin parameters missing \
                     (height / angle)"
                    .into());
            }
            // `sqrt(4 angle² + pi²) / (2 angle)`.
            let da0 = (4.0 * mf_angle * mf_angle + std::f64::consts::PI.powi(2)).sqrt()
                / (2.0 * mf_angle);
            // (Di * G / mu_v) * da0, with the vapor viscosity.
            let x = (d * g / cfg.mu_v) * da0;
            // 0.001877 * x^2.228 * |Bo|^1.615 / ac8^0.3565.
            let mult = f32c(0.001877) * x.powf(f32c(2.228)) * bo.abs().powf(f32c(1.615))
                / mf_angle.powf(f32c(0.3565));
            h * mult.max(1.0)
        }
        _ => h,
    };

    Ok((h, xtt))
}

/// Two-phase friction pressure drop, Müller-Steinhagen & Heck.
///
/// Returns the pressure drop in kPa for a section of length `length`.
pub fn msh_dp(
    table: &Table,
    p: f64,
    t: f64,
    x_in: f64,
    x_out: f64,
    g: f64,
    d: f64,
    length: f64,
    tube_type: i32,
) -> Result<f64, String> {
    let f = table
        .pq_flash(p, 0.5 * (x_in + x_out), table.pc)
        .map_err(|e| format!("PQFLSH: {}", e.0))?;
    msh_dp_phases(table, p, t, f.vl, f.vv, &f.xl, &f.xv, x_in, x_out, g, d, length, tube_type)
}

/// [`msh_dp`] with the phase volumes and compositions given (the condenser
/// of EVAP-COND flashes the mean (P, h) of the section, its qualities being
/// molar).
#[allow(clippy::too_many_arguments)]
pub fn msh_dp_phases(
    table: &Table,
    p: f64,
    t: f64,
    vl: f64,
    vv: f64,
    xl: &[f64; 6],
    xv: &[f64; 6],
    x_in: f64,
    x_out: f64,
    g: f64,
    d: f64,
    length: f64,
    tube_type: i32,
) -> Result<f64, String> {
    let (ml, mv) = table.phase_mm(xl, xv);
    let (ml, mv) = match crate::knob_var!("DPMM").as_deref() { Ok("l") => (table.mm, mv), Ok("v") => (ml, table.mm), Ok(_) => (table.mm, table.mm), _ => (ml, mv) };
    let rho_l = ml / vl;
    let rho_v = mv / vv;
    let (mu_l, _) = table
        .trnprp(t, p, table.pc, false)
        .map_err(|e| format!("TRNPRP liquid: {}", e.0))?;
    let (mu_v, _) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP vapor: {}", e.0))?;

    let re_l = g * d / mu_l;
    let re_v = g * d / mu_v;
    let f_l = 0.079 * re_l.powf(-0.25);
    let f_v = 0.079 * re_v.powf(-0.25);

    let a = 2.0 * f_l * g * g / (d * rho_l);
    let b = 2.0 * f_v * g * g / (d * rho_v);

    let x_bar = 0.5 * (x_in + x_out);
    let dp = ((a + 2.0 * (b - a) * x_bar) * (1.0 - x_bar).powf(1.0 / 3.0)
        + b * x_bar * x_bar * x_bar)
        * length
        / 1000.0;

    if crate::knob_set!("MSH_TRACE") {
        eprintln!("MSH p={p:.6} t={t:.6} x={x_in:.6}->{x_out:.6} g={g:.6} len={length:.6} dp={dp:.8}");
    }
    // Grooved tube: EVAP multiplies by (d/corr)^1.25.
    let dp = if tube_type == 2 {
        dp * groove_ratio(d).powf(1.25)
    } else {
        dp
    };
    Ok(dp)
}

/// `d / corr` ratio of grooved tubes (type 2), with
/// `corr = ((0.0002 + d)·0.629·1000 − 0.162)/1000`.
fn groove_ratio(d: f64) -> f64 {
    let corr = ((f32c(0.0002) + d) * f32c(0.629) * 1000.0 - f32c(0.162)) / 1000.0;
    d / corr
}

/// Single-phase friction multiplier:
/// `max(1, 0.83·(d/corr)^1.25)` for type 2, 1 otherwise.
pub fn single_phase_groove_mult(d: f64, tube_type: i32) -> f64 {
    if tube_type == 2 {
        (f32c(0.83) * groove_ratio(d).powf(1.25)).max(1.0)
    } else {
        1.0
    }
}

/// Single-phase pressure drop (Blasius, law 501).
///
/// `h` is the enthalpy in J/mol; the density and viscosity are
/// taken at state (p, h). Returns kPa.
pub fn single_phase_dp_blasius(
    table: &Table,
    p: f64,
    h: f64,
    mdot: f64,
    d: f64,
    length: f64,
) -> Result<f64, String> {
    single_phase_dp_mode(501, table, p, h, mdot, d, length)
}

/// Friction factor of the four EVAP variants.
///
/// * `501`: Blasius, `0.079 Re^-0.25` (EVAP default);
/// * `502`: smooth Haaland, `0.25/(1.8 log10(Re/6.9))²`;
/// * `503`: Prandtl-Karman, `0.25/(0.79 ln Re − 1.64)²`;
/// * `504`: Nikuradse, `0.25(0.0032 + 0.221 Re^-0.237)` if Re ≥ 1e5,
///   otherwise `0.25·0.3164 Re^-0.25`.
///
/// Neither the single-phase nor the two-phase EVAP routine has a laminar branch.
pub fn friction_factor(mode: i32, re: f64) -> f64 {
    match mode {
        502 => {
            let x = 1.8 * (re / 6.9).log10();
            0.25 / (x * x)
        }
        503 => {
            let x = 0.79 * re.ln() - 1.64;
            0.25 / (x * x)
        }
        504 => {
            if re >= 100000.0 {
                0.25 * (0.0032 + 0.221 * re.powf(-0.237))
            } else {
                0.25 * 0.3164 * re.powf(-0.25)
            }
        }
        _ => 0.079 * re.powf(-0.25),
    }
}

/// Single-phase pressure drop with a selectable friction law.
#[allow(clippy::too_many_arguments)]
pub fn single_phase_dp_mode(
    mode: i32,
    table: &Table,
    p: f64,
    h: f64,
    mdot: f64,
    d: f64,
    length: f64,
) -> Result<f64, String> {
    let f = table
        .ph_flash(p, h, table.pc)
        .map_err(|e| format!("PHFLSH(single-phase dp): {}", e.0))?;
    let rho = table.mm / f.vv;
    let (mu, _) = table
        .trnprp(f.t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP(single-phase dp): {}", e.0))?;
    let g = mdot / (0.25 * std::f64::consts::PI * d * d);
    let re = g * d / mu;
    let fric = friction_factor(mode, re);
    // 0.5·4·f·G²·L/(ρ·d)/1000 (Fanning f).
    let dp = 0.5 * 4.0 * fric * g * g * length / (rho * d) / 1000.0;
    if crate::knob_set!("DP1_TRACE") {
        eprintln!("DP1 p={p:.6} h={:.6} t={:.6} g={g:.6} len={length:.6} vv={:.6} mu={mu:.6e} dp={dp:.8}", h / table.mm, f.t, f.vv);
    }
    Ok(dp)
}

/// Acceleration pressure drop.
///
/// `g` mass flux (kg/m² s), `mm` molar mass (g/mol), `x_in`/`x_out`
/// qualities, `vl`/`vv` specific volumes (L/mol), `v_in` specific volume
/// at the inlet (m³/kg). Returns kPa.
pub fn accel_dp(g: f64, ml: f64, mv: f64, _x_in: f64, x_out: f64, vl: f64, vv: f64, v_in: f64) -> f64 {
    let v_out = if x_out < 1.0e-5 {
        vl / ml
    } else if x_out >= f32c(0.99999) {
        vv / mv
    } else {
        (1.0 - x_out) * vl / ml + vv / mv * x_out
    };
    g * g * (v_out - v_in) / 1000.0
}

/// Bend pressure drop, homogeneous model.
///
/// `g` mass flux (kg/m² s), `x` quality, `rho_l`/`rho_v` densities
/// (kg/m³). Returns kPa.
///
/// MSH over π/2·R multiplied by the two-phase
/// bend correlation; single-phase friction over R otherwise. `h` is
/// the molar enthalpy (J/mol), used only outside two-phase.
/// `bend_type` is the type passed by EVAP to the single-phase
/// branch (2 for one bend in two of the grooved tubes, 1 otherwise);
/// the two-phase branch always calls MSH with type 1.
pub fn bend_dp(
    table: &Table,
    p: f64,
    t: f64,
    x: f64,
    g: f64,
    d: f64,
    r_bend: f64,
    h: f64,
    bend_type: i32,
) -> Result<f64, String> {
    if !(1.0e-5..=0.99999).contains(&x) {
        // Single-phase branches: friction over a length equal to the bend
        // RADIUS, properties of the flashed state (P, h).
        let vapor = x > 0.5;
        let f = table
            .ph_flash(p, h, table.pc)
            .map_err(|e| format!("PHFLSH(single-phase bend): {}", e.0))?;
        let v = if vapor { f.vv } else { f.vl };
        let (mu, _) = table
            .trnprp(f.t, p, table.pc, vapor)
            .map_err(|e| format!("TRNPRP(single-phase bend): {}", e.0))?;
        let re = g * d / mu;
        let fric = friction_factor(501, re);
        let rho = table.mm / v;
        let dp = 0.5 * 4.0 * fric * g * g * r_bend / (rho * d) / 1000.0
            * single_phase_groove_mult(d, bend_type);
        if crate::knob_set!("BEND_TRACE") {
            eprintln!("BEND1 p={p:.4} h={:.4} v={v:.6} mu={mu:.6e} r={r_bend:.6} type={bend_type} dp={dp:.8}", h / table.mm);
        }
        return Ok(dp);
    }
    let f = table
        .pq_flash(p, x.clamp(1.0e-4, 0.9999), table.pc)
        .map_err(|e| format!("PQFLSH(bend): {}", e.0))?;
    let (mu_v, _) = table
        .trnprp(t, p, table.pc, true)
        .map_err(|e| format!("TRNPRP(bend): {}", e.0))?;

    // Equivalent length pi/2 * R, then multiplier
    // 0.0065 Re^0.54 ((1-x)/x)^0.21 (rhov/rhol)^-0.34 (R/d)^-0.67.
    let l_eq = 0.5 * std::f64::consts::PI * r_bend;
    let dp_msh = msh_dp(table, p, t, x, x, g, d, l_eq, 1)?;
    let xc = x.clamp(0.01, 0.995);
    let re_x = g * x * d / mu_v;
    let mult = f32c(0.0065)
        * re_x.powf(f32c(0.54))
        * ((1.0 - xc) / xc).powf(f32c(0.21))
        * (f.vv / f.vl).powf(f32c(0.34)) // EVAP: molar volume ratio, without phase M
        * (r_bend / d).powf(f32c(-0.67));
    Ok(mult * dp_msh)
}

/// Single-phase Nusselt number (Dittus-Boelter or 4.364 in laminar).
pub fn dittus(re: f64, pr: f64) -> f64 {
    if re < 2000.0 {
        4.364
    } else {
        0.023 * re.powf(0.8) * pr.powf(0.4)
    }
}

/// Single-phase coefficient in kW/(m² K).
pub fn h_single(mu: f64, cp: f64, k: f64, mdot: f64, d: f64, tube_type: i32) -> f64 {
    let g = mdot / (0.25 * std::f64::consts::PI * d * d);
    let re = g * d / mu;
    let pr = mu * cp / k;
    let mut nu = dittus(re, pr);
    if tube_type == 2 {
        nu *= 1.9;
    }
    nu * k / d
}

/// Single-phase coefficient with the type 3 (micro-fin) branch.
///
/// EVAP computes the single-phase h: Dittus-Boelter for smooth/
/// grooved tubes, and a microfin correlation for `tube_type == 3`.
/// The `Re >= 10000` branch is
/// `h = k (0.769/ac8 + 1) 0.023 Re^0.8 Pr^0.4 d88 d90^0.2 / Di`;
/// the `Re < 3500` branch is the low-speed correlation; between the two,
/// EVAP interpolates linearly.
#[allow(clippy::too_many_arguments)]
pub fn h_single_mf(
    mu: f64,
    cp: f64,
    k: f64,
    mdot: f64,
    d: f64,
    length: f64,
    tube_type: i32,
    mf_height: f64,
    mf_angle: f64,
) -> f64 {
    if tube_type != 3 || mf_height <= 0.0 || mf_angle <= 0.0 {
        return h_single(mu, cp, k, mdot, d, tube_type);
    }
    let g = mdot / (0.25 * std::f64::consts::PI * d * d);
    let re = g * d / mu;
    let pr = mu * cp / k;
    let r = 2.0 * mf_height / d;
    let pi32 = f32c(std::f32::consts::PI);
    let theta = pi32 - 2.0 * r;
    let d88 = pi32 / theta;
    let d90 = (5.1415927 - r) / theta;

    let high = |re_h: f64| -> f64 {
        k * (f32c(0.769) / mf_angle + 1.0)
            * f32c(0.023)
            * re_h.powf(f32c(0.8))
            * pr.powf(f32c(0.4))
            * d88.powf(f32c(0.8))
            * d90.powf(f32c(0.2))
            / d
    };
    let low = |re_l: f64| -> f64 {
        let a = (re_l / mf_angle.sqrt())
            * d88
            * ((std::f64::consts::PI / (2.0 * mf_angle)).powi(2) + 1.0).sqrt();
        let b = mdot * cp / (length * k);
        let term1 = f32c(0.0951) * b.powf(f32c(0.894));
        let term2 = 6.413e-9 * (pr.powf(f32c(0.391)) * a).powf(f32c(3.835));
        let y = (1.0 + term1).sqrt() * (1.0 + term1).powi(2) + term2;
        k * (y * y).powf(f32c(0.2)) * f32c(4.612) / d
    };

    if re >= 10000.0 {
        high(re)
    } else if re < 3500.0 {
        low(re)
    } else {
        let lo = low(3500.0);
        let hi = high(10000.0);
        lo + (hi - lo) * (re - 3500.0) / 6500.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evap::table::Table;

    #[test]
    fn bend_matches_evap() {
        // EVAP value: first bend of the warm case.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let dp = bend_dp(
            &tb,
            1225.5482893942053,
            286.6188263433513,
            0.21426404179471656,
            282.9697591625014,
            0.00882,
            0.0254,
            0.0,
            1,
        )
        .expect("bend");
        eprintln!("dp bend = {dp:.12} kPa (EVAP 0.151471231167)");
        assert!((dp - 0.15147123116671615).abs() / 0.15147123116671615 < 1.0e-6);
    }

    #[test]
    fn msh_matches_evap_low_and_mid_quality() {
        // EVAP values: two-phase section of the warm case, x=0.2 then
        // x=0.648. The MSH formula must be exact over the whole range.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let low = msh_dp(
            &tb,
            1226.6468590504442,
            286.6499938964844,
            0.19999999999999996,
            0.20350612705735094,
            282.96975546841406,
            0.00882,
            0.3,
            1,
        )
        .expect("MSH x=0.2");
        assert!(
            (low - 0.24859807697009484).abs() / 0.24859807697009484 < 1.0e-6,
            "low={low}"
        );
        let mid = msh_dp(
            &tb,
            1191.9822289817316,
            285.66359833934115,
            0.6000784546643801,
            0.6089501723667025,
            282.96975546841406,
            0.00882,
            0.3,
            1,
        )
        .expect("MSH x=0.60");
        assert!(
            (mid - 0.6715971134401854).abs() / 0.6715971134401854 < 1.0e-6,
            "mid={mid}"
        );
    }

    #[test]
    fn single_phase_friction_branches() {
        let re = 1.0e5;
        let f5 = friction_factor(501, re);
        let f6 = friction_factor(502, re);
        let f7 = friction_factor(503, re);
        let f8 = friction_factor(504, re);
        assert!((f5 - 0.004443).abs() < 1e-5);
        assert!((f6 - 0.004459).abs() < 1e-5);
        assert!((f7 - 0.004498).abs() < 1e-5);
        assert!((f8 - 0.004408).abs() < 1e-5);
    }

    #[test]
    fn type3_single_phase_matches_evap() {
        // Values of EVAP run with tube type 3 enabled.
        let cases = [
            // Re ≈ 217 048, high branch.
            (
                1.399_979_393_568_609_3,
                1.149_879_866_734_120_8e-5,
                1.242_042_021_766_592_6e-5,
                0.017_288_888_888_888_89,
                1.922_784_638_063_711_2,
            ),
            // Re ≈ 3 508, intermediate branch (3500–10000).
            (
                1.410_703_266_640_981_3,
                1.143_051_997_470_658_5e-5,
                1.239_743_008_413_069e-5,
                0.000_277_777_777_777_777_8,
                12.142_403_537_599_503,
            ),
            // Re ≈ 3 271, low branch.
            (
                1.366_890_218_990_622,
                1.225_978_875_172_535_4e-5,
                1.326_073_822_791_546_2e-5,
                0.000_277_777_777_777_777_8,
                11.519_865_584_994_236,
            ),
        ];
        for (cp, mu, k, mdot, want) in cases {
            let h = h_single_mf(mu, cp, k, mdot, 0.00882, 1.2, 3, 0.0002, 0.5);
            assert!((h - want).abs() / want < 1.0e-6, "h = {h}, expected {want}");
        }
    }

    #[test]
    fn type3_single_phase_high_re() {
        let h3 = h_single_mf(1.2e-5, 0.9, 0.012, 0.02, 0.00882, 1.2, 3, 0.0002, 0.5);
        let h1 = h_single(1.2e-5, 0.9, 0.012, 0.02, 0.00882, 1);
        assert!(h3.is_finite() && h3 > 0.0);
        assert!(h3 > 1.5 * h1, "h3={h3}, h1={h1}");
    }

    #[test]
    fn type3_single_phase_low_re_is_finite() {
        let h3 = h_single_mf(1.2e-5, 0.9, 0.012, 0.0005, 0.00882, 1.2, 3, 0.0002, 0.5);
        assert!(h3.is_finite() && h3 > 0.0);
    }

    #[test]
    fn type3_requires_microfin_params() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let err = jung_didion_mf(&tb, 800.0, 0.20, 0.25, 0.05, 0.00882, 0.3, 3, 0.0, 0.0)
            .expect_err("missing parameters");
        assert!(err.contains("microfin"));
    }

    #[test]
    fn type3_microfin_branch_is_finite() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let (h1, _) = jung_didion(&tb, 800.0, 0.20, 0.25, 0.05, 0.00882, 0.3, 1).expect("type 1");
        let (h3, _) = jung_didion_mf(&tb, 800.0, 0.20, 0.25, 0.05, 0.00882, 0.3, 3, 0.0002, 0.5)
            .expect("type 3");
        assert!(h3.is_finite() && h3 > 0.0);
        assert!(h3 >= h1);
    }
}
