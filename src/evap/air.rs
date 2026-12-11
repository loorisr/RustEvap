//! Air side of EVAP 5.0: saturation vapor pressure, humid air
//! properties, Schmidt fin efficiency and the Wang, Jang and
//! Chiou (1999) correlation for wavy fins.
//!
//! The constants are single precision (REAL*4) values, converted to f64
//! exactly as EVAP does.

/// Converts a single precision (REAL*4) constant to f64.
const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Freezing point used by EVAP (REAL*4 273.15).
pub const T_FREEZE: f64 = f32c(273.15);

/// Conversion factor W/(m² K) -> kW/(m² K).
pub const W_TO_KW: f64 = 1.0e-3;

// ---------------------------------------------------------------------------
// Water saturation vapor pressure (ASHRAE, Hyland & Wexler)
// ---------------------------------------------------------------------------

/// Saturation vapor pressure of water or ice, in kPa.
///
/// ASHRAE formula, T in K. Above 273.15 K the correlation
/// for liquid water is used, below it the one for ice.
pub fn psat(t: f64) -> f64 {
    let ln_p = if t >= T_FREEZE {
        // Liquid water.
        let t2 = t * t;
        (f32c(4.1764768e-5) * t + f32c(-4.8640239e-2)) * t
            // -5800.2206 in single precision is -5800.22021484375.
            + -5800.22021484375 / t
            + f32c(1.3914993)
            + f32c(6.5459673) * t.ln()
            + f32c(-1.4452093e-8) * t * t2
    } else {
        // Ice.
        let t2 = t * t;
        (f32c(6.2215701e-7) * t + f32c(-9.677843e-3)) * t
            + f32c(-5674.5359) / t
            + f32c(6.3925247)
            + f32c(2.0747825e-9) * t * t2
            + f32c(4.1635019) * t.ln()
            + t2 * t2 * f32c(-9.484024e-13)
    };
    ln_p.exp() / 1000.0
}

// ---------------------------------------------------------------------------
// Humid air properties
// ---------------------------------------------------------------------------

/// Calculation direction of the humid air properties.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AirMode {
    /// Input: relative humidity; output: mixing ratio.
    FromRh,
    /// Input: mixing ratio; output: relative humidity.
    FromW,
}

/// Humid air properties computed by EVAP.
#[derive(Clone, Copy, Debug)]
pub struct AirProps {
    /// Relative humidity (-).
    pub rh: f64,
    /// Mixing ratio (kg vapor / kg dry air).
    pub w: f64,
    /// Specific heat of humid air (kJ/kg K).
    pub cp: f64,
    /// Humid air constant (kJ/kg K).
    pub r: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Thermal conductivity (kW/m K).
    pub k: f64,
}

/// Humid air properties.
///
/// `mode = FromRh`: `w_in` is ignored, `rh_in` is the relative humidity.
/// `mode = FromW`: `rh_in` is ignored, `w_in` is the mixing ratio.
pub fn air_props(mode: AirMode, t: f64, p: f64, rh_in: f64, w_in: f64) -> AirProps {
    let pws = psat(t);
    let (rh, w) = match mode {
        AirMode::FromRh => {
            let w = if rh_in <= f32c(1.0e-5) {
                0.0
            } else {
                let pw = pws * rh_in;
                (f32c(0.622) * pw) / (p - pw)
            };
            (rh_in, w)
        }
        AirMode::FromW => {
            let rh = ((p * w_in) / (f32c(0.622) + w_in)) / pws;
            (rh, w_in)
        }
    };

    // EVAP converts the temperature to °R with (T - 273.15)*9/5 + 492.
    let tr = ((t - T_FREEZE) * 9.0) / 5.0 + 492.0;

    // Specific heat of dry air, Btu/(lb °F).
    let cp_sec = ((f32c(5.7678569e-8) - f32c(1.4930560e-11) * tr) * tr
        + f32c(-4.2045631e-5))
        * tr
        + f32c(0.24787860);

    // Specific heat of humid air, kJ/(kg K).
    let cp = ((cp_sec + f32c(0.444) * w) / (1.0 + w)) * f32c(4.1868);

    // Humid air constant.
    let r = ((f32c(85.76) * w + f32c(53.34)) / (1.0 + w)) * f32c(0.00538);

    // Dynamic viscosity, Pa s.
    let mu = (((f32c(6.25e-12) * tr - f32c(2.9464e-8)) * tr + f32c(8.7157e-5)) * tr
        + f32c(0.0055029))
        * f32c(4.133789e-4);

    // Thermal conductivity, kW/(m K).
    let k = (((f32c(1.239e-12) * tr - f32c(8.253e-9)) * tr + f32c(3.268e-5)) * tr
        + f32c(-2.853e-4))
        * f32c(1.7307349e-3);

    AirProps { rh, w, cp, r, mu, k }
}

/// Mixing ratio from relative humidity.
pub fn w_from_rh(t: f64, rh: f64, p: f64) -> f64 {
    air_props(AirMode::FromRh, t, p, rh, 0.0).w
}

/// Relative humidity from mixing ratio.
pub fn rh_from_w(t: f64, w: f64, p: f64) -> f64 {
    air_props(AirMode::FromW, t, p, 0.0, w).rh
}

// ---------------------------------------------------------------------------
// Adiabatic mixing of two humid air streams
// ---------------------------------------------------------------------------

/// Result of [`mix_air`].
#[derive(Clone, Copy, Debug)]
pub struct AirMix {
    /// Mixed humid air flow rate (kg/s).
    pub m: f64,
    /// Temperature (K).
    pub t: f64,
    /// Mixing ratio (kg/kg).
    pub w: f64,
    /// Condensed water (fog) (kg/s).
    pub condensate: f64,
}

/// Saturation pressure (psia) of the air mixing routine, `t_f` in °F.
fn psat_psia_mix(t_f: f64) -> f64 {
    let x = 1000.0 / (f32c(459.67) + t_f);
    (x * ((f32c(0.17829) * x - f32c(1.6896)) * x - f32c(5.0988)) + f32c(13.4353)).exp()
}

/// Mixing of two humid air streams
/// (`m1`, `m2` in kg/s of humid air, `t1`, `t2` in K, `w1`, `w2` in kg/kg)
/// at pressure `p` (kPa). EVAP computes in imperial units; in case of
/// supersaturation, the temperature is found by secant (at most 20
/// iterations) and the excess water is returned as condensate.
#[allow(clippy::too_many_arguments)]
pub fn mix_air(p: f64, m1: f64, t1: f64, w1: f64, m2: f64, t2: f64, w2: f64) -> AirMix {
    let lb = f32c(2.205);
    let p_psia = p / f32c(6.893);
    let m1l = m1 * lb;
    let m2l = m2 * lb;
    let t1f = (t1 - T_FREEZE) * 9.0 / 5.0 + 32.0;
    let t2f = (t2 - T_FREEZE) * 9.0 / 5.0 + 32.0;
    let c_a = f32c(0.24);
    let c_v = f32c(0.444);
    let hfg = 1061.0;
    let d1 = m1l / (1.0 + w1);
    let d2 = m2l / (1.0 + w2);
    let dry = d1 + d2;
    let h_tot = (c_a * t1f + (c_v * t1f + hfg) * w1) * d1 + (c_a * t2f + (c_v * t2f + hfg) * w2) * d2;
    let water = d1 * w1 + d2 * w2;
    let hot = t1f > 212.0 || t2f > 212.0;
    let mut w_mix = if hot { 0.0 } else { water / dry };
    let mut t_f = (h_tot / dry - hfg * w_mix) / (c_v * w_mix + c_a);
    let ws_of = |tf: f64| {
        if hot {
            0.0
        } else {
            let ps = psat_psia_mix(tf);
            f32c(0.62198) * ps / (p_psia - ps)
        }
    };
    let mut cond = 0.0;
    if w_mix >= ws_of(t_f) + f32c(1.0e-4) {
        // Supersaturation: search for T such that enthalpy is
        // conserved with saturated air and condensed water.
        let mut t_prev = 0.0;
        let mut r_prev = 0.0;
        let mut t_next = t_f + 1.0;
        let mut ws = 0.0;
        let mut converged = false;
        for it in 1..=20 {
            t_f = t_next;
            ws = ws_of(t_f);
            cond = water - dry * ws;
            let r = (h_tot - (f32c(1.002) * t_f - f32c(32.01)) * cond)
                - (c_a * t_f + (c_v * t_f + hfg) * ws) * dry;
            if (r / h_tot).abs() < f32c(1.0e-5) {
                converged = true;
                break;
            }
            let step = if it == 1 {
                if r >= 0.0 {
                    0.2
                } else {
                    -0.2
                }
            } else {
                -((t_prev - t_f) * r / (r_prev - r))
            };
            t_prev = t_f;
            r_prev = r;
            t_next = t_f + step;
        }
        if !converged {
            t_f = t_next;
        }
        w_mix = ws;
    }
    AirMix {
        m: dry * (w_mix + 1.0) / lb,
        t: T_FREEZE + 5.0 * (t_f - 32.0) / 9.0,
        w: w_mix,
        condensate: cond / lb,
    }
}

// ---------------------------------------------------------------------------
// Schmidt fin efficiency
// ---------------------------------------------------------------------------

/// Schmidt fin efficiency.
///
/// `pt` transverse pitch, `pl` longitudinal pitch, `d_out` tube outside
/// diameter, `tf` fin thickness, `k_fin` fin conductivity
/// (kW/m K), `h` air-side heat transfer coefficient (kW/m² K).
pub fn fin_efficiency(pt: f64, pl: f64, d_out: f64, tf: f64, k_fin: f64, h: f64) -> f64 {
    let xm = pt * 0.5;
    let xl = (pl * pl + xm * xm).sqrt() * 0.5;
    let r = 0.5 * d_out;

    let lo = xm.min(xl);
    let hi = xm.max(xl);

    // psi = 1.27 (XM'/r) sqrt(XL'/XM' - 0.3)
    let psi = (lo / r) * f32c(1.27) * (hi / lo - f32c(0.3)).sqrt();

    // m = sqrt(2 h / (k tf)) r (psi - 1) (1 + 0.35 ln psi)
    let m = ((2.0 * h) / (k_fin * tf)).sqrt()
        * r
        * (psi - 1.0)
        * (1.0 + psi.ln() * f32c(0.35));

    m.tanh() / m
}

// ---------------------------------------------------------------------------
// Wang, Jang & Chiou (1999) correlation, wavy fin
// ---------------------------------------------------------------------------

/// Geometric and operating parameters of the Wang correlation.
#[derive(Clone, Copy, Debug)]
pub struct WangInput {
    /// Tube outside diameter (m).
    pub d_out: f64,
    /// Transverse pitch (m).
    pub pt: f64,
    /// Longitudinal pitch (m).
    pub pl: f64,
    /// Fin pitch (m).
    pub fp: f64,
    /// Fin thickness (m).
    pub tf: f64,
    /// Tube length (m).
    pub length: f64,
    /// Wave pitch (m), 1.08 mm in EVAP.
    pub pd: f64,
    /// Wave width (m), 4.58 mm in EVAP.
    pub xf: f64,
    /// Number of rows.
    pub n_rows: f64,
    /// Tube air mass flow rate (kg/s).
    pub m_air: f64,
    /// Air dynamic viscosity (Pa s).
    pub mu: f64,
    /// Air specific heat (kJ/kg K).
    pub cp: f64,
    /// Air thermal conductivity (kW/m K).
    pub k: f64,
    /// Local velocity factor k_band (1.266 for tube 1, 1 elsewhere).
    pub k_band: f64,
}

/// Air-side heat transfer coefficient of a wavy fin, in kW/(m² K).
///
/// Wang, Jang and Chiou (1999), with Pd and Xf hard-coded
/// in EVAP.
pub fn wang_h(inp: &WangInput) -> f64 {
    let dc = f32c(2.0) * inp.tf + inp.d_out;
    let lf = inp.length - inp.tf * (inp.length / inp.fp);

    // Minimum free-flow area, corrected by k_band.
    let amin = (inp.pt - dc) * lf * inp.k_band;

    // Total heat transfer area, with the wave angle.
    let theta = (inp.pd / inp.xf).atan();
    let atot = f32c(2.0)
        * (inp.pl / theta.cos() * inp.pt - std::f64::consts::PI / 4.0 * dc * dc)
        * inp.length
        / inp.fp
        + std::f64::consts::PI * inp.d_out * lf;

    let dh = 4.0 * amin * inp.pl / atot;
    let g = inp.m_air / amin;
    let re = dc * g / inp.mu;

    let ln_re = re.ln();
    let j1 = f32c(-0.229)
        + f32c(0.115)
            * (inp.fp / dc).powf(f32c(0.6))
            * (inp.pl / dh).powf(f32c(0.54))
            * inp.n_rows.powf(f32c(-0.284))
            * (0.5 * inp.pd / inp.xf).ln();
    let j2 = f32c(-0.251)
        + f32c(0.232) * inp.n_rows.powf(f32c(1.37)) / (ln_re - f32c(2.303));
    let j3 = f32c(-0.439)
        * (inp.fp / dh).powf(f32c(0.09))
        * (inp.pl / inp.pt).powf(f32c(-1.75))
        * inp.n_rows.powf(f32c(-0.93));
    let j4 = f32c(0.502) * (ln_re - f32c(2.54));

    let pr = inp.mu * inp.cp / inp.k;

    f32c(0.324)
        * re.powf(j1)
        * (inp.fp / inp.pl).powf(j2)
        * (inp.pd / inp.xf).powf(j3)
        * (inp.pl / inp.pt).powf(j4)
        * inp.n_rows.powf(f32c(0.428))
        * g
        * inp.cp
        / pr.powf(f32c(0.66667))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    #[test]
    fn psat_matches_evaps() {
        // Reference values computed by EVAP.
        assert!(close(psat(293.15), 2.3388034236914863, 1e-12));
        assert!(close(psat(256.6499938964844), 0.14381713298822338, 1e-12));
    }

    #[test]
    fn air_props_matches_evap() {
        // Mode 1, T = 293.15 K, P = 98.5 kPa, RH = 0.8.
        let a = air_props(AirMode::FromRh, 293.15, 98.5, 0.8, 0.0);
        assert!(close(a.w, 0.01204389012735412, 1e-12));
        assert!(close(a.cp, 1.0131786420221518, 1e-12));
        assert!(close(a.r, 0.28904489139432815, 1e-12));
        assert!(close(a.mu, 1.8282795248190866e-5, 1e-12));
        assert!(close(a.k, 2.5703688478366038e-5, 1e-12));

        // Mode 2: W = 0.005084891883849489 -> RH.
        let b = air_props(AirMode::FromW, 270.33749618530265, 98.5, 0.0, 0.005084891883849489);
        assert!(close(b.rh, 1.6515104573497166, 1e-12));
    }

    #[test]
    fn fin_efficiency_matches_evap() {
        // First geometry of the Coil1 coil.
        let eta = fin_efficiency(0.0254, 0.022, 0.00952, 0.0001, 0.237, 0.01601660258360364);
        assert!(close(eta, 0.9405327784424597, 1e-12));
    }

    #[test]
    fn wang_matches_evap() {
        // First call of the reference point.
        let inp = WangInput {
            d_out: 0.00952,
            pt: 0.0254,
            pl: 0.022,
            fp: 0.0016,
            tf: 0.0001,
            length: 1.2,
            pd: 0.00108,
            xf: 0.00458,
            n_rows: 3.0,
            m_air: 0.0055485751797895244,
            mu: 1.7228956465924662e-5,
            cp: 1.0064755129199048,
            k: 2.3908398948694507e-5,
            k_band: 1.0,
        };
        let h = wang_h(&inp);
        assert!(close(h, 0.01601660258360364, 1e-7));

        // Tube 1: k_band = 1.2661416929133857.
        let inp1 = WangInput {
            m_air: 0.007394459169297494,
            k_band: 1.2661416929133857,
            ..inp
        };
        assert!(close(wang_h(&inp1), 0.01907800360147735, 1e-7));
    }
}
