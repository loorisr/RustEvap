//! Thome - El Hajal - Cavallini condensation model (correlation 3 of EVAP-COND).
//!
//! Flow pattern map of El Hajal and Thome (with its minimum searches) and
//! heat transfer coefficient, with the log-mean void fraction and Biberg's
//! stratified angle.
//!
//! Units follow EVAP-COND: densities in mol/L, molar mass in g/mol,
//! viscosities in Pa s, conductivities in W/m K, cp in J/mol K, enthalpies
//! in J/mol, surface tension in N/m, G in kg/m² s, heat flux in kW/m²;
//! the coefficient is returned in kW/m² K.
//!
//! Departures from EVAP-COND, both fixing defects of the original:
//! - EVAP-COND leaves the tube inclination undefined (a
//!   value near 92.7 rad in practice, i.e. cos β of either sign close to
//!   zero, giving NaN thresholds when negative); the map here uses a
//!   horizontal tube, cos β = 1 (`COND_THOME_ANGLE` overrides it, in
//!   radians);
//! - in bubbly flow EVAP-COND falls into the stratified formula and returns
//!   NaN; the convective (annular) coefficient is used instead.

// Single-precision π as stored by EVAP-COND: kept on purpose so the
// results stay bit-identical, hence the lint is allowed.
#[allow(clippy::approx_constant)]
const PI: f64 = 3.1415927;
const PI2: f64 = 9.86960469269329;
const A4: f64 = 0.785398175;
const G0: f64 = 9.81;

const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Flow regime of the map.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Regime {
    Stratified,
    StratifiedWavy,
    Intermittent,
    Bubbly,
    Annular,
    Mist,
}

/// Fluid state for the model.
#[derive(Clone, Copy, Debug)]
pub struct State {
    pub x: f64,
    /// Mass flux (kg/m² s) and heat flux (kW/m²).
    pub g: f64,
    pub q_flux: f64,
    /// Saturated liquid and vapour enthalpies (J/mol).
    pub h_l: f64,
    pub h_v: f64,
    /// Densities (mol/L).
    pub rho_l: f64,
    pub rho_v: f64,
    /// Viscosities (Pa s) and liquid conductivity (W/m K).
    pub mu_l: f64,
    pub mu_v: f64,
    pub k_l: f64,
    /// Liquid cp (J/mol K), surface tension (N/m), molar mass (g/mol).
    pub cp_l: f64,
    pub sigma: f64,
    pub mm: f64,
    /// Inner diameter (m).
    pub d: f64,
}

/// Log-mean void fraction (homogeneous / Rouhani-Axelsson).
pub fn void(x: f64, g: f64, rho_l: f64, rho_v: f64, sigma: f64, mm: f64) -> f64 {
    if x >= 1.0 {
        return 1.0;
    }
    if x <= 0.0 {
        return 0.0;
    }
    let e_h = 1.0 / ((1.0 - x) / x * (rho_v / rho_l) + 1.0);
    let rl = rho_l * mm;
    let rv = rho_v * mm;
    let t = (G0 * sigma * (rho_l - rho_v) * mm).powf(0.25);
    let e_ra = (x / rv)
        / ((1.0 + f32c(0.12) * (1.0 - x)) * ((1.0 - x) / rl + x / rv)
            + f32c(1.18) * (1.0 - x) * t / (rl.sqrt() * g));
    (e_h - e_ra) / (e_h / e_ra).ln()
}

/// Stratified angle (rad) from the void fraction (Biberg).
pub fn strat_angle(eps: f64) -> f64 {
    let a = 1.0 - eps;
    let c3 = f32c(0.33333334);
    let s = PI * a + 1.6765392272938602 * (1.0 - 2.0 * a + a.powf(c3) - eps.powf(c3))
        - eps * a * (1.0 - 2.0 * a) * (1.0 + 4.0 * (a * a + eps * eps)) / 200.0;
    6.2831854 - 2.0 * s
}

struct Geo {
    h_ld: f64,
    p_id: f64,
    a_ld: f64,
    a_vd: f64,
}

struct Map<'a> {
    s: &'a State,
    cos_b: f64,
}

impl Map<'_> {
    fn geo(&self, x: f64) -> Geo {
        let s = self.s;
        let eps = void(x, s.g, s.rho_l, s.rho_v, s.sigma, s.mm);
        let th = strat_angle(eps);
        let half = PI - 0.5 * th;
        Geo {
            h_ld: 0.5 * (1.0 - half.cos()),
            p_id: half.sin(),
            a_ld: A4 * (1.0 - eps),
            a_vd: A4 * eps,
        }
    }

    fn g_wavy(&self, x: f64) -> f64 {
        if x >= 1.0 {
            return -999.0;
        }
        let s = self.s;
        let q = self.geo(x);
        let (d, mm) = (s.d, s.mm);
        let t1 = (G0 * d * d * s.rho_l * mm / s.sigma).powf(f32c(-1.023));
        let num = 156.96 * q.a_vd.powi(3) * d * s.rho_l * mm * (s.rho_v * mm);
        let den = PI2 * x * x * (1.0 - (2.0 * q.h_ld - 1.0).powi(2)).sqrt();
        let br = PI2 / (25.0 * q.h_ld * q.h_ld) * t1 + 1.0 / self.cos_b;
        (num / den * br).sqrt() + 50.0 - 75.0 * (-(x * x - f32c(0.97)).powi(2) / (x * (1.0 - x))).exp()
    }

    fn g_mist(&self, x: f64) -> f64 {
        if x >= 1.0 {
            return -999.0;
        }
        let s = self.s;
        let q = self.geo(x);
        let (d, mm) = (s.d, s.mm);
        let xi = 1.138 + 2.0 * (PI / (q.a_ld * 1.5)).log10();
        ((75340.8 * q.a_vd * q.a_vd * d * s.rho_l * mm * s.rho_v * mm) / ((PI2 / (xi * xi)) * x * x)
            / ((G0 * d * d * s.rho_l * mm) / s.sigma))
            .sqrt()
    }

    fn g_strat(&self, x: f64) -> f64 {
        let s = self.s;
        let q = self.geo(x);
        let mm = s.mm;
        let v = (0.5023866789 * s.mu_l * 1.0e6 * q.a_vd * q.a_vd * q.a_ld * self.cos_b
            * (s.rho_l - s.rho_v)
            * s.rho_v
            * mm
            * mm)
            / (31.006278054450984 * x * x * (1.0 - x));
        v.powf(f32c(0.33333334)) + 20.0 * x
    }

    fn g_bubbly(&self, x: f64) -> f64 {
        let s = self.s;
        let q = self.geo(x);
        let (d, mm) = (s.d, s.mm);
        let v = (2511.36 * q.a_ld * q.a_ld * q.a_vd * d.powf(1.25) * self.cos_b * (s.rho_l - s.rho_v)
            * s.rho_l
            * mm
            * mm)
            / ((1.0 - x).powf(1.75) * 3.1227429247681573 * s.mu_l.powf(0.25) * q.p_id);
        v.powf(f32c(0.5714286))
    }

    /// Quality of the minimum of `f` above `x0` (mist and wavy
    /// threshold searches): damped secant on the slope, from
    /// the middle of [x0, 0.999]; `None` when the slopes at both ends
    /// have the same sign.
    fn minimum(&self, f: fn(&Self, f64) -> f64, x0: f64) -> Option<f64> {
        let slope = |x: f64| (f(self, x + 1.0e-6) - f(self, x)) / 1.0e-6;
        if slope(x0) * slope(f32c(0.999)) > 0.0 {
            return None;
        }
        let mut relax = 0.5;
        let (mut st, mut it) = (0, 0usize);
        let (mut cc, mut prev, mut s_prev) = (0.0, 0.0, 0.0);
        loop {
            let mid = (x0 + f32c(0.999)) * 0.5;
            let mid2 = 0.01 + mid;
            loop {
                if st == 0 {
                    cc = mid;
                } else if st == 1 {
                    cc = mid2;
                    st = 2;
                }
                let s = slope(cc);
                it += 1;
                if !s.is_finite() || it > 5000 {
                    return None;
                }
                if it % 50 == 0 {
                    break;
                }
                if st == 0 {
                    prev = cc;
                    st = 1;
                    s_prev = s;
                    continue;
                }
                if s.abs() <= 0.001 {
                    return Some(cc);
                }
                let dx = cc - prev;
                prev = cc;
                cc -= dx * relax * s / (s - s_prev);
                s_prev = s;
            }
            relax *= 0.5;
        }
    }
}

/// Map thresholds at the state's quality.
#[derive(Clone, Copy, Debug)]
pub struct Thresholds {
    pub x_ia: f64,
    pub g_wavy: f64,
    pub g_strat: f64,
    pub g_mist: f64,
    pub g_bubbly: f64,
    pub regime: Regime,
}

fn cos_beta() -> f64 {
    crate::knob_var!("COND_THOME_ANGLE")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
        .map(f64::cos)
        .unwrap_or(1.0)
}

/// Flow regime and thresholds.
pub fn flow_map(s: &State) -> Thresholds {
    let m = Map { s, cos_b: cos_beta() };
    let x = s.x;
    let x_ia = 1.0
        / (f32c(0.2914) * (s.rho_v / s.rho_l).powf(f32c(-0.5714286)) * (s.mu_l / s.mu_v).powf(f32c(-0.14285715))
            + 1.0);
    let g_wavy = match m.minimum(Map::g_wavy, x_ia) {
        None => {
            if x < 1.0 {
                m.g_wavy(x)
            } else {
                0.0
            }
        }
        Some(xm) => m.g_wavy(if x < xm { x } else { xm }),
    };
    let g_mist = match m.minimum(Map::g_mist, x_ia) {
        Some(xm) if x >= xm => m.g_mist(xm),
        _ => m.g_mist(x),
    };
    let g_strat = m.g_strat(x);
    let g_bubbly = m.g_bubbly(x);
    let g = s.g;
    let regime = if x > 0.0 && x < x_ia {
        if g < g_strat {
            Regime::Stratified
        } else if g < g_wavy {
            Regime::StratifiedWavy
        } else if g < g_bubbly {
            Regime::Intermittent
        } else {
            Regime::Bubbly
        }
    } else if g < g_strat {
        Regime::Stratified
    } else if g < g_mist {
        Regime::Annular
    } else {
        Regime::Mist
    };
    Thresholds { x_ia, g_wavy, g_strat, g_mist, g_bubbly, regime }
}

/// Heat transfer coefficient (kW/m² K).
pub fn htc(s: &State) -> (f64, Thresholds) {
    let map = flow_map(s);
    let x = s.x;
    let (mm, d) = (s.mm, s.d);
    let eps = void(x, s.g, s.rho_l, s.rho_v, s.sigma, mm);
    let pr = s.cp_l / mm * 1000.0 * s.mu_l / s.k_l;
    let u_l = s.g * (1.0 - x) / (s.rho_l * mm * (1.0 - eps));
    let u_v = x * s.g / (mm * s.rho_v * eps);
    // Liquid film with a dry angle `theta` (0 for annular flow).
    let convective = |theta: f64, gfac: f64| -> (f64, f64) {
        let delta = (1.0 - (1.0 - PI * (1.0 - eps) / ((12.5663708 - theta) - theta)).sqrt()) * d;
        let re = ((1.0 - x) * 4.0 * s.g * delta / ((1.0 - eps) * s.mu_l)).powf(f32c(0.74));
        let fr = (mm * (s.rho_l - s.rho_v) * G0 * delta * delta / s.sigma).powf(0.25);
        let hc = f32c(0.003) * re * pr.sqrt() * s.k_l * (1.0 + (u_v / u_l).sqrt() * fr * gfac) / delta / 1000.0;
        (hc, delta)
    };
    let h = match map.regime {
        Regime::Annular | Regime::Intermittent | Regime::Mist | Regime::Bubbly => convective(0.0, 1.0).0,
        Regime::StratifiedWavy | Regime::Stratified => {
            let th_s = strat_angle(eps);
            let (theta, gfac) = if map.regime == Regime::StratifiedWavy {
                (th_s * ((map.g_wavy - s.g) / (map.g_wavy - map.g_strat)).sqrt(), 1.0)
            } else {
                (th_s, s.g / map.g_strat)
            };
            let (hc, _) = convective(theta, gfac);
            let film = ((s.rho_l * mm * (s.rho_l - s.rho_v) * mm * G0 * (s.h_v - s.h_l)) / mm) * s.k_l.powi(3)
                / (s.mu_l * d * s.q_flux * 1000.0);
            let hf = film.powf(f32c(0.33333334)) * 0.655 / 1000.0;
            (hf * theta + ((PI - theta) + PI) * hc) / 6.2831854
        }
    };
    (h, map)
}
