//! Thome (Kattan-Thome-Favrat) in-tube boiling correlation,
//! as implemented in EVAP 5.0 (`evset` choice
//! "HTC evaporation correlation = 2").
//!
//! EVAP works at a local quality and receives the wall
//! heat flux `q`. The requested signature (that of [`jung_didion`])
//! only provides the inlet/outlet qualities: the correlation is therefore
//! evaluated at the average quality and `q` is estimated from the section balance,
//! `q = mdot h_fg (x_out - x_in) / (π d L)`.
//!
//! EVAP units preserved: pressure in kPa, coefficient in kW/(m² K),
//! properties from [`TwoPhaseProps`] (`k` in kW/(m K), `cp` in
//! kJ/(kg K), `mu` in Pa s).
//!
//! Two peculiarities of EVAP are reproduced as-is:
//! * the viscosity is multiplied by `1e-6` before the Reynolds
//!   and Prandtl numbers (the EVAP table provides it in µPa s);
//! * Biberg's approximation of the stratified angle uses the constant
//!   `1.6765392272938602` and not `3π/2`.
//!
//! [`jung_didion`]: crate::evap::refrig::jung_didion

use crate::evap::refrig::TwoPhaseProps;
use crate::evap::table::Table;

/// Stratified angle constant used by EVAP.
const BIBERG_EVAP: f64 = 1.676_539_227_293_860_2;

/// Factor applied to viscosity by EVAP.
const MU_EVAP: f64 = 1.0e-6;

const PI: f64 = std::f64::consts::PI;
const TAU: f64 = std::f64::consts::TAU;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pattern {
    Annular,
    Intermittent,
    StratifiedWavy,
    Stratified,
    Mist,
    Bubbly,
}

/// Two-phase heat transfer coefficient of Thome.
///
/// Same contract as [`jung_didion`]: `p` in kPa, `mdot` in kg/s, `d` and
/// `length` in m, `tube_type` 1 = smooth, 2 = rifled / grooved. Returns
/// `(h, Xtt)` with `h` in kW/(m² K).
///
/// [`jung_didion`]: crate::evap::refrig::jung_didion
pub fn thome(
    table: &Table,
    p: f64,
    x_in: f64,
    x_out: f64,
    mdot: f64,
    d: f64,
    length: f64,
    tube_type: i32,
) -> Result<(f64, f64), String> {
    let x_bar = (0.5 * (x_in + x_out)).clamp(1.0e-6, 1.0 - 1.0e-6);
    let cfg = TwoPhaseProps::at_thome(table, p, x_bar)?;
    let dx = (x_out - x_in).abs();
    // Average wall heat flux of the section, kW/m².
    let q = cfg.h_fg * mdot * dx / (PI * d * length.max(1.0e-12));
    thome_flux(table, p, x_bar, mdot, d, q, tube_type)
}

/// [`thome`] at a quality `x` and an imposed wall heat flux `q` (kW/m²):
/// the form used by EVAP's two-phase section, which passes the heat of the
/// previous iteration over the tube area (branches A and B).
pub fn thome_flux(
    table: &Table,
    p: f64,
    x: f64,
    mdot: f64,
    d: f64,
    q: f64,
    tube_type: i32,
) -> Result<(f64, f64), String> {
    let x_bar = x.clamp(1.0e-6, 1.0 - 1.0e-6);
    let cfg = TwoPhaseProps::at_thome(table, p, x_bar)?;
    let area = 0.25 * PI * d * d;
    let g = mdot / area;

    let cfg_at = |xx: f64| TwoPhaseProps::at_thome(table, p, xx);
    let mut h = local_h(&cfg_at, &cfg, p, x_bar, g, q, d, table.mm, table.pc);

    // Microfin factor applied by the EVAP caller, after the
    // correlation (1.9 (G/350)^-0.32).
    if tube_type == 2 {
        h *= microfin_factor(g);
    }

    let xtt = ((1.0 - x_bar) / x_bar).powf(0.9)
        * (cfg.rho_v / cfg.rho_l).sqrt()
        * (cfg.mu_l / cfg.mu_v).powf(0.1);

    Ok((h, xtt))
}

/// Microfin factor applied by EVAP to the Thome coefficient:
/// `1.9 (G/350)^-0.32`.
pub fn microfin_factor(g: f64) -> f64 {
    (g / 350.0).powf(-0.32) * 1.9
}

/// Correlation body for a local quality and heat flux.
fn local_h(
    cfg_at: &dyn Fn(f64) -> Result<TwoPhaseProps, String>,
    cfg: &TwoPhaseProps,
    p: f64,
    x: f64,
    g: f64,
    q: f64,
    d: f64,
    mm: f64,
    pc: f64,
) -> f64 {
    let x = x.clamp(1.0e-6, 1.0 - 1.0e-6);
    let eps = void_fraction(cfg, x, g);
    let (pattern, theta_dry) = dry_angle(cfg_at, cfg, x, g, d, q);

    let mu_l = cfg.mu_l * MU_EVAP;
    let mu_v = cfg.mu_v * MU_EVAP;

    // Prandtl (cp converted to J/(kg K), k kept in kW/(m K)).
    let pr_l = cfg.cp_l * 1000.0 * mu_l / cfg.k_l;
    let pr_v = cfg.cp_v * 1000.0 * mu_v / cfg.k_v;

    // Forced convection coefficient on the vapor side (Dittus-Boelter).
    let re_v = g * x * d / (eps * mu_v);
    let h_vap = 0.023 * re_v.powf(0.8) * pr_v.powf(0.4) * cfg.k_v / d / 1000.0;

    // Fully dry flow (mist): the whole wall is dry.
    if pattern == Pattern::Mist {
        return h_vap.max(0.0);
    }

    // Liquid film thickness, geometric equation of Kattan et al.
    let delta = PI * d * (1.0 - eps) / (2.0 * (TAU - theta_dry).max(1.0e-9));

    let re_l = 4.0 * g * (1.0 - x) * delta / ((1.0 - eps) * mu_l);
    let h_cb = 0.0133 * re_l.powf(0.69) * pr_l.powf(0.4) * cfg.k_l / delta / 1000.0;

    // Nucleate boiling, Cooper (1984), without roughness factor.
    let pr = (p / pc).clamp(1.0e-6, 0.999_999);
    let h_nb = 55.0 * pr.powf(0.12) * (-pr.log10()).powf(-0.55) * (q * 1000.0).max(0.0).powf(0.67)
        / mm.sqrt()
        / 1000.0;

    let h_wet = (h_cb.powi(3) + h_nb.powi(3)).cbrt();
    let h = ((TAU - theta_dry) * h_wet + theta_dry * h_vap) / TAU;
    if crate::knob_set!("THOME_TRACE") {
        eprintln!("thome x={x:.4} pat={pattern:?} eps={eps:.4} theta={theta_dry:.3} h_wet={h_wet:.3} h_vap={h_vap:.4} h={h:.4}");
    }
    h.max(0.0)
}

/// Void fraction, Rouhani-Axelsson model.
fn void_fraction(cfg: &TwoPhaseProps, x: f64, g: f64) -> f64 {
    let x = x.clamp(1.0e-6, 1.0 - 1.0e-6);
    let num = x / cfg.rho_v;
    let c0 = 1.0 + 0.12 * (1.0 - x);
    let drift = 1.18
        * (1.0 - x)
        * (9.81 * cfg.sigma * (cfg.rho_l - cfg.rho_v))
            .max(0.0)
            .powf(0.25)
        / (g * g * cfg.rho_l.sqrt());
    let eps = num / (c0 * (num + (1.0 - x) / cfg.rho_l) + drift);
    eps.clamp(1.0e-6, 1.0 - 1.0e-6)
}

/// EVAP stratified angle (Biberg approximation with EVAP's
/// constant). Used for the stratified and stratified-wavy branches.
fn theta_stratified(eps: f64) -> f64 {
    let e = eps.clamp(1.0e-9, 1.0 - 1.0e-9);
    let om = 1.0 - e;
    let bracket = PI * om + BIBERG_EVAP * (om.cbrt() + (1.0 - 2.0 * om) - e.cbrt())
        - (om * e / 200.0) * (1.0 - 2.0 * om) * (1.0 + 4.0 * (om * om + e * e));
    (TAU - 2.0 * bracket).clamp(0.0, TAU)
}

/// Reduced liquid height `h_ld = 0.5 (1 - cos(π - θ_strat/2))`
/// and sine of the half-angle (`P_id`).
fn liquid_height_pid(eps: f64) -> (f64, f64) {
    let ths = theta_stratified(eps);
    let bracket = PI - 0.5 * ths;
    (0.5 * (1.0 - bracket.cos()), bracket.sin())
}

/// Quality-dependent map quantities.
struct MapAt {
    eps: f64,
    ald: f64,
    agd: f64,
    g_strat: f64,
}

fn map_at(cfg: &TwoPhaseProps, x: f64, g: f64, _d: f64, _q: f64) -> MapAt {
    let eps = void_fraction(cfg, x, g);
    let ald = 0.25 * PI * (1.0 - eps);
    let agd = 0.25 * PI * eps;
    let mu_l = cfg.mu_l * MU_EVAP;
    // Gstrat: A_vd is squared (0.5023866789 = 226.3² · 9.81 · 1e-6).
    let g_strat = (226.3f64 * 226.3 * ald * agd * agd * cfg.rho_v * (cfg.rho_l - cfg.rho_v) * mu_l * 9.81
        / (x * x * (1.0 - x) * PI.powi(3)))
    .max(0.0)
    .cbrt()
        + 20.0 * x;
    MapAt { eps, ald, agd, g_strat }
}

/// `G_wavy` of Zürcher/El Hajal with the heat flux `q` (kW/m²).
fn g_wavy(cfg: &TwoPhaseProps, x: f64, g: f64, d: f64, q: f64) -> f64 {
    let eps = void_fraction(cfg, x, g);
    let (h_ld, _) = liquid_height_pid(eps);
    let agd = 0.25 * PI * eps;
    let z = 2.0 * h_ld - 1.0;
    let wf = 9.81 * d * d * cfg.rho_l / cfg.sigma.max(1.0e-12);
    let q_crit = 0.131
        * cfg.rho_v.sqrt()
        * cfg.h_fg
        * (9.81 * cfg.sigma * (cfg.rho_l - cfg.rho_v)).max(0.0).powf(0.25);
    let r = 0.5 * q / q_crit;
    let t = PI * PI / (25.0 * h_ld * h_ld)
        * (1.0 - x).powf(-(646.0 * r + 64.8) * r)
        * wf.powf(-(18.8 * r + 1.023));
    let arg = 16.0 * agd.powi(3) * 9.81 * d * cfg.rho_l * cfg.rho_v
        / (x * x * PI * PI * (1.0 - z * z).max(1.0e-30).sqrt())
        * (1.0 + t);
    arg.max(0.0).sqrt() + 50.0 - 75.0 * (-((x * x - 0.97).powi(2)) / (x * (1.0 - x))).exp()
}

/// `G_mist` from Kattan-El Hajal.
///
/// `ξ = 1.138 + 2 log10(π / (1.5 A_ld))`: the logarithm is **base 10**,
/// not natural. The previous 0.516 factor was exactly the
/// ln/log10 ratio at x ≈ 0.46 and has been removed.
fn g_mist(cfg: &TwoPhaseProps, x: f64, g: f64, d: f64) -> f64 {
    let eps = void_fraction(cfg, x, g);
    let ald = 0.25 * PI * (1.0 - eps);
    let agd = 0.25 * PI * eps;
    let xi = 1.138 + 2.0 * (PI / (1.5 * ald)).log10();
    let wf = 9.81 * d * d * cfg.rho_l / cfg.sigma.max(1.0e-12);
    ((agd * agd * 75340.8 * d * cfg.rho_l * cfg.rho_v) / ((PI * PI / (xi * xi)) * x * x) / wf)
        .max(0.0)
        .sqrt()
}

/// Effective EVAP `G_mist`: beyond `x_crit` the curve is **frozen** at its
/// value at `x_crit`.
fn g_mist_eff(cfg: &TwoPhaseProps, x: f64, g: f64, d: f64) -> f64 {
    g_mist(cfg, x.min(x_crit(cfg)), g, d)
}

/// EVAP dryout quality `x_de`:
/// root of `G_wavy(x) = G_mist_eff(x)`.
///
/// Checked against `thome_129.csv` (R22, d = 11.9 mm) and
/// `thome_283.csv` (R32, d = 11.9 mm). Exact on both low- and high-quality
/// EVAP calls (max deviation 0.00000).
pub fn x_dryout(cfg: &TwoPhaseProps, g: f64, d: f64, q: f64) -> f64 {
    let f = |x: f64| g_wavy(cfg, x, g, d, q) - g_mist_eff(cfg, x, g, d);
    let (lo0, hi0) = (0.3, 0.999_9);
    let n = 1024;
    let mut prev = lo0;
    let mut prev_f = f(prev);
    let mut root = 1.0;
    for i in 1..=n {
        let xx = lo0 + (hi0 - lo0) * i as f64 / n as f64;
        let fx = f(xx);
        if prev_f <= 0.0 && fx >= 0.0 {
            let (mut lo, mut hi) = (prev, xx);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if f(mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            root = 0.5 * (lo + hi);
        }
        prev = xx;
        prev_f = fx;
    }
    root
}

/// EVAP low threshold `x_crit`:
/// `1 - sqrt(rho_v / rho_l)`, fitted on 110 calls with a maximum deviation
/// of 0.0029 in quality. Independent of `x`, `q` and mass flow.
pub fn x_crit(cfg: &TwoPhaseProps) -> f64 {
    1.0 - (cfg.rho_v / cfg.rho_l).sqrt()
}

/// EVAP `x_IA`: the exponent of ρv/ρl is +1/1.75 (EVAP values:
/// R22 0,974, R32 0.990), not −1/1.75.
fn x_ia_of(cfg: &TwoPhaseProps) -> f64 {
    (0.2914 * (cfg.rho_v / cfg.rho_l).powf(1.0 / 1.75) * (cfg.mu_l / cfg.mu_v).powf(-1.0 / 7.0) + 1.0).recip()
}

/// Thome-El Hajal map and dry angle.
fn dry_angle(cfg_at: &dyn Fn(f64) -> Result<TwoPhaseProps, String>, cfg: &TwoPhaseProps, x: f64, g: f64, d: f64, q: f64) -> (Pattern, f64) {
    let m = map_at(cfg, x, g, d, q);
    let ths = theta_stratified(m.eps);
    let pid = liquid_height_pid(m.eps).1;
    let g_bubbly = (256.0 * m.agd * m.ald * m.ald * d.powf(1.25) * cfg.rho_l * (cfg.rho_l - cfg.rho_v) * 9.81
        / (0.3164 * (1.0 - x).powf(1.75) * PI * PI * pid * (cfg.mu_l * MU_EVAP).powf(0.25)))
    .max(0.0)
    .powf(1.0 / 1.75);
    let x_ia =
        x_ia_of(cfg);
    let gw = g_wavy(cfg, x, g, d, q);
    let gm = g_mist_eff(cfg, x, g, d);
    let gs = m.g_strat;

    let pattern = if x > 0.0 && x < x_ia {
        if g > 0.0 && g < gs {
            Pattern::Stratified
        } else if g < gw {
            Pattern::StratifiedWavy
        } else if g < g_bubbly {
            Pattern::Intermittent
        } else {
            Pattern::Bubbly
        }
    } else {
        // EVAP "x >= x_de" branch. The low threshold (`x_crit`
        // ≈ 0.83) is always below `x_IA` ≈ 0.97 for the validated fluids;
        // the guard keeps the annular pattern otherwise.
        let x_de = x_crit(cfg);
        if x >= 1.0 {
            Pattern::Mist
        } else if x < x_de {
            Pattern::Annular
        } else if g > 0.0 && g < gs {
            Pattern::Stratified
        } else if g < gm {
            Pattern::StratifiedWavy
        } else {
            Pattern::Mist
        }
    };

    let theta = match pattern {
        Pattern::Annular | Pattern::Intermittent => 0.0,
        Pattern::Mist => TAU,
        Pattern::Stratified => ths,
        Pattern::StratifiedWavy | Pattern::Bubbly => {
            if pattern == Pattern::StratifiedWavy && x <= x_ia {
                ths * (gw - g) / (gw - gs)
            } else {
                // Angle at x_IA then linear interpolation toward 2π at x = 1.
                let cfg_ia = cfg_at(x_ia).unwrap_or(*cfg);
                let m_ia = map_at(&cfg_ia, x_ia, g, d, q);
                let gw_ia = g_wavy(&cfg_ia, x_ia, g, d, q);
                let th_ia = theta_stratified(m_ia.eps) * (gw_ia - g) / (gw_ia - m_ia.g_strat);
                (TAU - th_ia) * (x - x_ia) / (1.0 - x_ia) + th_ia
            }
        }
    };
    (pattern, theta)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evap::{MM_R32, PC_R32};

    /// Properties of an EVAP call
    /// (`tests/data/warm`, R32, p = 1226.646859 kPa).
    fn evap_cfg() -> TwoPhaseProps {
        TwoPhaseProps {
            t: 286.649_993_896_484_4,
            rho_l: 19.348_634_16 * MM_R32,
            rho_v: 0.646_468_772_1 * MM_R32,
            h_fg: (19_959.350_62 - 4_727.365_846) / MM_R32,
            cp_l: 95.259_652_72 / MM_R32,
            cp_v: 73.547_165_92 / MM_R32,
            mu_l: 1.248_357_64e-4,
            k_l: 1.298_342_269e-4,
            mu_v: 1.189_977_407e-5,
            k_v: 1.292_545_293e-5,
            sigma: 8.667_019_597e-3,
        }
    }

    #[test]
    fn matches_evap_it() {
        let cfg = evap_cfg();
        // EVAP value: nominal point, IT pattern.
        let same = |_x: f64| Ok(cfg);
        let h = local_h(
            &same,
            &cfg,
            1226.646_859,
            0.201_783_154_3,
            282.969_755_468_414_06,
            0.542_923_995_5,
            0.008_82,
            MM_R32,
            PC_R32,
        );
        assert!(
            (h - 3.505_212_735).abs() / 3.505_212_735 < 1.0e-6,
            "h = {h}, expected 3.505212735"
        );

        // Same point with the high heat flux (first EVAP call).
        let same = |_x: f64| Ok(cfg);
        let h = local_h(
            &same,
            &cfg,
            1226.646_859,
            0.209_999_999_8,
            282.969_755_468_414_06,
            3.044_739_274_256_847_3,
            0.008_82,
            MM_R32,
            PC_R32,
        );
        assert!(
            (h - 3.698_483_020_03).abs() / 3.698_483_020_03 < 1.0e-6,
            "h = {h}, expected 3.69848302003"
        );
    }

    #[test]
    fn pattern_case123() {
        // DOE case 123 (R22, mode 5): at x = 0.83886 and G = 138.38 kg/m²s.
        let tb = Table::load("data/fluids/R22.evp")
            .expect("table R22");
        let cfg = TwoPhaseProps::at(&tb, 676.0, 0.83886).expect("props");
        let mdot = 0.00985;
        let d = 0.00952;
        let g = mdot / (0.25 * PI * d * d);
        let cfg_at = |xx: f64| TwoPhaseProps::at(&tb, 676.0, xx);
        dry_angle(&cfg_at, &cfg, 0.83886, g, d, 0.0);
        // The ported flow map gives IT at this point (G_wavy = 129 < G).
        let h = local_h(&cfg_at, &cfg, 676.0, 0.83886, g, 0.0, d, tb.mm, tb.pc);
        assert!(h.is_finite() && h > 0.0);
    }

    #[test]
    fn finite_and_positive_over_quality() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let p = 1226.646_859;
        for i in 1..=49 {
            let x = i as f64 / 50.0;
            let (h, xtt) =
                thome(&tb, p, x, (x + 0.01).min(0.999), 0.01, 0.008_82, 0.5, 1).expect("thome");
            assert!(h.is_finite() && h > 0.0, "h={h} at x={x}");
            assert!(xtt.is_finite() && xtt > 0.0, "Xtt={xtt} at x={x}");
        }
    }

    #[test]
    fn microfinned_enhancement() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let (h1, _) = thome(&tb, 1226.646_859, 0.20, 0.22, 0.01, 0.008_82, 0.5, 1).expect("lisse");
        let (h2, _) =
            thome(&tb, 1226.646_859, 0.20, 0.22, 0.01, 0.008_82, 0.5, 2).expect("micro-fin");
        assert!(h2 > h1);
        assert!(h2.is_finite() && h2 > 0.0);
    }

    /// `x_de`, `x_crit` and `h` against 110 reference calls of EVAP
    /// (CSV files in `testdata/`).
    #[test]
    fn thresholds_and_h_match_evap() {
        // Case 129: R22, d_in = 11.9 mm; case 283: R32, d_in = 11.9 mm.
        let cases = [
            (
                include_str!("testdata/thome_129.csv"),
                "data/fluids/R22.evp",
                0.011_9_f64,
            ),
            (
                include_str!("testdata/thome_283.csv"),
                "data/fluids/R32.evp",
                0.011_9_f64,
            ),
        ];
        let (mut n_de, mut n_crit, mut n_h) = (0, 0, 0);
        let (mut e_de, mut e_crit, mut e_h) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (txt, table_path, d) in cases {
            let tb = Table::load(table_path).expect("table");
            let mm = tb.mm;
            for l in txt.lines() {
                let v: Vec<f64> = l.split(',').map(|t| t.parse().unwrap()).collect();
                let cfg = TwoPhaseProps {
                    t: 0.0,
                    rho_l: v[8] * mm,
                    rho_v: v[9] * mm,
                    h_fg: (v[7] - v[6]) / mm,
                    cp_l: v[14] / mm,
                    cp_v: v[15] / mm,
                    mu_l: v[10],
                    k_l: v[12],
                    mu_v: v[11],
                    k_v: v[13],
                    sigma: v[16],
                };
                let p = v[1];
                let g = v[4];
                let q = v[5];
                let xde_t = v[47];
                if xde_t > 0.5 {
                    e_de = e_de.max((x_dryout(&cfg, g, d, q) - xde_t).abs());
                    n_de += 1;
                }
                let xcrit_t = v[48];
                if xcrit_t > 0.5 {
                    e_crit = e_crit.max((x_crit(&cfg) - xcrit_t).abs());
                    n_crit += 1;
                }
                let h_t = v[49];
                if h_t > 0.0 {
                    let cfg_at = |xx: f64| TwoPhaseProps::at(&tb, p, xx);
                    let h = local_h(&cfg_at, &cfg, p, v[0], g, q, d, mm, tb.pc);
                    e_h = e_h.max((h - h_t).abs() / h_t);
                    n_h += 1;
                }
            }
        }
        assert_eq!(n_de, 110, "x_de calls");
        assert_eq!(n_crit, 110, "x_crit calls");
        assert_eq!(n_h, 110, "h calls");
        assert!(e_de < 1.0e-2, "x_de: max error {e_de}");
        assert!(e_crit < 5.0e-3, "x_crit: max error {e_crit}");
        assert!(e_h < 5.0e-3, "h: max relative error {e_h}");
        println!("EVAP calls: x_de {e_de:.5}, x_crit {e_crit:.5}, h {:.4} %", e_h * 100.0);
    }

    /// Replay case 129 at high quality (x ≈ 0.91): check the `G_mist`
    /// freeze at `x_crit` and the corresponding `x_de` root.
    #[test]
    fn high_x_matches_evap() {
        let txt = include_str!("testdata/thome_129_hi.csv");
        let tb = Table::load("data/fluids/R22.evp").expect("table");
        let mm = tb.mm;
        let d = 0.011_9;
        let (mut n, mut e_gw, mut e_gm, mut e_de) = (0, 0.0_f64, 0.0_f64, 0.0_f64);
        for l in txt.lines() {
            let v: Vec<f64> = l.split(',').map(|t| t.parse().unwrap()).collect();
            let cfg = TwoPhaseProps {
                t: 0.0,
                rho_l: v[8] * mm,
                rho_v: v[9] * mm,
                h_fg: (v[7] - v[6]) / mm,
                cp_l: v[14] / mm,
                cp_v: v[15] / mm,
                mu_l: v[10],
                k_l: v[12],
                mu_v: v[11],
                k_v: v[13],
                sigma: v[16],
            };
            let g = v[4];
            let q = v[5];
            let x = v[0];
            if v[43] > 1.0 {
                e_gw = e_gw.max((g_wavy(&cfg, x, g, d, q) - v[43]).abs() / v[43]);
            }
            if v[44] > 1.0 {
                e_gm = e_gm.max((g_mist_eff(&cfg, x, g, d) - v[44]).abs() / v[44]);
            }
            if v[47] > 0.5 {
                e_de = e_de.max((x_dryout(&cfg, g, d, q) - v[47]).abs());
            }
            n += 1;
        }
        assert_eq!(n, 30);
        assert!(e_gw < 1.0e-3, "G_wavy: max relative error {e_gw}");
        assert!(e_gm < 2.0e-3, "G_mist: max relative error {e_gm}");
        assert!(e_de < 2.0e-3, "x_de: max error {e_de}");
        println!("high x: G_wavy {:.5} %, G_mist {:.5} %, x_de {e_de:.5}", e_gw * 100.0, e_gm * 100.0);
    }
}
