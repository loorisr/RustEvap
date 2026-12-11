//! Air-side heat transfer correlations for the four fin types
//! (1 plain, 2 wavy, 3 lanced, 4 louver)
//! of EVAP 5.0.
//!
//! All decimal constants are single precision (REAL*4) values, converted to
//! f64 by [`f32c`] before use, as in `air.rs`. The exponents and constants
//! were checked against EVAP results for each branch.
//!
//! Units: geometries in m, `m_air` in kg/s, `mu` in Pa s, `cp` in kJ/(kg K),
//! `k` in kW/(m K). The result is in kW/(m² K).

use crate::evap::air::{wang_h, WangInput};

/// Converts a single precision (REAL*4) constant to f64.
const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Single precision pi used by EVAP (3.1415927410125732).
const PI32: f64 = f32c(std::f32::consts::PI);

/// Type 1: plain fin.
pub const FIN_PLANE: i32 = 1;
/// Type 2: wavy fin, Wang, Jang and Chiou (1999) correlation.
pub const FIN_WAVY: i32 = 2;
/// Type 3: lanced fin, "Lanced" in the EVAP-COND interface
/// (slit-fin correlation of Wang et al.).
pub const FIN_LANCED: i32 = 3;
/// Type 4: louver fin, "Louver" in the EVAP-COND interface
/// (Wang et al. 1999 correlation).
pub const FIN_LOUVER: i32 = 4;

/// Geometric and operating parameters common to the four correlations.
///
/// The fields `d_out`, `pt`, `pl`, `fp`, `tf`, `length`, `pd`, `xf`, `n_rows`,
/// `m_air`, `mu`, `cp`, `k` and `k_band` mirror those of
/// [`WangInput`]. The additional field `dh` is the hydraulic diameter
/// used by type 1; EVAP computes it from the geometry
/// ([`CoilGeometry::hydraulic_diameter`](crate::evap::geom::CoilGeometry::hydraulic_diameter)).
#[derive(Clone, Copy, Debug)]
pub struct FinInput {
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
    /// Wave pitch (m), used by type 2. EVAP forces 1.08 mm.
    pub pd: f64,
    /// Wave width (m), used by type 2. EVAP forces 4.58 mm.
    pub xf: f64,
    /// Hydraulic diameter (m), used by type 1 only.
    pub dh: f64,
    /// Number of rows.
    pub n_rows: f64,
    /// Air mass flow rate of the tube (kg/s).
    pub m_air: f64,
    /// Dynamic viscosity of the air (Pa s).
    pub mu: f64,
    /// Specific heat of the air (kJ/kg K).
    pub cp: f64,
    /// Thermal conductivity of the air (kW/m K).
    pub k: f64,
    /// Local velocity factor k_band (1.266 for tube 1, 1 elsewhere).
    pub k_band: f64,
}

impl FinInput {
    /// Builds a `FinInput` from a [`WangInput`] and a hydraulic
    /// diameter. `dh` is used by type 1 only.
    pub fn from_wang(w: &WangInput, dh: f64) -> Self {
        FinInput {
            d_out: w.d_out,
            pt: w.pt,
            pl: w.pl,
            fp: w.fp,
            tf: w.tf,
            length: w.length,
            pd: w.pd,
            xf: w.xf,
            dh,
            n_rows: w.n_rows,
            m_air: w.m_air,
            mu: w.mu,
            cp: w.cp,
            k: w.k,
            k_band: w.k_band,
        }
    }

    /// [`WangInput`] view (type 2).
    pub fn as_wang(&self) -> WangInput {
        WangInput {
            d_out: self.d_out,
            pt: self.pt,
            pl: self.pl,
            fp: self.fp,
            tf: self.tf,
            length: self.length,
            pd: self.pd,
            xf: self.xf,
            n_rows: self.n_rows,
            m_air: self.m_air,
            mu: self.mu,
            cp: self.cp,
            k: self.k,
            k_band: self.k_band,
        }
    }
}

/// Common flow quantities: collar diameter, fin length,
/// minimum cross section, mass velocity, Reynolds and Prandtl.
#[derive(Clone, Copy, Debug)]
struct Flow {
    /// 2 tf + d_out.
    dc: f64,
    /// length - tf (length / fp).
    lf: f64,
    /// Minimum flow area.
    amin: f64,
    /// m_air / amin.
    g: f64,
    /// dc g / mu.
    re: f64,
    /// mu cp / k.
    pr: f64,
}

fn flow(inp: &FinInput) -> Flow {
    let dc = f32c(2.0) * inp.tf + inp.d_out;
    let lf = inp.length - inp.tf * (inp.length / inp.fp);
    let amin = (inp.pt - dc) * lf * inp.k_band;
    let g = inp.m_air / amin;
    let re = dc * g / inp.mu;
    let pr = inp.mu * inp.cp / inp.k;
    Flow {
        dc,
        lf,
        amin,
        g,
        re,
        pr,
    }
}

/// Colburn factor used by EVAP in the denominator
/// of the mass transfer exponents.
///
/// ```text
/// d  = (Pt - Do) · (Fp - tf)
/// Re = [ (m_air / (L/Fp)) / d ] · [ (4·d·Pl) / (2·Pt·Pl) ] / mu
/// j  = 0.57 · Re^0.07
/// ```
#[allow(clippy::too_many_arguments)]
pub fn colburn_j(
    pt: f64,
    d_out: f64,
    fp: f64,
    tf: f64,
    pl: f64,
    length: f64,
    m_air: f64,
    mu: f64,
) -> f64 {
    let gap = (pt - d_out) * (fp - tf);
    let re = ((m_air / (length / fp)) / gap) * ((4.0 * gap * pl) / (2.0 * pt * pl)) / mu;
    0.57 * re.powf(0.07)
}

/// Mass transfer exponents of EVAP:
///
/// ```text
/// e_bare = h_air · A_bare / (j · m_air · cp²)
/// e_fin  = h_air · A_fin  / (j · m_air · cp²)
/// ```
pub fn mass_exponents(
    h_air: f64,
    j: f64,
    m_air: f64,
    cp: f64,
    a_bare: f64,
    a_fin: f64,
) -> (f64, f64) {
    let denom = j * m_air * cp * cp;
    (h_air * a_bare / denom, h_air * a_fin / denom)
}

/// Air-side coefficient in kW/(m² K) for the EVAP fin type `fin_type`.
///
/// * 1: plain fin;
/// * 2: wavy fin, delegates to [`wang_h`];
/// * 3: lanced fin;
/// * 4: louver fin.
///
/// Names used by EVAP-COND: Flat, Wavy, Lanced, Louver.
///
/// Returns an error for any other type.
pub fn h_air(fin_type: i32, inp: &FinInput) -> Result<f64, String> {
    match fin_type {
        FIN_PLANE => Ok(plane_h(inp)),
        FIN_WAVY => Ok(wang_h(&inp.as_wang())),
        FIN_LANCED => Ok(lanced_h(inp)),
        FIN_LOUVER => Ok(louver_h(inp)),
        other => Err(format!(
            "unknown fin type {other} (EVAP types: 1, 2, 3, 4)"
        )),
    }
}

// ---------------------------------------------------------------------------
// Type 1: plain fin
// ---------------------------------------------------------------------------
//
// EVAP does not compute Dh here: it receives the hydraulic diameter of the
// coil and uses it in the Fp/Dh ratios.
//
// Single row:
//   j = 0.018 Re^-0.29 (Pt/Pl)^1.9 (Fp/Dc)^-1.084 (Fp/Dh)^-0.786
//       (Fp/Pt)^(-0.236 + 0.126 ln Re)
//
// Multiple rows:
//   j1 = -0.361 - 0.042 N/ln(Re) + 0.158 ln(N (Fp/Dc)^0.41)
//   j2 = -1.224 - 0.076 (Pl/Dh)^1.42 / ln(Re)
//   j3 = -0.083 + 0.058 N/ln(Re)
//   j4 = -5.735 + 1.21 ln(Re/N)
//   j  = 0.086 Re^j1 N^j2 (Fp/Dc)^j3 (Fp/Dh)^j4 (Fp/Pt)^-0.93
//
// then h = G j cp / Pr^0.66667.

fn plane_h(inp: &FinInput) -> f64 {
    let f = flow(inp);
    let n = inp.n_rows;
    let ln_re = f.re.ln();

    let j = if n == 1.0 {
        // N = 1 branch: the (Pt/Pl) exponent also contains
        // an ln(Re) term (constant 0.23), absent from the first
        // version of the port.
        f32c(0.018)
            * f.re.powf(f32c(-0.29))
            * (inp.pt / inp.pl).powf(f32c(1.9) - f32c(0.23) * ln_re)
            * (inp.fp / f.dc).powf(f32c(-1.084))
            * (inp.fp / inp.dh).powf(f32c(-0.786))
            * (inp.fp / inp.pt).powf(f32c(-0.236) + f32c(0.126) * ln_re)
    } else {
        let j1 = f32c(-0.361) - f32c(0.042) * n / ln_re
            + f32c(0.158) * (n * (inp.fp / f.dc).powf(f32c(0.41))).ln();
        let j2 = f32c(-1.224) - f32c(0.076) * (inp.pl / inp.dh).powf(f32c(1.42)) / ln_re;
        let j3 = f32c(-0.083) + f32c(0.058) * n / ln_re;
        let j4 = f32c(-5.735) + f32c(1.21) * (f.re / n).ln();

        f32c(0.086)
            * f.re.powf(j1)
            * n.powf(j2)
            * (inp.fp / f.dc).powf(j3)
            * (inp.fp / inp.dh).powf(j4)
            * (inp.fp / inp.pt).powf(f32c(-0.93))
    };

    f.g * j * inp.cp / f.pr.powf(f32c(0.66667))
}

// ---------------------------------------------------------------------------
// Type 3: lanced fin
// ---------------------------------------------------------------------------
//
// EVAP forces Pd = 2.2 mm and Xf = 0.99 mm, regardless of the .DAT.
//
// Branch N >= 3 and Re <= 700 (constant 0.9047):
//   j1 = -0.2555 - 0.0487 N - 0.0312 / ((Fp-Tf)/Dc)
//   j2 = 0.9703 - 0.0455 sqrt(Re) - 0.4986 ln(Pt/Pl)^2
//   j3 = 0.2405 + 5.5349 (Fp-Tf)/Dc - 0.003 Dout G/mu
//   j  = 0.9047 Re^j1 ((Fp-Tf)/Dc)^j2 (Pt/Pl)^j3
//        (Pd/Xf)^-0.0305 N^0.0782
//
// Other branch (constant 1.0691):
//   j1 = -0.535 + 0.017 (Pt/Pl) - 0.0107 N
//   j2 = (5.5756 ln(N/Re) + 24.2028) sqrt(N/Re) + 0.4115
//   j3 = (1.0491 ln(Pd/Xf) - 0.216 (Pd/Xf)^2) (Pd/Xf) + 0.2646
//   j4 = (0.0046 ln(Re) - 0.0433) sqrt(Re) + 0.3749
//   j  = 1.0691 Re^j1 ((Fp-Tf)/Dc)^j2 (Pd/Xf)^j3 N^j4

/// Slit width (m) EVAP uses for every lanced fin.
pub(crate) const LANCED_PD: f64 = f32c(0.0022);
/// Slit height (m) EVAP uses for every lanced fin.
pub(crate) const LANCED_XF: f64 = f32c(0.00099);

fn lanced_h(inp: &FinInput) -> f64 {
    let f = flow(inp);
    let n = inp.n_rows;
    let r = (inp.fp - inp.tf) / f.dc;
    let tau = LANCED_PD / LANCED_XF;
    let ln_re = f.re.ln();

    let j = if n >= 3.0 && f.re <= f32c(700.0) {
        let j1 = f32c(-0.2555) - f32c(0.0487) * n - f32c(0.0312) / r;
        let j2 = f32c(0.9703)
            - f32c(0.0455) * f.re.sqrt()
            - f32c(0.4986) * (inp.pt / inp.pl).ln().powi(2);
        let j3 = f32c(0.2405) + f32c(5.5349) * r - f32c(0.003) * inp.d_out * f.g / inp.mu;

        f32c(0.9047)
            * f.re.powf(j1)
            * r.powf(j2)
            * (inp.pt / inp.pl).powf(j3)
            * tau.powf(f32c(-0.0305))
            * n.powf(f32c(0.0782))
    } else {
        let j1 = f32c(-0.535) + f32c(0.017) * (inp.pt / inp.pl) - f32c(0.0107) * n;
        let j2 =
            (f32c(5.5756) * (n / f.re).ln() + f32c(24.2028)) * (n / f.re).sqrt() + f32c(0.4115);
        let j3 = (f32c(1.0491) * tau.ln() - f32c(0.216) * tau * tau) * tau + f32c(0.2646);
        let j4 = (f32c(0.0046) * ln_re - f32c(0.0433)) * f.re.sqrt() + f32c(0.3749);

        f32c(1.0691) * f.re.powf(j1) * r.powf(j2) * tau.powf(j3) * n.powf(j4)
    };

    f.g * j * inp.cp / f.pr.powf(f32c(0.66667))
}

// ---------------------------------------------------------------------------
// Type 4: louver fin
// ---------------------------------------------------------------------------
//
// EVAP forces Pd = 2.4 mm and Xf = 1.4 mm.
// The hydraulic diameter is computed inside the function:
//   Dh = 4 Amin Pl / (pi Dout Lf
//                       + 2 (Pt Pl - pi Dc^2/4) Length/Fp)
//
// Re < 1000 (constant 14.3117):
//   j1 = -0.991 - 0.1055 (Pl/Pt)^3.1 ln(Xf/Pd)
//   j3 = -0.7344 + 2.1059 N^0.55 / (ln(Re) - 3.2)
//   j4 = 0.08485 (Pl/Pt)^-4.4 N^-0.68
//   j5 = -0.1741 ln(N)
//   j  = 14.3117 Re^j1 (Fp/Dc)^j3 (Xf/Pd)^j4 (Fp/Pl)^j5 (Pl/Pt)^-1.724
//
// Re >= 1000 (constant 1.1373):
//   j1 = -0.6027 + 0.02593 (Pl/Dh)^0.52 ln(Xf/Pd) / sqrt(N)
//   j2 = -0.4776 + 0.40774 N^0.7 / (ln(Re) - 4.4)
//   j3 = -0.58655 (Fp/Dh)^2.3 (Pl/Pt)^-1.6 N^-0.65
//   j4 = 0.0814 (ln(Re) - 3.0)
//   j  = 1.1373 Re^j1 (Fp/Pl)^j2 (Xf/Pd)^j3 (Pl/Pt)^j4 N^0.3545

const LOUVER_PD: f64 = f32c(0.0024);
const LOUVER_XF: f64 = f32c(0.0014);

fn louver_h(inp: &FinInput) -> f64 {
    let f = flow(inp);
    let n = inp.n_rows;
    let ln_re = f.re.ln();

    // Dh = 4 Amin Pl / (pi Dout Lf + 2 (Pt Pl - pi Dc^2/4) Length/Fp)
    let dh = f32c(4.0) * f.amin * inp.pl
        / (PI32 * inp.d_out * f.lf
            + f32c(2.0)
                * (inp.pt * inp.pl - PI32 * f.dc * f.dc * f32c(0.25))
                * (inp.length / inp.fp));

    let tau = LOUVER_XF / LOUVER_PD;

    let j = if f.re < f32c(1000.0) {
        let pl_pt = inp.pl / inp.pt;
        let j1 = f32c(-0.991) - f32c(0.1055) * pl_pt.powf(f32c(3.1)) * tau.ln();
        let j3 = f32c(-0.7344) + f32c(2.1059) * n.powf(f32c(0.55)) / (ln_re - f32c(3.2));
        let j4 = f32c(0.08485) * pl_pt.powf(f32c(-4.4)) * n.powf(f32c(-0.68));
        let j5 = f32c(-0.1741) * n.ln();

        f32c(14.3117)
            * f.re.powf(j1)
            * (inp.fp / f.dc).powf(j3)
            * tau.powf(j4)
            * (inp.fp / inp.pl).powf(j5)
            * pl_pt.powf(f32c(-1.724))
    } else {
        let j1 =
            f32c(-0.6027) + f32c(0.02593) * (inp.pl / dh).powf(f32c(0.52)) * tau.ln() / n.sqrt();
        let j2 = f32c(-0.4776) + f32c(0.40774) * n.powf(f32c(0.7)) / (ln_re - f32c(4.4));
        let j3 = f32c(-0.58655)
            * (inp.fp / dh).powf(f32c(2.3))
            * (inp.pl / inp.pt).powf(f32c(-1.6))
            * n.powf(f32c(-0.65));
        let j4 = f32c(0.0814) * (ln_re - f32c(3.0));

        f32c(1.1373)
            * f.re.powf(j1)
            * (inp.fp / inp.pl).powf(j2)
            * tau.powf(j3)
            * (inp.pl / inp.pt).powf(j4)
            * n.powf(f32c(0.3545))
    };

    f.g * j * inp.cp / f.pr.powf(f32c(0.66667))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    /// Geometry of the EVAP reference point.
    fn base_input() -> FinInput {
        FinInput {
            d_out: 0.00952,
            pt: 0.0254,
            pl: 0.022,
            fp: 0.0016,
            tf: 0.0001,
            length: 1.2,
            pd: 0.00108,
            xf: 0.00458,
            // Value read from the EVAP values.
            dh: 0.0020461487912200086,
            n_rows: 3.0,
            m_air: 0.0055485751797895244,
            mu: 1.7228956465924662e-5,
            cp: 1.0064755129199048,
            k: 2.3908398948694507e-5,
            k_band: 1.0,
        }
    }

    #[test]
    fn type2_identique_a_wang_h() {
        let inp = base_input();
        let w = inp.as_wang();
        let h = h_air(FIN_WAVY, &inp).unwrap();

        // Exact identity: type 2 delegates to air::wang_h.
        assert_eq!(h.to_bits(), wang_h(&w).to_bits());

        // EVAP value, first call of the reference point.
        assert!(close(h, 0.01601660258360364, 1e-7));
    }

    #[test]
    fn type1_plane_matches_evap() {
        // EVAP values (N = 3, Dh = 0.0020461487912200086).
        let h = h_air(FIN_PLANE, &base_input()).unwrap();
        assert!(close(h, 0.017432246872491123, 1e-12));
    }

    #[test]
    fn type1_plane_single_row() {
        // EVAP values for DOE case 199 (1 row, 3/8" tube, plain
        // fin, Fp 2.19 mm, L 1.43 m, Dh 2.75036 mm): h = 0.0079229973.
        let inp = FinInput {
            d_out: 0.00952,
            pt: 0.0254,
            pl: 0.022,
            fp: 0.00219,
            tf: 0.000141,
            length: 1.43,
            pd: 0.00108,
            xf: 0.00458,
            dh: 0.0027503616869163556,
            n_rows: 1.0,
            m_air: 0.04338985986349149,
            mu: 1.8168098379064697e-5,
            cp: 1.0104066090150021,
            k: 2.5507799601255865e-5,
            k_band: 1.0,
        };
        let h = h_air(FIN_PLANE, &inp).unwrap();
        assert!(close(h, 0.007922997283655774, 1e-9));
    }

    #[test]
    fn type3_lanced_matches_evap_low_re() {
        // EVAP value, N = 3, Re = 177.4558 (branch Re <= 700).
        let h = h_air(FIN_LANCED, &base_input()).unwrap();
        assert!(close(h, 0.009275596316973342, 1e-9));
    }

    #[test]
    fn type3_lanced_matches_evap_high_re() {
        // EVAP value, air flow 80 m³/min (Re = 1703.576).
        let inp = FinInput {
            m_air: 0.05326632385663239,
            ..base_input()
        };
        let h = h_air(FIN_LANCED, &inp).unwrap();
        assert!(close(h, 0.06269044163730986, 1e-7));
    }

    #[test]
    fn type4_louver_two_rows_matches_evap_case143() {
        // EVAP values for DOE case 143 (2 rows, 1/2" tube, Fp 1.51 mm).
        let inp = FinInput {
            d_out: 0.0127,
            pt: 0.03175,
            pl: 0.0275,
            fp: 0.00151,
            tf: 0.000097,
            length: 1.305,
            pd: 0.002400000113993883,
            xf: 0.00139999995008111,
            dh: 0.002,
            n_rows: 2.0,
            m_air: 0.045831233095739554,
            mu: 1.7649320561492894e-5,
            cp: 1.0106761285591308,
            k: 2.4623293845863865e-5,
            k_band: 1.0,
        };
        let h = h_air(FIN_LOUVER, &inp).unwrap();
        assert!(close(h, 0.07644408809299699, 1e-9));
    }

    #[test]
    fn type4_louver_matches_evap_low_re() {
        // EVAP value, Re = 177.4558 (branch Re < 1000).
        let h = h_air(FIN_LOUVER, &base_input()).unwrap();
        assert!(close(h, 0.009106558130314687, 1e-7));
    }

    #[test]
    fn type4_louver_matches_evap_high_re() {
        // EVAP value, air flow 80 m³/min (Re = 1703.576).
        let inp = FinInput {
            m_air: 0.05326632385663239,
            ..base_input()
        };
        let h = h_air(FIN_LOUVER, &inp).unwrap();
        assert!(close(h, 0.10081005741832713, 1e-7));
    }

    #[test]
    fn unknown_type_is_an_error() {
        assert!(h_air(0, &base_input()).is_err());
        assert!(h_air(5, &base_input()).is_err());
    }

    #[test]
    fn colburn_j_matches_evap_728() {
        // First tube (66) of point id 728:
        // Re=167,916, j=0.815889.
        let j = colburn_j(
            0.0254,
            0.00952,
            0.0016,
            0.0001,
            0.022,
            1.2,
            0.02774287723060572,
            1.734580924667642e-5,
        );
        assert!(close(j, 0.8158893934705378, 1e-7));
    }

    #[test]
    fn mass_exponents_match_evap_728() {
        let (e_bare, e_fin) = mass_exponents(
            0.048597038217009524,
            0.8158893934705378,
            0.02774287723060572,
            1.005661979238282,
            0.033646458256244655,
            0.7314286615997314,
        );
        assert!(close(e_bare, 0.07142698318696525, 1e-7));
        assert!(close(e_fin, 1.5527263617665397, 1e-7));
    }
}
