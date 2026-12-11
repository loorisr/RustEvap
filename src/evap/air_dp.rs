//! Air-side pressure drop of the finned coil.
//!
//! EVAP-COND does not compute it: this is a post-processing of the
//! converged air states (it does not feed back into the heat transfer, so
//! every other result is unchanged).
//!
//! Equation (Kays & London, entrance and exit losses neglected, the form
//! Wang et al. used to reduce their friction data), applied row by row:
//!
//! ```text
//! ΔP_row = G²/2 · [ (1 + σ²)(1/ρ_out − 1/ρ_in) + f · (A_row/A_c) / ρ_m ]
//! ```
//!
//! with G = ṁ_air / A_c, σ = A_c / A_frontal, 1/ρ_m = (1/ρ_in + 1/ρ_out)/2
//! and ρ the humid-air density at the row inlet and outlet states.
//!
//! The free flow area follows the convention of the EVAP heat transfer
//! correlations (`fins.rs`): per tube, (Pt − Dc)·L·(1 − tf/Fp), with the
//! collar diameter Dc = d_out + 2 tf and the Reynolds number on Dc.
//!
//! The friction correlations are fitted on the collar Reynolds number Re_Dc,
//! which is what they are evaluated with. The Reynolds number on the
//! hydraulic diameter, Dh = 4·A_c·Pl/A_row (per row), is reported alongside.
//!
//! Friction factor (see [`AirDpOptions`]), by default the law of the fin
//! type: plain fins Wang, Chi & Chang 2000; wavy fins Wang et al. 1997 and
//! louver fins Wang, Chen & Jang 1996 (convex louvers, with a tube-bank
//! term); lanced fins have none, so their dry and frosted rows have no
//! pressure drop unless a law is forced. A plain-fin law (Wang 2000 or Gray & Webb
//! 1986) can be forced for any fin type. Optional adjustment f' = f·c_f·(Re_Dc/1000)^n_f.
//!
//! Wet rows (see [`WetLaw`]), on the dry passage (the condensate film
//! thickness is not used, the fits already include the film):
//! * plain fins: friction factor of Wang, Hsieh & Lin 1997, not below the
//!   dry one;
//! * lanced fins: friction factor of Wang, Lee, Sheu & Chang 2001;
//! * louver fins: friction factor of Ma, Ding, Zhang & Wang 2007;
//! * wavy fins: dry friction × [`WAVY_WET_RATIO`], measured by Kim 2021.
//!
//! Frost: the layer thickness δ computed by the model narrows the passage
//! (fin gap Fp − tf − 2δ, collar Dc + 2δ), which raises G, and the friction
//! factor is evaluated on that geometry (dry frost surface, blockage by the
//! frost layer).

use crate::evap::air::{air_props, AirMode};
use crate::evap::coil::AirRow;
use crate::evap::fins::{LANCED_PD, LANCED_XF, FIN_LANCED, FIN_LOUVER, FIN_PLANE, FIN_WAVY};
use crate::evap::geom::CoilGeometry;

/// Dry-air gas constant (J/(kg K)).
const R_DA: f64 = 287.055;
/// Ratio of the gas constants of water vapor and dry air.
const RV_RDA: f64 = 1.607_858;

/// Surface state of a row, as seen by the pressure drop.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowSurface {
    Dry,
    Wet,
    Frost,
}

impl RowSurface {
    /// Name shown in the outputs.
    pub fn label(self) -> &'static str {
        match self {
            RowSurface::Dry => "dry",
            RowSurface::Wet => "wet",
            RowSurface::Frost => "frost",
        }
    }
}

/// Pressure drop of one row.
#[derive(Clone, Debug)]
pub struct AirDpRow {
    pub surface: RowSurface,
    /// Layer thickness used for the passage (m).
    pub delta: f64,
    /// Reynolds number on the (effective) collar diameter, used by the
    /// friction correlation.
    pub re: f64,
    /// Hydraulic diameter of the row passage, 4·A_c·Pl/A_row (m).
    pub dh: f64,
    /// Reynolds number on the hydraulic diameter.
    pub re_dh: f64,
    /// Fanning friction factor (adjustment included): the dry correlation,
    /// or the wet one on the wet rows of plain, lanced and louver fins.
    pub f: f64,
    /// Wet multiplier applied to the friction (wavy fins; 1 for dry and
    /// frosted rows, and when `f` comes from a wet correlation).
    pub wet_factor: f64,
    /// Free flow area / frontal area.
    pub sigma: f64,
    /// Friction part (Pa).
    pub dp_friction: f64,
    /// Acceleration part, entrance/exit included (Pa); negative when the
    /// air is cooled.
    pub dp_accel: f64,
}

impl AirDpRow {
    /// Friction + acceleration (Pa).
    pub fn total(&self) -> f64 {
        self.dp_friction + self.dp_accel
    }
}

/// Air-side pressure drop of the coil.
#[derive(Clone, Debug)]
pub struct AirDp {
    /// Total (Pa).
    pub total: f64,
    /// Friction part (Pa).
    pub friction: f64,
    /// Acceleration part (Pa).
    pub accel: f64,
    /// Rows in the order of `CoilResult::air_rows`.
    pub rows: Vec<AirDpRow>,
    /// Friction correlation used (with the adjustment, if any).
    pub correlation: String,
    /// Extrapolation and model warnings.
    pub warnings: Vec<String>,
}

/// Humid-air density (kg/m³) at T (K), mixing ratio w and pressure p (kPa).
pub fn rho_humid(t: f64, w: f64, p_kpa: f64) -> f64 {
    p_kpa * 1000.0 * (1.0 + w) / (R_DA * t * (1.0 + RV_RDA * w))
}

/// Passage geometry of the coil with a layer of thickness δ.
#[derive(Clone, Copy, Debug)]
pub struct Passage {
    /// Effective collar diameter (m).
    pub dc: f64,
    /// Effective fin thickness, layer on both faces (m).
    pub tf: f64,
    /// Minimum free flow area of the coil (m²).
    pub a_c: f64,
    /// Frontal area (m²).
    pub a_fr: f64,
}

impl Passage {
    pub fn new(geo: &CoilGeometry, delta: f64) -> Self {
        let dc = geo.d_out + 2.0 * geo.fin_thick + 2.0 * delta;
        let tf = geo.fin_thick + 2.0 * delta;
        let n_face = geo.row_tubes.iter().copied().max().unwrap_or(geo.n_tubes_row).max(1) as f64;
        let free_len = geo.length * (1.0 - tf / geo.fin_pitch).max(0.0);
        let a_c = n_face * (geo.pt - dc).max(0.0) * free_len;
        let a_fr = n_face * geo.pt * geo.length;
        Passage { dc, tf, a_c, a_fr }
    }
}

/// Friction correlation choice.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FrictionCorr {
    /// The law of the fin type: Wang 2000 (plain), Wang et al. 1997 (wavy),
    /// Wang, Chen & Jang 1996 (louver); lanced fins have none when dry.
    #[default]
    Auto,
    /// Wang, Chi & Chang (2000), plain fins, for any fin type.
    Wang2000,
    /// Gray & Webb (1986), plain fins, for any fin type.
    GrayWebb1986,
}

impl FrictionCorr {
    /// Short key, as given on the command line and in the WASM API.
    pub fn key(self) -> &'static str {
        match self {
            FrictionCorr::Auto => "auto",
            FrictionCorr::Wang2000 => "wang2000",
            FrictionCorr::GrayWebb1986 => "graywebb1986",
        }
    }

    /// Reads a key or a common spelling of it; empty = `Auto`.
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().replace(['-', '_', ' ', '&'], "").as_str() {
            "" | "auto" => Ok(FrictionCorr::Auto),
            "wang" | "wang2000" | "wangchichang2000" => Ok(FrictionCorr::Wang2000),
            "graywebb" | "graywebb1986" | "gw" => Ok(FrictionCorr::GrayWebb1986),
            _ => Err(format!("air friction correlation '{s}': auto, wang2000 or graywebb1986")),
        }
    }
}

/// Friction law actually evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FrictionLaw {
    Wang2000,
    GrayWebb1986,
    /// Wavy (herringbone) fins, Wang et al. (1997).
    WangWavy1997,
    /// Convex louver fins, Wang, Chen & Jang (1996), plus a tube-bank
    /// term.
    WangConvexLouver1996,
}

impl FrictionLaw {
    /// Name shown in the outputs.
    pub fn label(self) -> &'static str {
        match self {
            FrictionLaw::Wang2000 => "Wang, Chi & Chang 2000 (plain fins)",
            FrictionLaw::GrayWebb1986 => "Gray & Webb 1986 (plain fins)",
            FrictionLaw::WangWavy1997 => "Wang et al. 1997 (wavy fins)",
            FrictionLaw::WangConvexLouver1996 => "Wang, Chen & Jang 1996 (convex louver fins) + tube bank",
        }
    }

    /// True for the laws fitted on plain fins.
    fn is_plain(self) -> bool {
        matches!(self, FrictionLaw::Wang2000 | FrictionLaw::GrayWebb1986)
    }
}

/// Friction of the wet rows, by fin type (whatever the dry law chosen).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WetLaw {
    /// Plain fins, Wang, Hsieh & Lin (1997).
    WangPlain1997,
    /// Lanced (slit) fins, Wang, Lee, Sheu & Chang (2001).
    WangSlit2001,
    /// Louver fins, Ma, Ding, Zhang & Wang (2007).
    MaLouver2007,
    /// Wavy fins, dry friction × [`WAVY_WET_RATIO`], Kim (2021).
    KimWavy2021,
}

impl WetLaw {
    pub fn of(fin_type: i32) -> Self {
        match fin_type {
            FIN_PLANE => WetLaw::WangPlain1997,
            FIN_LANCED => WetLaw::WangSlit2001,
            FIN_LOUVER => WetLaw::MaLouver2007,
            _ => WetLaw::KimWavy2021,
        }
    }

    /// Name shown in the outputs.
    pub fn label(self) -> &'static str {
        match self {
            WetLaw::WangPlain1997 => "Wang, Hsieh & Lin 1997 (wet plain fins)",
            WetLaw::WangSlit2001 => "Wang et al. 2001 (wet slit fins)",
            WetLaw::MaLouver2007 => "Ma et al. 2007 (wet louver fins)",
            WetLaw::KimWavy2021 => "dry friction × 1.6, Kim 2021 (wet wavy fins)",
        }
    }
}

/// Options of the air-side pressure drop.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AirDpOptions {
    /// Friction correlation.
    pub corr: FrictionCorr,
    /// Adjustment f' = f·c_f·(Re_Dc/1000)^n_f.
    pub c_f: f64,
    /// Exponent of the adjustment (0: none).
    pub n_f: f64,
}

impl Default for AirDpOptions {
    fn default() -> Self {
        AirDpOptions { corr: FrictionCorr::Auto, c_f: 1.0, n_f: 0.0 }
    }
}

impl AirDpOptions {
    /// True when an adjustment of the friction is asked for.
    pub fn is_adjusted(&self) -> bool {
        self.c_f != 1.0 || self.n_f != 0.0
    }

    /// Adjustment factor c_f·(Re_Dc/1000)^n_f.
    pub fn adjustment(&self, re: f64) -> f64 {
        self.c_f * (re / 1000.0).powf(self.n_f)
    }

    /// Reads the command-line options `--air-f=auto|wang2000|graywebb1986`
    /// and `--f-adj=C,N` (f' = f·C·(Re_Dc/1000)^N).
    pub fn from_args(args: &[String]) -> Result<Self, String> {
        let mut o = AirDpOptions::default();
        for a in args {
            if let Some(v) = a.strip_prefix("--air-f=") {
                o.corr = FrictionCorr::parse(v)?;
            } else if let Some(v) = a.strip_prefix("--f-adj=") {
                let (c, n) = v.split_once(',').ok_or("--f-adj=C,N")?;
                o.c_f = c.trim().parse().map_err(|_| format!("--f-adj: '{c}'"))?;
                o.n_f = n.trim().parse().map_err(|_| format!("--f-adj: '{n}'"))?;
            }
        }
        o.check()?;
        Ok(o)
    }

    /// Checks the adjustment coefficients.
    pub fn check(&self) -> Result<(), String> {
        if !(self.c_f.is_finite() && self.c_f > 0.0) {
            return Err("air friction adjustment: c_f must be > 0".into());
        }
        if !self.n_f.is_finite() {
            return Err("air friction adjustment: n_f must be finite".into());
        }
        Ok(())
    }

    /// Friction law for a fin type, or why there is none.
    pub fn law(&self, fin_type: i32) -> Result<FrictionLaw, String> {
        if !matches!(fin_type, FIN_PLANE | FIN_WAVY | FIN_LANCED | FIN_LOUVER) {
            return Err("unknown fin type".into());
        }
        Ok(match self.corr {
            FrictionCorr::Wang2000 => FrictionLaw::Wang2000,
            FrictionCorr::GrayWebb1986 => FrictionLaw::GrayWebb1986,
            FrictionCorr::Auto => match fin_type {
                FIN_PLANE => FrictionLaw::Wang2000,
                FIN_WAVY => FrictionLaw::WangWavy1997,
                FIN_LOUVER => FrictionLaw::WangConvexLouver1996,
                _ if self.is_adjusted() => FrictionLaw::Wang2000,
                _ => {
                    return Err(format!(
                        "{} fins: no friction correlation for dry or frosted rows (choose a plain-fin correlation, or give an adjustment c_f, n_f to use Wang 2000)",
                        fin_label(fin_type)
                    ))
                }
            },
        })
    }

    /// Name of the friction law used for a fin type, or why there is none.
    pub fn name(&self, fin_type: i32) -> Result<String, String> {
        let law = self.law(fin_type)?;
        let adj = if self.is_adjusted() { format!(" × {}·(Re_Dc/1000)^{}", self.c_f, self.n_f) } else { String::new() };
        let on = if law.is_plain() && fin_type != FIN_PLANE {
            format!(", applied to {} fins", fin_label(fin_type))
        } else {
            String::new()
        };
        Ok(format!("{}{adj}{on}", law.label()))
    }
}

fn fin_label(fin_type: i32) -> &'static str {
    match fin_type {
        FIN_PLANE => "plain",
        FIN_WAVY => "wavy",
        FIN_LANCED => "lanced (slit)",
        FIN_LOUVER => "louver",
        _ => "unknown",
    }
}

/// Friction of a row: Fanning factor `f` on the area ratio A_row/A_c, and
/// tube-bank Euler number `k_tube` (ΔP_tube = k_tube·G²/2ρ, louver law
/// only), both with the adjustment.
#[derive(Clone, Copy, Debug)]
pub struct Friction {
    pub f: f64,
    pub k_tube: f64,
}

/// Friction of the coil on a passage of collar diameter `dc` and fin
/// thickness `tf` (layer included), Re on `dc`, adjustment included.
pub fn friction_factor(law: FrictionLaw, opts: &AirDpOptions, geo: &CoilGeometry, dc: f64, tf: f64, re: f64) -> Friction {
    let n = geo.n_rows as f64;
    let ratio = fin_area_ratio(geo, dc, tf);
    let (f, k_tube) = match law {
        FrictionLaw::Wang2000 => (wang_plain_2000_f(n, geo.pt, geo.pl, geo.fin_pitch, dc, re), 0.0),
        FrictionLaw::GrayWebb1986 => (gray_webb_1986_f(re, geo.pt, dc, geo.fin_pitch, tf, ratio), 0.0),
        FrictionLaw::WangWavy1997 => (wang_wavy_1997_f(n, 1.0 - ratio, re), 0.0),
        FrictionLaw::WangConvexLouver1996 => (
            wang_convex_louver_1996_f(1.0 / (1.0 - ratio), geo.fin_pitch, dc, re),
            tube_bank_euler(geo.pt, dc, re),
        ),
    };
    let adj = opts.adjustment(re);
    Friction { f: f * adj, k_tube: k_tube * adj }
}

/// Wavy (herringbone) fins, Wang et al. (1997), "Heat transfer and friction
/// characteristics of typical wavy fin-and-tube heat exchangers", Exp.
/// Thermal Fluid Sci. 14, 174–186, dry coefficients b = 16.67, m = 2.64:
///
/// ```text
/// f = b · N^0.098 · (A_t/A_o)^0.096 / (ln Re_Dc)^m
/// ```
///
/// with ΔP = f·(A_o/A_min)·G²/2ρ, A_t the bare tube area, A_o the
/// total area, G and Re_Dc in the minimum flow area. A wet-fin value
/// b = 25 (×1.5) is also in use; here wet rows take
/// [`WAVY_WET_RATIO`].
pub fn wang_wavy_1997_f(n: f64, at_ao: f64, re: f64) -> f64 {
    16.67 * n.powf(0.098) * at_ao.powf(0.096) / re.ln().powf(2.64)
}

/// Convex louver fins, Wang, Chen & Jang (1996), Exp. Heat Transfer 9,
/// 61–78; fin part of the pressure drop, ΔP = f·(A_o/A_min)·G²/2ρ:
///
/// ```text
/// Re_Dc < 1000: f = 0.02083 (A_o/A_t)^4.75 (Fp/Dc)^4.14 Re_Dc^−0.637
/// Re_Dc ≥ 1000: f = 2.486 (A_o/A_t)^−0.06 (Fp/Dc)^−0.0798 Re_Dc^−0.461
/// ```
///
/// Tests: Do 10 mm, Fp 1.3–2.5 mm, Pl 19 mm, Pt 25.4 mm, 2 to 4 rows,
/// 400 < Re_Dc < 7000. The low-Re branch is very sensitive to A_o/A_t.
pub fn wang_convex_louver_1996_f(ao_at: f64, fp: f64, dc: f64, re: f64) -> f64 {
    if re < 1000.0 {
        0.02083 * ao_at.powf(4.75) * (fp / dc).powf(4.14) * re.powf(-0.637)
    } else {
        2.486 * ao_at.powf(-0.06) * (fp / dc).powf(-0.0798) * re.powf(-0.461)
    }
}

/// Tube-bank part of the louver-fin pressure drop, per row:
/// ΔP_tubes = f_tubes·G²/2ρ with
///
/// ```text
/// f_tubes = 2.17 / (Pt/D)^1.08 − 0.174 ln Re_D / (Pt/D)^1.24
/// ```
///
/// (equilateral staggered bank, 1000 < Re_D < 20000, 1.25 < Pt/D < 2.5),
/// D the collar diameter, G in the minimum flow area. Floored at 0.
pub fn tube_bank_euler(pt: f64, dc: f64, re: f64) -> f64 {
    let x = pt / dc;
    (2.17 / x.powf(1.08) - 0.174 * re.ln() / x.powf(1.24)).max(0.0)
}

/// A_fin / A_total of a plain-fin passage with collar `dc` and fin
/// thickness `tf`, per unit of tube length.
pub fn fin_area_ratio(geo: &CoilGeometry, dc: f64, tf: f64) -> f64 {
    let a_fin = 2.0 * (geo.pt * geo.pl - std::f64::consts::PI / 4.0 * dc * dc) / geo.fin_pitch;
    let a_tube = std::f64::consts::PI * dc * (1.0 - tf / geo.fin_pitch).max(0.0);
    a_fin / (a_fin + a_tube)
}

/// Plain fins, Wang, Chi & Chang (2000), Int. J. Heat Mass Transfer 43,
/// 2693–2700 (the paper of the plain-fin j of `fins.rs`):
///
/// ```text
/// f  = 0.0267 Re^F1 (Pt/Pl)^F2 (Fp/Dc)^F3
/// F1 = −0.764 + 0.739 Pt/Pl + 0.177 Fp/Dc − 0.00758/N
/// F2 = −15.689 + 64.021/ln Re
/// F3 = 1.696 − 15.695/ln Re
/// ```
///
/// Re on the collar diameter Dc and the mass velocity in the minimum flow
/// area.
pub fn wang_plain_2000_f(n: f64, pt: f64, pl: f64, fp: f64, dc: f64, re: f64) -> f64 {
    let ln_re = re.ln();
    let f1 = -0.764 + 0.739 * pt / pl + 0.177 * fp / dc - 0.00758 / n;
    let f2 = -15.689 + 64.021 / ln_re;
    let f3 = 1.696 - 15.695 / ln_re;
    0.0267 * re.powf(f1) * (pt / pl).powf(f2) * (fp / dc).powf(f3)
}

/// Plain fins, Gray & Webb (1986), Proc. 8th IHTC, superposition of a fin
/// part and a tube-bank part:
///
/// ```text
/// f   = f_f · A_f/A + f_t · (1 − A_f/A) · (1 − tf/Fp)
/// f_f = 0.508 Re^−0.521 (Pt/Dc)^1.318
/// f_t = (4/π) [0.25 + 0.118/(Pt/Dc − 1)^1.08] Re^−0.16 (Pt/Dc − 1)
/// ```
///
/// Gray & Webb used Zukauskas & Ulinskas for f_t; the Jakob (1938) form is
/// that of [`kim_youn_webb_1999_f`] (Re^−0.16 on the whole bracket). Re on
/// the collar diameter.
pub fn gray_webb_1986_f(re: f64, pt: f64, dc: f64, fp: f64, tf: f64, a_fin_ratio: f64) -> f64 {
    let a = pt / dc - 1.0;
    let f_fin = 0.508 * re.powf(-0.521) * (pt / dc).powf(1.318);
    let f_tube = 4.0 / std::f64::consts::PI * (0.25 + 0.118 / a.powf(1.08)) * re.powf(-0.16) * a;
    f_fin * a_fin_ratio + f_tube * (1.0 - a_fin_ratio) * (1.0 - tf / fp)
}

/// Wet / dry friction ratio of wavy fins: Kim (2021), J. Mech. Sci. Technol.
/// 35, 5225–5232, measured 1.56 to 1.64 (12.7 mm tubes, 3.0 mm fin pitch).
/// Read in the abstract only. The published wet correlations of wavy fins
/// (Wang 1999, Lin 2002, Kuvannarat 2006, Ma 2007) were not found in full.
pub const WAVY_WET_RATIO: f64 = 1.6;

/// Wet louver fins, Ma, Ding, Zhang & Wang (2007), Int. J. Refrigeration 30,
/// 1153–1167 (fitted on louver and slit fins, hydrophilic coating):
///
/// ```text
/// f = 5.5335 Re_Dc^−0.5581 (s/Dc)^−0.313 (Pt/Pl)^0.3379 RH^0.0045 N^−0.1844
/// ```
///
/// s = Fp − tf. RH (%) changes f by less than 1 % between 30 and 100 %: it
/// is taken at 60 %. The louver geometry is not a parameter. Taken from Kim
/// (2015), J. Korea Acad.-Ind. Coop. Soc. 16, 3698–3707 and Kim (2016), J.
/// Thermal Sci. Technol. 11, JTST0005 (the original was not read), which
/// find it 15 to 17 % (RMS) high on 7.3 mm louver coils.
pub fn ma_louver_wet_2007_f(n: f64, pt: f64, pl: f64, s: f64, dc: f64, re: f64) -> f64 {
    5.5335 * re.powf(-0.5581) * (s / dc).powf(-0.313) * (pt / pl).powf(0.3379) * 60f64.powf(0.0045) * n.powf(-0.1844)
}

/// Wet plain fins, Wang, Hsieh & Lin (1997), J. Heat Transfer 119, 109–117:
///
/// ```text
/// f = 28.209 Re_Dc^−0.5653 N^−0.1026 (Fp/Dc)^−1.3405 ε^−1.3343
/// ```
///
/// ε = A_o/A_t, A_t the tube area left bare between the fins: this reading
/// gives the values plotted by Min et al. (2004), Korean J. Air-Cond.
/// Refrig. 16, 218–229, from which the formula is taken (the original
/// paper was not read).
pub fn wang_plain_wet_1997_f(n: f64, ao_at: f64, fp: f64, dc: f64, re: f64) -> f64 {
    28.209 * re.powf(-0.5653) * n.powf(-0.1026) * (fp / dc).powf(-1.3405) * ao_at.powf(-1.3343)
}

/// Wet slit (lanced) fins, Wang, Lee, Sheu & Chang (2001), Proc. IMechE C
/// 215, 1111–1121:
///
/// ```text
/// f  = 0.501 Re_Dc^f1 (s/Dc)^f2 (Pt/Pl)^−1.1858 N^0.06 (ws/hs)^−0.07162
/// f1 = −0.3021 + 3.2065/√Re_Dc + 0.0844 ln(1 + 2Γ/μ)/(1 + 2Γ/μ)
/// f2 = −0.2756 − 0.0044 ln Re_Dc − 0.0013 s/Dc
/// ```
///
/// s = Fp − tf, ws/hs the slit width / height, `re_film` = 2Γ/μ (see
/// [`film_reynolds`]). Taken from Kim (2016), J. Thermal Sci. Technol. 11,
/// JTST0005 (the original was not read). Kim (2015), J. Korea Acad.-Ind.
/// Coop. Soc. 16, prints another formula (0.00197 Re^f1 …) for the same
/// paper, but the points it plots are those of the formula above. RMS
/// error on Kim's coils: 22 % (low, 2015) and 42 % (high, 2016).
#[allow(clippy::too_many_arguments)]
pub fn wang_slit_wet_2001_f(n: f64, pt: f64, pl: f64, s: f64, dc: f64, ws_hs: f64, re: f64, re_film: f64) -> f64 {
    let g = 1.0 + re_film.max(0.0);
    let f1 = -0.3021 + 3.2065 / re.sqrt() + 0.0844 * g.ln() / g;
    let f2 = -0.2756 - 0.0044 * re.ln() - 0.0013 * s / dc;
    0.501 * re.powf(f1) * (s / dc).powf(f2) * (pt / pl).powf(-1.1858) * n.powf(0.06) * ws_hs.powf(-0.07162)
}

/// Film Reynolds number 2Γ/μ_w of the condensate at the bottom of a fin,
/// Γ the flow of one fin (both faces) per unit of depth of the wet rows.
///
/// The sources only say "film flow per unit length". This reading is the
/// film Reynolds number of one face (4Γ_face/μ) and gives the values
/// plotted by Kim (2015) better than a flow per unit of coil width; the
/// friction depends little on it. `m_cond` in kg/s, `t` the water
/// temperature (K).
pub fn film_reynolds(geo: &CoilGeometry, m_cond: f64, n_wet: f64, t: f64) -> f64 {
    if n_wet <= 0.0 {
        return 0.0;
    }
    let n_fins = geo.length / geo.fin_pitch;
    let gamma = m_cond.max(0.0) / (n_fins * n_wet * geo.pl);
    // Vogel equation for liquid water.
    let mu_w = 2.414e-5 * 10f64.powf(247.8 / (t.max(273.15) - 140.0));
    2.0 * gamma / mu_w
}

/// Plain fins, Kim, Youn & Webb (1999), J. Heat Transfer 121, 662–667,
/// eqs. (7)–(9): superposition of a fin part and a tube-bank part (Jakob).
/// Used as an independent check of [`wang_plain_2000_f`].
///
/// Eq. (8) prints Re^−0.16 on the 0.118 term only. Jakob's original form
/// applies it to the whole bracket; read as printed, a bare staggered bank
/// would have an Euler number near 1.1 per row at Re = 3000 instead of the
/// usual ~0.35, and the coil f would sit 30–60 % above Wang 2000, while the
/// original form agrees with it within ~12 % (Re 500–8000).
///
/// `a_fin_ratio` = A_fin / A_total, `s` = Fp − tf (fin gap), `d` = collar
/// diameter, Re on `d`.
pub fn kim_youn_webb_1999_f(re: f64, pt: f64, pl: f64, d: f64, s: f64, fp: f64, tf: f64, a_fin_ratio: f64) -> f64 {
    let ff = 1.455 * re.powf(-0.656) * (pt / pl).powf(-0.347) * (s / d).powf(-0.134) * (pt / d).powf(1.23);
    let a = pt / d - 1.0;
    let ft = 4.0 / std::f64::consts::PI * (0.25 + 0.118 / a.powf(1.08)) * re.powf(-0.16) * a;
    ff * a_fin_ratio + ft * (1.0 - a_fin_ratio) * (1.0 - tf / fp)
}

/// Warns when the coil is outside the range of Wang, Chi & Chang (2000).
fn validity_plain(geo: &CoilGeometry, dc: f64, re: f64, w: &mut Vec<String>) {
    let mut chk = |name: &str, v: f64, lo: f64, hi: f64, unit: &str| {
        if v < lo * 0.999 || v > hi * 1.001 {
            w.push(format!("Wang 2000: {name} = {v:.2} {unit} outside [{lo}, {hi}] (extrapolation)"));
        }
    };
    chk("rows", geo.n_rows as f64, 1.0, 6.0, "");
    chk("Re_Dc", re, 300.0, 20000.0, "");
    chk("Dc", dc * 1e3, 6.35, 12.7, "mm");
    chk("Pt", geo.pt * 1e3, 17.7, 31.75, "mm");
    chk("Pl", geo.pl * 1e3, 12.4, 27.5, "mm");
    chk("fin pitch", geo.fin_pitch * 1e3, 1.19, 8.7, "mm");
}

/// Warns when the coil is outside the range of Gray & Webb (1986).
fn validity_gray_webb(geo: &CoilGeometry, dc: f64, re: f64, w: &mut Vec<String>) {
    let mut chk = |name: &str, v: f64, lo: f64, hi: f64| {
        if v < lo * 0.999 || v > hi * 1.001 {
            w.push(format!("Gray-Webb 1986: {name} = {v:.3} outside [{lo}, {hi}] (extrapolation)"));
        }
    };
    let s = geo.fin_pitch - geo.fin_thick;
    chk("rows", geo.n_rows as f64, 1.0, 8.0);
    chk("Re_Dc", re, 500.0, 24700.0);
    chk("Pt/Dc", geo.pt / dc, 1.97, 2.55);
    chk("Pl/Dc", geo.pl / dc, 1.70, 2.58);
    chk("s/Dc", s / dc, 0.08, 0.64);
    if re < 2400.0 {
        w.push(format!("Gray-Webb 1986: Re_Dc = {re:.0} < 2400, friction factor extrapolated"));
    }
}

/// Warns when the coil is outside the range of Wang, Chen & Jang (1996).
fn validity_louver(geo: &CoilGeometry, dc: f64, re: f64, w: &mut Vec<String>) {
    let mut chk = |name: &str, v: f64, lo: f64, hi: f64, unit: &str| {
        if v < lo * 0.999 || v > hi * 1.001 {
            w.push(format!("Wang convex louver 1996: {name} = {v:.2} {unit} outside [{lo}, {hi}] (extrapolation)"));
        }
    };
    chk("rows", geo.n_rows as f64, 2.0, 4.0, "");
    chk("Re_Dc", re, 400.0, 7000.0, "");
    chk("fin pitch", geo.fin_pitch * 1e3, 1.3, 2.5, "mm");
    chk("tube bank Pt/Dc", geo.pt / dc, 1.25, 2.5, "");
    w.push(format!(
        "Wang convex louver 1996: tested on Do 10 mm, Pt 25.4, Pl 19 mm only (here Do {:.2}, Pt {:.2}, Pl {:.2} mm); convex louvers, not the EVAP louver geometry",
        geo.d_out * 1e3,
        geo.pt * 1e3,
        geo.pl * 1e3
    ));
}

/// Warns when the coil is outside the range of a wet correlation.
fn validity_wet(wet: WetLaw, geo: &CoilGeometry, w: &mut Vec<String>) {
    let mut chk = |name: &str, v: f64, lo: f64, hi: f64| {
        if v < lo * 0.999 || v > hi * 1.001 {
            w.push(format!("{}: {name} = {v:.2} outside [{lo}, {hi}] (extrapolation)", wet.label()));
        }
    };
    match wet {
        WetLaw::WangPlain1997 => {
            chk("rows", geo.n_rows as f64, 2.0, 6.0);
            chk("fin pitch (mm)", geo.fin_pitch * 1e3, 1.82, 3.2);
        }
        // Coils the correlation was fitted on, as listed by Kim (2015).
        WetLaw::WangSlit2001 => {
            chk("rows", geo.n_rows as f64, 1.0, 4.0);
            chk("fin pitch (mm)", geo.fin_pitch * 1e3, 1.2, 2.5);
            chk("Dc (mm)", (geo.d_out + 2.0 * geo.fin_thick) * 1e3, 7.5, 10.3);
        }
        // Coils of Ma et al. (2007) and Kim (2015, 2016).
        WetLaw::MaLouver2007 => {
            chk("rows", geo.n_rows as f64, 1.0, 3.0);
            chk("fin pitch (mm)", geo.fin_pitch * 1e3, 1.3, 1.8);
            chk("Dc (mm)", (geo.d_out + 2.0 * geo.fin_thick) * 1e3, 7.3, 9.6);
        }
        WetLaw::KimWavy2021 => w.push(format!(
            "wet wavy rows: friction × {WAVY_WET_RATIO} (wet / dry ratio measured by Kim 2021 on 12.7 mm tubes)"
        )),
    }
}

/// Air-side pressure drop from the converged row states, with the options
/// stored in the geometry (`geo.air_dp`).
///
/// `m_air` is the air mass flow (kg/s), `p_kpa` the air pressure.
pub fn air_pressure_drop(geo: &CoilGeometry, rows: &[AirRow], m_air: f64, p_kpa: f64) -> Result<AirDp, String> {
    if rows.is_empty() || !(m_air > 0.0) {
        return Err("air pressure drop: no air rows".into());
    }
    let opts = geo.air_dp;
    opts.check()?;
    let fin_type = geo.fin_type;
    let dry = Passage::new(geo, 0.0);
    let sigma_dry = dry.a_c / dry.a_fr;
    let area_tube = geo.area_air();
    let mut warnings = Vec::new();
    let surfaces: Vec<RowSurface> = rows
        .iter()
        .map(|row| {
            if row.delta > 0.0 && row.frost {
                RowSurface::Frost
            } else if row.delta > 0.0 || row.wet > 0.0 {
                RowSurface::Wet
            } else {
                RowSurface::Dry
            }
        })
        .collect();
    // Condensed water of the wet rows, number of wet rows.
    let n_wet = surfaces.iter().filter(|s| **s == RowSurface::Wet).count();
    let delta_w: f64 = rows
        .iter()
        .zip(&surfaces)
        .filter(|(_, s)| **s == RowSurface::Wet)
        .map(|(r, _)| (r.w_in - r.w_out).max(0.0))
        .sum();
    let wet_law = WetLaw::of(fin_type);
    // Water at about the outlet air temperature of the wet rows; the
    // friction depends very little on it.
    let t_w = rows
        .iter()
        .zip(&surfaces)
        .filter(|(_, s)| **s == RowSurface::Wet)
        .map(|(r, _)| r.t_out)
        .fold(0.0, |sum, t| sum + t / n_wet.max(1) as f64);
    let re_film = film_reynolds(geo, m_air * delta_w, n_wet as f64, t_w);

    // Dry law: not needed when every row has a wet friction factor (lanced
    // fins have no dry law of their own).
    let all_wet_law = n_wet == rows.len() && wet_law == WetLaw::WangSlit2001;
    let law = match opts.law(fin_type) {
        Err(_) if all_wet_law => None,
        l => Some(l.map_err(|e| format!("air pressure drop: {e}"))?),
    };
    // A plain-fin dry law standing in for another fin type: the adjustment
    // corrects it, so it is not applied to the wet law of the fin type.
    let stand_in = law.map_or(true, |l| l.is_plain() && fin_type != FIN_PLANE);
    let mut names = Vec::new();
    if n_wet < rows.len() || wet_law != WetLaw::WangSlit2001 {
        names.push(opts.name(fin_type).map_err(|e| format!("air pressure drop: {e}"))?);
        if let Some(law) = law.filter(|l| l.is_plain() && fin_type != FIN_PLANE) {
            warnings.push(format!("{} fins described by a plain-fin friction correlation ({})", fin_label(fin_type), law.label()));
        }
    }
    if n_wet > 0 {
        names.push(format!("wet rows: {}", wet_law.label()));
        validity_wet(wet_law, geo, &mut warnings);
    }
    let correlation = names.join("; ");
    if law == Some(FrictionLaw::WangWavy1997) {
        warnings.push(
            "Wang et al. 1997 wavy fins: no validity range available; flat fin area used (the wave adds ~3 % of fin area)"
                .into(),
        );
    }

    let mut out = Vec::with_capacity(rows.len());
    for (r, (row, &surface)) in rows.iter().zip(&surfaces).enumerate() {
        // Only frost narrows the passage; the wet laws are fitted on the
        // dry geometry.
        let delta = if surface == RowSurface::Frost { row.delta.max(0.0) } else { 0.0 };
        let pas = Passage::new(geo, delta);
        if !(pas.a_c > 0.0) {
            return Err(format!("air pressure drop: row {} passage closed by the frost layer", r + 1));
        }
        let g = m_air / pas.a_c;
        let t_m = 0.5 * (row.t_in + row.t_out);
        let w_m = 0.5 * (row.w_in + row.w_out);
        let mu = air_props(AirMode::FromW, t_m, p_kpa, 0.0, w_m).mu;
        let re = g * pas.dc / mu;
        let n_row = geo.row_tubes.get(r).copied().unwrap_or(geo.n_tubes_row) as f64;
        let a_row = n_row * area_tube;
        let dh = 4.0 * pas.a_c * geo.pl / a_row;
        let re_dh = g * dh / mu;
        let wet = surface == RowSurface::Wet;
        let dry_fr = law.map(|l| friction_factor(l, &opts, geo, pas.dc, pas.tf, re));
        let n = geo.n_rows as f64;
        let s = geo.fin_pitch - pas.tf;
        let adj = if stand_in { 1.0 } else { opts.adjustment(re) };
        let (fr, k_wet) = match (dry_fr, wet_law) {
            (Some(d), WetLaw::WangPlain1997) if wet => {
                let ao_at = 1.0 / (1.0 - fin_area_ratio(geo, pas.dc, pas.tf));
                let f = wang_plain_wet_1997_f(n, ao_at, geo.fin_pitch, pas.dc, re);
                // Not below the dry friction (low Re).
                (Friction { f: (f * adj).max(d.f), k_tube: 0.0 }, 1.0)
            }
            (_, WetLaw::WangSlit2001) if wet => {
                let f = wang_slit_wet_2001_f(n, geo.pt, geo.pl, s, pas.dc, LANCED_PD / LANCED_XF, re, re_film);
                (Friction { f: f * adj, k_tube: 0.0 }, 1.0)
            }
            (_, WetLaw::MaLouver2007) if wet => {
                let f = ma_louver_wet_2007_f(n, geo.pt, geo.pl, s, pas.dc, re);
                (Friction { f: f * adj, k_tube: 0.0 }, 1.0)
            }
            (Some(d), _) => (d, if wet { WAVY_WET_RATIO } else { 1.0 }),
            (None, _) => return Err("air pressure drop: no friction correlation".into()),
        };
        if let (true, Some(d), WetLaw::MaLouver2007, 0) = (wet, dry_fr, wet_law, r) {
            if !stand_in && fr.f * a_row / pas.a_c < d.f * a_row / pas.a_c + d.k_tube {
                warnings.push(
                    "wet louver friction (Ma 2007) below the dry one (Wang, Chen & Jang 1996): the dry law is probably too high on this coil".into(),
                );
            }
        }
        let f = fr.f;
        if let (0, Some(law)) = (r, law) {
            // Range check on the bare geometry (the layer is a model input,
            // not a geometry of the correlation database).
            let re_dry = m_air / dry.a_c * dry.dc / mu;
            match law {
                FrictionLaw::Wang2000 => validity_plain(geo, dry.dc, re_dry, &mut warnings),
                FrictionLaw::GrayWebb1986 => validity_gray_webb(geo, dry.dc, re_dry, &mut warnings),
                FrictionLaw::WangWavy1997 => {}
                FrictionLaw::WangConvexLouver1996 => validity_louver(geo, dry.dc, re_dry, &mut warnings),
            }
        }
        let rho_in = rho_humid(row.t_in, row.w_in, p_kpa);
        let rho_out = rho_humid(row.t_out, row.w_out, p_kpa);
        let inv_rho_m = 0.5 * (1.0 / rho_in + 1.0 / rho_out);
        let dp_friction = k_wet * (f * (a_row / pas.a_c) + fr.k_tube) * 0.5 * g * g * inv_rho_m;
        // The acceleration and entrance/exit term is that of the dry passage
        // (it does not depend on the friction surface).
        let g_dry = m_air / dry.a_c;
        let dp_accel = (1.0 + sigma_dry * sigma_dry) * 0.5 * g_dry * g_dry * (1.0 / rho_out - 1.0 / rho_in);
        out.push(AirDpRow {
            surface,
            delta,
            re,
            dh,
            re_dh,
            f,
            wet_factor: k_wet,
            sigma: pas.a_c / pas.a_fr,
            dp_friction,
            dp_accel,
        });
    }
    if n_wet > 0 && stand_in && opts.is_adjusted() && wet_law != WetLaw::KimWavy2021 {
        warnings.push(format!("friction adjustment not applied to the wet rows ({})", wet_law.label()));
    }
    let friction = out.iter().map(|r| r.dp_friction).sum();
    let accel = out.iter().map(|r| r.dp_accel).sum();
    Ok(AirDp { total: friction + accel, friction, accel, rows: out, correlation, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn humid_density() {
        // Dry air at 20 °C, 101.325 kPa: 1.204 kg/m³.
        assert!((rho_humid(293.15, 0.0, 101.325) - 1.2041).abs() < 1e-3);
        // Humid air is lighter than dry air at the same T and P.
        assert!(rho_humid(293.15, 0.010, 101.325) < rho_humid(293.15, 0.0, 101.325));
    }

    /// Wet plain fins on the coils of Min et al. (2004), Dc 7.3, Pt 21,
    /// Pl 12.5, tf 0.115 mm: their fig. 15 has predictions of 0.24 to 0.28
    /// at the lowest Re (240) and 0.06 to 0.07 at the highest (3000).
    #[test]
    fn wet_plain_law() {
        let (dc, pt, pl, tf) = (7.3e-3, 21e-3, 12.5e-3, 0.115e-3);
        let pi = std::f64::consts::PI;
        for n in [1.0, 2.0, 3.0] {
            for fp in [1.21e-3, 1.49e-3] {
                let a_fin = 2.0 * (pt * pl - pi / 4.0 * dc * dc) / fp;
                let a_t = pi * dc * (1.0 - tf / fp);
                let f = |re| wang_plain_wet_1997_f(n, (a_fin + a_t) / a_t, fp, dc, re);
                assert!((0.24..0.30).contains(&f(240.0)), "{}", f(240.0));
                assert!((0.058..0.072).contains(&f(3000.0)), "{}", f(3000.0));
            }
        }
    }

    /// Wet slit fins against the predictions plotted by Kim: fig. 7b of
    /// 2015 (Dc 7.3, Pt 21, Pl 12.7 mm, hs 0.7), 0.205–0.22 at Re ~360 and
    /// 0.10 at Re ~1450; fig. 9b of 2016 (Dc 10.1, Pt 25, Pl 21.7 mm,
    /// ws/hs 1.5/0.8), 0.26–0.295 at Re ~520 and 0.13–0.165 at Re ~2100.
    #[test]
    fn wet_slit_law() {
        for n in [1.0, 2.0] {
            for fp in [1.3e-3, 1.5e-3] {
                let f = |re, g| wang_slit_wet_2001_f(n, 21e-3, 12.7e-3, fp - 0.11e-3, 7.3e-3, 1.0 / 0.7, re, g);
                assert!((0.20..0.24).contains(&f(360.0, 0.2)), "{}", f(360.0, 0.2));
                assert!((0.10..0.12).contains(&f(1450.0, 0.4)), "{}", f(1450.0, 0.4));
            }
        }
        for n in [1.0, 3.0] {
            for fp in [1.3e-3, 1.7e-3] {
                let f = |re| wang_slit_wet_2001_f(n, 25e-3, 21.7e-3, fp - 0.11e-3, 10.1e-3, 1.5 / 0.8, re, 0.3);
                assert!((0.26..0.35).contains(&f(520.0)), "{}", f(520.0));
                assert!((0.12..0.17).contains(&f(2100.0)), "{}", f(2100.0));
            }
        }
        // The film Reynolds number has little effect, none without water.
        let f = |g| wang_slit_wet_2001_f(2.0, 21e-3, 12.7e-3, 1.2e-3, 7.3e-3, 2.2, 800.0, g);
        assert_eq!(f(0.0), f(-1.0));
        assert!((f(0.2) / f(0.4) - 1.0).abs() < 0.06 && f(1e3) / f(0.0) < 1.25);
    }

    /// Wet louver fins against fig. 8b of Kim (2015): 0.415 at the lowest Re
    /// (~360, 1 row) and 0.165 at the highest (~1450, 2 rows).
    #[test]
    fn wet_louver_law() {
        let f = |n, fp: f64, re| ma_louver_wet_2007_f(n, 21e-3, 12.7e-3, fp - 0.11e-3, 7.3e-3, re);
        assert!((f(1.0, 1.3e-3, 360.0) / 0.415 - 1.0).abs() < 0.08, "{}", f(1.0, 1.3e-3, 360.0));
        assert!((f(2.0, 1.5e-3, 1450.0) / 0.165 - 1.0).abs() < 0.08, "{}", f(2.0, 1.5e-3, 1450.0));
    }

    #[test]
    fn friction_options() {
        assert_eq!(FrictionCorr::parse("Gray-Webb").unwrap(), FrictionCorr::GrayWebb1986);
        assert_eq!(FrictionCorr::parse("").unwrap(), FrictionCorr::Auto);
        assert_eq!(FrictionCorr::parse("wang2000").unwrap(), FrictionCorr::Wang2000);
        assert!(FrictionCorr::parse("x").is_err());
        let a: Vec<String> = ["run", "--air-f=graywebb1986", "--f-adj=1.1,-0.05"].map(String::from).into();
        let o = AirDpOptions::from_args(&a).unwrap();
        assert_eq!(o, AirDpOptions { corr: FrictionCorr::GrayWebb1986, c_f: 1.1, n_f: -0.05 });
        assert!(AirDpOptions::from_args(&["--f-adj=0,0".to_string()]).is_err());
        let d = AirDpOptions::default();
        assert_eq!(d.law(FIN_PLANE).unwrap(), FrictionLaw::Wang2000);
        assert_eq!(d.law(FIN_WAVY).unwrap(), FrictionLaw::WangWavy1997);
        assert_eq!(d.law(FIN_LOUVER).unwrap(), FrictionLaw::WangConvexLouver1996);
        assert!(d.law(FIN_LANCED).is_err());
        assert_eq!(o.law(FIN_LOUVER).unwrap(), FrictionLaw::GrayWebb1986);
        assert!(o.name(FIN_LOUVER).unwrap().contains("applied to louver"));
    }

    /// Gray & Webb 1986 against Wang 2000: same order, usually lower.
    #[test]
    fn gray_webb_vs_wang() {
        let (d_out, tf, pt, pl, fp) = (9.52e-3, 0.12e-3, 25.4e-3, 22.0e-3, 1.8e-3);
        let dc = d_out + 2.0 * tf;
        let a_fin = 2.0 * (pt * pl - std::f64::consts::PI / 4.0 * dc * dc) / fp;
        let a_tube = std::f64::consts::PI * dc * (1.0 - tf / fp);
        let ratio = a_fin / (a_fin + a_tube);
        for re in [1000.0, 2000.0, 4000.0, 8000.0] {
            let fw = wang_plain_2000_f(4.0, pt, pl, fp, dc, re);
            let fg = gray_webb_1986_f(re, pt, dc, fp, tf, ratio);
            let r = fg / fw;
            assert!((0.6..1.15).contains(&r), "Re {re}: GW {fg:.4} Wang {fw:.4}");
        }
    }

    /// Wavy and louver laws: hand values, and orders of magnitude against plain fins.
    #[test]
    fn wavy_louver_laws() {
        // Wavy: N = 3, A_t/A_o = 1/16, Re 1500.
        let f = wang_wavy_1997_f(3.0, 1.0 / 16.0, 1500.0);
        let hand = 16.67 * 3f64.powf(0.098) * (1.0f64 / 16.0).powf(0.096) / 1500f64.ln().powf(2.64);
        assert!((f - hand).abs() < 1e-15 && (0.05..0.1).contains(&f), "{f}");
        // Wavy fins have more friction than plain fins (Wang 2000, same coil).
        let fw = wang_plain_2000_f(3.0, 25.4e-3, 22e-3, 1.8e-3, 9.76e-3, 1500.0);
        assert!(f > fw, "wavy {f} plain {fw}");
        // Louver, on its test geometry (Ao/At ~ 16, Fp 1.8, Dc 10.2 mm):
        // both branches of the same order at Re = 1000.
        let lo = wang_convex_louver_1996_f(16.0, 1.8e-3, 10.2e-3, 999.0);
        let hi = wang_convex_louver_1996_f(16.0, 1.8e-3, 10.2e-3, 1000.0);
        assert!((0.5..2.0).contains(&(lo / hi)), "{lo} {hi}");
        // Tube bank: Euler number per row ~0.3-0.4 for Pt/D = 2.5.
        let k = tube_bank_euler(25.4e-3, 10.16e-3, 3000.0);
        assert!((0.2..0.5).contains(&k), "{k}");
    }

    /// Wang 2000 and Kim, Youn & Webb 1999 are independent fits of plain
    /// fin data (sharing the Wang & Chi 7 mm coils): they agree within ~12 %.
    #[test]
    fn plain_fin_correlations_agree() {
        // 3/8" tube, 25.4 × 22 mm pitches, 1.8 mm fin pitch, 0.12 mm fins.
        let (d_out, tf, pt, pl, fp) = (9.52e-3, 0.12e-3, 25.4e-3, 22.0e-3, 1.8e-3);
        let dc = d_out + 2.0 * tf;
        let a_fin = 2.0 * (pt * pl - std::f64::consts::PI / 4.0 * dc * dc) / fp;
        let a_tube = std::f64::consts::PI * dc * (1.0 - tf / fp);
        let ratio = a_fin / (a_fin + a_tube);
        for re in [500.0, 1000.0, 2000.0, 4000.0, 8000.0] {
            let fw = wang_plain_2000_f(4.0, pt, pl, fp, dc, re);
            let fk = kim_youn_webb_1999_f(re, pt, pl, dc, fp - tf, fp, tf, ratio);
            let r = fw / fk;
            assert!((0.85..1.15).contains(&r), "Re {re}: Wang {fw:.4} KYW {fk:.4}");
        }
    }
}
