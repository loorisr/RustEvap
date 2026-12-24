//! JSON API of the simulator, independent of wasm-bindgen.

use rustevap::evap::air::rh_from_w;
use rustevap::evap::coil::{evaluate_x, AirInlet};
use rustevap::evap::core::{FastBalanceGuard, GroupModeGuard};
use rustevap::evap::driver::{
    latent_check, run_from_coil, solve_mode2_pressures, solve_mode3_assisted, solve_mode8_assisted, solve_mode_quality, OutTarget,
    OutletTargets, REPORTED_TOL,
};
use crate::common::{check_air, check_flow_sections, explain, Registry};
use rustevap::evap::geom::{build_circuits, velocity_profile, CoilGeometry};
use rustevap::evap::run::{solve_mode3_robust, solve_mode6_with_coil};
use rustevap::evap::table::Table;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

/// Embedded R32 table (same file as the engine tests).
const TABLE_EVP: &str = include_str!("../../data/fluids/R32.evp");
/// Embedded R32 low-pressure extension (below the main table's pmin).
const TABLE_LOW_EVP: &str = include_str!("../../data/fluids/R32.low.evp");
/// Default coil.
pub const DEFAULT_DAT: &str = include_str!("../../Coil1.DAT");

/// Default air pressure (hPa): standard atmosphere, as the condenser.
const P_AIR_HPA_DEFAULT: f64 = 1013.25;
const T0: f64 = 273.15;

static TABLE: OnceLock<Table> = OnceLock::new();
/// Tables for the other fluids, loaded on demand by the interface.
/// Tables for the other fluids, loaded on demand by the interface.
static FLUIDS: Registry = Registry::new();

/// Registers a fluid's `.evp` table (file text), with its optional
/// low-pressure extension `<fluid>.low.evp`, as `Table::load` attaches it
/// for the command line; a fluid already loaded is kept.
pub fn load_fluid(name: &str, text: &str, low: Option<&str>) -> Result<(), String> {
    FLUIDS.load(name, text, low)
}

pub fn has_fluid(name: &str) -> bool {
    name.eq_ignore_ascii_case("R32") || FLUIDS.get(name).is_some()
}

fn table_for(name: &str) -> Result<&'static Table, String> {
    if name.is_empty() || name.eq_ignore_ascii_case("R32") {
        return table();
    }
    FLUIDS.get(name).ok_or_else(|| format!("fluid {name} not loaded"))
}

pub fn init() -> Result<(), String> {
    if TABLE.get().is_none() {
        let mut t = Table::parse(TABLE_EVP)?;
        if !t.attach_low_text(TABLE_LOW_EVP) {
            return Err("R32 low-pressure table rejected".into());
        }
        let _ = TABLE.set(t);
    }
    Ok(())
}

fn table() -> Result<&'static Table, String> {
    init()?;
    TABLE.get().ok_or_else(|| "table not loaded".to_string())
}

// ---------------------------------------------------------------------------
// Geometry
// ---------------------------------------------------------------------------

/// Geometry as edited by the interface (`.DAT` units: mm, kW/m K).
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct CoilDto {
    pub d_in_mm: f64,
    pub d_out_mm: f64,
    pub pt_mm: f64,
    pub pl_mm: f64,
    pub length_mm: f64,
    pub height_mm: f64,
    pub fin_pitch_mm: f64,
    pub fin_thick_mm: f64,
    pub fin_k: f64,
    pub tube_k: f64,
    pub fin_type: i32,
    pub tube_type: i32,
    /// Identical slabs in parallel; the rest of the geometry describes one.
    #[serde(default = "d_slabs")]
    pub n_slabs: usize,
    pub n_rows: usize,
    pub n_tubes_row: usize,
    /// Tubes in each row (empty = `n_rows` rows of `n_tubes_row` tubes).
    #[serde(default)]
    pub row_tubes: Vec<usize>,
    /// `.DAT` multipliers (refrigerant coefficient, refrigerant Δp, air coefficient).
    #[serde(default = "d_one")]
    pub h_ref_mult: f64,
    #[serde(default = "d_one")]
    pub dp_ref_mult: f64,
    #[serde(default = "d_one")]
    pub h_air_mult: f64,
    /// Tube → next tube (`.DAT` convention, outlet → inlet), 0 = end.
    pub next: Vec<usize>,
    pub airflow_m3min: f64,
    pub fan_power_w: f64,
    #[serde(default)]
    pub line1_extra: Vec<String>,
    #[serde(default)]
    pub tail: Vec<String>,
    /// Circuits in the refrigerant flow direction (computed, ignored on input).
    #[serde(default)]
    pub circuits: Vec<Vec<usize>>,
}

fn d_one() -> f64 {
    1.0
}
fn d_slabs() -> usize {
    1
}

impl CoilDto {
    /// Effective tubes per row.
    fn rows(&self) -> Vec<usize> {
        if self.row_tubes.is_empty() {
            vec![self.n_tubes_row; self.n_rows]
        } else {
            self.row_tubes.clone()
        }
    }

    fn n_tubes(&self) -> usize {
        self.rows().iter().sum()
    }

    fn from_geo(g: &CoilGeometry) -> Self {
        Self {
            d_in_mm: g.d_in * 1e3,
            d_out_mm: g.d_out * 1e3,
            pt_mm: g.pt * 1e3,
            pl_mm: g.pl * 1e3,
            length_mm: g.length * 1e3,
            height_mm: g.height * 1e3,
            fin_pitch_mm: g.fin_pitch * 1e3,
            fin_thick_mm: g.fin_thick * 1e3,
            fin_k: g.fin_k,
            tube_k: g.tube_k,
            fin_type: g.fin_type,
            tube_type: g.tube_type,
            n_slabs: g.n_slabs,
            n_rows: g.n_rows,
            n_tubes_row: g.n_tubes_row,
            row_tubes: g.row_tubes.clone(),
            h_ref_mult: g.h_ref_mult,
            dp_ref_mult: g.dp_ref_mult,
            h_air_mult: g.h_air_mult,
            next: g.next.clone(),
            airflow_m3min: g.airflow_m3min,
            fan_power_w: g.fan_power_w,
            line1_extra: g.line1_extra.clone(),
            tail: g.tail.clone(),
            circuits: g.circuits.clone(),
        }
    }

    /// Conversion to the engine geometry, with checks.
    pub(crate) fn to_geo(&self) -> Result<CoilGeometry, String> {
        let errs = self.check_values();
        if !errs.is_empty() {
            return Err(errs.join(" ; "));
        }
        // Split circuits (one inlet feeding several outlets) are kept as
        // the engine's tree of segments.
        let (circuits, tree_segments) = build_circuits(&self.next)?;
        let (profile_pos, profile_vel) = velocity_profile(&self.tail);
        Ok(CoilGeometry {
            d_in: self.d_in_mm * 1e-3,
            d_out: self.d_out_mm * 1e-3,
            pt: self.pt_mm * 1e-3,
            pl: self.pl_mm * 1e-3,
            length: self.length_mm * 1e-3,
            height: self.height_mm * 1e-3,
            fin_pitch: self.fin_pitch_mm * 1e-3,
            fin_thick: self.fin_thick_mm * 1e-3,
            fin_k: self.fin_k,
            tube_k: self.tube_k,
            fin_type: self.fin_type,
            tube_type: self.tube_type,
            htc: 1,
            airflow_adjust: false,
            microfin_height: 0.0,
            microfin_angle: 0.0,
            h_ref_mult: self.h_ref_mult,
            dp_ref_mult: self.dp_ref_mult,
            h_air_mult: self.h_air_mult,
            air_dp: Default::default(),
            n_slabs: self.n_slabs,
            slab_rows: vec![self.rows()],
            slab_row_start: vec![0],
            n_rows: self.rows().len(),
            row_tubes: self.rows(),
            slab_of_row: vec![0; self.rows().len()],
            n_tubes_row: self.rows().first().copied().unwrap_or(self.n_tubes_row),
            circuits,
            tree_segments,
            next: self.next.clone(),
            airflow_m3min: self.airflow_m3min,
            fan_power_w: self.fan_power_w,
            line1_extra: self.line1_extra.clone(),
            tail: self.tail.clone(),
            profile_pos,
            profile_vel,
        })
    }

    fn check_values(&self) -> Vec<String> {
        let mut e = Vec::new();
        let pos = [
            ("ID", self.d_in_mm),
            ("OD", self.d_out_mm),
            ("Pt", self.pt_mm),
            ("Pl", self.pl_mm),
            ("length", self.length_mm),
            ("height", self.height_mm),
            ("fin pitch", self.fin_pitch_mm),
            ("fin thickness", self.fin_thick_mm),
            ("fin k", self.fin_k),
            ("tube k", self.tube_k),
        ];
        for (n, v) in pos {
            if !(v.is_finite() && v > 0.0) {
                e.push(format!("{n} must be > 0"));
            }
        }
        if self.d_in_mm >= self.d_out_mm {
            e.push("ID must be less than OD".into());
        }
        if self.d_out_mm >= self.pt_mm.min(self.pl_mm) {
            e.push("OD must be less than Pt and Pl".into());
        }
        if self.fin_thick_mm >= self.fin_pitch_mm {
            e.push("fin thickness must be less than fin pitch".into());
        }
        if !(1..=4).contains(&self.fin_type) {
            e.push("fin type: 1 (plain), 2 (wavy), 3 (lanced) or 4 (louver)".into());
        }
        if !(1..=2).contains(&self.tube_type) {
            e.push("tube type: 1 (smooth) or 2 (rifled); type 3 (microfin) needs parameters EVAP does not read from the .DAT"
                .into(),
            );
        }
        if !(1..=5).contains(&self.n_slabs) {
            e.push("1 to 5 slabs".into());
        }
        if self.n_rows == 0 || self.n_rows > 5 {
            e.push("1 to 5 rows".into());
        }
        let rows = self.rows();
        if rows.len() != self.n_rows {
            e.push(format!(
                "{} row widths for {} rows",
                rows.len(),
                self.n_rows
            ));
        }
        if rows.contains(&0) {
            e.push("at least one tube per row".into());
        }
        for (n, v) in [
            ("refrigerant-side multiplier", self.h_ref_mult),
            ("refrigerant Δp multiplier", self.dp_ref_mult),
            ("air-side multiplier", self.h_air_mult),
        ] {
            if !(v.is_finite() && v > 0.0) {
                e.push(format!("{n} must be > 0"));
            }
        }
        if self.next.len() != self.n_tubes() {
            e.push(format!(
                "circuit table: {} values for {} tubes",
                self.next.len(),
                self.n_tubes()
            ));
        }
        e
    }
}

pub fn parse_dat(text: &str) -> Result<String, String> {
    let g = CoilGeometry::parse(text)?;
    serde_json::to_string(&CoilDto::from_geo(&g)).map_err(|e| e.to_string())
}

pub fn write_dat(coil_json: &str) -> Result<String, String> {
    let dto: CoilDto = serde_json::from_str(coil_json).map_err(|e| e.to_string())?;
    Ok(dto.to_geo()?.to_dat())
}

#[derive(Serialize)]
struct Validation {
    ok: bool,
    errors: Vec<String>,
    circuits: Vec<Vec<usize>>,
}

pub fn validate(coil_json: &str) -> String {
    let v = match serde_json::from_str::<CoilDto>(coil_json) {
        Err(e) => Validation {
            ok: false,
            errors: vec![e.to_string()],
            circuits: vec![],
        },
        Ok(dto) => {
            let mut errors = dto.check_values();
            let circuits = if dto.next.len() == dto.n_tubes() {
                match build_circuits(&dto.next) {
                    Ok((c, _)) => c,
                    Err(e) => {
                        errors.push(e);
                        vec![]
                    }
                }
            } else {
                vec![]
            };
            Validation {
                ok: errors.is_empty(),
                errors,
                circuits,
            }
        }
    };
    serde_json::to_string(&v).unwrap_or_else(|_| "{\"ok\":false}".into())
}

// ---------------------------------------------------------------------------
// Simulation
// ---------------------------------------------------------------------------

fn d_mode() -> u8 {
    3
}
fn d_sections() -> usize {
    4
}
fn d_x() -> f64 {
    0.2
}
fn d_x_out() -> f64 {
    0.95
}
fn d_sh() -> f64 {
    5.0
}
fn d_true() -> bool {
    true
}
fn d_p_air() -> f64 {
    P_AIR_HPA_DEFAULT
}
fn d_htc() -> i32 {
    1
}
fn d_solver() -> String {
    "evap".into()
}

#[derive(Deserialize, Debug)]
pub struct SimRequest {
    pub coil: CoilDto,
    /// EVAP options: 1: outlet pressure + superheat; 2: outlet pressure + outlet quality; 3: outlet Tsat +
    /// superheat; 4: outlet Tsat + outlet quality; 5: inlet pressure + flow
    /// rate; 6: inlet Tsat + flow rate; 8: outlet Tsat + minimum superheat
    /// per tube. 7 (interface only, not EVAP's option 7): inlet Tsat +
    /// outlet Tsat imposed, flow rate solved.
    #[serde(default = "d_mode")]
    pub mode: u8,
    pub air_flow_m3h: f64,
    pub air_t_c: f64,
    pub air_rh_pct: f64,
    /// Refrigerant ("R32" by default; the other tables are loaded by `load_fluid`).
    #[serde(default)]
    pub fluid: String,
    /// Atmospheric pressure at the air inlet (hPa).
    #[serde(default = "d_p_air")]
    pub air_p_hpa: f64,
    /// Air flow corrected for the inlet temperature and pressure
    /// (`evset.txt` option); off: the flow is used as given.
    #[serde(default)]
    pub airflow_adjust: bool,
    #[serde(default)]
    pub tsat_out_c: f64,
    #[serde(default = "d_sh")]
    pub sh_k: f64,
    #[serde(default)]
    pub tsat_in_c: f64,
    #[serde(default = "d_x")]
    pub x_in: f64,
    /// Option 5: inlet pressure (kPa).
    #[serde(default)]
    pub p_in_kpa: f64,
    /// Options 1 and 2: outlet pressure (kPa).
    #[serde(default)]
    pub p_out_kpa: f64,
    /// Options 2 and 4: target outlet quality.
    #[serde(default = "d_x_out")]
    pub x_out_target: f64,
    /// Options 1, 2, 3, 4, 7 and 8: initial flow rate; options 5 and 6:
    /// imposed flow rate (kg/h).
    pub mref_kgh: f64,
    #[serde(default = "d_sections")]
    pub n_sections: usize,
    /// Two-phase correlation: 1 = Jung (EVAP default), 2 = Thome
    /// (HTC option in `evset.txt`).
    #[serde(default = "d_htc")]
    pub htc: i32,
    /// "evap" (EVAP iteration) or "robust" (bisection).
    #[serde(default = "d_solver")]
    pub solver: String,
    /// Include per-tube detail.
    #[serde(default = "d_true")]
    pub detail: bool,
    /// Fast mode: skips the outer converged flow-split loop (`BAL_FAST=1`).
    /// The engine now evaluates the coil once per run by default, as EVAP
    /// does, so this flag only matters with `FLOW_SPLIT_OUTER=1` and does not
    /// change the result otherwise. Kept for request compatibility.
    #[serde(default)]
    pub fast: bool,
    /// Overall fan efficiency for the fan power estimate from the air
    /// pressure drop (0 or less: no estimate).
    #[serde(default = "d_fan_eff")]
    pub fan_eff: f64,
    /// Air friction correlation: "auto" (default, law of the fin type),
    /// "wang2000" or "graywebb1986" (plain-fin law forced).
    #[serde(default)]
    pub air_f_corr: String,
    /// Air friction adjustment f' = f·air_f_c·(Re_Dc/1000)^air_f_n; with
    /// one, the dry rows of lanced fins use Wang 2000 in "auto".
    #[serde(default = "d_one")]
    pub air_f_c: f64,
    #[serde(default)]
    pub air_f_n: f64,
}

fn d_fan_eff() -> f64 {
    0.5
}

#[derive(Serialize, Default)]
pub struct RowOut {
    pub row: usize,
    pub t_in_c: f64,
    pub t_out_c: f64,
    pub rh_in_pct: f64,
    pub rh_out_pct: f64,
    pub q_w: f64,
    pub qs_w: f64,
    pub ql_w: f64,
    /// Air pressure drop of the row (Pa), when available.
    pub air_dp_pa: Option<f64>,
    /// Surface state seen by the air pressure drop: "dry", "wet" or "frost".
    pub surface: String,
    /// Condensate or frost layer thickness (mm).
    pub layer_mm: f64,
    /// Reynolds number of the row on the hydraulic diameter, when the air
    /// pressure drop is available.
    pub re_dh: Option<f64>,
    /// Wet multiplier of the row friction (wet wavy fins; 1 when dry, and on
    /// the other fins, which have a wet friction correlation).
    pub air_wet_factor: Option<f64>,
}

#[derive(Serialize, Default)]
pub struct TubeOut {
    pub tube: usize,
    pub row: usize,
    pub circuit: usize,
    /// Position in the circuit (0 = inlet).
    pub pos: usize,
    pub t_in_c: f64,
    pub t_out_c: f64,
    pub x_in: f64,
    pub x_out: f64,
    pub p_kpa: f64,
    pub q_w: f64,
    pub t_air_in_c: f64,
    pub t_air_out_c: f64,
    pub rh_air_in_pct: f64,
    pub t_surf_c: f64,
    pub wet: f64,
}

/// One refrigerant circuit (last pass of the converged evaluation).
#[derive(Serialize, Default)]
pub struct CircuitOut {
    pub circuit: usize,
    pub n_tubes: usize,
    pub inlet_tube: usize,
    pub outlet_tube: usize,
    pub m_kgh: f64,
    /// Flow over the mean flow per circuit (1 = equal split).
    pub flow_ratio: f64,
    pub q_w: f64,
    pub p_out_kpa: f64,
    pub dp_kpa: f64,
    pub t_out_c: f64,
    pub x_out: f64,
    /// Outlet superheat (0 when the circuit leaves two-phase).
    pub sh_k: f64,
}

#[derive(Serialize, Default)]
pub struct SimResult {
    /// "ok", "warning" or "error".
    pub status: String,
    pub messages: Vec<String>,
    pub mode: u8,
    pub q_total_w: f64,
    pub q_sens_w: f64,
    pub q_lat_w: f64,
    pub shr: f64,
    pub fan_w: f64,
    pub q_net_w: f64,
    pub m_ref_kgs: f64,
    pub m_ref_kgh: f64,
    pub p_in_kpa: f64,
    pub p_out_kpa: f64,
    pub dp_kpa: f64,
    /// Pressure drop reported by EVAP (`pdc_frigo`): friction +
    /// acceleration in the tubes, excluding return bends.
    pub dp_report_kpa: f64,
    pub dp_fric_kpa: f64,
    pub dp_acc_kpa: f64,
    pub dp_bend_kpa: f64,
    /// Dew temperature at the inlet pressure (°C): same convention as
    /// `t_sat_out_c` and the mode 6 input (differs from the inlet
    /// temperature of a zeotropic blend by the glide).
    pub t_sat_in_c: f64,
    /// Refrigerant temperature at the inlet (P_in, x_in) (°C).
    pub t_ref_in_c: f64,
    pub t_sat_out_c: f64,
    pub t_ref_out_c: f64,
    pub sh_k: f64,
    pub x_in: f64,
    pub x_out: f64,
    pub h_in_kjkg: f64,
    pub h_out_kjkg: f64,
    pub air_t_out_c: f64,
    pub air_rh_out_pct: f64,
    pub condensate_kgh: f64,
    pub face_velocity_ms: f64,
    /// Air-side pressure drop (Pa); `None` when no friction correlation is
    /// available for the fin type (see `air_dp_note`).
    pub air_dp_pa: Option<f64>,
    pub air_dp_fric_pa: Option<f64>,
    pub air_dp_acc_pa: Option<f64>,
    /// Correlation used, or why the pressure drop is missing.
    pub air_dp_note: String,
    /// Extrapolation and model warnings of the air pressure drop.
    pub air_dp_warnings: Vec<String>,
    /// Fan power estimated from the air pressure drop (W), V̇·ΔP/η.
    pub fan_est_w: Option<f64>,
    pub n_runs: usize,
    /// Slabs in parallel: the totals are those of the whole coil, the
    /// rows, tubes and circuits below those of one slab.
    pub n_slabs: usize,
    pub n_circuits: usize,
    pub rows: Vec<RowOut>,
    pub tubes: Vec<TubeOut>,
    pub circuits: Vec<Vec<usize>>,
    /// Flow split and outlet state per circuit.
    pub circuit_out: Vec<CircuitOut>,
}

fn c(t_k: f64) -> f64 {
    t_k - T0
}

pub fn simulate(request_json: &str) -> Result<String, String> {
    let req: SimRequest = serde_json::from_str(request_json).map_err(|e| e.to_string())?;
    let r = simulate_req(&req)?;
    serde_json::to_string(&r).map_err(|e| e.to_string())
}

pub fn simulate_req(req: &SimRequest) -> Result<SimResult, String> {
    let tb = table_for(&req.fluid)?;
    let fluid = if req.fluid.is_empty() { "R32" } else { req.fluid.as_str() };
    simulate_inner(req, tb).map_err(|e| explain(e, tb, fluid, "evaporating", None))
}

fn simulate_inner(req: &SimRequest, tb: &'static Table) -> Result<SimResult, String> {
    let mut geo = req.coil.to_geo()?;
    geo.airflow_adjust = req.airflow_adjust;
    if !(1..=2).contains(&req.htc) {
        return Err("two-phase correlation: 1 (Jung) or 2 (Thome)".into());
    }
    geo.htc = req.htc;
    check_air(req.air_flow_m3h, req.air_rh_pct, req.air_p_hpa)?;
    if !(0.0..1.0).contains(&req.x_in) {
        return Err("inlet quality between 0 and 1".into());
    }
    check_flow_sections(req.mref_kgh, req.n_sections)?;
    geo.air_dp = rustevap::evap::air_dp::AirDpOptions {
        corr: rustevap::evap::air_dp::FrictionCorr::parse(&req.air_f_corr)?,
        c_f: req.air_f_c,
        n_f: req.air_f_n,
    };
    geo.air_dp.check()?;
    // One slab is evaluated, with its share of the air and of the
    // refrigerant (as the case driver does); the totals are scaled below.
    let n_slabs = geo.n_slabs as f64;
    let air_flow_m3h = req.air_flow_m3h / n_slabs * geo.airflow_factor();
    let mref_kgh = req.mref_kgh / n_slabs;
    let p_air_kpa = req.air_p_hpa / 10.0;
    let air = AirInlet {
        t: req.air_t_c + T0,
        rh: req.air_rh_pct / 100.0,
        p_kpa: p_air_kpa,
    };
    let mut messages = Vec::new();
    let mut warn = false;

    let _fast = FastBalanceGuard::begin(req.fast);
    // Option 8 uses the group states (row wet fraction); the option 1/3
    // solvers choose their own. The guard also covers the final evaluation
    // below.
    let robust = req.solver == "robust";
    let _group = (req.mode == 8).then(GroupModeGuard::begin);
    let below_air = |t: f64, what: &str| {
        if t >= req.air_t_c {
            Err(format!("{what} must be below the air temperature"))
        } else {
            Ok(())
        }
    };
    let check_x_out = || {
        if req.x_out_target > req.x_in && req.x_out_target <= 1.0 {
            Ok(())
        } else {
            Err("target outlet quality between the inlet quality and 1".to_string())
        }
    };
    // Outlet Tsat target: given, or from the outlet pressure (option 1).
    let tsat_out_c = if req.mode == 1 {
        if !(req.p_out_kpa > 0.0) {
            return Err("outlet pressure must be > 0".into());
        }
        c(tb
            .sat_at_p(req.p_out_kpa, false)
            .map_err(|e| format!("outlet pressure out of table: {}", e.0))?
            .t)
    } else {
        req.tsat_out_c
    };
    // EVAP's iteration missed its targets (options 1, 3 and 8) and the
    // bracketed search found the point.
    let mut by_search = false;
    let (run, cr) = match req.mode {
        2 => {
            if !(req.p_out_kpa > 0.0) {
                return Err("outlet pressure must be > 0".into());
            }
            check_x_out()?;
            let (run, c) = solve_mode_quality(
                tb,
                &geo,
                air,
                air_flow_m3h,
                OutTarget::POut(req.p_out_kpa),
                req.x_out_target,
                req.x_in,
                mref_kgh,
                req.n_sections,
            )?;
            (run, c)
        }
        4 => {
            below_air(req.tsat_out_c, "outlet Tsat")?;
            check_x_out()?;
            let (run, c) = solve_mode_quality(
                tb,
                &geo,
                air,
                air_flow_m3h,
                OutTarget::TsatOut(req.tsat_out_c),
                req.x_out_target,
                req.x_in,
                mref_kgh,
                req.n_sections,
            )?;
            (run, c)
        }
        5 => {
            if !(req.p_in_kpa > 0.0) {
                return Err("inlet pressure must be > 0".into());
            }
            let m = mref_kgh / 3600.0;
            let c = evaluate_x(
                tb,
                &geo,
                air,
                air_flow_m3h,
                req.p_in_kpa,
                m,
                req.n_sections,
                req.x_in,
            )?;
            let run = run_from_coil(tb, &c, req.p_in_kpa, m, 1);
            (run, c)
        }
        8 => {
            below_air(req.tsat_out_c, "outlet Tsat")?;
            let (run, c, searched) = solve_mode8_assisted(
                tb,
                &geo,
                air,
                air_flow_m3h,
                req.tsat_out_c,
                req.sh_k,
                req.x_in,
                mref_kgh,
                req.n_sections,
            )?;
            by_search = searched;
            (run, c)
        }
        1 | 3 => {
            below_air(tsat_out_c, "outlet Tsat")?;
            if robust {
                let (run, c) = solve_mode3_robust(
                    tb,
                    &geo,
                    air,
                    air_flow_m3h,
                    tsat_out_c,
                    req.sh_k,
                    req.x_in,
                    mref_kgh,
                    req.n_sections,
                )?;
                (run, c)
            } else {
                let (run, c, searched) = solve_mode3_assisted(
                    tb,
                    &geo,
                    air,
                    air_flow_m3h,
                    tsat_out_c,
                    req.sh_k,
                    req.x_in,
                    mref_kgh,
                    req.n_sections,
                )?;
                by_search = searched;
                (run, c)
            }
        }
        6 => {
            let (run, c) = solve_mode6_with_coil(
                tb,
                &geo,
                air,
                air_flow_m3h,
                req.tsat_in_c,
                req.x_in,
                mref_kgh,
                req.n_sections,
            )?;
            (run, c)
        }
        7 => {
            if req.tsat_in_c >= req.air_t_c {
                return Err("inlet Tsat must be below the air temperature".into());
            }
            if req.tsat_out_c >= req.tsat_in_c {
                return Err(
                    "outlet Tsat must be below inlet Tsat (pressure drop > 0)"
                        .into(),
                );
            }
            let sat_p = |t_c: f64| {
                tb.sat_t(t_c + T0, false)
                    .map(|s| s.p)
                    .map_err(|e| format!("Tsat {t_c} °C out of table: {}", e.0))
            };
            let p_in = sat_p(req.tsat_in_c)?;
            let p_out = sat_p(req.tsat_out_c)?;
            let (run, c) = solve_mode2_pressures(
                tb,
                &geo,
                air,
                air_flow_m3h,
                p_in,
                p_out,
                req.x_in,
                mref_kgh / 3600.0,
                req.n_sections,
            )?;
            (run, c)
        }
        m => return Err(format!("option {m} not supported (1 to 8)")),
    };

    if by_search {
        messages.push("EVAP's iteration did not converge here: point solved by bisection".into());
    }

    let t_sat_out = tb
        .sat_at_p(cr.p_out, false)
        .map(|s| s.t)
        .map_err(|e| format!("SAT_P outlet: {}", e.0))?;
    let sh = if cr.x_out >= 1.0 {
        (cr.t_ref_out - t_sat_out).max(0.0)
    } else {
        0.0
    };

    if matches!(req.mode, 1 | 3) {
        if (run.sh_out - req.sh_k).abs() > 0.5 || (sh - req.sh_k).abs() > REPORTED_TOL {
            warn = true;
            messages.push(format!(
                "superheat {:.2} K instead of {:.2} K (not converged)",
                sh, req.sh_k
            ));
        }
        let dt = c(t_sat_out) - tsat_out_c;
        // The solver stops within 0.5 kPa of the outlet pressure: at low
        // pressure that is more than 0.1 K, so the tolerance follows it.
        let tol = tb
            .sat_t(tsat_out_c + 273.15, false)
            .and_then(|s| tb.sat_at_p(s.p + REPORTED_TOL, false).map(|h| h.t - (tsat_out_c + 273.15)))
            .map_or(0.1, |d| d.abs().max(0.1));
        if dt.abs() > tol {
            warn = true;
            messages.push(format!(
                "outlet Tsat {:.2} °C instead of {:.2} °C",
                c(t_sat_out),
                tsat_out_c
            ));
        }
    }
    if req.mode == 7 {
        let dt = c(t_sat_out) - req.tsat_out_c;
        if dt.abs() > 0.1 {
            warn = true;
            messages.push(format!(
                "outlet Tsat {:.2} °C instead of {:.2} °C (not converged)",
                c(t_sat_out),
                req.tsat_out_c
            ));
        }
    }
    if matches!(req.mode, 2 | 4 | 8) {
        let missed = OutletTargets::for_mode(
            tb,
            req.mode.into(),
            Some(req.p_out_kpa),
            Some(req.tsat_out_c),
            req.sh_k,
            Some(req.x_out_target),
        )?
        .warnings(tb, &geo, &cr, cr.p_out, (cr.t_ref_out - t_sat_out).max(0.0));
        warn |= !missed.is_empty();
        messages.extend(missed);
    }
    if !matches!(req.mode, 2 | 4) && cr.x_out < 1.0 {
        warn = true;
        messages.push(format!(
            "two-phase outlet (x = {:.3}): no superheat",
            cr.x_out
        ));
    }
    if cr.air_rows.iter().any(|a| a.w_out < 0.0) {
        warn = true;
        messages.push(
            "negative outlet air humidity on a row (model latent balance): HR and condensate not significant at this point".into(),
        );
    }
    if let Some((bad, m)) = latent_check(&cr) {
        warn |= bad;
        messages.push(m);
    }
    if c(cr.t_ref_out) > req.air_t_c - 0.3 {
        warn = true;
        messages.push("very small refrigerant / air approach".into());
    }

    let w_in = rustevap::evap::air::w_from_rh(air.t, air.rh, p_air_kpa);
    let face = air_flow_m3h / 3600.0 / (geo.length * geo.height);
    let h_in = tb
        .pq_flash(run.p_in, req.x_in, tb.pc)
        .map(|f| f.h / tb.mm)
        .unwrap_or(f64::NAN);
    let h_out = h_in + cr.q_total / run.m_ref;

    let air_dp = rustevap::evap::air_dp::air_pressure_drop(&geo, &cr.air_rows, cr.m_air, p_air_kpa);
    let rows: Vec<RowOut> = cr
        .air_rows
        .iter()
        .enumerate()
        .map(|(i, a)| RowOut {
            air_dp_pa: air_dp.as_ref().ok().and_then(|d| d.rows.get(i)).map(|r| r.total()),
            surface: air_dp
                .as_ref()
                .ok()
                .and_then(|d| d.rows.get(i))
                .map(|r| r.surface.label())
                .unwrap_or(if a.delta > 0.0 { if a.frost { "frost" } else { "wet" } } else { "dry" })
                .into(),
            layer_mm: a.delta * 1e3,
            re_dh: air_dp.as_ref().ok().and_then(|d| d.rows.get(i)).map(|r| r.re_dh),
            air_wet_factor: air_dp.as_ref().ok().and_then(|d| d.rows.get(i)).map(|r| r.wet_factor),
            row: i + 1,
            t_in_c: c(a.t_in),
            t_out_c: c(a.t_out),
            rh_in_pct: 100.0 * rh_from_w(a.t_in, a.w_in, p_air_kpa),
            rh_out_pct: 100.0 * rh_from_w(a.t_out, a.w_out, p_air_kpa),
            q_w: a.q * 1e3,
            qs_w: a.q_sensible * 1e3,
            ql_w: a.q_latent * 1e3,
        })
        .collect();

    // Split circuits share their upstream tubes: each tube is listed once
    // (under the first circuit through it) and its heat is shared between
    // the circuits through it in proportion to their flows.
    let m_mean = run.m_ref / geo.circuits.len().max(1) as f64;
    let m_circ = |ci: usize| cr.m_circuits.get(ci).copied().unwrap_or(m_mean);
    let mut m_through = vec![0.0f64; geo.n_tubes() + 1];
    for (ci, circ) in geo.circuits.iter().enumerate() {
        for &t in circ {
            m_through[t] += m_circ(ci);
        }
    }
    let mut tubes = Vec::new();
    if req.detail {
        let mut listed = vec![false; geo.n_tubes() + 1];
        for (ci, circ) in geo.circuits.iter().enumerate() {
            for (pos, &t) in circ.iter().enumerate() {
                if std::mem::replace(&mut listed[t], true) {
                    continue;
                }
                let (ti, to, xi, xo, p, q) = cr.tubes[t - 1];
                let ta = cr.tube_air[t - 1];
                tubes.push(TubeOut {
                    tube: t,
                    row: geo.row_of(t) + 1,
                    circuit: ci + 1,
                    pos,
                    t_in_c: c(ti),
                    t_out_c: c(to),
                    x_in: xi,
                    x_out: xo,
                    p_kpa: p,
                    q_w: q * 1e3,
                    t_air_in_c: c(ta.t_air_in),
                    t_air_out_c: c(ta.t_air_out),
                    rh_air_in_pct: 100.0 * rh_from_w(ta.t_air_in, ta.w_air_in, p_air_kpa),
                    t_surf_c: c(ta.t_surf),
                    wet: ta.wet,
                });
            }
        }
        tubes.sort_by_key(|t| t.tube);
    }

    let circuit_out: Vec<CircuitOut> = geo
        .circuits
        .iter()
        .enumerate()
        .map(|(ci, circ)| {
            let last = *circ.last().unwrap_or(&1);
            let (_, t_out, _, x_out, _, _) = cr.tubes[last - 1];
            let p_out = cr.p_out_circuits.get(ci).copied().unwrap_or(cr.p_out);
            let m = m_circ(ci);
            let sh = match tb.sat_at_p(p_out, false) {
                Ok(s) if x_out >= 1.0 => (t_out - s.t).max(0.0),
                _ => 0.0,
            };
            CircuitOut {
                circuit: ci + 1,
                n_tubes: circ.len(),
                inlet_tube: circ.first().copied().unwrap_or(0),
                outlet_tube: last,
                m_kgh: m * 3600.0,
                flow_ratio: if m_mean > 0.0 { m / m_mean } else { 0.0 },
                q_w: circ
                    .iter()
                    .map(|&t| if m_through[t] > 0.0 { cr.tubes[t - 1].5 * m / m_through[t] } else { 0.0 })
                    .sum::<f64>()
                    * 1e3,
                p_out_kpa: p_out,
                dp_kpa: run.p_in - p_out,
                t_out_c: c(t_out),
                x_out,
                sh_k: sh,
            }
        })
        .collect();

    // Q of the solver's last evaluation, as the case driver reports it (and
    // EVAP in SI.RES); the sensible/latent split comes from the coil detail.
    let q_w = n_slabs * run.q_total * 1e3;
    Ok(SimResult {
        status: if warn { "warning" } else { "ok" }.into(),
        messages,
        mode: req.mode,
        q_total_w: q_w,
        q_sens_w: n_slabs * cr.q_sensible * 1e3,
        q_lat_w: n_slabs * cr.q_latent * 1e3,
        shr: if q_w > 0.0 {
            n_slabs * cr.q_sensible * 1e3 / q_w
        } else {
            0.0
        },
        fan_w: geo.fan_power_w,
        q_net_w: q_w - geo.fan_power_w,
        m_ref_kgs: n_slabs * run.m_ref,
        m_ref_kgh: n_slabs * run.m_ref * 3600.0,
        p_in_kpa: run.p_in,
        p_out_kpa: cr.p_out,
        dp_kpa: run.p_in - cr.p_out,
        dp_report_kpa: cr.dp_report,
        dp_fric_kpa: cr.dp_fric,
        dp_acc_kpa: cr.dp_acc,
        dp_bend_kpa: cr.dp_bend,
        t_sat_in_c: tb
            .sat_at_p(run.p_in, false)
            .map(|s| c(s.t))
            .unwrap_or(f64::NAN),
        t_ref_in_c: tb
            .pq_flash(run.p_in, req.x_in, tb.pc)
            .map(|f| c(f.t))
            .unwrap_or(f64::NAN),
        t_sat_out_c: c(t_sat_out),
        t_ref_out_c: c(cr.t_ref_out),
        sh_k: sh,
        x_in: req.x_in,
        x_out: cr.x_out,
        h_in_kjkg: h_in,
        h_out_kjkg: h_out,
        air_t_out_c: c(cr.t_air_out),
        air_rh_out_pct: 100.0 * rh_from_w(cr.t_air_out, cr.w_air_out, p_air_kpa),
        condensate_kgh: (n_slabs * cr.m_air * (w_in - cr.w_air_out) * 3600.0).max(0.0),
        face_velocity_ms: face,
        air_dp_pa: air_dp.as_ref().ok().map(|d| d.total),
        air_dp_fric_pa: air_dp.as_ref().ok().map(|d| d.friction),
        air_dp_acc_pa: air_dp.as_ref().ok().map(|d| d.accel),
        air_dp_note: match &air_dp {
            Ok(d) => d.correlation.to_string(),
            Err(e) => e.clone(),
        },
        air_dp_warnings: air_dp.as_ref().map(|d| d.warnings.clone()).unwrap_or_default(),
        fan_est_w: air_dp.as_ref().ok().filter(|_| req.fan_eff > 0.0).map(|d| {
            let rho_in = rustevap::evap::air_dp::rho_humid(air.t, w_in, p_air_kpa);
            n_slabs * cr.m_air / rho_in * d.total / req.fan_eff
        }),
        n_runs: run.n_runs,
        n_slabs: geo.n_slabs,
        n_circuits: geo.circuits.len(),
        rows,
        tubes,
        circuits: geo.circuits.clone(),
        circuit_out,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn coil() -> CoilDto {
        serde_json::from_str(&parse_dat(DEFAULT_DAT).unwrap()).unwrap()
    }

    #[test]
    fn embedded_r32_low_table() {
        // Same table as `Table::load` gives the command-line engine.
        let tb = table().unwrap();
        assert!(tb.low.is_some());
        assert!(tb.sat_at_p(0.8 * tb.pmin, false).is_ok());
    }

    #[test]
    fn mode6_readme_point() {
        let req = SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 6,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: 0.0,
            sh_k: 5.0,
            tsat_in_c: -5.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: true,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let r = simulate_req(&req).unwrap();
        eprintln!(
            "Q={:.1} W Qs={:.1} Ql={:.1} Pout={:.2} SH={:.2} Tair_out={:.2} tubes={}",
            r.q_total_w,
            r.q_sens_w,
            r.q_lat_w,
            r.p_out_kpa,
            r.sh_k,
            r.air_t_out_c,
            r.tubes.len()
        );
        for w in &r.rows {
            let qt: f64 = r.tubes.iter().filter(|t| t.row == w.row).map(|t| t.q_w).sum();
            // Tube rows and air rows have the same numbering.
            assert!((w.q_w - qt).abs() < 1.0, "row {}: air {} W, tubes {} W", w.row, w.q_w, qt);
        }
        assert_eq!(r.tubes.len(), 90);
        assert!((r.q_total_w - (r.q_sens_w + r.q_lat_w)).abs() < 1.0);
    }

    #[test]
    fn air_pressure_drop_plain_and_wavy() {
        let mut req = SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 6,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: 0.0,
            sh_k: 5.0,
            tsat_in_c: -5.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        // Default coil (wavy fins): Wang et al. 1997.
        let r = simulate_req(&req).unwrap();
        let dp_wavy = r.air_dp_pa.expect("wavy fins");
        assert!(r.air_dp_note.contains("wavy"), "{}", r.air_dp_note);
        // Plain fins: a few tens of Pa at ~1 m/s, the rows add up.
        req.coil.fin_type = 1;
        let r = simulate_req(&req).unwrap();
        let dp = r.air_dp_pa.expect("plain fins");
        // Same coil: wavy fins have more friction than plain fins.
        assert!((1.1..3.0).contains(&(dp_wavy / dp)), "wavy {dp_wavy} plain {dp}");
        // Louver fins: Wang, Chen & Jang 1996 + tube bank; lanced: none.
        req.coil.fin_type = 4;
        let rl = simulate_req(&req).unwrap();
        assert!(rl.air_dp_pa.is_some() && rl.air_dp_note.contains("louver"), "{}", rl.air_dp_note);
        req.coil.fin_type = 3;
        assert!(simulate_req(&req).unwrap().air_dp_pa.is_none());
        // Forced plain-fin law on lanced fins.
        req.air_f_corr = "wang2000".into();
        assert!(simulate_req(&req).unwrap().air_dp_note.contains("applied to lanced"));
        req.air_f_corr = String::new();
        req.coil.fin_type = 1;
        eprintln!("air dP {dp:.2} Pa, fan {:?} W, rows {:?}", r.fan_est_w, r.rows.iter().map(|w| (w.air_dp_pa, w.surface.clone())).collect::<Vec<_>>());
        assert!((3.0..80.0).contains(&dp), "{dp}");
        let sum: f64 = r.rows.iter().filter_map(|w| w.air_dp_pa).sum();
        assert!((sum - dp).abs() < 1e-9);
        let fan = r.fan_est_w.unwrap();
        // V̇·ΔP/η with V̇ ≈ 3000 m³/h at the inlet density.
        assert!((fan / (3000.0 / 3600.0 * dp / 0.5) - 1.0).abs() < 0.05, "{fan}");
        // Re on Dh reported, smaller than Re on Dc (Dh < Dc for these fins).
        for w in &r.rows {
            assert!(w.re_dh.unwrap() > 0.0);
            let k = w.air_wet_factor.unwrap();
            // Plain fins: the wet correlation replaces the multiplier.
            assert_eq!(k, 1.0);
        }
        // Gray & Webb 1986: same order of magnitude.
        req.air_f_corr = "graywebb1986".into();
        let dp_gw = simulate_req(&req).unwrap().air_dp_pa.unwrap();
        assert!((0.5..1.5).contains(&(dp_gw / dp)), "{dp_gw} vs {dp}");
        // Adjustment: ×1.2 on the friction.
        req.air_f_corr = String::new();
        req.air_f_c = 1.2;
        let r12 = simulate_req(&req).unwrap();
        assert!((r12.air_dp_fric_pa.unwrap() / r.air_dp_fric_pa.unwrap() - 1.2).abs() < 1e-9);
        // With an adjustment, wavy fins use the plain-fin correlation.
        req.coil.fin_type = 2;
        let rw = simulate_req(&req).unwrap();
        assert!(rw.air_dp_pa.is_some() && rw.air_dp_note.contains("wavy"), "{}", rw.air_dp_note);
        // Bad options are refused.
        req.air_f_corr = "nope".into();
        assert!(simulate_req(&req).is_err());
        // Warm humid air on plain fins: wet rows, wet plain-fin law.
        req.air_f_corr = String::new();
        req.air_f_c = 1.0;
        req.coil.fin_type = 1;
        req.air_t_c = 27.0;
        req.air_rh_pct = 60.0;
        req.tsat_in_c = 5.0;
        let rw = simulate_req(&req).unwrap();
        assert!(rw.rows.iter().any(|w| w.surface == "wet"), "{:?}", rw.rows.iter().map(|w| &w.surface).collect::<Vec<_>>());
        assert!(rw.air_dp_note.contains("wet plain fins"), "{}", rw.air_dp_note);
        // Wavy fins: dry friction × measured wet / dry ratio.
        req.coil.fin_type = 2;
        let rv = simulate_req(&req).unwrap();
        assert!(rv.air_dp_note.contains("wet wavy fins"), "{}", rv.air_dp_note);
        assert!(rv.rows.iter().all(|w| w.surface != "wet" || w.air_wet_factor == Some(1.6)));
        // Louver fins: wet law, scaled by the adjustment (its dry law is a
        // louver one), but not when a plain-fin law is forced.
        req.coil.fin_type = 4;
        let rl = simulate_req(&req).unwrap();
        assert!(rl.air_dp_note.contains("wet louver fins"), "{}", rl.air_dp_note);
        assert!(rl.rows.iter().all(|w| w.surface == "wet"));
        req.air_f_c = 1.5;
        let rla = simulate_req(&req).unwrap();
        assert!((rla.air_dp_fric_pa.unwrap() / rl.air_dp_fric_pa.unwrap() - 1.5).abs() < 1e-9);
        req.air_f_corr = "wang2000".into();
        let rlf = simulate_req(&req).unwrap();
        assert!((rlf.air_dp_fric_pa.unwrap() / rl.air_dp_fric_pa.unwrap() - 1.0).abs() < 1e-9);
        req.air_f_corr = String::new();
        req.air_f_c = 1.0;
        // Lanced fins: available without a dry law when all the rows are
        // wet; the adjustment leaves the wet slit-fin law as it is.
        req.coil.fin_type = 3;
        let rs = simulate_req(&req).unwrap();
        let all_wet = rs.rows.iter().all(|w| w.surface == "wet");
        assert!(all_wet, "{:?}", rs.rows.iter().map(|w| &w.surface).collect::<Vec<_>>());
        let dp_slit = rs.air_dp_pa.expect("wet lanced fins");
        eprintln!("wet dP: plain {:?}, wavy {:?}, lanced {dp_slit}, louver {:?}", rw.air_dp_pa, rv.air_dp_pa, rl.air_dp_pa);
        assert!(dp_slit > rw.air_dp_pa.unwrap(), "lanced {dp_slit} plain {:?}", rw.air_dp_pa);
        req.air_f_c = 1.5;
        let ra = simulate_req(&req).unwrap();
        assert!((ra.air_dp_pa.unwrap() - dp_slit).abs() < 1e-9);
        assert!(ra.air_dp_warnings.iter().any(|m| m.contains("adjustment not applied")));
    }

    #[test]
    fn mode3_point() {
        let req = SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 3,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: -5.0,
            sh_k: 5.0,
            tsat_in_c: 0.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let r = simulate_req(&req).unwrap();
        eprintln!(
            "Q={:.1} W m={:.2} kg/h Pin={:.2} Pout={:.2} SH={:.2} status={} {:?}",
            r.q_total_w, r.m_ref_kgh, r.p_in_kpa, r.p_out_kpa, r.sh_k, r.status, r.messages
        );
        assert!(r.q_total_w > 5000.0);
    }

    #[test]
    fn mode7_two_sat_temps() {
        let req = SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 7,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: -6.0,
            sh_k: 5.0,
            tsat_in_c: -5.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let r = simulate_req(&req).unwrap();
        eprintln!(
            "mode7 Q={:.1} W m={:.2} kg/h Tsat {:.2}/{:.2} SH={:.2} {:?}",
            r.q_total_w, r.m_ref_kgh, r.t_sat_in_c, r.t_sat_out_c, r.sh_k, r.messages
        );
        assert!((r.t_sat_out_c + 6.0).abs() < 0.05);
        assert!((r.t_sat_in_c + 5.0).abs() < 0.05);
    }

    #[test]
    fn air_pressure_changes_latent() {
        let mk = |p: f64| SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 6,
            air_flow_m3h: 3000.0,
            air_t_c: 20.0,
            air_rh_pct: 80.0,
            air_p_hpa: p,
            airflow_adjust: false,
            tsat_out_c: 0.0,
            sh_k: 5.0,
            tsat_in_c: 5.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 250.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let a = simulate_req(&mk(985.0)).unwrap();
        let b = simulate_req(&mk(1013.25)).unwrap();
        assert!(b.q_lat_w < a.q_lat_w);
    }

    #[test]
    fn dat_roundtrip() {
        let j = parse_dat(DEFAULT_DAT).unwrap();
        let back = write_dat(&j).unwrap();
        assert_eq!(back.replace('\r', ""), DEFAULT_DAT.replace('\r', ""));
    }

    /// Request on `dat` at 27 °C, 50 % RH, 985 hPa, 250 kg/h of R32.
    fn request(dat: &str, mode: u8) -> SimRequest {
        let coil: CoilDto = serde_json::from_str(&parse_dat(dat).unwrap()).unwrap();
        SimRequest {
            air_flow_m3h: coil.airflow_m3min * 60.0,
            coil,
            fluid: String::new(),
            mode,
            air_t_c: 27.0,
            air_rh_pct: 50.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: 10.0,
            sh_k: 5.0,
            tsat_in_c: 10.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 1000.0,
            x_out_target: 0.95,
            mref_kgh: 250.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: true,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        }
    }

    /// The coil results are those of the last row: air enters at row 1.
    #[test]
    fn air_outlet_is_the_last_row() {
        let r = simulate_req(&request(DEFAULT_DAT, 6)).unwrap();
        let last = r.rows.last().unwrap();
        assert!((r.air_t_out_c - last.t_out_c).abs() < 0.5, "{} {}", r.air_t_out_c, last.t_out_c);
        assert!(r.air_t_out_c < r.rows[0].t_out_c - 5.0);
        // Condensate and latent capacity: about 2.45 MJ/kg.
        let hfg = r.q_lat_w * 3.6 / r.condensate_kgh;
        assert!((2300.0..2600.0).contains(&hfg), "hfg {hfg} kJ/kg");
    }

    /// Geometries with slabs, split circuits or a velocity profile: same
    /// result as the engine run on the `.DAT` itself, and same file back.
    #[test]
    fn dat_features_reach_the_engine() {
        // Four-point profile in the place of the one-point (uniform) one.
        let profile = DEFAULT_DAT
            .replace('\r', "")
            .replace("\n1\n0.1,0.0,", "\n4\n0.7,205.2,498.5,712.4,")
            .replace("\n1.00,0.0,0.0,0.0,", "\n1.87,0.79,1.37,0.2,");
        let base = simulate_req(&request(DEFAULT_DAT, 6)).unwrap();
        for (name, dat) in [
            ("slabs", include_str!("../../tests/data/multislab.dat")),
            ("split", include_str!("../../examples/evap-cond/HX/EVAP1n.dat")),
            ("profile", profile.as_str()),
        ] {
            let g = CoilGeometry::parse(dat).unwrap();
            let dto = CoilDto::from_geo(&g);
            let back = CoilGeometry::parse(&dto.to_geo().unwrap().to_dat()).unwrap();
            assert_eq!(back.n_slabs, g.n_slabs, "{name}");
            assert_eq!(back.circuits, g.circuits, "{name}");
            assert_eq!(back.profile_vel, g.profile_vel, "{name}");

            let req = request(dat, 6);
            let r = simulate_req(&req).unwrap();
            let opc = rustevap::evap::opc::Opc {
                mode: 6,
                air_t_c: req.air_t_c,
                air_p_kpa: req.air_p_hpa / 10.0,
                rh: req.air_rh_pct / 100.0,
                p_in_kpa: None,
                p_out_kpa: None,
                t_sat_out_c: None,
                sh_c: None,
                t_sat_in_c: Some(req.tsat_in_c),
                sh_in_c: None,
                x_out_target: None,
                x_in: req.x_in,
                m_ref_kg_h: req.mref_kgh,
            };
            let (_, d) = rustevap::evap::driver::solve(table().unwrap(), &g, &opc, req.n_sections).unwrap();
            assert!((r.q_total_w / 1e3 - d.q_total).abs() < 1e-9 * d.q_total, "{name}: {} {}", r.q_total_w, d.q_total);
            assert!((r.m_ref_kgh - req.mref_kgh).abs() < 1e-9, "{name}");
            match name {
                "slabs" => assert_eq!(r.n_slabs, 2),
                "split" => assert_eq!((r.n_circuits, r.tubes.len()), (2, g.n_tubes())),
                _ => assert!(r.q_total_w < 0.98 * base.q_total_w),
            }
            let sq: f64 = r.circuit_out.iter().map(|c| c.q_w).sum();
            assert!((sq * r.n_slabs as f64 - r.q_total_w).abs() < 2.0, "{name}: {sq}");
        }
    }

    /// Targets out of reach are refused, those reached carry no warning (see
    /// also `jump_at_the_target_is_reported`).
    #[test]
    fn targets_reached_or_refused() {
        for p_out in [1000.0, 400.0] {
            let r = simulate_req(&SimRequest { p_out_kpa: p_out, ..request(DEFAULT_DAT, 2) }).unwrap();
            assert!(!r.messages.iter().any(|m| m.contains("not converged")), "{:?}", r.messages);
            assert!((r.p_out_kpa - p_out).abs() < 0.5 && (r.x_out - 0.95).abs() < 0.005, "P {} x {}", r.p_out_kpa, r.x_out);
        }
        let e = simulate_req(&SimRequest { sh_k: 20.0, ..request(DEFAULT_DAT, 8) }).err().expect("warmer than the air");
        assert!(e.contains("above the air temperature"), "{e}");
    }

    /// The web API must give the case driver's results (`run_evap`) for
    /// every EVAP option: each point is also written as a case (`EVAP.dat`,
    /// positional `EVAP.opc`, `evset.txt`, R32 table) and run by
    /// `driver::run_case`.
    #[test]
    fn parity_with_driver() {
        let mk = |mode: u8| SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: -5.0,
            sh_k: 5.0,
            tsat_in_c: 0.0,
            x_in: 0.2,
            p_in_kpa: 718.6,
            p_out_kpa: 690.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: true,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let dir = std::env::temp_dir().join(format!("evap_wasm_parity_{}", std::process::id()));
        /// Removes the directory even when an assertion fails.
        struct RmOnDrop(std::path::PathBuf);
        impl Drop for RmOnDrop {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _cleanup = RmOnDrop(dir.clone());
        // Positional `.opc` values after air T, P and RH (EVAP's order).
        for (mode, vals) in [
            (1, "690.0,5.0,0.2,150.0"),
            (2, "690.0,0.95,0.2,150.0"),
            (3, "-5.0,5.0,0.2,150.0"),
            (4, "-5.0,0.95,0.2,150.0"),
            (5, "718.6,0.2,150.0"),
            (8, "-5.0,5.0,0.2,150.0"),
        ] {
            let case = dir.join(format!("m{mode}"));
            std::fs::create_dir_all(case.join("HX")).unwrap();
            std::fs::create_dir_all(case.join("TABLE")).unwrap();
            std::fs::copy(
                concat!(env!("CARGO_MANIFEST_DIR"), "/../data/fluids/R32.evp"),
                case.join("TABLE/table.evp"),
            )
            .unwrap();
            std::fs::write(case.join("HX/EVAP.dat"), DEFAULT_DAT).unwrap();
            let opc: String = std::iter::once(mode.to_string())
                .chain(["5.0", "98.5", "0.9"].into_iter().chain(vals.split(',')).map(|v| format!("value ,{v}")))
                .map(|l| l + "\r\n")
                .collect();
            std::fs::write(case.join("HX/EVAP.opc"), opc).unwrap();
            std::fs::write(
                case.join("HX/evset.txt"),
                "HTC evaporation correlation    ,1\r\n0=N, 1=Y for airflow adjust.   ,0\r\nNumber of sections in a tube   ,4\r\n",
            )
            .unwrap();
            let d = rustevap::evap::driver::run_case(&case).unwrap();
            let (q, m, p_in) = (d.q_total, d.m_ref_kg_h, d.p_in);
            let r = simulate_req(&mk(mode)).unwrap();
            eprintln!("mode {mode}: Q={:.3} m={:.2} Pin={:.1} {:?}", r.q_total_w / 1e3, r.m_ref_kgh, r.p_in_kpa, r.messages);
            eprintln!("driver {mode}: Q={q:.12} m={m:.12} Pin={p_in:.12} / api Q={:.12} m={:.12} Pin={:.12}", r.q_total_w / 1e3, r.m_ref_kgh, r.p_in_kpa);
            assert!((r.q_total_w / 1e3 - q).abs() < 1e-9 * q, "mode {mode} Q");
            assert!((r.m_ref_kgh - m).abs() < 1e-9 * m, "mode {mode} m");
            assert!((r.p_in_kpa - p_in).abs() < 1e-9 * p_in, "mode {mode} P_in");
            // Circuit split: flows add up to the total, Q to the coil Q.
            let sm: f64 = r.circuit_out.iter().map(|c| c.m_kgh).sum();
            let sq: f64 = r.circuit_out.iter().map(|c| c.q_w).sum();
            assert_eq!(r.circuit_out.len(), r.n_circuits);
            assert!((sm - r.m_ref_kgh).abs() < 1e-6 * r.m_ref_kgh, "mode {mode} sum m");
            assert!((sq - r.q_total_w).abs() < 2.0, "mode {mode} sum Q {sq} {}", r.q_total_w);
        }
        let _ = std::fs::remove_dir_all(&dir);
        // The fast option no longer changes anything: one evaluation per
        // coil call is the default since the balance loop matches EVAP's.
        let a = simulate_req(&mk(3)).unwrap();
        let r = simulate_req(&SimRequest { fast: true, ..mk(3) }).unwrap();
        assert_eq!(r.q_total_w, a.q_total_w);
        assert_eq!(r.p_in_kpa, a.p_in_kpa);
    }

    /// A pure fluid below its main table's lowest pressure: the interface
    /// attaches `<fluid>.low.evp` as the command line does, so both give the
    /// same result (R134a, option 5 at P_in 60 kPa < pmin 75 kPa).
    #[test]
    fn parity_low_table_r134a() {
        let fl = concat!(env!("CARGO_MANIFEST_DIR"), "/../data/fluids/");
        let main = std::fs::read_to_string(format!("{fl}R134a.evp")).unwrap();
        let low = std::fs::read_to_string(format!("{fl}R134a.low.evp")).unwrap();
        let req = SimRequest {
            coil: coil(),
            fluid: "R134a_low_test".into(),
            mode: 5,
            air_flow_m3h: 3000.0,
            air_t_c: -20.0,
            air_rh_pct: 70.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: -34.0,
            sh_k: 5.0,
            tsat_in_c: 0.0,
            x_in: 0.2,
            p_in_kpa: 60.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 20.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        load_fluid("R134a_low_test", &main, Some(&low)).unwrap();
        let r = simulate_req(&req).unwrap();
        let case = std::env::temp_dir().join(format!("evap_wasm_low_{}", std::process::id()));
        /// Removes the directory even when an assertion fails.
        struct RmOnDrop(std::path::PathBuf);
        impl Drop for RmOnDrop {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _cleanup = RmOnDrop(case.clone());
        std::fs::create_dir_all(case.join("HX")).unwrap();
        std::fs::create_dir_all(case.join("TABLE")).unwrap();
        std::fs::write(case.join("TABLE/table.evp"), &main).unwrap();
        std::fs::write(case.join("HX/EVAP.dat"), DEFAULT_DAT).unwrap();
        let opc: String = ["5", "-20.0", "98.5", "0.7", "60.0", "0.2", "20.0"]
            .iter()
            .enumerate()
            .map(|(i, v)| if i == 0 { format!("{v}\r\n") } else { format!("value ,{v}\r\n") })
            .collect();
        std::fs::write(case.join("HX/EVAP.opc"), opc).unwrap();
        std::fs::write(
            case.join("HX/evset.txt"),
            "HTC evaporation correlation    ,1\r\n0=N, 1=Y for airflow adjust.   ,0\r\nNumber of sections in a tube   ,4\r\n",
        )
        .unwrap();
        let d = rustevap::evap::driver::run_case(&case).unwrap();
        let _ = std::fs::remove_dir_all(&case);
        eprintln!("low R134a: api Q={:.6} Pin={:.3} Pout={:.3} / cli Q={:.6} Pin={:.3}", r.q_total_w / 1e3, r.p_in_kpa, r.p_out_kpa, d.q_total, d.p_in);
        assert!(r.p_in_kpa < 75.0 && r.p_out_kpa < 75.0, "point not below the main table");
        assert!((r.q_total_w / 1e3 - d.q_total).abs() < 1e-9 * d.q_total, "Q");
        assert!((r.p_in_kpa - d.p_in).abs() < 1e-9 * d.p_in, "P_in");
        // Without the extension the interface used to differ from the CLI.
        load_fluid("R134a_nolow_test", &main, None).unwrap();
        let n = simulate_req(&SimRequest { fluid: "R134a_nolow_test".into(), ..req });
        eprintln!("without low table: {:?}", n.as_ref().map(|n| (n.q_total_w, n.p_in_kpa)));
        assert!(n.map_or(true, |n| n.q_total_w != r.q_total_w));
    }

    /// Option 3 below 100 kPa of inlet pressure (R134a, outlet Tsat
    /// -33 °C): EVAP's 100 kPa floor on P_in used to stop the solver at
    /// -28.1 °C with 3.2 K of superheat. Further down (-42 °C) the point is
    /// out of reach and the error names the fluid table and the pressure.
    ///
    /// Not -34 °C: EVAP's iteration does not converge there, and where it
    /// stops (superheat 4.2 to 5.9 K) depends on the last bits of the
    /// arithmetic, hence on the platform.
    #[test]
    fn option3_below_100_kpa_r134a() {
        let fl = concat!(env!("CARGO_MANIFEST_DIR"), "/../data/fluids/");
        let main = std::fs::read_to_string(format!("{fl}R134a.evp")).unwrap();
        let low = std::fs::read_to_string(format!("{fl}R134a.low.evp")).unwrap();
        load_fluid("R134a_floor_test", &main, Some(&low)).unwrap();
        let mk = |tsat: f64| SimRequest {
            coil: coil(),
            fluid: "R134a_floor_test".into(),
            mode: 3,
            air_flow_m3h: 3000.0,
            air_t_c: -25.0,
            air_rh_pct: 70.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: tsat,
            sh_k: 5.0,
            tsat_in_c: 0.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 50.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        for tsat in [-32.0, -33.0, -34.0] {
            let r = simulate_req(&mk(tsat)).unwrap();
            eprintln!("R134a {tsat} °C: Q={:.3} P_in={:.2} SH={:.2} {:?}", r.q_total_w / 1e3, r.p_in_kpa, r.sh_k, r.messages);
            assert_eq!(r.status, "ok", "{:?}", r.messages);
            assert!(r.p_in_kpa < 100.0, "P_in={}", r.p_in_kpa);
            assert!((r.sh_k - 5.0).abs() < 0.6, "SH={}", r.sh_k);
        }
        // Too cold for this coil: the flow stays limited by the pressure
        // drop, far from the superheat asked for.
        let e = simulate_req(&mk(-42.0)).err().expect("-42 °C has no solution");
        eprintln!("{e}");
        assert!(e.contains("no solution") && e.contains("pressure drop"), "{e}");
    }

    /// Fast mode = `BAL_FAST=1`: single evaluation, Coil1 within 0.1 % of
    /// the converged flow split.
    #[test]
    fn fast_mode_close_to_default() {
        let mk = |fast: bool| SimRequest {
            coil: coil(),
            fluid: String::new(),
            mode: 6,
            air_flow_m3h: 3000.0,
            air_t_c: 5.0,
            air_rh_pct: 90.0,
            air_p_hpa: 985.0,
            airflow_adjust: false,
            tsat_out_c: 0.0,
            sh_k: 5.0,
            tsat_in_c: -5.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 150.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: false,
            fast,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let a = simulate_req(&mk(false)).unwrap();
        let b = simulate_req(&mk(true)).unwrap();
        eprintln!("fast: Q {:.1} -> {:.1} W, SH {:.2} -> {:.2}", a.q_total_w, b.q_total_w, a.sh_k, b.sh_k);
        assert!((a.q_total_w - b.q_total_w).abs() < 1e-3 * a.q_total_w);
        // The guard does not leak into the next call.
        let c = simulate_req(&mk(false)).unwrap();
        assert_eq!(a.q_total_w.to_bits(), c.q_total_w.to_bits());
    }

    /// A coil whose circuits split (several tubes lead to one tube, EVAP's
    /// branched circuits) is accepted by the web evaporator: each tube is
    /// listed once and the circuits add up to the coil.
    #[test]
    fn split_circuits() {
        let path = format!("{}/../examples/evap-cond/HX/COND12n.dat", env!("CARGO_MANIFEST_DIR"));
        let j = parse_dat(&std::fs::read_to_string(path).unwrap()).unwrap();
        let v: serde_json::Value = serde_json::from_str(&validate(&j)).unwrap();
        assert_eq!(v["ok"], true, "{v}");
        let req = SimRequest {
            coil: serde_json::from_str(&j).unwrap(),
            fluid: String::new(),
            mode: 6,
            air_flow_m3h: 3000.0,
            air_t_c: 27.0,
            air_rh_pct: 50.0,
            air_p_hpa: 1013.25,
            airflow_adjust: false,
            tsat_out_c: 0.0,
            sh_k: 5.0,
            tsat_in_c: 7.0,
            x_in: 0.2,
            p_in_kpa: 0.0,
            p_out_kpa: 0.0,
            x_out_target: 0.95,
            mref_kgh: 60.0,
            n_sections: 4,
            htc: 1,
            solver: "evap".into(),
            detail: true,
            fast: false,
            fan_eff: 0.5,
            air_f_corr: String::new(),
            air_f_c: 1.0,
            air_f_n: 0.0,
        };
        let r = simulate_req(&req).unwrap();
        eprintln!("split: Q={:.1} W circuits={} {:?}", r.q_total_w, r.n_circuits, r.messages);
        assert_eq!(r.tubes.len(), 40);
        let sq: f64 = r.circuit_out.iter().map(|c| c.q_w).sum();
        let sm: f64 = r.circuit_out.iter().map(|c| c.m_kgh).sum();
        assert!((sq - r.q_total_w).abs() < 1e-6 * r.q_total_w, "{sq} {}", r.q_total_w);
        assert!((sm - r.m_ref_kgh).abs() < 1e-6 * r.m_ref_kgh);
        let tq: f64 = r.tubes.iter().map(|t| t.q_w).sum();
        assert!((tq - r.q_total_w).abs() < 1.0);
    }
}

#[cfg(test)]
mod review_fixes {
    use super::*;

    fn req(extra: serde_json::Value) -> SimRequest {
        let coil: serde_json::Value = serde_json::from_str(&parse_dat(DEFAULT_DAT).unwrap()).unwrap();
        let mut v = serde_json::json!({"coil": coil, "mode": 6, "air_flow_m3h": 3000.0, "air_t_c": 27.0,
            "air_rh_pct": 50.0, "tsat_in_c": 5.0, "tsat_out_c": 5.0, "sh_k": 5.0, "x_in": 0.2, "mref_kgh": 150.0});
        for (k, x) in extra.as_object().unwrap() {
            v[k] = x.clone();
        }
        serde_json::from_value(v).unwrap()
    }

    /// The air flow adjustment applies the factor of the case driver.
    #[test]
    fn airflow_adjust_applies() {
        let off = simulate_req(&req(serde_json::json!({"airflow_adjust": false}))).unwrap();
        let on = simulate_req(&req(serde_json::json!({"airflow_adjust": true}))).unwrap();
        let ratio = on.face_velocity_ms / off.face_velocity_ms;
        assert!((ratio - rustevap::evap::geom::AIRFLOW_ADJUST_FACTOR).abs() < 1e-9, "{ratio}");
    }

    /// The inlet Tsat is the dew point at P_in: for a zeotropic blend in
    /// mode 6 it gives back the input, the inlet temperature is lower.
    #[test]
    fn blend_inlet_tsat_is_dew() {
        let root = env!("CARGO_MANIFEST_DIR");
        let txt = std::fs::read_to_string(format!("{root}/../data/fluids/R407C.evp")).unwrap();
        load_fluid("R407C", &txt, None).unwrap();
        let r = simulate_req(&req(serde_json::json!({"fluid": "R407C"}))).unwrap();
        assert!((r.t_sat_in_c - 5.0).abs() < 0.02, "Tsat_in {}", r.t_sat_in_c);
        assert!(r.t_ref_in_c < r.t_sat_in_c - 2.0, "T_in {}", r.t_ref_in_c);
    }

    /// A point on which EVAP's iteration stops 20 kPa away from the outlet
    /// pressure is solved by the bracketed search, and says so. The total is
    /// the sum of its sensible and latent parts.
    #[test]
    fn unconverged_point_is_solved() {
        let root = env!("CARGO_MANIFEST_DIR");
        let txt = std::fs::read_to_string(format!("{root}/../data/fluids/R407C.evp")).unwrap();
        load_fluid("R407C", &txt, None).unwrap();
        let point = |solver: &str| simulate_req(&req(serde_json::json!({"fluid": "R407C", "mode": 3, "air_t_c": 5.0, "air_rh_pct": 90.0, "tsat_out_c": -5.0, "solver": solver}))).unwrap();
        let r = point("evap");
        assert_eq!(r.status, "ok", "{:?}", r.messages);
        assert!(r.messages.iter().any(|m| m.contains("bisection")), "{:?}", r.messages);
        assert!((r.sh_k - 5.0).abs() < 0.1 && (r.t_sat_out_c + 5.0).abs() < 0.05, "SH {} Tsat {}", r.sh_k, r.t_sat_out_c);
        assert!((r.q_total_w - r.q_sens_w - r.q_lat_w).abs() < 1e-6 * r.q_total_w, "{} {} {}", r.q_total_w, r.q_sens_w, r.q_lat_w);
        // Same search when it is asked for, without the message.
        let s = point("robust");
        assert_eq!(s.q_total_w, r.q_total_w);
        assert!(!s.messages.iter().any(|m| m.contains("bisection")), "{:?}", s.messages);
    }

    /// A superheat that would take the refrigerant above the air
    /// temperature is refused at once.
    /// Request on a sample coil of EVAP-COND, with another fluid than R32.
    fn sample_req(coil: &str, fluid: &str, extra: serde_json::Value) -> SimRequest {
        let root = env!("CARGO_MANIFEST_DIR");
        let table = |f: &str| std::fs::read_to_string(format!("{root}/../data/fluids/{f}.evp"));
        load_fluid(fluid, &table(fluid).unwrap(), table(&format!("{fluid}.low")).ok().as_deref()).unwrap();
        let dat = std::fs::read_to_string(format!("{root}/../{coil}")).unwrap();
        SimRequest { coil: serde_json::from_str(&parse_dat(&dat).unwrap()).unwrap(), fluid: fluid.into(), ..req(extra) }
    }

    /// Options 2 and 4 used to run away to 1000 t/h on these points.
    #[test]
    fn quality_targets_hold_a_sensible_flow() {
        let r = simulate_req(&sample_req("examples/evap-cond/HX/EVAP1n.dat", "R134a", serde_json::json!({
            "mode": 2, "air_flow_m3h": 1582.2, "air_t_c": -8.33, "air_rh_pct": 75.5, "p_out_kpa": 143.09, "x_out_target": 0.983,
            "x_in": 0.163, "mref_kgh": 59.59, "htc": 2, "n_sections": 1}))).unwrap();
        assert!((r.p_out_kpa - 143.09).abs() < 0.5 && (r.x_out - 0.983).abs() < 0.005, "P {} x {}", r.p_out_kpa, r.x_out);
        assert!((r.m_ref_kgh - 56.1).abs() < 1.0, "m {}", r.m_ref_kgh);
        // Too wet an outlet for the pressure drop of this coil.
        let e = simulate_req(&sample_req("examples/evap-cond/HX/EVAP5n.dat", "R152a", serde_json::json!({
            "mode": 4, "air_flow_m3h": 1526.2, "air_t_c": -0.64, "air_rh_pct": 24.5, "tsat_out_c": -17.61, "x_out_target": 0.723,
            "x_in": 0.287, "mref_kgh": 77.73, "n_sections": 1}))).err().expect("no solution");
        assert!(e.contains("no solution") && e.contains("quality"), "{e}");
    }

    /// The coil calculation jumps past the target: the closest state comes
    /// back with a warning.
    #[test]
    fn jump_at_the_target_is_reported() {
        let r = simulate_req(&sample_req("examples/evap-cond/HX/EVAPtut.dat", "R134a", serde_json::json!({
            "mode": 4, "air_flow_m3h": 1073.8, "air_t_c": 6.65, "air_rh_pct": 71.7, "tsat_out_c": -2.93, "x_out_target": 0.923,
            "x_in": 0.314, "mref_kgh": 44.55, "htc": 2, "n_sections": 1, "fast": true, "air_p_hpa": 1013.25}))).unwrap();
        assert_eq!(r.status, "warning");
        assert!((r.x_out - 0.923).abs() < 0.03, "x {}", r.x_out);
        assert!(r.messages.iter().any(|m| m.contains("outlet quality") && m.contains("not converged")), "{:?}", r.messages);
    }

    /// Start flow far beyond what the pressure drop allows.
    #[test]
    fn option7_comes_back_from_a_high_start_flow() {
        let point = |m: f64| {
            let r = simulate_req(&sample_req("Coil1.DAT", "R134a", serde_json::json!({
                "mode": 7, "air_flow_m3h": 8184.3, "air_t_c": 20.45, "air_rh_pct": 43.0, "tsat_in_c": 4.81, "tsat_out_c": 3.2,
                "x_in": 0.239, "mref_kgh": m, "n_sections": 1}))).unwrap();
            assert!((r.t_sat_out_c - 3.2).abs() < 0.05, "start {m}: Tsat {}", r.t_sat_out_c);
            r.m_ref_kgh
        };
        let (low, high) = (point(100.0), point(826.86));
        assert!((high / low - 1.0).abs() < 1e-3, "{low} {high}");
    }

    #[test]
    fn option8_unconverged_point_is_solved() {
        let r = simulate_req(&sample_req("examples/evap-cond/HX/EVAPtut.dat", "R410A", serde_json::json!({
            "mode": 8, "air_flow_m3h": 1163.1, "air_t_c": -0.74, "air_rh_pct": 76.6, "tsat_out_c": -18.46, "sh_k": 4.11,
            "x_in": 0.372, "mref_kgh": 64.18}))).unwrap();
        assert_eq!(r.status, "ok", "{:?}", r.messages);
        assert!(r.messages.iter().any(|m| m.contains("bisection")), "{:?}", r.messages);
    }

    /// Air too dry to condense: EVAP's overall balance still finds a latent
    /// heat, negative, where the rows have none.
    #[test]
    fn senseless_latent_heat_is_reported() {
        let r = simulate_req(&sample_req("Coil1.DAT", "R152a", serde_json::json!({
            "mode": 5, "air_flow_m3h": 8124.9, "air_t_c": 6.56, "air_rh_pct": 10.0, "p_in_kpa": 297.07, "x_in": 0.327,
            "mref_kgh": 235.0}))).unwrap();
        assert!(r.q_lat_w < -0.05 * r.q_total_w, "{} {}", r.q_lat_w, r.q_total_w);
        assert!(r.rows.iter().all(|w| w.ql_w == 0.0));
        assert_eq!(r.status, "warning");
        assert!(r.messages.iter().any(|m| m.contains("latent heat")), "{:?}", r.messages);
    }

    #[test]
    fn outlet_above_the_air_is_refused() {
        let e = simulate_req(&req(serde_json::json!({"mode": 3, "air_t_c": 10.0, "tsat_out_c": 5.0, "sh_k": 8.0}))).err().unwrap();
        assert!(e.contains("above the air temperature"), "{e}");
    }

    /// A superheat target below 1 K no longer fails in the table flash.
    #[test]
    fn small_superheat_target() {
        for (mode, sh) in [(3, 0.0), (3, 0.3), (8, 0.0)] {
            let r = simulate_req(&req(serde_json::json!({"mode": mode, "sh_k": sh})));
            assert!(r.is_ok(), "mode {mode} sh {sh}: {:?}", r.err());
        }
    }
}
