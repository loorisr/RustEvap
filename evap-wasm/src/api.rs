//! JSON API of the simulator, independent of wasm-bindgen.

use rustevap::evap::air::rh_from_w;
use rustevap::evap::coil::{evaluate_x, AirInlet};
use rustevap::evap::core::{FastBalanceGuard, GroupModeGuard};
use rustevap::evap::driver::{
    run_from_coil, solve_mode2_pressures, solve_mode8, solve_mode_quality, OutTarget,
};
use rustevap::evap::geom::{circuits_from_next, CoilGeometry};
use rustevap::evap::run::{solve_mode3, solve_mode3_robust, solve_mode6_with_coil, RunResult};
use rustevap::evap::table::Table;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

/// Embedded R32 table (same file as the engine tests).
const TABLE_EVP: &str = include_str!("../../data/fluids/R32.evp");
/// Embedded R32 low-pressure extension (below the main table's pmin).
const TABLE_LOW_EVP: &str = include_str!("../../data/fluids/R32.low.evp");
/// Default coil.
pub const DEFAULT_DAT: &str = include_str!("../../Coil1.DAT");

/// Default air pressure (hPa), the one from the reference `.opc`.
const P_AIR_HPA_DEFAULT: f64 = 985.0;
const T0: f64 = 273.15;

static TABLE: OnceLock<Table> = OnceLock::new();
/// Tables for the other fluids, loaded on demand by the interface.
static FLUIDS: std::sync::Mutex<Vec<(String, &'static Table)>> = std::sync::Mutex::new(Vec::new());

/// Registers a fluid's `.evp` table (file text).
pub fn load_fluid(name: &str, text: &str) -> Result<(), String> {
    let t = Table::parse(text)?;
    let leaked: &'static Table = Box::leak(Box::new(t));
    let mut g = FLUIDS.lock().map_err(|e| e.to_string())?;
    g.retain(|(n, _)| n != name);
    g.push((name.to_string(), leaked));
    Ok(())
}

pub fn has_fluid(name: &str) -> bool {
    name.eq_ignore_ascii_case("R32")
        || FLUIDS.lock().map(|g| g.iter().any(|(n, _)| n == name)).unwrap_or(false)
}

fn table_for(name: &str) -> Result<&'static Table, String> {
    if name.is_empty() || name.eq_ignore_ascii_case("R32") {
        return table();
    }
    let g = FLUIDS.lock().map_err(|e| e.to_string())?;
    g.iter()
        .find(|(n, _)| n == name)
        .map(|(_, t)| *t)
        .ok_or_else(|| format!("fluid {name} not loaded"))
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
    fn to_geo(&self) -> Result<CoilGeometry, String> {
        let errs = self.check_values();
        if !errs.is_empty() {
            return Err(errs.join(" ; "));
        }
        let circuits = circuits_from_next(&self.next)?;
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
            n_slabs: 1,
            slab_rows: vec![self.rows()],
            slab_row_start: vec![0],
            n_rows: self.rows().len(),
            row_tubes: self.rows(),
            slab_of_row: vec![0; self.rows().len()],
            n_tubes_row: self.rows().first().copied().unwrap_or(self.n_tubes_row),
            circuits,
            tree_segments: None,
            next: self.next.clone(),
            airflow_m3min: self.airflow_m3min,
            fan_power_w: self.fan_power_w,
            line1_extra: self.line1_extra.clone(),
            tail: self.tail.clone(),
            profile_pos: Vec::new(),
            profile_vel: Vec::new(),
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
                match circuits_from_next(&dto.next) {
                    Ok(c) => c,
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
    "runev3".into()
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
    /// "runev3" (EVAP iteration) or "robust" (bisection).
    #[serde(default = "d_solver")]
    pub solver: String,
    /// Include per-tube detail.
    #[serde(default = "d_true")]
    pub detail: bool,
    /// Fast mode: one coil evaluation per call, without the outer FRACT2
    /// loop (`BAL_FAST=1`). About 6× faster; DOE: same Q with imposed
    /// pressure and flow, MAPE to EVAP 0,550 → 0,567 % in full solves.
    #[serde(default)]
    pub fast: bool,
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
    pub t_sat_in_c: f64,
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
    pub n_runs: usize,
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
    let mut geo = req.coil.to_geo()?;
    if !(1..=2).contains(&req.htc) {
        return Err("two-phase correlation: 1 (Jung) or 2 (Thome)".into());
    }
    geo.htc = req.htc;
    if !(req.air_flow_m3h > 0.0) {
        return Err("air flow must be > 0".into());
    }
    if !(0.0..=100.0).contains(&req.air_rh_pct) {
        return Err("relative humidity between 0 and 100 %".into());
    }
    if !(0.0..1.0).contains(&req.x_in) {
        return Err("inlet quality between 0 and 1".into());
    }
    if !(req.mref_kgh > 0.0) {
        return Err("refrigerant flow must be > 0".into());
    }
    if !(500.0..=1200.0).contains(&req.air_p_hpa) {
        return Err("air pressure between 500 and 1200 hPa".into());
    }
    if req.n_sections == 0 || req.n_sections > 20 {
        return Err("1 to 20 sections per tube".into());
    }
    let p_air_kpa = req.air_p_hpa / 10.0;
    let air = AirInlet {
        t: req.air_t_c + T0,
        rh: req.air_rh_pct / 100.0,
        p_kpa: p_air_kpa,
    };
    let mut messages = Vec::new();
    let mut warn = false;

    // `coil`: detail already computed by the solve, when it is identical to
    // a fresh evaluation at the converged point (mode 6).
    let mut coil = None;
    let _fast = FastBalanceGuard::begin(req.fast);
    // Options 1, 3 and 8 use the group states (row wet fraction), as in the
    // EVAP driver; the guard also covers the final evaluation below.
    let _group = matches!(req.mode, 1 | 3 | 8).then(GroupModeGuard::begin);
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
            .bblpth(req.p_out_kpa, false)
            .map_err(|e| format!("outlet pressure out of table: {}", e.0))?
            .t)
    } else {
        req.tsat_out_c
    };
    let run: RunResult = match req.mode {
        2 => {
            if !(req.p_out_kpa > 0.0) {
                return Err("outlet pressure must be > 0".into());
            }
            check_x_out()?;
            let (run, c) = solve_mode_quality(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                OutTarget::POut(req.p_out_kpa),
                req.x_out_target,
                req.x_in,
                req.mref_kgh,
                req.n_sections,
            )?;
            coil = Some(c);
            run
        }
        4 => {
            below_air(req.tsat_out_c, "outlet Tsat")?;
            check_x_out()?;
            let (run, c) = solve_mode_quality(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                OutTarget::TsatOut(req.tsat_out_c),
                req.x_out_target,
                req.x_in,
                req.mref_kgh,
                req.n_sections,
            )?;
            coil = Some(c);
            run
        }
        5 => {
            if !(req.p_in_kpa > 0.0) {
                return Err("inlet pressure must be > 0".into());
            }
            let m = req.mref_kgh / 3600.0;
            let c = evaluate_x(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                req.p_in_kpa,
                m,
                req.n_sections,
                req.x_in,
            )?;
            let run = run_from_coil(tb, &c, req.p_in_kpa, m, 1);
            coil = Some(c);
            run
        }
        8 => {
            below_air(req.tsat_out_c, "outlet Tsat")?;
            let (run, c) = solve_mode8(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                req.tsat_out_c,
                req.sh_k,
                req.x_in,
                req.mref_kgh,
                req.n_sections,
            )?;
            coil = Some(c);
            run
        }
        1 | 3 => {
            below_air(tsat_out_c, "outlet Tsat")?;
            if req.solver == "robust" {
                solve_mode3_robust(
                    tb,
                    &geo,
                    air,
                    req.air_flow_m3h,
                    tsat_out_c,
                    req.sh_k,
                    req.x_in,
                    req.mref_kgh,
                    req.n_sections,
                )?
            } else {
                solve_mode3(
                    tb,
                    &geo,
                    air,
                    req.air_flow_m3h,
                    tsat_out_c,
                    req.sh_k,
                    req.x_in,
                    req.mref_kgh,
                    req.n_sections,
                )?
            }
        }
        6 => {
            let (run, c) = solve_mode6_with_coil(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                req.tsat_in_c,
                req.x_in,
                req.mref_kgh,
                req.n_sections,
            )?;
            coil = Some(c);
            run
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
            let (run, _) = solve_mode2_pressures(
                tb,
                &geo,
                air,
                req.air_flow_m3h,
                p_in,
                p_out,
                req.x_in,
                req.mref_kgh / 3600.0,
                req.n_sections,
            )?;
            run
        }
        m => return Err(format!("option {m} not supported (1 to 8)")),
    };

    // Final evaluation at the converged point, for the complete detail.
    let cr = match coil {
        Some(c) => c,
        None => evaluate_x(
            tb,
            &geo,
            air,
            req.air_flow_m3h,
            run.p_in,
            run.m_ref,
            req.n_sections,
            req.x_in,
        )?,
    };

    let t_sat_out = tb
        .bblpth(cr.p_out, false)
        .map(|s| s.t)
        .map_err(|e| format!("BBLPTH outlet: {}", e.0))?;
    let sh = if cr.x_out >= 1.0 {
        (cr.t_ref_out - t_sat_out).max(0.0)
    } else {
        0.0
    };

    if matches!(req.mode, 1 | 3) {
        if (sh - req.sh_k).abs() > 0.5 {
            warn = true;
            messages.push(format!(
                "superheat {:.2} K instead of {:.2} K (not converged)",
                sh, req.sh_k
            ));
        }
        let dt = c(t_sat_out) - tsat_out_c;
        if dt.abs() > 0.1 {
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
    if matches!(req.mode, 2 | 4) {
        if (cr.x_out - req.x_out_target).abs() > 0.01 {
            warn = true;
            messages.push(format!(
                "outlet quality {:.3} instead of {:.3} (not converged)",
                cr.x_out, req.x_out_target
            ));
        }
        if req.mode == 4 {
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
    } else if cr.x_out < 1.0 {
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
    if c(cr.t_ref_out) > req.air_t_c - 0.3 {
        warn = true;
        messages.push("very small refrigerant / air approach".into());
    }

    let m_air = req.air_flow_m3h / 3600.0 * 1.204;
    let w_in = rustevap::evap::air::w_from_rh(air.t, air.rh, p_air_kpa);
    let face = req.air_flow_m3h / 3600.0 / (geo.length * geo.height);
    let h_in = tb
        .pq_flash(run.p_in, req.x_in, tb.pc)
        .map(|f| f.h / tb.mm)
        .unwrap_or(f64::NAN);
    let h_out = h_in + cr.q_total / run.m_ref;

    let rows: Vec<RowOut> = cr
        .air_rows
        .iter()
        .enumerate()
        .map(|(i, a)| RowOut {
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
    let row0 = cr.air_rows.first().copied().unwrap_or_default();

    let mut tubes = Vec::new();
    if req.detail {
        for (ci, circ) in geo.circuits.iter().enumerate() {
            for (pos, &t) in circ.iter().enumerate() {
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

    let m_mean = run.m_ref / geo.circuits.len().max(1) as f64;
    let circuit_out: Vec<CircuitOut> = geo
        .circuits
        .iter()
        .enumerate()
        .map(|(ci, circ)| {
            let last = *circ.last().unwrap_or(&1);
            let (_, t_out, _, x_out, _, _) = cr.tubes[last - 1];
            let p_out = cr.p_out_circuits.get(ci).copied().unwrap_or(cr.p_out);
            let m = cr.m_circuits.get(ci).copied().unwrap_or(m_mean);
            let sh = match tb.bblpth(p_out, false) {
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
                q_w: circ.iter().map(|&t| cr.tubes[t - 1].5).sum::<f64>() * 1e3,
                p_out_kpa: p_out,
                dp_kpa: run.p_in - p_out,
                t_out_c: c(t_out),
                x_out,
                sh_k: sh,
            }
        })
        .collect();

    let q_w = cr.q_total * 1e3;
    Ok(SimResult {
        status: if warn { "warning" } else { "ok" }.into(),
        messages,
        mode: req.mode,
        q_total_w: q_w,
        q_sens_w: cr.q_sensible * 1e3,
        q_lat_w: cr.q_latent * 1e3,
        shr: if q_w > 0.0 {
            cr.q_sensible * 1e3 / q_w
        } else {
            0.0
        },
        fan_w: geo.fan_power_w,
        q_net_w: q_w - geo.fan_power_w,
        m_ref_kgs: run.m_ref,
        m_ref_kgh: run.m_ref * 3600.0,
        p_in_kpa: run.p_in,
        p_out_kpa: cr.p_out,
        dp_kpa: run.p_in - cr.p_out,
        dp_report_kpa: cr.dp_report,
        dp_fric_kpa: cr.dp_fric,
        dp_acc_kpa: cr.dp_acc,
        dp_bend_kpa: cr.dp_bend,
        t_sat_in_c: tb
            .bblpth(run.p_in, true)
            .map(|s| c(s.t))
            .unwrap_or(f64::NAN),
        t_sat_out_c: c(t_sat_out),
        t_ref_out_c: c(cr.t_ref_out),
        sh_k: sh,
        x_in: req.x_in,
        x_out: cr.x_out,
        h_in_kjkg: h_in,
        h_out_kjkg: h_out,
        air_t_out_c: c(row0.t_out),
        air_rh_out_pct: 100.0 * rh_from_w(row0.t_out, row0.w_out, p_air_kpa),
        condensate_kgh: (m_air * (w_in - row0.w_out) * 3600.0).max(0.0),
        face_velocity_ms: face,
        n_runs: run.n_runs,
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
        assert!(tb.bblpth(0.8 * tb.pmin, false).is_ok());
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
            solver: "runev3".into(),
            detail: true,
            fast: false,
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
            assert!((w.q_w - qt).abs() < 1.0, "rang {} : air {} W, tubes {} W", w.row, w.q_w, qt);
        }
        assert_eq!(r.tubes.len(), 90);
        assert!((r.q_total_w - (r.q_sens_w + r.q_lat_w)).abs() < 1.0);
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
            solver: "runev3".into(),
            detail: false,
            fast: false,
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
            solver: "runev3".into(),
            detail: false,
            fast: false,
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
            solver: "runev3".into(),
            detail: false,
            fast: false,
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

    /// Same point as the `run_evap` CLI on `Coil1.DAT` (EVAP.opc with air
    /// 5 °C / 98,5 kPa / 90 %, x_in 0,2, 150 kg/h): the web API must give the
    /// driver's results for every EVAP option.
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
            solver: "runev3".into(),
            detail: true,
            fast: false,
        };
        // (mode, Q kW, m kg/h, P_in kPa) printed by `run_evap`.
        for (mode, q, m, p_in) in [
            (1, 11.829, 161.93, 717.5),
            (2, 12.317, 184.55, 722.3),
            (3, 11.851, 162.69, 718.3),
            (4, 12.276, 183.89, 722.8),
            (5, 11.104, 150.00, 718.6),
            (8, 11.609, 157.82, 717.2),
        ] {
            let r = simulate_req(&mk(mode)).unwrap();
            eprintln!("mode {mode}: Q={:.3} m={:.2} Pin={:.1} {:?}", r.q_total_w / 1e3, r.m_ref_kgh, r.p_in_kpa, r.messages);
            assert!((r.q_total_w / 1e3 - q).abs() < 0.0015, "mode {mode} Q");
            assert!((r.m_ref_kgh - m).abs() < 0.015, "mode {mode} m");
            assert!((r.p_in_kpa - p_in).abs() < 0.15, "mode {mode} P_in");
            // Circuit split: flows add up to the total, Q to the coil Q.
            let sm: f64 = r.circuit_out.iter().map(|c| c.m_kgh).sum();
            let sq: f64 = r.circuit_out.iter().map(|c| c.q_w).sum();
            assert_eq!(r.circuit_out.len(), r.n_circuits);
            assert!((sm - r.m_ref_kgh).abs() < 1e-6 * r.m_ref_kgh, "mode {mode} sum m");
            assert!((sq - r.q_total_w).abs() < 2.0, "mode {mode} sum Q {sq} {}", r.q_total_w);
        }
        // Fast mode = `BAL_FAST=1 run_evap`.
        let r = simulate_req(&SimRequest { fast: true, ..mk(3) }).unwrap();
        assert!((r.q_total_w / 1e3 - 11.851).abs() < 0.0015, "fast Q {}", r.q_total_w);
        assert!((r.m_ref_kgh - 162.69).abs() < 0.015, "fast m {}", r.m_ref_kgh);
        assert!((r.p_in_kpa - 718.3).abs() < 0.15, "fast P_in {}", r.p_in_kpa);
    }

    /// Fast mode = `BAL_FAST=1`: single evaluation, Coil1 within 0,1 % of
    /// the converged FRACT2 coupling.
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
            solver: "runev3".into(),
            detail: false,
            fast,
        };
        let a = simulate_req(&mk(false)).unwrap();
        let b = simulate_req(&mk(true)).unwrap();
        eprintln!("fast: Q {:.1} -> {:.1} W, SH {:.2} -> {:.2}", a.q_total_w, b.q_total_w, a.sh_k, b.sh_k);
        assert!((a.q_total_w - b.q_total_w).abs() < 1e-3 * a.q_total_w);
        // The guard does not leak into the next call.
        let c = simulate_req(&mk(false)).unwrap();
        assert_eq!(a.q_total_w.to_bits(), c.q_total_w.to_bits());
    }
}
