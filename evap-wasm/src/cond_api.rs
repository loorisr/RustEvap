//! JSON API of the condenser, independent of wasm-bindgen.
//!
//! The coil is the one edited for the evaporator (same `.DAT`). As in
//! EVAP-COND, the condenser reads the "next tube" table in the other
//! direction: its refrigerant inlets are the tubes no other tube points
//! to (the evaporator outlets), and merging circuits are allowed.

use crate::api::CoilDto;
use crate::common::{check_air, check_flow_sections, explain, table_range, Registry};
use rustevap::cond::driver::{run_target, CdSet, CondOpc, FlowTarget};
use rustevap::evap::table::Table;
use serde::{Deserialize, Serialize};

const T0: f64 = 273.15;

/// Condensing tables (`.cnd`), loaded on demand by the interface.
static FLUIDS: Registry = Registry::new();

/// Registers a fluid's condensing table (`.cnd` file text); a fluid
/// already loaded is kept.
pub fn load_fluid_cond(name: &str, text: &str) -> Result<(), String> {
    FLUIDS.load(name, text, None)
}

fn table_for(name: &str) -> Result<&'static Table, String> {
    let name = if name.is_empty() { "R32" } else { name };
    FLUIDS.get(name).ok_or_else(|| format!("condensing table of {name} not loaded"))
}

fn d_mode() -> u8 {
    12
}
fn d_sh() -> f64 {
    20.0
}
fn d_sc() -> f64 {
    5.0
}
fn d_true() -> bool {
    true
}
fn d_p_air() -> f64 {
    1013.25
}
fn d_false() -> bool {
    false
}
fn d_corr() -> i32 {
    2
}
fn d_sections() -> usize {
    1
}

#[derive(Deserialize, Debug, Clone)]
pub struct CondRequest {
    pub coil: CoilDto,
    /// EVAP-COND condenser options: 12 = inlet saturation temperature +
    /// superheat; 11 = inlet pressure + inlet temperature. Interface
    /// options (no EVAP-COND equivalent), inlet as option 12 and the flow
    /// solved: 13 = heat rejected imposed (`q_target_kw`); 14 = outlet
    /// saturation (dew) temperature imposed (`tsat_out_c`), i.e. the
    /// refrigerant pressure drop.
    #[serde(default = "d_mode")]
    pub mode: u8,
    pub air_flow_m3h: f64,
    pub air_t_c: f64,
    pub air_rh_pct: f64,
    /// Atmospheric pressure at the air inlet (hPa).
    #[serde(default = "d_p_air")]
    pub air_p_hpa: f64,
    /// Refrigerant (R32 by default; tables loaded by `load_fluid_cond`).
    #[serde(default)]
    pub fluid: String,
    /// Mode 12: inlet saturation (dew) temperature (°C) and superheat (K).
    #[serde(default)]
    pub tsat_in_c: f64,
    #[serde(default = "d_sh")]
    pub sh_k: f64,
    /// Mode 11: inlet pressure (kPa) and temperature (°C).
    #[serde(default)]
    pub p_in_kpa: f64,
    #[serde(default)]
    pub t_in_c: f64,
    /// Option 13: heat rejected (kW).
    #[serde(default)]
    pub q_target_kw: f64,
    /// Option 14: outlet saturation temperature (°C), dew point at the
    /// outlet pressure (same convention as the inlet Tsat).
    #[serde(default)]
    pub tsat_out_c: f64,
    /// Refrigerant flow (kg/h): imposed, or initial value when the flow is
    /// solved (subcooling iteration, options 13 and 14).
    pub mref_kgh: f64,
    /// Iterate the flow to reach `subcooling_k` at the outlet.
    #[serde(default = "d_true")]
    pub iterate_subcooling: bool,
    #[serde(default = "d_sc")]
    pub subcooling_k: f64,
    /// Condensation correlation: 1 Traviss, 2 Shah, 3 Thome - El Hajal -
    /// Cavallini (`cdset.txt`).
    #[serde(default = "d_corr")]
    pub corr: i32,
    /// Air flow corrected for the inlet temperature and pressure
    /// (`cdset.txt` option); off: the flow is used as given (same default
    /// as the evaporator).
    #[serde(default = "d_false")]
    pub airflow_adjust: bool,
    /// Subcooling iteration: exact root search instead of EVAP-COND's
    /// iteration (which stops within about a quarter of a kelvin).
    #[serde(default)]
    pub exact_subcooling: bool,
    #[serde(default = "d_sections")]
    pub n_sections: usize,
    /// Include per-tube detail.
    #[serde(default = "d_true")]
    pub detail: bool,
    /// Overall fan efficiency for the fan power estimate from the air
    /// pressure drop (0 or less: no estimate).
    #[serde(default = "d_fan_eff")]
    pub fan_eff: f64,
}

fn d_fan_eff() -> f64 {
    0.5
}

#[derive(Serialize, Default, Debug)]
pub struct CondRowOut {
    pub row: usize,
    pub t_in_c: f64,
    pub t_out_c: f64,
    pub q_w: f64,
    /// Air pressure drop of the row (Pa), when available.
    pub air_dp_pa: Option<f64>,
}

#[derive(Serialize, Default, Debug)]
pub struct CondTubeOut {
    pub tube: usize,
    pub row: usize,
    /// Circuit (inlet branch) the tube belongs to; tubes after a merge
    /// belong to the first branch that reaches them.
    pub circuit: usize,
    /// Position along the refrigerant path from the circuit inlet (0 = inlet).
    pub pos: usize,
    pub m_kgh: f64,
    pub p_in_kpa: f64,
    pub p_out_kpa: f64,
    pub t_in_c: f64,
    pub t_out_c: f64,
    pub x_in: f64,
    pub x_out: f64,
    pub h_in_kjkg: f64,
    pub h_out_kjkg: f64,
    pub q_w: f64,
    pub t_air_in_c: f64,
    pub t_air_out_c: f64,
    /// Air-side coefficient (kW/m² K).
    pub h_air: f64,
}

#[derive(Serialize, Default, Debug)]
pub struct CondCircuitOut {
    pub circuit: usize,
    pub n_tubes: usize,
    pub inlet_tube: usize,
    pub outlet_tube: usize,
    /// Inlet flow of the circuit (kg/h).
    pub m_kgh: f64,
    /// Flow over the mean flow per inlet (1 = equal split).
    pub flow_ratio: f64,
    pub q_w: f64,
    pub p_out_kpa: f64,
    pub t_out_c: f64,
    pub x_out: f64,
}

#[derive(Serialize, Default, Debug)]
pub struct CondResult {
    /// "ok" or "warning".
    pub status: String,
    pub messages: Vec<String>,
    pub mode: u8,
    /// Heat rejected to the air (W).
    pub q_w: f64,
    pub fan_w: f64,
    pub m_ref_kgh: f64,
    pub p_in_kpa: f64,
    pub p_out_kpa: f64,
    pub dp_kpa: f64,
    pub t_in_c: f64,
    pub t_sat_in_c: f64,
    pub sh_in_k: f64,
    pub t_sat_out_c: f64,
    pub t_out_c: f64,
    /// Outlet state: "subcooled", "two-phase" or "superheated".
    pub outlet_state: String,
    /// Subcooling below the outlet bubble point (0 unless subcooled).
    pub subcooling_k: f64,
    /// Superheat above the outlet dew point (0 unless superheated).
    pub sh_out_k: f64,
    pub x_out: f64,
    pub h_in_kjkg: f64,
    pub h_out_kjkg: f64,
    pub air_t_out_c: f64,
    pub face_velocity_ms: f64,
    /// Air-side pressure drop (Pa, dry coil); `None` when no friction
    /// correlation is available for the fin type (see `air_dp_note`).
    pub air_dp_pa: Option<f64>,
    pub air_dp_fric_pa: Option<f64>,
    pub air_dp_acc_pa: Option<f64>,
    /// Correlation used, or why the pressure drop is missing.
    pub air_dp_note: String,
    /// Extrapolation and model warnings of the air pressure drop.
    pub air_dp_warnings: Vec<String>,
    /// Fan power estimated from the air pressure drop (W), V̇·ΔP/η.
    pub fan_est_w: Option<f64>,
    pub passes: usize,
    /// Slabs in parallel: the totals are those of the whole coil, the
    /// rows, tubes and circuits below those of one slab.
    pub n_slabs: usize,
    pub n_circuits: usize,
    pub rows: Vec<CondRowOut>,
    pub tubes: Vec<CondTubeOut>,
    /// Circuits in the condenser's refrigerant flow direction.
    pub circuits: Vec<Vec<usize>>,
    pub circuit_out: Vec<CondCircuitOut>,
}

fn c(t_k: f64) -> f64 {
    t_k - T0
}

pub fn simulate_cond(request_json: &str) -> Result<String, String> {
    let req: CondRequest = serde_json::from_str(request_json).map_err(|e| e.to_string())?;
    let r = simulate_cond_req(&req)?;
    serde_json::to_string(&r).map_err(|e| e.to_string())
}

/// Refrigerant paths in condenser flow order: one per inlet, each running
/// until the outlet or until a tube already reached by an earlier branch.
fn cond_paths(next: &[usize]) -> Vec<Vec<usize>> {
    let n = next.len();
    let mut pointed = vec![false; n + 1];
    for &t in next {
        if t > 0 && t <= n {
            pointed[t] = true;
        }
    }
    let mut seen = vec![false; n + 1];
    let mut paths = Vec::new();
    for start in (1..=n).filter(|&t| !pointed[t]) {
        let mut path = Vec::new();
        let mut t = start;
        while t != 0 && t <= n && !seen[t] {
            seen[t] = true;
            path.push(t);
            t = next[t - 1];
        }
        paths.push(path);
    }
    paths
}

pub fn simulate_cond_req(req: &CondRequest) -> Result<CondResult, String> {
    let tb = table_for(&req.fluid)?;
    let fluid = if req.fluid.is_empty() { "R32" } else { req.fluid.as_str() };
    // The liquid can cool towards the air temperature: below the table's
    // lowest saturation temperature it leaves the table.
    let hint = table_range(tb).t_min_c.filter(|&t| req.air_t_c < t + 2.0).map(|t| {
        format!(
            "The air ({:.1} °C) is close to or below the table's lowest saturation temperature ({t:.1} °C): the subcooled liquid can leave the table; raise the air temperature or the condensing temperature.",
            req.air_t_c
        )
    });
    simulate_cond_inner(req, tb, fluid).map_err(|e| explain(e, tb, fluid, "condensing", hint))
}

fn simulate_cond_inner(req: &CondRequest, tb: &'static Table, fluid: &str) -> Result<CondResult, String> {
    let mut geo = req.coil.to_geo()?;
    if !matches!(req.mode, 11..=14) {
        return Err("condenser option: 11 (inlet P and T), 12 (inlet Tsat and superheat), 13 (heat rejected) or 14 (outlet Tsat)".into());
    }
    // Options 13 and 14 take the inlet as option 12.
    let inlet_mode: u8 = if req.mode == 11 { 11 } else { 12 };
    let iterate_sc = req.iterate_subcooling && inlet_mode == req.mode;
    if !(1..=3).contains(&req.corr) {
        return Err("condensation correlation: 1 (Traviss), 2 (Shah) or 3 (Thome)".into());
    }
    check_air(req.air_flow_m3h, req.air_rh_pct, req.air_p_hpa)?;
    check_flow_sections(req.mref_kgh, req.n_sections)?;
    if iterate_sc && !(req.subcooling_k > 0.0) {
        return Err("target subcooling must be > 0".into());
    }
    let range = table_range(tb);
    let in_range = |what: &str, p: f64| {
        if p < range.p_min || p > range.p_max {
            Err(format!("{what} outside the property table ({})", range.describe(fluid, "condensing")))
        } else {
            Ok(())
        }
    };
    match inlet_mode {
        12 => {
            let p = tb
                .sat_t(req.tsat_in_c + T0, false)
                .map_err(|_| format!("inlet Tsat outside the property table ({})", range.describe(fluid, "condensing")))?
                .p;
            in_range("inlet Tsat", p)?;
            if !(req.sh_k > 0.0) {
                return Err("inlet superheat must be > 0".into());
            }
            if req.tsat_in_c <= req.air_t_c {
                return Err("inlet Tsat must be above the air temperature".into());
            }
            if req.mode == 13 && !(req.q_target_kw > 0.0) {
                return Err("heat rejected must be > 0".into());
            }
            if req.mode == 14 && !(req.tsat_out_c < req.tsat_in_c) {
                return Err("outlet Tsat must be below the inlet Tsat (it sets the pressure drop)".into());
            }
            if req.mode == 14 && req.tsat_out_c <= req.air_t_c {
                return Err("outlet Tsat must be above the air temperature".into());
            }
        }
        _ => {
            if !(req.p_in_kpa > 0.0) {
                return Err("inlet pressure must be > 0".into());
            }
            in_range("inlet pressure", req.p_in_kpa)?;
            if req.t_in_c <= req.air_t_c {
                return Err("inlet temperature must be above the air temperature".into());
            }
        }
    }
    geo.airflow_m3min = req.air_flow_m3h / 60.0;
    let opc = CondOpc {
        mode: i32::from(inlet_mode),
        t_air_c: req.air_t_c,
        p_air: req.air_p_hpa / 10.0,
        rh: req.air_rh_pct / 100.0,
        ref_a: if inlet_mode == 12 { req.tsat_in_c } else { req.p_in_kpa },
        ref_b: if inlet_mode == 12 { req.sh_k } else { req.t_in_c },
        m_kgh: req.mref_kgh,
        iterate_subcooling: iterate_sc,
        subcooling: req.subcooling_k,
    };
    if req.mode == 11 {
        let dew = tb
            .sat_at_p(req.p_in_kpa, false)
            .map_err(|e| format!("inlet pressure out of table: {}", e.0))?;
        if req.t_in_c + T0 <= dew.t + 0.05 {
            return Err(format!(
                "inlet temperature must be above the dew point ({:.2} °C at {:.1} kPa)",
                c(dew.t),
                req.p_in_kpa
            ));
        }
    }
    let set = CdSet { corr: req.corr, airflow_adjust: req.airflow_adjust, n_sections: req.n_sections };
    let target = match req.mode {
        13 => FlowTarget::Heat(req.q_target_kw),
        14 => {
            let p = tb
                .sat_t(req.tsat_out_c + T0, false)
                .map_err(|_| format!("outlet Tsat outside the property table ({})", range.describe(fluid, "condensing")))?
                .p;
            in_range("outlet Tsat", p)?;
            FlowTarget::OutletPressure(p)
        }
        _ if !iterate_sc => FlowTarget::Imposed,
        _ if req.exact_subcooling => FlowTarget::Subcooling(req.subcooling_k),
        _ => FlowTarget::SubcoolingEvapCond(req.subcooling_k),
    };
    let r = run_target(tb, &geo, &set, &opc, target)?;
    let cl = &r.coil;
    let n_slabs = geo.n_slabs as f64;

    // Outlet state: the outlet flash quality is 0 for a subcooled liquid
    // and 1 for a vapor that did not reach the dew point.
    let t_dew_out = tb.sat_at_p(cl.p_out, false).map(|s| s.t).unwrap_or(f64::NAN);
    let (outlet_state, subcooling, sh_out) = if cl.x_out <= 0.0 {
        ("subcooled", r.subcooling.max(0.0), 0.0)
    } else if cl.x_out >= 1.0 {
        ("superheated", 0.0, (cl.t_out - t_dew_out).max(0.0))
    } else {
        ("two-phase", 0.0, 0.0)
    };
    let mut messages = Vec::new();
    let mut warn = false;
    if r.searched {
        messages.push("EVAP-COND's iteration left the property table from this start flow: exact flow search used instead".into());
    }
    match outlet_state {
        "superheated" => {
            warn = true;
            messages.push(format!(
                "superheated vapor at the outlet ({sh_out:.2} K above the dew point): the refrigerant does not condense completely; lower the flow or raise the air flow"
            ));
        }
        "two-phase" => {
            warn = true;
            messages.push(format!("two-phase outlet (x = {:.3}): no subcooling", cl.x_out));
        }
        _ => {}
    }
    match target {
        FlowTarget::Heat(q) if (cl.q - q).abs() > 1e-3 * q => {
            warn = true;
            messages.push(format!(
                "heat rejected {:.3} kW instead of {q:.3} kW: no flow reaches the target (the air cannot take more heat, or the pressure drop leaves the table)",
                cl.q
            ));
        }
        FlowTarget::OutletPressure(p) if (cl.p_out - p).abs() > 0.05 => {
            warn = true;
            messages.push(format!(
                "outlet pressure {:.1} kPa instead of {p:.1} kPa: no flow gives this pressure drop",
                cl.p_out
            ));
        }
        _ => {}
    }
    if iterate_sc && outlet_state == "subcooled" && (subcooling - req.subcooling_k).abs() > 0.3 {
        warn = true;
        messages.push(format!(
            "outlet subcooling {:.2} K instead of {:.2} K: {}",
            subcooling,
            req.subcooling_k,
            if req.exact_subcooling || r.searched {
                "no flow reaches the target"
            } else {
                "EVAP-COND's iteration stopped early; the exact subcooling option searches the flow precisely"
            }
        ));
    }
    if c(cl.t_out) < req.air_t_c + 0.3 {
        warn = true;
        messages.push("very small refrigerant / air approach at the outlet".into());
    }

    let nt = geo.n_tubes();
    let paths = cond_paths(&geo.next);
    let mut circ_of = vec![(0usize, 0usize); nt + 1];
    for (ci, p) in paths.iter().enumerate() {
        // Position counted from the branch inlet; a branch that joins
        // another one continues the numbering of the tube it joins.
        for (pos, &t) in p.iter().enumerate() {
            circ_of[t] = (ci + 1, pos);
        }
    }
    let tubes: Vec<CondTubeOut> = if req.detail {
        (1..=nt)
            .map(|t| {
                let s = &cl.tubes[t];
                CondTubeOut {
                    tube: t,
                    row: geo.row_of(t) + 1,
                    circuit: circ_of[t].0,
                    pos: circ_of[t].1,
                    m_kgh: s.mdot * 3600.0,
                    p_in_kpa: s.p_in,
                    p_out_kpa: s.p_out,
                    t_in_c: c(s.t_in),
                    t_out_c: c(s.t_out),
                    x_in: s.x_in,
                    x_out: s.x_out,
                    h_in_kjkg: s.h_in,
                    h_out_kjkg: s.h_out,
                    q_w: s.q * 1e3,
                    t_air_in_c: c(s.t_air_in),
                    t_air_out_c: c(s.t_air_out),
                    h_air: s.h_air,
                }
            })
            .collect()
    } else {
        Vec::new()
    };
    let r_dp = &r.air_dp;
    let rows: Vec<CondRowOut> = (0..geo.n_rows)
        .map(|r| CondRowOut {
            row: r + 1,
            t_in_c: c(cl.t_air_rows.get(r).copied().unwrap_or(f64::NAN)),
            t_out_c: c(cl.t_air_rows.get(r + 1).copied().unwrap_or(f64::NAN)),
            q_w: (1..=nt).filter(|&t| geo.row_of(t) == r).map(|t| cl.tubes[t].q).sum::<f64>() * 1e3,
            air_dp_pa: r_dp.as_ref().ok().and_then(|d| d.rows.get(r)).map(|w| w.total()),
        })
        .collect();
    let m_mean = r.mdot / n_slabs / paths.len().max(1) as f64;
    let circuit_out: Vec<CondCircuitOut> = paths
        .iter()
        .enumerate()
        .map(|(ci, p)| {
            let first = p.first().copied().unwrap_or(1);
            // Follow the path to the coil outlet (through merged tubes).
            let mut last = first;
            let mut guard = 0;
            while geo.next[last - 1] != 0 && guard <= nt {
                last = geo.next[last - 1];
                guard += 1;
            }
            let s_out = &cl.tubes[last];
            CondCircuitOut {
                circuit: ci + 1,
                n_tubes: p.len(),
                inlet_tube: first,
                outlet_tube: last,
                m_kgh: cl.tubes[first].mdot * 3600.0,
                flow_ratio: if m_mean > 0.0 { cl.tubes[first].mdot / m_mean } else { 0.0 },
                q_w: p.iter().map(|&t| cl.tubes[t].q).sum::<f64>() * 1e3,
                p_out_kpa: s_out.p_out,
                t_out_c: c(s_out.t_out),
                x_out: s_out.x_out,
            }
        })
        .collect();
    let h_in = tb
        .tp_flash(r.t_in, r.p_in, tb.pc)
        .map(|f| f.h / tb.mm)
        .unwrap_or(f64::NAN);
    Ok(CondResult {
        status: if warn { "warning" } else { "ok" }.into(),
        messages,
        mode: req.mode,
        q_w: cl.q * 1e3,
        fan_w: geo.fan_power_w,
        m_ref_kgh: r.mdot * 3600.0,
        p_in_kpa: r.p_in,
        p_out_kpa: cl.p_out,
        dp_kpa: r.p_in - cl.p_out,
        t_in_c: c(r.t_in),
        t_sat_in_c: c(r.t_sat_in),
        sh_in_k: r.t_in - r.t_sat_in,
        t_sat_out_c: c(r.t_sat_out),
        t_out_c: c(cl.t_out),
        outlet_state: outlet_state.into(),
        subcooling_k: subcooling,
        sh_out_k: sh_out,
        x_out: cl.x_out,
        h_in_kjkg: h_in,
        h_out_kjkg: cl.h_out,
        air_t_out_c: c(cl.t_air_out),
        face_velocity_ms: req.air_flow_m3h / n_slabs / 3600.0 / (geo.length * geo.height),
        air_dp_pa: r_dp.as_ref().ok().map(|d| d.total),
        air_dp_fric_pa: r_dp.as_ref().ok().map(|d| d.friction),
        air_dp_acc_pa: r_dp.as_ref().ok().map(|d| d.accel),
        air_dp_note: match r_dp {
            Ok(d) => d.correlation.to_string(),
            Err(e) => e.clone(),
        },
        air_dp_warnings: r_dp.as_ref().map(|d| d.warnings.clone()).unwrap_or_default(),
        fan_est_w: r_dp.as_ref().ok().filter(|_| req.fan_eff > 0.0).map(|d| {
            let p_air = req.air_p_hpa / 10.0;
            let t_air = req.air_t_c + T0;
            let w_in = rustevap::evap::air::w_from_rh(t_air, req.air_rh_pct / 100.0, p_air);
            n_slabs * cl.m_air / rustevap::evap::air_dp::rho_humid(t_air, w_in, p_air) * d.total / req.fan_eff
        }),
        passes: cl.passes,
        n_slabs: geo.n_slabs,
        n_circuits: paths.len(),
        rows,
        tubes,
        circuits: paths,
        circuit_out,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::parse_dat;

    fn load(fluid: &str) {
        let path = format!("{}/../data/fluids/{fluid}.cnd", env!("CARGO_MANIFEST_DIR"));
        load_fluid_cond(fluid, &std::fs::read_to_string(path).unwrap()).unwrap();
    }

    fn coil(dat: &str) -> CoilDto {
        let path = format!("{}/../examples/evap-cond/HX/{dat}", env!("CARGO_MANIFEST_DIR"));
        serde_json::from_str(&parse_dat(&std::fs::read_to_string(path).unwrap()).unwrap()).unwrap()
    }

    fn req(dat: &str) -> CondRequest {
        CondRequest {
            coil: coil(dat),
            mode: 12,
            air_flow_m3h: 89.199997 * 60.0,
            air_t_c: 27.611099,
            air_rh_pct: 60.0,
            air_p_hpa: 1014.19998,
            fluid: "R32".into(),
            tsat_in_c: 45.0,
            sh_k: 20.5,
            p_in_kpa: 0.0,
            t_in_c: 0.0,
            q_target_kw: 0.0,
            tsat_out_c: 0.0,
            mref_kgh: 250.0,
            iterate_subcooling: true,
            subcooling_k: 5.0,
            corr: 2,
            airflow_adjust: true,
            exact_subcooling: false,
            n_sections: 1,
            detail: true,
            fan_eff: 0.5,
        }
    }

    /// Air pressure drop of the condenser (dry coil): available for plain
    /// fins, the rows add up, the fan estimate is V̇·ΔP/η.
    #[test]
    fn air_pressure_drop() {
        load("R32");
        let mut q = req("COND.dat");
        q.coil.fin_type = 1;
        let r = simulate_cond_req(&q).unwrap();
        let dp = r.air_dp_pa.expect("plain fins");
        eprintln!("cond air dP {dp:.2} Pa ({}), fan {:?} W", r.air_dp_note, r.fan_est_w);
        assert!((3.0..200.0).contains(&dp), "{dp}");
        let sum: f64 = r.rows.iter().filter_map(|w| w.air_dp_pa).sum();
        assert!((sum - dp).abs() < 1e-9);
        let fan = r.fan_est_w.unwrap();
        assert!((fan / (q.air_flow_m3h / 3600.0 * dp / 0.5) - 1.0).abs() < 0.1, "{fan}");
    }

    /// Same case as `run_cond examples/evap-cond` (COND.dat / COND.opc /
    /// cdset.txt shipped with EVAP-COND, R32): the API gives the driver's
    /// result, merging circuits included.
    #[test]
    fn parity_with_run_cond() {
        load("R32");
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/evap-cond");
        let d = rustevap::cond::driver::run_case(&dir).unwrap();
        let r = simulate_cond_req(&req("COND.dat")).unwrap();
        eprintln!("Q={:.1} W m={:.2} kg/h SC={:.2} {:?}", r.q_w, r.m_ref_kgh, r.subcooling_k, r.messages);
        // Same inputs up to the unit conversions (hPa, m³/h) of the request.
        assert!((r.q_w - d.coil.q * 1e3).abs() < 1e-5 * r.q_w, "Q {} vs {}", r.q_w, d.coil.q * 1e3);
        assert!((r.m_ref_kgh - d.mdot * 3600.0).abs() < 1e-5 * r.m_ref_kgh);
        assert!((r.subcooling_k - d.subcooling).abs() < 1e-3);
        assert_eq!(r.tubes.len(), 40);
        let sq: f64 = r.tubes.iter().map(|t| t.q_w).sum();
        assert!((sq - r.q_w).abs() < 1e-6 * r.q_w);
        let sr: f64 = r.rows.iter().map(|w| w.q_w).sum();
        assert!((sr - r.q_w).abs() < 1e-6 * r.q_w);
        let sm: f64 = r.circuit_out.iter().map(|c| c.m_kgh).sum();
        assert!((sm - r.m_ref_kgh).abs() < 1e-6 * r.m_ref_kgh);
        assert!(r.n_circuits >= 2);
    }

    /// Two slabs with twice the air and refrigerant: twice the single
    /// slab, whatever fixes the flow.
    #[test]
    fn slabs() {
        load("R32");
        let one = req("COND.dat");
        let fixed = CondRequest { iterate_subcooling: false, ..one.clone() };
        let q13 = CondRequest { mode: 13, q_target_kw: 20.0, ..one.clone() };
        for (name, a) in [("subcooling", one), ("flow", fixed), ("heat", q13)] {
            let mut b = a.clone();
            b.coil.n_slabs = 2;
            b.air_flow_m3h *= 2.0;
            b.mref_kgh *= 2.0;
            b.q_target_kw *= 2.0;
            let (ra, rb) = (simulate_cond_req(&a).unwrap(), simulate_cond_req(&b).unwrap());
            let same = |x: f64, y: f64, k: f64, what: &str| assert!((y - k * x).abs() <= 1e-9 * (k * x).abs(), "{name} {what}: {x} {y}");
            same(ra.q_w, rb.q_w, 2.0, "Q");
            same(ra.m_ref_kgh, rb.m_ref_kgh, 2.0, "flow");
            same(ra.p_out_kpa, rb.p_out_kpa, 1.0, "P_out");
            same(ra.face_velocity_ms, rb.face_velocity_ms, 1.0, "face velocity");
            same(ra.circuit_out[0].flow_ratio, rb.circuit_out[0].flow_ratio, 1.0, "flow ratio");
            assert_eq!(rb.n_slabs, 2);
        }
    }

    /// The evaporator's default coil works as a condenser, with each
    /// circuit run in the reverse direction.
    #[test]
    fn default_coil_as_condenser() {
        load("R410A");
        let mut q = req("EVAP1n.dat");
        q.coil = serde_json::from_str(&parse_dat(crate::api::DEFAULT_DAT).unwrap()).unwrap();
        q.fluid = "R410A".into();
        q.air_flow_m3h = 3000.0;
        q.air_t_c = 35.0;
        q.tsat_in_c = 48.0;
        q.sh_k = 25.0;
        q.mref_kgh = 150.0;
        let r = simulate_cond_req(&q).unwrap();
        eprintln!("Q={:.1} W m={:.2} kg/h SC={:.2} {:?}", r.q_w, r.m_ref_kgh, r.subcooling_k, r.messages);
        assert!((r.subcooling_k - 5.0).abs() < 0.3);
        let evap_circuits: Vec<Vec<usize>> = q.coil.circuits.clone();
        assert_eq!(r.circuits.len(), evap_circuits.len());
        for c in &r.circuits {
            let mut rev = c.clone();
            rev.reverse();
            assert!(evap_circuits.contains(&rev));
        }
    }

    #[test]
    fn mode11_fixed_flow() {
        load("R32");
        let mut q = req("COND11n.dat");
        q.mode = 11;
        q.p_in_kpa = 2750.0;
        q.t_in_c = 65.0;
        q.mref_kgh = 333.0;
        q.iterate_subcooling = false;
        q.corr = 3;
        let r = simulate_cond_req(&q).unwrap();
        assert_eq!(r.m_ref_kgh, 333.0);
        assert!(r.q_w > 10_000.0);
    }

    fn coil1() -> CoilDto {
        serde_json::from_str(&parse_dat(crate::api::DEFAULT_DAT).unwrap()).unwrap()
    }

    fn coil1_req(tsat: f64, t_air: f64, m: f64, iterate: bool) -> CondRequest {
        CondRequest {
            coil: coil1(),
            air_flow_m3h: 3000.0,
            air_t_c: t_air,
            air_rh_pct: 40.0,
            air_p_hpa: 1013.25,
            tsat_in_c: tsat,
            sh_k: 20.0,
            mref_kgh: m,
            iterate_subcooling: iterate,
            airflow_adjust: false,
            ..req("COND.dat")
        }
    }

    /// A flow too high to condense: the outlet is reported as superheated
    /// vapor, with no (negative) subcooling.
    #[test]
    fn superheated_outlet() {
        load("R32");
        let r = simulate_cond_req(&coil1_req(48.0, 35.0, 2000.0, false)).unwrap();
        assert_eq!(r.outlet_state, "superheated");
        assert_eq!(r.subcooling_k, 0.0);
        assert!(r.sh_out_k > 0.0);
        assert!(r.messages.iter().any(|m| m.contains("superheated vapor")), "{:?}", r.messages);
    }

    /// Leaving the table gives an explanation with the table range, not
    /// only the routine's name.
    #[test]
    fn out_of_table_is_explained() {
        load("R32");
        let e = simulate_cond_req(&coil1_req(15.0, 5.0, 150.0, true)).unwrap_err();
        assert!(e.contains("property table") && e.contains("kPa") && e.contains("lowest saturation"), "{e}");
        let e = simulate_cond_req(&coil1_req(5.0, 0.0, 150.0, true)).unwrap_err();
        assert!(e.starts_with("inlet Tsat outside the property table"), "{e}");
    }

    /// The exact option reaches the target where EVAP-COND's iteration
    /// stops early (low flow).
    /// Neither a start flow beyond the flow limit nor liquid leaving close to
    /// a cool air (within 5 K of the table end) prevents the solution.
    #[test]
    fn flow_searches_do_not_depend_on_the_start_flow() {
        load("R134a");
        let base = || CondRequest { fluid: "R134a".into(), n_sections: 4, corr: 1, ..req("COND11n.dat") };
        let warm = |m: f64| CondRequest { air_flow_m3h: 4993.7, air_t_c: 15.2, tsat_in_c: 40.01, sh_k: 21.16, mref_kgh: m, subcooling_k: 4.75, ..base() };
        let (a, b) = (simulate_cond_req(&warm(300.0)).unwrap(), simulate_cond_req(&warm(776.25)).unwrap());
        assert!((a.subcooling_k - 4.75).abs() < 0.3 && (b.subcooling_k - 4.75).abs() < 0.3, "{} {}", a.subcooling_k, b.subcooling_k);
        assert!((b.m_ref_kgh / a.m_ref_kgh - 1.0).abs() < 0.01, "{} {}", a.m_ref_kgh, b.m_ref_kgh);
        assert!(b.messages.iter().any(|m| m.contains("exact flow search used")), "{:?}", b.messages);
        let cool = CondRequest {
            air_flow_m3h: 11196.8, air_t_c: 11.03, tsat_in_c: 26.35, sh_k: 11.6, mref_kgh: 700.36, subcooling_k: 1.39, exact_subcooling: true, ..base()
        };
        let r = simulate_cond_req(&cool).unwrap();
        assert!((r.subcooling_k - 1.39).abs() < 0.05, "{}", r.subcooling_k);
    }

    #[test]
    fn exact_subcooling() {
        load("R32");
        let q = coil1_req(48.0, 35.0, 5.0, true);
        let a = simulate_cond_req(&q).unwrap();
        let b = simulate_cond_req(&CondRequest { exact_subcooling: true, ..q }).unwrap();
        eprintln!("EVAP-COND iteration: {:.2} K at {:.2} kg/h; exact: {:.4} K at {:.2} kg/h", a.subcooling_k, a.m_ref_kgh, b.subcooling_k, b.m_ref_kgh);
        assert!((b.subcooling_k - 5.0).abs() < 1e-3);
    }

    #[test]
    fn reload_keeps_table() {
        load("R32");
        let before = table_for("R32").unwrap() as *const Table;
        load("R32");
        assert_eq!(before, table_for("r32").unwrap() as *const Table);
    }

    /// Interface options: heat rejected (13) and outlet Tsat (14) imposed,
    /// the flow solved; checked against the flow-imposed run they find.
    #[test]
    fn heat_and_outlet_tsat_targets() {
        load("R32");
        let base = coil1_req(48.0, 35.0, 150.0, false);
        let free = simulate_cond_req(&base).unwrap();
        let q = simulate_cond_req(&CondRequest { mode: 13, q_target_kw: 8.0, ..base.clone() }).unwrap();
        eprintln!("13: m {:.2} kg/h Q {:.4} kW {:?}", q.m_ref_kgh, q.q_w / 1e3, q.messages);
        assert!((q.q_w - 8000.0).abs() < 0.1, "{}", q.q_w);
        let check = simulate_cond_req(&CondRequest { mref_kgh: q.m_ref_kgh, ..base.clone() }).unwrap();
        assert!((check.q_w - q.q_w).abs() < 1e-6 * q.q_w);
        // Outlet Tsat 1 K below the inlet one.
        let o = simulate_cond_req(&CondRequest { mode: 14, tsat_out_c: 47.0, ..base.clone() }).unwrap();
        let tb = table_for("R32").unwrap();
        let p = tb.sat_t(47.0 + T0, false).unwrap().p;
        eprintln!("14: m {:.2} kg/h p_out {:.3} (target {p:.3}) {:?}", o.m_ref_kgh, o.p_out_kpa, o.messages);
        assert!((o.p_out_kpa - p).abs() < 1e-3);
        assert!(o.m_ref_kgh > free.m_ref_kgh || free.p_out_kpa < p);
        // Unreachable heat: reported, not silent.
        let u = simulate_cond_req(&CondRequest { mode: 13, q_target_kw: 500.0, ..base.clone() });
        match u {
            Ok(r) => assert!(r.messages.iter().any(|m| m.contains("no flow reaches")), "{:?}", r.messages),
            Err(e) => assert!(e.contains("property table"), "{e}"),
        }
        assert!(simulate_cond_req(&CondRequest { mode: 14, tsat_out_c: 49.0, ..base }).is_err());
    }
}
