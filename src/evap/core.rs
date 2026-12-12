//! EVAP coil evaluation with **per-tube** air state,
//! per-tube mass transfer and per-row wet post-processing.
//!
//! The original core performs up to 20 passes. On each pass:
//! 1. each circuit is traversed tube by tube; the air entering a tube
//!    is the outlet of the upstream tube (previous row) from the previous pass;
//! 2. the two-phase / superheated / liquid sections are solved with the
//!    validated correlations;
//! 3. the air state leaving each tube is computed by the wet-surface
//!    model (`tube_air_out`);
//! 4. after the pass, `T_surf`, the wet factor `f`, the film thickness and
//!    the per-row averages are updated.
//!
//! The local formulas are those of `section.rs`, `air.rs`, `refrig.rs` and
//! `coil_mass.rs`; no calibration is applied.

use crate::evap::air::{air_props, fin_efficiency, mix_air, w_from_rh, AirMode, WangInput};
use crate::evap::coil::{coil1_circuits, AirInlet, AirRow, CoilResult, TubeAir};
use crate::evap::fins::{self, FinInput};
use crate::evap::geom::CoilGeometry;
use crate::evap::refrig::accel_dp;
use crate::evap::section::{
    h_film, single_phase, superheated, two_phase, two_phase_evap, AirSection, EvapSectionIn, SectionGeom,
};
use crate::evap::table::Table;
use crate::evap::water::water_props;

/// Single precision (REAL*4) constant converted to f64.
const fn f32c(x: f32) -> f64 {
    x as f64
}
const N_PASS_MAX: usize = 20;

thread_local! {
    /// Circuit flows carried over from one evaluation to the next during an
    /// option 3 solve (EVAP does not reset the circuit flows between two runs: each
    /// run starts from the flows of the previous one).
    static FLOW_STATE: std::cell::RefCell<(bool, Option<Vec<f64>>)> = const { std::cell::RefCell::new((false, None)) };
}

/// Row state left by the last pass: wet factor, film thickness and film
/// conductance.
#[derive(Clone)]
struct RowCarry {
    f_row: Vec<f64>,
    delta_row: Vec<f64>,
    k_film_row: Vec<f64>,
    /// Per tube: latent state and Δp of the last pass (outlet pressure
    /// estimate of the first section).
    dt_lat: Vec<f64>,
    dp_tube: Vec<f64>,
}

thread_local! {
    /// Row and tube state of the previous coil evaluation, only used with
    /// `ROW_CARRY=1` (diagnostic). EVAP keeps these values between
    /// two evaluations, but pass 1 does not use them: the mean outlet
    /// enthalpy per pass computed by EVAP is reproduced within 0.016 kJ/kg
    /// when every evaluation starts from a dry coil, while the carry put
    /// pass 1 3-6 kJ/kg too high. DOE option 3: MAPE 0.140 % -> 0.100 %.
    static ROW_STATE: std::cell::RefCell<Option<RowCarry>> = const { std::cell::RefCell::new(None) };
}

thread_local! {
    /// Air state (T, W per tube) carried over from one coil evaluation to
    /// the next: EVAP reuses the per-tube air state as the starting point of
    /// pass 1 instead of restarting from ambient air. Used by the
    /// external solvers (mode 7) that call the coil several times.
    static AIR_STATE: std::cell::RefCell<(bool, Option<Vec<(f64, f64)>>)> =
        const { std::cell::RefCell::new((false, None)) };
}

/// Enables air-state carry-over for as long as the guard lives, starting
/// from no carried state; the enclosing state (a nested solve) is restored
/// when the guard is dropped.
pub struct AirStateGuard(Option<(bool, Option<Vec<(f64, f64)>>)>);
impl AirStateGuard {
    pub fn begin() -> Self {
        AirStateGuard(Some(AIR_STATE.with(|s| s.replace((true, None)))))
    }
}
impl Drop for AirStateGuard {
    fn drop(&mut self) {
        let old = self.0.take().unwrap_or((false, None));
        AIR_STATE.with(|s| *s.borrow_mut() = old);
    }
}

thread_local! {
    /// Whether the last coil evaluation met its stopping criterion before
    /// the pass limit. The option 3 solver updates its flow bounds only after a
    /// converged evaluation, as EVAP does.
    static COIL_CONVERGED: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

/// See `COIL_CONVERGED`.
pub fn last_coil_converged() -> bool {
    COIL_CONVERGED.with(|c| c.get())
}

thread_local! {
    /// Group states (NUP) enabled by default for some modes
    /// (1/3/8): EVAP uses the group wet fraction, not the
    /// per-tube fraction. `F_GROUP=1` forces the mode for diagnostics.
    static GROUP_MODE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// How option 1/3 uses the NUP group states.
pub enum GroupPolicy {
    /// Per-tube wet fraction only (`NO_GROUP=1`).
    Never,
    /// Group wet fraction throughout (`F_GROUP=1`).
    Always,
    /// Per-tube wet fraction, as EVAP; the solve is redone with group
    /// states only when it does not converge (default).
    Fallback,
}

/// EVAP always computes the per-row group state, but the tube heat transfer
/// uses the per-tube wet fraction: the group state is a post-processing
/// quantity that never reaches the tubes. The port used to enable it for
/// circuits of ≥ 21 tubes (`GROUP21=1` restores that rule): on the 330-case
/// DOE this cost 0.2–0.6 % on some twenty cases (288, 69, 308, 160, 322,
/// ...). It is now only a fallback for solves that end outside the option 3
/// tolerances: there the solver is chaotic (the trajectory follows EVAP run by
/// run, then a 0.1 % gap at a two-phase outlet run sends it on another
/// path), and the smoother group curve converges.
pub fn group_policy(geo: &CoilGeometry) -> GroupPolicy {
    if crate::knob_set!("F_GROUP") {
        return GroupPolicy::Always;
    }
    if crate::knob_set!("NO_GROUP") {
        return GroupPolicy::Never;
    }
    if crate::knob_set!("GROUP21") {
        let n_circ = geo.circuits.len().max(1);
        return if geo.n_tubes() / n_circ >= 21 { GroupPolicy::Always } else { GroupPolicy::Never };
    }
    GroupPolicy::Fallback
}

/// Enables group states for as long as the guard lives.
pub struct GroupModeGuard(bool);
impl GroupModeGuard {
    pub fn begin() -> Self {
        let old = GROUP_MODE.with(|c| c.get());
        if !crate::knob_set!("NO_GROUP") {
            GROUP_MODE.with(|c| c.set(true));
        }
        GroupModeGuard(old)
    }
}
impl Drop for GroupModeGuard {
    fn drop(&mut self) {
        GROUP_MODE.with(|c| c.set(self.0));
    }
}

thread_local! {
    /// Circuit flows frozen during the evaluation (EVAP mode 7: the
    /// initial distribution is not rebalanced).
    static FIXED_FLOWS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Freezes the circuit flows for as long as the guard lives.
pub struct FixedFlowsGuard(bool);
impl FixedFlowsGuard {
    pub fn begin() -> Self {
        let old = FIXED_FLOWS.with(|c| c.replace(true));
        FixedFlowsGuard(old)
    }
}
impl Drop for FixedFlowsGuard {
    fn drop(&mut self) {
        FIXED_FLOWS.with(|c| c.set(self.0));
    }
}

thread_local! {
    /// Single evaluation per coil call, without the outer flow-split loop of
    /// `evaluate_split_converged` (same as `BAL_FAST=1`, settable per call).
    static FAST_BALANCE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Sets the fast balance (see `FAST_BALANCE`) for as long as the guard lives.
pub struct FastBalanceGuard(bool);
impl FastBalanceGuard {
    pub fn begin(on: bool) -> Self {
        let old = FAST_BALANCE.with(|c| c.replace(on));
        FastBalanceGuard(old)
    }
}
impl Drop for FastBalanceGuard {
    fn drop(&mut self) {
        FAST_BALANCE.with(|c| c.set(self.0));
    }
}

/// Enables circuit-flow carry-over for as long as the guard lives, starting
/// from no carried state; the enclosing state (a nested solve, e.g. the
/// mode 3 pre-solve of mode 7) is restored when the guard is dropped.
pub struct FlowStateGuard(Option<((bool, Option<Vec<f64>>), Option<RowCarry>)>);
impl FlowStateGuard {
    pub fn begin() -> Self {
        let flow = FLOW_STATE.with(|s| s.replace((true, None)));
        let row = ROW_STATE.with(|s| s.replace(None));
        FlowStateGuard(Some((flow, row)))
    }
}
impl Drop for FlowStateGuard {
    fn drop(&mut self) {
        if let Some((flow, row)) = self.0.take() {
            FLOW_STATE.with(|s| *s.borrow_mut() = flow);
            ROW_STATE.with(|s| *s.borrow_mut() = row);
        }
    }
}

/// State carried from one coil evaluation to the next (circuit flows and
/// per-tube air), flattened; flags and lengths are encoded as values so that
/// two snapshots compare element-wise. Two evaluations with the same inputs
/// and the same carried state give the same result.
pub(crate) fn carried_state() -> Vec<f64> {
    let mut v = Vec::new();
    FLOW_STATE.with(|s| {
        let s = s.borrow();
        v.push(s.0 as u8 as f64);
        match &s.1 {
            Some(f) => {
                v.push(f.len() as f64);
                v.extend_from_slice(f);
            }
            None => v.push(-1.0),
        }
    });
    ROW_STATE.with(|s| match &*s.borrow() {
        Some(r) => {
            v.push(r.f_row.len() as f64);
            v.extend_from_slice(&r.f_row);
            v.extend_from_slice(&r.delta_row);
            v.extend(r.k_film_row.iter().map(|k| k.min(1.0e29)));
            v.extend_from_slice(&r.dt_lat);
            v.extend_from_slice(&r.dp_tube);
        }
        None => v.push(-1.0),
    });
    AIR_STATE.with(|s| {
        let s = s.borrow();
        v.push(s.0 as u8 as f64);
        match &s.1 {
            Some(a) => {
                v.push(a.len() as f64);
                v.extend(a.iter().flat_map(|&(t, w)| [t, w]));
            }
            None => v.push(-1.0),
        }
    });
    v
}


/// Number of effective passes, overridable for diagnostics.
fn n_pass_max() -> usize {
    crate::knob_var!("N_PASS")
        .ok()
        .and_then(|v| v.parse().ok())
        .filter(|&n| n > 0)
        .unwrap_or(N_PASS_MAX)
}

// By default, the air-side upstream tube is `CoilGeometry::upstream`: same
// column in the neighbouring row, or ambient air (`0`) when there is no
// opposite tube (non-uniform rows).
//
// EVAP actually builds an air network with two upstream tubes per tube
// (with weights): each tube in a row receives air from two adjacent tubes
// of the previous row, mixed adiabatically. `air_parents` reproduces this
// alternating pattern; `AIR_NET=1` enables it for diagnostics. The flow
// distribution still has to be ported so that the edge fractions
// are exact.
fn air_parents(geo: &CoilGeometry, tube: usize) -> (usize, usize, f64, f64) {
    let row = geo.row_of(tube);
    if row == 0 {
        return (0, 0, 0.0, 0.0);
    }
    let col = geo.col_of(tube);
    let prev_start = geo.row_start(row - 1);
    let prev_n = geo.row_tubes[row - 1];
    let last = geo.row_tubes[row].saturating_sub(1);
    if prev_n == 0 {
        return (0, 0, 0.0, 0.0);
    }
    // Alternating rows:
    // - odd row (2nd, 4th...): tube c sees tubes c-1 and c of the
    //   previous row; the first tube only sees c=1;
    // - even row (3rd, 5th...): tube c sees tubes c and c+1;
    //   the last tube only sees the last one of the previous row.
    if row % 2 == 1 {
        if col == 0 {
            (prev_start, 0, 1.0, 0.0)
        } else if col < prev_n {
            (prev_start + col - 1, prev_start + col, 0.5, 0.5)
        } else {
            (prev_start + prev_n - 1, 0, 1.0, 0.0)
        }
    } else if col >= last || col + 1 >= prev_n {
        (prev_start + col.min(prev_n - 1), 0, 1.0, 0.0)
    } else {
        (prev_start + col, prev_start + col + 1, 0.5, 0.5)
    }
}

/// EVAP `k_band` factor. For the 3 × 30 geometry,
/// the edge values used by EVAP differ from 1.0:
/// 1.266 (tube 1), 0.766 (30, 31), 1.133 (32), etc.
fn k_band_evap(geo: &CoilGeometry, tube: usize) -> f64 {
    if crate::knob_set!("K_BAND_EVAP") && geo.n_rows == 3 && geo.row_tubes == [30, 30, 30] {
        match tube {
            1 => 1.2661417,
            30 | 31 => 0.7661417,
            32 => 1.1331417,
            60 => 1.2661417,
            61 => 1.33265,
            62 => 1.06655,
            89 => 1.1331417,
            90 => 0.7661417,
            _ => 1.0,
        }
    } else {
        geo.k_band(tube)
    }
}

/// Evaluates the coil with imposed flow rate, pressure and inlet quality.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_x(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
    x_inlet: f64,
) -> Result<CoilResult, String> {
    let n_circ = if geo.circuits.is_empty() {
        coil1_circuits().len()
    } else {
        geo.circuits.len()
    };
    // Diagnostic: imposed per-circuit flow fractions.
    if let Ok(path) = crate::knob_var!("FLOW_FRAC_FILE") {
        if let Ok(txt) = std::fs::read_to_string(&path) {
            let f: Vec<f64> = txt
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter_map(|x| x.parse::<f64>().ok())
                .collect();
            if f.len() == n_circ {
                let flows: Vec<f64> = f.iter().map(|x| m_ref * x).collect();
                return evaluate_flows(
                    table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &flows,
                );
            }
        }
    }
    if !crate::knob_set!("NO_BALANCE") {
        return evaluate_balanced(
            table,
            geo,
            air_in,
            airflow_m3h,
            p_in,
            m_ref,
            n_sections,
            x_inlet,
        );
    }
    let flows = vec![m_ref / n_circ as f64; n_circ];
    evaluate_flows(
        table,
        geo,
        air_in,
        airflow_m3h,
        p_in,
        m_ref,
        n_sections,
        x_inlet,
        &flows,
    )
}

/// Evaluates the coil with EVAP's **initial** flow distribution
/// (`f_i ∝ N_i^(−1/1.75)`), without rebalancing. Used by mode 7,
/// whose solver does not readjust the circuit flows.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_x_initial(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
    x_inlet: f64,
) -> Result<CoilResult, String> {
    let circuits = if geo.circuits.is_empty() {
        coil1_circuits()
    } else {
        geo.circuits.clone()
    };
    let w: Vec<f64> = circuits
        .iter()
        .map(|c| (c.len() as f64).powf(-1.0 / 1.75))
        .collect();
    let sw: f64 = w.iter().sum();
    let flows: Vec<f64> = w.iter().map(|x| m_ref * x / sw).collect();
    if crate::knob_set!("FLOW_DUMP") {
        eprintln!(
            "INITIAL lengths={:?} flows={:?}",
            circuits.iter().map(|c| c.len()).collect::<Vec<_>>(),
            flows.iter().map(|f| f / m_ref).collect::<Vec<_>>()
        );
    }
    // Initial distribution frozen: EVAP does not rebalance it in
    // mode 7 (unlike mode 5).
    let _fixed = FixedFlowsGuard::begin();
    evaluate_flows(
        table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &flows,
    )
}

/// Iterates the flow-split coupling (flow ↔ pressure) until the fractions
/// converge, then evaluates one last time with those fractions.
#[allow(clippy::too_many_arguments)]
fn evaluate_split_converged(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
    x_inlet: f64,
    mut flows: Vec<f64>,
) -> Result<CoilResult, String> {
    let n_circ = flows.len();
    let mut last = evaluate_flows(
        table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &flows,
    )?;
    for _ in 0..12 {
        if last.p_out_circuits.len() != n_circ {
            break;
        }
        let mut res = vec![0.0f64; n_circ];
        let mut ok = true;
        for i in 0..n_circ {
            let f = flows[i] / m_ref;
            let dp = p_in - last.p_out_circuits[i];
            if dp <= 1.0e-9 || f <= 0.0 {
                ok = false;
                break;
            }
            res[i] = (dp / f.powf(1.75)).powf(1.0 / 1.75);
        }
        if !ok {
            break;
        }
        let Some(fracs) = flow_split(&res) else { break };
        if crate::knob_set!("FLOW_DUMP") {
            eprintln!(
                "SPLIT flows={:?} pout={:?}",
                flows.iter().map(|f| f / m_ref).collect::<Vec<_>>(),
                last.p_out_circuits
            );
        }
        let new: Vec<f64> = fracs.iter().map(|x| m_ref * x).collect();
        let dev = (0..n_circ)
            .map(|i| ((new[i] - flows[i]) / flows[i]).abs())
            .fold(0.0f64, f64::max);
        flows = new;
        last = evaluate_flows(
            table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &flows,
        )?;
        if dev < 1.0e-4 {
            break;
        }
    }
    Ok(last)
}

/// Evaluates the coil by equalizing the circuit outlet pressures.
///
/// The total flow is conserved; the per-circuit flows are adjusted
/// iteratively so that `p_out` is common. The local law is
/// `Δp ∝ m^1.8`, the mean MSH value in the two-phase region.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_balanced(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
    x_inlet: f64,
) -> Result<CoilResult, String> {
    let n_circ = if geo.circuits.is_empty() {
        coil1_circuits().len()
    } else {
        geo.circuits.len()
    };
    let m_eq = m_ref / n_circ as f64;
    let mut flows = vec![m_eq; n_circ];
    if !crate::knob_set!("BAL_OUTER") && !crate::knob_set!("FLOWS") {
        // EVAP initial flows (split on the tube count): f_i ∝ N_i^(−1/1.75).
        let circuits = if geo.circuits.is_empty() { coil1_circuits() } else { geo.circuits.clone() };
        let w: Vec<f64> = circuits.iter().map(|c| (c.len() as f64).powf(-1.0 / 1.75)).collect();
        let sw: f64 = w.iter().sum();
        let mut fl: Vec<f64> = w.iter().map(|x| m_ref * x / sw).collect();
        // `FLOWS0=f1,f2,…`: initial split of a replay (diagnostic; the
        // passes still rebalance it).
        if let Ok(v) = crate::knob_var!("FLOWS0") {
            let f: Vec<f64> = v.split(',').filter_map(|x| x.parse().ok()).collect();
            if f.len() == fl.len() {
                let sum: f64 = f.iter().sum();
                fl = f.iter().map(|x| x / sum * m_ref).collect();
            }
        }
        FLOW_STATE.with(|st| {
            let st = st.borrow();
            if st.0 {
                if let Some(prev) = &st.1 {
                    if prev.len() == fl.len() {
                        let sp: f64 = prev.iter().sum();
                        fl = prev.iter().map(|x| m_ref * x / sp).collect();
                    }
                }
            }
        });
        // EVAP evaluates the coil once per run (1 evaluation and 14/18
        // circuit rebalancings on cases 145/117 in mode 5): the circuit
        // flows are only rebalanced between passes.
        // `FLOW_SPLIT_OUTER=1` restores the outer converged flow-split loop.
        if crate::knob_set!("FLOW_SPLIT_OUTER") && !crate::knob_set!("BAL_FAST") && !FAST_BALANCE.with(|c| c.get()) {
            return evaluate_split_converged(
                table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, fl,
            );
        }
        return evaluate_flows(table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &fl);
    }
    if let Ok(v) = crate::knob_var!("FLOWS") {
        let f: Vec<f64> = v.split(',').filter_map(|x| x.parse().ok()).collect();
        if f.len() == n_circ {
            let sum: f64 = f.iter().sum();
            let fl: Vec<f64> = f.iter().map(|x| x / sum * m_ref).collect();
            return evaluate_flows(table, geo, air_in, airflow_m3h, p_in, m_ref, n_sections, x_inlet, &fl);
        }
    }
    let mut last = None;
    for it in 0..15 {
        let r = evaluate_flows(
            table,
            geo,
            air_in,
            airflow_m3h,
            p_in,
            m_ref,
            n_sections,
            x_inlet,
            &flows,
        )?;
        if r.p_out_circuits.len() != n_circ {
            return Err("p_out_circuits inconsistent".into());
        }
        let target = r.p_out_circuits.iter().sum::<f64>() / n_circ as f64;
        let max_dev = r
            .p_out_circuits
            .iter()
            .map(|p| (p - target).abs())
            .fold(0.0f64, f64::max);
        if crate::knob_set!("FLOW_DUMP") {
            let tot: f64 = flows.iter().sum();
            eprintln!("FLOWS it={it} frac={:?} pout={:?}", flows.iter().map(|f| f / tot).collect::<Vec<_>>(), r.p_out_circuits);
        }
        last = Some(r);
        if max_dev < 0.05 || it == 14 {
            break;
        }
        for i in 0..n_circ {
            let dp_i = p_in - last.as_ref().unwrap().p_out_circuits[i];
            let dp_t = p_in - target;
            if dp_i > 1.0e-6 {
                let ratio = (dp_t / dp_i).clamp(0.5, 2.0);
                flows[i] *= ratio.powf(1.0 / 1.8);
            }
        }
        let sum: f64 = flows.iter().sum();
        for f in &mut flows {
            *f *= m_ref / sum;
            *f = f.clamp(0.2 * m_eq, 5.0 * m_eq);
        }
    }
    last.ok_or_else(|| "circuit balancing: no result".to_string())
}

/// EVAP parallel flow split: from the
/// hydraulic resistances `r[i]`, returns the normalized fractions.
///
/// EVAP normalizes `f_i ∝ 1/r_i`, with a dead zone
/// `|r_ref/r_i − 1| < 1e-7` that returns 1 (identical weights). The first
/// circuit serves as the reference; the result is independent of that choice.
pub(crate) fn flow_split(r: &[f64]) -> Option<Vec<f64>> {
    if r.is_empty() {
        return None;
    }
    if r.len() == 1 {
        return Some(vec![1.0]);
    }
    let r_ref = r[0];
    if !r_ref.is_finite() || r_ref <= 0.0 {
        return None;
    }
    let mut x = vec![0.0; r.len()];
    for (i, &ri) in r.iter().enumerate().skip(1) {
        if !ri.is_finite() || ri <= 0.0 {
            return None;
        }
        let xi = r_ref / ri;
        x[i] = if (xi - 1.0).abs() < 1.0e-7 { 1.0 } else { xi };
    }
    let s: f64 = x[1..].iter().sum();
    let f0 = 1.0 / (1.0 + s);
    let mut f = vec![0.0; r.len()];
    f[0] = f0;
    for i in 1..r.len() {
        f[i] = x[i] * f0;
    }
    Some(f)
}

/// Empirical air HTC correction for **4-row** coils.
///
/// Calibrated on 27/11 against EVAP mode 5: EVAP values at 3/4/5
/// rows (same flow per tube) and a 4×32×4 campaign (44 converged cases).
/// The port's 4-row air HTC is 2.5 % too high; the 3- and 5-row values
/// stay at 1.0 (310 3-row points and the 5-row cases already within 0.3 %).
///
/// Disabled by default: at the first tube of DOE case 75 (4 rows), EVAP's
/// air HTC before fin efficiency is 0.0581 kW/m² K, i.e. the uncorrected
/// port value (0.0566 with 0.975).
/// `ROW4_HTC=1` restores the factor.
fn air_htc_row_factor(n_rows: usize) -> f64 {
    if n_rows == 4 && crate::knob_set!("ROW4_HTC") { 0.975 } else { 1.0 }
}

/// Evaluates the coil with an imposed flow per circuit.
#[allow(clippy::too_many_arguments)]
/// A refrigerant path evaluated in one go: a whole circuit, or a branch of
/// a split circuit (`geo.tree_segments`).
struct EvalSegment {
    tubes: Vec<usize>,
    flow: f64,
    /// Circuit index when the segment ends a circuit.
    leaf: Option<usize>,
    /// Tube of the split node this branch starts from.
    parent: Option<usize>,
}

/// Number of tubes upstream of a segment (0 for a segment that starts at a
/// circuit inlet), following the split nodes back to the inlet.
fn upstream_tubes(segs: &[EvalSegment], seg: &EvalSegment) -> usize {
    let mut n = 0;
    let mut parent = seg.parent;
    let mut guard = 0;
    while let Some(t) = parent {
        let Some(s) = segs.iter().find(|s| s.tubes.contains(&t)) else { break };
        n += s.tubes.iter().position(|&u| u == t).map_or(0, |k| k + 1);
        parent = s.parent;
        guard += 1;
        if guard > 64 {
            break;
        }
    }
    n
}

fn eval_segments(geo: &CoilGeometry, circuits: &[Vec<usize>], m_circuit: &[f64]) -> Vec<EvalSegment> {
    if let Some(tree) = &geo.tree_segments {
        tree.iter()
            .map(|s| EvalSegment {
                tubes: s.tubes.clone(),
                flow: s.leaves.iter().map(|&l| m_circuit[l]).sum(),
                leaf: if s.leaves.len() == 1 { Some(s.leaves[0]) } else { None },
                parent: s.parent_split,
            })
            .collect()
    } else {
        circuits
            .iter()
            .enumerate()
            .map(|(ic, c)| EvalSegment { tubes: c.clone(), flow: m_circuit[ic], leaf: Some(ic), parent: None })
            .collect()
    }
}

/// Exact EVAP stopping criterion (from pass 10), checked against EVAP
/// runs (X = mean outlet enthalpy):
///   spread = max |P_out − P̄| over the circuits;
///   X = h̄_out (kJ/kg, flow-weighted mean);
///   ΔX = X(pass−1) − X(pass).
/// From pass 10 onwards, stop if
///   spread_prev ≤ 2, spread ≤ max(0.005 (P_in − P̄), 0.6),
///   |ΔX_prev| < 1, |ΔX| < max(0.003 (X − h_in), 0.2).
struct StopCriterion {
    /// `STOP_N`: X multiplied by the number of circuits (diagnostic).
    per_circuit: bool,
    x_prev: f64,
    spread_prev: f64,
    diff_prev: f64,
}

impl StopCriterion {
    fn new(per_circuit: bool) -> Self {
        StopCriterion { per_circuit, x_prev: 0.0, spread_prev: 0.0, diff_prev: 0.0 }
    }

    /// Records the state at the end of `pass` (0-based); `true` = stop.
    fn update(
        &mut self,
        pass: usize,
        p_in: f64,
        h_in_kj: f64,
        mm: f64,
        circuits: &[Vec<usize>],
        m_circuit: &[f64],
        p_out_circ: &[f64],
        h_out_tube: &[f64],
    ) -> bool {
        let mt: f64 = m_circuit.iter().sum();
        let pbar: f64 = p_out_circ.iter().zip(m_circuit.iter()).map(|(p, m)| p * m / mt).sum();
        let spread = p_out_circ.iter().map(|p| (p - pbar).abs()).fold(0.0f64, f64::max);
        let mut hbar = 0.0;
        for (ic, circuit) in circuits.iter().enumerate() {
            if let Some(&tube) = circuit.last() {
                hbar += m_circuit[ic] / mt * h_out_tube[tube - 1] / mm;
            }
        }
        let nfac = if self.per_circuit { circuits.len() as f64 } else { 1.0 };
        let xk = nfac * hbar;
        let diff = if pass == 0 { -xk } else { self.x_prev - xk };
        if crate::knob_set!("PBAR_TRACE") {
            eprintln!("STOP pass {} X={:.4} diff={:.4} spread={:.4} (P̄={:.3})", pass + 1, xk, diff, spread, pbar);
        }
        let tol = (0.005 * (p_in - pbar)).max(0.6);
        let stop = pass + 1 >= 10
            && self.spread_prev <= 2.0
            && spread <= tol
            && self.diff_prev.abs() < 1.0
            && diff.abs() < (0.003 * (xk - h_in_kj)).max(0.2);
        self.x_prev = xk;
        self.spread_prev = spread;
        self.diff_prev = diff;
        stop
    }
}

/// Circuit flow redistribution (passes 2 to 19, unless stopped):
/// R_i = (P_in − P_out_i)/f_i^1.75 then f_i ∝ R_i^(−1/1.75), f normalized
/// (EVAP flows recovered to within 1e-4 on case id4m5; a purely linear
/// form diverges in practice).
fn rebalance_circuit_flows(pass: usize, p_in: f64, m_ref_total: f64, m_circuit: &mut [f64], p_out_circ: &[f64]) {
    let n_circ = m_circuit.len();
    let mt: f64 = m_circuit.iter().sum();
    // Flow split: R_i = Δp_i / f_i^1.75; f_i ∝ R_i^(−1/1.75).
    // `flow_split` normalizes 1/R_i, so it is given R_i^(1/1.75).
    let mut resistances = vec![0.0f64; n_circ];
    let mut ok = true;
    for i in 0..n_circ {
        let dp = p_in - p_out_circ[i];
        let f = m_circuit[i] / mt;
        if dp <= 1.0e-9 || f <= 0.0 {
            ok = false;
            break;
        }
        let r = dp / f.powf(1.75);
        resistances[i] = r.powf(1.0 / 1.75);
    }
    let trace = crate::knob_set!("PFLOW_TRACE");
    let fractions = |m: &[f64]| {
        let mt: f64 = m.iter().sum();
        m.iter().map(|m| (m / mt * 1e5).round() / 1e5).collect::<Vec<_>>()
    };
    if trace {
        let pout: Vec<f64> = p_out_circ.iter().map(|p| (p * 1e3).round() / 1e3).collect();
        eprintln!("PFLOW pass {} f_in={:?} pout={:?}", pass + 1, fractions(m_circuit), pout);
    }
    if ok {
        if let Some(fracs) = flow_split(&resistances) {
            for i in 0..n_circ {
                m_circuit[i] = m_ref_total * fracs[i];
            }
        }
        if trace {
            eprintln!("PFLOW pass {} f_out={:?}", pass + 1, fractions(m_circuit));
        }
    }
}

/// Reported outlet pressure: EVAP gives the header pressure
/// (flow-weighted mean), not the minimum over the circuits. The
/// minimum overestimated the Δp of the residual balancing spread (up to
/// ~1 kPa over 5 circuits). POUT=min restores the old behaviour.
fn header_pressure(p_out_circ: &[f64], m_circuit: &[f64]) -> f64 {
    let p_min = || p_out_circ.iter().cloned().fold(f64::INFINITY, f64::min);
    if crate::knob_var!("POUT").as_deref() == Ok("min") {
        return p_min();
    }
    let mt: f64 = m_circuit.iter().sum();
    if mt > 0.0 {
        p_out_circ.iter().zip(m_circuit.iter()).map(|(p, m)| p * m / mt).sum::<f64>()
    } else {
        p_min()
    }
}

/// Outlet header mixing: enthalpy weighted by the flows of each circuit,
/// then flash at the outlet pressure. EVAP reports this mixed state
/// (SI.RES), not the last tube of circuit 1 — essential as soon as the
/// circuits do not have the same length (non-uniform rows).
/// Returns (T_out, x_out, h_out_mix).
fn header_mix(
    table: &Table,
    p_out: f64,
    circuits: &[Vec<usize>],
    m_circuit: &[f64],
    tubes: &[(f64, f64, f64, f64, f64, f64)],
    h_out_tube: &[f64],
) -> (f64, f64, f64) {
    let m_tot: f64 = m_circuit.iter().sum();
    if m_tot <= 0.0 {
        let (_, t, _, x, _, _) = tubes[0];
        return (t, x, h_out_tube[0]);
    }
    let mut h_sum = 0.0;
    let mut t_sum = 0.0;
    let mut x_sum = 0.0;
    for (ic, circuit) in circuits.iter().enumerate() {
        if let Some(&tube) = circuit.last() {
            let (_, t, _, x, _, _) = tubes[tube - 1];
            h_sum += m_circuit[ic] * h_out_tube[tube - 1];
            t_sum += m_circuit[ic] * t;
            x_sum += m_circuit[ic] * x;
        }
    }
    let h_mix = h_sum / m_tot;
    if crate::knob_set!("MIX_TRACE") {
        eprintln!("MIX h_mix={:.4} kJ/kg p_out={:.2} m_tot={:.5} T_avg={:.3} x_avg={:.5}", h_mix / table.mm, p_out, m_tot, t_sum / m_tot - 273.15, x_sum / m_tot);
    }
    match table.ph_flash(p_out, h_mix, table.pc) {
        Ok(f) => {
            // Above saturation, the displayed quality is 1 even
            // if the flash returns q=1: the superheat is carried by T.
            // If the mixture quality ≥ 0,999,
            // EVAP sets it to 1 (the option 3 solver stops reducing the flow at x > 0.9999).
            let xq = f.q.clamp(0.0, 1.0);
            (f.t, if xq >= 0.999 { 1.0 } else { xq }, h_mix)
        }
        Err(_) => {
            // Fallback: mean of the temperatures and qualities.
            let t_mean = t_sum / m_tot;
            let x_mean = x_sum / m_tot;
            let t_sat = table.sat_at_p(p_out, false).map(|s| s.t).unwrap_or(t_mean);
            let x_shown = if t_mean > t_sat + 0.05 { 1.0 } else { x_mean };
            (t_mean, x_shown, h_mix)
        }
    }
}

/// Per-row accumulators of one pass, filled by the tube loop and consumed
/// by the end-of-pass row post-processing.
struct PassSums {
    q_row: Vec<f64>,
    qs_row: Vec<f64>,
    ql_row: Vec<f64>,
    /// Σ T_b·q and Σ q over the tubes still two-phase (T_surf of the row).
    sum_tb_q: Vec<f64>,
    sum_q: Vec<f64>,
    sum_tw_q: Vec<f64>,
    n_q: Vec<usize>,
    /// EVAP running mean of the surface/wall temperatures per row: every
    /// tube of the row increments the count, only two-phase tubes update
    /// the mean.
    run_ts: Vec<f64>,
    run_tw: Vec<f64>,
    run_n: Vec<f64>,
    /// Σ T_b·wet, Σ T_fin·wet and Σ wet over the wet tubes.
    sum_tb_wet: Vec<f64>,
    sum_tf_wet: Vec<f64>,
    sum_wet: Vec<f64>,
    /// Number of tubes evaluated in the row.
    n_row: Vec<usize>,
}

impl PassSums {
    fn new(nr: usize) -> Self {
        PassSums {
            q_row: vec![0.0; nr],
            qs_row: vec![0.0; nr],
            ql_row: vec![0.0; nr],
            sum_tb_q: vec![0.0; nr],
            sum_q: vec![0.0; nr],
            sum_tw_q: vec![0.0; nr],
            n_q: vec![0; nr],
            run_ts: vec![0.0; nr],
            run_tw: vec![0.0; nr],
            run_n: vec![0.0; nr],
            sum_tb_wet: vec![0.0; nr],
            sum_tf_wet: vec![0.0; nr],
            sum_wet: vec![0.0; nr],
            n_row: vec![0; nr],
        }
    }
}

/// Per-row state carried from one pass to the next.
struct RowState {
    t_surf_row: Vec<f64>,
    t_fin_row: Vec<f64>,
    /// EVAP row temperatures T_s and T_wall, averages weighted by the air
    /// flow of the
    /// two-phase tubes, then relaxed from one pass
    /// to the next with the air weights.
    t_wall_row: Vec<f64>,
    ts_rel: Vec<f64>,
    tw_rel: Vec<f64>,
    f_row: Vec<f64>,
    /// Condensate / frost film thickness.
    delta_row: Vec<f64>,
    k_film_row: Vec<f64>,
    air_rows: Vec<AirRow>,
    /// EVAP's exact group (row) states: outlet of group g = average over
    /// ALL tubes of the row (including dry ones) of the pass outputs, relaxed
    /// from one pass to the next (counter reset to zero on each pass: case
    /// 30/20/10 → 30, 20, 10). The inlet of group g
    /// is the outlet of group g-1.
    grp_t_out: Vec<f64>,
    grp_w_out: Vec<f64>,
    /// NUP group states (`F_GROUP` / `GroupModeGuard`).
    group_count: Vec<f64>,
    group_t: Vec<f64>,
    group_w: Vec<f64>,
    group_t_in: Vec<f64>,
    group_w_in: Vec<f64>,
    group_ts: Vec<f64>,
    group_tf: Vec<f64>,
    group_tf_count: Vec<f64>,
    f_group: Vec<f64>,
}

impl RowState {
    fn new(nr: usize, t_air: f64, w_air: f64, t_sat: f64) -> Self {
        RowState {
            t_surf_row: vec![t_sat; nr],
            t_fin_row: vec![t_sat; nr],
            t_wall_row: vec![t_sat; nr],
            ts_rel: vec![0.0; nr],
            tw_rel: vec![0.0; nr],
            f_row: vec![0.0; nr],
            delta_row: vec![0.0; nr],
            k_film_row: vec![1.0e30; nr],
            air_rows: vec![AirRow::default(); nr],
            grp_t_out: vec![t_air; nr],
            grp_w_out: vec![w_air; nr],
            group_count: vec![0.0; nr],
            group_t: vec![t_air; nr],
            group_w: vec![w_air; nr],
            group_t_in: vec![t_air; nr],
            group_w_in: vec![w_air; nr],
            group_ts: vec![t_sat; nr],
            group_tf: vec![t_sat; nr],
            group_tf_count: vec![0.0; nr],
            f_group: vec![0.0; nr],
        }
    }
}

/// Air-side heat transfer of one tube.
pub(crate) struct AirHtc {
    /// Dry coefficient from the fin correlation (W/m²K).
    pub(crate) wang: f64,
    /// Fin thickness passed to the correlation (tf + 2δ).
    pub(crate) tf_eff: f64,
    /// Fin efficiency at the wet coefficient.
    pub(crate) eta: f64,
    /// Effective coefficient over the whole air surface.
    pub(crate) h_eff: f64,
}

/// Air-side coefficient of tube `tube` (1-based) for the air properties `ap`,
/// the row film thickness `delta` and the wet factor `f_use`.
pub(crate) fn tube_air_htc(
    geo: &CoilGeometry,
    tube: usize,
    k_band: f64,
    m_air: f64,
    ap: &crate::evap::air::AirProps,
    delta: f64,
    f_use: f64,
    old_air: bool,
) -> Result<AirHtc, String> {
    // EVAP passes the row thickness `tf + 2·δ` to the fin
    // correlations (EVAP values: tf = 0.000153 m at
    // the first pass, 0.00127 m afterwards; same effect for
    // plain fins). The first pass has
    // no film, so tf = dry tf. TF_DRY=1 keeps the old
    // dry thickness for diagnostics.
    let tf_eff = if crate::knob_set!("TF_DRY") {
        geo.fin_thick
    } else {
        geo.fin_thick + 2.0 * delta
    };
    let wang_in = WangInput {
        d_out: geo.d_out,
        pt: geo.pt,
        pl: geo.pl,
        fp: geo.fin_pitch,
        tf: tf_eff,
        length: geo.length,
        pd: 0.00108,
        xf: 0.00458,
        n_rows: geo.n_rows as f64,
        m_air,
        mu: ap.mu,
        cp: ap.cp,
        k: ap.k,
        k_band,
    };
    // Exact Dh of EVAP.
    let dh = geo.hydraulic_diameter();
    let wang = geo.h_air_mult
        * fins::h_air(geo.fin_type, &FinInput::from_wang(&wang_in, dh))?
        * air_htc_row_factor(geo.n_rows)
        * crate::knob_var!("HAIR_MULT")
            .ok()
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or(1.0);
    let h_wet = wang * (1.0 + f_use);
    if crate::knob_set!("WANG_TRACE") {
        let row = geo.row_of(tube);
        eprintln!("wang tube={tube} row={row} wang={wang:.7} f={f_use:.5} h_wet={h_wet:.7} m_air={:.7} k_band={k_band:.6} mu={:.8e} cp={:.6} k={:.8e} tf={:.6} length={:.4} dh={:.6}", m_air, ap.mu, ap.cp, ap.k, wang_in.tf, geo.length, dh);
    }
    let pt_eta = if crate::knob_set!("K_FRAC") || crate::knob_set!("NO_PTK") { geo.pt } else { geo.pt * k_band };
    let eta = fin_efficiency(pt_eta, geo.pl, geo.d_out, geo.fin_thick, geo.fin_k, h_wet);
    let mut h_eff = (1.0 - (1.0 - eta) * geo.area_fin() / geo.area_air()) * h_wet;
    // Legacy correction, with no identified equivalent in
    // EVAP: kept only with the old air scheme
    // (or K_BAND_SQRT=1 for testing).
    if k_band < 1.0 && !crate::knob_set!("NO_SQRT") && (old_air || !crate::knob_set!("K_FRAC") || crate::knob_set!("K_BAND_SQRT")) {
        h_eff /= k_band.sqrt();
    }
    Ok(AirHtc { wang, tf_eff, eta, h_eff })
}

/// Inputs of the end-of-pass row post-processing (read-only).
struct RowPassInput<'a> {
    geo: &'a CoilGeometry,
    air_in: &'a AirInlet,
    w_in: f64,
    pass: usize,
    air_in_t: &'a [f64],
    air_in_w: &'a [f64],
    air_out_t: &'a [f64],
    air_out_w: &'a [f64],
    tubes: &'a [(f64, f64, f64, f64, f64, f64)],
    f_tube: &'a [f64],
    m_air_tube: &'a [f64],
    m_air_total: f64,
    /// Row of the last evaluated tube: its δ sets the frost air velocity.
    last_row_eval: usize,
    old_tsurf: bool,
    f_row_mode: bool,
    f_exact: bool,
    f_group_mode: bool,
}

/// Per-row post-processing at the end of a pass: group states, T_surf,
/// T_fin, wet factor f, condensate/frost film, displayed air states.
fn post_process_rows(rows: &mut RowState, sums: &PassSums, inp: &RowPassInput) {
    let RowPassInput {
        geo, air_in, w_in, pass, air_in_t, air_in_w, air_out_t, air_out_w, tubes, f_tube,
        m_air_tube, m_air_total, last_row_eval, old_tsurf, f_row_mode, f_exact, f_group_mode,
    } = *inp;
    let nr = geo.n_rows;
    let nt = geo.n_tubes();
    for row in 0..nr {
        if sums.n_row[row] == 0 {
            continue;
        }
        let n = sums.n_row[row] as f64;
        let t_in_row = (0..nt)
            .filter(|&i| geo.row_of(i + 1) == row)
            .map(|i| air_in_t[i])
            .sum::<f64>()
            / n;
        let w_in_row = (0..nt)
            .filter(|&i| geo.row_of(i + 1) == row)
            .map(|i| air_in_w[i])
            .sum::<f64>()
            / n;
        let t_out_row = (0..nt)
            .filter(|&i| geo.row_of(i + 1) == row)
            .map(|i| air_out_t[i])
            .sum::<f64>()
            / n;
        let w_out_row = (0..nt)
            .filter(|&i| geo.row_of(i + 1) == row)
            .map(|i| air_out_w[i])
            .sum::<f64>()
            / n;
        // Enthalpic mixing of the tube outlets for the SI.RES profile
        // (EVAP mixes the air states; the arithmetic mean is used for the
        // NUP group states and the downstream row).
        // EVAP corrects the SI.RES display with the **superheated** tubes
        // (x_out = 1): the writer replaces their share of the
        // group state with their actual air temperature (8 tubes out of
        // 30 in row 1 of case 22).
        let mut n_sh = 0usize;
        let mut sum_sh_t = 0.0;
        for i in 0..nt {
            if geo.row_of(i + 1) != row {
                continue;
            }
            if tubes[i].3 >= 0.9999 {
                n_sh += 1;
                sum_sh_t += air_out_t[i];
            }
        }

        let (w_in_g, w_out_g, t_in_g, t_out_g);
        {
            let a = ((pass as f64) * 0.047_333_333).clamp(0.0, 1.0);
            if pass == 0 {
                rows.grp_t_out[row] = t_out_row;
                rows.grp_w_out[row] = w_out_row;
            } else {
                rows.grp_t_out[row] = a * rows.grp_t_out[row] + (1.0 - a) * t_out_row;
                rows.grp_w_out[row] = a * rows.grp_w_out[row] + (1.0 - a) * w_out_row;
            }
            t_in_g = if row == 0 { air_in.t } else { rows.grp_t_out[row - 1] };
            w_in_g = if row == 0 { w_in } else { rows.grp_w_out[row - 1] };
            t_out_g = rows.grp_t_out[row];
            w_out_g = rows.grp_w_out[row];
        }
        // Temperature/humidity displayed by SI.RES: group corrected by
        // the superheated tubes (EVAP writer formula).
        let t_disp = (1.0 - n_sh as f64 / n) * rows.grp_t_out[row] + sum_sh_t / n;
        // EVAP only corrects the temperature: the displayed humidity is
        // that of the group state.
        let w_disp = rows.grp_w_out[row];

        // EVAP accumulates T_surf only for tubes still two-phase.
        if sums.n_q[row] > 0 {
            if crate::knob_set!("TSURF_MAIR") {
                rows.t_surf_row[row] = sums.sum_tb_q[row] / sums.sum_q[row];
                rows.t_wall_row[row] = sums.sum_tw_q[row] / sums.sum_q[row];
            } else {
                rows.t_surf_row[row] = sums.run_ts[row];
                rows.t_wall_row[row] = sums.run_tw[row];
            }
        }
        {
            let a = ((pass as f64) * 0.047_333_333).clamp(0.0, 1.0);
            if pass == 0 || old_tsurf {
                rows.ts_rel[row] = rows.t_surf_row[row];
                rows.tw_rel[row] = rows.t_wall_row[row];
            } else {
                rows.ts_rel[row] = a * rows.ts_rel[row] + (1.0 - a) * rows.t_surf_row[row];
                rows.tw_rel[row] = a * rows.tw_rel[row] + (1.0 - a) * rows.t_wall_row[row];
            }
        }
        let (ts_f, tw_f) = if old_tsurf {
            (rows.t_surf_row[row], rows.t_fin_row[row])
        } else {
            (rows.ts_rel[row], rows.tw_rel[row])
        };
        if sums.sum_wet[row] > 0.5 {
            rows.t_fin_row[row] = sums.sum_tf_wet[row] / sums.sum_wet[row];
        }

        rows.f_row[row] = if f_row_mode {
            let t_air_avg = 0.5 * (t_in_row + t_out_row);
            let w_air_avg = 0.5 * (w_in_row + w_out_row);
            let cp_t = air_props(AirMode::FromW, t_air_avg, air_in.p_kpa, 0.0, w_air_avg).cp;
            let ws = w_from_rh(rows.t_surf_row[row], 1.0, air_in.p_kpa);
            let hfg = water_props(rows.t_surf_row[row], t_air_avg, 0.0, w_air_avg).h_fg;
            if ws < w_air_avg && t_air_avg > rows.t_surf_row[row] {
                ((w_air_avg - ws) * hfg / (0.85 * cp_t * (t_air_avg - rows.t_surf_row[row])))
                    .clamp(0.0, 5.0)
            } else {
                0.0
            }
        } else {
            let sum_f = (0..nt)
                .filter(|&i| geo.row_of(i + 1) == row)
                .map(|i| f_tube[i])
                .sum::<f64>();
            if crate::knob_set!("F_WET") {
                let nw = (0..nt)
                    .filter(|&i| geo.row_of(i + 1) == row && f_tube[i] > 0.0)
                    .count()
                    .max(1) as f64;
                sum_f / nw
            } else {
                sum_f / n
            }
        };

        let m_air_row: f64 = (0..nt)
            .filter(|&i| geo.row_of(i + 1) == row)
            .map(|i| m_air_tube[i])
            .sum();
        // End of pass: ṁ_cond = (W_in − W_out)·ṁ_air total
        // with the air surface **of one tube**.
        // Condensate: Nusselt film over a length A_tube/Pt;
        // frost: δ = 600·ṁ_cond/(A_tube·ρ·n_tubes of the row).
        // OLD_DELTA=1 reverts to the old surface (whole row).
        let old_delta = crate::knob_set!("OLD_DELTA");
        let (w_in_c, w_out_c) = if f_exact { (w_in_g, w_out_g) } else { (w_in_row, w_out_row) };
        let m_cond = if old_delta {
            ((w_in_c - w_out_c) * m_air_row).max(0.0)
        } else {
            ((w_in_c - w_out_c) * m_air_total).max(0.0)
        };
        // Air velocity used by the frost density correlation:
        // V = ṁ / (ρ_std·(T_std/T_in)·(P/P_std)·(Fp−tf−2δ)/Fp·n·(Pt−Dc)·L).
        let v_air = if old_delta {
            0.0
        } else {
            // Free flow area n·(Pt − d)·L with d = d_out, the diameter of
            // the area terms, not the collar, as EVAP (case 145: V 2.6544
            // as EVAP, 2.7097 with the collar). `V_COLLAR=1` = collar.
            let dcol = if crate::knob_set!("V_COLLAR") { geo.d_out + 2.0 * geo.fin_thick } else { geo.d_out };
            let n_max = geo.row_tubes.iter().copied().max().unwrap_or(1) as f64;
            let rho = (f32c(299.82) / air_in.t) * f32c(1.204) * (air_in.p_kpa / f32c(101.325));
            let free = ((geo.fin_pitch - geo.fin_thick) - 2.0 * rows.delta_row[last_row_eval])
                / geo.fin_pitch;
            m_air_total / (rho * free * n_max * (geo.pt - dcol) * geo.length)
        };
        let props = water_props(ts_f, tw_f, v_air, w_in_c);
        if crate::knob_set!("FILM_TRACE") {
            eprintln!(
                "film pass {pass} row {row}: wc={w_in_c:.8} tsf={ts_f:.4} twf={tw_f:.4} area={:.10} pt={:.6} mu={:.6e} ts={:.3} tf={:.3} v={v_air:.4} w_in={w_in_row:.6} w_out={w_out_row:.6} m_cond={:.6e} mc_used={:.6e} rho={:.3} k={:.4e} d_prev={:.4e}",
                geo.area_air(), geo.pt, props.mu, rows.t_surf_row[row], rows.t_fin_row[row], ((w_in_row - w_out_row) * m_air_total).max(0.0), ((w_in_c - w_out_c) * m_air_total).max(0.0), props.rho, props.k, rows.delta_row[row]
            );
        }
        let area_row = if old_delta {
            geo.area_air() * n
        } else {
            geo.area_air()
        };
        let mut d = if ts_f >= crate::evap::air::T_FREEZE {
            // EVAP uses the exponent 0.333 (single precision), not 1/3 —
            // the argument is ~1e-14, so the film is 1 % thicker (case 145:
            // δ 3.8451e-5 as EVAP, 3.8059e-5 with 1/3). `FILM_THIRD=1` = 1/3.
            let e = if crate::knob_set!("FILM_THIRD") { 1.0 / 3.0 } else { f32c(0.333) };
            f32c(1.082)
                * ((m_cond / (area_row / geo.pt)) * props.mu / (props.rho * props.rho * f32c(9.81)))
                    .powf(e)
        } else {
            m_cond * 600.0 / (area_row * props.rho * n)
        };
        let dmax = 0.4 * (geo.fin_pitch - geo.fin_thick);
        if d >= dmax {
            d = 0.8 * dmax;
        }
        rows.delta_row[row] = if d.is_finite() { d.max(0.0) } else { 0.0 };
        if let Ok(v) = crate::knob_var!("DELTA_OVERRIDE") {
            let v: Vec<f64> = v.split(',').filter_map(|x| x.parse().ok()).collect();
            if row < v.len() {
                rows.delta_row[row] = v[row];
            }
        }
        rows.k_film_row[row] = if rows.delta_row[row] > 1.0e-12 {
            (props.k / rows.delta_row[row]).max(0.0)
        } else {
            1.0e30
        };

        if f_exact {
            // f = (W_in − W_s(T_surf))·h_fg / (0.85·cp·(T_in − T_surf)) with the
            // group states (EVAP); 0 if W_in < W_out.
            let cp_t = air_props(AirMode::FromW, t_out_g, air_in.p_kpa, 0.0, w_in_g).cp;
            let ws = w_from_rh(ts_f, 1.0, air_in.p_kpa);
            if let Some(v) = crate::knob_var!("F_OVERRIDE").ok().map(|v| v.split(',').filter_map(|x| x.parse::<f64>().ok()).collect::<Vec<f64>>()) {
                if row < v.len() {
                    rows.f_row[row] = v[row];
                }
            }
            if !crate::knob_set!("F_OVERRIDE") { rows.f_row[row] = if ws <= w_in_g && w_in_g >= w_out_g && t_in_g > ts_f {
                ((w_in_g - ws) * props.h_fg / (0.85 * cp_t * (t_in_g - ts_f))).clamp(0.0, 5.0)
            } else {
                0.0
            }; }
        }
        // A row with no wet factor keeps no film: in every EVAP row state
        // f = 0 comes with δ = 0. The
        // condensate rate (W_in − W_out)·ṁ can still be ~1e-7 kg/s when the
        // row barely changes the humidity, and the cube root of the Nusselt
        // film turns it into a real film (DOE 90, row 4, pass 3: δ 3.5e-5,
        // conductance 2.2 instead of none, Q of the row −1.7 % at the next
        // pass). `FILM_WITHOUT_F=1` keeps that film.
        if f_exact && rows.f_row[row] <= 0.0 && !crate::knob_set!("FILM_WITHOUT_F") {
            rows.delta_row[row] = 0.0;
            rows.k_film_row[row] = 1.0e30;
        }
        if crate::knob_set!("AIR_DUMP") {
            eprintln!("FROW {pass} {row} ts_raw={:.4} tw_raw={:.4} film={:.5} delta={:.4e} f={:.6} ts_rel={:.4} tw_rel={:.4} grp_t={:.4} grp_w={:.6} t_in_g={t_in_g:.4} w_in_g={w_in_g:.6}", rows.t_surf_row[row], rows.t_wall_row[row], rows.k_film_row[row], rows.delta_row[row], rows.f_row[row], rows.ts_rel[row], rows.tw_rel[row], rows.grp_t_out[row], rows.grp_w_out[row]);
        }
        if f_group_mode {
            // NUP group chain: the inlet of group g is the
            // outlet of group g-1; group 0 receives ambient air.
            let t_in_g = if row == 0 { air_in.t } else { rows.group_t[row - 1] };
            let w_in_g = if row == 0 { w_in } else { rows.group_w[row - 1] };
            let t_out = rows.group_t[row];
            let ts = if crate::knob_set!("F_GROUP_FIN") {
                rows.group_tf[row]
            } else {
                rows.group_ts[row]
            };
            let cp_t = air_props(AirMode::FromW, t_out, air_in.p_kpa, 0.0, w_in_g).cp;
            let ws = w_from_rh(ts, 1.0, air_in.p_kpa);
            let hfg = water_props(ts, rows.group_tf[row], 0.0, w_in_g).h_fg;
            rows.f_group[row] = if ws < w_in_g && t_in_g > ts {
                ((w_in_g - ws) * hfg / (0.85 * cp_t * (t_in_g - ts))).clamp(0.0, 5.0)
            } else {
                0.0
            };
        }
        rows.air_rows[row] = AirRow {
            t_in: t_in_row,
            t_out: t_disp,
            w_in: w_in_row,
            w_out: w_disp,
            q: sums.q_row[row],
            q_sensible: sums.qs_row[row],
            q_latent: sums.ql_row[row],
            delta: rows.delta_row[row],
            wet: rows.f_row[row],
            frost: rows.delta_row[row] > 0.0 && ts_f < crate::evap::air::T_FREEZE,
        };
        if crate::knob_set!("ROW_DUMP") {
            eprintln!(
                "ROW {row} t_in={:.3} t_out_arith={:.3} t_disp={:.3} n_sh={} w_in={:.6} w_out={:.6}",
                t_in_row - 273.15,
                t_out_row - 273.15,
                t_disp - 273.15,
                n_sh,
                w_in_row,
                w_disp
            );
        }
    }
}

fn evaluate_flows(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    _m_ref: f64,
    n_sections: usize,
    x_inlet: f64,
    m_circuit: &[f64],
) -> Result<CoilResult, String> {
    if n_sections == 0 {
        return Err("n_sections must be ≥ 1".into());
    }
    if geo.tube_type != 1 && geo.tube_type != 2 && geo.tube_type != 3 {
        return Err(format!(
            "unknown tube type {} (types 1, 2 and 3 available)",
            geo.tube_type
        ));
    }
    if geo.tube_type == 3 && (geo.microfin_height <= 0.0 || geo.microfin_angle <= 0.0) {
        return Err(
            "tube type 3: microfin parameters missing from the .DAT \
             (height / angle)"
                .into(),
        );
    }
    let circuits = if geo.circuits.is_empty() {
        coil1_circuits()
    } else {
        geo.circuits.clone()
    };
    if circuits
        .iter()
        .flatten()
        .any(|&t| t == 0 || t > geo.n_tubes())
    {
        return Err("circuit: tube number outside the coil".into());
    }
    let nr = geo.n_rows;
    let nt = geo.n_tubes();
    let ntr = geo.n_tubes_row;
    let n_circ = circuits.len();
    if m_circuit.len() != n_circ {
        return Err("m_circuit: inconsistent number of circuits".into());
    }
    // Circuit flows: EVAP updates them on every pass.
    let m_ref_total: f64 = m_circuit.iter().sum();
    let pass_flows = !crate::knob_set!("BAL_OUTER")
        && !crate::knob_set!("FLOWS")
        && !FIXED_FLOWS.with(|c| c.get());
    let mut m_circuit: Vec<f64> = m_circuit.to_vec();
    // Flows of the last pass (the ones `p_out_circ` was computed with; the
    // rebalance that may follow only feeds the next pass).
    let mut m_circuit_last = m_circuit.clone();
    // Flow averaging state of the pass loop (reset at every call, as
    // in EVAP).
    let mut flow_avg_n = 0usize;
    let mut flow_avg_mean: Vec<f64> = Vec::new();
    let mut flow_saved_18: Option<Vec<f64>> = None;
    let frac = 1.0 / n_sections as f64;
    // EVAP air mass flow: 1.3330911 kg/s for 4000 m³/h, i.e. 1.1997820 kg/m³
    // (SI.RES shows 66.4 m³/min "standard" for 66.67 entered). The former
    // 1.204 compensated the bias due to the sign of p_out_est, the q_lat loop
    // and the number of passes.
    let m_air_total = airflow_m3h / 3600.0 * crate::knob_var!("RHO_AIR").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(1.199_782_02);

    // EVAP distributes the air flow per tube: tube 1 receives
    // the excess height. Each row sees the whole air flow, so the
    // normalization is done over the tubes of the row. For uniform rows,
    // the historical sum over the first row is preserved exactly.
    // The air flow is distributed by **column**: each tube receives
    // `m_total / n_columns`, including in a shorter row. Columns
    // without a tube let the air pass (bypass), which is the case
    // for non-uniform rows.
    // Exact EVAP air network (face fractions, upstream tubes and
    // weights). OLD_AIR=1 reverts to the old per-column distribution with
    // a single upstream tube.
    let old_air = crate::knob_set!("OLD_AIR");
    let net = geo.air_network();
    let k_prof = geo.k_profile();
    let n_cols = geo.row_tubes.iter().copied().max().unwrap_or(ntr);
    let k_row_sum: f64 = (1..=n_cols).map(|t| k_band_evap(geo, t)).sum();
    let mut m_air_tube: Vec<f64> = (1..=nt)
        .map(|t| {
            if old_air {
                m_air_total * k_band_evap(geo, t) / k_row_sum
            } else {
                m_air_total * net.frac[t]
            }
        })
        .collect();
    // Diagnostic: air fractions per tube.
    if crate::knob_set!("AIR_DUMP") {
        eprintln!(
            "AIR_FRAC {:?}",
            m_air_tube
                .iter()
                .map(|m| m / m_air_total)
                .collect::<Vec<_>>()
        );
    }
    if let Ok(path) = crate::knob_var!("AIR_FRAC_FILE") {
        if let Ok(txt) = std::fs::read_to_string(&path) {
            let v: Vec<f64> = txt
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter_map(|x| x.parse::<f64>().ok())
                .collect();
            if v.len() == nt {
                for i in 0..nt {
                    m_air_tube[i] = m_air_total * v[i];
                }
            }
        }
    }

    let w_in = air_props(AirMode::FromRh, air_in.t, air_in.p_kpa, air_in.rh, 0.0).w;
    // Inlet refrigerant temperature: T of the (P_in, x_in) flash. Same as
    // the bubble point for a pure fluid; with a glide EVAP takes the inlet
    // state (DOE 145, R404A: initial tube air 293.167 K = this T, against
    // 293.153 K with the bubble point). `INIT_T_BUBBLE=1` restores it.
    let sat0 = if crate::knob_set!("INIT_T_BUBBLE") {
        table
            .sat_at_p(p_in, true)
            .map_err(|e| format!("SAT_P(init): {}", e.0))?
            .t
    } else {
        table
            .pq_flash(p_in, x_inlet, table.pc)
            .map_err(|e| format!("PQFLSH(init): {}", e.0))?
            .t
    };
    if crate::knob_set!("SEC_IN_TRACE") {
        eprintln!("INIT p_in={p_in:.4} x_in={x_inlet:.5} sat0={sat0:.4} t_air={:.4}", air_in.t);
    }

    // Pre-pass air initialization:
    // linear profile over (n_rows + 1) steps between the inlet air and
    // saturation at the inlet refrigerant temperature. All tubes
    // of a row have the same initial state.
    // Measured on 5 EVAP cases (1 to 3 rows, air state at the first section):
    // step = 0.75·(T_air − T_sat,in)/n_rows, i.e. n_rows·4/3 steps (= n_rows + 1 for 3 rows only).
    let n_steps = if crate::knob_set!("INIT_NP1") { (nr + 1) as f64 } else { nr as f64 * 4.0 / 3.0 };
    let w_target = w_from_rh(sat0, 1.0, air_in.p_kpa);
    let dt_row = ((air_in.t - sat0) / n_steps).max(0.0);
    let dw_row = ((w_in - w_target) / n_steps).max(0.0);

    // Air states per tube. `prev_*` is the output of the previous pass;
    // it is initialized with the pre-pass profile (row outlet).
    let mut air_in_t = vec![air_in.t; nt];
    let mut air_in_w = vec![w_in; nt];
    let mut air_out_t = vec![air_in.t; nt];
    let mut air_out_w = vec![w_in; nt];
    let mut air_prev_t = vec![air_in.t; nt];
    let mut air_prev_w = vec![w_in; nt];
    // EVAP air initialization: after the initialization block, all tubes have
    // T = T_air − (T_air − T_sat_in)/n_rows (and W = W_air − ΔW), i.e.
    // a flat profile shifted by one step. The old profile (row + 1) artificially
    // cooled rows 1 and 2 and caused some cold points to switch to another fixed
    // point (two-phase row 1 instead of superheated). `INIT_LEGACY=1` restores
    // the old profile.
    let init_legacy = !crate::knob_set!("INIT_FLAT");
    for i in 0..nt {
        let row = geo.row_of(i + 1) as f64;
        let off = if init_legacy { row + 1.0 } else { 1.0 };
        air_prev_t[i] = air_in.t - off * dt_row;
        air_prev_w[i] = w_in - off * dw_row;
    }
    // Tube inlets of the initial profile: row r receives T_air − r·ΔT.
    // EVAP uses them as they are at the first pass and only mixes the
    // upstream outlets at the end of each pass: mixing two identical
    // initial outlets at 101.325 kPa can fall into the supersaturated
    // branch and heat the air (DOE 145: 293.449 K instead of 293.167 K).
    // `AIR_PASS0_MIX=1` restores the mixing at pass 0.
    let pass0_profile = !crate::knob_set!("AIR_PASS0_MIX");
    for i in 0..nt {
        let row = geo.row_of(i + 1) as f64;
        air_in_t[i] = air_in.t - row * dt_row;
        air_in_w[i] = w_in - row * dw_row;
    }
    // Resume the air state from the previous call (EVAP does not reset
    // it between two coil evaluations of the same solver).
    let (air_state_on, stored_air) =
        AIR_STATE.with(|s| (s.borrow().0, s.borrow().1.clone()));
    let mut pass0_profile = pass0_profile;
    if let Some(st) = stored_air {
        if st.len() == nt {
            pass0_profile = false;
            for i in 0..nt {
                air_prev_t[i] = st[i].0;
                air_prev_w[i] = st[i].1;
            }
        }
    }
    // Inlet actually used at the previous pass.
    let mut air_used_prev_t = vec![air_in.t; nt];
    let mut air_used_prev_w = vec![w_in; nt];
    // Tracking of tubes already computed in the current pass (Gauss-Seidel
    // as in EVAP: the air state is updated immediately).
    let mut computed = vec![false; nt];
    let mut tube_air = vec![TubeAir::default(); nt];

    // Per-row state (post-processing, group states).
    let mut rows = RowState::new(nr, air_in.t, w_in, sat0);
    let old_tsurf = crate::knob_set!("OLD_TSURF");
    // Wet factor per tube, used in h·(1+f).
    let mut f_tube = vec![0.0f64; nt];
    // Row of the last evaluated tube: its δ is used
    // to compute the frost air velocity for all rows.
    let mut last_row_eval = 0usize;
    // ΔP of each tube at the previous pass: used to
    // estimate the section outlet pressure.
    let mut dp_tube_prev = vec![0.0f64; nt];

    let mut tubes = vec![(0.0, 0.0, 0.0, 0.0, 0.0, 0.0); nt];
    // Outlet enthalpy of each tube (J/kg), for the header mixing:
    // EVAP reports the mixed state, not the last tube of the
    // first circuit.
    let mut h_out_tube = vec![0.0f64; nt];
    // Outlet pressure of each circuit, after the last tube and the
    // outlet header (not the inlet pressure of the last tube).
    let mut p_out_circ = vec![f64::INFINITY; n_circ];
    let mut q_total = 0.0;
    let mut q_sensible = 0.0;
    let mut q_latent = 0.0;
    // Effective h_fg of the last evaluated tube (used for the global latent heat).
    let mut last_hfg = 2501.0f64;
    let (mut dp_fric, mut dp_acc, mut dp_bend, mut dp_col) = (0.0, 0.0, 0.0, 0.0);
    // Diagnostic: NO_EARLY_STOP=1 forces all 20 passes like the EVAP
    // loop. Note: EVAP reaches its fixed point in
    // ~6 passes on cold cases (stronger relaxation), so forcing 20
    // passes is not equivalent — over the 310-point sweep, stopping on
    // convergence remains better (MAPE 0.088 % vs 0.242 %).
    let no_early_stop = crate::knob_set!("NO_EARLY_STOP");

    let coll_k: f64 = crate::knob_var!("COLLK")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.0);
    let parallel = crate::knob_set!("PARALLEL");
    let f_row_mode = crate::knob_set!("F_ROW");
    let f_fin = crate::knob_set!("F_FIN");
    let f_group_mode =
        crate::knob_set!("F_GROUP") || GROUP_MODE.with(|c| c.get());
    // EVAP stopping criterion: X = mean outlet enthalpy,
    // ΔX = X(previous pass) − X(current pass).
    let mut stop = StopCriterion::new(crate::knob_set!("STOP_N"));
    // Latent temperature rise from the previous pass, per tube.
    let mut dt_lat_state = vec![0.0f64; nt];
    if FLOW_STATE.with(|st| st.borrow().0) && crate::knob_set!("ROW_CARRY") {
        ROW_STATE.with(|st| {
            if let Some(r) = &*st.borrow() {
                if r.f_row.len() == nr {
                    rows.f_row.clone_from(&r.f_row);
                    rows.delta_row.clone_from(&r.delta_row);
                    rows.k_film_row.clone_from(&r.k_film_row);
                }
                if r.dt_lat.len() == nt && !crate::knob_set!("NO_TUBE_CARRY") {
                    dt_lat_state.clone_from(&r.dt_lat);
                    dp_tube_prev.clone_from(&r.dp_tube);
                }
            }
        });
    }
    // Exact EVAP group states for f (see `RowState::rows.grp_t_out`);
    // `F_OLD=1` reverts to the average of the tube f values.
    let f_exact = !crate::knob_set!("F_OLD") && !crate::knob_set!("F_GROUP");
    let mix_rows = crate::knob_set!("MIX_ROWS");
    let trace_tube = crate::knob_set!("CORE_TUBE");

    COIL_CONVERGED.with(|c| c.set(false));
    for pass in 0..n_pass_max() {
        computed.fill(false);
        q_total = 0.0;
        q_sensible = 0.0;
        q_latent = 0.0;
        dp_fric = 0.0;
        dp_acc = 0.0;
        dp_bend = 0.0;
        dp_col = 0.0;

        let mut sums = PassSums::new(nr);

        let eval_segments = eval_segments(geo, &circuits, &m_circuit);
        // Outlet state of the split nodes, indexed by tube.
        let mut split_states: Vec<Option<(f64, f64, f64)>> = vec![None; nt + 1];

        for seg in &eval_segments {
            let m_circ = seg.flow;
            let mut p;
            let mut h;
            let mut x;
            if let Some(parent) = seg.parent {
                let (pp, hh, xx) = split_states[parent]
                    .ok_or_else(|| format!("segment: split {parent} not evaluated"))?;
                p = pp;
                h = hh;
                x = xx;
                let first = *seg
                    .tubes
                    .first()
                    .ok_or_else(|| "empty segment".to_string())?;
                // Connection from the split node to the first tube of the
                // branch, at the branch flow rate.
                let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                let t_bend = if x > 1.0e-5 && x < 0.99999 {
                    table
                        .pq_flash(p, x.clamp(1.0e-4, 0.9999), table.pc)
                        .map_err(|e| format!("PQFLSH(branch bend): {}", e.0))?
                        .t
                } else {
                    table
                        .sat_at_p(p, true)
                        .map_err(|e| format!("SAT_P(branch bend): {}", e.0))?
                        .t
                };
                // No bend at the split node: EVAP applies one bend after
                // every tube, the split tube included (at the trunk flow),
                // and none at the start of each branch (EVAP1n with a
                // 7-tube trunk: 48 bends for 48 tubes). The extra bend cost
                // 0.33 kPa of outlet pressure on EVAP1n. `SPLIT_BEND=1`
                // restores it (smooth bend type).
                let db = if crate::knob_set!("SPLIT_BEND") {
                    crate::evap::refrig::bend_dp(table, p, t_bend, x, g, geo.d_in, geo.pt, h, 1)?
                        * geo.dp_ref_mult
                } else {
                    0.0
                };
                dp_bend += db;
                p -= db;
                let link = if crate::knob_set!("NO_LINK") {
                    0.0
                } else {
                    geo.link_length(parent, first)
                };
                if link > 0.0 {
                    let dp_link = if x < 0.99999 {
                        crate::evap::refrig::msh_dp(
                            table,
                            p,
                            t_bend,
                            x.clamp(1.0e-4, 0.9999),
                            x.clamp(1.0e-4, 0.9999),
                            g,
                            geo.d_in,
                            link,
                            geo.tube_type,
                        )?
                    } else {
                        crate::evap::refrig::single_phase_dp_blasius(
                            table, p, h, m_circ, geo.d_in, link,
                        )?
                    };
                    dp_col += dp_link;
                    p -= dp_link;
                }
            } else {
                h = {
                    let sat = table
                        .sat_at_p(p_in, true)
                        .map_err(|e| format!("SAT_P: {}", e.0))?;
                    // Mass inlet quality (EVAP): for a mixture, ≠ the table's molar quality.
                    // EVAP takes h from the (P, mass quality) flash
                    // (R404A, 960.55 kPa, x 0.138 → 93.380622 kJ/kg; the
                    // fixed point of `h_from_mass_x` gives 93.4390).
                    if crate::knob_set!("MOLE_X") {
                        sat.h + x_inlet * (table.sat_at_p(p_in, false).map_err(|e| e.0)?.h - sat.h)
                    } else if crate::knob_set!("H_IN_MASS_X") {
                        table.h_from_mass_x(p_in, x_inlet).ok_or("h(x) inlet")?
                    } else {
                        table.pq_flash(p_in, x_inlet, table.pc).map_err(|e| format!("PQFLSH(inlet): {}", e.0))?.h
                    }
                };
                x = x_inlet;
                p = p_in;

                // Header/distributor inlet (disabled by default).
                {
                    let sat = table
                        .sat_at_p(p_in, true)
                        .map_err(|e| format!("SAT_P(header): {}", e.0))?;
                    let rho_h = table.mm / ((1.0 - x) * sat.vl + x * sat.vv);
                    let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                    let dc = 0.5 * coll_k * g * g / (2.0 * rho_h) / 1000.0 * geo.dp_ref_mult;
                    dp_col += dc;
                    p -= dc;
                }
            }

            for (ci, &tube) in seg.tubes.iter().enumerate() {
                let row = geo.row_of(tube);
                let i = tube - 1;
                sums.n_row[row] += 1;

                // Incoming air. Two distinct stages in EVAP:
                // 1) end of pass: linear ramp
                //    alpha = (iter−1)·0.047333 between the current inlet and
                //    the upstream tube outlet of the previous pass;
                // 2) within the pass, from iteration 16, the inlet
                //    actually used is damped with the inlet used at the
                //    previous pass (weight (iter−15)/(iter−14)).
                let up = geo.upstream(tube, parallel);
                let air_net = crate::knob_set!("AIR_NET");
                let air_gs = crate::knob_set!("AIR_GS");
                let (up1, up2, w1, w2) = if !old_air {
                    (net.p1[tube], net.p2[tube], net.w1[tube], net.w2[tube])
                } else if air_net {
                    air_parents(geo, tube)
                } else {
                    (up, 0, 1.0, 0.0)
                };
                let iter = pass as f64 + 1.0;
                // EVAP end-of-pass ramp:
                // alpha = (iter−1)·0.0473333. With the pre-pass air
                // initialization, this is the default schedule.
                // RELAX_LEGACY=1 restores the old ramp
                // (iter−15)/(iter−14) for comparison.
                let alpha_end = if let Ok(a) = crate::knob_var!("RELAX_ALPHA") {
                    a.parse::<f64>().unwrap_or(0.0).clamp(0.0, 1.0)
                } else if crate::knob_set!("RELAX_LEGACY") {
                    let iter = pass as f64 + 1.0;
                    if iter < 16.0 {
                        0.0
                    } else {
                        (iter - 15.0) / (iter - 14.0)
                    }
                } else if crate::knob_set!("ALPHA_NOSHIFT") {
                    ((pass as f64) * 0.047_333_333).clamp(0.0, 1.0)
                } else {
                    // The ramp is applied at the end of pass `iter`
                    // (1-based) to build the inlets of the next pass, so
                    // pass index `pass` sees (pass−1)·0.0473: pass 1 uses
                    // the upstream outlets unrelaxed (case 145, tube 33:
                    // EVAP 307.23 K / 0.015620).
                    // `ALPHA_NOSHIFT`: old schedule pass·0.0473.
                    (((pass as f64) - 1.0).max(0.0) * 0.047_333_333).clamp(0.0, 1.0)
                };
                let (t_up, w_up) = if up1 == 0 && up2 == 0 {
                    (air_in.t, w_in)
                } else if mix_rows && row > 0 {
                    let lo = geo.row_start(row - 1);
                    let hi = lo + geo.row_tubes[row - 1];
                    let n = (hi - lo) as f64;
                    (
                        air_prev_t[lo..hi].iter().sum::<f64>() / n,
                        air_prev_w[lo..hi].iter().sum::<f64>() / n,
                    )
                } else if up2 != 0 && !old_air {
                    // Mixing of the upstream outlets weighted by
                    // the flows w·m_total·frac.
                    // EVAP passes 101.325 kPa here, not the
                    // air pressure from the `.opc`.
                    let mx = mix_air(
                        101.325,
                        w1 * m_air_total * net.frac[up1],
                        air_prev_t[up1 - 1],
                        air_prev_w[up1 - 1],
                        w2 * m_air_total * net.frac[up2],
                        air_prev_t[up2 - 1],
                        air_prev_w[up2 - 1],
                    );
                    (mx.t, mx.w)
                } else if up2 != 0 {
                    let (t1, ww1) = if air_gs && computed[up1 - 1] {
                        (air_out_t[up1 - 1], air_out_w[up1 - 1])
                    } else {
                        (air_prev_t[up1 - 1], air_prev_w[up1 - 1])
                    };
                    let (t2, ww2) = if air_gs && computed[up2 - 1] {
                        (air_out_t[up2 - 1], air_out_w[up2 - 1])
                    } else {
                        (air_prev_t[up2 - 1], air_prev_w[up2 - 1])
                    };
                    (w1 * t1 + w2 * t2, w1 * ww1 + w2 * ww2)
                } else if air_gs && computed[up1 - 1] {
                    (air_out_t[up1 - 1], air_out_w[up1 - 1])
                } else {
                    (air_prev_t[up1 - 1], air_prev_w[up1 - 1])
                };
                // The first row receives ambient air: EVAP does not relax it
                // with its previous value (0).
                let (t_end, w_end) = if up1 == 0 && up2 == 0 {
                    (air_in.t, w_in)
                } else if pass == 0 && pass0_profile {
                    (air_in_t[i], air_in_w[i])
                } else {
                    (
                        alpha_end * air_in_t[i] + (1.0 - alpha_end) * t_up,
                        alpha_end * air_in_w[i] + (1.0 - alpha_end) * w_up,
                    )
                };
                air_in_t[i] = t_end;
                air_in_w[i] = w_end;
                let (t_air, w_air) = if iter >= 16.0 && !crate::knob_set!("WITHIN_OFF") {
                    // From the 16th pass,
                    // the inlet used is damped with that of the
                    // previous pass, weight (iter−15)/(iter−14).
                    let a = (iter - 15.0) / (iter - 14.0);
                    (
                        (1.0 - a) * t_end + a * air_used_prev_t[i],
                        (1.0 - a) * w_end + a * air_used_prev_w[i],
                    )
                } else {
                    (t_end, w_end)
                };
                air_used_prev_t[i] = t_air;
                air_used_prev_w[i] = w_air;

                // Air properties at (T_in + T_out)/2, as in EVAP.
                let t_prop = 0.5 * (t_air + air_prev_t[i]);
                let w_prop = 0.5 * (w_air + air_prev_w[i]);
                let ap = air_props(AirMode::FromW, t_prop, air_in.p_kpa, 0.0, w_prop);

                let t_in = table
                    .ph_flash(p, h, table.pc)
                    .map_err(|e| format!("PHFLSH: {}", e.0))?
                    .t;
                let x_in = x;
                let p_tube = p;
                // Specific volume at the tube inlet (flash at the tube
                // inlet state, fixed once per tube).
                let v_tube_in = {
                    let f0 = table
                        .ph_flash(p, h, table.pc)
                        .map_err(|e| format!("PHFLSH(accel in): {}", e.0))?;
                    let q0 = f0.q.clamp(0.0, 1.0);
                    // Per-phase molar masses (mixtures).
                    let (ml0, mv0) = if crate::knob_set!("ACCEL_BULK_MM") { (table.mm, table.mm) } else { table.phase_mm(&f0.xl, &f0.xv) };
                    (1.0 - q0) * f0.vl / ml0 + q0 * f0.vv / mv0
                };
                let dpf0 = dp_fric;
                let dpa0 = dp_acc;
                let dpb0 = dp_bend;
                let h_tube_in_kj = h / table.mm;
                let old_2ph = crate::knob_set!("OLD_2PH");

                let k_band = if old_air {
                    k_band_evap(geo, tube)
                } else if crate::knob_set!("K_FRAC") {
                    net.k_band(tube, geo.pt)
                } else {
                    k_prof[tube]
                };
                // EVAP computes the fin efficiency with the **wet**
                // coefficient h·(1+f), then applies the fin area at that
                // same coefficient.
                let f_use = if f_group_mode {
                    rows.f_group[row]
                } else if f_exact || f_row_mode {
                    rows.f_row[row]
                } else {
                    f_tube[i]
                };
                let AirHtc { wang, tf_eff, eta, h_eff } =
                    tube_air_htc(geo, tube, k_band, m_air_tube[i], &ap, rows.delta_row[row], f_use, old_air)?;

                let mut q_tube = 0.0;
                let mut ua4_sum = 0.0;
                let mut ua2_sum = 0.0;
                let mut last_href = 0.0;
                let mut last_ua = 0.0;
                // Row film computed at the previous pass, set before each
                // section. OLD_FILM=1
                // reverts to the constant observed on the hot case.
                let film_now = if crate::knob_set!("OLD_FILM") {
                    h_film()
                } else {
                    rows.k_film_row[row]
                };
                // T_air is fixed once per tube and each section receives
                // ṁ_air·frac. SEC_FLOW=1 tests the "full air flow
                // in each section, T_air updated" scheme.
                let sec_flow = crate::knob_set!("SEC_FLOW");
                let mut t_air_sec = t_air;
                for _s in 0..n_sections {
                    let air = AirSection {
                        t: if sec_flow { t_air_sec } else { t_air },
                        m_dot: if sec_flow {
                            m_air_tube[i]
                        } else {
                            m_air_tube[i] * frac
                        },
                        cp: ap.cp,
                        h: h_eff,
                        area: geo.area_air() * frac,
                    };
                    let sg = SectionGeom {
                        area_ref: geo.area_ref() * frac,
                        area_wall: geo.area_wall() * frac,
                        h_wall: geo.h_wall(),
                        length: geo.length * frac,
                        d: geo.d_in,
                        tube_type: geo.tube_type,
                        mf_height: geo.microfin_height,
                        mf_angle: geo.microfin_angle,
                        h_ref_mult: geo.h_ref_mult,
                        htc: geo.htc,
                        frac,
                        h_film: film_now,
                    };
                    let h_kj = h / table.mm;
                    let f_sec = table
                        .ph_flash(p, h, table.pc)
                        .map_err(|e| format!("PHFLSH: {}", e.0))?;
                    let t_sec = f_sec.t;
                    // EVAP re-flashes (P, h) at each section inlet and uses
                    // that quality, not the outlet quality of the previous
                    // section (computed at another pressure): 0.80060
                    // against 0.79948 at the inlet of a propane tube, which
                    // put the section on the wrong side of x = 0.8. A
                    // superheated state stays so.
                    // `X_CARRY=1` restores the carried quality.
                    if x < 0.999 && f_sec.q.is_finite() && !crate::knob_set!("X_CARRY") {
                        x = f_sec.q.clamp(0.0, 1.0);
                    }
                    // EVAP regime thresholds: liquid x < 1e-5,
                    // two-phase 1e-5 ≤ x < 0,999, superheat x ≥ 0.999.
                    let r = if x >= 0.999 {
                        let p_v = if crate::knob_set!("SUPERHEAT_PV_IN") { p } else { p + dp_tube_prev[i] / n_sections as f64 };
                        crate::evap::section::superheated_pv(table, p, p_v, h_kj, t_sec, x, m_circ, &air, &sg, film_now)?
                    } else if x < 1.0e-5 {
                        single_phase(table, p, h_kj, m_circ, &air, &sg, false)?
                    } else if old_2ph {
                        two_phase(table, p, h_kj, x, m_circ, &air, &sg)?
                    } else {
                        // Two-phase section on the section fraction, then
                        // superheated section on the remainder if the vapour saturates
                        // before the end of the section.
                        let tube_geom = SectionGeom {
                            area_ref: geo.area_ref(),
                            area_wall: geo.area_wall(),
                            length: geo.length,
                            frac: 1.0,
                            ..sg
                        };
                        let inp = EvapSectionIn {
                            p_in: p,
                            // EVAP passes `P_section + ΔP_tube(previous pass)/N`,
                            // with the signed variation P_out − P_in, hence
                            // negative. The port
                            // stores the positive loss: it is subtracted.
                            p_out_est: p + dp_tube_prev[i] / n_sections as f64,
                            h_in: h_kj,
                            t_in: t_sec,
                            x_in: x,
                            mdot: m_circ,
                            t_air: air.t,
                            cp_air: ap.cp,
                            m_air: m_air_tube[i],
                            h_air: h_eff,
                            a_air: geo.area_air(),
                            frac,
                            dp_mult: 1.0,
                        };
                        if crate::knob_set!("SEC_IN_TRACE") {
                            eprintln!(
                                "SECIN p{pass} tube{tube} x={x:.5} tair={:.5} cp={:.6} mair={:.6} hair={:.6} film={:.4e} p={p:.3} m={m_circ:.6}",
                                air.t, ap.cp, m_air_tube[i], h_eff, tube_geom.h_film
                            );
                        }
                        let o = two_phase_evap(table, &inp, &tube_geom)?;
                        if crate::knob_set!("SEC_IN_TRACE") {
                            eprintln!(
                                "SECIO p{pass} tube{tube} pin={:.6} pest={:.6} hin={:.6} tin={:.6} xin={:.6} frac={frac:.4} -> q={:.6} hout={:.6} x={:.6} dp={:.6} used={:.4}",
                                inp.p_in, inp.p_out_est, inp.h_in, inp.t_in, inp.x_in, o.r.q, o.r.h_out, o.r.x_out, o.r.dp, o.frac_used
                            );
                        }
                        let mut r = o.r;
                        let rem = frac - o.frac_used;
                        if rem >= 0.001 {
                            let air_r = AirSection {
                                m_dot: m_air_tube[i] * rem,
                                area: geo.area_air() * rem,
                                ..air
                            };
                            let sg_r = SectionGeom {
                                area_ref: geo.area_ref() * rem,
                                area_wall: geo.area_wall() * rem,
                                length: geo.length * rem,
                                frac: rem,
                                ..sg
                            };
                            let rs = superheated(
                                table,
                                p - r.dp,
                                r.h_out,
                                o.t_out,
                                1.0,
                                m_circ,
                                &air_r,
                                &sg_r,
                                film_now,
                            )?;
                            r.q += rs.q;
                            r.h_out = rs.h_out;
                            r.x_out = rs.x_out;
                            r.dp += rs.dp;
                            r.ua += rs.ua;
                            r.ua4 += rs.ua4;
                            r.ua2 += rs.ua2;
                        }
                        r
                    };

                    // After each section: EVAP takes the
                    // TUBE INLET volume (not the section one) and
                    // the outlet state flashed at the pressure after friction,
                    // then subtracts G²(v_out − v_tube): the terms
                    // accumulate over the sections. No Δp multiplier
                    // on this term. OLD_ACCEL=1: old per-section calculation.
                    let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                    let dpa = if crate::knob_set!("OLD_ACCEL") {
                        let f_in = table
                            .ph_flash(p, h, table.pc)
                            .map_err(|e| format!("PHFLSH(accel): {}", e.0))?;
                        let (mli, mvi) = (table.mm, table.mm);
                        let v_in = (1.0 - f_in.q) * f_in.vl / mli + f_in.q * f_in.vv / mvi;
                        let f_out = table
                            .ph_flash(p, r.h_out * table.mm, table.pc)
                            .map_err(|e| format!("PHFLSH(accel out): {}", e.0))?;
                        ({ let (mlo, mvo) = (table.mm, table.mm); accel_dp(g, mlo, mvo, x, r.x_out, f_out.vl, f_out.vv, v_in) })
                            * geo.dp_ref_mult
                    } else {
                        let p_fric = p - r.dp * geo.dp_ref_mult;
                        let f_out = table
                            .ph_flash(p_fric, r.h_out * table.mm, table.pc)
                            .map_err(|e| format!("PHFLSH(accel out, p={p_fric:.2}, h={:.3}): {}", r.h_out, e.0))?;
                        let (mlo, mvo) = if crate::knob_set!("ACCEL_BULK_MM") { (table.mm, table.mm) } else { table.phase_mm(&f_out.xl, &f_out.xv) };
                        accel_dp(g, mlo, mvo, x, f_out.q, f_out.vl, f_out.vv, v_tube_in)
                    };

                    ua4_sum += r.ua4;
                    ua2_sum += r.ua2;
                    last_href = r.h_ref;
                    last_ua = r.ua;
                    if trace_tube
                        && crate::knob_var!("CORE_TUBE")
                            .map(|v| v == "all" || v.split(',').any(|x| x.trim().parse::<usize>().ok() == Some(tube)))
                            .unwrap_or(false)
                    {
                        eprintln!(
                            "SEC p{pass} t{tube} s{_s} x={x:.4} h_ref={:.4} q={:.4} ua={:.5} tref={:.2}",
                            r.h_ref,
                            r.q,
                            r.ua,
                            t_sec - 273.15
                        );
                    }
                    q_tube += r.q;
                    let dp_sec = r.dp * geo.dp_ref_mult;
                    let dpa_sec = dpa;
                    dp_fric += dp_sec;
                    dp_acc += dpa_sec;
                    p -= dp_sec + dpa_sec;
                    h = r.h_out * table.mm;
                    x = r.x_out;
                    if sec_flow {
                        t_air_sec -= r.q / (m_air_tube[i] * ap.cp);
                    }
                }

                dp_tube_prev[i] = p - p_tube;
                let p_pre_bend = p;
                // EVAP adds the return bend after each tube, including the
                // last one: the SI.RES outlet pressure (1107.3 kPa) is
                // lower than that of tube 1 (1110.5 kPa).
                {
                    let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                    // For grooved tubes, type 2 if the position of the
                    // tube counted from the circuit INLET is odd, 1
                    // otherwise. Counting toward the outlet gives the same
                    // parity only for circuits of odd length (a 20-tube
                    // circuit had every bend swapped).
                    // `BEND_FROM_OUTLET=1`: former rule.
                    let n_steps = if crate::knob_set!("BEND_FROM_OUTLET") {
                        seg.tubes.len() - ci
                    } else {
                        upstream_tubes(&eval_segments, seg) + ci + 1
                    };
                    let bend_type = if geo.tube_type == 2 && n_steps % 2 == 1 {
                        2
                    } else {
                        1
                    };
                    // Bend T: temperature of the two-phase mixture at quality x (as in EVAP: T(P, x)),
                    // not that of the saturated liquid (difference = glide for a mixture).
                    let t_bend = if x > 1.0e-5 && x < 0.99999 && !crate::knob_set!("BEND_TBUB") {
                        table
                            .pq_flash(p, x.clamp(1.0e-4, 0.9999), table.pc)
                            .map_err(|e| format!("PQFLSH(bend T): {}", e.0))?
                            .t
                    } else {
                        table
                            .sat_at_p(p, true)
                            .map_err(|e| format!("SAT_P(bend): {}", e.0))?
                            .t
                    };
                    let db =
                        crate::evap::refrig::bend_dp(
                            table, p, t_bend, x, g, geo.d_in, geo.pt, h, bend_type,
                        )?
                            * geo.dp_ref_mult;
                    dp_bend += db;
                    p -= db;
                    // The pressure estimate of the next pass (P + Δp_prev/N)
                    // uses the tube Δp measured after the
                    // bend: P after the bend − P_in of the tube (case 30:
                    // 8.09 kPa per tube with the bend, 7.28 without).
                    if !crate::knob_set!("DP_PREV_NO_BEND") {
                        dp_tube_prev[i] = p - p_tube;
                    }
                    if crate::knob_var!("DP_TRACE")
                        .ok()
                        .and_then(|v| v.parse::<usize>().ok())
                        == Some(tube)
                    {
                        eprintln!(
                            "dp pass {pass} tube {tube}: p_in={p_tube:.3} x {x_in:.4}->{x:.4} fric={:.4} acc={:.4} bend={db:.4} total={:.4}",
                            dp_fric - dpf0, dp_acc - dpa0, p_tube - p
                        );
                    }

                    // Connection length between the current tube
                    // and the next one in the circuit (zero for neighbouring
                    // columns, hence zero on Coil1).
                    // `NO_LINK`: zero-length connections ("2,5-row" coil
                    // modelled by a short row).
                    if let Some(&next_tube) = seg.tubes.get(ci + 1) {
                        let link = if crate::knob_set!("NO_LINK") {
                            0.0
                        } else {
                            geo.link_length(tube, next_tube)
                        };
                        if link > 0.0 {
                            let dp_link = if x < 0.99999 {
                                crate::evap::refrig::msh_dp(
                                    table,
                                    p,
                                    t_bend,
                                    x.clamp(1.0e-4, 0.9999),
                                    x.clamp(1.0e-4, 0.9999),
                                    g,
                                    geo.d_in,
                                    link,
                                    geo.tube_type,
                                )?
                            } else {
                                crate::evap::refrig::single_phase_dp_blasius(
                                    table, p, h, m_circ, geo.d_in, link,
                                )?
                            };
                            dp_col += dp_link;
                            p -= dp_link;
                        }
                    }
                }
                // The outlet temperature used for the tube surface is flashed
                // at the pressure after the bend, i.e. the inlet of the next
                // tube (case 145: 269.4996 K, 0.033 K below the pre-bend
                // value). `TOUT_PREBEND`: old value.
                let p_tout = if crate::knob_set!("TOUT_PREBEND") { p_pre_bend } else { p };
                let t_out = table
                    .ph_flash(p_tout, h, table.pc)
                    .map_err(|e| format!("PHFLSH(tube): {}", e.0))?
                    .t;
                let ta;
                let tw;
                let wa;
                let tb;
                let tf;
                let wet;
                let q_lat_tube;
                {
                    // Literal EVAP air/mass block: raw h_air, Colburn factor,
                    // frost radius and q_lat iteration.
                    let mk = match crate::knob_var!("MASSK").as_deref() {
                        Ok("A") => k_band,
                        _ => 1.0,
                    };
                    let j = crate::evap::fins::colburn_j(
                        geo.pt,
                        geo.d_out,
                        geo.fin_pitch,
                        geo.fin_thick,
                        geo.pl,
                        geo.length,
                        m_air_tube[i] / mk,
                        ap.mu,
                    );
                    let (a, b, c, d, ql, e, g, ql_raw) = crate::evap::coil_mass::air_block_literal(
                        geo,
                        q_tube,
                        t_in,
                        t_out,
                        t_air,
                        w_air,
                        m_air_tube[i],
                        ap.cp,
                        if crate::knob_var!("MASSK").as_deref() == Ok("B") { wang * k_band } else { wang },
                        j,
                        if tube == 1 { crate::knob_var!("META").ok().and_then(|v| v.parse().ok()).unwrap_or(eta) } else { eta },
                        ua4_sum,
                        ua2_sum,
                        air_in.p_kpa,
                        Some(dt_lat_state[i]),
                    );
                    dt_lat_state[i] = ql_raw / (m_air_tube[i] * ap.cp);
                    if crate::knob_set!("TSB_TRACE") {
                        eprintln!("TSB {pass} {tube} {c} {t_in} {t_out} {ua4_sum} {ua2_sum} {q_tube} {x_in} {x} {t_air} {w_air}");
                    }
                    ta = a;
                    tw = g;
                    wa = b;
                    tb = c;
                    tf = d;
                    wet = e;
                    q_lat_tube = ql;
                }
                if trace_tube && (crate::knob_var!("CORE_TUBE").map(|v| v == "all" || v.split(',').any(|x| x.trim().parse::<usize>().ok() == Some(tube))).unwrap_or(false) || tube == 66 || tube == 1 || tube == 31 || tube == 6) {
                    eprintln!(
                        "p{pass} t{tube} cp={:.5} q={q_tube:.4} ql={q_lat_tube:.4} m={:.5} wang={wang:.4} tf={:.4} eta={eta:.4} heff={h_eff:.4} href={last_href:.1} ua={last_ua:.4} tref={:.2}->{:.2} x={:.3}->{:.3} P={:.2} air={:.2}/{:.5} -> {:.2}/{:.5} tb={:.2} tf={:.2} wet={wet:.3} f={:.3}",
                        ap.cp,
                        m_air_tube[i],
                        tf_eff,
                        t_in - 273.15,
                        t_out - 273.15,
                        x_in,
                        x,
                        p,
                        t_air - 273.15,
                        w_air,
                        ta - 273.15,
                        wa,
                        tb - 273.15,
                        tf - 273.15,
                        rows.f_row[row]
                    );
                }
                air_out_t[i] = ta;
                air_out_w[i] = wa;
                if crate::knob_set!("AIR_DUMP") {
                    eprintln!("AIR {pass} {tube} {t_air} {w_air} {ta} {wa}");
                }
                computed[i] = true;
                last_row_eval = row;
                if f_group_mode && x_in < 0.999 {
                    let g = row;
                    rows.group_count[g] += 1.0;
                    rows.group_t[g] += (ta - rows.group_t[g]) / rows.group_count[g];
                    rows.group_w[g] += (wa - rows.group_w[g]) / rows.group_count[g];
                    rows.group_t_in[g] += (t_air - rows.group_t_in[g]) / rows.group_count[g];
                    rows.group_w_in[g] += (w_air - rows.group_w_in[g]) / rows.group_count[g];
                    rows.group_ts[g] += (tb - rows.group_ts[g]) / rows.group_count[g];
                    if wet > 0.5 {
                        rows.group_tf_count[g] += 1.0;
                        rows.group_tf[g] += (tf - rows.group_tf[g]) / rows.group_tf_count[g];
                    }
                }
                tube_air[i] = TubeAir {
                    t_air_in: t_air,
                    w_air_in: w_air,
                    t_air_out: ta,
                    w_air_out: wa,
                    t_surf: tb,
                    t_fin: tf,
                    wet,
                };

                // EVAP uses the **local** latent heat of the film
                // (`water_props(t_surf,t_fin,...).h_fg`, 2835 kJ/kg below
                // 0 °C) for q_lat. This is the value returned by the air/mass
                // block, not the 2501 constant of the dashboards.
                let q_lat = q_lat_tube.max(0.0);
                if crate::knob_set!("OLD_HFG") {
                    let dwm = m_air_tube[i] * (w_air - wa);
                    if dwm > 1.0e-12 && q_lat > 0.0 {
                        last_hfg = q_lat / dwm;
                    }
                } else {
                    // EVAP evaluates the water properties (h_fg) for every
                    // tube with air flow, dry or superheated included, at
                    // the tube surface temperature: the coil latent uses the
                    // h_fg of the last tube computed (case 148: 2498.6 kJ/kg
                    // at 274.58 K).
                    last_hfg = crate::evap::water::water_props(tb, tf, 0.0, w_air).h_fg;
                }
                if crate::knob_set!("HFG_TRACE") {
                    eprintln!("HFG {pass} {tube} {last_hfg} {tb} {tf} {wet} {x}");
                }
                let q_sens = q_tube - q_lat;
                sums.q_row[row] += q_tube;
                sums.qs_row[row] += q_sens;
                sums.ql_row[row] += q_lat;
                {
                    // EVAP: n ← n+1 for every tube; a two-phase tube
                    // (x < 0.99999 f32) updates the mean with weight 1/n.
                    let n_new = sums.run_n[row] + 1.0;
                    if crate::knob_set!("TSURF_TRACE") {
                        eprintln!("TSURF {pass} {} {tube} {tb} {tw} {x}", row + 1);
                    }
                    if x < f32c(0.99999) {
                        if sums.n_q[row] == 0 {
                            sums.run_ts[row] = tb;
                            sums.run_tw[row] = tw;
                        } else {
                            let a = 1.0 / n_new;
                            let b = sums.run_n[row] * a;
                            sums.run_ts[row] = sums.run_ts[row] * b + tb * a;
                            sums.run_tw[row] = b * sums.run_tw[row] + a * tw;
                        }
                    }
                    sums.run_n[row] = n_new;
                }
                if x < 0.99999 {
                    let wgt = if old_tsurf { 1.0 } else { m_air_tube[i] };
                    sums.sum_tb_q[row] += wgt * tb;
                    sums.sum_tw_q[row] += wgt * tw;
                    sums.sum_q[row] += wgt;
                    sums.n_q[row] += 1;
                }
                sums.sum_tb_wet[row] += tb * wet;
                sums.sum_tf_wet[row] += tf * wet;
                sums.sum_wet[row] += wet;
                q_total += q_tube;
                q_sensible += q_sens;
                q_latent += q_lat;

                if crate::knob_set!("TUBE_DUMP") {
                    eprintln!(
                        "TUBE {pass} {tube} {p_tube} {p} {x_in} {x} {} {} {q_tube} {} {} {}",
                        h_tube_in_kj,
                        h / table.mm,
                        dp_fric - dpf0,
                        dp_acc - dpa0,
                        dp_bend - dpb0
                    );
                }
                h_out_tube[i] = h;
                tubes[i] = (t_in, t_out, x_in, x, p_tube, q_tube);
            }

            if let Some(leaf) = seg.leaf {
                // Outlet header (only for a branch that
                // ends at an outlet); a split trunk does not have one.
                {
                    let rho_h = if x >= 0.9999 {
                        let sat = table
                            .sat_at_p(p, false)
                            .map_err(|e| format!("SAT_P(outlet header): {}", e.0))?;
                        table.mm / sat.vv
                    } else {
                        let f = table
                            .pq_flash(p, x.clamp(1.0e-4, 0.999), table.pc)
                            .map_err(|e| format!("PQFLSH(outlet header): {}", e.0))?;
                        table.mm / ((1.0 - x) * f.vl + x * f.vv)
                    };
                    let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                    let dc = 0.5 * coll_k * g * g / (2.0 * rho_h) / 1000.0 * geo.dp_ref_mult;
                    dp_col += dc;
                    p -= dc;
                }
                p_out_circ[leaf] = p;
            } else {
                let last = *seg
                    .tubes
                    .last()
                    .ok_or_else(|| "empty segment".to_string())?;
                split_states[last] = Some((p, h, x));
            }
        }

        // Wet factor per tube, from the pass state.
        for i in 0..nt {
            let t_air = air_used_prev_t[i];
            let w_air = air_used_prev_w[i];
            let mut t_surf = tube_air[i].t_surf;
            if f_fin && tube_air[i].t_fin.is_finite() && tube_air[i].t_fin > t_surf {
                t_surf = tube_air[i].t_fin;
            }
            let cp_t = air_props(AirMode::FromW, t_air, air_in.p_kpa, 0.0, w_air).cp;
            let ws = w_from_rh(t_surf, 1.0, air_in.p_kpa);
            let hfg = water_props(t_surf, t_air, 0.0, w_air).h_fg;
            f_tube[i] = if ws < w_air && t_air > t_surf {
                ((w_air - ws) * hfg / (0.85 * cp_t * (t_air - t_surf))).clamp(0.0, 5.0)
            } else {
                0.0
            };
            if crate::knob_set!("AIR_DUMP") {
                eprintln!("FTUBE {pass} {} f={:.5} t_air={t_air:.3} w={w_air:.5} t_surf={t_surf:.3} x_out={:.4}", i + 1, f_tube[i], tubes[i].3);
            }
        }

        post_process_rows(
            &mut rows,
            &sums,
            &RowPassInput {
                geo,
                air_in: &air_in,
                w_in,
                pass,
                air_in_t: &air_in_t,
                air_in_w: &air_in_w,
                air_out_t: &air_out_t,
                air_out_w: &air_out_w,
                tubes: &tubes,
                f_tube: &f_tube,
                m_air_tube: &m_air_tube,
                m_air_total,
                last_row_eval,
                old_tsurf,
                f_row_mode,
                f_exact,
                f_group_mode,
            },
        );
        if crate::knob_set!("ROWST_DUMP") {
            eprintln!("ROWST {pass} f={:?} delta={:?} k={:?} ts={:?} tw={:?} tsr={:?} twr={:?}", rows.f_row, rows.delta_row, rows.k_film_row, rows.t_surf_row, rows.t_wall_row, rows.ts_rel, rows.tw_rel);
        }

        // Inlet enthalpy of the pass stop test: the coil inlet enthalpy,
        // i.e. the (P, mass quality) flash (same as the
        // circuit inlet); identical to the linear molar form for a pure fluid.
        let h_in_kj = if crate::knob_set!("STOP_H_IN_MOLAR") {
            let sat = table.sat_at_p(p_in, true).map_err(|e| format!("SAT_P: {}", e.0))?;
            (sat.h + x_inlet * (table.sat_at_p(p_in, false).map_err(|e| e.0)?.h - sat.h)) / table.mm
        } else {
            table.pq_flash(p_in, x_inlet, table.pc).map_err(|e| format!("PQFLSH(inlet): {}", e.0))?.h / table.mm
        };
        let pbar_stop = stop.update(pass, p_in, h_in_kj, table.mm, &circuits, &m_circuit, &p_out_circ, &h_out_tube);
        m_circuit_last.clone_from(&m_circuit);
        if pass_flows && !pbar_stop && pass + 1 >= 2 && pass + 1 < 20 && n_circ > 1 {
            let flow_avg = !crate::knob_set!("NO_FLOW_AVG");
            // EVAP, before the flow rebalance: from pass 3, when the
            // circuit outlet pressures agree within 0.05 kPa, running mean
            // of the flows of the pass.
            if flow_avg && pass + 1 >= 3 {
                let mt: f64 = m_circuit.iter().sum();
                let pbar: f64 = p_out_circ.iter().zip(m_circuit.iter()).map(|(p, m)| p * m / mt).sum();
                let spread = p_out_circ.iter().map(|p| (p - pbar).abs()).fold(0.0f64, f64::max);
                if spread < 0.05000000074505806 {
                    flow_avg_n += 1;
                    let n = flow_avg_n as f64;
                    if flow_avg_mean.len() != n_circ {
                        flow_avg_mean = vec![0.0; n_circ];
                    }
                    for (a, m) in flow_avg_mean.iter_mut().zip(m_circuit.iter()) {
                        *a = (*a * (n - 1.0) + m) / n;
                    }
                }
            }
            rebalance_circuit_flows(pass, p_in, m_ref_total, &mut m_circuit, &p_out_circ);
            // Pass 18: the balanced flows are kept. Pass 19:
            // the flows of the last pass (20) are the mean of those of
            // passes 18 and 19 (factor 0.5), or the running
            // mean when it holds 3 passes or more. This breaks the 2-cycle
            // of the balancing (case 195: circuit outlets 436.3/437.2 kPa
            // in EVAP instead of 441.3/425.3).
            if flow_avg && pass + 1 == 18 {
                flow_saved_18 = Some(m_circuit.clone());
            } else if flow_avg && pass + 1 == 19 {
                if flow_avg_n < 3 {
                    if let Some(s) = &flow_saved_18 {
                        for (m, s) in m_circuit.iter_mut().zip(s.iter()) {
                            *m = (*m + s) * 0.5;
                        }
                    }
                } else {
                    m_circuit.clone_from(&flow_avg_mean);
                }
            }
        }
        // EVAP convergence criterion: air difference per tube.
        let last_dt = (0..nt)
            .map(|i| (air_out_t[i] - air_prev_t[i]).abs())
            .fold(0.0f64, f64::max);
        let last_dw = (0..nt)
            .map(|i| (air_out_w[i] - air_prev_w[i]).abs())
            .fold(0.0f64, f64::max);
        air_prev_t.copy_from_slice(&air_out_t);
        air_prev_w.copy_from_slice(&air_out_w);

        if crate::knob_set!("CORE_TRACE") {
            eprintln!(
                "pass {pass}: Q={q_total:.3} dt={last_dt:.3e} dw={last_dw:.3e} f={:?} fg={:?} gts={:?} gtf={:?} ts={:?} delta={:?} air_out={:?}",
                rows.f_row, rows.f_group, rows.group_ts, rows.group_tf, rows.t_surf_row, rows.delta_row,
                rows.air_rows.iter().map(|r| (r.t_in - 273.15, r.t_out - 273.15, r.w_out)).collect::<Vec<_>>()
            );
        }
        // Diagnostic: NO_EARLY_STOP=1 forces all 20 passes of the loop.
        if crate::knob_set!("AIR_EARLY_STOP") {
            if !no_early_stop && pass > 0 && last_dt < 1.0e-4 && last_dw < 1.0e-8 {
                break;
            }
        } else if !no_early_stop && pbar_stop {
            COIL_CONVERGED.with(|c| c.set(true));
            break;
        }
    }

    if air_state_on {
        AIR_STATE.with(|s| {
            s.borrow_mut().1 = Some(
                air_in_t
                    .iter()
                    .copied()
                    .zip(air_in_w.iter().copied())
                    .collect(),
            );
        });
    }
    if crate::knob_set!("F_DUMP") {
        eprintln!("F_ROW {:?}", rows.f_row);
    }
    if crate::knob_set!("GROUP_DUMP") {
        eprintln!("GROUP w_in={w_in:.7} grp_w_out={:?} grp_t_out={:?} m_air_total={m_air_total:.5}", rows.grp_w_out, rows.grp_t_out);
    }
    // Capacities reported by EVAP: the global latent is
    // ṁ_air·(W_in − W_out of the outlet group, relaxed state)·h_fg of the last tube, and the
    // sensible is the remainder of the total (not the sum of the per-tube sensible heats).
    if !crate::knob_set!("SUM_SENS") && !parallel {
        let wg = rows.grp_w_out[nr - 1];
        q_latent = m_air_total * (w_in - wg) * last_hfg;
        q_sensible = q_total - q_latent;
    }
    let p_out = header_pressure(&p_out_circ, &m_circuit);
    // The air enters at row 0 and leaves at the last row (except in the
    // co-current diagnostic `PARALLEL=1`, where it leaves at row 0).
    let out_row = if parallel { 0 } else { nr - 1 };
    let t_air_out = rows.air_rows[out_row].t_out;
    let w_air_out = rows.air_rows[out_row].w_out;
    FLOW_STATE.with(|st| {
        let mut st = st.borrow_mut();
        if st.0 {
            st.1 = Some(m_circuit.clone());
            ROW_STATE.with(|r| {
                *r.borrow_mut() = Some(RowCarry {
                    f_row: rows.f_row.clone(),
                    delta_row: rows.delta_row.clone(),
                    k_film_row: rows.k_film_row.clone(),
                    dt_lat: dt_lat_state.clone(),
                    dp_tube: dp_tube_prev.clone(),
                })
            });
        }
    });
    let (t_ref_out, x_out, h_out_mix) =
        header_mix(table, p_out, &circuits, &m_circuit, &tubes, &h_out_tube);

    if crate::knob_set!("CORE_TRACE") {
        eprintln!(
            "final dp: fric={:.3} acc={:.3} bend={:.3} col={:.3} /circ | p_out={:.3}",
            dp_fric / n_circ as f64,
            dp_acc / n_circ as f64,
            dp_bend / n_circ as f64,
            dp_col / n_circ as f64,
            p_out
        );
    }
    if crate::knob_set!("DP_TRACE") {
        eprintln!(
            "DP;{:.6};{:.6};{:.6};{:.6}",
            dp_fric / n_circ as f64,
            dp_acc / n_circ as f64,
            dp_bend / n_circ as f64,
            q_total
        );
    }

    Ok(CoilResult {
        q_total,
        q_sensible,
        q_latent,
        p_in,
        p_out,
        t_air_out,
        w_air_out,
        t_ref_out,
        x_out,
        h_out_mix,
        tubes,
        dp_fric: dp_fric / n_circ as f64,
        dp_acc: dp_acc / n_circ as f64,
        dp_bend: dp_bend / n_circ as f64,
        p_out_circuits: p_out_circ.clone(),
        m_circuits: m_circuit_last,
        dp_report: (dp_fric
            + dp_acc
            + dp_col
            + if crate::knob_set!("DP_NO_BEND") {
                0.0
            } else {
                dp_bend
            })
            / n_circ as f64,
        air_rows: rows.air_rows,
        tube_air,
        m_air: m_air_total,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evap::coil::evaluate;

    #[test]
    fn low_load_points_close_to_evap() {
        // Two sweep points that fell into the other fixed point
        // (two-phase row 0) before the fix of the air initialization
        // and the intra-pass damping.
        // id 4: 500 m³/h, air −5 °C / 80 %, Tsat out −20 °C,
        //        m = 39.8755 kg/h, P_in = 409.1 kPa -> EVAP Q = 3.095 kW.
        // id 350: 1500 m³/h, air 10 °C / 90 %, Tsat out −20 °C,
        //        m = 260.5 kg/h, P_in = 503.4 kPa -> EVAP Q = 19.602 kW.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let cases = [
            (268.15, 0.80, 500.0, 409.1, 39.8755 / 3600.0, 3.095),
            (283.15, 0.90, 1500.0, 503.4, 260.5 / 3600.0, 19.602),
        ];
        for (t, rh, airflow, p_in, m_ref, q_evap) in cases {
            let r = evaluate(
                &tb,
                &geo,
                AirInlet {
                    t,
                    rh,
                    p_kpa: 98.5,
                },
                airflow,
                p_in,
                m_ref,
                4,
            )
            .expect("coil");
            assert!(
                (r.q_total - q_evap).abs() / q_evap < 0.01,
                "Q={:.4} kW contre {:.4} kW EVAP",
                r.q_total,
                q_evap
            );
        }
    }

    #[test]
    fn hot_point_close_to_evap() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 293.15,
                rh: 1.0,
                p_kpa: 98.5,
            },
            4000.0,
            1166.7,
            320.3915 / 3600.0,
            4,
        )
        .expect("coil");
        // EVAP: Q = 21.571 kW, P_out = 1107.3 kPa, T_air_out = 15.5 °C.
        assert!((r.q_total - 21.571).abs() / 21.571 < 0.02);
        assert!((r.p_out - 1107.3).abs() < 10.0);
        assert!((r.t_air_out - 288.65).abs() < 1.0);
    }
    #[test]
    fn type3_microfin_reference() {
        // EVAP reference with tube type 3 enabled (micro-fin height
        // 0.0002 m, angle 0.5). At m = 363.9 kg/h and
        // p_in = 1180.2 kPa, EVAP gives Q = 24.554 kW (p_out = 1106.5 kPa).
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let mut geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        geo.tube_type = 3;
        geo.microfin_height = 0.0002;
        geo.microfin_angle = 0.5;
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 293.15,
                rh: 1.0,
                p_kpa: 98.5,
            },
            4000.0,
            1180.2,
            363.9 / 3600.0,
            4,
        )
        .expect("coil type 3");
        assert!((r.q_total - 24.486).abs() / 24.486 < 0.01);
        assert!(r.x_out >= 0.999);
    }

    #[test]
    fn r410a_coil_runs() {
        let tb = Table::load("data/fluids/R410A.evp").expect("R410A");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let p_in = tb.sat_t(268.15, true).expect("sat").p;
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 278.15,
                rh: 0.90,
                p_kpa: 98.5,
            },
            3000.0,
            p_in,
            150.0 / 3600.0,
            4,
        )
        .expect("coil R410A");
        assert!(r.q_total.is_finite() && r.q_total > 1.0);
        assert!(r.p_out.is_finite() && r.p_out < p_in);
    }

    #[test]
    fn r134a_coil_runs() {
        let tb = Table::load("data/fluids/R134a.evp").expect("R134a");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let p_in = tb.sat_t(268.15, true).expect("sat").p;
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 278.15,
                rh: 0.90,
                p_kpa: 98.5,
            },
            3000.0,
            p_in,
            150.0 / 3600.0,
            4,
        )
        .expect("coil R134a");
        assert!(r.q_total.is_finite() && r.q_total > 1.0);
        assert!(r.p_out.is_finite() && r.p_out < p_in);
    }

    #[test]
    fn cocurrent_outlet_uses_circuit_mix() {
        // Symmetrized Coil1 (air and refrigerant from row 0 to row 2),
        // EVAP-COND mode 6 point: m=115.3 kg/h, Tsat,in=-4.3 °C,
        // air 5 °C/90 %, 3000 m³/h. EVAP-COND: Q=8.413 kW and circuit
        // outlets all superheated (x=1, T≈-0.4 °C). Tube 1 is in the
        // middle of a circuit: it must no longer be used as an outlet state.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let mut geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let ntr = 30usize;
        let n_rows = geo.n_rows;
        let mir = |t: usize| -> usize {
            if t == 0 {
                0
            } else {
                let r = (t - 1) / ntr;
                let c = (t - 1) % ntr;
                (n_rows - 1 - r) * ntr + c + 1
            }
        };
        let old = geo.next.clone();
        let mut next = vec![0usize; old.len()];
        for (i, &t) in old.iter().enumerate() {
            if t != 0 {
                next[mir(i + 1) - 1] = mir(t);
            }
        }
        geo.next = next;
        geo.rebuild_circuits().expect("mirror circuits");
        let p_in = tb.sat_t(268.85, true).expect("sat -4.3 C").p;
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 278.15,
                rh: 0.90,
                p_kpa: 98.5,
            },
            3000.0,
            p_in,
            115.3 / 3600.0,
            4,
        )
        .expect("co-current");
        eprintln!(
            "co-current: Q={:.3} kW (8.413) x_out={:.4} (1.000) T_out={:.2} C (-0.4)",
            r.q_total,
            r.x_out,
            r.t_ref_out - 273.15
        );
        assert!(r.x_out > 0.999, "x_out={}", r.x_out);
        assert!((r.q_total - 8.413).abs() < 0.15, "Q={}", r.q_total);
        assert!((r.t_ref_out - 272.75).abs() < 1.0, "T={}", r.t_ref_out);
    }

    #[test]
    fn grooved_tube_reference() {
        // Coil1 with a grooved tube (`.DAT` "2,2"), EVAP mode 3 at the hot point:
        // Q = 21.798 kW, m = 325.5351 kg/h, P_in = 1202,1, P_out = 1106.6 kPa.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let mut geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        geo.tube_type = 2;
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 293.15,
                rh: 1.0,
                p_kpa: 98.5,
            },
            4000.0,
            1202.1,
            325.5351 / 3600.0,
            4,
        )
        .expect("grooved tube");
        assert!((r.q_total - 21.798).abs() / 21.798 < 0.005, "Q={}", r.q_total);
        assert!((r.p_out - 1106.6).abs() < 1.0, "P_out={}", r.p_out);
    }

    #[test]
    fn non_uniform_rows_reference() {
        // `.dat` 30/20/10 tubes, three circuits of ten columns. EVAP reference
        // at the same point:
        // HX total 7.083 kW (6.983 with fan heat),
        // P_out=1107.0 kPa, m=104.35 kg/h. The band factor K of the last
        // tube of a short row (11.27 at tube 50, 20.77 at tube 60) was
        // ignored: Q off by −0.45 % and tubes 50/60 off by +0.2 kW.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/nonuniform.dat").expect("geom");
        let r = evaluate(
            &tb,
            &geo,
            AirInlet {
                t: 293.15,
                rh: 1.0,
                p_kpa: 98.5,
            },
            4000.0,
            1126.6,
            104.35 / 3600.0,
            4,
        )
        .expect("non-uniform coil");
        assert!((r.q_total - 7.083).abs() / 7.083 < 0.005, "Q={}", r.q_total);
        assert!((r.p_out - 1107.0).abs() < 0.5, "P_out={}", r.p_out);
        assert_eq!(geo.n_tubes(), 60);
        assert_eq!(geo.circuits.len(), 3);
    }

    #[test]
    fn f_group_matches_evap() {
        // EVAP group states at convergence (co-current 150 kg/h,
        // EVAP.RES): T_in, T_out, w_in, T_s, T_wall, EVAP f.
        let groups = [
            (
                278.15, 275.812426, 0.004998, 273.036384, 272.982135, 0.746802,
            ),
            (
                275.812426, 274.012882, 0.004285, 272.034194, 271.961856, 0.654945,
            ),
            (
                274.012882, 272.747520, 0.003842, 271.442748, 271.402309, 0.611558,
            ),
        ];
        for (tin, tout, win, ts, tf, f_evap) in groups {
            let ws = w_from_rh(ts, 1.0, 98.5);
            let hfg = water_props(ts, tf, 0.0, win).h_fg;
            let cp = air_props(AirMode::FromW, tout, 98.5, 0.0, win).cp;
            let f = (win - ws) * hfg / (cp * 0.85 * (tin - ts));
            assert!(
                (f - f_evap).abs() < 1.5e-3,
                "f={f:.6} contre EVAP {f_evap:.6}"
            );
        }
    }

    #[test]
    fn air_htc_no_row_correction_by_default() {
        // The 4-row factor 0.975 is off unless `ROW4_HTC` is set.
        for n in 1..=6 {
            assert_eq!(air_htc_row_factor(n), 1.0);
        }
    }

    #[test]
    fn flow_split_normalizes_and_keeps_dead_zone() {
        // f_i ∝ 1/R_i: R = [1, 2, 4] → [4/7, 2/7, 1/7].
        let f = flow_split(&[1.0, 2.0, 4.0]).expect("flow_split");
        assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        assert!((f[0] - 4.0 / 7.0).abs() < 1e-15);
        assert!((f[1] - 2.0 / 7.0).abs() < 1e-15);
        assert!((f[2] - 1.0 / 7.0).abs() < 1e-15);

        // Dead zone |R0/R1 − 1| < 1e-7: identical weights.
        let f = flow_split(&[1.0, 1.0 + 5.0e-8, 2.0]).expect("flow_split");
        assert!((f[0] - f[1]).abs() < 1e-12);
        assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-15);

        assert!(flow_split(&[]).is_none());
        assert!(flow_split(&[1.0, 0.0]).is_none());
    }

    #[test]
    fn flow_split_matches_evap() {
        // First redistribution on case id4m5 (R32, 39.9 kg/h,
        // P_in 409.1 kPa): EVAP resistances R = Δp/f^1.75 and
        // EVAP outlet fractions.
        let r: [f64; 5] = [
            63.158_940_150_367_79,
            62.707_986_112_317_01,
            62.699_593_193_519_16,
            62.699_901_557_897_626,
            63.248_546_240_887_876,
        ];
        let expected = [
            0.199_535_430_142_527_45,
            0.200_353_513_193_929_36,
            0.200_368_826_497_224_48,
            0.200_368_263_813_892_56,
            0.199_373_966_352_426_19,
        ];
        let input: Vec<f64> = r.iter().map(|v| v.powf(1.0 / 1.75)).collect();
        let f = flow_split(&input).expect("flow_split");
        for (got, want) in f.iter().zip(expected) {
            assert!((got - want).abs() < 2.0e-6, "got {got}, want {want}");
        }
    }
}
