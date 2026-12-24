//! External iteration of EVAP 5.0, option 3: outlet saturation
//! temperature and superheat imposed.

use crate::evap::coil::{evaluate_x, AirInlet, CoilResult};
use crate::evap::geom::CoilGeometry;
use crate::evap::table::Table;

const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Result of an option 3 point.
#[derive(Clone, Debug)]
pub struct RunResult {
    pub q_total: f64,
    pub m_ref: f64,
    pub p_in: f64,
    pub t_sat_in: f64,
    pub p_out: f64,
    pub t_out: f64,
    pub sh_out: f64,
    pub x_out: f64,
    pub n_runs: usize,
}

/// Bounded secant method of EVAP, used for the pressure and for the mass
/// flow: same routine, separate states.
///
/// First call: a ±`step` depending on the sign of `y`. Then a secant on the
/// previous (x, y), folded back to the middle of the bracket [last x with y < 0,
/// last x with y ≥ 0] when it leaves it; the result is clamped to
/// [lo + tol/2, hi − tol/2]. When the bracket is narrower than `tol`,
/// returns its midpoint. The counter is never reset during the
/// solve.
pub(crate) struct Secant {
    n: usize,
    x_prev: f64,
    y_prev: f64,
    x_pos: f64,
    x_neg: f64,
    pos_set: bool,
    neg_set: bool,
    flag58: bool,
}

impl Secant {
    pub(crate) fn new() -> Self {
        Self {
            n: 0,
            x_prev: 0.0,
            y_prev: 0.0,
            x_pos: 0.0,
            x_neg: 0.0,
            pos_set: false,
            neg_set: false,
            flag58: true,
        }
    }

    /// Bits of everything that influences the next `update`. The counter
    /// only matters through `n == 1` (first call), hence `n.min(2)`.
    pub(crate) fn state_bits(&self) -> [u64; 8] {
        [
            self.n.min(2) as u64,
            self.x_prev.to_bits(),
            self.y_prev.to_bits(),
            self.x_pos.to_bits(),
            self.x_neg.to_bits(),
            self.pos_set as u64,
            self.neg_set as u64,
            self.flag58 as u64,
        ]
    }

    /// As `update`, but `None` when the caller must stop: the bracket is
    /// already narrower than `tol` (convergence flag of the routine), or a
    /// second flat secant (|Δy| < 1e-6) after the one extrapolation allowed.
    pub(crate) fn update_checked(&mut self, x: f64, y: f64, step: f64, lo: f64, hi: f64, tol: f64) -> Option<f64> {
        let first = self.n == 0;
        let closed = !first && self.pos_set && self.neg_set && (self.x_pos - self.x_neg).abs() < tol;
        if closed {
            self.n += 1;
            return None;
        }
        if !first && !self.flag58 && (self.y_prev - y).abs() < 1.0e-6 {
            self.n += 1;
            return None;
        }
        Some(self.update(x, y, step, lo, hi, tol))
    }

    pub(crate) fn update(&mut self, x: f64, y: f64, step: f64, lo: f64, hi: f64, tol: f64) -> f64 {
        self.n += 1;
        if self.n == 1 {
            self.pos_set = false;
            self.neg_set = false;
            self.flag58 = true;
        }
        if self.pos_set && self.neg_set && (self.x_pos - self.x_neg).abs() < tol {
            return 0.5 * (self.x_pos + self.x_neg);
        }
        if y >= 0.0 {
            self.pos_set = true;
            self.x_pos = x;
        } else {
            self.neg_set = true;
            self.x_neg = x;
        }
        let mut x_new;
        if self.n == 1 {
            x_new = if y >= 0.0 { 1.0 } else { -1.0 } * step + x;
        } else {
            let d = self.y_prev - y;
            if d.abs() < 1.0e-6 {
                // "ITER.A, Y(2) − Y(1) = …": only one extrapolation allowed.
                self.flag58 = false;
                x_new = (x - self.x_prev) * f32c(0.3) + x;
            } else {
                x_new = self.x_prev - (self.y_prev * (self.x_prev - x)) / d;
                if self.neg_set && self.pos_set {
                    let mx = self.x_neg.max(self.x_pos);
                    let mn = self.x_neg.min(self.x_pos);
                    if !(x_new <= mx && mn <= x_new) {
                        x_new = 0.5 * (self.x_pos + self.x_neg);
                    }
                }
            }
        }
        let up = hi - 0.5 * tol;
        let low = lo + 0.5 * tol;
        x_new = x_new.min(up).max(low);
        self.x_prev = x;
        self.y_prev = y;
        x_new
    }
}

fn sat_p(table: &Table, t: f64) -> Result<f64, String> {
    table
        .sat_t(t, false)
        .map(|s| s.p)
        .map_err(|e| format!("SAT_T: {}", e.0))
}

fn sat_t_p(table: &Table, p: f64) -> Result<f64, String> {
    table
        .sat_at_p(p, false)
        .map(|s| s.t)
        .map_err(|e| format!("SAT_P: {}", e.0))
}

fn h_at_px(table: &Table, p: f64, x: f64) -> Result<f64, String> {
    table
        .pq_flash(p, x, table.pc)
        .map(|f| f.h / table.mm)
        .map_err(|e| format!("PQFLSH: {}", e.0))
}

/// Solves a point in option 3.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode3(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    t_sat_out_c: f64,
    sh_target: f64,
    x_in: f64,
    mref_est_kg_h: f64,
    n_sections: usize,
) -> Result<RunResult, String> {
    let _flow_guard = crate::evap::core::FlowStateGuard::begin();
    let t_sat_out = t_sat_out_c + f32c(273.15);
    let p_target = sat_p(table, t_sat_out)?;
    // Target enthalpy: EVAP runs a (T, P) flash, then evaluates the
    // equation of state (REFPROP ENTHAL) at (T_sat + SH, 1/v_v) with the
    // VAPOR volume of the flash. EVAP values: 384.4830 (DOE 246), 388.9008
    // (194), 392.5403 (283), reproduced to 1e-4; the table h was off by up to
    // 2.4 kJ/kg just above the dew line. Only the R32 EOS is ported.
    // `H_TARGET_TABLE=1` keeps the table value.
    let h_target = table
        .superheated_vapor(t_sat_out, p_target, sh_target)
        .map(|(h, vv)| {
            if table.fluid.eq_ignore_ascii_case("R32") && !crate::knob_set!("H_TARGET_TABLE") {
                crate::evap::eos::h_tr(t_sat_out + sh_target, 1.0 / vv) / table.mm
            } else if let Some(eos) = crate::evap::eos_gen::for_table(table).filter(|_| !crate::knob_set!("H_TARGET_TABLE")) {
                eos.h(t_sat_out + sh_target, 1.0 / vv) / table.mm
            } else {
                h / table.mm
            }
        })
        .map_err(|e| format!("TPFLSH target: {}", e.0))?;
    let h_target = crate::knob_var!("H_TARGET_OVERRIDE").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(h_target);
    let mut p_in = sat_p(table, t_sat_out + 3.5)?;
    let p_max = sat_p(table, air_in.t).unwrap_or(table.pmax - 1.0);
    // Lower bound of the inlet pressure. EVAP uses 100 kPa, which
    // never binds for R32 (-61 °C) but forbids outlet saturation
    // temperatures below about -26 °C with R134a, -30 °C with R1234yf or
    // -24 °C with R152a. The port goes down to the lowest pressure the table
    // covers (low-pressure extension included); `EVAP_P_FLOOR=1` restores
    // EVAP's 100 kPa.
    let p_floor = if crate::knob_set!("EVAP_P_FLOOR") {
        100.0
    } else {
        100.0_f64.min(table.p_lowest())
    };

    let n_circ = geo.circuits.len().max(1) as f64;
    // For non-uniform rows, the SH(m) curve has two branches: the
    // EVAP converges to the lower branch. We therefore start below
    // the estimate, then let the secant rise.
    let default_frac = if geo.uniform_rows() { 1.0 } else { 0.1 };
    let start_frac: f64 = crate::knob_var!("M_START_FRAC")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default_frac);
    let mut m = start_frac * (mref_est_kg_h / 3600.0) / n_circ;
    let mut m_min = 0.0f64;
    let mut m_max = 100000.0f64;

    let mut n_runs = 0usize;
    let mut sec3;
    let mut sec4 = Secant::new();

    let mut last_q = 0.0;
    let mut last_p_out = p_target;
    let mut last_t_out = t_sat_out;
    let mut last_x_out = x_in;
    let mut last_sh = 0.0;
    // Inlet/outlet enthalpies of the last run: EVAP's external flow update
    // uses them even when the pressure loop moved
    // P_in after that run.
    let mut last_h_in = 0.0;
    let mut last_h_out = 0.0;
    let mut last_coil_ok = true;

    // Stall detection. When the solver state (P_in, m, bounds, mass flow
    // secant) at the start of an external iteration is bit-identical to the
    // previous one, and the circuit flows carried between evaluations only
    // moved by rounding noise (≤ 1e-12 relative; measured ~1e-15 on case 145),
    // the solver is stuck in a bracket narrower than its tolerance: every
    // remaining iteration redoes the same evaluation up to that noise.
    // Stopping keeps the result and saves the runs (31 → 11 on case 145).
    let mut prev_state: Option<(Vec<u64>, Vec<f64>)> = None;
    // Out-of-table runs. At strong superheat or large Δp the tube pressure
    // can fall below the table (DOE 246 after ×1.25: 247 kPa; DOE 21 after
    // the secant: 238 kPa) where EVAP falls back on REFPROP. The run that
    // follows a step is then retried with half that step (mass, then
    // pressure); a failing first run is retried at 0.8 × flow (lower bound
    // of the EVAP internal flow step), at most 5 times.
    let mut m_before_step: Option<f64> = None;
    let mut p_before_step: Option<f64> = None;
    let mut any_ok = false;
    let mut first_retries = 0;
    'outer: for _outer in 0..25 {
        let mut solver_bits = vec![p_in.to_bits(), m.to_bits(), m_min.to_bits(), m_max.to_bits()];
        solver_bits.extend(sec4.state_bits());
        let state = (solver_bits, crate::evap::core::carried_state());
        if let Some((prev_bits, prev_carried)) = &prev_state {
            let stalled = *prev_bits == state.0
                && prev_carried.len() == state.1.len()
                && prev_carried
                    .iter()
                    .zip(&state.1)
                    .all(|(a, b)| a.to_bits() == b.to_bits() || (a - b).abs() <= 1.0e-12 * a.abs().max(b.abs()));
            if stalled {
                break 'outer;
            }
        }
        prev_state = Some(state);
        // Pressure secant reset at the start of each external iteration.
        sec3 = Secant::new();
        for _p_iter in 0..20 {
            let mut h_in = h_at_px(table, p_in, x_in)?;

            for _k in 0..20 {
                n_runs += 1;
                // Read only when traced: `Instant::now` panics on wasm32.
                let t_eval = crate::knob_set!("SOLVE_TRACE").then(std::time::Instant::now);
                let r_eval = evaluate_x(
                    table,
                    geo,
                    air_in,
                    airflow_m3h,
                    p_in,
                    m * n_circ,
                    n_sections,
                    x_in,
                );
                if let Some(t) = t_eval {
                    eprintln!("EVAL ok={} us={}", r_eval.is_ok() as u8, t.elapsed().as_micros());
                }
                let r = match r_eval {
                    Ok(r) => {
                        any_ok = true;
                        m_before_step = None;
                        p_before_step = None;
                        r
                    }
                    Err(e) => {
                        if crate::knob_set!("RUN_TRACE") {
                            eprintln!("run {n_runs} failed (m={m:.6} Pin={p_in:.2}): {e}");
                        }
                        if let Some(m0) = m_before_step.filter(|&m0| (m - m0).abs() > 1.0e-3 * m0) {
                            m = 0.5 * (m0 + m);
                        } else if let Some(p0) = p_before_step.filter(|&p0| (p_in - p0).abs() > 0.01) {
                            p_in = 0.5 * (p0 + p_in);
                            h_in = h_at_px(table, p_in, x_in)?;
                        } else if !any_ok && first_retries < 5 {
                            first_retries += 1;
                            m *= 0.8;
                        } else {
                            return Err(e);
                        }
                        continue;
                    }
                };
                last_q = r.q_total;
                last_p_out = r.p_out;
                last_t_out = r.t_ref_out;
                last_x_out = r.x_out;
                let t_sat_out_obt = sat_t_p(table, r.p_out).unwrap_or(t_sat_out);
                // EVAP derives superheat from the outlet temperature
                // (header), not only from quality: with circuits of
                // different lengths, the average quality can
                // remain < 1 while the mixture is superheated.
                last_sh = (r.t_ref_out - t_sat_out_obt).max(0.0);
                // EVAP steps the flow with the header-mixed
                // enthalpy, not with
                // h_in + Q/ṁ: they differ by a few 0.01 kJ/kg (DOE 216).
                // `H_OUT_Q=1` restores h_in + Q/ṁ.
                let h_out = if crate::knob_set!("H_OUT_Q") || r.h_out_mix == 0.0 {
                    h_in + r.q_total / (m * n_circ)
                } else {
                    r.h_out_mix / table.mm
                };
                last_h_in = h_in;
                last_h_out = h_out;
                last_coil_ok = crate::evap::core::last_coil_converged();
                if crate::knob_set!("RUN_TRACE") {
                    eprintln!(
                        "run {n_runs}: m={m:.6} Pin={p_in:.4} Q={:.3} Pout={:.2} x={:.5} SH={:.3} h_out={:.4} tair-tout={:.5}",
                        r.q_total, r.p_out, r.x_out, last_sh, h_out, air_in.t - r.t_ref_out
                    );
                }

                // EVAP stops reducing the flow when the outlet quality
                // reaches 0.9999. `X_BREAK_TOL` lowers that threshold
                // (diagnostic; the 0.0015 once needed by id71 is no longer
                // needed since the dryout enthalpy follows EVAP, and it made
                // case 177 miss the converged branch).
                let x_break_tol = crate::knob_var!("X_BREAK_TOL").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.0);
                if r.x_out > f32c(0.9999) - x_break_tol {
                    break;
                }
                let ratio = (h_out - h_in) / (h_target - h_in);
                if crate::knob_set!("RUN_TRACE") {
                    eprintln!("wet: h_in={h_in:.4} h_out={h_out:.4} h_target={h_target:.4} ratio={ratio:.6} x_out={:.5}", r.x_out);
                }
                let mut m_new = f32c(0.95) * m * ratio;
                m_new = m_new.max(f32c(0.8) * m);
                if m_new > m {
                    m_new = f32c(0.95) * m;
                }
                m = m_new;
                // Pressure secant reset after each mass flow update in the inner loop.
                sec3 = Secant::new();
            }

            let d_p = p_target - last_p_out;
            let d_sh = last_sh - sh_target;
            // EVAP compares both residuals with the same 0.5 band:
            // `|P_target − P_out| < 0.5` and `|SH_out − SH_target| < 0.5`.
            // The one-sided test below is
            // kept only as a diagnostic switch: it makes the solver keep
            // increasing the flow when EVAP would already accept a small
            // positive overshoot, which selects another root on the
            // superheat plateau (e.g. case 294, +7 % on the flow rate).
            let tol: f64 = crate::knob_var!("SH_TOL")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0.5);
            // Symmetric by default, as in EVAP. `SH_ONE_SIDED=1`
            // restores the old (wrong) one-sided test for diagnostics.
            let sh_ok = if crate::knob_set!("SH_ONE_SIDED") && geo.uniform_rows() {
                if d_sh <= 0.0 {
                    -d_sh <= tol
                } else {
                    d_sh <= 0.05
                }
            } else {
                d_sh.abs() <= tol
            };
            if d_p.abs() <= tol {
                if sh_ok {
                    break 'outer;
                }
                // EVAP moves the bounds only when the coil evaluation
                // converged.
                if last_coil_ok {
                    if d_sh > 0.0 && m_min <= m {
                        m_min = m;
                    }
                    if d_sh < 0.0 && last_sh > 0.0 && m <= m_max {
                        m_max = m;
                    }
                }
                break;
            }

            p_before_step = Some(p_in);
            let p_new = sec3.update(p_in, d_p, 0.25 * d_p.abs(), p_floor, p_max, 0.5);
            // Not `clamp`, which panics when the bounds cross (saturation
            // pressure at the air temperature below the floor).
            p_in = p_new.min(p_max - 0.25).max(p_floor + 0.25);
        }
        // External mass flow update (secant on superheat).
        // Enthalpies of the last run, as EVAP.
        let (h_in, h_out) = (last_h_in, last_h_out);
        m_before_step = Some(m);
        if crate::knob_set!("SOLVE_TRACE") {
            eprintln!(
                "OUTER n={n_runs} boost={} m={:.7} p_in={:.3} p_out={:.3} sh={:.3} dt_air={:.4} m_min={:.7} m_max={:.7}",
                (air_in.t - last_t_out < 1.0) as u8, m, p_in, last_p_out, last_sh, air_in.t - last_t_out, m_min, m_max
            );
        }
        if air_in.t - last_t_out < 1.0 {
            // Hopeless branch: the refrigerant leaves at the air temperature
            // and the pressure loop already needs P_in > 2 × P_out to hold
            // the outlet pressure. Raising the flow only deepens the
            // pressure drop until the tube pressure leaves the table, which
            // EVAP reaches too (no result). On the DOE, solves that end with
            // a result stay below P_in − P_out = 0.75 P_out on this branch;
            // the 40 cases without a solution spent 70 % of the DOE time
            // here. EVAP keeps iterating.
            if p_in - last_p_out > last_p_out {
                return Err(format!(
                    "mode 3: no solution (refrigerant leaves at the air temperature, P_in {p_in:.1} kPa > 2 × P_out {last_p_out:.1} kPa)"
                ));
            }
            m_min = m;
            m *= 1.25;
        } else {
            let d_sh = last_sh - sh_target;
            // The bounds are only moved in the pressure loop (above);
            // EVAP does not touch them here.
            let m_cand = m * (h_out - h_in) / (h_target - h_in);
            let m_new = if crate::knob_set!("SEC4_PER_CIRCUIT") {
                sec4.update(m, d_sh, (m_cand - m).abs(), m_min, m_max, 1.0e-4)
            } else {
                sec4.update(m * n_circ, d_sh, (m_cand - m).abs() * n_circ, m_min * n_circ, m_max * n_circ, 1.0e-4) / n_circ
            };
            m = m_new.clamp(f32c(0.95) * m_cand, f32c(1.05) * m_cand);
            if crate::knob_set!("RUN_TRACE") {
                eprintln!("ext: h_in={h_in:.4} h_out={h_out:.4} h_target={h_target:.4} d_sh={d_sh:.3} m_cand={m_cand:.7} sec={m_new:.7} m={m:.7} m_min={m_min:.7} m_max={m_max:.7}");
            }
        }
    }

    let p_out = last_p_out;
    let t_sat_in = table
        .pq_flash(p_in, x_in, table.pc)
        .map(|f| f.t)
        .unwrap_or(0.0);
    Ok(RunResult {
        q_total: last_q,
        m_ref: m * n_circ,
        p_in,
        t_sat_in,
        p_out,
        t_out: last_t_out,
        sh_out: last_sh,
        x_out: last_x_out,
        n_runs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mode3_warm_reference() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let r = solve_mode3(
            &tb,
            &geo,
            AirInlet {
                t: 293.15,
                rh: 1.0,
                p_kpa: 98.5,
            },
            4000.0,
            10.0,
            5.0,
            0.2,
            311.2,
            4,
        )
        .expect("mode3");
        eprintln!(
            "Q={:.3} (21.571) m={:.5} kg/s (0.0890) Pin={:.2} (1166.73) Pout={:.2} (1107.35) Tout={:.3} K (287.666) SH={:.3} (4.505) runs={}",
            r.q_total, r.m_ref, r.p_in, r.p_out, r.t_out, r.sh_out, r.n_runs
        );
        assert!(r.q_total > 15.0);
    }
}

/// Option 6: mass flow and inlet saturation temperature imposed.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode6(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    t_sat_in_c: f64,
    x_in: f64,
    mref_kg_h: f64,
    n_sections: usize,
) -> Result<RunResult, String> {
    solve_mode6_with_coil(table, geo, air_in, airflow_m3h, t_sat_in_c, x_in, mref_kg_h, n_sections)
        .map(|(run, _)| run)
}

/// [`solve_mode6`] that also returns the coil detail of its single
/// evaluation. The flow carry-over starts empty, so this evaluation is the
/// same as a fresh `evaluate_x` at (P_in, ṁ): callers need not redo it.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode6_with_coil(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    t_sat_in_c: f64,
    x_in: f64,
    mref_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let _flow_guard = crate::evap::core::FlowStateGuard::begin();
    let p_in = sat_p(table, t_sat_in_c + f32c(273.15))?;
    let _h_in = h_at_px(table, p_in, x_in)?;
    let m = mref_kg_h / 3600.0;
    let r = evaluate_x(table, geo, air_in, airflow_m3h, p_in, m, n_sections, x_in)?;
    let t_sat_out = sat_t_p(table, r.p_out).unwrap_or(0.0);
    let sh_out = if r.x_out >= 1.0 {
        (r.t_ref_out - t_sat_out).max(0.0)
    } else {
        0.0
    };
    let run = RunResult {
        q_total: r.q_total,
        m_ref: m,
        p_in,
        t_sat_in: t_sat_in_c + f32c(273.15),
        p_out: r.p_out,
        t_out: r.t_ref_out,
        sh_out,
        x_out: r.x_out,
        n_runs: 1,
    };
    Ok((run, r))
}

#[cfg(test)]
mod mode6_tests {
    use super::*;

    #[test]
    fn mode6_reference() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        // README: 150 kg/h, saturated inlet -5 °C, x = 0,2, air 3000 m3/h, 5 °C, 90 %.
        let r = solve_mode6(
            &tb,
            &geo,
            AirInlet {
                t: 278.15,
                rh: 0.90,
                p_kpa: 98.5,
            },
            3000.0,
            -5.0,
            0.2,
            150.0,
            4,
        )
        .expect("mode6");
        eprintln!(
            "Q={:.3} kW (EVAP 11.265)  Pout={:.1} (664.4)  x_out={:.4}  SH={:.2} (11.0)",
            r.q_total, r.p_out, r.x_out, r.sh_out
        );
        assert!(r.q_total > 5.0);
    }
}

/// The refrigerant cannot leave warmer than the air that heats it. Within the
/// 0.5 K solver tolerance on the superheat, the target is still accepted.
pub(crate) fn check_outlet_below_air(air_in: AirInlet, t_sat_out_c: f64, sh_target: f64) -> Result<(), String> {
    let (t_out, t_air) = (t_sat_out_c + sh_target, air_in.t - 273.15);
    if t_out > t_air + 0.5 {
        return Err(format!(
            "no solution: the outlet temperature asked for (Tsat + superheat = {t_out:.1} °C) is above the air temperature ({t_air:.1} °C)"
        ));
    }
    Ok(())
}

/// Bracketed root of an increasing function: negative at `lo`, positive at
/// `hi`. A side without a value is one where only the sign is known (the
/// evaluation failed, or was not run).
struct Bracket {
    lo: (f64, Option<f64>),
    hi: (f64, Option<f64>),
    /// Width when it was last halved, and proposals since then.
    width: f64,
    slow: u32,
    last_side: i8,
}

impl Bracket {
    fn new(lo: f64, hi: f64) -> Self {
        Self { lo: (lo, None), hi: (hi, None), width: f64::INFINITY, slow: 0, last_side: 0 }
    }

    fn width(&self) -> f64 {
        self.hi.0 - self.lo.0
    }

    fn set_lo(&mut self, x: f64, y: Option<f64>) {
        self.lo = (x, y);
        // Illinois: an end kept twice in a row loses half of its weight.
        if self.last_side == -1 && y.is_some() {
            self.hi.1 = self.hi.1.map(|v| 0.5 * v);
        }
        self.last_side = -1;
    }

    fn set_hi(&mut self, x: f64, y: Option<f64>) {
        self.hi = (x, y);
        if self.last_side == 1 && y.is_some() {
            self.lo.1 = self.lo.1.map(|v| 0.5 * v);
        }
        self.last_side = 1;
    }

    /// Next point: false position when both ends have a value, bisection
    /// otherwise or when the bracket shrinks too slowly.
    fn next(&mut self) -> f64 {
        let w = self.width();
        if w <= 0.5 * self.width {
            self.width = w;
            self.slow = 0;
        } else {
            self.slow += 1;
        }
        match (self.lo.1, self.hi.1) {
            (Some(a), Some(b)) if self.slow < 3 && b > a => {
                let t = (-a / (b - a)).clamp(0.02, 0.98);
                self.lo.0 + t * w
            }
            _ => self.lo.0 + 0.5 * w,
        }
    }
}

/// Search on the logarithm of the flow for the root of a gap that rises with
/// it: steps away from the start value until both signs are known, then a
/// [`Bracket`].
struct FlowSearch {
    /// ln(m), m in kg/s.
    u: f64,
    step: f64,
    lo: Option<(f64, f64)>,
    hi: Option<(f64, Option<f64>)>,
    br: Option<Bracket>,
    /// Width (in ln m, per unit of gap left) under which a bracket whose
    /// upper end has failed is given up: the flow limit is reached.
    limit_width: f64,
}

impl FlowSearch {
    fn new(m: f64, limit_width: f64) -> Self {
        Self { u: m.max(1.0e-6).ln(), step: 0.3, lo: None, hi: None, br: None, limit_width }
    }

    fn m(&self) -> f64 {
        self.u.exp()
    }

    /// Takes the gap at the current flow (`None`: beyond the flow limit) and
    /// moves to the next one; false when there is nothing left to search.
    fn advance(&mut self, y: Option<f64>) -> bool {
        let u = self.u;
        if let Some(b) = self.br.as_mut() {
            match y {
                Some(v) if v < 0.0 => b.set_lo(u, y),
                _ => b.set_hi(u, y),
            }
        } else {
            match y {
                Some(v) if v < 0.0 => self.lo = Some((u, v)),
                _ => self.hi = Some((u, y)),
            }
            if let (Some((a, ya)), Some((b, yb))) = (self.lo, self.hi) {
                let mut n = Bracket::new(a, b);
                n.lo.1 = Some(ya);
                n.hi.1 = yb;
                self.br = Some(n);
            }
        }
        match self.br.as_mut() {
            // The curve is broken there.
            Some(b) if b.width() < 1.0e-4 => false,
            Some(b) if b.hi.1.is_none() && b.width() < self.limit_width * b.lo.1.map_or(1.0, |y| y.abs().max(1.0)) => false,
            Some(b) => {
                self.u = b.next();
                true
            }
            None => {
                self.u += if self.lo.is_some() { self.step } else { -self.step };
                self.step *= 1.5;
                self.step <= 4.0
            }
        }
    }
}

/// Outlet pressure (kPa) and outlet gap (K) up to which a state of
/// [`search_flow`] counts as a solution: EVAP's own tolerances.
const ACCEPT: f64 = 0.5;

/// Superheat (K) of a state at temperature `t`, pressure `p` and quality `x`,
/// continued below saturation by the quality, 50 K per unit, so that a false
/// position has a slope to follow.
pub(crate) fn superheat_or_wetness(table: &Table, t: f64, p: f64, x: f64) -> f64 {
    if x >= 1.0 {
        sat_t_p(table, p).map_or(0.0, |ts| (t - ts).max(0.0))
    } else {
        -50.0 * (1.0 - x)
    }
}

/// Outlet condition of [`search_flow`], besides the outlet pressure.
pub(crate) struct OutletGoal<'a> {
    /// Gap to the target (K), rising with the flow: positive when the outlet
    /// is too wet.
    pub gap: &'a dyn Fn(&CoilResult) -> f64,
    /// Name of the quantity, and its value against the target.
    pub name: &'a str,
    pub tell: &'a dyn Fn(&CoilResult) -> String,
}

/// Bracketed search on the mass flow, with the inlet pressure solved at each
/// flow so that the outlet pressure is `p_target` (kPa). Returns the coil
/// detail with the run.
///
/// At a fixed outlet pressure the outlet dries steadily as the flow falls (on
/// a cold coil the superheat goes from the air / Tsat difference down to zero
/// within a few percent of flow), so a bracket always closes on the solution.
/// The flow is limited upwards by the pressure drop: past that limit no inlet
/// pressure gives the outlet pressure asked for, and there is no solution when
/// the outlet is still too dry there.
///
/// Every evaluation starts afresh (no circuit flows carried over): the
/// function searched is the one that option 6 evaluates.
#[allow(clippy::too_many_arguments)]
pub(crate) fn search_flow(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_target: f64,
    goal: &OutletGoal,
    x_in: f64,
    mref_est_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    // Tolerances of the search. A result is accepted within `ACCEPT` when the
    // curve is broken there.
    const TOL_P: f64 = 0.05;
    const TOL_GAP: f64 = 0.05;

    // The outlet pressure of the coil calculation has small steps (a few
    // kPa) when the inlet pressure moves. A target inside a step is held
    // within this distance, good enough to know the side of the root; past
    // it the outlet pressure has collapsed.
    let step_p = (0.05 * p_target).max(ACCEPT);
    let p_max = sat_p(table, air_in.t).unwrap_or(table.pmax - 1.0);

    let mut n_runs = 0usize;
    let mut last_err = None;
    // Inlet pressure that holds the outlet pressure at a given flow, and the
    // coil there; `None` when the flow is beyond what the pressure drop
    // allows (no inlet pressure does).
    //
    // Outlet pressure against inlet pressure, at a fixed flow: it rises, and
    // faster than the inlet pressure. Close to the flow limit it only exists
    // in a window of inlet pressures: below, the gas runs out of pressure;
    // above, the wetter refrigerant does.
    let mut hold_p_out = |m: f64, p_guess: f64| -> Option<(f64, CoilResult)> {
        let mut br = Bracket::new(p_target, p_max);
        let mut best: Option<(f64, CoilResult)> = None;
        let off = |r: &CoilResult| (r.p_out - p_target).abs();
        let mut p = p_guess.min(p_max).max(p_target);
        let mut scan = 0.015 * p;
        for _ in 0..40 {
            n_runs += 1;
            let d = match evaluate_x(table, geo, air_in, airflow_m3h, p, m, n_sections, x_in) {
                Ok(r) => {
                    let d = r.p_out - p_target;
                    if d.abs() <= TOL_P {
                        return Some((p, r));
                    }
                    if best.as_ref().is_none_or(|(_, b)| off(&r) < off(b)) {
                        best = Some((p, r));
                    }
                    Some(d)
                }
                Err(e) => {
                    last_err = Some(e);
                    None
                }
            };
            let above = match d {
                Some(d) => d > 0.0,
                None => br.lo.1.is_some() && br.hi.1.is_none(),
            };
            if above {
                br.set_hi(p, d);
            } else {
                br.set_lo(p, d);
            }
            // An outlet pressure far above the target next to a run that
            // falls short of it: a jump, not a slope.
            let jump = br.hi.1.is_some_and(|d| br.width() < 0.02 * d);
            if jump || br.width() < 1.0e-3 {
                break;
            }
            let mid = 0.5 * (br.lo.0 + br.hi.0);
            p = match (br.lo.1, br.hi.1) {
                (Some(_), Some(_)) => br.next(),
                (Some(d), None) => {
                    let next = br.lo.0 - 1.1 * d;
                    if next < br.hi.0 {
                        next
                    } else if br.hi.0 == p_max && br.lo.0 < p_max {
                        p_max
                    } else {
                        mid
                    }
                }
                (None, Some(d)) => (br.hi.0 - 1.1 * d).max(mid),
                // Nothing but failures so far: scan upwards.
                (None, None) => {
                    let next = p + scan;
                    scan *= 1.7;
                    next.min(p_max)
                }
            };
        }
        best.filter(|(_, r)| off(r) <= step_p)
    };

    let residual = goal.gap;
    // Distance to both targets, the pressure counting beyond its tolerance.
    let miss = |r: &CoilResult| residual(r).abs() + ((r.p_out - p_target).abs() - ACCEPT).max(0.0);

    // The superheat loses about 1.5 K per percent of flow at most: the
    // further it is, the sooner it is clear that the target is not between
    // the last flow and the limit.
    let mut search = FlowSearch::new(mref_est_kg_h / 3600.0, 2.0e-3);
    let mut p_guess = p_target + 0.3 * (p_max - p_target);
    let mut best: Option<(f64, f64, CoilResult)> = None;
    for _ in 0..60 {
        let m = search.m();
        let y = match hold_p_out(m, p_guess) {
            Some((p, r)) => {
                p_guess = p;
                let y = residual(&r);
                if crate::knob_set!("RUN_TRACE") {
                    eprintln!("robust: m={m:.6} p={p:.2} Q={:.3} pout={:.2} x={:.4} gap={y:.3}", r.q_total, r.p_out, r.x_out);
                }
                let d = miss(&r);
                if best.as_ref().is_none_or(|(_, _, b)| d < miss(b)) {
                    best = Some((m, p, r));
                }
                if d <= TOL_GAP {
                    break;
                }
                Some(y)
            }
            None => {
                if crate::knob_set!("RUN_TRACE") {
                    eprintln!("robust: m={m:.6} beyond the flow limit");
                }
                None
            }
        };
        if !search.advance(y) {
            break;
        }
    }

    let Some((m, p_in, r)) = best else {
        return Err(last_err.unwrap_or_else(|| "no solution: the outlet pressure cannot be held at any flow".into()));
    };
    if residual(&r).abs() > ACCEPT {
        let kg_h = m * 3600.0;
        let (name, tell) = (goal.name, (goal.tell)(&r));
        match search.br {
            // The coil calculation itself jumps past the target (its passes
            // do not settle there): the closest state is returned, and the
            // caller sees how far it is.
            Some(b) if b.hi.1.is_some() => {}
            Some(_) => {
                return Err(format!(
                    "no solution: the pressure drop limits the flow to about {kg_h:.0} kg/h per slab, where the {name} is still {tell}"
                ))
            }
            None => return Err(format!("no solution: {name} {tell} at {kg_h:.1} kg/h per slab, the closest flow")),
        }
    }
    let run = RunResult {
        q_total: r.q_total,
        m_ref: m,
        p_in,
        t_sat_in: table.pq_flash(p_in, x_in, table.pc).map(|f| f.t).unwrap_or(0.0),
        p_out: r.p_out,
        t_out: r.t_ref_out,
        sh_out: superheat_or_wetness(table, r.t_ref_out, r.p_out, r.x_out).max(0.0),
        x_out: r.x_out,
        n_runs,
    };
    Ok((run, r))
}

/// Robust variant of option 3 ([`search_flow`] on the superheat). It does not
/// follow the trajectory of EVAP ([`solve_mode3`]).
#[allow(clippy::too_many_arguments)]
pub fn solve_mode3_robust(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    t_sat_out_c: f64,
    sh_target: f64,
    x_in: f64,
    mref_est_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let p_target = sat_p(table, t_sat_out_c + f32c(273.15))?;
    check_outlet_below_air(air_in, t_sat_out_c, sh_target)?;
    let sh = |r: &CoilResult| superheat_or_wetness(table, r.t_ref_out, r.p_out, r.x_out);
    let goal = OutletGoal {
        gap: &|r| sh_target - sh(r),
        name: "superheat",
        tell: &|r| format!("{:.1} K instead of {sh_target:.1} K", sh(r).max(0.0)),
    };
    search_flow(table, geo, air_in, airflow_m3h, p_target, &goal, x_in, mref_est_kg_h, n_sections)
}

/// Flow (kg/s) that brings the refrigerant from `p_in` to `p_out` (kPa), the
/// coil there, and the number of evaluations. The outlet pressure falls as
/// the flow rises, and a failed evaluation means that it fell too far.
#[allow(clippy::too_many_arguments)]
pub(crate) fn search_flow_between(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    p_out: f64,
    x_in: f64,
    m_est: f64,
    n_sections: usize,
) -> Result<(f64, CoilResult, usize), String> {
    let mut search = FlowSearch::new(m_est, 0.0);
    let mut best: Option<(f64, CoilResult)> = None;
    let mut last_err = None;
    let mut n_runs = 0;
    for _ in 0..60 {
        let m = search.m();
        n_runs += 1;
        let y = match evaluate_x(table, geo, air_in, airflow_m3h, p_in, m, n_sections, x_in) {
            Ok(r) => {
                let y = p_out - r.p_out;
                if best.as_ref().is_none_or(|(_, b)| y.abs() < (p_out - b.p_out).abs()) {
                    best = Some((m, r));
                }
                if y.abs() < 0.01 {
                    break;
                }
                Some(y)
            }
            Err(e) => {
                last_err = Some(e);
                None
            }
        };
        if !search.advance(y) {
            break;
        }
    }
    match best {
        Some((m, r)) => Ok((m, r, n_runs)),
        None => Err(last_err.unwrap_or_else(|| "no solution: no flow gives this pressure drop".into())),
    }
}

#[cfg(test)]
mod robust_tests {
    use super::*;

    fn solve(fluid: &str, coil: &str, (airflow, t_air_c, rh): (f64, f64, f64), t_sat_c: f64, m_est: f64) -> Result<RunResult, String> {
        let tb = Table::load(format!("data/fluids/{fluid}.evp")).expect("table");
        let geo = CoilGeometry::load(coil).expect("geom");
        let air = AirInlet { t: t_air_c + 273.15, rh, p_kpa: 98.5 };
        solve_mode3_robust(&tb, &geo, air, airflow, t_sat_c, 5.0, 0.2, m_est, 4).map(|r| r.0)
    }

    #[test]
    fn robust_id2() {
        let r = solve("R32", "tests/data/warm/HX/EVAP.dat", (500.0, -10.0, 0.9), -20.0, 150.0).expect("robust");
        eprintln!(
            "Q={:.4} (1.942)  m={:.5} (0.00850)  Pin={:.1}  Pout={:.1}  dP={:.2} (1.6)  Tout={:.2}",
            r.q_total, r.m_ref, r.p_in, r.p_out, r.p_in - r.p_out, r.t_out - 273.15
        );
        // The coil calculation jumps from 3.3 to 6.7 K here (EVAP warns too,
        // at 4.9 or 7.5 K): the closest state comes back, Q hardly moves.
        assert!((r.q_total / 1.942 - 1.0).abs() < 0.1, "Q={}", r.q_total);
        assert!((r.sh_out - 5.0).abs() < 2.0, "SH={}", r.sh_out);
    }

    /// Cold points, close to the flow limit of the coil, where a start value
    /// far off used to end in "left the property table".
    #[test]
    fn robust_does_not_depend_on_the_start_value() {
        for (fluid, tsat, dt) in [("R134a", -33.0, 9.0), ("R1234yf", -38.0, 14.0)] {
            let q = |m: f64| {
                let r = solve(fluid, "Coil1.DAT", (3000.0, tsat + dt, 0.7), tsat, m).unwrap_or_else(|e| panic!("{fluid} {tsat} m={m}: {e}"));
                assert!((r.sh_out - 5.0).abs() < 0.5, "{fluid} {tsat} m={m}: SH={}", r.sh_out);
                r.q_total
            };
            let mid = q(60.0);
            for m in [5.0, 600.0] {
                assert!((q(m) / mid - 1.0).abs() < 0.01, "{fluid} {tsat} m={m}: {} against {mid}", q(m));
            }
        }
    }

    /// The flow is limited by the pressure drop before the superheat falls
    /// to its target.
    #[test]
    fn robust_tells_the_flow_limit() {
        let e = solve("R134a", "Coil1.DAT", (3000.0, -25.0, 0.7), -42.0, 50.0).unwrap_err();
        assert!(e.contains("pressure drop limits the flow"), "{e}");
    }
}
