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
        .tp_flash(t_sat_out + sh_target, p_target, table.pc)
        .map(|f| {
            if table.fluid.eq_ignore_ascii_case("R32") && !crate::knob_set!("H_TARGET_TABLE") {
                crate::evap::eos::h_tr(t_sat_out + sh_target, 1.0 / f.vv) / table.mm
            } else if let Some(eos) = crate::evap::eos_gen::for_table(table).filter(|_| !crate::knob_set!("H_TARGET_TABLE")) {
                eos.h(t_sat_out + sh_target, 1.0 / f.vv) / table.mm
            } else {
                f.h / table.mm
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
    // NO_STALL_STOP=1 restores the full 25 external iterations.
    let mut prev_state: Option<(Vec<u64>, Vec<f64>)> = None;
    // Out-of-table runs. At strong superheat or large Δp the tube pressure
    // can fall below the table (DOE 246 after ×1.25: 247 kPa; DOE 21 after
    // the secant: 238 kPa) where EVAP falls back on REFPROP. The run that
    // follows a step is then retried with half that step (mass, then
    // pressure); a failing first run is retried at 0.8 × flow (lower bound
    // of the EVAP internal flow step), at most 5 times.
    // `NO_STEP_RETRY=1` propagates the error as before.
    let mut m_before_step: Option<f64> = None;
    let mut p_before_step: Option<f64> = None;
    let mut any_ok = false;
    let mut first_retries = 0;
    let retry = !crate::knob_set!("NO_STEP_RETRY");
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
            if stalled && !crate::knob_set!("NO_STALL_STOP") {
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
                        if !retry {
                            return Err(e);
                        }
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
                if last_coil_ok || crate::knob_set!("OLD_EXT_BOUNDS") {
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
            p_in = p_new.clamp(p_floor + 0.25, p_max - 0.25);
        }
        // External mass flow update (secant on superheat).
        // Enthalpies of the last run, as EVAP (`OLD_EXT_BOUNDS=1`
        // recomputes h_in at the updated P_in, as the port used to).
        let (h_in, h_out) = if crate::knob_set!("OLD_EXT_BOUNDS") {
            let h_in = h_at_px(table, p_in, x_in)?;
            (h_in, h_in + last_q / (m * n_circ))
        } else {
            (last_h_in, last_h_out)
        };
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
            // here. `NO_DP_STOP=1` keeps iterating as EVAP does.
            if p_in - last_p_out > last_p_out && !crate::knob_set!("NO_DP_STOP") {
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
            if crate::knob_set!("OLD_EXT_BOUNDS") {
                if d_sh > 0.0 && m_min <= m {
                    m_min = m;
                }
                if d_sh < 0.0 && last_sh > 0.0 && m <= m_max {
                    m_max = m;
                }
            }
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

/// Robust variant of option 3: nested bisection on (P_in, m).
///
/// Recovers the same physical solution as [`solve_mode3`] but without following its
/// numerical trajectory.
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
) -> Result<RunResult, String> {
    let _flow_guard = crate::evap::core::FlowStateGuard::begin();
    let t_sat_out = t_sat_out_c + f32c(273.15);
    let p_target = sat_p(table, t_sat_out)?;
    let p_max = sat_p(table, air_in.t).unwrap_or(table.pmax - 1.0);
    let n_circ = geo.circuits.len().max(1) as f64;

    let m_est = (mref_est_kg_h / 3600.0) / n_circ;
    let mut m_lo = 1.0e-6;
    let mut m_hi = (m_est * 4.0).max(1.0e-4);

    let eval = |m: f64, p: f64| -> Result<(f64, f64, f64, f64), String> {
        let r = evaluate_x(
            table,
            geo,
            air_in,
            airflow_m3h,
            p,
            m * n_circ,
            n_sections,
            x_in,
        )?;
        let t_sat = sat_t_p(table, r.p_out).unwrap_or(t_sat_out);
        let sh = if r.x_out >= 1.0 {
            (r.t_ref_out - t_sat).max(0.0)
        } else {
            0.0
        };
        Ok((r.q_total, r.p_out, r.t_ref_out, sh))
    };

    // Search for an upper mass flow bound such that SH < target.
    for _ in 0..8 {
        let (_, _, _, sh) = eval(m_hi, p_max)?;
        if sh < sh_target {
            break;
        }
        m_hi *= 2.0;
    }

    let mut last = (0.0, p_target, t_sat_out, 0.0, 0.0, p_target);
    // On limiting cases (dryout in the last tube), SH(m, p)
    // has a cliff finer than the bisection resolution:
    // the bisection can then alternate between two states on either side
    // (case id2, "warning" on the EVAP side: 4.88 K / 7.54 K). We keep the
    // best state seen (|SH − target|, then |P_out − target}) instead of the
    // last one, so as not to return an oscillation.
    let mut best = last;
    let mut best_score = f64::INFINITY;
    for _outer in 0..25 {
        let m = 0.5 * (m_lo + m_hi);
        let mut p_lo = p_target;
        let mut p_hi = p_max;
        let mut r = (0.0, p_target, t_sat_out, 0.0);
        for _ in 0..20 {
            let p = 0.5 * (p_lo + p_hi);
            r = eval(m, p)?;
            if r.1 < p_target {
                p_lo = p;
            } else {
                p_hi = p;
            }
            if (r.1 - p_target).abs() < 0.05 {
                break;
            }
        }
        let p_in = 0.5 * (p_lo + p_hi);
        if crate::knob_set!("RUN_TRACE") {
            eprintln!(
                "robust: m={m:.6} p={p_in:.1} Q={:.3} pout={:.1} sh={:.3}",
                r.0, r.1, r.3
            );
        }
        last = (m, p_in, r.2, r.3, r.0, r.1);
        let score = ((r.3 - sh_target) / 0.5).powi(2) + ((r.1 - p_target) / 0.5).powi(2);
        if score < best_score {
            best_score = score;
            best = last;
        }
        if (r.3 - sh_target).abs() < 0.05 {
            best = last;
            break;
        }
        if r.3 > sh_target {
            m_lo = m;
        } else {
            m_hi = m;
        }
    }
    let (m, p_in, t_out, sh_out, q, p_out) = if best_score < f64::INFINITY { best } else { last };
    if (sh_out - sh_target).abs() > 0.5 {
        return Err(format!(
            "SH not converged: {sh_out:.3} K instead of {sh_target:.3}"
        ));
    }
    if (p_out - p_target).abs() > 0.5 {
        return Err(format!(
            "pressure not converged: {p_out:.2} instead of {p_target:.2}"
        ));
    }
    Ok(RunResult {
        q_total: q,
        m_ref: m * n_circ,
        p_in,
        t_sat_in: table
            .pq_flash(p_in, x_in, table.pc)
            .map(|f| f.t)
            .unwrap_or(0.0),
        p_out,
        t_out,
        sh_out,
        x_out: 1.0,
        n_runs: 25,
    })
}

#[cfg(test)]
mod robust_tests {
    use super::*;

    #[test]
    fn robust_id2() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let r = solve_mode3_robust(
            &tb,
            &geo,
            AirInlet {
                t: 263.15,
                rh: 0.90,
                p_kpa: 98.5,
            },
            500.0,
            -20.0,
            5.0,
            0.2,
            150.0,
            4,
        )
        .expect("robust");
        eprintln!(
            "Q={:.4} (1.942)  m={:.5} (0.00850)  Pin={:.1}  Pout={:.1}  dP={:.2} (1.6)  Tair_out={:.2} (-19.2)",
            r.q_total, r.m_ref, r.p_in, r.p_out, r.p_in - r.p_out, r.t_out
        );
        assert!(r.q_total > 0.5);
    }
}
