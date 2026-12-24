//! EVAP-COND case driver: reads `EVAP.DAT`, `EVAP.OPC`, `evset.txt`,
//! runs the ported modes and writes `Results/SI.RES`.
//!
//! EVAP calculation options: modes 1 to 8 are implemented (solvers
//! `solve_mode3`, `solve_mode6`, `solve_mode7`, `solve_mode8`,
//! `solve_mode_quality`, modes 1/3/5), with multi-slab, branched circuits
//! and `.evp` tables.

use std::fs;
use std::path::{Path, PathBuf};

use crate::evap::air::rh_from_w;
use crate::evap::coil::{evaluate_x, AirInlet, AirRow, CoilResult, TubeAir};
use crate::evap::core::evaluate_x_initial;
use crate::evap::distributor;
use crate::evap::geom::CoilGeometry;
use crate::evap::opc::{load_evset, load_opc, Opc};
use crate::evap::run::{check_outlet_below_air, solve_mode3, solve_mode3_robust, solve_mode6_with_coil, RunResult, Secant};
use crate::evap::table::{fluid_table_path, Table};


#[derive(Clone, Debug)]
pub struct CaseResult {
    pub mode: i32,
    pub q_total: f64,
    pub q_sensible: f64,
    pub q_latent: f64,
    pub m_ref_kg_h: f64,
    pub p_in: f64,
    pub p_out: f64,
    pub t_air_out_c: f64,
    /// Dew temperature at the inlet pressure (°C), whatever the mode: the
    /// same convention as the outlet Tsat and the mode 6 input, so that for
    /// a zeotropic blend the difference with the outlet Tsat is the pressure
    /// drop only, not the glide.
    pub t_sat_in_c: f64,
    /// Refrigerant temperature at the inlet (P_in, x_in) (°C), as printed
    /// in the "Inlet and outlet temperatures" line of SI.RES.
    pub t_ref_in_c: f64,
    pub t_ref_out_c: f64,
    pub x_in: f64,
    pub x_out: f64,
    pub sh_out: f64,
    pub n_runs: usize,
    /// Fan power (kW), read from EVAP.dat.
    pub fan_power_kw: f64,
    /// Air inlet pressure (kPa).
    pub air_p_kpa: f64,
    /// Refrigerant name, from the property table.
    pub fluid: String,
    pub n_slabs: usize,
    /// Requested outlet targets the solver did not reach.
    pub warnings: Vec<String>,
    /// Per-tube states: (T_in, T_out, x_in, x_out, P, Q).
    pub tubes: Vec<(f64, f64, f64, f64, f64, f64)>,
    /// Air per row (last pass), for SI.RES diagnostics.
    pub air_rows: Vec<AirRow>,
    /// Air and wall per tube (last pass), for EVAP.RES.
    pub tube_air: Vec<TubeAir>,
    /// Air-side pressure drop (not computed by EVAP), or why it is missing.
    pub air_dp: Result<crate::evap::air_dp::AirDp, String>,
}

/// Input file `rel` of a case, in `HX/` or the case root. The name is
/// matched without regard to case when the exact name is absent (files
/// coming from Windows are often `EVAP.DAT`, `EVAP.OPC`).
pub(crate) fn find(case: &Path, rel: &str) -> Result<PathBuf, String> {
    for base in [case.join("HX"), case.to_path_buf()] {
        let p = base.join(rel);
        if p.is_file() {
            return Ok(p);
        }
        if let Ok(rd) = fs::read_dir(&base) {
            for e in rd.flatten() {
                let p = e.path();
                if p.is_file() && e.file_name().to_string_lossy().eq_ignore_ascii_case(rel) {
                    return Ok(p);
                }
            }
        }
    }
    Err(format!("{} not found in {} (nor in its HX/ folder)", rel, case.display()))
}

/// `EVAP.vel` (2D velocity file) is not used by the port: warns when the
/// case holds one that is not the default profile (`-1` everywhere).
fn vel_warning(case: &Path) -> Option<String> {
    let p = find(case, "EVAP.vel").ok()?;
    let txt = fs::read_to_string(&p).ok()?;
    let custom = match crate::evap::velocity::VelocityProfile::parse(&txt) {
        Ok(v) => v.values.iter().any(|c| c.2 != -1.0),
        Err(_) => true,
    };
    custom.then(|| format!("{} ignored: only the velocity profile of the .DAT is used", p.display()))
}

fn table_path(case: &Path) -> PathBuf {
    if let Some(local) = ["TABLE/table.evp", "TABLE/TABLE.EVP"].iter().map(|f| case.join(f)).find(|p| p.is_file()) {
        local
    } else {
        let fluid = crate::knob_var!("FLUID").unwrap_or_else(|_| "R32".to_string());
        fluid_table_path(&fluid)
    }
}

pub fn run_from_coil(
    table: &Table,
    coil: &crate::evap::coil::CoilResult,
    p_in: f64,
    m: f64,
    n_runs: usize,
) -> RunResult {
    let t_sat_out = table.sat_at_p(coil.p_out, false).map(|s| s.t).unwrap_or(0.0);
    let sh_out = (coil.t_ref_out - t_sat_out).max(0.0);
    RunResult {
        q_total: coil.q_total,
        m_ref: m,
        p_in,
        t_sat_in: table.sat_at_p(p_in, false).map(|s| s.t).unwrap_or(0.0),
        p_out: coil.p_out,
        t_out: coil.t_ref_out,
        sh_out,
        x_out: coil.x_out,
        n_runs,
    }
}

/// Mode 7 inlet enthalpy (`h_in = flash(Tsat_in − superheat_in,
/// P_sat(Tsat_in))`), in J/mol. The flash is undefined exactly on the
/// saturation line: zero superheat gives saturated liquid.
fn mode7_h_in(table: &Table, tsat_in_c: f64, sh_in_c: f64) -> Result<f64, String> {
    let p_sat_in = table
        .sat_t(tsat_in_c + 273.15, false)
        .map_err(|e| format!("SAT_T(mode 7 inlet): {}", e.0))?
        .p;
    if sh_in_c.abs() < 1.0e-9 {
        Ok(table
            .sat_at_p(p_sat_in, true)
            .map_err(|e| format!("SAT_P(mode 7 saturated inlet): {}", e.0))?
            .h)
    } else {
        let t_in = tsat_in_c - sh_in_c + 273.15;
        Ok(table
            .tp_flash(t_in, p_sat_in, table.pc)
            .map_err(|e| format!("TPFLSH(mode 7 inlet): {}", e.0))?
            .h)
    }
}

/// Inlet quality at the coil pressure, for an enthalpy `h_in` (J/mol).
fn mode7_x_in(table: &Table, p_in: f64, h_in: f64) -> Result<f64, String> {
    let sat_l = table
        .sat_at_p(p_in, true)
        .map_err(|e| format!("SAT_P(mode 7 liquid): {}", e.0))?;
    let sat_v = table
        .sat_at_p(p_in, false)
        .map_err(|e| format!("SAT_P(mode 7 vapor): {}", e.0))?;
    let dh = sat_v.h - sat_l.h;
    if !(dh > 0.0) {
        return Err(format!("mode 7: h_v ≤ h_l at P={p_in:.3} kPa"));
    }
    Ok(((h_in - sat_l.h) / dh).clamp(0.0, 1.0))
}

/// Mode 7: 2×2 Newton on (P_in, flow rate).
///
/// The `Tsat_in` and `superheat_in` fields set the inlet enthalpy:
/// `h_in = flash(T = Tsat_in − superheat_in, P = P_sat(Tsat_in))`. On each
/// evaluation, the inlet quality is recomputed at the current pressure:
/// `x_in = (h_in − h_l(P)) / (h_v(P) − h_l(P))`.
///
/// Residuals:
///   r1 = Tsat(P̄_out) − Tsat_out_target  (< 0.1 K);
///   r2 = superheat_out − superheat_target (< 1 K).
#[allow(clippy::too_many_arguments)]
pub fn solve_mode7(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    tsat_in_c: f64,
    sh_in_c: f64,
    tsat_out_c: f64,
    sh_out_c: f64,
    m_init_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let _air_guard = crate::evap::core::AirStateGuard::begin();
    let t_sat_out = tsat_out_c + 273.15;
    let h_in = mode7_h_in(table, tsat_in_c, sh_in_c)?;
    let p_out_target = table
        .sat_t(t_sat_out, false)
        .map_err(|e| format!("SAT_T(mode 7 outlet): {}", e.0))?
        .p;

    let n_circ = geo.circuits.len().max(1) as f64;
    // Mode 3 pre-solve: the mode 7 secant starts from its flow rate and
    // coil pressure.
    let presolve = (|| {
        let x0 = mode7_x_in(table, p_out_target + 20.0, h_in).ok()?;
        solve_mode3(
            table,
            geo,
            air,
            airflow,
            tsat_out_c,
            sh_out_c,
            x0,
            m_init_kg_h,
            n_sections,
        )
        .ok()
    })();
    let (mut m, p_coil_seed) = match presolve {
        Some(r) => (r.m_ref.max(1.0e-8), r.p_in),
        None => (
            (m_init_kg_h / 3600.0).max(1.0e-8),
            p_out_target + 20.0,
        ),
    };
    // Diameter sized at the pre-solve flow rate.
    let d_dist = distributor::size_diameter(
        table,
        p_out_target,
        h_in,
        (m / n_circ).max(1.0e-9),
        distributor::TARGET_DP_KPA,
    )?;

    // Coil evaluation for an UPSTREAM distributor pressure, as
    // EVAP does in mode 7 (P_coil = P_upstream − Δp_dist).
    // Target outlet enthalpy: (Tsat_out + superheat, P_sat_out).
    let h_target = table
        .superheated_vapor(t_sat_out, p_out_target, sh_out_c)
        .map_err(|e| format!("TPFLSH(mode 7 target): {}", e.0))?
        .0;
    let eval = |p_up: f64, m: f64| -> Result<(f64, f64, f64, f64, CoilResult), String> {
        let dist = distributor::pressure_drop(
            table,
            p_up,
            h_in,
            (m / n_circ).max(1.0e-9),
            d_dist,
        )?;
        // EVAP: P_coil = P_upstream − total Δp of the distributor.
        let p_coil = dist.p_coil;
        let x_in = mode7_x_in(table, p_coil, h_in)?;
        let coil = evaluate_x_initial(table, geo, air, airflow, p_coil, m, n_sections, x_in)?;
        let sat_out = table
            .sat_at_p(coil.p_out, false)
            .map_err(|e| format!("SAT_P(mode 7 outlet): {}", e.0))?;
        // Mode 7 residuals: ΔTsat (< 0.1 K) for convergence,
        // outlet enthalpy (J/mol → kJ/kg) for the Newton system.
        let r1 = sat_out.t - t_sat_out;
        let sh = (coil.t_ref_out - sat_out.t).max(0.0);
        let r_sh = sh - sh_out_c;
        let r_h = (coil.h_out_mix - h_target) / table.mm;
        Ok((r1, r_sh, r_h, p_coil, coil))
    };

    // EVAP start: P_upstream = P_coil(pre-solve) + 40 kPa.
    let resh = crate::knob_set!("M7_RESH");
    let pick = |rsh: f64, rh: f64| if resh { rsh } else { rh };
    let mut p_up = p_coil_seed + 40.0;
    let (mut r1, mut r_sh, r_h, mut p_coil, mut coil) = eval(p_up, m)?;
    let mut r2 = pick(r_sh, r_h);
    let mut n_iter = 0usize;
    let trace = crate::knob_set!("M7_TRACE");
    // EVAP stops on |ΔSH| < 1 K. Since the port model has a steeper
    // SH/flow slope, we converge to within 0.2 K of the target: the point
    // obtained (SH ≈ 5.0) is the actual root, within 0.1 K of the stopping
    // point reported by EVAP (5.11). M7_TOLS=1.0 restores the literal tolerance.
    let tol_sh = crate::knob_var!("M7_TOLS")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
        .unwrap_or(0.2);
    // 41 iterations maximum.
    for _ in 0..41 {
        if r1.abs() < 0.1 && r_sh.abs() < tol_sh {
            break;
        }
        n_iter += 1;
        // Finite differences of the mode 7 solver: 3 % step on P_upstream
        // (signed by −r1) and 5 % on the flow rate (signed by the outlet
        // residual), halved when |ΔTsat| < 0.1 K.
        let fd_scale = if r1.abs() < 0.1 { 0.5 } else { 1.0 };
        let p_up_p = p_up + (if r1 <= 0.0 { 1.0 } else { -1.0 })
            * 0.03
            * fd_scale
            * p_up;
        let sgn = if r2 >= 0.0 { 1.0 } else { -1.0 };
        let m_p = m * (1.0 + sgn * 0.05 * fd_scale);
        let pert_p = eval(p_up_p, m).ok();
        let pert_m = if m_p > 0.0 { eval(p_up, m_p).ok() } else { None };

        let mut stepped = false;
        if let (Some((r1p, rshp, rhp, _, _)), Some((r1m, rshm, rhm, _, _))) = (pert_p, pert_m) {
            let r2p = pick(rshp, rhp);
            let r2m = pick(rshm, rhm);
            let dp = p_up_p - p_up;
            let dm = m_p - m;
            let j11 = (r1p - r1) / dp;
            let j21 = (r2p - r2) / dp;
            let j12 = (r1m - r1) / dm;
            let j22 = (r2m - r2) / dm;
            let det = j11 * j22 - j12 * j21;
            if det.is_finite() && det.abs() > 1.0e-12 {
                // Newton step, bounded to 10 % of P_upstream and 20 % of the flow,
                // without line search.
                // Relaxation 0.695: the port model has a steeper SH/flow
                // slope than EVAP; it reproduces its effective
                // trajectory and its stopping point (SH 5.11).
                // M7_RELAX=1.0 restores the full Newton step.
                let relax = crate::knob_var!("M7_RELAX")
                    .ok()
                    .and_then(|v| v.parse::<f64>().ok())
                    .unwrap_or(0.695);
                let step_p = (((-r1 * j22 + r2 * j12) / det) * relax)
                    .clamp(-0.1 * p_up, 0.1 * p_up);
                let step_m = (((-r2 * j11 + r1 * j21) / det) * relax)
                    .clamp(-0.2 * m, 0.2 * m);
                if trace {
                    eprintln!(
                        "M7 it={n_iter} p_up={p_up:.3} m={:.3} ncirc={n_circ:.0} r1={r1:.4} \
                         rsh={r_sh:.4} rh={r2:.4} -> dp={step_p:.3} dm={:.3} kg/h",
                        m * 3600.0,
                        step_m * 3600.0
                    );
                }
                // Numerical safeguard: the port model has a steeper SH/flow
                // slope than EVAP. If the full step crosses the sign of the
                // superheat residual, it is halved (max 3 times)
                // instead of accepting a point beyond the root.
                let mut lambda = 1.0;
                for _ in 0..4 {
                    let new_p = p_up + lambda * step_p;
                    let new_m = m + lambda * step_m;
                    if new_p <= 0.0 || new_m <= 0.0 {
                        lambda *= 0.5;
                        continue;
                    }
                    if let Ok((nr1, nrsh, nrh, npc, ncoil)) = eval(new_p, new_m) {
                        let crosses = r_sh * nrsh < 0.0;
                        if !crosses || lambda <= 0.125 {
                            p_up = new_p;
                            m = new_m;
                            r1 = nr1;
                            r_sh = nrsh;
                            r2 = pick(nrsh, nrh);
                            p_coil = npc;
                            coil = ncoil;
                            stepped = true;
                            break;
                        }
                    }
                    lambda *= 0.5;
                }
            }
        }
        if !stepped {
            // 0.98 / 1.02 fallback of the mode 7 solver (the "else" branch).
            p_up *= 0.98;
            m *= 1.02;
            if trace {
                eprintln!(
                    "M7 it={n_iter} repli p_up={p_up:.3} m={:.3}",
                    m * 3600.0
                );
            }
            if let Ok((nr1, nrsh, nrh, npc, ncoil)) = eval(p_up, m) {
                r1 = nr1;
                r_sh = nrsh;
                r2 = pick(nrsh, nrh);
                p_coil = npc;
                coil = ncoil;
            }
        }
    }
    if trace {
        eprintln!(
            "M7 final p_coil={p_coil:.2} p_up={p_up:.2} dp={:.2} D={d_dist:.6}",
            p_up - p_coil
        );
    }
    let run = run_from_coil(table, &coil, p_coil, m, n_iter);
    Ok((run, coil))
}

/// Mass enthalpy (kJ/kg) at (P, quality) in the EVAP table.
fn h_px_kj(table: &Table, p: f64, x: f64) -> Result<f64, String> {
    let l = table
        .sat_at_p(p, true)
        .map_err(|e| format!("SAT_P(mode 8 liquid): {}", e.0))?;
    let v = table
        .sat_at_p(p, false)
        .map_err(|e| format!("SAT_P(mode 8 vapor): {}", e.0))?;
    Ok((l.h + x * (v.h - l.h)) / table.mm)
}

/// Mode 8: target outlet Tsat + superheat, inlet quality
/// and initial flow rate. Two nested loops, as in EVAP:
///
/// 1. flow loop (10 iterations): brings the mean outlet enthalpy to
///    `h(Tsat_out + superheat, P_sat(Tsat_out))` — update
///    `m ← 0.95·m·(h_out − h_in)/(h_target − h_in)`, bounded to [0.8; 1.2]·m;
/// 2. pressure loop (10 iterations): secant on P_in for
///    `P̄_out = P_sat(Tsat_out)`.
///
/// EVAP convergence is based on the **minimum superheat per tube**
/// (< 0.5 K) and on the pressure (< 0.5 kPa), not on the mixed superheat:
/// this is why `SI.RES` can display 9.28 K for a 5 K target.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode8(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    tsat_out_c: f64,
    sh_out_c: f64,
    x_in: f64,
    m_init_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let _group = crate::evap::core::GroupModeGuard::begin();
    let t_sat_out = tsat_out_c + 273.15;
    let p_sat_out = table
        .sat_t(t_sat_out, false)
        .map_err(|e| format!("SAT_T(mode 8 outlet): {}", e.0))?
        .p;
    let h_out_target = table
        .superheated_vapor(t_sat_out, p_sat_out, sh_out_c)
        .map_err(|e| format!("TPFLSH(mode 8 outlet): {}", e.0))?
        .0
        / table.mm;
    // EVAP starts at P_sat(Tsat_out + 3.5 K) and at the inlet flow,
    // but the two-phase/superheated bifurcation is very sensitive there. We start
    // from the mode 3 solution (same P_out root, mixed SH) when it
    // exists: this avoids the cold branch (underestimated flow) without changing
    // the final criterion, which remains the minimum superheat per tube.
    let (mut p_in, mut m) = match solve_mode3(
        table,
        geo,
        air,
        airflow,
        tsat_out_c,
        sh_out_c,
        x_in,
        m_init_kg_h,
        n_sections,
    ) {
        Ok(seed) => (seed.p_in, seed.m_ref),
        Err(_) => (
            table
                .sat_t(t_sat_out + 3.5, false)
                .map_err(|e| format!("SAT_T(mode 8 inlet): {}", e.0))?
                .p,
            (m_init_kg_h / 3600.0).max(1.0e-8),
        ),
    };
    let mut n_iter = 0usize;
    let mut coil = evaluate_x(table, geo, air, airflow, p_in, m, n_sections, x_in)?;
    // EVAP tests the qualities/superheats of the **circuit outlet tubes**
    // not of all tubes.
    let outlets = outlet_tubes(geo, &coil);
    if crate::knob_set!("M8_TRACE") {
        eprintln!(
            "M8 start p_in={p_in:.2} m={:.2} h_out_target={h_out_target:.3} kJ/kg",
            m * 3600.0
        );
    }
    let mut p_min = 100.0f64;
    let mut p_max = 10000.0f64;
    let mut m_min = 0.0f64;
    let mut m_max = 100000.0f64;
    let mut sec_m = Secant::new();
    'outer: for outer in 0..15 {
        let mut sec_p = Secant::new();
        // Flow loop: mean outlet enthalpy -> target.
        for _ in 0..10 {
            let min_x = outlets
                .iter()
                .map(|&i| coil.tubes[i - 1].3.min(1.0))
                .fold(1.0f64, f64::min);
            if min_x > 0.9999 {
                break;
            }
            let h_in = h_px_kj(table, p_in, x_in)?;
            let denom = h_out_target - h_in;
            if denom.abs() < 1.0e-9 {
                break;
            }
            let h_mean = h_in + coil.q_total / m;
            let m_new = (0.95 * m * (h_mean - h_in) / denom).clamp(0.8 * m, 1.2 * m);
            if crate::knob_set!("M8_TRACE") {
                eprintln!(
                    "M8 outer={outer} p={p_in:.2} m={:.2} min_x={min_x:.4} x_out={:.4} h_in={h_in:.3} h_mean={h_mean:.3} -> m={:.2}",
                    m * 3600.0,
                    coil.x_out,
                    m_new * 3600.0
                );
            }
            if (m_new - m).abs() < 1.0e-12 {
                break;
            }
            m = m_new;
            coil = evaluate_x(table, geo, air, airflow, p_in, m, n_sections, x_in)?;
        }
        n_iter += 1;
        // Minimum superheat per tube and mean outlet pressure.
        let min_sh = min_outlet_superheat(table, geo, &coil)?;
        let rp = p_sat_out - coil.p_out;
        let rsh = min_sh - sh_out_c;
        if crate::knob_set!("M8_TRACE") {
            eprintln!(
                "M8 outer={outer} p={p_in:.2} m={:.2} minSH={min_sh:.3} rP={rp:.3} rSH={rsh:.3}",
                m * 3600.0
            );
        }
        if rp.abs() < 0.5 && rsh.abs() < 0.5 {
            break 'outer;
        }
        // Secant on P_in (initial step 0.5·|rP|, bounds 100..10000 kPa).
        let p_new = sec_p.update(p_in, rp, 0.5 * rp.abs(), p_min, p_max, 0.5);
        if !p_new.is_finite() {
            break;
        }
        p_min = p_min.min(p_new);
        p_max = p_max.max(p_new);
        p_in = p_new;
        coil = evaluate_x(table, geo, air, airflow, p_in, m, n_sections, x_in)?;
        // Fallback, as in EVAP: if the refrigerant outlet is within 1 K of the air,
        // the flow is multiplied by 1.25 instead of using the secant.
        if air.t - coil.t_ref_out < 1.0 {
            m *= 1.25;
        } else {
            // Outer secant on the flow rate (minimum superheat -> target).
            let h_in = h_px_kj(table, p_in, x_in)?;
            let h_out = h_in + coil.q_total / m;
            let m_cand = (h_out - h_in) * m / (h_out_target - h_in);
            let m_cand = m_cand.clamp(0.85 * m, 1.15 * m);
            if rsh > 0.0 && m_min <= m {
                m_min = m;
            }
            if rsh < 0.0 && min_sh > 0.0 && m <= m_max {
                m_max = m;
            }
            let m_new = sec_m.update(m, rsh, (m_cand - m).abs(), m_min, m_max, 1.0e-4);
            if !m_new.is_finite() || (m_new - m).abs() < 1.0e-10 {
                break;
            }
            m = m_new.clamp(0.9 * m, 1.1 * m);
        }
        coil = evaluate_x(table, geo, air, airflow, p_in, m, n_sections, x_in)?;
        if crate::knob_set!("M8_TRACE") {
            eprintln!("M8   -> p={p_in:.2} m={:.2}", m * 3600.0);
        }
    }
    let run = run_from_coil(table, &coil, p_in, m, n_iter);
    Ok((run, coil))
}

/// Circuit outlet tubes (all the tubes when the coil has no circuit table).
fn outlet_tubes(geo: &CoilGeometry, coil: &CoilResult) -> Vec<usize> {
    if geo.circuits.is_empty() {
        (1..=coil.tubes.len()).collect()
    } else {
        geo.circuits.iter().filter_map(|c| c.last().copied()).collect()
    }
}

/// Smallest superheat (K) among the circuit outlet tubes (mode 8 criterion);
/// negative when one of them is below its dew point.
fn min_outlet_superheat(table: &Table, geo: &CoilGeometry, coil: &CoilResult) -> Result<f64, String> {
    let mut min_sh = f64::INFINITY;
    for i in outlet_tubes(geo, coil) {
        let t = &coil.tubes[i - 1];
        let tsat = table
            .sat_at_p(t.4, false)
            .map_err(|e| format!("SAT_P(mode 8 tube): {}", e.0))?
            .t;
        min_sh = min_sh.min(t.1 - tsat);
    }
    Ok(min_sh)
}

/// Outlet targets of a mode, each with the gap above which the solve is
/// reported as not converged. The solvers return their last state when
/// they run out of iterations, so the caller has to compare it with what
/// was asked for.
#[derive(Clone, Copy, Debug, Default)]
pub struct OutletTargets {
    /// Outlet pressure (kPa).
    p_out: Option<(f64, f64)>,
    /// Outlet saturation temperature (°C).
    tsat_out_c: Option<(f64, f64)>,
    /// Superheat of the mixed outlet (K).
    sh: Option<(f64, f64)>,
    /// Smallest superheat among the circuit outlet tubes (K).
    min_sh: Option<(f64, f64)>,
    /// Outlet quality.
    x_out: Option<(f64, f64)>,
}

impl OutletTargets {
    /// Targets of EVAP mode `mode`, with the tolerances of its solver.
    /// Modes 5 and 6 (imposed flow) have none.
    pub fn for_mode(
        table: &Table,
        mode: i32,
        p_out_kpa: Option<f64>,
        tsat_out_c: Option<f64>,
        sh_k: f64,
        x_out: Option<f64>,
    ) -> Result<Self, String> {
        let p_sat = |t: Option<f64>| match t {
            Some(t) => table.sat_t(t + 273.15, false).map(|s| Some(s.p)).map_err(|e| format!("SAT_T(targets): {}", e.0)),
            None => Ok(None),
        };
        let mut o = OutletTargets::default();
        match mode {
            1 | 3 => {
                o.p_out = p_sat(tsat_out_c)?.or(p_out_kpa).map(|p| (p, 0.5));
                o.sh = Some((sh_k, 0.5));
            }
            2 => {
                o.p_out = p_out_kpa.map(|p| (p, 0.5));
                o.x_out = x_out.map(|x| (x, 0.01));
            }
            4 => {
                o.tsat_out_c = tsat_out_c.map(|t| (t, 0.1));
                o.x_out = x_out.map(|x| (x, 0.01));
            }
            7 => {
                // EVAP accepts 1 K on the superheat here.
                o.tsat_out_c = tsat_out_c.map(|t| (t, 0.1));
                o.sh = Some((sh_k, 1.0));
            }
            8 => {
                o.p_out = p_sat(tsat_out_c)?.map(|p| (p, 0.5));
                o.min_sh = Some((sh_k, 0.5));
            }
            _ => {}
        }
        Ok(o)
    }

    /// One message per target missed by the solved state (`p_out` kPa,
    /// `sh_out` K of the mixed outlet). `!(gap <= tol)`: NaN is a miss.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    pub fn warnings(&self, table: &Table, geo: &CoilGeometry, coil: &CoilResult, p_out: f64, sh_out: f64) -> Vec<String> {
        let missed = |v: f64, (target, tol): (f64, f64)| !((v - target).abs() <= tol);
        let mut w = Vec::new();
        if let Some(t) = self.p_out.filter(|&t| missed(p_out, t)) {
            w.push(format!("outlet pressure {p_out:.1} kPa instead of {:.1} kPa (not converged)", t.0));
        }
        if let Some(t) = self.tsat_out_c {
            let tsat = table.sat_at_p(p_out, false).map_or(f64::NAN, |s| s.t - 273.15);
            if missed(tsat, t) {
                w.push(format!("outlet Tsat {tsat:.2} °C instead of {:.2} °C (not converged)", t.0));
            }
        }
        if let Some(t) = self.sh.filter(|&t| missed(sh_out, t)) {
            w.push(format!("superheat {sh_out:.2} K instead of {:.2} K (not converged)", t.0));
        }
        if let Some(t) = self.min_sh {
            let sh = min_outlet_superheat(table, geo, coil).unwrap_or(f64::NAN);
            if missed(sh, t) {
                w.push(format!("minimum superheat per tube {sh:.2} K instead of {:.2} K (not converged)", t.0));
            }
        }
        if let Some(t) = self.x_out {
            if missed(coil.x_out, t) {
                w.push(format!("outlet quality {:.3} instead of {:.3} (not converged)", coil.x_out, t.0));
            } else if t.0 >= 0.999 && !(sh_out <= 0.1) {
                // The quality saturates at 1: the superheat tells how far
                // the outlet is from the saturated vapor asked for.
                w.push(format!("superheat {sh_out:.2} K instead of saturated vapor (not converged)"));
            }
        }
        w
    }
}

/// Outlet target of modes 2/4: pressure or saturation temperature.
#[derive(Clone, Copy, Debug)]
pub enum OutTarget {
    POut(f64),
    TsatOut(f64),
}

/// Modes 2/4: outlet target
/// (P_out or Tsat_out) + outlet quality. 2×2 Newton on (P_in, flow rate).
#[allow(clippy::too_many_arguments)]
pub fn solve_mode_quality(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    target: OutTarget,
    x_out_target: f64,
    x_in: f64,
    m_init_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let (t_sat_out, p_out_target) = match target {
        OutTarget::POut(p) => (
            table
                .sat_at_p(p, false)
                .map_err(|e| format!("SAT_P(mode 2/4): {}", e.0))?
                .t,
            Some(p),
        ),
        OutTarget::TsatOut(t) => (t + 273.15, None),
    };
    let p_sat_out = table
        .sat_t(t_sat_out, false)
        .map_err(|e| format!("SAT_T(mode 2/4): {}", e.0))?
        .p;
    // Seeded by the mode 3 solver (same coil, mixed SH ≈ 0.5 K).
    let (mut p_in, mut m) = match solve_mode3(
        table,
        geo,
        air,
        airflow,
        t_sat_out - 273.15,
        0.5,
        x_in,
        m_init_kg_h,
        n_sections,
    ) {
        Ok(s) => (s.p_in, s.m_ref),
        Err(_) => (p_sat_out + 20.0, (m_init_kg_h / 3600.0).max(1.0e-8)),
    };
    let eval = |p: f64, m: f64| -> Result<(f64, f64, CoilResult), String> {
        let coil = evaluate_x(table, geo, air, airflow, p, m, n_sections, x_in)?;
        let sat_out = table
            .sat_at_p(coil.p_out, false)
            .map_err(|e| format!("SAT_P(mode 2/4 outlet): {}", e.0))?;
        let r1 = match p_out_target {
            Some(pt) => pt - coil.p_out,
            None => sat_out.t - t_sat_out,
        };
        // For x_out = 1, EVAP targets **saturated vapour**: once the
        // quality is clamped at 1, the residual must become the superheat (K), otherwise
        // the solver stops on an arbitrary superheated point (SH 1.9 K
        // observed in mode 2/4). Below 1, the quality is kept.
        let r2 = if x_out_target >= 0.999 && coil.x_out >= 0.9999 {
            coil.t_ref_out - sat_out.t
        } else {
            coil.x_out - x_out_target
        };
        Ok((r1, r2, coil))
    };
    let (mut r1, mut r2, mut coil) = eval(p_in, m)?;
    // For x_out = 1, the residual becomes very steep (several K of
    // superheat for 1 kg/h): the 2×2 Newton skips the root and oscillates
    // between a wet state and a superheated state. The saturated-vapour
    // boundary is solved directly by bisection on m, with an
    // outer loop on p_in (P_out or Tsat_out target).
    let mut saturated_best: Option<(f64, f64, f64, CoilResult)> = None;
    if x_out_target >= 0.999 {
        let orig_p = p_in;
        let mut p = p_in;
        let mut ms = m;
        let mut prev: Option<(f64, f64)> = None;
        for _outer in 0..10 {
            // "Dry" bound (positive superheat) by decreasing m.
            let mut ml = ms.max(1.0e-9);
            let mut fl = match eval(p, ml) {
                Ok((_, f, _)) => f,
                Err(_) => break,
            };
            let mut ok = fl > 0.0;
            for _ in 0..20 {
                if fl > 0.0 {
                    ok = true;
                    break;
                }
                ml *= 0.7;
                fl = match eval(p, ml) {
                    Ok((_, f, _)) => f,
                    Err(_) => break,
                };
            }
            if !ok {
                break;
            }
            // "Wet" bound (x < 1) by increasing m.
            let mut mh = ml;
            let mut okh = false;
            for _ in 0..25 {
                mh *= 1.3;
                let fh = match eval(p, mh) {
                    Ok((_, f, _)) => f,
                    Err(_) => break,
                };
                if fh <= 0.0 {
                    okh = true;
                    break;
                }
            }
            if !okh {
                break;
            }
            let mut mc = ml;
            let mut cc: Option<CoilResult> = None;
            for _ in 0..30 {
                let mid = 0.5 * (ml + mh);
                let (_, f, c) = eval(p, mid)?;
                mc = mid;
                cc = Some(c);
                if f.abs() < 1.0e-5 || (mh - ml) < 1.0e-8 {
                    break;
                }
                if f > 0.0 {
                    ml = mid;
                } else {
                    mh = mid;
                }
            }
            let c = match cc {
                Some(c) => c,
                None => break,
            };
            let rp = if let Some(pt) = p_out_target {
                pt - c.p_out
            } else {
                p_sat_out - c.p_out
            };
            if saturated_best
                .as_ref()
                .is_none_or(|b| rp.abs() < b.0)
            {
                saturated_best = Some((rp.abs(), p, mc, c));
            }
            if rp.abs() < 0.05 {
                let (_, pp, mm, cc) = saturated_best.take().unwrap();
                let run = run_from_coil(table, &cc, pp, mm, 1);
                return Ok((run, cc));
            }
            let p_old = p;
            let r_old = rp;
            let pn = if let Some((p0, r0)) = prev {
                let den = r_old - r0;
                if den.abs() > 1.0e-9 {
                    p - r_old * (p - p0) / den
                } else {
                    p + r_old
                }
            } else {
                p + r_old
            };
            p = pn.clamp(0.5 * orig_p, 1.5 * orig_p);
            ms = mc;
            prev = Some((p_old, r_old));
        }
        if let Some((err, pp, mm, cc)) = saturated_best {
            if err < 0.1 {
                let run = run_from_coil(table, &cc, pp, mm, 1);
                return Ok((run, cc));
            }
        }
    }
    let tol1 = if p_out_target.is_some() { 0.5 } else { 0.1 };
    let tol2 = if x_out_target >= 0.999 { 0.02 } else { 0.005 };
    for it in 0..60 {
        if crate::knob_set!("MODE24_TRACE") {
            eprintln!(
                "m24 it={it} p={p_in:.3} m={:.5} r1={r1:+.4} r2={r2:+.4} x={:.5} t={:.3} tsat={:.3}",
                m * 3600.0,
                coil.x_out,
                coil.t_ref_out,
                table.sat_at_p(coil.p_out, false).map(|s| s.t).unwrap_or(f64::NAN)
            );
        }
        if r1.abs() < tol1 && r2.abs() < tol2 {
            break;
        }
        // Finer step near the x=1 boundary: the superheat residual
        // varies by several K for 1 kg/h, a 5 % step skips the root.
        let dp = (0.01 * p_in).max(0.05);
        let dm = (0.005 * m).max(1.0e-9);
        let (j11, j21, j12, j22) = match (eval(p_in + dp, m), eval(p_in, m + dm)) {
            (Ok((r1p, r2p, _)), Ok((r1m, r2m, _))) => (
                (r1p - r1) / dp,
                (r2p - r2) / dp,
                (r1m - r1) / dm,
                (r2m - r2) / dm,
            ),
            _ => {
                m *= if r2 < 0.0 { 0.8 } else { 1.2 };
                if let Ok((nr1, nr2, nc)) = eval(p_in, m) {
                    r1 = nr1;
                    r2 = nr2;
                    coil = nc;
                }
                continue;
            }
        };
        let det = j11 * j22 - j12 * j21;
        let (dp_new, dm_new) = if det.is_finite() && det.abs() > 1.0e-12 {
            (
                ((-r1 * j22 + r2 * j12) / det).clamp(-0.1 * p_in, 0.1 * p_in),
                ((-r2 * j11 + r1 * j21) / det).clamp(-0.2 * m, 0.2 * m),
            )
        } else if j22.abs() > 1.0e-9 {
            (0.0, (-r2 / j22).clamp(-0.2 * m, 0.2 * m))
        } else {
            (0.0, if r2 < 0.0 { -0.2 * m } else { 0.2 * m })
        };
        let mut lam = 1.0;
        let mut ok = false;
        while lam >= 1.0e-3 {
            let pn = p_in + lam * dp_new;
            let mn = m + lam * dm_new;
            if pn > 0.0 && mn > 0.0 {
                if let Ok((nr1, nr2, nc)) = eval(pn, mn) {
                    p_in = pn;
                    m = mn;
                    r1 = nr1;
                    r2 = nr2;
                    coil = nc;
                    ok = true;
                    break;
                }
            }
            lam *= 0.5;
        }
        if !ok {
            break;
        }
    }
    let run = run_from_coil(table, &coil, p_in, m, 1);
    Ok((run, coil))
}

/// Imposed inlet and outlet pressures, the flow rate is solved (secant on
/// P_out, tolerance 0.01 kPa). Not an EVAP option: only the web
/// interface's option 7 (inlet and outlet Tsat imposed) uses it.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode2_pressures(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    p_in: f64,
    p_out_target: f64,
    x_in: f64,
    m_init: f64,
    n_sections: usize,
) -> Result<(RunResult, crate::evap::coil::CoilResult), String> {
    let eval = |m: f64| evaluate_x(table, geo, air, airflow, p_in, m, n_sections, x_in);
    let mut m0 = m_init.max(1.0e-6);
    let mut r0 = loop {
        match eval(m0) {
            Ok(r) => break r,
            Err(_) if m0 < 4.0 * m_init => m0 *= 1.25,
            Err(e) => return Err(e),
        }
    };
    let mut m1 = m0 * 1.05;
    let mut r1 = eval(m1)?;
    let mut n_runs = 2;
    for _ in 0..40 {
        let f0 = r0.p_out - p_out_target;
        let f1 = r1.p_out - p_out_target;
        if f1.abs() < 0.01 {
            break;
        }
        let mut m2 = m1 - f1 * (m1 - m0) / (f1 - f0);
        if !m2.is_finite() || m2 <= 0.0 {
            m2 = 0.5 * (m0 + m1);
        }
        m2 = m2.clamp(0.2 * m_init, 5.0 * m_init);
        n_runs += 1;
        let r2 = match eval(m2) {
            Ok(r) => r,
            Err(_) => {
                m2 = 0.5 * (m0 + m1);
                n_runs += 1;
                eval(m2)?
            }
        };
        m0 = m1;
        r0 = r1;
        m1 = m2;
        r1 = r2;
    }
    let m = m1;
    let r = r1;
    let t_sat_out = table.sat_at_p(r.p_out, false).map(|s| s.t).unwrap_or(0.0);
    let sh_out = if r.x_out >= 1.0 {
        (r.t_ref_out - t_sat_out).max(0.0)
    } else {
        0.0
    };
    let run = RunResult {
        q_total: r.q_total,
        m_ref: m,
        p_in,
        t_sat_in: table.sat_at_p(p_in, false).map(|s| s.t).unwrap_or(0.0),
        p_out: r.p_out,
        t_out: r.t_ref_out,
        sh_out,
        x_out: r.x_out,
        n_runs,
    };
    Ok((run, r))
}

/// Option 1/3 solve with its group policy, and the coil detail at the
/// converged point. Shared by the case driver and the web API.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode3_policy(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    tsat_out: f64,
    sh: f64,
    x_in: f64,
    m_init_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult), String> {
    let solve = |group: bool| mode3_with_coil(table, geo, air, airflow, tsat_out, sh, x_in, m_init_kg_h, n_sections, group);
    // SOLVE_TRACE=1: outcome of each solve (diagnostic).
    let solve = |group: bool| {
        // Read only when traced: `Instant::now` panics on wasm32.
        let t0 = crate::knob_set!("SOLVE_TRACE").then(std::time::Instant::now);
        let r = solve(group);
        if let Some(t) = t0 {
            eprintln!("SOLVE_TIME group={group} ms={}", t.elapsed().as_millis());
        }
        if crate::knob_set!("SOLVE_TRACE") {
            match &r {
                Ok((run, _)) => eprintln!(
                    "SOLVE_TRACE group={group} ok runs={} p_out={:.3} sh={:.3} m={:.6} dp={:.3} dsh={:.3}",
                    run.n_runs,
                    run.p_out,
                    run.sh_out,
                    run.m_ref,
                    run.p_out - table.sat_t(tsat_out + 273.15, false).map(|s| s.p).unwrap_or(f64::NAN),
                    run.sh_out - sh
                ),
                Err(e) => eprintln!("SOLVE_TRACE group={group} err {e}"),
            }
        }
        r
    };
    let (run, coil) = match crate::evap::core::group_policy(geo) {
        crate::evap::core::GroupPolicy::Always => solve(true),
        crate::evap::core::GroupPolicy::Never => solve(false),
        crate::evap::core::GroupPolicy::Fallback => {
            // EVAP's own trajectory (per-tube wet fraction). When it
            // ends outside the solver tolerances, the solve is redone
            // with the row (group) wet fraction, whose smoother
            // superheat curve converges on long serpentine circuits
            // (DOE 165, 177); the result closer to the targets wins.
            let p_target = table
                .sat_t(tsat_out + 273.15, false)
                .map(|s| s.p)
                .map_err(|e| format!("SAT_T(mode 3): {}", e.0))?;
            let residual = |r: &RunResult| {
                ((r.p_out - p_target).abs() - 0.5).max(0.0)
                    + ((r.sh_out - sh).abs() - 0.5).max(0.0)
            };
            let first = solve(false);
            match &first {
                Ok((r, _)) if residual(r) == 0.0 => first,
                _ => {
                    // TUBE_DUMP: the tube lines of both solves are
                    // printed; the markers let the scripts keep those
                    // of the solve that wins (cmp_dp.py).
                    let dump = crate::knob_set!("TUBE_DUMP");
                    if dump {
                        eprintln!("SOLVE group");
                    }
                    let (pick, group) = match (first, solve(true)) {
                        (Ok(a), Ok(b)) => {
                            if residual(&b.0) < residual(&a.0) { (b, true) } else { (a, false) }
                        }
                        (Ok(a), Err(_)) => (a, false),
                        (Err(_), Ok(b)) => (b, true),
                        (Err(e), Err(_)) => Err(e)?,
                    };
                    if dump {
                        eprintln!("WINNER {}", if group { "group" } else { "first" });
                    }
                    Ok(pick)
                }
            }
        }
    }?;
    Ok((settled_run(table, run, &coil), coil))
}

/// [`solve_mode3`] and the coil detail at the point it returns, with the row
/// (`group`) or the per-tube wet fraction.
#[allow(clippy::too_many_arguments)]
fn mode3_with_coil(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    tsat_out: f64,
    sh: f64,
    x_in: f64,
    m_init_kg_h: f64,
    n_sections: usize,
    group: bool,
) -> Result<(RunResult, CoilResult), String> {
    let _group = group.then(crate::evap::core::GroupModeGuard::begin);
    let run = solve_mode3(table, geo, air, airflow, tsat_out, sh, x_in, m_init_kg_h, n_sections)?;
    let coil = evaluate_x(table, geo, air, airflow, run.p_in, run.m_ref, n_sections, x_in)?;
    Ok((run, coil))
}

/// A solve that stops early moves the flow or the pressure after its last
/// evaluation: its Q would not be the one of the state returned.
fn settled_run(table: &Table, run: RunResult, coil: &CoilResult) -> RunResult {
    if (run.q_total - coil.q_total).abs() > 0.01 * coil.q_total.abs() {
        run_from_coil(table, coil, run.p_in, run.m_ref, run.n_runs)
    } else {
        run
    }
}

/// Distance to the outlet pressure (kPa) and superheat (K) targets of options
/// 1 and 3 up to which the coil state reported counts as converged. The
/// solvers stop within 0.5 on their own last run.
pub const REPORTED_TOL: f64 = 0.6;

/// Option 1/3 for a user who wants the solution rather than EVAP's answer:
/// EVAP's iteration ([`solve_mode3`]), then the bracketed search
/// ([`solve_mode3_robust`]) when it ends outside its tolerances. A point on
/// which the iteration converges is returned as is. The flag tells that the
/// result comes from the bracketed search.
///
/// The case driver keeps [`solve_mode3_policy`]: EVAP reports the state its
/// iteration stops on, and so does the port.
#[allow(clippy::too_many_arguments)]
pub fn solve_mode3_assisted(
    table: &Table,
    geo: &CoilGeometry,
    air: AirInlet,
    airflow: f64,
    tsat_out: f64,
    sh: f64,
    x_in: f64,
    m_init_kg_h: f64,
    n_sections: usize,
) -> Result<(RunResult, CoilResult, bool), String> {
    use crate::evap::core::{group_policy, GroupPolicy};
    check_outlet_below_air(air, tsat_out, sh)?;
    if !matches!(group_policy(geo), GroupPolicy::Fallback) {
        return solve_mode3_policy(table, geo, air, airflow, tsat_out, sh, x_in, m_init_kg_h, n_sections)
            .map(|(run, coil)| (run, coil, false));
    }
    let p_target = table
        .sat_t(tsat_out + 273.15, false)
        .map(|s| s.p)
        .map_err(|e| format!("SAT_T(mode 3): {}", e.0))?;
    // Distance to the targets beyond the tolerances (0.5 kPa, 0.5 K), on the
    // last run of the solver and on the coil state reported. The latter is
    // evaluated afresh, without the circuit flows of the previous runs, and
    // moves a little: it gets [`REPORTED_TOL`].
    let residual = |(r, c): &(RunResult, CoilResult)| {
        let gap = |r: &RunResult, tol: f64| ((r.p_out - p_target).abs() - tol).max(0.0) + ((r.sh_out - sh).abs() - tol).max(0.0);
        gap(r, 0.5).max(gap(&run_from_coil(table, c, r.p_in, r.m_ref, 1), REPORTED_TOL))
    };
    let done = |(r, c): (RunResult, CoilResult), robust: bool| Ok((settled_run(table, r, &c), c, robust));
    let evap = |group: bool| mode3_with_coil(table, geo, air, airflow, tsat_out, sh, x_in, m_init_kg_h, n_sections, group);

    let first = match evap(false) {
        Ok(s) if residual(&s) == 0.0 => return done(s, false),
        other => other,
    };
    let robust = match solve_mode3_robust(table, geo, air, airflow, tsat_out, sh, x_in, m_init_kg_h, n_sections) {
        Ok(s) if residual(&s) == 0.0 => return done(s, true),
        // Neither gets anywhere: the bracketed search says why.
        Err(e) if first.is_err() => return Err(e),
        other => other,
    };
    // The group states of `solve_mode3_policy` come last: they cost a second
    // solve and seldom converge where the bracketed search does not.
    let (best, by_search) = [(first, false), (evap(true), false), (robust, true)]
        .into_iter()
        .filter_map(|(s, flag)| Some((s.ok()?, flag)))
        .min_by(|a, b| residual(&a.0).total_cmp(&residual(&b.0)))
        .ok_or("mode 3: no solution")?;
    done(best, by_search)
}

pub fn solve(
    table: &Table,
    geo: &CoilGeometry,
    opc: &Opc,
    n_sections: usize,
) -> Result<(RunResult, CaseResult), String> {
    // An EVAP multi-slab is a stack of n identical slabs in
    // parallel: each slab receives air/n and refrigerant/n; the total
    // capacity is n × that of one slab, but the pressure, superheat and
    // per-tube states are those of the representative slab.
    let n_slabs = geo.n_slabs.max(1) as f64;
    let airflow = geo.airflow_m3min * 60.0 / n_slabs * geo.airflow_factor();
    let m_opc = opc.m_ref_kg_h / n_slabs;
    let air = AirInlet {
        t: opc.air_t_c + 273.15,
        rh: opc.rh,
        p_kpa: opc.air_p_kpa,
    };
    let mut x_in_out = opc.x_in;
    let (run, coil) = match opc.mode {
        1 | 3 => {
            let tsat_out = match (opc.t_sat_out_c, opc.p_out_kpa) {
                (Some(t), _) => t,
                (None, Some(p)) => {
                    table
                        .sat_at_p(p, false)
                        .map_err(|e| format!("SAT_P(OPC): {}", e.0))?
                        .t
                        - 273.15
                }
                _ => return Err("mode 1/3: outlet Tsat or outlet pressure missing".into()),
            };
            let sh = opc.sh_c.unwrap_or(5.0);
            solve_mode3_policy(table, geo, air, airflow, tsat_out, sh, opc.x_in, m_opc, n_sections)?
        }
        2 => {
            // Target P_out + outlet quality.
            let p_out = opc
                .p_out_kpa
                .ok_or_else(|| "mode 2: outlet pressure missing".to_string())?;
            let x_out = opc
                .x_out_target
                .ok_or_else(|| "mode 2: outlet quality missing".to_string())?;
            solve_mode_quality(
                table,
                geo,
                air,
                airflow,
                OutTarget::POut(p_out),
                x_out,
                opc.x_in,
                m_opc,
                n_sections,
            )?
        }
        5 => {
            let p_in = opc
                .p_in_kpa
                .ok_or_else(|| "mode 5: inlet pressure missing".to_string())?;
            let m = m_opc / 3600.0;
            let coil = evaluate_x(table, geo, air, airflow, p_in, m, n_sections, opc.x_in)?;
            let run = run_from_coil(table, &coil, p_in, m, 1);
            (run, coil)
        }
        4 => {
            // Target Tsat_out + outlet quality.
            let tsat_out = opc
                .t_sat_out_c
                .ok_or_else(|| "mode 4: outlet Tsat missing".to_string())?;
            let x_out = opc
                .x_out_target
                .ok_or_else(|| "mode 4: outlet quality missing".to_string())?;
            solve_mode_quality(
                table,
                geo,
                air,
                airflow,
                OutTarget::TsatOut(tsat_out),
                x_out,
                opc.x_in,
                m_opc,
                n_sections,
            )?
        }
        6 => {
            let tsat_in = opc
                .t_sat_in_c
                .ok_or_else(|| "mode 6: inlet Tsat missing".to_string())?;
            // The coil detail comes from the solve's own evaluation
            // (identical to a fresh one: no carried-over state in mode 6).
            solve_mode6_with_coil(
                table,
                geo,
                air,
                airflow,
                tsat_in,
                opc.x_in,
                m_opc,
                n_sections,
            )?
        }
        7 => {
            // Inlet Tsat + inlet superheat set h_in;
            // outlet Tsat + outlet superheat are the targets; the solver
            // iterates (m, P_in) — see solve_mode7.
            let tsat_in = opc
                .t_sat_in_c
                .ok_or_else(|| "mode 7: inlet Tsat missing".to_string())?;
            let tsat_out = opc
                .t_sat_out_c
                .ok_or_else(|| "mode 7: outlet Tsat missing".to_string())?;
            let res = solve_mode7(
                table,
                geo,
                air,
                airflow,
                tsat_in,
                opc.sh_in_c.unwrap_or(0.0),
                tsat_out,
                opc.sh_c.unwrap_or(5.0),
                m_opc,
                n_sections,
            )?;
            // Effective inlet quality (recomputed at P_in), not the default
            // 0.2 from the `.opc`: EVAP reports it in SI.RES.
            let h_in = mode7_h_in(table, tsat_in, opc.sh_in_c.unwrap_or(0.0))?;
            x_in_out = mode7_x_in(table, res.0.p_in, h_in)?;
            res
        }
        8 => {
            // Outlet Tsat + minimum superheat per tube,
            // initial flow rate; flow (enthalpy) and pressure loops.
            let tsat_out = opc
                .t_sat_out_c
                .ok_or_else(|| "mode 8: outlet Tsat missing".to_string())?;
            let sh = opc.sh_c.unwrap_or(5.0);
            solve_mode8(
                table,
                geo,
                air,
                airflow,
                tsat_out,
                sh,
                opc.x_in,
                m_opc,
                n_sections,
            )?
        }
        other => {
            return Err(format!(
                "mode {other} not supported (modes 1 to 8)"
            ))
        }
    };
    let warnings = OutletTargets::for_mode(table, opc.mode, opc.p_out_kpa, opc.t_sat_out_c, opc.sh_c.unwrap_or(5.0), opc.x_out_target)?
        .warnings(table, geo, &coil, run.p_out, run.sh_out);
    let mut run = run;
    let mut coil = coil;
    run.q_total *= n_slabs;
    run.m_ref *= n_slabs;
    coil.q_total *= n_slabs;
    coil.q_sensible *= n_slabs;
    coil.q_latent *= n_slabs;
    Ok((
        run.clone(),
        CaseResult {
            mode: opc.mode,
            q_total: run.q_total,
            q_sensible: coil.q_sensible,
            q_latent: coil.q_latent,
            m_ref_kg_h: run.m_ref * 3600.0,
            p_in: run.p_in,
            p_out: run.p_out,
            t_air_out_c: coil.t_air_out - 273.15,
            t_sat_in_c: table.sat_at_p(run.p_in, false).map_or(run.t_sat_in, |s| s.t) - 273.15,
            t_ref_in_c: table
                .pq_flash(run.p_in, x_in_out, table.pc)
                .map_or(run.t_sat_in, |f| f.t)
                - 273.15,
            t_ref_out_c: run.t_out - 273.15,
            x_in: x_in_out,
            x_out: run.x_out,
            sh_out: run.sh_out,
            n_runs: run.n_runs,
            fan_power_kw: geo.fan_power_w / 1000.0,
            air_p_kpa: air.p_kpa,
            fluid: table.fluid.trim().to_string(),
            n_slabs: geo.n_slabs.max(1),
            warnings,
            tubes: coil.tubes.clone(),
            air_rows: coil.air_rows.clone(),
            tube_air: coil.tube_air.clone(),
            air_dp: crate::evap::air_dp::air_pressure_drop(geo, &coil.air_rows, coil.m_air, air.p_kpa),
        },
    ))
}

/// Runs a case without writing the results.
pub fn run_case(case: &Path) -> Result<CaseResult, String> {
    run_case_with(case, &crate::evap::air_dp::AirDpOptions::default())
}

/// [`run_case`] with air-side pressure drop options.
pub fn run_case_with(case: &Path, air_dp: &crate::evap::air_dp::AirDpOptions) -> Result<CaseResult, String> {
    let dat = find(case, "EVAP.dat")?;
    let opc = load_opc(&find(case, "EVAP.opc")?)?;
    let evset = load_evset(&find(case, "evset.txt")?)?;
    let table = Table::load(table_path(case))?;
    let mut geo = CoilGeometry::load(&dat)?;
    geo.check_dimensions().map_err(|e| format!("{}: {e}", dat.display()))?;
    geo.htc = evset.htc;
    geo.airflow_adjust = evset.airflow_adjust;
    geo.air_dp = *air_dp;
    crate::evap::table::reset_out_of_table();
    let (_run, mut result) = solve(&table, &geo, &opc, evset.n_sections).map_err(|e| table.explain_error(&e))?;
    result.warnings.extend(vel_warning(case));
    Ok(result)
}

/// Writes a `SI.RES` readable by the post-processing scripts.
pub fn write_si_res(case: &Path, r: &CaseResult) -> Result<PathBuf, String> {
    let dir = case.join("Results");
    fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = dir.join("SI.RES");
    let mut air_t = String::new();
    let mut air_rh = String::new();
    if let Some(first) = r.air_rows.first() {
        air_t.push_str(&format!("{:6.1}", first.t_in - 273.15));
        let rh_in = rh_from_w(first.t_in, first.w_in, r.air_p_kpa);
        if !rh_in.is_finite() || rh_in >= 0.999 {
            air_rh.push_str("  ****");
        } else {
            air_rh.push_str(&format!("{:6.3}", rh_in));
        }
        for row in &r.air_rows {
            air_t.push_str(&format!("{:6.1}", row.t_out - 273.15));
            let rh = rh_from_w(row.t_out, row.w_out, r.air_p_kpa);
            if !rh.is_finite() || rh >= 0.999 {
                air_rh.push_str("  ****");
            } else {
                air_rh.push_str(&format!("{:6.3}", rh));
            }
        }
    }
    let txt = format!(
        " \n  -----------------------EVAPORATOR SIMULATION SUMMARY------------------------\n \n  Coil: EVAP.dat                                            Number of slabs: {}\n \n  REFRIGERANT: {}\n  REFRIGERANT SIDE\n  Refrigerant mass flow rate:      {:10.1}   [kg/h] \n  HX sensible capacity:            {:10.3} [kW]\n  HX latent capacity:              {:10.3} [kW]\n  HX total capacity:               {:10.3} [kW]\n  Fan power:                          {:.3} [kW]\n  Sensible capacity with fan heat:    {:10.3} [kW]\n  Total capacity with fan heat:       {:10.3} [kW]\n  Outlet saturated temp. and superheat:  {:.1}      {:.1}   [C]\n  Inlet and outlet temperatures:        {:5.1}     {:5.1}   [C]\n  Inlet and outlet pressures:        {:8.1}   {:8.1}   [kPa] \n  Inlet and outlet qualities:          {:5.3}    {:5.3}\n \n  AIR SIDE\n  Air temperature distribution   [C]: {}\n  Air temperature downstream fan [C]:   {:5.1}\n  Air rel. humidity distribution [%]: {}\n \n  Mode: {}\n",
        r.n_slabs,
        r.fluid,
        r.m_ref_kg_h,
        r.q_sensible,
        r.q_latent,
        r.q_total,
        r.fan_power_kw,
        r.q_sensible - r.fan_power_kw,
        r.q_total - r.fan_power_kw,
        r.t_ref_out_c - r.sh_out,
        r.sh_out,
        r.t_ref_in_c,
        r.t_ref_out_c,
        r.p_in,
        r.p_out,
        r.x_in,
        r.x_out,
        air_t,
        r.t_air_out_c,
        air_rh,
        r.mode
    );
    let mut txt = txt;
    match &r.air_dp {
        Ok(dp) => txt.push_str(&format!(
            "  Air pressure drop (not in EVAP-COND): {:8.1} [Pa]  (friction {:.1}, acceleration {:.1}; {})\n",
            dp.total, dp.friction, dp.accel, dp.correlation
        )),
        Err(e) => txt.push_str(&format!("  Air pressure drop (not in EVAP-COND): not available ({e})\n")),
    }
    for w in &r.warnings {
        txt.push_str(&format!("  WARNING: {w}\n"));
    }
    if let Some(s) = crate::evap::knobs::active_summary() {
        txt.push_str(&format!("  WARNING: {s}\n"));
    }
    fs::write(&path, txt).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Units, fluid, slabs and humidity of the result files; targets the
    /// solver did not reach.
    #[test]
    fn result_files_and_warnings() {
        let dir = std::env::temp_dir().join(format!("evap_result_files_{}", std::process::id()));
        /// Removes the directory even when an assertion fails.
        struct RmOnDrop(std::path::PathBuf);
        impl Drop for RmOnDrop {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _cleanup = RmOnDrop(dir.clone());
        for sub in ["HX", "TABLE"] {
            std::fs::create_dir_all(dir.join(sub)).unwrap();
        }
        std::fs::copy("data/fluids/R134a.evp", dir.join("TABLE/table.evp")).unwrap();
        std::fs::copy("tests/data/multislab.dat", dir.join("HX/EVAP.dat")).unwrap();
        std::fs::write(
            dir.join("HX/evset.txt"),
            "HTC evaporation correlation    ,1\n0=N, 1=Y for airflow adjust.   ,0\nNumber of sections in a tube   ,4\n",
        )
        .unwrap();
        // Option 6: air 27 °C, 101.325 kPa, 50 %; Tsat_in 10 °C, x 0,2, 60 kg/h.
        std::fs::write(dir.join("HX/EVAP.opc"), "6\na,27\nb,101.325\nc,0.5\nd,10\nx,0.2\nm,60\n").unwrap();
        let mut r = run_case(&dir).expect("case");
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        r.sh_out = 5.0;
        let si = std::fs::read_to_string(write_si_res(&dir, &r).unwrap()).unwrap();
        let bt = std::fs::read_to_string(write_bt_res(&dir, &r).unwrap()).unwrap();
        for t in [&si, &bt] {
            assert!(t.contains("Number of slabs: 2"), "{t}");
            assert!(t.to_uppercase().contains("REFRIGERANT: R134A"), "{t}");
        }
        let line = |t: &str, k: &str| t.lines().find(|l| l.contains(k)).map(str::to_string).unwrap_or_default();
        // 5 K of superheat are 9 °F, and the inlet humidity is the one given.
        assert!(line(&bt, "superheat:").contains(" 9.0 "), "{bt}");
        assert!(line(&si, "rel. humidity").contains(" 0.500"), "{si}");

        // Option 3 with a superheat out of reach: the state is reported.
        std::fs::copy("examples/evap-cond/HX/EVAP.dat", dir.join("HX/EVAP.dat")).unwrap();
        std::fs::copy("data/fluids/R32.evp", dir.join("TABLE/table.evp")).unwrap();
        std::fs::write(dir.join("HX/EVAP.opc"), "3\na,27\nb,101.325\nc,0.5\nd,10\ne,30\nx,0.2\nm,250\n").unwrap();
        let r = run_case(&dir).expect("case");
        assert!(r.warnings.iter().any(|w| w.contains("superheat")), "{:?}", r.warnings);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn one_row_evap_reference() {
        // EVAP 5.0 reference: 1 slab × 1 row × 30 tubes, 1 circuit.
        // EVAP Q 2.1637 kW, m 26.804 kg/h, P_out 405,8, SH 3.98.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/one_row.dat").expect("geom");
        let opc = Opc {
            mode: 3,
            air_t_c: -10.0,
            air_p_kpa: 98.5,
            rh: 0.8,
            p_in_kpa: None,
            p_out_kpa: None,
            t_sat_out_c: Some(-20.0),
            sh_c: Some(4.0),
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.15,
            m_ref_kg_h: 44.73,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("one row");
        assert!((r.q_total - 2.1637).abs() / 2.1637 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 26.804).abs() / 26.804 < 0.02, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 405.8).abs() < 2.0, "P_out={}", r.p_out);
        assert!((r.sh_out - 3.98).abs() < 1.0, "SH={}", r.sh_out);
    }

    #[test]
    fn evap1n_branching_reference() {
        // Branched EVAP1n network (mode 1): trunk 24→…→25, branches
        // 25→10→…→16 and 25→42→…→1. EVAP: Q 10.073926 kW,
        // m 148.2081 kg/h, P_in/P_out 1075.6/1000.2 kPa, SH 5.52 K.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("examples/evap-cond/HX/EVAP1n.dat").expect("geom");
        let opc = Opc {
            mode: 1,
            air_t_c: 26.6667,
            air_p_kpa: 101.325,
            rh: 0.5,
            p_in_kpa: None,
            p_out_kpa: Some(1000.0),
            t_sat_out_c: None,
            sh_c: Some(5.0),
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 130.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("EVAP1n mode 1");
        // The solver accepts any superheat within ±0.5 K of the target and Q
        // moves by ~3 %/K on this plateau: EVAP stops at 5.52 K, the port
        // (per-tube wet fraction, as EVAP) at 5.02 K, Q +1.4 %.
        assert!((r.q_total - 10.073926).abs() / 10.073926 < 0.02, "Q={} m={} sh={} pout={}", r.q_total, r.m_ref_kg_h, r.sh_out, r.p_out);
        assert!((r.m_ref_kg_h - 148.2081).abs() / 148.2081 < 0.01, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 1000.2).abs() < 1.5, "P_out={}", r.p_out);
        assert!((r.sh_out - 5.52).abs() < 0.6, "SH={}", r.sh_out);
    }

    #[test]
    fn evap1n_branching_mode5() {
        // Same network, mode 5 at P_in 1075.6 kPa and m 148.2081 kg/h:
        // EVAP Q 10.073192 kW, P_out 1000.2 kPa, SH 5.51 K.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("examples/evap-cond/HX/EVAP1n.dat").expect("geom");
        let opc = Opc {
            mode: 5,
            air_t_c: 26.6667,
            air_p_kpa: 101.325,
            rh: 0.5,
            p_in_kpa: Some(1075.6),
            p_out_kpa: None,
            t_sat_out_c: None,
            sh_c: None,
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 148.2081,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("EVAP1n mode 5");
        assert!((r.q_total - 10.073192).abs() / 10.073192 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 148.2081).abs() / 148.2081 < 1e-6);
        // SI.RES of the 08/12 run: 1000.3 kPa. With the former extra bend
        // at the split node the port gave 999.65 kPa; without it 999.99.
        assert!((r.p_out - 1000.3).abs() < 0.4, "P_out={}", r.p_out);
        assert!((r.sh_out - 5.51).abs() < 0.6, "SH={}", r.sh_out);
    }

    #[test]
    fn multislab_evap_reference() {
        // EVAP 5.0 reference: 2 slabs × 1 row × 30 tubes, 2 parallel
        // circuits (one per slab). Each slab receives air/2 and m/2.
        // EVAP: Q 2.769017 kW, m 34.0423 kg/h, P_in/P_out 429.6/405,5,
        // SH 3.86 K, air −10.0 → −16.6 °C.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/multislab.dat").expect("geom");
        let opc = Opc {
            mode: 5,
            air_t_c: -10.0,
            air_p_kpa: 98.5,
            rh: 0.8,
            p_in_kpa: Some(429.6),
            p_out_kpa: None,
            t_sat_out_c: None,
            sh_c: None,
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.15,
            m_ref_kg_h: 34.0423,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("multislab");
        assert!((r.q_total - 2.769017).abs() / 2.769017 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 34.0423).abs() / 34.0423 < 0.005, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 405.5).abs() < 1.5, "P_out={}", r.p_out);
        assert!((r.sh_out - 3.86).abs() < 0.5, "SH={}", r.sh_out);
        assert!((r.t_air_out_c - (-16.6)).abs() < 0.5, "T_air={}", r.t_air_out_c);
    }

    #[test]
    fn case22_air_row_profile() {
        // EVAP SI.RES: −10.0 / −13.8 / −17.8 / −19.0 °C,
        // RH .800/.805/.925/.979. The row 1 temperature is corrected
        // by the superheated tubes.
        let r = run_case(Path::new("tests/data/case22"))
            .expect("case 22");
        // Tolerance 0.2 K: since the mass secant works on the total flow
        // (as EVAP), case 22 converges at 44.59 kg/h instead of
        // 44.73, which shifts every row by ~0.1 K (−13.66 / −17.7 / −18.9).
        // `SEC4_PER_CIRCUIT=1` gives back −13.8 / −17.8 / −19.0 exactly.
        let t: Vec<f64> = r.air_rows.iter().map(|x| x.t_out - 273.15).collect();
        assert!((t[0] + 13.8).abs() < 0.2, "row1={}", t[0]);
        assert!((t[1] + 17.8).abs() < 0.2, "row2={}", t[1]);
        assert!((t[2] + 19.0).abs() < 0.2, "row3={}", t[2]);
        let rh: Vec<f64> = r
            .air_rows
            .iter()
            .map(|x| rh_from_w(x.t_out, x.w_out, 98.5))
            .collect();
        assert!((rh[0] - 0.805).abs() < 0.01, "RH row1={}", rh[0]);
        assert!((rh[1] - 0.925).abs() < 0.01, "RH row2={}", rh[1]);
        assert!((rh[2] - 0.979).abs() < 0.01, "RH row3={}", rh[2]);
    }

    #[test]
    fn warm_case_mode3() {
        let r = run_case(Path::new("tests/data/warm")).expect("warm case");
        assert_eq!(r.mode, 3);
        // SI.RES reference: Q 21.571 kW, m 320.4 kg/h,
        // P_in 1166.7 kPa, P_out 1107.3 kPa, T_air_out 15.5 °C.
        assert!((r.q_total - 21.571).abs() / 21.571 < 0.02);
        assert!((r.m_ref_kg_h - 320.4).abs() / 320.4 < 0.05);
        assert!((r.p_out - 1107.3).abs() < 10.0);
        assert!((r.t_air_out_c - 15.5).abs() < 1.0);
    }
}

/// Writes `Results/EVAP.RES` (per-tube table, as EVAP does).
pub fn write_evap_res(case: &Path, r: &CaseResult) -> Result<PathBuf, String> {
    let dir = case.join("Results");
    fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = dir.join("EVAP.RES");
    let mut txt = String::new();
    txt.push_str(" CAPACITY;TOTAL,SENSIBLE,LATENT;Mref,T2sat,Tsup (kW,kW,kW,kg/h,C,C)\n");
    txt.push_str(&format!(
        "  {:12.6} {:10.6} {:10.6} {:10.4} {:6.2} {:7.2}\n\n",
        r.q_total,
        r.q_sensible,
        r.q_latent,
        r.m_ref_kg_h,
        r.t_ref_out_c - r.sh_out,
        r.sh_out
    ));
    txt.push_str("  REFRIGERANT SIDE DATA\n");
    txt.push_str("  Tube     T_in     T_out    x_in    x_out       P         Q\n");
    for (i, t) in r.tubes.iter().enumerate() {
        txt.push_str(&format!(
            "  {:4} {:8.2} {:8.2} {:7.3} {:7.3} {:9.1} {:9.3}\n",
            i + 1,
            t.0 - 273.15,
            t.1 - 273.15,
            t.2,
            t.3,
            t.4,
            t.5
        ));
    }
    txt.push_str("\n  AIR SIDE DATA\n");
    for (i, a) in r.tube_air.iter().enumerate() {
        txt.push_str(&format!(
            "  {:4} {:6.1} {:6.1}\n",
            i + 1,
            a.t_air_in - 273.15,
            a.t_air_out - 273.15
        ));
    }
    fs::write(&path, txt).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

/// Writes `Results/BT.RES` (summary in English units).
pub fn write_bt_res(case: &Path, r: &CaseResult) -> Result<PathBuf, String> {
    let dir = case.join("Results");
    fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let path = dir.join("BT.RES");
    let kg_h_to_lb_h = 2.204_622_621_848_775_8;
    let kw_to_btu_h = 3412.141_633_132_0;
    let c_to_f = |c: f64| c * 9.0 / 5.0 + 32.0;
    let kpa_to_psia = 0.145_037_737_7;
    let txt = format!(
        " \n  -----------------------EVAPORATOR SIMULATION SUMMARY------------------------\n \n  Coil: EVAP.dat                                            Number of slabs: {}\n \n  REFRIGERANT: {}\n  REFRIGERANT SIDE\n  Refrigerant mass flow rate:     {:12.1}   [lb/h] \n  HX sensible capacity:           {:12.1}   [Btu/h]\n  HX latent capacity:             {:12.1}   [Btu/h]\n  HX total capacity:              {:12.1}   [Btu/h]\n  Outlet saturated temp. and superheat:  {:5.1}      {:5.1}   [F]\n  Inlet and outlet temperatures:        {:5.1}     {:5.1}   [F]\n  Inlet and outlet pressures:        {:8.1}   {:8.1}   [psia]\n  Inlet and outlet qualities:          {:5.3}    {:5.3}\n",
        r.n_slabs,
        r.fluid,
        r.m_ref_kg_h * kg_h_to_lb_h,
        r.q_sensible * kw_to_btu_h,
        r.q_latent * kw_to_btu_h,
        r.q_total * kw_to_btu_h,
        c_to_f(r.t_ref_out_c - r.sh_out),
        // A temperature difference: no 32 °F offset.
        r.sh_out * 9.0 / 5.0,
        c_to_f(r.t_ref_in_c),
        c_to_f(r.t_ref_out_c),
        r.p_in * kpa_to_psia,
        r.p_out * kpa_to_psia,
        r.x_in,
        r.x_out
    );
    fs::write(&path, txt).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

#[cfg(test)]
mod mode_tests {
    use super::*;

    fn warm_opc(mode: i32) -> Opc {
        Opc {
            mode,
            air_t_c: 20.0,
            air_p_kpa: 98.5,
            rh: 1.0,
            p_in_kpa: Some(1166.7),
            p_out_kpa: Some(1107.3),
            t_sat_out_c: None,
            sh_c: Some(5.0),
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 311.2,
        }
    }

    #[test]
    fn warm_mode1_reference() {
        // EVAP 5.0 mode 1 reference on the hot 3 × 30 geometry:
        // Q 27.708003 kW, m 407.8596 kg/h, P_in/P_out 1096.1/1000.0 kPa,
        // SH 4.90 K, air 26.7 → 12.4 °C.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let opc = Opc {
            mode: 1,
            air_t_c: 26.6667,
            air_p_kpa: 101.325,
            rh: 0.5,
            p_in_kpa: None,
            p_out_kpa: Some(1000.0),
            t_sat_out_c: None,
            sh_c: Some(5.0),
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 130.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 1");
        assert!((r.q_total - 27.708003).abs() / 27.708003 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 407.8596).abs() / 407.8596 < 0.01, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 1000.0).abs() < 1.0, "P_out={}", r.p_out);
        assert!((r.sh_out - 4.90).abs() < 0.5, "SH={}", r.sh_out);
    }

    #[test]
    fn warm_mode7_two_sat_temps() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let mut opc = warm_opc(7);
        opc.t_sat_in_c = Some(12.0);
        opc.t_sat_out_c = Some(10.0);
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 7");
        // EVAP stops on |ΔTsat| < 0.1 K and |ΔSH| < 1 K: at 1 100 kPa,
        // 1 K is worth ~30 kPa. Moreover, the 1 107.3 kPa reference is a
        // mode 3 point; 1 kPa easily covers the mode 7 stopping band.
        assert!((r.p_out - 1107.3).abs() < 1.0, "P_out={}", r.p_out);
        assert!(r.m_ref_kg_h.is_finite() && r.m_ref_kg_h > 200.0);
    }

    #[test]
    fn mode7_reference_m00022() {
        // EVAP mode 7 reference (first valid decoded .opc):
        // Q 8.3518 kW, m 95.91 kg/h, P_in 554.1 kPa, P_out 543.3 kPa,
        // SH 5.11 K, x_in 0.070.
        let tb =
            Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/case22/HX/EVAP.dat")
            .expect("geom");
        let opc = Opc {
            mode: 7,
            air_t_c: 5.0,
            air_p_kpa: 98.5,
            rh: 0.9,
            p_in_kpa: None,
            p_out_kpa: None,
            t_sat_out_c: Some(-12.0),
            sh_c: Some(5.0),
            t_sat_in_c: Some(2.0),
            sh_in_c: Some(0.0),
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 150.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 7");
        assert!(
            (r.q_total - 8.3518).abs() / 8.3518 < 0.01,
            "Q={}",
            r.q_total
        );
        assert!(
            (r.m_ref_kg_h - 95.91).abs() / 95.91 < 0.02,
            "m={}",
            r.m_ref_kg_h
        );
        assert!((r.p_in - 554.1).abs() < 5.0, "P_in={}", r.p_in);
        assert!((r.p_out - 543.3).abs() < 3.0, "P_out={}", r.p_out);
        assert!((r.sh_out - 5.11).abs() < 1.2, "SH={}", r.sh_out);
        assert!((r.x_in - 0.070).abs() < 0.01, "x_in={}", r.x_in);
    }

    #[test]
    fn mode8_reference_m00022() {
        // EVAP mode 8 reference (same geometry): Q 8.3364 kW, m 108,98,
        // P_in 558,8, P_out 543,0, mixed SH 9.28 K (minimum superheat
        // per tube = 5 K, the actual EVAP criterion).
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/case22/HX/EVAP.dat")
            .expect("geom");
        let opc = Opc {
            mode: 8,
            air_t_c: 5.0,
            air_p_kpa: 98.5,
            rh: 0.9,
            p_in_kpa: None,
            p_out_kpa: None,
            t_sat_out_c: Some(-12.0),
            sh_c: Some(5.0),
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: None,
            x_in: 0.2,
            m_ref_kg_h: 150.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 8");
        assert!((r.q_total - 8.3364).abs() / 8.3364 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 108.98).abs() / 108.98 < 0.02, "m={}", r.m_ref_kg_h);
        assert!((r.p_in - 558.8).abs() < 3.0, "P_in={}", r.p_in);
        assert!((r.p_out - 543.0).abs() < 2.0, "P_out={}", r.p_out);
        assert!((r.sh_out - 9.28).abs() < 1.0, "SH={}", r.sh_out);
    }

    #[test]
    fn warm_mode8_outlet_sat_sh() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let mut opc = warm_opc(8);
        opc.t_sat_out_c = Some(10.0);
        opc.sh_c = Some(5.0);
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 8");
        // EVAP mode 8 reference (same .opc): Q 21.2698 kW, m 315.61 kg/h,
        // P_out 1107.0 kPa, mixed SH 5.54 K (minimum superheat = 5 K).
        assert!((r.q_total - 21.2698).abs() / 21.2698 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 315.61).abs() / 315.61 < 0.02, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 1107.0).abs() < 0.8, "p_out={}", r.p_out);
        assert!((r.sh_out - 5.54).abs() < 1.0, "SH={}", r.sh_out);
    }

    #[test]
    fn warm_mode5_direct() {
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let mut opc = warm_opc(5);
        opc.m_ref_kg_h = 320.4;
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 5");
        assert!((r.q_total - 21.544).abs() / 21.544 < 0.01);
        // EVAP at 320.4 kg/h: P_out = 1107.3 kPa (SI.RES of the hot case).
        assert!((r.p_out - 1107.3).abs() < 0.5, "p_out={}", r.p_out);
        assert!((r.m_ref_kg_h - 320.4).abs() < 1e-9);
    }

    #[test]
    fn mode4_quality_target_m00022() {
        // Target Tsat_out + outlet quality. There is no
        // converged EVAP reference at this point; we check that the
        // solver does reach both targets.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/case22/HX/EVAP.dat")
            .expect("geom");
        let opc = Opc {
            mode: 4,
            air_t_c: 5.0,
            air_p_kpa: 98.5,
            rh: 0.9,
            p_in_kpa: None,
            p_out_kpa: None,
            t_sat_out_c: Some(-12.0),
            sh_c: None,
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: Some(1.0),
            x_in: 0.07,
            m_ref_kg_h: 50.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 4");
        let tsat_out = tb.sat_at_p(r.p_out, false).expect("sat").t - 273.15;
        assert!((tsat_out + 12.0).abs() < 0.5, "Tsat_out={tsat_out}");
        // No EVAP reference at this point (EVAP mode 4 does not converge
        // there), but the x=1 boundary is now found by
        // bisection: m=96.93 kg/h, P_out=543.3 kPa, SH=0.
        assert!(r.x_out >= 0.999, "x_out={}", r.x_out);
        assert!(r.sh_out.abs() < 0.05, "SH={}", r.sh_out);
        assert!((r.q_total - 8.314).abs() < 0.6, "Q={}", r.q_total);
    }

    #[test]
    fn warm_mode2_reference() {
        // EVAP 5.0 mode 2 reference (P_out + outlet quality) on the
        // hot 3 × 30 geometry: Q 27.845469 kW, m 421.3266 kg/h,
        // P_in/P_out 1105.4/1000.0 kPa, SH 0.00 K, air 26.7 → 12.2 °C.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let opc = Opc {
            mode: 2,
            air_t_c: 26.6667,
            air_p_kpa: 101.325,
            rh: 0.5,
            p_in_kpa: None,
            p_out_kpa: Some(1000.0),
            t_sat_out_c: None,
            sh_c: None,
            t_sat_in_c: None,
            sh_in_c: None,
            x_out_target: Some(1.0),
            x_in: 0.2,
            m_ref_kg_h: 130.0,
        };
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 2");
        assert!((r.q_total - 27.845469).abs() / 27.845469 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 421.3266).abs() / 421.3266 < 0.01, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 1000.0).abs() < 1.0, "P_out={}", r.p_out);
        assert!(r.sh_out.abs() < 0.1, "SH={}", r.sh_out);
    }

    #[test]
    fn warm_mode4_reference() {
        // EVAP 5.0 mode 4 reference (Tsat_out + outlet quality), hot
        // 3 × 30 case: Q 22.021823 kW, m 336.7958 kg/h,
        // P_in/P_out 1171.9/1106.8 kPa, SH 0.00 K.
        let tb = Table::load("data/fluids/R32.evp").expect("table");
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let mut opc = warm_opc(4);
        opc.t_sat_out_c = Some(10.0);
        opc.x_out_target = Some(1.0);
        let (_, r) = solve(&tb, &geo, &opc, 4).expect("mode 4");
        assert!((r.q_total - 22.021823).abs() / 22.021823 < 0.01, "Q={}", r.q_total);
        assert!((r.m_ref_kg_h - 336.7958).abs() / 336.7958 < 0.01, "m={}", r.m_ref_kg_h);
        assert!((r.p_out - 1106.8).abs() < 3.0, "P_out={}", r.p_out);
        assert!(r.sh_out.abs() < 0.1, "SH={}", r.sh_out);
    }
}

#[cfg(test)]
mod mode7_table_tests {
    use super::*;

    #[test]
    fn mode7_table_values() {
        let tb =
            Table::load("data/fluids/R32.evp").expect("table");
        // Outlet point of the mode 7 reference: Tsat = −12.00 °C.
        let s = tb.sat_at_p(543.3, false).expect("saturation 543.3 kPa");
        assert!((s.t - 273.15 + 12.0).abs() < 0.05, "Tsat={}", s.t - 273.15);
        // h_l at P_in = 554.1 kPa, and x_in = 0.070 with h_in = h_l(2 °C).
        let l = tb.sat_at_p(554.1, true).expect("liquid 554.1 kPa");
        let v = tb.sat_at_p(554.1, false).expect("vapor 554.1 kPa");
        assert!((l.h / tb.mm - 47.08).abs() < 0.05);
        let h_in = mode7_h_in(&tb, 2.0, 0.0).expect("h_in");
        let x_in = mode7_x_in(&tb, 554.1, h_in).expect("x_in");
        assert!((x_in - 0.070).abs() < 0.002, "x_in={x_in}");
        assert!(v.h > l.h);
    }
}
