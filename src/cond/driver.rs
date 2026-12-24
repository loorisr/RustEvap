//! Condenser case: input files and operating modes.
//!
//! `COND.opc` first line is the mode:
//! - 12: inlet saturation temperature, superheat, refrigerant flow, and
//!   optionally the flow iterated to reach a target subcooling;
//! - 11: inlet pressure, inlet temperature, refrigerant flow, same
//!   subcooling option.

use std::path::{Path, PathBuf};

use crate::cond::coil::{air_flow_correction, evaluate, CoilIn, CoilOut};
use crate::evap::geom::CoilGeometry;
use crate::evap::table::Table;

/// Parsed `COND.opc`.
#[derive(Clone, Debug)]
pub struct CondOpc {
    pub mode: i32,
    /// Air inlet temperature (°C), pressure (kPa), relative humidity (-).
    pub t_air_c: f64,
    pub p_air: f64,
    pub rh: f64,
    /// Mode 12: inlet saturation temperature (°C); mode 11: inlet
    /// pressure (kPa).
    pub ref_a: f64,
    /// Mode 12: superheat (K); mode 11: inlet temperature (°C).
    pub ref_b: f64,
    /// Refrigerant flow (kg/h).
    pub m_kgh: f64,
    pub iterate_subcooling: bool,
    /// Target subcooling (K).
    pub subcooling: f64,
}

/// Number after the last separator of a `label, value` line, a trailing
/// `!` comment removed first (it may itself contain commas). Same rule as
/// the evaporator files.
fn after_sep(line: &str) -> Option<&str> {
    let code = line.split('!').next().unwrap_or(line);
    code.rsplit(',').next()?.split_whitespace().next()
}

fn value(line: &str) -> Result<f64, String> {
    after_sep(line)
        .and_then(|v| v.parse::<f64>().ok())
        .ok_or_else(|| format!("COND.opc: no value in « {line} »"))
}

pub fn parse_opc(txt: &str) -> Result<CondOpc, String> {
    let lines: Vec<&str> = txt.lines().filter(|l| !l.trim().is_empty()).collect();
    if lines.len() < 9 {
        return Err("COND.opc: 9 lines expected".into());
    }
    let mode = lines[0].trim().parse::<i32>().map_err(|_| "COND.opc: mode".to_string())?;
    let opc = CondOpc {
        mode,
        t_air_c: value(lines[1])?,
        p_air: value(lines[2])?,
        rh: value(lines[3])?,
        ref_a: value(lines[4])?,
        ref_b: value(lines[5])?,
        m_kgh: value(lines[6])?,
        iterate_subcooling: value(lines[7])? != 0.0,
        subcooling: value(lines[8])?,
    };
    // Same range checks as EVAP.OPC (`check_opc`).
    if !(0.0..=1.0).contains(&opc.rh) {
        let hint = if opc.rh > 1.0 && opc.rh <= 100.0 {
            format!(" (COND.opc takes a fraction: write {} for {}%)", opc.rh / 100.0, opc.rh)
        } else {
            String::new()
        };
        return Err(format!("COND.opc: relative humidity {} outside 0..1{hint}", opc.rh));
    }
    if !(opc.p_air.is_finite() && opc.p_air > 0.0) {
        return Err(format!("COND.opc: air pressure {} kPa must be > 0", opc.p_air));
    }
    if !(-100.0..=200.0).contains(&opc.t_air_c) {
        return Err(format!("COND.opc: air temperature {} C outside -100..200", opc.t_air_c));
    }
    if !(opc.m_kgh.is_finite() && opc.m_kgh >= 0.0) {
        return Err(format!("COND.opc: refrigerant flow {} kg/h is invalid", opc.m_kgh));
    }
    Ok(opc)
}

/// Parsed `cdset.txt`.
#[derive(Clone, Copy, Debug)]
pub struct CdSet {
    pub corr: i32,
    pub airflow_adjust: bool,
    pub n_sections: usize,
}

pub fn parse_cdset(txt: &str) -> Result<CdSet, String> {
    let lines: Vec<&str> = txt.lines().collect();
    let int = |i: usize| -> Result<i64, String> {
        lines
            .get(i)
            .and_then(|l| after_sep(l))
            .and_then(|v| v.parse::<i64>().ok())
            .ok_or_else(|| format!("cdset.txt: line {}", i + 1))
    };
    let n_sections = int(2)?;
    if !(1..=100).contains(&n_sections) {
        return Err(format!("cdset.txt: {n_sections} sections (1 to 100)"));
    }
    Ok(CdSet { corr: int(0)? as i32, airflow_adjust: int(1)? != 0, n_sections: n_sections as usize })
}

/// Result of a condenser case.
#[derive(Clone, Debug)]
pub struct CondResult {
    /// One slab, except `q`, which is that of the whole coil.
    pub coil: CoilOut,
    /// Refrigerant flow of the whole coil (kg/s).
    pub mdot: f64,
    pub p_in: f64,
    pub t_in: f64,
    pub t_sat_in: f64,
    pub t_sat_out: f64,
    pub subcooling: f64,
    /// Air-side pressure drop (not computed by EVAP-COND), or why it is missing.
    pub air_dp: Result<crate::evap::air_dp::AirDp, String>,
    /// EVAP-COND's iteration left the property table: the result comes from
    /// the exact flow search.
    pub searched: bool,
    /// Outlet state and targets not reached (the flow search returns its
    /// closest evaluation without saying so), as the web interface reports.
    pub warnings: Vec<String>,
}

/// Air-side pressure drop of a converged condenser: dry rows (no
/// condensation), humidity of the inlet air.
fn cond_air_dp(geo: &CoilGeometry, coil: &CoilOut, t_air: f64, p_air: f64, rh: f64) -> Result<crate::evap::air_dp::AirDp, String> {
    let w = crate::evap::air::w_from_rh(t_air, rh, p_air);
    let rows: Vec<crate::evap::coil::AirRow> = coil
        .t_air_rows
        .windows(2)
        .map(|t| crate::evap::coil::AirRow { t_in: t[0], t_out: t[1], w_in: w, w_out: w, ..Default::default() })
        .collect();
    crate::evap::air_dp::air_pressure_drop(geo, &rows, coil.m_air, p_air)
}

#[allow(clippy::too_many_arguments)]
fn outcome(
    table: &Table,
    geo: &CoilGeometry,
    opc: &CondOpc,
    coil: CoilOut,
    mdot: f64,
    p_in: f64,
    t_in: f64,
) -> Result<CondResult, String> {
    let t_sat_in = table.sat_at_p(p_in, false).map_err(|e| e.0)?.t;
    let t_sat_out = table.sat_at_p(coil.p_out, true).map_err(|e| e.0)?.t;
    let subcooling = t_sat_out - coil.t_out;
    let air_dp = cond_air_dp(geo, &coil, opc.t_air_c + 273.15, opc.p_air, opc.rh);
    let mut warnings = Vec::new();
    if coil.x_out >= 1.0 {
        warnings.push("superheated vapor at the outlet: the refrigerant does not condense completely".to_string());
    } else if coil.x_out > 0.0 {
        warnings.push(format!("two-phase outlet (x = {:.3}): no subcooling", coil.x_out));
    } else if opc.iterate_subcooling && (subcooling - opc.subcooling).abs() > 0.3 {
        warnings.push(format!(
            "outlet subcooling {subcooling:.2} K instead of {:.2} K (EVAP-COND's iteration stopped early or no flow reaches it)",
            opc.subcooling
        ));
    }
    if coil.t_out < opc.t_air_c + 273.15 + 0.3 {
        warnings.push("very small refrigerant / air approach at the outlet".into());
    }
    Ok(CondResult { coil, mdot, p_in, t_in, t_sat_in, t_sat_out, subcooling, air_dp, searched: false, warnings })
}

/// Runs the case described by `opc` on the coil `geo`. With the
/// subcooling iteration, EVAP-COND's own stopping rule is used unless
/// `COND_ROOT` is set (see [`run_opts`]).
pub fn run(table: &Table, geo: &CoilGeometry, set: &CdSet, opc: &CondOpc) -> Result<CondResult, String> {
    run_opts(table, geo, set, opc, crate::knob_set!("COND_ROOT"))
}

/// [`run`] with the choice of the subcooling iteration: `exact_root`
/// searches the flow that gives the target subcooling to 1e-4 K
/// (see [`solve_flow`]) instead of EVAP-COND's iteration, which stops
/// within about a quarter of a kelvin or after 25 evaluations.
pub fn run_opts(table: &Table, geo: &CoilGeometry, set: &CdSet, opc: &CondOpc, exact_root: bool) -> Result<CondResult, String> {
    let target = if !opc.iterate_subcooling {
        FlowTarget::Imposed
    } else if exact_root {
        FlowTarget::Subcooling(opc.subcooling)
    } else {
        FlowTarget::SubcoolingEvapCond(opc.subcooling)
    };
    run_target(table, geo, set, opc, target)
}

/// What fixes the refrigerant flow of a condenser case.
#[derive(Clone, Copy, Debug)]
pub enum FlowTarget {
    /// The flow of the case (`CondOpc::m_kgh`) is used as given.
    Imposed,
    /// EVAP-COND's iteration on the outlet subcooling (K).
    SubcoolingEvapCond(f64),
    /// Outlet subcooling (K), exact flow search.
    Subcooling(f64),
    /// Heat rejected (kW), exact flow search. Not an EVAP-COND option.
    Heat(f64),
    /// Outlet pressure (kPa), i.e. the refrigerant pressure drop, exact
    /// flow search. Not an EVAP-COND option.
    OutletPressure(f64),
}

/// Runs the case `opc` (inlet state and air) with the flow fixed by
/// `target`; `opc.m_kgh` is the imposed flow or the search start.
pub fn run_target(table: &Table, geo: &CoilGeometry, set: &CdSet, opc: &CondOpc, target: FlowTarget) -> Result<CondResult, String> {
    let t_air = opc.t_air_c + 273.15;
    let (p_in, t_in) = match opc.mode {
        12 => {
            let t_sat = opc.ref_a + 273.15;
            let p = table.sat_t(t_sat, false).map_err(|e| format!("saturation: {}", e.0))?.p;
            (p, t_sat + opc.ref_b)
        }
        11 => (opc.ref_a, opc.ref_b + 273.15),
        m => return Err(format!("condenser mode {m} not supported (11, 12)")),
    };
    let h_in = table
        .tp_flash(t_in, p_in, table.pc)
        .map_err(|e| format!("TPFLSH(inlet): {}", e.0))?
        .h
        / table.mm;
    // Identical slabs in parallel: one slab is evaluated, with its share of
    // the air (`coil::evaluate`) and of the refrigerant; `scale` brings the
    // flow and the capacity back to the whole coil.
    let n_slabs = geo.n_slabs.max(1) as f64;
    let scale = |r: Result<CondResult, String>| -> Result<CondResult, String> {
        let mut r = r?;
        r.mdot *= n_slabs;
        r.coil.q *= n_slabs;
        Ok(r)
    };
    let base = CoilIn {
        p_in,
        h_in,
        mdot: opc.m_kgh / 3600.0 / n_slabs,
        t_air,
        p_air: opc.p_air,
        rh: opc.rh,
        airflow_m3min: geo.airflow_m3min,
        airflow_adjust: set.airflow_adjust,
        n_sections: set.n_sections,
    };
    let eval = |m: f64| -> Result<CondResult, String> {
        let c = evaluate(table, geo, set.corr, &CoilIn { mdot: m, ..base })?;
        outcome(table, geo, opc, c, m, p_in, t_in)
    };
    let subcooling_flow = |sc: f64| solve_flow(&eval, base.mdot, |r| r.subcooling - sc, 1e-4, sc.max(1.0));
    // Each target is written as a gap that is positive when the flow must
    // rise: subcooling, outlet pressure fall with the flow, the heat
    // rejected grows with it.
    scale(match target {
        FlowTarget::Imposed => eval(base.mdot),
        // EVAP-COND's iteration has no way back from a start flow, or a step,
        // that leaves the property table: the exact search takes over.
        FlowTarget::SubcoolingEvapCond(sc) => iterate_subcooling(table, sc, base.mdot, h_in, &eval).or_else(|e| {
            let mut r = subcooling_flow(sc).map_err(|_| e)?;
            r.searched = true;
            Ok(r)
        }),
        FlowTarget::Subcooling(sc) => subcooling_flow(sc),
        FlowTarget::Heat(q) => {
            let q = q / n_slabs;
            solve_flow(&eval, base.mdot, |r| q - r.coil.q, 1e-6 * q.abs().max(1e-3), q.abs().max(1e-3))
        }
        FlowTarget::OutletPressure(p) => {
            if p >= p_in {
                return Err(format!("outlet pressure {p:.1} kPa must be below the inlet pressure {p_in:.1} kPa"));
            }
            solve_flow(&eval, base.mdot, |r| r.coil.p_out - p, 1e-4, p_in - p)
        }
    })
}

/// Searches the flow (kg/s) where `gap` vanishes, `gap` falling as the
/// flow rises: bracketing from `m0` by factors of 1.25, then regula falsi
/// (Illinois) with a bisection fallback, until |gap| < `tol`. A failed
/// evaluation counts as "flow too high" (gap = −`fail`). When the target
/// cannot be bracketed (between 1 % and 100 times `m0`), or lies beyond the
/// highest flow that can be evaluated, the closest evaluation is returned.
pub fn solve_flow(
    eval: &dyn Fn(f64) -> Result<CondResult, String>,
    m0: f64,
    gap: impl Fn(&CondResult) -> f64,
    tol: f64,
    fail: f64,
) -> Result<CondResult, String> {
    // Closest evaluation on the low flow side, for a search that ends on a
    // failed one: the flow limit is reached before the target. On the other
    // side the target lies among flows that leave the table, and the error
    // tells it.
    let best: std::cell::RefCell<Option<CondResult>> = Default::default();
    let eval = |m: f64| {
        let r = eval(m);
        if let Ok(r) = &r {
            let mut b = best.borrow_mut();
            if gap(r) > 0.0 && b.as_ref().is_none_or(|b| gap(r) < gap(b)) {
                *b = Some(r.clone());
            }
        }
        r
    };
    let r = bracket_flow(&eval, m0, &gap, tol, fail);
    r.or_else(|e| best.take().ok_or(e))
}

/// Search of [`solve_flow`].
fn bracket_flow(
    eval: &dyn Fn(f64) -> Result<CondResult, String>,
    m0: f64,
    gap: &dyn Fn(&CondResult) -> f64,
    tol: f64,
    fail: f64,
) -> Result<CondResult, String> {
    let f = |r: &Result<CondResult, String>| match r {
        Ok(r) => gap(r),
        Err(_) => -fail,
    };
    let mut lo = m0;
    let mut r_lo = eval(lo);
    let mut f_lo = f(&r_lo);
    let (mut hi, mut f_hi, mut r_hi);
    if f_lo > 0.0 {
        // Flow too low: raise it.
        hi = lo;
        loop {
            hi *= 1.25;
            r_hi = eval(hi);
            f_hi = f(&r_hi);
            if f_hi <= 0.0 {
                break;
            }
            lo = hi;
            r_lo = r_hi;
            f_lo = f_hi;
            if hi > 100.0 * m0 {
                return r_lo;
            }
        }
    } else {
        hi = lo;
        r_hi = r_lo;
        f_hi = f_lo;
        loop {
            lo *= 0.8;
            r_lo = eval(lo);
            f_lo = f(&r_lo);
            if f_lo > 0.0 {
                break;
            }
            hi = lo;
            r_hi = r_lo;
            f_hi = f_lo;
            if lo < 0.01 * m0 {
                return r_hi;
            }
        }
    }
    let mut side = 0;
    for _ in 0..80 {
        let mut m = if r_hi.is_ok() && (f_lo - f_hi).abs() > 1e-12 {
            lo - f_lo * (hi - lo) / (f_hi - f_lo)
        } else {
            0.5 * (lo + hi)
        };
        if !(m > lo.min(hi) && m < lo.max(hi)) {
            m = 0.5 * (lo + hi);
        }
        let r = eval(m);
        let fm = f(&r);
        if r.is_ok() && fm.abs() < tol {
            return r;
        }
        if fm > 0.0 {
            lo = m;
            f_lo = fm;
            if side == 1 {
                f_hi *= 0.5;
            }
            side = 1;
        } else {
            hi = m;
            f_hi = fm;
            r_hi = r;
            if side == -1 {
                f_lo *= 0.5;
            }
            side = -1;
        }
        if (hi - lo).abs() < 1e-7 * m0 {
            break;
        }
    }
    eval(0.5 * (lo + hi))
}

/// Subcooling iteration of EVAP-COND, on the flow in kg/h.
///
/// Each pass evaluates the coil and compares its outlet enthalpy with the
/// liquid enthalpy at (T_bubble(P_out) − target, P_out). It stops when the
/// gap is below a quarter of the liquid cp (≈ 0.25 K of subcooling), when
/// the bounded secant (same as the evaporator's) has
/// closed its bracket to 0.5 % of the flow, or after 25 evaluations, and
/// returns the last evaluation. A relative flow change above 5 % is
/// limited to −30 % downwards and to `1.5 |Δh/(h_in − h_out)| +
/// ln(1 + r)/10` upwards.
fn iterate_subcooling(
    table: &Table,
    target: f64,
    mdot0: f64,
    h_in: f64,
    eval: &dyn Fn(f64) -> Result<CondResult, String>,
) -> Result<CondResult, String> {
    let mut sec = crate::evap::run::Secant::new();
    let mut m = mdot0 * 3600.0;
    let step = m * f64::from(0.1f32);
    let mut last = eval(mdot0)?;
    for _ in 1..26 {
        let c = &last.coil;
        let t_bub = table.sat_at_p(c.p_out, true).map_err(|e| e.0)?.t;
        let t_tg = t_bub - target;
        let (h_tg, cp) = liquid_tp(table, t_tg, c.p_out)?;
        let diff = h_tg - c.h_out;
        if crate::knob_set!("COND_ITER_TRACE") {
            eprintln!("ITER m={m:.4} kg/h h_out={:.5} h_tg={h_tg:.5} diff={diff:.5} cp={cp:.5} sc={:.3}", c.h_out, last.subcooling);
        }
        if diff.abs() < cp * f64::from(0.25f32) {
            break;
        }
        let tol = m * f64::from(0.005f32);
        let Some(m_new) = sec.update_checked(m, diff, step, 0.0, 10000.0, tol) else {
            break;
        };
        let mut r = (m_new - m) / m;
        if crate::knob_set!("COND_ITER_TRACE") {
            eprintln!("  secant r={r:.6} g={:.6} h_in={h_in:.5}", (diff / (h_in - c.h_out)).abs());
        }
        if r.abs() > f64::from(0.05f32) {
            if r <= 0.0 {
                r = r.max(f64::from(-0.3f32));
            } else {
                let g = (diff / (h_in - c.h_out)).abs();
                r = r.min(g * 1.5 + (1.0 + r).ln() / 10.0);
            }
        }
        m *= 1.0 + r;
        last = eval(m / 3600.0)?;
    }
    Ok(last)
}

/// Liquid enthalpy and cp (kJ/kg, kJ/kg K) at (T, P), as REFPROP's TPFLSH
/// that EVAP-COND calls for the target of the subcooling iteration.
///
/// The table TP flash is off by up to ~2 kJ/kg within 4 K of the bubble
/// line (and fails within 0.2 K): its liquid rows interpolate towards the
/// first two-phase node. With an equation of state (R32, R134a, propane,
/// R410A) the density is solved at (T, P); otherwise, within 5 K of the
/// bubble point, a quadratic in T through the saturated liquid of the
/// table at P and the table states 5 and 10 K below (≤ 0.03 kJ/kg on R32
/// against the equation of state).
pub fn liquid_tp(table: &Table, t: f64, p: f64) -> Result<(f64, f64), String> {
    let mm = table.mm;
    let rho0 = table.vols_pt(p, t, table.pc).map(|(vl, _)| 1.0 / vl);
    let solve = |pf: &dyn Fn(f64) -> f64, mut rho: f64| -> Option<f64> {
        for _ in 0..50 {
            let f = pf(rho) - p;
            let d = (pf(rho * (1.0 + 1e-7)) - pf(rho)) / (rho * 1e-7);
            rho -= f / d;
            if f.abs() < 1e-8 * p {
                return Some(rho);
            }
        }
        None
    };
    if !crate::knob_set!("COND_TARGET_TABLE") {
        if let Some(r0) = rho0 {
            if table.fluid.eq_ignore_ascii_case("R32") {
                use crate::evap::eos;
                let pf = |r: f64| r * eos::R * t * (1.0 + eos::phir(t, r).p01);
                if let Some(r) = solve(&pf, r0) {
                    return Ok((eos::h_tr(t, r) / mm, eos::cvcp(t, r).1 / mm));
                }
            } else if let Some(e) = crate::evap::section::gen_eos(table) {
                let pf = |r: f64| e.p(t, r);
                if let Some(r) = solve(&pf, r0) {
                    return Ok((e.h(t, r) / mm, e.cvcp(t, r).1 / mm));
                }
            }
        }
    }
    let tp = |t: f64| -> Result<f64, String> {
        Ok(table.tp_flash(t, p, table.pc).map_err(|e| format!("TPFLSH(liquid): {}", e.0))?.h / mm)
    };
    let s = table.sat_at_p(p, true).map_err(|e| e.0)?;
    let t0 = s.t;
    if t0 - t >= 5.0 || crate::knob_set!("COND_TARGET_TABLE") {
        let (vl, _) = table
            .vols_pt(p, t, table.pc)
            .ok_or_else(|| format!("liquid volume at P={p:.2}, T={t:.3}"))?;
        return Ok((tp(t)?, crate::cond::section::cp_tv(table, p, t, vl, false)?));
    }
    let (t1, t2) = (t0 - 5.0, t0 - 10.0);
    let (h0, h1, h2) = (s.h / mm, tp(t1)?, tp(t2)?);
    let l0 = (t - t1) * (t - t2) / ((t0 - t1) * (t0 - t2));
    let l1 = (t - t0) * (t - t2) / ((t1 - t0) * (t1 - t2));
    let l2 = (t - t0) * (t - t1) / ((t2 - t0) * (t2 - t1));
    let d0 = ((t - t1) + (t - t2)) / ((t0 - t1) * (t0 - t2));
    let d1 = ((t - t0) + (t - t2)) / ((t1 - t0) * (t1 - t2));
    let d2 = ((t - t0) + (t - t1)) / ((t2 - t0) * (t2 - t1));
    Ok((h0 * l0 + h1 * l1 + h2 * l2, h0 * d0 + h1 * d1 + h2 * d2))
}

/// Condensing table of a fluid shipped in `data/fluids/` (`<fluid>.cnd`).
pub fn fluid_cond_table_path(name: &str) -> PathBuf {
    crate::evap::table::locate_fluid_file(&format!(
        "{}.cnd",
        crate::evap::table::fluid_file_stem(name)
    ))
}

/// Table of a case: `TABLE/TABLE.CND` when present, otherwise the shipped
/// table of `FLUID` (R32 by default).
pub fn cond_table_path(dir: &Path) -> PathBuf {
    // EVAP-COND writes TABLE.CND; accept the lower-case spelling the
    // evaporator uses (`table.evp`).
    if let Some(local) = ["TABLE/TABLE.CND", "TABLE/table.cnd"].iter().map(|f| dir.join(f)).find(|p| p.is_file()) {
        local
    } else {
        let fluid = crate::knob_var!("FLUID").unwrap_or_else(|_| "R32".to_string());
        fluid_cond_table_path(&fluid)
    }
}

/// Runs a case directory holding `HX/COND.opc`, `HX/cdset.txt`,
/// `HX/COND.dat` and optionally `TABLE/TABLE.CND`.
pub fn run_case(dir: &Path) -> Result<CondResult, String> {
    run_case_with(dir, &crate::evap::air_dp::AirDpOptions::default())
}

/// [`run_case`] with air-side pressure drop options.
pub fn run_case_with(dir: &Path, air_dp: &crate::evap::air_dp::AirDpOptions) -> Result<CondResult, String> {
    CondCase::load(dir, air_dp)?.run()
}

/// Input files of a case directory.
pub struct CondCase {
    pub table: Table,
    pub geo: CoilGeometry,
    pub set: CdSet,
    pub opc: CondOpc,
}

impl CondCase {
    pub fn load(dir: &Path, air_dp: &crate::evap::air_dp::AirDpOptions) -> Result<Self, String> {
        let rd = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()));
        let find = |f: &str| crate::evap::driver::find(dir, f);
        let opc = parse_opc(&rd(&find("COND.opc")?)?)?;
        let set = parse_cdset(&rd(&find("cdset.txt")?)?)?;
        let dat = find("COND.dat")?;
        let mut geo = CoilGeometry::parse(&rd(&dat)?)?;
        geo.check_dimensions().map_err(|e| format!("{}: {e}", dat.display()))?;
        geo.air_dp = *air_dp;
        let table = Table::load(cond_table_path(dir))?;
        Ok(CondCase { table, geo, set, opc })
    }

    pub fn run(&self) -> Result<CondResult, String> {
        crate::evap::table::reset_out_of_table();
        run(&self.table, &self.geo, &self.set, &self.opc).map_err(|e| self.table.explain_error(&e))
    }

    /// Summary in the layout of EVAP-COND's condenser `SI.RES`, as the web
    /// interface exports it.
    pub fn si_res(&self, r: &CondResult) -> String {
        use std::fmt::Write;
        let CondCase { table, geo, set, opc } = self;
        let c = |t: f64| t - 273.15;
        let coil = &r.coil;
        let n_slabs = geo.n_slabs.max(1) as f64;
        let fan_kw = geo.fan_power_w / 1000.0;
        let corr = if set.airflow_adjust { air_flow_correction(opc.p_air, opc.t_air_c + 273.15) } else { 1.0 };
        let air: String = coil.t_air_rows.iter().map(|&t| format!("{:6.1}", c(t))).collect();
        let t_fan = c(coil.t_air_out) + fan_kw / (n_slabs * coil.m_air * 1.006);
        let mut o = String::new();
        // Writing to a `String` cannot fail.
        macro_rules! line {
            ($($t:tt)*) => { let _ = writeln!(o, $($t)*); };
        }
        line!("  -----------------------CONDENSER SIMULATION SUMMARY------------------------\n ");
        line!("  Coil: COND.dat                                            Number of slabs: {}\n ", geo.n_slabs);
        line!("  REFRIGERANT: {}   (RustEvap, option {})\n ", table.fluid, opc.mode);
        line!("  REFRIGERANT SIDE");
        line!("  Refrigerant mass flow rate:        {:8.1}           [kg/h]", r.mdot * 3600.0);
        line!("  HX heating capacity:               {:10.3}           [kW]", coil.q);
        line!("  Fan power:                         {:10.3} [kW]", fan_kw);
        line!("  Heating capacity with fan heat:    {:10.3} [kW]", coil.q + fan_kw);
        line!("  Inlet and outlet temperatures:     {:8.1} {:8.1}     [C]", c(r.t_in), c(coil.t_out));
        line!("  Saturated inlet temp. and superheat:{:7.1} {:8.1}     [C]", c(r.t_sat_in), r.t_in - r.t_sat_in);
        line!("  Sat. outlet temp. and subcooling:  {:8.1} {:8.1}     [C]", c(r.t_sat_out), r.subcooling.max(0.0));
        line!("  Inlet and outlet pressures:        {:8.1} {:8.1}   [kPa]", r.p_in, coil.p_out);
        line!("  Inlet and outlet qualities:        {:8.3} {:8.3}\n ", 1.0, coil.x_out);
        line!("  AIR SIDE");
        line!("  Air vol. flow rate (std. air):     {:8.1}        [m^3/min]", geo.airflow_m3min);
        line!("  Air temperature distribution [C]:{air}");
        line!("  Air temperature downstream the fan:{t_fan:6.1}   [C]");
        line!("  Flow rate correction multiplier (temp. & pressure):{corr:7.3}");
        match &r.air_dp {
            Ok(d) => { line!("  Air pressure drop (not in EVAP-COND): {:8.1} [Pa]  ({})\n ", d.total, d.correlation); }
            Err(e) => { line!("  Air pressure drop (not in EVAP-COND): not available ({e})\n "); }
        }
        line!("  CONDITION OF REFRIGERANT LEAVING OUTLET TUBES");
        line!("  Tube     Quality    Temperature    Subcooling   Ref. M. Fract.");
        line!("    #        (-)          (C)           (C)          (-)\n");
        let m_slab = r.mdot / n_slabs;
        for t in (1..=geo.n_tubes()).filter(|&t| geo.next[t - 1] == 0) {
            let s = &coil.tubes[t];
            let sc = if s.x_out <= 0.0 { r.t_sat_out - s.t_out } else { 0.0 };
            line!("  {t:3}     {:7.3}      {:7.1}       {sc:7.1}        {:7.3}", s.x_out, c(s.t_out), s.mdot / m_slab);
        }
        line!(" \n  Multiplier for refrig. heat transfer coeff: {:4.2}", geo.h_ref_mult);
        line!("  Multiplier for refrigerant pressure drop..: {:4.2}", geo.dp_ref_mult);
        line!("  Multiplier for air-side heat trans. coeff.: {:4.2}", geo.h_air_mult);
        for w in r.warnings.iter().cloned().chain(crate::evap::knobs::active_summary()) {
            line!("  WARNING: {w}");
        }
        line!(" \n  ---------------------------------------------------------------------------");
        o
    }
}

/// Writes `Results/COND_SI.RES` in the case directory. Not `SI.RES`, which
/// `run_evap` writes: a case may hold an evaporator and a condenser.
pub fn write_si_res(dir: &Path, case: &CondCase, r: &CondResult) -> Result<PathBuf, String> {
    let out = dir.join("Results");
    let path = out.join("COND_SI.RES");
    std::fs::create_dir_all(&out)
        .and_then(|()| std::fs::write(&path, case.si_res(r)))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// EVAP-COND's sample condenser (`COND.dat`, option 12, R32, Shah,
    /// flow iterated on 5 K of subcooling), shipped in `examples/`.
    #[test]
    fn sample_case() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/evap-cond");
        let r = run_case(&dir).unwrap();
        assert!((r.mdot * 3600.0 - 305.26).abs() < 0.01, "m {}", r.mdot * 3600.0);
        assert!((r.coil.q - 23.343).abs() < 5e-4, "Q {}", r.coil.q);
        assert!((r.subcooling - 5.0).abs() < 0.25);
        assert_eq!(r.coil.m_inlets.len(), 3);
    }

    /// Inputs of a reference case under `tests/data/cond/<name>`, with the
    /// shipped table of `fluid`.
    fn ref_case(name: &str, fluid: &str) -> (Table, CoilGeometry, CdSet, CondOpc) {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cond").join(name).join("HX");
        let rd = |f: &str| std::fs::read_to_string(dir.join(f)).unwrap();
        let table = Table::load(fluid_cond_table_path(fluid)).unwrap();
        let geo = CoilGeometry::parse(&rd("COND.dat")).unwrap();
        (table, geo, parse_cdset(&rd("cdset.txt")).unwrap(), parse_opc(&rd("COND.opc")).unwrap())
    }

    fn rel(a: f64, b: f64) -> f64 {
        (a / b - 1.0).abs()
    }

    /// Each reference case checks the model against EVAP-COND (values of
    /// its summary, within 0.1 % unless stated) and pins the current result
    /// (`REG` messages) to catch unintended changes.
    #[test]
    fn ref_r410a_high_dp() {
        // R410A, fixed flow 349.4 kg/h, 4 circuits on grooved tubes, 700 kPa
        // of pressure drop: circuit balancing and section chaining.
        let (t, g, s, o) = ref_case("r410a_high_dp", "R410A");
        let r = run(&t, &g, &s, &o).unwrap();
        assert!((r.coil.q - 8.649214).abs() < 1e-5, "REG Q {}", r.coil.q);
        assert!((r.coil.p_out - 1243.5183).abs() < 1e-3, "REG P_out {}", r.coil.p_out);
        assert!(rel(r.coil.q, 8.653) < 1e-3, "Q {}", r.coil.q);
        assert!((r.coil.p_out - 1244.4).abs() < 1.0, "P_out {}", r.coil.p_out);
    }

    #[test]
    fn ref_r454b_3sec() {
        // R454B, 3 sections per tube, flow iterated on 7.27 K of
        // subcooling: end of condensation and liquid sections in the same
        // tube. End to end the iteration stops 0.5 % of flow higher than
        // EVAP-COND (without the REFPROP fluid files, see `evap::fld`), so
        // the coil is also checked at EVAP-COND's flow.
        let (t, g, s, o) = ref_case("r454b_3sec", "R454B");
        let r = run(&t, &g, &s, &o).unwrap();
        let fixed = CondOpc { m_kgh: 118.7, iterate_subcooling: false, ..o };
        let rf = run(&t, &g, &s, &fixed).unwrap();
        assert!((r.coil.q - 7.731656).abs() < 1e-5, "REG Q {}", r.coil.q);
        assert!((r.mdot * 3600.0 - 119.263859).abs() < 1e-4, "REG m {}", r.mdot * 3600.0);
        assert!((rf.coil.q - 7.711335).abs() < 1e-5, "REG Q fixed {}", rf.coil.q);
        assert!(rel(r.mdot * 3600.0, 118.7) < 5e-3, "m {}", r.mdot * 3600.0);
        assert!(rel(rf.coil.q, 7.713) < 5e-3, "Q at EVAP-COND's flow {}", rf.coil.q);
    }

    #[test]
    fn ref_r32_wide_fins() {
        // R32, 2.5 mm fin pitch: large subcooling, the rear liquid tubes
        // reach the air temperature (no heat from the air).
        let (t, g, s, o) = ref_case("r32_wide_fins", "R32");
        let r = run(&t, &g, &s, &o).unwrap();
        assert!((r.coil.q - 12.626745).abs() < 1e-5, "REG Q {}", r.coil.q);
        assert!((r.mdot * 3600.0 - 166.820570).abs() < 1e-4, "REG m {}", r.mdot * 3600.0);
        assert!(rel(r.coil.q, 12.628) < 1e-3, "Q {}", r.coil.q);
        assert!(rel(r.mdot * 3600.0, 166.8) < 1e-3, "m {}", r.mdot * 3600.0);
        assert!((r.coil.p_out - 2708.7).abs() < 0.5, "P_out {}", r.coil.p_out);
    }

    #[test]
    fn ref_r152a_mode11() {
        // R152a, option 11 (inlet pressure and temperature), Traviss,
        // grooved tubes, 3 sections per tube.
        let (t, g, s, o) = ref_case("r152a_mode11", "R152a");
        let r = run(&t, &g, &s, &o).unwrap();
        assert!((r.coil.q - 15.314245).abs() < 1e-5, "REG Q {}", r.coil.q);
        assert!((r.mdot * 3600.0 - 194.660216).abs() < 1e-4, "REG m {}", r.mdot * 3600.0);
        assert!(rel(r.coil.q, 15.305) < 1e-3, "Q {}", r.coil.q);
        assert!(rel(r.mdot * 3600.0, 194.6) < 1e-3, "m {}", r.mdot * 3600.0);
        assert!((r.coil.p_out - 720.4).abs() < 0.5, "P_out {}", r.coil.p_out);
    }

    #[test]
    fn parse_inputs() {
        let opc = parse_opc("12\na ,27.6\nb ,101.42\nc ,0.6\nd ,45\ne ,20.5\nf ,250\ng ,1\nh ,5\n").unwrap();
        assert_eq!(opc.mode, 12);
        assert!(opc.iterate_subcooling);
        // Air temperature, air pressure, RH in percent, flow.
        for (t, p, rh, m, msg) in [
            (300.0, 101.42, 0.6, 250.0, "air temperature"),
            (27.6, -5.0, 0.6, 250.0, "air pressure"),
            (27.6, 101.42, 60.0, 250.0, "write 0.6 for 60%"),
            (27.6, 101.42, 0.6, -1.0, "refrigerant flow"),
        ] {
            let txt = format!("12\na ,{t}\nb ,{p}\nc ,{rh}\nd ,45\ne ,20.5\nf ,{m}\ng ,1\nh ,5\n");
            let e = parse_opc(&txt).unwrap_err();
            assert!(e.contains(msg), "{e}");
        }
        let set = parse_cdset("HTC ,3\t!1=Travis, 2=Shah, 3=Hajal\nadj ,0\nsec ,4\n").unwrap();
        assert_eq!((set.corr, set.airflow_adjust, set.n_sections), (3, false, 4));
    }
}
