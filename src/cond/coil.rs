//! Condenser coil: refrigerant network, air rows, circuit flow split.
//!
//! The `.dat` "next tube" table gives the refrigerant path in flow
//! direction for the condenser: inlet tubes are those no other tube points
//! to, the outlet tubes point to 0. Branches may merge (several inlets
//! feeding one subcooler trunk); the inlet flows are split so that the
//! branches reach each merge at the same pressure.

use crate::cond::section::{tube, CondAir, CondGeom};
use crate::evap::air::{air_props, AirMode};
use crate::evap::core::tube_air_htc;
use crate::evap::geom::CoilGeometry;
use crate::evap::table::Table;

/// Air density used by EVAP-COND to turn the volume flow into mass flow.
const RHO_AIR: f64 = 1.1997820138931274;

/// Inputs of a coil evaluation.
#[derive(Clone, Copy, Debug)]
pub struct CoilIn {
    pub p_in: f64,
    /// Inlet enthalpy (kJ/kg).
    pub h_in: f64,
    /// Refrigerant flow (kg/s).
    pub mdot: f64,
    /// Air inlet temperature (K), pressure (kPa), relative humidity.
    pub t_air: f64,
    pub p_air: f64,
    pub rh: f64,
    /// Air volume flow (m³/min).
    pub airflow_m3min: f64,
    /// Temperature/pressure air flow correction (`cdset.txt`).
    pub airflow_adjust: bool,
    pub n_sections: usize,
}

/// State of one tube after the last pass.
#[derive(Clone, Copy, Debug, Default)]
pub struct TubeState {
    pub p_in: f64,
    pub h_in: f64,
    pub t_in: f64,
    pub x_in: f64,
    pub p_out: f64,
    pub h_out: f64,
    pub t_out: f64,
    pub x_out: f64,
    pub q: f64,
    pub mdot: f64,
    pub t_air_in: f64,
    pub t_air_out: f64,
    pub h_air: f64,
    pub m_air: f64,
}

/// Result of a coil evaluation.
#[derive(Clone, Debug)]
pub struct CoilOut {
    /// Heat rejected (kW).
    pub q: f64,
    pub p_out: f64,
    pub h_out: f64,
    pub t_out: f64,
    pub x_out: f64,
    /// Mixed air outlet temperature (K).
    pub t_air_out: f64,
    /// Mean air temperature after each row (K), inlet first.
    pub t_air_rows: Vec<f64>,
    pub tubes: Vec<TubeState>,
    /// Flow of each inlet branch (kg/s).
    pub m_inlets: Vec<f64>,
    pub passes: usize,
    /// Air mass flow through the coil (kg/s).
    pub m_air: f64,
}

/// Refrigerant network in flow order.
struct Network {
    /// Tubes in topological (flow) order.
    order: Vec<usize>,
    /// Upstream tubes of each tube.
    prev: Vec<Vec<usize>>,
    /// Downstream tube (0 = outlet).
    next: Vec<usize>,
    inlets: Vec<usize>,
    outlets: Vec<usize>,
    /// Inlet branch feeding each tube (single-inlet tubes only), or None
    /// once branches have merged.
    branch_of: Vec<Option<usize>>,
}

fn network(geo: &CoilGeometry) -> Result<Network, String> {
    let nt = geo.n_tubes();
    if geo.next.len() < nt {
        return Err("condenser: tube table shorter than the coil".into());
    }
    let mut next = vec![0usize; nt + 1];
    let mut prev = vec![Vec::new(); nt + 1];
    for t in 1..=nt {
        let n = geo.next[t - 1];
        if n > nt {
            return Err(format!("condenser: tube {t} points to {n}"));
        }
        next[t] = n;
        if n != 0 {
            prev[n].push(t);
        }
    }
    let inlets: Vec<usize> = (1..=nt).filter(|&t| prev[t].is_empty()).collect();
    let outlets: Vec<usize> = (1..=nt).filter(|&t| next[t] == 0).collect();
    // Kahn's order.
    let mut indeg: Vec<usize> = (0..=nt).map(|t| if t == 0 { 0 } else { prev[t].len() }).collect();
    let mut order = Vec::with_capacity(nt);
    let mut stack: Vec<usize> = inlets.iter().rev().copied().collect();
    while let Some(t) = stack.pop() {
        order.push(t);
        let n = next[t];
        if n != 0 {
            indeg[n] -= 1;
            if indeg[n] == 0 {
                stack.push(n);
            }
        }
    }
    if order.len() != nt {
        return Err("condenser: refrigerant network has a loop".into());
    }
    let mut branch_of = vec![None; nt + 1];
    for &t in &order {
        branch_of[t] = if prev[t].is_empty() {
            inlets.iter().position(|&i| i == t)
        } else if prev[t].len() == 1 {
            branch_of[prev[t][0]]
        } else {
            None
        };
    }
    Ok(Network { order, prev, next, inlets, outlets, branch_of })
}

/// Air flow correction of EVAP-COND for the air pressure (kPa) and
/// temperature (K).
pub(crate) fn air_flow_correction(p_air: f64, t_air: f64) -> f64 {
    ((p_air / f64::from(101.325f32)) * (f64::from(299.82f32) / t_air)).abs().powf(f64::from(0.64f32))
}

/// Evaluates the coil at a given refrigerant flow.
pub fn evaluate(table: &Table, geo: &CoilGeometry, corr: i32, inp: &CoilIn) -> Result<CoilOut, String> {
    let nt = geo.n_tubes();
    let net = network(geo)?;
    let g = CondGeom::new(geo, corr);
    let air_net = geo.air_network();
    let k_prof = geo.k_profile();
    let corr_air = if inp.airflow_adjust { air_flow_correction(inp.p_air, inp.t_air) } else { 1.0 };
    // The per-tube air flows are set before the temperature/pressure
    // correction is applied; `COND_AIR_CORR=1`
    // applies it to the tube flows.
    let corr_air = if crate::knob_set!("COND_AIR_CORR") { corr_air } else { 1.0 };
    let m_air_total = RHO_AIR * inp.airflow_m3min / (geo.n_slabs.max(1) as f64 * 60.0) * corr_air;
    let m_air_tube: Vec<f64> = (0..=nt)
        .map(|t| if t == 0 { 0.0 } else { m_air_total * air_net.frac[t] })
        .collect();
    let w_in = air_props(AirMode::FromRh, inp.t_air, inp.p_air, inp.rh, 0.0).w;

    // Position of each tube along its path from the inlet (bend type of
    // grooved tubes).
    let mut depth = vec![0usize; nt + 1];
    for &t in &net.order {
        depth[t] = if net.prev[t].is_empty() { 1 } else { depth[net.prev[t][0]] + 1 };
    }
    let n_in = net.inlets.len();
    let mut m_in = vec![inp.mdot / n_in as f64; n_in];
    let mut st = vec![TubeState::default(); nt + 1];
    let mut dp_prev = vec![0.0f64; nt + 1];
    let mut dt_prev = vec![0.0f64; nt + 1];
    let mut dx_prev = vec![0.0f64; nt + 1];
    // Initial air: inlet temperature everywhere.
    for t in 1..=nt {
        st[t].t_air_out = inp.t_air;
        st[t].t_air_in = inp.t_air;
    }
    let f_in = crate::cond::section::flash(table, inp.p_in, inp.h_in * table.mm)
        .map_err(|e| format!("PHFLSH(inlet): {}", e.0))?;
    let x_in = if f_in.q.is_finite() { f_in.q.clamp(0.0, 1.0) } else { 1.0 };

    let mut q_prev = f64::NAN;
    let mut passes = 0;
    // Pass loop as in EVAP-COND: at most 21 passes; after pass 12 it stops
    // as soon as the outlet pressures of the circuits agree within 0.5 kPa
    // (1 kPa at the previous pass) and the mixed outlet enthalpy moved by
    // less than 0.2 % of the coil Δh (0.5 % at the previous pass). The
    // state is then that of the last pass, not a converged one (the last
    // liquid tubes may still oscillate), with the air inlet of single-
    // parent tubes relaxed by 0.5. Against EVAP-COND (192 cases): all under
    // 1 % on Q, ṁ and ΔP.
    // `COND_RUST_PASSES=1` = loop iterated to convergence.
    let rust_conv = crate::knob_set!("COND_RUST_PASSES");
    let max_pass: usize = crate::knob_var!("COND_MAX_PASS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(if rust_conv { 200 } else { 21 });
    let mut h_mix_prev = 0.0f64;
    let mut ratio_prev = 0.0f64;
    let mut spread_prev = f64::INFINITY;
    // Air inlet of the tubes with a single upstream tube, relaxed 0.5/0.5
    // with its previous value; `COND_NO_AIR_RELAX=1` = no relaxation.
    let air_relax = !rust_conv && !crate::knob_set!("COND_NO_AIR_RELAX");
    let mut t_air_used = vec![inp.t_air; nt + 1];
    // Previous (fractions, branch Δp) of EVAP-COND's split update.
    let mut split_prev: Option<(Vec<f64>, Vec<f64>)> = None;
    for pass in 0..max_pass {
        passes = pass + 1;
        // Tube flows from the inlet split.
        let mut m_tube = vec![0.0f64; nt + 1];
        for &t in &net.order {
            m_tube[t] = if net.prev[t].is_empty() {
                m_in[net.inlets.iter().position(|&i| i == t).unwrap()]
            } else {
                net.prev[t].iter().map(|&u| m_tube[u]).sum()
            };
        }
        let mut q_tot = 0.0;
        for &t in &net.order {
            // Refrigerant inlet: coil inlet or mix of the upstream outlets.
            let (p0, h0, t0, x0) = if net.prev[t].is_empty() {
                (inp.p_in, inp.h_in, f_in.t, x_in)
            } else {
                let m: f64 = net.prev[t].iter().map(|&u| m_tube[u]).sum();
                let p: f64 = net.prev[t].iter().map(|&u| st[u].p_out * m_tube[u]).sum::<f64>() / m;
                let h: f64 = net.prev[t].iter().map(|&u| st[u].h_out * m_tube[u]).sum::<f64>() / m;
                let f = crate::cond::section::flash(table, p, h * table.mm)
                    .map_err(|e| format!("PHFLSH(mix): {}", e.0))?;
                (p, h, f.t, if f.q.is_finite() { f.q } else { 1.0 })
            };
            // Air inlet: weighted outlets of the upstream tubes.
            let up = |u: usize| if u == 0 { inp.t_air } else { st[u].t_air_out };
            let (u1, u2) = (air_net.p1[t], air_net.p2[t]);
            let single = u2 == 0 || (air_net.w1[t] > 0.99 && air_net.w2[t] < 0.01);
            let t_air = if u1 == 0 && u2 == 0 {
                inp.t_air
            } else if single {
                if air_relax && pass > 0 {
                    0.5 * t_air_used[t] + 0.5 * up(u1)
                } else {
                    up(u1)
                }
            } else {
                // Mix of the upstream outlets weighted by their air flows.
                let a = air_net.w1[t] * m_air_tube[u1];
                let b = air_net.w2[t] * m_air_tube[u2];
                crate::evap::air::mix_air(101.325, a, up(u1), w_in, b, up(u2), w_in).t
            };
            t_air_used[t] = t_air;
            // Air properties at the mean of the tube inlet and of its outlet
            // at the previous pass.
            let t_mean = if crate::knob_set!("COND_AIR_TIN") { t_air } else { 0.5 * (t_air + st[t].t_air_out) };
            let ap = air_props(AirMode::FromW, t_mean, inp.p_air, 0.0, w_in);
            let k_band = if crate::knob_set!("COND_KPROF") { k_prof[t] } else { 1.0 };
            let htc = tube_air_htc(geo, t, k_band, m_air_tube[t], &ap, 0.0, 0.0)?;
            // EVAP-COND lets no heat flow from the air to the refrigerant: when
            // the refrigerant enters below the air, the tube sees air at
            // 0.1 K under the refrigerant,
            // and its outlet air starts from there as well.
            let t_air_sec = if t0 <= t_air - f64::from(0.1f32) { t0 - f64::from(0.1f32) } else { t_air };
            if crate::knob_set!("COND_CLAMP_TRACE") && (t_air - t0 - 0.1).abs() < 0.01 {
                eprintln!("CLAMP pass {pass} tube {t} t0={t0:.6} t_air={t_air:.6} margin={:.6}", t_air - t0 - f64::from(0.1f32));
            }
            let air = CondAir { t: t_air_sec, cp: ap.cp, m: m_air_tube[t], h: htc.h_eff };
            let o = tube(table, &g, &air, p0, h0, t0, x0, m_tube[t], inp.n_sections, dp_prev[t], dt_prev[t], dx_prev[t])?;
            // Return bend after the tube (same routine as the evaporator
            // bend): EVAP-COND subtracts the bend loss twice.
            let gm = m_tube[t] / (0.7853981852531433 * geo.d_in * geo.d_in);
            let fb = crate::cond::section::flash(table, o.p_out, o.h_out * table.mm)
                .map_err(|e| format!("PHFLSH(bend): {}", e.0))?;
            let xb = if fb.q.is_finite() { fb.q } else { 1.0 };
            let bend_type = if geo.tube_type == 2 && depth[t] % 2 == 1 { 2 } else { 1 };
            let db = crate::evap::refrig::bend_dp(
                table,
                o.p_out,
                fb.t,
                xb,
                gm,
                geo.d_in,
                geo.pt,
                o.h_out * table.mm,
                bend_type,
            )? * geo.dp_ref_mult;
            let mut p_next = o.p_out - 2.0 * db;
            // Connection to a non-adjacent next tube.
            let nx = net.next[t];
            if nx != 0 && !crate::knob_set!("COND_NO_LINK") {
                let link = geo.link_length(t, nx);
                if link > 0.0 {
                    let dl = if xb < 1.0e-5 {
                        crate::cond::section::liquid_dp(table, p_next, fb.t, gm, geo.d_in, link, geo.tube_type)?
                    } else if xb < 0.9999 {
                        crate::evap::refrig::msh_dp(table, p_next, fb.t, xb, xb, gm, geo.d_in, link, geo.tube_type)?
                    } else {
                        crate::evap::refrig::single_phase_dp_blasius(
                            table,
                            p_next,
                            o.h_out * table.mm,
                            m_tube[t],
                            geo.d_in,
                            link,
                        )?
                    } * geo.dp_ref_mult;
                    if dl >= 1.0e-4 {
                        p_next -= dl;
                    }
                }
            }
            if crate::knob_set!("COND_DP_TRACE") {
                eprintln!(
                    "DP tube {t} next {nx} col {}->{} row {} sec {:.3} bend 2x{:.3} link {:.3}",
                    geo.col_of(t),
                    if nx != 0 { geo.col_of(nx) } else { 0 },
                    depth[t],
                    p0 - o.p_out,
                    db,
                    o.p_out - 2.0 * db - p_next
                );
            }
            let o = crate::cond::section::TubeOut { p_out: p_next, ..o };
            dp_prev[t] = p0 - p_next;
            // Tube temperature drop for the next pass's section estimates,
            // outlet flashed after the bend and the link.
            let f_next = crate::cond::section::flash(table, p_next, o.h_out * table.mm)
                .map_err(|e| format!("PHFLSH(tube out): {}", e.0))?;
            dt_prev[t] = t0 - f_next.t;
            // Quality drop: start of the condensing section outlet quality
            // on the next pass.
            dx_prev[t] = x0 - f_next.q;
            q_tot += o.q;
            st[t] = TubeState {
                p_in: p0,
                h_in: h0,
                t_in: t0,
                x_in: x0,
                p_out: o.p_out,
                h_out: o.h_out,
                t_out: o.t_out,
                x_out: o.x_out,
                q: o.q,
                mdot: m_tube[t],
                t_air_in: t_air,
                t_air_out: t_air_sec + o.q / (air.m * air.cp),
                h_air: air.h,
                m_air: air.m,
            };
        }

        if !rust_conv {
            let m_o: f64 = net.outlets.iter().map(|&t| st[t].mdot).sum();
            let p_mix = net.outlets.iter().map(|&t| st[t].p_out * st[t].mdot).sum::<f64>() / m_o;
            let h_mix = net.outlets.iter().map(|&t| st[t].h_out * st[t].mdot).sum::<f64>() / m_o;
            let spread = net.outlets.iter().map(|&t| (p_mix - st[t].p_out).abs()).fold(0.0, f64::max);
            let k = pass + 1;
            if k == 1 && crate::knob_set!("COND_PASS_TRACE") {
                eprintln!("PASS 1 h_mix={h_mix:.5} spread={spread:.4}");
            }
            if k >= 2 {
                let ratio = ((h_mix_prev - h_mix) / (h_mix - inp.h_in)).abs();
                if crate::knob_set!("COND_PASS_TRACE") {
                    eprintln!("PASS {k} h_mix={h_mix:.5} spread={spread:.4} ratio={ratio:.6} q={q_tot:.6}");
                }
                if !crate::knob_set!("COND_NO_EARLY_EXIT") && k > 12 && spread_prev < 1.0 && spread < 0.5 && ratio < 0.002 && ratio_prev < 0.005 {
                    break;
                }
                ratio_prev = ratio;
            }
            h_mix_prev = h_mix;
            spread_prev = spread;
        }

        // Split the inlet flow so that branches merging at the same tube
        // arrive at the same pressure.
        let mut dm_max = 0.0f64;
        if let Ok(v) = crate::knob_var!("COND_SPLIT") {
            // Debug: imposed inlet flow fractions, in inlet order.
            let f: Vec<f64> = v.split(',').map(|x| x.parse().unwrap()).collect();
            for i in 0..n_in {
                m_in[i] = inp.mdot * f[i];
            }
        } else if n_in > 1 && !rust_conv && crate::knob_set!("COND_SPLIT_UPDATE") {
            // EVAP-COND's split update (`COND_SPLIT_UPDATE=1`,
            // experimental), at the end of pass k. Branch Δp from the coil
            // inlet to the branch end. Diverges on some high-Δp cases
            // (isobutane, Δp 22 % of P), so the split below stays the
            // default.
            let mut p_end = vec![f64::NAN; n_in];
            for &t in &net.order {
                if let Some(b) = net.branch_of[t] {
                    let n = net.next[t];
                    if n == 0 || net.branch_of[n].is_none() {
                        p_end[b] = st[t].p_out;
                    }
                }
            }
            let dp: Vec<f64> = p_end.iter().map(|p| inp.p_in - p).collect();
            let f: Vec<f64> = m_in.iter().map(|m| m / inp.mdot).collect();
            let k = pass + 1;
            if crate::knob_set!("COND_SPLIT_TRACE") {
                eprintln!("SPLIT {k} f={:?} dp={:?}", f.iter().map(|x| (x * 1e4).round() / 1e4).collect::<Vec<_>>(), dp.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>());
            }
            let f_new: Option<Vec<f64>> = if k <= 4 {
                if k == 4 {
                    split_prev = Some((f.clone(), dp.clone()));
                }
                // Flow split: R_i = Δp_i / f_i^1.75, f ∝ R^(−1/1.75).
                let r: Vec<f64> = dp.iter().zip(&f).map(|(d, f)| (d / f.powf(1.75)).powf(1.0 / 1.75)).collect();
                crate::evap::core::flow_split(&r)
            } else {
                // Secant Newton on the fractions: rows i < n−1 balance
                // Δp_i − Δp_{i+1} with the diagonal secant derivatives of
                // the previous call, the last row keeps Σf = 1.
                let (fp, dpp) = split_prev.clone().unwrap();
                let n = n_in;
                let mut a = vec![vec![0.0f64; n]; n];
                let mut b = vec![0.0f64; n];
                for i in 0..n - 1 {
                    a[i][i] = (dp[i] - dpp[i]) / (f[i] - fp[i]);
                    a[i][i + 1] = (dpp[i + 1] - dp[i + 1]) / (f[i + 1] - fp[i + 1]);
                    b[i] = -(dp[i] - dp[i + 1]);
                }
                for v in a[n - 1].iter_mut() {
                    *v = 1.0;
                }
                b[n - 1] = -(f.iter().sum::<f64>() - 1.0);
                split_prev = Some((f.clone(), dp.clone()));
                solve_dense(a, b).map(|mut d| {
                    let rel = d.iter().zip(&f).map(|(d, f)| (d / f).abs()).fold(0.0, f64::max);
                    if rel > 0.03 {
                        let s = f64::from(0.03f32) / rel;
                        d.iter_mut().for_each(|x| *x *= s);
                    }
                    let w = if k > 10 { f64::from(0.9f32) } else { 1.0 };
                    f.iter().zip(&d).map(|(f, d)| f + w * d).collect()
                })
            };
            if let Some(fnew) = f_new.filter(|v| v.iter().all(|x| x.is_finite() && *x > 0.0)) {
                for i in 0..n_in {
                    dm_max = dm_max.max((fnew[i] - f[i]).abs());
                    m_in[i] = inp.mdot * fnew[i];
                }
            }
        } else if n_in > 1 {
            let mut p_end = vec![f64::NAN; n_in];
            for &t in &net.order {
                if let Some(b) = net.branch_of[t] {
                    let n = net.next[t];
                    if n == 0 || net.branch_of[n].is_none() {
                        p_end[b] = st[t].p_out;
                    }
                }
            }
            let dp: Vec<f64> = p_end.iter().map(|p| (inp.p_in - p).max(1e-6)).collect();
            // Δp ∝ m^1.8: flow that gives the mean Δp in each branch.
            let dp_mean: f64 = dp.iter().zip(&m_in).map(|(d, m)| d * m).sum::<f64>() / inp.mdot;
            let mut m_new: Vec<f64> = m_in.iter().zip(&dp).map(|(m, d)| m * (dp_mean / d).powf(1.0 / 1.8)).collect();
            let s: f64 = m_new.iter().sum();
            for m in m_new.iter_mut() {
                *m *= inp.mdot / s;
            }
            for i in 0..n_in {
                let mm = 0.5 * (m_in[i] + m_new[i]);
                dm_max = dm_max.max((mm - m_in[i]).abs() / inp.mdot);
                m_in[i] = mm;
            }
        }
        let conv = (q_tot - q_prev).abs() < 1e-7 * q_tot.abs() && dm_max < 1e-7;
        q_prev = q_tot;
        if rust_conv && conv && pass >= 2 {
            break;
        }
    }

    // Outlet: mix of the outlet tubes.
    let m_out: f64 = net.outlets.iter().map(|&t| st[t].mdot).sum();
    let p_out = net.outlets.iter().map(|&t| st[t].p_out * st[t].mdot).sum::<f64>() / m_out;
    let h_out = net.outlets.iter().map(|&t| st[t].h_out * st[t].mdot).sum::<f64>() / m_out;
    let fo = crate::cond::section::flash(table, p_out, h_out * table.mm)
        .map_err(|e| format!("PHFLSH(outlet): {}", e.0))?;
    let q: f64 = (1..=nt).map(|t| st[t].q).sum();
    // Air outlet temperature per row (mass-weighted).
    let mut t_air_rows = vec![inp.t_air];
    for r in 0..geo.n_rows {
        let tubes: Vec<usize> = (1..=nt).filter(|&t| geo.row_of(t) == r).collect();
        let m: f64 = tubes.iter().map(|&t| m_air_tube[t]).sum();
        if m > 0.0 {
            t_air_rows.push(tubes.iter().map(|&t| st[t].t_air_out * m_air_tube[t]).sum::<f64>() / m);
        }
    }
    let t_air_out = *t_air_rows.last().unwrap();
    Ok(CoilOut {
        q,
        p_out,
        h_out,
        t_out: fo.t,
        x_out: fo.q,
        t_air_out,
        t_air_rows,
        tubes: st,
        m_inlets: m_in,
        passes,
        m_air: m_air_total,
    })
}

/// Dense linear solve by Gaussian elimination with partial pivoting.
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c] == 0.0 || !a[p][c].is_finite() {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..n {
            let m = a[r][c] / a[c][c];
            for k in c..n {
                a[r][k] -= m * a[c][k];
            }
            b[r] -= m * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}
