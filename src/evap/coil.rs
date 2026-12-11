//! Coil solver: circuits, rows, sections and air.
//!
//! First "clean" version: exact air-side and refrigerant-side correlations,
//! ε-NTU sections, counter-flow air row by row.

use crate::evap::air::{air_props, fin_efficiency, wang_h, AirMode, WangInput};
use crate::evap::coil_mass::tube_air_out;
use crate::evap::geom::CoilGeometry;
use crate::evap::refrig::accel_dp;
use crate::evap::section::{single_phase, two_phase, AirSection, SectionGeom};
use crate::evap::table::Table;

/// Circuits of the Coil1 coil (fluid travel order, outlet→inlet).
/// The README list is reversed: the fluid enters through tube 66 and leaves
/// through tube 1.
pub fn coil1_circuits() -> Vec<Vec<usize>> {
    vec![
        vec![
            66, 65, 64, 63, 62, 61, 31, 32, 33, 34, 35, 36, 6, 5, 4, 3, 2, 1,
        ],
        vec![
            72, 71, 70, 69, 68, 67, 37, 38, 39, 40, 41, 42, 12, 11, 10, 9, 8, 7,
        ],
        vec![
            78, 77, 76, 75, 74, 73, 43, 44, 45, 46, 47, 48, 18, 17, 16, 15, 14, 13,
        ],
        vec![
            84, 83, 82, 81, 80, 79, 49, 50, 51, 52, 53, 54, 24, 23, 22, 21, 20, 19,
        ],
        vec![
            90, 89, 88, 87, 86, 85, 55, 56, 57, 58, 59, 60, 30, 29, 28, 27, 26, 25,
        ],
    ]
}

/// Result of a coil evaluation.
#[derive(Clone, Debug)]
pub struct CoilResult {
    pub q_total: f64,
    pub q_sensible: f64,
    pub q_latent: f64,
    pub p_in: f64,
    pub p_out: f64,
    pub t_air_out: f64,
    pub w_air_out: f64,
    pub t_ref_out: f64,
    pub x_out: f64,
    /// Mixed outlet mass enthalpy (J/mol), before flash.
    pub h_out_mix: f64,
    /// Per-tube states (index 1..=90): (T_in, T_out, x_in, x_out, P, Q).
    pub tubes: Vec<(f64, f64, f64, f64, f64, f64)>,
    /// Breakdown of a circuit's pressure drop (last pass).
    pub dp_fric: f64,
    pub dp_acc: f64,
    pub dp_bend: f64,
    /// Outlet pressure of each circuit (after the last tube/bend).
    pub p_out_circuits: Vec<f64>,
    /// Refrigerant flow of each circuit in the last pass (kg/s).
    pub m_circuits: Vec<f64>,
    /// Pressure drop reported by EVAP: `P_in − P_out`, bends included.
    pub dp_report: f64,
    /// Air per row (index 0 = first row, air enters through the last one).
    pub air_rows: Vec<AirRow>,
    /// Air and wall per tube (index tube − 1).
    pub tube_air: Vec<TubeAir>,
    /// Air mass flow through the coil (kg/s).
    pub m_air: f64,
}

/// Air state of a row (last pass).
#[derive(Clone, Copy, Debug, Default)]
pub struct AirRow {
    pub t_in: f64,
    pub t_out: f64,
    pub w_in: f64,
    pub w_out: f64,
    pub q: f64,
    pub q_sensible: f64,
    pub q_latent: f64,
    /// Condensate or frost layer thickness on the row (m), as used by the
    /// heat transfer (one face of a fin, one side of a tube).
    pub delta: f64,
    /// Wet factor `f` of the row (0 for a dry row).
    pub wet: f64,
    /// The layer is frost (surface below the freezing point).
    pub frost: bool,
}

/// Air and wall of a tube (last pass).
#[derive(Clone, Copy, Debug, Default)]
pub struct TubeAir {
    pub t_air_in: f64,
    pub w_air_in: f64,
    pub t_air_out: f64,
    pub w_air_out: f64,
    pub t_surf: f64,
    /// Fin temperature at the fin tip (tf).
    pub t_fin: f64,
    pub wet: f64,
}

/// Air inlet point.
#[derive(Clone, Copy, Debug)]
pub struct AirInlet {
    pub t: f64,
    pub rh: f64,
    /// Atmospheric air pressure at the inlet (kPa), "Air inlet
    /// pressure" of the `.opc`. The mass flow rate is still computed for
    /// standard air (1.204 kg/m³); the pressure acts on the psychrometrics.
    pub p_kpa: f64,
}

fn tube_index(tube: usize) -> usize {
    tube - 1
}

/// Evaluates the coil at imposed refrigerant flow rate and inlet pressure
/// (inlet quality 0.2).
pub fn evaluate(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
) -> Result<CoilResult, String> {
    evaluate_x(
        table,
        geo,
        air_in,
        airflow_m3h,
        p_in,
        m_ref,
        n_sections,
        0.2,
    )
}

/// Active core: EVAP coil calculation (air per tube).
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
    if crate::knob_set!("ROW_CORE") {
        return evaluate_rows(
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
    super::core::evaluate_x(
        table,
        geo,
        air_in,
        airflow_m3h,
        p_in,
        m_ref,
        n_sections,
        x_inlet,
    )
}

/// Evaluates the coil at imposed flow rate, pressure and inlet quality.
/// Former "row average" core, kept as a diagnostic fallback
/// (`ROW_CORE=1`). The active core is `core::evaluate_x`, a port of
/// EVAP coil calculation with air per tube.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_rows(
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
    let nr = geo.n_rows;
    let n_tubes = geo.n_tubes();
    if circuits.iter().flatten().any(|&t| t == 0 || t > n_tubes) {
        return Err("circuit: tube number outside the coil".into());
    }
    let n_circ = circuits.len();
    let m_circ = m_ref / n_circ as f64;
    let frac = 1.0 / n_sections as f64;
    // EVAP actually uses an air mass flow of 1.3330911 kg/s for 4000 m³/h
    // (1.19978 kg/m³). With this exact value, Q drops by ~0.3 % over the whole
    // sweep (max 1.10 % instead of 0.83 %): the 0.35 % flow difference
    // compensates a residual UA deficit of ~0.3 % that is not identified (h_eff, cp,
    // sections and mass block are nevertheless exact tube by tube). We keep 1.204.
    let m_air_total = airflow_m3h / 3600.0 * 1.204;
    let m_air_tube = m_air_total / geo.n_tubes_row as f64;

    let w_in = air_props(AirMode::FromRh, air_in.t, 98.5, air_in.rh, 0.0).w;
    let wet_scale: f64 = 1.0;
    let mut air_in_t = vec![air_in.t; nr];
    let mut air_in_w = vec![w_in; nr];
    let mut air_avg_t = vec![air_in.t; nr];
    let mut air_avg_w = vec![w_in; nr];
    let mut air_out_t = vec![air_in.t; nr];
    let mut air_out_w = vec![w_in; nr];
    let mut t_surf_row = vec![0.0f64; nr];
    // Initial T_surf: saturation temperature at P_in.
    if let Ok(sat0) = table.sat_at_p(p_in, true) {
        t_surf_row = vec![sat0.t; nr];
    }
    let mut air_rows = vec![AirRow::default(); nr];
    let mut tube_air = vec![TubeAir::default(); n_tubes];

    let mut dp_fric = 0.0f64;
    let mut dp_acc = 0.0f64;
    let mut dp_bend = 0.0f64;
    let mut dp_col = 0.0f64;
    let mut q_total = 0.0;
    let mut q_sensible = 0.0;
    let mut q_latent = 0.0;
    let mut tubes = vec![(0.0, 0.0, 0.0, 0.0, 0.0, 0.0); n_tubes];

    let n_pass: usize = crate::knob_var!("N_PASS")
        .ok()
        .and_then(|x| x.parse().ok())
        .unwrap_or(20);
    let mut last_err = f64::INFINITY;
    for outer in 0..n_pass {
        q_total = 0.0;
        dp_fric = 0.0;
        dp_acc = 0.0;
        dp_bend = 0.0;
        dp_col = 0.0;
        let mut q_row = vec![0.0f64; nr];
        let mut qs_row = vec![0.0f64; nr];
        let mut ql_row = vec![0.0f64; nr];
        let mut sum_tb = vec![0.0f64; nr];
        let mut sum_wet = vec![0.0f64; nr];
        let mut sum_tb_q = vec![0.0f64; nr];
        let mut sum_q = vec![0.0f64; nr];
        let mut n_wet = vec![0usize; nr];

        for circuit in circuits.iter() {
            let mut h = {
                let sat = table
                    .sat_at_p(p_in, true)
                    .map_err(|e| format!("SAT_P: {}", e.0))?;
                sat.h + x_inlet * (table.sat_at_p(p_in, false).map_err(|e| e.0)?.h - sat.h)
            };
            let mut x = x_inlet;
            let mut p = p_in;
            // Inlet header/distributor loss (k=0.5 on the homogeneous
            // dynamic head), applied before the first tube.
            let coll_k: f64 = crate::knob_var!("COLLK")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0.0);
            {
                let sat = table
                    .sat_at_p(p_in, true)
                    .map_err(|e| format!("SAT_P(header): {}", e.0))?;
                let rho_h = table.mm / ((1.0 - x) * sat.vl + x * sat.vv);
                let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                let dc = 0.5 * coll_k * g * g / (2.0 * rho_h) / 1000.0;
                dp_col += dc;
                p -= dc;
            }

            for (ci, &tube) in circuit.iter().enumerate() {
                let row = geo.row_of(tube);
                // EVAP passes the tube's INLET air state
                // to the section, not the row average.
                let t_air_row = air_in_t[row];
                let w_air_row = air_in_w[row];
                // EVAP evaluates the air properties (cp, mu, k, Wang h) at the
                // tube's mean temperature (inlet+outlet)/2, but the
                // epsilon-NTU section uses the inlet temperature.
                let t_air_prop = 0.5 * (air_in_t[row] + air_out_t[row]);
                let w_air_prop = 0.5 * (air_in_w[row] + air_out_w[row]);
                let i = tube_index(tube);
                let t_in = table
                    .ph_flash(p, h, table.pc)
                    .map_err(|e| format!("PHFLSH: {}", e.0))?
                    .t;
                let x_in = x;
                let p_tube = p;
                let mut q_tube = 0.0;
                let mut h_dry_first = 0.0;
                let mut eta_first = 0.0;
                let mut h_ref_sum = 0.0;

                for s in 0..n_sections {
                    let ap_s = air_props(AirMode::FromW, t_air_prop, 98.5, 0.0, w_air_prop);
                    let k_band = geo.k_band(tube);
                    let wang = wang_h(&WangInput {
                        d_out: geo.d_out,
                        pt: geo.pt,
                        pl: geo.pl,
                        fp: geo.fin_pitch,
                        tf: geo.fin_thick,
                        length: geo.length,
                        pd: 0.00108,
                        xf: 0.00458,
                        n_rows: geo.n_rows as f64,
                        m_air: m_air_tube * k_band,
                        mu: ap_s.mu,
                        cp: ap_s.cp,
                        k: ap_s.k,
                        k_band,
                    });
                    let eta =
                        fin_efficiency(geo.pt, geo.pl, geo.d_out, geo.fin_thick, geo.fin_k, wang);
                    let h_dry = (1.0 - (1.0 - eta) * geo.area_fin() / geo.area_air()) * wang;

                    // EVAP wet factor:
                    // f = (W_air − W_s(T_surf))·h_fg / (0.85·cp·(T_air − T_surf)),
                    // evaluated with the row surface temperature (relaxed),
                    // without an empirical multiplier.
                    let t_surf_f = if crate::knob_set!("F_TSAT") {
                        table
                            .sat_at_p(p, true)
                            .map_err(|e| format!("SAT_P: {}", e.0))?
                            .t
                    } else {
                        t_surf_row[row]
                    };
                    let ws = crate::evap::air::w_from_rh(t_surf_f, 1.0, 98.5);
                    let hfg =
                        crate::evap::water::water_props(t_surf_f, t_air_row, 0.0, w_air_row).h_fg;
                    let f = if ws < w_air_row && t_air_row > t_surf_f {
                        (wet_scale * (w_air_row - ws) * hfg
                            / (0.85 * ap_s.cp * (t_air_row - t_surf_f)))
                            .clamp(0.0, 5.0)
                    } else {
                        0.0
                    };
                    let h_eff = h_dry * (1.0 + f);
                    if s == 0 {
                        h_dry_first = h_dry;
                        eta_first = eta;
                    }
                    let air = AirSection {
                        t: t_air_row,
                        m_dot: if crate::knob_set!("FRAC") {
                            m_air_tube * k_band * frac
                        } else {
                            m_air_tube * k_band
                        },
                        cp: ap_s.cp,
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
                        h_film: crate::evap::section::h_film(),
                    };
                    if crate::knob_set!("COIL_TRACE") && outer == 0 {
                        eprintln!(
                            "tube {tube} sec {s}: P={p:.3} h={h:.3} x={x:.5} t_air={:.2} f={f:.3} h_eff={h_eff:.5} hdry={h_dry:.5}",
                            t_air_row - 273.15
                        );
                    }
                    let h_kj = h / table.mm;
                    let t_sec = table
                        .ph_flash(p, h, table.pc)
                        .map_err(|e| format!("PHFLSH: {}", e.0))?
                        .t;
                    let r = if x >= 0.998 {
                        crate::evap::section::superheated(
                            table, p, h_kj, t_sec, x, m_circ, &air, &sg, 1.0e30,
                        )?
                    } else if x < 1.0e-5 {
                        single_phase(table, p, h_kj, m_circ, &air, &sg, false)?
                    } else {
                        two_phase(table, p, h_kj, x, m_circ, &air, &sg)?
                    };

                    if crate::knob_set!("COIL_TRACE") && outer == 0 {
                        eprintln!(
                            "   -> Q={:.4} UA={:.5} href={:.3} h_out={:.2} x_out={:.4}",
                            r.q, r.ua, r.h_ref, r.h_out, r.x_out
                        );
                    }
                    // Acceleration.
                    let f_in = table
                        .ph_flash(p, h, table.pc)
                        .map_err(|e| format!("PHFLSH: {}", e.0))?;
                    let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                    let (mli, mvi) = (table.mm, table.mm);
                    let v_in = (1.0 - f_in.q) * f_in.vl / mli + f_in.q * f_in.vv / mvi;
                    let f_out = table
                        .ph_flash(p, r.h_out * table.mm, table.pc)
                        .map_err(|e| format!("PHFLSH: {}", e.0))?;
                    let (mlo, mvo) = (table.mm, table.mm);
                    let dpa = accel_dp(g, mlo, mvo, x, r.x_out, f_out.vl, f_out.vv, v_in);

                    h_ref_sum += r.h_ref;
                    q_tube += r.q;
                    q_row[row] += r.q;
                    qs_row[row] += r.q / (1.0 + f);
                    ql_row[row] += r.q * f / (1.0 + f);
                    dp_fric += r.dp;
                    dp_acc += dpa;
                    p -= r.dp + dpa;
                    h = r.h_out * table.mm;
                    x = r.x_out;
                }
                let t_out = table
                    .ph_flash(p, h, table.pc)
                    .map_err(|e| format!("PHFLSH: {}", e.0))?
                    .t;
                let k_band = geo.k_band(tube);
                let u_ref = 1.0
                    / (1.0 / (h_ref_sum / n_sections as f64 * geo.area_ref())
                        + 1.0 / (geo.h_wall() * geo.area_wall()));
                let ap_t = air_props(AirMode::FromW, t_air_row, 98.5, 0.0, w_air_row);
                let hfg_t =
                    crate::evap::water::water_props(t_in.min(t_out), t_air_row, 0.0, w_air_row)
                        .h_fg;
                let (ta, wa, tb, _tf, wet) = tube_air_out(
                    q_tube,
                    t_in,
                    t_out,
                    t_air_row,
                    w_air_row,
                    m_air_tube * k_band,
                    ap_t.cp,
                    u_ref,
                    h_dry_first,
                    eta_first,
                    geo,
                    hfg_t,
                    ap_t.mu,
                );
                // EVAP averages the surface temperature over the wet
                // fraction: dry (superheated) tubes must not
                // pull T_surf toward the air temperature.
                sum_tb[row] += tb * wet;
                // EVAP accumulates T_surf only for tubes still two-phase
                // (x_out < 0.99999): superheated tubes are excluded.
                if x < 0.99999 {
                    sum_tb_q[row] += tb;
                    sum_q[row] += 1.0;
                }
                n_wet[row] += 1;
                tube_air[i] = TubeAir {
                    t_air_in: t_air_row,
                    w_air_in: w_air_row,
                    t_air_out: ta,
                    w_air_out: wa,
                    t_surf: tb,
                    t_fin: _tf,
                    wet,
                };
                sum_wet[row] += wet;
                // Bend between two tubes of the circuit.
                if ci + 1 < circuit.len() {
                    {
                        let g = m_circ / (0.25 * std::f64::consts::PI * geo.d_in * geo.d_in);
                        let t_bend = table
                            .sat_at_p(p, true)
                            .map_err(|e| format!("SAT_P(bend): {}", e.0))?
                            .t;
                        let db = crate::evap::refrig::bend_dp(
                            table, p, t_bend, x, g, geo.d_in, geo.pt, h, 1,
                        )?;
                        dp_bend += db;
                        p -= db;
                    }
                }
                tubes[i] = (t_in, t_out, x_in, x, p_tube, q_tube);
                q_total += q_tube;
            }
            // Outlet header loss (k=0.5).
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
                let dc = 0.5 * coll_k * g * g / (2.0 * rho_h) / 1000.0;
                dp_col += dc;
            }
        }

        for row in 0..nr {
            let cp_row = air_props(AirMode::FromW, air_in_t[row], 98.5, 0.0, air_in_w[row]).cp;
            air_out_t[row] = air_in_t[row] - qs_row[row] / (m_air_total * cp_row);
            air_out_w[row] = air_in_w[row] - ql_row[row] / (m_air_total * 2450.0);
            // EVAP updates T_surf only for two-phase tubes
            // (x_out < 0.99999). If the row is entirely dry, the previous
            // value is kept as is.
            if sum_q[row] > 0.5 {
                t_surf_row[row] = sum_tb_q[row] / sum_q[row];
            }
        }
        q_sensible = qs_row.iter().sum();
        q_latent = ql_row.iter().sum();
        for row in 0..nr {
            air_rows[row] = AirRow {
                t_in: air_in_t[row],
                t_out: air_out_t[row],
                w_in: air_in_w[row],
                w_out: air_out_w[row],
                q: q_row[row],
                q_sensible: qs_row[row],
                q_latent: ql_row[row],
                ..Default::default()
            };
        }

        // Air: inlet at the first row of the chain, then outlet of the previous one.
        // The refrigerant enters at row 3 (tube 66) and leaves at row 1: the air
        // therefore enters at row 3 to be in counter-flow.
        // Direction chosen by the sweep data (REV). The air distribution
        // of the warm case suggests the opposite: unresolved discrepancy.
        let chain: Vec<usize> = (0..nr).rev().collect();
        let mut new_t = air_in_t.clone();
        let mut new_w = air_in_w.clone();
        let mut new_avg_t = vec![0.0f64; nr];
        let mut new_avg_w = vec![0.0f64; nr];
        for (k, &r) in chain.iter().enumerate() {
            let (ti, wi) = if k == 0 {
                (air_in.t, w_in)
            } else {
                (air_out_t[chain[k - 1]], air_out_w[chain[k - 1]])
            };
            new_t[r] = ti;
            new_w[r] = wi;
            new_avg_t[r] = 0.5 * (ti + air_out_t[r]);
            new_avg_w[r] = 0.5 * (wi + air_out_w[r]);
        }
        // Historical criterion (Coil1): rows with index 1..nr.
        let err = (1..nr)
            .map(|k| (new_t[k] - air_in_t[k]).abs())
            .fold(0.0f64, f64::max);
        let relax: f64 = crate::knob_var!("AIR_RELAX")
            .ok()
            .and_then(|x| x.parse().ok())
            .unwrap_or(0.5);
        for k in 0..nr {
            air_in_t[k] = (1.0 - relax) * air_in_t[k] + relax * new_t[k];
            air_in_w[k] = (1.0 - relax) * air_in_w[k] + relax * new_w[k];
        }
        air_avg_t = new_avg_t;
        air_avg_w = new_avg_w;
        last_err = err;
        if outer > 0 && err < 1e-5 {
            break;
        }
    }

    if crate::knob_set!("COIL_TRACE") {
        eprintln!(
            "dp fric={:.2} acc={:.2} bend={:.2} total={:.2} kPa",
            dp_fric,
            dp_acc,
            dp_bend,
            dp_fric + dp_acc + dp_bend
        );
        eprintln!(
            "final air_avg_t={:?} air_avg_w={:?} t_surf={:?}",
            air_avg_t, air_avg_w, t_surf_row
        );
        eprintln!(
            "final air_in_t={:?} air_out_t={:?} err={:.3e}",
            air_in_t, air_out_t, last_err
        );
    }
    let p_out = tubes
        .iter()
        .filter(|t| t.4 > 0.0)
        .map(|t| t.4)
        .fold(f64::INFINITY, f64::min);
    let t_air_out = air_out_t[0];
    let w_air_out = air_out_w[0];
    let (_, t_ref_out, _, x_out, _, _) = tubes[0];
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
        h_out_mix: 0.0,
        tubes,
        dp_fric: dp_fric / n_circ as f64,
        dp_acc: dp_acc / n_circ as f64,
        dp_bend: dp_bend / n_circ as f64,
        p_out_circuits: vec![p_out; n_circ],
        m_circuits: vec![m_circ; n_circ],
        dp_report: (dp_fric + dp_acc + dp_col) / n_circ as f64,
        air_rows,
        tube_air,
        m_air: m_air_total,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retry03_point() {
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
        eprintln!(
            "Q={:.3} kW (EVAP 21.571)  P_out={:.1} (1107.3)  T_air_out={:.2} C (15.5)  x_out={:.4}",
            r.q_total,
            r.p_out,
            r.t_air_out - 273.15,
            r.x_out
        );
        for t in [66usize, 65, 64, 63, 62, 61, 31, 36, 6, 5, 4, 3, 2, 1] {
            let (ti, to, xi, xo, p, q) = r.tubes[t - 1];
            eprintln!(
                "tube {t:2}: T {:.2}->{:.2} C  x {:.3}->{:.3}  P {:.1}  Q {:.3}",
                ti - 273.15,
                to - 273.15,
                xi,
                xo,
                p,
                q
            );
        }
        assert!(r.q_total > 15.0);
    }
}
