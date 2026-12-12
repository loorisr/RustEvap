//! Mass transfer and air state functions of the EVAP core.
//!
//! This module provides `tube_air_out` (used by `coil.rs` and `core.rs`),
//! the experimental variant `air_block_literal`, and an adapter
//! `evaluate` for the `MASS=1` diagnostic mode.

use crate::evap::air::w_from_rh;
use crate::evap::geom::CoilGeometry;
use crate::evap::table::Table;

/// Air inlet point for the `evaluate` adapter.
#[derive(Clone, Copy, Debug)]
pub struct AirInlet {
    pub t: f64,
    pub rh: f64,
}

/// Air state at the outlet of a tube.
#[allow(clippy::too_many_arguments)]
pub fn tube_air_out(
    q: f64,
    t_ref_in: f64,
    t_ref_out: f64,
    t_air_in: f64,
    w_air_in: f64,
    m_air: f64,
    cp: f64,
    u_ref: f64,
    h_air_dry: f64,
    eta: f64,
    geo: &CoilGeometry,
    hfg: f64,
    _mu_air: f64,
) -> (f64, f64, f64, f64, f64) {
    // Fin tip radius: `2·sqrt(Pt·Pl/π)`
    // The value 0.02667371 used previously was that of
    // Coil1; it is only valid for Pt = 25.4 mm and Pl = 22 mm.
    let h_tip: f64 = 2.0 * (geo.pt * geo.pl / std::f64::consts::PI).sqrt();
    let d = geo.d_out;
    let g3d = (h_tip.powi(3) - d.powi(3)) / (1.5 * (h_tip - d) * (h_tip * h_tip - d * d))
        - d / (h_tip - d);
    let denom = eta * m_air * cp * cp;
    let e_bare = h_air_dry * geo.area_bare() / denom;
    let e_fin = h_air_dry * geo.area_fin() / denom;

    let mut q_lat = 0.0f64;
    let mut w_out = w_air_in;
    let mut tb = t_air_in;
    let mut tf = t_air_in;
    let mut wet = 0.0;
    let mut ws = 0.0;

    for _ in 0..6 {
        let t_out0 = t_air_in - (q - q_lat) / (m_air * cp);
        let t1 = (t_ref_in + q / u_ref).clamp(t_ref_in.min(t_air_in), t_ref_in.max(t_air_in));
        let t2 = (t_ref_out + q / u_ref).clamp(t_ref_out.min(t_out0), t_ref_out.max(t_out0));
        let t3 = t_ref_in + q / u_ref;
        let t4 = t_ref_out + q / u_ref;

        let ws1 = w_from_rh(t1, 1.0, 98.5);
        let ws2 = w_from_rh(t2, 1.0, 98.5);
        let ws_lo = ws1.min(ws2);
        let ws_hi = ws1.max(ws2);
        wet = if w_air_in >= ws_hi {
            1.0
        } else if w_air_in <= ws_lo {
            0.0
        } else {
            (w_air_in - ws_lo) / (ws_hi - ws_lo)
        };

        tb = t1 + 0.5 * wet * (t2 - t1);
        tf = t3 + 0.5 * wet * (t4 - t3);
        ws = w_from_rh(tb, 1.0, 98.5);

        w_out = w_air_in;
        if wet > 0.0 {
            let dw_bare = if ws <= w_air_in {
                (w_air_in - ws) * (1.0 - (-e_bare).exp())
            } else {
                0.0
            };

            let t_mean = 0.5 * (t_air_in + t_out0);
            let mut t_fin = tb + (t_mean - tb) * (1.0 - eta) / g3d;
            if t_fin > t_out0 {
                t_fin = t_out0;
            }
            if t_fin < tb {
                t_fin = 0.5 * (tb + t_out0);
            }
            let ws_fin = w_from_rh(t_fin, 1.0, 98.5);

            let dw_fin = if ws_fin <= ws {
                0.0
            } else {
                let mut r = d + (h_tip - d) * (w_air_in - ws) / (ws_fin - ws);
                if r > h_tip {
                    r = h_tip;
                }
                if r - d < 1.0e-4 {
                    0.0
                } else {
                    let ws_fin_eff = if w_air_in <= ws_fin { w_air_in } else { ws_fin };
                    let g3r = ((r.powi(3) - d.powi(3)) / (1.5 * (r - d) * (r * r - d * d))
                        - d / (r - d))
                        .clamp(0.0, 1.0);
                    let ws_mean = (ws + g3r * (ws_fin_eff - ws))
                        .clamp(ws.min(ws_fin_eff), ws.max(ws_fin_eff));
                    (w_air_in - ws_mean) * (1.0 - (-e_fin).exp())
                }
            };

            w_out = w_air_in - wet * (dw_bare + dw_fin);
        }

        if !w_out.is_finite() || w_out < 0.0 || w_out > w_air_in {
            w_out = w_air_in;
        }
        let ql_new = ((w_air_in - w_out) * m_air * hfg).max(0.0);
        if (ql_new - q_lat).abs() < 1.0e-7 {
            q_lat = ql_new;
            break;
        }
        q_lat = ql_new;
    }
    if crate::knob_set!("MASS_TRACE") {
        eprintln!(
            "defblk q={q:.4} ta={ta:.2} wa={wa:.5} ts={ts:.2} tf={tf:.2} ws={ws:.5} wet={wet:.3} wout={wo:.5} ql={ql:.4}",
            ta = t_air_in - 273.15,
            wa = w_air_in,
            ts = tb - 273.15,
            tf = tf - 273.15,
            wo = w_out,
            ql = q_lat,
        );
    }

    let q_sens = q - q_lat;
    let mut t_out = t_air_in - q_sens / (m_air * cp);
    if !t_out.is_finite() {
        t_out = t_air_in;
    }
    if !(200.0..=350.0).contains(&t_out) {
        t_out = t_out.clamp(200.0, 350.0);
    }
    (t_out, w_out, tb, tf, wet)
}

/// Literal air block of the EVAP coil calculation.
///
/// Literal port of the mass block:
/// - `T_surf = T_ref + q/ΣUA4` (inlet/outlet bounds);
/// - `wet` = fraction of the `w_s(T_surf,in/out)` range covered by the air;
/// - mass exponents with raw `h_air` and Colburn factor `j`;
/// - frost radius `r` and effective fin area;
/// - iteration on `q_lat` for `T_air,out` and `T_fin`.
#[allow(clippy::too_many_arguments)]
pub fn air_block_literal(
    geo: &CoilGeometry,
    q: f64,
    t_ref_in: f64,
    t_ref_out: f64,
    t_air_in: f64,
    w_air_in: f64,
    m_air: f64,
    cp: f64,
    h_air: f64,
    j: f64,
    eta: f64,
    ua4_sum: f64,
    ua2_sum: f64,
    p_air: f64,
    lat_guess: Option<f64>,
) -> (f64, f64, f64, f64, f64, f64, f64, f64) {
    let d = geo.d_out;
    // Fin tip radius: `2·sqrt(Pt·Pl/π)`
    // The value 0.02667371 used previously was that of
    // Coil1; it is only valid for Pt = 25.4 mm and Pl = 22 mm.
    let h_tip: f64 = 2.0 * (geo.pt * geo.pl / std::f64::consts::PI).sqrt();
    let g3d = (h_tip.powi(3) - d.powi(3)) / (1.5 * (h_tip - d) * (h_tip * h_tip - d * d))
        - d / (h_tip - d);
    let denom = j * m_air * cp * cp;
    let e_bare = h_air * geo.area_bare() / denom;

    let q_ua = q / ua4_sum.max(1.0e-12);
    let t_out_dry = t_air_in - q / (m_air * cp);
    let t_s_in = (t_ref_in + q_ua).clamp(t_ref_in.min(t_air_in), t_ref_in.max(t_air_in));
    let t_s_out = (t_ref_out + q_ua).clamp(t_ref_out.min(t_out_dry), t_ref_out.max(t_out_dry));

    let ws1 = w_from_rh(t_s_in, 1.0, p_air);
    let ws2 = w_from_rh(t_s_out, 1.0, p_air);
    let lo = ws1.min(ws2);
    let hi = ws1.max(ws2);
    let wet = if w_air_in >= hi {
        1.0
    } else if w_air_in <= lo {
        0.0
    } else {
        (w_air_in - lo) / (hi - lo)
    };
    // Wall-side temperature: same construction with UA2
    // (refrigerant + wall), without clamping.
    let q_ua2 = q / ua2_sum.max(1.0e-12);
    let t_w_in = t_ref_in + q_ua2;
    let t_w_out = t_ref_out + q_ua2;
    // If W_air < min(W_s), dry surface → inlet/outlet
    // averages; otherwise weighting by the wet fraction.
    let dry = w_air_in < lo && !crate::knob_set!("OLD_TSURF");
    let (t_surf, t_wall) = if dry {
        (0.5 * (t_s_in + t_s_out), 0.5 * (t_w_in + t_w_out))
    } else {
        (
            t_s_in + 0.5 * wet * (t_s_out - t_s_in),
            t_w_in + (t_w_out - t_w_in) * 0.5 * wet,
        )
    };

    let t_surf = match crate::knob_var!("MASS_FORCE_TS").ok().and_then(|v| v.parse::<f64>().ok()) {
        Some(v) if (q - 0.2994).abs() < 0.002 && (m_air - 0.0562).abs() < 1e-3 => v,
        _ => t_surf,
    };
    let mut q_lat = 0.0f64;

    // One evaluation of the block at a given q_lat (same order as EVAP:
    // T_out, T_fin, condensation, then new latent power).
    let eval = |q_lat: f64| -> (f64, f64, f64, f64, f64) {
        let t_out = t_air_in - (q - q_lat) / (m_air * cp);
        let t_mean = 0.5 * (t_air_in + t_out);
        let t_fin = (t_surf + (t_mean - t_surf) * (1.0 - eta) / g3d)
            .clamp(t_surf.min(t_out), t_surf.max(t_out));

        let w_surf = w_from_rh(t_surf, 1.0, p_air);
        let dw_bare = if w_surf < w_air_in {
            (w_air_in - w_surf) * (1.0 - (-e_bare).exp())
        } else {
            0.0
        };

        let ws_fin = w_from_rh(t_fin, 1.0, p_air);
        let (a_fin_eff, ws_mean) = if ws_fin <= w_surf {
            (geo.area_fin(), w_surf)
        } else {
            let mut r = d + (h_tip - d) * (w_air_in - w_surf) / (ws_fin - w_surf);
            if r > h_tip {
                r = h_tip;
            }
            let dr = r - d;
            if dr < 1.0e-8 {
                (0.0, w_surf)
            } else {
                // 0.785398: truncated π/4 kept as written in EVAP.
                #[allow(clippy::approx_constant)]
                let a = 2.0 * 0.785398 * dr * (r + d) * geo.length / geo.fin_pitch;
                let g3r = ((r.powi(3) - d.powi(3)) / (1.5 * dr * (r * r - d * d)) - d / dr)
                    .clamp(0.0, 1.0);
                // `if (W_in <= ws_fin) ws_fin = W_in` before
                // forming the average (the radius itself uses the unclamped ws_fin).
                let ws_fin_c = ws_fin.min(w_air_in);
                (a, w_surf + g3r * (ws_fin_c - w_surf))
            }
        };
        let e_fin = h_air * a_fin_eff / denom;
        let dw_fin = if ws_mean < w_air_in {
            (w_air_in - ws_mean) * (1.0 - (-e_fin).exp())
        } else {
            0.0
        };

        let w_new = (w_air_in - wet * (dw_bare + dw_fin)).min(w_air_in).max(0.0);
        let hfg = crate::evap::water::water_props(t_surf, t_fin, 0.0, w_air_in).h_fg;
        let ql_new = ((w_air_in - w_new) * m_air * hfg).max(0.0);
        (t_out, t_fin, w_new, ql_new, hfg)
    };

    if crate::knob_var!("MASS_SCAN").ok().and_then(|v| v.parse::<f64>().ok()).is_some_and(|v| (q - v).abs() < 0.0006) {
        for k in 0..16 {
            let ql = 0.02 * k as f64;
            let (to, tf, wo, qn, _) = eval(ql);
            eprintln!("scan ql={ql:.3} -> t_out={:.2} t_fin={:.2} w_out={wo:.5} ql_new={qn:.4}", to - 273.15, tf - 273.15);
        }
    }
    // EVAP does not solve q_lat within the pass: T_out is estimated with
    // the latent temperature rise of the PREVIOUS pass, then q_lat' is
    // recomputed once. This Jacobi iteration from one pass to the next
    // stays on a 2-cycle when the slope of the map exceeds 1 (tube 1
    // of Coil1: 0.184 kW in EVAP, unstable root 0.196 kW).
    let jacobi = lat_guess.is_some() && !crate::knob_set!("LAT_ITER");
    if jacobi {
        q_lat = lat_guess.unwrap().max(0.0) * m_air * cp;
    }
    for _ in 0..(if jacobi { 0 } else { 10 }) {
        let (_, _, _, ql_new, _) = eval(q_lat);
        if (ql_new - q_lat).abs() < 1.0e-8 {
            q_lat = ql_new;
            break;
        }
        q_lat = ql_new;
    }
    // The map q_lat → q_lat' is decreasing: its slope can exceed
    // 1 in absolute value (edge tube at K > 1, nearly dry fin), and
    // the simple iteration then oscillates on a 2-cycle (tube 1 of Coil1 at RH
    // 0.9: 0.243 kW instead of 0.184 kW in EVAP, whose relaxation from one
    // pass to the next converges to the fixed point). We therefore look for the root
    // of q_lat' − q_lat by false position (Illinois) on [0, q].
    if !jacobi && !crate::knob_set!("MASS_NO_ROOT") {
        let g = |ql: f64| eval(ql).3 - ql;
        let converged = {
            let (_, _, _, qn, _) = eval(q_lat);
            (qn - q_lat).abs() < 1.0e-7
        };
        if !converged {
            let (mut a, mut b) = (0.0f64, q.max(1.0e-9));
            let (mut ga, mut gb) = (g(a), g(b));
            if ga > 0.0 && gb < 0.0 {
                let mut side = 0;
                for _ in 0..60 {
                    let c = (a * gb - b * ga) / (gb - ga);
                    let gc = g(c);
                    if gc.abs() < 1.0e-9 {
                        a = c;
                        b = c;
                        break;
                    }
                    if gc > 0.0 {
                        a = c;
                        ga = gc;
                        if side == 1 {
                            gb *= 0.5;
                        }
                        side = 1;
                    } else {
                        b = c;
                        gb = gc;
                        if side == -1 {
                            ga *= 0.5;
                        }
                        side = -1;
                    }
                    if (b - a).abs() < 1.0e-10 {
                        break;
                    }
                }
                q_lat = 0.5 * (a + b);
            }
        }
    }
    // The last evaluation returns T_fin consistent with the T_out and
    // q_lat actually returned.
    let (_, t_fin, mut w_out, ql_new, hfg_last) = eval(q_lat);
    q_lat = ql_new;
    // If T_air,out > T_air,in, all the
    // power is latent: q_lat = q, W_out = W_in − q/(ṁ·h_fg),
    // T_air,out = T_air,in. NO_LAT_CAP=1 disables this cap.
    let lat_raw = q_lat;
    let mut t_out = t_air_in - (q - q_lat) / (m_air * cp);
    if t_out > t_air_in && hfg_last > 0.0 && !crate::knob_set!("NO_LAT_CAP") {
        q_lat = q;
        w_out = w_air_in - q / (m_air * hfg_last);
        t_out = t_air_in;
    }
    if crate::knob_set!("MASS_TRACE") {
        eprintln!(
            "airblk q={q:.4} ta={ta:.2} wa={wa:.5} ts={ts:.2} tf={tf:.2} ws={ws:.5} wet={wet:.3} wout={wo:.5} ql={ql:.4} h={h_air:.6} j={j:.6} eta={eta:.6}",
            ta = t_air_in - 273.15,
            wa = w_air_in,
            ts = t_surf - 273.15,
            tf = t_fin - 273.15,
            ws = w_from_rh(t_surf, 1.0, p_air),
            wo = w_out,
            ql = q_lat,
        );
    }
    (t_out, w_out, t_surf, t_fin, q_lat, wet, t_wall, lat_raw)
}

/// Adapter for the diagnostic mode `MASS=1`.
#[allow(clippy::too_many_arguments)]
pub fn evaluate(
    table: &Table,
    geo: &CoilGeometry,
    air_in: AirInlet,
    airflow_m3h: f64,
    p_in: f64,
    m_ref: f64,
    n_sections: usize,
) -> Result<crate::evap::coil::CoilResult, String> {
    crate::evap::coil::evaluate_x(
        table,
        geo,
        crate::evap::coil::AirInlet {
            t: air_in.t,
            rh: air_in.rh,
            p_kpa: 98.5,
        },
        airflow_m3h,
        p_in,
        m_ref,
        n_sections,
        0.2,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tube_air_out_is_finite() {
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let (t_out, w_out, tb, tf, wet) = tube_air_out(
            0.2, 280.0, 280.0, 293.15, 0.012, 0.04, 1.01, 0.14, 0.0536, 0.84, &geo, 2468.0, 1.8e-5,
        );
        assert!(t_out.is_finite() && (200.0..=350.0).contains(&t_out));
        assert!(w_out.is_finite() && w_out <= 0.012);
        assert!(tb.is_finite() && tf.is_finite());
        assert!((0.0..=1.0).contains(&wet));
    }
}
