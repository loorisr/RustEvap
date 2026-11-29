//! Liquid distributor: two-phase pressure drop and diameter sizing for a
//! target Δp.
//!
//! Homogeneous model:
//!   G = m / (π D²/4)
//!   Δp = [G²·v̄·(Δq/q̄) + v̄·q̄·G^1,75·(L·f/D)] / 1000
//! where `v̄` is the average specific volume (m³/kg) and `q̄` the average quality.
//! The length `L = 0,508 m` and the coefficient `f = 0,012` are those of
//! EVAP.
use crate::evap::table::Table;

pub const LENGTH_M: f64 = 0.508;
pub const FRICTION: f64 = 0.012;
pub const TARGET_DP_KPA: f64 = 50.0;

#[derive(Clone, Copy, Debug, Default)]
pub struct DistributorOut {
    /// Upstream pressure (distributor inlet), kPa.
    pub p_up: f64,
    /// Pressure at the coil inlet, kPa.
    pub p_coil: f64,
    /// Total pressure drop, kPa.
    pub dp: f64,
}

fn flash(table: &Table, p: f64, h_jmol: f64) -> Result<(f64, f64, f64), String> {
    let s = table
        .ph_flash_mole(p, h_jmol, table.pc)
        .map_err(|e| format!("DIST ph_flash: {}", e.0))?;
    // The table returns molar volumes (L/mol); EVAP uses
    // specific volumes (m³/kg) = L/mol ÷ (g/mol).
    Ok((s.q, s.vl / table.mm, s.vv / table.mm))
}

/// Distributor pressure drop for a diameter `d` (m).
pub fn pressure_drop(
    table: &Table,
    p_up: f64,
    h_jmol: f64,
    m_circuit: f64,
    d: f64,
) -> Result<DistributorOut, String> {
    if !(d > 0.0) || !(m_circuit > 0.0) {
        return Err(format!("DIST: diamètre/débit invalide ({d}, {m_circuit})"));
    }
    let area = std::f64::consts::PI * d * d / 4.0;
    // Local loop: inlet/acceleration loss.
    let mut p_inner = p_up;
    let mut last = 1.0e10;
    for _ in 0..20 {
        let (q, vl, vv) = flash(table, p_inner, h_jmol)?;
        let rho = 1.0 / ((1.0 - q) * vl + q * vv);
        let vel = m_circuit / (area * rho);
        let dp = rho * 0.25 * vel * vel / 1000.0;
        if (dp - last).abs() < 0.1 {
            break;
        }
        p_inner = p_up - dp;
        last = dp;
    }
    // Integration along the distributor.
    let (mut q, _, mut vv) = flash(table, p_inner, h_jmol)?;
    let mut q_prev = q;
    let mut vv_prev = vv;
    let mut p_coil = p_inner;
    let g = m_circuit / area;
    let g175 = g.powf(1.75);
    let ld = LENGTH_M * FRICTION / d;
    let mut last_step = 1.0e10;
    for _ in 0..80 {
        let q_avg = 0.5 * (q + q_prev);
        let vv_avg = 0.5 * (vv + vv_prev);
        let d3 = vv_avg * q_avg;
        let step = (g * g * d3 * ((q_prev - q) / q_avg) + d3 * g175 * ld) / 1000.0;
        if (step - last_step).abs() < 0.1 {
            break;
        }
        p_coil = p_inner - step;
        q_prev = q;
        vv_prev = vv;
        let (qn, _, vvn) = flash(table, p_coil, h_jmol)?;
        q = qn;
        vv = vvn;
        last_step = step;
    }
    // Exit loss (negligible but present in EVAP).
    let (q, vl, vv) = flash(table, p_coil, h_jmol)?;
    let rho = 1.0 / ((1.0 - q) * vl + q * vv);
    let vel = m_circuit / (area * rho);
    let exit = rho * 0.25 * vel * vel / 1000.0;
    // The coil inlet pressure includes the exit loss: EVAP
    // iterates on P_upstream − Δp_total.
    let p_coil_out = p_coil - exit;
    let dp = p_up - p_coil_out;
    Ok(DistributorOut {
        p_up,
        p_coil: p_coil_out,
        dp,
    })
}

/// Distributor diameter giving `target_dp` kPa.
pub fn size_diameter(
    table: &Table,
    p_ref: f64,
    h_jmol: f64,
    m_circuit: f64,
    target_dp: f64,
) -> Result<f64, String> {
    let p_up = p_ref + target_dp;
    let mut lo = 1.0e-5f64; // small diameter -> large Δp
    let mut hi = 1.0e-2f64; // large diameter -> small Δp
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        // At very small diameters, the computed Δp falls outside the table: we
        // then consider that the pressure drop exceeds the target.
        match pressure_drop(table, p_up, h_jmol, m_circuit, mid) {
            Ok(out) if out.dp > target_dp => lo = mid,
            Ok(_) => hi = mid,
            Err(_) => lo = mid,
        }
    }
    Ok(0.5 * (lo + hi))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distributor_matches_evap_case22() {
        let tb = Table::load("data/fluids/R32.evp")
            .expect("table");
        let h = 70.27891800151258 * tb.mm;
        let m = 0.005254863617352254;
        let d = 0.0014608715388038404;
        // EVAP: 47,6622 kPa at P_upstream 611,7203, then
        // 53,0778 kPa at 593,903.
        let a = pressure_drop(&tb, 611.7203297225941, h, m, d).expect("dp1");
        println!("dp1={:?} (EVAP 47.6622)", a);
        let b = pressure_drop(&tb, 593.903, h, m, d).expect("dp2");
        println!("dp2={:?} (EVAP 53.0778)", b);
        assert!((a.dp - 47.6622).abs() < 3.0, "dp1={}", a.dp);
        assert!((b.dp - 53.0778).abs() < 3.0, "dp2={}", b.dp);
    }

    #[test]
    fn sizing_gives_evap_diameter() {
        let tb = Table::load("data/fluids/R32.evp")
            .expect("table");
        let h = 70.27891800151258 * tb.mm;
        let m = 0.005254863617352254;
        let d = size_diameter(&tb, 543.3, h, m, TARGET_DP_KPA).expect("size");
        // EVAP finds 1,4609e-3 m; 20 % tolerance (the sizing
        // point is not exactly the one of the EVAP run).
        assert!((d - 0.0014608715).abs() / 0.0014608715 < 0.2, "d={d}");
    }
}
