//! Water, ice and frost properties used by EVAP 5.0.
//!
//! The outputs are, in order:
//! density (kg/m³), conductivity (kW/m K), viscosity (Pa s),
//! latent heat (kJ/kg) and specific heat (kJ/kg K).

const fn f32c(x: f32) -> f64 {
    x as f64
}

const T_FREEZE: f64 = f32c(273.15);

/// Properties of the water or frost film.
#[derive(Clone, Copy, Debug)]
pub struct WaterProps {
    /// Density (kg/m³).
    pub rho: f64,
    /// Thermal conductivity (kW/m K).
    pub k: f64,
    /// Dynamic viscosity (Pa s).
    pub mu: f64,
    /// Latent heat of vaporization or sublimation (kJ/kg).
    pub h_fg: f64,
    /// Specific heat (kJ/kg K).
    pub cp: f64,
}

/// Film properties.
///
/// `t_surface` wall temperature (K), `t_air` air temperature (K),
/// `thickness` film or frost thickness (m) and `w` air mixing
/// ratio. For liquid water (`t_surface > 273,15 K`), only the
/// wall temperature and the ASHRAE correlations are involved; the ice branch
/// adds a frost density correlation.
pub fn water_props(t_surface: f64, t_air: f64, thickness: f64, w: f64) -> WaterProps {
    if t_surface <= T_FREEZE {
        frost_props(t_surface, t_air, thickness, w)
    } else {
        liquid_props(t_surface)
    }
}

fn liquid_props(t_surface: f64) -> WaterProps {
    let tr = f32c(1.8) * t_surface;
    let tr2 = tr * tr;
    let tr3 = tr * tr2;
    let tr4 = tr2 * tr2;

    // Density in lb/ft³, then kg/m³.
    let rho_lb = f32c(-0.40054) * tr
        + f32c(116.47)
        + f32c(0.0010815) * tr2
        + f32c(-1.2387e-6) * tr3
        + f32c(4.9002e-10) * tr4;

    // Conductivity in Btu/(h ft °F), then kW/(m K).
    let k_btu = f32c(0.00045215) * tr
        + f32c(-0.27694)
        + f32c(4.9008e-6) * tr2
        + f32c(-8.8613e-9) * tr3
        + f32c(4.1387e-12) * tr4;

    // Viscosity in lb/(ft h), then Pa s.
    let mu_lb = f32c(-4.7589) * tr
        + f32c(794.24)
        + f32c(0.010622) * tr2
        + f32c(-1.0416e-5) * tr3
        + f32c(3.769e-9) * tr4;

    // Latent heat in Btu/lb, then kJ/kg.
    let hfg_btu = f32c(-13.714) * tr
        + f32c(3151.4)
        + f32c(0.035945) * tr2
        + f32c(-4.3525e-5) * tr3
        + f32c(1.9695e-8) * tr4;

    WaterProps {
        rho: rho_lb * f32c(16.01846),
        k: k_btu * f32c(0.0017307349),
        mu: mu_lb * f32c(0.0004133789),
        h_fg: hfg_btu * f32c(2.326),
        cp: f32c(4.1868),
    }
}

fn frost_props(t_surface: f64, t_air: f64, thickness: f64, w: f64) -> WaterProps {
    let tr_s = f32c(1.8) * t_surface;
    let tr_a = f32c(1.8) * t_air;
    let g = thickness / f32c(0.3048);

    // Frost density, ASHRAE correlation in lb/ft³.
    let arg = (f32c(3.1138e-9) * g + f32c(0.02422)) * tr_a
        + (f32c(-11.99048) - f32c(9.1742e-7) * g)
        + f32c(35.5498) * w
        + ((tr_s - f32c(459.67)) - (tr_a - f32c(459.67)))
            * (((f32c(13.1606) - f32c(0.02133) * tr_a) - f32c(81.955) * w)
                / (f32c(32.018) - (tr_a - f32c(459.67))));
    let rho_lb = arg.exp() * 10.0;

    // Conductivity in Btu/(h ft °F), then kW/(m K).
    let k_btu = (f32c(5.1409e-6) * rho_lb * rho_lb + f32c(0.0038909)) * rho_lb + f32c(0.012138);

    WaterProps {
        rho: rho_lb * f32c(16.01846),
        k: k_btu * f32c(0.0017307349),
        // EVAP uses 1e25 as a sentinel: no frost viscosity.
        mu: f32c(1.0e25) * f32c(0.0004133789),
        h_fg: f32c(1219.0) * f32c(2.326),
        cp: f32c(0.46) * f32c(4.1868),
    }
}

/// Frost thickness on the fins (EVAP coil calculation).
///
/// ```text
/// delta = k_frost /
///   ( (T_num / T_den) · rho_air · (P_air / P_ref) ·
///     (((Fp - tf - 0,35·d) / Fp) · geom_factor) )
/// ```
///
/// The inputs `T_num`, `T_den` and `geom_factor` remain to be linked to their
/// physical definitions; the formula and the values of id 728 are
/// locked by the test `frost_thickness_matches_evap_728`.
#[allow(clippy::too_many_arguments)]
pub fn frost_thickness(
    k_frost: f64,
    t_num: f64,
    t_den: f64,
    rho_air: f64,
    p_air: f64,
    p_ref: f64,
    fp: f64,
    tf: f64,
    d_corr: f64,
    geom_factor: f64,
) -> f64 {
    let denom = (t_num / t_den)
        * rho_air
        * (p_air / p_ref)
        * (((fp - tf - f32c(0.35) * d_corr) / fp) * geom_factor);
    k_frost / denom
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    #[test]
    fn liquid_matches_evap() {
        // Warm point, water branch.
        let p = water_props(
            287.2632652018079,
            287.263243970963,
            2.077871737176621,
            0.012528105843175043,
        );
        assert!(close(p.rho, 997.9218921268481, 1e-6));
        assert!(close(p.k, 0.0005849141889092041, 1e-6));
        assert!(close(p.mu, 0.0012107253258522633, 1e-6));
        assert!(close(p.h_fg, 2468.7009348553943, 1e-6));
        assert!(close(p.cp, 4.186800003051758, 1e-12));
    }

    #[test]
    fn frost_thickness_matches_evap_728() {
        let d = frost_thickness(
            0.8331819607579052,
            299.82000732421875,
            283.15,
            1.2039999961853027,
            98.5,
            101.32499694824219,
            0.0016,
            0.0001,
            0.0,
            0.5716799999999999,
        );
        assert!(close(d, 1.2543693163623746, 1e-12));

        // Warm case: same constants T_num=299,82 (80 °F) and
        // geom_factor=0,57168; only the air flow per tube changes.
        let d2 = frost_thickness(
            1.3330911332133752,
            299.82000732421875,
            293.15,
            1.2039999961853027,
            98.5,
            101.32499694824219,
            0.0016,
            0.0001,
            0.0,
            0.5716799999999999,
        );
        assert!(close(d2, 2.077871737176621, 1e-12));
    }

    #[test]
    fn frost_matches_evap_728() {
        // Id 728, first tube: surface 267,71145 K,
        // thickness 1,254369, W=0,00464817.
        let p = water_props(
            267.7114499302796,
            267.71140912427995,
            1.2543693163623746,
            0.00464816674539713,
        );
        assert!(close(p.rho, 137.31196236929256, 1e-6));
        assert!(close(p.k, 8.433767917644084e-5, 1e-6));
        assert!(close(p.h_fg, 2835.393969774246, 1e-12));
        assert!(close(p.cp, 1.9259280363411904, 1e-12));
    }

    #[test]
    fn frost_matches_evap() {
        // Cold point, ice branch.
        let p = water_props(
            257.63940080958105,
            257.6393753916887,
            0.2597339554590491,
            0.006476691532550415,
        );
        assert!(close(p.rho, 94.45679874475833, 1e-6));
        assert!(close(p.k, 6.254138620255584e-5, 1e-6));
        assert!(close(p.mu, 4.1337888623576524e21, 1e-6));
        assert!(close(p.h_fg, 2835.393969774246, 1e-12));
        assert!(close(p.cp, 1.9259280363411904, 1e-12));
    }
}
