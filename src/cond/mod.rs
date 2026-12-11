//! Condenser engine: same algorithm as the condenser of NIST EVAP-COND.
//!
//! The condenser shares most of its property, air-side and pressure-drop
//! routines with the evaporator (`crate::evap`). This module holds what is
//! specific to condensation: the desuperheating cut at the dew point, the
//! condensing tube with its heat transfer correlations,
//! the subcooled liquid section, the merging refrigerant
//! network and the subcooling iteration.

pub mod coil;
pub mod driver;
pub mod section;
pub mod thome;
