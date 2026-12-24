//! Faithful port of the EVAP 5.0 engine (NIST EVAP-COND).

pub mod air;
pub mod air_dp;
pub mod coil;
pub mod coil_mass;
pub mod core;
pub mod distributor;
pub mod driver;
pub mod eos;
pub mod eos_gen;
mod eos_iso;
pub mod fins;
pub mod fld;
pub mod knobs;
pub mod geom;
pub mod refrig;
pub mod opc;
pub mod run;
pub mod section;
pub mod table;
pub mod thome;
pub mod water;
pub mod velocity;

/// R32 critical pressure used by EVAP, kPa.
pub const PC_R32: f64 = 5782.0;
/// R32 molar mass, g/mol.
pub const MM_R32: f64 = 52.024;
