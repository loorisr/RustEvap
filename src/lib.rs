// Lints deliberately allowed for this port of EVAP-COND:
// - excessive_precision / inconsistent_digit_grouping: constants keep the exact
//   digits of the original single and double precision (REAL*4 / REAL*8) values;
// - neg_cmp_op_on_partial_ord: `!(a < b)` is used on purpose so that NaN takes the
//   same branch as in EVAP-COND;
// - too_many_arguments / type_complexity / needless_range_loop: signatures and loops
//   mirror the EVAP-COND routines they port.
#![allow(
    clippy::excessive_precision,
    clippy::inconsistent_digit_grouping,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::needless_range_loop
)]

pub mod evap;
pub mod cond;
pub mod cli;
