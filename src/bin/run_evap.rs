//! EVAP-COND case driver: reads `HX/EVAP.dat`, `HX/EVAP.opc`, `HX/evset.txt`
//! and runs one of the EVAP calculation options.
//!
//! usage: run_evap CASE_DIR [--no-write] [--air-f=auto|wang2000|graywebb1986] [--f-adj=C,N]
//!
//! `--air-f` chooses the plain-fin air friction correlation, `--f-adj`
//! adjusts it: f' = f·C·(Re_Dc/1000)^N.

use std::path::Path;

use rustevap::evap::air_dp::AirDpOptions;
use rustevap::evap::driver::{run_case_with, write_bt_res, write_evap_res, write_si_res};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let dir = rustevap::cli::split_args(&args[1..], &["--no-write"], &["--air-f=", "--f-adj="])
        .unwrap_or_else(|e| {
            eprintln!("run_evap: {e}");
            eprintln!("usage: run_evap CASE_DIR [--no-write] [--air-f=auto|wang2000|graywebb1986] [--f-adj=C,N]");
            std::process::exit(2);
        });
    let dir = &dir;
    let write = !args.iter().any(|a| a == "--no-write");
    let air_dp = AirDpOptions::from_args(&args).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(2);
    });
    if let Some(s) = rustevap::evap::knobs::active_summary() {
        eprintln!("run_evap: WARNING: {s}");
    }
    let case = Path::new(dir);
    match run_case_with(case, &air_dp) {
        Ok(r) => {
            println!(
                "mode {} : Q={:.3} kW  m={:.2} kg/h  P_in={:.3}  P_out={:.3} kPa  T_air_out={:.2} C  SH={:.2} K",
                r.mode,
                r.q_total,
                r.m_ref_kg_h,
                r.p_in,
                r.p_out,
                r.t_air_out_c,
                r.sh_out
            );
            println!(
                "  sensible={:.3} kW  latent={:.3} kW  T_sat_in={:.2} C  T_ref_out={:.5} C  x_out={:.4}  runs={}",
                r.q_sensible, r.q_latent, r.t_sat_in_c, r.t_ref_out_c, r.x_out, r.n_runs
            );
            for w in &r.warnings {
                println!("  WARNING: {w}");
            }
            match &r.air_dp {
                Ok(dp) => {
                    let rows: Vec<String> = dp
                        .rows
                        .iter()
                        .map(|x| format!("{:.1}({})", x.total(), x.surface.label()))
                        .collect();
                    println!(
                        "  air dP (not in EVAP-COND)={:.1} Pa  friction={:.1}  accel={:.1}  rows=[{}]  {}",
                        dp.total,
                        dp.friction,
                        dp.accel,
                        rows.join(" "),
                        dp.correlation
                    );
                    for w in &dp.warnings {
                        println!("  air dP warning: {w}");
                    }
                }
                Err(e) => println!("  air dP (not in EVAP-COND) not available: {e}"),
            }
            if write {
                for w in [write_si_res, write_evap_res, write_bt_res] {
                    match w(case, &r) {
                        Ok(p) => println!("  written {}", p.display()),
                        Err(e) => eprintln!("  write error: {e}"),
                    }
                }
            }
        }
        Err(e) => {
            eprintln!("run_evap: {e}");
            std::process::exit(1);
        }
    }
}
