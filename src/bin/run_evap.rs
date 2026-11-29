//! EVAP-COND case driver: reads `HX/EVAP.dat`, `HX/EVAP.opc`, `HX/evset.txt`
//! and runs one of the EVAP calculation options.
//!
//! usage: run_evap CASE_DIR [--no-write]

use std::path::Path;

use rustevap::evap::driver::{run_case, write_bt_res, write_evap_res, write_si_res};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let Some(dir) = args.get(1) else {
        eprintln!("usage: run_evap CASE_DIR [--no-write]");
        std::process::exit(2);
    };
    let write = !args.iter().any(|a| a == "--no-write");
    let case = Path::new(dir);
    match run_case(case) {
        Ok(r) => {
            println!(
                "mode {} : Q={:.3} kW  m={:.2} kg/h  P_in={:.1}  P_out={:.1} kPa  T_air_out={:.2} C  SH={:.2} K",
                r.mode,
                r.q_total,
                r.m_ref_kg_h,
                r.p_in,
                r.p_out,
                r.t_air_out_c,
                r.sh_out
            );
            println!(
                "  sensible={:.3} kW  latent={:.3} kW  T_sat_in={:.2} C  T_ref_out={:.2} C  x_out={:.4}  runs={}",
                r.q_sensible, r.q_latent, r.t_sat_in_c, r.t_ref_out_c, r.x_out, r.n_runs
            );
            if write {
                for w in [write_si_res, write_evap_res, write_bt_res] {
                    match w(case, &r) {
                        Ok(p) => println!("  écrit {}", p.display()),
                        Err(e) => eprintln!("  écriture: {e}"),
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
