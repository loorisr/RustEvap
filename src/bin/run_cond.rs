//! EVAP-COND condenser case driver: reads `HX/COND.opc`, `HX/cdset.txt`,
//! `HX/COND.dat` and the refrigerant table (`TABLE/TABLE.CND`, or
//! `data/fluids/<FLUID>.cnd`, R32 by default), prints the summary and writes
//! it to `Results/COND_SI.RES` unless `--no-write` is given.
//!
//! usage: run_cond CASE_DIR [--no-write] [--air-f=auto|wang2000|graywebb1986] [--f-adj=C,N]
//!        run_cond --psat CASE_DIR T_K   (dew pressure at T from the case table)
//!
//! `--air-f` chooses the plain-fin air friction correlation, `--f-adj`
//! adjusts it: f' = f·C·(Re_Dc/1000)^N. `TUBES=1` also prints the state of
//! every tube.
use rustevap::cond::driver::{write_si_res, CondCase};
use rustevap::evap::air_dp::AirDpOptions;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(String::as_str) == Some("--psat") {
        // Dew pressure at a temperature, from the case table.
        let (Some(dir), Some(t)) = (args.get(2), args.get(3)) else {
            eprintln!("usage: run_cond --psat CASE_DIR T_K");
            std::process::exit(2);
        };
        let path = rustevap::cond::driver::cond_table_path(std::path::Path::new(dir));
        let tb = rustevap::evap::table::Table::load(&path).unwrap_or_else(|e| { eprintln!("run_cond: {e}"); std::process::exit(1) });
        let Ok(t) = t.parse::<f64>() else { eprintln!("run_cond: invalid temperature {t:?}"); std::process::exit(2) };
        match tb.sat_t(t, false) { Ok(s) => println!("{:.4}", s.p), Err(e) => { eprintln!("run_cond: {e:?}"); std::process::exit(1) } }
        return;
    }
    let dir = rustevap::cli::split_args(&args[1..], &["--no-write"], &["--air-f=", "--f-adj="]).unwrap_or_else(|e| {
        eprintln!("run_cond: {e}");
        eprintln!("usage: run_cond CASE_DIR [--no-write] [--air-f=auto|wang2000|graywebb1986] [--f-adj=C,N]");
        eprintln!("       run_cond --psat CASE_DIR T_K");
        std::process::exit(2);
    });
    let dir = &dir;
    if let Some(s) = rustevap::evap::knobs::active_summary() {
        eprintln!("run_cond: WARNING: {s}");
    }
    let air_dp = AirDpOptions::from_args(&args).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(2);
    });
    let dir = std::path::Path::new(dir);
    match CondCase::load(dir, &air_dp).and_then(|case| case.run().map(|r| (case, r))) {
        Ok((case, r)) => {
            let c = &r.coil;
            println!("m_ref      {:.3} kg/h", r.mdot * 3600.0);
            println!("Q          {:.3} kW", c.q);
            println!("T in/out   {:.1} {:.1} C", r.t_in - 273.15, c.t_out - 273.15);
            println!("Tsat in    {:.1} C  out {:.1} C  subcooling {:.2} K", r.t_sat_in - 273.15, r.t_sat_out - 273.15, r.subcooling);
            println!("P in/out   {:.3} {:.3} kPa", r.p_in, c.p_out);
            println!("x out      {:.3}", c.x_out);
            println!("air rows   {:?}", c.t_air_rows.iter().map(|t| format!("{:.1}", t - 273.15)).collect::<Vec<_>>());
            println!("inlets     {:?} kg/h", c.m_inlets.iter().map(|m| format!("{:.1}", m * 3600.0)).collect::<Vec<_>>());
            println!("passes     {}", c.passes);
            if r.searched {
                println!("note       EVAP-COND's iteration left the property table: exact flow search used instead");
            }
            for w in &r.warnings {
                println!("WARNING    {w}");
            }
            match &r.air_dp {
                Ok(dp) => println!(
                    "air dP     {:.1} Pa (not in EVAP-COND; friction {:.1}, accel {:.1}; {})",
                    dp.total, dp.friction, dp.accel, dp.correlation
                ),
                Err(e) => println!("air dP     not available ({e}; not in EVAP-COND)"),
            }
            if rustevap::knob_set!("TUBES") {
                for (t, s) in c.tubes.iter().enumerate().skip(1) {
                    println!("tube {t:2} m={:.2} Pin={:.4} Tin={:.6} hin={:.3} xin={:.4} -> Pout={:.4} Tout={:.3} hout={:.3} x={:.4} q={:.6} air {:.6}->{:.6} hair={:.5} mair={:.5}",
                        s.mdot * 3600.0, s.p_in, s.t_in - 273.15, s.h_in, s.x_in, s.p_out, s.t_out - 273.15, s.h_out, s.x_out, s.q, s.t_air_in - 273.15, s.t_air_out - 273.15, s.h_air, s.m_air);
                }
            }
            if !args.iter().any(|a| a == "--no-write") {
                match write_si_res(dir, &case, &r) {
                    Ok(p) => println!("written    {}", p.display()),
                    Err(e) => eprintln!("run_cond: write error: {e}"),
                }
            }
        }
        Err(e) => {
            eprintln!("run_cond: {e}");
            std::process::exit(1);
        }
    }
}
