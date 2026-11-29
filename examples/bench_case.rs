//! Measures the phases of a Rust case: table load, geometry, solve.
//!
//! usage: cargo run --release --example bench_case -- <case> [n]
//!
//! Example:
//!     cargo run --release --example bench_case -- /tmp/bench_rs 10
//!
//! The case must contain `HX/EVAP.dat`, `HX/EVAP.opc`, `HX/evset.txt` and
//! `TABLE/table.evp`. The "estimated computation" time subtracts the table
//! and geometry loads from the complete `run_case`; since `run_case` redoes
//! those loads on every call, the measurement remains approximate but stable.

use std::path::Path;
use std::time::Instant;

use rustevap::evap::driver::run_case;
use rustevap::evap::geom::CoilGeometry;
use rustevap::evap::table::Table;

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(|a, b| a.partial_cmp(b).unwrap());
    values[values.len() / 2]
}

fn main() {
    let mut args = std::env::args().skip(1);
    let case = match args.next() {
        Some(case) => case,
        None => {
            eprintln!("usage: bench_case <case> [n]");
            std::process::exit(2);
        }
    };
    let n: usize = args.next().and_then(|s| s.parse().ok()).unwrap_or(10);
    let case = Path::new(&case);

    let table_path = case.join("TABLE/table.evp");
    let dat_path = case.join("HX/EVAP.dat");
    if !table_path.is_file() || !dat_path.is_file() {
        eprintln!(
            "bench_case : {} ou {} introuvable",
            table_path.display(),
            dat_path.display()
        );
        std::process::exit(2);
    }

    let mut t_table = Vec::with_capacity(n);
    for _ in 0..n {
        let t = Instant::now();
        Table::load(table_path.to_str().unwrap()).expect("table.evp");
        t_table.push(t.elapsed().as_secs_f64());
    }

    let mut t_geom = Vec::with_capacity(n);
    for _ in 0..n {
        let t = Instant::now();
        CoilGeometry::load(dat_path.to_str().unwrap()).expect("EVAP.dat");
        t_geom.push(t.elapsed().as_secs_f64());
    }

    let mut t_run = Vec::with_capacity(n);
    for _ in 0..n {
        let t = Instant::now();
        run_case(case).expect("run_case");
        t_run.push(t.elapsed().as_secs_f64());
    }

    let table = median(t_table);
    let geom = median(t_geom);
    let run = median(t_run);
    println!("Table::load           {:7.2} ms", table * 1e3);
    println!("CoilGeometry::load    {:7.2} ms", geom * 1e3);
    println!("run_case complet      {:7.2} ms", run * 1e3);
    println!(
        "=> calcul (estime)    {:7.2} ms",
        (run - table - geom) * 1e3
    );
}
