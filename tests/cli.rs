//! Integration tests of the command-line drivers: run from another
//! directory, option checks, exit codes and input errors.

use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// Copy of a test case in a fresh temporary directory, removed on drop.
struct TmpCase(PathBuf);
impl TmpCase {
    fn new(name: &str, from: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("rustevap_cli_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("HX")).unwrap();
        for e in std::fs::read_dir(root().join(from).join("HX")).unwrap().flatten() {
            std::fs::copy(e.path(), dir.join("HX").join(e.file_name())).unwrap();
        }
        TmpCase(dir)
    }
}
impl Drop for TmpCase {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run(bin: &str, args: &[&str], cwd: &Path) -> std::process::Output {
    Command::new(bin)
        .args(args)
        .current_dir(cwd)
        .env_remove("FLUID")
        .env_remove("RUSTEVAP_DATA")
        .output()
        .unwrap()
}

const EVAP: &str = env!("CARGO_BIN_EXE_run_evap");
const COND: &str = env!("CARGO_BIN_EXE_run_cond");

#[test]
fn run_evap_outside_the_repository() {
    let case = root().join("examples/evap-cond");
    let out = run(EVAP, &[case.to_str().unwrap(), "--no-write"], &std::env::temp_dir());
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(String::from_utf8_lossy(&out.stdout).starts_with("mode "));
}

#[test]
fn run_cond_outside_the_repository() {
    let case = root().join("examples/evap-cond");
    let out = run(COND, &[case.to_str().unwrap(), "--no-write"], &std::env::temp_dir());
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(String::from_utf8_lossy(&out.stdout).contains("Q "));
}

/// The condenser summary goes to its own file: the case also holds an
/// evaporator, whose `SI.RES` must survive.
#[test]
fn run_cond_writes_its_summary() {
    let case = TmpCase::new("condres", "examples/evap-cond");
    let dir = case.0.to_str().unwrap();
    let res = case.0.join("Results");
    let out = run(COND, &[dir, "--no-write"], root());
    assert!(out.status.success() && !res.exists(), "{}", String::from_utf8_lossy(&out.stderr));
    std::fs::create_dir_all(&res).unwrap();
    std::fs::write(res.join("SI.RES"), "evaporator").unwrap();
    let out = run(COND, &[dir], root());
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    assert_eq!(std::fs::read_to_string(res.join("SI.RES")).unwrap(), "evaporator");
    let txt = std::fs::read_to_string(res.join("COND_SI.RES")).unwrap();
    for s in ["CONDENSER SIMULATION SUMMARY", "305.3 ", "23.343 ", "2794.9   2658.7"] {
        assert!(txt.contains(s), "{s} missing in\n{txt}");
    }
}

#[test]
fn unknown_option_is_rejected() {
    let case = root().join("tests/data/warm");
    let out = run(EVAP, &[case.to_str().unwrap(), "--nowrite"], root());
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown option"));
    // Options may come before the case.
    let out = run(EVAP, &["--no-write", case.to_str().unwrap()], root());
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
}

#[test]
fn humidity_in_percent_is_an_error_not_a_panic() {
    let case = TmpCase::new("rh", "tests/data/warm");
    let opc = case.0.join("HX/EVAP.opc");
    let txt = std::fs::read_to_string(&opc).unwrap();
    // Third value (relative humidity): 1 -> 100.
    let mut n = 0;
    let edited: Vec<String> = txt
        .lines()
        .map(|l| {
            if l.contains(',') {
                n += 1;
                if n == 3 {
                    let (label, _) = l.rsplit_once(',').unwrap();
                    return format!("{label},100");
                }
            }
            l.to_string()
        })
        .collect();
    std::fs::write(&opc, edited.join("\n")).unwrap();
    let out = run(EVAP, &[case.0.to_str().unwrap(), "--no-write"], root());
    assert_eq!(out.status.code(), Some(1), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(String::from_utf8_lossy(&out.stderr).contains("relative humidity"));
}

#[test]
fn truncated_table_is_an_error_not_a_panic() {
    let case = TmpCase::new("table", "tests/data/warm");
    std::fs::create_dir_all(case.0.join("TABLE")).unwrap();
    let txt = std::fs::read_to_string(root().join("data/fluids/R32.evp")).unwrap();
    std::fs::write(case.0.join("TABLE/table.evp"), &txt[..txt.len() / 3]).unwrap();
    let out = run(EVAP, &[case.0.to_str().unwrap(), "--no-write"], root());
    assert_eq!(out.status.code(), Some(1), "{}", String::from_utf8_lossy(&out.stderr));
    assert!(String::from_utf8_lossy(&out.stderr).contains("truncated"));
}

#[test]
fn active_switch_is_reported() {
    let case = root().join("tests/data/warm");
    let out = Command::new(EVAP)
        .args([case.to_str().unwrap(), "--no-write"])
        .env("BAL_FAST", "1")
        .output()
        .unwrap();
    assert!(String::from_utf8_lossy(&out.stderr).contains("BAL_FAST=1"));
}

#[test]
fn upper_case_file_names() {
    let case = TmpCase::new("upper", "tests/data/warm");
    std::fs::rename(case.0.join("HX/EVAP.dat"), case.0.join("HX/EVAP.DAT")).unwrap();
    let out = run(EVAP, &[case.0.to_str().unwrap(), "--no-write"], root());
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
}
