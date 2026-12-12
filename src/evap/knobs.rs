//! Diagnostic switches read from environment variables (`COIL_TRACE`, `N_PASS`, …).
//!
//! The environment is snapshotted once, on first use, instead of calling
//! `getenv` on every tube and every pass. [`var`] has the same signature as
//! `std::env::var`, so call sites behave exactly as before as long as the
//! process does not modify its own environment (the engine never does).

use std::collections::HashMap;
use std::env::VarError;
use std::sync::OnceLock;

fn snapshot() -> &'static HashMap<String, String> {
    static ENV: OnceLock<HashMap<String, String>> = OnceLock::new();
    ENV.get_or_init(|| {
        // `std::env::vars_os` panics on wasm32-unknown-unknown (no
        // environment): the browser build runs without switches.
        if cfg!(all(target_arch = "wasm32", target_os = "unknown")) {
            return HashMap::new();
        }
        std::env::vars_os()
            .filter_map(|(k, v)| Some((k.into_string().ok()?, v.into_string().ok()?)))
            .collect()
    })
}

/// Cached equivalent of `std::env::var`. Non-UTF-8 values are reported as
/// absent (`std::env::var` returns `NotUnicode`; both are `Err`).
pub fn var(name: &str) -> Result<String, VarError> {
    snapshot().get(name).cloned().ok_or(VarError::NotPresent)
}

/// `true` when the variable is set (any value).
pub fn is_set(name: &str) -> bool {
    snapshot().contains_key(name)
}

/// [`is_set`] cached per call site: after the first call it is a single
/// load, which matters for the switches read on every tube and section.
#[macro_export]
macro_rules! knob_set {
    ($name:literal) => {{
        static CACHE: ::std::sync::OnceLock<bool> = ::std::sync::OnceLock::new();
        *CACHE.get_or_init(|| $crate::evap::knobs::is_set($name))
    }};
}

/// [`var`] cached per call site (same `Result<String, VarError>` type; the
/// value is cloned only when the variable is set).
#[macro_export]
macro_rules! knob_var {
    ($name:literal) => {{
        static CACHE: ::std::sync::OnceLock<Option<String>> = ::std::sync::OnceLock::new();
        match CACHE.get_or_init(|| $crate::evap::knobs::var($name).ok()) {
            Some(v) => Ok::<String, ::std::env::VarError>(v.clone()),
            None => Err(::std::env::VarError::NotPresent),
        }
    }};
}

/// Every switch read through [`knob_set!`] or [`knob_var!`] (checked
/// against the sources by a test). `FLUID` and `TUBES` are user options;
/// the others are diagnostics, many of which change the model.
pub const KNOWN: &[&str] = &[
    "ACCEL_BULK_MM",
    "AIR_DUMP",
    "AIR_EARLY_STOP",
    "AIR_FRAC_FILE",
    "AIR_GS",
    "AIR_NET",
    "AIR_PASS0_MIX",
    "AIR_RELAX",
    "ALPHA_NOSHIFT",
    "BAL_FAST",
    "BAL_OUTER",
    "BEND_FROM_OUTLET",
    "BEND_TBUB",
    "BEND_TRACE",
    "COIL_TRACE",
    "COLLK",
    "COND_AIR_CORR",
    "COND_AIR_TIN",
    "COND_CLAMP_TRACE",
    "COND_CP_SAT",
    "COND_CP_SATROW",
    "COND_CP_TP",
    "COND_DEW_PIN",
    "COND_DEW_VDEW",
    "COND_DP_TRACE",
    "COND_ITER_TRACE",
    "COND_KPROF",
    "COND_MASS_X",
    "COND_MAX_PASS",
    "COND_MIX_BULK",
    "COND_MSH_PQ",
    "COND_MSH_XIN_MASS",
    "COND_NO_AIR_RELAX",
    "COND_NO_EARLY_EXIT",
    "COND_NO_LINK",
    "COND_NO_XEST",
    "COND_PASS_TRACE",
    "COND_ROOT",
    "COND_RUST_PASSES",
    "COND_SHAH_PC_TABLE",
    "COND_SPLIT",
    "COND_SPLIT_TRACE",
    "COND_SPLIT_UPDATE",
    "COND_SUB_PEST",
    "COND_SUB_TOUT",
    "COND_TARGET_TABLE",
    "COND_THOME_ANGLE",
    "COND_TRACE",
    "CORE_TRACE",
    "CORE_TUBE",
    "CP_BULK_MM",
    "CP_TABLE_V",
    "DELTA_OVERRIDE",
    "DP1_TRACE",
    "DPMM",
    "DP_NO_BEND",
    "DP_PREV_NO_BEND",
    "DP_TRACE",
    "DRYOUT_H_TABLE",
    "DRYOUT_RAW_X",
    "DRYOUT_T_DEW",
    "EOS_FLD_ONLY",
    "EVAP_P_FLOOR",
    "FILM",
    "FILM_THIRD",
    "FILM_TRACE",
    "FILM_WITHOUT_F",
    "FLOWS",
    "FLOWS0",
    "FLOW_DUMP",
    "FLOW_FRAC_FILE",
    "FLOW_SPLIT_OUTER",
    "FLUID",
    "FRAC",
    "F_DUMP",
    "F_FIN",
    "F_GROUP",
    "F_GROUP_FIN",
    "F_OLD",
    "F_OVERRIDE",
    "F_ROW",
    "F_TSAT",
    "F_WET",
    "GROUP21",
    "GROUP_DUMP",
    "HAIR_MULT",
    "HFG_TRACE",
    "HVAP_MULT",
    "H_IN_MASS_X",
    "H_OUT_Q",
    "H_TARGET_OVERRIDE",
    "H_TARGET_TABLE",
    "INIT_FLAT",
    "INIT_NP1",
    "INIT_T_BUBBLE",
    "JUNG_MIX_OLD",
    "K_BAND_EVAP",
    "K_BAND_SQRT",
    "K_FRAC",
    "LAT_ITER",
    "M7_RELAX",
    "M7_RESH",
    "M7_TOLS",
    "M7_TRACE",
    "M8_TRACE",
    "MASSK",
    "MASS_FORCE_TS",
    "MASS_NO_ROOT",
    "MASS_SCAN",
    "MASS_TRACE",
    "META",
    "MIX_ROWS",
    "MIX_TRACE",
    "MODE24_TRACE",
    "MOLE_X",
    "MSH_TRACE",
    "M_START_FRAC",
    "NO_BALANCE",
    "NO_DP_STOP",
    "NO_EARLY_STOP",
    "NO_EOS_CP",
    "NO_EOS_FLD",
    "NO_EOS_GEN",
    "NO_EOS_REFRIG",
    "NO_FLOW_AVG",
    "NO_FMIX",
    "NO_GROUP",
    "NO_LAT_CAP",
    "NO_LINK",
    "NO_LOW_TABLE",
    "NO_PTK",
    "NO_SQRT",
    "NO_STALL_STOP",
    "NO_STEP_RETRY",
    "NO_TUBE_CARRY",
    "N_PASS",
    "OLD_2PH",
    "OLD_ACCEL",
    "OLD_AIR",
    "OLD_DELTA",
    "OLD_EXT_BOUNDS",
    "OLD_FILM",
    "OLD_HFG",
    "OLD_TSURF",
    "PARALLEL",
    "PBAR_TRACE",
    "PFLOW_TRACE",
    "POUT",
    "PQ_DIRECT",
    "RELAX_ALPHA",
    "RELAX_LEGACY",
    "RHO_AIR",
    "RHO_TP_ANALYTIC",
    "ROW4_HTC",
    "ROWST_DUMP",
    "ROW_CARRY",
    "ROW_CORE",
    "ROW_DUMP",
    "RUN_TRACE",
    "SEC4_PER_CIRCUIT",
    "SEC_FLOW",
    "SEC_IN_TRACE",
    "SEC_TRACE",
    "SH_ONE_SIDED",
    "SH_TOL",
    "SH_TRACE",
    "SIGMA_CS",
    "SOLVE_TRACE",
    "SPLIT_BEND",
    "SP_ACTUAL_T",
    "STOP_H_IN_MOLAR",
    "STOP_N",
    "SUM_SENS",
    "SUPERHEAT_DP_TOUT",
    "SUPERHEAT_PV_IN",
    "SUPERHEAT_P_IN",
    "SUPERHEAT_TCLAMP",
    "SUPERHEAT_TRACE",
    "SUPERHEAT_UA_TRACE",
    "TABLE_ERR",
    "TF_DRY",
    "THOME_DX_FLUX",
    "THOME_NO_DRY_INTERP",
    "THOME_PHASE_MM",
    "THOME_TRACE",
    "TOUT_PREBEND",
    "TSB_TRACE",
    "TSURF_MAIR",
    "TSURF_TRACE",
    "TUBES",
    "TUBE_DUMP",
    "V_COLLAR",
    "WANG_TRACE",
    "WITHIN_OFF",
    "X_BREAK_TOL",
    "X_CARRY",
];

/// Switches of [`KNOWN`] present in the environment, with their value,
/// in alphabetical order. The binaries print them so that a result
/// obtained with a forgotten variable (`PARALLEL`, `FILM`...) is not
/// mistaken for a plain run.
pub fn active() -> Vec<(&'static str, String)> {
    KNOWN
        .iter()
        .filter(|k| !USER_OPTIONS.contains(k))
        .filter_map(|&k| var(k).ok().map(|v| (k, v)))
        .collect()
}

/// Documented user options, not reported by [`active`]: `FLUID` picks the
/// shipped table, `TUBES` prints the per-tube detail.
pub const USER_OPTIONS: &[&str] = &["FLUID", "TUBES"];

/// One-line description of [`active`], or `None` when no switch is set.
pub fn active_summary() -> Option<String> {
    let a = active();
    if a.is_empty() {
        return None;
    }
    let list: Vec<String> = a.iter().map(|(k, v)| format!("{k}={v}")).collect();
    Some(format!("environment switches active (they may change the result): {}", list.join(" ")))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// [`KNOWN`] lists exactly the switches the sources read.
    #[test]
    fn known_list_matches_sources() {
        fn scan(dir: &std::path::Path, out: &mut std::collections::BTreeSet<String>) {
            for e in std::fs::read_dir(dir).unwrap().flatten() {
                let p = e.path();
                if p.is_dir() {
                    scan(&p, out);
                } else if p.extension().is_some_and(|x| x == "rs") {
                    let txt = std::fs::read_to_string(&p).unwrap();
                    for pat in ["knob_set!(\"", "knob_var!(\""] {
                        for (i, _) in txt.match_indices(pat) {
                            let rest = &txt[i + pat.len()..];
                            let name: String = rest.chars().take_while(|c| c.is_ascii_alphanumeric() || *c == '_').collect();
                            if rest[name.len()..].starts_with('"') && !name.is_empty() {
                                out.insert(name);
                            }
                        }
                    }
                }
            }
        }
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        let mut found = std::collections::BTreeSet::new();
        scan(&root.join("src"), &mut found);
        scan(&root.join("evap-wasm/src"), &mut found);
        let known: std::collections::BTreeSet<String> = KNOWN.iter().map(|s| s.to_string()).collect();
        assert_eq!(found, known, "update knobs::KNOWN");
    }

    #[test]
    fn absent_variable_is_err() {
        assert!(var("EVAP_KNOB_THAT_DOES_NOT_EXIST").is_err());
        assert!(!is_set("EVAP_KNOB_THAT_DOES_NOT_EXIST"));
    }

    #[test]
    fn matches_std_for_path() {
        assert_eq!(var("PATH").ok(), std::env::var("PATH").ok());
    }
}
