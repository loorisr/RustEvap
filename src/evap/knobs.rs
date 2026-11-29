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

#[cfg(test)]
mod tests {
    use super::*;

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
