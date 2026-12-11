//! WebAssembly binding of the EVAP and condenser engines (web interface).
//!
//! All functions exchange JSON (strings): the front end does not need to
//! know the Rust structures. The logic is in [`api`], testable natively;
//! the `#[wasm_bindgen]` functions only wrap it.

// `!(x > 0.0)` is used on purpose in input validation: it also rejects NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod api;
pub mod common;
pub mod cond_api;

use wasm_bindgen::prelude::*;

fn js_err(e: String) -> JsValue {
    JsValue::from_str(&e)
}

/// Loads the embedded property table. Call once at startup.
#[wasm_bindgen]
pub fn init() -> Result<(), JsValue> {
    api::init().map_err(js_err)
}

/// Registers a fluid's `.evp` table and its optional low-pressure
/// extension `.low.evp` (R32 is embedded).
#[wasm_bindgen]
pub fn load_fluid(name: &str, text: &str, low: Option<String>) -> Result<(), JsValue> {
    api::load_fluid(name, text, low.as_deref()).map_err(js_err)
}

/// Contents of `Coil1.DAT`, the default coil.
#[wasm_bindgen]
pub fn default_dat() -> String {
    api::DEFAULT_DAT.to_string()
}

/// `.DAT` → JSON geometry (with computed circuits).
#[wasm_bindgen]
pub fn parse_dat(text: &str) -> Result<String, JsValue> {
    api::parse_dat(text).map_err(js_err)
}

/// JSON geometry → `.DAT` text.
#[wasm_bindgen]
pub fn write_dat(coil_json: &str) -> Result<String, JsValue> {
    api::write_dat(coil_json).map_err(js_err)
}

/// Validates a JSON geometry: `{ ok, errors, circuits }`.
#[wasm_bindgen]
pub fn validate(coil_json: &str) -> String {
    api::validate(coil_json)
}

/// Computes an operating point (JSON request → JSON result).
#[wasm_bindgen]
pub fn simulate(request_json: &str) -> Result<String, JsValue> {
    api::simulate(request_json).map_err(js_err)
}

/// Registers a fluid's condensing table (`.cnd`; none is embedded).
#[wasm_bindgen]
pub fn load_fluid_cond(name: &str, text: &str) -> Result<(), JsValue> {
    cond_api::load_fluid_cond(name, text).map_err(js_err)
}

/// Computes a condenser operating point (JSON request → JSON result).
#[wasm_bindgen]
pub fn simulate_cond(request_json: &str) -> Result<String, JsValue> {
    cond_api::simulate_cond(request_json).map_err(js_err)
}
