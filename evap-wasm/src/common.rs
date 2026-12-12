//! Pieces shared by the evaporator and condenser APIs: fluid table
//! registries, input checks and the wording of property-table errors.

use rustevap::evap::table::Table;
use std::sync::Mutex;

const T0: f64 = 273.15;

/// Fluid tables loaded at run time. A table lives for the whole session
/// (the engine works on `&'static Table`), so a fluid is parsed and stored
/// once: loading it again is a no-op.
pub struct Registry(Mutex<Vec<(String, &'static Table)>>);

impl Default for Registry {
    fn default() -> Self {
        Self::new()
    }
}

impl Registry {
    pub const fn new() -> Self {
        Registry(Mutex::new(Vec::new()))
    }

    /// Registers the table text of `name`, with its optional low-pressure
    /// extension, unless it is already loaded.
    pub fn load(&self, name: &str, text: &str, low: Option<&str>) -> Result<(), String> {
        let mut g = self.0.lock().map_err(|e| e.to_string())?;
        if g.iter().any(|(n, _)| n.eq_ignore_ascii_case(name)) {
            return Ok(());
        }
        let mut t = Table::parse(text)?;
        if let Some(low) = low {
            if !t.attach_low_text(low) {
                return Err(format!("{name}: low-pressure table rejected"));
            }
        }
        g.push((name.to_string(), Box::leak(Box::new(t))));
        Ok(())
    }

    pub fn get(&self, name: &str) -> Option<&'static Table> {
        let g = self.0.lock().ok()?;
        g.iter().find(|(n, _)| n.eq_ignore_ascii_case(name)).map(|(_, t)| *t)
    }
}

/// Checks shared by both heat exchangers.
pub fn check_air(flow_m3h: f64, rh_pct: f64, p_hpa: f64) -> Result<(), String> {
    if !(flow_m3h > 0.0) {
        return Err("air flow must be > 0".into());
    }
    if !(0.0..=100.0).contains(&rh_pct) {
        return Err("relative humidity between 0 and 100 %".into());
    }
    if !(500.0..=1200.0).contains(&p_hpa) {
        return Err("air pressure between 500 and 1200 hPa".into());
    }
    Ok(())
}

pub fn check_flow_sections(m_kgh: f64, n_sections: usize) -> Result<(), String> {
    if !(m_kgh > 0.0) {
        return Err("refrigerant flow must be > 0".into());
    }
    if n_sections == 0 || n_sections > 20 {
        return Err("1 to 20 sections per tube".into());
    }
    Ok(())
}

/// Pressure range of a table (kPa) and the matching saturation
/// temperatures (°C, dew side).
pub struct TableRange {
    pub p_min: f64,
    pub p_max: f64,
    pub t_min_c: Option<f64>,
    pub t_max_c: Option<f64>,
}

pub fn table_range(tb: &Table) -> TableRange {
    let p_max = tb.pmax.min(tb.pc);
    let t = |p: f64| tb.sat_at_p(p, false).ok().map(|s| s.t - T0);
    // Low-pressure extension included.
    let p_min = tb.p_lowest();
    TableRange {
        p_min,
        p_max,
        t_min_c: t(p_min),
        t_max_c: t(p_max * (1.0 - 1e-6)),
    }
}

impl TableRange {
    pub fn describe(&self, fluid: &str, kind: &str) -> String {
        let sat = match (self.t_min_c, self.t_max_c) {
            (Some(a), Some(b)) => format!(", saturation {a:.1} to {b:.1} °C"),
            _ => String::new(),
        };
        format!("{fluid} {kind} table: {:.0} to {:.0} kPa{sat}", self.p_min, self.p_max)
    }
}

/// True for the low-level errors of the property routines (flashes,
/// saturation, transport properties), as opposed to input checks.
fn is_property_error(e: &str) -> bool {
    ["FLSH", "SAT_P", "SATT", "SAT_T", "TRNPRP", "CPL", "CPV", "outside table", "out of table", "volume at P="]
        .iter()
        .any(|k| e.contains(k))
}

/// Rewords an engine error that comes from the property table: the state
/// left the table's range. Other errors are returned unchanged.
pub fn explain(e: String, tb: &Table, fluid: &str, kind: &str, hint: Option<String>) -> String {
    if !is_property_error(&e) {
        return e;
    }
    let r = table_range(tb);
    let range = r.describe(fluid, kind);
    let hint = hint.unwrap_or_else(|| default_hint(&e, r.p_min, r.p_max, kind == "evaporating").into());
    format!("A refrigerant state left the property table ({range}). {hint} Engine detail: {e}")
}

/// Pressure `p=…` quoted in an engine error, if any.
fn quoted_pressure(e: &str) -> Option<f64> {
    let i = e.find("p=")? + 2;
    let num: String = e[i..].chars().take_while(|c| c.is_ascii_digit() || matches!(c, '.' | '-' | 'e' | 'E')).collect();
    num.parse().ok()
}

/// Likely cause of a property-table error, from the routine that failed
/// and the pressure it was called at.
fn default_hint(e: &str, p_min: f64, p_max: f64, evaporating: bool) -> &'static str {
    if e.contains("target") || e.contains("outlet)") {
        return "The outlet target state could not be computed: check the outlet Tsat or pressure, and the superheat.";
    }
    match quoted_pressure(e) {
        Some(p) if p < p_min => {
            "The pressure fell below the table: pressure drop too large for the circuits (flow too high: lower it, or use more circuits)."
        }
        Some(p) if p > p_max => "The pressure rose above the table: saturation temperature too high for this table.",
        Some(_) if evaporating && e.contains("PHFLSH") => {
            "The refrigerant enthalpy went beyond the table at a pressure inside it: the vapor is superheated close to the air temperature (refrigerant flow too low, or air too hot for this table)."
        }
        _ => "Usually a pressure drop too large for the circuits (flow too high: lower it, or use more circuits), or a temperature outside the table.",
    }
}

#[cfg(test)]
mod hint_tests {
    use super::default_hint;

    #[test]
    fn hint_follows_the_cause() {
        assert!(default_hint("PHFLSH(section) (h=707.22, p=951.55): PHFLSH", 50.0, 1850.0, true).contains("flow too low"));
        assert!(default_hint("PHFLSH(section) (h=300, p=20.0): PHFLSH", 50.0, 1850.0, true).contains("below the table"));
        assert!(default_hint("TPFLSH target: TPFLSH-dx", 50.0, 1850.0, true).contains("superheat"));
    }
}
