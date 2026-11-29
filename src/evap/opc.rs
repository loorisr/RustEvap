//! Reading of the EVAP-COND input files: `EVAP.OPC` and `evset.txt`.
//!
//! The format is that of EVAP-COND: a mode line, then
//! `label, value` lines. The labels are stable; they are recognized by
//! substring to remain tolerant of spaces.

use std::fs;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Opc {
    pub mode: i32,
    pub air_t_c: f64,
    pub air_p_kpa: f64,
    pub rh: f64,
    pub p_in_kpa: Option<f64>,
    pub p_out_kpa: Option<f64>,
    pub t_sat_out_c: Option<f64>,
    pub sh_c: Option<f64>,
    pub t_sat_in_c: Option<f64>,
    /// Inlet superheat (or subcooling, opposite sign), mode 7.
    pub sh_in_c: Option<f64>,
    /// Target outlet quality (modes 2 and 4).
    pub x_out_target: Option<f64>,
    pub x_in: f64,
    pub m_ref_kg_h: f64,
}

fn value_after_sep(line: &str) -> Option<f64> {
    // The EVAP comment may contain a comma (`!1=Jung, 2=Thome`):
    // it must be removed before looking for the last separator, otherwise
    // `rsplit(',')` lands on the comma in the comment and the value is
    // lost (the correlator then stayed on the default Jung).
    let code = line.split('!').next().unwrap_or(line);
    let after = code.rsplit(',').next().unwrap_or(code);
    let after = after.rsplit(':').next().unwrap_or(after);
    after
        .split_whitespace()
        .next()
        .and_then(|s| s.parse::<f64>().ok())
}

pub fn parse_opc(txt: &str) -> Result<Opc, String> {
    let mut lines = txt.lines().map(|l| l.trim_end_matches('\r'));
    let mode = loop {
        match lines.next() {
            Some(l) if !l.trim().is_empty() => {
                break l
                    .trim()
                    .parse::<i32>()
                    .map_err(|_| "EVAP.OPC : mode invalide")?;
            }
            Some(_) => continue,
            None => return Err("EVAP.OPC vide".into()),
        }
    };
    let mut opc = Opc {
        mode,
        air_t_c: f64::NAN,
        air_p_kpa: 101.325,
        rh: f64::NAN,
        p_in_kpa: None,
        p_out_kpa: None,
        t_sat_out_c: None,
        sh_c: None,
        t_sat_in_c: None,
        sh_in_c: None,
        x_out_target: None,
        x_in: 0.2,
        m_ref_kg_h: f64::NAN,
    };
    // EVAP reads the `.opc` **by position** (the 32-character label is
    // ignored). We therefore apply the same rule when the number of values
    // matches the mode, with a fallback to the labels for old files
    // or modes whose order has not been decoded.
    let values: Vec<f64> = lines.filter_map(value_after_sep).collect();
    let positional = match (opc.mode, values.len()) {
        // air T, air P, RH, P_outlet, superheat, inlet quality, mass flow
        (1, 7) => Some(4),
        // air T, air P, RH, P_outlet, outlet_quality, inlet quality, mass flow
        (2, 7) => Some(5),
        // air T, air P, RH, Tsat_outlet, outlet_quality, inlet quality, mass flow
        (4, 7) => Some(6),
        // air T, air P, RH, Tsat_outlet, superheat, inlet quality, mass flow
        (3, 7) => Some(0),
        // air T, air P, RH, P_inlet, inlet quality, mass flow
        (5, 6) => Some(1),
        // air T, air P, RH, Tsat_inlet, inlet quality, mass flow
        (6, 6) => Some(2),
        // air T, air P, RH, Tsat_inlet, inlet_superheat,
        // Tsat_outlet, outlet_superheat, mass flow
        (7, 8) => Some(3),
        // air T, air P, RH, Tsat_outlet, superheat, inlet quality, mass flow
        (8, 7) => Some(0),
        _ => None,
    };
    match positional {
        Some(kind) => {
            opc.air_t_c = values[0];
            opc.air_p_kpa = values[1];
            opc.rh = values[2];
            match kind {
                0 => {
                    opc.t_sat_out_c = Some(values[3]);
                    opc.sh_c = Some(values[4]);
                    opc.x_in = values[5];
                    opc.m_ref_kg_h = values[6];
                }
                1 => {
                    opc.p_in_kpa = Some(values[3]);
                    opc.x_in = values[4];
                    opc.m_ref_kg_h = values[5];
                }
                2 => {
                    opc.t_sat_in_c = Some(values[3]);
                    opc.x_in = values[4];
                    opc.m_ref_kg_h = values[5];
                }
                3 => {
                    opc.t_sat_in_c = Some(values[3]);
                    opc.sh_in_c = Some(values[4]);
                    opc.t_sat_out_c = Some(values[5]);
                    opc.sh_c = Some(values[6]);
                    opc.m_ref_kg_h = values[7];
                }
                4 => {
                    opc.p_out_kpa = Some(values[3]);
                    opc.sh_c = Some(values[4]);
                    opc.x_in = values[5];
                    opc.m_ref_kg_h = values[6];
                }
                5 => {
                    opc.p_out_kpa = Some(values[3]);
                    opc.x_out_target = Some(values[4]);
                    opc.x_in = values[5];
                    opc.m_ref_kg_h = values[6];
                }
                6 => {
                    opc.t_sat_out_c = Some(values[3]);
                    opc.x_out_target = Some(values[4]);
                    opc.x_in = values[5];
                    opc.m_ref_kg_h = values[6];
                }
                _ => unreachable!(),
            }
        }
        None => {
            for line in txt.lines().map(|l| l.trim_end_matches('\r')) {
                let low = line.to_ascii_lowercase();
                let Some(v) = value_after_sep(line) else {
                    continue;
                };
                if low.contains("air inlet temperature") {
                    opc.air_t_c = v;
                } else if low.contains("air inlet pressure") {
                    opc.air_p_kpa = v;
                } else if low.contains("relative humidity") {
                    opc.rh = v;
                } else if low.contains("outlet sat") {
                    opc.t_sat_out_c = Some(v);
                } else if low.contains("outlet pressure") {
                    opc.p_out_kpa = Some(v);
                } else if low.contains("inlet pressure") {
                    opc.p_in_kpa = Some(v);
                } else if low.contains("inlet superheat") {
                    opc.sh_in_c = Some(v);
                } else if low.contains("superheat") {
                    opc.sh_c = Some(v);
                } else if low.contains("inlet sat") {
                    opc.t_sat_in_c = Some(v);
                } else if low.contains("inlet quality") {
                    opc.x_in = v;
                } else if low.contains("mass flow") {
                    opc.m_ref_kg_h = v;
                }
            }
        }
    }
    if !opc.air_t_c.is_finite() {
        return Err("EVAP.OPC : température d'air manquante".into());
    }
    if !opc.rh.is_finite() {
        return Err("EVAP.OPC : humidité relative manquante".into());
    }
    if !opc.m_ref_kg_h.is_finite() {
        return Err("EVAP.OPC : débit frigorigène manquant".into());
    }
    Ok(opc)
}

pub fn load_opc(path: &Path) -> Result<Opc, String> {
    let txt = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    parse_opc(&txt)
}

#[derive(Clone, Copy, Debug)]
pub struct EvSet {
    /// 1 = Jung, 2 = Thome.
    pub htc: i32,
    /// Air flow adjustment.
    pub airflow_adjust: bool,
    /// Number of sections per tube.
    pub n_sections: usize,
}

pub fn parse_evset(txt: &str) -> Result<EvSet, String> {
    let mut ev = EvSet {
        htc: 1,
        airflow_adjust: false,
        n_sections: 4,
    };
    for line in txt.lines() {
        let low = line.to_ascii_lowercase();
        let Some(v) = value_after_sep(line) else {
            continue;
        };
        if low.contains("htc evaporation") {
            ev.htc = v as i32;
        } else if low.contains("airflow adjust") {
            ev.airflow_adjust = v != 0.0;
        } else if low.contains("number of sections") {
            ev.n_sections = (v as usize).max(1);
        }
    }
    Ok(ev)
}

pub fn load_evset(path: &Path) -> Result<EvSet, String> {
    let txt = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    parse_evset(&txt)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn warm_opc() {
        let txt = std::fs::read_to_string("tests/data/warm/HX/EVAP.opc").expect("opc");
        let o = parse_opc(&txt).expect("parse");
        assert_eq!(o.mode, 3);
        assert!((o.air_t_c - 20.0).abs() < 1e-12);
        assert!((o.rh - 1.0).abs() < 1e-12);
        assert!((o.t_sat_out_c.unwrap() - 10.0).abs() < 1e-12);
        assert!((o.sh_c.unwrap() - 5.0).abs() < 1e-12);
        assert!((o.m_ref_kg_h - 311.2).abs() < 1e-12);
    }

    #[test]
    fn mode6_opc() {
        let txt = std::fs::read_to_string("tests/data/mode6.opc").expect("opc");
        let o = parse_opc(&txt).expect("parse");
        assert_eq!(o.mode, 6);
        assert!((o.t_sat_in_c.unwrap() + 20.0).abs() < 1e-12);
        assert!((o.x_in - 0.2).abs() < 1e-12);
    }

    #[test]
    fn mode7_positional_opc() {
        // The labels are ignored by EVAP: only the order counts
        // (air T/P/RH, Tsat_in, superheat_in, Tsat_out, superheat_out, m).
        let txt = "7\r\n\
                   foo,5\r\n\
                   bar,98.5\r\n\
                   baz,0.9\r\n\
                   q1,2\r\n\
                   q2,0\r\n\
                   q3,-12\r\n\
                   q4,5\r\n\
                   q5,150\r\n";
        let o = parse_opc(txt).expect("parse");
        assert_eq!(o.mode, 7);
        assert!((o.air_t_c - 5.0).abs() < 1e-12);
        assert!((o.air_p_kpa - 98.5).abs() < 1e-12);
        assert!((o.rh - 0.9).abs() < 1e-12);
        assert!((o.t_sat_in_c.unwrap() - 2.0).abs() < 1e-12);
        assert!((o.sh_in_c.unwrap()).abs() < 1e-12);
        assert!((o.t_sat_out_c.unwrap() + 12.0).abs() < 1e-12);
        assert!((o.sh_c.unwrap() - 5.0).abs() < 1e-12);
        assert!((o.m_ref_kg_h - 150.0).abs() < 1e-12);
    }

    #[test]
    fn mode8_positional_opc() {
        let txt = "8\r\n\
                   foo,5\r\n\
                   bar,98.5\r\n\
                   baz,0.9\r\n\
                   q1,-12\r\n\
                   q2,5\r\n\
                   q3,0.2\r\n\
                   q4,150\r\n";
        let o = parse_opc(txt).expect("parse");
        assert_eq!(o.mode, 8);
        assert!((o.t_sat_out_c.unwrap() + 12.0).abs() < 1e-12);
        assert!((o.sh_c.unwrap() - 5.0).abs() < 1e-12);
        assert!((o.x_in - 0.2).abs() < 1e-12);
        assert!((o.m_ref_kg_h - 150.0).abs() < 1e-12);
    }

    #[test]
    fn warm_evset() {
        let txt = std::fs::read_to_string("tests/data/warm/HX/evset.txt").expect("evset");
        let e = parse_evset(&txt).expect("parse");
        assert_eq!(e.htc, 1);
        assert!(!e.airflow_adjust);
        assert_eq!(e.n_sections, 4);
    }

    #[test]
    fn evset_comment_comma_keeps_thome() {
        // The comment contains a comma: the old `rsplit(',')`
        // returned the end of the comment and left htc at the default Jung.
        let txt = "HTC evaporation correlation    ,2\t!1=Jung, 2=Thome\r\n\
                   0=N, 1=Y for airflow adjust.   ,0\r\n\
                   Number of sections in a tube   ,6\r\n";
        let e = parse_evset(txt).expect("parse");
        assert_eq!(e.htc, 2);
        assert!(!e.airflow_adjust);
        assert_eq!(e.n_sections, 6);
    }
}
