//! EVAP 2D velocity file (`EVAP.vel`).
//!
//! (The example below keeps the tab separators of the real file.)
#![allow(clippy::tabs_in_doc_comments)]
//!
//! Format observed in `Coil1.vel` and `tests/data/warm/HX/EVAP.vel`:
//!
//! ```text
//! 1	!number of rows
//! 1	!number of columns
//! -1.00 , -1.00 , -1.000
//! ```
//!
//! The third column is the velocity (or a multiplier) associated with the
//! cell. The value `-1` means "default profile".

use std::fs;

/// 2D velocity profile.
#[derive(Clone, Debug, PartialEq)]
pub struct VelocityProfile {
    pub rows: usize,
    pub cols: usize,
    /// `(vx, vy, speed)` for each cell, row by row.
    pub values: Vec<(f64, f64, f64)>,
}

impl VelocityProfile {
    pub fn load(path: &str) -> Result<Self, String> {
        let txt = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        Self::parse(&txt)
    }

    pub fn parse(txt: &str) -> Result<Self, String> {
        let mut lines = txt
            .lines()
            .map(|l| l.trim_end_matches('\r'))
            .filter(|l| !l.trim().is_empty());
        let rows = parse_header(lines.next().ok_or("lignes manquantes")?, "rows")?;
        let cols = parse_header(lines.next().ok_or("colonnes manquantes")?, "columns")?;
        if rows == 0 || cols == 0 {
            return Err("profil de vitesse vide".into());
        }
        let mut values = Vec::with_capacity(rows * cols);
        for line in lines {
            let nums: Vec<f64> = line
                .split(',')
                .filter_map(|s| s.trim().parse().ok())
                .collect();
            if nums.len() < 3 {
                return Err(format!("ligne de vitesse invalide : {line}"));
            }
            values.push((nums[0], nums[1], nums[2]));
        }
        if values.len() != rows * cols {
            return Err(format!(
                "profil de vitesse : {} valeurs pour {}×{}",
                values.len(),
                rows,
                cols
            ));
        }
        Ok(Self { rows, cols, values })
    }

    /// Writes the EVAP format (CRLF line endings).
    pub fn to_vel(&self) -> String {
        let mut out = String::new();
        out.push_str(&format!("{}\t!number of rows\r\n", self.rows));
        out.push_str(&format!("{}\t!number of columns\r\n", self.cols));
        for (vx, vy, speed) in &self.values {
            out.push_str(&format!("{vx:.2} , {vy:.2} , {speed:.3}\r\n"));
        }
        out
    }

    /// Speed value of a cell, or `-1` if outside the profile.
    pub fn speed(&self, row: usize, col: usize) -> f64 {
        if row < self.rows && col < self.cols {
            self.values[row * self.cols + col].2
        } else {
            -1.0
        }
    }

    /// Default profile (one `-1` cell).
    pub fn default_profile() -> Self {
        Self {
            rows: 1,
            cols: 1,
            values: vec![(-1.0, -1.0, -1.0)],
        }
    }
}

fn parse_header(line: &str, what: &str) -> Result<usize, String> {
    let head = line.split('!').next().unwrap_or(line).trim();
    head.parse::<usize>()
        .map_err(|_| format!("nombre de {what} invalide : {line}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coil1_vel_roundtrip() {
        let txt = std::fs::read_to_string("Coil1.vel").expect("Coil1.vel");
        let p = VelocityProfile::parse(&txt).expect("parse");
        assert_eq!(p.rows, 1);
        assert_eq!(p.cols, 1);
        assert_eq!(p.speed(0, 0), -1.0);
        assert_eq!(p.to_vel().replace('\r', ""), txt.replace('\r', ""));
    }

    #[test]
    fn profile_2x3() {
        let txt = "2\t!number of rows\n3\t!number of columns\n\
                   0.0 , 0.0 , 0.500\n0.0 , 0.0 , 0.600\n0.0 , 0.0 , 0.700\n\
                   0.0 , 0.0 , 0.800\n0.0 , 0.0 , 0.900\n0.0 , 0.0 , 1.000\n";
        let p = VelocityProfile::parse(txt).expect("parse");
        assert_eq!(p.speed(1, 2), 1.0);
        assert_eq!(p.speed(2, 0), -1.0);
    }
}
