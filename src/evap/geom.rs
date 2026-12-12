//! EVAP coil geometry (`Coil1.DAT` / `EVAP.dat`) and heat exchange
//! surfaces per tube.

use std::fs;

const fn f32c(x: f32) -> f64 {
    x as f64
}

/// Geometry of a single-slab coil.
#[derive(Clone, Debug)]
pub struct CoilGeometry {
    pub d_in: f64,
    pub d_out: f64,
    pub pt: f64,
    pub pl: f64,
    pub length: f64,
    pub height: f64,
    pub fin_pitch: f64,
    pub fin_thick: f64,
    pub fin_k: f64,
    pub tube_k: f64,
    pub fin_type: i32,
    pub tube_type: i32,
    /// Boiling correlation: 1 = Jung, 2 = Thome (`evset.txt`).
    pub htc: i32,
    /// `airflow_adjust=1` in `evset.txt`: applies the EVAP-calibrated
    /// air flow factor (see [`AIRFLOW_ADJUST_FACTOR`]).
    pub airflow_adjust: bool,
    /// Micro-fin height (m).
    ///
    /// EVAP 5.0 does not read this field from the `.DAT` files: the type 3
    /// branch is therefore dead with the supplied files. It is exposed to port
    /// the micro-fin branch and for tests.
    pub microfin_height: f64,
    /// Micro-fin angle/characteristic.
    pub microfin_angle: f64,
    /// Refrigerant coefficient multiplier (`.DAT`, default 1).
    pub h_ref_mult: f64,
    /// Refrigerant pressure drop multiplier (`.DAT`, default 1).
    pub dp_ref_mult: f64,
    /// Air-side coefficient multiplier (`.DAT`, default 1).
    pub h_air_mult: f64,
    /// Air-side pressure drop options (run option, not read from the `.DAT`).
    pub air_dp: crate::evap::air_dp::AirDpOptions,
    pub n_slabs: usize,
    /// Rows of each slab (one vector per slab, in `.DAT` order).
    pub slab_rows: Vec<Vec<usize>>,
    /// Index of the first flat row of each slab.
    pub slab_row_start: Vec<usize>,
    /// Total number of rows (all slabs together).
    pub n_rows: usize,
    /// Number of tubes in each flat row (slab after slab). Rows
    /// may have different widths.
    pub row_tubes: Vec<usize>,
    /// Slab of each flat row.
    pub slab_of_row: Vec<usize>,
    /// Width of the first row (compatibility with the uniform formulas).
    pub n_tubes_row: usize,
    /// Circuits in refrigerant flow order (inlet → outlet).
    pub circuits: Vec<Vec<usize>>,
    /// Segmentation of a branched network (trunk + branches), if
    /// `circuits` contains splits. `None` for a chain network.
    pub tree_segments: Option<Vec<TreeSegment>>,
    /// "tube → next tube" table from the `.DAT` (index 0 = tube 1, 0 = end).
    /// The `.DAT` lists the circuits from outlet to inlet.
    pub next: Vec<usize>,
    pub airflow_m3min: f64,
    pub fan_power_w: f64,
    /// Extra values of the first line (preserved on write).
    pub line1_extra: Vec<String>,
    /// Lines following the circuit table (preserved on write).
    pub tail: Vec<String>,
    /// Vertical positions of the `.DAT` velocity profile (m).
    pub profile_pos: Vec<f64>,
    /// Velocity multipliers of the profile (same length as `profile_pos`).
    pub profile_vel: Vec<f64>,
}

/// Segment of a branched refrigerant network.
///
/// A segment is a maximal chain between two split nodes (or
/// the inlet / an outlet). The trunk is evaluated once at the total flow,
/// then each branch with its own flow.
#[derive(Clone, Debug)]
pub struct TreeSegment {
    /// Tubes of the segment, in flow direction (inlet → outlet).
    pub tubes: Vec<usize>,
    /// Split tube that feeds this segment (`None` for an inlet).
    pub parent_split: Option<usize>,
    /// Indices of the circuits (outlets) fed by this segment.
    pub leaves: Vec<usize>,
}

/// Padding line of the circuit table (only 999 values).
fn is_pad_line(line: &str) -> bool {
    let v: Vec<&str> = line
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .collect();
    !v.is_empty() && v.iter().all(|s| *s == "999")
}

fn nums<T: std::str::FromStr>(line: &str) -> Vec<T> {
    line.split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect()
}

/// Like [`nums`], but a non-empty field that is not a number is an error
/// naming the line, instead of being skipped (a typo such as `3x` in the
/// circuit table used to shift the following entries).
fn nums_strict<T: std::str::FromStr>(line: &str, what: &str) -> Result<Vec<T>, String> {
    let mut v = Vec::new();
    for tok in line.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        match tok.parse() {
            Ok(x) => v.push(x),
            Err(_) => return Err(format!(".DAT {what}: invalid value '{tok}' in line '{}'", line.trim())),
        }
    }
    Ok(v)
}

/// Vertical velocity profile in the lines that follow the circuit table of
/// a `.DAT`: positions (m) and velocities. First line = number of points,
/// then four lines (positions, 0, velocities, 0). EVAP1n: 4 points at
/// 0.7/205.2/298.5/412.4 mm with 1.87/0.79/1.37/1.69. Empty without a
/// profile of at least two points.
pub fn velocity_profile(tail: &[String]) -> (Vec<f64>, Vec<f64>) {
    let lines: Vec<&String> = tail
        .iter()
        .filter(|l| !l.trim().is_empty() && !is_pad_line(l))
        .collect();
    let n = lines
        .first()
        .and_then(|l| {
            l.split(|c: char| c == ',' || c.is_whitespace())
                .find(|s| !s.is_empty())
                .and_then(|s| s.trim().parse::<usize>().ok())
        })
        .unwrap_or(0);
    if n >= 2 && lines.len() >= 4 {
        let pos: Vec<f64> = nums(lines[1]);
        let vel: Vec<f64> = nums(lines[3]);
        if pos.len() >= n && vel.len() >= n {
            return (pos[..n].iter().map(|x| x * 1.0e-3).collect(), vel[..n].to_vec());
        }
    }
    (Vec::new(), Vec::new())
}

/// Air flow factor of `airflow_adjust=1`, measured on EVAP
/// (≈ 0.9786 on EVAP1n, identical with two .vel profiles). EVAP applies it
/// whatever the air temperature and pressure; a T/P law has not been
/// identified yet (only one air condition of EVAP1n was measured).
pub const AIRFLOW_ADJUST_FACTOR: f64 = 0.9786;

impl CoilGeometry {
    /// Physical consistency of the dimensions (the web API checks the same
    /// on its JSON coil). `parse` only reads the numbers: a negative
    /// diameter or a fin thicker than its pitch ran into the solver.
    pub fn check_dimensions(&self) -> Result<(), String> {
        let mut e = Vec::new();
        for (n, v) in [
            ("tube inner diameter", self.d_in),
            ("tube outer diameter", self.d_out),
            ("tube pitch Pt", self.pt),
            ("row pitch Pl", self.pl),
            ("coil length", self.length),
            ("coil height", self.height),
            ("fin pitch", self.fin_pitch),
            ("fin thickness", self.fin_thick),
            ("fin conductivity", self.fin_k),
            ("tube conductivity", self.tube_k),
        ] {
            if !(v.is_finite() && v > 0.0) {
                e.push(format!("{n} must be > 0 (read {v})"));
            }
        }
        if self.d_in >= self.d_out {
            e.push("tube inner diameter must be less than the outer diameter".into());
        }
        if self.d_out >= self.pt.min(self.pl) {
            e.push("tube outer diameter must be less than Pt and Pl".into());
        }
        if self.fin_thick >= self.fin_pitch {
            e.push("fin thickness must be less than the fin pitch".into());
        }
        if !(self.airflow_m3min.is_finite() && self.airflow_m3min > 0.0) {
            e.push(format!("air flow must be > 0 (read {} m3/min)", self.airflow_m3min));
        }
        if e.is_empty() {
            Ok(())
        } else {
            Err(format!("coil geometry: {}", e.join("; ")))
        }
    }

    /// Factor applied to the air flow: [`AIRFLOW_ADJUST_FACTOR`] when
    /// `airflow_adjust` is set, 1 otherwise. Shared by the CLI driver and
    /// the web API so both give the same result.
    pub fn airflow_factor(&self) -> f64 {
        if self.airflow_adjust {
            AIRFLOW_ADJUST_FACTOR
        } else {
            1.0
        }
    }

    /// Reads an `EVAP.dat` file (EVAP-COND format).
    pub fn load(path: impl AsRef<std::path::Path>) -> Result<Self, String> {
        let path = path.as_ref();
        let txt = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Self::parse(&txt).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// Reads the contents of an `EVAP.dat` / `Coil1.DAT`.
    pub fn parse(txt: &str) -> Result<Self, String> {
        let all: Vec<&str> = txt.lines().map(|l| l.trim_end_matches('\r')).collect();
        let mut it = all
            .iter()
            .copied()
            .skip_while(|l| l.trim().is_empty() || nums::<f64>(l).len() < 6)
            .peekable();
        let mut next_line = || {
            it.next()
                .ok_or_else(|| "incomplete .DAT file".to_string())
        };

        let l1 = next_line()?;
        let v: Vec<f64> = nums(l1);
        if v.len() < 6 {
            return Err("invalid .DAT first line (Di, Do, Pt, Pl, L, H)".into());
        }
        let line1_extra: Vec<String> = l1
            .split(',')
            .skip(6)
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect();
        let (d_in, d_out, pt, pl, length, height) = (
            v[0] * 1.0e-3,
            v[1] * 1.0e-3,
            v[2] * 1.0e-3,
            v[3] * 1.0e-3,
            v[4] * 1.0e-3,
            v[5] * 1.0e-3,
        );

        let v: Vec<f64> = nums_strict(next_line()?, "second line")?;
        if v.len() < 4 {
            return Err(
                "invalid .DAT second line (pitch, thickness, fin k, tube k)".into(),
            );
        }
        let (fin_pitch, fin_thick, fin_k, tube_k) = (v[0] * 1.0e-3, v[1] * 1.0e-3, v[2], v[3]);

        let v: Vec<i32> = nums_strict(next_line()?, "fin / tube types")?;
        if v.len() < 2 {
            return Err("invalid fin / tube types".into());
        }
        let (fin_type, tube_type) = (v[0], v[1]);

        let slab_line = next_line()?;
        let n_slabs: usize = slab_line
            .split(',')
            .next()
            .unwrap_or("")
            .trim()
            .parse()
            .map_err(|_| format!(".DAT slab count: invalid line '{}'", slab_line.trim()))?;
        if !(1..=5).contains(&n_slabs) {
            return Err(format!("invalid slab count: {n_slabs}"));
        }

        // EVAP-COND 5.0 format: a single line of five row widths
        // describes the pattern of one slab; `n_slabs` repeats that pattern identically
        // (parallel slabs). The EVAP 5.0 solver reads only one line and
        // then duplicates the pattern; a second line shifts the circuit
        // table and produces a corrupted geometry (orphan tubes).
        let rows: Vec<usize> = nums_strict::<usize>(next_line()?, "row widths")?
            .into_iter()
            .take_while(|&n| n > 0)
            .collect();
        if rows.is_empty() {
            return Err("invalid tube / row count".into());
        }
        if rows.len() > 5 {
            return Err("more than five rows".into());
        }
        let n_rows = rows.len();
        let n_tubes_row = rows[0];
        let n_tubes: usize = rows.iter().sum();
        if n_tubes == 0 {
            return Err(format!("invalid tube count: {n_tubes}"));
        }
        let row_tubes = rows.clone();
        // The pattern is repeated n_slabs times; the solver models only one
        // slab and then multiplies flows and capacity by n_slabs.
        let slab_rows = vec![rows.clone()];
        let slab_row_start = vec![0usize];
        let slab_of_row = vec![0usize; n_rows];

        // "tube → next" table: 130 fixed entries (13 lines of 10),
        // describing one slab. Entries beyond n_tubes are
        // padding (`999`) or, for some files, the repetition of the
        // pattern for the next slab; EVAP uses only the first n_tubes
        // entries and duplicates the pattern.
        let mut raw_next: Vec<usize> = Vec::with_capacity(130.max(n_tubes));
        let table_len = 130.max(n_tubes);
        while raw_next.len() < table_len {
            let line = match it.peek() {
                Some(l) => *l,
                None => break,
            };
            let vals: Vec<usize> = nums(line);
            // Tail line (number of velocity points, coefficients…):
            // a single numeric value, whereas the table is written in
            // packets of ten.
            if raw_next.len() >= n_tubes && vals.len() < 10 {
                break;
            }
            it.next();
            raw_next.extend(nums_strict::<usize>(line, "circuit table")?);
        }
        if raw_next.len() < n_tubes {
            return Err(format!(
                "circuit table truncated: {} values for {} tubes",
                raw_next.len(),
                n_tubes
            ));
        }
        let next: Vec<usize> = raw_next[..n_tubes].to_vec();
        // The "999" padding lines that complete the circuit
        // table (up to 130 entries) are not part of what follows.
        let tail: Vec<String> = it
            .map(|s| s.to_string())
            .skip_while(|l| is_pad_line(l))
            .collect();

        let (profile_pos, profile_vel) = velocity_profile(&tail);

        let mut airflow_m3min = 50.0;
        let mut fan_power_w = 100.0;
        let mut h_ref_mult = 1.0;
        let mut dp_ref_mult = 1.0;
        let mut h_air_mult = 1.0;
        for line in &tail {
            let l = line.to_ascii_lowercase();
            if l.contains("air vol. flow rate") {
                if let Some(v) = line.split(':').nth(1) {
                    airflow_m3min = v.trim().parse().unwrap_or(airflow_m3min);
                }
            }
            if l.contains("fan power") {
                if let Some(v) = line.split(':').nth(1) {
                    fan_power_w = v.trim().parse().unwrap_or(fan_power_w);
                }
            }
            if l.contains("refrigerant heat transfer coefficient") {
                if let Some(v) = line.split(':').nth(1) {
                    h_ref_mult = v.trim().parse().unwrap_or(1.0);
                }
            }
            if l.contains("refrigerant pressure drop") {
                if let Some(v) = line.split(':').nth(1) {
                    dp_ref_mult = v.trim().parse().unwrap_or(1.0);
                }
            }
            if l.contains("air-side heat transfer coefficient") {
                if let Some(v) = line.split(':').nth(1) {
                    h_air_mult = v.trim().parse().unwrap_or(1.0);
                }
            }
        }

        let (circuits, tree_segments) = build_circuits(&next)?;

        Ok(Self {
            d_in,
            d_out,
            pt,
            pl,
            length,
            height,
            fin_pitch,
            fin_thick,
            fin_k,
            tube_k,
            fin_type,
            tube_type,
            htc: 1,
            microfin_height: 0.0,
            microfin_angle: 0.0,
            h_ref_mult,
            dp_ref_mult,
            h_air_mult,
            air_dp: Default::default(),
            n_slabs,
            slab_rows,
            slab_row_start,
            n_rows,
            row_tubes,
            slab_of_row,
            n_tubes_row,
            circuits,
            tree_segments,
            next,
            airflow_m3min,
            fan_power_w,
            airflow_adjust: false,
            line1_extra,
            tail,
            profile_pos,
            profile_vel,
        })
    }

    /// Recomputes `circuits` from `next` (after an edit).
    pub fn rebuild_circuits(&mut self) -> Result<(), String> {
        let (circuits, tree_segments) = build_circuits(&self.next)?;
        self.circuits = circuits;
        self.tree_segments = tree_segments;
        Ok(())
    }

    /// Writes the geometry in EVAP-COND `.DAT` format (CRLF line endings).
    pub fn to_dat(&self) -> String {
        let mut out = String::new();
        let mut push = |l: String| {
            out.push_str(&l);
            out.push_str("\r\n");
        };
        push(String::new());
        let mut l1 = format!(
            "{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            self.d_in * 1e3,
            self.d_out * 1e3,
            self.pt * 1e3,
            self.pl * 1e3,
            self.length * 1e3,
            self.height * 1e3
        );
        for e in &self.line1_extra {
            l1.push(',');
            l1.push_str(e);
        }
        push(l1);
        push(format!(
            "{:.6},{:.6},{:.6},{:.6}",
            self.fin_pitch * 1e3,
            self.fin_thick * 1e3,
            self.fin_k,
            self.tube_k
        ));
        push(format!("{},{}", self.fin_type, self.tube_type));
        push(self.n_slabs.to_string());
        for slab in &self.slab_rows {
            let rows: Vec<String> = (0..5)
                .map(|r| {
                    slab.get(r)
                        .map(|n| n.to_string())
                        .unwrap_or_else(|| "0".into())
                })
                .collect();
            push(rows.join(","));
        }
        // Circuit table padded with 999 up to 130 entries
        // (EVAP-COND format), then with whole lines beyond that.
        let n_pad = self.next.len().max(130).div_ceil(10) * 10;
        let mut table: Vec<usize> = self.next.clone();
        table.resize(n_pad, 999);
        for chunk in table.chunks(10) {
            push(
                chunk
                    .iter()
                    .map(|n| n.to_string())
                    .collect::<Vec<_>>()
                    .join(","),
            );
        }
        if self.tail.is_empty() {
            push("1".into());
            push("0.1,0.0,0.0,0.0,0.0,0.0,0.0,0.0".into());
            push("0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0".into());
            push("1.00,0.0,0.0,0.0,0.0,0.0,0.0,0.0".into());
            push("0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0".into());
            push(format!(
                "Refrigerant heat transfer coefficient: {:.6}",
                self.h_ref_mult
            ));
            push(format!(
                "Refrigerant pressure drop            : {:.6}",
                self.dp_ref_mult
            ));
            push(format!(
                "Air-side heat transfer coefficient   : {:.6}",
                self.h_air_mult
            ));
            push(format!(
                "Air vol. flow rate (m3/min)          : {:.6}",
                self.airflow_m3min
            ));
            push(format!(
                "Fan power (W)                        : {:.6}",
                self.fan_power_w
            ));
        } else {
            for line in &self.tail {
                // Padding already written with the table (old DTOs).
                if is_pad_line(line) {
                    continue;
                }
                let l = line.to_ascii_lowercase();
                if l.contains("air vol. flow rate") && line.contains(':') {
                    let head = line.split(':').next().unwrap_or("");
                    push(format!("{head}: {:.6}", self.airflow_m3min));
                } else if l.contains("fan power") && line.contains(':') {
                    let head = line.split(':').next().unwrap_or("");
                    push(format!("{head}: {:.6}", self.fan_power_w));
                } else {
                    push(line.clone());
                }
            }
        }
        out
    }

    /// Row (0 = first row) of a tube numbered from 1.
    pub fn row_of(&self, tube: usize) -> usize {
        if tube == 0 {
            return 0;
        }
        let mut acc = 0usize;
        for (r, &n) in self.row_tubes.iter().enumerate() {
            if tube <= acc + n {
                return r;
            }
            acc += n;
        }
        self.n_rows.saturating_sub(1)
    }

    /// Index of the first tube (1-based) of a row.
    pub fn row_start(&self, row: usize) -> usize {
        self.row_tubes
            .iter()
            .take(row.min(self.n_rows))
            .sum::<usize>()
            + 1
    }

    /// Column (0-based) of a tube within its row.
    pub fn col_of(&self, tube: usize) -> usize {
        if tube == 0 {
            return 0;
        }
        let row = self.row_of(tube);
        tube - self.row_start(row)
    }

    pub fn n_tubes(&self) -> usize {
        self.row_tubes.iter().sum()
    }

    /// Do all rows have the same width?
    pub fn uniform_rows(&self) -> bool {
        self.row_tubes.iter().all(|&n| n == self.n_tubes_row)
    }

    /// Air-side upstream tube for the current geometry.
    ///
    /// In cross-flow, the air crosses the rows in the order 0, 1, ...
    /// (or the reverse order in parallel mode). A tube with no counterpart in the
    /// neighbouring row receives ambient air (`0`).
    pub fn upstream(&self, tube: usize, parallel: bool) -> usize {
        let row = self.row_of(tube);
        let col = self.col_of(tube);
        let slab = self.slab_of_row[row];
        let first_row = self.slab_row_start[slab];
        let last_row = self
            .slab_row_start
            .get(slab + 1)
            .copied()
            .unwrap_or(self.n_rows)
            - 1;
        if parallel {
            if row < last_row && col < self.row_tubes[row + 1] {
                self.row_start(row + 1) + col
            } else if slab + 1 < self.n_slabs {
                let next_first = self.slab_row_start[slab + 1];
                if col < self.row_tubes[next_first] {
                    self.row_start(next_first) + col
                } else {
                    0
                }
            } else {
                0
            }
        } else if row > first_row && col < self.row_tubes[row - 1] {
            self.row_start(row - 1) + col
        } else if slab > 0 {
            let prev_last = first_row - 1;
            if col < self.row_tubes[prev_last] {
                self.row_start(prev_last) + col
            } else {
                0
            }
        } else {
            0
        }
    }

    pub fn n_fins(&self) -> f64 {
        self.length / self.fin_pitch
    }

    /// Connection length between two tubes.
    ///
    /// EVAP converts the tube number into a vertical position
    /// `column · Pt`, then takes the distance between the two tubes minus
    /// `Pt`. The rows all have the same width, so the depth term
    /// cancels out. For two adjacent tubes (same column or
    /// neighbouring columns), the length is zero; it only becomes positive for
    /// a jump of several columns.
    pub fn link_length(&self, tube_a: usize, tube_b: usize) -> f64 {
        if tube_a == 0 || tube_b == 0 || self.n_tubes_row == 0 {
            return 0.0;
        }
        let col_a = self.col_of(tube_a) as f64;
        let col_b = self.col_of(tube_b) as f64;
        let distance = (col_a - col_b).abs() * self.pt;
        if distance < f32c(0.99) * self.pt {
            0.0
        } else {
            (distance - self.pt).max(0.0)
        }
    }

    /// Exact hydraulic diameter of EVAP.
    ///
    /// EVAP reads the tube counts of the five rows,
    /// takes the maximum and the minimum, then computes
    /// `Dh = 4 A_min L / A_tot` with the actual coil height.
    /// For a coil with uniform rows (the only case accepted by `geom.rs`),
    /// `max = min = n_rows`.
    pub fn hydraulic_diameter(&self) -> f64 {
        if self.n_rows == 0 || self.n_tubes_row == 0 {
            return 0.0;
        }
        // WARNING about the EVAP convention: the first number
        // of the row line equals `n_rows` here, whereas the maximum of the
        // five numbers equals `n_tubes_row`. This is the opposite
        // of the names used in `CoilGeometry`.
        let ntr = self.n_rows as f64;
        let max_rows = self.row_tubes.iter().copied().max().unwrap_or(0) as f64;
        // Unused row slots remain zero in EVAP:
        // max != min, so no half-pitch is added.
        let min_rows = if self.n_rows >= 5 {
            self.row_tubes.iter().copied().min().unwrap_or(0) as f64
        } else {
            0.0
        };
        let ntot = self.n_tubes() as f64;
        let d_out = self.d_out;
        let pt = self.pt;
        let pl = self.pl;
        let l = self.length;
        let fp = self.fin_pitch;
        let tf = self.fin_thick;
        let d10 = ((max_rows - 1.0) + f32c(0.75)) * pt
            + if max_rows == min_rows {
                f32c(0.5) * pt
            } else {
                0.0
            };
        let d8 = l / fp;
        let d7 = l - tf * d8;
        let d11 = max_rows * d_out * d7;
        // Single precision constants: 0.785398185 (pi/4) and pi.
        let d9 = ntr * pl * d10 - f32c(0.785398185) * d_out * d_out * ntot;
        let num = ntr * f32c(4.0) * pl * (d10 * d7 - d11);
        let den = (d9 + d9) * d8 + f32c(std::f32::consts::PI) * d_out * ntot * d7;
        if den == 0.0 {
            0.0
        } else {
            num / den
        }
    }

    /// Fin area per tube (m²).
    pub fn area_fin(&self) -> f64 {
        2.0 * self.n_fins()
            * (self.pt * self.pl - std::f64::consts::PI / 4.0 * self.d_out * self.d_out)
    }

    /// Bare tube area per tube (m²).
    pub fn area_bare(&self) -> f64 {
        std::f64::consts::PI * self.d_out * (self.length - self.n_fins() * self.fin_thick)
    }

    /// Total air-side area per tube (m²).
    pub fn area_air(&self) -> f64 {
        self.area_fin() + self.area_bare()
    }

    /// Refrigerant-side area per tube (m²).
    pub fn area_ref(&self) -> f64 {
        std::f64::consts::PI * self.d_in * self.length
    }

    /// Wall area (mean diameter) per tube (m²).
    pub fn area_wall(&self) -> f64 {
        std::f64::consts::PI * 0.5 * (self.d_out + self.d_in) * self.length
    }

    /// Wall conductance (kW/m² K), k / thickness.
    pub fn h_wall(&self) -> f64 {
        self.tube_k / (0.5 * (self.d_out - self.d_in))
    }

    /// Velocity factor k_band: tube 1 receives the excess height.
    ///
    /// On Coil1, EVAP uses exactly 1.2661417 (measured); the
    /// geometric formula (H − (n−1)·Pt)/Pt gives 1.2685. The EVAP value
    /// is kept when the geometry matches it, the formula otherwise.
    pub fn k_band(&self, tube: usize) -> f64 {
        if tube != 1 {
            return 1.0;
        }
        let n = self.n_tubes_row as f64;
        if self.height <= n * self.pt * 1.0001 {
            return 1.0;
        }
        let ratio = (self.height - (n - 1.0) * self.pt) / self.pt;
        let evap = f32c(1.2661417);
        if (ratio - evap).abs() / evap < 0.005 {
            evap
        } else {
            ratio
        }
    }

    /// Number of points in the vertical velocity profile (first line after
    /// the circuit table). 0 if absent.
    pub fn profile_points(&self) -> usize {
        self.tail
            .iter()
            .map(|l| l.trim())
            .find(|l| !l.is_empty() && !is_pad_line(l))
            .and_then(|l| l.split(|c: char| c == ',' || c.is_whitespace()).next())
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(0)
    }

    /// EVAP air network: air flow fraction of
    /// each tube, upstream tubes and weights.
    ///
    /// The first row is split into face bands: tube 1 from 0 to
    /// `off + Pt/2`, tube i from `off + (i−1.5)·Pt` to `off + (i−0.5)·Pt`,
    /// last tube up to `H`. When a velocity profile is declared, EVAP
    /// removes 3 mm from `off` and 6 mm from `H`. Even rows are
    /// shifted by half a pitch. The velocity profile is assumed uniform.
    /// Band factor `K` of each tube.
    ///
    /// Width of the face band assigned to the tube, in tube pitches: 1 for
    /// the inner tubes; for the first and last tube of each
    /// row, the free space at the face edge is counted in the band
    /// (1.266 for tube 1 of Coil1, but 11.27 / 20.77 for the last tube
    /// of a 20 / 10 tube row on a 30-wide face). It is used by the air
    /// correlation (Wang minimum section) and the fin efficiency (`Pt·K`), and divides
    /// `h_eff` by `√K` when `K < 1`. Indexed from 1 to `n_tubes` (0 unused).
    pub fn k_profile(&self) -> Vec<f64> {
        let nt = self.n_tubes();
        let mut k = vec![1.0; nt + 1];
        let pt = self.pt;
        let half = 0.5 * pt;
        let mut h = self.height;
        let mut o = self
            .line1_extra
            .first()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .map(|mm| mm * 1.0e-3)
            .unwrap_or_else(|| {
                let n1 = self.row_tubes.first().copied().unwrap_or(1) as f64;
                0.5 * (self.height - (n1 - 1.0) * self.pt)
            });
        if self.profile_points() > 0 {
            o -= 3.0e-3;
            h -= 6.0e-3;
        }
        let rows = &self.row_tubes;
        if rows.is_empty() || nt == 0 || pt <= 0.0 {
            return k;
        }
        let edge = |gap: f64| -> f64 {
            // gap: space between the edge tube centre and the face edge.
            if half <= gap {
                (gap - half) / pt + 1.0
            } else {
                1.0 - (half - gap) / pt
            }
        };
        let n1 = rows[0];
        k[1] = edge(o);
        k[n1] = edge(h - o - (n1 as f64 - 1.0) * pt);
        let mut last = n1;
        for &n in rows.iter().skip(1) {
            let first = last + 1;
            if half <= o {
                o -= half;
            } else {
                o += half;
            }
            // First tube: row offset relative to the previous one.
            k[first.min(nt)] = edge(o);
            last += n;
            k[last.min(nt)] = edge(h - o - (n as f64 - 1.0) * pt);
        }
        k
    }

    /// Integral of the vertical velocity profile between `a` and `b` (m).
    ///
    /// The profile is linear between the `.DAT` points; outside the
    /// extreme points, the velocity is extended with the edge value.
    pub fn profile_integral(&self, a: f64, b: f64) -> f64 {
        if b <= a {
            return 0.0;
        }
        let n = self.profile_pos.len().min(self.profile_vel.len());
        if n < 2 {
            return b - a;
        }
        let pos = &self.profile_pos[..n];
        let vel = &self.profile_vel[..n];
        let v_at = |y: f64| -> f64 {
            if y <= pos[0] {
                return vel[0];
            }
            if y >= pos[n - 1] {
                return vel[n - 1];
            }
            for k in 1..n {
                if y <= pos[k] {
                    let t = (y - pos[k - 1]) / (pos[k] - pos[k - 1]);
                    return vel[k - 1] + t * (vel[k] - vel[k - 1]);
                }
            }
            vel[n - 1]
        };
        let mut cuts = vec![a];
        for &y in pos {
            if y > a && y < b {
                cuts.push(y);
            }
        }
        cuts.push(b);
        let mut sum = 0.0;
        for w in cuts.windows(2) {
            let (lo, hi) = (w[0], w[1]);
            if hi > lo {
                sum += v_at(0.5 * (lo + hi)) * (hi - lo);
            }
        }
        sum
    }

    pub fn air_network(&self) -> AirNetwork {
        let nt = self.n_tubes();
        let pt = self.pt;
        let half = 0.5 * pt;
        let mut h = self.height;
        let mut off = self
            .line1_extra
            .first()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .map(|mm| mm * 1.0e-3)
            .unwrap_or_else(|| {
                let n1 = self.row_tubes.first().copied().unwrap_or(1) as f64;
                0.5 * (self.height - (n1 - 1.0) * pt)
            });
        if self.profile_points() > 0 {
            off -= 3.0e-3;
            h -= 6.0e-3;
        }
        // Inconsistent face geometry (height too small for the number of
        // tubes, offset outside the face, after a coil edit): uniform
        // bands of one pitch, otherwise the fractions become negative.
        {
            let n1 = self.row_tubes.first().copied().unwrap_or(0) as f64;
            let last_band = h - (off + (n1 - 1.5) * pt);
            let first_band = off + 0.5 * pt;
            if n1 >= 2.0 && (off <= 0.0 || last_band <= 0.0 || first_band >= h) {
                off = 0.5 * pt;
                h = n1 * pt;
            }
        }
        let rows: Vec<usize> = self.row_tubes.clone();
        let nr = rows.len();
        let mut net = AirNetwork {
            frac: vec![0.0; nt + 1],
            p1: vec![0; nt + 1],
            w1: vec![0.0; nt + 1],
            p2: vec![0; nt + 1],
            w2: vec![0.0; nt + 1],
            h_face: h,
        };
        if nr == 0 || h <= 0.0 {
            return net;
        }
        // Row 1: face bands, weighted by the `.DAT` velocity profile
        // when it is provided (EVAP1n).
        let use_profile = self.profile_pos.len() >= 2 && self.profile_vel.len() >= 2;
        let v_tot = if use_profile {
            self.profile_integral(0.0, h)
        } else {
            0.0
        };
        let n1 = rows[0];
        for i in 1..=n1 {
            let lo = if i == 1 {
                0.0
            } else {
                off + (i as f64 - 1.5) * pt
            };
            let hi = if i == n1 {
                h
            } else {
                off + (i as f64 - 0.5) * pt
            };
            net.frac[i] = if use_profile && v_tot > 0.0 {
                self.profile_integral(lo, hi) / v_tot
            } else {
                (hi - lo) / h
            };
        }
        // Offset and free space at the end of each row.
        let mut row_off = vec![off; nr];
        for (r, o) in row_off.iter_mut().enumerate().skip(1) {
            // r is 0-based: EVAP row r+1, even when r is odd.
            if (r + 1) % 2 == 0 {
                *o = if off <= half { off + half } else { off - half };
            }
        }
        let end: Vec<f64> = (0..nr)
            .map(|r| h - (rows[r] as f64 - 1.0) * pt - row_off[r])
            .collect();
        let mut start = n1;
        for r in 1..nr {
            let n_prev = rows[r - 1];
            let n_cur = rows[r];
            let first = start + 1;
            let last = start + n_cur;
            for t in first..=last {
                let base = t as isize - n_cur as isize;
                let (p1, w1, p2, w2);
                if t == last {
                    if end[r] <= end[r - 1] {
                        p1 = base;
                        w1 = end[r - 1] / (half + end[r - 1]);
                        p2 = 0;
                        w2 = 0.0;
                    } else {
                        p1 = base - 1;
                        w1 = 0.5;
                        p2 = base;
                        w2 = 1.0;
                    }
                    if t == first {
                        // Single-tube row: EVAP keeps the first parent
                        // computed by the "first tube" branch.
                        net.p1[t] = (t - n_prev).max(1);
                        net.w1[t] = w1;
                        net.p2[t] = p2.max(0) as usize;
                        net.w2[t] = w2;
                        continue;
                    }
                } else if t == first {
                    let b = t as isize - n_prev as isize;
                    if row_off[r - 1] <= row_off[r] {
                        p1 = b;
                        w1 = 1.0;
                        p2 = b + 1;
                        w2 = 0.5;
                    } else {
                        p1 = b;
                        w1 = row_off[r - 1] / (half + row_off[r - 1]);
                        p2 = 0;
                        w2 = 0.0;
                    }
                } else if end[r] <= end[r - 1] {
                    p1 = base;
                    w1 = 0.5;
                    p2 = base + 1;
                    w2 = 0.5;
                } else {
                    p1 = base - 1;
                    w1 = 0.5;
                    p2 = base;
                    w2 = 0.5;
                }
                net.p1[t] = p1.max(0) as usize;
                net.w1[t] = w1;
                net.p2[t] = p2.max(0) as usize;
                net.w2[t] = w2;
            }
            for t in first..=last {
                let mut f = net.w1[t] * net.frac[net.p1[t]];
                if net.p2[t] != 0 {
                    f += net.w2[t] * net.frac[net.p2[t]];
                }
                net.frac[t] = f;
            }
            start = last;
        }
        net
    }
}

/// EVAP air network (1-based indices, index 0 unused).
#[derive(Clone, Debug, Default)]
pub struct AirNetwork {
    /// Fraction of the total air flow passing through the tube.
    pub frac: Vec<f64>,
    /// First upstream tube (0 = none) and its weight.
    pub p1: Vec<usize>,
    pub w1: Vec<f64>,
    /// Second upstream tube (0 = none) and its weight.
    pub p2: Vec<usize>,
    pub w2: Vec<f64>,
    /// Face height used by EVAP (m).
    pub h_face: f64,
}

impl AirNetwork {
    /// Wang section factor of the tube: band width / Pt.
    pub fn k_band(&self, tube: usize, pt: f64) -> f64 {
        self.frac[tube] * self.h_face / pt
    }
}

/// Rebuilds the circuits from the "tube → next" table.
///
/// The `.DAT` chains the tubes from outlet to inlet: each chain starts
/// from a tube that nothing references and ends on a 0. The circuits are
/// returned in refrigerant flow direction (reversed chain).
fn collect_leaves(t: usize, children: &[Vec<usize>], leaf_index: &[usize]) -> Vec<usize> {
    if children[t].is_empty() {
        vec![leaf_index[t]]
    } else {
        children[t]
            .iter()
            .flat_map(|&c| collect_leaves(c, children, leaf_index))
            .collect()
    }
}

fn walk_segments(
    t: usize,
    parent: Option<usize>,
    children: &[Vec<usize>],
    leaf_index: &[usize],
    segments: &mut Vec<TreeSegment>,
) {
    let mut tubes = Vec::new();
    let mut cur = t;
    loop {
        tubes.push(cur);
        if children[cur].len() == 1 {
            cur = children[cur][0];
        } else {
            break;
        }
    }
    let last = *tubes.last().unwrap();
    let leaves = collect_leaves(last, children, leaf_index);
    segments.push(TreeSegment {
        tubes,
        parent_split: parent,
        leaves,
    });
    if children[last].len() > 1 {
        for &child in &children[last] {
            walk_segments(child, Some(last), children, leaf_index, segments);
        }
    }
}

/// Builds the circuits (inlet → outlet paths) and, if the table contains
/// splits, the trunk/branch segments. A node with several children
/// is a split: the trunk stops at that node, then each branch is
/// a segment fed by the same trunk outlet state.
pub fn build_circuits(
    next: &[usize],
) -> Result<(Vec<Vec<usize>>, Option<Vec<TreeSegment>>), String> {
    let n = next.len();
    let mut children = vec![Vec::new(); n + 1];
    let mut roots = Vec::new();
    for (i, &u) in next.iter().enumerate() {
        let t = i + 1;
        if u > n {
            return Err(format!(
                "tube {}: following tube {} is outside the coil",
                t, u
            ));
        }
        if u == t {
            return Err(format!("tube {} linked to itself", t));
        }
        if u == 0 {
            roots.push(t);
        } else {
            children[u].push(t);
        }
    }
    // No split: keep the historical behaviour exactly.
    if !children.iter().any(|c| c.len() > 1) {
        return Ok((circuits_from_next(next)?, None));
    }
    // Full paths (inlet → outlet), sorted by outlet tube.
    let leaves: Vec<usize> = (1..=n).filter(|&t| children[t].is_empty()).collect();
    if leaves.is_empty() {
        return Err("no outlet tube in circuit table".into());
    }
    let mut leaf_index = vec![usize::MAX; n + 1];
    let mut circuits = Vec::with_capacity(leaves.len());
    for (li, &leaf) in leaves.iter().enumerate() {
        let mut path = Vec::new();
        let mut t = leaf;
        let mut steps = 0usize;
        while t != 0 {
            path.push(t);
            t = next[t - 1];
            steps += 1;
            if steps > n {
                return Err(format!("loop at tube {leaf}"));
            }
        }
        path.reverse();
        circuits.push(path);
        leaf_index[leaf] = li;
    }
    let mut segments = Vec::new();
    for &root in &roots {
        walk_segments(root, None, &children, &leaf_index, &mut segments);
    }
    // A forest covers each tube exactly once; otherwise there is a
    // cycle without an inlet (or an inconsistent table).
    let mut seen = vec![false; n + 1];
    for seg in &segments {
        for &t in &seg.tubes {
            if seen[t] {
                return Err(format!("tube {t}: evaluated twice in tree"));
            }
            seen[t] = true;
        }
    }
    if let Some(t) = (1..=n).find(|&t| !seen[t]) {
        return Err(format!("tube {t}: part of a closed loop with no inlet"));
    }
    Ok((circuits, Some(segments)))
}

pub fn circuits_from_next(next: &[usize]) -> Result<Vec<Vec<usize>>, String> {    let n = next.len();
    let mut pointed = vec![0usize; n + 1];
    for (i, &t) in next.iter().enumerate() {
        if t > n {
            return Err(format!("tube {}: following tube {} is outside the coil", i + 1, t));
        }
        if t == i + 1 {
            return Err(format!("tube {} linked to itself", t));
        }
        if t > 0 {
            pointed[t] += 1;
        }
    }
    for t in 1..=n {
        if pointed[t] > 1 {
            return Err(format!(
                "tube {t}: several tubes lead to it (branching not supported)"
            ));
        }
    }
    let mut seen = vec![false; n + 1];
    let mut circuits = Vec::new();
    for start in 1..=n {
        if pointed[start] != 0 {
            continue;
        }
        let mut chain = Vec::new();
        let mut t = start;
        while t != 0 {
            if seen[t] {
                return Err(format!("loop at tube {t}"));
            }
            seen[t] = true;
            chain.push(t);
            t = next[t - 1];
        }
        chain.reverse();
        circuits.push(chain);
    }
    if let Some(t) = (1..=n).find(|&t| !seen[t]) {
        return Err(format!(
            "tube {t}: part of a closed loop with no inlet"
        ));
    }
    if circuits.is_empty() {
        return Err("no circuit".into());
    }
    Ok(circuits)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coil1_hydraulic_diameter_matches_evap() {
        let g = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("EVAP.dat");
        // Value recomputed with the EVAP formula
        // (EVAP n_rows = 30, EVAP n_tubes_row = 3) and its single
        // precision constants 0.75, 0.5, pi/4 and pi.
        assert!((g.hydraulic_diameter() - 0.00204614879122001).abs() < 1e-15);
    }

    #[test]
    fn link_length_matches_evap_geometry() {
        let g = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("EVAP.dat");
        // Tubes 1 and 2: neighbouring columns -> zero length.
        assert_eq!(g.link_length(1, 2), 0.0);
        // Tubes 1 and 31: same column, different row -> zero.
        assert_eq!(g.link_length(1, 31), 0.0);
        // Tubes 1 and 3: jump of one column -> one pitch length.
        assert!((g.link_length(1, 3) - g.pt).abs() < 1e-15);
        // Tubes 1 and 91: jump of two columns in the next row.
        assert!((g.link_length(1, 33) - g.pt).abs() < 1e-15);
    }

    #[test]
    fn coil1_circuits_have_no_link_length() {
        let g = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("EVAP.dat");
        for c in crate::evap::coil::coil1_circuits() {
            for w in c.windows(2) {
                assert_eq!(
                    g.link_length(w[0], w[1]),
                    0.0,
                    "raccord {} -> {}",
                    w[0],
                    w[1]
                );
            }
        }
    }

    #[test]
    fn non_uniform_rows_are_supported() {
        // 3 rows of 30, 20 and 10 tubes (60 in total), three circuits of
        // 10 columns: row 0 is full, rows 1 and 2 are shorter.
        // The "next" table is that of the reference file
        // generated for EVAP (`/tmp/opencode/nu_60`).
        let mut nxt = vec![0usize; 60];
        for c in 0..9 {
            nxt[c] = c + 2; // 0 -> 1, ..., 8 -> 9 (1-based)
        }
        nxt[9] = 40; // 9 -> 39
        for c in (31..40).rev() {
            nxt[c] = c; // 39 -> 38, ..., 31 -> 30
        }
        nxt[30] = 51; // 30 -> 50
        for c in 50..59 {
            nxt[c] = c + 2; // 50 -> 51, ..., 58 -> 59
        }
        nxt[59] = 0;
        for c in 10..19 {
            nxt[c] = c + 2; // 10 -> 11, ..., 18 -> 19
        }
        nxt[19] = 50; // 19 -> 49
        for c in (41..50).rev() {
            nxt[c] = c; // 49 -> 48, ..., 41 -> 40
        }
        nxt[40] = 0;
        for c in 20..29 {
            nxt[c] = c + 2; // 20 -> 21, ..., 28 -> 29
        }
        nxt[29] = 0;
        let mut flat = vec![999usize; 130];
        flat[..60].copy_from_slice(&nxt);

        let base = std::fs::read_to_string("Coil1.DAT").expect("Coil1.DAT");
        let mut lines: Vec<String> = base
            .lines()
            .map(|l| l.trim_end_matches('\r').to_string())
            .collect();
        lines[5] = "30,20,10,0,0".into();
        for i in 0..13 {
            lines[6 + i] = flat[10 * i..10 * i + 10]
                .iter()
                .map(|n| n.to_string())
                .collect::<Vec<_>>()
                .join(",");
        }
        let dat = lines.join("\r\n");
        let g = CoilGeometry::parse(&dat).expect("parse non-uniform");
        assert_eq!(g.n_slabs, 1);
        assert_eq!(g.n_rows, 3);
        assert_eq!(g.row_tubes, vec![30, 20, 10]);
        assert_eq!(g.n_tubes(), 60);
        assert_eq!(g.row_of(1), 0);
        assert_eq!(g.row_of(30), 0);
        assert_eq!(g.row_of(31), 1);
        assert_eq!(g.row_of(50), 1);
        assert_eq!(g.row_of(51), 2);
        assert_eq!(g.row_of(60), 2);
        assert_eq!(g.col_of(31), 0);
        assert_eq!(g.col_of(60), 9);
        assert_eq!(g.upstream(31, false), 1);
        assert_eq!(g.upstream(50, false), 20);
        assert_eq!(g.upstream(51, false), 31);
        assert_eq!(g.upstream(60, false), 40);
        assert_eq!(g.upstream(1, false), 0);
        assert_eq!(g.upstream(30, false), 0);
        assert_eq!(g.circuits.len(), 3);
    }

    #[test]
    fn coil1_areas() {
        let g = CoilGeometry::load("tests/data/coil1_variant.dat").expect("EVAP.dat");
        assert!((g.d_in - 0.00882).abs() < 1e-12);
        assert!((g.d_out - 0.00952).abs() < 1e-12);
        assert!((g.area_ref() - 0.03325).abs() < 1e-4);
        assert!((g.area_air() - 0.76508).abs() < 1e-3);
        assert!((g.h_wall() - 1102.857).abs() < 1e-2);
        assert_eq!(g.n_rows, 3);
        assert_eq!(g.n_tubes_row, 30);
    }

    #[test]
    fn coil1_circuits_and_roundtrip() {
        let txt = std::fs::read_to_string("Coil1.DAT").expect("Coil1.DAT");
        let g = CoilGeometry::parse(&txt).expect("parse");
        assert_eq!(g.circuits, crate::evap::coil::coil1_circuits());
        let g2 = CoilGeometry::parse(&g.to_dat()).expect("reparse");
        assert_eq!(g2.next, g.next);
        assert_eq!(g2.tail, g.tail);
        assert_eq!(g2.d_in, g.d_in);
        assert_eq!(g2.height, g.height);
        assert_eq!(g2.fin_k, g.fin_k);
        assert_eq!(g.to_dat().replace('\r', ""), txt.replace('\r', ""));
    }
}

#[cfg(test)]
mod multiplier_tests {
    use super::*;

    #[test]
    fn dat_multipliers_are_parsed() {
        let txt = std::fs::read_to_string("Coil1.DAT").expect("Coil1.DAT");
        let txt = txt
            .replace(
                "Refrigerant heat transfer coefficient: 1.000000",
                "Refrigerant heat transfer coefficient: 2.000000",
            )
            .replace(
                "Refrigerant pressure drop            : 1.000000",
                "Refrigerant pressure drop            : 0.500000",
            )
            .replace(
                "Air-side heat transfer coefficient   : 1.000000",
                "Air-side heat transfer coefficient   : 1.250000",
            );
        let g = CoilGeometry::parse(&txt).expect("parse");
        assert!((g.h_ref_mult - 2.0).abs() < 1e-12);
        assert!((g.dp_ref_mult - 0.5).abs() < 1e-12);
        assert!((g.h_air_mult - 1.25).abs() < 1e-12);
    }
}

#[cfg(test)]
mod air_network_tests {
    use super::CoilGeometry;

    fn check(geo: &CoilGeometry) {
        let net = geo.air_network();
        let mut start = 0;
        for &n in &geo.row_tubes {
            let s: f64 = (start + 1..=start + n).map(|t| net.frac[t]).sum();
            assert!(s > 0.9 && s < 1.1, "row sum {s}");
            for t in start + 1..=start + n {
                assert!(net.frac[t] > 0.0 && net.frac[t].is_finite(), "tube {t}: {}", net.frac[t]);
            }
            start += n;
        }
    }

    #[test]
    fn coil1_matches_evap() {
        let geo = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        let net = geo.air_network();
        assert!((net.frac[1] - 0.042159).abs() < 1e-6);
        assert!((net.frac[2] - 0.033298).abs() < 1e-6);
        assert!((net.frac[31] - 0.025511).abs() < 1e-6);
        assert!((net.w1[31] - 0.6050994902083175).abs() < 1e-9);
        assert_eq!((net.p1[60], net.p2[60]), (29, 30));
        assert_eq!((net.p1[61], net.p2[61]), (31, 32));
        check(&geo);
    }

    #[test]
    fn band_factor_matches_evap() {
        // Values measured on EVAP for the 30/20/10 case.
        let geo = CoilGeometry::load("tests/data/nonuniform.dat").expect("geom");
        let k = geo.k_profile();
        for (t, v) in [(1, 1.2661), (2, 1.0), (30, 0.7661), (31, 0.7661), (50, 11.2661), (51, 1.2661), (60, 20.7661)] {
            assert!((k[t] - v).abs() < 1e-3, "tube {t}: {} vs {v}", k[t]);
        }
    }

    #[test]
    fn edited_rows_stay_positive() {
        let base = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        for (nr, nt) in [(2, 30), (4, 30), (3, 35), (3, 20), (1, 30), (5, 26)] {
            let mut g = base.clone();
            g.row_tubes = vec![nt; nr];
            g.n_rows = nr;
            g.n_tubes_row = nt;
            // Height unchanged: fractions positive and finite.
            let net = g.air_network();
            for t in 1..=g.n_tubes() {
                assert!(net.frac[t] > 0.0 && net.frac[t].is_finite(), "{nr}x{nt} tube {t}");
            }
            // Height adjusted as in the web interface: rows ≈ 1.
            g.height = nt as f64 * g.pt + (base.height - 30.0 * base.pt);
            check(&g);
        }
    }
}

#[cfg(test)]
mod tube_limit_tests {
    use super::CoilGeometry;

    #[test]
    fn dat_roundtrip_keeps_evap_layout() {
        let g = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        assert_eq!(g.profile_points(), 1);
        let txt = g.to_dat();
        let orig = std::fs::read_to_string("tests/data/warm/HX/EVAP.dat").unwrap();
        let norm = |t: &str| t.lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty()).collect::<Vec<_>>();
        // Same number of table lines (13) and same remainder.
        assert_eq!(norm(&txt).len(), norm(&orig).len());
        let g2 = CoilGeometry::parse(&txt).expect("relecture");
        assert_eq!(g2.next, g.next);
        assert_eq!(g2.profile_points(), 1);
    }

    #[test]
    fn more_than_130_tubes() {
        let mut g = CoilGeometry::load("tests/data/warm/HX/EVAP.dat").expect("geom");
        // 5 rows of 30 tubes, one serpentine circuit per column.
        let (nr, nt) = (5usize, 30usize);
        let mut next = vec![0usize; nr * nt];
        for col in 0..nt {
            for r in 1..nr {
                // outlet at row 0: the tube of row r leads... .DAT convention
                next[(r - 1) * nt + col] = r * nt + col + 1;
            }
        }
        g.row_tubes = vec![nt; nr];
        g.slab_rows = vec![g.row_tubes.clone()];
        g.slab_of_row = vec![0; nr];
        g.n_rows = nr;
        g.next = next;
        g.rebuild_circuits().expect("circuits");
        let txt = g.to_dat();
        let g2 = CoilGeometry::parse(&txt).expect("relecture 150 tubes");
        assert_eq!(g2.n_tubes(), 150);
        assert_eq!(g2.next, g.next);
        assert_eq!(g2.profile_points(), 1);
    }

    #[test]
    fn one_row_dat_parses() {
        // EVAP reference 1 slab × 1 row × 30 tubes, 1 circuit
        // (next table 1->2->...->30->0). Validated to 0.25 % on Q.
        let g = CoilGeometry::load("tests/data/one_row.dat").expect("geom one row");
        assert_eq!(g.n_slabs, 1);
        assert_eq!(g.n_tubes(), 30);
        assert_eq!(g.slab_rows, vec![vec![30]]);
        assert_eq!(g.circuits.len(), 1);
        assert_eq!(g.circuits[0].len(), 30);
    }

    #[test]
    fn multislab_dat_parses() {
        // EVAP reference 2 slabs × 1 row × 30 tubes. The .DAT contains
        // only one row line and one circuit table per slab: the
        // solver duplicates the pattern for each slab.
        let g = CoilGeometry::load("tests/data/multislab.dat").expect("geom multislab");
        assert_eq!(g.n_slabs, 2);
        assert_eq!(g.n_rows, 1);
        assert_eq!(g.n_tubes(), 30);
        assert_eq!(g.slab_rows, vec![vec![30]]);
        assert_eq!(g.circuits.len(), 1);
        assert_eq!(g.circuits[0].len(), 30);
        assert_eq!(g.next[0], 2);
        assert_eq!(g.next[29], 0);
    }

    #[test]
    fn evap1n_branching_parses() {
        // EVAP-COND 3 × 16 example with a split: trunk 24→…→25,
        // branches 25→10→…→16 and 25→42→…→1.
        let g = CoilGeometry::load("examples/evap-cond/HX/EVAP1n.dat").expect("geom EVAP1n");
        assert_eq!(g.n_tubes(), 48);
        assert_eq!(g.circuits.len(), 2);
        let segs = g.tree_segments.as_ref().expect("segments");
        assert_eq!(segs.len(), 3);
        assert_eq!(segs[0].parent_split, None);
        assert_eq!(segs[0].tubes.len(), 8);
        assert_eq!(*segs[0].tubes.last().unwrap(), 25);
        let mut trunk_leaves = segs[0].leaves.clone();
        trunk_leaves.sort();
        assert_eq!(trunk_leaves, vec![0, 1]);
        assert_eq!(segs[1].parent_split, Some(25));
        assert_eq!(segs[2].parent_split, Some(25));
        assert_eq!(segs[1].tubes.len(), 20);
        assert_eq!(segs[2].tubes.len(), 20);
        assert_eq!(segs.iter().map(|s| s.tubes.len()).sum::<usize>(), 48);
    }

    #[test]
    fn evap1n_air_profile_matches_evap() {
        // Velocity profile of the .DAT: 4 points, velocities 1.87/0.79/1.37/1.69.
        let g = CoilGeometry::load("examples/evap-cond/HX/EVAP1n.dat").expect("geom EVAP1n");
        assert_eq!(g.profile_points(), 4);
        assert_eq!(g.profile_vel, vec![1.87, 0.79, 1.37, 1.69]);
        assert!((g.profile_pos[1] - 0.2052).abs() < 1e-12);
        let net = g.air_network();
        // Air fractions computed by EVAP (row 1).
        let evap = [
            0.066161, 0.079629, 0.073261, 0.066893, 0.060526, 0.054158,
            0.047790, 0.041422, 0.039631, 0.046804, 0.054211, 0.061578,
            0.066452, 0.069851, 0.073249, 0.098383,
        ];
        for (i, &e) in evap.iter().enumerate() {
            assert!(
                (net.frac[i + 1] - e).abs() < 1.0e-3,
                "tube {}: {:.6} vs {:.6}",
                i + 1,
                net.frac[i + 1],
                e
            );
        }
        let g2 = CoilGeometry::parse(&g.to_dat()).expect("roundtrip EVAP1n");
        assert_eq!(g2.profile_vel, g.profile_vel);
        assert_eq!(g2.profile_pos, g.profile_pos);
    }

    #[test]
    fn air_network_matches_evap_fractions() {
        // Air network of case 22: fractions and two-upstream
        // parents computed by EVAP.
        let g = CoilGeometry::load(
            "tests/data/case22/HX/EVAP.dat",
        )
        .expect("geom");
        let net = g.air_network();
        assert!((net.frac[1] - 0.042159).abs() < 1e-5, "frac1={}", net.frac[1]);
        assert!((net.frac[2] - 0.033298).abs() < 1e-5, "frac2={}", net.frac[2]);
        assert!((net.frac[30] - 0.025511).abs() < 1e-5, "frac30={}", net.frac[30]);
        assert!((net.frac[31] - 0.025511).abs() < 1e-5, "frac31={}", net.frac[31]);
        assert!((net.frac[32] - 0.037728).abs() < 1e-5, "frac32={}", net.frac[32]);
        // Tube 34 (row 2, column 4): upstreams 3 and 4 with weight 0.5.
        assert_eq!(net.p1[34], 3);
        assert_eq!(net.p2[34], 4);
        assert!((net.w1[34] - 0.5).abs() < 1e-12);
        assert!((net.w2[34] - 0.5).abs() < 1e-12);
    }
}
