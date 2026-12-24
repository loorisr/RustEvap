//! Reading of `TABLE/table.evp` and EVAP 5.0 interpolations.
//!
//! Faithful port of the EVAP table loader and lookup routines. The
//! indices reproduce the
//! Fortran memory layout: `a(i, j)` with `i` = pressure index
//! (1..=np) and `j` = enthalpy index (1..=nh+2).
//!
//! EVAP internal units: P in kPa, T in K, h in J/mol, v in L/mol.

use std::fs;

/// Maximum number of enthalpy nodes per row.
const NJ: usize = 102;

#[derive(Debug, Clone)]
pub struct Table {
    // --- header ---
    pub name: String,
    /// Fluid name read from the header (`R32`, `R410A`, `R134a`, ...).
    pub fluid: String,
    /// Molar mass (g/mol).
    pub mm: f64,
    /// Molar masses of the constituents of a mixture (empty: pure fluid or unknown); used for the mass quality.
    pub comp_mm: Vec<f64>,
    /// Per-constituent nucleate boiling constants of the Jung-Didion
    /// mixture branch (computed by REFPROP at EVAP start-up; file order). Empty when `comp_mm` is.
    pub comp_jung_c: Vec<f64>,
    /// Mass fractions of the constituents of a mixture (file order, same
    /// length as `comp_mm`).
    pub comp_w: Vec<f64>,
    /// REFPROP fluid files (`FLUIDS/*.FLD`, `HMX.BNC`) next to the table,
    /// for the equation of state of the fluids without a built-in one.
    pub fluids_dir: Option<std::path::PathBuf>,
    /// Pc of constituent no. 1 of a mixture (kPa); `pc` otherwise.
    pub pc_key: f64,
    /// Critical pressure (kPa).
    pub pc: f64,
    /// Critical temperature (K).
    pub tc: f64,
    /// Critical volume (L/mol).
    pub vc: f64,
    pub pmax: f64,
    pub pmin: f64,
    pub dp: f64,
    pub t_pmax: f64,
    pub t_pmin: f64,
    pub np: usize,
    pub hmin: f64,
    pub hmax: f64,
    pub dh: f64,
    pub nh: usize,
    pub log_p: bool, // log P grid
    // --- grids ---
    /// pgrid[i], i = 1..=np
    pub pgrid: Vec<f64>,
    pub x: Vec<f64>,       // Quality (999 = invalid node)
    pub h: Vec<f64>,
    pub t: Vec<f64>,
    pub vl: Vec<f64>,
    pub vv: Vec<f64>,
    pub xl: Vec<[f64; 6]>, // liquid compositions
    pub xv: Vec<[f64; 6]>, // vapor compositions
    pub s1: Vec<f64>,
    pub s2: Vec<f64>,
    pub s3: Vec<f64>,
    pub s4: Vec<f64>,
    pub tr1: Vec<f64>,
    pub tr2: Vec<f64>,
    pub tr3: Vec<f64>,
    pub tr4: Vec<f64>,
    /// Low-pressure extension table, used below `pmin` where EVAP calls
    /// REFPROP (see [`Table::attach_low`]).
    pub low: Option<Box<Table>>,
    /// Row summaries that shorten the column searches (see [`RowIndex`]).
    index: RowIndex,
    /// Equation of state of the fluid, resolved on first use
    /// (`eos_gen::for_table`).
    pub(crate) eos: crate::evap::eos_gen::EosSlot,
}

/// Summaries of the pressure rows, computed once after the parsing. They
/// only tell the lookup routines which columns cannot match, so that the
/// original column-by-column searches start (and stop) next to the match:
/// the columns selected, hence the results, are the same.
#[derive(Debug, Clone, Default)]
struct RowIndex {
    /// Per pressure row: the temperatures of columns 1..=nh never decrease.
    t_sorted: Vec<bool>,
    /// Highest quality of columns 2..=j of the row (index `idx(i, j)`).
    x_max_to: Vec<f64>,
    /// Lowest quality of columns j..nh of the row (index `idx(i, j)`).
    x_min_from: Vec<f64>,
}

impl RowIndex {
    fn new(np: usize, nh: usize, t: &[f64], x: &[f64]) -> Self {
        let mut r = RowIndex {
            t_sorted: vec![false; np + 2],
            x_max_to: vec![f64::NEG_INFINITY; x.len()],
            x_min_from: vec![f64::INFINITY; x.len()],
        };
        for i in 1..=np {
            let k0 = Table::idx(i, 0);
            r.t_sorted[i] = t[k0 + 1..=k0 + nh].windows(2).all(|w| w[0] <= w[1]);
            let mut m = f64::NEG_INFINITY;
            for j in 2..=nh {
                m = m.max(x[k0 + j]);
                r.x_max_to[k0 + j] = m;
            }
            let mut m = f64::INFINITY;
            for j in (1..nh).rev() {
                m = m.min(x[k0 + j]);
                r.x_min_from[k0 + j] = m;
            }
        }
        r
    }
}

/// "Invalid node" threshold. Value used by EVAP.
pub const BIG: f64 = 998.0;

fn fnum(tok: &str) -> Result<f64, String> {
    tok.replace(['D', 'd'], "E")
        .parse::<f64>()
        .map_err(|_| format!("invalid number '{tok}'"))
}

/// [`fnum`] without allocation, for the body of the table (some 130 000
/// numbers).
fn fnum_fast(tok: &str) -> Result<f64, String> {
    let b = tok.as_bytes();
    let mut buf = [0u8; 48];
    let Some(out) = buf.get_mut(..b.len()) else { return fnum(tok) };
    for (o, &c) in out.iter_mut().zip(b) {
        *o = if c == b'D' || c == b'd' { b'E' } else { c };
    }
    // Same bytes but for an ASCII substitution: still valid UTF-8.
    std::str::from_utf8(out)
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .ok_or_else(|| format!("invalid number '{tok}'"))
}

/// Tokens of a Fortran line, as owned strings (header lines).
fn tokens(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    // Infallible: the callback never returns an error.
    let _ = for_each_token(line, |t| {
        out.push(t.to_string());
        Ok(())
    });
    out
}

/// Calls `f` on every token of a Fortran line. The fields
/// `0.xxxxD+03-0.yyyD-01` can be glued together when a number is negative.
fn for_each_token(line: &str, mut f: impl FnMut(&str) -> Result<(), String>) -> Result<(), String> {
    for w in line.split_whitespace() {
        // split at signs that follow a complete exponent "D+03"
        let b = w.as_bytes();
        let mut start = 0;
        let mut k = 0;
        while k < b.len() {
            if k > start && (b[k] == b'-' || b[k] == b'+') {
                let prev = b[k - 1];
                if prev != b'D' && prev != b'd' && prev != b'E' && prev != b'e' {
                    f(&w[start..k])?;
                    start = k;
                }
            }
            k += 1;
        }
        f(&w[start..])?;
    }
    Ok(())
}

/// Directories searched for the shipped fluid tables, in order:
/// `$RUSTEVAP_DATA` (a `data/fluids` directory), `data/fluids` next to the
/// executable and one or two levels above it (`target/release/..`),
/// `data/fluids` in the current directory, then the source tree the binary
/// was built from (development).
pub fn fluid_data_dirs() -> Vec<std::path::PathBuf> {
    use std::path::PathBuf;
    let mut v = Vec::new();
    if let Some(d) = std::env::var_os("RUSTEVAP_DATA") {
        v.push(PathBuf::from(d));
    }
    if let Ok(exe) = std::env::current_exe() {
        let mut dir = exe.parent().map(|d| d.to_path_buf());
        for _ in 0..3 {
            let Some(d) = dir else { break };
            v.push(d.join("data/fluids"));
            dir = d.parent().map(|p| p.to_path_buf());
        }
    }
    v.push(PathBuf::from("data/fluids"));
    v.push(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/fluids"));
    v
}

/// Locates a shipped fluid file (`R32.evp`, `R32.cnd`, `R32.low.evp`...) in
/// [`fluid_data_dirs`]. Returns the first candidate even when missing, so
/// the error message names a path.
pub fn locate_fluid_file(file: &str) -> std::path::PathBuf {
    let dirs = fluid_data_dirs();
    dirs.iter()
        .map(|d| d.join(file))
        .find(|p| p.is_file())
        .unwrap_or_else(|| std::path::PathBuf::from("data/fluids").join(file))
}

/// Canonical file stem of a fluid name (`r32` → `R32`).
pub fn fluid_file_stem(name: &str) -> &str {
    let name = name.trim();
    if name.eq_ignore_ascii_case("R32") { "R32" } else { name }
}

/// Path of a fluid table in `data/fluids/` (tables from the
/// EVAP-COND 5.0 installer, generated by REFPROP/TableGen2), searched as
/// described in [`fluid_data_dirs`].
pub fn fluid_table_path(name: &str) -> std::path::PathBuf {
    locate_fluid_file(&format!("{}.evp", fluid_file_stem(name)))
}

/// Fluid constants (M g/mol, Pc kPa, Tc K, Vc L/mol) used by EVAP after the
/// REFPROP initialization, for the tables shipped with EVAP-COND 5.0. An unknown fluid falls back to R32.
fn fluid_constants(name: &str) -> (f64, f64, f64, f64) {
    match name.trim().to_ascii_uppercase().as_str() {
        "R32" => (52.024, 5782.0, 351.255, 0.12269811285149114),
        "R410A" => (72.58541424065973, 4901.708251572241, 344.49872047362834, 0.15797665255319188),
        "R134A" => (102.032, 4059.28, 374.21, 0.19932019853089056),
        "R22" => (86.468, 4990.0, 369.295, 0.16506498608502165),
        "R1234YF" => (114.0415928, 3382.2, 367.85, 0.23980815347721823),
        "PROPANE" | "R290" => (44.09562, 4251.2, 369.89, 0.2),
        "R404A" => (97.60379855076445, 3729.0656725835124, 345.1982910442585, 0.2006071991961104),
        "R454B" => (62.61363340943548, 5266.992013827274, 351.25450561934974, 0.14141056433925192),
        "R407C" => (86.20363679863718, 4631.9165293801725, 359.207663501756, 0.17807093606276345),
        "R152A" => (66.051, 4516.75, 386.411, 0.17948648915452892),
        "R513A" => (108.4262165249483, 3648.861978577505, 368.0774981665687, 0.22108855914417366),
        "R452B" => (63.52525532754365, 5275.796470107026, 350.76379070504083, 0.14394744923810723),
        "R507A" => (98.85915756552897, 3704.8674639757783, 343.7656657680192, 0.20143888996420303),
        // R450A = R134a/R1234ze(E) 42/58 % by mass (REFPROP):
        // M 108.67 g/mol, Pc 3814 kPa, Tc 379.02 K, Vc 0.2208 L/mol.
        "R450A" => (108.67, 3814.0, 379.02, 0.2208),
        // R161 (fluoroethane, pure fluid): CoolProp/REFPROP 10.
        "R161" => (48.0595, 5009.98, 375.25, 0.15916),
        // CO2 (pure fluid): REFPROP 10.
        "CO2" => (44.0095, 7377.3, 304.1282, 0.09411),
        // Ammonia / R717: REFPROP 10 (Tc 405.40 K, rhoc 13.212 mol/L).
        "AMMONIA" | "R717" => (17.03052, 11333.0, 405.40, 0.07569),
        // R444A = R32/R152a/R1234ze(E) 12/5/83 % by mass.
        "R444A" => (96.7, 4173.8, 375.95, 0.2031),
        // R446A = R32/R1234ze(E)/butane 68/29/3 % by mass.
        "R446A" => (63.123, 5630.0, 357.35, 0.1606),
        // Isobutane and R1234ze(E) (pure fluids): headers of the REFPROP
        // fluid files ISOBUTAN.FLD / R1234ZEE.FLD, Vc = 1/ρc.
        "ISOBUTANE" | "R600A" => (58.1222, 3629.0, 407.81, 1.0 / 3.879756788),
        "R1234ZE(E)" | "R1234ZEE" => (114.0416, 3634.9, 382.513, 1.0 / 4.29),
        _ => (52.024, 5782.0, 351.255, 0.12269811285149114),
    }
}

/// True if the fluid's M/Pc/Tc/Vc constants are known. An unknown
/// fluid must not silently fall back to R32.
fn fluid_known(name: &str) -> bool {
    matches!(
        name.trim().to_ascii_uppercase().as_str(),
        "R32"
            | "R410A"
            | "R134A"
            | "R22"
            | "R1234YF"
            | "PROPANE"
            | "R290"
            | "R404A"
            | "R454B"
            | "R407C"
            | "R152A"
            | "R513A"
            | "R452B"
            | "R507A"
            | "R450A"
            | "R161"
            | "CO2"
            | "AMMONIA"
            | "R717"
            | "R444A"
            | "R446A"
            | "ISOBUTANE"
            | "R600A"
            | "R1234ZE(E)"
            | "R1234ZEE"
    )
}

/// Molar masses of the constituents (file order) of the known mixtures, checked against the
/// mixture molar mass; empty if the fluid is pure or unknown.
/// Per-constituent constants `C_i` of the Jung-Didion mixture branch
/// as used by EVAP for every supported mixture.
/// The nucleate term is `N (q/T)^0.745 / Σ(x_l,i / C_i) / F²`.
fn blend_jung_c(fluid: &str) -> Vec<f64> {
    const R32: f64 = 19.51534321529502;
    const R125: f64 = 33.213295858745326;
    const R134A: f64 = 18.641224149458996;
    const R143A: f64 = 26.371757219949462;
    const R1234YF: f64 = 20.48477126533788;
    const R1234ZE: f64 = 17.063517083915812;
    const R152A: f64 = 14.767915675590057;
    const R600: f64 = 10.520996482315926;
    match fluid.to_ascii_uppercase().as_str() {
        "R454B" => vec![R32, R1234YF],
        "R452B" => vec![R32, R125, R1234YF],
        "R407C" => vec![R32, R125, R134A],
        "R404A" => vec![R125, R134A, R143A],
        "R410A" => vec![R32, R125],
        "R507A" => vec![R125, R143A],
        "R513A" => vec![R1234YF, R134A],
        "R450A" => vec![R134A, R1234ZE],
        "R444A" => vec![R32, R152A, R1234ZE],
        "R446A" => vec![R32, R1234ZE, R600],
        _ => Vec::new(),
    }
}

fn blend_molar_masses(fluid: &str, comp: &[String], mm: f64) -> Vec<f64> {
    const R32: f64 = 52.024;
    const R125: f64 = 120.022;
    const R134A: f64 = 102.032;
    const R143A: f64 = 84.041;
    const R1234YF: f64 = 114.042;
    const R1234ZE: f64 = 114.042;
    const R152A: f64 = 66.051;
    const R600: f64 = 58.122;
    let m: Vec<f64> = match fluid.to_ascii_uppercase().as_str() {
        "R454B" => vec![R32, R1234YF],
        "R452B" => vec![R32, R125, R1234YF],
        "R407C" => vec![R32, R125, R134A],
        "R404A" => vec![R125, R134A, R143A],
        "R410A" => vec![R32, R125],
        "R507A" => vec![R125, R143A],
        "R513A" => vec![R1234YF, R134A],
        "R450A" => vec![R134A, R1234ZE],
        "R444A" => vec![R32, R152A, R1234ZE],
        "R446A" => vec![R32, R1234ZE, R600],
        _ => return Vec::new(),
    };
    let Ok(w) = comp.iter().take(m.len()).map(|v| fnum(v)).collect::<Result<Vec<f64>, _>>() else {
        return Vec::new();
    };
    let inv: f64 = w.iter().zip(&m).map(|(w, m)| w / m).sum();
    if w.len() == m.len() && inv > 0.0 && ((1.0 / inv) / mm - 1.0).abs() < 0.01 {
        m
    } else {
        Vec::new()
    }
}

impl Table {
    #[inline]
    pub fn idx(i: usize, j: usize) -> usize {
        i * NJ + j
    }

    pub fn load(path: impl AsRef<std::path::Path>) -> Result<Table, String> {
        let path = path.as_ref();
        let txt = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut tb = Self::parse(&txt).map_err(|e| format!("{}: {e}", path.display()))?;
        tb.fluids_dir = crate::evap::fld::find_dir(path);
        tb.attach_low(path);
        Ok(tb)
    }

    /// Below the table's lowest pressure EVAP switches to REFPROP. The port
    /// uses instead a low-pressure table `<fluid>.low.evp` generated by
    /// NIST gen-table.exe (TableGen 2) with the REFPROP fluid files that
    /// EVAP itself uses (tools/gen_low_tables.sh; the same
    /// generator rebuilds R32.evp byte for byte). Looked up next to the
    /// table, then in data/fluids/. Pure fluids only (mixture transport
    /// properties do not generate). Tables are shipped for R32, R22, R134a,
    /// R1234yf, R152a and Propane: without one the port behaves as before.
    pub fn attach_low(&mut self, path: &std::path::Path) {
        let dir = path.parent().map(|d| d.to_path_buf()).unwrap_or_default();
        let name = format!("{}.low.evp", self.fluid);
        let mut candidates = vec![dir.join(&name)];
        candidates.extend(fluid_data_dirs().into_iter().map(|d| d.join(&name)));
        for c in candidates {
            let Ok(txt) = fs::read_to_string(&c) else { continue };
            if self.attach_low_text(&txt) {
                return;
            }
        }
    }

    /// Attaches a low-pressure table given as file text (the web build
    /// embeds it). Returns false, leaving the table unchanged, when the text
    /// does not parse or is not an extension of this table.
    pub fn attach_low_text(&mut self, txt: &str) -> bool {
        // Checked on the header, before reading the 2 MB of the grid: a
        // condensing table starts above the low-pressure one, and
        // `attach_low` tries several places.
        let extends = |low: &Table| {
            low.fluid.eq_ignore_ascii_case(&self.fluid)
                && (low.mm - self.mm).abs() < 1.0e-6
                && low.pmin < self.pmin
                && low.pmax > self.pmin
        };
        match Self::parse_if(txt, extends) {
            Ok(Some(low)) if !low.log_p => {
                self.low = Some(Box::new(low));
                true
            }
            _ => false,
        }
    }

    /// Lowest pressure the table covers, its low-pressure extension
    /// included (kPa).
    pub fn p_lowest(&self) -> f64 {
        self.low.as_deref().map_or(self.pmin, |l| l.pmin.min(self.pmin))
    }

    /// Extension table to use at pressure `p` (below `pmin`).
    #[inline]
    pub(crate) fn low_at(&self, p: f64) -> Option<&Table> {
        self.low.as_deref().filter(|l| p < self.pmin && l.pmin <= p)
    }

    /// Reads the text content of a `table.evp` (no file access, usable in WASM).
    pub fn parse(txt: &str) -> Result<Table, String> {
        Self::parse_if(txt, |_| true)?.ok_or_else(|| "property table rejected".to_string())
    }

    /// [`parse`](Self::parse), stopping after the header (`Ok(None)`) when
    /// `wanted` refuses it; the table it receives has an empty grid.
    fn parse_if(txt: &str, wanted: impl FnOnce(&Table) -> bool) -> Result<Option<Table>, String> {
        let lines: Vec<&str> = txt.lines().collect();
        let mut ln = 0usize;
        // "List-directed" read: each READ starts on a new
        // line and reads as many lines as needed.
        let read = |n: usize, ln: &mut usize| -> Result<Vec<String>, String> {
            let mut v = Vec::new();
            while v.len() < n {
                let line = lines.get(*ln).ok_or_else(|| {
                    format!("property table truncated: unexpected end of file at line {}", *ln + 1)
                })?;
                v.extend(tokens(line));
                *ln += 1;
            }
            Ok(v)
        };
        let header = |ln: usize| -> Result<String, String> {
            lines
                .get(ln)
                .map(|l| l.trim().to_string())
                .ok_or_else(|| "property table empty or truncated (missing header)".to_string())
        };
        let name = header(ln)?;
        ln += 1;
        let fluid = header(ln)?;
        ln += 1;
        if !fluid_known(&fluid) {
            return Err(format!(
                "fluid '{}' not supported: unknown M/Pc/Tc/Vc constants",
                fluid
            ));
        }
        let (mm, pc, tc, vc) = fluid_constants(&fluid);
        let _ncomp = read(1, &mut ln)?;
        let _ = read(5, &mut ln)?; // integers
        let comp_line = read(5, &mut ln)?; // composition (mass fractions)
        for _ in 0..10 {
            let _ = read(5, &mut ln)?;
        }
        let h1 = read(6, &mut ln)?;
        let h2 = read(4, &mut ln)?;
        let _h3 = read(2, &mut ln)?;
        let _h4 = read(2, &mut ln)?;
        let np: usize = h1[5].parse().map_err(|e| format!("np: {e}"))?;
        let nh: usize = h2[3].parse().map_err(|e| format!("nh: {e} h2={h2:?}"))?;
        if np < 2 {
            return Err(format!("property table: np = {np}, at least 2 pressure rows needed"));
        }
        if !(2..NJ - 2).contains(&nh) {
            return Err(format!("property table: nh = {nh} outside 2..{}", NJ - 3));
        }
        let comp_w: Vec<f64> =
            comp_line.iter().take(5).map(|v| fnum(v)).collect::<Result<_, _>>()?;
        let (pmax, pmin, dp, t_pmax, t_pmin) =
            (fnum(&h1[0])?, fnum(&h1[1])?, fnum(&h1[2])?, fnum(&h1[3])?, fnum(&h1[4])?);
        let (hmin, hmax, dh) = (fnum(&h2[0])?, fnum(&h2[1])?, fnum(&h2[2])?);
        if !(dp > 0.0 && dh > 0.0 && pmax > pmin) {
            return Err(format!("property table: invalid grid (pmin {pmin}, pmax {pmax}, dp {dp}, dh {dh})"));
        }
        let n = (np + 2) * NJ;
        let comp_mm = blend_molar_masses(&fluid, &comp_line, mm);
        let comp_jung_c = if comp_mm.is_empty() { Vec::new() } else { blend_jung_c(&fluid) };
        let comp_w: Vec<f64> = comp_w.into_iter().take(comp_mm.len()).collect();
        let pc_key = match fluid.to_ascii_uppercase().as_str() {
            // Pc of the first constituent (value used by EVAP).
            "R454B" | "R452B" | "R407C" | "R410A" | "R444A" | "R446A" => 5782.0,
            "R404A" | "R507A" => 3617.7,
            "R513A" => 3382.2,
            "R450A" => 4059.28,
            _ => pc,
        };
        let mut tb = Table {
            name,
            fluid,
            mm,
            comp_mm,
            comp_jung_c,
            comp_w,
            fluids_dir: None,
            pc_key,
            pc,
            tc,
            vc,
            pmax,
            pmin,
            dp,
            t_pmax,
            t_pmin,
            np,
            hmin,
            hmax,
            dh,
            nh,
            log_p: false,
            pgrid: vec![0.0; np + 3],
            x: vec![0.0; n],
            h: vec![0.0; n],
            t: vec![0.0; n],
            vl: vec![0.0; n],
            vv: vec![0.0; n],
            xl: vec![[0.0; 6]; n],
            xv: vec![[0.0; 6]; n],
            s1: vec![0.0; n],
            s2: vec![0.0; n],
            s3: vec![0.0; n],
            s4: vec![0.0; n],
            tr1: vec![0.0; n],
            tr2: vec![0.0; n],
            tr3: vec![0.0; n],
            tr4: vec![0.0; n],
            low: None,
            index: RowIndex::default(),
            eos: Default::default(),
        };
        if !wanted(&tb) {
            return Ok(None);
        }
        let mut f: Vec<f64> = Vec::with_capacity(32);
        for i in 1..=np {
            for j in 1..=nh + 2 {
                f.clear();
                while f.len() < 26 {
                    let line = lines.get(ln).ok_or_else(|| {
                        format!("property table truncated: unexpected end of file at line {}", ln + 1)
                    })?;
                    for_each_token(line, |t| {
                        f.push(fnum_fast(t)?);
                        Ok(())
                    })?;
                    ln += 1;
                }
                let k = Self::idx(i, j);
                tb.pgrid[i] = f[0];
                tb.x[k] = f[1];
                tb.h[k] = f[2];
                tb.t[k] = f[3];
                tb.vl[k] = f[4];
                tb.vv[k] = f[5];
                tb.xl[k].copy_from_slice(&f[6..12]);
                tb.xv[k].copy_from_slice(&f[12..18]);
                tb.s1[k] = f[18];
                tb.s2[k] = f[19];
                tb.s3[k] = f[20];
                tb.s4[k] = f[21];
                tb.tr1[k] = f[22];
                tb.tr2[k] = f[23];
                tb.tr3[k] = f[24];
                tb.tr4[k] = f[25];
            }
        }
        let flag = read(1, &mut ln)?;
        tb.log_p = flag[0].trim() != "0";
        tb.index = RowIndex::new(np, nh, &tb.t, &tb.x);
        Ok(Some(tb))
    }

    /// Lower pressure index.
    /// `pc` = critical pressure.
    pub fn p_index(&self, p: f64, pc: f64) -> usize {
        assert!(!self.log_p, "log-P grid not implemented");
        let mut i: i64 = if pc <= p {
            0
        } else {
            ((p - self.pmin) / self.dp) as i64 + 1
        };
        if pc <= p {
            let start = ((pc - self.pmin) / self.dp) as i64 - 1;
            let mut k = start;
            while k <= self.np as i64 {
                let lo = self.pgrid_at(k - 1);
                let hi = self.pgrid_at(k);
                if lo <= p && p <= hi {
                    i = k - 1;
                    break;
                }
                k += 1;
            }
        }
        i as usize
    }

    #[inline]
    fn pgrid_at(&self, k: i64) -> f64 {
        if k < 0 {
            0.0
        } else {
            self.pgrid[k as usize]
        }
    }

    /// First column of `from..=nh` of the pressure row `i` whose
    /// temperature is not below `t` (the earlier ones cannot match a search
    /// in T); `from` when the row is not sorted.
    #[inline]
    fn col_from_t(&self, i: usize, from: usize, t: f64) -> usize {
        if !self.index.t_sorted[i] {
            return from;
        }
        let row = &self.t[Self::idx(i, from)..=Self::idx(i, self.nh)];
        from + row.partition_point(|&v| v < t)
    }

    /// Linear interpolation on a pressure row `i` as a function of T,
    /// for two quantities.
    fn row_by_t(&self, i: usize, t: f64, a: &[f64], b: &[f64]) -> (f64, f64) {
        for j in self.col_from_t(i, 1, t)..=self.nh {
            let k = Self::idx(i, j);
            if self.t[k] < t {
                continue;
            }
            let k0 = k - 1;
            let w = (t - self.t[k0]) / (self.t[k] - self.t[k0]);
            let ra = (a[k] - a[k0]) * w + a[k0];
            let rb = (b[k] - b[k0]) * w + b[k0];
            return (ra, rb);
        }
        (0.0, 0.0)
    }

    /// Molar volumes (liquid, vapor) at (P, T).
    /// Returns `None` when EVAP would switch to REFPROP (outside the table).
    fn vols_pt_tab(&self, p: f64, t: f64, pc: f64) -> Option<(f64, f64)> {
        if p < self.pmin || self.pmax < p {
            return None;
        }
        let i = self.p_index(p, pc);
        let r0 = Self::idx(i, 0);
        let r1 = Self::idx(i + 1, 0);
        let nh = self.nh;
        if t < self.t[r0 + 1] || (self.t[r0 + nh] <= t && t != self.t[r0 + nh]) {
            return None;
        }
        if t < self.t[r1 + 1] || (self.t[r1 + nh] <= t && t != self.t[r1 + nh]) {
            return None;
        }
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        let (vl0, vv0) = self.row_by_t(i, t, &self.vl, &self.vv);
        let (vl1, vv1) = self.row_by_t(i + 1, t, &self.vl, &self.vv);
        Some((vl0 + (vl1 - vl0) * wp, vv0 + wp * (vv1 - vv0)))
    }
}

thread_local! {
    /// Last pressure (kPa) a property routine was asked for outside the
    /// table (NaN: none since [`reset_out_of_table`]).
    static LAST_P_OUT: std::cell::Cell<f64> = const { std::cell::Cell::new(f64::NAN) };
}

#[cold]
fn note_p_out(p: f64) {
    LAST_P_OUT.with(|c| c.set(p));
}

/// Forgets the pressure noted by the property routines (call before a
/// calculation whose errors go through [`Table::explain_error`]).
pub fn reset_out_of_table() {
    LAST_P_OUT.with(|c| c.set(f64::NAN));
}

/// Names of the property routines, as they appear in error messages.
const ROUTINES: [&str; 6] = ["SAT_P", "TRNPRP", "PHFLSH", "SATT", "TPFLSH", "PQFLSH"];

impl Table {
    /// Turns an error message of a calculation into one a user can act on
    /// when it comes from the property table (`SAT_P(bend): SAT_P`
    /// says nothing about the cause): the fluid, the pressure range of the
    /// table and the last pressure asked for outside it. Other messages
    /// are returned unchanged.
    pub fn explain_error(&self, msg: &str) -> String {
        if !ROUTINES.iter().any(|r| msg.contains(r)) {
            return msg.to_string();
        }
        let range = format!("{:.1}–{:.0} kPa", self.p_lowest(), self.pmax);
        let p = LAST_P_OUT.with(|c| c.get());
        let state = if p.is_finite() {
            format!("pressure {p:.1} kPa, the table covers {range}")
        } else {
            format!("enthalpy or quality out of range; the table covers {range}")
        };
        format!(
            "refrigerant state outside the {} property table ({state}): the operating point is \
             probably out of reach for this coil (refrigerant pressure drop too large at this \
             flow rate, or a temperature outside the table) [{msg}]",
            self.fluid.trim()
        )
    }
}

/// Out-of-table state: EVAP would call REFPROP. No fallback in this port.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutOfTable(pub &'static str);

pub type R<T> = Result<T, OutOfTable>;

/// Output of [`Table::sat_at_p`] (saturation at a given P).
#[derive(Debug, Clone, Copy, Default)]
pub struct SatP {
    pub comp: [f64; 6],
    pub t: f64,
    pub h: f64,
    pub vl: f64,
    pub vv: f64,
}

/// Output of the (P, h) flash.
#[derive(Debug, Clone, Copy, Default)]
pub struct PhOut {
    pub t: f64,
    pub q: f64,
    pub xl: [f64; 6],
    pub xv: [f64; 6],
    pub vl: f64,
    pub vv: f64,
    pub hl: f64,
    pub hv: f64,
}

/// Output of the (T, P) flash.
#[derive(Debug, Clone, Copy, Default)]
pub struct TpOut {
    pub q: f64,
    pub xl: [f64; 6],
    pub xv: [f64; 6],
    pub v: f64,
    pub vl: f64,
    pub vv: f64,
    pub h: f64,
    pub hl: f64,
    pub hv: f64,
}

/// Output of saturation at a given T.
#[derive(Debug, Clone, Copy, Default)]
pub struct SatT {
    pub p: f64,
    pub comp: [f64; 6],
    pub vl: f64,
    pub vv: f64,
}

const ONE: f64 = 1.0;
const Q_HI: f64 = 0.949999988079071; // REAL*4 0.95
const Q_LO: f64 = 0.05000000074505806; // REAL*4 0.05
const TINY: f64 = 1e-10;
const BIG2: f64 = 999.0;
const NEG0: f64 = -0.0;
const DX_MAX: f64 = 0.5;
const DH_MAX: f64 = 1000.0;

/// Linear interpolation `a + (b - a)·w` (same rounding as EVAP:
/// the product commutes exactly, so `w·(b - a)` gives the same bits).
#[inline]
fn lerp(a: f64, b: f64, w: f64) -> f64 {
    a + (b - a) * w
}

impl Table {
    #[inline]
    fn in_p(&self, p: f64) -> bool {
        self.pmin <= p && p <= self.pmax
    }

    /// Pressure index and weight for the "simple" routines
    /// (saturation at P: no Pc handling).
    #[inline]
    fn p_simple(&self, p: f64) -> (usize, f64) {
        let i = ((p - self.pmin) / self.dp) as i64 + 1;
        let i = i as usize;
        let w = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        (i, w)
    }

    #[inline]
    fn comp_at(arr: &[[f64; 6]], k0: usize, k1: usize, w: f64) -> [f64; 6] {
        std::array::from_fn(|n| lerp(arr[k0][n], arr[k1][n], w))
    }

    /// Saturation at P, without the enthalpy. `liquid=false` → column
    /// nh + 2 (saturated vapor, liquid-phase comp.); `true` → column nh + 1.
    fn sat_at_p_no_h_tab(&self, p: f64, liquid: bool) -> R<SatP> {
        if !self.in_p(p) {
            note_p_out(p);
            return Err(OutOfTable("SAT_P"));
        }
        let (i, w) = self.p_simple(p);
        let jj = if liquid { self.nh + 1 } else { self.nh + 2 };
        let k0 = Self::idx(i, jj);
        let k1 = Self::idx(i + 1, jj);
        let comp = if liquid {
            Self::comp_at(&self.xv, k0, k1, w)
        } else {
            Self::comp_at(&self.xl, k0, k1, w)
        };
        Ok(SatP {
            comp,
            t: self.t[k0] + (self.t[k1] - self.t[k0]) * w,
            h: 0.0,
            vl: self.vl[k0] + (self.vl[k1] - self.vl[k0]) * w,
            vv: self.vv[k0] + w * (self.vv[k1] - self.vv[k0]),
        })
    }

    /// Saturation at P, with the enthalpy.
    fn sat_at_p_tab(&self, p: f64, liquid: bool) -> R<SatP> {
        if !self.in_p(p) {
            note_p_out(p);
            return Err(OutOfTable("SAT_P"));
        }
        let (i, w) = self.p_simple(p);
        let jj = if liquid { self.nh + 1 } else { self.nh + 2 };
        let k0 = Self::idx(i, jj);
        let k1 = Self::idx(i + 1, jj);
        let comp = if liquid {
            Self::comp_at(&self.xv, k0, k1, w)
        } else {
            Self::comp_at(&self.xl, k0, k1, w)
        };
        Ok(SatP {
            comp,
            t: self.t[k0] + (self.t[k1] - self.t[k0]) * w,
            h: self.h[k0] + w * (self.h[k1] - self.h[k0]),
            vl: self.vl[k0] + (self.vl[k1] - self.vl[k0]) * w,
            vv: self.vv[k0] + (self.vv[k1] - self.vv[k0]) * w,
        })
    }

    /// Transport properties at (T, P).
    /// `vapor=false` → (tr1, tr2); `true` → (tr3, tr4).
    fn trnprp_tab(&self, t: f64, p: f64, pc: f64, vapor: bool) -> R<(f64, f64)> {
        let err = Err(OutOfTable("TRNPRP"));
        if !self.in_p(p) {
            note_p_out(p);
            return err;
        }
        let i = self.p_index(p, pc);
        let nh = self.nh;
        let r0 = Self::idx(i, 0);
        let r1 = Self::idx(i + 1, 0);
        if !(self.t[r0 + 1] <= t && t <= self.t[r0 + nh]) {
            return err;
        }
        if !(self.t[r1 + 1] <= t && t <= self.t[r1 + nh]) {
            return err;
        }
        let (ta, tb) = if vapor {
            (&self.tr3, &self.tr4)
        } else {
            (&self.tr1, &self.tr2)
        };
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        // Values at T on the row starting at `r`; `rx` is the row whose
        // qualities tell the valid nodes below T.
        let on_row = |ir: usize, r: usize, rx: usize| -> R<(f64, f64)> {
            for j in self.col_from_t(ir, 2, t)..=nh {
                let k = r + j;
                if self.t[k] < t || !(self.x[k] < BIG) {
                    continue;
                }
                let mut kp = k - 1;
                if BIG <= self.x[kp] {
                    // Last valid node below T.
                    match (2..j).rev().find(|&m| self.t[r + m] < t && self.x[rx + m] < BIG2) {
                        Some(m) => kp = r + m,
                        None => return err,
                    }
                }
                let w = (t - self.t[kp]) / (self.t[k] - self.t[kp]);
                return Ok(((ta[k] - ta[kp]) * w + ta[kp], (tb[k] - tb[kp]) * w + tb[kp]));
            }
            Ok((0.0, 0.0))
        };
        // Both rows test the qualities of row i, as in the original.
        let (a0, b0) = on_row(i, r0, r0)?;
        let (a1, b1) = on_row(i + 1, r1, r0)?;
        let a = a0 + (a1 - a0) * wp;
        let b = b0 + wp * (b1 - b0);
        if a < TINY || b < TINY {
            return Err(OutOfTable("TRNPRP<1e-10"));
        }
        Ok((a, b))
    }

    /// Saturated specific heat (kJ/kg K): column `s3` of the table (molar
    /// cp of the saturation rows), with fallback to the derivative of
    /// `h_sat(T_sat)` when `s3` is absent (tables generated by CoolProp).
    /// The derivative along saturation crossed the dome and gave
    /// 0.31 instead of 0.81 kJ/kg K for R22 vapor (EVAP: 0.808).
    fn cp_sat_tab(&self, p: f64, vapor: bool) -> Option<f64> {
        if let Some(cp) = self.cp(p, 0.0, vapor) {
            return Some(cp);
        }
        let dp = (self.dp * 0.02).max(0.05);
        let p0 = (p - dp).max(self.pmin + 1.0e-6);
        let p1 = (p + dp).min(self.pmax - 1.0e-6);
        if p1 <= p0 {
            return None;
        }
        let a = self.sat_at_p(p0, !vapor).ok()?;
        let b = self.sat_at_p(p1, !vapor).ok()?;
        let cp = (b.h - a.h) / (b.t - a.t) / self.mm;
        if cp.is_finite() && cp > 0.0 {
            Some(cp)
        } else {
            None
        }
    }

    /// Specific heat (kJ/kg K) by finite difference of `tp_flash`.
    /// Used for fluids without a dedicated EOS (R410A, R134a).
    fn cp_tab(&self, p: f64, _t: f64, vapor: bool) -> Option<f64> {
        // `s3` is the molar cp (J/mol K) of the saturation rows:
        // nh+1 = saturated liquid, nh+2 = saturated vapor. The finite
        // difference on `h` crossed the dome and gave 3.44 instead of
        // 0.80 kJ/kg K for superheated R22.
        if !self.in_p(p) {
            return None;
        }
        let i = self.p_index(p, self.pc);
        let row = if vapor { self.nh + 2 } else { self.nh + 1 };
        let k0 = Self::idx(i, row);
        let k1 = Self::idx(i + 1, row);
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        let cp = (self.s3[k0] + (self.s3[k1] - self.s3[k0]) * wp) / self.mm;
        if cp.is_finite() && cp > 0.0 {
            Some(cp)
        } else {
            None
        }
    }

    /// Single-phase cp (kJ/kg K) at (P, T) from the table nodes: `s3` holds
    /// the molar cp of every single-phase node (equal to the equation of
    /// state at the node), not only of the saturation rows. Linear in T
    /// along each of the two bracketing pressure rows, from the saturated
    /// state (row nh+2 vapor, nh+1 liquid) through the superheated
    /// (x > 1) or subcooled (x < 0) nodes, then linear in P. A temperature
    /// on the wrong side of a row's saturation takes the saturated value.
    pub fn cp_nodes(&self, p: f64, t: f64, vapor: bool) -> Option<f64> {
        if self.low_at(p).is_some() || !self.in_p(p) {
            return None;
        }
        let i = self.p_index(p, self.pc);
        let row_cp = |i: usize| -> Option<f64> {
            let sat = Self::idx(i, if vapor { self.nh + 2 } else { self.nh + 1 });
            let mut pts: Vec<(f64, f64)> = vec![(self.t[sat], self.s3[sat])];
            for j in 1..=self.nh {
                let k = Self::idx(i, j);
                let x = self.x[k];
                let ok = if vapor { x > 1.0 && x < 900.0 } else { x < 0.0 };
                if ok && self.s3[k] > 0.0 {
                    pts.push((self.t[k], self.s3[k]));
                }
            }
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            if !(pts[0].1 > 0.0) {
                return None;
            }
            if pts.len() == 1 || t <= pts[0].0 {
                return Some(pts[0].1);
            }
            let n = pts.len();
            if t >= pts[n - 1].0 {
                return Some(pts[n - 1].1);
            }
            let w = pts.windows(2).find(|w| t <= w[1].0)?;
            let f = (t - w[0].0) / (w[1].0 - w[0].0);
            Some(w[0].1 + (w[1].1 - w[0].1) * f)
        };
        let c0 = row_cp(i)?;
        let c1 = row_cp(i + 1)?;
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        let cp = (c0 + (c1 - c0) * wp) / self.mm;
        (cp.is_finite() && cp > 0.0).then_some(cp)
    }

    /// (P, h) flash. h in J/mol.
    fn ph_flash_mole_tab(&self, p: f64, h: f64, pc: f64) -> R<PhOut> {
        let err = Err(OutOfTable("PHFLSH"));
        if !self.in_p(p) {
            note_p_out(p);
            return err;
        }
        let i = self.p_index(p, pc);
        let nh = self.nh;
        let r0 = Self::idx(i, 0);
        let r1 = Self::idx(i + 1, 0);
        if !(self.h[r0 + 1] <= h
            && self.h[r1 + 1] <= h
            && h <= self.h[r0 + nh]
            && h <= self.h[r1 + nh])
        {
            return err;
        }
        let j0 = ((h - self.hmin) / self.dh) as i64;
        let mut jl = j0 + 1;
        let mut ju = j0 + 2;
        let mut span = ONE;
        let xa = |j: i64| self.x[(r0 as i64 + j) as usize];
        let xb = |j: i64| self.x[(r1 as i64 + j) as usize];
        loop {
            let (kl_a, kl_b, ku_a);
            loop {
                let a = jl;
                if BIG < xa(jl) {
                    jl -= 1;
                    span += ONE;
                }
                let b = jl;
                if BIG < xb(jl) {
                    jl -= 1;
                    span += ONE;
                }
                let c = ju;
                if BIG < xa(ju) {
                    ju += 1;
                    span += ONE;
                }
                if xb(ju) <= BIG {
                    kl_a = a;
                    kl_b = b;
                    ku_a = c;
                    break;
                }
                ju += 1;
                span += ONE;
            }
            if !(BIG < xa(ku_a) || BIG < xb(kl_b) || BIG < xa(kl_a)) {
                break;
            }
        }
        let (jl, ju) = (jl as usize, ju as usize);
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        let mut o = PhOut::default();
        let mut q = 0.0;
        if p < pc {
            let s1 = self.nh + 1;
            let s2 = self.nh + 2;
            let hl = (self.h[r1 + s1] - self.h[r0 + s1]) * wp + self.h[r0 + s1];
            let hv = (self.h[r1 + s2] - self.h[r0 + s2]) * wp + self.h[r0 + s2];
            o.hl = hl;
            o.hv = hv;
            let qq = (h - hl) / (hv - hl);
            let c = if qq <= ONE { qq } else { ONE };
            q = if 0.0 <= c { c } else { 0.0 };
        }
        let qloc = if p < pc { q } else { ONE };
        o.q = if p < pc { q } else { ONE };
        let wh = (h - self.h[r0 + jl]) / (span * self.dh);
        let d = wp * wh;
        let (al, au, bl, bu) = (r0 + jl, r0 + ju, r1 + jl, r1 + ju);
        let bil_t = |a: &[f64]| -> f64 {
            ((a[bl] - a[al]) + (((a[bu] + a[al]) - a[bl]) - a[au]) * wh) * wp
                + (a[au] - a[al]) * wh
                + a[al]
        };
        o.t = bil_t(&self.t);
        let bil_c = |a: &[[f64; 6]], n: usize| -> f64 {
            let x = a[al][n];
            (a[bl][n] - x) * wp
                + x
                + (a[au][n] - x) * wh
                + (((x + a[bu][n]) - a[bl][n]) - a[au][n]) * d
        };
        let bil_c4 = |a: &[[f64; 6]]| -> f64 {
            let n = 4;
            ((a[bl][n] - a[al][n]) + (((a[bu][n] + a[al][n]) - a[bl][n]) - a[au][n]) * wh) * wp
                + (a[au][n] - a[al][n]) * wh
                + a[al][n]
        };
        let (mut sla, mut slb, mut sva, mut svb) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for n in 0..4 {
            let v = bil_c(&self.xv, n);
            let l = bil_c(&self.xl, n);
            o.xv[n] = v;
            o.xl[n] = l;
            if n % 2 == 0 {
                sva += v;
                sla += l;
            } else {
                svb += v;
                slb += l;
            }
        }
        let l4 = bil_c4(&self.xl);
        let v4 = bil_c4(&self.xv);
        o.xl[4] = l4;
        o.xl[5] = ONE - (sla + slb + l4);
        o.xv[4] = v4;
        o.xv[5] = ONE - (sva + svb + v4);
        o.vl = bil_t(&self.vl);
        {
            let a = &self.vv;
            o.vv = ((a[bl] - a[al]) + (((a[bu] + a[al]) - a[bl]) - a[au]) * wh) * wp
                + wh * (a[au] - a[al])
                + a[al];
        }
        let mut qv = qloc;
        if Q_HI < qv && qv < ONE {
            let s = self.sat_at_p_no_h(p, false)?;
            o.xl = s.comp;
            o.vl = s.vl;
            o.vv = s.vv;
            qv = o.q;
            o.t = if o.t < s.t { o.t } else { s.t };
        }
        if 0.0 < qv && qv < Q_LO {
            let s = self.sat_at_p_no_h(p, true)?;
            o.xv = s.comp;
            o.t = if o.t > s.t { o.t } else { s.t };
        }
        Ok(o)
    }

    /// Saturation at T. `liquid=true` → column nh + 1 (51).
    fn sat_t_tab(&self, t: f64, liquid: bool) -> R<SatT> {
        let jj = if liquid { self.nh + 1 } else { self.nh + 2 };
        let np = self.np;
        let tfirst = self.t[Self::idx(1, jj)];
        let tlast = self.t[Self::idx(np, jj)];
        if !(tfirst <= t && t <= tlast) {
            return Err(OutOfTable("SATT"));
        }
        for k in 1..=np {
            if t <= self.t[Self::idx(k, jj)] {
                let k0 = Self::idx(k - 1, jj);
                let kk = if BIG <= self.x[Self::idx(k, jj)] {
                    k + 1
                } else {
                    k
                };
                if BIG <= self.x[k0] || BIG <= self.x[Self::idx(k, jj)] {
                    // the original loops indefinitely in this case
                    return Err(OutOfTable("SATT-loop"));
                }
                let k1 = Self::idx(kk, jj);
                let w = (t - self.t[k0]) / (self.t[k1] - self.t[k0]);
                let p0 = self.pgrid_at(k as i64 - 1);
                let p = p0 + (self.pgrid[kk] - p0) * w;
                let mut o = SatT {
                    p,
                    ..Default::default()
                };
                if liquid {
                    o.vv = self.vv[k0] + (self.vv[k1] - self.vv[k0]) * w;
                    o.comp = Self::comp_at(&self.xv, k0, k1, w);
                    o.vl = self.vl[k0] + (self.vl[k1] - self.vl[k0]) * w;
                } else {
                    o.vl = self.vl[k0] + (self.vl[k1] - self.vl[k0]) * w;
                    o.comp = Self::comp_at(&self.xl, k0, k1, w);
                    o.vv = self.vv[k0] + (self.vv[k1] - self.vv[k0]) * w;
                }
                return Ok(o);
            }
        }
        Err(OutOfTable("SATT"))
    }

    /// (T, P) flash. Outside the interpolable cases (quality
    /// jump > 0.5 or enthalpy jump > 1000 J/mol between rows) EVAP calls
    /// REFPROP: here an error.
    fn tp_flash_tab(&self, t: f64, p: f64, pc: f64) -> R<TpOut> {
        let err = Err(OutOfTable("TPFLSH"));
        if !self.in_p(p) {
            note_p_out(p);
            return err;
        }
        let i = self.p_index(p, pc);
        let nh = self.nh;
        let r0 = Self::idx(i, 0);
        let r1 = Self::idx(i + 1, 0);
        if !(self.t[r0 + 1] <= t
            && self.t[r1 + 1] <= t
            && t <= self.t[r0 + nh]
            && t <= self.t[r1 + nh])
        {
            return err;
        }
        if nh < 1 {
            return err;
        }
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        let (s1, s2) = (self.nh + 1, self.nh + 2);
        let hl = (self.h[r1 + s1] - self.h[r0 + s1]) * wp + self.h[r0 + s1];
        let hv = (self.h[r1 + s2] - self.h[r0 + s2]) * wp + self.h[r0 + s2];
        let dhs = hv - hl;
        // row i
        let mut found0 = None;
        for j in self.col_from_t(i, 1, t)..=nh {
            let k = r0 + j;
            if t <= self.t[k] && self.x[k - 1] < BIG && self.x[k] < BIG {
                let w = (t - self.t[k - 1]) / (self.t[k] - self.t[k - 1]);
                let xa = 0.0 / dhs + self.x[k - 1];
                let xb = NEG0 / dhs + self.x[k];
                let vl = (self.vl[k] - self.vl[k - 1]) * w + self.vl[k - 1];
                let vv = (self.vv[k] - self.vv[k - 1]) * w + self.vv[k - 1];
                let x = xa + (xb - xa) * w;
                let hh = (self.h[k] - self.h[k - 1]) * w + self.h[k - 1];
                let cv = Self::comp_at(&self.xv, k - 1, k, w);
                let cl = Self::comp_at(&self.xl, k - 1, k, w);
                found0 = Some((x, vl, vv, hh, cl, cv));
                break;
            }
        }
        let (x0, vl0, vv0, h0, cl0, cv0) =
            found0.unwrap_or((0.0, 0.0, 0.0, 0.0, [0.0; 6], [0.0; 6]));
        // row i+1
        let mut found1 = None;
        for j in self.col_from_t(i + 1, 1, t)..=nh {
            let k = r1 + j;
            if t <= self.t[k] && self.x[k - 1] < BIG && self.x[k] < BIG {
                let w = (t - self.t[k - 1]) / (self.t[k] - self.t[k - 1]);
                let xa = 0.0 / dhs + self.x[k - 1];
                let xb = NEG0 / dhs + self.x[k];
                let vl = (self.vl[k] - self.vl[k - 1]) * w + self.vl[k - 1];
                let x1 = xa + (xb - xa) * w;
                let vv = (self.vv[k] - self.vv[k - 1]) * w + self.vv[k - 1];
                let hh = (self.h[k] - self.h[k - 1]) * w + self.h[k - 1];
                let cv = Self::comp_at(&self.xv, k - 1, k, w);
                let cl = Self::comp_at(&self.xl, k - 1, k, w);
                found1 = Some((x1 - x0, vl, vv, hh, cl, cv));
                break;
            }
        }
        let (dx, vl1, vv1, h1, cl1, cv1) =
            found1.unwrap_or((0.0 - x0, 0.0, 0.0, 0.0, [0.0; 6], [0.0; 6]));
        if dx.abs() > DX_MAX {
            return Err(OutOfTable("TPFLSH-dx"));
        }
        let q = x0 + dx * wp;
        let vl = vl0 + (vl1 - vl0) * wp;
        let vv = vv0 + (vv1 - vv0) * wp;
        let dh = h1 - h0;
        if dh.abs() > DH_MAX {
            return Err(OutOfTable("TPFLSH-dh"));
        }
        let mut o = TpOut {
            q,
            vl,
            vv,
            hl,
            hv,
            ..Default::default()
        };
        o.h = h0 + wp * dh;
        o.v = (ONE - q) * vl + q * vv;
        for n in 0..6 {
            o.xl[n] = cl0[n] + (cl1[n] - cl0[n]) * wp;
            o.xv[n] = cv0[n] + (cv1[n] - cv0[n]) * wp;
        }
        o.xl[5] = cl0[5] + wp * (cl1[5] - cl0[5]);
        o.xv[5] = cv0[5] + wp * (cv1[5] - cv0[5]);
        Ok(o)
    }
}

/// Output of the (P, quality) flash.
#[derive(Debug, Clone, Copy, Default)]
pub struct PqOut {
    pub h: f64,
    pub t: f64,
    pub xl: [f64; 6],
    pub xv: [f64; 6],
    pub v: f64,
    pub vl: f64,
    pub vv: f64,
    pub hl: f64,
    pub hv: f64,
}

/// Nodes kept by a (P, quality) flash and their weights: columns below and
/// above the quality on the lower (`la`, `ua`) and upper (`lb`, `ub`)
/// pressure rows, starting at `r0` and `r1`.
struct PqNodes {
    r0: usize,
    r1: usize,
    la: usize,
    lb: usize,
    ua: usize,
    ub: usize,
    wqa: f64,
    wqb: f64,
    wp: f64,
}

impl PqNodes {
    /// Composition component `n` at the point.
    #[inline]
    fn comp(&self, a: &[[f64; 6]], n: usize) -> f64 {
        let va = a[self.la][n] + (a[self.ua][n] - a[self.la][n]) * self.wqa;
        let vb = a[self.lb][n] + (a[self.ub][n] - a[self.lb][n]) * self.wqb;
        va + (vb - va) * self.wp
    }
}

impl Table {
    /// (P, quality q) flash: search of the nodes, then interpolation.
    fn pq_flash_mole_tab(&self, p: f64, q: f64, pc: f64) -> R<PqOut> {
        Ok(self.pq_state(q, &self.pq_nodes(p, q, pc)?))
    }

    /// Nodes of the (P, quality q) flash.
    ///
    /// For each of the two pressure rows around `p`, the columns that bracket
    /// `q` are searched, then the states found are interpolated in quality
    /// along the rows and in pressure between them. The search runs as a small
    /// state machine (`Step`) that reproduces EVAP's choice of columns next
    /// to the saturation line and to the empty cells of the table.
    fn pq_nodes(&self, p: f64, q: f64, pc: f64) -> R<PqNodes> {
        let err = Err(OutOfTable("PQFLSH"));
        if !self.in_p(p) {
            note_p_out(p);
            return err;
        }
        let i = self.p_index(p, pc);
        let nh = self.nh as i64;
        let r0 = Self::idx(i, 0) as i64;
        let r1 = Self::idx(i + 1, 0) as i64;
        let x0 = |j: i64| self.x[(r0 + j) as usize];
        let x1 = |j: i64| self.x[(r1 + j) as usize];
        if x0(1) > q || x1(1) > q || q > x0(nh) || q > x1(nh) {
            return err;
        }
        let wp = (p - self.pgrid[i]) / (self.pgrid[i + 1] - self.pgrid[i]);
        // Saturated liquid and saturated vapor columns.
        let col_liq = self.nh as i64 + 1;
        let col_vap = self.nh as i64 + 2;
        let (mut la, mut ub, mut ua, mut lb) = (0i64, 0i64, 0i64, 0i64);
        if nh >= 2 {
            #[derive(Clone, Copy)]
            enum Step {
                /// Load the candidate columns.
                Start,
                /// Test the candidate columns of the lower-pressure row.
                Row0,
                /// Test the candidate columns of the upper-pressure row.
                Row1,
            }
            // Suffix 0: lower-pressure row, 1: upper-pressure row. `lo*`/`hi*`
            // are the candidate columns on either side of `q`, `q_lo`/`q_hi*`
            // the qualities there, `la`/`ua` and `lb`/`ub` the columns kept.
            // Columns outside `first..=last` bracket q on neither row.
            let first = {
                let above = |r: i64| {
                    let r = r as usize;
                    2 + self.index.x_max_to[r + 2..=r + self.nh].partition_point(|&m| !(m > q))
                };
                above(r0).min(above(r1)) as i64
            };
            let last = {
                let below = |r: i64| {
                    let r = r as usize;
                    1 + self.index.x_min_from[r + 1..r + self.nh].partition_point(|&m| m < q)
                };
                below(r0).max(below(r1)) as i64
            };
            for j in first..=last {
                // Fast path: when q is bracketed by neither row at column j,
                // the state machine below leaves la/lb/ua/ub unchanged. Same
                // comparisons as the machine, so NaN behaves identically.
                if (!(x0(j) > q) || !(q > x0(j - 1))) && (!(x1(j) > q) || !(q > x1(j - 1))) {
                    continue;
                }
                let mut lo1_saved = j - 1;
                let mut q_hi1 = x1(j);
                let mut hi1_saved = j;
                let mut q_hi0 = x0(j);
                let mut lo0_saved = j - 1;
                let mut col = j;
                let mut ub_next = ub;
                let mut ua_next = ua;
                let mut hi0 = 0i64;
                let mut lo0_filled = true;
                let mut lo0 = 0i64;
                let mut lo1 = 0i64;
                let mut step = Step::Start;
                let mut guard = 0u32;
                loop {
                    guard += 1;
                    if guard > 100_000 {
                        return Err(OutOfTable("PQFLSH-loop"));
                    }
                    match step {
                        Step::Start => {
                            lo0_filled = true;
                            hi0 = col;
                            ua = ua_next;
                            lo1 = lo1_saved;
                            lo0 = lo0_saved;
                            col = hi1_saved;
                            step = Step::Row0;
                        }
                        Step::Row0 => {
                            if !(q_hi0 > q) {
                                step = Step::Row1;
                                continue;
                            }
                            let q_lo = x0(lo0);
                            if !(q > q_lo) {
                                step = Step::Row1;
                                continue;
                            }
                            if 0.0 > q_lo {
                                lo0 = col_liq;
                            }
                            if q_hi0 > ONE {
                                let mut hi = hi0;
                                if 100.0 > q_hi0 {
                                    hi = col_vap;
                                }
                                hi0 = hi;
                                q_hi0 = x0(hi);
                            }
                            ub = ub_next;
                            let q_lo = x0(lo0);
                            let lt = !(q_lo >= BIG);
                            lo0 = lo0 - 1 + lt as i64;
                            lo0_filled = lo0_filled && lt;
                            ub_next = ub;
                            la = lo0;
                            if !(q_hi0 >= BIG) {
                                ua_next = hi0;
                                ua = ua_next;
                                if lo0_filled {
                                    step = Step::Row1;
                                    continue;
                                }
                                lo1_saved = lo1;
                                hi1_saved = col;
                                lo0_saved = lo0;
                                col = hi0;
                                step = Step::Start;
                                continue;
                            }
                            hi1_saved = col;
                            col = hi0 + 1;
                            lo1_saved = lo1;
                            ua_next = col;
                            lo0_saved = lo0;
                            q_hi0 = x0(col);
                            step = Step::Start;
                        }
                        Step::Row1 => {
                            if !(q_hi1 > q) {
                                break;
                            }
                            let q_lo = x1(lo1);
                            if !(q > q_lo) {
                                break;
                            }
                            if 0.0 > q_lo {
                                lo1 = col_liq;
                            }
                            if q_hi1 > ONE {
                                if 100.0 > q_hi1 {
                                    col = col_vap;
                                }
                                q_hi1 = x1(col);
                            }
                            let q_lo = x1(lo1);
                            lo1 = lo1 - 1 + (!(q_lo >= BIG)) as i64;
                            lb = lo1;
                            if !(q_hi1 < BIG) {
                                col += 1;
                                ub_next = col;
                                q_hi1 = x1(col);
                                step = Step::Row0;
                                continue;
                            }
                            ub_next = col;
                            if q_lo >= BIG {
                                step = Step::Row0;
                                continue;
                            }
                            break;
                        }
                    }
                }
                ub = ub_next;
            }
        }
        let (la, lb, ua, ub) = (
            (r0 + la) as usize,
            (r1 + lb) as usize,
            (r0 + ua) as usize,
            (r1 + ub) as usize,
        );
        let wqa = (q - self.x[la]) / (self.x[ua] - self.x[la]);
        let wqb = (q - self.x[lb]) / (self.x[ub] - self.x[lb]);
        Ok(PqNodes { r0: r0 as usize, r1: r1 as usize, la, lb, ua, ub, wqa, wqb, wp })
    }

    /// State of the (P, quality q) flash at the nodes `nd`.
    fn pq_state(&self, q: f64, nd: &PqNodes) -> PqOut {
        let &PqNodes { r0: s0, r1: s1, la, lb, ua, ub, wqa, wqb, wp } = nd;
        let lin = |a: &[f64]| -> f64 {
            let va = (a[ua] - a[la]) * wqa + a[la];
            let vb = (a[ub] - a[lb]) * wqb + a[lb];
            va + (vb - va) * wp
        };
        let mut o = PqOut {
            h: lin(&self.h),
            t: lin(&self.t),
            ..Default::default()
        };
        for n in 0..5 {
            o.xl[n] = nd.comp(&self.xl, n);
            o.xv[n] = nd.comp(&self.xv, n);
        }
        o.xl[5] = ((((ONE - o.xl[0]) - o.xl[1]) - o.xl[2]) - o.xl[3]) - o.xl[4];
        o.xv[5] = ((((ONE - o.xv[0]) - o.xv[1]) - o.xv[2]) - o.xv[3]) - o.xv[4];
        o.vl = lin(&self.vl);
        {
            let a = &self.vv;
            let va = wqa * (a[ua] - a[la]) + a[la];
            let vb = wqb * (a[ub] - a[lb]) + a[lb];
            o.vv = va + (vb - va) * wp;
        }
        o.v = (ONE - q) * o.vl + q * o.vv;
        let (col_liq, col_vap) = (self.nh + 1, self.nh + 2);
        o.hl = (self.h[s1 + col_liq] - self.h[s0 + col_liq]) * wp + self.h[s0 + col_liq];
        o.hv = wp * (self.h[s1 + col_vap] - self.h[s0 + col_vap]) + self.h[s0 + col_vap];
        o
    }
}

#[cfg(test)]
mod parse_tests {
    use super::*;

    /// A truncated, empty or non-table text is an error, not a panic.
    #[test]
    fn parse_bad_text_is_err() {
        let txt = std::fs::read_to_string("data/fluids/R32.evp").unwrap();
        let short: String = txt.lines().take(40).collect::<Vec<_>>().join("\n");
        let half = &txt[..txt.len() / 2];
        for t in [short.as_str(), half, "", "<html>404</html>\n"] {
            assert!(Table::parse(t).is_err());
        }
    }

    /// Just above the dew line the TP flash of the table fails; the
    /// superheat target interpolates there.
    #[test]
    fn superheated_vapor_near_dew() {
        let tb = Table::load("data/fluids/R32.evp").unwrap();
        let p = tb.sat_t(278.15, false).unwrap().p;
        let dew = tb.sat_at_p(p, false).unwrap();
        let (h0, _) = tb.superheated_vapor(dew.t, p, 0.0).unwrap();
        assert!((h0 - dew.h).abs() < 1e-9);
        for sh in [0.1, 0.3, 0.5, 1.0, 2.0, 5.0] {
            assert!(tb.superheated_vapor(dew.t, p, sh).is_ok(), "sh {sh}");
        }
        // Unchanged where the flash succeeds.
        let f = tb.tp_flash(dew.t + 5.0, p, tb.pc).unwrap();
        assert_eq!(tb.superheated_vapor(dew.t, p, 5.0).unwrap(), (f.h, f.vv));
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn low_table_continuity() {
        // The low-pressure table (same REFPROP files as EVAP), when present,
        // must agree
        // with the main table in the overlap [pmin, 1.2 pmin]: exactly at
        // pmin (a node of both grids), within the main table's linear
        // interpolation error (its pressure step is ~8 times coarser)
        // in between.
        for f in ["R32", "R22", "R134a", "R1234yf", "Propane", "R152a"] {
            let mut tb = Table::load(format!("data/fluids/{f}.evp")).expect("table");
            // Shipped for R32, generated locally by tools/gen_low_tables.sh
            // for the others.
            let Some(low) = tb.low.take() else { continue };
            for liquid in [true, false] {
                let a = tb.sat_at_p(tb.pmin, liquid).unwrap();
                let b = low.sat_at_p(tb.pmin, liquid).unwrap();
                assert!((a.t - b.t).abs() < 1e-6 && (a.h - b.h).abs() < 1e-3, "{f} at pmin");
            }
            for k in 1..=5 {
                let p = tb.pmin * (1.0 + 0.03 * k as f64);
                for liquid in [true, false] {
                    let a = tb.sat_at_p(p, liquid).unwrap();
                    let b = low.sat_at_p(p, liquid).unwrap();
                    assert!((a.t - b.t).abs() < 0.1, "{f} p={p} T {} {}", a.t, b.t);
                    assert!((a.h - b.h).abs() < 10.0, "{f} p={p} h {} {}", a.h, b.h);
                }
                let v = tb.sat_at_p(p, false).unwrap();
                let h = v.h + 1500.0;
                let a = tb.ph_flash_mole(p, h, tb.pc).unwrap();
                let b = low.ph_flash_mole(p, h, tb.pc).unwrap();
                assert!((a.t - b.t).abs() < 0.05, "{f} p={p} T(ph) {} {}", a.t, b.t);
            }
            // Below pmin the main table delegates.
            let p = 0.9 * tb.pmin;
            tb.low = Some(low);
            assert!(tb.sat_at_p(p, false).is_ok());
        }
    }

    use super::*;

    #[test]
    fn tokenize_glued_negative() {
        let t = tokens(" 0.2826530612244898D+03-0.1356547664122734D-01 0.66D+03");
        assert_eq!(
            t,
            vec![
                "0.2826530612244898D+03",
                "-0.1356547664122734D-01",
                "0.66D+03"
            ]
        );
    }
}

#[cfg(test)]
mod fluid_tests {
    use super::*;

    #[test]
    fn r32_header_constants() {
        let tb = Table::load("data/fluids/R32.evp").expect("R32");
        assert!((tb.mm - 52.024).abs() < 1e-9);
        assert!((tb.pc - 5782.0).abs() < 1e-6);
    }

    #[test]
    fn r444a_constants_are_not_r32() {
        assert!(fluid_known("R444A"));
        let (mm, pc, tc, vc) = fluid_constants("R444A");
        assert!((mm - 96.7).abs() < 0.01, "mm={mm}");
        assert!((pc - 4173.8).abs() < 0.1, "pc={pc}");
        assert!((tc - 375.95).abs() < 0.01, "tc={tc}");
        assert!((vc - 0.2031).abs() < 1e-5, "vc={vc}");
    }

    #[test]
    fn r446a_constants_are_not_r32() {
        assert!(fluid_known("R446A"));
        let (mm, pc, tc, vc) = fluid_constants("R446A");
        assert!((mm - 63.123).abs() < 1e-3, "mm={mm}");
        assert!((pc - 5630.0).abs() < 0.1, "pc={pc}");
        assert!((tc - 357.35).abs() < 0.01, "tc={tc}");
        assert!((vc - 0.1606).abs() < 1e-5, "vc={vc}");
    }

    #[test]
    fn ammonia_constants_are_not_r32() {
        assert!(fluid_known("Ammonia"));
        let (mm, pc, tc, vc) = fluid_constants("Ammonia");
        assert!((mm - 17.03052).abs() < 1e-5, "mm={mm}");
        assert!((pc - 11333.0).abs() < 0.1, "pc={pc}");
        assert!((tc - 405.40).abs() < 0.01, "tc={tc}");
        assert!((vc - 0.07569).abs() < 1e-5, "vc={vc}");
    }

    #[test]
    fn co2_constants_are_not_r32() {
        assert!(fluid_known("CO2"));
        let (mm, pc, tc, vc) = fluid_constants("CO2");
        assert!((mm - 44.0095).abs() < 1e-4, "mm={mm}");
        assert!((pc - 7377.3).abs() < 0.1, "pc={pc}");
        assert!((tc - 304.1282).abs() < 0.1, "tc={tc}");
        assert!((vc - 0.09411).abs() < 1e-5, "vc={vc}");
    }

    #[test]
    fn r161_constants_are_not_r32() {
        assert!(fluid_known("R161"));
        let (mm, pc, tc, vc) = fluid_constants("R161");
        assert!((mm - 48.0595).abs() < 1e-4, "mm={mm}");
        assert!((pc - 5009.98).abs() < 0.1, "pc={pc}");
        assert!((tc - 375.25).abs() < 0.1, "tc={tc}");
        assert!((vc - 0.15916).abs() < 1e-5, "vc={vc}");
    }

    #[test]
    fn r450a_constants_are_not_r32() {
        assert!(fluid_known("R450A"));
        let (mm, pc, tc, vc) = fluid_constants("R450A");
        assert!((mm - 108.67).abs() < 0.01, "mm={mm}");
        assert!((pc - 3814.0).abs() < 1.0, "pc={pc}");
        assert!((tc - 379.02).abs() < 0.1, "tc={tc}");
        assert!((vc - 0.2208).abs() < 1e-4, "vc={vc}");
        let comp = blend_molar_masses(
            "R450A",
            &["0.42".to_string(), "0.58".to_string()],
            mm,
        );
        assert_eq!(comp.len(), 2);
        assert!((comp[0] - 102.032).abs() < 1e-6);
        assert!((comp[1] - 114.042).abs() < 1e-6);
    }

    #[test]
    fn r410a_table_flash() {
        let tb = Table::load("data/fluids/R410A.evp").expect("R410A");
        assert_eq!(tb.fluid, "R410A");
        let l = tb.sat_at_p(500.0, true).expect("hl");
        let v = tb.sat_at_p(500.0, false).expect("hv");
        let f = tb.ph_flash(500.0, 0.5 * (l.h + v.h), tb.pc).expect("flash");
        assert!((f.q - 0.5).abs() < 0.01);
        let pq = tb.pq_flash(500.0, 0.2, tb.pc).expect("pq");
        assert!(pq.h > l.h && pq.h < v.h);
    }

    #[test]
    fn r134a_table_flash() {
        let tb = Table::load("data/fluids/R134a.evp").expect("R134a");
        assert_eq!(tb.fluid, "R134a");
        let l = tb.sat_at_p(500.0, true).expect("hl");
        let v = tb.sat_at_p(500.0, false).expect("hv");
        let f = tb.ph_flash(500.0, 0.5 * (l.h + v.h), tb.pc).expect("flash");
        assert!((f.q - 0.5).abs() < 0.01);
    }

    #[test]
    fn trnprp_saturated_matches_evap() {
        // EVAP values between two pressure rows (non-nodal
        // T_sat). EVAP interpolates this way, even though CoolProp gives
        // higher viscosities/conductivities: this is the bit-for-bit
        // reference, do not "fix" it.
        let tb = Table::load("data/fluids/R32.evp").expect("R32");
        let (mu_l, k_l) = tb
            .trnprp(271.62368785956147, 774.1029931918243, tb.pc, false)
            .expect("trnprp 1");
        assert!((mu_l - 1.507711280642169e-4).abs() / 1.507711280642169e-4 < 1e-9);
        assert!((k_l - 1.4421204515284236e-4).abs() / 1.4421204515284236e-4 < 1e-9);
        let (mu_l2, k_l2) = tb
            .trnprp(256.18556997835253, 454.5047899305373, tb.pc, false)
            .expect("trnprp 2");
        assert!((mu_l2 - 1.7480671079939228e-4).abs() / 1.7480671079939228e-4 < 1e-9);
        assert!((k_l2 - 1.521552780436215e-4).abs() / 1.521552780436215e-4 < 1e-9);
    }
}


impl Table {
    /// Mass quality of a two-phase state (`q` molar quality of the table, phase compositions `xl`, `xv`).
    /// Pure fluid: unchanged.
    pub fn mass_quality(&self, q: f64, xl: &[f64; 6], xv: &[f64; 6]) -> f64 {
        let n = self.comp_mm.len();
        if n == 0 || q <= 0.0 || q >= 1.0 {
            return q;
        }
        let (mut ml, mut mv) = (0.0, 0.0);
        let (mut sl, mut sv) = (0.0, 0.0);
        for i in 0..n {
            let (l, v) = if i + 1 < n { (xl[i], xv[i]) } else { (1.0 - sl, 1.0 - sv) };
            ml += l * self.comp_mm[i];
            mv += v * self.comp_mm[i];
            sl += l;
            sv += v;
        }
        q * mv / (q * mv + (1.0 - q) * ml)
    }

    /// Inverse of [`mass_quality`](Self::mass_quality) for a given state.
    pub fn mole_quality(&self, x: f64, xl: &[f64; 6], xv: &[f64; 6]) -> f64 {
        let n = self.comp_mm.len();
        if n == 0 || x <= 0.0 || x >= 1.0 {
            return x;
        }
        let (mut ml, mut mv) = (0.0, 0.0);
        let (mut sl, mut sv) = (0.0, 0.0);
        for i in 0..n {
            let (l, v) = if i + 1 < n { (xl[i], xv[i]) } else { (1.0 - sl, 1.0 - sv) };
            ml += l * self.comp_mm[i];
            mv += v * self.comp_mm[i];
            sl += l;
            sv += v;
        }
        x * ml / (x * ml + (1.0 - x) * mv)
    }

    /// Molar enthalpy (J/mol) at (P, mass quality x): iteration on the molar quality.
    pub fn h_from_mass_x(&self, p: f64, x: f64) -> Option<f64> {
        let l = self.sat_at_p(p, true).ok()?;
        let v = self.sat_at_p(p, false).ok()?;
        if self.comp_mm.is_empty() || x <= 0.0 || x >= 1.0 {
            return Some(l.h + x * (v.h - l.h));
        }
        let mut q = x;
        for _ in 0..30 {
            let h = l.h + q * (v.h - l.h);
            let f = self.ph_flash_mole(p, h, self.pc).ok()?;
            let qn = self.mole_quality(x, &f.xl, &f.xv);
            if (qn - q).abs() < 1e-10 {
                q = qn;
                break;
            }
            q = qn;
        }
        Some(l.h + q * (v.h - l.h))
    }
}

impl Table {
    /// (P, h) flash; the returned quality is the **mass** quality (EVAP):
    /// identical to the table molar quality for a pure fluid.
    pub fn ph_flash(&self, p: f64, h: f64, pc: f64) -> R<PhOut> {
        let mut o = self.ph_flash_mole(p, h, pc)?;
        if !self.comp_mm.is_empty() && !crate::knob_set!("MOLE_X") {
            o.q = self.mass_quality(o.q, &o.xl, &o.xv);
        }
        Ok(o)
    }

    /// (P, mass quality) flash.
    pub fn pq_flash(&self, p: f64, x: f64, pc: f64) -> R<PqOut> {
        if self.comp_mm.is_empty() || x <= 0.0 || x >= 1.0 || crate::knob_set!("MOLE_X") || crate::knob_set!("PQ_DIRECT") {
            return self.pq_flash_mole(p, x, pc);
        }
        let tb = self.low_at(p).unwrap_or(self);
        // The iteration on the molar quality only needs the compositions
        // that `mole_quality` reads; the state is interpolated once, at the end.
        let n = (self.comp_mm.len() - 1).min(5);
        let mut q = x;
        let mut nd = tb.pq_nodes(p, q, pc)?;
        for _ in 0..30 {
            let (mut xl, mut xv) = ([0.0; 6], [0.0; 6]);
            for i in 0..n {
                xl[i] = nd.comp(&tb.xl, i);
                xv[i] = nd.comp(&tb.xv, i);
            }
            let qn = self.mole_quality(x, &xl, &xv);
            if (qn - q).abs() < 1e-10 {
                break;
            }
            q = qn;
            nd = tb.pq_nodes(p, q, pc)?;
        }
        Ok(tb.pq_state(q, &nd))
    }
}

impl Table {
    /// Molar masses of the liquid and vapor phases (g/mol) of a two-phase state; pure fluid: `mm`.
    pub fn phase_mm(&self, xl: &[f64; 6], xv: &[f64; 6]) -> (f64, f64) {
        let n = self.comp_mm.len();
        if n == 0 || crate::knob_set!("MOLE_X") {
            return (self.mm, self.mm);
        }
        let (mut ml, mut mv, mut sl, mut sv) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let (l, v) = if i + 1 < n { (xl[i], xv[i]) } else { (1.0 - sl, 1.0 - sv) };
            ml += l * self.comp_mm[i];
            mv += v * self.comp_mm[i];
            sl += l;
            sv += v;
        }
        (ml, mv)
    }
}

/// Public property routines: the table itself, or the low-pressure
/// extension below `pmin`.
impl Table {
    pub fn vols_pt(&self, p: f64, t: f64, pc: f64) -> Option<(f64, f64)> {
        if let Some(l) = self.low_at(p) {
            return l.vols_pt(p, t, pc);
        }
        self.vols_pt_tab(p, t, pc)
    }

    pub fn sat_at_p_no_h(&self, p: f64, liquid: bool) -> R<SatP> {
        if let Some(l) = self.low_at(p) {
            return l.sat_at_p_no_h(p, liquid);
        }
        self.sat_at_p_no_h_tab(p, liquid)
    }

    pub fn sat_at_p(&self, p: f64, liquid: bool) -> R<SatP> {
        if let Some(l) = self.low_at(p) {
            return l.sat_at_p(p, liquid);
        }
        self.sat_at_p_tab(p, liquid)
    }

    pub fn trnprp(&self, t: f64, p: f64, pc: f64, vapor: bool) -> R<(f64, f64)> {
        if let Some(l) = self.low_at(p) {
            return l.trnprp(t, p, pc, vapor);
        }
        self.trnprp_tab(t, p, pc, vapor)
    }

    pub fn cp_sat(&self, p: f64, vapor: bool) -> Option<f64> {
        if let Some(l) = self.low_at(p) {
            return l.cp_sat(p, vapor);
        }
        self.cp_sat_tab(p, vapor)
    }

    pub fn cp(&self, p: f64, _t: f64, vapor: bool) -> Option<f64> {
        if let Some(l) = self.low_at(p) {
            return l.cp(p, _t, vapor);
        }
        self.cp_tab(p, _t, vapor)
    }

    pub fn ph_flash_mole(&self, p: f64, h: f64, pc: f64) -> R<PhOut> {
        if let Some(l) = self.low_at(p) {
            return l.ph_flash_mole(p, h, pc);
        }
        let r = self.ph_flash_mole_tab(p, h, pc);
        if r.is_err() && crate::knob_set!("TABLE_ERR") {
            eprintln!("PHFLSH out of table: p={p} h={h} (pmin {} h {}..{})", self.pmin, self.hmin, self.hmax);
        }
        r
    }

    pub fn tp_flash(&self, t: f64, p: f64, pc: f64) -> R<TpOut> {
        if let Some(l) = self.low_at(p) {
            return l.tp_flash(t, p, pc);
        }
        self.tp_flash_tab(t, p, pc)
    }

    /// Vapor at `t_dew + sh` and `p` (an outlet superheat target):
    /// `(h, vv)` in J/mol and L/mol. The table's TP flash fails just above
    /// the dew line (`TPFLSH-dx`: the quality jumps between two nodes), where
    /// EVAP calls REFPROP; there (below 4 K of superheat) the state is
    /// interpolated linearly in superheat between the saturated vapor and
    /// the first superheat up to 5 K the flash accepts. When the flash
    /// succeeds its result is returned unchanged (validated cases keep their
    /// values).
    pub fn superheated_vapor(&self, t_dew: f64, p: f64, sh: f64) -> R<(f64, f64)> {
        let err = match self.tp_flash(t_dew + sh, p, self.pc) {
            Ok(f) => return Ok((f.h, f.vv)),
            Err(e) => e,
        };
        if !(0.0..4.0).contains(&sh) {
            return Err(err);
        }
        let dew = self.sat_at_p(p, false)?;
        if sh < 1.0e-9 {
            return Ok((dew.h, dew.vv));
        }
        for sh_ok in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0] {
            if sh_ok <= sh {
                continue;
            }
            if let Ok(f) = self.tp_flash(t_dew + sh_ok, p, self.pc) {
                let w = sh / sh_ok;
                return Ok((dew.h + w * (f.h - dew.h), dew.vv + w * (f.vv - dew.vv)));
            }
        }
        Err(err)
    }

    pub fn pq_flash_mole(&self, p: f64, q: f64, pc: f64) -> R<PqOut> {
        if let Some(l) = self.low_at(p) {
            return l.pq_flash_mole(p, q, pc);
        }
        self.pq_flash_mole_tab(p, q, pc)
    }

    /// Saturation at T; below the table's lowest saturation temperature the
    /// low-pressure table is used.
    pub fn sat_t(&self, t: f64, liquid: bool) -> R<SatT> {
        let r = self.sat_t_tab(t, liquid);
        if r.is_err() {
            if let Some(l) = self.low.as_deref() {
                let jj = if liquid { self.nh + 1 } else { self.nh + 2 };
                if t < self.t[Self::idx(1, jj)] {
                    return l.sat_t(t, liquid);
                }
            }
        }
        r
    }
}
