//! Reader for the REFPROP fluid files shipped with EVAP-COND (`FLUIDS/*.FLD`
//! and `FLUIDS/HMX.BNC`): Helmholtz equation of state (FEQ), ideal-gas heat
//! capacity (CPP), binary mixing parameters (Kunz-Wagner reducing
//! functions) and departure functions. Used for the fluids without a
//! built-in equation of state in [`crate::evap::eos_gen`], where EVAP and
//! EVAP-COND call REFPROP (heat capacities of the phases of a mixture).

use std::path::{Path, PathBuf};

use crate::evap::eos_gen::{Cp0, Pure, Term};

/// Directory of the fluid files for a table at `table_path`: `FLUIDS/`
/// next to the table's directory (EVAP-COND layout), then `$EVAP_FLUIDS`,
/// then `FLUIDS/` at the crate root.
pub fn find_dir(table_path: &str) -> Option<PathBuf> {
    let p = Path::new(table_path);
    let mut c = Vec::new();
    if let Some(d) = p.parent() {
        c.push(d.join("FLUIDS"));
        if let Some(dd) = d.parent() {
            c.push(dd.join("FLUIDS"));
        }
    }
    if let Ok(v) = std::env::var("EVAP_FLUIDS") {
        c.push(PathBuf::from(v));
    }
    c.push(Path::new(env!("CARGO_MANIFEST_DIR")).join("FLUIDS"));
    c.into_iter().find(|d| d.join("HMX.BNC").is_file())
}

/// File stem of a constituent (also its name in the `[A/B]` keys of
/// HMX.BNC).
pub fn file_stem(name: &str) -> String {
    match name.to_ascii_uppercase().as_str() {
        "PROPANE" | "R290" => "PROPANE".into(),
        "ISOBUTANE" | "R600A" => "ISOBUTAN".into(),
        "BUTANE" | "R600" => "BUTANE".into(),
        "R1234ZE(E)" | "R1234ZE" | "R1234ZEE" => "R1234ZEE".into(),
        n => n.into(),
    }
}

/// Constituents (file stems) of the blends known to the tables, in the
/// order of their mass fractions in the table header.
pub fn blend(fluid: &str) -> Option<&'static [&'static str]> {
    Some(match fluid.to_ascii_uppercase().as_str() {
        "R454B" => &["R32", "R1234YF"],
        "R452B" => &["R32", "R125", "R1234YF"],
        "R407C" => &["R32", "R125", "R134A"],
        "R404A" => &["R125", "R134A", "R143A"],
        "R410A" => &["R32", "R125"],
        "R507A" => &["R125", "R143A"],
        "R513A" => &["R1234YF", "R134A"],
        "R450A" => &["R134A", "R1234ZEE"],
        "R444A" => &["R32", "R152A", "R1234ZEE"],
        "R446A" => &["R32", "R1234ZEE", "BUTANE"],
        _ => return None,
    })
}

fn num(s: &str) -> Option<f64> {
    s.replace(['D', 'd'], "E").parse().ok()
}

/// Numbers of a data line (text before `!`), `None` for comment lines.
fn nums(line: &str) -> Option<Vec<f64>> {
    let t = line.trim_start();
    if t.is_empty() || t.starts_with(['?', '!', ':', '#']) {
        return None;
    }
    let body = t.split('!').next().unwrap_or("");
    let v: Vec<f64> = body.split_whitespace().map_while(num).collect();
    if v.is_empty() {
        None
    } else {
        Some(v)
    }
}

/// Data lines following line `start` (comment lines skipped; a line whose
/// first token is not a number, such as the Cp0 pointer, yields NaN).
fn data_after(lines: &[&str], start: usize) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    for l in &lines[start + 1..] {
        let t = l.trim_start();
        if t.starts_with('#') {
            break;
        }
        if t.is_empty() || t.starts_with(['?', '!', ':']) {
            continue;
        }
        match nums(l) {
            Some(v) => out.push(v),
            None => out.push(vec![f64::NAN]),
        }
    }
    out
}

/// Text of a fluid file (Latin-1).
fn read_text(path: &Path) -> Result<String, String> {
    let b = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(b.iter().map(|&c| c as char).collect())
}

fn leak<T>(v: Vec<T>) -> &'static [T] {
    Box::leak(v.into_boxed_slice())
}

/// Residual terms of an FEQ / departure block: `nn` normal terms
/// a τ^t δ^d exp(−δ^l), then `ng` general terms
/// a τ^t δ^d exp(η(δ−ε)^l + β(τ−γ)^m) (Gaussian when l = m = 2,
/// exp(−δ^l − τ^m) when η = β = −1 and ε = γ = 0).
fn feq_terms(rows: &[Vec<f64>], nn: usize, ng: usize) -> Result<Vec<Term>, String> {
    let mut t = Vec::new();
    for r in rows.iter().take(nn) {
        if r.len() < 4 {
            return Err(format!("normal term {r:?}"));
        }
        t.push(Term::Exp { a: r[0], t: r[1], d: r[2], l: r[3], m: 0.0 });
    }
    for r in rows.iter().skip(nn).take(ng) {
        if r.len() < 9 {
            return Err(format!("Gaussian term {r:?}"));
        }
        let (a, tt, d, l, m, eta, beta, gamma, eps) = (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]);
        if l == 2.0 && m == 2.0 {
            t.push(Term::Gauss { a, t: tt, d, eta, beta, gamma, eps });
        } else if eta == -1.0 && beta == -1.0 && eps == 0.0 && gamma == 0.0 {
            t.push(Term::Exp { a, t: tt, d, l, m });
        } else {
            return Err(format!("unsupported term {r:?}"));
        }
    }
    if t.len() != nn + ng {
        return Err(format!("{} terms read, {} expected", t.len(), nn + ng));
    }
    Ok(t)
}

/// Molar mass [g/mol] of `<dir>/<stem>.FLD`.
pub fn molar_mass(dir: &Path, stem: &str) -> Result<f64, String> {
    let path = dir.join(format!("{stem}.FLD"));
    let text = read_text(&path)?;
    let lines: Vec<&str> = text.lines().collect();
    let eos = lines
        .iter()
        .position(|l| l.trim_start().starts_with("#EOS"))
        .ok_or_else(|| format!("{stem}: no #EOS"))?;
    data_after(&lines, eos + 1).get(5).map(|r| r[0]).ok_or_else(|| format!("{stem}: no molar mass"))
}

/// A pure fluid read from `<dir>/<stem>.FLD`.
pub(crate) fn load_pure(dir: &Path, stem: &str) -> Result<Pure, String> {
    let path = dir.join(format!("{stem}.FLD"));
    let text = read_text(&path)?;
    let lines: Vec<&str> = text.lines().collect();
    let eos = lines
        .iter()
        .position(|l| l.trim_start().starts_with("#EOS"))
        .ok_or_else(|| format!("{stem}: no #EOS"))?;
    if !lines.get(eos + 1).is_some_and(|l| l.trim_start().starts_with("FEQ")) {
        return Err(format!("{stem}: equation of state is not FEQ"));
    }
    let d = data_after(&lines, eos + 1);
    // Tmin, Tmax, pmax, ρmax, Cp0 pointer, M, Ttp, ptp, ρtp, Tnbp, ω,
    // (Tc, pc, ρc), (Tr, ρr), R, counts, terms.
    if d.len() < 16 {
        return Err(format!("{stem}: FEQ block too short"));
    }
    let (tr, rhor) = (d[12][0], *d[12].get(1).ok_or("reducing line")?);
    let c = &d[14];
    if c.len() < 4 || c.iter().skip(4).take(2).any(|&v| v != 0.0) {
        return Err(format!("{stem}: term counts {c:?}"));
    }
    let terms = feq_terms(&d[15..], c[0] as usize, c[2] as usize)?;

    let aux = (0..lines.len())
        .find(|&i| lines[i].trim_start().starts_with("#AUX") && lines.get(i + 1).is_some_and(|l| l.trim_start().starts_with("CPP")))
        .ok_or_else(|| format!("{stem}: no CPP"))?;
    let a = data_after(&lines, aux + 1);
    // Tmin, Tmax, -, -, (Tred, Cpred), counts, terms.
    if a.len() < 6 {
        return Err(format!("{stem}: CPP block too short"));
    }
    let (t_red, cp_red) = (a[4][0], a[4][1]);
    let n = &a[5];
    if n.iter().skip(2).any(|&v| v != 0.0) {
        return Err(format!("{stem}: Cp0 hyperbolic terms not supported"));
    }
    let (np, ne) = (n[0] as usize, n[1] as usize);
    let scale = cp_red / crate::evap::eos::R;
    let poly: Vec<(f64, f64)> = a[6..6 + np].iter().map(|r| (r[0] * scale, r[1])).collect();
    let planck: Vec<(f64, f64)> = a[6 + np..6 + np + ne].iter().map(|r| (r[0] * scale, r[1] * t_red)).collect();
    Ok(Pure { tr, rhor, terms: leak(terms), cp0: Cp0 { tr: t_red, poly: leak(poly), planck: leak(planck) } })
}

/// Binary interaction of constituents `a`, `b` (file stems), in this
/// order: Kunz-Wagner β_T, γ_T, β_v, γ_v, F and the departure function.
/// A pair absent from HMX.BNC gets the ideal-solution defaults (REFPROP
/// would estimate them).
pub(crate) struct Binary {
    pub kw: (f64, f64, f64, f64, f64),
    pub dep: &'static [Term],
    #[allow(dead_code)]
    pub model: String,
}

pub(crate) fn load_binary(dir: &Path, a: &str, b: &str) -> Result<Binary, String> {
    let path = dir.join("HMX.BNC");
    let text = read_text(&path)?;
    let lines: Vec<&str> = text.lines().collect();
    let k1 = format!("[{a}/{b}]");
    let k2 = format!("[{b}/{a}]");
    let found = lines.iter().position(|l| l.starts_with('?') && (l.contains(&k1) || l.contains(&k2)));
    let Some(i) = found else {
        return Ok(Binary { kw: (1.0, 1.0, 1.0, 1.0, 0.0), dep: &[], model: "none".into() });
    };
    let swap = !lines[i].contains(&k1);
    let ml = lines[i + 1..]
        .iter()
        .find(|l| {
            let t = l.trim_start();
            !t.starts_with('?') && t.split_whitespace().nth(1).is_some_and(|w| num(w).is_some()) && t.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
        })
        .ok_or_else(|| format!("{a}/{b}: no model line"))?;
    let tok: Vec<&str> = ml.split_whitespace().collect();
    let model = tok[0].to_string();
    let v: Vec<f64> = tok[1..6].iter().map(|w| num(w).unwrap_or(f64::NAN)).collect();
    let (mut bt, gt, mut bv, gv, f) = (v[0], v[1], v[2], v[3], v[4]);
    if swap {
        bt = 1.0 / bt;
        bv = 1.0 / bv;
    }
    let dep: Vec<Term> = if model == "XR0" {
        Vec::new()
    } else {
        let m = (0..lines.len())
            .find(|&j| lines[j].trim_start().starts_with("#MXM") && lines.get(j + 1).is_some_and(|l| l.split_whitespace().next() == Some(model.as_str())))
            .ok_or_else(|| format!("mixture model {model} not found"))?;
        let d: Vec<Vec<f64>> = data_after(&lines, m + 1).into_iter().filter(|r| !r[0].is_nan()).collect();
        // Default values, counts, terms.
        let c = &d[1];
        let (nn, nkw, ng) = (c[0] as usize, c[3] as usize, c[5] as usize);
        if ng != 0 {
            return Err(format!("{model}: Gaussian departure terms not supported"));
        }
        let rows = &d[2..];
        let mut t = Vec::new();
        for r in rows.iter().take(nn) {
            t.push(Term::Exp { a: r[0], t: r[1], d: r[2], l: r[3], m: 0.0 });
        }
        for r in rows.iter().skip(nn).take(nkw) {
            t.push(Term::Kw { a: r[0], t: r[1], d: r[2], eta: r[3], eps: r[4], beta: r[5], gamma: r[6] });
        }
        if t.len() != nn + nkw {
            return Err(format!("{model}: {} terms read, {} expected", t.len(), nn + nkw));
        }
        t
    };
    Ok(Binary { kw: (bt, gt, bv, gv, f), dep: leak(dep), model })
}
