//! R32 equation of state (Tillner-Roth & Yokozeki 1997), as read from
//! `R32.FLD` by REFPROP 10. Used by EVAP for cv/cp (REFPROP THERM
//! routine), no table.
//!
//! REFPROP convention: `phir(i, j)` = τ^i δ^j ∂^(i+j)φʳ/∂τ^i∂δ^j.

use crate::evap::eos_iso;

const TC: f64 = 351.255; // T reduction [K]
const RHOC: f64 = 8.1500846; // ρ reduction [mol/L]
pub const R: f64 = 8.3144598; // J/(mol K) — R CODATA 2014 imposed by REFPROP 10

/// a(i), t(i), d(i), l(i)
const TERMS: [(f64, f64, f64, f64); 19] = [
    (1.046634, 0.25, 1., 0.),
    (-0.5451165, 1.0, 2., 0.),
    (-0.002448595, -0.25, 5., 0.),
    (-0.04877002, -1.0, 1., 0.),
    (0.03520158, 2.0, 1., 0.),
    (0.00162275, 2.0, 3., 0.),
    (0.2377225e-4, 0.75, 8., 0.),
    (0.029149, 0.25, 4., 0.),
    (0.003386203, 18.0, 4., 4.),
    (-0.004202444, 26.0, 4., 3.),
    (0.0004782025, -1.0, 8., 1.),
    (-0.005504323, 25.0, 3., 4.),
    (-0.02418396, 1.75, 5., 1.),
    (0.4209034, 4.0, 1., 2.),
    (-0.4616537, 5.0, 1., 2.),
    (-1.200513, 1.0, 3., 1.),
    (-2.59155, 1.5, 1., 1.),
    (-1.400145, 1.0, 2., 1.),
    (0.8263017, 0.5, 3., 1.),
];

/// Cp0 (CPP model): constant + 4 Planck-Einstein terms.
const CP0_C0: f64 = 4.004486;
const CP0_EXP: [(f64, f64); 4] = [(1.160761, 798.0), (2.645151, 4185.0), (5.794987, 1806.0), (1.129475, 11510.0)];

#[derive(Debug, Clone, Copy, Default)]
pub struct Phir {
    pub p00: f64,
    pub p01: f64,
    pub p02: f64,
    pub p10: f64,
    pub p11: f64,
    pub p20: f64,
}

/// Runs `f` on the isotherm `t` (the terms of `TERMS`, as listed for the
/// mixtures in `eos_gen`).
fn with_isotherm<T>(t: f64, f: impl FnOnce(&eos_iso::Iso) -> T) -> T {
    eos_iso::with_iso(|i| {
        // 0: never given to an `Eos`.
        i.set(0, t, TC, RHOC, std::iter::once((1.0, crate::evap::eos_gen::r32_terms())));
        f(i)
    })
}

pub fn phir(t: f64, rho: f64) -> Phir {
    phir_impl::<true>(t, rho)
}

/// φʳ derivatives; with `FULL = false` only `p01` is accumulated (all the
/// pressure needs), by the same operations as the full sum.
fn phir_impl<const FULL: bool>(t: f64, rho: f64) -> Phir {
    let tau = TC / t;
    let del = rho / RHOC;
    let lt = tau.ln();
    let ld = del.ln();
    let mut o = Phir::default();
    // The exponents l(i) are the integers 1..4: δ^l is computed once per
    // value (same powf calls as before, so the same bits).
    let del_pow = [0.0, del.powf(1.0), del.powf(2.0), del.powf(3.0), del.powf(4.0)];
    for &(a, ti, di, li) in TERMS.iter() {
        let dl = if li > 0.0 { del_pow[li as usize] } else { 0.0 };
        let mut ex = ti * lt + di * ld;
        if li > 0.0 {
            ex -= dl;
        }
        let term = a * ex.exp();
        let dk = di - li * dl;
        o.p01 += term * dk;
        if FULL {
            o.p00 += term;
            o.p02 += term * (dk * (dk - 1.0) - li * li * dl);
            o.p10 += term * ti;
            o.p11 += term * ti * dk;
            o.p20 += term * ti * (ti - 1.0);
        }
    }
    o
}

/// cp0 [J/(mol K)], with the operation order of REFPROP CP0.
pub fn cp0(t: f64) -> f64 {
    // polynomial term: pow(T/1, 0) * c0 = c0 exactly (pow(x, 0) = 1 for every x).
    let mut s = CP0_C0;
    for &(v, th) in CP0_EXP.iter() {
        let x = th / t;
        let e = x.exp();
        let d = 1.0 - e;
        let q = e / (d * d);
        s += x * x * v * q;
    }
    s * R
}

/// φ⁰(2,0) = 1 − cp0/R (itau=2, idel=0).
pub fn phi0_20(t: f64) -> f64 {
    1.0 - cp0(t) / R
}

/// Pressure [kPa] at (T, ρ [mol/L]): ρRT(1 + δφʳ_δ).
pub fn pressure(t: f64, rho: f64) -> f64 {
    rho * R * t * (1.0 + phir_impl::<false>(t, rho).p01)
}

/// Density [mol/L] at (T, P) by Newton on [`pressure`] from `rho0`
/// (the root of the phase `rho0` lies in). `None` if it does not converge.
pub fn rho_tp(t: f64, p: f64, rho0: f64) -> Option<f64> {
    if !eos_iso::direct() {
        return with_isotherm(t, |i| i.rho_at_p(p, rho0));
    }
    let mut r = rho0;
    for _ in 0..50 {
        let h = r * 1.0e-6;
        let (f, d) = (pressure(t, r) - p, (pressure(t, r + h) - pressure(t, r - h)) / (2.0 * h));
        if !(d > 0.0) {
            return None;
        }
        let dr = f / d;
        r -= dr;
        if !(r > 0.0) {
            return None;
        }
        if dr.abs() < 1.0e-12 * r {
            return Some(r);
        }
    }
    None
}

/// The last few heat capacities, keyed by the exact (T, ρ): along a tube
/// the pressure of a section does not change between the iterations, so the
/// saturated phases of a pure fluid come back unchanged about every other
/// call. Per thread; `F` identifies the fluid.
pub(crate) struct CvcpMemo<F> {
    slots: [Option<(F, u64, u64, (f64, f64))>; 4],
    next: usize,
}

impl<F: PartialEq + Copy> CvcpMemo<F> {
    pub(crate) const fn new() -> Self {
        CvcpMemo { slots: [None; 4], next: 0 }
    }

    pub(crate) fn get(&self, fluid: F, t: f64, rho: f64) -> Option<(f64, f64)> {
        let (t, rho) = (t.to_bits(), rho.to_bits());
        self.slots.iter().flatten().find(|s| s.2 == rho && s.1 == t && s.0 == fluid).map(|s| s.3)
    }

    pub(crate) fn put(&mut self, fluid: F, t: f64, rho: f64, v: (f64, f64)) {
        self.slots[self.next] = Some((fluid, t.to_bits(), rho.to_bits(), v));
        self.next = (self.next + 1) % self.slots.len();
    }
}

thread_local! {
    static CVCP: std::cell::RefCell<CvcpMemo<()>> = const { std::cell::RefCell::new(CvcpMemo::new()) };
    /// Last (T, φ⁰(2,0)): the two phases of a point share their temperature.
    static PHI0: std::cell::Cell<(f64, f64)> = const { std::cell::Cell::new((f64::NAN, f64::NAN)) };
}

/// (cv, cp) in J/(mol K), formulas of REFPROP THERM.
pub fn cvcp(t: f64, rho: f64) -> (f64, f64) {
    if let Some(v) = CVCP.with(|m| m.borrow().get((), t, rho)) {
        return v;
    }
    let (t0, p0) = PHI0.with(|c| c.get());
    let phi0 = if t0 == t { p0 } else { phi0_20(t) };
    PHI0.with(|c| c.set((t, phi0)));
    let v = cvcp_with_phi0(t, rho, phi0);
    CVCP.with(|m| m.borrow_mut().put((), t, rho, v));
    v
}

fn cvcp_with_phi0(t: f64, rho: f64, phi0_20: f64) -> (f64, f64) {
    let f = if eos_iso::direct() {
        let f = phir(t, rho);
        eos_iso::IsoDer { p01: f.p01, p02: f.p02, p11: f.p11, p20: f.p20 }
    } else {
        with_isotherm(t, |i| i.derivatives(rho))
    };
    let d12 = 1.0 + f.p01;
    let cv = -((phi0_20 + f.p20) * R);
    let l88 = d12 + f.p01 + f.p02;
    let cp = ((d12 - f.p11) * (d12 - f.p11) * R) / l88 + cv;
    (cv, cp)
}

/// ∫cp0 dT [J/mol] without integration constant:
/// R [c0 T + Σ v θ / (exp(θ/T) − 1)].
pub fn h0_int(t: f64) -> f64 {
    let mut s = CP0_C0 * t;
    for &(v, th) in CP0_EXP.iter() {
        s += v * th / ((th / t).exp() - 1.0);
    }
    s * R
}

/// Enthalpy [J/mol] from (T, ρ) without the reference constant:
/// h0(T) + RT (τ φʳ_τ + δ φʳ_δ).
pub fn h_tr_noref(t: f64, rho: f64) -> f64 {
    let f = phir(t, rho);
    h0_int(t) + R * t * (f.p10 + f.p01)
}


/// Reference constant of the REFPROP enthalpy [J/mol] (IIR reference of
/// `R32.FLD`), fitted on two EVAP dryout enthalpies at 1159.55 kPa
/// (DOE 194; both give 11623.2676928011 to 1e-10).
const H_REF: f64 = 11623.2676928011;

/// Enthalpy [J/mol] at (T, ρ [mol/L]) from the equation of state, as
/// REFPROP's ENTHAL.
pub fn h_tr(t: f64, rho: f64) -> f64 {
    h_tr_noref(t, rho) + H_REF
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The isotherm form gives the direct sums to rounding, and its density
    /// root satisfies the pressure.
    #[test]
    fn isotherm_matches_direct_sums() {
        for t in [215.0, 260.0, 290.0, 330.0] {
            for rho in [0.01, 0.5, 2.0, 18.0, 24.0] {
                let a = phir(t, rho);
                let b = with_isotherm(t, |i| i.derivatives(rho));
                for (a, b) in [(a.p01, b.p01), (a.p02, b.p02), (a.p11, b.p11), (a.p20, b.p20)] {
                    assert!((a - b).abs() < 1e-12 * a.abs().max(1.0), "T {t} rho {rho}: {a} {b}");
                }
            }
        }
        for (t, p) in [(280.0, 800.0), (250.0, 200.0), (320.0, 1500.0)] {
            let r = rho_tp(t, p, p / (R * t)).unwrap();
            assert!((pressure(t, r) / p - 1.0).abs() < 1e-12);
        }
    }

    /// EVAP dryout enthalpies (DOE 194, R32): h_g at the dew point
    /// of the table, through the equation of state.
    #[test]
    fn enthalpy_matches_evap_dryout() {
        let tb = crate::evap::table::Table::load("data/fluids/R32.evp").unwrap();
        for (p, h_e) in [(1159.550043065134, 383.55357378918313), (1159.5575903833212, 383.5535857504844)] {
            let d = tb.sat_at_p(p, false).unwrap();
            let h = h_tr(d.t, 1.0 / d.vv) / tb.mm;
            assert!((h - h_e).abs() < 1e-9, "{h} vs {h_e}");
        }
    }
}
