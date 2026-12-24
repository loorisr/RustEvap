//! Helmholtz equations of state for the fluids other than R32, in the
//! REFPROP formulation, used where EVAP calls the equation of state
//! instead of its property table (target enthalpy of the superheat
//! search, saturated vapor enthalpy at dryout, heat capacities).
//!
//! Pure fluids: R-134a (Tillner-Roth & Baehr 1994), propane (Lemmon,
//! McLinden & Wagner 2009), R-125 (Lemmon & Jacobsen 2005).
//! R-410A: R-32 + R-125 mixture of Lemmon & Jacobsen (2004), Kunz-Wagner
//! reducing functions plus the R32/R125 departure function.
//! Other fluids: read from the REFPROP files shipped with EVAP-COND
//! ([`crate::evap::fld`]); mixtures with the Kunz-Wagner reducing
//! functions and departure functions of HMX.BNC, re-evaluated at the phase
//! compositions where EVAP and EVAP-COND do (heat capacities of the phases).
//!
//! Enthalpies carry an additive constant fitted on the saturated vapor
//! enthalpy of the property table ([`Eos::h_ref`]), so that they are on the
//! same reference state as the table.

use crate::evap::eos::R;
use crate::evap::eos_iso;

/// One residual term: a τ^t δ^d exp(−δ^l − τ^m), or, for a Gaussian term,
/// a τ^t δ^d exp(η(δ−ε)² + β(τ−γ)²).
/// A Kunz-Wagner departure term is a τ^t δ^d exp(−η(δ−ε)² − β(δ−γ)).
#[derive(Clone, Copy, Debug)]
pub(crate) enum Term {
    Exp { a: f64, t: f64, d: f64, l: f64, m: f64 },
    Gauss { a: f64, t: f64, d: f64, eta: f64, beta: f64, gamma: f64, eps: f64 },
    Kw { a: f64, t: f64, d: f64, eta: f64, eps: f64, beta: f64, gamma: f64 },
}

const fn e(a: f64, t: f64, d: f64, l: f64) -> Term {
    Term::Exp { a, t, d, l, m: 0.0 }
}
const fn em(a: f64, t: f64, d: f64, l: f64, m: f64) -> Term {
    Term::Exp { a, t, d, l, m }
}
const fn g(a: f64, t: f64, d: f64, eta: f64, beta: f64, gamma: f64, eps: f64) -> Term {
    Term::Gauss { a, t, d, eta, beta, gamma, eps }
}

/// τ and δ derivatives: `pij` = τ^i δ^j ∂^(i+j)α/∂τ^i∂δ^j.
#[derive(Debug, Clone, Copy, Default)]
pub struct Der {
    pub p00: f64,
    pub p01: f64,
    pub p02: f64,
    pub p10: f64,
    pub p11: f64,
    pub p20: f64,
}

impl Der {
    fn add(&mut self, w: f64, o: &Der) {
        self.p00 += w * o.p00;
        self.p01 += w * o.p01;
        self.p02 += w * o.p02;
        self.p10 += w * o.p10;
        self.p11 += w * o.p11;
        self.p20 += w * o.p20;
    }
}

/// Quantities shared by every term set of one (τ, δ) evaluation: ln τ, ln δ
/// and δ^l, τ^m per distinct exponent. Each is computed by the same call on
/// the same input as before, so sharing them across the constituents and
/// departure functions leaves every bit unchanged.
struct EvalCtx {
    tau: f64,
    del: f64,
    lt: f64,
    ld: f64,
    dpow: [(f64, f64); 16],
    tpow: [(f64, f64); 16],
}

impl EvalCtx {
    fn new(tau: f64, del: f64) -> Self {
        EvalCtx { tau, del, lt: tau.ln(), ld: del.ln(), dpow: [(f64::NAN, 0.0); 16], tpow: [(f64::NAN, 0.0); 16] }
    }
}

fn pow_cached(cache: &mut [(f64, f64); 16], base: f64, e: f64) -> f64 {
    for slot in cache.iter_mut() {
        if slot.0 == e {
            return slot.1;
        }
        if slot.0.is_nan() {
            *slot = (e, base.powf(e));
            return slot.1;
        }
    }
    base.powf(e)
}

/// Sum over `terms`; with `FULL = false` only `p01` is accumulated (the
/// pressure needs nothing else), by the same operations as the full sum.
fn eval<const FULL: bool>(terms: &[Term], c: &mut EvalCtx) -> Der {
    let (tau, del, lt, ld) = (c.tau, c.del, c.lt, c.ld);
    let mut o = Der::default();
    for term in terms {
        // ln(term) = ln a + t ln τ + d ln δ + f(δ) + g(τ):
        // D = δ ∂ln/∂δ, dD = δ ∂D/∂δ, likewise for τ.
        let (a, ex, dd, ddd, dt, ddt) = match *term {
            Term::Exp { a, t, d, l, m } => {
                let (fl, dl) = if l > 0.0 {
                    let x = pow_cached(&mut c.dpow, del, l);
                    (-x, l * x)
                } else {
                    (0.0, 0.0)
                };
                let (fm, dm) = if m > 0.0 {
                    let x = pow_cached(&mut c.tpow, tau, m);
                    (-x, m * x)
                } else {
                    (0.0, 0.0)
                };
                (a, t * lt + d * ld + fl + fm, d - dl, -l * dl, t - dm, -m * dm)
            }
            Term::Gauss { a, t, d, eta, beta, gamma, eps } => {
                let f = eta * (del - eps).powi(2) + beta * (tau - gamma).powi(2);
                (
                    a,
                    t * lt + d * ld + f,
                    d + 2.0 * eta * del * (del - eps),
                    2.0 * eta * del * (2.0 * del - eps),
                    t + 2.0 * beta * tau * (tau - gamma),
                    2.0 * beta * tau * (2.0 * tau - gamma),
                )
            }
            Term::Kw { a, t, d, eta, eps, beta, gamma } => {
                let f = -eta * (del - eps).powi(2) - beta * (del - gamma);
                (
                    a,
                    t * lt + d * ld + f,
                    d - 2.0 * eta * del * (del - eps) - beta * del,
                    -2.0 * eta * del * (2.0 * del - eps) - beta * del,
                    t,
                    0.0,
                )
            }
        };
        let v = a * ex.exp();
        o.p01 += v * dd;
        if FULL {
            o.p00 += v;
            o.p02 += v * (dd * dd - dd + ddd);
            o.p10 += v * dt;
            o.p20 += v * (dt * dt - dt + ddt);
            o.p11 += v * dd * dt;
        }
    }
    o
}

/// Ideal-gas heat capacity: cp0/R = Σ c (T/Tr)^k + Σ v (θ/T)² e^(θ/T)/(e^(θ/T) − 1)².
pub(crate) struct Cp0 {
    pub(crate) tr: f64,
    pub(crate) poly: &'static [(f64, f64)],
    pub(crate) planck: &'static [(f64, f64)],
}

impl Cp0 {
    fn cp0_r(&self, t: f64) -> f64 {
        let mut s = 0.0;
        for &(c, k) in self.poly {
            s += c * (t / self.tr).powf(k);
        }
        for &(v, th) in self.planck {
            let x = th / t;
            let ex = x.exp();
            s += v * x * x * ex / ((ex - 1.0) * (ex - 1.0));
        }
        s
    }
    /// ∫cp0/R dT without integration constant [K].
    fn h0_r(&self, t: f64) -> f64 {
        let mut s = 0.0;
        for &(c, k) in self.poly {
            s += c * self.tr * (t / self.tr).powf(k + 1.0) / (k + 1.0);
        }
        for &(v, th) in self.planck {
            s += v * th / ((th / t).exp() - 1.0);
        }
        s
    }
}

pub(crate) struct Pure {
    pub(crate) tr: f64,
    pub(crate) rhor: f64,
    pub(crate) terms: &'static [Term],
    pub(crate) cp0: Cp0,
}

const R32: Pure = Pure {
    tr: 351.255,
    rhor: 8.1500846,
    terms: &[
        e(1.046634, 0.25, 1., 0.),
        e(-0.5451165, 1.0, 2., 0.),
        e(-0.002448595, -0.25, 5., 0.),
        e(-0.04877002, -1.0, 1., 0.),
        e(0.03520158, 2.0, 1., 0.),
        e(0.00162275, 2.0, 3., 0.),
        e(0.2377225e-4, 0.75, 8., 0.),
        e(0.029149, 0.25, 4., 0.),
        e(0.003386203, 18.0, 4., 4.),
        e(-0.004202444, 26.0, 4., 3.),
        e(0.0004782025, -1.0, 8., 1.),
        e(-0.005504323, 25.0, 3., 4.),
        e(-0.02418396, 1.75, 5., 1.),
        e(0.4209034, 4.0, 1., 2.),
        e(-0.4616537, 5.0, 1., 2.),
        e(-1.200513, 1.0, 3., 1.),
        e(-2.59155, 1.5, 1., 1.),
        e(-1.400145, 1.0, 2., 1.),
        e(0.8263017, 0.5, 3., 1.),
    ],
    cp0: Cp0 {
        tr: 1.0,
        poly: &[(4.004486, 0.0)],
        planck: &[(1.160761, 798.0), (2.645151, 4185.0), (5.794987, 1806.0), (1.129475, 11510.0)],
    },
};

const R125: Pure = Pure {
    tr: 339.173,
    rhor: 4.779,
    terms: &[
        e(0.01451899, 1.0, 4., 0.),
        e(5.28076, 0.669, 1., 0.),
        e(-8.67658, 1.05, 1., 0.),
        e(0.7501127, 2.75, 1., 0.),
        e(0.7590023, 0.956, 2., 0.),
        e(4.777189, 2.0, 1., 1.),
        e(-3.330988, 2.75, 1., 1.),
        e(3.775673, 2.38, 2., 1.),
        e(-2.290919, 3.37, 2., 1.),
        e(0.8888268, 3.47, 3., 1.),
        e(-0.6234864, 2.63, 4., 1.),
        e(-0.04127263, 3.45, 5., 1.),
        e(-0.08455389, 0.72, 1., 2.),
        e(-0.1308752, 4.23, 5., 2.),
        e(0.008344962, 0.2, 1., 3.),
        em(-1.532005, 4.5, 2., 2., 1.7),
        em(-0.05883649, 29.0, 3., 3., 7.0),
        em(0.02296658, 24.0, 5., 3., 6.0),
    ],
    cp0: Cp0 {
        tr: 1.0,
        poly: &[(3.063, 0.1)],
        planck: &[(2.303, 314.0), (5.086, 756.0), (7.3, 1707.0)],
    },
};

const R134A: Pure = Pure {
    tr: 374.18,
    rhor: 4.978830171,
    terms: &[
        e(0.05586817, -0.5, 2., 0.),
        e(0.498223, 0.0, 1., 0.),
        e(0.02458698, 0.0, 3., 0.),
        e(0.0008570145, 0.0, 6., 0.),
        e(0.0004788584, 1.5, 6., 0.),
        e(-1.800808, 1.5, 1., 0.),
        e(0.2671641, 2.0, 1., 0.),
        e(-0.04781652, 2.0, 2., 0.),
        e(0.01423987, 1.0, 5., 1.),
        e(0.3324062, 3.0, 2., 1.),
        e(-0.007485907, 5.0, 2., 1.),
        e(0.0001017263, 1.0, 4., 2.),
        e(-0.5184567, 5.0, 1., 2.),
        e(-0.08692288, 5.0, 4., 2.),
        e(0.2057144, 6.0, 1., 2.),
        e(-0.005000457, 10.0, 2., 2.),
        e(0.0004603262, 10.0, 4., 2.),
        e(-0.003497836, 10.0, 1., 3.),
        e(0.006995038, 18.0, 5., 3.),
        e(-0.01452184, 22.0, 3., 3.),
        e(-0.0001285458, 50.0, 10., 4.),
    ],
    cp0: Cp0 {
        tr: 374.18,
        poly: &[(-0.629789, 0.0), (7.292937, 0.5), (5.154411, 0.75)],
        planck: &[],
    },
};

const PROPANE: Pure = Pure {
    tr: 369.89,
    rhor: 5.0,
    terms: &[
        e(0.042910051, 1.0, 4., 0.),
        e(1.7313671, 0.33, 1., 0.),
        e(-2.4516524, 0.8, 1., 0.),
        e(0.34157466, 0.43, 2., 0.),
        e(-0.46047898, 0.90, 2., 0.),
        e(-0.66847295, 2.46, 1., 1.),
        e(0.20889705, 2.09, 3., 1.),
        e(0.19421381, 0.88, 6., 1.),
        e(-0.22917851, 1.09, 6., 1.),
        e(-0.60405866, 3.25, 2., 2.),
        e(0.066680654, 4.62, 3., 2.),
        g(0.017534618, 0.76, 1., -0.963, -2.33, 0.684, 1.283),
        g(0.33874242, 2.50, 1., -1.977, -3.47, 0.829, 0.6936),
        g(0.22228777, 2.75, 1., -1.917, -3.15, 1.419, 0.788),
        g(-0.23219062, 3.05, 2., -2.307, -3.19, 0.817, 0.473),
        g(-0.09220694, 2.55, 2., -2.546, -0.92, 1.5, 0.8577),
        g(-0.47575718, 8.40, 4., -3.28, -18.8, 1.426, 0.271),
        g(-0.017486824, 6.75, 1., -14.6, -547.8, 1.093, 0.948),
    ],
    cp0: Cp0 {
        tr: 1.0,
        poly: &[(4.0, 0.0)],
        planck: &[(3.043, 393.0), (5.874, 1237.0), (9.337, 1984.0), (7.922, 4351.0)],
    },
};

/// R32/R125 departure function (Lemmon & Jacobsen 2004).
const R32_R125_DEP: [Term; 8] = [
    e(-0.0072955, 4.5, 2., 1.),
    e(0.078035, 0.57, 5., 1.),
    e(0.61007, 1.9, 1., 2.),
    e(0.64246, 1.2, 3., 2.),
    e(0.014965, 0.5, 9., 2.),
    e(-0.34049, 2.6, 2., 3.),
    e(0.085658, 11.4, 3., 3.),
    e(-0.064429, 4.5, 6., 3.),
];
/// Kunz-Wagner reducing parameters β_T, γ_T, β_v, γ_v and F_ij of R32/R125.
const R32_R125_KW: (f64, f64, f64, f64, f64) = (1.0, 1.0420901, 1.0, 1.0050934, 1.0);

/// Binary interaction of constituents `i` < `j`: Kunz-Wagner reducing
/// parameters β_T, γ_T, β_v, γ_v, the weight F_ij and the departure
/// function.
#[derive(Clone, Copy)]
struct Pair {
    i: usize,
    j: usize,
    kw: (f64, f64, f64, f64, f64),
    dep: &'static [Term],
}

thread_local! {
    /// Last heat capacities, keyed by the address of the (`'static`) fluid.
    static CVCP: std::cell::RefCell<crate::evap::eos::CvcpMemo<*const Pure>> =
        const { std::cell::RefCell::new(crate::evap::eos::CvcpMemo::new()) };
}

/// Residual terms of R32, for the dedicated module `eos`.
pub(crate) fn r32_terms() -> &'static [Term] {
    R32.terms
}

/// Equation of state of one table fluid at its fixed composition.
pub struct Eos {
    /// Unique number of this instance (a phase composition makes a new one),
    /// the key of its isotherms.
    id: u64,
    comps: Vec<(&'static Pure, f64)>,
    pairs: Vec<Pair>,
    tr: f64,
    rhor: f64,
    /// Enthalpy reference constant [J/mol].
    pub h_ref: f64,
}

/// ASHRAE reference state of a pure fluid: h = 0 for the saturated liquid
/// at −40 °C, the reference of the EVAP property tables (checked on R32,
/// R134a and propane against the table enthalpies). Constant [J/mol].
fn ash_offset(p: &'static Pure) -> f64 {
    let eos = Eos::mixture_noref(vec![p], &[1.0], Vec::new());
    let t = 233.15;
    let (rl, _) = eos.sat_t(t, 2.8 * p.rhor, 0.03).expect("ASHRAE reference state");
    -eos.h_noref(t, rl)
}

impl Eos {
    /// Equation of state of a table fluid, by name (case ignored);
    /// `None` for R32 (see `eos`) and for the fluids not ported.
    pub fn for_fluid(name: &str) -> Option<Eos> {
        let n = name.to_ascii_uppercase();
        let pure = |p: &'static Pure| {
            let mut e = Eos::mixture_noref(vec![p], &[1.0], Vec::new());
            e.h_ref = ash_offset(p);
            e
        };
        match n.as_str() {
            "R32" => Some(pure(&R32)),
            "R134A" => Some(pure(&R134A)),
            "PROPANE" | "R290" => Some(pure(&PROPANE)),
            "R125" => Some(pure(&R125)),
            "R410A" => {
                // 50/50 by mass.
                let (m32, m125) = (52.024, 120.0214);
                let x1 = (0.5 / m32) / (0.5 / m32 + 0.5 / m125);
                let pair = Pair { i: 0, j: 1, kw: R32_R125_KW, dep: &R32_R125_DEP };
                Some(Eos::mixture(vec![&R32, &R125], &[x1, 1.0 - x1], vec![pair]))
            }
            _ => None,
        }
    }

    /// Equation of state read from the REFPROP fluid files of `dir` for a
    /// pure fluid or one of the blends of [`crate::evap::fld::blend`] at
    /// the mass fractions `w` (file order).
    pub fn from_files(dir: &std::path::Path, name: &str, w: &[f64]) -> Result<Eos, String> {
        use crate::evap::fld;
        let stems: Vec<String> = match fld::blend(name) {
            Some(b) => b.iter().map(|s| s.to_string()).collect(),
            None => vec![fld::file_stem(name)],
        };
        let mut comps: Vec<&'static Pure> = Vec::new();
        for s in &stems {
            comps.push(Box::leak(Box::new(fld::load_pure(dir, s)?)));
        }
        if comps.len() == 1 {
            let mut e = Eos::mixture_noref(comps.clone(), &[1.0], Vec::new());
            e.h_ref = ash_offset(comps[0]);
            return Ok(e);
        }
        if w.len() != comps.len() {
            return Err(format!("{name}: {} mass fractions for {} constituents", w.len(), comps.len()));
        }
        let mm: Vec<f64> = stems.iter().map(|s| fld::molar_mass(dir, s)).collect::<Result<_, _>>()?;
        let inv: f64 = w.iter().zip(&mm).map(|(w, m)| w / m).sum();
        let x: Vec<f64> = w.iter().zip(&mm).map(|(w, m)| w / m / inv).collect();
        let mut pairs = Vec::new();
        for i in 0..comps.len() {
            for j in i + 1..comps.len() {
                let b = fld::load_binary(dir, &stems[i], &stems[j])?;
                pairs.push(Pair { i, j, kw: b.kw, dep: b.dep });
            }
        }
        Ok(Eos::mixture(comps, &x, pairs))
    }

    fn mixture(comps: Vec<&'static Pure>, x: &[f64], pairs: Vec<Pair>) -> Eos {
        let offs: Vec<f64> = comps.iter().map(|p| ash_offset(p)).collect();
        let mut e = Self::mixture_noref(comps, x, pairs);
        // Each component keeps its own reference state.
        e.h_ref = x.iter().zip(&offs).map(|(x, o)| x * o).sum();
        e
    }

    /// The same mixture at the mole fractions `x` (a phase composition),
    /// without enthalpy reference; `None` for a pure fluid.
    pub fn at_x(&self, x: &[f64]) -> Option<Eos> {
        if self.comps.len() < 2 || x.len() < self.comps.len() {
            return None;
        }
        // The last fraction is the complement of the others, as the table
        // flash leaves it (`Table::phase_mm`).
        let n = self.comps.len();
        let mut xs = x[..n].to_vec();
        xs[n - 1] = 1.0 - xs[..n - 1].iter().sum::<f64>();
        let comps = self.comps.iter().map(|c| c.0).collect();
        Some(Self::mixture_noref(comps, &xs, self.pairs.clone()))
    }

    /// Binary mixture at the first-component mole fraction `x1`.
    pub fn at_x1(&self, x1: f64) -> Option<Eos> {
        if self.comps.len() != 2 {
            return None;
        }
        self.at_x(&[x1, 1.0 - x1])
    }

    /// Kunz-Wagner reducing functions (GERG-2008 form).
    fn mixture_noref(comps: Vec<&'static Pure>, x: &[f64], pairs: Vec<Pair>) -> Eos {
        let mut tr = 0.0;
        let mut vr = 0.0;
        for (p, &xi) in comps.iter().zip(x) {
            tr += xi * xi * p.tr;
            vr += xi * xi / p.rhor;
        }
        let n = comps.len();
        for i in 0..n {
            for j in i + 1..n {
                let (bt, gt, bv, gv) = pairs
                    .iter()
                    .find(|q| q.i == i && q.j == j)
                    .map(|q| (q.kw.0, q.kw.1, q.kw.2, q.kw.3))
                    .unwrap_or((1.0, 1.0, 1.0, 1.0));
                let (xi, xj) = (x[i], x[j]);
                if xi + xj <= 0.0 {
                    continue;
                }
                let (a, b) = (comps[i], comps[j]);
                tr += 2.0 * xi * xj * bt * gt * (xi + xj) / (bt * bt * xi + xj) * (a.tr * b.tr).sqrt();
                let vab = 0.125 * ((1.0 / a.rhor).cbrt() + (1.0 / b.rhor).cbrt()).powi(3);
                vr += 2.0 * xi * xj * bv * gv * (xi + xj) / (bv * bv * xi + xj) * vab;
            }
        }
        static NEXT_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);
        let id = NEXT_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        Eos { id, comps: comps.into_iter().zip(x.iter().copied()).collect(), pairs, tr, rhor: 1.0 / vr, h_ref: 0.0 }
    }

    /// Mole fractions of the constituents.
    pub fn x(&self) -> Vec<f64> {
        self.comps.iter().map(|c| c.1).collect()
    }

    /// Residual Helmholtz energy derivatives at (T [K], ρ [mol/L]).
    pub fn phir(&self, t: f64, rho: f64) -> Der {
        self.phir_impl::<true>(t, rho)
    }

    /// φʳ derivatives; with `FULL = false` only `p01` is valid.
    fn phir_impl<const FULL: bool>(&self, t: f64, rho: f64) -> Der {
        let tau = self.tr / t;
        let del = rho / self.rhor;
        let mut c = EvalCtx::new(tau, del);
        let mut o = Der::default();
        for &(p, x) in &self.comps {
            o.add(x, &eval::<FULL>(p.terms, &mut c));
        }
        for q in &self.pairs {
            let w = self.comps[q.i].1 * self.comps[q.j].1 * q.kw.4;
            if w != 0.0 && !q.dep.is_empty() {
                o.add(w, &eval::<FULL>(q.dep, &mut c));
            }
        }
        o
    }

    /// Runs `f` on the isotherm `t`.
    fn with_isotherm<T>(&self, t: f64, f: impl FnOnce(&eos_iso::Iso) -> T) -> T {
        let comps = self.comps.iter().map(|&(p, x)| (x, p.terms));
        let pairs = self
            .pairs
            .iter()
            .map(|q| (self.comps[q.i].1 * self.comps[q.j].1 * q.kw.4, q.dep))
            .filter(|&(w, _)| w != 0.0);
        eos_iso::with_iso(|i| {
            i.set(self.id, t, self.tr, self.rhor, comps.chain(pairs));
            f(i)
        })
    }

    pub fn cp0(&self, t: f64) -> f64 {
        self.comps.iter().map(|&(p, x)| x * p.cp0.cp0_r(t)).sum::<f64>() * R
    }

    /// Enthalpy [J/mol] at (T, ρ [mol/L]), table reference.
    pub fn h(&self, t: f64, rho: f64) -> f64 {
        let f = self.phir(t, rho);
        let h0: f64 = self.comps.iter().map(|&(p, x)| x * p.cp0.h0_r(t)).sum::<f64>() * R;
        h0 + R * t * (f.p10 + f.p01) + self.h_ref
    }

    /// (cv, cp) [J/(mol K)] at (T, ρ [mol/L]).
    pub fn cvcp(&self, t: f64, rho: f64) -> (f64, f64) {
        // Pure fluids only: the phases of a mixture change with the quality.
        let [(pure, _)] = self.comps[..] else { return self.cvcp_at(t, rho) };
        let pure: *const Pure = pure;
        if let Some(v) = CVCP.with(|m| m.borrow().get(pure, t, rho)) {
            return v;
        }
        let v = self.cvcp_at(t, rho);
        CVCP.with(|m| m.borrow_mut().put(pure, t, rho, v));
        v
    }

    /// [`cvcp`](Self::cvcp) without the memo.
    fn cvcp_at(&self, t: f64, rho: f64) -> (f64, f64) {
        let f = if eos_iso::direct() {
            let f = self.phir(t, rho);
            eos_iso::IsoDer { p01: f.p01, p02: f.p02, p11: f.p11, p20: f.p20 }
        } else {
            self.with_isotherm(t, |i| i.derivatives(rho))
        };
        let cv = self.cp0(t) - R - f.p20 * R;
        let d12 = 1.0 + f.p01;
        let cp = cv + R * (d12 - f.p11).powi(2) / (d12 + f.p01 + f.p02);
        (cv, cp)
    }

    /// Saturated (ρ_l, ρ_v) [mol/L] at T for a pure fluid (equal pressure
    /// and Gibbs energy), from starting densities.
    pub fn sat_t(&self, t: f64, mut rl: f64, mut rv: f64) -> Option<(f64, f64)> {
        // Residual Gibbs part: g/RT − α0 = αr + δαr_δ + ln δ (α0 equal in both phases).
        let gr = |rho: f64| {
            let f = self.phir(t, rho);
            f.p00 + f.p01 + (rho / self.rhor).ln()
        };
        for _ in 0..100 {
            let fl = self.phir(t, rl);
            let fv = self.phir(t, rv);
            let pl = rl * R * t * (1.0 + fl.p01);
            let pv = rv * R * t * (1.0 + fv.p01);
            // dp/dρ = RT(1 + 2δαr_δ + δ²αr_δδ); d(g/RT)/dρ = (dp/dρ)/(ρRT).
            let dpl = R * t * (1.0 + 2.0 * fl.p01 + fl.p02);
            let dpv = R * t * (1.0 + 2.0 * fv.p01 + fv.p02);
            let e1 = pl - pv;
            let e2 = gr(rl) - gr(rv);
            let (a, b, c, d) = (dpl, -dpv, dpl / (rl * R * t), -dpv / (rv * R * t));
            let det = a * d - b * c;
            let dl = (e1 * d - b * e2) / det;
            let dv = (a * e2 - c * e1) / det;
            rl -= dl;
            rv -= dv;
            if dl.abs() < 1e-13 * rl && dv.abs() < 1e-13 * rv {
                return Some((rl, rv));
            }
        }
        None
    }

    /// Enthalpy without reference constant [J/mol].
    pub fn h_noref(&self, t: f64, rho: f64) -> f64 {
        self.h(t, rho) - self.h_ref
    }

    /// Pressure [kPa] at (T, ρ [mol/L]).
    /// Density [mol/L] at (T, P) by Newton from `rho0`.
    pub fn rho_tp(&self, t: f64, p: f64, rho0: f64) -> Option<f64> {
        if !eos_iso::direct() {
            return self.with_isotherm(t, |i| i.rho_at_p(p, rho0));
        }
        let mut r = rho0;
        for _ in 0..50 {
            let h = r * 1.0e-6;
            let (f, d) = (self.p(t, r) - p, (self.p(t, r + h) - self.p(t, r - h)) / (2.0 * h));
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

    pub fn p(&self, t: f64, rho: f64) -> f64 {
        rho * R * t * (1.0 + self.phir_impl::<false>(t, rho).p01)
    }
}

/// Equation of state of a table, once resolved by [`for_table`].
#[derive(Clone, Default)]
pub(crate) struct EosSlot(std::sync::OnceLock<Option<&'static Eos>>);

impl std::fmt::Debug for EosSlot {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self.0.get() {
            None => "EosSlot(unresolved)",
            Some(None) => "EosSlot(none)",
            Some(Some(_)) => "EosSlot(resolved)",
        })
    }
}

/// Equation of state of the table fluid (ASHRAE reference state, as the
/// table), `None` for R32 (dedicated module) and the fluids not ported.
/// Kept in the table: this is asked for at every property point, and the
/// lookup by name takes a lock shared by all the threads.
pub fn for_table(table: &crate::evap::table::Table) -> Option<&'static Eos> {
    *table.eos.0.get_or_init(|| resolve(table))
}

/// [`for_table`] without the table's own slot; cached per fluid name.
fn resolve(table: &crate::evap::table::Table) -> Option<&'static Eos> {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static CACHE: OnceLock<Mutex<HashMap<String, Option<&'static Eos>>>> = OnceLock::new();
    if table.fluid.eq_ignore_ascii_case("R32") {
        return None;
    }
    let key = table.fluid.to_ascii_uppercase();
    let mut c = CACHE.get_or_init(|| Mutex::new(HashMap::new())).lock().unwrap();
    if let Some(v) = c.get(&key) {
        return *v;
    }
    // `EOS_FLD_ONLY=1`: fluid files even where a built-in equation exists
    // (diagnostic).
    let builtin = if crate::knob_set!("EOS_FLD_ONLY") { None } else { Eos::for_fluid(&key) };
    let v = builtin
        .or_else(|| {
            // REFPROP fluid files of the table (FLUIDS/ next to it, as
            // EVAP-COND ships them).
            let dir = table.fluids_dir.as_ref()?;
            match Eos::from_files(dir, &table.fluid, &table.comp_w) {
                Ok(e) => Some(e),
                Err(m) => {
                    eprintln!("EOS {}: {m}", table.fluid);
                    None
                }
            }
        })
        .map(|eos| &*Box::leak(Box::new(eos)));
    c.insert(key, v);
    v
}

/// Surface tension [N/m] of a pure fluid, Mulero et al. (2012, 2014):
/// σ = Σ σ0 (1 − T/Tc)^n. `None` for mixtures and unlisted fluids.
pub fn surface_tension(fluid: &str, t: f64) -> Option<f64> {
    type Row = (&'static str, f64, &'static [(f64, f64)]);
    const FLUIDS: [Row; 9] = [
        ("R32", 351.255, &[(0.07147, 1.246)]),
        ("R134A", 374.21, &[(0.05801, 1.241)]),
        ("PROPANE", 369.89, &[(0.05334, 1.235), (-0.01748, 4.404)]),
        ("R290", 369.89, &[(0.05334, 1.235), (-0.01748, 4.404)]),
        ("R125", 339.173, &[(0.05252, 1.237)]),
        ("R22", 369.295, &[(3.0587, 1.41809), (-2.99856, 1.42291)]),
        ("R1234YF", 367.85, &[(0.06274, 1.394)]),
        ("R152A", 386.411, &[(0.05808, 1.2115)]),
        ("R143A", 345.857, &[(0.0537, 1.25)]),
    ];
    let &(_, tc, terms) = FLUIDS.iter().find(|f| fluid.eq_ignore_ascii_case(f.0))?;
    let tr = (1.0 - t / tc).max(0.0);
    Some(terms.iter().map(|&(s0, n)| s0 * tr.powf(n)).sum())
}

/// Surface tension [N/m] of a mixture from its liquid mole fractions
/// `xl`: mass-fraction average of the component values. EVAP's
/// (REFPROP) mixing rule is not reproduced exactly: R410A at 266.8 K,
/// 0.009875 N/m in EVAP against 0.009902 (+0.27 %), where the corresponding
/// states value is +2.6 %. `None` for unlisted mixtures.
pub fn surface_tension_mix(fluid: &str, t: f64, xl: &[f64]) -> Option<f64> {
    if !fluid.eq_ignore_ascii_case("R410A") {
        return None;
    }
    let comps = [("R32", 52.024), ("R125", 120.0214)];
    let mass: f64 = comps.iter().zip(xl).map(|(&(_, m), &x)| x * m).sum();
    let mut s = 0.0;
    for (&(name, m), &x) in comps.iter().zip(xl) {
        s += x * m / mass * surface_tension(name, t)?;
    }
    Some(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The ASHRAE reference of the generic form gives the R32 constant
    /// fitted on EVAP enthalpies.
    #[test]
    fn r32_reference_state() {
        let eos = Eos::for_fluid("R32").unwrap();
        assert!((eos.h_ref - 11623.2676928011).abs() < 1e-3, "{}", eos.h_ref);
    }

    /// The isotherm form gives the direct sums to rounding (merged terms,
    /// τ^m exponents, Gaussian terms, departure functions).
    #[test]
    fn isotherm_matches_direct_sums() {
        for name in ["R134A", "PROPANE", "R125", "R410A"] {
            let eos = Eos::for_fluid(name).unwrap();
            for t in [220.0, 270.0, 320.0] {
                for d in [0.002, 0.1, 0.4, 2.2, 2.9] {
                    let rho = d * eos.rhor;
                    let a = eos.phir(t, rho);
                    let b = eos.with_isotherm(t, |i| i.derivatives(rho));
                    for (a, b) in [(a.p01, b.p01), (a.p02, b.p02), (a.p11, b.p11), (a.p20, b.p20)] {
                        assert!((a - b).abs() < 2e-12 * a.abs().max(1.0), "{name} T {t} rho {rho}: {a} {b}");
                    }
                }
            }
        }
    }

    /// The generic form reproduces the dedicated R32 module.
    #[test]
    fn r32_matches_dedicated_module() {
        let eos = Eos::mixture_noref(vec![&R32], &[1.0], Vec::new());
        for &(t, rho) in &[(260.0, 0.3), (280.0, 25.0), (300.0, 1.2)] {
            let a = crate::evap::eos::h_tr_noref(t, rho);
            let b = eos.h(t, rho);
            assert!((a - b).abs() < 1e-8, "{a} {b}");
            let (cva, cpa) = crate::evap::eos::cvcp(t, rho);
            let (cvb, cpb) = eos.cvcp(t, rho);
            assert!((cva - cvb).abs() < 1e-9 && (cpa - cpb).abs() < 1e-9, "{cva} {cvb} {cpa} {cpb}");
        }
    }
}
