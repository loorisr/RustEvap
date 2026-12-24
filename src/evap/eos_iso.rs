//! Helmholtz equation of state along an isotherm.
//!
//! The residual terms `a τ^t δ^d exp(…)` separate into a factor of the
//! temperature and a factor of the density. The property routines evaluate
//! several densities at the same temperature (Newton on ρ(T, P), then the
//! heat capacities, or both saturated phases): the temperature factors are
//! computed once ([`Iso::set`]), and the terms of all the constituents that
//! share their density exponents (d, l) are merged into one coefficient.
//! An evaluation then costs one small polynomial in δ and one exponential
//! per distinct l, whatever the number of constituents.
//!
//! The results differ from the term-by-term sums of `eos` and `eos_gen` by
//! rounding only. `EOS_DIRECT=1` restores those sums, and the central
//! difference that `rho_tp` used for dP/dρ.

use crate::evap::eos::R;
use crate::evap::eos_gen::Term;

/// Exponents d and l below which the terms are merged; the others (none in
/// the fluids shipped) are evaluated one by one.
const ND: usize = 16;
const NL: usize = 8;

/// Coefficients of δ^d exp(−δ^l): the value, and its first and second
/// derivatives in τ (τ ∂/∂τ and τ² ∂²/∂τ²).
#[derive(Clone, Copy, Default)]
struct Coef {
    c: f64,
    ct: f64,
    ctt: f64,
}

impl Coef {
    fn add(&mut self, o: Coef) {
        self.c += o.c;
        self.ct += o.ct;
        self.ctt += o.ctt;
    }
}

/// Density factor of a term that is not merged:
/// δ^d exp(−δ^l), δ^d exp(η(δ−ε)²) or δ^d exp(−η(δ−ε)² − β(δ−γ)).
#[derive(Clone, Copy)]
enum Shape {
    Exp { l: f64 },
    Gauss { eta: f64, eps: f64 },
    Kw { eta: f64, eps: f64, beta: f64, gamma: f64 },
}

/// Residual derivatives needed by the pressure and the heat capacities:
/// `pij` = τ^i δ^j ∂^(i+j)φʳ/∂τ^i∂δ^j.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct IsoDer {
    pub p01: f64,
    pub p02: f64,
    pub p11: f64,
    pub p20: f64,
}

pub(crate) struct Iso {
    /// Equation of state and temperature the coefficients belong to.
    key: Option<(u64, u64)>,
    t: f64,
    rho_r: f64,
    /// `coef[l][d]`, valid where bit `d` of `used[l]` is set.
    coef: [[Coef; ND]; NL],
    used: [u32; NL],
    other: Vec<(Coef, f64, Shape)>,
}

fn small_int(x: f64, n: usize) -> Option<usize> {
    // Not `fract`, a library call on the baseline x86-64.
    let i = x as usize;
    (i < n && i as f64 == x).then_some(i)
}

impl Iso {
    pub(crate) const fn new() -> Self {
        Iso {
            key: None,
            t: 0.0,
            rho_r: 1.0,
            coef: [[Coef { c: 0.0, ct: 0.0, ctt: 0.0 }; ND]; NL],
            used: [0; NL],
            other: Vec::new(),
        }
    }

    /// Prepares the isotherm `t` of the equation of state `id` (a unique
    /// number), of reducing temperature and density `t_r` and `rho_r`, whose
    /// residual is the sum of the `(weight, terms)` sets. Nothing to do when
    /// it is the last one prepared.
    pub(crate) fn set<'a>(
        &mut self,
        id: u64,
        t: f64,
        t_r: f64,
        rho_r: f64,
        sets: impl Iterator<Item = (f64, &'a [Term])>,
    ) {
        let key = Some((id, t.to_bits()));
        if self.key == key {
            return;
        }
        self.key = key;
        self.t = t;
        self.rho_r = rho_r;
        self.used = [0; NL];
        self.other.clear();
        let tau = t_r / t;
        let lt = tau.ln();
        for (w, terms) in sets {
            for term in terms {
                // c = w a τ^t g(τ); dt = τ ∂ln c/∂τ, ddt = τ ∂dt/∂τ.
                let (c, dt, ddt, d, shape) = match *term {
                    Term::Exp { a, t, d, l, m } => {
                        let (ex, dt, ddt) = if m > 0.0 {
                            let tm = (m * lt).exp();
                            (t * lt - tm, t - m * tm, -m * m * tm)
                        } else {
                            (t * lt, t, 0.0)
                        };
                        (w * a * ex.exp(), dt, ddt, d, Shape::Exp { l })
                    }
                    Term::Gauss { a, t, d, eta, beta, gamma, eps } => {
                        let g = tau - gamma;
                        (
                            w * a * (t * lt + beta * g * g).exp(),
                            t + 2.0 * beta * tau * g,
                            2.0 * beta * tau * (2.0 * tau - gamma),
                            d,
                            Shape::Gauss { eta, eps },
                        )
                    }
                    Term::Kw { a, t, d, eta, eps, beta, gamma } => {
                        (w * a * (t * lt).exp(), t, 0.0, d, Shape::Kw { eta, eps, beta, gamma })
                    }
                };
                let k = Coef { c, ct: c * dt, ctt: c * (dt * dt - dt + ddt) };
                if let Shape::Exp { l } = shape {
                    if let (Some(l), Some(d)) = (small_int(l, NL), small_int(d, ND)) {
                        if self.used[l] & (1 << d) == 0 {
                            self.used[l] |= 1 << d;
                            self.coef[l][d] = k;
                        } else {
                            self.coef[l][d].add(k);
                        }
                        continue;
                    }
                }
                self.other.push((k, d, shape));
            }
        }
    }

    /// Derivatives at the density `rho`; with `FULL = false` only `p01` and
    /// `p02` (the pressure and its slope).
    fn der<const FULL: bool>(&self, rho: f64) -> IsoDer {
        let del = rho / self.rho_r;
        let mut pow = [1.0; ND];
        for d in 1..ND {
            pow[d] = pow[d - 1] * del;
        }
        let mut o = IsoDer::default();
        for l in 0..NL {
            let mut bits = self.used[l];
            if bits == 0 {
                continue;
            }
            // f = exp(−δ^l) δ^d: δ ∂ln f/∂δ = dk = d − l δ^l.
            let (ex, dl) = if l > 0 { ((-pow[l]).exp(), l as f64 * pow[l]) } else { (1.0, 0.0) };
            let ddl = -(l as f64) * dl;
            let mut s = IsoDer::default();
            while bits != 0 {
                let d = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let k = &self.coef[l][d];
                let dk = d as f64 - dl;
                let v = k.c * pow[d];
                s.p01 += v * dk;
                s.p02 += v * (dk * dk - dk + ddl);
                if FULL {
                    s.p11 += k.ct * pow[d] * dk;
                    s.p20 += k.ctt * pow[d];
                }
            }
            o.p01 += ex * s.p01;
            o.p02 += ex * s.p02;
            o.p11 += ex * s.p11;
            o.p20 += ex * s.p20;
        }
        for &(k, d, shape) in &self.other {
            let (ex, dk, ddk) = match shape {
                Shape::Exp { l } => {
                    let x = if l > 0.0 { del.powf(l) } else { 0.0 };
                    (-x, d - l * x, -l * l * x)
                }
                Shape::Gauss { eta, eps } => {
                    let g = del - eps;
                    (eta * g * g, d + 2.0 * eta * del * g, 2.0 * eta * del * (2.0 * del - eps))
                }
                Shape::Kw { eta, eps, beta, gamma } => {
                    let g = del - eps;
                    (
                        -eta * g * g - beta * (del - gamma),
                        d - 2.0 * eta * del * g - beta * del,
                        -2.0 * eta * del * (2.0 * del - eps) - beta * del,
                    )
                }
            };
            let f = ex.exp() * small_int(d, ND).map_or_else(|| del.powf(d), |d| pow[d]);
            o.p01 += k.c * f * dk;
            o.p02 += k.c * f * (dk * dk - dk + ddk);
            if FULL {
                o.p11 += k.ct * f * dk;
                o.p20 += k.ctt * f;
            }
        }
        o
    }

    /// Derivatives at the density `rho` [mol/L].
    pub(crate) fn derivatives(&self, rho: f64) -> IsoDer {
        self.der::<true>(rho)
    }

    /// Density [mol/L] at the pressure `p` [kPa] by Newton from `rho0` (the
    /// root of the phase `rho0` lies in). `None` if it does not converge.
    pub(crate) fn rho_at_p(&self, p: f64, rho0: f64) -> Option<f64> {
        let rt = R * self.t;
        let mut r = rho0;
        for _ in 0..50 {
            // P = ρRT(1 + δφʳ_δ), dP/dρ = RT(1 + 2δφʳ_δ + δ²φʳ_δδ).
            let f = self.der::<false>(r);
            let slope = rt * (1.0 + 2.0 * f.p01 + f.p02);
            if !(slope > 0.0) {
                return None;
            }
            let dr = (r * rt * (1.0 + f.p01) - p) / slope;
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
}

thread_local! {
    static ISO: std::cell::RefCell<Iso> = const { std::cell::RefCell::new(Iso::new()) };
}

/// Runs `f` on the thread's isotherm (the last one prepared is kept).
pub(crate) fn with_iso<T>(f: impl FnOnce(&mut Iso) -> T) -> T {
    ISO.with(|i| f(&mut i.borrow_mut()))
}

/// `EOS_DIRECT=1`: term-by-term sums (diagnostic).
pub(crate) fn direct() -> bool {
    crate::knob_set!("EOS_DIRECT")
}
