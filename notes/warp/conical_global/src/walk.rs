//! A walk by Taylor steps along x for the implicit cubic, with the singularity locator.
//!
//! The steps are those of multishoot's `implicit::Walker` in double-double: the Taylor coefficients about the
//! current point, the step from the planner rule (`taylor::step_from_norms`: the last two terms below `tol`), and
//! the state by Horner's rule. The locator reads the coefficients of each field: the ratios r_k = |c_(k-1)/c_k| of
//! a series with its nearest singularity at distance R behave as R (1 + gamma/k + delta/k^2 + ...), so a
//! least-squares fit in 1/k over the last ten orders gives R, with gamma the exponent of the singular part (F ~ (x
//! - x*)^alpha has gamma = alpha for the field F... see `Est::alpha`). The sign of c_k/c_(k-1) gives the side. The
//! singular point is x* = x_n + dir R_n; the walk stops when the estimate is real, ahead and R <= `rstop` over five
//! consecutive steps, and the spread of those five estimates is the error bar.
use crate::model::{Ends, Implicit, Mutation};
use crate::poly::{abs_dd, PolyN, PolyNSrc};
use multishoot::implicit::WalkOpts as StepOpts;
use multishoot::implicit::{Branch, ImplicitControl, StepNorm, Walker};
use multishoot::taylor::step_from_norms;
use multishoot::{Plan, DD};

pub type S3 = [DD; 3];

#[derive(Clone, Copy, Debug)]
pub struct Est {
    pub r: f64,
    pub gamma: f64,
    /// the fit's largest relative residual; with `locate_lib` the library's bar of s over |s|
    pub resid: f64,
    pub field: usize,
    /// +1 if the singularity is at x + R, -1 at x - R
    pub side: i32,
}

impl Est {
    /// the exponent alpha of F ~ (x - x*)^alpha implied by the field's gamma: field f behaves as (x - x*)^(alpha - f)
    pub fn alpha(&self) -> f64 {
        self.gamma + self.field as f64 - 1.0
    }
}

/// What the locator did along one walk (issue #207). With the feature `locate_lib` it counts the steps at which `multisolver::locate`
/// ran (the gate of `loc.rs`) by what it said, and holds what the f64 fit of this file said on the same steps (the shadow: the
/// walk's steps do not depend on the locator, so the shadow stop is the one the f64 walker would have made); all zero without it.
#[derive(Clone, Debug, Default)]
pub struct LocStats {
    /// steps at which `locate` ran
    pub calls: usize,
    /// of those, a real estimate ahead (the steps the stop rule counts), a real one behind, a pair, `Unresolved`, no result at all
    pub real: usize,
    pub behind: usize,
    pub pair: usize,
    pub unresolved: usize,
    pub nothing: usize,
    /// real estimates taken from one field while another field read a pair
    pub pair_vs_real: usize,
    /// gated steps at which the f64 fit was real and ahead, and of those the steps where `locate` was not
    pub old_real: usize,
    pub unres_old_real: usize,
    /// the number of walker steps when the walk stopped, and when the f64 stop rule would have (0: it did not by then)
    pub step: usize,
    pub old_step: usize,
    /// the f64 stop rule's eta* and spread
    pub old_xstar: Option<f64>,
    pub old_bar: f64,
    /// the bars of the library's last chosen estimate: of s over |s| and of alpha
    pub rel_bar: f64,
    pub alpha_bar: f64,
}

/// The stop rule's five consecutive real estimates ahead, (x*, R) of each
#[derive(Clone, Debug, Default)]
pub struct Hist {
    v: Vec<(f64, f64)>,
}

impl Hist {
    pub fn feed(&mut self, e: Option<(f64, f64)>) {
        match e {
            Some(h) => self.v.push(h),
            None => self.v.clear(),
        }
    }

    /// (x*, spread of the last five x*) when there are five and the last R is at most `bound`
    pub fn fired(&self, bound: f64) -> Option<(f64, f64)> {
        if self.v.len() < 5 {
            return None;
        }
        let last5 = &self.v[self.v.len() - 5..];
        let (xs, r) = *last5.last().unwrap();
        if r > bound {
            return None;
        }
        let lo = last5.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
        let hi = last5.iter().map(|h| h.0).fold(f64::NEG_INFINITY, f64::max);
        Some((xs, hi - lo))
    }
}

#[derive(Clone, Debug)]
pub enum Outcome {
    /// reached the end of the interval
    End,
    /// a real singularity ahead: x* and the spread of the last five estimates
    Singular { xstar: f64, bar: f64, est: Est, x_last: f64 },
    StepLimit,
    NonFinite { x: f64 },
}

#[derive(Clone, Debug)]
pub struct Step {
    pub x: f64,
    pub s: S3,
    /// |N| / sum |terms of N| at the state
    pub n_rel: f64,
    pub est: Option<Est>,
}

#[derive(Clone, Debug)]
pub struct Walk {
    pub steps: Vec<Step>,
    pub outcome: Outcome,
    pub loc: LocStats,
}

/// the walk's result with the number of its steps in the locator's counts
fn finish(steps: Vec<Step>, outcome: Outcome, mut loc: LocStats) -> Walk {
    loc.step = steps.len();
    Walk { steps, outcome, loc }
}

impl Walk {
    pub fn last(&self) -> &Step {
        self.steps.last().unwrap()
    }
}

pub struct WalkOpts {
    pub plan: Plan,
    pub rstop: f64,
    pub max_steps: usize,
    /// control `plant-locator`: the side test inverted
    pub flip_side: bool,
    /// control `walk-xrange`: the end where the series in x leaves the f64 range switched to the other build's choice
    pub flip_xrange: bool,
    /// control `walk-unit-radius`: the radius not scaled by the x length of the series' variable
    pub unit_radius: bool,
    /// a step shorter than `tiny * max(|x|, 1e-6)` ends the walk; 0 but under the control `walk-tiny`
    pub tiny: f64,
}

impl WalkOpts {
    pub fn standard() -> Self {
        let plan = Plan { kt: 30, tol: 1e-32, hmax: 10.0 };
        WalkOpts { plan, rstop: 1e-6, max_steps: 4000, flip_side: false, flip_xrange: false, unit_radius: false, tiny: 0.0 }
    }

    /// `standard()` with the controls of `m`
    pub fn mutated(m: &Mutation) -> Self {
        let tiny = if m.walk_tiny { 1e-9 } else { 0.0 };
        WalkOpts { flip_side: m.plant_locator, flip_xrange: m.walk_xrange, unit_radius: m.walk_unit_radius, tiny, ..Self::standard() }
    }
}

fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let mut piv = c;
        for r in c + 1..3 {
            if a[r][c].abs() > a[piv][c].abs() {
                piv = r;
            }
        }
        if a[piv][c] == 0.0 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..3 {
            let f = a[r][c] / a[c][c];
            let pivot_row = a[c];
            for (x, p) in a[r].iter_mut().zip(pivot_row).skip(c) {
                *x -= f * p;
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; 3];
    for c in (0..3).rev() {
        let mut s = b[c];
        for k in c + 1..3 {
            s -= a[c][k] * x[k];
        }
        x[c] = s / a[c][c];
    }
    Some(x)
}

/// the radius estimate of one field's coefficients c[0..=kt], from the orders kt-9..=kt
pub fn fit_radius(c: &[f64], kt: usize, field: usize) -> Option<Est> {
    fit_radius_w(c, kt, field, 10)
}

/// `fit_radius` from the last `window` orders (#183: the quad-double walks fit the last 33 of 60 orders)
pub fn fit_radius_w(c: &[f64], kt: usize, field: usize, window: usize) -> Option<Est> {
    let k0 = kt.saturating_sub(window - 1).max(2);
    let mut ks = Vec::new();
    let mut rs = Vec::new();
    let mut sign = 0i32;
    for k in k0..=kt {
        let q = c[k] / c[k - 1];
        if !q.is_finite() || q == 0.0 {
            return None;
        }
        let s = if q > 0.0 { 1 } else { -1 };
        if sign == 0 {
            sign = s;
        } else if s != sign {
            return None;
        }
        ks.push(k as f64);
        rs.push(1.0 / q.abs());
    }
    // least squares r = u0 + u1/k + u2/k^2
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for (&k, &r) in ks.iter().zip(&rs) {
        let v = [1.0, 1.0 / k, 1.0 / (k * k)];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += v[i] * v[j];
            }
            b[i] += v[i] * r;
        }
    }
    let u = solve3(a, b)?;
    if !(u[0].is_finite() && u[0] > 0.0) {
        return None;
    }
    let resid = ks
        .iter()
        .zip(&rs)
        .map(|(&k, &r)| (r - (u[0] + u[1] / k + u[2] / (k * k))).abs() / r)
        .fold(0.0, f64::max);
    Some(Est { r: u[0], gamma: u[1] / u[0], resid, field, side: sign })
}

/// the best radius estimate over the three fields (smallest fit residual, below 1e-3), from the coefficients in a
/// variable of x length `l`
pub fn estimate(c: &[Vec<DD>; 3], kt: usize, l: f64) -> Option<Est> {
    let mut best: Option<Est> = None;
    for (f, cf) in c.iter().enumerate() {
        let hi: Vec<f64> = cf[..=kt].iter().map(|v| v.hi).collect();
        if let Some(mut e) = fit_radius(&hi, kt, f) {
            if e.resid < 1e-3 && best.is_none_or(|b| e.resid < b.resid) {
                e.r *= l;
                best = Some(e);
            }
        }
    }
    best
}

fn n_rel(p: &PolyN, s: &S3, x: f64) -> f64 {
    let (v, sc) = p.eval(s[0], s[1], s[2], DD::from_f64(x));
    if sc.hi == 0.0 {
        0.0
    } else {
        (abs_dd(v) / sc).hi
    }
}

/// Walk from x0 with the state s0 to x1 on multishoot's `Walker`, whose series is in s = (x - x_n) / l, l a power of two.
/// `eq` is stepped, `p` gives `n_rel`, the global `g` is not read. The first element of `steps` is the start.
pub fn walk<E: Ends>(eq: &Implicit<E>, p: &PolyN, s0: S3, x0: f64, x1: f64, _g: DD, opts: &WalkOpts) -> Walk {
    let kt = opts.plan.kt;
    let src = PolyNSrc(&eq.n);
    let mut o = StepOpts::new(kt, opts.plan.tol);
    o.plan = opts.plan;
    o.branch = Branch::Conserve;
    o.norm = StepNorm::Abs;
    o.tiny = opts.tiny;
    let mut w = Walker::<DD, _>::new(&src, x0, s0, o);
    if let Some(k) = eq.skip_order {
        w.set_control(ImplicitControl::SkipOrder(k));
    }
    let dir: f64 = if x1 > x0 { 1.0 } else { -1.0 };
    let mut steps = vec![Step { x: x0, s: s0, n_rel: n_rel(p, &s0, x0), est: None }];
    let mut hist: Vec<(f64, f64)> = Vec::new(); // (x*, R)
    #[cfg_attr(not(feature = "locate_lib"), allow(unused_mut))]
    let mut loc = LocStats::default();
    #[cfg(feature = "locate_lib")]
    let mut shadow = Hist::default();
    // without `locate_lib` a walk ends where a coefficient of the series in x leaves the f64 range
    let x_range = cfg!(not(feature = "locate_lib")) != opts.flip_xrange;
    while (x1 - w.x()) * dir > 0.0 {
        let x = w.x();
        if steps.len() > opts.max_steps {
            return finish(steps, Outcome::StepLimit, loc);
        }
        let Ok((l, c)) = w.form().map(|s| (s.l, [0, 1, 2].map(|f: usize| s.c[f][..=kt].to_vec()))) else {
            return finish(steps, Outcome::NonFinite { x }, loc);
        };
        let finite_in_x = |(k, v): (usize, &DD)| in_x(v.hi, l, k).is_finite() && in_x(v.lo, l, k).is_finite();
        if x_range && !c.iter().all(|cf| cf.iter().enumerate().all(finite_in_x)) {
            return finish(steps, Outcome::NonFinite { x }, loc);
        }
        let h = if x_range {
            let norm = |k: usize| c.iter().map(|cf| in_x(cf[k].hi.abs(), l, k)).fold(0.0, f64::max);
            step_from_norms(norm(kt - 1), norm(kt), kt, &opts.plan)
        } else {
            w.planned()
        };
        let lr = if opts.unit_radius { 1.0 } else { l };
        #[cfg(not(feature = "locate_lib"))]
        let est = estimate(&c, kt, lr);
        // `locate` in double-double on the three fields' coefficients, at the steps inside the gate; the f64 fit beside it
        #[cfg(feature = "locate_lib")]
        let est = {
            let g = crate::loc::Gate { h, bound: opts.rstop, dir, flip: opts.flip_side, x, steps: steps.len() };
            crate::loc::step([&c[0], &c[1], &c[2]], lr, estimate(&c, kt, lr), &g, &mut loc, &mut shadow)
        };
        let ahead = |e: &Est| (e.side as f64 == dir) != opts.flip_side;
        match est {
            Some(e) if ahead(&e) => hist.push((x + dir * e.r, e.r)),
            _ => hist.clear(),
        }
        steps.last_mut().unwrap().est = est;
        if hist.len() >= 5 {
            let last5 = &hist[hist.len() - 5..];
            let (xs, r) = *last5.last().unwrap();
            if r <= opts.rstop {
                let lo = last5.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
                let hi = last5.iter().map(|h| h.0).fold(f64::NEG_INFINITY, f64::max);
                return finish(steps, Outcome::Singular { xstar: xs, bar: hi - lo, est: est.unwrap(), x_last: x }, loc);
            }
        }
        if w.advance(h, x1).is_err() {
            return finish(steps, Outcome::NonFinite { x }, loc);
        }
        steps.push(Step { x: w.x(), s: w.y(), n_rel: n_rel(p, &w.y(), w.x()), est: None });
    }
    finish(steps, Outcome::End, loc)
}

/// the coefficient of (x - x_n)^k from that of s^k, s = (x - x_n) / l with l a power of two
fn in_x(v: f64, l: f64, k: usize) -> f64 {
    if v == 0.0 {
        return 0.0;
    }
    let n = -(l.log2() as i32) * k as i32;
    v * 2f64.powi(n / 2) * 2f64.powi(n - n / 2) // in two halves: 2^n alone may overflow where the product does not
}
