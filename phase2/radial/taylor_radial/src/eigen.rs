//! sigma^2 as an unknown of a boundary-value problem (negative-mass #234, taylor_radial.md §12).
//!
//! The state is (A, A', Gt, chi, s) with s' = 0, so s is one more field and the eigenvalue is read from it. y' = J(r; s) y
//! with J = J0 + s J1 exactly. The regular data (a, b) at the left end and the data (c, d) of a fixed generic plane at
//! the right end are unknowns, each lane normalized by one extra row n_j . (a, b) = 1; the eight lanes carry eight
//! gauges and eight right planes and must agree on s. The nodes sit on table-step boundaries, and every Taylor step
//! starts inside one table step, on the series of J shifted from that step's left end.
use crate::bvp::{zget, zset};
use crate::mutate;
use crate::num::Num;
use crate::planted::Planted;
use crate::ser::taylor_shift;
use crate::table::{JTable, NB, NS};
use multishoot::lane::{Lane, DV};
use multishoot::multisolver::newton::{NewtonOpts, NewtonReport, Scaling};
use multishoot::taylor::step_size;
use multishoot::{cs, horner, Double, Equations, ExtraRow, Fl, Plan, Shooting, State, Work, DD};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

pub const GAUGE: [f64; 8] = [0.37, -0.61, 1.9, 0.12, -1.3, 2.6, 0.8, -0.2];
const PLANE0: [[f64; 4]; 2] = [[1.0, 0.3, 0.0, 0.2], [0.0, 0.5, 1.0, 0.1]];

/// the right plane of lane j, columns (A, A', Gt, q): the planted problem's fixed plane for lane 0, a fixed
/// perturbation of it for the others
fn plane(j: usize, col: usize, i: usize) -> f64 {
    if j == 0 {
        return PLANE0[col][i];
    }
    let u = (((j * 7 + col * 3 + i * 5 + 1) as f64) * 0.6180339887498949).fract();
    PLANE0[col][i] + 0.1 * (2.0 * u - 1.0)
}

pub enum Left {
    /// the regular start at r_s of the star's radial system, in the crate's own form (`Radial::regular_start`)
    Star { rs: f64, omega: DD, a_over_alpha: DD },
    /// S(0) times the columns (0, 1, 0, 0) and (0, 0, 0, 1)
    Planted { cols: [[DD; 4]; 2] },
}

type SerPair = Vec<([DD; NB], [DD; NB])>;
pub type St = Vec<Fl<DV, 1>>;

pub struct EigenEq<'a> {
    pub tab: &'a JTable<DD>,
    pub left: Left,
    pub x_match: f64,
    /// the right plane is in (A, A', Gt, q = chi / r^2)
    pub chi_scale: bool,
    rp: Vec<Fl<DV, 1>>,
    rows: Vec<Vec<(usize, usize)>>,
    cache: Mutex<HashMap<u64, Arc<SerPair>>>,
    j1_scale: DD,
}

impl<'a> EigenEq<'a> {
    pub fn new(tab: &'a JTable<DD>, left: Left, x_match: f64, chi_scale: bool) -> Self {
        assert!(NB >= NS);
        if let Left::Star { rs, .. } = &left {
            assert!(*rs == tab.x0[0], "the table must start at r_s");
        }
        let mut rows = vec![vec![]; 4];
        for (e, &(i, l)) in tab.pattern.iter().enumerate() {
            rows[i].push((l, e));
        }
        let mut rp = vec![];
        for col in 0..2 {
            for i in 0..4 {
                let v: Vec<f64> = (0..8).map(|j| plane(j, col, i)).collect();
                rp.push(Fl::<DV, 1>::load(&v, &[0.0; 8]));
            }
        }
        let j1_scale = if mutate::on("eigj1drop") {
            DD::ZERO
        } else if mutate::on("eigj1scale") {
            DD::ONE + DD::from_f64(1e-6)
        } else {
            DD::ONE
        };
        EigenEq { tab, left, x_match, chi_scale, rp, rows, cache: Mutex::new(HashMap::new()), j1_scale }
    }

    fn outward(&self, x: f64) -> bool {
        x < self.x_match
    }

    /// the table step a Taylor step starting at x lies in: x0 <= x < x1 going out, x0 < x <= x1 coming in
    fn locate(&self, x: f64, outward: bool) -> usize {
        let t = self.tab;
        if outward {
            t.x0.partition_point(|&v| v <= x).saturating_sub(1)
        } else {
            t.x1.partition_point(|&v| v < x).min(t.x1.len() - 1)
        }
    }

    /// where the table step of a Taylor step starting at x ends, in its direction
    fn step_end(&self, x: f64, outward: bool) -> f64 {
        let i = self.locate(x, outward);
        if outward {
            self.tab.x1[i]
        } else {
            self.tab.x0[i]
        }
    }

    /// the series of J's entries about x: the table step's series shifted from its left end
    fn series(&self, x: f64) -> Arc<SerPair> {
        let key = x.to_bits();
        if let Some(s) = self.cache.lock().unwrap().get(&key) {
            return s.clone();
        }
        let i = self.locate(x, self.outward(x));
        let delta = DD::from_f64(x) - DD::from_f64(self.tab.x0[i]);
        let v: SerPair = (0..self.tab.pattern.len())
            .map(|e| {
                let (mut a, mut b) = (self.tab.c0[i][e], self.tab.c1[i][e]);
                if delta.hi != 0.0 {
                    taylor_shift(&mut a, delta, NB);
                    taylor_shift(&mut b, delta, NB);
                }
                for x in b.iter_mut() {
                    *x = *x * self.j1_scale;
                }
                (a, b)
            })
            .collect();
        let v = Arc::new(v);
        self.cache.lock().unwrap().insert(key, v.clone());
        v
    }

    /// entry (i, j) of J at the first table step's start, order 0, at s
    fn j_start<T: Lane>(&self, i: usize, j: usize, s: Fl<T, 1>) -> Fl<T, 1> {
        match self.tab.pattern.iter().position(|&p| p == (i, j)) {
            None => Fl::zero(),
            Some(e) => Fl::splat(self.tab.c0[0][e][0]) + s.muls(self.tab.c1[0][e][0] * self.j1_scale),
        }
    }
}

impl<'a> Equations<1> for EigenEq<'a> {
    const NF: usize = 5;
    const NL: usize = 3;
    const NR: usize = 3;
    const NG: usize = 0;
    const NAUX: usize = 0;
    const POINTWISE: bool = true;
    type Prep = ();

    fn taylor_coeffs<T: Lane>(&self, x0: f64, _g: &[T], w: &mut Work<T, 1>) {
        let n = w.kt;
        assert!(n <= NB, "the table carries {NB} coefficients");
        let ser = self.series(x0);
        let s = w.c[4][0];
        let jser: Vec<Vec<Fl<T, 1>>> =
            ser.iter().map(|(a, b)| (0..n).map(|m| Fl::splat(a[m]) + s.muls(b[m])).collect()).collect();
        for k in 0..n {
            let ik = T::splat(DD::ONE) / T::splat(DD::from_f64((k + 1) as f64));
            for i in 0..4 {
                let mut acc = Fl::<T, 1>::zero();
                for &(l, e) in &self.rows[i] {
                    acc = acc + cs(&jser[e], &w.c[l], k);
                }
                w.c[i][k + 1] = acc.mul_t(ik);
            }
        }
        for j in 1..w.c[4].len() {
            w.c[4][j] = Fl::zero();
        }
    }

    fn left_state<T: Lane>(&self, _x: f64, data: &[Fl<T, 1>], _g: &[T], _prep: &()) -> State<T, 1> {
        let (a, b, sl) = (data[0], data[1], data[2]);
        match &self.left {
            Left::Star { rs, omega, a_over_alpha } => {
                let r = DD::from_f64(*rs);
                let k0 = *a_over_alpha * r * r * r / DD::from_f64(3.0);
                let chi0 = (b - a.muls(*omega + *omega)).muls(k0);
                let f0 = self.j_start(1, 0, sl) * a + self.j_start(1, 2, sl) * b + self.j_start(1, 3, sl) * chi0;
                vec![a + f0.muls(r * r / DD::from_f64(6.0)), f0.muls(r / DD::from_f64(3.0)), b, chi0, sl]
            }
            Left::Planted { cols } => {
                let mut y: State<T, 1> = (0..4).map(|i| a.muls(cols[0][i]) + b.muls(cols[1][i])).collect();
                y.push(sl);
                y
            }
        }
    }

    fn right_state<T: Lane>(&self, x: f64, data: &[Fl<T, 1>], _g: &[T], _prep: &()) -> State<T, 1> {
        let (cc, dd, sr) = (data[0], data[1], data[2]);
        let x2 = if self.chi_scale { DD::from_f64(x) * DD::from_f64(x) } else { DD::ONE };
        let mut y: State<T, 1> = (0..4)
            .map(|i| {
                let v = cc * Fl::<T, 1>::cst(&self.rp[i]) + dd * Fl::<T, 1>::cst(&self.rp[4 + i]);
                if i == 3 {
                    v.muls(x2)
                } else {
                    v
                }
            })
            .collect();
        y.push(sr);
        y
    }
}

// ------------------------------------------------------------------------------------------------------------
// the planted problem's table
// ------------------------------------------------------------------------------------------------------------

/// the table of the planted problem over [0, r_t], boundaries at r_m and r_t, steps 0.041 rho with rho = sqrt(x^2 + pi^2/4)
/// the radius of convergence of J's series about x
pub fn planted_table(r_m: f64, r_t: f64) -> (JTable<DD>, Left) {
    let mut xs = vec![0.0f64];
    for (lo, hi) in [(0.0, r_m), (r_m, r_t)] {
        let mut x = lo;
        while x < hi {
            let w = 0.041 * (x * x + std::f64::consts::PI * std::f64::consts::PI / 4.0).sqrt();
            let mut xn = x + w;
            if xn > hi - 0.5 * w {
                xn = hi;
            }
            xs.push(xn);
            x = xn;
        }
    }
    let n = xs.len() - 1;
    let pl = Planted::<DD> { s: DD::ZERO, sign: DD::ONE };
    let mut j0s = vec![];
    let mut j1s = vec![];
    for &x in &xs[..n] {
        j0s.push(pl.j_at(x, DD::ZERO));
        j1s.push(pl.j_at(x, DD::ONE));
    }
    let mut pattern = vec![];
    for i in 0..4 {
        for j in 0..4 {
            if (0..n).any(|k| j0s[k][i][j].n > 0 || j1s[k][i][j].n > 0) {
                pattern.push((i, j));
            }
        }
    }
    let mut c0 = vec![];
    let mut c1 = vec![];
    for k in 0..n {
        let mut a = vec![];
        let mut b = vec![];
        for &(i, j) in &pattern {
            let mut ca = [DD::ZERO; NB];
            let mut cb = [DD::ZERO; NB];
            for m in 0..NB {
                ca[m] = j0s[k][i][j].get(m);
                cb[m] = j1s[k][i][j].get(m) - ca[m];
            }
            a.push(ca);
            b.push(cb);
        }
        c0.push(a);
        c1.push(b);
    }
    let tab = JTable { pattern, x0: xs[..n].to_vec(), x1: xs[1..].to_vec(), c0, c1, linear_defect: 0.0, p_start: vec![0.0; n] };
    let s0 = pl.s_at0();
    let left = Left::Planted { cols: [[s0[0][1], s0[1][1], s0[2][1], s0[3][1]], [s0[0][3], s0[1][3], s0[2][3], s0[3][3]]] };
    (tab, left)
}

// ------------------------------------------------------------------------------------------------------------
// marching a state with Taylor steps planned from the state itself
// ------------------------------------------------------------------------------------------------------------

fn amp_plain(y: &[Fl<DV, 1>]) -> f64 {
    (0..4).fold(0.0f64, |m, f| m.max(y[f].amax()))
}

/// Taylor steps of order kt from xa to xb (either direction), each at most to the end of its table step and at most
/// what the last two terms allow at tol_rel times the state's size; returns the step points, both ends included.
pub fn march(eq: &EigenEq, y: &mut St, xa: f64, xb: f64, kt: usize, tol_rel: f64, mut at: impl FnMut(f64, &St)) -> Vec<f64> {
    let dir = if xb > xa { 1.0 } else { -1.0 };
    let outward = dir > 0.0;
    let mut w = Work::<DV, 1>::new(5, 0, kt);
    let mut x = xa;
    let mut pts = vec![xa];
    while (xb - x) * dir > 0.0 {
        for f in 0..5 {
            w.c[f][0] = y[f];
        }
        eq.taylor_coeffs::<DV>(x, &[], &mut w);
        let amp = amp_plain(y);
        assert!(amp.is_finite() && amp > 0.0, "march: state of size {amp:e} at x = {x}");
        let h0 = step_size(&w, &Plan { kt, tol: tol_rel * amp, hmax: 4.0 });
        let far = eq.step_end(x, outward);
        let end = if outward { far.min(xb) } else { far.max(xb) };
        let rest = (end - x) * dir;
        let mut h = h0;
        let xn = if h >= rest {
            end
        } else {
            if h > 0.6 * rest {
                h = 0.5 * rest;
            }
            x + dir * h
        };
        assert!(xn != x, "march: no progress at x = {x}");
        let hd = DD::from_f64(xn) - DD::from_f64(x);
        for f in 0..5 {
            y[f] = horner(&w.c[f][..=kt], hd);
        }
        x = xn;
        pts.push(x);
        at(x, y);
    }
    pts
}

// ------------------------------------------------------------------------------------------------------------
// small dense helpers
// ------------------------------------------------------------------------------------------------------------

/// eigenvalues and eigenvectors (columns) of a symmetric 4 x 4 matrix by cyclic Jacobi
fn jacobi4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        for p in 0..4 {
            for q in p + 1..4 {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-60 {
            break;
        }
        for p in 0..4 {
            for q in p + 1..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let t = if th == 0.0 { 1.0 } else { t };
                let cs = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * cs;
                for k in 0..4 {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = cs * akp - sn * akq;
                    a[k][q] = sn * akp + cs * akq;
                }
                for k in 0..4 {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = cs * apk - sn * aqk;
                    a[q][k] = sn * apk + cs * aqk;
                }
                for k in 0..4 {
                    let (vkp, vkq) = (v[k][p], v[k][q]);
                    v[k][p] = cs * vkp - sn * vkq;
                    v[k][q] = sn * vkp + cs * vkq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

// ------------------------------------------------------------------------------------------------------------
// the layout and its start
// ------------------------------------------------------------------------------------------------------------

pub struct BuildOpts {
    pub s0: DD,
    /// boundary indices (0 is the table's start, p the end of table step p - 1)
    pub i_m: usize,
    pub i_t: usize,
    pub tol_rel: f64,
    /// the most growth, in e-folds, of the dominant solution over one segment
    pub efolds: f64,
    /// the layout's Taylor order
    pub kt: usize,
}

pub struct Built<'a> {
    pub sh: Shooting<EigenEq<'a>, 1>,
    pub z: Vec<Vec<f64>>,
    pub nodes_p: Vec<usize>,
    pub steps: usize,
    pub null_ratio: [f64; 8],
    pub gauge: [f64; 8],
    pub growth_out: f64,
    pub growth_in: f64,
}

fn load8(v: &[DD; 8]) -> Fl<DV, 1> {
    let hi: Vec<f64> = v.iter().map(|x| x.hi).collect();
    let lo: Vec<f64> = v.iter().map(|x| x.lo).collect();
    Fl::<DV, 1>::load(&hi, &lo)
}

/// boundary indices where the dominant solution's growth since the last node passes `efolds`; `ln` is its logarithm at
/// each boundary of the run, in the direction of the run (index 0 is where the run starts)
fn place(ln: &[f64], efolds: f64) -> Vec<usize> {
    let mut nodes = vec![0usize];
    let mut last = 0usize;
    let mut top = 0.0f64;
    for p in 1..ln.len() {
        top = top.max(ln[p] - ln[last]);
        if top > efolds {
            let q = if p - 1 > last { p - 1 } else { p };
            nodes.push(q);
            last = q;
            top = (ln[p] - ln[last]).max(0.0);
        }
    }
    if *nodes.last().unwrap() != ln.len() - 1 {
        nodes.push(ln.len() - 1);
    }
    nodes
}

/// Gram-Schmidt on a plane's two columns in (A, A', Gt, chi / dq), lane by lane. The columns are replaced by the orthonormal
/// ones (field s stays) and the upper-triangular factors (r11, r12, r22) that took the old columns to them are returned.
fn orthonormalize(cols: &mut [St; 2], dq: f64) -> [[f64; 3]; 8] {
    let sc = DD::from_f64(dq);
    let mut out = [[0.0f64; 3]; 8];
    let mut q = [[[DD::ZERO; 8]; 4]; 2];
    for j in 0..8 {
        let v: [[DD; 4]; 2] = std::array::from_fn(|c| std::array::from_fn(|f| {
            let x = cols[c][f].get(j);
            if f == 3 { x / sc } else { x }
        }));
        let n1 = v[0].iter().map(|x| x.hi * x.hi).sum::<f64>().sqrt();
        let q1: [DD; 4] = std::array::from_fn(|f| v[0][f] * DD::from_f64(1.0 / n1));
        let d1: f64 = (0..4).map(|f| q1[f].hi * v[1][f].hi).sum();
        let mut w2: [DD; 4] = std::array::from_fn(|f| v[1][f] - q1[f] * DD::from_f64(d1));
        let d2: f64 = (0..4).map(|f| q1[f].hi * w2[f].hi).sum();
        w2 = std::array::from_fn(|f| w2[f] - q1[f] * DD::from_f64(d2));
        let n2 = w2.iter().map(|x| x.hi * x.hi).sum::<f64>().sqrt();
        assert!(n1.is_finite() && n1 > 0.0 && n2.is_finite() && n2 > 0.0, "orthonormalize: lane {j} norms {n1:e}, {n2:e}");
        for f in 0..4 {
            q[0][f][j] = q1[f];
            q[1][f][j] = w2[f] * DD::from_f64(1.0 / n2);
        }
        out[j] = [n1, d1 + d2, n2];
    }
    for c in 0..2 {
        for f in 0..4 {
            let lanes: [DD; 8] = std::array::from_fn(|j| if f == 3 { q[c][f][j] * sc } else { q[c][f][j] });
            cols[c][f] = load8(&lanes);
        }
    }
    out
}

/// R^-1 w for the upper-triangular R = [[r11, r12], [0, r22]]
fn rsolve(r: [f64; 3], w: [f64; 2]) -> [f64; 2] {
    let w1 = w[1] / r[2];
    [(w[0] - r[1] * w1) / r[0], w1]
}

/// the state sum_c w_c cols[c] in each lane (fields 0..3), then s
fn combine(cols: &[St; 2], w: &[[f64; 2]; 8], s0: DD) -> St {
    let mut y: St = (0..4)
        .map(|f| load8(&std::array::from_fn(|j| cols[0][f].get(j) * DD::from_f64(w[j][0]) + cols[1][f].get(j) * DD::from_f64(w[j][1]))))
        .collect();
    y.push(Fl::<DV, 1>::splat(s0));
    y
}

pub fn build<'a>(eq: EigenEq<'a>, o: &BuildOpts) -> Result<Built<'a>, String> {
    let tab = eq.tab;
    let bnd = |p: usize| if p == 0 { tab.x0[0] } else { tab.x1[p - 1] };
    let (i_m, i_t, kt) = (o.i_m, o.i_t, o.kt);
    assert!(i_m > 0 && i_m < i_t && i_t <= tab.x0.len());
    let s0 = Fl::<DV, 1>::splat(o.s0);
    let one = Fl::<DV, 1>::splat(DD::ONE);
    let zero = Fl::<DV, 1>::zero();
    let col = |left: bool, k: usize| -> St {
        let data = [if k == 0 { one } else { zero }, if k == 1 { one } else { zero }, s0];
        if left {
            eq.left_state::<DV>(bnd(0), &data, &[], &())
        } else {
            eq.right_state::<DV>(bnd(i_t), &data, &[], &())
        }
    };
    let dq_at = |x: f64| if eq.chi_scale { x * x } else { 1.0 };
    let lane_growth = |r: &[[f64; 3]; 8]| r.iter().map(|x| x[0].ln()).fold(f64::NEG_INFINITY, f64::max);
    // pass 1: the two regular columns out to r_m and the two plane columns in from r_t, each plane kept as an orthonormal
    // frame at every boundary so that growth does not make its columns parallel
    let mut yc = [col(true, 0), col(true, 1)];
    let mut r_y = vec![orthonormalize(&mut yc, dq_at(bnd(0)))];
    let mut f_y = vec![yc.clone()];
    let mut ln_out = vec![0.0f64];
    for p in 0..i_m {
        for k in 0..2 {
            march(&eq, &mut yc[k], bnd(p), bnd(p + 1), kt, o.tol_rel, |_, _| {});
        }
        let r = orthonormalize(&mut yc, dq_at(bnd(p + 1)));
        ln_out.push(ln_out[p] + lane_growth(&r));
        r_y.push(r);
        f_y.push(yc.clone());
    }
    let mut zc = [col(false, 0), col(false, 1)];
    let mut r_z = vec![orthonormalize(&mut zc, dq_at(bnd(i_t)))];
    let mut f_z = vec![zc.clone()];
    let mut ln_in = vec![0.0f64];
    for p in (i_m + 1..=i_t).rev() {
        for k in 0..2 {
            march(&eq, &mut zc[k], bnd(p), bnd(p - 1), kt, o.tol_rel, |_, _| {});
        }
        let r = orthonormalize(&mut zc, dq_at(bnd(p - 1)));
        ln_in.push(ln_in[i_t - p] + lane_growth(&r));
        r_z.push(r);
        f_z.push(zc.clone());
    }
    // nodes: out run 0..=i_m, in run i_t down to i_m
    let out_nodes = place(&ln_out, o.efolds);
    let in_nodes: Vec<usize> = place(&ln_in, o.efolds).into_iter().map(|q| i_t - q).collect();
    let mut nodes_p = out_nodes.clone();
    nodes_p.extend(in_nodes.iter().rev().skip(1));
    let m = out_nodes.len() - 1;
    let kk = nodes_p.len();
    // the null direction of [Y1 Y2 -Z1 -Z2] at r_m, lane by lane, and the eigenfunction's coefficients on every frame:
    // y(p) = Y~_p w_p, w_p = R_{p+1}^-1 w_{p+1} going in and w_{p+1} = R_p^-1 w_p going out along the right plane
    let r_m = bnd(i_m);
    let dq = dq_at(r_m);
    let mut abcd = [[0.0f64; 4]; 8];
    let mut null_ratio = [0.0f64; 8];
    let mut tj = GAUGE;
    let mut wy = vec![[[0.0f64; 2]; 8]; i_m + 1];
    let mut wz = vec![[[0.0f64; 2]; 8]; i_t - i_m + 1];
    let (fy_m, fz_m) = (&f_y[i_m], &f_z[i_t - i_m]);
    for j in 0..8 {
        let mut a = [[0.0f64; 4]; 4];
        for (cidx, y) in [&fy_m[0], &fy_m[1], &fz_m[0], &fz_m[1]].into_iter().enumerate() {
            let sgn = if cidx < 2 { 1.0 } else { -1.0 };
            for r in 0..4 {
                a[r][cidx] = sgn * y[r].get(j).hi / if r == 3 { dq } else { 1.0 };
            }
        }
        let mut cn = [0.0f64; 4];
        for cidx in 0..4 {
            cn[cidx] = (0..4).map(|r| a[r][cidx] * a[r][cidx]).sum::<f64>().sqrt();
        }
        let mut g = [[0.0f64; 4]; 4];
        for p in 0..4 {
            for q in 0..4 {
                g[p][q] = (0..4).map(|r| a[r][p] * a[r][q]).sum::<f64>() / (cn[p] * cn[q]);
            }
        }
        let (ev, vec) = jacobi4(g);
        let mut lo = 0;
        for i in 1..4 {
            if ev[i] < ev[lo] {
                lo = i;
            }
        }
        let big = ev.iter().cloned().fold(0.0f64, f64::max);
        null_ratio[j] = (ev[lo].max(0.0) / big).sqrt();
        let v: [f64; 4] = std::array::from_fn(|i| vec[i][lo] / cn[i]);
        wy[i_m][j] = [v[0], v[1]];
        for p in (1..=i_m).rev() {
            wy[p - 1][j] = rsolve(r_y[p][j], wy[p][j]);
        }
        let ab = rsolve(r_y[0][j], wy[0][j]);
        wz[i_t - i_m][j] = [v[2], v[3]];
        for n in (1..=i_t - i_m).rev() {
            wz[n - 1][j] = rsolve(r_z[n][j], wz[n][j]);
        }
        let cd = rsolve(r_z[0][j], wz[0][j]);
        let ok = |t: f64| (ab[0] + t * ab[1]).abs() >= 0.05 * (ab[0] * ab[0] + ab[1] * ab[1]).sqrt() || mutate::on("eigR");
        let g = GAUGE[j];
        tj[j] = if ok(g) {
            g
        } else if ok(-g) {
            -g
        } else {
            ab[1] / ab[0] * (1.0 + 0.05 * (j + 1) as f64)
        };
        if !ok(tj[j]) {
            return Err(format!("lane {j}: the gauge row is nearly orthogonal to (a, b) = ({:e}, {:e})", ab[0], ab[1]));
        }
        let nrm = ab[0] + tj[j] * ab[1];
        abcd[j] = [ab[0] / nrm, ab[1] / nrm, cd[0] / nrm, cd[1] / nrm];
        for p in 0..=i_m {
            for c in 0..2 {
                wy[p][j][c] /= nrm;
            }
        }
        for n in 0..=i_t - i_m {
            for c in 0..2 {
                wz[n][j][c] /= nrm;
            }
        }
    }
    // pass 2: the nodes' states from the frames, and the steps of every segment planned from the state at its start
    let node_y: Vec<St> = (0..kk)
        .map(|k| {
            let p = nodes_p[k];
            if k <= m {
                combine(&f_y[p], &wy[p], o.s0)
            } else {
                combine(&f_z[i_t - p], &wz[i_t - p], o.s0)
            }
        })
        .collect();
    let mut segs: Vec<Vec<f64>> = vec![vec![]; kk - 1];
    for k in 1..=m {
        let mut y = node_y[k - 1].clone();
        segs[k - 1] = march(&eq, &mut y, bnd(nodes_p[k - 1]), bnd(nodes_p[k]), kt, o.tol_rel, |_, _| {});
    }
    for k in (m + 1..kk).rev() {
        let mut y = node_y[k].clone();
        segs[k - 1] = march(&eq, &mut y, bnd(nodes_p[k]), bnd(nodes_p[k - 1]), kt, o.tol_rel, |_, _| {});
    }
    let steps: usize = segs.iter().map(|s| s.len() - 1).sum();
    let nodes: Vec<f64> = nodes_p.iter().map(|&p| bnd(p)).collect();
    let mut sh = Shooting::new(eq, nodes, kt);
    sh.match_node = m;
    sh.segs = segs;
    for j in 0..8 {
        sh.extra.push(ExtraRow {
            terms: vec![(j, DD::ONE), (8 + j, DD::from_f64(tj[j]))],
            rhs: if mutate::on("eignorm") { DD::ZERO } else { DD::ONE },
        });
    }
    let mut z = vec![vec![0.0f64; sh.len()]; 2];
    for j in 0..8 {
        zset(&mut z, j, DD::from_f64(abcd[j][0]));
        zset(&mut z, 8 + j, DD::from_f64(abcd[j][1]));
        zset(&mut z, 16 + j, o.s0);
        let or = sh.off_right();
        zset(&mut z, or + j, DD::from_f64(abcd[j][2]));
        zset(&mut z, or + 8 + j, DD::from_f64(abcd[j][3]));
        zset(&mut z, or + 16 + j, o.s0);
        for i in 0..kk {
            for f in 0..5 {
                zset(&mut z, sh.off_node(i) + f * 8 + j, node_y[i][f].get(j));
            }
        }
    }
    Ok(Built {
        sh,
        z,
        nodes_p,
        steps,
        null_ratio,
        gauge: tj,
        growth_out: ln_out.last().unwrap() - ln_out[0],
        growth_in: ln_in.last().unwrap() - ln_in[0],
    })
}

/// power-of-two row factors: each block's rows by its target node's size, the s rows by s
pub fn set_row_scale(sh: &mut Shooting<EigenEq, 1>, z: &[Vec<f64>]) {
    let mut rs = vec![1.0; sh.rows()];
    let pw = |v: f64| if v > 0.0 { 2f64.powi(-(v.log2().round() as i32)) } else { 1.0 };
    for b in 0..=sh.k() {
        let t = sh.block_target(b);
        for j in 0..8 {
            let top = (0..4).map(|f| z[0][t + f * 8 + j].abs()).fold(0.0f64, f64::max);
            for f in 0..4 {
                rs[sh.row_block(b) + f * 8 + j] = pw(top);
            }
            rs[sh.row_block(b) + 4 * 8 + j] = pw(z[0][t + 4 * 8 + j].abs());
        }
    }
    sh.row_scale = rs;
}

pub fn solve(b: &mut Built, tol: f64, max_iter: usize) -> Result<NewtonReport, String> {
    let opts = NewtonOpts { tol, max_iter, scaling: Scaling::Iterates { floor: 1e-250 }, ..Default::default() };
    set_row_scale(&mut b.sh, &b.z);
    let mut rep = b.sh.newton::<Double>(&mut b.z, &opts)?;
    if !rep.converged {
        set_row_scale(&mut b.sh, &b.z);
        let r2 = b.sh.newton::<Double>(&mut b.z, &opts)?;
        let mut all = rep.fnorm.clone();
        all.extend(r2.fnorm.iter().cloned());
        rep = r2;
        rep.fnorm = all;
    }
    Ok(rep)
}

/// sigma^2 of each lane from the left data, and the largest departure of any s in the solution from its lane's
pub fn sigma_lanes(b: &Built) -> ([DD; 8], f64) {
    let s: [DD; 8] = std::array::from_fn(|j| zget(&b.z, 16 + j));
    let mut spread = 0.0f64;
    for j in 0..8 {
        let mut idx = vec![b.sh.off_right() + 16 + j];
        for i in 0..b.sh.k() {
            idx.push(b.sh.off_node(i) + 4 * 8 + j);
        }
        for ix in idx {
            spread = spread.max((zget(&b.z, ix) - s[j]).to_f64().abs());
        }
    }
    (s, spread)
}

// ------------------------------------------------------------------------------------------------------------
// commands
// ------------------------------------------------------------------------------------------------------------

fn fnorm_json(rep: &NewtonReport) -> String {
    rep.fnorm.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(",")
}

pub fn cmd_planted_eigen(a: &crate::Args) {
    let t0 = std::time::Instant::now();
    let s0 = a.f("s0", -1.4);
    let r_m = a.f("rm", 3.0);
    let factor = if mutate::on("eigR") { 3.0 } else { a.f("factor", 40.0) };
    let kmin = (4.0 - 2.0 * s0.min(1.9)).sqrt().min((3.0 - s0.min(1.9)).sqrt());
    let r_t = r_m + factor / kmin;
    let (tab, left) = planted_table(r_m, r_t);
    let n = tab.x0.len();
    let i_m = tab.x0.iter().position(|&x| x == r_m).expect("r_m is a boundary");
    let eq = EigenEq::new(&tab, left, r_m, false);
    let o = BuildOpts { s0: DD::from_f64(s0), i_m, i_t: n, tol_rel: a.f("tol", 1e-34), efolds: a.f("efolds", 6.0), kt: NS };
    let mut b = match build(eq, &o) {
        Ok(b) => b,
        Err(e) => {
            println!("{{\"cmd\":\"planted_eigen\",\"s0\":{s0},\"error\":\"{e}\"}}");
            return;
        }
    };
    let t_build = t0.elapsed().as_secs_f64();
    let res = solve(&mut b, a.f("ntol", 1e-28), a.u("iters", 25));
    let (s, spread) = sigma_lanes(&b);
    let ex = crate::planted::exact::<DD>();
    let mut err = vec![];
    let mut which = 0;
    for j in 0..8 {
        let (k, e) = ex.iter().enumerate().map(|(k, x)| (k, (s[j] - x.0).to_f64().abs())).fold((0, f64::INFINITY), |m, v| if v.1 < m.1 { v } else { m });
        which = k;
        err.push(e);
    }
    let sig: Vec<String> = s.iter().map(|x| format!("\"{}\"", x.sci(32))).collect();
    let (conv, fn_s) = match &res {
        Ok(r) => (r.converged, fnorm_json(r)),
        Err(e) => (false, format!("\"{e}\"")),
    };
    println!(
        "{{\"cmd\":\"planted_eigen\",\"s0\":{s0},\"r_m\":{r_m},\"r_t\":{r_t},\"table\":{n},\"K\":{},\"match\":{},\"steps\":{},\"unknowns\":{},\"growth_out\":{:.2},\"growth_in\":{:.2},\"null_ratio\":{:?},\"converged\":{conv},\"fnorm\":[{fn_s}],\"sigma2\":[{}],\"nearest_exact\":\"{}\",\"abs_err\":{:?},\"s_spread\":{spread:.3e},\"build_s\":{t_build:.2},\"wall_s\":{:.2}}}",
        b.sh.k(),
        b.sh.match_node,
        b.steps,
        b.sh.len(),
        b.growth_out,
        b.growth_in,
        b.null_ratio,
        sig.join(","),
        ex[which].0.sci(32),
        err,
        t0.elapsed().as_secs_f64()
    );
}

/// the eigenproblem on a star from a checkpoint, and the crate's D root on the same star
pub fn cmd_eigen(a: &crate::Args) {
    use crate::{family, roots};
    let t0 = std::time::Instant::now();
    let info = crate::ckpt::load(a.s("restart", "")).unwrap_or_else(|e| panic!("{e}"));
    let cfg = info.cfg.clone();
    let thr = (1.0 - info.omega.to_f64()).powi(2);
    let mut star = crate::clone_info(&info);
    star.converged = true;
    let prep = family::prepare(&cfg, star, 0.0, 0.995 * thr).unwrap_or_else(|e| panic!("{e}"));
    let rp = prep.radial::<DD>(NS, 1.232595164407831e-30);
    let s_start = a.f("s0", 0.0) * a.f("s0mul", 1.0);
    assert!(s_start > 0.0, "s0 is the start of sigma^2");
    let n = prep.tab.x0.len();
    let bnd = |p: usize| if p == 0 { prep.tab.x0[0] } else { prep.tab.x1[p - 1] };
    let i_m0 = (0..=n).find(|&p| (bnd(p) - rp.r_m).abs() < 1e-9).expect("r_m is a table boundary");
    let i_m = (i_m0 as i64 + a.f("mshift", 0.0) as i64) as usize;
    let factor = a.f("rfar", 40.0) * if mutate::on("eigR") { 3.0 / 40.0 } else { 1.0 };
    let kmin = family::kappa_min(prep.omega.to_f64(), s_start);
    let r_want = (bnd(i_m) + factor / kmin).max(bnd(i_m) + 5.0);
    let i_t = (i_m + 1..=n).find(|&p| bnd(p) >= r_want).unwrap_or(n);
    let eq = EigenEq::new(&prep.tab, Left::Star { rs: cfg.rs, omega: prep.omega, a_over_alpha: rp.a_over_alpha }, bnd(i_m), true);
    let o = BuildOpts { s0: DD::from_f64(s_start), i_m, i_t, tol_rel: a.f("tol", 1e-34), efolds: a.f("efolds", 6.0), kt: NS };
    let mut b = match build(eq, &o) {
        Ok(b) => b,
        Err(e) => {
            println!("{{\"cmd\":\"eigen\",\"alpha_c\":{},\"s0\":{s_start},\"error\":\"{e}\"}}", info.alpha_c.to_f64());
            return;
        }
    };
    let t_build = t0.elapsed().as_secs_f64();
    let res = solve(&mut b, a.f("ntol", 1e-28), a.u("iters", 25));
    let t_solve = t0.elapsed().as_secs_f64() - t_build;
    let (s, spread) = sigma_lanes(&b);
    let (conv, fn_s) = match &res {
        Ok(r) => (r.converged, fnorm_json(r)),
        Err(e) => (false, format!("\"{e}\"")),
    };
    let sig: Vec<String> = s.iter().map(|x| format!("\"{}\"", x.sci(32))).collect();
    let spread_lanes = s.iter().map(|x| (*x - s[0]).to_f64().abs() / s[0].to_f64().abs()).fold(0.0f64, f64::max);
    println!(
        "{{\"cmd\":\"eigen\",\"alpha_c\":{},\"omega\":\"{}\",\"star_fnorm\":{:e},\"s0\":{s_start},\"r_m\":{},\"r_t\":{},\"table\":{n},\"i_m\":{i_m},\"i_t\":{i_t},\"K\":{},\"match\":{},\"steps\":{},\"unknowns\":{},\"growth_out\":{:.2},\"growth_in\":{:.2},\"null_ratio\":{:?},\"gauge\":{:?},\"converged\":{conv},\"fnorm\":[{fn_s}],\"sigma2\":[{}],\"lane_spread\":{spread_lanes:.3e},\"s_spread\":{spread:.3e},\"build_s\":{t_build:.2},\"solve_s\":{t_solve:.2}}}",
        info.alpha_c.to_f64(),
        prep.omega.sci(30),
        info.fnorm.last().unwrap(),
        bnd(i_m),
        bnd(i_t),
        b.sh.k(),
        b.sh.match_node,
        b.steps,
        b.sh.len(),
        b.growth_out,
        b.growth_in,
        b.null_ratio,
        b.gauge,
        sig.join(",")
    );
    if a.u("noD", 0) > 0 {
        return;
    }
    let t1 = std::time::Instant::now();
    let mut f = |s: DD| rp.d(s, rp.rfar(s.to_f64(), 40.0));
    let (lo, hi) = (DD::from_f64(0.5 * s_start), DD::from_f64(1.5 * s_start));
    let (flo, fhi) = (f(lo), f(hi));
    if (flo.to_f64() < 0.0) == (fhi.to_f64() < 0.0) {
        println!("{{\"cmd\":\"eigen_d\",\"error\":\"no sign change on [0.5 s0, 1.5 s0]\"}}");
        return;
    }
    let r = roots::find::<DD>(&mut f, lo, hi, flo, fhi);
    let rel = ((s[0] - r.x) / r.x).to_f64().abs();
    println!(
        "{{\"cmd\":\"eigen_d\",\"alpha_c\":{},\"s2\":\"{}\",\"evals\":{},\"fx\":{:e},\"rel_eigen_lane0\":{rel:.3e},\"wall_s\":{:.2}}}",
        info.alpha_c.to_f64(),
        r.x.sci(32),
        r.evals,
        r.fx.to_f64(),
        t1.elapsed().as_secs_f64()
    );
}
