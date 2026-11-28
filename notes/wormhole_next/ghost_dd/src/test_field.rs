//! Issue #350: a copy of choptuik-large-d's hp/modecount_cx/src/test_field.rs at 794247c8 with the angular term of a
//! test field psi = e^{lambda tau} q(tau, x) Y_l: -(L/2) c a^2 q in the p equation and +(L/2) c a^2 q in the m equation,
//! L = l (l + n - 1), with x q_x = p + m (the series and the Taylor steps carry q; its value lane is held at 0, so the
//! background's own recursion is unchanged) and T q + (p + m) = c (p - m) / x, T = omega D + lambda. With `qy` the unknowns
//! of the matrix are (q, y = p + m) at the nodes, q at the centre (the coefficient of x^l) and at the horizon (m_h = -T q_h / 2),
//! and the matching rows are the mismatches of (q, y); without it (l = 0 only) the matrix is CLD's, bit for bit.
//!
//! The test field's mode matrix (`CSolver.test_det`, `test_matrix`, `test_matvec`; notes/GHOST_ADMIXTURE.md): a second
//! scalar field psi on the background, with no back-reaction at linear order (a ghost admixture, or the imaginary part of
//! a complex field). Its equations are the p, m equations with a, c held at the background, so with test = TEST_ON the
//! tangents of a and c are set to zero wherever the series and the Taylor steps make them (inputs included): the
//! tangents of p, m are then exactly the test field's. `test_matrix_c` keeps the psi rows (p, m of every block) and the
//! psi columns (p1, the nodes' p, m, m_h): a 2M(K+1) square matrix whose determinant vanishes at the test field's growth
//! rates. psi = the background's own p, m solves it at lambda = 0 (the p, m equations are linear in p, m), so lambda = 0
//! is a zero. TEST_MUT, the control, zeroes the tangents of c only: a's response to p, m stays in, and that identity
//! breaks.
//!
//! The holds act inside the recursions, order by order, which hp's equations (`model::Dss`) and multishoot's engine do
//! not offer. So this module keeps its own copy of model.rs's series and Taylor recursion with a complex tangent, and its
//! own assembly; the full linearisation (`CSolver.mode_det`, `mode_matrix`, `mode_pivots`) is the engine's (lib.rs):
//!
//! * `Dc` (multidouble's lane): a value (double-double lanes) with a complex forward-mode tangent (re, im). The
//!   background is real, so the linearisation is real-linear in the tangent and every rule is the real dual rule
//!   applied to re and im separately;
//! * `dtau_c`: d/dtau = omega D, plus lambda (complex) times the tangent: re += lr re - li im, im += lr im + li re;
//! * `psolve_c`: the horizon series' periodic solves (A + lambda) f_d = r_d - kappa_d f_v with A = omega D + diag
//!   kappa_kk, as the real 2M x 2M system [[A + lr, -li], [li, A + lr]] (hp's `model::horizon_lus_c`; li = 0: the
//!   M x M solves of `model::horizon_lus`, for re and im separately);
//! * `centre_series_c`, `taylor_coeffs_c`, `horizon_series_c`: model.rs's series in the power-of-two scaled variables
//!   (model::series_scale), for the default layout (Ctx::horizon_alpha 0; no early series end, which is for f64 lanes);
//! * `mode_matrix_c`: the (L-1) x (L-1) assembly (Delta fixed, no phase row), with the frozen rows of the double-double
//!   projector pair `Ctx::freeze` (the engine's mode matrix uses its exact projector instead).
//!
//! With test = TEST_OFF the same code is the full linearisation: the copy of the mode matrix this crate had before it
//! took the engine's, kept only as the base of the test field.
use hpk::dd::DD;
use hpk::dv::DV;
use hpk::field::{cs, cs_range, cs_w, horner, FieldSolve, Fl};
use hpk::lane::{BaseLane, Dc};
use hpk::linalg::{ld_for, DDLu};
use hpk::model::{self as hm, series_scale, Ctx};
use rayon::prelude::*;

/// `Cx::test`: the full linearisation
pub const TEST_OFF: u8 = 0;
/// `Cx::test`: the test field (a and c tangents zeroed)
pub const TEST_ON: u8 = 1;
/// `Cx::test`: the control (c tangents zeroed, a's kept)
pub const TEST_MUT: u8 = 2;

/// The layout (hpkernel's Ctx), the complex growth rate, the sector (TEST_*), the angular momentum l, the unknowns' form
/// (`qy`: (q, y) instead of CLD's (p, m)) and a deliberate breakage (MUT_*).
pub struct Cx<'a, const B: usize> {
    pub ctx: &'a Ctx<B>,
    pub lr: DD,
    pub li: DD,
    pub test: u8,
    pub ell: usize,
    pub qy: bool,
    pub mutate: u8,
}

/// `Cx::mutate`: the angular term dropped (L = 0 under the l label)
pub const MUT_NOL: u8 = 1;
/// the angular term with the wrong sign
pub const MUT_SIGNL: u8 = 2;
/// T -> -T in the map from (q, y) to (p, m) and in m_h = -T q_h / 2
pub const MUT_SIGNT: u8 = 3;
/// the Taylor and horizon recursions of q without their `-k q_k` term (the centre series is not touched)
pub const MUT_NOQREC: u8 = 4;
/// the centre series started one order too high (x^(l+1) instead of x^l)
pub const MUT_NOTERM: u8 = 5;

type St5<const B: usize> = [Fl<Dc, B>; 5];

/// the tangent alone: the value lanes set to 0 (q is a pure tangent; the background's value lanes carry no q)
#[inline(always)]
fn unval<const B: usize>(x: &Fl<Dc, B>) -> Fl<Dc, B> {
    Fl::from_vri(&Fl::<DV, B>::zero(), &x.tan_re(), &x.tan_im())
}

impl<const B: usize> Cx<'_, B> {
    /// L / 2 = l (l + n - 1) / 2 as a double-double, with the breakages
    fn lh(&self) -> DD {
        if self.ell == 0 || !self.qy || self.mutate == MUT_NOL {
            return DD::ZERO;
        }
        let l = DD::from_f64(self.ell as f64);
        let v = (l * (l + self.ctx.n - DD::ONE)).mul_f(0.5);
        if self.mutate == MUT_SIGNL {
            -v
        } else {
            v
        }
    }
    /// whether the p, m equations carry the angular term and q is integrated
    fn use_l(&self) -> bool {
        self.qy && self.ell > 0
    }
    /// the test field: drop the tangent of a coefficient of a (TEST_ON only) ...
    #[inline(always)]
    fn hold_a(&self, x: &mut Fl<Dc, B>) {
        if self.test == TEST_ON {
            hold(x);
        }
    }
    /// ... and of c (TEST_ON and its control TEST_MUT)
    #[inline(always)]
    fn hold_c(&self, x: &mut Fl<Dc, B>) {
        if self.test != TEST_OFF {
            hold(x);
        }
    }
}

/// the value alone: a coefficient of the background, held fixed under the perturbation
#[inline(always)]
fn hold<const B: usize>(x: &mut Fl<Dc, B>) {
    for b in 0..B {
        x.0[b].r = DV::zero();
        x.0[b].i = DV::zero();
    }
}

#[inline(always)]
fn recip_int(k: usize) -> DD {
    DD::ONE / DD::from_f64(k as f64)
}

/// d/dtau = omega D, plus lambda on the (complex) tangent. With li = 0 the same operations as model.rs's dtau.
#[inline(always)]
fn dtau_c<const B: usize>(cx: &Cx<B>, x: &Fl<Dc, B>, omega: Dc) -> Fl<Dc, B> {
    let mut r = cx.ctx.d.apply(x).mul_t(omega);
    if cx.lr.hi == 0.0 && cx.li.hi == 0.0 {
        return r;
    }
    let a = DV::splat(cx.lr);
    let b = DV::splat(cx.li);
    for k in 0..B {
        let t = x.0[k];
        r.0[k].r = r.0[k].r + (t.r * a - t.i * b);
        r.0[k].i = r.0[k].i + (t.i * a + t.r * b);
    }
    r
}

// ---------------------------------------------------------------------------------------------------------------
// centre series (model.rs centre_series, in x / sigma, with dtau -> dtau_c)
// ---------------------------------------------------------------------------------------------------------------
fn centre_series_cld<const B: usize>(cx: &Cx<B>, p1: &Fl<Dc, B>, c0: &Fl<Dc, B>, omega: Dc) -> [Vec<Fl<Dc, B>>; 4] {
    let ctx = cx.ctx;
    let sig = series_scale(ctx.nodes[0]);
    let n = ctx.n;
    let n1 = n - DD::ONE;
    let nh = n.mul_f(0.5);
    let kmax = ctx.kc;
    let z = Fl::<Dc, B>::zero();
    let mut pp = vec![z; kmax + 1];
    let mut mm = vec![z; kmax + 1];
    let mut aa = vec![z; kmax + 1];
    let mut cc = vec![z; kmax + 1];
    let mut q2 = vec![z; kmax + 1];
    let mut a2 = vec![z; kmax + 1];
    aa[0] = Fl::splat(DD::ONE);
    cc[0] = *c0;
    cx.hold_c(&mut cc[0]);
    pp[1] = p1.mul_pwr2(sig);
    mm[1] = -pp[1];
    a2[0] = aa[0] * aa[0];
    let invc = Fl::<Dc, B>::splat(DD::ONE) / cc[0];
    for k in 2..=kmax {
        let kf = k as f64;
        q2[k] = cs(&pp, &pp, k) + cs(&mm, &mm, k);
        a2[k] = cs(&aa, &aa, k); // aa[k] still 0
        let s = cs(&aa, &q2, k);
        let t3 = cs(&aa, &a2, k);
        aa[k] = (s.mulf(0.5) - t3.muls(n1.mul_f(0.5))).muls(DD::ONE / (DD::from_f64(kf) + n1));
        cx.hold_a(&mut aa[k]);
        a2[k] = cs(&aa, &aa, k);
        cc[k] = cs_range(&cc, &a2, k, 0, k - 1).muls(n1 * recip_int(k));
        cx.hold_c(&mut cc[k]);
        let dp = dtau_c(cx, &pp[k - 1], omega).mul_pwr2(sig);
        let dm = dtau_c(cx, &mm[k - 1], omega).mul_pwr2(sig);
        let s1p = cs_w(&cc, &pp, k, 1, k - 1, |i| (k - i) as f64);
        let s1m = cs_w(&cc, &mm, k, 1, k - 1, |i| (k - i) as f64);
        let xpx = pp[k - 1].mulf(kf - 1.0).mul_pwr2(sig) - s1p;
        let xmx = mm[k - 1].mulf(kf - 1.0).mul_pwr2(sig) + s1m;
        let xcxp = cs_w(&cc, &pp, k, 1, k, |j| j as f64);
        let xcxm = cs_w(&cc, &mm, k, 1, k, |j| j as f64);
        let cp = cs(&cc, &pp, k);
        let cm = cs(&cc, &mm, k);
        let cpm = cp + cm;
        let r3 = (((dp + xpx) - xcxp) + cp) - cpm.muls(nh);
        let r4 = (((dm + xmx) + xcxm) - cm) + cpm.muls(nh);
        let mu11 = DD::from_f64(1.0 - kf) - nh;
        let mu12 = -nh;
        let mu21 = nh;
        let mu22 = DD::from_f64(kf - 1.0) + nh;
        let idel = DD::ONE / (-(DD::from_f64(kf - 1.0) * (DD::from_f64(kf - 1.0) + n)));
        pp[k] = ((r4.muls(mu12) - r3.muls(mu22)) * invc).muls(idel);
        mm[k] = ((r3.muls(mu21) - r4.muls(mu11)) * invc).muls(idel);
    }
    [pp, mm, aa, cc]
}

/// The background's centre series for the angular recursion, values only: c, a and c a^2 (scaled coefficients).
struct CentreBg<const B: usize> {
    cc: Vec<Fl<Dc, B>>,
    caa: Vec<Fl<Dc, B>>,
}

/// CLD's value recursion at the state's p1 and c0 (no tangents; the rate does not enter the values)
fn centre_bg<const B: usize>(cx: &Cx<B>, p1v: &Fl<DV, B>, c0v: &Fl<DV, B>, omega: Dc) -> CentreBg<B> {
    let zero = Fl::<DV, B>::zero();
    let p1 = Fl::from_vri(p1v, &zero, &zero);
    let c0 = Fl::from_vri(c0v, &zero, &zero);
    let cx0 = Cx { ctx: cx.ctx, lr: DD::ZERO, li: DD::ZERO, test: TEST_ON, ell: 0, qy: false, mutate: 0 };
    let [_, _, aa, cc] = centre_series_cld(&cx0, &p1, &c0, omega);
    let kmax = cx.ctx.kc;
    let z = Fl::<Dc, B>::zero();
    let mut a2 = vec![z; kmax + 1];
    let mut caa = vec![z; kmax + 1];
    for k in 0..=kmax {
        a2[k] = cs(&aa, &aa, k);
        caa[k] = cs(&cc, &a2, k);
    }
    CentreBg { cc, caa }
}

/// The test field's centre series for l >= 1 in (q, p, m): q = qin x^l + ..., p = m = l q / 2 at order l, then each order's
/// 2 x 2 system (CLD's with the angular term: mu entries plus L / (2k) and q_k = (p_k + m_k) / k). a and c are the
/// background's (`bg`); p, m, q are tangents only.
fn centre_series_psi<const B: usize>(cx: &Cx<B>, c0: &Fl<Dc, B>, omega: Dc, qin: &Fl<Dc, B>, bg: &CentreBg<B>) -> [Vec<Fl<Dc, B>>; 5] {
    let ctx = cx.ctx;
    let sig = series_scale(ctx.nodes[0]);
    let nh = ctx.n.mul_f(0.5);
    let kmax = ctx.kc;
    let lead = if cx.mutate == MUT_NOTERM { cx.ell + 1 } else { cx.ell };
    let lh = cx.lh();
    let z = Fl::<Dc, B>::zero();
    let mut pp = vec![z; kmax + 1];
    let mut mm = vec![z; kmax + 1];
    let mut qs = vec![z; kmax + 1];
    let invc = Fl::<Dc, B>::splat(DD::ONE) / *c0;
    qs[lead] = qin.mul_pwr2(sig.powi(lead as i32));
    pp[lead] = qs[lead].mulf(0.5 * lead as f64);
    mm[lead] = pp[lead];
    let cc = &bg.cc;
    for k in lead + 1..=kmax {
        let kf = k as f64;
        let dp = dtau_c(cx, &pp[k - 1], omega).mul_pwr2(sig);
        let dm = dtau_c(cx, &mm[k - 1], omega).mul_pwr2(sig);
        let s1p = cs_w(cc, &pp, k, 1, k - 1, |i| (k - i) as f64);
        let s1m = cs_w(cc, &mm, k, 1, k - 1, |i| (k - i) as f64);
        let xpx = pp[k - 1].mulf(kf - 1.0).mul_pwr2(sig) - s1p;
        let xmx = mm[k - 1].mulf(kf - 1.0).mul_pwr2(sig) + s1m;
        let xcxp = cs_w(cc, &pp, k, 1, k, |j| j as f64);
        let xcxm = cs_w(cc, &mm, k, 1, k, |j| j as f64);
        let cp = cs(cc, &pp, k);
        let cm = cs(cc, &mm, k);
        let cpm = cp + cm;
        let lq = cs(&bg.caa, &qs, k).muls(lh);
        let r3 = ((((dp + xpx) - xcxp) + cp) - cpm.muls(nh)) + lq;
        let r4 = ((((dm + xmx) + xcxm) - cm) + cpm.muls(nh)) - lq;
        let eps = lh / DD::from_f64(kf);
        let mu11 = DD::from_f64(1.0 - kf) - nh + eps;
        let mu12 = -nh + eps;
        let mu21 = nh - eps;
        let mu22 = DD::from_f64(kf - 1.0) + nh - eps;
        let idel = DD::ONE / (mu11 * mu22 - mu12 * mu21);
        pp[k] = ((r4.muls(mu12) - r3.muls(mu22)) * invc).muls(idel);
        mm[k] = ((r3.muls(mu21) - r4.muls(mu11)) * invc).muls(idel);
        qs[k] = (pp[k] + mm[k]).muls(recip_int(k));
    }
    [pp, mm, vec![z], vec![z], qs]
}

/// The centre series of the block's four fields and q. Without `qy`: CLD's recursion (q unused). With qy and l = 0: CLD's
/// recursion from the p1 that `qin` (q_0) gives, and q_k = (p_k + m_k) / k. With qy and l >= 1: `centre_series_psi`.
fn centre_series_c<const B: usize>(cx: &Cx<B>, p1: &Fl<Dc, B>, c0: &Fl<Dc, B>, omega: Dc, qin: &Fl<Dc, B>, bg: Option<&CentreBg<B>>) -> [Vec<Fl<Dc, B>>; 5] {
    let kmax = cx.ctx.kc;
    let z = Fl::<Dc, B>::zero();
    if cx.qy && cx.ell > 0 {
        return centre_series_psi(cx, c0, omega, qin, bg.expect("the angular centre series needs the background's"));
    }
    let [pp, mm, aa, cc] = centre_series_cld(cx, p1, c0, omega);
    let mut qs = vec![z; kmax + 1];
    if cx.qy {
        qs[0] = *qin;
        for k in 1..=kmax {
            qs[k] = unval(&(pp[k] + mm[k])).muls(recip_int(k));
        }
    }
    [pp, mm, aa, cc, qs]
}

fn centre_state_c<const B: usize>(cx: &Cx<B>, p1: &Fl<Dc, B>, c0: &Fl<Dc, B>, omega: Dc, qin: &Fl<Dc, B>, bg: Option<&CentreBg<B>>) -> St5<B> {
    let s = centre_series_c(cx, p1, c0, omega, qin, bg);
    let x = DD::from_f64(cx.ctx.nodes[0]).mul_pwr2(1.0 / series_scale(cx.ctx.nodes[0]));
    [horner(&s[0], x), horner(&s[1], x), horner(&s[2], x), horner(&s[3], x), horner(&s[4], x)]
}

// ---------------------------------------------------------------------------------------------------------------
// Taylor stepping in x (model.rs taylor_coeffs / taylor_step / taylor_path with dtau -> dtau_c)
// ---------------------------------------------------------------------------------------------------------------
struct TWork<const B: usize> {
    p: Vec<Fl<Dc, B>>,
    m: Vec<Fl<Dc, B>>,
    a: Vec<Fl<Dc, B>>,
    c: Vec<Fl<Dc, B>>,
    a2: Vec<Fl<Dc, B>>,
    q2: Vec<Fl<Dc, B>>,
    g: Vec<Fl<Dc, B>>,
    h: Vec<Fl<Dc, B>>,
    pth: Vec<Fl<Dc, B>>,
    mth: Vec<Fl<Dc, B>>,
    ww: Vec<Fl<Dc, B>>,
    vv: Vec<Fl<Dc, B>>,
    q: Vec<Fl<Dc, B>>,
    caa: Vec<Fl<Dc, B>>,
}

impl<const B: usize> TWork<B> {
    fn new(kt: usize) -> Self {
        let v = || vec![Fl::<Dc, B>::zero(); kt + 2];
        TWork { p: v(), m: v(), a: v(), c: v(), a2: v(), q2: v(), g: v(), h: v(), pth: v(), mth: v(), ww: v(), vv: v(), q: v(), caa: v() }
    }
}

fn taylor_coeffs_c<const B: usize>(cx: &Cx<B>, s: &St5<B>, x0: f64, omega: Dc, w: &mut TWork<B>) {
    let ctx = cx.ctx;
    let kt = ctx.kt;
    let n1 = ctx.n - DD::ONE;
    let nh = ctx.n.mul_f(0.5);
    let x0d = DD::from_f64(x0);
    let inv_x0 = DD::ONE / x0d;
    let x2 = [x0d * x0d, x0d.mul_f(2.0), DD::ONE];
    w.p[0] = s[0];
    w.m[0] = s[1];
    w.a[0] = s[2];
    w.c[0] = s[3];
    w.q[0] = s[4];
    let lh = cx.lh();
    cx.hold_a(&mut w.a[0]);
    cx.hold_c(&mut w.c[0]);
    let mut iw0 = Fl::<Dc, B>::zero();
    let mut iv0 = Fl::<Dc, B>::zero();
    for k in 0..kt {
        let kf = k as f64;
        w.a2[k] = cs(&w.a, &w.a, k);
        w.q2[k] = cs(&w.p, &w.p, k) + cs(&w.m, &w.m, k);
        let ca2 = cs(&w.c, &w.a2, k);
        w.g[k] = (ca2 - w.c[k]).muls(n1);
        w.h[k] = cs(&w.a, &w.q2, k) + (w.a[k] - cs(&w.a, &w.a2, k)).muls(n1);
        w.pth[k] = dtau_c(cx, &w.p[k], omega);
        w.mth[k] = dtau_c(cx, &w.m[k], omega);
        let mut xp = w.pth[k].muls(x0d);
        let mut xm = w.mth[k].muls(x0d);
        if k > 0 {
            xp = xp + w.pth[k - 1];
            xm = xm + w.mth[k - 1];
        }
        let cp = cs(&w.c, &w.p, k);
        let cm = cs(&w.c, &w.m, k);
        let cpm = cp + cm;
        let mut rp = ((cs(&w.g, &w.p, k) - xp) - cp) + cpm.muls(nh);
        let mut rm = ((cm - xm) - cs(&w.g, &w.m, k)) - cpm.muls(nh);
        let ik = inv_x0 * recip_int(k + 1);
        if cx.use_l() {
            // -(L/2) c a^2 q in the p equation's right side, +(L/2) c a^2 q in the m equation's
            w.caa[k] = ca2;
            let lq = cs(&w.caa, &w.q, k).muls(lh);
            rp = rp - lq;
            rm = rm + lq;
        }
        w.c[k + 1] = (w.g[k] - w.c[k].mulf(kf)).muls(ik);
        w.a[k + 1] = (w.h[k].mulf(0.5) - w.a[k].mulf(kf)).muls(ik);
        cx.hold_c(&mut w.c[k + 1]);
        cx.hold_a(&mut w.a[k + 1]);
        // W = x (x - c), V = x (x + c)
        let mut xc = w.c[k].muls(x0d);
        if k > 0 {
            xc = xc + w.c[k - 1];
        }
        if k <= 2 {
            w.ww[k] = (-xc).adds(x2[k]);
            w.vv[k] = xc.adds(x2[k]);
        } else {
            w.ww[k] = -xc;
            w.vv[k] = xc;
        }
        if k == 0 {
            iw0 = Fl::<Dc, B>::splat(DD::ONE) / w.ww[0];
            iv0 = Fl::<Dc, B>::splat(DD::ONE) / w.vv[0];
        }
        let ik1 = recip_int(k + 1);
        let (sp, sm) = if k >= 1 {
            (cs_w(&w.ww, &w.p, k + 1, 1, k, |j| (k + 1 - j) as f64), cs_w(&w.vv, &w.m, k + 1, 1, k, |j| (k + 1 - j) as f64))
        } else {
            (Fl::zero(), Fl::zero())
        };
        w.p[k + 1] = ((rp - sp) * iw0).muls(ik1);
        w.m[k + 1] = ((rm - sm) * iv0).muls(ik1);
        if cx.qy {
            // x q_x = p + m: x0 (k + 1) q_{k+1} + k q_k = y_k
            let y = unval(&(w.p[k] + w.m[k]));
            let kq = if cx.mutate == MUT_NOQREC { Fl::zero() } else { w.q[k].mulf(kf) };
            w.q[k + 1] = (y - kq).muls(ik);
        }
    }
}

fn taylor_path_c<const B: usize>(cx: &Cx<B>, s0: &St5<B>, xs: &[f64], omega: Dc, w: &mut TWork<B>) -> St5<B> {
    let kt = cx.ctx.kt;
    let mut s = *s0;
    for i in 0..xs.len() - 1 {
        taylor_coeffs_c(cx, &s, xs[i], omega, w);
        let h = DD::from_f64(xs[i + 1]) - DD::from_f64(xs[i]);
        s = [horner(&w.p[..=kt], h), horner(&w.m[..=kt], h), horner(&w.a[..=kt], h), horner(&w.c[..=kt], h), horner(&w.q[..=kt], h)];
    }
    s
}

// ---------------------------------------------------------------------------------------------------------------
// horizon series (model.rs horizon_series, in u / sigma, with complex lambda in the tangent solves)
// ---------------------------------------------------------------------------------------------------------------

/// The horizon solves' factors: `lus` at the values; `lus_t` = A + lr (M x M, model::horizon_lus with shift lr; for
/// the tangents when li = 0, then empty when lr = 0 too: `lus` serves); `lus2` the 2M x 2M form when li != 0
/// (model::horizon_lus_c).
struct HLus {
    lus: Vec<DDLu>,
    lus_t: Vec<DDLu>,
    lus2: Vec<DDLu>,
}

impl HLus {
    fn new<const B: usize>(cx: &Cx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<HLus, String> {
        let ctx = cx.ctx;
        let l = ctx.len();
        let delta = DD { hi: zh[l - 1], lo: zl[l - 1] };
        let ah = ctx.fld(zh, zl, ctx.off_ah());
        let lus = hm::horizon_lus(ctx, &ah, delta, par, DD::ZERO)?;
        let (lus_t, lus2) = if cx.li.hi != 0.0 {
            (Vec::new(), hm::horizon_lus_c(ctx, &ah, delta, cx.lr, cx.li, par)?)
        } else if cx.lr.hi != 0.0 {
            (hm::horizon_lus(ctx, &ah, delta, par, cx.lr)?, Vec::new())
        } else {
            (Vec::new(), Vec::new())
        };
        Ok(HLus { lus, lus_t, lus2 })
    }
}

/// (omega D + diag kappa) f = r at the values (lu, real M x M); for the complex tangent
/// (A + lambda) f_d = r_d - kappa_d f_v (Delta fixed, so omega has no tangent): with li = 0 the M x M solves of A + lr
/// for re and im (model.rs psolve's operations), otherwise the 2M x 2M real form.
fn psolve_c<const B: usize>(h: &HLus, kk: usize, kappa: &Fl<Dc, B>, rhs: &Fl<Dc, B>) -> Fl<Dc, B> {
    let m = 8 * B;
    let fv = h.lus[kk].solve_lanes(&rhs.val());
    let rr = rhs.tan_re() - kappa.tan_re() * fv;
    let ri = rhs.tan_im() - kappa.tan_im() * fv;
    if h.lus2.is_empty() {
        let lu_t = if h.lus_t.is_empty() { &h.lus[kk] } else { &h.lus_t[kk] };
        return Fl::from_vri(&fv, &lu_t.solve_lanes(&rr), &lu_t.solve_lanes(&ri));
    }
    let mut hh = vec![0.0; m];
    let mut ll = vec![0.0; m];
    let mut b = vec![DD::ZERO; 2 * m];
    rr.store(&mut hh, &mut ll);
    for i in 0..m {
        b[i] = DD { hi: hh[i], lo: ll[i] };
    }
    ri.store(&mut hh, &mut ll);
    for i in 0..m {
        b[i + m] = DD { hi: hh[i], lo: ll[i] };
    }
    h.lus2[kk].solve(&mut b);
    for i in 0..m {
        hh[i] = b[i].hi;
        ll[i] = b[i].lo;
    }
    let fr = Fl::<DV, B>::load(&hh, &ll);
    for i in 0..m {
        hh[i] = b[i + m].hi;
        ll[i] = b[i + m].lo;
    }
    let fi = Fl::<DV, B>::load(&hh, &ll);
    Fl::from_vri(&fv, &fr, &fi)
}

fn horizon_series_c<const B: usize>(cx: &Cx<B>, m0: &Fl<Dc, B>, a0: &Fl<Dc, B>, omega: Dc, hl: &HLus, q0: &Fl<Dc, B>) -> [Vec<Fl<Dc, B>>; 5] {
    let ctx = cx.ctx;
    let sig = series_scale(ctx.u0().hi);
    let isig = 1.0 / sig;
    let n1 = ctx.n - DD::ONE;
    let nh = ctx.n.mul_f(0.5);
    let ks = ctx.ks;
    let len = ks + 2;
    let z = Fl::<Dc, B>::zero();
    let one = Fl::<Dc, B>::splat(DD::ONE);
    let mut pp = vec![z; len];
    let mut mm = vec![z; len];
    let mut aa = vec![z; len];
    let mut cc = vec![z; len];
    let mut a2 = vec![z; len];
    let mut q2 = vec![z; len];
    let mut dp = vec![z; len];
    let mut dm = vec![z; len];
    let mut pm = vec![z; len];
    let mut vv = vec![z; len];
    let mut ww = vec![z; len];
    let mut zc = vec![z; len];
    let mut qs = vec![z; len];
    let mut caa = vec![z; len];
    let lh = cx.lh();
    qs[0] = *q0;
    aa[0] = *a0;
    cx.hold_a(&mut aa[0]);
    cc[0] = one;
    mm[0] = *m0;
    a2[0] = aa[0] * aa[0];
    dm[0] = dtau_c(cx, &mm[0], omega);
    let sone = one.mul_pwr2(sig);
    let wfun = |c: &Vec<Fl<Dc, B>>, i: usize| -> Fl<Dc, B> {
        match i {
            0 => one - c[0],
            1 => -c[1] - sone,
            _ => -c[i],
        }
    };
    let zfun = |c: &Vec<Fl<Dc, B>>, i: usize| -> Fl<Dc, B> {
        match i {
            0 => c[0] + one,
            1 => c[1] - sone,
            _ => c[i],
        }
    };
    ww[0] = wfun(&cc, 0);
    zc[0] = zfun(&cc, 0);
    let izc0 = one / zc[0];
    for kk in 0..=ks {
        let kf = kk as f64;
        let ik1 = recip_int(kk + 1);
        let ca2 = cs(&cc, &a2, kk);
        caa[kk] = ca2;
        let ca1 = ca2 - cc[kk];
        cc[kk + 1] = (cc[kk].mulf(kf) - ca1.muls(n1)).muls(ik1).mul_pwr2(sig);
        cx.hold_c(&mut cc[kk + 1]);
        ww[kk + 1] = wfun(&cc, kk + 1) - wfun(&cc, kk).mul_pwr2(sig);
        vv[kk] = cc[kk + 1].mulf((kk + 1) as f64).mul_pwr2(isig) - cc[kk].mulf(kf);
        zc[kk + 1] = zfun(&cc, kk + 1) - zfun(&cc, kk).mul_pwr2(sig);
        pm[kk] = pp[kk] + mm[kk];
        let wpu = cs_w(&pp, &ww, kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let tau = if kk >= 1 { -dp[kk - 1].mul_pwr2(sig) } else { z };
        let mut r = (((tau - wpu) + cs(&vv, &pp, kk)) + cs(&cc, &pp, kk)) - cs(&cc, &pm, kk).muls(nh);
        // q_kk is known: it follows from y_{kk-1}
        let lq = if cx.use_l() { cs(&caa, &qs, kk).muls(lh) } else { z };
        if cx.use_l() {
            r = r + lq;
        }
        let c1 = cc[1].mul_pwr2(isig);
        let kappa = ((c1 + one).mulf(kf) + c1 + one).adds(-nh);
        pp[kk] = psolve_c(hl, kk, &kappa, &(-r));
        dp[kk] = dtau_c(cx, &pp[kk], omega);
        q2[kk] = cs(&pp, &pp, kk) + cs(&mm, &mm, kk);
        if kk == ks {
            break;
        }
        let ag = cs(&aa, &q2, kk) + (aa[kk] - cs(&aa, &a2, kk)).muls(n1);
        aa[kk + 1] = (aa[kk].mulf(kf) - ag.mulf(0.5)).muls(ik1).mul_pwr2(sig);
        cx.hold_a(&mut aa[kk + 1]);
        a2[kk + 1] = cs(&aa, &aa, kk + 1);
        let tau = if kk >= 1 { dm[kk] - dm[kk - 1].mul_pwr2(sig) } else { dm[kk] };
        pm[kk] = pp[kk] + mm[kk];
        if cx.qy {
            // x q_x = p + m in u = 1 - x: (kk + 1) q_{kk+1} = kk q_kk - y_kk
            let kq = if cx.mutate == MUT_NOQREC { z } else { qs[kk].mulf(kf) };
            qs[kk + 1] = (kq - unval(&pm[kk])).muls(ik1).mul_pwr2(sig);
        }
        let zmu = cs_w(&mm, &zc, kk + 1, 0, kk, |i| i as f64).mul_pwr2(isig);
        let mut rest = (((tau - zmu) - cs(&vv, &mm, kk)) - cs(&cc, &mm, kk)) + cs(&cc, &pm, kk).muls(nh);
        if cx.use_l() {
            rest = rest - lq;
        }
        mm[kk + 1] = (rest * izc0).muls(ik1).mul_pwr2(sig);
        dm[kk + 1] = dtau_c(cx, &mm[kk + 1], omega);
    }
    pp.truncate(ks + 1);
    mm.truncate(ks + 1);
    aa.truncate(ks + 1);
    cc.truncate(ks + 1);
    qs.truncate(ks + 1);
    [pp, mm, aa, cc, qs]
}

/// (p, m) tangents from the unknowns' (q, y) at x with the background's c: p, m = (y +- (x / c)(T q + y)) / 2
fn qy_to_pm<const B: usize>(cx: &Cx<B>, q: &Fl<Dc, B>, y: &Fl<Dc, B>, x: DD, c: &Fl<Dc, B>, omega: Dc) -> (Fl<Dc, B>, Fl<Dc, B>) {
    let tq = t_apply(cx, q, omega);
    let b = (tq + *y) * (Fl::<Dc, B>::splat(x) / *c);
    ((*y + b).mulf(0.5), (*y - b).mulf(0.5))
}

/// T q = (omega D + lambda) q (the breakage `MUT_SIGNT` flips its sign where the unknowns are mapped)
fn t_apply<const B: usize>(cx: &Cx<B>, q: &Fl<Dc, B>, omega: Dc) -> Fl<Dc, B> {
    let t = dtau_c(cx, q, omega);
    if cx.mutate == MUT_SIGNT {
        -t
    } else {
        t
    }
}

/// a state's field with the value of the background's `v` and the tangent of `t`
fn with_value<const B: usize>(v: &Fl<Dc, B>, t: &Fl<Dc, B>) -> Fl<Dc, B> {
    Fl::from_vri(&v.val(), &t.tan_re(), &t.tan_im())
}

fn block_state_c<const B: usize>(cx: &Cx<B>, b: usize, inp: &[Fl<Dc, B>], delta: Dc, hl: &HLus, bg: Option<&CentreBg<B>>) -> St5<B> {
    let ctx = cx.ctx;
    let omega = Dc::splat(DD::TWO_PI) / delta;
    let k = ctx.k();
    let zq = Fl::<Dc, B>::zero();
    if b == 0 {
        if !cx.qy {
            centre_state_c(cx, &inp[0], &inp[1], omega, &zq, None)
        } else {
            // the unknown is q_l, the coefficient of x^l (l = 0: q_0, and p1 = T q_0 / (2 c_0))
            let q0 = unval(&inp[0]);
            let p1 = if cx.ell == 0 { with_value(&inp[0], &(t_apply(cx, &q0, omega) / inp[1]).mulf(0.5)) } else { inp[0] };
            centre_state_c(cx, &p1, &inp[1], omega, &q0, bg)
        }
    } else if b < k {
        let mut w = TWork::<B>::new(ctx.kt);
        let xs = &ctx.segs[b - 1];
        let s0: St5<B> = if !cx.qy {
            [inp[0], inp[1], inp[2], inp[3], zq]
        } else {
            let qt = unval(&inp[0]);
            let yt = unval(&inp[1]);
            let (pt, mt) = qy_to_pm(cx, &qt, &yt, DD::from_f64(xs[0]), &inp[3], omega);
            [with_value(&inp[0], &pt), with_value(&inp[1], &mt), inp[2], inp[3], qt]
        };
        taylor_path_c(cx, &s0, xs, omega, &mut w)
    } else {
        // the unknown is q_h, with m_h = -T q_h / 2 (c = 1 at the horizon)
        let (m0, q0) = if !cx.qy {
            (inp[0], zq)
        } else {
            let qh = unval(&inp[0]);
            (with_value(&inp[0], &t_apply(cx, &qh, omega).mulf(-0.5)), qh)
        };
        let s = horizon_series_c(cx, &m0, &inp[1], omega, hl, &q0);
        let u = ctx.u0().mul_pwr2(1.0 / series_scale(ctx.u0().hi));
        [horner(&s[0], u), horner(&s[1], u), horner(&s[2], u), horner(&s[3], u), horner(&s[4], u)]
    }
}

/// whether input field f of block b is a test-field unknown (p1; a node's p, m; m_h)
fn psi_input<const B: usize>(ctx: &Ctx<B>, b: usize, f: usize) -> bool {
    if b == 0 || b == ctx.k() {
        f == 0
    } else {
        f < 2
    }
}

/// Complex mode matrix M(lambda) of this module's recursion, (L-1) x (L-1), column-major with leading dimension
/// ld_for(L-1): (re_hi, re_lo, im_hi, im_lo, ld). With cx.test != TEST_OFF only the test field's columns are computed
/// (the others hold only the -1 of their target), as test_matrix_c needs.
#[allow(clippy::type_complexity)]
pub fn mode_matrix_c<const B: usize>(cx: &Cx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, usize), String> {
    let ctx = cx.ctx;
    let l = ctx.len();
    if zh.len() != l || zl.len() != l {
        return Err(format!("z must have length {l}"));
    }
    if ctx.horizon_alpha != 0 {
        return Err("horizon_alpha must be 0 (the horizon series in a)".into());
    }
    let n = l - 1;
    let m = Ctx::<B>::M;
    let ld = ld_for(n);
    let delta = DD { hi: zh[l - 1], lo: zl[l - 1] };
    if cx.qy && ctx.freeze.is_some() {
        return Err("the (q, y) unknowns do not support a frozen layout (Ctx::freeze)".into());
    }
    if cx.qy && cx.test != TEST_ON {
        return Err("the (q, y) unknowns need mode 1 (the test field)".into());
    }
    let hl = HLus::new(cx, zh, zl, par)?;
    // the background's centre series for the angular recursion, once for all columns
    let bg = if cx.use_l() {
        let omega = Dc::splat(DD::TWO_PI) / Dc::cst(DV::splat(delta));
        Some(centre_bg(cx, &ctx.fld(zh, zl, 0), &ctx.fld(zh, zl, m), omega))
    } else {
        None
    };
    let nb = ctx.k() + 1;
    let mut tasks: Vec<(usize, usize, usize)> = Vec::new();
    for b in 0..nb {
        let ins = ctx.block_inputs(b);
        for f in 0..ins.len() {
            if cx.test != TEST_OFF && !psi_input(ctx, b, f) {
                continue;
            }
            for j in 0..m {
                tasks.push((b, f, j));
            }
        }
    }
    let column = |&(b, f, j): &(usize, usize, usize)| -> Vec<(DD, DD)> {
        let ins = ctx.block_inputs(b);
        let inp: Vec<Fl<Dc, B>> = ins
            .iter()
            .enumerate()
            .map(|(fi, &o)| {
                let v = ctx.fld(zh, zl, o);
                let mut t = Fl::<DV, B>::zero();
                if fi == f {
                    let mut th = vec![0.0; m];
                    let tl = vec![0.0; m];
                    th[j] = 1.0;
                    t = Fl::load(&th, &tl);
                }
                Fl::from_vri(&v, &t, &Fl::<DV, B>::zero())
            })
            .collect();
        let d = Dc::cst(DV::splat(delta));
        let s5 = block_state_c(cx, b, &inp, d, &hl, bg.as_ref());
        // the rows: (p, m, a, c) or, with qy, (q, y = p + m, a, c); only the first two enter the test field's matrix
        let s: [Fl<Dc, B>; 4] = if cx.qy { [s5[4], s5[0] + s5[1], s5[2], s5[3]] } else { [s5[0], s5[1], s5[2], s5[3]] };
        let mut out = Vec::with_capacity(4 * m);
        for q in 0..4 {
            let (mut tr, mut ti) = (s[q].tan_re(), s[q].tan_im());
            if let (true, 0, Some((lo, _))) = (b == ctx.k(), q, &ctx.freeze) {
                tr = lo.apply(&tr);
                ti = lo.apply(&ti);
            }
            for i in 0..m {
                out.push((tr.get(i), ti.get(i)));
            }
        }
        out
    };
    let cols: Vec<Vec<(DD, DD)>> = if par { tasks.par_iter().map(column).collect() } else { tasks.iter().map(column).collect() };
    let mut rh = vec![0.0; ld * n];
    let mut rl = vec![0.0; ld * n];
    let mut ih = vec![0.0; ld * n];
    let mut il = vec![0.0; ld * n];
    for (&(b, f, j), col) in tasks.iter().zip(&cols) {
        let c = ctx.block_inputs(b)[f] + j;
        for (r, (vr, vi)) in col.iter().enumerate() {
            let idx = c * ld + b * 4 * m + r;
            rh[idx] = vr.hi;
            rl[idx] = vr.lo;
            ih[idx] = vi.hi;
            il[idx] = vi.lo;
        }
    }
    let add_re = |rh: &mut Vec<f64>, rl: &mut Vec<f64>, idx: usize, v: DD| {
        let s = DD { hi: rh[idx], lo: rl[idx] } + v;
        rh[idx] = s.hi;
        rl[idx] = s.lo;
    };
    for b in 0..nb {
        let t = ctx.block_target(b);
        for r in 0..4 * m {
            if let (true, Some((lo, hi))) = (b == ctx.k() && r < m, &ctx.freeze) {
                for j in 0..m {
                    add_re(&mut rh, &mut rl, (t + j) * ld + b * 4 * m + r, -lo.cols[j].get(r));
                    add_re(&mut rh, &mut rl, j * ld + b * 4 * m + r, hi.cols[j].get(r));
                }
                continue;
            }
            add_re(&mut rh, &mut rl, (t + r) * ld + b * 4 * m + r, -DD::ONE);
        }
    }
    Ok((rh, rl, ih, il, ld))
}

/// The test field's unknowns (column indices of z in the mode matrix): p1, each node's p and m, m_h. The psi rows are
/// the p, m rows of every block, at the same positions within the layout (row b 4M + r, r < 2M).
pub fn psi_index<const B: usize>(ctx: &Ctx<B>) -> (Vec<usize>, Vec<usize>) {
    let m = Ctx::<B>::M;
    let mut cols: Vec<usize> = (0..m).collect();
    for i in 0..ctx.k() {
        cols.extend(ctx.off_node(i)..ctx.off_node(i) + 2 * m);
    }
    cols.extend(ctx.off_mh()..ctx.off_mh() + m);
    let mut rows = Vec::with_capacity(cols.len());
    for b in 0..ctx.k() + 1 {
        rows.extend(b * 4 * m..b * 4 * m + 2 * m);
    }
    (rows, cols)
}

/// The test field's mode matrix: the psi rows and columns of mode_matrix_c with cx.test set, (2M(K+1))^2,
/// column-major with leading dimension ld_for(2M(K+1)): (re_hi, re_lo, im_hi, im_lo, ld).
#[allow(clippy::type_complexity)]
pub fn test_matrix_c<const B: usize>(cx: &Cx<B>, zh: &[f64], zl: &[f64], par: bool) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, usize), String> {
    if cx.test == TEST_OFF {
        return Err("test_matrix_c needs Cx::test set".into());
    }
    let (rh, rl, ih, il, ld) = mode_matrix_c(cx, zh, zl, par)?;
    let (rows, cols) = psi_index(cx.ctx);
    let n = cols.len();
    let ldp = ld_for(n);
    let mut out = [vec![0.0; ldp * n], vec![0.0; ldp * n], vec![0.0; ldp * n], vec![0.0; ldp * n]];
    for (jc, &c) in cols.iter().enumerate() {
        for (ir, &r) in rows.iter().enumerate() {
            for (o, src) in out.iter_mut().zip([&rh, &rl, &ih, &il]) {
                o[jc * ldp + ir] = src[c * ld + r];
            }
        }
    }
    let [a, b, c, d] = out;
    Ok((a, b, c, d, ldp))
}

/// One block's response to a given complex tangent, for checks: `tin[f]` = (re_hi, re_lo, im_hi, im_lo), each of length M, is
/// the f-th test-field unknown of block b (slot 0 and, at a node's block, slot 1; the centre and horizon blocks have one).
/// Returns the first two rows of the block's output, (re_hi, re_lo, im_hi, im_lo) each: (p, m), or with qy (q, y = p + m).
#[allow(clippy::type_complexity)]
pub fn block_apply_c<const B: usize>(cx: &Cx<B>, zh: &[f64], zl: &[f64], b: usize, tin: &[[Vec<f64>; 4]]) -> Result<Vec<[Vec<f64>; 4]>, String> {
    let ctx = cx.ctx;
    let l = ctx.len();
    if zh.len() != l || zl.len() != l {
        return Err(format!("z must have length {l}"));
    }
    let m = Ctx::<B>::M;
    let delta = DD { hi: zh[l - 1], lo: zl[l - 1] };
    let hl = HLus::new(cx, zh, zl, true)?;
    let d = Dc::cst(DV::splat(delta));
    let omega = Dc::splat(DD::TWO_PI) / d;
    let bg = if cx.use_l() { Some(centre_bg(cx, &ctx.fld(zh, zl, 0), &ctx.fld(zh, zl, m), omega)) } else { None };
    let ins = ctx.block_inputs(b);
    let inp: Vec<Fl<Dc, B>> = ins
        .iter()
        .enumerate()
        .map(|(fi, &o)| {
            let v = ctx.fld(zh, zl, o);
            if fi < tin.len() && psi_input(ctx, b, fi) {
                Fl::from_vri(&v, &Fl::load(&tin[fi][0], &tin[fi][1]), &Fl::load(&tin[fi][2], &tin[fi][3]))
            } else {
                Fl::from_vri(&v, &Fl::<DV, B>::zero(), &Fl::<DV, B>::zero())
            }
        })
        .collect();
    let s5 = block_state_c(cx, b, &inp, d, &hl, bg.as_ref());
    let s: [Fl<Dc, B>; 2] = if cx.qy { [s5[4], s5[0] + s5[1]] } else { [s5[0], s5[1]] };
    let mut out = Vec::new();
    for f in s.iter() {
        let (re, im) = (f.tan_re(), f.tan_im());
        let (mut a, mut bb, mut c, mut dd) = (vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![0.0; m]);
        re.store(&mut a, &mut bb);
        im.store(&mut c, &mut dd);
        out.push([a, bb, c, dd]);
    }
    Ok(out)
}
