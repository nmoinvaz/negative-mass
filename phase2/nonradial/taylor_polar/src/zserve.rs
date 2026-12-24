//! Z(r_m; s), the decaying Zerilli solution itself, at complex s (negative-mass #293): the commands `zs` (a list of s) and
//! `zserve` (s read from stdin, one JSON line out per line in), for the zero counts of zerilli_zeros.py.
//!
//! The system and the start are zerilli_zeros.py's, in the WKB-scaled variables y = (Z, f Z') exp(Psi), Psi(r) = int_{R_z}^r k/f,
//! k = sqrt(s^2 + V) on the principal branch:
//!     dy1/dr = (y2 + k y1)/f,   dy2/dr = ((s^2 + V) y1 + k y2)/f,   y(R_z) = (k^(-1/2), -k^(1/2)),
//! from the fixed radius R_z (`rz`) inward to r_m. The returned y1 = Z(r_m; s) exp(Psi(r_m)) has the zeros of Z(r_m; s) and the
//! returned q = y2/y1 = f Z'/Z.
//!
//! Stiffness. The other solution decays inward as exp(2 Psi), so the system is stiff at large R_z. The integrator is explicit: a
//! Taylor series of order `order` (30) in r about the step's start x0 (the series of V, k = sqrt(s^2 + V) and 1/f by `ser`), with
//! the step h the largest for which the last two coefficients of each component satisfy |y_k| h^k <= tol |y_0|, h <= x0/2 (as
//! `polar::zerilli_q`). The truncated series of the decaying mode exp(-2 k h) has error (2 k h)^N / N!, so a rounding error seeded
//! in that mode is damped, not amplified, only when the step keeps 2 k h below about 14 at order 30 and tol 2.2e-14: the
//! coefficient rule enforces it and the step count grows as the integral of k / f dr. No implicit method is used.
//!
//! Options: lane (f64, dd, qd), l, rm, rz (the box's R_z, a float), pc, zc, omega, eps, lam, mu (the star, for M_ext = m(r_m)),
//! flat=1 (M = 0, flat space: Z = r k_l(s r) exactly), mext (override of the star's M_ext), order, tol, zfac (znonorm's start),
//! qric=1 (adds the Riccati q of `polar::zerilli_q` from `polar::far_start`, an integration in other variables).
//! Mutations (`mutate=`): zlshift (l + 1 in the potential), zksign (k -> -k in the diagonal of the system), znonorm (start
//! y = (1, -k) at R_0 = r_m + zfac (40 + 20 l)/|s| + 50 as zerilli_zeros.py --mutate=nonorm), zrz_near (the start at r_m + 1, not R_z), zstart_sign (y2 = +k^(1/2) at the start), mext0, star_eps.
use crate::complex::Cx;
use crate::num::Num;
use crate::plane::recips;
use crate::polar::{self, lam_l, zerilli_v};
use crate::ser::*;
use crate::{star, Args};
use multidouble::dd::DD;
use std::io::{BufRead, Write};
use std::time::Instant;

pub struct ZSetup<T: Num> {
    pub l: usize,
    pub rm: f64,
    pub rz: f64,
    pub mext: Cx<T>,
    pub order: usize,
    pub tol: f64,
    pub t_star: f64,
}

pub fn zsetup<T: Num>(a: &Args) -> ZSetup<T> {
    let l = a.u("l", 2);
    let rm = a.f("rm", 24.10980364018201);
    let rz = a.f("rz", f64::NAN);
    assert!(rz.is_finite() && rz > rm, "rz (the box's R_z) is required");
    let order = a.u("order", 30);
    let tol = a.f("tol", T::EPS * 100.0);
    let t = Instant::now();
    let mut mext = Cx::<T>::zero();
    if a.s("flat", "0") != "1" {
        let mo = a.f("mext", f64::NAN);
        if mo.is_finite() {
            mext = Cx::<T>::from_f64(mo);
        } else {
            let m = crate::model(a);
            let sp = crate::star_pars::<DD>(&m);
            let scfg = crate::solve_cfg(a);
            let (pc, zc) = crate::parse_star(a);
            let st = star::build_star(pc, zc, &sp, &scfg, rm + 1.0);
            mext = Cx::<T>::from_dd(st.state(rm)[2]);
        }
    }
    ZSetup { l, rm, rz, mext, order, tol, t_star: t.elapsed().as_secs_f64() }
}

pub struct ZOut<T: Num> {
    pub y1: Cx<T>,
    pub y2: Cx<T>,
    pub steps: usize,
    pub rz: f64,
}

/// y(r_m) of the system above for one s, started at R_z (see the module doc)
pub fn z_eval<T: Num>(su: &ZSetup<T>, zfac: f64, s: Cx<T>) -> ZOut<T> {
    let one = Cx::<T>::one();
    let two = one + one;
    let mass = if crate::mutate::on("mext0") { Cx::<T>::zero() } else { su.mext };
    let l = su.l;
    let lam = if crate::mutate::on("zlshift") { Cx::<T>::from_f64((l * (l + 3)) as f64) / two } else { lam_l::<Cx<T>>(l) };
    let s2 = s * s;
    let sabs = s.mag();
    let order = su.order;
    let ksg = if crate::mutate::on("zksign") { -one } else { one };
    let nonorm = crate::mutate::on("znonorm");
    let r_start = if nonorm {
        su.rm + zfac * (40.0 + 20.0 * l as f64) / sabs + 50.0
    } else if crate::mutate::on("zrz_near") {
        su.rm + 1.0
    } else {
        su.rz
    };
    let k0 = (s2 + zerilli_v(Cx::<T>::from_f64(r_start), mass, lam)).sqrt();
    let ysg = if crate::mutate::on("zstart_sign") { one } else { -one };
    let (mut ya, mut yb) = if nonorm { (one, -k0) } else { (k0.sqrt().recip(), ysg * k0.sqrt()) };
    let inv = recips::<Cx<T>>();
    let three_m = mass * Cx::<T>::from_f64(3.0);
    let nine_m2 = Cx::<T>::from_f64(9.0) * mass * mass;
    let mut x0 = r_start;
    let mut steps = 0usize;
    while x0 > su.rm {
        let r = Ser::var(Cx::<T>::from_f64(x0));
        let rinv = recip(&r);
        let f = adds(&scl(&rinv, -(mass + mass)), one);
        let a = recip(&f);
        let lr = scl(&r, lam);
        let n1 = add(&scl(&mul(&mul(&r, &r), &adds(&scl(&r, lam + one), three_m)), lam * lam), &scl(&adds(&lr, mass), nine_m2));
        let d1 = mul(&powi(&r, 3), &powi(&adds(&lr, three_m), 2));
        let w = scl(&mul(&n1, &recip(&d1)), two);
        let p = adds(&mul(&f, &w), s2);
        let k = scl(&sqrt(&p), ksg);
        let mut y1 = [Cx::<T>::zero(); KMAX + 1];
        let mut y2 = [Cx::<T>::zero(); KMAX + 1];
        let mut b1 = [Cx::<T>::zero(); KMAX + 1];
        let mut b2 = [Cx::<T>::zero(); KMAX + 1];
        y1[0] = ya;
        y2[0] = yb;
        for n in 0..order {
            let mut s1 = y2[n];
            let mut s2_ = Cx::<T>::zero();
            for i in 0..=n {
                s1 = s1 + k.get(i) * y1[n - i];
                s2_ = s2_ + p.get(i) * y1[n - i] + k.get(i) * y2[n - i];
            }
            b1[n] = s1;
            b2[n] = s2_;
            let mut c1 = Cx::<T>::zero();
            let mut c2 = Cx::<T>::zero();
            for i in 0..=n {
                c1 = c1 + a.get(i) * b1[n - i];
                c2 = c2 + a.get(i) * b2[n - i];
            }
            y1[n + 1] = c1 * inv[n + 1];
            y2[n + 1] = c2 * inv[n + 1];
        }
        let (m1, m2) = (y1[0].mag().max(1e-300), y2[0].mag().max(1e-300));
        let mut h = x0 * 0.5;
        for kk in [order - 1, order] {
            for (c, m) in [(&y1, m1), (&y2, m2)] {
                let e = c[kk].mag() / m;
                if e > 0.0 {
                    h = h.min((su.tol / e).powf(1.0 / kk as f64));
                }
            }
        }
        let x1 = if x0 - h <= su.rm { su.rm } else { x0 - h };
        let hh = Cx::<T>::from_f64(x1) - Cx::<T>::from_f64(x0);
        let mut v1 = y1[order];
        let mut v2 = y2[order];
        for kk in (0..order).rev() {
            v1 = v1 * hh + y1[kk];
            v2 = v2 * hh + y2[kk];
        }
        ya = v1;
        yb = v2;
        x0 = x1;
        steps += 1;
    }
    ZOut { y1: ya, y2: yb, steps, rz: r_start }
}

fn pair<T: Num>(c: Cx<T>) -> String {
    format!("[{:e},{:e}]", c.re.to_f64(), c.im.to_f64())
}

pub fn eval_line<T: Num>(a: &Args, su: &ZSetup<T>, sre: f64, sim: f64) -> String {
    let zfac = a.f("zfac", 1.0);
    let s = Cx::new(T::from_f64(sre), T::from_f64(sim));
    let t = Instant::now();
    let o = z_eval(su, zfac, s);
    let wall = t.elapsed().as_secs_f64();
    let q = o.y2 / o.y1;
    let qr = if a.s("qric", "0") == "1" {
        let mass = if crate::mutate::on("mext0") { Cx::<T>::zero() } else { su.mext };
        let (q, n) = polar::zerilli_q(s, mass, su.l, polar::far_start(su.rm, sre.hypot(sim), su.l), su.rm, su.order, su.tol);
        format!(",\"q_ric\":{},\"steps_ric\":{}", pair(q), n)
    } else {
        String::new()
    };
    format!(
        "{{\"cmd\":\"zs\",\"lane\":\"{}\",\"l\":{},\"re\":{:?},\"im\":{:?},\"y1\":{},\"y2\":{},\"q\":{},\"y1_s\":[\"{}\",\"{}\"],\"steps\":{},\"wall\":{:.5},\"rz\":{:?}{}}}",
        T::NAME,
        su.l,
        sre,
        sim,
        pair(o.y1),
        pair(o.y2),
        pair(q),
        o.y1.re.sci(34),
        o.y1.im.sci(34),
        o.steps,
        wall,
        o.rz,
        qr
    )
}

fn setup_line<T: Num>(su: &ZSetup<T>) -> String {
    format!(
        "{{\"cmd\":\"zs_setup\",\"lane\":\"{}\",\"l\":{},\"rm\":{:?},\"rz\":{:?},\"order\":{},\"tol\":{:e},\"mext\":\"{}\",\"mext_f64\":{:e},\"t_star\":{:.4}}}",
        T::NAME,
        su.l,
        su.rm,
        su.rz,
        su.order,
        su.tol,
        su.mext.re.sci(30),
        su.mext.re.to_f64(),
        su.t_star
    )
}

fn zs_go<T: Num>(a: &Args) {
    let su = zsetup::<T>(a);
    println!("{}", setup_line(&su));
    let (re, im) = (a.list("re"), a.list("im"));
    assert_eq!(re.len(), im.len(), "re and im lists differ in length");
    for (x, y) in re.iter().zip(im.iter()) {
        println!("{}", eval_line(a, &su, *x, *y));
    }
}

fn zserve_go<T: Num>(a: &Args) {
    let su = zsetup::<T>(a);
    println!("{}", setup_line(&su));
    std::io::stdout().flush().unwrap();
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut it = line.split_whitespace();
        let (Some(x), Some(y)) = (it.next(), it.next()) else { continue };
        let (x, y): (f64, f64) = (x.parse().unwrap(), y.parse().unwrap());
        println!("{}", eval_line(a, &su, x, y));
        std::io::stdout().flush().unwrap();
    }
}

pub fn zs(a: &Args) {
    match a.s("lane", "f64") {
        "f64" => zs_go::<f64>(a),
        "dd" => zs_go::<DD>(a),
        "qd" => zs_go::<multidouble::qd::QD>(a),
        x => panic!("lane {x}"),
    }
}

pub fn zserve(a: &Args) {
    match a.s("lane", "f64") {
        "f64" => zserve_go::<f64>(a),
        "dd" => zserve_go::<DD>(a),
        "qd" => zserve_go::<multidouble::qd::QD>(a),
        x => panic!("lane {x}"),
    }
}
