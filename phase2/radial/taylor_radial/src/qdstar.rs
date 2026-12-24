//! The k-pinned star in quad-double: its Newton iteration in the `Quad` lane on a layout at order 56, started from the
//! double-double solution, and its Taylor steps and Noether charge in `QD`. The model's constants (pi, lambda, mu) stay
//! the double-double values in every lane, so the two lanes solve the same equations.
use crate::bvp::{self, StarCfg, StarK};
use crate::family;
use crate::model;
use crate::mutate;
use crate::num::Num;
use crate::ser::*;
use crate::table::{StarStep, NS};
use crate::Args;
use multidouble::dd::DD;
use multidouble::qd::QD;
use multishoot::lane::QV;
use multishoot::multisolver::newton::{lowered, newton_with, reuse, Lower, NewtonOpts, NewtonReport, Scaling};
use multishoot::{Double, Equations, Fl, Quad, Shooting, Work};

pub fn qget(z: &[Vec<f64>], idx: usize) -> QD {
    QD::new(z[0][idx], z[1][idx], z[2][idx], z[3][idx])
}

fn qlane(x: QD) -> QV {
    QV::load(&[x.x[0]; 8], &[x.x[1]; 8], &[x.x[2]; 8], &[x.x[3]; 8])
}

/// `steps_layout` in quad-double at the layout's order: the Taylor steps of every segment at z (four parts), as series of
/// (P, u, m, Z) about each step's start
pub fn steps_layout_q<E: Equations<1>>(sh: &Shooting<E, 1>, z: &[Vec<f64>], g: &[QV]) -> Vec<StarStep<QD>> {
    let kt = sh.kt;
    assert!(kt <= KMAX, "order {kt} beyond the series' {KMAX}");
    let mut out: Vec<StarStep<QD>> = vec![];
    for b in 1..sh.k() {
        let pts = &sh.segs[b - 1];
        let src = sh.seg_source(b);
        let mut st: Vec<QD> = (0..E::NF).map(|f| qget(z, sh.off_node(src) + f * 8)).collect();
        for w2 in pts.windows(2) {
            let (x0, x1) = (w2[0], w2[1]);
            let mut w = Work::<QV, 1>::new(E::NF, E::NAUX, kt);
            for f in 0..E::NF {
                let s = st[f];
                w.c[f][0] = Fl::<QV, 1>::load_parts(&[s.x[0]; 8], &[s.x[1]; 8], &[s.x[2]; 8], &[s.x[3]; 8]);
            }
            sh.eq.taylor_coeffs::<QV>(x0, g, &mut w);
            let mut full = vec![[QD::ZERO; KMAX + 1]; E::NF];
            for f in 0..E::NF {
                for k in 0..=kt {
                    full[f][k] = w.c[f][k].get(0);
                }
            }
            let mut coef = [[QD::ZERO; KMAX + 1]; 4];
            for f in 0..4 {
                coef[f] = full[f];
            }
            let hh = QD::from_f64(x1) - QD::from_f64(x0);
            for f in 0..E::NF {
                let mut s = full[f][kt];
                for k in (0..kt).rev() {
                    s = s * hh + full[f][k];
                }
                st[f] = s;
            }
            out.push(StarStep { lo: x0.min(x1), hi: x0.max(x1), x0, coef });
        }
    }
    out.sort_by(|a, b| a.lo.partial_cmp(&b.lo).unwrap());
    out
}

/// (r, alpha, a) of a step's series about its center, with `n` coefficients of (m, Z)
fn bg_series_n<T: Num>(co: &[[T; KMAX + 1]; 4], b: f64, n: usize) -> (Ser<T>, Ser<T>, Ser<T>) {
    let r = Ser::var(T::from_f64(b));
    let m = Ser::from_slice(&co[2][..=n]);
    let z = Ser::from_slice(&co[3][..=n]);
    let rinv = recip(&r);
    let alpha = sqrt(&recip(&z));
    let bb = adds(&scl(&mul(&m, &rinv), -(T::one() + T::one())), T::one());
    let a = sqrt(&recip(&bb));
    (r, alpha, a)
}

/// `family::noether` over `order` coefficients in the lane T (at order NS in double-double it is that function's bits)
pub fn noether_n<T: Num>(steps: &[StarStep<T>], omega: T, rs: f64, pc: T, zc: T, order: usize) -> T {
    let four_pi_w = T::from_dd(model::pi_dd().mul_f(4.0)) * omega;
    let mut total = T::zero();
    for st in steps {
        let (r, alpha, a) = bg_series_n(&st.coef, st.x0, order);
        let p = Ser::from_slice(&st.coef[0][..=order]);
        let integrand = scl(&mul(&mul(&powi(&r, 2), &p), &mul(&a, &recip(&alpha))), four_pi_w);
        let t1 = T::from_f64(st.hi) - T::from_f64(st.x0);
        let t0 = T::from_f64(st.lo) - T::from_f64(st.x0);
        let (mut p1, mut p0) = (t1, t0);
        for k in 0..order {
            total = total + integrand.get(k) * (p1 - p0) / T::from_f64((k + 1) as f64);
            p1 = p1 * t1;
            p0 = p0 * t0;
        }
    }
    let rs3 = T::from_f64(rs) * T::from_f64(rs) * T::from_f64(rs);
    total + T::from_dd(model::pi_dd().mul_f(4.0)) / T::from_f64(3.0) * omega * pc * zc.sqrt() * rs3
}

fn series_at(steps: &[StarStep<QD>], field: usize, r: f64, order: usize) -> QD {
    let s = steps.iter().find(|s| s.lo <= r && r <= s.hi).expect("r inside the star's steps");
    let h = QD::from_f64(r) - QD::from_f64(s.x0);
    let mut v = s.coef[field][order];
    for k in (0..order).rev() {
        v = v * h + s.coef[field][k];
    }
    v
}

fn fnorm_str(rep: &NewtonReport) -> String {
    rep.fnorm.iter().map(|v| format!("{v:.2e}")).collect::<Vec<_>>().join(",")
}

fn same_bits(a: DD, b: DD) -> bool {
    a.hi.to_bits() == b.hi.to_bits() && a.lo.to_bits() == b.lo.to_bits()
}

/// `qdstar eps= omega= [order=56 ptol=1e-62 ntol=1e-56 iters=12 tail=80 jac=chord|lowered|full s3q=0 rs=1e-8]`: the star at omega in
/// the production double-double lane (order 30, tail 40) and in quad-double (order 56, tail 80), with M and the Noether
/// charge N of each
pub fn cmd_qdstar(a: &Args) {
    let eps = a.f("eps", 1.0);
    let omega_in = <DD as Num>::parse(a.s("omega", "0.9258"));
    let mut cfg = StarCfg::new(eps);
    cfg.dmax = a.f("dmax", 8.0);
    cfg.rs = a.f("rs", cfg.rs);
    let verbose = a.u("verbose", 0) > 0;

    let t0 = std::time::Instant::now();
    let sol = bvp::solve(&cfg, omega_in, verbose).expect("dd star");
    let info = sol.info();
    let t_dd = t0.elapsed().as_secs_f64();
    let n_dd = family::noether(&info.steps, info.omega, cfg.rs, info.pc, info.zc);
    let q0 = same_bits(n_dd, noether_n::<DD>(&info.steps, info.omega, cfg.rs, info.pc, info.zc, NS));

    let (order, ptol) = if mutate::on("qdtol") {
        (30, 1e-20)
    } else if mutate::on("qdorder30") {
        (30, 1e-32)
    } else {
        (a.u("order", 56), a.f("ptol", 1e-62))
    };
    let mut cfg2 = cfg.clone();
    cfg2.kt = order;
    cfg2.plan_tol = ptol;
    cfg2.tail = a.f("tail", 80.0);
    let t1 = std::time::Instant::now();
    let sol2 = bvp::solve_k_from_profile(&cfg2, &info.profile(), info.k, verbose).expect("dd star on the qd layout");
    let t_lay = t1.elapsed().as_secs_f64();
    let mut sh = sol2.sh;
    let nz = sh.len();
    let mut z: Vec<Vec<f64>> = vec![sol2.z[0].clone(), sol2.z[1].clone(), vec![0.0; nz], vec![0.0; nz]];
    if mutate::on("qdpi") {
        sh.eq.eps *= 1.0 + f64::EPSILON;
    }

    let opts = NewtonOpts {
        tol: a.f("ntol", 1e-56),
        max_iter: a.u("iters", 12),
        scaling: Scaling::Iterates { floor: 1e-250 },
        ..Default::default()
    };
    let jac = a.s("jac", "chord");
    let t2 = std::time::Instant::now();
    let rep = match jac {
        "chord" => {
            let fac = reuse(1000, |zz: &[&[f64]]| lowered::<Double, Shooting<StarK, 1>>(&sh, &zz[..2], Lower::Double, true));
            newton_with::<Quad, Shooting<StarK, 1>, _>(&sh, &mut z, &opts, fac)
        }
        "lowered" => multishoot::multisolver::newton::newton_lowered::<Quad, Shooting<StarK, 1>>(&sh, &mut z, &opts, Lower::Double),
        "full" => sh.newton::<Quad>(&mut z, &opts),
        other => panic!("jac={other}"),
    }
    .expect("quad newton");
    let t_newton = t2.elapsed().as_secs_f64();

    let k_q = qget(&z, sh.off_global());
    let om_q = (QD::ONE - k_q * k_q).sqrt();
    let (pc_q, zc_q, m_q) = (qget(&z, 0), qget(&z, 8), qget(&z, sh.off_right() + 8));
    let t3 = std::time::Instant::now();
    let g = [qlane(k_q)];
    let steps_q = steps_layout_q(&sh, &z, &g);
    let n_q = noether_n::<QD>(&steps_q, om_q, cfg.rs, pc_q, zc_q, sh.kt);
    let t_steps = t3.elapsed().as_secs_f64();

    let mut s3q = String::new();
    if a.u("s3q", 0) > 0 {
        use crate::star_ref::{shoot, solve_central, SolveCfg, StarPars};
        let p = StarPars::<QD> { w: om_q, eps: QD::from_f64(eps), lam: QD::from_f64(model::LAM), mu: model::mu::<QD>(), pi: model::pi::<QD>() };
        let r_norm = a.f("rnorm", 60.0);
        let scfg = SolveCfg { rs: cfg.rs, tol: a.f("stol", 1e-62), r_norm, r_class: a.f("rclass", r_norm + 30.0), verbose };
        let t4 = std::time::Instant::now();
        let (pc, zc, it) = solve_central::<QD>(&p, 1.0 - 0.02 * eps, &scfg);
        let run = shoot::<QD>(pc, zc, &p, cfg.rs, r_norm, false, scfg.tol, false);
        let m_shot = run.state_end[2];
        let m_bvp = series_at(&steps_q, 2, r_norm, sh.kt);
        let rel = |x: QD, y: QD| ((x - y) / x).abs().to_f64();
        s3q = format!(
            ",\"s3q\":{{\"rnorm\":{},\"stol\":{:e},\"secant_iters\":{},\"pc_shot\":\"{}\",\"zc_shot\":\"{}\",\"m_shot\":\"{}\",\"m_bvp\":\"{}\",\"rel_pc\":{:e},\"rel_zc\":{:e},\"rel_m\":{:e},\"wall_s\":{:.1}}}",
            r_norm,
            scfg.tol,
            it,
            pc.sci(60),
            zc.sci(60),
            m_shot.sci(60),
            m_bvp.sci(60),
            rel(pc, pc_q),
            rel(zc, zc_q),
            rel(m_shot, m_bvp),
            t4.elapsed().as_secs_f64()
        );
    }

    println!(
        "{{\"cmd\":\"qdstar\",\"eps\":{},\"omega_in\":\"{}\",\"k\":\"{}\",\"omega\":\"{}\",\"order\":{},\"ptol\":{:e},\"tail\":{},\"jac\":\"{}\",\"mutate\":\"{}\",\"q0\":{},\"dd\":{{\"M\":\"{}\",\"N\":\"{}\",\"pc\":\"{}\",\"zc\":\"{}\",\"nodes\":{},\"fnorm\":\"{:e}\",\"converged\":{},\"wall_s\":{:.1}}},\"qd\":{{\"M\":\"{}\",\"N\":\"{}\",\"pc\":\"{}\",\"zc\":\"{}\",\"nodes\":{},\"steps\":{},\"fnorm\":\"{}\",\"converged\":{},\"layout_s\":{:.1},\"newton_s\":{:.1},\"steps_s\":{:.1}}}{}}}",
        eps,
        omega_in.sci(32),
        k_q.sci(64),
        om_q.sci(64),
        sh.kt,
        ptol,
        cfg2.tail,
        jac,
        std::env::args().find(|s| s.starts_with("mutate=")).unwrap_or_default(),
        q0,
        info.mass.sci(32),
        n_dd.sci(32),
        info.pc.sci(32),
        info.zc.sci(32),
        info.nodes,
        info.fnorm.last().copied().unwrap_or(f64::NAN),
        info.converged,
        t_dd,
        m_q.sci(60),
        n_q.sci(60),
        pc_q.sci(60),
        zc_q.sci(60),
        sh.k(),
        steps_q.len(),
        fnorm_str(&rep),
        rep.converged,
        t_lay,
        t_newton,
        t_steps,
        s3q
    );
    if !q0 || !rep.converged || !info.converged {
        std::process::exit(2);
    }
}
