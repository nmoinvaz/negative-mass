//! Commands for the end of the phantom family: checkpoints, the range diagnostic of a star, re-solves from a
//! checkpoint and the tail condition's probe.
use crate::num::Num;
use crate::radial::Radial;
use crate::{bvp, ckpt, cont, family, Args};
use multidouble::dd::DD;
use multishoot::lane::DV;
use multishoot::Fl;

pub fn cfg_args(a: &Args, eps: f64) -> bvp::StarCfg {
    let mut cfg = bvp::StarCfg::new(eps);
    cfg.dmax = a.f("dmax", 8.0);
    cfg.tail = a.f("tail", 40.0);
    cfg.layout = a.u("layout", 0) as u8;
    cfg.tailbc = a.u("tailbc", 0) > 0;
    cfg.ext = a.u("ext", 0) > 0;
    cfg
}

/// the weak-field star at omega and the ladder in omega down to `omega_to`
pub fn ladder(a: &Args, cfg: &bvp::StarCfg) -> bvp::StarInfo {
    let omega0 = DD::from_f64(a.f("omega", 0.7603));
    let mut info = bvp::solve(cfg, omega0, false).unwrap().info();
    let omega_to = a.f("omega_to", 0.45);
    let dw = a.f("dw", 0.003);
    let mut wcur = omega0.to_f64();
    while (wcur - omega_to).abs() > 1e-12 {
        let wn = if (wcur - omega_to).abs() <= dw { omega_to } else { wcur - dw * (wcur - omega_to).signum() };
        let kt = (DD::ONE - DD::from_f64(wn) * DD::from_f64(wn)).sqrt();
        info = bvp::solve_k_from_profile(cfg, &info.profile(), kt, false).unwrap().info();
        wcur = wn;
    }
    info
}

fn star_at(a: &Args, cfg: &bvp::StarCfg, alpha: f64) -> Result<bvp::StarInfo, String> {
    let start = ladder(a, cfg);
    let mut got = None;
    let mut log = cont::StepLog::default();
    let mut on_row = |r: &cont::FamRow| got = Some(crate::clone_info(&r.info));
    cont::step_family(cfg, &start, &[alpha], 0.05, 0.25, false, &mut log, &mut on_row)?;
    got.ok_or_else(|| "no row".to_string())
}

fn load_or_star(a: &Args, cfg: &bvp::StarCfg) -> Result<bvp::StarInfo, String> {
    match a.s("restart", "") {
        "" => star_at(a, cfg, a.f("alpha", 1.5)),
        f => ckpt::load(f),
    }
}

fn nsum(i: &bvp::StarInfo, rs: f64) -> DD {
    family::noether(&i.steps, i.omega, rs, i.pc, i.zc)
}

/// K1: a star written as a checkpoint and read back is the same star, and it solves to the same bits
pub fn cmd_ckpt_check(a: &Args) {
    let cfg = cfg_args(a, a.f("eps", -1.0));
    let t0 = std::time::Instant::now();
    let info = load_or_star(a, &cfg).unwrap_or_else(|e| panic!("star: {e}"));
    let text = ckpt::write(&info);
    let back = ckpt::read(&text).unwrap_or_else(|e| panic!("read: {e}"));
    let diff = ckpt::diff(&info, &back);
    let rewrite_equal = ckpt::write(&back) == text;
    let next = info.alpha_c + DD::from_f64(a.f("dalpha", 0.05));
    let solve = |i: &bvp::StarInfo| bvp::solve_z(&cfg, &i.profile(), next, None, false).map(|s| s.info());
    let (s1, s2) = (solve(&info).unwrap_or_else(|e| panic!("solve: {e}")), solve(&back).unwrap_or_else(|e| panic!("solve: {e}")));
    let eq = |x: DD, y: DD| x.hi.to_bits() == y.hi.to_bits() && x.lo.to_bits() == y.lo.to_bits();
    let (n1, n2) = (nsum(&s1, cfg.rs), nsum(&s2, cfg.rs));
    let (we, ne, me) = (eq(s1.omega, s2.omega), eq(n1, n2), eq(s1.mass, s2.mass));
    let ok = diff.is_empty() && rewrite_equal && we && ne && me;
    println!(
        "{{\"cmd\":\"ckpt_check\",\"alpha_c\":{},\"next\":{},\"bytes\":{},\"steps\":{},\"diff\":{:?},\"rewrite_equal\":{},\"omega_equal\":{},\"N_equal\":{},\"M_equal\":{},\"omega\":\"{}\",\"ok\":{},\"t\":{:.1}}}",
        info.alpha_c.to_f64(),
        next.to_f64(),
        text.len(),
        info.steps.len(),
        diff,
        rewrite_equal,
        we,
        ne,
        me,
        s1.omega.sci(30),
        ok,
        t0.elapsed().as_secs_f64()
    );
    if !ok {
        std::process::exit(1);
    }
}

/// ln P at `r_end` from the profile: P itself while it is at least 1e-100, then ln P at that radius plus the integral of 2u
/// (Simpson, steps of at most 1/8), which still holds where P has left the range of f64
pub fn ln_p(prof: &bvp::Profile, r_end: f64) -> f64 {
    let mut anchor = (1.0f64, prof.state(1.0)[0].to_f64().ln());
    let mut r = 1.0;
    while r <= r_end {
        let p = prof.state(r)[0].to_f64();
        if p >= 1e-100 {
            anchor = (r, p.ln());
        } else if r > anchor.0 + 1.0 {
            break;
        }
        r += 0.125;
    }
    if r_end <= anchor.0 {
        return prof.state(r_end)[0].to_f64().ln();
    }
    let n = (((r_end - anchor.0) / 0.125).ceil() as usize).max(2).next_multiple_of(2);
    let h = (r_end - anchor.0) / n as f64;
    let g = |x: f64| 2.0 * prof.state(x)[1].to_f64();
    let mut s = g(anchor.0) + g(r_end);
    for i in 1..n {
        s += g(anchor.0 + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    anchor.1 + s * h / 3.0
}

fn scale_exp(p: f64) -> Option<i64> {
    if p > 0.0 {
        Some(-(p.log2().round() as i64))
    } else {
        None
    }
}

/// per node of the layout: the guess of P there as f64 and the row scale 2^e that `solve_z` would give it
fn layout_range(cfg: &bvp::StarCfg, prof: &bvp::Profile, layout: u8) -> String {
    let mut c = cfg.clone();
    c.layout = layout;
    let (nodes, _x, _cb) = bvp::layout_from_profile(&c, prof);
    let (mut zero, mut denorm, mut inf, mut lt250, mut lt292) = (0, 0, 0, 0, 0);
    for &x in &nodes {
        let p = prof.state(x)[0].to_f64().abs();
        if p == 0.0 {
            zero += 1;
        } else if p < f64::MIN_POSITIVE {
            denorm += 1;
        }
        if p < 1e-250 {
            lt250 += 1;
        }
        if p < 1e-292 {
            lt292 += 1;
        }
        if scale_exp(p).map(|e| e > 1023).unwrap_or(false) {
            inf += 1;
        }
    }
    let rt = *nodes.last().unwrap();
    let prt = prof.state(rt)[0].to_f64();
    format!(
        "{{\"layout\":{},\"nodes\":{},\"r_t\":{},\"lnP_rt\":{:.2},\"P_rt\":{:e},\"scale_exp_rt\":{},\"nodes_P_zero\":{},\"nodes_P_denormal\":{},\"nodes_scale_inf\":{},\"nodes_P_lt_1e-250\":{},\"nodes_P_lt_1e-292\":{}}}",
        layout,
        nodes.len(),
        rt,
        ln_p(prof, rt),
        prt,
        scale_exp(prt.abs()).map(|e| e.to_string()).unwrap_or("null".into()),
        zero,
        denorm,
        inf,
        lt250,
        lt292
    )
}

/// E0: where a star's P is held in the number range
pub fn cmd_diag(a: &Args) {
    let cfg = cfg_args(a, a.f("eps", -1.0));
    let info = ckpt::load(a.s("restart", "")).unwrap_or_else(|e| panic!("{e}"));
    let prof = info.profile();
    let (mut zero, mut denorm, mut lt250, mut lt292) = (0, 0, 0, 0);
    for st in &info.steps {
        let p = st.coef[0][0].hi.abs();
        if p == 0.0 {
            zero += 1;
        } else if p < f64::MIN_POSITIVE {
            denorm += 1;
        }
        if p < 1e-250 {
            lt250 += 1;
        }
        if p < 1e-292 {
            lt292 += 1;
        }
    }
    let rt = info.r_t;
    let u_rt = prof.state(rt)[1].to_f64();
    println!(
        "{{\"cmd\":\"diag\",\"file\":\"{}\",\"alpha_c\":{},\"k\":{:e},\"omega\":{},\"r_t\":{},\"steps\":{},\"steps_c0_zero\":{},\"steps_c0_denormal\":{},\"steps_c0_lt_1e-250\":{},\"steps_c0_lt_1e-292\":{},\"lnP_rt\":{:.2},\"kappa_loc_rt\":{:.5},\"u_rt\":{:.5},\"fnorm\":{:?}}}",
        a.s("restart", ""),
        info.alpha_c.to_f64(),
        info.k.to_f64(),
        info.omega.to_f64(),
        rt,
        info.steps.len(),
        zero,
        denorm,
        lt250,
        lt292,
        ln_p(&prof, rt),
        -u_rt - 1.0 / rt,
        u_rt,
        info.fnorm.last().copied().unwrap_or(f64::NAN)
    );
    for layout in [0u8, 1] {
        println!("{{\"cmd\":\"diag_layout\",\"file\":\"{}\",\"rule\":{}}}", a.s("restart", ""), layout_range(&cfg, &prof, layout));
    }
    if a.u("verbose", 0) > 0 {
        for (i, st) in info.steps.iter().enumerate() {
            let p = st.coef[0][0].hi;
            let uu = st.coef[1][0].hi;
            println!("{{\"cmd\":\"diag_step\",\"i\":{},\"x0\":{},\"P\":{:e},\"u\":{:.5},\"kappa_loc\":{:.5}}}", i, st.x0, p, uu, -uu - 1.0 / st.x0);
        }
    }
}

/// K2 and E3: re-solve a checkpoint's star at `alpha` (default its own), once for each tail in `tails`, each from the star before
pub fn cmd_resolve(a: &Args) {
    let mut cfg = cfg_args(a, a.f("eps", -1.0));
    let mut info = ckpt::load(a.s("restart", "")).unwrap_or_else(|e| panic!("{e}"));
    let alpha = DD::from_f64(a.f("alpha", info.alpha_c.to_f64()));
    let mut tails = a.list("tails");
    if tails.is_empty() {
        tails.push(cfg.tail);
    }
    for t in tails {
        cfg.tail = t;
        let t0 = std::time::Instant::now();
        match bvp::solve_z(&cfg, &info.profile(), alpha, None, false) {
            Ok(sz) => {
                let ni = sz.info();
                let n = nsum(&ni, cfg.rs);
                println!(
                    "{{\"cmd\":\"resolve\",\"tail\":{},\"alpha_c\":{},\"omega\":\"{}\",\"N\":\"{}\",\"M\":\"{}\",\"k\":{:e},\"r_t\":{:.3},\"nodes\":{},\"lnP_rt\":{:.2},\"converged\":{},\"fnorm\":{:?},\"t\":{:.1}}}",
                    t,
                    alpha.to_f64(),
                    ni.omega.sci(30),
                    n.sci(30),
                    ni.mass.sci(30),
                    ni.k.to_f64(),
                    ni.r_t,
                    ni.nodes,
                    ln_p(&ni.profile(), ni.r_t),
                    ni.converged,
                    ni.fnorm,
                    t0.elapsed().as_secs_f64()
                );
                if *ni.fnorm.last().unwrap() <= 1e-24 {
                    if let Some(out) = Some(a.s("out", "")).filter(|s| !s.is_empty()) {
                        if let Err(e) = ckpt::save(std::path::Path::new(&format!("{out}_{t}.ckpt")), &ni) {
                            println!("{{\"cmd\":\"ckpt_error\",\"err\":\"{e}\"}}");
                        }
                    }
                    info = ni;
                }
            }
            Err(e) => println!("{{\"cmd\":\"resolve_error\",\"tail\":{},\"err\":\"{}\",\"t\":{:.1}}}", t, e.chars().take(200).collect::<String>(), t0.elapsed().as_secs_f64()),
        }
    }
}

/// K3's probe: the crate's right condition u at r for the exterior mass m and omega, base or tailbc
pub fn cmd_tailu(a: &Args) {
    let m = DD::from_f64(a.f("m", -600.0));
    let om = DD::from_f64(a.f("omega", 0.9946));
    let r = a.f("r", 400.0);
    let k = (DD::ONE - om * om).sqrt();
    let f = DD::ONE - DD::from_f64(2.0) * m / DD::from_f64(r);
    let q = (k * k - DD::from_f64(2.0) * m / DD::from_f64(r)) / (f * f);
    let kappa0 = if a.u("tailbc", 1) > 0 { q.sqrt().to_f64() } else { 0.0 };
    let u = bvp::tail_u::<DV>(Fl::splat(k), Fl::splat(m), r, kappa0).get(0);
    println!("{{\"cmd\":\"tailu\",\"m\":{},\"omega\":{},\"r\":{},\"tailbc\":{},\"u\":\"{}\"}}", m.to_f64(), om.to_f64(), r, kappa0 > 0.0, u.sci(30));
}

fn rel(a: DD, b: DD) -> f64 {
    ((a - b) / a).to_f64().abs()
}

/// the star gate of 11.5: G1 the residual, G2 the star on a second layout, G3 D on the base grid from both stars
pub fn gate_star(cfg: &bvp::StarCfg, r: &cont::FamRow, thr: f64) -> (bool, String) {
    let fnorm = *r.info.fnorm.last().unwrap();
    let g1 = fnorm <= 1e-24;
    let mut cfg2 = cfg.clone();
    cfg2.tail = 60.0;
    cfg2.dmax = 6.0;
    let i2 = match bvp::solve_z(&cfg2, &r.info.profile(), r.info.alpha_c, None, false) {
        Ok(s) => s.info(),
        Err(e) => return (false, format!("{{\"cmd\":\"gate\",\"alpha_c\":{},\"pass\":false,\"G1\":{},\"error\":\"second layout: {}\"}}", r.alpha_c, g1, e.chars().take(120).collect::<String>())),
    };
    let fnorm2 = *i2.fnorm.last().unwrap();
    let mut w2 = i2.omega;
    if crate::mutate::on("gate_skew") {
        w2 = w2 * (DD::ONE + DD::from_f64(1e-18));
    }
    let n2 = nsum(&i2, cfg.rs);
    let (rw, rn, rm) = (rel(r.info.omega, w2), rel(r.n, n2), rel(r.info.mass, i2.mass));
    let g2 = fnorm2 <= 1e-24 && rw <= 1e-22 && rn <= 1e-22 && rm <= 1e-22;
    let grid = family::grid(0.2, thr, 24, 32);
    let vals = |c: &bvp::StarCfg, i: &bvp::StarInfo, rm: Option<f64>| -> Result<(Vec<(f64, f64)>, f64), String> {
        let mut st = crate::clone_info(i);
        st.converged = true;
        let prep = family::prepare(c, st, 0.0, 0.995 * thr)?;
        let mut rp = prep.radial::<DD>(30, 1.232595164407831e-30);
        if let Some(m) = rm {
            rp.r_m = m;
        }
        Ok((family::scan(&rp, &grid, 40.0).vals, rp.r_m))
    };
    let cmp = |a: &[(f64, f64)], b: &[(f64, f64)]| {
        let skew = if crate::mutate::on("gate_dskew") { 1.0 + 1e-6 } else { 1.0 };
        let sign_eq = a.iter().zip(b).all(|(x, y)| (x.1 < 0.0) == (y.1 < 0.0));
        let max_rel = a.iter().zip(b).map(|(x, y)| (x.1 - y.1 * skew).abs() / x.1.abs().max(y.1.abs())).fold(0.0, |m: f64, v| if v.is_nan() { f64::NAN } else { m.max(v) });
        (sign_eq, max_rel)
    };
    let d1 = vals(cfg, &r.info, None);
    let d2 = vals(&cfg2, &i2, None);
    let d2m = match &d1 {
        Ok((_, m1)) => vals(&cfg2, &i2, Some(*m1)),
        Err(e) => Err(e.clone()),
    };
    let mut dump = String::new();
    let (g3, ng, sign_eq, max_rel, own, err) = match (d1, d2, d2m) {
        (Ok((a, m1)), Ok((b, m2)), Ok((c, _))) => {
            let (sign_eq, max_rel) = cmp(&a, &c);
            let mut b = b;
            if crate::mutate::on("gate_dsign") {
                b[0].1 = -b[0].1;
            }
            let (own_sign, own_rel) = cmp(&a, &b);
            let g3 = own_sign && sign_eq && max_rel <= 1e-12;
            if !g3 {
                let col = |f: &dyn Fn(usize) -> f64| (0..a.len()).map(|i| format!("\"{:e}\"", f(i))).collect::<Vec<_>>().join(",");
                dump = format!(
                    "\n{{\"cmd\":\"gate_d\",\"alpha_c\":{},\"s2\":[{}],\"d1\":[{}],\"d2\":[{}]}}",
                    r.alpha_c,
                    col(&|i| a[i].0),
                    col(&|i| a[i].1),
                    col(&|i| c[i].1)
                );
            }
            (g3, a.len(), sign_eq, max_rel, format!("{{\"signs_equal\":{},\"max_rel\":{:e},\"r_m1\":{},\"r_m2\":{},\"r_m_common\":{}}}", own_sign, own_rel, m1, m2, m1), String::new())
        }
        (a, b, c) => (false, 0, false, f64::NAN, "null".to_string(), format!("{:?} {:?} {:?}", a.err(), b.err(), c.err())),
    };
    let pass = g1 && g2 && g3;
    (
        pass,
        format!(
            "{{\"cmd\":\"gate\",\"alpha_c\":{},\"pass\":{},\"G1\":{{\"fnorm\":{:e},\"pass\":{}}},\"G2\":{{\"fnorm2\":{:e},\"rel_omega\":{:e},\"rel_N\":{:e},\"rel_M\":{:e},\"r_t2\":{:.2},\"pass\":{}}},\"G3\":{{\"ngrid\":{},\"signs_equal\":{},\"max_rel\":{:e},\"pass\":{},\"own_rm\":{},\"err\":\"{}\"}}}}{}",
            r.alpha_c, pass, fnorm, g1, fnorm2, rw, rn, rm, i2.r_t, g2, ng, sign_eq, max_rel, g3, own, err.replace('"', "'"), dump
        ),
    )
}

/// G3's probe: D on the base grid from the checkpoint's star and from the star on a second layout (tail 60, dmax 6), each with its own
/// matching radius and with the other's
pub fn cmd_rmscan(a: &Args) {
    let info = ckpt::load(a.s("restart", "")).unwrap_or_else(|e| panic!("{e}"));
    let cfg1 = info.cfg.clone();
    let mut cfg2 = cfg1.clone();
    cfg2.tail = a.f("tail2", 60.0);
    cfg2.dmax = a.f("dmax2", 6.0);
    cfg2.cut_back = 0.0;
    let i2 = bvp::solve_z(&cfg2, &info.profile(), info.alpha_c, None, false).unwrap_or_else(|e| panic!("{e}")).info();
    let thr = (1.0 - info.omega.to_f64()).powi(2);
    let grid = family::grid(0.2, thr, 24, 32);
    let radial = |c: &bvp::StarCfg, i: &bvp::StarInfo| -> Radial<DD> {
        let mut st = crate::clone_info(i);
        st.converged = true;
        family::prepare(c, st, 0.0, 0.995 * thr).unwrap_or_else(|e| panic!("{e}")).radial::<DD>(30, 1.232595164407831e-30)
    };
    let scan = |rp: &Radial<DD>| -> Vec<f64> { family::scan(rp, &grid, 40.0).vals.iter().map(|v| v.1).collect() };
    let (mut r1, mut r2) = (radial(&cfg1, &info), radial(&cfg2, &i2));
    let (m1, m2) = (r1.r_m, r2.r_m);
    let (d1, d2) = (scan(&r1), scan(&r2));
    r1.r_m = m2;
    let d1_at_m2 = scan(&r1);
    r2.r_m = m1;
    let d2_at_m1 = scan(&r2);
    let worst = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(p, q)| (p - q).abs() / p.abs().max(q.abs())).fold(0.0, |a: f64, b| if b.is_nan() { f64::NAN } else { a.max(b) });
    let signs = |x: &[f64], y: &[f64]| x.iter().zip(y).all(|(p, q)| (*p < 0.0) == (*q < 0.0));
    println!(
        "{{\"cmd\":\"rmscan\",\"alpha_c\":{},\"r_m1\":{},\"r_m2\":{},\"d\":[{:e},{:e},{:e},{:e}],\"n\":{},\"signs_equal\":{},\"own_rm\":{:e},\"star1_at_rm2_vs_star2\":{:e},\"star2_at_rm1_vs_star1\":{:e}}}",
        info.alpha_c.to_f64(),
        m1,
        m2,
        d1[28],
        d2[28],
        d1_at_m2[28],
        d2_at_m1[28],
        grid.len(),
        signs(&d1, &d2),
        worst(&d1, &d2),
        worst(&d1_at_m2, &d2),
        worst(&d2_at_m1, &d1)
    );
}
