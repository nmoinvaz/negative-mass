//! offgrid: the verdict of one (F_inf, C) of notes/warp/conical_global.md section 3 on the precision-generic walker of
//! `hp.rs` (double-, quad- and octo-double), for start radii up to 819200 (issue #183, notes/warp/conical_offgrid.md).
//!
//! Differences from `scan.rs` (#167):
//! - the walker is `hp_walk` with the step variable s = (x - x0)/l (l a power of two), so the coefficients do not
//!   underflow at eta = 1e6, and with the singularity locator of `walk.rs` (`HpCfg::rstop`);
//! - the start state is the series of `tables_hp.rs` (coefficients as exact sums of 8 f64 parts, `SERIES_HP`) evaluated in
//!   the lane's precision at the first radius L = 200 * 4^k, k = 0..6, whose residual |N| / sum|terms| is at most 1e-20;
//! - the kind of a singularity, the floor test and the matching at eta = -200 are `scan.rs`'s, applied to the lane's
//!   state rounded to double-double.
use crate::hp::{hi, hp_walk, lane_rat, sc_of, Cp, EvalS, HpCfg, HpOut, HpSing, PolyQ, Stop, W};
use crate::model::{conical_poly, Mutation};
use crate::scan::{conical_kind, fit_c_fixed, fit_minus};
use crate::tables_hp::{LN_L, SERIES_HP};
use crate::walk::{fit_radius_w, Est, LocStats};
use multishoot::implicit::{Coefficients, Jets, Mono, Stop as WStop, WalkOpts, Walker};
use multishoot::multidouble::precision::Precision;
use multishoot::multidouble::simd::Native;
use multishoot::{Fl, DD};

type Sc<P> = <P as Precision<Native>>::Scalar;

/// the start radii: the smallest with residual <= 1e-20 is the start
pub const LS: [f64; 7] = [200.0, 800.0, 3200.0, 12800.0, 51200.0, 204800.0, 819200.0];
pub const ETA_MIN: f64 = 1e-6;
pub const LEND: f64 = 200.0;

pub fn div_s<P: Precision<Native>>(a: Sc<P>, b: Sc<P>) -> Sc<P> {
    let r = Fl([P::splat(a)]) / Fl([P::splat(b)]);
    P::field_get(&r, 0)
}

fn powers<P: Precision<Native>>(x: Sc<P>, n: usize) -> Vec<Sc<P>> {
    let mut v = vec![P::ONE];
    for i in 0..n {
        let t = v[i] * x;
        v.push(t);
    }
    v
}

/// (F, F', F'') of the series with logarithms at +L = LS[lk], from (F_inf, C), in the lane's precision.
/// F = F_inf + sum a_(n,j) nu^n T^j, T = ln L, nu = 1/L; G = F, p = theta G, q = theta^2 G, F' = p nu, F'' = (q - p) nu^2.
pub fn series_state<P: Precision<Native>>(fi: f64, c: f64, lk: usize, m: &Mutation) -> [Sc<P>; 3] {
    let fi_s = P::new(&[fi]);
    let c_s = P::new(&[c]);
    let mx = SERIES_HP.iter().flat_map(|t| t.mons.iter().map(|x| x.0 as usize)).max().unwrap();
    let ml = SERIES_HP.iter().flat_map(|t| t.mons.iter().map(|x| x.1 as usize)).max().unwrap();
    let ms = SERIES_HP.iter().map(|t| t.s as usize).max().unwrap();
    let nm = SERIES_HP.iter().map(|t| t.n as usize).max().unwrap();
    let jm = SERIES_HP.iter().map(|t| t.j as usize).max().unwrap();
    let (fp, cp) = (powers::<P>(fi_s, mx), powers::<P>(c_s, ml));
    let ip = powers::<P>(div_s::<P>(P::ONE, fi_s), ms);
    let nu = div_s::<P>(P::ONE, P::new(&[LS[lk]]));
    let tl = P::new(&LN_L[lk][..P::PARTS]);
    let (nup, tp) = (powers::<P>(nu, nm), powers::<P>(tl, jm));
    let tj = |e: i32| if e < 0 { P::ZERO } else { tp[e as usize] };
    let k = |x: f64| P::new(&[x]);
    let (mut g, mut p, mut q) = (fi_s, P::ZERO, P::ZERO);
    for t in SERIES_HP.iter() {
        let mut a = P::ZERO;
        for &(mm, l, co) in t.mons {
            a = a + P::new(&co[..P::PARTS]) * fp[mm as usize] * cp[l as usize];
        }
        a = a * ip[t.s as usize];
        if m.series_coeff && t.n == 4 && t.j == 1 {
            a = a * k(1.01);
        }
        let (n, j) = (t.n as f64, t.j as f64);
        let jj = t.j as i32;
        let nun = nup[t.n as usize];
        let kg = nun * tj(jj);
        let kp = nun * (k(-n) * tj(jj) + k(j) * tj(jj - 1));
        let kq = nun * (k(n * n) * tj(jj) - k(2.0 * n * j) * tj(jj - 1) + k(j * (j - 1.0)) * tj(jj - 2));
        g = g + a * kg;
        p = p + a * kp;
        q = q + a * kq;
    }
    [g, p * nu, (q - p) * nu * nu]
}

/// |N| / sum |terms| of a state at x
pub fn resid_of<P: Precision<Native>>(ev: &EvalS<P>, s: &[Sc<P>; 3], x: f64) -> f64 {
    let (v, sm, _) = ev.eval(s, P::new(&[x]));
    if hi::<P>(sm) == 0.0 {
        0.0
    } else {
        let a = if hi::<P>(v) < 0.0 { -v } else { v };
        hi::<P>(a) / hi::<P>(sm)
    }
}

#[derive(Clone, Debug)]
pub struct OgOpts {
    pub cfg: HpCfg,
    /// extra start radii above the first one that passes (the second start of the start-spread check)
    pub lk_extra: usize,
    /// the residual bar of the start rule (control `start-bar`: 1e-8)
    pub resid_bar: f64,
    /// the walk continues below the floor to this eta (`--mutate=deep=E`); None: the walk of #183
    pub deep: Option<f64>,
    /// a planted equation in place of the conical one: (name, x*, x0), `--mutate=plant=NAME:XSTAR:X0`
    pub plant: Option<(String, f64, f64)>,
    /// control `plant-shift`: the planted state is built for x* (1 + 1e-3)
    pub plant_shift: bool,
    /// `xlane=B`: after the walk to a power of two x_m in (2B, 4B], the walk goes on in X = 2^M (x - B) (B rounded to 50 bits)
    pub xlane: Option<f64>,
}

impl OgOpts {
    pub fn new(parts: usize) -> Self {
        let (kt, tol) = match parts {
            2 => (30usize, 1e-32f64),
            4 => (60, 1e-64),
            _ => (120, 1e-124),
        };
        let mut cfg = HpCfg::new(kt, tol);
        cfg.rstop = Some(1e-12);
        cfg.tiny = 1e-15;
        // the 1/k fit of the locator: the last 10 of 30 orders (double-double), the last 33 of 60 (quad-double and above)
        cfg.fit_window = if parts == 2 { 10 } else { 33 };
        cfg.project = false;
        OgOpts { cfg, lk_extra: 0, resid_bar: 1e-20, deep: None, plant: None, plant_shift: false, xlane: None }
    }
}

#[derive(Clone, Debug)]
pub struct VerdictP {
    pub fi: f64,
    pub c: f64,
    /// SINGULAR, FLOOR, THROUGH, NOSTART, STEPLIMIT, NONFINITE, TINYSTEP
    pub class: String,
    pub kind: String,
    pub xstar: Option<f64>,
    pub bar: Option<f64>,
    pub est: Option<Est>,
    pub l: f64,
    pub resid: f64,
    /// the residuals at LS[0..=chosen index]
    pub resids: Vec<f64>,
    pub x_last: f64,
    pub s_last: [DD; 3],
    /// the state at eta = 200 (when the start is above it)
    pub s200: Option<[DD; 3]>,
    /// F, F', F'' at eta = 1e-2, 1e-4, 1e-6 (FLOOR and THROUGH)
    pub floor: Vec<[DD; 3]>,
    pub through: Option<(f64, f64, f64)>,
    pub global: bool,
    pub steps: usize,
    pub n_rel_max: f64,
    pub alpha_pred: Option<f64>,
    /// TINYSTEP only: the last steps (x, h, median radius of F'', sign changes of the last ten ratios) and the reading
    /// "shrinking" (h and the radius fall by a factor >= 1.05 at each of the last 5 steps: the walk closes on a singularity)
    /// or "stalled" (they do not)
    pub tiny: Vec<(f64, f64, f64, usize)>,
    pub tiny_kind: String,
    /// the locator's counts of the walk that ended the verdict (`locate_lib`; zero otherwise)
    pub loc: LocStats,
    /// the extra JSON of a walk below the floor or of a planted walk (None: the output of #183, byte for byte)
    pub deep: Option<String>,
}

fn dd3<P: Precision<Native>>(s: &[Sc<P>; 3]) -> [DD; 3] {
    [P::to_dd(s[0]), P::to_dd(s[1]), P::to_dd(s[2])]
}

fn stop_name(s: &Stop) -> &'static str {
    match s {
        Stop::End => "END",
        Stop::NonFinite => "NONFINITE",
        Stop::TinyStep => "TINYSTEP",
        Stop::StepLimit => "STEPLIMIT",
        Stop::Singular => "SINGULAR",
    }
}

/// the first index k with residual <= the bar at L = LS[k] (and the residuals up to it)
pub fn pick_start<P: Precision<Native>>(fi: f64, c: f64, m: &Mutation, o: &OgOpts, ev: &EvalS<P>) -> (Option<usize>, Vec<f64>) {
    let mut resids = Vec::new();
    for (lk, &l) in LS.iter().enumerate() {
        let s = series_state::<P>(fi, c, lk, m);
        let r = resid_of::<P>(ev, &s, l);
        resids.push(r);
        if r <= o.resid_bar && r.is_finite() {
            return (Some(lk), resids);
        }
    }
    (None, resids)
}

/// the label compared by a bisection
pub fn label(v: &VerdictP) -> String {
    match v.class.as_str() {
        "SINGULAR" => format!("S:{}", v.kind),
        "FLOOR" => format!("FLOOR:{}", v.kind),
        c => c.to_string(),
    }
}

/// the walk from the chosen start to x1 (no checkpoints): the state in parts, the steps and how it stopped
pub fn walk_to<P: Precision<Native>>(fi: f64, c: f64, x1: f64, m: &Mutation, o: &OgOpts) -> Option<(f64, HpOut<P>)> {
    let poly = PolyQ::conical(m);
    let ev = EvalS::<P>::new(&poly);
    let (pick, _) = pick_start::<P>(fi, c, m, o, &ev);
    let lk = pick? + o.lk_extra;
    if lk >= LS.len() {
        return None;
    }
    let s0 = series_state::<P>(fi, c, lk, m);
    Some((LS[lk], hp_walk::<P>(&poly, s0, LS[lk], x1, &[], &o.cfg, false)))
}

/// "shrinking" if h and the radius fall by a factor >= 1.05 at each of the last five steps, else "stalled"
pub fn tiny_reading(r: &[(f64, f64, f64, usize)]) -> String {
    if r.len() < 6 {
        return "stalled".into();
    }
    let t = &r[r.len() - 6..];
    let shrink = t.windows(2).all(|w| w[0].1 >= 1.05 * w[1].1 && w[0].2 >= 1.05 * w[1].2);
    if shrink { "shrinking".into() } else { "stalled".into() }
}

/// the verdict of the inward walk for (F_inf, C), in precision P
pub fn verdict_p<P: Precision<Native>>(fi: f64, c: f64, m: &Mutation, o: &OgOpts) -> VerdictP {
    if o.plant.is_some() {
        return verdict_plant::<P>(fi, c, o);
    }
    if o.xlane.is_some() {
        return verdict_xlane::<P>(fi, c, m, o);
    }
    if o.deep.is_some() {
        return verdict_deep::<P>(fi, c, m, o);
    }
    let poly = PolyQ::conical(m);
    let ev = EvalS::<P>::new(&poly);
    let pn = conical_poly(m);
    let mut v = VerdictP {
        fi,
        c,
        class: String::new(),
        kind: String::new(),
        xstar: None,
        bar: None,
        est: None,
        l: 0.0,
        resid: f64::NAN,
        resids: Vec::new(),
        x_last: 0.0,
        s_last: [DD::ZERO; 3],
        s200: None,
        floor: Vec::new(),
        through: None,
        global: false,
        steps: 0,
        n_rel_max: 0.0,
        alpha_pred: None,
        tiny: Vec::new(),
        tiny_kind: String::new(),
        loc: LocStats::default(),
        deep: None,
    };
    // the start rule: the first radius whose residual is within the bar
    let (pick, resids) = pick_start::<P>(fi, c, m, o, &ev);
    v.resids = resids;
    let lk = match pick {
        Some(k) if k + o.lk_extra < LS.len() => k + o.lk_extra,
        _ => {
            v.class = "NOSTART".into();
            v.l = *LS.last().unwrap();
            return v;
        }
    };
    let s0 = series_state::<P>(fi, c, lk, m);
    let l0 = LS[lk];
    v.l = l0;
    v.resid = resid_of::<P>(&ev, &s0, l0);
    v.x_last = l0;
    v.s_last = dd3::<P>(&s0);
    let mut cps: Vec<f64> = Vec::new();
    if l0 > LEND {
        cps.push(LEND);
    }
    cps.extend([1e-2, 1e-4]);
    let out: HpOut<P> = hp_walk::<P>(&poly, s0, l0, ETA_MIN, &cps, &o.cfg, false);
    v.steps = out.steps;
    v.loc = out.loc.clone();
    v.n_rel_max = out.n_rel_max;
    for cp in &out.cps {
        if cp.x == LEND {
            v.s200 = Some(dd3::<P>(&cp.s));
        } else {
            v.floor.push(dd3::<P>(&cp.s));
        }
    }
    match out.stop {
        Stop::Singular => {
            let sg = out.sing.as_ref().unwrap();
            v.class = "SINGULAR".into();
            v.xstar = Some(sg.xstar);
            v.bar = Some(sg.bar);
            v.est = Some(sg.est);
            v.x_last = sg.x_last;
            v.s_last = sg.s_last;
            v.kind = conical_kind(&pn, &sg.s_last, sg.x_last, fi, Some(&sg.est));
            if v.kind == "F->0" {
                v.alpha_pred = Some(2.0 / (sg.xstar * sg.xstar + 4.0));
            }
        }
        Stop::End => {
            let se = dd3::<P>(&out.s_end);
            v.floor.push(se);
            v.x_last = ETA_MIN;
            v.s_last = se;
            let bounded = v.floor[2][1].hi.abs() <= 2.0 * v.floor[0][1].hi.abs();
            v.class = "FLOOR".into();
            v.kind = if bounded { "bounded".into() } else { "log".into() };
            if bounded {
                let o2: HpOut<P> = hp_walk::<P>(&poly, out.s_end, ETA_MIN, -LEND, &[], &o.cfg, false);
                v.steps += o2.steps;
                v.loc = o2.loc.clone();
                match o2.stop {
                    Stop::End => {
                        let sm = dd3::<P>(&o2.s_end);
                        let cd = DD::from_f64(c);
                        match fit_minus(&sm, fi, cd, m) {
                            Some((fim, cm)) => {
                                let (_, mism) = fit_c_fixed(&sm, fi, cm, m);
                                v.global = (fim.hi - fi).abs() <= 1e-10 && mism <= 1e-10;
                                v.through = Some((fim.hi, cm.hi, mism));
                            }
                            None => v.through = Some((f64::NAN, f64::NAN, f64::NAN)),
                        }
                        v.class = "THROUGH".into();
                    }
                    Stop::Singular => {
                        let sg = o2.sing.as_ref().unwrap();
                        v.class = "SINGULAR".into();
                        v.xstar = Some(sg.xstar);
                        v.bar = Some(sg.bar);
                        v.est = Some(sg.est);
                        v.x_last = sg.x_last;
                        v.s_last = sg.s_last;
                        v.kind = conical_kind(&pn, &sg.s_last, sg.x_last, fi, Some(&sg.est));
                    }
                    other => v.class = stop_name(&other).into(),
                }
            }
        }
        other => {
            v.class = stop_name(&other).into();
            v.x_last = out.x_end;
            v.s_last = dd3::<P>(&out.s_end);
            if other == Stop::TinyStep {
                v.tiny = out.recent.clone();
                v.tiny_kind = tiny_reading(&v.tiny);
            }
        }
    }
    let _ = sc_of::<P>;
    v
}

/// the deliberate errors of the controls (Rust side); false if the name is not one of them
pub fn apply_mutation(name: &str, m: &mut Mutation, o: &mut OgOpts) -> bool {
    if let Some((k, v)) = name.split_once('=') {
        return apply_option(k, v, o);
    }
    match name {
        "plant-shift" => o.plant_shift = true,
        "eq-coeff" => m.eq_coeff = true,
        "series-coeff" => m.series_coeff = true,
        "locator-side" => o.cfg.flip_side = true,
        "recip-dd" => o.cfg.recip_dd = true,
        "start-bar" => o.resid_bar = 1e-8,
        "n-drift" => o.cfg.skip = Some(3),
        "halving" => {
            o.cfg.kt = 14;
            o.cfg.tol = 1e-12;
        }
        "halving-coarse" => {
            o.cfg.kt = 8;
            o.cfg.tol = 1e-6;
        }
        _ => return false,
    }
    true
}

/// options below the floor, given as `--mutate=KEY=VALUE` (the binary of #183 passes every `--mutate=` name here): `deep=E` walks to eta = E
/// with the locator's bound the absolute 1e-6 E and the tiny-step guard 1e-6 E (h < 1e-12 E below 1e-6); `deep-rstop=R`, `deep-tiny=T` change them;
/// `plant=NAME:XSTAR:X0` walks a planted equation (cube, sqrt, logend) from X0 in place of the conical one
fn apply_option(k: &str, v: &str, o: &mut OgOpts) -> bool {
    let f = |s: &str| s.parse::<f64>().ok();
    match k {
        "deep" => match f(v) {
            Some(e) => {
                o.deep = Some(e);
                o.cfg.rstop = Some(1e-6 * e);
                o.cfg.rstop_rel = false;
                o.cfg.tiny = 1e-6 * e;
                true
            }
            None => false,
        },
        "deep-rstop" => match f(v) {
            Some(r) => {
                o.cfg.rstop = Some(r);
                o.cfg.rstop_rel = false;
                true
            }
            None => false,
        },
        "xlane" => match f(v) {
            Some(b) => {
                o.xlane = Some(b);
                true
            }
            None => false,
        },
        "deep-tiny" => match f(v) {
            Some(t) => {
                o.cfg.tiny = t;
                true
            }
            None => false,
        },
        "plant" => {
            let t: Vec<&str> = v.split(':').collect();
            match (t.len() == 3, t.first(), f(t.get(1).copied().unwrap_or("")), f(t.get(2).copied().unwrap_or(""))) {
                (true, Some(n), Some(xs), Some(x0)) if ["cube", "sqrt", "logend", "pair"].contains(n) => {
                    o.plant = Some((n.to_string(), xs, x0));
                    true
                }
                _ => false,
            }
        }
        _ => false,
    }
}

fn plain_kind(est: &Est, s: &[DD; 3]) -> String {
    let a = est.alpha();
    let t = (est.r * s[1].hi / s[0].hi).abs();
    if a > 0.0 && (t - a).abs() <= 0.1 * a {
        "F->0".into()
    } else if a < 0.0 && (t - a.abs()).abs() <= 0.1 * a.abs() {
        "F->inf".into()
    } else {
        "other".into()
    }
}

fn sqrt_s<P: Precision<Native>>(a: Sc<P>) -> Sc<P> {
    let mut y = P::new(&[hi::<P>(a).sqrt()]);
    let half = P::new(&[0.5]);
    for _ in 0..4 {
        y = (y + div_s::<P>(a, y)) * half;
    }
    y
}

/// the decades below the floor where the state is recorded: 1e-2, 1e-4, 1e-6, 1e-7, ... down to above `e`
fn deep_cps(l0: f64, e: f64) -> Vec<f64> {
    let mut v = Vec::new();
    if l0 > LEND {
        v.push(LEND);
    }
    v.extend([1e-2, 1e-4]);
    let mut k = 6;
    loop {
        let c: f64 = format!("1e-{k}").parse().unwrap();
        if c <= e * 1.0000001 {
            break;
        }
        v.push(c);
        k += 1;
    }
    v
}

fn blank_verdict(fi: f64, c: f64) -> VerdictP {
    VerdictP {
        fi,
        c,
        class: String::new(),
        kind: String::new(),
        xstar: None,
        bar: None,
        est: None,
        l: 0.0,
        resid: f64::NAN,
        resids: Vec::new(),
        x_last: 0.0,
        s_last: [DD::ZERO; 3],
        s200: None,
        floor: Vec::new(),
        through: None,
        global: false,
        steps: 0,
        n_rel_max: 0.0,
        alpha_pred: None,
        tiny: Vec::new(),
        tiny_kind: String::new(),
        loc: LocStats::default(),
        deep: None,
    }
}

/// the rows of a deep or planted walk: the x of each recorded state (its state is the same index of `floor`), the end
fn deep_extra(cpx: &[f64], x_end: f64, stop: &str, p_end: &str) -> String {
    let xs: Vec<String> = cpx.iter().map(|x| format!("{x:e}")).collect();
    format!("{{\"cpx\": [{}], \"x_end\": {:e}, \"stop\": \"{}\"{}}}", xs.join(", "), x_end, stop, p_end)
}

/// `verdict_p` for a walk below the floor: the start, the equation and the series are #183's; the walk goes on to eta = e
/// through checkpoints at each decade; the locator's bound and the tiny-step guard are the options of `deep=E`
fn verdict_deep<P: Precision<Native>>(fi: f64, c: f64, m: &Mutation, o: &OgOpts) -> VerdictP {
    let e = o.deep.unwrap();
    let poly = PolyQ::conical(m);
    let ev = EvalS::<P>::new(&poly);
    let pn = conical_poly(m);
    let mut v = blank_verdict(fi, c);
    let (pick, resids) = pick_start::<P>(fi, c, m, o, &ev);
    v.resids = resids;
    let lk = match pick {
        Some(k) if k + o.lk_extra < LS.len() => k + o.lk_extra,
        _ => {
            v.class = "NOSTART".into();
            v.l = *LS.last().unwrap();
            return v;
        }
    };
    let s0 = series_state::<P>(fi, c, lk, m);
    let l0 = LS[lk];
    v.l = l0;
    v.resid = resid_of::<P>(&ev, &s0, l0);
    v.x_last = l0;
    v.s_last = dd3::<P>(&s0);
    let cps = deep_cps(l0, e);
    let out: HpOut<P> = hp_walk::<P>(&poly, s0, l0, e, &cps, &o.cfg, false);
    v.steps = out.steps;
    v.loc = out.loc.clone();
    v.n_rel_max = out.n_rel_max;
    let mut cpx = Vec::new();
    for cp in &out.cps {
        if cp.x == LEND {
            v.s200 = Some(dd3::<P>(&cp.s));
        } else {
            v.floor.push(dd3::<P>(&cp.s));
            cpx.push(cp.x);
        }
    }
    let stop = format!("{:?}", out.stop);
    match out.stop {
        Stop::Singular => {
            let sg = out.sing.as_ref().unwrap();
            v.class = "SINGULAR".into();
            v.xstar = Some(sg.xstar);
            v.bar = Some(sg.bar);
            v.est = Some(sg.est);
            v.x_last = sg.x_last;
            v.s_last = sg.s_last;
            v.kind = conical_kind(&pn, &sg.s_last, sg.x_last, fi, Some(&sg.est));
            if v.kind == "F->0" {
                v.alpha_pred = Some(2.0 / (sg.xstar * sg.xstar + 4.0));
            }
        }
        Stop::End => {
            let se = dd3::<P>(&out.s_end);
            v.floor.push(se);
            cpx.push(e);
            v.x_last = e;
            v.s_last = se;
            v.class = "FLOOR".into();
            v.kind = "deep".into();
        }
        other => {
            v.class = stop_name(&other).into();
            v.x_last = out.x_end;
            v.s_last = dd3::<P>(&out.s_end);
            if other == Stop::TinyStep {
                v.tiny = out.recent.clone();
                v.tiny_kind = tiny_reading(&v.tiny);
            }
        }
    }
    v.deep = Some(deep_extra(&cpx, out.x_end, &stop, ""));
    v
}

/// a planted walk in the same walker and locator: the exact state at x0 in the lane's precision, walked to eta = e
fn verdict_plant<P: Precision<Native>>(fi: f64, c: f64, o: &OgOpts) -> VerdictP {
    let (name, xs0, x0) = o.plant.clone().unwrap();
    let xs = if o.plant_shift { xs0 * (1.0 + 1e-3) } else { xs0 };
    let e = o.deep.unwrap_or(1e-12);
    let k = |x: f64| P::new(&[x]);
    let d = k(x0) - k(xs);
    let (poly, s0): (PolyQ, [Sc<P>; 3]) = match name.as_str() {
        "cube" => {
            let f = div_s::<P>(P::ONE, d);
            (PolyQ::new(&[(0, 0, 1, 0, 1, 1), (3, 0, 0, 0, -2, 1)]), [f, -(f * f), k(2.0) * f * f * f])
        }
        "sqrt" => {
            let kk = div_s::<P>(k(17.0), k(10.0));
            let f = sqrt_s::<P>(kk * d);
            let f1 = div_s::<P>(kk, f * k(2.0));
            (PolyQ::new(&[(1, 0, 1, 0, 1, 1), (0, 2, 0, 0, 1, 1)]), [f, f1, -div_s::<P>(f1 * f1, f)])
        }
        "pair" => {
            // F = 1/((x - a)^2 + delta^2), delta = 1e-7: F'' = 6 F^2 - 8 delta^2 F^3 (xs = a)
            let d2 = div_s::<P>(k(1.0), k(1e14));
            let f = div_s::<P>(P::ONE, d * d + d2);
            let f2 = k(6.0) * f * f - k(8.0) * d2 * f * f * f;
            (PolyQ::new(&[(0, 0, 1, 0, 1, 1), (2, 0, 0, 0, -6, 1), (3, 0, 0, 0, 8, 100_000_000_000_000)]), [f, -(k(2.0) * d * f * f), f2])
        }
        _ => {
            let (a, b) = (div_s::<P>(k(1.0), k(3.0)), div_s::<P>(k(7.0), k(10.0)));
            assert!(x0 == 1.0, "plant logend starts at x0 = 1");
            (PolyQ::new(&[(0, 0, 1, 1, 1, 1), (0, 1, 0, 0, 1, 1)]), [a, b, -b])
        }
    };
    let mut v = blank_verdict(fi, c);
    v.l = x0;
    v.x_last = x0;
    v.s_last = dd3::<P>(&s0);
    let cps = if name == "pair" { Vec::new() } else { deep_cps(x0.clamp(1.0, LEND), e).into_iter().filter(|&c| c < x0).collect::<Vec<_>>() };
    let (out, xo): (HpOut<P>, Option<XOut<P>>) = match o.xlane {
        Some(b) => {
            let x = xlane_walk::<P>(&poly, s0, x0, b, e, &cps, &o.cfg);
            (HpOut { cps: x.out.cps.clone(), trace: Vec::new(), stop: x.out.stop.clone(), x_end: x.out.x_end, s_end: x.out.s_end, steps: x.out.steps, n_rel_max: 0.0, n_rel_pre_max: 0.0, sing: x.out.sing.clone(), recent: Vec::new(), loc: LocStats::default() }, Some(x))
        }
        None => (hp_walk::<P>(&poly, s0, x0, e, &cps, &o.cfg, false), None),
    };
    v.steps = out.steps;
    let mut cpx = Vec::new();
    for cp in &out.cps {
        v.floor.push(dd3::<P>(&cp.s));
        cpx.push(cp.x);
    }
    let stop = format!("{:?}", out.stop);
    match out.stop {
        Stop::Singular => {
            let sg = out.sing.as_ref().unwrap();
            v.class = "SINGULAR".into();
            v.xstar = Some(sg.xstar);
            v.bar = Some(sg.bar);
            v.est = Some(sg.est);
            v.x_last = sg.x_last;
            v.s_last = sg.s_last;
            v.kind = plain_kind(&sg.est, &sg.s_last);
        }
        Stop::End => {
            let se = dd3::<P>(&out.s_end);
            v.floor.push(se);
            cpx.push(e);
            v.x_last = e;
            v.s_last = se;
            v.class = "FLOOR".into();
            v.kind = "deep".into();
        }
        other => {
            v.class = stop_name(&other).into();
            v.x_last = out.x_end;
            v.s_last = dd3::<P>(&out.s_end);
        }
    }
    let xl = match (&xo, o.xlane) {
        (Some(x), Some(b)) => xlane_extra(b, x),
        _ => String::new(),
    };
    v.deep = Some(deep_extra(&cpx, out.x_end, &stop, &format!(", \"plant\": \"{}\", \"xstar_true\": {:e}{}", name, xs0, xl)));
    v
}

/// `xlane`: the polynomial coefficients of N in the coordinate X = 2^M (x - b), b a lane scalar and M an integer: the walker's x
/// is then X (an f64 that is small where the structure is), the coefficient of F^a F'^b F''^c is scaled by 2^(M (b + 2c)) (F' = 2^M F_X,
/// F'' = 2^(2M) F_XX), and the Taylor shift about X is formed from x = b + X 2^-M in the lane
struct XSrc<'a, P: Precision<Native>> {
    poly: &'a PolyQ,
    coefs: Vec<Vec<W<P>>>,
    b: Sc<P>,
    m: i32,
}

impl<'a, P: Precision<Native>> XSrc<'a, P> {
    fn new(poly: &'a PolyQ, b: Sc<P>, m: i32) -> Self {
        let coefs = poly
            .groups
            .iter()
            .map(|g| {
                let deg = g.xp.iter().map(|&(mm, _, _)| mm).max().unwrap_or(0);
                let mut c = vec![W::<P>(P::ZERO); deg + 1];
                for &(mm, num, den) in &g.xp {
                    c[mm] = c[mm] + W(sc_of::<P>(lane_rat::<P>(num, den)));
                }
                c
            })
            .collect();
        XSrc { poly, coefs, b, m }
    }
}

impl<P: Precision<Native>> Coefficients<W<P>> for XSrc<'_, P> {
    fn pattern(&self) -> Vec<Mono> {
        self.poly.groups.iter().map(|g| (g.a, g.b, g.c)).collect()
    }
    fn jets(&self, x0: f64, _kt: usize, out: &mut Jets<W<P>>) {
        let sig = 2f64.powi(self.m);
        let xa = self.b + P::new(&[x0 / sig]);
        for (g, c) in self.coefs.iter().enumerate() {
            let deg = c.len() - 1;
            let mut pw = vec![P::ONE];
            for i in 1..=deg {
                let t = pw[i - 1] * xa;
                pw.push(t);
            }
            let gr = &self.poly.groups[g];
            for j in 0..=deg {
                let mut acc = P::ZERO;
                for mm in j..=deg {
                    let (mut bin, mut den) = (1.0f64, 1.0f64);
                    for t in 0..j {
                        bin *= (mm - t) as f64;
                        den *= (t + 1) as f64;
                    }
                    acc = acc + c[mm].0 * P::new(&[bin / den]) * pw[mm - j];
                }
                let scale = 2f64.powi(self.m * ((gr.b + 2 * gr.c) as i32 - j as i32));
                out.ent[g].c[j] = W(acc * P::new(&[scale]));
            }
            out.ent[g].n = deg + 1;
        }
    }
}

pub struct XOut<P: Precision<Native>> {
    pub out: HpOut<P>,
    /// x - b of each checkpoint of `out.cps`
    pub cp_off: Vec<f64>,
    /// x* - b of a singularity, and the last x - b
    pub star_off: Option<f64>,
    pub end_off: f64,
}

fn estimate_x(c: &[Vec<f64>; 3], kt: usize, l: f64, window: usize) -> Option<Est> {
    let mut best: Option<Est> = None;
    for (f, cf) in c.iter().enumerate() {
        if let Some(mut e) = fit_radius_w(cf, kt, f, window) {
            if e.resid < 1e-3 && best.is_none_or(|b| e.resid < b.resid) {
                e.r *= l;
                best = Some(e);
            }
        }
    }
    best
}

/// `hp_walk` in X = 2^M (x - b) from x0 (x0 - b exact) to x1, with the locator of `hp.rs` (bound `cfg.rstop` absolute in x)
pub fn xlane_walk<P: Precision<Native>>(poly: &PolyQ, s0: [Sc<P>; 3], x0: f64, b: f64, x1: f64, cps: &[f64], cfg: &HpCfg) -> XOut<P> {
    let kt = cfg.kt;
    let d0 = x0 - b;
    assert!((d0 + b == x0) && d0 != 0.0, "xlane: x0 - b is not exact");
    let m = -(d0.abs().log2().floor() as i32);
    let sig = 2f64.powi(m);
    let src = XSrc::<P>::new(poly, P::new(&[b]), m);
    let isg = P::new(&[1.0 / sig]);
    let y0 = [W(s0[0]), W(s0[1] * isg), W(s0[2] * isg * isg)];
    let mut o = WalkOpts::new(kt, cfg.tol);
    o.plan.hmax = cfg.hmax;
    o.branch = if cfg.project { multishoot::implicit::Branch::Project } else { multishoot::implicit::Branch::Conserve };
    o.norm = multishoot::implicit::StepNorm::Rel;
    o.h_scale = cfg.hscale;
    o.tiny = cfg.tiny;
    let xs0 = d0 * sig;
    let mut w = Walker::<W<P>, _>::new(&src, xs0, y0, o);
    let big = |y: [W<P>; 3]| -> [Sc<P>; 3] { [y[0].0, y[1].0 * P::new(&[sig]), y[2].0 * P::new(&[sig * sig])] };
    let dir: f64 = if x1 > x0 { 1.0 } else { -1.0 };
    let xt = |c: f64| (c - b) * sig;
    let mut targets: Vec<(f64, f64)> = cps.iter().copied().filter(|&c| (c - x0) * dir > 0.0 && (x1 - c) * dir > 0.0).map(|c| (xt(c), c)).collect();
    targets.sort_by(|a, c| (a.0 * dir).partial_cmp(&(c.0 * dir)).unwrap());
    targets.push((xt(x1), x1));
    let mut ti = 0usize;
    let mut res = XOut::<P> {
        out: HpOut::<P> {
            cps: Vec::new(),
            trace: Vec::new(),
            stop: Stop::End,
            x_end: x0,
            s_end: s0,
            steps: 0,
            n_rel_max: 0.0,
            n_rel_pre_max: 0.0,
            sing: None,
            recent: Vec::new(),
            loc: LocStats::default(),
        },
        cp_off: Vec::new(),
        star_off: None,
        end_off: d0,
    };
    let bound = cfg.rstop.map(|r| r * sig);
    let mut hist: Vec<(f64, f64)> = Vec::new();
    loop {
        let xv = w.x();
        if (targets.last().unwrap().0 - xv) * dir <= 0.0 {
            break;
        }
        if res.out.steps >= cfg.max_steps {
            res.out.stop = Stop::StepLimit;
            break;
        }
        let formed = w.form().map(|s| (s.l, [0, 1, 2].map(|f| (0..=kt).map(|k| hi::<P>(s.c[f][k].0)).collect::<Vec<f64>>())));
        let (l, cf) = match formed {
            Ok(v) => v,
            Err(_) => {
                res.out.stop = Stop::NonFinite;
                break;
            }
        };
        let s = big(w.y());
        if let Some(bd) = bound {
            let est = estimate_x(&cf, kt, l, cfg.fit_window);
            let ahead = |e: &Est| (e.side as f64 == dir) != cfg.flip_side;
            match est {
                Some(e) if ahead(&e) => hist.push((xv + dir * e.r, e.r)),
                _ => hist.clear(),
            }
            if hist.len() >= 5 {
                let last5 = &hist[hist.len() - 5..];
                let (xs, r) = *last5.last().unwrap();
                if r <= bd {
                    let lo = last5.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
                    let hi_ = last5.iter().map(|h| h.0).fold(f64::NEG_INFINITY, f64::max);
                    let e = est.unwrap();
                    res.out.stop = Stop::Singular;
                    res.star_off = Some(xs / sig);
                    res.end_off = xv / sig;
                    res.out.sing = Some(HpSing {
                        xstar: b + xs / sig,
                        bar: (hi_ - lo) / sig,
                        est: Est { r: e.r / sig, ..e },
                        x_last: b + xv / sig,
                        s_last: [P::to_dd(s[0]), P::to_dd(s[1]), P::to_dd(s[2])],
                    });
                    break;
                }
            }
        }
        let h = w.planned();
        if !(h.is_finite() && h > 0.0) {
            res.out.stop = Stop::NonFinite;
            break;
        }
        let adv = match w.advance(h, targets[ti].0) {
            Ok(a) => a,
            Err(WStop::Tiny) => {
                res.out.stop = Stop::TinyStep;
                break;
            }
            Err(_) => {
                res.out.stop = Stop::NonFinite;
                break;
            }
        };
        res.out.steps += 1;
        let xn = w.x();
        res.out.x_end = b + xn / sig;
        res.end_off = xn / sig;
        res.out.s_end = big(w.y());
        if adv.landed && ti + 1 < targets.len() {
            res.out.cps.push(Cp { x: b + xn / sig, s: big(w.y()), n_rel: 0.0, step: res.out.steps });
            res.cp_off.push(xn / sig);
            ti += 1;
        }
    }
    res
}

/// the last x - b of an `xlane` walk as extra JSON
fn xlane_extra(b: f64, x: &XOut<impl Precision<Native>>) -> String {
    let off: Vec<String> = x.cp_off.iter().map(|v| format!("{v:e}")).collect();
    format!(
        ", \"xlane\": {{\"b\": {:e}, \"end_off\": {:e}, \"star_off\": {}, \"cp_off\": [{}]}}",
        b,
        x.end_off,
        x.star_off.map(|v| format!("{v:e}")).unwrap_or_else(|| "null".into()),
        off.join(", ")
    )
}

/// `verdict_deep` with the walk below the power of two x_m in (2b, 4b] in X = 2^M (x - b), b the stop point of the first pass
fn verdict_xlane<P: Precision<Native>>(fi: f64, c: f64, m: &Mutation, o: &OgOpts) -> VerdictP {
    let e = o.deep.unwrap_or(1e-12);
    let b_in = o.xlane.unwrap();
    let poly = PolyQ::conical(m);
    let ev = EvalS::<P>::new(&poly);
    let pn = conical_poly(m);
    let mut v = blank_verdict(fi, c);
    let (pick, resids) = pick_start::<P>(fi, c, m, o, &ev);
    v.resids = resids;
    let lk = match pick {
        Some(k) if k + o.lk_extra < LS.len() => k + o.lk_extra,
        _ => {
            v.class = "NOSTART".into();
            return v;
        }
    };
    let s0 = series_state::<P>(fi, c, lk, m);
    let l0 = LS[lk];
    v.l = l0;
    v.resid = resid_of::<P>(&ev, &s0, l0);
    // b to 50 bits, x_m = 2^(e_b + 2)
    let eb = b_in.log2().floor() as i32;
    let q = 2f64.powi(eb - 49);
    let b = (b_in / q).round() * q;
    let xm = 2f64.powi(eb + 2);
    let mut cps1: Vec<f64> = deep_cps(l0, e).into_iter().filter(|&c| c > xm).collect();
    cps1.dedup();
    let out1: HpOut<P> = hp_walk::<P>(&poly, s0, l0, xm, &cps1, &o.cfg, false);
    v.steps = out1.steps;
    let mut cpx = Vec::new();
    for cp in &out1.cps {
        if cp.x == LEND {
            v.s200 = Some(dd3::<P>(&cp.s));
        } else {
            v.floor.push(dd3::<P>(&cp.s));
            cpx.push(cp.x);
        }
    }
    if out1.stop != Stop::End {
        let stop = format!("{:?}", out1.stop);
        v.class = if out1.stop == Stop::Singular { "SINGULAR".into() } else { stop_name(&out1.stop).into() };
        if let Some(sg) = out1.sing.as_ref() {
            v.xstar = Some(sg.xstar);
            v.bar = Some(sg.bar);
            v.est = Some(sg.est);
            v.x_last = sg.x_last;
            v.s_last = sg.s_last;
            v.kind = conical_kind(&pn, &sg.s_last, sg.x_last, fi, Some(&sg.est));
        }
        v.deep = Some(deep_extra(&cpx, out1.x_end, &stop, ", \"xlane_reached\": false"));
        return v;
    }
    let cps2: Vec<f64> = deep_cps(l0, e).into_iter().filter(|&c| c < xm).collect();
    let xo = xlane_walk::<P>(&poly, out1.s_end, xm, b, e, &cps2, &o.cfg);
    let out = &xo.out;
    v.steps += out.steps;
    for cp in &out.cps {
        v.floor.push(dd3::<P>(&cp.s));
        cpx.push(cp.x);
    }
    let stop = format!("{:?}", out.stop);
    match out.stop.clone() {
        Stop::Singular => {
            let sg = out.sing.as_ref().unwrap();
            v.class = "SINGULAR".into();
            v.xstar = Some(sg.xstar);
            v.bar = Some(sg.bar);
            v.est = Some(sg.est);
            v.x_last = sg.x_last;
            v.s_last = sg.s_last;
            v.kind = conical_kind(&pn, &sg.s_last, sg.x_last, fi, Some(&sg.est));
            if v.kind == "F->0" {
                v.alpha_pred = Some(2.0 / (sg.xstar * sg.xstar + 4.0));
            }
        }
        Stop::End => {
            let se = dd3::<P>(&out.s_end);
            v.floor.push(se);
            cpx.push(e);
            v.x_last = e;
            v.s_last = se;
            v.class = "FLOOR".into();
            v.kind = "deep".into();
        }
        other => {
            v.class = stop_name(&other).into();
            v.x_last = out.x_end;
            v.s_last = dd3::<P>(&out.s_end);
        }
    }
    v.deep = Some(deep_extra(&cpx, out.x_end, &stop, &format!(", \"xlane_reached\": true, \"x_m\": {:e}{}", xm, xlane_extra(b, &xo))));
    v
}

impl VerdictP {
    pub fn to_json(&self) -> String {
        use crate::json::{dd, num, opt, s3};
        let through = match &self.through {
            None => "null".to_string(),
            Some((fi, c, mism)) => format!("{{\"fi_minus\": {}, \"c_minus\": {}, \"mismatch\": {}}}", num(*fi), num(*c), num(*mism)),
        };
        let floor: Vec<String> = self.floor.iter().map(s3).collect();
        let s200 = match &self.s200 {
            None => "null".to_string(),
            Some(s) => s3(s),
        };
        let resids: Vec<String> = self.resids.iter().map(|r| num(*r)).collect();
        format!(
            "{{\"fi\": {}, \"c\": {}, \"class\": \"{}\", \"kind\": \"{}\", \"xstar\": {}, \"bar\": {}, \"est\": {}, \"l\": {}, \
             \"resid\": {}, \"resids\": [{}], \"x_last\": {}, \"s_last\": {}, \"s200\": {}, \"floor\": [{}], \"through\": {}, \
             \"global\": {}, \"steps\": {}, \"n_rel_max\": {}, \"alpha_pred\": {}, \"tiny_kind\": \"{}\", \"tiny\": [{}]{}{}}}",
            num(self.fi),
            dd(DD::from_f64(self.c)),
            self.class,
            self.kind,
            opt(self.xstar),
            opt(self.bar),
            crate::json::est(&self.est),
            num(self.l),
            num(self.resid),
            resids.join(", "),
            num(self.x_last),
            s3(&self.s_last),
            s200,
            floor.join(", "),
            through,
            self.global,
            self.steps,
            num(self.n_rel_max),
            opt(self.alpha_pred),
            self.tiny_kind,
            self.tiny.iter().map(|t| format!("[{}, {}, {}, {}]", num(t.0), num(t.1), num(t.2), t.3)).collect::<Vec<_>>().join(", "),
            crate::json::loc_key(&self.loc),
            self.deep.as_ref().map(|d| format!(", \"deep\": {d}")).unwrap_or_default()
        )
    }
}
