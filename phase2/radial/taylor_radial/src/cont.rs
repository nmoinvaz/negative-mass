//! Pseudo-arclength continuation of the star family by multisolver, on multishoot's layout as a family
//! (`Shooting::in_global`): the alpha_c-pinned layout (StarZ) follows the phantom branch in alpha_c; the k-pinned layout
//! (StarK) follows it in k = sqrt(1 - w^2), whose fold (w_min) it passes and locates.
use crate::bvp::*;
use crate::mutate;
use multidouble::dd::DD;
use multishoot::multisolver::arclength::{continuation, locate_fold, start, ArcOpts, FoldOpts};
use multishoot::multisolver::arclength::Bordered;
use multishoot::multisolver::newton::{exact, Exact, NewtonOpts};
use multishoot::multisolver::prec::parts;
use multishoot::{Double, Family, Plan, Shooting};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

/// Whether the corrector's Jacobian and LU, and the tangent, run on rayon tasks (multishoot's result does not depend on it).
/// `par=0` on the command line restores the serial path of the first arclength runs.
static PAR: AtomicBool = AtomicBool::new(true);

pub fn set_par(b: bool) {
    PAR.store(b, Ordering::Relaxed);
}

fn par() -> bool {
    PAR.load(Ordering::Relaxed)
}

/// The weights' floor of the scaled norm of the arclength corrector, as f64 bits; 0 when `arcfloor` was not given (the floor is
/// then `ARC_FLOOR_DEFAULT`, the step control of #194)
static ARC_FLOOR: AtomicU64 = AtomicU64::new(0);
static ARC_DIAG: AtomicBool = AtomicBool::new(false);
static ARC_LOGP: AtomicBool = AtomicBool::new(false);
static ARC_THETA: AtomicBool = AtomicBool::new(false);
pub const ARC_FLOOR_DEFAULT: f64 = 1e-250;

pub fn set_arc_logp(b: bool) {
    ARC_LOGP.store(b, Ordering::Relaxed);
}

pub fn set_arc_floor(f: f64) {
    ARC_FLOOR.store(f.to_bits(), Ordering::Relaxed);
}

pub fn set_arc_theta(b: bool) {
    ARC_THETA.store(b, Ordering::Relaxed);
}

pub fn set_arc_diag(b: bool) {
    ARC_DIAG.store(b, Ordering::Relaxed);
}

/// the floor of the arclength corrector's norm: `arcfloor` when given (the control `arcnorm_full` restores the default)
pub fn arc_floor() -> f64 {
    let b = ARC_FLOOR.load(Ordering::Relaxed);
    if b == 0 || mutate::on("arcnorm_full") {
        ARC_FLOOR_DEFAULT
    } else {
        f64::from_bits(b)
    }
}

fn arc_floor_given() -> bool {
    ARC_FLOOR.load(Ordering::Relaxed) != 0
}

/// the indices of the P unknowns of the layout: the left data's P_c, the P of every node, the right data's P (8 lanes each)
pub fn p_indices(sh: &Shooting<StarZ, 1>) -> Vec<usize> {
    let mut v: Vec<usize> = (0..8).collect();
    for i in 0..sh.nodes.len() {
        v.extend(sh.off_node(i)..sh.off_node(i) + 8);
    }
    v.extend(sh.off_right()..sh.off_right() + 8);
    v
}

pub struct PathPoint {
    pub z: Vec<Vec<f64>>,
    pub p: DD,
}

pub struct ArcRun {
    pub points: Vec<PathPoint>,
    pub ds: Vec<f64>,
    pub folds: Vec<usize>,
    pub refused: usize,
    pub stalled: bool,
}

pub fn exact_f<Fa: Family<Double> + ?Sized>(b: &Bordered<'_, Double, Fa>, w: &[&[f64]]) -> Result<Exact<Double>, String> {
    exact::<Double, _>(b, w, par())
}

fn opts(ds: f64, ds_max: f64, max_points: usize) -> ArcOpts {
    opts_floor(ds, ds_max, max_points, ARC_FLOOR_DEFAULT)
}

/// the options of #194's arclength with the norm's weights floored at `floor`
pub fn opts_floor(ds: f64, ds_max: f64, max_points: usize, floor: f64) -> ArcOpts {
    ArcOpts { ds, ds_min: 1e-9, ds_max, max_points, newton: NewtonOpts { tol: 1e-26, max_iter: 25, scaling: multishoot::multisolver::newton::Scaling::Iterates { floor }, ..Default::default() }, ..Default::default() }
}

/// The StarZ layout of `sol` followed in alpha_c until `stop(alpha_c)`, at most `max_points` points. `dir` = +1 / -1.
pub fn follow_z(sol: &StarSolZ, dir: f64, ds: f64, ds_max: f64, max_points: usize, stop: impl Fn(f64) -> bool) -> Result<ArcRun, String> {
    let fam = sol.sh.in_global(0, 0)?;
    let (zf, p) = fam.family_z::<Double>(&parts(&sol.z));
    let mut o = opts_floor(ds, ds_max, max_points, arc_floor());
    if mutate::on("arcdefault_perturb") && !arc_floor_given() {
        o.theta_target = 0.126;
    }
    let use_logp = ARC_LOGP.load(Ordering::Relaxed) && !mutate::on("arcnorm_full");
    let lp = crate::logp::LogP { fam: &fam, idx: p_indices(&sol.sh) };
    let path = if use_logp {
        let y0 = lp.y_of_z(&parts(&zf));
        let st = start::<Double, _, _>(&lp, &parts(&y0), p, dir, par(), exact_f)?;
        continuation::<Double, _, _>(&lp, st, &o, exact_f, |pt| stop(Double_hi(pt.p)))?
    } else {
        let st = start::<Double, _, _>(&fam, &parts(&zf), p, dir, par(), exact_f)?;
        continuation::<Double, _, _>(&fam, st, &o, exact_f, |pt| stop(Double_hi(pt.p)))?
    };
    if ARC_DIAG.load(Ordering::Relaxed) {
        let f = |v: Vec<String>| v.join(",");
        println!(
            "{{\"cmd\":\"arc_steps\",\"floor\":{:e},\"ds\":[{}],\"theta0\":[{}],\"iters\":[{}],\"lam_min\":[{}],\"alpha_c\":[{}]}}",
            arc_floor(),
            f(path.ds.iter().map(|x| format!("{x:e}")).collect()),
            f(path.reports.iter().map(|r| format!("{:e}", r.theta.first().copied().unwrap_or(0.0))).collect()),
            f(path.reports.iter().map(|r| format!("{}", r.theta.len())).collect()),
            f(path.reports.iter().map(|r| format!("{:e}", r.scale.iter().cloned().fold(1.0, f64::min))).collect()),
            f(path.points.iter().map(|pt| format!("{:.12}", Double_hi(pt.p))).collect())
        );
    }
    if ARC_DIAG.load(Ordering::Relaxed) {
        diag_error_shares(&sol.sh, &path, arc_floor());
    }
    if ARC_THETA.load(Ordering::Relaxed) && !use_logp {
        for s in 0..path.points.len() - 1 {
            let mut cols = Vec::new();
            for fl in [1e-250, 1e-6, 1e-2, 1e-1] {
                let mut nw = o.newton;
                nw.scaling = multishoot::multisolver::newton::Scaling::Iterates { floor: fl };
                let (rep, pt) = multishoot::multisolver::arclength::step::<Double, _, _>(&fam, &path.points[s], DD::from_f64(path.ds[s]), &nw, &exact_f)?;
                cols.push(format!("{{\"floor\":{:e},\"theta0\":{:e},\"iters\":{},\"converged\":{}}}", fl, rep.theta.first().copied().unwrap_or(f64::NAN), rep.theta.len(), pt.is_some()));
            }
            println!("{{\"cmd\":\"arc_theta_floors\",\"ds\":{:e},\"alpha_c\":{:.9},\"floors\":[{}]}}", path.ds[s], Double_hi(path.points[s].p), cols.join(","));
        }
    }
    Ok(ArcRun {
        points: path
            .points
            .iter()
            .map(|pt| PathPoint { z: if use_logp { fam.layout_z::<Double>(&parts(&lp.z_of_y(&parts(&pt.z))), pt.p).unwrap() } else { fam.layout_z::<Double>(&parts(&pt.z), pt.p).unwrap() }, p: DD::new(<Double as multishoot::Precision<multishoot::Native>>::part(pt.p, 0), <Double as multishoot::Precision<multishoot::Native>>::part(pt.p, 1)) })
            .collect(),
        ds: path.ds.clone(),
        folds: path.folds.clone(),
        refused: path.refused,
        stalled: path.stalled,
    })
}

#[allow(non_snake_case)]
fn Double_hi(p: <Double as multishoot::Precision<multishoot::Native>>::Scalar) -> f64 {
    <Double as multishoot::Precision<multishoot::Native>>::to_dd(p).hi
}

/// the StarK layout followed in k from `sol` until `stop`, with the fold of k (the minimum of omega) located
pub struct KRun {
    pub points: Vec<PathPoint>,
    pub folds: Vec<usize>,
    pub fold_k: Option<DD>,
    pub fold_z: Option<Vec<Vec<f64>>>,
    pub fold_iters: usize,
    /// k at the two path points around the first sign change of t_k, and locate_fold's error when it failed
    pub fold_between: Option<(DD, DD)>,
    pub locate_err: Option<String>,
    pub last: multishoot::multisolver::arclength::Point<Double>,
    pub last_z: Vec<Vec<f64>>,
}

/// The StarK layout followed in k from `sol` (from `start_pt` when given, with its tangent: no orientation lost beside the
/// fold), with the fold of k located when the path crosses it
pub fn follow_k(sol: &StarSol, start_pt: Option<multishoot::multisolver::arclength::Point<Double>>, dir: f64, ds: f64, ds_max: f64, max_points: usize) -> Result<KRun, String> {
    let fam = sol.sh.in_global(0, 0)?;
    let factor = exact_f;
    let st = match start_pt {
        Some(p) => p,
        None => {
            let (zf, p) = fam.family_z::<Double>(&parts(&sol.z));
            start::<Double, _, _>(&fam, &parts(&zf), p, dir, par(), factor)?
        }
    };
    let mut o = opts(ds, ds_max, max_points);
    o.newton.tol = 1e-23;
    let path = continuation::<Double, _, _>(&fam, st, &o, factor, |_| false)?;
    let to_pp = |pt: &multishoot::multisolver::arclength::Point<Double>| PathPoint {
        z: fam.layout_z::<Double>(&parts(&pt.z), pt.p).unwrap(),
        p: <Double as multishoot::Precision<multishoot::Native>>::to_dd(pt.p),
    };
    let lastp = path.points.last().unwrap().clone();
    let mut run = KRun { points: path.points.iter().map(to_pp).collect(), folds: path.folds.clone(), fold_k: None, fold_z: None, fold_iters: 0, fold_between: None, locate_err: None, last_z: fam.layout_z::<Double>(&parts(&lastp.z), lastp.p).unwrap(), last: lastp };
    if let Some(&i) = path.folds.first() {
        let kk = |pt: &multishoot::multisolver::arclength::Point<Double>| <Double as multishoot::Precision<multishoot::Native>>::to_dd(pt.p);
        run.fold_between = Some((kk(&path.points[i]), kk(&path.points[i + 1])));
        let fopts = FoldOpts { tol: 1e-14, max_iter: 60 };
        match locate_fold::<Double, _, _>(&fam, &path.points[i], path.ds[i], &fopts, &o.newton, factor) {
            Ok((pt, its)) => {
                run.fold_k = Some(<Double as multishoot::Precision<multishoot::Native>>::to_dd(pt.p));
                run.fold_z = Some(fam.layout_z::<Double>(&parts(&pt.z), pt.p).unwrap());
                run.fold_iters = its;
            }
            Err(e) => run.locate_err = Some(e),
        }
    }
    Ok(run)
}

/// One row of the phantom family: alpha_c, omega, N, M at a star solved at a stated alpha_c
pub struct FamRow {
    pub alpha_c: f64,
    pub info: StarInfo,
    pub n: DD,
}

pub struct ChunkLog {
    pub chunk: usize,
    pub points: usize,
    pub refused: usize,
    pub stalled: bool,
    pub alpha_end: f64,
    pub omega_end: f64,
    pub folds: Vec<usize>,
    pub t: f64,
}

/// The phantom family in alpha_c by arclength, in chunks of `chunk` points; after each chunk the star at its last point
/// is re-solved on a fresh layout (new nodes and Taylor plan), and every stated alpha_c reached in the chunk is solved from
/// the chunk's nearest path point. `rows` gets the stars at the targets, `track` every path point's (alpha_c, omega).
pub fn follow_family(
    cfg: &StarCfg,
    start: &StarInfo,
    targets: &[f64],
    alpha_stop: f64,
    chunk: usize,
    ds: f64,
    ds_max: f64,
    verbose: bool,
    track: &mut Vec<(f64, f64)>,
    logs: &mut Vec<ChunkLog>,
    reverse: bool,
    on_row: &mut dyn FnMut(&FamRow),
) -> Result<(), String> {
    let mut cur = start.alpha_c;
    let mut info = StarInfo { eps: start.eps, cfg: start.cfg.clone(), steps: start.steps.clone(), k: start.k, omega: start.omega, pc: start.pc, zc: start.zc, alpha_c: start.alpha_c, mass: start.mass, r_t: start.r_t, nodes: start.nodes, fnorm: start.fnorm.clone(), converged: true };
    let mut next_target = 0usize;
    // targets at or below the start's alpha_c are solved from the start
    let mut chunk_no = 0usize;
    let mut dsc = ds;
    while cur.to_f64() < alpha_stop {
        let t0 = std::time::Instant::now();
        chunk_no += 1;
        if reverse && chunk_no > 3 {
            return Err(format!("reversed continuation: alpha_c fell to {} after 3 chunks and never reached {}", cur.to_f64(), alpha_stop));
        }
        let sz = solve_z(cfg, &info.profile(), cur, None, false)?;
        {
            let fi = sz.info();
            let fl = *fi.fnorm.last().unwrap();
            if verbose {
                eprintln!("chunk {chunk_no} start: alpha_c {:.6} fnorm {:?}", cur.to_f64(), fi.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>());
            }
            if fl > 1e-18 {
                let w = worst_rows_z(&sz, 4);
                let nodes: Vec<f64> = sz.sh.nodes.clone();
                return Err(format!("chunk {chunk_no}: start at alpha_c {} not converged: {:?} worst rows {:?} x_node {} nodes {:?}", cur.to_f64(), fi.fnorm, w, sz.x_node, nodes));
            }
        }
        let run = follow_z(&sz, if reverse { -1.0 } else { 1.0 }, dsc, ds_max, chunk, |_| false)?;
        let last = run.points.last().unwrap();
        for pt in &run.points {
            let k = zget(&pt.z, 8);
            track.push((pt.p.to_f64(), (DD::ONE - k * k).sqrt().to_f64()));
        }
        // targets reached in this chunk
        while next_target < targets.len() && targets[next_target] <= last.p.to_f64() {
            let tg = targets[next_target];
            // the nearest point of this chunk (by alpha_c)
            let best = run.points.iter().min_by(|a, b| (a.p.to_f64() - tg).abs().partial_cmp(&(b.p.to_f64() - tg).abs()).unwrap()).unwrap();
            let prof = sz.info_at(&best.z).profile();
            let st = solve_z(cfg, &prof, DD::from_f64(tg), None, false)?;
            let ti = st.info();
            if *ti.fnorm.last().unwrap() > 1e-24 {
                return Err(format!("target {tg}: not converged {:?}", ti.fnorm));
            }
            let n = crate::family::noether(&ti.steps, ti.omega, cfg.rs, ti.pc, ti.zc);
            let row = FamRow { alpha_c: tg, info: ti, n };
            on_row(&row);
            next_target += 1;
        }
        let ai = sz.info_at(&last.z);
        cur = ai.alpha_c;
        info = ai;
        let dss = run.ds.iter().cloned().fold(0.0, f64::max);
        dsc = (dss * 0.5).max(ds).min(ds_max);
        logs.push(ChunkLog { chunk: chunk_no, points: run.points.len(), refused: run.refused, stalled: run.stalled, alpha_end: cur.to_f64(), omega_end: info.omega.to_f64(), folds: run.folds.clone(), t: t0.elapsed().as_secs_f64() });
        if verbose {
            eprintln!("chunk {chunk_no}: {} points, refused {}, stalled {}, alpha_c {:.6} omega {:.8} t {:.1}s", run.points.len(), run.refused, run.stalled, cur.to_f64(), info.omega.to_f64(), t0.elapsed().as_secs_f64());
        }
        if run.points.len() < 2 {
            return Err(format!("chunk {chunk_no}: no progress at alpha_c {}", cur.to_f64()));
        }
    }
    Ok(())
}

/// What `step_family` did: solves attempted, those refused (halved), the last alpha_c reached
#[derive(Default)]
pub struct StepLog {
    pub solves: usize,
    pub failures: usize,
    pub last_alpha: f64,
    pub ckpt_dir: Option<String>,
    pub ckpt_from: f64,
}

impl StepLog {
    fn save(&self, file: &str, info: &StarInfo) {
        if let Some(d) = &self.ckpt_dir {
            if let Err(e) = crate::ckpt::save(&std::path::Path::new(d).join(file), info) {
                println!("{{\"cmd\":\"ckpt_error\",\"err\":\"{e}\"}}");
            }
        }
    }
}

/// Newton at each stated alpha_c on the alpha_c-pinned layout (`solve_z`), alpha_c stepped up from `start` by at most `hmax`.
/// A step is taken when Newton's scaled residual is at most 1e-24 and k changes by at most `max_dlnk` in ln k (not when Newton's own flag, tolerance 1e-28, is set: its floor is 2e-27 to 3e-27 from alpha_c = 3); otherwise the step is
/// halved, and it grows by 1.3 after each success. The step lands on every target. The stepping stops with an error when the
/// step falls below 1e-7 (no other method is tried), and `log.last_alpha` is then the last alpha_c reached.
pub fn step_family(
    cfg: &StarCfg,
    start: &StarInfo,
    targets: &[f64],
    hmax: f64,
    max_dlnk: f64,
    verbose: bool,
    log: &mut StepLog,
    on_row: &mut dyn FnMut(&FamRow),
) -> Result<(), String> {
    let mut info = StarInfo { eps: start.eps, cfg: start.cfg.clone(), steps: start.steps.clone(), k: start.k, omega: start.omega, pc: start.pc, zc: start.zc, alpha_c: start.alpha_c, mass: start.mass, r_t: start.r_t, nodes: start.nodes, fnorm: start.fnorm.clone(), converged: true };
    let mut cur = start.alpha_c;
    log.last_alpha = cur.to_f64();
    let mut h = hmax.min(0.01);
    let t0 = std::time::Instant::now();
    for &tg in targets {
        if tg <= cur.to_f64() {
            return Err(format!("target {tg} is not above the alpha_c reached, {}", cur.to_f64()));
        }
        let tgd = DD::from_f64(tg);
        loop {
            let last = tg - cur.to_f64() <= h;
            let next = if last { tgd } else { cur + DD::from_f64(h) };
            log.solves += 1;
            let mut why = String::new();
            let ok = match solve_z(cfg, &info.profile(), next, None, false) {
                Ok(sz) => {
                    let ni = sz.info();
                    let dlnk = (ni.k.to_f64() / info.k.to_f64()).ln().abs();
                    let fl = *ni.fnorm.last().unwrap();
                    if fl <= 1e-24 && dlnk <= max_dlnk {
                        Some(ni)
                    } else {
                        why = format!("converged {} fnorm {:?} dlnk {:.3}", ni.converged, ni.fnorm.iter().map(|v| format!("{v:.1e}")).collect::<Vec<_>>(), dlnk);
                        None
                    }
                }
                Err(e) => {
                    why = format!("error {}", e.chars().take(160).collect::<String>());
                    None
                }
            };
            match ok {
                Some(ni) => {
                    if verbose {
                        eprintln!("step alpha_c {:.6} h {:.2e} k {:.5} omega {:.8} solves {} refused {} t {:.1}s", next.to_f64(), h, ni.k.to_f64(), ni.omega.to_f64(), log.solves, log.failures, t0.elapsed().as_secs_f64());
                    }
                    info = ni;
                    cur = next;
                    log.last_alpha = cur.to_f64();
                    if cur.to_f64() >= log.ckpt_from {
                        log.save("last.ckpt", &info);
                        if last {
                            log.save(&format!("ckpt_{tg}.txt"), &info);
                        }
                    }
                    if last {
                        let n = crate::family::noether(&info.steps, info.omega, cfg.rs, info.pc, info.zc);
                        let row = FamRow { alpha_c: tg, info: StarInfo { eps: info.eps, cfg: info.cfg.clone(), steps: info.steps.clone(), k: info.k, omega: info.omega, pc: info.pc, zc: info.zc, alpha_c: info.alpha_c, mass: info.mass, r_t: info.r_t, nodes: info.nodes, fnorm: info.fnorm.clone(), converged: info.converged }, n };
                        on_row(&row);
                        break;
                    }
                    h = (h * 1.3).min(hmax);
                }
                None => {
                    log.failures += 1;
                    if verbose {
                        eprintln!("step refused at alpha_c {:.8} (h {:.2e}): {}", next.to_f64(), h, why);
                    }
                    h /= 2.0;
                    if h < 1e-7 {
                        return Err(format!("alpha_c stepping stalled: the step fell below 1e-7 at alpha_c {} (target {tg}, {} refused of {} solves)", cur.to_f64(), log.failures, log.solves));
                    }
                }
            }
        }
    }
    Ok(())
}

pub struct FoldResult {
    pub detected: Option<(DD, DD)>,
    pub k_fold: Option<DD>,
    pub alpha_c: Option<f64>,
    pub points: usize,
    pub iters: usize,
    pub locate_err: Option<String>,
}

/// The fold of the k-pinned family (the minimum of omega): arclength in k in chunks from the star `start`, the layout re-planned
/// between chunks from the last point (which, with its tangent, starts the next chunk: pinning k beside its maximum is
/// ill-posed). The sign change of t_k is the multisolver's detection; `locate_fold` then refines it, or reports why it could not.
pub fn fold_search(cfg: &StarCfg, start: &StarInfo, chunk: usize, ds: f64, ds_max: f64, max_chunks: usize, verbose: bool) -> Result<FoldResult, String> {
    let mut sol = solve_k_from_profile(cfg, &start.profile(), start.k, false)?;
    let mut pt = None;
    let mut points = 0usize;
    for c in 0..max_chunks {
        let run = follow_k(&sol, pt.take(), 1.0, ds, ds_max, chunk)?;
        points += run.points.len();
        if verbose {
            let lk = run.points.last().unwrap().p;
            eprintln!("fold chunk {c}: {} points, folds {:?}, k {:.10} omega {:.10}", run.points.len(), run.folds, lk.to_f64(), (DD::ONE - lk * lk).sqrt().to_f64());
        }
        if run.fold_between.is_some() {
            let alpha_c = run.fold_z.as_ref().map(|fz| zget(fz, 8).recip().sqrt().to_f64());
            return Ok(FoldResult { detected: run.fold_between, k_fold: run.fold_k, alpha_c, points, iters: run.fold_iters, locate_err: run.locate_err });
        }
        sol.z = run.last_z.clone();
        let plan = Plan { kt: cfg.kt, tol: cfg.plan_tol, hmax: 4.0 };
        sol.sh.plan_segments(&sol.z[0], &sol.z[1], &plan);
        set_row_scale(&mut sol.sh, &sol.z);
        pt = Some(run.last);
    }
    Err("no sign change of t_k within the chunks".to_string())
}

/// Where each accepted step's predictor error sits, in the corrector's scaled norm: the error e = w_next - (w + ds t) of each
/// unknown, weighted by max(floor, |w_next|), as shares of the sum of squares, by field of the layout and the largest single unknown.
fn diag_error_shares(sh: &Shooting<StarZ, 1>, path: &multishoot::multisolver::arclength::Path<Double>, floor: f64) {
    let n = path.points[0].z[0].len();
    let (o_right, o_glob) = (sh.off_right(), sh.off_global());
    let names = ["P", "u", "m", "Z", "k"];
    let class = |idx: usize| -> String {
        if idx < sh.off_node(0) {
            return if idx < 8 { "left:P_c".into() } else { "left:k".into() };
        }
        if idx >= o_right {
            return if idx >= o_glob { "global".into() } else { format!("right:{}", ["P", "m", "k"][(idx - o_right) / 8]) };
        }
        for i in 0..sh.nodes.len() {
            let a = sh.off_node(i);
            let b = if i + 1 < sh.nodes.len() { sh.off_node(i + 1) } else { o_right };
            if idx >= a && idx < b {
                return format!("n{}:{}", i, names[((idx - a) / 8).min(4)]);
            }
        }
        format!("?{idx}")
    };
    let mut lines = Vec::new();
    for s in 0..path.points.len() - 1 {
        let (at, nx, ds) = (&path.points[s], &path.points[s + 1], path.ds[s]);
        let mut sq = vec![0.0f64; n];
        for i in 0..n {
            let v = DD::new(at.z[0][i], at.z[1][i]);
            let cur = DD::new(nx.z[0][i], nx.z[1][i]);
            let pred = v + DD::from_f64(ds) * at.t[i];
            let e = (cur - pred).hi;
            let w = floor.max(0.5 * (cur.hi.abs() + v.hi.abs()));
            sq[i] = (e / w) * (e / w);
        }
        let tot: f64 = sq.iter().sum();
        let mut by_field = std::collections::BTreeMap::<String, f64>::new();
        for (i, q) in sq.iter().enumerate() {
            let c = class(i);
            let key = c.split(':').next_back().map(|f| if c.starts_with('n') { format!("node:{f}") } else { c.clone() }).unwrap();
            *by_field.entry(key).or_insert(0.0) += q;
        }
        let top = (0..n).max_by(|&a, &b| sq[a].partial_cmp(&sq[b]).unwrap()).unwrap();
        let shares: Vec<String> = by_field.iter().map(|(k, v)| format!("\"{k}\":{:.3}", v / tot)).collect();
        let r_top = (0..sh.nodes.len()).find(|&i| top >= sh.off_node(i) && (i + 1 == sh.nodes.len() || top < sh.off_node(i + 1))).map(|i| sh.nodes[i]).unwrap_or(-1.0);
        lines.push(format!("{{\"ds\":{:e},\"rms_scaled_err\":{:e},\"shares\":{{{}}},\"top\":\"{}\",\"top_share\":{:.3},\"top_r\":{}}}", ds, (tot / n as f64).sqrt(), shares.join(","), class(top), sq[top] / tot, r_top));
    }
    println!("{{\"cmd\":\"arc_err_shares\",\"steps\":[{}]}}", lines.join(","));
}
