//! The planted case of #235: a toy family with a smooth unknown and a tail unknown that falls by 69 decades, run through the
//! same `arclength::start` and `continuation` with the options of `cont::opts_floor` at two floors of the corrector's norm.
//! F1 = x - p^2, F2 = y / (1 - p/2)^230 - 1; the branch is x = p^2, y = (1 - p/2)^230.
use crate::cont::{exact_f, opts_floor, ARC_FLOOR_DEFAULT};
use crate::mutate;
use crate::Args;
use multidouble::dd::DD;
use multidouble::linalg::ld_for;
use multishoot::multisolver::arclength::{continuation, start};
use multishoot::multisolver::prec::parts;
use multishoot::{Double, Family};

const NEXP: u32 = 230;
struct Toy {
    kind: u8,
}

fn dd(x: f64) -> DD {
    DD::from_f64(x)
}

fn powi(x: DD, n: u32) -> DD {
    let mut r = DD::ONE;
    let mut b = x;
    let mut e = n;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b;
        }
        b = b * b;
        e >>= 1;
    }
    r
}

fn get(z: &[&[f64]], i: usize) -> DD {
    DD::new(z[0][i], z[1][i])
}

impl Family<Double> for Toy {
    fn len(&self) -> usize {
        2
    }
    fn residual_at(&self, z: &[&[f64]], p: DD, _par: bool) -> Result<Vec<DD>, String> {
        let (x, y) = (get(z, 0), get(z, 1));
        let g = self.g(x, p);
        Ok(vec![x - p * p, y / g - DD::ONE])
    }
    fn jacobian_at(&self, z: &[&[f64]], p: DD, _par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let ld = ld_for(2);
        let mut c = vec![vec![0.0; ld * 2]; 2];
        let (x, y) = (get(z, 0), get(z, 1));
        let g = self.g(x, p);
        let inv = DD::ONE / g;
        c[0][0] = 1.0; // dF1/dx: column 0, row 0
        c[0][ld + 1] = inv.hi; // dF2/dy: column 1, row 1
        c[1][ld + 1] = inv.lo;
        if self.kind == 2 {
            let dfx = -(y * self.gx(x)) / (g * g); // dF2/dx: column 0, row 1
            c[0][1] = dfx.hi;
            c[1][1] = dfx.lo;
        }
        Ok((c, ld))
    }
    fn dp_at(&self, z: &[&[f64]], p: DD, _par: bool) -> Result<Vec<DD>, String> {
        let (x, y) = (get(z, 0), get(z, 1));
        if self.kind == 2 {
            return Ok(vec![-(dd(2.0) * p), DD::ZERO]);
        }
        let g = self.g(x, p);
        let gp = -(dd(NEXP as f64 * 0.5) * powi(DD::ONE - p * dd(0.5), NEXP - 1));
        Ok(vec![-(dd(2.0) * p), -(y * gp) / (g * g)])
    }
}

impl Toy {
    /// the tail's target: kind 1 a function of p, kind 2 of the smooth unknown x
    fn g(&self, x: DD, p: DD) -> DD {
        if self.kind == 2 {
            powi(DD::ONE - x * dd(0.25), self.n2())
        } else {
            powi(DD::ONE - p * dd(0.5), NEXP)
        }
    }
    fn gx(&self, x: DD) -> DD {
        -(dd(self.n2() as f64 * 0.25) * powi(DD::ONE - x * dd(0.25), self.n2() - 1))
    }
    fn n2(&self) -> u32 {
        500
    }
}

struct Run {
    points: usize,
    refused: usize,
    stalled: bool,
    max_x_err: f64,
    max_y_rel: f64,
    p_end: f64,
}

fn run(kind: u8, floor: f64, skew: bool, logp: bool) -> Result<Run, String> {
    let toy = Toy { kind };
    let lp = crate::logp::LogP { fam: &toy, idx: vec![1] };
    let pend = if kind == 2 { 2f64.sqrt() } else { 1.0 };
    let z0: Vec<Vec<f64>> = vec![vec![0.0, 1.0], vec![0.0, 0.0]];
    let o = opts_floor(0.05, 5.0, 100000, floor);
    let path = if logp {
        let y0 = lp.y_of_z(&parts(&z0));
        let st = start::<Double, _, _>(&lp, &parts(&y0), DD::ZERO, 1.0, false, exact_f)?;
        continuation::<Double, _, _>(&lp, st, &o, exact_f, |pt| pt.p.hi >= pend)?
    } else {
        let st = start::<Double, _, _>(&toy, &parts(&z0), DD::ZERO, 1.0, false, exact_f)?;
        continuation::<Double, _, _>(&toy, st, &o, exact_f, |pt| pt.p.hi >= pend)?
    };
    let (mut ex, mut ey) = (0.0f64, 0.0f64);
    for pt in &path.points {
        let zz = if logp { lp.z_of_y(&parts(&pt.z)) } else { pt.z.clone() };
        let (x, y) = (DD::new(zz[0][0], zz[1][0]), DD::new(zz[0][1], zz[1][1]));
        let g = if kind == 2 {
            powi(DD::ONE - pt.p * pt.p * dd(0.25), toy.n2() + skew as u32)
        } else {
            powi(DD::ONE - pt.p * dd(0.5), NEXP + skew as u32)
        };
        ex = ex.max((x - pt.p * pt.p).to_f64().abs());
        ey = ey.max(((y / g) - DD::ONE).to_f64().abs());
    }
    Ok(Run { points: path.points.len(), refused: path.refused, stalled: path.stalled, max_x_err: ex, max_y_rel: ey, p_end: path.points.last().unwrap().p.hi })
}

/// `arcplant floor=1e-12`: runs the full norm and the floored norm, prints one JSON line each and the verdicts P1 and P2; exits 1 on a failure
pub fn cmd_arcplant(a: &Args) {
    let floor = a.f("floor", 1e-12);
    let kind = a.u("toy", 1) as u8;
    let skew = mutate::on("plant_skew");
    let floor_used = if mutate::on("plant_nofloor") { ARC_FLOOR_DEFAULT } else { floor };
    let logp = a.u("logp", 0) > 0;
    let full = run(kind, ARC_FLOOR_DEFAULT, skew, false).unwrap_or_else(|e| panic!("full: {e}"));
    let flo = run(kind, floor_used, skew, logp).unwrap_or_else(|e| panic!("floored: {e}"));
    let mut ok = true;
    for (name, fl, r) in [("full", ARC_FLOOR_DEFAULT, &full), (if logp { "logp" } else { "floored" }, floor_used, &flo)] {
        println!(
            "{{\"cmd\":\"arcplant_run\",\"toy\":{kind},\"norm\":\"{name}\",\"floor\":{:e},\"points\":{},\"refused\":{},\"stalled\":{},\"p_end\":{},\"max_x_err\":{:e},\"max_y_rel\":{:e}}}",
            fl, r.points, r.refused, r.stalled, r.p_end, r.max_x_err, r.max_y_rel
        );
    }
    let p1 = [&full, &flo].iter().all(|r| r.max_x_err <= 1e-14 && r.max_y_rel <= 1e-9 && r.p_end >= if kind == 2 { 2f64.sqrt() } else { 1.0 } && !r.stalled);
    let p2 = full.points >= 3 * flo.points;
    ok &= p1 && p2;
    println!("{{\"cmd\":\"arcplant_verdict\",\"P1\":{p1},\"P2\":{p2},\"ratio\":{:.3},\"ok\":{ok}}}", full.points as f64 / flo.points as f64);
    if !ok {
        std::process::exit(1);
    }
}
