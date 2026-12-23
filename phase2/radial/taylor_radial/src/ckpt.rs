//! A solved star as text with every float as the hex of its bits, so a restart reproduces it exactly.
use crate::bvp::{StarCfg, StarInfo};
use crate::mutate;
use crate::ser::KMAX;
use crate::table::StarStep;
use multidouble::dd::DD;
use std::fmt::Write;

fn hx(x: f64) -> String {
    format!("{:016x}", x.to_bits())
}

fn hd(x: DD) -> String {
    let lo = if mutate::on("ckpt_lo") { 0.0 } else { x.lo };
    format!("{} {}", hx(x.hi), hx(lo))
}

pub fn write(i: &StarInfo) -> String {
    let c = &i.cfg;
    let mut s = String::new();
    writeln!(s, "taylor_radial checkpoint 1").unwrap();
    writeln!(
        s,
        "cfg {} {} {} {} {} {} {} {} {} {} {} {}",
        hx(c.eps),
        hx(c.rs),
        hx(c.dmax),
        c.kt,
        hx(c.plan_tol),
        hx(c.p_tail),
        hx(c.x_ratio),
        hx(c.tail),
        c.layout,
        hx(c.cut_back),
        c.tailbc as u8,
        c.ext as u8
    )
    .unwrap();
    writeln!(s, "eps {}", hx(i.eps)).unwrap();
    for (name, v) in [("k", i.k), ("omega", i.omega), ("pc", i.pc), ("zc", i.zc), ("alpha_c", i.alpha_c), ("mass", i.mass)] {
        writeln!(s, "dd {} {}", name, hd(v)).unwrap();
    }
    writeln!(s, "r_t {}", hx(i.r_t)).unwrap();
    writeln!(s, "nodes {}", i.nodes).unwrap();
    writeln!(s, "converged {}", i.converged as u8).unwrap();
    writeln!(s, "fnorm {} {}", i.fnorm.len(), i.fnorm.iter().map(|&v| hx(v)).collect::<Vec<_>>().join(" ")).unwrap();
    writeln!(s, "steps {} {}", i.steps.len(), KMAX + 1).unwrap();
    for st in &i.steps {
        write!(s, "s {} {} {}", hx(st.lo), hx(st.hi), hx(st.x0)).unwrap();
        for f in 0..4 {
            for j in 0..=KMAX {
                write!(s, " {}", hd(st.coef[f][j])).unwrap();
            }
        }
        s.push('\n');
    }
    s
}

fn pf(t: &str) -> Result<f64, String> {
    u64::from_str_radix(t, 16).map(f64::from_bits).map_err(|e| format!("bad float {t}: {e}"))
}

fn nx<'a>(t: &mut std::str::SplitWhitespace<'a>, key: &str) -> Result<&'a str, String> {
    t.next().ok_or_else(|| format!("short line {key}"))
}

fn pd(t: &mut std::str::SplitWhitespace) -> Result<DD, String> {
    let hi = pf(t.next().ok_or("short line")?)?;
    let lo = pf(t.next().ok_or("short line")?)?;
    Ok(DD::new(hi, lo))
}

pub fn read(text: &str) -> Result<StarInfo, String> {
    let mut lines = text.lines();
    if lines.next() != Some("taylor_radial checkpoint 1") {
        return Err("not a checkpoint (header)".into());
    }
    let mut cfg = StarCfg::new(0.0);
    let (mut eps, mut r_t, mut nodes, mut converged) = (0.0, 0.0, 0usize, false);
    let (mut k, mut omega, mut pc, mut zc, mut alpha_c, mut mass) = (DD::ZERO, DD::ZERO, DD::ZERO, DD::ZERO, DD::ZERO, DD::ZERO);
    let mut fnorm = vec![];
    let mut steps: Vec<StarStep<DD>> = vec![];
    for line in lines {
        let mut t = line.split_whitespace();
        let key = match t.next() {
            Some(k) => k,
            None => continue,
        };
        match key {
            "cfg" => {
                cfg.eps = pf(nx(&mut t, key)?)?;
                cfg.rs = pf(nx(&mut t, key)?)?;
                cfg.dmax = pf(nx(&mut t, key)?)?;
                cfg.kt = nx(&mut t, key)?.parse().map_err(|_| "bad kt")?;
                cfg.plan_tol = pf(nx(&mut t, key)?)?;
                cfg.p_tail = pf(nx(&mut t, key)?)?;
                cfg.x_ratio = pf(nx(&mut t, key)?)?;
                cfg.tail = pf(nx(&mut t, key)?)?;
                cfg.layout = nx(&mut t, key)?.parse().map_err(|_| "bad layout")?;
                cfg.cut_back = pf(nx(&mut t, key)?)?;
                cfg.tailbc = nx(&mut t, key)? == "1";
                cfg.ext = nx(&mut t, key)? == "1";
            }
            "eps" => eps = pf(nx(&mut t, key)?)?,
            "dd" => {
                let name = nx(&mut t, key)?.to_string();
                let v = pd(&mut t)?;
                match name.as_str() {
                    "k" => k = v,
                    "omega" => omega = v,
                    "pc" => pc = v,
                    "zc" => zc = v,
                    "alpha_c" => alpha_c = v,
                    "mass" => mass = v,
                    _ => return Err(format!("unknown dd {name}")),
                }
            }
            "r_t" => r_t = pf(nx(&mut t, key)?)?,
            "nodes" => nodes = nx(&mut t, key)?.parse().map_err(|_| "bad nodes")?,
            "converged" => converged = nx(&mut t, key)? == "1",
            "fnorm" => {
                let n: usize = nx(&mut t, key)?.parse().map_err(|_| "bad fnorm count")?;
                for _ in 0..n {
                    fnorm.push(pf(nx(&mut t, key)?)?);
                }
            }
            "steps" => {
                let n: usize = nx(&mut t, key)?.parse().map_err(|_| "bad steps")?;
                let w: usize = nx(&mut t, key)?.parse().map_err(|_| "bad width")?;
                if w != KMAX + 1 {
                    return Err(format!("checkpoint holds {w} coefficients per series, this build {}", KMAX + 1));
                }
                steps.reserve(n);
            }
            "s" => {
                let (lo, hi, x0) = (pf(nx(&mut t, key)?)?, pf(nx(&mut t, key)?)?, pf(nx(&mut t, key)?)?);
                let mut coef = [[DD::ZERO; KMAX + 1]; 4];
                for f in 0..4 {
                    for j in 0..=KMAX {
                        coef[f][j] = pd(&mut t)?;
                    }
                }
                steps.push(StarStep { lo, hi, x0, coef });
            }
            _ => return Err(format!("unknown line {key}")),
        }
    }
    Ok(StarInfo { eps, cfg, steps, k, omega, pc, zc, alpha_c, mass, r_t, nodes, fnorm, converged })
}

/// the names of the fields in which two stars differ in any bit
pub fn diff(a: &StarInfo, b: &StarInfo) -> Vec<String> {
    let mut d = vec![];
    let bits = |x: f64| x.to_bits();
    let dd = |x: DD| (x.hi.to_bits(), x.lo.to_bits());
    let (ca, cb) = (&a.cfg, &b.cfg);
    if [ca.eps, ca.rs, ca.dmax, ca.plan_tol, ca.p_tail, ca.x_ratio, ca.tail, ca.cut_back].map(bits) != [cb.eps, cb.rs, cb.dmax, cb.plan_tol, cb.p_tail, cb.x_ratio, cb.tail, cb.cut_back].map(bits)
        || (ca.kt, ca.layout, ca.tailbc, ca.ext) != (cb.kt, cb.layout, cb.tailbc, cb.ext)
    {
        d.push("cfg".to_string());
    }
    if bits(a.eps) != bits(b.eps) {
        d.push("eps".into());
    }
    for (n, x, y) in [("k", a.k, b.k), ("omega", a.omega, b.omega), ("pc", a.pc, b.pc), ("zc", a.zc, b.zc), ("alpha_c", a.alpha_c, b.alpha_c), ("mass", a.mass, b.mass)] {
        if dd(x) != dd(y) {
            d.push(n.into());
        }
    }
    if bits(a.r_t) != bits(b.r_t) {
        d.push("r_t".into());
    }
    if a.nodes != b.nodes {
        d.push("nodes".into());
    }
    if a.converged != b.converged {
        d.push("converged".into());
    }
    if a.fnorm.iter().map(|&v| bits(v)).collect::<Vec<_>>() != b.fnorm.iter().map(|&v| bits(v)).collect::<Vec<_>>() {
        d.push("fnorm".into());
    }
    if a.steps.len() != b.steps.len() {
        d.push("steps.len".into());
    } else {
        let mut bad = 0usize;
        for (x, y) in a.steps.iter().zip(&b.steps) {
            let same = bits(x.lo) == bits(y.lo) && bits(x.hi) == bits(y.hi) && bits(x.x0) == bits(y.x0) && (0..4).all(|f| (0..=KMAX).all(|j| dd(x.coef[f][j]) == dd(y.coef[f][j])));
            if !same {
                bad += 1;
            }
        }
        if bad > 0 {
            d.push(format!("steps({bad} differ)"));
        }
    }
    d
}

/// writes through a temporary file and renames it, so a reader never sees a half-written checkpoint
pub fn save(path: &std::path::Path, i: &StarInfo) -> Result<(), String> {
    let tmp = path.with_extension("tmp");
    std::fs::write(&tmp, write(i)).map_err(|e| format!("write {}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("rename {}: {e}", path.display()))
}

pub fn load(path: &str) -> Result<StarInfo, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    read(&text)
}
