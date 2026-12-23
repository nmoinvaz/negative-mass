//! conical_kappa_ends_range: the size of the crate's Taylor series of the conical equation at a state, and whether the
//! walker's first step is finite (#203).
//!   series_range X0 F F1 F2 [KT ...]   states as hi:lo; one JSON line per order KT (default 30)
//! It repeats the first step of `conical_global::walk::walk` with the crate's own `taylor_coeffs`, `step_size` and `horner`, and
//! reports which of the three finiteness tests of that step fails.
use conical_global::model::{conical, Mutation};
use multishoot::lane::DV;
use multishoot::taylor::{all_finite, step_size};
use multishoot::{horner, Equations, Fl, Plan, Work, DD};

fn pd(s: &str) -> DD {
    let (a, b) = s.split_once(':').unwrap();
    DD { hi: a.parse().unwrap(), lo: b.parse().unwrap() }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let x0: f64 = args[0].parse().unwrap();
    let s0 = [pd(&args[1]), pd(&args[2]), pd(&args[3])];
    let kts: Vec<usize> = if args.len() > 4 { args[4..].iter().map(|s| s.parse().unwrap()).collect() } else { vec![30] };
    let eq = conical(Mutation::default());
    let gl = [DV::splat(DD::from_f64(1.0))];
    for kt in kts {
        let plan = Plan { kt, tol: 1e-32, hmax: 10.0 };
        let mut w = Work::<DV, 1>::new(3, 0, kt);
        for f in 0..3 {
            w.c[f][0] = Fl::splat(s0[f]);
        }
        eq.taylor_coeffs(x0, &gl, &mut w);
        let mut first_bad: [Option<usize>; 3] = [None; 3];
        let mut max_abs = [0.0f64; 3];
        let mut max_k = [0usize; 3];
        let mut abs_c: Vec<Vec<String>> = Vec::new();
        for f in 0..3 {
            let mut row = Vec::new();
            for k in 0..=kt {
                let c = w.c[f][k].get(0).hi;
                row.push(format!("{:.3e}", c.abs()));
                if !all_finite(&w.c[f][k]) {
                    first_bad[f] = first_bad[f].or(Some(k));
                } else if c.abs() > max_abs[f] {
                    max_abs[f] = c.abs();
                    max_k[f] = k;
                }
            }
            abs_c.push(row);
        }
        let coeff_ok = first_bad.iter().all(|b| b.is_none());
        let (h, h_ok, horner_ok) = if coeff_ok {
            let h = step_size(&w, &plan);
            let ok = h.is_finite() && h > 0.0;
            let hd = DD::from_f64(h);
            let horner_ok = ok && (0..3).all(|f| all_finite(&horner(&w.c[f][..=kt], hd)));
            (h, ok, horner_ok)
        } else {
            (f64::NAN, false, false)
        };
        let fb = format!("[{}]", first_bad.iter().map(|b| b.map_or("null".to_string(), |k| k.to_string())).collect::<Vec<_>>().join(", "));
        let q = |v: &Vec<String>| format!("[{}]", v.iter().map(|s| format!("\"{}\"", s)).collect::<Vec<_>>().join(", "));
        println!(
            "{{\"kt\": {}, \"x0\": {:e}, \"coeff_finite\": {}, \"first_nonfinite_k\": {}, \"max_abs_finite\": [{:.4e}, {:.4e}, {:.4e}], \"max_abs_k\": [{}, {}, {}], \"h\": \"{:.4e}\", \"h_ok\": {}, \"horner_finite\": {}, \"abs_c\": [{}, {}, {}]}}",
            kt, x0, coeff_ok, fb, max_abs[0], max_abs[1], max_abs[2], max_k[0], max_k[1], max_k[2], h, h_ok, horner_ok, q(&abs_c[0]), q(&abs_c[1]), q(&abs_c[2])
        );
    }
}
