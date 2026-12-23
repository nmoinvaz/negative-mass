"""The size of conical_global's order-30 Taylor series at the starts of the end check of conical_kappa_ends.py (#203).

For record (1.5, 30000) it takes the continuation's state at several distances below the crossing and gives it to
  - `conical_global walkstate` (the crate's walker, as the end check does), and
  - conical_kappa_ends_range (the crate's own `taylor_coeffs`, `step_size` and `horner`), at order 30 and at lower orders.
Build the second once, from this directory:
  cargo build --release --manifest-path conical_kappa_ends_range/Cargo.toml
Run (about two minutes):
  python3 conical_kappa_ends_range.py > conical_kappa_ends_range_output.txt
"""
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_argv, sys.argv = sys.argv, [sys.argv[0]]
sys.path.insert(0, HERE)
import conical_kappa_ends as ke  # noqa: E402

sys.argv = _argv

RANGE_BIN = os.path.join(HERE, "conical_kappa_ends_range", "target", "release", "conical_kappa_ends_range")
RECORD = (1.5, 30000.0)
STARTS = (10, 30, 100, 300, 1000)
NEW_START = 1e-9
ORDERS = (30, 29, 28, 27, 26, 22, 18)
DBL_MAX = 1.7976931348623157e308


def range_tool(cap, orders):
    eta, F, g, x = cap
    cmd = [RANGE_BIN, repr(float(eta)), ke._hl(F), ke._hl(g), ke._hl(x)] + [str(k) for k in orders]
    p = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return [json.loads(line) for line in p.stdout.strip().splitlines()]


def log10_c30(abs_c):
    """log10 of |c_30| of field 2: read from the crate when finite, else the last finite order carried on at its last ratio |c_k/c_(k-1)|
    (the series grows as 1/R per order); with that ratio and that order"""
    v = [float(s) for s in abs_c]
    k = max(i for i, a in enumerate(v) if math.isfinite(a) and a > 0)
    ratio = v[k] / v[k - 1]
    return math.log10(v[k]) + (30 - k) * math.log10(ratio), ratio, k


def main():
    mpm = ke.mp()
    co = ke.coef_fns()
    rec = [r for r in ke.load_records() if r["fi"] == RECORD[0] and (r["c"][0] if isinstance(r["c"], list) else r["c"]) == RECORD[1]][0]
    j, x, st = ke.approach(RECORD[0], RECORD[1], rec["xstar"])
    r1, r2, s1, s2 = ke.classify_flow(co, mpm.mpf(rec["xstar"]), x, st)
    d0 = s2["kz"] / s2["eta_kappa"]
    new = max(100, int(mpm.ceil(mpm.mpf(NEW_START) / d0)))
    zs = sorted(set(STARTS + (new,)))
    o, res = ke.run_continuation(co, r2["end"], s2["F2"], d0, rtol="1e-12", capture=tuple(zs))
    eta_e = ke.end_eta(o)
    print(f"record F_inf={RECORD[0]} C={RECORD[1]:g}  end {o['end_label']}  eta_kappa={mpm.nstr(s2['eta_kappa'], 17)}  d0={mpm.nstr(d0, 5)}  "
          f"eta_end={mpm.nstr(eta_e, 17)}  end below the crossing by {mpm.nstr(s2['eta_kappa'] - eta_e, 4)}")
    print(f"largest finite double {DBL_MAX:.4e}; planner tolerance 1e-32, order 30, hmax 10 (WalkOpts::standard)")
    print()
    for z in zs:
        cap = res["caps"].get(z)
        if cap is None:
            print(f"start {z} d0: not reached")
            continue
        below = s2["eta_kappa"] - cap[0]
        p = subprocess.run([ke.CRATE_GLOBAL, "walkstate", repr(float(cap[0])), ke._hl(cap[1]), ke._hl(cap[2]), ke._hl(cap[3]), repr(float(eta_e) * (1 - 1e-6))],
                           capture_output=True, text=True)
        wj = json.loads(p.stdout.strip().splitlines()[-1])
        print(f"start {z} d0 = {mpm.nstr(below, 4)} below the crossing: walkstate outcome {wj['outcome']}, steps {wj['steps']}, x {wj['x']!r}, "
              f"kind {(wj['sing'] or {}).get('kind')}")
        f2 = float(cap[3])
        for t in range_tool(cap, ORDERS):
            line = f"    order {t['kt']:2d}: coefficients finite {str(t['coeff_finite']).lower():5s}"
            if not t["coeff_finite"]:
                line += f", first non-finite order per field {t['first_nonfinite_k']}"
            line += f"; largest finite |c| per field {t['max_abs_finite'][0]:.3e} {t['max_abs_finite'][1]:.3e} {t['max_abs_finite'][2]:.3e}"
            if t["coeff_finite"]:
                line += f"; step_size {t['h']} finite {str(t['h_ok']).lower()}, horner finite {str(t['horner_finite']).lower()}"
            print(line)
            if t["kt"] == ORDERS[0]:
                lg, ratio, k = log10_c30(t["abs_c"][2])
                sizes = f"F'' at the start {f2:.4e}; |c_k/c_(k-1)| = {ratio:.3e} at order {k} (1/distance = {1 / float(below):.3e}); log10|c_30| of F'' {lg:.1f}"
                print(f"        {sizes}; log10(3 F''^2 |c_30|) {lg + 2 * math.log10(abs(f2)) + math.log10(3):.1f} against log10 of the largest double {math.log10(DBL_MAX):.1f}")
        print()


if __name__ == "__main__":
    main()
