"""The crate end check of conical_kappa_ends.py (#203) at a lower Taylor order (conical_offgrid.md section 12.4, second amendment).

From the rows of the run of record (they hold the check's start states, `crate_in`), for k the largest order <= 27 whose first step is finite from 100 d0 at
the hardest record (the smallest d0):
  1. the first step of the crate's series at 100 d0 of the hardest record, orders 30 down to 6 (the crate's taylor_shift panics below 6; conical_kappa_ends_range, the crate's own functions)
  2. order k against order 30 at the start the run used, on every record where order 30 ran: the same a3->0 within END_TOL, and the largest difference
  3. the crate's mutations at order k and at order 30 on the same starts: how many records the check fails on
  4. the check at order k from 100 d0 on every record with an a3->0 end, and why the others have none
Build the range tool once (cargo build --release --manifest-path conical_kappa_ends_range/Cargo.toml), then from this directory:
  python3 conical_kappa_ends_order.py ROWS_A.jsonl,ROWS_B.jsonl [--steps=1,2,3,4] > conical_kappa_ends_order_output.txt
--steps=1 only chooses k.
"""
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, [sys.argv[0]]
import conical_kappa_ends as ke  # noqa: E402

sys.argv = _argv

RANGE_BIN = os.path.join(HERE, "conical_kappa_ends_range", "target", "release", "conical_kappa_ends_range")
ORDERS = (30,) + tuple(range(27, 5, -1))
K_MAX = 27
MUTATIONS = ("plant-locator", "n-drift", "eq-coeff")
ULP_FRAC = 1e-3


def d0_of(r):
    return float(r["kz"]) / float(r["eta_kappa"])


def first_step(args, orders):
    p = subprocess.run([RANGE_BIN] + list(args) + [str(k) for k in orders], capture_output=True, text=True, check=True)
    return {t["kt"]: t for t in (json.loads(ln) for ln in p.stdout.strip().splitlines())}


def finite_step(t):
    return bool(t["coeff_finite"] and t["h_ok"] and t["horner_finite"] and float(t["h"]) > 0)


def subset_file(rows):
    with tempfile.NamedTemporaryFile("w", suffix=".jsonl", delete=False) as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    return fh.name


def quiet(_):
    pass


def main(argv):
    paths = [p for p in argv[0].split(",") if p]
    steps_on = {int(v) for v in next((a[8:] for a in argv[1:] if a.startswith("--steps=")), "1,2,3,4").split(",")}
    rows = ke.read_rows(paths)
    a3 = {k: r for k, r in rows.items() if (r.get("cont") or {}).get("end_label") == "a3->0" and r.get("crate_in")}
    print(f"rows {len(rows)}, with an a3->0 end and stored crate starts {len(a3)}")
    hard_key = min(a3, key=lambda k: d0_of(a3[k]))
    hard = a3[hard_key]
    st = hard["crate_in"]["starts"]["100"]
    print(f"\n1. hardest record F_inf={hard_key[0]:g} C={hard_key[1]:g}: d0 {d0_of(hard):.3e}, 100 d0 = {st['below']} below the crossing, "
          f"end {hard['crate_in']['end_dist']} below it; start state {st['args']}")
    steps = first_step(st["args"], ORDERS)
    ok_orders = []
    for k in ORDERS:
        t = steps[k]
        fin = finite_step(t)
        if fin and k <= K_MAX:
            ok_orders.append(k)
        print(f"   order {k:2d}: coefficients finite {str(t['coeff_finite']).lower():5s} step_size {t.get('h')!r:24} finite {str(t.get('h_ok')).lower():5s} "
              f"horner finite {str(t.get('horner_finite')).lower():5s}  first step finite {str(fin).lower()}")
    k = max(ok_orders) if ok_orders else None
    print(f"   k = {k} (the largest order <= {K_MAX} whose first step is finite)")
    if k is None:
        return 1
    if steps_on == {1}:
        return 0

    if steps_on & {2, 3}:
        sub = {key: r for key, r in a3.items() if (r.get("crate") or {}).get("outcome") != "not applicable"}
        tmp = subset_file(sub.values())
    if 2 in steps_on:
        print(f"\n2. order {k} against order 30 at the run's start, on the {len(sub)} records where order 30 ran")
        for order in (30, k):
            lines = ke.crate_pass([tmp], order, "dz", None, out=quiet)
            bad = [(l["fi"], l["c"], l["outcome"], l["agree"]) for l in lines if not l["agree"]]
            d30 = max((l.get("d30", 0.0) for l in lines), default=0.0)
            print(f"   order {order}: a3->0 within {ke.END_TOL:.0e} of the continuation's end on {sum(1 for l in lines if l['agree'])} of {len(lines)}; "
                  f"largest difference from order 30's stored end {d30:.2e}; failing {bad}")
    if 3 in steps_on:
        print(f"\n3. the crate's mutations on the same starts: records the check fails on, of {len(sub)}")
        print("   `series-coeff` and `match-sign` do not act in walkstate")
        for order in (30, k):
            for m in MUTATIONS:
                lines = ke.crate_pass([tmp], order, "dz", m, out=quiet)
                nf = sum(1 for l in lines if not l["agree"])
                print(f"   order {order} --mutate={m}: fails the check on {nf} of {len(lines)}; outcomes {dict(Counter(l['outcome'] for l in lines))}; "
                      f"largest end shift {max((l.get('d30', 0.0) for l in lines), default=0.0):.2e}")

    if 4 not in steps_on:
        return 0
    print(f"\n4. the check at order {k} from 100 d0, on the {len(a3)} records with an a3->0 end")
    lines = ke.crate_pass(paths, k, "100", None, out=quiet)
    cnt = Counter()
    unchecked = []
    for l in lines:
        r = a3[(l["fi"], l["c"])]
        x0 = float(r["crate_in"]["starts"]["100"]["args"][0])
        ulp_ratio = math.ulp(x0) / float(l["below"])
        placeable = ulp_ratio <= ULP_FRAC
        vac = bool(l.get("vacuous"))
        if l["agree"] and placeable and not vac:
            cat = "checked"
        elif l["agree"] and not vac:
            cat = "agrees, start not placeable"
        elif l["agree"]:
            cat = "agrees, end inside the bar"
        else:
            cat = f"fails: {l['outcome']}"
        cnt[cat] += 1
        if cat != "checked":
            unchecked.append((l["fi"], l["c"], cat, l["below"], l["end_dist"], f"{ulp_ratio:.1e}", l["outcome"], l["kind"]))
    for cat, n in sorted(cnt.items(), key=lambda kv: -kv[1]):
        print(f"   {n:4d}  {cat}")
    print(f"   start placeable: ulp(x0) <= {ULP_FRAC:g} x (100 d0); end inside the bar: end below the crossing by less than {ke.END_TOL:g} max(1, eta_e)")
    print(f"   no independent check on {len(unchecked)} of {len(a3)} (of 126 records: {126 - len(a3)} without an a3->0 end)")
    print("   | F_inf | C | class | 100 d0 below | end below | ulp/(100 d0) | outcome | kind |")
    print("   |---|---|---|---|---|---|---|---|")
    for u in unchecked:
        print("   | " + " | ".join(str(v) for v in (u[0], f"{u[1]:g}") + u[2:]) + " |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
