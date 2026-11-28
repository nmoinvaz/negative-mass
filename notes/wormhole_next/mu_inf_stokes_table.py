#!/usr/bin/env python3
"""The numbers of notes/wormhole_next/mu_inf_stokes.md from the raw records of issue #34 (negative-mass-raw, I34-mac).

Reads run_check.jsonl (controls K1 to K4 per M) and run_result.jsonl (zeros on the (r1, rtol) grid per M), applies the
criteria R0 to R3 of the raw README as declared, and prints the tables. Exit 1 if a declared control fails or R0 to R3
leave no usable M.

    python3 mu_inf_stokes_table.py [RAW_DIR]      (default ~/Source/negative-mass-raw/I34-mac)
"""
import json
import os
import re
import sys

raw = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Source/negative-mass-raw/I34-mac")
K4_TOL2 = {3: 1.5e-2, 5: 1e-3, 7: 1e-4}
R0_TOL, S_MAX = 1e-4, 5e-3


def records(name):
    p = os.path.join(raw, name)
    return [json.loads(line) for line in open(p)] if os.path.exists(p) else []


checks, results = {}, {}
for r in records("run_check.jsonl"):
    if not r["mutate"]:
        checks[r["M"]] = r
for r in records("run_result.jsonl"):
    results.setdefault(r["M"], []).append(r)

bad = 0
print("Controls (mu_inf_stokes.py check; one record per M, no mutation)")
lam2 = {}
for M in sorted(checks):
    for c in checks[M]["checks"]:
        print(f"  M {M}  {'PASS' if c['ok'] else 'FAIL'}  {c['tag']}  {c['text']}")
        bad += not c["ok"]
        if "lambda = 2" in c["tag"]:
            lam2[M] = abs(float(re.search(r"zero at (\S+)", c["text"]).group(1)) - 2.0)

print("\nZeros of the test field's determinant (boost sector) on the grid r1 x rtol")
mu, spread = {}, {}
for M in sorted(results):
    rows = results[M]
    valid = []
    for r in rows:
        z1, z2, zb = (r["zeros"][k] for k in ("zero1", "zero2", "boost"))
        ok = len(z1) == 1 and len(zb) == 1 and abs(zb[0]) < R0_TOL
        print(f"  M {M}  r1 {r['r1']:.2f}  rtol {r['rtol']:.0e}  zero1 {z1}  zero2 {z2}  boost {zb}  R0 {'ok' if ok else 'DROPPED'}")
        if ok:
            valid.append((z1[0], z2[0] if len(z2) == 1 else float("nan")))
    if valid:
        z1 = [v[0] for v in valid]
        mu[M] = sum(z1) / len(z1)
        spread[M] = (max(z1) - min(z1)) / 2
        z2 = [v[1] for v in valid]
        print(f"  M {M}: {len(valid)} of {len(rows)} grid points valid; zero1 mean {mu[M]:.7f}, half range {spread[M]:.1e}; "
              f"zero2 mean {sum(z2) / len(z2):.7f}")

print("\nResult (R1 to R3)")
final = None
for M in sorted(mu):
    note = []
    if spread[M] > S_MAX:
        note.append("not resolved (R1: half range above 5e-3)")
    if M in checks and not all(c["ok"] for c in checks[M]["checks"]):
        note.append("a control failed")
    if M not in checks:
        note.append("no control record")
    prev = M - 2 if (M - 2) in mu else None
    line = f"  M {M}: mu_M = {mu[M]:.7f}  integration half range S_M {spread[M]:.1e}  |mu_M + 1| = {abs(mu[M] + 1):.2e}"
    if prev is not None and M in lam2 and prev in lam2 and lam2[M] > 0:
        rho = lam2[prev] / lam2[M]
        E = abs(mu[M] - mu[prev]) / (rho - 1)
        line += f"  mu_M - mu_(M-2) = {mu[M] - mu[prev]:+.3e}  rho_c = {rho:.1f}  E_M = {E:.2e}"
        if not note:
            final = (M, mu[M], E, spread[M])
    print(line + ("   [" + "; ".join(note) + "]" if note else ""))
if final is None:
    print("  no M satisfies R0 to R3: mu_inf is not quoted")
    bad += 1
else:
    M, m, E, S = final
    verdict = "consistent with -1" if abs(m + 1) <= E + S else "excludes -1"
    print(f"\n  mu_inf = {m:.6f} +- {E + S:.1e} (truncation estimate E_M = {E:.1e} calibrated on the lambda = 2 control, "
          f"plus integration half range S_M = {S:.1e}; M = {M}); |mu_inf + 1| = {abs(m + 1):.1e}: {verdict}")
sys.exit(1 if bad else 0)
