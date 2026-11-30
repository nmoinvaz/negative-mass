#!/usr/bin/env python3
"""Acceptance table of issue #365 from the stored raw output.  Exits 1 when a criterion or a check row fails.

    cd notes/wormhole_next && python3 ghost_indep_table.py [--raw=DIR]       (DIR = negative-mass-raw/I365-mac)

Every number is read from the jsonl and json files of the raw folder; the only constants are the section 1.3 values of mu_0
and #350's two zeros (its closing comment, copied to ref/350_closing_comments.txt), used for the comparison.
"""
import glob
import json
import os
import sys

RAW = os.path.expanduser("~/Source/negative-mass-raw/I365-mac")
for arg in sys.argv[1:]:
    if arg.startswith("--raw="):
        RAW = os.path.expanduser(arg[6:])
LOG, ZER = os.path.join(RAW, "logs"), os.path.join(RAW, "zeros")

# #350, comment IC_kwDOVS6Vqs8AAAABsK_bAw (2026-11-29), 'Located zeros', Im > 0 member, wide B0.
REF350 = {4: complex(-0.640689550604, 0.863581773322), 5: complex(-1.250319846341, 0.784632275012)}
BAR_350 = 1e-6
K8_FACTOR = 10.0
fails = []
lines = []


def out(s=""):
    lines.append(s)
    print(s)


def load(name):
    p = os.path.join(LOG, name)
    return json.load(open(p))["results"] if os.path.exists(p) else None


def events(tag, ev):
    p = os.path.join(ZER, tag + ".jsonl")
    return [r for r in map(json.loads, open(p)) if r.get("ev") == ev] if os.path.exists(p) else []


def verdict(ok, row):
    if not ok:
        fails.append(row)
    return "pass" if ok else "FAIL"


out("# Issue #365: acceptance table (numerical evidence, float64, own solver)")
out()
out("## 1. Checks of the solver (logs/*.json); first runs that failed are in the README, section 7, with their numbers")
out("K1 is six or seven rows per run: only the worst value over its bar is shown. A failing row counts once per (D, check).")
out("| run | check | value | bar | verdict |")
out("|---|---|---|---|---|")
runs = [("ctl_D4_kf63.json", "D 4, kf 63, u0 0.1 K 40"), ("ctl_D5_kf47.json", "D 5, kf 47, u0 0.1 K 40 (declared)"),
        ("ctl_D6_kf47.json", "D 6, kf 47, u0 0.1 K 40 (declared)"), ("ctl_D10_kf47.json", "D 10, kf 47, u0 0.1 K 40 (declared)"),
        ("ctl_D5_kf47_u02.json", "D 5, kf 47, u0 0.2 K 60 (post hoc, A6)"), ("ctl_D6_kf47_u02.json", "D 6, kf 47, u0 0.2 K 60 (post hoc, A6)"),
        ("ctl_D10_kf47_u02.json", "D 10, kf 47, u0 0.2 K 60 (post hoc, A6)"),
        ("chk_K1245_D4_kf63_shift.json", "D 4, kf 63, box count and planted zero"), ("chk_K6_kf63_shift.json", "flat D 5"),
        ("chk_K69_kf63.json", "flat D 5")]
failed = {}
for name, label in runs:
    res = load(name)
    if res is None:
        out("| %s | (missing) | | | FAIL |" % label)
        failed[(label, "missing")] = name
        continue
    D = json.load(open(os.path.join(LOG, name)))["args"]["D"]
    k1 = [r for r in res if r["id"] == "K1"]
    rows = []
    if k1 and name.startswith("ctl_"):
        w = max(k1, key=lambda r: r["value"] / float(r["bar"]))
        rows.append(dict(id="K1", what="%d rows, worst: %s" % (len(k1), w["what"][:40]), value=w["value"], bar=w["bar"],
                         ok=all(r["ok"] for r in k1)))
    for r in res:
        if r["id"] == "K1" or (name == "chk_K69_kf63.json" and r["id"] == "K6"):
            continue
        if name == "chk_K1245_D4_kf63_shift.json" and r["id"] not in ("K4", "K5"):
            continue
        if name == "chk_K1245_D4_kf63_shift.json" and r["id"] == "K4" and "count" not in r["what"]:
            continue
        rows.append(r)
    for r in rows:
        if not r["ok"]:
            failed.setdefault((D, r["id"], r["what"][:50]), "%s: %.3e against %s" % (label, r["value"], r["bar"]))
        out("| %s | %s %s | %.3e | %s | %s |" % (label, r["id"], r["what"][:62], r["value"], r["bar"], "pass" if r["ok"] else "FAIL"))
for k, v in failed.items():
    fails.append("check D %s %s (%s)" % (k[0], k[1], v))
out()

out("## 2. K7: spread of a zero over solver choices (a spread over choices, not an enclosure; bar 1e-7)")
out("| D | l | zero (base) | variations used | spread | verdict |")
out("|---|---|---|---|---|---|")
zeros = {}
for D, tag in ((4, "D4_l2_kf63_k7_a"), (5, "D5_l2_kf47_k7_a")):
    k7 = [r for r in events(tag, "k7")]
    sp = events(tag, "k7_spread")
    last = {r["name"]: r for r in k7}
    used = [r for r in last.values() if r["used"]]
    base = complex(*last["base"]["z"])
    zeros[D] = base
    spread = sp[-1]["spread"] if sp else float("nan")
    out("| %d | 2 | %.12f %+.12f i | %d of %d | %.2e | %s |" % (D, base.real, base.imag, len(used), len(last), spread,
                                                         verdict(spread <= 1e-7, "K7 D%d" % D)))
    for r in last.values():
        if not r["used"]:
            out("|  |  | not used: %s (horizon tail %.1e > 1e-12) | | | |" % (r["name"], r["tail"]))
out()

out("## 2b. Searches (box = Re range x |Im| < 0.9118, which is omega/2 at D = 4 but not at D = 5 where omega/2 = 0.9751; counts by the winding of the box edge, refinement by Muller)")
out("| search | box | zeros in the upper half | unresolved cells | evaluations | max horizon tail |")
out("|---|---|---|---|---|---|")
boxes = [("pilot_D4_l0_find", "D 4, l = 0, kf 63", "(-0.5, -0.2)"), ("D4_l2_kf63_find_a", "D 4, l = 2, kf 63", "(-0.70, -0.40)"),
         ("D4_l1_kf63_find_a", "D 4, l = 1, kf 63", "(-1.9, 0.1)"), ("D5_l2_kf47_find_a", "D 5, l = 2, kf 47", "(-2.0, -0.5)")]
for tag, label, box in boxes:
    dn = events(tag, "done")
    zs = events(tag, "zero")
    if not dn:
        out("| %s | %s | (not finished) | | | |" % (label, box))
        fails.append("search " + tag)
        continue
    zt = "; ".join("%.10f %+.10f i" % (z["re"], z["im"]) for z in zs) or "none"
    out("| %s | %s | %s | %d | %d | %.1e |" % (label, box, zt, len(dn[-1]["bad"]), dn[-1]["neval"], dn[-1]["maxtail"]))
    if dn[-1]["bad"]:
        fails.append("search %s: unresolved cells" % tag)
out("Not searched: l = 1 left of Re = -1.9 at D = 4; l = 2 at D = 4 outside Re in (-0.70, -0.40); l = 1 at D = 5; D = 6 and 10; "
    "D = 5 for 0.9118 < |Im| < 0.9751; the strip Im > omega/2.")
out()
out("Real axis (signed smallest singular value of the matching matrix; a sign change with both neighbors below 1e-10 is f64 noise, README A5):")
out("| scan | grid | resolved (|sigma| >= 1e-10) down to | sign changes with a resolved bracket |")
out("|---|---|---|---|")
for tag, label in (("D4_l1_kf63_real", "D 4, l = 1, kf 63"), ("D4_l2_kf63_real", "D 4, l = 2, kf 63")):
    path = os.path.join(ZER, tag + ".jsonl")
    sc = sorted([json.loads(l) for l in open(path) if '"scan"' in l], key=lambda r: -r["mu"])
    res = [r["mu"] for r in sc if abs(r["sigma"]) >= 1e-10]
    nres = sum(1 for a, b in zip(sc, sc[1:]) if a["sigma"] * b["sigma"] < 0 and max(abs(a["sigma"]), abs(b["sigma"])) >= 1e-10)
    out("| %s | %.2f to %.2f | %.2f | %d |" % (label, sc[0]["mu"], sc[-1]["mu"], min(res), nres))
out()

out("## 3. K8: the l term scaled by 1.001 must move the zero by more than %g times the K7 spread" % K8_FACTOR)
k8 = events("D4_l2_kf63_k8", "k7")
sp4 = events("D4_l2_kf63_k7_a", "k7_spread")[-1]["spread"]
if k8:
    z8 = complex(*k8[-1]["z"])
    moved = abs(z8 - zeros[4])
    out("moved %.3e = %.3g times the D = 4 K7 spread %.2e: %s" % (moved, moved / sp4, sp4,
                                                                  "fires" if verdict(moved > K8_FACTOR * sp4, "K8") == "pass" else "DOES NOT FIRE"))
else:
    out("not run")
    fails.append("K8")
out()

out("## 4. Mutations: each must make its check fail (a mutation 'fires' when some row of its run fails)")
out("| run | mutation | rows failing | fires |")
out("|---|---|---|---|")
for p in sorted(glob.glob(os.path.join(LOG, "mut_*.json"))):
    d = json.load(open(p))
    name = os.path.basename(p)[:-5]
    bad = [r for r in d["results"] if not r["ok"]]
    invalid = "INVALID" in name
    fire = bool(bad)
    out("| %s | %s | %d of %d | %s |" % (name, ",".join(d["args"]["mutate"] or []), len(bad), len(d["results"]),
                                       "invalid run (cache without the mutation), not counted" if invalid else ("yes" if fire else "NO")))
    if not invalid and not fire:
        fails.append("mutation " + name)
if not os.path.exists(os.path.join(LOG, "mut_lscale_K6_nopreload.json")):
    out("| mut_lscale_K6_nopreload | lscale=1.01 | (not finished when this table was made) | open |")
out()

out("## 5. Comparison with #350 (its table read only after both zeros here existed), bar %g" % BAR_350)
out("| D | l | this run | #350 | difference | verdict |")
out("|---|---|---|---|---|---|")
for D in (4, 5):
    d = abs(zeros[D] - REF350[D])
    out("| %d | 2 | %.12f %+.12f i | %.12f %+.12f i | %.2e | %s |" % (D, zeros[D].real, zeros[D].imag, REF350[D].real, REF350[D].imag, d,
                                                                 verdict(d <= BAR_350, "#350 D%d" % D)))
out()
out("exit %d (%d failing rows)" % (1 if fails else 0, len(fails)))
for f in fails:
    out("  FAIL: " + f)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ghost_indep_output.txt"), "w").write("\n".join(lines) + "\n")
sys.exit(1 if fails else 0)
