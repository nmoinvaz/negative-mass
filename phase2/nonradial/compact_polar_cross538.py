#!/usr/bin/env python
"""#538: s1's root at alpha_0 = 1.012575 and boxes that straddle the cut Re s = 0.

Imports #527's script (compact_polar_cross527, which imports #520's) unchanged and patches its module globals: the star (A0), the anchor, the history
(four roots: 1.0128, 1.01265, 1.0125, 1.0122), the star labels (four, five or six decimals) and the raw folder (R538).
Environment: scripts/env538.sh of the raw folder.

  merge                         runs/hist538.json: the four accepted roots around 1.012575, with the sha256 of the files they come from
  star [--mutate=star_label]    #527's S0 and S0b at 1.012575 (w against the cubic through w at the four history stars; alpha_c of the snapshot)
  plant --case=pos|neg --noscan #527's planted restart (the secant alone from a start 3e-5 + 1e-5 i off the planted zero), at 1.012575
  strad --keys=...              job lines (lists file) of the straddling boxes: plain, misplant, reverse runs (and principal for the development box)
  stradcheck [--keys=...]       L0 (w of the log), L1 (check3: planted difference 1 / 0 / -1), L2 (continuity; the principal run fires), L3 (expected count)
  real [--alpha= --offset=]     the root: the secant alone from the cubic start (scan off), then #520's 11 variants; P1, P3, F7 (and R1 where the star is a history node)
  final                         the sign of Re s of the root, the bracket it leaves, the counts of N and W against the root, written to runs/final538.json
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R538 = os.environ.get("R538") or os.path.expanduser("~/Source/negative-mass-raw/I538-rpi5")
for _k in ("R538", "R527", "R520", "R517"):
    os.environ[_k] = R538
HIST_JSON = os.path.join(R538, "runs", "hist538.json")
os.environ.setdefault("BRANCH520_HISTORY", HIST_JSON)

import compact_polar_cross527 as X                    # noqa: E402
from compact_polar_cross538_winding import tag6       # noqa: E402

R, D, O, F, T, CP, B, say = X.R, X.D, X.O, X.F, X.T, X.CP, X.B, X.say

A0 = 1.012575                                         # the star
ANCH = 1.01265                                        # the history star above it
HIST_ALPHAS = (1.0128, 1.0122, 1.01265, 1.0125)       # the last is the one the predictor reflects about (predict_sign); 1.01265 and 1.0125 are equally near
W_ALPHAS = (1.0128, 1.01265, 1.0125, 1.0122)
X.A0, X.ANCH, X.HIST_JSON, X.HIST_ALPHAS, X.W_ALPHAS, X.tag = A0, ANCH, HIST_JSON, HIST_ALPHAS, W_ALPHAS, tag6
tag = tag6

SRC = {1.0128: ("src520", "refine_track.json"), 1.01265: ("src527", "polish527.json"), 1.0125: ("src520", "refine_track.json"), 1.0122: ("src520", "refine_track.json")}
BAR_STEP_PHASE = 0.45                                 # winding2's own continuity bar on the planted count
BAR_R1 = 1e-8                                         # a polished root at a history star against the stored root
MUTATE = None

# the boxes, fixed here before any real reading.  Re s edges are asymmetric so that the cut Re s = 0 never falls on a point of the step grid (t = 13/23 or 26/41 of the top and
# bottom edges); Im s in the range of #527's localization boxes (its lowest edge is 0.0047 above the branch height 1 - w = 0.3138)
Y0, Y1 = 0.3185, 0.3235
BOXES = {
    "dev": dict(alpha=1.0119, x0=-2.0e-6, x1=2.6e-6, y0=Y0, y1=Y1, exp=0, why="development box: no zero known in it (s1 at 1.0119 is -2.2859e-3 + 0.32872612i)"),
    "K1": dict(alpha=1.01265, x0=-1.5e-4, x1=2.6e-4, y0=Y0, y1=Y1, exp=1, why="known root +1.3569e-4 + 0.32108883i (#527)"),
    "K2": dict(alpha=1.0125, x0=-1.5e-4, x1=2.6e-4, y0=Y0, y1=Y1, exp=1, why="known root -5.9659e-5 + 0.32274851i (#520)"),
    "N": dict(alpha=A0, x0=-2.0e-6, x1=2.6e-6, y0=Y0, y1=Y1, exp=None, why="covers |Re s| < 1e-6; counts 1 iff the root of `real` lies in it"),
    "W": dict(alpha=A0, x0=-1.5e-4, x1=2.6e-4, y0=Y0, y1=Y1, exp=None, why="holds the predicted root; counts 1 iff the root of `real` lies in it"),
}
WIN6 = "timeout 14400 $PY -u $NR/compact_polar_cross538_winding.py"


def box_name(k):
    return f"strad_{k}_a{tag(BOXES[k]['alpha'])}"


def box_cmd(k):
    b = BOXES[k]
    px, py = b["x0"] + 0.25 * (b["x1"] - b["x0"]), b["y1"] - 0.25 * (b["y1"] - b["y0"])
    return (f"{WIN6} 2 {b['x0']:.6e} {b['x1']:.6e} {b['y1']:.6f} --y0={b['y0']:.6f} --star=a{tag(b['alpha'])} --plant={px:.9e},{py:.6f} --cachedir=$R538/cache_strad")


def sha(path):
    return X.sha(path)


# ---------------------------------------------------------------------------------------------------------------
# merge
# ---------------------------------------------------------------------------------------------------------------
def accepted538():
    out = {}
    for al, (d, f) in SRC.items():
        tr = json.load(open(os.path.join(R538, "runs", d, f)))
        st = [s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - al) < 1e-9]
        assert len(st) >= 1, (al, d, f)
        out[al] = (complex(*st[-1]["s"]), f"{d}/{f}")
    return out


def cmd_merge(a):
    acc = accepted538()
    stars = [dict(alpha=al, s=[z.real, z.imag], ok=True, source=f, source_sha256=sha(os.path.join(R538, "runs", f))) for al, (z, f) in sorted(acc.items())]
    assert len(stars) == 4
    json.dump(dict(note="the four accepted roots of s1 around alpha_0 = 1.012575: #520 at 1.0128, 1.0125, 1.0122 and #527's polished root at 1.01265", stars=stars), open(HIST_JSON, "w"), indent=1)
    for s in stars:
        say(f"alpha_0 = {s['alpha']:.5f}: s = {s['s'][0]:+.10e} {s['s'][1]:+.12e}i  from {s['source']}")
    return 0


def roots():
    return {s["alpha"]: complex(*s["s"]) for s in json.load(open(HIST_JSON))["stars"]}


# ---------------------------------------------------------------------------------------------------------------
# strad: job lines and checks
# ---------------------------------------------------------------------------------------------------------------
def cmd_strad(a):
    txt = ""
    for k in a.keys.split(","):
        n, c = box_name(k), box_cmd(k)
        txt += f"{n}|{c}\n{n}_m_misplant|{c} --mutate=misplant\n{n}_m_reverse|{c} --mutate=reverse\n"
        if k == "dev":
            txt += f"{n}_m_principal|{c.replace('timeout 14400', 'timeout 7200')} --mutate=principal\n"
        b = BOXES[k]
        say(f"{n}: alpha_0 {b['alpha']}, Re s in [{b['x0']:.3e}, {b['x1']:.3e}], Im s in [{b['y0']}, {b['y1']}]  ({b['why']})")
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


STEP_RE = re.compile(r"max phase step ([0-9.]+) rad")


def log_info(name):
    lf, rf = os.path.join(R538, "logs", name + ".log"), os.path.join(R538, "done", name + ".rc")
    if not (os.path.exists(lf) and os.path.exists(rf)):
        return None
    t = open(lf).read()
    st = [float(x) for x in STEP_RE.findall(t)]
    return dict(rc=open(rf).read().strip(), maxstep=max(st) if st else None, n=len(st))


def expected_count(k, mutate):
    """the count a box must show: the known root's for dev, K1, K2; for N and W one iff the root of `real` lies in the box"""
    b = BOXES[k]
    exp = b["exp"]
    if exp is None:
        rf = os.path.join(R538, "runs", "real538.json")
        if not os.path.exists(rf):
            return None, "root of `real` not read yet"
        rec = json.load(open(rf))["stars"][0]
        z = complex(*rec["s"])
        exp = int(b["x0"] < z.real < b["x1"] and b["y0"] < z.imag < b["y1"])
        why = f"root {z.real:+.9e} {z.imag:+.10f}i " + ("inside" if exp else "outside")
    else:
        why = b["why"]
    return exp + (1 if mutate == "exp_off" else 0), why


def stradcheck(keys, mutate):
    out, cnt = [], {}
    for k in keys:
        b, name = BOXES[k], box_name(k)
        w_al = {"wrong_w": 1.0122 if b["alpha"] != 1.0122 else 1.0125}.get(mutate, b["alpha"])
        w_exp = X.w_of(CP.SNAP, w_al)[0]
        w = X.log_w(name)
        out.append((f"L0 {name}", w is not None and abs(w - w_exp) <= X.W_BAR, f"|w in the log - w of the snapshot| {abs(w - w_exp) if w is not None else float('nan'):.2e} (bar {X.W_BAR:g})"))
        ok, msg, n = R.check3(name, 2 if mutate == "need2" else 1)
        out.append((f"L1 {name}", ok, msg))
        li = log_info(name)
        steps = li["maxstep"] if li else None
        out.append((f"L2 {name} continuity: largest accepted phase step of the plain run", steps is not None and steps <= BAR_STEP_PHASE,
                    f"max phase step {steps} rad (bar {BAR_STEP_PHASE}, winding2's own)"))
        if k == "dev":
            plain = R.read_log(name)
            if mutate == "principal_log":                # the plain log read as the principal run: the check must fail
                pi, pr = li, plain
            else:
                pi, pr = log_info(name + "_m_principal"), R.read_log(name + "_m_principal")
            if pi is None or pr is None or plain is None:
                out.append((f"L2b {name} the principal-branch factor breaks the box", False, "NOT RUN"))
            else:
                diff = pr["w"] is not None and plain["w"] is not None and abs(pr["w"] - plain["w"]) > R.BAR_COUNT
                broke = pi["rc"] == "1" or (pi["rc"] == "0" and ((pi["maxstep"] or 0) > BAR_STEP_PHASE or diff))
                out.append((f"L2b {name} the principal-branch factor breaks the box", bool(broke),
                            f"principal run rc {pi['rc']} (1 = planted check failed), max phase step {pi['maxstep']}, count {pr['w']} against plain {plain['w']}"))
        e, why = expected_count(k, mutate)
        cnt[k] = n
        if e is None:
            out.append((f"L3 {name} expected count", False, why))
        else:
            out.append((f"L3 {name} count against the expected {e} ({why})", ok and n == e, f"count {n}, expected {e}"))
    return out, cnt


def cmd_stradcheck(a):
    """L0 the star of the box is the one labeled (w of the log within 1e-8 of the snapshot's); L1 check3 (plain rc 0, integer count, planted difference 1; misplant rc 1, 0; reverse rc 1, -1);
    L2 no accepted phase step above 0.45 rad in the plain run, and (dev box) the principal-branch run fires; L3 the count is the expected one (dev 0, K1 and K2 1, N and W: 1 iff the root
    lies inside).  Mutations: wrong_w (compares with another star's snapshot), need2 (planted difference 2), principal_log (the plain log read as the principal run), exp_off (expected + 1)"""
    keys = a.keys.split(",")
    out, cnt = stradcheck(keys, a.mutate)
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} straddling-box checks pass; counts {cnt}" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# real: the root at 1.012575
# ---------------------------------------------------------------------------------------------------------------
def cmd_real(a):
    """the secant alone (scan off) from the start, then the 11 variants at the root.  Start: the cubic through the four history roots (alpha_0 not a history star), or a history
    root plus --offset (a development run at a history star).  Checks P1 (bars), P3 (star identity), F7 (variants), R1 (at a history star: the root against the stored one, 1e-8).
    Mutations: variant_noop (the variants change nothing: F7 fires), ref_off (the stored root moved by 1e-7: R1 fires), start_far (the start P4 compares with moved by 1e-3)"""
    al = a.alpha or A0
    rt = roots()
    hist = [(x, rt[x]) for x in HIST_ALPHAS]
    node = [x for x in rt if abs(x - al) < 1e-9]
    if a.start:                                      # the fallback: the first moment of the straddling box W
        g = complex(*(float(x) for x in a.start.split(",")))
    elif node:
        assert a.offset, "a history star needs --offset"
        off = complex(*(float(x) for x in a.offset.split(",")))
        g = rt[node[0]] + off
    else:
        g = B.predict4(hist, al)
    say(f"real: alpha_0 = {tag(al)}, start {g.real:+.9e} {g.imag:+.12e}i" + (f" (stored root {node[0]} + offset)" if node else " (the cubic through " + ", ".join(f"{x}" for x in HIST_ALPHAS) + ")"))
    t = time.time()
    rec, P = R.attempt(2, al, g, None, None, a.limit, False, scan=False)
    z = complex(*rec["s"])
    rec.update(alpha=al, start=[g.real, g.imag], from_nodes=bool(node))
    say(f"s = {z.real:+.12e} {z.imag:+.14e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  moved {abs(z - g):.2e}  ({time.time() - t:.0f} s)")
    if rec["status"] == "converged" and rec["bars"]:
        CP._cache.clear()
        vs, done = F.limited(lambda: T.run_variants(rec["spec"], 2, z, "variant_noop" if a.mutate == "variant_noop" else None), a.limit)
        if done:
            rec["variants"] = vs
            rec["class"], rec["spread"] = T.classify(rec["s"], vs, None)
            say(f"  class {rec['class']}, spread over the variants {rec['spread']:.2e} (bar {T.BAR_SPREAD:g})")
        else:
            say("  the variants passed the limit")
    rec["box"], rec["count"] = [0.0, 0.0, 0.0, 0.0], None
    out = [c for c in X.polish_checks(rec, None) if not c[0].startswith("P2")]
    if not node and not a.start:
        ref4 = g + (1e-3 if a.mutate == "start_far" else 0)
        out.append(("P4 the root lies within 2e-4 of the cubic start (the zero followed from 1.0125 and 1.01265, not another)", abs(z - ref4) <= 2e-4, f"|s - start| {abs(z - ref4):.2e} (bar 2e-4)"))
    if node:
        ref = rt[node[0]] + (1e-7 if a.mutate == "ref_off" else 0)
        out.append(("R1 the root at a history star against the stored root", abs(z - ref) <= BAR_R1, f"|s - stored| {abs(z - ref):.2e} (bar {BAR_R1:g})"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} root checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out:
        json.dump(dict(zero="s1", stars=[dict(rec, ok=bool(rec["bars"]), reason="polish")], attempts=[rec], checks=[(n_, bool(ok), d) for n_, ok, d in out]), open(a.out, "w"), indent=1)
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# final
# ---------------------------------------------------------------------------------------------------------------
def cmd_final(a):
    rec = json.load(open(os.path.join(R538, "runs", "real538.json")))["stars"][0]
    z = complex(*rec["s"])
    br = (1.0125, A0) if z.real > 0 else (A0, ANCH)
    say(f"Re s at {A0} = {z.real:+.9e}, Im s = {z.imag:+.12f}: {'growing (physical sheet)' if z.real > 0 else 'left the physical sheet'}; spread {rec.get('spread')}")
    say(f"the crossing lies in alpha_0 in ({br[0]}, {br[1]})  (bracket of #527: (1.0125, 1.01265))")
    out, cnt = stradcheck(("N", "W"), None)
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    res = dict(alpha=A0, s=[z.real, z.imag], sign="+" if z.real > 0 else "-", bracket=list(br), spread=rec.get("spread"), counts=cnt, checks_ok=all(ok for _, ok, _ in out),
               in_N=bool(BOXES["N"]["x0"] < z.real < BOXES["N"]["x1"]), in_W=bool(BOXES["W"]["x0"] < z.real < BOXES["W"]["x1"]))
    json.dump(res, open(os.path.join(R538, "runs", "final538.json"), "w"), indent=1)
    return 0 if res["checks_ok"] else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for nm, fn in (("merge", cmd_merge), ("star", X.cmd_star), ("plant", X.cmd_plant), ("strad", cmd_strad), ("stradcheck", cmd_stradcheck), ("real", cmd_real), ("final", cmd_final)):
        p = sub.add_parser(nm)
        p.set_defaults(fn=fn)
        if nm in ("star", "plant", "stradcheck", "real"):
            p.add_argument("--mutate", default=None)
        if nm in ("strad", "stradcheck"):
            p.add_argument("--keys", default="dev,K1,K2,N,W")
        if nm == "strad":
            p.add_argument("--out", default=None)
        if nm == "plant":
            p.add_argument("--case", required=True, choices=["pos", "neg"])
            p.add_argument("--noscan", action="store_true")
            p.add_argument("--offset", default="3.0e-5,1.0e-5")
            p.add_argument("--other", default="4.5e-5,0.3219")
            p.add_argument("--recheck", default=None)
            p.add_argument("--limit", type=float, default=7200.0)
            p.add_argument("--out", default=None)
        if nm == "real":
            p.add_argument("--alpha", type=float, default=None)
            p.add_argument("--offset", default=None)
            p.add_argument("--start", default=None)
            p.add_argument("--limit", type=float, default=7200.0)
            p.add_argument("--out", default=None)
    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
