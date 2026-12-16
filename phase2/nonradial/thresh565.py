"""
#565: the l = 3 zero c03 of the compact star below alpha_0 = 1.1344, followed toward the branch point at Im s = 1 - w.

#559's wrapper (chain559.py) and #552's tracker (compact_polar_upper552.py) run unchanged; this file sets four constants and adds two
checks.  New here:
  (1) the declared constants: window guard 0.994 (secant and compass ring), step 0.0015625 (README of I565-rpi5, Part A),
  (2) the zero c03_1344, registered at #559's accepted root at 1.1344 (the stored roots at 1.15, 1.1375, 1.1344 seed the predictor),
  (3) the mutation box_w_tight of the box width (half-width |Re s| / 2, so the zero lies outside the R box),
  (4) `guard`: the arithmetic of the guard and of the step grid, and the identity k -> s -> (Re k, Im k) used in the tables; no D evaluation,
  (5) `kab`: Re k and Im k of the scalar exponent at the roots of a track, with a^2 against alpha_0.

Commands (bars, mutations: I565-rpi5/README.md); run from phase2/nonradial with scripts/env565.sh sourced:
  track   --zero c03_1344 --dir down --start-alpha 1.1344 --end E --ref0 R --r1-first R1 [--seed 1.15,1.1375] ...    #559's `track`
  report, parts, plan, keys, verdict, qcheck, selftest, synth, p3, gate                                             #559's, same arguments
  parts --mutate=box_shift|box_conj|box_coarse|box_w_fixed|box_w_tight                                              box-count mutations
  guard [--mutate=win_old|no_progress|ab_swap]                                                                      G1-G4
  kab --tracks a.json,b.json [--out O]                                                                              Re k, Im k, a^2 slope
"""
import argparse
import cmath
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
R565 = os.path.expanduser(os.environ.get("R565", "~/Source/negative-mass-raw/I565-rpi5"))
os.environ["R559"] = R565                     # #559's code reads this name; its stars559/ folder is this folder's copy
sys.path.insert(0, HERE)
import chain559 as X  # noqa: E402

U, M, F, C, CP, say = X.U, X.M, X.F, X.C, X.CP, X.say

ZERO, ANCHOR = "c03_1344", 1.1344
DECL565 = dict(WIN_FRAC=0.994, WIN_CAP=0.60, WIN_RING=0.994)     # #559: 0.97, 0.58, 0.97
DECL559 = dict(WIN_FRAC=0.97, WIN_CAP=0.58, WIN_RING=0.97)
H565 = 0.0015625                                                 # #559: 0.003125
RING_FIT = 0.8
U.DECL.update(DECL565)                                           # F9 and the parser defaults read U.DECL at call time
U.A6_HMIN = H565                                                 # F14 and `--a6` read it at call time
X.A6_ZEROS = (ZERO,)
U.STAR_MUT = tuple(U.STAR_MUT) + ("box_w_tight",)
U.TARGET["box_w_tight"] = "R4"

_box_w = U.box_w


def box_w565(zc, mutate=None):
    """box_w_tight: half-width |Re s| / 2, so the R box [0, W] misses the zero at Re s (the width rule's failure direction)"""
    return abs(zc.real) / 2 if mutate == "box_w_tight" else _box_w(zc, mutate)


U.box_w = box_w565

_box_part = U.box_part
_synth_box = {"mut": None}


def box_part565(D, zc, mutate):
    return _box_part(D, zc, mutate or _synth_box["mut"])         # cmd_synth passes bmut only for its four box mutations


U.box_part = box_part565
U.SYNTH_TARGET["box_w_tight"] = "S2"


def cmd_synth565(a):
    _synth_box["mut"] = "box_w_tight" if a.mutate == "box_w_tight" else None
    return U.cmd_synth(a)


def stored565():
    tr = json.load(open(os.path.join(R565, "hist", "c03_down_559.json")))
    return {round(s["alpha"], 4): C.cx(s["s"]) for s in tr["stars"] if s.get("ok")}


U.stored_up = stored565                                          # seeds, qcheck and p3 read the stored roots through this name
X.stored = stored565


def p10(al):
    """planted zero on the c03 Im trend: Im 0.5533 + 2.0 d + 14 d^2 (d = 1.1344 - alpha_0; #559's stars rise 1.86 to 2.03 per unit), Re 0.05 constant.
    The plant multiplies D, so it must stay clear of the real c03 zero (Re 3e-8 on the same Im trend): at Re 0.05 it is 0.05 away, as P5 and P9 are.
    Its Im is 0.0017 below the declared guard 0.994 (1 - w) at 1.1266 and above #559's guard 0.97 (1 - w) from 1.1313; only Im rules are tested"""
    d = ANCHOR - al
    return complex(0.05, 0.5533 + 2.0 * d + 14.0 * d * d)


def register():
    F.PLANTS["P10"] = p10
    F.PLANTS["P5"] = U.p5                                       # the plants of #559 stay selectable; the declared run uses P10
    F.PLANTS["P7b"] = U.p7b
    F.PLANTS["P9"] = X.p9
    M.ZEROS[ZERO] = dict(s=stored565()[ANCHOR], src="I559-rpi5 runs/c03_down.json, the accepted star at 1.1344 (hist/c03_down_559.json)")


def kab(s, w):
    """Re k and Im k of the scalar exponent k = sqrt(1 + (s + i w)^2) whose branch point is s = i (1 - w); Re k > 0 on the physical sheet"""
    k = cmath.sqrt(1 + (complex(s) + 1j * w) ** 2)
    return k.real, k.imag


# ---------------------------------------------------------------------------------------------------------------
# guard: G1-G4, no D evaluation
# ---------------------------------------------------------------------------------------------------------------
def cmd_guard(a):
    mut = a.mutate
    decl = DECL559 if mut == "win_old" else DECL565
    tr = json.load(open(os.path.join(R565, "hist", "c03_down_559.json")))
    ck = []
    # G1: the secant window and the ring guard of a star are the declared fractions of 1 - w
    bad = []
    for al in (1.1344, 1.1313, 1.1250):
        w = U.star_w(al)
        want_im = min(DECL565["WIN_CAP"], DECL565["WIN_FRAC"] * (1 - w))
        got_im = M.wim_of(w, decl["WIN_FRAC"], decl["WIN_CAP"], None)
        got_ring = decl["WIN_RING"] * (1 - w)
        if abs(got_im - want_im) > 1e-12 or abs(got_ring - DECL565["WIN_RING"] * (1 - w)) > 1e-12:
            bad.append(f"{al:.4f}: window {got_im:.5f} (declared {want_im:.5f}), ring guard {got_ring:.5f} (declared {DECL565['WIN_RING'] * (1 - w):.5f})")
    ck.append(("G1 the window and ring guard at 1.1344, 1.1313, 1.1250 are the declared fractions of 1 - w", not bad, "; ".join(bad) if bad else "3 stars"))
    # G2: #559's rejected attempts at 1.1313 fit a ring of at least R1_MIN under the guard, those at 1.1250 do not
    fit, nofit, e2 = [], [], []
    for x in tr["attempts"]:
        if x.get("ok") or not x.get("guess") or "r1_in" not in x:
            continue
        w = U.star_w(x["alpha"])
        wring = decl["WIN_RING"] * (1 - w)
        gap = wring - abs(complex(*x["guess"]).imag)
        r1 = max(M.R1_MIN, min(x["r1_in"], RING_FIT * gap))
        top = abs(complex(*x["guess"]).imag) + r1
        (fit if top <= wring + 1e-12 else nofit).append((x["alpha"], top, wring))
    want_fit = {1.1313}
    want_no = {1.125}
    got_fit, got_no = {round(t[0], 4) for t in fit}, {round(t[0], 4) for t in nofit}
    if got_fit != want_fit:
        e2.append(f"rings fit at {sorted(got_fit)} (declared {sorted(want_fit)})")
    if got_no != want_no:
        e2.append(f"rings do not fit at {sorted(got_no)} (declared {sorted(want_no)})")
    ck.append(("G2 #559's rejected attempts: the 1.1313 rings fit under the guard, the 1.1250 rings do not",
               not e2, "; ".join(e2) if e2 else f"{len(fit)} attempts fit (top {max(t[1] for t in fit):.4f} <= guard {min(t[2] for t in fit):.4f}), {len(nofit)} do not"))
    # G3: the fine step grid descends from 1.1344 with moves of 0.4 h to 1.6 h
    U.STEP["progress"] = mut != "no_progress"
    al, seq, ok = ANCHOR, [ANCHOR], True
    for _ in range(12):
        nxt = U.target_of_a6(al, H565, -1, 1.10)
        ok = ok and 0.4 * H565 <= al - nxt <= 1.6 * H565
        al = nxt
        seq.append(al)
    U.STEP["progress"] = True
    ck.append(("G3 twelve steps of h 0.0015625 from 1.1344 strictly descend, each 0.4 h to 1.6 h", ok, " ".join(f"{x:.4f}" for x in seq)))
    # G4: planted k = a + i b -> s -> (Re k, Im k) returns (a, b); b spans 1e-9 to 0.1 about a = 0.2 to 0.01
    w = 0.42
    worst = 0.0
    for aa, bb in ((0.2112, 1.2e-7), (0.1, 3e-7), (0.05, 1e-6), (0.01, 1e-5), (0.2, 0.1), (0.3, 1e-9)):
        s = -1j * w + 1j * cmath.sqrt(1 - (aa + 1j * bb) ** 2)          # (s + i w)^2 = k^2 - 1
        ra, rb = kab(s, w)
        if mut == "ab_swap":
            ra, rb = rb, ra
        worst = max(worst, abs(ra - aa) / aa, abs(rb - bb) / bb)
    ck.append(("G4 (Re k, Im k) of a planted k, relative error <= 1e-9", worst <= 1e-9, f"6 planted k, worst {worst:.2e}"))
    for name, ok, msg in ck:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    if mut:
        tgt = {"win_old": ("G1", "G2"), "no_progress": ("G3",), "ab_swap": ("G4",)}[mut]
        fired = [t for t in tgt if not next(c[1] for c in ck if c[0].startswith(t))]
        say(f"mutation {mut}: {', '.join(tgt)} {'FAIL (fired: ' + ', '.join(fired) + ')' if fired else 'did not fire'}")
        return 1 if len(fired) == len(tgt) else 0
    return 0 if all(c[1] for c in ck) else 1


# ---------------------------------------------------------------------------------------------------------------
# sgate: #559's S-side controls (same code, hist/S_controls_559.json = their exit codes) ended as declared
# ---------------------------------------------------------------------------------------------------------------
def cmd_sgate(a):
    exp = json.load(open(a.expect))
    got = json.load(open(os.path.join(R565, "hist", "S_controls_559.json")))
    if a.mutate == "flip":                                   # one inherited exit code reversed
        k0 = next(iter(got))
        got[k0] = 1 - got[k0]
    bad = [n for n, rc in exp.items() if got.get(n) != rc]
    for n, rc in exp.items():
        say(f"  {'ok  ' if got.get(n) == rc else 'FAIL'} {n}: exit {got.get(n)}, declared {rc}")
    say(f"{'PASS' if not bad else 'FAIL'}  {len(exp) - len(bad)} of {len(exp)} inherited S controls ended as declared" + (f"; not: {', '.join(bad)}" if bad else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# kab: Re k, Im k at every accepted star of the tracks
# ---------------------------------------------------------------------------------------------------------------
def cmd_kab(a):
    rows, seen = [], set()
    for f in a.tracks.split(","):
        for s in json.load(open(f))["stars"]:
            al = round(s["alpha"], 4)
            if s.get("ok") and al not in seen:
                seen.add(al)
                w = U.star_w(al)
                aa, bb = kab(complex(*s["s"]), w)
                rows.append(dict(alpha=al, re_s=s["s"][0], im_s=s["s"][1], omega1=1 - w, ratio=s["s"][1] / (1 - w), a=aa, b=bb, a2=aa * aa))
    rows.sort(key=lambda r: -r["alpha"])
    out = ["| alpha_0 | Re s | Im s | Im s / (1 - w) | a = Re k | b = Im k | a^2 | a b |", "|---|---|---|---|---|---|---|---|"]
    out += [f"| {r['alpha']:.4f} | {r['re_s']:+.4e} | {r['im_s']:.6f} | {r['ratio']:.4f} | {r['a']:.5f} | {r['b']:.4e} | {r['a2']:.5f} | {r['a'] * r['b']:.4e} |" for r in rows]
    if len(rows) >= 3:
        x, y = [r["alpha"] for r in rows[-3:]], [r["a2"] for r in rows[-3:]]
        sl = (y[2] - y[0]) / (x[2] - x[0])                                  # end to end over the three lowest alpha_0 (rows descend)
        out.append("")
        out.append(f"a^2 slope over the last three stars {sl:.4f} per unit alpha_0; a^2 = 0 at alpha_0 = {x[0] - y[0] / sl:.5f} (linear extrapolation, reported, no bar)")
    txt = "\n".join(out) + "\n"
    print(txt)
    if a.out:
        open(a.out, "w").write(txt)
        json.dump(rows, open(os.path.splitext(a.out)[0] + ".json", "w"), indent=1)
    return 0


def main():
    register()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    t.add_argument("--zero", choices=[ZERO], required=True)
    t.add_argument("--plant", choices=["P5", "P7b", "P9", "P10"])
    t.add_argument("--dir", choices=["down", "up"], required=True)
    t.add_argument("--start-alpha", type=float, required=True)
    t.add_argument("--start-json")
    t.add_argument("--end", type=float, required=True)
    t.add_argument("--out", required=True)
    t.add_argument("--mutate")
    t.add_argument("--qmut", choices=["no_qref", "ray_real", "no_V"])
    t.add_argument("--seed")
    t.add_argument("--smut", choices=["seed_swap"])
    t.add_argument("--variants", choices=["v8", "none"], default="v8")
    t.add_argument("--limit", type=float, default=F.LIMIT)
    t.add_argument("--hmax", type=float, default=M.HMAX)
    t.add_argument("--hmin", type=float, default=M.HMIN)
    t.add_argument("--h0", type=float, default=M.H0)
    t.add_argument("--ref0", type=float, required=True)
    t.add_argument("--r1-first", type=float, required=True)
    t.add_argument("--win-frac", type=float, default=U.DECL["WIN_FRAC"])
    t.add_argument("--win-cap", type=float, default=U.DECL["WIN_CAP"])
    t.add_argument("--win-ring", type=float, default=U.DECL["WIN_RING"])
    t.add_argument("--ring-fit", type=float, default=0.0)
    t.add_argument("--rmut", choices=["ring_off"])
    t.add_argument("--compass-a5", action="store_true")
    t.add_argument("--amut", choices=["a5_flag_off", "a6_hmin_default"])
    t.add_argument("--a6", action="store_true")
    t.add_argument("--refine", action="store_true")
    r = sub.add_parser("report")
    r.add_argument("--tracks", required=True)
    r.add_argument("--out")
    p = sub.add_parser("parts")
    p.add_argument("--track", required=True)
    p.add_argument("--alpha", type=float, required=True)
    p.add_argument("--box", choices=["yes", "no"], required=True)
    p.add_argument("--tols", default="1e-10,1e-12")
    p.add_argument("--record-in")
    p.add_argument("--mutate", choices=U.STAR_MUT)
    p.add_argument("--qmut", choices=["no_qref", "ray_real", "no_V"])
    p.add_argument("--out", required=True)
    pl = sub.add_parser("plan")
    pl.add_argument("--fam", choices=["c03"], default="c03")
    pl.add_argument("--tracks", required=True)
    pl.add_argument("--anchor", type=float, required=True)
    pl.add_argument("--out")
    k = sub.add_parser("keys")
    k.add_argument("--fam", choices=["c03"], default="c03")
    k.add_argument("--tracks", required=True)
    k.add_argument("--out")
    v = sub.add_parser("verdict")
    v.add_argument("--records", required=True)
    v.add_argument("--mutate", choices=C.VERD_MUT)
    v.add_argument("--out")
    q = sub.add_parser("qcheck")
    q.add_argument("--alpha", type=float, default=ANCHOR)
    q.add_argument("--mutate", choices=["q_short", "no_V"])
    q.add_argument("--out")
    st = sub.add_parser("steps")
    st.add_argument("--mutate", choices=["no_progress"])
    s = sub.add_parser("selftest")
    s.add_argument("--mutate", choices=["waive_all", "no_waive"])
    y = sub.add_parser("synth")
    y.add_argument("--mutate", choices=list(U.SYNTH_TARGET))
    y.add_argument("--out")
    p3 = sub.add_parser("p3")
    p3.add_argument("--mutate", choices=["p3_shift"])
    p3.add_argument("--alphas", default="1.1375,1.1344")
    p3.add_argument("--out")
    g = sub.add_parser("gate")
    g.add_argument("--expect", required=True)
    sg = sub.add_parser("sgate")
    sg.add_argument("--expect", required=True)
    sg.add_argument("--mutate", choices=["flip"])
    gd = sub.add_parser("guard")
    gd.add_argument("--mutate", choices=["win_old", "no_progress", "ab_swap"])
    kb = sub.add_parser("kab")
    kb.add_argument("--tracks", required=True)
    kb.add_argument("--out")
    a = ap.parse_args()
    if a.cmd in ("track", "parts", "qcheck", "p3") and os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(R565, "stars559", "snap")):
        ap.error(f"CP_SNAP must be {R565}/stars559/snap; it is {CP.SNAP}")
    if a.cmd == "track":
        X.FAMILY["name"] = "c03"
        return U.cmd_track(a)
    if a.cmd == "p3":
        a.fam = "c03"
        _problem_of = C.problem_of

        def problem_of_win(al, rtol):                # the secant's window guard is the chain's (U.DECL)
            P, ident = _problem_of(al, rtol)
            F.WIN_IM = M.wim_of(float(P.w), U.DECL["WIN_FRAC"], U.DECL["WIN_CAP"], None)
            return P, ident
        C.problem_of = problem_of_win
        return U.cmd_p3(a)
    if a.cmd == "verdict":
        U.install(None)
        return C.cmd_verdict(a)
    return {"report": U.cmd_report, "steps": U.cmd_steps, "parts": U.cmd_parts, "plan": X.cmd_plan, "keys": X.cmd_keys, "qcheck": U.cmd_qcheck, "selftest": U.cmd_selftest, "synth": cmd_synth565,
            "gate": X.cmd_gate, "sgate": cmd_sgate, "guard": cmd_guard, "kab": cmd_kab}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
