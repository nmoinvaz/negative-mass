"""
#559: the l = 3 zeros c03 (below alpha_0 = 1.15) and c04 (both ways from 1.30) of the compact star, followed with #552's chain.

The tracker, the route-3 secant, the ring/box/decide rule and the planted-check commands are #552's (compact_polar_upper552.py), imported
unchanged.  New here: (1) two zeros registered for the tracker, c03_115 (the stored root at 1.15, seeds 1.175 and 1.1625) and c04 (#518's
source value at 1.30), (2) the declared pass-2 schedule `plan`, (3) a planted zero that crosses Re s = 0 going up (P9), (4) F14 for the
chains of this task, (5) `gate`, which reads the exit codes of the controls, (6) `keys`, the star list of the real-axis side.

Commands (bars, mutations: I559-rpi5/README.md); run from phase2/nonradial with scripts/env559.sh sourced:
  track    --zero c03_115|c04 --dir down|up --start-alpha A --end E --ref0 R --r1-first R1 [--plant P5|P7b|P9] [--seed A1,A2] [--start-json J] ...
  report   --tracks a.json,b.json --out O                     #518's report with #552's checks (F14 replaced)
  parts    --track T.json --alpha A --box yes|no [--tols 1e-10,1e-12] [--mutate=...] --out O
  plan     --fam c03|c04 --tracks a.json,b.json --out O      the declared pass-2 schedule as job lines
  verdict  --records a.json,... --out O
  qcheck, steps, selftest, synth, p3 [--fam c03|c04]          #552's controls
  gate     --expect lists/expected.json                       exit 0 when every control ended as declared
  keys     --fam c03|c04 --tracks a.json,b.json --out O      accepted stars of a family for the real-axis side
"""
import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
R559 = os.path.expanduser(os.environ.get("R559", "~/Source/negative-mass-raw/I559-rpi5"))
for _v in ("R527", "R520", "R517", "R518", "R552", "R512", "R505"):
    os.environ.setdefault(_v, R559)
os.environ.setdefault("CP_SNAP", os.path.join(R559, "stars559", "snap"))
os.environ.pop("RAW", None)
sys.path.insert(0, HERE)
import compact_polar_upper552 as U  # noqa: E402

M, F, C, CP, say = U.M, U.F, U.C, U.CP, U.say

# c04: the root of #6's D at alpha_0 = 1.30 that #549's polish found (rtol 1e-12, tol 1e-14).  The fit estimate C04 that follow518 carries as the source value
# lies 6.04e-10 below it in Im s and is not a root of D.
Z549 = json.load(open(os.path.join(R559, "hist", "Z549_c04.json")))["variants"][0]["s"]
SRC_C04 = complex(*Z549)
FAMILY = dict(name="c03")
WAIVE = U.WAIVE_RE                                  # the box is waived at |Re s| >= 1e-7 (#552)
A6_ZEROS = ("c03_115", "c04")                       # chains that use the smaller smallest step


def stored_c03():
    tr = json.load(open(os.path.join(U.RAW518, "runs", "track_c03_down.json")))
    return {round(s["alpha"], 4): C.cx(s["s"]) for s in tr["stars"] if s.get("ok")}


def stored():
    return {1.3: SRC_C04} if FAMILY["name"] == "c04" else stored_c03()


U.stored_up = stored                                 # seeds and p3 read the family's stored roots through this name


def p9(al):
    """planted zero that leaves the growing half plane going up: Re p crosses 0 at alpha_0 = 1.42 with slope 1e-6 per unit (about 1e-7 at 1.30),
    Im p between the upper zero (0.259 to 0.232) and c03 (0.388 to 0.348), at least 0.05 from both"""
    return complex(1.0e-6 * (1.42 - al), 0.31 - 0.1 * (al - 1.30))


def register():
    M.ZEROS["c03_115"] = dict(s=stored_c03()[1.15], src="I518-rpi5 runs/track_c03_down.json, the accepted star at 1.15")
    M.ZEROS["c04"] = dict(s=SRC_C04, src="I549-rpi5 data/c04p/Z.json (root of #6's D at rtol 1e-12), copied to hist/Z549_c04.json")
    F.PLANTS["P5"] = U.p5
    F.PLANTS["P7b"] = U.p7b
    F.PLANTS["P9"] = p9


# F14 of #552 declares A6 for its own chain; here the declared chains are c03_115 down and c04 both ways
_checks = U.checks_track_552


def checks_track_559(tr):
    out = [c for c in _checks(tr) if not c[0].startswith("F14")]
    z, p = tr["zero"], tr["params"]
    if "A6" in p:
        want_h = U.A6_HMIN if p["A6"] else U.DECL_HMIN
        bad = [f"HMIN {p.get('HMIN')} (declared {want_h})"] if not abs(p.get("HMIN", float("nan")) - want_h) <= 1e-12 else []
        zero_arg = p.get("ZERO_ARG")
        if p["A6"] and zero_arg not in A6_ZEROS:
            bad.append(f"A6 on a {zero_arg} {tr['dir']} chain (declared: {', '.join(A6_ZEROS)})")
        if p["A6"] and zero_arg == "c03_115" and tr["dir"] != "down":
            bad.append(f"A6 on a c03_115 {tr['dir']} chain (declared: down)")
        out.append((f"F14 {z} the smallest step is the declared one (A6 {p['A6']})", not bad, "; ".join(bad) if bad else f"HMIN {p['HMIN']}"))
    return out


M.checks_track = checks_track_559


# ---------------------------------------------------------------------------------------------------------------
# plan: the declared pass-2 schedule
# ---------------------------------------------------------------------------------------------------------------
def schedule(fam, tr, first_alpha, anchor):
    """why each accepted star of a track gets a box (an empty list: ring only).  c03: every star with |Re s| < 1e-7, the anchor, the last star.
    c04: the anchor, the last star of each chain, and both stars of a sign change of Re s."""
    acc = [s for s in tr["stars"] if s.get("ok")]
    yes = {}
    for i, s in enumerate(acc):
        why = []
        if abs(s["alpha"] - anchor) < 1e-9:
            why.append("anchor")
        if i == len(acc) - 1 and len(acc) > 1:
            why.append("last")
        if fam == "c03" and abs(s["s"][0]) < WAIVE:
            why.append("|Re s| < %g" % WAIVE)
        for j in (i - 1, i + 1):
            if 0 <= j < len(acc) and (acc[j]["s"][0] > 0) != (s["s"][0] > 0):
                why.append(f"sign change with {acc[j]['alpha']:.4f}")
        yes[round(s["alpha"], 4)] = why
    return yes


def cmd_plan(a):
    lines, seen = [], set()
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        name = os.path.splitext(os.path.basename(f))[0]
        for al, why in sorted(schedule(a.fam, tr, tr["params"]["A_START"], a.anchor).items(), key=lambda kv: -kv[0] if tr["dir"] == "down" else kv[0]):
            if al in seen:
                continue
            seen.add(al)
            lines.append(f"parts_{a.fam}_{al:.4f}|$PY -u chain559.py parts --track=$R559/runs/{name}.json --alpha={al:.4f} --box={'yes' if why else 'no'} "
                         f"--out=$R559/runs/star_{a.fam}_{al:.4f}.json")
            say(f"{a.fam} {al:.4f}  box {'yes: ' + ', '.join(why) if why else 'no (ring only)'}")
    if a.out:
        open(a.out, "w").write("\n".join(lines) + "\n")
    return 0


def cmd_keys(a):
    stars, seen = {}, set()
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        for s in tr["stars"]:
            al = round(s["alpha"], 4)
            if s.get("ok") and al not in seen:
                seen.add(al)
                stars[f"{a.fam}_{al:.4f}"] = dict(alpha=al, fam=a.fam, s=s["s"], track=os.path.basename(f), cls=s.get("class"), spread=s.get("spread"))
    order = sorted(stars, key=lambda k: stars[k]["alpha"], reverse=True)
    out = {k: stars[k] for k in order}
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    for k, v in out.items():
        say(f"{k}  Re s {v['s'][0]:+.4e}  Im s {v['s'][1]:.6f}  {v['cls']}")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# gate: the controls ended as declared
# ---------------------------------------------------------------------------------------------------------------
def cmd_gate(a):
    exp = json.load(open(a.expect))
    bad = []
    for name, rc in exp.items():
        p = os.path.join(R559, "done", f"{name}.rc")
        got = int(open(p).read()) if os.path.exists(p) else None
        ok = got == rc
        say(f"  {'ok  ' if ok else 'FAIL'} {name}: exit {got}, declared {rc}")
        if not ok:
            bad.append(name)
    say(f"{'PASS' if not bad else 'FAIL'}  {len(exp) - len(bad)} of {len(exp)} controls ended as declared" + (f"; not: {', '.join(bad)}" if bad else ""))
    return 1 if bad else 0


def main():
    register()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    t.add_argument("--zero", choices=["c03_115", "c04"], required=True)
    t.add_argument("--plant", choices=["P5", "P7b", "P9"])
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
    pl.add_argument("--fam", choices=["c03", "c04"], required=True)
    pl.add_argument("--tracks", required=True)
    pl.add_argument("--anchor", type=float, required=True)
    pl.add_argument("--out")
    k = sub.add_parser("keys")
    k.add_argument("--fam", choices=["c03", "c04"], required=True)
    k.add_argument("--tracks", required=True)
    k.add_argument("--out")
    v = sub.add_parser("verdict")
    v.add_argument("--records", required=True)
    v.add_argument("--mutate", choices=C.VERD_MUT)
    v.add_argument("--out")
    q = sub.add_parser("qcheck")
    q.add_argument("--alpha", type=float, default=1.30)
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
    p3.add_argument("--fam", choices=["c03", "c04"], default="c03")
    p3.add_argument("--mutate", choices=["p3_shift"])
    p3.add_argument("--alphas", default="1.15,1.1625")
    p3.add_argument("--out")
    g = sub.add_parser("gate")
    g.add_argument("--expect", required=True)
    a = ap.parse_args()
    if a.cmd in ("track", "parts", "qcheck", "p3") and os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(R559, "stars559", "snap")):
        ap.error(f"CP_SNAP must be {R559}/stars559/snap; it is {CP.SNAP}")
    if a.cmd == "track":
        FAMILY["name"] = "c04" if a.zero == "c04" else "c03"
        return U.cmd_track(a)
    if a.cmd == "p3":
        FAMILY["name"] = a.fam
        _problem_of = C.problem_of

        def problem_of_win(al, rtol):                # the secant's window guard is the chain's (U.DECL), not the 0.5 of #502's module default
            P, ident = _problem_of(al, rtol)
            F.WIN_IM = M.wim_of(float(P.w), U.DECL["WIN_FRAC"], U.DECL["WIN_CAP"], None)
            return P, ident
        C.problem_of = problem_of_win
        return U.cmd_p3(a)
    if a.cmd == "verdict":
        U.install(None)
        return C.cmd_verdict(a)
    return {"report": U.cmd_report, "parts": U.cmd_parts, "plan": cmd_plan, "keys": cmd_keys, "qcheck": U.cmd_qcheck, "selftest": U.cmd_selftest, "synth": U.cmd_synth,
            "steps": U.cmd_steps, "gate": cmd_gate}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
