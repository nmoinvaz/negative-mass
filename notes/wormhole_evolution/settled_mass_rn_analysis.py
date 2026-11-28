#!/usr/bin/env python3
"""The analysis of #285: the roundoff scatter of family G's departure, member and plateau at δ = 1e-11, 1e-12 (D = 4, B = 0.1).

    python3 settled_mass_rn_analysis.py --raw=I285-win --raw267=I267-mac [--mutate=NAME]

Declared in negative-mass-raw I285-win/README.md (method, amendments A1 to A3) before any noisy result was read. #267's readers,
unchanged: settled_mass_b.member_at (t_dep where the pair's odd part reaches ε = 1e-3 of r, and r_th, γ₁ of the pair's mean there)
and settled_mass_g.summary_g (the plateau: the mean of M_AH over the last 1.0 of x⁺). Two sets of the laptop's runs: `runs` (each
realization at the Mac's p*ₕ ∓ δ, the runs of record) and `runs_self` (each at its own bisected p*ₕ ∓ δ, A2).

Checks (each can fail):
  CTRL   #267's stored runs at δ = 1e-11, 1e-12, h = 0.01, 0.005 read by this code give #267's printed t_dep, r_th and γ₁
         (settled_mass_member_output.txt) to half a unit of the last printed digit, and its two printed plateau differences (RH).
  PLANT  #267's stored (h, e) group entered eight times as eight realizations: the mean equals its value and the spread is 0;
         and eight planted values 1 … 8 give mean 4.5 and sample standard deviation 2.4495 (sqrt(6)).
  COUNT  every (set, h, e) has the noise-free group and eight noisy groups, each with its chain and member files.
Mutations: eps10 (read at ε = 1e-2: CTRL fails), drop_seed (seed 8 left out: COUNT fails), std_pop (population standard
deviation: PLANT fails).
Reported (the issue's question, A3): |t_dep(0.01) − t_dep(0.005)| of #267 at δ = 1e-12 against 2 σ_Δ, σ_Δ = sqrt(s₀.₀₁² + s₀.₀₀₅²)
with s the sample standard deviation of the eight `runs_self` realizations; the same with the runs of record beside it.
Status words as in AGENTS.md: every number is numerical evidence.
"""
import json
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]               # the imported drivers read sys.argv at import
import numpy as np                                        # noqa: E402
import settled_mass_b as b                                # noqa: E402
import settled_mass_g as g                                # noqa: E402
sys.argv = sys_argv

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
HS, ES, SEEDS = (0.01, 0.005), (11, 12), tuple(range(1, 9))
EPS = 1e-2 if MUT == "eps10" else 1e-3
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def half(s):
    mant = s.lstrip("+-").split("e")[0]
    exp = int(s.split("e")[1]) if "e" in s else 0
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 0.5 * 10.0 ** (exp - dec)


def read_group(base, h):
    """t_dep, r_th, γ₁ at ε (the pair's mean, #267's m3) and the plateau, from one stored (h, e) group."""
    d = dict(h=h, m=json.load(open(os.path.join(base, "member", "member.json"))), loc=dict(np.load(os.path.join(base, "member", "locus.npz"))))
    mem = b.member_at(d, EPS, "m")
    s = dict(np.load(os.path.join(base, "chain", "series.npz")))
    return dict(t_dep=mem["t_dep"], r_th=mem["r_th"], g1=mem["g1"], plat=g.summary_g(s, h)["plat1"], ps=d["m"]["ps"])


def stats(vals):
    v = np.array(vals, float)
    sd = float(v.std(ddof=0 if MUT == "std_pop" else 1)) if len(v) > 1 else float("nan")
    return float(v.mean()), sd


def main():
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
    raw, raw267 = o["raw"], o["raw267"]
    t0 = time.time()
    print(f"settled_mass_rn_analysis.py: raw {raw}, raw267 {raw267}, eps {EPS:g}, numpy {np.__version__}, mutation {MUT}, "
          f"{time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    b.set_family("G", 0.1)

    # CTRL: #267's stored runs against its printed table and its RH differences
    out267 = open(os.path.join(HERE, "settled_mass_member_output.txt")).read()
    R = {}
    ok, worst = True, []
    for h in HS:
        for e in ES:
            R[(h, e)] = read_group(os.path.join(raw267, "runs", "G_B0.1", f"h{h:g}", f"e{e}"), h)
            m = re.search(rf"^\s+{h:g}\s+{e}\s+(\S+)\s+(\S+)\s+(\S+)\s", out267, re.M)
            for k, p in zip(("t_dep", "r_th", "g1"), m.groups()):
                good = abs(R[(h, e)][k] - float(p)) <= half(p)
                ok &= good
                worst.append(f"h {h:g} e {e} {k} {R[(h, e)][k]:.7g} ({p})" + ("" if good else " OFF"))
    rh = re.search(r"\[pass\] RH: .*?e = 11: (\S+); e = 12: (\S+)\)", out267).groups()
    for e, p in zip(ES, rh):
        dv = abs(R[(0.01, e)]["plat"] - R[(0.005, e)]["plat"])
        good = abs(dv - float(p)) <= half(p)
        ok &= good
        worst.append(f"RH e {e} {dv:.2e} ({p})" + ("" if good else " OFF"))
    check("CTRL", ok, "; ".join(worst))

    # PLANT: the aggregation on a planted ensemble
    v = R[(0.01, 12)]
    m8, s8 = stats([v["t_dep"]] * 8)
    mp, sp = stats(list(range(1, 9)))
    check("PLANT", m8 == v["t_dep"] and s8 == 0.0 and abs(mp - 4.5) <= 1e-12 and abs(sp - math.sqrt(6.0)) <= 1e-12,
          f"eight copies: mean {m8!r} (stored {v['t_dep']!r}), spread {s8:g}; planted 1..8: mean {mp:g}, sd {sp:.6f} (sqrt 6 = {math.sqrt(6):.6f})")

    # the laptop's sets
    seeds = SEEDS[:-1] if MUT == "drop_seed" else SEEDS
    S, cnt, need = {}, 0, 0
    for st in ("runs", "runs_self"):
        for h in HS:
            for e in ES:
                for U, s in [(0, 0)] + [(64, k) for k in seeds]:
                    base = os.path.join(raw, st, f"n{U}_s{s}", "G_B0.1", f"h{h:g}", f"e{e}")
                    need += 1
                    try:
                        S[(st, h, e, U, s)] = read_group(base, h)
                        cnt += 1
                    except FileNotFoundError:
                        pass
    full = 2 * len(HS) * len(ES) * (1 + len(SEEDS))
    check("COUNT", cnt == need == full, f"{cnt} of {full} groups read ({need} looked for)")

    P = {}
    for h in HS:
        pm = json.load(open(os.path.join(raw267, "runs", "G_B0.1", f"h{h:g}", "pstar", "summary.json")))
        P[(h, "mac")] = 0.5 * (pm["lo"] + pm["hi"])
        for U, s in [(0, 0)] + [(64, k) for k in SEEDS]:
            q = json.load(open(os.path.join(raw, "runs", f"n{U}_s{s}", "G_B0.1", f"h{h:g}", "pstar", "summary.json")))
            P[(h, U, s)] = 0.5 * (q["lo"] + q["hi"])
    print("\np*_h: the laptop's bisections against the Mac's (#267)")
    for h in HS:
        offs = [P[(h, 64, k)] - P[(h, "mac")] for k in SEEDS]
        print(f"  h {h:g}: noise-free {P[(h, 0, 0)] - P[(h, 'mac')]:+.2e}; eight realizations {min(offs):+.2e} .. {max(offs):+.2e}, "
              f"mean {np.mean(offs):+.2e}, sd {np.std(offs, ddof=1):.2e}")

    keys = (("t_dep", "t_dep", "{:.5f}", "{:.1e}"), ("r_th", "r_th", "{:.7f}", "{:.1e}"), ("g1", "γ₁", "{:.7f}", "{:.1e}"), ("plat", "plateau", "{:.7f}", "{:.1e}"))
    for st in ("runs", "runs_self"):
        print(f"\n{st}: {'at the Mac' if st == 'runs' else 'at each realization'}'s p*_h; mean and sample sd over the eight realizations, the noise-free run, #267")
        print("  h      e   quantity  mean           sd        noise-free     #267           noise-free - #267")
        for h in HS:
            for e in ES:
                for k, name, f1, f2 in keys:
                    vals = [S[(st, h, e, 64, s)][k] for s in seeds if (st, h, e, 64, s) in S]
                    mn, sd = stats(vals)
                    nf = S.get((st, h, e, 0, 0), {}).get(k, float("nan"))
                    print(f"  {h:<6g} {e:<3} {name:<9} {f1.format(mn):<14} {f2.format(sd):<9} {f1.format(nf):<14} {f1.format(R[(h, e)][k]):<14} {nf - R[(h, e)][k]:+.2e}")

    print("\nThe issue's question (A3): #267's h-difference of t_dep at δ = 1e-12 against 2 σ_Δ")
    d267 = R[(0.01, 12)]["t_dep"] - R[(0.005, 12)]["t_dep"]
    for st in ("runs_self", "runs"):
        sd = [stats([S[(st, h, 12, 64, s)]["t_dep"] for s in seeds])[1] for h in HS]
        sig = math.sqrt(sd[0] ** 2 + sd[1] ** 2)
        mdiff = stats([S[(st, 0.01, 12, 64, s)]["t_dep"] for s in seeds])[0] - stats([S[(st, 0.005, 12, 64, s)]["t_dep"] for s in seeds])[0]
        ratio = f"|Δ| / σ_Δ = {abs(d267) / sig:.2f}: " if sig > 0 else "σ_Δ = 0: "
        print(f"  {st}{' (declared)' if st == 'runs_self' else ''}: #267 {d267:+.4f}; sd {sd[0]:.4f} (h 0.01), {sd[1]:.4f} (h 0.005), "
              f"σ_Δ {sig:.4f}; " + ratio + f"{'within' if abs(d267) <= 2 * sig else 'beyond'} 2 σ_Δ; "
              f"the realizations' own mean difference {mdiff:+.4f}")
    bad = [n for n, ok_ in RESULTS if not ok_]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s; mutation {MUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
