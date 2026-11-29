#!/usr/bin/env python3
"""#480: members chained from a third restart corner (t2 = 26) as a blind test of #447's refit (coordinator's reading).

    python3 settled_mass_corner3.py predict --raw=<negative-mass-raw>     writes I480-win/blind/prediction.json from the dep.json files alone
    python3 settled_mass_corner3.py analyze --raw=<negative-mass-raw> [--mutate=NAME]

Inputs: I480-win/runs/h<h>/t<k>/{dep,member}.json (the laptop's runs of #388's restart and #400's depart/chain, unchanged); #387's and #400's
member.json at the same t_dep for CORNER. The frozen relation (I480-win README, declared before the runs): M_pred = r_th (M0(h) + a g1 + b g1^2
+ c speed) with #447's 40-member fit, M0 fixed: a = 0.23102, b = 0.24661, c = 0.82258; M0 = #401's B = 0 plateaus. Also reported: #400's
relation (0.2300, 0.272, 0.78). Checks (README): RUNS (rc of the dep and member files present; gating iff |t_dep - target| <= 0.05 at both
h), BLIND (prediction.json's sha256 equals the one the chains recorded), PRED (every gating member within 2e-5 at h = 0.005), CORNER
(reported). PL: a planted member list with known misses through the same reader. Mutations: coef_c (c + 0.01), sign_g1 (a g1 -> -a g1):
PL or PRED must move. Exit 1 when a gated check fails.
"""
import glob
import hashlib
import json
import math
import os
import sys

COEF = (0.23102, 0.24661, 0.82258)
COEF400 = (0.2300, 0.272, 0.78)
M0 = {0.01: 0.22309531741228514, 0.005: 0.22308617826837185}
TARGETS = (32, 36, 40, 44, 48, 52, 56)
HS = (0.01, 0.005)
BAR, EPS_T = 2e-5, 0.05
MUT = None


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def rel(h, r, g1, v, coef=COEF):
    a, b, c = coef
    if MUT == "coef_c":
        c += 0.01
    if MUT == "sign_g1":
        a = -a
    return r * (M0[h] + a * g1 + b * g1 * g1 + c * v)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def predict(raw):
    W = os.path.join(raw, "I480-win")
    deps = {}
    for h in HS:
        for k in TARGETS:
            p = os.path.join(W, "runs", f"h{h:g}", f"t{k}", "dep.json")
            if os.path.exists(p):
                deps[(h, k)] = (json.load(open(p)), sha(p))
    members, gate = {}, {}
    for k in TARGETS:
        ok = all((h, k) in deps and abs(deps[(h, k)][0]["t_dep"] - k) <= EPS_T for h in HS)
        gate[str(k)] = bool(ok)
        for h in HS:
            if (h, k) not in deps:
                continue
            d, s = deps[(h, k)]
            fin = all(isinstance(d.get(x), (int, float)) and math.isfinite(d[x]) for x in ("r_th", "g1", "speed"))
            members[f"h{h:g}_t{k}"] = dict(h=h, target=k, t_dep=d["t_dep"], t_c=d.get("t_c"), r_th=d["r_th"], g1=d["g1"], speed=d["speed"], dep_sha256=s,
                                           M_pred=rel(h, d["r_th"], d["g1"], d["speed"]) if fin else None,
                                           M_pred_400=rel(h, d["r_th"], d["g1"], d["speed"], COEF400) if fin else None)
    out = dict(coef=COEF, coef400=COEF400, M0_h={str(h): M0[h] for h in HS}, bar=BAR, eps_t=EPS_T, gate=gate, members=members)
    os.makedirs(os.path.join(W, "blind"), exist_ok=True)
    json.dump(out, open(os.path.join(W, "blind", "prediction.json"), "w"), indent=1, sort_keys=True)
    for key, m in sorted(members.items()):
        mp = "none (no finite state)" if m["M_pred"] is None else f"{m['M_pred']:.6f} (#400's {m['M_pred_400']:.6f})"
        print(f"  {key}: t_dep {m['t_dep']} (corner {m['t_c']}), r_th {m['r_th']}, g1 {m['g1']}, speed {m['speed']} -> M_pred {mp}")
    print(f"gating targets: {[k for k, v in gate.items() if v]}; written {os.path.join(W, 'blind', 'prediction.json')}")


def misses(members, plateaus, h):
    return [(m["target"], plateaus[key] - m["M_pred"]) for key, m in sorted(members.items(), key=lambda kv: kv[1]["target"]) if m["h"] == h and key in plateaus and m["M_pred"] is not None]


def analyze(raw):
    bad = []
    W = os.path.join(raw, "I480-win")
    # PL: planted members with known misses through misses()
    pm = {f"h0.005_t{k}": dict(h=0.005, target=k, M_pred=0.24 + 1e-3 * k) for k in (32, 36)}
    pp = {"h0.005_t32": 0.24 + 0.032 + 1e-5, "h0.005_t36": 0.24 + 0.036 - 3e-5}
    got = misses(pm, pp, 0.005)
    ok = len(got) == 2 and abs(got[0][1] - 1e-5) < 1e-12 and abs(got[1][1] + 3e-5) < 1e-12 and abs(rel(0.005, 1.0, 0.0, 0.0) - M0[0.005]) < 1e-15
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted misses +1e-5, -3e-5 recovered: {got}; relation at (1, 0, 0) = M0")
    bad += [] if ok else ["PL"]
    pj = os.path.join(W, "blind", "prediction.json")
    P = json.load(open(pj))
    members = P["members"]
    if MUT:
        for m in members.values():
            if m["M_pred"] is not None:
                m["M_pred"] = rel(m["h"], m["r_th"], m["g1"], m["speed"])
    plate, blind_ok, runs_ok = {}, True, True
    gate = [int(k) for k, v in P["gate"].items() if v]
    for key, m in members.items():
        p = os.path.join(W, "runs", f"h{m['h']:g}", f"t{m['target']}", "member.json")
        if not os.path.exists(p):
            runs_ok &= m["target"] not in gate           # the README's RUNS: every gating member chained (a non-gating one is not)
            continue
        J = json.load(open(p))
        plate[key] = J["M_end"]
        blind_ok &= J.get("pred_sha256") == sha(pj)
    ok = runs_ok and len(gate) >= 4
    print(f"[{'pass' if ok else 'FAIL'}] RUNS: member.json for every gating member {runs_ok}; gating targets {gate} (bar: at least 4)")
    bad += [] if ok else ["RUNS"]
    print(f"[{'pass' if blind_ok else 'FAIL'}] BLIND: every chain recorded the sha256 of the pushed prediction.json")
    bad += [] if blind_ok else ["BLIND"]
    for h in HS:
        ms = [(t, d) for t, d in misses(members, plate, h) if t in gate]
        worst = max((abs(d) for _, d in ms), default=float("nan"))
        n = len(ms)
        if n >= 2:
            tb = sum(t for t, _ in ms) / n
            sl = sum((t - tb) * d for t, d in ms) / sum((t - tb) ** 2 for t, _ in ms)
        else:
            sl = float("nan")
        line = f"h = {h:g}: misses M - M_pred " + ", ".join(f"t {t}: {d:+.2e}" for t, d in ms) + f"; worst {worst:.2e} (bar {BAR:g}); trend {sl:+.2e} per unit t_dep"
        if h == 0.005:
            ok = n > 0 and worst <= BAR
            print(f"[{'pass' if ok else 'FAIL'}] PRED {line}")
            bad += [] if ok else ["PRED"]
        else:
            print(f"  (reported) PRED {line}")
        m400 = [(m["target"], plate[k] - m["M_pred_400"]) for k, m in members.items() if m["h"] == h and k in plate and m["target"] in gate and m["M_pred_400"] is not None]
        print(f"  (reported) #400's relation at h = {h:g}: " + ", ".join(f"t {t}: {d:+.2e}" for t, d in sorted(m400)))
        cmp = []
        for key, m in members.items():
            if m["h"] != h or key not in plate:
                continue
            for src, pth in (("#387", os.path.join(raw, "I387-mac", "runs", f"h{h:g}", "grid", f"t{m['target']}", "member.json")),
                             ("#400", os.path.join(raw, "I400-mac", "runs", f"h{h:g}", f"t{m['target']}", "member.json"))):
                if os.path.exists(pth):
                    J = json.load(open(pth))
                    cmp.append((m["target"], src, plate[key] - J["M_end"], m["t_dep"] - J["t_dep"]))
        print(f"  (reported) CORNER at h = {h:g}: M (corner 26) - M (other corner) at the same target: " + ", ".join(f"t {t} vs {s}: {d:+.2e} (dt_dep {dt:+.3f})" for t, s, d, dt in sorted(cmp)))
    # post hoc (gates nothing): the departure speeds per h, and the h = 0.005 prediction with each member's speed from h = 0.01
    for k in gate:
        a, b_ = members.get(f"h0.01_t{k}"), members.get(f"h0.005_t{k}")
        if a and b_ and f"h0.005_t{k}" in plate:
            alt = rel(0.005, b_["r_th"], b_["g1"], a["speed"])
            print(f"  (post hoc) t {k}: speed h 0.01 {a['speed']:.4e}, h 0.005 {b_['speed']:.4e} ({b_['speed'] / a['speed'] - 1:+.2%}); h 0.005 miss with h 0.01's speed {plate[f'h0.005_t{k}'] - alt:+.2e}")
    print(f"\nfailed {bad}; mutation {MUT}")
    return 1 if bad else 0


def main():
    global MUT
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    MUT = o.get("mutate")
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    if cmd == "predict":
        predict(raw)
    elif cmd == "analyze":
        sys.exit(analyze(raw))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
