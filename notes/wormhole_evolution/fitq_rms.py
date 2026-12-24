#!/usr/bin/env python3
"""What sets the static-member fit's rms (FITQ's quantity) at departure (#319). D = 4, delta = 1e-8, h = 0.005, stored runs only.

FITQ's quantity is the largest rms residual of #225's static-member fit of M_+ - M_- (settled_mass_b.member_rows, fit_asym) among the stored profile slices within 0.5 of the
departure time, read by settled_mass_route4.rms_at (imported, not copied). This script fits and tests a predictor of it from the state at those slices:

    q_i = hypot(c1 |rdot_th(t_i)| |gamma_1,i|, c2 S_i),      rms_pred = max over the slices i in the window of q_i

rdot_th is #267's speed_at (dr_th/dtau of the pair's mean), gamma_1,i the slice's own fitted gamma_1, and S_i the rms over the five radii of the residual of M_+ + M_-
against the static member (r_th,i, s_th,i) of throat_locus.member_M. (c1, c2) are fitted on the 21 asymmetric training members and frozen in the design section of fitq_rms.md.

    python3 fitq_rms.py analyze --raw=DIR [--mutate=NAME] [--baseline=a,b]   training members, planted cases, #313's Y1-Y3 blind, post hoc rows (#320's, #342's), description
    python3 fitq_rms.py mutations --raw=DIR                                  every mutation as its own process: exit code and the newly fired checks against the declared set

DIR is a clone of negative-mass-raw with I266-mac, I267-mac, I283-mac, I295-mac, I305-mac, I313-mac, I320-win and I342-mac. Exit 1 when a gating check fails (ACC-TRAIN, BLIND and ACC-24 do on the stored data, as
the note declares). The frozen (c1, c2) and the checks of stage 1 were written in fitq_rms.md before #313's members were read; the code of stage 2 (blind_members, stage2, posthoc_rows, describe) after.

Units as the notes it imports: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4 (n = 2). Status words as in AGENTS.md.
"""
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_route4 as s4           # noqa: E402  (#305's driver: the readers of every training member and rms_at; imports #283's, #295's, #266's, #267's unchanged)

s3, r, m, b, tl = s4.s3, s4.r, s4.m, s4.b, s4.tl
ND, H_FIN = 2, s4.H_FIN
RAW_DEFAULT = os.path.expanduser("~/Source/negative-mass-raw")
EPS_DEP = 1e-3
WIN = 0.5                                       # the window of rms_at (slices within 0.5 of the departure time)
C_FROZEN = (0.8485, 0.02167)                    # (c1, c2): fitted on the 21 asymmetric training members, frozen in the design of fitq_rms.md
FACT = 1.5                                      # the issue's bar: predicted within a factor of 1.5
BAR = dict(plant=1.02, ins=2.0, loo=2.5, cfg_rel=1e-3, rd_rel=1e-2, recov=0.02, g1_sym=1e-3)
MUT = None
results = []


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), not gate))
    print(f"  [{'ok' if ok else 'FAIL'}{'' if gate else ', post hoc'}] {cid}: {text}" + (f" -- {detail}" if detail else ""), flush=True)
    return bool(ok)


def set_raw(root):
    """The stored runs are read from this clone of negative-mass-raw (the imported drivers default to ~/Source/negative-mass-raw)."""
    s3.RAW_ROOT = root
    s3.I266 = m.I266 = os.path.join(root, "I266-mac")
    s3.I267 = os.path.join(root, "I267-mac")
    s3.I283 = s4.I283 = os.path.join(root, "I283-mac")
    s4.I295 = os.path.join(root, "I295-mac")
    return root


def factor(pred, obs):
    return max(pred / obs, obs / pred) if pred > 0 and obs > 0 else float("inf")


# --------------------------------------------------------------------------------------------------------------------
# the members and the reader
# --------------------------------------------------------------------------------------------------------------------
def training_members(raw):
    """The 22 stored members of #266, #267, #283, #295 and #305 at h = 0.005, in the order of settled_mass_route4's post hoc table: name, run dict, member at departure, speed there."""
    out = []
    R266 = m.load266(H_FIN)
    for B_ in (0.0,) + tuple(s3.B_266):
        x = R266[B_]
        out.append(dict(name=f"B{B_:g}", e=x["e"], mem=x["mem"], sp=x["speed"]))
    for ee in s3.E_267:
        base = os.path.join(s3.I267, "runs", m.TAG, f"h{H_FIN:g}", f"e{ee:g}")
        d = dict(e=ee, h=H_FIN, m=json.load(open(base + "/member/member.json")), loc=dict(np.load(base + "/member/locus.npz")))
        mem = b.member_at(d, EPS_DEP, "m")
        out.append(dict(name=f"e{ee}", e=d, mem=mem, sp=m.speed_at(d["loc"], mem["t_dep"])))
    for nm, spec in s3.POINTS_283:
        e = r.load_point(os.path.join(s3.I283, "runs"), spec, H_FIN)
        x = r.read_point(e)
        out.append(dict(name=nm, e=e, mem=x["mem"], sp=x["sp"]))
    for nm, spec, _ in s3.POINTS3:
        e = r.load_point(os.path.join(s4.I295, "runs"), spec, H_FIN)
        x = r.read_point(e)
        out.append(dict(name=nm, e=e, mem=x["mem"], sp=x["sp"]))
    for nm, spec, _ in s4.POINTS4:
        e = r.load_point(os.path.join(raw, "I305-mac", "runs"), spec, H_FIN)
        x = r.read_point(e)
        out.append(dict(name=nm, e=e, mem=x["mem"], sp=x["sp"]))
    return out


def rms_ref(e, t_dep):
    """FITQ's quantity of the stored member: settled_mass_route4.rms_at (the largest rms among the slices within 0.5 of the departure)."""
    if mut("first_row"):
        v = [x["rms_m"] for x in e["m"]["rows"] if abs(x["t"] - t_dep) <= WIN]
        return v[0] if v else float("nan")
    return s4.rms_at(e, t_dep)


def slice_features(e, t_dep):
    """Per stored slice within the window of the departure: the quantities the predictor uses, from the state of that slice."""
    win = 2.0 * WIN if mut("win_wide") else WIN
    out = []
    for x in e["m"]["rows"]:
        if abs(x["t"] - t_dep) > win:
            continue
        sp = m.speed_at(e["loc"], x["t"] + (1.0 if mut("time_shift") else 0.0))
        rr, Mp, Mm = np.array(x["rr_m"]), np.array(x["Mp_m"]), np.array(x["Mm_m"])
        a, bm = tl.member_M(ND, x["r_th"], x["s_m"], rr)
        S = float(np.sqrt(np.mean(((Mp + Mm) - (a + bm)) ** 2)))
        g1 = abs(x["g1_m"])
        out.append(dict(t=x["t"], kin=abs(sp) * (g1 ** 2 if mut("exp_off") else (1.0 if mut("no_gamma") else g1)), S=S, g1=g1, sp=sp))
    return out


def predict(feats, c):
    c2 = 0.0 if mut("drop_S") else c[1]
    return max(math.hypot(c[0] * f["kin"], c2 * f["S"]) for f in feats) if feats else float("nan")


def fit_c(data, excl=()):
    """(c1, c2) minimizing the sum of squared log(pred/obs) over the members of data (name -> (features, observed rms)) except excl; several starts, the best kept."""
    use = [k for k in sorted(data) if k not in excl]

    def res(c):
        return [math.log(predict(data[k][0], np.abs(c)) / data[k][1]) for k in use]
    best = None
    for c0 in ([1.0, 0.01], [1.0, 0.1], [0.5, 0.003], [1.0, 1.0], [2.0, 0.03]):
        o = least_squares(res, c0)
        if best is None or o.cost < best.cost:
            best = o
    return np.abs(best.x)


def asym_data(mems):
    """name -> (slice features, rms_at) for the asymmetric members (|gamma_1| > g1_sym); B0 (gamma_1 = 0) is the floor, kept apart."""
    data = {}
    for x in mems:
        if abs(x["mem"]["g1"]) > BAR["g1_sym"]:
            data[x["name"]] = (slice_features(x["e"], x["mem"]["t_dep"]), rms_ref(x["e"], x["mem"]["t_dep"]))
    return data


# --------------------------------------------------------------------------------------------------------------------
# planted members: the same readers on synthetic runs whose rms follows a known law
# --------------------------------------------------------------------------------------------------------------------
PLANT_T0 = 13.0
PLANTS = (      # name, gamma_1, r_th at departure, rdot at departure, d rdot/dt, S0 at departure
    ("P1", 0.012, 0.9937, -1.1e-3, +1.5e-3, 1.5e-4), ("P2", 0.048, 0.9838, -2.7e-3, +3.0e-3, 2.5e-3), ("P3", 0.075, 1.0085, +1.0e-3, +1.2e-3, 6.0e-3),
    ("P4", 0.0029, 0.9994, -1.0e-4, 0.0, 2.0e-5), ("P5", 0.048, 1.0030, +5.0e-4, +5.0e-4, 4.0e-4), ("P6", 0.075, 0.9840, -2.4e-3, +2.0e-3, 3.0e-3),
    ("P7", 0.030, 1.0050, +2.0e-4, -1.0e-3, 1.0e-3), ("P8", 0.012, 0.9950, -5.0e-4, 0.0, 1.6e-4))


def _shapes(rr, rth, s0):
    """Unit-rms shapes over the five radii: p orthogonal to d(DM)/ds (so the fit's s_th does not move) and an oscillating q for the sum."""
    eps = 1e-5
    ap, am = tl.member_M(ND, rth, s0 + eps, rr)
    bp, bm = tl.member_M(ND, rth, s0 - eps, rr)
    dd = ((ap - am) - (bp - bm)) / (2 * eps)
    p = np.array([1.0, -0.6, 0.8, -1.0, 0.5])
    p = p - (p @ dd) / (dd @ dd) * dd
    p = p / np.sqrt(np.mean(p ** 2))
    q = np.array([0.5, -1.0, 1.0, -0.4, 0.7])
    return p, q / np.sqrt(np.mean(q ** 2))


def plant_member(idx, spec, law, c):
    """A synthetic stored member (rows every 0.5 in t and the pair's locus, the formats of the real runs). law(row quantities) -> the rms to plant at each slice.
    The slice's profile is the exact static member (r_th, s_th) plus the perturbations whose amplitudes are set so that tl.fit_asym returns the planted rms and the
    sum's residual is S. Returns the run dict and the departure reading (settled_mass_b.member_at: the same departure code as the real runs)."""
    nm, g1, rth0, v0, a2, S0 = spec
    s0 = g1 / math.sqrt(1.0 + g1 * g1)
    dts = 0.5 * 0.005 * math.sqrt(2.0)
    t = np.arange(6.0, 16.0, dts)
    sidx = np.arange(len(t))
    rth_t = rth0 + v0 * (t - PLANT_T0) + 0.5 * a2 * (t - PLANT_T0) ** 2
    odd = 1e-3 * rth_t * np.exp(t - PLANT_T0)
    tau = t * (math.sqrt(2.0) if mut("plant_tau") else 1.0)
    loc = dict(t_a=t, t_b=t, tau_a=tau, tau_b=tau, s_a=sidx, s_b=sidx, r_a=rth_t - odd, r_b=rth_t + odd)
    rows = []
    for k, tk in enumerate(np.arange(11.0, 15.01, 0.5)):
        rth = float(rth0 + v0 * (tk - PLANT_T0) + 0.5 * a2 * (tk - PLANT_T0) ** 2)
        rr = np.array(tl.STALL["r_pts"], float) * rth
        p, q = _shapes(rr, rth, s0)
        a0, b0 = tl.member_M(ND, rth, s0, rr)
        speed = v0 + a2 * (tk - PLANT_T0)
        S = S0 * (1.0 + 0.2 * (tk - PLANT_T0))
        target = law(dict(rth=rth, speed=speed, g1=g1, S=S, c=c))
        dM = (a0 - b0) + target * p
        Sg = (a0 + b0) + S * q
        Mp, Mm = 0.5 * (Sg + dM), 0.5 * (Sg - dM)
        sth, rms = tl.fit_asym(ND, rth, rr, Mp, Mm)
        rows.append(dict(s=1000 * idx + k, t=float(tk), r_th=rth, r_th_a=rth, r_th_b=rth, rr_m=rr.tolist(), Mp_m=Mp.tolist(), Mm_m=Mm.tolist(), s_m=sth, rms_m=rms,
                         g1_m=b.gamma_of_s(sth)))
    e = dict(h=H_FIN, m=dict(rows=rows), loc=loc)
    mem = b.member_at(e, EPS_DEP, "m")
    return dict(name=nm, e=e, mem=mem, sp=m.speed_at(loc, mem["t_dep"]), truth=dict(g1=g1, rth=rth0, v0=v0, a2=a2, S0=S0))


def law_frozen(c):
    return lambda q: math.hypot(c[0] * abs(q["speed"]) * q["g1"], c[1] * q["S"])


def law_other(q):                                   # a law of a quantity the predictor does not use: the throat's departure from 1
    return 0.02 * abs(q["rth"] - 1.0) + 1e-6


def law_scaled(q):                                  # the frozen law times 1.6, outside the factor
    return 1.6 * math.hypot(q["c"][0] * abs(q["speed"]) * q["g1"], q["c"][1] * q["S"])


def check_planted(c):
    print("\n== Planted members: synthetic runs in the formats of the stored ones, read by the same code (member_at, speed_at, tl.fit_asym, tl.member_M, rms_at)")
    cp = (c[0] * (1.3 if mut("plant_c1") else 1.0), c[1])
    pl = [plant_member(i, s, law_frozen(cp), cp) for i, s in enumerate(PLANTS)]
    fs, geo = [], []
    for x in pl:
        feats = slice_features(x["e"], x["mem"]["t_dep"])
        pred, obs = predict(feats, c), rms_ref(x["e"], x["mem"]["t_dep"])
        fs.append(factor(pred, obs))
        sp0 = x["truth"]["v0"] + x["truth"]["a2"] * (x["mem"]["t_dep"] - PLANT_T0)
        geo.append(abs(x["mem"]["g1"] - x["truth"]["g1"]) / x["truth"]["g1"] + abs(x["sp"] - sp0) / abs(sp0))
        print(f"    {x['name']}: planted gamma_1 {x['truth']['g1']:.4f} read {x['mem']['g1']:.5f}; rdot planted {x['truth']['v0']:+.2e} read {x['sp']:+.3e}; rms planted-law {obs:.3e}, predicted {pred:.3e}, factor {fs[-1]:.5f}")
    check("PLP", f"planted members whose rms follows the frozen law: the predictor recovers every rms within {BAR['plant']:g} (the issue's {FACT:g})", max(fs) <= BAR["plant"], f"largest factor {max(fs):.5f}")
    data = {x["name"]: (slice_features(x["e"], x["mem"]["t_dep"]), rms_ref(x["e"], x["mem"]["t_dep"])) for x in pl}
    cf = fit_c(data)
    err = max(abs(cf[0] / c[0] - 1.0), abs(cf[1] / c[1] - 1.0))
    check("PLR", f"the fit (fit_c) on the planted members returns the planted (c1, c2) to {BAR['recov']:g}", err <= BAR["recov"], f"fitted ({cf[0]:.5f}, {cf[1]:.5f}) against ({c[0]:.5f}, {c[1]:.5f}); relative error {err:.1e}")
    check("PLRD", "the departure reading of the planted members (gamma_1 and the speed at t_dep) equals the planted truth to 1e-3 relative", max(geo) <= 1e-3, f"largest summed relative error {max(geo):.1e}")
    law2 = law_frozen(c) if mut("pf_same") else law_other
    pf = [plant_member(i, s, law2, c) for i, s in enumerate(PLANTS)]
    ff = [factor(predict(slice_features(x["e"], x["mem"]["t_dep"]), c), rms_ref(x["e"], x["mem"]["t_dep"])) for x in pf]
    print("    law of another quantity (0.02 |r_th - 1|): factors " + ", ".join(f"{v:.2f}" for v in ff))
    check("PLF", f"a planted law of a quantity the predictor does not use is flagged: at least one of 8 members outside the factor {FACT:g}", max(ff) > FACT, f"largest factor {max(ff):.2f}, {sum(1 for v in ff if v > FACT)} of 8 outside")
    ps = [plant_member(i, s, law_scaled, c) for i, s in enumerate(PLANTS)]
    fq = [factor(predict(slice_features(x["e"], x["mem"]["t_dep"]), c), rms_ref(x["e"], x["mem"]["t_dep"])) for x in ps]
    check("PLS", f"the frozen law scaled by 1.6 is flagged on all 8 members (every factor above {FACT:g})", min(fq) > FACT, f"factors {min(fq):.3f} to {max(fq):.3f}")
    return pl


# --------------------------------------------------------------------------------------------------------------------
# the candidate forms (the selection record, on the training members only)
# --------------------------------------------------------------------------------------------------------------------
FORMS = (       # label, function of (c, slice features)
    ("kin only: c1 |rdot| g1", lambda c, f: c[0] * f["kin"]),
    ("kin (+) S: hypot(c1 |rdot| g1, c2 S)", lambda c, f: math.hypot(c[0] * f["kin"], c[1] * f["S"])),
    ("kin + S (linear sum)", lambda c, f: c[0] * f["kin"] + c[1] * f["S"]),
    ("kin (+) S g1", lambda c, f: math.hypot(c[0] * f["kin"], c[1] * f["S"] * f["g1"])),
    ("kin (+) S / g1", lambda c, f: math.hypot(c[0] * f["kin"], c[1] * f["S"] / max(f["g1"], 1e-9))),
    ("S only", lambda c, f: c[0] * f["S"]),
)


def select_forms(data):
    global predict
    keep = predict
    names = sorted(data)
    rows = []
    for lab, fn in FORMS:
        def predict(feats, c, fn=fn):
            return max(fn(c, f) for f in feats)
        c = fit_c(data)
        ins = {k: factor(predict(data[k][0], c), data[k][1]) for k in names}
        loo = {}
        for k in names:
            ck = fit_c(data, excl=(k,))
            loo[k] = factor(predict(data[k][0], ck), data[k][1])
        rows.append((lab, c, max(ins.values()), max(ins, key=ins.get), max(loo.values()), max(loo, key=loo.get), sum(1 for v in ins.values() if v <= FACT), fn))
    predict = keep
    return rows


# --------------------------------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------------------------------
def stored_rms_table(fname="settled_mass_route4_output.txt"):
    """The rms of FITQ's quantity printed by an output of record (default #305's settled_mass_route4_output.txt: 'rms(fit)' at the 22 members; #313's prints 25), name -> value."""
    tab = {}
    for line in open(os.path.join(HERE, fname)):
        mo = re.match(r"\s+(\S+)\s+gamma_1 \S+\s+r_th - 1 \S+\s+rdot_th \S+\s+rms\(fit\) (\S+)", line)
        if mo:
            tab[mo.group(1)] = float(mo.group(2))
    return tab


def blind_members(raw):
    """#313's route Y (Y1-Y3) at h = 0.005 from its stored runs, by the same loaders as #305's members (settled_mass_route5.POINTS5, imported for the three (B, x_c, w))."""
    import settled_mass_route5 as s5               # noqa: E402  (stage 2: imported only after the design was saved)
    out = []
    for nm, spec, _ in s5.POINTS5:
        e = r.load_point(os.path.join(raw, "I313-mac", "runs"), spec, H_FIN)
        x = r.read_point(e)
        out.append(dict(name=nm, e=e, mem=x["mem"], sp=x["sp"]))
    return out


def stage2(raw, mems, data, c_fr, ins, fb):
    """Stage 2 (added after the design was saved): #313's three members, blind, with the frozen (c1, c2); the 24 asymmetric and the 25 together."""
    print("\n== Blind: #313's route Y (Y1-Y3), read after the design was saved; the frozen (c1, c2), no refit")
    ys = blind_members(raw)
    tab5 = stored_rms_table("settled_mass_route5_output.txt")
    bad, worst = [], 0.0
    for x in ys:
        x["rms"] = rms_ref(x["e"], x["mem"]["t_dep"])
    for x in mems + ys:
        rel = abs(x["rms"] / tab5[x["name"]] - 1.0) if x["name"] in tab5 else float("inf")
        worst = max(worst, rel)
        if rel > BAR["rd_rel"]:
            bad.append(x["name"])
    check("RD313", f"the reader reproduces the rms printed in #313's output of record (settled_mass_route5_output.txt) at all {len(tab5)} members to {BAR['rd_rel']:g}", len(tab5) == len(mems) + len(ys) == 25 and not bad,
          f"largest relative difference {worst:.1e}" + (f"; differs: {bad}" if bad else ""))
    print("    member   gamma_1   rdot_th      S(window max)  rms_at       predicted    kin term     S term       factor")
    fy = {}
    for x in ys:
        f_ = slice_features(x["e"], x["mem"]["t_dep"])
        pr = predict(f_, c_fr)
        i = max(range(len(f_)), key=lambda j: math.hypot(c_fr[0] * f_[j]["kin"], c_fr[1] * f_[j]["S"]))
        fy[x["name"]] = factor(pr, x["rms"])
        print(f"    {x['name']:7s}  {x['mem']['g1']:.5f}  {x['sp']:+.3e}  {max(v['S'] for v in f_):.2e}   {x['rms']:.3e}   {pr:.3e}   {c_fr[0] * f_[i]['kin']:.3e}   {c_fr[1] * f_[i]['S']:.3e}   {fy[x['name']]:.2f}  ({'over' if pr > x['rms'] else 'under'}-predicted)")
    check("BLIND", f"acceptance, blind part: #313's Y1-Y3 each within the factor {FACT:g} of the frozen form", max(fy.values()) <= FACT, "factors " + ", ".join(f"{k} {v:.2f}" for k, v in fy.items()))
    allf = dict(ins)
    allf.update(fy)
    n_ok = sum(1 for v in allf.values() if v <= FACT)
    check("ACC-24", f"acceptance: all 24 asymmetric members (21 in sample, 3 blind) within the factor {FACT:g}", n_ok == len(allf), f"{n_ok} of {len(allf)} within {FACT:g}; largest {max(allf.values()):.2f} at {max(allf, key=allf.get)}")
    xb = factor(predict(fb, c_fr), rms_ref(next(x for x in mems if x["name"] == "B0")["e"], next(x for x in mems if x["name"] == "B0")["mem"]["t_dep"]))
    check("ACC-25", f"acceptance as worded: all 25 members within the factor {FACT:g} (B0 counted at the law's value)", n_ok == len(allf) and xb <= FACT, f"B0 factor {xb:.1e}", gate=False)
    return ys, fy


POSTHOC = (     # label, raw folder, runs' (name, (B, x_c, w)): #320's route (5.0, 1.0) (its Z1-Z3, named T1-T3 as in #306) and #342's blind route (4.0, 1.0) (Z1-Z3); stated post hoc in the design before they were read
    ("#320", "I320-win", (("T1", (0.05128, 5.0, 1.0)), ("T2", (0.09842, 5.0, 1.0)), ("T3", (0.1202, 5.0, 1.0)))),
    ("#342", "I342-mac", (("Z1", (0.06225, 4.0, 1.0)), ("Z2", (0.1196, 4.0, 1.0)), ("Z3", (0.1463, 4.0, 1.0)))),
)
PRINTED_320 = {"T1": 6.4e-5, "T2": 3.6e-4, "T3": 4.7e-4}      # FITQ as #320's note prints it (settled_mass_route_speed.md), interpolated at t_dep


def rms_interp(e, t_dep):
    """The rms residual interpolated linearly in t between the stored slices around t_dep (the reading #320 prints as FITQ)."""
    t = np.array([x["t"] for x in e["m"]["rows"]])
    v = np.array([x["rms_m"] for x in e["m"]["rows"]])
    return float(np.interp(t_dep + (0.5 if mut("interp_shift") else 0.0), t, v))


def posthoc_members(raw):
    out = []
    for lab, folder, pts in POSTHOC:
        for nm, spec in pts:
            e = r.load_point(os.path.join(raw, folder, "runs"), spec, H_FIN)
            x = r.read_point(e)
            out.append(dict(name=nm, group=lab, e=e, mem=x["mem"], sp=x["sp"]))
    return out


def posthoc_rows(raw, c_fr):
    print("\n== Post hoc rows (stated post hoc in the design, before they were read; the frozen (c1, c2), nothing refitted, nothing gated): #320's route (5.0, 1.0) as T1-T3 and #342's blind route (4.0, 1.0) as Z1-Z3")
    print("    member   gamma_1   rdot_th      S(window max)  rms_at       rms interp.  predicted    factor (vs rms_at)  factor (vs interp.)")
    ph = posthoc_members(raw)
    bygrp = {}
    for x in ph:
        f_ = slice_features(x["e"], x["mem"]["t_dep"])
        x["rms"], x["rmsi"], pr = rms_ref(x["e"], x["mem"]["t_dep"]), rms_interp(x["e"], x["mem"]["t_dep"]), predict(f_, c_fr)
        x["f"] = factor(pr, x["rms"])
        bygrp.setdefault(x["group"], []).append(x["f"])
        print(f"    {x['name']:7s}  {x['mem']['g1']:.5f}  {x['sp']:+.3e}  {max(v['S'] for v in f_):.2e}   {x['rms']:.3e}   {x['rmsi']:.3e}   {pr:.3e}   {x['f']:.2f} ({'over' if pr > x['rms'] else 'under'})            {factor(pr, x['rmsi']):.2f}")
    for lab, fs in bygrp.items():
        check(f"PH-{lab}", f"{lab}'s three members within the factor {FACT:g} of the frozen form (post hoc)", max(fs) <= FACT, "factors " + ", ".join(f"{v:.2f}" for v in fs), gate=False)
    t320 = [x for x in ph if x["group"] == "#320"]
    rel = max(abs(x["rmsi"] / PRINTED_320[x["name"]] - 1.0) for x in t320)
    check("PH-RD320", "the interpolated reading reproduces the FITQ printed in #320's note (2 digits) to 5 % (post hoc: the note's reading differs from rms_at)", rel <= 0.05, f"largest relative difference {rel:.1e}", gate=False)
    return ph


def describe(mems, ys, ph, c_fr):
    """Post hoc description (gates nothing except the two reproductions of printed correlations): what the correlation with |rdot_th| does as members are added, and what a refit over all of them gives."""
    print("\n== Post hoc description over the members added in turn (the frozen form is not changed by anything below)")
    sets = (("22 (#266 to #305)", mems), ("25 (+ #313)", mems + ys), ("28 (+ #320)", mems + ys + [x for x in ph if x["group"] == "#320"]), ("31 (+ #342)", mems + ys + ph))
    rho = {}
    for lab, ms in sets:
        v = np.array([abs(x["sp"]) for x in ms])
        o = np.array([x["rms"] for x in ms])
        pr = np.array([predict(slice_features(x["e"], x["mem"]["t_dep"]), c_fr) for x in ms])
        asym = np.array([abs(x["mem"]["g1"]) > BAR["g1_sym"] for x in ms])
        rho[lab] = (float(np.corrcoef(v, o)[0, 1]), float(np.corrcoef(pr, o)[0, 1]), float(np.corrcoef(np.log(pr[asym]), np.log(o[asym]))[0, 1]))
        print(f"    {lab:18s} Pearson of rms with |rdot_th| {rho[lab][0]:+.3f}; with the frozen form's prediction {rho[lab][1]:+.3f}; of ln rms with ln prediction over the asymmetric members {rho[lab][2]:+.3f}")
    check("COR22", "the correlation of rms with |rdot_th| over the 22 reproduces #305's printed +0.952 (to 5e-3)", abs(rho["22 (#266 to #305)"][0] - 0.952) <= 5e-3, f"{rho['22 (#266 to #305)'][0]:+.3f}")
    check("COR25", "the correlation of rms with |rdot_th| over the 25 reproduces #313's printed +0.669 (to 5e-3)", abs(rho["25 (+ #313)"][0] - 0.669) <= 5e-3, f"{rho['25 (+ #313)'][0]:+.3f}")
    allm = [x for x in mems + ys + ph if abs(x["mem"]["g1"]) > BAR["g1_sym"]]
    data = {x["name"]: (slice_features(x["e"], x["mem"]["t_dep"]), rms_ref(x["e"], x["mem"]["t_dep"])) for x in allm}
    c30 = fit_c(data)
    f30 = {k: factor(predict(data[k][0], c30), data[k][1]) for k in data}
    l30 = {k: factor(predict(data[k][0], fit_c(data, excl=(k,))), data[k][1]) for k in data}
    print(f"    refit of (c1, c2) over all {len(data)} asymmetric members (description, in sample): ({c30[0]:.4f}, {c30[1]:.5f}) against the frozen ({C_FROZEN[0]}, {C_FROZEN[1]}); "
          f"largest factor {max(f30.values()):.2f} at {max(f30, key=f30.get)}, {sum(1 for v in f30.values() if v <= FACT)} of {len(f30)} within {FACT:g}; leave one out largest {max(l30.values()):.2f} at {max(l30, key=l30.get)}")
    fall = sorted(factor(predict(slice_features(x["e"], x["mem"]["t_dep"]), c_fr), x["rms"]) for x in allm)
    side = sum(1 for x in allm if (predict(slice_features(x["e"], x["mem"]["t_dep"]), c_fr) > 1e-4) == (x["rms"] > 1e-4))
    side9 = sum(1 for x in ys + ph if (predict(slice_features(x["e"], x["mem"]["t_dep"]), c_fr) > 1e-4) == (x["rms"] > 1e-4))
    print(f"    the frozen form over the {len(allm)} asymmetric members: " + ", ".join(f"{sum(1 for v in fall if v <= t_)} within {t_:g}" for t_ in (1.5, 2.0, 2.5, 3.0, 4.0))
          + f"; on the same side of FITQ's bar 1e-4 as the stored rms at {side} of {len(allm)} ({side9} of the nine added)")
    print("\n    The part of the rms the speed term does not carry: remnant = sqrt(max(rms^2 - (c1 kin)^2, 0)), the window's largest kin and S, per member (frozen c1)")
    print("    member   gamma_1   rms_at      c1 kin      remnant     S            remnant/S")
    for x in allm:
        f_ = data[x["name"]][0]
        kin = c_fr[0] * max(v["kin"] for v in f_)
        rem = math.sqrt(max(data[x["name"]][1] ** 2 - kin ** 2, 0.0))
        S = max(v["S"] for v in f_)
        print(f"    {x['name']:7s}  {x['mem']['g1']:.5f}  {data[x['name']][1]:.3e}  {kin:.3e}  {rem:.3e}  {S:.3e}   {rem / S:.3f}")


def forms_on_new(forms, new):
    """Post hoc: each candidate form of the selection table (fitted on the 21, as printed) on the nine members added later; gates nothing."""
    print("\n== Post hoc: the candidate forms (fitted on the 21 training members) on the nine added members, factor at Y1 Y2 Y3 | T1 T2 T3 | Z1 Z2 Z3")
    for lab, c, _, _, _, _, _, fn in forms:
        fs = [factor(max(fn(c, f) for f in slice_features(x["e"], x["mem"]["t_dep"])), x["rms"]) for x in new]
        print(f"    {lab:38s} " + " ".join(f"{v:6.2f}" for v in fs[:3]) + " |" + " ".join(f"{v:6.2f}" for v in fs[3:6]) + " |" + " ".join(f"{v:6.2f}" for v in fs[6:]) + f"   within {FACT:g}: {sum(1 for v in fs if v <= FACT)} of {len(fs)}")


def finish(t0, baseline):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({cid for cid, ok, ph in results if ok is False})
        new = sorted(set(fired) - set(baseline))
        want = sorted(MUTATIONS.get(MUT, []))
        print(f"mutation {MUT}: fired {fired}; failing without a mutation {sorted(baseline)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
    return 1 if nfail else 0


MUTATIONS = {       # name -> the checks it newly fires (ACC-TRAIN and B0 fail without a mutation, so are excluded); computed on the development runs (raw dev/mut_*.log) before being declared in the design
    "time_shift": ["CFG", "PLP", "PLR", "PLS", "TIN", "TLO"],         # rdot_th read 1.0 later than the slice
    "exp_off": ["CFG", "PLP", "PLR", "TIN"],                          # |rdot| gamma_1^2 instead of |rdot| gamma_1
    "no_gamma": ["CFG", "PLP", "PLR", "TIN", "TLO"],                  # |rdot| alone
    "drop_S": ["CFG", "PLP", "PLR", "TIN", "TLO"],                    # c2 = 0
    "first_row": ["CFG", "COR22", "COR25", "PLP", "PLR", "PLS", "RD", "RD313", "TIN", "TLO"],    # the reader takes the first slice of the window, not the largest rms (COR22, COR25, RD313: declared after #313 was read)
    "win_wide": ["CFG", "PLP", "PLR", "PLS", "TIN"],                  # the predictor's window of slices 1.0 instead of 0.5
    "c_freeze": ["CFG", "TIN"],                                       # frozen c2 doubled
    "plant_c1": ["PLP", "PLR"],                                       # the planted law uses 1.3 c1
    "plant_tau": ["PLP", "PLR", "PLRD"],                               # the planted locus's tau scaled by sqrt 2, so the read speed is not the planted one
    "interp_shift": ["PH-RD320"],                                     # the interpolated rms read 0.5 after the departure
    "pf_same": ["PLF"],                                               # the failing plant follows the frozen law instead
}


def analyze(raw, baseline):
    t0 = time.time()
    set_raw(raw)
    print(f"== Stored runs read from {raw}")
    mems = training_members(raw)
    print(f"{len(mems)} training members read: " + " ".join(x["name"] for x in mems))
    c_fr = np.array(C_FROZEN)
    if mut("c_freeze"):
        c_fr = c_fr * np.array([1.0, 2.0])

    print("\n== Reader: FITQ's quantity at the 22 members against #305's printed table (settled_mass_route4_output.txt)")
    tab = stored_rms_table()
    bad, worst = [], 0.0
    for x in mems:
        v = rms_ref(x["e"], x["mem"]["t_dep"])
        x["rms"] = v
        rel = abs(v / tab[x["name"]] - 1.0) if x["name"] in tab else float("inf")
        worst = max(worst, rel)
        if rel > BAR["rd_rel"]:
            bad.append(x["name"])
    check("RD", f"the reader (rms_at on the stored rows) reproduces #305's printed rms at all {len(tab)} members to {BAR['rd_rel']:g}", len(tab) == len(mems) == 22 and not bad,
          f"largest relative difference {worst:.1e}" + (f"; differs: {bad}" if bad else ""))

    print("\n== The fit of (c1, c2) on the 21 asymmetric training members, against the frozen values")
    data = asym_data(mems)
    c_fit = fit_c(data)
    print(f"    fitted (c1, c2) = ({c_fit[0]:.6f}, {c_fit[1]:.6f}); frozen in the design ({C_FROZEN[0]}, {C_FROZEN[1]})")
    rel = max(abs(c_fit[0] / c_fr[0] - 1.0), abs(c_fit[1] / c_fr[1] - 1.0))
    check("CFG", f"the refit over the 21 asymmetric members equals the frozen (c1, c2) to {BAR['cfg_rel']:g} relative", rel <= BAR["cfg_rel"], f"relative difference {rel:.1e}")

    print("\n== Training members: observed rms, predicted rms with the frozen (c1, c2), factor (in sample), and the leave-one-member-out factor")
    print("    member   gamma_1   rdot_th      S(window max)  rms_at       predicted    pred/obs  factor   LOO factor")
    ins, loo = {}, {}
    for k in sorted(data):
        ck = fit_c(data, excl=(k,))
        pr = predict(data[k][0], c_fr)
        ins[k] = factor(pr, data[k][1])
        loo[k] = factor(predict(data[k][0], ck), data[k][1])
    for x in mems:
        k = x["name"]
        if k not in data:
            continue
        f_ = data[k][0]
        print(f"    {k:7s}  {x['mem']['g1']:.5f}  {x['sp']:+.3e}  {max(v['S'] for v in f_):.2e}   {data[k][1]:.3e}   {predict(f_, c_fr):.3e}   {predict(f_, c_fr) / data[k][1]:.2f}      {ins[k]:.2f}     {loo[k]:.2f}")
    mi, ml = max(ins, key=ins.get), max(loo, key=loo.get)
    check("TIN", f"in sample, the frozen predictor is within {BAR['ins']:g} at all 21 asymmetric members (a descriptive bar from the development spread, not the issue's {FACT:g})", ins[mi] <= BAR["ins"], f"largest factor {ins[mi]:.2f} at {mi}")
    check("TLO", f"leave one member out (refit on 20, predict the 21st): within {BAR['loo']:g} at every member", loo[ml] <= BAR["loo"], f"largest factor {loo[ml]:.2f} at {ml}")
    n15 = sum(1 for v in ins.values() if v <= FACT)
    check("ACC-TRAIN", f"acceptance, training part: in sample, all 21 asymmetric members within the factor {FACT:g}", ins[mi] <= FACT, f"{n15} of 21 within {FACT:g}; largest factor {ins[mi]:.2f} at {mi}")
    xb = next(x for x in mems if x["name"] == "B0")
    fb = slice_features(xb["e"], xb["mem"]["t_dep"])
    print(f"    B0 (gamma_1 = {xb['mem']['g1']:+.1e}): rms_at {rms_ref(xb['e'], xb['mem']['t_dep']):.2e}; the law gives {predict(fb, c_fr):.1e}; the symmetric member has M_+ = M_- by mirror symmetry (#213), its rms is a roundoff floor, outside the law")
    check("B0", f"B0 within the factor {FACT:g} of the law (declared outside the law's domain: the symmetric member)", factor(predict(fb, c_fr), rms_ref(xb["e"], xb["mem"]["t_dep"])) <= FACT,
          f"factor {factor(predict(fb, c_fr), rms_ref(xb['e'], xb['mem']['t_dep'])):.1e}", gate=False)

    print("\n== The candidate forms (selection record, training members only): in-sample and leave-one-out largest factors")
    forms = select_forms(data)
    for lab, c, fi, ni, fl, nl, n15, _ in forms:
        print(f"    {lab:38s} c = ({c[0]:.4g}, {c[1]:.4g})  in sample {fi:6.2f} ({ni:6s}), {n15} of {len(data)} within {FACT:g}; leave one out {fl:6.2f} ({nl})")

    check_planted(c_fr)
    ys, fy = stage2(raw, mems, data, c_fr, ins, fb)
    ph = posthoc_rows(raw, c_fr)
    describe(mems, ys, ph, c_fr)
    forms_on_new(forms, ys + ph)
    return finish(t0, baseline)


def mutations_cmd(raw, jobs=3):
    """Every mutation as its own process (at most `jobs` at a time): the exit code must be non-zero and the newly fired checks equal the declared set."""
    base = [sys.executable, os.path.abspath(__file__), "analyze", f"--raw={raw}"]
    env = dict(os.environ, OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    todo, running, done = sorted(MUTATIONS), {}, {}
    while todo or running:
        while todo and len(running) < jobs:
            name = todo.pop(0)
            running[name] = (subprocess.Popen(["nice", "-n", "10"] + base + [f"--mutate={name}", "--baseline=" + ",".join(BASELINE)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env), time.time())
        for name in list(running):
            p, t0 = running[name]
            if p.poll() is not None:
                out, err = p.communicate()
                last = [ln for ln in out.splitlines() if ln.startswith(f"mutation {name}:")]
                done[name] = (p.returncode != 0 and bool(last) and last[0].endswith("MATCH"))
                print(f"{name:13s} exit {p.returncode}  {last[0] if last else err[-200:]}  ({time.time() - t0:.0f} s)", flush=True)
                del running[name]
        time.sleep(2)
    allok = all(done.values())
    print("all mutations exit non-zero and newly fire exactly their declared sets" if allok else "SOME MUTATION DID NOT FIRE ITS DECLARED SET")
    return 0 if allok else 1


BASELINE = ("ACC-TRAIN", "B0", "BLIND", "ACC-24", "ACC-25", "PH-#320", "PH-#342")


def main():
    global MUT
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 2
    cmd, opts = args[0], {a.split("=")[0]: (a.split("=", 1)[1] if "=" in a else True) for a in args[1:]}
    MUT = opts.get("--mutate")
    raw = os.path.expanduser(opts.get("--raw", RAW_DEFAULT))
    baseline = opts["--baseline"].split(",") if opts.get("--baseline") else list(BASELINE)
    if cmd == "analyze":
        return analyze(raw, baseline)
    if cmd == "mutations":
        set_raw(raw)
        return mutations_cmd(raw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
