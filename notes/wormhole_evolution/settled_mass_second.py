#!/usr/bin/env python3
"""Is the second-order part of the departure reading the same for every member, and where does e12's first-order part come from? (#318). D = 4, delta = 1e-8, h = 0.005.

#296 found that the pair's mean profile, read where the unstable mode's part |odd|/r_tuned reaches eps, carries a second-order part of the mode: at the static member B = 0
r_th - 1 = -1.41 eps^2 and rdot_th = -3.24 eps^2, and at the member B = 0.1 (gamma_1 = 0.048) the delta scan gives the same to 4 %. V3 (#317) subtracts B = 0's part from every member.
This driver (a) predicts from the stored bisections the first-order mode in the mean of the delta = 1e-12 and 1e-11 pairs and its effect on the reading (part 1, stored runs only), and
(b) runs a pair at delta/10 on seven members and reads it at eps = 1e-3 at the moment the stored delta = 1e-8 pair is read at eps = 1e-2 (part 2).

A thin driver over #296's settled_mass_eps.py (its `read`, `entry`, `fit_pred`, #266's `member_at` and #267's `speed_at` through it), #305's settled_mass_route4.py (the X members) and #295's, #283's,
#266's, #267's scripts below them, all imported unchanged.

    python3 settled_mass_second.py pair --member=NAME --e=9 --out=DIR       the pair p*_h -/+ 10^-e of one member (stored p*_h from --pstore), as #266's `member`
    python3 settled_mass_second.py analyze --raw=DIR [--part=record|dev] [--mutate=NAME] [--baseline=FILE]

Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4, M = r/2 on the apparent horizon. Status words as in AGENTS.md: every number is numerical evidence.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_eps as E            # noqa: E402  (#296's driver: the reading of a member at departure, the form's fit; imports #295's, #283's, #266's, #267's unchanged)
import settled_mass_route4 as R4        # noqa: E402  (#305's driver: the X members)
r, b, m, g, tl = E.r, E.b, E.m, E.g, E.tl

FAM = "G"
H = 0.005
SQ2 = math.sqrt(2.0)
RAW_ROOT = E.RAW_ROOT
I266, I283, I295 = E.I266, E.I283, E.I295
I305 = os.path.join(RAW_ROOT, "I305-mac")
EPS_LO, EPS_HI = 1e-3, 1e-2

# the seven members of #318: name -> (route spec (B, xc, w), root of its stored run, tag of the stored run); the pair at delta = 1e-8 is stored, the one at delta/10 is new
SPECS = {
    "W3": ((0.1909, 3.0, 1.0), I283),
    "C3": ((0.09576, 4.0, 0.5), I283),
    "N3": ((0.136, 3.5, 0.75), I295),
    "B0.125": ((0.125, 3.0, 0.5), I266),
    "X1": ((0.09112, 4.0, 1.5), I305),
    "X2": ((0.1695, 4.0, 1.5), I305),
    "X3": ((0.2044, 4.0, 1.5), I305),
}
NAMES = tuple(SPECS)
assert [(n, s) for n, s, _ in R4.POINTS4] == [(n, SPECS[n][0]) for n in ("X1", "X2", "X3")]
assert dict(E.SPEC)["W3"] == SPECS["W3"][0] and dict(E.SPEC)["C3"] == SPECS["C3"][0] and dict(E.SPEC)["N3"] == SPECS["N3"][0]


def stored_dir(name):
    """The stored delta = 1e-8 run of a member at h = 0.005 (read only)."""
    spec, root = SPECS[name]
    if name == "B0.125":
        return f"{I266}/runs/G_B0.125/h{H:g}"
    return os.path.join(root, "runs", R4.r.tag_of(FAM, spec), f"h{H:g}")



EPS_PAIR = (EPS_LO, EPS_HI)
BAR_PD = 0.10                                   # |rho - 1| of the issue's acceptance
BAR_SAME = 0.01                                 # t_dep of the two readings of the same moment
FACT = 2.0                                      # the issue's factor 2 on +374e-6
E12_INSAMPLE = 374e-6                           # e12's in-sample error at eps = 1e-2 of the fifteen's fit (the issue's number; reproduced by NINE)
NEED_V, NEED_R = (1.19, 1.41, 1.44), (2.05, 3.2, 3.3)           # #317's ratios that would close the miss at X1-X3, as printed (rdot_th; r_th)
I267 = E.I267
I253 = os.path.join(RAW_ROOT, "I253-rpi5")
I317 = os.path.join(RAW_ROOT, "I317-mac")
I40REV = os.path.join(RAW_ROOT, "I40-mac-review")
SCAN = (("e7", "B0.1"), ("B0.1", "e9"), ("e9", "e10"), ("e10", "e11"))      # (stored pair read at 1e-2, pair at delta/10 read at 1e-3): #296's same-moment pairs
E_SCAN = (("e7", 1e-7), ("B0.1", 1e-8), ("e9", 1e-9), ("e10", 1e-10), ("e11", 1e-11), ("e12", 1e-12))
MUT = None
PART = "record"
BASE = set()
results = []


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'POST HOC, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc or reported, gating nothing), {nfail} gating checks failed, {nph} non-gating checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        want = sorted(set(MUTATIONS.get(MUT, [])) - BASE)
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# the reading: #266's member_at (rows every 0.5 in t, linear interpolation) = A, the mean locus on its own grid = B, #267's speed_at
# --------------------------------------------------------------------------------------------------------------------
def load_dir(d):
    return dict(h=H, d=d, loc=dict(np.load(os.path.join(d, "member", "locus.npz"))), m=json.load(open(os.path.join(d, "member", "member.json"))))


def stored(name):
    return load_dir(stored_dir(name))


RUNS_DIR = None


def newpair(raw, name):
    return load_dir(os.path.join(RUNS_DIR or os.path.join(raw, "runs"), name, f"h{H:g}", "e9"))


def read_pair(e, eps):
    """Member at departure (A: r_th by linear interpolation of the stored rows, gamma_1 as #266), r_th on the locus's own grid (B), and the throat's speed there."""
    if mut("eps_swap"):
        eps = {EPS_LO: EPS_HI, EPS_HI: EPS_LO}.get(eps, eps)
    mem = b.member_at(e, eps, "m")
    t, tau, r, odd = m.pair_arrays(e["loc"])
    td_ = mem["t_dep"]
    rfine = float(np.interp(td_, t, r)) if np.isfinite(td_) else float("nan")
    return dict(t=td_, g1=mem["g1"], rth=mem["r_th"], rfine=rfine, rdot=m.speed_at(e["loc"], td_))


def diff(N, S):
    """The new pair read at eps = 1e-3 minus the stored pair read at eps = 1e-2, at the same moment (the delta scan's definition, #296)."""
    n, s = read_pair(N, 2e-3 if mut("same_moment_off") else EPS_LO), read_pair(S, EPS_HI)
    sg = -1.0 if mut("d_sign") else 1.0
    return dict(n=n, s=s, **{k: sg * (n[k2] - s[k2]) for k, k2 in (("dt", "t"), ("dg", "g1"), ("dr", "rth"), ("drf", "rfine"), ("dv", "rdot"))})


def d_b0():
    """B = 0's difference of its two readings (static member: r_th - 1 and rdot_th are the second-order part itself)."""
    e = E.entry("B0", H)
    d = diff(e, e)
    if mut("b0_scale"):
        d = dict(d, dr=1.2 * d["dr"], drf=1.2 * d["drf"], dv=1.2 * d["dv"])
    return d


def ratios(d, d0):
    return dict(rr=d["dr"] / d0["dr"], rf=d["drf"] / d0["drf"], rv=d["dv"] / d0["dv"])


def interp_factor(e, t_dep, rows_dt=0.5, t0=3.0):
    """Description: the factor by which linear interpolation of the rows overestimates a term growing as e^{2 lambda t} at t_dep (lambda from the stored odd part), and the cell position x."""
    t, tau, r, odd = m.pair_arrays(e["loc"])
    k = int(np.searchsorted(t, t_dep))
    lam = float(np.log(abs(odd[k + 50] / odd[k - 50])) / (t[k + 50] - t[k - 50]))
    G = math.exp(2.0 * lam * rows_dt)
    x = ((t_dep - t0) / rows_dt) % 1.0
    return ((G - 1.0) * x + 1.0) / G ** x, x, lam


# --------------------------------------------------------------------------------------------------------------------
# printed numbers of earlier notes
# --------------------------------------------------------------------------------------------------------------------
def parse296():
    """#296's printed same-moment pair differences, B = 0's readings and the fifteen's e12 in-sample error and coefficients."""
    import re
    txt = open(E.os.path.join(HERE, "settled_mass_eps_output.txt")).read().splitlines()
    pairs = {}
    for ln in txt:
        mt = re.match(r"\s+(\S+)@1e-2 vs (\S+)@1e-3: t_dep (\S+) vs (\S+); r_th\(1e-3 pair\) - r_th\(1e-2 pair\) (\S+); gamma_1 (\S+); rdot_th (\S+)\s*$", ln)
        if mt:
            pairs[(mt.group(1), mt.group(2))] = dict(dt=(float(mt.group(4)) - float(mt.group(3)), 1e-3), dr=E.pnum(mt.group(5)), dg=E.pnum(mt.group(6)), dv=E.pnum(mt.group(7)))
    out = dict(pairs=pairs)
    for i, ln in enumerate(txt):
        if ln.strip().startswith("B0 ") and "|" in ln:
            f = ln.split("|")
            rth, rdot = f[2].split(), f[3].split()
            out["b0"] = dict(rth=(E.pnum(rth[0]), E.pnum(rth[1])), rdot=(E.pnum(rdot[0]), E.pnum(rdot[1])))
        if ln.strip().startswith("fifteen at eps = 0.01:"):
            mt = re.search(r"\(a, b, c\) = (\S+), (\S+), (\S+);", ln)
            out["co15"] = [E.pnum(mt.group(k)) for k in (1, 2, 3)]
            out["ins15"] = {n: float(v) for n, v in re.findall(r"(\S+) ([+-]\d+)(?:,|$)", txt[i + 1].split(":", 1)[1].strip())}
    return out


def parse317():
    import re
    txt = open(os.path.join(I317, "record", "analyze_record.3.log")).read().splitlines()
    for ln in txt:
        if ln.strip().startswith("V3_1e-2") and "X1" in ln:
            return {k: E.pnum(v) for k, v in re.findall(r"(X\d) (\S+?)(?:,|;)", ln)}
    return {}


# --------------------------------------------------------------------------------------------------------------------
# part 1: the first-order mode in the pair's mean, from the stored bisections
# --------------------------------------------------------------------------------------------------------------------
def bisections():
    mac = json.load(open(f"{I267}/runs/G_B0.1/h{H:g}/pstar/summary.json"))
    dh = json.load(open(f"{I253}/runs/pstar_G_h0.005.json"))
    rev = json.load(open(f"{I40REV}/rerun_1/D4_G_h0.005/summary.json"))
    if mut("bis_off"):
        rev["lo"] += 1e-16
    return mac, dh, rev


def predictors(mac, dh):
    """D (p*_h - p_c) of the three predictors: PA1 (magnitude), PA2s (signed), PA2b (magnitude bound)."""
    lo, hi, ps = mac["lo"], mac["hi"], mac["ps"]
    zlo, zhi = (lo, hi) if mut("zone_one_path") else (min(lo, dh["lo"]), max(hi, dh["hi"]))
    return dict(PA1=0.5 * (hi - lo), PA2s=ps - 0.5 * (zlo + zhi), PA2b=max(ps - zlo, zhi - ps), zone=(zlo, zhi))


def mode_effect(e, eps, m1, co, M0):
    """The effect of a first-order mode of amplitude m1 (in units of the odd part) in the pair's mean on the reading at eps and on the form's residual (see the README's model)."""
    m1 = -m1 if mut("m1_sign") else m1
    mem = b.member_at(e, eps, "m")
    mem_a = b.member_at(e, eps, "a")
    td_ = mem["t_dep"]
    t, rt, odd = b.odd_from_loc(e["loc"])
    tt, tau, r, odd2 = m.pair_arrays(e["loc"])
    if mut("lam_off"):
        tau = tt.copy()
    rd = E.td.rdot_local(tau, odd2)
    ok = np.isfinite(rd)
    dv = m1 * float(np.interp(td_, tt[ok], rd[ok])) * (1.2 if mut("dv_scale") else 1.0)
    dr_b = m1 * float(np.interp(td_, t, odd))
    rows = e["m"]["rows"]
    ts = np.array([x["t"] for x in rows])
    k = min(max(int(np.searchsorted(ts, td_)), 1), len(rows) - 1)
    w = (td_ - rows[k - 1]["t"]) / (rows[k]["t"] - rows[k - 1]["t"])
    o_rows = [float(np.interp(rows[j]["t"], t, odd)) for j in (k - 1, k)]
    dr = m1 * (o_rows[0] + w * (o_rows[1] - o_rows[0]))                    # the rows' linear interpolation, as the reader's r_th
    dg = m1 * (mem["g1"] - mem_a["g1"])
    rdv = m.speed_at(e["loc"], td_)
    g1, rth = mem["g1"], mem["r_th"]
    f = M0 + co[0] * g1 + co[1] * g1 ** 2 + co[2] * rdv
    S = -(f * dr + rth * (co[0] + 2 * co[1] * g1) * dg + rth * co[2] * dv)
    return dict(dr=dr, dr_b=dr_b, dv=dv, dg=dg, S=S, t_dep=td_, rth=rth, g1=g1, rdot=rdv)


# --------------------------------------------------------------------------------------------------------------------
# planted pairs
# --------------------------------------------------------------------------------------------------------------------
def planted_pair(delta, K, m1=0.0, static=False, h=H):
    """A planted pair: the mean throat locus r_t(t) + K eps^2 r_t + m1 q, odd q = Q0 delta e^{lambda t} r_t (eps = q/r_t), rows every 0.5 in t from the exact static member of the planted (r_th, gamma_1)."""
    dt = h / SQ2
    t = np.arange(2.0, 34.0, dt)

    def traj(tt):
        if static:
            return np.ones_like(np.asarray(tt, float)), np.zeros_like(np.asarray(tt, float))
        return m.planted_traj(np.asarray(tt, float))

    def shift(tt):
        rt, _ = traj(tt)
        q = m.Q0 * delta * np.exp(m.LAM_T * np.asarray(tt, float)) * rt
        return K * (q / rt) ** 2 * rt + m1 * q, q

    rt, g1t = traj(t)
    sh, q = shift(t)
    s = np.arange(len(t))
    loc = dict(s_a=s, s_b=s, t_a=t, t_b=t, tau_a=0.97 * t, tau_b=0.97 * t, r_a=rt + sh - q, r_b=rt + sh + q)
    rows = []
    r_pts = np.array(tl_STALL(), float)
    for tk in np.arange(3.0, 30.0 + 1e-9, 0.5):
        rk, gk = (float(x[()]) for x in traj(np.array(tk)))
        shk, _ = shift(np.array(tk))
        rk = rk + float(shk)
        s_k = gk / math.sqrt(1 + gk * gk)
        Mp, Mm = E.tl.member_M(2, rk, s_k, r_pts * rk)
        rows.append(dict(s=int(round(tk * SQ2 / h)), t=float(tk), r_th=rk, r_th_a=rk, rr_m=(r_pts * rk).tolist(), Mp_m=Mp.tolist(), Mm_m=Mm.tolist(), rr_a=(r_pts * rk).tolist(), Mp_a=Mp.tolist(), Mm_a=Mm.tolist()))
    return dict(h=h, loc=loc, m=dict(rows=rows)), (lambda tt: traj(tt)[0] + shift(tt)[0])


def tl_STALL():
    return E.tl.STALL["r_pts"]


# --------------------------------------------------------------------------------------------------------------------
# the new runs: the pair p*_h -/+ 10^-e, p*_h the stored one (copied under --pstore, so the pair is centred on the stored point)
# --------------------------------------------------------------------------------------------------------------------
def pair_cmd(name, e, out, pstore):
    spec = SPECS[name][0]
    print(f"pair {name} spec {spec} e {e:g} h {H:g} pstore {pstore}", flush=True)
    b.member_cmd(FAM, spec, H, out, pstore, e=float(e))



# --------------------------------------------------------------------------------------------------------------------
# planted checks
# --------------------------------------------------------------------------------------------------------------------
def check_planted():
    """PL1: planted second-order parts of known ratios through the part 2 code. PL2: a planted first-order mode through the real reader and the model of part 1."""
    delta, KB = 1e-8, -1.41
    eB = planted_pair(delta, KB, static=True)[0]
    d0 = diff(eB, eB)
    worst_b, worst_a, worst_v, flags = 0.0, 0.0, 0.0, {}
    from scipy.optimize import brentq

    def t_dep_exact(K, dl, eps):
        """The planted departure time: q / (r_t + K (q / r_t)^2 r_t) = eps, solved exactly (the reader divides by the mean's throat radius)."""
        def f(tt):
            rt = float(m.planted_traj(np.array(tt))[0][()])
            q = m.Q0 * dl * math.exp(m.LAM_T * tt) * rt
            return q / (rt + K * (q / rt) ** 2 * rt) - eps
        return brentq(f, 5.0, 17.0, xtol=1e-14)

    def a_expect(K, dl, eps):
        """A's r_th at the planted departure time: the two bracketing planted rows (evaluated analytically) interpolated linearly."""
        tdep = t_dep_exact(K, dl, eps)
        tk0 = 3.0 + 0.5 * math.floor((tdep - 3.0) / 0.5)
        r0, r1 = (planted_pair_rt(K, dl, tk) for tk in (tk0, tk0 + 0.5))
        return r0 + (tdep - tk0) / 0.5 * (r1 - r0)

    for rho in (1.0, 0.7, 1.3, 1.15, 1.05):
        K_x = KB * (1.15 * rho if mut("plant_ratio") else rho)
        S_, _ = planted_pair(delta, K_x)
        N_, _ = planted_pair(delta / 10.0, K_x)
        d = diff(N_, S_)
        q = ratios(d, d0)
        rt_dep = float(m.planted_traj(np.array(t_dep_exact(K_x, delta, EPS_HI)))[0][()])
        exp_ = rho * rt_dep                                                     # the planted law is K eps^2 r_t: the ratio to B = 0's (r_t = 1) carries r_t at the moment
        aN, aS = a_expect(K_x, delta / 10.0, EPS_LO), a_expect(K_x, delta, EPS_HI)
        worst_b = max(worst_b, abs(q["rf"] - exp_))
        worst_v = max(worst_v, abs(q["rv"] - exp_))
        flags[rho] = (abs(q["rf"] - 1.0) > BAR_PD, abs(q["rv"] - 1.0) > BAR_PD)
        worst_a = max(worst_a, abs((d["n"]["rth"] - d["s"]["rth"]) - (aN - aS)))
    check("PL1", "planted second-order parts of ratio 1.0, 0.7, 1.3, 1.15, 1.05 times B = 0's (K eps^2, the mean's speed the exact derivative, rows every 0.5 in t) through the part 2 code: B (fine r_th) and rdot_th recover the ratio times r_t at the moment (the planted law is K eps^2 r_t) to 2e-3, "
          "A's d r_th equals the independent interpolation of the two planted rows to 1e-8, and the 10 % test flags 1.15 and not 1.05",
          worst_b <= 2e-3 and worst_v <= 2e-3 and worst_a <= 1e-8 and flags[1.15] == (True, True) and flags[1.05] == (False, False) and flags[1.0] == (False, False),
          f"max |recovered - planted|: r_th (B) {worst_b:.1e}, rdot_th {worst_v:.1e}; A's d r_th against the independent interpolation {worst_a:.1e}; flags 1.15 {flags[1.15]}, 1.05 {flags[1.05]}")
    # PL2: a planted first-order mode through the reader
    ok2, det = True, []
    for m1 in (+0.05, -0.05):
        base, _ = planted_pair(1e-9, KB)
        pl, _ = planted_pair(1e-9, KB, m1=m1)
        rb, rp = read_pair(base, EPS_HI), read_pair(pl, EPS_HI)
        mod = mode_effect(base, EPS_HI, m1, (0.0, 0.0, 0.0), E.M0)
        e_r = abs((rp["rfine"] - rb["rfine"]) - mod["dr_b"]) / abs(mod["dr_b"])
        e_v = abs((rp["rdot"] - rb["rdot"]) - mod["dv"]) / abs(mod["dv"])
        ok2 = ok2 and e_r <= 0.05 and e_v <= 0.05
        det.append(f"m1 {m1:+.2f}: d r_th (B) reader {rp['rfine'] - rb['rfine']:+.3e} model {mod['dr_b']:+.3e} ({e_r:.1e}), d rdot reader {rp['rdot'] - rb['rdot']:+.3e} model {mod['dv']:+.3e} ({e_v:.1e})")
    check("PL2", "a planted first-order mode m1 = +-0.05 in the mean (r_a, r_b + m1 q) through the real reader (r_th on the fine locus, speed_at): the shifts equal the model's m1 odd(t_dep) and m1 rdot_local(odd) to 5 %", ok2, "; ".join(det))


def planted_pair_rt(K, delta, tk):
    """The planted member's mean throat radius at tk (the row value), evaluated independently of planted_pair's rows."""
    rt, _ = m.planted_traj(np.array(tk))
    rt = float(rt[()])
    q = m.Q0 * delta * math.exp(m.LAM_T * tk) * rt
    return rt + K * (q / rt) ** 2 * rt


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def analyze_cmd(raw):
    t0 = time.time()
    pr = parse296()
    d0 = d_b0()
    print(f"== B = 0 (the static member, stored pair at delta = 1e-8): its two readings at the same pair; d0 = reading(1e-3) - reading(1e-2)")
    e_b0 = E.entry("B0", H)
    for eps in EPS_PAIR:
        q = read_pair(e_b0, eps)
        ifac, x, lam = interp_factor(e_b0, q["t"])
        print(f"    eps {eps:g}: t_dep {q['t']:.3f}  r_th - 1 {q['rth'] - 1:+.4e} (fine {q['rfine'] - 1:+.4e})  rdot_th {q['rdot']:+.4e}  cell position {x:.3f}, A's interpolation factor of the e^(2 lambda t) term {ifac:.3f} (lambda {lam:.3f})")
    print(f"    d0: r_th {d0['dr']:+.4e} (fine {d0['drf']:+.4e}), rdot_th {d0['dv']:+.4e}, gamma_1 {d0['dg']:+.2e}")
    # ---- B0REF
    b0p = pr["b0"]
    ref_r = b0p["rth"][0][0] - b0p["rth"][1][0]
    tol_r = b0p["rth"][0][1] + b0p["rth"][1][1]
    ref_v = b0p["rdot"][0][0] - b0p["rdot"][1][0]
    tol_v = b0p["rdot"][0][1] + b0p["rdot"][1][1]
    check("B0REF", "B = 0's d0 equals the difference of #296's printed readings (r_th 6 digits, rdot_th 4 digits)", abs(d0["dr"] - ref_r) <= tol_r and abs(d0["dv"] - ref_v) <= tol_v,
          f"r_th {d0['dr']:+.4e} vs {ref_r:+.4e} (tol {tol_r:.0e}); rdot_th {d0['dv']:+.4e} vs {ref_v:+.4e} (tol {tol_v:.0e})")
    # ---- the delta scan control (the same function; #296's printed differences)
    print("\n== The delta scan: the stored pair at delta = 10^-e read at eps = 1e-2 and the pair at 10^-(e+1) read at eps = 1e-3 (gamma_1 = 0.048). The same code as the seven members")
    scan_rows, ok_scan = [], True
    for sn, nn in SCAN:
        d = diff(E.entry(nn, H), E.entry(sn, H))
        q = ratios(d, d0)
        pp = pr["pairs"][(sn, nn)]
        good = all(abs(d[k] - pp[k][0]) <= pp[k][1] + 1e-12 for k in ("dr", "dg", "dv")) and abs(d["dt"] - pp["dt"][0]) <= pp["dt"][1] + 1e-12
        ok_scan = ok_scan and good
        ifac, x, lam = interp_factor(E.entry(sn, H), d["s"]["t"])
        scan_rows.append((sn, nn, d, q))
        print(f"    {sn}@1e-2 vs {nn}@1e-3: t_dep {d['s']['t']:.3f} (diff {d['dt']:+.3f}); d r_th {d['dr']:+.3e} (fine {d['drf']:+.3e}) rho_r {q['rr']:.3f} (fine {q['rf']:.3f}); d rdot_th {d['dv']:+.3e} rho_v {q['rv']:.3f}; d gamma_1 {d['dg']:+.2e}; "
              f"cell {x:.2f}, interpolation factor {ifac:.3f}; printed by #296: r_th {pp['dr'][0]:+.2e}, gamma_1 {pp['dg'][0]:+.2e}, rdot_th {pp['dv'][0]:+.2e}  [{'equal' if good else 'DIFFERENT'}]")
    check("REP296", "the part 2 code reproduces #296's four printed delta-scan pair differences (r_th, gamma_1, rdot_th, t_dep) to the half unit of the last printed digit", ok_scan)
    # ---- the pairs of this part
    if PART == "dev":
        pairs = [(f"{sn}/{nn}", d, q) for sn, nn, d, q in scan_rows]
        print("\n== Part 2, development partition: the four scan pairs stand for the seven members")
    else:
        pairs = []
        print(f"\n== Part 2: the seven members (stored delta = 1e-8 pair at eps = 1e-2, new delta = 1e-9 pair at eps = 1e-3)")
        miss = []
        for n in NAMES:
            if mut("run_miss") and n == "W3":
                miss.append(n)
                continue
            if not os.path.exists(os.path.join(RUNS_DIR or os.path.join(raw, "runs"), n, f"h{H:g}", "e9", "member", "member.json")):
                miss.append(n)
        check("RUNS", "the seven new pairs are complete (member.json and locus.npz)", not miss, f"missing {miss}" if miss else "")
        for n in NAMES:
            if n in miss:
                continue
            S, N = stored(n), newpair(raw, n)
            d = diff(N, S)
            pairs.append((n, d, ratios(d, d0), S, N))
    if PART == "record":
        ok_cfg = True
        det = []
        for n, d, q, S, N in pairs:
            spec, root = SPECS[n]
            tag = R4.r.tag_of(FAM, spec)
            ps_store = json.load(open(os.path.join(raw, "pstar_store", tag, f"h{H:g}", "pstar", "summary.json")))["ps"]
            ps_src = json.load(open(os.path.join(stored_dir(n), "pstar", "summary.json")))["ps"]
            good = N["m"]["ps"] == ps_store == ps_src == S["m"]["ps"] and N["m"]["e"] == (8.0 if mut("cfg_e") else 9.0) and S["m"]["e"] == 8.0 and "collapse" in N["m"]["ev40_a"] and "expand" in N["m"]["ev40_b"]
            ok_cfg = ok_cfg and good
            det.append(f"{n} ps {ps_src:.17g}{'' if good else ' DIFFERENT'}")
        check("CFG", "each new pair is centred on the stored p*_h bit for bit (the copy, the source, the stored and the new member.json), e = 9 against 8, collapse on the lower side and expansion on the upper", ok_cfg and bool(pairs), "; ".join(det))
    ok_same = all(abs(d["dt"]) <= BAR_SAME for _, d, *_ in pairs)
    check("SAME", f"the new pair at eps = 1e-3 and the stored pair at eps = 1e-2 reach the same moment: |t_dep difference| <= {BAR_SAME:g}", ok_same and bool(pairs),
          ", ".join(f"{n} {d['dt']:+.4f}" for n, d, *_ in pairs))
    # ---- the table
    print(f"\n   member       gamma_1   t_dep(S)  d r_th      rho_r(A)  rho_r(B,fine)  d rdot_th    rho_v   d gamma_1   A-interp. factor / B = 0's")
    ok_pd, bad = True, []
    for it in pairs:
        n, d, q = it[0], it[1], it[2]
        e_s = it[3] if PART == "record" else E.entry(n.split("/")[0], H)
        ifac, x, lam = interp_factor(e_s, d["s"]["t"])
        ifac0 = interp_factor(e_b0, read_pair(e_b0, EPS_HI)["t"])[0]
        inside = abs(q["rr"] - 1.0) <= BAR_PD and abs(q["rv"] - 1.0) <= BAR_PD
        ok_pd = ok_pd and inside
        if not inside:
            bad.append(n)
        print(f"   {n:<12} {d['s']['g1']:.5f}  {d['s']['t']:.3f}   {d['dr']:+.3e}   {q['rr']:.4f}    {q['rf']:.4f}        {d['dv']:+.3e}   {q['rv']:.4f}   {d['dg']:+.2e}   {ifac:.3f} / {ifac0:.3f} = {ifac / ifac0:.3f}   [{'inside' if inside else 'OUTSIDE'} 10 %; B {'inside' if abs(q['rf'] - 1) <= BAR_PD else 'OUTSIDE'}]")
    check("PD2", f"the r_th and rdot_th differences of the same moment are within {BAR_PD:.0%} of B = 0's at every member (A: the reader as is)", ok_pd and bool(pairs),
          "outside: " + ", ".join(bad) if bad else "all inside")
    check("PD2B", f"the same with r_th on the locus's own grid (B), rdot_th as above", all(abs(q["rf"] - 1.0) <= BAR_PD and abs(q["rv"] - 1.0) <= BAR_PD for _, _, q, *_ in pairs), "", ph=True)
    # ---- X1-X3: the ratios against the ones that would close the miss, X's own part in V3's frozen fit
    if PART == "record":
        x_report(pairs, d0, raw)
    # ---- part 1
    part1(pr)
    check_planted()
    check_rep318(raw)
    return finish(t0)


def check_rep318(raw):
    ok, det = True, []
    for n in ("X1", "B0.125"):
        a = stored(n)
        d = os.path.join(raw, "dev", "rep", f"{n}_e8")
        if not os.path.exists(os.path.join(d, "locus.npz")):
            ok = False
            det.append(f"{n}: missing")
            continue
        L = dict(np.load(os.path.join(d, "locus.npz")))
        J = json.load(open(os.path.join(d, "member.json")))
        eq_l = set(L) == set(a["loc"]) and all(np.array_equal(L[k], a["loc"][k]) for k in L)
        eq_r = J["rows"] == a["m"]["rows"] and J["ps"] == a["m"]["ps"] and J["t_dep"] == a["m"]["t_dep"] and J["cross_a"] == a["m"]["cross_a"] and J["ev40_b"] == a["m"]["ev40_b"]
        if mut("rep_off"):
            eq_l = eq_l and False
        ok = ok and eq_l and eq_r
        det.append(f"{n}: locus {'equal' if eq_l else 'DIFFERENT'}, rows/ps/t_dep/events {'equal' if eq_r else 'DIFFERENT'}")
    check("REP318", "the stored delta = 1e-8 pairs of X1 and B0.125 rerun through `pair` (e = 8) equal the stored locus arrays bit for bit and the stored rows, p*_h, t_dep, events", ok, "; ".join(det))


def x_report(pairs, d0, raw):
    """X1-X3: the ratios against #317's, and X's own part subtracted in V3's frozen fit."""
    fr = json.load(open(os.path.join(I317, "frozen_v3.json")))["fits"]["V3_1e-2"]
    co, m0, b0 = list(fr["co"]), fr["m0"], fr["b0"]
    if mut("v3_coef"):
        co[2] *= 1.05
    pr317 = parse317()
    print("\n== X1-X3 in V3's frozen fit (#317, I317-mac/frozen_v3.json): residual M - r' (M_0 + a g + b g^2 + c rdot'), r' = r_th - part_r, rdot' = rdot_th - part_v")
    print(f"    frozen (a, b, c) = {co[0]:.6f}, {co[1]:.6f}, {co[2]:.6f}; M_0 {m0}; B = 0's part at eps = 1e-2: r_th - 1 {b0['dr']:+.4e}, rdot_th {b0['dv']:+.4e}")
    ok_rep, ok_need = True, True
    for n, d, q, S, N in pairs:
        if n not in ("X1", "X2", "X3"):
            continue
        s = d["s"]
        M = float(E.g.summary_g(dict(np.load(os.path.join(stored_dir(n), "chain", "series.npz"))), H)["plat1"])
        g1, rth, rdot = s["g1"], s["rth"], s["rdot"]
        form = lambda g_, r_, v_: M - r_ * (m0 + co[0] * g_ + co[1] * g_ ** 2 + co[2] * v_)      # noqa: E731
        res_b0 = form(g1, rth - b0["dr"], rdot - b0["dv"])
        f_ = m0 + co[0] * g1 + co[1] * g1 ** 2 + co[2] * (rdot - b0["dv"])
        need_v = 1.0 + res_b0 / ((rth - b0["dr"]) * co[2] * abs(b0["dv"]))
        need_r = 1.0 + res_b0 / (f_ * abs(b0["dr"]))
        k = int(n[1]) - 1
        ref_res, ref_need_v, ref_need_r = pr317.get(n, (float("nan"), 1)), NEED_V[k], NEED_R[k]
        ok_rep = ok_rep and abs(res_b0 - ref_res[0]) <= ref_res[1] + 1e-12
        ok_need = ok_need and abs(need_v - ref_need_v) <= 0.0051 and abs(need_r - ref_need_r) <= (0.0051 if k == 0 else 0.051)
        own = form(g1, rth - q["rr"] * b0["dr"], rdot - q["rv"] * b0["dv"])
        own_b = form(g1, rth - q["rf"] * b0["dr"], rdot - q["rv"] * b0["dv"])
        pg = -d["dg"] / 0.99
        own_g = M - (rth - q["rr"] * b0["dr"]) * (m0 + co[0] * (g1 - pg) + co[1] * (g1 - pg) ** 2 + co[2] * (rdot - q["rv"] * b0["dv"]))
        print(f"    {n}: M {M:.6f}  V3 (B = 0's part) residual {res_b0:+.3e} (#317 printed {ref_res[0]:+.3e})  needed ratios: rdot_th {need_v:.3f} (#317 {ref_need_v}), r_th {need_r:.3f} (#317 {ref_need_r})")
        print(f"        measured: rho_v {q['rv']:.3f} = {q['rv'] / need_v:.2f} of the needed; rho_r (A) {q['rr']:.3f} = {q['rr'] / need_r:.2f} of the needed, (B) {q['rf']:.3f} = {q['rf'] / need_r:.2f}")
        print(f"        X's own part in place of B = 0's: residual {own:+.3e} (change {own - res_b0:+.2e}); with r_th's part from B: {own_b:+.3e}; with gamma_1's part too (gamma_1 part {pg:+.2e}): {own_g:+.3e}")
    check("REPV3", "V3's frozen fit with B = 0's offsets reproduces #317's printed X1-X3 residuals to the half unit of the last digit", ok_rep)
    check("NEED", "the ratios that would close the miss, computed from the frozen fit, equal #317's 1.19, 1.41, 1.44 (rdot_th) and 2.05, 3.2, 3.3 (r_th)", ok_need)


def part1(pr):
    print("\n== Part 1: the first-order mode in the pair's mean at the delta scan (all share the Mac p*_h of B = 0.1, h = 0.005)")
    mac, dh, rev = bisections()
    ok_b = (rev["lo"] == mac["lo"] and rev["hi"] == mac["hi"] and rev.get("B") == 0.1)
    check("BIS", "the Mac bisection of B = 0.1 is reproduced bit for bit by I40-mac-review's rerun (lo, hi), and the dh610 bracket (#253's p*_h) is as wide as it", ok_b and abs((dh["hi"] - dh["lo"]) - (mac["hi"] - mac["lo"])) < 1e-15,
          f"Mac [{mac['lo']:.17g}, {mac['hi']:.17g}] width {mac['hi'] - mac['lo']:.3e}; dh610 [{dh['lo']:.17g}, {dh['hi']:.17g}] width {dh['hi'] - dh['lo']:.3e}")
    Dp = predictors(mac, dh)
    print(f"    p*_Mac - p*_dh610 = {mac['ps'] - dh['ps']:+.3e}; the brackets do not overlap: gap {dh['lo'] - mac['hi'] if dh['lo'] > mac['hi'] else mac['lo'] - dh['hi']:+.3e}; zone [{Dp['zone'][0]:.17g}, {Dp['zone'][1]:.17g}] width {Dp['zone'][1] - Dp['zone'][0]:.3e}")
    print(f"    D: PA1 |D| <= {Dp['PA1']:.3e}; PA2s D = {Dp['PA2s']:+.3e} (signed); PA2b |D| <= {Dp['PA2b']:.3e}")
    names15 = E.TRAIN9 + E.SIX
    P2 = E.readall(names15, E.EPS_B)
    M0 = E.M0 + (1e-4 if mut("m0_shift") else 0.0)
    fit = E.fit_pred(P2, names15, names15[:1], M0)
    co = fit["co"]
    ins = dict(zip(names15, fit["ins"]))
    p15 = pr["co15"]
    e12_ins = ins["e12"]
    check("NINE", "the fifteen's fit at eps = 1e-2 reproduces #296's printed coefficients and e12's in-sample error +374e-6 (the issue's number) to the half unit of the printed digit",
          all(abs(c - p[0]) <= p[1] + 1e-12 for c, p in zip(co, p15)) and abs(e12_ins * 1e6 - pr["ins15"]["e12"]) <= 0.5,
          f"(a, b, c) = {co[0]:+.6f}, {co[1]:+.6f}, {co[2]:+.6f}; e12 {e12_ins * 1e6:+.1f}e-6 (printed {pr['ins15']['e12']:+.0f})")
    rows = {}
    print(f"\n    pair   delta     eps    t_dep   | per unit m1: d r_th (A)   d rdot_th   d gamma_1   S = d(M - predicted) | PA2s: m1 {'':>9} d r_th      d rdot_th   S         | in-sample error of the fifteen (x1e-6)")
    for nm, dl in E_SCAN:
        e = E.entry(nm, H)
        for eps in (E.EPS_B, E.EPS_A):
            mo = mode_effect(e, eps, 1.0, co, M0)
            m1 = Dp["PA2s"] / dl
            sc = mode_effect(e, eps, m1, co, M0)
            rows[(nm, eps)] = (mo, m1, sc)
            insn = f"{ins[nm] * 1e6:+7.0f}" if (nm in ins and eps == E.EPS_B) else "      -"
            print(f"    {nm:<5} {dl:.0e}  {eps:.0e}  {mo['t_dep']:.3f}  |  {mo['dr']:+.3e}  {mo['dv']:+.3e}  {mo['dg']:+.3e}  {mo['S']:+.3e}  |  {m1:+.2e}  {sc['dr']:+.3e}  {sc['dv']:+.3e}  {sc['S'] * 1e6:+8.1f}e-6  |  {insn}")
    mo12, m1_12, sc12 = rows[("e12", E.EPS_B)]
    S1 = mo12["S"]
    for lab, D in (("PA1", Dp["PA1"]), ("PA2s", Dp["PA2s"]), ("PA2b", Dp["PA2b"])):
        S_ = S1 * D / 1e-12
        print(f"    {lab}: D {D:+.3e}, m1(e12) {D / 1e-12:+.4f}, S(e12, eps = 1e-2) {S_ * 1e6:+8.1f}e-6, ratio to +374e-6 {S_ / E12_INSAMPLE:+.3f}")
    m1s = E12_INSAMPLE / S1
    print(f"    m1* that gives +374e-6 exactly (the model): {m1s:+.4f}, D* = {m1s * 1e-12:+.3e} = {m1s * 1e-12 / Dp['PA1']:+.1f} x PA1's, {m1s * 1e-12 / Dp['PA2s'] if Dp['PA2s'] else float('nan'):+.1f} x PA2s's, {m1s * 1e-12 / Dp['PA2b']:+.1f} x PA2b's")
    S2 = S1 * Dp["PA2s"] / 1e-12
    ratio = S2 / E12_INSAMPLE
    check("P1G", f"the predicted y shift at e12 from the zone's signed centre (PA2s) is within a factor {FACT:g} of +374e-6 (sign included)", 1.0 / FACT <= ratio <= FACT, f"S {S2 * 1e6:+.1f}e-6, ratio {ratio:+.3f}")
    r1 = abs(S1 * Dp["PA1"] / 1e-12) / E12_INSAMPLE
    r2b = abs(S1 * Dp["PA2b"] / 1e-12) / E12_INSAMPLE
    check("P1A", f"PA1 (the Mac bracket's hi - lo, magnitude) predicts |S| within a factor {FACT:g} of +374e-6", 1.0 / FACT <= r1 <= FACT, f"|S|/374e-6 = {r1:.3f}", ph=True)
    check("P1B", f"PA2b (the zone's bound, magnitude) predicts |S| within a factor {FACT:g} of +374e-6", 1.0 / FACT <= r2b <= FACT, f"|S|/374e-6 = {r2b:.3f}", ph=True)
    print("\n    the predicted shift of PA2s at e9-e11 against the fifteen's in-sample errors there (eps = 1e-2):")
    for nm in ("e9", "e10", "e11"):
        sc = rows[(nm, E.EPS_B)][2]
        print(f"        {nm}: S {sc['S'] * 1e6:+7.1f}e-6, in-sample {ins[nm] * 1e6:+6.0f}e-6, d r_th {sc['dr']:+.2e}, d rdot_th {sc['dv']:+.2e}")
    life = life_post(rows, ins, Dp, S1, co, M0)
    return dict(S1=S1, Dp=Dp, mstar=E12_INSAMPLE / S1, S_pa=dict(PA1=S1 * Dp["PA1"] / 1e-12, PA2s=S2, PA2b=S1 * Dp["PA2b"] / 1e-12), life=life)


def life_post(rows, ins, Dp, S1, co, M0):
    """POST HOC (added after the first development run on the seven pairs; the delta scan's stored runs only). The pair's two sides carry the amplitudes k (delta + D) and k (delta - D) of the unstable mode, so
    the later crossing times of the two throats differ by dT = T_b - T_a = const - (1/lambda) ln((delta + D)/(delta - D)), a measure of the mean's first-order mode m1 = D/delta that does not use the departure reading.
    const + the second-order drift of dT per decade are taken from the linear fit of dT over log10 delta of e7, B0.1, e9, e10 (the points whose m1 is below 5e-4 for D of the zone's width); lambda from the gain of T per decade."""
    print("\n== Part 1, post hoc (added after the first development run): the first-order mode of the mean from the crossing times of the two sides (T_b - T_a of r crossing 2.0 and 3.0 on the expansion side, 0.75 and 0.5 on the collapse side)")
    h = H
    lg, d1, d2, ta, tb = [], [], [], [], []
    for nm, dl in E_SCAN:
        mm_ = E.entry(nm, H)["m"]
        ca, cb = mm_["cross_a"], mm_["cross_b"]
        t_ = lambda sl: sl * h / SQ2                   # noqa: E731
        lg.append(math.log10(dl))
        d1.append(t_(cb["e:2.0"]) - t_(ca["c:0.75"]))
        d2.append(t_(cb["e:3.0"]) - t_(ca["c:0.5"]))
        ta.append(t_(ca["c:0.75"]))
        tb.append(t_(cb["e:2.0"]))
    lg, d1, d2, ta, tb = (np.array(x) for x in (lg, d1, d2, ta, tb))
    gain = -np.polyfit(lg[:4], ta[:4], 1)[0]
    gain_b = -np.polyfit(lg[:4], tb[:4], 1)[0]
    lam = math.log(10.0) / (0.5 * (gain + gain_b)) * (0.25 if mut("lam_off") else 1.0)
    print(f"    T gains per decade of delta over e7-e10: collapse side {gain:.4f}, expansion side {gain_b:.4f}; lambda = ln 10 / mean = {lam:.4f} per unit t")
    out = {}
    for lab, dd in (("dT(e:2.0 - c:0.75)", d1), ("dT(e:3.0 - c:0.5)", d2)):
        c = np.polyfit(lg[:4], dd[:4], 1)
        dev = dd - np.polyval(c, lg)
        m1 = -np.tanh(0.5 * lam * dev)
        out[lab] = (dev, m1)
        print(f"    {lab}: " + ", ".join(f"{nm} {x:.3f}" for (nm, _), x in zip(E_SCAN, dd)) + f"; linear trend over e7-e10 {c[0]:+.4f} per decade; deviation from it (e11, e12): {dev[4]:+.4f}, {dev[5]:+.4f}; in-fit scatter {np.max(np.abs(dev[:4])):.4f}")
        print(f"        m1 = -tanh(lambda dev / 2): e11 {m1[4]:+.4f}, e12 {m1[5]:+.4f}  (D = m1 delta: {m1[5] * 1e-12:+.3e}); the model's S at e12: {S1 * m1[5] * 1e6:+.1f}e-6 (ratio to +374e-6: {S1 * m1[5] / E12_INSAMPLE:+.3f}); m1* of the reading {E12_INSAMPLE / S1:+.4f}")
    r1 = S1 * out["dT(e:2.0 - c:0.75)"][1][5] / E12_INSAMPLE
    r2 = S1 * out["dT(e:3.0 - c:0.5)"][1][5] / E12_INSAMPLE
    life_ret = dict(m1={k: v[1][5] for k, v in out.items()}, S={k: S1 * v[1][5] for k, v in out.items()})
    check("LIFE", f"POST HOC: the first-order mode measured from the crossing times of the two sides gives e12's shift S within a factor {FACT:g} of +374e-6 (both crossing pairs)", 1.0 / FACT <= r1 <= FACT and 1.0 / FACT <= r2 <= FACT, f"ratios {r1:+.3f}, {r2:+.3f}", ph=True)
    return life_ret


MUTATIONS = {      # name: the checks it newly fails (those failing without a mutation, --baseline, excluded); computed on the development pairs (raw I318-mac dev/runs_dev, dev/mut) before being declared in the README stage 2
    "eps_swap": ["B0REF", "NEED", "PD2B", "PL1", "PL2", "REP296", "REPV3", "SAME"],
    "d_sign": ["B0REF", "REP296"],
    "b0_scale": ["B0REF", "PD2B"],
    "same_moment_off": ["B0REF", "PD2B", "PL1", "REP296", "SAME"],
    "plant_ratio": ["PL1"],
    "m1_sign": ["LIFE", "PL2"],
    "dv_scale": ["PL2"],
    "rep_off": ["REP318"],
    "m0_shift": ["NINE"],
    "bis_off": ["BIS"],
    "zone_one_path": ["P1B"],
    "run_miss": ["RUNS"],
    "cfg_e": ["CFG"],
    "v3_coef": ["NEED", "REPV3"],
    "dep_eps": ["B0REF", "NEED", "NINE", "PL1", "PL2", "REP296", "REPV3", "SAME"],
    "lam_off": ["LIFE"],
}


def main():
    argv = sys.argv[1:]
    cmd = argv[0] if argv else "help"
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    global MUT, PART, RUNS_DIR
    PART = opts.get("part", "record")
    RUNS_DIR = opts.get("runs")
    if "mutate" in opts:
        MUT = opts["mutate"]
        if MUT not in MUTATIONS:
            raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(sorted(MUTATIONS))}")
        if "baseline" in opts:
            BASE.update(ln.split("]", 1)[1].split(":", 1)[0].strip() for ln in open(opts["baseline"]) if ln.startswith("[FAIL]"))
        if MUT in ("dep_eps", "eps_h"):
            b.MUT = MUT
        if MUT in ("rdot_nolapse", "tau_unit"):
            m.MUT = MUT
    import platform
    import numba as nb
    print(f"settled_mass_second.py {cmd} {opts}: numba {nb.__version__}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "pair":
        pair_cmd(opts["member"], float(opts["e"]), opts["out"], opts["pstore"])
    elif cmd == "analyze":
        sys.exit(analyze_cmd(opts["raw"]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
