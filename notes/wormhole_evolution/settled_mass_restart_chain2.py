#!/usr/bin/env python3
"""#387's chain from #388's second corner, to t_dep = 50 and beyond, and #267's three-parameter relation read blind (#400, #402). D = 4 (n = 2), family G, B = 0.1.

#388 re-tuned #284's pair at the corner (x+_2, x-_2) of its own throat locus at t_2 = 34: the rays through corner 2 carry the pair's mean fields and its normalized odd part Q_2, and
A_2 (in units of delta' = 4.5e-24, the first pair's half-width) was bisected on the fate to the rounding of the data (A_2*, `tune/tune.json`). The member A_2* -/+ delta'' departs at
t_dep (|odd| = 1e-3 r_th, #267's definition) when delta'' = delta''(t_dep). This driver (i) reads the pair A_2* -/+ delta'' for each target t_dep with #387's reader (`depart`, no chain),
(ii) freezes #267's relation M = r_th (M_0 + 0.2300 g1 + 0.272 g1^2 + 0.78 rdot) on the departure states and writes the predicted M of every member (`predict`), and (iii) only
then runs #40's fates and #41's chain from corner 2 on A_2* - delta'' (`chain`, which refuses to run unless the prediction is committed and pushed in the raw repository).

    python3 settled_mass_restart_chain2.py planted [--mutate=NAME]                                    planted cases of the new code path
    python3 settled_mass_restart_chain2.py depart --h=H --t=42 --out=DIR [--i388=ROOT]                one member's delta'' for the target t_dep and its departure state (no chain)
    python3 settled_mass_restart_chain2.py predict --raw=DIR --out=FILE [--hs=0.01,0.005]             the blind prediction of every member read by `depart`
    python3 settled_mass_restart_chain2.py chain --h=H --t=42 --out=DIR --pred=FILE --pred_commit=SHA  fates and chain of a member read by `depart` (gate: prediction committed and pushed)
    python3 settled_mass_restart_chain2.py repc2 --h=H --t=38 --out=DIR [--i284=ROOT --i387=ROOT]     a #387 member's unchanged rays through corner 2 against #387's chain
    python3 settled_mass_restart_chain2.py analyze --raw=DIR [--i387=ROOT --i388=ROOT] [--mutate=NAME] every check and table from the stored runs

Conventions as settled_mass_restart_chain.py. Status words as in AGENTS.md: every number is numerical evidence.
"""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_restart_chain as ch     # noqa: E402  (#387: chain from a corner, departure reader, delta' law; imports #284, #266, #267, #41, #40, #39 unchanged)
import settled_mass_restart2 as r2          # noqa: E402  (#388: corner 2 and its bisection)
rs, b, mem, sm, g, tl, dn = ch.rs, ch.b, ch.mem, ch.sm, ch.g, ch.tl, ch.dn

SQ2 = math.sqrt(2.0)
MUT = None
ND, FAM, B0 = 2, "G", 0.1
RAWROOT = os.path.expanduser("~/Source/negative-mass-raw")
I388 = f"{RAWROOT}/I388-mac"
I387 = f"{RAWROOT}/I387-mac"
I284 = f"{RAWROOT}/I284-mac"


def mut(name):
    return MUT == name


def set_mut(name):
    global MUT
    MUT = name
    ch.set_mut(name)


class Unmut:
    """First-restart-level construction (corner 1 data, its rays to corner 2) is #284's: run-level mutations of the restart do not act on it."""

    def __enter__(self):
        self.save = rs.MUT
        rs.MUT = None

    def __exit__(self, *a):
        rs.MUT = self.save


# --------------------------------------------------------------------------------------------------------------------
# declared constants (the raw README, written before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
M0_H = {0.02: 0.223143, 0.01: 0.223095, 0.005: 0.223086}      # #267's M_0 (the B = 0 plateau of #266's chain) at the two h of the runs; h = 0.02 (development only): the same plateau, 0.2231430
M0_ISSUE = 0.223086                                           # the issue's M_0
AB3 = (0.2300, 0.272, 0.78)                                   # #267's post hoc relation y = M / r_th - M_0 = a g1 + b g1^2 + c rdot (frozen)
CRIT = dict(
    eps_dep=ch.CRIT["eps_dep"], tol_dep=ch.CRIT["tol_dep"], max_iter=ch.CRIT["max_iter"], lam0=ch.CRIT["lam0"],      # #387's departure reading, unchanged
    prof_after=1.0,                      # profile rows from this long after the corner (those with < 3 radii give no gamma_1)
    t_end=80.0,                          # the fate runs' rectangle (#388's)
    t_gate=(38.0, 42.0, 46.0, 50.0), t_opt=(54.0,), t_sup=(36.0, 40.0, 44.0, 48.0, 52.0, 56.0),
    t_new=(42.0, 46.0, 50.0, 54.0),      # the blind test's t_dep (#387's members end at 38)
    bar_cind=3e-5, bar_cind_r=2e-5, bar_blind=6e-5, bar_dept=0.05, bar_traj=2e-5, bar_hdm=5e-5, bar_guess=0.1,
    bar_repc2=1e-12, bar_repc2_M=1e-12,
    bar_first_law=ch.CRIT["bar_first_law"], bar_settle=ch.CRIT["bar_settle"], bar_flux05=ch.CRIT["bar_flux05"],
    bar_predrep=1e-12,
    plc=dict(c1=(1.5, 2.0), c2=(2.5, 3.5), hs=(0.02, 0.01, 0.005, 0.0025), bar_M=1e-4, band=(1.75, 2.25), bar_x=5e-5, bar_F=3e-4),
    pld=dict(bar_r=5e-5, bar_g=1e-5, targets=(38.0, 42.0, 46.0, 50.0, 54.0), dp=1e-27, t_first=42.5),
)


def relation(h, r_th, g1, speed, M0=None, coef=None):
    """#267's three-parameter relation, frozen: M = r_th (M_0 + a g1 + b g1^2 + c rdot). Mutation coef_off: c = 0.70."""
    a, bb, c = AB3
    c = 0.70 if mut("coef_off") else c
    M0 = M0_H[h] if M0 is None else M0
    return r_th * (M0 + a * g1 + bb * g1 * g1 + c * speed)


# --------------------------------------------------------------------------------------------------------------------
# corner 2: the stored base and tune of #388, the pair read
# --------------------------------------------------------------------------------------------------------------------
def load2(h, arm, i388):
    """#388's corner-2 base (rays, window), its bisected A_2*, its read (locus, member.json) for h and arm (read only)."""
    D = os.path.join(i388, "runs", f"h{h:g}", arm)
    arrs, meta = rs.load_base(D)
    tj = json.load(open(os.path.join(D, "tune", "tune.json")))
    lz = dict(np.load(os.path.join(D, "read", "locus.npz")))
    mj = json.load(open(os.path.join(D, "read", "member.json")))
    R = rs.Restart(arrs, meta, resolve=(arm == "resolve"))
    return R, tj, lz, mj, meta


def pair_read2(R, A_star, dp, target, t_prof0, log=None):
    """The pair A_2* -/+ dp through the sweep to target + 4.5 with profile rows every 0.5 in t from t_prof0 to target + 1.5 (ch.pair_read with the first row bound by the corner)."""
    meta = R.meta
    t_c = rs.t_c_of(meta)
    runs, t_c = rs.read_pair(R, A_star, dp, target + 4.5, t_prof0, log=log)
    La, Lb = runs[-1], runs[1]
    rows = rs.restart_rows(La, Lb, t_c, target + 1.5, t_prof0)
    for r in rows:                                          # rows with fewer than 3 radii carry no profile fit
        for k in ("rr_m", "Mp_m", "Mm_m"):
            r.setdefault(k, [])
    loc = dict(s_a=La["s"], s_b=Lb["s"], t_a=La["t"], t_b=Lb["t"], r_a=La["r"], r_b=Lb["r"], tau_a=La["tau"], tau_b=Lb["tau"], l_a=La["l"], l_b=Lb["l"])
    return loc, rows, t_c, dict(cross_a=La["cross"], cross_b=Lb["cross"], ev40_a={k: list(v) for k, v in La["ev40"].items()}, ev40_b={k: list(v) for k, v in Lb["ev40"].items()})


def delta_law2(t, r, odd, dp, target, eps, win=2.0):
    """delta'' at which the pair A_2* -/+ delta'' departs at `target` (|odd| = eps r), from the first pair A_1* -/+ dp (the members A_2 = -/+ dp of the second restart themselves: their odd part is
    dp Q_2(t), linear in A_2): log-linear interpolation of |odd| in t inside the stored locus, the growth of its last `win` extended beyond it (r extended linearly). Mutation dp_full: dp doubled."""
    dp = 2.0 * dp if mut("dp_full") else dp
    ok = np.abs(odd) > 0
    tt, rr, lo = t[ok], r[ok], np.log(np.abs(odd[ok]))
    if target <= tt[-1]:
        l_t, r_t = float(np.interp(target, tt, lo)), float(np.interp(target, t, r))
    else:
        k = tt >= tt[-1] - win
        lam = np.polyfit(tt[k], lo[k], 1)[0]
        l_t = float(lo[-1] + lam * (target - tt[-1]))
        pr = np.polyfit(tt[k], rr[k], 1)
        r_t = float(np.polyval(pr, target))
    return float(dp * eps * r_t / math.exp(l_t))


def solve_departure(read, d0, target, h, log=lambda m: None):
    """#387's loop: read(delta) -> (loc, rows, aux) is one pair read; delta'' from the first guess d0, corrected by the measured departure (secant on ln delta against t_dep, rate from the last
    two reads, 1.15 before) until |t_dep - target| <= tol_dep or max_iter reads; an unreadable departure (nan) raises delta by e^1.15."""
    t0 = time.time()
    iters, lam, d_k = [], CRIT["lam0"], d0
    for k in range(CRIT["max_iter"]):
        loc, rows, aux = read(d_k)
        st = ch.dep_state(loc, rows, h)
        iters.append(dict(delta=d_k, t_dep=st["t_dep"], r_th=st["r_th"], g1=st["g1"]))
        log(f"  iter {k}: delta'' = {d_k:.4e}, t_dep = {st['t_dep']:.4f} (target {target:g}), r_th = {st['r_th']:.7f}, gamma_1 = {st['g1']:.6f}, {time.time() - t0:.0f} s")
        if not np.isfinite(st["t_dep"]):
            d_k *= math.exp(lam * 1.0)
            continue
        if abs(st["t_dep"] - target) <= CRIT["tol_dep"]:
            break
        if len(iters) >= 2 and np.isfinite(iters[-2]["t_dep"]) and iters[-1]["t_dep"] != iters[-2]["t_dep"]:
            lam = (math.log(iters[-1]["delta"]) - math.log(iters[-2]["delta"])) / (iters[-2]["t_dep"] - iters[-1]["t_dep"])
            lam = lam if 0.5 < lam < 2.0 else CRIT["lam0"]
        d_k = d_k * math.exp(lam * (st["t_dep"] - target))
    return iters, loc, rows, aux, st


def depart_cmd(h, arm, target, out, i388=I388, i284=I284, log=lambda m: print(m, flush=True)):
    """delta'' for the target t_dep: first guess from the first pair's odd part (delta_law2), then solve_departure on the pair A_2* -/+ delta''; the departure state (t_dep, r_th, gamma_1,
    speed) of the last read. No fate run and no chain."""
    t0 = time.time()
    b.set_family(FAM, B0)
    R, tj, lz, mj, meta = load2(h, arm, i388)
    A_star = tj["A_star"]
    t_c = rs.t_c_of(meta)
    t_prof0 = max(target - 2.0, t_c + CRIT["prof_after"])
    os.makedirs(out, exist_ok=True)
    z1 = np.load(os.path.join(i284, "runs", f"h{h:g}", "c0", f"read_{arm}", "locus.npz"))
    d0 = delta_law2(z1["t"], z1["r"], z1["odd"], meta["delta"], target, CRIT["eps_dep"])

    def read(d):
        loc, rows, t_c_, ends = pair_read2(R, A_star, d, target, t_prof0)
        return loc, rows, dict(t_c=t_c_, ends=ends)
    iters, loc, rows, aux, st = solve_departure(read, d0, target, h, log=log)
    t, rtun, odd = ch.odd_arrays(loc)
    kk = (t >= st["t_dep"] - 4.0) & (t <= st["t_dep"])
    rate = float(np.polyfit(t[kk], np.log(np.abs(odd[kk])), 1)[0]) if kk.sum() > 4 else float("nan")
    npts = [len(r["rr_m"]) for r in rows if abs(r["t"] - st["t_dep"]) <= 0.5]
    dep = dict(h=h, arm=arm, target=target, A_star=A_star, delta=iters[-1]["delta"], alpha_star=tj["alpha_star"], first_guess=d0, iters=iters, t_dep=st["t_dep"], r_th=st["r_th"], g1=st["g1"],
               s_th=st["s_th"], speed=st["speed"], rms=st["rms"], mode_rate=rate, npts=npts, t_c=aux["t_c"], t_prof0=t_prof0, ends=aux["ends"], secs=round(time.time() - t0, 1))
    np.savez_compressed(os.path.join(out, "pair.npz"), t=t, r=rtun, odd=odd)
    json.dump(rows, open(os.path.join(out, "rows.json"), "w"))
    json.dump(dep, open(os.path.join(out, "dep.json"), "w"), indent=1)
    log(json.dumps({k: dep[k] for k in ("h", "target", "delta", "t_dep", "r_th", "g1", "speed", "npts", "secs")}))
    return dep


# --------------------------------------------------------------------------------------------------------------------
# the blind prediction and its gate
# --------------------------------------------------------------------------------------------------------------------
def dep_path(raw, h, t):
    return os.path.join(raw, "runs", f"h{h:g}", f"t{t:g}", "dep.json")


def predict_cmd(raw, out, hs=(0.01, 0.005), ts=None, log=print):
    """The prediction of every member whose departure state `depart` stored (dep.json under raw/runs/h<h>/t<T>): the frozen relation on (r_th, gamma_1, speed), with M_0 of the h (the
    B = 0 plateau at that h, as #387's post hoc report) and with the issue's 0.223086. Reads no plateau."""
    ts = ts or sorted(CRIT["t_gate"] + CRIT["t_opt"] + CRIT["t_sup"])
    members = {}
    for h in hs:
        for t in ts:
            p = dep_path(raw, h, t)
            if not os.path.exists(p):
                continue
            d = json.load(open(p))
            key = f"h{h:g}/t{t:g}"
            ok = bool(np.isfinite(d["g1"]) and np.isfinite(d["r_th"]) and np.isfinite(d["speed"]))           # no gamma_1 (fewer than 3 radii on the profile rows): no prediction
            members[key] = dict(h=h, target=t, t_dep=d["t_dep"], r_th=d["r_th"], g1=d["g1"] if ok else None, speed=d["speed"], delta=d["delta"],
                                M_pred=relation(h, d["r_th"], d["g1"], d["speed"]) if ok else None, M_pred_issue=relation(h, d["r_th"], d["g1"], d["speed"], M0=M0_ISSUE) if ok else None,
                                dep_sha256=hashlib.sha256(open(p, "rb").read()).hexdigest())
            if ok:
                log(f"  {key}: t_dep {d['t_dep']:.4f}, r_th {d['r_th']:.6f}, gamma_1 {d['g1']:.6f}, speed {d['speed']:.4e} -> M_pred {members[key]['M_pred']:.6f} (M_0 of the issue: {members[key]['M_pred_issue']:.6f})")
            else:
                log(f"  {key}: t_dep {d['t_dep']:.4f}, r_th {d['r_th']:.6f}, no gamma_1 (profile rows with fewer than 3 radii): no prediction")
    res = dict(coef=list(AB3), M0_h={f"{k:g}": v for k, v in M0_H.items()}, M0_issue=M0_ISSUE, eps_dep=CRIT["eps_dep"], bar=CRIT["bar_blind"], members=members,
               note="written by `predict` from dep.json only (departure states of the pairs); no plateau of any member was read")
    json.dump(res, open(out, "w"), indent=1, sort_keys=True)
    return res


def gate_ok(blob, cur, pushed):
    """The chain's gate: the prediction file at the named commit equals the file in use, and the commit is on a pushed branch. Mutation gate_off: always open."""
    if mut("gate_off"):
        return True
    return bool(blob) and blob == cur and bool(pushed)


def verify_pred(pred, commit, raw=None):
    """True if `pred` (a file inside the raw repository) is the content of the commit `commit` at its path and the commit is contained in a remote branch."""
    raw = raw or subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(pred)), "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    rel = os.path.relpath(os.path.abspath(pred), raw).replace(os.sep, "/")   # git's <commit>:<path> takes / on every OS (#480)
    blob = subprocess.run(["git", "-C", raw, "show", f"{commit}:{rel}"], capture_output=True).stdout
    pushed = subprocess.run(["git", "-C", raw, "branch", "-r", "--contains", commit], capture_output=True, text=True).stdout.strip()
    return gate_ok(blob, open(pred, "rb").read(), pushed), raw, rel


# --------------------------------------------------------------------------------------------------------------------
# the chain from corner 2
# --------------------------------------------------------------------------------------------------------------------
def chain_corner2(mk, meta, A, A_up=None, K=None, log=lambda *a: None, t_end=None):
    """ch.chain_corner with the fates' rectangle to t_end (80, #388's) instead of 60: #40's fates at A (collapse wanted) and A_up (expansion wanted), then #41's chain from the first
    trapped cell on mk(A, N) (dn.Data with x0p = i1 h, x0m = j1 h of corner 2); sizes as `settled_mass_g.run_real_g` (dxp = 12, dm = 3, Nc cells of h/2^k)."""
    h = meta["h"]
    F1 = sm.CRIT["F1"]
    K = (12 if ch.mut("short_limit") else sm.CRIT["K"]) if K is None else K
    Nc = sm.nc_of(h)
    Nf = rs.n_fate(meta, CRIT["t_end"] if t_end is None else t_end)
    pt = rs.fate_run(mk(A, Nf))
    up = rs.fate_run(mk(A_up, Nf)) if A_up is not None else dict(fate=1)
    out = dict(point=pt, up=up, A=A, A_up=A_up, Nc=Nc, F1=F1, K=K, h=h, Nf=Nf)
    if pt["fate"] != -1 or up["fate"] != 1:
        out.update(ser={}, status=f"fates {pt['fate']}, {up['fate']} (wanted -1, +1)", event=None, levels=0)
        return out
    Np = pt["i"] + int(round(sm.CRIT["dxp"] / h))
    nm0 = pt["j"] + int(round((sm.CRIT["dm"] + Nc * h / 4) / h))
    N = max(Np, nm0)
    if N > meta["nr"]:
        out.update(ser={}, status=f"rays too short: need {N} nodes, have {meta['nr']}", event=None, levels=0)
        return out
    d = mk(A, N)
    r = ch.call_chain(ND, d.eps, h, d.Sp[:, :Np + 1], d.Sm, meta["i1"] * h, meta["j1"] * h, nm0, None, None, F1, F1 * 2.0 ** K, Nc, tol=sm.CRIT["tol"], rcut=sm.CRIT["rcut"], log=log)
    nlev = len(r["levels"])
    out.update(r, Np=Np, nm0=nm0)
    out["levels"] = nlev
    return out


def summarize_chain(chn, h):
    s = chn["ser"]
    summ = {}
    if len(s) and len(s.get("r", [])):
        q = g.summary_g(s, h)
        i1 = int(np.argmax(s["F"] >= 20.0))
        dMs = s["M"][i1] - s["M"][0]
        summ.update(cols=int(len(s["r"])), xp0=float(s["xp"][0]), xp1=float(s["xp"][-1]), F_end=float(s["F"][-1]), M_start=float(s["M"][0]), M_end=float(s["M"][-1]), min_edge=float(s["edge"].min()),
                    plat1=q["plat1"], plat05=q["plat0.5"], rng1=q["rng1"], dplat=q["dplat"], flux05=q["flux05"], drift1=q["drift1"],
                    first_law=float(abs(dMs - g.flux_integral_g(s, 0, i1)) / abs(dMs)) if abs(dMs) > 0 else float("inf"))
    return summ


def chain_cmd(h, arm, target, out, raw, pred, pred_commit, i388=I388, log=lambda m: print(m, flush=True), no_gate=False, fates_only=False):
    """Fates and chain of the member `depart` read (dep.json in `out`), on A_2* - delta'' (collapse wanted) and A_2* + delta'' (expansion wanted). The gate: the prediction file is the content of
    pred_commit and that commit is pushed (verify_pred); without it nothing runs."""
    t0 = time.time()
    if not no_gate:
        ok, rr, rel = verify_pred(pred, pred_commit)
        if not ok:
            log(f"GATE: {rel} is not the content of the pushed commit {pred_commit}: no chain is run")
            raise SystemExit(3)
    b.set_family(FAM, B0)
    dep = json.load(open(os.path.join(out, "dep.json")))
    R, tj, lz, mj, meta = load2(h, arm, i388)
    A_star, d_fin = dep["A_star"], dep["delta"]
    assert A_star == tj["A_star"], "dep.json was read from another tune"
    if fates_only:                                              # development: the fates and the length of the rays the chain would need, no chain
        Nf = rs.n_fate(meta, CRIT["t_end"])
        pt, up = rs.fate_run(R.data(A_star - d_fin, Nf)), rs.fate_run(R.data(A_star + d_fin, Nf))
        need = max(pt["i"] + int(round(sm.CRIT["dxp"] / h)), pt["j"] + int(round((sm.CRIT["dm"] + sm.nc_of(h) * h / 4) / h))) if pt["fate"] == -1 else None
        res = dict(h=h, target=target, t_dep=dep["t_dep"], collapse=pt, expansion=up, rays_needed=need, rays_have=meta["nr"], secs=round(time.time() - t0, 1))
        json.dump(res, open(os.path.join(out, "fates.json"), "w"), indent=1)
        log(json.dumps(res))
        return res
    chn = chain_corner2(lambda A, N: R.data(A, N), meta, A_star - d_fin, A_up=A_star + d_fin, log=log)
    summ = dict(h=h, arm=arm, target=target, A_star=A_star, delta=d_fin, t_dep=dep["t_dep"], r_th=dep["r_th"], g1=dep["g1"], speed=dep["speed"], iters=dep["iters"], point=chn["point"], up=chn["up"],
                status=chn["status"], Np=chn.get("Np"), nm0=chn.get("nm0"), Nc=chn["Nc"], Nf=chn["Nf"], F1=chn["F1"], K=chn["K"], levels=chn.get("levels"), event=chn.get("event"),
                pred_commit=None if no_gate else pred_commit, pred_sha256=hashlib.sha256(open(pred, "rb").read()).hexdigest() if pred and os.path.exists(pred) else None)
    summ.update(summarize_chain(chn, h))
    if chn["ser"] and len(chn["ser"].get("r", [])):
        np.savez(os.path.join(out, "series.npz"), **chn["ser"])
    summ["secs"] = round(time.time() - t0, 1)
    json.dump(summ, open(os.path.join(out, "member.json"), "w"), indent=1)
    log(json.dumps({k: summ[k] for k in ("h", "arm", "target", "delta", "t_dep", "r_th", "g1", "status", "plat1", "secs") if k in summ}))
    return summ


# --------------------------------------------------------------------------------------------------------------------
# reproduction: a #387 member's own rays through corner 2
# --------------------------------------------------------------------------------------------------------------------
def corner2_rays(R1, A, meta2, nw=2):
    """The member A of the first restart (R1.data) evolved to corner 2 (rays_of, dn.row_step unchanged): its rays through the corner as the data of the chain. Mutation corner2_label: the rays
    start one slice-pair past the corner whose label they carry."""
    m1 = R1.meta
    i2l, j2l = meta2["i1"] - m1["i1"], meta2["j1"] - m1["j1"]
    if mut("corner2_label"):
        i2l, j2l = i2l + 1, j2l + 1
    N = R1.nr
    nr2 = N - max(i2l, j2l)
    assert nr2 >= meta2["nr"], f"first-restart rays too short: {nr2} < {meta2['nr']}"
    nr2 = meta2["nr"]
    d = R1.data(A, N)
    Sp, Sm, blk, dpd, dmd = rs.rays_of(d, i2l, j2l, nr2, nw)
    return dict(Sp_a=Sp, Sm_a=Sm), nr2


def repc2_cmd(h, target, out, i284=I284, i387=I387, i388=I388, log=lambda m: print(m, flush=True)):
    """REPC2: the #387 member (grid arm, t_dep = target, A = A_1* - delta'(target)) as the first restart's data, its rays through corner 2 as the chain's data (unchanged: no re-tuning), through the
    corner-2 chain; stored with its event so that the analysis sets it against #387's chain series of the same member."""
    t0 = time.time()
    b.set_family(FAM, B0)
    mj = json.load(open(os.path.join(i387, "runs", f"h{h:g}", "grid", f"t{target:g}", "member.json")))
    A = mj["A_star"] - mj["delta"]
    with Unmut():
        R1, tj1, read1, arrs1, meta1 = ch.load_restart(i284, h, "grid")
        meta2 = json.load(open(os.path.join(i388, "runs", f"h{h:g}", "grid", "base.json")))
        arrs, nr2 = corner2_rays(R1, A, meta2)
    meta2 = dict(meta2, nr=nr2)
    mk = lambda A_, N: rs.member_data(arrs, meta2, "a", N)           # noqa: E731
    chn = chain_corner2(mk, meta2, 0.0, A_up=None, log=log)
    os.makedirs(out, exist_ok=True)
    res = dict(h=h, target=target, A=A, corner2=[meta2["i1"], meta2["j1"]], status=chn["status"], event=chn["event"], point=chn["point"], levels=chn.get("levels"), secs=round(time.time() - t0, 1))
    if len(chn["ser"]):
        np.savez(os.path.join(out, "repc2_series.npz"), **chn["ser"])
    json.dump(res, open(os.path.join(out, "repc2.json"), "w"), indent=1)
    log(f"REPC2 h = {h:g}, t_dep = {target:g}: status {chn['status']}, columns {len(chn['ser'].get('r', []))}, event {chn['event']}, {res['secs']} s")
    return res


# --------------------------------------------------------------------------------------------------------------------
# planted case: exact Schwarzschild through the corner-2 path (corner 1 -> evolve to corner 2 -> chain)
# --------------------------------------------------------------------------------------------------------------------
def schw_corner2(h, c1, c2, F1, K, Nc, lam=0.6, kp=2.0, xh=5.0, xs=3.0):
    """Exact Schwarzschild (ch.schw_corner's solution) on the two rays through the interior corner c1, evolved with rays_of (dn.row_step) to the interior corner c2 (a node of c1's grid), then
    its two rays through c2 into the chain: the path of the real members (first-restart rays -> corner 2 -> chain). Returns the series and the errors of M, of the horizon's x- and of
    F(x+) = e^{kp (x+ - xs)} on it."""
    xp1, xm1 = c1
    xp2, xm2 = c2
    i2l, j2l = int(round((xp2 - xp1) / h)), int(round((xm2 - xm1) / h))
    assert abs(xp1 + i2l * h - xp2) < 1e-9 and abs(xm1 + j2l * h - xm2) < 1e-9, "corner 2 is not a node of corner 1's grid"
    i2r, j2r = (i2l + 1, j2l + 1) if mut("corner2_label") else (i2l, j2l)         # the rays actually taken; the label stays the declared corner
    Fmax = F1 * 2.0 ** K
    Xf = xs + math.log(Fmax) / kp + 1.0
    Np2 = int(round((Xf - xp2) / h))
    nm02 = int(round((xh - xm2) / h)) + Nc // 4 + 6
    N = max(Np2, nm02) + max(i2l, j2l) + 2
    xp = xp1 + np.arange(N + 1) * h
    xm = xm1 + np.arange(N + 1) * h
    Sp = np.zeros((2, N + 1))
    Sm = np.zeros((2, N + 1))
    Sp[0], Sp[1] = sm.schw_exact(lam, kp, xh, xp, xm1 + 0.0 * xp, xs)
    Sm[0], Sm[1] = sm.schw_exact(lam, kp, xh, xp1 + 0.0 * xm, xm, xs)
    d = dn.Data(2, [], N, h, Sp, Sm, x0p=xp1, x0m=xm1, name="schw")
    nr2 = N - max(i2r, j2r)
    Sp2, Sm2, blk, dpd, dmd = rs.rays_of(d, i2r, j2r, nr2, 2)
    xp2c, xm2c = xp2, xm2                                              # the declared corner: the label the chain is given
    out = ch.call_chain(2, [], h, Sp2[:, :Np2 + 1], Sm2[:, :nm02 + 1], xp2c, xm2c, nm02, 0, (xh - xm2c) / h, F1, Fmax, Nc, tol=0.0, log=lambda *x: None)
    s = out["ser"]
    if len(s["M"]) == 0:
        inf = np.array([np.inf])
        return out, dict(e_M=inf, e_x=inf, e_F=inf)
    return out, dict(e_M=np.abs(s["M"] - lam / 2), e_x=np.abs(s["xm"] - xh), e_F=np.abs(np.log(s["F"]) - kp * (s["xp"] - xs)))


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


fmt = ch.fmt
mxa = ch.mxa


def planted_checks(hs=None, log=print):
    """PLC1P, PLC2P: exact Schwarzschild through corner 1 -> corner 2 -> chain; PLD2: the delta'' law and the departure reader on a planted pair to t_dep = 54 from a corner at t = 34;
    PLB1, PLB2: the relation and the bar on planted members; PLG: the gate."""
    P = CRIT["plc"]
    hs = P["hs"] if hs is None else hs
    F1, K = sm.CRIT["F1"], sm.CRIT["K"]
    K_decl = K
    K = 0 if ch.mut("no_zoom") else K
    eM, eX, eF, st, Fend = [], [], [], [], []
    for h in hs:
        out, e = schw_corner2(h, P["c1"], P["c2"], F1, K, sm.nc_of(h))
        s = out["ser"]
        eM.append(mxa(e["e_M"]))
        eX.append(mxa(e["e_x"]))
        eF.append(mxa(e["e_F"]))
        st.append(out["status"])
        Fend.append(float(s["F"][-1]) if len(s["F"]) else 0.0)
        log(f"    PLCP corners {P['c1']} -> {P['c2']} h = {h:g}: status {out['status']}, columns {len(s['M'])}, F to {Fend[-1]:.4g}, max |M - 0.3| {eM[-1]:.3e}, max |x- - x_h| {eX[-1]:.3e}, max |ln F - kp (x+ - xs)| {eF[-1]:.3e}")
    o = [sm.order(eM[i], eM[i + 1]) for i in range(len(hs) - 1)]
    i5 = hs.index(0.005) if 0.005 in hs else len(hs) - 1
    good1 = eM[i5] <= P["bar_M"] and all(P["band"][0] <= x <= P["band"][1] for x in o) and all(x == "limit" for x in st) and all(f >= 0.5 * F1 * 2.0 ** K_decl for f in Fend)
    check("PLC1P", "exact Schwarzschild (M = 0.3) on the rays through corner 1, evolved to corner 2 and run through the corner chain from there: M recovered, second order, limit reached", good1,
          f"max |M - 0.3| at h = {hs[i5]:g}: {eM[i5]:.2e} (bar {P['bar_M']:g}); orders {[round(x, 3) for x in o]} in {P['band']}; status {sorted(set(st))}; F to {[round(f) for f in Fend]}")
    check("PLC2P", f"the same: the horizon's x- to {P['bar_x']:g} and ln F(x+) to {P['bar_F']:g} of the exact values", eX[i5] <= P["bar_x"] and eF[i5] <= P["bar_F"],
          f"|dx-| {eX[i5]:.2e}, |d ln F| {eF[i5]:.2e} at h = {hs[i5]:g}")
    D = CRIT["pld"]
    h = 0.005
    t_c = 34.0
    # the first pair of the planted family, readable to t_first only (as #284's), its odd part giving the first guess; the second pair read at delta'' by the planted reader
    loc1, _ = ch.planted_pair(h, D["dp"], t0=t_c, t1=D["t_first"], tr0=t_c + CRIT["prof_after"], tr1=D["t_first"] - 3.0)
    t1_, r1_, o1_ = ch.odd_arrays(loc1)
    e_first, er, eg, nread, tconv = 0.0, 0.0, 0.0, 0, True
    for tg in D["targets"]:
        d0 = delta_law2(t1_, r1_, o1_, D["dp"], tg, CRIT["eps_dep"])

        def read(d, tg=tg):
            loc, rows = ch.planted_pair(h, d, t0=t_c, t1=64.0, tr0=max(tg - 2.0, t_c + CRIT["prof_after"]), tr1=tg + 1.5)
            return loc, rows, {}
        iters, loc, rows, aux, st_ = solve_departure(read, d0, tg, h)
        rt_, g_ = (float(x) for x in mem.planted_traj(np.array(st_["t_dep"])))
        e_first = max(e_first, abs(iters[0]["t_dep"] - tg) if np.isfinite(iters[0]["t_dep"]) else float("inf"))
        er, eg = max(er, abs(st_["r_th"] - rt_)), max(eg, abs(st_["g1"] - g_))
        tconv &= abs(st_["t_dep"] - tg) <= CRIT["tol_dep"]
        nread = max(nread, len(iters))
        log(f"    PLD2 target {tg:g}: first guess {d0:.4e} departs at {iters[0]['t_dep']:.4f}; {len(iters)} reads, t_dep {st_['t_dep']:.6f}, r_th {st_['r_th']:.7f} ({rt_:.7f}), gamma_1 {st_['g1']:.6f} ({g_:.6f})")
    check("PLD2", f"planted pair from a corner at t = {t_c:g}, first pair readable to {D['t_first']:g}: delta'' from the first pair's odd part puts the first read within {CRIT['bar_guess']:g} of every target to t_dep = {D['targets'][-1]:g}, "
          f"the loop converges (<= {CRIT['max_iter']} reads, {CRIT['tol_dep']:g}), and the reader returns the planted r_th and gamma_1 at the measured t_dep",
          e_first <= CRIT["bar_guess"] and tconv and nread <= CRIT["max_iter"] and er <= D["bar_r"] and eg <= D["bar_g"],
          f"first guess off by <= {e_first:.2e} (bar {CRIT['bar_guess']:g}), reads <= {nread}, r_th error {er:.1e} (bar {D['bar_r']:g}), gamma_1 error {eg:.1e} (bar {D['bar_g']:g})")
    # PLB1, PLB2: the relation on planted members whose M is the relation's value at the planted departure state
    hh = 0.005
    tts = np.array(CRIT["t_new"])
    rt_, g1_ = mem.planted_traj(tts)
    sp_ = 1.55e-3 * np.ones_like(tts)
    Mpl = np.array([r0 * (M0_H[hh] + AB3[0] * g0 + AB3[1] * g0 * g0 + AB3[2] * s0) for r0, g0, s0 in zip(rt_, g1_, sp_)])
    Mpr = np.array([relation(hh, r0, g0, s0) for r0, g0, s0 in zip(rt_, g1_, sp_)])
    check("PLB1", "planted members whose M is the frozen relation's value at their departure state: prediction residuals zero to 1e-12", mxa(np.abs(Mpl - Mpr)) <= 1e-12, f"max |residual| {mxa(np.abs(Mpl - Mpr)):.1e}")
    Mnx = Mpl + np.array([0.0, 0.0, 0.0, 1.5e-4])
    resn = Mnx - Mpr
    check("PLB2", "a planted member 1.5e-4 off the relation is outside the bar and the others inside (the test can fail)", abs(resn[-1]) > CRIT["bar_blind"] and mxa(np.abs(resn[:3])) <= 1e-12,
          f"residuals {[f'{x:.1e}' for x in resn]}")
    # PLG: the gate
    blob = b"{\"a\": 1}"
    cases = [(blob, blob, "origin/main", True), (blob, b"{\"a\": 2}", "origin/main", False), (b"", blob, "origin/main", False), (blob, blob, "", False)]
    got = [gate_ok(bl, cu, pu) for bl, cu, _, pu in [(c[0], c[1], c[2], c[2]) for c in cases]]
    want = [c[3] for c in cases]
    check("PLG", "the chain's gate opens only when the file equals its pushed commit's content (equal and pushed: open; edited, absent or unpushed: closed)", got == want, f"opened {got}, wanted {want}")


# --------------------------------------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------------------------------------
def main():
    if os.name == "nt":                                    # #480: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--h", type=float)
    ap.add_argument("--arm", default="grid")
    ap.add_argument("--t", type=float)
    ap.add_argument("--out")
    ap.add_argument("--raw")
    ap.add_argument("--pred")
    ap.add_argument("--pred_commit")
    ap.add_argument("--no_gate", action="store_true")
    ap.add_argument("--fates_only", action="store_true")
    ap.add_argument("--i284", default=I284)
    ap.add_argument("--i387", default=I387)
    ap.add_argument("--i388", default=I388)
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--pred_file", default=None, help="analyze: the prediction file (default raw/blind/prediction.json)")
    ap.add_argument("--ts", default=None, help="analyze: restrict to these target t_dep (development)")
    ap.add_argument("--baseline")
    ap.add_argument("--emit")
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    set_mut(a.mutate)
    if a.cmd == "planted":
        planted_checks()
        nfail = sum(1 for _, ok, ph in results if ok is False)
        raise SystemExit(1 if nfail else 0)
    elif a.cmd == "depart":
        depart_cmd(a.h, a.arm, a.t, a.out, i388=a.i388, i284=a.i284)
    elif a.cmd == "predict":
        predict_cmd(a.raw, a.out, tuple(float(x) for x in a.hs.split(",")))
    elif a.cmd == "chain":
        chain_cmd(a.h, a.arm, a.t, a.out, a.raw, a.pred, a.pred_commit, i388=a.i388, no_gate=a.no_gate, fates_only=a.fates_only)
    elif a.cmd == "repc2":
        repc2_cmd(a.h, a.t, a.out, i284=a.i284, i387=a.i387, i388=a.i388)
    elif a.cmd == "analyze":
        raise SystemExit(analyze_cmd(a.raw, tuple(float(x) for x in a.hs.split(",")), baseline=a.baseline, emit=a.emit, i387=a.i387, i388=a.i388, ts=None if a.ts is None else tuple(float(x) for x in a.ts.split(",")), pred_file=a.pred_file))
    else:
        raise SystemExit(f"unknown command {a.cmd}")


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored runs
# --------------------------------------------------------------------------------------------------------------------
def member_dir(raw, h, t):
    return os.path.join(raw, "runs", f"h{h:g}", f"t{t:g}")


def load_members(raw, hs):
    """(h, t) -> dict(dep=dep.json, m=member.json or None, series). Every t of the declared sets for which a dep.json exists."""
    out = {}
    for h in hs:
        for t in sorted(CRIT["t_gate"] + CRIT["t_opt"] + CRIT["t_sup"]):
            p = member_dir(raw, h, t)
            if not os.path.exists(os.path.join(p, "dep.json")):
                continue
            e = dict(dep=json.load(open(os.path.join(p, "dep.json"))), m=None, dir=p)
            if os.path.exists(os.path.join(p, "member.json")):
                e["m"] = json.load(open(os.path.join(p, "member.json")))
                sp = os.path.join(p, "series.npz")
                e["m"]["series"] = dict(np.load(sp)) if os.path.exists(sp) else None
                if mut("m_off"):
                    e["m"]["plat1"] = e["m"]["plat1"] + 1e-4 if e["m"].get("plat1") is not None else None
                if mut("rth_off") and e["m"].get("r_th") is not None:
                    e["m"]["r_th"] += 1e-4
                if mut("dep_off"):
                    e["m"]["t_dep"] += 0.1
            out[(h, t)] = e
    return out


def ref387(i387, h, t):
    p = os.path.join(i387, "runs", f"h{h:g}", "grid", f"t{t:g}", "member.json")
    if not os.path.exists(p):
        return None
    m = json.load(open(p))
    if mut("ref_off") and m.get("plat1") is not None:
        m["plat1"] += 5e-5
    return m


def git(raw, *args):
    return subprocess.run(["git", "-C", raw] + list(args), capture_output=True, text=True).stdout.strip()


def blind_order(raw, pred_path, m):
    """BLINDORD: the member's chain was run under a prediction commit, the file at that commit is the prediction file in use, the commit is pushed and is an ancestor of the commit that first
    added the member's output. Returns (ok or None, detail)."""
    c = m.get("pred_commit")
    if mut("no_gate_record"):
        c = None
    if not c:
        return False, "no prediction commit recorded in member.json"
    ok, top, rel = verify_pred(pred_path, c)
    if not ok:
        return False, f"{rel} differs from commit {c[:8]} or is not pushed"
    mp = os.path.relpath(os.path.join(m["_dir"], "member.json"), top)
    first = git(top, "log", "--diff-filter=A", "--format=%H", "--", mp).split("\n")[-1].strip()
    if not first:
        return None, "member.json not committed yet"
    anc = subprocess.run(["git", "-C", top, "merge-base", "--is-ancestor", c, first]).returncode == 0 and c != first
    return anc, f"prediction commit {c[:8]}, member first committed in {first[:8]}"


def analyze_cmd(raw, hs=(0.01, 0.005), baseline=None, emit=None, i387=I387, i388=I388, ts=None, pred_file=None):
    t0 = time.time()
    P = CRIT
    print("\n== Planted cases")
    planted_checks()
    pred_path = pred_file or os.path.join(raw, "blind", "prediction.json")
    pred = json.load(open(pred_path)) if os.path.exists(pred_path) else None
    M = load_members(raw, hs)
    if ts is not None:
        M = {k: v for k, v in M.items() if k[1] in ts}
    hs_u = sorted(set(hs))
    t54 = all((h, 54.0) in M and np.isfinite(M[(h, 54.0)]["dep"]["t_dep"]) and abs(M[(h, 54.0)]["dep"]["t_dep"] - 54.0) <= P["bar_dept"] for h in hs_u)

    def gating(t):
        return t in P["t_gate"] or (t in P["t_opt"] and t54)
    print(f"\n== Members (grid arm, corner 2 at t = 34): departure state, plateau, prediction; t_dep = 54 {'gating (readable at both h)' if t54 else 'not gating (not read within the bar at every h)'}")
    print("  h       t_dep(target)  delta''     t_dep    r_th       gamma_1   speed     plateau M  M_pred     M - M_pred   npts  status")
    for (h, t), e in sorted(M.items()):
        d, m = e["dep"], e["m"]
        key = f"h{h:g}/t{t:g}"
        mp = pred["members"][key]["M_pred"] if pred and key in pred["members"] and pred["members"][key]["M_pred"] is not None else float("nan")
        if m is None or m.get("plat1") is None:
            print(f"  {h:<7g} {t:6g}        {d['delta']:.3e}  {d['t_dep']:.4f}  {d['r_th']:.6f}  {d['g1']:.6f}  {d['speed']:.3e}  (no chain: {m['status'] if m else 'not run'})  M_pred {mp:.6f}  npts {d['npts']}")
            continue
        print(f"  {h:<7g} {t:6g}        {d['delta']:.3e}  {d['t_dep']:.4f}  {d['r_th']:.6f}  {d['g1']:.6f}  {d['speed']:.3e}  {m['plat1']:.6f}  {mp:.6f}  {m['plat1'] - mp:+.2e}   {d['npts']}  {m['status']}")
    # REPC2
    for h in hs_u:
        pd_ = os.path.join(raw, "runs", f"h{h:g}", "repc2")
        if not os.path.exists(os.path.join(pd_, "repc2.json")):
            check(f"REPC2[{h:g}]", "a #387 member's unchanged rays through corner 2 against #387's chain", False, "no stored run")
            continue
        rc = json.load(open(os.path.join(pd_, "repc2.json")))
        m387 = json.load(open(os.path.join(i387, "runs", f"h{h:g}", "grid", f"t{rc['target']:g}", "member.json")))
        s387 = dict(np.load(os.path.join(i387, "runs", f"h{h:g}", "grid", f"t{rc['target']:g}", "series.npz")))
        sr = dict(np.load(os.path.join(pd_, "repc2_series.npz"))) if os.path.exists(os.path.join(pd_, "repc2_series.npz")) else None
        d = ch.series_diff(sr, s387) if sr is not None else None
        meta1 = json.load(open(os.path.join(i388, "runs", f"h{h:g}", "grid", "base.json")))["corner1"]
        ev = rc["event"]
        ev_ok = ev is not None and m387["event"] is not None and [ev[0] + rc["corner2"][1], ev[1] + rc["corner2"][0]] == [m387["event"][0] + meta1[1], m387["event"][1] + meta1[0]]
        ok = d is not None and d["n1"] == d["n2"] and d["max"] <= P["bar_repc2"] and d.get("M", float("inf")) <= P["bar_repc2_M"] and rc["status"] == "limit" and ev_ok
        check(f"REPC2[{h:g}]", f"h = {h:g}: #387's member t_dep = {rc['target']:g} (its A_1* - delta') evolved to corner 2 and used unchanged as the chain's data: every array of the chain series but the node counts "
              f"equals #387's to {P['bar_repc2']:g}, M to {P['bar_repc2_M']:g}, first trapped cell (+ corner) equal", ok,
              f"columns {d['n1'] if d else None} / {d['n2'] if d else None}, max |d| {fmt(d['max']) if d else 'nan'}, |dM| {fmt(d.get('M')) if d else 'nan'}, event {ev} + corner {rc['corner2']} against {m387['event']} + corner {meta1}")
    # per member
    for (h, t), e in sorted(M.items()):
        d, m = e["dep"], e["m"]
        tag = f"[{h:g},{t:g}]"
        gate = gating(t)
        ph = not gate
        if m is None:
            check("CHL" + tag, "chain ends at the declared limit", False, "member not run", ph=ph)
            continue
        m["_dir"] = e["dir"]
        ok_fate = m["point"]["fate"] == -1 and m["up"]["fate"] == 1
        if mut("fate_swap"):
            ok_fate = m["point"]["fate"] == 1 and m["up"]["fate"] == -1
        check("FATE" + tag, "collapse at A_2* - delta'', expansion at A_2* + delta'' (#40's events on the rectangle to t = 80)", ok_fate, f"T {fmt(m['point'].get('T'), '{:.2f}')} / {fmt(m['up'].get('T'), '{:.2f}')}", ph=ph)
        if m.get("plat1") is None:
            check("CHL" + tag, "chain ends at the declared limit", False, "no series: " + str(m["status"]), ph=ph)
            continue
        check("DEPT" + tag, f"the pair A_2* -/+ delta'' departs at the target (|t_dep - target| <= {P['bar_dept']:g}; {len(m['iters'])} reads)", abs(m["t_dep"] - t) <= P["bar_dept"],
              f"t_dep {m['t_dep']:.4f}, delta'' {m['delta']:.3e}, mode rate {d['mode_rate']:.3f}", ph=ph)
        lz = np.load(os.path.join(i388, "runs", f"h{h:g}", "grid", "read", "locus.npz"))
        r388 = float(np.interp(m["t_dep"], lz["t"], lz["r"]))
        check("TRAJ" + tag, f"r_th(t_dep) of the pair equals #388's final-bracket pair's r_th at the same t to {P['bar_traj']:g}", abs(m["r_th"] - r388) <= P["bar_traj"],
              f"{m['r_th']:.7f} against {r388:.7f}: {m['r_th'] - r388:+.2e}", ph=ph)
        s = m["series"]
        Fmax = sm.CRIT["F1"] * 2.0 ** sm.CRIT["K"]
        ok_l = m["status"] == "limit" and 0.5 * Fmax <= m["F_end"] < Fmax and m["min_edge"] >= m["Nc"] / 8
        check("CHL" + tag, f"chain ends at the declared limit (F in [{0.5 * Fmax:g}, {Fmax:g}), horizon at least Nc/8 from the box edges)", ok_l, f"status {m['status']}, F_end {m['F_end']:.0f}, edge {m['min_edge']:.0f}/{m['Nc']}", ph=ph)
        i1 = int(np.argmax(s["F"] >= 20.0))
        dMs = s["M"][i1] - s["M"][0]
        flr = abs(dMs - g.flux_integral_g(s, 0, i1)) / abs(dMs)
        check("CHF" + tag, f"first law on the horizon from the first trapped cell to F = 20 (relative {P['bar_first_law']:g})", flr <= P["bar_first_law"], f"{flr:.2e}", ph=ph)
        q = g.summary_g(s, h)
        check("CHS" + tag, f"M_AH has settled: plateau change <= {P['bar_settle']:g}, horizon flux <= {P['bar_flux05']:g}", abs(q["dplat"]) <= P["bar_settle"] and q["flux05"] <= P["bar_flux05"],
              f"plateau change {q['dplat']:+.1e}, flux {q['flux05']:.1e}", ph=ph)
        # the blind prediction (#402)
        key = f"h{h:g}/t{t:g}"
        if pred is not None and key in pred["members"] and pred["members"][key]["M_pred"] is not None:
            pm = pred["members"][key]
            rec = relation(h, d["r_th"], d["g1"], d["speed"])
            same = all(d[k] == pm[k] for k in ("t_dep", "r_th", "g1", "speed", "delta"))
            check("PREDREP" + tag, "the committed prediction is the frozen relation on this member's departure state: the state (t_dep, r_th, gamma_1, speed, delta'') in dep.json is the one the prediction was made on, "
                  "and the relation recomputed from it equals the committed value to 1e-12", abs(rec - pm["M_pred"]) <= P["bar_predrep"] and same, f"{rec:.9f} against {pm['M_pred']:.9f}; state equal {same}", ph=ph)
            okb, det = blind_order(raw, pred_path, m)
            check("BLINDORD" + tag, "the chain ran under a prediction committed and pushed before it: the file at the recorded commit is the one used and the commit precedes the member's output", okb, det, ph=ph)
            new = t in P["t_new"]
            res = m["plat1"] - pm["M_pred"]
            check("BLIND" + tag, f"M within {P['bar_blind']:g} of the frozen relation's prediction from the departure state" + ("" if new else " (t_dep <= 38: not new, post hoc)"), abs(res) <= P["bar_blind"],
                  f"M {m['plat1']:.6f}, predicted {pm['M_pred']:.6f}: {res:+.2e}; with the issue's M_0: {m['plat1'] - pm['M_pred_issue']:+.2e}", ph=ph or not new)
        # corner independence
        r1 = ref387(i387, h, t)
        if r1 is not None and r1.get("plat1") is not None:
            dm = m["plat1"] - r1["plat1"]
            dr = m["r_th"] - r1["r_th"]
            check("CIND" + tag, f"M of the corner-2 member equals #387's (corner 1) at the same t_dep and h within {P['bar_cind']:g}", abs(dm) <= P["bar_cind"],
                  f"M {m['plat1']:.6f} against {r1['plat1']:.6f}: {dm:+.2e}; t_dep {m['t_dep']:.4f} against {r1['t_dep']:.4f}", ph=ph)
            check("CINDr" + tag, f"r_th(t_dep) of the corner-2 member equals #387's within {P['bar_cind_r']:g}", abs(dr) <= P["bar_cind_r"], f"{m['r_th']:.7f} against {r1['r_th']:.7f}: {dr:+.2e}", ph=ph)
    # h difference
    if len(hs) == 2:
        for t in sorted(CRIT["t_gate"] + CRIT["t_opt"] + CRIT["t_sup"]):
            k0, k1 = (hs[0], t), (hs[1], t)
            if k0 in M and k1 in M and M[k0]["m"] and M[k1]["m"] and M[k0]["m"].get("plat1") is not None and M[k1]["m"].get("plat1") is not None:
                dmh = M[k0]["m"]["plat1"] * (1.0 + 3e-4 if mut("hdiff_scale") else 1.0) - M[k1]["m"]["plat1"]
                check(f"HDM[{t:g}]", f"plateau at h = {hs[0]:g} and {hs[1]:g} agree within {P['bar_hdm']:g}", abs(dmh) <= P["bar_hdm"],
                      f"{dmh:+.2e}; r_th {M[k0]['m']['r_th'] - M[k1]['m']['r_th']:+.2e}", ph=not gating(t))
    posthoc_report(M, hs_u, pred, i387, t54)
    fail = sorted({ch.canon(c) for c, ok, ph in results if ok is False and not ph})
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {len(fail)} gating checks failed; {time.time() - t0:.0f} s")
    print("FAILING " + json.dumps(fail))
    if emit:
        json.dump(fail, open(emit, "w"))
    if MUT is not None and baseline:
        base = set(json.load(open(baseline)))
        new = sorted(set(fail) - base)
        want = sorted(MUTATIONS.get(MUT, []))
        print(f"mutation {MUT}: newly failing {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if fail else 0


def posthoc_report(M, hs_u, pred, i387, t54):
    """Reported, gating nothing: M(t_dep), r_th, M / r_th, dM/dr_th between consecutive t_dep (with #387's members to t_dep = 38), the blind test's first failing t_dep, M per decade of delta."""
    print("\n== Reported (gates nothing): the members with #387's, M / r_th, dM/dr_th from the previous member, the relation's residual")
    print("  h       corner  t_dep    r_th       M          M/r_th     gamma_1   speed     dM/dr_th   dM/dt_dep   M - M_pred(rel)")
    for h in hs_u:
        rows = []
        for t in (22.0, 24.0, 26.0, 28.0, 30.0, 32.0, 34.0, 36.0, 38.0):
            r1 = ref387(i387, h, t)
            if r1 is not None and r1.get("plat1") is not None:
                rows.append((1, t, r1["t_dep"], r1["r_th"], r1["plat1"], r1["g1"], r1["speed"]))
        for t in sorted(CRIT["t_gate"] + CRIT["t_opt"] + CRIT["t_sup"]):
            e = M.get((h, t))
            if e and e["m"] and e["m"].get("plat1") is not None:
                rows.append((2, t, e["m"]["t_dep"], e["m"]["r_th"], e["m"]["plat1"], e["dep"]["g1"], e["dep"]["speed"]))
        prev = None
        for cn, t, td, rth, Mv, g1, sp in rows:
            if prev is not None:
                sl, st = (Mv - prev[4]) / (rth - prev[3]), (Mv - prev[4]) / (td - prev[2])
            else:
                sl = st = float("nan")
            rel = relation(h, rth, g1, sp) if np.isfinite(g1) else float("nan")
            print(f"  {h:<7g} {cn}       {t:5g}  {rth:.6f}  {Mv:.6f}  {Mv / rth:.6f}  {g1:.6f}  {sp:.3e}  {sl:8.4f}  {st:.3e}   {Mv - rel:+.2e}")
            prev = (cn, t, td, rth, Mv)
    # post hoc summaries (added after the runs of record were read; gate nothing): straight-line fits over the corner-2 members t_dep = 38 .. 54 and the relation's residual over 42 .. 54
    print("\n== Post hoc summaries (added after the runs of record were read; gate nothing)")
    for h in hs_u:
        sel = [(t, M[(h, t)]) for t in (38.0, 40.0, 42.0, 44.0, 46.0, 48.0, 50.0, 52.0, 54.0) if (h, t) in M and M[(h, t)]["m"] and M[(h, t)]["m"].get("plat1") is not None]
        if len(sel) < 4:
            continue
        td = np.array([m["m"]["t_dep"] for _, m in sel])
        rr = np.array([m["m"]["r_th"] for _, m in sel])
        Mv = np.array([m["m"]["plat1"] for _, m in sel])
        ld = np.log10(np.array([m["m"]["delta"] for _, m in sel]))
        out = []
        for name, x in (("t_dep", td), ("r_th", rr), ("log10 delta''", ld)):
            c = np.polyfit(x, Mv, 1)
            out.append(f"dM/d{name} = {c[0]:.5g} (rms {float(np.sqrt(np.mean((Mv - np.polyval(c, x)) ** 2))):.1e})")
        print(f"  h = {h:g}, corner-2 members t_dep {sel[0][0]:g} .. {sel[-1][0]:g} ({len(sel)}): " + "; ".join(out))
        if pred:
            rs_ = []
            for t, m in sel:
                key = f"h{h:g}/t{t:g}"
                if t >= 42.0 and key in pred["members"] and pred["members"][key]["M_pred"] is not None:
                    rs_.append((m["m"]["t_dep"], m["m"]["plat1"] - pred["members"][key]["M_pred"]))
            if len(rs_) >= 3:
                a_ = np.array(rs_)
                c = np.polyfit(a_[:, 0], a_[:, 1], 1)
                print(f"    relation's residual over t_dep {a_[0, 0]:.0f} .. {a_[-1, 0]:.0f}: from {a_[0, 1]:+.2e} to {a_[-1, 1]:+.2e}, mean {a_[:, 1].mean():+.2e}, slope {c[0]:+.2e} per unit t_dep (rms about the line {float(np.sqrt(np.mean((a_[:, 1] - np.polyval(c, a_[:, 0])) ** 2))):.1e})")
    print("\n== Corner-2 members at the gating t_dep (post hoc table; gates nothing): the quantities the note quotes, slopes between consecutive gating t_dep")
    print("  h       t_dep   r_th       M          M/r_th     dM/dr_th   dM/dt_dep   dlog10(delta'')  M - M_pred")
    for h in hs_u:
        prev = None
        for t in (38.0, 42.0, 46.0, 50.0, 54.0):
            e = M.get((h, t))
            if not (e and e["m"] and e["m"].get("plat1") is not None):
                continue
            m = e["m"]
            key = f"h{h:g}/t{t:g}"
            res = m["plat1"] - pred["members"][key]["M_pred"] if pred and key in pred["members"] and pred["members"][key]["M_pred"] is not None else float("nan")
            if prev is not None:
                sl, st, dl = (m["plat1"] - prev["plat1"]) / (m["r_th"] - prev["r_th"]), (m["plat1"] - prev["plat1"]) / (m["t_dep"] - prev["t_dep"]), math.log10(m["delta"] / prev["delta"])
            else:
                sl = st = dl = float("nan")
            print(f"  {h:<7g} {t:5g}  {m['r_th']:.6f}  {m['plat1']:.6f}  {m['plat1'] / m['r_th']:.6f}  {sl:8.4f}   {st:.3e}   {dl:+.3f}          {res:+.2e}")
            prev = m
    if pred:
        for h in hs_u:
            first = None
            for t in CRIT["t_new"]:
                e = M.get((h, t))
                key = f"h{h:g}/t{t:g}"
                if e and e["m"] and e["m"].get("plat1") is not None and key in pred["members"]:
                    if abs(e["m"]["plat1"] - pred["members"][key]["M_pred"]) > CRIT["bar_blind"] and first is None:
                        first = t
            print(f"  blind test (#402) at h = {h:g}: first failing new t_dep {first if first is not None else 'none'} (bar {CRIT['bar_blind']:g})")


MUTATIONS = {          # name: the checks that newly fire (computed in the development set at h = 0.02, t_dep = 38 and 42, raw I400-mac dev/mut, before being declared in its README)
    "corner2_label": ["PLC2P", "REPC2"],          # the rays of the first restart's member taken one slice-pair past the corner whose label they carry
    "xp0_drop": ["PLC2P", "REPC2"],               # the corner's x+ offset not passed to the chain
    "xm0_drop": ["PLC2P", "REPC2"],               # the corner's x- offset not passed to the chain
    "short_limit": ["CHL:38", "CHL:42", "CHS:38", "CHS:42", "CIND:38", "REPC2"],     # the chain stopped at F = 1.5 2^12
    "q_scale": ["CINDr:38", "PREDREP:38", "PREDREP:42", "TRAJ:42"],                  # Q of the second restart normalized by delta' instead of 2 delta'
    "no_offset": ["CHL:38", "CHL:42", "FATE:38", "FATE:42"],                          # the corner's t and l offsets not added to the sweep's
    "corner_off": ["REPC2"],                       # the unchanged member's rays start one node past the corner
    "flux_sign": ["CHF:38", "CHF:42"],
    "no_zoom": ["PLC1P"],
    "dp_full": ["PLD2"],                           # delta'' first guess from twice the first pair's half-width
    "gate_off": ["PLG"],
    "coef_off": ["PLB1", "PLB2", "PREDREP:38", "PREDREP:42"],                         # the relation's rdot coefficient 0.70 for 0.78
    "no_gate_record": ["BLINDORD:38", "BLINDORD:42"],
    "fate_swap": ["FATE:38", "FATE:42"],
    "rth_off": ["CINDr:38", "TRAJ:38", "TRAJ:42"],
    "m_off": ["CIND:38"],                          # M + 1e-4 (BLIND:42 already fails in the development set at h = 0.02: the relation's M_0 and coefficients belong to h = 0.005)
    "dep_off": ["DEPT:38", "DEPT:42", "TRAJ:38", "TRAJ:42"],
    "ref_off": ["CIND:38"],                        # #387's M + 5e-5
    "hdiff_scale": ["HDM:38", "HDM:42"],
}


if __name__ == "__main__":
    main()
