#!/usr/bin/env python3
"""#41's apparent-horizon chain from #284's restart corner, at departure times t_dep = 26 .. 38 (#387). D = 4 (n = 2), family G, B = 0.1, h = 0.01 and 0.005.

#284 restarted the pair p*_h -/+ 1e-11 of #267 at the corner (x+_1, x-_1) of its throat locus at t = 18: the two rays through the corner carry the mean of the pair plus A times its
normalized odd part (the unstable mode), and the amplitude A* of the mode was bisected on the fate to the rounding of the data. The pair A* -/+ delta' then stalls to a departure time
t_dep that is set by delta' (|odd| = 1e-3 r_th at t_dep, #267's definition). This driver runs #41's chain (settled_mass.chain, unchanged; same F1, K, Nc rules as #267) on the collapse side
A* - delta' from the corner (dn.Data with x0p, x0m), reads the member at departure from the pair A* -/+ delta' (#266's and #267's readers), and sets the plateau of M_AH against
M(1e-12) + 0.277 (r_th(t_dep) - 1.0086) of #267.

    python3 settled_mass_restart_chain.py planted [--mutate=NAME]                       planted cases (corner Schwarzschild, delta' law and departure reader, prediction test)
    python3 settled_mass_restart_chain.py member --h=H --arm=grid|resolve --t=26 --out=DIR [--i284=ROOT]    one restart member: delta' for the target t_dep, the pair read, fates, the chain
    python3 settled_mass_restart_chain.py repc   --h=H --out=DIR [--i284=ROOT]          the base members' own rays (and the grid arm's A = -delta) through the corner chain against #267's e11 chain
    python3 settled_mass_restart_chain.py analyze --raw=DIR [--hs=0.01,0.005] [--mutate=NAME] [--baseline=FILE]

Conventions as settled_mass_restart.py: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, t = (x+ + x-)/sqrt2. Status words as in AGENTS.md: every number is numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_restart as rs      # noqa: E402  (#284's restart: imports #266's driver, #255's estimator, #225, #40, #39 unchanged)
import settled_mass_member as mem      # noqa: E402  (#267's driver: the planted member, the speed reader)
b = rs.b
dn, sm, g, th, tl = b.dn, b.sm, b.g, b.th, b.tl

SQ2 = math.sqrt(2.0)
MUT = None
ND = 2
FAM, B0 = "G", 0.1
I284 = os.path.expanduser("~/Source/negative-mass-raw/I284-mac")
I267 = rs.I267
RS_MUTS = {"corner_off", "q_scale", "no_offset"}          # mutations of settled_mass_restart.py that this driver passes through


def mut(name):
    return MUT == name


def set_mut(name):
    global MUT
    MUT = name
    rs.MUT = name if name in RS_MUTS else None
    sm.MUT = name if name in ("short_limit", "no_zoom") else None
    g.MUT = name if name in ("flux_sign",) else None


# --------------------------------------------------------------------------------------------------------------------
# declared constants (the raw README, written before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    eps_dep=1e-3,                      # #267's departure: |odd| = eps r_th
    slope=0.277, r_ref_issue=1.0086,   # the issue's prediction: M(1e-12) + 0.277 (r_th - 1.0086); M(1e-12), r_th(1e-12) are #267's e12 at the same h
    bar_pred=6e-5,                     # the issue's bar
    t_gate=(26.0, 30.0, 34.0, 38.0),   # the issue's departure times
    t_sup=(22.0, 24.0, 28.0, 32.0, 36.0),    # supplementary (gates nothing)
    t_gate_resolve=(26.0, 30.0, 34.0),       # resolve arm gating up to 34: its pair ends 3 to 4 earlier (#284)
    tol_dep=0.02, bar_dept=0.05, max_iter=6, lam0=1.15,
    bar_traj=5e-5,                     # TRAJ: r_th(t_dep) of the restart pair against #284's final-bracket pair at the same t
    bar_repc=1e-12, bar_repd=5e-5,     # REPC (members' own rays: equal to the series' roundoff; M exactly), REPD (the grid arm's data(A = -delta): its 2e-16 data difference moves M by roundoff scatter, 4e-8 at h = 0.02)
    bar_link=6e-5,                     # LINK: restart at #267's t_dep(e12) against its M and r_th through the relation
    bar_hdm=5e-5,                      # HDM: |M(0.01) - M(0.005)| (#267's RH)
    bar_first_law=2e-2, bar_settle=1e-4, bar_flux05=1e-5,      # #41's RC4, RC8
    plc=dict(corners=((1.5, 2.0), (2.5, 3.5)), hs=(0.02, 0.01, 0.005, 0.0025), bar_M=1e-4, band=(1.75, 2.25), bar_x=5e-5, bar_F=3e-4),
    pld=dict(bar_t=2e-5, bar_r=5e-5, bar_g=1e-5, targets=(26.0, 30.0, 34.0, 38.0), dp=1e-18),
)


# --------------------------------------------------------------------------------------------------------------------
# the chain from a corner
# --------------------------------------------------------------------------------------------------------------------
def call_chain(n, eps, h, Sp, Sm, xp0, xm0, nm0, c0, jg0, F1, Fmax, Nc, **kw):
    """settled_mass.chain with the corner's x+ and x- of the first node (the offsets that are new here). Mutations xp0_drop, xm0_drop: the offsets not passed."""
    xp0 = 0.0 if mut("xp0_drop") else xp0
    xm0 = 0.0 if mut("xm0_drop") else xm0
    return sm.chain(n, eps, h, Sp, Sm, xp0, xm0, nm0, c0, jg0, F1, Fmax, Nc, **kw)


def chain_corner(mk, meta, A, A_up=None, K=None, log=lambda *a: None):
    """#40's fates at A (collapse wanted) and A_up (expansion wanted) on the restart rectangle to t = 60, then #41's chain from the first trapped cell, on the data
    mk(A, N) (a dn.Data with x0p = i1 h, x0m = j1 h). The sizes follow settled_mass_g.run_real_g (dxp = 12, dm = 3, Nc cells of h/2^k)."""
    h = meta["h"]
    F1 = sm.CRIT["F1"]
    K = (12 if mut("short_limit") else sm.CRIT["K"]) if K is None else K
    Nc = sm.nc_of(h)
    Nf = rs.n_fate(meta, 60.0)
    pt = rs.fate_run(mk(A, Nf))
    up = rs.fate_run(mk(A_up, Nf)) if A_up is not None else dict(fate=1)
    out = dict(point=pt, up=up, A=A, A_up=A_up, Nc=Nc, F1=F1, K=K, h=h)
    if pt["fate"] != -1 or up["fate"] != 1:
        out.update(ser={}, status=f"fates {pt['fate']}, {up['fate']} (wanted -1, +1)", event=None, levels=[])
        return out
    Np = pt["i"] + int(round(sm.CRIT["dxp"] / h))
    nm0 = pt["j"] + int(round((sm.CRIT["dm"] + Nc * h / 4) / h))
    N = max(Np, nm0)
    if N > meta["nr"]:
        out.update(ser={}, status=f"rays too short: need {N} nodes, have {meta['nr']}", event=None, levels=[])
        return out
    d = mk(A, N)
    r = call_chain(ND, d.eps, h, d.Sp[:, :Np + 1], d.Sm, meta["i1"] * h, meta["j1"] * h, nm0, None, None, F1, F1 * 2.0 ** K, Nc, tol=sm.CRIT["tol"], rcut=sm.CRIT["rcut"], log=log)
    out.update(r, Np=Np, nm0=nm0, levels=len(r["levels"]))
    del out["levels"]
    out["levels"] = len(r["levels"])
    return out


# --------------------------------------------------------------------------------------------------------------------
# planted case 1: exact Schwarzschild through the corner path
# --------------------------------------------------------------------------------------------------------------------
def schw_corner(h, corner, F1, K, Nc, lam=0.6, kp=2.0, xh=5.0, xs=3.0):
    """settled_mass.schw_planted with the data restricted to the two rays through the interior corner (xp0, xm0) of the exact solution: x- = xm0 for x+ >= xp0 and
    x+ = xp0 for x- >= xm0. Returns the series and the errors of M, of the horizon's x- and of F(x+) = e^{kp (x+ - xs)} on it."""
    xp0, xm0 = corner
    Fmax = F1 * 2.0 ** K
    Xf = xs + math.log(Fmax) / kp + 1.0
    Np = int(round((Xf - xp0) / h))
    nm0 = int(round((xh - xm0) / h)) + Nc // 4 + 6
    xp = xp0 + np.arange(Np + 1) * h
    xm = xm0 + np.arange(nm0 + 1) * h
    Sp = np.zeros((2, Np + 1))
    Sm = np.zeros((2, nm0 + 1))
    Sp[0], Sp[1] = sm.schw_exact(lam, kp, xh, xp, xm0 + 0.0 * xp, xs)
    Sm[0], Sm[1] = sm.schw_exact(lam, kp, xh, xp0 + 0.0 * xm, xm, xs)
    out = call_chain(2, [], h, Sp, Sm, xp0, xm0, nm0, 0, (xh - xm0) / h, F1, Fmax, Nc, tol=0.0, log=lambda *x: None)
    s = out["ser"]
    if len(s["M"]) == 0:
        inf = np.array([np.inf])
        return out, dict(e_M=inf, e_x=inf, e_F=inf)
    return out, dict(e_M=np.abs(s["M"] - lam / 2), e_x=np.abs(s["xm"] - xh), e_F=np.abs(np.log(s["F"]) - kp * (s["xp"] - xs)))


# --------------------------------------------------------------------------------------------------------------------
# the departure: delta' law, the pair read, the member at departure
# --------------------------------------------------------------------------------------------------------------------
def delta_law(t, rtun, odd, dp, target, eps):
    """delta' at which the pair A* -/+ delta' departs at `target` (|odd| = eps r_tun), from a pair of half-width dp: odd is linear in delta', so delta' = dp eps r / |odd| at target
    (log-linear interpolation in t of |odd|, linear of r). Mutation dp_full: the pair's full width used for dp."""
    dp = 2.0 * dp if mut("dp_full") else dp
    ok = np.abs(odd) > 0
    lo = np.interp(target, t[ok], np.log(np.abs(odd[ok])))
    return float(dp * eps * np.interp(target, t, rtun) / math.exp(lo))


def dep_state(loc, rows, h, eps=None):
    """The member at departure of a pair (#266's member_at on the pair's mean, linear interpolation of the two slices that bracket t_dep) and the throat radius's speed there."""
    eps = CRIT["eps_dep"] if eps is None else eps
    e = dict(h=h, loc=loc, m=dict(rows=rows))
    m = b.member_at(e, eps, "m")
    m["speed"] = mem.speed_at(loc, m["t_dep"]) if np.isfinite(m["t_dep"]) else float("nan")
    ks = [r for r in rows if abs(r["t"] - m["t_dep"]) <= 0.5]
    m["rms"] = float(max(r["rms_m"] for r in ks)) if ks else float("nan")
    return m


def planted_pair(h, delta, t0=14.0, t1=46.0, tr0=14.0, tr1=44.0):
    """A synthetic pair with the planted odd part Q0 delta e^{lambda t} r_th (mem.planted_traj for r_th and gamma_1) and profile rows every 0.5 in t of the exact static member:
    loc and rows as the pair read gives them (t, s, r, tau of both sides)."""
    dt = h / SQ2
    t = np.arange(t0, t1, dt)
    rt, g1t = mem.planted_traj(t)
    q = mem.Q0 * delta * np.exp(mem.LAM_T * t) * rt
    s = np.arange(len(t)) + int(round(t0 / dt))
    loc = dict(s_a=s, s_b=s, t_a=t, t_b=t, tau_a=0.97 * t, tau_b=0.97 * t, r_a=rt - q, r_b=rt + q)
    rows = []
    r_pts = np.array(tl.STALL["r_pts"], float)
    for tk in np.arange(tr0, tr1 + 1e-9, 0.5):
        rth_k, g_k = (float(x) for x in mem.planted_traj(np.array(tk)))
        s_k = g_k / math.sqrt(1 + g_k * g_k)
        Mp, Mm = tl.member_M(ND, rth_k, s_k, r_pts * rth_k)
        rows.append(dict(s=int(round(tk * SQ2 / h)), t=float(tk), r_th=rth_k, r_th_a=rth_k, rr_m=(r_pts * rth_k).tolist(), Mp_m=Mp.tolist(), Mm_m=Mm.tolist(), rms_m=0.0,
                         rr_a=(r_pts * rth_k).tolist(), Mp_a=Mp.tolist(), Mm_a=Mm.tolist()))
    return loc, rows


def odd_arrays(loc):
    """t, mean throat radius, odd part of a pair on the slices both runs have."""
    t, rtun, odd = b.odd_series(dict(s=loc["s_a"], t=loc["t_a"], r=loc["r_a"]), dict(s=loc["s_b"], r=loc["r_b"]))
    return t, rtun, odd


def pair_read(R, A_star, dp, target, log=None):
    """The pair A* -/+ dp through throat_locus.sweep (settled_mass_restart.read_pair, offsets added) on the triangle to target + 4.5, profile slices from target - 2 to target + 1.5;
    returns loc (t, s, r, tau of both sides), rows, t_c and the sweeps' ends."""
    meta = R.meta
    h = meta["h"]
    t_c = rs.t_c_of(meta)
    runs, t_c = rs.read_pair(R, A_star, dp, target + 4.5, target - 2.0, log=log)
    La, Lb = runs[-1], runs[1]
    rows = rs.restart_rows(La, Lb, t_c, target + 1.5, target - 2.0)
    loc = dict(s_a=La["s"], s_b=Lb["s"], t_a=La["t"], t_b=Lb["t"], r_a=La["r"], r_b=Lb["r"], tau_a=La["tau"], tau_b=Lb["tau"], l_a=La["l"], l_b=Lb["l"])
    return loc, rows, t_c, dict(cross_a=La["cross"], cross_b=Lb["cross"], ev40_a={k: list(v) for k, v in La["ev40"].items()}, ev40_b={k: list(v) for k, v in Lb["ev40"].items()})


def paths(i284, h, arm):
    base = os.path.join(i284, "runs", f"h{h:g}", "c0")
    return base, os.path.join(base, f"tune_{arm}"), os.path.join(base, f"read_{arm}")


def load_restart(i284, h, arm):
    base, tune, read = paths(i284, h, arm)
    arrs, meta = rs.load_base(base)
    tj = json.load(open(os.path.join(tune, "tune.json")))
    R = rs.Restart(arrs, meta, resolve=(arm == "resolve"))
    return R, tj, read, arrs, meta


def member_cmd(h, arm, target, out, i284=I284, log=lambda m: print(m, flush=True), K=None):
    """One restart member. delta' for the target from #284's final-bracket pair, corrected by the measured departure (at most max_iter reads) until |t_dep - target| <= tol_dep;
    then #40's fates and #41's chain from the corner on A* - delta'."""
    t0 = time.time()
    b.set_family(FAM, B0)
    R, tj, read, arrs, meta = load_restart(i284, h, arm)
    A_star = tj["A_star"]
    os.makedirs(out, exist_ok=True)
    lz = np.load(os.path.join(read, "locus.npz"))
    mj = json.load(open(os.path.join(read, "member.json")))
    dpf = mj["dp"]
    d_k = delta_law(lz["t"], lz["r"], lz["odd"], dpf, target, CRIT["eps_dep"])
    iters = []
    lam = CRIT["lam0"]
    for k in range(CRIT["max_iter"]):
        loc, rows, t_c, ends = pair_read(R, A_star, d_k, target)
        st = dep_state(loc, rows, h)
        iters.append(dict(delta=d_k, t_dep=st["t_dep"], r_th=st["r_th"], g1=st["g1"]))
        log(f"  iter {k}: delta' = {d_k:.4e}, t_dep = {st['t_dep']:.4f} (target {target:g}), r_th = {st['r_th']:.7f}, gamma_1 = {st['g1']:.6f}, {time.time() - t0:.0f} s")
        if not np.isfinite(st["t_dep"]):
            d_k *= math.exp(lam * 1.0)
            continue
        if abs(st["t_dep"] - target) <= CRIT["tol_dep"]:
            break
        if len(iters) >= 2 and np.isfinite(iters[-2]["t_dep"]) and iters[-1]["t_dep"] != iters[-2]["t_dep"]:
            lam = (math.log(iters[-1]["delta"]) - math.log(iters[-2]["delta"])) / (iters[-2]["t_dep"] - iters[-1]["t_dep"])
            lam = lam if 0.5 < lam < 2.0 else CRIT["lam0"]
        d_k = d_k * math.exp(lam * (st["t_dep"] - target))
    t, rtun, odd = odd_arrays(loc)
    kk = (t >= st["t_dep"] - 4.0) & (t <= st["t_dep"])
    rate = float(np.polyfit(t[kk], np.log(np.abs(odd[kk])), 1)[0]) if kk.sum() > 4 else float("nan")
    d_fin = iters[-1]["delta"]
    mk = lambda A, N: R.data(A, N)          # noqa: E731
    ch = chain_corner(mk, meta, A_star - d_fin, A_up=A_star + d_fin, K=K, log=log)
    s = ch["ser"]
    summ = dict(h=h, arm=arm, target=target, A_star=A_star, delta=d_fin, iters=iters, t_dep=st["t_dep"], r_th=st["r_th"], g1=st["g1"], s_th=st["s_th"], speed=st["speed"], rms=st["rms"],
                mode_rate=rate, ends=ends, point=ch["point"], up=ch["up"], status=ch["status"], Np=ch.get("Np"), nm0=ch.get("nm0"), Nc=ch["Nc"], F1=ch["F1"], K=ch["K"], levels=ch.get("levels"),
                event=ch["event"], t_c=t_c)
    if len(s) and len(s.get("r", [])):
        q = g.summary_g(s, h)
        i1 = int(np.argmax(s["F"] >= 20.0))
        dMs = s["M"][i1] - s["M"][0]
        summ.update(cols=int(len(s["r"])), xp0=float(s["xp"][0]), xp1=float(s["xp"][-1]), F_end=float(s["F"][-1]), M_start=float(s["M"][0]), M_end=float(s["M"][-1]), min_edge=float(s["edge"].min()),
                    plat1=q["plat1"], plat05=q["plat0.5"], rng1=q["rng1"], dplat=q["dplat"], flux05=q["flux05"], drift1=q["drift1"],
                    first_law=float(abs(dMs - g.flux_integral_g(s, 0, i1)) / abs(dMs)) if abs(dMs) > 0 else float("inf"))
        np.savez(os.path.join(out, "series.npz"), **s)
    summ["secs"] = round(time.time() - t0, 1)
    np.savez_compressed(os.path.join(out, "pair.npz"), t=t, r=rtun, odd=odd)
    json.dump(summ, open(os.path.join(out, "member.json"), "w"), indent=1)
    json.dump(rows, open(os.path.join(out, "rows.json"), "w"))
    log(json.dumps({k: summ[k] for k in ("h", "arm", "target", "delta", "t_dep", "r_th", "g1", "status", "plat1", "secs") if k in summ}))
    return summ


# --------------------------------------------------------------------------------------------------------------------
# reproduction of #267's chain from the corner
# --------------------------------------------------------------------------------------------------------------------
INDEX_KEYS = ("c", "row", "edge")        # counted from the first node of the level-0 grid, so they differ by the corner's node offsets (the physical arrays do not)


def series_diff(s1, s2):
    """Max abs difference of every array of two chain series except the node counts c, row, edge (inf if their lengths differ)."""
    keys = [k for k in s1 if k in s2 and k not in INDEX_KEYS and isinstance(s1[k], np.ndarray) and s1[k].ndim == 1]
    n1, n2 = len(s1["r"]), len(s2["r"])
    if n1 != n2:
        return dict(n1=n1, n2=n2, max=float("inf"), per={})
    per = {k: float(np.max(np.abs(s1[k] - s2[k]))) if n1 else 0.0 for k in keys}
    return dict(n1=n1, n2=n2, max=max(per.values()) if per else float("inf"), per=per, M=per.get("M", float("inf")))


def repc_cmd(h, out, i284=I284, e=11, log=lambda m: print(m, flush=True)):
    """REPC: the base member a = p*_h - 10^-e as the restart data itself (rs.member_data: its own rays through the corner), through the corner chain. REPD: the grid arm's
    data(A = -delta) the same way. Both series are stored; the analysis sets them against #267's chain at the same parameter (stored series of e = 11)."""
    t0 = time.time()
    b.set_family(FAM, B0)
    base = os.path.join(i284, "runs", f"h{h:g}", "c0")
    arrs, meta = rs.load_base(base)
    os.makedirs(out, exist_ok=True)
    res = dict(h=h, e=e, corner=[meta["i1"], meta["j1"]])
    mk_a = lambda A, N: rs.member_data(arrs, meta, "a", N)        # noqa: E731
    mk_b = lambda A, N: rs.member_data(arrs, meta, "b", N)        # noqa: E731
    ch = chain_corner(lambda A, N: mk_a(A, N) if A == 0.0 else mk_b(A, N), meta, 0.0, A_up=1.0)
    res["rep"] = dict(status=ch["status"], event=ch["event"], point=ch["point"], up=ch["up"])
    if len(ch["ser"]):
        np.savez(os.path.join(out, "rep_series.npz"), **ch["ser"])
    log(f"REPC h = {h:g}: status {ch['status']}, columns {len(ch['ser'].get('r', []))}, event {ch['event']}")
    R = rs.Restart(arrs, meta, resolve=False)
    dl = meta["delta"]
    ch2 = chain_corner(lambda A, N: R.data(A, N), meta, -dl, A_up=dl)
    res["repd"] = dict(status=ch2["status"], event=ch2["event"], point=ch2["point"], up=ch2["up"])
    if len(ch2["ser"]):
        np.savez(os.path.join(out, "repd_series.npz"), **ch2["ser"])
    log(f"REPD h = {h:g}: status {ch2['status']}, columns {len(ch2['ser'].get('r', []))}, event {ch2['event']}")
    res["secs"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(out, "repc.json"), "w"), indent=1)
    return res


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(x, f="{:.2e}"):
    return f.format(x) if x is not None and np.isfinite(x) else "nan"


def mxa(a):
    return float(np.max(a)) if len(a) else float("inf")


def planted_checks(hs=None, log=print):
    """PLC1, PLC2: exact Schwarzschild through the corner path; PLD: the delta' law and the departure reader on a planted pair; PLP, PLN: the prediction test on planted members."""
    P = CRIT["plc"]
    hs = P["hs"] if hs is None else hs
    F1, K = sm.CRIT["F1"], sm.CRIT["K"]
    K_decl = K                                          # the declared limit F1 2^K (the mutation changes the run's K, not the bar)
    K = 0 if mut("no_zoom") else K
    allok1, allok2, det1, det2 = True, True, [], []
    for corner in P["corners"]:
        eM, eX, eF, st, Fend = [], [], [], [], []
        for h in hs:
            out, e = schw_corner(h, corner, F1, K, sm.nc_of(h))
            s = out["ser"]
            eM.append(mxa(e["e_M"]))
            eX.append(mxa(e["e_x"]))
            eF.append(mxa(e["e_F"]))
            st.append(out["status"])
            Fend.append(float(s["F"][-1]) if len(s["F"]) else 0.0)
            log(f"    PLC corner {corner} h = {h:g}: status {out['status']}, columns {len(s['M'])}, F to {Fend[-1]:.4g}, max |M - 0.3| {eM[-1]:.3e}, max |x- - x_h| {eX[-1]:.3e}, max |ln F - kp (x+ - xs)| {eF[-1]:.3e}")
        o = [sm.order(eM[i], eM[i + 1]) for i in range(len(hs) - 1)]
        i5 = hs.index(0.005) if 0.005 in hs else len(hs) - 1
        good1 = eM[i5] <= P["bar_M"] and all(P["band"][0] <= x <= P["band"][1] for x in o) and all(x == "limit" for x in st) and all(f >= 0.5 * F1 * 2.0 ** K_decl for f in Fend)
        allok1 &= good1
        det1.append(f"corner {corner}: max |M - 0.3| at h = {hs[i5]:g}: {eM[i5]:.2e} (bar {P['bar_M']:g}); orders {[round(x, 3) for x in o]} in {P['band']}; status {sorted(set(st))}; F to {[round(f) for f in Fend]}")
        if P["bar_x"] is not None:
            allok2 &= eX[i5] <= P["bar_x"] and eF[i5] <= P["bar_F"]
        det2.append(f"corner {corner}: |dx-| {eX[i5]:.2e}, |d ln F| {eF[i5]:.2e} at h = {hs[i5]:g}")
    check("PLC1", "exact Schwarzschild (M = 0.3) restricted to the rays through an interior corner, through the corner chain: M recovered, second order, limit reached", allok1, "; ".join(det1))
    if P["bar_x"] is None:
        check("PLC2", "the same: the horizon's x- and F(x+) on it at the corner's offsets (bars not declared: development)", None, "; ".join(det2))
    else:
        check("PLC2", f"the same: the horizon's x- to {P['bar_x']:g} and ln F(x+) to {P['bar_F']:g} of the exact values (the corner's offsets)", allok2, "; ".join(det2))
    # PLD: the delta' law and the departure reader on a planted pair of known amplitude
    D = CRIT["pld"]
    h = 0.005
    locf, rows = planted_pair(h, D["dp"])
    t, rtun, odd = odd_arrays(locf)
    et, er, eg = 0.0, 0.0, 0.0
    for tg in D["targets"]:
        dl = delta_law(t, rtun, odd, D["dp"], tg, CRIT["eps_dep"])
        loc, rows2 = planted_pair(h, dl)
        st = dep_state(loc, rows2, h)
        rt_, g_ = (float(x) for x in mem.planted_traj(np.array(tg)))
        et, er, eg = max(et, abs(st["t_dep"] - tg)), max(er, abs(st["r_th"] - rt_)), max(eg, abs(st["g1"] - g_))
        log(f"    PLD target {tg:g}: delta' {dl:.4e}, t_dep {st['t_dep']:.6f}, r_th {st['r_th']:.7f} ({rt_:.7f}), gamma_1 {st['g1']:.6f} ({g_:.6f})")
    check("PLD", f"planted pair of known amplitude: delta' from a pair of half-width {D['dp']:g} puts the departure at the target, and the reader returns the planted r_th and gamma_1",
          et <= D["bar_t"] and er <= D["bar_r"] and eg <= D["bar_g"], f"max error t_dep {et:.1e} (bar {D['bar_t']:g}), r_th {er:.1e} (bar {D['bar_r']:g}), gamma_1 {eg:.1e} (bar {D['bar_g']:g})")
    # PLP, PLN: the prediction test through planted members
    r_ref, M_ref = 1.0086, 0.2376
    rth = np.array([1.0141, 1.0196, 1.0254, 1.0313])
    Mp = M_ref + CRIT["slope"] * (rth - r_ref) + (1e-4 if mut("plant_off") else 0.0)
    res = pred_residuals(Mp, rth, M_ref, r_ref)
    check("PLP", "planted members on the line M(1e-12) + 0.277 (r_th - r_ref): residuals zero to 1e-12", mxa(np.abs(res)) <= 1e-12, f"max |residual| {mxa(np.abs(res)):.1e}")
    Mn = M_ref + CRIT["slope"] * (rth - r_ref) + np.array([0.0, 0.0, 0.0, 1.5e-4])
    resn = pred_residuals(Mn, rth, M_ref, r_ref)
    check("PLN", "a planted member 1.5e-4 off the line is outside the bar (the test can fail)", abs(resn[-1]) > CRIT["bar_pred"] and mxa(np.abs(resn[:3])) <= 1e-12, f"residuals {[f'{x:.1e}' for x in resn]}")


def pred_residuals(M, r_th, M_ref, r_ref):
    """M - [M_ref + slope (r_th - r_ref)] (the issue's prediction through the reference member)."""
    sl = 0.2 if mut("slope_off") else CRIT["slope"]
    return np.asarray(M) - (M_ref + sl * (np.asarray(r_th) - r_ref))


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored runs
# --------------------------------------------------------------------------------------------------------------------
def ref267(h, e=12):
    """#267's member at 10^-e (stored): plateau of M_AH, the member at departure (epsilon 1e-3), t_dep, the speed."""
    base = f"{I267}/runs/G_B0.1/h{h:g}/e{e}"
    ee = dict(h=h, loc=dict(np.load(base + "/member/locus.npz")), m=json.load(open(base + "/member/member.json")))
    s = dict(np.load(base + "/chain/series.npz"))
    m = b.member_at(ee, CRIT["eps_dep"], "m")
    return dict(M=g.summary_g(s, h)["plat1"], r_th=m["r_th"], g1=m["g1"], t_dep=m["t_dep"], speed=mem.speed_at(ee["loc"], m["t_dep"]), series=s)


def member_dir(raw, h, arm, t):
    return os.path.join(raw, "runs", f"h{h:g}", arm, f"t{t:g}")


def gating(arm, t):
    return t in (CRIT["t_gate"] if arm == "grid" else CRIT["t_gate_resolve"])


def load_members(raw, hs, arms=("grid", "resolve")):
    out = {}
    for h in hs:
        for arm in arms:
            ts = list(CRIT["t_gate"]) + list(CRIT["t_sup"]) + ["link"]
            for t in ts:
                tag = "link" if t == "link" else f"{t:g}"
                p = os.path.join(raw, "runs", f"h{h:g}", arm, f"t{tag}")
                if not os.path.exists(os.path.join(p, "member.json")):
                    continue
                m = json.load(open(os.path.join(p, "member.json")))
                sp = os.path.join(p, "series.npz")
                m["series"] = dict(np.load(sp)) if os.path.exists(sp) else None
                if mut("rth_off") and m.get("r_th") is not None:
                    m["r_th"] += 1e-4
                m["dir"] = p
                out[(h, arm, t)] = m
    return out


def analyze_cmd(raw, hs=(0.01, 0.005), baseline=None, emit=None, i284=I284):
    t0 = time.time()
    print("\n== Planted cases")
    planted_checks()
    M = load_members(raw, hs)
    refs = {h: ref267(h) for h in sorted(set(hs))}
    P = CRIT
    print("\n== Restart members: departure, the member at departure, the settled mass, against M(1e-12) + 0.277 (r_th - r_th(1e-12))")
    print("  h       arm      t_dep(target)  delta'      t_dep    r_th       gamma_1   speed     plateau M  M_pred     M - M_pred   issue-literal   status")
    resid = {}
    for (h, arm, t), m in sorted(M.items(), key=lambda kv: (kv[0][0], kv[0][1], 1e9 if kv[0][2] == "link" else kv[0][2])):
        if t == "link":
            continue
        rf = refs[h]
        if m.get("plat1") is None:
            print(f"  {h:<7g} {arm:<8} {t:6g}  failed: {m['status']}")
            continue
        mp = rf["M"] + (0.2 if mut("slope_off") else P["slope"]) * (m["r_th"] - rf["r_th"])
        mp_issue = rf["M"] + (0.2 if mut("slope_off") else P["slope"]) * (m["r_th"] - P["r_ref_issue"])
        resid[(h, arm, t)] = m["plat1"] - mp
        print(f"  {h:<7g} {arm:<8} {t:6g}        {m['delta']:.3e}  {m['t_dep']:.4f}  {m['r_th']:.6f}  {m['g1']:.6f}  {m['speed']:.3e}  {m['plat1']:.6f}  {mp:.6f}  {m['plat1'] - mp:+.2e}   {m['plat1'] - mp_issue:+.2e}   {m['status']}")
    for h in sorted(set(hs)):
        rf = refs[h]
        print(f"    reference #267 e12 at h = {h:g}: t_dep {rf['t_dep']:.3f}, r_th {rf['r_th']:.6f}, gamma_1 {rf['g1']:.6f}, speed {rf['speed']:.3e}, M {rf['M']:.6f}")
    hs_u = sorted(set(hs))
    # REPC, REPD
    for h in hs_u:
        pd_ = os.path.join(raw, "runs", f"h{h:g}", "repc")
        if not os.path.exists(os.path.join(pd_, "repc.json")):
            check(f"REPC[{h:g}]", "base member's own rays through the corner chain against #267's e11 chain", False, "no stored run")
            continue
        rc = json.load(open(os.path.join(pd_, "repc.json")))
        s267 = dict(np.load(f"{I267}/runs/G_B0.1/h{h:g}/e{rc['e']}/chain/series.npz"))
        i267 = json.load(open(f"{I267}/runs/G_B0.1/h{h:g}/e{rc['e']}/chain/summary.json"))
        ev_ok = {}
        for key, nm in (("rep", "rep_series.npz"), ("repd", "repd_series.npz")):
            sr = dict(np.load(os.path.join(pd_, nm))) if os.path.exists(os.path.join(pd_, nm)) else None
            d = series_diff(sr, s267) if sr is not None else None
            ev = rc[key]["event"]
            ev_ok[key] = (d, ev is not None and [ev[0] + rc["corner"][1], ev[1] + rc["corner"][0]] == list(i267["event"]))
        d1, e1 = ev_ok["rep"]
        ok1 = d1 is not None and d1["n1"] == d1["n2"] and d1["max"] <= P["bar_repc"] and rc["rep"]["status"] == "limit" and e1
        check(f"REPC[{h:g}]", f"h = {h:g}: the base member a's own rays as restart data, through the corner chain, equal #267's e11 chain series (every array but the node counts, {P['bar_repc']:g}; first trapped cell + corner = #267's)",
              ok1, f"columns {d1['n1'] if d1 else None} / {d1['n2'] if d1 else None}, max |d| {fmt(d1['max']) if d1 else 'nan'}, |dM| {fmt(d1['M']) if d1 and 'M' in d1 else 'nan'}, event {rc['rep']['event']} + corner {rc['corner']} against {i267['event']}")
        d2, e2 = ev_ok["repd"]
        ok2 = d2 is not None and d2["n1"] == d2["n2"] and d2.get("M", float("inf")) <= P["bar_repd"] and rc["repd"]["status"] == "limit" and e2
        check(f"REPD[{h:g}]", f"h = {h:g}: the grid arm's data(A = -delta) through the corner chain: M_AH(x+) equals #267's e11 chain to {P['bar_repd']:g}", ok2,
              f"columns {d2['n1'] if d2 else None} / {d2['n2'] if d2 else None}, max |dM| {fmt(d2.get('M')) if d2 else 'nan'}, max |d| {fmt(d2['max']) if d2 else 'nan'}")
    # per member checks
    for (h, arm, t), m in sorted(M.items(), key=lambda kv: (kv[0][0], kv[0][1], 1e9 if kv[0][2] == "link" else kv[0][2])):
        tag = f"[{h:g},{arm},{t if t == 'link' else format(t, 'g')}]"
        is_link = t == "link"
        gate = is_link or gating(arm, t)
        ph = not gate
        ok_fate = m["point"]["fate"] == -1 and m["up"]["fate"] == 1
        if mut("fate_swap"):
            ok_fate = m["point"]["fate"] == 1 and m["up"]["fate"] == -1
        check("FATE" + tag, f"collapse at A* - delta', expansion at A* + delta' (#40's events on the rectangle to t = 60)", ok_fate, f"T {fmt(m['point'].get('T'), '{:.2f}')} / {fmt(m['up'].get('T'), '{:.2f}')}", ph=ph)
        if m.get("plat1") is None:
            check("CHL" + tag, "chain ends at the declared limit", False, "no series: " + str(m["status"]), ph=ph)
            continue
        tgt = rs_t_dep_ref(h, refs) if is_link else t
        check("DEPT" + tag, f"the pair A* -/+ delta' departs at the target (|t_dep - target| <= {P['bar_dept']:g}; {len(m['iters'])} reads)", abs(m["t_dep"] - tgt) <= P["bar_dept"],
              f"t_dep {m['t_dep']:.4f}, target {tgt:.4f}, delta' {m['delta']:.3e}, mode rate {m['mode_rate']:.3f}", ph=ph)
        # TRAJ: r_th at the departure of the restart pair against #284's final-bracket pair at the same t
        lz = np.load(os.path.join(i284, "runs", f"h{h:g}", "c0", f"read_{arm}", "locus.npz"))
        r284 = float(np.interp(m["t_dep"], lz["t"], lz["r"]))
        check("TRAJ" + tag, f"r_th(t_dep) of the restart pair equals #284's final-bracket pair's r_th at the same t to {P['bar_traj']:g}", abs(m["r_th"] - r284) <= P["bar_traj"],
              f"{m['r_th']:.7f} against {r284:.7f}: {m['r_th'] - r284:+.2e}", ph=ph)
        s = m["series"]
        Fmax = sm.CRIT["F1"] * 2.0 ** sm.CRIT["K"]          # the declared limit, not the run's own
        ok_l = m["status"] == "limit" and 0.5 * Fmax <= m["F_end"] < Fmax and m["min_edge"] >= m["Nc"] / 8
        check("CHL" + tag, f"chain ends at the declared limit (F in [{0.5 * Fmax:g}, {Fmax:g}), horizon at least Nc/8 from the box edges)", ok_l, f"status {m['status']}, F_end {m['F_end']:.0f}, edge {m['min_edge']:.0f}/{m['Nc']}", ph=ph)
        i1 = int(np.argmax(s["F"] >= 20.0))
        dMs = s["M"][i1] - s["M"][0]
        flr = abs(dMs - g.flux_integral_g(s, 0, i1)) / abs(dMs)
        check("CHF" + tag, f"first law on the horizon from the first trapped cell to F = 20 (relative {P['bar_first_law']:g})", flr <= P["bar_first_law"], f"{flr:.2e}", ph=ph)
        q = g.summary_g(s, h)
        check("CHS" + tag, f"M_AH has settled: plateau change <= {P['bar_settle']:g}, horizon flux <= {P['bar_flux05']:g}", abs(q["dplat"]) <= P["bar_settle"] and q["flux05"] <= P["bar_flux05"],
              f"plateau change {q['dplat']:+.1e}, flux {q['flux05']:.1e}", ph=ph)
    # LINK and PRED
    for (h, arm, t), m in sorted(M.items(), key=lambda kv: (kv[0][0], kv[0][1], 1e9 if kv[0][2] == "link" else kv[0][2])):
        if m.get("plat1") is None:
            continue
        rf = refs[h]
        tag = f"[{h:g},{arm},{t if t == 'link' else format(t, 'g')}]"
        if t == "link":
            rfl = refs[h]
            res = pred_residuals([m["plat1"]], [m["r_th"]], rfl["M"], rfl["r_th"])[0]
            check("LINK" + tag, f"restart at #267's own t_dep(1e-12) = {rf['t_dep']:.3f}: M against #267's e12 through the relation, M - [M12 + 0.277 (r_th - r_th12)] within {P['bar_link']:g}", abs(res) <= P["bar_link"],
                  f"M {m['plat1']:.6f} against {rfl['M']:.6f}, r_th {m['r_th']:.6f} against {rfl['r_th']:.6f}: residual {res:+.2e}")
            continue
        res = resid.get((h, arm, t))
        gate = gating(arm, t)
        check("PRED" + tag, f"M within {P['bar_pred']:g} of M(1e-12) + 0.277 (r_th - r_th(1e-12)) (#267's e12 at this h)", abs(res) <= P["bar_pred"], f"residual {res:+.2e}; r_th {m['r_th']:.6f}, M {m['plat1']:.6f}", ph=not gate)
    # h difference
    if len(hs) == 2:
        for arm in ("grid", "resolve"):
            for t in list(CRIT["t_gate"]) + list(CRIT["t_sup"]):
                k0, k1 = (hs[0], arm, t), (hs[1], arm, t)
                if k0 in M and k1 in M and M[k0].get("plat1") is not None and M[k1].get("plat1") is not None:
                    d = M[k0]["plat1"] * (1.0 + 3e-4 if mut("hdiff_scale") else 1.0) - M[k1]["plat1"]
                    check(f"HDM[{arm},{t:g}]", f"plateau at h = {hs[0]:g} and {hs[1]:g} agree within {P['bar_hdm']:g}", abs(d) <= P["bar_hdm"], f"{d:+.2e}; r_th {M[k0]['r_th'] - M[k1]['r_th']:+.2e}", ph=not gating(arm, t))
    posthoc_report(M, refs, hs_u)
    fail = sorted({canon(c) for c, ok, ph in results if ok is False and not ph})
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


M0_H = {0.01: 0.223095, 0.005: 0.223086}            # #267's M_0 (the B = 0 plateau) at the two h
AB3 = (0.2300, 0.272, 0.78)                          # #267's post hoc three-parameter relation y = M / r_th - M_0 = a g1 + b g1^2 + c rdot (nine points, fitted post hoc)


def posthoc_report(M, refs, hs_u):
    """Reported, gating nothing: M / r_th, the local slope dM / dr_th along t_dep, and #267's post hoc three-parameter relation (gamma_1, speed) at its published coefficients."""
    print("\n== Post hoc (gates nothing): M / r_th, dM/dr_th between consecutive t_dep, and #267's three-parameter relation (coefficients fixed from its note)")
    print("  h       arm      t_dep   M/r_th    gamma_1   speed     dM/dr_th (from previous)   excess      M3 - M  (three-parameter relation, M0 of #267)")
    print("          (excess = dM - (M/r_th) dr_th over the interval from the previous t_dep, the quantity of #267's post hoc decay: +4.65e-4, +3.02e-4, +1.97e-4, +1.32e-4, +0.86e-4 per decade of delta)")
    for h in hs_u:
        for arm in ("grid", "resolve"):
            prev = None
            for t in sorted(list(CRIT["t_gate"]) + list(CRIT["t_sup"])):
                m = M.get((h, arm, t))
                if m is None or m.get("plat1") is None:
                    continue
                sl = (m["plat1"] - prev["plat1"]) / (m["r_th"] - prev["r_th"]) if prev is not None else float("nan")
                ex = (m["plat1"] - prev["plat1"]) - 0.5 * (m["plat1"] / m["r_th"] + prev["plat1"] / prev["r_th"]) * (m["r_th"] - prev["r_th"]) if prev is not None else float("nan")
                m3 = m["r_th"] * (M0_H.get(h, float("nan")) + AB3[0] * m["g1"] + AB3[1] * m["g1"] ** 2 + AB3[2] * m["speed"])
                print(f"  {h:<7g} {arm:<8} {t:5g}  {m['plat1'] / m['r_th']:.6f}  {m['g1']:.6f}  {m['speed']:.3e}  {sl:8.4f}            {ex:+.2e}   {m3 - m['plat1']:+.2e}")
                prev = m


def rs_t_dep_ref(h, refs):
    return refs[h]["t_dep"]


def canon(cid):
    """PRED[0.01,grid,26] -> PRED:grid:26 (the h dropped): the check and the arm and the time, as the mutation sets list them."""
    if "[" not in cid:
        return cid
    name, rest = cid.split("[", 1)
    parts = [x for x in rest.rstrip("]").split(",") if x not in {f"{h:g}" for h in (0.02, 0.01, 0.005)}]
    return name + ("".join(":" + x for x in parts))


MUTATIONS = {          # name: the checks that newly fire (computed in the development set at h = 0.02, raw I387-mac dev/mut, before being declared in its README)
    "xp0_drop": ["PLC2", "REPC"],
    "xm0_drop": ["PLC2", "REPC"],
    "corner_off": ["REPC"],
    "q_scale": ["CHL:grid:30", "CHL:grid:34", "CHL:grid:38", "CHL:resolve:26", "CHL:resolve:30", "CHL:resolve:34", "FATE:grid:30", "FATE:grid:34", "FATE:grid:38", "FATE:resolve:26", "FATE:resolve:30", "FATE:resolve:34", "REPD", "TRAJ:grid:26", "TRAJ:resolve:link"],
    "no_offset": ["CHL:grid:30", "CHL:grid:34", "CHL:grid:38", "CHL:resolve:34", "DEPT:grid:26", "DEPT:grid:link", "DEPT:resolve:26", "DEPT:resolve:30", "DEPT:resolve:link", "FATE:grid:30", "FATE:grid:34", "FATE:grid:38", "FATE:resolve:34", "LINK:grid:link", "LINK:resolve:link", "TRAJ:grid:26", "TRAJ:grid:link", "TRAJ:resolve:26", "TRAJ:resolve:30", "TRAJ:resolve:link"],
    "short_limit": ["CHL:grid:26", "CHL:grid:30", "CHL:grid:34", "CHL:grid:38", "CHL:grid:link", "CHL:resolve:26", "CHL:resolve:30", "CHL:resolve:34", "CHL:resolve:link", "CHS:grid:26", "CHS:grid:30", "CHS:grid:34", "CHS:grid:38", "CHS:grid:link", "CHS:resolve:26", "CHS:resolve:30", "CHS:resolve:34", "CHS:resolve:link", "LINK:grid:link", "LINK:resolve:link", "REPC", "REPD"],
    "slope_off": ["PLN", "PLP"],
    "hdiff_scale": ["HDM:grid:26", "HDM:grid:30", "HDM:grid:34", "HDM:grid:38", "HDM:resolve:26", "HDM:resolve:30", "HDM:resolve:34"],
    "flux_sign": ["CHF:grid:26", "CHF:grid:30", "CHF:grid:34", "CHF:grid:38", "CHF:grid:link", "CHF:resolve:26", "CHF:resolve:30", "CHF:resolve:34", "CHF:resolve:link"],
    "fate_swap": ["FATE:grid:26", "FATE:grid:30", "FATE:grid:34", "FATE:grid:38", "FATE:grid:link", "FATE:resolve:26", "FATE:resolve:30", "FATE:resolve:34", "FATE:resolve:link"],
    "rth_off": ["TRAJ:grid:26", "TRAJ:grid:30", "TRAJ:grid:34", "TRAJ:grid:38", "TRAJ:grid:link", "TRAJ:resolve:26", "TRAJ:resolve:30", "TRAJ:resolve:34", "TRAJ:resolve:link"],
    "plant_off": ["PLP"],
    "dp_full": ["PLD"],
    "no_zoom": ["PLC1"],
}


def main():
    if os.name == "nt":                                    # #399: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--h", type=float)
    ap.add_argument("--arm", default="grid")
    ap.add_argument("--t", type=float)
    ap.add_argument("--out")
    ap.add_argument("--raw")
    ap.add_argument("--i284", default=I284)
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--baseline")
    ap.add_argument("--emit")
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--target_ref", action="store_true", help="member: take the target from #267's t_dep(1e-12) at this h (the LINK member)")
    a = ap.parse_args()
    set_mut(a.mutate)
    if a.cmd == "planted":
        planted_checks()
        nfail = sum(1 for _, ok, ph in results if ok is False)
        raise SystemExit(1 if nfail else 0)
    elif a.cmd == "member":
        t = ref267(a.h)["t_dep"] if a.target_ref else a.t
        member_cmd(a.h, a.arm, t, a.out, i284=a.i284)
    elif a.cmd == "repc":
        repc_cmd(a.h, a.out, i284=a.i284)
    elif a.cmd == "analyze":
        raise SystemExit(analyze_cmd(a.raw, tuple(float(x) for x in a.hs.split(",")), baseline=a.baseline, emit=a.emit, i284=a.i284))
    else:
        raise SystemExit(f"unknown command {a.cmd}")


if __name__ == "__main__":
    main()
