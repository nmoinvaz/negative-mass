#!/usr/bin/env python3
"""Controls K1-K5 of the outcome map (#46, design in outcome_map.md section 6). Exit 0 when every check passes.

    python3 check_omap.py k1 [--dx=2e-3] [--outdir=DIR] [--mutate=ghostsign_ham]   boost family, planted hyperbola
    python3 check_omap.py k2 [--dx=2e-3] [--outdir=DIR] [--mutate=ghostsign_ham]   pure ghost at every B of the grid
    python3 check_omap.py k3 [--dx=2e-4] [--i45=DIR] [--mutate=ham_coeff]          #45's stored B = 0 bracket ends
    python3 check_omap.py k3map --jsonl=PATH [--dx=2e-4] [--i45=DIR]               the map's B = 0 column against #45's p*0
    python3 check_omap.py k4 [--mutate=cls_sign|cls_status2|cls_filler]            classifier on planted records
    python3 check_omap.py k5 [--mutate=ghostsign_ham] [--dx=2e-3]                  energy identity on collapsing runs
    python3 check_omap.py hc PATH.jsonl ...                                        K5 on stored records (the map)

`all` runs k4, k1, k5, k2 (k3 needs #45's raw files and the map).
--mutate makes the control fail; every mutation is run once before its control is relied on. A ghost-only mutation
cannot act at B = 0, so the B = 0 column of K1 is shared with the unmutated run, as in check_admix.py.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import admix  # noqa: E402
import omap  # noqa: E402

# declared before the runs of record
K1_BS = (0.5, 1.0, 2.0)
K1_PP = (0.12, 0.17, 0.2, 0.25, 0.4, 0.8, 1.5)   # normal amplitudes of the B = 0 column; the boost family maps them to
K1_TOL = 1e-5                                    # p = sqrt(p'^2 + B^2); bisection width of the edge
K1_EDGE_REL = 2e-5                               # edge: |p_edge(B) - sqrt(p0^2 + B^2)| / that, two brackets of 1e-5
K1_TPP_REL = 1e-8                                # T_++ at equal thresholds, at points at least K1_COND from the B = 0 edge
K1_COND = 1e-3                                   # relative distance from the edge below which T_++ moves by ~3e6 times a
                                                 # shift of the input (roundoff of the boost image); only the class is tested
K2_PEAK = 1e-12                                  # pure ghost: peak and sampled max m must not exceed this
K3_REL = 1e-9                                    # stored t and peak at the stored bracket ends
K3_EDGE_REL = 1e-5                               # the map's B = 0 bracket must contain #45's p*0 within this
HC_BOUND = 1e-9                                  # |hc| at readable snapshots (check_admix.py's bound)
TPP_PLANT = 1e-12                                # K4: T_++ from horizon_diag on planted snapshots
NEG_MUT = ("ghostsign_ham", "lapse_coeff", "ham_coeff")


def say(ok, name, msg):
    print(f"{'PASS' if ok else 'FAIL'} {name}: {msg}", flush=True)
    return ok


def store(outdir, name):
    if not outdir:
        return None
    os.makedirs(outdir, exist_ok=True)
    return os.path.join(outdir, name)


def hz_pairs(r0, r1, rel):
    """T_++ of two records at the thresholds 0.9, 0.99, 0.999: (ok, worst relative difference, message)."""
    worst, ok = 0.0, True
    for k in omap.SIGN_THR:
        h0, h1 = r0["hz"][k], r1["hz"][k]
        if (h0 is None) != (h1 is None):
            return False, float("inf"), f"snapshot {omap.THR[k]} present in one only"
        if h0 is not None:
            d = abs(h1["tpp"] - h0["tpp"]) / abs(h0["tpp"]) if h0["tpp"] != 0 else abs(h1["tpp"])
            worst = max(worst, d)
    return worst <= rel, worst, ""


# --- K1 ---------------------------------------------------------------------------------------------------------------
def k1(o):
    mut = o.get("mutate", "none")
    dx = float(o.get("dx", 2e-3))
    outdir = o.get("outdir", "")
    cfg0 = omap.make_cfg(dx, mutate=mut if mut in ("lapse_coeff", "ham_coeff") else "none")
    cfg1 = omap.make_cfg(dx, mutate=mut, rg=3.0, dg=1.0)
    ev0 = omap.Evaluator(0.0, cfg0, store(outdir, f"k1_B0_dx{dx:g}_{mut}.jsonl"))
    for pp in K1_PP:
        ev0(pp, "grid")
    omap.refine(ev0, K1_TOL, 80, log=lambda s: None, tol_f=K1_TOL)
    b0 = omap.boundaries(ev0)
    pairs0 = [(x[2], x[3]) for x in b0]
    ok = say(bool(b0) and pairs0[0][0] == "D" and not {"W", "U"} & {c for pr in pairs0 for c in pr}, "K1 B=0 column",
             f"edges {pairs0} (want the first to leave D, no W or U); classes " + " ".join(omap.cls_of(ev0, p) for p in K1_PP))
    if not b0:
        return False
    for x in b0:
        print(f"  B=0 edge {x[2]}|{x[3]} bracket [{x[0]!r}, {x[1]!r}] rel width {x[4]:.2e}", flush=True)
    for B in K1_BS:
        ev = omap.Evaluator(B, cfg1, store(outdir, f"k1_B{B:g}_dx{dx:g}_{mut}.jsonl"))
        img = {}
        for pp in K1_PP:
            p = math.sqrt(pp ** 2 + B ** 2)
            ev(p, "grid")
            img[p] = pp
        omap.refine(ev, K1_TOL, 80, log=lambda s: None, tol_f=K1_TOL)
        worst_tpp, bad_cls, bad_tpp, fam, near, n_cond = 0.0, [], [], set(), 0.0, 0
        e0 = first_edge(b0)
        m0 = 0.5 * (e0[0] + e0[1]) if e0 else float("nan")
        for p in sorted(ev.cache):
            pp = img.get(p, math.sqrt(p ** 2 - B ** 2))
            r0 = ev0.cache[pp] if pp in ev0.cache else ev0(pp, "image")
            c0, c1 = omap.classify(r0), omap.classify(ev.cache[p])
            fam.add(c1["cls"])
            if c0["cls"] != c1["cls"]:
                bad_cls.append((pp, c0["cls"], c1["cls"]))
            good, w, msg = hz_pairs(r0, ev.cache[p], K1_TPP_REL)
            if abs(pp - m0) / m0 >= K1_COND:
                n_cond += 1
                worst_tpp = max(worst_tpp, w)
                if not good:
                    bad_tpp.append((pp, w, msg))
            elif math.isfinite(w):
                near = max(near, w)
        n = len(ev.cache)
        ok &= say(not bad_cls, f"K1 B={B:g} classes", f"equal to the B=0 class at {n - len(bad_cls)} of {n} evolved points"
                  f"{'' if not bad_cls else ' differ: ' + str(bad_cls)}")
        ok &= say(not bad_tpp, f"K1 B={B:g} T_++", f"worst relative difference {worst_tpp:.2e} bound {K1_TPP_REL:.0e} at "
                  f"{n_cond} points >= {K1_COND:g} from the edge; the {n - n_cond} nearer ones (class only): {near:.2e}"
                  f"{'' if not bad_tpp else ' ' + str(bad_tpp)}")
        ok &= say(fam <= {"D", "F", "H"}, f"K1 B={B:g} family", f"classes seen {sorted(fam)} (want only D, F and H)")
        eB = first_edge(omap.boundaries(ev))
        if eB is None or e0 is None:
            ok &= say(False, f"K1 B={B:g} first edge", f"none found (B=0: {e0}, B={B:g}: {eB})")
            continue
        m0, mB = 0.5 * (e0[0] + e0[1]), 0.5 * (eB[0] + eB[1])
        ex = math.sqrt(m0 ** 2 + B ** 2)
        rel = abs(mB - ex) / ex
        ok &= say(rel <= K1_EDGE_REL, f"K1 B={B:g} first edge {eB[2]}|{eB[3]}",
                  f"p*(B) {mB:.10f} hyperbola {ex:.10f} rel {rel:.2e} bound {K1_EDGE_REL:.0e}; "
                  f"circle sqrt(p0^2-B^2) {'n/a' if m0 < B else format(math.sqrt(m0 ** 2 - B ** 2), '.6f')}")
    return ok


def first_edge(bs):
    """The lowest boundary whose lower class is D: where the column first leaves D."""
    for x in bs:
        if x[2] == "D":
            return x
    return None


# --- K2 ---------------------------------------------------------------------------------------------------------------
def k2(o):
    mut = o.get("mutate", "none")
    dx = float(o.get("dx", 2e-3))
    outdir = o.get("outdir", "")
    Bs = [float(x) for x in o["Bs"].split(",")] if o.get("Bs") else [b for b in omap.GRID_B if b > 0]
    ok = True
    for B in Bs:
        ev = omap.Evaluator(B, omap.make_cfg(dx, mutate=mut), store(outdir, f"k2_B{B:g}_dx{dx:g}_{mut}.jsonl"))
        rec = ev(0.0, "k2")
        c = omap.classify(rec)
        good = (rec["status"] == 0 and c["cls"] == "D" and rec["peak"] <= K2_PEAK and rec["m_samp_max"] <= K2_PEAK
                and rec["t"] >= ev.cfg["t_end"] - 1e-9)
        ok &= say(good, f"K2 B={B:g} dx={dx:g}", f"class {c['cls']} status {rec['status']} t {rec['t']:.3f} peak {rec['peak']:.3e} "
                  f"max m sampled {rec['m_samp_max']:.3e} (want D, 0, t_end, <= {K2_PEAK:.0e})")
    return ok


# --- K3 ---------------------------------------------------------------------------------------------------------------
def i45_file(o, dx):
    d = os.path.expanduser(o.get("i45", "~/Source/negative-mass-raw/I45-rpi5/d4"))
    return os.path.join(d, f"B0_dx{dx:.0e}.jsonl".replace("e-0", "e-"))


def i45_stored(path):
    with open(path) as f:
        lines = [json.loads(x) for x in f if x.strip()]
    return lines[0]["cfg"], lines[-1], {r["p"]: r for r in lines[1:-1] if r.get("kind") == "eval"}


def k3(o):
    mut = o.get("mutate", "none")
    dx = float(o.get("dx", 2e-4))
    path = i45_file(o, dx)
    cfg_s, res_s, evs = i45_stored(path)
    cfg = omap.make_cfg(dx, mutate=mut if mut in ("lapse_coeff", "ham_coeff") else "none")
    same = lambda x, y: x == y or (isinstance(x, float) and math.isclose(x, y, rel_tol=1e-12))  # noqa: E731
    ok = say(all(same(cfg_s[k], cfg[k]) for k in cfg_s if k in cfg and k != "mutate"), "K3 same configuration",
             f"#45's {path.split('/')[-1]} and omap agree on {sorted(k for k in cfg_s if k in cfg)}")
    ev = omap.Evaluator(0.0, cfg, store(o.get("outdir", ""), f"k3_B0_dx{dx:g}_{mut}.jsonl"))
    for tag, p, want in (("lo", res_s["lo"], "D"), ("hi", res_s["hi"], None)):
        rec = ev(p, "k3")
        c = omap.classify(rec)
        st = evs[p]
        dt = abs(rec["t"] - st["t"]) / st["t"]
        dp = abs(rec["peak"] - st["peak"]) / st["peak"]
        good = rec["status"] == st["status"] and dt <= K3_REL and dp <= K3_REL and ((c["cls"] == "D") if want else (c["cls"] != "D"))
        ok &= say(good, f"K3 stored {tag} {p!r}", f"class {c['cls']} ({c['why']}); status {rec['status']} stored {st['status']}; "
                  f"t rel {dt:.1e} peak rel {dp:.1e} bound {K3_REL:.0e}; want {'D' if want else 'not D'}")
    return ok


def k3map(o):
    dx = float(o.get("dx", 2e-4))
    _, res_s, _ = i45_stored(i45_file(o, dx))
    p0 = res_s["pstar"]
    with open(o["jsonl"]) as f:
        lines = [json.loads(x) for x in f if x.strip()]
    recs = sorted((r for r in lines[1:] if r.get("kind") == "eval"), key=lambda r: r["p"])
    cl = [(r["p"], omap.classify(r, lines[0]["cfg"].get("t_end", 15.0))["cls"]) for r in recs]
    pairs = [(a, b) for (a, ca), (b, cb) in zip(cl, cl[1:]) if ca == "D" and cb != "D"]
    if not pairs:
        return say(False, "K3 map edge", "no D to non-D pair in the B = 0 column")
    lo, hi = pairs[0]
    good = lo * (1 - K3_EDGE_REL) <= p0 <= hi * (1 + K3_EDGE_REL)
    return say(good, "K3 map edge", f"bracket [{lo!r}, {hi!r}] width {(hi - lo) / hi:.2e}; #45 p*0 {p0!r}; "
               f"{len(pairs)} D to non-D pairs (the first is read)")


# --- K4 ---------------------------------------------------------------------------------------------------------------
def planted_res(status, t, peak, m_end, gs, finite=True, filler=(), n=2, N=400):
    """A fake run result. gs[k] is None (threshold k not reached) or the ghost's (Pt + X) / a at R_h; the normal one is
    0.2, so T_++ = 0.04 - gs[k]^2 (a throat if gs[k] > 0.2). k in `filler` puts a = 1e6 on that snapshot (a filler cell)."""
    r = np.linspace(0.0, 4.0, N)
    snap = np.zeros((4, 9, N))
    ok = np.zeros(4, dtype=np.int64)
    for k, g in enumerate(gs):
        if g is None:
            continue
        ok[k] = 1
        a = 1e6 if k in filler else 2.0
        snap[k, 1], snap[k, 2] = 0.1 * a, 0.1 * a
        snap[k, 4], snap[k, 5] = g * a / 2.0, g * a / 2.0
        snap[k, 6] = a
        snap[k, 8] = np.clip(r / 2.0, 0.0, 1.0)
    chi = np.zeros((2, N))
    if not finite:
        chi[0, 3] = float("nan")
    return dict(status=status, t=t, peak=peak, nsteps=1, central=np.array([[0, 0, 0, 0, 0, m_end, 0, 0.0]]),
                chi=chi, X=np.zeros((2, N)), Pt=np.zeros((2, N)), stats=np.zeros(8), snap_ok=ok, snap=snap,
                snap_t=np.array([1.0, 2.0, 3.0, 4.0]), r=r, n=n, cfg=dict(thr=omap.THR, epsG=-1.0))


K4_CASES = (
    # name, planted class, planted sub, kwargs of planted_res
    ("H three thresholds", "H", "", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.1, 0.1, 0.1])),
    ("W three thresholds", "W", "", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.5, 0.5, 0.5])),
    ("U + + -", "U", "", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.1, 0.1, 0.5])),
    ("U - - +", "U", "", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.5, 0.5, 0.1])),
    ("H status 2 two thresholds", "H", "", dict(status=2, t=2.0, peak=0.995, m_end=0.995, gs=[0.1, 0.1, 0.1, None])),
    ("H with a filler at 0.999", "H", "", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.1, 0.1, 0.5], filler=(3,))),
    ("F2 filler at 0.99", "F", "F2", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.1, 0.5, 0.5], filler=(2, 3))),
    ("F1 status 2 below 0.99", "F", "F1", dict(status=2, t=2.0, peak=0.97, m_end=0.97, gs=[0.1, 0.1, None, None])),
    ("F3 step cap", "F", "F3", dict(status=3, t=2.0, peak=0.5, m_end=0.5, gs=[0.1, None, None, None])),
    ("F4 non-finite", "F", "F4", dict(status=1, t=2.0, peak=1.0, m_end=1.0, gs=[0.1, 0.1, 0.1, 0.1], finite=False)),
    ("F5 status 0 with a 0.99 snapshot", "F", "F5", dict(status=0, t=7.0, peak=0.995, m_end=0.1, gs=[0.1, 0.1, 0.1, None])),
    ("F5 status 0 peak 0.995", "F", "F5", dict(status=0, t=7.0, peak=0.995, m_end=0.1, gs=[None] * 4)),
    ("F5 status 0 last max m 0.5", "F", "F5", dict(status=0, t=9.0, peak=0.6, m_end=0.5, gs=[0.1, None, None, None])),
    ("F5 t_end with peak > 0", "F", "F5", dict(status=0, t=15.0, peak=0.2, m_end=0.1, gs=[None] * 4)),
    ("D dispersal", "D", "", dict(status=0, t=9.36, peak=0.19, m_end=0.05, gs=[None] * 4)),
    ("D pure ghost to t_end", "D", "", dict(status=0, t=15.0, peak=0.0, m_end=0.0, gs=[None] * 4)),
)


def k4(o):
    mut = o.get("mutate", "none")
    ok, hit = True, 0
    for name, want, sub, kw in K4_CASES:
        rec = omap.record(planted_res(**kw), 0.3, 0.1, 0.0, "k4")
        c = omap.classify(rec, 15.0, mut)
        good = c["cls"] == want and (not sub or c["sub"] == sub)
        hit += not good
        ok &= say(good, f"K4 {name}", f"class {c['sub'] or c['cls']} want {sub or want} ({c['why']})")
    for k, g in ((1, 0.1), (2, 0.5)):
        h = omap.diag(planted_res(1, 2.0, 1.0, 1.0, [g if j == k else None for j in range(4)]), k)
        exp = 0.04 - g ** 2
        ok &= say(h is not None and abs(h["tpp"] - exp) <= TPP_PLANT and h["tpp"] * exp > 0, f"K4 T_++ of a planted snapshot g={g}",
                  f"{'-' if h is None else format(h['tpp'], '.6f')} expected {exp:.6f}")
    print(f"  {hit} of {len(K4_CASES)} planted classes missed under --mutate={mut}", flush=True)
    return ok


# --- K5 ---------------------------------------------------------------------------------------------------------------
def hc_records(recs, label):
    worst, n, bad = 0.0, 0, 0
    for r in recs:
        for h in r["hz"]:
            if omap.readable(h):
                n += 1
                worst = max(worst, abs(h["hc"]))
                bad += abs(h["hc"]) > HC_BOUND
    return say(n > 0 and bad == 0, f"K5 {label}", f"{n} readable snapshots, worst |hc| {worst:.2e} bound {HC_BOUND:.0e}, {bad} over")


def k5(o):
    mut = o.get("mutate", "none")
    dx = float(o.get("dx", 2e-3))
    recs = []
    for B, p in ((0.5, 0.559017), (1.0, 1.030776), (1.0, 1.280625), (2.0, 2.015564)):
        ev = omap.Evaluator(B, omap.make_cfg(dx, mutate=mut, rg=3.0, dg=1.0), None)
        recs.append(ev(p, "k5"))
    return hc_records(recs, f"collapsing boost-family runs dx={dx:g}")


def hc_files(paths):
    ok = True
    for path in paths:
        with open(path) as f:
            lines = [json.loads(x) for x in f if x.strip()]
        ok &= hc_records([r for r in lines[1:] if r.get("kind") == "eval"], os.path.basename(path))
    return ok


CHECKS = dict(k1=k1, k2=k2, k3=k3, k3map=k3map, k4=k4, k5=k5)


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in set(CHECKS) | {"hc", "all"}:
        print(__doc__)
        sys.exit(2)
    if sys.argv[1] == "hc":
        sys.exit(0 if hc_files([a for a in sys.argv[2:] if not a.startswith("--")]) else 1)
    o = omap.parse(sys.argv[2:])
    mut = o.get("mutate", "none")
    if mut not in admix.MUT and mut not in omap.CLS_MUTATIONS:
        raise SystemExit(f"unknown mutation {mut}")
    names = ["k4", "k1", "k5", "k2"] if sys.argv[1] == "all" else [sys.argv[1]]
    ok = True
    for nm in names:
        t0 = time.time()
        r = CHECKS[nm](o)
        print(f"{'ok' if r else 'FAILED'} {nm} ({time.time() - t0:.0f} s)", flush=True)
        ok &= bool(r)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
