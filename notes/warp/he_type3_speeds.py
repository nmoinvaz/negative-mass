#!/usr/bin/env python3
"""The number of Type III points of the tanh wall along the speed v (issue #137).

Runs #133's interval cover (he_type3_count.py, imported and not changed) at any speed v of Le's wall (sigma = 8, R_b = 1) and
Rodal's (sigma = 4, R_b = 5). Design, controls and pass rules: he_type3_speeds.md.

At a speed the proof has three parts, as in #133. (0, z_s] by `small_P_lemma`, with z_s the first of 1/4, 1/8, 1/16, 1/32 for
which it holds. [z_t, inf) by `tail_P_lemma` and `tail_Y_lemma`, with z_t the first of 40 * 2^m for which both hold. [z_s, z_t]
by H.cover of g = P / t^9 and of Yn, run on the pieces [z_s, 40], [40, 80], [80, 160], ... so that the depth limit of 64
bisections is reached at no piece, then H.newton_shrink and H.classify_cell on every root leaf. A speed is *certified* with the
count N when no leaf is unresolved, the leaves tile, every root cell has a unique root of g or Yn, every common root of E1 and
E2 on a cell has its whole box inside or outside 0 < w < 1, T is nonzero on the admissible boxes and the boxes are disjoint.
Otherwise it is *unresolved*, with the leaf or box where the proof stopped.

    he_type3_speeds.py --checks[=a,b] [--mutate=NAME]   the controls (planted families, lemmas, paper speeds, brackets)
    he_type3_speeds.py --speed=Le:1/2                   one speed, record printed
    he_type3_speeds.py --run=Le --grid=main --out=F     a grid, one JSON line per speed, resumable
    he_type3_speeds.py --bisect=Le --out=F              narrow each count change to a relative width (--rel=2e-5)
    he_type3_speeds.py --summary F1 F2 --text=T         the table and brackets
    he_type3_speeds.py --eqend                          the end of branch A at sigma and sigma + 1e-3 (the bracket control)
"""
import json
import os
import platform
import socket
import sys
import time
from datetime import datetime, timezone
from decimal import Decimal
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp
from mpmath import iv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import he_type3 as H3  # noqa: E402
import he_type3_count as H  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WALLS = {"Le": (8, 1), "Rodal": (4, 5)}
TABLE = {"Le": [0.990568, 1.023933, 1.094662], "Rodal": [4.714485, 5.071066, 5.103381]}
PAPER = {"Le": "1/2", "Rodal": "1"}
TURN = {"Le": "7.35585", "Rodal": "19.9373"}
ZS_LADDER = [Fr(1, 4), Fr(1, 8), Fr(1, 16), Fr(1, 32)]
ZT_BASE, ZT_MAXM, ZCHECK = 40, 60, 2000
DIAG = H.W_DIAG
MUTF = ""
GRIDS = {
    "Le": "0.002 0.003 0.005 0.0073 0.01 0.015 0.02 0.03 0.05 0.07 0.1 0.15 0.2 0.3 0.4 0.5 0.7 1 1.5 2 3 3.5 4.8 5.5 6 6.5 7 7.2 "
          "7.3 7.34 7.35 7.355 7.3558 7.356 7.358 7.36 7.37 7.4 7.5 7.7 8 9 10 12 15 20 30 50 70 100 150 200 300 500 1000".split(),
    "Rodal": "0.005 0.007 0.01 0.02 0.03 0.05 0.07 0.1 0.15 0.2 0.3 0.5 0.7 1 1.5 2 3 5 7 10 13 16 18 19 19.5 19.8 19.9 19.93 "
             "19.935 19.937 19.9374 19.938 19.94 19.95 20 20.5 21 22 25 30 40 50 70 100 150 200 300 500 700 1000".split(),
}
T0 = time.time()


def say(msg):
    print(msg, flush=True)


def set_mut(name):
    global MUTF
    if name in H.CONTROLS:
        H.set_mut(name)
    MUTF = name


def set_dps(d):
    iv.dps = d
    mp.mp.dps = max(60, d + 10)
    H._CF.clear()
    H._GP.clear()


def ns(x, n=30):
    return mp.nstr(mp.mpf(x), n)


def mpf_fr(x):
    return mp.mpf(x.numerator) / x.denominator


# ----------------------------------------------------------------------------------------------------------------------
# the cover and the classification, for a wall or a planted problem
# ----------------------------------------------------------------------------------------------------------------------
def piece_edges(zs, zt):
    es = [Fr(zs), Fr(ZT_BASE)]
    while es[-1] < zt:
        es.append(es[-1] * 2)
    return [mpf_fr(e) for e in es]


def cover_pieces(fun, edges):
    leaves, nev = [], 0
    for a, b in zip(edges[:-1], edges[1:]):
        lv, n = H.cover(fun, a, b)
        leaves += lv
        nev += n
    return leaves, nev


_COVC = {}


def cls_dps(base, zb):
    """The interval precision for classifying a root cell that ends at z = zb: the base precision, or more where E1 and E2
    (written with C e^-z and e^-2z) lose about z / ln 10 digits to cancellation."""
    if MUTF == "cls-fixed":
        return base
    return max(base, int(0.4343 * float(zb)) + 1 + base // 2 + 5)


def classify(pr, rebuild, ca, cb, diag):
    base = iv.dps
    d = cls_dps(base, cb)
    if rebuild is None or d == base:
        return H.classify_cell(pr, ca, cb, diag=diag)
    set_dps(d)
    try:
        return H.classify_cell(rebuild(), ca, cb, diag=diag)
    finally:
        set_dps(base)


def core(pr, g, yf, edges, diag=DIAG, cache=None, rebuild=None):
    """Cover g and yf over the pieces `edges`, shrink every root leaf and classify its common roots (`rebuild()` makes the
    problem again at the raised precision of a far cell). Returns a dict with status 'certified' (count and points) or
    'unresolved' (where, why)."""
    t0 = time.time()
    lo, hi = edges[0], edges[-1]
    out = dict(status="unresolved", count=None, why=None, points=[], outside=[], ncell=0)
    if cache is not None and cache in _COVC:
        lg, nevg, ly, nevy = _COVC[cache]
        lg, ly = list(lg), list(ly)
    else:
        lg, nevg = cover_pieces(g, edges)
        ly, nevy = cover_pieces(yf, edges)
        if cache is not None:
            _COVC[cache] = (list(lg), nevg, list(ly), nevy)
    t1 = t2 = time.time()
    if H.MUT == "cell-gap":
        xs = [n for n, lf in enumerate(lg) if lf[2] == "x"]
        del lg[xs[len(xs) // 2]]
    out.update(leaves=[len(lg), len(ly)], nev=[nevg, nevy], t_cover=round(t1 - t0, 1))
    for nm, lv in (("g", lg), ("y", ly)):
        if not H.tiles(lv, lo, hi):
            out["why"] = dict(kind="tiling", fn=nm)
            return out
        us = [lf for lf in lv if lf[2] == "u"]
        if us:
            out["why"] = dict(kind="leaf", fn=nm, a=ns(us[0][0], 40), b=ns(us[-1][1], 40), n=len(us),
                              nr=sum(1 for lf in lv if lf[2] == "r"))
            return out
    cells = []
    for nm, fun, lv in (("g", g, lg), ("y", yf, ly)):
        for a, b, kd in lv:
            if kd == "r":
                try:
                    ca, cb = H.newton_shrink(fun, a, b)
                except ValueError as ex:
                    out["why"] = dict(kind="newton", fn=nm, a=ns(a, 40), b=ns(b, 40), msg=str(ex))
                    return out
                cells.append((nm, ca, cb, a, b))
    if H.MUT == "skip-y":
        cells = [c_ for c_ in cells if c_[0] != "y"]
    cells.sort(key=lambda c_: c_[1])
    out["ncell"] = len(cells)
    out["cells"] = [(c_[0], c_[1], c_[2]) for c_ in cells]
    for c0, c1 in zip(cells[:-1], cells[1:]):
        if not c0[2] < c1[1]:
            out["why"] = dict(kind="overlap", a=ns(c0[1], 40), b=ns(c1[2], 40), fn="%s,%s" % (c0[0], c1[0]))
            return out
    t3 = time.time()
    for nm, ca, cb, la, lb in cells:
        res = classify(pr, rebuild, ca, cb, diag)
        if res["unresolved"] or not res["disjoint"]:
            bx = res["unresolved"][0] if res["unresolved"] else None
            out["why"] = dict(kind="box" if bx else "boxes", fn=nm, a=ns(ca, 40), b=ns(cb, 40), n=len(res["unresolved"]),
                              box=[ns(x, 25) for x in bx] if bx else None)
            return out
        for p_ in res["points"]:
            if p_["adm"]:
                out["points"].append(dict(fn=nm, box=p_["box"], T=p_["T"]))
            else:
                a, b, c_, d_ = p_["box"]
                out["outside"].append(dict(fn=nm, w=ns((c_ + d_) / 2, 12), T0=bool(p_["inw"] and not p_["tnz"])))
    out["t_classify"] = round(time.time() - t3, 1)
    out["points"].sort(key=lambda p_: p_["box"][0])
    out.update(status="certified", count=len(out["points"]), leaves_data=(lg, ly))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# the tanh form at any z, for the independent sign checks
# ----------------------------------------------------------------------------------------------------------------------
def dps_at(z):
    return int(100 + 0.5 * float(z))


def tanh_P(wl, z):
    d = dps_at(z)
    old = mp.mp.dps
    mp.mp.dps = d
    try:
        ph_, A_, B_ = H.tanh_values(wl, z, d)
        return sum(mp.mpf(p) / q * ph_ ** i * A_ ** j * B_ ** k for i, j, k, p, q in H.P_table())
    finally:
        mp.mp.dps = old


def tanh_y(wl, z):
    ph_, A_, B_ = H.tanh_values(wl, z, dps_at(z))
    return B_ - A_


def identity_err(wl, zs=("0.5", "3.3", "17.7")):
    worst = mp.mpf(0)
    for zv in zs:
        z = mp.mpf(zv)
        J = H.jets_real(H.ivpt(z), wl)
        ph_, A_, B_ = H.tanh_values(wl, z, 120)
        for nm, tv in (("phi", ph_), ("A", A_), ("B", B_)):
            iv_ = J[nm].v
            worst = max(worst, abs(H.mid(iv_) - tv) / abs(tv))
    return worst


# ----------------------------------------------------------------------------------------------------------------------
# a wall at a speed
# ----------------------------------------------------------------------------------------------------------------------
def make_wall(name, v, zs, zt):
    sig, Rb = WALLS[name]
    return H.Wall(name, sig, Rb, Fr(v), zs, zt, [], H.MUT == "sigma-1e-3")


def lemmas(name, v):
    """(wall with z_s and z_t set, message) or (None, why) when a lemma fails at every rung."""
    wl, msg = None, ""
    for zs in ZS_LADDER:
        wl = make_wall(name, v, zs, ZT_BASE)
        ok, msg = H.small_P_lemma(wl)
        if ok:
            break
    else:
        return None, "small lemma fails at z_s = 1/32: " + msg
    for m in range(1 if MUTF == "zt-fixed" else ZT_MAXM + 1):
        wl.zt = Fr(ZT_BASE) * 2 ** m
        okp, mp_ = H.tail_P_lemma(wl)
        oky, my_ = H.tail_Y_lemma(wl)
        if okp and oky:
            return wl, "z_s = %s, z_t = %s" % (wl.zs, wl.zt)
    return None, "no tail lemma up to z_t = 40 * 2^%d: %s; %s" % (ZT_MAXM, mp_, my_)


def certify(name, v, dps=50, tanh=True):
    """The record of one speed v (a Fraction or a decimal string) of a wall."""
    t0 = time.time()
    vf = Fr(v)
    set_dps(dps)
    rec = dict(wall=name, v=str(vf), v_dec=str(v), dps=dps, mut=H.MUT or MUTF, host=socket.gethostname().split(".")[0],
               when=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
    wl, msg = lemmas(name, vf)
    if wl is None:
        rec.update(status="unresolved", count=None, why=dict(kind="lemma", msg=msg), secs=round(time.time() - t0, 1))
        return rec
    rec.update(zs=str(wl.zs), zt=str(wl.zt))
    pr = H.real_prob(wl)
    c = core(pr, H.g_fun(wl), H.yn_fun(wl), piece_edges(wl.zs, wl.zt),
             rebuild=lambda: H.real_prob(make_wall(name, vf, wl.zs, wl.zt)))
    rec.update(status=c["status"], count=c["count"], why=c["why"], leaves=c["leaves"], nev=c["nev"], t_cover=c["t_cover"],
               t_classify=c.get("t_classify"), ncell=c["ncell"], outside=c["outside"])
    if c["status"] == "certified":
        pts = []
        for p_ in c["points"]:
            a, b, c_, d_ = p_["box"]
            rr = wl.r_iv(H.ivr(a, b))
            Tp = H.T_phys(wl, a, b, rr)
            pts.append(dict(fn=p_["fn"], r=[ns(rr.a, 25), ns(rr.b, 25)], z=[ns(a, 30), ns(b, 30)], w=[ns(c_, 20), ns(d_, 20)],
                            cos=ns(mp.sqrt(H.mid(H.ivr(c_, d_))), 15), T=ns(H.mid(Tp), 8), Tsign=1 if Tp.a > 0 else -1))
        rec["points"] = pts
    elif c["why"] and c["why"].get("a") is not None:
        rec["why"]["r"] = ns(mp.mpf(c["why"]["a"]) / (2 * wl.mps), 12)
    if tanh and c["status"] == "certified":
        lg, ly = c["leaves_data"]
        okg, nchg = tanh_agree(lg, H.g_fun(wl), lambda z: tanh_P(wl, z))
        oky, nchy = tanh_agree(ly, H.yn_fun(wl), lambda z: tanh_y(wl, z))
        cells = [(a, b) for nm, a, b in c["cells"] if nm == "g" and b <= ZCHECK]
        cy = [(a, b) for nm, a, b in c["cells"] if nm == "y" and b <= ZCHECK]
        okc = H.cells_are_sign_changes(cells, lambda z: tanh_P(wl, z)) and H.cells_are_sign_changes(cy, lambda z: tanh_y(wl, z))
        ide = identity_err(wl)
        rec["tanh"] = dict(ok=bool(okg and oky and okc and ide < mp.mpf(10) ** -35), agree_g=okg, agree_y=oky, cells=okc,
                           identity=ns(ide, 3), zcheck=ZCHECK)
        if not rec["tanh"]["ok"]:
            rec["status"] = "mismatch"
    rec["secs"] = round(time.time() - t0, 1)
    return rec


def tanh_agree(leaves, fun, tfun):
    lv = [lf for lf in leaves if lf[1] <= ZCHECK]
    return H.sign_agreement(lv, fun, tfun) if lv else (True, 0)


def log_line(rec):
    if rec["status"] == "certified":
        return "%s v=%s count %d, z_s %s z_t %s, leaves %s, %.0f s" % (rec["wall"], rec["v_dec"], rec["count"], rec["zs"], rec["zt"],
                                                                      rec["leaves"], rec["secs"])
    return "%s v=%s %s: %s, %.0f s" % (rec["wall"], rec["v_dec"], rec["status"].upper(), json.dumps(rec["why"]), rec["secs"])


# ----------------------------------------------------------------------------------------------------------------------
# the planted families
# ----------------------------------------------------------------------------------------------------------------------
_PF = {}


def planted_family(mu, lam, split=None):
    """E1 = (w - al)(w - al - 1), E2 = prod_j (w - al + kap_j) on the path (phi, A', B') = (z, z^2, z^3), as in #133's planted
    problem, with kap_0 = 2 ((z - 1/3)^2 - mu)(z - 3/2) and al = 5/6 - z/3 + lam. A double root of P at z = 1/3 when mu = 0
    (two admissible common roots w = al for mu > 0, none for mu < 0); the root z = 3/2 of kap_0 has w = 1/3 + lam, which
    leaves (0, 1) at lam = 2/3. `split` replaces the double root by the pair 1/3, 1/3 + split. Truth from sympy's real roots."""
    key = (mu, lam, split, H.MUT == "no-tail-large")
    if key in _PF:
        return _PF[key]
    z = sp.symbols("z")
    phs, As, Bs, ws = H3.ph, H3.Ap, H3.Bp, H3.w
    R = sp.Rational

    def aff(poly):
        c = sp.Poly(poly, z).all_coeffs()[::-1] + [0] * 4
        return c[0] + c[1] * phs + c[2] * As + c[3] * Bs

    if split is None:
        k0 = 2 * ((z - R(1, 3)) ** 2 - R(mu.numerator, mu.denominator)) * (z - R(3, 2))
    else:
        k0 = 2 * (z - R(1, 3)) * (z - R(1, 3) - R(split.numerator, split.denominator)) * (z - R(3, 2))
    kz = [k0, (z - R(5, 7)) * (z - R(11, 5)) * (z - R(13, 3)), z ** 3 + z + 1]
    alz = R(5, 6) - z / 3 + R(lam.numerator, lam.denominator)
    al = aff(alz)
    kap = [aff(k) for k in kz]
    E1 = sp.expand((ws - al) * (ws - al - 1))
    E2 = sp.expand(sp.prod([ws - al + k for k in kap]))
    Pfull = sp.Poly(sp.expand(sp.prod([k * (1 + k) for k in kz])), z)
    Pz = sp.Poly(sp.cancel(Pfull.as_expr() / (z - R(11, 5))), z)
    Tz = sp.expand((z - R(5, 7)) * (z + 7))

    def table(expr):
        co = sp.Poly(expr, ws).all_coeffs()[::-1]
        return [[(i, j, k, int(cf.p), int(cf.q)) for (i, j, k), cf in sp.Poly(c, phs, As, Bs).terms()] if c != 0 else [] for c in co]
    Ptab = [(n_, 0, 0, int(c_.p), int(c_.q)) for (n_,), c_ in sp.Poly(Pz, z).terms()]

    def polyv(expr, x):
        return mp.polyval([mp.mpf(int(c_.p)) / int(c_.q) for c_ in sp.Poly(expr, z).all_coeffs()], x)
    truth = []
    for rt in [r for r in sp.real_roots(Pfull) if r > 0]:
        old = mp.mp.dps
        mp.mp.dps = 60
        rv = mp.mpf(sp.N(rt, 60))
        wv = None
        for kk_ in [polyv(k, rv) for k in kz]:
            if abs(kk_) < mp.mpf(10) ** -25:
                wv = polyv(alz, rv)
            if abs(1 + kk_) < mp.mpf(10) ** -25:
                wv = polyv(alz, rv) + 1
        Tv = polyv(Tz, rv)
        truth.append(dict(z=rv, w=wv, adm=(wv is not None and 0 < wv < 1 and abs(Tv) > mp.mpf(10) ** -25)))
        mp.mp.dps = old
    cs = Pz.all_coeffs()
    n_ = len(cs) - 1

    def dominant(N):
        return sum(abs(c_) * sp.Integer(N) ** (n_ - m_) for m_, c_ in enumerate(cs[1:], start=1)) < abs(cs[0]) * sp.Integer(N) ** n_
    ZC = 1
    while not dominant(ZC):
        ZC *= 2
    lo_n, hi_n = ZC // 2 + 1 if ZC > 1 else 1, ZC
    while lo_n < hi_n:
        m_ = (lo_n + hi_n) // 2
        if dominant(m_):
            hi_n = m_
        else:
            lo_n = m_ + 1
    ZC = lo_n
    _PF[key] = dict(E=[table(E1), table(E2)], P=Ptab, truth=truth, ZC=int(ZC), tail_ok=H.MUT != "no-tail-large",
                    nroots=len(truth), nadm=sum(1 for t_ in truth if t_["adm"]))
    return _PF[key]


def run_planted(mu, lam, split=None):
    """Cover and classify a member of the family through `core`; returns (record, pd, agrees with the exact truth)."""
    set_dps(50)
    pd = planted_family(mu, lam, split)
    pr, g, yf = H.planted_prob(pd)
    c = core(pr, g, yf, [mp.mpf(0), mp.mpf(pd["ZC"])], cache=(mu, split))
    ok = False
    if c["status"] == "certified" and pd["tail_ok"]:
        want = sorted((t_["z"], t_["w"]) for t_ in pd["truth"] if t_["adm"])
        got = sorted((H.mid(H.ivr(p_["box"][0], p_["box"][1])), H.mid(H.ivr(p_["box"][2], p_["box"][3]))) for p_ in c["points"])
        ok = len(want) == len(got) and all(abs(a_[0] - b_[0]) < mp.mpf(10) ** -20 and abs(a_[1] - b_[1]) < mp.mpf(10) ** -20
                                           for a_, b_ in zip(want, got))
    return c, pd, ok


MERGE_MUS = [Fr(s, 10 ** e) for e in (2, 6, 10, 14) for s in (1, -1)]
CROSS_OFF = [Fr(s * 3, 100) for s in (1, -1)] + [Fr(s, 10 ** e) for e in (8, 14) for s in (1, -1)]


def check_merge():
    rows, ok = [], H.MUT != "no-tail-large"
    if not ok:
        rows.append("tail proof removed")
    counts = {}
    for mu in sorted(MERGE_MUS + [Fr(0)]):
        split = Fr(1, 10 ** 5) if (mu == 0 and MUTF == "family-nomerge") else None
        c, pd, agree = run_planted(mu, Fr(0), split)
        if mu == 0:
            w = c["why"]
            good = c["status"] == "unresolved" and w and w["kind"] == "leaf" and mp.mpf(w["a"]) <= mp.mpf(1) / 3 <= mp.mpf(w["b"])
            rows.append("mu = 0: %s%s" % (c["status"], (", leaf [%s, %s] holds 1/3" % (ns(w["a"], 12), ns(w["b"], 12))) if good else ""))
        else:
            good = c["status"] == "certified" and agree and c["count"] == pd["nadm"]
            counts[mu] = (c["count"], pd["nadm"])
            rows.append("mu = %s: count %s, exact %d" % (mu, c["count"], pd["nadm"]))
        ok = ok and good
    neg = {counts[m_][1] for m_ in counts if m_ < 0}
    pos = {counts[m_][1] for m_ in counts if m_ > 0}
    ok = ok and len(neg) == 1 and len(pos) == 1 and pos.pop() == neg.pop() + 2
    return ok, "; ".join(rows)


def check_cross():
    rows, ok = [], H.MUT != "no-tail-large"
    if not ok:
        rows.append("tail proof removed")
    cnt = {}
    for lo_ in sorted(CROSS_OFF + [Fr(0)]):
        lam = Fr(2, 3) + (Fr(1, 3 * 10 ** 6) if (lo_ == 0 and MUTF == "family-nocross") else lo_)
        c, pd, agree = run_planted(Fr(1, 100), lam)
        if lo_ == 0:
            w = c["why"]
            good = c["status"] == "unresolved" and w and w["kind"] == "box"
            rows.append("lam = 2/3: %s" % c["status"])
        else:
            good = c["status"] == "certified" and agree and c["count"] == pd["nadm"]
            cnt[lo_] = pd["nadm"]
            rows.append("lam = 2/3 %+.0e: count %s, exact %d" % (float(lo_), c["count"], pd["nadm"]))
        ok = ok and good
    below, above = {cnt[m_] for m_ in cnt if m_ < 0}, {cnt[m_] for m_ in cnt if m_ > 0}
    ok = ok and len(below) == 1 and len(above) == 1 and below.pop() == above.pop() + 1
    return ok, "; ".join(rows)


# ----------------------------------------------------------------------------------------------------------------------
# the checks on the walls
# ----------------------------------------------------------------------------------------------------------------------
LEMMA_SPEEDS = [("Le", "1/1000"), ("Le", "1/2"), ("Le", "10"), ("Le", "1000"), ("Rodal", "1/100"), ("Rodal", "1"), ("Rodal", "20"),
                ("Rodal", "1000")]


def check_lemmas():
    rows, ok = [], True
    for name, v in LEMMA_SPEEDS:
        set_dps(50)
        wl, msg = lemmas(name, Fr(v))
        ok = ok and wl is not None
        rows.append("%s v = %s: %s" % (name, v, msg))
    return ok, "; ".join(rows)


def paper_records():
    return {name: certify(name, PAPER[name]) for name in WALLS}


def check_paper(recs=None):
    import re
    recs = recs or paper_records()
    txt = open(os.path.join(HERE, "he_type3_output.txt")).read()
    line = next(ln for ln in txt.splitlines() if ln.startswith("[PASS] tanh_points"))
    vals = re.findall(r"r = ([0-9.]+) \(f = [0-9.]+, in mask: \w+\), cos\(theta\) = ([0-9.]+)", line)
    ok, rows = True, []
    for k, name in enumerate(WALLS):
        rec = recs[name]
        good = rec["status"] == "certified" and rec["count"] == 3
        worst = mp.mpf(0)
        if good:
            for p_, t_, (rv, cv) in zip(rec["points"], TABLE[name], vals[3 * k: 3 * k + 3]):
                rmid = (mp.mpf(p_["r"][0]) + mp.mpf(p_["r"][1])) / 2
                dr, dc = abs(rmid - mp.mpf(rv)), abs(mp.mpf(p_["cos"]) - mp.mpf(cv))
                worst = max(worst, dr, dc)
                good = good and abs(float(rmid) - t_) < 5e-7 and dr < mp.mpf(10) ** -11 and dc < mp.mpf(10) ** -11
            outs = sorted(float(o["w"]) for o in rec["outside"])
            want = sorted(H.EXPECT_OUT[name])
            good = good and len(outs) == len(want) and all(abs(a_ - b_) < 5e-4 * max(1, b_) for a_, b_ in zip(outs, want))
            good = good and rec["tanh"]["ok"]
        ok = ok and good
        rows.append("%s v = %s: %s, count %s, z_s %s z_t %s, radii and cos(theta) within %s of he_type3_output.txt, %.0f s" % (
            name, PAPER[name], rec["status"], rec["count"], rec.get("zs"), rec.get("zt"), ns(worst, 3), rec["secs"]))
    return ok, "; ".join(rows)


FAR = [("1/100", "511.7372032340272"), ("1/500", "2590.100796434194")]


def check_far():
    """Le's branch B at small v is a root of P at z about 5.2 / v. Classifying it needs about z / ln 10 more digits than the
    base precision. Targets frozen from the development runs: count 3, the far point at the stored z, T > 0, and P of the
    independent tanh form changing sign across that z."""
    ok, rows = True, []
    for v, zx in FAR:
        rec = certify("Le", v)
        good = rec["status"] == "certified" and rec["count"] == 3
        agree = None
        if good:
            far = [p_ for p_ in rec["points"] if p_["fn"] == "g" and abs(mp.mpf(p_["z"][0]) - mp.mpf(zx)) < mp.mpf(10) ** -9]
            good = len(far) == 1 and far[0]["Tsign"] == 1
            if good:
                wl, _ = lemmas("Le", Fr(v))
                z0 = mp.mpf(zx)
                agree = (_sgn(tanh_P(wl, z0 - mp.mpf(10) ** -8)) != _sgn(tanh_P(wl, z0 + mp.mpf(10) ** -8)))
                good = agree
        ok = ok and good
        rows.append("Le v = %s: %s, count %s, far point at z = %s, tanh-form sign change %s, %.0f s" % (
            v, rec["status"], rec["count"], zx if good else "not found", agree, rec["secs"]))
    return ok, "; ".join(rows)


def _sgn(x):
    return 1 if x > 0 else -1


def check_bracket(path):
    """The ends of each recorded bracket give the recorded counts."""
    br = json.load(open(path))
    ok, rows = True, []
    for name, bl in br.items():
        for b in bl:
            ends = []
            for key in ("lo", "hi"):
                rec = certify(name, b[key])
                ends.append(rec["count"] if rec["status"] == "certified" else rec["status"])
            good = ends == [b["n_lo"], b["n_hi"]]
            ok = ok and good
            rows.append("%s [%s, %s]: counts %s, recorded %s" % (name, b["lo"], b["hi"], ends, [b["n_lo"], b["n_hi"]]))
    return ok, "; ".join(rows)


CHECKS = ["planted-merge", "planted-cross", "lemmas", "paper", "far", "bracket"]
CONTROLS = {
    "sigma-1e-3": (["paper", "bracket"], "sigma + 1e-3 at both walls (C and the radii; v fixed)"),
    "drop-P-term": (["paper"], "the first term of P's table (total degree 18) is dropped everywhere"),
    "drop-P-term-low": (["lemmas", "paper"], "the last term of P's table (total degree 10) is dropped everywhere"),
    "no-tail-large": (["lemmas", "paper", "planted-merge", "planted-cross"], "the proof on [z_t, infinity) is removed"),
    "no-tail-small": (["lemmas", "paper"], "the proof on (0, z_s] is removed"),
    "zt-fixed": (["lemmas", "paper"], "z_t is fixed at 40 for every speed"),
    "cell-gap": (["paper", "planted-merge", "planted-cross"], "one leaf is removed from the tiling of g"),
    "eps-typo": (["paper"], "D = 1 + 2 C eps + eps^2 becomes 1 + C eps + eps^2 in the jets"),
    "w-range": (["paper", "planted-merge", "planted-cross"], "admissible w in (0, 1) becomes (-10^4, 10^4)"),
    "T-off": (["planted-merge", "planted-cross"], "the T != 0 condition is dropped from admissibility"),
    "krawczyk-nocorr": (["paper", "planted-merge", "planted-cross"], "the Krawczyk operator drops its (I - Y J)(X - m) term"),
    "skip-y": (["planted-merge", "planted-cross"], "the roots of the spurious factor y are not classified"),
    "family-nomerge": (["planted-merge"], "the double root of the merge family at mu = 0 becomes a close pair"),
    "family-nocross": (["planted-cross"], "the member of the crossing family at w = 1 moves to w = 1 + 3.3e-7"),
    "cls-fixed": (["far"], "root cells are classified at the base precision, whatever their z"),
}


def run_checks(names, brackets=None):
    failed = []
    for nm in names:
        t = time.time()
        if nm == "bracket" and not brackets:
            say("[SKIP] bracket: no --brackets file")
            continue
        try:
            if nm == "planted-merge":
                ok, msg = check_merge()
            elif nm == "planted-cross":
                ok, msg = check_cross()
            elif nm == "lemmas":
                ok, msg = check_lemmas()
            elif nm == "paper":
                ok, msg = check_paper()
            elif nm == "far":
                ok, msg = check_far()
            else:
                ok, msg = check_bracket(brackets)
        except Exception as ex:
            import traceback
            traceback.print_exc()
            ok, msg = False, "raised %r" % (ex,)
        say("[%s] %s: %s (%.0f s)" % ("PASS" if ok else "FAIL", nm, msg, time.time() - t))
        if not ok:
            failed.append(nm)
    return failed


# ----------------------------------------------------------------------------------------------------------------------
# grids, bisection, summary
# ----------------------------------------------------------------------------------------------------------------------
def read_records(paths):
    recs = []
    for p_ in paths:
        if os.path.exists(p_):
            recs += [json.loads(ln) for ln in open(p_) if ln.strip()]
    return recs


def append(path, rec):
    with open(path, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def run_grid(name, speeds, out, dps_list):
    done = {r_["v_dec"] for r_ in read_records([out]) if r_["wall"] == name and r_["status"] in ("certified", "unresolved")}
    for v in speeds:
        if v in done:
            continue
        rec = None
        for d in dps_list:
            rec = certify(name, v, d)
            if rec["status"] != "unresolved" or rec["why"]["kind"] in ("lemma", "tiling"):
                break
        append(out, rec)
        say(log_line(rec))
        if rec["status"] == "mismatch":
            say("the tanh form disagrees with the interval cover: stopping")
            raise SystemExit(3)


def short(x, digits=7):
    """The fraction x rounded to `digits` significant digits, as a decimal string."""
    d = Decimal(x.numerator) / Decimal(x.denominator)
    s = format(round(d, digits - d.adjusted() - 1), "f")
    return s.rstrip("0").rstrip(".") if "." in s else s


def brackets_of(recs, name):
    ok = sorted(((Fr(r_["v"]), r_["count"], r_["v_dec"]) for r_ in recs if r_["wall"] == name and r_["status"] == "certified"))
    seen, dedup = set(), []
    for t_ in ok:
        if t_[0] not in seen:
            seen.add(t_[0])
            dedup.append(t_)
    return [(a, b) for a, b in zip(dedup[:-1], dedup[1:]) if a[1] != b[1]]


def bisect(name, out, rel, dps_list):
    todo = brackets_of(read_records([out]), name)
    while todo:
        (vlo, nlo, slo), (vhi, nhi, shi) = todo.pop()
        if (vhi - vlo) / vlo <= Fr(rel):
            continue
        for frac in (Fr(1, 2), Fr(2, 5), Fr(3, 5), Fr(1, 4), Fr(3, 4)):
            vm = short(vlo + (vhi - vlo) * frac)
            if not vlo < Fr(vm) < vhi:
                continue
            rec = None
            for d in dps_list:
                rec = certify(name, vm, d)
                if rec["status"] != "unresolved" or rec["why"]["kind"] in ("lemma", "tiling"):
                    break
            rec["bisect"] = True
            append(out, rec)
            say(log_line(rec))
            if rec["status"] == "mismatch":
                raise SystemExit(3)
            if rec["status"] == "certified":
                n = rec["count"]
                lo_, hi_ = (vlo, nlo, slo), (vhi, nhi, shi)
                mid_ = (Fr(vm), n, vm)
                if n == nlo:
                    todo.append((mid_, hi_))
                elif n == nhi:
                    todo.append((lo_, mid_))
                else:
                    todo += [(lo_, mid_), (mid_, hi_)]
                break


def summary(paths, text_path, br_path):
    recs = read_records(paths)
    lines = []
    brs = {}
    for name in WALLS:
        rs = sorted((r_ for r_ in recs if r_["wall"] == name), key=lambda r_: Fr(r_["v"]))
        lines.append("%s (sigma = %d, R_b = %d, sigma R_b = %d): %d speeds, %d certified, %d unresolved" % (
            name, WALLS[name][0], WALLS[name][1], WALLS[name][0] * WALLS[name][1], len(rs),
            sum(1 for r_ in rs if r_["status"] == "certified"), sum(1 for r_ in rs if r_["status"] != "certified")))
        lines.append("")
        lines.append("| v | status | count | z_s | z_t | leaves g, y | seconds | stopped at |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for r_ in rs:
            w = r_.get("why")
            at = ""
            if w:
                at = "%s: %s" % (w["kind"], ("leaf z in [%s, %s] (r = %s), %s unresolved leaves of %s" % (
                    ns(w["a"], 10), ns(w["b"], 10), w.get("r", "?"), w.get("n"), w["fn"])) if w["kind"] == "leaf" else json.dumps(w))
            lines.append("| %s | %s | %s | %s | %s | %s | %.0f | %s |" % (
                r_["v_dec"], r_["status"], r_["count"] if r_["count"] is not None else "-", r_.get("zs", "-"), r_.get("zt", "-"),
                "%s, %s" % tuple(r_["leaves"]) if r_.get("leaves") else "-", r_["secs"], at))
        lines.append("")
        for (a, b) in brackets_of(recs, name):
            cmp_ = Fr(TURN[name])
            inside = a[0] <= cmp_ <= b[0]
            lines.append("bracket %s: count %d at v = %s, count %d at v = %s (width %s, relative %s); section 5's turning point %s %s" % (
                name, a[1], a[2], b[1], b[2], ns(mpf_fr(b[0] - a[0]), 4), ns(mpf_fr((b[0] - a[0]) / a[0]), 3), TURN[name],
                "lies inside" if inside else "lies OUTSIDE (distance %s)" % ns(min(abs(mpf_fr(cmp_ - a[0])), abs(mpf_fr(cmp_ - b[0]))), 3)))
            inb = [r_["v_dec"] for r_ in recs if r_["wall"] == name and r_["status"] != "certified" and a[0] < Fr(r_["v"]) < b[0]]
            if inb:
                lines.append("  unresolved speeds inside it: %s" % ", ".join(inb))
            brs.setdefault(name, []).append(dict(lo=a[2], hi=b[2], n_lo=a[1], n_hi=b[1]))
        lines.append("")
    with open(text_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    if br_path:
        json.dump(brs, open(br_path, "w"), indent=1)
    say("\n".join(lines))


def eqend():
    mp.mp.dps = 60
    for name, (sig, Rb) in WALLS.items():
        r0 = {"Le": 1.13, "Rodal": 5.3776}[name]
        r, v = H3.eq_end(mp.mpf(sig), mp.mpf(Rb), mp.mpf(r0))
        r2, v2 = H3.eq_end(mp.mpf(sig) + mp.mpf(1) / 1000, mp.mpf(Rb), r)
        say("%s: end of A at r = %s, v = %s; with sigma + 1e-3 r = %s, v = %s; dv = %s, relative %s" % (
            name, ns(r, 12), ns(v, 15), ns(r2, 12), ns(v2, 15), ns(v2 - v, 5), ns((v2 - v) / v, 5)))


def main():
    argv = sys.argv[1:]
    arg = lambda k, d="": next((x.split("=", 1)[1] for x in argv if x.startswith(k + "=")), d)  # noqa: E731
    say("he_type3_speeds.py: python %s, sympy %s, mpmath %s, host %s" % (platform.python_version(), sp.__version__, mp.__version__,
                                                                           socket.gethostname().split(".")[0]))
    mut = arg("--mutate")
    dps_list = [int(x) for x in arg("--dps", "50").split(",")]
    if mut:
        if mut not in CONTROLS:
            raise SystemExit("unknown control %s" % mut)
        set_mut(mut)
    if "--eqend" in argv:
        eqend()
        return
    if "--summary" in argv:
        files = [x for x in argv if not x.startswith("--")]
        summary(files, arg("--text", "he_type3_speeds_output.txt"), arg("--brackets"))
        return
    if arg("--speed"):
        name, v = arg("--speed").split(":")
        rec = certify(name, v, dps_list[0])
        say(json.dumps(rec, indent=1))
        say(log_line(rec))
        return
    if arg("--run"):
        name = arg("--run")
        run_grid(name, GRIDS[name] if arg("--grid", "main") == "main" else arg("--grid").split(","), arg("--out"), dps_list)
        return
    if arg("--bisect"):
        bisect(arg("--bisect"), arg("--out"), arg("--rel", "2e-5"), dps_list)
        return
    sel = arg("--checks")
    brackets = arg("--brackets")
    if mut:
        names = CONTROLS[mut][0]
        say("control %s: %s; targets %s" % (mut, CONTROLS[mut][1], names))
    else:
        names = sel.split(",") if sel else [n_ for n_ in CHECKS if n_ != "bracket" or brackets]
    failed = run_checks(names, brackets)
    if mut:
        ran = [t_ for t_ in names if t_ != "bracket" or brackets]
        silent = [t_ for t_ in ran if t_ not in failed]
        fired = len(silent) < len(ran)
        say("control %s: failed %s, targets %s, silent targets %s -> %s" % (mut, failed, names, silent or "none",
                                                                          "FIRED" if fired else "SILENT"))
        raise SystemExit(0 if fired else 1)
    say("checks failed: %s; wall %.0f s" % (failed or "none", time.time() - T0))
    raise SystemExit(1 if failed else 0)


if __name__ == "__main__":
    main()
