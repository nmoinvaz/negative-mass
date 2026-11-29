"""#437 stages 2 and 3: is the defect of RD6 at cutoff V >= 18 the grid's own cumulative end values in Phi(theta_V), or the tail treatment?
(README of negative-mass-raw/I437-mac, amendments A2 and A2b, written before this script's first run.)

  NS0..NS3  scan of the grid order N = 32, 40, 48, 56 over V = 14, 16, 18, 20, 24 (w 1/2, 140 digits, the smaller of Omega_7 = 0, 1/2)
  DPS       the floor at N 40 does not change from 140 to 200 digits
  IND0      independent end values g_ind of K2, K3, N2, N3, NL, MX, D4 against direct nested mp.quad (80 digits)
  IND0g     the grid's end integrals of a 3-panel grid against the same direct values (the generator definitions of Nodes8)
  INDA..C   E2 = Phi(theta_V) - FP_{pi/2} Phi with g_ind in place of the grid's end integrals (INDB: N 48 at 260 digits)
  QLAW      E2(lambda) with g = g_ind + lambda (g_grid - g_ind) is quadratic in lambda

    python omega7_g9_followups_437_s2.py [--mutate=NAME] [--part=all|scan|ind] [--chain-cache=PATH]

Run from notes/wormhole_largeD with the repository venv. Exit status 1 when a check fails. Imports stage 1 (omega7_g9_followups_437.py) and the modules of #379
unmodified. g_ind(theta_V) = g(pi/2) - int_{theta_V}^{pi/2}, with s = pi/2 - theta: lt = ln(2 sin s), C = Cl2(2s), D3 = Cl3(2s) + 3 zeta(3)/4,
Lambda(y) = int_0^y ln(2 sin) = -Cl2(2y)/2; no node value and no cum_left enters it. The symbols Jn2, Jn3, Jnl, Jmx of the parameter ring take the values of
the end values of N2, N3, NL, MX (the convention of Nodes8 with jn = None, where the constant is the grid's end integral), in E2_grid, E2_ind and QLAW alike.
A mutation of the scan group runs with --part=scan, of the ind group with --part=ind, unless --part is given."""
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_followups_437 as s1  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import omega7_g9_red as red  # noqa: E402

SCAN_GROUP, IND_GROUP = ("n_low", "dps_low", "w_one"), ("ind_k3", "tail_skip", "ind_nl", "ind_hi", "grid_jmx")
MUTATIONS = SCAN_GROUP + IND_GROUP
MUTATE = None
PART = None
RESULTS = []
CACHE = {}
DPS, DPS_HI, DPS_HI2, DPS_IND0 = 140, 200, 260, 80
N_LIST = (32, 40, 48, 56)
V_NS = (14, 16, 18, 20, 24)
NS0_EXPECT = {14: 30.5, 16: 41.5, 18: 28.4, 20: 11.7, 24: 0.0}
V_IND = ((40, 18, DPS_HI), (40, 20, DPS_HI), (48, 18, DPS_HI2))
CG = ("K2", "K3", "N2", "N3", "NL", "MX", "D4")                 # the cumulative generators; the rest of the end values are closed forms
JSYM = {"N2": "Jn2", "N3": "Jn3", "NL": "Jnl", "MX": "Jmx"}
V_IND0 = mp.mpf("1.5")


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def L(s):
    return mp.log(2 * mp.sin(s))                               # lt at theta = pi/2 - s


def cc(s):
    return mp.clsin(2, 2 * s)                                  # C at theta = pi/2 - s


def d3(s):
    return mp.clcos(3, 2 * s) + 3 * mp.zeta(3) / 4             # D3 at theta = pi/2 - s


def lam(y):
    return -mp.clsin(2, 2 * y) / 2                             # int_0^y ln(2 sin s) ds


def consts_pi2():
    """g(pi/2) of the cumulative generators at the current precision: single integrals by mp.quad, N2, N3, MX at the closed forms of #438"""
    h = mp.pi / 2
    c0, c3 = mast.constants_zero(mp.mp.dps)
    k3e = mp.quad(lambda s: L(s) ** 3, [0, h / 2, h])
    if MUTATE == "ind_k3":
        k3e = k3e + mp.mpf(10) ** -40
    elif MUTATE == "ind_hi" and mp.mp.dps == DPS_HI2:
        k3e = k3e + mp.mpf(10) ** -60
    return {"K2": mp.quad(lambda s: L(s) ** 2, [0, h / 2, h]), "K3": k3e,
            "N2": mp.pi**4 / 240 - c0, "N3": -c3 - mp.pi**2 * mp.zeta(3) / 16 + 105 * mp.zeta(5) / 128,
            "NL": -mp.quad(lambda s: L(s) ** 2 * cc(s), [0, h / 2, h]) / 2,
            "MX": -49 * mp.pi**5 / 1440, "D4": 2 * mp.quad(d3, [0, h / 2, h])}


def g_ind(x, ce):
    """the generators at theta = pi/2 - x from their values at pi/2 and the tails over (0, x) in s"""
    if MUTATE == "tail_skip":
        return dict(ce)
    q = mp.quad
    lx = lam(x)
    t = {"K2": q(lambda s: L(s) ** 2, [0, x]), "K3": q(lambda s: L(s) ** 3, [0, x]), "D4": q(lambda s: 2 * d3(s), [0, x]),
         "MX": q(lambda s: 2 * cc(s) ** 2 - L(s) ** 4, [0, x]),
         "N2": x * ce["K2"] - q(lambda y: (x - y) * L(y) ** 2, [0, x]), "N3": x * ce["K3"] - q(lambda y: (x - y) * L(y) ** 3, [0, x]),
         "NL": (0 if MUTATE == "ind_nl" else ce["K2"] * lx) - q(lambda y: L(y) ** 2 * (lx - lam(y)), [0, x])}
    return {g: ce[g] - t[g] for g in CG}


def direct(theta):
    """the same generators at theta by nested mp.quad of the defining integrals (nothing shared with g_ind but the closed forms of C, D3)"""
    q = mp.quad
    lt = lambda t: mp.log(2 * mp.cos(t))  # noqa: E731
    cf = lambda t: mp.clsin(2, mp.pi - 2 * t)  # noqa: E731
    d3f = lambda t: mp.clcos(3, mp.pi - 2 * t) + 3 * mp.zeta(3) / 4  # noqa: E731
    k2 = lambda t: q(lambda r: lt(r) ** 2, [0, t])  # noqa: E731
    k3 = lambda t: q(lambda r: lt(r) ** 3, [0, t])  # noqa: E731
    return {"K2": k2(theta), "K3": k3(theta), "N2": q(k2, [0, theta]), "N3": q(k3, [0, theta]), "NL": q(lambda t: lt(t) * k2(t), [0, theta]),
            "MX": q(lambda t: 2 * cf(t) ** 2 - lt(t) ** 4, [0, theta]), "D4": q(lambda t: 2 * d3f(t), [0, theta])}


def grid_point(bc, N, V, dps):
    """RD6 (smaller of Omega_7 = 0, 1/2), diff and u_V at Omega_7 = 0, the largest end-integral error at V 24, and the grid objects, at the given precision"""
    mp.mp.dps = dps
    B = nm.PanelK(N, mp.mpf(1) if MUTATE == "w_one" else mp.mpf(1) / 2, V)
    nd = nm.Nodes8(B)
    uV = mp.sqrt(mp.expm1((mp.mpf(B.P) * B.w) ** 2))
    digs, diff0 = [], None
    for o7 in (mp.mpf(0), mp.mpf(1) / 2):
        s1.setw7(nd, o7)
        q1 = nd.integral(nd.valuesX(bc.I))
        q2 = nd.integral(nd.valuesX(bc.If)) + nd.pr_value(bc.Bsum)
        digs.append(float(nm.digits(q1, q2)))
        if o7 == 0:
            diff0 = q1 - q2
    s1.setw7(nd, mp.mpf(0))
    ends = None
    if V == 24:
        c0, c3 = mast.constants_zero(dps)
        closed = {"Jmx": -49 * mp.pi**5 / 1440, "Jn2": mp.pi**4 / 240 - c0, "Jn3": -c3 - mp.pi**2 * mp.zeta(3) / 16 + 105 * mp.zeta(5) / 128}
        ends = max(abs(getattr(nd, k) - closed[k]) for k in closed)
    return {"rd6": min(digs), "diff": diff0, "uV": uV, "dv": diff0 / uV, "B": B, "nd": nd, "ends": ends}


def pt(bc, N, V, dps, keep=False):
    """cached grid_point; the grid objects are kept only when asked (or at precisions above DPS)"""
    key = (N, V, dps, MUTATE if MUTATE == "w_one" else None)
    if key not in CACHE:
        t1 = time.time()
        r = grid_point(bc, N, V, dps)
        print(f"  N {N} V {V} at {dps} digits: RD6 {r['rd6']:.2f}, diff/u_V {mp.nstr(r['dv'], 4)} ({time.time() - t1:.0f} s)", flush=True)
        if not (keep or dps > DPS):
            r.pop("B"), r.pop("nd")
        CACHE[key] = r
    return CACHE[key]


def e2(nd, ev, fp2, Phi, jv=None):
    """Phi(theta_V) - FP_{pi/2} Phi with the end values ev; the symbols Jn2, Jn3, Jnl, Jmx take the values jv (default: those of ev)"""
    jv = ev if jv is None else jv
    pv0 = nd.params()
    pv = dict(pv0)
    for g, sym in JSYM.items():
        pv[sym] = jv[g]
    nd.pvals = pv
    try:
        return s1.value_end(nd, ev, Phi) - nd.pr_value(fp2)
    finally:
        nd.pvals = pv0


def scan_part(bc):
    low = MUTATE == "n_low"
    R = {}
    for N in N_LIST:
        for V in V_NS:
            R[(N, V)] = pt(bc, 40 if (low and N in (48, 56)) else N, V, DPS)
    mp.mp.dps = DPS
    ok = all(abs(R[(40, V)]["rd6"] - NS0_EXPECT[V]) <= 0.15 for V in NS0_EXPECT)
    report("NS0", ok, "RD6 at N 40: " + ", ".join(f"V {V}: {R[(40, V)]['rd6']:.1f} (#379 {NS0_EXPECT[V]})" for V in NS0_EXPECT) + "; bar 0.15")
    parts, ok = [], True
    for V in (18, 20, 24):
        for a, b in ((32, 40), (40, 48), (48, 56)):
            ra = abs(R[(b, V)]["dv"]) / abs(R[(a, V)]["dv"])
            ok = ok and ra <= mp.mpf(10) ** -6
            parts.append(f"V {V} N {a}->{b}: {mp.nstr(ra, 3)}")
    report("NS1", ok, "ratio of |diff/u_V| for N -> N + 8: " + "; ".join(parts) + " (bar 1e-6 each)")
    need = ((48, 18), (56, 18), (56, 20))
    report("NS2", all(R[k]["rd6"] >= 30 for k in need), "RD6 " + ", ".join(f"N {n} V {v}: {R[(n, v)]['rd6']:.2f}" for n, v in need) + " (bar 30); "
           + f"for reference N 40 V 18: {R[(40, 18)]['rd6']:.2f}")
    report("NS3", all(abs(R[(48, V)]["rd6"] - R[(56, V)]["rd6"]) <= 0.15 for V in (14, 16)),
           "RD6 N 48 / N 56: " + ", ".join(f"V {V}: {R[(48, V)]['rd6']:.2f} / {R[(56, V)]['rd6']:.2f}" for V in (14, 16)) + " (bar 0.15)")
    for N in (40, 48, 56):
        r = R[(N, 24)]
        print(f"  INFO V 24, N {N}: max end error {mp.nstr(r['ends'], 3)}, |diff/u_V| over its square {mp.nstr(abs(r['dv']) / r['ends'] ** 2, 3)}")
    lo = 80 if MUTATE == "dps_low" else DPS_HI
    rels = {}
    for V in (18, 20):
        a, b = R[(40, V)]["dv"], pt(bc, 40, V, lo)["dv"]
        rels[V] = abs(a - b) / abs(a)
    report("DPS", all(v <= mp.mpf(10) ** -3 for v in rels.values()), f"diff/u_V at N 40, {DPS} against {lo} digits: relative differences "
           + ", ".join(f"V {V}: {mp.nstr(v, 3)}" for V, v in rels.items()) + " (bar 1e-3)")
    return R


def ind_part(bc, Phi, fp2):
    t1 = time.time()
    mp.mp.dps = DPS_IND0
    cs = mp.exp(-V_IND0**2 / 2)
    th0, x0 = mp.acos(cs), mp.asin(cs)
    gi, gd = g_ind(x0, consts_pi2()), direct(th0)
    dg = {g: -mp.log10(abs(gi[g] - gd[g]) / abs(gd[g])) if gi[g] != gd[g] else mp.mpf(DPS_IND0) for g in CG}
    report("IND0", all(d >= 50 for d in dg.values()), f"digits of g_ind against nested mp.quad at v = {V_IND0}: " + ", ".join(f"{g} {mp.nstr(dg[g], 4)}" for g in CG)
           + f" (bar 50; {time.time() - t1:.0f} s)")
    B = nm.PanelK(40, mp.mpf(1) / 2, V_IND0)
    nd = nm.Nodes8(B)
    if MUTATE == "grid_jmx":
        nd.Jmx = nd.Jmx * (1 + mp.mpf(10) ** -12)
    ev = s1.end_values(B, nd)
    dg = {g: -mp.log10(abs(ev[g] - gd[g]) / abs(gd[g])) if ev[g] != gd[g] else mp.mpf(DPS_IND0) for g in CG}
    report("IND0g", all(d >= 25 for d in dg.values()), f"digits of the end integrals of the 3-panel grid (N 40) against nested mp.quad at v = {V_IND0}: "
           + ", ".join(f"{g} {mp.nstr(dg[g], 4)}" for g in CG) + " (bar 25)")

    E, ces, gind = {}, {}, {}
    for N, V, dps in V_IND:
        t1 = time.time()
        r = pt(bc, N, V, dps, keep=True)
        mp.mp.dps = dps
        B, nd = r["B"], r["nd"]
        if dps not in ces:
            ces[dps] = consts_pi2()
        if (V, dps) not in gind:
            cs = mp.exp(-(mp.mpf(B.P) * B.w) ** 2 / 2)
            gind[(V, dps)] = g_ind(mp.asin(cs), ces[dps])
        evg = s1.end_values(B, nd)
        evi = dict(evg)
        evi.update(gind[(V, dps)])
        row = {lmb: e2(nd, {**evi, **{g: evi[g] + lmb * (evg[g] - evi[g]) for g in CG}}, fp2, Phi) for lmb in (0, mp.mpf(1) / 2, 1, 2)}
        E[(N, V)] = row
        mism = e2(nd, evi, fp2, Phi, jv=evg)
        only = {}
        for g in CG:
            ev1 = dict(evi)
            ev1[g] = evg[g]
            only[g] = e2(nd, ev1, fp2, Phi)
        print(f"  N {N} V {V} at {dps} digits: diff {mp.nstr(r['diff'], 5)}, E2_grid {mp.nstr(row[1], 5)}, E2_ind {mp.nstr(row[0], 5)}, E1 = diff - E2_grid "
              f"{mp.nstr(r['diff'] - row[1], 5)} ({time.time() - t1:.0f} s)", flush=True)
        print("    INFO end errors g_grid - g_ind: " + ", ".join(f"{g} {mp.nstr(evg[g] - evi[g], 3)}" for g in CG), flush=True)
        print("    INFO E2 with only g at its grid value (J symbols follow): " + ", ".join(f"{g} {mp.nstr(only[g], 3)}" for g in CG), flush=True)
        print(f"    INFO E2 with g_ind end values and the grid's J symbols: {mp.nstr(mism, 5)}", flush=True)
    mp.mp.dps = DPS_HI
    ra = {V: abs(E[(40, V)][0]) / abs(E[(40, V)][1]) for V in (18, 20)}
    report("INDA", all(v <= mp.mpf(10) ** -6 for v in ra.values()), "|E2_ind|/|E2_grid| at N 40: " + ", ".join(f"V {V}: {mp.nstr(v, 3)}" for V, v in ra.items()) + " (bar 1e-6)")
    rb = abs(E[(40, 18)][0] - E[(48, 18)][0]) / abs(E[(48, 18)][0])
    report("INDB", rb <= mp.mpf(10) ** -6, f"E2_ind at V 18: N 40 at {DPS_HI} digits {mp.nstr(E[(40, 18)][0], 8)}, N 48 at {DPS_HI2} digits {mp.nstr(E[(48, 18)][0], 8)}: "
           f"relative difference {mp.nstr(rb, 3)} (bar 1e-6)")
    ref = pt(bc, 56, 18, DPS)["diff"]
    mp.mp.dps = DPS_HI
    rc = abs(E[(40, 18)][0] - ref) / abs(ref)
    report("INDC", rc <= mp.mpf(10) ** -3, f"E2_ind at V 18 {mp.nstr(E[(40, 18)][0], 8)} against diff(N 56, V 18) {mp.nstr(ref, 8)}: relative difference {mp.nstr(rc, 3)} (bar 1e-3)")
    qs = {V: (E[(40, V)][mp.mpf(1) / 2] / E[(40, V)][1], E[(40, V)][2] / E[(40, V)][1]) for V in (18, 20)}
    okq = all(abs(a / mp.mpf("0.25") - 1) <= mp.mpf(10) ** -3 and abs(b / 4 - 1) <= mp.mpf(10) ** -3 for a, b in qs.values())
    report("QLAW", okq, "E2(1/2)/E2(1), E2(2)/E2(1) at N 40: " + ", ".join(f"V {V}: {mp.nstr(a, 6)}, {mp.nstr(b, 6)}" for V, (a, b) in qs.items())
           + " (bar 1/4 and 4 within 1e-3)")


def main():
    global MUTATE, PART
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--part="):
            PART = a.split("=", 1)[1]
            assert PART in ("all", "scan", "ind")
        elif a.startswith("--chain-cache="):
            red.CACHE = a.split("=", 1)[1]
    if PART is None:
        PART = "scan" if MUTATE in SCAN_GROUP else ("ind" if MUTATE in IND_GROUP else "all")
    D.MUTATE = None
    red.D = D
    mast.D = D
    t0 = time.time()
    bc = red.BC()
    mp.mp.dps = DPS
    Phi = s1.sigma_F(list(bc.R.steps))
    fp2, _ = s1.fp_phi(Phi, bc.kit, "pi2")
    print(f"control: {MUTATE}; part: {PART}; chain ready ({time.time() - t0:.0f} s)", flush=True)
    if PART in ("all", "scan"):
        scan_part(bc)
    if PART in ("all", "ind"):
        ind_part(bc, Phi, fp2)
    bads = [c for c, ok_ in RESULTS if not ok_]
    print(f"\n{len(RESULTS)} checks, {len(bads)} failed{': ' + ', '.join(bads) if bads else ''} ({time.time() - t0:.0f} s)")
    return 1 if bads else 0


if __name__ == "__main__":
    sys.exit(main())
