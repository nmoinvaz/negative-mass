"""#474: a planted case for RD6's end-integral cause (#437's first clause), and RD6 at N 40, V 18 with the independent end values in the production quadrature.

The production RD6 of omega7_g9_red.check_rd6 is digits(q1, q2) with q1 = quad(I), q2 = quad(I_final) + Sigma B, the smaller of Omega_7 = 0 and 1/2.
#437: diff = q1 - q2 = E1 + E2, E2 = Phi(theta_V; the grid's end integrals) - FP_{pi/2} Phi, E1 = the quadrature error of the exact derivative d Phi.

The plant ("planted shift"). The node values of the cumulative generators K2, K3, D4, MX, N2, N3, NL of the production grid are shifted by constants, the
derivative relations kept exact (K2~ = K2 + e_K2, N2~ = N2 + e_K2 theta + e_N2, NL~ = NL + e_K2 C/2 + e_NL, ...), so that I - I_final = d Phi~ holds
pointwise on the shifted nodes and their values at theta_V are
    g_mu = g_grid + mu (g_ind - g_grid),   g_ind of #437 (single mp.quad over (0, pi/2 - theta_V), closed forms of #438),
mu = 0 the production grid, mu = 1 the independent end values, mu = -1 the grid's end error reversed and doubled.
  observed   q1 - q2 of the production code on the shifted nodes (quad(I), quad(I_final), Sigma B, nothing else);
  predicted  E2(g_mu) = Phi(theta_V; g_mu) - FP_{pi/2} Phi by the algebra of the 190 recorded integrations by parts, from the end values and the ring alone:
             no node value of I, no quadrature of I.
The symbols Jn2, Jn3, Jnl, Jmx take the values of N2, N3, NL, MX at theta_V ("end", the convention of Nodes8 with jn = None and of #437's E2) or the
closed values at pi/2 ("star").
A constant shift from theta = 0 puts the non-integrable term c/theta^2 into the shifted integrand (Phi~ - Phi = -c/theta near 0, the ui powers of Phi), whose
quadrature over the first panel is the artifact A = c sum_j W_j / theta_j^2, linear in mu and independent of V (PA1, PA2). The real grid has no such term.

    python omega7_g9_followups_474.py [--mutate=NAME] [--part=all|plant|prod] [--vs=14,16,...] [--chain-cache=PATH]

Run from notes/wormhole_largeD with the repository venv. Exit status 1 when a check fails. Imports omega7_g9_followups_437 (s1), omega7_g9_followups_437_s2 (s2)
and the modules of #379 unmodified."""
import copy
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_followups_437 as s1  # noqa: E402
import omega7_g9_followups_437_s2 as s2  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import omega7_g9_red as red  # noqa: E402

PLANT_GROUP = ("n_low", "pert_mu", "shift_k2_sign", "drop_k2_shift", "no_shift", "pert_off")
PROD_GROUP = ("ind_k3", "dps_low")
MUTATIONS = PLANT_GROUP + PROD_GROUP
MUTATE = None
RESULTS = []
CG = s2.CG
JS = ("N2", "N3", "NL", "MX")
N_PAN, W_PAN = 40, mp.mpf(1) / 2
V_ALL = (14, 16, 18, 20, 22, 24)
DPS_V = {14: 140, 16: 140, 18: 140, 20: 140, 22: 300, 24: 300}
SCAN_BASE = {14: 30.47, 16: 41.53, 18: 28.40, 20: 11.72, 22: 0.0, 24: 0.0}      # N 40 rows of #437's output (V 22: 0.0 read in #474's development)
MUS = {14: (0, "1/2", 1, 2, -1), 16: (0, "1/2", 1, 2, -1), 18: (0, "1/2", 1, 2, -1), 20: (0, "1/2", 1, -1), 22: (0, "1/2", 1, -1), 24: (0, "1/2", 1, -1)}
BAR_RD6 = 0.1                      # the issue: within 0.1 digit
BAR_PROD = 40.0                    # the issue: E2_ind >= 40 digits
FLOOR_FACTOR = 100                 # a cell is above the plant's start artifact when |predicted diff| >= 100 |mu| A
CTX, CE, OBS = {}, {}, {}


def mpm(s):
    if isinstance(s, str):
        a, b = s.split("/")
        return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(s)


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def dps_of(V):
    return 100 if MUTATE == "dps_low" else DPS_V[V]


def context(V):
    """the grid at N 40, w 1/2, the end values of its cumulative generators, and the independent ones (g_ind of #437), at the precision of the cell"""
    if V in CTX:
        return CTX[V]
    dps = dps_of(V)
    mp.mp.dps = dps
    t1 = time.time()
    B = nm.PanelK(32 if MUTATE == "n_low" else N_PAN, W_PAN, V)
    nd = nm.Nodes8(B)
    ev = s1.end_values(B, nd)
    if dps not in CE:
        CE[dps] = s2.consts_pi2()
    cs = mp.exp(-(mp.mpf(B.P) * B.w) ** 2 / 2)
    gi = s2.g_ind(mp.asin(cs), CE[dps])
    CTX[V] = {"V": V, "dps": dps, "B": B, "nd": nd, "ev": ev, "gi": gi, "ce": CE[dps]}
    print(f"  V {V}: grid and independent end values at {dps} digits ({time.time() - t1:.0f} s)", flush=True)
    return CTX[V]


def target(c, mu, drop_k2=False):
    """the end values g_mu = g_grid + mu (g_ind - g_grid) of the cumulative generators (K2 kept at the grid's value when drop_k2)"""
    t = dict(c["ev"])
    for g in CG:
        t[g] = c["ev"][g] + mu * (c["gi"][g] - c["ev"][g])
    if drop_k2:
        t["K2"] = c["ev"]["K2"]
    return t


def obs_target(c, mu):
    """the end values the observed nodes are shifted to: target(mu), except under the plant mutations"""
    if MUTATE == "no_shift":
        return dict(c["ev"])
    if MUTATE == "pert_mu":
        return target(c, mu * mp.mpf("1.25"))
    t = target(c, mu, drop_k2=(MUTATE == "drop_k2_shift"))
    if MUTATE == "shift_k2_sign":
        t["K2"] = c["ev"]["K2"] - mu * (c["gi"]["K2"] - c["ev"]["K2"])
    return t


def shifts(c, evt):
    """the constant offsets of the node values (K2, K3, D4, MX; N2, N3, NL by the derivative relations) that give the end values evt at theta_V"""
    ev, th, Cv = c["ev"], c["ev"]["th"], c["ev"]["C"]
    e = {g: evt[g] - ev[g] for g in ("K2", "K3", "D4", "MX")}
    e["N2"] = evt["N2"] - ev["N2"] - e["K2"] * th
    e["N3"] = evt["N3"] - ev["N3"] - e["K3"] * th
    e["NL"] = evt["NL"] - ev["NL"] - e["K2"] * Cv / 2
    return e


def shifted(nd, e, jv):
    """a copy of the nodes with the generators shifted by e, the symbols Jn2, Jn3, Jnl, Jmx at jv"""
    s = copy.copy(nd)
    g = dict(nd.gen)
    th, C = g["th"], g["C"]
    eK2, eK3 = e["K2"], e["K3"]
    g["K2"] = [x + eK2 for x in g["K2"]]
    g["K3"] = [x + eK3 for x in g["K3"]]
    g["D4"] = [x + e["D4"] for x in g["D4"]]
    g["MX"] = [x + e["MX"] for x in g["MX"]]
    g["N2"] = [x + eK2 * t + e["N2"] for x, t in zip(g["N2"], th)]
    g["N3"] = [x + eK3 * t + e["N3"] for x, t in zip(g["N3"], th)]
    g["NL"] = [x + eK2 * c / 2 + e["NL"] for x, c in zip(g["NL"], C)]
    s.gen = g
    s.pw = {}
    s.pvals = None
    s.Jn2, s.Jn3, s.Jnl, s.Jmx = (jv[k] for k in JS)
    return s


def jvals(c, evt, jmode):
    return {k: (evt[k] if jmode == "end" else c["ce"][k]) for k in JS}


def observe(c, bc, mu, jmode):
    """the production RD6 (smaller of Omega_7 = 0, 1/2), q1 - q2 and q2 at Omega_7 = 0, 1/2, on the nodes shifted to g_mu; the code of check_rd6, nothing else"""
    key = (c["V"], str(mu), jmode, MUTATE)
    if key in OBS:
        return OBS[key]
    mp.mp.dps = c["dps"]
    m = mpm(mu)
    if m == 0:
        nds = c["nd"]
    else:
        evt = obs_target(c, m)
        nds = shifted(c["nd"], shifts(c, evt), jvals(c, evt, jmode))
    digs, dif, q2s = [], [], []
    for o7 in (mp.mpf(0), mp.mpf(1) / 2):
        s1.setw7(nds, o7)
        q1 = nds.integral(nds.valuesX(bc.I))
        q2 = nds.integral(nds.valuesX(bc.If)) + nds.pr_value(bc.Bsum)
        digs.append(float(nm.digits(q1, q2)))
        dif.append(q1 - q2)
        q2s.append(q2)
    s1.setw7(nds, mp.mpf(0))
    OBS[key] = {"rd6": min(digs), "digs": digs, "diff": dif[0], "diffs": dif, "q2s": q2s, "q1": q2s[0] + dif[0]}
    return OBS[key]


def predict(c, q2s, evt, jmode, fp2, Phi):
    """E2(evt) by algebra, and the RD6 it implies with the observed q2 (smaller of Omega_7 = 0, 1/2)"""
    mp.mp.dps = c["dps"]
    jv = jvals(c, evt, jmode)
    nd = c["nd"]
    digs, dif = [], []
    for o7, q2 in zip((mp.mpf(0), mp.mpf(1) / 2), q2s):
        s1.setw7(nd, o7)
        d = s2.e2(nd, evt, fp2, Phi, jv=jv)
        digs.append(float(nm.digits(q2 + d, q2)))
        dif.append(d)
    s1.setw7(nd, mp.mpf(0))
    return {"rd6": min(digs), "diff": dif[0]}


def artifact(c, Phi):
    """A at mu = 1: c sum_j W_j / theta_j^2 with c = -theta_0 (Phi~ - Phi)(theta_0), the first node of the grid"""
    if "A1" in c:
        return c["A1"]
    mp.mp.dps = c["dps"]
    nd = c["nd"]
    evt = target(c, mp.mpf(1))
    nds = shifted(nd, shifts(c, evt), jvals(c, evt, "end"))
    s1.setw7(nd, mp.mpf(0))
    s1.setw7(nds, mp.mpf(0))
    th, W = nd.gen["th"], nd.Wf
    d0 = nds.valuesX(Phi)[0] - nd.valuesX(Phi)[0]
    cc = -d0 * th[0]
    S = mp.fsum(w / t ** 2 for w, t in zip(W, th))
    c["A1"] = cc * S
    c["A1c"] = cc
    return c["A1"]


def lg(a, b):
    """log10 |a / b|, 99 when either is zero"""
    return float(mp.log10(abs(a / b))) if a != 0 and b != 0 else 99.0


def cell_ok(ob, pr):
    return abs(ob["rd6"] - pr["rd6"]) <= BAR_RD6 and abs(lg(ob["diff"], pr["diff"])) <= BAR_RD6


def plant_part(bc, Phi, fp2, vs):
    print("\n== plant: observed (production quadrature on the shifted nodes) against predicted (algebra), N 40, J end ==", flush=True)
    cells = {}
    for V in vs:
        c = context(V)
        A1 = artifact(c, Phi)
        print(f"  V {V}: artifact A(mu = 1) = {mp.nstr(A1, 6)} (c = {mp.nstr(c['A1c'], 6)})", flush=True)
        for mu in MUS[V]:
            t1 = time.time()
            m = mpm(mu)
            ob = observe(c, bc, mu, "end")
            pr = predict(c, ob["q2s"], target(c, m), "end", fp2, Phi)
            off = MUTATE == "pert_off"
            pp = predict(c, ob["q2s"], target(c, m * (1 if off else mp.mpf("1.25"))), "end", fp2, Phi)
            pk = predict(c, ob["q2s"], target(c, m, drop_k2=not off), "end", fp2, Phi)
            floor = m != 0 and abs(pr["diff"]) < FLOOR_FACTOR * abs(m) * abs(A1)
            cells[(V, mu)] = {"ob": ob, "pr": pr, "pp": pp, "pk": pk, "floor": floor, "m": m}
            print(f"  V {V} mu {str(mu):>4}{' (floor)' if floor else ''}: RD6 observed {ob['rd6']:8.2f} predicted {pr['rd6']:8.2f}; q1 - q2 observed {mp.nstr(ob['diff'], 6)} "
                  f"predicted {mp.nstr(pr['diff'], 6)}, log10 ratio {lg(ob['diff'], pr['diff']):.4f}; perturbed: mu*1.25 {lg(ob['diff'], pp['diff']):.3f}, "
                  f"K2 dropped {lg(ob['diff'], pk['diff']):.3f} ({time.time() - t1:.0f} s)", flush=True)
    base = {V: cells[(V, 0)]["ob"]["rd6"] for V in vs}
    report("PL0", all(abs(base[V] - SCAN_BASE[V]) <= BAR_RD6 for V in vs),
           "production RD6 at N 40: " + ", ".join(f"V {V}: {base[V]:.2f} (recorded {SCAN_BASE[V]})" for V in vs) + f"; bar {BAR_RD6}")
    ok = all(cell_ok(cells[(V, 0)]["ob"], cells[(V, 0)]["pr"]) for V in vs)
    report("PL1", ok, "plant at mu = 0, observed / predicted RD6: "
           + ", ".join(f"V {V}: {cells[(V, 0)]['ob']['rd6']:.2f} / {cells[(V, 0)]['pr']['rd6']:.2f} (log10 diff ratio {lg(cells[(V, 0)]['ob']['diff'], cells[(V, 0)]['pr']['diff']):+.4f})" for V in vs)
           + f"; bar {BAR_RD6} digit on both")
    tested = [(k, v) for k, v in cells.items() if k[1] != 0 and not v["floor"]]
    bad = [k for k, v in tested if not cell_ok(v["ob"], v["pr"])]
    nfloor = sum(1 for k, v in cells.items() if v["floor"])
    report("PL2", tested != [] and not bad, f"{len(tested)} cells with mu != 0 above the floor ({nfloor} floor cells left out); out of bar: {bad if bad else 'none'}; "
           f"bar {BAR_RD6} digit on RD6 and on log10 of the diff ratio")
    sens = [(k, v) for k, v in tested if k[0] >= 16]
    dev = {kind: [(k, round(abs(lg(v["ob"]["diff"], v[kind]["diff"])), 3)) for k, v in sens] for kind in ("pp", "pk")}
    out = {kind: [x for x in dev[kind] if x[1] > BAR_RD6] for kind in dev}
    report("PL3", sens != [] and all(out[kind] for kind in out), f"{len(sens)} cells V >= 16, mu != 0, above the floor; a perturbed predictor (mu*1.25 'pp', K2 at the grid value 'pk') "
           f"fails the PL2 bar when some cell is out of it; cells out of the bar: pp {len(out['pp'])}, pk {len(out['pk'])}; |log10 diff ratio| per cell: pp {dev['pp']}, pk {dev['pk']}")
    rat, okq = [], True
    for V in (18, 20):
        if V in vs:
            d0 = cells[(V, 0)]["ob"]["diff"]
            for mu in MUS[V]:
                m = mpm(mu)
                if m not in (0, 1):
                    r = cells[(V, mu)]["ob"]["diff"] / d0 / (1 - m) ** 2
                    rat.append(f"V {V} mu {mu}: {mp.nstr(r, 8)}")
                    okq = okq and abs(r - 1) <= mp.mpf(10) ** -3
    report("PL4", okq and rat != [], "observed diff(mu) / [diff(0) (1 - mu)^2]: " + "; ".join(rat) + "; bar 1e-3")
    fl = [(V, cells[(V, 1)]) for V in vs if V >= 18 and (V, 1) in cells]
    if fl:
        rr = [(V, (v["ob"]["diff"] - v["pr"]["diff"]) / context(V)["A1"]) for V, v in fl]
        report("PA1", all(abs(r - 1) <= 0.01 for V, r in rr), "(observed - predicted) / A at mu = 1: " + ", ".join(f"V {V}: {mp.nstr(r, 6)}" for V, r in rr) + "; bar 0.01 (A from the first node)")
        ob0 = fl[0][1]["ob"]["diff"]
        sp = [(V, v["ob"]["diff"] / ob0) for V, v in fl[1:]]
        if sp:
            report("PA2", all(abs(s - 1) <= 1e-3 for V, s in sp), "observed diff at mu = 1 relative to V " + str(fl[0][0]) + ": "
                   + ", ".join(f"V {V}: {mp.nstr(s, 8)}" for V, s in sp) + "; bar 1e-3")
        else:
            print("INFO    PA2 needs two V >= 18; not evaluated", flush=True)
    return cells


def prod_part(bc, Phi, fp2):
    print("\n== production: RD6 at N 40, V 18 ==", flush=True)
    c = context(18)
    mp.mp.dps = c["dps"]
    b = observe(c, bc, 0, "end")
    report("PR0", abs(b["rd6"] - SCAN_BASE[18]) <= 0.15, f"production RD6 with the grid's end values: {b['rd6']:.2f} (#437 28.40; bar 0.15)")
    o_e = observe(c, bc, 1, "end")
    o_s = observe(c, bc, 1, "star")
    p_e = predict(c, o_e["q2s"], target(c, mp.mpf(1)), "end", fp2, Phi)
    p_s = predict(c, o_s["q2s"], target(c, mp.mpf(1)), "star", fp2, Phi)
    report("PR1", o_e["rd6"] >= BAR_PROD, f"RD6 on the nodes shifted to the independent end values, J at theta_V: {o_e['rd6']:.2f} (bar {BAR_PROD:.0f}); q1 - q2 = {mp.nstr(o_e['diff'], 6)}")
    report("PR1b", o_s["rd6"] >= BAR_PROD, f"same with J at the pi/2 values: {o_s['rd6']:.2f} (bar {BAR_PROD:.0f}); q1 - q2 = {mp.nstr(o_s['diff'], 6)}")
    report("PR2", p_e["rd6"] >= BAR_PROD and p_s["rd6"] >= BAR_PROD,
           f"RD6 from E2 at the independent end values by algebra: J theta_V {p_e['rd6']:.2f} (E2 {mp.nstr(p_e['diff'], 6)}), J pi/2 {p_s['rd6']:.2f} (E2 {mp.nstr(p_s['diff'], 6)}); bar {BAR_PROD:.0f}")
    print(f"INFO    observed minus algebraic RD6 at the independent end values: {o_e['rd6'] - p_e['rd6']:+.2f} digits; the plant's start artifact A = {mp.nstr(artifact(c, Phi), 6)}", flush=True)


def main():
    global MUTATE
    part, vs = None, V_ALL
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--part="):
            part = a.split("=", 1)[1]
            assert part in ("all", "plant", "prod")
        elif a.startswith("--vs="):
            vs = tuple(int(x) for x in a.split("=", 1)[1].split(","))
            assert all(v in V_ALL for v in vs)
        elif a.startswith("--chain-cache="):
            red.CACHE = a.split("=", 1)[1]
    if part is None:
        part = "all"
    s2.MUTATE = MUTATE if MUTATE == "ind_k3" else None
    D.MUTATE = None
    red.D = D
    mast.D = D
    t0 = time.time()
    bc = red.BC()
    mp.mp.dps = 140
    Phi = s1.sigma_F(list(bc.R.steps))
    fp2, _ = s1.fp_phi(Phi, bc.kit, "pi2")
    print(f"control: {MUTATE}; part: {part}; V list: {vs}; chain ready ({time.time() - t0:.0f} s)", flush=True)
    if part in ("all", "plant"):
        plant_part(bc, Phi, fp2, vs)
    if part in ("all", "prod"):
        prod_part(bc, Phi, fp2)
    bads = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bads)} failed{': ' + ', '.join(bads) if bads else ''} ({time.time() - t0:.0f} s)")
    return 1 if bads else 0


if __name__ == "__main__":
    sys.exit(main())
