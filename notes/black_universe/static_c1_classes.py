#!/usr/bin/env python3
"""#248's classes A0, A1R, A1L and G through the Kruskal solver at c = -10, -3, -0.5, -0.1, -0.01 with the anchor rho_h + 1 (#338).

Imports static_c1_all.py (#310: members, KChartRc, the anchor, C0, T7), which imports static_c1_members.py (#301: T7, T8, the classes); neither is edited.
Added here: the controls (T8 at #301's members with #301's chart against its printed values), the node-range chart check CN, the per-quantity ids of the issue's three
quantities, the node cache, the mutations. The design (criteria, grids, declared mutations) is the first section of static_c1_classes.md.

    static_c1_classes.py check [--stage=control,chart,plant,classes] [--members=-10,-3,..] [--cmembers=-1.5,-0.3,schw] [--cache=DIR] [--keep-going] [--mutate=NAME]
                                exit 0 all pass, 1 a check failed, 2 stopped after a failing stage
    static_c1_classes.py mutations DIR PREFIX      fired sets of the logs DIR/PREFIX<name>.log against the declared ones
    static_c1_classes.py declare DIR PREFIX        prints the fired sets of the logs (to declare after a development run)
    static_c1_classes.py table FILE                markdown rows of the class table from an output file

Python: ~/venv/bin/python, one thread, NUMBA_CACHE_DIR outside the worktree.
"""
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only / --members themselves
import static_c1_all as sca  # noqa: E402
sys.argv = [sys.argv[0]] + ARGS
scm, hs, fs = sca.scm, sca.hs, sca.fs
lin = hs.lin


def opt(name):
    return next((a.split("=", 1)[1] for a in ARGS if a.startswith(f"--{name}=")), None)


MUT = opt("mutate")
STAGE = opt("stage")
MEMBERS = (opt("members") or "").split(",") if opt("members") else None
CMEMBERS = (opt("cmembers") or "").split(",") if opt("cmembers") else None
CACHE = opt("cache")
KEEP = "--keep-going" in ARGS
FIVE = list(sca.FIVE)
CTL = ["-1.5", "-0.3", "schw"]
CLASSES = ("A0", "A1R", "A1L", "G")
BAR = 1e-6
KNOWN_SCM = ("rs_one", "kappa_off", "th_noF", "th_nophi", "th_asign", "dm_noT", "jump_off", "xform_p", "xform_q", "mode_khat", "mode_dF0")
KNOWN_OWN = ("s_shift", "row_nors", "chart_clip", "anchor1", "cf_nudge", "ctl_ref", "plant_ref")
KNOWN = KNOWN_SCM + KNOWN_OWN
assert MUT is None or MUT in KNOWN, MUT
if MUT in KNOWN_SCM:
    scm.MUT = MUT
LIVE_ONLY = MUT in ("chart_clip", "anchor1")            # the march itself changes: no cache
ORIG_SOLVER_CHART = scm.solver_chart
SRC301 = os.path.join(HERE, "static_c1_members_output.txt")
MD301 = os.path.join(HERE, "static_c1_members.md")
SRC310 = os.path.join(HERE, "static_c1_all_output.txt")

LAST = {}


def _check(cid, text, ok, detail=""):
    LAST[(cid, sca._CUR["tag"])] = detail
    sca.check(cid, text, ok, detail)


scm.check = _check


def chk(cid, tag, ok, detail):
    sca._CUR["tag"] = tag
    try:
        sca.check(cid, "", ok, detail)
    finally:
        sca._CUR["tag"] = None


def sci(x):
    return f"{x:.2e}"


# ----------------------------------------------------------------------------------------------------------------------
# the node cache: the readings of a march use the horizon column and a few nodes around the slice points
# ----------------------------------------------------------------------------------------------------------------------
NODE_S = tuple(sorted(set(scm.S_LIST + scm.S_CUTS + scm.S_CUTL)))


class _Plane:
    def __init__(self, parent, q):
        self.p, self.q = parent, q

    def __getitem__(self, ji):
        return self.p.pts[(self.q,) + tuple(int(v) for v in ji)]


class SparseU:
    """The indexing of the full array that kruskal_readings and slice_vals use: U[0, :, ih], U[q, j, i], U[q][j, i]."""

    def __init__(self, nv, ih, col, pts):
        self.shape = (3, nv, None)
        self.ih, self.col, self.pts = ih, col, pts

    def __getitem__(self, k):
        if isinstance(k, (int, np.integer)):
            return _Plane(self, int(k))
        q, j, i = k
        if isinstance(j, slice):
            assert q == 0 and i == self.ih
            return self.col
        if i == self.ih and q == 0 and (0, int(j), int(i)) not in self.pts:
            return self.col[int(j)]
        return self.pts[(int(q), int(j), int(i))]


def extract(U, h, ih):
    pts = {}
    for s in NODE_S:
        j = int(round((s - scm.V0R) / h))
        i = int(round((-s - scm.U0R) / h))
        for k in range(-2, 3):
            for q in range(3):
                pts[(q, j + k, i - k)] = float(U[q, j + k, i - k])
    return SparseU(U.shape[1], ih, np.array(U[0, :, ih], dtype=float), pts)


def save_nodes(path, su):
    keys = np.array(list(su.pts.keys()), dtype=np.int64)
    vals = np.array(list(su.pts.values()), dtype=float)
    np.savez_compressed(path, keys=keys, vals=vals, col=su.col, nv=su.shape[1], ih=su.ih)


def load_nodes(path):
    z = np.load(path)
    pts = {tuple(int(x) for x in k): float(v) for k, v in zip(z["keys"], z["vals"])}
    return SparseU(int(z["nv"]), int(z["ih"]), z["col"], pts)


def flat(rd):
    out = [rd["c1fit"], rd["c2fit"], rd["res"], rd["c1S"]]
    out += [rd["theta"][s] for s in scm.S_LIST]
    for sc in scm.S_CUTS + scm.S_CUTL:
        out += [rd["cut"][sc]["dM"], rd["cut"][sc]["th_before"], rd["cut"][sc]["kth_after"]]
    return out


def cache_path(m, name, h):
    kind = "stock" if sca._CUR.get("stock") else "rc"
    return os.path.join(CACHE, f"{kind}_{m.tag}_{name}_{h}.npz".replace("=", ""))


def class_run(m, name, h):
    """scm.class_run with the readings made from the node cache when it exists (one march per (member, class, h) in a run of record, none in a mutation run)."""
    key = (m.tag, name, h)
    if key in scm._RUNS:
        return scm._RUNS[key]
    path = cache_path(m, name, h) if (CACHE and not (LIVE_ONLY and not sca._CUR.get("stock"))) else None
    if path and os.path.exists(path):
        su = load_nodes(path)
        rd = scm.kruskal_readings(m, su, h, su.ih)
    else:
        st = hs.KSetup(m.c if m.kind == "ellis" else -1.0, h, *scm.RECT, hs.CLASSES[name], kc=scm.solver_chart(m))
        U = st.run()
        su = extract(U, h, st.ih)
        rd = scm.kruskal_readings(m, U, h, st.ih)
        if path:
            save_nodes(path, su)
        del U
    if MUT == "s_shift":
        jS = int(round(-scm.V0R / h))
        rd["c1S"] = float(su.col[jS + 1])
    scm._RUNS[key] = rd
    return rd


scm.class_run = class_run


# ----------------------------------------------------------------------------------------------------------------------
# charts
# ----------------------------------------------------------------------------------------------------------------------
def use_stock(tag):
    """#301's chart: anchor rho = 1, hs.kchart for the solver, fs.Bg for the slice code."""
    scm.solver_chart = ORIG_SOLVER_CHART
    sca._CUR["stock"] = True
    return scm.member(tag)


def use_rc(tag, rho_c=None):
    """#310's chart KChartRc, anchor rho_h + 1 (rho_c = 1 for the mutation anchor1)."""
    sca._CUR["stock"] = False
    m = sca.mem(tag)
    scm.solver_chart = lambda m_: scm.bg_of(m_).kc
    if MUT == "anchor1":
        if m.rh >= 1.0:
            return None
        rho_c = 1.0
    bg = sca.set_chart(m, rho_c)
    if MUT == "chart_clip":
        P = lin
        for par in (bg.par, bg.kc.par):
            n = int((bg.rho_c - par[P.P_RLO]) / par[P.P_DR]) + 1
            par[P.P_NT] = float(n)
        bg.kc.rho_hi = float(bg.par[P.P_RLO] + bg.par[P.P_DR] * (bg.par[P.P_NT] - 1))
    return m


# ----------------------------------------------------------------------------------------------------------------------
# T8 rows (the formulas of scm.check_T8, one class)
# ----------------------------------------------------------------------------------------------------------------------
def row(m, name):
    sm = scm.class_summary(m, name)
    c1 = sm["c1"]
    scale = max(abs(c1), 1e-5)
    rsx = 1.0 if MUT == "row_nors" else m.rS
    kr = scm.kap_c(m) * scm.rs_c(m) * c1
    e_th = max(abs(sm["theta"][s] + rsx * c1) for s in scm.S_LIST) / (rsx * scale)
    e_S = abs(sm["c1S"] - c1) / scale
    e_m = max(abs(v - kr) for v in sm["dM"].values()) / (scm.kap_c(m) * scm.rs_c(m) * scale)
    return dict(c1=c1, kr=kr, c2=sm["c2"], th=e_th, S=e_S, M=e_m, scale=scale)


def run_t8(tag, m):
    """T8[c] of #301 as it stands, and the per-class ids of the issue's three quantities."""
    sca.run_scm(scm.check_T8, tag)
    t8_ok = [ok for cid, ok in sca.RESULTS if cid == f"T8[{tag}]"][-1]
    allok = True
    rows = {}
    for name in CLASSES:
        if m.kind == "schw" and name == "G":
            continue
        r = row(m, name)
        rows[name] = r
        tg = f"{tag} {name}"
        print(f"ROW {tag} {name} c1 {r['c1']:.7e} kr_S_c1 {r['kr']:.7e} c2 {r['c2']:.4e} th {r['th']:.3e} S {r['S']:.3e} M {r['M']:.3e}", flush=True)
        for key, lab, what in (("th", "T8th", "max |Theta_gen + r_S c1|/(r_S scale)"), ("S", "T8S", "|dr(S) - c1|/scale"), ("M", "T8M", "max |dM cut - kappa r_S c1|/(kappa r_S scale)")):
            ok = r[key] <= BAR
            allok = allok and ok
            chk(lab, tg, ok, f"{what} {r[key]:.2e} (bar 1e-6; c1 {r['c1']:.7e}, scale {r['scale']:.1e}, kappa r_S c1 {r['kr']:.7e})")
    chk("T8agree", tag, allok == t8_ok, f"driver rows {'pass' if allok else 'fail'}, T8[{tag}] of #301 {'pass' if t8_ok else 'fail'}")
    return rows


# ----------------------------------------------------------------------------------------------------------------------
# stage control: T8 at #301's members, #301's chart, against its printed values
# ----------------------------------------------------------------------------------------------------------------------
def parse_301():
    txt = open(SRC301).read()
    line = next(l for l in txt.splitlines() if re.match(r"\[(pass|FAIL)\] T8:", l))
    pr = {}
    for key, lab in (("-1.5", r"c=-1\.5"), ("-0.3", r"c=-0\.3"), ("schw", "Schwarzschild")):
        for name in CLASSES:
            mm = re.search(lab + " " + name + r": c1 (\S+), kappa r_S c1 (\S+), Theta (\S+), dr\(S\) (\S+), dM cuts ([0-9.e+-]+)", line)
            if mm:
                pr[(key, name)] = dict(c1=mm.group(1), kr=mm.group(2), th=mm.group(3), S=mm.group(4), M=mm.group(5))
    for l in open(MD301):
        if not l.startswith("| c = ") and not l.startswith("| Schwarzschild"):
            continue
        cells = [c.strip().replace("−", "-") for c in l.strip().strip("|").split("|")]
        if len(cells) < 8 or cells[1] not in ("A0", "A1R", "A1L"):
            continue
        key = "schw" if cells[0].startswith("Schw") else cells[0].replace("c = ", "")
        if (key, cells[1]) in pr:
            pr[(key, cells[1])]["c2"] = cells[7]
    return pr


def half_unit(s):
    mant, exp = s.lower().split("e")
    nd = len(mant.replace("-", "").replace(".", "").lstrip("0")) if "." in mant else len(mant.replace("-", ""))
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 0.5 * 10.0 ** (int(exp) - dec)


def stage_control():
    pr = parse_301()
    for tag in (CMEMBERS or CTL):
        m = use_stock(tag)
        t1 = time.time()
        rows = run_t8(tag, m)
        bad = []
        for name, r in rows.items():
            p = pr.get((tag, name))
            if p is None:
                bad.append(f"{name}: no printed value")
                continue
            ref_scale = (1.0 + 1e-6) if MUT == "ctl_ref" else 1.0
            if name == "G":
                for k in ("c1", "kr"):
                    if abs(r[k] - float(p[k]) * ref_scale) > 0.02 * abs(float(p[k])):
                        bad.append(f"{name} {k} {r[k]:.7e} vs {p[k]}")
                continue
            for k in ("c1", "kr"):
                if abs(r[k] - float(p[k]) * ref_scale) > half_unit(p[k]) * 1.0001:
                    bad.append(f"{name} {k} {r[k]:.7e} vs {p[k]}")
            c2p = p.get("c2")
            if c2p is not None:
                if abs(float(c2p)) >= 1e-6:
                    if abs(r["c2"] - float(c2p)) > half_unit(c2p) * 1.0001:
                        bad.append(f"{name} c2 {r['c2']:.4e} vs {c2p}")
                elif abs(r["c2"]) > 1e-9:
                    bad.append(f"{name} c2 {r['c2']:.2e} vs {c2p}")
            for k in ("th", "S", "M"):
                pv = float(p[k])
                if pv >= 1e-8:
                    if abs(r[k] - pv) > 2 * half_unit(p[k]) * 1.0001:
                        bad.append(f"{name} {k} {r[k]:.2e} vs {p[k]}")
                elif r[k] > max(10 * pv, 1e-9):
                    bad.append(f"{name} {k} {r[k]:.2e} vs {p[k]} (roundoff-level)")
        chk("K8", tag, not bad, ("; ".join(bad) if bad else "c1, kappa r_S c1, c2 and the three deviations equal #301's printed values to its printed digits") + f"  [{time.time() - t1:.0f} s]")


# ----------------------------------------------------------------------------------------------------------------------
# stage chart: C0 of #310 and CN (the nodes of the classes, inside the table, Pi < 0 included)
# ----------------------------------------------------------------------------------------------------------------------
NODE_PI = (-0.18, -0.1, -0.01, 0.003, 0.01, 0.1, 0.5, 1.0, 2.0, 3.61, 6.0)


def rho_ref_signed(tag, rho_c, Pis, start):
    import mpmath as mp
    mp.mp.dps = 60
    m = sca.mem(tag)
    c = mp.mpf(m.c)
    K = -2 * c / mp.pi
    A = lambda r: 1 + c * (r * r + 1) + K * (r + (r * r + 1) * mp.atan(r))
    Ap = lambda r: 2 * c * r + 2 * K * (1 + r * mp.atan(r))
    rh = mp.findroot(A, (mp.mpf(m.rh) - mp.mpf("0.01"), mp.mpf(m.rh) + mp.mpf("0.01")), solver="illinois", tol=mp.mpf(10) ** -55)
    kap = Ap(rh) / 2
    rc = mp.mpf(rho_c)
    a_k = mp.taylor(A, rh, 24)                           # g = 2 kappa/A - 1/(r - rho_h) is regular at rho_h: -S2/S1 with A = delta S1, S1 = sum a_k delta^(k-1), S2 = sum_{k>=2} a_k delta^(k-2)
    a_k[0] = mp.mpf(0)

    def g(r):
        d = r - rh
        if abs(d) < mp.mpf("1e-3"):
            S1 = sum(a_k[k] * d ** (k - 1) for k in range(1, len(a_k)))
            S2 = sum(a_k[k] * d ** (k - 2) for k in range(2, len(a_k)))
            return -S2 / S1
        return 2 * kap / A(r) - 1 / d

    def pts(a, b):
        out = [a]
        if (a - rh) * (b - rh) < 0:
            out.append(rh)
        out.append(b)
        fine = []
        for x, y in zip(out[:-1], out[1:]):
            n = max(1, int(abs(y - x) / 4) + 1)
            fine += [x + (y - x) * k / n for k in range(n)]
        return fine + [b]

    Pi_of = lambda r: (r - rh) / (rc - rh) * mp.exp(mp.quad(g, pts(rc, r)))
    out = []
    for Pt, r0 in zip(Pis, start):
        r = mp.mpf(r0)
        for _ in range(40):
            P = Pi_of(r)
            dr = (P - Pt) / (P * 2 * kap / A(r))
            r -= dr
            if abs(dr) <= mp.mpf(10) ** -28 * abs(r - rh):
                break
        out.append((r, rh))
    return out


def check_CN(tag, bg):
    m = sca.mem(tag)
    par, tab = bg.par, bg.tab
    got = [float(hs.jetsK(1.0, -Pi, par, tab, 0.0)[0]) for Pi in NODE_PI]
    ref = rho_ref_signed(tag, bg.rho_c, NODE_PI, got)
    errs = [abs(g_ - float(r)) / abs(float(r) - float(rh)) for g_, (r, rh) in zip(got, ref)]
    lo = float(par[lin.P_RLO])
    hi = float(par[lin.P_RLO] + par[lin.P_DR] * (par[lin.P_NT] - 1))
    r_min, r_max = float(ref[0][0]), float(ref[-1][0])
    inside = (r_min - lo >= 0.5) and (hi - r_max >= 0.5)
    w = max(errs)
    chk("CN", tag, inside and w <= sca.TOL_CHART,
        f"table [{lo:.3f}, {hi:.3f}]; rho(Pi = -0.18) {r_min:.4f}, rho(Pi = 6) {r_max:.4f}, margins {r_min - lo:.2f} and {hi - r_max:.2f} (bar >= 0.5); "
        f"max |rho - ref|/|rho - rho_h| {w:.1e} at Pi = {NODE_PI[int(np.argmax(errs))]:g} (bar 1e-9), rho_h {float(ref[0][1]):.6f}")


def stage_chart():
    for tag in (MEMBERS or FIVE):
        m = use_rc(tag)
        if m is None:
            print(f"        (chart[{tag}] n/a: anchor rho = 1 is inside the horizon, rho_h {sca.mem(tag).rh:.3f})", flush=True)
            continue
        t1 = time.time()
        bg = scm.bg_of(m)
        sca._CUR["tag"] = tag
        sca.check_C0(tag)
        sca._CUR["tag"] = None
        check_CN(tag, bg)
        print(f"        (chart[{tag}] {time.time() - t1:.0f} s, rho_c {bg.rho_c:g})", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# stage plant: T7 of #310 at the five, against its printed errors
# ----------------------------------------------------------------------------------------------------------------------
def parse_310():
    pr = {}
    for l in open(SRC310):
        mm = re.match(r"\[(?:pass|FAIL)\] T7\[(\S+)\]: c=\S+: errors (\S+), (\S+), (\S+), (\S+), ratio \S+; c1 fit (\S+), dr\(S\) (\S+), Theta_gen (\S+), dM cuts vs exact (\S+), kappa r_S c1 vs dM cuts (\S+?);", l)
        if mm:
            pr[mm.group(1)] = dict(errs=[float(x.rstrip(",")) for x in mm.group(2, 3, 4, 5)], q=[float(x) for x in mm.group(6, 7, 8, 9, 10)])
    return pr


def stage_plant():
    pr = parse_310()
    for tag in (MEMBERS or FIVE):
        m = use_rc(tag)
        if m is None:
            print(f"        (plant[{tag}] n/a: anchor rho = 1 is inside the horizon)", flush=True)
            continue
        t1 = time.time()
        sca.check_T7(tag)
        d = LAST[("T7", tag)]
        mm = re.search(r"errors (\S+), (\S+), (\S+), (\S+), ratio \S+; c1 fit (\S+), dr\(S\) (\S+), Theta_gen (\S+), dM cuts vs exact (\S+), kappa r_S c1 vs dM cuts (\S+?);", d)
        errs = [float(x.rstrip(",")) for x in mm.group(1, 2, 3, 4)]
        q = [float(x) for x in mm.group(5, 6, 7, 8, 9)]
        p = pr[tag]
        pe = [e * (1.03 if MUT == "plant_ref" else 1.0) for e in p["errs"]]
        e_ok = all(abs(a - b) <= 0.01 * b for a, b in zip(errs, pe))
        q_ok = all(a <= max(10 * b, 1e-9) for a, b in zip(q, p["q"]))
        chk("P7", tag, e_ok and q_ok, f"error/scale {', '.join(sci(e) for e in errs)} vs #310 {', '.join(sci(e) for e in p['errs'])} (1%); relative errors {', '.join(sci(x) for x in q)} vs #310 {', '.join(sci(x) for x in p['q'])} (<= max(10x, 1e-9))  [{time.time() - t1:.0f} s]")


# ----------------------------------------------------------------------------------------------------------------------
# stage classes
# ----------------------------------------------------------------------------------------------------------------------
def check_CF(tag, m):
    h = 0.005
    st = hs.KSetup(m.c, h, *scm.RECT, hs.CLASSES["A0"], kc=scm.solver_chart(m))
    U = st.run()
    dense = scm.kruskal_readings(m, U, h, st.ih)
    su = extract(U, h, st.ih)
    if MUT == "cf_nudge":
        j = int(round((1.0 - scm.V0R) / h))
        i = int(round((-1.0 - scm.U0R) / h))
        su.pts[(0, j, i)] += 1e-9
    sparse = scm.kruskal_readings(m, su, h, st.ih)
    a, b = flat(dense), flat(sparse)
    eq = len(a) == len(b) and all(x == y for x, y in zip(a, b))
    chk("CF", tag, eq, f"readings of A0 at h = 0.005 from the cached nodes equal those of the full array bit for bit over {len(a)} numbers; max |diff| {max(abs(x - y) for x, y in zip(a, b)):.1e}")


def stage_classes():
    for tag in (MEMBERS or FIVE):
        m = use_rc(tag)
        if m is None:
            print(f"        (classes[{tag}] n/a: anchor rho = 1 is inside the horizon)", flush=True)
            continue
        t1 = time.time()
        check_CF(tag, m)
        run_t8(tag, m)
        print(f"        (classes[{tag}] {time.time() - t1:.0f} s, rho_c {sca.anchor_of(m) if MUT != 'anchor1' else 1.0:g})", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
STAGES = (("control", stage_control), ("chart", stage_chart), ("plant", stage_plant), ("classes", stage_classes))


def run_checks():
    t0 = time.time()
    print(f"static_c1_classes check: stage {STAGE or 'all'}, members {MEMBERS or FIVE}, control members {CMEMBERS or CTL}, mutation {MUT}, cache {CACHE}", flush=True)
    stopped = None
    for name, fn in STAGES:
        if STAGE and name not in STAGE.split(","):
            continue
        n0 = len(sca.RESULTS)
        t1 = time.time()
        fn()
        bad = [c for c, ok in sca.RESULTS[n0:] if not ok]
        print(f"        (stage {name}: {len(sca.RESULTS) - n0} checks, {len(bad)} fail, {time.time() - t1:.0f} s)", flush=True)
        if bad and not KEEP:
            stopped = name
            break
    bad = [c for c, ok in sca.RESULTS if not ok]
    print(f"\n{len(sca.RESULTS) - len(bad)} of {len(sca.RESULTS)} checks pass" + (f"; fired: {', '.join(bad)}" if bad else "") + f"  [{time.time() - t0:.0f} s]  mutation: {MUT}" + (f"  STOPPED after stage {stopped}" if stopped else ""))
    return 2 if stopped else (1 if bad else 0)


# ----------------------------------------------------------------------------------------------------------------------
# fired sets
# ----------------------------------------------------------------------------------------------------------------------
DECLARED = {                     # effects computed in development run d1 (raw I338-negative-mass-sprite1/dev/d1_*.log) before the runs of record; every check is in scope
    'chart_clip': [
        'C0[-0.01]', 'C0[-0.1]', 'C0[-0.5]', 'C0[-10]', 'C0[-3]', 'CN[-0.01]', 'CN[-0.1]', 'CN[-0.5]', 'CN[-10]', 'CN[-3]', 'P7[-0.01]', 'P7[-0.1]',
        'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]', 'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]',
        'T8M[-0.01 A1R]', 'T8M[-0.01 G]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]', 'T8M[-0.1 G]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]',
        'T8M[-0.5 A1R]', 'T8M[-0.5 G]', 'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-10 G]', 'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]',
        'T8M[-3 G]', 'T8S[-0.01 A0]', 'T8S[-0.01 A1L]', 'T8S[-0.01 A1R]', 'T8S[-0.01 G]', 'T8S[-0.1 A0]', 'T8S[-0.1 A1L]', 'T8S[-0.1 A1R]',
        'T8S[-0.1 G]', 'T8S[-0.5 A0]', 'T8S[-0.5 A1L]', 'T8S[-0.5 A1R]', 'T8S[-0.5 G]', 'T8S[-10 A0]', 'T8S[-10 A1L]', 'T8S[-10 A1R]', 'T8S[-10 G]',
        'T8S[-3 A0]', 'T8S[-3 A1L]', 'T8S[-3 A1R]', 'T8S[-3 G]', 'T8[-0.01]', 'T8[-0.1]', 'T8[-0.5]', 'T8[-10]', 'T8[-3]', 'T8th[-0.01 A0]',
        'T8th[-0.01 A1L]', 'T8th[-0.01 A1R]', 'T8th[-0.01 G]', 'T8th[-0.1 A0]', 'T8th[-0.1 A1L]', 'T8th[-0.1 A1R]', 'T8th[-0.1 G]', 'T8th[-0.5 A0]',
        'T8th[-0.5 A1L]', 'T8th[-0.5 A1R]', 'T8th[-0.5 G]', 'T8th[-10 A0]', 'T8th[-10 A1L]', 'T8th[-10 A1R]', 'T8th[-10 G]', 'T8th[-3 A0]',
        'T8th[-3 A1L]', 'T8th[-3 A1R]', 'T8th[-3 G]',
    ],
    'anchor1': [
        'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'T7[-0.01]', 'T7[-0.1]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.01 G]',
        'T8S[-0.01 A0]', 'T8S[-0.01 A1L]', 'T8S[-0.01 A1R]', 'T8S[-0.01 G]', 'T8[-0.01]', 'T8th[-0.01 A0]', 'T8th[-0.01 A1L]', 'T8th[-0.01 A1R]',
        'T8th[-0.01 G]',
    ],
    'rs_one': [
        'K8[-0.3]', 'K8[-1.5]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]', 'T7[-3]',
        'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]', 'T8M[-0.3 A0]', 'T8M[-0.3 A1L]',
        'T8M[-0.3 A1R]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]', 'T8M[-10 A0]',
        'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]',
        'T8[-10]', 'T8[-3]',
    ],
    'kappa_off': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]', 'T8M[-0.3 A0]',
        'T8M[-0.3 A1L]', 'T8M[-0.3 A1R]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]',
        'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8M[schw A0]', 'T8M[schw A1L]', 'T8M[schw A1R]',
        'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'th_noF': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]', 'T8th[-0.01 A0]', 'T8th[-0.01 A1L]',
        'T8th[-0.01 A1R]', 'T8th[-0.01 G]', 'T8th[-0.1 A0]', 'T8th[-0.1 A1L]', 'T8th[-0.1 A1R]', 'T8th[-0.1 G]', 'T8th[-0.3 A0]', 'T8th[-0.3 A1L]',
        'T8th[-0.3 A1R]', 'T8th[-0.3 G]', 'T8th[-0.5 A0]', 'T8th[-0.5 A1L]', 'T8th[-0.5 A1R]', 'T8th[-0.5 G]', 'T8th[-1.5 A0]', 'T8th[-1.5 A1L]',
        'T8th[-1.5 A1R]', 'T8th[-1.5 G]', 'T8th[-10 A0]', 'T8th[-10 A1L]', 'T8th[-10 A1R]', 'T8th[-10 G]', 'T8th[-3 A0]', 'T8th[-3 A1L]',
        'T8th[-3 A1R]', 'T8th[-3 G]', 'T8th[schw A0]', 'T8th[schw A1L]', 'T8th[schw A1R]',
    ],
    'th_nophi': [
        'K8[-0.3]', 'K8[-1.5]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]', 'T7[-3]',
        'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8th[-0.01 A0]', 'T8th[-0.01 A1L]', 'T8th[-0.01 A1R]',
        'T8th[-0.01 G]', 'T8th[-0.1 A0]', 'T8th[-0.1 A1L]', 'T8th[-0.1 A1R]', 'T8th[-0.1 G]', 'T8th[-0.3 A0]', 'T8th[-0.3 A1L]', 'T8th[-0.3 A1R]',
        'T8th[-0.3 G]', 'T8th[-0.5 A0]', 'T8th[-0.5 A1L]', 'T8th[-0.5 A1R]', 'T8th[-0.5 G]', 'T8th[-1.5 A0]', 'T8th[-1.5 A1L]', 'T8th[-1.5 A1R]',
        'T8th[-1.5 G]', 'T8th[-10 A0]', 'T8th[-10 A1L]', 'T8th[-10 A1R]', 'T8th[-10 G]', 'T8th[-3 A0]', 'T8th[-3 A1L]', 'T8th[-3 A1R]', 'T8th[-3 G]',
    ],
    'th_asign': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]', 'T8th[-0.01 A0]', 'T8th[-0.01 A1L]',
        'T8th[-0.01 A1R]', 'T8th[-0.01 G]', 'T8th[-0.1 A0]', 'T8th[-0.1 A1L]', 'T8th[-0.1 A1R]', 'T8th[-0.1 G]', 'T8th[-0.3 A0]', 'T8th[-0.3 A1L]',
        'T8th[-0.3 A1R]', 'T8th[-0.3 G]', 'T8th[-0.5 A0]', 'T8th[-0.5 A1L]', 'T8th[-0.5 A1R]', 'T8th[-0.5 G]', 'T8th[-1.5 A0]', 'T8th[-1.5 A1L]',
        'T8th[-1.5 A1R]', 'T8th[-1.5 G]', 'T8th[-10 A0]', 'T8th[-10 A1L]', 'T8th[-10 A1R]', 'T8th[-10 G]', 'T8th[-3 A0]', 'T8th[-3 A1L]',
        'T8th[-3 A1R]', 'T8th[-3 G]', 'T8th[schw A0]', 'T8th[schw A1L]', 'T8th[schw A1R]',
    ],
    'dm_noT': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]', 'T8M[-0.3 A0]',
        'T8M[-0.3 A1L]', 'T8M[-0.3 A1R]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]',
        'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-10 G]', 'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8M[schw A0]', 'T8M[schw A1L]',
        'T8M[schw A1R]', 'T8[-0.01]', 'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'jump_off': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.01 G]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]',
        'T8M[-0.1 G]', 'T8M[-0.3 A0]', 'T8M[-0.3 A1L]', 'T8M[-0.3 A1R]', 'T8M[-0.3 G]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]',
        'T8M[-0.5 G]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]', 'T8M[-1.5 G]', 'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-10 G]',
        'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8M[-3 G]', 'T8M[schw A0]', 'T8M[schw A1L]', 'T8M[schw A1R]', 'T8[-0.01]', 'T8[-0.1]',
        'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'xform_p': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.01 G]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]',
        'T8M[-0.1 G]', 'T8M[-0.3 A0]', 'T8M[-0.3 A1L]', 'T8M[-0.3 A1R]', 'T8M[-0.3 G]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]',
        'T8M[-0.5 G]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]', 'T8M[-1.5 G]', 'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-10 G]',
        'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8M[-3 G]', 'T8M[schw A0]', 'T8M[schw A1L]', 'T8M[schw A1R]', 'T8[-0.01]', 'T8[-0.1]',
        'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'xform_q': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]',
        'T7[-3]', 'T8M[-0.01 A0]', 'T8M[-0.01 A1L]', 'T8M[-0.01 A1R]', 'T8M[-0.01 G]', 'T8M[-0.1 A0]', 'T8M[-0.1 A1L]', 'T8M[-0.1 A1R]',
        'T8M[-0.1 G]', 'T8M[-0.3 A0]', 'T8M[-0.3 A1L]', 'T8M[-0.3 A1R]', 'T8M[-0.3 G]', 'T8M[-0.5 A0]', 'T8M[-0.5 A1L]', 'T8M[-0.5 A1R]',
        'T8M[-0.5 G]', 'T8M[-1.5 A0]', 'T8M[-1.5 A1L]', 'T8M[-1.5 A1R]', 'T8M[-1.5 G]', 'T8M[-10 A0]', 'T8M[-10 A1L]', 'T8M[-10 A1R]', 'T8M[-10 G]',
        'T8M[-3 A0]', 'T8M[-3 A1L]', 'T8M[-3 A1R]', 'T8M[-3 G]', 'T8M[schw A0]', 'T8M[schw A1L]', 'T8M[schw A1R]', 'T8[-0.01]', 'T8[-0.1]',
        'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'mode_khat': [
        'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]', 'T7[-3]',
    ],
    'mode_dF0': [
        'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]', 'T7[-0.01]', 'T7[-0.1]', 'T7[-0.5]', 'T7[-10]', 'T7[-3]',
    ],
    's_shift': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]', 'T8S[-0.01 A0]', 'T8S[-0.01 A1L]', 'T8S[-0.01 A1R]', 'T8S[-0.01 G]', 'T8S[-0.1 A0]', 'T8S[-0.1 A1L]',
        'T8S[-0.1 A1R]', 'T8S[-0.1 G]', 'T8S[-0.3 A0]', 'T8S[-0.3 A1L]', 'T8S[-0.3 A1R]', 'T8S[-0.3 G]', 'T8S[-0.5 A0]', 'T8S[-0.5 A1L]',
        'T8S[-0.5 A1R]', 'T8S[-0.5 G]', 'T8S[-1.5 A0]', 'T8S[-1.5 A1L]', 'T8S[-1.5 A1R]', 'T8S[-1.5 G]', 'T8S[-10 A0]', 'T8S[-10 A1L]',
        'T8S[-10 A1R]', 'T8S[-10 G]', 'T8S[-3 A0]', 'T8S[-3 A1L]', 'T8S[-3 A1R]', 'T8S[-3 G]', 'T8S[schw A0]', 'T8S[schw A1R]', 'T8[-0.01]',
        'T8[-0.1]', 'T8[-0.3]', 'T8[-0.5]', 'T8[-1.5]', 'T8[-10]', 'T8[-3]', 'T8[schw]',
    ],
    'row_nors': [
        'K8[-0.3]', 'K8[-1.5]', 'T8agree[-0.01]', 'T8agree[-0.1]', 'T8agree[-0.3]', 'T8agree[-0.5]', 'T8agree[-1.5]', 'T8agree[-10]', 'T8agree[-3]',
        'T8th[-0.01 A0]', 'T8th[-0.01 A1L]', 'T8th[-0.01 A1R]', 'T8th[-0.1 A0]', 'T8th[-0.1 A1L]', 'T8th[-0.1 A1R]', 'T8th[-0.3 A0]',
        'T8th[-0.3 A1L]', 'T8th[-0.3 A1R]', 'T8th[-0.5 A0]', 'T8th[-0.5 A1L]', 'T8th[-0.5 A1R]', 'T8th[-1.5 A0]', 'T8th[-1.5 A1L]', 'T8th[-1.5 A1R]',
        'T8th[-10 A0]', 'T8th[-10 A1L]', 'T8th[-10 A1R]', 'T8th[-3 A0]', 'T8th[-3 A1L]', 'T8th[-3 A1R]',
    ],
    'cf_nudge': [
        'CF[-0.01]', 'CF[-0.1]', 'CF[-0.5]', 'CF[-10]', 'CF[-3]',
    ],
    'ctl_ref': [
        'K8[-0.3]', 'K8[-1.5]', 'K8[schw]',
    ],
    'plant_ref': [
        'P7[-0.01]', 'P7[-0.1]', 'P7[-0.5]', 'P7[-10]', 'P7[-3]',
    ],
}


def read_fired(path):
    return sca.fired_ids(path)


def report_declare(raw, prefix):
    for name in KNOWN + ("base",):
        path = os.path.join(raw, f"{prefix}{name}.log")
        if os.path.exists(path):
            print(f"{name!r}: {sorted(read_fired(path))!r},")
        else:
            print(f"# {name}: no log {path}")
    return 0


def report_mutations(raw, prefix):
    bad = 0
    for name in KNOWN:
        path = os.path.join(raw, f"{prefix}{name}.log")
        if not os.path.exists(path):
            print(f"{name}: no log {path}")
            bad += 1
            continue
        got = read_fired(path)
        want = DECLARED.get(name)
        if want is None:
            print(f"{name}: no declared set")
            bad += 1
            continue
        want = set(want)
        ok = got == want
        bad += 0 if ok else 1
        print(f"{name}: fired {len(got)}; declared {len(want)}; {'equal' if ok else 'DIFFERENT: extra ' + str(sorted(got - want)) + ' missing ' + str(sorted(want - got))}")
    path = os.path.join(raw, f"{prefix}base.log")
    if os.path.exists(path):
        got = read_fired(path)
        print(f"base: fired {len(got)}; declared 0; {'equal' if not got else 'DIFFERENT: ' + str(sorted(got))}")
        bad += 1 if got else 0
    else:
        print(f"base: no log {path}")
        bad += 1
    print(f"{len(KNOWN) + 1 - bad} of {len(KNOWN) + 1} fired sets equal the declared ones (the unmutated run included)")
    return 1 if bad else 0


def report_table(path):
    rows = {}
    for l in open(path):
        mm = re.match(r"ROW (\S+) (\S+) c1 (\S+) kr_S_c1 (\S+) c2 (\S+) th (\S+) S (\S+) M (\S+)", l)
        if mm:
            rows[(mm.group(1), mm.group(2))] = mm.groups()[2:]
    print("| c | class | c1 | kappa r_S c1 | Theta_gen + r_S c1 | dr(S) - c1 | dM cuts - kappa r_S c1 | c2 (fit) |\n|---|---|---|---|---|---|---|---|")
    for (tag, name), (c1, kr, c2, th, S, M) in rows.items():
        print(f"| {tag} | {name} | {c1} | {kr} | {th} | {S} | {M} | {c2} |")
    return 0


if __name__ == "__main__":
    cmd = next((a for a in ARGS if not a.startswith("--")), "check")
    if cmd == "check":
        sys.exit(run_checks())
    if cmd == "mutations":
        i = ARGS.index("mutations")
        sys.exit(report_mutations(ARGS[i + 1], ARGS[i + 2]))
    if cmd == "declare":
        i = ARGS.index("declare")
        sys.exit(report_declare(ARGS[i + 1], ARGS[i + 2]))
    if cmd == "table":
        sys.exit(report_table(ARGS[ARGS.index("table") + 1]))
    sys.exit(f"unknown command {cmd}")
