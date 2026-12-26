#!/usr/bin/env python3
"""The chart's anchor, its table sized by kappa, and the guard against queries beyond the table (#337).

Design: chart_anchor.md Sec. 0 (written before the runs of record). The change under test is in horizon_sector.py (KChart(..., rho_c=...)) and linear.py (_solve_delta raises
when the root lies outside the table).

    chart_anchor.py instrument DEST            copy of the source directory with counters in lin._solve_delta (main 3a6fc45 for the baseline runs)
    chart_anchor.py instr_control [--mutate=instr_off]   in DEST (SRC=DEST/notes/black_universe): the counters on planted queries (I0)
    chart_anchor.py dump OUT.npz [--extra=F]   charts and chart outputs of the code on sys.path (SRC=<dir> selects another source directory); F: json list of constructions
    chart_anchor.py compare REF.npz NEW.npz [--mutate=ulp]   bit-identity of two dumps (B1, B2), per class
    chart_anchor.py check [--only=..] [--members=..] [--mutate=NAME]     G0, G1, S1, E1, P0, C0s, C0i, A1, R1, B3 (exit 1 when a check fails); --only=O1 on SRC = main: the old chart is silent
    chart_anchor.py report INSTR_FILE...       the table of the instrument output (U); exit 1 when a query was beyond a table
    chart_anchor.py reruns RAW LABEL... [--mutate=rerun_flip]   RAW/base/<label>.* (instrumented main) against RAW/new/<label>.* (the change): exit codes, logs, verdict lines
    chart_anchor.py caches DIRA DIRB... [--mutate=cache_ulp]     the cache files of two runs, array by array, byte for byte
    chart_anchor.py mutations DIR PREFIX       fired sets of the stored logs DIR/PREFIX<name>.log against DECLARED

Python: ~/venv/bin/python, one thread.
"""
import json
import math
import os
import re
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.environ.get("SRC") or HERE
sys.path.insert(0, SRC)
MODE = sys.argv[1] if len(sys.argv) > 1 else ""
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
EXTRA = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--extra=")), None)
ARGS = [a for a in sys.argv[2:] if not a.startswith("--")]


# ----------------------------------------------------------------------------------------------------------------------
# mutations of the code under test: the check re-runs itself on a patched copy of the source directory
# ----------------------------------------------------------------------------------------------------------------------
GUARD_RAISE = 'raise ValueError("Pi is beyond the table of the chart: rho '
CODE_MUTANTS = {
    "guard_off": [("linear.py", 'raise ValueError("Pi is beyond the table of the chart', '_unused = ("Pi is beyond the table of the chart', 2)],
    "guard_hi_off": [("linear.py", "if hi0 - Pi * math.exp(", "if False and hi0 - Pi * math.exp(", 1)],
    "guard_lo_off": [("linear.py", "if lo0 - Pi * math.exp(", "if False and lo0 - Pi * math.exp(", 1)],
    "guard_tol": [("linear.py", "_lnE(par[P_RH] + hi0, par, tab)) < 0.0:", "_lnE(par[P_RH] + hi0, par, tab)) < -1e-3 * hi0:", 1),
                  ("linear.py", "_lnE(par[P_RH] + lo0, par, tab)) > 0.0:", "_lnE(par[P_RH] + lo0, par, tab)) > -1e-3 * lo0:", 1)],
    "anchor_off": [("horizon_sector.py", "self.ch = lin.Chart(c, rho_c=rho_c,", "self.ch = lin.Chart(c, rho_c=1.0,", 1)],
    "default_shift": [("horizon_sector.py", "p_max = 2.0 * math.log(max(pm, 2.0)) / (SQ2 * 1.0) + 8.0", "p_max = 2.0 * math.log(max(pm, 2.0)) / (SQ2 * 1.0) + 9.0", 1)],
}


def mutant_tree(name):
    dest = os.path.join(os.path.expanduser("~"), "out337", "mut", name, "notes", "black_universe")
    if os.path.isdir(dest):
        shutil.rmtree(dest)
    shutil.copytree(SRC, dest, ignore=shutil.ignore_patterns("__pycache__"))
    for fn, old, new, n in CODE_MUTANTS[name]:
        fp = os.path.join(dest, fn)
        t = open(fp).read()
        assert t.count(old) == n, (name, fn, t.count(old), old)
        open(fp, "w").write(t.replace(old, new))
    return dest


if MUT in CODE_MUTANTS and not os.environ.get("CA_MUTANT") and MODE in ("check", "dump"):
    env = dict(os.environ, SRC=mutant_tree(MUT), CA_MUTANT="1")
    os.execve(sys.executable, [sys.executable, os.path.join(HERE, "chart_anchor.py")] + sys.argv[1:], env)


# ----------------------------------------------------------------------------------------------------------------------
# the instrument: counters in lin._solve_delta (written into a third row of the table), a report of every chart at exit
# ----------------------------------------------------------------------------------------------------------------------
INSTR_SOLVE_OLD = '''    if Pi == 0.0:
        return 0.0
    lo = par[P_RLO] - par[P_RH]
    hi = par[P_RLO] + par[P_DR] * (par[P_NT] - 1) - par[P_RH]
'''
INSTR_SOLVE_NEW = '''    if Pi == 0.0:
        return 0.0
    lo = par[P_RLO] - par[P_RH]
    hi = par[P_RLO] + par[P_DR] * (par[P_NT] - 1) - par[P_RH]
    if tab.shape[0] > 2 and tab[2, 5] == 0.0:
        tab[2, 0] += 1.0
        if hi - Pi * math.exp(_lnE(par[P_RH] + hi, par, tab)) < 0.0:
            tab[2, 1] += 1.0
        if lo - Pi * math.exp(_lnE(par[P_RH] + lo, par, tab)) > 0.0:
            tab[2, 2] += 1.0
        if Pi > tab[2, 3]:
            tab[2, 3] = Pi
        if Pi < tab[2, 4]:
            tab[2, 4] = Pi
'''
INSTR_TAB_OLD = "        self.tab = np.vstack([lnE, g])\n"
INSTR_TAB_NEW = '''        self.tab = np.vstack([lnE, g, np.zeros_like(g)])
        _INSTR.append(self)
'''
INSTR_CTOR_OLD = '''        self.mem = ep.Member(c)
        self.c = float(c)
        self.rho_c = float(rho_c)
'''
INSTR_CTOR_NEW = '''        self.mem = ep.Member(c)
        self.c = float(c)
        self.rho_c = float(rho_c)
        self._iargs = {"c": float(c), "rho_c": float(rho_c), "sig_star": float(sig_star), "p_max": float(p_max), "q_int": float(q_int), "mut": {str(k): float(v) for k, v in (mut or {}).items()}}
'''
INSTR_HEAD_OLD = "NPAR = 29\n"
INSTR_HEAD_NEW = '''NPAR = 29
_INSTR = []


def _instr_report():
    path = os.environ.get("INSTR_OUT")
    if not path or not _INSTR:
        return
    import json as _json
    with open(path, "a") as f:
        for ch in _INSTR:
            t = ch.tab
            p = ch.par
            n = int(p[P_NT])
            hi = p[P_RLO] + p[P_DR] * (n - 1) - p[P_RH]
            lo = p[P_RLO] - p[P_RH]
            rec = dict(ch._iargs)
            rec.update(rho_lo=float(p[P_RLO]), rho_hi=float(p[P_RLO] + p[P_DR] * (n - 1)), n=n, Pi_hi=float(hi / math.exp(t[0, -1])), Pi_lo=float(lo / math.exp(t[0, 0])),
                       queries=int(t[2, 0]), beyond_hi=int(t[2, 1]), beyond_lo=int(t[2, 2]), Pi_max=float(t[2, 3]), Pi_min=float(t[2, 4]))
            f.write(_json.dumps(rec) + "\\n")
        for k in _INSTR_K:
            f.write(_json.dumps({"kchart": k}) + "\\n")


import atexit as _atexit  # noqa: E402
_atexit.register(_instr_report)
'''
INSTR_KC_OLD = "        self.ch = lin.Chart(c, rho_c=1.0, sig_star=16.0, p_max=p_max, q_int=max(pi_min, 1.0) * 2.0, mut={k: v for k, v in mut.items() if k < lin.NPAR})\n"
INSTR_KC_NEW = "        lin._INSTR_K.append({'c': float(c), 'pi_max': float(pi_max), 'pi_min': float(pi_min)})\n" + INSTR_KC_OLD


def patch1(text, old, new):
    assert text.count(old) == 1, (text.count(old), old[:60])
    return text.replace(old, new)


def make_instrument(dest):
    """dest = a copy of the repository tree above SRC (notes/, phase2/nonradial) with the counters in linear.py and a record of the constructions in horizon_sector.py."""
    root = os.path.abspath(os.path.join(SRC, "..", ".."))
    for d in ("notes", os.path.join("phase2", "nonradial")):
        shutil.copytree(os.path.join(root, d), os.path.join(dest, d), dirs_exist_ok=True)
    bu = os.path.join(dest, "notes", "black_universe")
    lp = os.path.join(bu, "linear.py")
    t = open(lp).read()
    t = patch1(t, INSTR_SOLVE_OLD, INSTR_SOLVE_NEW)
    t = patch1(t, INSTR_TAB_OLD, INSTR_TAB_NEW)
    t = patch1(t, INSTR_CTOR_OLD, INSTR_CTOR_NEW)
    t = patch1(t, INSTR_HEAD_OLD, INSTR_HEAD_NEW + "_INSTR_K = []\n")
    open(lp, "w").write(t)
    hp = os.path.join(bu, "horizon_sector.py")
    t = open(hp).read()
    t = patch1(t, INSTR_KC_OLD, INSTR_KC_NEW)
    open(hp, "w").write(t)
    return dest


if __name__ == "__main__" and MODE == "instrument":
    print("instrument copy in", make_instrument(ARGS[0]))
    sys.exit(0)


# ----------------------------------------------------------------------------------------------------------------------
# the members and the dump (B1, B2): charts built the way the users build them, and chart outputs on node sets
# ----------------------------------------------------------------------------------------------------------------------
ALL20 = ("-10", "-3", "-2", "-1.5", "-1.1", "-1.01", "-1.001", "-1.0001", "-1", "-0.9999", "-0.999", "-0.99", "-0.95", "-0.9", "-0.7", "-0.5", "-0.3", "-0.2", "-0.1", "-0.01")
FIVE = ("-10", "-3", "-0.5", "-0.1", "-0.01")
PI_TOP = 1e12
TOL_CHART = 1e-9

_ARGV = sys.argv
sys.argv = sys.argv[:1]                  # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
lin = hs.lin
sca = None
if MODE in ("check", "dump"):
    import static_c1_all as sca  # noqa: E402
sys.argv = _ARGV


def rho_hi_of(kc):
    return float(kc.par[lin.P_RLO] + kc.par[lin.P_DR] * (kc.par[lin.P_NT] - 1))


def table_ends(par, tab):
    """Pi at the two ends of the table: delta_end / E(rho_end), from the table's own lnE (not through _solve_delta)."""
    n = int(par[lin.P_NT])
    rh = par[lin.P_RH]
    hi = par[lin.P_RLO] + par[lin.P_DR] * (n - 1) - rh
    lo = par[lin.P_RLO] - rh
    return float(lo / math.exp(tab[0, 0])), float(hi / math.exp(tab[0, -1]))


def build(kind, c, kw):
    """lin: lin.Chart; kc: hs.KChart; rc: static_c1_all.KChartRc at #310's anchor and sizing (kw ignored)."""
    if kind == "lin":
        kw = dict(kw)
        if kw.get("mut"):
            kw["mut"] = {int(k): v for k, v in kw["mut"].items()}
        return lin.Chart(float(c), **kw)
    if kind == "kc":
        return hs.KChart(float(c), **kw)
    if kind == "rc":
        m = sca.mem(c)
        rc = sca.anchor_of(m)
        return sca.KChartRc(float(c), rc, sca.pi_eff(m, rc))
    raise ValueError(kind)


def node_set(par, tab):
    lo, hi = table_ends(par, tab)
    rng = np.random.default_rng(12345)
    u = rng.uniform(-1.0, 1.0, 40)
    u = np.clip(u, 0.999 * lo, 0.999 * hi)
    return np.concatenate([[0.0], np.logspace(-8, math.log10(0.999 * hi), 80), -np.logspace(-8, math.log10(0.999 * -lo), 40), u])


def evaluate(ch, kind):
    """dict of arrays: the chart's outputs at its node set."""
    par, tab = ch.par, ch.tab
    Pis = node_set(par, tab)
    out = {"par": np.array(par, float), "tab": np.array(tab, float), "Pi": Pis}
    b, ss = par[lin.P_B], par[lin.P_SS]
    bg_, ro_, gs_ = [], [], []
    jets, gauge = [], []
    g = 0.0
    for Pi in Pis:
        sig = ss - math.asinh(Pi * math.sinh(b * ss)) / b
        r = lin.bg(0.0, sig, par, tab, 0.0)
        bg_.append(r)
        if Pi > 0:
            ro_.append(lin.rho_of_x(math.log(Pi) / (b * math.sqrt(2.0)), par, tab, 0.0))
        d = lin._solve_delta(Pi, par, tab, g)
        gs_.append(d)
        g = d
        if kind in ("kc", "rc"):
            jets.append(hs.jetsK(1.0, -Pi, par, tab, 0.0))
            gauge.append(hs.gaugeK(par, tab, 1.0, -Pi, 0.7, 0.3, -0.4, 0.2))
    out["bg"] = np.array(bg_, float)
    out["rho_of_x"] = np.array(ro_, float)
    out["solve_chain"] = np.array(gs_, float)
    if jets:
        out["jets"] = np.array(jets, float)
        out["gauge"] = np.array(gauge, float)
    return out


def chart_items(extra):
    items = []
    for c in ALL20:
        items += [(f"lin|{c}|default", "lin", c, {}), (f"kc|{c}|default", "kc", c, {}), (f"kc|{c}|pi1e12", "kc", c, {"pi_max": 1e12}),
                  (f"kc|{c}|pi400", "kc", c, {"pi_max": 400.0}), (f"rc|{c}|310", "rc", c, {})]
    for i, e in enumerate(extra):
        kw = {k: v for k, v in e["kwargs"].items()}
        items.append((f"x{i}|{e['kind']}|{e['c']}|{json.dumps(kw, sort_keys=True)}", e["kind"], e["c"], kw))
    return items


def run_dump(path, extra):
    arrays, meta = {}, {}
    for key, kind, c, kw in chart_items(extra):
        t0 = time.time()
        try:
            ch = build(kind, c, kw)
        except Exception as e:                          # noqa: BLE001
            meta[key] = f"raised {type(e).__name__}: {e}"
            print(f"dump {key}: {meta[key]}", flush=True)
            continue
        out = evaluate(ch, kind)
        for k, v in out.items():
            arrays[f"{key}#{k}"] = v
        meta[key] = "built"
        print(f"dump {key}: built, table {ch.tab.shape[1]} nodes, {len(out['Pi'])} Pi, {time.time() - t0:.1f} s", flush=True)
    np.savez(path, __meta__=np.array(json.dumps(meta)), **arrays)


def run_compare(pa, pb):
    A, B = np.load(pa), np.load(pb)
    ma, mb = json.loads(str(A["__meta__"])), json.loads(str(B["__meta__"]))
    bad, tot = [], 0
    per = {}
    for key in sorted(set(ma) | set(mb)):
        cls = key.split("|")[0] if not key.startswith("x") else "user"
        c = per.setdefault(cls, {"identical": 0, "raised on both": 0, "differ": 0})
        tot += 1
        if ma.get(key) != mb.get(key):
            bad.append((key, f"status {ma.get(key)!r} vs {mb.get(key)!r}"))
            c["differ"] += 1
            continue
        if ma[key] != "built":
            c["raised on both"] += 1                    # same message on both
            continue
        names = sorted(k for k in A.files if k.startswith(key + "#"))
        names_b = sorted(k for k in B.files if k.startswith(key + "#"))
        if names != names_b:
            bad.append((key, "arrays differ"))
            c["differ"] += 1
            continue
        ok = True
        for k in names:
            x, y = A[k], B[k]
            if MUT == "ulp" and k.endswith("#tab") and key == "kc|-1|default":
                y = y.copy()
                y[0, 5] = np.nextafter(y[0, 5], np.inf)
            if x.shape != y.shape or x.tobytes() != y.tobytes():
                ok = False
                bad.append((k, f"differs: max |a-b| {np.max(np.abs(x - y)) if x.shape == y.shape else 'shape'}"))
        c["identical" if ok else "differ"] += 1
    print("| class | charts | byte-identical (par, tab and every output) | raised on both with the same message | differ |")
    print("|---|---|---|---|---|")
    names_ = {"lin": "`lin.Chart(c)` defaults", "kc": "`hs.KChart(c)`: defaults, pi_max = 1e12 and 400 (60 members per 20)", "rc": "`KChartRc` at #310's anchor and sizing", "user": "charts as built by the users (instrument records)"}
    for cls, c in per.items():
        print(f"| {names_.get(cls, cls)} | {sum(c.values())} | {c['identical']} | {c['raised on both']} | {c['differ']} |")
    print(f"B-series: {tot} charts/constructions compared, {sum(c['identical'] for c in per.values())} byte-identical, {sum(c['raised on both'] for c in per.values())} raised on both, {len(bad)} differences")
    for k, why in bad[:40]:
        print(f"[FAIL] B[{k}]: {why}")
    if not bad:
        print("[pass] B1,B2: par, tab, bg, rho_of_x, _solve_delta chain, jetsK, gaugeK equal byte for byte at every chart and node")
    return 1 if bad else 0


if __name__ == "__main__" and MODE == "dump":
    ex = json.load(open(EXTRA)) if EXTRA else []
    run_dump(ARGS[0], ex)
    sys.exit(0)
if __name__ == "__main__" and MODE == "compare":
    sys.exit(run_compare(ARGS[0], ARGS[1]))


# ----------------------------------------------------------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------------------------------------------------------
RESULTS = []


def check(cid, text, ok, detail=""):
    if re.search(r"(?<![a-z])(nan|-?inf)(?![a-z])", str(detail).lower()):
        ok = False
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}  ({detail})", flush=True)


def want(cid):
    return ONLY is None or cid.split("[")[0] in ONLY


MEMBERS = next((a.split("=", 1)[1].split(",") for a in _ARGV[1:] if a.startswith("--members=")), None)


def members(default):
    return [t for t in default if MEMBERS is None or t in MEMBERS]


def raises(fn):
    """None when fn() returns, else the exception's type name and message."""
    try:
        fn()
    except Exception as e:                              # noqa: BLE001
        return f"{type(e).__name__}: {e}"
    return None


def planted_queries(lo, hi):
    """(Pi, beyond) known by construction: the root of delta = Pi E lies outside the table iff Pi > Pi_hi or Pi < Pi_lo (G is increasing)."""
    q = []
    for eps in (1e-9, 1e-6, 1e-3, 1.0, 1e3):
        q.append((hi * (1 + eps), True, f"hi+{eps:g}"))
        q.append((lo * (1 + eps), True, f"lo+{eps:g}"))
    q += [(hi * (1 - 1e-9), False, "hi-1e-9"), (lo * (1 - 1e-9), False, "lo-1e-9"), (1e-30, False, "+1e-30"), (-1e-30, False, "-1e-30"), (0.0, False, "zero")]
    return q


G0_CHARTS = (("lin", "-1.5"), ("lin", "-1"), ("lin", "-0.5"), ("kc", "-1"), ("kc", "-0.5"))


def entries(ch, kind):
    par, tab = ch.par, ch.tab
    b, ss = par[lin.P_B], par[lin.P_SS]

    def e_solve(Pi):
        lin._solve_delta(Pi, par, tab, 0.0)

    def e_bg(Pi):
        lin.bg(0.0, ss - math.asinh(Pi * math.sinh(b * ss)) / b, par, tab, 0.0)

    def e_rho_of_x(Pi):
        lin.rho_of_x(math.log(Pi) / (b * math.sqrt(2.0)), par, tab, 0.0)

    def e_jets(Pi):
        hs.jetsK(1.0, -Pi, par, tab, 0.0)

    def e_gauge(Pi):
        hs.gaugeK(par, tab, 1.0, -Pi, 0.7, 0.3, -0.4, 0.2)

    out = {"solve": e_solve, "bg": e_bg, "rho_of_x": e_rho_of_x}
    if kind == "kc":
        out.update(jets=e_jets, gauge=e_gauge)
    return out


def check_G0():
    for kind, tag in G0_CHARTS:
        ch = build(kind, tag, {})
        lo, hi = table_ends(ch.par, ch.tab)
        bad, n = [], 0
        for ename, fn in entries(ch, kind).items():
            for Pi, beyond, name in planted_queries(lo, hi):
                if ename == "rho_of_x" and Pi <= 0:
                    continue
                if ename == "bg" and abs(Pi) < 1e-20:
                    continue                            # sigma of such a Pi is not representable
                n += 1
                r = raises(lambda: fn(Pi))
                if (r is not None) != beyond or (r is not None and not r.startswith("ValueError")):
                    bad.append(f"{ename}:{name}:{'no raise' if r is None else r[:30]}")
        check(f"G0[{kind}{tag}]", "queries beyond the table raise ValueError, queries inside do not (planted by the table ends Pi_lo, Pi_hi)", not bad,
              f"{n} queries, Pi in [{lo:.4g}, {hi:.4g}]" + (f"; wrong: {bad[:6]}{' ...' if len(bad) > 6 else ''}" if bad else ""))


def chart_short(tag):
    """#310's chart_short: the anchor at rho_h + 1 and the stock table (pi_max = 1e12 alone)."""
    m = sca.mem(tag)
    return sca.KChartRc(float(tag), sca.anchor_of(m), PI_TOP)


def stock_class(tag):
    """the chart of the issue: hs.KChart with the anchor at rho_h + 1 and the table sized by kappa; chart_short puts the stock table back."""
    if MUT == "chart_short":
        return chart_short(tag)
    m = sca.mem(tag)
    return hs.KChart(float(tag), pi_max=PI_TOP, rho_c=sca.anchor_of(m))


def check_G1():
    short, wrong = [], []
    for tag in members(ALL20):
        kc = chart_short(tag)
        lo, hi = table_ends(kc.par, kc.tab)
        pred = PI_TOP > hi
        r = raises(lambda: hs.jetsK(1.0, -PI_TOP, kc.par, kc.tab, 0.0))
        if (r is not None) != pred:
            wrong.append(tag)
        if r is not None:
            short.append(tag)
            assert r.startswith("ValueError"), r
        print(f"    G1 member {tag:>8}: table ends at Pi = {hi:.3g} (rho_hi {rho_hi_of(kc):.1f}); Pi = 1e12 {'raises' if r else 'returns'}", flush=True)
    check("G1", "chart_short (anchor rho_h + 1, table by pi_max = 1e12 alone) raises at Pi = 1e12 exactly where the table ends below it; the issue says c = -10 and -0.01", not wrong and (MEMBERS is not None or short == ["-10", "-0.01"]),
          f"raises at {short}; guard disagrees with the table end at {wrong}")


def check_S1():
    bad = []
    for tag in members(ALL20):
        kc = stock_class(tag)
        lo, hi = table_ends(kc.par, kc.tab)
        r = raises(lambda: hs.jetsK(1.0, -PI_TOP, kc.par, kc.tab, 0.0))
        r2 = raises(lambda: hs.jetsK(1.0, -0.999 * lo, kc.par, kc.tab, 0.0)) if lo < 0 else None
        if hi < PI_TOP or r is not None or r2 is not None:
            bad.append(tag)
    check("S1", "hs.KChart(c, pi_max=1e12, rho_c=rho_h + 1): the table reaches Pi = 1e12 (and 0.999 Pi_lo in the interior) without a raise", not bad, f"{len(members(ALL20))} members; short at {bad}")


def check_B3():
    bad = []
    for tag in members(ALL20):
        m = sca.mem(tag)
        rc = sca.anchor_of(m)
        a = hs.KChart(float(tag), pi_max=PI_TOP, rho_c=rc)
        b = sca.KChartRc(float(tag), rc, sca.pi_eff(m, rc))
        if a.par.tobytes() != b.par.tobytes() or a.tab.tobytes() != b.tab.tobytes():
            bad.append(f"{tag} (table {a.tab.shape[1]} vs {b.tab.shape[1]})")
    check("B3", "hs.KChart(c, pi_max=1e12, rho_c=rho_h + 1) equals KChartRc of static_c1_all.py (par and tab, byte for byte)", not bad, f"{len(members(ALL20))} members; differ at {bad}")


def check_R1():
    bad = []
    for tag in members(ALL20):
        m = sca.mem(tag)
        rc = sca.anchor_of(m)
        kc = hs.KChart(float(tag), pi_max=PI_TOP, rho_c=rc)
        e = abs(hs.jetsK(1.0, -1.0, kc.par, kc.tab, 0.0)[0] - rc) / max(1.0, abs(rc))
        if e > 1e-13:
            bad.append(f"{tag}: {e:.1e}")
    for tag in members(ALL20):
        if float(tag) in (-10.0, -3.0):
            continue
        kc = hs.KChart(float(tag))
        e = abs(hs.jetsK(1.0, -1.0, kc.par, kc.tab, 0.0)[0] - 1.0)
        if e > 1e-13:
            bad.append(f"{tag} stock: {e:.1e}")
    check("R1", "rho(Pi = 1) = rho_c to 1e-13 with the anchor at rho_h + 1 and, for the stock class, at rho = 1", not bad, f"misses {bad}")


def check_E1():
    r1 = raises(lambda: hs.KChart(-3.0, pi_max=1e12, rho_c=1.0))
    m = sca.mem("-0.5")
    r2 = raises(lambda: hs.KChart(-0.5, pi_max=1e12, rho_c=m.rh - 0.1))
    ok = all(r is not None and r.startswith("ValueError") and "static region" in r for r in (r1, r2))
    check("E1", "an anchor at or inside the horizon (c = -3, rho_c = 1; c = -0.5, rho_c = rho_h - 0.1) is refused with the stock message", ok, f"{r1}; {r2}")


# ---- mpmath reference of rho(Pi): ln Pi(rho) = ln((rho - rho_h)/(rho_c - rho_h)) + int_{rho_c}^{rho} (2 kappa/A - 1/(r - rho_h)) dr ------------------------------
def rho_reference(Af, Apf, rh0, rc, Pis, start, kscale=1.0):
    import mpmath as mp
    mp.mp.dps = 40
    rh = mp.findroot(Af, mp.mpf(rh0), tol=mp.mpf(10) ** -35)
    kap = Apf(rh) / 2 * mp.mpf(kscale)
    rc = mp.mpf(rc)
    g = lambda r: 2 * kap / Af(r) - 1 / (r - rh)

    def pts(a, b):
        k = max(1, int(abs(b - a) / 4) + 1)
        return [a + (b - a) * j / k for j in range(k + 1)]
    lnPi = lambda r: mp.log((r - rh) / (rc - rh)) + mp.quad(g, pts(rc, r))
    out = []
    for Pi, r0 in zip(Pis, start):
        t = mp.log(mp.mpf(Pi))
        u = mp.log(mp.mpf(r0) - rh)                     # Newton in u = ln(rho - rho_h): the iterate stays outside the horizon
        for _ in range(200):
            r = rh + mp.exp(u)
            du = (lnPi(r) - t) * Af(r) / (2 * kap * (r - rh))
            du = max(-2, min(2, du))
            u = u - du
            if abs(du) <= mp.mpf(10) ** -28:
                break
        out.append((rh + mp.exp(u), rh))
    return out


def ellis_mp(c):
    import mpmath as mp
    mp.mp.dps = 40
    c = mp.mpf(c)
    K = -2 * c / mp.pi
    A = lambda r: 1 + c * (r * r + 1) + K * (r + (r * r + 1) * mp.atan(r))
    Ap = lambda r: 2 * c * r + 2 * K * (1 + r * mp.atan(r))
    return A, Ap


def check_P0():
    import mpmath as mp
    mp.mp.dps = 40
    rh, rc = mp.mpf(2), mp.mpf(3)
    A = lambda r: 1 - rh / r
    Ap = lambda r: rh / (r * r)
    Pis = [1e-4, 1e-2, 0.25, 1.0, 4.0, 25.0, 1e3, 1e6, 1e8, 1e10, 1e12]
    ref = rho_reference(A, Ap, 2.0001, rc, Pis, [2.5] * len(Pis), kscale=0.9 if MUT == "p0_wrong" else 1.0)
    xc = rc - rh
    w = 0
    for Pi, (r, _) in zip(Pis, ref):
        x = rh * mp.lambertw(mp.mpf(Pi) * xc * mp.exp(xc / rh) / rh)
        w = max(w, abs((r - rh) - x) / x)
    check("P0", "the mpmath reference of rho(Pi) against the closed form of A = 1 - rho_h/rho (rho_h = 2, rho_c = 3, x e^{x/rho_h} = Pi x_c e^{x_c/rho_h}) at Pi = 1e-4 ... 1e12, relative in rho - rho_h (bar 1e-30)", w <= 1e-30, f"max {float(w):.1e}")


C0S_SECONDS = 30            # a passing member takes under 3 s (dev runs)


class time_limit:
    def __init__(self, secs):
        self.secs = secs

    def __enter__(self):
        import signal
        signal.signal(signal.SIGALRM, self._raise)
        signal.alarm(self.secs)

    def __exit__(self, *a):
        import signal
        signal.alarm(0)

    @staticmethod
    def _raise(sig, frm):
        raise TimeoutError("time limit")


def check_C0(tags, label):
    PIS = list(sca.PI_REF)
    for tag in tags:
        m = sca.mem(tag)
        rc = sca.anchor_of(m)
        try:
            kc = stock_class(tag)
            got = [float(hs.jetsK(1.0, -Pi, kc.par, kc.tab, 0.0)[0]) for Pi in PIS]
        except ValueError as e:
            check(f"{label}s[{tag}]", "stock class at rho_h + 1: chart rho(Pi) against mpmath at Pi = 1e-4 ... 1e12", False, f"raised {type(e).__name__}: {e}")
            check(f"{label}i[{tag}]", "independent reference: same", False, f"raised {type(e).__name__}: {e}")
            continue
        bg = sca.fs.Bg.__new__(sca.fs.Bg)
        bg.kc, bg.par, bg.tab, bg.kappa, bg.rho_c = kc, kc.par.copy(), kc.tab, kc.kappa, rc
        n0 = len(sca.RESULTS)
        sca._CUR["tag"] = None
        try:
            with time_limit(C0S_SECONDS):
                sca.check_C0(tag, bg, label=f"{label}s[{tag}]")
            RESULTS.append(sca.RESULTS[-1])
        except TimeoutError:
            check(f"{label}s[{tag}]", "stock class at rho_h + 1: chart rho(Pi) against mpmath at Pi = 1e-4 ... 1e12", False,
                  f"no answer in {C0S_SECONDS} s: #310's Newton iteration (static_c1_all.rho_ref) started from the chart's rho does not converge (a chart far from the reference)")
        A, Ap = ellis_mp(m.c)
        ref = rho_reference(A, Ap, m.rh, rc, PIS, got, kscale=1.01 if MUT == "c0_kappa" else 1.0)
        errs = [abs(g_ - float(r)) / abs(float(r) - float(rh)) for g_, (r, rh) in zip(got, ref)]
        w = max(errs)
        check(f"{label}i[{tag}]", f"independent mpmath reference (own code, 40 digits): rho(Pi) relative in rho - rho_h at Pi = 1e-4 ... 1e12 (bar {TOL_CHART:g})", w <= TOL_CHART,
              f"rho_c {rc:.4f}, rho_hi {rho_hi_of(kc):.1f}, max {w:.1e} at Pi = {PIS[int(np.argmax(errs))]:g}")


def check_O1():
    """The chart of main is silent past its table (#310, static_c1_all.md Sec. 3: C0 reads 5.4e-1 and 5.3e-1 at c = -10 and -0.01 with the stock table).
    Meant for SRC = the tree of main (`--only=O1`); on the changed code it fails."""
    for tag, quoted in (("-10", 5.4e-1), ("-0.01", 5.3e-1)):
        m = sca.mem(tag)
        rc = sca.anchor_of(m)
        PIS = list(sca.PI_REF)
        kc = chart_short(tag)
        r = raises(lambda: [hs.jetsK(1.0, -Pi, kc.par, kc.tab, 0.0) for Pi in PIS])
        if r is not None:
            check(f"O1[{tag}]", "chart_short on this tree returns without an error and its rho(Pi) is wrong", False, f"raised {r[:80]}")
            continue
        got = [float(hs.jetsK(1.0, -Pi, kc.par, kc.tab, 0.0)[0]) for Pi in PIS]
        A, Ap = ellis_mp(m.c)
        ref = rho_reference(A, Ap, m.rh, rc, PIS, got)
        w = max(abs(g_ - float(r_)) / abs(float(r_) - float(rh)) for g_, (r_, rh) in zip(got, ref))
        check(f"O1[{tag}]", "chart_short on this tree returns without an error; its rho(Pi) against the independent reference reads the C0 of #310 within a factor 2",
              quoted / 2 <= w <= quoted * 2, f"max {w:.2e}, quoted {quoted:.1e}")


def check_A1():
    tag = "-1.5"
    m = sca.mem(tag)
    A, Ap = ellis_mp(m.c)
    PIS = list(sca.PI_REF)
    for rcv in (1.0, 3.0, m.rh + 1.0):
        kc = hs.KChart(-1.5, pi_max=PI_TOP, rho_c=rcv)
        got = [float(hs.jetsK(1.0, -Pi, kc.par, kc.tab, 0.0)[0]) for Pi in PIS]
        ref = rho_reference(A, Ap, m.rh, rcv, PIS, got)
        w = max(abs(g_ - float(r)) / abs(float(r) - float(rh)) for g_, (r, rh) in zip(got, ref))
        check(f"A1[{rcv:.3f}]", f"c = -1.5, anchor rho_c = {rcv:.4f}: the chart against the independent reference (bar {TOL_CHART:g})", w <= TOL_CHART, f"max {w:.1e}")


def guarded(name, fn, *args):
    try:
        fn(*args)
    except Exception as e:                              # noqa: BLE001
        check(f"{name}!raised", f"{name} ended with an exception", False, f"{type(e).__name__}: {str(e)[:120]}")


def run_check():
    t0 = time.time()
    tags = lambda default: members(default)
    if want("G0"):
        guarded("G0", check_G0)
    if want("G1"):
        guarded("G1", check_G1)
    if want("S1"):
        guarded("S1", check_S1)
    if want("B3"):
        guarded("B3", check_B3)
    if want("R1"):
        guarded("R1", check_R1)
    if want("E1"):
        guarded("E1", check_E1)
    if want("P0"):
        guarded("P0", check_P0)
    if want("C0"):
        guarded("C0", check_C0, tags(FIVE), "C0")
    if want("C0X"):
        guarded("C0X", check_C0, tags([t for t in ALL20 if t not in FIVE]), "C0X")
    if want("A1"):
        guarded("A1", check_A1)
    if ONLY is not None and "O1" in ONLY:
        guarded("O1", check_O1)
    nf = sum(1 for _, ok in RESULTS if not ok)
    print(f"{len(RESULTS)} checks, {nf} failed, {time.time() - t0:.0f} s")
    return 1 if nf else 0


if __name__ == "__main__" and MODE == "check":
    sys.exit(run_check())


# ----------------------------------------------------------------------------------------------------------------------
# the instrument: control (planted queries on the instrumented main) and the table of the users' runs
# ----------------------------------------------------------------------------------------------------------------------
def run_instr_control():
    """On the instrumented main (SRC = the instrument copy): the planted queries of G0 through _solve_delta are counted as beyond exactly when they are."""
    for kind, tag in (("lin", "-1.5"), ("lin", "-1"), ("lin", "-0.5")):
        ch = build(kind, tag, {})
        if ch.tab.shape[0] < 3:
            check(f"I0[{kind}{tag}]", "the chart has the instrument's counter row", False, f"tab shape {ch.tab.shape}")
            continue
        if MUT == "instr_off":
            ch.tab[2, 5] = 1.0
        lo, hi = table_ends(ch.par, ch.tab)
        q = planted_queries(lo, hi)
        for Pi, beyond, name in q:
            lin._solve_delta(Pi, ch.par, ch.tab, 0.0)
        nhi = sum(1 for Pi, b, n in q if b and n.startswith("hi"))
        nlo = sum(1 for Pi, b, n in q if b and n.startswith("lo"))
        nq = sum(1 for Pi, b, n in q if Pi != 0.0)
        got = (int(ch.tab[2, 0]), int(ch.tab[2, 1]), int(ch.tab[2, 2]))
        check(f"I0[{kind}{tag}]", "the instrument counts the planted queries: all, beyond the upper end, beyond the lower end", got == (nq, nhi, nlo), f"counted {got}, planted {(nq, nhi, nlo)}")
    return 1 if any(not ok for _, ok in RESULTS) else 0


def run_report(paths):
    print("| run | charts | queries | beyond the upper end | beyond the lower end | largest Pi / Pi_hi | most negative Pi / Pi_lo |")
    print("|---|---|---|---|---|---|---|")
    tot = [0, 0, 0]
    for p in paths:
        recs = [json.loads(l) for l in open(p) if l.strip()]
        ch = [r for r in recs if "kchart" not in r]
        q = sum(r["queries"] for r in ch)
        bh = sum(r["beyond_hi"] for r in ch)
        bl = sum(r["beyond_lo"] for r in ch)
        used = [r for r in ch if r["queries"] > 0]
        fhi = max((r["Pi_max"] / r["Pi_hi"] for r in used), default=0.0)
        flo = max((r["Pi_min"] / r["Pi_lo"] for r in used), default=0.0)
        tot[0] += q
        tot[1] += bh
        tot[2] += bl
        print(f"| {os.path.basename(p).replace('.instr.jsonl', '')} | {len(ch)} ({len(used)} queried) | {q} | {bh} | {bl} | {fhi:.3g} | {flo:.3g} |")
    print(f"| total | | {tot[0]} | {tot[1]} | {tot[2]} | | |")
    return 1 if (tot[1] or tot[2]) else 0


if __name__ == "__main__" and MODE == "instr_control":
    rc = run_instr_control()
    print(f"{len(RESULTS)} checks, {sum(1 for _, ok in RESULTS if not ok)} failed")
    sys.exit(rc)
if __name__ == "__main__" and MODE == "report":
    sys.exit(run_report(ARGS))


# ----------------------------------------------------------------------------------------------------------------------
# the declared fired sets and the report on stored logs
# ----------------------------------------------------------------------------------------------------------------------
# name -> {check family: number of failing lines}, from the development runs of the mutations (raw folder dev/d3_mut_*.log, dev/d4_mut_anchor_off.log), before the runs of record.
# default_shift's B count is the 40 lines that run_compare prints at most.
DECLARED = {
    "guard_off": {"G0": 5, "G1": 1},
    "guard_hi_off": {"G0": 5, "G1": 1},
    "guard_lo_off": {"G0": 5},
    "guard_tol": {"G0": 5},
    "chart_short": {"S1": 1, "C0s": 2, "C0i": 2},
    "anchor_off": {"S1": 1, "B3": 1, "R1": 1, "E1": 1, "C0s": 5, "C0i": 5, "C0Xs": 14, "C0Xi": 14, "A1": 2},
    "default_shift": {"B": 40, "B3": 1},
    "ulp": {"B": 1},
    "c0_kappa": {"C0i": 5, "C0Xi": 15},
    "p0_wrong": {"P0": 1},
    "instr_off": {"I0": 3},
    "old_on_new": {"O1": 2},
}


def fired_counts(path):
    """the failing lines of a log by check family (the id up to its first bracket or '#')."""
    out = {}
    for line in open(path):
        m = re.match(r"\[FAIL\] (\S+?):", line)
        if m:
            fam = re.split(r"[\[#!]", m.group(1))[0]
            out[fam] = out.get(fam, 0) + 1
    return out


def run_mutations(d, prefix):
    ok = True
    base = os.path.join(d, f"{prefix}base.log")
    if os.path.exists(base):
        fb = fired_counts(base)
        print(f"{'ok ' if not fb else 'BAD'} base: fired {fb}")
        ok &= not fb
    n = 0
    for name, want_ in DECLARED.items():
        path = os.path.join(d, f"{prefix}{name}.log")
        if not os.path.exists(path):
            print(f"MISSING {name}")
            ok = False
            continue
        got = fired_counts(path)
        eq = got == want_
        n += eq
        ok &= eq
        print(f"{'ok ' if eq else 'BAD'} {name}: fired {got}" + ("" if eq else f"; declared {want_}"))
    print(f"{n} of {len(DECLARED)} mutations fire the declared set")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# the reruns of the users' checks: main (instrumented) against the change, from the logs and caches of a raw folder
# ----------------------------------------------------------------------------------------------------------------------
def _norm(line):
    line = re.sub(r"cache_(base|new)", "cache_X", line)
    line = re.sub(r"\"[a-z_]*(_s|secs)\": [0-9.e+-]+", "<t>", line)
    return re.sub(r"\d+(\.\d+)? ?s\b", "<t>", line.rstrip())


def _slurp(path):
    return open(path).read() if os.path.exists(path) else None


def run_reruns(raw, labels):
    """per label: exit codes and seconds of RAW/base/<label> and RAW/new/<label>, the log lines after removing timings and the cache directory name, the [pass]/[FAIL] lines."""
    print("| run | exit base | exit new | s base | s new | log lines | equal after timings | verdict lines pass/FAIL | verdicts equal |")
    print("|---|---|---|---|---|---|---|---|---|")
    bad = 0
    for lab in labels:
        rd = {k: [_slurp(f"{raw}/{k}/{lab}.{e}") for e in ("rc", "sec", "log")] for k in ("base", "new")}
        if any(x is None for v in rd.values() for x in v):
            print(f"| {lab} | missing | | | | | | | |")
            bad += 1
            continue
        A = [_norm(x) for x in rd["base"][2].splitlines()]
        B = [_norm(x) for x in rd["new"][2].splitlines()]
        if MUT == "rerun_flip":
            B = [x.replace("[pass]", "[FAIL]", 1) if x.startswith("[pass]") and i == next(j for j, y in enumerate(B) if y.startswith("[pass]")) else x for i, x in enumerate(B)]
        eq = sum(1 for a, b in zip(A, B) if a == b)
        vs = [[(m.group(2), m.group(1)) for m in (re.match(r"\[(pass|FAIL)\] (\S+?):", x) for x in L) if m] for L in (A, B)]
        npass = sum(1 for _, v in vs[0] if v == "pass")
        ok = vs[0] == vs[1] and rd["base"][0].strip() == rd["new"][0].strip() and len(A) == len(B) and eq == len(A)
        bad += not ok
        print(f"| {lab} | {rd['base'][0].strip()} | {rd['new'][0].strip()} | {rd['base'][1].strip()} | {rd['new'][1].strip()} | {len(A)} / {len(B)} | {eq} | {npass}/{len(vs[0]) - npass} | {'yes' if ok else 'NO'} |")
    return 1 if bad else 0


def _same(a, b):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        return a.shape == b.shape and a.dtype == b.dtype and a.tobytes() == b.tobytes()
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return type(a) == type(b) and len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, float):
        return isinstance(b, float) and (a == b or (a != a and b != b))
    return a == b


def run_caches(pairs):
    """each npz of the first directory against the same name in the second, array by array, byte for byte; pairs: DIRA DIRB [DIRA DIRB ...]"""
    bad = 0
    print("| cache (base against new) | files | byte-identical |")
    print("|---|---|---|")
    for da, db in zip(pairs[::2], pairs[1::2]):
        n = same = 0
        for fn in sorted(os.listdir(da)):
            n += 1
            pb = os.path.join(db, fn)
            if not os.path.exists(pb):
                continue
            if fn.endswith(".npz"):
                x, y = np.load(os.path.join(da, fn), allow_pickle=True), np.load(pb, allow_pickle=True)
                y = {k: np.array(y[k]) for k in y.files}
                if MUT == "cache_ulp" and n == 1:
                    k0 = next(k for k in y if y[k].dtype == np.float64 and y[k].size and k not in ("wall",))
                    y[k0].flat[0] = np.nextafter(y[k0].flat[0], np.inf)
                same += x.files == list(y) and all(_same(x[k], y[k]) for k in x.files if k not in ("wall", "walls", "t_wall", "secs"))
            else:
                import pickle
                x, y = pickle.load(open(os.path.join(da, fn), "rb")), pickle.load(open(pb, "rb"))
                if isinstance(x, dict):
                    x = {k: v for k, v in x.items() if k not in ("wall", "walls", "t_wall", "secs")}
                    y = {k: v for k, v in y.items() if k not in ("wall", "walls", "t_wall", "secs")}
                same += _same(x, y)
        bad += n != same or n == 0
        print(f"| {os.path.basename(da)} | {n} | {same} |")
    return 1 if bad else 0


if __name__ == "__main__" and MODE == "reruns":
    sys.exit(run_reruns(ARGS[0], ARGS[1:]))
if __name__ == "__main__" and MODE == "caches":
    sys.exit(run_caches(ARGS))


if __name__ == "__main__" and MODE == "mutations":
    sys.exit(run_mutations(ARGS[0], ARGS[1]))
