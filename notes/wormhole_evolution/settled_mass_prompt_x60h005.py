#!/usr/bin/env python3
"""#481: G's last-trapped-stretch mass on X = 60 at h = 0.005 (#394's driver and #396's reader, imported unchanged).

    python3 settled_mass_prompt_x60h005.py root    --out=DIR --B=0.2 [--h=0.005] --pts=FILE[,FILE] --bracket=FILE    #394's `--i382` input: X = 30 rows and the X = 30 fine edge
    python3 settled_mass_prompt_x60h005.py x60 CMD ... [--minfree=25]                                               #394's command under the memory guard
    python3 settled_mass_prompt_x60h005.py gap CMD ... [--minfree=25]                                               #396's command under the memory guard
    python3 settled_mass_prompt_x60h005.py x30 --raw=ROOT --B=0.2 [--h=0.005] --from=FILE                                  #394's `standin`: the X = 30 reader on this machine at every A of FILE (a stored points file)
    python3 settled_mass_prompt_x60h005.py xm --raw=ROOT --B=0.2 [--h=0.005] --other=FILE[,FILE]                    this machine's X = 30 rows against another machine's stored rows at the same A (report)
    python3 settled_mass_prompt_x60h005.py planted [--mutate=NAME]                                                   the planted checks of the new code (no stored data)
    python3 settled_mass_prompt_x60h005.py detail [--raw=I481-dh610] [--h=0.005]                                       report, no bar: edges, K9's interleaved records, G6H by source and decade, steps of M_max, cost
    python3 settled_mass_prompt_x60h005.py analyze --raw=I481-dh610 --i382=DIR [--h=0.005] [--href=0.01] [--dev] [--noplanted] [--parts=g396,x394,new] [--mutate=NAME] [--out=DIR]

Memory guard: before every X = 60 evolution the process waits until MemAvailable >= minfree x (N / 12000)^2 GB (25 GB at X = 60, h = 0.005). It never stops or kills anything.
`analyze` builds a series root in a temporary folder (#396's series; I470-win's three in place of #396's of the same grid; this issue's X = 60 series), then runs: g396 = #396's
`analyze_cmd` unchanged on that root with the two new grids added (G0 planted, G1, G3, the verdict table, G5, G6, G7); x394 = #394's `analyze_cmd` groups logic, reads, bisect, shift on
the new X = 60 points at h; new = this script's checks D1, G5X, G5X396, G6H, G7H and the planted PX481a-d. Rules, bars and mutations are in the raw README (I481-dh610), declared before
any X = 60 record at h = 0.005. Exit code 1 if a gated check fails.
"""
import collections
import json
import math
import os
import shutil
import sys
import tempfile
import time

for _a in sys.argv[1:]:                                        # PROMPT_GAP_EXTRA must be set before #396's module is imported
    if _a.startswith("--extra="):
        os.environ["PROMPT_GAP_EXTRA"] = _a.split("=", 1)[1]
os.environ.setdefault("PROMPT_GAP_EXTRA", "I481-dh610,I470-win")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import settled_mass_prompt_x60 as x                           # noqa: E402
import settled_mass_prompt_gap as g                           # noqa: E402
sys.argv = _argv

F, pl, np = x.F, x.pl, x.np
MUT = None
H, HREF = 0.005, 0.01                                          # the fine h of this issue and #396's X = 60 h
BS = (0.175, 0.2)
NEW470 = ("X30_B0.175_h0.005", "X30_B0.2_h0.005", "X30_B0.155_h0.01")          # I470-win's series, in place of #396's of the same grid (#470's script)
MINFREE_GB = 25.0                                              # MemAvailable needed to start an X = 60 point at h = 0.005 (Nathan, 2026-11-29)
DEPTH_BAR = 2e-13                                              # D1: the verdict series reaches d <= this (I470-win README's bar; the issue asks for 1e-13)
WIN_RATIO = 3.0                                                # G5X: the d_lo of the two windows agree within this factor
H_AGREE = g.DEC["h_agree"]                                     # G5X: M_gap of the two h agree to this fraction (#396's G5 bar)
GAM_AGREE = 0.02                                               # G5X: exponents agree to this (#396's G5 bar)


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# memory guard
# --------------------------------------------------------------------------------------------------------------------
def meminfo_gb(key="MemAvailable"):
    with open("/proc/meminfo") as f:
        for ln in f:
            if ln.startswith(key + ":"):
                return int(ln.split()[1]) / 1048576.0
    return float("inf")


def install_guard(minfree):
    orig = F.member_at

    def guarded(B, h, A, X=30.0):
        need = minfree * (X / h / 12000.0) ** 2
        t0, last = time.time(), 0.0
        while need > 1.0 and meminfo_gb() < need:
            if time.time() - last > 600.0:
                print(f"  memory guard: MemAvailable {meminfo_gb():.1f} GB < {need:.1f} GB, waiting since {time.time() - t0:.0f} s (X {X:g}, h {h:g}, A {A!r})", flush=True)
                last = time.time()
            time.sleep(20.0)
        return orig(B, h, A, X)
    F.member_at = guarded


def run_inner(mod, rest):
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in rest[1:])
    install_guard(float(o.get("minfree", MINFREE_GB)))
    sys.argv = [mod.__file__] + rest
    mod.main()


# --------------------------------------------------------------------------------------------------------------------
# the X = 30 input of #394's driver (`--i382`): stored rows and the X = 30 fine edge
# --------------------------------------------------------------------------------------------------------------------
def root_cmd(o):
    out, B, h = o["out"], float(o["B"]), float(o.get("h", H))
    rows, seen = [], set()
    for p in o["pts"].split(","):
        for ln in open(p):
            if not ln.strip():
                continue
            r = json.loads(ln)
            if r.get("mutation") is not None or r.get("X", 30.0) != 30.0 or r["A"] in seen:
                continue
            seen.add(r["A"])
            rows.append(r)
    dp = os.path.join(out, "points", f"B{B:g}_h{h:g}.jsonl")
    db = os.path.join(out, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
    if os.path.exists(dp) or os.path.exists(db):
        raise SystemExit(f"{dp} or {db} exists; not overwritten")
    os.makedirs(os.path.dirname(dp), exist_ok=True)
    os.makedirs(os.path.dirname(db), exist_ok=True)
    with open(dp, "w") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")
    shutil.copy(o["bracket"], db)
    j = json.load(open(db))
    lab = {}
    for r in rows:
        lab[r["label"]] = lab.get(r["label"], 0) + 1
    print(f"root {out}: B {B:g} h {h:g}: {len(rows)} X = 30 rows ({lab}) from {o['pts']}; bracket {o['bracket']}: ET end {j['lo']!r}, not-ET end {j['hi']!r}, width {j['width']:.3e}")


def read_rows(paths):
    rows = []
    for p in paths:
        for ln in open(p):
            if ln.strip():
                r = json.loads(ln)
                if r.get("mutation") is None and r.get("X", 30.0) == 30.0:
                    rows.append(r)
    return rows


def x30_cmd(o):
    """The X = 30 reader of #394 (`standin_cmd`, the member of #382 at X = 30) at every distinct A of the stored points file(s) `from`, written to raw/points/B<B>_h<h>.jsonl."""
    B, h = float(o["B"]), float(o.get("h", H))
    As = list(dict.fromkeys(r["A"] for r in read_rows(o["from"].split(","))))
    install_guard(float(o.get("minfree", MINFREE_GB)))
    x.standin_cmd(o["raw"], B, h, As)


def xm_cmd(o):
    """Report: this machine's X = 30 rows (raw/points/B<B>_h<h>.jsonl standin rows and raw/points/X30_B<B>_h<h>.jsonl fine30 rows) against another machine's rows at the same A
    (label, end, stretch list), by distance to this machine's X = 30 fine edge."""
    B, h, raw = float(o["B"]), float(o.get("h", H)), o["raw"]
    mine = {r["A"]: r for r in read_rows([os.path.join(raw, "points", f"B{B:g}_h{h:g}.jsonl"), os.path.join(raw, "points", f"X30_B{B:g}_h{h:g}.jsonl")])}
    oth = {r["A"]: r for r in read_rows(o["other"].split(","))}
    fj = json.load(open(os.path.join(raw, "bisect", f"X30_B{B:g}_h{h:g}_fine.json")))
    edge = 0.5 * (fj["lo"] + fj["hi"])
    com = sorted(set(mine) & set(oth), key=lambda A: abs(edge - A))
    bad = [A for A in com if mine[A]["label"] != oth[A]["label"] or mine[A].get("stretches") != oth[A].get("stretches")]
    print(f"xm B {B:g} h {h:g}: this machine's {len(mine)} X = 30 rows, the other machine's {len(oth)}, {len(com)} at the same A, {len(bad)} differ in label or stretch list; this machine's fine edge {edge!r} (width {fj['width']:.2e})")
    print(f"  {'dist to edge':>13} {'this machine':<6} {'other':<6}  stretches (this machine | other)")
    for A in bad:
        a, b_ = mine[A], oth[A]
        print(f"  {edge - A:>13.4e} {a['label']:<6} {b_['label']:<6}  {a.get('stretches')} | {b_.get('stretches')}")
    nearest = [A for A in com if abs(edge - A) <= 1e-13]
    print(f"  within 1e-13 of the edge: {len(nearest)} common rows, {sum(1 for A in nearest if A in bad)} differ; beyond: {len(com) - len(nearest)} common rows, {sum(1 for A in bad if abs(edge - A) > 1e-13)} differ")


# --------------------------------------------------------------------------------------------------------------------
# G5X: the two h on a common window
# --------------------------------------------------------------------------------------------------------------------
def g5x(dr, mr, df, mf):
    """Reference-h series (dr, mr) against the fine-h series (df, mf) on the common window d >= max of the two smallest d: each restricted series goes through #396's `series_test`.
    ok: same outcome; M_gap within H_AGREE of their mean (the exponents within GAM_AGREE if POWER); both restricted series meet the coverage; their d_lo agree within WIN_RATIO."""
    dr, mr, df, mf = (np.asarray(v, float) for v in (dr, mr, df, mf))
    dc = (min if mut("win_min") else max)(dr.min(), df.min())
    kr, kf = dr >= dc * (1 - 1e-9), df >= dc * (1 - 1e-9)
    tr, tf = g.series_test(dr[kr], mr[kr]), g.series_test(df[kf], mf[kf])
    if tr["outcome"] == "none" or tf["outcome"] == "none":
        return dict(ok=False, why="too few points in the common window", tr=tr, tf=tf, dc=float(dc))
    same = tr["outcome"] == tf["outcome"]
    dm = abs(tr["M_gap"] - tf["M_gap"]) / (0.5 * (tr["M_gap"] + tf["M_gap"]))
    dg = abs(tr["gam6"] - tf["gam6"])
    if tr["outcome"] == "power" and same:
        ok_m = dg <= GAM_AGREE
    else:
        ok_m = True if mut("no_mgap") else dm <= H_AGREE
    ratio = max(tr["d_lo"], tf["d_lo"]) / min(tr["d_lo"], tf["d_lo"])
    ok = bool(same and ok_m and tr["ok_cov"] and tf["ok_cov"] and ratio <= WIN_RATIO)
    return dict(ok=ok, same=same, dm=dm, dg=dg, ratio=float(ratio), dc=float(dc), tr=tr, tf=tf, n=(int(kr.sum()), int(kf.sum())))


def g5x_text(r):
    if "same" not in r:
        return r["why"]
    tr, tf = r["tr"], r["tf"]
    return (f"outcomes {tr['outcome']} (h {HREF:g}), {tf['outcome']} (h {H:g}); M_gap {tr['M_gap']:.4f}, {tf['M_gap']:.4f} (rel diff {r['dm']:.4f}); gam6 {tr['gam6']:+.4f}, {tf['gam6']:+.4f}; "
            f"kappa6 {tr['kappa6']:+.5f}, {tf['kappa6']:+.5f}; S1 {tr['s1']:.3f}, {tf['s1']:.3f}; window d_lo {tr['d_lo']:.3e}, {tf['d_lo']:.3e} (ratio {r['ratio']:.2f}), "
            f"n {r['n'][0]}, {r['n'][1]}, coverage {tr['ok_cov']}, {tf['ok_cov']}")


def g5_396(ta, tb):
    """#396's G5 on the two series with their own windows (outcome, then M_gap for LIMIT or the exponent for POWER)."""
    same = ta["outcome"] == tb["outcome"]
    if ta["outcome"] == "limit" and same:
        return bool(abs(ta["M_gap"] - tb["M_gap"]) / (0.5 * (ta["M_gap"] + tb["M_gap"])) <= H_AGREE)
    if ta["outcome"] == "power" and same:
        return bool(abs(ta["gam6"] - tb["gam6"]) <= GAM_AGREE)
    return bool(same)


def depth_ok(dlo):
    return bool(dlo * (10.0 if mut("depth_x10") else 1.0) <= DEPTH_BAR)


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
RES = []


def chk(cid, text, ok, detail="", gate=True):
    RES.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def planted_series(rng, d_lo, scale=1.0, per_dec=6, d_hi=1e-2):
    """Planted PS8 law of #396: M = 0.5 - 0.02 ln(d / 1e-9), noise 2e-3 (relative), per_dec log-spaced points per decade from d_lo to d_hi, times `scale`."""
    n = int(round(per_dec * math.log10(d_hi / d_lo)))
    d = d_lo * 10.0 ** (np.arange(n + 1) / per_dec + rng.uniform(0, 0.2 / per_dec, n + 1))
    d = d[d <= d_hi]
    m = (0.5 - 0.02 * np.log(d / 1e-9)) * np.exp(2e-3 * rng.standard_normal(len(d))) * scale
    return d, m


def planted_cmd():
    """PX481a-d: the new code on planted series with a known answer (no stored data, no evolution)."""
    rng = np.random.default_rng(481)
    dr, mr = planted_series(rng, 1e-13)
    df, mf = planted_series(rng, 1e-13)
    r = g5x(dr, mr, df, mf)
    chk("PX481a", "planted PS8 law (M = 0.5 - 0.02 ln(d / 1e-9)), both series from d = 1e-13: G5X passes (LOG, LOG, M_gap equal to 1 %)",
        r["ok"] and r["tr"]["outcome"] == "log" and r["dm"] < 0.01, g5x_text(r))
    dr, mr = planted_series(rng, 5e-13)
    r = g5x(dr, mr, df, mf)
    chk("PX481b", "planted PS8 law, the reference series from 5e-13 and the fine one from 1e-13: G5X restricts both to d >= 5e-13 and passes with equal windows (ratio <= 3)",
        r["ok"] and abs(r["dc"] - dr.min()) < 1e-30 and r["ratio"] <= WIN_RATIO, g5x_text(r))
    df2, mf2 = planted_series(rng, 1e-13, scale=1.2)
    r = g5x(dr, mr, df2, mf2)
    chk("PX481c", "planted: the fine series 20 % above the reference: G5X fails (M_gap differs by 0.18, bar 0.05)", not r["ok"] and r["dm"] > 0.1, g5x_text(r))
    chk("PX481d", "planted: a series reaching d = 1e-13 passes D1 and one reaching d = 5e-12 fails it (bar 2e-13)", depth_ok(1e-13) and not depth_ok(5e-12), f"{depth_ok(1e-13)}, {depth_ok(5e-12)}")


# --------------------------------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------------------------------
def build_root(dev, h):
    R = pl.RAWROOT
    root = tempfile.mkdtemp(prefix="x60h005_")
    os.makedirs(os.path.join(root, "series"))

    def cp(src, name):
        shutil.copy(os.path.join(R, src, "series", name + ".jsonl"), os.path.join(root, "series", name + ".jsonl"))
    if dev:
        cp("I396-mac", "X60_B0.2_h0.01")
        for X in (30, 60):
            p = os.path.join(R, "I481-dh610", "dev", "series", f"X{X}_B0.2_h{h:g}.jsonl")
            if os.path.exists(p):
                shutil.copy(p, os.path.join(root, "series", f"X{X}_B0.2_h{h:g}.jsonl"))
        grids = [(0.2, HREF, 60.0), (0.2, h, 60.0), (0.2, h, 30.0)]
        return root, grids, (0.2,)
    for f in sorted(os.listdir(os.path.join(R, "I396-mac", "series"))):
        cp("I396-mac", f[:-6])
    for n in NEW470:
        cp("I470-win", n)
    for B in BS:
        cp("I481-dh610", f"X60_B{B:g}_h{h:g}")
    grids = list(g.GRIDS) + [(B, h, 60.0) for B in BS]
    return root, grids, BS


def table_cmd(G, B, h):
    """The two h side by side by decade of d (supplementary, no bar): median M_max of each series in [10^k, 10^(k+1)) and their ratio."""
    a, b_ = G.get(g.series_name(B, HREF, 60.0)), G.get(g.series_name(B, h, 60.0))
    if not a or not b_:
        return
    da, ma, db, mb = (np.array(v) for v in (a["d"], a["M_max"], b_["d"], b_["M_max"]))
    lo = math.floor(math.log10(max(da.min(), db.min())))
    print(f"  B {B:g}: M_max by decade of d, X = 60 (median; n)", flush=True)
    print(f"  {'decade':>10} {'h ' + format(HREF, 'g'):>16} {'h ' + format(h, 'g'):>16} {'difference':>11}", flush=True)
    for k in range(lo, -1):
        sa = (da >= 10.0 ** k) & (da < 10.0 ** (k + 1))
        sb = (db >= 10.0 ** k) & (db < 10.0 ** (k + 1))
        if not sa.any() and not sb.any():
            continue
        ca = f"{np.median(ma[sa]):.4f} ({int(sa.sum())})" if sa.any() else "-"
        cb = f"{np.median(mb[sb]):.4f} ({int(sb.sum())})" if sb.any() else "-"
        df_ = f"{np.median(mb[sb]) - np.median(ma[sa]):+.4f}" if sa.any() and sb.any() else "-"
        print(f"  {'1e' + str(k):>10} {ca:>16} {cb:>16} {df_:>11}", flush=True)


def analyze_cmd(raw_name, o):
    global H, HREF
    h, href = float(o.get("h", H)), float(o.get("href", HREF))
    H, HREF = h, href
    dev = "dev" in o
    parts = o.get("parts", "g396,x394,new").split(",")
    out = o.get("out") or tempfile.mkdtemp(prefix="x60h005_out_")
    os.makedirs(out, exist_ok=True)
    root, grids, bs = build_root(dev, h)
    g.MUT = x.MUT = F.MUT = pl.MUT = MUT
    x.b.MUT = None
    g.GRIDS = grids
    print(f"settled_mass_prompt_x60h005.py analyze: root {root}, EXTRA {g.EXTRA}, h {h:g}, href {href:g}, grids {grids}, parts {parts}, mutation {MUT}", flush=True)
    rc = 0
    if "g396" in parts or "new" in parts:
        print("== #396's analysis, unchanged, on the root", flush=True)
        rc_g = g.analyze_cmd(root, ("noplanted" not in o) and "g396" in parts and not dev, out)
        rc |= rc_g if "g396" in parts else 0
    G = json.load(open(os.path.join(out, f"analysis_{MUT or 'real'}.json")))["grids"] if ("g396" in parts or "new" in parts) else {}
    if "x394" in parts:
        print("== #394's checks (logic, reads, bisect, shift) on the X = 60 points at h", flush=True)
        x.TOL_FINE = 1e-14
        rawdir = os.path.join(pl.RAWROOT, raw_name)
        rc |= x.analyze_cmd(rawdir, bs, h, o["i382"], False, ("logic", "reads", "bisect", "shift"))
    if "new" in parts:
        print("== this issue's checks", flush=True)
        if "noplanted" not in o:
            planted_cmd()
        for B in bs:
            nf, nr = g.series_name(B, h, 60.0), g.series_name(B, href, 60.0)
            gf, gr = G.get(nf), G.get(nr)
            if not gf:
                chk(f"D1.B{B:g}", f"series {nf} exists", False, "no series")
                continue
            tf = gf["tests"]["M_max"]
            dlo = tf.get("d_lo", float("inf"))
            chk(f"D1.B{B:g}", f"{nf}: the verdict series reaches d <= {DEPTH_BAR:g}", depth_ok(dlo), f"d_lo {dlo:.3e}, {tf['n']} included points, excluded {gf['excluded']}")
            if not gr:
                continue
            dm, mm = list(gf["d"]), list(gf["M_max"])
            if mut("hx_shift"):
                mm = [v * 1.2 for v in mm]
            r = g5x(gr["d"], gr["M_max"], dm, mm)
            chk(f"G5X.B{B:g}", f"B = {B:g}, X = 60: h = {href:g} and h = {h:g} on the common window agree (same outcome, M_gap to {H_AGREE:g}, coverage, windows within {WIN_RATIO:g})", r["ok"], g5x_text(r))
            ta = gr["tests"]["M_max"]
            tb = dict(tf, M_gap=tf["M_gap"] * (1.2 if mut("hx_shift") else 1.0))
            chk(f"G5X396.B{B:g}", f"B = {B:g}, X = 60: #396's G5 on the two series with their own windows (d_lo {ta['d_lo']:.3e}, {tf['d_lo']:.3e})", g5_396(ta, tb),
                f"outcomes {ta['outcome']}, {tf['outcome']}; M_gap {ta['M_gap']:.4f}, {tf['M_gap']:.4f}", gate=False)
            ra = {r_["A"]: r_ for r_ in g.mutated_rows(root, B, h, 30.0) if "M_start" in r_}
            rb = {r_["A"]: r_ for r_ in g.mutated_rows(root, B, h, 60.0) if "M_start" in r_}
            com = [A for A in ra if A in rb and ra[A]["x_end"] < 29.0]
            n_eq = sum(1 for A in com if abs(ra[A]["M_start"] - rb[A]["M_start"]) <= 1e-12 * ra[A]["M_start"] and ra[A]["x_start"] == rb[A]["x_start"])
            if com:
                chk(f"G6H.B{B:g}", f"h = {h:g}: X = 30 and X = 60 give the same start of the last stretch (x+ and M_start, 1e-12) at the common A, where the X = 30 stretch ends before x+ = 29",
                    n_eq == len(com), f"{n_eq} of {len(com)} common points", gate=False)
            g30 = G.get(g.series_name(B, h, 30.0))
            if g30 and g30["tests"]["M_max"]["n"] >= 3 and tf["n"] >= 3:
                chk(f"G7H.B{B:g}", f"h = {h:g}: X = 30 and X = 60 give the same outcome on M_max", g30["tests"]["M_max"]["outcome"] == tf["outcome"],
                    f"{g30['tests']['M_max']['outcome']} (X 30), {tf['outcome']} (X 60)", gate=False)
            table_cmd(G, B, h)
    bad = sorted({c[0] for c in RES if not c[1] and c[2]})
    print(f"\nanalyze (this script's checks): {len(RES)} checks, failed {bad}; mutation {MUT}; exit {int(rc != 0 or bool(bad))}", flush=True)
    json.dump(pl.jd(dict(checks=RES, mutation=MUT, h=h, href=href)), open(os.path.join(out, f"analysis481_{MUT or 'real'}.json"), "w"), indent=1)
    return 1 if (rc or bad) else 0


def detail_cmd(o):
    """Report, no bar: the edge brackets of both machines, the records K9 flags, G6H by source of the X = 30 row and by decade of d, the steps of M_max in d at the two h, and the cost of the reads."""
    h = float(o.get("h", H))
    raw = os.path.join(pl.RAWROOT, o.get("raw", "I481-dh610"))
    root, _, bs = build_root(False, h)
    for B in bs:
        print(f"== B {B:g}, h {h:g}")
        mid = {}
        for X, folder in ((30, "I470-win"), (30, "I481-dh610"), (60, "I481-dh610")):
            p = os.path.join(pl.RAWROOT, folder, "bisect", f"X{X}_B{B:g}_h{h:g}_fine.json")
            if os.path.exists(p):
                j = json.load(open(p))
                mid[(X, folder)] = 0.5 * (j["lo"] + j["hi"])
                print(f"  edge bracket X = {X}, {folder}: [{j['lo']!r}, {j['hi']!r}], width {abs(j['hi'] - j['lo']):.3e}")
        if (30, "I470-win") in mid and (30, "I481-dh610") in mid:
            print(f"  X = 30 midpoint, I481-dh610 minus I470-win: {mid[(30, 'I481-dh610')] - mid[(30, 'I470-win')]:+.3e}")
        rows = [json.loads(ln) for ln in open(os.path.join(raw, "points", f"X60_B{B:g}_h{h:g}.jsonl")) if ln.strip()]
        edge, width, _ = g.edge_of(B, h, 60.0)
        cap = rows[0]["ps"] if rows[0].get("ps") else 1e9
        seq = sorted({r["A"]: r for r in rows if r["A"] <= cap}.values(), key=lambda r: -r["A"])
        first = next(r for r in seq if r["label"] != "ET")
        print(f"  K9: the highest not-ET record {first['tag']} ({first['label']}) is at d = {edge - first['A']:+.3e} ({(edge - first['A']) / width:+.1f} bracket widths of {width:.3e})")
        by_tag = {r["tag"]: r for r in seq}
        for t in x.mono_violations(rows, cap):
            print(f"    ET below it: {t} ({by_tag[t].get('role')}) at d = {edge - by_tag[t]['A']:+.3e} ({(edge - by_tag[t]['A']) / width:+.1f} widths)")
        ra = {r["A"]: r for r in g.mutated_rows(root, B, h, 30.0) if "M_start" in r}
        rb = {r["A"]: r for r in g.mutated_rows(root, B, h, 60.0) if "M_start" in r}
        com = [A for A in ra if A in rb and ra[A]["x_end"] < 29.0]

        def same(A):
            return abs(ra[A]["M_start"] - rb[A]["M_start"]) <= 1e-12 * ra[A]["M_start"] and ra[A]["x_start"] == rb[A]["x_start"]
        print(f"  G6H: {len(com)} common A where the X = 30 stretch ends before x+ = 29, {sum(1 for A in com if same(A))} equal (x+ and M_start to 1e-12); the X = 30 rows come from {dict(collections.Counter(ra[A]['src'] for A in com))}")
        print("    decade of d    n  differ  max |x+ start 30 - 60|  max rel |M_start 30 - 60|   X = 30 source of the differing rows")
        for k in sorted({math.floor(math.log10(ra[A]["dist"])) for A in com}):
            S = [A for A in com if math.floor(math.log10(ra[A]["dist"])) == k]
            D = [A for A in S if not same(A)]
            print(f"    1e{k:<4d}      {len(S):3d}  {len(D):4d}  {max(abs(ra[A]['x_start'] - rb[A]['x_start']) for A in S):22.3f}  "
                  f"{max(abs(ra[A]['M_start'] - rb[A]['M_start']) / ra[A]['M_start'] for A in S):22.1e}   {dict(collections.Counter(ra[A]['src'] for A in D))}")
        for hh in (HREF, h):
            rr = sorted((r for r in g.mutated_rows(root, B, hh, 60.0) if "M_max" in r and r.get("label") in ("RC", "LTd")), key=lambda r: r["dist"])
            for a, b_ in zip(rr, rr[1:]):
                if abs(b_["M_max"] - a["M_max"]) > 0.01 and b_["dist"] < 1.05 * a["dist"]:
                    print(f"  step of M_max at h = {hh:g}: d {a['dist']:.4e} M_max {a['M_max']:.4f} ({a['tag']}, {a['label']}) to d {b_['dist']:.4e} M_max {b_['M_max']:.4f} ({b_['tag']}, {b_['label']})")
        ps_ = rows[0].get("ps")
        cut = sorted((inc[2], r) for r in g.mutated_rows(root, B, h, 60.0) for inc in [g.included(r, edge, ps_, width)] if inc[1] == "floor")
        print(f"  rows read below d_floor (cut by the floor, not by `end`): {len(cut)}; d, label, M_max, M_start, x+ start, bracket widths: "
              + "; ".join(f"{d:.2e} {r['label']} {r['M_max']:.4f} {r['M_start']:.4f} {r['x_start']:.3f} ({d / width:.1f})" for d, r in cut))
        sr = [r for r in g.mutated_rows(root, B, h, 60.0) if "secs" in r]
        for name, rs in (("records (points file)", rows), ("series reads", sr)):
            sec = [r["secs"] for r in rs if r.get("secs")]
            mem = [r["maxrss_MB"] for r in rs if r.get("maxrss_MB")]
            print(f"  X = 60 {name}: {len(rs)}, secs median {np.median(sec):.1f} max {max(sec):.1f} sum {sum(sec) / 3600:.2f} h, peak RSS max {max(mem) / 1024:.2f} GiB ({max(mem) / 1000:.2f} GB)")


def main():
    global MUT
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    rest = sys.argv[2:]
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    if cmd == "x60":
        run_inner(x, rest)
    elif cmd == "gap":
        run_inner(g, rest)
    elif cmd == "root":
        root_cmd(o)
    elif cmd == "x30":
        x30_cmd(o)
    elif cmd == "xm":
        xm_cmd(o)
    elif cmd == "planted":
        g.MUT = MUT
        planted_cmd()
        sys.exit(1 if any(not c[1] and c[2] for c in RES) else 0)
    elif cmd == "detail":
        detail_cmd(o)
    elif cmd == "analyze":
        sys.exit(analyze_cmd(o.get("raw", "I481-dh610"), o))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
