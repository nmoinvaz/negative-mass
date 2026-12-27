"""Why the two DP5 tolerances of conical_kappa_ends.py end a continuation at different places on some records (#203).

One continuation of one record at one (rtol, digits), from the same crossing state as the run of record, printing
  - the label, the end (eta_e, F_e), accepted, rejected and complex-root steps, the smallest relative gap to another root and where, the time;
  - the accepted steps per decade of distance below the crossing (in units of d0) and the smallest step in each decade;
  - the rank of the followed root among the three (by real part) at each accepted step: a change is a hop to another root;
  - at the stored distances below the crossing (CAPS, in d0) the state it passes, and the end of the crate's walkstate (order 30) from that state.
Run from this directory (about 2 to 25 minutes each):
  python3 conical_kappa_ends_rtolcheck.py FI:C RTOL [DIGITS [CAP]] > out.txt
and the records where the two tolerances of the run of record end in different places, with their steps:
  python3 conical_kappa_ends_rtolcheck.py --list ROWS_A.jsonl,ROWS_B.jsonl > rtol_disagreements.md
and the amended runs of the six records (12.6) against their B references, in the folder REFDIR of the reference outputs:
  python3 conical_kappa_ends_rtolcheck.py --bar ROWS_AMENDED.jsonl REFDIR > bar.md
and the 20 records drawn for the 1e-14 runs of 12.8 (subset b), as markdown or as the --only list:
  python3 conical_kappa_ends_rtolcheck.py --subset [--only]
and the records of subset (a) of 12.8 in the rows of the rtol 1e-12 pass, and the first crossings of the two tolerances compared (each fires on its mutation: --mutate=bound, no-cross, edge, near for --subset-a and --mutate=shift for --first-cross):
  python3 conical_kappa_ends_rtolcheck.py --subset-a ROWS_1E12.jsonl
  python3 conical_kappa_ends_rtolcheck.py --first-cross ROWS_A.jsonl,ROWS_B.jsonl
and the F_inf = 2 records of the rtol 1e-12 pass against the F_inf = -2 records at -C, the mirror (F, F', F'') -> (-F, -F', -F'') at the same eta (--mutate=mirror shifts one value, --mutate=count one count):
  python3 conical_kappa_ends_rtolcheck.py --mirror ROWS_1E12.jsonl[,MORE.jsonl] [RTOL]
and the amended runs at rtol 1e-12 of the six records of 12.8 in the rows of the pass against the rows of their first runs (--mutate=identity changes one digit):
  python3 conical_kappa_ends_rtolcheck.py --identity ROWS_1E12.jsonl ROWS_AMENDED_SIX.jsonl
and the runs of one or more records side by side (each run prints a RESULT line), with the runs whose ends agree within END_TOL grouped:
  python3 conical_kappa_ends_rtolcheck.py --compare OUT1.txt,OUT2.txt,... > rtol_compare.md
"""
import json
import os
import random
import re
import sys

_argv, sys.argv = sys.argv, [sys.argv[0]]
import conical_kappa_ends as ke  # noqa: E402

sys.argv = _argv

CAPS = (100, 1000, 10000, 100000, 300000)


def listing(paths):
    mpm = ke.mp()
    rows = ke.read_rows(paths)
    bad = [r for r in rows.values() if not r["agree_rtol"]]
    print(f"rows {len(rows)}, the two tolerances end in different places on {len(bad)}\n")
    print("| index | F_inf | C | #207 | rtol 1e-12: end | below the crossing | accepted | rejected | rtol 1e-14: end | below the crossing | accepted | rejected | seconds | difference (eta, F) | crate from the rtol 1e-12 state |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(bad, key=lambda r: r["index"]):
        ek = mpm.mpf(r["eta_kappa"])
        o1, o2 = r["cont"], r["cont_rtol14"]
        crate = {True: "agrees", False: "disagrees", None: "not applicable"}[r["agree_crate"]]
        cells = []
        for o in (o1, o2):
            kind = o["end_label"] + (" vertical" if o.get("kappa_e") is not None or "eta_e" in o else " transversal")
            cells += [kind, mpm.nstr(ek - ke.end_eta(o), 4), o["acc"], o["rej"]]
        print(f"| {r['index']} | {r['fi']:g} | {r['c']:g} | {r['label_207'] or ''} | " + " | ".join(str(v) for v in cells[:4]) + " | " + " | ".join(str(v) for v in cells[4:]) +
              f" | {o2['t']:.0f} | {r['agree_rtol_d']} | {crate} |")


REFS = {(1.5, 1e4): "1.5_10000_1e-18_60_cap0.0002.txt", (2.0, 3e4): "2_30000_1e-18_60_cap0.0002.txt", (5.0, 3e4): "5_30000_1e-16_34_cap0.0002.txt",
        (16.0, 1e6): "16_1000000_1e-18_60_cap0.0002.txt", (64.0, 1e6): "64_1000000_1e-18_60_cap0.0002.txt", (128.0, -3e4): "128_-30000_1e-16_34_cap0.0002.txt"}
STEP_LINE = re.compile(r"^\s+([0-9.e+-]+) d0\s+kappa ([-0-9.e+]+)\s+F' ([-0-9.e+]+)\s+F'' ([-0-9.e+]+)", re.M)


def ref_zero(path):
    """(distance below eta_kappa of the Hermite zero of kappa between the last two printed steps of a B reference, the same by the secant zero, the zero the
    reference run computed itself from its unrounded last two steps)"""
    mpm = ke.mp()
    mpm.mp.dps = 30
    text = open(path).read()
    d0, ek = (mpm.mpf(v) for v in re.search(r"d0 ([0-9.e+-]+), eta_kappa ([0-9.]+)", text).groups())
    pts = []
    for z, k, g, _ in STEP_LINE.findall(text)[-2:]:
        e, k, g = ek - mpm.mpf(z) * d0, mpm.mpf(k), mpm.mpf(g)
        F = mpm.sqrt(k + e * e + 1)
        pts.append((e, k, 2 * (F * g - e)))
    (e0, k0, d_0), (e1, k1, d_1) = pts
    res = [json.loads(ln[7:]) for ln in text.splitlines() if ln.startswith("RESULT ")]
    own = None if not res or not res[0].get("eta_zero") else ek - mpm.mpf(res[0]["eta_zero"])
    return ek - ke.hermite_zero(e0, k0, d_0, e1, k1, d_1), ek - (e0 + (e1 - e0) * k0 / (k0 - k1)), own


SUBSET_SEED = 203
SUBSET_N = 20


def subset_b(seed=SUBSET_SEED, n=SUBSET_N):
    """(index in the records file, F_inf, C) of n records drawn with random.Random(seed).sample from the records outside the six, ascending by index"""
    keys = [(float(r["fi"]), float(r["c"][0] if isinstance(r["c"], list) else r["c"])) for r in ke.load_records()]
    pop = [i for i, k in enumerate(keys) if k not in REFS]
    return [(i, *keys[i]) for i in sorted(random.Random(seed).sample(pop, n))]


def subset_text():
    pick = subset_b()
    lines = [f"subset (b) of 12.8: `random.Random({SUBSET_SEED}).sample(population, {SUBSET_N})`, the population the {len(ke.load_records()) - len(REFS)} records of conical_kappa_ends_records.json outside the six, in file order, "
             f"drawn before any run on them\n", "| index | F_inf | C |", "|---|---|---|"]
    return "\n".join(lines + [f"| {i} | {fi:g} | {c:g} |" for i, fi, c in pick]) + "\n\n" + "only: " + ",".join(f"{fi:g}:{c:g}" for _, fi, c in pick) + "\n"


EDGE_REL = 1e-6
MUTATE = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


def subset_a(paths):
    """(key, reasons) of the records of subset (a) of 12.8 in the rows of the rtol 1e-12 pass: the follower took the gap bound or the resolution floor, no first crossing,
    the first crossing within EDGE_REL of its distance of another event of the run, of the continuation's start, of eta_stop or of a class tolerance of 12.1"""
    mpm = ke.mp()
    out = []
    for key, r in sorted(ke.read_rows(paths).items(), key=lambda kv: kv[1].get("index", 0)):
        o = ((r.get("amended") or {}).get("runs") or {}).get("1e-12")
        if o is None:
            continue
        o = dict(o)
        if MUTATE == "bound":
            o["bound_rej"] = 1
        if MUTATE == "no-cross":
            o["cross"] = []
        if MUTATE == "edge" and o.get("cross"):
            o["cross"] = [dict(o["cross"][0], below=str(1e-7 * float(r["eta_kappa"])))]
        why = []
        if o.get("bound_rej", 0) >= 1:
            why.append(f"gap bound rejected {o['bound_rej']} steps")
        if o["end_label"] == "undetermined":
            why.append("undetermined (resolution floor or other)")
        ek = mpm.mpf(r["eta_kappa"])
        if not o.get("cross"):
            why.append("no first crossing")
        else:
            d = mpm.mpf(o["cross"][0]["below"])
            ev = [mpm.mpf(v) for _, v in r["amended"]["events"]["1e-12"]]
            if MUTATE == "near":
                ev = [d, d * (1 + mpm.mpf("1e-7"))]
            near = [f"{float(abs(v - d) / d):.1e}" for v in ev[1:] if abs(v - d) <= EDGE_REL * d]
            if near:
                why.append("another event " + ",".join(near) + " of the crossing's distance away")
            if d <= EDGE_REL * ek:
                why.append("crossing within 1e-6 of the start")
            if abs(ek - d - mpm.mpf(ke_eta_stop())) <= EDGE_REL * ek:
                why.append("crossing within 1e-6 of eta_stop")
        for name, val, tol in (("ratio", r["ratio"], ke.RATIO_TOL), ("F2_ratio", r["F2_ratio"], ke.F2_TOL)):
            if abs(abs(mpm.mpf(val) - 1) - tol) <= EDGE_REL * tol:
                why.append(f"{name} within 1e-6 of its class tolerance")
        if why:
            out.append((key, why))
    return out


def ke_eta_stop():
    import inspect
    return inspect.signature(ke.run_continuation).parameters["eta_stop"].default


def subset_a_text(paths):
    pick = subset_a(paths)
    rows = ke.read_rows(paths)
    lines = [f"subset (a) of 12.8 in the {len(rows)} rows of the rtol 1e-12 pass: {len(pick)} records\n", "| F_inf | C | reason |", "|---|---|---|"]
    return "\n".join(lines + [f"| {k[0]:g} | {k[1]:g} | {'; '.join(w)} |" for k, w in pick]) + "\n\n" + "only: " + ",".join(f"{k[0]:g}:{k[1]:g}" for k, _ in pick) + "\n"


def first_cross_table(paths):
    """the first crossing of the runs of the rows at each tolerance they hold, and whether the tolerances agree to FIRST_CROSS_TOL (12.8)"""
    mpm = ke.mp()
    runs = {}
    for p in paths:
        for key, r in ke.read_rows([p]).items():
            for rt, o in ((r.get("amended") or {}).get("runs") or {}).items():
                runs.setdefault(key, {})[rt] = o
    print(f"first crossing of kappa = 0, distance below eta_kappa; bar {ke.FIRST_CROSS_TOL:g} of the 1e-12 distance\n")
    print("| F_inf | C | rtol 1e-12 | rtol 1e-14 | relative difference | verdict |")
    print("|---|---|---|---|---|---|")
    n = miss = 0
    for key, rr in runs.items():
        if "1e-12" not in rr or "1e-14" not in rr:
            continue
        n += 1
        o14 = rr["1e-14"]
        if MUTATE == "shift":
            o14 = dict(o14, cross=[dict(o14["cross"][0], below=mpm.nstr(mpm.mpf(o14["cross"][0]["below"]) * (1 + mpm.mpf("2e-9")), 20))])
        ok, detail = ke.first_cross_agree(rr["1e-12"], o14)
        miss += not ok
        cells = [mpm.nstr(mpm.mpf(o["cross"][0]["below"]), 12) if o.get("cross") else "none" for o in (rr["1e-12"], o14)]
        print(f"| {key[0]:g} | {key[1]:g} | {cells[0]} | {cells[1]} | {detail} | {'agree' if ok else 'MISS: label undetermined'} |")
    print(f"\n{n} records with both tolerances, {miss} misses")
    return miss


MIRROR_DIGITS = 12
MIRROR_COUNTS = ("acc", "rej", "complex", "bound_rej")
MIRROR_FIELDS = (
    ("run", "eta_end", 1), ("run", "kappa_end", 1), ("run", "eta_e", 1), ("run", "F_end", -1), ("run", "g_end", -1), ("run", "x_end", -1), ("run", "F_e", -1),
    ("cross", "eta", 1), ("cross", "eta_secant", 1), ("cross", "below", 1), ("cross", "F", -1), ("cross", "g", -1), ("cross", "x", -1),
    ("row", "xstar", 1), ("row", "eta_kappa", 1), ("row", "kz", 1), ("row", "ratio", 1), ("row", "F2_ratio", 1), ("row", "yinf", -1), ("row", "F2", -1),
)


def mirror_table(paths, rtol="1e-12"):
    """each (2, C) record of the rows against (-2, -C): the step counts equal, and every value equal or opposite in sign to MIRROR_DIGITS digits (12.8).  A pair whose two runs
    end differently (a run to the first crossing against a run to the end) is compared on the crossing and the row values only.  Returns the number of misses"""
    mpm = ke.mp()
    mpm.mp.dps = 30
    rows = ke.read_rows(paths)
    has = lambda k: rtol in ((rows[k].get("amended") or {}).get("runs") or {})
    pairs = [(k, (-k[0], -k[1])) for k in sorted(rows) if k[0] == 2.0 and (-k[0], -k[1]) in rows and has(k) and has((-k[0], -k[1]))]
    print(f"F_inf = 2 records against F_inf = -2 at -C, rtol {rtol}; {len(pairs)} pairs; bar: the step counts equal and every value equal (or opposite in sign) to {MIRROR_DIGITS} digits\n")
    print("| C | counts (acc, rej, complex, bound_rej) | values compared | exact | fewest digits | at | verdict |")
    print("|---|---|---|---|---|---|---|")
    miss = 0
    for ka, kb in pairs:
        ra, rb = rows[ka], rows[kb]
        oa, ob = (r["amended"]["runs"][rtol] for r in (ra, rb))
        same_end = oa["end_label"] == ob["end_label"]
        if MUTATE == "mirror":
            oa = dict(oa, F_end=mpm.nstr(mpm.mpf(oa["F_end"]) * (1 + mpm.mpf("1e-6")), 20), cross=[dict(oa["cross"][0], F=mpm.nstr(mpm.mpf(oa["cross"][0]["F"]) * (1 + mpm.mpf("1e-6")), 20))])
        if MUTATE == "count":
            oa = dict(oa, acc=oa["acc"] + 1)
        eq = all(oa[k] == ob[k] for k in MIRROR_COUNTS) if same_end else None
        digs = []
        for grp, name, sign in MIRROR_FIELDS:
            if grp == "run" and not same_end:
                continue
            va, vb = ((oa, ob) if grp == "run" else (ra, rb) if grp == "row" else (oa["cross"][0], ob["cross"][0]))
            if va.get(name) is None or vb.get(name) is None:
                continue
            x, y = mpm.mpf(va[name]), sign * mpm.mpf(vb[name])
            digs.append((name, mpm.inf if x == y else -mpm.log10(abs(x - y) / max(abs(x), abs(y)))))
        worst = min(digs, key=lambda d: d[1])
        n_exact = sum(1 for _, d in digs if d == mpm.inf)
        ok = eq is not False and worst[1] >= MIRROR_DIGITS
        miss += not ok
        wd = "exact" if worst[1] == mpm.inf else f"{float(worst[1]):.1f}"
        counts = f"{'equal' if eq else 'DIFFER'} ({oa['acc']}, {oa['rej']}, {oa['complex']}, {oa['bound_rej']})" if same_end else f"not compared, the runs end as {oa['end_label']} and {ob['end_label']}"
        print(f"| {ka[1]:g} | {counts} | {len(digs)} | {n_exact} | {wd} | {worst[0] if worst[1] != mpm.inf else '-'} | {'mirror' if ok else 'MISS'} |")
    print(f"\n{len(pairs)} pairs, {miss} misses")
    return miss


IDENTITY_SKIP = ("t", "t_class", "index", "amended")


def identity_table(path_new, path_old, rtol="1e-12"):
    """the amended run at RTOL of each record of the older rows (the six, 12.8) against the same record in the rows of the pass: every field the older rows store equal except the time,
    and every other field of the row equal except the times and the index; fields stored only in the rows of the pass are listed.  Returns the number of misses"""
    new, old = ke.read_rows([path_new]), ke.read_rows([path_old])
    print(f"the {len(old)} records of {os.path.basename(path_old)}: the run at rtol {rtol} against the same record in {os.path.basename(path_new)}; each field the older rows store equal except t (run) and {', '.join(IDENTITY_SKIP)} (row)\n")
    print("| F_inf | C | run fields compared | differing | only in the pass | row fields compared | differing | verdict |")
    print("|---|---|---|---|---|---|---|---|")
    miss = 0
    for key in old:
        on, oo = new[key]["amended"]["runs"][rtol], old[key]["amended"]["runs"][rtol]
        if MUTATE == "identity":
            on = dict(on, F_end=on["F_end"][:-1] + str((int(on["F_end"][-1]) + 1) % 10))
        run_f = [f for f in oo if f != "t"]
        run_d = [f for f in run_f if on.get(f) != oo[f]]
        run_x = [f for f in on if f not in oo]
        row_f = [f for f in old[key] if f not in IDENTITY_SKIP]
        row_d = [f for f in row_f if new[key].get(f) != old[key][f]]
        ok = not run_d and not row_d
        miss += not ok
        print(f"| {key[0]:g} | {key[1]:g} | {len(run_f)} | {', '.join(run_d) or 0} | {', '.join(run_x) or 0} | {len(row_f)} | {', '.join(row_d) or 0} | {'identical' if ok else 'MISS'} |")
    print(f"\n{len(old)} records, {miss} misses")
    return miss


def bar(rows_path, refdir):
    """the agreement bar of 12.6 for the six: the first crossing of kappa = 0 of each amended tolerance against the B reference's Hermite zero (BAR_REL of the distance),
    then the events beyond the crossing at the two tolerances"""
    mpm = ke.mp()
    mpm.mp.dps = 30
    rows = ke.read_rows([rows_path])
    print(subset_text())
    print(f"agreement bar: crossing distance within {ke.AMEND_REL:g} of the B reference's Hermite zero; events of the two tolerances within {ke.AMEND_REL:g} of their distance, a vertical end within {ke.END_TOL:g}\n")
    print("| F_inf | C | B reference | its zero (below eta_kappa) | rtol 1e-12: first crossing | difference | rtol 1e-14: first crossing | difference | F'' there | against B | observation: the reference's own zero | difference of the 1e-12 run |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    ev = []
    for key in sorted(rows, key=lambda k: list(REFS).index(k) if k in REFS else 99):
        r = rows[key]
        am = r.get("amended")
        if am is None or key not in REFS:
            continue
        zero, _, own = ref_zero(os.path.join(refdir, REFS[key]))
        cells, ok = [], True
        for rtol in ke.AMEND_RTOLS:
            down = [c for c in am["runs"][rtol].get("cross", []) if not c["up"]]
            if not down:
                cells += [f"none ({am['runs'][rtol]['end_label']})", "-"]
                ok = False
                continue
            d = mpm.mpf(down[0]["below"])
            rel = abs(d - zero) / zero
            ok = ok and rel <= ke.AMEND_REL
            cells += [mpm.nstr(d, 10), f"{float(rel):.1e}"]
        x = [c.get("x") for c in am["runs"][ke.AMEND_RTOLS[0]].get("cross", []) if not c["up"]]
        print(f"| {key[0]:g} | {key[1]:g} | {REFS[key][:-4]} | {mpm.nstr(zero, 10)} | {cells[0]} | {cells[1]} | {cells[2]} | {cells[3]} | {mpm.nstr(mpm.mpf(x[0]), 8) if x and x[0] else '-'} | {'confirmed' if ok else 'not confirmed'} | {mpm.nstr(own, 10)} | {mpm.nstr(abs(mpm.mpf(cells[0]) - own) / own, 2) if own and cells[1] != '-' else '-'} |")
        ev.append((key, am))
    print("\n| F_inf | C | events at rtol 1e-12 (distance below eta_kappa) | events at rtol 1e-14 | the two tolerances: crossing, end (eta_e, F_e) | end distance below eta_kappa, relative difference | seconds |")
    print("|---|---|---|---|---|---|---|")
    for key, am in ev:
        e1, e2 = (" ; ".join(f"{k} {d}" for k, d in am["events"][t]) for t in ke.AMEND_RTOLS)
        d1, d2 = (mpm.mpf(am["events"][t][-1][1]) for t in ke.AMEND_RTOLS)
        print(f"| {key[0]:g} | {key[1]:g} | {e1} | {e2} | {'agree' if am['agree'] else 'differ'}: {am['agree_d']} | {float(abs(d1 - d2) / d1):.1e} | {am['t']} |")


def main(argv):
    if argv[0] == "--subset-a":
        print(subset_a_text([p for p in argv[1].split(",") if p]))
        return 0
    if argv[0] == "--first-cross":
        return 1 if first_cross_table([p for p in argv[1].split(",") if p]) else 0
    if argv[0] == "--identity":
        return 1 if identity_table(argv[1], argv[2]) else 0
    if argv[0] == "--mirror":
        return 1 if mirror_table([p for p in argv[1].split(",") if p], *[v for v in argv[2:3] if not v.startswith("--")]) else 0
    if argv[0] == "--subset":
        print(",".join(f"{fi:g}:{c:g}" for _, fi, c in subset_b()) if "--only" in argv else subset_text())
        return 0
    if argv[0] == "--bar":
        bar(argv[1], argv[2])
        return 0
    if argv[0] == "--list":
        listing([p for p in argv[1].split(",") if p])
        return 0
    if argv[0] == "--crate":
        crate_scan(argv[1], argv[2], [float(v) for v in argv[3].split(",")])
        return 0
    if argv[0] == "--compare":
        compare([p for p in argv[1].split(",") if p])
        return 0
    fi, c = (float(v) for v in argv[0].split(":"))
    rtol = argv[1]
    mpm = ke.mp()
    co = ke.coef_fns()
    rec = [r for r in ke.load_records() if r["fi"] == fi and (r["c"][0] if isinstance(r["c"], list) else r["c"]) == c][0]
    j, x, st = ke.approach(fi, c, rec["xstar"])
    r1, r2, s1, s2 = ke.classify_flow(co, mpm.mpf(rec["xstar"]), x, st)
    d0 = s2["kz"] / s2["eta_kappa"]
    end = r2["end"]
    dps = int(argv[2]) if len(argv) > 2 else ke.cont_dps(end[0], d0)
    print(f"record F_inf={fi:g} C={c:g}: d0 {mpm.nstr(d0, 6)}, eta_kappa {mpm.nstr(s2['eta_kappa'], 17)}; rtol {rtol}, {dps} digits" + ("" if len(argv) < 4 else f", step cap {argv[3]}"))
    steps = []
    ranks = []
    tail = []
    hopinfo = []
    prev = []

    def observe(kind, eta, Y, xx, rts):
        steps.append(eta)
        tail.append((eta, Y[0] * Y[0] - eta * eta - 1, Y[1], xx))
        del tail[:-8]
        if rts is not None:
            order = sorted(range(len(rts)), key=lambda i: mpm.re(rts[i]))
            rank = order.index(min(range(len(rts)), key=lambda i: abs(rts[i] - xx)))
            ranks.append((eta, rank))
            if prev and prev[0][1] != rank and len(hopinfo) < 6:
                hopinfo.append((prev[0], (eta, rank, [mpm.re(rts[i]) for i in order])))
            prev[:] = [(eta, rank, [mpm.re(rts[i]) for i in order])]

    ke_cont = ke.continue_below

    cap = float(argv[3]) if len(argv) > 3 else None

    def watched(*a, **k):
        if cap is not None:
            k["cap"] = cap
        inner = k["observe"]
        k["observe"] = lambda *v: (inner(*v), observe(*v))[0]
        return ke_cont(*a, **k)
    ke.continue_below = watched
    try:
        o, res = ke.run_continuation(co, end, s2["F2"], d0, rtol=rtol, dps=dps, capture=CAPS)
    finally:
        ke.continue_below = ke_cont
    eta_e = ke.end_eta(o) if o["end_label"] in ("a3->0", "turn") else None
    kind = "vertical" if "eta_e" in o else "transversal"
    print(f"end {o['end_label']} {kind}: eta_e {mpm.nstr(eta_e, 17) if eta_e is not None else None}, F_e {o.get('F_e')}, accepted {o['acc']}, rejected {o['rej']}, "
          f"complex {o['complex']}, smallest root gap {o['gap_rel']} at eta {o['gap_eta']}, {o['t']:.0f} s")
    eta_zero = None
    if eta_e is not None:
        print(f"end below the crossing by {mpm.nstr(s2['eta_kappa'] - eta_e, 6)}")
    if kind == "transversal" and len(tail) >= 2 and tail[-2][1] > 0 >= tail[-1][1]:
        (e0, k0, _, _), (e1, k1, _, _) = tail[-2], tail[-1]
        eta_zero = e0 + (e1 - e0) * k0 / (k0 - k1)
        print(f"kappa changes sign between the last two accepted steps: secant zero {mpm.nstr(eta_zero, 17)}, {mpm.nstr(s2['eta_kappa'] - eta_zero, 6)} below the crossing")
    bins = {}
    prev = None
    for e in steps:
        z = (s2["eta_kappa"] - e) / d0
        if prev is not None:
            b = int(mpm.floor(mpm.log10(max(z, mpm.mpf(1)))))
            n, hm = bins.get(b, (0, mpm.inf))
            bins[b] = (n + 1, min(hm, prev - e))
        prev = e
    print("accepted steps per decade of distance below the crossing (units of d0), with the smallest step in units of d0:")
    for b in sorted(bins):
        print(f"   10^{b} d0: {bins[b][0]:5d} steps, smallest {mpm.nstr(bins[b][1] / d0, 4)} d0")
    hops = [(a, b) for (a, ra), (b, rb) in zip(ranks, ranks[1:]) if ra != rb]
    print(f"rank of the followed root among the three: changes at {len(hops)} accepted steps" + "".join(f"\n   at distance {mpm.nstr((s2['eta_kappa'] - b) / d0, 5)} d0" for a, b in hops[:10]))
    for (e0, r0, v0), (e1, r1, v1) in hopinfo:
        print(f"root hop: rank {r0} to {r1}, distance below the crossing {mpm.nstr((s2['eta_kappa'] - e0) / d0, 8)} to {mpm.nstr((s2['eta_kappa'] - e1) / d0, 8)} d0; "
              f"the three roots before {[mpm.nstr(v, 8) for v in v0]}, after {[mpm.nstr(v, 8) for v in v1]}")
    print("last accepted steps: distance below the crossing in d0, kappa, F', F''")
    for e, kap, g, xx in tail:
        print(f"   {mpm.nstr((s2['eta_kappa'] - e) / d0, 10)} d0  kappa {mpm.nstr(kap, 6)}  F' {mpm.nstr(g, 10)}  F'' {mpm.nstr(xx, 10)}")
    crate = {}
    caps = {}
    norm = {}
    for z, st in sorted(res["caps"].items()):
        caps[z] = [mpm.nstr(v, 34) for v in st]
        dd = s2["eta_kappa"] - st[0]
        norm[z] = mpm.nstr(st[3] / (s2["F2_lin"] * mpm.sqrt(d0 / dd)), 8)
        below = s2["eta_kappa"] - st[0]
        line = f"capture {z} d0: {mpm.nstr(below, 6)} below the crossing, F {mpm.nstr(st[1], 18)}, F' {mpm.nstr(st[2], 18)}, F'' {mpm.nstr(st[3], 18)}"
        if eta_e is not None:
            u = ke.crate_end(st, float(eta_e) * (1 - 1e-6))
            crate[z] = [u[0], u[1], u[2]]
            line += f"; crate from it: {u[0]} {u[1]} {u[2]!r}"
        print(line)
    print("F'' against the crossing's own prediction F''_lin sqrt(d0/d) at each capture (1 on the branch that continues the crossing): "
          + ", ".join(f"{z} d0: {v}" for z, v in sorted(norm.items(), key=lambda kv: int(kv[0]))))
    print("RESULT " + json.dumps({"fi": fi, "c": c, "rtol": rtol, "dps": dps, "cap": cap, "label": o["end_label"], "kind": kind, "eta_e": None if eta_e is None else mpm.nstr(eta_e, 17),
                                   "below": None if eta_e is None else mpm.nstr(s2["eta_kappa"] - eta_e, 6), "acc": o["acc"], "rej": o["rej"], "hops": len(hops), "t": round(o["t"]),
                                   "kappa_end": o.get("kappa_end"), "eta_zero": None if eta_zero is None else mpm.nstr(eta_zero, 17), "eta_kappa": mpm.nstr(s2["eta_kappa"], 34), "d0": mpm.nstr(d0, 12), "caps": caps, "norm": norm, "crate": crate}))
    return 0


def crate_scan(path, z, targets):
    """the crate's walkstate from the stored state at z d0 of the run in path (its RESULT line), to each target eta: the outcome, where it stopped, kappa and F' there"""
    import subprocess
    mpm = ke.mp()
    r = [json.loads(ln[7:]) for ln in open(path) if ln.startswith("RESULT ")][0]
    cap = r["caps"][z]
    print(f"record F_inf={r['fi']:g} C={r['c']:g}, run rtol {r['rtol']} at {r['dps']} digits, state at {z} d0 below the crossing, the run's own end {r['eta_e']} ({r['kind']})")
    for t in targets:
        p = subprocess.run([ke.CRATE_GLOBAL, "walkstate"] + ke.crate_args([mpm.mpf(v) for v in cap]) + [repr(t)], capture_output=True, text=True, env=dict(ke.os.environ, RAYON_NUM_THREADS="1"))
        j = json.loads(p.stdout.strip().splitlines()[-1])
        st = j["state"]
        x = mpm.mpf(j["x"])
        F, g = (mpm.mpf(str(v[0])) + mpm.mpf(str(v[1])) for v in st[:2])
        print(f"   target {t!r}: outcome {j['outcome']}, stopped at {mpm.nstr(x, 17)}, kappa {mpm.nstr(F * F - x * x - 1, 6)}, F' {mpm.nstr(g, 8)}, steps {j['steps']}, singular {j['sing']}")


def parse_text(path):
    """the run of a file written while the RESULT line failed to serialize: its fields from the printed lines and the file name"""
    import re
    fi, c, rtol, dps = os.path.basename(path)[:-4].split("_")[:4]
    t = open(path).read()
    m = re.search(r"^end (\S+) (\w+): eta_e (\S+), F_e .*?accepted (\d+), rejected (\d+), .*?, (\d+) s$", t, re.M)
    if not m:
        return None
    below = re.search(r"^end below the crossing by (\S+)", t, re.M)
    hops = re.search(r"^rank of the followed root among the three: changes at (\d+)", t, re.M)
    norm = re.search(r"^F'' against .*?: (.*)$", t, re.M)
    cap = re.search(r"_cap([0-9.]+)\.txt$", path)
    r = {"fi": float(fi), "c": float(c), "rtol": rtol, "dps": int(dps), "cap": float(cap[1]) if cap else None, "label": m[1], "kind": m[2], "eta_e": None if m[3] == "None" else m[3],
         "below": below[1] if below else None, "acc": int(m[4]), "rej": int(m[5]), "hops": int(hops[1]), "t": int(m[6]), "crate": {},
         "norm": dict(x.split(": ") for x in norm[1].split(", ")) if norm else {}}
    r["norm"] = {k[:-3]: v for k, v in r["norm"].items()}
    for z, o, k, v in re.findall(r"^capture (\d+) d0: .*?crate from it: (\S+) (\S+) (\S+)$", t, re.M):
        r["crate"][z] = [o, k, None if v == "None" else float(v)]
    return r


def compare(paths):
    mpm = ke.mp()
    runs = []
    for p in paths:
        found = [json.loads(ln[7:]) for ln in open(p) if ln.startswith("RESULT ")]
        runs += found or [r for r in [parse_text(p)] if r]
    for key in sorted({(r["fi"], r["c"]) for r in runs}):
        rs = sorted((r for r in runs if (r["fi"], r["c"]) == key), key=lambda r: (r["dps"], float(r["rtol"]), -(r.get("cap") or 1)))
        groups = []
        for r in rs:
            for g in groups:
                a = g[0]
                if a["label"] == r["label"] and a["kind"] == r["kind"] and (r["eta_e"] is None) == (a["eta_e"] is None) and (
                        r["eta_e"] is None or abs(mpm.mpf(a["eta_e"]) - mpm.mpf(r["eta_e"])) <= ke.END_TOL * max(1, abs(mpm.mpf(a["eta_e"])))):
                    g.append(r)
                    break
            else:
                groups.append([r])
        print(f"\nrecord F_inf={key[0]:g} C={key[1]:g}\n")
        print("| digits | rtol | step cap | end | eta_e | below the crossing | accepted | rejected | root-rank changes | seconds | ends agreeing within the bar |")
        print("|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            gi = next(i for i, g in enumerate(groups) if r in g)
            print(f"| {r['dps']} | {r['rtol']} | {r.get('cap') or 'default'} | {r['label']} {r['kind']} | {r['eta_e']} | {r['below']} | {r['acc']} | {r['rej']} | {r['hops']} | {r['t']} | {'ABCDEFGH'[gi]} |")
        print("\nF'' / (F''_lin sqrt(d0/d)) at the captures, and the crate's end from each state (distance below the crossing in d0: value; end)\n")
        for r in rs:
            print(f"- {r['dps']} digits, rtol {r['rtol']}, cap {r.get('cap') or 'default'}: F''/prediction " + ", ".join(f"{z}: {v}" for z, v in sorted(r.get("norm", {}).items(), key=lambda kv: int(kv[0]))))
        for r in rs:
            print(f"- {r['dps']} digits, rtol {r['rtol']}, cap {r.get('cap') or 'default'}: crate " + "; ".join(f"{z}: {v[1]} {float(v[2]):.15g}" for z, v in sorted(r["crate"].items(), key=lambda kv: int(kv[0])) if v[2] is not None))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
