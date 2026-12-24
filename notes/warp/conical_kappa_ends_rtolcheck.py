"""Why the two DP5 tolerances of conical_kappa_ends.py end a continuation at different places on some records (#203).

One continuation of one record at one (rtol, digits), from the same crossing state as the run of record, printing
  - the label, the end (eta_e, F_e), accepted, rejected and complex-root steps, the smallest relative gap to another root and where, the time;
  - the accepted steps per decade of distance below the crossing (in units of d0) and the smallest step in each decade;
  - the rank of the followed root among the three (by real part) at each accepted step: a change is a hop to another root;
  - at the stored distances below the crossing (CAPS, in d0) the state it passes, and the end of the crate's walkstate (order 30) from that state.
Run from this directory (about 2 to 25 minutes each):
  python3 conical_kappa_ends_rtolcheck.py FI:C RTOL [DIGITS] > out.txt
and the records where the two tolerances of the run of record end in different places, with their steps:
  python3 conical_kappa_ends_rtolcheck.py --list ROWS_A.jsonl,ROWS_B.jsonl > rtol_disagreements.md
and the runs of one or more records side by side (each run prints a RESULT line), with the runs whose ends agree within END_TOL grouped:
  python3 conical_kappa_ends_rtolcheck.py --compare OUT1.txt,OUT2.txt,... > rtol_compare.md
"""
import json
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


def main(argv):
    if argv[0] == "--list":
        listing([p for p in argv[1].split(",") if p])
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
    print(f"record F_inf={fi:g} C={c:g}: d0 {mpm.nstr(d0, 6)}, eta_kappa {mpm.nstr(s2['eta_kappa'], 17)}; rtol {rtol}, {dps} digits")
    steps = []
    ranks = []

    def observe(kind, eta, Y, xx, rts):
        steps.append(eta)
        if rts is not None:
            order = sorted(range(len(rts)), key=lambda i: mpm.re(rts[i]))
            ranks.append((eta, order.index(min(range(len(rts)), key=lambda i: abs(rts[i] - xx)))))

    ke_cont = ke.continue_below

    def watched(*a, **k):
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
    if eta_e is not None:
        print(f"end below the crossing by {mpm.nstr(s2['eta_kappa'] - eta_e, 6)}")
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
    crate = {}
    for z, cap in sorted(res["caps"].items()):
        below = s2["eta_kappa"] - cap[0]
        line = f"capture {z} d0: {mpm.nstr(below, 6)} below the crossing, F {mpm.nstr(cap[1], 18)}, F' {mpm.nstr(cap[2], 18)}, F'' {mpm.nstr(cap[3], 18)}"
        if eta_e is not None:
            u = ke.crate_end(cap, float(eta_e) * (1 - 1e-6))
            crate[z] = [u[0], u[1], u[2]]
            line += f"; crate from it: {u[0]} {u[1]} {u[2]!r}"
        print(line)
    print("RESULT " + json.dumps({"fi": fi, "c": c, "rtol": rtol, "dps": dps, "label": o["end_label"], "kind": kind, "eta_e": None if eta_e is None else mpm.nstr(eta_e, 17),
                                   "below": None if eta_e is None else mpm.nstr(s2["eta_kappa"] - eta_e, 6), "acc": o["acc"], "rej": o["rej"], "hops": len(hops), "t": round(o["t"]),
                                   "crate": crate}))
    return 0


def compare(paths):
    mpm = ke.mp()
    runs = []
    for p in paths:
        for ln in open(p):
            if ln.startswith("RESULT "):
                runs.append(json.loads(ln[7:]))
    for key in sorted({(r["fi"], r["c"]) for r in runs}):
        rs = sorted((r for r in runs if (r["fi"], r["c"]) == key), key=lambda r: (r["dps"], float(r["rtol"])))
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
        print("| digits | rtol | end | eta_e | below the crossing | accepted | rejected | root-rank changes | seconds | ends agreeing within the bar |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for r in rs:
            gi = next(i for i, g in enumerate(groups) if r in g)
            print(f"| {r['dps']} | {r['rtol']} | {r['label']} {r['kind']} | {r['eta_e']} | {r['below']} | {r['acc']} | {r['rej']} | {r['hops']} | {r['t']} | {'ABCDEFGH'[gi]} |")
        print("\ncrate from the states of each run (distance below the crossing in d0: end)\n")
        for r in rs:
            print(f"- {r['dps']} digits, rtol {r['rtol']}: " + "; ".join(f"{z}: {v[1]} {float(v[2]):.15g}" for z, v in sorted(r["crate"].items(), key=lambda kv: int(kv[0])) if v[2] is not None))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
