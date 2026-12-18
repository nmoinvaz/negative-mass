#!/usr/bin/env python3
"""Pass rules R1 to R5 of admix.md section 5, evaluated on admix_bisect.py jsonl files.

    python3 admix_report.py FILE.jsonl [FILE2.jsonl ...] [--ref=2] [--json=OUT.json]

Each file is one (B, dx) bisection plus ladder. The error bar of each quantity is the largest of its parts (admix.md
section 5, "Error bars"): the least-squares standard error, the spread over fit windows, the change to the neighbor dx
(the next finer one, the next coarser for the finest) and, for the fade slope, the change from threshold 0.99 to 0.9.
A part that cannot be computed makes the error infinite and the rule UNDETERMINED, never met.

Exit code: 0 all rules met, 1 any rule NOT MET, 3 no rule failed but one is UNDETERMINED.
"""
import json
import math
import sys

import admix_analyze as an

CURV_DECADES = 5.0   # R1: decades of delta in the gamma fit at the finest dx of the control
FADE_DECADES = 4.0   # R4: decades of delta in the fade fit at the finest dx
THR_PRIMARY, THR_CHECK = 0.99, 0.9


def _val(x):
    return float("inf") if x is None or x != x else float(x)


def neighbor(dxs, dx):
    """The next finer dx, or the next coarser for the finest; None with a single dx. dxs ascending."""
    i = dxs.index(dx)
    if i > 0:
        return dxs[i - 1]
    return dxs[1] if len(dxs) > 1 else None


def offenders(evals, pstar):
    """Every threshold of every collapsing run whose T_++ is not positive."""
    bad, nruns, nthr = [], 0, 0
    for e in evals:
        if e["status"] in (1, 2):
            nruns += 1
            for h in e["hz"]:
                if h:
                    nthr += 1
                    if not h["tpp"] > 0:
                        bad.append(dict(p=e["p"], delta=abs(e["p"] - pstar) / pstar, thr=h["thr"], tpp=h["tpp"]))
    return dict(bad=bad, runs=nruns, thresholds=nthr)


def load_runs(paths, ref_n):
    runs = {}
    for path in paths:
        cfg, evals, result = an.load(path)
        if result is None:
            print(f"skipped {path}: no result line (unfinished)", file=sys.stderr)
            continue
        key = (float(cfg["B"]), float(cfg["cfg"]["dx"]))
        if key in runs:
            raise SystemExit(f"two files for B = {key[0]} dx = {key[1]}")
        runs[key] = dict(path=path, s99=an.summarize(path, ref_n, THR_PRIMARY), s90=an.summarize(path, ref_n, THR_CHECK),
                         off=offenders(evals, result["pstar"]))
    return runs


def dx_list(runs, B):
    return sorted(dx for (b, dx) in runs if b == B)


def gamma_of(runs, B, dx):
    g = runs[(B, dx)]["s99"].get("gamma_curv_periodic")
    return None if not g else dict(val=g["gamma"], stat=_val(g["se"]), windows=_val(g["spread"]), decades=g["decades"],
                                   npts=g["npts"])


def delta_of(runs, B, dx):
    s = runs[(B, dx)]["s99"]
    if "Delta" not in s:
        return None
    return dict(val=s["Delta"], stat=s["Delta_spread"], windows=s["Delta_triple_halfrange"])


def fade_of(runs, B, dx, key="s99"):
    f = runs[(B, dx)][key].get("fade_psi")
    return None if not f else dict(val=f["slope"], stat=_val(f["se"]), windows=_val(f["spread"]), decades=f["decades"],
                                   npts=f["npts"])


def err_parts(runs, B, dx, getter, extra=None):
    """The value with its error parts; None when the estimate does not exist."""
    e = getter(runs, B, dx)
    if e is None:
        return None
    parts = dict(stat=e["stat"], windows=e["windows"])
    nb = neighbor(dx_list(runs, B), dx)
    nbe = getter(runs, B, nb) if nb is not None else None
    parts["resolution"] = abs(e["val"] - nbe["val"]) if nbe else float("inf")
    if extra:
        parts.update(extra(e))
    err = max(_val(v) for v in parts.values())
    return dict(val=e["val"], err=err, parts=parts, decades=e.get("decades"), npts=e.get("npts"))


def verdict(rows):
    if any(r["met"] is False for r in rows):
        return "NOT MET"
    if not rows or any(r["met"] is None for r in rows):
        return "UNDETERMINED"
    return "MET"


def judge(diff, err):
    if not math.isfinite(err) or diff != diff:
        return None
    return diff <= err


def evaluate(runs, ref_n):
    ref = an.REF[ref_n]
    s_ref = 2.0 * abs(ref["mu"]) * ref["gamma"]
    rules = {k: [] for k in ("R1", "R2", "R3", "R4", "R5")}
    Bs = sorted({b for (b, dx) in runs})
    d0 = dx_list(runs, 0.0)

    def fmt(x):
        return f"{x['val']:.6f} +- {x['err']:.2g}" if x else "none"

    # R1, R2: the control at its two finest dx
    for dx in d0[:2]:
        g = err_parts(runs, 0.0, dx, gamma_of)
        if g:
            rules["R1"].append(dict(item=f"gamma B=0 dx={dx:g}", met=judge(abs(g["val"] - ref["gamma"]), g["err"]),
                                    text=f"{fmt(g)} ref {ref['gamma']:.6f} parts {g['parts']}"))
        else:
            rules["R1"].append(dict(item=f"gamma B=0 dx={dx:g}", met=None, text="no fit (fewer than 4 resolved runs)"))
        d = err_parts(runs, 0.0, dx, delta_of)
        if d:
            rules["R2"].append(dict(item=f"Delta B=0 dx={dx:g}", met=judge(abs(d["val"] - ref["Delta"]), d["err"]),
                                    text=f"{fmt(d)} ref {ref['Delta']:.6f} parts {d['parts']}"))
        else:
            rules["R2"].append(dict(item=f"Delta B=0 dx={dx:g}", met=None, text="no Delta (fewer than 5 extrema)"))
    if d0:
        g = gamma_of(runs, 0.0, d0[0])
        dec = g["decades"] if g else 0.0
        rules["R1"].append(dict(item=f"decades B=0 dx={d0[0]:g}", met=True if dec >= CURV_DECADES else None,
                                text=f"{dec:.2f} decades, need {CURV_DECADES}"))
    else:
        rules["R1"].append(dict(item="control", met=None, text="no B=0 file"))
        rules["R2"].append(dict(item="control", met=None, text="no B=0 file"))
    # R3: each admixture against the control, at the two finest dx they share
    for B in (b for b in Bs if b != 0.0):
        common = sorted(set(dx_list(runs, B)) & set(d0))[:2]
        if not common:
            rules["R3"].append(dict(item=f"B={B:g}", met=None, text="no dx shared with the control"))
        for dx in common:
            for name, getter in (("gamma", gamma_of), ("Delta", delta_of)):
                a, c = err_parts(runs, B, dx, getter), err_parts(runs, 0.0, dx, getter)
                if a and c:
                    err = math.hypot(a["err"], c["err"])
                    rules["R3"].append(dict(item=f"{name} B={B:g} dx={dx:g}", met=judge(abs(a["val"] - c["val"]), err),
                                            text=f"{a['val']:.6f} vs {c['val']:.6f} diff {abs(a['val'] - c['val']):.2g} "
                                                 f"bar {err:.2g}"))
                else:
                    rules["R3"].append(dict(item=f"{name} B={B:g} dx={dx:g}", met=None, text="no estimate"))
    # R4: the fade slope of W_psi / w at the finest dx of each admixture
    for B in (b for b in Bs if b != 0.0):
        dxs = dx_list(runs, B)
        dx = dxs[0]

        def thr_part(e, B=B, dx=dx):
            f90 = fade_of(runs, B, dx, "s90")
            return dict(threshold=abs(e["val"] - f90["val"]) if f90 else float("inf"))

        f = err_parts(runs, B, dx, fade_of, thr_part)
        if f is None:
            rules["R4"].append(dict(item=f"fade B={B:g} dx={dx:g}", met=None,
                                    text="no fit (fewer than 4 resolved runs, or W_psi not positive)"))
            continue
        met = judge(abs(f["val"] - s_ref), f["err"])
        if f["decades"] < FADE_DECADES:
            met = None
        rules["R4"].append(dict(item=f"fade B={B:g} dx={dx:g}", met=met,
                                text=f"slope {f['val']:.5f} +- {f['err']:.2g} ref {s_ref:.5f} decades {f['decades']:.2f} "
                                     f"(need {FADE_DECADES}) parts {f['parts']}"))
    # R5: T_++ on every collapsing run at every reached threshold
    for (B, dx), r in sorted(runs.items()):
        o = r["off"]
        rules["R5"].append(dict(item=f"Tpp B={B:g} dx={dx:g}", met=(len(o["bad"]) == 0 if o["thresholds"] > 0 else None),
                                text=f"{o['runs']} collapsing runs, {o['thresholds']} thresholds, {len(o['bad'])} not positive"
                                     + (f", first {o['bad'][0]}" if o["bad"] else "")))
    return {k: dict(verdict=verdict(v), rows=v) for k, v in rules.items()}, s_ref


def table(runs):
    def f5(x, key):
        return "none" if not x else f"{x[key]:.5f}"

    lines = ["B      dx       p*                  evals  gamma_per          gamma_plain        Delta     fade_psi  fade_raw  "
             "tb(first,last)"]
    for (B, dx), r in sorted(runs.items()):
        s = r["s99"]
        tb = s.get("tb_first_last")
        delta = f"{s['Delta']:.5f}" if "Delta" in s else "none"
        tbs = f"{tb[0]:.4f},{tb[1]:.4f}" if tb else "none"
        lines.append(f"{B:<6g} {dx:<8g} {s['pstar']:<19.15g} {s['evals']:<6d} "
                     f"{f5(s.get('gamma_curv_periodic'), 'gamma'):<18} {f5(s.get('gamma_curv_plain'), 'gamma'):<18} "
                     f"{delta:<9} {f5(s.get('fade_psi'), 'slope'):<9} {f5(s.get('fade_raw'), 'slope'):<9} {tbs}")
    return "\n".join(lines)


def main():
    paths = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if not paths:
        print(__doc__)
        sys.exit(2)
    ref_n = int(opts.get("ref", 2))
    runs = load_runs(paths, ref_n)
    res, s_ref = evaluate(runs, ref_n)
    print(table(runs))
    print()
    for k, v in res.items():
        print(f"{k}: {v['verdict']}")
        for row in v["rows"]:
            m = {True: "ok  ", False: "FAIL", None: "?   "}[row["met"]]
            print(f"   {m} {row['item']}: {row['text']}")
    if "json" in opts:
        with open(opts["json"], "w") as f:
            json.dump(dict(ref_n=ref_n, s_ref=s_ref, rules=res), f, indent=1, default=float)
    verdicts = {v["verdict"] for v in res.values()}
    sys.exit(1 if "NOT MET" in verdicts else 3 if "UNDETERMINED" in verdicts else 0)


if __name__ == "__main__":
    main()
