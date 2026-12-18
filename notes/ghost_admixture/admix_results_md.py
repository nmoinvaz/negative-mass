#!/usr/bin/env python3
"""Markdown tables of the results of record from admix_analyze.py json files.

    python3 admix_results_md.py ANALYZE.json [ANALYZE2.json ...]

Error bars here are the fit error of one (B, dx) file: the larger of the least-squares standard error and the spread over
fit windows. The neighbor-dx term of admix.md section 5 enters in admix_report.py, not here. None of them is a rigorous
enclosure.
"""
import json
import sys


def main():
    res = []
    for p in sys.argv[1:]:
        res.extend(json.load(open(p)))
    res.sort(key=lambda r: (r["B"], r["dx"]))
    print("| B | dx | p* | bracket width | evals | γ periodic | γ plain | γ from R_h | Δ | decades |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in res:
        gp, gl, gh = r["gamma_curv_periodic"], r["gamma_curv_plain"], r["gamma_Rh"]
        w = r["bracket"][1] - r["bracket"][0]
        print(f"| {r['B']:g} | {r['dx']:g} | {r['pstar']:.12f} | {w:.1e} | {r['evals']} | {gp['gamma']:.4f} ± {gp['err']:.4f} "
              f"| {gl['gamma']:.4f} ± {gl['err']:.4f} | {gh['slope']:.4f} ± {gh['err']:.4f} | {r['Delta']:.4f} ± "
              f"{max(r['Delta_spread'], r['Delta_triple_halfrange']):.4f} | {r['curv_decades']:.2f} |")
    print()
    print("| B | dx | fade slope of W_ψ/w | fit error | decades | raw W_G/w slope | t_b first, last | W_G/w first, last "
          "| T++ signs |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in res:
        fp, fr = r["fade_psi"], r["fade_raw"]
        if fp is None:
            continue
        tb, rt = r["tb_first_last"], r["ratio_first_last"]
        print(f"| {r['B']:g} | {r['dx']:g} | {fp['slope']:.4f} | {fp['err']:.4f} | {fp['decades']:.2f} | {fr['slope']:+.4f} ± "
              f"{fr['err']:.4f} | {tb[0]:+.4f}, {tb[1]:+.4f} | {rt[0]:.4f}, {rt[1]:.4f} | {r['tpp_signs']} |")
    print()
    print("| B | dx | p* - p*(B=0) | (p* - p*(B=0)) / B² | γ(B) - γ(0) | runs in common | Δ(B) - Δ(0) | triple 2 | triple 3 |")
    print("|---|---|---|---|---|---|---|---|---|")
    base = {r["dx"]: r for r in res if r["B"] == 0}
    for r in res:
        b0 = base.get(r["dx"])
        if r["B"] == 0 or b0 is None:
            continue
        pairs = paired_runs(r, b0)
        m = [sum(p[0][k] - p[1][k] for p in pairs) / len(pairs) for k in (2, 3, 4)] if pairs else [float("nan")] * 3
        print(f"| {r['B']:g} | {r['dx']:g} | {r['pstar'] - b0['pstar']:.9f} | {(r['pstar'] - b0['pstar']) / r['B'] ** 2:.4f} "
              f"| {r['gamma_curv_periodic']['gamma'] - b0['gamma_curv_periodic']['gamma']:+.5f} | {len(pairs)} "
              f"| {m[0]:+.4f} | {m[1]:+.4f} | {m[2]:+.4f} |")


def paired_runs(r, b0):
    """The runs of r and of b0 at the same side and delta, as (run of r, run of b0); a run is (side, delta, Delta, t2, t3, n)."""
    key = {(z[0], round(z[1], 12)): z for z in b0["Delta_runs"]}
    return [(z, key[(z[0], round(z[1], 12))]) for z in r["Delta_runs"] if (z[0], round(z[1], 12)) in key]


if __name__ == "__main__":
    main()
