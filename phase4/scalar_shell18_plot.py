"""Graph (#18): |M|/E- against compression 1/psi_min for the static V >= 0 phantom members and the section 3(b)
phantom shells.  Static rows: scalar_shell18_static_family.csv (written by scalar_shell18_b4.py).  Shell rows: the
table printed by scalar_shell18_a.py (scalar_shell18_a_output.txt).  Prints the plotted numbers as a table.
usage: python3 scalar_shell18_plot.py [--out=FILE.svg] [--csv=FILE] [--shells=FILE]
"""
import csv
import os
import re
import sys

import scalar_shell18_data_graphs as dg

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
CSV = OPT.get("csv", os.path.join(HERE, "scalar_shell18_static_family.csv"))
SHELLS = OPT.get("shells", os.path.join(HERE, "scalar_shell18_a_output.txt"))
OUT = OPT.get("out", "scalar_shell18_J_vs_compression.svg")
REPO = "https://github.com/nmoinvaz/negative-mass"


def read_shells(path):
    rows = []
    pat = re.compile(r"^\s+(\d\.\d+)\s+(0\.\d+)\s+(0\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+-?\d\S*\s+\S+\s+\S+\s*$")
    for line in open(path):
        m = pat.match(line)
        if m and len(rows) < 4:
            rows.append(dict(M=float(m[1]), psi=float(m[2]), J=float(m[4])))
    if len(rows) != 4:
        sys.exit(f"expected 4 shell rows in {path}, found {len(rows)}")
    return rows


def read_static(path):
    out = {"search": [], "free": [], "scaled": []}
    for r in csv.DictReader(open(path)):
        if float(r["N0_over_Ninf"] if r["N0_over_Ninf"] != "nan" else 0) > 1e6:
            continue                                      # degenerate lapse, not plotted
        out[r["kind"]].append(dict(psi=float(r["psi_min"]), J=float(r["J"]), tag=r["target"]))
    return out


def main():
    shells, static = read_shells(SHELLS), read_static(CSV)
    series = [("section 3(b) shells (mu <= 0)", dg.SERIES[1], "circle", [(1 / q["psi"], q["J"], f"|M| {q['M']}: psi_min {q['psi']}, |M|/E- {q['J']}") for q in shells]),
              ("static, V >= 0, best of search", dg.SERIES[0], "square", [(1 / q["psi"], q["J"], f"target {q['tag']}: psi_min {q['psi']:.4f}, |M|/E- {q['J']:.4f}") for q in static["search"]]),
              ("static, V >= 0, V not monotone", dg.SERIES[3], "triangle", [(1 / q["psi"], q["J"], f"free V, target {q['tag']}: psi_min {q['psi']:.4f}, |M|/E- {q['J']:.4f}") for q in static["free"]]),
              ("static, V >= 0, one V scaled", dg.SERIES[2], "diamond", [(1 / q["psi"], q["J"], f"scale {float(q['tag']):.3f}: psi_min {q['psi']:.4f}, |M|/E- {q['J']:.4f}") for q in static["scaled"]])]
    print(f"{'series':34s} {'psi_min':>9s} {'1/psi_min':>10s} {'|M|/E-':>9s}")
    for name, _, _, pts in series:
        for x, y, tip in sorted(pts):
            print(f"{name:34s} {1 / x:9.4f} {x:10.3f} {y:9.3f}")
    allx = [p[0] for s in series for p in s[3]]
    ally = [p[1] for s in series for p in s[3]]
    xlo, xhi = 1.0, max(allx) * 1.25
    ylo, yhi = 0.5, max(ally) * 1.4
    W, X0, Y0, PW, PH = 760, 70, 70, 560, 340
    svg = dg.Svg(W)
    svg.text(16, 24, "Static phantom-scalar slices with V >= 0 against the section 3(b) shells", size=14, fill=dg.INK, weight="bold")
    svg.text(16, 42, "|M|/E- at fixed compression; the arrow marks more negative mass per unit of E-, not an improvement*", size=10)
    xm, ym = dg.axes(svg, X0, Y0, PW, PH, (xlo, xhi, "log"), (ylo, yhi, "log"), "compression 1/psi_min (psi_min = smallest conformal factor)",
                     "|M| / E-", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for name, color, shape, pts in series:
        pts = sorted(pts)
        if len(pts) > 1:
            d = " ".join(("M" if i == 0 else "L") + f"{xm(x):.1f},{ym(y):.1f}" for i, (x, y, _) in enumerate(pts))
            svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="1.5"/>')
        for x, y, tip in pts:
            dg.marker(svg, shape, xm(x), ym(y), color, tip)
    dg.better_hint(svg, X0, Y0, PW, PH, "right", label="more negative M*")
    dg.legend(svg, X0 + PW, Y0 - 12, [(n, c) for n, c, _, _ in series])
    top = max(series[0][3], key=lambda p: p[1])
    dg.callout(svg, xm(top[0]), ym(top[1]), "shell, |M| 1.95: 18.3", dx=-40, dy=-18)
    if static["search"] or static["scaled"]:
        best = max(static["search"] + static["free"] + static["scaled"], key=lambda q: q["J"])
        dg.callout(svg, xm(1 / best["psi"]), ym(best["J"]), f"static maximum {best['J']:.2f}", dx=-34, dy=-30)
    h = dg.footnote(svg, ["shells: scalar_shell18_a.py", "static: scalar_shell18_search.py, scalar_shell18_search_free.py + scalar_shell18_b4.py"],
                    dg.host_specs(), ["search is a global optimizer at a stated target: a lower bound on the static family, not its maximum"],
                    Y0 + PH + 48, repo_url=REPO)
    with open(OUT, "w") as f:
        f.write(svg.finish(h))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
