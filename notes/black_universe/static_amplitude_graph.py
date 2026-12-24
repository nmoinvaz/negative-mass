#!/usr/bin/env python3
"""y1 from the slice at S against #322's y1 (and #279's b / f0 for #258's datum R) (#335).

    python3 static_amplitude_graph.py static_amplitude_output.txt      (writes static_amplitude.svg beside this script)

One marker per datum: (y1 slice - y1 reference) / y1 reference in percent, with the reference's fit-choice spread e_ref as the bar.
The numbers come from the E3 and E6 lines of the output of static_amplitude.py. Prints the plotted numbers as a table.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

LINE = re.compile(r"^\[NOT MET\] (E3|E6): (?:(\S+): )?.*?y1 slice ([+-][0-9.e+-]+) \+- ([0-9.e+-]+), (?:#322|#279) ([+-][0-9.e+-]+) \+- ([0-9.e+-]+)")
NAMES11 = ("A0", "A1R", "A1L", "L", "G", "Lm", "Gb", "rand0", "rand1", "rand2", "rand3")
rows = {}
for ln in open(sys.argv[1]):
    m = LINE.match(ln)
    if m:
        cid, name, ys, es, yr, er = m.groups()
        rows["R258" if cid == "E6" else name] = (float(ys), float(es), float(yr), float(er))
order = [n for n in NAMES11 if n in rows] + [n for n in ("Rb", "R", "R258") if n in rows]
assert len(order) == 14, order
label = {"R": "R (#248)", "R258": "R (#258)"}

width = 780
svg = Svg(width)
svg.text(16, 26, "y₁ from the slice at S against #322's y₁: 6 % to 69 % apart on #322's 11 data, not 0.1 %", size=14, fill=INK, weight="bold")
px, pw, ph = 96, 640, 300
py = caption(svg, 16, 54, "(y₁ slice − y₁ reference) / y₁ reference, per datum",
             "bars: the reference's spread over fit choices and Π (not an enclosure); the slice's reading error is ≤ 1.2e-6 of y₁ (no bar visible). Acceptance 1 asks for ±0.1 %.")
xm, ym = axes(svg, px, py, pw, ph, (-0.5, 13.5), (-110.0, 90.0), "datum: #322's 11 data (c₂ ≠ 0), class R rows (c₂ = 0), #258's datum R against #279", "(y₁ slice − y₁ ref) / y₁ ref (%)",
              xfmt=lambda v: "", yfmt=lambda v: f"{v:+.0f}")
svg.add(f'<line x1="{px}" y1="{ym(0):.1f}" x2="{px + pw}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="5 4"/>')
svg.text(px + pw - 4, ym(0) - 5, "equal (acceptance 1: ±0.1 %)", size=11, fill=INK, anchor="end")
print("| datum | y1 slice | y1 reference | difference (%) | e_ref (%) |")
print("|---|---|---|---|---|")
pts = {}
for i, n in enumerate(order):
    ys, es, yr, er = rows[n]
    rel, bar = 100.0 * (ys - yr) / yr, 100.0 * er / abs(yr)
    x, c, shape = xm(i), SERIES[0], "circle"
    if n in ("Rb", "R"):
        c, shape = SERIES[1], "square"
    elif n == "R258":
        c, shape = SERIES[2], "diamond"
    svg.add(f'<line x1="{x:.1f}" y1="{ym(rel - bar):.1f}" x2="{x:.1f}" y2="{ym(rel + bar):.1f}" stroke="{INK_SOFT}" stroke-width="1.5"/>')
    for e in (rel - bar, rel + bar):
        svg.add(f'<line x1="{x - 4:.1f}" y1="{ym(e):.1f}" x2="{x + 4:.1f}" y2="{ym(e):.1f}" stroke="{INK_SOFT}" stroke-width="1.5"/>')
    marker(svg, shape, x, ym(rel), c, f"{label.get(n, n)}: y₁ slice {ys:+.4e}, reference {yr:+.4e} (e_ref {er:.1e}), difference {rel:+.1f} %")
    svg.text(x, py + ph + 15, label.get(n, n), size=10, anchor="middle")
    pts[n] = (x, ym(rel), rel)
    print(f"| {label.get(n, n)} | {ys:+.4e} | {yr:+.4e} | {rel:+.1f} | {bar:.1f} |")
legend(svg, px + pw, py - 12, [("#322's 11 data", SERIES[0]), ("class R rows", SERIES[1]), ("#258's R vs #279", SERIES[2])])
callout(svg, pts["G"][0], pts["G"][1], f"G: smallest gap, {pts['G'][2]:+.1f} %", dx=40, dy=-48)
callout(svg, pts["R258"][0], pts["R258"][1], "y₁ slice = 0 (Y = 0 near S)", dx=-36, dy=-34)
sha = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
h = footnote(svg, [f"static_amplitude.py (#335, code {sha})", "raw I335-dh610/runs, I322-mac/runs/r1/series, I279-negative-mass-sprite1/cache"], host_specs(),
             ["load average about 32 on 20 cores during the run (the values do not depend on it)"], py + ph + 52, "https://github.com/nmoinvaz/negative-mass")
path = os.path.join(HERE, "static_amplitude.svg")
open(path, "w").write(svg.finish(h))
print(f"wrote {path}")
