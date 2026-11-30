#!/usr/bin/env python3
"""Zero map and stability graph of issue #365, from the raw folder.  Writes <raw>/zero_map.svg and ghost_indep_zero_map.svg beside itself, and prints the numbers.

    cd notes/wormhole_next && python3 ghost_indep_graph.py [--raw=DIR]
"""
import json
import math
import os
import sys

import data_graphs as dg

RAW = os.path.expanduser("~/Source/negative-mass-raw/I365-mac")
for arg in sys.argv[1:]:
    if arg.startswith("--raw="):
        RAW = os.path.expanduser(arg[6:])
ZER = os.path.join(RAW, "zeros")
MU0 = {4.0: -0.3651202372, 5.0: -0.4430361582}   # section 1.3 of wormhole_next.md, as MU0 in ghost_indep_check.py
IMTOP = 0.9118   # the searched half-height at both D (omega/2 = 0.9118 at D = 4, 0.9751 at D = 5)
REF350 = {4: complex(-0.640689550604, 0.863581773322), 5: complex(-1.250319846341, 0.784632275012)}
BOXES = {4: [("l = 2", -0.70, -0.40), ("l = 1", -1.9, 0.1)], 5: [("l = 2", -2.0, -0.5)]}
FLOOR = 1e-13


def events(tag, ev):
    p = os.path.join(ZER, tag + ".jsonl")
    return [r for r in map(json.loads, open(p)) if r.get("ev") == ev]


def k7(tag):
    last = {r["name"]: r for r in events(tag, "k7")}
    base = complex(*last["base"]["z"])
    return base, [(n, abs(complex(*r["z"]) - base), r["used"]) for n, r in last.items() if n != "base"]


base, var = {}, {}
for D, tag in ((4, "D4_l2_kf63_k7_a"), (5, "D5_l2_kf47_k7_a")):
    base[D], var[D] = k7(tag)
k8 = abs(complex(*events("D4_l2_kf63_k8", "k7")[-1]["z"]) - base[4])

svg = dg.Svg(860)
col = {4: dg.SERIES[0], 5: dg.SERIES[1]}
print("zero map: D, l, zero, box")
y0 = dg.caption(svg, 16, 22, "Growth rates of the l = 2 ghost mode found in the searched boxes",
                "upper half plane (the lower half is the conjugate); dashed boxes are the searched regions, |Im| < 0.9118 at both D (omega/2 is 0.9751 at D = 5); the l = 1 box holds no zero")
px, py, pw, ph = 80, y0, 740, 250
xm_, ym_ = dg.axes(svg, px, py, pw, ph, (-2.1, 0.1), (0.0, 1.0), "Re mu (growth rate)  [more negative = faster decay]",
                   "Im mu (rotation rate)", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
for D in (4, 5):
    for label, lo, hi in BOXES[D]:
        x1, x2, yt, yb = xm_(lo), xm_(hi), ym_(IMTOP), ym_(0.0)
        svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="none" stroke="%s" stroke-width="1.5" '
                'stroke-dasharray="6 6" stroke-dashoffset="%d"/>' % (x1, yt, x2 - x1, yb - yt, col[D], 0 if D == 4 else 6))
        ly = {(4, "l = 2"): ym_(0.0) - 6, (4, "l = 1"): yt + 27, (5, "l = 2"): yt + 13}[(D, label)]
        lx = xm_(-1.6) if D == 5 else x1 + 4   # clear of the D = 4 l = 1 edge at Re = -1.9
        svg.text(lx, ly, "D %d %s box" % (D, label), size=10, fill=col[D])
    svg.add('<g><title>D %d: mu_0 = %.10f (section 1.3), l = 0</title></g>' % (D, MU0[float(D)]))
    dg.marker(svg, "circle", xm_(MU0[float(D)]), ym_(0.0), col[D], "D %d l = 0 mu_0 = %.10f (reference)" % (D, MU0[float(D)]))
    z = base[D]
    dg.marker(svg, "diamond", xm_(z.real), ym_(z.imag), col[D], "D %d l = 2 zero %.12f %+.12f i (this run)" % (D, z.real, z.imag))
    print("  D %d l = 0 mu_0 %.10f | l = 2 zero %.12f %+.12f i | #350 %.12f %+.12f i | box l = 2 %s" % (
        D, MU0[float(D)], z.real, z.imag, REF350[D].real, REF350[D].imag, BOXES[D][0][1:]))
dg.legend(svg, px + pw, py - 8, [("D = 4", col[4]), ("D = 5", col[5])])
svg.text(xm_(-0.34), ym_(0.5), "circle: l = 0 mu_0", size=10)
svg.text(xm_(-0.34), ym_(0.5) + 14, "diamond: l = 2 zero", size=10)
dg.callout(svg, xm_(base[4].real), ym_(base[4].imag), "D = 4 l = 2 zero", dx=60, dy=30)
dg.callout(svg, xm_(base[5].real), ym_(base[5].imag), "D = 5 l = 2 zero", dx=70, dy=-16)

top = py + ph + 60
y1 = dg.caption(svg, 16, top, "Distance of the zero from its base value under solver variations",
                "one choice moved per point: 1 xm 0.4, 2 xm 0.6, 3 u0/K (D 5 only), 4 K, 5 x0, 6 rtol 1e-11, 7 rtol 1e-13, 8-9 kf; 10 #350 minus this run; 11 l term x 1.001")
qx, qy, qw, qh = 80, y1, 740, 260
xa, ya = dg.axes(svg, qx, qy, qw, qh, (0, 12), (FLOOR, 1e-1, "log"), "variation (index)", "|zero - base zero| (abs of the difference in mu)",
                 xfmt=lambda v: "%d" % v,
                 yfmt=lambda v: "1e%d" % round(math.log10(v)) if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else "")
y_bar = ya(1e-7)
svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (qx, y_bar, qx + qw, y_bar, dg.INK))
svg.text(qx + qw - 4, y_bar - 5, "K7 bar 1e-7", size=10, fill=dg.INK, anchor="end")
print("K7 displacement from base (|dz|)")
for D in (4, 5):
    pts = []
    for i, (n, d, used) in enumerate(var[D], 1):
        pts.append((i, max(d, FLOOR), n, d, used))
    for (i, v, n, d, used) in pts:
        if not used:
            print("  D %d %-12s not used" % (D, n))
            continue
        dg.marker(svg, "circle" if D == 4 else "square", xa(i + (-0.12 if D == 4 else 0.12)), ya(v), col[D],
                  "D %d %s: %.2e%s" % (D, n, d, " (below the %.0e floor, drawn at it)" % FLOOR if d < FLOOR else ""))
        print("  D %d %-12s %.2e" % (D, n, d))
    dz = abs(base[D] - REF350[D])
    dg.marker(svg, "circle" if D == 4 else "square", xa(10 + (-0.12 if D == 4 else 0.12)), ya(max(dz, FLOOR)), col[D],
              "D %d #350 minus this run: %.2e" % (D, dz))
    print("  D %d #350 minus base %.2e" % (D, dz))
dg.marker(svg, "triangle", xa(11), ya(k8), dg.SERIES[2], "D 4 mutation l x 1.001: zero moves %.2e" % k8)
print("  K8 (D 4, l term x 1.001) moves the zero by %.2e" % k8)
dg.callout(svg, xa(11), ya(k8), "mutation: %.1e" % k8, dx=-70, dy=26)
dg.legend(svg, qx + qw, qy - 8, [("D = 4", col[4]), ("D = 5", col[5]), ("l term mutation", dg.SERIES[2])])
body = qy + qh + 50
h = dg.footnote(svg, ["ghost_indep.py (own solver, float64, scipy DOP853), raw I365-mac", "#350 values from its closing comment, its zeros lie within 2e-11 of the diamonds"],
                dg.host_specs(),
                ["error bars here are spreads over solver choices, not enclosures",
                 "displacements below %.0e are drawn at %.0e" % (FLOOR, FLOOR), "shared machine, load 10 to 40"],
                body, "https://github.com/nmoinvaz/negative-mass")
text = svg.finish(h)
for out in (os.path.join(RAW, "zero_map.svg"), os.path.join(os.path.dirname(os.path.abspath(__file__)), "ghost_indep_zero_map.svg")):
    open(out, "w").write(text)
    print("wrote", out)
