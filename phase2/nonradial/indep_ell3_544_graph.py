"""
Graph of #544: distance of #501's l = 3 zeros of the alpha_0 = 1.30 star from #6's zeros against the box length L.

One marker per converged cell of the ladder (2 N x 2 backgrounds x 2 tails per L and zero); circle: yukawa tail,
square: true1 tail (#535). The 8 cells of one L are spread sideways only so that equal values stay visible. Reads the
logs through indep_ell3_544_record.Rec (the same cell and fallback rule as the checks), writes the SVG and prints the
same numbers as a table.
Usage: python indep_ell3_544_graph.py [--raw=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402
from indep_ell3_544_record import BGS, KN, LADDER, S6, TLS, Rec  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAWROOT = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw"))
SVG = opts.get("svg", os.path.join(RAWROOT, "I544-rpi5", "graph", "indep_ell3_544_ladder.svg"))
COMMIT = opts.get("commit", "unrecorded")
FLOORD = 1e-12            # plotted floor for a distance of 0

rec = Rec(RAWROOT)
zeros = [("lower zero, s6 = 4.18e-5 + 0.0397 i", "lo", SERIES[0]), ("upper zero, s6 = 1.36e-6 + 0.2587 i", "up", SERIES[1])]
shape = {"y": "circle", "t": "square"}
cells = [(k, bg, tl) for k in KN for bg in BGS for tl in TLS]
rows, missing = [], []
for name, z, col in zeros:
    t = rec.ladder(z)
    for L in LADDER:
        for (k, bg, tl) in cells:
            s, path = t[(L, k, bg, tl)]
            if s is None:
                missing.append((z, L, k * L + 1, bg, tl))
                continue
            # left to right within an L: N = 9 L + 1 snapshot, own, N = 12 L + 1 snapshot, own; the two tails 4 px apart
            dx = ((KN.index(k) * 2 + BGS.index(bg)) - 1.5) * 10 + (4 if tl == "t" else -4)
            rows.append((name, z, col, L, k * L + 1, bg, tl, path, s, abs(s - S6[z]), dx))

W, X0, PW, PH, GAP = 680, 90, 500, 170, 64
svg = Svg(W)
caption(svg, 16, 22, "distance of #501's l = 3 zeros from #6's, alpha_0 = 1.30, against L",
        "per L, left to right: N = 9 L + 1 snapshot, own star, N = 12 L + 1 snapshot, own star; circle: yukawa, square: true1")
bottom = 0
for pi, (name, z, col) in enumerate(zeros):
    Y0 = 72 + pi * (PH + GAP)
    xmap, ymap = axes(svg, X0, Y0, PW, PH, (25, 75), (1e-12, 1e-3, "log"),
                      "box length L (units of r)", f"|s - s6| (units of s), {name.split()[0]}",
                      xfmt=lambda v: f"{v:g}" if v in (30, 40, 50, 60, 70) else "",
                      yfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "")
    for r in rows:
        if r[1] != z:
            continue
        marker(svg, shape[r[6]], xmap(r[3]) + r[10], ymap(max(r[9], FLOORD)), col,
               f"{z} L = {r[3]}, N = {r[4]}, {r[5]}, {'true1' if r[6] == 't' else 'yukawa'}, {r[7]}: "
               f"s = {r[8].real:.9e} {r[8].imag:+.9e}i, {r[9]:.3e}")
    base = [r for r in rows if r[1] == z and r[3] == max(LADDER) and r[4] == 9 * max(LADDER) + 1 and r[5] == "snap" and r[6] == "t"]
    if base:
        callout(svg, xmap(base[0][3]) + base[0][10], ymap(max(base[0][9], FLOORD)), f"{base[0][9]:.1e}", dx=-30, dy=-26)
    svg.text(X0 + 8, Y0 + 14, name, size=11, fill=col)
    bottom = Y0 + PH
    if pi == 0:
        better_hint(svg, X0, Y0, PW, PH, where="right", label="smaller", reverse=True)
warn = [f"{len(missing)} cells (all of L = 30) not converged, not drawn"] if missing else []
H = footnote(svg, [f"indep_ell3_544.py {COMMIT}", "#6 zeros: I505-rpi5, I512-rpi5"],
             host_specs() or "rpi5-ubuntu (Pi 5, 8 GB)", warn, bottom + 44, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'zero':>4} {'L':>3} {'N':>4} {'bg':>4} {'tail':>6} {'path':>5} {'|s - s6|':>10}")
for name, z, col, L, N, bg, tl, path, s, d, dx in rows:
    print(f"{z:>4} {L:3d} {N:4d} {bg:>4} {'true1' if tl == 't' else 'yukawa':>6} {path:>5} {d:10.3e}")
for m in missing:
    print(f"not converged: {m[0]} L={m[1]} N={m[2]} {m[3]} {'true1' if m[4] == 't' else 'yukawa'}")
print(f"svg {SVG}")
