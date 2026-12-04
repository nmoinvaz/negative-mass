"""
Graph of #541: offset of the binary128 s_3a zeros from #6's s_3a against the box length L, on #532's old backgrounds
and on the part-1 backgrounds.

One marker per converged cell (circle: background A, outer radius 120/130; square: B, 150), the cells of one L spread
sideways only so equal values stay visible.  Reads the QNEWTON lines through indep_bg541_s.read, writes the SVG and prints
the same numbers as a table.  The horizontal line is the coordinator's gate of 1e-6.
Usage: python indep_bg541_graph.py [--raw=DIR] [--old=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402
from indep_bg541_s import read  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I541-rpi5"))
OLD = os.path.expanduser(opts.get("old", "~/Source/negative-mass-raw/I532-rpi5/logs/real"))
SVG = opts.get("svg", os.path.join(RAW, "graph", "indep_bg541_offset.svg"))
COMMIT = opts.get("commit", "unrecorded")
REF = complex(-1.062289865e-07, 0.133217383804)
GATE = 1e-6

# #532's cells of s_3a on its old backgrounds (the L = 60 cell is P0; L = 90 never converged)
old_logs = [os.path.join(OLD, n + ".log") for n in (
    "P0_3a_L60_N541", "P1_3a_L70_N631", "P2_R150_3a_L70_N631", "P2_N_3a_L70_N691",
    "P1_3a_L80_N721", "P2_R150_3a_L80_N721", "P2_N_3a_L80_N661", "P2_N_3a_L80_N801")]
new_logs = sorted(p for pat in ("p2_c_*_3a_*", "p2_x_*_3a_*", "p2_xl_*_3a_*") for p in glob.glob(os.path.join(RAW, "logs", pat + ".log")))
OLDZ = read(old_logs)
NEWZ = read(new_logs)
for z in OLDZ:                       # the P0 log has no --bgfile on its first line; it ran on R130
    if z["bg"] == "?":
        z["bg"] = "A"

series = [("#532, old backgrounds", OLDZ, SERIES[1]), ("part 1 backgrounds", NEWZ, SERIES[0])]
shape = {"A": "circle", "B": "square"}
Ls = sorted({z["L"] for _, zs, _ in series for z in zs})
rows = []
for name, zs, col in series:
    for L in Ls:
        g = [z for z in zs if z["L"] == L]
        for i, z in enumerate(g):
            rows.append((name, col, L, z, abs(z["s"] - REF), (i - (len(g) - 1) / 2) * 5 + (-7 if name.startswith("#532") else 7)))

W, X0, Y0, PW, PH = 640, 90, 72, 470, 320
svg = Svg(W)
caption(svg, 16, 22, "offset of the binary128 s_3a from #6's s_3a against L",
        "one marker per converged cell; circle: outer radius 120 (new) or 130 (old), square: 150; smaller is better")
xmap, ymap = axes(svg, X0, Y0, PW, PH, (55, 95), (1e-9, 1e-3, "log"), "box length L (units of r)", "|s - s_3a(#6)| (units of s)",
                  xfmt=lambda v: f"{v:g}" if v in (60, 70, 80, 90) else "",
                  yfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "")
svg.line(X0, ymap(GATE), X0 + PW, ymap(GATE), INK_SOFT, 1.5)
svg.text(X0 + PW - 4, ymap(GATE) - 5, "gate 1e-6", size=11, fill=INK_SOFT, anchor="end")
for name, col, L, z, d, dx in rows:
    marker(svg, shape.get(z["bg"], "triangle"), xmap(L) + dx, ymap(max(d, 1e-9)), col,
           f"{name}: L = {L:g}, N = {z['N']}, outer radius {z['bg']}: {d:.3e}")
worst = max((r for r in rows if r[0].startswith("#532") and r[2] == 80), key=lambda r: r[4])
callout(svg, xmap(80) + worst[5], ymap(worst[4]), f"{worst[4]:.1e}", dx=-20, dy=-24)
better_hint(svg, X0, Y0, PW, PH, where="right", label="smaller", reverse=True)
legend(svg, X0 + PW, Y0 - 12, [(n, c) for n, _, c in series])
H = footnote(svg, [f"indep_bg541_graph.py {COMMIT}", "#532 logs I532-rpi5/logs/real", "indep_moment532_quad.py"],
             host_specs() or "rpi5-ubuntu, Raspberry Pi 5, 4 cores, 8 GB", [], Y0 + PH + 44, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'series':>22} {'L':>4} {'N':>4} {'bg':>2} {'|s - s_3a(#6)|':>14}")
for name, col, L, z, d, dx in rows:
    print(f"{name:>22} {L:4g} {z['N']:4d} {z['bg']:>2} {d:14.3e}")
print(f"svg {SVG}")
