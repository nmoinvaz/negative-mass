#!/usr/bin/env python3
"""Figure of #231: the event time of #213's D = 5 collapse control against h, and the ratio of its successive differences.
usage: python3 ct_convergence_graph.py --raw=DIR [OUT.svg]     (records: negative-mass-raw I231-dh610, as ct_convergence.py analyze reads them; OUT defaults to ct_convergence.svg here)
The numbers are those of ct_convergence.py's functions (load_runs, series, ratios, fit_powers). The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402
import ct_convergence as ct               # noqa: E402

args = [a for a in sys.argv[1:] if not a.startswith("--")]
raw = next(a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--raw="))
out = args[0] if args else os.path.join(HERE, "ct_convergence.svg")
S = ct.load_runs(raw)
TR, TL = ct.CRIT["tol_ref"], ct.CRIT["tol_lo"]
LEVELS = (0, 1, 2, 3, 4, 5, 6)

# (label, kind, tol, which, shape, slot)
SER = [("normal, tol 1e-2, interpolated", "normal", TR, "interp", "circle", 0),
       ("normal, tol 1e-3, interpolated", "normal", TL, "interp", "square", 1),
       ("normal, tol 1e-2, first trapped cell", "normal", TR, "cell", "diamond", 2),
       ("ghost, tol 1e-2, interpolated", "ghost", TR, "interp", "triangle", 3)]


def limit(ls, hs, ts):
    """t_inf from the (2, 4, 6) fit on the finest four levels."""
    return float(ct.fit_powers(hs[-4:], ts[-4:], (2, 4, 6))[0])


print("series, level m, h, t, t - t_inf, ratio of the next two differences")
data = []
for label, kind, tol, which, shape, slot in SER:
    ls, hs, ts = ct.series(S, kind, LEVELS, tol, "interp")
    tinf = limit(ls, hs, ts)
    _, _, tw = ct.series(S, kind, LEVELS, tol, which)
    rs = ct.ratios(tw)
    data.append((label, kind, tol, which, shape, slot, ls, hs, tw, tinf, rs))
    print(f"{label}: t_inf = {tinf:.5f} (quadruple fit, levels m = {ls[-4]}..{ls[-1]})")
    for k, (m, h, t) in enumerate(zip(ls, hs, tw)):
        print(f"  m = {m} h = {h:.6f} t = {t:.5f} t - t_inf = {t - tinf:+.3e}" + (f" r = {rs[k]:.3f}" if k < len(rs) else ""))

svg = dg.Svg(760)
X0, PW, PH = 92, 560, 230
y = 28
y = dg.caption(svg, 16, y, "Event-time error against h: second order for the interpolated time, row-quantized for the first trapped cell",
               "|t - t_inf| of the first-trapped-cell event at D = 5 (X = 12); t_inf from the (2, 4, 6) fit on the finest four levels. Dashed: h^2.")
xm, ym = dg.axes(svg, X0, y, PW, PH, (7e-5, 1.5e-2, "log"), (3e-6, 0.3, "log"), "grid spacing h", "|t - t_inf| (a)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
t0 = [d for d in data if d[0].startswith("normal, tol 1e-2, interp")][0]
anc = (t0[7][3], abs(t0[8][3] - t0[9]))     # the guide passes through the normal pulse's interpolated time at m = 3
for p, dash in ((2, "5 4"),):
    pts = [(h, anc[1] * (h / anc[0]) ** p) for h in (7e-5, 1.5e-2)]
    svg.add(f'<polyline fill="none" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="{dash}" points="' + " ".join(f"{xm(h):.1f},{ym(v):.1f}" for h, v in pts) + '"/>')
pxa = {i: {m: (xm(h), ym(abs(t - d[9]))) for m, h, t in zip(d[6], d[7], d[8]) if abs(t - d[9]) > 0} for i, d in enumerate(data)}
pxa = dg.dodge_markers(pxa, step=7.0)
for i, (label, kind, tol, which, shape, slot, ls, hs, tw, tinf, rs) in enumerate(data):
    for m, h, t in zip(ls, hs, tw):
        if m in pxa[i]:
            dg.marker(svg, shape, pxa[i][m][0], pxa[i][m][1], dg.SERIES[slot], f"{label}: m = {m}, h = {h:.6f}, |t - t_inf| = {abs(t - tinf):.3e}")
dg.legend(svg, X0 + PW, y - 10, [(d[0], dg.SERIES[d[5]]) for d in data[:2]])
dg.legend(svg, X0 + PW, y + 6, [(d[0], dg.SERIES[d[5]]) for d in data[2:]])
dg.better_hint(svg, X0, y, PW, PH, "right", label="smaller error", reverse=True)

y1 = y + PH + 70
y = dg.caption(svg, 16, y1, "Ratio of successive differences of the event time (second order: 4)",
               "r = (t_m - t_{m-1}) / (t_{m+1} - t_m) at the middle h; shaded: #213's order band, log2 r in [1.75, 2.25].")
xm2, ym2 = dg.axes(svg, X0, y, PW, PH, (7e-5, 1.5e-2, "log"), (1.0, 8.0), "grid spacing h at the middle level", "ratio of successive differences", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
lo, hi = ct.band()
svg.add(f'<rect x="{X0}" y="{ym2(hi):.1f}" width="{PW}" height="{ym2(lo) - ym2(hi):.1f}" fill="{dg.SERIES[2]}" fill-opacity="0.12"/>')
svg.add(f'<line x1="{X0}" y1="{ym2(4):.1f}" x2="{X0 + PW}" y2="{ym2(4):.1f}" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="1.5 3"/>')
pxb = {i: {ls[k + 1]: (xm2(hs[k + 1]), ym2(r)) for k, r in enumerate(rs) if r == r and 1.0 <= r < 8.0} for i, (label, kind, tol, which, shape, slot, ls, hs, tw, tinf, rs) in enumerate(data)}
pxb = dg.dodge_markers(pxb, step=7.0)
for i, (label, kind, tol, which, shape, slot, ls, hs, tw, tinf, rs) in enumerate(data):
    for k, r in enumerate(rs):
        if ls[k + 1] in pxb[i]:
            dg.marker(svg, shape, pxb[i][ls[k + 1]][0], pxb[i][ls[k + 1]][1], dg.SERIES[slot], f"{label}: middle h = {hs[k + 1]:.6f} (m = {ls[k + 1]}), r = {r:.3f}")
first = data[0]
dg.callout(svg, xm2(first[7][1]), ym2(first[10][0]), f"{first[10][0]:.2f}: the first ratio of the four-h set", dx=40, dy=40)
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"ct_convergence_graph.py at negative-mass {commit}", "runs: ct_convergence.py job (I231-dh610), dn.row_step unchanged"], dg.host_specs(), [],
                     y1 + PH + 100, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
