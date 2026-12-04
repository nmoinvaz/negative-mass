"""
Graph of #547: the search for the alpha_0 = 1.30 star's l = 3 zeros from a grid of starts that is not #6's.

Left: every start of the grid (two columns, Re s = 0.0025 and 0.0075; 132 rows, Im s = 0.01375 to 0.99625), colored by
where Newton ended. Right: the distinct converged zeros, Im s against Re s, a circle where the N rule counts it as a
zero (stable from L = 50 to (60, 541), moves under `ell`), a square where it does not. Reads the logs through
indep_ell3_547_record.Rec, the same cluster and N rule as the checks, writes the SVG and prints the same numbers.
Usage: python indep_ell3_547_graph.py [--raw=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import contextlib
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
from data_graphs import SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker, segment  # noqa: E402
from indep_ell3_547_record import Rec, key  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAWROOT = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw"))
SVG = opts.get("svg", os.path.join(RAWROOT, "I547-rpi5", "graph", "indep_ell3_547_search.svg"))
COMMIT = opts.get("commit", "unrecorded")

rec = Rec(RAWROOT)
found, miss, extra, _ = rec.collect("a", G.starts(), "g_row")
cl = rec.clusters(found)
with contextlib.redirect_stdout(io.StringIO()):
    verdict = rec.stage_n(cl)

CLASSES = [("lower zero of #6", SERIES[0]), ("upper zero of #6", SERIES[1]), ("other zero (N rule)", SERIES[2]),
           ("other converged, not a zero", SERIES[3]), ("not converged", SERIES[-1])]
klass = {}
for c in cl:
    v = verdict[c["id"]]
    z = v["known"]
    k = 0 if z == "lo" else 1 if z == "up" else 2 if v["zero"] else 3
    for sk in c["starts"]:
        klass[sk] = k
for sk, c in found.items():
    if not c["conv"]:
        klass[sk] = 4

W, PH, X0A, PWA, X0B, PWB, Y0 = 760, 540, 84, 120, 330, 380, 108
svg = Svg(W)
caption(svg, 16, 22, "Newton starts of the l = 3 search at alpha_0 = 1.30, (L, N) = (50, 451)",
        "left: every declared start, colored by its end; right: the distinct converged zeros")
legend(svg, W - 16, 64, [(n, c) for n, c in CLASSES[:3]])
legend(svg, W - 16, 82, [(n, c) for n, c in CLASSES[3:]])
xa, ya = axes(svg, X0A, Y0, PWA, PH, (0, 0.01), (0, 1), "Re s of the start (units of s)", "Im s (units of s)",
              xfmt=lambda v: f"{v:g}" if v in (0, 0.005, 0.01) else "", yfmt=lambda v: f"{v:g}")
row_h = PH / 1.0 * 0.0075
for i, im in enumerate(G.IM_ROWS):
    for re in G.RE_COLS:
        sk = key(complex(re, im))
        k = klass.get(sk)
        if k is None:
            continue
        c = found[sk]
        segment(svg, xa(re - 0.0025), xa(re + 0.0025), ya(im) - row_h / 2, max(row_h - 1, 1.5), CLASSES[k][1],
                f"start {re:g}{im:+.5f}i: {CLASSES[k][0]}" + (f", ends {c['s'].real:.6e} {c['s'].imag:+.9f}i" if c["conv"] else ""))
pos = [c for c in cl if c["s"].real > 0]
neg = [c for c in cl if c["s"].real <= 0]
xb, yb = axes(svg, X0B, Y0, PWB, PH, (1e-10, 1e-1, "log"), (0, 1), "Re s of the zero (units of s)", "Im s (units of s)",
              xfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "", yfmt=lambda v: f"{v:g}")
for c in pos:
    v = verdict[c["id"]]
    k = 0 if v["known"] == "lo" else 1 if v["known"] == "up" else 2 if v["zero"] else 3
    r = v["r"]
    marker(svg, "circle" if v["zero"] else "square", xb(max(c["s"].real, 1e-10)), yb(c["s"].imag), CLASSES[k][1],
           f"{c['id']}: s = {c['s'].real:.6e} {c['s'].imag:+.9f}i, {c['n']} starts, |s60 - s| = "
           + ("n/a" if r["d60"] is None else f"{r['d60']:.2e}") + f", counts as a zero: {'yes' if v['zero'] else 'no'}")
for z, name, dx in (("lo", "lower zero", 60), ("up", "upper zero", 60)):
    for c in pos:
        if verdict[c["id"]]["known"] == z:
            callout(svg, xb(c["s"].real), yb(c["s"].imag), name, dx=dx, dy=-18)
bottom = Y0 + PH
warn = []
if neg:
    warn.append(f"{len(neg)} zeros with Re s <= 0 are in the table, not drawn (log axis)")
if miss:
    warn.append(f"{len(miss)} declared starts have no log line")
H = footnote(svg, [f"indep_ell3_547.py via indep_ell3_544.py {COMMIT}", "#6 zeros: I505-rpi5, I512-rpi5"],
             host_specs() or "rpi5-ubuntu (Pi 5, 8 GB)", warn, bottom + 44, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'class':<30} {'starts':>6}")
for k, (name, _) in enumerate(CLASSES):
    print(f"{name:<30} {sum(1 for v in klass.values() if v == k):6d}")
print(f"{'id':>4} {'n':>3} {'Re s':>12} {'Im s':>12} {'|s60-s|':>9} {'|s_ell-s|':>9} {'zero':>4}")
for c in cl:
    v = verdict[c["id"]]
    r = v["r"]
    f = lambda x: "n/a" if x is None else f"{x:.2e}"
    print(f"{c['id']:>4} {c['n']:3d} {c['s'].real:12.4e} {c['s'].imag:12.9f} {f(r['d60']):>9} {f(r['dell']):>9} "
          f"{'yes' if v['zero'] else 'no':>4}")
print(f"svg {SVG}")
