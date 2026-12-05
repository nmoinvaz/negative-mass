"""
Graph of #554: Re s and the signed coupling g of the c03 zero (stars 1.1750 to 1.1875) and of the upper zero (stars 1.0875 to 1.0688) of the compact star,
read off the real-axis resonance of the l = 3 S-matrix.  Re s is -eta of the S-pole; g is the residue of the star's own field at the pole, relative sign
along a family only.  Marker shape: delay sign of the resonance (circle: negative, as for a growing mode).

Reads summary_T_c03.json and summary_T_up.json of the raw folder (written by realaxis554_summary.py T c03|up --out=...), writes realaxis554.svg and prints
the same numbers as a table.  Re s is plotted as measured; no fit or extrapolation is drawn.
Usage: python realaxis554_graph.py [--raw=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I554-rpi5/runs"))
SVG = opts.get("svg", os.path.join(HERE, "realaxis554.svg"))
COMMIT = opts.get("commit", "unrecorded")
FAMS = (("c03", "c03 zero", SERIES[0]), ("up", "upper zero", SERIES[1]))


def load(fam):
    f = os.path.join(RAW, f"summary_T_{fam}.json")
    d = json.load(open(f))
    base = d["results"]["default"]
    return base["members"], base["outcome"], d.get("variant_spread", {}), base.get("g_zero", [])


def machine():
    spec = host_specs()
    if spec:
        return spec
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return ""


data = {fam: load(fam) for fam, _, _ in FAMS}
print("| zero | alpha_0 | Re s = -eta | fit spread | delay sign | g | -eta/g^2 | variant spread of eta |")
print("|---|---|---|---|---|---|---|---|")
for fam, name, _ in FAMS:
    members, outcome, vs, gz = data[fam]
    for m in members:
        v = vs.get(m["alpha"], {}).get("variant_spread")
        print(f"| {name} | {m['alpha']} | {-m['eta']:.4e} | {m['spread']:.1e} | {m['tau_sign']:+d} | {m['g']:+.4e} | {abs(m['eta_over_g2']):.3f} | "
              f"{'-' if v is None else format(v, '.1e')} |")
    print(f"{name}: outcome {outcome}" + "".join(f"; g = 0 near {z['linear']:.5f} (linear between {z['between'][0]:.4f} and {z['between'][1]:.4f})" for z in gz))

svg = Svg(780)
svg.text(16, 26, "Real-axis resonance of the compact star's growing l = 3 zeros: Re s and the coupling g", size=15, fill=INK, weight="bold")
x0p, w, h, gap = 96, 560, 140, 58
y = 62
last = y
for fam, name, color in FAMS:
    members, outcome, _, gz = data[fam]
    al = [float(m["alpha"]) for m in members]
    pad = 0.12 * (max(al) - min(al))
    xr = (min(al) - pad, max(al) + pad)
    res = [-m["eta"] for m in members]
    lo10, hi10 = 10 ** math.floor(math.log10(min(res) / 1.2)), 10 ** math.ceil(math.log10(max(res) * 1.2))
    for panel in (0, 1):
        if panel == 0:
            top = caption(svg, 16, y, f"Re s of the {name} (log scale)", "Re s = -eta of the S-pole on the real axis; fit spreads are below the marker size. Circle: delay sign negative at the star.")
            py = top - 14
            xm, ym = axes(svg, x0p, py, w, h, xr, (lo10, hi10, "log"), "alpha_0", "Re s (1/length)", xfmt=lambda v: f"{v:.4f}", yfmt=lambda v: f"{v:.0e}")
            pts = [(xm(a), ym(r)) for a, r in zip(al, res)]
            for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
                svg.line(xa, ya, xb, yb, INK, 1)
            better_hint(svg, x0p, py, w, h, "right", label="faster growth")
        else:
            g = [m["g"] for m in members]
            top = caption(svg, 16, y, f"Signed coupling g of the {name}",
                          "g = Re[R exp(-i phi0 / 2) i^k], relative sign along the family. Dashed: g = 0. Shaded: g changes sign.")
            py = top - 14
            gm = max(abs(v) for v in g)
            xm, ym = axes(svg, x0p, py, w, h, xr, (-1.25 * gm, 1.25 * gm), "alpha_0", "g (relative units)", xfmt=lambda v: f"{v:.4f}", yfmt=lambda v: f"{v:.1e}")
            svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
            pts = [(xm(a), ym(v)) for a, v in zip(al, g)]
            for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
                svg.line(xa, ya, xb, yb, INK, 1)
            for z in gz:
                xa, xb = xm(z["between"][0]), xm(z["between"][1])
                svg.add(f'<rect x="{min(xa, xb):.1f}" y="{py}" width="{abs(xb - xa):.1f}" height="{h}" fill="{SERIES[3]}" fill-opacity="0.18"/>')
                lab = f"g = 0 near {z['linear']:.4f} (interpolated)"
                xz = xm(z["linear"])
                dx = 60 if xz + 60 + 6.5 * len(lab) < 760 else -60          # keep the label inside the canvas
                callout(svg, xz, ym(0), lab, dx=dx, dy=-42)
        for m, (px, pyy) in zip(members, pts):
            tip = (f"alpha_0 {m['alpha']} ({name}): Re s {-m['eta']:.4e} (fit spread {m['spread']:.1e}), g {m['g']:+.4e}, "
                   f"delay sign {m['tau_sign']:+d}, -eta/g^2 {abs(m['eta_over_g2']):.3f}")
            marker(svg, "circle" if m["tau_sign"] < 0 else "diamond", px, pyy, color, tip)
        y = py + h + gap
        last = y
    y += 6
legend(svg, x0p + w, y - 8, [("c03", SERIES[0]), ("upper", SERIES[1])])
warn = ["numerical evidence", "g: the scale is not meaningful, only its sign along a family", "g = 0 is interpolated between stars, no star lies there"]
height = footnote(svg, [f"realaxis554_summary.py {COMMIT}", "realaxis554_run.py, realaxis554_est.py", "raw I554-rpi5"],
                  machine() + ", one thread, nice 10", warn, last + 4, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
