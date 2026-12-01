"""
Graph of #502: Re s of #366's two growing l = 2 polar zeros and kappa_eff - kappa_c at gamma = 1e-4, along the compact phantom family from
alpha_0 = 1.30 to 1.25 in steps of at most 0.01 (halved where a root moves more than ten times the previous move).

Reads the fine tracks (compact_polar_track502_fine.py track) and the kappa files (compact_polar_track502.py kappa) of the raw folder I502-rpi5,
writes compact_polar_track502.svg and prints the same numbers as a table.
Usage: python compact_polar_track502_graph.py [--raw=DIR] [--fine=A.json,B.json] [--kappa=K.json,KF.json] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I502-rpi5"))
FINE = opts.get("fine", f"{RAW}/runs/fine_s1.json,{RAW}/runs/fine_s2.json").split(",")
KAPPA = opts.get("kappa", f"{RAW}/runs/kappa.json,{RAW}/runs/kappa_fine.json").split(",")
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_track502.svg"))
COMMIT = opts.get("commit", "unrecorded")
BOX_MIN_RE = 1e-5     # compact_polar_track502.BOX_MIN_RE: below this a box count does not resolve the sign of Re s
XLO, XHI = 1.245, 1.305

tracks = [json.load(open(f)) for f in FINE]
kstar = {}
for f in KAPPA:
    for st in json.load(open(f))["stars"]:
        kstar[round(st["alpha"], 4)] = st
kal = sorted(a for a in kstar if XLO <= a <= XHI)


def accepted(tr):
    return [s for s in tr["stars"] if s.get("ok")]


print("| alpha_0 | zero | Re s | Im s | move | class | spread over 8 | kappa_eff - kappa_c at gamma 1e-4 | gamma negative |")
print("|---|---|---|---|---|---|---|---|---|")
for tr in tracks:
    prev = None
    for st in accepted(tr):
        k = kstar.get(round(st["alpha"], 4))
        kd = f"{k['rows'][0]['diff']:+.3e}" if k else "-"
        kn = f"{sum(r['diff'] < 0 for r in k['rows'])} of {len(k['rows'])}" if k else "-"
        sp = f"{st['spread']:.1e}" if st.get("spread") is not None else "-"
        mv = f"{abs(complex(*st['s']) - prev):.2e}" if prev is not None else "-"
        print(f"| {st['alpha']:.4f} | {tr['zero']} | {st['s'][0]:+.4e} | {st['s'][1]:+.9f} | {mv} | {st['class']} | {sp} | {kd} | {kn} |")
        prev = complex(*st["s"])
    if tr["lost_at"] or tr["given_up_at"]:
        x = tr["attempts"][-1]
        print(f"| {x['alpha']:.4f} | {tr['zero']} | {x['s'][0]:+.4e} | {x['s'][1]:+.9f} | {x['move']:.2e} | {tr['reason']} (lost or given up) | - | - | - |")
for a in kal:
    if not any(abs(a - s["alpha"]) < 1e-9 for tr in tracks for s in accepted(tr)):
        k = kstar[a]
        print(f"| {a:.4f} | - | - | - | - | - | - | {k['rows'][0]['diff']:+.3e} | {sum(r['diff'] < 0 for r in k['rows'])} of {len(k['rows'])} |")


def scale(vmax):
    """power of ten that puts the largest |value| in [1, 10)"""
    return 0 if vmax == 0 else math.floor(math.log10(vmax))


def machine():
    """host_specs() reads only x86 'model name' lines and returns '' on this aarch64 board"""
    spec = host_specs()
    if spec:
        return spec
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return ""


svg = Svg(780)
svg.text(16, 26, "Re s of the two growing l = 2 zeros and kappa_eff - kappa_c along the compact phantom family", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact phantom star, alpha_0 = 1.30 down to 1.25 (#502)",
              "Secant continuation of both zeros of #6's polar determinant D(s); a step that moves the root 10x more than the last is halved.")
x0p, w, h, gap = 96, 560, 130, 62


def panel(ypos, title, sub, yvals, ylabel):
    vmax = max(abs(v) for v in yvals) or 1.0
    e = scale(vmax)
    lo, hi = min(min(yvals), 0.0) / 10 ** e, max(max(yvals), 0.0) / 10 ** e
    pad = 0.12 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    t = caption(svg, 16, ypos, title, sub)
    xm, ym = axes(svg, x0p, t - 14, w, h, (XLO, XHI), (lo, hi), "alpha_0 (the family is followed from 1.30 toward 1.25)",
                  f"{ylabel} (x1e{e})" if e else ylabel, xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    return xm, ym, e, t - 14


y = top + 6
for i, tr in enumerate(tracks):
    acc = accepted(tr)
    xm, ym, e, py = panel(y, f"{tr['zero']}: Re s of the zero (Im s {acc[0]['s'][1]:.4f} at 1.30)",
                          "Dashed: Re s = 0. Circle: growing at all 8 variants (triangle: decaying). Shading marks a bracketing pair, if one exists.",
                          [s["s"][0] for s in acc], "Re s")
    col = SERIES[i]
    pts = [(xm(s["alpha"]), ym(s["s"][0] / 10 ** e)) for s in acc]
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        svg.line(xa, ya, xb, yb, col, 2)
    for s, (px, pyy) in zip(acc, pts):
        tip = (f"{tr['zero']} alpha_0 {s['alpha']:.4f}: s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s['class']}, |D| {s['absD']:.1e}, "
               f"move {s.get('move', 0):.2e}, step {s.get('h', 0):.4f}")
        marker(svg, "triangle-down" if s["class"] == "decaying" else "circle", px, pyy, col, tip)
        if abs(s["s"][0]) < BOX_MIN_RE:
            svg.text(px - 10, pyy + 4, "|Re s| < 1e-5: not resolved by a box count", size=10, anchor="end")
    br = tr.get("bracket")
    if br:
        xa, xb = xm(br[0]), xm(br[1])
        svg.add(f'<rect x="{xb:.1f}" y="{py}" width="{xa - xb:.1f}" height="{h}" fill="{col}" fill-opacity="0.12"/>')
        lab = next(s for s in acc if abs(s["alpha"] - br[1]) < 1e-9)
        callout(svg, xm(br[1]), ym(lab["s"][0] / 10 ** e), f"Re s changes sign between {br[1]:.4f} and {br[0]:.4f}", dx=40, dy=-34)
    elif tr["lost_at"] or tr["given_up_at"]:
        x = tr["attempts"][-1]
        svg.text(x0p + w - 6, py + 0.66 * h, f"{'lost' if tr['lost_at'] else 'given up'} at {x['alpha']:.4f} ({tr['reason']}): "
                 f"last iterate {x['s'][0]:+.3e} {x['s'][1]:+.4f}i, |D| {x['absD']:.1e}", size=11, fill=INK, anchor="end", weight="bold")
    else:
        svg.text(x0p + w - 6, py + 0.66 * h, "no sign change down to 1.25: Re s stays positive and grows", size=11, fill=INK, anchor="end", weight="bold")
    better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap + 10

kv = [kstar[a]["rows"][0]["diff"] for a in kal]
xm, ym, e, py = panel(y, "kappa gap = kappa_eff - kappa_c at gamma = 1e-4, l = 2 (#6)",
                      "Same stars. Negative: kappa_eff is below the critical value. Shading marks the pair of stars that brackets the sign change.",
                      kv, "kappa gap")
col = SERIES[2]
kpts = [(xm(a), ym(kstar[a]["rows"][0]["diff"] / 10 ** e)) for a in kal]
for (xa, ya), (xb, yb) in zip(kpts[:-1], kpts[1:]):
    svg.line(xa, ya, xb, yb, col, 2)
for a, (px, pyy) in zip(kal, kpts):
    k = kstar[a]
    neg = [r["gamma"] for r in k["rows"] if r["diff"] < 0]
    marker(svg, "diamond", px, pyy, col, f"alpha_0 {a:.4f}: kappa_eff - kappa_c at gamma 1e-4 = {k['rows'][0]['diff']:+.3e}; negative at {len(neg)} of "
           f"{len(k['rows'])} gamma" + (f", up to {max(neg):.3e}" if neg else ""))
kb = next(((a0, a1) for a0, a1 in zip(kal[:-1], kal[1:]) if kstar[a0]["rows"][0]["diff"] > 0 > kstar[a1]["rows"][0]["diff"]), None)
if kb:
    svg.add(f'<rect x="{xm(kb[0]):.1f}" y="{py}" width="{xm(kb[1]) - xm(kb[0]):.1f}" height="{h}" fill="{col}" fill-opacity="0.12"/>')
    callout(svg, xm(kb[1]), ym(kstar[kb[1]]["rows"][0]["diff"] / 10 ** e), f"negative at {kb[1]:.2f}, positive at {kb[0]:.2f}", dx=-26, dy=0)
    print(f"kappa_eff - kappa_c at gamma 1e-4 first goes negative between alpha_0 {kb[0]:.4f} and {kb[1]:.4f}")
better_hint(svg, x0p, py, w, h, "right", label="more unstable", reverse=True)

warn = []
if any(abs(s["s"][0]) < BOX_MIN_RE for tr in tracks for s in accepted(tr)):
    warn.append("|Re s| < 1e-5 is not resolved by a box count")
for tr in tracks:
    if tr["lost_at"] or tr["given_up_at"]:
        warn.append(f"{tr['zero']} {'lost' if tr['lost_at'] else 'given up'} at {(tr['lost_at'] or tr['given_up_at']):.4f}")
warn.append("numerical evidence, one determinant D (#6's polar_solver)")
height = footnote(svg, [f"compact_polar_track502_fine.py {COMMIT}", "#6 compact_polar.py, #366 compact_polar_zero366.py", "raw I502-rpi5"],
                  machine() + ", one thread, nice 10", warn, py + h + 52, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
