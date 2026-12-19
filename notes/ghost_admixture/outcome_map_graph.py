#!/usr/bin/env python3
"""outcome_map.svg of #46 from the stored runs of the map.

    python3 outcome_map_graph.py RAWMAPDIR [--dxc=2e-4] [--dxf=1e-4] [--out=PATH.svg]

Panel 1 is the (p, B) plane: one marker per grid point at dx_f, shape and color by class, a ring where dx_c has another
class, a tick at the midpoint of every bracketed class boundary of dx_f, and the boost-family hyperbola p^2 = p*0^2 + B^2
through the B = 0 first edge of dx_f. Panel 2 is the smallest T_++/(|T_++,N| + |T_++,G|) at the 0.99 snapshot over the
H runs at each B, both dx, on a log axis. A class plane has no better direction, so panel 1 carries no better arrow;
panel 2 has one. Classes are recomputed from the stored runs by omap.classify. Standard library only apart from omap.
"""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_next"))
import omap  # noqa: E402
import omap_map as om  # noqa: E402
from data_graphs import (GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, axes, better_hint, callout, caption,  # noqa: E402
                         footnote, host_specs, legend, marker, nice_log_ticks)

CLASS_ORDER = ("H", "W", "U", "F", "D")
CLASS_STYLE = {"H": (SERIES[0], "circle"), "W": (SERIES[1], "square"), "U": (SERIES[2], "diamond"),
               "F": (SERIES[3], "triangle"), "D": (SERIES[-1], "cross")}
CLASS_NAME = {"H": "H: T++ > 0 (black hole)", "W": "W: T++ < 0 (throat)", "U": "U: sign differs", "F": "F: unreadable end",
              "D": "D: dispersal"}


def git_short(path):
    try:
        return subprocess.check_output(["git", "-C", HERE, "log", "-1", "--format=%h", "--", path], text=True).strip()
    except (subprocess.SubprocessError, OSError):
        return "unknown"


def first_edge(d):
    """Midpoint of the lowest D|non-D boundary at one B, or None."""
    bs = [b for b in om.pairs(d["cls"]) if b[2] == "D"]
    return om.mid(bs[0]) if bs else None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(args) != 1:
        print(__doc__)
        sys.exit(2)
    dxc, dxf = o.get("dxc", "2e-4"), o.get("dxf", "1e-4")
    out = o.get("out", os.path.join(HERE, "outcome_map.svg"))
    dc, df = om.load_dx(args[0], dxc), om.load_dx(args[0], dxf)
    Bs = sorted(df)
    if not Bs:
        raise SystemExit(f"no files for dx_f = {dxf} in {args[0]}")

    pmax = max(max(df[B]["runs"]) for B in Bs) * 1.04
    bmax = max(Bs) * 1.06 + 0.05
    svg = Svg(960)
    X0, Y0, W, H = 78, 74, 800, 430
    caption(svg, 16, 22, "Outcome map of normal plus ghost data (D = 4)",
            f"class of every grid point at dx = {dxf} (marker) and dx = {dxc} (ring where it differs); ticks are bracketed class boundaries")
    legend(svg, X0 + W, 60, [(CLASS_NAME[c], CLASS_STYLE[c][0]) for c in CLASS_ORDER])
    xmap, ymap = axes(svg, X0, Y0, W, H, (0, pmax), (0, bmax), "normal amplitude p", "ghost amplitude B",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")

    e0 = first_edge(df[0.0]) if 0.0 in df else None
    if e0:
        pts = []
        for i in range(0, 101):
            b = bmax * i / 100
            p = math.sqrt(e0 * e0 + b * b)
            if p <= pmax:
                pts.append(f"{xmap(p):.1f},{ymap(b):.1f}")
        svg.add(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{INK_SOFT}" stroke-width="1.5" '
                f'stroke-dasharray="5 4"><title>p^2 = p*0^2 + B^2 with p*0 = {e0:.6g} (B = 0 first edge)</title></polyline>')

    counts = {c: 0 for c in CLASS_ORDER}
    rings = 0
    for B in Bs:
        d = df[B]
        for p in sorted(d["runs"]):
            if d["runs"][p]["stage"] != "grid":
                continue
            c = d["cls"][p]["cls"]
            counts[c] += 1
            col, shape = CLASS_STYLE[c]
            x, y = xmap(p), ymap(B)
            other = dc.get(B, {}).get("cls", {}).get(p)
            tip = f"B {B:g}, p {p:g}: {c} at dx {dxf}" + (f" {d['cls'][p]['sub']}" if d["cls"][p]["sub"] else "")
            if other is not None:
                tip += f"; {other['cls']}{other['sub']} at dx {dxc}"
                if other["cls"] != c:
                    rings += 1
                    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="10" fill="none" stroke="{INK}" stroke-width="1.5"/>')
            marker(svg, shape, x, y, col, tip)
        for b in om.pairs(d["cls"]):
            x = xmap(om.mid(b))
            svg.line(x, ymap(B) - 9, x, ymap(B) + 9, INK, 1)
    if e0:
        svg.text(xmap(e0 * 1.0) + 6, ymap(bmax * 0.97), f"p² = p*₀² + B², p*₀ = {e0:.5f}", size=11, fill=INK_SOFT)

    y2 = Y0 + H + 86
    caption(svg, 16, y2, "Smallest T++ margin over the H runs",
            "min of T++ / (|T++ normal| + |T++ ghost|) at the 0.99 snapshot, per B; higher is farther from a sign change")
    X2, Y2, W2, H2 = X0, y2 + 54, W, 150
    marg = {}
    for name, d in ((dxc, dc), (dxf, df)):
        for B in sorted(d):
            v = [d[B]["runs"][p]["hz"][2]["tpp_rel"] for p, c in d[B]["cls"].items() if c["cls"] == "H"]
            if v:
                marg[(name, B)] = min(v)
    vals = list(marg.values())
    lo = 10 ** math.floor(math.log10(min(vals))) if vals else 1e-12
    hi = 10 ** math.ceil(math.log10(max(vals))) if vals else 1.0
    if hi <= lo:
        hi = lo * 10
    xm2, ym2 = axes(svg, X2, Y2, W2, H2, (0, bmax), (lo, hi, "log"), "ghost amplitude B", "min T++ margin",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.0e}")
    legend(svg, X2 + W2, Y2 - 8, [(f"dx = {dxc}", SERIES[0]), (f"dx = {dxf}", SERIES[1])])
    for (name, col, shape) in ((dxc, SERIES[0], "circle"), (dxf, SERIES[1], "square")):
        for B in Bs:
            if (name, B) in marg:
                marker(svg, shape, xm2(B) + (-4 if name == dxc else 4), ym2(marg[(name, B)]), col,
                       f"B {B:g}, dx {name}: smallest margin {marg[(name, B)]:.3e}")
    better_hint(svg, X2, Y2, W2, H2, "right", label="farther from T++ = 0")

    machine = host_specs()
    warn = []
    if rings:
        warn.append(f"{rings} grid points have another class at dx = {dxc}")
    if counts["W"] or counts["U"]:
        warn.append(f"{counts['W']} W and {counts['U']} U grid points at dx = {dxf}; see outcome_map.md")
    srcs = [f"omap.py {git_short('omap.py')}", f"admix.py {git_short('admix.py')}",
            f"omap_map.py {git_short('omap_map.py')}", f"raw I46-rpi5/map"]
    h = footnote(svg, srcs, machine, warn, Y2 + H2 + 52, repo_url="https://github.com/nmoinvaz/negative-mass")
    with open(out, "w") as f:
        f.write(svg.finish(h))
    print(f"wrote {out}")
    print(f"grid points at dx_f by class: " + ", ".join(f"{c} {counts[c]}" for c in CLASS_ORDER) + f"; rings {rings}")
    print("\n| B | min T++ margin dx_c | min T++ margin dx_f |")
    print("|---|---|---|")
    for B in Bs:
        a, b = marg.get((dxc, B)), marg.get((dxf, B))
        print(f"| {B:g} | {'-' if a is None else f'{a:.3e}'} | {'-' if b is None else f'{b:.3e}'} |")


if __name__ == "__main__":
    main()
