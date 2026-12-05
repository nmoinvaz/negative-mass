"""
Graph of #555: the trapped modes below 1 - omega (circles, all of energy sign -1) and the known growing zeros (diamonds, at Im s) of the
compact star, per l = 2 to 5, at alpha_0 = 1.30 and 1.10.  Colors give the status of a mode; a diamond is red when the rule of record did
not return its zero.  Reads the summary of count555_compare.py (--out=summary.json); prints the same numbers as a table.

Run: count555_graph.py --summary=RAW/summary.json --svg=RAW/count555_modes.svg [--commit=HASH]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser("~/Source/negative-mass-raw/I555-rpi5")
SUMMARY = opts.get("summary", os.path.join(RAW, "summary.json"))
SVG = opts.get("svg", os.path.join(RAW, "count555_modes.svg"))
COMMIT = opts.get("commit", "unrecorded")
C_MATCH, C_CAND, C_PRED, C_MISS = SERIES[0], SERIES[1], SERIES[2], SERIES[7]
DY = 0.2          # a circle sits DY above its l row and a diamond DY below it
ILFMT = lambda v: str(int(round(v))) if abs(v - round(v)) < 1e-9 else ""


def machine():
    spec = host_specs()
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return spec


def rows_of(s):
    """(sigma, status, title) of each trapped mode and (im_s, found, title) of each known zero of one run."""
    found = {r["sigma_T"] for r in s["matches"] if r["matched"]}
    modes, zeros = [], []
    for m in s["modes"]:
        sig = m["sigma_T"]
        if s["ell"] >= 4:
            st = "pred"
        else:
            st = "match" if sig in found else "cand"
        modes.append((sig, st, f"l = {s['ell']}, sigma_T = {sig:.7f}, energy sign {m['sign']}, {m['n_members']} walls, spread {m['spread']:.1e}"))
    for r in s["matches"]:
        zeros.append((r["im_s"], r["matched"], f"known {r['zero']} (l = {s['ell']}): Im s = {r['im_s']:.7f}, Re s = {r['re_s']:.3e}, {r['source']}; "
                      + (f"found, dsigma {r['dsigma']:.1e}" if r["matched"] else "not returned by the rule")))
    return modes, zeros


summ = json.load(open(SUMMARY))["runs"]
STAR = (("1.30", "alpha_0 = 1.30"), ("1.10", "alpha_0 = 1.10"))
W, X0, PW, PH = 840, 84, 700, 190
svg = Svg(W)
y = 22
callouts = {"1.30": [(2, "zero", 0, "s1 not found, Re s 9.9e-5", 40, -34), (2, "mode", 2, "eta <~ 2e-11", -40, -8)],
            "1.10": [(2, "zero", 0, "s1 not found, Re s 1.4e-4", 40, -34)]}
print("alpha_0  l  1-omega     trapped modes (sigma_T, status)                              known zeros (Im s, found)")
for a, name in STAR:
    om = summ[f"a{a}_l2"]["one_minus_omega"]
    y = caption(svg, 16, y, f"Trapped modes below 1 - omega, {name}",
                "circle: trapped mode of the wall-closed star (all negative energy); diamond: known growing zero at Im s; threshold 1 - omega dashed")
    xm, ym = axes(svg, X0, y, PW, PH, (0.0, 0.6), (1.5, 5.5), "frequency sigma", "angular index l", xfmt=lambda v: f"{v:.1f}", yfmt=ILFMT)
    tx = xm(om)
    svg.add(f'<line x1="{tx:.1f}" y1="{y}" x2="{tx:.1f}" y2="{y + PH}" stroke="{INK_SOFT}" stroke-width="1.2" stroke-dasharray="4 3"/>')
    svg.text(tx, y - 5, f"1 - omega = {om:.4f}", size=10, anchor="middle")
    spots = {}
    for ell in (2, 3, 4, 5):
        s = summ[f"a{a}_l{ell}"]
        modes, zeros = rows_of(s)
        for sig, found, tip in zeros:
            px, py = xm(sig), ym(ell - DY)
            marker(svg, "diamond", px, py, C_MATCH if found else C_MISS, tip)
            spots[(ell, "zero", len(spots))] = (px, py)
        for sig, st, tip in modes:
            px, py = xm(sig), ym(ell + DY)
            marker(svg, "circle", px, py, {"match": C_MATCH, "cand": C_CAND, "pred": C_PRED}[st], tip)
            spots[(ell, "mode", len(spots))] = (px, py)
        print(f"{a:7s}  {ell}  {om:.6f}  " + ", ".join(f"{sg:.6f} {st}" for sg, st, _ in modes).ljust(60)
              + "  " + ", ".join(f"{z:.6f} {'found' if f else 'MISSED'}" for z, f, _ in zeros))
    for ell, kind, idx, label, dx, dy in callouts[a]:
        cand = [p for k, p in spots.items() if k[0] == ell and k[1] == kind]
        cand.sort()
        if idx < len(cand):
            callout(svg, cand[idx][0], cand[idx][1], label, dx, dy)
    y += PH + 54
legend(svg, X0 + PW, y + 8, [("matches a known zero", C_MATCH), ("no known zero (l = 2, 3)", C_CAND), ("l = 4, 5 prediction", C_PRED), ("known zero not found", C_MISS)])
warn = ["numerical evidence", "the rule misses modes with eta >~ 1e-4 (planted-large), so l = 2 and the lowest l = 4, 5 modes may be undercounted",
        "no known zeros exist at l = 4, 5"]
height = footnote(svg, [f"count555_graph.py {COMMIT}", "count555_run.py, count555_compare.py", "raw I555-rpi5"], machine() + ", one thread, nice 10", warn, y + 14,
                  "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
