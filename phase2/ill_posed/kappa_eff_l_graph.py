"""
Graph of #110: the phantom star's kappa_eff(l, gamma) against kappa_c(R, l), l = 2 to 40 (omega = 0.7603).

Panel A: min over the 31 gamma rows of kappa_eff - kappa_c, and min of kappa_eff, against l.
Panel B: kappa_eff - kappa_c against gamma for a few l.  Both read the table csv of kappa_eff_l.py --table and the per-l csvs.
Prints the plotted numbers as a table.

Run: kappa_eff_l_graph.py --table=kappa_eff_l_table.csv --dirs=RAW/repro,RAW/runs --svg=kappa_eff_l.svg [--low=RAW/lowgamma] [--commit=HASH] [--pick=2,3,4,8,16,40]
--low adds the gamma = 1e-5 .. 1e-4 rows of kappa_eff_lowgamma.py for the l that have them (2 and 3).
"""
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, legend, marker, better_hint  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser("~/Source/negative-mass-raw/I110-rpi5")
TABLE = opts.get("table", os.path.join(HERE, "kappa_eff_l_table.csv"))
DIRS = [os.path.expanduser(d) for d in opts.get("dirs", f"{RAW}/repro,{RAW}/runs").split(",")]
SVG = opts.get("svg", os.path.join(HERE, "kappa_eff_l.svg"))
COMMIT = opts.get("commit", "unrecorded")
LOW = os.path.expanduser(opts["low"]) if "low" in opts else None
PICK = [int(v) for v in opts.get("pick", "2,3,4,8,16,40").split(",")]


def machine():
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return ""


def per_l_csv(ell):
    for d in DIRS:
        hits = glob.glob(os.path.join(d, f"kappa_eff_l{ell}_w*.csv"))
        if hits:
            return hits[0]
    raise SystemExit(f"no csv for l = {ell} in {DIRS}")


def low_rows(ell):
    if LOW is None:
        return []
    hits = glob.glob(os.path.join(LOW, f"kappa_eff_l{ell}_w*.csv"))
    return [(float(r["gamma"]), float(r["kappa_eff"]), float(r["kappa_c"])) for r in csv.DictReader(open(hits[0]))] if hits else []


def merged(ell):
    rows = {}
    for r in csv.DictReader(open(per_l_csv(ell))):
        rows[float(r["gamma"])] = (float(r["kappa_eff"]), float(r["kappa_c"]))
    for g, k, c in low_rows(ell):
        if not any(abs(g / g0 - 1) < 1e-9 for g0 in rows):
            rows[g] = (k, c)
    return [(g, *rows[g]) for g in sorted(rows)]


def zero_bracket(rows):
    return [(a[0], b[0]) for a, b in zip(rows, rows[1:]) if (a[1] > 0) != (b[1] > 0)]


table = {int(r["l"]): r for r in csv.DictReader(open(TABLE))}
ls = sorted(table)
min_d = [float(table[l]["min_ke_minus_kc"]) for l in ls]
min_k = [float(table[l]["min_ke"]) for l in ls]
abs_kc = [-float(table[l]["kappa_c"]) for l in ls]
W, X0, PW, PH = 840, 92, 690, 230
svg = Svg(W)
y = 22
y = caption(svg, 16, y, "Minimum of kappa_eff - kappa_c and of kappa_eff over the 31 gamma rows, against l",
            "omega = 0.7603, R = 1653.57 |M|; circle: min (kappa_eff - kappa_c); square: min kappa_eff; triangle: same with gamma = 1e-5 rows; dashed: -kappa_c")
lo = min(min(min_d), min(min_k)) if min(min_k) > 0 else min(min_d)
ymax = max(max(min_d), max(min_k), max(abs_kc)) * 1.6
ymin_log = min(min_d) / 1.8
low_min = {l: min(k for _, k, _ in low_rows(l)) for l in ls if low_rows(l)}
ybot = min([min(min_k)] + list(low_min.values()))
xm, ym = axes(svg, X0, y, PW, PH, (1.0, 41.0), (ybot - 0.35 * (ymax - ybot), ymax),
              "angular index l", "kappa (units of 1/|M|)", xfmt=lambda v: str(int(round(v))) if abs(v - round(v)) < 1e-9 else "",
              yfmt=lambda v: f"{v:.3g}")
zero = ym(0.0)
svg.add(f'<line x1="{X0}" y1="{zero:.1f}" x2="{X0 + PW}" y2="{zero:.1f}" stroke="{INK_SOFT}" stroke-width="1.2" stroke-dasharray="4 3"/>')
pts_k = [(xm(l), ym(v)) for l, v in zip(ls, min_k)]
pts_d = [(xm(l), ym(v)) for l, v in zip(ls, min_d)]
pts_c = [(xm(l), ym(v)) for l, v in zip(ls, abs_kc)]
svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts_c)}" fill="none" stroke="{SERIES[9]}" stroke-width="1.5" stroke-dasharray="3 3"/>')
for l, (px, py), v in zip(ls, pts_d, min_d):
    marker(svg, "circle", px, py, SERIES[0], f"l = {l}: min (kappa_eff - kappa_c) = {v:+.4e} at gamma = {float(table[l]['gamma_at_min']):.1e}")
for l, (px, py), v in zip(ls, pts_k, min_k):
    marker(svg, "square", px, py, SERIES[1], f"l = {l}: min kappa_eff = {v:+.4e} at gamma = {float(table[l]['gamma_at_min_ke']):.1e}")
for l, v in low_min.items():
    marker(svg, "triangle", xm(l), ym(v), SERIES[1], f"l = {l}: min kappa_eff = {v:+.4e} over the grid and the low-gamma rows")
neg = sorted(set([l for l, v in zip(ls, min_k) if v < 0] + [l for l, v in low_min.items() if v < 0]))
if neg:
    callout(svg, xm(neg[-1]), ym(low_min.get(neg[-1], min_k[ls.index(neg[-1])])),
            "kappa_eff < 0 at low gamma: l = " + ", ".join(map(str, neg)), 36, 30)
better_hint(svg, X0, y, PW, PH, "right", label="larger kappa_eff")
legend(svg, X0 + PW, y + PH + 52, [("min (kappa_eff - kappa_c)", SERIES[0]), ("min kappa_eff", SERIES[1]), ("-kappa_c(R, l)", SERIES[9])])
y += PH + 78

y = caption(svg, 16, y, "kappa_eff - kappa_c against gamma",
            "same star; log axes; gamma is the dimensionless frequency parameter of the 31-row grid, 1e-4 to 150, plus gamma = 1e-5 .. 5e-5 for l = 2, 3")
curves = {}
for l in PICK:
    if l not in table:
        continue
    curves[l] = [(g, k - c) for g, k, c in merged(l)]
allv = [v for c in curves.values() for _, v in c]
if min(allv) <= 0:
    raise SystemExit(f"kappa_eff - kappa_c is not positive in panel B (min {min(allv):.3e}); a log axis cannot show it")
xm2, ym2 = axes(svg, X0, y, PW, PH, (min(g for c in curves.values() for g, _ in c) / 1.2, 150.0, "log"), (min(allv) / 1.5, max(allv) * 1.5, "log"),
                "gamma", "kappa_eff - kappa_c", xfmt=lambda v: f"{v:g}" if v >= 0.01 else f"{v:.0e}".replace("e-0", "e-"), yfmt=lambda v: f"{v:.0e}".replace("e+0", "e").replace("e-0", "e-"))
items = []
for i, (l, c) in enumerate(sorted(curves.items())):
    col = SERIES[i]
    svg.add(f'<polyline points="{" ".join(f"{xm2(g):.1f},{ym2(v):.1f}" for g, v in c)}" fill="none" stroke="{col}" stroke-width="1.5"/>')
    for g, v in c:
        marker(svg, "circle", xm2(g), ym2(v), col, f"l = {l}, gamma = {g:.4e}: kappa_eff - kappa_c = {v:+.4e}")
    items.append((f"l = {l}", col))
better_hint(svg, X0, y, PW, PH, "right", label="larger kappa_eff")
legend(svg, X0 + PW, y + PH + 52, items)
y += PH + 78
warn = ["numerical evidence, not a bound: l <= 40, gamma >= 1e-4 (>= 1e-5 for l = 2, 3 only)",
        "crossing gamma values are brackets between rows"]
height = footnote(svg, [f"kappa_eff_l_graph.py {COMMIT}", "kappa_eff_run.py, kappa_eff_l.py, kappa_eff_lowgamma.py", "raw I110-rpi5"], machine(), warn, y,
                  "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))

R_over = float(next(iter(table.values()))["R"])
print("  l  kappa_c        min(ke-kc)     min ke        -kappa_c      R*min ke-(l+2)  R*min(ke-kc)-(2l+3)")
for l, d, k, c in zip(ls, min_d, min_k, abs_kc):
    print(f"{l:3d}  {-c:+.6e}  {d:+.6e}  {k:+.6e}  {c:.6e}  {R_over * k - (l + 2):+13.5f}  {R_over * d - (2 * l + 3):+17.5f}")
for l in sorted(low_min):
    rows = merged(l)
    print(f"l = {l}: {len(rows)} rows from gamma {rows[0][0]:.1e}; min kappa_eff {low_min[l]:+.4e}; kappa_eff sign change in "
          + (", ".join(f"[{a:.3e}, {b:.3e}]" for a, b in zero_bracket(rows)) or "none"))
print(f"wrote {SVG}")
