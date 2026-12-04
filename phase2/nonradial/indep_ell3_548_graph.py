"""
Graphs of #548 (alpha_0 = 1.30, l = 3), from the logs through indep_ell3_548_record.Rec (the same rules as the checks).

search.svg: left, every one of the 264 declared starts of the grid ((L, N) = (50, 451)), colored by where Newton ended
(rows 0..102 are #547's, 103..131 this task's); right, the distinct converged zeros, Im s against Re s, a circle where the
N rule counts it as a zero and a square where it does not.
cells.svg: per candidate (c03, c04), every cell of steps 2 and 3 in the (Re s, Im s) plane, relative to the candidate's
(50, 451) cell. A circle is #501's solver (colored by L and tail), a square is #6's ladder, a diamond is #6's needle polish
(route B, README) when it converged. The vertical line is Re s = 0;
the bar under it is 10 S(60), the width #6's and #501's cells must stay clear of for the sign to be resolved. A cell
outside the axes is not drawn and is counted in the warning line.

Usage: python indep_ell3_548_graph.py [--raw=DIR] [--out=DIR] [--commit=HASH]
"""
import contextlib
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
from data_graphs import GRID, INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker, segment  # noqa: E402
from indep_ell3_548_record import CANDS, Rec, key  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAWROOT = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw"))
OUT = opts.get("out", os.path.join(RAWROOT, "I548-rpi5", "graph"))
COMMIT = opts.get("commit", "unrecorded")
REPO = "https://github.com/nmoinvaz/negative-mass"
os.makedirs(OUT, exist_ok=True)
rec = Rec(RAWROOT)


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def search():
    found, f47, f48, _ = rec.found_all()
    cl = rec.name_clusters(rec.clusters(found))
    verdict = quiet(rec.stage_n, cl)
    names = [("lower zero of #6", SERIES[0]), ("upper zero of #6", SERIES[1]), ("other zero (N rule)", SERIES[2]),
             ("other converged, not a zero", SERIES[3]), ("not converged", SERIES[-1])]
    klass = {}
    for c in cl:
        v = verdict[c["id"]]
        k = 0 if v["known"] == "lo" else 1 if v["known"] == "up" else 2 if v["zero"] else 3
        for sk in c["starts"]:
            klass[sk] = k
    for sk, c in found.items():
        if not c["conv"]:
            klass[sk] = 4
    W, PH, X0A, PWA, X0B, PWB, Y0 = 760, 540, 84, 120, 330, 380, 108
    svg = Svg(W)
    caption(svg, 16, 22, "Newton starts of the l = 3 search at alpha_0 = 1.30, (L, N) = (50, 451), 264 declared starts",
            "left: every start, colored by its end; right: the distinct converged zeros")
    legend(svg, W - 16, 64, names[:3])
    legend(svg, W - 16, 82, names[3:])
    xa, ya = axes(svg, X0A, Y0, PWA, PH, (0, 0.01), (0, 1), "Re s of the start (units of s)", "Im s of the start (units of s)",
                  xfmt=lambda v: f"{v:g}" if v in (0, 0.005, 0.01) else "", yfmt=lambda v: f"{v:g}")
    row_h = PH * 0.0075
    for im in G.IM_ROWS:
        for re in G.RE_COLS:
            sk = key(complex(re, im))
            if sk not in klass:
                continue
            c = found[sk]
            segment(svg, xa(re - 0.0025), xa(re + 0.0025), ya(im) - row_h / 2, max(row_h - 1, 1.5), names[klass[sk]][1],
                    f"start {re:g}{im:+.5f}i: {names[klass[sk]][0]}" + (f", ends {c['s'].real:.6e} {c['s'].imag:+.9f}i" if c["conv"] else ""))
    # rows added by this task start here
    y_new = ya(G.IM_ROWS[103] - 0.00375)
    svg.line(X0A, y_new, X0A + PWA, y_new, INK)
    svg.text(X0A + PWA + 4, y_new + 4, "added by #548", size=10, fill=INK)
    pos = [c for c in cl if c["s"].real > 0]
    neg = [c for c in cl if c["s"].real <= 0]
    xb, yb = axes(svg, X0B, Y0, PWB, PH, (1e-10, 1e-1, "log"), (0, 1), "Re s of the zero (units of s)", "Im s of the zero (units of s)",
                  xfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "", yfmt=lambda v: f"{v:g}")
    for c in pos:
        v = verdict[c["id"]]
        k = 0 if v["known"] == "lo" else 1 if v["known"] == "up" else 2 if v["zero"] else 3
        r = v["r"]
        marker(svg, "circle" if v["zero"] else "square", xb(max(c["s"].real, 1e-10)), yb(c["s"].imag), names[k][1],
               f"{c['id']}: s = {c['s'].real:.6e} {c['s'].imag:+.9f}i, {c['n']} starts, |s60 - s| = "
               + ("n/a" if r["d60"] is None else f"{r['d60']:.2e}") + f", counts as a zero: {'yes' if v['zero'] else 'no'}")
    for cid in CANDS:
        for c in pos:
            if c["id"] == cid:
                callout(svg, xb(c["s"].real), yb(c["s"].imag), cid, dx=70 if cid == "c03" else 60, dy=-14)
    warn = []
    if neg:
        warn.append(f"{len(neg)} zeros with Re s <= 0 are in the table, not drawn (log axis)")
    miss = sorted({key(s) for s in G.starts()} - set(found))
    if miss:
        warn.append(f"{len(miss)} declared starts have no log line")
    H = footnote(svg, [f"indep_ell3_548.py via indep_ell3_544.py {COMMIT}", "#6 zeros: I505-rpi5, I512-rpi5"],
                 host_specs() or "rpi5-ubuntu (Pi 5, 8 GB)", warn, Y0 + PH + 44, repo_url=REPO)
    path = os.path.join(OUT, "indep_ell3_548_search.svg")
    open(path, "w").write(svg.finish(H))
    print(f"{'class':<30} {'starts':>6}")
    for k, (name, _) in enumerate(names):
        print(f"{name:<30} {sum(1 for v in klass.values() if v == k):6d}")
    print(f"{'id':>4} {'n':>3} {'Re s':>12} {'Im s':>12} {'|s60-s|':>9} {'|s_ell-s|':>9} {'zero':>4}")
    for c in cl:
        v = verdict[c["id"]]
        r = v["r"]
        f = lambda x: "n/a" if x is None else f"{x:.2e}"   # noqa: E731
        print(f"{c['id']:>4} {c['n']:3d} {c['s'].real:12.4e} {c['s'].imag:12.9f} {f(r['d60']):>9} {f(r['dell']):>9} "
              f"{'yes' if v['zero'] else 'no':>4}")
    print(f"svg {path}")


def cells():
    c2 = quiet(rec.stage_c)
    W, PW, PH, Y0 = 760, 270, 300, 124
    svg = Svg(W)
    caption(svg, 16, 22, "Where every cell of c03 and c04 ends, relative to its (50, 451) cell",
            "circle: #501's solver; square: #6's ladder (rtol x matching radius); diamond: #6's needle polish. Vertical line: Re s = 0. Bar: 10 S(60)")
    kinds = [("L = 40", SERIES[0]), ("L = 50", SERIES[1]), ("L = 60, true1", SERIES[2]), ("L = 60, yukawa", SERIES[3]),
             ("L = 60, own star", SERIES[4]), ("#6's ladder", SERIES[5]), ("#6's needle polish", SERIES[6])]
    legend(svg, W - 16, 64, kinds[:3])
    legend(svg, W - 16, 82, kinds[3:6])
    legend(svg, W - 16, 100, kinds[6:])
    off, rows = 0, []
    for pi, cid in enumerate(CANDS):
        o = c2[cid]
        ref = o["s50"]
        if ref is None:
            continue
        pts = [(o["s40"], 0), (o["s50"], 1), (o["s60"], 2), (o["y60"], 3), (o["y40"], 0), (o["own"], 4), (o["s541"], 2)]
        pts = [(s, k) for s, k in pts if s is not None]
        r6 = rec.log6("c", cid)
        pts += [(x[0], 5) for x in (r6["cells"] if r6 else [])]
        nd = rec.logn(cid)
        if nd and nd["conv"]:
            pts.append((nd["s"], 6))
        u = 1e-9
        # axes: Re s from 0 to 1.3 x the largest Re s of a cell within 3 S(60) of the median, in units of 1e-9
        res = sorted(s.real for s, _ in pts)
        med = res[len(res) // 2]
        near = [s for s, _ in pts if abs(s.real - med) <= max(1e-8, 5 * (o["S"] or 0))]
        hi = max(2 * max(s.real for s in near), 10 * (o["S"] or 0) * 1.3, 1e-9) / u
        lo = min(-0.15 * hi, min(s.real for s in near) / u - 0.1 * hi)
        wd = max(abs(s.imag - ref.imag) for s in near) / u
        ylim = max(wd * 1.3, 0.5)
        x0 = 70 + pi * (PW + 110)
        xa, ya = axes(svg, x0, Y0, PW, PH, (lo, hi), (-ylim, ylim), f"{cid}: Re s (1e-9, units of s)", "Im s - Im s(50, 451) (1e-9, units of s)",
                      xfmt=lambda v: f"{v:.3g}", yfmt=lambda v: f"{v:.2g}")
        svg.line(xa(0), Y0, xa(0), Y0 + PH, INK, 1.5)
        if o["S"] is not None:
            segment(svg, xa(0), xa(min(10 * o["S"] / u, hi)), Y0 + PH - 14, 8, INK_SOFT,
                    f"10 S(60) = {10 * o['S']:.2e}", opacity=0.55)
            svg.text(xa(0) + 4, Y0 + PH - 20, "10 S(60)", size=10, fill=INK)
        gone = 0
        for s, k in pts:
            px, py = (s.real) / u, (s.imag - ref.imag) / u
            if not (lo <= px <= hi and -ylim <= py <= ylim):
                gone += 1
                continue
            marker(svg, {5: "square", 6: "diamond"}.get(k, "circle"), xa(px), ya(py), kinds[k][1],
                   f"{kinds[k][0]}: s = {s.real:+.6e} {s.imag:+.10f}i")
        rows.append((cid, o, len(pts), gone))
    warn = [f"{cid}: {g} of {n} cells outside the axes (the L = 40 shift in Im s), not drawn" for cid, o, n, g in rows if g]
    H = footnote(svg, [f"indep_ell3_548.py via indep_ell3_544.py {COMMIT}", "#6's solver: indep_ell3_548_ref6.py, indep_ell3_548_needle.py"],
                 host_specs() or "rpi5-ubuntu (Pi 5, 8 GB)", warn, Y0 + PH + 44, repo_url=REPO)
    path = os.path.join(OUT, "indep_ell3_548_cells.svg")
    open(path, "w").write(svg.finish(H))
    print(f"{'cand':>5} {'Re s(60, 631)':>14} {'S(60)':>9} {'10 S(60)':>9} {'cells':>5} {'off axes':>8} verdict")
    for cid, o, n, g in rows:
        f = lambda x: "n/a" if x is None else f"{x:.2e}"   # noqa: E731
        print(f"{cid:>5} {'n/a' if o['s60'] is None else format(o['s60'].real, '+.4e'):>14} {f(o['S']):>9} "
              f"{'n/a' if o['S'] is None else format(10 * o['S'], '.2e'):>9} {n:5d} {g:8d} {o['sign']}")
    print(f"svg {path}")


search()
cells()
