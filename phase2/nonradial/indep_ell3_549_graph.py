"""
#549 graph: two panels, one SVG (light and dark), drawn with the vendored data_graphs.py.

  top     c04: |D| of #6's determinant against the distance from the profile's fitted zero zfit(G) (from c04 if the finder says none),
          every point of the four stages W, N, F, G (both lines), log axes; a needle D ~ A (s - z)/(s - q) is a V that bottoms out
          where the stage steps are finer than |z - q|
  bottom  c03: the residual of Im D about the fitted line a + b (s - c) on the noise segment, k = -10..10, at rtol 1e-10, 1e-12, 1e-13;
          the lines are #512's |D| bar +-1e-8

  python indep_ell3_549_graph.py --data DIR --out FILE.svg      DIR = I549-rpi5/data

Prints the numbers drawn as a table.
"""
import argparse, json, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import data_graphs as G
import indep_ell3_549_lib as L
import indep_ell3_549_noise as N
import indep_ell3_549_profile as P

REPO = 'https://github.com/nmoinvaz/negative-mass'
W_, X0, PW, PH = 800, 96, 600, 230


def decade(v):
    """label only the decades of a log axis (the 2 and 5 gridlines stay, unlabeled), so the labels do not collide"""
    e = int(np.floor(np.log10(v) + 1e-9))
    return f'1e{e:+03d}'.replace('+0', '+').replace('-0', '-') if abs(v / 10 ** e - 1) < 1e-6 else ''


def machine():
    m = G.host_specs()
    if m:
        return m
    try:
        name = open('/proc/device-tree/model').read().strip('\0 \n')
        mem = int(next(l for l in open('/proc/meminfo') if l.startswith('MemTotal')).split()[1]) // (1024 ** 2)
        return f'{name}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}'
    except (OSError, StopIteration):
        return ''


def load_jsonl(f):
    return [json.loads(l) for l in open(f)] if os.path.exists(f) else []


def panel_profile(svg, d, y0):
    res = json.load(open(os.path.join(d, 'c04p', 'result.json')))
    ref = complex(*res['zG']) if res['found'] and res['zG'] else L.C04
    stages = {}
    for st in 'WNFG':
        rs = load_jsonl(os.path.join(d, 'c04p', f'{st}.jsonl'))
        if rs:
            stages[st] = [(abs(complex(*r['s']) - ref), abs(complex(*r['D']))) for r in rs]
    allv = [v for pts in stages.values() for v in pts]
    floor = 1e-14
    xs = [max(a, floor) for a, _ in allv]
    ys = [b for _, b in allv]
    xlo, xhi = 10 ** np.floor(np.log10(min(xs))), 10 ** np.ceil(np.log10(max(xs)))
    ylo, yhi = 10 ** np.floor(np.log10(min(ys))), 10 ** np.ceil(np.log10(max(ys)))
    ref_name = 'the fitted zero zfit(G)' if res['found'] else 'c04'
    top = G.caption(svg, 16, y0, f"c04: |D| of #6's determinant on the four profile stages, rtol 1e-12",
                    f"distance measured from {ref_name}; each stage is 21 points on each of Re s and Im s; lower |D| is nearer a root*")
    xmap, ymap = G.axes(svg, X0, top, PW, PH, (xlo, xhi, 'log'), (ylo, yhi, 'log'), 'distance from ' + ref_name + ' (|s - s_ref|)',
                        '|D(s)|', xfmt=decade, yfmt=decade)
    G.better_hint(svg, X0, top, PW, PH, 'right', label='lower |D|*', reverse=True)
    names = {'W': 'W h 4e-8', 'N': 'N h 2e-10', 'F': 'F h 1e-11', 'G': 'G h 1e-12'}
    shapes = ['circle', 'square', 'diamond', 'triangle']
    best = None
    rows = []
    for i, st in enumerate('WNFG'):
        if st not in stages:
            continue
        for a, b in stages[st]:
            G.marker(svg, shapes[i], xmap(max(a, floor)), ymap(b), G.SERIES[i], f'{st}: distance {a:.3e}, |D| {b:.3e}')
            if best is None or b < best[0]:
                best = (b, a, st)
        rows.append((st, len(stages[st]), min(b for _, b in stages[st]), float(np.median([b for _, b in stages[st]]))))
    G.legend(svg, X0 + PW, top - 8, [(names[s], G.SERIES[i]) for i, s in enumerate('WNFG') if s in stages])
    if best:
        G.callout(svg, xmap(max(best[1], floor)), ymap(best[0]), f'min |D| {best[0]:.1e} ({best[2]})', dx=30, dy=-90)
    print(f"c04 profile, distance from {ref_name} = {ref!r}, found {res['found']}, min/S {res['ratio']:.3e} in stage {res['minstage']}")
    print(f"{'stage':>6} {'n':>4} {'min |D|':>12} {'median |D|':>12}")
    for st, n, mn, md in rows:
        print(f"{st:>6} {n:>4} {mn:12.3e} {md:12.3e}")
    return top + PH + 44


def panel_noise(svg, d, y0):
    series = []
    for rt, tag in ((1e-10, 'N_r10'), (1e-12, 'N_r12'), (1e-13, 'N_r13')):
        rs = [r for r in load_jsonl(os.path.join(d, 'c03', f'{tag}.jsonl')) if r['rtol'] == rt and r['variant'] == 'v:base' and r['ell'] == 3]
        if not rs:
            continue
        rs.sort(key=lambda r: r['s'][1])
        s = [complex(*r['s']) for r in rs]
        D = [complex(*r['D']) for r in rs]
        f = N.fit(s, D)
        series.append((rt, np.array([(z.imag - np.mean(np.array(s).imag)) / N.H for z in s]), f['res'].imag, f))
    top = G.caption(svg, 16, y0, "c03: noise of #6's |D| at the needle root, residual of Im D about a fitted line",
                    "21 points 1e-14 apart in Im s per rtol, v:base; the lines are #512's |D| bar; a smaller residual is quieter*")
    lim = max(max(np.abs(r).max() for _, _, r, _ in series), N.BAR_D) * 1.15
    ymap_lo, ymap_hi = -lim, lim
    xmap, ymap = G.axes(svg, X0, top, PW, PH, (-11, 11), (ymap_lo, ymap_hi), 'position along the segment, k (Im s = centre + 1e-14 k)',
                        'Im residual of D (1e-8)', xfmt=lambda v: f'{v:.0f}', yfmt=lambda v: f'{v * 1e8:+.1f}')
    G.better_hint(svg, X0, top, PW, PH, 'right', label='smaller |res|*', reverse=True)
    for sgn in (1, -1):
        svg.line(X0, ymap(sgn * N.BAR_D), X0 + PW, ymap(sgn * N.BAR_D), G.INK_SOFT, 1.5)
    svg.text(X0 + PW - 4, ymap(N.BAR_D) - 4, "#512 |D| bar 1e-8", size=10, anchor='end')
    shapes = ['circle', 'square', 'diamond']
    pts = {i: {k: (xmap(x), ymap(v)) for k, (x, v) in enumerate(zip(xk, r))} for i, (_, xk, r, _) in enumerate(series)}
    pts = G.dodge_markers(pts)
    for i, (rt, xk, r, f) in enumerate(series):
        for k, (x, v) in enumerate(zip(xk, r)):
            px, py = pts[i][k]
            G.marker(svg, shapes[i], px, py, G.SERIES[i], f'rtol {rt:g}, k {x:+.1f}: Im residual {v:+.3e}')
    G.legend(svg, X0 + PW, top - 8, [(f'rtol {rt:g}', G.SERIES[i]) for i, (rt, _, _, _) in enumerate(series)])
    if series:
        i0 = int(np.argmax(np.abs(series[0][2])))
        G.callout(svg, xmap(series[0][1][i0]), ymap(series[0][2][i0]), f'largest at rtol {series[0][0]:g}', dx=60, dy=-30 if series[0][2][i0] < 0 else 30)
    print(f"\nc03 noise segment, v:base: {'rtol':>8} {'sigma_re':>10} {'sigma_im':>10} {'floor':>10} {'floor/bar':>10} {'max|res_im|':>12}")
    for rt, _, r, f in series:
        print(f"{'':25}{rt:>8g} {f['sigma_re']:10.2e} {f['sigma_im']:10.2e} {f['floor']:10.2e} {f['floor'] / N.BAR_D:10.2f} {np.abs(r).max():12.2e}")
    return top + PH + 44, series


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    svg = G.Svg(W_)
    y = panel_profile(svg, a.data, 28)
    y, series = panel_noise(svg, a.data, y + 12)
    warn = []
    if any(f['floor'] > N.BAR_D / 3 for _, _, _, f in series):
        warn.append('noise floor above a third of the bar at some rtol')
    h = G.footnote(svg, ['#6 polar_solver.py at l = 3, alpha_0 = 1.30 (main 1a73fcb)', 'scripts indep_ell3_549_*.py on wip/i549-c03'],
                   machine(), warn, y, REPO)
    with open(a.out, 'w') as f:
        f.write(svg.finish(h))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
