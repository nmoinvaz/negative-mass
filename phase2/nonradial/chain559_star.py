"""#559's stars of the S side (README of negative-mass-raw I559-rpi5, Part B: S0, S0b, K2).

  build --keys=K1,K2 [--mutate=star_off] [--out=F]     S0 and S0b of #558 for the keys; the cubic of S0 runs through the four nearest other snapshots
  kappa --keys=K1,K2 [--k2] [--mutate=kappa] [--out=F] #558's kappa check (K2 with --k2), the reference row is the star 1.1812 of hist/
  kappa_e --keys=K1 [--mutate=kappa] [--out=F]        K2 with r_m and r_far moved outward by the star's r_edge minus the reference row's

S0's cubic bar applies when two of the four neighbors lie on each side of the star; otherwise it is reported without a bar.  A star filed under
its label is its own neighbor in #558's `ref_pts`; here it is left out, since the check would compare the star with itself.
"""
import glob
import os
import re
import shutil
import sys
import time

import chain559_lib  # noqa: F401  (first: repoints gzero558_lib)
import gzero558_lib as G
import gzero558_star as GS
import compact_polar_cross527 as X

say = X.say


def snaps():
    return sorted(float(re.search(r'star_a([0-9.]+)\.npz', f).group(1)) for f in glob.glob(os.path.join(G.SNAPDIR, 'star_a*.npz')))


def neighbors(a):
    near = sorted((b for b in snaps() if abs(b - a) > 1e-9), key=lambda b: abs(b - a))[:4]
    return sorted(near)


def ref_pts(a, what):
    near = neighbors(a)
    return [(b, what(X.CP.load_star(G.SNAPDIR, b)[0])) for b in near], near


GS.ref_pts = ref_pts
GS.mid_dir = lambda: os.path.join(G.RAW, 'stars559', 'mid')


def cmd_build(a):
    keys = a['keys'].split(',')
    mut = a.get('mutate')
    if mut not in (None, 'star_off'):
        raise SystemExit('mutate: star_off')
    snap, mid = G.SNAPDIR, GS.mid_dir()
    if mut:
        scratch = os.path.join(G.RAW, 'dev', f'star_{mut}_559')
        snap, mid = os.path.join(scratch, 'snap'), os.path.join(scratch, 'mid')
        os.makedirs(snap, exist_ok=True)
        for b in snaps():
            if not os.path.exists(X.snap_path(snap, b)):
                shutil.copy(X.snap_path(G.SNAPDIR, b), X.snap_path(snap, b))
    rows, bad = [], 0
    for key in keys:
        al = G.STARS[key]
        t = time.time()
        if mut:
            GS.build_off(al, snap, mid)
        else:
            X.ensure_star(al, snap, mid)
        st, ac = X.CP.load_star(snap, al)
        pw, near = ref_pts(al, lambda s: float(s.w))
        pm, _ = ref_pts(al, lambda s: float(s.M))
        cw, cm = G.lagrange(pw, al), G.lagrange(pm, al)
        straddle = sum(b < al for b in near) == 2
        st10, _ = X.CP.make_star(X.spec_of(al), 1e-10)
        dw, dm, dac = abs(st.w - cw), abs(st.M - cm), abs(ac - al)
        d10 = abs(st.w - st10.w)
        ok_cubic = bool(dw <= G.S0_BAR and dm <= G.S0_BAR * abs(st.M))
        ok0 = bool(dac < 1e-9 and (ok_cubic or not straddle))
        ok0b = bool(d10 <= G.S0B_BAR)
        bad += (not ok0) + (not ok0b)
        say(f'{key} S0 w {st.w:.10f} cubic {cw:.10f} ({dw:.2e}), M {st.M:.10f} cubic {cm:.10f} ({dm / abs(st.M):.2e} rel), |alpha_c - label| {dac:.2e}, '
            f'cubic through {near} ({"two each side, barred" if straddle else "not straddling, reported"})  {"PASS" if ok0 else "FAIL"} S0')
        say(f'{key} S0b |w snapshot - w re-solve 1e-10| {d10:.2e}  {"PASS" if ok0b else "FAIL"} (bar {G.S0B_BAR:g})  ({time.time() - t:.0f} s)')
        rows.append(dict(key=key, alpha=al, w=float(st.w), M=float(st.M), alpha_c=float(ac), w_cubic=cw, M_cubic=cm, dw=dw, dM=dm, dac=dac, dw_resolve=float(d10),
                         S0=ok0, S0b=ok0b, straddle=straddle, near=near))
    say(f'{2 * len(rows) - bad} of {2 * len(rows)} star checks pass' + (f' (mutation {mut})' if mut else ''))
    if a.get('out'):
        G.dump(a['out'], dict(mutate=mut, rows=rows, bad=bad))
    return 1 if bad else 0


def cmd_kappa_e(a):
    """K2e: K2 with r_m and the three r_far moved outward by the star's r_edge minus that of the reference row 1.1812 (22.47), so the margins of the
    reference row hold; the bars and the reference S(110) are K2's.  Rows are keyed by the nominal r_far of K2 so that K3 reads them unchanged."""
    import numpy as np
    import realaxis554_star as rs
    keys = a['keys'].split(',')
    mut = a.get('mutate')
    if mut not in (None, 'kappa'):
        raise SystemExit('mutate: kappa')
    ref_edge = rs.Star(G.snap_path(1.1812), ell=3).r_edge
    rows, bad = [], 0
    for k in keys:
        al, sg = G.STARS[k], G.start_sigma(k)[0]
        path = G.snap_path(al)
        delta = rs.Star(path, ell=3).r_edge - ref_edge
        sigs = G.K_SIGS + (sg - G.K2_SHIFT,)
        rm = 20.0 + delta
        t = time.time()
        ref = np.array([rs.Star(path, mut=mut, rm=rm, rfar=110.0).scatter(s)['S'] for s in sigs])
        d, row_ok = {}, True
        for rf, bar in G.K2_BARS.items():
            S = np.array([rs.Star(path, mut=mut, rm=rm, rfar=rf + delta).scatter(s)['S'] for s in sigs])
            d[rf] = float(np.max(np.abs(S - ref)))
            row_ok = row_ok and d[rf] <= bar
        rows.append(dict(key=k, alpha=al, sigmas=list(sigs), delta=float(delta), rm=float(rm), dev={str(r): v for r, v in d.items()}, ok=bool(row_ok)))
        say(f'K2e {k} alpha_0 {al} shift {delta:.4f} r_m {rm:.3f}: ' + ', '.join(f'r_far {r + delta:.2f}: {v:.2e} (bar {G.K2_BARS[r]:g})' for r, v in d.items())
            + f'  {"both bars met" if row_ok else "a bar FAILS"}  ({time.time() - t:.0f} s)')
        bad += (not row_ok)
    if mut:
        say(f'mutation {mut}: a bar fails (the check fires) on {bad} of {len(rows)} stars; the check is on target when all fire')
    else:
        say(f'{"PASS" if not bad else "FAIL"}  K2e unmutated code meets all bars on {len(rows) - bad} of {len(rows)} stars')
    if a.get('out'):
        G.dump(a['out'], dict(mutate=mut, check='K2e', bars={str(r): b for r, b in G.K2_BARS.items()}, rows=rows, bad=bad))
    return 1 if bad else 0


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in ('build', 'kappa', 'kappa_e'):
        raise SystemExit(__doc__)
    args = G.args(sys.argv[2:])
    sys.exit(cmd_build(args) if sys.argv[1] == 'build' else cmd_kappa_e(args) if sys.argv[1] == 'kappa_e' else GS.cmd_kappa(args))
