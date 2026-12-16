"""#559's stars of the S side (README of negative-mass-raw I559-rpi5, Part B: S0, S0b, K2).

  build --keys=K1,K2 [--mutate=star_off] [--out=F]     S0 and S0b of #558 for the keys; the cubic of S0 runs through the four nearest other snapshots
  kappa --keys=K1,K2 [--k2] [--mutate=kappa] [--out=F] #558's kappa check (K2 with --k2), the reference row is the star 1.1812 of hist/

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


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in ('build', 'kappa'):
        raise SystemExit(__doc__)
    args = G.args(sys.argv[2:])
    sys.exit(cmd_build(args) if sys.argv[1] == 'build' else GS.cmd_kappa(args))
