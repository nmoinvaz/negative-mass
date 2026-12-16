"""#558's stars and the kappa check (README of negative-mass-raw I558-rpi5: S0, S0b, K).

  build [--keys=U1,U0,U2,G0] [--mutate=star_off] [--out=F]
      builds each star by #527's ensure_star (walk down in alpha_c from the nearest snapshot above, five-decimal labels) and checks
        S0   w and M of the snapshot star against the cubic through the four nearest input snapshots, bars S0_BAR (w) and S0_BAR M (M),
             and |alpha_c - label| < 1e-9
        S0b  |w of the snapshot - w of the 1e-10 re-solve| <= S0B_BAR
      --mutate=star_off builds at label + 1e-3 in a scratch folder and files it under the label (S0 and S0b must fail; S0b re-solves the true star)
  kappa [--keys=...] [--mutate=kappa] [--k2] [--out=F]
      --k2: amendment A1, the last sigma is sigma_0 - 0.02 and the bars are K2_BARS (28: 1e-4, 30: 1e-5, 34: 1e-7)
      K558: max over sigma in (0.15, 0.30, 0.42, sigma_0) of |S(r_far) - S(110)| at r_m = 20 for r_far in K_BARS, on each key and on the
      star 1.1812; the unmutated code must meet both bars, the mutation must fail at least one.  Exit 1 when a bar fails (a mutation run
      fires on all rows when the check is on target)
"""
import json
import os
import shutil
import sys
import time

import gzero558_lib as G
import compact_polar_cross527 as X
import numpy as np

INPUT = (1.0625, 1.0656, 1.0688, 1.0750, 1.0875, 1.1000, 1.1750, 1.1781, 1.1812, 1.1875)
ORDER = ('U1', 'U0', 'U2', 'G0')          # descending within a family, so that each star walks down from the one above it
say = X.say


def mid_dir():
    return os.path.join(G.RAW, 'stars558', 'mid')


def build_off(a, snap, mid):
    """star_off: the star at a + 1e-3 filed under the label of a"""
    d = a + 1e-3
    X.ensure_star(d, snap, mid)
    shutil.copy(X.snap_path(snap, d), X.snap_path(snap, a))


def ref_pts(a, what):
    near = sorted(INPUT, key=lambda b: abs(b - a))[:4]
    return [(b, what(X.CP.load_star(G.SNAPDIR, b)[0])) for b in sorted(near)], sorted(near)


def cmd_build(a):
    keys = a['keys'].split(',') if 'keys' in a else list(ORDER)
    mut = a.get('mutate')
    if mut not in (None, 'star_off'):
        raise SystemExit('mutate: star_off')
    snap, mid = G.SNAPDIR, mid_dir()
    if mut:
        scratch = os.path.join(G.RAW, 'dev', f'star_{mut}')
        snap, mid = os.path.join(scratch, 'snap'), os.path.join(scratch, 'mid')
        os.makedirs(snap, exist_ok=True)
        for b in INPUT:
            if not os.path.exists(X.snap_path(snap, b)):
                shutil.copy(X.snap_path(G.SNAPDIR, b), X.snap_path(snap, b))
    rows, bad = [], 0
    for key in keys:
        al = G.STARS[key]
        t = time.time()
        if mut:
            build_off(al, snap, mid)
        else:
            X.ensure_star(al, snap, mid)
        st, ac = X.CP.load_star(snap, al)
        pw, near = ref_pts(al, lambda s: float(s.w))
        pm, _ = ref_pts(al, lambda s: float(s.M))
        cw, cm = G.lagrange(pw, al), G.lagrange(pm, al)
        st10, _ = X.CP.make_star(X.spec_of(al), 1e-10)
        dw, dm, dac = abs(st.w - cw), abs(st.M - cm), abs(ac - al)
        d10 = abs(st.w - st10.w)
        ok0 = bool(dw <= G.S0_BAR and dm <= G.S0_BAR * abs(st.M) and dac < 1e-9)
        ok0b = bool(d10 <= G.S0B_BAR)
        bad += (not ok0) + (not ok0b)
        say(f'{key} alpha_0 {al}: w {st.w:.10f} cubic {cw:.10f} ({dw:.2e}), M {st.M:.10f} cubic {cm:.10f} ({dm / abs(st.M):.2e} rel), |alpha_c - label| {dac:.2e}, '
            f'cubic through {near}  {"PASS" if ok0 else "FAIL"} S0 (bars {G.S0_BAR:g}, {G.S0_BAR:g} M, 1e-9)')
        say(f'{key} S0b |w snapshot - w re-solve 1e-10| {d10:.2e}  {"PASS" if ok0b else "FAIL"} (bar {G.S0B_BAR:g})  ({time.time() - t:.0f} s)')
        rows.append(dict(key=key, alpha=al, w=float(st.w), M=float(st.M), alpha_c=float(ac), w_cubic=cw, M_cubic=cm, dw=dw, dM=dm, dac=dac, dw_resolve=float(d10),
                         S0=ok0, S0b=ok0b, near=near))
    say(f'{2 * len(rows) - bad} of {2 * len(rows)} star checks pass' + (f' (mutation {mut})' if mut else ''))
    if a.get('out'):
        G.dump(a['out'], dict(mutate=mut, rows=rows, bad=bad))
    return 1 if bad else 0


def cmd_kappa(a):
    import realaxis554_star as rs
    keys = a['keys'].split(',') if 'keys' in a else list(ORDER)
    mut = a.get('mutate')
    if mut not in (None, 'kappa'):
        raise SystemExit('mutate: kappa')
    k2 = 'k2' in a                                                  # amendment A1: sigma_0 - 0.02 instead of sigma_0, three bars
    bars, name = (G.K2_BARS, 'K2') if k2 else (G.K_BARS, 'K')
    rows, bad = [], 0
    targets = [(k, G.STARS[k], G.start_sigma(k)[0]) for k in keys] + [('ref1.1812', 1.1812, json.load(open(G.hist_record(1.1812)))['root']['s'][1])]
    for k, al, sg in targets:
        sigs = G.K_SIGS + (sg - G.K2_SHIFT if k2 else sg,)
        path = G.snap_path(al)
        t = time.time()
        ref = np.array([rs.Star(path, mut=mut, rm=20.0, rfar=110.0).scatter(s)['S'] for s in sigs])
        d, row_ok = {}, True
        for rf, bar in bars.items():
            S = np.array([rs.Star(path, mut=mut, rm=20.0, rfar=rf).scatter(s)['S'] for s in sigs])
            d[rf] = float(np.max(np.abs(S - ref)))
            row_ok = row_ok and d[rf] <= bar
        rows.append(dict(key=k, alpha=al, sigmas=list(sigs), dev={str(r): v for r, v in d.items()}, ok=bool(row_ok)))
        say(f'{name}558 {k} alpha_0 {al} sigma {np.round(sigs, 6).tolist()}: ' + ', '.join(f'r_far {r:g}: {v:.2e} (bar {bars[r]:g})' for r, v in d.items())
            + f'  {"both bars met" if row_ok else "a bar FAILS"}  ({time.time() - t:.0f} s)')
        bad += (not row_ok)
    if mut:
        say(f'mutation {mut}: a bar fails (the check fires) on {bad} of {len(rows)} stars; the check is on target when all fire')
    else:
        say(f'{"PASS" if not bad else "FAIL"}  {name}558 unmutated code meets both bars on {len(rows) - bad} of {len(rows)} stars')
    if a.get('out'):
        G.dump(a['out'], dict(mutate=mut, check=name, bars={str(r): b for r, b in bars.items()}, rows=rows, bad=bad))
    return 1 if bad else 0


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ('build', 'kappa'):
        raise SystemExit(__doc__)
    a = G.args(sys.argv[2:])
    return cmd_build(a) if sys.argv[1] == 'build' else cmd_kappa(a)


if __name__ == '__main__':
    sys.exit(main())
