"""
#548 step 3, route B: #6's own `needle` polish (compact_polar_dilute512.py, #512) from a start, with the window of its secant
raised. Not independent of #6 by design. The scan (a grid, then least-squares complex-linear models, five rounds) and #366's secant
run unchanged, as does the check list of cmd_needle (the eight variants run on a converged root). One change: `F.WIN_IM`, the
|Im s| bound that ends a secant as `window`, is set to --wim (default 0.55) in place of #512's min(0.5, 0.88 (1 - w)) = 0.499 on
this star, which would end every secant at c04 (Im s 0.5126). The branch point of k is at |Im s| = 1 - w = 0.5672.

#512 builds and reads its stars from a folder passed as R512 and CP_SNAP; both are set here to the needle/ folder of this raw
folder, which holds a copy of the a1.3000 snapshot step 3's ladder reads (I6-mac/stars/snap), checked by sha256 on start.
L3-box of cmd_needle (Im s in (0.005, 0.3)) is for the upper zero and does not apply to c03 and c04; it is printed, not used.

Last line `NEEDLE548 <tag> ... [<n>s]` carries what the record reads and the time the compute gate sums.

--plant RE,IM --cone    no star, no solver: #512's saturating D around RE,IM, the same start rule, scan and secant (XBP of the README)
--needle-mutate M       a mutation of #512's (plant_shift, scan_off, fit_sign, box_out, variant_noop)
--mutate ell            the solver runs the l + 1 problem (the zero must not be found within 1e-8 of a start)
--wim W                 the window; 0.5 is the mutation that must fail at c04

Usage: python indep_ell3_548_needle.py --tag T (--start RE,IM | --plant RE,IM --cone) [--wim 0.55] [--out FILE.json]
"""
import argparse, hashlib, os, sys, time, types

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.expanduser('~/Source/negative-mass-raw')
NEEDLE = os.path.join(RAW, 'I548-rpi5', 'needle')
SRC = os.path.join(RAW, 'I6-mac', 'stars', 'snap', 'star_a1.3000.npz')
BAR_X = 1e-8


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', required=True)
    ap.add_argument('--start', default=None, help='RE,IM')
    ap.add_argument('--plant', default=None, help='RE,IM')
    ap.add_argument('--cone', action='store_true')
    ap.add_argument('--wim', type=float, default=0.55)
    ap.add_argument('--mutate', default=None, choices=('ell',))
    ap.add_argument('--needle-mutate', dest='nmut', default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    if bool(a.start) == bool(a.plant):
        ap.error('exactly one of --start and --plant')
    if a.cone and not a.plant:
        ap.error('--cone needs --plant')
    snap = os.path.join(NEEDLE, 'stars', 'snap')
    mine = os.path.join(snap, 'star_a1.3000.npz')
    if not a.cone:
        if not os.path.exists(mine) or sha(mine) != sha(SRC):
            sys.exit(f'{mine} is missing or differs from {SRC}')
    os.environ['R512'] = NEEDLE
    os.environ['CP_SNAP'] = snap
    sys.path.insert(0, HERE)
    sys.argv = sys.argv[:1]
    import compact_polar_dilute512 as D                       # noqa: E402
    D.MUTATE = a.nmut
    D.O.wim_of = lambda w, m: a.wim
    sec = D.F.secant_fine

    def secant_wim(P, s0, factor, nmax, limit):
        D.F.WIN_IM = a.wim                                    # the cone branch of cmd_needle sets 0.5 itself
        return sec(P, s0, factor, nmax, limit)
    D.F.secant_fine = secant_wim
    if a.mutate == 'ell':
        prob = D.CP.problem
        D.CP.problem = lambda st, l, **kw: prob(st, l + 1, **kw)
    ns = types.SimpleNamespace(start=a.start, plant=a.plant, cone=a.cone, limit=D.O.LIMIT, out=a.out, mutate=a.nmut)
    t0 = time.time()
    rc = D.cmd_needle(ns)
    sec_all = time.time() - t0
    import json
    res = json.load(open(a.out)) if a.out and os.path.exists(a.out) else None
    p0 = complex(*[float(v) for v in (a.start or a.plant).split(',')])
    if res:
        r = res['rec']
        s = complex(*r['s'])
        conv = r['status'] == 'converged' and r['bars']
        chk = ','.join(f"{n.split()[0]}={'P' if ok else 'F'}" for n, ok, _ in res['checks'])
        print(f"NEEDLE548 {a.tag} wim={a.wim:g} ell={3 + (a.mutate == 'ell')} start={p0.real:.6e}{p0.imag:+.6e}i status={r['status']} "
              f"converged={'yes' if conv else 'no'} s = {s.real:.12e} {s.imag:.12e}i |D|={r['absD']:.1e} last={r['last']:.1e} "
              f"dist_start={abs(s - p0):.2e} class={r.get('class')} spread={r.get('spread')} checks={chk} [{sec_all:.0f}s]", flush=True)
    else:
        print(f"NEEDLE548 {a.tag} wim={a.wim:g} ell={3 + (a.mutate == 'ell')} start={p0.real:.6e}{p0.imag:+.6e}i status=none "
              f"converged=no s = {p0.real:.12e} {p0.imag:.12e}i dist_start=0.00e+00 [{sec_all:.0f}s]", flush=True)
    sys.exit(0 if res and conv else 1)


if __name__ == '__main__':
    main()
