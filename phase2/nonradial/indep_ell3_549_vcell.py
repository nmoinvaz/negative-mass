"""
#549: #512's variant roots of one zero of #6's D at one cell (rtol, secant tol, nmax, start), and #512's bars on them.

For each variant of compact_polar_track502.VAR_LIST (the 8 of #548: base, rtol 1e-12, phi_cut 1e-12, R x1.25, r0 = 3e-3, zerilli x2, x4,
x8) the problem is built at the cell's rtol (a variant that sets its own rtol keeps it) and #366's secant is run from --start with the
cell's tol and nmax. The loop is compact_polar_zero366.secant with `tol` and the first step as arguments: z0 = s0,
z1 = s0 (1 + 1e-6) (#366's, step0 = 0) or s0 + step0 (a needle narrower than 5e-7 needs the second).
Bars (#512 / compact_polar_track502): |D| at the last iterate <= BAR_D 1e-8; last step <= BAR_STEP 1e-10 (reported, not part of V);
V: every variant's |D| <= BAR_D and max |s_v - s_base| < Re s_base / 10.

--cell NAME --out FILE.json   one JSON, rewritten after each variant (a variant already in it is skipped)
--mutate ell                  the l = 4 problem (the roots must fail the bars); use with --only v:base --nmax 6
Last line `VCELL549 <cell> ... [<n>s]` is what the compute gate sums.
"""
import argparse, json, os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep_ell3_549_lib as L

BAR_D, BAR_STEP = 1e-8, 1e-10


def secant(W, s0, tol, nmax, step0):
    z0 = s0
    z1 = s0 * (1 + 1e-6) if not step0 else s0 + step0
    f0, f1 = W.D(z0), W.D(z1)
    conv = False
    for _ in range(nmax):
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0, z1 = z1, f1, z2
        f1 = W.D(z1)
        if abs(z1 - z0) < tol:
            conv = True
            break
    return z1, abs(f1), abs(z1 - z0), conv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cell', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--rtol', type=float, default=1e-10)
    ap.add_argument('--tol', type=float, default=1e-14)
    ap.add_argument('--nmax', type=int, default=20)
    ap.add_argument('--start', default=None, help='complex, default c03 (lib.C03)')
    ap.add_argument('--start-json', default=None, help="a profile result.json: start at its zG (zfit of stage G)")
    ap.add_argument('--step0', type=float, default=0.0)
    ap.add_argument('--only', default=None)
    ap.add_argument('--mutate', choices=('ell',), default=None)
    a = ap.parse_args()
    CP, T, Z = L.setup()
    s0 = complex(*json.load(open(a.start_json))['zG']) if a.start_json else complex(a.start) if a.start else L.C03
    ell = 4 if a.mutate == 'ell' else 3
    res = json.load(open(a.out)) if os.path.exists(a.out) else dict(cell=a.cell, rtol=a.rtol, tol=a.tol, nmax=a.nmax, step0=a.step0, start=[s0.real, s0.imag], ell=ell, variants=[])
    have = {v['name'] for v in res['variants']}
    t0 = time.time()
    for name, kw in T.VAR_LIST:
        if name in have or (a.only and name != a.only):
            continue
        t = time.time()
        P, st = L.problem(a.rtol, name, l=ell)
        W = T.Logged(P, None)
        try:
            z, r, last, conv = secant(W, s0, a.tol, a.nmax, a.step0)
        except (ArithmeticError, ValueError, RuntimeError) as e:
            print(f"    {name}: secant raised {type(e).__name__}: {e}", flush=True)
            z, r, last, conv = complex('nan+nanj'), float('inf'), float('inf'), False
        v = dict(name=name, s=[z.real, z.imag], absD=r, last=last, conv=conv, nD=len(W.log), r_m=float(P.rm), R=float(st.R), sec=time.time() - t,
                 absD_iter=[abs(d) for _, d in W.log])
        res['variants'].append(v)
        json.dump(res, open(a.out, 'w'))
        print(f"    {name:16s}: s = {z.real:+.10e} {z.imag:+.13e}i  |D| {r:.2e}  last {last:.1e}  conv {conv}  evals {len(W.log)}  ({time.time() - t:.0f} s)", flush=True)
    vs = res['variants']
    base = next((v for v in vs if v['name'] == 'v:base'), None)
    spread = max((abs(complex(*v['s']) - complex(*base['s'])) for v in vs), default=float('nan')) if base else float('nan')
    bar_sp = abs(complex(*base['s']).real) / 10 if base else float('nan')
    n_ok = sum(v['absD'] <= BAR_D for v in vs)
    ok = len(vs) > 0 and n_ok == len(vs) and spread < bar_sp
    mn = min((complex(*v['s']).real for v in vs), default=float('nan'))
    print(f"V549 {a.cell}: {len(vs)} variant roots, |D| <= {BAR_D:g}: {n_ok}/{len(vs)} (max {max(v['absD'] for v in vs):.2e}), steps <= {BAR_STEP:g}: "
          f"{sum(v['last'] <= BAR_STEP for v in vs)}/{len(vs)}, spread {spread:.2e} (bar Re s/10 = {bar_sp:.2e}), min Re s {mn:+.4e}: {'PASS' if ok else 'FAIL'}")
    print(f"RESULT V {a.cell}: {'PASS' if ok else 'FAIL'}")
    print(f"VCELL549 {a.cell} rtol={a.rtol:g} tol={a.tol:g} nmax={a.nmax} ell={ell} variants={len(vs)} [{time.time() - t0:.0f}s]", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
