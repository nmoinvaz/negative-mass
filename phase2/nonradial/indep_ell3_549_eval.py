"""
#549: #6's determinant D(s) at a list of points, one JSON line per point, appended to --out (a point already in --out, same variant,
rtol, ell and s, is skipped, so a stopped run resumes). Not independent of #6 by design (indep_ell3_549_lib.py).

--pts FILE        lines `RE IM` (13 to 17 digits); blank lines and `#` lines are skipped
--rtol R          integrator tolerance of the problem (default 1e-10, #6's)
--variant V       a key of compact_polar_track502.VAR_LIST (default v:base)
--mutate ell      the solver runs the l + 1 = 4 problem (every check on its output must fail)
--out FILE        JSONL, one {tag, variant, rtol, ell, s, D, sec} per point
--limit S         stop starting new points after S seconds (the run exits 0; the rest is run by the next call)

Last line `EVAL549 <tag> ... [<n>s]` carries what the compute gate of the run scripts sums.
Usage: python indep_ell3_549_eval.py --tag T --pts FILE --out FILE.jsonl [--rtol 1e-12] [--variant v:base] [--mutate ell]
"""
import argparse, json, os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep_ell3_549_lib as L


def key(v, rtol, ell, re, im):
    return (v, float(rtol), int(ell), float(re), float(im))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', required=True)
    ap.add_argument('--pts', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--rtol', type=float, default=1e-10)
    ap.add_argument('--variant', default='v:base')
    ap.add_argument('--mutate', default=None, choices=('ell',))
    ap.add_argument('--limit', type=float, default=None)
    a = ap.parse_args()
    ell = 3 + (a.mutate == 'ell')
    pts = []
    for ln in open(a.pts):
        ln = ln.split('#')[0].strip()
        if ln:
            re, im = ln.split()
            pts.append((float(re), float(im)))
    done = set()
    if os.path.exists(a.out):
        for ln in open(a.out):
            r = json.loads(ln)
            done.add(key(r['variant'], r['rtol'], r['ell'], *r['s']))
    todo = [p for p in pts if key(a.variant, a.rtol, ell, *p) not in done]
    t0 = time.time()
    P, st = L.problem(a.rtol, a.variant, l=ell)
    print(f"EVAL549 {a.tag}: variant {a.variant} rtol {a.rtol:g} ell {ell} r_m {P.rm:.3f} R {st.R:.2f}: {len(pts)} points, {len(todo)} to run", flush=True)
    n = 0
    with open(a.out, 'a') as fp:
        for re, im in todo:
            if a.limit is not None and time.time() - t0 > a.limit:
                print(f"EVAL549 {a.tag}: time limit {a.limit:g} s reached after {n} points", flush=True)
                break
            t1 = time.time()
            d = complex(P.D(complex(re, im)))
            fp.write(json.dumps(dict(tag=a.tag, variant=a.variant, rtol=a.rtol, ell=ell, s=[re, im], D=[d.real, d.imag], sec=time.time() - t1)) + '\n')
            fp.flush()
            n += 1
    print(f"EVAL549 {a.tag} variant={a.variant} rtol={a.rtol:g} ell={ell} ran={n} of {len(todo)} [{time.time() - t0:.0f}s]", flush=True)


if __name__ == '__main__':
    main()
