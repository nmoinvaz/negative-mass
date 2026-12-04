"""
#541 part 3: REF and its spread from the ZERO lines of indep_bg541_ref6.py ladder logs.

  ref6_spread.py LOG [LOG ...] [--zero 3a|3b] [--refbg bg541_R120] [--refrtol 1e-10]
                 [--probe LOG ...] [--must-exceed LOG ...] [--mutate=wide]

  Every log is one background (its `star:` line) with a list of matching-radius rungs (the first rung is #6's default
  phi < 1e-9 rule) and integrator tolerances.  A cell is one (background, rung, rtol) ZERO line; a cell that is `NOT
  CONVERGED` is listed and left out.  REF = the converged cell of the first rung of the --refbg log at --refrtol.
  spread_REF = max |z - REF| over the converged cells (a spread over fit choices: background, matching radius,
  integrator tolerance; not a rigorous enclosure); the ranges of Re s and Im s over the cells are printed too.
  --probe LOG   cells listed, never in the spread (a rung declared a probe)
  --must-exceed LOG   planted faults: the exit code is 1 unless every converged zero in LOG lies farther than spread_REF
                      from REF (the spread is small enough to see the fault)
  --mutate=wide       the spread is multiplied by 1e3 (the must-exceed check must then fire)
  --hop X             a post-hoc reading, printed after the declared one and never in the exit code: converged cells farther
                      than X from REF are listed as having converged to another zero, and the spread over the cells that
                      stayed on the zero is printed
"""
import argparse, re, sys

ZP = re.compile(r'^ZERO (\w+) rm (\S+) \(Mext \S+\) rtol (\S+): s = (\S+) (\S+) i .*?(NOT CONVERGED|converged)\s*$')


def read(path, zero):
    bg, cells, rung = '?', [], 0
    for ln in open(path):
        if ln.startswith('star:'):
            bg = ln[len('star: '):].split(', R =')[0]
        m = ZP.match(ln)
        if m and m.group(1) == zero:
            cells.append(dict(bg=bg, rung=rung, rm=float(m.group(2)), rtol=float(m.group(3)),
                              s=complex(float(m.group(4)), float(m.group(5))), conv=m.group(6) == 'converged'))
        if ln.startswith('RESULT'):
            rung += 1
    return cells


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('logs', nargs='+')
    ap.add_argument('--zero', default='3a')
    ap.add_argument('--refbg', default='bg541_R120')
    ap.add_argument('--refrtol', type=float, default=1e-10)
    ap.add_argument('--probe', nargs='*', default=[])
    ap.add_argument('--must-exceed', nargs='*', default=[])
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--hop', type=float, default=None)
    a = ap.parse_args()
    cells = [c for p in a.logs for c in read(p, a.zero)]
    ref = [c for c in cells if a.refbg in c['bg'] and c['rung'] == 0 and abs(c['rtol'] - a.refrtol) < 1e-20 and c['conv']]
    if len(ref) != 1:
        sys.exit(f'REF cell not found uniquely ({len(ref)})')
    ref = ref[0]['s']
    good = [c for c in cells if c['conv']]
    spread = max(abs(c['s'] - ref) for c in good)
    print(f"zero {a.zero}: {len(cells)} cells, {len(good)} converged")
    for c in cells:
        print(f"  {c['bg']:>28} rung {c['rung']} rm {c['rm']:<8.6g} rtol {c['rtol']:g}: s = {c['s'].real:+.15e} "
              f"{c['s'].imag:+.15f} i  |s - REF| = {abs(c['s'] - ref):.3e}{'' if c['conv'] else '  NOT CONVERGED (left out)'}")
    for p in a.probe:
        for c in read(p, a.zero):
            print(f"  probe {c['bg']:>22} rung {c['rung']} rm {c['rm']:<8.6g} rtol {c['rtol']:g}: s = {c['s'].real:+.6e} "
                  f"{c['s'].imag:+.6f} i  {'converged' if c['conv'] else 'NOT CONVERGED'} (never in the spread)")
    re_, im_ = [c['s'].real for c in good], [c['s'].imag for c in good]
    print(f"REF = {ref.real:+.15e} {ref.imag:+.15f} i")
    print(f"spread_REF = {spread:.3e}   range of Re s {max(re_) - min(re_):.3e}, range of Im s {max(im_) - min(im_):.3e}")
    if a.hop is not None:
        stay = [c for c in good if abs(c['s'] - ref) <= a.hop]
        for c in good:
            if abs(c['s'] - ref) > a.hop:
                print(f"  hop {c['bg']:>22} rung {c['rung']} rm {c['rm']:<8.6g} rtol {c['rtol']:g}: converged to s = "
                      f"{c['s'].real:+.6e} {c['s'].imag:+.9f} i, {abs(c['s'] - ref):.3e} from REF (post hoc, left out below)")
        print(f"post hoc (hop > {a.hop:g}): {len(stay)} of {len(good)} converged cells stayed on the zero, spread = "
              f"{max(abs(c['s'] - ref) for c in stay):.3e}, range of Re s {max(c['s'].real for c in stay) - min(c['s'].real for c in stay):.3e}, "
              f"range of Im s {max(c['s'].imag for c in stay) - min(c['s'].imag for c in stay):.3e}")
    ok = True
    sp = spread * (1e3 if a.mutate == 'wide' else 1.0)
    for p in a.must_exceed:
        for c in read(p, a.zero):
            d = abs(c['s'] - ref)
            seen = c['conv'] and d > sp
            ok &= seen
            print(f"  planted {p.split('/')[-1]}: |s - REF| = {d:.3e} {'>' if d > sp else '<='} spread {sp:.3e}  "
                  f"{'seen' if seen else 'NOT SEEN'}")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
