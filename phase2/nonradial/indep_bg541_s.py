"""
#541 part 2: the spread S(L) of converged binary128 zeros over replicates, and the planted-gate readings against a
reference.  Reads the QNEWTON lines of indep_moment532_quad.py logs.

  S.py LOG [LOG ...] [--S L:BAR ...] [--ref RE,IM] [--gate 1e-6] [--spread X] [--mutate=NAME]

  For each box length L the converged zeros (QNEWTON ... converged=yes) are listed; S(L) is the largest pairwise
  distance |z_i - z_j| among them (a spread over replicates: outer radius of the background, N, not an enclosure).
  --S L:BAR   exit 1 when S(L) >= BAR (the pass condition is S(L) < BAR); may be repeated
  --ref       a reference zero; with --gate (default 1e-6) prints, per zero,
                G-a  |z - ref| <= gate                 (the coordinator's literal gate, unchanged)
                G-b  |z - ref| <= spread + S(L)         (needs --spread; the restated gate)
              and exits 1 when a G-a or G-b reading fails
  --mutate    shift (the first zero of each L moved by 2e-6 in Re: the S check must fire at bar 1e-6 where it passed)
"""
import argparse, re, sys
import numpy as np

PAT = re.compile(r'^QNEWTON (\S+) .* L=([0-9.]+) .*converged=(yes|no).* s = ([+-][0-9.]+) ([+-][0-9.]+)i ')


def read(paths):
    z = []
    for p in paths:
        for ln in open(p):
            m = PAT.match(ln)
            if m and m.group(3) == 'yes':
                z.append((m.group(1), float(m.group(2)), complex(float(m.group(4)), float(m.group(5)))))
    return z


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('logs', nargs='+')
    ap.add_argument('--S', action='append', default=[])
    ap.add_argument('--ref')
    ap.add_argument('--gate', type=float, default=1e-6)
    ap.add_argument('--spread', type=float)
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    zs = read(a.logs)
    if not zs:
        sys.exit('no converged QNEWTON line found')
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    bars = {float(s.split(':')[0]): float(s.split(':')[1]) for s in a.S}
    ok = True
    for L in sorted({z[1] for z in zs}):
        g = [list(z) for z in zs if z[1] == L]
        if a.mutate == 'shift':
            g[0][2] += 2e-6
        v = np.array([z[2] for z in g])
        S = max((abs(v[i] - v[j]) for i in range(len(v)) for j in range(i)), default=0.0)
        print(f"L = {L:g}: {len(g)} converged zeros, S = {S:.3e}")
        for t, _, s in g:
            line = f"  {t}: s = {s.real:+.12e} {s.imag:+.12f}i"
            if ref is not None:
                d = abs(s - ref)
                ga = d <= a.gate
                line += f"  |s - ref| = {d:.3e}  G-a {'ok' if ga else 'FAIL'}"
                ok &= ga
                if a.spread is not None:
                    gb = d <= a.spread + S
                    line += f"  G-b (<= {a.spread + S:.3e}) {'ok' if gb else 'FAIL'}"
                    ok &= gb
            print(line)
        if L in bars:
            hit = S < bars[L]
            ok &= hit
            print(f"  S({L:g}) = {S:.3e} {'<' if hit else '>='} {bars[L]:g}  {'ok' if hit else 'FAIL'}")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
