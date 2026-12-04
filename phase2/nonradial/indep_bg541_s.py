"""
#541 part 2: the spread S(L) of converged binary128 zeros over replicates, and the planted-gate readings against a
reference.  Reads the QNEWTON lines (and the command on the first line) of indep_moment532_quad.py logs.

  S.py LOG [LOG ...] [--S L:BAR ...] [--ref RE,IM] [--gate 1e-6] [--spread X] [--offt A] [--old LOG ...] [--mutate=NAME]

  For each box length L the converged zeros (QNEWTON ... converged=yes) are listed; S(L) is the largest pairwise
  distance |z_i - z_j| among them (a spread over replicates: outer radius of the background, N; not an enclosure).
  --S L:BAR   exit 1 when S(L) >= BAR (the pass condition is S(L) < BAR); may be repeated
  --ref       a reference zero; with --gate (default 1e-6) prints, per zero,
                G-a  |z - ref| <= gate                 (the coordinator's literal gate, unchanged)
                G-b  |z - ref| <= spread + S(L)         (needs --spread; the restated gate)
              and exits 1 when a G-a or G-b reading fails
  --offt A    also prints G-c (a reading only, never in the exit code): |z - ref| <= S(L) + A 8^(-(L - 60)/10), the
              truncation-aware reading #532 declared as P1t (A = 5.91e-6 there)
  --old LOG   logs of #532 on its old backgrounds: for every cell with the same (L, N, background) the difference
              new - old is printed (background R120 <-> minibs_R130, R150 <-> minibs_R150: A and B)
  --mutate    shift (the first zero of each L moved by 2e-6 in Re: the S check must fire at bar 1e-6 where it passed)
"""
import argparse, os, re, sys
import numpy as np

PAT = re.compile(r'^QNEWTON .* N=(\d+) L=([0-9.]+) .*converged=(yes|no).* s = ([+-][0-9.]+) ([+-][0-9.]+)i ')
BG = {'minibs_R130': 'A', 'minibs_R150': 'B', 'bg541_R120': 'A', 'bg541_R150': 'B'}


def read(paths):
    z = []
    for p in paths:
        head = open(p).readline()
        mb = re.search(r'--bgfile \S*/(\w+)\.npz', head)
        bg = BG.get(mb.group(1), '?') if mb else '?'
        for ln in open(p):
            m = PAT.match(ln)
            if m and m.group(3) == 'yes':      # the tag is the log's file name (a run without --tag has none in the line)
                z.append(dict(tag=os.path.basename(p)[:-4], N=int(m.group(1)), L=float(m.group(2)), bg=bg,
                              s=complex(float(m.group(4)), float(m.group(5)))))
    return z


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('logs', nargs='+')
    ap.add_argument('--S', action='append', default=[])
    ap.add_argument('--ref')
    ap.add_argument('--gate', type=float, default=1e-6)
    ap.add_argument('--spread', type=float)
    ap.add_argument('--offt', type=float)
    ap.add_argument('--old', nargs='*', default=[])
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    zs = read(a.logs)
    if not zs:
        sys.exit('no converged QNEWTON line found')
    old = {(z['L'], z['N'], z['bg']): z for z in read(a.old)}
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    bars = {float(s.split(':')[0]): float(s.split(':')[1]) for s in a.S}
    ok = True
    for L in sorted({z['L'] for z in zs}):
        g = [dict(z) for z in zs if z['L'] == L]
        if a.mutate == 'shift':
            g[0]['s'] += 2e-6
        v = np.array([z['s'] for z in g])
        S = max((abs(v[i] - v[j]) for i in range(len(v)) for j in range(i)), default=0.0)
        print(f"L = {L:g}: {len(g)} converged zeros, S = {S:.3e}")
        for z in g:
            s = z['s']
            line = f"  {z['tag']} (N {z['N']}, bg {z['bg']}): s = {s.real:+.12e} {s.imag:+.12f}i"
            if ref is not None:
                d = abs(s - ref)
                ga = d <= a.gate
                line += f"  |s - ref| = {d:.3e}  G-a {'ok' if ga else 'FAIL'}"
                ok &= ga
                if a.spread is not None:
                    gb = d <= a.spread + S
                    line += f"  G-b (<= {a.spread + S:.3e}) {'ok' if gb else 'FAIL'}"
                    ok &= gb
                if a.offt is not None:
                    bc = S + a.offt * 8.0 ** (-(L - 60.0) / 10.0)
                    line += f"  G-c (<= {bc:.3e}, reading) {'ok' if d <= bc else 'FAIL'}"
            o = old.get((z['L'], z['N'], z['bg']))
            if o is not None:
                dd = s - o['s']
                line += f"  new - old({o['tag']}): dRe {dd.real:+.3e} dIm {dd.imag:+.3e}"
            print(line)
        if L in bars:
            hit = S < bars[L]
            ok &= hit
            print(f"  S({L:g}) = {S:.3e} {'<' if hit else '>='} {bars[L]:g}  {'ok' if hit else 'FAIL'}")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
