"""
#531: the default path of indep_polar501.py is unchanged bit for bit by the `equil` option.

Loads the source of record (a copy of indep_polar501.py at main 2452c44, --base) and the current indep_polar501.py,
runs Problem.solve (default arguments) and main() of each on the same problem, and compares
  (i)  the final s, the whole Newton history and the final vector z, with `==` on the arrays (no tolerance);
  (ii) the printed RESULT line of main(), with the run time removed.
Exit status 1 unless both are identical. --mutate=equil runs the current module with equil=True instead (and `--equil`
on the command line of main()): the comparison must then fail, so the check can.

Usage: python indep_polar501_ell3_bitcheck.py --base PATH --case mini|t10 --N 161 --L 40 [--ell 2] [--s0 S] [--tag TAG]
                                              [--mutate equil]
"""
import argparse, contextlib, importlib.util, io, re, sys, time
import numpy as np


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def run_main(mod, argv):
    old = sys.argv
    sys.argv = ['indep_polar501.py'] + argv
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            mod.main()
    finally:
        sys.argv = old
    return re.sub(r'\[\d+\.\d+s\]', '[TIME]', buf.getvalue())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--base', required=True)
    ap.add_argument('--cur', default='indep_polar501.py')
    ap.add_argument('--case', default='mini')
    ap.add_argument('--N', type=int, default=161)
    ap.add_argument('--L', type=float, default=40.0)
    ap.add_argument('--ell', type=int, default=2)
    ap.add_argument('--s0', type=complex, default=None)
    ap.add_argument('--tag', default='')
    ap.add_argument('--mutate', default=None, choices=('equil',))
    a = ap.parse_args()
    base, cur = load(a.base, 'ip_base'), load(a.cur, 'ip_cur')
    s0 = a.s0 if a.s0 is not None else {'mini': -5.36e-5 + 0.11952j, 't10': 9.92681e-5 + 0.0190681j}[a.case]
    kw = dict(ell=a.ell, N=a.N, L=a.L, rfar=2000.0)
    t0 = time.time()
    res = []
    for mod, eq in ((base, False), (cur, a.mutate == 'equil')):
        P = mod.Problem(mod.load_bg(a.case), **kw)
        if eq:
            res.append(P.solve(s0, verbose=False, equil=True))
        else:
            res.append(P.solve(s0, verbose=False))
    (s1, z1, h1), (s2, z2, h2) = res
    same_s = (s1 == s2)
    same_h = (len(h1) == len(h2)) and all(x == y for x, y in zip(h1, h2))
    same_z = bool(np.array_equal(z1, z2))
    argv = ['--case', a.case, '--N', str(a.N), '--L', str(a.L), '--ell', str(a.ell), '--s0', str(s0)]
    out1 = run_main(base, argv)
    out2 = run_main(cur, argv + (['--equil'] if a.mutate == 'equil' else []))
    same_out = (out1 == out2)
    print(f"BITCHECK {a.tag} case={a.case} ell={a.ell} N={a.N} L={a.L} mutate={a.mutate}: s_base = {s1.real:.17e} {s1.imag:+.17e}i, "
          f"s_cur = {s2.real:.17e} {s2.imag:+.17e}i, its {len(h1)} / {len(h2)}")
    print(f"BITCHECK {a.tag} identical: s {same_s}, history {same_h}, z {same_z}, RESULT line {same_out}  [{time.time() - t0:.0f}s]")
    if not same_out:
        print('  base:', out1.strip()); print('  cur: ', out2.strip())
    ok = same_s and same_h and same_z and same_out
    print('ok' if ok else 'FAIL: not identical', flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
