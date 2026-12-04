"""
#550 wrapper control: the phantom FileStar of indep_ell3_550_lib reproduces #6's own star.

#6's star (compact_polar.make_star('a1.3000', 1e-10), the tol 1e-10 re-solve #549 used) is written as a background file from its
solve_bvp solution (nodes x, y, y' = f(x, y); scipy's continuous solution is the cubic Hermite spline of exactly these), read back
through FileStar, and compared with #6's own star.bg.

  --out FILE.npz   the file written (default: data/bg/star6.npz of this task's raw folder)
  W1  max over (alpha, a, phi, u) of |FileStar.bg - star.bg| / max(|star.bg|, 1e-300) on 4001 points of [r0, R]      bar 1e-12
  W2  |D(s) wrapped - D(s) native| at s = C03, rtol 1e-12 (one scatter of #6's |D| is about 2e-9, #549's N)          bar 5e-9
--mutate=NAME  wal (alpha = exp(nu) instead of exp(nu / 2))  wu (u -> -u)  wm (m scaled by 1 + 1e-6): each must fail W1 and W2
Exit status 1 if W1 or W2 fails.
"""
import argparse, json, os, sys, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_550_lib as L

BAR_W1, BAR_W2 = 1e-12, 5e-9


class Mut(L.FileStar):
    def __init__(self, path, mutate):
        super().__init__(path)
        self.mut = mutate

    def bg(self, r):
        r = np.atleast_1d(r)
        psi, u, m, nu = self.bgf.spl(r).T
        if self.mut == 'wm':
            m = m * (1 + 1e-6)
        if self.mut == 'wu':
            u = -u
        al = np.exp(nu) if self.mut == 'wal' else np.exp(nu / 2)
        return al, 1.0 / np.sqrt(1.0 - 2 * m / r), np.exp(psi), u


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(L.BGDIR, 'star6.npz'))
    ap.add_argument('--rtol', type=float, default=1e-12)
    ap.add_argument('--mutate', default=None, choices=('wal', 'wu', 'wm'))
    a = ap.parse_args()
    t0 = time.time()
    os.environ['I550_BG'] = 'snap'
    CP, T, Z = L.setup()
    CP.RTOL = a.rtol
    st = CP.make_star(L.L549.SPEC, 1e-10)[0]
    sol = st.sol
    par = dict(w=float(st.w), Q=-8 * np.pi, LAM=10240.0, MU=10240.0 ** 2 / 4.8, Mext=float(st.M), R=float(st.R))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    np.savez(a.out, x=sol.x, y=sol.y[:4], yp=sol.yp[:4], par=json.dumps(par))
    print(f"wrote {a.out}: #6's star, {sol.x.size} mesh nodes, M = {st.M!r}, w = {st.w!r}", flush=True)
    fs = Mut(a.out, a.mutate) if a.mutate else L.FileStar(a.out)
    rr = np.linspace(st.r0, st.R, 4001)
    mine, own = fs.bg(rr), st.bg(rr)
    w1 = max(float(np.max(np.abs(x - y) / np.maximum(np.abs(y), 1e-300))) for x, y in zip(mine, own))
    ok1 = w1 <= BAR_W1
    print(f"W1 wrapped star against #6's star.bg: max relative difference {w1:.3e} (bar {BAR_W1:.0e}) mutate {a.mutate}: "
          f"{'ok' if ok1 else 'FAIL'}", flush=True)
    P_nat = CP.problem(st, 3, rtol=a.rtol, phi_cut=CP.PHICUT)
    P_wrp = CP.problem(fs, 3, rtol=a.rtol, phi_cut=CP.PHICUT)
    s = L.C03
    dn, dw = P_nat.D(s), P_wrp.D(s)
    w2 = abs(dw - dn)
    ok2 = w2 <= BAR_W2
    print(f"W2 D(C03) native {dn!r} wrapped {dw!r}: |difference| {w2:.3e} (bar {BAR_W2:.0e}), r_m {P_nat.rm:.4f} {P_wrp.rm:.4f}: "
          f"{'ok' if ok2 else 'FAIL'}", flush=True)
    print(f"WRAP550 mutate {a.mutate} [{time.time() - t0:.0f}s]")
    sys.exit(0 if ok1 and ok2 else 1)


if __name__ == '__main__':
    main()
