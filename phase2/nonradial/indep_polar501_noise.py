"""
#501: float64 sensitivity test of indep_polar501.py.

Every nonzero entry of the assembled matrix is multiplied by (1 + eps xi), xi a fixed complex unit-normal
array (one draw per seed, the same at every s so the finite-difference M'(s) stays consistent).  The shift of
the root per eps measures how the float64 rounding of the matrix entries (relative 1e-16) moves the root:
projected shift = 1e-16 / eps * |s_noisy - s_clean|  (linear scaling, as a bound for random rounding).

A validity check of the linear projection: the same solve with every entry rounded to float32 (relative
rounding rms 3.4e-8) must move s by 0.1 to 10 times the projected rms shift for that rounding.

Run:  python indep_polar501_noise.py --case mini|t10 --N 541 --L 60 [--eps 1e-10] [--seeds 1,2,3] [--s0 S]
Prints one RESULT line per seed (eps = 0 first), the float32 run, a PROJECTED line and a LINEARITY line.
Exit 1 when the projected Re s shift exceeds --bar (default 1e-6) or the linearity check fails.
--mutate=epsscale  applies the noise at 1e6 times the stated eps while the projection still divides by the stated eps
                   (a bookkeeping error in the noise amplitude); the linearity check must then fail.
"""
import argparse, sys, time
import numpy as np
import indep_polar501 as ip


class NoisyProblem(ip.Problem):
    eps = 0.0
    xi = None
    round32 = False
    amp = 1.0

    def assemble(self, s):
        M = super().assemble(s)
        if self.round32:
            M = M.astype(np.complex64).astype(complex)
        if self.eps != 0.0:
            if self.xi is None:
                rng = np.random.default_rng(self.seed)
                self.xi = rng.normal(size=M.shape) + 1j * rng.normal(size=M.shape)
            nz = M != 0
            M = np.where(nz, M * (1 + self.amp * self.eps * self.xi), 0)
        return M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='t10')
    ap.add_argument('--N', type=int, default=541)
    ap.add_argument('--L', type=float, default=60.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--eps', type=float, default=1e-10)
    ap.add_argument('--seeds', default='1,2,3')
    ap.add_argument('--s0', type=complex, default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--mutate', default=None, choices=['epsscale'])
    a = ap.parse_args()
    bg = ip.load_bg(a.case)
    drop = tuple(int(v) for v in a.drop.split(','))
    s0 = a.s0 if a.s0 is not None else {'mini': -5.36e-5 + 0.11952j, 't10': 9.92681e-5 + 0.0190681j}[a.case]
    res = {}
    for seed in [0] + [int(v) for v in a.seeds.split(',')]:
        P = NoisyProblem(bg, ell=2, N=a.N, L=a.L, rfar=a.rfar, drop=drop)
        P.eps = 0.0 if seed == 0 else a.eps
        P.amp = 1e6 if a.mutate == 'epsscale' else 1.0
        P.seed = seed
        t0 = time.time()
        s, z, hist = P.solve(s0, verbose=False)
        res[seed] = s
        print(f"RESULT case={a.case} N={a.N} L={a.L} eps={P.eps:g} seed={seed}: s = {s.real:.12e} {s.imag:+.12e}i "
              f"constraint residual {P.constraint_residual(s, z):.2e}  [{time.time() - t0:.1f}s]", flush=True)
    d = [res[k] - res[0] for k in res if k != 0]
    P = NoisyProblem(bg, ell=2, N=a.N, L=a.L, rfar=a.rfar, drop=drop)
    P.round32 = True
    t0 = time.time()
    s32, z32, _ = P.solve(s0, verbose=False)
    print(f"RESULT case={a.case} N={a.N} L={a.L} float32-rounded entries: s = {s32.real:.12e} {s32.imag:+.12e}i "
          f"constraint residual {P.constraint_residual(s32, z32):.2e}  [{time.time() - t0:.1f}s]", flush=True)
    scale = 1e-16 / a.eps
    pre = max(abs(x.real) for x in d) * scale
    pim = max(abs(x.imag) for x in d) * scale
    print(f"PROJECTED float64 shift: Re {pre:.2e}  Im {pim:.2e}  (eps {a.eps:g}, scale {scale:.1e}; bar {a.bar:g})")
    rms = float(np.sqrt(np.mean([abs(x)**2 for x in d])))
    pred32 = rms * 3.4e-8 / a.eps
    act32 = abs(s32 - res[0])
    ratio = act32 / pred32 if pred32 > 0 else float('inf')
    lin = 0.1 <= ratio <= 10
    print(f"LINEARITY: float32 shift actual {act32:.2e}, projected {pred32:.2e}, ratio {ratio:.2f}  "
          f"{'ok' if lin else 'FAIL'}")
    ok = pre <= a.bar and lin
    print("noise test:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
