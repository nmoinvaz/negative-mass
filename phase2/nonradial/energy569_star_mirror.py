"""
#569, theorem B (a) on the star: the outgoing amplitude W_out of the family vanishes at the mirror point s_m = -conj(s_*) of a
growing mode s_*.  Uses #6's complex-s polar solver (polar_solver.PolarProblem through compact_polar) unchanged.

At r_m (vacuum beyond it, metric and scalar decoupled) PolarProblem.interior_zerilli(s) gives (Z, dZ/dr) of the solution regular
at the centre that matches the decaying scalar plane: the family u^(s), up to a normalization.  With mu = f Z'/Z,
q_out(s) = PolarProblem.zerilli_q(s) (the outgoing Zerilli solution e^{-s r*}) and the incoming one q_in(s) = q_out(-s) =
conj(q_out(-conj s)) (the vacuum Zerilli equation is real and even in s), the ratio of amplitudes is
    rho(s) = |W_out / W_in| = |q_in - mu| / |mu - q_out|      (Z_out and Z_in both normalized to 1 at r_m).
q_out is only ever evaluated where it enters a denominator or where Re s >= 0.

Checks and bars (declared before the first run):
  U   unitarity at the real frequency s0 = i Im s_*: |rho(s0) - 1| <= 1e-4.
  M   the mode (s_* polished on #6's D): 1/rho(s_*) <= 1e-3.
  Z   the mirror zero: rho(s_m) <= 1e-3, s_m = -conj(s_*).
  BW  the Breit-Wigner scale: rho(s_m + i eta) within 0.05 of 1/sqrt(5) (|s - s_m| / |s - s_*| there, since rho(s0) = 1).
Mutation (must exit 1):  offset  tests the zero at s_m + i eta instead of s_m.
Usage:  python energy569_star_mirror.py --snap=DIR [--modes=110l2n1,130l3n1] [--mutate=offset]
DIR holds star_a1.1000.npz and star_a1.3000.npz (negative-mass-raw I560-rpi5/needle/stars/snap; sha256 checked).
Exit 0 when every check passes, 1 otherwise.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# id: (star, l, stored s): 110l2n1 from ell2cand560_lib.KNOWN, 130l3n1 and 130l2n1 from energy557_gate.ZEROS
MODES = {'110l2n1': ('1.10', 2, 1.441502e-04 + 0.05283095j),
         '130l3n1': ('1.30', 3, 4.180437873229e-05 + 0.03969344326172001j),
         '130l2n1': ('1.30', 2, 9.926839e-05 + 0.01906807j)}
BAR_U, BAR_M, BAR_Z, BAR_BW = 1e-4, 1e-3, 1e-3, 0.05


def setup(snap, star, l):
    os.environ['I560_RAW'] = os.path.dirname(os.path.dirname(os.path.dirname(snap)))
    import importlib
    import ell2cand560_lib as L0
    importlib.reload(L0)
    L0.SNAP = {k: os.path.join(snap, os.path.basename(v)) for k, v in L0.SNAP.items()}
    L0.SNAPDIR = snap
    L0.setenv(star)
    os.environ['CP_SNAP'] = snap
    import compact_polar as CP
    CP.SNAP = snap
    st, _ = CP.make_star('a' + star + '0')
    return CP.problem(st, l, rtol=1e-12)


def polish(P, s):
    s0, s1 = s, s*(1 + 1e-7)
    d0, d1 = P.D(s0), P.D(s1)
    for it in range(12):
        s2 = s1 - d1*(s1 - s0)/(d1 - d0)
        s0, d0, s1 = s1, d1, s2
        d1 = P.D(s1)
        if abs(s1 - s0) < 1e-13*abs(s1):
            break
    return s1, abs(d1), it + 1


def mu(P, s):
    zz, sv = P.interior_zerilli(s)
    f = 1 - 2*P.Mext/P.rm
    return f*zz[1]/zz[0], sv[-1]/sv[0]


def rho(P, s, qout, qin):
    m, svr = mu(P, s)
    return abs(qin - m)/abs(m - qout), svr


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in (None, 'offset'):
        raise SystemExit('unknown mutation %s' % mut)
    snap = os.path.abspath(os.path.expanduser(arg['snap']))
    ids = arg.get('modes', '110l2n1,130l3n1').split(',')
    ok = True
    for mid in ids:
        star, l, s_st = MODES[mid]
        t0 = time.time()
        P = setup(snap, star, l)
        ss, dfin, nit = polish(P, s_st)
        eta, sig = ss.real, ss.imag
        s0 = 1j*sig
        sm = -np.conj(ss)
        sc = sm + 1j*eta
        q = P.zerilli_q
        qo_s, qo_0, qo_m, qo_c = q(ss), q(s0), q(sm), q(sc)
        r0, _ = rho(P, s0, qo_0, np.conj(qo_0))                      # q_in(s0) = conj(q_out(s0))
        rs, _ = rho(P, ss, qo_s, np.conj(qo_m))                      # q_in(s_*) = conj(q_out(s_m)); enters a denominator only
        zpt = sc if mut == 'offset' else sm
        rm_, svr = rho(P, zpt, qo_c if mut == 'offset' else qo_m, np.conj(q(-np.conj(zpt))))
        rc, _ = rho(P, sc, qo_c, np.conj(q(-np.conj(sc))))
        cU, cM, cZ, cB = abs(r0 - 1) <= BAR_U, 1/rs <= BAR_M, rm_ <= BAR_Z, abs(rc - 1/np.sqrt(5)) <= BAR_BW
        print('%s l=%d star %s: s_* = %.12e %+.12ej (polish %d steps, |D| %.1e), r_m %.2f, M %.4f' % (
            mid, l, star, eta, sig, nit, dfin, P.rm, P.Mext))
        print('   U  rho(s0) - 1        %+.2e  bar %.0e  %s' % (r0 - 1, BAR_U, 'ok' if cU else 'FAILS'))
        print('   M  1/rho(s_*)          %.2e  bar %.0e  %s' % (1/rs, BAR_M, 'ok' if cM else 'FAILS'))
        print('   Z  rho(%s)        %.2e  bar %.0e  %s   (null-vector sv ratio %.1e)' % (
            's_m+i eta' if mut == 'offset' else 's_m     ', rm_, BAR_Z, 'ok' if cZ else 'FAILS', svr))
        print('   BW rho(s_m + i eta)    %.4f  (1/sqrt 5 = %.4f)  %s   %.0fs' % (rc, 1/np.sqrt(5), 'ok' if cB else 'FAILS',
                                                                             time.time() - t0), flush=True)
        ok &= cU and cM and cZ and cB
    print('RESULT %s mutation=%s' % ('PASS' if ok else 'FAIL', mut))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
