"""
#557, stage A: the linearized polar equations in the time domain with H2 independent of H0.

lincommon.linearize (#6's linearization, imported unchanged) is applied to RW-gauge fields u(t, r) with no e^{st} factor:
    h_tt = e^nu H0 Y, h_tr = H1 Y, h_rr = e^lam H2 Y, h_thth = r^2 K Y, h_phph = r^2 sin^2 K Y,   delta Z = (F + i G) Y,
so each equation is an operator in d_t and d_r.  The trace-reversed equations dEbar_ab are converted to
dE_ab = dEbar_ab - (1/2) g_ab g^cd dEbar_cd (the Einstein form G_ab - 8 pi eps T_ab, background Ebar = 0), the angular
dependence is separated with the Legendre equation, and the functional derivatives of the second-order action
    S2 = (1/2) int u . P u,   dS = int [ -(1/16 pi) sqrt(-g) E^ab dg_ab ] + int eps sqrt(-g) (KG_R dF + KG_I dG)
are written as the six rows EL_I = (P u)_I.  The sphere is integrated with int Y^2 dOmega = 1.
Output: the pickle given by --out (default energy557_eqs.pkl beside this file's raw folder), the rows as sympy expressions in
the jets of u and in the background symbols nu0, lam0, phi0 (functions of r).
Run:  python energy557_linearize.py --out=FILE      (about as long as derive_nonradial.py)
"""
import os
import pickle
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lincommon as lc
from lincommon import t, r, th, eps, nu0, lam0, p0, Yf, Ysym, Ypsym, bgsub, angsub

T0 = time.time()
NAMES = ('H0', 'H1', 'H2', 'K', 'F', 'G')


def main(out):
    u = [sp.Function(n)(t, r) for n in NAMES]
    H0, H1, H2, K, F, G = u
    h = sp.zeros(4, 4)
    h[0, 0] = sp.exp(nu0)*H0*Yf
    h[0, 1] = h[1, 0] = H1*Yf
    h[1, 1] = sp.exp(lam0)*H2*Yf
    h[2, 2] = r**2*K*Yf
    h[3, 3] = r**2*sp.sin(th)**2*K*Yf
    print('linearizing ...', flush=True)
    eqs, bg = lc.linearize(h, F*Yf, G*Yf)
    print('  done %.0fs' % (time.time() - T0), flush=True)
    bgR = bg['R'].applyfunc(lambda z: sp.simplify(bgsub(z)))
    print('background Einstein residual all zero:', all(z == 0 for z in bgR),
          ' KG:', sp.simplify(bgsub(bg['KG'])), flush=True)

    def Y(z, key):
        z = angsub(bgsub(z))
        return sp.expand(z.coeff(Ysym)), sp.expand(z.coeff(Ypsym)), z

    A, B = sp.exp(nu0), sp.exp(lam0)
    c = {}
    for k, nm in (((0, 0), 'tt'), ((0, 1), 'tr'), ((1, 1), 'rr')):
        cy, cyp, z = Y(eqs[k], nm)
        assert sp.simplify(cyp) == 0, nm
        c[nm] = cy
        print('  separated', nm, '%.0fs' % (time.time() - T0), flush=True)
    zang = eqs[(2, 2)] + eqs[(3, 3)]/sp.sin(th)**2
    cy, cyp, z = Y(zang, 'ang')
    cyp = sp.simplify(cyp)
    print('  angular trace free of Y\':', cyp == 0, flush=True)
    assert cyp == 0
    c['ang'] = cy
    for k in ('KG0', 'KG1'):
        cy, cyp, z = Y(eqs[k], k)
        assert sp.simplify(cyp) == 0, k
        c[k] = cy
    tr = -c['tt']/A + c['rr']/B + c['ang']/r**2
    E = {'tt': c['tt'] + A*tr/2, 'tr': c['tr'], 'rr': c['rr'] - B*tr/2, 'ang': c['ang']/r**2 - tr}
    sq = sp.exp((nu0 + lam0)/2)*r**2
    el = [-sq*E['tt']/A/(16*sp.pi),
          sq*2*E['tr']/(A*B)/(16*sp.pi),
          -sq*E['rr']/B/(16*sp.pi),
          -sq*E['ang']/(16*sp.pi),
          eps*sq*c['KG0'],
          eps*sq*c['KG1']]
    el = [sp.expand(bgsub(z)) for z in el]
    with open(out, 'wb') as fh:
        pickle.dump({'el': el, 'names': NAMES}, fh)
    print('wrote %s %.0fs' % (out, time.time() - T0), flush=True)


if __name__ == '__main__':
    a = dict(x[2:].partition('=')[::2] for x in sys.argv[1:] if x.startswith('--'))
    main(a.get('out', os.path.join(HERE, 'energy557_eqs.pkl')))
