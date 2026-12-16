"""
#557, planted truth: a negative-energy field in a cavity, weakly coupled to a radiating positive-energy field, with an exact rate.

Fields phi, chi on x >= 0, action density (sg = +1: phi has negative energy; sg = -1: the positive-energy control)
    L = -sg/2 (phi_t^2 - phi_x^2 - V phi^2) + 1/2 (chi_t^2 - chi_x^2) - g phi chi,
    V = 0, g = g0 for x < a;  V = V1, g = 0 for x > a;  phi = chi = 0 at x = 0.
The rows delta S / delta u go through the same System class as the polar perturbation (energy557_current.py): self-adjointness,
the Noether pair (e, j) and its exact identity are checked symbolically, E and J are evaluated by the same EJ code
(energy557_lib.py), with the nodes, weights and forms of the identity gate.  The complex frequency is the root of an explicit
4 x 4 determinant (piecewise solutions, no integration).

Checks, bars declared in the README of the raw folder before the run of record:
  P1  the exact complex mode through E and F: eta_rec(R) = -F(R) / (2 E(<R)) equals eta_exact at five radii, relative 1e-8.
  P2  golden rule on the real axis, as for the star: E(<R_E) of the real-axis solution at sigma_0 = Re(omega) and the flux
      of its outgoing component, L_out = 1/2 j_H(out).  On the real axis |W_in| = |W_out|; at the resonance center
      S = W_out / W_in = -S_bg, so the emitted amplitude W_e = W_out - S_bg W_in = 2 W_out and the emitted flux is
      L_e = 4 L_out (Breit-Wigner).  eta_GR = -L_e / (2 E).  |eta_GR / eta_exact - 1| <= 5 % at g0 = 0.05 and the error at
      g0 = 0.025 is at most half of that at 0.1.  The literal ratio -L_out / (2 E eta) is reported (expected 1/4).
  P3  sign: E < 0 and eta > 0 for sg = +1 (and E > 0, eta < 0 for sg = -1); the negative part of E sits in phi.
  Mutations (each must exit 1):  --mutate=drop_cross  drops the phi-chi term of L1 (P1 fails);  --mutate=inL  takes L from the
  incoming component (P2 fails);  --mutate=noBW  omits the factor 4 (P2 fails).
Usage:  python energy557_plant.py [--mutate=...] [--out=FILE] [--cache=DIR]
Exit 0 when every check passes, 1 otherwise.
"""
import json
import os
import pickle
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy557_current as EC
import energy557_lib as EL

A_CAV, V1 = 4.0, 2.0
CASES = [(+1, 0.1), (+1, 0.05), (+1, 0.025), (-1, 0.1), (-1, 0.05)]
BAR_ID, BAR_GR, FALL = 1e-8, 0.05, 2.0
EMIT = 4.0
FRACS = (0.2, 0.4, 0.6, 0.8, 1.0)


def derive(mut, path):
    t, x = sp.symbols('t x', real=True)
    sg, V, g, Vp, gp = sp.symbols('sg V g Vp gp', real=True)
    phi, chi = sp.Function('phi')(t, x), sp.Function('chi')(t, x)
    rows = [sg*(sp.diff(phi, t, 2) - sp.diff(phi, x, 2) + V*phi) - g*chi,
            -sp.diff(chi, t, 2) + sp.diff(chi, x, 2) - g*phi]

    def Dr(c):
        return sp.diff(c, x) + sp.diff(c, V)*Vp + sp.diff(c, g)*gp

    sysm = EC.System(('phi', 'chi'), Dr, t, x)
    ok, E, J, xs, c = sysm.analyze(rows, {}, drop=(0, 1) if mut == 'drop_cross' else None, label='[toy] ')
    syms = dict(x=x, sg=sg, V=V, g=g, Vp=Vp, gp=gp)
    pickle.dump(dict(E=E, J=J, xs=xs, mut=mut, c=c, names=sysm.names, syms=syms, ok=ok), open(path, 'wb'))
    return ok


def modes(sg, g0, om):
    """per-region wavenumbers, eigenvector ratios and the interface matrix at complex omega"""
    Dp = 1j*g0/np.sqrt(complex(sg))
    D = np.array([Dp, -Dp])
    k = np.sqrt(om**2 + D)
    r = sg*D/g0
    kap = np.sqrt(V1 - om**2 + 0j)
    return D, k, r, kap


def interface(sg, g0, om, real_axis=False):
    D, k, r, kap = modes(sg, g0, om)
    a = A_CAV
    s, c = np.sin(k*a), np.cos(k*a)
    cols = [[s[0], k[0]*c[0], r[0]*s[0], r[0]*k[0]*c[0]], [s[1], k[1]*c[1], r[1]*s[1], r[1]*k[1]*c[1]],
            [-1, kap, 0, 0], [0, 0, -1, -1j*om]]
    if real_axis:
        cols.append([0, 0, -1, 1j*om])
    return np.array(cols, complex).T


def root(sg, g0, om0):
    f = lambda w: np.linalg.det(interface(sg, g0, w))
    w0, w1 = om0, om0*(1 + 1e-4) + 1e-6j
    f0, f1 = f(w0), f(w1)
    for _ in range(60):
        w2 = w1 - f1*(w1 - w0)/(f1 - f0)
        w0, f0, w1 = w1, f1, w2
        f1 = f(w1)
        if abs(w1 - w0) < 1e-15*abs(w1):
            break
    return w1


def uncoupled(sg):
    """cavity frequency of phi at g0 = 0: k cot(k a) = -kappa, the first root above 1"""
    from scipy.optimize import brentq
    f = lambda k: k/np.tan(k*A_CAV) + np.sqrt(V1 - k*k)
    ks = np.linspace(1.0, np.sqrt(V1) - 1e-9, 4000)
    v = [f(k) for k in ks]
    for i in range(len(ks) - 1):
        if v[i]*v[i + 1] < 0 and abs(v[i]) < 50 and abs(v[i + 1]) < 50:
            return brentq(f, ks[i], ks[i + 1])
    raise RuntimeError('no cavity mode')


def field_vector(sg, g0, om, amps, x, comp):
    """x^ = (u^, s u^, u^_x) at the nodes x; comp: 'all' | 'out' | 'in'; amps = (A+, A-, C, Do[, Di])"""
    D, k, r, kap = modes(sg, g0, om)
    s = -1j*om
    n = len(x)
    ph = np.zeros(n, complex); dph = np.zeros(n, complex); ch = np.zeros(n, complex); dch = np.zeros(n, complex)
    inn = x < A_CAV
    xi = x[inn]
    for m in (0, 1):
        ph[inn] += amps[m]*np.sin(k[m]*xi); dph[inn] += amps[m]*k[m]*np.cos(k[m]*xi)
        ch[inn] += amps[m]*r[m]*np.sin(k[m]*xi); dch[inn] += amps[m]*r[m]*k[m]*np.cos(k[m]*xi)
    xo = x[~inn] - A_CAV
    if comp in ('all',):
        ph[~inn] = amps[2]*np.exp(-kap*xo); dph[~inn] = -kap*amps[2]*np.exp(-kap*xo)
    if comp in ('all', 'out'):
        ch[~inn] += amps[3]*np.exp(1j*om*xo); dch[~inn] += 1j*om*amps[3]*np.exp(1j*om*xo)
    if comp in ('all', 'in') and len(amps) > 4:
        ch[~inn] += amps[4]*np.exp(-1j*om*xo); dch[~inn] += -1j*om*amps[4]*np.exp(-1j*om*xo)
    if comp == 'in':
        ch[~inn] = amps[4]*np.exp(-1j*om*xo); dch[~inn] = -1j*om*amps[4]*np.exp(-1j*om*xo)
    u = np.stack([ph, ch], 1)
    du = np.stack([dph, dch], 1)
    return np.concatenate([u, s*u, du], 1)


def edges_for(X):
    e1 = np.linspace(0, A_CAV, 17)
    e2 = np.linspace(A_CAV, X, int(round((X - A_CAV)/0.25)) + 1)
    return np.concatenate([e1, e2[1:]])


def integrate(ejm, sg, g0, om, amps, edges, comp='all'):
    """E(<R), F(R) and the split at all panel ends"""
    s = -1j*om
    xs, ws = EL.gauss(edges)
    NP, NG = xs.shape
    z = np.zeros(xs.size)

    def mats(x):
        inn = x < A_CAV
        return ejm.mats(x=x, sg=sg, V=np.where(inn, 0.0, V1), g=np.where(inn, g0, 0.0), Vp=0*x, gp=0*x)

    X = field_vector(sg, g0, om, amps, xs.ravel(), comp)
    E, _ = mats(xs.ravel())
    eH = EL.form(X, E).reshape(NP, NG)
    masks = {'phi': np.zeros((6, 6), bool), 'chi': np.zeros((6, 6), bool), 'cross': np.zeros((6, 6), bool)}
    for i in range(6):
        for j in range(6):
            fi, fj = i % 2, j % 2
            if fi == 0 and fj == 0:
                masks['phi'][i, j] = True
            elif fi == 1 and fj == 1:
                masks['chi'][i, j] = True
            else:
                masks['cross'][i, j] = True
    parts = {k: v.reshape(NP, NG) for k, v in EL.split(X, E, masks).items()}
    # j at panel ends: the left end of panel i, then the right end of the last
    xb = np.array(edges, float)
    xb_in = np.where(xb == A_CAV, A_CAV - 1e-12, xb)
    Xb = field_vector(sg, g0, om, amps, xb_in, comp)
    _, Jb = mats(xb_in)
    jH = EL.form(Xb, Jb)
    cum = lambda f: np.concatenate([[0.0], np.cumsum(np.sum(ws*f, axis=1))])/2
    return dict(E=cum(eH), F=(jH - jH[0])/2, jH=jH, parts={k: cum(v) for k, v in parts.items()}, s=s)


def run_case(ejm, sg, g0, mut):
    om0 = uncoupled(sg)
    om = root(sg, g0, om0)
    eta_exact = om.imag
    # complex mode
    M = interface(sg, g0, om)
    sv = np.linalg.svd(M, compute_uv=False)
    _, _, Vh = np.linalg.svd(M)
    amps = Vh[-1].conj()
    amps = amps/amps[0]
    X = 80.0
    edges = edges_for(X)
    d = integrate(ejm, sg, g0, om, amps, edges)
    rows = []
    for f in FRACS:
        k = int(np.argmin(np.abs(edges - f*X)))
        lhs, rhs = 2*eta_exact*d['E'][k], d['F'][k]
        rec = -d['F'][k]/(2*d['E'][k])
        rows.append(dict(R=float(edges[k]), E=float(d['E'][k]), F=float(d['F'][k]), eta_rec=float(rec),
                         rel_id=float(abs(lhs + rhs)/max(abs(lhs), abs(rhs))), rel_eta=float(abs(rec/eta_exact - 1)),
                         **{'E_' + kk: float(vv[k]) for kk, vv in d['parts'].items()}))
    # real axis at sigma_0
    sig = om.real
    Mr = interface(sg, g0, sig + 0j, real_axis=True)
    _, svr, Vhr = np.linalg.svd(Mr)
    ar = Vhr[-1].conj()
    ar = ar/ar[0]
    RE = A_CAV + 3.0
    edr = edges_for(RE)
    dr = integrate(ejm, sg, g0, sig + 0j, ar, edr)
    Eco = float(dr['E'][-1])
    dout = integrate(ejm, sg, g0, sig + 0j, ar, edges_for(RE + 2), comp='out')
    din = integrate(ejm, sg, g0, sig + 0j, ar, edges_for(RE + 2), comp='in')
    Lout = float(dout['jH'][-1])/2
    Lin = float(din['jH'][-1])/2
    L = Lin*EMIT if mut == 'inL' else Lout*(1.0 if mut == 'noBW' else EMIT)
    eta_gr = -L/(2*Eco)
    eta_lit = -Lout/(2*Eco)
    # total j_H on the real axis, at the end of the cavity region
    dall = integrate(ejm, sg, g0, sig + 0j, ar, edges_for(RE + 2))
    return dict(sg=sg, g0=g0, omega=[om.real, om.imag], eta_exact=float(eta_exact), sv_min=float(sv[-1]),
                rows=rows, id_max=max(r['rel_id'] for r in rows), eta_max=max(r['rel_eta'] for r in rows),
                E_real=Eco, Lout=Lout, Lin=Lin, jtot_real=float(dall['jH'][-1]), eta_gr=float(eta_gr), lit_ratio=float(eta_lit/eta_exact),
                gr_err=float(abs(eta_gr/eta_exact - 1)), E_phi=float(dr['parts']['phi'][-1]), E_chi=float(dr['parts']['chi'][-1]),
                E_cross=float(dr['parts']['cross'][-1]), E_complex_end=rows[-1]['E'])


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in (None, 'drop_cross', 'inL', 'noBW'):
        raise SystemExit('unknown mutation %s' % mut)
    cache = os.path.expanduser(arg.get('cache', '/tmp'))
    pk = os.path.join(cache, 'plant_%s.pkl' % ('drop_cross' if mut == 'drop_cross' else 'none'))
    sym_ok = derive('drop_cross' if mut == 'drop_cross' else None, pk)
    ejm = EL.EJ(pk)
    res = [run_case(ejm, sg, g0, mut) for sg, g0 in CASES]
    ok = bool(sym_ok)
    out = dict(mutate=mut, symbolic_ok=bool(sym_ok), a=A_CAV, V1=V1, bars=dict(identity=BAR_ID, golden_rule=BAR_GR, fall=FALL), cases=res)
    for r in res:
        p1 = r['id_max'] <= BAR_ID and r['eta_max'] <= BAR_ID
        print('sg %+d g0 %.3f  omega %.10f %+.4ei  eta_exact %.6e | P1 id %.1e eta %.1e | E_real %+.4e Lout %+.4e Lin %+.4e jtot %+.1e  eta_GR %.6e (%.2f %%) literal %.4f | E phi %+.3e chi %+.3e cross %+.3e'
              % (r['sg'], r['g0'], r['omega'][0], r['omega'][1], r['eta_exact'], r['id_max'], r['eta_max'], r['E_real'], r['Lout'], r['Lin'],
                 r['jtot_real'], r['eta_gr'], 100*r['gr_err'], r['lit_ratio'], r['E_phi'], r['E_chi'], r['E_cross']), flush=True)
        ok &= p1
    ph = [r for r in res if r['sg'] == 1]
    p2 = ph[1]['gr_err'] <= BAR_GR and ph[2]['gr_err']*FALL <= ph[0]['gr_err']
    p2c = all(r['gr_err'] <= BAR_GR for r in res if r['sg'] == -1 and r['g0'] <= 0.05)
    p3 = all((r['E_phi'] < 0 and r['E_chi'] > 0 and r['eta_exact'] > 0 and r['E_real'] < 0) for r in ph) and \
        all((r['E_phi'] > 0 and r['eta_exact'] < 0 and r['E_real'] > 0) for r in res if r['sg'] == -1)
    print('P1 identity/rate at five radii (bar %.0e): %s' % (BAR_ID, 'PASS' if all(r['id_max'] <= BAR_ID and r['eta_max'] <= BAR_ID for r in res) else 'FAIL'))
    print('P2 golden rule (%.0f %% at g0 = 0.05, error(0.025) <= error(0.1) / %.1f): %s ; control sg = -1: %s' % (100*BAR_GR, FALL, 'PASS' if p2 else 'FAIL', 'PASS' if p2c else 'FAIL'))
    print('P3 signs: %s' % ('PASS' if p3 else 'FAIL'))
    ok &= p2 and p2c and p3
    out.update(p2=bool(p2), p2_control=bool(p2c), p3=bool(p3), ok=bool(ok))
    if 'out' in arg:
        json.dump(out, open(arg['out'], 'w'), indent=1)
    print('RESULT %s mutation=%s' % ('PASS' if ok else 'FAIL', mut))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
