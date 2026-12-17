"""
#569, planted checks: the statements of energy569.md (theorems A and B) on the toy of energy557_plant.py, whose growing mode is
the exact root of a 4 x 4 determinant.  The toy's fields, matching, current (E, J from energy557_current.System) and Gauss
integration are those of energy557_plant.py and energy557_lib.py, imported unchanged.

Toy: phi (energy sign -sg) in a cavity 0 < x < a, coupled by g0 to chi (positive energy), which radiates; for x > a the two
decouple (g = 0), phi decays as C e^{-kappa (x - a)} (the closed channel) and chi = Do e^{i w (x - a)} + Di e^{-i w (x - a)}
(the open channel).  Fields go as e^{-i w t}, so s = -i w and Re s = Im w.  The family u(w) is the null vector of the 4 x 5
matching matrix normalized to A+ = 1 (analytic in w); W_out = Do, W_in = Di; the mode w_* has Di = 0.  The closed-form exterior
energies (x > R >= a; c = phi amplitude at R, d = chi amplitude at R) are
    E_cl(>R) = -sg (V1 + |w|^2 + |kappa|^2) |c|^2 / (8 Re kappa),   E_open(>R) = |w|^2 |d|^2 / (4 Im w)  (Im w > 0),
and T0 compares them with the Gauss integral of the same E matrix on a finite strip.

Checks and bars (declared here before the first run):
  T0  closed-form strip energies of phi and chi on [a, a + 40] equal energy557_lib's Gauss integral, relative 1e-10.
  T1  (lemma 1) 2 Re s E(<R) + F(R) = 0 at R = a/2, a, a + 3, a + 40, relative 1e-8.
  T2  (theorem A) Re s > 0; the total E(<a) + E_cl(>a) + E_open(>a) = 0 to 1e-8 of |E(<a)|; E(<R) < 0 and F(R) > 0 at
      R = a, a + 3, a + 40; the positive energy is the chi wave train beyond a: E_open(>a) = -(E(<a) + E_cl(>a)) > 0.
  T3  (theorem B a) mirror zero: |Do(conj w_*)| <= 1e-8 |Do(Re w_*)|; mode: |Di(w_*)| <= 1e-8 |Di(Re w_*)|; on the real axis
      | |Do| / |Di| - 1 | <= 1e-10 at Re w_*.
  T4  (theorem B b) exact rate at R = a and R = a + 3: Re s = F_open(R) / (2 |E_*(<R) + E_cl,*(>R)|) and
      Re s = 4 L_out / (2 |E_res(<R) + E_cl,res(>R)|) * q_b * q_X * q_E, both to 1e-8 relative.
  T5  (theorem B c) the error is O(Re s), Re s ~ g0^2: (a) |Q(a) - 1|, Q = q_b q_X q_E (independent of the normalization), at
      g0 = 0.025 at most 1/8 of its value at g0 = 0.1; (b) the closed-tail corrected estimate 4 L_out / (2 |E_res(<a+3) +
      E_cl,res(>a+3)|) has error err_corr at g0 = 0.025 at most 1/8 of that at 0.1; (c) #557's estimate with E_res(<a+3) alone
      has 1 + err557 = (1 + err_corr)(1 + tau), tau = |E_cl,res(>a+3)| / |E_res(<a+3)| (to 1e-12), and tau > |err_corr| at
      g0 = 0.025: the closed tail beyond a + 3 is the larger part of #557's error there.
      (A first draft put T5a on q_b alone; it was replaced before the first run, since q_b depends on the normalization.)
Mutations (each must exit 1):
  kinsign  flips the kinetic sign of phi (sg = -1, a positive-energy cavity): the mode decays, T2's signs fail.
  mirror   looks for the zero of Do at -conj(w_*) (the point conj(s_*) of the s-plane) instead of conj(w_*): T3 fails.
  noclosed leaves the closed tail E_cl out of the exact rate: T4 fails.
  stripE   scales the E matrix of T0's Gauss strip integral by 1.01 (the closed forms unchanged): T0 fails.
  fluxJ    scales the J matrix by 1.01 where E(<R) and F(R) are integrated (the flux of the current off by 1 %): T1 fails.
  (stripE and fluxJ were added by #576, from #570's review, G4.)
Usage:  python energy569_toy.py [--mutate=NAME] [--cache=DIR] [--out=FILE]
Exit 0 when every check passes, 1 otherwise.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy557_lib as EL
import energy557_plant as PL

A = PL.A_CAV
V1 = PL.V1
G0S = (0.1, 0.05, 0.025, 0.0125)
MUTS = (None, 'kinsign', 'mirror', 'noclosed', 'stripE', 'fluxJ')


def family(sg, g0, om):
    """(A+, A-, C, Do, Di) of the regular solution with phi decaying, normalized A+ = 1, at complex om"""
    M = PL.interface(sg, g0, om, real_axis=True)
    _, sv, Vh = np.linalg.svd(M)
    v = Vh[-1].conj()
    return v/v[0], sv


def kappa(om):
    return np.sqrt(V1 - om**2 + 0j)


def ext_amp(sg, g0, om, amps, R):
    """phi and chi amplitudes at R >= a: c = C e^{-kappa (R-a)}, (do, di) = (Do e^{i w (R-a)}, Di e^{-i w (R-a)})"""
    y = R - A
    return amps[2]*np.exp(-kappa(om)*y), amps[3]*np.exp(1j*om*y), amps[4]*np.exp(-1j*om*y)


def E_cl(sg, om, c):
    k = kappa(om)
    return float(-sg*(V1 + abs(om)**2 + abs(k)**2)*abs(c)**2/(8*k.real))


def E_open(om, d):
    return float(abs(om)**2*abs(d)**2/(4*om.imag))


class Scaled:
    """E and J of an EJ object times constant factors (the stripE and fluxJ mutations)"""

    def __init__(self, ejm, fe=1.0, fj=1.0):
        self.ejm, self.fe, self.fj = ejm, fe, fj

    def mats(self, **kw):
        E, J = self.ejm.mats(**kw)
        return E*self.fe, J*self.fj


def strip(ejm, sg, g0, om, amps, R, X, comp):
    """Gauss integral (1/2) int_R^X e_H of one exterior component ('phi' or 'chi')"""
    edges = np.linspace(R, X, int(round((X - R)/0.25)) + 1)
    xs, ws = EL.gauss(edges)
    Xv = PL.field_vector(sg, g0, om, amps, xs.ravel(), 'all')
    n = len(xs.ravel())
    inn = xs.ravel() < A
    E, _ = ejm.mats(x=xs.ravel(), sg=sg, V=np.where(inn, 0.0, V1), g=np.where(inn, g0, 0.0), Vp=0*xs.ravel(), gp=0*xs.ravel())
    keep = [0, 2, 4] if comp == 'phi' else [1, 3, 5]
    Y = np.zeros_like(Xv)
    Y[:, keep] = Xv[:, keep]
    return float(np.sum(ws.ravel()*EL.form(Y, E))/2)


def energies(ejm, sg, g0, om, amps, Rs):
    """E(<R), F(R) at the radii Rs (edges include them)"""
    X = max(Rs)
    e1 = np.linspace(0, A, 33)
    e2 = np.linspace(A, X, int(round((X - A)/0.125)) + 1)
    edges = np.concatenate([e1, e2[1:]])
    d = PL.integrate(ejm, sg, g0, om, amps, edges)
    out = {}
    for R in Rs:
        k = int(np.argmin(np.abs(edges - R)))
        assert abs(edges[k] - R) < 1e-12
        out[R] = (float(d['E'][k]), float(d['F'][k]), {kk: float(v[k]) for kk, v in d['parts'].items()})
    return out


def run_case(ejm, sg, g0, mut):
    om0 = PL.uncoupled(sg)
    ws = PL.root(sg, g0, om0)
    eta = ws.imag
    sig = ws.real
    res = dict(sg=sg, g0=g0, omega=[sig, eta], eta=eta)
    Rs = (A/2, A, A + 3.0, A + 40.0)
    # the growing mode, as a member of the family
    am_s, sv_s = family(sg, g0, ws)
    am_0, sv_0 = family(sg, g0, sig + 0j)
    en_s = energies(Scaled(ejm, fj=1.01) if mut == 'fluxJ' else ejm, sg, g0, ws, am_s, Rs)
    en_0 = energies(ejm, sg, g0, sig + 0j, am_0, Rs)
    # T0: closed-form exterior energies against the Gauss integral on [a, a + 40]
    c_a, d_a, _ = ext_amp(sg, g0, ws, am_s, A)
    c_b, d_b, _ = ext_amp(sg, g0, ws, am_s, A + 40)
    cf_phi = E_cl(sg, ws, c_a) - E_cl(sg, ws, c_b)
    cf_chi = E_open(ws, d_a) - E_open(ws, d_b) if eta > 0 else None
    ejs = Scaled(ejm, fe=1.01) if mut == 'stripE' else ejm
    g_phi = strip(ejs, sg, g0, ws, am_s, A, A + 40, 'phi')
    g_chi = strip(ejs, sg, g0, ws, am_s, A, A + 40, 'chi')
    if cf_chi is None:      # decaying mode: the strip formula with Im w < 0 is still the finite integral
        cf_chi = float(abs(ws)**2*(abs(d_a)**2 - abs(d_b)**2)/(4*eta))
    res['T0'] = max(abs(cf_phi/g_phi - 1), abs(cf_chi/g_chi - 1))
    # T1: balance at the mode
    res['T1'] = max(abs(2*eta*E + F)/max(abs(2*eta*E), abs(F)) for E, F, _ in en_s.values())
    # T2: total energy and signs
    Ein, Fin, parts = en_s[A]
    Ecl_a = E_cl(sg, ws, c_a)
    Eop_a = E_open(ws, d_a) if eta > 0 else float('nan')
    res.update(E_in=Ein, E_cl=Ecl_a, E_open=Eop_a, E_tot_rel=abs(Ein + Ecl_a + Eop_a)/abs(Ein),
               parts_in=parts, signs={str(R): [en_s[R][0], en_s[R][1]] for R in (A, A + 3.0, A + 40.0)})
    res['T2'] = bool(eta > 0 and res['E_tot_rel'] <= 1e-8 and Eop_a > 0 and
                     all(en_s[R][0] < 0 and en_s[R][1] > 0 for R in (A, A + 3.0, A + 40.0)))
    # T3: mirror zero, mode condition, unitarity
    w_m = -np.conj(ws) if mut == 'mirror' else np.conj(ws)
    am_m, _ = family(sg, g0, w_m)
    res['T3_mirror'] = float(abs(am_m[3])/abs(am_0[3]))
    res['T3_mode'] = float(abs(am_s[4])/abs(am_0[4]))
    res['T3_unit'] = float(abs(abs(am_0[3])/abs(am_0[4]) - 1))
    # T4: exact rate formulas and the factor decomposition at R = a and a + 3
    Lout = 0.5*abs(am_0[3])**2*sig**2           # (1/2) j_H of the outgoing chi wave at the real frequency
    res['L_out'] = Lout
    qb = abs(am_s[3])**2/(4*abs(am_0[3])**2)    # |b(s_*)/b(s0)|^2, b = W_out / (s - s_m)
    res['q_b'] = qb
    t4 = []
    for R in (A, A + 3.0):
        c_s, d_s, _ = ext_amp(sg, g0, ws, am_s, R)
        c_0, d_0, _ = ext_amp(sg, g0, sig + 0j, am_0, R)
        F_open = 0.5*abs(d_s)**2*abs(ws)**2     # (1/2) j_H of the outgoing chi component of the mode at R
        ecl_s = 0.0 if mut == 'noclosed' else E_cl(sg, ws, c_s)
        ecl_0 = 0.0 if mut == 'noclosed' else E_cl(sg, sig + 0j, c_0)
        Es = en_s[R][0] + ecl_s
        E0 = en_0[R][0] + ecl_0
        qX = abs(ws)**2*np.exp(-2*eta*(R - A))/sig**2        # j_H(X_out(s_*))(R) / phi_out(s0), X_out = unit outgoing chi
        qE = abs(E0)/(-Es) if Es < 0 else float('nan')
        rate1 = F_open/(2*abs(Es))
        rate2 = 4*Lout/(2*abs(E0))*qb*qX*qE
        t4.append(dict(R=R, rate_open=rate1/eta - 1, rate_factored=rate2/eta - 1, q_X=qX, q_E=qE, E_res=en_0[R][0], E_cl_res=ecl_0))
    res['T4'] = t4
    # T5: errors of the golden-rule estimates
    E3, F3, _ = en_0[A + 3.0]
    c3, _, _ = ext_amp(sg, g0, sig + 0j, am_0, A + 3.0)
    tail = E_cl(sg, sig + 0j, c3)
    res['tau'] = abs(tail)/abs(E3)
    res['err557'] = 4*Lout/(2*abs(E3))/eta - 1
    res['err_corr'] = 4*Lout/(2*abs(E3 + tail))/eta - 1
    res['E_res_parts'] = en_0[A + 3.0][2]
    return res


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    cache = os.path.expanduser(arg.get('cache', '/tmp'))
    pk = os.path.join(cache, 'energy569_toy_current.pkl')
    sym_ok = PL.derive(None, pk)
    ejm = EL.EJ(pk)
    sg = -1 if mut == 'kinsign' else +1
    rs = [run_case(ejm, sg, g0, mut) for g0 in G0S]
    ok = bool(sym_ok)
    print('toy a = %g, V1 = %g, sg = %+d (phi energy sign -sg); symbolic current of energy557_plant: %s' % (A, V1, sg, 'PASS' if sym_ok else 'FAIL'))
    print('%-6s %-14s %-11s | %-7s %-7s | %-11s %-11s %-11s %-8s | %-8s %-8s %-8s' % (
        'g0', 'Re w', 'Re s', 'T0', 'T1', 'E(<a)', 'E_cl(>a)', 'E_open(>a)', 'tot/|E|', 'T3 mirr', 'T3 mode', 'T3 unit'))
    for r in rs:
        print('%-6.4f %-14.10f %+.4e | %.1e %.1e | %+.4e %+.4e %+.4e %.1e | %.1e  %.1e  %.1e' % (
            r['g0'], r['omega'][0], r['eta'], r['T0'], r['T1'], r['E_in'], r['E_cl'], r['E_open'], r['E_tot_rel'],
            r['T3_mirror'], r['T3_mode'], r['T3_unit']))
    print('E(<a) by field (phi, chi, cross):  ' + ';  '.join('g0 %.4f: %+.3e %+.3e %+.3e' % (
        r['g0'], r['parts_in']['phi'], r['parts_in']['chi'], r['parts_in']['cross']) for r in rs))
    print('%-6s | %-26s | %-10s %-10s %-10s %-10s | %-10s %-10s %-10s' % ('g0', 'T4 exact (R=a; R=a+3)', 'q_b - 1', 'q_X - 1',
                                                                         'q_E - 1', 'Q - 1', 'err557', 'tau', 'err_corr'))
    for r in rs:
        t = r['T4']
        print('%-6.4f | %+.1e %+.1e; %+.1e %+.1e | %+.3e %+.3e %+.3e %+.3e | %+.3e %+.3e %+.3e' % (
            r['g0'], t[0]['rate_open'], t[0]['rate_factored'], t[1]['rate_open'], t[1]['rate_factored'],
            r['q_b'] - 1, t[0]['q_X'] - 1, t[0]['q_E'] - 1, r['q_b']*t[0]['q_X']*t[0]['q_E'] - 1, r['err557'], r['tau'],
            r['err_corr']))
    t0 = all(r['T0'] <= 1e-10 for r in rs)
    t1 = all(r['T1'] <= 1e-8 for r in rs)
    t2 = all(r['T2'] for r in rs)
    t3 = all(r['T3_mirror'] <= 1e-8 and r['T3_mode'] <= 1e-8 and r['T3_unit'] <= 1e-10 for r in rs)
    t4 = all(abs(x['rate_open']) <= 1e-8 and abs(x['rate_factored']) <= 1e-8 for r in rs for x in r['T4'])
    by = {r['g0']: r for r in rs}
    Q = lambda r: r['q_b']*r['T4'][0]['q_X']*r['T4'][0]['q_E']
    t5a = abs(Q(by[0.025]) - 1) <= abs(Q(by[0.1]) - 1)/8
    t5b = abs(by[0.025]['err_corr']) <= abs(by[0.1]['err_corr'])/8
    t5c = all(abs((1 + r['err557']) - (1 + r['err_corr'])*(1 + r['tau'])) <= 1e-12 for r in rs) and \
        by[0.025]['tau'] > abs(by[0.025]['err_corr'])
    for name, v in (('T0 closed-form exterior energies', t0), ('T1 balance 2 Re s E + F = 0', t1),
                    ('T2 zero total energy, E(<R) < 0 where F(R) > 0, positive energy in the chi train', t2),
                    ('T3 mirror zero of W_out, mode, unitarity', t3), ('T4 exact rate and its factorization', t4),
                    ('T5a Q(a) - 1 is O(Re s)', t5a), ('T5b tail-corrected golden rule error is O(Re s)', t5b),
                    ('T5c 557 error = corrected x (1 + tau), tau the larger part at g0 0.025', t5c)):
        print('%-90s %s' % (name, 'PASS' if v else 'FAIL'))
        ok &= v
    if 'out' in arg:
        json.dump(dict(mutate=mut, cases=rs, ok=bool(ok)), open(arg['out'], 'w'), indent=1, default=float)
    print('RESULT %s mutation=%s' % ('PASS' if ok else 'FAIL', mut))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
