"""
#570: an independent planted-truth check of the two energy theorems of #569, written before reading energy569.md.

Model (closed form, no shared code with energy569_*.py): a negative-energy oscillator x coupled at r = 0 to a massless string
phi(t, r) on r > 0,
    S = int dt [ -x_t^2/2 + w0^2 x^2/2 - g x phi(t,0) ] + int dt int_0^inf dr (phi_t^2 - phi_r^2)/2 .
Equations: x_tt + w0^2 x = g phi(0), phi_r(0) = g x, phi_tt = phi_rr.  A mode e^{st}: phi = a e^{s(t+r)} + b e^{s(t-r)},
x = s (a - b)/g, (s^2 + w0^2) x = g (a + b).  Noether pair (time translation):
    e = e_x(t) delta(r) + (phi_t^2 + phi_r^2)/2,   e_x = -x_t^2/2 - w0^2 x^2/2 + g x phi(0);   j = -phi_t phi_r;
    d_t E(<R) = -j(R)  (verified by hand: d_t e_x = g x phi_t(0), d_t int_0^R = [phi_r phi_t]_0^R).
Exact facts (planted truth, by hand): outgoing-only mode (a = 0): s^3 + w0^2 s + g^2 = 0, Re s = g^2/(2 w0^2) + O(g^4);
zero of b (outgoing amplitude at fixed a): s^3 + w0^2 s - g^2 = 0, whose roots are minus the roots of the first.

Checks and pass criteria, fixed before the first run (w0 = 1):
 C1 (Theorem B, pole-zero): every root of the growing-mode cubic z has -conj(z) as a root of the b-zero cubic, to 1e-12.
 C2 (Theorem A, balance): for the growing root s0 and R in {0, 0.3, 1, 5, 20}: |2 Re s E_H(<R) + F_H(R)| <= 1e-12 (E_H, F_H the
    non-oscillating parts, 1/2 Re of the Hermitian forms), E_H(<R) < 0 exactly where F_H(R) > 0, and the total
    E_H(<inf) = e_x + int_0^inf e dr is zero to 1e-10 relative to |e_x|.
 C3 (factor 4, rate): L_e(growing) / L_out(real axis, same x) = 4 [1 + O(g^2)] within 3 g^2, and
    err(g) = |Re s - 4 L_out/(2|E_res|)| / Re s <= 3 g^2 with err(g/2)/err(g) in [0.2, 0.3] over g = 0.1, 0.05, 0.025, 0.0125
    (E_res = e_x of the real-axis solution at s = i w0, normalized to the growing mode's x; the string energy is left out).
    REVISED after the first run (the first run is kept in review_energy569.md): the window [0.2, 0.3] assumed err ~ g^2.  The
    model gives err ~ g^4 (ratio 1/16): at s = i w0 the real-axis solution has a = -b, so phi(0) = 0 and the interaction term
    drops out of e_x, leaving only the O(eta^2) shift of the frequency.  The claim is the bound O(Re s), so the window is now
    [0.03, 0.3] (at least the O(g^2) rate, not slower than O(g^4)).  err <= 3 g^2 is unchanged.
 C5 (coefficient of the O(Re s) error, derived by hand before running: the real-axis standing wave stores energy w0^2 |b|^2 R in
    the string out to R and the cavity holds -2 w0^4 |b|^2/g^2, so E_res(<R) = e_x (1 - eta R) and err(R) = eta R (1 + O(eta))):
    with E_res(<R) = e_x + string energy to R, at g = 0.025, 0.0125 and R = 2, 5: err(R)/(eta R) in [0.9, 1.1].
 C4 (control, sign): the positive-energy twin (kinetic term +x_t^2/2) damps, Re s < 0, with E_H(<R) > 0 where F_H(R) > 0.
Mutations (each must exit 1): mirror (zero looked for at +conj(z)), dropint (the g x phi(0) term left out of e_x),
 noBW (rate formula with L_out in place of 4 L_out), kinsign (the oscillator kinetic energy sign flipped in e_x only),
 nostr (C5 without the string energy out to R).
Probe mode (--probe): none of the listed mutations of energy569_toy.py exercises T0 and T1, and none of energy569_identity.py
exercises C2 (T2 to T5, C1, C3 to C5 are exercised).  --probe imports those functions and breaks one input of each, without
editing either file: (P1) the toy's E matrix scaled by 1.01 must make T0 > 1e-10 and T1 > 1e-8; (P2) the star's lowest
r-power of each entry of E and J lowered by 6 (the fields less regular at the centre) must make C2 return False.  Exit 0 when
all three fire, 1 when one stays silent.
Usage: python review_energy569_check.py [--mutate=NAME] [--probe].  Exit 0 when every check passes, 1 when one fails.
"""
import sys

import numpy as np

W0 = 1.0
MUTS = (None, 'mirror', 'dropint', 'noBW', 'kinsign', 'nostr')


def roots(g, sgn):
    r = np.roots([1, 0, W0**2, sgn*g**2])
    return r


def growing_root(g, sig=+1):
    # sig = +1: negative-energy oscillator (cubic s^3 + w0^2 s + g^2); returns the root near +i w0
    z = np.roots([1, 0, W0**2, sig*g**2])
    return z[np.argmin(abs(z - 1j*W0))]


def mode(s, g, a, b):
    X = s*(a - b)/g
    return X, a + b


def e_x_H(s, X, P0, g, mut, sig=+1):
    kin = -sig*0.5*abs(s*X)**2
    if mut == 'kinsign':
        kin = -kin
    pot = -0.5*W0**2*abs(X)**2*sig
    inter = 0.0 if mut == 'dropint' else g*np.real(X*np.conj(P0))
    return 0.5*(kin + pot + inter)


def e_str_H(s, a, b, R):
    # (1/2)(1/2)(|s Phi|^2 + |Phi'|^2) integrated 0..R, Phi = a e^{sr} + b e^{-sr}, by Gauss-Legendre
    if R == 0:
        return 0.0
    x, w = np.polynomial.legendre.leggauss(200)
    r = 0.5*R*(x + 1)
    Ph = a*np.exp(s*r) + b*np.exp(-s*r)
    dPh = s*(a*np.exp(s*r) - b*np.exp(-s*r))
    return np.sum(w*0.25*(abs(s*Ph)**2 + abs(dPh)**2))*0.5*R


def flux_H(s, a, b, R):
    Ph = a*np.exp(s*R) + b*np.exp(-s*R)
    dPh = s*(a*np.exp(s*R) - b*np.exp(-s*R))
    return -0.5*np.real(s*Ph*np.conj(dPh))


def check(mut):
    fails = []
    out = []

    def rec(name, ok, msg):
        out.append('%-4s %s  %s' % (name, 'ok  ' if ok else 'FAIL', msg))
        if not ok:
            fails.append(name)

    # C1
    for g in (0.1, 0.4, 1.3):
        zp = roots(g, +1)
        zm = roots(g, -1)
        worst = 0
        for z in zp:
            tgt = np.conj(z) if mut == 'mirror' else -np.conj(z)
            worst = max(worst, min(abs(zm - tgt)))
        rec('C1', worst <= 1e-12, 'g=%g  max distance of -conj(pole) from a zero of b: %.2e' % (g, worst))
    # C2
    g = 0.2
    s0 = growing_root(g)
    a, b = 0.0, 1.0 + 0j
    # the outgoing-only root satisfies (s^2+w0^2) x = g b with x = -s b / g
    X, P0 = mode(s0, g, a, b)
    eta = s0.real
    ex = e_x_H(s0, X, P0, g, mut)
    for R in (0, 0.3, 1, 5, 20):
        E = ex + e_str_H(s0, a, b, R)
        F = flux_H(s0, a, b, R)
        res = abs(2*eta*E + F)
        rec('C2', res <= 1e-12 and (E < 0) == (F > 0), 'R=%g  E=%+.3e F=%+.3e residual %.1e' % (R, E, F, res))
    tail = 0.25*2*abs(s0)**2*abs(b)**2/(2*eta)
    Etot = ex + tail
    rec('C2', abs(Etot) <= 1e-10*abs(ex), 'total E_H = %.2e (e_x = %.3e)' % (Etot, ex))
    # C3
    errs = []
    for g in (0.1, 0.05, 0.025, 0.0125):
        s0 = growing_root(g)
        X, P0 = mode(s0, g, 0.0, 1.0 + 0j)
        Lg = 0.5*abs(s0)**2*abs(1.0)**2
        # real-axis solution at s = i w0 with the same x: a = -b, x = s(a-b)/g = -2 s b/g
        s = 1j*W0
        b_r = -X*g/(2*s)
        a_r = -b_r
        Xr, P0r = mode(s, g, a_r, b_r)
        Lr = 0.5*abs(s)**2*abs(b_r)**2
        Eres = e_x_H(s, Xr, P0r, g, mut)
        fac = 1.0 if mut == 'noBW' else 4.0
        pred = fac*Lr/(2*abs(Eres))
        err = abs(s0.real - pred)/s0.real
        errs.append(err)
        rec('C3', abs(Lg/Lr - 4) <= 3*g**2 and err <= 3*g**2,
            'g=%g  Re s=%.6e  pred=%.6e  err=%.3e  L_e/L_out=%.6f' % (g, s0.real, pred, err, Lg/Lr))
    for i in range(3):
        q = errs[i + 1]/errs[i]
        rec('C3', 0.03 <= q <= 0.3, 'error ratio on halving g: %.3f' % q)
    # C5
    for g in (0.025, 0.0125):
        s0 = growing_root(g)
        X, P0 = mode(s0, g, 0.0, 1.0 + 0j)
        s = 1j*W0
        b_r = -X*g/(2*s)
        a_r = -b_r
        Xr, P0r = mode(s, g, a_r, b_r)
        Lr = 0.5*abs(s)**2*abs(b_r)**2
        for R in (2.0, 5.0):
            Er = e_x_H(s, Xr, P0r, g, mut) + (0.0 if mut == 'nostr' else e_str_H(s, a_r, b_r, R))
            err = (4*Lr/(2*abs(Er)) - s0.real)/s0.real
            rec('C5', 0.9 <= err/(s0.real*R) <= 1.1, 'g=%g R=%g  err=%.3e  err/(eta R)=%.4f' % (g, R, err, err/(s0.real*R)))
    # C4
    g = 0.2
    z = np.roots([1, 0, W0**2, -g**2])  # positive-energy twin: s^3 + w0^2 s - g^2 = 0 near i w0
    s1 = z[np.argmin(abs(z - 1j*W0))]
    X, P0 = mode(s1, g, 0.0, 1.0 + 0j)
    # twin: L_x = +x_t^2/2 - w0^2 x^2/2 - g x phi(0), so x_tt + w0^2 x = -g phi(0), outgoing x -> s^3 + w0^2 s - g^2 = 0
    # e_x(twin) = +x_t^2/2 + w0^2 x^2/2 + g x phi(0)
    ex1 = 0.5*(0.5*abs(s1*X)**2 + 0.5*W0**2*abs(X)**2 + g*np.real(X*np.conj(P0)))
    rec('C4', s1.real < 0, 'twin Re s = %.3e' % s1.real)
    E1 = ex1 + e_str_H(s1, 0.0, 1.0 + 0j, 0)
    F1 = flux_H(s1, 0.0, 1.0 + 0j, 0)
    rec('C4', (E1 > 0) and (F1 > 0) and abs(2*s1.real*E1 + F1) <= 1e-12,
        'twin E=%+.3e F=%+.3e residual %.1e' % (E1, F1, abs(2*s1.real*E1 + F1)))
    print('\n'.join(out))
    return fails


def probe():
    import os
    import contextlib
    import io
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    import energy557_lib as EL
    import energy557_plant as PL
    import energy569_toy as TOY
    import energy569_identity as ID
    fired = []
    pk = '/tmp/energy569_toy_current.pkl'
    PL.derive(None, pk)
    ejm = EL.EJ(pk)
    base = TOY.run_case(ejm, +1, 0.1, None)
    print('P0 nominal toy g0=0.1: T0 %.1e T1 %.1e (bars 1e-10, 1e-8)' % (base['T0'], base['T1']))
    orig = ejm.mats

    def scaled(**kw):
        E, J = orig(**kw)
        return E*1.01, J
    ejm.mats = scaled
    bad = TOY.run_case(ejm, +1, 0.1, None)
    ejm.mats = orig
    print('P1 E scaled by 1.01: T0 %.1e T1 %.1e' % (bad['T0'], bad['T1']))
    fired.append(('P1 T0', base['T0'] <= 1e-10 and bad['T0'] > 1e-10))
    fired.append(('P1 T1', base['T1'] <= 1e-8 and bad['T1'] > 1e-8))
    rp = '/tmp/energy569_rows.pkl'
    sysm, rows, bg, syms = ID.star_system(rp)
    with contextlib.redirect_stdout(io.StringIO()):
        _, _, E, J = ID.check_c1('star', sysm, rows, bg, None)
        ok0 = ID.check_c2(E, J, syms)
        o0 = ID.order0
        ID.order0 = lambda z, r, sub: None if o0(z, r, sub) is None else o0(z, r, sub) - 6
        ok1 = ID.check_c2(E, J, syms)
        ID.order0 = o0
    print('P2 C2 nominal %s, orders lowered by 6: %s' % (ok0, ok1))
    fired.append(('P2 C2', bool(ok0) and not ok1))
    for k, v in fired:
        print('%-6s %s' % (k, 'fires' if v else 'SILENT'))
    return 0 if all(v for _, v in fired) else 1


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    if '--probe' in argv:
        return probe()
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    fails = check(mut)
    ok = not fails
    print('RESULT %s mutation=%s failed=%s' % ('PASS' if ok else 'FAIL', mut, sorted(set(fails))))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
