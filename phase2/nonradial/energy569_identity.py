"""
#569: symbolic checks behind energy569.md, on the Noether pair (e, j) of energy557_current.py for the polar perturbation of the
phantom star (rows of energy557_linearize.py) and for the planted toy of energy557_plant.py.

Notation of energy557_current.py: e = x^T E x, j = x^T J x, x = (u, u_t, u_r), and the rows (P u)_I = sum c[I,J,m,n] d_t^m d_r^n u_J.
For an amplitude a(r) and a symbol p write x_a = (a, p a, a') and P(p) a = sum c[I,J,m,n] p^m a_J^(n).

C1  Sesquilinear mode identity: for independent amplitudes a, b (independent jets a, a', a'', b, b', b'') and independent
    symbols p, q,
        (p + q) x_a^T E x_b + D_r(x_a^T J x_b) + 1/2 [ p a.P(q) b + q b.P(p) a ] = 0,
    D_r acting on the coefficients through the background equations (energy557_current.polar_system).  With a = conj(u1),
    p = conj(s1), b = u2, q = s2 it is the identity for two modes u1 e^{s1 t}, u2 e^{s2 t}.  Checked on the coefficient
    matrix of every product a^(i) b^(k), i, k <= 2, by sympy.cancel.
C2  Centre of the star: on a regular background (a = a0 + a2 r^2, b = 1 + b2 r^2, P0 = f0 + f2 r^2, P1 = 2 f2 r, generic
    constants, so the orders are lower bounds) the lowest power of r in each entry of J and E.  With u = O(r^2), u_r = O(r)
    (the regular solution at l >= 2, an assumed fact) j = O(r^m) with m > 0 and e = O(r^k) with k > -1 are required.
C3  Vacuum exterior (P0 = P1 = 0): the metric-scalar entries of E and J vanish, and the scalar block of E is eps/2 times
    (b r^2/a)(F_t^2 + G_t^2) + (a r^2/b)(F_r^2 + G_r^2) + (b/a)(LL a^2 + (a^2 - w^2) r^2)(F^2 + G^2): negative definite for eps < 0
    and a > w.  Toy, x > a (g = 0): the phi-chi entries vanish and the phi block is -sg times a positive form.
C4  Algebra of the rate formula (energy569.md, theorem B): with W_in = A(s)(s - s_*), W_out = B(s)(s - s_m), s_* = eta + i sig,
    s0 = i sig and the mirror zero s_m = -conj(s_*): |W_out(s_*)|^2 / |W_out(s0)|^2 = 4 |B(s_*)|^2 / |B(s0)|^2, S(s0) = -B(s0)/A(s0),
    and the exact rate eta = F_open / (2 |E(<R) + E_cl(>R)|) from 2 eta E(<R) + F(R) = 0 and F = F_open + 2 eta E_cl(>R).
C5  Time reversal of the star's rows: t -> -t with H1 -> -H1 and G -> -G maps P to itself, i.e.
    c[I,J,m,n] (-1)^m sgn_I sgn_J = c[I,J,m,n] for every coefficient (sgn = -1 on H1 and G).  Then u(t) -> T u(-t) maps a mode at
    s to one at -s, and with complex conjugation a mode at s to one at -conj(s).  Toy: t -> -t alone (no first time derivatives).
C6  Hypothesis Ha of energy569.md (a > w outside the star) on the two snapshots of #557 (negative-mass-raw I560-rpi5,
    sha256 checked): exterior mass M < 0, omega < 1, A at the snapshot radius R equal to 1 - 2 M / R (relative 1e-12, so the
    analytic exterior A = 1 - 2 M / r > 1 continues it), and a = e^{nu/2} > 1 at every snapshot node with r >= r_edge (the
    star's edge as in realaxis554_star.Star).  Then a > 1 > omega there.  The minimum of a over all nodes is printed too.
    Without the snapshots (--snap=DIR, default the raw repository's folder) C6 is reported as not run.
Mutations (each must exit 1):
  kinE    flips the sign of the u_t-u_t block of E (the kinetic part of the energy): C1 fails.
  dropNr  drops the N^r part of j: C1 fails.
  twoq    replaces p + q by 2 q (the factor of e^{2st} in place of e^{(conj s1 + s2)t}): C1 fails.
  epsign  replaces eps by -eps in the C3 sign check (a canonical scalar): the stated negative sign fails.
  mirror  puts the zero of W_out at conj(s_*) instead of -conj(s_*): the factor 4 of C4 fails.
  noGflip leaves G unflipped in C5: the time-reversal check fails.
  lowreg  takes u = O(r^-1), u_r = O(r^-2) in C2 (fields less regular at the centre by three powers): C2 fails.
  massflip  replaces A by 2 - A on the snapshot nodes and M by -M in C6 (the exterior of a positive mass): C6 fails.
  wone    replaces omega by 1.01 in C6 (a frequency above the scalar mass): C6 fails.
(lowreg, massflip and wone were added by #576, from #570's review, G3 and G4.)
Usage:  python energy569_identity.py [--mutate=NAME] [--rows=FILE] [--cache=DIR] [--only=toy] [--snap=DIR]
Exit 0 when every check passes, 1 when one fails.
"""
import os
import pickle
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy557_current as EC

T0 = time.time()
MUTS = (None, 'kinE', 'dropNr', 'twoq', 'epsign', 'mirror', 'noGflip', 'lowreg', 'massflip', 'wone')


def tidy(z):
    return sp.cancel(sp.together(z))


def toy_system():
    t, x = sp.symbols('t x', real=True)
    sg, V, g, Vp, gp = sp.symbols('sg V g Vp gp', real=True)
    phi, chi = sp.Function('phi')(t, x), sp.Function('chi')(t, x)
    rows = [sg*(sp.diff(phi, t, 2) - sp.diff(phi, x, 2) + V*phi) - g*chi,
            -sp.diff(chi, t, 2) + sp.diff(chi, x, 2) - g*phi]

    def Dr(c):
        return sp.diff(c, x) + sp.diff(c, V)*Vp + sp.diff(c, g)*gp

    sysm = EC.System(('phi', 'chi'), Dr, t, x)
    return sysm, rows, {}, dict(x=x, sg=sg, V=V, g=g)


def star_system(rows_path):
    sysm, bg, syms = EC.polar_system()
    rows = pickle.load(open(rows_path, 'rb'))['el']
    return sysm, rows, bg, syms


def blocks(sysm, c, E, J, mut):
    """the 3 x 3 grid of n x n coefficient matrices of a^(i) b^(k) in the C1 expression"""
    n, Dr = sysm.NI, sysm.Dr
    p, q = sp.symbols('p q')
    I, Z = sp.eye(n), sp.zeros(n)

    def T(z):
        return sp.Matrix(sp.BlockMatrix([[I, Z], [z*I, Z], [Z, I]]))

    E = E.copy()
    J = J.copy()
    if mut == 'kinE':
        for i in range(n, 2*n):
            for j in range(n, 2*n):
                E[i, j] = -E[i, j]
    if mut == 'dropNr':
        # j = -u_t M^tr u_t - u_r M^rr u_t + 1/2 u N^r u_t: the u-u_t block of J is the N^r part
        for i in range(n):
            for j in range(n, 2*n):
                J[i, j] = 0
                J[j, i] = 0
    Et = T(p).T*E*T(q)
    Jt = T(p).T*J*T(q)
    blk = lambda M, i, k: M[i*n:(i + 1)*n, k*n:(k + 1)*n]
    DJt = Jt.applyfunc(Dr)
    Ck = lambda z, k: sp.Matrix(n, n, lambda I_, J_: sum(c.get((I_, J_, m, k), 0)*z**m for m in range(3)))
    G = {(i, k): sp.zeros(n) for i in range(3) for k in range(3)}
    fac = 2*q if mut == 'twoq' else p + q
    for i in range(2):
        for k in range(2):
            G[(i, k)] += fac*blk(Et, i, k) + blk(DJt, i, k)
            G[(i + 1, k)] += blk(Jt, i, k)
            G[(i, k + 1)] += blk(Jt, i, k)
    for k in range(3):
        G[(0, k)] += p*Ck(q, k)/2
        G[(k, 0)] += q*Ck(p, k).T/2
    return G


def check_c1(label, sysm, rows, bg, mut):
    c = sysm.coefficients(rows, bg)
    bad = sysm.selfadjoint(c)
    M, Nt, Nr, C = sysm.lagrangian(c)
    e, j = sysm.current(M, Nt, Nr, C)
    noeth = sysm.noether_defect(c, e, j)
    E, _ = sysm.quad_matrix(e)
    J, _ = sysm.quad_matrix(j)
    print('[%s] 557 checks reproduced: P = P^+ %s, Noether identity %s  %.0fs' % (
        label, 'YES' if not bad else 'NO', 'YES' if not noeth else 'NO', time.time() - T0), flush=True)
    G = blocks(sysm, c, E, J, mut)
    nz = 0
    first = None
    for key in sorted(G):
        for z in G[key]:
            zz = tidy(sp.expand(z))
            if zz != 0:
                nz += 1
                first = first or (key, str(zz)[:100])
    ok = (not bad) and (not noeth) and nz == 0
    print('[%s] C1 sesquilinear mode identity on all 9 blocks: %s  (%d nonzero entries)%s  %.0fs' % (
        label, 'YES' if nz == 0 else 'NO', nz, '' if first is None else '  first %s' % (first,), time.time() - T0), flush=True)
    return ok, c, E, J


def order0(z, r, sub):
    """lowest power of r of a rational function after the substitution (None for zero)"""
    z = tidy(sp.sympify(z).xreplace(sub))
    if z == 0:
        return None
    num, den = sp.fraction(z)
    lo = lambda w: min(m[0] for m in sp.Poly(sp.expand(w), r).monoms())
    return lo(num) - lo(den)


def check_c2(E, J, syms, mut=None):
    r = syms['r']
    a0, a2, b2, f0, f2 = sp.symbols('a0 a2 b2 f0 f2', positive=True)
    sub = {syms['a']: a0 + a2*r**2, syms['b']: 1 + b2*r**2, syms['P0']: f0 + f2*r**2, syms['P1']: 2*f2*r}
    nx = E.shape[0]
    n = nx // 3
    ordx = [2]*(2*n) + [1]*n          # u, u_t = s u: O(r^2);  u_r: O(r)
    if mut == 'lowreg':
        ordx = [-1]*(2*n) + [-2]*n
    res = {}
    for nm, M in (('J', J), ('E', E)):
        tot = None
        for i in range(nx):
            for k in range(i, nx):
                o = order0(M[i, k], r, sub)
                if o is not None:
                    m = o + ordx[i] + ordx[k]
                    tot = m if tot is None else min(tot, m)
        res[nm] = tot
    ok = res['J'] is not None and res['J'] > 0 and res['E'] is not None and res['E'] > -1
    pw = lambda k: 'r' if k == 1 else 'r^%d' % k
    print('C2 centre: j = O(r^%s) (need > 0), e = O(r^%s) (need > -1) for u = O(%s), u_r = O(%s): %s  %.0fs' % (
        res['J'], res['E'], pw(ordx[0]), pw(ordx[-1]), 'YES' if ok else 'NO', time.time() - T0), flush=True)
    return ok


def check_c3_star(E, J, syms, mut):
    vac = {syms['P0']: 0, syms['P1']: 0}
    n = 6
    met = [i for i in range(3*n) if i % n < 4]
    sca = [i for i in range(3*n) if i % n >= 4]
    Ev, Jv = E.xreplace(vac).applyfunc(tidy), J.xreplace(vac).applyfunc(tidy)
    cross = sum(1 for M in (Ev, Jv) for i in met for k in sca if M[i, k] != 0)
    a, b, r, w, eps, LL = (syms[k] for k in ('a', 'b', 'r', 'w', 'eps', 'LL'))
    if mut == 'epsign':
        Ev = Ev.xreplace({eps: -eps})
    F, G, Ft, Gt, Fr, Gr = 4, 5, 10, 11, 16, 17
    want = sp.zeros(3*n)
    for i, cf in ((F, b/a*(LL*a**2 + (a**2 - w**2)*r**2)), (G, b/a*(LL*a**2 + (a**2 - w**2)*r**2)),
                  (Ft, b*r**2/a), (Gt, b*r**2/a), (Fr, a*r**2/b), (Gr, a*r**2/b)):
        want[i, i] = eps*cf/2
    form_ok = all(tidy(Ev[i, k] - want[i, k]) == 0 for i in sca for k in sca)
    # the sign: at a sample point with eps = -1 (phantom), a > w, every diagonal entry must be negative
    pt = {a: sp.Rational(9, 10), b: sp.Rational(11, 10), r: 7, w: sp.Rational(1, 2), eps: -1, LL: 6}
    neg = all(Ev[i, i].xreplace(pt) < 0 for i in sca)
    ok = cross == 0 and form_ok and neg
    print('C3 vacuum: metric-scalar entries of E, J %d (need 0); scalar block of E = eps/2 (positive form) %s; '
          'negative at eps = -1, a > w: %s  -> %s' % (cross, 'YES' if form_ok else 'NO', 'YES' if neg else 'NO',
                                                       'YES' if ok else 'NO'), flush=True)
    return ok


def check_c3_toy(E, J, syms, mut):
    sg, V, g = syms['sg'], syms['V'], syms['g']
    out = {g: 0}
    Ev, Jv = E.xreplace(out), J.xreplace(out)
    phi = [0, 2, 4]
    chi = [1, 3, 5]
    cross = sum(1 for M in (Ev, Jv) for i in phi for k in chi if M[i, k] != 0)
    if mut == 'epsign':
        Ev = Ev.xreplace({sg: -sg})
    want = {0: -sg*V/2, 2: -sg/2, 4: -sg/2}
    form_ok = all(tidy(Ev[i, k] - (want[i] if i == k else 0)) == 0 for i in phi for k in phi)
    neg = all(Ev[i, i].xreplace({sg: 1, V: 2}) < 0 for i in phi)
    ok = cross == 0 and form_ok and neg
    print('[toy] C3 x > a: phi-chi entries %d (need 0); phi block = -sg/2 (phi^2 V + phi_t^2 + phi_x^2) %s; negative at sg = +1: %s'
          '  -> %s' % (cross, 'YES' if form_ok else 'NO', 'YES' if neg else 'NO', 'YES' if ok else 'NO'), flush=True)
    return ok


def check_c5(label, c, flip, mut):
    sgn = [-1 if (i in flip and not (mut == 'noGflip' and i == max(flip))) else 1 for i in range(max(k[0] for k in c) + 1)]
    bad = [k for k, v in c.items() if tidy(v*(-1)**k[2]*sgn[k[0]]*sgn[k[1]] - v) != 0]
    ok = not bad
    print('[%s] C5 time reversal (t -> -t, sign flip of fields %s): %s  (%d coefficients change)' % (
        label, flip, 'YES' if ok else 'NO', len(bad)), flush=True)
    return ok


def check_c6(snapdir, mut):
    import hashlib
    import numpy as np
    import ell2cand560_lib as L0
    import indep_polar501_bg as bgm
    paths = {k: os.path.join(snapdir, os.path.basename(v)) for k, v in L0.SNAP.items()}
    if not all(os.path.exists(p) for p in paths.values()):
        print('C6 NOT RUN: snapshots not found in %s (pass --snap=DIR)' % snapdir, flush=True)
        return None
    ok = True
    for star in ('1.10', '1.30'):
        sha = hashlib.sha256(open(paths[star], 'rb').read()).hexdigest() == L0.SHA[star]
        bg = bgm.SnapBG(paths[star])
        P = bg.par
        M, w, R = P['Mext'], P['w'], P['R']
        A = bg.arrays(bg.x)[0]
        if mut == 'massflip':
            A, M = 2 - A, -M
        if mut == 'wone':
            w = 1.01
        a = np.sqrt(A)
        rr = np.linspace(1.0, R, 4000)
        r_edge = float(rr[np.argmax(bg.arrays(rr)[2] < -0.4)])
        cont = abs(A[-1]/(1 - 2*M/R) - 1)
        out = bg.x >= r_edge
        amin = float(a[out].min())
        c = bool(sha and M < 0 and w < 1 and cont <= 1e-12 and amin > 1)
        print('C6 star %s: sha256 %s, M %+.6f (need < 0), omega %.6f (need < 1), A(R)/(1 - 2M/R) - 1 %.1e at R %.2f (bar 1e-12), '
              'min a over r >= r_edge %.2f: %.6f (need > 1), min a - omega there %.4f; min a over all nodes %.6f  -> %s' % (
                  star, 'ok' if sha else 'MISMATCH', M, w, cont, R, r_edge, amin, float((a[out] - w).min()), float(a.min()),
                  'YES' if c else 'NO'), flush=True)
        ok &= c
    return ok


def check_c4(mut):
    eta, sig = sp.symbols('eta sigma', positive=True)
    A, B = sp.Function('A'), sp.Function('B')
    s = sp.Symbol('s')
    ss = eta + sp.I*sig
    s0 = sp.I*sig
    sm = sp.conjugate(ss) if mut == 'mirror' else -sp.conjugate(ss)
    Win = A(s)*(s - ss)
    Wout = B(s)*(s - sm)
    ab2 = lambda z: sp.expand(z*sp.conjugate(z))
    num = ab2(Wout.subs(s, ss))
    den = ab2(Wout.subs(s, s0))
    want = 4*ab2(B(ss))/ab2(B(s0))
    f4 = sp.simplify(num/den - want) == 0
    S0 = sp.simplify(Wout.subs(s, s0)/Win.subs(s, s0) + B(s0)/A(s0)) == 0
    # exact rate: 2 eta E + F = 0, F = F_open + 2 eta Ecl  =>  eta = F_open / (-2 (E + Ecl))
    E_, Ecl, Fo = sp.symbols('E E_cl F_open')
    sol = sp.solve(sp.Eq(2*eta*E_ + Fo + 2*eta*Ecl, 0), eta)
    rate = len(sol) == 1 and sp.simplify(sol[0] - Fo/(-2*(E_ + Ecl))) == 0
    ok = f4 and S0 and rate
    print('C4 algebra: |W_out(s_*)/W_out(s0)|^2 = 4 |B(s_*)/B(s0)|^2 %s; S(s0) = -S_bg(s0) %s; eta = F_open/(-2(E + E_cl)) %s'
          '  -> %s' % ('YES' if f4 else 'NO', 'YES' if S0 else 'NO', 'YES' if rate else 'NO', 'YES' if ok else 'NO'), flush=True)
    return ok


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    ok = True
    sysm, rows, bg, syms = toy_system()
    o1, c, E, J = check_c1('toy', sysm, rows, bg, mut)
    ok &= o1
    ok &= check_c3_toy(E, J, syms, mut)
    ok &= check_c5('toy', c, (), None)
    if arg.get('only') != 'toy':
        rp = arg.get('rows')
        if not rp:
            cache = os.path.expanduser(arg.get('cache', '/tmp'))
            rp = os.path.join(cache, 'energy569_rows.pkl')
            if not os.path.exists(rp):
                import energy557_linearize as LZ
                LZ.main(rp)
        sysm, rows, bg, syms = star_system(rp)
        o1, c, E, J = check_c1('star', sysm, rows, bg, mut)
        ok &= o1
        ok &= check_c2(E, J, syms, mut)
        ok &= check_c3_star(E, J, syms, mut)
        ok &= check_c5('star', c, (1, 5), mut)
        import ell2cand560_lib as L0
        c6 = check_c6(os.path.expanduser(arg.get('snap', L0.SNAPDIR)), mut)
    else:
        c6 = None
    ok &= check_c4(mut)
    if c6 is not None:
        ok &= c6
    print('RESULT %s mutation=%s%s  %.0fs' % ('PASS' if ok else 'FAIL', mut, '' if c6 is not None else ' (C6 not run)',
                                             time.time() - T0), flush=True)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
