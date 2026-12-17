#!/usr/bin/env python3
"""Independent review of #364's parity induction (l >= 1 test fields), issue #586.

Written without reading or running parity_ell364.py or parity_test_field.py.

Equations (#35, #36), n = 1/eps, p = eps^(1/2) P, m = eps^(1/2) M, q = eps^(1/2) Q, S = P + M, D = P - M:
  E1  x c_x = G,  G = (n-1) c B            b = 1 + B = a^2
  E3  x(x-c) p_x = -x T p + G p - c p + (n/2) c (p+m) - (L/2) c b q
  E4  x(x+c) m_x = -x T m - G m + c m - (n/2) c (p+m) + (L/2) c b q
  x q_x = p + m,   T q + (p+m) = c (p-m)/x,   T = mu + omega d/dtheta,  L = l(l+n-1)

Usage: review_parity364.py [--check all|flat|ident|derive|series|constraint] [--ell 1] [--order 2]
                           [--mode reg|con|free] [--mutate NAME] [--quiet]
Exit 0 when every check passes, 1 when any fails (mutations and the free control must exit 1).
"""
import argparse
import sys
import sympy as sp

x, th, eps = sp.symbols('x theta epsilon', positive=True)
FAILS = []


def report(name, ok, detail=''):
    print(('PASS ' if ok else 'FAIL ') + name + (('  ' + detail) if detail else ''))
    if not ok:
        FAILS.append(name)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


# ---------------------------------------------------------------------------------------------
# R0: flat limit of E3, E4 and the constraint against the flat wave equation
# ---------------------------------------------------------------------------------------------
def check_flat(mut):
    n, mu, ell = sp.symbols('n mu ell')
    q = sp.Function('q')
    t_, r_ = sp.symbols('t r')
    s_ = sp.symbols('s', positive=True)           # s = T - t, x = r / s, tau = -ln s
    L = ell * (ell + n - 1)
    Lc = -L if mut == 'flatsign' else L
    # flat wave equation for psi = s^(-mu) q(r/s), with d_t = -d_s
    psi = s_ ** (-mu) * q(r_ / s_)
    wave = sp.diff(psi, s_, 2) - sp.diff(psi, r_, 2) - n / r_ * sp.diff(psi, r_) + L / r_ ** 2 * psi
    W = sp.simplify((wave * s_ ** (mu + 2)).subs(r_, x * s_))
    # E3, E4 with c = 1, B = 0 (G = 0): T acts as mu on e^(mu tau)
    qx = q(x)
    S = x * sp.diff(qx, x)
    D = x * (mu * qx + S)
    p, m = (S + D) / 2, (S - D) / 2
    E3 = x * (x - 1) * sp.diff(p, x) + x * mu * p + p - n / 2 * S + Lc / 2 * qx
    E4 = x * (x + 1) * sp.diff(m, x) + x * mu * m - m + n / 2 * S - Lc / 2 * qx
    # both must be a multiple of W: compare coefficients in q'', q', q
    d2, d1, d0 = sp.symbols('d2 d1 d0')
    def lin(e):
        e = sp.expand(e).subs(sp.Derivative(qx, (x, 3)), 0)
        e = e.subs(sp.Derivative(qx, (x, 2)), d2).subs(sp.Derivative(qx, x), d1).subs(qx, d0)
        return sp.Poly(sp.expand(e), d2, d1, d0)
    cw = lin(W).as_dict()
    ok = True
    ratios = []
    for E in (E3, E4):
        ce = lin(E).as_dict()
        keys = (2, 1, 0)
        rat = [sp.simplify(ce.get((1 if i == 0 else 0, 1 if i == 1 else 0, 1 if i == 2 else 0), 0) /
                           cw.get((1 if i == 0 else 0, 1 if i == 1 else 0, 1 if i == 2 else 0), 1))
               for i in range(3)]
        ratios.append(rat)
        ok = ok and (sp.simplify(rat[0] - rat[1]) == 0 and sp.simplify(rat[0] - rat[2]) == 0)
    report('R0 flat limit: E3, E4 are multiples of the flat wave equation (L = l(l+n-1))', ok,
           'ratios E3/W = %s, E4/W = %s' % (ratios[0][0], ratios[1][0]))


# ---------------------------------------------------------------------------------------------
# R1: the identity, and the centre exponents
# ---------------------------------------------------------------------------------------------
def check_ident(mut):
    ell, mm, n = sp.symbols('ell m n')
    Lm = ell * (ell + 1) if mut == 'coefL' else ell * (ell - 1)

    # s acts on x^m as multiplication by m
    lhs = mm ** 2 - mm - Lm
    rhs = (mm - ell) * (mm + ell - 1)
    report('R1 s^2 - s - l(l-1) = (s-l)(s+l-1) on x^m (symbolic l, m)', zero(lhs - rhs))
    j = sp.symbols('j')
    report('R1 (s-l) on x^(l+2j) gives 2j, zero at j = 0', zero(((ell + 2 * j) - ell) - 2 * j))
    # as an operator on a test function, not only on monomials
    f = sp.Function('f')
    ex = x * sp.diff(x * sp.diff(f(x), x), x) - x * sp.diff(f(x), x) - Lm * f(x)
    # (s-l)(s+l-1) f = (s-l)(s f + (l-1) f)
    sf = lambda g: x * sp.diff(g, x)
    comp = sf(sf(f(x)) + (ell - 1) * f(x)) - ell * (sf(f(x)) + (ell - 1) * f(x))
    report('R1 identity as operators on a generic f(x)', zero(ex - comp))
    # centre exponents: s^2 + (n-1) s - l(l+n-1) = (s-l)(s+l+n-1)
    report('R1 centre exponents l and -(l+n-1)',
           zero(mm ** 2 + (n - 1) * mm - ell * (ell + n - 1) - (mm - ell) * (mm + ell + n - 1)))


# ---------------------------------------------------------------------------------------------
# R2: the sum and the difference of E3, E4 (A) and (B), by order-by-order expansion
# ---------------------------------------------------------------------------------------------
def check_derive(mut):
    P, M, c, B, q = [sp.Function(nm)(x) for nm in 'P M c B q'.split()]
    Tp, Tm = sp.symbols('Tp Tm')           # T acting on p, m (opaque, linear)
    n, ell = sp.symbols('n ell')
    L = ell * (ell + n - 1)
    sgn = -1 if mut == 'signL' else 1
    G = (n - 1) * c * B
    b = 1 + B
    p, m = sp.Function('p')(x), sp.Function('m')(x)
    qq = sp.Function('qq')(x)
    E3 = x * (x - c) * sp.diff(p, x) - (-x * Tp + G * p - c * p + n / 2 * c * (p + m) - sgn * L / 2 * c * b * qq)
    E4 = x * (x + c) * sp.diff(m, x) - (-x * Tm - G * m + c * m - n / 2 * c * (p + m) + sgn * L / 2 * c * b * qq)
    S, D = p + m, p - m
    # (A): x c D_x - c D = x^2 S_x + x T S - G D     (T S = Tp + Tm)
    A = x * c * sp.diff(D, x) - c * D - (x ** 2 * sp.diff(S, x) + x * (Tp + Tm) - G * D)
    # (B): x^2 D_x - x c S_x + x T D = (n-1) c b S - L c b q
    Bq = x ** 2 * sp.diff(D, x) - x * c * sp.diff(S, x) + x * (Tp - Tm) - ((n - 1) * c * b * S - L * c * b * qq)
    ok1 = zero(E3 + E4 + A)
    ok2 = zero(E3 - E4 - Bq)
    report('R2 E3 + E4 = -(A residual) exactly (the l term drops out of the sum)', ok1)
    report('R2 E3 - E4 = (B residual) exactly, c b multiplying the l term', ok2)
    # eps form: (1-eps) S - Lam Q = eps N/(c b), Lam = eps L = l + eps l(l-1)
    eps_ = sp.symbols('e')
    Lam = sp.expand((eps_ * L).subs(n, 1 / eps_))
    report('R2 Lambda = l + eps l(l-1) exactly', zero(Lam - (ell + eps_ * ell * (ell - 1))))


# ---------------------------------------------------------------------------------------------
# Series machinery (written here): lists of sympy expressions, index = power of eps
# ---------------------------------------------------------------------------------------------
def smul(a, b, N):
    out = [0] * (N + 1)
    for i, ai in enumerate(a[:N + 1]):
        if ai == 0:
            continue
        for j, bj in enumerate(b[:N + 1 - i]):
            if bj != 0:
                out[i + j] += ai * bj
    return [sp.expand(o) for o in out]


def sinv(a, N):
    """inverse of a series with a[0] = 1"""
    assert sp.simplify(a[0] - 1) == 0
    out = [sp.Integer(1)] + [0] * N
    for k in range(1, N + 1):
        out[k] = sp.expand(-sum(a[i] * out[k - i] for i in range(1, k + 1)))
    return out


def sapply(f, a):
    return [sp.expand(f(ai)) if ai != 0 else 0 for ai in a]


def xterms(expr):
    """[(power of x, coefficient)] of a Laurent polynomial in x (coefficients may depend on theta)"""
    expr = sp.expand(expr)
    if expr == 0:
        return []
    sh = 30
    pol = sp.Poly(sp.expand(expr * x ** sh), x)
    return [(m - sh, co) for (m,), co in pol.terms()]


def exps(expr):
    """set of powers of x in a polynomial expression"""
    return set(m for m, _ in xterms(expr))


def solve_s(src, root):
    """solve (x d/dx - root) u = src for a polynomial src. Returns (u, resonant coefficient)."""
    u, res = 0, 0
    for mdeg, co in xterms(src):
        if mdeg == root:
            res += co
        else:
            u += co * x ** mdeg / (mdeg - root)
    return sp.expand(u), sp.expand(res)


# ---------------------------------------------------------------------------------------------
# R3 + R4: the series
# ---------------------------------------------------------------------------------------------
def build(ell, N, mode, mut, quiet):
    """Build Q, S, D to order N on a generic background of the class c_i in E, B_i in x^2 E."""
    f = lambda nm: sp.Function(nm)(th)
    # test-field symbols
    mu = [sp.Symbol('mu%d' % i) for i in range(N + 1)]
    om = [sp.Symbol('om%d' % i) for i in range(N + 1)]
    q = [f('q%d' % k) for k in range(N + 1)]
    K = [f('K%d' % k) for k in range(N + 1)]

    def Tser(a):  # T applied to a series
        out = [0] * (N + 1)
        for k in range(N + 1):
            for i in range(k + 1):
                if a[k - i] != 0:
                    out[k] += mu[i] * a[k - i] + om[i] * sp.diff(a[k - i], th)
        return [sp.expand(o) for o in out]

    # background: B_0 = 0, B_1 = 0 (or generic B_1 under noB1), B_j = x^2 (beta_j0 + beta_j1 x^2), j >= 2
    B = [sp.Integer(0)] * (N + 2)
    for j in range(2, N + 2):
        B[j] = x ** 2 * (f('beta%d_0' % j) + f('beta%d_1' % j) * x ** 2)
    if mut == 'noB1':
        B[1] = x ** 2 * f('beta1_0')
    # c from E1: x c_i,x = [cB]_{i+1} - [cB]_i, c_0 = 1, c_i = integral + gamma_i(theta)
    c = [sp.Integer(1)] + [0] * N
    for i in range(1, N + 1):
        cB = smul(c[:i + 1] + [0] * (N + 1 - i), B[:N + 1], N + 1) if False else None
        # [cB]_m = sum_{a+b=m} c_a B_b
        def cBm(mm):
            return sum(c[a_] * B[mm - a_] for a_ in range(0, min(mm, i - 1) + 1) if mm - a_ <= N + 1)
        # [cB]_{i+1} uses c_0..c_i; c_i is the unknown multiplying B_1 = 0 (or not, under noB1)
        rhs = cBm(i + 1) - cBm(i)
        rhs = sp.expand(rhs)
        integrand = sp.expand(rhs / x)
        c[i] = sp.expand(sp.integrate(integrand, x) + f('gamma%d' % i))
    Bs = B[:N + 1]
    bser = [sp.Integer(1) + Bs[0]] + Bs[1:]
    cser = c
    cb_inv = sinv(smul(cser, bser, N), N)
    b_inv = sinv(bser, N)

    # l term: Lambda = lam0 + eps lam1
    lam0, lam1 = ell, ell * (ell - 1)
    if mut == 'coefL':
        lam1 = ell * (ell + 1)
    if mut == 'signL':
        lam0, lam1 = -ell, -lam1
    # series
    Q = [0] * (N + 1)
    S = [0] * (N + 1)
    Dd = [0] * (N + 1)
    log = []

    def sD(a):
        return x * sp.diff(a, x)

    pieces = {}
    resonances = []
    for k in range(N + 1):
        # ---- Q_k
        if k == 0:
            src = sp.Integer(0)
        else:
            kk = k - 1
            Sx = [sp.diff(s_, x) if s_ != 0 else 0 for s_ in S]
            piece_a = S[kk] - x * Sx[kk] + lam1 * Q[kk]                   # S - x S_x + l(l-1) Q
            if mut == 'dropS':
                piece_a = -x * Sx[kk] + lam1 * Q[kk]
            Dx = [sp.diff(d_, x) if d_ != 0 else 0 for d_ in Dd]
            num_D = [x ** 2 * Dx[i] if Dx[i] != 0 else 0 for i in range(N + 1)]
            if mut == 'dropN':
                num_D = [0] * (N + 1)
            TD = Tser(Dd)
            num_D = [sp.expand(num_D[i] + (x * TD[i] if TD[i] != 0 else 0)) for i in range(N + 1)]
            piece_b = smul(num_D, cb_inv, N)[kk]                         # (x^2 D_x + x T D)/(c b)
            xSx_ser = [sp.expand(x * Sx[i]) if Sx[i] != 0 else 0 for i in range(N + 1)]
            ib1 = [0] + b_inv[1:]                                          # 1/b - 1
            piece_c = -smul(xSx_ser, ib1, N)[kk]                           # -(1/b - 1) x S_x
            src = sp.expand(piece_a + piece_b + piece_c)
            pieces[('Q', k)] = (piece_a, piece_b, piece_c)
        u, res = solve_s(src, lam0)
        Q[k] = sp.expand(u + (x ** lam0 * q[k]))
        resonances.append(('Q', k, res))
        S[k] = sp.expand(sD(Q[k]))
        # ---- D_k
        Sx = [sp.diff(s_, x) if s_ != 0 else 0 for s_ in S]
        TS = Tser(S)
        r1 = sp.expand(x ** 2 * Sx[k] + x * TS[k])
        # [cBD]_m = sum_{a+b+d=m} c_a B_b D_d, with D_d known only for d < k at this point
        def cBD(mm):
            tot = 0
            for a_ in range(0, mm + 1):
                for b_ in range(0, mm - a_ + 1):
                    d_ = mm - a_ - b_
                    Bj = B[b_] if b_ < len(B) else 0
                    if Bj == 0 or d_ > N or Dd[d_] == 0:
                        continue
                    tot += cser[a_] * Bj * Dd[d_] if a_ <= N else 0
            return sp.expand(tot)
        r2 = -cBD(k + 1) + cBD(k)
        r3 = 0
        for i in range(1, k + 1):
            r3 += -cser[i] * (sD(Dd[k - i]) - Dd[k - i])
        r3 = sp.expand(r3)
        pieces[('D', k)] = (r1, r2, r3)
        Rk = sp.expand(r1 + r2 + r3)
        if mode == 'con':
            # D from the constraint: c D = x (T Q + S), solved order by order
            TQ = Tser(Q)
            rhs = sp.expand(x * (TQ[k] + S[k]) - sum(cser[i] * Dd[k - i] for i in range(1, k + 1)))
            Dd[k] = rhs
            res = 0
        else:
            u, res = solve_s(Rk, 1)
            Dd[k] = sp.expand(u + (x * K[k] if mode == 'free' else 0))
        resonances.append(('D', k, res))
    return dict(Q=Q, S=S, D=Dd, c=cser, B=Bs, b=bser, mu=mu, om=om, q=q, K=K, pieces=pieces, res=resonances,
                Tser=Tser, lam=(lam0, lam1), cb_inv=cb_inv)


def check_series(ell, N, mode, mut, quiet):
    d = build(ell, N, mode, mut, quiet)
    Q, S, D, c, B, b = d['Q'], d['S'], d['D'], d['c'], d['B'], d['b']
    Tser = d['Tser']
    tag = 'l=%d N=%d %s' % (ell, N, mode)
    # C1 resonances
    bad = [(w, k, r) for (w, k, r) in d['res'] if sp.simplify(r) != 0]
    report('R3 no resonant term (x^l in Q source, x^1 in D source) ' + tag, not bad,
           ('resonances: ' + '; '.join('%s%d: %s' % (w, k, r) for w, k, r in bad)) if bad else '')
    # C2 structure of the series
    def sup_ok(expr, start):
        e = exps(expr)
        return all(m >= start and (m - start) % 2 == 0 for m in e)
    okq = all(sup_ok(Q[k], ell) and sup_ok(S[k], ell) for k in range(N + 1))
    okd = all(sup_ok(D[k], ell + 1) for k in range(N + 1))
    report('R3 Q_k, S_k in x^l E and D_k in x^(l+1) E, k <= N ' + tag, okq and okd,
           '' if okq and okd else 'Q supports %s; D supports %s' % ([sorted(exps(Q[k])) for k in range(N + 1)],
                                                                     [sorted(exps(D[k])) for k in range(N + 1)]))
    # C2b support of each source piece
    okp = True
    msgs = []
    for (w, k), pcs in d['pieces'].items():
        if w == 'Q':
            a_, b_, c_ = pcs
            # a: S - xS_x + l(l-1)Q must start at x^(l+2); b, c in x^(l+2) E
            for nm, pc, st in (('a', a_, ell + 2), ('b', b_, ell + 2), ('c', c_, ell + 2)):
                if not sup_ok(pc, ell + 2) if sp.expand(pc) != 0 else False:
                    okp = False
                    msgs.append('Q%d%s %s' % (k, nm, sorted(exps(pc))))
        else:
            r1, r2, r3 = pcs
            for nm, pc, st in (('r1', r1, ell + 1), ('r2', r2, ell + 3), ('r3', r3, ell + 1)):
                if sp.expand(pc) != 0 and not sup_ok(pc, st):
                    okp = False
                    msgs.append('D%d%s %s' % (k, nm, sorted(exps(pc))))
    report('R3 support of each source piece ' + tag, okp, '; '.join(msgs))
    # raw residuals through eps^N
    lam0, lam1 = ell, ell * (ell - 1)           # the true Lambda, whatever the construction used
    Lam = [sp.Integer(lam0), sp.Integer(lam1)] + [0] * (N - 1)
    P = [sp.expand((S[k] + D[k]) / 2) for k in range(N + 1)]
    M = [sp.expand((S[k] - D[k]) / 2) for k in range(N + 1)]
    TP, TM = Tser(P), Tser(M)
    epsser = lambda a: [0] + a[:N]            # eps * a
    cSer = c
    # E1:  eps x c_x - (1 - eps) c B
    cB = smul(c, B, N)
    E1 = [sp.expand(((0 if k == 0 else x * sp.diff(c[k - 1], x)) - (cB[k] - (cB[k - 1] if k else 0))))
          for k in range(N + 1)]
    report('R3 raw E1 residual zero through eps^N ' + tag, all(sp.simplify(e) == 0 for e in E1))
    # E3, E4 (times eps):  common = c (S - Lam b Q)/2
    LbQ = smul(smul(Lam, b, N), Q, N)
    common = smul(c, [sp.expand((S[k] - LbQ[k]) / 2) for k in range(N + 1)], N)
    xxc_P = [sp.expand(x * x * sp.diff(P[k], x)) for k in range(N + 1)]
    cPx = smul(c, [sp.diff(p_, x) for p_ in P], N)
    cMx = smul(c, [sp.diff(m_, x) for m_ in M], N)
    cBP = smul(smul(c, B, N), P, N)
    cBM = smul(smul(c, B, N), M, N)
    cP = smul(c, P, N)
    cM = smul(c, M, N)
    R3, R4 = [], []
    for k in range(N + 1):
        e = lambda a, kk: a[kk] if kk >= 0 else 0
        # eps x(x-c) P_x + eps x T P - (1-eps) c B P + eps c P - c(S - Lam b Q)/2
        r3 = (e(xxc_P, k - 1) - x * e(cPx, k - 1) + x * e(TP, k - 1) - (cBP[k] - e(cBP, k - 1)) + e(cP, k - 1)
              - common[k])
        r4 = (x * x * (sp.diff(M[k - 1], x) if k else 0) + x * e(cMx, k - 1) + x * e(TM, k - 1)
              + (cBM[k] - e(cBM, k - 1)) - e(cM, k - 1) + common[k])
        R3.append(sp.simplify(sp.expand(r3)))
        R4.append(sp.simplify(sp.expand(r4)))
    okraw = all(r == 0 for r in R3 + R4)
    report('R3 raw E3, E4 residuals (true Lambda) zero through eps^N ' + tag, okraw,
           '' if okraw else 'first nonzero at order %s' % [k for k in range(N + 1) if R3[k] != 0 or R4[k] != 0][:1])
    # constraint: Phi = c D / x - T Q - S
    TQ = Tser(Q)
    cD = smul(c, D, N)
    Phi = [sp.expand(cD[k] / x - TQ[k] - S[k]) for k in range(N + 1)]
    xdep = [sp.simplify(sp.diff(p_, x)) for p_ in Phi]
    report('R4 Phi = c D/x - T Q - S is x-independent order by order ' + tag, all(e == 0 for e in xdep),
           '' if all(e == 0 for e in xdep) else 'x-dependent at order %s' % [k for k, e in enumerate(xdep) if e != 0])
    if mode == 'free':
        # with a free x K_k the x^0 coefficient of Phi_k is K_k (the other terms have no x^0 for l >= 1)
        # only meaningful while the structure of Q holds
        phi0 = [sp.simplify(p_.subs(x, 0)) if p_ != 0 else 0 for p_ in Phi]
        print('     Phi_k(x=0) =', phi0)
        report('R4 free run: x^0 coefficient of Phi_0 equals K_0 ' + tag, sp.simplify(phi0[0] - d['K'][0]) == 0)
        return d
    report('R4 Phi_k = 0 (the constraint holds with K_k = 0) ' + tag, all(sp.simplify(p_) == 0 for p_ in Phi))
    if mode == 'con':
        # (A) residual for D built from the constraint
        Sx = [sp.diff(s_, x) for s_ in S]
        TS = Tser(S)
        cDx = smul(c, [sp.diff(d_, x) for d_ in D], N)
        cBD = smul(smul(c, B, N), D, N)
        Ares = []
        for k in range(N + 1):
            lhs = x * cDx[k] - cD[k]
            rhs = x ** 2 * Sx[k] + x * TS[k] - ((cBD[k + 1] if k + 1 <= N else 0) - cBD[k])
            Ares.append(sp.simplify(sp.expand(lhs - rhs)) if k + 1 <= N else None)
        # [cBD]_{k+1} needs D_{k+1} only through B_0 = 0: valid up to k = N-1; k = N uses B_1 = 0
        okA = all(a_ == 0 for a_ in Ares if a_ is not None)
        report('R4 D from the constraint satisfies (A) through order N-1 ' + tag, okA)
    # print low orders
    if not quiet:
        for k in range(min(N, 2) + 1):
            print('  Q_%d = %s' % (k, sp.factor_terms(Q[k])))
            print('  S_%d = %s' % (k, sp.factor_terms(S[k])))
            print('  D_%d = %s' % (k, sp.factor_terms(D[k])))
    return d


def check_order12(ell, d):
    """order 1 and 2 against closed forms derived by hand: Q1, D0, S1 for the test field."""
    mu0, om0 = d['mu'][0], d['om'][0]
    q0, q1 = d['q'][0], d['q'][1]
    T0 = lambda g: mu0 * g + om0 * sp.diff(g, th)
    # (ell + T)(ell + 1 + T) q0 / 2 with T = mu0 + om0 d/dtheta
    def op(g):
        a_ = ell * g + T0(g)
        return (ell + 1) * a_ + T0(a_)
    Q1_expected = sp.expand(x ** (ell + 2) * op(q0) / 2 + x ** ell * q1)
    D0_expected = sp.expand(x ** (ell + 1) * (ell * q0 + T0(q0)))
    ok = sp.simplify(d['D'][0] - D0_expected) == 0
    report('order 0: D_0 = x^(l+1)(l+T0) q0, S_0 = l x^l q0 at l=%d' % ell,
           ok and sp.simplify(d['S'][0] - ell * x ** ell * q0) == 0)
    report('order 1: Q_1 = x^(l+2)(l+T0)(l+1+T0) q0/2 + x^l q1 at l=%d' % ell,
           sp.simplify(d['Q'][1] - Q1_expected) == 0)
    # D_1 closed form: (s-1) D_1 = [x^2 S_x + x T S]_1 - [cBD]_2 + [cBD]_1 - c_1 (s-1) D_0
    # the generic background: B_2 D_0 term, c_1 (s-1) D_0 term.  Derived by hand in the .md.
    B2, c1 = d['B'][2], d['c'][1]
    S1 = d['S'][1]
    T = lambda g: mu0 * g + om0 * sp.diff(g, th)
    T1 = lambda g: d['mu'][1] * g + d['om'][1] * sp.diff(g, th)
    r = (x ** 2 * sp.diff(S1, x) + x * (T(S1) + T1(d['S'][0]))
         - B2 * d['D'][0] - c1 * (x * sp.diff(d['D'][0], x) - d['D'][0]))
    u, res = solve_s(sp.expand(r), 1)
    report('order 1: D_1 solves (s-1) D_1 = x^2 S1_x + x(T0 S1 + T1 S0) - B2 D0 - c1 (s-1) D0 at l=%d' % ell,
           sp.simplify(d['D'][1] - u) == 0 and sp.simplify(res) == 0)


# ---------------------------------------------------------------------------------------------
# R4 symbolic identity: x * x d/dx Phi = A_res + D * E1_res
# ---------------------------------------------------------------------------------------------
def check_constraint_identity(mut):
    Qf, Df, cf, Bf = [sp.Function(nm)(x) for nm in ('Qf', 'Df', 'cf', 'Bf')]
    n = sp.symbols('n')
    mu, om = sp.symbols('mu om')
    Tg = lambda g: mu * g + om * sp.diff(g, th)
    Qt = sp.Function('Qt')(x, th)
    Dt = sp.Function('Dt')(x, th)
    ct = sp.Function('ct')(x)
    Bt = sp.Function('Bt')(x)
    G = (n - 1) * ct * Bt
    S = x * sp.diff(Qt, x)
    sgn = -1 if mut == 'signTphi' else 1
    Phi = ct * Dt / x - sgn * Tg(Qt) - S
    Ares = x * ct * sp.diff(Dt, x) - ct * Dt - (x ** 2 * sp.diff(S, x) + x * Tg(S) - G * Dt)
    E1res = x * sp.diff(ct, x) - G
    lhs = x * x * sp.diff(Phi, x)
    rhs = Ares + Dt * E1res
    report('R4 identity: x * (x d/dx Phi) = A_res + D * E1_res for generic Q, D, c, B', zero(lhs - rhs))


# ---------------------------------------------------------------------------------------------
# R6: solve the raw equations (E3, E4, constraint, S = x Q_x) by undetermined coefficients, with no use of
# (A), (B), the constraint-as-integral, or the parity classes. Every power x^0 .. x^J is allowed at each order.
# T = mu (series), no theta dependence, so the unknowns are numbers.
# ---------------------------------------------------------------------------------------------
def to_symbols(e):
    from sympy.core.function import AppliedUndef
    e = sp.sympify(e)
    return e.replace(lambda w: isinstance(w, AppliedUndef), lambda w: sp.Symbol(w.func.__name__))


def raw_residuals(Q, D, c, B, b, mus, Lam, N):
    """raw E3, E4 (times eps) and the constraint, as series, from Q and D only (S = x Q_x, theta-independent T)."""
    S = [sp.expand(x * sp.diff(q_, x)) if q_ != 0 else 0 for q_ in Q]
    P = [sp.expand((S[k] + D[k]) / 2) for k in range(N + 1)]
    M = [sp.expand((S[k] - D[k]) / 2) for k in range(N + 1)]

    def Tm(a):
        out = [0] * (N + 1)
        for k in range(N + 1):
            for i in range(k + 1):
                out[k] += mus[i] * a[k - i]
        return [sp.expand(o) for o in out]
    TP, TM, TQ = Tm(P), Tm(M), Tm(Q)
    cB = smul(c, B, N)
    LbQ = smul(smul(Lam, b, N), Q, N)
    common = smul(c, [sp.expand((S[k] - LbQ[k]) / 2) for k in range(N + 1)], N)
    cPx = smul(c, [sp.diff(p_, x) for p_ in P], N)
    cMx = smul(c, [sp.diff(m_, x) for m_ in M], N)
    cBP = smul(cB, P, N)
    cBM = smul(cB, M, N)
    cP = smul(c, P, N)
    cM = smul(c, M, N)
    e = lambda a, kk: a[kk] if kk >= 0 else 0
    R3, R4, R5 = [], [], []
    cD = smul(c, D, N)
    for k in range(N + 1):
        R3.append(sp.expand(x * x * sp.diff(e(P, k - 1), x) - x * e(cPx, k - 1) + x * e(TP, k - 1)
                            - (cBP[k] - e(cBP, k - 1)) + e(cP, k - 1) - common[k]))
        R4.append(sp.expand(x * x * sp.diff(e(M, k - 1), x) + x * e(cMx, k - 1) + x * e(TM, k - 1)
                            + (cBM[k] - e(cBM, k - 1)) - e(cM, k - 1) + common[k]))
        R5.append(sp.expand(cD[k] - x * (TQ[k] + S[k])))
    return R3, R4, R5


def check_ansatz(ell, N, mut):
    d = build(ell, N, 'reg', '', True)         # only for the background (c, B) and the recursion result
    sub = {d['om'][i]: 0 for i in range(N + 1)}
    c = [sp.expand(to_symbols(sp.sympify(v).subs(sub))) for v in d['c']]
    B = [sp.expand(to_symbols(v)) for v in d['B']]
    b = [sp.Integer(1) + B[0]] + B[1:]
    mus = d['mu']
    lam1 = ell * (ell + 1) if mut == 'coefL' else ell * (ell - 1)
    lam0 = -ell if mut == 'signL' else ell
    Lam = [sp.Integer(lam0), sp.Integer(lam1)] + [0] * (N - 1)
    J = ell + 5 * N + 4
    q = [sp.Symbol('q%d' % k) for k in range(N + 1)]
    Qs, Ds = [0] * (N + 1), [0] * (N + 1)
    classes_ok = True
    free_ok = True
    msgs = []
    for k in range(N + 1):
        av = sp.symbols('a%d_0:%d' % (k, J + 1))
        dv = sp.symbols('d%d_0:%d' % (k, J + 1))
        Qs[k] = sum(av[j] * x ** j for j in range(J + 1))
        Ds[k] = sum(dv[j] * x ** j for j in range(J + 1))
        R3, R4, R5 = raw_residuals(Qs, Ds, c, B, b, mus, Lam, N)
        eqs = []
        for R in (R3[k], R4[k], R5[k]):
            R = sp.expand(R)
            # the polynomial of degree beyond J + 2 cannot cancel: those equations are dropped (truncation)
            for (mdeg,), co in sp.Poly(R, x).terms():
                if mdeg <= J:
                    eqs.append(co)
        unk = list(av) + list(dv)
        unk_s = [v for v in unk if v != av[ell]]
        sol = sp.solve(eqs, unk_s, dict=True)
        if not sol:
            classes_ok = False
            msgs.append('order %d: no polynomial solution (inconsistent)' % k)
            break
        sol = sol[0]
        Qk = sp.expand(Qs[k].subs(sol))
        Dk = sp.expand(Ds[k].subs(sol))
        freev = [v for v in unk_s if v not in sol]
        # every unknown but the x^ell coefficient of Q_k must be determined (unique solution)
        if freev:
            free_ok = False
            msgs.append('order %d: free parameters %s' % (k, freev))
        # rename the free coefficient to q_k
        Qk = sp.expand(Qk.subs(av[ell], q[k]))
        Dk = sp.expand(Dk.subs(av[ell], q[k]))
        Qs[k], Ds[k] = Qk, Dk
        eq_cls_Q = all(m >= ell and (m - ell) % 2 == 0 for m in exps(Qk))
        eq_cls_D = all(m >= ell + 1 and (m - ell - 1) % 2 == 0 for m in exps(Dk))
        if not (eq_cls_Q and eq_cls_D):
            classes_ok = False
            msgs.append('order %d: Q support %s, D support %s' % (k, sorted(exps(Qk)), sorted(exps(Dk))))
    report('R6 undetermined coefficients (all powers allowed): solution exists and Q_k, D_k lie in the claimed '
           'classes, l=%d N=%d' % (ell, N), classes_ok, '; '.join(msgs))
    report('R6 only free parameter at each order is the x^l coefficient of Q_k, l=%d N=%d' % (ell, N), free_ok,
           '; '.join(msgs))
    if classes_ok:
        # compare with the recursion (theta-independent reduction)
        same = True
        for k in range(N + 1):
            rq = sp.expand(to_symbols(sp.sympify(d['Q'][k]).subs(sub)))
            rd = sp.expand(to_symbols(sp.sympify(d['D'][k]).subs(sub)))
            if sp.simplify(rq - Qs[k]) != 0 or sp.simplify(rd - Ds[k]) != 0:
                same = False
        report('R6 the coefficient solution equals the recursion (A)/(B) series, l=%d N=%d' % (ell, N), same)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--check', default='all')
    ap.add_argument('--ell', type=int, default=1)
    ap.add_argument('--order', type=int, default=2)
    ap.add_argument('--mode', default='reg', choices=['reg', 'con', 'free'])
    ap.add_argument('--mutate', default='')
    ap.add_argument('--quiet', action='store_true')
    a = ap.parse_args()
    mut = a.mutate
    print('review_parity364: check=%s ell=%d order=%d mode=%s mutate=%s' % (a.check, a.ell, a.order, a.mode, mut or '-'))
    ch = a.check
    if ch in ('all', 'flat'):
        check_flat(mut)
    if ch in ('all', 'ident'):
        check_ident(mut)
    if ch in ('all', 'derive'):
        check_derive(mut)
    if ch in ('all', 'constraint'):
        check_constraint_identity(mut)
    if ch in ('all', 'ansatz'):
        check_ansatz(a.ell, a.order, mut)
    if ch in ('all', 'series'):
        d = check_series(a.ell, a.order, a.mode, mut, a.quiet)
        if a.mode != 'free' and mut == '' and a.order >= 2:
            check_order12(a.ell, d)
    print('FAILED: %s' % (', '.join(FAILS) if FAILS else 'none'))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
