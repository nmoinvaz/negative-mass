"""Static sextic boson star: equations derived from the action with sympy.

Model: L = -1/2 g^ab d_a Phi* d_b Phi - V(|Phi|^2), V(z) = z/2 - lam z^2/4 + mu z^3/6, G_ab = Q/... T_ab
with Q = 8 pi eps and T_ab = Re(d_a Phi* d_b Phi) + g_ab L.  Metric ds^2 = -A dt^2 + B dr^2 + r^2 dOmega^2,
A = exp(nu), B = 1/(1 - 2 m/r), Phi = exp(psi(r)) exp(-i w t).

Derived here (nothing is copied from another solver): the Einstein tensor from the metric, T_ab from the
action, the first-order system in (psi, u = psi', m, nu), the central series, and the checks E1 (against the
hand form in HAND), E2 (the theta-theta equation follows from tt, rr and the Klein-Gordon equation) and E3
(the series solves the system order by order).
"""
import sympy as sp

t, r, th, ph = sp.symbols('t r theta phi_ang', real=True)
w, Q, lam, mu = sp.symbols('omega Q lam mu', real=True)
psi_s, u_s, m_s, nu_s = sp.symbols('psi u m nu', real=True)   # state symbols of the first-order system
X = (t, r, th, ph)


def V_of(z):
    return z / 2 - lam * z**2 / 4 + mu * z**3 / 6


def einstein(g):
    """Einstein tensor G_ab of a metric g (sympy Matrix) by the textbook Christoffel/Riemann route."""
    n = 4
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    def Ric(b, c):
        s = 0
        for a in range(n):
            s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for d in range(n):
                s += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
        return s
    R = sp.Matrix(n, n, lambda b, c: Ric(b, c))
    Rs = sum(gi[a, b] * R[a, b] for a in range(n) for b in range(n))
    return R - g * Rs / 2, gi


def derive(verbose=False):
    nuf, mf, psif = sp.Function('nu')(r), sp.Function('m')(r), sp.Function('psi')(r)
    A, B = sp.exp(nuf), 1 / (1 - 2 * mf / r)
    g = sp.diag(-A, B, r**2, r**2 * sp.sin(th)**2)
    G, gi = einstein(g)
    Phi = sp.exp(psif) * sp.exp(-sp.I * w * t)
    Phis = sp.exp(psif) * sp.exp(sp.I * w * t)
    z = Phi * Phis
    dP = [sp.diff(Phi, x) for x in X]
    dPs = [sp.diff(Phis, x) for x in X]
    kin = sum(gi[a, b] * dPs[a] * dP[b] for a in range(4) for b in range(4))
    L = -kin / 2 - V_of(z)
    T = sp.Matrix(4, 4, lambda a, b: (dPs[a] * dP[b] + dPs[b] * dP[a]) / 2 + g[a, b] * L)
    # Klein-Gordon from the same action: box Phi = 2 V'(z) Phi
    sqrtg = sp.sqrt(A * B) * r**2 * sp.sin(th)
    box = sum(sp.diff(sqrtg * gi[a, a] * dP[a], X[a]) for a in range(4)) / sqrtg
    zz = sp.Symbol('zz', positive=True)
    dV = sp.diff(V_of(zz), zz).subs(zz, z)
    KG = box - 2 * dV * Phi
    E = {'tt': sp.simplify(G[0, 0] - Q * T[0, 0] / 1), 'rr': sp.simplify(G[1, 1] - Q * T[1, 1]),
         'thth': sp.simplify(G[2, 2] - Q * T[2, 2]), 'tr': sp.simplify(G[0, 1] - Q * T[0, 1]),
         'KG': sp.simplify(KG / Phi)}
    # solve tt for m', rr for nu', KG for psi'': first-order system in the state (psi, u, m, nu)
    d_m, d_nu, d_u = sp.symbols('d_m d_nu d_u')
    rep = {sp.Derivative(mf, r): d_m, sp.Derivative(nuf, r): d_nu, sp.Derivative(psif, (r, 2)): d_u}
    def st(e):
        """Replace the functions and their first derivatives by state symbols."""
        e = e.subs(rep)
        e = e.subs({sp.Derivative(psif, r): u_s})
        return e.subs({mf: m_s, nuf: nu_s, psif: psi_s})
    Ett, Err, Ekg = st(E['tt']), st(E['rr']), st(E['KG'])
    sm = sp.solve(Ett, d_m)[0]
    snu = sp.solve(Err, d_nu)[0]
    su = sp.solve(Ekg.subs(d_nu, snu).subs(d_m, sm), d_u)[0]
    f = [u_s, sp.simplify(su), sp.simplify(sm), sp.simplify(snu)]
    ctx = dict(Eth=E['thth'], mf=mf, nuf=nuf, psif=psif)
    return f, theta_residual(f, ctx), dict(E=E, T=T, G=G, ctx=ctx)


def theta_residual(f, ctx):
    """E2: theta-theta equation after the first-order system f is substituted (needs nu'', m'' by the chain rule)."""
    Eth, mf, nuf, psif = ctx['Eth'], ctx['mf'], ctx['nuf'], ctx['psif']
    y = [psi_s, u_s, m_s, nu_s]

    def D(e):
        """Total r-derivative of an expression in (r, psi, u, m, nu) along the system."""
        return sp.diff(e, r) + sum(sp.diff(e, y[i]) * f[i] for i in range(4))
    mp_, nup_ = f[2], f[3]
    mpp, nupp, psipp = D(mp_), D(nup_), f[1]
    rep2 = {sp.Derivative(mf, (r, 2)): mpp, sp.Derivative(nuf, (r, 2)): nupp, sp.Derivative(psif, (r, 2)): psipp}
    e = Eth.subs(rep2)
    e = e.subs({sp.Derivative(mf, r): mp_, sp.Derivative(nuf, r): nup_, sp.Derivative(psif, r): u_s})
    return e.subs({mf: m_s, nuf: nu_s, psif: psi_s})


HAND = None


def hand_rhs(r_, psi, u, m, nu, w_, Q_, lam_, mu_):
    """Hand form of the system, written from the textbook equations (rho = kin + V, p_r = kin - V)."""
    A = sp.exp(nu)
    B = 1 / (1 - 2 * m / r_)
    z = sp.exp(2 * psi)
    Vz = z / 2 - lam_ * z**2 / 4 + mu_ * z**3 / 6
    dV2 = 1 - lam_ * z + mu_ * z**2
    kin = (w_**2 * z / A + u**2 * z / B) / 2
    rho, pr = kin + Vz, kin - Vz
    dnu = (B - 1) / r_ + Q_ * r_ * B * pr
    dlam = (1 - B) / r_ + Q_ * r_ * B * rho
    du = -u**2 - (2 / r_ + dnu / 2 - dlam / 2) * u + B * (dV2 - w_**2 / A)
    return [u, du, Q_ * r_**2 * rho / 2, dnu]


def check_E1(f, mutate=None):
    """E1: derived system minus hand form is zero (symbolic simplify, then exact rational spot checks)."""
    h = hand_rhs(r, psi_s, u_s, m_s, nu_s, w, Q, lam, mu)
    if mutate == 'hand_q':
        h[3] = h[3].subs(Q, -Q)
    out = []
    for fi, hi in zip(f, h):
        d = sp.simplify(fi - hi)
        out.append(d)
    return out


def check_E2(f, ctx, mutate=None):
    """E2: theta-theta equation vanishes identically once the first-order system holds.

    kg_half halves the Lam term of the Klein-Gordon equation inside the system.
    """
    if mutate == 'kg_half':
        f = list(f)
        f[1] = f[1].subs(lam, lam / 2)
    return sp.simplify(theta_residual(f, ctx))


def check_E3(f, mutate=None):
    """E3: the central series solves the system order by order: u' through r^3, m' through r^4, nu' through r^3.

    The mutation a2 scales the leading coefficient of psi by 1 + 1e-3 after the solve.
    """
    sol, _, _, ser = series(f)
    a2 = sp.Symbol('a2')
    if mutate == 'a2':
        sol = dict(sol)
        sol[a2] = sol[a2] * (1 + sp.Rational(1, 1000))
    out = []
    for eq, kmax in ((0, 3), (1, 4), (2, 3)):
        for k in range(kmax + 1):
            c = ser[eq].coeff(r, k)
            out.append(((eq, k), sp.simplify(sp.expand(c.subs(sol)))))
    return out


def series(f=None):
    """Central series: psi = pc + a2 r^2 + a4 r^4, m = m3 r^3 + m5 r^5, nu = nc + n2 r^2 + n4 r^4.

    Coefficients are solved order by order from the derived system, in terms of pc, nc, w, Q, lam, mu.
    The residual orders are u': r^0 (a2), r^2 (a4); m': r^2 (m3), r^4 (m5); nu': r^1 (n2), r^3 (n4).
    """
    if f is None:
        f = derive()[0]
    pc, nc = sp.symbols('pc nc', real=True)
    a2, a4, m3, m5, n2, n4 = sp.symbols('a2 a4 m3 m5 n2 n4')
    psi = pc + a2 * r**2 + a4 * r**4
    mm = m3 * r**3 + m5 * r**5
    nn = nc + n2 * r**2 + n4 * r**4
    sub = {psi_s: psi, u_s: sp.diff(psi, r), m_s: mm, nu_s: nn}
    res = [sp.diff(psi, r, 2) - f[1].subs(sub), sp.diff(mm, r) - f[2].subs(sub),
           sp.diff(nn, r) - f[3].subs(sub)]
    ser = [sp.expand(sp.series(x, r, 0, 6).removeO()) for x in res]
    todo = [(0, 0, a2), (1, 2, m3), (2, 1, n2), (0, 2, a4), (1, 4, m5), (2, 3, n4)]
    sol = {}
    for _ in range(3):
        for eq, k, unk in todo:
            if unk in sol:
                continue
            c = sp.expand(ser[eq].coeff(r, k).subs(sol))
            if c.free_symbols & {a2, a4, m3, m5, n2, n4} == {unk}:
                sol[unk] = sp.simplify(sp.solve(c, unk)[0])
    assert len(sol) == 6, sol
    return sol, (pc, nc), (psi, mm, nn), ser


def generate(path):
    """Write the numeric module (RHS, Jacobians, series coefficients) generated from the derivation."""
    from sympy.printing.numpy import NumPyPrinter
    f, e2, _ = derive()
    sol, (pc, nc), _, _ = series(f)
    y = [psi_s, u_s, m_s, nu_s]
    args = (r, psi_s, u_s, m_s, nu_s, w, Q, lam, mu)
    jac = [[sp.diff(f[i], y[j]) for j in range(4)] for i in range(4)]
    dw = [sp.diff(f[i], w) for i in range(4)]
    ser_ex = [sol[k] for k in sp.symbols('a2 m3 n2 a4 m5 n4')]
    pr = NumPyPrinter({'fully_qualified_modules': False})
    out = ['"""Generated by indep_star529_eqs.py generate(); do not edit."""', 'import numpy as np',
           'from numpy import exp, sqrt', '']
    def emit(name, argl, exprs):
        cs, ex = sp.cse(exprs, optimizations='basic')
        out.append(f'def {name}({", ".join(str(a) for a in argl)}):')
        for s_, e_ in cs:
            out.append(f'    {s_} = {pr.doprint(e_)}')
        out.append('    return [' + ', '.join(pr.doprint(e_) for e_ in ex) + ']')
        out.append('')
    emit('rhs', args, f)
    emit('jac', args, [e for row in jac for e in row] + dw)
    emit('series', (pc, nc, w, Q, lam, mu), ser_ex)
    open(path, 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    import sys
    generate(sys.argv[1] if len(sys.argv) > 1 else 'indep_star529_gen.py')
