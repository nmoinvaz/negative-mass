"""Exact relations among the u-free masters of issue #316 without K2, K3, N2: (i) the Beta function (complex): <lt^n theta^(2j)> from
int_0^{pi/2} (2 cos th)^b cos(a th) dth = (pi/2) Gamma(b+1)/(Gamma(1 + (b+a)/2) Gamma(1 + (b-a)/2));
(ii) the mean-value relations <Re H> = 0 for the holomorphic monomials H = f^a L2^b L3^c of the unit disk, f = ln(1+z) = lt + i th,
L2 = Li2(-z) = (th^2 - pi^2/12) - i C, L3 = Li3(-z) = (D3 - 3 zeta(3)/4) + i (2 th^3/3 - pi^2 th/6), z = e^{2 i th};
(iii) the IBP relations <F'> = B[F] for lt-free odd F. Solved weight by weight, exactly (sympy)."""
import itertools

import sympy as sp

lt, th, C, D3 = sp.symbols("lt th C D3", real=True)
pi, z3, z5, z7 = sp.symbols("pi_ z3 z5 z7", real=True)
WT = {lt: 1, th: 1, C: 2, D3: 3}
GENS = [lt, th, C, D3]
PAR = {lt: 0, th: 1, C: 1, D3: 0}


def wt(m):
    return sum(WT[g] * e for g, e in zip(GENS, m))


def par(m):
    return sum(PAR[g] * e for g, e in zip(GENS, m)) % 2


def monos(w):
    out = []
    for m in itertools.product(range(w + 1), repeat=4):
        if wt(m) == w and par(m) == 0:
            out.append(m)
    return out


def beta_family(wmax=7):
    """<lt^n theta^(2j)> exactly: (-1)^j n! (2j)! [b^n a^(2j)] (pi/2) Gamma(b+1)/(Gamma(1+(b+a)/2) Gamma(1+(b-a)/2))"""
    a, b = sp.symbols("a b")
    zs = {2: pi**2 / 6, 3: z3, 4: pi**4 / 90, 5: z5, 6: pi**6 / 945, 7: z7}
    # ln Gamma(1 + x) = -gamma x + sum_{k>=2} (-1)^k zeta(k) x^k / k; the gamma terms cancel
    def lg(x):
        return sum((-1) ** k * zs[k] * x**k / k for k in range(2, 8))
    ex = lg(b) - lg((b + a) / 2) - lg((b - a) / 2)
    # truncate by total degree 7 in (a, b): series in a scaling parameter t
    t = sp.Symbol("t")
    e = sp.expand(ex.subs({a: a * t, b: b * t}))
    ser = sp.series(sp.exp(e), t, 0, wmax + 1).removeO()
    ser = sp.expand(ser.subs(t, 1))
    P = sp.Poly(ser, a, b)
    out = {}
    for (ja, nb), cf in P.terms():
        if ja % 2:
            continue
        j = ja // 2
        n = nb
        if n + 2 * j > wmax:
            continue
        out[(n, 2 * j, 0, 0)] = sp.expand((-1) ** j * sp.factorial(n) * sp.factorial(2 * j) * cf * pi / 2)
    return out


def mv_relations(w):
    f = lt + sp.I * th
    L2 = (th**2 - pi**2 / 12) - sp.I * C
    L3 = (D3 - sp.Rational(3, 4) * z3) + sp.I * (2 * th**3 / 3 - pi**2 * th / 6)
    rows = []
    for a, b, c in itertools.product(range(0, w + 1), range(0, w // 2 + 1), range(0, w // 3 + 1)):
        if a + 2 * b + 3 * c != w or w == 0:
            continue
        H = sp.expand(f**a * L2**b * L3**c)
        R = sp.expand(sp.re(H))
        rows.append((R, 0))
    return rows


def ibp_relations(w):
    """<F'> = B[F] for lt-free odd F of weight w + 1 in theta, C, D3 (F(0) = 0): rows as expressions in the monomials"""
    rows = []
    for m in itertools.product(range(w + 2), repeat=3):
        j, c, d = m
        if j + 2 * c + 3 * d != w + 1 or (j + c) % 2 != 1:
            continue
        F = th**j * C**c * D3**d
        dF = sp.expand(sp.diff(F, th) + sp.diff(F, C) * 2 * lt + sp.diff(F, D3) * 2 * C)
        Fpi2 = (pi / 2) ** j * 0 ** c * (sp.Rational(7, 4) * z3) ** d if c == 0 else 0           # C(pi/2) = 0
        rows.append((sp.expand(dF), Fpi2))                                                       # <dF> - B[F] = 0
    return rows


def solve(wmax=7):
    known = dict(beta_family(wmax))
    free = {}
    for w in range(0, wmax + 1):
        U = monos(w)
        eqs = []
        for R, extra in mv_relations(w) + ibp_relations(w):
            eqs.append((R, extra))
        # substitute known masters; the rest are unknown symbols
        sym = {m: sp.Symbol("M_" + "_".join(map(str, m))) for m in U}

        def as_masters(R):
            P = sp.Poly(R, lt, th, C, D3)
            out = 0
            for m, cf in P.terms():
                mk = tuple(m)
                if par(mk):
                    continue            # odd monomials integrate to odd masters; they are not in the system (relations of the other parity)
                if mk in known:
                    out += cf * known[mk]
                elif mk in sym:
                    out += cf * sym[mk]
                elif mk in free:
                    out += cf * free[mk]
                else:
                    raise KeyError(mk)
            return sp.expand(out)
        eq_list = [as_masters(R) - extra for R, extra in eqs]
        # known masters of this weight
        for m in U:
            if m in known:
                eq_list.append(sym[m] - known[m])
        unknowns = list(sym.values())
        sol = sp.solve(eq_list, unknowns, dict=True)
        if not sol:
            raise RuntimeError(f"inconsistent at weight {w}")
        sol = sol[0]
        for m, s_ in sym.items():
            if s_ in sol:
                known[m] = sp.expand(sol[s_])
            else:
                free[m] = s_
    return known, free
