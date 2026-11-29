"""Exact relations among the u-free masters of issue #316 that contain no K2, K3, N2 (extended): the generators are the real and imaginary parts of
L_n = Li_n(-e^{2 i th}) = A_n + i B_n (A_n = sum (-1)^k cos(2k th)/k^n, B_n = sum (-1)^k sin(2k th)/k^n), n = 1 .. 7:
  A_1 = -lt, B_1 = -th, A_2 = th^2 - pi^2/12, B_2 = -C, A_3 = D3 - 3 z3/4, B_3 = 2 th^3/3 - pi^2 th/6, B_4 = D4 - 3 z3 th/2, ... with A_n' = -2 B_{n-1}, B_n' = 2 A_{n-1}
(the polynomial ones follow by integration, the others are the generators G_n). Relations: (i) the Beta function <lt^n th^(2j)>; (ii) the mean value <Re H> = 0 for every
holomorphic monomial H = f^a prod L_n^(k_n) with f = ln(1 + z) = lt + i th (weight <= 7); (iii) <F'> = B[F] for the odd lt-free monomials F of weight <= 8. Solved weight by weight, exactly."""
import itertools

import sympy as sp

MUTATE = None

lt, th = sp.symbols("lt th", real=True)
pi, z3, z5, z7 = sp.symbols("pi_ z3 z5 z7", real=True)
ZETA = {2: pi**2 / 6, 3: z3, 4: pi**4 / 90, 5: z5, 6: pi**6 / 945, 7: z7}
# generators: C (B_2 = -C), D3 (A_3 = D3 - 3 z3/4), G4 = B_4 + 3 z3 th/2 (= D4), G5 = A_5 + 15 z5/16 (A_5(0) = -15 z5/16), G6 = B_6, G7 = A_7 + 63 z7/64
C, D3, G4, G5, G6, G7 = sp.symbols("C D3 G4 G5 G6 G7", real=True)
K2, P12, Q13, P13 = sp.symbols("K2 P12 Q13 P13", real=True)
GENS = [lt, th, C, D3, G4, G5, G6, G7, K2, P12, Q13, P13]
WTS = [1, 1, 2, 3, 4, 5, 6, 7, 3, 3, 4, 4]
PARS = [0, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0]
ETA = lambda n: ZETA[n] * (1 - sp.Rational(1, 2 ** (n - 1)))           # sum (-1)^(k+1)/k^n
# A_n(0) = -eta(n): A_2(0) = -pi^2/12; the constants of the generators: D3(0) = 0 means A_3 = D3 - eta(3) with eta(3) = 3 z3/4
AB = {}


def build():
    """A_n and B_n as polynomials in the generators for n = 1 .. 7 (A' = -2 B_{n-1}, B' = 2 A_{n-1}); returns dict n -> (A_n, B_n)"""
    d = {1: (-lt, -th)}
    d[2] = (th**2 - pi**2 / 12, -C)
    d[3] = (D3 - ETA(3), 2 * th**3 / 3 - pi**2 * th / 6)
    # B_4 = int 2 A_3 = D4 - 2 eta(3) th = G4 - 3 z3 th / 2 with G4' = 2 D3
    d[4] = (None, G4 - 2 * ETA(3) * th)
    # A_4 = -2 int B_3 + A_4(0), A_4(0) = -eta(4)
    d[4] = (-sp.integrate(2 * d[3][1], th) - ETA(4), d[4][1])
    # A_5 = -2 int B_4 + A_5(0): B_4' = 2 A_3 ... A_5' = -2 B_4 = -2 G4 + 4 eta3 th ; G4 is a generator: A_5 = G5 - eta(5) with G5' = -2 B_4 = -2 (G4 - 2 eta3 th)
    d[5] = (G5 - ETA(5), None)
    # B_5 = int 2 A_4 = polynomial: B_5(0) = 0
    d[5] = (d[5][0], sp.integrate(2 * d[4][0], th))
    # B_6 = G6 with G6' = 2 A_5 = 2 (G5 - eta5);  A_6 = -2 int B_5 - eta(6)
    d[6] = (-sp.integrate(2 * d[5][1], th) - ETA(6), G6)
    # A_7 = G7 - eta(7) with G7' = -2 B_6 ; B_7 = int 2 A_6
    d[7] = (G7 - ETA(7), sp.integrate(2 * d[6][0], th))
    return d


AB = build()
# derivatives of the generators (d/dtheta): lt' is not a generator derivative (it brings u); C' = 2 lt, D3' = 2 C, G4' = 2 D3, G5' = -2 B_4, G6' = 2 A_5, G7' = -2 B_6
DER = {C: 2 * lt, D3: 2 * C, G4: 2 * D3, G5: -2 * AB[4][1], G6: 2 * AB[5][0], G7: -2 * AB[6][1], th: sp.Integer(1),
       K2: lt**2, P12: -2 * lt * th, Q13: -(lt**3 - 3 * lt * th**2) / 3, P13: (3 * lt**2 * th - th**3) / 3}
# values at pi/2 (theta = pi/2: z = -1): A_n(pi/2) = sum 1/k^n = zeta(n) for n >= 2, B_n(pi/2) = 0; C(pi/2) = 0; D3(pi/2) = A_3 + eta3 = zeta3 + 3 z3/4
VAL_PI2 = {th: pi / 2, C: sp.Integer(0), D3: ZETA[3] + ETA(3), G4: sp.Integer(0) + 2 * ETA(3) * pi / 2, G5: ZETA[5] + ETA(5), G6: sp.Integer(0), G7: ZETA[7] + ETA(7),
           K2: pi**3 / 24, P12: ZETA[3], Q13: sp.Integer(0), P13: ZETA[4]}
# G4(pi/2) = B_4(pi/2) + 2 eta3 pi/2 with B_4(pi/2) = sum (-1)^k sin(k pi)/k^4 = 0


def wt(m):
    return sum(w * e for w, e in zip(WTS, m))


def par(m):
    return sum(p * e for p, e in zip(PARS, m)) % 2


def monos(w):
    out = []
    ranges = [range(0, w // WTS[i] + 1) for i in range(len(GENS))]
    for m in itertools.product(*ranges):
        if wt(m) == w and par(m) == 0:
            out.append(m)
    return out


def beta_family(wmax=7):
    a, b = sp.symbols("a b")

    def lg(x):
        return sum((-1) ** k * ZETA[k] * x**k / k for k in range(2, 8))
    ex = lg(b) - lg((b + a) / 2) - lg((b - a) / 2)
    t = sp.Symbol("t")
    e = sp.expand(ex.subs({a: a * t, b: b * t}))
    ser = sp.expand(sp.series(sp.exp(e), t, 0, wmax + 1).removeO().subs(t, 1))
    P = sp.Poly(ser, a, b)
    out = {}
    for (ja, nb), cf in P.terms():
        if ja % 2 or nb + ja > wmax:
            continue
        j = ja // 2
        m = [0] * len(GENS)
        m[0], m[1] = nb, 2 * j
        out[tuple(m)] = sp.expand((-1) ** j * sp.factorial(nb) * sp.factorial(2 * j) * cf * pi / 2)
    if MUTATE == "beta":
        k = tuple([1, 2] + [0] * (len(GENS) - 2))
        out[k] = out[k] + pi * z3 / 8
    return out


def mv_relations(w):
    f = lt + sp.I * th
    Ls = {n: AB[n][0] + sp.I * AB[n][1] for n in range(2, 8)}
    if MUTATE == "mean":
        Ls[3] = Ls[3] + z3 / 8
    Ls[8] = P12 + sp.I * (K2 - th**3 / 3)       # S_{1,2}(-z), weight 3
    Ls[9] = P13 + sp.I * Q13                    # S_{1,3}(-z), weight 4
    wts_ = {2: 2, 3: 3, 4: 4, 5: 5, 6: 6, 7: 7, 8: 3, 9: 4}
    rows = []
    for ks in itertools.product(*[range(0, w // wts_[n] + 1) for n in range(2, 10)]):
        wl = sum(wts_[n] * k for n, k in zip(range(2, 10), ks))
        a = w - wl
        if a < 0 or w == 0:
            continue
        H = f**a
        for n, k in zip(range(2, 10), ks):
            H = H * Ls[n] ** k
        rows.append((sp.expand(sp.re(sp.expand(H))), 0))
    return rows


def dpoly(F):
    return sum(sp.diff(F, g) * DER[g] for g in DER)


def ibp_relations(w):
    rows = []
    gens = [th, C, D3, G4, G5, G6, G7, K2, P12, Q13, P13]
    wts = [1, 2, 3, 4, 5, 6, 7, 3, 3, 4, 4]
    prs = [1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0]
    ranges = [range(0, (w + 1) // x + 1) for x in wts]
    for m in itertools.product(*ranges):
        if sum(x * e for x, e in zip(wts, m)) != w + 1 or sum(p * e for p, e in zip(prs, m)) % 2 != 1:
            continue
        F = sp.Mul(*[g**e for g, e in zip(gens, m)])
        dF = sp.expand(dpoly(F))
        Fpi2 = sp.Mul(*[VAL_PI2[g] ** e for g, e in zip(gens, m)])
        rows.append((dF, sp.expand(Fpi2) + (pi**2 * z3 / 5 if (MUTATE == "ibp" and len(rows) == 3) else 0)))
    return rows


def solve(wmax=7, verbose=False):
    known = dict(beta_family(wmax))
    free = {}
    allm = {w: monos(w) for w in range(wmax + 1)}
    for w in range(0, wmax + 1):
        U = allm[w]
        sym = {m: sp.Symbol("M_" + "_".join(map(str, m))) for m in U}
        eqs = mv_relations(w) + ibp_relations(w)

        def as_masters(R):
            P = sp.Poly(R, *GENS)
            out = 0
            for m, cf in P.terms():
                mk = tuple(m)
                if par(mk):
                    continue
                if mk in known:
                    out += cf * known[mk]
                elif mk in sym:
                    out += cf * sym[mk]
                elif mk in free:
                    out += cf * free[mk]
                else:
                    raise KeyError((mk, wt(mk)))
            return sp.expand(out)
        eq_list = [as_masters(R) - extra for R, extra in eqs]
        for m in U:
            if m in known:
                eq_list.append(sym[m] - known[m])
        sol = sp.solve(eq_list, list(sym.values()), dict=True)
        if not sol:
            raise RuntimeError(f"inconsistent at weight {w}")
        sol = sol[0]
        for m, s_ in sym.items():
            if s_ in sol:
                known[m] = sp.expand(sol[s_])
            else:
                free[m] = s_
        if verbose:
            print(f"  weight {w}: {len(U)} masters, {len(eqs)} relations, free {[m for m in U if m in free]}", flush=True)
    return known, free
