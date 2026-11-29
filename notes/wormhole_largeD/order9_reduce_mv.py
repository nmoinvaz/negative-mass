"""The exact system of order8_reduce_mv2.py (issue #316) extended to weight 8 (issue #378): Beta function, mean values of holomorphic monomials, integrations by parts.

Generators on theta in (0, pi/2), z = e^{2 i th}, x = -z, f = ln(1 + z) = lt + i th:
  L_n = Li_n(-z) = A_n + i B_n (n = 1 .. 8; A_n' = -2 B_{n-1}, B_n' = 2 A_{n-1}; the non-polynomial ones are the generators C, D3, G4 .. G8),
  S_{n,p}(-z) = P + i Q for the Nielsen polylogarithms of weight 3 .. 5 (S12: P12, Im = K2 - th^3/3; S13: P13, Q13; S22: P22, Q22; S14: P14, Q14; S23: P23, Q23; S32: P32, Q32),
  d/dth S_{n,p}(-z) = 2 i S_{n-1,p}(-z) (n >= 2), d/dth S_{1,p}(-z) = 2 i (-f)^p / p!.
Relations, solved weight by weight over Q with the constants pi, z3, z5, z7 as symbols:
  (i) <lt^n th^(2j)> from (pi/2) Gamma(b + 1) / (Gamma(1 + (b + a)/2) Gamma(1 + (b - a)/2));
  (ii) <Re H> = 0 for every holomorphic monomial H of f, L_2 .. L_8 and the six Nielsen functions (Cauchy on |z| = 1);
  (iii) <F'> = F(pi/2) for every odd lt-free monomial F.
The exact polynomials are dicts {exponent tuple: Fraction}; MUTATE names break one step on purpose (a --mutate=NAME of the driver)."""
import itertools
import sys
from fractions import Fraction as Fr
from math import factorial

MUTATE = None

# (name, weight, parity): parity 1 = odd under th -> -th
GEN = [("lt", 1, 0), ("th", 1, 1), ("C", 2, 1), ("D3", 3, 0), ("G4", 4, 1), ("G5", 5, 0), ("G6", 6, 1), ("G7", 7, 0), ("G8", 8, 1),
       ("K2", 3, 1), ("P12", 3, 0), ("Q13", 4, 1), ("P13", 4, 0),
       ("P22", 4, 0), ("Q22", 4, 1), ("P14", 5, 0), ("Q14", 5, 1), ("P23", 5, 0), ("Q23", 5, 1), ("P32", 5, 0), ("Q32", 5, 1)]
CONST = [("pi", 1), ("z3", 3), ("z5", 5), ("z7", 7), ("z53", 8)]
NG, NC = len(GEN), len(CONST)
NV = NG + NC
GI = {g[0]: i for i, g in enumerate(GEN)}
WT = [g[1] for g in GEN]
PAR = [g[2] for g in GEN]
CW = [c[1] for c in CONST]
# Nielsen / extra generators that only the extended system has (the weight-7 system of #316 has none of these)
NEW = {"G8", "P22", "Q22", "P14", "Q14", "P23", "Q23", "P32", "Q32"}
NEWHOLO = {"L8", "S22", "S14", "S23", "S32"}
ACT = [True] * NG                                                      # generators of the ring in use ("old": the ring of order8_reduce_mv2.py)


# ---------------------------------------------------------------- exact polynomials
def zero():
    return {}


def const(c, **kw):
    """the polynomial c * product of the named variables to the given powers"""
    e = [0] * NV
    for k, v in kw.items():
        e[var_index(k)] = v
    return {tuple(e): Fr(c)}


def var_index(name):
    if name in GI:
        return GI[name]
    for i, (n, _) in enumerate(CONST):
        if n == name:
            return NG + i
    raise KeyError(name)


def V(name):
    return const(1, **{name: 1})


def padd(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + s * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def pscale(a, c):
    c = Fr(c)
    return {k: v * c for k, v in a.items()} if c != 0 else {}


def pmul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            nv = out.get(k, 0) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def ppow(a, n):
    out = const(1)
    for _ in range(n):
        out = pmul(out, a)
    return out


def pdiff(a, i):
    out = {}
    for k, v in a.items():
        if k[i]:
            kk = list(k)
            kk[i] -= 1
            out[tuple(kk)] = v * k[i]
    return out


def pint_th(a):
    """int dth of a polynomial in th (and constants only): no other generator may appear"""
    th = GI["th"]
    out = {}
    for k, v in a.items():
        assert all(k[i] == 0 for i in range(NG) if i != th), "pint_th: not a polynomial in th"
        kk = list(k)
        kk[th] += 1
        out[tuple(kk)] = v / kk[th]
    return out


def wt_of(k):
    return sum(w * e for w, e in zip(WT, k[:NG])) + sum(w * e for w, e in zip(CW, k[NG:]))


def par_of(k):
    return sum(p * e for p, e in zip(PAR, k[:NG])) % 2


def gpart(k):
    return tuple(k[:NG])


def cpart(k):
    return tuple(k[NG:])


# ---------------------------------------------------------------- constants
def zeta_poly(n):
    """zeta(n) as a polynomial in pi, z3, z5, z7"""
    return {2: const(Fr(1, 6), pi=2), 3: V("z3"), 4: const(Fr(1, 90), pi=4), 5: V("z5"), 6: const(Fr(1, 945), pi=6), 7: V("z7"), 8: const(Fr(1, 9450), pi=8)}[n]


def eta_poly(n):
    return pscale(zeta_poly(n), 1 - Fr(1, 2 ** (n - 1)))


PI = V("pi")
LT, TH = V("lt"), V("th")


def build_ab():
    """A_n, B_n (n = 1 .. 8) as polynomials in the generators"""
    d = {1: (pscale(LT, -1), pscale(TH, -1))}
    d[2] = (padd(ppow(TH, 2), const(Fr(-1, 12), pi=2)), pscale(V("C"), -1))
    d[3] = (padd(V("D3"), eta_poly(3), -1), padd(pscale(ppow(TH, 3), Fr(2, 3)), pmul(const(Fr(-1, 6), pi=2), TH)))
    B4 = padd(V("G4"), pmul(pscale(eta_poly(3), 2), TH), -1 if MUTATE != "ab_B4" else 1)
    A4 = padd(pscale(pint_th(pscale(d[3][1], 2)), -1), eta_poly(4), -1)
    d[4] = (A4, B4)
    A5 = padd(V("G5"), eta_poly(5), -1)
    B5 = pint_th(pscale(A4, 2))
    d[5] = (A5, B5)
    A6 = padd(pscale(pint_th(pscale(B5, 2)), -1), eta_poly(6), -1)
    B6 = V("G6")
    d[6] = (A6, B6)
    A7 = padd(V("G7"), eta_poly(7), -1 if MUTATE != "ab_eta" else 1)
    B7 = pint_th(pscale(A6, 2))
    d[7] = (A7, B7)
    A8 = padd(pscale(pint_th(pscale(B7, 2)), -1), eta_poly(8), -1)
    B8 = V("G8")
    d[8] = (A8, B8)
    return d


AB = {}


def build_der():
    """d/dth of each generator (th excluded: 1) as a polynomial; lt' = -u is outside the ring and never needed"""
    lt, th = LT, TH
    K2q = padd(V("K2"), pscale(ppow(th, 3), Fr(1, 3)), -1)                 # Im S12(-z) = K2 - th^3/3
    der = {
        "th": const(1), "C": pscale(lt, 2), "D3": pscale(V("C"), 2), "G4": pscale(V("D3"), 2),
        "G5": pscale(AB[4][1], -2), "G6": pscale(AB[5][0], 2), "G7": pscale(AB[6][1], -2), "G8": pscale(AB[7][0], 2),
        "K2": ppow(lt, 2), "P12": pscale(pmul(lt, th), -2),
        "Q13": pscale(padd(ppow(lt, 3), pscale(pmul(lt, ppow(th, 2)), 3), -1), Fr(-1, 3)),
        "P13": pscale(padd(pscale(pmul(ppow(lt, 2), th), 3), ppow(th, 3), -1), Fr(1, 3)),
        "P22": pscale(K2q, -2), "Q22": pscale(V("P12"), 2),
        "P14": pscale(padd(pmul(ppow(lt, 3), th), pmul(lt, ppow(th, 3)), -1), Fr(-1, 3)),
        "Q14": pscale(padd(padd(ppow(lt, 4), pscale(pmul(ppow(lt, 2), ppow(th, 2)), 6), -1), ppow(th, 4)), Fr(1, 12)),
        "P23": pscale(V("Q13"), -2), "Q23": pscale(V("P13"), 2), "P32": pscale(V("Q22"), -2), "Q32": pscale(V("P22"), 2),
    }
    if MUTATE == "der_P22":
        der["P22"] = pscale(K2q, 2)
    if MUTATE == "der_Q14":
        der["Q14"] = pscale(der["Q14"], 2)
    return {GI[k]: v for k, v in der.items()}


DER = {}


def val_pi2():
    """the generators at theta = pi/2 (x = -z = 1): A_n = zeta(n), B_n = 0, S_{n,p}(1) = zeta(n + 1, 1^(p-1)), real"""
    z2, z3, z4, z5, z7 = zeta_poly(2), zeta_poly(3), zeta_poly(4), zeta_poly(5), zeta_poly(7)
    v = {
        "th": pscale(PI, Fr(1, 2)), "C": zero(), "D3": padd(z3, eta_poly(3)), "G4": pmul(eta_poly(3), PI),
        "G5": padd(z5, eta_poly(5)), "G6": zero(), "G7": padd(z7, eta_poly(7)), "G8": zero(),
        "K2": const(Fr(1, 24), pi=3), "P12": z3, "Q13": zero(), "P13": z4,
        "P22": const(Fr(1, 360), pi=4), "Q22": zero(), "P14": z5, "Q14": zero(),
        "P23": padd(pscale(z5, 2), pmul(z2, z3), -1), "Q23": zero(), "P32": padd(pscale(z5, 2), pmul(z2, z3), -1), "Q32": zero(),
    }
    if MUTATE == "val_P22":
        v["P22"] = const(Fr(1, 90), pi=4)
    if MUTATE == "val_P23":
        v["P23"] = padd(pscale(z5, 2), pmul(z2, z3))
    return {GI[k]: x for k, x in v.items()}


VAL = {}


# ---------------------------------------------------------------- complex polynomials
def cmul(a, b):
    return (padd(pmul(a[0], b[0]), pmul(a[1], b[1]), -1), padd(pmul(a[0], b[1]), pmul(a[1], b[0])))


def cpow(a, n):
    out = (const(1), zero())
    for _ in range(n):
        out = cmul(out, a)
    return out


def holo_gens():
    """the holomorphic building blocks of the mean-value relations: name -> (weight, complex polynomial)"""
    K2q = padd(V("K2"), pscale(ppow(TH, 3), Fr(1, 3)), -1)
    h = {"f": (1, (LT, TH))}
    for n in range(2, 9):
        h[f"L{n}"] = (n, AB[n])
    if MUTATE == "mean":
        h["L3"] = (3, (padd(AB[3][0], pscale(V("z3"), Fr(1, 8))), AB[3][1]))
    h["S12"] = (3, (V("P12"), K2q))
    h["S13"] = (4, (V("P13"), V("Q13")))
    h["S22"] = (4, (V("P22"), V("Q22")))
    h["S14"] = (5, (V("P14"), V("Q14")))
    h["S23"] = (5, (V("P23"), V("Q23")))
    h["S32"] = (5, (V("P32"), V("Q32")))
    return h


HOLO, HNAMES, HWT = {}, [], {}


def setup(mutate=None, ring="ext"):
    """(re)build the tables under the named mutation (None: nominal); ring "old" drops the generators of NEW and the holomorphic functions of NEWHOLO"""
    global MUTATE, AB, DER, VAL, HOLO, HNAMES, HWT, ACT
    MUTATE = mutate
    ACT = [ring != "old" or g[0] not in NEW for g in GEN]
    AB = build_ab()
    DER = build_der()
    VAL = val_pi2()
    HOLO = holo_gens()
    HNAMES = [n for n in HOLO if n != "f" and (ring != "old" or n not in NEWHOLO)]
    HWT = {n: HOLO[n][0] for n in HNAMES}


def holo_monomials(w, names=None):
    """exponent dicts of the non-f holomorphic factors of total weight <= w (f supplies the rest)"""
    names = names or HNAMES
    out = []

    def rec(i, left, cur):
        if i == len(names):
            out.append(dict(cur))
            return
        n = names[i]
        for k in range(0, left // HWT[n] + 1):
            if k:
                cur[n] = k
            rec(i + 1, left - k * HWT[n], cur)
            cur.pop(n, None)
    rec(0, w, {})
    return out


def mv_relation_polys(w, names=None):
    """Re H for every holomorphic monomial H of weight w (f^a times the non-f factors); the dict key says which"""
    rows = []
    for ex in holo_monomials(w, names):
        wl = sum(HWT[n] * k for n, k in ex.items())
        a = w - wl
        H = cpow(HOLO["f"][1], a)
        for n, k in ex.items():
            H = cmul(H, cpow(HOLO[n][1], k))
        key = ("f^%d" % a) + "".join("*%s^%d" % (n, k) for n, k in sorted(ex.items()))
        rows.append((key, H[0]))
    return rows


# ---------------------------------------------------------------- Beta function
def beta_family(wmax):
    """<lt^n th^(2j)> (n + 2j <= wmax): coefficients of (pi/2) exp(lg(b) - lg((b+a)/2) - lg((b-a)/2)), lg(x) = sum_{k>=2} (-1)^k zeta(k) x^k / k; dict: gens-exponent tuple -> poly"""
    # truncated bivariate series in (a, b) with polynomial (in pi, z3, ..) coefficients: {(ia, ib): poly}
    def sadd(A, B, s=1):
        out = dict(A)
        for k, v in B.items():
            nv = padd(out.get(k, {}), v, s)
            if nv:
                out[k] = nv
            else:
                out.pop(k, None)
        return out

    def smul(A, B):
        out = {}
        for (a1, b1), p1 in A.items():
            for (a2, b2), p2 in B.items():
                if a1 + a2 + b1 + b2 > wmax:
                    continue
                k = (a1 + a2, b1 + b2)
                nv = padd(out.get(k, {}), pmul(p1, p2))
                if nv:
                    out[k] = nv
                else:
                    out.pop(k, None)
        return out

    def lg_lin(ca, cb):
        """lg(ca*a + cb*b) as a series"""
        out = {}
        for k in range(2, wmax + 1):
            term = {}
            # (ca a + cb b)^k
            for i in range(k + 1):
                c = Fr(factorial(k), factorial(i) * factorial(k - i)) * Fr(ca) ** i * Fr(cb) ** (k - i)
                if c:
                    term[(i, k - i)] = pscale(const(1), c)
            coef = pscale(zeta_poly(k), Fr((-1) ** k, k))
            for kk, p in term.items():
                out[kk] = padd(out.get(kk, {}), pmul(p, coef))
        return out
    ex = sadd(sadd(lg_lin(0, 1), lg_lin(Fr(1, 2), Fr(1, 2)), -1), lg_lin(Fr(-1, 2), Fr(1, 2)), -1)
    if MUTATE == "beta":
        ex[(0, 3)] = padd(ex.get((0, 3), {}), const(Fr(1, 8), z3=1))
    # exp by Taylor series in the (a, b)-degree
    res = {(0, 0): const(1)}
    term = {(0, 0): const(1)}
    for m in range(1, wmax + 1):
        term = {k: pscale(p, Fr(1, m)) for k, p in smul(term, ex).items()}
        res = sadd(res, term)
    out = {}
    for (ja, nb), cf in res.items():
        if ja % 2 or nb + ja > wmax:
            continue
        j = ja // 2
        m = [0] * NV
        m[GI["lt"]], m[GI["th"]] = nb, 2 * j
        out[tuple(m[:NG])] = pscale(pmul(cf, PI), Fr((-1) ** j * factorial(nb) * factorial(2 * j), 2))
    return out


# ---------------------------------------------------------------- IBP
def ibp_polys(w, gens=None):
    """(dF, F(pi/2)) for the odd lt-free monomials F of weight w + 1"""
    names = gens or [g[0] for i, g in enumerate(GEN) if g[0] != "lt" and ACT[i]]
    idx = [GI[n] for n in names]
    out = []

    def rec(i, left, cur):
        if i == len(idx):
            if left == 0:
                out.append(list(cur))
            return
        wi = WT[idx[i]]
        for e in range(0, left // wi + 1):
            cur.append(e)
            rec(i + 1, left - e * wi, cur)
            cur.pop()
    rec(0, w + 1, [])
    rows = []
    for ex in out:
        if sum(PAR[i] * e for i, e in zip(idx, ex)) % 2 != 1:
            continue
        F = const(1)
        Fv = const(1)
        for i, e in zip(idx, ex):
            F = pmul(F, ppow(const(1, **{GEN[i][0]: 1}), e))
            Fv = pmul(Fv, ppow(VAL[i], e))
        dF = {}
        for i, e in zip(idx, ex):
            if not e:
                continue
            dg = pmul(pdiff(F, i), DER[i])
            dF = padd(dF, dg)
        if MUTATE == "ibp" and len(rows) == 3:
            Fv = padd(Fv, const(Fr(1, 5), pi=2, z3=1))
        rows.append((tuple(ex), dF, Fv))
    return rows


# ---------------------------------------------------------------- solve
def master_name(m):
    s = "*".join(f"{GEN[i][0]}^{e}" if e > 1 else GEN[i][0] for i, e in enumerate(m) if e)
    return s or "1"


class System:
    """the exact solution: known[m] = {(const exponents, free index or -1): Fraction}, free = list of (weight, m)"""

    def __init__(self):
        self.known = {}
        self.free = []
        self.freeidx = {}
        self.info = {}

    def value_poly(self, m):
        return self.known[m]


def gen_monomials(w):
    """exponent tuples over the generators of weight exactly w"""
    out = []

    def rec(i, left, cur):
        if i == NG:
            if left == 0:
                out.append(tuple(cur))
            return
        for e in range(0, (left // WT[i] if ACT[i] else 0) + 1):
            cur.append(e)
            rec(i + 1, left - e * WT[i], cur)
            cur.pop()
    rec(0, w, [])
    return out


def order_cols(U, lt_last=True):
    """column order for the elimination: pivots are taken from the left, so the masters preferred as free (highest lt power, then most generators) go last"""
    li = GI["lt"]
    return sorted(U, key=lambda m: (m[li], sum(1 for e in m if e), m))


def solve(wmax=8, names=None, verbose=False, mv=True, ibp=True, es=None):
    """es(w): extra relations [(tag, R, extra)] (R = extra with R a combination of weight-w masters and extra a polynomial in the constants) added at weight w"""
    S = System()
    S.eqs = {}
    beta = beta_family(wmax)
    for m, p in beta.items():
        S.known[m] = conv_const(p)
    allm = {w: [] for w in range(wmax + 1)}
    for w in range(wmax + 1):
        allm[w] = [m for m in gen_monomials(w) if sum(p * e for p, e in zip(PAR, m)) % 2 == 0]
    for w in range(0, wmax + 1):
        U = [m for m in allm[w] if m not in S.known]
        cols = order_cols(U)
        cidx = {m: i for i, m in enumerate(cols)}
        eqs = []
        if mv and w > 0:
            for key, R in mv_relation_polys(w, names):
                eqs.append(("MV " + key, R, zero()))
        if ibp:
            for ex, dF, Fv in ibp_polys(w):
                eqs.append(("IBP", dF, Fv))
        if es is not None and w > 0:
            eqs += es(w)
        S.eqs[w] = eqs
        rows = []
        for tag, R, extra in eqs:
            row, rhs = {}, {}
            for k, v in R.items():
                assert wt_of(k) == w, (tag, k, wt_of(k), w)
                assert par_of(k) == 0
                m = gpart(k)
                c = cpart(k)
                if m in cidx:
                    assert not any(c), (tag, k)
                    row[cidx[m]] = row.get(cidx[m], 0) + v
                else:
                    for (c2, fi), v2 in S.known[m].items():
                        key = (tuple(x + y for x, y in zip(c, c2)), fi)
                        rhs[key] = rhs.get(key, 0) - v * v2
            for k, v in extra.items():
                assert wt_of(k) == w + (1 if tag == "IBP" else 0) or True
                key = (cpart(k), -1)
                rhs[key] = rhs.get(key, 0) + v
            rows.append((tag, row, rhs))
        piv, nin = rref(rows)
        S.info[w] = {"unknowns": len(cols), "relations": len(rows), "rank": len(piv)}
        pivcols = {pc for pc, _, _ in piv}
        for j, m in enumerate(cols):
            if j not in pivcols:
                S.freeidx[m] = len(S.free)
                S.free.append((w, m))
        for pc, pr, prhs in piv:
            val = {k: v for k, v in prhs.items() if v}
            for k, cf in pr.items():
                if k == pc:
                    continue
                key = ((0,) * NC, S.freeidx[cols[k]])
                val[key] = val.get(key, 0) - cf
            S.known[cols[pc]] = {k: v for k, v in val.items() if v}
        for m in cols:
            if m in S.freeidx:
                S.known[m] = {((0,) * NC, S.freeidx[m]): Fr(1)}
        if verbose:
            fr = [master_name(m) for m in cols if m in S.freeidx]
            print(f"  weight {w}: {len(cols)} masters, {len(rows)} relations, rank {len(piv)}, free {len(fr)}: {fr}", flush=True)
        S.info[w]["free"] = [master_name(m) for m in cols if m in S.freeidx]
        S.info[w]["determined"] = len(cols) - len(S.info[w]["free"])
        S.info[w]["inconsistent"] = nin
    return S


def conv_const(p):
    """a polynomial in the constants only (generator exponents zero) as {(const exps, -1): Fraction}"""
    out = {}
    for k, v in p.items():
        assert not any(k[:NG]), k
        out[(cpart(k), -1)] = v
    return out


def rref(rows):
    """exact Gaussian elimination; rows are (tag, {col: Fraction}, {key: Fraction}); returns reduced pivot rows [(col, row, rhs)] and the number of rows found inconsistent"""
    piv = []
    bad = 0
    for tag, r, rhs in rows:
        r = {k: v for k, v in r.items() if v != 0}
        rhs = dict(rhs)
        for pc, pr, prhs in piv:
            if pc in r:
                f = r[pc]
                for k, v in pr.items():
                    nv = r.get(k, 0) - f * v
                    if nv == 0:
                        r.pop(k, None)
                    else:
                        r[k] = nv
                for k, v in prhs.items():
                    nv = rhs.get(k, 0) - f * v
                    if nv == 0:
                        rhs.pop(k, None)
                    else:
                        rhs[k] = nv
        if not r:
            rhs = {k: v for k, v in rhs.items() if v != 0}
            if rhs:
                bad += 1
                raise RuntimeError(f"inconsistent relation {tag}: {dict(list(rhs.items())[:3])}")
            continue
        pc = min(r)
        f = r[pc]
        r = {k: v / f for k, v in r.items()}
        rhs = {k: v / f for k, v in rhs.items()}
        new = []
        for qc, qr, qrhs in piv:
            if pc in qr:
                g = qr[pc]
                for k, v in r.items():
                    nv = qr.get(k, 0) - g * v
                    if nv == 0:
                        qr.pop(k, None)
                    else:
                        qr[k] = nv
                for k, v in rhs.items():
                    nv = qrhs.get(k, 0) - g * v
                    if nv == 0:
                        qrhs.pop(k, None)
                    else:
                        qrhs[k] = nv
            new.append((qc, qr, qrhs))
        piv = new + [(pc, r, rhs)]
    return piv, bad


# ---------------------------------------------------------------- output helpers
def to_sympy(val, free_syms=None):
    """a stored master value as a sympy expression in pi_, z3, z5, z7 and the free symbols"""
    import sympy as sp
    pi_, z3, z5, z7, z53 = sp.symbols("pi_ z3 z5 z7 z53", real=True)
    cs = [pi_, z3, z5, z7, z53]
    out = 0
    for (ce, fi), v in val.items():
        t = sp.Rational(v.numerator, v.denominator)
        for c, e in zip(cs, ce):
            t *= c**e
        if fi >= 0:
            t *= free_syms[fi]
        out += t
    return sp.expand(out)


def main(argv):
    wmax, mut = 8, None
    for a in argv:
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
        if a.startswith("--wmax="):
            wmax = int(a.split("=", 1)[1])
    setup(mut)
    S = solve(wmax, verbose=True)
    print("free:", [(w, master_name(m)) for w, m in S.free])


setup(None)

if __name__ == "__main__":
    main(sys.argv[1:])
