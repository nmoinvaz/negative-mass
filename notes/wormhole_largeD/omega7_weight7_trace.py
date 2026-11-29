#!/usr/bin/env python3
"""#415: trace the two weight-7 masters that the extended ring of #378 determines.

Targets: <lt^3 th K2> and <lt^4 P12> from <lt^4 D3> and <lt^4 th C>.  <f> = int_0^{pi/2} f dth.

The relations are typed by hand below (derivative table, endpoint values, Beta moments, holomorphic
blocks, ten old-ring rows and their multipliers, six rows of the extended ring).  Every typed object is
compared with the solver (order9_reduce_mv.py) exactly, and every relation is checked in exact
arithmetic (sympy) and numerically.  `--mutate=NAME` changes one typed coefficient.

    python3 omega7_weight7_trace.py [--mutate=NAME] [--raw=DIR_WITH_masters_145.json]
Exit status 1 when a check fails.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import order9_reduce_mv as X  # noqa: E402

MUT = None
RAW = os.path.expanduser("~/Source/negative-mass-raw/I378-mac")
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]
    elif a.startswith("--raw="):
        RAW = os.path.expanduser(a.split("=", 1)[1])
KNOWN_MUT = {"der_C", "G_coef", "end_P12_0", "beta_lt4", "beta_lt2th2", "row_scale", "lam", "cE", "holo_L4",
             "target_const", "closed377", "N1_coef", "der_Q23"}
if MUT is not None and MUT not in KNOWN_MUT:
    sys.exit(f"unknown mutation {MUT}")


def mu(name, nominal, mutated):
    return mutated if MUT == name else nominal


RESULTS = []


def check(cid, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {detail}", flush=True)


# ------------------------------------------------------------------ symbols and converters
R = dict(real=True)
GN = [g[0] for g in X.GEN]
GS = [sp.Symbol(n, **R) for n in GN]
SYM = dict(zip(GN, GS))
pi_, z3, z5, z7, z53 = sp.symbols("pi_ z3 z5 z7 z53", real=True)
lt, th, C, D3, G4, K2, P12 = (SYM[n] for n in ("lt", "th", "C", "D3", "G4", "K2", "P12"))
P13, Q14, Q23 = SYM["P13"], SYM["Q14"], SYM["Q23"]
CS = [pi_, z3, z5, z7, z53]
NG = X.NG
RAT = sp.Rational


def pexpr(P):
    """a solver polynomial as a sympy expression in the generator and constant symbols"""
    out = 0
    for k, v in P.items():
        t = RAT(v.numerator, v.denominator)
        for i, e in enumerate(k):
            if e:
                t *= (GS + CS)[i] ** e
        out += t
    return sp.expand(out)


def mname(exps):
    return X.master_name(tuple(exps))


def msym(exps):
    return sp.Symbol(mname(exps), real=True)


def val(expr, S, beta, wtop=7):
    """<expr> with every monomial of weight < wtop or in the Beta family replaced by its solver value; the
    other weight-wtop monomials stay symbols named by master_name"""
    P = sp.Poly(sp.expand(expr), *GS)
    out = 0
    for exps, coef in P.terms():
        w = sum(X.WT[i] * e for i, e in enumerate(exps))
        if w == wtop and exps not in beta:
            out += coef * msym(exps)
        else:
            out += coef * X.to_sympy(S.known[exps])
    return sp.expand(out)


def valfull(expr, S):
    """<expr> in the free masters of S: every monomial replaced by the solver's value"""
    syms = [sp.Symbol(mname(m), real=True) for _, m in S.free]
    P = sp.Poly(sp.expand(expr), *GS)
    out = 0
    for exps, coef in P.terms():
        out += coef * X.to_sympy(S.known[exps], syms)
    return sp.expand(out)


# ------------------------------------------------------------------ typed data
# derivative table of the generators used (lt' is never needed: F has no lt in the IBP rows)
DERt = {th: sp.Integer(1), C: 2 * lt, D3: 2 * C, G4: 2 * D3, K2: lt**2, P12: -2 * lt * th}
DERt[C] = mu("der_C", 2 * lt, 3 * lt)
DERt[Q14] = (lt**4 - 6 * lt**2 * th**2 + th**4) / 12
DERt[Q23] = mu("der_Q23", 2 * P13, 3 * P13)
# generators at theta = pi/2 (x = 1) and at theta = 0 (x = -1)
VAL_HALF = {th: pi_ / 2, C: sp.Integer(0), D3: RAT(7, 4) * z3, G4: RAT(3, 4) * pi_ * z3, K2: pi_**3 / 24, P12: z3,
            Q14: sp.Integer(0), Q23: sp.Integer(0)}
P12_AT_0 = mu("end_P12_0", z3 / 8, z3 / 4)
# G = th C + P12 - D3/2
G = th * C + P12 - mu("G_coef", RAT(1, 2), RAT(1, 3)) * D3
# Beta moments <lt^4>, <lt^2 th^2>, <th^4>
BETA_T = {"lt^4": mu("beta_lt4", RAT(19, 480), RAT(17, 480)) * pi_**5,
          "lt^2*th^2": mu("beta_lt2th2", RAT(11, 1440), RAT(13, 1440)) * pi_**5,
          "th^4": pi_**5 / 160}
# holomorphic blocks (re, im): f = lt + i th, L2, L4, S12
A4T = -th**4 / 3 + mu("holo_L4", RAT(1, 6), RAT(1, 5)) * pi_**2 * th**2 - 7 * pi_**4 / 720
HOLO_T = {"f": (lt, th), "L2": (th**2 - pi_**2 / 12, -C), "L4": (A4T, G4 - RAT(3, 2) * z3 * th),
          "S12": (P12, K2 - th**3 / 3)}


def cpowt(a, n):
    out = (sp.Integer(1), sp.Integer(0))
    for _ in range(n):
        out = (sp.expand(out[0] * a[0] - out[1] * a[1]), sp.expand(out[0] * a[1] + out[1] * a[0]))
    return out


def cmult(a, b):
    return (sp.expand(a[0] * b[0] - a[1] * b[1]), sp.expand(a[0] * b[1] + a[1] * b[0]))


# the four mean-value rows of the certificate: Re H = 0 (key, factors)
MV_T = {"f^4*S12^1": [("f", 4), ("S12", 1)], "f^3*L4^1": [("f", 3), ("L4", 1)],
        "f^0*L4^1*S12^1": [("L4", 1), ("S12", 1)], "f^5*L2^1": [("f", 5), ("L2", 1)]}
# the six IBP rows of the certificate: <F'> = F(pi/2)
IBP_T = {"th*G4*K2": th * G4 * K2, "th^2*D3*K2": th**2 * D3 * K2, "th^3*C*K2": th**3 * C * K2,
         "th^4*G4": th**4 * G4, "th^5*P12": th**5 * P12, "th^5*D3": th**5 * D3}
# multipliers of the ten rows
LAM = {"MV f^4*S12^1": RAT(-1, 6), "MV f^3*L4^1": RAT(1, 6), "MV f^0*L4^1*S12^1": RAT(1, 2),
       "MV f^5*L2^1": RAT(-1, 15), "IBP th*G4*K2": RAT(1, 2), "IBP th^2*D3*K2": RAT(-1, 2),
       "IBP th^3*C*K2": RAT(1, 3), "IBP th^4*G4": RAT(-1, 12),
       "IBP th^5*P12": mu("lam", RAT(1, 15), RAT(1, 16)), "IBP th^5*D3": RAT(1, 30)}
# the six IBP rows of the extended ring
IBP_E = {"th*C*Q23": th * C * Q23, "P12*Q23": P12 * Q23, "D3*Q23": D3 * Q23,
         "th*C*Q14": th * C * Q14, "P12*Q14": P12 * Q14, "D3*Q14": D3 * Q14}
CE = -3 * pi_ * z7 + pi_**3 * z5 / 12 + mu("cE", RAT(47, 11520), RAT(46, 11520)) * pi_**5 * z3
# the relations written by hand
f0, f1, f2, f3 = (sp.Symbol(n, real=True) for n in ("lt^3*th*K2", "lt^4*P12", "lt^4*D3", "lt^4*th*C"))
REL_B = f1 - (f2 / 2 - f3 + RAT(19, 3840) * pi_**5 * z3)
CCONST = -RAT(9, 2) * pi_ * z7 + pi_**3 * z5 / 8 + RAT(3, 640) * pi_**5 * z3
REL_C = f0 - (f1 / 4 + f3 / 2 + CCONST)
REL_A = f0 - (f2 / 8 + f3 / 4 - RAT(9, 2) * pi_ * z7 + pi_**3 * z5 / 8
              + mu("target_const", RAT(91, 15360), RAT(90, 15360)) * pi_**5 * z3)
# #377's closed forms (omega6_masters.md, table "Result")
CLOSED377 = {
    f2: pi_ * (-43 * pi_**4 * z3 + 48 * pi_**2 * z5 + 7560 * z7) / 384,
    f3: pi_ * (-43 * pi_**4 * z3 - 20 * pi_**2 * z5 + 5400 * z7) / 320,
    f0: pi_ * (-16 * pi_**4 * z3 + 48 * pi_**2 * z5 + mu("closed377", 837, 838) * z7) / 384,
    f1: pi_ * (8 * pi_**4 * z3 + 12 * pi_**2 * z5 - 675 * z7) / 96,
}


def zero(e):
    return sp.expand(e) == 0


def dF(F):
    return sp.expand(sum(sp.diff(F, g) * d for g, d in DERt.items()))


def mono_expr(m):
    out = 1
    for i, e in enumerate(m):
        if e:
            out *= GS[i] ** e
    return out


# ------------------------------------------------------------------ the solver, both rings
t0 = time.time()
X.setup(None, ring="old")
S_old = X.solve(7)
BETA = set(X.beta_family(7))
free_old = [sp.Symbol(mname(m), real=True) for _, m in S_old.free]
MV_S = {k: pexpr(P) for k, P in X.mv_relation_polys(7)}
names_old = [g[0] for i, g in enumerate(X.GEN) if g[0] != "lt" and X.ACT[i]]
IBP_S = {}
for ex, dFp, Fv in X.ibp_polys(7):
    IBP_S["*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(names_old, ex) if e)] = (pexpr(dFp), pexpr(Fv))
DER_OLD = {n: pexpr(X.DER[X.GI[n]]) for n in ("C", "D3", "G4", "K2", "P12")}
HOLO_OLD = {n: tuple(pexpr(p) for p in X.HOLO[n][1]) for n in ("f", "L2", "L4", "S12")}
VAL_OLD = {n: pexpr(X.VAL[X.GI[n]]) for n in ("th", "C", "D3", "G4", "K2", "P12")}
X.setup(None, ring="ext")
S_ext = X.solve(7)
free_ext = [sp.Symbol(mname(m), real=True) for _, m in S_ext.free]
names_ext = [g[0] for i, g in enumerate(X.GEN) if g[0] != "lt" and X.ACT[i]]
IBP_X = {}
for ex, dFp, Fv in X.ibp_polys(7):
    IBP_X["*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(names_ext, ex) if e)] = (pexpr(dFp), pexpr(Fv))
DER_EXT = {n: pexpr(X.DER[X.GI[n]]) for n in ("Q14", "Q23")}
VAL_EXT = {n: pexpr(X.VAL[X.GI[n]]) for n in ("Q14", "Q23")}
print(f"# solvers built in {time.time() - t0:.1f} s; free at weight 7: old {[str(s) for s in free_old]}, "
      f"extended {[str(s) for s in free_ext]}", flush=True)

# ------------------------------------------------------------------ D: derivative table, identity G = zeta(3)/8
ok = all(zero(DERt[SYM[n]] - DER_OLD[n]) for n in ("C", "D3", "G4", "K2", "P12")) and zero(DERt[th] - 1)
ok = ok and all(zero(DERt[SYM[n]] - DER_EXT[n]) for n in ("Q14", "Q23"))
check("D1", ok, "typed derivatives of th, C, D3, G4, K2, P12, Q14, Q23 equal the solver's table (exact)")
check("D2", zero(dF(G)), f"G = th C + P12 - D3/2: G' = {dF(G)} by the typed table")
ok = all(zero(VAL_HALF[SYM[n]] - VAL_OLD[n]) for n in ("th", "C", "D3", "G4", "K2", "P12"))
ok = ok and all(zero(VAL_HALF[SYM[n]] - VAL_EXT[n]) for n in ("Q14", "Q23"))
check("D3a", ok, "typed values at pi/2 equal the solver's (exact)")
G_half = sp.expand(G.subs({th: VAL_HALF[th], C: VAL_HALF[C], P12: VAL_HALF[P12], D3: VAL_HALF[D3]}))
G_zero = sp.expand(G.subs({th: 0, C: 0, P12: P12_AT_0, D3: 0}))
check("D3b", zero(G_half - z3 / 8) and zero(G_zero - z3 / 8), f"G(pi/2) = {G_half}, G(0) = {G_zero}, both zeta(3)/8")

mp.mp.dps = 120
MPC = {pi_: mp.pi, z3: mp.zeta(3), z5: mp.zeta(5), z7: mp.zeta(7), z53: mp.zeta(5) * 0}


def S12n(z):
    return -mp.polylog(3, 1 - z) + mp.log(1 - z) * mp.polylog(2, 1 - z) + mp.log(z) * mp.log(1 - z) ** 2 / 2 + mp.zeta(3)


tt = mp.mpf("0.7")
zz = -mp.e ** (2j * tt)
d_def = abs(mp.quad(lambda u: mp.log(1 - zz * u) ** 2 / u, [0, 1]) / 2 - S12n(zz))
mx = 0
for t in ("0.3", "0.7", "1.1", "1.4"):
    t = mp.mpf(t)
    Cn = mp.clsin(2, mp.pi - 2 * t)
    Dn = mp.clcos(3, mp.pi - 2 * t) + mp.mpf(3) / 4 * mp.zeta(3)
    gn = t * Cn + S12n(-mp.e ** (2j * t)).real - Dn / 2 if MUT != "G_coef" else t * Cn + S12n(-mp.e ** (2j * t)).real - Dn / 3
    mx = max(mx, abs(gn - mp.zeta(3) / 8))
check("D4", d_def < mp.mpf(10) ** -100 and mx < mp.mpf(10) ** -100,
      f"|G - zeta(3)/8| <= {mp.nstr(mx, 3)} at th = 0.3, 0.7, 1.1, 1.4 from the definitions (Clausen, "
      f"S12 by its Nielsen form; form vs integral definition {mp.nstr(d_def, 3)}), 120 digits")

# ------------------------------------------------------------------ B: Beta moments
ok = True
for nm, expr in BETA_T.items():
    m = [0] * NG
    for part in nm.split("*"):
        g, e = part.split("^")
        m[X.GI[g]] = int(e)
    assert mname(tuple(m)) == nm
    ok = ok and zero(expr - X.to_sympy(S_old.known[tuple(m)]))
check("B1", ok, "typed <lt^4>, <lt^2 th^2>, <th^4> equal the solver's Beta table (exact)")


def lt_s(s):
    return mp.log(2 * mp.sin(s))


# integrals over s = pi/2 - th, so that cos th = sin s is accurate at the endpoint
mp.mp.dps = 120
q_lt4 = mp.quad(lambda s: lt_s(s) ** 4, [0, mp.pi / 2])
q_lt2th2 = mp.quad(lambda s: lt_s(s) ** 2 * (mp.pi / 2 - s) ** 2, [0, mp.pi / 2])
q_th4 = mp.quad(lambda s: (mp.pi / 2 - s) ** 4, [0, mp.pi / 2])
ev = lambda e: sp.N(e.subs({pi_: sp.pi, z3: sp.zeta(3)}), 130)
dd = [abs(q - mp.mpf(str(ev(BETA_T[k])))) for q, k in ((q_lt4, "lt^4"), (q_lt2th2, "lt^2*th^2"), (q_th4, "th^4"))]
check("B2", max(dd) < mp.mpf(10) ** -100, f"mp.quad of the three integrals vs the typed closed forms: <= {mp.nstr(max(dd), 3)} (120 digits)")

# ------------------------------------------------------------------ H, R1: holomorphic blocks and the ten rows
ok = all(zero(HOLO_T[n][0] - HOLO_OLD[n][0]) and zero(HOLO_T[n][1] - HOLO_OLD[n][1]) for n in HOLO_T)
check("H1", ok, "typed f, L2, L4, S12 (re, im) equal the solver's holomorphic blocks (exact)")

typed_rows = {}
for key, facs in MV_T.items():
    H = (sp.Integer(1), sp.Integer(0))
    for n, k in facs:
        H = cmult(H, cpowt(HOLO_T[n], k))
    typed_rows["MV " + key] = (H[0], sp.Integer(0))
for key, F in IBP_T.items():
    typed_rows["IBP " + key] = (dF(F), sp.expand(F.subs({g: VAL_HALF[g] for g in F.free_symbols if g in VAL_HALF})))
if MUT == "row_scale":
    typed_rows["IBP th^5*D3"] = (2 * typed_rows["IBP th^5*D3"][0], typed_rows["IBP th^5*D3"][1])
bad = []
for tag, (L, r) in typed_rows.items():
    kind, key = tag.split(" ", 1)
    if kind == "MV":
        sL, sr = MV_S[key], sp.Integer(0)
    else:
        sL, sr = IBP_S[key]
    if not (zero(L - sL) and zero(r - sr)):
        bad.append(tag)
check("R1", not bad, f"the 10 typed rows (4 mean value, 6 IBP) equal the solver's rows (exact){'; differ: ' + str(bad) if bad else ''}")

# ------------------------------------------------------------------ R2: the certificate
M = lambda e: val(e, S_old, BETA)
Z = 0
for tag, lam in LAM.items():
    L, r = typed_rows[tag]
    Z += lam * (M(L) - r)
EXPR_E = lt**2 * th**2 * G                         # <lt^2 th^2 G>, weight 7
m_f0 = tuple(3 if i == X.GI["lt"] else (1 if i == X.GI["th"] else (1 if i == X.GI["K2"] else 0)) for i in range(NG))
m_f1 = tuple(4 if i == X.GI["lt"] else (1 if i == X.GI["P12"] else 0) for i in range(NG))
m_f2 = tuple(4 if i == X.GI["lt"] else (1 if i == X.GI["D3"] else 0) for i in range(NG))
m_f3 = tuple(4 if i == X.GI["lt"] else (1 if i == X.GI["th"] else (1 if i == X.GI["C"] else 0)) for i in range(NG))
assert [mname(m) for m in (m_f0, m_f1, m_f2, m_f3)] == [str(f) for f in (f0, f1, f2, f3)]
T_LHS = sp.expand(EXPR_E + RAT(2, 3) * mono_expr(m_f0) - RAT(1, 6) * mono_expr(m_f1) - RAT(1, 3) * mono_expr(m_f3))
resid = sp.expand(Z - (M(T_LHS) - CE))
check("R2", zero(resid), "sum of the 10 rows with the typed multipliers = <lt^2 th^2 G> + 2/3 f0 - 1/6 f1 - 1/3 f3 - cE "
      f"(exact; residual {resid})")

# ------------------------------------------------------------------ R3: the hand algebra
E_lt4 = f3 + f1 - f2 / 2                              # <lt^4 G> from the monomials
E_lt2th2 = CE - RAT(2, 3) * f0 + RAT(1, 6) * f1 + RAT(1, 3) * f3   # <lt^2 th^2 G> from R2
eqB = sp.Eq(E_lt4, z3 / 8 * BETA_T["lt^4"])
eqC = sp.Eq(E_lt2th2, z3 / 8 * BETA_T["lt^2*th^2"])
sol = sp.solve([eqB, eqC], [f0, f1], dict=True)[0]
dB = sp.expand(sol[f1] - sp.solve(REL_B, f1)[0])
dC = sp.expand(sp.solve(REL_C, f0)[0].subs(f1, sol[f1]) - sol[f0])
dA = sp.expand(sp.solve(REL_A, f0)[0] - sol[f0])
check("R3", zero(dB) and zero(dC) and zero(dA),
      "G = zeta(3)/8 times lt^4 and lt^2 th^2 with the certificate: solving for f0, f1 gives the typed B, C and A (exact; "
      f"differences {dB}, {dC}, {dA})")

# ------------------------------------------------------------------ R4: the extended ring's solution
ok_ext = True
for f, rel in ((f0, REL_A), (f1, REL_B)):
    m = {f0: m_f0, f1: m_f1}[f]
    ext = X.to_sympy(S_ext.known[m], free_ext)
    ok_ext = ok_ext and zero(ext - sp.solve(rel, f)[0])
check("R4", ok_ext, "the extended ring's S.known for lt^3 th K2 and lt^4 P12 equals the typed A and B (exact); "
      f"free there: {[str(s) for s in free_ext]}")

# ------------------------------------------------------------------ R5: #377's closed forms
subs = {f: v for f, v in CLOSED377.items()}
dA5 = sp.expand(REL_A.subs(subs))
dB5 = sp.expand(REL_B.subs(subs))
dC5 = sp.expand(REL_C.subs(subs))
check("R5", zero(dA5) and zero(dB5) and zero(dC5),
      "with #377's four closed forms the typed A, B and C are identities (exact; residuals "
      f"{dA5}, {dB5}, {dC5})")

# ------------------------------------------------------------------ R6: numerics against masters_145.json
J = json.load(open(os.path.join(RAW, "masters_145.json")))
mp.mp.dps = 140
MPC = {pi_: mp.pi, z3: mp.zeta(3), z5: mp.zeta(5), z7: mp.zeta(7), z53: mp.zeta(5) * 0}
JV = {k: mp.mpf(v) for k, v in J.items() if not k.startswith("_")}


def numeval(expr):
    """expr in generator symbols (monomials looked up in the JSON) and constants"""
    P = sp.Poly(sp.expand(expr), *GS)
    tot = mp.mpf(0)
    for exps, coef in P.terms():
        c = sp.lambdify(CS, coef, "mpmath")(*[MPC[s] for s in CS])
        tot += c * JV[mname(exps)]
    return tot


def numsym(expr):
    """expr in master symbols and constants"""
    syms = sorted(expr.free_symbols - set(CS), key=str)
    fn = sp.lambdify(syms + CS, expr, "mpmath")
    return fn(*[JV[str(s)] for s in syms], *[MPC[s] for s in CS])


bad, worst = [], mp.mpf(0)
for tag, (L, r) in typed_rows.items():
    res = abs(numeval(L) - sp.lambdify(CS, r, "mpmath")(*[MPC[s] for s in CS]))
    worst = max(worst, res)
    if res > mp.mpf(10) ** -100:
        bad.append(tag)
check("R6a", not bad, f"the 10 typed rows against masters_145.json: largest residual {mp.nstr(worst, 3)}"
      f"{'; fail: ' + str(bad) if bad else ''}")
rb = {n: abs(numsym(rel)) for n, rel in (("A", REL_A), ("B", REL_B), ("C", REL_C))}
re_lt2th2 = abs(numeval(EXPR_E) - mp.zeta(3) / 8 * mp.mpf(str(ev(BETA_T["lt^2*th^2"]))))
check("R6b", max(rb.values()) < mp.mpf(10) ** -100 and re_lt2th2 < mp.mpf(10) ** -100,
      f"A, B, C against masters_145.json: residuals {', '.join(f'{k} {mp.nstr(v, 3)}' for k, v in rb.items())}; "
      f"<lt^2 th^2 G> - (zeta(3)/8)<lt^2 th^2>: {mp.nstr(re_lt2th2, 3)}")

# ------------------------------------------------------------------ N: the six rows of the extended ring
bad = []
for key, F in IBP_E.items():
    L = dF(F)
    r = sp.expand(F.subs({g: VAL_HALF[g] for g in F.free_symbols if g in VAL_HALF}))
    sL, sr = IBP_X[key]
    if not (zero(L - sL) and zero(r - sr)):
        bad.append(key)
check("N1", not bad, f"the six typed rows F = (th C | P12 | D3) x (Q23 | Q14) equal the solver's (exact){'; differ: ' + str(bad) if bad else ''}")
# the combination 1, 1, -1/2 of the three rows of a family is <Q' G> = [Q G]
cQ14 = mu("N1_coef", RAT(1, 2), RAT(1, 3))
N14 = sp.expand(dF(th * C * Q14) + dF(P12 * Q14) - cQ14 * dF(D3 * Q14) - DERt[Q14] * G)
N23 = sp.expand(dF(th * C * Q23) + dF(P12 * Q23) - RAT(1, 2) * dF(D3 * Q23) - DERt[Q23] * G)
check("N2", zero(N14) and zero(N23), f"rows (1, 1, -1/2) of each family sum to Q' G with G' = 0 (exact; residuals {N14}, {N23})")
# old-ring values of the three <h G> and of <P13 G>, then the two relations of the extended ring
Ev = lambda h: valfull(h * G, S_old)
n1 = Ev(lt**4 - 6 * lt**2 * th**2 + th**4)
n2 = Ev(P13)
syms_old = {str(s): s for s in free_old}
sol_n = sp.solve([n1, n2], [syms_old[str(f0)], syms_old[str(f2)]], dict=True)
okn = len(sol_n) == 1
if okn:
    s0 = sol_n[0]
    a_n = sp.expand(s0[syms_old[str(f0)]] - sp.solve(REL_A, f0)[0].subs({f2: syms_old[str(f2)], f3: syms_old[str(f3)]}))
    okn = okn and zero(a_n)
# N1 alone gives A (f1 drops out), N2 alone gives C
rel_n1 = sp.solve(n1, syms_old[str(f0)])[0]
rel_n2 = sp.solve(n2, syms_old[str(f0)])[0]
cA = sp.expand(rel_n1 - sp.solve(REL_A, f0)[0].subs({f2: syms_old[str(f2)], f3: syms_old[str(f3)]}))
cC = sp.expand(rel_n2 - sp.solve(REL_C, f0)[0].subs({f1: syms_old[str(f1)], f3: syms_old[str(f3)]}))
check("N3", zero(cA) and zero(cC),
      "rows N1 = <Re f^4 G> = 0 and N2 = <P13 G> = 0 with the old ring's values give A and C (exact; "
      f"differences {cA}, {cC}); f1 drops out of N1")
# numerics of the two combinations
bn = (abs(numeval(sp.expand((lt**4 - 6 * lt**2 * th**2 + th**4) * G))), abs(numeval(sp.expand(P13 * G))))
check("N4", max(bn) < mp.mpf(10) ** -100, f"<(lt^4 - 6 lt^2 th^2 + th^4) G> and <P13 G> against masters_145.json: {mp.nstr(bn[0], 3)}, {mp.nstr(bn[1], 3)}")
worst, bad = mp.mpf(0), []
for key, F in IBP_E.items():
    rhs = sp.expand(F.subs({g: VAL_HALF[g] for g in F.free_symbols if g in VAL_HALF}))
    res = abs(numeval(dF(F)) - sp.lambdify(CS, rhs, "mpmath")(*[MPC[c] for c in CS]))
    worst = max(worst, res)
    if res > mp.mpf(10) ** -100:
        bad.append(key)
check("N6", not bad, f"the six typed rows of the extended ring against masters_145.json: largest residual {mp.nstr(worst, 3)}"
      f"{'; fail: ' + str(bad) if bad else ''}")
# rank: the old ring with B and C leaves exactly the two masters of the extended ring free
rows_BC = sp.Matrix([[sp.diff(rel, s) for s in (f0, f1, f2, f3)] for rel in (REL_A, REL_B)])
check("N5", rows_BC.rank() == 2 and [str(s) for s in free_ext] == ["lt^4*D3", "lt^4*th*C"],
      "the typed A and B are independent, so with them the old ring's four free masters reduce to the extended ring's two")

# ------------------------------------------------------------------ R7: direct quadrature of the definitions
mp.mp.dps = 36
zeta3 = mp.zeta(3)


def Cn(t):
    return mp.clsin(2, mp.pi - 2 * t)


def D3n(t):
    return mp.clcos(3, mp.pi - 2 * t) + mp.mpf(3) / 4 * zeta3


def P12n(t):
    return S12n(-mp.e ** (2j * t)).real


def K2n(t):
    return mp.quad(lambda u: mp.log(2 * mp.cos(u)) ** 2, [0, t])


def integ(fn):
    return mp.quad(lambda s: fn(mp.pi / 2 - s), [0, mp.pi / 4, mp.pi / 2])


def ltt(t):
    return mp.log(2 * mp.sin(mp.pi / 2 - t))


t1 = time.time()
q2 = integ(lambda t: ltt(t) ** 4 * D3n(t))
q3 = integ(lambda t: ltt(t) ** 4 * t * Cn(t))
q1 = integ(lambda t: ltt(t) ** 4 * P12n(t))
q0 = integ(lambda t: ltt(t) ** 3 * t * K2n(t))
vals = {f0: q0, f1: q1, f2: q2, f3: q3}


def evalrel(rel):
    return rel.subs({pi_: sp.pi, z3: sp.zeta(3), z5: sp.zeta(5), z7: sp.zeta(7)}).subs(
        {f: sp.Float(str(v), 40) for f, v in vals.items()})


rq = {n: abs(sp.N(evalrel(rel), 40)) for n, rel in (("A", REL_A), ("B", REL_B), ("C", REL_C))}
check("R7", max(rq.values()) < 1e-28, "direct quadrature of the definitions of the four masters (36 digits, no solver, "
      f"no JSON): residuals of A, B, C {', '.join(f'{k} {float(v):.2e}' for k, v in rq.items())}; {time.time() - t1:.0f} s")

# ------------------------------------------------------------------ trace: the typed objects, as the note quotes them
print("TRACE derivatives:", {str(g): str(d) for g, d in DERt.items()})
print(f"TRACE G = {G}; G' = {dF(G)}; G(pi/2) = {G_half}; G(0) = {G_zero}")
for nm, ex in BETA_T.items():
    print(f"TRACE Beta <{nm}> = {ex}")
for tag, (L, r) in typed_rows.items():
    print(f"TRACE row {tag}: lambda = {LAM[tag]}; <{L}> = {r}")
for key, F in IBP_E.items():
    print(f"TRACE row IBP {key}: <{dF(F)}> = {sp.expand(F.subs({g: VAL_HALF[g] for g in F.free_symbols if g in VAL_HALF}))}")
print(f"TRACE <lt^4 G> = {E_lt4}")
print(f"TRACE <lt^2 th^2 G> = {E_lt2th2}")
print(f"TRACE N1 = <(lt^4 - 6 lt^2 th^2 + th^4) G> = {n1}")
print(f"TRACE N2 = <P13 G> = {n2}")
for nm, rel, var in (("A", REL_A, f0), ("B", REL_B, f1), ("C", REL_C, f0)):
    print(f"TRACE {nm}: {var} = {sp.solve(rel, var)[0]}")

# ------------------------------------------------------------------ summary
fails =[c for c, ok in RESULTS if not ok]
print(f"SUMMARY mutate={MUT} checks={len(RESULTS)} pass={len(RESULTS) - len(fails)} fail={len(fails)} failed={','.join(fails) or '-'}")
sys.exit(1 if fails else 0)
