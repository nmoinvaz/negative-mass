#!/usr/bin/env python3
"""The 1/n expansion of a ghost (test) field on the D = infinity critical solution fixes no growth rate (sympy).

Carries choptuik-large-d's Proposition 1 / Proposition 5 parity induction (solver/largeD_expand.py,
solver/inner_pert/expand_pert.py) over to a test field psi with dc = 0. n = D - 2, eps = 1/n, x the self-similar
radius, p = eps^(1/2) P, m = eps^(1/2) M, S = P + M, D = P - M, c = 1 - sum eps^k G_k, b - 1 = B = sum eps^k B_k,
omega = sum eps^k w_k, and a perturbation e^{mu tau} f(theta) with d_tau -> mu + omega d_theta, mu = sum eps^k mu_k.

Exact equations (choptuik-large-d README, hp/src/model.rs), G = (n-1) c B:
    E1  x c_x = G                      E2  x B_x = (1+B)(p^2+m^2) - (n-1)(1+B) B
    E3  x(x-c) p_x = -x d_tau p + G p - c p + (n/2) c (p+m)
    E4  x(x+c) m_x = -x d_tau m - G m + c m - (n/2) c (p+m)
E3 and E4 are linear in (p, m) given (c, B). A massless test field on the background obeys them with the
background (c, B), and E1, E2 take no contribution from it at linear order. The full linearization adds dc, dB
(the dc != 0 terms).

Criteria (each can fail). Every run prints them and exits 1 if any fails.
  C1  solvability: no x^1 term in the D_k forcing and no x^0 term in the c forcing, for the background and the
      perturbation, at every order k <= N, with mu_k, w_k, f, F, K_k and Kt_k symbolic.
  C2  structure: S_k even in x from x^2; D_k - x K_k odd from x^3; G_k, B_k even, G_k(1) = 0; dB = dG = 0
      for the test field. This is the hypothesis of the parity induction, asserted and not assumed.
  C3  exact equations: the series, put into E1-E4 in raw form (not the sum/difference recast), leaves residuals
      that first become nonzero at eps^(N+1) for E3, E4 (for the test field with the BACKGROUND c, B) and at
      eps^(N+2) for E1, E2.
  C4  planted truth: the same code path equals CLD's expand_pert.py (run read-only from --cld) in B, G, S, D at
      orders 1..min(N,2) for the background in every mode, and for the perturbation in the full mode.
  C5  inner limit: the top-degree part of each outer order (x^(2k+1) of D_k, x^(2k) of S_k and G_k) equals the
      series in s = r^2/(2n) of the inner heat system Y_t = cS, S_t = c(Y_s + Y^3/4), c_s = c Y^2/4 (test field:
      Psi_t = c Sigma, Sigma_t = c(Psi_s + a Y^2 Psi), a = 1/4). The outer and the inner side share no equation,
      variable or expansion.

--mutate=NAME breaks the check once on purpose (the effects, computed in development runs, are in the raw
folder's README):
  dc       solve the full linearization (dc != 0) and test it against the test-field references (C3, C5)
  cubic34  compare the outer test field against the inner linearization with dc = 0, whose cubic is 3/4
  taunox   drop the factor x from the d_tau terms of the sum and difference equations
  mux      drop the factor x from the mu terms of the perturbation only (the background is untouched)
--planted  the full linearization against CLD and against the inner full linearization (no mutation; C3 is
           the background's only)
"""
import argparse
import contextlib
import io
import os
import runpy
import sys
import time

import sympy as sp

ap = argparse.ArgumentParser()
ap.add_argument("--order", type=int, default=2)
ap.add_argument("--mutate", default="none", choices=["none", "dc", "cubic34", "taunox", "mux"])
ap.add_argument("--planted", action="store_true")
ap.add_argument("--cld", default=os.path.expanduser("~/Source/negative-mass-i34-cld"))
ap.add_argument("--quiet", action="store_true")
args = ap.parse_args()
NORD = args.order
N = NORD + 3
MODE = "full" if (args.planted or args.mutate == "dc") else "test"           # outer system solved
INNER = "full" if args.planted else {"none": "test", "dc": "test", "cubic34": "dc0", "taunox": "test", "mux": "test"}[args.mutate]
TAUNOX, MUX = args.mutate == "taunox", args.mutate == "mux"
T0 = time.time()

x, th = sp.symbols("x theta")
F = sp.Function("F")(th)
f = sp.Function("f")(th)
w = sp.symbols(f"w0:{N + 1}")
mu = sp.symbols(f"mu0:{N + 1}")
K = [sp.Function(f"K{k}")(th) for k in range(N + 1)]
Kt = [sp.Function(f"Kt{k}")(th) for k in range(N + 1)]
ZERO, ONE, HALF = sp.Integer(0), sp.Integer(1), sp.Rational(1, 2)


def say(*a):
    if not args.quiet:
        print(*a, flush=True)


# ---------------------------------------------------------------- series in eps (lists of sympy expressions)
def conv(u, v):
    return [sp.expand(sum((u[i] * v[k - i] for i in range(k + 1)), ZERO)) for k in range(N)]


def ladd(*ss):
    return [sp.expand(sum((s[k] for s in ss), ZERO)) for k in range(N)]


def lscale(a, c):
    return [sp.expand(c * v) for v in a]


def lshift(a, k):
    return ([ZERO] * k + list(a))[:N]


def ldx(a):
    return [sp.expand(sp.diff(v, x)) for v in a]


def lconst(v):
    return [sp.sympify(v)] + [ZERO] * (N - 1)


class Ser:
    """(background, perturbation) series, a + eta b with eta^2 = 0."""

    def __init__(self, a=None, b=None):
        self.a = list(a) if a is not None else [ZERO] * N
        self.b = list(b) if b is not None else [ZERO] * N

    def __add__(s, o):
        return Ser(ladd(s.a, o.a), ladd(s.b, o.b))

    def __sub__(s, o):
        return s + o.scale(-1)

    def __mul__(s, o):
        return Ser(conv(s.a, o.a), ladd(conv(s.a, o.b), conv(s.b, o.a)))

    def scale(s, c):
        return Ser(lscale(s.a, c), lscale(s.b, c))

    def shift(s, k):
        return Ser(lshift(s.a, k), lshift(s.b, k))

    def dx(s):
        return Ser(ldx(s.a), ldx(s.b))

    def tau(s, part="all"):
        """d_tau: background sum_i w_i d_th, perturbation sum_i (w_i d_th + mu_i); part selects the w or mu terms."""
        on_w, on_mu = part in ("all", "w"), part in ("all", "mu")
        a = [sp.expand(sum((w[i] * sp.diff(s.a[k - i], th) for i in range(k + 1)), ZERO)) if on_w else ZERO
             for k in range(N)]
        b = [sp.expand(sum(((w[i] * sp.diff(s.b[k - i], th) if on_w else 0) + (mu[i] * s.b[k - i] if on_mu else 0)
                           for i in range(k + 1)), ZERO)) for k in range(N)]
        return Ser(a, b)

    def inv(s):
        """1/s for s_0 = 1 exactly."""
        assert s.a[0] == 1 and s.b[0] == 0
        out = Ser(lconst(1), [ZERO] * N)
        for k in range(1, N):
            accA = sum((s.a[i] * out.a[k - i] for i in range(1, k + 1)), ZERO)
            accB = sum((s.a[i] * out.b[k - i] + s.b[i] * out.a[k - i] for i in range(1, k + 1)), ZERO)
            out.a[k], out.b[k] = sp.expand(-accA), sp.expand(-accB)
        return out


ONE_S = Ser(lconst(1))
ONE_M_EPS = Ser([ONE, -ONE] + [ZERO] * (N - 2))


# ---------------------------------------------------------------- polynomials in x
def xcoef(e):
    """{power of x: coefficient} of an expression; powers may be negative."""
    d = {}
    for t in sp.Add.make_args(sp.expand(e)):
        if t == 0:
            continue
        c, xp = t.as_independent(x, as_Add=False)
        j = 0 if xp == 1 else (1 if xp == x else int(xp.as_base_exp()[1]))
        d[j] = d.get(j, ZERO) + c
    return {j: sp.expand(c) for j, c in d.items() if sp.expand(c) != 0}


def xint(e):
    """antiderivative in x without an integration constant; an x^-1 term cannot be integrated"""
    out = ZERO
    for j, c in xcoef(e).items():
        assert j != -1
        out += c * x ** (j + 1) / (j + 1)
    return sp.expand(out)


def xint_from1(e):
    anti = xint(e)
    return sp.expand(anti - anti.subs(x, 1))


# ---------------------------------------------------------------- the outer construction
S, D, G, B = Ser(), Ser(), Ser(), Ser()
D.a[0], D.b[0] = 2 * x * F, 2 * x * f
conds = []          # (name, expression): a solvability condition that did not vanish
if TAUNOX:        # the factor x missing from every d_tau term
    xtau = lambda A: A.tau()
elif MUX:         # the factor x missing from the mu terms of the perturbation only
    xtau = lambda A: A.tau("w").scale(x) + A.tau("mu")
else:
    xtau = lambda A: A.tau().scale(x)


def cser():
    return Ser([ONE] + [-G.a[k] for k in range(1, N)], [ZERO] + [-G.b[k] for k in range(1, N)])


for k in range(1, NORD + 1):
    P = (S + D).scale(HALF)
    M = (S - D).scale(HALF)
    # B_{k+1}: eps x B_x - eps^2 (1+B)(P^2+M^2) + (1-eps)(1+B) B = 0 at order k+1
    onepB = ONE_S + B
    rest = B.dx().scale(x).shift(1) - (onepB * (P * P + M * M)).shift(2) + ONE_M_EPS * onepB * B
    B.a[k + 1] = sp.expand(-rest.a[k + 1])
    B.b[k + 1] = ZERO if MODE == "test" else sp.expand(-rest.b[k + 1])
    onepB = ONE_S + B
    # G_k: x G_k,x = -[(1-eps) c B]_{k+1}; an x^0 term of the right side would give log x
    c = cser()
    rhs = ONE_M_EPS * c * B
    for part, val in (("bg", rhs.a[k + 1]), ("pert", rhs.b[k + 1])):
        r0 = xcoef(val).get(0, ZERO)
        if r0 != 0:
            conds.append((f"E1 order {k + 1} {part}: x^0 term (log x in c)", r0))
    G.a[k] = xint_from1(-rhs.a[k + 1] / x)
    G.b[k] = ZERO if MODE == "test" else xint_from1(-rhs.b[k + 1] / x)
    c = cser()
    # S_k: S = eps [x^2 D_x - x c S_x + x d_tau D] / (c (1-eps)(1+B))
    num = D.dx().scale(x ** 2) - (c * S.dx()).scale(x) + xtau(D)
    Snew = (num * (c * ONE_M_EPS * onepB).inv()).shift(1)
    S.a[k], S.b[k] = Snew.a[k], Snew.b[k]
    # D_k: x c D_x - c D = x^2 S_x + x d_tau S - ((1-eps)/eps) c B D at order k,
    # (x d_x - 1) D_k = R_k = [x^2 S_x + x d_tau S]_k - [cBD]_{k+1} + [cBD]_k - sum_{i>=1} c_i (x d_x - 1) D_{k-i}
    cBD = c * B * D
    Sx2, St = S.dx().scale(x ** 2), xtau(S)
    low_a = sum((c.a[i] * (x * sp.diff(D.a[k - i], x) - D.a[k - i]) for i in range(1, k + 1)), ZERO)
    low_b = sum((c.a[i] * (x * sp.diff(D.b[k - i], x) - D.b[k - i])
                 + c.b[i] * (x * sp.diff(D.a[k - i], x) - D.a[k - i]) for i in range(1, k + 1)), ZERO)
    Rk = [sp.expand(Sx2.a[k] + St.a[k] - cBD.a[k + 1] + cBD.a[k] - low_a),
          sp.expand(Sx2.b[k] + St.b[k] - cBD.b[k + 1] + cBD.b[k] - low_b)]
    newD = []
    for part, val, Kk in (("bg", Rk[0], K[k]), ("pert", Rk[1], Kt[k])):
        r1 = xcoef(val).get(1, ZERO)
        if r1 != 0:
            conds.append((f"sum order {k} {part}: x^1 term (x log x at the centre)", r1))
        newD.append(sp.expand(x * xint(sp.expand((val - r1 * x) / x ** 2)) + x * Kk))
    D.a[k], D.b[k] = newD
    say(f"order {k}: done  [{time.time() - T0:.1f} s]")

# ---------------------------------------------------------------- C2 structure
struct_fail = []


def check_poly(name, e, parity, lowest, drop=ZERO):
    for j, c in xcoef(sp.expand(e - drop)).items():
        if j % 2 != parity or j < lowest:
            struct_fail.append(f"{name}: term x^{j}, coefficient {sp.factor(c)}")


for k in range(1, NORD + 1):
    for part, sel in (("bg", "a"), ("pert", "b")):
        Kk = (K if sel == "a" else Kt)[k]
        check_poly(f"S_{k} {part}", getattr(S, sel)[k], 0, 2)
        check_poly(f"D_{k} {part} - xK_{k}", getattr(D, sel)[k], 1, 3, drop=x * Kk)
        Gk, Bk = getattr(G, sel)[k], getattr(B, sel)[k + 1]
        if sel == "a" or MODE == "full":
            check_poly(f"G_{k} {part}", Gk, 0, 0)
            check_poly(f"B_{k + 1} {part}", Bk, 0, 2)
            if sp.expand(Gk.subs(x, 1)) != 0:
                struct_fail.append(f"G_{k} {part}(1) != 0")
        elif Gk != 0 or Bk != 0:
            struct_fail.append(f"test field has dG_{k} or dB_{k + 1} != 0")
if sp.expand(D.b[0] - 2 * x * f) != 0:
    struct_fail.append("D_0 pert")


# ---------------------------------------------------------------- C3 the exact equations, raw form
def tau_list(a, with_mu):
    return [sp.expand(sum((w[i] * sp.diff(a[k - i], th) + (mu[i] * a[k - i] if with_mu else 0)
                           for i in range(k + 1)), ZERO)) for k in range(N)]


def first_nonzero(res):
    for k, e in enumerate(res):
        if sp.expand(e) != 0:
            return k
    return None


cl = cser().a
Bl = B.a
OM = [ONE, -ONE] + [ZERO] * (N - 2)
X1 = lconst(x)


def raw(Sl, Dl, with_mu):
    """eps E3/eps^(1/2) and eps E4/eps^(1/2) with the background (c, B):
    R3 = eps x(x-c) P_x + eps x d_tau P - (1-eps) c B P + eps c P - c S/2
    R4 = eps x(x+c) M_x + eps x d_tau M + (1-eps) c B M - eps c M + c S/2"""
    Pl = [sp.expand((Sl[i] + Dl[i]) / 2) for i in range(N)]
    Ml = [sp.expand((Sl[i] - Dl[i]) / 2) for i in range(N)]
    omcB = conv(OM, conv(cl, Bl))
    r3 = ladd(lshift(lscale(conv(ladd(X1, lscale(cl, -1)), ldx(Pl)), x), 1),
              lshift(lscale(tau_list(Pl, with_mu), x), 1),
              lscale(conv(omcB, Pl), -1),
              lshift(conv(cl, Pl), 1),
              lscale(conv(cl, Sl), -HALF))
    r4 = ladd(lshift(lscale(conv(ladd(X1, cl), ldx(Ml)), x), 1),
              lshift(lscale(tau_list(Ml, with_mu), x), 1),
              conv(omcB, Ml),
              lscale(lshift(conv(cl, Ml), 1), -1),
              lscale(conv(cl, Sl), HALF))
    return r3, r4


raw_bg = raw(S.a, D.a, False)
raw_pt = raw(S.b, D.b, True)
Pa = [sp.expand((S.a[i] + D.a[i]) / 2) for i in range(N)]
Ma = [sp.expand((S.a[i] - D.a[i]) / 2) for i in range(N)]
onepBl = ladd(lconst(1), Bl)
e1 = ladd(lshift(lscale(ldx(cl), x), 1), lscale(conv(OM, conv(cl, Bl)), -1))
e2 = ladd(lshift(lscale(ldx(Bl), x), 1), lscale(lshift(conv(onepBl, ladd(conv(Pa, Pa), conv(Ma, Ma))), 2), -1),
          conv(OM, conv(onepBl, Bl)))
orders = {"E1": first_nonzero(e1), "E2": first_nonzero(e2), "E3": first_nonzero(raw_bg[0]),
          "E4": first_nonzero(raw_bg[1]), "E3t": first_nonzero(raw_pt[0]), "E4t": first_nonzero(raw_pt[1])}

# ---------------------------------------------------------------- C4 against CLD's own expansions (read only)
def run_cld(path, order, subs=()):
    """exec CLD's script text (never modified on disk) with argv = [path, order]; `subs` are exact text edits"""
    src = open(path).read()
    for old, new_ in subs:
        assert src.count(old) == 1, (path, old)
        src = src.replace(old, new_)
    ns = {"__name__": "cld_ref", "__file__": path}
    old_argv, sys.argv = sys.argv, [path, str(order)]
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(src, path + (" (edited)" if subs else ""), "exec"), ns)
    finally:
        sys.argv = old_argv
    return ns


c4 = {"ran": False, "bg_diff": [], "pert_diff": [], "orig_bg_diff": [], "orig_E1": None, "orig_conds": None}
bg_py = os.path.join(args.cld, "solver", "largeD_expand.py")
pt_py = os.path.join(args.cld, "solver", "inner_pert", "expand_pert.py")
NC = min(NORD, 2)
# expand_pert.py integrates +rhs/x for G where largeD_expand.py integrates -rhs/x (E1: x G_x = -[(1-eps) c B]);
# the edited run restores the sign, the unedited run is compared for the record.
SIGN_FIX = (("sp.expand(rhs.a / x)", "sp.expand(-rhs.a / x)"), ("sp.expand(rhs.b / x)", "sp.expand(-rhs.b / x)"))
if os.path.exists(bg_py) and os.path.exists(pt_py):
    c4["ran"] = True
    ren = {mu[kk]: sp.Symbol(f"lam{kk}") for kk in range(NC + 3)}             # CLD's lam_k, dK_k are our mu_k, Kt_k
    ren.update({Kt[kk]: sp.Function(f"dK{kk}")(th) for kk in range(NC + 3)})
    same = lambda mine, theirs: sp.expand(sp.sympify(mine).subs(ren) - sp.sympify(theirs)) == 0
    refbg = run_cld(bg_py, NORD)
    for kk in range(1, NORD + 1):
        for nm, M_, L_, idx in (("B", B, refbg["Bs"], kk + 1), ("G", G, refbg["G"], kk), ("S", S, refbg["S"], kk),
                                ("D", D, refbg["D"], kk)):
            if not same(M_.a[idx], L_[idx]):
                c4["bg_diff"].append(f"{nm}_{idx}")
    fixed = run_cld(pt_py, NC, SIGN_FIX)
    c4["conds_fixed"] = len(fixed["conds"])
    for kk in range(1, NC + 1):
        for nm, M_, Cg, idx in (("B", B, fixed["Bs"], kk + 1), ("G", G, fixed["G"], kk), ("S", S, fixed["S"], kk),
                                ("D", D, fixed["D"], kk)):
            if not same(M_.a[idx], Cg[idx].a):
                c4["bg_diff"].append(f"{nm}_{idx} (expand_pert, sign restored)")
            if MODE == "full" and not same(M_.b[idx], Cg[idx].b):
                c4["pert_diff"].append(f"d{nm}_{idx}")
    orig = run_cld(pt_py, NC)
    c4["orig_conds"] = len(orig["conds"])
    for kk in range(1, NC + 1):
        for nm, Cg, L_, idx in (("B", orig["Bs"], refbg["Bs"], kk + 1), ("G", orig["G"], refbg["G"], kk),
                                ("S", orig["S"], refbg["S"], kk), ("D", orig["D"], refbg["D"], kk)):
            if not same(Cg[idx].a, L_[idx]):
                c4["orig_bg_diff"].append(f"{nm}_{idx}")
    pad = lambda l: [sp.sympify(v) for v in l] + [ZERO] * (N - len(l))
    clo = pad([ONE] + [-orig["G"][kk].a for kk in range(1, NC + 3)])
    Bo = pad([orig["Bs"][kk].a for kk in range(NC + 3)])
    e1o = ladd(lshift(lscale(ldx(clo), x), 1), lscale(conv(OM, conv(clo, Bo)), -1))
    c4["orig_E1"] = first_nonzero(e1o)

# ---------------------------------------------------------------- C5 the inner heat system
E = sp.Symbol("E", positive=True)        # e^tau
w0, mu0 = w[0], mu[0]
J = NORD                                  # inner orders 0..J
r2 = sp.sqrt(2)


def dt_bg(e):
    return sp.expand(E * (E * sp.diff(e, E) + w0 * sp.diff(e, th)))


def dt_pt(e):
    return sp.expand(E * (E * sp.diff(e, E) + w0 * sp.diff(e, th) + mu0 * e))


def spad(l, n=J + 1):
    return list(l) + [ZERO] * (n - len(l))


def smul(u, v):
    n = J + 1
    u, v = spad(u), spad(v)
    return [sp.expand(sum((u[i] * v[j - i] for i in range(j + 1)), ZERO)) for j in range(n)]


def sdiv(num, den, j):
    """j-th coefficient of num/den as series in s (den_0 != 0)"""
    num, den = spad(num), spad(den)
    out = []
    for m in range(j + 1):
        out.append(sp.expand((num[m] - sum((den[i] * out[m - i] for i in range(1, m + 1)), ZERO)) / den[0]))
    return out[j]


def inner_bg():
    Y, Sg, c = [2 * r2 * F * E], [], [ONE]
    for j in range(J + 1):
        Sg.append(sdiv([dt_bg(v) for v in Y], c, j))                      # S = Y_t / c
        if j < J:
            c.append(sp.expand(smul(smul(c, Y), Y)[j] / 4 / (j + 1)))     # c_s = c Y^2 / 4
            St_c = sdiv([dt_bg(v) for v in Sg], c, j)                      # S_t / c = Y_s + Y^3/4
            Y.append(sp.expand((St_c - smul(smul(Y, Y), Y)[j] / 4) / (j + 1)))
    return Y, Sg, c


def inner_pert(Y, Sg, c, a, dc_on):
    """(Psi, Sigma, dc) in s: Psi_t = c Sigma + dc S, Sigma_t = c (Psi_s + a Y^2 Psi) + dc (Y_s + Y^3/4),
    dc_s = (dc Y^2 + 2 c Y Psi)/4 with dc_0 = 0. a = 1/4 without dc is the test field; a = 3/4 without dc its
    wrong cubic; a = 3/4 with dc the full linearization."""
    Y2 = smul(Y, Y)
    cY = smul(c, Y)
    Ps, Sig, dc = [2 * r2 * f * E], [], [ZERO]
    for j in range(J + 1):
        dcS = smul(dc, Sg)
        Sig.append(sdiv([dt_pt(Ps[i]) - dcS[i] for i in range(j + 1)], c, j))
        if j < J:
            dc.append(sp.expand((smul(dc, Y2)[j] + 2 * smul(cY, Ps)[j]) / 4 / (j + 1)) if dc_on else ZERO)
            St_c = [sdiv([dt_bg(v) for v in Sg], c, i) for i in range(j + 1)]       # (Y_s + Y^3/4)_i
            dcSt = smul(dc, St_c)
            q = sdiv([dt_pt(Sig[i]) - dcSt[i] for i in range(j + 1)], c, j)
            Ps.append(sp.expand((q - a * smul(Y2, Ps)[j]) / (j + 1)))
    return Ps, Sig, dc


Yb, Sb, cin = inner_bg()
a_coef = {"test": sp.Rational(1, 4), "dc0": sp.Rational(3, 4), "full": sp.Rational(3, 4)}[INNER]
Ps, Sig, dcs = inner_pert(Yb, Sb, cin, a_coef, INNER == "full")
# dictionary: xi = sqrt(eps) x, s = xi^2 E^-2 / 2, y = sqrt(s) Y, sigma = sqrt(2) s S
d_in = lambda Yj, j: sp.expand(E ** (-(2 * j + 1)) * 2 ** (-sp.Rational(2 * j + 1, 2)) * Yj)
s_in = lambda Sj, k: sp.expand(E ** (-2 * k) * 2 ** (-sp.Rational(2 * k - 1, 2)) * Sj)       # sigma_k from S_{k-1}
c_in = lambda cj, k: sp.expand(E ** (-2 * k) * 2 ** (-k) * cj)
c5 = []                                   # mismatches (name, outer, inner)
top = lambda e, deg: xcoef(e).get(deg, ZERO)
for j in range(J + 1):
    for part, sel, Yl in (("bg", "a", Yb), ("pert", "b", Ps)):
        o, i = top(getattr(D, sel)[j], 2 * j + 1), d_in(Yl[j], j)
        if sp.expand(o - i) != 0:
            c5.append((f"D_{j} {part} x^{2 * j + 1}", o, i))
for k in range(1, NORD + 1):
    for part, sel, Sl, Cl in (("bg", "a", Sb, cin), ("pert", "b", Sig, dcs)):
        o, i = top(getattr(S, sel)[k], 2 * k), s_in(Sl[k - 1], k)
        if sp.expand(o - i) != 0:
            c5.append((f"S_{k} {part} x^{2 * k}", o, i))
        o, i = -top(getattr(G, sel)[k], 2 * k), c_in(Cl[k], k)
        if sp.expand(o - i) != 0:
            c5.append((f"c_{k} {part} x^{2 * k}", o, i))

# ---------------------------------------------------------------- report
if not args.quiet:
    print(f"\n--- {'test-field' if MODE == 'test' else 'full-linearization'} series (perturbation parts)")
    for k in range(1, NORD + 1):
        print(f"order {k}:")
        print(f"   dS_{k} = {sp.collect(S.b[k], x)}")
        print(f"   dD_{k} = {sp.collect(D.b[k], x)}")
        print(f"   dG_{k} = {sp.factor(G.b[k])};  dB_{k + 1} = {sp.factor(B.b[k + 1])}")
mu_free = all(any(mu[kk] in sp.sympify(D.b[j]).free_symbols or mu[kk] in sp.sympify(S.b[j]).free_symbols
                  for j in range(1, NORD + 1)) for kk in range(NORD))
print(f"\nmode {MODE}, order N = {NORD}, mutate {args.mutate}, planted {args.planted}, inner reference {INNER} "
      f"(cubic coefficient a = {a_coef}), {time.time() - T0:.1f} s")
print(f"mu_0..mu_{NORD - 1}, f and the K_k enter the perturbation series as free parameters: {mu_free}")
results = {"C1": (not conds, f"{len(conds)} condition(s)"),
           "C2": (not struct_fail, f"{len(struct_fail)} violation(s)")}
bg_ok = orders["E1"] == NORD + 2 and orders["E2"] == NORD + 2 \
    and orders["E3"] == NORD + 1 and orders["E4"] == NORD + 1
pt_ok = orders["E3t"] == NORD + 1 and orders["E4t"] == NORD + 1
results["C3"] = (bg_ok and (pt_ok or args.planted),
                 "first nonzero orders of the raw residuals: " + ", ".join(f"{k} {v}" for k, v in orders.items())
                 + f"; wanted E3, E4, E3t, E4t at {NORD + 1}, E1, E2 at {NORD + 2}"
                 + (" (E3t, E4t not asked in the planted run)" if args.planted else ""))
if c4["ran"]:
    results["C4"] = (not c4["bg_diff"] and not c4["pert_diff"],
                     f"background differs from largeD_expand.py / expand_pert.py (sign restored): {c4['bg_diff']}; "
                     f"perturbation differs from expand_pert.py (sign restored): {c4['pert_diff']}; CLD's conditions "
                     f"{c4['conds_fixed']}" + ("" if MODE == "full" else " (perturbation compared in the full mode only)"))
else:
    results["C4"] = (None, f"CLD's scripts not found under {args.cld}")
results["C5"] = (not c5, f"{len(c5)} mismatch(es) of top-degree parts against the inner system, a = {a_coef}")
for nm, (ok, msg) in results.items():
    print(f"{nm}: {'N/A ' if ok is None else ('PASS' if ok else 'FAIL')}  {msg}")
if c4["ran"]:
    print(f"RECORD (not a criterion): expand_pert.py as it stands differs from largeD_expand.py in the background at "
          f"{c4['orig_bg_diff']}, and its c = 1 - sum eps^k G_k breaks the exact E1 first at order {c4['orig_E1']}; "
          f"its conditions: {c4['orig_conds']}")
for nm, e in conds:
    print("CONDITION", nm, ":\n    ", sp.factor(e))
for s_ in struct_fail[:12]:
    print("STRUCTURE", s_)
for nm, o, i in c5[:6]:
    print("INNER MISMATCH", nm, "\n     outer:", sp.factor(o), "\n     inner:", sp.factor(i))
failed = [k for k, (ok, _) in results.items() if ok is False]
print("FAILED:", ",".join(failed) if failed else "none")
sys.exit(1 if failed else 0)
