#!/usr/bin/env python3
"""The 1/n parity induction for test fields with angular momentum l >= 1 (sympy). Extends parity_test_field.py (#35).

Setting of #35 (n = D - 2, eps = 1/n, x the self-similar radius, p = eps^(1/2) P, m = eps^(1/2) M, S = P + M, D = P - M,
c = 1 - sum eps^k G_k, b = 1 + B = a^2, omega = sum eps^k w_k, perturbation e^{mu tau} f(theta), d_tau -> mu + omega d_theta)
with the angular term of #36/#350 added to E3 and E4, L = l (l + n - 1):

    E3  x(x-c) p_x = -x d_tau p + G p - c p + (n/2) c (p+m) - (L/2) c a^2 q
    E4  x(x+c) m_x = -x d_tau m - G m + c m - (n/2) c (p+m) + (L/2) c a^2 q
    x q_x = p + m,   T q + (p + m) = c (p - m) / x,   T = d_tau            (the constraint)

With q = eps^(1/2) Q and Lam = eps L = l + eps l (l-1) the sum equation of #35 is unchanged (the l term has opposite
signs in E3 and E4) and the difference equation becomes
    (A)  x c D_x - c D = x^2 S_x + x d_tau S - ((1-eps)/eps) c B D
    (B)  (1 - eps) S - Lam Q = eps [x^2 D_x - x c S_x + x d_tau D] / (c b),   S = x Q_x
so at order k  (x d_x - Lam0) Q_k = S_{k-1} + sum_{i>=1} (Lam W)_i Q_{k-i} + [N/(c b)]_{k-1}, W = 1.
The constraint reads D = x (T Q + S) / c at every order.

Modes (--mode):
  free  #35's setting taken literally: the homogeneous solutions x K_k (K_0 = 2 f, K_k = Kt_k) of (A) are free, and Q_k
        carries a free function q_k(theta) x^l. At l = 0 this is #35's series (Q decouples), checked term by term (C0).
  reg   l >= 1: K_k = 0 (regularity at the centre: the exponents of the 3-system at x = 0 are l, 1 and -(l+n-1); the
        constraint removes the exponent-1 solution). D from (A).
  con   D_k := [x (T Q + S) / c]_k from the constraint; (A) is then a check.

Copied from parity_test_field.py (unchanged logic): the Ser class and series helpers, xcoef, the background construction
(B_k, G_k, S_k, D_k of the background), the raw residual form of E1-E4. Run, not copied: parity_test_field.py itself, from
its text with argv [--order N --quiet] in a fresh namespace, for C0 (its CLD comparison C4 is not run: --cld points
nowhere). No choptuik-large-d code is run.

Criteria (each can fail; the script prints them and exits 1 if any fails):
  C0  limit: the background (a part) equals #35's S, D, G, B, term by term, at every l; at l = 0 in free mode the test
      field (b part) equals #35's too.
  C0b (with --limit0) the l -> 0 limit of the symbolic-l con series equals the l = 0 con series.
  C1  solvability: no resonant term in (A) (x^1) or in (B) (x^l, the log x of Q) at any order k <= N, and none in the
      background's two eqs (#35's C1).
  C2  structure: Q_k, S_k in x^l E; D_k - x K_k in x^(l+1) E (E = even polynomials in x); for l = 0 #35's (S_k in x^2 E,
      D_k - x K_k odd from x^3); G_k, B_k as #35; G_k(1) = 0.
  C3  exact equations: the series put into E3, E4 with the l term (raw form, not the sum/difference recast) and E1, E2
      first leave a nonzero residual at eps^(N+1) (E3, E4) and eps^(N+2) (E1, E2).
  C4  constraint: reg and free modes: Phi_k = [c D / x - T Q - S]_k = 0, k <= N. con mode: (A) holds for the D built from
      the constraint, k <= N.
--mutate=NAME builds the series with a wrong l term (checks stay right):
  signL   Lam -> -Lam            halfL   Lam -> 2 Lam (L/2 -> L)       shift  l -> l + 1 inside Lam
  coefL   Lam1 = l(l+1) (n-1 -> n+1)     noc  Lam c b Q -> Lam b Q     noa2  Lam c b Q -> Lam c Q
  signT   the constraint's T -> -T (con builds D with it; reg and free check it)
  signG   c = 1 + sum eps^k G_k in the whole construction (background and test field)
"""
import argparse
import contextlib
import subprocess
import io
import os
import sys
import time

import sympy as sp


def expand(e):
    """expand without splitting x**(l + 2) into x**2 x**l, so a symbolic l keeps one power per term"""
    e = sp.expand(e, power_exp=False)
    return sp.powsimp(e, combine="exp") if SYM and e.has(ELL) else e


def iz(e):
    """e == 0, also when e is a rational function of the symbolic l that cancels"""
    e = expand(e)
    return e == 0 or (SYM and sp.cancel(sp.together(e)) == 0)


# name | arguments | declared failed criteria ("none" when every criterion passes). Declared in the raw folder's README
# before the runs of record; --table runs each as a subprocess and compares.
CONFIGS = [
    ("l1_reg", "--ell 1 --mode reg", "none"),
    ("l2_reg", "--ell 2 --mode reg", "none"),
    ("l3_reg", "--ell 3 --mode reg", "none"),
    ("l1_con", "--ell 1 --mode con", "none"),
    ("l2_con", "--ell 2 --mode con", "none"),
    ("sym_reg", "--ell sym --mode reg --no35", "none"),
    ("sym_con", "--ell sym --mode con --no35 --dump {RAW}/sym_con.dump", "none"),
    ("l0_con_limit", "--ell 0 --mode con --no35 --limit0 {RAW}/sym_con.dump", "none"),
    ("l0_free", "--ell 0 --mode free", "none"),
    ("l0_con", "--ell 0 --mode con", "none"),
    ("l1_free", "--ell 1 --mode free", "C2,C4"),
    ("l2_free", "--ell 2 --mode free", "C1,C3,C4"),
    ("l3_free", "--ell 3 --mode free", "C2,C4"),
    ("mut_signL", "--ell 1 --mode reg --mutate signL", "C1,C2,C3"),
    ("mut_halfL", "--ell 1 --mode reg --mutate halfL", "C1,C2,C3"),
    ("mut_shift", "--ell 1 --mode reg --mutate shift", "C2,C3"),
    ("mut_shift0", "--ell 0 --mode free --mutate shift", "C0,C2,C3"),
    ("mut_coefL", "--ell 1 --mode reg --mutate coefL", "C1,C3"),
    ("mut_noc", "--ell 1 --mode reg --mutate noc", "C1,C3"),
    ("mut_noa2", "--ell 1 --mode reg --mutate noa2", "C3"),
    ("mut_signT_reg", "--ell 1 --mode reg --mutate signT", "C4"),
    ("mut_signT_con", "--ell 1 --mode con --mutate signT", "C3,C4"),
    ("mut_signG", "--ell 1 --mode reg --mutate signG", "C0,C3,C4"),
    ("mut_shift_limit", "--ell 0 --mode con --mutate shift --no35 --limit0 {RAW}/sym_con.dump", "C0b,C2,C3"),
]


def run_table(argv):
    """parity_ell364.py --table [--raw DIR] [--order N] [NAME ...]: every configuration at order N (default 2)"""
    raw, order, names, it = None, "2", [], iter(argv)
    for a_ in it:
        if a_ == "--raw":
            raw = next(it)
        elif a_ == "--order":
            order = next(it)
        elif a_ != "--table":
            names.append(a_)
    bad = 0
    print(f"{'name':14s} {'exit':>4s} {'time':>6s}  {'failed':18s} {'declared':18s} verdict")
    for name, cargs, want in CONFIGS:
        if names and name not in names:
            continue
        t0 = time.time()
        cmd = ["nice", "-n", "10", sys.executable, os.path.abspath(__file__), "--order", order, "--quiet"] \
            + cargs.replace("{RAW}", raw or "/tmp").split()
        pr = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": "0"})
        got = ([ln[len("FAILED: "):] for ln in pr.stdout.splitlines() if ln.startswith("FAILED: ")] or ["no verdict"])[-1]
        exp_rc = 0 if want == "none" else 1
        ok = set(got.split(",")) == set(want.split(",")) and pr.returncode == exp_rc
        bad |= not ok
        print(f"{name:14s} {pr.returncode:4d} {time.time() - t0:5.0f}s  {got:18s} {want:18s} {'as declared' if ok else 'DIFFERS'}",
              flush=True)
        if raw:
            os.makedirs(raw, exist_ok=True)
            with open(os.path.join(raw, f"{name}_o{order}.log"), "w") as fh:
                fh.write(" ".join(cmd) + f"\nexit {pr.returncode}\n" + pr.stdout + pr.stderr)
    sys.exit(bad)


if "--table" in sys.argv:
    run_table(sys.argv[1:])

ap = argparse.ArgumentParser()
ap.add_argument("--order", type=int, default=2)
ap.add_argument("--ell", default="1", help="an integer, or sym for symbolic l (reg and con modes)")
ap.add_argument("--mode", default="reg", choices=["free", "reg", "con"])
ap.add_argument("--mutate", default="none",
                choices=["none", "signL", "halfL", "shift", "coefL", "noc", "noa2", "signT", "signG"])
ap.add_argument("--p35", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "parity_test_field.py"))
ap.add_argument("--no35", action="store_true", help="skip running parity_test_field.py (C0 not evaluated)")
ap.add_argument("--dump", default=None, help="write the series (sympy srepr, pickle) to this file")
ap.add_argument("--limit0", default=None,
                help="a --dump of a symbolic-l con run at the same order; its l -> 0 limit is compared with this l = 0 con run")
ap.add_argument("--quiet", action="store_true")
args = ap.parse_args()
NORD, MODE, MUT = args.order, args.mode, args.mutate
SYM = args.ell == "sym"
ELL = sp.Symbol("ell", positive=True) if SYM else int(args.ell)
N = NORD + 3
T0 = time.time()
assert SYM or (ELL >= 0 and not (ELL == 0 and MODE == "reg")), "reg mode needs l >= 1"
assert not (SYM and MODE == "free"), "free mode is run at integer l"
GE1 = SYM or ELL >= 1

x, th = sp.symbols("x theta")
F = sp.Function("F")(th)
f = sp.Function("f")(th)
w = sp.symbols(f"w0:{N + 1}")
mu = sp.symbols(f"mu0:{N + 1}")
K = [sp.Function(f"K{k}")(th) for k in range(N + 1)]
Kt = [sp.Function(f"Kt{k}")(th) for k in range(N + 1)]
q = [sp.Function(f"q{k}")(th) for k in range(N + 1)]
ZERO, ONE, HALF = sp.Integer(0), sp.Integer(1), sp.Rational(1, 2)


def say(*a):
    if not args.quiet:
        print(*a, flush=True)


# ---------------------------------------------------------------- series in eps (copied from parity_test_field.py)
def conv(u, v):
    return [expand(sum((u[i] * v[k - i] for i in range(k + 1)), ZERO)) for k in range(N)]


def ladd(*ss):
    return [expand(sum((s[k] for s in ss), ZERO)) for k in range(N)]


def lscale(a, c):
    return [expand(c * v) for v in a]


def lshift(a, k):
    return ([ZERO] * k + list(a))[:N]


def ldx(a):
    return [expand(sp.diff(v, x)) for v in a]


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
        on_w, on_mu = part in ("all", "w"), part in ("all", "mu")
        a = [expand(sum((w[i] * sp.diff(s.a[k - i], th) for i in range(k + 1)), ZERO)) if on_w else ZERO
             for k in range(N)]
        b = [expand(sum(((w[i] * sp.diff(s.b[k - i], th) if on_w else 0) + (mu[i] * s.b[k - i] if on_mu else 0)
                           for i in range(k + 1)), ZERO)) for k in range(N)]
        return Ser(a, b)

    def inv(s):
        """1/s for s_0 = 1 exactly."""
        assert s.a[0] == 1 and s.b[0] == 0
        out = Ser(lconst(1), [ZERO] * N)
        for k in range(1, N):
            accA = sum((s.a[i] * out.a[k - i] for i in range(1, k + 1)), ZERO)
            accB = sum((s.a[i] * out.b[k - i] + s.b[i] * out.a[k - i] for i in range(1, k + 1)), ZERO)
            out.a[k], out.b[k] = expand(-accA), expand(-accB)
        return out


ONE_S = Ser(lconst(1))
ONE_M_EPS = Ser([ONE, -ONE] + [ZERO] * (N - 2))


# ---------------------------------------------------------------- polynomials in x
def xcoef(e):
    """{power of x: coefficient}; powers may be negative."""
    d = {}
    for t in sp.Add.make_args(expand(e)):
        if t == 0:
            continue
        n_, d_ = sp.fraction(t)
        if d_.has(x):                      # a denominator such as 2 l x + 4 x: pull the x out
            t = n_ / sp.factor(d_)
        c, j = ONE, 0
        for a_ in sp.Mul.make_args(t):         # the power of x of the term, whatever its form
            if not a_.has(x):
                c = c * a_
            elif a_ == x:
                j = j + 1
            elif a_.is_Pow and a_.base == x:
                j = j + a_.exp
            else:
                raise ValueError(f"term {t} is not a monomial in x")
        j = int(j) if sp.sympify(j).is_Integer else sp.expand(j)
        d[j] = d.get(j, ZERO) + c
    return {j: expand(c) for j, c in d.items() if not iz(c)}


def xint(e):
    out = ZERO
    for j, c in xcoef(e).items():
        assert j != -1
        out += c * x ** (j + 1) / (j + 1)
    return expand(out)


def xint_from1(e):
    anti = xint(e)
    return expand(anti - anti.subs(x, 1))


conds = []          # (name, expression): a resonant term that did not vanish


def xinv(e, r, name):
    """Y with (x d_x - r) Y = e. The resonant x^r term of e is recorded in `conds` and dropped."""
    out = ZERO
    for j, c in xcoef(e).items():
        if expand(j - r) == 0:
            conds.append((name, c))
        else:
            out += c * x ** j / (j - r)
    return expand(out)


# ---------------------------------------------------------------- the l term, as built (mutated) and as true
LAM0, LAM1 = ELL, ELL * (ELL - 1)                       # true Lam = l + eps l (l-1)
M_LAM0, M_LAM1 = LAM0, LAM1
if MUT == "signL":
    M_LAM0, M_LAM1 = -ELL, -ELL * (ELL - 1)
elif MUT == "halfL":
    M_LAM0, M_LAM1 = 2 * ELL, 2 * ELL * (ELL - 1)
elif MUT == "shift":
    M_LAM0, M_LAM1 = ELL + 1, (ELL + 1) * ELL
elif MUT == "coefL":
    M_LAM1 = ELL * (ELL + 1)
SIGT = -1 if MUT == "signT" else 1                      # sign of T in the constraint when it is built / checked
FREE = MODE == "free"


def kfree(k):
    """the free x K_k of D_k for the test field: #35's f (K_0 = 2 f) and Kt_k; zero in reg mode"""
    if MODE != "free":
        return ZERO
    return 2 * f if k == 0 else Kt[k]


# ---------------------------------------------------------------- the construction
S, D, G, B, Q = Ser(), Ser(), Ser(), Ser(), Ser()
D.a[0] = 2 * x * F
xtau = lambda A: A.tau().scale(x)


def cser():
    sg = 1 if MUT == "signG" else -1
    return Ser([ONE] + [sg * G.a[k] for k in range(1, N)], [ZERO] * N)


def Wser(c, onepB):
    """the factor W of the l term: Lam W Q with W = 1 (true), 1/c (noc), 1/b (noa2)"""
    if MUT == "noc":
        return c.inv().a
    if MUT == "noa2":
        return onepB.inv().a
    return lconst(1)


def build_Q0():
    Q.b[0] = expand(q[0] * x ** M_LAM0)
    S.b[0] = expand(x * sp.diff(Q.b[0], x))


def solve_Dtest(k, c, B_):
    """D.b[k] of the test field: from (A) (free, reg) or from the constraint (con)."""
    Sx2, St = S.dx().scale(x ** 2), xtau(S)
    cBD = c * B_ * D
    low = sum((c.a[i] * (x * sp.diff(D.b[k - i], x) - D.b[k - i]) for i in range(1, k + 1)), ZERO)
    Rk = expand(Sx2.b[k] + St.b[k] - cBD.b[k + 1] + cBD.b[k] - low)
    if MODE == "con":
        # D = x (T Q + S) / c at order k, T Q = sum_i (w_i d_theta + mu_i) Q_{k-i}
        TQ = Q.tau()
        rhs = ladd(lscale(TQ.b, SIGT), S.b)
        Dk = expand(x * conv(rhs, c.inv().a)[k])
        D.b[k] = Dk
        res = expand(Rk - (x * sp.diff(Dk, x) - Dk))
        return Rk, res
    D.b[k] = expand(xinv(Rk, 1, f"A order {k} pert: x^1 term (x log x)") + x * kfree(k))
    return Rk, ZERO


A_resid = []
build_Q0()
c = cser()
onepB = ONE_S + B
Rk0, r0 = solve_Dtest(0, c, B)
A_resid.append(r0)
for k in range(1, NORD + 1):
    P_ = (S + D).scale(HALF)
    M_ = (S - D).scale(HALF)
    # background: B_{k+1}, G_k, S_k, D_k as #35 (test mode: no dB, dG)
    onepB = ONE_S + B
    rest = B.dx().scale(x).shift(1) - (onepB * (P_ * P_ + M_ * M_)).shift(2) + ONE_M_EPS * onepB * B
    B.a[k + 1] = expand(-rest.a[k + 1])
    onepB = ONE_S + B
    c = cser()
    rhs = ONE_M_EPS * c * B
    r0 = xcoef(rhs.a[k + 1]).get(0, ZERO)
    if r0 != 0:
        conds.append((f"E1 order {k + 1} bg: x^0 term (log x in c)", r0))
    G.a[k] = xint_from1(-rhs.a[k + 1] / x)
    c = cser()
    num = D.dx().scale(x ** 2) - (c * S.dx()).scale(x) + xtau(D)
    Snew = (num * (c * ONE_M_EPS * onepB).inv()).shift(1)
    S.a[k] = Snew.a[k]
    # test field: (B)
    Nb = (num * (c * onepB).inv()).b
    W = Wser(c, onepB)
    lamw = [expand(M_LAM0 * W[i] + (M_LAM1 * W[i - 1] if i >= 1 else 0)) for i in range(N)]
    src = S.b[k - 1] + sum((lamw[i] * Q.b[k - i] for i in range(1, k + 1)), ZERO) + Nb[k - 1]
    Q.b[k] = expand(xinv(src, M_LAM0, f"B order {k} pert: x^{M_LAM0} term (log x in Q)") + q[k] * x ** M_LAM0)
    S.b[k] = expand(x * sp.diff(Q.b[k], x))
    # background D_k from (A)
    cBD = c * B * D
    Sx2, St = S.dx().scale(x ** 2), xtau(S)
    low_a = sum((c.a[i] * (x * sp.diff(D.a[k - i], x) - D.a[k - i]) for i in range(1, k + 1)), ZERO)
    Ra = expand(Sx2.a[k] + St.a[k] - cBD.a[k + 1] + cBD.a[k] - low_a)
    r1 = xcoef(Ra).get(1, ZERO)
    if r1 != 0:
        conds.append((f"A order {k} bg: x^1 term (x log x at the centre)", r1))
    D.a[k] = expand(x * xint(expand((Ra - r1 * x) / x ** 2)) + x * K[k])
    Rk, rA = solve_Dtest(k, c, B)
    A_resid.append(rA)
    say(f"order {k}: done  [{time.time() - T0:.1f} s]")
c = cser()
onepB = ONE_S + B

# ---------------------------------------------------------------- C2 structure
struct_fail = []


def check_poly(name, e, parity, lowest, drop=ZERO, base=0):
    """every power x^j of e must have j - base of the given parity and at least `lowest`"""
    for j, cf in xcoef(expand(e - drop)).items():
        off = expand(j - base)
        if not off.is_Integer or off % 2 != parity or off < lowest:
            struct_fail.append(f"{name}: term x^{j}, coefficient {sp.factor(cf)}")


for k in range(1, NORD + 1):
    check_poly(f"S_{k} bg", S.a[k], 0, 2)
    check_poly(f"D_{k} bg - xK_{k}", D.a[k], 1, 3, drop=x * K[k])
    check_poly(f"G_{k} bg", G.a[k], 0, 0)
    check_poly(f"B_{k + 1} bg", B.a[k + 1], 0, 2)
    if not iz(G.a[k].subs(x, 1)):
        struct_fail.append(f"G_{k} bg(1) != 0")
for k in range(0, NORD + 1):
    if MODE == "con":
        drop = xcoef(D.b[k]).get(1, ZERO) * x if (not SYM and ELL == 0) else ZERO
    else:
        drop = x * kfree(k)
    if SYM:      # powers measured from x^l: Q, S in x^l E, D in x^(l+1) E
        check_poly(f"Q_{k} pert", Q.b[k], 0, 0, base=ELL)
        check_poly(f"S_{k} pert", S.b[k], 0, 0, base=ELL)
        check_poly(f"D_{k} pert", D.b[k], 1, 1, base=ELL)
    else:
        check_poly(f"Q_{k} pert", Q.b[k], ELL % 2, ELL)
        check_poly(f"S_{k} pert", S.b[k], ELL % 2, ELL if ELL >= 1 else 2)
        check_poly(f"D_{k} pert - xK_{k}", D.b[k], (ELL + 1) % 2, ELL + 1 if ELL >= 1 else 3, drop=drop)

# ---------------------------------------------------------------- C3 the exact equations, raw form
def tau_list(a, with_mu):
    return [expand(sum((w[i] * sp.diff(a[k - i], th) + (mu[i] * a[k - i] if with_mu else 0)
                           for i in range(k + 1)), ZERO)) for k in range(N)]


def first_nonzero(res):
    for k, e in enumerate(res):
        if not iz(e):
            return k
    return None


cl = c.a
Bl = B.a
OM = [ONE, -ONE] + [ZERO] * (N - 2)
X1 = lconst(x)
LAMT = [sp.sympify(LAM0), sp.sympify(LAM1)] + [ZERO] * (N - 2)          # the true Lam, whatever was built
onepBl = ladd(lconst(1), Bl)
cb = conv(cl, onepBl)


def raw(Sl, Dl, with_mu, Ql=None):
    """eps E3 / eps^(1/2), eps E4 / eps^(1/2), background (c, B), l term (Lam/2) c b Q:
    R3 = eps x(x-c) P_x + eps x d_tau P - (1-eps) c B P + eps c P - c S/2 + (Lam/2) c b Q
    R4 = eps x(x+c) M_x + eps x d_tau M + (1-eps) c B M - eps c M + c S/2 - (Lam/2) c b Q"""
    Pl = [expand((Sl[i] + Dl[i]) / 2) for i in range(N)]
    Ml = [expand((Sl[i] - Dl[i]) / 2) for i in range(N)]
    omcB = conv(OM, conv(cl, Bl))
    lq = lscale(conv(LAMT, conv(cb, Ql)), HALF) if Ql is not None else [ZERO] * N
    r3 = ladd(lshift(lscale(conv(ladd(X1, lscale(cl, -1)), ldx(Pl)), x), 1),
              lshift(lscale(tau_list(Pl, with_mu), x), 1),
              lscale(conv(omcB, Pl), -1),
              lshift(conv(cl, Pl), 1),
              lscale(conv(cl, Sl), -HALF), lq)
    r4 = ladd(lshift(lscale(conv(ladd(X1, cl), ldx(Ml)), x), 1),
              lshift(lscale(tau_list(Ml, with_mu), x), 1),
              conv(omcB, Ml),
              lscale(lshift(conv(cl, Ml), 1), -1),
              lscale(conv(cl, Sl), HALF), lscale(lq, -1))
    return r3, r4


raw_bg = raw(S.a, D.a, False)
raw_pt = raw(S.b, D.b, True, Q.b)
Pa = [expand((S.a[i] + D.a[i]) / 2) for i in range(N)]
Ma = [expand((S.a[i] - D.a[i]) / 2) for i in range(N)]
e1 = ladd(lshift(lscale(ldx(cl), x), 1), lscale(conv(OM, conv(cl, Bl)), -1))
e2 = ladd(lshift(lscale(ldx(Bl), x), 1), lscale(lshift(conv(onepBl, ladd(conv(Pa, Pa), conv(Ma, Ma))), 2), -1),
          conv(OM, conv(onepBl, Bl)))
orders = {"E1": first_nonzero(e1), "E2": first_nonzero(e2), "E3": first_nonzero(raw_bg[0]),
          "E4": first_nonzero(raw_bg[1]), "E3t": first_nonzero(raw_pt[0]), "E4t": first_nonzero(raw_pt[1])}
# S = x Q_x at every order (true definition)
sq_bad = [k for k in range(NORD + 1) if not iz(S.b[k] - x * sp.diff(Q.b[k], x))]

# ---------------------------------------------------------------- C4 the constraint
TQ = Q.tau()
cD_over_x = conv(cl, [expand(v / x) for v in D.b])
phi = ladd(cD_over_x, lscale(TQ.b, -SIGT), lscale(S.b, -1))
phi_nonzero = [k for k in range(NORD + 1) if not iz(phi[k])]
A_nonzero = [k for k in range(NORD + 1) if not iz(A_resid[k])]

# ---------------------------------------------------------------- C0 against parity_test_field.py (run, not copied)
c0 = {"ran": False, "bg": [], "pert": []}
ns35 = None
if not args.no35:
    src35 = open(args.p35).read()
    ns35 = {"__name__": "parity_test_field_ref", "__file__": args.p35}
    old_argv, sys.argv = sys.argv, [args.p35, "--order", str(NORD), "--quiet"]
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            exec(compile(src35, args.p35, "exec"), ns35)
    except SystemExit as e:
        c0["rc35"] = e.code
    finally:
        sys.argv = old_argv
    c0["ran"] = True
    c0["out35"] = buf.getvalue()
    same = lambda a_, b_: iz(sp.sympify(a_) - sp.sympify(b_))
    for k in range(1, NORD + 1):
        for nm, mine, ref in (("S", S.a, ns35["S"].a), ("D", D.a, ns35["D"].a), ("G", G.a, ns35["G"].a)):
            if not same(mine[k], ref[k]):
                c0["bg"].append(f"{nm}_{k}")
        if not same(B.a[k + 1], ns35["B"].a[k + 1]):
            c0["bg"].append(f"B_{k + 1}")
    if not same(D.a[0], ns35["D"].a[0]):
        c0["bg"].append("D_0")
    if not SYM and ELL == 0 and MODE == "free":
        for k in range(0, NORD + 1):
            if not same(S.b[k], ns35["S"].b[k]):
                c0["pert"].append(f"S_{k}")
            if not same(D.b[k], ns35["D"].b[k]):
                c0["pert"].append(f"D_{k}")

# ---------------------------------------------------------------- dump and the l -> 0 limit of the symbolic series
if args.dump:
    import pickle
    with open(args.dump, "wb") as fh:
        pickle.dump({nm: [sp.srepr(v) for v in lst] for nm, lst in
                     (("Q", Q.b[:NORD + 1]), ("S", S.b[:NORD + 1]), ("D", D.b[:NORD + 1]))}, fh)
lim0 = None
if args.limit0:
    import pickle
    assert not SYM and ELL == 0 and MODE == "con", "--limit0 compares against an l = 0 con run"
    with open(args.limit0, "rb") as fh:
        ref = pickle.load(fh)
    ell_sym = sp.Symbol("ell", positive=True)
    lim0 = []
    for nm, mine in (("Q", Q.b), ("S", S.b), ("D", D.b)):
        for k in range(NORD + 1):
            e = sp.sympify(eval(ref[nm][k], {**vars(sp), "Symbol": sp.Symbol}))
            if not iz(e.subs(ell_sym, 0) - mine[k]):
                lim0.append(f"{nm}_{k}")

# ---------------------------------------------------------------- report
if not args.quiet:
    print(f"\n--- test-field series, l = {ELL}, mode {MODE}")
    for k in range(0, NORD + 1):
        print(f"order {k}:")
        print(f"   Q_{k} = {sp.collect(Q.b[k], x)}")
        print(f"   S_{k} = {sp.collect(S.b[k], x)}")
        print(f"   D_{k} = {sp.collect(D.b[k], x)}")
print(f"\nl = {ELL}, mode {MODE}, order N = {NORD}, mutate {MUT}, {time.time() - T0:.1f} s")
results = {}
if c0["ran"]:
    ok0 = not c0["bg"] and not c0["pert"]
    results["C0"] = (ok0, f"background differs from #35 at {c0['bg']}; test field differs at {c0['pert']}"
                     + ("" if (not SYM and ELL == 0 and MODE == "free") else " (test field compared at l = 0 free only)"))
else:
    results["C0"] = (None, "parity_test_field.py not run (--no35)")
results["C1"] = (not conds, f"{len(conds)} resonant term(s)")
results["C2"] = (not struct_fail, f"{len(struct_fail)} violation(s)")
bg_ok = orders["E1"] == NORD + 2 and orders["E2"] == NORD + 2 and orders["E3"] == NORD + 1 and orders["E4"] == NORD + 1
pt_ok = orders["E3t"] == NORD + 1 and orders["E4t"] == NORD + 1 and not sq_bad
results["C3"] = (bg_ok and pt_ok, "first nonzero orders of the raw residuals: "
                 + ", ".join(f"{k} {v}" for k, v in orders.items())
                 + f"; wanted E3, E4, E3t, E4t at {NORD + 1}, E1, E2 at {NORD + 2}; S != x Q_x at orders {sq_bad}")
if MODE == "con":
    results["C4"] = (not A_nonzero, f"(A) residual of the D built from the constraint nonzero at orders {A_nonzero}")
elif not SYM and ELL == 0:
    results["C4"] = (None, "l = 0 free: q decouples and the constraint only defines it (nothing to check)")
else:
    results["C4"] = (not phi_nonzero, f"constraint residual Phi nonzero at orders {phi_nonzero}")
if lim0 is not None:
    results["C0b"] = (not lim0, f"the l -> 0 limit of the symbolic con series differs from the l = 0 con series at {lim0}")
for nm, (ok, msg) in results.items():
    print(f"{nm}: {'N/A ' if ok is None else ('PASS' if ok else 'FAIL')}  {msg}")
for nm, e in conds:
    print("RESONANCE", nm, ":\n    ", sp.factor(e))
for s_ in struct_fail[:12]:
    print("STRUCTURE", s_)
for k in (phi_nonzero[:2] if results["C4"][0] is not None else []):
    print(f"CONSTRAINT Phi_{k} =\n    ", sp.factor(phi[k]))
for k in A_nonzero[:2]:
    print(f"(A) residual order {k} =\n    ", sp.factor(A_resid[k]))
failed = [k for k, (ok, _) in results.items() if ok is False]
print("FAILED:", ",".join(failed) if failed else "none")
sys.exit(1 if failed else 0)
