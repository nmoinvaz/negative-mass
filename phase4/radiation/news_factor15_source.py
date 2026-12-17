"""L1' of #15: the charges of PP's small-eps pair as exact algebra in eps (sympy), checked symbolically.

PP eq. (20): h2 = h, h1 = h + eps, a1 = (h1 - h2)^2/(2 h2), a2 = -(h1 - h2)^2/(2 h1), k = 1.  Ring radius A_i = sqrt(2 h_i),
particle mass m_i = a_i/A_i (PP's printed m^(1), m^(2); the near-particle limit of mu confirms it in news_factor15_linear.py M1),
D = m1 (A1 - A2) (the dipole of the pair), A = sqrt(2h).

 R1  a1/h1 + a2/h2 = 0 exactly (no outer string), i.e. m1/A1 + m2/A2 = 0: forces on the strut balance
 R2  Q = a1 + a2 = eps^3/(2 h1 h2) exactly
 R3  to leading order in eps:  Q = 2D,  m1 + m2 = D/A,  strut energy -tau_c (A1 - A2) = -D/A,
     boost charge of the points m1 A1 + m2 A2 = 2D, of the strut -tau_c (A1^2 - A2^2)/2 = -D,  total D
     (tau_c = m1/A1, the strut between the two hyperbolae)
 R4  monopole of points + strut = 0 at leading order (the effective source is the conserved p = 0 pole-dipole)

R1-R4 are symbolic: the leading coefficient of each series is compared with the stated value as a sympy expression.

usage: python news_factor15_source.py [--mutate=NAME]   exit 0 all hold, 1 one fails, 2 mutation fires nothing
NAME in swap_masses, drop_strut_energy, wrong_dipole, plus_a2
"""
import sys
import sympy as sp

mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in ("swap_masses", "drop_strut_energy", "wrong_dipole", "plus_a2"), mutate

e, h = sp.symbols("epsilon h", positive=True)
h2 = h
h1 = h + e
a1 = (h1 - h2)**2/(2*h2)
a2 = -(h1 - h2)**2/(2*h1)
if mutate == "plus_a2":
    a2 = -a2
A1 = sp.sqrt(2*h1)
A2 = sp.sqrt(2*h2)
A = sp.sqrt(2*h)
m1 = a1/A1
m2 = a2/A2
if mutate == "swap_masses":
    m1, m2 = m2, m1
d = A1 - A2
D = m1*d
if mutate == "wrong_dipole":
    D = m1*d*2
tau = m1/A1


def lead(expr, order):
    """coefficient of eps^order of the series of expr (after requiring all lower orders to vanish)"""
    s = sp.series(sp.simplify(expr), e, 0, order + 1).removeO()
    for k in range(order):
        if sp.simplify(s.coeff(e, k)) != 0:
            return sp.nan
    return sp.simplify(s.coeff(e, order))


fails = []


def verdict(name, ok, text):
    print(f"  {name} {text}  {'PASS' if ok else 'FAIL'}")
    if not ok:
        fails.append(name)


print(f"mutation: {mutate}")
verdict("R1", sp.simplify(a1/h1 + a2/h2) == 0 and sp.simplify(m1/A1 + m2/A2) == 0,
        "a1/h1 + a2/h2 = 0 and m1/A1 + m2/A2 = 0 exactly")
verdict("R2", sp.simplify(a1 + a2 - e**3/(2*h1*h2)) == 0, "Q = a1 + a2 = eps^3/(2 h1 h2) exactly")


def ratio(expr, unit):
    """leading eps^3 coefficient of expr divided by that of unit, as an expression in h"""
    return sp.simplify(lead(expr, 3)/lead(unit, 3))


Dl = D
r_Q = ratio(a1 + a2, Dl)
r_M = ratio((m1 + m2)*A, Dl)
estrut = -tau*d*A if mutate != "drop_strut_energy" else sp.Integer(0)
r_E = ratio(estrut, Dl)
r_Kp = ratio(m1*A1 + m2*A2, Dl)
r_Ks = ratio(-tau*(A1**2 - A2**2)/2, Dl)
print(f"  Q/D = {r_Q};  (m1 + m2) A/D = {r_M};  strut energy A/D = {r_E};  K_points/D = {r_Kp};  K_strut/D = {r_Ks}")
verdict("R3", (r_Q, r_M, r_E, r_Kp, r_Ks) == (2, 1, -1, 2, -1),
        "Q = 2D, m1 + m2 = D/A, strut energy = -D/A, K_points = 2D, K_strut = -D")
verdict("R4", r_M + r_E == 0 and r_Kp + r_Ks == 1,
        "monopole of points + strut = 0 and total boost charge = D at leading order")

if mutate is not None and not fails:
    print("MUTATION FIRED NOTHING")
    sys.exit(2)
print("FAILED:" if fails else "all hold", fails if fails else "")
sys.exit(1 if fails else 0)
