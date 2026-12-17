"""#16: PP's Weyl masses of the exact BS pair against the 1PN rest masses of Phase 3. Checks B1-B7 of mass_sum16.md.

The exact BS metric is PP eqs. (18)-(20) of gr-qc/9806114 (news_factor15_lib.py): h2 = h, h1 = h + ep, a1 = (h1 - h2)^2/(2 h2),
a2 = -(h1 - h2)^2/(2 h1), k = 1, A_i = sqrt(2 h_i) the hyperbola radii, m^(i) = a_i/A_i (PP's masses), m = ep^2/(2h)^(3/2),
d = A1 - A2. On the slice t = 0 the metric is of Weyl form with psi = mu/2 and gamma = 0 on the axis (B2).

The map (argued in mass_sum16.md, tested here and in mass_sum16_planted.py): mu_i = m^(i) exp(-psi_e(i)), psi_e(i) the finite part
of psi at particle i left after the particle's own -m^(i)/s is removed (B1). Then B3-B6 test it against Phase 3.

 B1  near-particle extraction from the exact metric (mpmath): m^(i) and psi_e(i) against the closed forms
 B2  lambda + mu = 0 on the axis at t = 0 (Weyl form, gamma = 0 on the axis)
 B3  sum(mu) = -m^2/d, E_tot = 0, |mu2| = mu1 (1 + mu1/d), all at O(m^2/d)  (sympy limits)
 B4  Phase 3 proper-separation acceleration (collinear.py, Blanchet eq. 203 at rest) vanishes at O(m^2/d^3)
 B5  1PN centre-of-energy integral G = sum mu_A x_A (1 - mu_B/(2d)) = BS boost charge D = m d
 B6  Komar relation m^(i) = mu_i (1 - mu_j/d); sum m^(i) = E_tot + E_int; strut energy of #15 = -E_int
 B7  Ivanov's (en6) equals -E_tot/d^2; its static point D = mu^2/(2|dmu|) is d for the BS pair

usage: python mass_sum16_map.py [--mutate=NAME]    exit 0 all hold, 1 a check fails, 2 the mutation fires nothing
NAME in identity_map, opposite_map, swap_psi, half_map, positive_only, wrong_m, lam_sign, ivanov_sign
"""
import contextlib
import importlib.util
import io
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import news_factor15_lib as L                                  # noqa: E402  (sets mp.dps = 150)

MUTATIONS = ("identity_map", "opposite_map", "swap_psi", "half_map", "positive_only", "wrong_m", "lam_sign", "ivanov_sign")
mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in MUTATIONS, mutate

fails = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))
    if not ok:
        fails.append(name)


# ------------------------------------------------------------------------------------------------- B1, B2 (numeric)
EPS, H = mp.mpf("0.3"), mp.mpf(1)
a1n, h1n, a2n, h2n, kn = L.params20(EPS, H)
A1n, A2n = mp.sqrt(2*h1n), mp.sqrt(2*h2n)
exact_m = {1: a1n/A1n, 2: a2n/A2n}
exact_psi_e = {1: EPS/(2*h1n), 2: -EPS/(2*h2n)}               # from -2 a_j/R_j with R_j = eps at the other particle
s = mp.mpf(10)**-40
tol = mp.mpf(10)**-30
for i, Ai in ((1, A1n), (2, A2n)):
    def mu_at(x, s=s, Ai=Ai):
        zz, rr = Ai + s*x, s*mp.sqrt(1 - x*x)
        return L.lam_mu(0, rr, zz, a1n, h1n, a2n, h2n, kn)[1]
    avg_smu = mp.quad(lambda x: s*mu_at(x), [-1, 1])/2          # angle average of s mu
    m_ext = -avg_smu/2
    ref_m = exact_m[i] if mutate != "wrong_m" else exact_m[i]/2
    check(f"B1 particle {i}: s mu -> -2 m^(i) (m^(i) = a_i/A_i)", abs(m_ext/ref_m - 1) < tol,
          f"m_ext = {mp.nstr(m_ext, 20)}  a_i/A_i = {mp.nstr(exact_m[i], 20)}  rel {mp.nstr(m_ext/ref_m - 1, 3)}")
    avg_fin = mp.quad(lambda x: mu_at(x) + 2*exact_m[i]/s, [-1, 1])/2
    psi_e = avg_fin/2
    check(f"B1 particle {i}: finite part psi_e = {'eps/(2 h1)' if i == 1 else '-eps/(2 h2)'}", abs(psi_e/exact_psi_e[i] - 1) < tol,
          f"psi_e = {mp.nstr(psi_e, 20)}  closed form {mp.nstr(exact_psi_e[i], 20)}  rel {mp.nstr(psi_e/exact_psi_e[i] - 1, 3)}")

sgn_l = -1 if mutate == "lam_sign" else 1
zs = {"inside": A2n/2, "gap": (A1n + A2n)/2, "outside": 3*A1n/2,
      "near 1 (+)": A1n + mp.mpf(10)**-20, "near 1 (-)": A1n - mp.mpf(10)**-20,
      "near 2 (+)": A2n + mp.mpf(10)**-20, "near 2 (-)": A2n - mp.mpf(10)**-20}
for name, zz in zs.items():
    lam, mu = L.lam_mu(0, 0, zz, a1n, h1n, a2n, h2n, kn)
    val = lam + sgn_l*mu
    check(f"B2 axis {name}: lambda + mu = 0", abs(val) < tol, f"{mp.nstr(val, 3)}")

# ------------------------------------------------------------------------------------------------- B3-B7 (symbolic)
ep, h = sp.symbols("ep h", positive=True)
h2, h1 = h, h + ep
a1, a2 = (h1 - h2)**2/(2*h2), -(h1 - h2)**2/(2*h1)
A1, A2 = sp.sqrt(2*h1), sp.sqrt(2*h2)
m1, m2 = a1/A1, a2/A2
mm = ep**2/(2*h)**sp.Rational(3, 2)
dd = A1 - A2
pe1, pe2 = ep/(2*h1), -ep/(2*h2)                              # B1 closed forms
unit = mm**2/dd                                               # m^2/d, the order of the sum of the masses


def mapped():
    if mutate == "identity_map":
        return m1, m2
    if mutate == "opposite_map":
        return m1*sp.exp(pe1), m2*sp.exp(pe2)
    if mutate == "swap_psi":
        return m1*sp.exp(-pe2), m2*sp.exp(-pe1)
    if mutate == "half_map":
        return m1*sp.exp(-pe1/2), m2*sp.exp(-pe2/2)
    if mutate == "positive_only":
        return m1*sp.exp(-pe1), m2
    return m1*sp.exp(-pe1), m2*sp.exp(-pe2)


mu1, mu2 = mapped()


def lim(expr):
    return sp.simplify(sp.limit(expr, ep, 0, "+"))


print("derived masses, series in ep:  mu1/m =", sp.series(mu1/mm, ep, 0, 2), "   mu2/m =", sp.series(mu2/mm, ep, 0, 2))
print("PP masses, series in ep:      m1/m =", sp.series(m1/mm, ep, 0, 2), "   m2/m =", sp.series(m2/mm, ep, 0, 2))
Etot = mu1 + mu2 - mu1*mu2/dd
c_sum, c_E, c_rig = lim((mu1 + mu2)/(-unit)), lim(Etot/unit), lim((-mu2 - mu1*(1 + mu1/dd))/unit)
check("B3a sum(mu)/(-m^2/d) -> 1", c_sum == 1, f"limit {c_sum}")
check("B3b E_tot/(m^2/d) -> 0", c_E == 0, f"limit {c_E}")
check("B3c (|mu2| - mu1 (1 + mu1/d))/(m^2/d) -> 0", c_rig == 0, f"limit {c_rig}")
print("     (PP masses unmapped: sum(m^(i))/(m^2/d) ->", lim((m1 + m2)/unit), ", E_tot of the PP masses/(m^2/d) ->",
      lim((m1 + m2 - m1*m2/dd)/unit), ")")

# B4: Phase 3 acceleration, the function of collinear.py itself (stdout of that script silenced)
spec = importlib.util.spec_from_file_location("collinear", os.path.join(HERE, "..", "..", "phase3", "collinear.py"))
col = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(col)
c = col.eps
M1, M2, dsym = sp.symbols("M1 M2 dsym", positive=True)
mu1s, mu2s = M1, M2                                           # M2 carries its sign: mu2 < 0
a1r = col.acc(mu1s, mu2s, 1, 0, 0, dsym)
a2r = col.acc(mu2s, mu1s, -1, 0, 0, dsym)
amid0 = ((a1r + a2r)/2).subs(c, 0)
delta = (a1r - a2r + c*amid0**2*dsym).subs(c, 1)             # as collinear.py: Born-rigid term a_mid^2 d at O(1/c^2)
Etot_s = (M1 + M2 - M1*M2/dsym)
sub = {M1: mu1, M2: mu2, dsym: dd}
check("B4a Phase 3 proper-separation acceleration at rest, /(m^2/d^3) -> 0", lim(delta.subs(sub)/(unit/dd**2)) == 0,
      f"limit {lim(delta.subs(sub)/(unit/dd**2))}")
check("B4b identity: that acceleration = -E_tot/d^2 to O(m^2/d^3)", lim((delta + Etot_s/dsym**2).subs(sub)/(unit/dd**2)) == 0,
      f"limit {lim((delta + Etot_s/dsym**2).subs(sub)/(unit/dd**2))}")

# B5: boost charge
Dcharge = mm*dd
G = mu1*A1*(1 - mu2/(2*dd)) + mu2*A2*(1 - mu1/(2*dd))
c_G, c_orig = lim(G/Dcharge), lim(A2*Etot/Dcharge)
check("B5a G/D -> 1", c_G == 1, f"limit {c_G}")
check("B5b origin dependence A2 E_tot/D -> 0", c_orig == 0, f"limit {c_orig}")

# B6: Komar relation and the strut of #15
r1 = lim((m1 - mu1*(1 - mu2/dd))/unit)
r2 = lim((m2 - mu2*(1 - mu1/dd))/unit)
check("B6a m^(i) = mu_i (1 - mu_j/d) to O(m^2/d)", r1 == 0 and r2 == 0, f"limits {r1}, {r2}")
Eint = -mu1*mu2/dd
r3 = lim((m1 + m2 - (Etot + Eint))/unit)
check("B6b sum m^(i) = E_tot + E_int to O(m^2/d)", r3 == 0, f"limit {r3}")
tau_c = m1/A1                                                 # tension of the effective strut of #15
r4 = lim((tau_c*dd - Eint)/unit)
check("B6c strut energy -tau (A1 - A2) of #15 = -E_int to O(m^2/d)", r4 == 0, f"limit {r4}")

# B7: Ivanov's equation (en6)
Dpos = sp.Symbol("Dpos", positive=True)
sign_i = -1 if mutate == "ivanov_sign" else 1
dm_s, mu_s = sp.symbols("dm_s mu_s", real=True)
ddot = -2*sign_i*dm_s/Dpos**2 - mu_s**2/Dpos**3              # (en6)
q1, q2 = (mu_s + dm_s), (-mu_s + dm_s)                        # his masses +-mu + dmu
Etot_iv = q1 + q2 - q1*q2/Dpos
check("B7a (en6) = -E_tot/d^2 up to the dmu^2/d term of E_tot", sp.simplify(ddot + Etot_iv/Dpos**2 + dm_s**2/Dpos**3) == 0,
      f"difference {sp.simplify(ddot + Etot_iv/Dpos**2)}")
static = sp.solve(sp.Eq(ddot, 0), Dpos)
check("B7b static point of (en6) is D = mu^2/(2|dmu|) (dmu < 0), not the printed D = 2|dmu|",
      len(static) == 1 and sp.simplify(static[0] - mu_s**2/(-2*dm_s)) == 0 and sp.simplify(static[0] - (-2*dm_s)) != 0,
      f"solution {static}")
mu_iv = sp.sqrt(-mu1*mu2)                                     # his mu from mu1 mu2 = -(mu^2 - dmu^2)
dm_iv = (mu1 + mu2)/2
Dstat = mu_iv**2/(-2*dm_iv)
check("B7c the BS pair (mapped masses) sits at his static point: D_static/d -> 1", lim(Dstat/dd) == 1, f"limit {lim(Dstat/dd)}")

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
if mutate:
    print(f"mutation {mutate} fired nothing")
    sys.exit(2)
print("ALL HOLD")
