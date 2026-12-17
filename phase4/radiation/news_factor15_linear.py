"""P1-P4, M1, D1, S1, T1 of #15 (criteria in news_factor15.md): the news of explicit linear sources by retarded
integrals of T^zz, compared with the exact Weyl/BS metric.  It shares nothing with the Weyl metric except the
reference values (news_S of news_factor15_lib, the same extraction that passed X1) and PP's printed numbers.

News of a conserved source far from it:  c(u, th) = sin^2(th) * integral d^3x' T^zz(t' = u + n.x', x')
(c = r h_+/2, h_+ = (1/2) sin^2 th * hbar^zz, hbar^zz = 4 int T^zz / r; G = c = 1).  Pieces, for one branch (z > 0):
  point mass m on z = A cosh(eta):  s2 m sinh^2(eta)/(cosh eta - c0 sinh eta),  sinh eta - c0 cosh eta = u/A
  string of tension tau along the axis outward from the particle: T^zz = -tau, u-dependent part s2 tau z+(A)
                                     z+(A) = (u c0 + sqrt(u^2 + s2 A^2))/s2
  strut of tension tau_c between the hyperbolae A2 < A1: T^zz = +tau_c, s2 tau_c (z+(A1) - z+(A2))
The other branch is c0 -> -c0.

Declared (before running): P1, P2 - retarded news of BOTH branches equals the exact news, ratio 1.
Result of that run: ratio 2 exactly.  Not met; reported as NOT MET below and in news_factor15.md.
Post hoc (written after seeing the ratio 2; the exit status follows these):
  M1  each particle's mass is a/A (near-particle limit of the exact mu); excludes half the mass as the cause
  D1  the advanced field has no support at scri+ points (future wedge) and the retarded field has it (control)
  P1b, P2b  retarded news of both branches = 2 x exact, i.e. exact = 1/2 (ret + adv) with adv = 0 there
  P4  one branch's news is mirror symmetric, so 1/2 (both branches) = one branch = the repo's single pair
  P3  one branch = the exact BS news
  P6  P2b and P3 repeated at 20 random (u, th) (seeded)
  P5  one branch = the repo's own single-pair expression (linearized_news.py, run unmodified) with D = eps^3/(2h)^2,
      a = sqrt(2h); the repo's expression plus its mirror pair is 2x
  S1  the dumbbell with PP's masses plus strut is the conserved p = 0 dipole: monopole 0, boost charge D
  T1  PP's printed news lines agree with each other; PP's printed masses equal a_i/A_i

usage: python news_factor15_linear.py [--mutate=NAME]   exit 0 post-hoc checks pass, 1 one fails, 2 nothing fired
NAME in string_sign, drop_strut, m_swap, mirror_off, wedge_point, mass_half, asym_branch, printed_exp, repo_mirror
"""
import os
import sys
import mpmath as mp
import sympy as sp
from news_factor15_lib import params20, lam_mu_parts, news_S

mp.mp.dps = 120
MUTS = ("string_sign", "drop_strut", "m_swap", "mirror_off", "wedge_point", "mass_half", "asym_branch", "printed_exp", "repo_mirror")
mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in MUTS, mutate

H = mp.mpf(1)
POINTS = [(mp.mpf(u), mp.mpf(th)) for u in ("-2", "-0.7", "0.5", "1.5") for th in ("0.5", "1.0", "1.5")]
TOL = mp.mpf(10)**-8


def point_c(m, A, u, c0):
    s2 = 1 - c0*c0
    X = (u/A + mp.sqrt((u/A)**2 + s2))/(1 - c0)
    sh = (X - 1/X)/2; ch = (X + 1/X)/2
    return s2*m*sh*sh/(ch - c0*sh)


def zplus(A, u, c0):
    s2 = 1 - c0*c0
    return (u*c0 + mp.sqrt(u*u + s2*A*A))/s2


def string_term(tau, A, u, c0):
    sgn = -1 if mutate == "string_sign" else 1
    return sgn*(1 - c0*c0)*tau*zplus(A, u, c0)


def both(branchfun, u, c0):
    tot = branchfun(u, c0)
    if mutate != "mirror_off":
        tot += branchfun(u, -c0)
    return tot


def cuu(fun, u, th):
    c0 = mp.cos(th)
    return mp.diff(lambda x: fun(x, c0), u, 2)


def weyl_n(A, u, th, a=mp.mpf(10)**-20, rs=(mp.mpf(10)**9, 2*mp.mpf(10)**9)):
    """c,uu per unit ring charge from the exact ring (same extraction as news_factor15_direct.py)"""
    ring = (a, A*A/2, mp.mpf(0), mp.mpf(1), mp.mpf(1))

    def hf(t, X, z):
        mu, lin, quad, fte = lam_mu_parts(t, X, z, *ring)
        lam = lin + quad
        x2 = z*z - t*t
        h = mp.zeros(4, 4)
        h[0, 0] = (z*z*mu - t*t*lam)/x2
        h[3, 3] = -(z*z*lam - t*t*mu)/x2
        h[0, 3] = h[3, 0] = z*t*(lam - mu)/x2
        h[1, 1] = -lam
        h[2, 2] = mu
        return h
    v = []
    for r in rs:
        e = (mp.cos(th), -mp.sin(th))
        v.append(r*news_S(hf, r + u, r*mp.sin(th), r*mp.cos(th), e))
    return (2*v[1] - v[0])/a


def printed_cuu(u, th, eps, expo=mp.mpf(5)/2):
    s2 = mp.sin(th)**2
    f = lambda x: eps**3*3*x*s2/(2*H*(x*x + 2*H*s2)**expo)
    return mp.diff(f, u)


fails = []
print(f"mutation: {mutate}")


def verdict(name, ok, text):
    print(f"  {name} {text}  {'PASS' if ok else 'FAIL'}")
    if not ok:
        fails.append(name)


# ---- one ring: particles + outward strings, both branches vs the exact ring
A = mp.mpf("1.3"); a = mp.mpf(1)


def branch_ring(u, c0):
    m = a/A
    return point_c(m, A, u, c0) + string_term(m/A, A, u, c0)


print("ring (A = 1.3, a = 1): retarded news of both branches / exact ring news")
ratios = []
for (u, th) in POINTS:
    ret = cuu(lambda x, c0: both(branch_ring, x, c0), u, th)
    wey = weyl_n(A, u, th)
    ratios.append(ret/wey)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  retarded {mp.nstr(ret,12):>16}  exact {mp.nstr(wey,12):>16}  ratio {mp.nstr(ret/wey,12)}")
R1 = sum(ratios)/len(ratios)
spread1 = max(abs(x - R1) for x in ratios)
print(f"  declared P1 (ratio 1 within 1e-8): ratio {mp.nstr(R1,12)}, spread {mp.nstr(spread1,3)}  "
      f"{'MET' if abs(R1 - 1) < TOL else 'NOT MET'}")
verdict("P1b", abs(R1 - 2) < TOL and spread1 < TOL, "ratio 2 within 1e-8 (exact = 1/2 retarded of both branches)")

# ---- dumbbell with PP's masses
eps = mp.mpf(10)**-20
a1, h1, a2, h2, k = params20(eps, H)
A1 = mp.sqrt(2*h1); A2 = mp.sqrt(2*h2)
m1 = a1/A1; m2 = a2/A2
if mutate == "m_swap":
    m1, m2 = m2, m1
tauc = m1/A1
D = eps**3/(2*H)**2


def branch_db(u, c0):
    s2 = 1 - c0*c0
    v = point_c(m1, A1, u, c0) + point_c(m2, A2, u, c0)
    if mutate != "drop_strut":
        v += s2*tauc*(zplus(A1, u, c0) - zplus(A2, u, c0))
    return v


def exact_bs(u, th):
    """c,uu of the exact BS metric at O(eps^3): -1 x PP's printed news (news_factor15_direct.py N1, 12 points)"""
    return -printed_cuu(u, th, eps)


print("dumbbell with PP's masses (eps = 1e-20): retarded news of both branches / exact BS news")
ratios = []
for (u, th) in POINTS:
    ret = cuu(lambda x, c0: both(branch_db, x, c0), u, th)
    ex = exact_bs(u, th)
    ratios.append(ret/ex)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  retarded/eps^3 {mp.nstr(ret/eps**3,12):>16}  exact/eps^3 {mp.nstr(ex/eps**3,12):>16}  ratio {mp.nstr(ret/ex,12)}")
R2 = sum(ratios)/len(ratios)
spread2 = max(abs(x - R2) for x in ratios)
print(f"  declared P2 (ratio 1 within 1e-8): ratio {mp.nstr(R2,12)}, spread {mp.nstr(spread2,3)}  "
      f"{'MET' if abs(R2 - 1) < TOL else 'NOT MET'}")
verdict("P2b", abs(R2 - 2) < TOL and spread2 < TOL, "ratio 2 within 1e-8")

# ---- P6: the same ratios at random (u, th), seeded, u in (-3, 3), th in (0.2, pi - 0.2)
import random
rng = random.Random(15)
print("P6 dumbbell at 20 random (u, th): retarded(both)/exact and one branch/exact")
rboth, rone = [], []
for _ in range(20):
    u = mp.mpf(rng.uniform(-3, 3))
    th = mp.mpf(rng.uniform(0.2, float(mp.pi) - 0.2))
    ex = exact_bs(u, th)
    rboth.append(cuu(lambda x, c0: both(branch_db, x, c0), u, th)/ex)
    rone.append(cuu(branch_db, u, th)/ex)
print(f"  u, th drawn from random.Random(15); both/exact in [{mp.nstr(min(rboth),12)}, {mp.nstr(max(rboth),12)}], "
      f"one/exact in [{mp.nstr(min(rone),12)}, {mp.nstr(max(rone),12)}]")
verdict("P6", all(abs(x - 2) < TOL for x in rboth) and all(abs(x - 1) < TOL for x in rone),
        "both/exact = 2 and one branch/exact = 1 at 20 random points, within 1e-8")

# ---- P4: one branch is mirror symmetric
print("P4 one branch of the dumbbell at th and pi - th")
worst = mp.mpf(0)
for (u, th) in POINTS:
    c0 = mp.cos(th)
    other = branch_db if mutate != "asym_branch" else (lambda x, cc: point_c(m1, A1, x, cc) + point_c(m2, A2, x, cc))
    b1 = mp.diff(lambda x: branch_db(x, c0), u, 2)
    b2 = mp.diff(lambda x: other(x, -c0), u, 2)
    worst = max(worst, abs(b1 - b2)/abs(b1))
    ex = exact_bs(u, th)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  branch(th) {mp.nstr(b1/eps**3,12):>16}  branch(pi-th) {mp.nstr(b2/eps**3,12):>16}  exact BS {mp.nstr(ex/eps**3,12):>16}")
verdict("P4", worst < mp.mpf(10)**-10, f"worst relative asymmetry {mp.nstr(worst,3)} (< 1e-10)")
w1 = max(abs(cuu(branch_db, u, th) - exact_bs(u, th))/abs(exact_bs(u, th)) for (u, th) in POINTS)
verdict("P3", w1 < TOL, f"one branch = exact BS, worst relative {mp.nstr(w1,3)} (< 1e-8)")

# ---- P5: the repo's single-pair expression, taken unmodified from linearized_news.py (its definitions only)
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "linearized_news.py")).read().split("import random")[0]
ns = {}
exec(compile(src, "linearized_news.py", "exec"), ns)
Us, c0s, as_, Ds = ns["U"], ns["c0"], ns["a"], ns["D"]
expr = ns["c1u"] if mutate != "repo_mirror" else ns["c1u"] + ns["c1u_mirror"]
repo_cuu = sp.lambdify((Us, c0s, as_, Ds), sp.diff(expr, Us)/as_, "mpmath")
print("P5 repo's single-pair c,u (linearized_news.py, differentiated once in u) against one branch of the dumbbell, D = eps^3/(2h)^2, a = sqrt(2h)")
worst = mp.mpf(0)
for (u, th) in POINTS:
    c0 = mp.cos(th)
    rep = repo_cuu(u/A2, c0, A2, D)
    br = mp.diff(lambda x: branch_db(x, c0), u, 2)
    worst = max(worst, abs(rep - br)/abs(br))
    if (u, th) in POINTS[::4]:
        print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  repo {mp.nstr(rep/eps**3,12):>16}  branch {mp.nstr(br/eps**3,12):>16}")
verdict("P5", worst < TOL, f"repo single pair = one branch, worst relative {mp.nstr(worst,3)} (< 1e-8)")

# ---- M1: mass of the ring particle from the exact mu near the ring (t = 0)
print("M1 ring particle mass: -mu*dist/2 against a/A (exact ring, a = 1e-20, A = 1.3)")
ring = (mp.mpf(10)**-20, A*A/2, mp.mpf(0), mp.mpf(1), mp.mpf(1))
worstm = mp.mpf(0)
for d in (mp.mpf(10)**-7, mp.mpf(10)**-8):
    for (rho, z) in ((d, A), (mp.mpf(10)**-30, A + d)):
        mu = lam_mu_parts(mp.mpf(0), rho, z, *ring)[0]
        ratio = -mu*d/2/(ring[0]/A*(mp.mpf(1)/2 if mutate == "mass_half" else 1))
        worstm = max(worstm, abs(ratio - 1))
        print(f"  dist {mp.nstr(d,2)}  {'radial' if rho == d else 'axial '}  m_measured/(a/A) = {mp.nstr(ratio,10)}")
verdict("M1", worstm < mp.mpf(10)**-6, f"worst |ratio - 1| {mp.nstr(worstm,3)} (< 1e-6)")

# ---- D1: support of advanced and retarded fields at scri+ points
print("D1 causal support: max over the source region of (t' - t) - |x' - x| (advanced) and (t - t') - |x - x'| (retarded)")
Amin = A2
r_s = mp.mpf(10)**6


def support_gaps(tP, XP, zP):
    tgrid = [mp.mpf(0)]
    for e in range(-3, 10):
        for s in (1, -1):
            for f in (1, 2, 3, 5, 7):
                tgrid.append(s*f*mp.mpf(10)**e)
    for dt in (-1000, -100, -10, -1, 0, 1, 10, 100, 1000):
        tgrid.append(tP + dt)
    for dz in (-1000, -100, -10, -1, 0, 1, 10, 100, 1000):
        tgrid.append(zP + dz)
    adv = ret = -mp.inf
    for tp in tgrid:
        zmin = mp.sqrt(Amin**2 + tp*tp)
        for zs in (max(zP, zmin), min(zP, -zmin)):
            dist = mp.sqrt((zs - zP)**2 + XP**2)
            adv = max(adv, (tp - tP) - dist)
            ret = max(ret, (tP - tp) - dist)
    return adv, ret


okD = True
pts = POINTS if mutate != "wedge_point" else [(mp.mpf(0), mp.mpf(0))]
for (u, th) in pts:
    if mutate == "wedge_point":
        tP, XP, zP = mp.mpf(0), mp.mpf("0.3"), mp.mpf(5)
    else:
        tP, XP, zP = u + r_s, r_s*mp.sin(th), r_s*mp.cos(th)
    adv, ret = support_gaps(tP, XP, zP)
    okD = okD and adv < 0 and ret >= 0
    if mutate == "wedge_point" or (u, th) in POINTS[::4]:
        print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  advanced max gap {mp.nstr(adv,8):>14}  retarded max gap {mp.nstr(ret,8):>14}")
verdict("D1", okD, "advanced support empty (gap < 0) and retarded support present (gap >= 0) at every point")

# ---- S1: the dumbbell is the conserved p = 0 dipole
print("S1 dumbbell charges (eps = 1e-20)")
msum = (m1 + m2)*A1/D
estrut = -tauc*(A1 - A2)*A1/D
Kpts = (m1*A1 + m2*A2)/D
Kstrut = -tauc*(A1*A1 - A2*A2)/2/D
bal = (m1/A1 + m2/A2)/(m1/A1)
print(f"  m1 + m2 = {mp.nstr(msum,12)} D/A;  strut energy -tau_c(A1 - A2) = {mp.nstr(estrut,12)} D/A;  force balance residual {mp.nstr(bal,3)}")
print(f"  boost charge: points {mp.nstr(Kpts,12)} D, strut {mp.nstr(Kstrut,12)} D, total {mp.nstr(Kpts + Kstrut,12)} D")
tol1 = mp.mpf(10)**-12
verdict("S1", abs(msum - 1) < tol1 and abs(estrut + 1) < tol1 and abs(Kpts + Kstrut - 1) < tol1 and abs(bal) < tol1,
        "monopole (points + strut) 0, boost charge D, forces balance (all within 1e-12)")

# ---- T1: transcription of PP's printed news and masses
print("T1 PP's printed news (three lines) and masses (finite eps = 0.37, h = 1.1)")
expo = mp.mpf(3)/2 if mutate == "printed_exp" else mp.mpf(5)/2
hh = mp.mpf("1.1"); ee = mp.mpf("0.37")
worstt = mp.mpf(0)
for u in (mp.mpf("0.6"), mp.mpf("2.3"), mp.mpf("-0.6"), mp.mpf("-2.3")):
    for th in (mp.mpf("0.4"), mp.mpf("1.3")):
        w = mp.sin(th)/u
        l1 = ee**3*3*u*mp.sin(th)**2/(2*hh*(u*u + 2*hh*mp.sin(th)**2)**expo)
        l2 = ee**3*3*w*w/(2*hh*(1 + 2*hh*w*w)**(mp.mpf(5)/2))/(u*u)*(1 if u > 0 else -1)
        worstt = max(worstt, abs(l1 - l2)/abs(l1))
pa1, ph1, pa2, ph2, pk = params20(ee, hh)
pm1 = ee**2/(2*hh*mp.sqrt(2*hh + 2*ee)); pm2 = -ee**2/((2*hh + 2*ee)*mp.sqrt(2*hh))
worstt = max(worstt, abs(pm1 - pa1/mp.sqrt(2*ph1))/abs(pm1), abs(pm2 - pa2/mp.sqrt(2*ph2))/abs(pm2))
verdict("T1", worstt < mp.mpf(10)**-30, f"worst relative disagreement {mp.nstr(worstt,3)} (< 1e-30)")

print(f"declared P1: {'MET' if abs(R1 - 1) < TOL else 'NOT MET'};  declared P2: {'MET' if abs(R2 - 1) < TOL else 'NOT MET'}")
if mutate is not None and not fails:
    print("MUTATION FIRED NOTHING")
    sys.exit(2)
print("FAILED:" if fails else "post-hoc checks all pass", fails if fails else "")
sys.exit(1 if fails else 0)
