"""V1-V4 of #15 (criteria in news_factor15.md): is the BS metric as printed in PP eqs. (18)-(20) a vacuum solution
with regular axis and flat infinity, and is the mass read from the potential the Komar mass (planted Curzon case)?

usage: python news_factor15_vacuum.py [--mutate=NAME]    exit 0 all pass, 1 a check fails, 2 mutation fires nothing
"""
import sys
import random
import mpmath as mp
from news_factor15_lib import params20, lam_mu, g_cyl, ricci_cyl, maxabs, MUTATIONS

mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in MUTATIONS, mutate
random.seed(15)
eps, h = mp.mpf("0.3"), mp.mpf(1)
ring = params20(eps, h, mutate)
a1, h1, a2, h2, k = ring
print(f"mutation: {mutate}   eps={eps} h={h}  a1={mp.nstr(a1,8)} a2={mp.nstr(a2,8)} h1={h1} h2={h2} k={k}")
fails = []

# V1: vacuum
print("V1 Ricci of the printed metric (max |R_ab|) at random events")
worst = mp.mpf(0)
for i in range(6):
    if i < 3:   # z^2 > t^2
        t = mp.mpf(random.randint(-5, 5))/10; z = mp.mpf(random.randint(12, 30))/10
    else:       # z^2 < t^2 (continued region)
        t = mp.mpf(random.randint(15, 30))/10; z = mp.mpf(random.randint(-9, 9))/10
    rho = mp.mpf(random.randint(5, 25))/10
    Ric = ricci_cyl(lambda tt, rr, zz: g_cyl(tt, rr, zz, ring, mutate), (t, rho, z))
    m = maxabs(Ric)
    worst = max(worst, m)
    print(f"  t={mp.nstr(t,4)} rho={mp.nstr(rho,4)} z={mp.nstr(z,4)}  max|Ric|={mp.nstr(m,5)}")
ok = worst < mp.mpf(10)**-40
print(f"  worst {mp.nstr(worst,5)}  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("V1")

# V2: elementary flatness on the axis, lambda + mu = 0 at rho -> 0
print("V2 lambda + mu on the axis (rho = 1e-40)")
segs = [("inside inner hyperbola", mp.mpf("0.5")), ("gap between the two", mp.mpf("1.5")), ("outside", mp.mpf(2))]
worst = mp.mpf(0)
for name, z in segs:
    for t in (mp.mpf(0), mp.mpf("0.3")):
        lam, mu = lam_mu(t, mp.mpf(10)**-40, z, *ring, mutate=mutate)
        v = abs(lam + mu)
        worst = max(worst, v)
        print(f"  {name:24s} z={z} t={t}  lam+mu={mp.nstr(lam+mu,6)}")
ok = worst < mp.mpf(10)**-30
print(f"  worst {mp.nstr(worst,5)}  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("V2")

# V3: flat at infinity
print("V3 mu and lambda at R = 1e12 (rho = z = 1e6, t = 0)")
lam, mu = lam_mu(0, mp.mpf(10)**6, mp.mpf(10)**6, *ring, mutate=mutate)
print(f"  mu={mp.nstr(mu,6)} lam={mp.nstr(lam,6)}")
ok = abs(mu) < mp.mpf(10)**-10 and abs(lam) < mp.mpf(10)**-10
print(f"  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("V3")

# V4: planted Curzon: Ricci = 0 and Komar mass = m
print("V4 Curzon (psi = -m/R, gamma = -m^2 rho^2/(2 R^4)), planted")
m0 = mp.mpf("0.7")


def g_curzon(t, rho, z):
    R2 = rho*rho + z*z
    psi = -m0/mp.sqrt(R2); gam = -m0**2*rho*rho/(2*R2**2)
    g = mp.zeros(4, 4)
    g[0, 0] = mp.e**(2*psi)
    g[1, 1] = -mp.e**(-2*psi + 2*gam)
    g[2, 2] = -mp.e**(-2*psi)*rho*rho
    g[3, 3] = -mp.e**(-2*psi + 2*gam)
    return g


Ric = ricci_cyl(g_curzon, (mp.mpf("0.2"), mp.mpf("1.3"), mp.mpf("0.9")))
mr = maxabs(Ric)
print(f"  max|Ric| = {mp.nstr(mr,5)}")


def komar_integrand(th, R0=mp.mpf(5)):
    rho, z = R0*mp.sin(th), R0*mp.cos(th)
    d = mp.mpf(10)**-25
    N = lambda RR: mp.sqrt(g_curzon(0, RR*mp.sin(th), RR*mp.cos(th))[0, 0])
    dN = (N(R0 + d) - N(R0 - d))/(2*d)       # d N / d R
    g = g_curzon(0, rho, z)
    gRR = -g[1, 1]                              # g_rho rho = g_zz for Curzon
    nR = 1/mp.sqrt(gRR)                         # unit normal component
    gthth = gRR*R0*R0
    gphph = -g[2, 2]
    return nR*dN*mp.sqrt(gthth*gphph)           # n.dN dA / (dth dphi)


Mk = mp.quad(komar_integrand, [0, mp.pi])*2*mp.pi/(4*mp.pi)
print(f"  Komar mass = {mp.nstr(Mk,15)}  (m = {m0})")
ok = mr < mp.mpf(10)**-40 and abs(Mk - m0) < mp.mpf(10)**-8
print(f"  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("V4")

if mutate is not None and not fails:
    print("MUTATION FIRED NOTHING")
    sys.exit(2)
print("FAILED:" if fails else "all pass", fails if fails else "")
sys.exit(1 if fails else 0)
