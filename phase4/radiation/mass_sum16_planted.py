"""Planted truth of #16: static Weyl solutions whose total mass is known, against the local-mass map.

The map under test (argued in mass_sum16.md): the 1PN rest mass of body A is mu_A = m_A exp(-psi_e(A)), where m_A is the
Weyl parameter (the Komar mass) and psi_e(A) is the potential of the other body at body A. Checks C1-C5 of mass_sum16.md:

 C1  one Curzon particle: psi harmonic, Weyl gamma integrable = -m^2 rho^2/(2 r^4), Komar flux m, ADM mass m
 C2  one Weyl rod (Schwarzschild) of half-length sigma: Komar flux and far field = sigma
 C3  two Curzon particles: gamma cross term solved from the Weyl equations, gamma_0 between them, strut tension
 C4  two Weyl rods (Bach-Weyl): gamma_0 by line integrals along two paths against the closed form
 C5  energy bookkeeping: ADM = m1 + m2 against sum(mu_A) - mu1 mu2/D + E_strut, at O(m^2/D)

Signature of the static Weyl metric: ds^2 = -e^{2 psi} dt^2 + e^{-2 psi}[e^{2 gamma}(drho^2 + dz^2) + rho^2 dphi^2],
gamma_rho = rho (psi_rho^2 - psi_z^2), gamma_z = 2 rho psi_rho psi_z. The Komar mass is the flat flux (1/4pi) oint psi_n rho dl
dphi (the metric factors cancel). A conical axis with e^{gamma_0} has tension T = (1 - e^{-gamma_0})/4 (T < 0: strut).

usage: python mass_sum16_planted.py [--mutate=NAME]    exit 0 all hold, 1 a check fails, 2 the mutation fires nothing
NAME in identity_map, opposite_map, drop_strut, strut_sign, wrong_gamma, komar_half
"""
import sys
import sympy as sp
import mpmath as mp

MUTATIONS = ("identity_map", "opposite_map", "drop_strut", "strut_sign", "wrong_gamma", "komar_half")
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


mp.mp.dps = 40
rho, z = sp.symbols("rho z", positive=True)
D, m, m1, m2 = sp.symbols("D m m1 m2", positive=True)

# ---------------------------------------------------------------------------------------------------------- C1
r = sp.sqrt(rho**2 + z**2)
psi = -m/r
lap = sp.diff(psi, rho, 2) + sp.diff(psi, rho)/rho + sp.diff(psi, z, 2)
check("C1a psi = -m/r harmonic", sp.simplify(lap) == 0)
gam = -m**2*rho**2/(2*r**4)
res_r = sp.simplify(sp.diff(gam, rho) - rho*(sp.diff(psi, rho)**2 - sp.diff(psi, z)**2))
res_z = sp.simplify(sp.diff(gam, z) - 2*rho*sp.diff(psi, rho)*sp.diff(psi, z))
check("C1b gamma = -m^2 rho^2/(2 r^4) solves both Weyl equations", res_r == 0 and res_z == 0)
a, th = sp.symbols("a theta", positive=True)
komar_fac = sp.Rational(1, 2) if mutate == "komar_half" else 1
# sphere of radius a: psi_n = m/a^2, rho dl dphi -> a^2 sin(theta) dtheta dphi
flux = komar_fac*sp.integrate(sp.integrate((m/a**2)*a**2*sp.sin(th), (th, 0, sp.pi)), (sp.Symbol("phi"), 0, 2*sp.pi))/(4*sp.pi)
check("C1c Komar flux of psi = -m/r is m", sp.simplify(flux - m) == 0, f"flux = {flux}")
u = sp.Symbol("u", positive=True)
g1 = sp.series(sp.exp(-2*m*u), u, 0, 2).removeO()          # u = 1/R, e^{2 psi} = 1 - 2 m u + ...
check("C1d 1/R coefficient of e^{2 psi} = -2 m (ADM mass m)", sp.simplify(g1.coeff(u, 1) + 2*m) == 0)

# ---------------------------------------------------------------------------------------------------------- C2
sg = mp.mpf("0.37")


def rod_psi_fn(sigma, zc):
    Rp = sp.sqrt(rho**2 + (z - zc - sigma)**2)
    Rm = sp.sqrt(rho**2 + (z - zc + sigma)**2)
    return sp.log((Rp + Rm - 2*sigma)/(Rp + Rm + 2*sigma))/2


s_sym = sp.Symbol("sigma", positive=True)
zc_sym = sp.Symbol("zc", real=True)
psi_rod = rod_psi_fn(s_sym, zc_sym)
dpr = sp.lambdify((rho, z, s_sym, zc_sym), sp.diff(psi_rod, rho), "mpmath")
dpz = sp.lambdify((rho, z, s_sym, zc_sym), sp.diff(psi_rod, z), "mpmath")
psif = sp.lambdify((rho, z, s_sym, zc_sym), psi_rod, "mpmath")
kf = mp.mpf(1)/2 if mutate == "komar_half" else mp.mpf(1)
for radius in (2, 5):
    aa = radius*sg
    f = lambda t: (dpr(aa*mp.sin(t), aa*mp.cos(t), sg, 0)*mp.sin(t) + dpz(aa*mp.sin(t), aa*mp.cos(t), sg, 0)*mp.cos(t))*mp.sin(t)
    fl = kf*(aa**2/2)*mp.quad(f, [0, mp.pi/2, mp.pi])
    check(f"C2a rod Komar flux through a sphere of radius {radius} sigma = sigma", abs(fl - sg) < mp.mpf(10)**-25,
          f"flux - sigma = {mp.nstr(fl - sg, 3)}")
Rfar = mp.mpf(10)**15*sg
ff = Rfar*psif(Rfar*mp.sin(mp.mpf("0.7")), Rfar*mp.cos(mp.mpf("0.7")), sg, 0)
check("C2b rod far field r psi -> -sigma", abs(ff + sg) < mp.mpf(10)**-25, f"r psi + sigma = {mp.nstr(ff + sg, 3)}")

# ---------------------------------------------------------------------------------------------------------- C3
z1, z2 = D/2, -D/2
r1 = sp.sqrt(rho**2 + (z - z1)**2)
r2 = sp.sqrt(rho**2 + (z - z2)**2)
p1, p2 = -m1/r1, -m2/r2
gcr = 2*rho*(sp.diff(p1, rho)*sp.diff(p2, rho) - sp.diff(p1, z)*sp.diff(p2, z))     # cross part of gamma_rho
gcz = 2*rho*(sp.diff(p1, rho)*sp.diff(p2, z) + sp.diff(p1, z)*sp.diff(p2, rho))
kk = sp.Symbol("k")
Gc = kk*m1*m2/D**2*((rho**2 + (z - z1)*(z - z2))/(r1*r2) - 1)
er, ez = sp.diff(Gc, rho) - gcr, sp.diff(Gc, z) - gcz
pt = {rho: sp.Rational(7, 3), z: sp.Rational(1, 5), D: 2, m1: 1, m2: 1}
ks = [sp.nsimplify(sp.solve(sp.N(e.subs(pt), 40), kk)[0], rational=True, tolerance=1e-30) for e in (er, ez)]
kval = ks[0]
check("C3a both Weyl equations give the same cross-term coefficient k", ks[0] == ks[1], f"k = {ks}")
if mutate == "wrong_gamma":
    kval = sp.Integer(1)
res = [sp.simplify(e.subs(kk, kval)) for e in (er, ez)]
check("C3b the cross term with the solved k solves both Weyl equations identically", res == [0, 0], f"residuals {res}")
e0 = sp.Symbol("e0", positive=True)
gam0_mid = sp.simplify(Gc.subs(kk, kval).subs(z, 0).subs(rho, e0).series(e0, 0, 1).removeO())
check("C3c gamma_0 between the particles = -4 m1 m2/D^2 (outer axes: 0)", sp.simplify(gam0_mid + 4*m1*m2/D**2) == 0,
      f"gamma_0 = {gam0_mid}")
Gout = sp.simplify(Gc.subs(kk, kval).subs(z, 3*D).subs(rho, e0).series(e0, 0, 1).removeO())
check("C3d gamma = 0 on the outer axis", Gout == 0, f"gamma(z = 3D) = {Gout}")
eps = sp.Symbol("eps", positive=True)
a1, a2 = sp.symbols("a1 a2", positive=True)
g0 = gam0_mid
T = (1 - sp.exp(-g0))/4
Tser = sp.series(T.subs({m1: eps*a1, m2: eps*a2}), eps, 0, 4).removeO()
check("C3e strut tension T = -m1 m2/D^2 + O(m^3/D^4): the Newtonian force", sp.simplify(Tser.coeff(eps, 2) + a1*a2/D**2) == 0
      and sp.simplify(Tser.coeff(eps, 1)) == 0, f"T = {sp.simplify(Tser)}")

# ---------------------------------------------------------------------------------------------------------- C4
s1, s2 = sp.symbols("s1 s2", positive=True)
psi2 = rod_psi_fn(s1, D/2) + rod_psi_fn(s2, -D/2)
Dpr = sp.lambdify((rho, z, s1, s2, D), sp.diff(psi2, rho), "mpmath")
Dpz = sp.lambdify((rho, z, s1, s2, D), sp.diff(psi2, z), "mpmath")


def gamma0_path(sig1, sig2, dd, zstart, rho0, zend):
    """line integral of d gamma from the outer-axis point (0, zstart) out to rho0, along z to zend, back to the axis"""
    args = (sig1, sig2, dd)
    gr = lambda rr, zz: rr*(Dpr(rr, zz, *args)**2 - Dpz(rr, zz, *args)**2)
    gz = lambda rr, zz: 2*rr*Dpr(rr, zz, *args)*Dpz(rr, zz, *args)
    leg1 = mp.quad(lambda rr: gr(rr, zstart), [0, rho0])
    leg2 = mp.quad(lambda zz: gz(rho0, zz), [zstart, zend])
    leg3 = -mp.quad(lambda rr: gr(rr, zend), [0, rho0])
    return leg1 + leg2 + leg3


for (sig1, sig2, dd) in ((mp.mpf("0.3"), mp.mpf("0.5"), mp.mpf(3)), (mp.mpf("0.2"), mp.mpf("0.2"), mp.mpf(2)),
                         (mp.mpf("0.7"), mp.mpf("0.1"), mp.mpf(5))):
    zmid = (sig2 - sig1)/2
    gA = gamma0_path(sig1, sig2, dd, 3*dd, dd, zmid)            # from the upper outer axis, around rod 1
    gB = gamma0_path(sig1, sig2, dd, -3*dd, dd*mp.mpf("1.7"), zmid)   # from the lower outer axis, around rod 2
    gC = gamma0_path(sig1, sig2, dd, 2*dd, dd*mp.mpf("2.5"), zmid)
    closed = mp.log((dd**2 - (sig1 + sig2)**2)/(dd**2 - (sig1 - sig2)**2))
    tens = (1 - mp.e**(-gA))/4
    force = sig1*sig2/(dd**2 - (sig1 + sig2)**2)
    spread = max(abs(gA - gB), abs(gA - gC), abs(gB - gC))
    check(f"C4 Bach-Weyl s1={mp.nstr(sig1, 2)} s2={mp.nstr(sig2, 2)} D={mp.nstr(dd, 2)}: three paths agree and match the closed form",
          spread < mp.mpf(10)**-15 and abs(gA - closed) < mp.mpf(10)**-12 and abs(abs(tens) - force) < mp.mpf(10)**-12,
          f"gamma_0 = {mp.nstr(gA, 15)} closed = {mp.nstr(closed, 15)} spread {mp.nstr(spread, 2)} |T| - F = {mp.nstr(abs(tens) - force, 2)}")

# ---------------------------------------------------------------------------------------------------------- C5
exp_sign = -1                       # mu_A = m_A exp(-psi_e(A))
if mutate == "opposite_map":
    exp_sign = +1


def bookkeeping(kind):
    """sum(mu) - mu1 mu2/D + E_strut - (m1 + m2) as a series in eps (masses scale as eps), D fixed"""
    if kind == "curzon":
        s_1, s_2 = eps*a1, eps*a2
        pe1 = -s_2/D                               # potential of body 2 at body 1 (exact on the axis for Curzon)
        pe2 = -s_1/D
        g0e = -4*s_1*s_2/D**2
        length = D
    else:
        s_1, s_2 = eps*a1, eps*a2
        pe1 = sp.log((D - s_2)/(D + s_2))/2        # rod 2 on the axis at distance D from its centre
        pe2 = sp.log((D - s_1)/(D + s_1))/2
        g0e = sp.log((D**2 - (s_1 + s_2)**2)/(D**2 - (s_1 - s_2)**2))
        length = D - s_1 - s_2
    mu1 = s_1*sp.exp(exp_sign*pe1)
    mu2 = s_2*sp.exp(exp_sign*pe2)
    if mutate == "identity_map":
        mu1, mu2 = s_1, s_2
    E_strut = (sp.exp(g0e) - 1)/4*length               # T e^{gamma_0} L, Killing energy of the strut
    if mutate == "drop_strut":
        E_strut = 0
    if mutate == "strut_sign":
        E_strut = -E_strut
    E = mu1 + mu2 - mu1*mu2/D + E_strut
    return sp.series(sp.expand(E - (s_1 + s_2)), eps, 0, 4).removeO()


for kind in ("curzon", "rods"):
    ser = bookkeeping(kind)
    c1, c2, c3 = (sp.simplify(ser.coeff(eps, n)) for n in (1, 2, 3))
    check(f"C5 {kind}: E_1PN(local masses) + E_strut = ADM, O(m) and O(m^2/D) coefficients vanish", c1 == 0 and c2 == 0,
          f"O(eps^1) = {c1}, O(eps^2) = {sp.factor(c2)}")
    print(f"     {kind}: O(eps^3) remainder (not tested, needs 2PN) = {sp.factor(c3)}")

if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
if mutate:
    print(f"mutation {mutate} fired nothing")
    sys.exit(2)
print("ALL HOLD")
