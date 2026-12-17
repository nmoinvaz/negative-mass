"""N0-N3 of #15 (criteria in news_factor15.md): the news read directly from the O(eps^3) part of the BS metric of
PP eqs. (18)-(20), c,uu = lim_{r->inf} r R_{t th t th} (signature +---, g = eta + h, Cartesian h at Y = 0), against
the printed news c,u = eps^3 3 u sin^2(th) / (2h (u^2 + 2h sin^2 th)^(5/2)).

N0 : h built from the exact g - eta and h built from the linear parts of (lambda, mu) agree (conversion check)
N1 : ratio direct/printed over 12 (u, th) points, constant to 1e-8; the value is the measurement
N2 : c,uu/eps^3 at eps = 1e-20 and 1e-21 agrees to 1e-15
N3 : which terms of (lambda, mu) carry the O(eps^3) news, and the one-ring news n(A; u, th) per unit ring charge with
     the decomposition  mu + lam_lin  ->  Q n(A) + P dn/dA,  Q = a1 + a2, P = a1 (A1 - A2)

usage: python news_factor15_direct.py [--mutate=NAME]   exit 0 all pass, 1 a check fails, 2 mutation fires nothing
NAME in lam_linear_sign, swap_a, wrong_e, drop_mu
(drop_f and mu_const leave this news unchanged: the f term is O(eps^5) at scri and a constant in mu has no Riemann;
 they fire in news_factor15_vacuum.py V1/V2/V3 instead)
"""
import sys
import mpmath as mp
from news_factor15_lib import params20, lam_mu_parts, g_cyl, news_S

mp.mp.dps = 150
mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in ("lam_linear_sign", "swap_a", "wrong_e", "drop_mu"), mutate
lib_mut = mutate if mutate in ("lam_linear_sign", "swap_a") else None

H = mp.mpf(1)
R_LIST = (mp.mpf(10)**9, 2*mp.mpf(10)**9)
POINTS = [(mp.mpf(u), mp.mpf(th)) for u in ("-2", "-0.7", "0.5", "1.5") for th in ("0.5", "1.0", "1.5")]


def h_exact(ring):
    def hf(t, X, z):
        g = g_cyl(t, X, z, ring, lib_mut)
        h = mp.zeros(4, 4)
        h[0, 0] = g[0, 0] - 1; h[0, 3] = h[3, 0] = g[0, 3]; h[3, 3] = g[3, 3] + 1
        h[1, 1] = g[1, 1] + 1; h[2, 2] = g[2, 2]/(X*X) + 1
        return h
    return hf


def h_lin(ring, take=("mu", "lin", "quad", "f")):
    """Linear order in (lambda, mu): h_tt = (z^2 mu - t^2 lam)/x^2 etc., using the chosen pieces."""
    def hf(t, X, z):
        mu, lin, quad, fte = lam_mu_parts(t, X, z, *ring, mutate=lib_mut)
        if "mu" not in take or mutate == "drop_mu":
            mu = mp.mpf(0)
        lam = (lin if "lin" in take else 0) + (quad if "quad" in take else 0) + (fte if "f" in take else 0)
        x2 = z*z - t*t
        h = mp.zeros(4, 4)
        h[0, 0] = (z*z*mu - t*t*lam)/x2
        h[3, 3] = -(z*z*lam - t*t*mu)/x2
        h[0, 3] = h[3, 0] = z*t*(lam - mu)/x2
        h[1, 1] = -lam
        h[2, 2] = mu
        return h
    return hf


def cuu(hfun, u, th, radial_e=False):
    """r R_{t th t th} at two radii and the 1/r Richardson limit."""
    vals = []
    for r in R_LIST:
        t = r + u; X = r*mp.sin(th); z = r*mp.cos(th)
        e = (mp.cos(th), -mp.sin(th))
        if radial_e or mutate == "wrong_e":
            e = (mp.sin(th), mp.cos(th))
        vals.append(r*news_S(hfun, t, X, z, e))
    lim = 2*vals[1] - vals[0]
    return lim, vals


def printed_cuu(eps, h, u, th):
    s2 = mp.sin(th)**2; b = 2*h*s2
    return 3*eps**3*s2/(2*h)*((u*u + b)**(-mp.mpf(5)/2) - 5*u*u*(u*u + b)**(-mp.mpf(7)/2))


def printed_cu(eps, h, u, th):
    s2 = mp.sin(th)**2
    return 3*eps**3*u*s2/(2*h*(u*u + 2*h*s2)**(mp.mpf(5)/2))


fails = []
print(f"mutation: {mutate}   h = {H}   r = {[mp.nstr(r,3) for r in R_LIST]} with 1/r Richardson")
# printed c,uu against a numerical derivative of printed c,u
u0, th0 = mp.mpf("0.5"), mp.mpf("1.0")
dd = mp.diff(lambda x: printed_cu(mp.mpf(1), H, x, th0), u0)
assert abs(dd - printed_cuu(mp.mpf(1), H, u0, th0)) < mp.mpf(10)**-100

eps = mp.mpf(10)**-20
ring = params20(eps, H, lib_mut)

# N0
print("N0 conversion: h from exact g - eta vs h from the linear parts of (lambda, mu), eps = 1e-20")
worst0 = mp.mpf(0)
for (u, th) in POINTS[::4]:
    a, _ = cuu(h_exact(ring), u, th)
    b, _ = cuu(h_lin(ring), u, th)
    rel = abs(a - b)/abs(a)
    worst0 = max(worst0, rel)
    print(f"  u={mp.nstr(u,3)} th={mp.nstr(th,3)}  exact {mp.nstr(a/eps**3,12)}  linear {mp.nstr(b/eps**3,12)}  rel {mp.nstr(rel,3)}")
ok = worst0 < mp.mpf(10)**-12
print(f"  N0 worst rel {mp.nstr(worst0,4)}  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("N0")

# N1
print("N1 direct c,uu / eps^3 against printed c,uu / eps^3 (12 points)")
ratios = []
for (u, th) in POINTS:
    got, vals = cuu(h_exact(ring), u, th)
    want = printed_cuu(eps, H, u, th)
    ratios.append(got/want)
    conv = abs(vals[0]/vals[1] - 1)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  direct {mp.nstr(got/eps**3,12):>16}  printed {mp.nstr(want/eps**3,12):>16}"
          f"  ratio {mp.nstr(got/want,12):>16}   (r F(r) changes by {mp.nstr(conv,2)} between the two radii)")
spread = (max(ratios) - min(ratios))/abs(sum(ratios)/len(ratios))
rmean = sum(ratios)/len(ratios)
ok = spread < mp.mpf(10)**-8
print(f"  N1 ratio direct/printed = {mp.nstr(rmean,12)}  relative spread {mp.nstr(spread,3)}  {'PASS (constant)' if ok else 'FAIL (not constant)'}")
if not ok:
    fails.append("N1")

# N2
print("N2 eps independence of c,uu/eps^3 and absence of an O(eps^2) part")
eps2 = mp.mpf(10)**-21
ring2 = params20(eps2, H, lib_mut)
worst2 = mp.mpf(0)
for (u, th) in POINTS[::5]:
    a, _ = cuu(h_exact(ring), u, th)
    b, _ = cuu(h_exact(ring2), u, th)
    rel = abs(a/eps**3 - b/eps2**3)/abs(a/eps**3)
    worst2 = max(worst2, rel)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  c,uu/eps^3 at 1e-20 {mp.nstr(a/eps**3,14)}  at 1e-21 {mp.nstr(b/eps2**3,14)}  rel {mp.nstr(rel,3)}")
ok = worst2 < mp.mpf(10)**-15
print(f"  N2 worst rel {mp.nstr(worst2,4)}  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("N2")

# N3: pieces
print("N3a contributions of the terms of (lambda, mu) to c,uu/eps^3 (printed value in the last column)")
print(f"  {'u':>5} {'th':>5} {'mu':>14} {'lam_lin':>14} {'lam_quad':>14} {'lam_f':>14} {'sum':>14} {'exact':>14} {'printed':>14}")
for (u, th) in POINTS[::3]:
    parts = {}
    for key in ("mu", "lin", "quad", "f"):
        parts[key], _ = cuu(h_lin(ring, (key,)), u, th)
    tot = sum(parts.values())
    ex, _ = cuu(h_exact(ring), u, th)
    pr = printed_cuu(eps, H, u, th)
    print(f"  {mp.nstr(u,3):>5} {mp.nstr(th,3):>5} " + " ".join(f"{mp.nstr(parts[k]/eps**3,8):>14}" for k in ("mu", "lin", "quad", "f"))
          + f" {mp.nstr(tot/eps**3,8):>14} {mp.nstr(ex/eps**3,8):>14} {mp.nstr(pr/eps**3,8):>14}")

print("N3b one ring (a2 = 0) news per unit ring charge, n(A; u, th) = c,uu / a, a = 1e-20, and the decomposition")
a_ring = mp.mpf(10)**-20


def n_ring(A, u, th, take=("mu", "lin")):
    ringA = (a_ring, A*A/2, mp.mpf(0), mp.mpf(1), mp.mpf(1))
    v, _ = cuu(h_lin(ringA, take), u, th)
    return v/a_ring


A0 = mp.sqrt(2*H)
A1 = mp.sqrt(2*(H + eps))
a1, h1, a2, h2, k = ring
Q = a1 + a2
P = a1*(A1 - mp.sqrt(2*H))
print(f"  Q = a1 + a2 = {mp.nstr(Q/eps**3,12)} eps^3   P = a1 (A1 - A2) = {mp.nstr(P/eps**3,12)} eps^3")
worst3 = mp.mpf(0)
for (u, th) in POINTS[::3]:
    nA = n_ring(A0, u, th)
    dA = mp.mpf(10)**-8
    dn = (n_ring(A0 + dA, u, th) - n_ring(A0 - dA, u, th))/(2*dA)
    dec = Q*nA + P*dn
    lin_two, _ = cuu(h_lin(ring, ("mu", "lin")), u, th)
    rel = abs(dec - lin_two)/abs(lin_two)
    worst3 = max(worst3, rel)
    print(f"  u={mp.nstr(u,3):>5} th={mp.nstr(th,3)}  n(A)={mp.nstr(nA,10):>14}  dn/dA={mp.nstr(dn,10):>14}  Q n + P dn/dA = {mp.nstr(dec/eps**3,10):>14} eps^3"
          f"  two-ring (mu, lam_lin) = {mp.nstr(lin_two/eps**3,10):>14} eps^3  rel {mp.nstr(rel,3)}")
ok = worst3 < mp.mpf(10)**-8
print(f"  N3b decomposition of the linear terms: worst rel {mp.nstr(worst3,4)}  {'PASS' if ok else 'FAIL'}")
if not ok:
    fails.append("N3")

if mutate is not None and not fails:
    print("MUTATION FIRED NOTHING")
    sys.exit(2)
print("FAILED:" if fails else "all pass", fails if fails else "")
sys.exit(1 if fails else 0)
