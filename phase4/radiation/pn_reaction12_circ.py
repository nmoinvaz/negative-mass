"""Symbolic circular-orbit reduction of the typed 3.5PN equations against Blanchet's circular formulas.

Check P2s (exact rational arithmetic, truncated series in g = G m/(r c^2), G = m = c = 1):

  K    Kepler's law Omega^2 r^3/(G m)            vs LRR 17 (2014) eq. (kepler3PN), through 3PN
  gam  gamma(x)                                    vs eq. (gammax), through 3PN
  Ecg  E(gamma) from the typed general-frame energy and the typed CM map   vs eq. (Ecircgam)
  aie  coefficient of v in the relative acceleration                       vs eq. (aieom)
  rd   r-dot of the adiabatic quasi-circular inspiral                      vs eq. (rOmdot)
  Od   Omega-dot                                                           vs eq. (rOmdot)
  F1   balance -dE/dt = -(dE/dOmega) Omega-dot with E(x) of eq. (Ecirc)    vs the flux at 1PN
  F2   the x^2 coefficient of that balance is reported, not compared: it needs 4.5PN reaction terms.

Reference coefficients are transcribed by hand from arXiv:1310.1528v2 article.tex (line numbers below).
--mutate= breaks one typed coefficient; the check must then exit 1.
"""
import argparse
import sys

import sympy as sp

import pn_reaction12_eom as K

R = sp.Rational
g = sp.Symbol("g", positive=True)
w = sp.Symbol("w")
Lr = sp.Symbol("Lr", real=True)
Dl = sp.Symbol("Dl")
xs = sp.Symbol("xs", positive=True)
nu = K.nu
NMAX = 6


# ---- truncated series as coefficient lists (index = power of the variable) ----------------------
def lst(expr, t, n=NMAX):
    expr = sp.expand(expr)
    return [sp.expand(expr.coeff(t, k)) for k in range(n + 1)]


def tex(a, t):
    return sum(c * t**k for k, c in enumerate(a))


def smul(a, b):
    c = [0] * (NMAX + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if i + j > NMAX:
                break
            if bj != 0:
                c[i + j] += ai * bj
    return [sp.expand(x) for x in c]


def sadd(a, b):
    return [sp.expand(x + y) for x, y in zip(a, b)]


def sscal(s, a):
    return [sp.expand(s * x) for x in a]


def sone():
    return [1] + [0] * NMAX


def spow(a, k):
    out = sone()
    for _ in range(k):
        out = smul(out, a)
    return out


def sbin(u, alpha):
    """(1 + u)^alpha for a series u with u[0] = 0."""
    assert u[0] == 0
    out = sone()
    term = sone()
    for k in range(1, NMAX + 1):
        term = smul(term, u)
        out = sadd(out, sscal(sp.binomial(alpha, k), term))
    return out


def sder(a):
    return [sp.expand((k + 1) * a[k + 1]) for k in range(NMAX)] + [0]


def scomp(a, b):
    """a(b(t)) with b[0] = 0, truncated."""
    out = [0] * (NMAX + 1)
    pw = sone()
    for k, ak in enumerate(a):
        out = sadd(out, sscal(ak, pw))
        pw = smul(pw, b)
    return out


def shift(a, k):
    """Divide a series by t^k (its first k coefficients must vanish)."""
    assert all(x == 0 for x in a[:k]), a[:k]
    return a[k:] + [0] * k


def nu_reduce(expr):
    """Delta^2 -> 1 - 4 nu; the result must be even in Delta."""
    expr = sp.expand(expr)
    out = 0
    for (k,), co in sp.Poly(expr, Dl).terms():
        out += co * (1 - 4 * nu) ** (k // 2) * Dl ** (k % 2)
    out = sp.expand(out)
    assert not out.has(Dl), "odd Delta survived"
    return out


# ---- typed expressions on the circular CM state ------------------------------------------------
def reduce_cm(expr):
    e = expr.subs({K.rpp0: K.rp0})
    e = e.subs(sp.log(K.r / K.rp0), Lr)
    e = e.subs({K.G: 1, K.m: 1, K.c: 1, K.rd: 0})
    e = e.subs({K.r: 1 / g, K.v2: w})
    e = sp.expand(e)
    assert not e.has(sp.log) and not e.has(K.rp0), "log or gauge constant left"
    return e


def compose_w(expr, wl):
    """Series of expr(g, w) with w = wl(g)."""
    out = [0] * (NMAX + 1)
    poly = sp.Poly(expr, w)
    maxk = poly.degree()
    pws = [sone()]
    for _ in range(maxk):
        pws.append(smul(pws[-1], wl))
    for (k,), co in poly.terms():
        out = sadd(out, smul(lst(co, g), pws[k]))
    return out


def circular(mutation):
    t = K.typed(mutation)
    A0, B0 = reduce_cm(t["Acm"]), reduce_cm(t["Bcm"])
    P0, Q0 = reduce_cm(t["P"]), reduce_cm(t["Q"])
    # v^2 = w: w = g (1 + A(g, w))
    wl = [0, 1] + [0] * (NMAX - 1)
    for _ in range(NMAX + 1):
        Aw = compose_w(A0, wl)
        wl = smul([0, 1] + [0] * (NMAX - 1), sadd(sone(), Aw))
    out = {"w": wl, "K": shift(wl, 1)}
    out["B"] = compose_w(B0, wl)
    # dB/d(r-dot) at r-dot = 0: the quasi-circular r-dot ~ c^-5 times the 1PN coefficient is a 3.5PN effect
    out["Brd"] = compose_w(reduce_cm(sp.diff(t["Bcm"], K.rd)), wl)
    # general-frame energy on the CM circular state; x = r e_x, v = V e_y, a = -(w/r) e_x
    X1, X2 = (1 + Dl) / 2, (1 - Dl) / 2
    Pl, Ql = compose_w(P0, wl), compose_w(Q0, wl)
    gl = [0, 1] + [0] * (NMAX - 1)
    dPl = sscal(nu * Dl, Pl)
    # velocity components: v1 = (X2 + nu D P) V e_y - nu D Q (w g) e_x ; same x-part for body 2
    cx = sscal(-nu * Dl, smul(Ql, smul(wl, gl)))
    cx2 = smul(cx, cx)
    a1 = sadd([X2] + [0] * NMAX, dPl)
    a2 = sadd([-X1] + [0] * NMAX, dPl)
    v1sq = sadd(smul(smul(a1, a1), wl), cx2)
    v2sq = sadd(smul(smul(a2, a2), wl), cx2)
    v1v2 = sadd(smul(smul(a1, a2), wl), cx2)
    scal_l = {K.nv1: cx, K.nv2: cx, K.v1sq: v1sq, K.v2sq: v2sq, K.v1v2: v1v2}
    E = t["E"].subs(sp.log(K.r / K.rp0), Lr)
    E = E.subs({K.G: 1, K.c: 1, K.m1: X1, K.m2: X2, K.r: 1 / g})
    assert not E.has(K.rp0)
    gens = (K.nv1, K.nv2, K.v1sq, K.v2sq, K.v1v2)
    poly = sp.Poly(sp.expand(E), *gens)
    tot = [0] * (NMAX + 1)
    cache = {}
    for mon, co in poly.terms():
        term = lst(co, g)
        for gsym, e in zip(gens, mon):
            if e:
                key = (gsym, e)
                if key not in cache:
                    cache[key] = spow(scal_l[gsym], e)
                term = smul(term, cache[key])
        tot = sadd(tot, term)
    out["E"] = [nu_reduce(x) for x in tot]
    return out


# ---- reference formulas (arXiv:1310.1528v2 article.tex) ---------------------------------------
def refs():
    pi = sp.pi
    ref = {}
    # kepler3PN, lines 7739-7742
    ref["K"] = [1, -3 + nu, 6 + R(41, 4) * nu + nu**2,
                -10 + (-R(75707, 840) + R(41, 64) * pi**2 + 22 * Lr) * nu + R(19, 2) * nu**2 + nu**3]
    # Ecircgam, lines 7751-7756, E = -(mu g/2){1 + ...}
    ref["E"] = [1, -R(7, 4) + nu / 4, -R(7, 8) + R(49, 8) * nu + nu**2 / 8,
                -R(235, 64) + (R(46031, 2240) - R(123, 64) * pi**2 + R(22, 3) * Lr) * nu
                + R(27, 32) * nu**2 + R(5, 64) * nu**3]
    # gammax, lines 7785-7788: gamma = x {1 + ...}
    ref["gam"] = [1, 1 - nu / 3, 1 - R(65, 12) * nu,
                  1 + (-R(2203, 2520) - R(41, 192) * pi**2 - R(22, 3) * Lr) * nu + R(229, 36) * nu**2 + nu**3 / 81]
    # aieom, line 7706: a = ... -(32/5) G^3 m^3 nu/(c^5 r^4) [1 + gamma(-743/336 - 11 nu/4)] v
    ref["aie"] = [R(32, 5) * nu, -R(32, 5) * nu * (R(743, 336) + R(11, 4) * nu)]
    # rOmdot, lines 7723-7728
    ref["rd"] = [1, -R(1751, 336) - R(7, 4) * nu]
    ref["Od"] = [1, -R(2591, 336) - R(11, 12) * nu]
    # Ecirc, lines 7796-7805: E = -(mu x/2){1 + ...}
    ref["Ex"] = [1, -R(3, 4) - nu / 12, -R(27, 8) + R(19, 8) * nu - nu**2 / 24]
    # flux, lines 10017-10019: F = (32/5) nu^2 x^5 {1 + ...}
    ref["F"] = [1, -R(1247, 336) - R(35, 12) * nu, -R(44711, 9072) + R(9271, 504) * nu + R(65, 18) * nu**2]
    return ref


def cmp_list(name, got, want, rows):
    ok = True
    for k, (a, b) in enumerate(zip(got, want)):
        d = sp.expand(sp.expand(a) - sp.expand(b))
        good = d == 0
        ok &= good
        print(f"  {name}[{k}] {'ok' if good else 'MISMATCH'}" + ("" if good else f"   typed - reference = {d}"))
    rows.append((name, ok))
    return ok


def balance(cr):
    """x-series of Omega-dot / (x^(11/2)) and the energy balance, from the typed CM equations."""
    Kg = cr["K"]
    # s = sqrt(K); omega = g^(3/2) s
    s = sbin(sadd(Kg, [-1] + [0] * NMAX), R(1, 2))
    sinv = sbin(sadd(Kg, [-1] + [0] * NMAX), -R(1, 2))
    sg = sder(s)
    gsg = [0] + sg[:NMAX]
    # rdot = -2 g B / (1 - 2 g s_g/s)
    # tangential balance: rdot (2 omega - g omega_g + g B_rd omega) = -g B omega
    u = sadd(sscal(-2, smul(gsg, sinv)), sscal(2, [0] + cr["Brd"][:NMAX]))
    den = sbin(u, -1)
    gB = [0] + cr["B"][:NMAX]
    rdot = sscal(-2, smul(gB, den))
    # Omega-dot = -g^2 omega_g rdot = -g^(5/2) (3/2 s + g s_g) rdot
    inner = sadd(sscal(R(3, 2), s), gsg)
    Od = sscal(-1, smul(inner, rdot))          # times g^(5/2)
    return s, rdot, Od


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    ref = refs()
    rows = []
    cr = circular(a.mutate)
    print(f"P2s symbolic circular reduction, mutation={a.mutate}")

    cmp_list("K", cr["K"][:4], ref["K"], rows)

    Es = sscal(-2 / nu, shift(cr["E"], 1))   # -2E/(nu g); E starts at g^1
    Es = [sp.expand(sp.cancel(x)) for x in Es]
    cmp_list("Ecg", Es[:4], ref["E"], rows)

    # x^3 = Omega^2 = w g^2 = g^3 K  ->  x = g K^(1/3)
    K3 = sbin(sadd(cr["K"], [-1] + [0] * NMAX), R(1, 3))
    xg = smul([0, 1] + [0] * (NMAX - 1), K3)
    gx = [0, 1] + [0] * (NMAX - 1)
    for _ in range(NMAX + 1):
        gx = sadd([0, 1] + [0] * (NMAX - 1), sscal(-1, sadd(scomp(xg, gx), sscal(-1, gx))))
    gam = shift(gx, 1)
    cmp_list("gam", gam[:4], ref["gam"], rows)

    # eq. (aieom) is the total tangential coefficient: B(r-dot = 0) plus B_rd * r-dot, r-dot = -(64/5) nu g^3
    Bc = list(cr["B"])
    Bc[3] = sp.expand(Bc[3] + cr["Brd"][0] * (-R(64, 5) * nu))
    cmp_list("aie", [Bc[2], Bc[3]], ref["aie"], rows)

    s, rdot, Od = balance(cr)
    # rdot = -(64/5) nu g^3 {1 + ...}
    rr = shift(rdot, 3)
    rr = [sp.expand(sp.cancel(x / (-R(64, 5) * nu))) for x in rr]
    cmp_list("rd", rr[:2], ref["rd"], rows)
    oo = [sp.expand(sp.cancel(x / (R(96, 5) * nu))) for x in shift(Od, 3)]
    # Od carries g^(5/2) * g^3 = g^(11/2): the g^3 here is the leading power of rdot
    cmp_list("Od", oo[:2], ref["Od"], rows)

    # balance in x: Omega-dot = (96/5) nu g^(11/2) oo(g); g = x h(x)
    h = gam   # g = x * gam(x)
    hp = sbin(sadd(h, [-1] + [0] * NMAX), R(11, 2))   # (g/x)^(11/2)
    oo_x = scomp(oo, gx)
    Od_x = sscal(R(96, 5) * nu, smul(hp, oo_x))          # Omega-dot / x^(11/2)
    ex = ref["Ex"]
    dEdx = [-(nu / 2), -(nu / 2) * 2 * ex[1], -(nu / 2) * 3 * ex[2]] + [0] * (NMAX - 2)
    # dE/dt = dE/dx * dx/dOmega * Omega-dot, dx/dOmega = (2/3) x^(-1/2); Omega-dot = x^(11/2) Od_x
    flux = sscal(-R(2, 3), smul(dEdx, Od_x))          # times x^5
    f = [sp.expand(sp.cancel(x / (R(32, 5) * nu**2))) for x in flux]
    cmp_list("F1", f[:2], ref["F"][:2], rows)
    c2 = f[2]
    d2 = sp.expand(c2 - ref["F"][2])
    print(f"  F2 reported: x^2 coefficient of the balance from the typed equations = {c2}")
    print(f"     published 2PN flux coefficient = {ref['F'][2]};  difference = {d2}")
    for nv_ in (R(1, 4), R(1, 10)):
        print(f"     nu = {nv_}: balance {float(c2.subs(nu, nv_)):.6f}   published "
              f"{float(ref['F'][2].subs(nu, nv_)):.6f}   difference {float(d2.subs(nu, nv_)):.6f}")
    ok = all(o for _, o in rows)
    print("P2s summary:", ", ".join(f"{n} {'ok' if o else 'FAIL'}" for n, o in rows))
    print("P2s", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
