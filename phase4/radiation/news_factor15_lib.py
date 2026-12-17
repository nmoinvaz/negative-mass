"""Shared code for the #15 checks: the Bonnor-Swaminarayan (BS) metric as printed in Pravda-Pravdova
(gr-qc/9806114) eqs. (18)-(20), a finite-difference Ricci tensor, and the mutations.

Signature (+,-,-,-). Coordinates (t, rho, phi, z) for the Ricci code, (t, X, Y, z) for the news code.
Everything is mpmath with a high working precision; derivatives are central differences with a tiny step.
"""
import mpmath as mp

mp.mp.dps = 150

MUTATIONS = ("lam_linear_sign", "drop_f", "drop_quad", "mu_const", "swap_a", "k2")


def params20(eps, h, mutate=None):
    """h2 = h, h1 = h + eps, a1, a2, k from PP eq. (20)."""
    h2 = mp.mpf(h); h1 = h2 + mp.mpf(eps)
    a1 = (h1 - h2)**2/(2*h2); a2 = -(h1 - h2)**2/(2*h1); k = mp.mpf(1)
    if mutate == "swap_a":
        a1, a2 = a2, a1
    if mutate == "k2":
        k = mp.mpf(2)
    return a1, h1, a2, h2, k


def lam_mu_parts(t, rho, z, a1, h1, a2, h2, k, mutate=None):
    """(mu, lam_lin, lam_quad, lam_f) of PP eq. (19); lam = lam_lin + lam_quad + lam_f + ln k."""
    t = mp.mpf(t); rho = mp.mpf(rho); z = mp.mpf(z)
    x2 = z*z - t*t
    R = (rho*rho + x2)/2
    R1 = mp.sqrt((R - h1)**2 + 2*rho*rho*h1)
    R2 = mp.sqrt((R - h2)**2 + 2*rho*rho*h2)
    mu = -2*a1/R1 - 2*a2/R2 + 2*a1/h1 + 2*a2/h2 + mp.log(k)
    if mutate == "mu_const":
        mu = -2*a1/R1 - 2*a2/R2 + 2*a2/h2 + mp.log(k)
    lin = 2*a1*R/(h1*R1) + 2*a2*R/(h2*R2)
    if mutate == "lam_linear_sign":
        lin = -lin
    quad = -rho*rho*x2*(a1**2/R1**4 + a2**2/R2**4)
    if mutate == "drop_quad":
        quad = mp.mpf(0)
    if a1 == 0 or a2 == 0:
        fterm = mp.mpf(0)
    else:
        f = 4/(R1*R2)*(rho*rho*x2 + (R - rho*rho - h1)*(R - rho*rho - h2) - R1*R2)
        fterm = a1*a2/(h1 - h2)**2*f
        if mutate == "drop_f":
            fterm = mp.mpf(0)
    return mu, lin, quad, fterm


def lam_mu(t, rho, z, a1, h1, a2, h2, k, mutate=None):
    """lambda and mu of PP eq. (19) (first block); a2 = 0 gives one ring."""
    mu, lin, quad, fterm = lam_mu_parts(t, rho, z, a1, h1, a2, h2, k, mutate)
    return fterm + quad + lin + mp.log(k), mu


def g_cyl(t, rho, z, ring, mutate=None):
    """Metric components in (t, rho, phi, z) as a 4x4 mp matrix (function of t, rho, z only)."""
    lam, mu = lam_mu(t, rho, z, *ring, mutate=mutate)
    el, em = mp.e**lam, mp.e**mu
    t = mp.mpf(t); z = mp.mpf(z); rho = mp.mpf(rho)
    x2 = z*z - t*t
    g = mp.zeros(4, 4)
    g[0, 0] = (z*z*em - t*t*el)/x2
    g[3, 3] = -(z*z*el - t*t*em)/x2
    g[0, 3] = g[3, 0] = z*t*(el - em)/x2
    g[1, 1] = -el
    g[2, 2] = -rho*rho/em
    return g


def ricci_cyl(gfun, p, d=mp.mpf(10)**-25):
    """Ricci tensor of a metric g(t, rho, z) (4x4, indices t, rho, phi, z) at p = (t, rho, z).
    Central differences of g on the 27-point stencil; phi-independent."""
    idx = (0, 1, 3)               # coordinate slots of (t, rho, z)
    G = {}
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for l in (-1, 0, 1):
                G[(i, j, l)] = gfun(p[0] + i*d, p[1] + j*d, p[2] + l*d)
    g0 = G[(0, 0, 0)]
    dg = [mp.zeros(4, 4) for _ in range(4)]            # dg[c][a,b] = d_c g_ab
    ddg = [[mp.zeros(4, 4) for _ in range(4)] for _ in range(4)]
    for s in range(3):
        e = [0, 0, 0]; e[s] = 1; e = tuple(e); em_ = tuple(-v for v in e)
        dg[idx[s]] = (G[e] - G[em_])/(2*d)
        ddg[idx[s]][idx[s]] = (G[e] - 2*g0 + G[em_])/d**2
    for s in range(3):
        for r in range(s + 1, 3):
            pp = [0, 0, 0]; pp[s] = 1; pp[r] = 1
            pm = [0, 0, 0]; pm[s] = 1; pm[r] = -1
            mpp = [0, 0, 0]; mpp[s] = -1; mpp[r] = 1
            mm = [0, 0, 0]; mm[s] = -1; mm[r] = -1
            m = (G[tuple(pp)] - G[tuple(pm)] - G[tuple(mpp)] + G[tuple(mm)])/(4*d*d)
            ddg[idx[s]][idx[r]] = m; ddg[idx[r]][idx[s]] = m
    gi = g0**-1
    # d_e g^{ab} = -g^{ap} d_e g_pq g^{qb}
    dgi = [-(gi*dg[c]*gi) for c in range(4)]
    n = range(4)

    def Gam(a, b, c):
        return sum(gi[a, dd]*(dg[b][dd, c] + dg[c][dd, b] - dg[dd][b, c]) for dd in n)/2

    Gm = [[[Gam(a, b, c) for c in n] for b in n] for a in n]

    def dGam(e, a, b, c):
        s1 = sum(dgi[e][a, dd]*(dg[b][dd, c] + dg[c][dd, b] - dg[dd][b, c]) for dd in n)/2
        s2 = sum(gi[a, dd]*(ddg[e][b][dd, c] + ddg[e][c][dd, b] - ddg[e][dd][b, c]) for dd in n)/2
        return s1 + s2

    Ric = mp.zeros(4, 4)
    for b in n:
        for c in n:
            v = sum(dGam(a, a, b, c) for a in n) - sum(dGam(c, a, b, a) for a in n)
            v += sum(Gm[a][a][dd]*Gm[dd][b][c] for a in n for dd in n)
            v -= sum(Gm[a][c][dd]*Gm[dd][b][a] for a in n for dd in n)
            Ric[b, c] = v
    return Ric


def maxabs(M):
    return max(abs(M[i, j]) for i in range(M.rows) for j in range(M.cols))


def news_S(hfun, t, X, z, e, d=mp.mpf(10)**-12):
    """R_{t e t e} of the linearized metric h (g = eta + h, signature +---) at (t, X, Y=0, z), e = (eX, ez).
    hfun(t, X, z) returns h_{mu nu} as a 4x4 matrix in Cartesian (t, X, Y, z). Derivatives are central differences of
    step d along t and along e; the transverse vector e is held constant (it is a constant vector of the background)."""
    ev = mp.matrix([0, e[0], 0, e[1]])

    def comp(i, j):
        tt, s = i, j
        h = hfun(t + tt*d, X + s*d*e[0], z + s*d*e[1])
        hee = (ev.T*h*ev)[0]
        hte = sum(h[0, a]*ev[a] for a in range(4))
        return h[0, 0], hte, hee
    P = {(i, j): comp(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)}
    d2 = d*d
    dts_hte = (P[(1, 1)][1] - P[(1, -1)][1] - P[(-1, 1)][1] + P[(-1, -1)][1])/(4*d2)
    dtt_hee = (P[(1, 0)][2] - 2*P[(0, 0)][2] + P[(-1, 0)][2])/d2
    dss_htt = (P[(0, 1)][0] - 2*P[(0, 0)][0] + P[(0, -1)][0])/d2
    return (2*dts_hte - dtt_hee - dss_htt)/2
