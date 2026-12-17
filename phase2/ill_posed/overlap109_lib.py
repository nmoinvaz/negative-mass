"""
Comparison code for #109 (overlap lower bound behind #3's onset at t = x_1).  Interval arithmetic (mpmath iv); every
quantity is returned as an enclosure, and the bound uses the end that keeps it valid.  The planted controls
(overlap109_planted.py) and the real problem (overlap109_bound.py, overlap109_uniform.py) go through the same functions.

Units |M| = 1, f = 1 + 2/r, x = r - 2 ln(1 + r/2), c = (l+2)(l-1), eps = 1/c, rho = c r, omega = c(c+2)/12.
"Hat" units: Vh = V/c^4, Gh = G/c^2, omh = omega/c^2 = (1 + 2 eps)/12, and c^2 x for lengths, so the l = oo limit is finite.

  stair(a, d)            Lemma S.  a[k] >= sqrt(V) on step k (V decreasing), d[k] <= length of step k.  G_0 = oo,
                         G_{k+1} = Phi(a_k, d_k, G_k), Phi(a, d, G) = a (q e^{2ad} + 1)/(q e^{2ad} - 1), q = (G+a)/(G-a).
                         Returns upper bounds G_k of sup_{x >= y_k} g.
  runsup(G, Vlo, k0)     Lemma S': R_k = max(max_{k <= j < N} [2 G_j^2 - V(y_{j+1})], 2 G_N^2) >= sup_{x >= y_k} V-hat
                         for y_k >= x_* (there g > 0, V-hat = 2 g^2 - V, g <= G_j and V >= V(y_{j+1}) on step j).
  hat_stair(grid, ...)   Lemma S on a rho grid in hat units, for one l (exact step lengths) or for all eps <= eps_0.
  cost(om, R, L)         sum_k (sqrt(om^2 + R_k) - om) L_k, an upper Riemann sum of int (Q - omega) for nonincreasing R.
  assemble(...)          Theorem O: lower bound of ln a_l from the normalisation, the exponent and the data term.
"""
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modes as M

iv = mp.iv
iv.dps = 30

def I(v):
    """an exact rational (Fraction or int) or an mpf/str as an interval."""
    if hasattr(v, 'numerator') and not isinstance(v, mp.mpf):
        return iv.mpf(v.numerator) / v.denominator
    return iv.mpf(v)


def hi(v):
    return mp.mpf(v.b)


def lo(v):
    return mp.mpf(v.a)


def x_of_r(r):
    """enclosure of x(r) = r - 2 ln(1 + r/2) for an interval r."""
    return r - 2 * iv.log(1 + r / 2)


def Vh(rho, eps):
    """V/c^4 = 8 (2 + eps rho) N_Z / (rho^4 (rho - 6)^2), N_Z = (1 + 2 eps) rho^3/8 - 3 rho^2/4 + 9 rho/2 - 9 (dg_proof 4.2)."""
    nz = (1 + 2 * eps) * rho**3 / 8 - 3 * rho**2 / 4 + 9 * rho / 2 - 9
    return 8 * (2 + eps * rho) * nz / (rho**4 * (rho - 6)**2)


def phi(a, d, G):
    """upper bound of the time-d value of y' = a^2 - y^2, y(0) = G >= a (G = None means +oo).  a, d, G are point bounds
    (mpf): a an upper bound, d a lower bound, G an upper bound; Phi increases in a and G and decreases in d."""
    A = iv.mpf(a)
    e = iv.exp(2 * A * iv.mpf(d))
    if G is None:
        q = iv.mpf(1)
    else:
        Gi = iv.mpf(G)
        if not G > a:
            raise ValueError("staircase: G <= a")
        q = (Gi + A) / (Gi - A)
    return hi(A * (q * e + 1) / (q * e - 1))


def stair(a, d):
    """Lemma S.  a[k] upper bounds of sqrt(V) on step k, d[k] lower bounds of the step lengths (k = 0..n-1).  Returns
    G[0..n] with G[0] = None (+oo) and G[k] >= sup_{x >= y_k} g for k >= 1 (and g's sup over every later step)."""
    G = [None]
    for k in range(len(a)):
        G.append(phi(a[k], d[k], G[-1]))
    return G


def runsup(G, Vlo, k0):
    """Lemma S'.  G from stair (upper bounds), Vlo[j] lower bounds of V(y_j).  Returns R with R[k] an upper bound of
    sup_{x >= y_k} V-hat for k >= k0 (k0 >= 1 and y_k0 >= x_*); entries below k0 are None."""
    N = len(G) - 1
    R = [None] * (N + 1)
    m = hi(2 * iv.mpf(G[N])**2)
    R[N] = m
    for j in range(N - 1, k0 - 1, -1):
        m = max(m, hi(2 * iv.mpf(G[j])**2 - iv.mpf(Vlo[j + 1])))
        R[j] = m
    return R


def cost(om, R, L):
    """sum_k (sqrt(om^2 + R_k) - om) L_k with R_k, L_k upper bounds and om a lower bound of omega (the summand increases
    in R and L and decreases in om).  Returns an upper bound."""
    s = iv.mpf(0)
    O = I(om)
    for Rk, Lk in zip(R, L):
        s += (iv.sqrt(O**2 + I(Rk)) - O) * I(Lk)
    return hi(s)


def assemble(om, xe_hi, xs_lo, x1, C_hi, lnD_lo):
    """Theorem O: ln a >= -1/2 ln(x_e + 1/(2 omega)) - omega (x_1 - x_s) - C + ln D.
    om exact (point), xe_hi >= x_e, xs_lo <= x_low, x1 exact, C_hi >= cost, lnD_lo <= ln of the data integral.
    Returns a lower bound of ln a (mpf)."""
    O = I(om)
    v = -iv.log(I(xe_hi) + 1 / (2 * O)) / 2 - O * (I(x1) - I(xs_lo)) - I(C_hi) + I(lnD_lo)
    return lo(v)


def lnD_indicator(Q1_hi, x1, x2):
    """ln of int_{x1}^{x2} e^{-Q1 (x - x1)} dx = ln((1 - e^{-Q1 (x2 - x1)})/Q1), decreasing in Q1; lower bound."""
    Q = iv.mpf(Q1_hi)
    return lo(iv.log((1 - iv.exp(-Q * (I(x2) - I(x1)))) / Q))


def hat_stair(grid, eps_V, c=None, eps_len=None, frozen=False):
    """Lemma S in hat units on rho_k = grid[k] (rationals).  a_k = sqrt(V(rho_k)/c^4) at eps_V (upper end); step lengths
    d_k = c^2 (x_{k+1} - x_k): for one l (c given) the lower end of the exact difference, for every eps <= eps_len the
    lower bound (rho_{k+1}^2 - rho_k^2)/(2 (2 + eps_len rho_{k+1})) (overlap109_symbolic S8).  frozen: a_k at rho_{k+1}
    (a mutation: not a majorant).  Returns G (G[0] = None)."""
    a, d = [], []
    if c is not None:
        xg = [x_of_r(I(Fr(g) / c)) for g in grid]
    for k in range(len(grid) - 1):
        gk = grid[k + 1] if frozen else grid[k]
        a.append(hi(iv.sqrt(Vh(I(gk), I(eps_V)))))
        if c is not None:
            d.append(lo((xg[k + 1] - xg[k]) * c**2))
        else:
            g0, g1 = I(grid[k]), I(grid[k + 1])
            d.append(lo((g1**2 - g0**2) / (2 * (2 + I(eps_len) * g1))))
    return stair(a, d)


def hat_R(G, grid, eps_Vlo, k0):
    """Lemma S' in hat units: R_k >= sup_{x >= y_k} V-hat/c^4 for k >= k0, with V >= V(rho, eps_Vlo) (lower end)."""
    Vlo = [lo(Vh(I(g), I(eps_Vlo))) for g in grid]
    return runsup(G, Vlo, k0)


def psi_sign(l, rho):
    """exact sign of Psi = rho^2 (2 + eps rho) N^2 - 4 N_Z X^2 at rational rho (the sign of V-hat for rho > 6, dg_proof 4.2)."""
    c = M.cc(l)
    eps = Fr(1, c)
    co = M.chi_coeffs(l)
    X = sum(c * co[n] * (rho / c)**n for n in range(len(co)))
    Xp = sum(n * co[n] * (rho / c)**(n - 1) for n in range(1, len(co)))      # dX/drho = chi'(rho/c)
    N = X - (rho - 6) * Xp
    NZ = (1 + 2 * eps) * rho**3 / 8 - Fr(3, 4) * rho**2 + Fr(9, 2) * rho - 9
    P = rho**2 * (2 + eps * rho) * N**2 - 4 * NZ * X**2
    return (P > 0) - (P < 0)


def r_bracket(xv):
    """rationals r_lo < r_hi with x(r_lo) < xv < x(r_hi) (xv a Fraction), certified in interval arithmetic."""
    with mp.workdps(40):
        r = M.r_of_x(mp.mpf(xv.numerator) / xv.denominator)
        rl = Fr(mp.nstr(r * (1 - mp.mpf('1e-15')), 25))
        rh = Fr(mp.nstr(r * (1 + mp.mpf('1e-15')), 25))
    X = I(xv)
    assert x_of_r(I(rl)).b < X.a and X.b < x_of_r(I(rh)).a
    return rl, rh


def overlap_ca1(l, x1=0.02, x2=0.05):
    """a_l = <psi_l, 1_[x1, x2]> with causal.py's code path (modes.psihat_unnorm, modes.norm_psihat, its quadrature points)."""
    with mp.workdps(40):
        r1, r2 = M.r_of_x(x1), M.r_of_x(x2)
        nrm = M.norm_psihat(l)
        pts = [r1] + [r1 + (r2 - r1) * s for s in (0.25, 0.5, 0.75)] + [r2]
        return mp.quad(lambda r: M.psihat_unnorm(l, r) * r / (r + 2), pts) / nrm
