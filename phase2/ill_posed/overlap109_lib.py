"""
Comparison code for #109 (overlap lower bound behind #3's onset at t = x_1).  Interval arithmetic (mpmath iv); every
quantity is returned as an enclosure, and the bound uses the end that keeps it valid.  The planted controls
(overlap109_planted.py) and the real problem (overlap109_bound.py, overlap109_uniform.py) go through the same functions.

Units |M| = 1, f = 1 + 2/r, x = r - 2 ln(1 + r/2), c = (l+2)(l-1), eps = 1/c, rho = c r, omega = c(c+2)/12.
"Hat" units: Vh = V/c^4, Gh = G/c^2, omh = omega/c^2 = (1 + 2 eps)/12, and c^2 x for lengths, so the l = oo limit is finite.

  stair(a, d)            Lemma S.  a[k] >= sqrt(V) on step k (V decreasing), d[k] <= length of step k.  G_0 = oo,
                         G_{k+1} = Phi(a_k, d_k, G_k), Phi(a, d, G) = a (q e^{2ad} + 1)/(q e^{2ad} - 1), q = (G+a)/(G-a).
                         Returns upper bounds G_k of sup_{x >= y_k} g.
  cost(om, R, L)         sum_k (sqrt(om^2 + R_k) - om) L_k, an upper Riemann sum of int (Q - omega) for nonincreasing R.
  assemble(...)          Theorem O: lower bound of ln a_l from the normalisation, the exponent and the data term.
"""
import mpmath as mp

iv = mp.iv
iv.dps = 30

MUT = set()   # set by the calling script: 'frozen' uses a_k = sqrt(V) at the right end of each step (not a majorant)


def I(v):
    """an exact rational or an mpf/str as a point interval."""
    if hasattr(v, 'numerator'):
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


def cost(om, R, L):
    """sum_k (sqrt(om^2 + R_k) - om) L_k with R_k, L_k upper bounds and om a lower bound of omega (the summand increases
    in R and L and decreases in om).  Returns an upper bound."""
    s = iv.mpf(0)
    O = iv.mpf(om)
    for Rk, Lk in zip(R, L):
        s += (iv.sqrt(O**2 + iv.mpf(Rk)) - O) * iv.mpf(Lk)
    return hi(s)


def assemble(om, xe_hi, xs_lo, x1, C_hi, lnD_lo):
    """Theorem O: ln a >= -1/2 ln(x_e + 1/(2 omega)) - omega (x_1 - x_s) - C + ln D.
    om exact (point), xe_hi >= x_e, xs_lo <= x_low, x1 exact, C_hi >= cost, lnD_lo <= ln of the data integral.
    Returns a lower bound of ln a (mpf)."""
    O = I(om)
    v = -iv.log(iv.mpf(xe_hi) + 1 / (2 * O)) / 2 - O * (I(x1) - iv.mpf(xs_lo)) - iv.mpf(C_hi) + iv.mpf(lnD_lo)
    return lo(v)


def lnD_indicator(Q1_hi, x1, x2):
    """ln of int_{x1}^{x2} e^{-Q1 (x - x1)} dx = ln((1 - e^{-Q1 (x2 - x1)})/Q1), decreasing in Q1; lower bound."""
    Q = iv.mpf(Q1_hi)
    return lo(iv.log((1 - iv.exp(-Q * (I(x2) - I(x1)))) / Q))
