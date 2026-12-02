"""
#501: own derivation of the linearized l >= 2 polar equations of the signed-source sextic boson star.

Differences from derive_nonradial.py (the equations of record; allowed reading, read in full before this file
was written, so the derivation is not blind to its structure; see the I501-rpi5 README):
  * coordinates (t, r, x = cos theta, phi); the angular function Y(x) obeys the Legendre equation
    (1 - x^2) Y'' = 2 x Y' - LL Y, so no trigonometric functions appear;
  * the metric is written with A = g_tt^-1 and B = g_rr as plain functions (A = e^nu, B = e^lam);
  * the scalar is perturbed as two independent complex fields: Phi = e^{-i w t}(f + e p Y E),
    Phibar = e^{+i w t}(f + e q Y E), E = e^{s t}.  p = F + iG, q = F - iG of the usual real pair;
  * the linearization is the Palatini identity  dR_ab = nabla_c dGam^c_ab - nabla_b dGam^c_ac  with
    dGam^c_ab = 1/2 g^cd (nabla_a h_bd + nabla_b h_ad - nabla_d h_ab), covariant derivatives taken with
    the background connection;
  * the equations used are R_ab - Q (T_ab - g_ab T / 2) = 0 with Q = 8 pi eps, and the two Klein-Gordon
    equations; the Einstein tensor is never formed.

Regge-Wheeler gauge: h_tt = A H0 Y E, h_tr = H1 Y E, h_rr = B H2 Y E, h_thth = r^2 K Y E (and the phi part).

Outputs a pickle with the separated equations in the basis {Y, Y'}:  tt, tr, rr, tx, rx, xx, pp and KG_p, KG_q,
and a check that the O(e^0) equations vanish on the stated background equations.
Run:  python indep_polar501_derive.py   [outfile.pkl] [--mutate=bgq]
  bgq   background equations with Q -> -Q in A', B' (the check of the background residuals must then fail, exit 1).
Exit status 1 when a background residual is nonzero.
"""
import sys, pickle, time
import sympy as sp

MUT = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--mutate=')), None)
ARGS = [a for a in sys.argv[1:] if not a.startswith('--mutate=')]
T0 = time.time()
def tick(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)

t, r, x, ph = sp.symbols('t r x phi')
X = [t, r, x, ph]
w, s, Q, LL, LAM, MU = sp.symbols('omega s Q LL Lambda mu')
e = sp.Symbol('e')
I = sp.I

A = sp.Function('A')(r); B = sp.Function('B')(r); f = sp.Function('f')(r)
H0, H1, H2, K, p, q = [sp.Function(n)(r) for n in ('H0', 'H1', 'H2', 'K', 'p', 'q')]
Y = sp.Function('Y')(x)
E = sp.exp(s * t)

def V(z):   return z / 2 - LAM * z**2 / 4 + MU * z**3 / 6
def dV2(z): return 1 - LAM * z + MU * z**2           # 2 V'(z)

# ---- metric -----------------------------------------------------------------------------------------
g0 = sp.diag(-A, B, r**2 / (1 - x**2), r**2 * (1 - x**2))
g0i = g0.inv()
h = sp.zeros(4, 4)
h[0, 0] = A * H0 * Y * E
h[0, 1] = h[1, 0] = H1 * Y * E
h[1, 1] = B * H2 * Y * E
h[2, 2] = r**2 * K * Y * E / (1 - x**2)
h[3, 3] = r**2 * (1 - x**2) * K * Y * E

def Gam(g, gi):
    return [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                  for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]

G0 = [[[sp.simplify(G0abc) for G0abc in row] for row in plane] for plane in Gam(g0, g0i)]
tick("background Christoffels")

# covariant derivative of a (0,2) tensor T_ab:  nabla_c T_ab
def cov2(Tm):
    return [[[sp.diff(Tm[a, b], X[c]) - sum(G0[d][c][a] * Tm[d, b] + G0[d][c][b] * Tm[a, d] for d in range(4))
              for b in range(4)] for a in range(4)] for c in range(4)]       # index order [c][a][b]

nh = cov2(h)
# dGam^c_ab = 1/2 g0^cd (nabla_a h_bd + nabla_b h_ad - nabla_d h_ab)
dGam = [[[sum(g0i[c, d] * (nh[a][b][d] + nh[b][a][d] - nh[d][a][b]) for d in range(4)) / 2
          for b in range(4)] for a in range(4)] for c in range(4)]           # dGam[c][a][b]

# nabla_e dGam^c_ab  (mixed tensor)
def cov_dGam(e_, c, a, b):
    return (sp.diff(dGam[c][a][b], X[e_])
            + sum(G0[c][e_][d] * dGam[d][a][b] for d in range(4))
            - sum(G0[d][e_][a] * dGam[c][d][b] for d in range(4))
            - sum(G0[d][e_][b] * dGam[c][a][d] for d in range(4)))

dR = sp.zeros(4, 4)
for a in range(4):
    for b in range(a, 4):
        v = sum(cov_dGam(c, c, a, b) for c in range(4)) - sum(cov_dGam(b, c, a, c) for c in range(4))
        dR[a, b] = dR[b, a] = v
tick("delta R_ab (Palatini)")

# background Ricci
def ricci(Gm):
    R = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            R[a, b] = sum(sp.diff(Gm[c][a][b], X[c]) - sp.diff(Gm[c][a][c], X[b])
                          + sum(Gm[c][c][d] * Gm[d][a][b] - Gm[c][b][d] * Gm[d][a][c] for d in range(4))
                          for c in range(4))
    return R
R0 = ricci(G0).applyfunc(sp.simplify)
tick("background Ricci")

# ---- matter ------------------------------------------------------------------------------------------
Phi = sp.exp(-I * w * t) * (f + e * p * Y * E)
Phb = sp.exp(+I * w * t) * (f + e * q * Y * E)
g = g0 + e * h
gi = g0i - e * g0i * h * g0i                        # exact to O(e)
dPhi = [sp.diff(Phi, c) for c in X]
dPhb = [sp.diff(Phb, c) for c in X]
kin = sum(gi[a, b] * dPhb[a] * dPhi[b] for a in range(4) for b in range(4))
sq = Phi * Phb
Tm = sp.Matrix(4, 4, lambda a, b: (dPhb[a] * dPhi[b] + dPhb[b] * dPhi[a]) / 2 - g[a, b] * (kin / 2 + V(sq)))
trT = sum(gi[a, b] * Tm[a, b] for a in range(4) for b in range(4))
S = Tm - g * trT / 2
S0 = S.applyfunc(lambda z: sp.simplify(z.subs(e, 0)))
S1 = S.applyfunc(lambda z: sp.expand(sp.diff(z, e).subs(e, 0)))

trh = sum(g0i[a, b] * h[a, b] for a in range(4) for b in range(4))
sqrtg = sp.sqrt(A * B) * r**2 * (1 + e * trh / 2)
def box(F_):
    tot = 0
    for a in range(4):
        tot += sp.diff(sqrtg * sum(gi[a, b] * sp.diff(F_, X[b]) for b in range(4)), X[a])
    return tot / sqrtg
KGp = box(Phi) - dV2(sq) * Phi
KGq = box(Phb) - dV2(sq) * Phb
KGp0 = sp.simplify(KGp.subs(e, 0) * sp.exp(I * w * t))
tick("matter")

# ---- background equations (as stated in the model files) --------------------------------------------
fp = sp.diff(f, r)
kinb = (w**2 * f**2 / A + fp**2 / B) / 2
rho = kinb + V(f**2); pr = kinb - V(f**2)
Qb = -Q if MUT == 'bgq' else Q
Ap = A * ((B - 1) / r + Qb * r * B * pr)
Bp = B * ((1 - B) / r + Qb * r * B * rho)
fpp = -(2 / r + Ap / (2 * A) - Bp / (2 * B)) * fp + B * (dV2(f**2) - w**2 / A) * f

def bgsub(z):
    """Replace derivatives of A, B, f of order >= 1 (A, B) / >= 2 (f) by the background equations."""
    # third derivatives first, then second, then first.
    d1 = {sp.diff(A, r): Ap, sp.diff(B, r): Bp}
    for _ in range(4):
        z = z.subs({sp.diff(f, r, 4): sp.diff(fpp, r, 2), sp.diff(A, r, 4): sp.diff(Ap, r, 3), sp.diff(B, r, 4): sp.diff(Bp, r, 3)})
        z = z.subs({sp.diff(f, r, 3): sp.diff(fpp, r), sp.diff(A, r, 3): sp.diff(Ap, r, 2), sp.diff(B, r, 3): sp.diff(Bp, r, 2)})
        z = z.subs({sp.diff(f, r, 2): fpp, sp.diff(A, r, 2): sp.diff(Ap, r), sp.diff(B, r, 2): sp.diff(Bp, r)})
        z = z.subs(d1)
    return z

bg_res = [sp.simplify(bgsub(R0[a, a] - Q * S0[a, a])) for a in range(4)] + [sp.simplify(bgsub(KGp0))]
print("background residuals (all 0?):", [z == 0 for z in bg_res])
BG_OK = all(z == 0 for z in bg_res)
tick("background check")

# ---- first order equations, separation ---------------------------------------------------------------
Ypp = (2 * x * sp.diff(Y, x) - LL * Y) / (1 - x**2)
def legendre(z):
    z = sp.expand(z)
    for _ in range(4):
        z = z.subs(sp.diff(Y, x, 4), sp.diff(Ypp, x, 2)).subs(sp.diff(Y, x, 3), sp.diff(Ypp, x)).subs(sp.diff(Y, x, 2), Ypp)
    return z

Ys, Yps = sp.symbols('Ys Yps')
def clean(z):
    z = z * sp.exp(-s * t)
    z = sp.powsimp(sp.expand(z), combine='exp')
    z = legendre(z)
    z = z.subs(sp.diff(Y, x), Yps).subs(Y, Ys)
    return sp.expand(bgsub(z))

eqs = {}
names = {(0, 0): 'tt', (0, 1): 'tr', (1, 1): 'rr', (0, 2): 'tx', (1, 2): 'rx', (2, 2): 'xx', (3, 3): 'pp'}
for (a, b), nm in names.items():
    z = dR[a, b] - Q * S1[a, b]
    eqs[nm] = clean(z)
    tick(f"cleaned {nm}")
eqs['KGp'] = clean(sp.diff(KGp, e).subs(e, 0) * sp.exp(I * w * t))
eqs['KGq'] = clean(sp.diff(KGq, e).subs(e, 0) * sp.exp(-I * w * t))
tick("cleaned KG")

out = ARGS[0] if ARGS else 'indep_polar501_eqs.pkl'
with open(out, 'wb') as fh:
    pickle.dump({'eqs': eqs, 'bg_res': bg_res}, fh)
tick("saved " + out)
print('background residual check:', 'PASS' if BG_OK else 'FAIL', ' mutate =', MUT)
sys.exit(0 if BG_OK else 1)
