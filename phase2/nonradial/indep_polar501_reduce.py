"""
#501: reduce the separated l >= 2 polar equations of indep_polar501_derive.py to a first-order system.

Unknowns  y = (H0, H1, K, a, a1, b, b1)  with  p = f a,  q = f b,  a1 = a',  b1 = b'  (f = background |Phi|).
  * H0' , H1' , K'  from the (r theta), (t theta), (t r) equations;
  * a1', b1'         from the two Klein-Gordon equations;
  * one algebraic constraint C(y) = 0 from (r r); (t t) and the trace are multiples of it.
Checks printed:
  (c1) (theta theta - phi phi) gives H2 = H0;
  (c2) the (r r), (t t) and trace rows are proportional (rank 1);
  (c3) dC/dr = lambda(r) C along the flow, lambda independent of y;
  (c4) every coefficient is a function of (r, A, B, u, F2, s, w, Q, LL, Lam, mu), u = f'/f, F2 = f^2.
Writes indep_polar501_coef.py: functions  tmat(...) -> T (y' = T y)  and  cvec(...) -> c (C = c . y).
  (c5) the scaled system reproduces the unscaled flow;
  (c6) in vacuum the metric block reproduces the Zerilli equation under the Moncrief map printed in RESULTS.md.
Run:  python indep_polar501_reduce.py eqs.pkl [--mutate=moncrief]
  moncrief  3 lam M r -> 2 lam M r in the map of (c6): that check must fail.
  pp        (phi phi) equation times 1.1 (c1)         ttrow   (t t) row + 0.01 r H0 (c2)
  cdrift    constraint + 0.01 r K (c3)                 nofs    f' left unreplaced (c4)        uscale  a1 = P/f - 2 u a (c5)
Every check has a bar; exit status 1 when one fails.  A mutated run does not write the coefficient file.
"""
import sys, pickle, time
import numpy as np
import sympy as sp
from sympy.printing.numpy import NumPyPrinter

MUT = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--mutate=')), None)
ARGV = [a for a in sys.argv[1:] if not a.startswith('--mutate=')]
OK = {}
T0 = time.time()
def tick(m): print(f"[{time.time() - T0:6.1f}s] {m}", flush=True)

d = pickle.load(open(ARGV[0], 'rb')); eqs = d['eqs']
r, x = sp.symbols('r x'); Ys, Yps = sp.symbols('Ys Yps')
s, w, Q, LL, LAM, MU = sp.symbols('s omega Q LL Lambda mu')
Sy = sp.Symbol

names = ['A', 'B', 'f', 'H0', 'H1', 'H2', 'K', 'p', 'q']
F = {n: sp.Function(n)(r) for n in names}
sub = {}
for n in names:
    for k in range(4, 0, -1):
        sub[sp.diff(F[n], r, k)] = Sy(f'{n}_{k}')
sub0 = {F[n]: Sy(f'{n}_0') for n in names}
tosym = lambda z: z.subs(sub).subs(sub0)
pert = [f'{n}_{k}' for n in ('H0', 'H1', 'H2', 'K', 'p', 'q') for k in range(3)]

# ---- separation: coefficients of the jets in the basis {Ys, Yps} -------------------------------------
sep = {}
for k, v in eqs.items():
    z = tosym(sp.expand(v)); res = {}
    for j in pert:
        c = z.coeff(Sy(j))
        if c != 0:
            res[j] = (sp.cancel(sp.together(c.coeff(Ys))), sp.cancel(sp.together(c.coeff(Yps))))
    sep[k] = res
tick("separated")
full = lambda k: sum((sep[k][j][0] * Ys + sep[k][j][1] * Yps) * Sy(j) for j in sep[k])
E = {k: sum(sep[k][j][0] * Sy(j) for j in sep[k]) for k in ('tt', 'tr', 'rr', 'KGp', 'KGq')}
E['tx'] = sum(sep['tx'][j][1] * Sy(j) for j in sep['tx'])
E['rx'] = sum(sep['rx'][j][1] * Sy(j) for j in sep['rx'])
Exx, Epp = full('xx'), full('pp')
if MUT == 'pp':
    Epp = Epp * sp.Rational(11, 10)
Ssum = sp.expand(sp.cancel(sp.together((1 - x**2) * Exx + Epp / (1 - x**2))))
Sdif = sp.expand(sp.cancel(sp.together((1 - x**2) * Exx - Epp / (1 - x**2))))
E['trace'] = sp.expand(Ssum.coeff(Ys) / 2)
tf = sp.expand(sp.cancel(Sdif.coeff(Yps) / x) / 2)
print("(c1) traceless part (H0 - H2) form:", sp.factor(tf))
OK['c1 traceless = (H0-H2)/2'] = sp.simplify(tf - (Sy('H0_0') - Sy('H2_0')) / 2) == 0

H0, H1, K, p, q = [Sy(n + '_0') for n in ('H0', 'H1', 'K', 'p', 'q')]
H0p, H1p, Kp, pp, qp = [Sy(n + '_1') for n in ('H0', 'H1', 'K', 'p', 'q')]
H0pp, H1pp, Kpp, ppp, qpp = [Sy(n + '_2') for n in ('H0', 'H1', 'K', 'p', 'q')]
H2, H2p, H2pp = Sy('H2_0'), Sy('H2_1'), Sy('H2_2')
A, B, f, fp = Sy('A_0'), Sy('B_0'), Sy('f_0'), Sy('f_1')
P, Qq = sp.symbols('P Qq')

Ed = {k: sp.expand(v.subs({H2pp: H0pp, H2p: H0p, H2: H0})) for k, v in E.items()}

V = lambda z: z / 2 - LAM * z**2 / 4 + MU * z**3 / 6
dV2 = lambda z: 1 - LAM * z + MU * z**2
kin = (w**2 * f**2 / A + fp**2 / B) / 2
rho = kin + V(f**2); pr = kin - V(f**2)
Ap = A * ((B - 1) / r + Q * r * B * pr); Bp = B * ((1 - B) / r + Q * r * B * rho)
fpp = -(2 / r + Ap / (2 * A) - Bp / (2 * B)) * fp + B * (dV2(f**2) - w**2 / A) * f

sKp = sp.solve(Ed['tr'].subs({pp: P, qp: Qq}), Kp)[0]
sH0p = sp.solve(Ed['rx'].subs(Kp, sKp).subs({pp: P, qp: Qq}), H0p)[0]
sH1p = sp.solve(Ed['tx'], H1p)[0]
tick("first-order metric equations solved")
sub1 = {H0p: sH0p, H1p: sH1p, Kp: sKp, pp: P, qp: Qq}
kgP = sp.solve(Ed['KGp'].subs(sub1).subs(ppp, Sy('PP')), Sy('PP'))[0]
kgQ = sp.solve(Ed['KGq'].subs(sub1).subs(qpp, Sy('QQ')), Sy('QQ'))[0]
tick("KG solved for p'', q''")
jets = [H0, H1, K, p, P, q, Qq]
rhs = {H0: sH0p, H1: sH1p, K: sKp, p: P, P: kgP, q: Qq, Qq: kgQ}

def ddr(z):
    out = sp.diff(z, r) + sp.diff(z, A) * Ap + sp.diff(z, B) * Bp + sp.diff(z, f) * fp + sp.diff(z, fp) * fpp
    return out + sum(sp.diff(z, j) * rhs[j] for j in jets)

sub2 = {H0pp: ddr(sH0p), H1pp: ddr(sH1p), Kpp: ddr(sKp)}
cons = {k: sp.expand(Ed[k].subs(sub2).subs(sub1)) for k in ('rr', 'tt', 'trace')}
if MUT == 'ttrow':
    cons['tt'] = cons['tt'] + sp.Rational(1, 100) * r * Sy('H0_0')
tick("constraint rows built")

# (c2) rank-1 of the constraint rows, (c3) dC/dr = lambda C
vals = {r: 1.3, A: 1.2, B: 1.5, f: 0.3, fp: -0.2, s: 0.7 + 0.1j, w: 0.43, Q: -8 * np.pi, LL: 6.0, LAM: 10240.,
        MU: 10240.**2 / 4.8}
rows = [[complex(sp.N(cons[k].coeff(j).subs(vals))) for j in jets] for k in ('rr', 'tt', 'trace')]
sv = np.linalg.svd(np.array(rows), compute_uv=False)
print("(c2) singular values of the (rr, tt, trace) constraint rows:", sv, " ratio sv2/sv1 = %.2e" % (sv[1] / sv[0]))
OK['c2 rank 1, sv2/sv1 <= 1e-12'] = sv[1] / sv[0] <= 1e-12
C = cons['rr']
if MUT == 'cdrift':
    C = C + sp.Rational(1, 100) * r * Sy('K_0')
dC = ddr(C)
sy_all = [r, A, B, f, fp, s, w, Q, LL, LAM, MU] + jets
fC = sp.lambdify(sy_all, C, 'numpy'); fdC = sp.lambdify(sy_all, dC, 'numpy')
args = [vals[k] for k in (r, A, B, f, fp, s, w, Q, LL, LAM, MU)]
rng = np.random.default_rng(5)
ratios = []
for _ in range(5):
    y = list(rng.normal(size=7) + 1j * rng.normal(size=7))
    ratios.append(fdC(*args, *y) / fC(*args, *y))
ratios = np.array(ratios)
print("(c3) dC/C at 5 random y:", ratios[0], " spread", np.max(np.abs(ratios - ratios[0])) / abs(ratios[0]))
OK['c3 dC/dr = lambda C, spread <= 1e-12'] = np.max(np.abs(ratios - ratios[0])) / abs(ratios[0]) <= 1e-12

# ---- scaled variables  p = f a, q = f b ------------------------------------------------------------------
u, F2 = sp.symbols('u F2', positive=True)
a, a1, b, b1 = sp.symbols('a a1 b b1')
fsym = sp.sqrt(F2)
to_new = {p: fsym * a, P: fsym * (a1 + (2 if MUT == 'uscale' else 1) * u * a), q: fsym * b, Qq: fsym * (b1 + u * b), f: fsym, fp: u * fsym}
if MUT == 'nofs':
    del to_new[fp]
ynew = [H0, H1, K, a, a1, b, b1]
fpp_over_f = sp.expand(fpp / f).subs(fp, u * f)
up = fpp_over_f - u**2                       # u' = f''/f - u^2
dnew = {}
dnew[H0] = sH0p; dnew[H1] = sH1p; dnew[K] = sKp
dnew[a] = kgP / f - u * (a1 + u * a) * 1 - up * a - u * a1
dnew[b] = kgQ / f - u * (b1 + u * b) * 1 - up * b - u * b1
# the scaled flow: a' = a1, b' = b1 are identities; a1' and b1' from the KG equations
rows_new = []
for z in (sH0p, sH1p, sKp):
    rows_new.append(z)
Tdict = {}
Tsrc = [sH0p, sH1p, sKp, None, dnew[a], None, dnew[b]]
Tsrc[3] = a1; Tsrc[5] = b1
Tm = sp.zeros(7, 7)
subs_all = lambda z: sp.simplify(z.subs(to_new)) if False else z.subs(to_new)
for i, z in enumerate(Tsrc):
    z = sp.expand(subs_all(sp.sympify(z)))
    z = z.subs(fsym, Sy('fs')).subs(sp.sqrt(F2), Sy('fs'))
    z = sp.expand(z)
    for jn, yj in enumerate(ynew):
        c = z.coeff(yj)
        Tm[i, jn] = sp.cancel(sp.together(c))
    assert sp.expand(z).subs({yj: 0 for yj in ynew}) == 0, i
# the u' above still contains f; rewrite f -> sqrt(F2) via the same map (done in subs_all) -- check no 'f_0' left
left = set()
for e_ in Tm:
    left |= {str(sy) for sy in sp.sympify(e_).free_symbols if str(sy) in ('f_0', 'f_1')}
print("(c4) leftover background-f symbols in T:", left)
cvec = [sp.cancel(sp.together(sp.expand(C.subs(to_new)).coeff(yj))) for yj in ynew]
left_c = set()
for e_ in cvec:
    left_c |= {str(sy) for sy in sp.sympify(e_).free_symbols if str(sy) in ('f_0', 'f_1')}
print("(c4) leftover f in constraint row:", left_c)
OK['c4 no leftover f'] = (not left) and (not left_c)
if not OK['c4 no leftover f']:
    print('FAIL c4 no leftover f'); print('reduce checks: FAIL  mutate =', MUT); sys.exit(1)
tick("scaled system built")

# ---- numeric check that the scaled T reproduces the unscaled flow --------------------------------------
Fr = Sy('fs')
vals2 = {r: 1.3, A: 1.2, B: 1.5, s: 0.7 + 0.1j, w: 0.43, Q: -8 * np.pi, LL: 6.0, LAM: 10240., MU: 10240.**2 / 4.8,
         u: -0.7, F2: 0.09}
fnum = float(sp.sqrt(vals2[F2]))
tmn = np.array([[complex(sp.N(Tm[i, j].subs(vals2).subs(Fr, fnum))) for j in range(7)] for i in range(7)])
yv = rng.normal(size=7) + 1j * rng.normal(size=7)
# unscaled evaluation
unsc = {f: fnum, fp: vals2[u] * fnum, H0: yv[0], H1: yv[1], K: yv[2], p: fnum * yv[3], q: fnum * yv[5],
        P: fnum * (yv[4] + vals2[u] * yv[3]), Qq: fnum * (yv[6] + vals2[u] * yv[5])}
unsc.update({k: v for k, v in vals2.items() if k in (r, A, B, s, w, Q, LL, LAM, MU)})
dd = [complex(sp.N(sH0p.subs(unsc))), complex(sp.N(sH1p.subs(unsc))), complex(sp.N(sKp.subs(unsc)))]
print("(c5) scaled vs unscaled H0', H1', K' (max abs, max |value|):", np.max(np.abs(tmn[:3] @ yv - np.array(dd))), np.max(np.abs(dd)))
OK["c5 scaled = unscaled (H0', H1', K'), rel <= 1e-8"] = np.max(np.abs(tmn[:3] @ yv - np.array(dd))) <= 1e-8 * np.max(np.abs(dd))
# a'' check: unscaled P' = kgP; a1' = (P' - ...) was constructed analytically; verify numerically via finite check of a = p/f
Pp = complex(sp.N(kgP.subs(unsc)))
# a1 = P/f - u a ;  a1' = P'/f - P f'/f^2 - u' a - u a1  with u' from the background ODE
upv = complex(sp.N(up.subs({f: fnum, u: vals2[u], **{k: v for k, v in vals2.items() if k in (r, A, B, s, w, Q, LL, LAM, MU)}})))
a1p = Pp / fnum - (unsc[P] / fnum) * vals2[u] - upv * yv[3] - vals2[u] * yv[4]
print("(c5) scaled vs unscaled a1' (abs diff, |value|):", abs((tmn[4] @ yv) - a1p), abs(a1p))
OK["c5 scaled = unscaled (a1'), rel <= 1e-8"] = abs((tmn[4] @ yv) - a1p) <= 1e-8 * abs(a1p)

# ---- (c6) vacuum limit: Zerilli equation under the Moncrief map ---------------------------------------
# The map (Zerilli 1970; Moncrief 1974, as printed in RESULTS.md) is verified against the equations above:
# with Z'' from the Zerilli equation, (K, H1/s) from the map and H0 from the constraint, the metric block of
# y' = T y must hold identically.
M_, lm = sp.symbols('M lam')
fS = 1 - 2 * M_ / r
Zf = sp.Function('Z')(r)
Zp_ = Zf.diff(r)
Vz = fS * (2 * lm**2 * (lm + 1) * r**3 + 6 * lm**2 * M_ * r**2 + 18 * lm * M_**2 * r + 18 * M_**3) / (r**3 * (lm * r + 3 * M_)**2)
Zpp_ = -(fS.diff(r) / fS) * Zp_ + (s**2 + Vz) * Zf / fS**2
vac = {A: fS, B: 1 / fS, F2: 0, Sy('fs'): 0, LL: 2 * lm + 2}
def vacuum_residual(c3M):
    k1 = (lm * (lm + 1) * r**2 + c3M * lm * M_ * r + 6 * M_**2) / (r**2 * (lm * r + 3 * M_))
    h1 = (lm * r**2 - 3 * lm * M_ * r - 3 * M_**2) / ((r - 2 * M_) * (lm * r + 3 * M_))
    Kv = k1 * Zf + fS * Zp_
    H1v = s * (h1 * Zf + r * Zp_)
    c = [sp.sympify(cvec[i]).subs(vac) for i in range(3)]
    H0v = sp.cancel(-(c[1] * H1v + c[2] * Kv) / c[0])
    Yv = sp.Matrix([H0v, H1v, Kv])
    Tv = sp.Matrix(3, 3, lambda i, j: sp.sympify(Tm[i, j]).subs(vac))
    res = (Yv.diff(r) - Tv * Yv).subs(Zpp_ * 0 + Zf.diff(r, 2), Zpp_)
    res = res.applyfunc(lambda z: sp.cancel(sp.together(z.subs(Zf.diff(r, 2), Zpp_))))
    return res
res0 = vacuum_residual(2 if MUT == 'moncrief' else 3)
OK['c6 vacuum Zerilli under the Moncrief map: residual = 0'] = all(sp.simplify(z) == 0 for z in res0)
print("(c6) vacuum Zerilli, Moncrief map (mutate = %s): residual of y' - T y is zero:" % MUT, [sp.simplify(z) == 0 for z in res0])
res1 = vacuum_residual(2)
num = {r: 7.3, M_: 1.1, lm: 2.0, s: 0.3 + 0.2j, Zf: 1.0 + 0.5j, Zp_: -0.2 + 0.1j}
print("(c6) mutated map (3 lam M r -> 2 lam M r): |residual| =",
      [abs(complex(sp.N(z.subs(num)))) for z in res1])
tick("vacuum check done")

# ---- generate numeric code ----------------------------------------------------------------------------
syms = [r, A, B, u, F2, s, w, Q, LL, LAM, MU]
exprs = [Tm[i, j].subs(Fr, sp.sqrt(F2)) for i in range(7) for j in range(7)] + [e_.subs(Fr, sp.sqrt(F2)) for e_ in cvec]
repl, red = sp.cse(exprs, optimizations='basic')
pr_ = NumPyPrinter()
lines = ['"""Generated by indep_polar501_reduce.py from indep_polar501_derive.py; do not edit."""',
         'import numpy as np', 'from numpy import sqrt', '',
         'def coef(r, A, B, u, F2, s, w, Q, LL, LAM, MU):',
         '    """Return (T, c): y\' = T y, constraint C = c . y; arrays broadcast over the leading r shape."""',
         '    A_0, B_0, omega, Lambda, mu = A, B, w, LAM, MU']
for sym, ex in repl:
    lines.append(f'    {sym} = {pr_.doprint(ex)}')
lines.append('    sh = np.broadcast(r, A, B, u, F2).shape')
lines.append('    out = []')
for ex in red:
    lines.append(f'    out.append(np.broadcast_to({pr_.doprint(ex)}, sh) + 0j)')
lines.append('    T = np.stack(out[:49], axis=-1).reshape(sh + (7, 7))')
lines.append('    c = np.stack(out[49:], axis=-1)')
lines.append('    return T, c')
if MUT is None:
    open('indep_polar501_coef.py', 'w').write('\n'.join(lines).replace('numpy.', 'np.') + '\n')
    tick("wrote indep_polar501_coef.py (%d cse lines)" % len(repl))
for k, v in OK.items():
    print(('PASS ' if v else 'FAIL ') + k)
print('reduce checks:', 'PASS' if all(OK.values()) else 'FAIL', ' mutate =', MUT)
sys.exit(0 if all(OK.values()) else 1)
