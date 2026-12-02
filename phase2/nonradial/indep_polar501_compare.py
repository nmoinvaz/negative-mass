"""
#501: compares the separated l >= 2 polar equations of indep_polar501_derive.py (own, x = cos theta, scalar pair p, q)
with those of derive_nonradial.py (polar_eqs.pkl: theta, scalar F + iG) at random numeric states.

Both pickles hold the equations before any first-order reduction, with the background derivatives replaced through the
background equations.  The maps used here:  p = F + i G,  q = F - i G,  Y' is d/dtheta (theirs) or d/dx (own, same
coefficient), H2 = H0, exp(nu0) = A, exp(lam0) = B, phi0 = f.

Pairs compared (own, theirs):  tt, tr, rr, tx/tth, rx/rth, KGp,KGq -> KGR, KGI, trace/ang_tr.
For each pair the ratio at the first state defines c; the check is  |own - c theirs| / (|own| + |c theirs|) <= BAR
at six more states, and c must be one of {+-1, +-1/2, +-2}.

Run:  python indep_polar501_compare.py eqs.pkl polar_eqs.pkl [--mutate=qsign|gsign]
  qsign   own equations with Q -> -Q        gsign  map p = F - i G, q = F + i G (sign of G swapped)
Exit status 1 when a check fails.
"""
import sys, pickle
import numpy as np
import sympy as sp

BAR = 1e-10
mut = None
args = []
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        mut = a.split('=', 1)[1]
    else:
        args.append(a)
own = pickle.load(open(args[0], 'rb'))['eqs']
theirs = pickle.load(open(args[1], 'rb'))['E']

r = sp.Symbol('r')
Ys, Yps = sp.symbols('Ys Yps')
Sy = sp.Symbol
rf = lambda n: sp.Function(n)(r)


def jets(z, names):
    """Replace derivatives and values of the functions of r by symbols name_k (matched by name, so the symbol
    and function assumptions of the two pickles need not agree)."""
    rep = {}
    for d in z.atoms(sp.Derivative):
        if d.expr.func.__name__ in names:
            rep[d] = Sy(f'{d.expr.func.__name__}_{d.derivative_count}')
    for f in z.atoms(sp.core.function.AppliedUndef):
        if f.func.__name__ in names:
            rep[f] = Sy(f'{f.func.__name__}_0')
    return z.xreplace(rep)


# ---- own -----------------------------------------------------------------------------------------------
onames = ['A', 'B', 'f', 'H0', 'H1', 'H2', 'K', 'p', 'q']
H0 = [Sy(f'H0_{k}') for k in range(3)]
own_e = {}
for k, v in own.items():
    z = jets(sp.expand(v), onames)
    z = z.subs({Sy(f'H2_{k_}'): Sy(f'H0_{k_}') for k_ in range(3)})
    own_e[k] = z


def part(z, which):
    z = sp.expand(z)
    return z.coeff(Ys) if which == 'Y' else z.coeff(Yps)


S = {n: sp.Symbol(n) for n in ('s', 'Q', 'LL', 'omega', 'Lambda', 'mu')}
Fk = [Sy(f'F_{k}') for k in range(3)]; Gk = [Sy(f'G_{k}') for k in range(3)]
pq = {}
for k in range(3):
    sg = -1 if mut == 'gsign' else 1
    pq[Sy(f'p_{k}')] = Fk[k] + sg * sp.I * Gk[k]
    pq[Sy(f'q_{k}')] = Fk[k] - sg * sp.I * Gk[k]
Qm = {S['Q']: -S['Q']} if mut == 'qsign' else {}

# own separated equations in F, G
own_sep = {k: part(own_e[k], 'Y') for k in ('tt', 'tr', 'rr', 'KGp', 'KGq')}
own_sep['tx'] = part(own_e['tx'], 'Yps')
own_sep['rx'] = part(own_e['rx'], 'Yps')
Ssum = sp.expand(sp.cancel(sp.together((1 - Sy('x')**2) * own_e['xx'] + own_e['pp'] / (1 - Sy('x')**2))))
own_sep['trace'] = sp.expand(Ssum.coeff(Ys) / 2)
own_FG = {k: sp.expand(v.subs(pq).subs(Qm)) for k, v in own_sep.items()}
own_FG['KGR'] = sp.expand((own_FG['KGp'] + own_FG['KGq']) / 2)
own_FG['KGI'] = sp.expand((own_FG['KGp'] - own_FG['KGq']) / (2 * sp.I))

# ---- theirs ----------------------------------------------------------------------------------------------
tn = ['H0', 'H1', 'K', 'F', 'G', 'nu0', 'lam0', 'phi0']
th = {k: jets(sp.expand(v), tn) for k, v in theirs.items() if v != 0}
nu0, lam0 = Sy('nu0_0'), Sy('lam0_0')
th = {k: v.subs({sp.exp(nu0): Sy('A_0'), sp.exp(lam0): Sy('B_0')}) for k, v in th.items()}

pairs = [('tt', 'tt'), ('tr', 'tr'), ('rr', 'rr'), ('tx', 'tth'), ('rx', 'rth'), ('KGR', 'KGR'), ('KGI', 'KGI'),
         ('trace', 'ang_tr')]
rng = np.random.default_rng(11)


def byname(expr):
    return {s_.name: s_ for s_ in expr.free_symbols}


def evaluate(expr, state):
    sy = byname(expr)
    vals = {}
    for n, s_ in sy.items():
        if n in state:
            vals[s_] = state[n]
        elif n == 'nu0_0':
            vals[s_] = np.log(state['A_0'])
        elif n == 'lam0_0':
            vals[s_] = np.log(state['B_0'])
        elif n == 'phi0_0':
            vals[s_] = state['f_0']
        elif n == 'phi0_1':
            vals[s_] = state['f_1']
        elif n == 'epsilon':
            vals[s_] = state['Q'] / (8 * np.pi)
        elif n == 'x':
            vals[s_] = 0.37
        elif n == 'w':
            vals[s_] = state['omega']
        elif n == 'LAM':
            vals[s_] = state['Lambda']
        elif n == 'MU':
            vals[s_] = state['mu']
        else:
            raise KeyError(n)
    return complex(expr.xreplace({k: sp.Float(v.real) + sp.I * sp.Float(v.imag) if isinstance(v, complex) else sp.Float(v)
                                  for k, v in vals.items()}).evalf(30))


def state():
    st = {'r': rng.uniform(0.7, 3.0), 'A_0': rng.uniform(0.3, 1.0), 'B_0': rng.uniform(1.0, 2.0),
          'f_0': rng.uniform(0.1, 0.5), 'f_1': rng.uniform(-0.5, 0.5), 'omega': rng.uniform(0.3, 0.9),
          's': complex(rng.normal(), rng.normal()), 'Q': 8 * np.pi * rng.choice([-1.0, 1.0]), 'LL': 6.0,
          'Lambda': rng.uniform(0, 5.0), 'mu': rng.uniform(0, 5.0)}
    for n in ('H0', 'H1', 'K', 'F', 'G'):
        for k in range(3):
            st[f'{n}_{k}'] = complex(rng.normal(), rng.normal())
    return st


states = [state() for _ in range(7)]
ok = True
for (mn, tn_) in pairs:
    a = [evaluate(own_FG[mn], st) for st in states]
    b = [evaluate(th[tn_], st) for st in states]
    c = a[0] / b[0]
    worst = max(abs(a[i] - c * b[i]) / (abs(a[i]) + abs(c * b[i])) for i in range(1, 7))
    nice = any(abs(c - v) < 1e-9 for v in (1, -1, 0.5, -0.5, 2, -2))
    good = worst <= BAR and nice
    ok &= good
    print(f"  {mn:6s} vs {tn_:6s}: c = {c.real:+.12f}{c.imag:+.1e}j  max rel diff = {worst:.2e}  {'ok' if good else 'FAIL'}")
print("comparison:", "PASS" if ok else "FAIL", " mutate =", mut)
sys.exit(0 if ok else 1)
