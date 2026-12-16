"""Shared declarations of #558 (README of negative-mass-raw I558-rpi5): the four stars, the neighbors, the paths, the registration of
the stars as modes of #556's and #557's code, the prediction gate.  Importing this module sets the environment that #6, #551, #552, #554,
#556 and #557 read at import (their raw folder is this task's), so it must be the first project import of every gzero558 script.
"""
import hashlib
import json
import math
import os
import sys

RAW = os.path.expanduser(os.environ.get('R558', '~/Source/negative-mass-raw/I558-rpi5'))
for _v in ('R527', 'R520', 'R517', 'R518', 'R552', 'R512', 'R505', 'I556_RAW'):
    os.environ[_v] = RAW
os.environ['CP_SNAP'] = os.path.join(RAW, 'stars558', 'snap')
os.environ.pop('RAW', None)
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

SNAPDIR = os.environ['CP_SNAP']
RUNS = os.path.join(RAW, 'runs')
RUNS554 = os.path.join(RAW, 'runs554')
STARS = {'G0': 1.18088, 'U0': 1.0771, 'U1': 1.0781, 'U2': 1.0719}
FAM = {'G0': 'c03', 'U0': 'up', 'U1': 'up', 'U2': 'up'}
NEIGH = {'c03': (1.1750, 1.1781, 1.1812, 1.1875), 'up': (1.0688, 1.0750, 1.0875)}
# the order of the D history of each star (the last is the nearest; #518's predict reads the last three)
HIST_ORDER = {'G0': (1.1750, 1.1875, 1.1781, 1.1812), 'U0': (1.0688, 1.0875, 1.0750)}
BAR_LAST = 1e-10
D_FLOOR = 1e-13                     # Re s below this sits at #6's D noise floor (#556 D_FLOOR)
S0_BAR = 1e-5                       # |w - w_L|, |M - M_L| / M of the star against the cubic through the four nearest snapshot stars
S0B_BAR = 1e-8                      # snapshot (tolerance 1e-8) against the re-solve at 1e-10
PBAR_ROOT = lambda eta: 20.0 * abs(eta) + 2e-8     # S pole against a D root of the same star
PBAR_INTERP = 1e-5                  # S pole against an interpolated start (no D root)
K_BARS = {30.0: 1e-5, 34.0: 1e-7}   # K558: max |S(r_far) - S(110)| at r_m = 20
K_SIGS = (0.15, 0.30, 0.42)
K2_BARS = {28.0: 1e-4, 30.0: 1e-5, 34.0: 1e-7}                # amendment A1 of the README: sigma_0 - K2_SHIFT, three bars
K2_SHIFT = 0.02
PR_FACTOR = 3.0
GOLDEN_BAR = 0.05
H2_FRAC = 1.0 / 3.0


def tag(a):
    return f'{a:.4f}' if abs(a * 1e4 - round(a * 1e4)) < 1e-6 else f'{a:.5f}'


def snap_path(a, snapdir=None):
    return os.path.join(snapdir or SNAPDIR, f'star_a{tag(a)}.npz')


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def cx(v):
    return complex(v[0], v[1])


def lagrange(pts, x):
    val = 0.0
    for i, (xi, yi) in enumerate(pts):
        w = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (x - xj) / (xi - xj)
        val += yi * w
    return val


def hist_record(a):
    return os.path.join(RAW, 'hist', f'star_{a:.4f}.json')


def d_record(key, mutate=None):
    """the record of this task's D chain for the star, or None"""
    p = os.path.join(RUNS, f'star_{tag(STARS[key])}.json')
    return json.load(open(p)) if os.path.exists(p) else None


def d_root(key):
    """(Re s, Im s) of the star's accepted D root (R1 holds), or None"""
    r = d_record(key)
    if r and r['root']['status'] == 'converged' and r['root']['last'] <= BAR_LAST:
        return tuple(r['root']['s'])
    return None


def im_interp(key):
    """Im s of the star from the neighbors' D roots (cubic or quadratic Lagrange through the nearest)"""
    fam, a = FAM[key], STARS[key]
    pts = []
    for b in NEIGH[fam]:
        r = json.load(open(hist_record(b)))
        pts.append((b, r['root']['s'][1]))
    pts = sorted(pts, key=lambda p: abs(p[0] - a))[:4]
    return lagrange(pts, a)


def start_sigma(key):
    """(sigma start of the S code, kind): the D root's Im s of this star when R1 holds, else the interpolation"""
    r = d_root(key)
    return (r[1], 'root') if r else (im_interp(key), 'interp')


def reg_gate(mutate=None):
    """REG: runs/PRED.json and runs/PRED.sha exist and match, else exit 3"""
    path = os.path.join(RUNS, 'PRED.json') if mutate != 'reg_missing' else '/nonexistent/PRED.json'
    try:
        sha = sha256(path)
        want = open(os.path.join(RUNS, 'PRED.sha')).read().split()[0]
    except FileNotFoundError as e:
        print(f'REG: {e.filename} missing; the measurement does not start', flush=True)
        sys.exit(3)
    if sha != want:
        print(f'REG: sha256 of PRED.json {sha} differs from PRED.sha {want}', flush=True)
        sys.exit(3)
    return sha


def args(argv=None):
    a = {}
    for x in (sys.argv[1:] if argv is None else argv):
        if not x.startswith('--'):
            raise SystemExit(f'argument {x!r} must be --key=value')
        k, _, v = x[2:].partition('=')
        a[k] = v if _ else '1'
    return a


def register_modes(only=None, sigma=None):
    """the four stars as modes of #556's lib (its plant and cand read E.MODE, E.SNAP, E.R_EDGE) and of #557's energy code"""
    import ellscale556_lib as E
    import realaxis554_star as rs
    mine, snap, redge = {}, {}, {}
    for key, a in STARS.items():
        if only and key not in only:
            continue
        sg, kind = start_sigma(key) if sigma is None else (sigma, 'given')
        label = tag(a)
        snap[label] = snap_path(a)
        redge[label] = rs.Star(snap[label], ell=3).r_edge
        mine[key] = dict(id=key, star=label, ell=3, sigma=sg, known=None, origin=f'#558 {key}, start {kind}', kind=kind)
    E.MODE, E.SNAP, E.R_EDGE, E.PRED_ELLS = mine, snap, redge, (3,)
    E.setenv = lambda star: None
    E.RAW = RAW
    return E


def dump(path, obj):
    json.dump(obj, open(path, 'w'), indent=1, default=float)
