"""
Shared declarations of the l-scaling task (README of negative-mass-raw I556-rpi5): the 21 modes, the series rule, the law
forms and the bars. Sets no state on import; #560's loader helpers (star copies, sha check, argument parser) are reused.
"""
import json
import math
import os

import numpy as np

import ell2cand560_lib as L0

RAW = os.path.expanduser(os.environ.get('I556_RAW', '~/Source/negative-mass-raw/I556-rpi5'))
SNAP, SHA, setenv, args, dump, cx = L0.SNAP, L0.SHA, L0.setenv, L0.args, L0.dump, L0.cx

LADDER = L0.LADDER                 # #554 width guesses 1e-6, 1e-9, 1e-12
ETA_AGREE = 0.01                   # ladder members agree to this
EPS_BAR = 0.01                     # plant: relative error of eta
SIGOFF = 3e-8                      # plant: guess offset from the planted pole
R_EDGE = {'1.30': 31.472828846548175, '1.10': 14.868467116779195}   # Star.r_edge, checked by the real driver

# registered modes of #555 (count555_output.txt) and the known l = 2, 3 zeros of #502/#512/#544-#552/#560 that #555 missed or listed.
# id, star, ell, sigma start, known Re s (None: not a known zero), origin
MODES = (
    ('130l2n1', '1.30', 2, 0.01906807, 9.9268e-05, 'known s1 (#502, #512)'),
    ('130l2n2', '1.30', 2, 0.215468028, 6.8925e-07, '#555 sigma_T, known s2'),
    ('130l2n3', '1.30', 2, 0.339739575, 2.1599e-08, '#555 sigma_T, #560 L2a'),
    ('130l2n4', '1.30', 2, 0.461890451, 2.2433e-11, '#555 sigma_T, #560 L2b'),
    ('130l3n1', '1.30', 3, 0.039690063, 4.1804e-05, '#555 sigma_T, known c01'),
    ('130l3n2', '1.30', 3, 0.258710946, 1.3609e-06, '#555 sigma_T, known c02'),
    ('130l3n3', '1.30', 3, 0.387769604, 3.0539e-08, '#555 sigma_T, known c03'),
    ('130l3n4', '1.30', 3, 0.512637131, 2.4245e-09, '#555 sigma_T, known c04'),
    ('130l4n1', '1.30', 4, 0.062230798, None, '#555 sigma_T'),
    ('130l4n2', '1.30', 4, 0.301017932, None, '#555 sigma_T'),
    ('130l4n3', '1.30', 4, 0.434445427, None, '#555 sigma_T'),
    ('130l4n4', '1.30', 4, 0.561922638, None, '#555 sigma_T'),
    ('130l5n1', '1.30', 5, 0.086187556, None, '#555 sigma_T'),
    ('130l5n2', '1.30', 5, 0.342617047, None, '#555 sigma_T'),
    ('130l5n3', '1.30', 5, 0.480059837, None, '#555 sigma_T'),
    ('110l2n1', '1.10', 2, 0.05283095, 1.4415e-04, 'known s1 (#502)'),
    ('110l2n2', '1.10', 2, 0.355080223, 3.1688e-07, '#555 sigma_T, #560 L2c'),
    ('110l2n3', '1.10', 2, 0.563323264, 2.1304e-08, '#555 sigma_T, #560 L2d'),
    ('110l3n1', '1.10', 3, 0.432371925, 2.7129e-07, '#555 sigma_T, known upper (#552)'),
    ('110l4n1', '1.10', 4, 0.507233168, None, '#555 sigma_T'),
    ('110l5n1', '1.10', 5, 0.199837937, None, '#555 sigma_T'),
)
MODE = {m[0]: dict(id=m[0], star=m[1], ell=m[2], sigma=m[3], known=m[4], origin=m[5]) for m in MODES}
# stored l = 3 zeros of #548 (realaxis554_summary.STORED c01, c02): the reference of DC3, not #555's sigma_T
ZERO_L3 = {'130l3n1': (4.180437873229e-05, 0.03969344326172001), '130l3n2': (1.360887385538182e-06, 0.2587111369168)}
PRED_ELLS = (4, 5)                # not analyzed before the prediction is registered
DSIG = 0.10                       # chain rule: largest sigma step between consecutive l
MIN_PTS = 3                       # series length bar

# bars (README section "Bars")
B_SERIES = math.log(3.0)          # one constant per series: every residual within a factor 3
B_POOL = math.log(10.0)           # one constant per star: every residual within a factor 10
B_PRED = math.log(3.0)            # prediction: observed within a factor 3
B_REFF = 0.10                     # planted R_eff recovered to 10 %
B_PLANT_C = 0.15                  # planted constant recovered to 15 % (noise 5 %)
B_PLANT_PRED = math.log(1.5)
PLANT_NOISE = 0.05
FLOOR = 1e-15                     # eta below this is predicted unresolved in float64
ETA_FLOOR = 1e-11                # S-code floor (README A3): a l = 4, 5 mode whose recorded |eta| is below it is 'below floor, class undetermined'
D_FLOOR = 1e-13                   # Re s below this sits at #6's D noise floor (position scale 1.1e-14 to 1.5e-14 at l = 2)


def modes_of(ells=None, star=None):
    return [m for m in MODE.values() if (ells is None or m['ell'] in ells) and (star is None or m['star'] == star)]


def dfact(n):
    return float(np.prod(np.arange(n, 0, -2, dtype=float)))


# ---- laws: ln eta = c + f(l, sigma, R)
def f1(ell, sig, R, mut=None):
    e = ell + 1 if mut == 'exp' else 2 * ell + 2        # the mutation is a rate proportional to g, not g^2
    return e * math.log(sig * R) * (-1 if mut == 'sign' else 1)


def f2(ell, sig, R, mut=None):
    return f1(ell, sig, R, mut) - 2.0 * math.log(dfact(2 * ell + 1))


def series_of(modes):
    """Chains of the README: start at each l = 2 mode in sigma order, step to the unused mode of the next l nearest in sigma
    while the step is at most DSIG; a chain of fewer than MIN_PTS modes is dropped. Returns {name: [mode ids]}."""
    out = {}
    for star in ('1.30', '1.10'):
        used = set()
        pool = [m for m in modes if m['star'] == star]
        for k, s in enumerate(sorted([m for m in pool if m['ell'] == 2], key=lambda m: m['sigma'])):
            chain = [s]
            for ell in (3, 4, 5):
                cand = [m for m in pool if m['ell'] == ell and m['id'] not in used]
                if not cand:
                    break
                n = min(cand, key=lambda m: abs(m['sigma'] - chain[-1]['sigma']))
                if abs(n['sigma'] - chain[-1]['sigma']) > DSIG:
                    break
                chain.append(n)
            if len(chain) >= MIN_PTS:
                used.update(m['id'] for m in chain)
                out[f"{star}-C{len(out_star(out, star)) + 1}"] = [m['id'] for m in chain]
    return out


def out_star(out, star):
    return [k for k in out if k.startswith(star + '-')]


# ---- fits on one series: pts = [(ell, sigma, eta)]
def _ols(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    xb, yb = x.mean(), y.mean()
    sxx = float(np.sum((x - xb) ** 2))
    b = float(np.sum((x - xb) * (y - yb)) / sxx)
    a = float(yb - b * xb)
    res = y - (a + b * x)
    se = float(np.sqrt(np.sum(res ** 2) / (len(x) - 2) / sxx)) if len(x) > 2 else float('nan')
    return a, b, se, res


def fit_series(pts, R, mut=None):
    """F1 and F2 with one constant, FR (free R: ln eta - (2l+2) ln sigma = c + (2l+2) ln R_eff), FS (ln eta = a + b l)."""
    ell = np.array([p[0] for p in pts], float)
    sig = np.array([p[1] for p in pts], float)
    y = np.log(np.array([p[2] for p in pts], float))
    out = {}
    for name, fn in (('F1', f1), ('F2', f2)):
        f = np.array([fn(int(e), s, R, mut) for e, s in zip(ell, sig)])
        c = float(np.mean(y - f))
        out[name] = dict(c=c, resid=(y - f - c).tolist(), max_resid=float(np.max(np.abs(y - f - c))))
    x = 2 * ell + 2
    yy = y - x * np.log(sig)
    a, b, se, res = _ols(x, yy)
    out['FR'] = dict(c=a, R_eff=float(math.exp(b)), resid=res.tolist(), max_resid=float(np.max(np.abs(res))))
    a, b, se, res = _ols(ell, y)
    out['FS'] = dict(a=a, b=b, se=se, resid=res.tolist(), max_resid=float(np.max(np.abs(res))))
    return out


def predict(pts23, ell, sig, R, mut=None):
    """ln eta at (ell, sig) from the l = 2, 3 points of a series, for F1, F2, FR, FS"""
    f = fit_series(pts23, R, mut)
    return dict(F1=f['F1']['c'] + f1(ell, sig, R, mut), F2=f['F2']['c'] + f2(ell, sig, R, mut),
                FR=f['FR']['c'] + (2 * ell + 2) * (math.log(sig) + math.log(f['FR']['R_eff'])),
                FS=f['FS']['a'] + f['FS']['b'] * ell)


def pooled(pts_all, R, name='F1', mut=None):
    """one constant for every point of a star: pts_all = [(ell, sigma, eta)]"""
    fn = f1 if name == 'F1' else f2
    y = np.log(np.array([p[2] for p in pts_all], float))
    f = np.array([fn(int(p[0]), p[1], R, mut) for p in pts_all])
    c = float(np.mean(y - f))
    return dict(c=c, resid=(y - f - c).tolist(), max_resid=float(np.max(np.abs(y - f - c))))


def below_floor(d):
    """(below, bound) for the R1 json of a l = 4, 5 mode: the recorded (middle ladder member) |eta| is under ETA_FLOOR. The bound
    is the largest |eta| among the ladder members that fitted. A ladder with no fitted middle member is not below floor."""
    mid = [m for m in d['ladder'] if m['guess'] == LADDER[1] and 'error' not in m]
    ok = [abs(m['eta']) for m in d['ladder'] if 'error' not in m]
    if not mid or not ok:
        return False, None
    return bool(abs(mid[0]['eta']) < ETA_FLOOR), float(max(ok))


def load_json(path):
    return json.load(open(path))
