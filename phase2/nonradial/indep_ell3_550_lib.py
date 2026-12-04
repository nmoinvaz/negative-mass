"""
#550 common setup for #6's solver on the third background: a drop-in for indep_ell3_549_lib (same names: C03, C04, RAW, setup,
problem), so that #549's vcell, eval and noise scripts run unchanged through indep_ell3_550_run.py.

I550_BG=snap  (default) the star #549 used: nothing is replaced, so the run reproduces #549's.
I550_BG=new            compact_polar.make_star returns a duck-typed star over the binary128 collocation file of
                       indep_ell3_550_bg.py (R = 80, and 100 for #6's `R x1.25` variant). #6's integrator, determinant, variants and
                       secant are untouched; only the star object differs.
I550_BGDIR             directory of new80.npz and new100.npz (default: data/bg of this task's raw folder)

The star object is the one of indep_bg541_ref6.FileStar with eps = -1: bg(r) = (alpha, a, phi, u) = (exp(nu/2),
1/sqrt(1 - 2 m / r), exp(psi), u), the formulas of background.Star.bg, read through the cubic Hermite spline of the stored nodes.
"""
import json, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_549_lib as L549
import indep_polar501_bg as bgm

C03, C04, RAW = L549.C03, L549.C04, L549.RAW
BGDIR = os.environ.get('I550_BGDIR', os.path.join(RAW, 'I550-rpi5', 'data', 'bg'))
FILES = {1.0: 'new80.npz', 1.25: 'new100.npz'}


class FileStar:
    """duck-typed background.Star over a stored profile: .w .eps .r0 .R .M and .bg(r); eps = -1 (phantom)"""
    def __init__(self, path):
        self.bgf = bgm.OwnBG.load(path)
        self.w, self.eps = float(self.bgf.par['w']), -1
        self.r0, self.R = float(self.bgf.x[0]), float(self.bgf.x[-1])
        self.M = float(self.bgf.par['Mext'])
        self.path = path

    def bg(self, r):
        r = np.atleast_1d(r)
        psi, u, m, nu = self.bgf.spl(r).T
        return np.exp(nu / 2), 1.0 / np.sqrt(1.0 - 2 * m / r), np.exp(psi), u


def make_star_new(spec, tol=1e-8, rfac=1.0):
    if spec != 'a1.3000' or rfac not in FILES:
        raise ValueError(f'no #550 star for {(spec, tol, rfac)}')
    return FileStar(os.path.join(BGDIR, FILES[rfac])), 1.3


def setup():
    """the setup of #549 (sha-checked star copy, env), then, for I550_BG=new, make_star replaced"""
    CP, T, Z = L549.setup()
    which = os.environ.get('I550_BG', 'snap')
    if which == 'new':
        CP.make_star = make_star_new
    elif which != 'snap':
        sys.exit(f'I550_BG must be snap or new, not {which}')
    return CP, T, Z


def problem(rtol, variant='v:base', l=3):
    CP, T, Z = setup()
    CP.RTOL = rtol
    kw = dict(T.VAR_LIST)[variant]
    return T.new_problem(L549.SPEC, l, **kw)[:2]
