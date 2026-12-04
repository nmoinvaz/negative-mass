"""
#549 common setup: #6's alpha_0 = 1.30, l = 3 problem (polar_solver.PolarProblem on compact_polar.make_star), the star read from
this task's raw folder (a copy of I6-mac/stars/snap/star_a1.3000.npz, sha256 checked on every start). Not independent of #6 by
design. Nothing in #6's or #548's scripts is edited; the cell's integrator tolerance is set by assigning compact_polar.RTOL
before a problem is built, which is how compact_polar_track502.new_problem takes its default.

D(s) is #6's determinant at the star with the variant (a key of compact_polar_track502.VAR_LIST, default `v:base`) and the
integrator tolerance `rtol`.
"""
import hashlib, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.expanduser('~/Source/negative-mass-raw')
NEEDLE = os.path.join(RAW, 'I549-rpi5', 'needle')
SRC = os.path.join(RAW, 'I6-mac', 'stars', 'snap', 'star_a1.3000.npz')
SPEC = 'a1.3000'

# #548's needle root of c03 (needle/out/c03.json, rec.s), the start of every variant run, 16 digits
C03 = complex(3.053868421787564e-08, 0.3877696008367554)
# #501's mean of the cluster (I547-rpi5/data/clusters.json) of c04, written with 13 digits as #548 did
C04 = complex(2.424469434673e-09, 5.126371315003e-01)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def setup():
    """check the star copy, point #6's modules at it and return (CP, T, Z); safe to call twice"""
    mine = os.path.join(NEEDLE, 'stars', 'snap', 'star_a1.3000.npz')
    if not os.path.exists(mine) or sha(mine) != sha(SRC):
        sys.exit(f'{mine} is missing or differs from {SRC}')
    os.environ['R512'] = NEEDLE
    os.environ['CP_SNAP'] = os.path.join(NEEDLE, 'stars', 'snap')
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    try:
        import compact_polar as CP
        import compact_polar_track502 as T
        import compact_polar_zero366 as Z
    finally:
        sys.argv = argv
    return CP, T, Z


def problem(rtol, variant='v:base', l=3):
    """(P, st): the problem of one variant of T.VAR_LIST at integrator tolerance rtol for every variant that does not set its own"""
    CP, T, Z = setup()
    CP.RTOL = rtol
    kw = dict(T.VAR_LIST)[variant]
    return T.new_problem(SPEC, l, **kw)[:2]
