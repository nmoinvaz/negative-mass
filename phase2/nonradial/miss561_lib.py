"""
Declarations shared by the scripts of #561 (README of negative-mass-raw I561-rpi5): the star files of task 3, their hashes, the
bars of the star-identity check and of the eta-shift mutation. #560's library is imported unchanged.
"""
import hashlib
import os

import ell2cand560_lib as L

RAW = os.path.expanduser(os.environ.get('I561_RAW', '~/Source/negative-mass-raw/I561-rpi5'))
RAWROOT = os.path.dirname(RAW)

# star tag -> {alpha label: (path, sha256)}. snap: the stored solve_bvp snapshots #560 used. own: #529's solver, Richardson-extrapolated
# onto the snapshot radii (#533's own110 / own130). col: #541's collocation in the form #550 built it (new80 at 1.30, built here at 1.10).
STARS = {
    'snap': {'1.30': (L.SNAP['1.30'], L.SHA['1.30']), '1.10': (L.SNAP['1.10'], L.SHA['1.10'])},
    'own': {'1.30': (os.path.join(RAWROOT, 'I533-rpi5/data/real/own130.npz'), '2199e58303d4c85d640c146f1b96bb20371a9d1e570c8d732c603b1434419457'),
            '1.10': (os.path.join(RAWROOT, 'I533-rpi5/data/real/own110.npz'), 'f915e3f4d961a0ebdae59e82ffb90a6c05d16a8b504a079598100bf388b9a6d1')},
    'col': {'1.30': (os.path.join(RAWROOT, 'I550-rpi5/data/bg/new80.npz'), 'a2b25a6ff595b755284b42245fd7d416ea83983caca81310a2b8f1e1c1634873'),
            '1.10': (os.path.join(RAW, 'stars/col110_R80.npz'), None)},
}
NEW = ('own', 'col')

B_DW, B_DM = 1e-8, 1e-7          # star identity: |omega - omega_snap|, |M - M_snap| (the snapshot's tolerance is 1e-8 in the solve_bvp sense)
B_DW_REF, B_DM_REF = 1e-9, 1e-8  # the built 1.10 collocation star against #529's own 1.10 star
DELTA = 1e-9                     # the eta-shift mutation
ETA_SHIFT_BAR = 0.02             # recovered eta' against eta + DELTA


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def star_path(tag, alpha):
    p, h = STARS[tag][alpha]
    if h is not None and sha256(p) != h:
        raise SystemExit(f'star {tag} {alpha}: sha256 of {p} does not match the record')
    return p


def ident(path):
    """(omega, M, R) of a background file through #501's loader"""
    import indep_polar501_bg as bgm
    P = bgm.SnapBG(path).par
    return float(P['w']), float(P['Mext']), float(P['R'])
