"""The S and E side of #559 (README of negative-mass-raw I559-rpi5, Part B): #558's gzero558 scripts pointed at the stars of the c03 and
c04 chains.  Importing this module sets what gzero558_lib reads, so it must be the first project import of every chain559 script.

  keys     runs/keys_<fam>.json (chain559.py keys): one entry per accepted star, key <fam>_<alpha>
  D root   the accepted root of the chain at the star (the secant's R1 holds at every accepted star)
  paths    snapshots in stars559/snap; C559_RUNS and C559_RUNS554 move the output folders (development runs)
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R559 = os.path.expanduser(os.environ.get('R559', '~/Source/negative-mass-raw/I559-rpi5'))
os.environ['R558'] = R559                                   # gzero558_lib sets every other raw variable from it

import gzero558_lib as G                                    # noqa: E402

SNAP = os.path.join(R559, 'stars559', 'snap')
os.environ['CP_SNAP'] = SNAP
G.SNAPDIR = SNAP
G.RUNS = os.environ.get('C559_RUNS', os.path.join(R559, 'runs'))
G.RUNS554 = os.environ.get('C559_RUNS554', os.path.join(R559, 'runs554'))


def load_keys():
    keys = {}
    for f in sorted(glob.glob(os.path.join(os.path.join(R559, 'runs'), 'keys_*.json'))):
        keys.update(json.load(open(f)))
    if os.environ.get('C559_KEYS'):                         # development keys (stored roots of the anchors), never in runs/
        keys.update(json.load(open(os.environ['C559_KEYS'])))
    return keys


KEYS = load_keys()
G.STARS.clear()
G.FAM.clear()
for _k, _v in KEYS.items():
    G.STARS[_k] = _v['alpha']
    G.FAM[_k] = _v['fam']


def d_record(key, mutate=None):
    p = os.path.join(os.path.join(R559, 'runs'), f'star_{G.FAM[key]}_{G.STARS[key]:.4f}.json')
    return json.load(open(p)) if os.path.exists(p) else None


def d_root(key):
    return tuple(KEYS[key]['s'])


def im_interp(key):
    raise SystemExit(f'{key}: no D root in runs/keys_*.json')


G.d_record, G.d_root, G.im_interp = d_record, d_root, im_interp
G.reg_gate = lambda mutate=None: None
_register_modes = G.register_modes


def register_modes(only=None, sigma=None):
    """no prediction is registered for these stars (H is reported without a bar), so #556's gate on PRED.json has nothing to guard"""
    E = _register_modes(only, sigma)
    E.PRED_ELLS = ()
    return E


G.register_modes = register_modes
