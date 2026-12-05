"""
Shared declarations of the l = 2 candidate search (README of negative-mass-raw I560-rpi5): the four candidates, the start
rule, the box, the P bar and the star paths. Sets no state on import; `setenv` points #6's and #501's loaders at the star copies.
"""
import json
import os
import sys

RAW = os.path.expanduser(os.environ.get('I560_RAW', '~/Source/negative-mass-raw/I560-rpi5'))
SNAPDIR = os.path.join(RAW, 'needle', 'stars', 'snap')

# id: (star label, spec for #6, sigma_T from #555's count555_output.txt, plant width)
CANDS = {
    'L2a': ('1.30', 'a1.3000', 0.339739575, 2e-8),
    'L2b': ('1.30', 'a1.3000', 0.461890451, 2e-11),
    'L2c': ('1.10', 'a1.1000', 0.355080223, 3e-7),
    'L2d': ('1.10', 'a1.1000', 0.563323264, 2e-8),
}
SNAP = {'1.30': os.path.join(SNAPDIR, 'star_a1.3000.npz'), '1.10': os.path.join(SNAPDIR, 'star_a1.1000.npz')}
SHA = {'1.30': '1d83afda0923fbc5efe9114abde8ffa848fb426073a4de8836a1677229dbba7d',
       '1.10': 'f0fe53fca4aa494cff427037c7574ecb69d76447f23c23218635f6b62262ac9a'}
LADDER = (1e-6, 1e-9, 1e-12)     # #554 width guesses
OFFS = (-1e-8, -1e-9, 1e-9, 1e-8)
# known l = 2 zeros (count555_compare.KNOWN): star, name, Im s, Re s
KNOWN = (('1.30', 's1', 0.01906807, 9.926839e-05), ('1.30', 's2', 0.2154688, 6.8925e-07), ('1.10', 's1', 0.05283095, 1.441502e-04))


def pbar(re):
    return 20.0 * abs(re) + 2e-8


def args(argv=None):
    a = {}
    for x in (sys.argv[1:] if argv is None else argv):
        if not x.startswith('--'):
            raise SystemExit(f'argument {x!r} must be --key=value')
        k, _, v = x[2:].partition('=')
        a[k] = v if _ else '1'
    return a


def sha_ok(star):
    import hashlib
    return hashlib.sha256(open(SNAP[star], 'rb').read()).hexdigest() == SHA[star]


def setenv(star):
    """#6 reads R512 and CP_SNAP at import; #501 reads I501_SNAP when the background is loaded"""
    if not sha_ok(star):
        raise SystemExit(f'star {star}: sha256 of {SNAP[star]} does not match the record')
    os.environ['R512'] = os.path.join(RAW, 'needle')
    os.environ['CP_SNAP'] = SNAPDIR
    os.environ['I501_SNAP'] = SNAP[star]


def r1_path(cid):
    return os.path.join(RAW, 'runs', f'R1_{cid}.json')


def load_r1(cid):
    """#554's estimate of record for the candidate: eta (negative = growing) and sigma0 from the 1e-9 guess of the ladder"""
    d = json.load(open(r1_path(cid)))
    m = [x for x in d['ladder'] if x['guess'] == LADDER[1]][0]
    return dict(eta=m['eta'], sig0=m['sig0'], ok=d['r1']['ok'], tau=m['tau_sign'])


def gate_dp():
    """README amendment 1: DP rows at w = 5e-8, 4e-10 all pass, and p3_registered fails one of them for every candidate"""
    try:
        d = json.load(open(os.path.join(RAW, 'runs', 'DP.json')))
        m = json.load(open(os.path.join(RAW, 'runs', 'DP_p3_registered.json')))
    except FileNotFoundError as e:
        return False, f'missing {e.filename}'
    gate = lambda r: r['barred'] and r['w'] in (5e-8, 4e-10)
    rows = [r for r in d['rows'] if gate(r)]
    bad = [r for r in rows if not r['ok']]
    fires = {c: any(gate(r) and not r['ok'] for r in m['rows'] if r['cand'] == c) for c in CANDS}
    ok = len(rows) == 144 and not bad and all(fires.values())
    return ok, '%d rows, %d fail, p3_registered fires %s' % (len(rows), len(bad), fires)


def starts(cid):
    """S1 to S6 of the README as (name, complex)"""
    r = load_r1(cid)
    w = abs(r['eta'])
    out = [('S1', complex(w, CANDS[cid][2])), ('S2', complex(w, r['sig0']))]
    out += [(f'S{3 + k}', complex(w, r['sig0'] + d)) for k, d in enumerate(OFFS)]
    return out


def box(cid):
    """(half width in Im s, largest Re s) of the box B"""
    w = abs(load_r1(cid)['eta'])
    return pbar(w), 10.0 * w


def in_box(cid, z):
    h, rmax = box(cid)
    return bool(abs(z.imag - CANDS[cid][2]) <= h and 0 < z.real <= rmax)


def dump(path, obj):
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, default=lambda x: float(x) if hasattr(x, '__float__') else str(x))


def cx(z):
    return [z.real, z.imag]
