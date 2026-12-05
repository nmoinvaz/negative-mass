"""
Text of the progress comments posted on the issue, generated from the raw folder's files so that no posted number is typed.

Usage: [I556_RAW=DIR] python ellscale556_post.py pred [RAWCOMMIT]
"""
import hashlib
import json
import math
import os
import sys

import ellscale556_lib as E


def pred(commit):
    raw = os.path.join(E.RAW, 'runs', 'PRED.json')
    sha = hashlib.sha256(open(raw, 'rb').read()).hexdigest()
    d = json.load(open(raw))
    p = d['pred']
    lo = {k: min(v['rate'].values()) for k, v in p.items() if v.get('rate')}
    hi = {k: max(v['rate'].values()) for k, v in p.items() if v.get('rate')}
    un = [k for k, v in p.items() if v.get('unresolved')]
    s = d['S']
    lines = ['Predictions for l = 4, 5 registered before any l = 4, 5 analysis: runs/PRED.json sha256 %s in raw I556-rpi5 at %s.' % (sha[:16], commit)]
    lines.append('S, pooled one constant per star over l = 2, 3 (bar ln 10 = %.3f): 1.30 F1 %.2f F2 %.2f, 1.10 F1 %.2f F2 %.2f (max |residual|), so S fails pooled; '
                 'per-series fits are in the registered file.' % (
                     E.B_POOL, s['1.30']['F1']['max_resid'], s['1.30']['F2']['max_resid'], s['1.10']['F1']['max_resid'], s['1.10']['F2']['max_resid']))
    lines.append('Predicted Re s, lowest to highest of F1/F2/FR/FS: ' + '; '.join('%s %.1e to %.1e' % (k, lo[k], hi[k]) for k in sorted(lo)) + '.')
    lines.append('Predicted below 1e-15 (float64 unresolved, PV1): %s. 110l5n1 has no series, so no prediction.' % (', '.join(un) or 'none'))
    return '\n'.join(lines)


if __name__ == '__main__':
    if sys.argv[1] == 'pred':
        print(pred(sys.argv[2] if len(sys.argv) > 2 else '(pending)'))
