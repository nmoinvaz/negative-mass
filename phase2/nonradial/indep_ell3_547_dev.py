"""
#547 development run: the basin of each known l = 3 zero of the alpha_0 = 1.30 star at (L, N) = (50, 451), from the logs
of negative-mass-raw I547-rpi5/dev. Reads logs only. The starts are offsets (dRe, dIm) from #6's zeros; a start hits the
zero when it converges and ends within HIT of #6's zero (the base cell sits 4e-10 from it). The table is what sizes the
grid of indep_ell3_547_grid.py; it fixes no bar.

Usage: python indep_ell3_547_dev.py [--raw ~/Source/negative-mass-raw]
"""
import argparse, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from indep_ell3_544_record import FLOAT, S6  # noqa: E402  (unchanged #544 code)

HIT = 1e-6
LINE = re.compile(r'^CELL .*? start=(?P<s0>' + FLOAT + r'[-+]' + FLOAT + r')i converged=(?P<conv>yes|no) its=(?P<its>\d+) '
                  r's = (?P<re>' + FLOAT + r') (?P<im>[-+]' + FLOAT + r')i \|ds\|=(?P<ds>\S+) .*\[(?P<t>\d+)s\]')


def cells(path):
    out = []
    for line in open(path):
        m = LINE.match(line)
        if m:
            out.append(dict(s0=complex(m['s0'] + 'j'), conv=m['conv'] == 'yes', its=int(m['its']),
                            s=complex(float(m['re']), float(m['im'])), t=int(m['t'])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    a = ap.parse_args()
    d = os.path.join(os.path.expanduser(a.raw), 'I547-rpi5', 'dev')
    for z, name in (('lo', 'lower'), ('up', 'upper')):
        path = os.path.join(d, f'dev_basin_{z}.log')
        if not os.path.exists(path):
            print(f'{z}: no log')
            continue
        s6 = S6[z]
        print(f'\n## {name} zero, s6 = {s6.real:.9e} {s6.imag:+.9e}i, (L, N) = (50, 451), snapshot, true1, double raw')
        print('| dRe | dIm | its | time (s) | converged | end point | |end - s6| | hit |')
        print('|---|---|---|---|---|---|---|---|')
        n_hit = 0
        rows = cells(path)
        for c in rows:
            off = c['s0'] - s6
            dist = abs(c['s'] - s6)
            hit = c['conv'] and dist <= HIT
            n_hit += hit
            print(f"| {off.real:+.4f} | {off.imag:+.4f} | {c['its']} | {c['t']} | {'yes' if c['conv'] else 'no'} | "
                  f"{c['s'].real:.6e} {c['s'].imag:+.6e}i | {dist:.2e} | {'yes' if hit else 'no'} |")
        print(f'{len(rows)} starts, {n_hit} hit, {sum(c["t"] for c in rows)} s')


if __name__ == '__main__':
    main()
