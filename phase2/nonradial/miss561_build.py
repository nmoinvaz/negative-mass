"""
#550's collocation star (indep_ell3_550_bg, unchanged) at alpha_0 = 1.10 (README of negative-mass-raw I561-rpi5). The module's
snapshot path and alpha_c are set here before its own build, herm and conv modes run.

  --mode=build [--mutate=alpha|coarse|...]   solve and write --out; prints omega, M
  --mode=herm                                E2 of --out
  --mode=conv [--mutate=coarse|tail]         C1, C2 as in #550
Exit status as in indep_ell3_550_bg: 0 ok, 1 FAIL.
"""
import argparse
import sys

import indep_ell3_550_bg as G
import miss561_lib as M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=('build', 'herm', 'conv'))
    ap.add_argument('--alpha', default='1.10')
    ap.add_argument('--R', type=float, default=80.0)
    ap.add_argument('--p', type=int, default=16)
    ap.add_argument('--hp', type=float, default=0.25)
    ap.add_argument('--dx', type=float, default=5e-4)
    ap.add_argument('--dxfar', type=float, default=2e-3)
    ap.add_argument('--rsw', type=float, default=10.0)
    ap.add_argument('--rcmp', type=float, default=60.0, help='the 1.10 snapshot ends at R = 60')
    ap.add_argument('--out', default=None)
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    G.SNAP = M.star_path('snap', a.alpha)
    G.ALPHA_C = float(a.alpha)
    return {'build': G.mode_build, 'herm': G.mode_herm, 'conv': G.mode_conv}[a.mode](a)


if __name__ == '__main__':
    sys.exit(main())
