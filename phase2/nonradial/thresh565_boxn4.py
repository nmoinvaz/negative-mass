"""
#565 box_n4: a box-count mutation that fires at a simple zero in a tiny box (README of I565-rpi5, A3).
box_coarse relaxes only the refinement (max_dphi 3.0), but the base grid of K.box_winding (n0 = 8 nodes per side) already has steps pi/4
there, so nothing is coarsened.  box_n4 also halves the base grid (n0 = 4: steps pi/2 > pi/3), the case R4's step bound is meant to catch.
Use as: thresh565_boxn4.py parts --mutate=box_n4 ...   (the arguments of thresh565.py parts).
"""
import sys

import thresh565 as T

U, M, C = T.U, T.M, T.C
K = U.K
TARGET_MUT = "box_n4"
U.STAR_MUT = tuple(U.STAR_MUT) + (TARGET_MUT,)
U.TARGET[TARGET_MUT] = "R4"
_box_part = U.box_part


def box_part_n4(D, zc, mutate):
    if mutate != TARGET_MUT:
        return _box_part(D, zc, mutate)
    W = U.box_w(zc, None)
    out = dict(W=W)
    for side in "RL":
        re0, re1, im0, im1 = M.box_edges(side, zc, W, None)
        cnt, smp, mx, passes = K.box_winding(D, re0, re1, im0, im1, n0=4, max_dphi=3.0)
        out[side] = dict(count=cnt, n=len(smp), max_step=mx, passes=passes, dmin=float(min(abs(d) for _, d in smp)))
    return out


U.box_part = box_part_n4

if __name__ == "__main__":
    sys.exit(T.main())
