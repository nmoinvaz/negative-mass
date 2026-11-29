"""#437 post hoc look (no bar): #379's diag_02 read RD6 29.4 at (N 60, w 1/2, V 18) at 100 digits. Is that the working precision (100 - log10 u_V = 29.6)?
RD6 at V 18, w 1/2 for (N 60, 100 digits), (N 60, 140), (N 56, 100), (N 48, 100), (N 48, 140).
Run from notes/wormhole_largeD: python omega7_g9_followups_437_explore5.py --chain-cache=PATH"""
import sys

import mpmath as mp

import omega7_g9 as D
import omega7_g9_followups_437_s2 as s2
import omega7_g9_mast as mast
import omega7_g9_red as red

for a in sys.argv[1:]:
    if a.startswith("--chain-cache="):
        red.CACHE = a.split("=", 1)[1]
D.MUTATE = None
red.D = D
mast.D = D
bc = red.BC()
V = 18
for N, dps in ((60, 100), (60, 140), (56, 100), (48, 100), (48, 140)):
    r = s2.pt(bc, N, V, dps)
    mp.mp.dps = 20
    print(f"N {N} V {V} {dps} digits: RD6 {r['rd6']:.2f}; dps - log10 u_V = {float(dps - mp.log10(r['uV'])):.2f}")
