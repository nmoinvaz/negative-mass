"""#437 post hoc look (no bar): where does the 5.2e-4 relative gap of INDC at V 18 come from? diff(N 56) = E1 + E2_grid at 140 and 200 digits against E2_ind.
Run from notes/wormhole_largeD: python omega7_g9_followups_437_explore3.py --chain-cache=PATH"""
import sys

import mpmath as mp

import omega7_g9 as D
import omega7_g9_followups_437 as s1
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
mp.mp.dps = 140
Phi = s1.sigma_F(list(bc.R.steps))
fp2, _ = s1.fp_phi(Phi, bc.kit, "pi2")
V = 18
for N, dps in ((56, 140), (56, 200), (56, 260)):
    r = s2.pt(bc, N, V, dps, keep=True)
    mp.mp.dps = dps
    B, nd = r["B"], r["nd"]
    ce = s2.consts_pi2()
    cs = mp.exp(-(mp.mpf(B.P) * B.w) ** 2 / 2)
    gi = s2.g_ind(mp.asin(cs), ce)
    evg = s1.end_values(B, nd)
    evi = dict(evg)
    evi.update(gi)
    eg, ei = s2.e2(nd, evg, fp2, Phi), s2.e2(nd, evi, fp2, Phi)
    print(f"N {N} V {V} {dps} digits: diff {mp.nstr(r['diff'], 8)}, E2_grid {mp.nstr(eg, 8)}, E2_ind {mp.nstr(ei, 8)}, E1 = diff - E2_grid {mp.nstr(r['diff'] - eg, 5)}, "
          f"diff - E2_ind {mp.nstr(r['diff'] - ei, 5)}")
    print("   end errors: " + ", ".join(f"{g} {mp.nstr(evg[g] - evi[g], 3)}" for g in s2.CG))
