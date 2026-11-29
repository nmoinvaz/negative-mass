"""#437 post hoc look (no bar): is the residual E2_grid - E2_ind of the N 56 grid at V 18 (6.16e-52, explore_03) linear or quadratic in the end errors?
E2(lambda) - E2_ind over E2(1) - E2_ind for lambda = 1/2, 2 (linear: 1/2, 2; quadratic: 1/4, 4), and the one-generator responses, N 56 and N 48, V 18, 140 digits.
Run from notes/wormhole_largeD: python omega7_g9_followups_437_explore4.py --chain-cache=PATH"""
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
for N in (56, 48):
    r = s2.pt(bc, N, V, 140, keep=True)
    mp.mp.dps = 140
    B, nd = r["B"], r["nd"]
    cs = mp.exp(-(mp.mpf(B.P) * B.w) ** 2 / 2)
    gi = s2.g_ind(mp.asin(cs), s2.consts_pi2())
    evg = s1.end_values(B, nd)
    evi = dict(evg)
    evi.update(gi)
    e = {lmb: s2.e2(nd, {**evi, **{g: evi[g] + lmb * (evg[g] - evi[g]) for g in s2.CG}}, fp2, Phi) for lmb in (0, mp.mpf(1) / 2, 1, 2)}
    d1 = e[1] - e[0]
    print(f"N {N} V {V}: E2_ind {mp.nstr(e[0], 8)}, E2_grid - E2_ind {mp.nstr(d1, 6)}; (E2(1/2) - E2_ind)/(E2(1) - E2_ind) {mp.nstr((e[mp.mpf(1) / 2] - e[0]) / d1, 8)}, "
          f"(E2(2) - E2_ind)/(E2(1) - E2_ind) {mp.nstr((e[2] - e[0]) / d1, 8)}")
    only = {}
    for g in s2.CG:
        ev1 = dict(evi)
        ev1[g] = evg[g]
        only[g] = s2.e2(nd, ev1, fp2, Phi) - e[0]
    print("   one generator at its grid value, E2 - E2_ind: " + ", ".join(f"{g} {mp.nstr(only[g], 3)}" for g in s2.CG))
    print("   end errors: " + ", ".join(f"{g} {mp.nstr(evg[g] - evi[g], 3)}" for g in s2.CG))
