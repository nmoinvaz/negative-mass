# A blind test of the 40-member refit from a third restart corner (#480)

Script `settled_mass_corner3.py` (coordinator: `predict`, then `analyze`), output of record `settled_mass_corner3_output.txt`. Runs on
surface-laptop-4, raw `I480-win` (6d9ac201): #388's restart at a third corner, t₂ = 26, then #400's `depart` and `chain`, unchanged
except two Windows fixes (e938771, the resource stub; f71ecd37, the gate's path). The frozen relation, the criteria and the gating rule
were declared in `I480-win`'s README before the runs; the prediction (`blind/prediction.json`, raw 33e4f0f8) was written from the
departure states alone and pushed before any chain ran, and every chain recorded its sha256 (BLIND).

**PRED fails as declared, at one member: #447's frozen relation predicts four of the five gating members within 2e-5 at h = 0.005
(−1.6e-5, −5.9e-6, +4.9e-6, +4.8e-6 at t_dep = 32, 36, 40, 44) and misses t_dep = 48 by +5.7e-5. Post hoc, the miss is the member's
departure speed: at h = 0.005 it reads 3.86 % below h = 0.01's (the other members agree to 0.06 %), and with h = 0.01's speed the miss
is +4.8e-6. The settled masses from the third corner equal #387's and #400's at the same t_dep to 7e-6 at h = 0.005 (2.3e-5 at h = 0.01):
the corner independence of #400 now holds over three corners. #400's own frozen relation misses the same members by 4e-5 to 1.2e-4.**

| t_dep | M − M_pred, h = 0.005 | h = 0.01 | #400's relation, h = 0.005 | M − M (other corner), h = 0.005 |
|---|---|---|---|---|
| 32 | −1.61e-5 | +7.8e-6 | +3.98e-5 | −5.7e-6 (#387) |
| 36 | −5.87e-6 | −2.0e-6 | +5.26e-5 | −7.0e-6 (#387), −7.0e-6 (#400) |
| 40 | +4.94e-6 | +2.24e-5 | +6.52e-5 | −1.3e-6 (#400) |
| 44 | +4.77e-6 | +3.29e-5 | +6.63e-5 | −3.0e-6 (#400) |
| 48 | **+5.67e-5** | +2.24e-5 | +1.17e-4 | −6.8e-6 (#400) |

- RUNS met: restart 8/8, depart 14/14 (after a kit path fix), chain 10/10, rc 0; t_dep = 52 and 56 were not read within 0.05 (the
  departure solve did not settle; NaN states) and do not gate. My first `analyze` required a member file for every *predicted* member,
  t52 included; the README's rule is every *gating* member, and the script was corrected to it before this record.
- The trend of the h = 0.005 misses, +3.9e-6 per unit t_dep, is t48's; over t_dep = 32 … 44 the misses rise by 2.1e-5 in 12 units.
- At h = 0.01 the misses reach 3.3e-5 (t44): the relation was fitted with M₀ at each h, and the h = 0.01 members carry #401's h offset.

## What it changes

#447's refit, fitted on 40 members of two corners, predicts a third corner it has not seen to within its bar where the departure state
is read cleanly; the one miss is a departure-speed reading, not the mass. The relation remains a description along family G
(`settled_mass_refit40.md`), and its h = 0.01 misses show the h dependence of M₀ and the members.
