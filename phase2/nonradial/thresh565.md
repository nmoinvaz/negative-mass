# thresh565: c03 below alpha_0 = 1.1344 toward the branch point

The record of the run is `negative-mass-raw/I565-rpi5/` (README = declared checks and amendments A1-A4, REPORT.md = results). This file is the code map and the proposed text.
Nothing here is applied to another note.

| file | role |
|---|---|
| `thresh565.py` | wrapper of `chain559.py`: window guard 0.994 (secant and compass ring), fixed step 0.0015625, the zero `c03_1344`, plant P10, mutation `box_w_tight`, `guard` (G1-G4), `kab` (a = Re k, b = Im k), `sgate` |
| `thresh565_boxn4.py` | wrapper of `thresh565.py` adding the box-count mutation `box_n4` (4 nodes per side, `max_dphi` 3.0; R4 fires where `box_coarse` does not) |
| `thresh565_lists.py` | writes the queue files (`lists/A.txt`, `B.txt`, the stage lists `pass2`, `s1`, `s2`) and the declared exit codes |

All other modules are #559's tip 220aa9f, byte for byte (`git diff 220aa9f` on chain559*, upper552, follow518*, touch551_cls, gzero558* is empty).

## Result

c03 grows at all four new stars (1.1328, 1.1313, 1.1297, 1.1281) by the root rule R1-R5 and by the delay sign; at 1.1281 Im s is 0.9859 of 1 - omega and Re s = +3.80e-8.
Re s rises as alpha_0 falls (2.61e-8 at 1.1344), a = Re k falls from 0.211 to 0.127, and a^2 reaches zero near alpha_0 = 1.1246 by the line through the last three stars (reported, no bar).
The chain stops at the declared guard 0.994 (1 - omega) at 1.1266; no bracket, no star above 1 - omega.
D and S agree at 7 of 7 stars (CX); #557's E is negative at 1.1281, 1.1297 and 1.1313 and Re s = -L_out / (2 E) holds to 1e-4.

## Proposed text for `mechanism553.md` (not applied)

Replace the end of the Tests paragraph, "and #559 (c03 grows up to Im s = 0.96 (1 - omega), so P4 holds as far as tested; c04 has a third touch)", by

> and #559 (c03 grows up to Im s = 0.96 (1 - omega); c04 has a third touch) and #565 (c03 keeps growing, Re s from 2.6e-8 to 3.8e-8, up to Im s = 0.986 (1 - omega) at alpha_0 = 1.1281, so P4 holds as far as tested, numerical evidence; the chain stops at its window guard, so Im s never reaches 1 - omega and P4 is not tested across the branch point)

## Not met, from the run

- `box_coarse` does not fire at the anchor (its refinement never runs where the base grid is already pi/4); `box_n4` is the replacement control, not a substitute for the failure.
- `drop_H0F`, `Ecut3`, `noBW` (#557) stay silent in the E job's exit code.
- The branch point itself is not reached: D's cut on the principal sheet and the window guard end the chain below it.
