# #520: s1 below alpha_0 = 1.0175 leaves the physical sheet of k- at alpha_0 between 1.0125 and 1.0128

Proposed text, not applied. Status words as in AGENTS.md. Everything below is **numerical evidence**; D is #6's `polar_solver`
determinant (l = 2, polar), continued with a complex-rotated exterior ray (theta = 0.6) and, near the branch point, with the Zerilli
rows of the scalar plane projected to zero. Output of record: `compact_polar_branch520_output.txt` (made by
`scripts/record520.sh` in the raw folder). Graph and its script: `graph/s1_vs_alpha.svg`, `graph/graph_s1.py` in the raw folder.
Raw: `negative-mass-raw/I520-rpi5` (its README holds every declaration, written before the run it covers).

## Answer

s1 stays a growing zero of the physical-sheet D down to alpha_0 = 1.0128, where Im s = 0.319315 is 1.0080 (1 - w) and so above the
branch point of k- = sqrt(1 + (s + iw)^2). Re s changes sign between 1.0128 (+2.10e-4) and 1.0125 (-5.97e-5): the zero crosses the
cut Re s = 0 onto the other sheet of k- and decays (Re s = -2.61e-2 at 1.0100). It does not reach the dilute star
(alpha_c = 1.0095759485) as a growing zero.

On the physical sheet the box counts agree: +1 at 1.0128 (and in the wide W box at 1.0131), and 0 at every star from 1.0125 to 1.0100
(CB boxes at 1.0125, 1.0122, 1.0119, 1.0118, 1.0112, 1.0106, 1.0100; W boxes at 1.0118 and 1.0100). The old (theta = 0) D, which is
the physical sheet, vanishes at the ray root of 1.0128 (|ray - old| 5.10e-10, ratio 6.7e-07) and does not at the ray roots of 1.0118, 1.0112 and 1.0100
(ratio 1.26, 1.03, 0.79; its secant ends at |D_0| 4.9e-03 to 1.1e-02, not converged).

## What ran

| what | result | rc | wall |
|---|---|---|---|
| planted continuation P12 | 12 of 12 | 0 | |
| arm A / arm B repeat of #517's NP-scan failures (1.0300, 1.0250, 1.0225, 1.0200) | A fails at 1.0250 (grid edge); B (steps of 0.0025) passes at all four | 1, 0 | |
| frozen-D track 1.0175 to 1.0100 (`--variants=v8`) | 7 stars after the start accepted, class decaying from 1.0118, stopped after its tail at 1.0100; 14 of 16 checks | 0 (report 1) | |
| noise probe, projected D | the frozen D is noise at Im s >= 0.320, Re s ~ 7e-4; reroot of the 8 frozen roots 8 of 8 (max 1.5e-13) | 0 | |
| refinement track 1.0131 to 1.0118 (projected D, steps 0.0003) | 6 stars; 13 of 14 checks | 0 (report 1) | 2 h 36 |
| X1 (old D at the ray root) 1.0300 to 1.0128 | 7 of 7 pass; 1.0128 took 24 min | 0 | up to 24 min |
| X1 at 1.0118, 1.0112, 1.0100 | old D does not vanish at the ray root (expected on the other sheet); 1.0125 not run (R_s about 4e5) | 1 | up to 19 min |
| `boxcheck` p_ (7 CB, 3 W) and q_ (4 CB), each box with `misplant` and `reverse` | 10 of 10 and 4 of 4; `cb_off` leaves 3 of 10 and 0 of 4, `w_off` leaves 7 of 10 | 0; mutations 1 | q_ plain runs 9 to 23 min |
| K1 on both tracks | 4 of 8 and 2 of 6 (reading at Re s < 0, below) | 1 | 1 min |

## Acceptance

| id | check | result |
|---|---|---|
| P12 | planted continuation first | pass, 12 of 12 |
| F3, F4, F5, F6, F8' | window rule, end rule, none given up, star identity, window guard | pass on both tracks |
| F7 | 8 variants at every accepted star, spread bar 1e-8 | pass at 11 of 12 stars; **fail** at 1.0131 of the frozen track (6.21e-06, unprojected noise, theta 0.9) |
| NP-scan | the secant moves the scan's estimate by at most 1e-8 | **fail**: grid edges at 1.0137, 1.0118, 1.0112 (frozen); 1.0128 at 1.53e-08 (refinement) |
| T1' | start root equals #502's | pass, 7.77e-16 (refinement), 6.10e-10 (frozen) |
| X1 | old D has the ray root where the physical sheet has one | pass at 1.0128; **fail** at 1.0118, 1.0112, 1.0100 (old D does not vanish at the ray root) |
| K1 | Re(k- e^(-i theta)) > 0 on the physical branch | pass at 1.0131, 1.0128; **fail** at every star with Re s < 0 (-0.087 to -0.198): a reading, the root is on the continued branch |
| B1, B3 | box counts as expected, plant +1, `misplant` and `reverse` fire | pass, 14 of 14 (10 p_, 4 q_) |
| end state | s1 at the dilute star, or the star where it leaves the physical sheet, or the star where it is lost | the crossing is in [1.0125, 1.0128]; no star lost, none given up |

## Results

| alpha_0 | Re s | Im s | Im s / (1 - w) | kappa a | kappa b | D |
|---|---|---|---|---|---|---|
| 1.0175 | +2.3144e-04 | 0.253684 | 0.6544 | +0.5000 | 0.00040 | frozen |
| 1.0150 | +2.3534e-04 | 0.287599 | 0.8111 | +0.3598 | 0.00061 | frozen |
| 1.0137 | +2.3081e-04 | 0.306805 | 0.9202 | +0.2292 | 0.00098 | frozen |
| 1.0131 | +2.2320e-04 | 0.315380 | 0.9778 | +0.1194 | 0.00186 | projected |
| 1.0128 | +2.1020e-04 | 0.319315 | 1.0080 | +2.9647e-03 | 0.07108 | projected |
| 1.0125 | -5.9659e-05 | 0.322749 | 1.0383 | -3.9010e-04 | 0.15475 | projected |
| 1.0122 | -8.7513e-04 | 0.325837 | 1.0695 | -4.3200e-03 | 0.20686 | projected |
| 1.0119 | -2.2859e-03 | 0.328726 | 1.1021 | -9.4659e-03 | 0.24884 | projected |
| 1.0118 | -2.8909e-03 | 0.329658 | 1.1134 | -1.1425e-02 | 0.26153 | projected |
| 1.0112 | -7.9702e-03 | 0.335015 | 1.1864 | -2.5455e-02 | 0.32960 | frozen |
| 1.0106 | -1.5647e-02 | 0.340002 | 1.2705 | -4.3089e-02 | 0.38942 | frozen |
| 1.0100 | -2.6134e-02 | 0.344482 | 1.3687 | -6.4240e-02 | 0.44458 | frozen |

kappa = a + ib is the continued k-: it equals the principal k- where Re s > 0 and minus the principal k- where Re s < 0 and
Im s > 1 - w. Near the branch point Re s ~ ab and Im s - (1 - w) ~ (b^2 - a^2) / 2, so Re s changes sign where a does, on the cut
Re kappa = 0. The projected and the frozen D agree where both are valid (1.0118: 4.49e-16).

## Limits and discrepancies

1. The crossing is bracketed to 3e-4 in alpha_0 (linear interpolation of Re s gives about 1.01257); no star lies inside.
2. A count of 0 in a CB box excludes a physical-sheet zero with Re s >= 1e-4 only. The left edge could not be 1e-6 on the branch
   point's height (ray length 40 / rate about 3e4 there).
3. K1 fails at every star with Re s < 0 because Re(k- e^(-i theta)) < 0 there by construction of the continued branch; the
   old-D check (X1) and the box counts carry the physical-sheet statement instead. A ray root at Re s < 0 is a resonance of the
   continued D, not a physical mode.
4. The frozen ray D is noise within about 0.003 of Im s = 1 - w at Re s ~ 7e-4 (QR roundoff in the Zerilli rows of the scalar
   plane). It does not move the stored roots (8 of 8 within 1.5e-13); every box uses the projected D.
5. Two sub-criteria of the noise probe failed as written and were not loosened: Im 0.3200 unchanged to 1e-8 (measured 1.26e-03)
   and complex D agreement across nsc 60 and theta 0.3 (a normalization phase).
6. #512 found a straight-line extrapolation of s1 to the dilute star inside #5's `n1_l2` box while #5's boxes count 0 there. This
   result is consistent with the counts: s1 has left the physical sheet at alpha_0 about 1.0126, before alpha_c.

## Recommended tasks

1. Bisect alpha_0 in (1.0125, 1.0128), e.g. 1.01265, to halve the bracket of the crossing.
2. Continue the continued-sheet zero from 1.0100 to alpha_c (two stars) to see where it ends; a reading, not a physical mode.
3. Count the strip Re s in [1e-6, 1e-4] at 1.0125 to 1.0119 with the cut-side geometry, to remove limit 2.
4. Give the NP-scan a window around the predictor so a grid edge does not fail it, and make the projected D the default of the track.

## Proposed text

For the l = 2 polar determinant of the compact phantom star the growing zero s1 can be followed from alpha_0 = 1.0575 to 1.0128
(numerical evidence). There Im s exceeds 1 - w, the height of the branch point of k- = sqrt(1 + (s + iw)^2). Between 1.0128 and
1.0125 Re s changes sign: the zero crosses the cut Re s = 0 onto the other sheet of k- and decays. From 1.0125 to 1.0100 the
physical-sheet boxes (Re s >= 1e-4) count no zero, and the physical-sheet determinant does not vanish at the ray root. The
growing zero therefore does not reach the dilute star alpha_c = 1.0095759485.
