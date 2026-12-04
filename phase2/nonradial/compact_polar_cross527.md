# #527: s1 is still a growing zero at alpha_0 = 1.01265, so the crossing of the cut lies in (1.0125, 1.01265)

Proposed text, not applied. Status words as in AGENTS.md. Everything below is **numerical evidence**; D is #6's `polar_solver`
determinant (l = 2, polar), continued with #520's complex-rotated exterior ray (theta = 0.6) and its projected Zerilli rows.
Output of record: `compact_polar_cross527_output.txt` (made by `scripts/record527.sh` in the raw folder). Graph and its script:
`graph/cross527.svg`, `graph/graph_cross527.py` in the raw folder. Raw: `negative-mass-raw/I527-rpi5` (its README holds every
declaration, written before the run it covers). Code: `compact_polar_cross527.py` (restart, strips, boxes, `moment`, `polish`),
`compact_polar_cross527_diag.py` (`momentdiag`), `compact_polar_cross527_winding.py` (five-decimal star labels).

## Answer

At alpha_0 = 1.01265 the growing zero s1 is s = +1.356896e-4 + 0.32108883i, on the physical sheet (Re s > 0, Im s = 1.0231 (1 - w)).
Eleven restart variants agree to 1.12e-10 (bar 1e-8). Re s changes sign between 1.0125 (-5.97e-5, #520) and 1.01265, so the
crossing lies in alpha_0 in (1.0125, 1.01265), half of #520's bracket (1.0125, 1.0128).
The old (theta = 0) physical-sheet D vanishes at the ray root (|ray - old| 5.19e-10, X1 passes), so the zero is on the physical sheet.

The strip 1e-6 <= Re s <= 1e-4 holds no zero at 1.0125, 1.0122 and 1.0119 (count 0, 0, 0, planted difference 1 in each box).
At 1.01265 the box Re s in [1e-6, 2e-3] counts 1 and the mirror box [-2e-3, -1e-6] counts 0.

## What ran

| what | result | rc | wall |
|---|---|---|---|
| star S0, S0b (w against the cubic, alpha_c = label) | 2 of 2; `star_label` fires, 0 of 2 | 0; 1 | |
| planted restart with the scan, pos and neg (Re p = +-3e-5) | 5 of 5 each; `fit_sign` 3 of 5, `plant_sign` 4 of 5, `predict_sign` 1 of 5, `scan_stop` 3 of 5 | 0, 0; 1 | mutations 5 to 27 min |
| development box 1.0119 (no zero) | count 0; `misplant` and `reverse` fire | 0; 1 | 9.5 min |
| real restart 1.0128 to 1.01265 with the scan | **no root**: round 2 on the grid edge, secant NONCONV at (-5.62e-4, 0.321789), 42 evaluations | 0 | 25.8 min |
| strip boxes 1.0125, 1.0122, 1.0119, each with `misplant` and `reverse` | count 0, 0, 0; S1 3 of 3; mutations fire | 0; 1 | 22.9, 13.0, 11.1 min |
| localization boxes locR, locL (Re s in +-[1e-6, 2e-3], Im s in [0.3185, 0.3235]) | 1 and 0; L0, L1 4 of 4 | 0; 1 | 15.1, 107.8 min |
| bisection of locR in Im s: A, B, then BA, BB | 0, 1; 1, 0; `biscount` 7 of 7, `sum_off` fires (5 of 7) | 0; 1 | 11.7 to 14.5 min each |
| planted restart without the scan (the polish's control), pos and neg | 4 of 4 each; `start_other` 2 of 4, `plant_sign` 3 of 4, `box_off` fires | 0, 0; 1 | 1.1 min |
| `moment` (first moment of the cached contour) on the five locR boxes | 11 of 15; **M0 fails on A and BB, M2 on locR and BA**; `reverse` 2 of 15, `misplant` 6 of 15; development box 3 of 3 | 1 | cached values only |
| `momentdiag` with the polished root | D3 5 of 5; **D1 fails on locR, B, BA** (moment of the rest 4.9e-4, 1.09e-4, 1.06e-4); `z0_off` leaves 2 of 8 | 1 | cached values only |
| `polish` (secant from the moment of locR-BA, scan off, then 11 variants) | converged in 14 evaluations (125 s); P1, P2, P3, F7 4 of 4; `box_off` fires; recheck 4 of 4 | 0 | 9.6 min |
| X1 (old D at the ray root) | old D vanishes at the ray root: \|ray - old\| 5.19e-10, ratio 5.5e-7; `x1_shift` and `x1_ref` fire | 0; 1, 1 | 68 min (old-D secant 4068 s) |

Each box count is the winding of D times a holomorphic zero-free factor on the box contour, quoted only after its plain run,
`misplant` (planted zero not counted) and `reverse` (opposite sign) behaved as declared. `star_S0`, `plant_pos` and `plant_neg` are not in `queue.log`, so their wall time is not recorded.

## Acceptance

| id | check | result |
|---|---|---|
| A | planted strip count: difference 1 at every strip box, `misplant` 0, `reverse` -1, before the real strips were read | pass at 1.0125, 1.0122, 1.0119 |
| B | root at 1.01265 with a variant spread <= 1e-8; sign of Re s with its bracket | pass: spread 1.12e-10, Re s = +1.357e-4, bracket (1.0125, 1.01265) |
| C | each strip counts 0, or its zero is polished | pass: 0, 0, 0 |
| S0, S0b, PR1 to PR5, PN1 to PN4 | star identity and the planted controls of the restart and of the polish | pass, every mutation fires |
| P1, P2, P3, F7 | polish: bars (\|D\| 1.6e-15, last step 5.9e-16), root in its box, star identity, 11 variants | pass |
| X1 | the old D vanishes at the ray root (ratio <= 1e-2) | pass: \|ray - old\| 5.19e-10 (bar 1e-8), ratio 5.5e-7, both mutations fire |
| real restart with the scan (NP-scan, F4 of #520) | root found by the scan and the secant | **fail**: no root; the root comes from the polish |
| M0, M2 (moment) | count-0 box has \|moment\| <= BAR_M; count-1 box has full and half-sampled moments agreeing and inside | **fail** on 4 of 5 boxes (reading below) |
| D1 (momentdiag) | the moment of D / (s - z0) vanishes on a box holding z0 | **fail** on locR, B, BA |

## Results

| alpha_0 | Re s | Im s | source |
|---|---|---|---|
| 1.0131 | +2.2320e-04 | 0.31538008 | #520, projected D |
| 1.0128 | +2.1020e-04 | 0.31931485 | #520, projected D |
| **1.01265** | **+1.3569e-04** | **0.32108883** | #527, polished root |
| 1.0125 | -5.9659e-05 | 0.32274851 | #520, projected D |
| 1.0122 | -8.7513e-04 | 0.32583692 | #520, projected D |
| 1.0119 | -2.2859e-03 | 0.32872612 | #520, projected D |

Re s is monotone in alpha_0 over these six stars. The branch point of k- is at Im s = 1 - w = 0.3138 at 1.01265.
Descriptive, none of it a check or an enclosure (printed by `graph/graph_cross527.py`): the quadratic through #520's 1.0125, 1.0128,
1.0131 predicts Re 1.0738e-4, Im 0.3210943 at 1.01265 (the root is +2.83e-5 and -5.50e-6 from it), and the line through #520's 1.0125
and this root has Re s = 0 at alpha_0 = 1.012546.

## Limits and discrepancies

1. The real restart with the scan failed at 1.01265 (the scan's grid edge, then NONCONV). The root is the secant alone from the
   first moment of `locR-BA`, with the 11 variants run at it and the same root reached from a second start 2.5e-5 away
   (`plantn_pos_m_start_other`). Wall-clock on this star passed the 2 h rule (about 01:29 to 04:34). The localization cap was set
   after `locR` was read, and the polish started before it.
2. The first moment of the cached contour is biased on these boxes. It put the zero at +2.13e-4 + 0.321011i (`locR-B`) and
   +1.88e-4 + 0.320997i (`locR-BA`, outside its own box by 3.5e-6 in Im s), 1.1e-4 from the polished root. `momentdiag` shows the
   quadrature is exact on analytic data (D3, 5 of 5) and that the cached D times its factor has a nonzero remainder moment on
   winding-0 boxes, independent of the step (strides 1, 2, 4 agree to 3e-7) and additive over sub-boxes. The cause is not established.
   Untested hypothesis: a non-analytic relative error of D times its factor of order 1e-7. The moment is therefore a starting value.
   *(#539: the cause is the non-holomorphic factor exp(Re G − lg + Ĩ) of the cached values, not an error of D; dividing it out removes
   the bias to below 1e-6. See `compact_polar_moment539.md`.)*
   The half-sampled spread (1e-6) is an estimator range, not an error bar. The integer counts are not shown to be safe from an
   error of that size where a zero sits within about that relative distance of a contour.
3. A count of 0 in a strip excludes a physical-sheet zero with Re s in [1e-6, 1e-4] only. A zero with |Re s| < 1e-6 lies in neither
   strip nor localization box (the winding factor is discontinuous across Re s = 0). The positive-control box of the strip rule did
   not apply: Re s = 1.36e-4 is outside (2e-6, 9.5e-5).
4. `momentdiag` ran first with the root read from the log of the secant (`runs/z0_secant527.json`), because `polish527.json` is
   written after the variants; `polish527.json` later gave the same root.
5. The first `polish --recheck --mutate=box_off` crashed with `KeyError: 's'`: the loader read the saved json flat, and the json
   wraps the record in `stars`. The crash log is kept (`logs/polish527_m_box_off_keyerror.log`). The loader was fixed (89535a1) and
   the mutation then fires P2 as declared.
6. Part 3 of the raw README read a non-monotone Re s from the moment estimate (+2.13e-4 at 1.01265 against +2.10e-4 at 1.0128).
   The polished root removes it: Re s is monotone.

## Recommended tasks

1. Place a star in (1.0125, 1.01265), e.g. 1.012575, with the polish route (a box count, then the secant alone from its moment),
   and cover |Re s| < 1e-6 with a box that straddles the cut and a planted control, to halve the bracket again.
2. Find the cause of the moment bias: evaluate D on a second, independent contour of the same box and compare the remainder moment
   with the cached one; or use the old theta = 0 D where Re s > 0.
3. Continue the continued-sheet zero from 1.0100 to alpha_c = 1.0095759485 (a reading, not a physical mode); not done here.
4. Give the track a fallback: when the scan and secant fail, take the box moment of a count-1 box as the start of the secant,
   with the planted control `plant --noscan`.

## Proposed text

For the l = 2 polar determinant of the compact phantom star the growing zero s1 is still on the physical sheet at alpha_0 = 1.01265,
where s = +1.3569e-4 + 0.32109i (numerical evidence; eleven restart variants agree to 1.1e-10). Re s changes sign between
alpha_0 = 1.0125 and 1.01265, where the zero crosses the cut Re s = 0 onto the other sheet of k-. The strip 1e-6 <= Re s <= 1e-4
holds no zero at 1.0125, 1.0122 and 1.0119.
