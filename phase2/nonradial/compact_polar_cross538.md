# #538: s1 is still growing at alpha_0 = 1.012575 (Re s = +5.4707e-5), so the crossing lies in (1.0125, 1.012575)

Proposed text, not applied. Status words as in AGENTS.md. Everything below is **numerical evidence**; D is #6's `polar_solver`
determinant (l = 2, polar), continued with #520's complex-rotated exterior ray (theta = 0.6) and its projected Zerilli rows, as in #527.
Output of record: `compact_polar_cross538_output.txt` (made by `scripts/record538.sh` in the raw folder). Graph and its script:
`graph/cross538.svg`, `graph/graph_cross538.py` in the raw folder (the SVG was not viewed: no renderer on rpi5). Raw:
`negative-mass-raw/I538-rpi5` (its README holds every declaration, written before the run it covers). Code:
`compact_polar_cross538.py` (subcommands `merge`, `star`, `plant`, `strad`, `stradcheck`, `real`, `final`) and
`compact_polar_cross538_winding.py` (winding2.py with six-decimal star labels, a raw `(D, R_s)` cache and k- continued through the cut).

## Answer

At alpha_0 = 1.012575 the growing zero s1 is s = +5.470688e-5 + 0.32193081i, on the growing branch (Re s > 0). Eleven restart variants
agree to 1.40e-10 (bar 1e-8), so the crossing of the cut Re s = 0 lies in alpha_0 in (1.0125, 1.012575), 0.5 of #527's bracket (1.0125, 1.01265).
A box that straddles the cut counts correctly on both sides of it (known roots at Re s = -5.97e-5 and +1.357e-4 count 1, a box with no zero counts 0).
The box N (Re s in [-2.0e-6, +2.6e-6], so it covers |Re s| < 1e-6) counts 0 and the box W (Re s in [-1.5e-4, +2.6e-4]) counts 1,
each with planted difference +1. The root is outside N and inside W, as the root says, so no zero lies in |Re s| < 1e-6 at 1.012575.

## What ran

| what | result | rc | wall |
|---|---|---|---|
| star S0, S0b (w against the cubic, alpha_c = label) | 2 of 2; `star_label` fires, 0 of 2 | 0; 1 | under 1 min |
| planted restart without the scan, pos and neg (Re p = +-3e-5, start 3.2e-5 away) | 4 of 4 each; `start_other` 2 of 4, `plant_sign` 3 of 4, `box_off` 3 of 4 | 0, 0; 1, 1, 1 | 1.0 min each |
| development box 1.0119 (no zero), plain, `misplant`, `reverse`, `principal` | count 0, difference +1; `misplant` 0, `reverse` -1, `principal` breaks it (count -1, phase step 2.93 rad) | 0; 1, 1, 1 | 12.0 min |
| `stradcheck` of the development box | L0, L1, L2, L2b, L3 5 of 5; `wrong_w` 4 of 5, `need2` 3 of 5, `principal_log` 4 of 5, `exp_off` 4 of 5 | | cached |
| known-root boxes K1 (1.01265) and K2 (1.0125), plain, `misplant`, `reverse` | count 1 and 1, difference +1; `misplant` 0, `reverse` -1 | 0; 1, 1 | 17.5, 15.2 min |
| `stradcheck` of K1, K2 | 8 of 8; `wrong_w` 6 of 8, `need2` 4 of 8, `exp_off` 6 of 8 | | cached |
| development root at 1.0125 from the stored root + (3e-5, 1e-5) | converged to the stored root (1.67e-16); R1 4 of 4; `ref_off` 3 of 4, `variant_noop` 3 of 4 | 0; 1, 1 | 7.4 min |
| development root at 1.0126 (a star not in the history) from the cubic start | s = +8.5307e-5 + 0.32165304i, spread 1.31e-10, P1 to P4 4 of 4; `start_far` 3 of 4 | 0; 1 | 7.9 min |
| **root at 1.012575** from the cubic start, then the 11 variants | s = +5.470688369e-5 + 0.321930809859i, spread 1.40e-10, P1, P3, F7, P4 4 of 4 | 0 | 7.7 min |
| box N at 1.012575, plain, `misplant`, `reverse` | count 0, difference +1; `misplant` 0, `reverse` -1 | 0; 1, 1 | 19.7 min |
| box W at 1.012575, plain, `misplant`, `reverse` | count 1, difference +1; `misplant` 0, `reverse` -1 | 0; 1, 1 | 15.6 min |
| `final` (sign, bracket, `stradcheck` of N and W) | L0 to L3 8 of 8; `wrong_w` 6 of 8, `need2` 4 of 8, `exp_off` 6 of 8 | run in the foreground, no rc file | cached |

Each box count is the winding of D times the unit-modulus factor exp(-i Im g) on the box contour, g holomorphic and zero-free in the box. Its winding
equals that of D e^(-g), because e^(Re g) > 0 does not change the argument. A count is quoted only after its plain run, `misplant` (planted zero not
counted) and `reverse` (opposite sign) behaved as declared. The root is the secant alone (scan off, #527's polish route).

## Acceptance

| id | check | result |
|---|---|---|
| A | the planted control passes in the straddling box before any real reading | pass: dev, K1, K2 each difference +1, `misplant` 0, `reverse` -1 (L1) |
| B | root at 1.012575 with a variant spread <= 1e-8; sign of Re s with its bracket | pass: spread 1.40e-10, Re s = +5.4707e-5, bracket (1.0125, 1.012575) |
| C | the count of the straddling box with its planted difference | pass: N 0, W 1, each difference +1, each equal to what the root says (L3) |
| S0, S0b, PN1 to PN4 | star identity and the planted controls of the polish route | pass, every mutation fires |
| L0 to L3, L2b | box logs, continuity (0.45 rad), the principal-branch run breaks the dev box, count as expected | pass at dev, K1, K2, N, W; every mutation fires |
| P1, P3, F7, P4, R1 | root bars, star identity, variants, start distance, stored root at 1.0125 | pass; `start_far`, `variant_noop`, `ref_off` fire |

## Results

| alpha_0 | Re s | Im s | source |
|---|---|---|---|
| 1.0128 | +2.1020e-04 | 0.31931485 | #520, projected D |
| 1.01265 | +1.3569e-04 | 0.32108883 | #527, polished root |
| 1.0126 | +8.5307e-05 | 0.32165304 | development root, this task (not a history node) |
| **1.012575** | **+5.4707e-05** | **0.32193081** | this task |
| 1.0125 | -5.9659e-05 | 0.32274851 | #520, projected D |
| 1.0122 | -8.7513e-04 | 0.32583692 | #520, projected D |

Descriptive, none of it a check, an enclosure or an error bar (printed by `graph/graph_cross538.py`): the line through 1.0125 and
1.012575 has Re s = 0 at alpha_0 = 1.0125391, a Lagrange cubic through 1.0125, 1.012575, 1.0126, 1.01265 at 1.0125363, and #527's
line through 1.0125 and 1.01265 at 1.012546. They agree to 1e-5; the bracket (1.0125, 1.012575) is what the signs leave.

## Limits and discrepancies

1. **A stated expectation missed.** The README, before the run, expected a start miss of order 3e-5 (|s - cubic start|). It was 7.31e-7 at
   1.012575 and 6.35e-7 at 1.0126. The cubic through the four history roots predicts s1 to 7e-7 here. The expectation was a hypothesis,
   not a bar, so no check failed.
2. **N does not hold the root.** Re s = +5.47e-5 at 1.012575 lies outside N, so N's count of 0 shows only that no zero is in
   |Re s| < 1e-6 at this alpha_0. A zero inside N needs a star at the crossing, alpha_0 near 1.012536 to 1.012539 (the estimators above).
   K1 (root right of the cut) and K2 (root left of it) count 1 each, so the construction counts zeros on both sides of the cut. The
   planted zero of N (Re s = -8.5e-7, inside |Re s| < 1e-6) is counted (difference +1), so the box does count a zero that close to the
   cut. No real root has been inside N, so that is shown on the planted zero only.
3. **The factor must be continued through the cut.** `--mutate=principal` (the principal sqrt for k-) gives count -1 with a phase step of
   2.93 rad on the development box that has no zero (continued: count 0, 0.33 rad). The principal k- jumps at Re s = 0, Im s > 1 - w.
4. The SVG was not viewed (headless Firefox failed on rpi5: "Couldn't open video device"); it parses as XML.
5. `final` was run in the foreground, so it has no `done/` file. Its log, `logs/final538.log`, holds the 8 checks.
6. Observation, not tested here: the factor exp(-i Im g) is not holomorphic (it equals e^(-g) e^(Re g)). A contour count reads only the
   argument, so e^(Re g) does not enter it. A first moment of D times the factor does see e^(Re g). That is a candidate for the bias of #527's
   moment (1.1e-4 from the polished root). This task did not compute a moment.
   *(#539: e^(Re g) is part of the cause but overshoots 48 to 456 times; the full factor is exp(Re G − lg + Ĩ). See
   `compact_polar_moment539.md`.)*
7. The continued-sheet zero from 1.0100 to alpha_c = 1.0095759485 (the issue's optional part) was not run.
