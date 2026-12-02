# #512: the growing l = 2 zero s1 below alpha_0 = 1.10 toward the dilute phantom star, and l = 3's upper zero at 1.30

Status words as in AGENTS.md. Everything below is **numerical evidence**; the determinant D is #6's `polar_solver`, shared with #6, #366, #502 and #505.
Output of record: `compact_polar_dilute512_output.txt` (commands at its top). Graph: `compact_polar_dilute512.svg`.
Raw: `negative-mass-raw/I512-rpi5` (commit 12f53cad, content 39766649; its README holds every declaration, written before the run it covers).

## Answer

s1 is a growing oscillatory mode at all 15 stars after the start, from 1.0975 down to 1.0575 (growing at all 8 variants, spread at most 6.6e-10).
Re s rises as alpha_0 falls: 1.4415e-04 at 1.10 to 1.6558e-04 at 1.0575. Im s rises from 0.052831 to 0.086217. There is no bracket of Re s = 0.
The track is **lost at 1.055** (secant not converged at the minimum step 0.0025). It does not reach the dilute star (alpha_c = 1.0095759485), so s1's position there is not known.

A winding2 count with a planted zero finds +1 in the wide box Re [-5e-4, 1.5e-3], Im [0.065, 0.125] at 1.0575, 1.0550 and 1.0525, and +1 in two nested
boxes on 1.0550, the smaller of Re [-1e-4, 5e-4], Im [0.0885, 0.091]. A zero lies there at 1.0550, where the secant failed. The loss looks like the secant's; the count does not show that the zero is the continued s1.

At the dilute star #5's two boxes count 0 again, with #5's own commands and on this task's star. A straight-line extrapolation of s1 (Re 1.9e-4 to 2.2e-4,
Im 0.13 to 0.19) lies inside `n1_l2`. This is not reconciled: see Discrepancies.

l = 3, alpha_0 = 1.30: the upper zero is polished, s = 1.360885e-06 + 0.2587111373i, |D| 1.2e-09, last step 6.5e-15, spread over 8 variants 7.6e-12, growing.

## What ran

Exit codes are the queue's `done/*.rc`; a nonzero code of a control is the declared outcome.

| what | result | rc | wall |
|---|---|---|---|
| own stars 1.09 ... 1.01 and the dilute star (route B) | S1 27 of 27 (21 against #6's rows, 6 against `phantom_family.txt`), build checks 24 of 24 | 0 | |
| planted P4, P4p, P9b, P10p, start110 (dev) | 8 of 8, 9 of 9, 10 of 10, 9 of 9, 6 of 6 | 0 | 4 to 12 min |
| mutation runs of the track, build and needle (dev) | each fires what the README's effects tables name | 0, 1 | up to 19 min |
| `pilot_s1_109` | 7 of 7 | 0 | 4 min 30 |
| `down_s1`, 1.10 to 1.0575 | 15 accepted stars, **lost at 1.055**; 22 of 23 checks (F4 fails) | 0 (report 1) | 1 h 00 |
| 15 CB boxes and `boxcheck` | 15 of 15 | 0 | 5 min each |
| 3 wide loss boxes, 2 small, each with `misplant` | 5 of 5 LB1, LB2 | 0; `misplant` 1 | 5 min each |
| `dil5_*`, `dils_*` (4 boxes, each with `misplant`) | counts 0, 0, 0, 0; `dilute` 6 of 6 | 0; `misplant` 1 | 6 to 13 min each |
| `needle_l3` (l = 3, 1.30) | scan 5 rounds, 238 evaluations, 841 s; secant 8 evaluations; 5 of 5 | 0 | 20 min |
| needle controls (planted real D, cone D) and 4 mutations each | 5 of 5 and 5 of 5; each mutation fires what the README names | 0, 1 | 11 to 19 min |

## Acceptance

| id | check | result |
|---|---|---|
| P4 | planted continuation first | pass, 8 of 8; 9 of 9 with `--predict`; P9b (below 1.10, a break of slope at 1.03) 10 of 10; P10p 9 of 9 |
| F3 | window rule at every accepted step | pass, 15 steps |
| F4 | track reaches its end | **fail**: reached 1.0575 of 1.0095759485, lost at 1.055 (nonconv) |
| F5, F6, F8 | no star given up; star identity; window guard | pass: none given up; dw at most 1.3e-09; 33 attempts all equal |
| F7 | 8 variants at every accepted star | pass at all 15: spread 4.95e-10 to 6.58e-10 (bar 1e-08), class growing |
| P8 | `--predict` start nearer the root than the previous root | pass, worst start_err/move 0.107 at 1.0975 |
| T1' | start root equals #502's (bar 1e-11) | pass, 6.27e-13 |
| S1, build | own stars reproduce #6's rows | 27 of 27; build 24 of 24 |
| B1 | CB boxes: winding +1, plant difference +1 | pass, 15 of 15. Controls on synthetic logs: A 15 of 15, B 11 of 15 (4 fire), C 0 of 15 |
| bracket | a bracket of Re s = 0 with counts, or s1 followed to the dilute star with its position | **neither**: no bracket on [1.0575, 1.10]; the dilute star is not reached |
| B3, B6 | dilute boxes: planted difference 2 and 1, `misplant` fires; #5's counts reproduced | pass, 6 of 6: counts 0, 0 (#5's commands) and 0, 0 (this star) |
| B4 | a box that holds s1 at the dilute star counts at least 1 | **not evaluated**: the track does not reach the dilute star |
| LB1 | loss boxes: integer count, plant +1, `misplant` rc 1 difference 0 | pass, 5 of 5 (3 wide, 2 small); control `fake_lb_B` fires |
| LB2 | the anchor box (1.0575) counts at least 1 | pass, count +1; `anchor_off` fires |
| L3 | upper l = 3 zero at 1.30 polished to the F7 bar | pass: NP-scan 1.19e-12 (bar 1e-8), NP-fit ratios 0.443, 0.107, 0.051, 0.065, 0.063 (bar 0.5), L3-root, L3-box, L3-variants |

## Results

| alpha_0 | Re s | Im s | class | spread over 8 |
|---|---|---|---|---|
| 1.10 | +1.4415e-04 | 0.052830943 | growing | 4.95e-10 |
| 1.09 | +1.4796e-04 | 0.057969182 | growing | 5.17e-10 |
| 1.08 | +1.5234e-04 | 0.064313786 | growing | 5.41e-10 |
| 1.07 | +1.5749e-04 | 0.072374976 | growing | 5.67e-10 |
| 1.06 | +1.6377e-04 | 0.083003014 | growing | 6.29e-10 |
| 1.0575 | +1.6558e-04 | 0.086217093 | growing | 6.58e-10 |

All 15 stars are in the output of record. Re s rises faster toward the low end: -3.8e-4 per unit of alpha_0 between 1.10 and 1.09, -7.2e-4 between 1.06 and 1.0575. Im s rises
from 0.51 to 1.29 per unit over the same steps. Re s stays positive and far from zero (more than 1e-4), so there is no onset below 1.10.

Extrapolation of the lowest stars to the dilute star (graph script; a line or a quadratic through the lowest 5 or 10 stars): Re s = 1.93e-4 to 2.18e-4, Im s = 0.131 to 0.190.
The spread over the fit choices is the only error bar. It is not a result: the extrapolation is as long as the data it uses (0.0479 against 0.0425), and Im s doubles over it.

l = 3 at 1.30, upper zero: s = +1.360885e-06 + 0.2587111373i. D is non-holomorphic and saturating there (the picture of #502's s2); the polish is the scan-and-fit declared in the README,
then #366's secant. The scan estimate and the root agree to 1.2e-12. NP-fit ratio 0.443 in round 1 is under the bar 0.5 by 11 %.

## The loss at 1.055

`down_s1` lost the zero at 1.055 at the minimum step (the second attempt, from 1.0575 with the predicted start, ended at +6.03e-03 + 0.0926i, |D| 4.3e-02, 42 evaluations).
The loss boxes count the zeros of D around the track:

| star | box | count | planted difference | `misplant` |
|---|---|---|---|---|
| 1.0575 (anchor) | wide, Re [-5e-4, 1.5e-3], Im [0.065, 0.125] | +1 | +1 | rc 1, difference 0 |
| 1.0550 | wide | +1 | +1 | rc 1, difference 0 |
| 1.0525 | wide | +1 | +1 | rc 1, difference 0 |
| 1.0550 | `ln1`, Re [-3e-4, 7e-4], Im [0.085, 0.095] | +1 | +1 | rc 1, difference 0 |
| 1.0550 | `ln2`, Re [-1e-4, 5e-4], Im [0.0885, 0.091] | +1 | +1 | rc 1, difference 0 |

Reading by the rules written before the counts (README, part 3 and amendment 8): the count is unchanged from the anchor at 1.0550 and 1.0525, and a net +1 lies in `ln2` at 1.0550.
`ln2` holds the extrapolated s1 of 1.7e-4 + 0.090i. A winding count does not exclude a cancelling pair, and it does not show that the zero is the continued s1. The `ln` boxes were added
after the two wide counts were read (amendment 8 supersedes the rule "no sub-box run"); their placement came from the extrapolation, not from any `ln` count.

Observation, not explained: the failed secant ends at 1.0700, 1.0650, 1.0600 and the first attempt at 1.0550 all lie near -8.7e-03 + 0.118i (Re -8.62e-3, -8.67e-3, -8.68e-3,
-8.76e-3; Im 0.1170, 0.1181, 0.1185, 0.1185; |D| 8.4e-4 to 3.6e-3), outside the converged bars. No box has been placed there.

## Discrepancies and open points

- F4 of `down_s1` fails. No bar, step or HMIN was changed after reading it.
- **#5's counts against the extrapolation.** `n1_l2` (Re 1e-4 to 0.1, symmetric Im to +-0.23) and `n3_l2` (Re -1e-3 to 1e-4, Im 0.01 to 0.23) count 0 at the dilute star in both runs; the planted differences
  (2 and 1) and the `misplant` runs are as they should be. Together the boxes cover Re -1e-3 to 0.1, Im 0.01 to 0.23. The extrapolated s1 (Re 1.9e-4 to 2.2e-4, Im 0.13 to 0.19, inside the window
  limit 0.88 (1 - w) = 0.211) lies inside `n1_l2`. Either the extrapolation fails (s1 leaves the region or ends between 1.0575 and 1.0096), or a count misses a zero. B4 could not be evaluated;
  nothing here decides which.
- The ln boxes break the README's rule 3 (no sub-box run), declared as amendment 8 after the two wide counts were read and before any `ln` log. The rule restricted cost, not a check.
- `fake_lb_{A,B,C}` after the edit that added the `ln` boxes: the text of the output changed (check names `lb_a<star>`, box ranges printed). After removing those two changes the PASS and FAIL lines and counts are identical
  (README, amendment 8, observed). The README's first wording ("identical byte for byte") was too strong and is corrected there.
- **Text that this does not support.** `compact_polar.md` line 22 ("No growing polar mode at l = 2, 3 for compact phantom stars up to |2m/r| = 0.38"), the proposed `RESULTS.md` bullet at line 186
  ("no growing mode on gamma in [1e-3, 300]", applied at `phase2/RESULTS.md` line 117) and the Paper II paragraph at line 194 ("again show no growing mode") say "no growing mode" for compact stars at 1.10, 1.20, 1.30.
  s1 is growing at every star of this task (to 1.0575) and #505's. The statements stand for real gamma only, as the scans were real. `phase2/RESULTS.md` line 111 (no growing mode for the dilute phantom star, omega = 0.7603)
  is not contradicted: #5's boxes and this task's two boxes at the dilute star count 0. #505's update block (line 282) already withdraws the compact statement at 1.10, 1.20, 1.30. Not edited.
- Every accepted star took 8 to 27 secant evaluations; the failed attempts ran to the cap of 42. No star hit the 7200 s limit (F5).
- `data_graphs.py` `host_specs()` returns "" on this aarch64 board; the graph script reads `/proc/device-tree/model`, the vendored copy is unchanged.
- Every number rests on one determinant, #6's `polar_solver`. The winding2 counts share D but not the secant. #501 (an independent code) is the check this needs.

## Proposed text (not applied)

For `compact_polar.md`, after the #505 update:

> *Update from #512 (numerical evidence, same solver; `compact_polar_dilute512.md`):* s₁ is followed from α₀ = 1.10 down to 1.0575 (15 stars after the start). It is growing at
> all 8 variants at every star (spread ≤ 6.6×10⁻¹⁰): Re s rises from 1.44×10⁻⁴ at 1.10 to 1.66×10⁻⁴ at 1.0575, Im s from 0.0528 to 0.0862. A winding2 count with a planted zero
> finds +1 in the box around s₁ at each of the 15 stars (`misplant` fails it). The track is lost at 1.055 (secant, at the minimum step); boxes at 1.0575, 1.0550 and 1.0525 count +1 and a box
> of width 6×10⁻⁴ in Re s and 2.5×10⁻³ in Im s at 1.0550 holds a zero, so the loss looks like the secant's. The dilute star (α₀ = 1.00958) is not reached. #5's two boxes at the dilute star count 0
> again (#5's commands, and this task's star); a line through the lowest stars puts s₁ at Re s ≈ 2×10⁻⁴, Im s ≈ 0.13 to 0.19, inside one of them, so the extrapolation fails or s₁ leaves
> before the dilute star; this is not decided. At ℓ = 3, α₀ = 1.30, the upper zero is polished, s = 1.3609×10⁻⁶ + 0.258711 i (|D| 1.2×10⁻⁹, spread over 8 variants 7.6×10⁻¹², growing).

## Recommended tasks

1. **Restart s1 at 1.055 and continue to the dilute star.** What: polish the zero in `ln2` at 1.0550 (the scan-and-fit of the l = 3 needle is the model if D is saturating there), then continue the track with `--predict`, boxes at every star.
   Why: the zero is there at 1.0550, and the dilute star's position of s1 decides the disagreement with #5. Acceptance: a planted restart passes first; the root at 1.0550 meets the F7 bars; F3 to F8 at every star; the end is the dilute star
   with its s1, or the star where it is lost with a box count; each star with no root after 2 h is given up and recorded. Depends on: this branch's script.
2. **Reconcile with #5.** What: if the track reaches the dilute star inside `n1_l2`, find why that box counts 0 (box edge phase steps, the planted pair, a pole cancelling); if s1 leaves, show where (a box sweep over Re -1e-2 to 0.1, Im 0.01 to 0.23).
   Why: both runs of #5's boxes agree, and they disagree with the extrapolation. Acceptance: the planted check passes first; the count and the position agree, or the disagreement is reported. Depends on: 1 for the first branch.
3. **Look at -8.7e-3 + 0.118i.** What: a winding2 box around it at 1.0550 and 1.0700 (planted first). Why: four failed secants end there; a zero, a pole or a plateau changes what the track's failures mean. Acceptance: the count and its sign; the box not moved after the count is seen. Depends on: none.
4. **Follow the l = 3 upper zero.** What: the same continuation for the zero at 1.360885e-6 + 0.2587i (1.30) down to 1.10 and up. Why: a second growing mode with Re s 1.4e-6, the smallest of the zeros found. Acceptance: a planted l = 3 P4 first; the scan-and-fit polish costs about 20 min a star (841 s scan, 25 s secant, 8 variants), so a step of 0.05 or larger. Depends on: none.
5. **Going above 1.51 stays open** (#505's task 1, the cost jump at 1.52).

## Files

`compact_polar_dilute512.py` (stars, `track` with `--predict`, planted P4 to P10, `needle`, `boxes`, `boxcheck`, `lossbox`, `lbjobs`, `dilute`, `report`), `compact_polar_dilute512_graph.py` and `.svg`,
`compact_polar_dilute512_output.txt`, this note. Imports `compact_polar_onset505.py`, `compact_polar_track502_fine.py`, `compact_polar_track502.py`, `compact_polar.py` and `compact_polar_zero366.py` unchanged. The raw folder also holds
`scripts/make_output512.sh`, which writes the output of record, `scripts/launch_I512.sh` and the job lists in `lists/`.
