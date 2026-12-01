# #505: the growing l = 2 zero s1 of the compact phantom star on alpha_0 in [1.10, 1.51], and l = 3 near the axis at 1.30

Status words as in AGENTS.md. Everything below is **numerical evidence**; the determinant D is #6's `polar_solver`, shared with #6, #366 and #502.
Output of record: `compact_polar_onset505_output.txt` (commands at its top). Graph: `compact_polar_onset505.svg`.
Raw: `negative-mass-raw/I505-rpi5` (commit 5aca1551; its README holds every declaration, written before the run it covers).

## Answer

s1 is a growing oscillatory mode at all 59 stars of [1.10, 1.51] (class growing at all 8 variants), and Re s stays positive on the whole
interval: it rises from 5.41e-05 at 1.51 to 9.93e-05 at 1.30, 1.09e-04 at 1.25 and 1.44e-04 at 1.10. There is no bracket of Re s = 0 on
[1.10, 1.51], so the onset is not located; above 1.51 one D evaluation costs 145 to 340 s and the up track was given up at 1.56.
At l = 3, alpha_0 = 1.30, winding2 gives N = 2 zeros in Re s in [-1e-3, 1e-3], Im s in [0.005, 0.3] (planted check passes, `misplant` fires);
the lower one, 4.18e-05 + 0.0397i, is polished and growing, the upper one (Im s about 0.259) is not polished.

## What ran

Exit codes are the queue's `done/*.rc`; a nonzero code of a control is the declared outcome.

| what | result | rc | wall |
|---|---|---|---|
| P4 planted through the new code (`P4_record`) | 8 of 8; with `--predict` 9 of 9; `predict_sign` fires P8 only (7 of 8) | 0, 0, 0 (the last report 1) | minutes |
| P5, P6, P7 and 9 mutation runs (dev) | P5b 7 of 7, P6 7 of 7, P7c passes F9; each mutation fires what part 2a/2b of the README names | 0, 0, 0; P7, P7b rc 1 (failed designs, kept) | |
| own stars (`stars505_a`, `S1_stars`) | S1 34 of 34 (21 against #6's rows, 13 against `phantom_family.txt`) | 0, 0 | |
| `pilot_a1.24` | T1' 1.7e-14; root at 1.24, 47 s | 0 | 74 s |
| l = 3 at 1.30 (`l3_a1.30_N`, `_misplant`, polish, halves) | N = 2; lower zero polished; upper not (L3-root FAIL) | count 0, `misplant` 1 (control); polish `l3_lo` 0, `l3_hi` 1; halves 0, their `misplant` 1 | about 45 min |
| `down_s1`, 1.25 to 1.10 | 22 stars, **lost at 1.1625** (F4 fails, 27 of 28) | 0 (report 1) | 2 h 51 |
| `diag_lost_s1_a1.1625_CB` (probe L1) | winding +1, plant passes: a zero is in the box | 0 | 6 min |
| `down2_s1`, 1.165 to 1.10 with `--predict` | **reaches 1.10**, 19 of 19 | 0 | 1 h 03 |
| `up1_s1`, 1.30 to 1.51 | 22 stars, no rejection, 28 of 28 | 0 | 3 h 33 |
| `up2_s1`, 1.51 up, step 0.05 | **given up at 1.56** (F4, F5 fail, 5 of 7) | 0 (report 1) | 2 h 16 |
| 53 CB boxes (21 + 11 + 21) and `boxcheck` | 53 of 53 | 0 | 5 to 10 min each |
| B2 dev run on the pilot's 1.24 star, with and without `box_swap` | 3 of 3; with the mutation 1 of 3 | 0; 1 | |

## Acceptance

| id | check | result |
|---|---|---|
| P4 | planted zero through the continuation, first | pass, 8 of 8 (sequence 1.30 ... 1.25, one rejection 1.28 to 1.27, bracket (1.275, 1.28), error 0.0e+00); 9 of 9 with `--predict` |
| F1, F2 | P4 sequence and bracket | pass |
| F3 | window rule at every accepted step | pass: 21 + 11 + 21 steps, 0 for `up2` |
| F4 | track reaches its end | `down_s1` **fail** (1.165, lost at 1.1625); `down2_s1` pass (1.10); `up1_s1` pass (1.51); `up2_s1` **fail** (1.51 of 2.00) |
| F5 | no star given up at the limit | pass, except `up2_s1` **fail** (given up at 1.56 after 7200 s, |D| 3.5e-3, 28 evaluations) |
| F6, F8 | star identity; window guard | pass on all four tracks (dw at most 9.3e-10) |
| F7 | 8 variants at every accepted star | pass at every accepted star: spread 1.3e-10 ... 4.95e-10 (bar 1e-8), class growing |
| F9 | a plant outside the per-star window is not accepted | pass (P7 at 1.50, status window) |
| P8 | with `--predict`, the start is nearer the root than the previous root | pass: `down2_s1` worst start_err/move 0.114 at 1.14; dev P4 0.933; `predict_sign` fails it (2.000) |
| T1' | the start root equals #502's (bar 1e-11) | pass: 1.7e-14, 5.3e-14, 1.33e-14, **8.85e-12** (`up2`, within a factor 1.13 of the bar) |
| S1 | own stars reproduce #6's rows | 34 of 34 |
| B1 | CB boxes: winding +1, plant difference +1 | 53 of 53 (21 + 11 + 21) |
| B2 | SB boxes at a bracket | no bracket, so none of record; dev star at 1.24: 3 of 3, `box_swap` fires both SB lines (1 of 3, rc 1) |
| bracket | a bracket of Re s = 0 with counts on both sides, or its stated absence | **absent on [1.10, 1.51]**; nothing is known outside |
| L3 | N from a box with a passing plant and a firing `misplant` | pass: N = +2.0000, plant difference +1.0000 (rc 0); `misplant` difference +0.0000 (rc 1) |
| L3-halves | the lower zero's side | pass: R = +1.0000, L = +0.0000 (box Im s in [0.005, 0.1]), both `misplant` rc 1 |
| L3-root, L3-variants | the zeros polished to the bars | lower pass (|D| 8.9e-12, spread 1.88e-10); upper **fail** (|D| 7.6e-3, last step 6.4e-5) |

## Results

| alpha_0 | Re s | Im s | class | spread over 8 |
|---|---|---|---|---|
| 1.10 | +1.4415e-04 | 0.052830943 | growing | 4.9e-10 |
| 1.15 | +1.2981e-04 | 0.036884276 | growing | 4.1e-10 |
| 1.20 | +1.1894e-04 | 0.028377056 | growing | 3.4e-10 |
| 1.25 | +1.0906e-04 | 0.022935144 | growing | 2.9e-10 |
| 1.30 | +9.9268e-05 | 0.019068073 | growing | 2.5e-10 |
| 1.35 | +8.9175e-05 | 0.016121986 | growing | 2.1e-10 |
| 1.40 | +7.8646e-05 | 0.013761712 | growing | 1.8e-10 |
| 1.45 | +6.7693e-05 | 0.011795579 | growing | 1.6e-10 |
| 1.50 | +5.6425e-05 | 0.010104054 | growing | 1.4e-10 |
| 1.51 | +5.4149e-05 | 0.009791139 | growing | 1.3e-10 |

All 59 stars are in the output of record. Re s falls monotonically as alpha_0 rises; its slope is -3.5e-4 per unit near 1.10, -2.0e-4
near 1.25 and -2.3e-4 near 1.50, so it is not constant.

Extrapolation of the top of the range (the graph script; four fit choices, a line or a quadratic through the highest stars of `up1`): Re s = 0
at alpha_0 = 1.73 to 1.75, a zero of Im s at 1.79 to 1.81 (the quadratics have none). The spread over the fit choices is the only error bar.
It is not a result: the slope is not constant, and nothing above 1.51 has been computed.

l = 3 at 1.30: lower zero s = +4.180443e-05 + 0.039693i (growing at all 8 variants, spread 1.88e-10); upper zero at Im s about 0.2587 with
|D| = 7.6e-3 on a plateau (the box minimum on the contour is 7.4e-3), the picture of s2 (#502). N = 2 is a winding number.

## The loss at 1.1625

`down_s1` lost the zero at 1.1625 (window rule, step 0.0025). Probe L1 puts a box at 1.1625 around the last root and its extrapolation: winding
+1, plant passing, so the zero is there and the secant failed. `down2_s1` starts each secant at the linear extrapolation of the last two roots
(`--predict`) and passes 1.1625 and every star to 1.10, each with a box at winding +1. It still has four rejected steps (nonconv at 1.13, 1.12,
1.11, 1.10, each halved once): the predictor widens the basin without removing the halving. Reading, not shown: the basin of s1 shrinks toward
lower alpha_0. F4 of `down_s1` stays failed.

## Discrepancies and open points

- `down_s1` F4 fails and `up2_s1` F4 and F5 fail. No bar, step or HMIN was changed after reading them; the follow-ups are tasks below.
- The cost of one D evaluation jumps from 5.2 s at 1.51 to 324 s at 1.52 (repeated: 339 s) and stays at 145 to 340 s above, while r_m is smooth
  (66.9 at 1.51, 67.6 at 1.52, 69.6 at 1.55). The cause is not found; it sets the reach of the up track.
- **Text in `compact_polar.md` that this does not support.** The proposed `RESULTS.md` bullet (line 186) says "no growing mode on gamma in
  [1e-3, 300]" at alpha_0 = 1.10, 1.20, 1.30. #366's update already withdrew "no growing polar mode" at 1.30. s1 is growing at 1.10 and 1.20
  too (Re s 1.44e-4 and 1.19e-4), so the statement does not stand for complex s at any star of [1.10, 1.51]. The real-axis scans stand
  (`RESULTS.md` section 7 already says "real gamma only"). Not edited.
- The upper l = 3 zero is not polished (L3-root fails), so the lower zero is the only l = 3 zero whose root and side are established. A winding
  number counts zeros minus poles; the needle picture (D = c (s - z) / (s - p)) admits a pole near a zero, and N = 2 does not exclude one.
- B2 (side boxes) was exercised only on the dev star, because no real track has a bracket.
- Part 2a of the README said each mutation fires "the checks of the table and no other"; three fire more (erratum in the README, table of
  part 2b). The first P5 design, P7 designs 1 and 2 and `diag_timeD_b` (rc 127, a `cd` in the nice command) failed and are kept.
- `data_graphs.py` `host_specs()` returns "" on this aarch64 board; the graph script reads `/proc/device-tree/model`, the vendored copy is unchanged.
- Every number rests on one determinant, #6's `polar_solver`. The winding2 counts share D but not the secant.

## Proposed text (not applied)

For `compact_polar.md`, after the #502 update:

> *Update from #505 (numerical evidence, same solver; `compact_polar_onset505.md`):* s₁ is followed on α₀ ∈ [1.10, 1.51] (59 stars; at the 53
> stars of this task a winding2 count with a planted zero finds exactly one zero in the box around it). It is a growing oscillatory mode at every
> star, growing at all 8 variants (spread ≤ 5.0×10⁻¹⁰): Re s is 1.44×10⁻⁴ at 1.10, 1.09×10⁻⁴ at 1.25, 9.93×10⁻⁵ at 1.30 and 5.41×10⁻⁵ at 1.51,
> Im s falls from 0.0528 to 0.0098. Re s does not change sign on this interval, so the onset is not located; above 1.51 one D evaluation takes
> 145 to 340 s and the track was given up at 1.56. A line through the top stars reaches Re s = 0 near α₀ = 1.75; that is an extrapolation of a
> slope that is not constant. The statement "no growing polar mode" does not stand at 1.10, 1.20 or 1.30 for complex s; the real-axis scans stand.
> At ℓ = 3, α₀ = 1.30, winding2 finds N = 2 zeros in Re s ∈ [−10⁻³, 10⁻³], Im s ∈ [0.005, 0.3] (planted check passes, `misplant` fails it); the
> lower, s = 4.18×10⁻⁵ + 0.0397 i, is polished and growing, the upper (Im s ≈ 0.259) is not polished.

## Recommended tasks

1. **Continue s1 above 1.51.** What: find what makes a D evaluation cost 5 s at 1.51 and 324 s at 1.52 (time D at 1.510, 1.515, 1.520 with the
   Zerilli start and r_m recorded), then continue from 1.51 with step 0.01 or less. Why: the extrapolation puts Re s = 0 about 0.22 above the
   reach, and nothing above 1.51 is known. Acceptance: the planted P6 passes first; the jump is located to 0.005 in alpha_0 and either
   explained or recorded as unexplained; F3 to F7 at every star; a bracket of Re s = 0 with a winding2 count on each side if |Re s| >= 1e-5, or
   the stated absence over the range reached; a star with no root after 2 h is given up and recorded. Depends on: this branch's script.
2. **Follow the l = 3 zero.** What: the same continuation and boxes for the lower l = 3 zero (4.18e-5 + 0.0397i at 1.30) down to 1.10 and up to
   1.51. Why: it is a second growing mode, its Re s is 2.4 times smaller than s1's, and it may reach Re s = 0 sooner. Acceptance: a planted l = 3
   P4 passes first; F3 to F8 at every star; a bracket or its stated absence; boxes at every star. Depends on: none.
3. **Polish the upper l = 3 zero, or show it is a needle.** What: scan D at 1e-7 to 1e-5 around 1.2e-6 + 0.2587i; fit D = c (s - z) / (s - p)
   to a planted needle first; count poles and zeros separately in the l = 3 box. Why: N = 2 rests on a winding number and one zero is not
   polished. Acceptance: the planted needle recovered to 1e-9 through the same fit; the zero polished to |D| <= 1e-8 or the failure stated; a
   count of zeros that excludes poles. Depends on: #506's method for s2.
4. **An independent code for s1.** What: a determinant with no shared machinery with `polar_solver`, run at alpha_0 = 1.10, 1.30 and 1.51.
   Why: every number here, and #366's s1, is one solver's. Acceptance: a planted zero recovered first; Re s and Im s at the three stars agree
   with this table to 1e-3 relative, or the disagreement is reported with both sets. Depends on: none.

## Files

`compact_polar_onset505.py` (tracks, `--predict`, P4 to P8, l = 3, boxes), `compact_polar_onset505_graph.py` and `.svg`,
`compact_polar_onset505_output.txt`, this note. Imports `compact_polar_track502_fine.py`, `compact_polar_track502.py`,
`compact_polar.py` and `compact_polar_zero366.py` unchanged. The raw folder also holds `scripts/make_output505.sh`, which writes the output of record.
