# #532: #501's l = 3 zeros by the contour first moment and in extended precision

Status words: *numerical evidence* throughout. Nothing here is proved or certified. Proposed text only; no other file
was changed (`indep_polar501.py` and the #501, #528, #531 scripts are unmodified). Every number below is in
`indep_moment532_output.txt`, produced by `indep_moment532_record.py --stage all` from the logs of negative-mass-raw
`I532-rpi5` (README there: every check, bar and `--mutate=` written before the runs; the P1c continuation was declared
after the P1 logs were read and is reported next to P1, not in the gate).

## Result

The planted gate is NOT MET: 1 of 6 cells (s_3a, s_3b at L = 70, 80, 90) is within 1e-6 of #6's zero with Newton
converged. Part 3 (the real l = 3 zeros at alpha_0 = 1.30) did not run.

| check | outcome |
|---|---|
| S1, synthetic first moment returns the planted zero | met, 4.06e-16; all five mutations fire |
| P1, planted zeros within 1e-6 of #6 at L = 70, 80, 90 | NOT MET, 1 of 6 cells (s_3a, L = 70: 9.20e-07) |
| P1s, offsets shrink with L | NOT MET (s_3a 9.2e-07, 1.88e-06, unconverged; s_3b 1.46e-04, unconverged, unconverged) |
| `qsign`, `ell` move the zero | met, 8.97e-06 and 5.47e-03 at (60, 541) |
| D1, double Newton does not converge at (70, 631) | met on the faithful background, raw and equilibrated |
| M1, double contour moment | NOT MET: control 2.9e-06 off, all six planted cells fail mu0 and position |

The faithful background is the same `own_star(0.853087, 8 pi, 0, 0)` solved to R = 130 (R = 150 for the replicate).
#501's stored R = 60 star carries a boundary layer that decays inward as exp(-2 k (R - r)), k = 0.5217687, and has no
background beyond r = 60, so every mini cell at L > 60 in #528 and #531 ran on a wrong background. The Yukawa
exterior (`ExtBG`) is not accurate enough either (C0). F187 of #531 is therefore not established at L > 60 for the
reason it gives. With the faithful background the double Newton still does not converge at (70, 631), and a binary128
residual with the double LU as preconditioner converges for s_3a at (70, 631), (80, 721) and their replicates.

## Binary128 cells

s_3a, start 0.1335 i, `--nref 4`, #6's s_3a = -1.0623e-07 + 0.133217383804 i.

| (L, N) | background | converged | offset from #6 |
|---|---|---|---|
| (60, 541) | R130 | yes, 6 its | 5.91e-06 |
| (70, 631) | R130 | yes, 6 its | 9.20e-07 |
| (70, 631) | R150 | yes, 6 its | 4.20e-07 |
| (70, 691) | R130 | yes, 6 its | 4.85e-07 |
| (80, 721) | R130 | yes, 7 its | 1.88e-06 |
| (80, 721) | R150 | yes, 8 its | 5.89e-06 |
| (80, 661) | R130 | yes, 7 its | 1.76e-06 |
| (80, 801) | R130 | yes, 8 its | 5.18e-06 |
| (90, 811) | R130 | no (60 its) | 7.63e-05, an iterate |

s_3b: (70, 631) converges 1.46e-04 from #6's. (80, 721) does not converge from 0.1385 i; started from the L = 70 zero
it converges to 3.86e-05 + 0.1381733 i (P1c). (90, 811) does not converge from either start. s_3a at (90, 811) does
not converge from 0.1335 i or from its L = 80 zero (P1c, an iterate 8.45e-03 off).

The *error bar* of an L is a spread over replicates (background R130 against R150, N changed by about 10 %), not a
rigorous enclosure: S(70) = 5.1e-07 over 3 zeros, S(80) = 4.13e-06 over 4. The truncation-aware reading (P1t, declared
as an extra: the bar is S(L) plus the L = 60 offset scaled by 8^(-(L - 60) / 10)) is met for s_3a at L = 70 and 80 and
for s_3b at L = 70 (its bar is twice #6's own L = 50 offset 1.46e-03 scaled by 0.374^((L - 50) / 10)), not for s_3a at
L = 90 or s_3b at L = 80, 90 (unconverged).

## Why the zero is hard to locate

At the binary128 zero of R130 the scaled double M has sigma_min = 8.6e-17 sigma_1, the rounding floor. The next
singular values are 2.4e-06, 1.7e-06, 1.2e-06 sigma_1 at L = 60, 70, 80. The slope of sigma_min along s is
|u^H M' z| = 6.6e-12, 9.0e-14, 7.9e-16 (R1), against |M' z| = 0.95. Values below about 1e-11 are at the noise of a
double SVD, so only the trend (a factor of 70 to 110 per 10 in L) is read. A change of M by eps then moves the zero by
about eps over that slope: R130 against R150 (about 1e-11 apart in the metric arrays) and N changes of 10 % move the
zero by 5e-07 to 4e-06, not monotonically. A scan of the equilibrated double M at (60, 541) (R2) gives
sigma_min = 7.3e-15 and 6.3e-15 at d = +1e-3 and -1e-3 along Re s, at the double floor; it is 4.6e-13 and 1.3e-13 at
+-1e-2 and 5.4e-06 and 3.6e-07 at +-1e-1. The constant slope of 6.6e-12 is read only for d up to about 1e-3; beyond
that sigma_min grows faster than linearly along Re s, and along Im s it returns to the floor at +1e-2 and +1e-1 (s_3b
lies 5e-3 above s_3a, so the Im s scan is not a clean slope). The gate of 1e-6 sits at or below the replicate spread
from L = 80, and #6's reference has its own unknown error (own background and discretization).

## Proposed text for #531's F187 (not applied)

"At L > 60 the cells of #528 and #531 ran on the mini star solved to R = 60 with the Yukawa outer condition, which
carries a boundary layer and has no background beyond r = 60. On the same star solved to R = 130, the double Newton at
(70, 631) still does not converge (last steps 2.9e-06 raw, 1.6e-06 equilibrated), and a binary128 residual with the
double LU converges to 9.20e-07 from #6's s_3a. The double-precision floor attribution holds at (70, 631); the wrong
background was an independent error."

## Recommended tasks

1. **Why u^H M' z is 1e-12.** Find the structure that makes the left null direction nearly stationary in s (a
   scale of 1e-12 to 1e-16 against |M' z| of 0.95), for instance whether the Robin and Zerilli rows carry it (a
   hypothesis, not tested). Why: the zero shifts by eps over this slope, so the structure sets every error bar.
   Criteria: a reformulation (or a scaling of the rows) that raises the slope by at least 1e3 at (70, 631) with the
   located zero unchanged; planted truth first. Dependencies: none.
2. **A background good to 1e-13.** Solve the mini star so that R130 and R150 agree to 1e-13 in A, B, u, F2 (the tol
   1e-12 attempt failed on mesh nodes). Why: 1e-11 in the metric moves the zero by 5e-07 to 4e-06. Criteria: the
   replicate spread S(80) falls below 1e-6 on the same grids. Dependencies: none.
3. **Check #6's reference.** Recompute #6's s_3a and s_3b on the faithful background and an L ladder, with the
   replicate spread as the error bar. Why: the 1e-6 gate compares to a reference of unknown accuracy. Criteria: the
   reference with a spread, and a gate stated against it. Dependencies: task 2 for the bar.
4. **An l = 3 count that needs no zero location.** Decide whether the argument-principle count at l = 3 can be done
   with a binary128 determinant phase, or must wait for tasks 1 and 2. Why: part 3 needs a count at alpha_0 = 1.30 and
   the double moment fails here (M1). Criteria: the planted count returns the right number on the mini star at
   L = 70, 80 with the offset bar of task 3. Cost of a binary128 dense LU at n = 4417 is not measured. Dependencies:
   tasks 1 to 3.
