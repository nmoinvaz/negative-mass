# #531: equilibrated bordered Newton at L >= 70 and the planted l = 3 check of #501's solver

Status words: *numerical evidence* throughout. Nothing is proved or certified. Proposed text only; none of it is applied
to a paper. The solver change is the option `Problem.solve(..., equil=True)` (`--equil` in `indep_polar501.py`); the
default path is bit-identical to main 2452c44. Verdicts below are in `indep_polar501_ell3_output.txt`, produced by
`indep_polar501_ell3_record.py` from the logs of negative-mass-raw `I531-rpi5`. The diagnostics (`diag_border`,
`diag_scan`) and the D-ladder are not in that output: their numbers are in the raw README, from the scripts in its
`scripts/` and the logs in `logs/dev` and `logs/real`. Every check, bar and `--mutate=` was written in that README before
the runs of record. The D-ladder was declared after P1 failed and before it ran, and has no bar.

*Correction from #532 (`indep_moment532.md`).* At L > 60 the cells of #528 and of this task ran on the mini star solved to R = 60
with the Yukawa outer condition, which carries a boundary layer and has no background beyond r = 60 (the spline's last cubic
continues: u(70) = −2.947 against −0.528). On the same star solved to R = 130 the double Newton at (70, 631) still does not
converge (last steps 2.9×10⁻⁶ raw, 1.6×10⁻⁶ equilibrated), and a binary128 residual with the double LU converges to 9.20×10⁻⁷
from #6's s_3a. The double-precision floor attribution below holds at (70, 631); the wrong background was an independent error.

## Result

The planted l = 3 check is **not met**. The equilibrated solve converges at none of the six cells (s_3a and s_3b of the
mini boson star at L = 70, 80, 90, N = 9 L + 1). The raw solve does not converge either, as in #528. Part 3 (the real
l = 3 zeros at alpha_0 = 1.30 and the narrow l = 3 box count) did not run, by the declared gate. Equilibration changes
nothing at L = 70, 80, 90: both solves end at the same place. The equilibrated solve already fails at L = 62.

| id | check | verdict |
|---|---|---|
| B1 | default path equals main 2452c44 (mini l = 2 at (40, 161), t10 l = 2 at (50, 451)) | met; `equil` mutation differs |
| B2 | counter at #528's C1, (50, 451) and (60, 541): COUNT and LUCHECK lines and csv identical | met; `--mutate omega` differs |
| E1 | equilibrated vs raw solve, mini l = 3 at (50, 441), bar 1e-8 | met: s_3a 1.75e-10, s_3b 1.18e-9 |
| P1 | equilibrated, six cells: converged, within 1e-6 of #6's zero, offset falls with L | **not met**, 0 of 6 converge |
| P2 | raw, same six cells: no start converges | met (as #528) |
| gate | P1 met for both zeros at all three L | **not met** |

P1 and P2, 30 iterations each; the offset is the distance of the last iterate from #6's zero. The iterates did not
converge, so an offset is the position of a wandering iterate and not a zero:

| zero | L | N | equilibrated: last step, offset | raw: last step, offset |
|---|---|---|---|---|
| s_3a | 70 | 631 | 5.4e-8, 1.05e-3 | 4.5e-7, 1.05e-3 |
| s_3a | 80 | 721 | 1.6e-6, 4.02e-4 | 2.5e-6, 4.02e-4 |
| s_3a | 90 | 811 | 2.4e-6, 3.78e-5 | 4.0e-6, 3.97e-5 |
| s_3b | 70 | 631 | 2.5e-6, 4.64e-3 | 2.6e-7, 4.64e-3 |
| s_3b | 80 | 721 | 7.5e-6, 2.71e-3 | 1.1e-5, 2.71e-3 |
| s_3b | 90 | 811 | 1.7e-5, 1.01e-3 | 2.5e-5, 1.03e-3 |

D-ladder (equilibrated, mini l = 3, start 0.1335j, reference #6's s_3a): between #528's L = 60 and L = 70.

| L | N | last step | offset from #6 |
|---|---|---|---|
| 60 (#528, raw) | 541 | converged, noise 1e-8 | 5.85e-6 |
| 62 | 559 | 2.1e-7, not converged | 4.57e-4 |
| 64 | 577 | 1.4e-7, not converged | 1.28e-3 |
| 66 | 595 | 2.5e-7, not converged | 2.08e-3 |
| 68 | 613 | 9.5e-8, not converged | 2.38e-3 |

No cell above L = 60 has both a converged solve and an offset below 1e-6.

## Why equilibration does not help

#528's D8 attributed the stall at L >= 70 to the conditioning of the raw collocation matrix, sigma_(n-1)/sigma_1 =
1.9e-13 to 1.6e-15. After equilibration that ratio is 4.5e-7 at (70, 631), and Newton still stalls. The development
diagnostics at (70, 631) point elsewhere:

- The smallest singular value of the equilibrated M(s), the one that vanishes at the zero, is at the rounding floor:
  sigma_n/sigma_1 = 2e-17 to 3e-17 (sigma_n below 1e-15 absolute, sigma_1 = 44) at every point of the band |Re s| <=
  1e-3, -1e-3 <= Im s - 0.1332 <= +1e-2. It is the same value 1e-3 from #6's zero and 1e-5 from it.
- The next one, sigma_(n-1)/sigma_1, stays at 4.3e-7 to 4.7e-7 over the band. The gap is wide; the zero is not hidden
  by a second small value.
- The eigenvalue slope |u^H M' y| is 5.8e-13 against |M' y| = 8.9e-2, so M(s) changes along its null direction by
  about 1e-12 per unit s. The determinant's zero is numerically flat in double precision over a band wider than the
  Newton noise at L = 60 (1e-8).
- The bordered matrix has sigma_min/sigma_1 = 5.2e-15, below LAPACK's rcond threshold (1.6e-16 in the warning).
- The Riccati tolerance is not the cause: the outgoing log-derivative changes by 4.7e-14 (relative) between rtol 1e-11
  and 1e-13.

The reading: at L >= 70 the mini star's l = 3 modes (Yukawa tails, kq of 0.165 and 0.132 per #528) have a null vector
whose effect on the rows is below double rounding, so no rescaling of the same matrix can place the zero. The cause is
numerical evidence from one (L, N) cell (70, 631); the ladder shows the stall from L = 62 but its cells were not
scanned. It was not tested in higher precision.

## Proposed text for Paper II's compact-star paragraph (not applied)

> The independent solver's bordered Newton iteration was also run after row and column equilibration of the
> collocation matrix. It reproduces the raw zeros of the mini boson star's l = 3 modes at (L, N) = (50, 441) to 1.8e-10
> and 1.2e-9 and changes nothing at L = 70, 80 and 90, where neither version converges: at L = 70 the smallest
> singular value of the matrix is at the double-precision rounding floor over a band of about 1e-3 in s. The planted
> l = 3 check was therefore not met, and no l = 3 zero of the compact star is claimed from this solver.

## What this does and does not show

- E1 shows that the equilibrated and raw solves agree where both converge, at one cell (50, 441) for two zeros. It does
  not show they agree elsewhere.
- B1 and B2 show the default path and #528's counter are unchanged, by `==` on s, history and z and by identical COUNT,
  LUCHECK and csv. They do not test the option.
- P1 and P2 show that neither solve converges at L = 70, 80, 90 and the D-ladder that this starts at L = 62. They do not
  show the continuum zero is absent or the discretization wrong; the offsets are of unconverged iterates.
- The flat-singular-value reading is evidence from the diagnostics at (70, 631). The diagnostics have no bar and no
  planted control.
- The checks share `Problem.assemble` and the background snapshots with the solver under test and nothing with
  `polar_solver.py`, `compact_polar*.py`, `winding2*.py` or the #366 to #520 scripts. A background error is common to
  all.
- #6's references are the only external zero; a mismatch with them could also be a different discretization of the same
  continuum problem, which converged runs at L = 60 (offset 5.85e-6, falling with L) argue against but do not exclude.

## Checks that failed or could not fire

- P1 failed at all six cells. By the declared rule the report and the stop follow; the grid and boxes of part 3 were not
  declared. The real l = 3 zeros at alpha_0 = 1.30 and the narrow l = 3 count (the box in which `qsign` leaves the
  contour) are neither found nor not found.
- The two `P1_<zero>_shrink` lines of the output pass (offsets fall with L) and mean nothing, since the iterates did not
  converge. The gate does not depend on them.
- E1 mutations `moncrief` (8.8e-10) and `lead` (3.6e-10) do not fire at (50, 441), as in the development runs; both were
  declared "reported" before the runs of record. E1 cannot see an error in those two terms.
- `--mutate=eqrow` has no return at (50, 441): s overflows and the integration stalls; the record run is
  `timeout 600`, exit 124, counted as firing. `eqcol` does not converge in 30 iterations (1.37e-6 from the reference).
- No mutation was run at the P1 cells, since nothing converges there. P1 failing is not the check being exercised.
- The development `dev_E1_mut_eqrow` log was stopped by hand and has no exit line; the record job replaced it.
- The solver option was never exercised at a cell where raw fails and equilibrated converges, since no such cell exists
  among those run. Its value over the raw solve is shown only by the bar E1 (agreement) and by the conditioning ratio.

## Recommended tasks

1. **Zero locator by the contour first moment.** What: for the planted s_3a at (70, 631), (1/2 pi i) of the integral
   of s tr(M(s)^-1 M'(s)) ds on a circle of radius 1e-3, from the counter's LU machinery, against #6's s_3a. Why: it
   uses M, not a Newton step on a flat null direction, and the counter already works at these boxes. Criteria that can
   fail: planted zero within 1e-6 of #6's at L = 70, 80, 90; the count (zeroth moment) +1; a synthetic zero set with
   known first moment through the same code; the `qsign` and `ell` mutations move the result. Open point: the LU phase
   at ell = 3 cells of L >= 70 may be unreliable in the same flat band, which the LU check of the counter would show.
   Depends on: #531.
2. **Higher precision or better conditioning for the long-tail l = 3 modes.** What: assemble M(s) and solve the
   bordered system in extended precision (mpmath or binary128 on the same collocation) at (70, 631), or change the
   discretization (smaller L with a mapped coordinate, or an exact tail) so that sigma_n is above rounding. Why: the
   diagnostics put the stall at the double-precision floor. Criteria: planted s_3a and s_3b within 1e-6 of #6's at the
   same three L with a converged solve and offsets that shrink; the raw double solve reproduces the non-convergence.
   Depends on: #531.
3. **Real l = 3 zeros at alpha_0 = 1.30 and the narrow l = 3 count.** Stays blocked until a planted pass of task 1 or
   2. The real T10 star has fast-decaying tails, so its l = 3 modes may not be flat; that is a hypothesis, and a run at
   L = 40 to 60 would be its own declared task with its own planted control. Depends on: tasks 1 or 2.
