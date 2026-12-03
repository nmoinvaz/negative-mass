# #528: argument-principle count of #501's l = 2 zeros, and #501's solver at l = 3

Status words: *numerical evidence* throughout. Nothing here is proved or certified. Proposed text only; no other file
was changed (`indep_polar501.py` is unmodified). Every number below is in `indep_polar501_count_output.txt`, produced by
`indep_polar501_count_record.sh` from the logs of negative-mass-raw `I528-rpi5` (README there: every check, bar and
`--mutate=` written before the runs, addenda for what was added after a result was read).

## Result

The counter (`indep_polar501_count.py`) sums the phase steps of det M(s) along the boundary of a box, M being the 7 nh x
7 nh collocation matrix of #501's solver with the boundary rows. M is analytic in these boxes, so the count is the
number of zeros of the discrete determinant, with multiplicity. The step control (both half steps of every interval
at most 0.6 rad) is the content of the check; a trace count (1 / 2 pi i) of the integral of tr(M^-1 dM/ds) is the
independent second method.

| box | phase count at (L, N) | max step | trace count (50, 451) | #501's Newton zero inside |
|---|---|---|---|---|
| alpha_0 = 1.30, Re [5e-5, 1.5e-4], Im [0.018, 0.020] | +1 at (50, 451) and (60, 541) | 0.593 | +1.000000 - 1.3e-9 i | 9.926838e-5 + 0.01906807 i, 2 of 2 cells |
| alpha_0 = 1.10, Re [9.4e-5, 1.94e-4], Im [0.0518, 0.0538] | +1 at (50, 451) and (60, 541) | 0.563 | +1.000000 + 2.1e-11 i | 1.44148e-4 to 1.44150e-4 + 0.0528309 i, 2 of 2 cells |

Planted before real (suites A and B, `logs/synth_r2`, `logs/planted_r2`): the counter returns the planted number on
synthetic zero sets with 0, 1, 2 and 3 zeros (and with a zero 1e-6 or 1e-9 outside or inside the box edge) and counts
the mini boson star's l = 2 mode once at (50, 441) and (60, 541) (Re [-1.035e-4, -3.5e-6], Im [0.1185, 0.1205]); the
boxes 0.01 above and below count 0. Every counter mutation (`orient`, `coarse`, `nosign`, `eqrot`, `tcoarse`, `tsign`)
and the solver mutations `qsign` and `ell` change the planted count or fail a check (exit 1). The planted trace count is
+1.000237 - 3.2e-4 i.

At l = 3 the planted check failed (README Addenda 4 to 6). #501's solver run on the mini boson star from starts near
#6's two l = 3 zeros gives, at the declared cells:

| mode | (L, N) | zero found | distance to #6 | bar |
|---|---|---|---|---|
| s_3a = -1.0623e-7 + 0.1332174 i | (50, 441) | -1.0973e-7 + 0.1332645 i | 4.71e-5 | 1e-6, not met |
| | (60, 541) | +2.6085e-8 + 0.1332232 i | 5.85e-6 | not met |
| s_3b = -8.968e-8 + 0.1381460 i | (50, 441) | -1.9605e-7 + 0.1396048 i | 1.46e-3 | not met |
| | (60, 541) | unconverged, -5.971e-7 + 0.1386433 i | 4.97e-4 | not met |

The offset does not depend on N (N = 341 to 841 at L = 50: Im s of s_3a stays 0.13326451) and falls with L (s_3a:
2.96e-4, 4.71e-5, 5.85e-6 at L = 40, 50, 60). Newton does not converge at L = 70, 80, 90 (N = 9 L + 1, four starts per
cell). The raw collocation matrix has sigma_(n-1) / sigma_1 = 1.8e-11 (L = 50), 5.5e-12 (60), 1.9e-13 (70), 9.6e-15
(80), 1.6e-15 (90); below 1e-12 from L = 70 on, where Newton stalls (that threshold was fixed after the L = 70 to 90 runs
were read). After row and column equilibration the ratio is 3.8e-6 to 3.2e-8. Finite-difference noise of dM/ds is not
the cause (relative difference of two steps 1.2e-7 at every L). The `ell` mutation fires (zero 5.9e-3 away, and the
l = 3 count in the box of the planted mode is 0 with exit 1). By the declared rule the real l = 3 zeros at alpha_0 = 1.30
(near 4.18e-5 + 0.0397 i and 1.3609e-6 + 0.258711 i) were not run, so they are neither found nor not found.

## Proposed text for Paper II's compact-star paragraph (not applied)

> An argument-principle count of the determinant of the independent solver's collocation matrix on the boundary of a
> box about each zero gives +1 at alpha_0 = 1.30 and at alpha_0 = 1.10 at two resolutions each, with every phase step
> below 0.6 rad and a contour-integral count agreeing at one resolution. Each box therefore holds exactly one zero of
> the discretized problem, the one reported. The counter was first run on synthetic and planted zeros and on the mini
> boson star's l = 2 mode. The same solver did not reproduce the l = 3 zeros of the mini boson star below 1e-6 (offsets
> 5.9e-6 and 5.0e-4 at L = 60), so no l = 3 zero of the compact star is claimed from it.

## What the count does and does not show

- It counts zeros of the determinant of the discretized problem at the resolutions run. It does not count zeros of the
  continuum problem, zeros outside the boxes, or zeros of other l.
- A count of +1 excludes a second zero in the box, since every zero of an analytic determinant adds a positive winding.
  It does not exclude a zero outside the box, and it does not show that the zero is not an artifact common to both
  solvers.
- The counter shares with the solver under test the matrix M(s) (`Problem.assemble`), the background snapshots and
  the Newton start values; the phase count and the trace count share only `Problem.assemble`. Nothing is shared with
  #6's solver, `polar_solver.py`, `compact_polar*.py`, `winding2*.py` or the #366 to #520 scripts. A background error
  is common to all.
- The phase count is an integer by construction. The step bar (0.6 rad) and the guard (0.1 rad) are what can fail; the
  two LU checks bound the phase noise (largest 1.2e-2 rad at (60, 541), bar 3e-2).

## Checks that failed or could not fire

- l = 3 planted check D1 and D1b: not met at the declared cells (table above). D3 and D4 did not run.
- l = 3 `qsign` at the box count (D5): the count stays +1. `qsign` moves the l = 3 zero by 9.3e-6 only, well inside the
  box (half-widths 5e-5 in Re and 1e-3 in Im), so the count cannot see it. The l = 3 box count is therefore not shown
  to be sensitive to a sign error of that term. The `ell` mutation does fire (count 0, exit 1, run after the `qsign`
  result was read).
- D6 (L scan) and D7 (L ladder) are unsettled: the reference is not reached at any L, and L >= 70 does not converge.
  No extrapolation in L is made (no planted check for it).
- The D8 threshold (1e-12) was fixed after D7 was read, so the conditioning explanation is consistent with D7 but not a
  blind prediction.
- Suite B's first run at (60, 541), script ec70e0f, failed the LU check (9.72e-2 rad > 3e-2): the row and column norms
  differ by a large ratio. The counter was changed (positive row and column equilibration before the LU, cb62618), the
  bar was not, and suites A and B were rerun (`_r2` logs of record; the first logs are kept in `logs/synth` and
  `logs/planted`). A draft LU bar of 1e-3 failed on the planted box (7.44e-3 rad) before any real reading and was
  replaced by 3e-2.
- The trace count does not resolve a zero within 1e-9 of the contour (synthetic: 1.499869 for a zero 1e-9 outside), a
  limit declared before the real runs; the real zeros are at least 5e-5 (Re) and 9e-4 (Im) from the contours.
- A zero of the continuum problem that the discretization misses is not excluded by any count here.

## Recommended tasks

1. **Newton on the equilibrated bordered system.** What: replace the raw bordered solve of `Problem.solve` by a solve
   after row and column equilibration, as an option that leaves the default unchanged. Why: D8 puts the l = 3 stall at
   L >= 70 on the raw conditioning (1.9e-13 to 1.6e-15); the equilibrated ratio is 4.5e-7 to 3.2e-8. Criteria that can
   fail: planted l = 3 modes of the mini boson star reproduced within 1e-6 at L = 70, 80, 90 (N = 9 L + 1) from #6's
   references, with offsets that shrink with L; the raw solve (mutation) reproduces the D7 non-convergence at the same
   cells; `ell` still fires. Cost: 1 to 5 min per cell. Depends on: #528.
2. **Real l = 3 zeros at alpha_0 = 1.30.** What: the declared D3 and D4 (grid L in {50, 60, 70} x N in {9 L + 1, 12 L +
   1}, starts around 4.18e-5 + 0.0397 i and 1.3609e-6 + 0.258711 i), run only after task 1 meets its criteria. Why: the
   l = 3 zeros of #512 have no independent confirmation. Criteria: the planted result of task 1 first; each zero with
   its grid spread and the sign of Re s, stated only when the spread is below the smallest |Re s|. The second zero is a
   needle (Re s of 1e-6), and the planted s_3a changed the sign of Re s between cells (-1.1e-7 and +2.6e-8), so the sign
   may stay unresolved. Depends on: task 1.
3. **An l = 3 count that can see `qsign`.** What: a box about the converged planted l = 3 zero narrow enough that the
   9.3e-6 `qsign` shift leaves it (half-width in Im below 3e-6, Re within 1e-6), built at each cell's converged zero.
   Why: the D5 box was 100 times wider than the shift. Criteria: unmutated count +1 at (50, 441) and (60, 541);
   `qsign` count not 1; the box 2e-5 above counts 0. Depends on: task 1 for L >= 70.
