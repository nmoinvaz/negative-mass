# #544: #501's solver finds #512's two l = 3 zeros at alpha_0 = 1.30

Status word throughout: *numerical evidence*. Nothing here is proved or certified. Every number below is in
`indep_ell3_544_output.txt`, made by `indep_ell3_544_record.sh` from the logs of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I544-rpi5/` (pre-registration in its README, written
before any run of record). Run from `phase2/nonradial`, it needs `~/Source/negative-mass-raw` beside the checkout:

```
./indep_ell3_544_record.sh > indep_ell3_544_output.txt
```

## Result

#501's solver (own derivation, Chebyshev collocation, bordered Newton in s) finds both l = 3 zeros of the
alpha_0 = 1.30 star in double precision, from starts rounded to the digits of the issue. Each sits within 4e-10 of
#6's zero, with Re s > 0 in all 32 converged cells of each zero. The lower zero is
s* = 4.180438895e-05 + 0.03969344329 i and the upper is s* = 1.360890525e-06 + 0.2587111369 i, both at L = 70.

| quantity | lower zero | upper zero |
|---|---|---|
| s* (L = 70, N = 631, snapshot, `true1`) | 4.180438895030e-05 + 3.969344329375e-02 i | 1.360890524638e-06 + 2.587111369165e-01 i |
| S(70), replicate spread over 8 cells | 9.69e-10 | 4.85e-10 |
| T, move from L = 60 to 70 | 3.19e-11 | 6.77e-12 |
| \|s* - s6\| | 3.36e-10 | 3.80e-10 |
| Re s* - Re s6 | -4.01e-11 | +5.60e-12 |
| Im s* - Im s6 | -3.33e-10 | -3.80e-10 |
| Re s* against 10 S | 4.18e-05 > 9.69e-09 | 1.36e-06 > 4.85e-09 |

The spread S(70) by factor: N (9 L + 1 against 12 L + 1) 4.9e-11 and 4.3e-12; tail (yukawa against `true1`) 2.3e-15 and
2.0e-15; background (snapshot against #533's own star) 9.6e-10 and 4.9e-10. The background sets S.

## Acceptance

| id | check | bar | result | verdict |
|---|---|---|---|---|
| C1 | l = 2 control, 6 cells, against #501's logs | <= 1e-8 | 1.1e-16 to 2.1e-15 | pass |
| C2, C3 | l = 2, own star, 2 cells each, against #533 and #535 | <= 1e-8 | pass at both cells | pass |
| C1m | `qsign`, `ell` on the C1 test | each fires | 0.228 away; not converged | pass |
| M3 | `qsign`, `ell` at l = 3, (60, 541), both zeros | each moves > max(1e-4, 10 S) | 4.95e-3 to 4.2e-2 | pass |
| Z lower | >= 2 double (L, N) cells; \|s* - s6\| <= S + T | 8 cells; 3.36e-10 <= 1.001e-9 | | pass |
| Z upper | same | 8 cells; 3.80e-10 <= 4.92e-10 | | pass (margin 23 %) |
| SIGN | Re s* > 10 S | both | both resolved, Re s > 0 | pass |
| Q | binary128 within 1e-9 of double, (50, 451) | <= 1e-9 | 6.0e-15 and 3.2e-14 | pass |
| Qm | `qsign` through binary128 | fires | 0.294 and 4.8e-3 away | pass |
| I | import closure free of forbidden scripts | listed | 6 local scripts; two planted imports exit 1 | pass |

The mutation checks `z_shift`, `sign_neg` and `m3_zero` of the record script each exit 1 on the real logs, and eight
planted-log expectations hold (`indep_ell3_544_record_planted.py`).

## Ladder

Distance to s6 of the base cell (N = 9 L + 1, snapshot, `true1`) and the spread of the 8 cells of the L.

| L | lower: \|s - s6\| | lower: S(L) | upper: \|s - s6\| | upper: S(L) | converged cells per zero |
|---|---|---|---|---|---|
| 30 | n/a | n/a | n/a | n/a | 0 of 8 |
| 40 | 2.44e-07 | 1.59e-06 | 4.91e-08 | 1.11e-07 | 8 of 8 |
| 50 | 3.69e-10 | 9.58e-10 | 3.80e-10 | 4.84e-10 | 8 of 8 |
| 60 | 3.04e-10 | 9.77e-10 | 3.75e-10 | 4.84e-10 | 8 of 8 |
| 70 | 3.36e-10 | 9.69e-10 | 3.80e-10 | 4.85e-10 | 8 of 8 |

All 32 cells at L = 40 to 70 converged near their starts on the raw double path; no `--equil` or binary128 fallback
supplied a cell of a zero. At L = 40 the S is the yukawa tail (S4 over the `true1` cells is 9.6e-10 and 4.8e-10).
From L = 50 the tail does not matter.

## What the check shows

- A second discretization, derived separately from #6's, on the same star finds both zeros to within 4e-10 of #6's
  and agrees on the sign of Re s. The real parts agree to 4.0e-11 and 5.6e-12.
- The zeros hold their positions across L = 50 to 70, N, background and tail: Re s over the 24 cells at L >= 50 spans
  4.180438e-05 to 4.180439e-05 and 1.360887e-06 to 1.360891e-06.
- The `ell` and `qsign` mutations move both zeros, so the located zeros depend on l = 3 and on the sign of the
  potential term.

## What it does not show

- The snapshot rows share the star with #6 (`I6-mac/stars/snap/star_a1.3000.npz`). The own-star rows (#533's solver)
  do not, and they move the zeros by up to 9.6e-10 and 4.9e-10. Agreement on the star is therefore not independent
  at the snapshot; the equations, discretization and boundary conditions are.
- All starts are #6's rounded values. No search for zeros was run, so nothing here says there are no other zeros.
- C1 compares #501's solver with #501's own logs at the same cell. It shows the driver reproduces that solver
  (1e-15 apart), not that the physics is right. The `ell` mutation of M3 shows the l dependence is live.
- Check I reads the import closure. It cannot see a constant copied by hand.

## Failed or unmet

1. **L = 30 does not converge.** 0 of 8 cells per zero finish near their start. Raw, `--equil` and binary128 all fail
   (the table `information, L = 30` of the output lists every attempt). Binary128 at N = 361 ends both starts at
   3.490668613e-04 + 0.2766282817 i, which is neither zero. At N = 271 the lower start does not converge (job exit 1)
   and the upper ends at the same point. With the `true1` tail the same cells end at 3.874914933e-04 + 0.2752520581 i,
   1.4e-3 away (1.38e-03 in the output), so the point depends on the box edge. 16 cells are not drawn. The README predicted all 40 cells at
   L <= 50. The point is not examined further.
2. **A floor against #6 that does not fall with L.** The base cell is 3.69e-10, 3.04e-10, 3.36e-10 (lower) and
   3.80e-10, 3.75e-10, 3.80e-10 (upper) from #6 at L = 50, 60, 70, almost all in Im s. It is not truncation: T is 3.2e-11
   and 6.8e-12. The cause is not identified.
3. **Z passes through the background spread.** S includes the own-star cells, which lie on the other side of s6 in Im s
   (+6.2e-10 lower, +1.05e-10 upper). The spread by N is 4.9e-11 (lower) and 4.3e-12 (upper) and by tail 2e-15, while the
   snapshot cells sit 3.4e-10 and 3.8e-10 from s6. Without the background term the offset to #6 would exceed the spread. The
   declared bar was met as written; this reading is mine, made after the data, and no bar is changed.
4. **Predictions that missed** (table below): C1 distances are below the predicted range, the L = 50 and 60 offsets
   are below the predicted ones, and L = 30 failed where all were predicted to converge.

## Predictions

| quantity | prediction (range) | result |
|---|---|---|
| C1 distance | 1e-11 (1e-13 to 1e-8) | 1.1e-16 to 2.1e-15, below the range |
| double Newton converges | all 40 at L <= 50; about 70 % at 60; about 50 % at 70 | L = 30: 0 of 8 per zero; L = 40 to 70: all |
| lower \|s - s6\|, L = 40 / 50 / 60 | 2.4e-7 / 3e-8 / 5e-9 (factor 10) | 2.44e-07 / 3.69e-10 / 3.04e-10; 50 and 60 outside |
| upper \|s - s6\|, L = 40 / 60 | 4.9e-8 / 1e-9 (factor 10) | 4.91e-08 / 3.75e-10; inside |
| S(L*) | 1e-9 (1e-11 to 1e-7) | 9.69e-10 and 4.85e-10, inside |
| Z both zeros | met (80 %) | met |
| SIGN lower, upper | resolved (90 %, 60 %) | both resolved |
| M3 | both fire (97 %) | fires |
| Q <= 1e-9 | met (85 %) | met, 6e-15 and 3e-14 |

## Runs

70 jobs through `run_job.sh`: 69 exit 0, 1 exit 1 (`d/q_snap_y_L30_N271`, the binary128 lower start did not
converge). The per-start times in the logs sum to 6422 s over the 124 starts of record, the longest 448 s, plus 268 s
over 8 development starts: about 1.9 h of Newton time with two processes at most at nice 10, under the 12 h stop. The
failed binary128 start prints no time. No Newton reached the 2 h limit.

## Proposed text (not applied)

> An independent solver (Chebyshev collocation, derived separately; #501) finds both l = 3 zeros of the alpha_0 = 1.30
> star, s = 4.18044e-05 + 0.0396934433 i and s = 1.36089e-06 + 0.2587111369 i, within 4e-10 of the first solver's, and
> both with Re s > 0 (numerical evidence; L = 50 to 70, two N, two backgrounds, two tails). The two solvers share the
> star snapshot on the snapshot rows; the own-star rows move the zeros by up to 1e-9.

## Recommended tasks

- **Locate the 3e-10 offset to #6.** Run #6's solver on #533's own star at L = 60 and 70, and #501's on a finer
  interpolation of the snapshot. It can fail: the offset must move with the background by the own-star amount
  (+6.2e-10, +1.05e-10 in Im s) or fall below 1e-11 with the finer interpolation. Needs read access to #6's solver and
  #533's star. Why: item 3 above is the weakest part of Z.
- **Search for l = 3 zeros without #6's starts.** A grid of starts over 0 <= Re s <= 0.01, 0.01 <= Im s <= 1 at
  (L, N) = (50, 451), double, listing every distinct converged zero. It can fail: both known zeros must appear, and every
  other zero found must be tested against the `ell` mutation. Why: every start here came from #6.
- **Identify the L = 30 point 3.49e-04 + 0.2767 i.** Follow it for L = 30 to 40 in steps of 2.5, both tails. It can
  fail: a box mode moves by more than the 1.4e-3 tail difference across the steps, a physical zero stays within 1e-8
  as the real zeros do at L >= 50 (T <= 3.2e-11). Low priority. Needs no new code. Why: the only point both starts
  reach at L = 30.
