# The l = 2 zeros on other stars, #6's D at L2b and #501 at L2d (#561)

Output: [miss561_output.txt](miss561_output.txt), from `python miss561_record.py` in this directory; the graph
[miss561_ds_profile.svg](miss561_ds_profile.svg) from `python miss561_graph.py --commit=<hash>`. Raw output, logs and every run's
json: negative-mass-raw `I561-rpi5/` (README there holds the checks, bars and mutations, written before any run of record, and the
amendments A1 and A2). Status word: *numerical evidence*. Convention: time dependence e^{s t}; a growing zero has Re s > 0, and
#554's pole width eta = -Re s.

## Answer

The four l = 2 zeros stay growing on two more stars (eta < 0 and delay < 0 for L2a to L2d), and a +1e-9 shift of eta flips only
L2b. The two one-solver misses are not closed. #6's D at L2b: the planted-needle gate failed (DS rms 0.688 against 0.3, DP 108 of
144), route 3 ended NOT FOUND from 0 of 6 starts, and the stored profile puts the zero of D about 7e-10 above #501's root, three
fitted widths off along the axis route 3 steps on. #501 at L2d: the planted pole is recovered to 1e-15 on all three grids, and the
real operator ends NOT FOUND from 0 of 12 starts with a Re s floor of 1e-5 that grows at the finer grid, so a floor in the real
operator and a missing zero are not told apart.

## Acceptance

| id   | criterion (from #560's closing comment)                                         | found                                                                   | verdict      |
|------|----------------------------------------------------------------------------------|-------------------------------------------------------------------------|--------------|
| T3   | eta < 0 and delay < 0 for L2a to L2d on #529's own star and on the third star     | 8 of 8 GROWING; own and col eta differ from the snapshot by 1.1e-13 at most | met          |
| T3 m | a +1e-9 shift of eta flips L2b                                                   | flips on snap, own, col (exit 1); L2a does not flip (exit 0)           | met          |
| T1 DS | planted needle with the D structure of the real run (profile fit)               | rms 0.688, bar 0.3; `shuffle` mutation skipped (exit 99)               | FAIL         |
| T1 DP | planted recovery within max(1e-12, 1e-4 w) from starts up to 5 w, steps 1e-11 to 1e-13 | 108 of 144; the 36 failures are all +Im and -Im starts at 2 w and 5 w | FAIL         |
| T1 DP | the registered step 1e-10 fails the planted case                                  | fails 12 of 48 (exit 1)                                                 | fires        |
| T1 D1 | a real root, \|Re s - 2.2433e-11\| <= 4.5e-13, \|D\| at or below the fitted floor    | 0 of 6 converged, 0 in B; class unvalidated, NOT FOUND                  | not met      |
| T1 D1 ell | `ell` mutation must not end FOUND                                             | exit 1, but no start converges at l = 2 either                          | vacuous      |
| T2 PD | planted pole at Im s 0.563 recovered on the three grids                           | 12 of 12, \|s - p\| <= 1.1e-15                                           | met          |
| T2 PD m | a mutated grid must not recover; `kappa`, `offp` must not                       | `grid` 1.2e-3 off, `kappa` 2.4e-2 off, `offp` 1.0e-9 off (exit 1 each) | met          |
| T2 I1 | last step <= 1e-12 from 6 starts, Re s range under a tenth of Re s               | 0 of 12 converged; Re s 1.2e-5 to 1.7e-5 at (60,541), -9.2e-3 to 3.0e-2 at (70,641); last steps 9e-7 to 6e-5 | not met |
| T2 I1 ell | `ell` mutation moves the root                                                 | exit 1, but 4 of 4 starts end unconverged: nothing to move              | vacuous      |

Task 3, eta per star (snap is #560's stored solve_bvp star, own is #529/#533, col is #550's builder at 1.10 and `new80` at 1.30):

| id  | alpha0 | own eta       | col eta       | snap eta      | delay |
|-----|--------|---------------|---------------|---------------|-------|
| L2a | 1.30   | -2.159892e-08 | -2.159882e-08 | -2.159882e-08 | -1    |
| L2b | 1.30   | -2.243142e-11 | -2.243337e-11 | -2.243349e-11 | -1    |
| L2c | 1.10   | -3.168839e-07 | -3.168838e-07 | -3.168838e-07 | -1    |
| L2d | 1.10   | -2.130372e-08 | -2.130373e-08 | -2.130373e-08 | -1    |

L2b's eta is 2.2e-11 and the three stars differ by 2e-15 (own) and 1.3e-16 (col) from the snapshot, so the sign does not rest on
the snapshot: the star-to-star move of eta is 1e-4 of eta here. The +1e-9 mutation moves the pole 45 times its width and flips the
sign on every star, so the check can fail.

## What the codes share

| pair or set         | shared code and data                                                                                          |
|---------------------|---------------------------------------------------------------------------------------------------------------|
| T3 on all stars     | #554's real-axis code, imported unchanged, and its pole model; the stars differ in discretization only (solve_bvp tol 1e-8, #529 collocation with Richardson, #550 binary128 collocation), not in the field equations |
| T1 plant and real D | `needle_secant` (#551's route 3), the plateau K and the noise floor measured on the real D, so the plant has the real D's size and noise but is isotropic by construction |
| T2 PD and I1        | `cheb_half`, the Robin row, the bordered Newton and its finite-difference Jacobian; PD changes the operator to a radial Poschl-Teller well |
| #6, #501, #554      | the same stored snapshots; #554 and #501 also share `indep_polar501_bg` and `indep_polar501_coef`, #6 shares no other code |

PD tests the grid, the parity differentiation matrix, the Robin row and the Newton step. It does not test the Zerilli row, the
seven-field coefficients, their Riccati noise or the background. So PD passing and I1 failing at the same cells puts the floor in
that untested part, or in a missing zero; it does not say which.

## Checks

Task 3: B1 and B2 (the star build), RC (known zeros on each new star), ES (eta shift) all pass; every mutation fires except `tail`
of B2 (A1, bar not changed: the tail condition decays inward as exp(-2 k (R - r)) and moves the star at r <= 60 by 2.5e-18, far
below the C2 bar 1e-9, so C2 is carried by `coarse`). Task 1: DS FAIL, DP FAIL (below), `step1e-10` fires. A2 (refit of the stored DS profile, no new D
evaluation) passes its control R0 (reproduces DS's 0.688114 to 1e-6) and its `shuffle` mutation fires (rms 0.7236); the best rms
of the registered start grid is 0.1324. Task 2: PD and its three mutations pass.

## What the profile of D says at L2b

D at z50 (#501's root, 2.2432e-11 + 0.46189045 i) is 5.2 % under the plateau 1.629e-3 and not a zero. The phase of D turns by pi
along +Im between 3e-10 and 1e-9 and by pi/2 along +-Re, which is the far-field of one zero of winding +1 on the +Im side of z50.

![D along four axes from z50](miss561_ds_profile.svg)

The fit of the registered A2 start grid sits at the grid value 1.000e-9 in Im to four digits: MINPACK did not move it. A fit with
the Im offset held fixed (`--pscan`, diagnostic with no bar) gives rms 0.0094 at 7e-10, 0.0178 at 6e-10, 0.0283 at 8e-10, 0.132 at
1e-9, with w about 2e-10 and a Re offset of +3.6e-14. So the profile puts #6's zero near z50 + 7e-10 i, 3.3 widths away, and its
Re s near 2.2468e-11, with a spread of 6e-14 over the five offsets whose rms is under 0.05. That is a spread over fit choices of a model, not an
enclosure and not a found root.

Route 3 starts at z50 and steps along s0/|s0|, which is +i to 1e-10. On the Im axis the planted D is i K y / sqrt(1 + y^2), and
Newton on that saturating form maps y to -y^3: the basin is |y| < 1. A start 3.3 w off along Im is outside it, which is what DP
shows (every failure is on +-Im at 2 w and 5 w; Re starts converge from 5 w) and what D1 shows. The bar "from starts up to 5 w
away" cannot be met by this iteration for a saturating plant on the Im axis, at any step.

## What the grid does not explain at L2d

At (60,541) the six starts end at Re s 1.24e-5 to 1.72e-5 with Im s within 5e-6 of sigma_T, last steps 4e-6 to 1e-5 after 30
iterations. The expected Re s is 2.13e-8, so the floor is about 700 times it. At (70,641) the ends wander over Re s -9.2e-3 to
+3.0e-2. The floor rises with the grid while PD recovers a planted pole to 1e-15 on the same three grids; so the cell is not the
cause. The bordered dense solve has rcond about 1e-16. #6 and #554 both find the zero at L2d (Re s 2.1304e-8, equal to 5.8e-14),
so its existence rests on two solvers; #501's miss is not explained.

## Discrepancies and failures

1. DS fails its bar (0.688 against 0.3) and DS_shuffle was skipped (exit 99, queued on DS passing). The record keeps DS as FAIL.
2. DP fails: 36 of 144 runs, all +-Im at 2 w and 5 w. The cause is the one-dimensional Im secant on a saturating plant. The
   firing of `step1e-10` (12 of 48) does not show the step matters: the fixed steps fail the same way.
3. D1 ran as registered with class unvalidated, NOT FOUND. D1 `ell` exits 1 only because nothing converges at l = 2 either.
4. A2's reported offset 1.0e-9 i is a start the optimizer did not move; the fixed-offset scan puts the minimum near 7e-10 i. The
   A2 line "2.87 widths" in the raw log is superseded by 3.3.
5. I1 `ell` exits 1 vacuously (4 of 4 unconverged), so "the `ell` mutation moves the root" was not tested.
6. `tail` of B2 does not fire (A1).
7. "#541's third star" was read as #550's builder (`new80`, `col110_R80`): #541's stored stars are the mini star (omega 0.853).
8. A brief overshoot to three processes early in the session. Task 1 and task 2 jobs were interleaved on
   the two workers, so their wall times overlap.

## Proposed text, not applied

For `ell2cand560.md` (L2b and L2d rows), after the Answer paragraph: "#561 reran both misses. #6's D at L2b has its zero about
7e-10 above #501's root (profile fit, not a root), outside the one-width basin of route 3, so the miss is of the start and not
shown to be of the zero. #501 at L2d does not converge at (60,541) or (70,641) while a planted pole on the same grids is recovered
to 1e-15; the floor lies in the real operator, and the miss is not shown to be of the zero."
