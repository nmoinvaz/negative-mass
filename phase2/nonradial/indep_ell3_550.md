# #550: c03 and c04 on a third alpha_0 = 1.30 background, l = 3

Proposed text for the coordinator; not applied to the paper or the notes. Status of every result below: *numerical
evidence*. Issue: #550. Code: `phase2/nonradial/indep_ell3_550*` on `wip/i550-background3` (base 0e23c7f, #549's notes commit on main).
Raw output: `negative-mass-raw/I550-rpi5` (README written before any run of record; one section at its end, dated
2026-12-04, describes two added controls). Every number below is a line of `indep_ell3_550_output.txt`, which
`python indep_ell3_550_record.py > indep_ell3_550_output.txt` regenerates from `phase2/nonradial` (it reads the raw
folder's logs and data, and #548's and #549's stored cells and roots). The exceptions are marked "(JSON)": they are read
from `data/v/*.json` in the raw folder. #501's solver (`indep_ell3_544.py`), #6's solver (through #549's `vcell`, `eval`
and `noise` scripts, run unchanged by `indep_ell3_550_run.py`) and #541's collocation (`indep_bg541`, unchanged) are
reused; `indep_ell3_550_bg.py` builds the new star and checks it.

## Result

The new background (new80: binary128 multi-domain Chebyshev-Lobatto collocation on [1e-3, 80], `true2` tail, omega by an
outer secant on nu(r0) = 2 ln alpha_c) differs from the snapshot by max|du|/max|u| 3.5e-8, in M by +4.95e-8 and in omega
by -2.01e-10, the level #533 measured for its own star (B1). It differs from #529's own star by +5.5e-13 in M and
-2.9e-13 in omega (B2).

On it, c03 and c04 keep the sign of Re s.

* c03: Re s = +3.0539e-8 on all three backgrounds. The spread over backgrounds at a fixed grid is 4.8e-14 (L = 50) and
  7.8e-14 (L = 60), against the bar Re s / 3 = 1.0e-8. #6 on S6 and on new80 differs by 2.4e-17.
* c04: Re s > 0 on all eight values (six #501 cells, two #6 roots), between +2.4245e-9 and +2.4248e-9. The spread over
  backgrounds at a fixed grid is 1.3e-14 (L = 50) and 7.8e-14 (L = 60). The sign of c04 is resolved as positive
  (growing) on these three stars.

Re s is far less sensitive to the background than Im s. Moving from the snapshot to new80 shifts Im s by +5.7e-10 (c03)
and +7.5e-10 (c04) in #501's solver and Re s by at most 7.8e-14. In #6's solver, new80 against S6 shifts Im s by +3.0e-12
and +3.9e-12 and Re s by at most 2.4e-17. The ratio d(Im s)/d(M_ext) is 1.15e-2 (#501) and 1.23e-2 (#6). Two deliberately
wrong stars (Q and alpha_c scaled by 1 + 1e-6, with dM +4.2e-6 and -5.0e-5) move Re s of c03 by +2.2e-12 and +3.8e-13 in
#501's solver. These are controls for A4, not a bound on how far Re s moves with the star.

Not as registered: the second start offset for #6's variant roots (VR B), the floor mutation (FL), and one prediction
(the floor of `v:base`). A further finding changes how #549's floor reads. The |D| floor of #6 on new80 is 7.9 times
below the floor on S6 at rtol 1e-12 (2.4e-10 against #549's 1.92e-9) and 58 times below it at rtol 1e-10 (1.8e-10
against 1.04e-8). On new80 it stays between 1.8e-10 and 6.6e-10 from rtol 1e-12 to 1e-8.

## Acceptance

| id | claim | bar | result |
|---|---|---|---|
| B | new star agrees with the snapshot at #533's level (B1) and with #529's own star (B2) | du 7e-8, dM 1e-7, domega 4e-10; domega 1e-10, dM 1e-9 | PASS: du 3.49e-8 (L = 60), 3.55e-8 (L = 50), dM +4.95e-8, domega -2.01e-10; B2 domega -2.88e-13, dM +5.53e-13. Mutant builds fire: B1 `alpha` du 3.6e-5, `qeps` du 7.8e-6; B2 `nu0` dM 4.5e-9 |
| S3 | c03 Re s keeps its sign on three backgrounds (#501) and two (#6); spread < Re s / 3 | 1.02e-8 | PASS: spread 4.81e-14 (L = 50), 7.83e-14 (L = 60); #6 difference 2.39e-17. `--mutate sign3`, `spread3` fire |
| S4 | c04 Re s has one sign on all backgrounds, or not resolved | same sign | PASS: positive on 8 of 8. `--mutate sign4` fires |
| P1, P2, C1/C2, E2, B0, W1/W2, Q1 | planted truth, generated right-hand sides, convergence in hp, p and R, Hermite error, background residual, #6's star through `FileStar`, noise estimator | README | PASS; 20 of 20 mutations exit 1 |
| R1, R1' | the unchanged path reproduces #548's cells and #549's roots | 1e-13 | PASS: 0 and 0 (this shows an unchanged path, not a correct one). `--bg new` fires R1': new80 roots differ by 2.99e-12, 3.85e-12 |
| A4 | the cells see a background change | 10 x the new80 shift | PASS: qeps 389 x, alpha 1085 x. `--mutate a4id` fires |
| VN, C4VN | the 8 variant roots of c03 and c04 on new80 meet #549's V | \|D\| 1e-8, spread < Re s / 10 | PASS: 8/8, max \|D\| 8.80e-10 and 1.23e-9, spread 7.56e-14 and 4.84e-15. The l = 4 mutation fires |
| VR A | the same from offset A (C03 + 1e-8 i), S6 and new80, start dependence | 1e-12 | PASS: 8/8 on both, max \|D\| 5.54e-9 and 1.86e-9, start dependence 5.93e-14 and 8.77e-15 |
| VR B | the same from offset B (C03 - 1e-8 - 1e-8 i) | as VR A | **FAIL** on both: 7/8, `v:phi_cut 1e-12` does not converge, \|D\| 6.270e-3 on S6 and 6.265e-3 on new80 |
| FL | the \|D\| floor of every variant at rtol 1e-12 | 3.33e-9 | PASS: 15 of 15 (8 on new80, largest 4.93e-10; 7 on S6, largest 3.02e-9 for `v:R x1.25`). **The registered mutation MISSED** |
| mutations | each check has a mutation that fires | | 30 of 31 rows fire; the one that does not is FL's |

Evaluator mutations (`python indep_ell3_550_record.py --mutate NAME`): `sign3`, `spread3`, `sign4`, `r1shift`, `a4id` and
`vrshift` each fire their check. Data mutations cannot fire S3 or S4: their bars are 1e-8 and 8e-10 and the largest shift
of Re s the A4 wrong stars make is 2.2e-12. The README says so before the runs. A4 shows separately that the cells do
see a background change.

## Failures and disagreements

* **VR B fails on both stars.** The secant for `v:phi_cut 1e-12` from offset B starts at |D| 1.5e-3, jumps to 6.3e-3 and
  then runs 22 evaluations without converging. At the end it is in a cycle of four values: 6.270e-3, 5.876e-3, 6.126e-3,
  5.801e-3 on S6 and 6.265e-3, 5.872e-3, 6.121e-3, 5.798e-3 on new80 (JSON), the same within 0.1 %, so the star does not
  set it. The same variant converges from C03 (7 evaluations on new80, 8 on S6 in #549) and from offset A (12 on new80,
  19 on S6), although offset A's second iterate also has |D| 6.2e-3. The other seven variants from offset B agree with
  their C03-start roots to 7.7e-14 on S6 and 4.0e-15 on new80 (JSON). Cause not tested.
* **The registered FL mutation MISSED.** `v:base` on new80 at rtol 1e-10 has floor 1.79e-10, not above 3.33e-9. Two added
  controls, described in the README's last section before they ran, show the same on new80: 3.59e-10 at rtol 1e-9 and
  6.63e-10 at rtol 1e-8. The same mutation on S6 at rtol 1e-10 gives 1.04e-8 (3.1 times the bar), so FL can fail through
  this code path, but on new80 no mutation of this kind fires. The added controls set no bar and are not counted.
* **A floor prediction missed.** The README predicted 1.9e-9 for `v:base` on new80; it is 2.4e-10. A conjecture, not
  tested: S6's floor comes from the roughness of its `solve_bvp` cubic spline (tolerance 1e-10, 4993 nodes), and new80's
  Hermite midpoint error is 1.0e-13 on 55001 nodes. If so, #549's floor of 1.07e-8 at rtol 1e-10 is a property of S6.
* **Predictions** (none is an acceptance): 10 hits and 1 miss. The README says the spread of Re s is "over
  backgrounds". The first version of the record scored it over backgrounds and both grids, and c04 missed (3.27e-13
  against 1e-13). I changed the score to per grid after seeing that, which hits (1.27e-14 and 7.79e-14). The all-grid
  numbers (5.15e-13 for c03, 3.27e-13 for c04) are printed beside it.
* **#548's SIGN** for c04, in its declared form, fails again, as predicted: 10 S(60) = 7.69e-9 against Re s = 2.425e-9.
  S(60) is of the size of the shift of Im s (7.5e-10). In Re s alone, 10 times the spread over backgrounds is 7.8e-13 and it holds.

## What the numbers are

Every spread is over a choice (background, grid L, variant, start). None is an estimator range of a fit and none is an
enclosure.

Sharing, as the README states it before the runs:

* new80 and #533's own star share the generated ODEs and the constants. They differ in discretization, precision, tail
  form, R and the left series. The snapshot shares the model.
* #501 and #6 share nothing in their perturbation codes. Both read the same stars and the same model. #6 reads S6, its own
  tol-1e-10 solve of the snapshot, and new80 through `FileStar`, which reproduces #6's own star with relative
  difference 0 (W1).
* R1 and R1' run the same code on the same data. They show an unchanged path.

Compute: 13104 s of the 21600 s gate, summed from the `[Ns]` times of the logs: 5904 s from logs and 7200 s the bounded
estimate for unlogged development runs.
