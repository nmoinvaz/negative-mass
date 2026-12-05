# #555: trapped modes below 1 − ω against the growing polar zeros

Proposed text for the notes. Nothing here has been applied to another file. Raw output, the method, every bar and every amendment are in
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I555-rpi5/README.md`; the numbers below come from `count555_output.txt`
(`count555_output.sh` regenerates it from the run files). Status words follow AGENTS.md.

## Method in one paragraph

The star of #554's real-axis code is closed by a reflecting wall (Dirichlet or Neumann) on the gravitational-wave component at five radii
R_w = 400, 530, 700, 950, 1300. A trapped mode is a real closed eigenfrequency σ in (0, 1 − ω) that appears at four or more of the five walls within
1e-4; cavity modes move with R_w. The energy sign of each mode is the sign of the open time delay at σ (#554's estimator, over a ladder of 15 width
guesses). No determinant and no complex root finder is used: the frequency is placed by a one-dimensional parabola minimizer of the smallest singular
value of the closed matrix. Code: `count555_wall.py`, `count555_core.py`, `count555_run.py`, `count555_compare.py`.

## Result

*Numerical evidence.* At α₀ = 1.30 and 1.10, ℓ = 2 to 5, all 19 trapped modes found have negative energy. None has positive energy; none is undecided.

| α₀ | ℓ | trapped modes | known growing zeros | C | P |
|---|---|---|---|---|---|
| 1.30 | 2 | 3 | 2 (s1, s2) | differ | s2 matched, s1 not found |
| 1.30 | 3 | 4 | 4 (c01 to c04) | equal | 4 of 4 |
| 1.10 | 2 | 2 | 1 (s1) | differ | s1 not found |
| 1.10 | 3 | 1 | 1 (upper) | equal | 1 of 1 |
| 1.30 | 4, 5 | 4, 3 | none known | prediction | prediction |
| 1.10 | 4, 5 | 1, 1 | none known | prediction | prediction |

At ℓ = 3 the four trapped frequencies at 1.30 lie within 3.4e-6, 1.9e-7, 3.5e-9 and 4.5e-10 of the stored Im s of c01 to c04, and the one at 1.10
within 7.2e-8 of the upper zero. The P bar is 20 Re s + 2e-8.

## What did not hold

- *s1 at ℓ = 2 (both stars) is not returned.* Its width η = Re s is 9.9e-5 (1.30) and 1.44e-4 (1.10), about the cluster tolerance of 1e-4, and the
  five wall-closed frequencies spread over about ±η. A planted operator on the same walls with nine oscillators reproduces the blindness (η ≤ 3e-5:
  3 of 3 found; η ≥ 1e-4: 1 of 6). The counts at ℓ = 2 are lower bounds. The rule was not changed.
- *Four ℓ = 2 modes have no known zero:* 1.30 at σ = 0.339740 and 0.461890; 1.10 at 0.355080 and 0.563323. Under H each is a candidate missed zero. They
  were not searched for. The 0.461890 mode has η ≲ 2e-11, far below any box scale.
- *Checks that failed* (bars unchanged): `wall` at 1.30 ℓ = 2 (6.5e-6, bar 1e-6: an extremely narrow mode) and ℓ = 5 (6.0e-4); `var` at 1.30 ℓ = 5
  (2.6e-7, bar 3e-8). Both ℓ = 5 failures are one shallow member of the mode at 0.0861876. The raw shifted-wall control, bar 0, gave one cluster at
  1.30 ℓ = 2; passed through the full rule it gives none.
- *Mutations that did not fire:* `bgshift` under the `lval` check and `kappa` under `pole` and under the ℓ = 3 star run (as in #554).

## Proposed text

> On the α₀ = 1.30 and 1.10 snapshots the star closed by a reflecting wall has, for ℓ = 3, exactly the trapped modes that match the growing
> zeros already found (four at 1.30, one at 1.10; frequencies agree to within the leading-order width, numerical evidence), all of negative energy.
> This is the count #553's hypothesis predicts. At ℓ = 2 the count of trapped modes exceeds the known zeros (3 against 2 at 1.30; 2 against 1 at
> 1.10): the zero s1, whose width is near 1e-4, is missed by the rule used here, and two modes per star have no known zero. For ℓ = 4 and 5 the
> counts are 4 and 3 at 1.30 and 1 and 1 at 1.10, a prediction that a search for growing zeros can fail.

## Prediction for ℓ = 4 and 5 (also registered on the issue)

| α₀ | ℓ | count | σ_T |
|---|---|---|---|
| 1.30 | 4 | 4 | 0.0622308, 0.3010179, 0.4344454, 0.5619226 |
| 1.30 | 5 | 3 | 0.0861876 (three converged members, the weakest), 0.3426170, 0.4800598 |
| 1.10 | 4 | 1 | 0.5072332 |
| 1.10 | 5 | 1 | 0.1998379 |

Modes below σ = 0.004, closer than 1e-4 to each other, or within 0.005 of 1 − ω are unseen; the 1.30 ℓ = 4 mode at 0.5619226 is 0.0053 below 1 − ω.

## Not done, recommended

- A rule that tolerates η ≳ 1e-4 (tolerance scaled with η, or a fit of the five wall frequencies to σ₀ + η cot(σ r*_w + δ)), validated on the
  planted-large operator first, then rerun at ℓ = 2.
- Re s of the four ℓ = 2 candidates from #554's `est.analyze`, and whether #511's boxes covered them.
- A growing-zero search at one ℓ = 4 or 5 prediction, to test H where nothing is known.
- A check that fires for `kappa` and `bgshift` (the closed and open S do not see them at the level read here).

## Files

`count555_wall.py`, `count555_core.py`, `count555_planted.py` (`--set=large` for the limit demonstration), `count555_run.py`, `count555_check.py`,
`count555_compare.py`, `count555_diag.py`, `count555_graph.py`, `count555_output.sh`, `count555_output.txt`. Graph: `count555_modes.svg` in the raw folder.
