# The D = 5 throat speed against B at small B (#273)

Script `throat_drift_b3.py` (coordinator), output of record `throat_drift_b3_output.txt`. Runs on surface-laptop-4, raw `I273-win`
(A1 ac1bd51d, A2 94bba999), with #255's B = 0.04 pairs (`I255-dh610`). Criteria declared in `I273-win`'s README before the runs.

**#255's fit of ṙ∞ cannot be made at B = 0.01 and 0.014: the exponential relaxation form degenerates (κ → 0, standard error 1e2) at
both h, so the declared exponent between B = 0.01 and 0.04 is not evaluable. A model-free reading, post hoc, gives the mean speed over
t = 8 to 14 scaling as B^2.61 (h = 0.00354) and B^2.67 (h = 0.00177) between B = 0.01 and 0.04. Its local exponent falls toward
smaller B: 2.24 to 2.54 between 0.01 and 0.014. That is below the |B|³ band [2.7, 3.5], and above second order at the smallest B pair.**

## Runs

Family G at D = 5, p*ₕ ∓ 1e-12, bisected to hi − lo 5.3e-13 to 6.1e-13 with no stop.
- B = 0.01, 0.014, 0.03 at h = 0.00354 and 0.00177.
- B = 0.04 at h = 0.00707, a third h beside #255's two.

The pairs stay readable (|odd| ≤ 3e-4) to t ≈ 14.4 to 14.6, not to t = 16: the window's upper end is set by the odd part, not by
the declared 16.

## Results

| reading | B = 0.01 | 0.014 | 0.03 | 0.04 |
|---|---|---|---|---|
| #255's fit ṙ∞, h = 0.00354 | degenerate | degenerate | 6.64e-4 (κ 0.44) | 1.434e-3 (#255) |
| #255's fit ṙ∞, h = 0.00177 | degenerate | degenerate | 9.00e-4 (κ 0.20) | 1.436e-3 (#255) |
| mean speed t = 8 to 14, h = 0.00354 (post hoc) | 3.36e-5 | 7.13e-5 | 5.59e-4 | 1.245e-3 |
| mean speed t = 8 to 14, h = 0.00177 (post hoc) | 3.07e-5 | 7.21e-5 | 5.74e-4 | 1.234e-3 |

- **The declared BAND is not evaluable.** The fit is degenerate at B ≤ 0.014. At B = 0.03 it is unstable between the two h (κ 0.44
  against 0.20, ṙ∞ 6.6e-4 against 9.0e-4). PL, the planted relaxation through the same fit at the same window, is recovered exactly,
  so the code is not at fault: the data are not of that form at small B over t ≤ 14.5.
- **Model-free exponents (post hoc).** At h = 0.00354 and 0.00177 respectively:

  | B range | exponent, h = 0.00354 | exponent, h = 0.00177 |
  |---|---|---|
  | [0.01, 0.014] | 2.24 | 2.54 |
  | [0.014, 0.03] | 2.70 | 2.72 |
  | [0.03, 0.04] | 2.78 | 2.66 |
  | [0.01, 0.04] | 2.61 | 2.67 |
- **h-dependence at small B.** The two h differ at B = 0.01 by 9 % in the speed and 17 % in r − 1 at t = 8, but by 1 % to 3 % at
  B ≥ 0.03. At the smallest B the drift is comparable to the static throat's truncation error, so the small-B exponent is uncertain
  by about ±0.3.
- **B04.** ṙ∞(0.04) at the three h (δ = 1e-10) is 1.41614e-3, 1.43420e-3 and 1.43554e-3: observed order 3.8, Richardson 1.43565e-3.
  So #255's B = 0.04 point is reproduced at a third h. At h = 0.00707 the δ = 1e-12 pair's longer window (to t = 14.6 against 11.9)
  gives 1.4712e-3, 3.9 % higher. That is a window effect, so #255's ṙ∞ depends on where its window ends: the speed is not yet constant
  by t = 12. At D = 4, #284 found the same: the speed still rising to t = 36 (#388: it levels off at 1.557e-3 from t ≈ 45).
- The mutation `inf_scale` (×2 on B = 0.03's ṙ∞) moves the [0.03, 0.04] exponent by −2.41, as computed.

## What it changes

The |B|³ law of #255 (from B ≥ 0.04 with a window ending at t = 12) is not confirmed below B = 0.04. The speed's exponent there lies
between 2.2 and 2.8 and falls toward smaller B, consistent with a crossover to the linear theory's B² (#272, #325) at small B. It is
not established at the precision here. *Update from #393* ([`throat_drift_h3.md`](throat_drift_h3.md)): these pair means carry the unstable mode at
p*ₕ's roundoff offset (α = −0.77 … +0.71 of the odd part); with it removed post hoc, the speed converges at second order over three h
and the exponent between B = 0.01 and 0.014 is 2.17. Declared in #431 ([`throat_drift_modefree.md`](throat_drift_modefree.md)): 2.167,
2.442 and 2.874 over B = 0.01 … 0.04, the same at two or three h to 0.001.

## Recommended tasks

1. *The static throat's drift at B = 0* (done in #392, `throat_drift_b0.md`: the subtraction fixes the offset, not the slope; the h-difference at B = 0.01 grows to 31 %). What: the pair at B = 0 (and its h-dependence) at h = 0.00354, 0.00177, subtracted from
   each B's r(t) before the speed is read; then the model-free exponent with the truncation part removed. Why: at B = 0.01 the two h
   differ by 9 % in the speed. Accept: the subtracted speeds at the two h within 2 %, and the exponent [0.01, 0.014] with an error
   below 0.1. Depends: #273.
2. *#289's linear prediction* (open): the linear throat response at D = 5, B = 0.02 against this note's mean speed.
