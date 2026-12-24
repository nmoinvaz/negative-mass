# The singularity locator: a resolution signal besides the size of the bar (design)

December 2026, issue [#251](https://github.com/nmoinvaz/negative-mass/issues/251), a follow-up to
[#206](https://github.com/nmoinvaz/negative-mass/issues/206) ([`singularity_locator_206.md`](singularity_locator_206.md))
and [#191](https://github.com/nmoinvaz/negative-mass/issues/191) ([`singularity_locator.md`](singularity_locator.md)).
Library: multisolver `locate` at main e55701a (v0.9.3, multidouble 10.5.1); the change goes to a pull request there, branch
`feat/locate-signal`. Raw folder: negative-mass-raw `I251-dh170`, the prototype and its development runs at 0e6d63677
(README sections 1 and 2, the logs, `proto/`). Status words as in AGENTS.md: **numerical evidence**; nothing is proved or
certified. Every number below is in a file of that folder: the reproduction in the `run_0*` logs, every other number in
`proto/p04_analysis.txt` (from `proto/analyze_dev.py` over the `proto/p0*.csv` files).

**This note fixes the design before `src/locate.rs` is changed.** It is the plan; the results of the runs of record are
added in a later section, and no constant of section 4 changes after the first run of record without an amendment in the
README of the raw folder and a line in the closing comment.

## Answer (the design)

Raising `max_rel_bar` alone does not help: no cutoff of the bar separates D6 in f64 (right, bar 5.3 %) from W3 in f64 at
100 times the noise, seed 14 (confidently wrong, bar 3.1 %), and at any cap the weak singularities stay confidently
wrong. The signal that does separate them is the **response of the bar's own cell to the noise of the series**: estimate
the additive noise from the residual of the cell's top rows, refit the cell on the series plus that much noise, and add
the 90 % quantile of the response of s to the bar. D6's response is 5.4e-4 of |s|, W3 seed 14's is 0.70: a factor 1300.

| | rule |
|---|---|
| noise estimate | max-scaled rms of the row residuals over the top 6 rows of the chosen window (rows `k >= first`) |
| response | 32 refits of the chosen cell on `c + noise * xi` (xorshift, fixed seed), the 90 % quantile (the 29th smallest) of the distance of the nearest singularity, and of alpha |
| bar | `bar = hypot(bar, 2 * response)` for s and for alpha, for the nearest and the farther singularity |
| kind | `Unresolved` when `bar / |s| > max_rel_bar`, now **0.10** |
| off switch | `Opts::noise_factor = 0.0` (the default is 2.0); with `Opts::max_rel_bar = 0.05` that is the locator of #206 |

On the 9000 weak series of the development seeds the rule resolves 2487 and none is confidently wrong; the locator of
#206 resolves 2379, of which 18 are wrong (section 4). D6 in f64 becomes `Real`; the only planted cell whose kind changes.
The default recommended in the pull request is the rule on, with the cap 0.10.

## 1. Reproduction of #206 (run before the design)

Multisolver main e55701a, the clone unchanged, one process at nice 19 (the machine's load average was 10 to 11). The
commands are those of section 10 of the #206 note; the logs are `run_01` to `run_04` of the raw folder (README section 1.1).

| #206 note | here | verdict |
|---|---|---|
| the locate tests pass; fingerprint (the note: 0x0f1c7236bd56966f) | 9 passed, 0 failed, 4 ignored; 0x8fcffd3b32ed2d42 (what main asserts since multidouble 9.0.0) | equal up to the constant |
| D6 in f64, default grid: `Unresolved`, ratio, first order 24, degree 1, error of s 2.1e-4, of alpha 1.0e-2, bar of s 0.053 | the same, to the printed digits | equal |
| noise-only, smallest bars of s over \|s\| 0.38, 0.47, 0.62 | 0.383, 0.465, 0.619; 300 of 300 `Unresolved` | equal |
| weak sweep, default grid: 30 confidently wrong; grid of #191: 30 | 2340 right and 30 wrong; 2202 and 30; equal in all 90 cells of each grid | equal |
| entire functions, bars of s 1.5 to 2.8 \|s\| (table) and 1.57 to 2.22 (section 5) | 1.57 to 2.32 (1.57 to 2.42 on the grid of #191) | **discrepancy**: the upper end differs from both ranges of the note; all nine are far above 0.05, so the verdict (9 of 9 `Unresolved`) is unchanged. The #206 note is not edited |

The 30 confidently wrong results per grid, by cell (default grid, right + wrong):

| | m = 100 | 300 | 1e3 | 1e4 | 1e6 | 1e9 |
|---|---|---|---|---|---|---|
| W1 f64 | 0+0 | 1+1 | 10+2 | 99+1 | 99+1 | 99+1 |
| W3 f64 | 0+1 | 9+1 | 55+1 | 100+0 | 100+0 | 100+0 |
| W3 dd | 0+0 | 0+4 | 37+2 | 100+0 | 99+1 | 99+1 |
| W3 qd | 0+0 | 0+0 | 16+12 | 99+1 | 100+0 | 100+0 |

(14 of the 90 cells have a wrong result, all in these rows and from m = 100 up; the grid of #191 has the same 14 with the
same counts; `proto/p05_repro_cells.txt`). Of the 26 cells with 20 or more resolved results, the criterion of the issue
already fails in two at the old cap: W3 in quad-double at 1e3 (12 of 28 wrong, 43 %) and W3 in double-double at 1e3 (2 of
39, 5.1 %).

## 2. The counting rule

A series is **resolved** when `locate` returns `Real` or `Pair`. A resolved result is **confidently wrong** when the kind is
`Pair`, or the kind is `Real` and the error of s (the complex distance to the planted s, over |s|) is above the bar of s
over |s|; this is #206's rule, with the bar the one the rule above computes. `None` is counted separately and is never
wrong. A sweep **cell** is (singularity W1, W2, W3) x (lane f64, double-double, quad-double) x (amplitude m of the weak part
over the noise, 1 to 1e9), 100 series each, as in `weak_sweep`. Every table has, per cell: resolved, right, confidently
wrong, unresolved.

## 3. The candidate signals, each a rule inside `locate`, and what they read

All three are computed on the cell `locate` has chosen (its model, first order and degree), after the choice, so the choice
rule (smallest spread among the cells, two models) is unchanged.

* **A. The noise-propagated bar.** The rule of the answer. The noise estimate of a ratio row `k` is the residual
  `c_k - f(k) c_(k-1)` over `sqrt(1 + f^2)`, `f` the fitted ratio; of a three-term row the residual
  `(1 + 1/k) c_(k+1) - P c_k + Theta c_(k-1)` over `sqrt((1 + 1/k)^2 + P^2 + Theta^2)`, the factor `(k + 1) / k` formed in
  the lane's arithmetic. The estimate is the rms over the top rows, scaled by the largest to avoid underflow in the
  quad-double lane. It measures additive noise of equal size on every coefficient.
* **B. Window agreement.** The number of cells of the grid that are not neighbors of the chosen one and whose
  nearest singularity is within the bar of the chosen s. A result that every window agrees on is resolved.
* **C. Rows above the noise.** The share of the window's rows whose denominator `|c_(k-1)|` is at least 3 times the noise
  estimate: a window of coefficients that are all above the noise is resolved.

Values read on the two series of the issue (`p03_core.csv`, 32 replicates; relative to |s| unless said):

| | D6 f64 | W3 f64, 100 times the noise, seed 14 |
|---|---|---|
| chosen cell | ratio, first order 24, degree 1 | ratio, first order 6, degree 1 |
| kind, bar of s (old rule) | `Unresolved`, 5.28e-2 (right: error 2.08e-4) | `Real`, 3.10e-2 (**wrong**: error 0.126) |
| A: noise estimate, top 6 rows (planted noise) | 4.3e-23 (none; the series is noiseless) | 1.12e-10 (1.00e-10) |
| A: response of s, median / 90 % quantile | 2.8e-4 / 5.4e-4 | 0.32 / 0.70 |
| A: response of alpha, 90 % quantile | 1.3e-2 | 4.3 |
| B: window agreement, of 50 non-neighbors | 2 | 0 |
| C: rows above 3 times the estimate | 7 of 7 | 17 of 25 |

On D6 the estimate 4.3e-23 is the truncation misfit of the dressed series, not noise: 1.4e-4 of its last coefficient,
3.2e-19. It is small enough not to matter, and it errs toward more noise. D6's bar (5.3 %) is made of the neighbors'
disagreement (the dressing contaminates the earlier windows), not of noise; the noise term does not move it
(5.28e-2 to 5.29e-2 with factor 2).

**B and C do not separate right from wrong.** On the 2379 results the old rule resolves on the development seeds (18 wrong):

| | kept right | kept wrong |
|---|---|---|
| B, agreement at least 1 | 2345 of 2361 | 15 of 18 |
| B, at least 3 | 2088 | 8 |
| B, at least 6 | 989 | 1 |
| C, share at least 0.9 | 2358 | 17 |
| C, share 1.0 | 2355 | 15 |

B discards 58 % of the right results to remove 17 of the 18 wrong; C removes at most 3. A is the only one carried on.
(The values on D6 and W3 seed 14 alone, where C gives 1.0 against 0.68, would have suggested C; the 18 wrong results
say it does not hold.)

## 4. The rule, its constants and their reasons

Fixed here, before the runs of record. They were chosen on the **development seeds 1001 to 1100** (9000 weak series, the
sweep's 90 cells), not on the sweep seeds 1 to 100 where the 30 known wrong results are. The 18 wrong results of the old
rule on the development seeds (`p04_analysis.txt` sections 3 and 8) have a response from 6.9e-9 to 2.5. With the rule none
is confidently wrong any more: 9 become `Unresolved` and 9 stay resolved with a bar that covers the error (twice the
response is at least 1.8 times the error).

| constant | value | reason |
|---|---|---|
| rows of the noise estimate | the top 6 of the chosen window, never below `first` | 6 is the rows of the narrowest window of the default grid at K = 30 (first order 24); more rows reach where the truncation misfit of a decaying series dominates the noise (bug 1 of the README); 4 rows gave one confidently wrong result at factor 1 (2551 right, 1 wrong) where 6 gave none (2559, 0) |
| replicates | 32, xorshift seed 0x9E3779B97F4A7C15 after 16 draws, uniform of unit variance | fixed, so the result is bitwise the same on every backend (IEEE operations only, no libm); 32 makes the 90 % quantile the 29th value |
| statistic | the 90 % quantile of the response | the replicate response is heavy-tailed (a ratio of noisy numbers, infinite where a refit fails): the rms at factor 1 left 2 wrong (2563, 2); the 75 % quantile left 1; the maximum is one draw and resolves 29 fewer (2530, 0) |
| factor on the response | 2, the value of `bar_factor` | the bar of the spread is twice the largest disagreement of the neighbors; the noise term gets the same factor, so there is no new free constant. Factors 1 and 2 both leave 0 wrong on the development seeds (the data do not choose between them), 3 resolves 41 fewer than 2 |
| combination | `hypot` of the two bars | the two contributions are independent, and a bound on their sum is their quadrature; the maximum under-covers it by up to a factor of 1.4 and the sum over-covers by as much. At factor 2 the sum resolves 2405, `hypot` 2487 and the maximum 2538, all with 0 wrong on the development seeds; at factor 1 the maximum leaves 2 wrong (2579, 2). The data do not choose between `hypot` and the maximum at factor 2; this is the reason that does |
| cap `max_rel_bar` | 0.10 | D6's bar is 5.3 %; 0.10 is the smallest round value that resolves it with a margin of 1.9, and it fixes the first digit of s. The cap is only safe with the noise term: at cap 0.10 without it 25 of the development results are confidently wrong, and two cells with 20 or more resolved are above 5 %: W3 in f64 at 300 (2 of 32) and W3 in quad-double at 1e3 (8 of 42) (`p04_analysis.txt` section 9) |

Development seeds, the old rule and the chosen one (`p04_analysis.txt`, section 1):

| rule | right | confidently wrong | cells with 20 or more resolved | of them above 5 % wrong |
|---|---|---|---|---|
| #206: bar only, cap 0.05 | 2361 | 18 | 26 | 1 |
| bar only, cap 0.10 (the issue's control) | 2594 | 25 | 29 | 2 |
| bar only, cap 0.20 | 2883 | 32 | 32 | 2 |
| **noise bar, factor 2, cap 0.10** | **2487** | **0** | 25 | 0 |
| noise bar, factor 1, cap 0.10 | 2559 | 0 | 29 | 0 |
| noise bar, factor 2, cap 0.05 | 2266 | 0 | 25 | 0 |

The rule has 5.3 % more right results than the old one (2487 against 2361) and 4.1 % fewer than the control that only
raises the cap to 0.10 (2594, with 25 wrong).
The noise estimate against the planted noise (`p04_analysis.txt`, section 5; resolved results of the new rule):

| lane | results | estimate / planted noise: 5 % quantile | median | 95 % quantile |
|---|---|---|---|---|
| f64 | 1126 | 0.50 | 1.00 | 2.5 |
| double-double | 852 | 0.51 | 0.95 | 1.7 |
| quad-double | 509 | 0.57 | 1.18 | 9.0 |

The errors of s of those 2487 are all within the new bar (the largest error over the bar is 0.72; over the old bar,
2.15, so the old bar did not cover).

**Limits, stated now.** (1) The estimate counts additive noise of equal size on every coefficient. Noise that is
multiplicative (`c_k (1 + delta xi)`) is larger on the low orders than the top rows show, so the signal underestimates
it; that is [#252](https://github.com/nmoinvaz/negative-mass/issues/252) and is not measured here: `weak_sweep` is #206's
additive sweep as it stands. (2) The rule does not touch the choice of the cell, whose minimum over about 63 cells is the
selection effect behind the wrong results; it widens the bar of the cell chosen. (3) A rate of "at most 5 %" in a cell of
28 resolved results is a count, not a bound: 0 wrong in 28 has a 95 % upper limit of 10 %. (4) The response is one
local refit of one cell; it does not see a wrong model. (5) The cost is `locate` plus 32 refits of one cell (the two grids have 119 cells at K = 30); measured in the runs of
record as a signed percentage of the time of `locate`. (6) The prototype measured the response of the nearest singularity
only. The farther singularity's bar gets its own response from the same 32 refits in the implementation; it does not enter
the kind, and criterion 7 (the pair cases T1 to T3, C1 to C5) is where it is checked.

## 5. Pass criteria

The acceptance of the issue is criteria 1 to 5; 6 to 9 are the standing criteria and the checks added for the signal.
Each is a test whose numbers are printed, and each has a control that is run once to see it fire (section 6).

| | criterion | passes when |
|---|---|---|
| 1 | D6 in f64 meets #191's criteria 1 to 4 | kind `Real`; error of s at most 1e-2 and of alpha at most 0.1; both errors within their bars; bar of s over \|s\| at most 100 x 1e-2 and bar of alpha at most 100 x 0.1 |
| 2 | W3 in f64, 100 times the noise, seed 14 | kind `Unresolved`, or the error of s within the bar of s |
| 3 | noise-only (300) and entire (9) series | all 309 `Unresolved` (the tests that exist, with the new default) |
| 4 | the sweep, seeds 1 to 100, both grids (default and #191's) | every cell with at least 20 resolved results has at most 5 % confidently wrong; the table of section 2 printed for the rule on and off |
| 5 | the issue's control | with the noise term off and `max_rel_bar` raised (0.10 and 0.20), criterion 4 **fails** |
| 6 | held-out seeds 101 to 300, default grid | the same as criterion 4 on 200 series per cell; a failure here is reported as not met |
| 7 | the other planted cells (the suite of #191 and #206) | all 69 gated cells meet #191's criteria 1 to 4 (68 did; D6 in f64 is the 69th); the six controls of #191 still fire, and the list of cells where `bar-shrunk` is silent is printed and reported if it changes from the eight of #206 |
| 8 | the noise estimate | per lane, over the resolved results of the sweep, the median of estimate over planted noise in [0.7, 1.4], the 5 % quantile at least 0.3 and the 95 % quantile at most 12 (the development seeds give 0.95 to 1.18, 0.50 to 0.57, 1.7 to 9.0) |
| 9 | backends, build, CI | the fingerprint equal on every backend (the test's constant is updated once, the new value in the pull request); `cargo fmt`, `cargo clippy --all-targets -- -D warnings` default and `--features portable`; the pull request's CI; the locate unit and doc tests |

Criterion 7's tolerances are not loosened: if the larger bar of a noisy planted case (N1 in f64, 3.9e-9 against the
tolerance 2e-10 x 100) failed criterion 4 of #191 it would be reported. On the prototype it does not: the largest ratio of
the new bar to the old among the resolved planted cells is 28 (N1 double-double, 1.3e-18, tolerance 2e-19), still 15 times
under 100 tolerances (`p04_analysis.txt` section 11).

## 6. The planted cases and the controls

Planted truth first: the cases are the 24 of `tests/locate.rs` in three lanes (72 rows), the weak series
`a p_k + delta xi_k` of known singularity and known noise, and the two series of the issue. Each control feeds a check a
wrong input and must fail it, in the style of `controls_fire`. The clone has no `mutate` feature (README discrepancy A2).

| control | the wrong input | fires | expected |
|---|---|---|---|
| `legacy-off` | `noise_factor = 0`, `max_rel_bar = 0.05` (#206) on D6 f64 | criterion 1 | fails on kind only (`["1 kind"]`), bar 0.053 |
| `cap-only` (the issue's) | `noise_factor = 0`, `max_rel_bar = 0.10` and 0.20 | criterion 4 | fails: at least one cell with 20 or more resolved above 5 % wrong. At 0.05 it already fails in two cells (section 1); the development seeds give two cells at 0.10 and 0.20 as well (`p04_analysis.txt` section 9) |
| `cap-only` on W3 seed 14 | `noise_factor = 0`, `max_rel_bar = 0.10` | criterion 2 | fails: `Real`, error 0.126 above the bar 0.031 |
| `noise-faint` | `noise_factor = 2e-3` (the response a thousand times too small) | criteria 2 and 4 | W3 seed 14 resolved and wrong; cells above 5 % |
| `estimate-low` | the estimate of criterion 8 fed 1e-3 times its value | criterion 8 | the median of estimate over planted noise 1e-3, outside [0.7, 1.4] |
| `estimate-high` | the estimate fed 1e3 times its value | criterion 8 | the 95 % quantile above 12 |
| `cap-open` | `noise_factor = 0`, `max_rel_bar = 3.0` | criterion 3 | all 300 noise-only and 9 entire series resolved: fails |
| `bar-shrunk`, `wrong-sigma`, `wrong-alpha`, `pair-by-ratio`, `window-early`, `window-short` | those of #191 and #206 | criterion 7 | as before; `bar-shrunk`'s silent cells printed |
| the rule on D6 qd/dd, D1 to D5, the pair cases | none: planted checks of the rule itself | criterion 7 | on the prototype, the only planted row whose kind changes is D6 f64 (`p04_analysis.txt` section 6); the other 71 keep it |

The prototype's value on noise-only and entire series: the smallest bar of the 309 rows is 0.383 (spread) and 1.346 (with
the noise term), all above the cap; `cap-open` shows the check can fail.

## 7. The option and the default

`Opts` gains `noise_factor: f64` (default 2.0; 0.0 turns the noise term off and skips the 32 refits) and `Opts::default()`
sets `max_rel_bar` to 0.10; `Opts::legacy()` is the locator of #206 (`noise_factor` 0.0, `max_rel_bar` 0.05), so the old
behavior stays reachable. `Location` gains `noise`, the estimate (0 when off), so the combination can be audited. The
default recommended in the pull request is the rule on. The change is visible to callers of `Opts::default()`: a result
can become `Unresolved` that was `Real` (the development seeds: the table of transitions old to new is a table of the runs
of record) and D6 in f64 becomes `Real`; the pull request says so, and the fingerprint constant changes.

## 8. The plan

1. This note is committed and pushed to `wip/i251-locate-signal` and posted on the issue; then `src/locate.rs` changes.
2. Held-out seeds 101 to 300 and the sweep seeds 1 to 100 are run for the first time with the implemented rule, one
   process at nice 19, signal on and off; the D6 grid, the 300 noise-only and 9 entire series likewise.
3. The results are added to this note (section 9) and to `locate_signal_output.txt`; the pull request is opened when the
   tests pass locally.

Not claimed: that the rule is right for series with multiplicative noise, for a larger K, or for any series that is not an
additive-noise sweep of a singular part; and no sentence of this note says a result is new.
