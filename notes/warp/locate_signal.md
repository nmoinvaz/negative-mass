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

## 9. Results of the runs of record

multisolver `feat/locate-signal`: e5ea954 `locate: add the noise of the series to the bar` and 0c07656 `locate: choose the
grids of the sweep from the environment` (from main e55701a) are the code of every run below except run 30; bdf7dd9
`locate: test the noise term with a control that shrinks it` adds a test only and is the code of run 30. The pull request
is nmoinvaz/multisolver#63; 028d78b (rustfmt wrapping) and b4d7e97 (one comment) follow bdf7dd9 and change no behavior. One process at
nice 19 per run, in systemd user units, with the machine's load average at 10 to 11. No constant of section 4 changed
after the first run of record. Raw: negative-mass-raw `I251-dh170` at `dcd745e5b`. Every number below is in
[`locate_signal_output.txt`](locate_signal_output.txt), which `bash I251-dh170/sys/make_output.sh` writes from the raw
logs, run from the root of negative-mass-raw. Status of every result: *numerical evidence*.

### 9.1 The pass criteria

Signal on is the default (`noise_factor` 2.0, `max_rel_bar` 0.10); signal off is `Opts::legacy()`, the locator of #206.

| | criterion | signal on | signal off | verdict |
|---|---|---|---|---|
| 1 | D6 in f64 | `Real`, ratio model, first order 24, degree 1; error of s 2.1e-4 (tolerance 1e-2), bar 5.3e-2; error of alpha 1.0e-2 (0.1), bar 2.7 (at most 100 tolerances) | `Unresolved`; fails the kind only (`["1 kind"]`) | met |
| 2 | W3 in f64, 100 times the noise, seed 14 | `Unresolved` (bar of s 1.22 against error 0.126) | `Real` with error 0.126 above the bar 0.027 (confidently wrong) | met |
| 3 | 300 noise-only and 9 entire series | all `Unresolved`, on both grids; the smallest bar of s over \|s\| on noise only is 1.35 (f64), 2.18 (dd), 1.91 (qd) on the default grid and 2.27, 1.71, 2.88 on the grid of #191 | as #206 (the legacy fingerprint covers these series) | met; the control `cap-open` resolves 100 of 100 noise-only and 3 of 3 entire series |
| 4 | sweep, seeds 1 to 100, both grids | default grid: 2486 resolved, 2485 right, 1 wrong; 25 cells with 20 or more resolved, none above 5 % wrong. Grid of #191: 2367, 2366, 1; 24 cells, none | default grid: 2370, 2340, 30; 26 cells, 2 above 5 % (W3 dd 1e3: 2 of 39; W3 qd 1e3: 12 of 28). Grid of #191: 2232, 2202, 30; 25 cells, the same 2 | met |
| 5 | the issue's control | without the noise term, `max_rel_bar` 0.10 breaks W1 f64 1e3 (2 of 21) and W3 qd 1e3 (13 of 51); 0.20 breaks W3 dd 3e2 (12 of 30) and W3 qd 1e3 (15 of 84); on W3 f64 seed 14 both give `Real`, error 0.126, bar 0.027 | the cap 0.05 breaks the two cells of criterion 4 | fires |
| 6 | held-out seeds 101 to 300, default grid, 200 series per cell | 4994 resolved, 4994 right, 0 wrong; 28 cells with 20 or more resolved, none above 5 % | 4744, 4709, 35; 28 cells, 1 above 5 % (W3 qd 1e3: 18 of 39) | met |
| 7 | the planted suite and the controls | `planted_suite` passes (it asserts #191's criteria 1 to 4 on the 69 gated rows, with D6 in f64 the 69th); `controls_fire` passes (the six controls of #191; it asserts the eight cells where `bar-shrunk` is silent, as in #206) | the only `FAILS` in the log is D6's control row | met; the silent list of `bar-shrunk-weak` changed (9.5) |
| 8 | the noise estimate over the planted noise: median in [0.7, 1.4], 5 % quantile at least 0.3, 95 % quantile at most 12 | seeds 1 to 100, both grids pooled (5 % quantile, median, 95 % quantile): f64 (2248 results) 0.559, 1.025, 2.446; dd (1677) 0.541, 1.045, 6.426; **qd (928) 0.562, 1.083, 539.787**. Held-out seeds: f64 (2265) 0.530, 1.062, 2.440; dd (1697) 0.538, 1.014, 1.745; qd (1032) 0.569, 1.161, 9.348 | | **NOT MET in quad-double** on seeds 1 to 100 (9.3); met on the held-out seeds; the controls `estimate-low` and `estimate-high` fire |
| 9 | backends, build, CI | the fingerprint of the results is 0xcc8a555fc5d8543f on the default build (run 10), with `--features portable` (run 17) and with `-C target-feature=+avx2,+fma` (run 18), and again at bdf7dd9 (run 30); 12 tests pass on each; `Opts::legacy()` gives 0x8fcffd3b32ed2d42 on each; the library and doc tests pass (run 14) | | met for the runs; rustfmt and clippy are not installed on the machine, so the pull request's lint job is their check: Rustfmt failed at bdf7dd9 (13 hunks of wrapping, in 028d78b), and every check passes at b4d7e97 |

`weak_sweep` is an ignored test that takes the grids and seeds from the environment (`LOCATE_SWEEP_GRIDS`,
`LOCATE_SWEEP_SEEDS`); run 15 exits 101 only because its assertion of criterion 8 fails in quad-double.

### 9.2 The sweep, by cell

Resolved results and confidently wrong results, signal off against on:

| seeds, grid | off: resolved, right, wrong; unresolved | on | right results, off to on |
|---|---|---|---|
| 1 to 100, default | 2370, 2340, 30; 6630 | 2486, 2485, 1; 6514 | +6.2 % |
| 1 to 100, grid of #191 | 2232, 2202, 30; 6768 | 2367, 2366, 1; 6633 | +7.4 % |
| 101 to 300, default | 4744, 4709, 35; 13256 | 4994, 4994, 0; 13006 | +6.1 % |

The verdicts that move, signal off (rows) to on (columns), seeds 1 to 100 plus seeds 101 to 300, default grid:

| off \ on | right | wrong | unresolved |
|---|---|---|---|
| right | 2317 + 4653 | 0 + 0 | 23 + 56 |
| confidently wrong | 14 + 11 | 1 + 0 | 15 + 24 |
| unresolved | 154 + 330 | 0 + 0 | 6476 + 12926 |

Of the 65 wrong results of the old rule, 64 become right (25) or `Unresolved` (39). The rule turns 79 right results
(1.1 % of 7049) into `Unresolved` and 484 unresolved ones into right. The cells where either rule has a wrong result, as
resolved results and wrong results (default grid):

| cell | seeds 1 to 100, off: resolved, wrong | on | seeds 101 to 300, off | on |
|---|---|---|---|---|
| W1 F64 3e2 | 2, 1 | 0, 0 | 5, 0 | 1, 0 |
| W1 F64 1e3 | 12, 2 | 15, 0 | 35, 0 | 39, 0 |
| W1 F64 1e4 | 100, 1 | 100, 0 | 200, 0 | 200, 0 |
| W1 F64 1e6 | 100, 1 | 100, 0 | 200, 0 | 200, 0 |
| W1 F64 1e9 | 100, 1 | 100, 0 | 200, 0 | 200, 0 |
| W2 F64 1e2 | 0, 0 | 0, 0 | 1, 1 | 0, 0 |
| W3 F64 1e2 | 1, 1 | 0, 0 | 5, 4 | 0, 0 |
| W3 F64 3e2 | 10, 1 | 8, 0 | 29, 1 | 18, 0 |
| W3 Dd 3e2 | 4, 4 | 0, 0 | 6, 6 | 1, 0 |
| W3 F64 1e3 | 56, 1 | 85, 0 | 100, 1 | 169, 0 |
| W3 Dd 1e3 | 39, 2 | 65, 0 | 88, 2 | 144, 0 |
| W3 Qd 1e3 | 28, 12 | 14, 1 | 39, 18 | 28, 0 |
| W3 Qd 1e4 | 100, 1 | 100, 0 | 200, 2 | 199, 0 |
| W3 Dd 1e6 | 100, 1 | 100, 0 | 200, 0 | 200, 0 |
| W3 Dd 1e9 | 100, 1 | 100, 0 | 200, 0 | 200, 0 |

The one confidently wrong result with the signal on is W3 in quad-double at m = 1e3, seed 83, in a cell of 14 resolved
results (13 on the grid of #191), below the 20 of the rule, so criterion 4 does not count it. `diag_qd/diag_seed83.log`:
ratio model, first order 24, degree 1; error of s 2.797e-2 against the bar 2.736e-2 (the error is 1.02 of the bar; with the
signal off it is 1.47 of the bar 1.904e-2); error of alpha 0.930 against the bar 2.29 (covered); noise estimate 3.3e-39. The
cell has 0 wrong of 28 on the held-out seeds, so 1 wrong of 42 resolved over seeds 1 to 300 (95 % upper limit of the share
0.108, one-sided exact). The cells of both grids are in the output file.

### 9.3 Criterion 8 is NOT MET in quad-double

On seeds 1 to 100 the 95 % quantile of the estimate over the planted noise is 539.8 in quad-double, against at most 12. It
is within the limits in f64 and double-double on both seed sets, and in quad-double on the held-out seeds (9.1).

One cell causes it: **W2 in quad-double, m = 1e9, on #191's grid** (first order 72, degree 1, ratio model). Its 100 results
are 11 % of the 928 pooled quad-double results. All 100 are `Real` and right. The estimate errs high there, so the bars
widen; no result in that cell is wrong. The cause is an unweighted ratio fit read through the equation-error residual:
`ratio_fit` is least squares on the ratios c_k / c_(k-1) with every row weighted 1, while the estimate is the
equation-error residual c_k - f(k) c_(k-1) of the top rows. The noise of row k of the ratio fit is
delta sqrt(1 + r^2) / |c_(k-1)|, so the weakest rows, at the start of the window, set the fit's error; W2's |c| grows 1.25
per order, and the large |c_(k-1)| of the top rows multiplies that error when the residual is read. This is the design of
section 4 and not a coding error.

The diagnostic (`diag_qd/`, read-only, scratch clone, 100 seeds per cell, quad-double). Estimate over planted noise (5 %
quantile, median, 95 % quantile, maximum), and the residual of the same cell on the noise-free series over the planted noise:

| cell | grid | results | estimate / planted | noise-free residual / planted |
|---|---|---|---|---|
| W2 1e9, first order 72 | #191 | 100 | 65, 488, 1051, 1179 | 2.1e-55 |
| W2 1e9, first order 96 | default | 100 | 1.08, 4.75, 10.3, 12.3 | 2.3e-55 |
| W2 1e6, first order 96 | default | 100 | 1.08, 4.75, 10.3, 12.3 | 5.5e-59 |
| W3 1e4, 1e6, 1e9, first order 24 | both | 100 each | 0.53, 0.90, 1.33, 1.67 | at most 3.7e-58 |
| W3 1e3, first order 24 | both | 14 and 13 | 0.50, 0.69, 0.85, 0.88 | 1.9e-64 |

* **Misfit was tested and ruled out.** Refitting the noise-free series in the same cell leaves a residual of at most 3e-55
  of the planted noise in every cell, so the estimate does not read a truncation misfit there. (These series are binomial
  series whose ratio is exactly linear in 1/k, which degree 1 fits.) Raw: `I251-dh170/diag_qd/`.
* **Post hoc diagnostic, not adopted.** The same cell on 30 seeds, refitted by least squares on the equation error itself,
  gives an estimate over planted noise of 0.50, 0.94, 1.38, 1.40 (5 % quantile, median, 95 % quantile, maximum), against
  93, 479, 1039, 1106 on the fit `locate` uses. It was found on the record after the run; nothing was tuned on it
  (`diag_wls_191.log`; recommended task 1).
* On the default grid the same cell chooses first order 96 and the estimate is 1.08 to 12.3 of the planted noise, so the
  tail follows the grid: the window decides it.

### 9.4 The held-out check of #252 (amendment A3; not an acceptance criterion)

The check is #252's `tests/locate_rounding.rs` (`multisolver_locate_rounding.diff`), applied in a scratch copy of the clone
at 0c07656 and not on the branch, with one switch added to the scratch copy: `LOCATE_ROUNDING_SIGNAL=off` selects
`Opts::legacy()` (`i252_heldout/signal_switch.patch`). `rounding_sweep`, shards 0/3 to 2/3: 288 cells of 100 series each,
180 gated and 108 stress columns (printed only), the series W1, W2, W3 in two variants, the null series E1 to E3 and N0. No
constant was changed after it. Raw: `I251-dh170/i252_heldout/`; the comparison is `sys/compare_a3.py`.

| | signal off | signal on | #252's run_06 |
|---|---|---|---|
| cells with counts equal to #252's (unresolved, right, wrong, none, resolved) | 288 of 288 | | |
| all cells: unresolved, right, wrong; resolved | 10813, 16173, 32; 16205 | 12039, 14974, 5; 14979 | 10813, 16173, 32; 16205 |
| 180 gated cells | 7199, 10790, 11; 10801 | 7226, 10773, 1; 10774 | |
| 108 stress cells | 3614, 5383, 21; 5404 | 4813, 4201, 4; 4205 | |
| gated cells above 1 wrong per 100 resolved | 2 (as #252) | **none** | 2 |

* **Off reproduces #252's counts exactly.** The two gated cells above the rule are #252's: W2d f64 at delta = 2.2e-12
  (2 wrong of 100 resolved, seeds 19 and 37) and E1 (no singularity) f64 at the same delta (1 wrong of 1, seed 73).
* **On, the gated cells meet the rule.** W2d f64 at 2.2e-12: 1 wrong of 100 (seed 19; seed 37 is right). E1 f64 at 2.2e-12:
  0 resolved. The one gated cell with a wrong result with the signal on is that one.
* **Null series.** None of the 108 cells of E1 to E3 and N0 has a resolved result with the signal on; one has with it off
  (E1 f64 at 2.2e-12, as in #252).
* **Stress columns (not gated), signal on:** W3d at delta = 1e-4 has 2 wrong of 100 in double-double (seeds 61, 96), 1 in
  f64 (seed 73) and 1 in quad-double (seed 14), the same seeds as with the signal off. The double-double cell is above the
  rule of 1 per 100. The signal does not change these results.
* **What the signal costs under this noise.** The gated cells lose 27 resolved results (10801 to 10774): 17 right and 10
  wrong. The stress cells lose 1199 (5404 to 4205, -22.2 %), 1182 of them right (-22.0 %). The largest losses are six W2
  cells, 100 of 100 resolved and right with the signal off and none resolved with it on: W2p and W2d in quad-double at
  delta = 1e-2 and 1e-4, and in double-double at 1e-2 (the listing of `compare_a3.py`). The cause is not measured; the
  estimate reads additive noise (limit 1).

No criterion of the issue is decided by this check, and no constant was changed from it.

### 9.5 Cost, discrepancies, changes

Time of `locate` on the cost test's cases, signal off and on (run 13, repeated in run 19; load average about 10):

| lane | off | on | change, run 13 | change, run 19 |
|---|---|---|---|---|
| f64 | 0.0091 s, 0.0094 s | 0.0127 s, 0.0130 s | +39.8 % | +38.8 % |
| double-double | 0.2428 s, 0.2471 s | 0.3036 s, 0.3053 s | +25.0 % | +23.5 % |
| quad-double | 3.1817 s, 3.3406 s | 3.6515 s, 3.8298 s | +14.8 % | +14.6 % |

The development numbers were +38.6 %, +18.4 % and +2.1 %. With `noise_factor` 0 the 32 refits are skipped.

Discrepancies, reported and not fixed quietly:

1. **Criterion 8 is not met in quad-double** (9.3).
2. **The control `noise-faint` of section 6** was not in `tests/locate.rs` at 0c07656, where runs 10 to 19 ran. It is in
   bdf7dd9 and fires: W3 f64 seed 14 is `Real` with error 0.126 above the bar 0.027, and the sweep rule breaks in W1 f64 1e3
   (2 of 21) and W3 qd 1e3 (13 of 51). Run 30 is the full file at bdf7dd9: 12 passed, fingerprint unchanged.
3. **The entire-function bars** differ from both ranges of the #206 note, as in section 1 of this note; verdicts are
   unchanged and the #206 note is not edited.
4. **`bar-shrunk-weak`** (the bars of the noise-free weak series times 1e-3) fires in 6 of 9 cells; #206's fired in 8.
   It is silent on W2 in double-double and quad-double and on W3 in f64 (silent in #206 too). On the noise-free W2 series
   the estimate is 2.1e-28 (dd) and 2.4e-54 (qd) and sets a bar of 2.7e-29 and 1.6e-56 against errors of 2.5e-33 and
   1.6e-64, so a bar a thousandth of that still covers the error. The raw README (implementation note 2) attributes the
   estimate to the model misfit over the window; that is not measured, and 9.3 finds no misfit in the noisy W2 cells.
   The planted `bar-shrunk` silent list is unchanged.
5. **A zero-row skip** in the first build of `noise_estimate` left no rows on quad-double entire function 3
   (sin(sqrt v) / sqrt v, whose top coefficients underflow), the bar was infinite and the series was `Unresolved` for that
   reason under the control `loose-bar` (2 of 3 entire series not `Unresolved` instead of 3 of 3). Found by
   `late_window_controls_fire`; the skip is removed (`I251-dh170/README.md`, implementation note 1).
6. **rustfmt and clippy are not installed** on the machine that ran this and there is no sudo; the code is formatted by
   hand to `rustfmt.toml` and the pull request's lint job is the check; it found 13 hunks of wrapping at bdf7dd9, fixed in 028d78b. The clone's `tests/locate.rs` has 13 added comment
   lines over 120 characters, as the file has 39 already.
7. **The clone has no `mutate` feature** that the task text named; the controls are options of the tests (README
   discrepancy A2).
8. **The quantile of the noise check.** A review comment on the pull request says the nearest-rank quantile is
   ceil(n q) - 1 and the check takes index round((n - 1) q), which can pick a different value (for 100 ratios with five
   low values it passes the 5 % quantile that the nearest rank fails). The comment of the function named the nearest rank
   and now describes what the code does (b4d7e97). The code is not changed, since that would change a check after the
   runs of record; the lowest 5 % quantile measured is 0.530 against the limit 0.3. Left to the coordinator.

### 9.6 Limits, added to section 4

(7) **Misfit is read as noise.** The estimate is the residual of the top rows of a fit, so where the truncation misfit of
the window exceeds the noise it reads the misfit, errs high and widens the bars. This is the bug the prototype showed
on D6 (raw README, bug 1), not measured elsewhere; the weak series of the sweep have none in the cells tested (9.3). (8) **Fit weighting.** A fit that does not
weight its rows as the residual does reads the noise high where |c| changes much over the window (9.3). (9) The estimate
reads additive noise; under #252's multiplicative noise the stress columns keep 1 to 2 wrong results of 100 in W3
(9.4). (10) The default is recommended from 9000 development series, the sweeps of 9.2 and one held-out set; a rate of 0
wrong in 28 resolved results has a 95 % upper limit of 10 % (limit 3).

### 9.7 Recommended tasks

1. **A noise estimate consistent with the fit.** What: replace the residual the estimate reads by one that matches the fit
   (the equation-error refit of the chosen cell, rows weighted by |c_(k-1)|, or a weighted ratio fit), and separate misfit
   from noise (for instance by the residual at two row counts). Why: criterion 8 fails in quad-double through an unweighted
   fit read through the equation-error residual, and the refit gives 0.50 to 1.40 of the planted noise on the failing cell
   (9.3). Acceptance: designed and tuned on development seeds (1001 to 1100) and judged on held-out seeds (101 to 300 and
   a set not yet used, 301 to 500); per lane the median of the estimate over planted noise is 0.7 to 1.4, the 5 %
   quantile at least 0.3 and the 95 % quantile at most 12 on both grids and both held-out sets; criterion 4 and the sweep
   rule hold; the control that feeds the estimate 1e3 times its value fails the check; the cost is stated as a signed
   percentage of the time of `locate`. Depends on the pull request of #251.
2. **The noise estimate under multiplicative noise.** What: weight the rows of the estimate by |c_k| and run #252's
   `rounding_sweep` on and off. Why: 9.4: W3d at 1e-4 keeps 1 to 2 wrong results of 100 resolved with the signal on, and
   W2's stress columns lose all their right results. Acceptance: on #252's gated cells at most 1 wrong per 100 resolved
   (the 180 cells meet it now) and no null series resolved; on the stress columns of W3d at most 1 wrong per 100 resolved
   in each lane (double-double has 2 now); the resolved results of the W2 stress columns reported against the 4205 of
   the signal on; a control that scales the estimate by 1e-3 fails the check. Depends on task 1 and on #252.

## Coordinator's review (#251)

Read: the design (f85265c, committed and posted before the first run of record), the rulings on criterion 8 (outcome (b)), the
results of section 9, the closing comment and nmoinvaz/multisolver#63 at b4d7e97. The files here are those the brief names.

Rerun on the Mac (aarch64, NEON backend of multidouble), in a worktree of the pull request at b4d7e97, into negative-mass-raw
`I251-dh170/mac_review`:

```
cargo test --release --test locate -- --nocapture --test-threads=2
```

- 12 tests pass and 5 are ignored (the sweep and report tests), 218 s. `bitwise_across_backends` gives the fingerprint
  0xcc8a555fc5d8543f with the signal on and 0x8fcffd3b32ed2d42 with `Opts::legacy()`, the values of runs 10, 17, 18 and 30 on
  dh170 (default, `--features portable`, `+avx2,+fma`): the results are bitwise the same on aarch64.
- One mutation: the default `noise_factor` set to 2e-3 (the response a thousand times too small, as the control `noise-faint`)
  in `src/locate.rs`. `bitwise_across_backends` fails (the fingerprint changes); `d6_f64_is_met` and
  `legacy_is_the_locator_of_206` pass, as they should (D6's bar is below the cap without the noise term, and legacy has none).

Not rerun: the sweeps of record, the held-out seeds and #252's `rounding_sweep`. Ruling on discrepancy 8: the noise check
keeps the index round((n − 1) q) it was run with, with its comment saying so (b4d7e97). A nearest-rank quantile is a follow-up,
since changing it now would change a check after the runs of record. Criterion 8 stays NOT MET in quad-double as stated in
section 9.3.
