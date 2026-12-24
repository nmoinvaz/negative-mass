# The singularity locator under rounding noise: weak singularities, noise-only and entire series with noise multiplicative on the coefficients

December 2026, issue [#252](https://github.com/nmoinvaz/negative-mass/issues/252), from #206's recommended task 2
([`singularity_locator_206.md`](singularity_locator_206.md), which follows [`singularity_locator.md`](singularity_locator.md)).
Code: a new test file `tests/locate_rounding.rs` in multisolver (main e55701a, `src/locate.rs` unchanged); the change is
the patch `multisolver_locate_rounding.diff`. Raw folder: negative-mass-raw `I252-negative-mass-sprite1`. Status words as in
AGENTS.md: **numerical evidence**; nothing is proved or certified.

## 0. Design (written before any run of record)

Everything in this section was fixed before the first run of record (section 0.9 lists what ran before it). Changes made
later are in "Amendments" at the end of the section, with the reason and the date.

### 0.1 Why this test

#206 tested `locate` on additive white noise, delta xi_k, with the signal's size m times that noise. A walker's rounding
noise is not that: it is a relative error on each coefficient it computes. #207 will hand `locate` such series. So the
series here are c_k (1 + delta xi_k): c_k the coefficients of a noise-free series in the lane's arithmetic, xi_k standard
normal, delta the relative size. Nothing here changes `locate`; #251 changes it on another machine.

### 0.2 The series

Lanes as in #206: f64 (K = 30 orders, c_0 ... c_K), double-double (K = 60), quad-double (K = 120); u = 2^-52, 2^-104,
2^-208 (`Real::UNIT`). For each lane, seed 1 ... 100 and each series type:

| id | c_k, before noise | truth |
|---|---|---|
| W1p, W1d | (1 - u/s)^alpha, alpha = -1, s = 1.25 | s = 1.25, alpha = -1 |
| W2p, W2d | alpha = -1/2, s = -0.8 | s = -0.8, alpha = -1/2 |
| W3p, W3d | alpha = 1/2, s = 1 | s = 1, alpha = 1/2 |
| E1, E2, E3 | exp(u), exp(-3u), sin(sqrt v) / sqrt v (series in v), as #206 | none |
| N0 | c_k = zeta_k, zeta_k standard normal from a second stream | none |

The `p` series are the pure singularities, formed by #206's recurrence c_k = c_(k-1) (k - 1 - alpha) / (k s) in the lane's
arithmetic. The `d` series are the same dressed as D1 to D6 of #191: multiplied by 1 / (1 + (u / tau)^2), tau = 4 |s|
(a pair of poles at +-i tau, whose algebraic effect on the coefficients is in 1/k), the product formed in the lane's
arithmetic. The entire functions are not dressed: a dressing adds poles, and then they have a singularity. N0 is the
null series: nothing to find, and every order is as noisy as the next.

Noise: c~_k = c_k (1 + delta xi_k) for k = 0 ... K, the product formed in the lane's arithmetic, delta and xi_k exact f64
values converted. xi_k from one generator G: xorshift64 (13, 7, 17), initial state `noise_state(seed, tag)` of #206's
`tests/locate.rs` (a fixed mix of the seed and a tag, 16 draws discarded), uniform w = ((state >> 11) + 1/2) / 2^53 in
(0, 1), and the normal z = sqrt(-2 ln w_1) cos(2 pi w_2) from two successive uniforms (Box-Muller, one normal per pair;
the f64 `ln` and `cos` of this machine's libm, so the last bit of a series may differ between platforms, and a cell
that depends on it would). The tag is 10000 (xi) or 20000 (zeta of N0) + 100 (index of the series type, 0 ... 9) + the lane's
index (0, 1, 2): every (series, lane, seed) has its own stream, and the same xi_k for every delta, so a cell's seeds
differ by the noise only through delta. #206's noise was uniform of unit variance; this one is normal as the issue says.

### 0.3 The amplitudes delta

delta is relative, so it is given in units of the lane's u. The grid, the same in u in the three lanes:

| column | delta | gated |
|---|---|---|
| j0, j2, j4, j6, j8 | u x 10^j, j = 0, 2, 4, 6, 8 | yes |
| a | the noise of #191's cases N1, N2, O8 and of #206: 1e-10 (f64), 1e-19 (double-double), 1e-38 (quad-double), that is 4.5e5 u, 2.0e12 u, 4.0e24 u | yes |
| s3, s2, s1 | 1e-6, 1e-4, 1e-2 in every lane (stress) | no, reported |
| z | 0: the planted baseline, one series per row, no seeds | see 0.6 |

Why this range. The lowest, u, is one rounding of a coefficient: no walker does better. A coefficient of order k comes out
of a recurrence or a Cauchy product of k terms, so the relative error accumulates to about K u (30 u, 60 u, 120 u): j2 is
that. A solve that cancels, as the implicit solves of the walkers do, loses digits in proportion to its condition number;
j6 and j8 stand for six and eight digits lost. I have **not measured** any walker's relative noise: #207 is where it is
measured, and the range is the plausible one, not a measured one. Column a is the noise #191 planted, which is larger than
u in every lane (in the lane's digits it is about 0.6 of u's exponent). The stress columns are far above any rounding:
they are there to show where the counts do change, so that the check of the gated cells is a check that can fail; they are
not part of the verdict. The grid is in decades because the noise-to-error amplification of the fits is a power law
(0.14 to 6.6 delta for a single singularity in #191), so a decade is the step at which a count can move from "all right" to
"all unresolved".

Rows: 10 series types x 3 lanes = 30 rows. Columns: 5 + 1 gated, 3 stress, 1 baseline. Gated cells: 180; stress cells: 90;
each 100 seeds.

### 0.4 Definitions (as #206's `Verdict`, `weak_counts` and `Out`)

`locate(c, &Opts::default())` (default grid 0.2 ... 0.8 K, `bar_factor` 2, `max_rel_bar` 0.05). Per result:

- **no location**: `locate` returns `None`. Counted apart, not resolved.
- **unresolved**: `Kind::Unresolved`.
- **resolved**: `Kind::Real` or `Kind::Pair`.
- **right**: `Kind::Real` and the distance of the located s from the true s at most the bar of s (alpha is not part of
  the verdict; the number whose error is within its bar is counted as `alpha covered`, as in #206).
- **confidently wrong**: resolved and not right: a `Pair`, or a `Real` whose error of s is above its bar (an error that
  is NaN is above). For a series with no singularity (E1 to E3, N0) there is no truth: the error is NaN, so **every
  resolved result is confidently wrong**, which is #206's criteria 4 and 5.

So per cell: unresolved + right + wrong + none = 100 and resolved = right + wrong.

### 0.5 Acceptance (each can fail)

- **A1 counts.** Each cell prints resolved, right, confidently wrong (and unresolved, none, and the seeds of the wrong
  ones) and the four counts sum to 100. Fails if a cell is missing or a sum is not 100 (checked by the assembling script).
- **A2 rate.** In every gated cell, 100 x wrong <= resolved (at most 1 confidently wrong per 100 resolved). Verdict:
  MET when no gated cell breaks it, NOT MET otherwise, with the cells listed. Also reported, not the verdict: the same rule
  pooled over the gated cells of a row, and over all gated cells, and for each row the largest column up to which the cell
  rule holds. (With 100 seeds, a cell with 99 or fewer resolved allows no wrong one, and one with 100 resolved allows
  one: the per-cell rule is the strict one, chosen so that a cell cannot hide a wrong result behind the resolved ones of
  another column.)
- **A3 wrong-location control.** The control of 0.7 fails the count check as designed.

### 0.6 Planted truth first, before any noisy cell

The planted cases are the six W series themselves, noise-free (column z), run first in the three lanes (18 cases), and
the same coefficients of a noise-free control series with a known answer. Pass criteria, written now:

- **P1.** Each of the 18 noise-free cases is **right** (resolved, error of s within the bar). A case that is not stops the
  work until the cause is known; no threshold is moved to make it pass. (If a dressed series is unresolved at delta = 0
  its cells have no baseline and the cause is looked for and reported; they are not quietly dropped.)
- **P2.** The closed form: the coefficients of W and of its dressing, summed at the point u_0 = 0.3 s (f64 lane), equal the
  closed form (1 - u_0 / s)^alpha / (1 + (u_0 / tau)^2) to 1e-13 relative (K = 30 truncation error 0.3^30 = 2e-16). This is
  independent of the recurrence and the Cauchy product that made the coefficients.
- **P3.** The generator: over 10^5 draws of G, the mean is within 4 / sqrt(n) of 0, the variance within 4 sqrt(2 / n) of 1,
  the excess kurtosis within 0.1 of 0; two (seed, tag) pairs give different streams.
- **P4.** The noise reaches the series: in f64 (K = 30) with delta = 1e-3, at least 29 of the 31 coefficients differ from
  the noise-free ones, and the relative differences have a root mean square within 30% of delta.
- **P5.** The count rule: the function that decides A2 returns ok on (wrong, resolved) = (0, 0), (0, 57), (1, 100) and
  fails on (1, 99), (2, 100), (1, 0).

### 0.7 Controls and their mutations

Each check above has a mutation, runnable as `LOCATE_ROUNDING_MUTATE=<name> cargo test --release --test locate_rounding
<test>`, and must make that test exit non-zero. The same mutations run inside the test `controls_fire`, which passes only
when each fires.

| mutation | what it does | must fail |
|---|---|---|
| `shift-s` | the planted singularity at 1.1 s, the truth left at s (a **wrong location**) | P1, P2, and the count check A2 on the planted cell: W1p, W2p, W3p in f64 at j2 (100 seeds): resolved at least 95 and wrong at least 95 of them |
| `flip-sign` | the planted singularity at -s | the same |
| `shrink-bar` | the bars times 1e-3 in the verdict | A2 on the same planted cells: wrong >= 50 in at least one of the three, where the unmutated planted cells have wrong = 0 |
| `loose-bar` | `max_rel_bar` = 1e300 | A2 on E1, E2, E3, N0 in f64 at j2: resolved = 100 of 100 in each |
| `xi-scaled` | xi times 1.1 | P3 |
| `drop-noise` | xi = 0 | P4 |
| `rate-loose` | the rule's 1 per 100 becomes 10 per 100 | P5 |

The planted cell of the control is chosen before the run: the f64 lane, column j2 (delta = 100 u), seeds 1 ... 100,
because noise there is far below the bars of a 10% shift and the unmutated counts should be right in all.
The wrong-location control is **A3**'s subject: `shift-s` and `flip-sign` must each make the count check fail
(wrong at least 95 of 100 at each of the three planted cells), with the unmutated check passing it (wrong 0).

### 0.8 Order and cost

1. Reproduce #206: `cargo test --release --test locate -- --nocapture`, then `weak_sweep` (ignored), against its section 6.
2. Write `tests/locate_rounding.rs`; run P1 to P5 and the mutations on the cheap tests.
3. One pilot cell, the most expensive one: quad-double, W1d, column j8, 100 seeds, timed; stop condition: a row of ten
   columns must project under 20 minutes per process; if it does not, the rows are split over more processes (at most 4
   at a time, `nice -n 10`, `OMP_NUM_THREADS=1`) by column, not by thinning seeds.
4. The sweep: the 30 rows in 4 shards, each cell printed as it finishes (`CELL` lines), logged in the raw folder.
5. `assemble.py` (raw folder) reads the `CELL` lines, checks A1, evaluates A2 with its own copy of the rule, writes
   `locate_rounding_output.txt`, and exits non-zero if A1 or A2 fails.

### 0.9 What ran before this section was saved

Reproduction of #206 (step 1): its tests passed as in its note (9 passed, 4 ignored; raw `run_01_*`); its `weak_sweep` was
started (raw `run_02_*`). Nothing of this design's series had run.

### Amendments

- **A1** (before any run of this design's series). P4's root mean square is pooled over the 100 seeds (3100 coefficients),
  not taken per seed: one seed's 31 draws have a root mean square that varies by 13%, so a 30% band on one seed would fail
  by chance about 1 time in 60. The per-seed part, at least 29 of 31 differ, stays per seed. The recurrence of the weak
  series is formed as c_(j-1) x ((j - 1 - alpha) / j) x (1 / s), one rounding order different from #206's `part_series`
  (which works with real and imaginary parts); the coefficients are the same to the lane's rounding. The columns and the
  rows are as in 0.3; the filters of the sweep (`LOCATE_ROUNDING_SHARD`, `_SERIES`, `_LANES`, `_COLS`) only select cells.
- **A2** (written **after** the sweep of record, run_06, and before the diagnostics; not part of A1 to A3 and not able to
  change their verdicts). The sweep of record broke the rule in two gated cells (W2d f64 j4, E1 f64 j4); the stress columns
  never reached a cell where the locator stops resolving a weak series (1% noise still resolves). To say whether the two
  cells are a rate or a fluke of 100 seeds, and where resolution ends, two diagnostics, both printed in the same `CELL` form
  and not gated by the verdict:
  - **D1** more seeds: seeds 101 ... 1100 (1000, disjoint from the record's) in the f64 and double-double lanes for every
    series and every column; and in quad-double the column a only (the noise is linear in delta there and the seed that is
    wrong in one column is wrong in all, see the table of wrong seeds), so one column and 1000 seeds fit the cost.
    `LOCATE_ROUNDING_SEEDS=101..1100`. The rate rule is applied to the 1000 as it is to 100 (100 wrong <= resolved).
  - **D2** the amplitudes past the stress columns, delta = 3e-2, 1e-1, 3e-1, 1 in every lane, 100 seeds, all series:
    `LOCATE_ROUNDING_EXTRA=1`, columns `x3e-2`, `x1e-1`, `x3e-1`, `x1e0`.
  The code changes for them (the two environment variables) leave the cells of the record unchanged; the first diagnostic
  re-runs W2d f64 and E1 f64 on seeds 1 ... 100 and must give the record's counts.

## 1. Answer

**The rate rule is not met: 2 of the 180 gated cells break it.** W2d (the dressed alpha = -1/2 singularity) in f64 at
delta = 2.2e-12 has 2 confidently wrong results of 100 resolved, and the entire function E1 in f64 at the same delta has 1
resolved result of 100, which is wrong (there is no singularity). The other 178 gated cells keep it. The counts (A1) are in
every cell, and the wrong-location control fails the count check as designed (A3). The planted baseline is right in 18 of
18 (P1). Status: **numerical evidence**.

Over the 180 gated cells (delta from u to 1e-10, 1e-19 and 1e-38 in the three lanes) `locate` resolved 10801 series and 11
of the results were confidently wrong: 0.10%. Those 11 are 5 noise draws, because a draw is wrong in every column in which
its error and its bar are in the same ratio (the error and the bar are both proportional to delta below about 1e-4).

| | |
|---|---|
| weak singularities, gated | 108 cells, 10800 series: all resolved and 10 wrong (4 draws) |
| series with no singularity, gated | 72 cells, 7200 series: 1 resolved (E1, f64, seed 73), wrong |
| weak singularities, 1000 more seeds (D1) | per draw 0.43% wrong in f64, 0.28% in double-double, 0.03% in quad-double; the worst cell has 9 of 1000 |
| series with no singularity, 1000 more seeds (D1) | 3 resolved of 48000 in f64 and double-double and 0 of 4000 in quad-double |
| where the weak series stop being resolved (D2) | between delta = 3e-2 and 3e-1; near it 2% to 8% of the resolved are wrong in quad-double and in double-double up to all of them |

So the locator is right on weak singularities under relative rounding noise in 99.5% or more of the noise draws and says
`Unresolved` for noise only and for the entire functions, but not always: the chance of a confident wrong result is of the
order of the 1 per 100 that the issue allows, a little under it in the worst cells (9 of 1000), so a cell of 100 seeds
breaks the rule by chance: with a wrong rate of 0.9% two or more wrong of 100 has a chance of 23% (section 8 of the
output). Where the noise is far above any rounding the rate is higher (section 4).

## 2. Acceptance and checks

| criterion (section 0.5 and 0.6) | verdict | number (all in `locate_rounding_output.txt`) |
|---|---|---|
| A1 counts of resolved, right, wrong in each cell | met | 288 cells (180 gated, 90 stress, 18 baseline); the counts of every cell sum to its seeds; `assemble.py` fails on a missing cell and on a bad sum (section 3b of the output) |
| A2 at most 1 wrong per 100 resolved, each gated cell | **NOT MET** | W2d f64 j4: 2 wrong of 100 (seeds 19, 37); E1 f64 j4: 1 wrong of 1 (seed 73); the rule pooled over all gated cells holds: 11 of 10801 |
| A3 a wrong-location control that fails | met | `shift-s` and `flip-sign`: at least 95 resolved and at least 95 wrong in each of W1p, W2p, W3p (f64, delta = 100 u); unmutated, 0 wrong; the test `a3_planted_cells_obey_the_rule` exits 101 under each |
| P1 noise-free W series are right | met | 18 of 18 |
| P2 series against the closed form | met | all six at 1e-13 |
| P3 generator, P4 noise reaches the series, P5 the rule on planted pairs | met | pass; `xi-scaled`, `drop-noise` and `rate-loose` make them exit 101 |
| each mutation fails the check it is for | met | 11 of 11 runs exit 101; the 8 unmutated tests exit 0 |
| #206 reproduced | met | 9 passed and 4 ignored; `weak_sweep` equals section 6's table in all 9 rows, 2340 right and 30 wrong (default grid), 2202 and 30 (grid of #191) |

The controls ran on the final source; the sweep of record ran on the source before the two diagnostics' environment
variables and formatting were added, and the same counts came out of the final binary on its cells (run_17).

## 3. The sweep of record

288 cells, 100 seeds, in three shards (two exited 101, the gate). Everything gated is listed in section 3 of the output;
the confidently wrong results of the gated columns are in its section 3c:

| series | lane | columns | draw | model, first order, degree | error of s over its bar |
|---|---|---|---|---|---|
| W1p | Qd | j4, j6, j8, a | 97 | ratio, 24, 1 | 2.79 in each |
| W3p | f64 | j4, j6, j8, a | 58 | three-term, 6, 2 | 1.04 to 1.05 |
| W2d | f64 | j4 | 19, 37 | three-term, 21, 2 | 1.69, 3.74 |
| E1 | f64 | j4 | 73 | three-term, 6, 9 | no truth; the bar of s is 4.9% of the radius, of alpha 63.8 |

Three things in it.

- **A wrong draw stays wrong.** The same xi_k are used at every delta, and the error of s and its bar both scale with
  delta below about 1e-4. W1p in quad-double, draw 97, is 2.79 times its bar at j4, j6, j8 and a alike. So the 100 seeds of
  a row are 100 noise draws, not 100 draws per column: counting the columns of a row as independent inflates the pooled
  resolved count (6 times for the six gated columns), and the right count to quote for a rate is per draw (section 4b of
  the output).
- **The misses are small.** The error is 1.04 to 3.74 times a bar that is already 2 times the largest disagreement of the
  neighbors. The bar is an estimator range (#191); the neighbor windows overlap in their rows, so noise that they share
  does not show as disagreement. That is a reading of the numbers, not tested here: no run changes the grid or the windows.
- **The wrong null result is at the edge of the cutoff.** E1 in f64 at j4: the three-term fit of degree 9 at the earliest
  window finds a real singularity at |s| = 0.091, bar 0.0045: 4.9% of |s| against the cutoff of 5%. The
  smallest bar of s over |s| of #206's noise-only series was 0.38. Of the three resolved null results of D1, the bar of
  alpha is 1.11, 10.4 and 10.7 (section 4c of the output) and of the one in the record 63.8; no right result of the record
  is near that, but the bar of alpha of the right results was not tabulated, so a rule on it is a follow-up, not a finding.

The stress columns (delta = 1e-6, 1e-4, 1e-2, not gated) break the rule in 4 cells, all dressed series in double-double
or quad-double (W2d Dd s6 and s4, W2d Qd s4, W3d Dd s4: 3, 3, 5 and 2 wrong of 100). At 1e-2 no weak series has a wrong
result in any lane.

## 4. Diagnostics after the record (A2 of the design)

**D1, 1000 more seeds.** In every gated weak cell of f64 and double-double the 100 wrong per 100 resolved rule holds at
1000 seeds; the largest count is 9 of 1000 (W2d f64 j4, W1p Dd j4). W2d f64 j4, which broke it at 100 seeds, has 9 of 1000 (within the rule), and E1 f64 j4, the other, has 0 resolved of
1000. The null series break the rule at two cells of the 1000-seed runs: E2 f64 j4 (2 resolved, draws 463 and 1090) and E1
Dd j2 (1 resolved, draw 451). Counting the record, 4 null draws are resolved in 1100 draws per cell of 48 cells of f64 and
double-double, each in a single column; none in quad-double (4000 draws in the column a, 100 in each column of the record).
The weak series are within the rule at 1000 seeds and the null ones are not, by 3 results in 48000.

**D2, delta = 3e-2, 1e-1, 3e-1, 1.** (not gated; unresolved / right / wrong of 100)

| series (lane) | 3e-2 | 1e-1 | 3e-1 | 1 |
|---|---|---|---|---|
| W3p (f64) | 59 / 41 / 0 | 98 / 2 / 0 | 100 / 0 / 0 | 100 / 0 / 0 |
| W3p (double-double) | 19 / 81 / 0 | 83 / 17 / 0 | 100 / 0 / 0 | 100 / 0 / 0 |
| W3p (quad-double) | 1 / 99 / 0 | 57 / 40 / 3 | 100 / 0 / 0 | 100 / 0 / 0 |
| W2d (quad-double) | 1 / 99 / 0 | 65 / 33 / 2 | 100 / 0 / 0 | 100 / 0 / 0 |

The weak series are resolved up to about 3e-2 relative noise (f64: 38 to 47 of 100) and gone by 3e-1, in every lane (all 18
weak rows are in section 5 of the output); a relative noise is far gentler than #206's additive one, whose weak series
were first resolved at 100 to 300 times the noise's size. Near the loss of resolution the wrong results are 2% to 100% of
the resolved ones (quad-double at 1e-1: 1 to 3 wrong of 35 to 43; double-double at 3e-1: 2 wrong of 2 for W2p and W3d).
This is far above any rounding: delta = 0.1 is 4.5e14 u in f64 and 4.1e61 u in quad-double. Every null series (E1 to E3, N0)
is `Unresolved` in all 48 diagnostic cells.

## 5. Where this disagrees with what was written before the runs

- Section 0.3 expected the stress columns (up to 1e-2) to show the counts changing. They did not for the weak series:
  none is lost at 1e-2. D2 was added after the record for that (A2); the amplitudes beyond are not rounding.
- Section 0.5 chose the per-cell rule, which a 100-seed cell breaks by chance at a wrong rate near 1%. It is kept, and the
  verdict is NOT MET under it. Under the pooled reading (11 of 10801) the rule holds; the pooled count repeats a draw
  across columns (section 3).
- #206's noise was uniform of unit variance and this one is normal, as the issue says; the streams differ, so the cells
  are not comparable seed by seed with #206's.

## 6. What was not done

- Measuring a walker's relative rounding noise (#207). The range of delta is a stated one, not a measured one.
- An independent locator on the same series. P2 (the closed form) is independent of the series' recurrence; the counts come
  from `locate` alone, against truths set by construction.
- Why the bar misses (overlapping windows) and a rule that would catch the null results (a bound on the bar of alpha): not
  tested; `src/locate.rs` was not changed (#251 changes it).
- Quad-double with 1000 seeds in the columns other than a (95 s per cell): a draw that is wrong is wrong in every column
  below 1e-4, so one column carries it.
- Octo-double has no case, as in #191 and #206.

## 7. Reproduce

```
cd multisolver   # main e55701a plus multisolver_locate_rounding.diff (tests/locate_rounding.rs)
cargo test --release --test locate_rounding                       # P1 to P5, the planted cells, controls_fire
LOCATE_ROUNDING_MUTATE=shift-s cargo test --release --test locate_rounding a3_planted -- --exact   # exits 101; also flip-sign, shrink-bar, loose-bar (a2_null...), xi-scaled, drop-noise, rate-loose
for i in 0 1 2; do LOCATE_ROUNDING_SHARD=$i/3 cargo test --release --test locate_rounding rounding_sweep -- --ignored --nocapture --test-threads 1; done
LOCATE_ROUNDING_SEEDS=101..1100 LOCATE_ROUNDING_LANES=F64 cargo test --release --test locate_rounding rounding_sweep -- --ignored --nocapture   # D1
LOCATE_ROUNDING_EXTRA=1 LOCATE_ROUNDING_COLS=x3e-2,x1e-1,x3e-1,x1e0 cargo test --release --test locate_rounding rounding_sweep -- --ignored --nocapture   # D2
# in negative-mass-raw/I252-negative-mass-sprite1: ./make_output.sh locate_rounding_output.txt   (exit 1 while A2 fails)
```

Logs of record in `I252-negative-mass-sprite1`: `run_01`, `run_02` (#206), `run_03` and `run_15` (planted checks), `run_04` and
`run_16` (mutations), `run_05` (pilot, 9.5 s for 100 quad-double seeds), `run_06` (the sweep), `run_07` and `run_17`
(regression of the failing cells), `run_08` to `run_10` (D1), `run_11` and `run_12` (D2), `run_13` (`assemble.py`
controls), `run_14` (fmt, clippy).


## Coordinator's review (#252)

- **Scope.** The branch adds this note and its output, and one line in §9 of `singularity_locator_206.md`. The test is
  multisolver's new `tests/locate_rounding.rs`, test-only, with `src/locate.rs` unchanged. It is on
  [multisolver#62](https://github.com/nmoinvaz/multisolver/pull/62) (commit 3647fc5), not merged. The design was saved
  at 19:03:55 local time, before the pilot (19:04) and the sweep of record (ending 19:09). A2 was saved at 19:10, after
  the record, and its diagnostics are labeled as such.
- **Rerun on the Mac** (aarch64; the sprite is x86_64), raw `I252-negative-mass-sprite1/mac_review`. The gated sweep in
  three shards exits 101, 0 and 101, as on the sprite. All 288 cells give the same counts, wrong seeds, median bar and
  median error. `LOCATE_ROUNDING_MUTATE=shift-s` fails `a3_planted_cells_obey_the_rule`. The 8 default tests pass on the
  default build and with `--features portable`, and fmt and clippy (`--all-targets -D warnings`, default and portable)
  are clean.
- **Verdict.** A2 is **not met**: W2d f64 at δ = 100² u has 2 wrong of 100 resolved, and E1 f64 at the same δ has 1 of 1.
  The per-cell rule stays as declared. The pooled count (11 of 10801) is reported, not used as the verdict. D1's 1000
  seeds put the wrong rate of a weak series at 0.43 % per draw in f64, 0.28 % in double-double and 0.03 % in quad-double.
  At that rate a 100-seed cell breaks the rule by chance. D1 also resolved null series 4 times in 1100 draws per cell.
- **What it means for #207.** Under relative rounding noise, `locate`'s bar alone does not keep confident wrong results
  below 1 % per cell in f64. #251's noise-propagated bar is to be run on these series as a held-out check (ruling on
  #251, 2026-12-24).
- **Status.** All counts are *numerical evidence*.
