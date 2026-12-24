# Is the complex pair at #207's κ-curve records real? A reading in the complex plane without `locate` (#307)

Status words as in AGENTS.md. Nothing below the heading "Results" exists when this section is committed: it is the
design, fixed before any run of record. Prose is wrapped at about 120 characters.

## Design

### The question

#207 put multisolver's `locate` into the conical walkers. At ten of the 126 `a3->0` κ-curve records
(`conical_offgrid.md` §11) it reads a complex pair of singularities, x* ± iδ with δ about 1e-14 to 1e-12 (x units),
where #167's f64 fit read a real singularity. At (1.5, 1e4) the double-double lane reads a real one and the quad-double
lane a pair. `locate`'s error bar is an estimator range. Question: for each of the 11 points below, does the solution
that the lane was following, continued by a method that shares nothing with `locate`, have two conjugate branch points
at distance δ from the real axis (a **pair**), or one on the real axis (**real**)?

The answer is *numerical evidence* about the solution of the ODE N = 0 through the lane's state. It does not decide
whether the lane's rounding made the pair: that is the spread of the state variants below. #203 (rank-continuity labels,
dh370) is not this task; the closing comment says whether a verdict bears on its labels.

### The 11 points and their states

| point | lane | records |
|---|---|---|
| (2, 1e4), (−2, −1e4), (4, 3e4), (8, 1e5), (128, −1e6) | dd | end `TINYSTEP` |
| (5, 3e4), (12, 1e5), (24, 3e5), (64, 1e6), (128, −3e6) | dd | pass the curve, end `F->0` |
| (2, 3000) and (−2, −3000), one point | dd | #167's `walk.rs` ends `NONFINITE`; in `offgrid` they end `F->0` at 1.2014264 |
| (1.5, 1e4), the pilot | dd and qd | dd `a3->0`, qd `TINYSTEP` |

The state (F, F′, F″) and x at each step at which the library is called come from one traced `offgrid scan` per point,
the main arm of I207-mac `run_07`: the crate at main 5423e35 built with `--features=locate_lib` and two `eprintln!`
statements (a `STATE` line with the lane's exact parts and x as bits; a `LOC` line per field with the library's
reading). The patch is a scratch build outside the repository; its diff, the outputs and the driver are in the raw
folder `I307-dh170/trace/`. The walk's steps do not depend on the locator, so the traced walks are the I207 records:
check `trace_matches` compares each trace's ending, x_last and step count with the I207 dump's.

**Start state of a point.** The state at the first traced step at which any of the three fields reads `Pair` (the step
where the library first reads the pair). x is an exact double and F, F′, F″ are the exact sums of the lane's parts, held
in mpmath.

**Variants.** `project` (primary): F″ is moved onto N = 0 by Newton in the cubic's root nearest the lane's, at the start
and at every step. `raw`: no projection; the series then solve N = N₀, N₀ the lane's residual, as the lane's own steps
do. N is ill conditioned in F″ here, so the lane's relative residual of about 3e-32 (double-double) is a F″ shift of
about 1e-21 relative; the two variants show how much the verdict depends on that.

### The library's reference reading

Taken from the `LOC` lines, in x units (the series' variable s is scaled by ρ^k with ρ a power of two per field, and by
the step's length l: Im = im·ρ·l). **Rule.** At the traced steps at which all three fields read `Pair` and the model's
α(F) is in [2.45, 2.55], the reference Im s is the median over those steps of the three fields' Im s, and x* the median
of the centre plus Re s. If no step qualifies (dd at (1.5, 1e4)), the median over the last ten steps with a `Pair`
field; the reference of (1.5, 1e4) is the qd lane's. The reference is an estimator range of the library, not a bound. It
is printed by `pair_check.py` into `pair_check_output.txt` before my method's readings, and it was computed before my
method's results were seen.

### The method

Own code, no `locate`, no window or degree fit of the library, no multisolver or multishoot code, no walker step
planner, none of the lane's arithmetic. In `pair_check.py`:

1. **Series.** The Taylor series of F, F′, F″ at a centre z (real or complex), in t = η − z, from a state on N = 0, in
   mpmath. N is the 32 monomials F^a F′^b F″^c η^m of `tables.rs`, typed in `pair_check.py` and compared with
   `det_classify.conical_N` (check `n_terms`). Order n of N is linear in the new coefficient F″_n, so it is solved by
   one division by ∂N/∂F″ at the centre; the products are kept incrementally, O(n) per monomial per order.
2. **Ladder (stage 1).** From the start state, step on the real axis in the direction −1 (the walkers'), by h = ratio ×
   R, with R = 1/max |c_n|^(1/n) over the last six orders and the three series (an underestimate of the radius by
   n^((1+α)/n), about 7 to 17 %). Each node holds x, the state and R. Stop when R < 1e-3 × the reference Im s (`rstop`),
   when R has risen at three nodes in a row after its minimum (`crossed`), or at 400 nodes. A pair makes R plateau near
   δ and then rise: the ladder crosses x*. A real singularity makes R fall by the factor 1 − ratio per node with no end.
3. **Reading (stage 2).** At each of the five nodes of smallest R among those with R ≤ 2 R_min (for `rstop`, the last
   five nodes), evaluate the node's series at z_c = x + i h with h = 0.3 R (the state at z_c is the series' value;
   truncation 0.3^K), and expand the solution at the complex centre z_c. The nearest singularity z_b⁺ is then read from
   the ratios r_k = c_{k−1}/c_k = w (1 + (1 + α)/k + O(k⁻²)), w = z_b − z_c, by an exact polynomial fit in 1/k through p
   + 1 equally spaced orders in the last 0.4 K and 0.6 K orders, p = 2, 3, 4, for each of the three series: 18 readings
   per node, each giving z_b = z_c + w and α. For a real singularity at x_r the offset is exactly Im w = −h, so Im z_b =
   0; for a pair Im z_b = δ. The conjugate singularity is farther from z_c by the factor (d₊/d₋)^K ≤ 0.75^100 in
   contamination. Its reflection needs no second reading: F is real on the real axis.
4. **Circles (secondary, reported).** The estimated radius of the disc at x is R = b̂ √((x − x*)² + δ²) for a pair, with
   b̂ a constant of 1.1 to 1.3 (the n^((1+α)/n) factor of the radius estimate). A least-squares parabola R² = a (x −
   x₀)² + b (x − x₀) + c over the nodes with R ≤ 4 R_min gives x* = −b/2a and δ_circ = √(c − b²/4a) / √a (b̂ = √a is
   fitted, not assumed). This is the idea of choptuik-large-d#1233 (Taylor discs along the real axis whose circles meet
   at a pair off it; read as data, the code here is my own). It shares nothing with the complex-centre reading except
   the series. Plants must pass it at 5 % of δ and 1 % of δ in x*; on the real points it is reported, and a difference
   of more than 25 % from the complex-centre reading is a discrepancy, reported and not deciding.

**Runs.** A: K = 100, ratio 0.4, 80 digits. B: K = 160, ratio 0.3, 120 digits (a different step grid, series order and
precision). Each in the two variants: four runs per point. Python 3.14.10, mpmath 1.3.0 with the gmpy2 2.3.2 backend
(the venv has no gmpy2; `uv run --with gmpy2==2.3.2`), sympy 1.14.0 for the plants' tables. Settings were fixed on a
prototype run on planted pairs at δ = 3e-10 (not one of the plants of record) and on N's residual. The prototype also
ran at (2, 1e4), the first point read, before this section was written: `project` and `raw` both read a pair with I =
1.14796e-14 against the library's 1.1480e-14 (x* = 1.72388177918515 in both); that was seen before the thresholds below
were fixed, and the thresholds were set from the plants. The other ten points were not run on the prototype.

**What it shares with the crate.** The polynomial N (typed from `tables.rs`, checked against `det_classify.conical_N`,
which `tables.rs` is generated from: an error in N itself is in both) and the start state with the lane's rounding.
Nothing else.

### Error bars

Per node: **e_node** = max − min of Im z_b over the 18 readings, a spread over fit choices and over the three fields.
Per run: I = the median of the nodes' medians; **e** = max(max e_node, max |I_node − I|). Between runs: the spread (max
− min)/median of I over the four runs, a spread over stepper settings and state variants. None is a bound; nothing here
is a rigorous enclosure.

### The rule (before the runs)

A run reads **pair** iff it ends `crossed`, I ≥ 10 e and 0.8 ≤ R_min/I ≤ 2.0. It reads **real** iff it ends `rstop` and
|I| ≤ 3 e. Otherwise **unresolved**. A point is **pair** (or **real**) iff all four runs read it, and for a pair the spread of I
over the four runs is ≤ 10 %; otherwise **unresolved**, with the readings listed. A pair **agrees with the library** iff
0.5 ≤ I / (the library's reference Im s) ≤ 2 (the bar of #307), otherwise it **differs**, and both are reported. α of
the three series, x* and the circle reading are reported with every verdict; α is not part of the rule. A real verdict
at a point the library reads as a pair is a discrepancy, reported and not resolved here.

### Plants, through the same code path (before any real point)

Same series generator, ladder, reader and rule; only the monomial table differs, built by sympy from exact rationals. x₀
= 1.7238817791851557, the first x of (2, 1e4)'s record. With L = F″ − F/3 − F′/2 − 5/2 − (3/7)(η − x₀) and b₀ = 1e-8/δ,
the table is the expansion of (core) × (F″ − 1000), the second factor putting a far third root so that the cubic is a
cubic:

| plant | core | the singularity is exactly |
|---|---|---|
| pair δ = 1e-9, 1e-11, 1e-13, 1e-15 | L² − b₀² ((η − x₀)² + δ²) | the branch points x₀ ± iδ |
| real fold | L² − b₀² (η − x₀), δ = 1e-11 | the branch point x₀ |
| real log | (η − x₀) F″ − F′ − (η − x₀)(1 + F/3) | the regular singular point x₀ |

Why exact. On the first root F″ − F/3 − F′/2 = 5/2 + (3/7)(η − x₀) ± b₀ √Q (Q = (η − x₀)² + δ², or η − x₀ for the fold)
is a linear ODE with entire homogeneous solutions (e^{λη}), so every solution through any state is analytic wherever √Q
is, and has the local form (η − z_b)^(5/2) at a zero z_b of Q (F″ ~ √): α = (2.5, 1.5, 0.5) for F, F′, F″. The state at
the start is F = 1, F′ = 1/3 and F″ on the root, x = x₀ + 2000 δ (the fold and log start at x₀ + 2e-8); N there is
checked to be below 1e-60 relative (check `plants_exact`). For the log plant the ODE is linear with polynomial
coefficients and the only singular point is η = x₀ (the coefficient of F″); its solutions have F″ ~ ln(η − x₀), α = (2,
1, 0). **Limit:** that singularity is a fixed point of the ODE, and the κ-curve end is movable; the reader sees only the
series, but a fold or a pair that moves with the state is not planted. The tolerances, from the prototype's scale and
fixed here: pair: |I/δ − 1| ≤ 1e-3, |x* − x₀| ≤ 1e-3 δ, |α(F″) − 0.5| ≤ 0.02, |α(F) − 2.5| ≤ 0.05, circle reading within
5 % of δ and 1 % of δ in x*; real:
|x* − x₀| ≤ 1e-2 R_last, α(F″) within 0.02 of 0.5 (fold) or 0 (log), α(F) within 0.05 of 2.5 or 2.
Every plant must be classified right by the rule, in all four run settings.

### The control and the mutations

**Control.** A planted pair read as real must fail the check. `--mutate=im-zero` sets Im z_b := 0 in the reader (the
offset's imaginary part forced to −h): every planted pair then reads Im = 0 at a ladder that crossed, which the rule
calls unresolved, and the check `plants_classified` fails (exit 1) for the four planted pairs. Each mutation is run in
its own process by the default invocation (`--no-controls` skips them), and the measured failing set is compared with
the one declared here: a mutation whose measured set differs fails the run. Each check below fails under at least one
mutation.

| `--mutate=` | what it breaks | predicted failing checks (values from the prototype, not of record) |
|---|---|---|
| `im-zero` (control) | Im z_b := 0 | `plants_classified` at the four pairs; the fold and the log still pass |
| `h-zero` | reading centre on the real axis, h = 0 | `plants_classified` at the four pairs: the conjugate singularities are equidistant, the ratios r_k oscillate, and the prototype reads I/δ = 2.6e-37 with I/e = 2e-6; fold and log still pass (one singularity) |
| `q-scale` | the pair table has δ² × 1.21 and its start state is on that table's root; the truth stays δ | `plants_location` and `plants_circle` at the four pairs: the singularity is at 1.1 δ exactly (√1.21), against 1e-3 and 5 %; `plants_exact` and `plants_classified` still pass |
| `k-small` | K = 20 in the reader | `plants_location` and `plants_classified` at the four pairs: the prototype reads I/δ = −0.053 with e/I = −310 (unresolved); the fold and the log are not claimed |
| `circle-b1` | the circle reading takes b̂ = 1 | `plants_circle` at the four pairs: δ_circ/δ = 1.29 (K = 100) and 1.18 (K = 160) against 5 %, unmutated 0.994 and 1.007 |
| `ratio-big` | ladder ratio 0.9 | `node_residual` and `plants_location` at the δ = 1e-9 pair (the prototype's values, at δ = 3e-10: the stepped state's relative N is 4.6e-12 against 1e-30, and the ladder ends `crossed` at R_min/δ = 451 with I/δ = 0.078); other plants and points are not claimed |
| `gen-off` | ∂N/∂F″ × 1.001 in the series generator | `series_residual` at the δ = 1e-9 pair (the prototype's values, at δ = 3e-10: 2.3e-17 against 1e-30, unmutated 6e-62); other plants and points are not claimed |
| `plant-state` | the pair plant's start state uses 1.1 δ in its root | `plants_exact` at the δ = 1e-9 pair (the prototype's values, at δ = 3e-10: N/Σ\|terms\| = 1.6e-21 against 1e-60, unmutated 6e-82); other plants are not claimed |
| `n-sign` | the coefficient of F F″³ η² (−2 → +2) in the typed real table | `n_terms` and `state_on_n` at all 14 traced states (the 11 points, (1.5, 1e4) in both lanes, the mirrors): at (2, 1e4) N/Σ\|terms\| = 0.25, against 3e-32 unmutated and the bounds 1e-28 (dd), 1e-58 (qd) |
| `n-coef` | the same coefficient × (1 + 1e-6) | `n_terms` and `state_on_n` at (2, 1e4): 1.3e-7 against 1e-28; the other points are not claimed |
| `mirror-sign` | the mirror points' F″ is read with its sign flipped | `mirror` at both pairs (the states are no longer exact negatives) and `state_on_n` at (−2, −1e4): 3.6e-12 against 1e-28; at (−2, −3000) not claimed |
| `trace-swap` | each trace is compared with the I207 dump of (4, 3e4) | `trace_matches` at every point except (4, 3e4): x_last, step count and ending differ between points |
| `runs-state` | run B's start F × (1 + 1e-9) | `runs_agree` at (2, 1e4): run A on the same shift ends `rstop` with I = −8.6e-26 (real), against the pair of I = 1.148e-14 unshifted; other points are not claimed |

### The checks (every one can fail)

`n_terms`; `trace_matches`; `state_on_n` (the lane's N/Σ\|terms\| ≤ 1e-28 dd, 1e-58 qd, at each point's start state; a
point that fails stops the work until the cause is known); `plants_exact` (N of each plant's start state ≤ 1e-60
relative); `series_residual` (N of the series' value at 0.3 R, all monomials evaluated directly, ≤ 1e-30 relative);
`node_residual` (N of each stepped state before projection ≤ 1e-30 relative, `project` variants); `plants_classified`;
`plants_location`; `plants_circle`; `mirror` ((2, 1e4) against (−2, −1e4) and (2, 3000) against (−2, −3000): N is even
under (F, F′, F″) → −(F, F′, F″), so the traced states must be exact negatives with the same x, and the readings must
then agree to 1e-6); `runs_agree` (the four runs of a point agree on the verdict and, for a pair, on I to 10 %). A
point's verdict (pair, real, unresolved; agrees, differs) is a result, not a check; a failed check is exit 1.

### The state scan (reported, not deciding)

At the start state F is replaced by F (1 + ε) and F″ projected onto N = 0, ε = ±1e-32, ±1e-26, ±1e-20, ±1e-15, ±1e-12,
±1e-9, run A only. It shows how far the lane's state can move before a pair reads real, against the lane's rounding
(1e-32 relative in double-double, 1e-64 in quad-double) and against the 1e-21 relative that the projection moves F″. On
the prototype at (2, 1e4): ε from −1e-32 to −1e-20 and from +1e-32 to +1e-20 read the same pair (I = 1.1479618e-14 to 8
digits), ε = −1e-9 a pair with I = 6.07e-12, ε = +1e-9 a real singularity (ends `rstop`, I = −8.6e-26); the `raw`
variant reads the same pair as `project`. The scan is why the verdict does not depend on the state's last digits at that
point; at another point it is measured, not assumed.

### The pilot, cost and stop conditions

The pilot is (1.5, 1e4), both lanes, the four runs each, then its state scan, timed. Stop conditions of a run: 400
nodes, or 1 h of wall time per run; of the scan, 1 h in all. The prototype's cost was 13 to 40 s per run A at (2, 1e4)
and about 1 s per series at K = 140. A point has 4 runs and a scan of 12 runs of A, about 16 runs of 15 to 60 s each, so
about 15 min per point and about 3 h for the 12 point-lanes on one process. If the projected total exceeds 24 h at 2
processes, the pilot's timing and a reduced plan (run A, `project` only) are posted before going on. 2 processes at most
while the one-minute load average is below 18, else 1, at `nice -n 19`.

### Commands

From `notes/warp` of the worktree, with the raw clone `~/Source/negative-mass-raw` beside it. The default invocation runs the
plants, the 14 traced points with the state scan, and the 13 controls (each in its own process), and exits 1 if a check fails
or a control does not fire on its declared set:

```
uv run --no-project --python ~/Source/negative-mass-venv314/bin/python --with gmpy2==2.3.2 --with mpmath==1.3.0 \
  --with sympy --with numpy python pair_check.py --raw=../../../negative-mass-raw/I307-dh170 --jobs=2 \
  --dump=../../../negative-mass-raw/I307-dh170/run --graph=pair_check.svg > pair_check_output.txt
```

`--mutate=NAME` (one control, all of its checks), `--controls-only`, `--no-controls`, `--only=check,...`,
`--points=name,...` (`none` for no points), `--plants=name,...` (`none`), `--no-scan`, `--jobs=N`, `--dump=DIR`,
`--graph=FILE`, `--from=pair_check.json` (the tables and the graph from a dump). The stages of the run of record are also run
alone, in this order, before the full invocation: `--points=none --no-controls` (the plants), `--controls-only`, `--points=p1.5_1e4_dd,p1.5_1e4_qd
--plants=none --no-controls` (the pilot).

## Results

(not yet)
