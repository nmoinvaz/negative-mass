# #186: the polar matching determinant D(γ) by a Taylor integrator in Rust

Status: **numerical evidence**. The crate `taylor_polar/` reproduces the stored base-variant rows of
`convergence_l{2,4,5,6}_output.txt` (the digits they print) at every γ, including l = 6 at γ = 1000 and 12000, and a fresh scipy
evaluation here to 4.5e-9 at worst. Its time per evaluation is 9 to 21 times lower than the scipy path in double-double and
114 to 750 times lower in f64, on the same Mac. Every number below is in `taylor_polar_output.txt` (the runs of record; the
raw folder is `negative-mass-raw/I186-mac`, README first, last commit when the output was assembled in its first line).
No sentence here claims novelty.

## What it is

- **Crate** `taylor_polar/` (Cargo.toml, Cargo.lock, src/). `taylor_polar.py` builds it, regenerates `src/jgen.rs`
  (`--gen`), runs the checks, and runs a control with `--mutate=NAME`. `python taylor_polar.py` takes about 13 min and exits 1 on
  any failed check.
- **Construction** as in `polar_solver.py`: interior 3-plane from r0 with flat data r^l, Riccati q = f Z′/Z from
  r_m + 40/γ + 20 l/γ + 50 and the Moncrief map, the two decaying scalar solutions from the contracting eigenspace at R_s,
  D = det of the orthonormalized planes at r_m (Gram-Schmidt with positive diagonal, one reorthogonalization after every step,
  which gives the same signed D as the LAPACK QR with its phase product).
- **Integrator.** Taylor order 30 for y′ = J y from the jets of J's entries; the step is the largest whose last two terms are
  below `tol` (multishoot's `plan_path` rule; the crate does not call multishoot's `Equations` or `Shooting`, whose 8-lane
  double-double boundary-value layout has no place for the orthonormalization between steps). Lanes f64, double-double,
  quad-double, octo-double are multidouble's scalar types. Reciprocals 1/k are formed in the lane (R1 holds, and its control
  `recip_dd` fires). In #186 multishoot 4.2.0 and multidouble main ba0ad101ce76 (series module) resolved together by `[patch.crates-io]`
  (multishoot's requirement is the caret "5.1.0"); no multishoot change was needed. Since #192 the crate takes multishoot
  5.0.0 and multidouble 6.1.0 from crates.io, with no patch. `mullow` and `Relaxed` are not used: their
  crossovers (512 in double-double, 64 in quad-double, 16 in octo-double) lie above the 30 coefficients of every product here.
- **J.** `jgen.rs` is the syntax-tree translation of `polar_matrix_generated.py`, which `reduce_polar.py` wrote (the issue's
  `gen_matrix2.py` is not in the repository). **The symbolic source is shared with `polar_solver.py`; it is not independent.**
  J = J0 + s² J1 is stored as Taylor tables along the star, one per l.
- **The star** by Newton shooting in the crate (6 secant steps, P_c by bisection on the shot's class), its own Taylor series by
  step; nothing from scipy's mesh. Against `solve_star` at 10 radii (α, a, φ0, u): 4.1e-8 for the exact regular start, and
  1.05e-10 when the shooting starts at r0 = 1e-3 with scipy's leading-order boundary condition. So the 4e-8 is scipy's
  boundary condition at r0, not shooting error; φ_c = 0.0196642435159 (exact) against 0.0196642426625 (`solve_star`). The
  central data move with the start radius as rs², ratio 1.00e-4 between rs = 1e-8 vs 1e-9 and 1e-6 vs 1e-7 (S3).

## Results of the runs of record

| Check | Result |
|---|---|
| A2, l = 2, 8 stored rows (1e-3 … 137) | worst \|D/D_stored − 1\| 4.2e-7 (the rows print 7 digits), signs all negative |
| A6, l = 6, 11 rows (… 1000, 12000) | 4.6e-7; γ = 1000: −2.7575156e-10, γ = 12000: −1.5957913e-13, stored −2.757516e-10, −1.595791e-13 |
| A4 (l = 4, …, 3000), A5 (l = 5, …, 6000) | 3.9e-7, 4.0e-7 |
| TS, a fresh scipy D here, 11 points | crate against scipy 1.0e-13 … 4.5e-9; l = 2, γ = 300 (the row the file lacks): scipy −1.0204252e-9, crate −1.0204252e-9 |
| V4, convergence.py's variants through both, 12 cases | crate against scipy 8.5e-10 worst |
| P1 planted (growth e^{γ r}, L = 24, γ ≤ 12000), planes and D | f64 8e-16, dd 5e-32, qd 3e-64; ln vol relative 2e-12, 1e-28, 2e-62 |
| P0 transient, P2 variable coefficients | dd 1.2e-32; 2.5e-30 (mpmath's own limit) |
| T1, T2, T3 (J and its table against mpmath and the direct evaluation) | 5.5e-28, 3.1e-29, 4.6e-23 |
| L1, dd against qd at (2, 300), (6, 137) | 5.7e-26, 5.4e-29 |
| V3, order 24 at 1e-22 against order 30 | 4.7e-25 |
| the 14 controls | each fails its targeted checks (output, run_03 and run_06) |

**Which lane.** f64 differs from double-double by 6.1e-10 at (2, 300), 4.6e-11 at (6, 1000), 6.9e-9 at (6, 12000): inside the
2.1e-4 bar by four orders, so f64 is enough to reproduce these rows. The error grows as 1/|D| (D falls like γ⁻³). Double-double
agrees with quad-double to 5.7e-26 and 5.4e-29 where quad-double ran, so it is converged; quad-double at γ = 12000 was not run (about
10 times the steps at 10 times the cost per step). The planted system with D ∼ γ⁻³ down to 2.5e-12 is reproduced in f64 to 8e-16.
Choptuik-large-d #1082's noise did not appear: that determinant was formed from unnormalized solutions, and here the planes are
orthonormalized after every step.

**The stored spread of 2.1e-4 is not integration error.** V4 shows each variant of `convergence.py` in scipy and in the crate at
the same (r0, r_m): rtol 1e-12 moves D by at most 2.3e-9, R = 90 by +1.13e-4 and r0 = 3e-3 by −9.9e-5, and the crate reproduces
each shift to 2e-14 … 8.5e-10. R = 90 and r0 = 3e-3 change the grid choice of r_m (24.1084, 24.1110 against 24.1098), and D, a
normalized determinant, depends on r_m at that size.

## Timings (one process, one thread, nice 10, load 1.8 to 3.0, Apple M5)

Per evaluation, base variant, excluding the one-time star shooting (2.7 s) and J table (3.2 s per l, double-double whatever the
lane) of the crate, and scipy's `solve_star`; the scipy values are one evaluation each (run_01), the crate's from run_02.

| l | γ | scipy (s) | crate dd (s) | scipy / dd | crate f64 (s) | scipy / f64 |
|---|---|---|---|---|---|---|
| 2 | 1 | 0.4 | 0.046 | 9 | 0.0031 | 138 |
| 2 | 10 | 1.5 | 0.090 | 16 | 0.0032 | 459 |
| 2 | 40 | 5.2 | 0.278 | 19 | 0.0086 | 602 |
| 2 | 137 | 17.7 | 0.888 | 20 | 0.0257 | 687 |
| 2 | 300 | 40.2 | 1.918 | 21 | 0.0544 | 739 |
| 6 | 0.001 | 0.5 | 0.054 | 10 | 0.0047 | 114 |
| 6 | 1 | 0.5 | 0.048 | 10 | 0.0032 | 157 |
| 6 | 40 | 5.2 | 0.280 | 18 | 0.0086 | 602 |
| 6 | 137 | 17.4 | 0.889 | 20 | 0.0256 | 679 |
| 6 | 300 | 38.8 | 1.923 | 20 | 0.0544 | 714 |
| 6 | 1000 | 135.6 | 6.501 | 21 | 0.1807 | 750 |

At l = 6, γ = 12000 the crate took 76.4 s (double-double) and 2.13 s (f64). The scipy
evaluation there was not run (the brief's instruction); #114's 89 h is the rtol 1e-12 variant on surface-laptop-4 and is not
comparable to these. Both costs grow linearly with γ (scipy 38.8 s at 300, 135.6 s at 1000; the crate 6.4 s at 1000, 76.4 s at 12000).
Peak memory: scipy run 96 MiB, checks 107 MiB (reported only).

## What it takes to run #114's rows on it

The rows print five D variants and the interior and exterior Zerilli log-derivatives. The crate has the base variant, r0 = 3e-3,
r_m = 34.2 (V1, V2), the order/tolerance analog of rtol (V3) and the r_m shifts of the R = 90 variant (V4), and prints the exterior
q. Missing: the interior q (the 4 × 3 null-vector step of `interior_zerilli`, about 100 lines in the lane) and a driver that prints
rows in `convergence.py`'s format. A row at l = 6, γ = 12000 is then five evaluations: about 11 s in f64, 6.5 min in double-double
on this Mac, against hours in scipy.

## Defects and discrepancies found

- **J's table steps.** The first table cut only where the star's series needed: near r = 0 the star's steps are long (its
  functions are regular), but J has 1/r and 1/r² terms, so a shift of J's series by a whole star step went past its radius
  (r ≈ r0 to 2e-3: errors up to 560 %), and the sign of D depended on the star's step structure. Table steps now stop at 0.3 of the
  width where J's own series has converged to 1e-25. T3 and the control `wide_table` catch it; the earlier agreement with stored
  rows at one start radius was partly luck. See the raw README for the logged reproduction (`dev_40`–`dev_44`).
- **`convergence_l2_output.txt` has eight rows, not nine** (the script's list has γ = 300; both entered in commit 81cc13d and the
  file has no note). The coordinator confirmed the issue's "nine" was an error. A fresh scipy D at (2, 300) is in TS.
- **`gen_matrix2.py` is not in the repository**; the source is `reduce_polar.py`'s generated file.
- Harness defects found by the checks and fixed (the raw README lists them): decimal planted inputs not exact in both languages,
  mpmath's `expm` and `eig` limits, a 40-digit print hiding quad-double, and an f64 square of s in the table check.

## Recommended tasks

1. **Rows of `convergence.py` from the crate.** What: the interior q, a `convergence_rust.py` printing rows in the stored format, and
   l = 2 … 6 rows at the stored γ, plus #114's two capped rows. Why: they take minutes. Accept: every stored D agrees to its printed
   digits and q_int, q_ext to theirs, a check fails if one does not, with a control. Depends: this issue.
2. **The star by multishoot's `Shooting`.** What: the star's boundary-value problem as an `Equations` with exact Jacobians in
   double-double, compared with the crate's shooting. Why: a second solver for the star (S1 compares with scipy's mesh and S2 with
   scipy's right-hand side; no check solves the boundary-value problem a second way). Accept: central data agree to 1e-16, a
   mutated equation fails. Depends: none.
3. **Complex s.** What: the same engine over a complex scalar, for the argument-principle counts of #115, #117, #121 to #126 that now
   take hours per box. Why: those counts call D thousands of times. Accept: D(s) on a stored box agrees with the scipy path's
   phase and modulus to 1e-9. Depends: 1.
4. **Quad-double at large γ.** What: one evaluation at (6, 12000) in quad-double (about 3 h estimated). Why: closes the lane
   question where D is smallest. Accept: agreement with double-double to 1e-20. Depends: none; low priority, since double-double
   agrees with quad-double to 1e-26 where both ran.

## Coordinator's review

Reviewed 2026-11-26 at f4edcb1 (raw `I186-mac` 2a4fbb7). The review's files are in `negative-mass-raw/I186-mac-review`
(raw 77ae052), with its criteria committed before the first run of `ind186.py` (raw f143b75).

| item | result |
|---|---|
| scope | the crate, the script, its output and this note, and the raw folder |
| rerun on the Mac | the default mode: 22 checks reported passed, 873 s. Every value equals the committed output to its printed digits; only per-γ timings differ |
| independent check `ind186.py` | out of sample, at (l, γ) = (2, 50), (3, 10) and (4, 300), which the runner did not use. The crate's dd agrees with a fresh scipy D to 1.3e-10, 1.2e-12 and 2.1e-10, and f64 agrees with dd to 3.9e-11 at worst. 2 of 2 criteria pass; `f64-claim` fires on target, and `wrong-l` fires R1 only, off target against its declared R1, R2, as its README anticipated |

Findings:
- **The result stands** as numerical evidence. The crate reproduces the scipy path's D at the stored rows and at points
  it was not tuned on. The 2.1e-4 spread of the stored rows is the shift of r_m between variants (V4), not integration
  error.
- **The speedup grows with γ.** Each call has a fixed setup of about 3 s (the star's shooting and J's tables). At small
  γ the scipy path is as fast or faster: (3, 10) takes 1.4 s in scipy against 3.1 s in the crate. At (4, 300) it is
  37.9 s against 5.1 s, and at l = 6, γ = 12000 about 6.5 min against 89 h. The note's 9–21× is per evaluation, after
  setup.
- **A reporting defect.** The default mode prints check TS as SKIPPED when no `--scipy-file` is given, and still counts
  it among the passed checks. A skipped check should be counted apart.
- **Found and fixed by the runner:** the J table's steps ran past J's 1/r² radius of convergence. T3 and `wide_table`
  now catch it.

Follow-ups: #187 (`convergence.py`'s rows and #114's capped rows from the crate), #188 (complex s for the box counts).
The note's recommended tasks 2 (the star by multishoot's `Shooting`) and 4 (quad-double at (6, 12000)) are not filed:
they are low priority beside #187.

## #187: convergence.py's rows, and #114's two capped rows, from the crate

Status: **numerical evidence**, with one criterion **not met** (CAP5c below). The crate prints `convergence.py`'s rows for l = 2 … 6 in the
stored format. Every token of the four stored files (41 rows of 7 tokens and 40 header tokens, 327 tokens) equals the crate's token as a string. The two
capped rows of #114 come out with D < 0 in all five variants. Against #114's finished l = 5 evaluation the φ_cut variant differs by 4.7e-8
where the bar, set before any run, was 1e-8. Every number below is in `taylor_rows_output.txt` (the runs of record; raw folder
`negative-mass-raw/I187-mac`, README first with the criteria, amendments A1 to A3, last commit when assembled in the file's second line).
No sentence here claims novelty.

### What was added

- **q_int** (`polar.rs: interior_q`): the null vector of [Y[2:] | −S] (4 × 5) by signed 4 × 4 cofactors in the lane, (H1/s, K) = Y[:2] c, the
  Moncrief map, q_int = f Z′/Z. The scipy path takes an SVD null vector; the symbolic source, the planes and the Moncrief map are shared.
  q_ext is #186's `q`.
- **The r_m rule of `PolarProblem`** (`rows.rs: grid_rm`): the first point with φ0 < φ_cut of numpy's `linspace(r0, R, 20000)`, φ0 from the crate's
  own star. The crate's r_m equals scipy's to the last bit for all five variants (RM); the margin of the rule (ln φ/φ_cut at r_m) is at least 7.8e-5
  (the R = 90 variant), 1.0e-3 for the base.
- **The five variants** (`rows` command; one star and one J table per l, then one `d_eval` per (γ, variant), each a flushed JSON line):

  | convergence.py | the crate's analogue |
  |---|---|
  | base | order 30, tol 1.2e-30 (dd), φ_cut 1e-9, grid [1e-3, 60], r0 = 1e-3 |
  | `rtol 1e-12` | **the crate has no scipy rtol**: a looser step control, order 30, tol 1e-12. Printed `rtol 1e-12 [crate: Taylor tol 1e-12]` |
  | `phi_cut 1e-12` | as base with φ_cut 1e-12 (r_m = 34.2051) |
  | `background R=90` | the same star (P_c, Z_c are the same 33 digits for classification radius 60 and 90) and the grid over [r0, 90] (r_m = 24.1084) |
  | `r0 = 3e-3` | interior start at 3e-3 and the grid from 3e-3 (r_m = 24.1110) |

  The spread keeps convergence.py's quirk: it is taken over the names without `phi_cut`, which leaves base out (#114 found this).
- **`python taylor_polar.py --rows`** prints the rows and runs the checks below; `--mutate=NAME` runs a control; `--jsonl-dir=DIR` keeps and resumes the
  crate's lines. #186's 22 checks still pass by default (run_18: 22 passed, 0 failed, 1 skipped of 23).
- **The reporting fix.** A skipped check reports `SKIPPED` and is counted apart: before, `--only=TS` printed `0 of 0 checks passed` and exit 0 (`dev_37`);
  now `0 passed, 0 failed, 1 skipped (TS: not run) of 1` (`dev_38`). My first version missed a numpy bool (S2's), so `run_07` summed to 22 of 23; the verdict is now
  coerced to a bool and the default mode was run again as `run_18`.

### Results of the runs of record

| Check | Result |
|---|---|
| QP, planted q_int (dyadic planes, exact sympy null space, l = 3) | well-conditioned f64 6.6e-15, dd 3.6e-31, qd 2.1e-63; near-degenerate planes (2⁻²⁷) f64 3.2e-10, dd 1.8e-26, qd 1.8e-58 |
| RP, planted r_m (φ = 0.02 e^{−0.65 r}) against numpy | 4 of 4 cases equal (index and float) |
| RM, r_m of the five variants against `PolarProblem.rm` on scipy's stars | 5 of 5 equal to the last bit |
| RA2, RA4, RA5, RA6: every token of the stored file as a string | 66 of 66, 87 of 87, 87 of 87, 87 of 87 |
| RX, l = 2, γ = 300 (no stored row) against #186's fresh scipy D | −1.0204252e-9 both |
| CAP5a, CAP6a: D < 0 in the five variants | met, both |
| CAP5b, CAP6b: the rtol analogue within 2.1e-4 of base | E1 = 1.4e-14, 1.8e-15 |
| **CAP5c**: the five crate D against #114's finished scipy D, 1e-8 each | **not met**: base 5.4e-9, rtol 3.1e-9, R = 90 8.0e-10, r0 4.2e-9, **φ_cut 4.7e-8** |
| **CAP5s**: the same with the crate's star started as scipy's (rs = 1e-3) | **not met**, the same five numbers |
| #186's default mode | 22 passed, 0 failed, 1 skipped (TS), 847 s |
| the controls | each fires on its declared targets (below) |

The closest any D or q token comes to a rounding boundary of its print is 8.3e-10 relative (l = 2, q_ext at γ = 0.001), 6.2e-9 (l = 4), 1.5e-9 (l = 5, q_int
at γ = 0.001) and 5.2e-9 (l = 6, D at γ = 137): the equality of the strings is not by luck of rounding at the 1e-8 scale, but q_ext at γ = 0.001 is within 1e-9 of flipping.

**The capped rows** (dd, one thread; D, crate):

| | (l = 5, γ = 6000) | (l = 6, γ = 12000) |
|---|---|---|
| base | −8.93608292806e-13 | −1.59579128004e-13 |
| rtol analogue (Taylor tol 1e-12) | −8.93608292806e-13 | −1.59579128004e-13 |
| φ_cut 1e-12 | −4.43895159701e-13 | −7.92691720653e-14 |
| R = 90 | −8.93709571709e-13 | −1.59597214579e-13 |
| r0 = 3e-3 | −8.93519613293e-13 | −1.59563291452e-13 |
| stored row (4 variants, scipy) | D_base −8.936083e-13, spread 2.1e-4 | D_base −1.595791e-13, spread 2.1e-4 |
| #114's scipy rtol 1e-12 (win) | −8.936082956e-13 | still running, not touched |
| row time, five evaluations | 176 s | 352 s |

Error bars, each named and none rigorous:
- **E1**, the spread over two Taylor tolerances (1e-12 and 1.2e-30, order 30, dd): 1.4e-14 and 1.8e-15. An estimator range for the looser setting.
- **E2**, the spread over order and tolerance (order 24 at 1e-22 against order 30 at 1.2e-30, dd): 1.3e-24 and 2.4e-26.
- **E3**, the spread over two lanes (f64 against dd): 1.5e-9 and 6.9e-9. This is f64's roundoff scale, not dd's, which is smaller by about 1e-16. At (5, 6000) the f64 lane differs from dd by
  1.5e-9 (base, rtol, φ_cut), 1.7e-9 (R = 90) and 7.4e-9 (r0); at (6, 12000) by 4.7e-9 to 1.7e-8 (`run_20`).
- **E4**, the spread over two solvers (the crate against #114's scipy evaluation): 5.4e-9 (base) at l = 5; it contains scipy's own error, which #114 measures as 2.33e-9
  between its rtol 1e-10 and 1e-12 evaluations here.
- The 2.1e-4 spread between the variants is not an error bar: it is the shift of r_m (24.1098, 24.1084, 24.1110) to which D, a normalized determinant, is sensitive (#186, V4); R = 90 is +1.13e-4 and
  r0 = 3e-3 is −9.9e-5 of base at both rows.
- No quad-double evaluation at these γ was made (about 1.5 to 3 h each); #186's dd against qd 5.7e-26 and 5.4e-29 at (2, 300) and (6, 137) is cited, not repeated.

**CAP5c is not met, and CAP5s says the star's start is not why.** The φ_cut variant at (5, 6000) differs from scipy's by 4.7e-8 against the bar 1e-8, set a priori as twice
#186's worst 4.5e-9; the coordinator's ruling kept it. CAP5s repeats the comparison with the crate's star shot from rs = 1e-3 with scipy's leading-order boundary condition (the start that
agrees with `solve_star` to 1e-10 in #186's S1): the five numbers are the same, and the crate's D does not change in its f64 digits between the two starts (a development value at l = 2, γ = 1 in dd: 5e-21, `dev_21`), because the star beyond
the centre is the same decaying solution (m(r_m) agrees to 5e-18). What `run_19` shows beyond that: the crate agrees with scipy's full-precision D to 8e-13 up to γ = 10 in every variant and every l (4e-12 at γ = 40), and the gap
grows with γ (up to 2e-11 at 137, 2e-10 at 300, 3e-9 at 1000, and 5e-8 to 8e-8 at the top γ of l = 4, 5, 6, in the φ_cut, R = 90 and r0 columns), so it is not a static input such as the star or M_ext, which would be the same at every γ. The crate's own convergence *Coordinator, from #196:* this step does not follow. A plane error that grows as γ and a smallest sine that falls as 1/γ give a gap ∝ γ². #196's direct test (the crate's star and M_ext in `PolarProblem`) supports the conclusion.
is far tighter (E1, E2), and its f64 lane differs from dd by about the size of the gap for the base, R = 90 and r0 columns but not for φ_cut (1.5e-9 against 4.7e-8). **The cause is not established.**
Candidates: scipy's integration error at rtol 1e-10 over the longer path to r_m = 34, and roundoff in scipy's f64. Against truncation alone: scipy's rtol 1e-12 value is still 3.1e-9 from the crate, only 1.7 times closer than
its rtol 1e-10 value (5.4e-9) for a hundred times tighter rtol.

The crate's check numbers for the stored rows alone, before any variant: the worst crate-against-scipy relative differences at the stored γ are in the RA lines of the output (base 2.1e-9, 5.4e-9, 1.9e-8 at l = 4, 5, 6).

**Timings** (one process, one thread, nice 10, load 1.9 to 3.0, Apple M5; the crate in dd; the evaluations of every (γ, variant) of the stored rows, setup 3.3 to 3.5 s per l extra):

| l | evaluations | crate (s) | stored time column, summed (s) |
|---|---|---|---|
| 2 | 45 | 16 | 462 |
| 3 | 50 | 45 | no stored file |
| 4 | 55 | 134 | 36810 |
| 5 | 55 | 221 | 51614 |
| 6 | 55 | 400 | 91606 |

The stored column is the sum of worker wall times on the win laptop (below-normal priority, other work running), and covers the evaluation of q and the capped rows differently, so the two are not like for
like; #186 measured scipy on this Mac 4 to 5 times faster than the stored times. Peak resident: 57 MiB per rows run, 114 MiB for the default mode (reported only).

**The controls** (each run alone, exit 1; the values are in `run_08` to `run_17`): `qint_cofsign` (QP 9.0, RA2 63 of 66), `qint_f` (QP 1.3e-3, RA2 58 of 66), `rm_off1` (RP 4 of 4 differ, RM 5 of 5, RA2 33 of 66), `rm_cut`
(RM φ_cut 30.82 against 34.21, RA2 57 of 66), `r0_grid` (RM r0 24.1098 against 24.1110, RA2 58 of 66), `qstart` (RA2 54 of 66), `moncrief` (RA2 35 of 66, RX −3.7e-6, QP 0.26), `tol_loose` at tol 1e-1 (CAP5b E1 = 1.4e-3; the `tol`
entry of CAP5c and of CAP5s 1.4e-3, run_15 and run_17), `jsign` (CAP5a: D > 0 in base, rtol and r0).

### Defects and discrepancies found

- **CAP5c and CAP5s not met** (above).
- **The control `qint_sign` could not fire** (a sign of S does not change the null vector); replaced by `qint_cofsign` before any run.
- **`qstart` does not fire on RX**: at γ = 300 the Riccati forgets its start; RX is not its target (`dev_31`).
- **`tol_loose` at tol 1e-3 did not fire** (E1 3.9e-6 against the bar 2.1e-4, `dev_33`); the control runs at 1e-1. A sweep run at tol = 1 did not finish in 8 minutes (the integrator at that tolerance
  had not finished) and was stopped by its PID with its script (`dev_34`).
- **My skip fix missed S2's numpy bool** (above); found by the run of record of the default mode and rerun.
- **`convergence.py`'s spread leaves out the base variant** (its name contains `phi_cut`; #114 noted it). The crate's rows keep it so that the stored spreads reproduce.
- The R = 90 grid index is the least certain of the five (ln φ/φ_cut 7.8e-5 from flipping): a φ error of that size at r = 24 would change r_m by one grid point (about 3e-4 in D at γ ≥ 1).

### Recommended tasks

1. **Compare #114's l = 6, γ = 12000 rtol 1e-12 value with the crate's five D.** What: when #114 finishes, a one-line comparison of its D with the crate's −1.59579128004e-13 (rtol analogue) and of the other four
   variants with its stored values. Why: the second source for the row that took 89 h. Accept: a bar set before the value is read (at l = 5 the same difference was 3.1e-9, and the crate's f64 lane differs from dd by 6.9e-9 here); reported as it is. Depends: #114.
2. **Where scipy's D drifts from the crate with γ.** What: scipy's φ_cut and base D at (5, 1000) to (5, 3000) at rtol 1e-10, 1e-11, 1e-12, 1e-13, and its D with the crate's M_ext and star substituted. Why: CAP5c is not met and its cause is open: truncation,
   roundoff or an input. Accept: the gap against rtol curve at each γ, with a mutated input that moves it. Depends: none.
3. **Complex s** (#188), the engine for the argument-principle counts. Accept as in #186's recommended task 3, with the rows' q_int as a second output. Depends: this issue.
4. **Quad-double at (5, 6000)** (about 1.5 h): closes the lane question for the capped rows. Accept: agreement with dd to 1e-20. Depends: none; low priority.


### Coordinator's review (#187)

Under review: `wip/i187-taylor-rows` at 2a84083, raw `I187-mac` at 89bc112. Review folder `negative-mass-raw/I187-mac-review`
(README with the criteria, committed before the first run of `ind187.py`). The changed files are those the issue names.

- **Rerun.** run_02 to run_06 and run_18 from a worktree at 2a84083, with a fresh `--jsonl-dir`, so nothing was read
  back from the runner's cache. Each log is identical to the runner's line for line once timings and load are removed, with
  the same exit code (`compare_rerun_1.txt`; run_05 exits 1 on CAP5c and CAP5s).
- **ind187, an independent test of the rows.** It does not format the crate's values as strings. It parses each stored
  token and tests whether the crate's dd value lies within half a unit of its last digit. It computes the spread and the
  signs itself.
  - **K1**: 41 rows, 266 tokens, all met. The closest is `D(r_m~34)` at l = 4, γ = 1, at 0.994 of half a unit. That is
    3e-8 absolute from the rounding boundary, against crate–scipy agreement near 1e-14 at γ ≤ 10, so the equality is
    not luck.
  - **K2**: l = 3, which had no stored file and had not been compared with scipy. At γ = 0.3 and 40, D, the φ_cut D,
    q_int and q_ext agree with scipy to 1.6e-13 … 2.5e-11.
  - **K3**: CAP5c's five numbers, recomputed from #114's file: 5.44e-9, 3.11e-9, 4.70e-8, 7.98e-10, 4.16e-9.
  - Each of the mutations `k1-ulp`, `k2-l` and `k3-pair` fails exactly its target.
- **CAP5c stays not met**, as reported. Its cause is #196. The quad-double lane at (5, 6000) is #197. The comparison with
  #114's l = 6 value, once that run ends, is #198, with its bar set there before the value is read.
- *Added by the coordinator:* the note's "closest rounding boundary" is relative to the value. Measured in half units of
  the printed digit, the closest token is the one K1 names above, not q_ext at l = 2.
- *Added by the coordinator:* #189's runner found that `plane.rs`'s doc comment says "classical Gram–Schmidt with one
  reorthogonalization", but the loop is modified Gram–Schmidt applied twice. The comment will be corrected when #189
  merges, so that #189's branch is not changed under it.
- The rerun's timings are within 4% of the runner's, at load 2.7 to 5.1.

Follow-ups: #196 (scipy's drift with γ), #197 (quad-double at (5, 6000)), #198 (#114's l = 6 value), and #188 (complex s,
already filed).

**Update from #189.** The crate can step its planes with multishoot's plane stepper (pull request #70, unmerged) behind the *Update 2026-11-28:* #70 is merged and released in multishoot 5.0.0; #81, the complex plane of #188, is merged into multishoot main (75d1e1e), not yet released.
cargo feature `lib_plane`. With it, every D and q token of #187's rows is the same; see [taylor_plane_lib.md](taylor_plane_lib.md) and its
review.

## #196: where scipy's D drifts from the crate

Status: **numerical evidence**; cause by the declared rules not established. At (l = 5, γ = 1000 … 3000) the gap between `PolarProblem`'s D and the crate's is not a drift: one extra chunk moves scipy's D by 4e-10 … 2e-8,
and the gap does not fall with rtol (1e-10 … 1e-13) or atol (1e-14 … 1e-17). The crate's star and M_ext in `PolarProblem` move D by no more than that scatter; the exterior (the scalar plane, q), the star's interpolation and the generated J's rounding
do not make it. Scipy's interior plane at r_m differs from the crate's double-double plane by 4e-16 … 4e-14, the exterior plane by 3e-16; D is the product of the sines of the three principal angles between the planes, the smallest 4.8e-5 at γ = 1000 and
1.6e-5 at 3000, so the plane error is amplified 2e4 … 6e4 times. **#187's "the gap grows with γ, so it is not a static input" does not follow**: a plane error that grows as γ and a sine that falls as 1/γ give a gap ∝ γ².
Post hoc, A = ε_Y/sin θ_min at γ = 1000 gives A (γ/1000)² = 5.3e-9 and 1.6e-8 at (5, 6000) against the stored 5.4e-9 and 4.7e-8 (CAP5c), 2.1e-8 and 6.3e-8 at (6, 12000) against 1.9e-8 and 5.1e-8: **CAP5c's bar 1e-8 was below scipy's own floor**.
Scipy with the crate's J tables (J rounded once from double-double) runs 10 times faster (11 s at (5, 1000)). Raw `I196-mac`; script `taylor_drift.py`, note `taylor_drift.md`.

## #188: complex s

Status: **numerical evidence**. The crate evaluates winding2's D (its fixed R_s and its phase strip) at a complex growth rate s on a pair lane
`Cx<T>` of f64, double-double or quad-double. At the 147 stored points of the §5 box (l = 2, Re s ∈ [0.1, 2], |Im s| ≤ 2.5) it agrees with the
scipy path at rtol 1e-13 to 1.2e-12 in modulus and 5.1e-11 rad in phase (bar 1e-9), in both f64 and double-double, and 8 points of an
l = 6 box at R_s = 1293 agree to 5.4e-12 and 8.5e-11 rad. winding2's counter with the crate as its evaluator gives the stored count
(winding 0, planted pair 2) of both boxes, asking for exactly the stored points. **One declared check, XR, is not met** (below). Every number is in
`taylor_complex_output.txt` (the runs of record; raw folder `negative-mass-raw/I188-mac`, README first, design in `design.md`, last commit when
the output was assembled in its first line); numbers named `dev_NN` come from development runs in that folder and are not in the output file. No sentence here claims novelty.

### What was added

- **Feature `complex`** (off by default; exclusive with `lib_plane`, `compile_error!`). `src/complex.rs`: `Cx<T: Num> { re, im }` implements `Num`, so the
  series, the plane stepper, `det_n`, the projector, the Riccati integration, `JTable::to_lane` and `VacSource` run on it unchanged. A `Cx` with im = 0 is
  its real part bit for bit (products with exact zeros; quotient, reciprocal, square root, logarithm take the lane's own operation); `ln`, `exp`, `to_f64`
  of a number with im ≠ 0 panic. `src/cdrive.rs`: `dc` (a list of s) and `dserve` (s on stdin, one JSON line out each). `src/cplanted.rs`: `cp1` (the planted
  complex plane) and `czserve` (the planted determinant). `table.rs` is not touched.
- **Shared code** (every change is the identity on the real lanes; R1 compares the binaries): four trait defaults in `num.rs` (`conj`, `abs2`, `mag`,
  `re_f64`); `gram_schmidt` takes `conj(y_p) · y_c` and `abs2`; nine `.to_f64().abs()` became `.mag()`; `zerilli_q` has `polar_solver`'s branch rule for
  a complex s (`if Re(q/s) > 0 { q = -q }`, never true for real γ > 0); `d_eval` is split into itself and `d_eval_s(cfg, table, mext, s, r_s, r_far)`.
  725 lines are added in 8 files and 16 changed.
- **Gauge.** Gram–Schmidt with a real positive R diagonal, the phase in Q, `ln_vol` real. LAPACK's complex QR also has a real R diagonal (`dev_16`), so
  `polar_solver`'s `ph` is a sign, and Hermitian Gram–Schmidt gives the same D (`dev_07`: 3.3e-12). D = det[Q_Y | Q_Z] · det R_Y · det R_Z with
  det R real positive, so its phase is that of the holomorphic determinant.
- **winding2's normalization**: the Python driver passes the fixed R_s (`rsfix`, from winding2's own kmin) and `zfac`, and applies the phase strip
  exp(−i Im[(k₊+k₋)(R_s − r_m) + (k₊+k₋+s) r_m]) in double precision to the crate's unstripped D.
- **`python taylor_polar.py --complex`**: the checks and controls below; the counter is a copy of winding2's `count()` and `--plant`; `--scipy-ref-make=BOX`
  makes the scipy references; `--list`, `--only=`, `--mutate=`.

### Results of the runs of record

| Check | Result |
|---|---|
| R1, the real lanes: main 0d1d376 against this branch, default and `lib_plane`, 65 records each (D at l = 2, 6, γ = 0.001, 1, 40 in f64, dd, qd; planted; star), every field but the times | 0 differ in both pairs |
| R2, the complex lane at Im s = 0 against the real lane, 19 cases | all equal as strings, Im D = 0, steps, q, r_s, r_far equal |
| P1C, planted complex plane (P1 of #189 with phases 7, −3, 5, −11), Λ = ln_vol + ln det(Q₀ᵀQ) = 384.8047 + 48i | plane f64 1.1e-14, dd 6.8e-32, qd 1.4e-64; Λ 5.5e-13, 6.2e-31, 2.5e-61; orthonormality 2e-16, 9e-33, 1e-64; every one under its bar (1e4 ε, 1e4 ε max(1, \|Λ\|), 1e2 ε) |
| X1, D at 147 stored points of the l = 2 box against scipy at rtol 1e-13 | dd and f64 worst modulus ratio 1.2e-12, worst phase 5.1e-11 rad, 0 over 1e-9 |
| X1b, 8 points of the l = 6 box Re s ∈ [0.03, 0.1], R_s = 1293.18 | worst modulus ratio 5.4e-12, phase 8.5e-11 rad |
| W0, winding2's counter ported, on the stored values alone | winding +0.0000, max step 0.39, plant +2.0000 (0.40), all 147 and 195 stored points asked, none missing: the stored results |
| CX2, the counter with the crate (dd) as the evaluator | b1 and b2: winding 0.0000, max step 0.39, min\|D\| 6.70e-04 and 1.95e-05, plant +2.0000 (0.40); the evaluated points are exactly the stored 147 and 195 |
| XRc, b1 counted with the scalar plane started at rsmult 40 and 80 (R_s 404.9, 785.6) | winding 0, plant +2.0000 at both |
| CXZ, a planted determinant with zeros at 0.75 ± 0.5i, through the stepper | D against mpmath's `expm` at 20 contour points 18 ε·(growth) (bar 1e4); winding +2.0000 in Re s ∈ [0.2, 1.2], 0.0000 in [1.3, 2.0] |
| L1C, qd against dd at 3 points | 1.5e-29 modulus, 7.6e-27 phase (bar 1e-20); f64 against dd 3.4e-14, 6.7e-14 |
| **XR**, the stripped D at R_s = 200, 300, 600 against 404.85 (8 points) | **not met**: modulus 2.2e-16, **phase 0.11 rad** (bar 1e-9) |
| the default mode (#186's checks) with this branch's default binary | 22 passed, 0 failed, 1 skipped (TS) |

**The stored values.** The caches were made at scipy's rtol 1e-8, and their phase is off: against scipy at rtol 1e-13 the stored values of the l = 2 box differ by
6.0e-10 in modulus and **9.8e-7 rad in phase** (up to 3.1e-6 at l = 6), so the issue's 1e-9 cannot hold against them for any accurate evaluator; X1 and X1b
use the rtol 1e-13 reference, the stored comparison is reported without a bar, and the crate against the stored values (9.8e-7, 3.1e-6) is the same number. The
phase error falls like rtol (`dev_14`: successive phase changes 5.8e-7, 5.6e-8, 6.0e-9, 6.5e-10, 7.2e-11 for rtol 1e-8 → 1e-13). **It cannot move a stored
count**: the smallest distance of any quantity the counter compares with its thresholds (0.4, 0.4, 0.1 rad) from them is 2.2e-3 rad on b1 (2.2e-3 with the
plant) and 5.6e-3 (2.9e-3 with the plant) on b2, against a phase error of 1e-6, and CX2 reproduces every stored count and asks for the same points.

**XR and its cause.** winding2 strips the exponential rotation e^((k₊+k₋)(R_s−r_m)); the exterior solution's tails remain: a 1/R_s term from the start
vectors (the eigenvectors of the frozen matrix) and the angular term, and a ln R_s term from the mass. At 8 points the phase relative to R_s = 1200 falls like
1/R_s with M = 0 (`mext0`: 2.6e-2, 1.7e-2, 1.2e-2, 7.1e-3, 4.0e-3, 2.4e-3, 7.9e-4 at R_s = 100 … 900 for l = 2, s = 0.1 + i) and like ln R_s with the mass
(0.16, 0.13, 0.11, 0.081, 0.056, 0.039, 0.016); the modulus agrees to 4e-14 throughout (`run_19_xr_diag`). Both tails are holomorphic and nonzero at a fixed R_s,
which is all the argument principle needs, and XRc confirms the counts. The design's XR premise (that the strip makes D independent of R_s) was wrong; winding2's
own docstring claims only holomorphy up to a zero-free factor at a fixed R_s. XR is reported as not met, not changed.

### Timings (one process, nice 10, load 5 to 7, Apple M5; the crate with one star and one J table per process, setup 5 s per l not included)

| box | R_s | scipy rtol 1e-8 (the stored) | scipy rtol 1e-13 | crate f64 | crate dd |
|---|---|---|---|---|---|
| l = 2, Re s ∈ [0.1, 2], 8 points | 404.9 | 4.59 s (2.0 to 8.4) | 13.6 s | 0.053 s (×87) | 1.16 s (×4) |
| l = 6, Re s ∈ [0.03, 0.1], 8 points | 1293.2 | 12.1 s (6.3 to 23.0) | 38.5 s | 0.163 s (×74) | 2.77 s (×4) |

f64 agrees with scipy at 1e-13 as well as dd does (X1), so f64 is the lane for counts; quad-double takes 88 to 104 s per D at the box's points (L1C). The cost
is the vacuum plane: R_s − r_m steps at about 1.3 per unit, each re-expanding J's series at the lane (`run_18_tc_big_Rs`, l = 2, s = 0.1 + i, f64 / dd per D):
0.059 / 0.744 s at R_s = 405, 0.131 / 1.72 s at 1000, 0.262 / 3.16 s at 2000, 0.560 / 6.33 s at 4000, 1.19 / 12.6 s at 8000; the interior plane takes
0.005 / 0.11 s. The design's estimate for double-double (0.3 to 0.6 s at R_s = 405) was low by 1.5 to 2: the vacuum series, not the planes, dominate.

**What #116's strips take.** The call is the same with `rsfix` = r_m + 40 / kmin; R_s is 1.3 × 10³ for the l = 6 box above and a few 10³ at Re s of order 10⁻⁴ (kmin about 0.01, an estimate), which costs 0.13 to 1.2 s per D in f64 (R_s 1000 to 8000), so a box of
about 150 evaluations is minutes, against 3.7 h on rpi5. The phase strip's argument reaches 6 × 10³ rad at R_s = 4000 (1.2 × 10⁴ at 8000), whose double-precision error is
about 1e-12 rad, below the counter's 0.4 rad steps. No check covers R_s above 1293 against scipy (the l = 6 scipy values there take 20 to 70 s each at rtol 1e-13).

### The controls (each run alone, exit 1; effects as computed in the development runs before they were declared)

| control | target | effect |
|---|---|---|
| `r1_ulp` | R1 | 1 of 65 records differs in each pair |
| `cx_recip_general` (the general complex quotient at im = 0) | R2 | 18 of 19 cases differ |
| `bilinear` (no conjugate: "drops the phase") | P1C | plane 4.9e-15, orthonormality 1.2e-16 and ln_vol's real part 5.5e-13 unchanged (f64); **the phase of Λ off by 2.27 rad** in every lane (on D, in a development run on X1's 8 points: modulus 4.6, phase 3.0) |
| `redot` (the projector's imaginary part dropped) | P1C | orthonormality 1.0 (f64), Λ off by 55; the plane stays |
| `f_scaled` (f₂ × (1 + 1e-6) in the system) | P1C | Im Λ off by 3.60e-5 in every lane |
| `cx_mul_sign` | P1C, X1 | Λ off by 3.2e2 (f64); D modulus off by 9.3 |
| `strip_off`, `conj_s`, `rs_shift` (R_s + 1, strip unchanged), `strip_sign` | X1 (and X1b for the first three) | phase off by 2.4, 2.9, 2.6, 3.1 rad at 6 of 8 points (the two real-axis points do not move) |
| `lowsum` | L1C | qd against dd 1.1e-6 modulus, 3.8e-3 phase |
| #186's `jsign`, `moncrief`, `swapcols`, `mext0`, `star_eps`, `shift_off` | X1 | 8 of 8 points over the bar: modulus 0.99, 39, 3e-13 (phase 3.1), 1.4e-2, 4.4e-3, 9.1e-2 |
| the counter's `reverse`, `wrongdouble`, `misplant`, `onesided` | W0, CX2, XRc | plant difference −2.0000, +1.0000, 0.0000, +1.7195 (b2: +1.4735) against 2 |
| `conj_s`, `reverse`, `wrongdouble` | CXZ | winding −2.0000, −2.0000, +1.0000 against +2; for `conj_s` D is also off from mpmath (6.0e31 in the check's units, bar 1e4) |

XR has no control: it fails on the unmutated crate, so none could serve.

### Defects and discrepancies found

- **XR** (above): a declared check not met because its premise was wrong.
- The stored caches' phase errors of 1e-7 to 3e-6 rad (above); the 1e-9 bar of the issue was moved to the rtol 1e-13 reference with the coordinator's approval.
- The crate's option for the fixed R_s could not be `rs`: `rs` is the star's start radius (first comparison `dev_22`, crashed; renamed `rsfix`).
- The control `bilinear` crashed on `ln` of a complex norm until `ln` took ln |z| under the mutation; the first conjugate-free probe of stage 1 (`dev_01`) shared
  a class attribute with its Hermitian twin and read the same as it.
- The first launch of the runs of record ran every command with exit 127 (zsh does not split `$TP`); kept in `failed_launch_1/`, rerun.
- The crate in double-double is 4 times faster than the stored scipy time, not the 4 to 25 times the design estimated (the vacuum plane's series per step, see the timings); f64 is 74 to 87 times faster.

### Recommended tasks

1. **Recount the winding2 boxes of #5, #54, #115, #117 and #126 with the crate (f64) as a second evaluator.** What: `taylor_polar.py --complex`'s counter on the 31 winding2 boxes of #126's list
   (the Z boxes need task 3) and #117's four. Why: it is the first independent evaluation of those counts and takes minutes per box. Accept: every
   count and planted check equals the stored one, with the thresholds' margin (as W0) printed per box and a control as CX2's. Depends: this issue.
2. **#116 on the crate.** What: the strips next to Re s = 0 at `rsfix` 10³ to 10⁴. Why: 3.7 h per box in scipy. Accept: the count equal to a scipy count on a short strip at rtol 1e-12, f64 and dd.
   Depends: this issue.
3. **Zerilli zeros on the crate.** What: the counts of zeros of Z(r_m; s) (`zerilli_zeros.py`, the poles of D) need Z itself, not q; one more complex linear integration. Why: #121 and #124 call it
   thousands of times. Accept: Z at stored points to 1e-9 against its scipy path at tight rtol. Depends: this issue.
4. **Faster vacuum jets.** What: the vacuum plane re-expands J's series per step; at R_s = 4000 it is 98% (dd) and 99% (f64) of the cost. Why: 2 to 10 times in dd. Accept: D unchanged to 1e-14 relative at 8 points, a control that
   changes the jets. Depends: none.
5. **Move the crate to the library's complex plane** once multishoot's pull request is merged and released, and `Cx<T>::Lib` can be `plane::Complex<T::Lib>` so that `lib_plane` and `complex`
   can be on together. Depends: the pull request below, #199.

### The library pull request (stage 3)

multishoot's plane module takes a complex scalar with a small change: `plane::Complex<R>` (a pair of lane values, a `Real` itself), four defaulted methods on `Real`
(`conj`, `abs2`, `mag`, `re_f64`: the identity, `z * z`, `|x|`, `x` on the real lanes), the Hermitian product in `orthonormalize`, and the control `NoConj`. Pull request https://github.com/nmoinvaz/multishoot/pull/81 (branch
`feat/complex-plane`, 54d6fca after CodeRabbit's four findings, not merged and not published): `tests/plane_complex.rs` runs P1c (this note's planted system) in f64, dd and qd against a closed form with the bars of the plane tests, the real lanes' digests
of P1, P2, P3 are those of #189's runs of record (10 of 10), the complex lane with real data has the real lane's digest, and 16 digests are the same on the default backend (aarch64 NEON) and with `--features portable`;
`cargo fmt` and `cargo clippy --all-targets --features mutate -- -D warnings` (also `portable,mutate`) are clean. `+avx2,+fma` was not run here (no x86 machine); the pull request's CI jobs for AVX2 and ARM64 NEON passed. With the pull request merged and released the crate's `Cx<T>` can
become `plane::Complex<T::Lib>` (recommended task 5).

### Coordinator's review (#188)

Review of branch `wip/i188-complex-s` at 75eb5f7 and raw `I188-mac` at 7b55688d, recorded in negative-mass-raw `I188-mac-review`. On the
Mac, nice 10, at a load of 20 to 60 from other projects.

- **Design.** The design was approved with one added check, X1b (an l = 6 box at large R_s). It was built as designed.
- **Merge.** It was merged after #196. The two conflicts were the command list in `main.rs` and the appended sections here; both are
  kept. #196's `DOut` planes and #188's `d_eval_s` auto-merged. Both builds compile: default, and `--features complex` in `target/complex`.
- **Rerun on the merged tree.**
  - `taylor_polar.py --complex` gives P1C, XRc, L1C, W0, CX2 and CXZ pass. XR fails, as reported.
  - R1, R2, TC and the X1 checks skip without the runner's references.
  - With `--ref-dir` set to the runner's `ref/`: X1 (1.2e-12 in modulus over 147 points), X1-f64 and X1b (5.4e-12 over 8 points at
    R_s = 1293) pass.
  - Harness defect, reported: `--only=X1-f64` prints its PASS line and then raises `KeyError: 'X1-f64'`. The check itself is unaffected.
- **No independent code.** The scipy path is the comparison, and it shares the problem's definition, not the integrator. CXZ's planted
  determinant uses mpmath's `expm`.
- **XR not met.** The stripped D is not independent of R_s: the phase differs by 0.11 rad. The cause is the exterior solution's tails in
  1/R_s and ln R_s, which are holomorphic and zero-free, and XRc shows the counts are unaffected. The finding stands as reported, and the
  bar is not moved.
- **The library PR.** multishoot#81 (`feat/complex-plane`) was merged into multishoot main on 2026-11-28 (75d1e1e). It is not yet in a release.
- **Follow-ups.**
  - Task 1 (recount #126's boxes with the crate as a second evaluator) is #274.
  - Task 2 is added to #116.
  - Tasks 3–5 are not filed yet. Task 5 waits for a release that contains #81.

## #192: J's table from multishoot

Status: **numerical evidence**. The crate takes multishoot 5.0.0 and multidouble 6.1.0 from crates.io, with no git pin, and gives
the same bits as before: 3532 records of three builds and every printed token of the check logs (default mode, `--rows`,
`--rows` with `lib_plane`, `--complex`) are equal, old pin against new pin, except load averages, the timing check TC and one
R1 line (all classified below). Behind the cargo feature `lib_table`, J's table is built by multishoot's `table` module with
#186's settings, and its step list is #186's bit for bit: 464 steps at l = 2 to 6 and 389 for the r0 = 3e-3 range, every
breakpoint and every stored coefficient equal. The 22 default checks and the `--rows` checks give the same verdicts and the
same tokens with the feature on. **The feature waits for a release**: the module is merged into multishoot main and is in no
release, so the optional dependency is a git revision. Raw folder `negative-mass-raw/I192-mac` (README: the criteria of this
stage first, amendments A4 to A13; last commit when assembled: 2cad9bb5). No sentence here claims novelty.

### What was added

| File | Change |
|---|---|
| `Cargo.toml`, `Cargo.lock` | `multishoot = "=5.0.0"` and `multidouble = "6.1.0"` from crates.io, `[patch.crates-io]` removed, multisolver follows to 0.3.0. **The repin forced no source change**: the default, `lib_plane` and `complex` builds compile as they were. The feature `lib_table` enables the optional dependency `multishoot_tables` (package multishoot, git, rev 75d1e1e, library feature `mutate`) |
| `src/table.rs` | the pieces both builds share are helpers (`j_about`, `entry_series`, `linear_rel`, `jsign_flip`); the own `build_table` and `width_of` are `#[cfg(not(feature = "lib_table"))]`; with the feature, `JSource` (a `SeriesSource`) and a `build_table` that calls `Table::build` |
| `src/main.rs` | the `setup` record of `d` gets `"table":"multishoot"` under the feature, nothing without it |
| `taylor_polar.py` | `--build --features=NAME` passes a cargo feature; nothing else |

`JTable`, its lookups (`jets`, with the crate's `taylor_shift` in the lane), `to_lane`, `VacSource` and the plane integrators are
the crate's own in both builds: the library builds the table in double-double and the table is copied into `JTable<DD>`.

**The pin.** multishoot#79 was merged into multishoot main by rebase, so the pull request's head 60d21ab is not on main. The
dependency is `rev = 75d1e1e` (main, where `src/table.rs` is the file of 60d21ab byte for byte; `plane.rs` differs by #81).
5.0.0 predates the module, so **the flag waits for the next multishoot release**; the default build stays on crates.io. Build:
`cargo build --release --features lib_table`, or `python taylor_polar.py --build --features=lib_table`. The builds
`lib_table,lib_plane` and `lib_table,complex` compile and were not run.

**The library call.** `nb` 30 (`NS`), `tail` 1e-25, `last` 2 passed explicitly (the library's default is 4), `fraction` 0.3, no
`hmax`, no `atol`. The source's `valid_to` is the end of the star step. The functions are J0 and J1 = J(s = 1) - J(s = 0) of
each entry of the pattern (two per entry, combined as `a0 + s² a1` before the shift, as before). The pattern is that of the
first step, and every later step is checked to hold nothing outside it (a panic otherwise). The path is
[max(first star step's x0, 0.999 rmin), x1 of the last star step with x0 <= rmax], as #186's loop.

### Results

| Criterion (raw README A4) | Result |
|---|---|
| RP1, builds; no git source in the default tree | **met**: default, `lib_plane` and `complex` build with 5.0.0; `cargo tree --locked -e normal` lists crates.io packages only |
| RP2, 1167 + 1167 + 1198 records of `d` (f64, dd, qd, l = 2, 6; D to 130 digits), `planted`, `starsteps`, `jtable` (l = 2, 6: every coefficient of J0 and J1, 20 digits), `recipcheck` (f64, dd, qd, od), `tabcheck`, `jjets`, and for `complex` `dc` and `cp1`: old pin against new pin, every field as a string except times | **met**: 0 differ in the default, `lib_plane` and `complex` pairs. Control (`mutate=jsign` on the new binary only): 949 of 1167 differ, exit 1 |
| RP3, default mode, old pin against new pin | new pin 22 passed, 1 skipped (TS); old pin 21 passed, 1 skipped, and **R1 failed there by my own `kill` of its child process**. Of the 24 lines (1401 tokens) only R1 and the SUMMARY line that counts it differ. R1 rerun alone on the old tree passes and its 45 tokens equal the new run's |
| RP3, `--rows` | 12 passed, 2 failed (CAP5c, CAP5s, as #187) in both; 1451 tokens, **2 differ: the load average printed in CAP5b and CAP6b** (`load N,`; the rule replaced `load average N` only) |
| RP3, `--rows` with the `lib_plane` binaries (#189's rows) | the same verdicts, 1451 tokens, the same 2 load tokens; the printed E2 and E3 equal (1.42e-24, 3.58e-9; 8.81e-25, 9.60e-9) |
| RP3, `--complex` (13 checks) | 12 passed, 1 failed (XR, as #188) in both; 1034 tokens, **13 differ, all in TC, the timing check** (load average, times per D and their ranges, speed-up ratios); the other 12 check lines are token for token equal |
| the refactor of `build_table` into helpers | bit-neutral: the binary with the code and the feature off against the repin-only binary, 1167 records, 0 differ |
| JT1, `lib_table`, `lib_table,lib_plane`, `lib_table,complex` | **met**: they build |
| JT2, the step list against #186's (every x0, x1 within 1e-9) | **met, with nothing to spare**: 464 against 464 steps (l = 2 to 6) and 389 against 389; all 5418 breakpoints bitwise equal; the coefficients of every step equal as 20-digit strings; head records equal. Control (`mutate=lib_last4`, the library called with `last` 4): 532 and 451 steps, exit 1 |
| JT3, with the feature: default mode, `--rows` | default mode 22 passed, 0 failed, 1 skipped; tokens equal to the repin-only build's log (1463, 0 differ). Rows 12 passed, 2 failed (CAP5c, CAP5s); 1451 tokens, the same 2 load tokens; RA2, RA4, RA5, RA6 pass |
| JT4, `--mutate=wide_table` | **met**: T3 (worst entry relative to itself 26.3, bar 1e-20) and A2 (D of the opposite sign) fail in both builds, and the two logs are equal token for token (193). The step count under it is 87, the star's, in both (464 without) |
| JT5, the table's build time | the same: `t_table` 5.38 to 5.58 s (own) against 5.27 to 5.48 s (library), l = 2 and 6, three runs each; 422 table steps and `linear_defect` (5.124e-25, 3.335e-24) equal. The star's solve and J's series dominate |

### Found, and not fixed in the crate's own `table.rs`

1. **#186's jump to the star step for `h < 1e-14 b` never fired on these inputs** (design, section 9, item 1). The library has no
   such jump and returns `Stall` where a step does not move x, and it gives the same 464 and 389 steps. The jump would hide a
   singularity on the path; multishoot#79's planted case PG shows what the library does there (`Stall` in f64, `NotFinite` in dd and qd).
2. **#186's `width_of` forms `|c_k| h^k` in plain f64** (item 2). The library scales by powers of two, and at nb 30 and r >= 5e-4
   the two give the same bits. The scaled form matters from nb 60 with a pole near 1e-3 (multishoot#79's case PS), not here.
3. **The library's default `last` is 4.** With it J's table has 532 steps instead of 464 (+14.7 %; +15.9 % for the second
   range) at the same `tail`. The crate passes 2 to reproduce #186. A symmetry of period 3 in a J series would need 3.
4. **multidouble 6's reciprocals** (#193, multidouble#188), named as a candidate cause of a difference: none was found.
   `recipcheck` is equal in f64, dd, qd and od, and so is every D to 130 digits in dd and qd.
5. The octo-double `d` record was dropped from RP2: it had not finished in 31 minutes on the old binary alone. The od lane is
   compared through `recipcheck` only.

### Not run, and what the numbers do not say

- `lib_table` with `lib_plane` or `complex` was built, not run. aarch64 NEON only; no x86 build here. The timings were taken at
  a load average of 4 to 33 from other projects.
- The runs compare two builds of one crate on one machine: the repin and the table swap change no printed bit. They do not say
  J's table is right; that is T1, T2 and T3 (against direct evaluation), which pass in both builds.
- The consumer's reach (the plane's steps past the table's width) is multishoot#79's open point, filed as #256. The crate's checks
  pass at `fraction` 0.3 as before.
- Process notes (raw README A5 to A8): the first od record, a scratch tree without `phase2/boson_star.py` (S1 to S3 failed
  there), a jjets parsing fault in my comparison script, and one `kill` of a child I did not mean to stop. None changed a bar.

### Recommended tasks

1. **Take `lib_table` to the release.** What: when multishoot releases a version that contains `table`, replace the git
   dependency by the release, then drop the own `build_table`, `width_of` and the feature. Why: one code path and the library's
   controls. Accept: `jtable` for l = 2 to 6 bitwise equal to the lists stored in the raw folder (`s3_steps_out/`, `run_52`), the 22 default
   checks pass, and `--mutate=wide_table` fails T3 and A2. Depends: the release, and #256 for the plane's cap.
2. **Look up J from the library too.** What: `Table::shifted` and `TableJets` for the lookups, with J0 + s² J1 formed before the
   shift (the library has no parameter), under `lib_plane`. Why: the crate's shift in its own lane duplicates `table::shift`.
   Accept: D equal to this section's rows to the last digit, or the difference explained. Depends: task 1.

### Coordinator's review (#192, stage 3)

Merged at bc59048. Review folder `negative-mass-raw/I192-mac-review/s3` at aca36da9, criteria committed (2eacc699) before the
first run. The changed files are those the brief names.

- **Rerun on the Mac** from a7a57dd: the default and `lib_table` builds succeed, and the default tree names multishoot 5.0.0
  and no git source. `s3_steps.py` on the two new binaries passes, and each of its six step lists is byte-equal (`cmp`) to the
  runner's `s3_steps_out/`.
- **Default mode with `lib_table`:** 21 passed, 0 failed, and every verdict equals the runner's `run_44` except R1. R1 is
  skipped here, because it compares the old-pin and new-pin binaries, which the review tree does not have. Its content is the
  runner's RP2 (3532 records, 0 differ), which was not rerun.
- **Stale text fixed:** the pin passages of this note (§ on the series, #186's patch) and of `taylor_plane_lib.md` now read as
  history, and the split sentence in `taylor_plane_lib.md`'s review is repaired.
- `lib_table`'s git dependency on multishoot main 75d1e1e stays until a release contains `table`; the default build is
  crates.io only.

## #274: the boxes recounted by the crate

Status: **numerical evidence**. The crate's f64 complex lane, as the evaluator of winding2's counter, gives the stored count in all 35 D boxes of #126's list (31) and #117 (4): winding 0, the planted
pair returned (+2 in 22 symmetric boxes, +1 in 13 upper boxes), every phase step under 0.45 rad, and the counter asks **exactly the points winding2 stored** in every box. Each box takes 1.8 to 129 s of crate time (13 min in all,
two lanes of 8 min). The thinnest margin is **5.15e-5 rad** (s1 at l = 6), not the 2.2e-3 of b1 in #188: it is 16 times the stored phase error there, and every box keeps at least 10 E (E = max(3.1e-6 rad, the measured
crate-against-stored phase), least margin / 10 E = 1.63). One control, `onesided`, does not fire on one box (s2_l2). Every number is in `i274_recount_output.txt` (made by `recount_i274.py --collect`; raw folder
`negative-mass-raw/I274-mac`, README first, criteria and the controls' development effects declared there before the runs of record). No sentence here claims novelty.

### What was added

- **`recount_i274.py`**, a driver beside `taylor_polar.py` (which is not edited; the driver imports its counter `count_winding` with the margins, its `dserve` client and its stored-value counter). It takes the 35 boxes from
  `I126-rpi5/jobs.txt` and `I117-rpi5/jobs.txt` of the raw clone, counts each as winding2 counted it at `--guard=all` (eps, omega, l, region, `--y0`, `--rsmult`, `--zfac`, planted zero, R_s = r_m + rsmult / min Re k with
  winding2's 200-point rule, the phase strip in double precision), with F(s) from `dserve` on `Cx<f64>`. The star's central data come from the crate's own `star` shooting for each (omega, eps) (four stars; central values agree
  with the scipy path's to 1e-9 in α_c and 1e-7 in φ(r0) at r0 = 1e-3). **r_m comes from the scipy path's `PolarProblem(...).rm`** (a definition of the problem), so the evaluator shares the problem's definition, J's symbolic source
  and r_m with the scipy path, not the integrator; the counter is a copy of winding2's, not winding2 itself.
- Per box the driver runs four checks, each of which can fail: INPUT (R_s, r_m equal winding2's log), STORED (the counter on the stored cache alone reproduces the log: count, planted check, max steps and min abs D as printed,
  no point missing), COUNT (the crate's count and planted pair equal the stored ones, steps under 0.45), MARGIN (the margin without and with the plant is at least 10 E). Recorded, not checked: whether the asked points are the
  stored ones, the walls.
- From `phase2/nonradial`, with `taylor_polar/target/complex` built (`python taylor_polar.py --complex --build`) and the raw repository beside this one: `python recount_i274.py --stars` (writes `stars.json` in `I274-mac`),
  `python recount_i274.py --boxes=NAME,...` (default: the 35), `--mutate=NAME[,NAME]` (a control on every box), `--lane=dd`, `--sub=dd`, and `python recount_i274.py --collect --extra > i274_recount_output.txt`.

### Results of the runs of record (f64 lane, one process per lane, nice 10, Apple M5 at load 5 to 8; commit of the driver 63fe72b, raw `I274-mac`)

| box | source | l | eps, omega | region | R_s | winding stored, crate | planted found (of) | max step | min abs D | margin, with plant (rad) | E (rad) | margin / 10 E | asked = stored | wall (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p7603_l2 | #126 | 2 | -1, 0.7603 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.9 | +0.0000, +0.0000 | +2.0000 of 2 | 0.39 | 6.70e-04 | 2.22e-03, 2.22e-03 | 3.10e-06 | 71.6 | yes, 147 | 10.6 |
| p7603_l3 | #126 | 3 | -1, 0.7603 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.9 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 1.68e-03 | 1.59e-03, 1.59e-03 | 3.10e-06 | 51.4 | yes, 209 | 14.7 |
| c075_l2 | #126 | 2 | +1, 0.75 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.4 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 6.88e-04 | 3.80e-04, 3.80e-04 | 3.10e-06 | 12.3 | yes, 119 | 8.0 |
| p070_l2 | #126 | 2 | -1, 0.7 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 403.0 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 7.45e-04 | 3.25e-03, 1.85e-03 | 3.10e-06 | 59.6 | yes, 149 | 9.9 |
| p070_l3 | #126 | 3 | -1, 0.7 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 403.0 | +0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 1.86e-03 | 2.96e-03, 2.96e-03 | 3.10e-06 | 95.4 | yes, 223 | 16.1 |
| p085_l2 | #126 | 2 | -1, 0.85 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 409.7 | -0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 4.93e-04 | 5.35e-04, 5.35e-04 | 3.10e-06 | 17.3 | yes, 141 | 10.4 |
| p085_l3 | #126 | 3 | -1, 0.85 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 409.7 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 1.23e-03 | 1.24e-03, 6.68e-04 | 3.10e-06 | 21.6 | yes, 221 | 14.4 |
| n1_l2 | #126 | 2 | -1, 0.7603 | Re [0.0001, 0.1], abs(Im) ≤ 0.23 | 312.0 | -0.0000, -0.0000 | +2.0000 of 2 | 0.33 | 2.82e-03 | 4.25e-02, 2.28e-03 | 3.10e-06 | 73.7 | yes, 97 | 5.1 |
| n1_l3 | #126 | 3 | -1, 0.7603 | Re [0.0001, 0.1], abs(Im) ≤ 0.23 | 312.0 | +0.0000, +0.0000 | +2.0000 of 2 | 0.35 | 3.16e-02 | 1.79e-02, 1.01e-02 | 3.10e-06 | 324.9 | yes, 125 | 5.7 |
| n3_l2 | #126 | 2 | -1, 0.7603 | Re [-0.001, 0.0001], Im [0.01, 0.23] | 312.0 | +0.0000, -0.0000 | +1.0000 of 1 | 0.39 | 2.75e-03 | 1.06e-02, 6.80e-03 | 3.10e-06 | 219.2 | yes, 144 | 7.1 |
| n3_l3 | #126 | 3 | -1, 0.7603 | Re [-0.001, 0.0001], Im [0.01, 0.23] | 312.0 | -0.0000, -0.0000 | +1.0000 of 1 | 0.38 | 3.66e-02 | 2.08e-02, 2.08e-02 | 3.10e-06 | 670.8 | yes, 152 | 7.1 |
| s1_l2 | #126 | 2 | -1, 0.7603 | Re [0.03, 0.1], abs(Im) ≤ 2.5 | 1293.2 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 1.00e-03 | 6.34e-04, 6.34e-04 | 3.13e-06 | 20.2 | yes, 201 | 38.0 |
| s1_l3 | #126 | 3 | -1, 0.7603 | Re [0.03, 0.1], abs(Im) ≤ 2.5 | 1293.2 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 2.49e-03 | 1.22e-03, 7.33e-05 | 3.14e-06 | 2.3 | yes, 249 | 49.3 |
| h1_l2 | #126 | 2 | -1, 0.7603 | Re [0.1, 2.0], Im [2.5, 6.0] | 419.7 | +0.0000, -0.0000 | +1.0000 of 1 | 0.38 | 1.05e-04 | 2.24e-03, 2.24e-03 | 3.10e-06 | 72.3 | yes, 126 | 10.3 |
| h1_l3 | #126 | 3 | -1, 0.7603 | Re [0.1, 2.0], Im [2.5, 6.0] | 419.7 | -0.0000, -0.0000 | +1.0000 of 1 | 0.38 | 2.63e-04 | 6.08e-04, 6.08e-04 | 3.10e-06 | 19.6 | yes, 148 | 11.1 |
| t1_r40 | #126 | 2 | -1, 0.7603 | Re [0.02, 0.1], Im [0.15, 0.33] | 825.5 | +0.0000, +0.0000 | +1.0000 of 1 | 0.38 | 3.73e-03 | 1.98e-02, 1.98e-02 | 3.10e-06 | 637.5 | yes, 108 | 13.4 |
| t1_r80 | #126 | 2 | -1, 0.7603 | Re [0.02, 0.1], Im [0.15, 0.33] | 1626.8 | -0.0000, +0.0000 | +1.0000 of 1 | 0.39 | 3.73e-03 | 9.01e-03, 9.01e-03 | 3.10e-06 | 290.8 | yes, 108 | 24.7 |
| t2_r40 | #126 | 2 | -1, 0.7603 | Re [0.02, 0.1], Im [1.68, 1.84] | 1870.3 | +0.0000, +0.0000 | +1.0000 of 1 | 0.40 | 9.30e-04 | 4.27e-03, 4.27e-03 | 3.78e-06 | 113.2 | yes, 106 | 27.9 |
| t2_r80 | #126 | 2 | -1, 0.7603 | Re [0.02, 0.1], Im [1.68, 1.84] | 3716.5 | +0.0000, -0.0000 | +1.0000 of 1 | 0.35 | 9.30e-04 | 6.37e-03, 3.24e-03 | 7.51e-06 | 43.2 | yes, 106 | 56.7 |
| s2_l2 | #126 | 2 | -1, 0.7603 | Re [0.01, 0.03], abs(Im) ≤ 2.5 | 3831.3 | +0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 5.30e-04 | 2.77e-03, 2.71e-03 | 9.60e-06 | 28.2 | yes, 245 | 129.4 |
| h2_l2 | #126 | 2 | -1, 0.7603 | Re [0.1, 2.0], Im [6.0, 10.0] | 422.4 | -0.0000, -0.0000 | +1.0000 of 1 | 0.31 | 2.57e-05 | 8.70e-02, 4.40e-03 | 3.10e-06 | 141.9 | yes, 108 | 13.9 |
| s3_l2 | #126 | 2 | -1, 0.7603 | Re [0.03, 0.1], Im [2.5, 6.0] | 1342.8 | -0.0000, +0.0000 | +1.0000 of 1 | 0.39 | 9.90e-05 | 1.86e-03, 1.86e-03 | 3.26e-06 | 57.1 | yes, 128 | 27.8 |
| s3_l3 | #126 | 3 | -1, 0.7603 | Re [0.03, 0.1], Im [2.5, 6.0] | 1342.8 | -0.0000, -0.0000 | +1.0000 of 1 | 0.38 | 2.71e-04 | 9.24e-03, 5.09e-03 | 3.27e-06 | 155.6 | yes, 128 | 28.5 |
| rep_l4 | #126 | 4 | -1, 0.7603 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.9 | -0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 3.02e-03 | 1.29e-03, 1.39e-04 | 3.10e-06 | 4.5 | yes, 279 | 14.2 |
| s1_l4 | #126 | 4 | -1, 0.7603 | Re [0.03, 0.1], abs(Im) ≤ 2.5 | 1293.2 | +0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 4.43e-03 | 3.70e-03, 3.70e-03 | 3.15e-06 | 117.5 | yes, 311 | 52.1 |
| n1_l4 | #126 | 4 | -1, 0.7603 | Re [0.0001, 0.1], abs(Im) ≤ 0.23 | 312.0 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 4.17e-02 | 4.39e-03, 4.39e-03 | 3.10e-06 | 141.5 | yes, 131 | 5.2 |
| rep_l5 | #126 | 5 | -1, 0.7603 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.9 | -0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 4.70e-03 | 6.06e-04, 6.06e-04 | 3.10e-06 | 19.5 | yes, 349 | 18.4 |
| n1_l5 | #126 | 5 | -1, 0.7603 | Re [0.0001, 0.1], abs(Im) ≤ 0.23 | 312.0 | -0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 7.17e-02 | 2.12e-03, 3.72e-04 | 3.10e-06 | 12.0 | yes, 145 | 6.6 |
| rep_l6 | #126 | 6 | -1, 0.7603 | Re [0.1, 2.0], abs(Im) ≤ 2.5 | 404.9 | -0.0000, -0.0000 | +2.0000 of 2 | 0.40 | 6.71e-03 | 1.05e-03, 1.05e-03 | 3.10e-06 | 33.8 | yes, 425 | 22.6 |
| s1_l6 | #126 | 6 | -1, 0.7603 | Re [0.03, 0.1], abs(Im) ≤ 2.5 | 1293.2 | +0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 8.69e-03 | 5.15e-05, 5.15e-05 | 3.15e-06 | 1.6 | yes, 445 | 71.4 |
| n1_l6 | #126 | 6 | -1, 0.7603 | Re [0.0001, 0.1], abs(Im) ≤ 0.23 | 312.0 | +0.0000, -0.0000 | +2.0000 of 2 | 0.39 | 1.35e-01 | 4.83e-03, 4.83e-03 | 3.10e-06 | 155.7 | yes, 157 | 6.1 |
| b25_l2 | #117 | 2 | -1, 0.7603 | Re [2.0, 5.0], abs(Im) ≤ 10.0 | 44.0 | +0.0000, +0.0000 | +2.0000 of 2 | 0.39 | 1.95e-05 | 5.63e-03, 2.92e-03 | 3.10e-06 | 94.3 | yes, 195 | 1.8 |
| b25_l3 | #117 | 3 | -1, 0.7603 | Re [2.0, 5.0], abs(Im) ≤ 10.0 | 44.0 | -0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 4.87e-05 | 7.72e-04, 7.72e-04 | 3.10e-06 | 24.9 | yes, 245 | 2.4 |
| h2_l3 | #117 | 3 | -1, 0.7603 | Re [0.1, 2.0], Im [6.0, 10.0] | 422.4 | +0.0000, -0.0000 | +1.0000 of 1 | 0.38 | 6.43e-05 | 2.12e-02, 2.12e-02 | 3.10e-06 | 683.2 | yes, 110 | 12.4 |
| h3_l2 | #117 | 2 | -1, 0.7603 | Re [0.1, 2.0], Im [10.0, 20.0] | 423.6 | -0.0000, -0.0000 | +1.0000 of 1 | 0.28 | 3.38e-06 | 2.95e-02, 2.75e-03 | 3.10e-06 | 88.8 | yes, 144 | 32.3 |
| s1_l5 (extra) | #115 | 5 | -1, 0.7603 | Re [0.03, 0.1], abs(Im) ≤ 2.5 | 1293.2 | -0.0000, +0.0000 | +2.0000 of 2 | 0.40 | 7.21e-03 | 3.74e-04, 3.74e-04 | 3.15e-06 | 11.9 | yes, 387 | 49.3 |

`s1_l5` is #115's box, outside both lists (its guard-1 count lost 2π); it is run as a labeled extra. The 35 stored windings are 0 (the sign of zero is not significant), every stored planted check passed, the stored max steps and min abs D
are equal to the crate's as printed in all 36 rows. "asked = stored" means 0 points asked that the cache lacks and 0 stored points not asked, from both counts (without and with the plant) together.

| Check | Result |
|---|---|
| INPUT, STORED, COUNT, MARGIN | OK in 35 of 35 boxes (and the extra) |
| crate against the stored values over the asked points | phase 9.4e-10 to 9.6e-6 rad (largest: s2_l2), modulus 5.3e-11 to 6.2e-8 (largest: s3_l3) |
| dd lane on rep_l4, s1_l3, s1_l6 (`run_07`) | same count, planted pair, margins and phase against stored (1.00e-6, 3.14e-6, 3.15e-6); f64 against dd at the common points 6e-13 rad, 1.3e-13 modulus |
| walls | crate 1.8 s (b25_l2) to 129 s (s2_l2) per box, 0.07 s per D at the median, 0.8 s at most (R_s 3800); setup (star, J table) 4 to 7 s per box not included; 483 and 506 s per lane |

**Margins and the stored phase error.** Six boxes have a margin under 6e-4 rad: s1 at l = 6 (5.15e-5), s1 at l = 3 (7.33e-5, with the plant), rep at l = 4 (1.39e-4, with the plant), n1 at l = 5 (3.72e-4, with the plant), c075 (3.80e-4),
p085 at l = 2 (5.35e-4); the others are at 6.06e-4 or above. The crate-against-stored phase, which is the stored caches' phase error (rtol 1e-8; the crate's own error is 1e-10 at R_s 1293, #188's X1b), is about 1e-6 rad at R_s 405
(0.8e-6 to 1.2e-6 for l = 2 to 6 and omega 0.70 to 0.85; 2.5e-6 in h3_l2, |Im s| up to 20), 1e-7 in the n1 boxes and 1e-9 in the n3 boxes (|Im s| ≤ 0.23, R_s 312), 3e-7 and 6e-7 in the t1 boxes (R_s 825, 1627), 3.1e-6 to 3.3e-6 at R_s 1293 to 1343 (s1, s3), 3.8e-6 (t2_r40, R_s 1870), 7.5e-6 (t2_r80, 3717) and
9.6e-6 (s2_l2, 3831). So #188's 3.1e-6 is a floor, not the worst case, at R_s above 1800. The margin is at least 16 times the phase error in every box (s1 at l = 6: 16.3; s1 at l = 3: 23.3; rep at l = 4: 44.9, the rest above 100).
The crate's count itself does not depend on this: its margin over its own error is 5e5 in s1 at l = 6. The stored count has 1.6 times the declared 10 E there.

### The controls (each run alone on all 35 boxes; effects as computed in development runs on five boxes before the runs of record)

| control | target | fired | effect over the 35 boxes |
|---|---|---|---|
| `reverse` | COUNT, STORED | 35 of 35 | planted difference off the expectation by 2.0 to 4.0 (tolerance 0.05) |
| `wrongdouble` | COUNT, STORED | 35 of 35 | off by 1.0 |
| `misplant` | COUNT, STORED | 35 of 35 | off by 1.0 to 2.0 |
| `onesided` | COUNT, STORED | **21 of 22 symmetric boxes** (identity in the 13 upper boxes) | off by 0.0254 to 0.527; **not fired on s2_l2** (+1.9746 against 2, inside 0.05: the box is 0.02 wide in Re s) |
| `jsign`, `star_eps` | MARGIN | 35 of 35 | phase against stored: `jsign` 3.4e-2 (n3_l3, margin / 10 E 0.06; the next 0.001) to 3.14 rad, `star_eps` 2.1 to 3.14 rad; `star_eps` stops the crate on c075_l2 (the flipped-eps star does not solve), counted as fired |
| `rs_shift`, `strip_off` | MARGIN | 35 of 35 | `strip_off` 1.97 to 3.14 rad; `rs_shift` 2.9e-3 to 3.13 rad: **weakest on n3_l3, margin / 10 E 0.72** (fires, by a factor 1.4) |
| `kmin_shift` | INPUT | 35 of 35 | R_s off the log's by 0.2 to 37.7 (tolerance 0.051) |

### Defects and discrepancies found

- **`onesided` does not fire on s2_l2** (declared: every control fires on every box it applies to). The other three counter controls fire there. The planted zero 0.015 + 0.25i sits 0.25 above the real axis in a box 0.02 wide, so
  breaking the conjugate symmetry costs 0.025 of the planted count. A sharper plant for new narrow boxes would sit closer to the axis than the box is wide.
- **#188's "the counter's smallest margin is 2.2e-3 rad" and the issue's "2.2e-3 covers them" hold for b1 and b2 only.** Over these 35 boxes the smallest is 5.15e-5 rad; the stored phase error is larger than #188's 3.1e-6 at R_s above 1800. The
  declared criterion (10 E) is met in every box, with 1.63 as the least ratio; it was not met with a large margin in s1 at l = 6.
- The evaluator shares r_m, J's symbolic source and the problem's definition with the scipy path, and the counter is a copy of winding2's; the independent part is the integrator (Taylor series on the pair lane against scipy's DOP853 chunks).
- After the runs of record only `--collect` was edited (extra-box rows, a numeric controls table, the result line); `run_box` is the code of 63fe72b.

### Recommended tasks

1. **The 30 Z boxes of #126's list on the crate.** What: counts of zeros of Z(r_m; s) with the crate, the poles of D. Why: the Z counts (#121, #124, #126) have no second evaluator. Accept: each box's count and planted pair equal the stored ones, with the margins
   of this section, and a control per box. Depends: #188's task 3 (Z itself).
2. **A stored-phase-error floor for #116's strips.** What: before counting strips with R_s of 10³ to 10⁴ in scipy at rtol 1e-8, compare with the crate at the same points (f64, 0.1 to 1.2 s per D). Why: the stored phase error here is 3e-6 at R_s 1293 and 1e-5 at 3800, so
   it would be about 2.5e-5 at 10⁴ if it grew linearly with R_s (the t1 boxes show it does not depend on R_s alone), against margins like 5e-5. Accept: the crate-against-scipy phase at 5 points of a strip at R_s 5000 and 10⁴, and the strip's margin against it. Depends: #116.
3. **Print the margin in winding2's RESULT line.** What: `winding2.py` prints the smallest distance of any compared quantity from its thresholds, with and without the plant. Why: a count whose margin is under 10 times its evaluator's phase error is
   visible only after this recount. Accept: the line is printed; a control that perturbs D by 1e-3 rad changes it. Depends: none.

### Coordinator's review (#274)

Merged at bf159db. Review folder `negative-mass-raw/I274-mac-review` at 916c4384, criteria committed (f5be0514) before the first
run of `ind274.py`, with one amendment (A1) after run 1.

- **Rerun on the Mac** from 6f91397: the boxes s1_l6 (thinnest margin) and s2_l2 (where `onesided` does not fire) give 445 and
  245 crate evaluations bitwise equal to the runner's, with the same verdicts and margins. The collector prints
  `i274_recount_output.txt` byte for byte.
- **ind274**, 2 of 2 after A1. It shares only the crate's output files and the stored caches. It maps each box to its cache by
  its own construction, finds every stored point among the crate's evaluations in all 36 files, and compares |D|, which the
  phase strip leaves alone: the worst | |D_crate|/|D_cache| − 1 | is 6.2e-8 over 6811 points. The mutations `scale` and `drop` fire.
- A1: run 1 assumed the record files hold only the record count's points. They also hold the counter controls' evaluations,
  and a search by l alone matched boxes that share a region to the wrong star.
- `onesided` not firing on s2_l2 stays as reported. The thinnest margin, 5.15e-5 rad, is 16 times the stored phase error there.
- Paper II gains one sentence: the same code in double precision reproduces all 35 counts.

## #197: dd against qd at the capped row (5, 6000)

Script `taylor_qd197.py` (coordinator), run on dh610-fedora (x86-64), raw `I197-dh610` (9cb7d38f). Status: *numerical evidence*.

#114's capped row (l, γ) = (5, 6000), all five variants, from the crate in quad-double (Taylor tol 1.5e-62) against double-double
(tol 1.2e-30), order 30 in both:

| variant | \|D_qd/D_dd − 1\| |
|---|---|
| base | 6.9e-26 |
| tol | 1.0e-26 |
| phi | 6.5e-25 |
| r90 | 1.6e-25 |
| r0 | 5.4e-26 |

- For the tol variant (1e-12, the same steps in both lanes) the difference is the arithmetic alone.
- dd's strings on x86-64 equal #187's stored ones.
- The control, dd at tol 1e-12 against qd's base, is 1.4e-14. A 1e-18 scale of D_qd fails the 1e-20 bar, so the check can fail.
- dd's roundoff and tol truncation at this γ are therefore at most 6.5e-25 relative, below #187's E2 (1.3e-24).
- qd's own error is not bounded separately, and both lanes run the same method. This tests precision, not the method.
- Coordinator's review: `analyze` rerun on the Mac from the raw jsonl is equal to dh610's log apart from the reference's path.

## #199: the binary's features on every run

The crate has a `features` command (`{"cmd":"features","features":"..."}`, comma separated, `none` for the default
build), and `taylor_polar.py` prints `features: <list>` as the first line of every run, plain, `--rows` and
`--complex`; a binary built before this reports `unknown`. `--features=NAME` on a run (not on `--build`) is a check: the
run exits 1 if the binary reports anything else. On the Mac (2026-12-17) the default, `--features=lib_plane` and
`--complex` builds report `none`, `lib_plane` and `complex`; the default binary asked for `lib_plane`, and the
`lib_plane` binary asked for `none`, each exit 1; `--only=A2` on the rebuilt default binary passes as before (4.23e-07
against the bar 2.1e-04). The default build was restored after the test.

## #288: the table from multishoot 10.2.2

Status: **numerical evidence**. Step 1 of #288 only: the crate takes J's table from the crates.io release multishoot 10.2.2 and
drops its own table builder, `width_of` and the feature `lib_table`. All four acceptance items are met: `jtable` for l = 2 to 6
(and l = 2 on the second range) is byte-equal to #192's `s3_steps_out/` (six `cmp`, exit 0); the 22 default checks pass and
`--mutate=wide_table` fails T3 and A2; `cargo tree` names no git source. The table's bits (the low word of every double-double
coefficient included) equal those of the own build and of the git pin 75d1e1e in all six cases. The "Design" below was written
before any run of record (saved as `DESIGN.md` at 10:06:42 UTC; first run 10:08:02). Step 2 (look up J from the library with
`Table::shifted` and `TableJets`) is not started; "What step 2 needs" says what it waits for. Raw folder
`negative-mass-raw/I288-negative-mass-sprite2` (README first). No sentence here claims novelty.

### Design (written before any run of record; saved as `DESIGN.md` of the raw folder at the same time)

**The change.**

| File | Change |
|---|---|
| `Cargo.toml` | `multishoot_tables = { package = "multishoot", version = "=10.2.2", features = ["mutate"] }`, not optional. The feature `lib_table` is removed. The default build keeps `multishoot = "=5.0.0"` and `multidouble = "6.1.0"`. |
| `Cargo.lock` | resolved by cargo with the existing entries kept (`cargo build`, then `--locked` from then on); the git package of 75d1e1e is gone. |
| `src/table.rs` | `build_table` is the library call (the former `lib_table` body), without `cfg`. `width_of`, the own `build_table` and its `cfg` branches are removed. `j_about`, `entry_series`, `linear_rel`, `jsign_flip`, `JSource` stay. |
| `src/main.rs` | the `"table":"multishoot"` field of the `setup` record is removed (one path: it carries no information, and the record then equals the base default build's), and `enabled_features` no longer lists `lib_table`. A command `jtablehash` is added (below). |

**Across the two multidouble majors.** The crate's `DD` is multidouble 6.1.0's; the library's `DD` is multidouble 10.5.x's (the
crate reaches it as `multishoot_tables::DD`). Both are `struct DD { pub hi: f64, pub lo: f64 }`. The copy is by fields, in both
directions (`JSource::series` writes `LibDD { hi, lo }`; the read of `Table::series` builds `DD { hi, lo }`), never through
`DD::new` (which renormalizes) or through `f64`. The library reads each coefficient only through `to_f64` (which is `hi` when
`lo == 0`, else `hi + lo`, the same text in both majors) to set the step; it never does arithmetic on the table's DD in
`Table::build`. So the table's bits are the bits `j_about` made, whatever multidouble major holds the library's type.

**What differs between 75d1e1e's `src/table.rs` and 10.2.2's** (`diff` of the two files, read before any run): 8 lines.
`pow2(e)` was a private function `f64::from_bits(((1023 + e) as u64) << 52)` (exact for e in -1022..=1023); in 10.2.2 it is
`crate::bits::pow2`, multidouble's `pow2i` (exact for -1074..=1023, with the subnormal branch). The table calls `pow2` with
64 (`frexp2`) and with arguments in -1000..=1000 (`scale2`), where both are the same bits. Nothing else in the file differs:
the rule, the bisection, the stored series and `shift` are the same text. Planted check P0 below runs both `pow2` over every
e. Elsewhere in the crate the library's `Real` for `DD` (blanket over multidouble's `real::Real`) gives the same `to_f64`.
What a change in the step list would therefore have to come from: the crate's own J series (unchanged), or the bits of the
copy. I expect the step lists to be byte-equal.

**Checks. Each has a control that must fire, and a pass rule written here.**

| id | check | pass rule | control (must fail) |
|---|---|---|---|
| B0 | stage 3 reproduced at base a0aa8dd: build default and `--features lib_table` (git pin 75d1e1e), `s3_steps.py` on the two, `cmp` of its six `--out` files against `s3_steps_out/` | `s3_steps.py` exit 0 and six `cmp` exit 0. If any differs, stop: nothing after B0 is trusted until the cause is known | `s3_steps.py --mutate=lib_last4` exits 1 (stage 3's control, on the base lib_table binary) |
| C1 | the new binary's `jtable` for l = 2 to 6 on [5e-4, 34.7] and l = 2 on [1.5e-3, 24.6]: `s3_steps.py A=base default, B=new --out=DIR`, then `cmp DIR/<file> s3_steps_out/<file>` for the six files | exit 0 and six `cmp` exit 0 (the files hold the breakpoints of A and of B, so equal files mean A = B = the stored lists) | `--mutate=lib_last4` on the new binary: exit 1 and `cmp` exit 1 on the six files |
| C1b | `jtablehash` (new command, FNV-1a 64 over the bits of x0, x1 and every hi and lo of every coefficient of J0 and J1, one hash per table and one per step), six cases as C1, for base default (own `build_table`), base `lib_table` (git pin) and new. This reaches what the 20-digit strings and the breakpoints do not: the low word of each double-double. The base binaries get the same command (a patch to `main.rs` only, built as a scratch tree) | the three binaries print the same head (steps, pattern, table hash) and the same per-step hashes in all six cases | `mutate=jsign`, `lib_last4`, `wide_table` on the new binary; and `drop_lo_in`, `drop_lo_out` (new, in `table.rs`: the copy into the library, or out of it, sets `lo` to 0). Each must change the table hash in at least one case. Planted truth for the hash: `jtablehash selftest=1` prints FNV-1a 64 of the bytes `a` and `foobar` as the code computes it, and a Python script compares them with its own FNV (published values af63dc4c8601ec8c, 85944171f73967e8) |
| C2 | `python taylor_polar.py` default mode, the 22 checks, with `target/bins` holding old_default, old_libplane (base builds) and new_default, new_libplane (new builds), so that R1 compares the records of the base and new binaries (every field except times, as strings) | 22 passed, 0 failed, 1 skipped (TS needs a scipy timing file, as in #192). The check lines are compared token by token with `I192-mac/run_44` (times and load excepted) and the differences listed | R1's own control `r1_ulp`; and C3 |
| C3 | `python taylor_polar.py --mutate=wide_table` | exit 1, T3 and A2 fail, "every targeted check failed" | none needed (it is a control); the unmutated T3 and A2 pass in C2 |
| C4 | `cargo tree --locked -e all` for the default, `lib_plane` and `complex` builds, and `grep git+ Cargo.lock` | no line names a git source (no `(git+`, `Cargo.lock` has no `git+`); also `cargo build --features lib_table` fails (no such feature) and `grep -rn lib_table src` finds nothing | the same commands on the base tree: `cargo tree --features lib_table` names git+ |
| C5 | the builds `--locked`: default, `lib_plane`, `complex`; `features` reports none, lib_plane, complex; `jtablehash` of `lib_plane` and `complex` builds equals the default's in the six cases | all build, all hashes equal | none (a build is a build); the hash control above |

**Planted case P0 (the one thing in 10.2.2 that is not the 75d1e1e text).** For every e in -1074..=1023, `pow2_old(e)`
(the formula above) and multidouble's `pow2i(e)` against the exact power of two formed by repeated doubling or halving
of 1.0 in f64. Expected: `pow2i` equals the exact value for all e; `pow2_old` equals it for -1022..=1023 and differs
for e < -1022. The comparison must therefore report a difference below -1022 (that is the control: a comparison that
found none there could not fail); the table's range of arguments, -1000..=1000 and 64, must show none.

**Time.** This machine is slow: the 22 checks are run as `--only=` groups (at most 4 processes, `nice -n 10`,
`OMP_NUM_THREADS=1`), logs written line by line; the union of the check lines is the 22. #192's single run took 2982 s on a
loaded Mac.

**Not done (scope).** The `--rows` checks, the complex-mode checks (`--complex`), and any run of `lib_plane` or `complex`
beyond the builds, `features` and C5's hashes. Step 2.

### Results

Machine: a Fly sprite (x86_64, 8 cores); #192's runs were on an aarch64 Mac. Base a0aa8dd.

| id | result |
|---|---|
| B0, stage 3 reproduced at the base | **met**. Base default (own `build_table`) and `lib_table` (git pin 75d1e1e) built; `s3_steps.py` exit 0 (464 against 464 steps at l = 2 to 6, 389 against 389; every breakpoint bitwise equal); the six `--out` files `cmp` exit 0 against `s3_steps_out/`. Control `--mutate=lib_last4` on the base `lib_table` binary: exit 1 (532 steps), the six `cmp` exit 1 (`B0_*.log`) |
| C1, the new binary's six step lists | **met**. `s3_steps.py` base default against new: exit 0; the six `cmp` against `s3_steps_out/` exit 0. Control `lib_last4` on the new binary: exit 1, six `cmp` exit 1 (`C1_s3_steps_new.log`). The comment-only edit made after these runs changed the binary by 24 bytes; C1 and C1b were rerun on that final binary: exit 0, six `cmp` exit 0 (`C1_final_binary.log`); T1, T2, T3, A2, R1 passed on it and `--mutate=wide_table` exited 1 with T3 and A2 failing (`F_final_binary_subset.log`) |
| C1b, the bits | **met**. `jtablehash` of the base own build, the base git pin 75d1e1e and the new build: the same table hash and the same per-step hashes in all six cases (464, 464, 464, 464, 464 and 389 steps). The hash covers x0, x1 and both words of every coefficient of J0 and J1. Planted truth: the binary's FNV-1a 64 of `a` and `foobar` equal the published values and this script's own (af63dc4c8601ec8c, 85944171f73967e8) |
| C1b controls | each changes the table hash (l = 2, 6): `drop_lo_in` and `drop_lo_out` (the low word zeroed on the way into or out of the library; 4ff067341ec05096, 6d6d2aa1b7751233 against 847e69683cb3eb9d, 32fb60f8aa4e7558), `jsign` (4849b3a95cbf3002, 1cb3c506696ad72e), `lib_last4` (532 steps), `wide_table` (87 steps). The two `drop_lo` controls give the same bits as each other: the table is the same either way |
| C2, the 22 default checks | **met**: 22 passed, 0 failed, in three `--only=` groups (14 checks 2492 s, 6 checks 185 s, 2 checks 1131 s; TS, which needs a scipy timing file, is not run, as in #192). R1 ran with `target/bins` holding the base builds as old_default and old_libplane and the new builds as new_default and new_libplane: 65 + 65 records (d at l = 2, 6, f64, dd, qd; planted; star), every field but the times, 0 differ. 1446 tokens against #192's `run_44`: 67 differ, 49 of them times (A2, A4, A5, A6, L1). The other 18 are in S2 (1) and V4 (17), which compare the crate with scipy; see "Found" |
| C3, `--mutate=wide_table` | **met**: exit 1, T3 (worst entry relative to itself 26.3, bar 1e-20) and A2 fail, "every targeted check failed", the same numbers as #192's `run_47` |
| C4, no git source | **met**: `cargo tree --locked -e all` for the default, `lib_plane`, `complex` and `lib_plane,complex` builds: 0 lines naming git (multishoot 5.0.0 and 10.2.2, multidouble 6.1.0 and 10.5.1, multisolver 0.3.0 and 0.9.3, all crates.io); `Cargo.lock` has no `git+` (the base's has 2); `cargo build --features lib_table` exits 101 (no such feature); `grep lib_table src` finds nothing. Control: the base tree's `cargo tree --features lib_table` shows the two lines `(https://github.com/nmoinvaz/multishoot?rev=75d1e1e...)` |
| C5, the other builds | **met**: default, `lib_plane` and `complex` build with `--locked`; `features` reports none, lib_plane, complex; `jtablehash` of the three equals in the six cases |
| P0, `pow2` | **as designed**: multidouble 10's `pow2i` equals the exact power for all 2098 exponents -1074..=1023; the old formula equals it for -1022..=1023 and differs at all 52 exponents -1074..=-1023 (the control: the comparison can report a difference). The table's arguments (64, -1000..=1000) are in the equal range |
| build time, extra | `t_table` of `d lane=dd` at l = 2 and l = 6, two runs each: 14.96 to 15.03 s (base own build) and 15.01 to 15.23 s (new), 422 table steps and `linear_defect` (5.124e-25, 3.335e-24) equal |

### Found

1. **S2 and V4 differ from #192's Mac log in non-time tokens, and not because of the change.** S2 printed 1.73e-12 (Mac: 1.97e-12) and V4's worst
   crate against scipy 1.74e-09 (Mac: 8.48e-10). Both compare the crate with scipy's DOP853. On this machine V4's 181 tokens are equal between
   the base default and the new binary (0 differ), and S2 is equal between the two when the same checks run before it (1.73e-12 after T1, T2, S1,
   in both); run alone S2 printed 1.13e-12 on both. So S2's value depends on what ran before it in the process (not found why) and the platform
   (scipy 1.18.1, numpy 2.5.4, x86_64). No bar was near: S2's bar is 1e-9, V4's 1e-7.
2. **The drop_lo controls are not caught by A2** (bar 2.1e-4); T3 (bar 1e-20) catches them (3.29e-15). The 22 checks therefore cannot see a lost low
   word through D, only through T3's bar.
3. **`taylor_polar.py` is not edited, and the sections above are not.** The "#192" section and the pin passages above describe the crate as of #192 (feature `lib_table`, git pin 75d1e1e). The docstring of `taylor_polar.py` still lists `--features=lib_table` and its `build` sets `CARGO_NET_GIT_FETCH_WITH_CLI`,
   which no build needs now. The build line works unchanged.
4. **The `setup` record of `d` no longer has `"table":"multishoot"`** (the field was only under `lib_table`); the default build's record is
   the base default's, and R1 compares them.
5. **The table's coefficients are copied by words between two multidouble majors**, and that is the one place the change adds code. It is
   checked by C1b (bits) and by T3; its mutation `drop_lo_in` is not registered in `taylor_polar.py`'s `CONTROLS`.

### Not run

`--rows`, `--complex` checks and any run of `lib_plane` or `complex` beyond C5; TS. Only one machine and one architecture, so the claim of equal bits
across machines rests on the six `cmp` against the lists stored from the Mac (breakpoints) and on equal bits between three builds here.

### What step 2 needs

Step 2 (`Table::shifted` and `TableJets` for the lookups, J0 + s² J1 formed before the shift) was not started. It waits for:

1. **The plane's cap (#256, multishoot#138)**, not merged or released.
2. **A plane of the same major.** `TableJets` implements 10.2.2's `plane::JetSource` (`jets(x0, kj, out)`, no s²) over 10.2.2's lanes (multidouble
   10). The crate's `lib_plane` feeds multishoot 5.0.0's `Plane` through `Bridge`, with multidouble 6 lanes. Using `TableJets` needs either the plane
   and lanes moved to 10.2.2 (a repin of `lib_plane`, `Num::Lib`, `to_lib` and `from_lib`), or a copy of each shifted series across the two
   majors on every lookup.
3. **A way to form J0 + s² J1 before the shift.** `Table::shifted` shifts one stored function and `TableJets::jets` has no s² parameter. Shifting J0 and
   J1 separately and adding after the shift changes the rounding, so D would differ in the last digits from #192's rows (shift is linear but not
   bitwise). Equal bits need a library change (a table of J0 + s² J1 per gamma, or an s² parameter), or the differences are to be explained as rounding.


### Coordinator's review (#288, step 1)

Read: the saved design (raw `DESIGN.md`, 10:06:42 UTC, before the first run of record at 10:08:02), the report and the diff.
The files are those the brief names; the usage line of `taylor_polar.py` that still named `--features=lib_table` is updated
by the coordinator (text only).

Rerun on the Mac (aarch64; Rust stable, `--release --locked`), into raw `I288-negative-mass-sprite2/mac_review`:

- Builds: the base (main) and the new tree, default and `lib_plane`, all exit 0. `cargo tree --all-features` names no git source
  in the new tree and names the pin 75d1e1e in the base tree (the control).
- `s3_steps.py` base against new: exit 0, and the six step lists are byte-equal (`cmp`) to `I192-mac/s3_steps_out/`. With
  `--mutate=lib_last4` it exits 1 and all six `cmp` fail. So the table's bits are the same on aarch64 as on the sprite's x86_64.
- The default checks but TS in one invocation (`run_checks.sh`): 22 passed, 0 failed, 1745 s. Against #192's Mac log `run_44`,
  49 of 1446 tokens differ, all of them times; S2 and V4 are equal token for token. The sprite's 18 differing S2 and V4 tokens
  (its discrepancy 1) are therefore a platform difference, not the change.
- `--mutate=wide_table`: T3 and A2 fail, as they must.

Remark: the 22 checks see a lost low word of the table only through T3 (the sprite's `drop_lo_*` controls); A2's bar is too
wide for it. `jtablehash` stays in the crate, since the claim of equal low words rests on it.

Status: step 1 *numerical evidence* (equal bits shown on two platforms); step 2 not started, filed separately.

## #293: the Z boxes recounted

Status: **numerical evidence**. The crate's `zserve` (f64 complex lane, an explicit Taylor integrator of order 30) gives the stored count in all 30 Z boxes of #126's
list (#121's 21 and #124's nine): winding 0, the planted pair returned (+2 in the 21 symmetric boxes, +1 in the 9 upper ones), every phase step under 0.45 rad, and
the counter asks **exactly the points zerilli_zeros.py stored** (2675 points in all, none outside the caches, none left out). Z against the stored values at every
stored point agrees to 4.3e-11 in modulus (bar 1e-6) and 4.3e-11 rad in phase; the thinnest margin is 7.2e-4 rad (p085_l2, with the plant), 7.2e4 times 10 E. All
16 controls that apply fire on every box they apply to except five declared non-fires (design). No box is not run. Every number is in `i293_recount_output.txt`
(made by `recount_i293.py --collect`; raw folder `negative-mass-raw/I293-negative-mass-sprite2`, README first, `DESIGN.md` saved before the first run of record). No
sentence here claims novelty.

### Design (written before any run of record; saved as `DESIGN.md` of the raw folder at the same time)

Development runs came first: the crate against the stored cache of the §5 box and four others, then all 30 boxes (records, flat runs and every
control). They are in `jsonl_dev/` and `results_dev/` of the raw folder, not the runs of record. They matched the stored counts in all 30
boxes, so the thresholds below were not tuned to a failure; two things they changed are named where they occur (a control replaced, five
expected non-fires declared).

**The 30 boxes.** `I126-rpi5/jobs.txt` has 34 lines whose script is `zerilli_zeros.py`. Lines 32 to 61 are the 30 Z boxes: #121's 21
(lines 32 to 52, run on the Windows machine) and #124's nine (lines 53 to 61, on the Pi). Lines 62 to 65 are not boxes: `z_flat` (the §5 box
with `--flat`) and `z_mut_reverse`, `z_mut_nonorm`, `z_mut_lshift` (the §5 box with `--mutate`, which must fail). They have no count of
record, so they are controls of the stored runs and are not recounted as boxes. `z_flat` is used below as a stored flat cache. There is no
`z_rep_l2`: §5's box at l = 2 is `z_p7603_l2`. Each box's log is `I126-rpi5/z_<box>.log` and its cache
`I126-rpi5/cache/zerilli_zeros_cache_<tag>.pkl`; every log ends "all checks passed". The order below is the order of the runs: the pilot first, then
`jobs.txt`'s order.

| # | box (job `z_<box>`) | source | l | eps, omega | region of Re s, Im s | plant | R_z | stored winding | stored planted | stored max step | stored min abs Z | stored points |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | n1_l6 | #124 | 6 | -1, 0.7603 | [0.0001, 0.1] x [-0.23, 0.23] (symmetric) | 0.0005+0.12i | 1600074.1 | +0.0000 | +2 of 2 | 0.11 | 1.94e+00 | 73 |
| 2 | p7603_l2 | #121 | 2 | -1, 0.7603 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 874.1 | +0.0000 | +2 of 2 | 0.36 | 5.59e-01 | 71 |
| 3 | p7603_l3 | #121 | 3 | -1, 0.7603 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1074.1 | +0.0000 | +2 of 2 | 0.29 | 5.59e-01 | 67 |
| 4 | c075_l2 | #121 | 2 | +1, 0.75 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 873.8 | +0.0000 | +2 of 2 | 0.36 | 5.59e-01 | 67 |
| 5 | p070_l2 | #121 | 2 | -1, 0.7 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 873.0 | -0.0000 | +2 of 2 | 0.36 | 5.59e-01 | 67 |
| 6 | p070_l3 | #121 | 3 | -1, 0.7 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1073.0 | +0.0000 | +2 of 2 | 0.28 | 5.59e-01 | 67 |
| 7 | p085_l2 | #121 | 2 | -1, 0.85 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 877.9 | -0.0000 | +2 of 2 | 0.38 | 5.59e-01 | 67 |
| 8 | p085_l3 | #121 | 3 | -1, 0.85 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1077.9 | +0.0000 | +2 of 2 | 0.32 | 5.59e-01 | 67 |
| 9 | n1_l2 | #121 | 2 | -1, 0.7603 | [0.0001, 0.1] x [-0.23, 0.23] (symmetric) | 0.0005+0.12i | 800074.1 | -0.0000 | +2 of 2 | 0.23 | 2.04e+00 | 73 |
| 10 | n1_l3 | #121 | 3 | -1, 0.7603 | [0.0001, 0.1] x [-0.23, 0.23] (symmetric) | 0.0005+0.12i | 1000074.1 | -0.0000 | +2 of 2 | 0.22 | 2.07e+00 | 74 |
| 11 | s1_l2 | #121 | 2 | -1, 0.7603 | [0.03, 0.1] x [-2.5, 2.5] (symmetric) | 0.04+0.25i | 2740.8 | -0.0000 | +2 of 2 | 0.36 | 6.32e-01 | 83 |
| 12 | s1_l3 | #121 | 3 | -1, 0.7603 | [0.03, 0.1] x [-2.5, 2.5] (symmetric) | 0.04+0.25i | 3407.4 | +0.0000 | +2 of 2 | 0.35 | 6.33e-01 | 81 |
| 13 | h1_l2 | #121 | 2 | -1, 0.7603 | [0.1, 2.0] x [2.5, 6.0] | 0.3+2.7i | 106.1 | -0.0000 | +1 of 1 | 0.04 | 3.98e-01 | 89 |
| 14 | h1_l3 | #121 | 3 | -1, 0.7603 | [0.1, 2.0] x [2.5, 6.0] | 0.3+2.7i | 114.1 | -0.0000 | +1 of 1 | 0.04 | 3.98e-01 | 89 |
| 15 | t1_z1 | #121 | 2 | -1, 0.7603 | [0.02, 0.1] x [0.15, 0.33] | 0.03+0.25i | 602.8 | +0.0000 | +1 of 1 | 0.04 | 1.73e+00 | 88 |
| 16 | t1_z2 | #121 | 2 | -1, 0.7603 | [0.02, 0.1] x [0.15, 0.33] | 0.03+0.25i | 1131.4 (zfac 2) | +0.0000 | +1 of 1 | 0.04 | 1.73e+00 | 88 |
| 17 | t2_z1 | #121 | 2 | -1, 0.7603 | [0.02, 0.1] x [1.68, 1.84] | 0.03+1.77i | 121.7 | -0.0000 | +1 of 1 | 0.00 | 7.37e-01 | 86 |
| 18 | t2_z2 | #121 | 2 | -1, 0.7603 | [0.02, 0.1] x [1.68, 1.84] | 0.03+1.77i | 169.3 (zfac 2) | +0.0000 | +1 of 1 | 0.00 | 7.37e-01 | 86 |
| 19 | s2_l2 | #121 | 2 | -1, 0.7603 | [0.01, 0.03] x [-2.5, 2.5] (symmetric) | 0.015+0.25i | 8074.1 | +0.0000 | +2 of 2 | 0.31 | 6.33e-01 | 93 |
| 20 | h2_l2 | #121 | 2 | -1, 0.7603 | [0.1, 2.0] x [6.0, 10.0] | 0.3+6.2i | 87.4 | +0.0000 | +1 of 1 | 0.02 | 3.13e-01 | 90 |
| 21 | s3_l2 | #121 | 2 | -1, 0.7603 | [0.03, 0.1] x [2.5, 6.0] | 0.05+3.0i | 106.1 | +0.0000 | +1 of 1 | 0.00 | 4.08e-01 | 99 |
| 22 | s3_l3 | #121 | 3 | -1, 0.7603 | [0.03, 0.1] x [2.5, 6.0] | 0.05+3.0i | 114.1 | +0.0000 | +1 of 1 | 0.00 | 4.08e-01 | 99 |
| 23 | rep_l4 | #124 | 4 | -1, 0.7603 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1274.1 | +0.0000 | +2 of 2 | 0.27 | 5.59e-01 | 67 |
| 24 | s1_l4 | #124 | 4 | -1, 0.7603 | [0.03, 0.1] x [-2.5, 2.5] (symmetric) | 0.04+0.25i | 4074.1 | +0.0000 | +2 of 2 | 0.27 | 6.33e-01 | 82 |
| 25 | n1_l4 | #124 | 4 | -1, 0.7603 | [0.0001, 0.1] x [-0.23, 0.23] (symmetric) | 0.0005+0.12i | 1200074.1 | +0.0000 | +2 of 2 | 0.22 | 2.10e+00 | 73 |
| 26 | rep_l5 | #124 | 5 | -1, 0.7603 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1474.1 | -0.0000 | +2 of 2 | 0.26 | 5.59e-01 | 67 |
| 27 | s1_l5 | #124 | 5 | -1, 0.7603 | [0.03, 0.1] x [-2.5, 2.5] (symmetric) | 0.04+0.25i | 4740.8 | +0.0000 | +2 of 2 | 0.27 | 6.34e-01 | 82 |
| 28 | n1_l5 | #124 | 5 | -1, 0.7603 | [0.0001, 0.1] x [-0.23, 0.23] (symmetric) | 0.0005+0.12i | 1400074.1 | -0.0000 | +2 of 2 | 0.22 | 2.09e+00 | 73 |
| 29 | rep_l6 | #124 | 6 | -1, 0.7603 | [0.1, 2.0] x [-2.5, 2.5] (symmetric) | 0.3+1.76i | 1674.1 | +0.0000 | +2 of 2 | 0.34 | 5.59e-01 | 65 |
| 30 | s1_l6 | #124 | 6 | -1, 0.7603 | [0.03, 0.1] x [-2.5, 2.5] (symmetric) | 0.04+0.25i | 5407.4 | +0.0000 | +2 of 2 | 0.37 | 6.34e-01 | 81 |

**What the crate must give.** `zserve` (new, `src/zserve.rs`, feature `complex`; `zs` is its list form) integrates the system of
`zerilli_zeros.py` in the WKB-scaled variables y = (Z, f Z') exp(Psi), dy1/dr = (y2 + k y1)/f, dy2/dr = ((s^2 + V) y1 + k y2)/f, k = sqrt(s^2 + V)
(principal branch), from the box's R_z (a float the driver computes with `zerilli_zeros.py`'s rule and passes) with y(R_z) = (k^(-1/2), -k^(1/2)),
inward to r_m. It returns y1(r_m), the function the counter counts, and q = y2/y1. It adds one module and two dispatch lines to `main.rs` and makes `zerilli_v` and `lam_l` of
`polar.rs` public; nothing else in the crate changes, and the library crates are not touched. M_ext is the crate's own star at r_m (from `pc`
and `zc` of #274's `stars.json`, the crate's shooting), so it agrees with the scipy path's only as far as the two stars do (5e-13 at the §5 box).

**Stiffness.** The other solution decays inward as exp(2 Psi), so the system is stiff, and scipy used Radau (order 5, implicit). The crate is
explicit: a Taylor series of order 30 in r about each step's start, whose coefficients come from the series of 1/f, V and k = sqrt(s^2 + V)
(`ser.rs`) and a convolution recurrence for y; the step h is the largest with |y_k| h^k <= tol |y_0| for k = 29 and 30 in each component
(tol 2.2e-14 on the f64 lane) and h <= x0/2, as `polar::zerilli_q`. A rounding error seeded in the decaying mode is multiplied by the truncated
series of exp(-2 k h), which stays below 1 only for 2 k h below about 14 at order 30; the coefficient rule enforces that bound, so the step is
about 7/k and the step count grows as the integral of k/f. The method is therefore stable by step restriction, not by implicit
damping, and it costs steps in place of Radau's linear solves. Predicted cost: steps about 2 Psi / 14 with Psi = int k/f dr, 40 to 60 microseconds
per step on the f64 lane. In development: 17 to 64227 steps per point and 0.1 ms to 0.7 s per point (largest R_z, n1_l6: 85 points in 34 s), 136 s
for the 30 boxes. 

**What is shared and what is not.** Shared with the stored path: the system, the start, R_z, the potential's formula (transcribed again, in Rust),
the box definitions, and the counter (a copy of winding2's, as in #274). Not shared: the integrator (Taylor series, explicit, order 30, f64 against
Radau at rtol 1e-11), the arithmetic, and M_ext (the crate's star). A mistake in the system itself, or in the WKB start, would be in both; the
flat run is the planted check for it (the potential's M terms are checked by the stored values only).

**Planted truth, before the real boxes.**

| id | case | pass rule (written before) | control |
|---|---|---|---|
| F1 | `flat=1`: M = 0 on all 30 boxes (the box's own R_z, region, plant). Z = r k_l(s r) exactly | count 0 within 0.05; the plant returned within 0.05 of the stored expectation; every step under 0.45 rad; q = y2/y1 at three contour points (10, 50 and 90 percent of the perimeter) equal to 1/r_m + s k_l'(s r_m)/k_l(s r_m) (scipy `spherical_kn`, complex argument) to 1e-8 relative (FLATQ); REAL | `flat_zlshift` (l + 1 in the potential): FLATQ must fail on every box. `flat_reverse` (contour reversed): COUNT must fail on every box |
| F2 | the stored `z_flat` cache (the §5 box, 67 points) against the crate's flat y1 | modulus within 1e-6 at every point | covered by F1's controls |
| P1 | the box's own plant: Z (s - s0)(s - conj s0) (symmetric boxes) or Z (s - s0) (upper boxes) | the count rises by 2 or 1 within 0.05, as stored | `misplant`, `reverse`, `wrongdouble`, `onesided` below |

The flat q is exact only up to the start error of the WKB data at R_z; in a box close to the axis (Re s = 0.02, Im s about 1.8) the unwanted mode is
damped by only exp(-2 Re k (R_z - r_m)), about e^-4, and the error reaches 5e-9 (t2_z1, development). The stored path starts the same way, so it does
not enter the comparison with the stored values; the bar stays at 1e-8.

**Checks of each box (every one can fail).**

| id | check | pass rule |
|---|---|---|
| INPUT | the inputs of the crate run equal the stored run's | R_z within 0.051 and r_m within 0.0051 of the log's; the crate's M_ext within 5.1e-7 of the log's Mext (6 decimals) |
| STORED | the counter on the stored cache alone | winding within 0.05 of the log's, the planted check passes, no point asked that the cache lacks; max steps, min abs Z and the planted max step equal the log's as printed; the cache holds at least the log's count of points |
| REAL | symmetric box: y1 at (x0, 0) and (x1, 0) | real (imaginary part exactly 0) and of one sign, as `zerilli_zeros.py`'s count check |
| VALUE | acceptance 1, modulus | the crate's y1 against the stored one at every stored point (not only the asked ones): |y_crate/y_stored - 1| <= 1e-6 |
| COUNT | acceptance 2 | the counter with the crate (guard all, as stored): winding within 0.05 of the stored one; planted difference within 0.05 of the stored expectation; every phase step under 0.45 rad |
| MARGIN | acceptance 1, phase against the counter's margin | the smallest distance of any compared quantity from its threshold (0.4, 0.4 and 0.1 rad), without and with the plant, is at least 10 E, E = max(1e-9 rad, the largest arg(crate/stored) over the stored points) |

MARGIN is #274's rule with its floor changed. #274's floor 3.1e-6 rad was the stored D caches' measured phase error at l = 6. No such
measurement exists for Z, and the stored Z caches come from Radau at rtol 1e-11, so the floor is set at 1e-9 rad, 25 times the largest
disagreement of the development runs (4.3e-11 rad), and E is the measured disagreement when that is larger. The margin of the count
is a property of the stored values (the counter on them), so the rule says: an evaluator whose phase error is a tenth of the margin or less
cannot have moved a threshold-compared quantity across it. Recorded, not checked: points asked against stored, min abs Z, the walls, the steps.

**Controls (each run alone on all 30 boxes, exit 1; effects as computed in the development runs on the 30 boxes).** The evaluator controls
run the mutated crate at eight stored points per box and must fail VALUE or MARGIN; the counter's own controls must fail COUNT and STORED.
A control that does not fire where it is declared to is reported as a discrepancy and exits 1; the declared non-fires below are listed
in the output and do not.

| control | what it does | target | declared effect over the 30 boxes (smallest ... largest) | declared not to fire |
|---|---|---|---|---|
| `reverse` | contour reversed | COUNT, STORED | planted difference off the expectation by 2 to 4 | none |
| `wrongdouble` | the symmetric doubling flipped | COUNT, STORED | off by 1 | none |
| `misplant` | the plant moved outside the box | COUNT, STORED | off by 1 to 2 | none |
| `onesided` | the plant's conjugate factor dropped | COUNT, STORED | off by 0.0254 to 0.2805 (tolerance 0.05); identity in the 9 upper boxes | `s2_l2` (+1.9746 of 2: the box is 0.02 wide in Re s; #274 saw the same) |
| `zlshift` | l + 1 in the potential | VALUE, MARGIN | modulus 7.2e-5 to 0.22 (bar 1e-6) | none |
| `zksign` | k -> -k in the system | VALUE, MARGIN | modulus 1.3e7 to 1.6e294 | none |
| `znonorm` | y = (1, -k) at a start radius that depends on s (the stored `--mutate=nonorm`) | VALUE, MARGIN | modulus 0.36 to 2.2, phase 0.75 to 0.79 rad | none |
| `zrz_near` | the start at r_m + 1 in place of R_z | VALUE, MARGIN | modulus 2.2e-7 to 0.14 | `h2_l2` (|s| >= 6: the WKB start is already accurate at r_m + 1, 2.2e-7) |
| `zstart_sign` | y2 = +k^(1/2) at the start | VALUE, MARGIN | modulus 1 (the other solution) | none |
| `mext0` | M_ext = 0 in the integration | VALUE, MARGIN | modulus 1.7e-7 to 7.6e-4 | `h1_l2`, `h2_l2`, `s3_l2` (9.9e-7, 1.7e-7, 1.0e-6: y1 at large Im s hardly depends on M) |
| `star_eps` | the star shot with eps flipped | VALUE, MARGIN | modulus 1.8e-5 to 0.11; the crate stops on one box, counted as fired | none |
| `rz_scale` | R_z computed with R_z - r_m scaled by 1.01 | INPUT | R_z off the log's by 0.7 to 16000 (tolerance 0.051) | none |
| `flat_zlshift`, `flat_reverse` | F1's controls | FLATQ; COUNT | q off by 1.4e-4 to 0.95; plant off by 2 to 4 | none |

The first development control set had `zrz_shift` (R_z + 1). It did not fire on any of five boxes (6e-13): y1(r_m) does not depend on R_z beyond
the start's error, as the docstring of `zerilli_zeros.py --axis` says. It is replaced by `zrz_near` and `zstart_sign` and is not run.

**Order, time and the two kinds of "not run".** The boxes run in the order of the table (the pilot n1_l6 first: the largest R_z, 1.6e6, and the
slowest point in development), one crate process per box, nice 10, at most 2 processes at a time (one for the records and the flat runs, one for the controls),
results written per box and kept on a rerun. A box has 1200 s of wall time (the evaluations of the counter, the stored points, the real axis and
the eight control points); a box over it is **not run: time** and the boxes after it still run. A box where the crate stops (a panic, a series that
does not converge, a process that ends) or whose inputs the crate cannot take is **not run: cannot evaluate**, with the exception text. The two
lists stay apart in the output. The pilot has the same 1200 s stop; development took 34 s, so the pilot is expected to finish.

**Not done (scope).** The dd and qd lanes of `zserve` exist (the code is generic) and are not part of the acceptance; the axis form (`--axis`) is not
ported, so nothing here counts a box that crosses Re s = 0 (there is none in the 30). The `holo` and `column` checks of `zerilli_zeros.py` are not
repeated: VALUE against the stored values at every point stands in for them.

### What was added

- **`src/zserve.rs`** (feature `complex`; a module line and two dispatch lines in `main.rs`; `zerilli_v` and `lam_l` of `polar.rs` made `pub`, no other change to the crate, the library crates not touched):
  `zserve` (s on stdin, one JSON line out each) and `zs` (a list of s). Options: `l`, `rm`, `rz`, `pc`, `zc`, `omega`, `eps`, `lam`, `mu`, `flat=1`, `mext`, `order`, `tol`, `zfac`, `qric=1`, `lane`, `mutate=`
  (`zlshift`, `zksign`, `znonorm`, `zrz_near`, `zstart_sign`, `mext0`, `star_eps`). Each line has y1, y2, q = y2/y1, the step count and the wall.
- **`recount_i293.py`**, beside `recount_i274.py` and built from its pattern; it imports the counter `count_winding`, the `Server` client and the stored-value counter of `taylor_polar.py` (not edited). It reads the 30 boxes from
  `I126-rpi5/jobs.txt` of the raw clone, R_z by `zerilli_zeros.py`'s rule, and the crate's star (`pc`, `zc`, r_m) from `stars.json` of #274's folder.
- From `phase2/nonradial`, with the raw clone at `RAW` and the output folder at `OUT` (holding `stars.json`), after `cargo build --release --locked -j 2 --features complex --target-dir target/complex` in `taylor_polar/`:
  `python recount_i293.py --raw=RAW --out-dir=OUT --list`; the records `--raw=RAW --out-dir=OUT`; `--flat`; `--dd`; `--mutate=NAME[,NAME]`;
  and `python recount_i293.py --raw=RAW --out-dir=OUT --collect > i293_recount_output.txt`. `run_i293.sh` of the raw folder is the sequence of the runs of record.

### Results of the runs of record (f64 lane, `nice -n 10`, one process per lane, 8-core sprite; driver `recount_i293.py`, uncommitted tree on 923b8f4, raw `I293-negative-mass-sprite2`)

| acceptance | result |
|---|---|
| 1. Z against the scipy path at the stored points: modulus 1e-6, phase against the margin | **met** in 30 of 30 boxes (VALUE and MARGIN). Over the 2675 stored points: modulus at most 4.25e-11 (s3_l3), phase at most 4.34e-11 rad (s3_l2). E is the floor 1e-9 rad in every box (the measured disagreement is below it); the least margin / 10 E is 7.2e4 (p085_l2) |
| 2. each box's count and planted pair equal the stored ones, margins printed, a control per box | **met**. 30 of 30: winding 0 (largest |N| 1.4e-16), planted +2 (21 boxes) and +1 (9), max steps equal to the stored ones to two decimals, min abs Z equal; margins in the output (thinnest 7.18e-4 rad p085_l2, then 1.11e-3 s3_l2 and s3_l3, 2.34e-3 s1_l3; without the plant 1.67e-2 or more); the 16 controls ran on all 30 boxes (below) |
| 3. a box the crate cannot evaluate is reported as not run, with the reason | **no such box**: 0 not run (cannot evaluate), 0 not run (time). The paths exist (the driver's `NOT RUN: cannot evaluate: <exception>` and `NOT RUN: time` after 1200 s of box time; the collector prints the two lists apart) and the collector exits 1 on a missing record (`run_06_collect_missing`: one record and one control file removed, exit 1, "not run (time): s2_l2") |

Planted truth (F1, F2, P1; before the records): flat space on all 30 boxes counts 0 with the plant returned (planted +2 or +1 as stored), and q at three contour points
equals 1/r_m + s k_l'(s r_m)/k_l(s r_m) to at most 5.4e-9 (t2_z1; bar 1e-8; all other boxes at most 5.9e-10, most at 1e-15); the stored `z_flat` cache (the §5 box,
71 points) against the crate's flat y1: modulus 5.1e-13, phase 1.3e-12 rad. REAL held in all 21 symmetric boxes.

**Cost** (f64 lane, one process, one point at a time; the stored path is Radau):

| | pilot n1_l6 (R_z 1.6e6, 85 points) | s2_l2 (R_z 8074, 119) | s1_l6 (R_z 5407, 101) | p7603_l2 (R_z 874, 71) | all 30 boxes (2675 points) |
|---|---|---|---|---|---|
| crate wall | 34.4 s | 1.45 s | 0.99 s | 0.20 s | 135.7 s (the flat runs 137.9 s) |
| median / max per point | 0.38 s / 0.68 s | 4.2 ms / 35 ms | 5 ms / 34 ms | 2.9 ms / 4.8 ms | |
| steps per point | 45 to 64227 | 21 to 3228 | 32 to 2149 | 17 to 436 | up to 64227 |

The design predicted 40 to 60 microseconds per step; the median over the 1786 evaluations of 100 steps or more is 9.9 microseconds (9.0 to 24.6). The pilot ran in 34 s against the
1200 s stop, so no box was cut by time. The dd lane at eight stored points per box (`--dd`, 284 s in all) agrees with the f64 lane to 3.8e-12 in modulus (n1_l6, the 62879-step box)
and 2.8e-12 rad, and to 1e-13 or better in 24 boxes; the stored values are 1.7e-11 in modulus and 1.0e-11 rad from dd at the worst (s3_l3). The f64 lane is closer to dd than the stored
values in 28 of 30 boxes (not in n1_l4 and n1_l6, the two with 47163 and 62879 steps, where the rounding of 5e4 steps in f64 exceeds the stored error). So the
disagreement the VALUE check sees is mostly the stored Radau path's, and the floor 1e-9 rad of MARGIN is two orders above both.

### The controls (each run alone on all 30 boxes; effects equal the development effects declared in the design)

| control | target | fired | effect over the 30 boxes |
|---|---|---|---|
| `reverse`, `wrongdouble`, `misplant` | COUNT, STORED | 30 of 30 | planted difference off by 2 to 4, 1, 1 to 2 (tolerance 0.05) |
| `onesided` | COUNT, STORED | 20 of 21 symmetric (identity in 9 upper boxes) | off by 0.0254 to 0.2805; **declared not to fire on s2_l2**: +1.9746 of 2, the box is 0.02 wide in Re s |
| `zlshift`, `zksign`, `znonorm`, `zstart_sign`, `star_eps` | VALUE or MARGIN | 30 of 30 | modulus 7.2e-5 to 0.22; 1.3e7 or more; 0.36 to 2.2; 1; 1.8e-5 to 0.11 (`star_eps` stops the crate on one box, counted as fired) |
| `zrz_near` | VALUE or MARGIN | 29 of 30 | 2.2e-7 to 0.14; **declared not to fire on h2_l2** (2.2e-7 < 1e-6) |
| `mext0` | VALUE or MARGIN | 27 of 30 | 1.7e-7 to 7.6e-4; **declared not to fire on h1_l2, h2_l2, s3_l2** (9.9e-7, 1.7e-7, 1.0e-6) |
| `rz_scale`, `mext_shift` | INPUT | 30 of 30 | R_z off by 0.7 to 16000 (tolerance 0.051); M_ext off by 9.8e-5 to 2.1e-4 (tolerance 5.1e-7) |
| `real_flip` | REAL | 21 of 21 symmetric | the sign of y1 at x1 flipped |
| `flat_zlshift`, `flat_reverse` | FLATQ, COUNT | 30 of 30 | q off by 1.4e-4 to 0.95 (bar 1e-8); plant off by 2 to 4 |

### Found

1. **`mext0` does not fire on three upper boxes, and the VALUE check cannot see a wrong M_ext there.** At large Im s the function y1 hardly depends on M_ext: removing it moves y1 by
   1.7e-7 to 1.0e-6 in h1_l2, h2_l2 and s3_l2 (declared in the design from development). The stored values cannot detect a mass error below a few percent in those boxes, and the
   count does not depend on it at that level either. The M terms of the potential are checked in the other 27 boxes (the effect there is 1e-6 to 8e-4) and nowhere by an exact answer:
   the flat run has M = 0.
2. **The flat q error is 5.4e-9 at t2_z1** (3.0e-10 at t2_z2, 5.9e-10 at s3_l2 and s3_l3), against a bar of 1e-8 and about 1e-15 elsewhere. The contour reaches Re s = 0.02 at Im s = 1.84, where the unwanted
   mode is damped by exp(-2 Re k (R_z - r_m)), about e^-4 over the 100 units of R_z - r_m, so the WKB start's error survives to r_m. The stored path starts the same way: the comparison with it does not see this, and y1
   is holomorphic in s for a fixed R_z whatever the start error. The pass is by a factor 1.9.
3. **`zrz_shift` of the first development set was wrong** and is replaced (design): y1(r_m) does not depend on R_z beyond the start's error, so R_z + 1 changes it by 1e-12. `zrz_near` and `zstart_sign` stand in.
4. **The log's Mext is printed to six decimals**, so INPUT's M test (5.1e-7) is thin: the largest crate-against-log difference is 4.97e-7 (the rounding of the log). The crate's M_ext agrees with the scipy
   path's star (`stars.json` of #274) to 5.4e-13 absolute at the §5 star.
5. **The stored caches hold more points than their logs count** (85 points for n1_l6 against 73 evaluations in its log, 71 against 67 for p7603_l3): the guard-all rerun and the plant added points after the
   RESULT line. The counter asks all of them, and VALUE and MARGIN use all of them.
6. **Added after the runs of record**, without touching the counting path: the controls `mext_shift` and `real_flip` (INPUT's M test and REAL had no control), the mode `--dd`, and the collector's rows for them. The collector with a record
   removed exits 1 (`run_06_collect_missing.log`). `run_box`, `run_flat` and the other controls are the code of the runs of record.
7. **The evaluator shares with the stored path** the system, the start, R_z, the formula of V (transcribed again in Rust) and the box definitions; the counter is a copy of winding2's. It does not share the integrator, the
   arithmetic or the star (the crate's own shooting). A mistake in the system or the start would be in both; the flat run catches it only at M = 0.
8. The stored runs have each box's `holo` and `column` checks; they are not repeated (VALUE at every stored point stands in). The dd and qd lanes of `zserve` are run only at eight points per box (dd).

### Not run

Nothing of the 30 boxes (0 not run: time, 0 not run: cannot evaluate). Not done: boxes that cross Re s = 0 (`--axis`; none of the 30 does), the qd lane, the f64 lane on another machine or architecture
(x86_64 only; #274's records were on aarch64), and a count of any box not in #126's list.

### Recommended tasks

1. **A planted case with M != 0.** What: the Zerilli function's zeros at Re s < 0 (the quasinormal frequencies of Schwarzschild, l = 2: s = -0.0890 -/+ 0.3737 i in units of 1/M, known from the literature (not read here, unverified))
   by the `--axis` form (the Jost start of `zerilli_zeros.py`) ported to `zserve`. Why: the only exact answer here is at M = 0; the M terms of V rest on the stored values and on the 27 boxes where M matters. Accept: the crate's zero
   within 1e-6 of a root-finder on the stored scipy path, and the literature value read from a source and recorded in `notes/literature.md` first. Depends: this issue.
2. **Pair the two counts.** What: for each box in both lists (#274's 35 D boxes and these 30 Z boxes), print the winding of D and the Z count side by side from the two crate records. Why: #121's reasoning is that D's poles are Z's zeros; the two
   crate evaluations now exist for the same boxes. Accept: the difference is the stored one in every box. Depends: none.

### Coordinator's review (#293)

Read: the saved design (raw `DESIGN.md`, 12:56:19 UTC; the first run of record at 12:56:29), the report and the diff. The
files are those the brief names; the crate change is `zserve.rs`, two dispatch lines in `main.rs` and two `pub` in `polar.rs`,
and the default build does not include it.

Rerun on the Mac (aarch64; `cargo build --release --locked --features complex --target-dir target/complex`), into raw
`I293-negative-mass-sprite2/mac_review` (`run_review.sh`, with `stars.json` copied from `I274-mac` and checked equal):

- the record: 30 of 30 boxes OK, exit 0, 77 s. Every count, plant, phase step, margin and point list equals the sprite's. The one
  difference is the sign of a zero winding in 13 boxes (−0.0000 against +0.0000), roundoff in a sum that is zero.
- `--flat`: 30 of 30 OK, exit 0.
- `--mutate=zksign`: exit 1, fired on 30 of 30, as on the sprite.

Remarks.
- The mass terms of the potential are checked only against the stored path (`mext0` cannot fire where y1 hardly depends on M,
  and the flat plant has M = 0). The report's follow-up 1, a planted case with M ≠ 0, is the missing piece.
- The evaluator shares the system, the start, R_z, the potential's formula and the counter's copy with the stored path. It does
  not share the integrator, the arithmetic or the star.
- Two controls (`mext_shift`, `real_flip`) and the `--dd` mode were added to the driver after the runs of record; the counting
  path did not change (`tree.txt`, `tree_final.txt`).

Status: the 30 Z counts of #121, #124 and #126 confirmed by a second evaluator (*numerical evidence*).


## Thin-wall stars (#355)

Status: the design below was written before any run of record (saved as `DESIGN.md` of the raw folder `negative-mass-raw/I355-dh170` at the same time).
The amendments and the results follow it. The results are *numerical evidence*; nothing here is *proved* or *certified*. One declared check failed
(REACH on alpha_0 = 1.30, amendment 1). No sentence here claims novelty.

### Design (written before any run of record; saved as `DESIGN.md` of the raw folder at the same time)

Machine: dh170-fedora (Intel Core i7-7700, 8 cores, Linux 7.2.11; shared with other projects). Base 3a6fc452; the crate change is commit f8e6e8b8.
**Toolchain, pinned:** rustc 1.100.0 (0ef1bc386 2026-11-09) and cargo 1.100.0 (3acc79c0c 2026-11-05) from Fedora; every build is
`cargo build --release --locked -j 2` against the `Cargo.lock` of the base, which this change does not touch (multishoot 5.0.0 and 10.2.2,
multidouble 6.1.0 and 10.5.1). **Python:** `~/Source/negative-mass-venv314/bin/python` = Python 3.14.10, scipy 1.18.1, numpy 2.5.4.

**What the pilot found (development runs, `I355-dh170/dev/`, alpha_0 = 1.30 unless said).**

1. *The window.* A thin-wall star lies above phi_b, the larger root of the central slope c(P) = 1 - lam P + mu P^2 - w^2 Z_c (P = phi_c^2), at
   x = phi_c - phi_b = 1.7e-7 to 3.4e-7. It is the separatrix between a shot that falls (u goes negative, oscillates and turns up) and one that
   rises (u > 0 throughout, phi grows to 0.6, 1.0, ...). The old class rule (u > 0 at r > 0.05 is undershoot) calls both sides undershoot, so the
   scan of `bracket_pc` (phi_c from 0.008 to 0.03 in 220 steps of 1e-4) sees no change, and the step is 300 to 600 times the window:

   | alpha_0 | phi_b | phi_c of #6's BVP star | x = phi_c - phi_b | relative dP | c(phi_c) |
   |---|---|---|---|---|---|
   | 1.10 | 0.0190162966 | 0.0190166365 | 3.400e-07 | 3.576e-05 | 7.189e-05 |
   | 1.15 | 0.0189273743 | 0.0189276352 | 2.608e-07 | 2.756e-05 | 5.344e-05 |
   | 1.20 | 0.0188734698 | 0.0188736866 | 2.168e-07 | 2.297e-05 | 4.356e-05 |
   | 1.25 | 0.0188353021 | 0.0188354896 | 1.875e-07 | 1.991e-05 | 3.715e-05 |
   | 1.30 | 0.0188059336 | 0.0188060996 | 1.660e-07 | 1.766e-05 | 3.255e-05 |

   (phi_c from `I6-mac/stars/follow.jsonl`, the rows with `"target": true`; Z_c = 1/alpha_0^2; `dev/window.log`, `dev/class2_a130.log`.)
2. *Precision.* The shooting problem is unstable: an error grows as e^(kappa r) with kappa about 1.4 inside and e^(2k (r - r_s)), 2k about 1.8, outside the
   wall. In double-double (eps 1.2e-32) the shot of the 1.30 star leaves the decaying solution at r = 48.7, before r_m + 1 = 52.69 and before the
   normalizing radius 67.65: `starsteps`, `starcheck` and `d` stop with "more than 200000 Taylor steps by r = 4.87e1 (the shot has left the decaying
   solution)". So the star of a thin-wall model is solved and built in quad-double (eps 1.5e-64) and rounded to double-double steps for the table,
   the plane and D. Changing the bracket alone cannot give a usable star.
3. *Other bounds.* The quad-double secant's F2 reaches a floor of about 1e-37, so 50 eps_QD is out of reach; the lane stops at 50 eps_DD = 6.16e-31
   (6 to 7 secant steps). The star's Taylor tolerance is 1e-45 in the quad-double lane (1e-50 changes phi_0 at r = 52 by 2e-17 relative, M and alpha by 1e-29).
   Planted truth for the lane: on the weak-field star (omega = 0.7603, where the double-double lane is valid) the quad-double lane gives
   P_c = 3.86682473052039692307928581646120e-04 against double-double's ...646122e-04, Z_c = 9.8111972688634189570471151947896e-01 against ...478970e-01,
   as 10^-30 relative differences (251 s against 11 s; `dev/`, `p1_weak_qd.out`).

**The change** (commit f8e6e8b8; `star.rs`, `main.rs`).

| Part | Change |
|---|---|
| `bracket_pc` | The default path is the base's, line for line: the guess search g(1 +- w), w = 1e-4 doubling to 0.5, then the 220-step scan, then (new) `anchored_bracket`, then the base's panic. A star that the guess and the scan serve never reaches the new code. After the first fallback `late` stays true within one `solve_central`, so the later secant steps go straight to the ladder. |
| `anchored_bracket` | No guess is needed: it is anchored on P_b, the larger root of c(P) = 0 at the trial Z_c (closed form). Probes P_b (1 + d), d = 1e-12, 2e-12, 4e-12, ... up to 0.5 (26 shots when the window is 1.8e-5 wide: d reaches 3.4e-5 at the 26th probe), with the **late class rule**: u > 0 counts as undershoot only after u has been negative, and P growing past 4 P_c while u has not been negative counts as overshoot. The first overshoot closes the bracket, its lower end the last undershoot probe before it. |
| `shoot` | The class rule has the flag `late`; `late = false` is the base's text (`x0 > 0.05 && u > 0` and `u < -50`). |
| errors | `anchored_bracket` returns nothing when c has no real root, when no undershoot probe comes before the first overshoot (the window is below P_b (1 + 1e-12)), or when 0.5 is passed without an overshoot. `bracket_pc` then panics "no bracket of the central amplitude for zc = ..." as before, so a missed window is an error (exit 101). The shot's own panic (200000 steps) stays. |
| `starlane=qd` | `star`, `starsteps`, `starcheck`, `jtable`, `jtablehash` and `d` take `starlane=dd` (default) or `qd`. `qd`: `star` solves and prints 64 digits with `startol=1e-45` and the secant stop `ftol` (default 50 eps_DD), the others build the star from 64-digit `pc=` `zc=` in quad-double and round each step's coefficients to double-double (`Star::to_dd`). `ftol=` is a new argument; its default for `dd` is the base's 50 eps. |
| `pcguess=` | **Not added.** The ladder is anchored on the closed-form P_b, so a thin-wall star needs no amplitude guess, and a wrong guess cannot hide a window. The arguments the runner supplies are below. |

**How the five stars get their arguments.** From #6's scipy stars, `I6-mac/stars/follow.jsonl` (the rows with `"target": true`, in the order
alpha_0 = 1.10, 1.15, 1.20, 1.25, 1.30; the BVP star of #10 at tolerance 1e-8, snapshots `I6-mac/stars/snap/star_a1.{1000,...,3000}.npz`), as `crate_star` of the pilot
`I6-mac/pilot/compact_polar_v1.py` passed them: `omega` = the row's `w`, `zguess` = 1/alpha_0^2, `rnorm` = r_s + 25/k and `rclass` = r_s + 40/k with k = sqrt(1 - omega^2) and r_s the row's `rs`
(the defaults 32, 60 and 0.98 are those of the weak-field star), `eps=-1 lam=10240 mu=21845333.333333332`.

| alpha_0 | omega | zguess | rnorm | rclass | BVP phi_c | BVP M |
|---|---|---|---|---|---|---|
| 1.10 | 0.43125267717778815 | 0.8264462809917354 | 50.23033886100045 | 66.85578928937866 | 0.019016636544975516 | -0.9503982753067494 |
| 1.15 | 0.4228383219690106 | 0.7561436672967865 | 55.19501414925024 | 71.74755767255883 | 0.01892763518283 | -1.9321614861877305 |
| 1.20 | 0.422998999631687 | 0.6944444444444444 | 59.66318497418941 | 76.21709836310188 | 0.01887368658437337 | -3.1925472726169937 |
| 1.25 | 0.4269071267868463 | 0.64 | 63.771557498494616 | 80.35905619103708 | 0.018835489563460088 | -4.717834972055361 |
| 1.30 | 0.4328271212979357 | 0.5917159763313609 | 67.65203419733598 | 84.29139483402705 | 0.018806099642715807 | -6.501539990528183 |

**The check of the guess.** Nothing about the star is taken from the BVP except these arguments. The star is accepted only by the STAR bars below,
which compare it with the BVP star, so a bracket on the wrong separatrix or a wrong root gives a star that fails them.

**Checks. Each has a control that must fire, and a pass rule written here (declared before any run of record; none is changed afterwards).**

| id | check | pass rule | control (must fail) |
|---|---|---|---|
| B0 | The base 3a6fc452 rebuilt (`--locked`, default and `lib_plane`) reproduces the stored outputs, all with default arguments: (a) `star` pc and zc against the head of `I196-mac/crate_star_steps.jsonl`; (b) `starsteps rend=62` (163 steps), every x0, x1 and 20-digit coefficient string against that file; (c) `s3_steps.py` of #288 on the base binary, the six `--out` files `cmp` with `I288-negative-mass-sprite2/s3_steps_out_final`; (d) `jtablehash` of the six cases against the table hashes of `I288-negative-mass-sprite2/C1b_hash_bh_default_bh_libtable_new.log`; (e) the 22 default checks of `taylor_polar.py`, the check lines token by token against `I288-negative-mass-sprite2/c2/G1.log G2.log G3.log` | (a) to (d): equal. (e): equal in every token that is not a time; S2 and V4 may differ as #288 found (their values depend on the checks before them and on the platform) and are then listed. If anything else differs: stop; nothing after B0 is trusted until the cause is known | `mutate=start_term` on the base-equivalent new binary changes pc (dev: the 17th digit), so (a) and (b) fail; `s3_steps.py --mutate=lib_last4` exits 1 |
| BI | The new binary against the base, the same commands, outputs equal after the time fields (`seconds`, `t_*`, `wall`) are blanked: `star` at default, `zguess=0.95` and `zguess=1.0` (the guess path of `f2` runs in every secant step after the first; dev: exit 0, equal on base and new, 6 secant steps each); `starsteps rend=62`; `starcheck`; `jtablehash` of the six cases; `d lane=dd l=2 gammas=1,10,100` and `d lane=f64 l=6 gammas=1,100` on the default star; and R1 (which also runs `d` at l = 2 and 6 in f64, dd and qd, `planted` and `star`) of the 22 checks with `target/bins` holding the base builds as old and the new builds as new (65 + 65 records, every field but the times) | all equal; every command exits 0 on both; 22 passed, 0 failed (TS needs a scipy timing file and is not run, as in #288) | `mutate=start_term` on the new binary: the `star` output differs (dev: the 17th digit); R1's own control `r1_ulp` |
| BRK | The five stars: `star starlane=qd` with the arguments of the table; each exits 0 | `secant_iters` < 30 and the star is accepted by STAR | `mutate=anchor_step` (below) on every star |
| STAR | alpha_c = Z_c^(-1/2), phi_c = sqrt(P_c) and M_ext (of `d`'s `setup` record, from the star's tail) of each star against alpha_0, the BVP phi_c and the BVP M of the table | each within 1e-7 relative (the BVP's own tolerance is 1e-8; dev, alpha_0 = 1.30: 1.3e-9 in alpha_c, 4.3e-11 in phi_c, 1.3e-9 in M; alpha_0 = 1.10: 1.2e-9 and 5e-11 in alpha_c and phi_c) | `mutate=zc1`: alpha_c = 1 in the printed record, |alpha_c/alpha_0 - 1| = 0.0909, 0.1304, 0.1667, 0.2000, 0.2308 |
| REACH | The quad-double star reaches r = 62 (`starsteps starlane=qd rend=62` exits 0 with `r_end` >= 62, 406 steps at alpha_0 = 1.30); the double-double lane does not: `starlane=dd` with the star's pc and zc rounded to double-double stops with the 200000-step panic before r_m + 1 | the first exits 0 on all five; the second reports each star's departure radius, and it must stop on alpha_0 = 1.30 (departure 48.7 < 52.69) | the double-double lane on alpha_0 = 1.30 (the unmodified lane is the control) |
| MISS | A missed window is an error: `anchor_step` (probes at phi_c = phi_b + 1e-4 k, the old step) and `anchor_root` (the smaller root P_a, where no window exists) and `late_off` (the old class rule in the ladder) each give exit 101 and the panic "no bracket of the central amplitude" on each of the five stars, and print no star | exit 101 on all five stars for each of the three, stderr names the bracket | these three are the controls of BRK; their unmutated runs exit 0 |
| X | Evaluator only: D(gamma) at gamma = 1, 10, 100, l = 2, of scipy's `DriftProblem` (`taylor_drift.py`, plant `crate`, rtol 1e-10, phi_cut 1e-9) on the crate's own star (`starsteps` lines as `CrateStar`, R = 62, its M_ext) against the crate `d lane=dd l=2 starlane=qd rm=<r_m> gammas=1,10,100` on the same star and the same r_m (scipy's rule, `PolarProblem(...).rm` on the T10 star). eta = \|D(extra_chunks=1)/D(extra_chunks=0) - 1\| and tau = \|D(rtol 1e-12)/D(rtol 1e-10) - 1\|, scipy's own scatter, measured at each of the three gamma (#196's floor) | **AGREE** when \|gap\| = \|D_scipy/D_crate - 1\| <= 1e-8. **FLOOR** when \|gap\| <= 3 max(eta, tau). A star-gamma passes if either holds; the record says which. A gap above both is reported as a discrepancy and nothing is loosened | `d mutate=mext0` (M_ext = 0 in the exterior) against the same scipy value: gap far above both (dev, alpha_0 = 1.30, gamma = 1: scipy with M_ext = 0 changes D by +3.19 of its value, the crate's mutation by +3.04) |
| Y | End to end, the issue's comparison: the crate's D on its star against scipy's `PolarProblem` on the BVP star at tolerance 1e-10 (T10, rtol 1e-10, phi_cut 1e-9, #6's settings) at its own r_m, the same gammas | \|gap\| <= 1e-8 (the acceptance of task 6 of `compact_polar.md`), or a **named difference**: Y's gap is the sum of the evaluator gap (X) and the star gap (scipy on the crate's star against scipy on the T10 star), each reported, so a gap above 1e-8 is attributed to one of them | the same `mext0` run |
| WEAK | The weak-field star (omega = 0.7603, the crate's defaults) through the same X and Y code at gamma = 1, 10, 100, l = 2 | the same pass rules | `mext0` |
| STORED | For alpha_0 = 1.10, 1.20, 1.30 the stored scipy D of `I6-mac/data/dcmp_a1.{10,20,30}.json` (T8 and T10, gamma = 1, 10, 100) against Y's scipy value | equal to 1e-8 relative (the same code and settings on another machine; the stored T8 and T10 values differ by 1.5e-10 to 5e-9) | none (a reproduction); a gap above 1e-8 is reported as a discrepancy |

**Mutations, with the expected effect computed before it is declared** (all in the crate's `mutate` hook; each run alone).

| mutation | what it does | expected effect | declared from |
|---|---|---|---|
| `anchor_step` | the ladder's probes are phi_c = phi_b + 1e-4 k | the first probe is a rise (x is 1.7e-7 to 3.4e-7 and the step is 300 to 600 times it), no undershoot before it, no bracket: exit 101 on all five stars | analytic; dev run, alpha_0 = 1.30: exit 101 after 20 s (`dev/mut_anchor_step.err`) |
| `anchor_root` | the ladder is anchored on the smaller root P_a | the probes (to P_a (1 + 0.5), phi up to 1.22 phi_a = 0.0131) lie below phi_b where no probe rises: no overshoot, exit 101 | analytic; dev run: exit 101 after 23 s |
| `late_off` | the ladder uses the old class rule | every probe is undershoot, the ladder ends at d = 0.5 with no bracket: exit 101 | analytic; dev run: exit 101 after 27 s |
| `zc1` | Z_c = 1 after the solve | alpha_c = 1, the STAR bar fails (values above) | analytic |
| `mext0` | the exterior of `d` takes M_ext = 0 | D moves by about +3 of its value at gamma = 1 (alpha_0 = 1.30 dev: -1.4706e-3 to -5.945e-3); X and Y fail | dev run |
| `start_term` | the series term of the central state is dropped | `star` at default changes pc at the 17th digit; BI and B0 fail; STAR does not see it (1e-16 against 1e-7) | dev run |

**Time.** One star solve at alpha_0 = 1.30: 527 s (1.10: 416 s) at one process; `starcheck` 0.4 s; the crate's D at three gamma 28 s (table 23 s); scipy's
D on the crate's star at gamma = 100: 112 s, `PolarProblem` about 50 s (#6: 1.4, 4.4 and 49 s at gamma = 1, 10, 100). Projection of the runs of record
at one process: five stars 45 min; five X (three gamma, eta and tau) about 1 h; five Y 10 min; the 22 checks of BI about 1.1 h (#288: 3800 s on a loaded
machine); B0 and the controls 1 h more. About 5 h of cpu, 3 h of wall at two processes, far below 24 h, so no reduced plan. The pilot is alpha_0 = 1.30
(the costliest, the narrowest window), timed. Processes: `nice -n 19`, `OMP_NUM_THREADS=1`, at most two (one while the 1-minute load average, other
projects included, is above 18), long runs under `systemd-run --user`, logs written line by line.

**Not done (scope).** gamma = 300 and l = 3 of task 6 and the J-table check of #192 on a compact star; stars other than #6's five; a second root of c
(a star of more nodes); a bracket for a star whose window is below P_b (1 + 1e-12).

### Amendments (2026-12-24; made after runs of record were seen, with the reason; no bar or declared bound is changed)

1. **REACH, second half, and item 2 of the pilot findings, are wrong as written.** They say the double-double lane's
   `starsteps`, `starcheck` and `d` stop with the 200000-step panic at r = 48.7 on alpha_0 = 1.30. The dev run that
   figure came from was the double-double *solve* (`star` without `starlane=qd`; `dev/dd_solve_a130.err`,
   `dd_solve_a130.sh`: its bisection panics at r = 48.41), not those commands. Given the quad-double star's pc and zc
   (64 digits parsed to double-double), `starsteps` exits 0 on alpha_0 = 1.10, 1.25 and 1.30 and stops (exit 101) on
   1.15 and 1.20 at r = 47.4 and 47.9; where it exits 0 its table is wrong from r = 39 (REACH2 below). The declared
   REACH row therefore fails on alpha_0 = 1.30 (`stars/verdict.md`, row a1.30 of REACH) and stays FAIL. The conclusion
   that the star must be solved in quad-double is kept, on the evidence of REACH3 and REACH2.
2. **REACH3 and REACH2 added** after the pilot (alpha_0 = 1.30, and 1.25 in the same call as the post of the pilot;
   1.10, 1.15 and 1.20 were unseen). Both bars are the STAR bar, 1e-7, set after the 1.30 and 1.25 gaps were seen.
   - REACH3: `star` in the double-double lane with the star's arguments. alpha_0 = 1.30 must stop with the 200000-step
     panic before r_m + 1; the others are reported.
   - REACH2: the double-double `starcheck` table (pc and zc of the quad-double star) against the quad-double table,
     phi_0 at r = 1, 2, ..., floor(r_m + 1), the radii where D uses the star. alpha_0 = 1.30 must have a first radius
     with gap > 1e-7 at or below r_m + 1, and the quad-double table at `startol=1e-45` must agree with `startol=1e-50`
     to 1e-7 on every star over the same radii (control: the double-double table). The grid was first r = 1 to 62. The
     double-double table stops before 62 on 1.15 and 1.20, so no comparison existed there, and the grid was cut to r_m +
     1 before those two were compared; 1.25 and 1.30 had been compared on 1 to 62 (largest gaps 1.74e10 and 8.09e9 at r
     = 62; first radius 39 on both), and `reach --rend 62` repeats that on 1.30, 1.25 and 1.10 (`reach_r62.*`).
3. **Y.** The verdict script first returned FAIL for any |gap_Y| > 1e-8, which is not the declared rule. After alpha_0 =
   1.25's gaps were seen (1.04e-8 and 1.33e-8 at gamma = 10 and 100), the script was changed to the declared one: a gap
   above 1e-8 is a named difference, attributed to the evaluator when |gap_X| > 1e-8 and to the star when the star gap >
   1e-8 (both when both). The bar is unchanged. A supporting run was added: scipy's D on the BVP star at tolerance 1e-12
   fails on all five stars ("The maximum number of mesh nodes is exceeded", `scipy_t12.log`), and at 1e-11 it builds on
   alpha_0 = 1.25 only (`scipy_t11.json`, the supporting table of `verdict.md`).
4. **BRK and the controls.** The rule `secant_iters` < 30 of BRK, the `mext0` control on the weak star and the Y part of
   the `mext0` control were declared and written into the verdict and control code at the end of the runs; MISS got its
   table in `verdict.md` then too (the runs were done before).
5. **The weak star has no REACH, REACH2 or REACH3.** Its pc and zc are double-double accurate; a quad-double build from
   them leaves the decaying solution (200000 steps, no end in 130 s; stopped by PID). `reach` and `ddsolve` refuse the
   weak star.

### Results (runs of record 2026-12-24 on dh170-fedora)

Raw: `negative-mass-raw/I355-dh170`, commit b5cdf6115. The tables are those of `stars/verdict.md` (`tests/thinwall.py
verdict`) and `stars/controls.log` (`tests/thinwall.py control`), copied by hand. Crate commit f8e6e8b8; scripts at
65a1aad1 (`tests/thinwall.py`, `tests/bitident.py`). Every result here has the status *numerical evidence*; nothing is
*proved* or *certified*.

**Answer.** The anchored ladder brings all five stars (alpha_0 = 1.10 to 1.30) in 6 to 7 secant steps each, 439 to 558 s
per star at one process, each within 2.6e-8 of #6's BVP star in M_ext and 3.9e-9 in alpha_c. The default path of the
base reproduces bit for bit. The crate's D agrees with scipy's on the crate's own star to 2.8e-9 or better at gamma = 1,
10, 100 (X, 15 of 15 compact star-gammas AGREE); against scipy on the T10 BVP star the gap is within 1e-8 at 16 of 18
rows and is a named difference, carried by the star, at alpha_0 = 1.25, gamma = 10 and 100 (1.04e-8, 1.33e-8). One
declared check failed: REACH on alpha_0 = 1.30 (amendment 1).

| acceptance | result |
|---|---|
| the five stars are built | yes: `stars/<spec>/star.json`, 6 to 7 secant steps, STAR passes on all five |
| D(gamma) at three gamma against scipy's `PolarProblem` at #196's floor | X: AGREE on all 15 compact star-gammas and 3 weak (gap <= 2.8e-9). Y: PASS on 16 of 18; NAMED: star on a1.25 gamma = 10, 100 |
| the weak-field star (omega = 0.7603) and every stored crate output reproduce bit for bit with default arguments | B0 (a) to (e) and BI: all equal (below) |
| a mutation that widens the step back to 1e-4 fails on a thin-wall star | `anchor_step`: exit 101 with the bracket panic and no star, on all five stars |
| every check has a control that fires | all fire (controls table) |
| REACH as declared | **FAIL** on alpha_0 = 1.30 (amendment 1); REACH2 and REACH3 pass |

**The five stars (STAR, BRK).** `star starlane=qd` with the arguments of the table above, one process at `nice -n 19`.

| alpha_0 | secant iters | seconds | alpha_c/alpha_0 - 1 | phi_c/phi_c(BVP) - 1 | M_ext/M(BVP) - 1 | quad-double steps to r = 62 |
|---|---|---|---|---|---|---|
| 1.10 | 6 | 439 | 1.21e-09 | 5.03e-11 | 8.31e-09 | 490 |
| 1.15 | 7 | 548 | 1.15e-09 | 8.94e-11 | 1.90e-08 | 468 |
| 1.20 | 7 | 557 | 3.66e-09 | 2.13e-10 | 2.62e-08 | 447 |
| 1.25 | 7 | 558 | 3.94e-09 | 1.16e-10 | 5.31e-09 | 426 |
| 1.30 | 7 | 558 | 1.26e-09 | 4.31e-11 | 1.33e-09 | 406 |

**MISS.** `star` with `mutate=anchor_step`, `anchor_root` and `late_off`: 15 of 15 runs exit 101 with "no bracket of the
central amplitude" and print no star (24 to 30 s each). Their unmutated runs are the stars above (exit 0).

**X and Y, D(gamma) at l = 2** (the crate's `d lane=dd starlane=qd` at the scipy r_m of each star; X is scipy's
`DriftProblem` on the crate's own star, Y is `PolarProblem` on T10, #6's BVP star at tolerance 1e-10; gap_X =
|D_scipy/D_crate - 1|, gap_Y likewise, star gap = |D_scipy(T10)/D_scipy(crate star) - 1|; eta = |D(extra_chunks = 1)/D -
1| and tau = |D(rtol 1e-12)/D(rtol 1e-10) - 1| are scipy's own scatter at that gamma).

| star | gamma | D crate | gap_X | eta | tau | gap_Y | star gap | Y |
|---|---|---|---|---|---|---|---|---|
| weak | 1 | -6.002202946080e-03 | 3.23e-13 | 9.2e-14 | 2.1e-13 | 4.13e-13 | 8.97e-14 | PASS |
| weak | 10 | -2.645573595870e-05 | 2.66e-12 | 5.0e-12 | 2.3e-12 | 6.81e-13 | 1.98e-12 | PASS |
| weak | 100 | -2.754126450538e-08 | 1.50e-11 | 2.4e-10 | 1.4e-10 | 4.57e-10 | 4.72e-10 | PASS |
| a1.10 | 1 | -3.317766002714e-03 | 2.93e-12 | 1.3e-13 | 9.0e-14 | 6.86e-10 | 6.83e-10 | PASS |
| a1.10 | 10 | -1.572108916247e-05 | 9.45e-12 | 3.7e-12 | 1.7e-12 | 2.31e-09 | 2.30e-09 | PASS |
| a1.10 | 100 | -1.629535142152e-08 | 8.72e-10 | 8.9e-10 | 2.1e-09 | 3.30e-09 | 2.43e-09 | PASS |
| a1.15 | 1 | -2.528598517427e-03 | 4.84e-14 | 2.6e-13 | 3.3e-13 | 8.03e-10 | 8.03e-10 | PASS |
| a1.15 | 10 | -1.271866251419e-05 | 4.37e-12 | 2.7e-11 | 5.8e-12 | 3.20e-09 | 3.19e-09 | PASS |
| a1.15 | 100 | -1.321223619688e-08 | 1.46e-09 | 1.1e-09 | 3.3e-10 | 3.08e-09 | 4.53e-09 | PASS |
| a1.20 | 1 | -2.048621449013e-03 | 5.06e-13 | 3.8e-13 | 1.1e-12 | 1.87e-09 | 1.87e-09 | PASS |
| a1.20 | 10 | -1.099640937501e-05 | 1.74e-11 | 3.5e-12 | 3.2e-11 | 9.35e-09 | 9.36e-09 | PASS |
| a1.20 | 100 | -1.145361178760e-08 | 2.81e-09 | 6.9e-09 | 2.3e-09 | 8.75e-09 | 1.16e-08 | PASS |
| a1.25 | 1 | -1.717646650240e-03 | 5.25e-13 | 6.5e-13 | 2.5e-13 | 1.41e-09 | 1.41e-09 | PASS |
| a1.25 | 10 | -9.874342837374e-06 | 2.27e-11 | 6.4e-11 | 1.5e-11 | 1.04e-08 | 1.04e-08 | NAMED: star |
| a1.25 | 100 | -1.031601039850e-08 | 1.77e-09 | 3.7e-09 | 8.2e-10 | 1.33e-08 | 1.15e-08 | NAMED: star |
| a1.30 | 1 | -1.470628543023e-03 | 1.32e-12 | 7.0e-13 | 1.4e-12 | 1.88e-10 | 1.86e-10 | PASS |
| a1.30 | 10 | -9.078623028185e-06 | 5.33e-11 | 5.8e-11 | 5.8e-11 | 3.14e-09 | 3.09e-09 | PASS |
| a1.30 | 100 | -9.516472405451e-09 | 1.68e-09 | 1.4e-09 | 3.4e-09 | 6.19e-09 | 7.87e-09 | PASS |

X passes by AGREE (gap_X <= 1e-8) on all 18 rows. On every compact row the star gap carries gap_Y; the evaluator gap is
58 to 1.7e4 times smaller than the star gap at gamma = 1 and 10, and 2.8 to 6.5 times smaller at gamma = 100. Supporting
run on alpha_0 = 1.25, the BVP star at tolerance 1e-11 (`scipy_t11.json`; 1e-12 does not build on any star):

| gamma | gap_Y at T10 | gap_Y at 1e-11 |
|---|---|---|
| 1 | 1.41e-09 | 1.42e-09 |
| 10 | 1.04e-08 | 1.04e-08 |
| 100 | 1.33e-08 | 1.04e-08 |

**STORED.** scipy's D on the T10 star of this run against `I6-mac/data/dcmp_a1.{10,20,30}.json` (D_T10): within 1e-8 on
all nine (gamma = 100: 6.6e-10, 2.3e-9, 2.0e-9 on alpha_0 = 1.10, 1.20, 1.30; at gamma = 1 and 10, at most 8.4e-13 and
3.1e-11).

**Bit identity (B0, BI).** Binaries: the base 3a6fc452 rebuilt `--locked` (default and `lib_plane`) and the new build,
hashes in `bins_sha256.txt`.

| check | result |
|---|---|
| B0 (a) `star` pc, zc against `I196-mac/crate_star_steps.jsonl` | equal, 32 digits |
| B0 (b) `starsteps rend=62`, 164 records | 0 differ |
| B0 (c) `s3_steps.py`, six `--out` files against `I288-negative-mass-sprite2/s3_steps_out_final` | `cmp` rc 0 on 6 of 6 |
| B0 (d) `jtablehash` of the six cases against `C1b_hash_bh_default_bh_libtable_new.log` | steps and hash equal on 6 of 6 |
| B0 (e) the 22 checks of `taylor_polar.py` (G1 14 checks 3247 s, G2 6 checks 261 s, G3 2 checks 1476 s) | 22 passed, 0 failed; tokens against #288: G1 57 of 1097 differ (39 times, S2 1, V4 17), G2 0 of 240, G3 8 of 109 (L1's times) |
| BI the 13 commands (`star` at three guesses, `starsteps`, `starcheck`, two `d`, six `jtablehash`), base against new | 13 of 13 equal after the time fields |
| BI `s3_steps.py` on the new binary | `cmp` rc 0 on 6 of 6 |
| BI the 22 checks on the new build (G1 3236 s, G2 281 s, G3 1449 s) | 22 passed, 0 failed; G1 against the base 37 tokens differ, all in the times of A2, A4, A5, A6 (the 0.2x s fields); R1, S2 and V4 0 differ; G3 only L1's times (8 tokens) |

S2 and V4 differ from #288's stored tokens on the base build as well (B0), so the change did not cause those
differences; their values were not examined further.

**REACH, REACH3, REACH2** (amendments 1 and 2). REACH3, the double-double `star` solve with the star's arguments:

| alpha_0 | exit | seconds | departure r | r_m + 1 |
|---|---|---|---|---|
| 1.10 | 101 | 44 | 46.17 | 34.30 |
| 1.15 | 101 | 39 | 46.69 | 39.59 |
| 1.20 | 101 | 39 | 47.06 | 44.30 |
| 1.25 | 101 | 38 | 47.70 | 48.63 |
| 1.30 | 101 | 37 | 48.41 | 52.69 |

All stop with the 200000-step panic. The departure is before r_m + 1 on 1.25 and 1.30 (the declared limit, required of
1.30) and past it on 1.10 to 1.20. REACH2, the double-double table from the quad-double pc, zc against the quad-double
table (phi_0, r = 1 to floor(r_m + 1)):

| alpha_0 | r_m + 1 | first r with gap > 1e-7 | largest gap | quad-double 1e-45 against 1e-50, largest gap |
|---|---|---|---|---|
| 1.10 | 34.30 | none | 2.35e-10 | 6.52e-29 |
| 1.15 | 39.59 | 39 | 3.82e-07 | 1.18e-25 |
| 1.20 | 44.30 | 39 | 1.16e-03 | 2.41e-22 |
| 1.25 | 48.63 | 39 | 8.32e-01 | 7.66e-20 |
| 1.30 | 52.69 | 39 | 4.96e+02 | 2.11e-17 |

To r = 62 (`reach_r62`): quad-double 1e-45 against 1e-50 differs by 3.45e-10 on 1.30, 1.60e-09 on 1.25 and 2.62e-07 on
1.10 (first radius above 1e-7: 62); the double-double table differs by 8.09e9 (1.30), 1.74e10 (1.25) and 9.44e11 (1.10,
first radius above 1e-7: 38). Declared REACH: quad-double reaches r = 62 on all five (406 to 490 steps); the
double-double `starsteps` run exits 0 on 1.10, 1.25 and 1.30 and 101 on 1.15 and 1.20 (r = 47.4, 47.9); FAIL on 1.30,
which was required to stop.

**Controls** (`stars/controls.log`; each must fire, and all do).

| control | breaks | result |
|---|---|---|
| `mutate=zc1` | STAR | alpha_c/alpha_0 - 1 = 9.09e-02 (1.10) and 2.31e-01 (1.30) against 1e-7 |
| `mutate=mext0` | X, Y, WEAK | gap_X and gap_Y 0.31 to 0.996 on the five stars at gamma = 1, 10, 100; 6.7e-03, 6.7e-02, 0.42 on the weak star; against 1e-8 |
| the stored table of the neighbor star | STORED | largest gap 0.62 (1.10 against 1.20), 0.39 (1.20 against 1.30), 0.56 (1.30 against 1.10) against 1e-8 |
| `anchor_step`, `anchor_root`, `late_off` | BRK, MISS | exit 101, no star, on all five |
| `mutate=start_term` | B0 (a), (b); BI | `star` pc 3.86682473052039695664e-04 against the stored 3.86682473052039692307e-04; BI: all 13 commands differ |
| `s3_steps.py --mutate=lib_last4` | B0 (c) | exit 1, "some case differs" |

**Cost.** The commands of `commands.log` took 21,710 s (6.0 h) in all, from 23:25 to 02:40 UTC (3 h 15 min of wall); the
design projected about 5 h of cpu and 3 h of wall. The pilot and the dev runs before the log are not counted.

| part | seconds |
|---|---|
| B0 (22 checks, s3, hashes, controls) | 5716 |
| BI (22 checks, s3, 13 commands, controls) | 6147 |
| scipy X with eta and tau (six stars) | 3539 |
| the six star solves | 2675 |
| scipy Y (twelve runs: five stopped at once on a path error, seven completed, the weak star twice) | 1031 |
| the two `zc1` solves | 1026 |
| crate `d` (six) and its `mext0` control (six) | 448 |
| MISS (15 runs) | 412 |
| BVP tolerance 1e-11 and 1e-12 | 342 |
| DD solves, DD tables and reach | 373 |

### Found (reported, not fixed)

1. **The design's REACH claim is wrong** (amendment 1): the double-double table commands do not stop at r = 48.7; they
   exit 0 on three of the five stars with a table that is wrong from r = 39. A caller of `starlane=dd` on a thin-wall
   star gets no error from `starsteps`, `starcheck` or `d`.
2. **The star gap carries Y, and it is above 1e-8 on alpha_0 = 1.25** at gamma = 10 and 100 (named difference).
   Tightening the BVP tolerance 10-fold on that star moves gap_Y only at gamma = 100 (1.33e-8 to 1.04e-8). M_ext/M(BVP)
   - 1 is 5.3e-9 there and 1.9e-8 and 2.6e-8 on alpha_0 = 1.15 and 1.20, above the BVP's own tolerance of 1e-8 and below
   the STAR bar. The star gap is also 1.16e-8 on alpha_0 = 1.20, gamma = 100, where gap_Y = 8.75e-9 passes. The cause of
   the star gap is not identified.
3. **BVP star at tolerance 1e-12 does not build** on any of the five stars: "The maximum number of mesh nodes is
   exceeded" (`scipy_t12.log`).
4. **Quad-double star tail.** `startol=1e-45` against 1e-50 differs in phi_0 by 3.45e-10 at r = 62 on alpha_0 = 1.30
   (2.1e-17 at r_m + 1); the effect on D of the star's tail and of the secant stop (`ftol` = 50 eps_DD, the quad-double
   F2 floor being about 1e-37) was not measured.
5. **The weak-field star has no quad-double lane check**: its pc and zc are double-double accurate, a quad-double table
   from them leaves the decaying solution.

### Not run

gamma = 300 and l = 3 of task 6; the J-table check of #192 on a compact star; stars other than #6's five; the BVP star
at tolerance 1e-12; D with a different `startol` or `ftol`; a second root of c(P); a window below P_b (1 + 1e-12).

### Recommended tasks (for the coordinator to file; none is filed)

1. **gamma = 300 and l = 3 on the five stars, crate against scipy.** What: `d lane=dd l=2,3 gammas=300` and the X
   comparison on each star; the cost of `d` at l = 3 is unknown (28 to 35 s at l = 2, three gamma). Why: the rest of
   task 6 of `compact_polar.md`. Acceptance: gap_X <= 1e-8 or <= 3 max(eta, tau), per row; `mutate=mext0` fires. Depends
   on: #355.
2. **J-table check of #192 on alpha_0 = 1.30.** What: `jtablehash` and the scipy table comparison of #192 on the
   quad-double star. Why: the other half of task 6. Acceptance: the stored #192 tolerance, with its control. Depends on:
   #355.
3. **Find the cause of the star gap.** What: scipy's BVP star at larger R, finer mesh and tolerance 1e-9 and 1e-10 on
   alpha_0 = 1.20 and 1.25 against the crate's star in M_ext, alpha_c and D. Why: the star gap is 1.9e-10 to 1.2e-8 on
   the compact rows and exceeds 1e-8 on alpha_0 = 1.25. Acceptance: M_ext/M(BVP) - 1 on 1.20 falls below 1e-9, or the
   BVP's own scatter is shown to reach it; a planted M_ext shift of 1e-8 is seen. Depends on: #355.
4. **Sensitivity of D to the star's tail and the secant stop.** What: `d` on alpha_0 = 1.30 with `startol=1e-50` and
   `ftol=1e-35` against the defaults, gamma = 1, 10, 100. Why: Found 4. Acceptance: |dD/D| <= 1e-10 or a named
   difference; `startol=1e-30` must move D (control). Depends on: #355.
5. **Refuse a wrong double-double table.** What: make `starsteps`, `starcheck` and `d` with `starlane=dd` stop, or warn,
   when the shot leaves the decaying solution without panicking (a check on the table's phi_0 decay). Why: Found 1.
   Acceptance: exit non-zero on the five stars; B0 and BI unchanged on the weak star (bit for bit); `mutate=` hook shows
   the check can fire. Depends on: #355.

### Coordinator's review (#355)

Read: the design (raw `DESIGN.md`, before the runs of record), the amendments, the results, the list of what was found
and the diff. The files are those the task names: the crate's `star.rs` and `main.rs`, the two drivers in `tests/`, this
section and a pointer line in `compact_polar.md`.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, the crate built from the
branch with default features), into raw `I355-dh170/mac_review` (`run_review.sh` there):
- `thinwall.py verdict` on a copy of the stored stars: exit 1, the record's `verdict.md` line for line after the time
  fields (REACH on α₀ = 1.30 the one FAIL).
- `thinwall.py star a1.30`: 7 secant steps, 296 s. Every field of `star.json` after the time fields equals dh170's, pc and
  zc to all 64 printed digits, on another architecture.
- `thinwall.py miss a1.30 --mutate anchor_step`: the crate exits 101 with the bracket panic and no star, as on dh170.
B0, BI, the scipy comparisons and the other four stars were not rerun.

Remarks.
- REACH fails on α₀ = 1.30 as declared. The design's premise was wrong: the 200000-step panic at r = 48.7 belongs to the
  double-double solve, not to `starsteps`, `starcheck` and `d`. Given the quad-double star, `starsteps` in double-double
  exits 0 with a table wrong from r = 39 on α₀ = 1.25 and 1.30. That a wrong table passes silently is recommended task 5.
- On α₀ = 1.25 the gap to scipy on #6's star is carried by the star (1.04e-8, 1.33e-8 against 1e-8), while the gap on the
  crate's own star is at most 1.8e-9. The cause of the star gap is open (recommended task 3).
- The amendments were made after results were seen and change no bar; they are listed in the note and in `DESIGN.md`.

Status: *numerical evidence*.
