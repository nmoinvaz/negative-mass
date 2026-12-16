# #172's actual-solution step, checked numerically with #347's independent code

Issue #372. Script `conical_actual_ind.py`, output of record `conical_actual_ind_output.txt`, raw
`negative-mass-raw/I372-rpi5` (589b04cc; README with every check, tolerance and mutation, written before the run of
record). Status: **numerical evidence**. The step of [`conical_closure.md`](conical_closure.md) §5 (an
actual solution follows the formal series in F′, F″, F‴) is tested here numerically; it is proved in #348
([`theoremB_deriv348.md`](theoremB_deriv348.md)), with explicit constants for m ≤ 3.

## Answer

N = 0 integrated inward from #159's series at η = 1000 to η = 200 and 100 with an own 40-digit integrator, F‴ from the
implicit derivative of N = 0, and ρ³O± from #347's pair and Frobenius code: for (F_∞, C) = (1, 0), (−1, 2), (1/3, −1),
(2, 1/2), both roots, the result agrees with #347's O series at K = 13 to 6.06e-11 at worst (η = 100), and the mirror
u = F(−x/ρ) at −x gives the same unordered pair to 3.7e-32. Against the K = 8 O series the issue's acceptance (1e-8) **fails**:
1.26e-6 at worst, O₊ at η = 100 for all four pairs, and at η = 200 for (1, 0) and (2, 1/2). The cause is the truncation
of the K = 8 O series, not of the start: the K = 8 and K = 13 starts give the same O± to 1.03e-14. 76 of 76 numbers
printed in #172's table are reproduced to their printed digits.

## 1. What was computed

Variables as in `conical_limit.md` §1: t = ln η, G = F, p = ηF′, q = η²F″ + ηF′, ν = 1/η, with N = A₀ + ν²A₁ + ν⁴A₂
cubic in q. The state (G, p) obeys G′ = p, p′ = q(G, p), q the root of N = 0 near −p²/(2Gν²). The integrator is
Gragg–Bulirsch–Stoer (modified midpoint, h² extrapolation, tolerance 1e-35, mpmath at 40 digits); it is not
`mpmath.odefun`. F‴ = −(N_η + F′N_F + F″N_F′)/N_F″, the partials from the 32 monomials of 8 det R₃. The Ricci entries
and their η-derivatives come from forward-mode dual numbers; the pair and the Frobenius coefficient are #347's
`pair_ser` and `frob_rho1`. The start is #159's series through ν⁸ (the issue's K = 8) or ν¹² (K = 13), the coefficients
from #159's formal solver, equal to #347's typed table for n ≤ 8.

## 2. The acceptance, two reference series

Relative differences of the integrated ρ³O± from #347's O series (K = 8 start). Each cell is O₊ / O₋.

| (F_∞, C) | η | vs K = 13 series | vs K = 8 series (issue) |
|---|---|---|---|
| (1, 0) | 200 | 2.27e-14 / 2.76e-16 | 1.11e-8 / 3.13e-12 |
| (1, 0) | 100 | 1.06e-11 / 5.67e-15 | 4.54e-7 / 4.43e-10 |
| (−1, 2) | 200 | 1.75e-14 / 2.37e-16 | 9.51e-9 / 2.55e-12 |
| (−1, 2) | 100 | 7.84e-12 / 3.78e-15 | 3.78e-7 / 3.50e-10 |
| (1/3, −1) | 200 | 7.75e-15 / 1.28e-16 | 5.87e-9 / 1.32e-12 |
| (1/3, −1) | 100 | 3.30e-12 / 1.13e-15 | 2.28e-7 / 1.74e-10 |
| (2, 1/2) | 200 | 1.25e-13 / 1.07e-15 | 3.04e-8 / 1.25e-11 |
| (2, 1/2) | 100 | 6.06e-11 / 5.21e-14 | 1.26e-6 / 1.80e-9 |

Verdicts (1e-8, both roots, both η): K = 13 reference **PASS** (worst 6.06e-11). K = 8 reference **FAIL** (worst
1.26e-6; six of the eight O₊ cells above 1e-8, no O₋ cell). The K = 13 differences fall by 485 from η = 100 to 200 at
the worst pair, as a truncation of ν⁹ to ν¹⁰ does (#172 §5 states ν¹⁰). The graph
`I372-rpi5/graph/conical_actual_agreement.svg` (script `graph_actual.py`) shows the worst difference of the two roots
against η from 1000 to 100 for both references.

| check of the start and the step | value |
|---|---|
| N residual of the start at η = 1000, K = 8 / K = 13 | 1.7e-18 / 7.6e-27 (limits 1e-16, 1e-24) |
| K = 8 start against K = 13 start, O± at η = 200, 100 | 1.03e-14 |
| F‴ implicit step against a five-point difference of F″ | 5.6e-19 (limit 1e-15) |
| planted: integrator on a closed form / manufactured N = c(η) through the q root and F‴ step | 8.9e-38 / 8.5e-36 |
| worst error estimate of the real integrations | 2.8e-38 |
| mirror: {O₊, O₋} at −η against +η (labels swap); F‴ at −η | 3.7e-32; exact |
| mirror against the K = 13 series | 6.06e-11 |

At −η the integrated jets with the mirrored signs (G, −F′, F″, −F‴) give the unordered pair of +η; the labels swap (O₊
at −η is O₋ at +η).

## 3. Controls

All 15 `--mutate=` controls of the run of record fire on their declared sets only (`record/run_01/mutate_<name>.log`).
The two the task named: `f3-sign` (the sign of the F′N_F term of F‴ flipped) makes `actual` fail in all 8 rows, O₊
differences 0.5 to 18 and O₋ differences 7.5e-5 (η = 200) and 3.0e-4 (η = 100), against the acceptance 1e-8; `int-crude`
(kmax = 3, no error control) makes `actual` fail at 8.1e-3. The others: a wrong integrator tolerance (`int-loose`), F‴ =
0, #347's own `frob-rho` and `pair-vieta` mutations on the numerical side, a₄,₁ = F(F² + 8), a start cut to n = 2, the
mirror sign, a 1e-9 digit change, a wrong η_R, a wrong A₁ in #347's typed table, a wrong planted answer.
`ci-frob-shared` puts `frob-rho` on both sides: `actual` stays silent, as it must for a shared fault, and `mirror` and
`compare172` fire.

## 4. What is shared, and what is independent

Shared with #347 and #172: #159's series and solver, the metric and Ricci expressions (`block_polys`, `jets_rho1`),
#347's `pair_ser`, `frob_rho1`, `obstruction_ser` and `ser_value`, the k/m normalization (#162), sympy 1.14.0, mpmath
1.3.0. Independent of #172 (its `conical_closure.py` was not read; only its printed numbers are used): the integrator,
the q root, the implicit F‴, the dual-number evaluation, the K = 13 extension of the series and the mirror. The
numerical step adds no check of the pair and Frobenius formulas; the `ci-frob-shared` control shows what `actual` cannot
see.

## 5. Discrepancies

- **K = 8 acceptance fails** (section 2). The issue's wording "the series order is K = 8" is met by the start, not by
  the O series. Resolved by #433 ([`conical_closure_ind_k13.md`](conical_closure_ind_k13.md)): with #347's typed O table extended to
  K = 13 (ρ³O₊ known through ν¹³, ρ³O₋ through ν¹⁵), this check, unmodified, passes at 6.06e-11 (*numerical evidence*), and the 16 cells
  of section 2 are reproduced to three digits from the two typed series.
- **#172's printed O₋ relative-difference column.** Its O₊ column equals mine at its two digits in 16 of 16 rows; its O₋
  column is 2 to 3 orders larger than mine in 16 of 16 rows (for example 3.6e-15 against 4.1e-18 at (1, 0), η = 200;
  1.8e-12 against 6.8e-15 at η = 100). No printed O or series digit differs, because those carry 10 digits. #172's
  output states an `odefun` tolerance of 1e-24 and numerical derivatives in coord_num; I did not examine the cause. It
  does not affect any acceptance line.
- #172 §5's statement "agree with the series to 1e-8 relative (worst 6.1e-11, at η = 100; at η = 200 the worst is
  1.2e-13)" is reproduced (6.06e-11; 1.25e-13) when the series is read as K = 13.
- η_R (#434, [`conical_params_pairs.md`](conical_params_pairs.md)): 45, 45, 34, 71 for (1, 0), (−1, 2), (1/3, −1), (2, 1/2), all below
  the start η = 1000 (*certified*, conditional on `conical_params.md` §10; the box condition alone binds, η_R = ⌈√(1000(1 + F_∞²))⌉).

## 6. Proposed text (not applied)

For `conical_closure.md` §5, first bullet, after "…the difference is the series' truncation, which falls as ν¹⁰).":
"Checked independently in #372 ([`conical_actual_ind.md`](conical_actual_ind.md)): an own 40-digit integrator, an own
implicit F‴ and #347's pair and Frobenius code give the same O± to 6.1e-11 at worst against the K = 13 series (the K = 8
O series differs by up to 1.3e-6, its own truncation; the K = 8 and K = 13 starts agree to 1e-14), and the mirror pair
to 4e-32 (*numerical evidence*, the formal series and #347's pair code shared)."

For `conical_closure_ind.md` §5, "Not tested here: that an actual solution of N = 0 follows the formal series…": replace
"this script has no numerical solution of N = 0" by "[`conical_actual_ind.md`](conical_actual_ind.md) (#372) integrates
N = 0 numerically from the K = 8 and K = 13 starts and agrees with this note's O series at K = 13 to 6.1e-11; at K = 8
the series differs by up to 1.3e-6".

The step is proved in #348 ([`theoremB_deriv348.md`](theoremB_deriv348.md)); this note stays numerical evidence for it.

## 7. Commands

From `notes/warp`, the baseline (13 checks, about 2 minutes with the series computed uncached, exit 1 by the declared
failing `actual_k8`):

    ~/Source/negative-mass-venv314/bin/python conical_actual_ind.py --no-controls

The run of record adds the 15 controls (about 11 minutes): `~/Source/negative-mass-venv314/bin/python
conical_actual_ind.py --sercache=ser13.txt --trace=trace.csv`. A rerun of the baseline as quoted reproduces
`conical_actual_ind_output.txt` apart from timings.
