# μ∞, second attempt: design and pass criteria (#33)

Written before any estimator of §4 except the old one (C0) was run, on plants or on real data. The old attempt is
[`mu_inf.py`](mu_inf.py) with its output [`mu_inf.log`](mu_inf.log), reported in
[`../wormhole_next.md`](../wormhole_next.md) §6.4. `mu_inf.py` stays unchanged. The new code is
[`mu_inf2.py`](mu_inf2.py).

Design commit: b3657a4 (the plants and the noise stage are in 6d14cbc and 6323c38, which run the old estimator only).

Status of the result, whatever it is: *numerical evidence*. μ∞ = −1 stays a *conjecture*.

## 1. What the old estimator does, and why it cannot tell ±0.02 apart

The old estimator fits μ(n) = L + Σ_{j≤k} c_j n⁻ʲ, n = D − 2, with k = 2, 3, 4 and three starting records (D = 16.76,
20.04, 30.07), unweighted, and reports the midpoint of the nine L values with their half-range. The data are the 11
records `mu_inf.load` returns: D = 16.76 to 70.5, n = 14.76 to 68.5, t = 1/n from 0.0146 to 0.0678.

`mu_inf2.py --stage=diagnose` ([`mu_inf2_diagnose.log`](mu_inf2_diagnose.log)) runs its nine fits on its own T1 plants
(the real data refitted with L held, five terms, no noise):

| plant L0 | midpoint | half-range | spread of the nine L | free 5-term fit of the plant |
|---|---|---|---|---|
| −1.00 | −1.0057 | 0.0105 | −1.0162 … −0.9951 | −1.000000 |
| −0.98 | −0.9988 | 0.0173 | −1.0162 … −0.9815 | −0.980000 |
| −1.02 | −1.0064 | 0.0112 | −1.0176 … −0.9952 | −1.020000 |

Three causes, each visible in the table:

1. **Too few terms.** The plants have five terms in 1/n and the fits at most four. The truncation error of a 4-term fit
   over this t range is about 0.01–0.02, and it is the same for every plant, because every plant lies within 4.4×10⁻⁴ of
   the same data.
2. **Bias toward the data's own limit.** The k = 2 fits give −1.0162, −1.0088 and −1.0010 (to 10⁻⁴) for all three
   plants: they do not respond to L0 at all, and they return what the data themselves give. The midpoint of nine fits
   that mostly ignore L0 is −0.9988, −1.0057 and −1.0064 for L0 = −0.98, −1.00 and −1.02. The whole response is 0.008
   for a true change of 0.04, and −0.98 and −1.00 come out in the wrong order.
3. **The D range and no weights.** The eight records with D ≤ 60 are smooth to about 10⁻⁷ and the three with D ≥ 67
   scatter by about 8×10⁻⁶ (§2), so an unweighted fit gives the three noisy records the same pull as the precise ones.
   D ≥ 75 (#32's grid) is not available.

The old plants were also noise-free, so the old test never asked whether noise at the data's level survives the
extrapolation.

## 2. The noise model

`mu_inf2.py --stage=noise` ([`mu_inf2_noise.log`](mu_inf2_noise.log)) fits low-degree polynomials in t to subsets of
the records and prints the residuals. It never extrapolates and never prints a fitted limit.

| records | residual about a smooth fit | model σ |
|---|---|---|
| D ≤ 60 (8 records) | at most 8.65×10⁻⁸ (degree 5, 2 degrees of freedom) | 1×10⁻⁷ |
| D ≥ 67 (3 records) | −5.6×10⁻⁶, +8.0×10⁻⁶, −2.7×10⁻⁶ (degree 4 on D ≥ 45) | 8×10⁻⁶ |

The model is `NOISE_LO` = 1×10⁻⁷ below D = 62 and `NOISE_HI` = 8×10⁻⁶ above. Each constant bounds the largest residual
of its records and is at most twice it. The stage exits 1 if the data stop giving that (mutations: `bump_point`,
`noise_lo_x10`). Plant noise is Gaussian with these σ. The weights of every weighted fit are 1/σ² from the same model.

The noise is heteroscedastic: the three highest-D records carry 80 times the noise of the others. The estimate comes
from the eight precise records, and their small t range is the limit. This is why the estimator, and not the noise, is
what the plants test.

## 3. The plants

n = D − 2, t = 1/n. Every plant is a model L0 + Σ_{j=1..5} c_j φ_j(t) fitted to the 11 real records with L0 held, in
50-digit arithmetic. The φ_j for j ≤ 4 are tʲ in every family. The fifth term is the family:

| family | fifth term φ₅ | in the polynomial class |
|---|---|---|
| T1 | t⁵ | yes |
| T2 | t² ln(1/t) | no |
| T4 | t³ / (1 + t/0.12), a pole at n = −8.3 | no |
| T5 | t^{5/2} | no |

L0 takes the values −0.98, −1.00 and −1.02. Each (family, L0) is fitted two ways: **w**, weighted by 1/σ², the closest
model in the metric the estimator uses, and **u**, unweighted, which is what the old plants were (its residuals to the
data are the 1.8×10⁻⁴, 7×10⁻⁶ and 1.7×10⁻⁴ of §6.4). That is 24 plants. The weighted T1 plants leave 4.4×10⁻⁴,
1.3×10⁻⁵ and 4.2×10⁻⁴ about the data (`mu_inf2_diagnose.log`).

Each plant is evaluated on the real D grid. It is the truth, with the same grid, and the data are plant + noise:
21 draws per plant, the first with no noise (it isolates truncation) and 20 with Gaussian noise of the model of §2
(`numpy.random.default_rng(33 + plant index)`).

Two further sets. They are reported and not graded, because a plant that departs from the data by 10⁻³ is a stress
test, not a model of the data:

- **Forced** non-class plants: φ₅ held at ±10⁻³ at the lowest D (the old T4 and T5 rule), the other four terms fitted
  with L0 held.
- **Extended grid** (§7), used only if nothing passes.

**T3 control**: the T1w model at L0 = −1.00 shifted by −0.05 at every point, with noise. The estimate must see the shift.

## 4. The candidates (round 1)

All weighted by 1/σ² of §2, with t = 1/n as the variable. A *start* S is the lowest D used: all 11 records (S16), D ≥ 20
(S20, 10 records) or D ≥ 30 (S30, 9 records). A fixed-order fit has L, c₁ … c_k, and k + 1 ≤ the number of records − 1.

| id | estimator | error bar |
|---|---|---|
| C0 | the old estimator, unchanged (`mu_inf.estimate`): midpoint of nine unweighted fits | its half-range |
| C1 | fixed order k = 4, 5, 6, 7 on S16 | the larger difference to the neighbor orders, plus twice the noise σ_L |
| C2 | fixed order k = 4, 5, 6 on S20 | same |
| C3 | fixed order k = 4, 5 on S30 | same |
| C4 | order k = 3 … 7 chosen by leave-one-out cross-validation on S16 (σ-normalized squared prediction error) | same, neighbors of the chosen k |
| C5 | the mean of the L of k = 4, 5, 6 on S16 | half the spread of the three, plus twice the noise σ_L |
| C6 | rational form (a₀ + … + a₃t³)/(1 + b₁t + b₂t² + b₃t³) on S16, a₀ = L, weighted nonlinear least squares (Levenberg-Marquardt) from the linearized weighted fit | the difference to the [4/2] and [3/2] forms, plus twice the noise σ_L |
| C7 | degree-9 polynomial with a Gaussian prior c_j ~ N(0, (a bʲ)²), (a, b) by maximum marginal likelihood on a fixed grid, S16 | twice the posterior σ of L |

`σ_L` is the propagated noise of the fit's L (square root of w·diag(σ²)·w for the linear fits). No candidate uses the
plant's L0, the labels or the family. Every fixed-order linear fit is computed twice: in 50-digit arithmetic and in
float64 with the abscissa rescaled to [−1, 1]. They must agree to 10⁻⁹ (check M1). Candidates may not be added after
a plant run, except by a dated round-2 section of this note, committed before it runs, with every earlier result kept.

## 5. Pass rules (written before any run)

A candidate passes if it meets all of P1 to P5. The shifted control is excluded from P1 and P2.

| rule | statement |
|---|---|
| P1 | On each of the 18 graded out-of-class plants (T2, T4, T5 × 3 limits × w, u), every one of the 21 draws gives an estimate within ±0.01 of L0 |
| P2 | On each of the 6 T1 plants, the same |
| P3 | On the T3 control, every draw differs from −1.00 by at least 0.04 |
| P4 | On each of the 24 plants, the error bar covers \|estimate − L0\| on at least 20 of 21 draws, and its median over the draws is at most 0.01 |
| P5 | The linear candidates' two arithmetics agree to 10⁻⁹ on all 24 plants (check M1) |

Among the passing candidates, the one with the smallest worst-case \|error\| over P1 and P2 is chosen (tie within 10%:
the one with fewer parameters). It is chosen on the plants alone. The forced plants are then reported for it.

If no candidate passes, the script exits 1, the report says which plants fail it and why, and the real data are not used.
Then `--stage=range` (§7) says which D range would be needed.

## 6. Checks that can fail

E1 and M1 are checks of the machinery: the planted test fails if either fails, whatever the candidates do. Every
check exits non-zero on failure and has a `--mutate=`:

| check | mutation that must make it fire |
|---|---|
| noise constants (§2) | `bump_point`, `noise_lo_x10` |
| P1 | `bias_est`: 0.02 added to every estimate; `shift_plant`: the T2 plants' truth label moved by 0.03 |
| P1, P2 | `noise_x30`: the noise 30 times larger |
| P3 | `no_shift`: the control shifted by 0 |
| P4 | `bar_x001`: every bar times 0.01 |
| P5 / M1 | `perturb_w`: one weight changed by 10⁻⁶ in the float64 copy |
| E1, exact recovery | `free_exponent`: the k = 5 fit uses the exponents 0, 2 … 6; on the noiseless T1 plants it must give L0 to 10⁻⁹, and does not |
| `--stage=real` gate | `skip_gate`: the planted test is made to fail; the stage must refuse to run on real data |

## 7. If nothing passes: the D range that would be needed

`--stage=range` repeats the planted test for every candidate on the real grid extended with records at
D = 75, 85, 100, 125, 150, 200 (t down to 0.005), with σ = `NOISE_HI` and again with σ = `NOISE_LO`, and reports the
smallest set of added records for which a candidate passes P1 and P2. The plants are the same analytic models
evaluated at the new D. It is a statement about the estimator's reach and says nothing about whether such records exist.

## 8. The real-data run

Only if a candidate passes, and only once. `--stage=real --candidate=<id>` first reruns the planted test and refuses if
it fails (`skip_gate`). It prints the estimate and the bar. The bar is an *estimator range plus noise propagation*: the
spread of neighboring orders plus twice the propagated noise. It is not a rigorous bound, and it is calibrated only on
the four plant families of §3. Only then is it compared with #34's −1.0020 ± 0.0026 and with the free 5-term fit.

## 9. What was seen before this was written

- The free 5-term fit of the real data gives −1.0005; the held-limit refits leave 1.8×10⁻⁴, 7×10⁻⁶ and 1.7×10⁻⁴; #34
  gives −1.0020 ± 0.0026. The design above was not tuned to them: they are in the coordinator's brief and §6.4, and no
  candidate has been applied to the data.
- The record selection in `mu_inf.load` (mode 1, unplanted, D ≥ 16, pivot(0)/pivot(−h) < 10⁻⁴) was added on 2026-11-06,
  after the D ≥ 74 runs showed the determinant numerically singular, and before `mu_inf.py` was first run on real
  data. The second attempt uses it unchanged. It is a choice made after seeing that part of the data, and it fixes the
  11 records.
- The noise model of §2 was measured on the real records. It uses residuals of smooth fits and extrapolates nothing.

## 10. Changes between the design commit and the first plant run

Made on 2026-12-17, before any candidate of §4 ran, in the commit that adds the planted-test code:

- C6 starts from the linearized weighted rational fit (a [3/3] form needs seven series terms, so a k = 5 polynomial
  start was wrong).
- The `wrong_class` mutation is replaced by `shift_plant`, and the exact-recovery check is named E1.

## 11. Round 2 and the range stage

Dated 2026-12-17, written after round 1 (`mu_inf2_plants.log`, commit 33ba1c0) and before round 2 or the range stage ran.
The pass rules P1 to P5 are unchanged.

**What round 1 showed.** No candidate passed. Only C1 k = 6 (all records, worst error 8.1×10⁻³) and C2 k = 5 (D ≥ 20,
9.6×10⁻³) meet P1 to P3. Both fail P4, because their bars (the neighbor-order range plus twice the noise) cover only 9 of 21
draws on some plants. The errors are truncation bias: on every plant the noiseless draw and the mean of the noisy draws
agree to 5×10⁻⁴. The bias is largest at L0 = −0.98 and −1.02 on T2 and T5.

**Round-2 candidates.** The same two fits with two other bars:

| id | fit | bar |
|---|---|---|
| R1 | C1 k = 6 | twice the neighbor-order range, plus twice the noise σ_L |
| R2 | C2 k = 5 | same |
| R3 | C1 k = 6 | fixed at 0.01, the largest error the estimator makes on the 24 plants of §3, rounded up (an *estimator range calibrated on plants*) |
| R4 | C2 k = 5 | fixed at 0.01 |

R3 and R4 have a bar chosen after seeing the same plants they are graded on, so P4 is true for them by construction when
P1 holds. They are graded on held-out plants too.

**Held-out plants (P6).** Three families that no candidate was selected on, each fitted to the real records with L0 held
by the weighted rule, at L0 = −0.98, −0.99, −1.00, −1.01 and −1.02 (15 plants, 21 draws, seeds 133 onward):

| family | terms |
|---|---|
| V1 | t, t², t³, t⁴, t^{3/2} |
| V2 | t, t², t³, t⁴, t³/(1 + t/0.06), a pole at n = −16.7 |
| V3 | t, t², t³, t^{5/2}, t² ln(1/t) |

P6: every draw of every held-out plant within ±0.01 of L0. A round-2 candidate passes if it meets P1 to P5 and P6. The
round-1 candidates are also run on the held-out plants and reported, not graded.

**Selection.** The passing round-2 candidate with the smallest worst-case error on P1, P2 and P6. If none passes, the
report says so, the real data are not used, and the next step is the range stage.

**Range stage** (`--stage=range`, §7). The real grid extended with the records of #32's range, the plants evaluated at the
added D with the models of §3 (fitted to the 11 real records only):

| grid | added D |
|---|---|
| G1 | 75, 85, 100 |
| G2 | G1 and 125, 150 |
| G3 | G2 and 175, 200, 215 |

The added records carry σ = `NOISE_HI` (8×10⁻⁶), or σ = `NOISE_LO` (10⁻⁷) if #32's quad-double states are as smooth as
the D ≤ 60 records here. The stage runs all round-1 candidates, grades P1 and P2 as in §5 and reports P4. It says
which grid, if any, lets a candidate meet P1, P2 and P4. It is a statement about the estimator and says nothing about
the existence of such records or their noise.
