# The conical series through F(0) = ±1 has a positive radius of convergence (numerical evidence)

November 2026, issue [#375](https://github.com/nmoinvaz/negative-mass/issues/375). Script
[`conical_series_radius.py`](conical_series_radius.py), its stdout
[`conical_series_radius_output.txt`](conical_series_radius_output.txt) (the run of record, `run_02`). It continues
[`conical_global.md`](conical_global.md) §2 (#167, the Taylor recursion and the F(0) = ±1 family) and
[`conical_closure_eta0.md`](conical_closure_eta0.md) (#349, which treats these series as formal). Imports only
`det_classify.conical_N` (N of #167, a cubic in F″). New code: the exact-rational Taylor engine, the Domb–Sykes and Padé
estimators, the planted series, the integrator.

Status words as in AGENTS.md. Every radius below is **numerical evidence**: an estimate from 60 exact coefficients, with
a spread over fit choices (Domb–Sykes) or over the order n (Padé). The spreads are not enclosures and nothing here
proves convergence.

## Answer

Each of the eight series tested, the even solution and F(0) = 1 with F′(0) = g ∈ {1/10, 1/4, 1/2, 3/4, 1, 2, 4}, has a
radius estimate that settles under the criteria declared before the runs of record. The radii are 0.12 to 1.0 in η, with
a nearest singularity on the negative real axis for g = 1, 2, 4 and a complex pair (four singularities for the even
solution) for the other members. Plain Domb–Sykes settles for g = 2 and 4 only; the declared Padé fallback settles the
other six.

| member | verdict | R (η) [spread] | nearest singularity | L1, Domb–Sykes | L2, Padé |
|---|---|---|---|---|---|
| even, F″(0) = 4/5 | L2 | 0.9259 [0.9188, 0.9318] | four complex singularities at η = ±R e^{±0.59 i} | one sign, half-range 0.44, not settled | R_z = 0.8572 [0.8443, 0.8683], half-range 0.014 |
| g = 1/10 | L2 | 0.3711 [0.3701, 0.3761] | pair, angle 0.12 rad | ratios change sign | half-range 0.0080 |
| g = 1/4 | L2 | 0.9325 [0.9223, 0.9428] | pair, angle 0.14 rad | ratios change sign | half-range 0.011 |
| g = 1/2 | L2 | 1.0017 [0.9908, 1.0155] | pair, angle 2.80 rad | ratios change sign | half-range 0.012 |
| g = 3/4 | L2 | 0.6872 [0.6852, 0.6968] | pair, angle 2.83 rad | half-range 0.92, not settled | half-range 0.0084 |
| g = 1 | L2 | 0.5245 [0.5235, 0.5320] | negative axis (angle π) | 0.5160 [0.5119, 0.5661], half-range 0.053, not settled | half-range 0.0081 |
| g = 2 | L1 | 0.2523 [0.2520, 0.2531] | negative axis | settled, half-range 0.0021, exponent 0.515 [0.080, 0.674] | 0.2541 [0.2525, 0.2553], half-range 0.0054 |
| g = 4 | L1 | 0.1253 [0.12527, 0.12534] | negative axis | settled, half-range 0.00027, exponent 0.50 [0.45, 0.53] | 0.1260 [0.1258, 0.1265], half-range 0.0026 |

The even row is the delicate one: its Padé half-range 0.014 is 70 % of the declared threshold 0.02, and its Domb–Sykes
ratios do not settle. A threshold of 0.01 would have called it COLLAPSED. F(0) = −1 and F′(0) = −g are not run
separately: `symmetry` computes the (1, −g), (−1, g), (−1, −g) series independently at g = 1 and 1/2 and finds them
equal to F(−η), −F(−η), −F(η) of the (1, g) series through η³⁰, so their radii are the same.

| acceptance (declared before the run) | result |
|---|---|
| exact series to k = 60 for the even solution and the family, N = 0 | `taylor`: N = 0 exactly through η⁵⁹ (η¹²⁰ for the even solution), a₂ = 1/12 − g²/2 and the slopes 12 j (j + 1) g³ at every order, linear at every step. Pass |
| the radius estimate does not collapse | `radius`: no member COLLAPSED; the verdict is L1 for 2 members and L2 for 6 |
| integration from η = ±0.01 agrees with the series to 1e-10 | `integrate`: max \|ΔF\|, \|ΔF′\| ≤ 6.4e-13 on ±0.01 to ±R_lo/2 (6 points per side) for every member. Pass |
| planted series with known radius through the same code, and mutations that fire | `planted_series` (7 series with known singularities, a seeded collapse case, the even map), `planted_ode` (a cubic with a known exact solution, through the engine, L1, L2 and the integrator): pass. 14 controls: all on target (§4) |

## 1. What is computed

N(F, F′, F″; η) = 8ρ⁶ det R₃ for u = F(x/ρ), η = x/ρ is `det_classify.conical_N()`, a cubic in F″ with 32 monomials.
`n_printed` checks its coefficients of F″³, F″², F″, 1 against the printed a₃, a₂, a₁, a₀ of
[`conical_global.md`](conical_global.md) §1.

The series, in exact `fractions.Fraction`: F(0) = 1, F′(0) = g, and F = Σ aₖ ηᵏ through η⁶⁰ (the family; a₂ = 1/12 −
g²/2), and the even solution through z⁶⁰ = η¹²⁰ in z = η² (b₁ = 2/5 from 64b³(5b − 2) = 0). Order j of N is affine in
the one new coefficient (aⱼ₊₁ with slope 12 j (j + 1) g³ on the family; a₂ₖ at order 2k + 2 on the even solution). The
engine solves it from three trial values, asserts the linearity, and checks the residual of N through the order reached.

Two estimators, run on the same coefficients (c₀ … c₆₀ in x = η, or in x = z for the even series, R_η = √R_z):

- **L1, Domb–Sykes.** rₖ = cₖ/cₖ₋₁, a polynomial in u = 1/k fitted over k ≥ k₁ ∈ {20, 25, 30, 35, 40}, degree 1, 2, 3:
  15 fits. The intercept is 1/x_s and the exponent is a = −1 − a₁/a₀ for f ~ (x_s − x)^a. Settled iff the last 20 ratios
  keep one sign and the half-range (max − min)/(2R) over the 15 fits is ≤ 0.02.
- **L2, Padé.** [n/n] at 150 digits from the exact coefficients, n = 20 … 28 (poles of [n+1/n+1] and [n+2/n+2] needed).
  The estimate at n is the modulus of the nearest pole that reappears within 2 % in both neighbours, which removes
  Froissart doublets. R is the median over n, the spread is the half-range over n, settled iff at least five estimates
  exist and the half-range is ≤ 0.02.
- **Verdict:** L1 if settled, else L2 if settled, else COLLAPSED. If both are settled they must agree within 5 %.

The integrator solves the cubic for F″ at every call (the real root nearest the series' F″, three Newton steps) and runs
DOP853 at rtol 1e-13 from the series at η = ±0.01 to ±R_lo/2, R_lo the lower end of the verdict's range.

## 2. Planted truth, through the same functions

`planted_series` runs the same L1, L2 and verdict code on exact series with known singularities, with the criteria
written in the README of the raw folder before the runs of record (the thresholds come from these runs). Radii are those
of the true singularity.

| planted series | true R | L1 R (half-range) | L2 R (half-range) | verdict |
|---|---|---|---|---|
| (1 − x/R)^(−1/2), R = 3/2 | 1.5 | 1.5 (1e-14) | 1.5015 (3.5e-4) | L1, exponent −0.5 |
| (1 + x/R)^(−1/2), R = 10/19 | 0.52632 | 0.52632 (1e-14) | 0.52686 (3.5e-4) | L1, exponent −0.5 |
| (1 + x/R)^(2/5), R = 1/2 | 0.5 | 0.5 (8e-15) | 0.50188 (1.3e-3) | L1, exponent 0.4 |
| pair near the negative axis, R = 1 | 1 | ratios change sign | 1.0014 (4.9e-4) | L2 |
| pair near the positive axis, R = 0.37 | 0.37 | ratios change sign | 0.37052 (4.9e-4) | L2 |
| pair beside a real singularity, R = 0.85 (the even solution's picture) | 0.85 | ratios change sign | 0.85158 (7.3e-4) | L2 |
| real R = 10/19 under a farther pair at 0.7 | 0.52632 | 0.52639 (4.4e-3) | 0.52749 (5.8e-3) | L1 |
| seeded pseudo-random coefficients | none | ratios change sign | 2 stable estimates | COLLAPSED |

`planted_ode` takes the cubic (F F″ − 3F′²)(F″ + 1 + η)(F″ + 4F) = 0, whose exact solution is F = (1 − 19η/10)^(−1/2),
through the whole chain: the engine reproduces the binomial series through η⁶⁰, N_p = 0 through η⁵⁸, L1 and L2 give
10/19, and the integrator agrees with the closed form to 3.2e-13 on ±0.01 to ±0.2632.

## 3. Independent checks

The engine (exact recursion) and the integrator (numerical roots of the cubic) share no code, and their agreement is
`integrate`. L1 and L2 share only the coefficients; where both are settled (g = 2, 4) they agree to 0.7 % and 0.6 %.
`symmetry` computes three mirror series by the engine and compares them with the symmetry applied to the (1, g) series.
`pade_precision`: the stable estimates at 150 and at 300 digits are identical on all eight members. Shared with #167: N.
`n_printed` ties N to the printed coefficients.

Information only, no pass or fail: at an L1-settled real singularity η* the exponent of #167 for F → 0 is α = 2/(η*² +
4). At g = 2 (η* = −0.2523) α = 0.492 against the fitted 0.515 [0.080, 0.674]; at g = 4 (η* = −0.1253) α = 0.498 against
0.50 [0.45, 0.53]. They are consistent; the g = 2 fit is wide. The two settled radii are 1.009 and 1.002 times 1/(2g);
that is two points and no claim.

## 4. Controls

Each check has at least one `--mutate=` whose failing set was computed in a development run, declared in the raw README
before the runs of record, and compared in `run_02` with the failing set measured in its own process. The table is from
the output of record.

| control | what it breaks | runs | declared = measured failing checks | s |
|---|---|---|---|---|
| `n-c33` | N built with c33 = 3 instead of 2 (a wrong coefficient of N) | n_printed on 1 | n_printed | 1 |
| `ds-index` | L1 ratio c_k / c_(k-2) instead of c_k / c_(k-1) (R^2 instead of R) | planted_series,planted_ode,radius on even,1/2,2 | planted_ode, planted_series, radius | 257 |
| `ds-window` | L1 fits k >= 4..12 instead of 20..40 | planted_series,planted_ode,radius on even,1/2,2 | planted_series, radius | 255 |
| `ds-settle` | L1 settles without the sign test and the half-range | planted_series,radius on even,1/2,2 | planted_series, radius | 235 |
| `pade-scale` | Pade input c_k 2^k (radius halved) | planted_series,planted_ode,radius on even,1/2,2 | planted_ode, planted_series, radius | 267 |
| `pade-stable` | Pade accepts any nearest pole (no stability filter) | planted_series,radius on even,1/2,2 | planted_series, radius | 235 |
| `pade-double` | Pade input coefficients rounded to double precision (the 300-digit reference is not mutated) | planted_series,pade_precision on even,1/2,2 | pade_precision, planted_series | 215 |
| `even-map` | R_eta = R_z instead of sqrt(R_z) for a series in z = eta^2 | planted_series | planted_series | 91 |
| `plant-series` | planted ODE series c_7 scaled by 1.001 | planted_ode | planted_ode | 21 |
| `ode-coef` | one coefficient of the integrated ODE scaled by 1 + 1e-4 | planted_ode,integrate on even,1/2,2 | integrate, planted_ode | 167 |
| `tay-a2` | typed target a_2 = 1/12 - g^2 instead of 1/12 - g^2/2 | taylor on 1,1/2 | taylor | 64 |
| `tay-slope` | typed slope 12 j (j+2) g^3 instead of 12 j (j+1) g^3 | taylor on 1,1/2 | taylor | 64 |
| `tay-even` | typed even coefficient -21/125 instead of -22/125 | taylor on even | taylor | 53 |
| `sym-sign` | mirror targets with the sign of the F(0) = -1 images flipped | symmetry | symmetry | 20 |

14 of 14 controls fire on target. Every check has a control that fails it (`--map`): n_printed 1, planted_series 7,
planted_ode 4, taylor 3, symmetry 1, pade_precision 1, radius 5, integrate 1.

## 5. What the code proves, and what is assumed

**Proved by the code** (exact rational arithmetic): N = 0 through the order stated, for each member's truncated series.
**Numerical evidence**: every radius, exponent and spread above; the integration. The estimators' spreads show how the
estimate moves with the fit window or the order n. They do not bound the true radius: a singularity weaker than the pair
that was found, or a longer-wavelength structure beyond k = 60, would not show.

Assumed: the printed coefficients of #167 §1 (checked by `n_printed`), and that the Padé nearest stable pole is the
nearest singularity (the pole angle and modulus, not its type, are measured). The singularity types of the complex pairs
are not known; for the real ones (g = 2, 4) the exponent is consistent with #167's α.

What the radii mean for the series. The recursion defines every coefficient (the slope 12 j (j + 1) g³ is nonzero at every
order, checked here through j = 59), so N = 0 holds to all orders formally. If the series converges on |η| < R, its sum is
a real-analytic solution of N = 0 on (−R, R), by the algebra of convergent series. So a positive R turns the series from
formal into actual solutions. What
is shown here is numerical evidence for a positive R, not a proof of convergence, so existence of these solutions stays
**conditional** in the sense of #349, with the condition now carrying numerical evidence. The real-axis walk of the even
solution in [`conical_global.md`](conical_global.md) (η = 1/20 to 200, no singularity) does not conflict with the radius
0.926, which is set by complex singularities off the real axis.

Not tested: convergence beyond k = 60 (is the Padé pair stable at k = 120?); the type of the complex-pair singularities;
any member with F(0) = −1 beyond the two symmetry checks; F′(0) < 0 beyond them; whether the singularity on the negative
axis at g = 1, 2, 4 is reached by the ODE from the real side (the integrator stops at R_lo/2); #349's η₁ against R was tested in #427: at the margin 1/2, η₁ is 0.27 to 0.61 of R on every member
([`eta1_radius427.md`](eta1_radius427.md), **numerical evidence**).

*Discrepancy found in #427 (reported, the table above is not changed):* R drifts lower with the number of terms. On the L2 members
the Padé estimate from 80 coefficients is 0.6 % to 1.3 % below the one from 60 (even 0.9259 → 0.9188, g = 1/2 1.0017 → 0.9897,
g = 1 0.5245 → 0.5176). For g = 1/2 and g = 1 the 80-term value is below the stated [lo, hi]. The Padé radii of O± are 0.2 % to
2.5 % below F's; the cause is not determined.

## 6. What `conical_global.md` and `conical_closure_eta0.md` should now say

Proposed text, not applied.

**`conical_global.md`**, §1 table: after the row "solutions through η = 0" add the row "radius of the F(0) = 1 family
and the even solution | the series through η⁶⁰ (η¹²⁰) have estimated radius R = 0.371, 0.932, 1.002, 0.687, 0.524,
0.252, 0.125 (η) at F′(0) = 1/10, 1/4, 1/2, 3/4, 1, 2, 4 and 0.926 for the even solution, from a Domb–Sykes fit (g = 2,
4) or a Padé pole (the others); nearest singularity on the negative axis for g = 1, 2, 4, a complex pair for the rest |
**numerical evidence** (#375, [`conical_series_radius.md`](conical_series_radius.md))". In the row "the even solution
through F(0) = 1", append "its series has estimated radius 0.926, set by complex singularities at η = ±0.926 e^{±0.59
i}, so the real-axis walk is consistent with it (**numerical evidence**, #375)".

**`conical_closure_eta0.md`**, §5 "Not tested": replace "whether the F(0) = ±1 family and the even solution are actual
solutions (#167: the series are formal, the even one was walked from η = 1/20)" with "whether the F(0) = ±1 family and
the even solution are actual solutions (#167: the series are formal; #375: **numerical evidence** of a positive radius
for F(0) = 1 at F′(0) ∈ {1/10 … 4} and for the even solution, R between 0.125 and 1.002; not proved)". In the answer
table row "closure near 0, F(0) = ±1 families and the even solution", "whether one exists is #167's question (the series
are formal here)" becomes "whether one exists is #167's question (the series are formal here; #375 gives numerical
evidence of a positive radius)". The condition on a C^∞ solution stays. η₁ of #349 is not compared with R here.

## Reproduce

```
cd ~/Source/negative-mass-i375
~/Source/negative-mass-venv314/bin/python notes/warp/conical_series_radius.py > notes/warp/conical_series_radius_output.txt
```

About 10 minutes for the checks and 32 for the 14 controls (each control in its own process; 42 minutes in `run_02`) on
an aarch64 Raspberry Pi 5; exit 0 iff every check passes and every control fires on target. `--no-controls`,
`--only=a,b`, `--members=even,1/2`, `--control=NAME`, `--map` as in the script's docstring. The graph of the coefficient
ratios and the radii (`conical_series_radius.svg`, drawn by `graph_ratios.py` from the dumped series) is in the raw
folder with the logs, the series and the development logs:
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I375-rpi5/`.

