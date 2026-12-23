# The c = −1.5 floor of the black-universe evolution (#239)

Code [evolve_floor.py](evolve_floor.py), output [evolve_floor_output.txt](evolve_floor_output.txt). Source:
[evolution.md](evolution.md) (#217), recommended task 2.
Raw: negative-mass-raw `I239-negative-mass-sprite1`. Status words as in AGENTS.md; every number here is *numerical
evidence*. No sentence here says a result is new.

## 1. Design (written before the runs of record)

### 1.1 What is known before the design, and what was done first

Development runs, before this section was written (logs `probe/` in the raw folder, scripts not committed):

- `evolve.py check` 10 of 10; `check --mutate=vterm_sign` fires E1, E4, E5, E7 (the declared set), exit 1.
- The job c = −1.5, h = 0.01 of #217 rerun with `evolve.py` unchanged: A\*ₕ bounds and all 91 points (A, fate, T) equal
  the stored ones bit for bit (planted case P0).
- At the stored A\*ₕ (h = 0.01) the diagonal Y(t) has a **negative hump** with minimum −2.00e-5 at t = 15.0 (the
  departure level is 2e-5), then turns positive and grows at 1.1 to 1.4 per unit t. For A − A\*ₕ = ±(1e-8 … 1e-12) the
  first |Y| ≥ 2e-5 is at t = 14.9 (fate −1) or 16.6 (fate +1) whatever |A − A\*ₕ| is.
  That is the saturation of T in #217's series. Y is linear in A at t ≤ 14 (Y(A) − Y(A\*ₕ) = (A − A\*ₕ) ŷ(t), ŷ(14) =
  975 ± 5 over A − A\*ₕ = −1e-7 … +1e-7).
- The mode content of the field at A\*ₕ (least squares of Y(l) on the response ŷ(l), l ≥ −2) is α ≈ −2.0 to −2.3e-8 at t
  = 6 … 17: A\*ₕ sits about 2e-8 from the zero of the mode, which is the size of the floor. The rest of the field, Y −
  αŷ, is a static −1.2e-6 on l < −6, and from t ≈ 12 a growing part near l = 0 … 4 (1.7e-5 at t = 15, 1.4e-4 at t = 17,
  2.6e-3 at t = 19; rate 1.1 to 1.2, above W = 0.494). For t ≥ 19 Y at the diagonal is nearly the same (5e-3 at t = 20,
  8e-2 at t = 22) for every A − A\*ₕ from −1e-8 to +1e-6.
- Surface gravity at c = −1.5: κ = 0.55168. Rates to compare: W = 0.49417, 2W = 0.98834, κ = 0.55168, κ + W = 1.04585,
  2κ = 1.10336, 3W = 1.48251.

So before the hypotheses: the floor in #217's series is the first crossing of the departure level by a path Y(t; A) = (A
− A∞) ŷ(t) + ρ(t), where A∞ is the zero of the mode content and ρ(t) is the part that A cannot tune. The bisection of
the **fate** puts A\*ₕ where the path grazes −Y0, not at A∞. This is the first thing to confirm (C5). Hypotheses on the
origin of ρ:

### 1.2 Hypotheses and predicted responses

| id | hypothesis | ρ (diagonal, A = A∞) predicted to |
|---|---|---|
| H1 | roundoff: data rounding, ODE accuracy of the data, arithmetic of the kernel | not move for data perturbed at relative ε = 1e-15, 1e-13, 1e-11 (a random multiplicative noise, fixed seed, on every ray node of r, f, φ); not move in 80-bit arithmetic (H1b) nor under a reordered but equal arithmetic (H1c: bisection point and T at the floor unchanged). A positive control: ε = 1e-9, 1e-8, 1e-7 must move it, linearly in ε |
| H2 | truncation seeded by the **static defect of the scheme**: D_m = G\*(m) − scheme(G\*(m), G\*(m+1), G\*(m−1)), the one-step error of the second-order scheme on the exact member, the same in every cell of a row of static index m | vanish when the scheme is balanced (D added, λ = 1); scale as (1 − λ)^p for p = 1 (linear seed) or 2 (nonlinear); split over regions of the (t, l) plane additively (corner window, early, late; horizon side, near, far side) and so name where it is made |
| H3 | a second mode that A cannot tune: a linear growing mode of the discrete double-null system with rate 2κ, κ + W, 2W, 3W or another, not in #212's master equation (the #232 question) | have the same rate and shape at every h and be independent of the nonlinearity: ρ(λ) for λ = 0.5, 1.5 scales as the seed (p = 1) and the quadratic part, Q = [Y(A∞ + a) + Y(A∞ − a)]/2 − Y(A∞), stays < 5 % of ρ |
| H4 | a quadratic response to a seed (second order in the field, the gauge part of the mode is 10 to 20 times Y) | p = 2 in the λ scaling, Q ≈ ρ (not small) |
| H5 | the corner of the two rays, the throat or the edge of the domain | region masks (H2) put the share in the corner window, near l = −1.6 (throat at ρ = 0), or at large l; the x-domain (X = 22 against 50) cannot matter by the domain of dependence (C1) |
| H0 | (definition, not a cause) the floor of #217 is the grazing of the departure level by Y_b(t) = (A\*ₕ − A∞) ŷ + ρ; the series T saturates at the two crossing times | reproduce the stored T at all |A − A\*ₕ| = 10^−e, e = 7.5 … 11.5, to 0.1 from ŷ and ρ (C5), and move with the level Y0 as the model says (C6) |

Not tested: a constraint-violating mode (no constraint monitor in `evolve.py`; `dev_76` of #217 reports the constraints
at truncation level while Y grows); the potential term's own roundoff beyond what H1 perturbs.

### 1.3 Definitions

- Family and extraction as in `evolve.py` (`extract_mode`, `mode_rays`, Y0 = 2e-5, Y_ext = 2e-4, tmin 6); the run
  rectangle for the snapshot runs is X = 22 (N = X/h), extraction X0 = X + 25. The diagonal at t ≤ 26 depends only on
  the data on the rays up to x = t/√2 ≤ 18.4, so X = 22 gives the same Y as X = 50 (C1). The runs of the series (T up to
  55) use X = 50.
- A_r = A\*ₕ of #217 at that h (stored in `I217-mac/runs`; h = 0.01 is the rerun).
- **Response** ŷ(l, t) = [Y(A_r + d) − Y(A_r − d)]/(2d), d = 1e-9, same variant and same data. **Mode content** α̂ = Σ ŷ
  Y / Σ ŷ² over the cells l ∈ [4, 12] of the row at t = 12 (Y at A_r). **A∞** = A_r − α̂, then one refinement with the
  same ŷ (|α̂₂| ≤ 0.05 |α̂₁| is required, else reported).
- **ρ(t)** = Y_diag(t; A∞). **T_res** = first t with |ρ| ≥ 2e-5. **Rate** r = ln(ρ(t₂)/ρ(t₁))/(t₂ − t₁) over [15, 17]
  and [17, 19].
- The balanced scheme: after the corrector iterations of the cell, out = scheme(S, E, W) + λ D_m(cell), m = i − j (the
  static index of S, same as `Static`'s index), D from the exact member nodes on the rays of the data used (the member
  only, not the family part, not the noise). λ = 0 equals `evolve.row_step` bit for bit (C3).
- Noise: ray data U → U (1 + ε ξ), ξ standard normal, seed 239, independently per node and field, the corner node shared
  by the two rays; ε is relative.
- 80-bit run (H1b): the numpy anti-diagonal kernel of `evolve.run_grid` in `np.longdouble` (x86 80-bit), constants √2
  kept in `np.longdouble`, data nodes from the double data (their rounding stays, so the run tests the arithmetic of the
  kernel, not the data).
- The floor as in #217: the largest |A − A\*| below the window [1e-7, 1e-5] at which T leaves the window's log law by
  more than 0.25 (`evolve.py` `floors` convention).

### 1.4 Runs, grids, pass rules (every rule can fail; the mutation that fires it is named)

All at c = −1.5, ρ_c = 1, h = 0.01 unless stated; h = 0.02, 0.005 (and 0.0025 if time) for T5.

| id | what | pass rule | mutation that must fire it |
|---|---|---|---|
| C0 | the planted case: the job of #217 at h = 0.01 with `evolve.py` unchanged; `check`; one mutation | A\*ₕ bounds and 91 points equal; `check` 10 of 10; `vterm_sign` fires its declared set (done, see 1.1) | `vterm_sign` (done) |
| C1 | domain: Y_diag(t ≤ 26) at A_r, X = 22 against X = 50 | bitwise equal | `xedge` (X = 12 changes the late rows: must differ) |
| C2 | balanced scheme, λ = 1, exact member, A = 0, no noise, t ≤ 26 | max abs(Y_diag) ≤ 1e-11 (the standard scheme: ≥ 1e-6, reported) | `defect_sign` (−D) and `lam_off` (λ ignored) |
| C3 | the same code with λ = 0 equals `evolve.evolve_dep` | Y_diag(t ≤ 26) at A_r equal bit for bit | |
| C4 | planted truth for the estimator: the balanced scheme at A = +3e-8, −3e-8 has A∞ = 0 | α̂ = A within 2 % and abs(ρ(15)) ≤ 1e-3 abs(αŷ(15)) | `yhat_scale` (ŷ × 1.1) |
| C5 | H0: the model T(A) = first |ρ(t) + (A − A∞) ŷ_diag(t)| ≥ 2e-5 against the stored 91 points, e = 7.5 … 11.5 (both sides) | max abs ΔT ≤ 0.10; the saturated values 14.96 and 16.60 | `yhat_scale` |
| C6 | H0: the same model at Y0 = 1e-5 and 4e-5, A = A∞ ± 1e-10, against direct runs | abs ΔT ≤ 0.10 | `yhat_scale` |
| T1 | H2: balanced scheme (λ = 1): the series of #217 (bisection of the fate to 1e-14 from the bracket ±1e-4, A\* ∓ 10^−e, e = 5 … 11.5 step 0.25, X = 50, h = 0.01, family from the standard extraction) | **floor moves**: T follows the window's log law to e = 11.5 (floor "none"), A\* at least 10 times smaller than the standard (−7.04e-7) in magnitude | |
| T2 | H2/H3/H4: λ ∈ {0, 0.5, 1, 1.5, 2}: A∞(λ), ρ(0, t), t = 9, 12, 15 | A∞(λ) and ρ(12), ρ(15) ∝ (1 − λ)^p, p from λ = 0.5, 1.5 against λ = 0; p = 1 within 0.15 predicts a linear seed, p = 2 within 0.15 a quadratic one | `lam_off` |
| T3 | H5: λ = 1 in one region only: t < 3, 3 ≤ t < 9, t ≥ 9; l < −3, |l| ≤ 3, l > 3 | the three t-regions add to the total ρ(12), ρ(15) within 15 %, and so do the l-regions; report shares | `lam_off` |
| T4 | H1a: K0 at A∞ with noise ε = 1e-15, 1e-13, 1e-11, 1e-9, 1e-8, 1e-7 | relative change of ρ(15): ≤ 2 % at the first three; the changes at 1e-9, 1e-8, 1e-7 (absolute) scale with log-log slope in [0.75, 1.25]; the extrapolated change at 1.1e-16 is reported | `noise_dead` (ε set to 0 silently: the control at 1e-7 must move ρ by ≥ 3 % and does not) |
| T5 | H1b: 80-bit kernel against the double numpy kernel (h = 0.02 and 0.01, t ≤ 26) at A∞ | ρ(12), ρ(15) within 2 % | `ld_as_double` (the 80-bit routine in double: the static balanced test C2' must then differ from the 80-bit one by less than 2: it must show an improvement of ≥ 100 in max abs(Y_diag) of the balanced static run) |
| T6 | H1c: the standard scheme with reassociated sums (`reorder`): bisection and series of #217 at h = 0.01 | A\* equal to the stored within 1e-12 abs, T at e = 9 … 11.5 equal within 0.05 | `reorder_big` (reassociation with a 1e-8 relative factor: must fire) |
| T7 | H1d: the balanced scheme, A = 0, noise ε: the departure time of Y_diag (first |Y| ≥ 2e-5), ε = 1e-13, 1e-11, 1e-9, 1e-7, X = 50 | T(ε) falls by ln(10)/W = 4.66 per decade, within 15 % (the mode seed's growth) | `noise_dead` |
| T8 | h scaling at the standard scheme: h = 0.02, 0.01, 0.005 (0.0025 if time): A∞, ρ(9), ρ(12), ρ(15), T_res, rates | ρ(9), ρ(12) ∝ h^p, p reported against 2 (static defect order) ; T_res shift per halving reported against the one of #217's series (1.7 to 2.0) | |
| T9 | H3/H4: A∞ ± a, a = 3e-8: Q(t = 15, 17) | Q/ρ ≤ 0.05 (linear) | |

The decision rules: the floor is **attributed to a named term** if T1 holds (the floor leaves when the defect is
balanced), T2's p is within 0.15 of 1 or 2 (a mutation that scales the term moves ρ as predicted), and T3 names regions
that add up. The floor is **attributed to roundoff** only if T4 or T5 or T6 move it. If T1 fails and T4, T5, T6 do not
move it, the hypotheses H1 and H2 are ruled out with the margins reported (ε = 1e-11 is 1e5 times the double roundoff).

### 1.5 Mutations (each run once, exit status 1, the check named above fires)

`xedge`, `defect_sign`, `lam_off`, `yhat_scale`, `noise_dead`, `ld_as_double`, `reorder_big`; run as `python
evolve_floor.py check --mutate=NAME`.

### 1.6 Limits declared now

- The family's δ̂ is from the standard extraction in every variant (the balanced scheme cannot extract before t ≈ 50);
  it carries the standard scheme's non-mode content at about 1 % of the mode, multiplied by A.
- Y is linear in A only up to t ≈ 16; the estimators use t ≤ 15.
- The 80-bit run does not reduce the rounding of the data.

### 1.7 Amendments (after the first runs; every one is listed, none loosens a threshold to make a result pass)

| id | change | reason |
|---|---|---|
| A1 | the 80-bit kernel keeps the double values of √2, K and c (the same equations), only the arithmetic is 80-bit | constants in 80-bit would put a 1e-16 inconsistency into the static member and reseed what the run is meant to test |
| A2 | T1 has no bisection: A\* = 0 exactly, the fates at ±1e-4 are checked and A = 0 never departs (to t = 70) | the balanced scheme keeps the exact member bit for bit (C2: 0.0); the bisection raised "no departure at A = 0.0" at its first midpoint (`RuntimeError: no departure at A = 0.0`; the log of that first attempt was overwritten by the rerun) |
| A3 | A∞ is refined until the mode content left, \|α\|, is below 2e-11 (the design had one refinement and a report of α₂) | with one refinement α₂ = −2.4e-9 at λ = 1, which is a mode of 3.7e-6 at t = 15 and passes for a residual; the first T2, T3 logs are kept in `runs/v1`; T4, T5, T8, T9 ran with one refinement and need no more (α left 2.2e-12 … 1.6e-11, below 2e-11) |
| A4 | C2 passes at 1e-9 (design: 1e-11) | set before the first C2 run, to allow the growth of roundoff by e^{Wt} to t = 26; observed 0.0 |
| A5 | C5, C8, C9 as coded here, not as in 1.4: C5 anchors the path at A\* (not at A∞) and adds the grazing margin; C8 compares the 80-bit and double standard schemes; C9 uses the A-equivalent \|dY/ŷ\| ≤ 1e-12; C6 uses A\* ∓ 5e-9; the checks are numbered C1 to C9 (C7: the noise control, C8: the 80-bit control, C9: the reassociation) | development runs of the checks themselves showed: a path anchored at A∞ cannot resolve a grazing to 1e-6 (C5 failed), the balanced static test is 0 against 0 in double and 80-bit (C8 could not fail), the relative change of Y fails at zero crossings (C9) |
| A6 | runs added after the first results: T10 (components of D), T3 finer windows, T11 (even part, K₂), T12 (estimator sensitivity), T13 (K₂(t)), T14 (family level), T15 (fixed t_s), T16 (grazing at every h), T17 (size of D); T2 on 8 values of λ; T1 at h = 0.005; T2b is post hoc | the λ scaling at t = 15 was quadratic and not linear; the quadratic response needed its own measurement; T15's prediction was written before its run (`runs/T15_prediction.txt`) |
| A7 | the declared sets of the mutations were computed in development before the runs of record: `defect_sign` fires C2, C4, C8; `lam_off` C2, C4; `yhat_scale` C4, C5, C6 (the design's lists were shorter) | the mutated routines are used by those checks |

## 2. Results

Runs: c = −1.5, ρ_c = 1, h = 0.01 unless stated, nice 10, one thread per process, at most 4 processes, x86_64, Python
3.14.4, numpy 2.5.4, scipy 1.18.1, numba 0.68.1.
Each result is in `evolve_floor_output.txt` (from the raw folder `I239-negative-mass-sprite1`, `runs/` and `post/`).

### 2.1 The planted case and the checks (P0, C1 to C9)

P0: the job of #217 (h = 0.01) rerun with `evolve.py` unchanged gives A\*ₕ bounds and all 91 points (A, fate, T) equal
to the stored ones bit for bit
(this machine is x86_64, the stored run was on a Mac). `evolve.py check` 10 of 10; `check --mutate=vterm_sign` fires E1,
E4, E5, E7 as declared, exit 1.
`evolve_floor.py check` 9 of 9; each of the seven mutations fires exactly its declared set (exit 1).

| id | what | result |
|---|---|---|
| C1 | Y_diag(t ≤ 26) with X = 22 and X = 50 | 1839 rows, bitwise equal |
| C2 | balanced scheme, exact member, A = 0 | Y_diag changes by 0.0 over t ≤ 26 (the standard scheme: 0.39) |
| C3 | λ = 0 against `evolve.evolve_dep` | 1660 rows, bitwise equal |
| C4 | planted: balanced scheme at A = ±3e-8, A∞ must be 0 | α̂ = A to 1.4e-4; ρ(15) 7e-9 against α ŷ(15) = 4.9e-5 |
| C5 | the path at the stored A\* grazes −Y0; the path model Y(A\*) + (A − A\*) ŷ gives the stored T | min Y = −2.000003e-05 (margin −1.6e-6); 34 points e = 7.5 … 11.5, max abs dT 0.000 |
| C6 | the same model at Y0 = 1e-5, 4e-5, A\* ∓ 5e-9, against direct runs | max abs dT 0.000 (T = 12.325, 13.555, 16.963, 16.638) |
| C7 | control: noise 1e-7 moves ρ(15) | by 86 % |
| C8 | 80-bit differs from double numpy at roundoff | max abs dG 1.8e-10 (h = 0.02, X = 14); balanced static data stay at the static nodes: 0.0 in both |
| C9 | reassociated sums move Y_diag(t ∈ [6, 15]) at A\* | A-equivalent \|dY/ŷ\| ≤ 1.5e-14 (bar 1e-12) |

### 2.2 What the floor of #217 is: a grazing of the departure level (H0)

At the stored A\*ₕ the diagonal Y(t) dips to −Y0 and no further (T16), at every h:

| h | min Y(t) | margin (Y0 − \|min\|)/Y0 | crossing of −Y0 | stored T at e = 11.5, side −1 | crossing of +Y0 | stored T, side +1 |
|---|---|---|---|---|---|---|
| 0.02 | −2.000000e-05 | +5.9e-8 | 13.308 | 13.308 | 14.835 | 14.835 |
| 0.01 | −2.000003e-05 | −1.6e-6 | 14.984 | 14.955 | 16.596 | 16.596 |
| 0.005 | −2.000010e-05 | −5.0e-6 | 16.840 | 16.797 | 18.480 | 18.480 |
| 0.0025 | −1.999962e-05 | +1.9e-5 | 18.790 | 18.715 | 20.444 | 20.441 |

So the bisection of the fate does not find the zero of the mode. It finds the A at which the first excursion of Y
(negative) just touches −Y0, and below that |A − A\*| the series
has nothing left to tune: T saturates at the two crossing times of one path, Y(t; A\*), on the two sides. That is the
floor of #217's table (T at e = 11.5: 14.96 and 16.60 at h = 0.01).
The path is linear in A to t ≈ 16 (C5, C6). The mode content of the data at A\*ₕ is α = A\*ₕ − A∞, with A∞ the zero of
the mode (Sec. 1.3):

| h | A\*ₕ | A∞ | α = A\*ₕ − A∞ | ρ(t) at A∞ crosses Y0 at T_res |
|---|---|---|---|---|
| 0.02 | −2.8542e-06 | −2.7921e-06 | −6.2e-08 | 13.22 |
| 0.01 | −7.0411e-07 | −6.8169e-07 | −2.24e-08 | 15.27 |
| 0.005 | −1.7726e-07 | −1.6877e-07 | −8.5e-09 | 17.23 |
| 0.0025 | −4.5229e-08 | −4.2012e-08 | −3.2e-09 | 19.24 |

α is the size of the floor in |A − A\*|, and it falls by 2.8, 2.6, 2.6 per halving of h (about h^1.4). That is the
"h^1.3" of #217: α ŷ(t_g) ≈ Y0, so α ∝ e^{−W t_g}, and the grazing time t_g rises by
1.8 to 2.0 per halving (e^{−0.494 × 1.85} = 0.40, 1/2.5). The seed itself is ρ(t), the path at A∞, which A cannot tune.
It is not a mode of rate W: it grows at 1.14 to 1.2 per unit t,
is h² at early times (ρ(9) falls by 3.94, 3.99, 3.99 per halving, exponent 1.98, 2.00, 2.00), and its late amplitude
falls faster (ρ(15): 8.4, 9.7, 12.8; ρ(19): 9.6, 9.5, 10.2).
T_res rises by 2.04, 1.96, 2.01 per halving, so a time of 1.96 over a rate of 1.15 is an amplitude ratio of 9.5 per
halving (h^3.3) in place of the 2.5 that rate W would give.

(Estimator: A∞ is defined to ±3.5e-9, a spread of 0.21 of the floor, over the window and the time of the fit (T12).
ρ(17) and ρ(19) are stable to 1.4 %, ρ(15) to ±20 %, ρ(12) to ±60 %.)

### 2.3 H1, roundoff: ruled out, with margins

| test | change | result |
|---|---|---|
| T4 noise on the data at A∞ (relative, normal, seed 239) | ρ(15): ε = 1e-15, 1e-13, 1e-11 | −2.7e-6, −3.1e-6, −8.8e-5 (the first two are the change of the bit pattern of the arithmetic, 4e-11 absolute) |
| | ε = 1e-9, 1e-8, 1e-7 | −8.6e-3, −8.6e-2, −8.6e-1: linear in ε, log-log slope 1.000; T_res 15.27, 15.32, 15.75 |
| | extrapolated to ε = 1.1e-16 | 9.4e-10 of ρ(15) |
| T5 80-bit against double numpy kernel at A∞ | ρ(9, 12, 15), h = 0.02 and 0.01 | ≤ 6.3e-6 relative |
| T6 reassociated sums, bisection and series at h = 0.01 | A\*ₕ, T at e = 9 … 11.5 | \|dA\*\| 5.8e-15; max abs dT 0.00 (22 points); fates equal; floors 5.6e-8, 5.6e-8 as stored |
| C9 | A-equivalent of one change of arithmetic | 1.5e-14, against the floor 2.2e-8 (1.5e6 times smaller) |
| T7 balanced member (A = 0), noise ε, departure of Y at 2e-5 | T = 37.92, 33.93, 24.93, 15.20 at ε = 1e-13, 1e-11, 1e-9, 1e-7 | per decade 1.99 (1e-13 to 1e-11), 4.50, 4.86; predicted ln(10)/W = 4.66 |

The floor moves with data perturbed at 1e-8 and above, linearly in ε, as a seed ∝ ε predicts. Below 1e-11 it does not
(margin 1e5 to the double roundoff 1.1e-16).
In the balanced scheme the departure time follows the mode's law (4.50 and 4.86 per decade, −3.4 % and +4.3 % from 4.66)
until ε = 1e-13, where it sits at T = 37.9 and not the 43 the law gives:
that is the roundoff of the arithmetic, which limits a double run of this family to T ≈ 38 (|A − A\*| ≈ 1.4e-13 on the
balanced series), 5 orders in |A − A\*| and about 20 in T beyond the floor.
The declared rule of T7 (every pair within 15 % of 4.66) is **not met** for the first pair, for that reason.

### 2.4 Attribution: the static defect of the scheme (H2)

The term. For the exact member on the rays, the one-step defect of the second-order predictor–corrector cell, D_m =
G\*(m) − scheme(G\*(m), G\*(m+1), G\*(m−1)), a function of the static index m = l √2/h only.
D = 5.0e-3 h⁴ (r), 8.9e-3 h⁴ (f), 3.6e-3 h⁴ (φ) at its maximum (ratio 16.00 per halving at h = 0.02 … 0.005), at l =
−0.25, −0.47, −1.43, that is, at the throat (T17).
The scheme with λ D added in every cell (after the corrector steps) is exactly static at λ = 1 (C2) and equals
`evolve.py`'s kernel at λ = 0 (C3).

| test | result |
|---|---|
| T1 λ = 1, series of #217 about A\* = 0, h = 0.01 | no floor to \|A − A\*\| = 3.2e-12, T(e = 11.5) = 31.63, 31.80 (standard 14.96, 16.60), slope 2.0256 ± 0.0007 (1/W = 2.0236) |
| T1b the same at h = 0.005 | no floor, T(11.5) = 31.81, 31.63, slope 2.0237 ± 0.0003 |
| T2 λ scan | below |
| T3 λ = 1 in one region only | below |
| T10 λ = 1 in one field only | A∞ moves by +60.7 % (r), +71.6 % (f), −25.9 % (φ) of the whole shift 7.04e-7: sum 106 % |

T2 (A∞(λ) is the zero of the mode content, h = 0.01):

| λ | A∞ | A∞/A∞(0) | ρ(9) | ρ(12) | ρ(15) | ρ(15)/ρ₀(15) | T_res |
|---|---|---|---|---|---|---|---|
| 0 | −6.8169e-07 | 1.0000 | +9.74e-07 | +1.64e-06 | +1.507e-05 | 1.0000 | 15.27 |
| 0.25 | −5.1122e-07 | 0.7499 | +7.30e-07 | +1.14e-06 | +8.24e-06 | 0.5463 | 15.80 |
| 0.5 | −3.4079e-07 | 0.4999 | +4.86e-07 | +6.91e-07 | +3.45e-06 | 0.2289 | 16.55 |
| 0.75 | −1.7039e-07 | 0.2500 | +2.42e-07 | +3.10e-07 | +7.04e-07 | 0.0467 | 17.83 |
| 1 | −1.6e-11 | 0.0000 | −1.4e-09 | −6.1e-09 | −2.7e-08 | −0.0018 | none to t = 26 |
| 1.25 | +1.7035e-07 | −0.2499 | −2.42e-07 | −2.48e-07 | +1.29e-06 | 0.0856 | 17.59 |
| 1.5 | +3.4068e-07 | −0.4998 | −4.84e-07 | −4.31e-07 | +4.57e-06 | 0.3032 | 16.36 |
| 2 | +6.8126e-07 | −0.9994 | −9.66e-07 | −6.02e-07 | +1.703e-05 | 1.1294 | 15.15 |

- A∞ is linear in 1 − λ to 0.1 %: the mode seed is the first-order response to D.
- ρ at λ = 1 (−2.7e-8 at t = 15, rate 0.496) is the mode content left by the estimator (|α| = 1.6e-11), not a residual
  of another kind.
- ρ(9) is linear in u = 1 − λ (least squares in u, u², u³: 9.70e-7 u + 3.8e-9 u² + 3.6e-10 u³), ρ(15) is quadratic
  (−1.2e-6 u + 1.605e-5 u² + 2.0e-7 u³): ρ(15) has the same sign for λ above and below 1.
  The declared rule of T2 (exponent p within 0.15 of 1 or 2 from λ = 0.5, 1.5 at t = 12, 15) is **not met**: p = 1.25,
  1.93 (t = 12), 2.13, 1.72 (t = 15), because ρ mixes a first-order and a second-order part.
- The time T_res moves as the quadratic law −(2/r) ln\|1 − λ\| predicts, r = 1.139 the rate of ρ at λ = 0: observed
  +0.54, +1.29, +2.56 (λ = 0.25, 0.5, 0.75), +2.32, +1.09, −0.11 (λ = 1.25, 1.5, 2),
  predicted +0.51, +1.22, +2.43, +2.43, +1.22, 0.00; largest difference 0.13 (the check T2b was declared after seeing
  the scan).

T3 (balanced only inside a region; the shift of A∞ is the share of the mode seed made there):

| region | share of the mode seed | ρ(15) |
|---|---|---|
| t < 0.3 | 5.9 % | +1.41e-05 |
| 0.3 ≤ t < 1 | 21.8 % | +9.1e-06 |
| 1 ≤ t < 3 | 49.7 % | +2.7e-06 |
| t < 3 | 71.0 % | −6.5e-07 |
| 3 ≤ t < 9 | 30.6 % | +8.5e-06 |
| t ≥ 9 | 4.8 % | +1.50e-05 |
| l < −3 | 2.5 % | +1.70e-05 |
| \|l\| ≤ 3 | 99.6 % | −3.7e-06 (mode content left, estimator window l ∈ [4, 12] sees the defect at l > 3) |
| l > 3 | 4.3 % | +1.68e-05 |

The mode seed adds: three t-regions 106.4 %, three l-regions 106.4 %, five finer t-windows 112.8 % of the total (rules
met within 15 %). ρ(15) does not add (the three t-regions remove 149 % of it, **not met** as declared): it is second
order.
So H5 is answered: the corner (t < 0.3) makes 6 %, the horizon side (l < −3) 2.5 %, the far side (l > 3) 4.3 %. The seed
is made at the throat, |l| ≤ 3, mostly by t < 9, where D is and where the mode is not yet large.

### 2.5 What ρ is: a second-order response (H4 and not H3)

- T9: about A∞ the curvature is small: Q = [Y(A∞ + a) + Y(A∞ − a)]/2 − Y(A∞) is 1.1e-3 to 4.8e-3 of ρ at t = 12 … 17 (a
  = 3e-8). ρ is not a mode that a different A would cancel.
- T11: in the balanced scheme (no defect) the even part of Y in the family amplitude is exactly quadratic: S(a) = K₂ a²,
  K₂(15) = 6.785e7, 6.812e7, 6.814e7, 6.817e7 for a = 3e-8, 1e-7, 3e-7, 6.8e-7 (spread 4.6e-3). K₂(12, 15, 17) = 2.01e6,
  6.81e7, 6.97e8.
  d ln K₂/dt falls from 1.23 (t = 9) to 1.15 (t = 18). Fits of ln K₂ over t = 9 … 18 (rms): e^{rt} 0.024, t^q e^{2Wt}
  0.019 (q = 2.46), t^q e^{rt} 0.0008 (r = 1.07, q = 1.39); with the rate fixed and q free, rms 0.024 (2W), 0.009 (κ +
  W), 0.0095 (2κ).
  The asymptotic rate is not identified: 3W is excluded, 2W is 2.5 times worse, κ + W = 1.046 and 2κ = 1.103 are not
  separated.
- T8: ρ(15) = 0.41, 0.48, 0.49, 0.40 × K₂ A∞² at h = 0.02, 0.01, 0.005, 0.0025 (K₂ = 3.96e7, 6.81e7, 1.109e8, 1.720e8).
  So at t = 15, ρ is K₂ A∞² to a factor 0.4 to 0.5; the cross terms between the defect and the amplitude are of the same
  size
  and of the other sign. At λ ≠ 0, with the K₂ of h = 0.01, the same ratio is 0.46 (λ = 0.25), 0.44 (0.5), 0.36 (0.75).
- T14: at fixed h = 0.01 the family's extraction level Y_ext (its time t_s) changes ρ, not A∞:

| Y_ext | t_s | A∞ | K₂(15) | ρ(15) | ρ(19) | T_res |
|---|---|---|---|---|---|---|
| 5e-5 | 8.68 | −6.979e-07 | 3.93e7 | +6.79e-06 | +6.86e-04 | 15.97 |
| 1e-4 | 10.10 | −6.882e-07 | 5.23e7 | +1.04e-05 | +1.02e-03 | 15.59 |
| 2e-4 | 11.51 | −6.817e-07 | 6.81e7 | +1.51e-05 | +1.47e-03 | 15.27 |
| 5e-4 | 13.38 | −6.754e-07 | 9.40e7 | +2.32e-05 | +2.27e-03 | 14.87 |
| 1e-3 | 14.78 | −6.696e-07 | 1.17e8 | +3.05e-05 | +3.01e-03 | 14.63 |

  A∞ varies by 2 % (log-log slope −0.013); K₂(15) ∝ Y_ext^0.36, ρ(15) ∝ Y_ext^0.50. The data δ̂ extracted later carries
  more far-field gauge content (max\|δ̂_r\| = 4.8, 6.5, 8.5 in units of the corner Y at t_s = 8.7, 11.5, 14.8), and K₂
  follows its square.
  In #217's own families t_s rises with falling h (8.7, 11.5, 14.3, 17.1 at h = 0.02 … 0.0025), which is why K₂ rises
  (3.96e7 … 1.72e8) while A∞ ∝ h².
- T15 (prediction written before the run): at h = 0.005 with the family extracted at the t_s of h = 0.01 (Y_ext = 5e-5,
  t_s = 11.512): K₂(15) = 6.854e7 (predicted 6.8e7 ± 15 %: 0.7 % from the h = 0.01 value),
  ρ(15) = 7.19e-7, 0.0477 of the h = 0.01 value (predicted 0.0625 ± 30 %), T_res = 17.82 (predicted 17.7 ± 0.3). Met. At
  a fixed family shape K₂ does not depend on h and ρ(15) ∝ h^4.4 between 0.01 and 0.005.

### 2.6 Hypotheses

| id | verdict | by what |
|---|---|---|
| H1 roundoff | ruled out as the cause of the floor; it limits a double run to T ≈ 38 | 2.3: ρ(15) moves 3e-6 under a change of the arithmetic, ≤ 9e-5 for noise ≤ 1e-11, 6e-6 in 80-bit; the floor is 1.5e6 times above the A-equivalent of a change of arithmetic |
| H2 static defect | **the named term** | balanced scheme: no floor (T1, T1b), A\* from −7.0e-7 to 0; scaled by λ: ρ(15) ∝ u², T_res follows the law to 0.13; made at \|l\| ≤ 3 (99.6 % of the mode seed), 71 % at t < 3, 5.9 % at t < 0.3 |
| H3 second linear mode | not supported | ρ scales as u² and not u at t = 15; K₂ of the exact balanced scheme grows at the same rate (1.15 to 1.23); no separate rate is needed; the asymptotic rate 1.05 to 1.10 is not identified |
| H4 second-order response | supported | T9, T11 (K₂ a² to 0.5 %), T8, T15 |
| H5 special point | corner, throat wall, edge: not the place of the seed | 2.4: corner 5.9 %, l < −3 2.5 %, l > 3 4.3 %; the seed is at the throat; C1: the domain edge cannot matter |
| H0 grazing | confirmed | C5, C6, T16 |

## 3. Acceptance of #239

| criterion | verdict | numbers |
|---|---|---|
| a run in extended precision, or with data perturbed at a declared level, moves the floor as a stated hypothesis predicts | 80-bit: does not move it (predicted by H2, ruled against H1). Noise: moves it above 1e-9, linearly | 80-bit 6e-6 relative; noise ε = 1e-9, 1e-8, 1e-7: −0.9 %, −8.6 %, −86 % of ρ(15), slope 1.000; none at ≤ 1e-11 |
| or the floor is attributed to a named term, with a mutation that moves it | **met** | the static defect D of the scheme at the throat; scaled by λ: A∞ ∝ 1 − λ to 0.1 %, T_res +0.54, +1.29, +2.56 against +0.51, +1.22, +2.43; λ = 1: no floor to 3.2e-12 at h = 0.01 and 0.005, T(e = 11.5) 14.96/16.60 → 31.63/31.80 |
| the h exponent explained by a named term | met | α ∝ e^{−W t_g}, t_g + 1.85 per halving; ρ = second order in A∞ ∝ h² with K₂ ∝ t_s-dependent family size and growth rate 1.15; T_res +2.04, +1.96, +2.01 per halving |

## 4. What failed or disagrees

- T2's exponent rule is not met by the letter (p = 1.25, 1.93, 2.13, 1.72); ρ has a first-order and a second-order part.
- T3d: the removed ρ(15) of the three t-regions adds to 149 %, not 100 % (second order).
- T7: at ε = 1e-13 the departure sits on the roundoff floor of the arithmetic (T = 37.9), so the declared fall of 4.66
  per decade is met for 1e-11 … 1e-7 only.
- T16: the crossing of −Y0 at the stored A\* differs from the stored saturated T by up to 0.074 at h = 0.0025 (rule
  0.05; 0.028 and 0.042 at 0.01, 0.005): the series point at e = 11.5 is 3e-12 away from A\*.
- The first T2 and T3 runs (one refinement of A∞) were replaced after A3; the logs are in `runs/v1`.
- ρ(15)/(K₂ A∞²) = 0.36 to 0.58 across h, λ and Y_ext: the cross terms are not modelled.
- The estimator: ±3.5e-9 on A∞, ±20 % on ρ(15), ±60 % on ρ(12) (T12).
- At h = 0.0025 the defect D_f is roundoff-limited (6e-13 at l = −6.4, ratio 8.9 per halving); no balanced run was made
  there.
- The balanced runs use δ̂ from the standard extraction (1.6); a balanced extraction would depart at t ≈ 50.

## 5. What this does not show

- It does not identify the rate of the second-order response (1.05 to 1.10 asymptotically, between κ + W and 2κ) or the
  factor 0.4 to 0.5 between ρ and K₂ A∞².
- It does not show that the floor is absent for a family not through the member, nor that K₂ can be made small by
  another δ̂: only that it depends on δ̂ (T14, T15) and not on h at fixed shape.
- One member (c = −1.5, ρ_c = 1, one potential), D = 4, X = 22 for the snapshots; the series at X = 50. The control c =
  −1 and c = −0.3 were not run.
- A balanced scheme is a tool for the exact static member only. It is not a general method, and the lifetime slope in a
  balanced run is not the quantity of #217 (A\* = 0 by construction).

## 6. Recommended follow-ups

1. **Run the lifetime series of #217 with the balanced scheme at c = −0.3 and c = −1** (cost: one `series` job each at h
   = 0.01, 0.005): the window then reaches T ≈ 32 (floor of the balanced scheme 1.4e-13, T ≈ 38) in place of 15 to 20.
   At c = −1 this extends the data of #232 to later T.
2. **Fix the family shape across h** (extract once at the finest h and use the same δ̂, or use the same t_s) and rerun
   the slope fits of #217 at c = −1.5: the floor then moves by h⁴ and not h^3.3, and the family dependence found here (ρ
   ∝ Y_ext^0.5) is separated from the h dependence. This is the family-independence question of #240, from the floor's
   side.
3. **The rate of the second-order response** (κ + W against 2κ): K₂(t) at a fixed family, h = 0.0025, t up to 30,
   balanced scheme, with a second member (c = −1.1, κ and W differ more) to see which rate follows.
4. **Why ρ(15) = 0.4 to 0.5 K₂ A∞²**: the defect × amplitude cross term from a two-parameter grid in (λ, A) at t = 15,
   17.

## 7. Files and reproduction

`evolve_floor.py` (this directory, `~/venv/bin/python`, from `notes/black_universe`), `evolve_floor_output.txt`, this
note; raw `I239-negative-mass-sprite1` (`runs/`, `post/`, `probe/`, `scripts/`, `DESIGN.md`).

The stored jobs of #217 are read from `FLOOR_STORED` (default: `../../../negative-mass-raw/I217-mac/runs`, then the copy on the machine of record); the extracted families are cached in `FLOOR_CACHE`
(default: the temporary directory).

```
python evolve_floor.py check                                  # C1 to C9, 40 s
python evolve_floor.py check --mutate=defect_sign             # a mutation; must fire C2, C4, C8
python evolve_floor.py est --h=0.01 --lam=0.5                 # T2: A_inf and rho(t) with half of D balanced
python evolve_floor.py series --h=0.01 --variant=bal --out=DIR   # T1: no floor
python evolve_floor.py even --h=0.01 --lam=1 --a=3e-8,3e-7    # T11: K2
python evolve_floor.py post --raw=I239-negative-mass-sprite1  # every table and the rules; exit 1 if a rule is not met
```

## Coordinator's review (#239)

- **Scope.** The branch adds this note, `evolve_floor.py` and its output, and one pointer line at the end of `evolution.md`'s
  recommended task 2, as the task allowed. `evolve.py`, `evolve_potential.py` and `dn.py` are unchanged; C3 shows λ = 0
  equals #217's kernel bit for bit. The design was saved at 22:32 UTC, before the first run of record at 22:43, but after
  four development probes, which §1.1 lists. The amendments of §1.7 are disclosed. The quadratic law for T_res against λ was
  written after the scan and is not a prediction; the h^4.4 law at fixed t_s was written before its run.
- **Rerun on the Mac** (`FLOOR_STORED` set to the raw clone's `I217-mac/runs`, `OMP_NUM_THREADS=1`, nice 10): `check` passes
  8 of 9 in 96 s, each with the stored value (C9 7.9e-15 against 1.5e-14). C8 fails because `np.longdouble` is float64 on
  Apple arm64, so its 80-bit control cannot run there; that is the platform, not the result. `check --mutate=defect_sign`
  fires exactly its declared C2, C4 and C8. Raw: `I239-negative-mass-sprite1/mac_review`.
- **Reading.** The issue's second acceptance route is met: the floor is attributed to the scheme's static defect D, and the
  mutation λD moves it, removing it at λ = 1 to |A − A*| = 3.2e-12. The first route is a negative for roundoff, with margins.
  Four of the 19 declared rules are not met (T2, T3d, T7, T16); §4 reports them. The rate of ρ (1.05 to 1.10, near κ + W and
  2κ) is not explained. A κ there would tie the second-order part to #232's horizon sector.
- **For #217.** Its quoted slopes are at h = 0.0025, where α = 3.2e-9 lies 30 times below the fit window's lower end, 1e-7. At
  h = 0.02 (α = 6.2e-8) the window's lower end sits near the floor. #237's discrete equilibrium is the same remedy from the
  other side: start from the scheme's own static solution, and the defect no longer seeds the mode.
- **Status.** Every number is numerical evidence.
