# μ∞ at M = 7: the inner Stokes problem with a Schur-corrected test field (#360)

Status words as in [`../../AGENTS.md`](../../AGENTS.md). Raw data: negative-mass-raw `I360-negative-mass-sprite1/` (README: machine,
commands). Script: [`mu_inf_stokes7.py`](mu_inf_stokes7.py) (imports [`mu_inf_stokes.py`](mu_inf_stokes.py) of #34, read only),
output of record [`mu_inf_stokes7_output.txt`](mu_inf_stokes7_output.txt). choptuik-large-d (CLD) at 4a0f3829b is imported
read-only from `~/cld360`: `solver/inner_stokes/inner_np.py`, `inner_nb.py`, `hier.py`, `hier_nb.py`, and the data file
`solver/proof/data/M7_zero_mp.json`. Python 3.14.4, numpy 2.5.4, scipy 1.18.1, numba 0.68.1.

## 1. Design (written and saved before any run of record)

### 1.1 The task and its bars (issue #360, verbatim)

- K1 to K4 pass at M = 7, with λ = 2 within 10⁻⁴ and the boost zero within 10⁻⁴.
- S₇ ≤ 5×10⁻³ on #34's (r₁, rtol) grid, with `--npts 7`.
- The sign of μ₇ + 1 against μ₅ + 1 says whether the sequence alternates, and R3 returns "consistent" or "excludes −1" with
  E₇ + S₇ below 10⁻³.
- Each check has a `--mutate=` whose effect is computed before it is declared.

Controls before M = 7: the new test field at M = 5 reproduces #34's M = 5 (its K1 to K4 lines, and μ₅ = −1.0020146 within #34's
S₅ = 6.1×10⁻⁴); at M = 3 the zero with and without the Schur correction agrees to #34's S₃ = 3×10⁻⁹. The planted cases (the
boost zero, λ = 0, 1, 2, the heat modes) run at M = 7 before any zero at −1 is read.

### 1.2 Why #34's determinant cannot be used at M = 7, and the new test field

#34's S(μ) integrates the seeds one at a time. Its columns carry the fast-mode content of their own harmonic, which leaks into
the low rows like e^{π(ν − 1)ω/2}, so S's singular values (rows and columns scaled to unit maximum) fall in pairs by about
10⁻⁴·⁵ per pair of harmonics, and the last pair (the ±1 block after the others are eliminated) is below the rounding of the
columns at M = 7. #34's det S at M = 7 has an imaginary part (zero in exact arithmetic) as large as its real part
(`run_olddet_M7`).

New test field, class `Schur` in `mu_inf_stokes7.py`, one real number f(μ) per μ:

1. One integration of all seeds gives T (rows read at the jump radius r₁, demixed as in #34), accurate to about 10⁻⁵ relative.
2. For each seed e_l of the lowest harmonics L = {±1} the combination α = (e_l, α_H) is built so that the rows of the higher
   harmonics H = {±3, ±5, ±7} vanish: α_H starts at −T_HH⁻¹T_HL e_l and is refined with the residual of one integration of
   the combination, α_H ← α_H − T_HH⁻¹ R_H(α) (three refinements; the combination has no large fast-mode content in H).
3. What is left of R_H is below one ulp of α_H; it is removed as CLD's `hier.Hier` does, R_L ← R_L − T_LH T_HH⁻¹ R_H.
4. Σ = [R_L(e_{+1}), R_L(e_{−1})] (2×2) is the Schur complement of T; f = det Σ (its real part for an even number of harmonics,
   its imaginary part for an odd number, as in #34).

The harmonic rows are read at one radius r₁ (the grid's), not at separate small radii per harmonic: the combination carries no
large content in the high harmonics, so the small-radius reading of #34's note is not needed; the code takes any radius per
level (`Schur(rad=...)`) and the rows are read at "their own radii" in that sense only. This is a deviation from the wording of
the issue, stated here.

Background correction (in situ). At M = 7 the background is itself rounding at the level of its fast modes: one ulp of B₇
moves f(0) by about 400, f(0) changes by ±3×10³ when B₃ moves by one ulp (a different rounding of the background's own
integration), against a slope of 4×10⁶ per unit μ. The test field rides on that same trajectory, so the background's own
residuals r_H at levels 5 and 7 are read from the background state of the same integration (not from a separate
background-only run, whose rounding differs), converted to the offsets δ = K_HH⁻¹ r_H of the unknowns (K by finite
differences, 10⁻¹² relative), and Σ is corrected by −DΣ·δ, the derivative by one displaced background x + sδ (sδ about 10³ ulps).
Mutations `bgcorr_off` and `bgcorr_sign` test it.

Step control. The test field's integration takes its steps from the background's components only (a DOP853 whose error norm sees
the first n_b components, the initial step of the background alone), so the background trajectory is the same for any test
field and any μ. Every integration carries the same number of rows (zero rows pad), so BLAS sums the background's components in
the same order in every call. Controls X0b and the `unmasked` mutation test that.

### 1.3 Background

Start from a known good point: CLD's 256-bit zero at M = 7 (`solver/proof/data/M7_zero_mp.json`; max|g| 3×10⁻⁶⁰ on its own
system, `notes/P6_scope.md` §8.1), not from its 9-digit logs (the logs hold x to 9 digits except B₇, C₇; no other stored state
holds the lower harmonics at full precision). Rounded to double it gives (A, ω/ω∞) exact to 0.24 and 0.37 ulp. The refinement is CLD's
numba solver at fixed (A, ω): `hier_nb.LazyHier(7, 0.15, top=3)` with `--pretune --schur --predict --floor --h3=1e-4`, ξ₁ = 0.15, one
process (command `mu_inf_stokes7.py bg`, raw `pilot_bg_M7_r015`). Its start residual is reproduced in that log. One refined x is
used at every grid point; the numerical zero of the integration depends on (r₁, rtol) at the level of 10³ ulps of the unknowns (pilot, not recorded), which
is what the in-situ correction is meant to account for. M = 3 and 5 use #34's refined backgrounds (`bg_M3_from_I34.json`, `bg_M5_from_I34.json`).

### 1.4 Controls and pass criteria

| tag | control | criterion |
|---|---|---|
| K1 | background series = CLD's `Inner.series_at` | max relative difference < 10⁻¹⁴ |
| X0 | background-only residual of this code = CLD's `hier.demixed_multi` | max relative difference < 10⁻⁹ |
| X0b | the background trajectory in the test integration does not depend on the number or scale of the test rows | difference exactly 0 |
| K2 | planted heat equation, even class, zeros at −1, −2, −3 | error < 10⁻⁶ |
| K3 | boost: a zero of the test field within 10⁻⁴ of 0 | \|zero\| < 10⁻⁴ |
| K4 | CLD's Proposition 5 on the full linearization: λ = 0, 1 within 2×10⁻³, λ = 2 within 1.5×10⁻² (M = 3), 10⁻³ (M = 5), 10⁻⁴ (M = 7) | as stated |
| X1 | M = 3: zero₁ with and without the Schur correction (`--noschur`) | difference ≤ 3×10⁻⁹ |

Result rules (#34's, unchanged). R0: a grid point whose boost zero is farther than 10⁻⁴ from 0 is dropped and listed. R1: μ_M is the mean of
the first zero in [−1.25, −0.75] over the valid grid points, S_M the half range; S_M > 5×10⁻³ is "not resolved". R2: E_M = |μ_M − μ_{M−2}|/(ρ_c − 1), ρ_c
the ratio of the λ = 2 errors of K4 at M − 2 and M. R3: μ∞ is μ_M of the largest M with K1 to K4, R0 and R1 satisfied, ±(E_M + S_M); "consistent with −1" if
|μ_M + 1| ≤ E_M + S_M, else "excludes −1". #360 adds: E₇ + S₇ below 10⁻³ for a verdict, and the sign of μ₇ + 1 against μ₅ + 1.

### 1.5 Mutations (each computed in a development run before it is declared)

Dev runs at (r₁, rtol) = (0.2, 10⁻¹²), M = 3 on #34's refined background unless marked M = 7 (the ξ₁ = 0.15 refinement), raw `dev_mut_*`. "Fires"
lists the checks that failed in the dev run, out of those run; checks not run are not claimed.

| `--mutate=` | change | declared fire set | computed effect |
|---|---|---|---|
| `mu_sign` | s = −μ + iνω in the test field | K2, K4 λ = 1, K4 λ = 2 | K2 and K4 λ = 1, 2 find no zero; K1, X0b, K3 and K4 λ = 0 pass (they sit at μ = 0) (`dev_mut_mu_sign_M3`, `…_k4_M3`) |
| `coef34` | cE coefficient 1 → 3 (cubic 1/4 → 3/4) | K3, K4 λ = 0 | no zero in ±0.12 for both; K2 passes (no gravity) |
| `dc_off` | full linearization with δc = 0 and coefficient 3/4 | K4 λ = 0 | no zero near 0; K3 passes (K4 λ = 1, 2 not run) |
| `dropE` | drop the cE term | K3, K4 λ = 0 | no zero in ±0.12 |
| `detune` | A → A(1 + 10⁻³) | K3, K4 λ = 0 | no zero in ±0.12 |
| `jump_sum` | J = Y⁺ + conj(Y⁺ reversed) | K2, K3, K4 λ = 0 | no zeros |
| `bgdrop` | drop the CE term of the background series | K1, K3 | K1 relative difference 6.5×10⁻³; no boost zero |
| `unmasked` | the test components enter the step control | X0b | the background state differs by 1.05×10⁻¹² (M = 3); K3 passes at M = 3 |
| `nosch` (M = 7) | no combination and no refinement (T's own Schur complement) | K3 | boost "zeros" at −5.98×10⁻² and +5.40×10⁻² |
| `ref_sign` (M = 7) | refinement step with the wrong sign | K3 | boost zero at +0.119 |
| `bgcorr_off` (M = 7) | no in-situ background correction | K3 | zero at +3.53×10⁻⁴ (r₁ = 0.15), +1.62×10⁻³ (r₁ = 0.2); with it −1.6×10⁻⁵ and −1.4×10⁻⁴ (`pilot_k3_M7_r0.15_rtol1e-12`, `pilot_k3_M7_r0.2_rtol1e-12`) |
| `bgcorr_sign` (M = 7) | the correction with the opposite sign | K3 | zero at +3.38×10⁻³ (r₁ = 0.2) |


### 1.6 Grids, timing, stop rule

Grid of record (#34's): r₁ ∈ {0.18, 0.20, 0.22} × rtol ∈ {10⁻¹², 10⁻¹³}, `--npts 7`, windows [−1.25, −0.75] (zero₁), [−0.12, 0.12]
(boost), and [−2.25, −1.75] (zero₂) where the time allows. Pilot timing at M = 7: the numba background refinement 113 s; one f(μ) 22 to 25 s
with the in-situ correction (two integrations of all seeds and the refinements); a zero search about 15 evaluations. Projection of the grid (zero₁
and boost per point, 6 points, 4 processes): 25 to 40 minutes, under the 2.5 h bar, so the full grid is run. No bar is changed after a run of record.

## Results

**μ∞ at M = 7 was not obtained to the bars of #360.** The Schur-corrected test field works at M = 7 (#34's det S is noise there),
but its first zero depends on the grid point by 10⁻² and K3, K4 fail at the check point. Status: **numerical evidence**, negative on the bars; μ∞ = −1 stays a **conjecture**.

- M = 7 zero₁ on three grid points (of #34's six): −1.0102 (r₁ 0.18, rtol 10⁻¹²), −0.9928 (0.2, 10⁻¹²), −1.0159 (0.2, 10⁻¹³). The half range over the three
  is 1.2×10⁻² (bar 5×10⁻³), so S₇ is **not resolved**; only (0.18, 10⁻¹²) has its boost zero within 10⁻⁴ (R0). R3 gives no verdict at M = 7, and the sign of μ₇ + 1
  against μ₅ + 1 is **not determined**: the three zeros lie on both sides of −1.
- K1 to K4 at M = 7: K1, K2 (10⁻⁹), X0, X0b pass; at (0.2, 10⁻¹²) **K3 fails** (boost zero −1.44×10⁻⁴) and **K4 fails** (λ = 0 no zero; λ = 1 at 0.972; λ = 2 at 2.0024, bar 10⁻⁴).
- M = 5 reproduces #34: K1 to K4 pass (λ = 2 at 1.99967, #34 1.99965), zero₁ = −1.0019985 and −1.0019975 on two grid points (#34 mean −1.0020146, S₅ 6.1×10⁻⁴), half range 5×10⁻⁷ here. M = 3: X1 passes (2.5×10⁻¹⁰, bar 3×10⁻⁹) and K1 to K4 pass.
- One extra point off the grid, at the radius where the background was refined (r₁ = 0.15, 10⁻¹²): zero₁ = −1.00046 with the boost at −1.4×10⁻⁵ (R0 satisfied). μ₇ + 1 = −4.6×10⁻⁴ has the sign of μ₅ + 1 = −2.0×10⁻³, which would read as monotone, but it is one point, off #34's grid, and it is not used by R1 to R3.

Numbers below are the output of record, [`mu_inf_stokes7_output.txt`](mu_inf_stokes7_output.txt), made by
`python3 mu_inf_stokes7.py table --raw /home/sprite/out360/raw/I360-negative-mass-sprite1` from the raw records.

```
Controls (mu_inf_stokes7.py check; one record per M, no mutation)
  M 3  PASS  K1 background series = CLD's series_at  max rel diff 0.00e+00
  M 3  PASS  X0 background-only residual = CLD's demixed_multi  max rel diff 1.31e-15
  M 3  PASS  X0b background trajectory does not depend on the test field (rows, scale)  max rel diff 0.00e+00
  M 3  PASS  K3 boost: zero of the test field at mu = 0  zero at -5.315e-11 (all in +-0.12: ['-5.31e-11'])
  M 3  PASS  X1 Schur correction exact where not needed: zero1 with and without it  [-0.9651545038601625] vs [-0.965154504113963], |diff| 2.54e-10 (bar 3e-09)
  M 3  PASS  K2 planted heat modes mu = -1, -2, -3 (even class)  zeros ['-2.999999734', '-1.999999987', '-1.000000000'] max |err| 2.7e-07
  M 3  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 0  zero at -0.0000000 (|err| 7.2e-09, tolerance 0.002)
  M 3  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 1  zero at 1.0000000 (|err| 1.0e-09, tolerance 0.002)
  M 3  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 2  zero at 2.0068045 (|err| 6.8e-03, tolerance 0.015)
  M 5  PASS  K1 background series = CLD's series_at  max rel diff 0.00e+00
  M 5  PASS  X0 background-only residual = CLD's demixed_multi  max rel diff 5.42e-15
  M 5  PASS  X0b background trajectory does not depend on the test field (rows, scale)  max rel diff 0.00e+00
  M 5  PASS  K3 boost: zero of the test field at mu = 0  zero at 3.406e-08 (all in +-0.12: ['3.41e-08'])
  M 5  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 0  zero at 0.0000012 (|err| 1.2e-06, tolerance 0.002)
  M 5  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 1  zero at 1.0000012 (|err| 1.2e-06, tolerance 0.002)
  M 5  PASS  K4 CLD Prop. 5: full linearization zero at lambda = 2  zero at 1.9996686 (|err| 3.3e-04, tolerance 0.001)
  M 7  PASS  K2 planted heat modes mu = -1, -2, -3 (even class)  zeros ['-2.999999999', '-2.000000000', '-0.999999999'] max |err| 1.0e-09
  M 7  PASS  K1 background series = CLD's series_at  max rel diff 0.00e+00
  M 7  PASS  X0 background-only residual = CLD's demixed_multi  max rel diff 2.57e-13
  M 7  PASS  X0b background trajectory does not depend on the test field (rows, scale)  max rel diff 0.00e+00
  M 7  FAIL  K3 boost: zero of the test field at mu = 0  zero at -1.439e-04 (all in +-0.12: ['-1.44e-04'])
  M 7  FAIL  K4 CLD Prop. 5: full linearization zero at lambda = 0  zero at inf (|err| inf, tolerance 0.002)
  M 7  FAIL  K4 CLD Prop. 5: full linearization zero at lambda = 1  zero at 0.9720394 (|err| 2.8e-02, tolerance 0.002)
  M 7  FAIL  K4 CLD Prop. 5: full linearization zero at lambda = 2  zero at 2.0024422 (|err| 2.4e-03, tolerance 0.0001)

Zeros of the test field's Schur-corrected determinant (boost sector) on the grid r1 x rtol
  M 5  r1 0.20  rtol 1e-12  zero1 ['-1.001998535']  zero2 []  boost ['3.406e-08']  R0 ok
  M 5  r1 0.20  rtol 1e-13  zero1 ['-1.001997541']  zero2 []  boost ['-2.070e-09']  R0 ok
  M 5: 2 of 2 grid points valid (R0 and one zero1); zero1 mean -1.0019980, half range 5.0e-07; over all 2 points with one zero1: half range 5.0e-07
  M 7  r1 0.18  rtol 1e-12  zero1 ['-1.010191642']  zero2 []  boost ['-4.566e-05']  R0 ok
  M 7  r1 0.20  rtol 1e-12  zero1 ['-0.992827383']  zero2 []  boost ['-1.439e-04']  R0 FAILS
  M 7  r1 0.20  rtol 1e-13  zero1 ['-1.015896256']  zero2 []  boost ['3.656e-04']  R0 FAILS
  M 7: 1 of 3 grid points valid (R0 and one zero1); zero1 mean -1.0101916, half range 0.0e+00; over all 3 points with one zero1: half range 1.2e-02

Result (R1 to R3)
  M 5: mu_M = -1.0019980  integration half range S_M 5.0e-07  |mu_M + 1| = 2.00e-03  (2 of 2 grid points)
  M 7: mu_M = -1.0101916  integration half range S_M 0.0e+00  |mu_M + 1| = 1.02e-02  (1 of 3 grid points)
  M 7: rho_c = 0.14 (lambda = 2 errors 3.30e-04, 2.40e-03): the control does not contract, E_M undefined
  largest M with K1 to K4, R0 and R1 satisfied: 5
  mu_inf = -1.001998 +- nan (E_M = nan truncation estimate calibrated on the lambda = 2 control, S_M = 5.0e-07 integration half range; M = 5); |mu_inf + 1| = 2.0e-03: no verdict (E_M undefined); E + S not below 1e-3
  sign of mu_7 + 1 against mu_5 + 1: not determined (M = 7 does not satisfy K1 to K4, R0 and R1)
```

### What failed or disagrees

- **K3 and K4 fail at M = 7 at (r₁, rtol) = (0.2, 10⁻¹²), the check point of record.** K3: boost zero at −1.439×10⁻⁴ (bar 10⁻⁴).
  K4: no zero for λ = 0 in ±0.06; λ = 1 at 0.97204 (error 2.8×10⁻²); λ = 2 at 2.00244 (error 2.4×10⁻³, bar 10⁻⁴). K1, X0, X0b
  and K2 (planted heat modes, error 1.0×10⁻⁹) pass. K3 passes at the radius where the background was refined, r₁ = 0.15
  (−1.4×10⁻⁵ in `expl_result_M7_r0.15_rt1e-12`, −1.6×10⁻⁵ in the pilot); K4 there was not obtained: its first launch failed at once on a shell quoting error and the relaunch (00:40) was stopped unfinished at the 3 h limit.
- **S₇ is not resolved.** The zero of the first mode moves by 10⁻² with the grid point, deterministically (a repeat is bit
  for bit): −1.0102 (0.18, 10⁻¹²), −0.9928 (0.2, 10⁻¹²), −1.0159 (0.2, 10⁻¹³), against the bar 5×10⁻³ for the half range, and only one of
  the three has its boost zero within 10⁻⁴ (R0). The grid is incomplete: (0.22, 10⁻¹²), (0.18, 10⁻¹³), (0.22, 10⁻¹³) and every
  zero₂ were not run (time, 4 processes; the projection at the start, 25 to 40 minutes, was too low: each M = 7 grid point took 19 to 32
  minutes at four processes). The M = 5 grid has 2 of 6 points, the M = 3 grid none.
- **The radius dependence is a property of this method here, cause not proved.** At r₁ = 0.15, the radius of the background's
  refinement, one extra point (not on #34's grid, so not used by R1 to R3) gives zero₁ = −1.00046 with the boost at −1.4×10⁻⁵. The
  further r₁ is from 0.15 the worse the boost zero and the zero₁ move. The hypothesis is that the numerical zero of the background
  depends on (r₁, rtol) by about 10³ ulps of its unknowns, and the in-situ correction removes only the part that is a
  linear response of levels 5 and 7. A per-point refinement by CLD's solver at ξ₁ = 0.2 ended at corrected |r₃| = 6×10⁻³ and |r₁| = 60
  (`bg_M7_r0.2_rtol1e-12`; CLD documents that level 3 stalls at ξ₁ = 0.2), and was not used. Not tested.
- **#34's det S is noise at M = 7** (`run_olddet_M7`): its imaginary part, zero in exact arithmetic, is 0.18 to 553 times its real part.
- **Control X0b was redefined during development.** Its first form compared the background inside the test integration with a
  separate background-only run: relative difference of the residual 2 at M = 3, because a different vector length changes BLAS's
  summation order and so the rounding, and the fast-mode content of the background is rounding. The design's X0b is the
  working form (bit equality across calls with different rows), and the mutation `unmasked` fires it. This is also why the
  background's fast-mode content is read from the same integration.
- **Pilot numbers quoted in §1.2** (f(0) changes by ±3×10³ under one ulp of B₃, 400 per ulp of B₇, the pairing of the singular values) come from the
  scripts in raw `pilot_scripts/`, run in the session; their console output was not saved. They are not in the output of record. What is
  recorded: `pilot_bg_M7_r015` (the refinement), `pilot_k3_M7_*`, `dev_mut_*`, `run_olddet_M7`.
- **K2 at M = 3** in the development run before the padding of rows had error 2.7×10⁻⁷ (#34: 10⁻¹¹), inside its bar; it is 1.0×10⁻⁹ at M = 7.
- Process limit: for about two minutes around 23:10 five processes ran (a pilot and four development runs); I stopped one pilot
  (`pilot_k3_M7_r0.18_rtol1e-13`, no record). One helper script (`dev_chain2.sh`) waits in a `sleep` loop instead of `wait-arriba`.

### What the numbers are

- The **integration half range S_M** is the spread of the zero over the grid points that pass R0. It is not noise in the sense
  of #34: at M = 7 the zero moves by 10⁻² with r₁ and rtol, systematically (see the table), so S₇ measures how far the test
  field's numerics are from radius independence, which the exact problem has.
- No extrapolation in 1/n or in M, no enclosure, no fit.
- **Shared with CLD:** the background equations, the formal-series recursion (K1: bit for bit), the integrator (X0: the
  background-only residual of this code equals CLD's `demixed_multi` to 3×10⁻¹³), the demixing; the numba solver gives the
  background's unknowns. **Independent:** the planted cases K2 to K4 have known answers; CLD's 256-bit M = 7 zero is an independent
  high-precision computation, and the refined x differs from it by the integrator's truncation at rtol 10⁻¹² (a pilot comparison, not recorded in a file).

### Reproduce

```sh
export CLD_CLONE=~/cld360 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR=/tmp/numba PYTHONDONTWRITEBYTECODE=1
cd notes/wormhole_next
PY=~/venv/bin/python
$PY mu_inf_stokes7.py bg --M 7 --radius 0.15 --pretune --h3 1e-4 --out RAW/pilot_bg_M7_r015.json        # numba, 113 s
$PY mu_inf_stokes7.py check --M 7 --bg RAW/pilot_bg_M7_r015.json --r1 0.2 --rtol 1e-12 [--only K3] [--mutate=NAME]
$PY mu_inf_stokes7.py result --M 7 --bg RAW/pilot_bg_M7_r015.json --r1s 0.18,0.2,0.22 --rtols 1e-12,1e-13 --npts 7 --only zero1,boost --out run.jsonl
$PY mu_inf_stokes7.py olddet --M 7 --bg RAW/pilot_bg_M7_r015.json --mus=-1.1,-1.0,-0.9,0.0           # #34's det S: noise
$PY mu_inf_stokes7.py table --raw RAW
```

`check` exits 1 when a control fails; the records are `run_check_M*.jsonl`. The script refuses to run when the CLD clone has local
changes. Python 3.14.4, numpy 2.5.4, scipy 1.18.1, numba 0.68.1. Each integration is deterministic: a repeat gives the same numbers
bit for bit (the pilot and the run of record at (0.2, 10⁻¹²) give the same boost zero, −1.439×10⁻⁴).

## Coordinator's review (#360)

Read: the design (raw `DESIGN.md`, 23:31:51 UTC, before the runs of record), the results, the report's list of failures and
the diff. The files are those the task names.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, a local read-only clone of CLD at
4a0f3829b), into raw `I360-negative-mass-sprite1/mac_review` (`run_review.sh` there), on #34's refined M = 3 background:
- `check --M 3 --r1 0.2 --rtol 1e-12`: K1, X0, X0b, K2, K3 and K4 pass, as on the sprite. **X1 fails**: the zero with and
  without the Schur correction differs by 3.03e-9 against the bar 3e-9, where the sprite read 2.54e-10. The bar is #34's
  S₃, the integration noise of the zero itself, so X1 sits at the noise floor and its verdict depends on the machine. This
  is a discrepancy of the control, reported and not changed; it does not bear on the M = 7 verdicts below.
- `check --M 3 --mutate=coef34`: exit 1, K3 and K4 at λ = 0 fail as declared, and K4 at λ = 1 and 2 also fail, which the
  development run of this mutation did not print. An undeclared fire, reported.
M = 5 and M = 7 were not rerun.

Remarks.
- **μ∞ at M = 7 is not obtained.** K3 and K4 fail at the check point (0.2, 1e-12); the first zero moves by 1.2e-2 (half
  range) over the three grid points that ran, deterministically, so S₇ ≤ 5e-3 is not met and R3 gives no verdict.
- The extra point at the refinement radius (0.15, 1e-12) reads −1.000459 with the boost zero inside its bar. It is off the
  declared grid and is not a result; no μ₇ is quoted from this run.
- M = 5 reproduces #34 on the two grid points that ran (−1.001998, −1.001998 against −1.0020146 ± S₅ 6.1e-4).
- The grids are incomplete (M = 7 3 of 6, M = 5 2 of 6, M = 3 none) because the time estimate was low by a factor of
  about 4; the process limit was exceeded for two minutes.

Status: *numerical evidence*; μ∞ = −1 stays a *conjecture*. #34's M = 5 value stands.
