# The first 1/n correction of μ from the inner problem (#361)

Status words as in [`../../AGENTS.md`](../../AGENTS.md): **checked symbolically**, **numerical evidence**,
**conditional**, **conjecture**. Raw data: negative-mass-raw `I361-negative-mass-sprite1/` (its README names the
machine and the runs). Script: [`mu_first_order.py`](mu_first_order.py), output of record
[`mu_first_order_output.txt`](mu_first_order_output.txt). Sources: [`mu_inf_stokes.md`](mu_inf_stokes.md) and
[`mu_inf_stokes.py`](mu_inf_stokes.py) (#34, imported unchanged), `../wormhole_next.md` §1.5,
[`parity_test_field.md`](parity_test_field.md) (#35), and choptuik-large-d (CLD, clone at 4a0f3829b, read only,
`notes/FIRST_ORDER.md`).

## Design (written 2026-12-25, before any run of record)

This section fixes the cases, controls, mutations, grids and pass rules. Version 1 was saved as `DESIGN_v1.md` beside
the raw output at 15:44 UTC, before the first run of record. One sympy derivation of the test equations (the precursor
of check P0, `sym_test_eps.py` in the raw folder) ran at 15:41, three minutes before that; it is not a run of record.
The pilot (timing of the M = 3 control) and the development runs that compute the mutations' expected effects came
after it. "Revision 1" below was written after the development runs and before the runs of record, and replaces the
mutation table and the zero used; the text above it is unchanged from version 1 except where Revision 1 says
otherwise.

Environment of every run: `~/venv/bin/python` 3.14.4, numpy 2.5.4, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0,
`PYTHONDONTWRITEBYTECODE=1`, `OMP_NUM_THREADS=1`, `NUMBA_NUM_THREADS=1`, `nice -n 10`, at most four processes.

### What is computed

With ε = 1/n and ν² = ε, the exact self-similar equations expanded to O(ε) (CLD `FIRST_ORDER.md` §1; η slaved) are,
with L = ξ²∂_ξ + ξ(ω∂_θ + λ), E = y²/2, Ψ = σ²/2 − ξ y y_ξ:

    L y = c σ − ε c (σ − ξσ_ξ − Eσ),   L σ = c ξ y_ξ + (cE + ε cΨ) y − c y,   ξ c_ξ = c E + ε cΨ.

A test field ψ ∝ e^{μτ} on this background obeys the same exact wave equation with b and c frozen. Its inner variables
(u, s) = (p − m, √n (p + m))_ψ obey the two equations above with (y, σ) → (u, s) in every slot where they appear
linearly, and E, Ψ, c those of the background. **Checked symbolically** below (check P0) from the exact equations,
with no odd powers of ν. At ε = 0 this is #34's test system.

The background at O(ε) is CLD's: x = (A, ω/ω∞, B₃, C₃, …) = x* + ε δx, with ω = ω* + ε ω₁, the profile correction K₁
inside δx, and the light-cone gauge c(ξ = 0, θ) = 1 − ε [F²] (c₁(0) = −g₁). δx solves ∂_x S δx = −S_{1/n} (CLD's
selection at O(1/n)). The test field's jump matrix is S_ψ(μ, ε) = S⁰(μ) + ε S¹(μ), the matrix from the seeds (real odd
profile directions sin νθ, cos νθ, ν ≤ M) to the de-mixed Stokes jump of the Galerkin model with M harmonics. A zero
μ₀ of det S⁰ moves to μ₀ + ε μ₁ with

    μ₁ = − ℓ·S¹ f / ℓ·∂_μ S⁰ f,        S⁰ f = 0,  ℓ S⁰ = 0,

(first-order perturbation theory, CLD §4's formula with λ → μ). ℓ, f are the left and right null vectors of S⁰(μ₀); S¹
is the O(ε) component of the jump of the test seed f (one hyper-dual integration with directions pert = μ₀, n = ε and
l = d/dμ, exactly as CLD's `lam1_step` with the gauge data of the test seed zero, since the test field has no δc).
Same code, same demixing, same settings for the controls (full linearization, δc dynamic).

### Code and what it shares

`mu_first_order.py` imports, unchanged: `mu_inf_stokes.py` (#34) and from CLD `solver/inner_pert/first_order_jet.py`
(`JetModel`, `Dir`, `Fh_from`, `dFh`, `F2h`, `demix_matrix`, `ri`, `W0`; its `MUTATE` set) and, through #34,
`solver/inner_stokes/inner_np.py`. New code: the driver (zero, δx, μ₀ and μ₁, λ* and λ₁), `TestJetModel` (a subclass
of `JetModel` that zeroes the c-sector of every component containing a test direction: the test field has δc = 0 and
sees E, Ψ, c of the background only), the sympy check P0, and the table. Not imported and not run: CLD's tests and
writers, `first_order_run.py`, `first_order_hier.py`. What the control and the result share: the jet model, the
lateral-sum method, the demixing and the integrator settings. What they do not share: the test-field equations and
their jets (P0 is independent of every jet), the driver's linear algebra, and #34's solver, which is the independent
check of the test field at ε = 0 (K0).

### Controls and planted cases (each with a pass rule, and a mutation)

All rules below are fixed now. A control that fires on real data stops the work until the cause is known. No threshold
is loosened afterwards.

| tag | what | known answer | pass rule |
|---|---|---|---|
| P0 | the O(ε) test equations from the exact equations (sympy, `--cmd p0`) | claimed forms above, no odd powers of ν | residual 0, exit 0; control: sign of the ν² term in the y equation flipped must give a nonzero residual |
| K0 | `TestJetModel` at ε = 0 against #34's `Stokes` (independent code) | boost zero 0; first zero −0.9651545 (M = 3), second −2.0099732 | zeros within 1e-5 of #34's (M = 3); boost within 1e-5 of 0 |
| K1 | CLD's ω₁ through the same driver | −23.709 (M = 3), −24.1485 (M = 5) | M = 3: within 5e-4 of −23.709 and of CLD's stored −23.70893; M = 5: within 1.5e-3 of −24.1485 |
| K2 | CLD's λ* and λ₁ through the same driver | λ* = 2.006804 and λ₁ = 3.0797 (M = 3); 1.999669 and 3.023 ± 0.001 (M = 5) | M = 3: λ* within 1e-5, λ₁ within 1e-3; M = 5: λ₁ within 2e-3 |
| K3 | θ-shift mode of the full linearization: λ = 0 is exact at every ε in the model (∂_θ commutes with the Galerkin truncation, the gauge −g₁′ is the θ-derivative of the background's) | λ₁(λ = 0) = 0 | \|λ₁\| < 1e-3 (λ₁ of the growth mode is 3.08) |
| P1 | boost: ψ = φ solves the test equation at every n with μ = 0 (the background's own equations are the test equations with (u, s) = (y, σ); the bg is a zero at each ε); also exact in the Galerkin model | μ₁(boost) = 0 | \|μ₁\| < 1e-4 |
| P2 | flat space (c ≡ 1, no gravity), even sector: ψ = t, t² + r²/(D−1), … are exact at every D, with μ = −1, −2, −3; the O(ε) flat operator is the radial Laplacian ∂_s + ε(∂_s + 2s∂_s²), exact | μ₁ = 0 at −1, −2, −3 | \|μ₁\| < 1e-4 each, and zeros at ε = 0 within 1e-6 of −1, −2, −3. Run only if time allows after P1; if not run, the report says so |
| R | the result: μ₁ of the first real zero of the boost sector, with μ₀ the first zero (−0.9651545 at M = 3) | unknown | see "Result rules" |

Pass rules for P0 to P2 and K0 to K3 do not depend on the result. K1 and K2 are the issue's "controls on CLD's
first-order results λ₁ = 3.03 and ω₁ = −24.1 through the same code".

### Mutations (declared fire sets)

`--mutate=NAME[,NAME]` on the `check` command. Each must make the named checks exit non-zero. The expected effect of
each is computed (dev runs, below) before the runs of record and written in "Expected effects of the mutations".

| name | what it does | must fire |
|---|---|---|
| `p0sign` | flips the sign of the ν² term of the claimed y equation in P0 | P0 |
| `q1y` | CLD's mutation: flips the sign of the O(ε) term of the y equation (series and right-hand side) | K1, K2, K3, P1, and P2 if run |
| `gauge` | gauge datum +g₁ instead of −g₁ in the 1/n direction | K1, K2, P1 (its δx is not recomputed), K3 |
| `omega1x` | scales the ω₁ of the test run's 1/n direction by 1.1 (δx unchanged) | P1 only |
| `tdc` | the test field keeps δc (no zeroing of the c sector): the full linearization with coefficient 3/4 | K0 (boost zero moves), P1 |
| `jumpsum` | #34's mutation: sum instead of difference of the lateral sums (applied to the jump of every component) | K0, K1, K2 |

(`omega1x` and `tdc` are the planted mutations that move the boost zero. `K3`'s own fire is `gauge` on the
perturbation's δc datum.) The mutated runs use M = 3 only.

### Revision 1 (2026-12-25 16:37 UTC, after the development runs and before any run of record)

Written after the development runs `dev_*` (raw) and before the runs of record `run_*`. Version 1 of this section is
`DESIGN_v1.md` beside the report. What changed, each with its reason:

1. **Zero refinement (CLD step 1) is part of the route.** Version 1 took #34's refined x as the zero. At M = 5 the
   first run with it gave ω₁ = −24.1466 against the declared −24.1485 ± 1.5e-3, so K1 failed at M = 5
   (`dev_check_M5_a`, `dev_check_M5_b`). Cause: ω₁ at M = 5 depends on the last digits of x. #34's x and CLD's stored
   x differ by 1.8e-11 in A and 5.9e-12 in B₃; both have a Schur-corrected harmonic-1 residual below 2e-7 at ξ₁ = 0.2
   (diagnosis `dev_diag_w1_M5`), and they give ω₁ = −24.1466 and −24.14847. The driver now refines x by Newton on the
   Schur-corrected residual at each (r₁, rtol) (it keeps the start when the residual does not fall), as CLD's step 1
   does. Refinement does not remove the sensitivity (it keeps #34's x, whose corrected residual is already at the
   floor). The declared K1 rule is unchanged. M = 5 is therefore run on two backgrounds: **A** = #34's refined x (as
   designed) and **B** = CLD's stored first-order zero (`solver/inner_pert/data/first_order_hier_M5_xi0.2.json`,
   data). Background A fails K1 at M = 5 (recorded, not hidden); B passes. S₅ below is the half range over the grid
   and over both backgrounds.
2. **Deflation.** At M = 3 and 5 every harmonic-1 direction and every free-standing component carries seeds in the
   harmonics ≥ 3, iterated until their jump stops falling (CLD's idea, restated; `first_order_hier.py` is not
   imported).
3. **Fire sets, corrected by the development runs** (the declared sets of version 1 were wrong where marked):

| name | computed effect at M = 3 (r₁ 0.2, rtol 1e-12) | fires | version 1 said |
|---|---|---|---|
| `p0sign` | the y equation's residual is nonzero (exit 1) | P0 | P0 |
| `q1y` | ω₁ = +54.31 (CLD −23.709); λ₁ = 3.0137 (3.0797); λ₁(0) = −1.1e-6 and μ₁(boost) = 2.6e-7 unchanged | K1, K2 | K1, K2, K3, P1, P2 (K3, P1 and P2 do not fire: the mutation changes background and test field alike, so the exact modes survive; flat P2's zeros survive any rescaling of σ's O(ε) terms) |
| `gauge` | ω₁ = −23.9126 (Δ 0.204); λ₁ = 2.5739; K3, P1 unchanged | K1, K2 | K1, K2, K3, P1 (K3, P1 do not fire, same reason) |
| `pgauge` (new) | gauge sign flipped on the perturbation's δc datum only: λ₁ = 3.7078; λ₁(0) = 6.305 | K2, K3 | |
| `omega1x` | μ₁(boost) = 9.67e3 (the ω direction's response is large); K1, K2, K3 unchanged | P1 | P1 |
| `tdc` | full linearization without the gauge: μ₁(boost) = 3.152; the jets' zero near −0.965 goes to −2.75 | K0, P1 | K0, P1 |
| `musign` (new, flat P2 only) | the zeros near −1, −2, −3 are not found (no sign change in the bracket) | P2 | |
| `jumpsum` | sum instead of difference of the lateral sums: ω₁ = −67.495; λ* = 3.80 (the search leaves 2); jets' zero near −0.965 goes to −0.35 (`dev_mut_jumpsum_M3c`; the zero refinement of the first two attempts, `_M3` and `_M3b`, crashed on a NaN and was made to stop instead) | K0, K1, K2, and also K3, P1 | K0, K1, K2 |

4. **P2 cannot test the O(ε) terms.** The flat zeros −1, −2, −3 have terminating polynomial series for any ε, because
   the ε terms only rescale S_j. P2 passes with `q1y` (μ₁ changes sign at 1e-5). P2 is a planted control of the series
   and zero finder at μ = −1, −2, −3, with μ₁ = 0 as a consistency value; it is not evidence about the explicit O(ε)
   terms. Those are checked by P0 (symbolically, against the exact equations), by K1 and K2 (against CLD's numbers)
   and by P1 and K3 (internal consistency of test and background at O(ε)).
5. **Known noise floors at M = 5 (found in `dev_check_M5_cldx`).** P1 gives μ₁(boost) = 1.8e-3 and K3 gives λ₁(0) =
   1.3e-2 at M = 5, above the declared 1e-4 and 1e-3. They are recorded as failures of the declared rules at M = 5,
   with the cause: the deflation of the mixed components stalls at 1e-2 in the harmonics ≥ 3 jump (CLD reports the
   same floor for its λ₁, ± 1e-3). The rules are not loosened. The planted μ₁(boost) = 1.8e-3 is the measured noise of
   μ₁ at M = 5.

### Grids and the result's rules

- **M.** 3 and 5. The background x at M = 3 and 5 is #34's refined `bg_M*_run01.json` (raw I34-mac), the
  double-precision zero of CLD's M-harmonic model. Test seeds: odd harmonics ν ≤ M (Mt = M, as #34: Mt < M moves the
  boost zero).
- **Integration grid.** r₁ ∈ {0.18, 0.20, 0.22}, rtol ∈ {1e-12, 1e-13}, as #34. The spread S_M of a quantity is its
  half range over the grid. At M = 5 the jets need CLD's deflation; see the pilot rule.
- **Pilot rule.** The M = 3 control (K1, K2) is run first and timed. If M = 5 projects past 2.5 h at 4 processes, M =
  3 is run in full, M = 5 is not run, the projection is reported, and the report says what is missing. No bar is
  loosened.
- **Result rules** (R1 to R3, as #34's R1 to R3, fixed now):
  - R1: μ₁ is a number per M with its S_M. The acceptance "μ₁ to 10⁻²" holds at M iff S_M ≤ 5e-3. It is a statement
    about the numerics of the model, not about the full problem.
  - R2: the truncation estimate is #34's rule unchanged: E₅ = |μ₁(5) − μ₁(3)| / (ρ_c − 1) with ρ_c = 19.5, and the bar
    is U₅ = E₅ + S₅. With M = 3 alone there is no estimate. The ratio ρ_c is #34's, calibrated on λ = 2, not on the
    first-order quantities (their M = 3 to 5 ratios are 20 for ω₁ and about 5 for λ₁); the report also gives the value
    for ρ = 5 as a remark, not as the bar.
  - R3: the verdict on μ₁ = 0. With M = 5: supported iff |μ₁(5)| ≤ U₅; contradicted iff |μ₁(5)| > U₅. With M = 3
    alone: contradicted iff |μ₁(3)| > 0.5 (the largest absolute M = 3 truncation error of the controls: ω₁ is off by
    0.4 at M = 3); otherwise undecided, and the report says μ₁ is not shown to differ from 0 or from 0.5. The gauge-0
    variant (gauge datum 0, δx recomputed) is given as a second truncation measure, as CLD does; it is not a bar.
- **Second zero.** μ₁ of the zero near −2 is reported at M = 3 (and 5) with the same S_M, with no declared rule.

### Declared order of work

1. P0 (sympy). 2. Pilot: M = 3 control K1 timed. 3. Dev runs: expected effects of the mutations. 4. Runs of record: K0
   to K3, P1, (P2), R at M = 3. 5. M = 5 only if the pilot rule allows. 6. `mu_first_order.py table` writes the output
   file from the raw records.

### Deviations from the design after the runs (recorded here, not in the design)

- **Convergence of a grid point (R2's S₅).** The declared grid has r₁ = 0.22. At M = 5 the zero finder does not
  converge there (iterates wander by up to 3×10⁻², the smallest singular value of the deflated harmonic-1 block is
  0.61 against 5×10⁻³ to 1×10⁻² at the other points). A point counts when that singular value over the largest is ≤
  1e-4 (M = 3: 1e-9, M = 5: 1e-5 to 4e-5; the failed point 2e-3). This rule was written after seeing the failure. The
  table prints the left-out point and S with it included (0.88 for background B). Background A at r₁ = 0.22 and the
  1e-13 point of B at r₁ = 0.22 were not run, because the point had failed for B.
- **Code version.** The M = 3 grid jobs ran before the `--noboost` flag and the `bg` field of the result records were
  added (their records have no `bg`; `table` reads them as background A). Later edits touched only the docstring,
  `table` and the error paths of mutated runs.
- **Processes.** For about one minute at 17:07 UTC five processes ran, one over the limit of four (a fifth job was
  started before a stopped one was ended).

## Result

**μ₁ of the first real zero of the boost sector in the M-harmonic model: +2.12476 at M = 3 (S₃ = 2×10⁻⁶, six grid
points) and −0.157 at M = 5 (S₅ = 0.054, eight grid points of two backgrounds)** (**numerical evidence**, model
values). The zero is μ₀ = −0.9651545 (M = 3) and −1.00199 (M = 5, half range 1.6×10⁻⁴), as #34's −0.9651545 and
−1.0020146.

- **Verdict on μ₁ = 0 by the rule declared before the runs (R3): supported, narrowly; the verdict is not robust (see
  "Exploratory").** E₅ = |−0.157 − 2.125| / 18.5 = 0.123, S₅ = 0.054, bar U₅ = 0.177, |μ₁(5)| = 0.157. The margin is
  0.02. The bar is wide because the truncation estimate is 0.12. The verdict says that μ₁ fell from +2.12 to −0.16
  between M = 3 and M = 5, inside a bar of the size of the step; an exploratory treatment of the zero finder's noise
  gives −0.161 ± 0.013 and the opposite verdict by the same formula. At M = 3 alone the same rule would have said
  "contradicted" (|μ₁(3)| = 2.12 > 0.5). It does not say μ₁ = 0 to 10⁻².
- **The acceptance "μ₁ to 10⁻²" is not met.** The M = 3 model gives it (S₃ = 2×10⁻⁶). The M = 5 model does not (S₅ =
  0.054 against the declared 5×10⁻³; background A alone 0.054, background B alone 0.019), and the truncation estimate
  E₅ = 0.12 is twelve times the target. The M = 5 noise has a known source (below).
- **Sequence.** +2.1248 → −0.157, ratio −1/13.6 (#34's ρ_c = 19.5; ω₁'s M = 3 to 5 ratio is 20, λ₁'s 5). Alternating
  and contracting like every known-answer sequence in this model. Read as alternating geometric with ρ_c (a remark,
  not a bar), the limit is −0.045. The two backgrounds give −0.176 and −0.137 at M = 5.
- **Where the M = 5 noise comes from.** μ₁ evaluated off the zero moves by 0.10 for a shift of 4×10⁻⁴ in μ (slope
  about 250), and the zero finder's iterates at M = 5 wander by ±3×10⁻⁴ around the zero (the deflated block's smallest
  singular value does not go below 5×10⁻³ at the final iterate). So the grid spread of μ₁ is inherited from the
  1.6×10⁻⁴ spread of μ₀. `expl_mu1_vs_mu0` and `expl_scan_M5_*` (exploratory, no declared rule) scan this; see
  "Exploratory" below.
- **Second zero** (near −2): μ₀ = −2.0099732, μ₁ = +27.41194 at M = 3 (S 3×10⁻⁵); not run at M = 5 (no declared rule).
  The finite-D second real zero is −1.37 to −1.54 at D = 8 to 45 (`../wormhole_next.md` §1.5); −2.01 + 27.4/n is −1.37
  at n = 43. That is a reading of one truncation order, not a result.
- **Gauge variant** (M = 3): with the O(1/n) gauge datum 0 and the background re-selected, ω₁ = −23.81079 (CLD's
  stored −23.810790) and μ₁ = +2.6148, against +2.12476. The full problem does not depend on the gauge datum (CLD §3).
  The 0.49 difference at M = 3 is a second measure of the truncation error of μ₁ at that order. Not run at M = 5.

### Controls, as declared, with their results

| tag | M = 3 | M = 5 |
|---|---|---|
| P0, O(ε) test equations from the exact ones | PASS, exit 0 (`run_p0`); `p0sign` exit 1 | |
| K0, test field at ε = 0 against #34's code | PASS: #34 zero −0.9651545, jets −0.9651545, boost zero 5.5×10⁻¹⁰ | not run through #34's code; jets μ₀ = −1.00199 against #34's −1.0020146 (2.9×10⁻⁵ apart, rule 2×10⁻³) |
| K1, ω₁ against CLD's | PASS: −23.708935 (six grid points agree to 1.6×10⁻⁷); CLD stored −23.70893 | B (CLD's x): PASS at the check of record (−24.148845) and at 4 of 5 grid points; A (#34's x): FAIL at 1 of 4 grid points (r₁ 0.2, rtol 1e-12: −24.14661, 1.9×10⁻³ off, rule 1.5×10⁻³); the dev runs with A gave the same −24.1466 |
| K2, λ\* and λ₁ against CLD's | PASS: λ\* = 2.006804460, λ₁ = 3.079668 (CLD's 2.006804459, 3.07965; its one-shot 3.079668) | PASS: λ\* = 1.999664812 (CLD 1.999669), λ₁ = 3.021738 (CLD 3.0223, 3.023 ± 0.001) |
| K3, θ-shift mode λ₁(0) = 0 | PASS: −5.6×10⁻⁷ | **FAIL**: 1.3×10⁻² (rule 1×10⁻³) |
| P1, boost μ₀ = 0, μ₁ = 0 | PASS: μ₀ 5.5×10⁻¹⁰, μ₁ 1.2×10⁻⁷ (six grid points: S 1.8×10⁻⁷) | **FAIL**: μ₀ 8.4×10⁻⁶, μ₁ 1.8×10⁻³ (rule 1×10⁻⁴) |
| P2, flat space, −1, −2, −3 | PASS (`run_flat`): μ₀ errors 4.5×10⁻¹⁰, 1.2×10⁻⁸, 2.2×10⁻⁷; μ₁ at most 4.8×10⁻⁵; `musign` exits 1 | |

K3 and P1 at M = 5 are the exact modes of the model, so their values are the noise floor of a first-order shift at M =
5: 1.3×10⁻² (λ₁, units of 3) and 1.8×10⁻³ (μ₁ of the boost). The deflation of the mixed components stalls at 10⁻² in
the harmonics ≥ 3 jump (CLD reports the same floor for its λ₁, ± 10⁻³). They are failures of the declared rules; the
rules are not loosened.

### Mutations: computed effect and record run (M = 3, r₁ 0.2, rtol 1e-12)

| name | computed effect (the record runs reproduce the development runs) | fired | exit |
|---|---|---|---|
| `p0sign` | y equation residual nonzero | P0 | 1 |
| `q1y` | ω₁ = +54.31; λ₁ = 3.0137; K3 −1.1×10⁻⁶, P1 2.6×10⁻⁷ unchanged | K1, K2 | 1 |
| `gauge` | ω₁ = −23.9126; λ₁ = 2.5739; K3, P1 unchanged | K1, K2 | 1 |
| `pgauge` | λ₁ = 3.7078; λ₁(0) = 6.305; K1, P1 unchanged | K2, K3 | 1 |
| `omega1x` | μ₁(boost) = 9.67×10³; K1, K2, K3 unchanged | P1 | 1 |
| `tdc` | μ₁(boost) = 3.152; jets' zero near −0.965 moves to −2.75 | P1, K0 | 1 |
| `jumpsum` | ω₁ = −67.495; λ\* = 3.80; zero near −0.965 moves to −0.35 | K0, K1, K2, K3, P1 | 1 |
| `musign` (flat) | the zeros near −1, −2, −3 are not found | P2 | 1 |
| `q1y` (flat) | μ₁ changes sign at the 10⁻⁵ level; P2 passes | none | 0 |

The declared fire sets of version 1 were wrong for `q1y` and `gauge` (K3 and P1 do not fire, because the mutation
changes the background and the test field alike and the exact modes survive) and for P2 under `q1y` (it cannot fire:
the ε terms rescale S_j and keep the polynomial solutions). The sign and size of the O(ε) terms are tested by P0
(symbolic), K1 and K2 (against CLD's numbers); P1 and K3 test consistency of the test field with the background.

### What failed or disagrees

1. **K1 at M = 5 with #34's refined background** (A): −24.1466 against −24.1485 ± 1.5×10⁻³, at one of four record grid
   points and in both development runs. CLD's stored zero (B) differs from A by 1.8×10⁻¹¹ in A and 5.9×10⁻¹² in B₃ and
   reproduces CLD. ω₁ at M = 5 depends on the last digits of x at the 2×10⁻³ level.
2. **K3 and P1 at M = 5** fail their declared rules (noise floor, above).
3. **r₁ = 0.22 at M = 5 does not converge** (above). The zero finder at r₁ = 0.18 and 0.20 does not settle either: its
   iterates stay within ±3×10⁻⁴ of the zero. The M = 5 numbers are therefore the 8 grid points of two backgrounds, not
   the declared 12.
4. **The acceptance's 10⁻² is not reached** (R1, above).
5. **#34's S₅ and this S₅.** #34's M = 5 zero has S₅ = 6×10⁻⁴ over the same grid, from one background. Here μ₀ has
   1.6×10⁻⁴ over eight points and μ₁ has 0.054: μ₁ amplifies the zero's noise by about 250.
6. **Design errors:** the fire sets above; x of #34 used as the zero (revision 1); P2 cannot test the ε terms.
7. **Incidents:** rewriting `runrec.sh` while a job ran made bash rerun a line (the files `dev_check_M3_a.*` are
   overwritten and not usable); a first jumpsum run crashed on a NaN (the driver now stops instead); one record run
   was killed to stay at four processes (`run_check_M3.rc.killed_first_attempt`) and rerun.

## Exploratory (no declared rule): the M = 5 value without the zero finder's noise

`expl_scan_M5_cld` and `expl_scan_M5_i34` (raw; output file, last section) evaluate the deflated harmonic-1
determinant and μ₁ on 13 values of μ from −1.0026 to −1.0002 (step 2×10⁻⁴) at r₁ = 0.20, rtol 1e-12, for each
background. The determinant is a straight line in μ within its noise (rms 3 against a slope of 1.7×10⁴ to 1.8×10⁴,
i.e. 1.7×10⁻⁴ in μ per point), and μ₁ is a smooth function of μ with slope about +260. Fitting the determinant gives
the zero without the Newton iterates' wandering, and a quadratic fit of μ₁ is read there:

| background | zero by the line fit | μ₁ at that zero | Newton record points (r₁ 0.18, 0.20; rtol 1e-12, 1e-13) |
|---|---|---|---|
| B (CLD's x) | −1.0020444 | −0.1604 | −0.117, −0.126, −0.150, −0.154 |
| A (#34's x) | −1.0019784 | −0.1621 | −0.182, −0.206, −0.212, −0.105 |

The two backgrounds agree to 2×10⁻³ here, against 0.04 between their Newton means. The fit's own uncertainty is about
5×10⁻⁵ in μ (the 13-point line fit of a determinant noise of 1.7×10⁻⁴ per point) and so about 0.013 in μ₁ (×260); this
is an estimate from the fit, not a result of a declared protocol, and it covers one (r₁, rtol) only. It moves μ₁(5)
from −0.157 (the record's mean) to −0.161. It does not change E₅ (0.124), and it changes S₅ from the grid spread 0.054
to about 0.013. **With that S₅ the declared bar is U₅ = 0.124 + 0.013 = 0.137 and |μ₁(5)| = 0.161 exceeds it: the same
rule R3 would say "contradicted", by 0.024.** So the verdict flips with the treatment of the zero finder's noise: the
declared rule with the declared grid says "supported" (margin 0.02), the exploratory estimate says "contradicted"
(margin 0.02). What both say is that |μ₁(5)| ≈ 0.16 is of the size of E₅ = 0.12, i.e. of the M = 3 → 5 step divided by
the calibration, and that the alternating-geometric reading gives a limit of −0.05. The verdict is undecided at this
truncation.

## What the error bars are

- **S_M, the integration half range**, is the half range of a quantity over the grid r₁ ∈ {0.18, 0.20, 0.22} × rtol ∈
  {1e-12, 1e-13} (and, at M = 5, over the two backgrounds). It is noise of the integrator and of the deflation. It is
  not a discretization error, not a fit spread and not an enclosure.
- **E₅**, the truncation estimate, is #34's rule unchanged: |μ₁(5) − μ₁(3)| / (ρ_c − 1) with ρ_c = 19.5, the
  contraction of the λ = 2 error, calibrated on a known answer. It is not a bound, not an enclosure and not a
  fit-choice spread. The observed ratio of the two μ₁ values is the same size as ρ_c (see Result), which is a
  coincidence of two terms until M = 7 exists.
- **The planted noise at M = 5.** The boost has μ₁ = 0 exactly. The code returns 1.8×10⁻³ at M = 5 (1.2×10⁻⁷ at M =
  3). That is the measured noise of a first-order shift of the deflated M = 5 model, independent of S₅.
- **The gauge variant** (the O(1/n) gauge datum 0 instead of −[F²], background re-selected): a second measure of the
  truncation, as in CLD §6. It is a spread over two models of the same order, not a bar.
- Not done: any extrapolation in 1/n or in M used as a result, any rigorous enclosure, M = 7.

## Independence and limits

- **Shared with CLD:** the jet model (`first_order_jet.py`: the series recursion, the right-hand side, the integrator
  settings, the de-mixing), the lateral-sum method and the selection rule. So K1 and K2 test that this driver uses
  them as CLD does (they reproduce CLD's numbers, including the gauge-0 variant of ω₁: −23.81079 at M = 3, CLD's
  stored −23.810790), not that the method is right. The method's own checks are CLD's.
- **New and independent of the jets:** P0 (sympy, from the exact equations) for the test field's O(1/n) equations; the
  driver's deflation and root finding; #34's solver (`mu_inf_stokes.py`) for K0 at M = 3. #34's solver shares only
  `inner_np.py` and the integrator with the jets.
- **Conditional (as CLD's):** that the selection at O(1/n) for the test field is the vanishing of the multiplier of
  the solution with the O(1/n) corrections, and that the outer region contributes only invertible factors at this
  order (CLD `FIRST_ORDER.md` §3, applied to the test field). The test field has no δc, so no gauge datum of its own.
- **Truncated:** M = 3 and 5 harmonics. Two terms. No M = 7 (the zero of the known solution at M = 7 is not available,
  #360).
- **Conditioning at M = 5.** The jumps of the harmonics ≥ 3 leak into the harmonic-1 rows with weights up to 10¹¹. ω₁
  depends on the last digits of the background zero: #34's x and CLD's stored x differ by 2×10⁻¹¹ and give ω₁ =
  −24.1466 and −24.1488. The grid point r₁ = 0.22 does not converge at M = 5.

## Reproduce

```sh
export CLD_CLONE=~/cld360 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1   # CLD at 4a0f3829b, read only
cd notes/wormhole_next                                  # Python with numpy, scipy, sympy, mpmath; raw I34 in ~/raw361/r/I34-mac or $RAW34
python3 mu_first_order.py p0                            # P0, exit 0; --mutate=p0sign exits 1
python3 mu_first_order.py check --M 3 --k0              # K0 K1 K2 K3 P1, exit 0; --mutate=NAME as in the table above
python3 mu_first_order.py check --M 5 --bg cld          # K1 K2 pass, K3 P1 fail (noise floor), exit 1
python3 mu_first_order.py flat                          # P2 (exit 0); --mutate=musign exits 1
python3 mu_first_order.py result --M 3 --r1s 0.2 --rtols 1e-12,1e-13 --second --gauge0 --out FILE
python3 mu_first_order.py result --M 5 --bg cld --r1s 0.2 --rtols 1e-12,1e-13 --noboost --out FILE
python3 mu_first_order.py table RAWDIR > mu_first_order_output.txt     # RAWDIR holds the run_*.jsonl
```

Each M = 3 result point takes about 6 to 8 minutes and each M = 5 point about 9 minutes on the sprite (8 cores, 4
processes at a time); a `check` run takes 5 minutes at M = 3 and 17 minutes at M = 5. The script refuses a CLD clone
with local changes.

## Coordinator's review (#361)

Read: the design as first saved (raw `DESIGN_v1.md`, before any run) and version 2 with revision 1 (before the runs of
record), the results, the report's list of what failed and the diff. The files are those the task names. CLD was read
only, from a clone at 4a0f3829b.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, CLD clone at 4a0f3829b), into raw
`I361-negative-mass-sprite1/mac_review` (`run_review.sh` there):
- `check --M 3 --k0`: exit 0, the 5 checks pass as on the sprite (ω₁ = −23.708935, λ* = 2.006804459, λ₁ = 3.079667).
  The planted exact modes read at the noise level on both machines: θ-shift λ₁(0) −5.6e-7 on the sprite and +1.3e-6
  here, boost μ₁ 1.2e-7 and 5.5e-8, against bars of 1e-3 and 1e-4.
- `check --M 3 --mutate=omega1x`: exit 1, P1 alone fails (μ₁ 9.67e3), as recorded.
- The script finds #34's refined backgrounds at the sprite's path `~/raw361/r/I34-mac` unless `RAW34` is set; it was set
  here.
M = 5 was not rerun.

Remarks.
- μ₁ = +2.12476 at M = 3 (stable to 2e-6) and −0.157 at M = 5 (S₅ = 0.054, E₅ = 0.123). The acceptance "μ₁ to 10⁻²" is
  not met, and the verdict on μ₁ = 0 is undecided. The declared rule R3 says "supported, narrowly" (0.157 against 0.177),
  and an exploratory line fit, not declared, gives "contradicted" by 0.024. Neither is relied on.
- At M = 5 the planted exact modes fail (boost μ₁ 1.8e-3 against 1e-4, θ-shift 1.3e-2 against 1e-3): that is the noise
  floor of the deflated shifts in double precision, and it is the whole of S₅. By AGENTS.md a control that fires stops
  the work at that M, so the M = 5 value is reported, not used for a verdict.
- K1 at M = 5 with #34's refined background fails at one grid point of four; with CLD's stored zero it passes. The rule
  was not loosened.
- r₁ = 0.22 was dropped from S₅ by a rule written after it failed to converge, as the report says.

Status: *numerical evidence* at M = 3; no verdict at M = 5.
