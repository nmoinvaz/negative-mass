# The horizon law of δr at the extremal Simpson–Visser black bounce, a = 2M (#276)

Code [extremal_horizon.py](extremal_horizon.py), output of record [extremal_horizon_output.txt](extremal_horizon_output.txt) (the logs are in negative-mass-raw
`I276-negative-mass-sprite1`). Builds on #248 ([horizon_sector.md](horizon_sector.md)), #261 ([horizon_lemma.md](horizon_lemma.md)), #260
([horizon_literature.md](horizon_literature.md)) and #223 (`bounce.py`, [README.md](README.md)). Status words as in AGENTS.md: the derivations are *checked symbolically*, the solver's laws
are *numerical evidence*. No sentence here says a result is new.

## Design (written before the runs of record)

Fixed before any run of record. Development runs (to get the code working, and to compute each mutation's effect before it is declared
below) are listed as such in the output. Status words as in AGENTS.md. No sentence here says a result is new; the closest prior work is
`horizon_literature.md` §4 and §6 (#260), read, not recalled. Amendments after this point are listed under "Amendments" with the reason.

### The problem

Background: the sourced Simpson–Visser black bounce of #223 (`bounce.py`, [BW22]), units a = b = 1, M = m a, signature −+++:
`R = √(x²+1)`, `A = 1 − 2m/R`, `φ = √2 arctan x` (canonical, ε = −1), `V = 4m/(5R⁵)`, `Λ = 6m/(5R⁵)` (magnetic NED energy density). Field
equations `R_μν = ε∂_μφ∂_νφ + V g_μν + S_μ g_μν`, `S_t = S_x = Λ + rΛ′/2`, `S_θ = Λ`, `ε□φ = V_φ`. Extremal member m = 1/2 (a = 2M):
`A ≈ x²/2`, a double zero at the throat x = 0, R′(0) = 0, κ = 0. Radial (l = 0) perturbations (δr, δF, δφ) in a double-null chart.

### The chart at κ = 0

Static null coordinates `u = t − x*`, `v = t + x*`, `dx* = dx/A`. For m = 1/2, `x* = x − (1+R)/x + asinh x = P(x)/x`,
`P = x² − 1 − R + x asinh x`. The Laurent series of x* has only odd powers (R is even and analytic), so there is no logarithm, unlike extremal
Reissner–Nordström. H⁺ is u = ∞. The chart is **(v, U) with U = −1/u**:

- `x* = (1+vU)/(2U)`, so `s := 1/x* = 2U/(1+vU) = x/P(x)`. The function x/P is analytic and odd at x = 0, so x(v, U) is analytic across U = 0
  (U > 0 is the region x < 0 beyond the throat; the chart has no bifurcation surface).
- Metric `−2E dU dv + r²dΩ²` with `E = e^{−F} = A/(2U²) = 2P(x)²/(R(R+1)(1+vU)²)`. At U = 0: x = 0, P = −2, E = 4: finite and nonzero.
- Jets: `x_v = A/2`, `x_U = −E`, `r_v = R′A/2`, `r_U = −R′E`, `F_v = −A′/2`. On U = 0: r_v = r_U = φ_v = F_v = 0, and `r_UU = 16`.
- The Killing field is `T = ∂_v + U²∂_U`, equal to ∂_v on H⁺ and with `∇_T T = 0` there (κ = 0). v is an affine parameter along H⁺.

What it shares with #248's scheme: the double-null form `−2e^{−F}dp dq + r²dΩ²`, the three evolution equations and two constraints (n = 2, ε = −1), the
linearization `U_pq = B0 U + Bp U_p + Bq U_q`, U = (δr, δF, δφ), whose coefficients depend on the background only through the jets
(r, r_p, r_q, φ_p, φ_q, e^{−F}, V, V_φ, V_φφ), and the cell scheme of `linear._cell` (second order, cell-centre averages), and the data
construction (δφ a pulse, δF = 0, δr from the linearized constraint along the ray with corner constants). What differs: the chart (v, U) instead of
(V = e^{κv}, U), because κ = 0; the background jets; and the NED source (the extra Λ terms, absent from #248's potential-only system).
The non-extremal planted contrast uses `U = −e^{−κu}`, i.e. `Π̃ = −U e^{κv} = e^{2κx*}`, the Kruskal-type chart without S, in the same code.

### Hypotheses (not claims)

H1. On U = 0, `δC_vv = δr_vv` (r_v = F_v = φ_v = 0 there; NED has T_vv = 0), so `δr_H = c₁ + c₂ v`. Both are gauge invariant because
R′(0) = 0, so r_v = r_U = 0 on H⁺ and every pure gauge has `δr_H = 0`. For data zero on H⁺ before some v, c₁ = c₂ = 0 (class R).
H2. The gauge-invariant combination is `Ỹ = δr − (R′/φ′)δφ`, `R′/φ′ = xR/√2`, which is 0 at x = 0, so `Ỹ_H = δr_H`.
H3. The transverse derivatives `∂_U δr`, `∂_U δφ` on H⁺ are gauge dependent (`∂_U L_ξ r = η(0)·16` on H⁺) and their v-law is to be read, not assumed.

### Planted cases and controls (written down first)

| id | what | known answer | pass rule |
|---|---|---|---|
| P1 | exact pure gauge `L_ξ(member)`, `ξ = ξ(v)∂_v + η(U)∂_U`, m = 1/2, through the solver: both rays from the exact fields, march, compare on the whole rectangle | `δr = ξr_v + ηr_U`, `δφ = ξφ_v + ηφ_U`, `δF = ξF_v + ηF_U − ξ′ − η′`. On H⁺: δr_H = δφ_H = 0 exactly; `∂_Uδr_H = 16 η(0)` | relative max error (to max\|exact\|) after Richardson of the pairs (k, k+1) at the two finest pairs ≤ 1e-8; raw Cauchy ratio of the errors in [3.8, 4.2]; `max\|δr_H\|` ≤ 1e-8 of the field maximum after Richardson; `∂_Uδr_H` within 1e-6 of 16η(0) |
| P2 | exact pure gauge at m = 0.52 (κ = 0.1321, x_h = 0.2857, R′(x_h) = 0.2857/1.04 ≠ 0), through the same solver, Kruskal-type chart | `δr_H = −η(0)R′(x_h)K e^{κv}`, `K = 2 x_h R_h e^{−2κ(x_h + 2m asinh x_h)}`, `R_h = 2m`; `Ỹ_H = 0` | the fit `c₁ + c₂e^{κv}` returns c₁ = 0 and the known c₂ to 1e-8 relative after Richardson; Ỹ_H max ≤ 1e-8 |
| P3 | the non-extremal member, class L data | law `c₁ + c₂ e^{κv}` (#248/#261) | exponential-fit residual falls ×4 per halving; the linear-fit residual does not fall (stays above 10× the exponential's at the finest level) |
| C1 | class R at m = 1/2 (a pulse on the ray U = U₀, support v ∈ [3, 9], zero on the ray v = 0) | δr_H ≡ 0 (H1, from δr_vv = 0 and zero values before the support) | max \|δr_H\| / max \|δr\| falls ×4 per halving to ≤ 1e-6 at the finest level |
| C2 | the symbolic static-mode check against `bounce.py` | the time-independent solutions of the chart's linearized system have Ỹ obeying `bounce.py`'s W = 0 equation | residual identically 0 after the constraint |
| C3 | independent transport of c₁, c₂ along the data ray v = 0 (no 2D solver) | `c₂ = δr_v(0, 0)` from the ODE `∂_U(U_v) = B0 U + Bp U_v + Bq U_U` integrated from U₀ to 0 with the ray data and the U₀-ray derivative | agrees with the 2D fit to 1e-6 relative at the finest level, class L and G |

A control that fires on real data (C1 ≠ 0, the linear fit not converging for m = 1/2, P1 or P2 failing) stops the work until the cause is known.
No threshold is changed to pass a check.

### Grids

Rectangle for m = 1/2: v ∈ [0, 12], U ∈ [−0.06, 0.06] (1 + vU ≥ 0.28, so x ≲ 0.8 on the exterior ray). Levels k = 0…5, `Nv = 120·2^k`,
`Nu = 24·2^k` (h_v = 0.1/2^k, h_U = 0.005/2^k); the horizon is the node i = Nu/2. Level 5 has 3.0e6 cells. The finest run is timed first.
Contrast m = 0.52: same rectangle. Data: class L, a Gaussian δφ pulse of amplitude 1e-3, centre U = 0, width 0.015, on the ray v = 0; class R, centre
v = 6, width 1.0, on the ray U = U₀; G = both; A0, A1R, A1L: corner constants 1e-3 in δr, δr_v, δr_U (the classes of #248).

### What is read

1. `δr_H(v)`: polynomial fits of degree 0 to 3 in an orthonormal basis; the form is the lowest degree whose residual falls ×4 (3.5 to 4.5) per
   halving and whose next coefficient falls. Reported with c₁, c₂ at each level, Richardson of the pairs, and the largest quadratic coefficient.
2. `Ỹ_H` (equal to δr_H at m = 1/2; at m = 0.52 `δr_H − g_h δφ_H`).
3. `∂_Uδr`, `∂_Uδφ`, `∂²_Uδr` on H⁺ against v, by the 4th-order stencil across U = 0: classes L, R, G, and the pure gauge P1 (closed form). Exploratory
   (numerical evidence); compared in words with §4 of `horizon_literature.md` (test fields on extremal horizons; transverse derivatives).

### Checks and their mutations

Declared effects are *predictions*. Each mutation is run in development first; the observed fired set is recorded beside the prediction in the
note, and any difference is reported as a difference.

D-series (`extremal_horizon.py derive`, sympy, exact):

| id | check | mutation | predicted to fire |
|---|---|---|---|
| D1 | the chart's background (any w(U), E = A/(2w), x_v = A/2, x_U = −E) solves the three evolution equations and both constraints derived by brute force from the metric, for m symbolic | `d_lam` (Λ dropped in the angular equation), `d_V` (V coefficient 3/5) | D1 |
| D2 | chart regular at U = 0, κ = 0: series of x, E, r, φ, F_U in (v, U) analytic; E(v,0) = 4; no logarithm | `d_chartw` (w = −U, the κ ≠ 0 form) | D2 |
| D3 | horizon: r_v = r_U = φ_v = F_v = 0 at U = 0; δC_vv = δr_vv; r_UU = 16 | `d_shift` (throat at x₀ = 0.1) | D3 |
| D4 | the linear system equals the derivative of the nonlinear right-hand sides; at Λ = 0 it equals the entries of `horizon_sector.coefK` (transcribed) | `d_cross`, `d_ned` | D4 |
| D5 | pure gauge solves the linear system and constraints for generic ξ(v), η(U); Ỹ invariant | `d_gsign` (sign of ξ′ + η′) | D5 |
| D6 | time-independent solutions: Ỹ obeys `bounce.py`'s W = 0 equation up to a multiple of the constraint; numeric Ṽ against `bounce.Bg.Vhat` | `d_ned`, `d_master` (coefficient of Y′) | D6 |
| D7 | closed forms: sub-extremal K, c₂ of P2, κ, and Π̃(x) = e^{2κx*} against ∫dx/A | `d_K` (K without the exponential) | D7 |

N-series (`extremal_horizon.py check`, numerical):

| id | check | mutation | predicted to fire |
|---|---|---|---|
| N0 | background jets of the code against central differences of r(v,U) and the nonlinear equations at 20 points | `k_E` | N0 |
| N1 | P1 | `k_E` (E ×1.01 in the solver's coefficients), `k_ned`, `k_cross`, `k_dF` (ξ′ sign in the data) | N1 |
| N2 | the horizon law of the six classes at m = 1/2 (degree selection, convergence) | `k_con` (ray constraint sign), `fit_deg0` | N2 |
| N3 | P2 and P3 at m = 0.52 | `k_E`, `k_kappa` (κ ×1.1 in the exponential fit) | N3 |
| N4 | C1 | `k_con` | N4 |
| N5 | C3 | `tr_sign` | N5; `k_E` does not fire it (it shares the coefficients) |
| N6 | the transverse-derivative laws of P1 against the closed form | `k_E` | N6 |

### What this will not show

A Cauchy slice to spatial infinity (the full-slice problem of #258) is not built: data are characteristic, on two rays, as in #248. Nonlinear
fate; polar modes; the late-time limit v → ∞ beyond v = 12. The solver's laws are *numerical evidence*; the derivations are *checked
symbolically*.

### Amendments (after the design above was saved; reasons given, no threshold loosened)

1. **P1's closed forms on H⁺ (design error).** The design table says δr_H = δφ_H = 0 for the pure gauge. δr_H = 0 is right (r_v = r_U = 0 on H⁺). δφ_H is not
   zero: φ_U = −Φ′E = −4√2 on H⁺ although r_U = 0, so `δφ_H = η(0)φ_U = −4√2 η(0)`, constant in v. Found while deriving the transverse closed forms, before any run of
   record. The corrected closed forms, `δF_H = 2vη(0) − ξ′ − η′(0)`, `∂_Uδr_H = 16η(0)`, `∂_Uδφ_H = −4√2η′(0) + 8√2η(0)v`, and the invariant `∂_UỸ_H = ∂_Uδr_H + 2√2δφ_H = 0`
   are checked symbolically in D8 and against the solver in N6. P1's pass rule is unchanged. The design's hypothesis H3 (transverse derivatives are gauge dependent) holds;
   the invariant read for them is `∂_UỸ_H`.
2. **Checks added after the design:** D6b (the Y equation's potential against `bounce.Bg.Vhat`), D8 (pure gauge on H⁺, series), D9 (the horizon equations
   `∂_v∂_Uδr = −2δr_H`, `∂_v∂_Uδφ = −2δφ_H + 4√2 ∂_vδr_H`), N7 (D9 in the evolved solutions). Their mutations: D8 `d_gsign`; D9 `d_ned`; D6b `d_master`, `d_ned`; N7 `k_E`, `k_ned`.
   They came from the first development runs, which showed that c₂ = 0 for δφ pulses (below) and that the transverse derivative obeys an exact law.
3. **N2's rule as coded.** The design reads the form per class as the lowest degree whose residual falls ×4. The first draft of the check required c₂ ≠ 0 in every class; it failed on
   classes L and G, where c₂ = 0 to 1e-16 (transport: 4e-21). That draft was stricter than the design, not a loosened threshold. The run of record applies the design's rule: every class has
   a polynomial law of degree ≤ 1 (residual ×4, quadratic coefficient falling), the form is stated per class (linear when c₂ span > 1e-6 max|δr_H| and the constant fit is rejected by 10×, constant
   otherwise), and at least one class is linear.
4. **N0's finite-difference step.** The first development run used h = 2e-3 in U for the 5-point stencil and gave 1.4e-6 for the jets against the bar 1e-8. The jets were right: the stencil's
   truncation error falls ×16.0 per halving (5.5e-7, 3.4e-8, 2.1e-9, 1.3e-10 at h = 2e-3 … 2.5e-4). The run of record uses h_U = 2.5e-4 (h_v = 2e-3). The bars are unchanged.
5. **N7's scale.** The first draft divided the identity's error by max|∂_Uδr_H|. For class R that is truncation noise (error ratio 1.19, not falling). The scale is now the larger of
   max|∂_Uδr_H| and max|δr|/ΔU. The other classes' numbers did not change.
6. **Process count.** For about five seconds a fifth process ran (an exploratory `long` run started while four were busy). It was killed at once.
7. **D6 at fixed m.** The first D6 kept m symbolic. Its sympy run did not finish in over 20 minutes (two runs, one cut off by the session ending), so D6 now runs at the exact
   rationals m = 1/2 and m = 7/10 with t = e^y and W symbolic (D6, D6′). The first complete run, at m = 1/2, failed on its own "no U in any coefficient" test: C_vv and C_UU
   carry overall powers of U through E. The test now asks for U-free vectors up to an overall factor (the span test, which is the content, passed in that run and does not
   depend on it).
8. **`d_shift` is run on D1–D3 only.** With the shifted radius `√((x−x₀)²+1)` sympy did not finish D5 in 7 minutes. D3 is the check it targets; D1 also fires (the shifted background is not a solution).
9. **The session was cut off at about 05:17 UTC** (process group ended, no exit lines). Lost: the first D6 run, development mutation runs `k_E`, `k_ned`, `k_cross` (exit 135) and a development
   `long` run (empty log). All were rerun (D6 in the form of item 7; the three mutations in development and again as runs of record). No run of record had started. Nothing in the
   design's pass rules changed because of the cut. Development logs are in the raw folder under `dev/`.
10. **Predictions that were wrong** (design table, "predicted to fire"): `k_E` was predicted not to fire N5 (it shares the coefficients with the transport) and does fire it, together with N2 and
    N4: with E scaled, the solution no longer satisfies the constraint, so the horizon values are not linear and the fit differs from the transport value. Table of declared against observed
    below.

## Answer

**At a = 2M, δr on H⁺ is exactly `c₁ + c₂ v`: a polynomial of degree at most one in the advanced time v.** It is the constant `c₁` when `c₂ = 0`, linear when `c₂ ≠ 0`, and zero when the data
vanish before some v on the crossing (class R). There is no higher power and no exponential. (c₁, c₂) are gauge invariant under every linear diffeomorphism, so there is nothing to subtract:
the quantity read is `δr_H`, which equals the invariant `Y_H` with `Y = δr − (xR/√2)δφ`, because `R′ = 0` at the throat horizon.

- *Checked symbolically* (D3, D5, D8): on U = 0 the linearized C_vv is δr_vv (r_v = F_v = φ_v = 0, NED has T_vv = 0), so δr_H = c₁ + c₂v for all v. Every pure gauge has δr_H = 0 (r_v = r_U = 0).
- *Numerical evidence* (N2, N4, N5, levels 4 to 6, Richardson of 5 and 6): the degree-1 fit residual falls by 4.0 per halving for all five classes and the quadratic coefficient falls with it.

  | class | data | c₁ | c₂ | form of δr_H |
  |---|---|---|---|---|
  | L | δφ pulse on the ray v = 0, centred on H⁺ | −7.476634e-05 | −1.16e-16 (transport: 4.0e-21) | constant |
  | G | L and a pulse on U = U₀ at v = 6 | −7.476634e-05 | 3.3e-16 | constant |
  | A0 | corner δr = 1e-3 | 1.025323e-03 | −1.094161e-04 | linear |
  | A1R | corner δr_v = 1e-3 | −2.4e-13 | 1.026211e-03 | linear |
  | A1L | corner δr_U = 1e-3 | 6.552227e-05 | −3.694360e-06 | linear |
  | R | pulse on U = U₀ at v = 6, nothing on v = 0 | 0 | 0 | zero (max \|δr_H\| / max \|δr\| = 2.1e-07 at level 6, falling ×4.0) |

  So c₂ is free (A0, A1R, A1L), but a δφ pulse alone gives c₂ = 0 to 1e-16 in the solver and 4e-21 in the independent transport (N5, agreement 1e-11 relative to the size of δr_H). The cause is not derived here.
- **Transverse derivative** (D9 *checked symbolically*, N7 numerical): on H⁺, `∂_v∂_Uδr = −2δr_H`, so `∂_Uδr_H = D₀ − 2c₁v − c₂v²`: quadratic in v when c₂ ≠ 0, linear when c₂ = 0 ≠ c₁,
  constant for class R. Class A1R: `D₀ = 1.5e-12`, coefficients (0, −1.02621e-03 v²), as the law says. D₀ is gauge dependent (a pure gauge adds 16η(0)); −2c₁ and −c₂ are not.
  Also `∂_v∂_Uδφ = −2δφ_H + 4√2 ∂_vδr_H`. No closed law for δφ_H(v) follows (class L: 9.999999e-04 at v = 0, 6.857346e-04 at v = 12, not a polynomial in the degree-4 fits).
- **Contrast, m = 0.52 (κ = 0.132053)**: δr_H = c₁ + c₂e^{κv} (class L: exponential-fit residuals 4.9e-08, 1.2e-08, 3.1e-09, ×4.0; the linear fit stays at 1.2e-01), the law of #248 and #261. The pure gauge there is
  `δr_H = −η(0)R′(x_h)K e^{κv}`, c₂ = −4.2019256869e-03 reproduced to 1.0e-12 (relative); c₂ is gauge there and Y_H = 0. At κ → 0, `(e^{κv} − 1)/κ → v`: the extremal law is the limit of #248's.
- **Planted case** (N1): the exact pure gauge through the solver, Richardson errors relative to the field maximum 4.95e-11 (levels 4, 5) and 4.17e-12 (5, 6), against the bar 1e-8. The raw errors at level 6 are 1.3e-07, 9.8e-07 and 2.5e-07 (dr, dF, dφ), falling ×4.0 per halving: the raw values alone do not reach 1e-8.

The acceptance items: the law and its form (above); the pure-gauge solution reproduced to 1e-8 (after Richardson, two pairs); every check has a mutation (table below).

```
   U
   ▲   interior side (x < 0)
   │
 0 ┼═════════════════════════════════════════►  v      H⁺ (U = 0):  δr_H = c₁ + c₂ v
   │                                                      ∂_Uδr_H = D₀ − 2c₁ v − c₂ v²
   │   characteristic rectangle  v ∈ [0, 12],  U ∈ [−0.06, 0.06]
   │   data on the ray v = 0 (classes L, A0, A1L, A1R) and on the ray U = U₀ = −0.06 (class R)
−0.06 ┴  U = U₀  (exterior side, x ≈ 0.24 at v = 0)
```

## The chart (checked symbolically: D1, D2, D3)

For m = 1/2, `x* = ∫dx/A = x − (1+R)/x + asinh x = P(x)/x`, `P = x² − 1 − R + x asinh x`. R is even and analytic, so x* has only odd powers about x = 0 and no
logarithm (extremal Reissner–Nordström has one). With `u = t − x*`, `v = t + x*` the horizon H⁺ is u = ∞, and the chart is `(v, U)`, `U = −1/u`:

```
x* = (1 + vU)/(2U)      s := 1/x* = 2U/(1 + vU) = x/P(x)        (analytic and odd in x, so x(v, U) is analytic through U = 0)
E = e^{−F} = A/(2U²) = 2P(x)²/(R(R+1)(1+vU)²)                   E(v, 0) = 4
x_v = A/2,  x_U = −E,  r_v = R′A/2,  r_U = −R′E,  F_v = −A′/2,  F_U = E(2P′/P − R′/R − R′/(R+1)) + 2v/(1+vU)
```

D1 checks that these jets, for a generic reparametrization `E = A/(2w(U))`, solve the three evolution equations and both constraints that a brute-force Ricci tensor of
`−2E dU dv + r²dΩ²` gives, with the NED source, m symbolic. D2 checks the series: x, r, E are polynomials in U with coefficients polynomial in v, E(v,0) = 4, x_U = −E, r − 1 = O(U²),
and that `A/(2U²)` equals the closed form of E. The mutation `d_chartw` (w = −U, the κ ≠ 0 form) gives E(v,0) = 0. U > 0 is the region x < 0 beyond the throat; the chart has no bifurcation surface.
On U = 0: r_v = r_U = φ_v = F_v = 0, and r_UU = 16, φ_U = −4√2, F_U = 2v.

What it shares with #248's scheme: the double-null form, the three evolution equations and two constraints (n = 2, ε = −1), the linearization `U_vU = B0 U + Bv U_v + BU U_U`
(D4: its entries equal `horizon_sector.coefK` at Λ = 0), the cell scheme of `linear._cell` and the ray data. What differs: the chart, the jets, and the NED terms (`B0[0,0], B0[0,1], B0[1,0], B0[1,1]` only).

## The equations and the static check against `bounce.py` (checked symbolically: D4, D5, D6, D6b, D9)

- D4: `r_vU = −(r_v r_U + E/2)/r + (V+Λ) r E/2`, `F_vU = −2(r_v r_U + E/2)/r² − φ_vφ_U − (rΛ_r/2)E`, `φ_vU = −(r_vφ_U + r_Uφ_v)/r + E V_φ/2` and `C_vv = r_vv + F_v r_v − (r/2)φ_v² = 0`
  (NED has T_vv = 0). Linearized with the jets of the chart.
- D5: the exact pure gauge `δr = ξ r_v + η r_U`, `δφ = ξφ_v + ηφ_U`, `δF = ξF_v + ηF_U − ξ′ − η′` solves the linearized system and both constraints for generic ξ(v), η(U), w(U).
  `Y = δr − (xR/√2)δφ` is zero on it. `R′/Φ′ = xR/√2` vanishes at x = 0, so `Y_H = δr_H`.
- D6: for perturbations `e^{Wt} f(x)` of the chart's system (t = (u+v)/2, W symbolic), the residual of `bounce.py`'s equation for Y lies in the span of `C_vv`, `C_UU`. At W = 0 the two
  constraints coincide and the residual is not in their span: a static solution carries the extra static term of #232's Part C (`u_pm + V̂u/2 = M`, M static). So `bounce.py`'s static-mode equation
  is the W → 0 limit of the chart's system with M = 0, not of every time-independent solution. D6b: the potential V̂ from the same coefficients equals `bounce.Bg.Vhat`.
- D9: on U = 0 the linearized rows reduce to `∂_v∂_Uδr = −2δr_H` and `∂_v∂_Uδφ = −2δφ_H + 4√2 ∂_vδr_H`.

## Gauge (checked symbolically: D3, D5, D8; numerical evidence: N1, N6)

On H⁺, r_v = r_U = 0, so for every linear diffeomorphism `L_ξ r = 0` there: **δr_H is gauge invariant, not only under the residual null reparametrizations. Y_H = δr_H** (g = 0 at x = 0). The
gauge-invariant combination is `Y = δr − (xR/√2)δφ`. On H⁺ the pure gauge has `δφ_H = −4√2η(0)`, `∂_Uδr_H = 16η(0)`, `∂_Uδφ_H = −4√2η′(0) + 8√2η(0)v`, `δF_H = 2vη(0) − ξ′ − η′(0)` (D8), so the transverse
derivatives and δφ_H are gauge dependent and `∂_UY_H = ∂_Uδr_H + 2√2δφ_H` is the invariant for them. At m = 0.52 (R′(x_h) ≠ 0) the same shift gives `δr_H = −η(0)R′(x_h)K e^{κv}`: c₂ is pure gauge there, as in the lemma of #261.

## What was run and found

### The pure-gauge solution, the closed forms (D8, N1, N6)

`δr = ξ r_v + η r_U` etc. with `ξ = 0.03(1 + 0.05v)`, `η = 0.03(1 + 4U)`. On H⁺ it gives `δr_H = 0`, `δφ_H = −4√2η(0)`, `δF_H = 2vη(0) − ξ′ − η′(0)`, `∂_Uδr_H = 16η(0)`, `∂_Uδφ_H = −4√2η′(0) + 8√2η(0)v`,
`∂_UY_H = 0`. The solver returns these to 2.6e-12, 4.6e-12, 7.8e-11, 3.5e-11 and 7.6e-11 (relative, Richardson of levels 5 and 6; N6).

### Cost

The finest level (6: 7680 × 1536 cells, 11.8e6) takes 4.9 s for a march plus ray data. The whole of `check` takes 114 s.

### Aretakis-type comparison

[Are11a], [Are11b] (test scalar on extreme Reissner–Nordström), [Are15] and [LMRT13] (`horizon_literature.md` §4): the field's transverse derivatives do not decay or grow as a power of v, for generic data on a slice crossing H⁺,
and in [LMRT13] also for data supported outside the horizon. Here δr is a metric variable and its horizon value is a polynomial of degree one because of δr_vv = 0, not a power-law tail; its transverse derivative is a polynomial of degree
two. For data supported away from the crossing (class R) δr_H ≡ 0 and ∂_Uδr_H stays zero: the sector that carries the polynomial growth is the one with c₁ or c₂ nonzero, which needs data at the crossing (corner δr, δr_v, δr_U or a δφ pulse for c₁).
For δφ and the invariant `∂_UY_H` there is no closed law; in the long run (v ≤ 60, U ∈ [−0.015, 0.015], levels 3 to 5, `long.log`) class R gives δφ_H = −5.4e-05 (v = 10) to −1.0e-05 (v = 60) and ∂_Uδφ_H from −3.1e-03 to 7.4e-06,
so no growth of the transverse derivative of δφ up to v = 60 for that class; class L gives ∂_Uδφ_H = −3.5e-02 at v = 50 and 60 (saturating, since δφ_H → 0) and ∂_Uδr_H = −3.6e-03 + 6.4e-05 v. This is *numerical evidence* on a finite range
and one data family; it is not a statement about v → ∞. The potential of the phantom field and the NED term give δφ a mass-like term (−2δφ_H above), so [Are11a]'s conservation law for a massless field does not carry over. Nothing here is a claim of priority.

## The checks

D-series (`extremal_horizon.py derive`, 12 of 12; D6 and D6b at m = 1/2 and 7/10) and N-series (`check`, 9 of 9): see `extremal_horizon_output.txt`. N-series bars: N0 jets 1e-8 (3.4e-10), equations 1e-6 (1.6e-09), matrices 1e-12 (4.2e-16); N1 as above;
N3a c₂ to 1e-8 (1.0e-12); N5 1e-6 (≤ 1.1e-10); N6 1e-6 (≤ 7.8e-11); N7 1e-5 (≤ 5.4e-06 at level 6).

### Mutations: declared (the design's table) against observed (runs of record, `mutations.log`)

```
mutation   declared to fire             observed fired                           exit  declared <= observed
d_lam      D1                           D1, D5, D6, D6b                             1  yes; also fired: D5, D6, D6b
d_V        D1                           D1, D5, D6                                  1  yes; also fired: D5, D6
d_chartw   D2                           D2                                          1  yes
d_shift    D3                           D1, D3                                      1  yes; also fired: D1
d_cross    D4                           D4, D5                                      1  yes; also fired: D5
d_ned      D4, D6, D9, D6b              D4, D5, D6, D6b, D9                         1  yes; also fired: D5
d_gsign    D5, D8                       D5, D8                                      1  yes
d_master   D6, D6b                      D6, D6b                                     1  yes
d_K        D7                           D7                                          1  yes
k_E        N0, N1, N3, N6, N7           N0, N1, N2, N3a, N3b, N4, N5, N6, N7        1  yes; also fired: N2, N4, N5
k_ned      N1, N7                       N0, N1, N2, N3a, N3b, N4, N5, N6, N7        1  yes; also fired: N0, N2, N3a, N3b, N4, N5, N6
k_cross    N1                           N0, N1, N2, N3a, N3b, N4, N5, N6            1  yes; also fired: N0, N2, N3a, N3b, N4, N5, N6
k_dF       N1                           N1, N3a, N6                                 1  yes; also fired: N3a, N6
k_con      N2, N4                       N2, N4, N5                                  1  yes; also fired: N5
fit_deg0   N2                           N2                                          1  yes
k_kappa    N3                           N3a, N3b                                    1  yes
tr_sign    N5                           N5                                          1  yes
17 of 17 mutations fire what was declared
```

Every mutated run exits 1. The declared set is contained in the observed set at all 17; the extras are listed. Predictions that were wrong: `k_E` also fires N5 (item 10 of the amendments). Extras such as `d_lam` firing D5 and D6 follow from the
mutated background no longer solving the equations the later checks use. The declared column is the design's table plus the checks added by amendment 2 (D6b, D8, D9, N7). Development runs computed the effects of the eight numeric mutations and of `d_lam`, `d_V`, `d_chartw`, `d_cross`, `d_gsign`, `d_K` (on D1–D5, D7–D9; D6 was too slow then) and `d_shift` (D3) before the runs of record, with the same fired sets on the checks they ran. **`d_ned` and `d_master` were not run in development**: their effect on D6 was computed for the first time in the runs of record, after the design declared it. That is a gap against the acceptance item "effect computed before it is declared" for those two.

## What this does not show

- A Cauchy slice to spatial infinity: the data are characteristic, on two rays of a finite rectangle (#258's full-slice problem for the extremal member is open). "Supported away from the horizon" means zero on the ray v = 0 and a pulse on U = U₀ away from the crossing; two-sided data on a full slice can carry c₂ ≠ 0 through the constraints (#258, for the c = −1 member).
- Why a δφ pulse gives c₂ = 0 exactly. It holds to 1e-16 (solver) and 4e-21 (transport) for pulses of two widths and centres (0.015 at U = 0, 0.01 at U = −0.03) and at v₀ = 0 and 3 (development run `dev/c2explore.log`, not in the checks).
- The limit v → ∞ (v ≤ 12; v ≤ 60 in the exploratory long run, whose c₂ for class A1R differs from the main run's because the rectangle, hence the corner U₀, differs), higher transverse derivatives, the nonlinear problem, other sources ([BW22]'s RN-SV), polar modes.
- That the linear solutions are regular across H⁺ in the sense of [BIK26] §VI: the chart is analytic across U = 0 and the solutions are finite there at every finite v with polynomial growth; the paper's definition is not applied.
- D6 and D6b are at m = 1/2 and 7/10, not symbolic in m. `d_shift` was not run through D5 or D8.

## Recommended follow-ups

1. **A full-slice datum at a = 2M** (as #258): compact δφ and ∂_Nδφ away from the throat, constraints solved to both ends; read c₁, c₂. *Acceptance:* c₂ from the slice equals the evolved horizon fit to 1e-6; a wrong asymptotic condition changes c₂.
2. **Derive why c₂(δφ pulse) = 0**, or find the data class where it fails. *Acceptance:* a statement checked symbolically, with a mutation that breaks it.
3. **Late v and the hierarchy** `∂_U^kδφ_H`, k = 2, 3, with a compactified v: whether δφ_H has a power-law tail and what the transverse derivatives do.
4. **The limit m → 1/2⁺** of the family: c₂e^{κv} → polynomial with matched data in one chart, and [BIK26]'s common rate M·0.10121 against this law.
5. **The nonlinear fate** of the linear area growth `δA = 8π(c₁ + c₂v)` (#250).

## Reproduce

From this directory, `~/venv/bin/python`, one thread, `nice -n 10`:

```
extremal_horizon.py derive [--only=D6] [--mutate=d_lam|d_V|d_chartw|d_shift|d_cross|d_ned|d_gsign|d_master|d_K]     # 12 checks; minutes (D6 is the slow one)
extremal_horizon.py check  [--only=N2,N5] [--mutate=k_E|k_ned|k_cross|k_dF|k_con|fit_deg0|k_kappa|tr_sign]          # 9 checks, 114 s
extremal_horizon.py table | long | time | mutations DIR
```

`extremal_horizon_output.txt` is `derive`, `check`, `table`, `long`, `time` and `mutations` of the runs of record (raw `I276-negative-mass-sprite1`, `exit_codes.txt`). The code's sha256 is in that folder; the committed `extremal_horizon.py` has it.

## Coordinator's review (#276)

Read: the design (saved 04:45 UTC on 2026-12-24 as `DESIGN.md` before any run of record; the agent was cut at 05:17 and resumed,
and no run of record had started), the amendments, the report and the diff. The files are those the task names.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), from this directory, into
raw `I276-negative-mass-sprite1/mac_review`:

- `extremal_horizon.py check`: 9 of 9 pass, exit 0, 173 s. Every verdict line equals the sprite's. c₁ and c₂ of A0, A1L, A1R's c₂
  and the P2 contrast agree to their printed digits. The values that differ are at the roundoff floor: P1's Richardson errors
  (4.94e-11 and 4.38e-12 against 4.95e-11 and 4.17e-12, bar 1e-8), c₂ of L and G (about 1e-16) and c₁ of A1R (about 2.35e-13).
- One mutation, `check --mutate=k_cross`: exit 1, failing N0, N1, N6 and N2, the same set as on the sprite.

Not rerun: `derive`, `table`, `long`, `time` and the other 16 mutations. As the report says, two acceptance points are met only in
part: the pure gauge reaches 1e-8 after Richardson, not raw (raw errors 1.3e-7 to 9.8e-7 at level 6); and the effect of `d_ned`
and `d_master` was not computed before they were declared (both fire in the runs of record). c₂ = 0 for δφ pulses is
observed, not derived.
