# #575: the overlap lower bound of #109 for x₁ < x_neg(l)

Notation, setting and the facts used are those of [overlap109.md](overlap109.md) §0–§1 (units |M| = 1, c = (l+2)(l−1), ω = c(c+2)/12,
P = V̂ + ω², ψ″ = Pψ, ψ_l = unit mode in L²(dx), x_s < x_low < x_* < x_neg, ψ_max = max ψ). Status words follow AGENTS.md.
`overlap109.md` is not edited. This note reuses its code unchanged (below) and its Lemma R, Lemma G and Lemma S′.

The overlap is a_l = ⟨ψ_l, h⟩ for h ≥ 0 supported in [x₁, ∞), and now x₁ may lie anywhere left of x_neg(l).

## 0. Result

| # | statement | status |
|---|---|---|
| L | leftward staircase: u = ψ′/ψ ≤ G_k at the grid points, and ln ψ(y_{k+1}) − ln ψ(y_k) ≤ ln φ_k(d_k), φ_k = cosh a_k d + (G_k/a_k) sinh a_k d | *proved*; its algebra *checked symbolically* (S1–S3, S5) |
| V | V̂ = W(r)/(r⁴χ(r)²) with W a polynomial with exact rational coefficients (no pole at r_s) | *checked symbolically* for generic χ (S4); W's divisibility by (cr − 6) asserted in exact rationals per l |
| O′ | for every l ≥ 2 and every grid point x₁ < x_e (x_e ≥ x_neg certified): ln a_l ≥ −½ ln(x_e + 1/(2ω)) − Λ_eff + ln D′ | *proved*, given the facts of overlap109.md §1; Λ, D′ *certified* per l (interval arithmetic) |
| CA1 | at l = 2, 4 the bound holds, 2.04 and 2.50 nats below the true ln a_l (also l = 3: 2.11, l = 5: 4.15) | bound *certified*, true overlaps *numerical evidence* (mp quadrature) |

The issue's two acceptance items are met: a lower bound with explicit constants for x₁ < x_neg(l), its steps checked
symbolically with a mutation for each, and the bound holds at CA1's rows l = 2 and 4 with a gap of 2.04 and 2.50 nats,
far inside the 10-nat limit for "weak".

Not covered: nothing in l = 2..40 at CA1's data (l ≥ 6 stays with Theorem O of overlap109.md, which needs x₁ ≥ x_neg). Not done: a
statement uniform in l for x₁ < x_neg(l) (§6). The bound for a given l is a computation, as the per-l constants of Theorem O are.

## 1. What is reused

| from | what | how |
|---|---|---|
| `overlap109_lib.py` (unchanged) | `iv`, `x_of_r`, `psi_sign` (exact sign of Ψ), `r_bracket`, `hat_stair` and `hat_R` (Lemmas S and S′, for R_*), `overlap_ca1` | imported |
| `modes.py` (unchanged) | `chi_coeffs`, `omega`, `cc`, `Vhat`, `w_of`, `psihat_unnorm`, `norm_psihat` | W is built from `chi_coeffs`; the others are the exact references of R1–R4 |
| `causal.py` | not run; its code path is `overlap_ca1` (overlap109.md §6), compared with `causal_output.txt` at l = 2 and 4 (R0, ≤ 4.7·10⁻⁷ in m_l) | read only |

Shared between the bound and its references: `modes.chi_coeffs` and ω. The bound uses V̂ only through W (from χ) and the
exact signs of Ψ; the references R2–R4 use the closed form of ψ (`pi_coeffs`, a different polynomial built from χ and ω).

## 2. The comparison

Let u = ψ′/ψ. Then u′ = P − u² (S5). The point of Theorem O was the rightward comparison w = −u ≤ Q from the maximum. For
x₁ < x_neg the data lies left of the maximum, and the same comparison runs the other way.

**Lemma L (leftward staircase).** Let 0 < y₀ < y₁ < … < y_N be points with ψ > 0 (all of (0, ∞)), a_k > 0 with a_k² ≥ sup_{[y_k,y_{k+1}]} P, and
d_k⁻ ≤ y_{k+1} − y_k ≤ d_k⁺. Put G₀ = +∞, Y_k(t) = a_k(a_k sinh a_k t + G_k cosh a_k t)/(a_k cosh a_k t + G_k sinh a_k t)
(a_k coth a_k t for G₀) and G_{k+1} = max(Y_k(d_k⁻), Y_k(d_k⁺)). Then u(y_k) ≤ G_k for k ≥ 1, u ≤ Y_k on step k, and

  ln ψ(y_{k+1}) − ln ψ(y_k) ≤ ln φ_k(d_k⁺),  φ_k(t) = cosh a_k t + (G_k/a_k) sinh a_k t  (k ≥ 1).

*Proof.* Y = φ′/φ solves Y′ = a² − Y², Y(0) = G (S1), and ∫₀^d Y = ln φ(d) (S2). On step k, u′ = P − u² ≤ a_k² − u², so u ≤ Y_k
by comparison for scalar first-order ODEs, given u(y_k) ≤ G_k. For k = 0 the solution a₀ coth a₀t starts at +∞ and
dominates any finite u (as in Lemma S of overlap109.md). Y_k is monotone in t (the sign of a² − Y² is constant along it), so
u(y_{k+1}) ≤ Y_k(d_k^±) for the true length, hence ≤ G_{k+1}. Y_k increases in G_k and a_k (∂Y/∂G = a²/(a cosh + G sinh)² > 0 by S3;
in a by comparison), and ln φ_k increases in a_k, G_k, d_k, so rounded-up G_k, a_k and d_k⁺ keep the inequalities. Integrate u ≤ Y_k. ∎

**Lemma V.** V̂ = g² − f g_r (g = ψ₀′/ψ₀, ψ₀ = χ/(cr − 6), f = 1 + 2/r) equals W(r)/(r⁴χ²) with
(cr − 6)W = r²(r+2)²(2χ′² − χχ″)(cr − 6) − 2c r²(r+2)²χ′χ − 2c r(r+2)χ² + 2r(r+2)χ′χ(cr − 6).

*Proof.* Direct computation for a generic function χ (S4: sympy, `simplify(together(...)) == 0`). For each l the right side is a polynomial
in r with exact rational coefficients, divisible by (cr − 6) (asserted in `wpoly`), so W is a polynomial and there is no
pole at r_s. R1 compares the interval enclosure of W/(r⁴χ²) with `modes.Vhat` (40 digits, not an enclosure; tolerance 10⁻²⁵) at 60 grid points per l. ∎

**Theorem O′.** Let l ≥ 2, x_e ≥ x_neg, and x₁ = y_{k1} a grid point of Lemma L with y_N = x_e, 1 ≤ k1 < N, and supp h ⊂ [x₁, ∞). Let
Q_*² = ω² + R_*, R_* ≥ sup_{x≥x_neg} V̂ (Lemma S′), x_c ≤ x_low, and

  Λ₀ = Σ_{k1≤k<N} ln φ_k(d_k⁺),  Λ_eff = max(Λ₀, Q_*(x₁ − x_c)⁺),  D′ = ∫h(x) e^{−Q_*(x − max(x₁,x_c))⁺} dx.

Then **ln a_l ≥ −½ ln(x_e + 1/(2ω)) − Λ_eff + ln D′.**

*Proof.* Three steps.
1. ψ_max. Lemma G.4: ψ_max² ≥ 1/(x_e + 1/(2ω)), with x_m ∈ (x_low, x_neg).
2. ψ(x₁). If x_m ≥ x₁, ln ψ_max − ln ψ(x₁) = ∫_{x₁}^{x_m}u ≤ ∫_{x₁}^{x_m}Y ≤ Λ₀: Y > 0 and x_m < x_neg ≤ y_N, so the integral may be
   extended to y_N (Lemma L). If x_m < x₁ (possible only for x₁ > x_low), Lemma R from x_m: w ≤ Q(x_m) with R(x_m) = sup_{x≥x_m}V̂⁺ = R(x_neg) ≤ R_*,
   since V̂ ≤ 0 on [x_low, x_neg] (Theorems 3, 4). So ln ψ_max − ln ψ(x₁) = ∫_{x_m}^{x₁}w ≤ Q_*(x₁ − x_m) ≤ Q_*(x₁ − x_c).
3. ψ(x) for x ≥ x₁. ψ increases on (0, x_low] (Lemma G.2), so ψ(x) ≥ ψ(x₁) for x₁ ≤ x ≤ x_low; beyond x_low, Lemma R with Q ≤ Q_*
   gives ψ(x) ≥ ψ(x_low)e^{−Q_*(x−x_low)}. With x_c ≤ x_low, ψ(x) ≥ ψ(x₁)e^{−Q_*(x − max(x₁,x_c))⁺} (if x₁ ≥ x_low use Lemma R from x₁ directly).
   Then a_l = ∫ψh ≥ ψ(x₁)D′. ∎

The case split of step 2 was missing in the first version of this note's script: R3 (Λ against the exact mode) failed at l = 5, where x_m < x₁
(§5). Step 3 is not needed when supp h lies left of x_c (then D′ = ∫h).

**Certificates.** x_e ≥ x_neg: Ψ(ρ_e) > 0 in exact rationals with ρ_e > 9.1152 ≥ c·r_*, so ρ_e > c·r_neg (Theorem 3, sign V̂ = sign Ψ on ρ > 6).
x_c ≤ x_low: x_c = max(x_s, x(ρ_L/c)) with Ψ(ρ_L) > 0 for a ρ_L in (6, 9.6359): V̂(ρ_L) > 0, 9.6359 ≤ c·r_neg, V̂ < 0 on [r_low, r_neg), so ρ_L < c·r_low.
R_*: `hat_stair`/`hat_R` of overlap109_lib on ρ_k = 6.5·1.002ᵏ (rounded to 10⁻¹²) up to ρ = 2000, R_* = R_{k0} at ρ = 9.6359; the tail term 2G_N² is ≤ 2·10⁻⁵ω².

## 3. CA1 rows

Data: indicator of [0.02, 0.05]. Grid: ratio 1.002 from y₀ = 0.1·r(x₁) (the choice is flat below 0.1: gap 2.038 at 0.02, 0.05 and 0.1 for l = 2; 2.30 at 0.7) to
r_e, with r(x₁) rounded down to a grid point. Interval arithmetic (mpmath `iv`, 40 digits); a_k² ≥ sup of the enclosure of V̂ + ω² on each step
(a_k ≥ 10⁻³ where the enclosure is ≤ 0).

| l | ω_l | ln a_l (true) | bound | gap | ω(m_l − x₁), true | bound on it | Λ (exact) | ln ψ_max, bound (exact) | ln D′ (ln 0.03) |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 2 | −7.882 | −9.920 | 2.04 | 7.842 | 9.880 | 6.312 (5.630) | −0.102 (0.340) | −3.507 (−3.507) |
| 3 | 10 | −4.389 | −6.497 | 2.11 | 4.189 | 6.297 | 3.696 (3.022) | 0.706 (1.147) | −3.507 (−3.507) |
| 4 | 30 | −2.070 | −4.573 | 2.50 | 1.470 | 3.973 | 1.780 (1.112) | 1.255 (1.697) | −4.049 (−3.507) |
| 5 | 70 | −2.309 | −6.457 | 4.15 | 0.909 | 5.057 | 1.492 (0.007) | 1.679 (2.121) | −6.645 (−3.507) |

(`overlap575_output.txt`.) R_*/ω² is 7.72, 5.99, 5.34, 5.04 at l = 2..5 (Lemma S′, as in overlap109.md §6 where it is 4.45 to 4.86 at l = 6..40).
x_low ≥ x_c = 0.400, 0.079, 0.026, 0.011 (l = 2..5; ρ_L ≈ 6.18, just above ρ = 6). So the data lies left of x_c at l = 2, 3, and straddles it at l = 4;
at l = 5, x₁ = 0.02 > x_c, and Λ_eff is the decay term Q_*(x₁ − x_c).

Where the 2.04 nats of l = 2 go: ψ_max 0.44, Λ 0.68, and 0.92 in D′ = ∫h (ψ ≥ ψ(x₁) on the data, while the exact ψ rises like x^{3/2} on [0.02, 0.05]);
the three add to 2.04. At l = 4 (2.50): 0.44, 0.67 and 1.39 for the data term, of which 0.85 is the rise and 0.54 the decay beyond x_c.

Other (l, x₁) (R8, data [x₁, 1.3x₁]): 18 pairs with x₁ < x_e for l ∈ {2, 3, 4, 6, 8, 12} and x₁ ∈ {0.0005, 0.002, 0.01, 0.05}. The bound holds at all 18, with
gap 1.34 to 1.37 at the 14 pairs with Λ_eff = Λ₀ and x₁ ≤ x_c (the ψ_max and Λ losses, 0.44 + 0.68 or so, plus about 0.2 from the data rise), 1.7 to 2.1 at the pairs
where the decay term is positive but small (l = 8, x₁ = 0.002; l = 12, x₁ = 0.0005), and 3.7 and 4.3 where it dominates (l = 6, x₁ = 0.01; l = 4, x₁ = 0.05).

## 4. Checks

From `phase2/ill_posed` (Python 3.14.4, sympy, mpmath, numpy as in `~/venv`; one thread):

```
OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -u overlap575.py > overlap575_output.txt     # 22 checks, 82 s on the sprite
OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -u overlap575.py --mutate=NAME               # each mutation, exit must be non-zero
```

| check | what | mutation (fires) |
|---|---|---|
| S1 | Y = φ′/φ solves Y′ = a² − Y², Y(0) = G | `ric` (sign flipped) |
| S2 | d/dt ln φ = Y, φ(0) = 1 | `integral` (φ with G/a²) |
| S3 | code form of Y equals φ′/φ; ∂Y/∂G = a²/(a cosh + G sinh)²; the first step a coth(at) | `dG` (a in place of a²) |
| S4 | r⁴χ²(cr − 6)V̂ equals the polynomial F, χ generic | `wpoly` (last term dropped) |
| S5 | u′ = ψ″/ψ − u² | `left` (sign flipped) |
| S6 | Y increases in a, G (400 samples; by hand in the proof) | — |
| PL0 | Lemma L on ψ = x^{3/2}: valid, and tight (≤ 1.1 for y ≥ 5y₀) | `frozen`, `noG` |
| PL1–PL3 | Theorem O′ on ψ = ξ^{3/2}e^{−ξ}(1+ξ)^{−3}, x₁ = 0.02..1.2: valid, gap ≤ 4, Λ_eff ≥ the exact ln(ψ_max/ψ(x₁)) | `noG`, `frozen`, `nomax` (PL3) |
| R0 | a_l equals `causal_output.txt` at l = 2, 4 | `x1` |
| R1 | W divisible, χ > 0 on every step, enclosure contains `modes.Vhat` | `wcoef` |
| R2 | G_k ≥ exact u at every grid point | `frozenR` |
| R3 | Λ_eff ≥ ln ψ_max − ln ψ(x₁), exact ψ, global maximum | `nomax` (PL3) |
| R4 | −½ ln(x_e + 1/(2ω)) ≤ ln ψ_max, exact | `xe` |
| R5 | bound ≤ ln a_l, l = 2..5 | `noxc` |
| R6 | gap ≤ 10 at l = 2, 4 | `loose` (Λ × 3) |
| R7 | exact signs of Ψ at ρ_e and ρ_L | `rhoe`, `rhoL` |
| R8 | 18 more (l, x₁) pairs: bound ≤ ln a_l, R2, R3 | — |

Mutations, each run once on the final script (`~/out575/raw/I575-negative-mass-sprite4/mut/`): all 17 exit 1, and the unmutated run exits 0.

| mutation | exit | first failing check |
|---|---|---|
| `ric` | 1 | S1 |
| `integral` | 1 | S1, S3 |
| `dG` | 1 | S3 |
| `wpoly` | 1 | S4 |
| `left` | 1 | S5 |
| `mono` | 1 | S6 |
| `frozen` | 1 | PL0 (and PL1) |
| `noG` | 1 | PL0, PL1, PL3, R2, R3, R5, R8 |
| `nomax` | 1 | PL3 only |
| `x1` | 1 | R0 |
| `wcoef` | 1 | R1 |
| `frozenR` | 1 | R2, R8 |
| `xe` | 1 | R4, R6 |
| `noxc` | 1 | R5 |
| `loose` | 1 | R6 |
| `rhoe` | 1 | R7 |
| `rhoL` | 1 | R7 |

Thresholds written before the first run: PL0's 1.1 (at 3y₀), PL2's 4, R6's 10 (the issue's). The second run's order of events is in §5.

What the code proves (trusted: `overlap109_lib.py`, mpmath `iv`, sympy, Python `fractions`): the per-step enclosures of V̂ and the staircase, hence Λ and
G_k; the exact signs of Ψ at ρ_e, ρ_L; R_* through Lemma S′. It assumes the facts of overlap109.md §1. The comparison with the true
a_l (R0, R5, R6, R8) uses the mp quadrature of #3, which is *numerical evidence*, not an enclosure. R2 and R3 compare with the exact mode at
grid points (mp, 40 digits), also *numerical evidence* of the lemma, not part of its proof. The planted R_* (PL1) is a sampled maximum, a control, not a certificate.

## 5. Discrepancies and what changed after the first run

The first run is kept in the raw folder (`run1_first_full_run_3_failures.txt`): 17/20 passed.

- **PL0 tightness failed** (1.167 at y ≥ 3y₀, threshold 1.1). Cause: the start from +∞ leaves a transient that decays like (y/y₀)⁻² (1.167 at 3y₀,
  1.056 at 5y₀, 1.014 at 10y₀). The 3y₀ was a guess by analogy with overlap109's PL2. The threshold is now y ≥ 5y₀, changed after seeing the data. Validity (G ≥ u) was never in question.
- **R1 failed** at three grid points near r_s. Cause: `modes.Vhat` is a 40-digit float with cancellation of two 1/(r − r_s)² terms, differing from the enclosure by 10⁻³⁹ relative.
  The check now allows 10⁻²⁵. The enclosure was right.
- **R3 failed at l = 5** (`glob` false: ψ's maximum lies left of x₁ = 0.02). This was a defect of the first form of Theorem O′, which assumed x_m ≥ x₁. Step 2's case split and
  the decay term Λ_eff are the fix; the l = 5 gap went from 3.07 (unproved) to 4.15 (proved).
- The `rhoe` mutation did not fire in the first version (it only moved the start of a search); it now fixes ρ_e = 9.6 and fires R7.
- No number of overlap109.md disagrees with this note. The rows l = 6..40 are unchanged.

## 6. Not proved, and follow-ups

- A bound uniform in l for x₁ < x_neg(l). Here Λ is computed per l. The scaling (hat units, lengths c²Δx) as in Corollary U would need V̂'s ε-monotonicity,
  which overlap109 has for V but not for V̂ near r_s.
- The data term uses ψ ≥ ψ(x₁) up to x_c. Applying Lemma L at each grid point of the data gives ψ(x) ≥ ψ_max e^{−Λ(x)} and would recover most of the 0.9 nats at l = 2.
- Theorem O′ rests on Theorems 1, 3, 4, certified c·r_* ≤ 9.1152 and 9.6359 ≤ c·r_neg (overlap109.md §1; Theorem 4 reviewed in #571). It has not had an independent review (#574 reviews overlap109.md, not this note).
- Proposed text for overlap109.md (not applied; #574 is editing in parallel): §0 "Not covered" and §6 "Rows l = 2 and 4 are not covered" become "covered by overlap575.md: the bound holds,
  2.04 and 2.50 nats below the true value"; §10 item 2 is done.

*Review (#578, [`review_overlap575.md`](review_overlap575.md)):* Lemma L, Lemma V and Theorem O′ are confirmed, with no error.
- **D1:** at l = 5 the printed ln D′ integrates e^{−Q_*(x−x_c)⁺}, where Theorem O′ gives e^{−Q_*(x−max(x₁,x_c))⁺}. So the decay
  Q_*(x₁ − x_c) = 1.49 is counted twice; the bound as proved is −4.966 (gap 2.66), not −6.457. At l = 2, 3, 4 (x₁ ≤ x_c) the
  forms agree.
- **G1:** Lemma L's proof uses G_k > 0, which follows from G₀ = ∞ and a_k > 0 but is not stated.

The reviewer's own interval code gives a stronger l = 2 bound, −8.348 (gap 0.47 nats). The table above is left as printed.
