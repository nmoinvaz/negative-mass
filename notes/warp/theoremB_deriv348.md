# #168's Theorem B for the derivatives of the conical family, with constants

December 2026, issue [#348](https://github.com/nmoinvaz/negative-mass/issues/348). Script
[`theoremB_deriv348.py`](theoremB_deriv348.py), its stdout [`theoremB_deriv348_output.txt`](theoremB_deriv348_output.txt). It
continues [`conical_attraction.md`](conical_attraction.md) (#168, Theorems A and B), [`conical_limit.md`](conical_limit.md) (#159,
the series) and [`conical_closure.md`](conical_closure.md) (#172, the obstructions O±). Status words as in AGENTS.md:
**proved** (every step written here), **certified** (computer-assisted: exact rational or outward-rounded interval
arithmetic, code named), **checked symbolically**, **numerical evidence**, **conditional** (hypothesis named). The
computer-assisted parts have not had an independent review (§8).

## Answer

For a solution F of N = 0 in #168 Theorem A's class at η₀ (F_∞ > 0; F_∞ < 0 by F → −F, C → −C), with C its constant, the
jets p = ηF′, q = θp and θq follow the termwise derivatives of #159's series, with explicit constants, for m = 1, 2, 3 and all
η ≥ η₀:

    |X − X^(2m)| ≤ M_m(X) η^(−2m−2) (1 + ln η)^m,    X ∈ {F, p, q, θq},    X^(2m) = θ^k F^(2m) termwise.

M_m(X) is an explicit function of (F_∞, C, η₀), computed by the procedure of §3 and evaluated in §4. The leading coefficients of
the two Frobenius obstructions then follow from these jets: ρ³O₊ = −64F_∞³η⁻⁴ + O(η⁻⁶(1 + ln η)²) and ρ³O₋ = 64F_∞η⁻⁴ + O(η⁻⁶(1 +
ln η)²) on every actual solution with a limit, so closure fails on {x/ρ > η₁} for some η₁. A second route gives the same
coefficients from #168 Theorem A alone (§5).

| question | answer | status |
|---|---|---|
| p, q, θq (and F) follow the series, m = 1, 2, 3 (Theorem B′) | yes on η ≥ η₀, with M_m from §3 | **proved**; constants **certified** (not independently reviewed) |
| the constants for (F_∞, C, η₀) = (1, 0, 45), (1, −2, 45), (1/3, −1, 34), (2, 1/2, 71) | table of §4; for example M₁ = 9.41, 46.3, 198, 1.55e3 for F, p, q, θq at (1, 0, 45) | **certified** |
| the constants on an integrated solution | (1, 0): every ratio below its M_m, the closest 6.85 against 9.41 (F, m = 1) | **numerical evidence** |
| hypotheses | Theorem A's conclusions (a)–(e) with its constants; N = 8ρ⁶D (#65, assumed in #168 too). Not needed: analyticity of ê*, #168's Theorem B | — |
| ν⁴ coefficients of O± from the proved jets | −64F_∞³ and 64F_∞, no C, no ln η | **proved** (identities **checked symbolically**) |
| the same from Theorem A alone | ρ³O± = σ²Ξ±(G, y, ê/σ, σ) with Ξ±(G, 4, e₁, 0) = −64G³, 64G for every e₁; the ν⁶ row of #172's table is reproduced | **proved** (identities **checked symbolically**) |
| what moves in `conical_closure.md` | row "closure fails on η > η₀ for an actual solution with a limit": *conditional* → **proved** | proposed text in §6 |
| the rows a₄,₁ = F_∞(F_∞² + 8), a₂,₀ = −F_∞ of `conical_closure.md`'s check table | declared mutations (controls `ser-b8`, `ser-a2`, `trunc-b`), not a discrepancy | read in the code and output |

## 1. Setting, and what is used

Variables of #168 §1: t = ln η, σ = e^{−2t} = η⁻², ν = 1/η, θ = d/dt, G = F, p = θG, q = θp, r = p/σ, s = q/σ, y = r/G,
ζ = y − 4, ê = (r² + 2Gs)/G² (written e below), u = σ(1 + G²). N = A₀ + ν²A₁ + ν⁴A₂ (`conical_limit.md` §1). Put

    ρ̂(y, e, σ, g₂) := N/(σ⁴G⁴)  at  p = σGy,  q = σG(e − y²)/2,  g₂ = G²,

a polynomial of degree 4 in σ with ρ̂(y, e, 0, g₂) = −e(y² − e)²/4 (check `reduce`; this is #168's ρ). On every solution
ρ̂(y, e, σ, G²) = 0 identically, because N = 0 there; no choice of root enters. With s = G(e − y²)/2, G′ = σGy, r′ = 2r + s:

    y′ = Y(y, e, σ) := 2y − y²/2 − σy² + e/2,                                       (1)  (#168 (1))
    e′ = Ψ := −(ρ̂_y Y + 2σy g₂ ρ̂_{g₂} − 2σ ρ̂_σ)/ρ̂_e,                               (2)
    θq/σ = s′ − 2s = G·S₁(y, e, σ, g₂),  S₁ = (σy(e − y²) + Ψ − 2yY − 2(e − y²))/2.   (3)

(2) is the derivative of ρ̂ = 0 along the flow (σ′ = −2σ, g₂′ = 2σyg₂), valid where ρ̂_e ≠ 0; F is real-analytic (Theorem A,
Step 4), so F‴ exists. At the base point (y, e, σ) = (4, 0, 0): ρ̂_e = −64, ρ̂_y = ρ̂_{g₂} = 0, Ψ = 0, S₁ = 16; identically
ρ̂_y = −ey(y² − e) + σπ_y and ρ̂_{g₂} = σπ_g with polynomials π_y, π_g (all `reduce`).

**Hypotheses** (each named where it is used):
- **(H1) #168 Theorem A** (*proved*, constants *certified*; rederived in the coordinator's review of
  `conical_attraction.md`, and the related constants of Theorems D and E in #484, `conical_review_constants.md`): F solves
  N = 0 on [η₀, ∞) with G₀ > 0, |ζ₀| ≤ 1/4, u₀ ≤ 1/1000, |ê₀| ≤ 1. With τ = t − t₀, ū = e^{9σ₀/2}u₀ ≤ 1.0046·10⁻³:
  (A1) |ζ| ≤ 1.14(|ζ₀| + 50ūτ)e^{−2τ}; (A2) |e| ≤ 58u ≤ 58ūe^{−2τ}; (A3) G increases to G_∞ = F_∞ and
  |ln(G/G_∞)| ≤ (9/4)σ. From (A3), G₀ ≤ F_∞, so u₀ ≤ σ₀(1 + F_∞²); from (A1), sup|ζ| ≤ 1.14|ζ₀| ≤ 0.285 when |ζ₀| > 25ū
  (the bound decreases in τ then), and ‖ζ‖_{1,1} ≤ 1.14η₀² max(|ζ₀|, 50ū) in the norm of §2. The procedure takes the worst case
  |ζ₀| = 1/4.
- **(H2)** The series F^(2K)(η; F_∞, C) of #159 §3, recomputed here by an own stage solver and equal to #159's table and solver
  through ν⁸ (check `series`); N(F^(8)) = O(ν¹⁶), its ν¹⁶ coefficient of degree 4 in ln η.
- **(H3)** N = 8ρ⁶D with D as in `det_classify.md` (#65's lemma, assumed in #159, #168 and #172 too), and #172's definitions
  of the null pair and of O± (`conical_closure.md` §1). The script retypes N from `conical_limit.md` §1 and compares it with
  `conical_limit.py`, and its own O formula with `conical_closure.py`'s at exact points (`o_formula`).

Not used: the analyticity of ê* in (ζ, σ, G²), Cauchy estimates, or #168's Theorem B. The mean value theorem on the
polynomial ρ̂ replaces the implicit-function branch.

## 2. The error equations

Let F̃ = F^(8)(F_∞, C) and G̃ = F̃, r̃ = θF̃/σ, s̃ = θ²F̃/σ, ỹ = r̃/G̃, ẽ = (r̃² + 2G̃s̃)/G̃² (polynomials in (σ, t) divided by
powers of G̃). (1) holds for the series too, since its derivation uses only G′ = σr and r′ = 2r + s. The series is not an
exact solution: ρ̂(ỹ, ẽ, σ, G̃²) = ε̂ := R(G̃, r̃, s̃, σ)/G̃⁴ with R = N/σ⁴ a polynomial, ε̂ = O(σ⁴(1 + t)⁴). Put

    ℓ = ln G − ln G̃,   z = y − ỹ = ζ − ζ̃,   d = e − ẽ,   Δg = G² − G̃² = G̃²(e^{2ℓ} − 1).

Then, exactly (subtract (1) for the two, and use the mean value theorem on ρ̂ along the segment from (ỹ, ẽ, G̃²) to
(y, e, G²) at the same σ):

    ℓ′ = σz,    z′ = −2z + κz + d/2,   κ = −(ζ + ζ̃)/2 − σ(y + ỹ),
    d = −(ε̂ + ρ̂_y(ξ) z + ρ̂_{g₂}(ξ) Δg)/ρ̂_e(ξ)   for some ξ on the segment.                    (4)

For the series, differentiating ρ̂(X̃) = ε̂ gives ẽ′ = Ψ(X̃) + ε̂′/ρ̂_e(X̃), so by (3)
θq − θq̃ = σ[(G − G̃)S₁(X) + G̃(S₁(X) − S₁(X̃)) − G̃ε̂′/(2ρ̂_e(X̃))].

**Lemma 1 (the constant C).** For any C₀ the limit λ(C₀) = lim_{t→∞} e^{2t}(ζ − ζ̃(C₀)) exists, and λ(C) = λ(C₀) +
4(C − C₀)/F_∞. So exactly one C has λ(C) = 0; it is called the solution's constant. It equals #168's C.

*Proof.* (e^{2t}z)′ = e^{2t}(κz + d/2). By (A1)–(A3) and the explicit series, κ, z = O(σ(1 + t)) and, for large t, the
segment of (4) lies near the base point where ρ̂_e ≈ −64, so d = O(σ²(1 + t)) (ρ̂_y, ρ̂_{g₂} are O(σ) there by §1). The
right side is O((1 + t)²e^{−2t}), integrable, so the limit exists. The σ coefficient of ζ̃ is F_∞² + 15 − 4C/F_∞ (check
`series`, #168 M10), so ζ̃(C) − ζ̃(C₀) = −(4/F_∞)(C − C₀)σ + O(σ²(1 + t)²), which gives λ(C). If Theorem B′ below holds with
C and #168's Theorem B with C₁₆₈, then for m = 2, |F^(4)(C) − F^(4)(C₁₆₈)| = |C − C₁₆₈|η⁻⁴ ≤ (M + M′)η⁻⁶(1 + ln η)², so
C = C₁₆₈. ∎

With λ(C) = 0, and ℓ → 0 (both G and G̃ tend to F_∞):

    z(t) = −e^{−2t} ∫_t^∞ e^{2τ}(κz + d/2) dτ,      ℓ(t) = −∫_t^∞ σz dτ.                          (5)

## 3. Theorem B′ and its proof

Norms on t ≥ t₀ = ln η₀: W(k, j) = σ^k(1 + t)^j = η^{−2k}(1 + ln η)^j, ‖f‖_{k,j} = sup |f|/W(k, j).

**Lemma 2 (integrals, by hand).** For t₀ ≥ 0, k > 1 and 2(k − 1) > j/(1 + t₀):
e^{−2t}∫_t^∞ e^{2τ}W(k, j)dτ ≤ W(k, j)(t)/(2(k − 1) − j/(1 + t₀)); and ∫_t^∞ W(k, j) ≤ W(k, j)(t)/(2k − j/(1 + t₀)).
*Proof:* with τ = t + h, (1 + t + h)^j ≤ (1 + t)^j e^{jh/(1+t)} ≤ (1 + t)^j e^{jh/(1+t₀)}; integrate the exponential. ∎

**Lemma 3 (sups, by hand).** For a > 0, sup_{t≥t₀} e^{−2at}(1 + t)^b is e^{−2at₀}(1 + t₀)^b if b ≤ 0 or b/(2a) ≤ 1 + t₀,
else e^{2a−b}(b/(2a))^b (the maximum at 1 + t = b/(2a)). For a polynomial P = Σc_{n,i}σ^n t^i with n ≥ k:
‖P‖_{k,j} ≤ Σ|c_{n,i}| sup e^{−2(n−k)t}(1 + t)^{i−j} (t^i ≤ (1 + t)^i).

**Lemma 4 (box, certified).** On a box B = {|y − 4| ≤ Y, |e| ≤ E, 0 ≤ σ ≤ σ₀, |g₂ − F_∞²| ≤ r_g}, a polynomial written in the
centred variables has |P| ≤ Σ|c_α|r^α and |P| ≥ |c₀| − Σ_{α≠0}|c_α|r^α. The script evaluates, in exact rationals and
outward-rounded intervals (mpmath `iv`, 40 digits): m_e ≤ |ρ̂_e|, P_y ≥ |π_y|, P_g ≥ |π_g|, S ≥ |S₁| and S_v ≥ |∂_v S₁|
(v = y, e, g₂; numerators of the quotient rule over m_e²).

**Theorem B′.** Let F, F_∞ > 0 and C be as in (H1) and Lemma 1, η₀ with σ₀(1 + F_∞²) ≤ 1/1000. For m = 1, 2, 3 and every
η ≥ η₀, |X − X^(2m)| ≤ M_m(X)η^{−2m−2}(1 + ln η)^m for X = F, p, q, θq, where X^(2m) = θ^kF^(2m) (k = 0, 1, 2, 3) and

    M_m(X) = B_X · sup_{t≥t₀} W(5, 4)/W(m + 1, m) + ‖X^(8) − X^(2m)‖_{m+1,m},

with B_X ≥ ‖X − X^(8)‖_{5,4} from the steps below. All quantities are explicit in (F_∞, C, η₀).

*Proof.* **Step 0 (a priori, the solution, (H1)).** ‖ζ‖_{1,1} ≤ A := 1.14η₀² max(1/4, 50ū), sup|ζ| ≤ 0.285,
‖e‖_{1,0} ≤ 58ūη₀², sup|e| ≤ 58ū, F_∞e^{−(9/4)σ₀} ≤ G ≤ F_∞, |ln(G/F_∞)| ≤ (9/4)σ₀, with ū = e^{9σ₀/2}σ₀(1 + F_∞²).
**Step 1 (a priori, the series, Lemma 3).** G̃_min, G̃_max from ‖G̃ − F_∞‖_{0,0}; ‖ζ̃‖_{1,1} ≤ ‖r̃ − 4G̃‖_{1,1}/G̃_min, sup|ζ̃|;
‖ẽ‖_{1,0} ≤ ‖r̃² + 2G̃s̃‖_{1,0}/G̃_min², sup|ẽ|; ‖ε̂‖_{k,k} ≤ ‖R(G̃, r̃, s̃, σ)‖_{k,k}/G̃_min⁴ (k = 2, 3, 4); ‖ε̂′‖_{4,4} ≤
‖G̃θR − 4RθG̃‖_{4,4}/G̃_min⁵. **Step 2 (box).** Y = max(sup|ζ|, sup|ζ̃|), E = max(sup|e|, sup|ẽ|), g₂ over the hull of both G²
ranges. Both states, hence every segment of (4), lie in B for every t ≥ t₀; m_e > 0 is checked. Along the segment |e| ≤
E_Wσ with E_W the larger of the two ‖·‖_{1,0} bounds, so |ρ̂_y(ξ)| ≤ c_yσ, c_y = E_W y_max(y_max² + E) + P_y, and
|ρ̂_{g₂}(ξ)| ≤ c_gσ, c_g = P_g (y_max = 4 + Y). **Step 3 (iteration on (5)).** Z₁ = A + ‖ζ̃‖_{1,1} ≥ ‖z‖_{1,1};
‖κ‖_{1,1} ≤ K₁ = Z₁/2 + (8 + 2Y)/(1 + t₀). For k = 1, 2, 3, given ‖z‖_{k,k} ≤ Z_k: ‖ℓ‖_{k+1,k} ≤ L_k = Z_k/(2(k + 1) −
k/(1 + t₀)) (Lemma 2); ‖Δg‖_{k+1,k} ≤ D_k = 2G_max²e^{2ℓ_max}L_k (|e^{2ℓ} − 1| ≤ 2|ℓ|e^{2|ℓ|}); by (4),
‖d‖_{k+1,k+1} ≤ Δ_k = (‖ε̂‖_{k+1,k+1} + c_yZ_k/(1 + t₀) + c_gD_kσ₀/(1 + t₀))/m_e; by (5) and Lemma 2,
‖z‖_{k+1,k+1} ≤ Z_{k+1} = (K₁Z_k + Δ_k/2)/(2k − (k + 1)/(1 + t₀)). **Step 4 (the jets).** L₄ = Z₄/(10 − 4/(1 + t₀)),
D₄ = 2G_max²e^{2ℓ_max}L₄, Δ₄ = (‖ε̂‖_{4,4} + c_yZ₄σ₀ + c_gD₄σ₀)/m_e ≥ ‖d‖_{4,4}. Then, from G − G̃ = G̃(e^ℓ − 1),
p − p̃ = σ[(G − G̃)y + G̃z], q − q̃ = σ[(G − G̃)(e − y²) + G̃(d − (y + ỹ)z)]/2 and §2's θq − θq̃ (with the mean value theorem
for S₁ along the same segment):

    B_F = G_max e^{ℓ_max} L₄,   B_p = σ₀ y_max B_F + G_max Z₄,   B_q = (σ₀B_F(E + y_max²) + G_max(Δ₄ + 2y_max Z₄))/2,
    B_θq = σ₀B_F S + G_max(S_y Z₄ + S_e Δ₄ + S_{g₂}σ₀D₄) + G_max ‖ε̂′‖_{4,4}/(2m_e).

**Step 5 (truncation).** X^(8) − X^(2m) is the finite sum of the terms of θ^kF^(8) with ν-power above 2m; Lemma 3 bounds
it in W(m + 1, m) (the ν^{2m+2} terms have ln-degree ≤ m). ∎

The planted control `planted_boot` runs Steps 1–4 unchanged on a manufactured solution: X = F^(12)(1, 0), which solves
ρ̂(X) = ρ̂(X^(12)(t)) (a known right side, carried as a second residual), against the comparison F^(8)(1, 0) from η₀ = 45. The
bounds hold for all four X, at ratios bound/exact of 25, 23, 11, 8.3 (F, p, q, θq). With C + 1/10 in the manufactured
solution (`plant-c`, λ ≠ 0), the difference is of order σ² instead of σ⁵(1 + t)⁴, and every bound fails.

## 4. The constants

Run of record (`theoremB_deriv348_output.txt`, which prints 5 significant digits); each entry is that value plus half a unit
of its fifth digit, rounded up at the third digit, so it is an upper bound.
η₀ is the smallest integer with σ₀(1 + F_∞²) ≤ 1/1000 for each F_∞ (this is not #180's η_R, which also asks Theorem D's
other conditions). The pair (−1, 2) of #172 and #372 is the row (1, −2) by F → −F.

| (F_∞, C, η₀) | X | M₁ | M₂ | M₃ |
|---|---|---|---|---|
| (1, 0, 45) | F | 9.41 | 592 | 2.30e5 |
| | p | 46.3 | 5.29e3 | 2.11e6 |
| | q | 198 | 2.37e4 | 9.20e6 |
| | θq | 1.55e3 | 4.03e5 | 1.65e8 |
| (1, −2, 45) | F | 9.85 | 602 | 2.33e5 |
| | p | 48.1 | 5.37e3 | 2.13e6 |
| | q | 206 | 2.41e4 | 9.30e6 |
| | θq | 1.59e3 | 4.09e5 | 1.67e8 |
| (1/3, −1, 34) | F | 2.92 | 83.6 | 1.77e4 |
| | p | 13.8 | 720 | 1.61e5 |
| | q | 58.8 | 3.35e3 | 7.05e5 |
| | θq | 399 | 5.30e4 | 1.26e7 |
| (2, 1/2, 71) | F | 29.0 | 6.59e3 | 6.15e6 |
| | p | 155 | 6.04e4 | 5.68e7 |
| | q | 661 | 2.65e5 | 2.48e8 |
| | θq | 6.49e3 | 4.68e6 | 4.44e9 |

The factor sup W(5, 4)/W(m + 1, m) is (σ₀(1 + t₀))^{4−m}, with σ₀(1 + t₀) = 2.37e-3 at η₀ = 45. So the bootstrap part
B_X (9.7e7 for F to 6.9e10 for θq at (1, 0, 45)) dominates M₃ and is small in M₁, which is mostly the truncation term
and close to sharp: on the integrated solution below, |F − F^(2)|/(η⁻⁴(1 + ln η)) reaches 6.85 against 9.41. B_X is large because Step 0 takes
Theorem A's worst case |ζ₀| = 1/4 (‖ζ‖_{1,1} ≤ 577 at η₀ = 45; the integrated solution has |ζ₀| = 0.05), and each of the
three iterations of Step 3 multiplies by about K₁/(2k − (k + 1)/(1 + t₀)), 60 to 195 with K₁ = 308.

`numeric` (**numerical evidence**): N = 0 integrated inward from F^(12)(1, 0) at η = 1000 (mpmath `odefun`, 30 digits, q the
huge root by Newton, θq = (νN_ν − pN_G − qN_p)/N_q). At η₀ = 45 the solution meets Theorem A's hypotheses (ζ₀ = −0.0516,
u₀ = 9.87e-4, ê₀ = −0.0154). Over η ∈ {45, 60, 100, 200, 400} the largest ratios |X − X^(2m)|/(η^{−2m−2}(1 + ln η)^m) are
(F) 6.85, 29.9, 144; (p) 26.3, 169, 1.08e3; (q) 100, 954, 8.05e3; (θq) 384, 5.38e3, 6.0e4 for m = 1, 2, 3, each below
its M_m.

## 5. The leading coefficients of O± on actual solutions

**Corollary (closure fails at large x/ρ on every actual solution).** Let F ∈ C² solve N = 0 on a half line [η₀, ∞) with a
limit, and not be constant on any [η₁, ∞) (by #168 Theorem C, F_∞ ≠ 0 then). Then ρ³O₊ = −64F_∞³η⁻⁴ + O(η⁻⁶(1 + ln η)²)
and ρ³O₋ = 64F_∞η⁻⁴ + O(η⁻⁶(1 + ln η)²). Hence
there is η₁ with O₊ ≠ 0 and O₋ ≠ 0 on {x/ρ > η₁}, and by #172 §1 (closure ⟹ k ∧ dk = 0 = m ∧ dm) no χ exists on any open
subset of it. The same holds on {x/ρ < −η₁} for a limit at −∞ (the mirror F(−η), #172 §5).

*Proof (route A, from the proved jets).* By #168 Theorem C, F satisfies (H1) at some η₂ (F_∞ > 0 after F → −F). By (A1)
and (A2), |ζ| → 0 and |ê| ≤ 58u → 0, so (H1) and σ₃(1 + F_∞²) ≤ 1/1000 hold at every large enough η₃, and Theorem B′
applies from η₃.
Put J = (G, r, s, s₁) = (F, p/σ, q/σ, θq/σ). Identity (`o_jets`, checked symbolically): ρ³O± = σΩ₂±(J, σ) with Ω₂± =
a ± √c·b, where a, b, c are rational in (J, σ) (even in ν), with denominators G²rs², G⁴s⁴, r⁴ at σ = 0, nonzero at
J₀ = (F_∞, 4F_∞, −8F_∞, 16F_∞), and c(J₀, 0) = 1/4 (c = ν²w², the real square root). So Ω₂± is C^∞ near (J₀, 0) and
Ω₂±(J₀, 0) = 0. Theorem B′ with m = 2 gives J = J₀ + σJ₁(t) + O(σ²(1 + t)²), J₁ the σ coefficients of the termwise jets of
F^(4). Taylor's theorem: Ω₂± = σ[∇_JΩ₂±(J₀, 0)·J₁(t) + ∂_σΩ₂±(J₀, 0)] + O(σ²(1 + t)²). `o_jets` evaluates the bracket
exactly: with a₄,₁ = B left free it is 16(B − 5F_∞³ − 7F_∞) for O₊ and 64F_∞ for O₋ (no C, no t); with the series'
B = F_∞(F_∞² + 7) (#159, forced by the resonance, Theorem B′'s comparison series) it is −64F_∞³. ∎

*Proof (route B, from Theorem A alone).* On a solution, p = σGy, q = σG(e − y²)/2 and θq = σG S₁ by (3). Identity
(`o_manifold`, checked symbolically): ρ³O± = σ²Ξ±(G, y, e/σ, σ), with Ξ± = a ± √c·b rational in (G, y, e₁, σ), even in ν,
denominators −2y⁹, −y¹², 4y⁴ at σ = 0, c → 1/4, and

    Ξ₊(G, y, e₁, 0) = −G(G²y³ − 4G²y² + 16G²y − 3e₁y + 12e₁ − 6y³ + 30y² − 24y),   Ξ₋(G, y, e₁, 0) = 2Gy(y + 4),

so Ξ₊(G, 4, e₁, 0) = −64G³ and Ξ₋(G, 4, e₁, 0) = 64G for every e₁. By (A1)–(A3), y → 4, G → F_∞, σ → 0, and |e/σ| ≤
58(1 + G²) stays in a compact set K. The denominators of Ξ± at σ = 0 do not involve e₁, so Ξ± is C¹ on a neighborhood of
{y = 4, σ = 0, G = F_∞} × K. Hence η⁴ρ³O± = Ξ±(F_∞, 4, e₁, 0) + O(|ζ| + σ + |G − F_∞|), which is −64F_∞³ (O₊) and 64F_∞ (O₋)
for every e₁, with error O(η⁻²(1 + ln η)) by (A1) and (A3). ∎

Route B's error, O(η⁻⁶(1 + ln η)), is the form #172 quotes for the series; route A with m = 2 gives (1 + ln η)². Route B
needs neither Theorem B′ nor the value of a₄,₁: eliminating θq through the equation already fixes the resonance.
a₄,₁ enters only when θq is read off the series termwise (route A and #172 §4). As a cross-check of the elimination,
`o_manifold` takes the first-order Taylor terms of Ξ± along the series (G̃ = F_∞ − 2F_∞σ, ỹ = 4 + σỹ₁(t), ẽ/σ =
−8(F_∞² + 3) + σẽ₂(t)) and reproduces the ν⁶ row of #172's table, 8F²(28C − 11F³ − 85F) + 224F³(F² + 7)T and
−24(4C + 3F³ − 3F) − 96F(F² + 7)T, exactly.

**What this upgrades, and what stays.** In `conical_closure.md` the row "closure fails on η > η₀ for an actual solution with
a limit" moves from *conditional* (on #168's Theorem B read for F′, F″, F‴) to **proved**, and §5's paragraph "From the formal
series to solutions (conditional)" is now a proof. Unchanged: the assumptions of #172 §7 (two minimally coupled scalars,
G_ab = 8πT_ab, N = 8ρ⁶D); the identities `o_jets` and `o_manifold` are computer algebra (checked symbolically) and not
retyped by hand; η₁ is not made explicit (route B could give it by a bound on ∇Ξ over a box, not done); closure for
|x/ρ| < η₁ stays with #349 and #374.

## 6. Proposed text (not applied)

**`conical_closure.md`, the Answer table, row "closure fails on η > η₀ for an actual solution with a limit".** Replace the
status cell with: "**proved** (#348, [`theoremB_deriv348.md`](theoremB_deriv348.md): p, q, θq follow the series with explicit
constants for m ≤ 3, and the ν⁴ coefficients −64F_∞³, 64F_∞ follow from these jets; a second route needs only #168 Theorem
A); **numerical evidence** below".

**`conical_closure.md` §5, the paragraph "From the formal series to solutions (conditional)".** Replace it with:
"**From the formal series to solutions** (#348, [`theoremB_deriv348.md`](theoremB_deriv348.md), **proved**). Let F ∈ C²
solve N = 0 on [η₀, ∞) with a limit. By #168 Theorem C, F is eventually constant (u constant: R = 0, flat in boosted
coordinates) or in the family, and then eventually in Theorem A's class. #348's Theorem B′ gives |X − X^(2m)| ≤
M_m η^(−2m−2)(1 + ln η)^m for X = F, p = ηF′, q = θp and θq, m = 1, 2, 3, with M_m explicit in (F_∞, C, η₀). With
ρ³O± = σΩ₂±(F, p/σ, q/σ, θq/σ, σ) and Ω₂± smooth at the limit point, the m = 2 jets give ρ³O₊ = −64F_∞³η⁻⁴ +
O(η⁻⁶(1 + ln η)²) and ρ³O₋ = 64F_∞η⁻⁴ + O(η⁻⁶(1 + ln η)²) (#348 also derives them from Theorem A alone, eliminating F‴
through the equation). So there is η₁ with O₊ ≠ 0 and O₋ ≠ 0 on {x/ρ > η₁}, and no χ exists on any open subset of it. For a
solution with a limit at −∞ the same holds on {x/ρ < −η₁} (the mirror image F(−η) is in the family). `jets_num` and #372
remain as numerical evidence."

**`conical_closure.md` §7, "By hand: … the passage from the formal series to solutions (§5, conditional)."** Replace
"(§5, conditional)" by "(§5, proved in #348)".

**`det_classify.md`, the "Update from #172" paragraph.** Replace "for actual solutions **conditional** on #168's Theorem B
for F′, F″, F‴, with **numerical evidence**" with "for actual solutions **proved** in #348
([`theoremB_deriv348.md`](theoremB_deriv348.md)), with **numerical evidence**".

**`two_scalars.md`, the "Not covered" bullet on shifts.** Replace "#172, *checked symbolically*, *conditional* on #168's
Theorem B for the derivatives)" with "#172, *checked symbolically*; *proved* for actual solutions in #348)".

**Proposed texts kept as records** (`conical_closure.md` §9 and `conical_closure_eta0.md`'s proposal for `two_scalars.md`)
quote the same conditional. They record what was proposed then; append "(the conditional on #168 Theorem B is removed by
#348)" after each, or leave them.

**`conical_actual_ind.md`, the opening paragraph.** Replace "The conditional step of `conical_closure.md` §5 (an actual
solution follows the formal series in F′, F″, F‴) is tested here, not proved." with "The step of `conical_closure.md` §5 (an
actual solution follows the formal series in F′, F″, F‴) is tested here numerically; it is proved in #348
([`theoremB_deriv348.md`](theoremB_deriv348.md)), with explicit constants for m ≤ 3."

**`conical_actual_ind.md` §6, last line.** Replace "The status of the step stays *conditional* on #168 Theorem B for F′,
F″, F‴." with "The step is proved in #348 ([`theoremB_deriv348.md`](theoremB_deriv348.md)); this note stays numerical
evidence for it."

(`conical_closure_ind.md` §5, "Not tested here: that an actual solution … (#172 §5 is *conditional* on #168 Theorem B for
these …). #172's conditional step stands as it is." carries the same status and would read "(#172 §5, proved in #348)".)

## 7. The rows a₄,₁ = F_∞(F_∞² + 8) and a₂,₀ = −F_∞ of `conical_closure.md`'s check table

They are declared mutations, not a discrepancy. In `conical_closure.py`, `MUTATIONS` lists `ser-b8` ("takes a_{4,1} = F_inf
(F_inf^2 + 8) in the series") and `ser-a2` ("takes a_{2,0} = -F_inf in the series"), targeting `series_resid`, and `trunc-b`
("takes a_{4,1} = F_inf (F_inf^2 + 8) in the K = 9 member"), targeting `truncation`; the function `tweak()` makes the change
only under those flags. The check table of §6 lists them in its column "control `--mutate=`", and
`conical_closure_output.txt` records all three as FIRED on their targets. The checks themselves use a₂,₀ = −2F_∞ and
a₄,₁ = F_∞(F_∞² + 7). This note's own control `a41` repeats the first of them for Theorem B′ and the jets.

## 8. Checks and controls; what the code proves

The script runs, from the repository root (about 90 s for the checks, and 18 min with the 11 controls, on the Mac):

    ~/Source/negative-mass/.venv/bin/python notes/warp/theoremB_deriv348.py --no-controls   # the 9 checks
    ~/Source/negative-mass/.venv/bin/python notes/warp/theoremB_deriv348.py --mutate=NAME    # one control
    ~/Source/negative-mass/.venv/bin/python notes/warp/theoremB_deriv348.py                 # checks, then every control

| check | what it tests | control | the control's change |
|---|---|---|---|
| `planted_trunc` | Lemma 3 against a grid and a closed-form maximum; Lemma 2 against quadrature | `plant-tr` | drops the t^i factor in Lemma 3 |
| `reduce` | N retyped = `conical_limit.py`'s; ρ̂ = N/(σ⁴G⁴) at 3 rational points; ρ̂ polynomial, ρ̂(σ = 0), e* = −8(g₂ + 3)σ + …; base-point values; (1) | `rho-sub` | ρ̂ built with q = σG(e + y²)/2 |
| `series` | own stage solver = #159's table and solver through ν⁸; N(F^(8)) = O(ν¹⁶); the C-slope of ζ̃ | `a41`, `a20` | a₄,₁ = F(F² + 8); a₂,₀ = −F |
| `planted_boot` | Steps 1–4 on the manufactured solution F^(12) against F^(8): bounds ≥ exact | `plant-c`, `boot-lemma` | C + 1/10 in the manufactured solution; Lemma 2 divides by 2k + 40 |
| `bounds` | the constants of §4 for four (F_∞, C, η₀); m_e > 0 on each box; Lemma 4's enclosures contain the functions at 300 random points of each box | `box-c0` | Lemma 4's lower bound returns \|c₀\| |
| `numeric` | the bounds along an integrated solution; Theorem A's hypotheses there | `num-c` | integrates from C = 1/2, compares with C = 0 |
| `o_formula` | own 2hE, 2hB, w² = `conical_closure.py`'s at 4 exact points | `o-hat` | Z = +νq/2 |
| `o_jets` | ρ³O± = σΩ₂±, regularity, the σ² coefficients from the jets of F^(4) | `a41`, `o-sign` | as above; expects +64F³, −64F |
| `o_manifold` | ρ³O± = σ²Ξ±, Ξ±(G, 4, e₁, 0), the ν⁶ row of #172 | `psi-sign`, `o-sign` | e′ with the wrong sign |

Run of record: 9 of 9 checks pass and all 11 controls fire on their targets (exit 0). Failures beyond the target:

| control | fails | beyond the target, and why |
|---|---|---|
| `a41` | `series`, `planted_boot`, `bounds`, `numeric`, `o_jets`, `o_manifold` | the residual of F^(8) is no longer O(ν¹⁶), so ε̂ has no finite W(k, k) norm (`planted_boot`, `bounds`); the integrated solution leaves the wrong series at m = 2 (`numeric`); the ν⁶ cross-check of route B changes (`o_manifold`), while route B's ν⁴ values do not |
| `a20` | the same six | the same reasons, from ν² on |
| `rho-sub` | `reduce`, `o_manifold` | route B uses the same ρ̂ |
| `psi-sign` | `o_manifold` | — |
| `o-sign` | `o_jets`, `o_manifold` | — (both are targets) |
| `plant-c` | `planted_boot` | — |
| `plant-tr` | `planted_trunc`, `planted_boot`, `numeric` | the truncation bounds fall below the exact planted differences and below the observed ratios of the integrated solution |
| `boot-lemma` | `planted_trunc`, `planted_boot` | `planted_trunc` also tests Lemma 2 against quadrature |
| `box-c0` | `bounds` | `planted_boot` stays silent: a larger m_e makes the bounds smaller but not below the planted differences; the sampling check catches it |
| `num-c` | `numeric` | — |
| `o-hat` | `o_formula`, `o_jets`, `o_manifold` | the three share the hats |

The code proves, as exact identities (sympy 1.14.0): the facts
of §1 (`reduce`), the series and its residual order (`series`), the structure and coefficients of O± in both routes (`o_jets`,
`o_manifold`), and the equality of the O formula with #172's (`o_formula`). It computes as outward-rounded interval
enclosures from exact rational coefficients (mpmath 1.3.0 `iv`, 40 digits): every constant of §3 and §4 (`bounds`; the same
functions in `planted_boot`). The random sampling inside `bounds` tests the code of Lemma 4 and is not part of the bound.
The Taylor coefficients of the box polynomials are exact; the only transcendental operations are exp, log and powers in
`iv`. **Numerical evidence**: `numeric`. **By hand, in this note**: Lemmas 1–3, the error
equations (4)–(5) (their algebra is also in `reduce`), the iteration of Steps 3–4, the Taylor arguments of §5. **Shared**
with #159, #168, #172: N (retyped, compared), the series (own solver, compared), #172's definition of O± (own code,
compared). The independent review that AGENTS.md asks for of a computer-assisted proof has not been done.

## 9. Record

Run of record: `theoremB_deriv348_output.txt` (checks, then every control; 18 min, exit 0). Notes on the work:
- The first form of `planted_trunc` compared a bound with t^i ≤ (1 + t)^i against t^i itself with a 1 % tolerance and
  failed; the tolerance was the test's error (the loss (1 + t)²/t² is part of Lemma 3), and the test now allows exactly that
  factor. A second planted test compared σt⁸ against a weight with an infinite sup and was replaced by the closed-form
  maximum of e^{−2t}(1 + t)⁸ (both before any run of record).
- No raw folder was written: the brief limited the files to `notes/warp/theoremB_deriv348*`, and the outputs are small text.
- Follow-ups: an independent review of §3's procedure and of `o_jets`/`o_manifold` (computer-assisted); an explicit η₁ for
  the closure failure (a gradient bound of Ξ± over Theorem A's box); m ≥ 4 needs only a longer comparison series and more
  iterations; the constants would drop by orders of magnitude if Step 0 used the solution's actual |ζ₀| instead of 1/4.

*Review (#573, [`review_theoremB348.md`](review_theoremB348.md)):* every step of §1–§5 is confirmed, with four gaps and no
error. The reviewer's own enclosures give M₁(θq) = 859 at (1, 0, 45), against 1.55e3 here: this note's enclosures of S₁ and
its y, e partials on the box are 2 to 4 times looser. The θq constants here are valid but about 1.8 times larger than needed.
F, p and q reproduce to 0.08–0.32 %.
