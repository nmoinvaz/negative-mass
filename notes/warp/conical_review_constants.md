# Independent review of the constants behind Theorems D and E (#488, #484)

November 2026, issues [#488](https://github.com/nmoinvaz/negative-mass/issues/488) (this note's §1–§3) and
[#484](https://github.com/nmoinvaz/negative-mass/issues/484) (§4 onward, written after #488 closes). The reviewer wrote none of
#168, #180, #416 or #418. Status words as in AGENTS.md: *proved* (by hand), *certified* (interval or exact arithmetic, trusted
code named), *numerical evidence* (sampled). Raw logs: `negative-mass-raw/I488-mac/` and `I484-mac/`.

## 1. #488: Theorem E's hand step, derived

What the reviewer read before deriving: `conical_params.md` §5 (Theorem E, (8) and the constants sentence), §1 (formula (1),
Lemma 4, Lemma 5), §6 (the η_R table), `conical_params_constants.md` §1–§3 and §5 (the statements of k_ζ, k_g, k₁, k′, k″ and
the η₁ list), and `conical_attraction.md` Theorem A. Not opened until §1.8 was written: `conical_params_constants.py`.

**Shared by statement** (taken as given, not re-proved here): formula (1); Theorem A (a), (c), (e) for solutions with |ζ₀| ≤ 1/4,
u₀ ≤ 1/1000, |ê₀| ≤ 1; the two certified constants k_ζ(g_hi) ≤ 16 + 1.01 g_hi and k_g ≤ 237/50 on the box |ζ| ≤ 1/2, u ≤ 1/500
(#418); the eight triples (F_∞, C, η_R) of §6. **Not blind:** the η₁ list of #418 was read before the recomputation of §2.

### 1.1 Setup

Absolute variable t = ln η, σ = e^{−2t}, ′ = d/dt, y = 4 + ζ, g = G², u = σ(1 + g). By (1), along a solution on the huge root

    (ln G)′ = σy = σ(4 + ζ),    ζ′ = −2ζ + f(ζ, σ, g),    f = −ζ²/2 + ê/2 − σy²,

with f analytic in (ζ, σ, g) on the open set {G > 0, y > 1/50, u < 1/500} (Theorem A Step 4). Put z = ζ/σ. Since σ′ = −2σ,

    z′ = ζ′/σ + 2z = f(σz, σ, g)/σ =: Z(σ, z, g).

Two solutions, indexed 1 and 2, in Theorem A's class, with the same F_∞ and the same phase c. Both are defined for t ≥ t_s :=
max(ln η₀, ln η₀′) > 0. Put λ = ln G₁ − ln G₂, ξ = z₁ − z₂. Both solutions have the same σ at the same t. Then

    λ′ = σ(y₁ − y₂) = σ(ζ₁ − ζ₂) = σ²ξ,        ξ′ = Z(σ, z₁, g₁) − Z(σ, z₂, g₂).                        (R1)

Constants. k_ζ(g_hi) := sup |f_ζ|/(|ζ| + σ) and k_g := sup |f_g|/σ, over the box 𝔅(g_hi) = {|ζ| ≤ 1/2, σ ≥ 0, g ≥ 0, u ≤ 1/500, g ≤ g_hi}.
They are finite and both are suprema over the whole box, including σ → 0 (f_ζ(0, 0, g) = 0 and f_g(ζ, 0, g) = 0 make the
ratios finite, §1.7).

### 1.2 Step A: |z| ≤ k₁(1 + t) from Theorem A (c)

Theorem A (c): |ζ| ≤ 1.14(|ζ₀| + 50ūτ)e^{−2τ}, τ = ln(η/η₀) = t − t₀, t₀ := ln η₀. Since σ = σ₀e^{−2τ} = η₀⁻²e^{−2τ},

    |z| = |ζ|/σ ≤ 1.14η₀²(|ζ₀| + 50ū(t − t₀)) ≤ 1.14η₀²(1/4 + 50ū(t − t₀)),    t ≥ t₀.

Put α = (1/4), β = 50ū and h(t) = (α + β(t − t₀))/(1 + t) on [t₀, ∞). Then h′(t) has the sign of β(1 + t) − (α + β(t − t₀)) =
β(1 + t₀) − α, a constant. So h is monotone and sup_{t ≥ t₀} h = max(h(t₀), h(∞)) = max(α/(1 + t₀), β). Hence

    |z| ≤ k₁(1 + t),    k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū),    t ≥ t₀.                              (R2)

This k₁ is the best constant of the form k₁(1 + t) that Theorem A (c) gives (the supremum of the ratio, attained at t = t₀ or as
t → ∞). Where ū comes from: ū = e^{9σ₀/2}u₀ with u₀ = σ₀(1 + G₀²). Along the solution G is increasing to F_∞ (Theorem A (e)), so
G₀ ≤ F_∞ and ū ≤ ū* := e^{9σ₀/2}σ₀(1 + F_∞²). The maximum is monotone in ū, so k₁ with ū* is an upper bound, which is what
#418 uses (g_hi := F_∞²). For two solutions, k₁ is the larger of the two (they differ only through η₀ and ū).

### 1.3 Step B: the segment lies in the box

Fix t. The points P_i = (ζ_i, g_i), i = 1, 2, have |ζ_i| ≤ 0.451 < 1/2 (Theorem A (b)), u_i = σ(1 + g_i) ≤ ū e^{−2τ} ≤ 1.0046·10⁻³ <
1/500 (Theorem A (d)), and g_i = G_i² ≤ F_∞² =: g_hi (G_i increasing to F_∞). At fixed σ > 0 the set {(ζ, g) : |ζ| ≤ 1/2, 0 ≤ g ≤
1/(500σ) − 1, g ≤ g_hi} is an intersection of half-planes, so it is convex. So P_s = P₂ + s(P₁ − P₂), s ∈ [0, 1], is in 𝔅(g_hi),
and f is analytic on a neighborhood of the segment (u_s < 1/500). The map z ↦ ζ = σz is linear at fixed σ, so the segment in (z, g)
is the image of the segment in (ζ, g) and |z_s| ≤ max(|z₁|, |z₂|).

### 1.4 Step C: k′

Mean value theorem on the segment (Z is C¹ there, §1.3):

    ξ′ = ∫₀¹ [Z_z(σ, z_s, g_s) ξ + Z_g(σ, z_s, g_s)(g₁ − g₂)] ds.                                  (R3)

With Z = f(σz, σ, g)/σ: Z_z = f_ζ(σz, σ, g) (the σ cancels) and Z_g = f_g(σz, σ, g)/σ. By definition of k_ζ, k_g on 𝔅(g_hi):

    |Z_z| ≤ k_ζ(σ|z_s| + σ) = k_ζσ(1 + |z_s|) ≤ k_ζσ(1 + k₁(1 + t)),        |Z_g| ≤ k_g.

For t ≥ 0: 1 ≤ 1 + t, so 1 + k₁(1 + t) ≤ (1 + k₁)(1 + t). Hence |Z_z| ≤ k′σ(1 + t) with **k′ = k_ζ(1 + k₁)**, k_ζ := k_ζ(g_hi).

### 1.5 Step D: k″

g = e^{2 ln G}. For ln G between ln G₂ and ln G₁ both ≤ ln F_∞, d g/d(ln G) = 2e^{2 ln G} ≤ 2F_∞² = 2g_hi. So
|g₁ − g₂| ≤ 2g_hi|λ| (the mean value theorem on the real function s ↦ e^{2s}; no factor e^{|λ|}). With |Z_g| ≤ k_g:

    |ξ′| ≤ k′σ(1 + t)|ξ| + k″|λ|,    **k″ = 2g_hi k_g**.                                                   (R4)

### 1.6 Step E: the contraction ε(t)

Same limit and phase: z_i − φ₁t → c with φ₁ = −4(g_∞ + 7) the same for both (Proposition 6), so ξ → 0; G_i → F_∞ so λ → 0.
Both are bounded on [t, ∞). Let Ξ(t) = sup_{s ≥ t}|ξ(s)| < ∞.

λ(t) = −∫_t^∞ σ²ξ, so |λ(t)| ≤ Ξ(t)∫_t^∞ e^{−4s}ds = σ(t)²Ξ(t)/4. For s ≥ t, |λ(s)| ≤ σ(s)²Ξ(t)/4 as Ξ is nonincreasing. From
(R4), ξ(t) = −∫_t^∞ ξ′ and ∫_t^∞ e^{−2s}(1 + s)ds = e^{−2t}(1/2 + t/2 + 1/4) = σ(t)(2t + 3)/4, ∫_t^∞ σ² = σ(t)²/4:

    |ξ(t)| ≤ Ξ(t)ε(t),    ε(t) := k′σ(2t + 3)/4 + k″σ²/16.                                            (R5)

ε is decreasing for t > −1: d/dt[σ(2t + 3)] = −2σ(2t + 3) + 2σ = −4σ(t + 1) < 0 and σ² decreases. So for s ≥ t, |ξ(s)| ≤
Ξ(s)ε(s) ≤ Ξ(t)ε(t), hence Ξ(t) ≤ ε(t)Ξ(t). If ε(t₁) < 1 then Ξ(t₁) = 0: the solutions agree on [t₁, ∞), then at t₁ they
have the same (G, ζ) and by Lemma 3 the same F″, and ODE uniqueness gives the agreement down to max(η₀, η₀′). The explicit
threshold: η₁ = the least integer ≥ max(η₀, η₀′) with ε(ln η₁) ≤ 1/2; since ε decreases, ε ≤ 1/2 on [ln η₁, ∞).

### 1.7 Hand lower bounds for k_ζ and k_g (sharpness, and a check the declared values must pass)

Lemma 5: f = −ζ²/2 − σ(28 + 4g + 15ζ + gζ + 2ζ²) + y²E/2, with E = O(u²) analytic (Lemma 3 (e)), E_ζ = O(u²), E_g = σE_b = O(σu).
Then f_ζ = −ζ − σ(15 + g + 4ζ) + O(u²) and f_g = −σ(4 + ζ) + O(σu). At ζ = 0, σ → 0, g = g_hi: |f_ζ|/(|ζ| + σ) → 15 + g_hi.
At ζ = 1/2, σ → 0: |f_g|/σ → 9/2. So **k_ζ(g_hi) ≥ 15 + g_hi and k_g ≥ 9/2** (by hand), and the certified 16 + 1.01 g_hi and
237/50 = 4.74 sit above them by at most 1 + 0.01 g_hi and 0.24. A declared constant below these would be wrong.

### 1.8 Conditions on the use of (R2)–(R5), as the hand step needs them

1. (R2) holds for t ≥ ln η₀ of the solution, and (R3)–(R5) need t ≥ 0 and t ≥ t_s. All are met for t ≥ ln η₀ > 0.
2. The explicit η₁ of #418 is the threshold for two solutions that **both start at η_R** with Theorem D's data (|ζ₀| ≤ 1/4, G₀ ≤
   F_∞, u₀ ≤ 1/1000): then k₁ is the same for both. Theorem E itself does not give an η₁ for a pair that starts elsewhere: k₁ ∝ η₀²
   (when the first term dominates) so a solution that starts at η₀′ > η_R has k₁′ ≫ k₁ and a different threshold. Theorem E only
   needs ε(t) → 0, which holds for any η₀, η₀′.
3. Theorem A's class has u ≤ ū ≤ 1.0046·10⁻³ < 1/500 strictly, so the closed box u ≤ 1/500 of the certified k_ζ, k_g contains every
   point of both solutions and the segment (§1.3).
4. The class is not all of 𝔅: only |ζ| ≤ 0.451 occurs. The constants are suprema over the larger box, so they are valid and
   not sharp for the class.

(§2 onward: the recomputation, the checks and the verdict. Written after the code.)
