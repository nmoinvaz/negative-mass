# Independent review of the constants behind Theorems D and E (#488, #484)

November 2026, issues [#488](https://github.com/nmoinvaz/negative-mass/issues/488) (this note's §1–§4) and
[#484](https://github.com/nmoinvaz/negative-mass/issues/484) (§5 onward, written after #488 closes). The reviewer wrote none of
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

## 2. #488: the eight η₁ from the reviewer's constants

`conical_review_constants.py` (own code; `mpmath.iv` at 50 digits for ln and exp, σ = η⁻² exact; Newton on Lemma 3's fixed-point
form for the model f). The constants are the declared k_ζ = 16 + 1.01 g_hi, k_g = 237/50, g_hi = F_∞², η₀ = η_R; k₁, k′, k″ from
§1.2, §1.4, §1.5; η₁ the least integer ≥ η_R whose enclosure of ε(ln η₁) has upper end ≤ 1/2, with ε(η₁ − 1) > 1/2.

| F_∞ | C | η_R | g_hi | k₁ | k′ | k″ | ε(η_R) | η₁ | ε(η₁) | η₁/η_R | #418's η₁ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.001 | 0 | 32 | 1e-6 | 65.351 | 1061.6 | 9.48e-6 | 2.574 | 79 | 0.4992 | 2.47 | 79 |
| 0.5 | −100 | 56 | 0.25 | 177.85 | 2906.8 | 2.37 | 2.561 | 137 | 0.4971 | 2.45 | 137 |
| 1 | 0 | 45 | 1 | 120.07 | 2059.4 | 9.48 | 2.698 | 114 | 0.4941 | 2.53 | 114 |
| 3 | 0 | 101 | 9 | 570.25 | 14333 | 85.32 | 4.296 | 323 | 0.4999 | 3.20 | 323 |
| 12 | 0 | 381 | 144 | 8265.3 | 1.3345e6 | 1365.1 | 34.21 | 3596 | 0.4999 | 9.44 | 3596 |
| 128 | 0 | 4048 | 16384 | 9.3395e5 | 1.547e10 | 1.5532e5 | 4629 | 474767 | 0.5000 | 117.3 | 474767 |
| 0.1 | −1e5 | 4173 | 0.01 | 5.3157e5 | 8.5105e6 | 0.0948 | 2.404 | 9526 | 0.5000 | 2.28 | 9526 |
| 0.001 | −1e8 | 1319640 | 1e-6 | 3.2884e10 | 5.2614e11 | 9.48e-6 | 2.356 | 2936833 | 0.5000 | 2.23 | 2936833 |

**All eight η₁ equal #418's**, and so do k₁, k′, k″ and ε(η_R) to the digits printed there. *Certified* (interval enclosures,
trusted code `mpmath.iv`) given the declared k_ζ, k_g and the hand step of §1. In all eight, ε(η_R) > 1/2 (2.4 to 4629): the
contraction does not hold at η_R, as #418 says.

Two side readings (the same script, not claims):

- If F_∞ = 3 started at η_R = 100 (#416: the box condition holds one integer below the table's 101), η₁ is still 323.
- A bracket: with k_ζ = 15 + g_hi and k_g = 9/2 (the hand lower bounds of §1.7, so no valid constant is smaller) η₁ = 77, 132,
  110, 316, 3567, 472315, 9209, 2840688. The certified slack in k_ζ and k_g moves η₁ by at most 3.7 % (F_∞ = 0.5: 137
  against 132). The size of η₁ comes from k₁ ∝ η₀² (§1.2), not from the certification of k_ζ.

## 3. #488: the checks

Twelve checks, ten mutations, bars and development record in `negative-mass-raw/I488-mac/README.md` (written before the run
of record, script sha256 908f2635…). Run of record `logs/main_20261129T101540.log`: 12 of 12 pass, exit 0;
`logs/controls_20261129T101540.log`: nominal passes and all ten mutations fire the declared checks, exit 0.

| check | result | status |
|---|---|---|
| `eps_form`, `eps_deriv` | ε's two integrals equal sympy's (difference 0) and `mp.quad`'s (1e-50); d/dt[σ(2t + 3)] = −4σ(t + 1); ε decreasing on the grid in all eight cases | exact |
| `k1_plant` | sup of Theorem A (c)'s ratio to k₁(1 + t) = 1.000000000 at both plants (first term dominating at η₀ = 32, second at η₀ = 1000) | planted |
| `kp_plant`, `kpp_plant` | the equality cases of 1 + k₁(1 + t) ≤ (1 + k₁)(1 + t) (t = 0) and |g₁ − g₂| ≤ 2g_hi|λ| (λ → 0) give ratio 1.000000000000 / 0.999999999999 in all eight cases | planted |
| `eta1_plant` | thresholds with a closed form (N up to 10⁶) and two root-found: equal | planted |
| `eta1_eight` | equal to #418's list; ε(η₁) ≤ 1/2 < ε(η₁ − 1) | certified |
| `lower_hand` | f_ζ/σ at ζ = 0 gives 15 + g to 1e-6 relative (real f, g from 10⁻³ to 16384) and f_g/σ gives 4.500000026 at ζ = 1/2: the declared k_ζ, k_g are above the hand lower bounds | numerical evidence |
| `root_xcheck` | Newton's e equals `mp.polyroots` of P's e to 1.8e-61 (mp) and 4.2e-16 (float64) at 150 points | numerical evidence |
| `lip_plant`, `lip_real` | the pointwise Lipschitz inequality (R3)+(R4) on 3e5 pairs: planted max ratio 0.999995 (tight), real f 0.951 (declared constants) | planted, numerical evidence |
| `class_chain` | 33 integrations of (1) in Theorem A's class (η₀ = 32 … 381) and all 123 pairs: max |z|/(k₁(1 + t)) = 0.8772 (= 1/1.14, at t₀), Theorem A (c) ratio 0.934, (R4) ratio 0.802 | numerical evidence |

**Blind spots of the checks, by their mutations.** `kp-drop1` (k′ = k_ζk₁) changes η₁ by 1 in two of eight cases, and `kpp-nofac2`
(k″ = g_hi k_g) and `eps-drop2` change none (`eta1_eight` passes under both in the controls log): the η₁ list alone cannot
tell these derivations from their near-misses, because the k″ term is negligible in the eight cases. `kp_plant`,
`kpp_plant` and `eps_form` close that; they test the hand derivation at its equality cases, not the numbers.

## 4. #488: verdict, differences, proposed text

**Verdict.** Every step of #418's hand derivation re-derives: |z| ≤ k₁(1 + t) with k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū) (§1.2),
the segment in the box (§1.3), k′ = k_ζ(1 + k₁) (§1.4), k″ = 2g_hi k_g (§1.5), ε(t) (§1.6), and the eight η₁ (§2). The derivation
is *proved* (by hand, §1) from Theorem A (a), (c), (e), formula (1) and the two certified constants, and checked as above. No step
differs in value. Three differences of statement, none changing a number:

1. **The reason for |z| ≤ k₁(1 + t).** `conical_params.md` §5 (8) gives "(z′ → φ₁ bounded)". That does not give an explicit k₁. The
   explicit k₁ comes from Theorem A (c), as the constants sentence below (8) says. The reason in (8) should be Theorem A (c).
2. **k against k_ζ, k_g.** The proof before (8) has one constant k for |f_ζ| ≤ k(|ζ| + σ) and |f_g| ≤ kσ. The explicit constants
   are two, k_ζ(g_hi) and k_g; k′ = k_ζ(1 + k₁) uses only k_ζ and k″ = 2g_hi k_g only k_g. The wording should use the two names.
3. **ū.** §5's "50ū" is Theorem A's ū = e^{9σ₀/2}σ₀(1 + G₀²). The value used is the larger ū* = e^{9σ₀/2}σ₀(1 + F_∞²) (G₀ ≤ F_∞),
   as `conical_params_constants.md` §3.4 says. Both are valid upper bounds (the max in k₁ is monotone in ū); §5 should name ū*.

Two additions the review supports: k₁ is the *best* constant of the form k₁(1 + t) from Theorem A (c) (§1.2); and η₁ is the
threshold for two solutions that both start at η_R with Theorem D's data (§1.8 item 2).

**Opened after the run of record** (for the comparison only): `conical_params_constants.py` lines 643–686 (`class_constants`,
`eps_of`, `first_eta`). They are the same formulas: k₁ with `t0lo` (a lower bound of ln η₀, conservative), k′ = k_z(1 + k₁), k″ =
2 g_hi k_g, ε as in §1.6, the least integer by doubling and bisection. The difference is the arithmetic only: exact Fractions with
atanh-series bounds of ln there, `mpmath.iv` here. What the two share: the statements in the notes, the declared k_ζ, k_g, the
eight triples and the formulas above (they are what is being reviewed).

Proposed text (not applied).

`conical_params.md` §5, the line before (8), replacing "there are constants k, k₁ with |f_ζ(ζ, σ, g)| ≤ k(|ζ| + σ) and |f_g(ζ, σ, g)| ≤ kσ":

> there are constants k_ζ(g_hi), k_g with |f_ζ(ζ, σ, g)| ≤ k_ζ(|ζ| + σ) and |f_g(ζ, σ, g)| ≤ k_gσ for g ≤ g_hi, and k₁ with

(8), replacing "(z′ → φ₁ bounded)":

> (Theorem A (c): |z| ≤ 1.14η₀²(|ζ₀| + 50ūτ) with τ = t − ln η₀)

The constants sentence after the proof, replacing "k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū), k′ = k_ζ(1 + k₁), k″ = 2g_hi k_g with g_hi =
F_∞² (*conditional* on Theorem A (c))":

> k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū), ū = e^{9σ₀/2}σ₀(1 + g_hi) (the best constant of the form k₁(1 + t) from Theorem A (c)),
> k′ = k_ζ(1 + k₁), k″ = 2g_hi k_g with g_hi = F_∞² (*proved* by hand from Theorem A (a), (c), (e) and the certified k_ζ, k_g; re-derived
> independently, #488, [`conical_review_constants.md`](conical_review_constants.md) §1). The η₁ are the thresholds for two solutions
> that both start at η_R with Theorem D's data.

`conical_params.md` §10, item 5: "(hand)" → "(hand; independently re-derived, #488)". `conical_params_constants.md` §1, the k₁, k′, k″ row:
status *proved* (by hand) from Theorem A, "independently re-derived (#488)".

`conical_attraction.md`: no change. Theorem A (c) is used as stated, with |ζ₀| ≤ 1/4.

(§5 onward: #484.)
