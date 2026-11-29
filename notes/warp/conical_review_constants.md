# Independent review of the constants behind Theorems D and E (#488, #484)


Outputs of record (the runs of record copied from the raw folders by the coordinator's review): `conical_review_constants_output.txt`
(#488, `I488-mac/logs/main_20261129T101540.log`) and `conical_review_constants_484_output.txt` (#484, `I484-mac/logs/main_20261129T104835.log`).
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

## 5. #484: the interval constants of #168 and #180, derived by hand

Written before `conical_attraction.py`, `conical_params.py` and the coordinator's `ind168.py` (raw `I168-mac`, it re-enclosed
most of M4–M6, M13–M15 for #168; it did not cover `E_bound`, which is #180's) were opened. What the reviewer read:
`conical_attraction.md` §1 (κ, μ, c, M, P), §2 (Lemmas 1, 2), §3 (Theorem A and its chain), §5 (Theorem C: Regime B, small and
huge sides), §9's table, §10; `conical_params.md` §1 (Lemma 3, Lemma 4, (2), (3)), §10, §11.

**Shared by statement:** P, κ, μ, c, M as defined in `conical_attraction.md` §1; the boxes and the stated bounds (the thing under
review); Lemma 3's identities, which §5.2 re-derives by hand. Notation as there: σ, b ≥ 0, a² = σb, u = σ + b, c = 1 + 2σ, κ = 1 − b + σ,
μ = 1 + 3σ − b + 2σ² − 6bσ, M = μ + (b − σ)ω, P(w) = −2aκw³ − Mw² + 4acw + c² − ω².

**Boxes.** M4 is stated on the cube 𝔠 = {σ, b ∈ [0, 1/500], a ∈ [0, 1/1000], |ω| ≤ 100} with a, σ, b independent. The lemma's
hypotheses (σ + b ≤ 1/500, a² = σb) describe a subset of 𝔠, so a bound on 𝔠 is the stronger statement. All sups below are on 𝔠.

### 5.1 Hand values of the constants (*proved*, by hand; each is the extreme of an explicit function)

M4, Lemma 1 on 𝔠. κ, μ, c, M are affine or quadratic in (σ, b, ω), monotone in each of σ, b on the box (μ_σ = 3 + 4σ − 6b > 0,
μ_b = −1 − 6σ < 0), so their extremes are at corners:

| item | function | hand extreme | stated |
|---|---|---|---|
| κ | 1 − b + σ | [0.998, 1.002] | [0.998, 1.002] |
| μ | | min 0.998 at (σ, b) = (0, 1/500) | ≥ 0.99 |
| c | 1 + 2σ | [1, 1.004] | [1, 1.01] |
| M | μ + (b − σ)ω | min 1 − 101/500 = 0.798 at (0, 1/500, ω = −100) | ≥ 0.79, ≥ 0.798 |
| (A) 4M − 3κ | 1 + 9σ − b + 8σ² − 24bσ + 4(b − σ)ω | min 0.198 at the same corner (1 − 401/500) | ≥ 0.1859 |
| (B) 32a²P(−1/(4a)) | κ − 2M + 32a²(c² − c − ω²) | max −1 + 201b − 205σ − 4σ² + 12bσ = −0.598 at a → 0, (0, 1/500, ω = −100) | ≤ −0.594 |
| (C) P′(2) | −24aκ − 4M + 4ac | ≤ −4·0.798 = −3.192 | < 0 |
| (C) P(2), P(−2) | −16aκ − 4M + 8ac + c² − ω², 16aκ − 4M − 8ac + c² − ω² | −ω² − 4(b − σ)ω ≤ 4(b − σ)² (at ω = −2(b − σ)), c² − 4μ = −3 − 8σ + 4b − 4σ² + 24bσ; at σ = 0, b = 1/500 (a = 0 for P(2), a = 1/1000 for P(−2)): sup P(2) = −3 + 4b + 4b² = −2.991984, sup P(−2) = −2.984016 | ≤ −2.1 |
| (D) c² + 16aκ + 8ac | increasing in σ, decreasing in b | 1.03208 at (1/500, 0, 1/1000) | ≤ 1.0321 ≤ 1.05² |
| (E) P(0) = c² − ω² | | ≥ 3/4 | > 0 |
| (E) P(±1/2), \|ω\| ≤ 1/2 | −aκ/4 − M/4 + 2ac + c² − ω², aκ/4 − M/4 − 2ac + c² − ω² | concave in ω, minimum at ω = ±1/2: c² − (μ + \|b − σ\|/2)/4 − 1/4 + a(2c − κ/4) (resp. a(κ/4 − 2c)), increasing in σ and b: inf P(1/2) = 1/2 (σ = b = a = 0), inf P(−1/2) = 1/2 − (7/4)(1/1000) = 0.49825 (a = 1/1000) | ≥ 0.496 |

The stated (A), (B), (C) numbers are weaker than the hand values: valid, not tight.

M5, Lemma 2. From P(−x) = 0 divided by x²: κ(1 − 2ax) = (κ − M) − 4ac/x − (ω² − c²)/x², κ − M = −(2σ + 2σ² − 6bσ) − (b − σ)ω.
With 1/x ≤ 4a and ω = 2/y: |ê| ≤ y²[(2σ + 2σ² + 6bσ) + 16a²(c + c²)]/κ + y·2|b − σ|/κ + 64a²/κ. On the simplex σ = uf,
b = u(1 − f) (a² = σb): the three coefficients divided by u are (2f + 2uf² + 6uf(1 − f) + 16uf(1 − f)(c + c²))/(1 + u(2f − 1)),
2|1 − 2f|/(1 + u(2f − 1)) and 64uf(1 − f)/(1 + u(2f − 1)).
- y² coefficient: at f = 1 it is (2 + 2u)/(1 + u) = 2; for f < 1 it is smaller (first-order expansion at f = 1: 2 − 1.92(1 − f)). Sup 2.
- y coefficient: at f = 0, 2/(1 − u) = 1000/499 = 2.004008 at u = 1/500. Sup 1000/499.
- constant: stationary at t = 1 − 2f with ut² − 2t + u = 0, t = (1 − √(1 − u²))/u ≈ u/2, value 16u(1 − t²)/(1 − ut) = 0.032000032 at u = 1/500. Sup 0.032000032.

Stated: 2.0362, 2.0041, 0.03206 (α = 51/25 = 2.04, β = 181/50 used afterwards). All valid; the y² coefficient is loose (2 against 2.0362).
Also |e| ≤ u(α + β/y) ≤ u(51/25 + 181/175) = (538/175)u = 3.0743u < (77/25)u for y ≥ 7/2.

M6, Theorem A's chain (closed forms). c_e = α(9/2)² + β(9/2) = 4131/100 + 1629/100 = 57.6. c_f ≥ c_e/2 + (9/2)² = 49.05 (49.25 with
c_e = 58) ≤ 50. σ₀ ≤ u₀ ≤ 1/1000 gives ū ≤ e^{9/2000}/1000 = 1.0045101·10⁻³. B = 1/4 + 4c_fū = 1/4 + 200ū ≤ 0.450902, H = B/(2·7/4) =
B/3.5 ≤ 0.128829, e^H ≤ 1.13750. Step 1: w₀ ≤ (1/y₀² − 1)/(2a₀) ≤ (1/14.0625 − 1)/(2a₀) = −0.46444/a₀ ≤ −1/(4a₀).

M13, Regime B. In |y| ≤ 1/50 with p = ay: Θ's three ratios divided by |p| are R₂ = |c₂/c₃|/|p| = |(b − σ) + yμ/2|/κ (since
G(G² − 1)σ² = a(b − σ), p/(2a) = y/2), R₁ = |c₁/c₃|^{1/2}/|p| = |p|(2c/κ)^{1/2}, R₀ = |c₀/c₃|^{1/3}/|p| = (a²|y|·|4 − c²y²|/(2κ))^{1/3}.
- R₂ ≤ (|b − σ| + |y|μ/2)/κ: max at (σ, b, y) = (1/500, 0, −1/50): (0.002 + 0.01·1.006008)/1.002 = 0.012036. Stated 0.01208.
- R₁ ≤ (a/50)(2c/κ)^{1/2} ≤ 2·10⁻⁵·1.4170 = 2.834·10⁻⁵. Stated 3·10⁻⁵.
- R₀ ≤ ((10⁻⁶)(1/50)(4)/(2·0.998))^{1/3} = 3.4221·10⁻³ (with the factor 4 − c²y² exactly: 3.42212·10⁻³). Stated 0.0035.
- 3 max ≤ 0.036108. Stated 0.0363 ≤ 0.037.

M14, small side. (ln|ω|)′ = p/G − 2 − pw (ω = 2a/p, p′ = p²w). For |w| ≤ 2, |ω| ≥ 1/2: |p|(1/G + 2) = (2a/|ω|)(σ/a + 2) = 2σ/|ω| + 4a/|ω| ≤ 4σ + 8a ≤ 0.016, so (ln|ω|)′ ≤ −1.984 exactly at σ = 1/500, a = 1/1000. Stated −1.98.

M15, huge side. By (1) and Lemma 2, y′ = y(4 − y)/2 − σy² + ê/2 and, with σ, u ≤ 1/500, y′/y ≥ L(y) := (4 − y)/2 − σy − (u/2)(αy + β) and
y′/y ≤ U(y) := (4 − y)/2 + (u/2)(αy + β). U′(y) = −1/2 + αu/2 < 0, L′ < 0.
- y ∈ [1/50, 1]: inf L = L(1) = 1.5 − 0.002 − 0.001(2.04 + 3.62) = 1.49234. Stated 1.4923 (the note's 1.49).
- y ∈ [1, 15/4]: y′ ≥ y L(y) ≥ min(1.49234, 3.75·L(15/4)) = 3.75·0.10623 = 0.39836 (L(15/4) = 0.10623). Stated y′ ≥ 1/10 (from L(15/4) alone).
- y ≥ 17/4: sup U = U(17/4) = −0.125 + 0.00204·4.25 + 0.00362 = −0.11271. Stated −0.104.

E_bound (Lemma 4). Lemma 3 re-derived: from (a) (1 − e)²(κ(1 − e) − M) = 4a²Q, Q = ω² + 2c(1 − e) − c², and κ − M above, with E = e +
2σ + (b − σ)ω: κE = (κ − M) − 4a²Q/(1 − e)² + 2σκ + κ(b − σ)ω = 4a² − 4a²Q/(1 − e)² − (b − σ)²ω (the σ-terms sum to 4bσ = 4a²; 1 − κ = b −
σ). And (1 − e)² − Q = (1 − e − c)² − ω² = (e + 2σ)² − ω². With σ = θu, b = (1 − θ)u, e = εu, 4a² = 4θ(1 − θ)u²:

    E/u² = [4θ(1 − θ)(u²(ε + 2θ)² − ω²)/(1 − εu)² − (1 − 2θ)²ω]/(1 − u(1 − 2θ)),    (E3)

equal to the printed (3). Bound by hand: for |ε| ≤ 77/25, u ≤ 1/500, ω ∈ [4/9, 4/7]: u²(ε + 2θ)² ≤ (5.08/500)² < ω², so the bracket
is negative; with s = θ(1 − θ) ∈ [0, 1/4] and (1 − εu)⁻² ≤ 1.01243: |E|/u² ≤ [4sω²·1.01243 + (1 − 4s)ω]/(1 − u(1 − 2θ)) = [ω − 4sω(1 − 1.01243ω)]/(1 − u(1 − 2θ)) ≤
ω/(1 − u(1 − 2θ)) ≤ (4/7)/(1 − 1/500) = 2000/3493 = 0.572573, attained at θ = 0 (any ε, u = 1/500, ω = 4/7: E/u² = −ω/(1 − u)).
**So |E| ≤ (2000/3493)u² on the box, *proved* by hand, and K_E = 1 holds with margin 1.75.** The printed "true supremum 0.5714" is the
limit u → 0 (4/7 = 0.571429) and a sample maximum; the supremum on the box is 0.572573.

### 5.2 What the second implementation encloses

Each stated bound is an inequality sup/inf f ≤/≥ s over an explicit box. The code (own branch and bound over `mpmath.iv`, 50 digits)
returns for each: a certified bound U (the largest cell upper end) and a rigorous point value L (an interval evaluation at a cell
midpoint), so that L ≤ sup ≤ U; the verdict is **proved** if U ≤ s, **refuted** if L > s. A mutation tightens s past the true sup (to
L's neighborhood) and must give **refuted**. (§6 onward: the checks, results and verdict.)

## 6. #484: results

`conical_review_constants_484.py` (own branch and bound over `mpmath.iv`, 50 digits; imports nothing of #168 or #180). Columns: the
stated bound; the hand value (§5.1); mine: the certified bound (sup: upper end U; inf: lower end), with the point value L in the log;
"stronger" means my certified bound is a better valid bound than the stated one. Every verdict is PROVED (U ≤ stated). Run of record
`I484-mac/logs/main_*.log`.

| constant | box | stated | hand | mine (certified) | relation |
|---|---|---|---|---|---|
| M4 κ ≤ , ≥ | cube | 1.002, 0.998 | 1.002, 0.998 | 1.002, 0.998 | equal |
| M4 μ ≥ | cube | 0.99 | 0.998 | 0.99799991 | stronger by 0.008 |
| M4 c ≤ | cube | 1.01 | 1.004 | 1.004 | stronger by 0.006 |
| M4 M ≥ | cube | 0.798 (0.79 in Lemma 1) | 0.798 | 0.79799995 | equal |
| M4 (A) 4M − 3κ ≥ | cube | 0.1859 | 0.198 | 0.19799998 | stronger by 0.0121 |
| M4 (B) 32a²P(−1/(4a)) ≤ | cube | −0.594 | −0.598 | −0.59799995 | stronger by 0.004 |
| M4 (C) P(2) ≤, P(−2) ≤ | cube | −2.1 | −2.991984, −2.984016 | −2.9919837, −2.9840157 | stronger by 0.89, 0.88 |
| M4 (C) P′(2) < 0 | cube | 0 | −3.192 | −3.1919998 | stronger |
| M4 (D) c² + 16aκ + 8ac ≤ | cube | 1.0321 | 1.03208 | 1.03208 | stronger by 2e-5 |
| M4 (E) P(0), P(1/2), P(−1/2) ≥ | \|ω\| ≤ 1/2 | 0.496 | 0.75, 0.5, 0.49825 | 0.75, 0.49999995, 0.49824995 | stronger by 0.254, 0.004, 0.00225 |
| M5 y², y, constant coefficient ≤ | simplex | 2.0362, 2.0041, 0.03206 | 2, 1000/499 = 2.004008, 0.032000032 | 2.0000005, 2.004008, 0.032000039 | stronger by 0.036, 9e-5, 6e-5 |
| M6 c_e, c_f, ū, B, H, e^H, Step 1 | exact | 58, 50, 1.0046e-3, 0.451, 0.129, 1.14, −0.464 | 57.6, 49.05, 1.00451e-3, 0.450902, 0.128829, 1.137496, −0.46444 | same (closed forms) | equal (stated bounds rounded up) |
| M13 R₂, R₁, R₀ ≤ | \|y\| ≤ 1/50 | 0.01208, 3e-5, 0.0035 | 0.012036008, 2.834e-5, 3.42212e-3 | 0.012036009, (R₁² 8.0320005e-10), (R₀³ 4.0076156e-8) | stronger |
| M13 3 max ≤ | | 0.0363 | 0.036108 | 0.036108 | stronger by 1.9e-4 |
| M14 (2σ + 4a)/\|ω\| ≤, so (ln\|ω\|)′ ≤ −2 + that | \|ω\| ≥ 1/2 | 0.016, −1.984 | 0.016 | 0.016 | equal |
| M15 inf y′/y ≥ on [1/50, 1] | | 1.4923 | 1.49234 | 1.49234 | equal (stronger by 4e-5) |
| M15 inf y′ ≥ on [1, 15/4] | | 0.1062 (1/10) | 0.3983625 | 0.39836247 | stronger by 0.29 |
| M15 sup y′/y ≤ on [17/4, ∞) | | −0.1042 | −0.11271 | −0.11270999 | stronger by 0.0085 |
| E_bound sup \|E\|/u² ≤ (K_E = 1) | box of (E3) | 0.6140 | 2000/3493 = 0.57257372 | 0.57257376 | stronger by 0.041; margin to K_E = 1 is 1.75 |

None is weaker. The enclosure is tight in every row (point value L within 1e-6 relative of U), so these are the true extrema, equal
to the hand values (`hand`: 25 of 25 inside their enclosures, widest gap 5.2e-7).

## 7. #484: checks

Twelve checks, fifteen mutations. Bars, mutations and the development record are in `negative-mass-raw/I484-mac/README.md`, written
before the run of record (script sha256 ff2f6ca4…). `logs/main_*.log`: 12 of 12 pass, exit 0. `logs/controls_*.log`: see §8.

| check | result | status |
|---|---|---|
| `plant` | the prover on four functions with known sup: [1.0000000, 1.0000025] (sup 1), [0.5725737, 0.5725737] (2000/3493), [1.0000000, 1.0024999] (sup 1), [−1.7e-6, 0] (sup 0); each PROVED at sup + 3 gap and REFUTED at sup − 3 gap | planted |
| `m4`, `m5`, `m13`, `m14`, `m15`, `eb` | all 14, 3, 3, 1, 3 + U′, 2 claims PROVED | certified |
| `m6`, `eb_rational` | the chain's closed forms with `iv.exp`; 538/175 < 77/25 | certified, exact |
| `hand` | 25 hand values inside their enclosures, gap ≤ 5.2e-7 relative | certified, two-way |
| `lemma1_roots` | 1500 `mp.polyroots` points: one real root ≤ −1/(4a); the others in (−2, 2), none for \|ω\| > 1.05; two in (−2, −1/2), (1/2, 2) for \|ω\| ≤ 1/2 | numerical evidence |
| `ehat_roots` | 1200 points: \|ê\| ≤ u(αy² + βy) with max ratio 0.8611; the three y′ bounds hold; 616 points with y ∈ [7/2, 9/2]: E from the root equals (E3) to 1e-25, max \|e\|/u = 1.5306 (bound 3.08), max \|E\|/u² = 0.5612 (≤ 0.5726) | numerical evidence |

## 8. #484: verdict, differences, proposed text

**Verdict.** Every constant of M4, M5, M6, M13, M14, M15 and `E_bound` re-encloses equal to or stronger than the stated one (§6); none is
weaker and none fails. The hand values of §5.1 and the interval enclosures agree to 5.2e-7. #168's and #180's interval constants are
*certified* a second time, with other code and other arithmetic. With #416 (Proposition 6 and Theorem D's five conditions) and #418, #488
(Theorem E's constants), Theorem D's computer-assisted parts are reviewed in full. The supremum of |E|/u² on the box is 2000/3493 =
0.572573, *proved* by hand (§5.1) and enclosed as [0.57257372, 0.57257376]: K_E = 1 holds with margin 1.75.

**Mutations (a constant tightened past its true value).** All fifteen fire the declared checks (`logs/controls_*.log`, every line OK; the detached process's exit code was not captured). The seven `tight-*` mutations move a group's stated bounds to 1e-3 relative past the hand value, i.e. a constant tightened past its true value: they give REFUTED (a point of the box above the tightened bound), never merely UNDECIDED, on 14 (M4), 3 (M5), 3 (M13), 1 (M14), 3 (M15), 1 (`E_bound`) claims, and make M6's closed forms and 538/175 < 77/25 fail. `bnb-nosplit` leaves 11 claims UNDECIDED and `bnb-drop` puts U below the true sup (`plant`, `hand`). The six formula and sampler mutations (`E3-sign`, `m5-coef0`, `m13-R2-nomu`, `m15-L-nosigma`, `lemma1-bound`, `lemma2-alpha1`) are caught by the hand values and by the root samplers, not by the claims.

**Differences named** (none changes a value or a conclusion):
1. **Weaker but valid stated numbers in M4:** (A) 0.1859 (true 0.198), (B) −0.594 (−0.598), P(±2) ≤ −2.1 (−2.9920, −2.9840), (E) 0.496
   (0.5, 0.49825), μ ≥ 0.99 (0.998), c ≤ 1.01 (1.004), (D) 1.0321 (1.03208). Equal: κ, M ≥ 0.798.
2. **M5:** the y² coefficient is 2 (at f = 1), stated 2.0362; α = 51/25 inherits the slack.
3. **M13:** 0.01208 (0.012036), 3·10⁻⁵ (2.834·10⁻⁵), 0.0035 (0.0034221), 0.0363 (0.036108).
4. **M15, huge side.** (i) −0.1042 is the bound at y = 17/4 with +σy² (|σy²| ≤ σy²): (−0.4790 + 0.0361)/4.25 = −0.1042. With the sign of
   the term (−σy² ≤ 0) it is −0.11271. (ii) "(the bracket is increasing in y)" is wrong: L′ = −1/2 − σ − αu/2 and U′ = −1/2 + αu/2 are
   negative. The endpoints used (1, 15/4, 17/4) are the right ones for a decreasing function, so no number changes. (iii) 0.1062 is the
   bracket at 15/4; the infimum of y′ on [1, 15/4] is 0.39836.
5. **Lemma 4.** "The true supremum is 0.5714" is the limit u → 0 (4/7 = 0.571429) and `E_numeric`'s sample maximum. The supremum on the
   box is 0.572573 (θ = 0, u = 1/500, ω = 4/7).
6. **`conical_attraction.md` §10** ends "The independent review of this computer-assisted proof is not done: it should re-derive the
   interval constants of M4, M5, M6, M13 to M15 with other code." That is stale: the coordinator's `ind168.py` did it (the review section of the same
   note), and this note does it again.

Proposed text (not applied).

`conical_params.md` Lemma 4, replacing "The true supremum is 0.5714 (`E_numeric`, at θ = 0, ω = 4/7).":

> The supremum of the right side of (3) on the box is 2000/3493 = 0.57257 (θ = 0, u = 1/500, ω = 4/7): *proved* by hand and enclosed
> independently (#484, [`conical_review_constants.md`](conical_review_constants.md) §5–§8), so K_E = 1 holds with margin 1.75.
> `E_numeric`'s sample maximum is 0.5714, the limit u → 0 is 4/7.

`conical_params.md` the review line at the top: "the interval code of `E_bound` and #168's constants are not covered" → "`E_bound` and #168's interval constants:
independently reviewed (#484)". §10, `E_bound` row: "**certified** (exact rational intervals), independently reviewed (#484)".

`conical_attraction.md` §10, last sentence:

> The independent review of this computer-assisted proof was done twice: by `ind168.py` (the coordinator's review below) and by #484
> (`conical_review_constants_484.py`), which re-derived the interval constants of M4, M5, M6, M13 to M15 and of Lemma 4's `E_bound` with
> other code: every constant equal or stronger.

`conical_attraction.md` Theorem C, huge side, replacing "(the bracket is increasing in y)":

> (the brackets are decreasing in y; −0.104 bounds \|σy²\| by σy²: with the sign of the term the bound is −0.1127)

The stated numbers of M4, M5 and M13 may stay: they are valid and the tighter values are in §6.
