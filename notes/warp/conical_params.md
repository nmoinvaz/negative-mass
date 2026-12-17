# Which (F_∞, C) the conical limit family realizes

November 2026, issue [#180](https://github.com/nmoinvaz/negative-mass/issues/180). Script
[`conical_params.py`](conical_params.py), its stdout [`conical_params_output.txt`](conical_params_output.txt). It
continues [`conical_attraction.md`](conical_attraction.md) (#168: Theorems A and B, Lemmas 1 and 2, the link M10) and
answers its "Not claimed" line. Status words as in AGENTS.md: **proved** (every step written here), **certified**
(computer-assisted: an exact rational computation whose code is named), **checked symbolically**, **numerical
evidence**, **conditional**. The computer-assisted parts need an independent review before they are relied on; it was
done for Proposition 6 and Theorem D by #416 ([`conical_params_review.md`](conical_params_review.md)): the five bounds re-derived by
hand and equal to §2's, Theorem D's conditions reimplemented in exact rationals and equal to the certificate's at every η_R of the
table. `E_bound` and #168's interval constants: independently reviewed (#484); Theorem E's hand step: independently re-derived (#488).

## Answer

**Every pair (F_∞ ≠ 0, C ∈ ℝ) is realized, as a germ at infinity, and the realizing solution is unique in #168's
class.** For each pair and each integer η₀ ≥ η_R(F_∞, C) there is a solution of N = 0 on [η₀, ∞) with that limit and
that C (Theorem D: exact rational certificate plus Poincaré–Miranda), so (G₀, ζ₀) ↦ (F_∞, C) is injective and open
(Theorem E). The throat is not touched: #167's and #183's No stands, and η_R is ≤ 200 for only 263 of 980 tabulated
pairs (maximum 1319640).

| question | answer | status |
|---|---|---|
| is every (F_∞ ≠ 0, C) realized by a solution on some [η₀, ∞) | yes, for η₀ ≥ η_R(F_∞, C); closed-form sufficient η_*(F_∞, C) (Proposition 7) for every real C and every F_∞ > 0 | **certified** (Fractions; conditional on the assumed facts of §10) |
| F_∞ < 0 | the same, by F → −F, (F_∞, C) → (−F_∞, −C) | **checked symbolically** (`symmetry`) |
| is (G₀, ζ₀) ↦ (F_∞, C) injective at fixed η₀ | yes, on all of Theorem A's class | **proved** (non-explicit analytic constants) |
| is it open, so an open set of pairs is realized | yes on the interior of the box; the realized set contains a neighborhood of every pair of Theorem D | **proved** (invariance of domain cited) |
| how large is η_R | 263 of 980 pairs have η_R ≤ 200, 479 have η_R ≤ 1000, maximum 1319640 at F_∞ = 0.001, C = −10⁸ (§6) | **certified** |
| does the germ continue to η = 0 | not decided here; #167 and #183 found no regular crossing at 1005 sampled pairs | not claimed |
| planted truth, same code | the plant (ln G)′ = 4σ, ζ′ = −2ζ − 4σ(g + 7): closed-form map reproduced to 4.6e-13, certificate sound and complete on 9 targets, the rate-1 plant rejected | planted |
| controls | 17 of 17 checks pass, exit 0; 18 of 18 mutations fire on their declared targets only | run of record |

## 1. The reduced system and the exact remainder of the huge root

Notation of #168 §1: ′ = d/dτ, τ = ln(η/η₀), σ = σ₀e^{−2τ}, G = F > 0 (F < 0: apply Theorem C below), g = G², y = η³F′/F, ζ
= y − 4, b = gσ, a² = σb, u = σ + b = σ(1 + g), ω = 2/y, κ = 1 − b + σ, μ = 1 + 3σ − b + 2σ² − 6bσ, c_P = 1 + 2σ, M = μ +
(b − σ)ω, P(w) = −2aκw³ − Mw² + 4ac_Pw + c_P² − ω². The huge root is w = −x, x = (1 − e)/(2a), ê = y²e, and on Theorem A's
class

    (ln G)′ = σy,    ζ′ = −2ζ + f,    f = −ζ²/2 + ê/2 − σy².                                                  (1)

**Lemma 3 (fixed-point form, E).** Put Q = ω² + 2c_P(1 − e) − c_P² and E := e + 2σ + (b − σ)ω. Then (a) 4a²P(−x) = (1 −
e)²(κ(1 − e) − M) − 4a²Q, so the huge root is the solution of (1 − e)²(κ(1 − e) − M) = 4a²Q; (b) κ − M = −(2σ + 2σ² − 6bσ) −
(b − σ)ω; (c) (1 − e)² − Q = (e + 2σ)² − ω²; (d) on the root,

    κE = 4a²(1 − Q/(1 − e)²) − (b − σ)²ω;                                                                 (2)

(e) the first order of e in (σ, b, e) is −2σ − (b − σ)ω, so E = O(2).

*Proof.* (a) is the substitution w = −x. (b) is κ − μ = −(2σ + 2σ² − 6bσ) of #168 Lemma 2 and M = μ + (b − σ)ω. (c)
expands. (d): from (a), κ(1 − e) − M = 4a²Q/(1 − e)², so κe = κ − M − 4a²Q/(1 − e)². Add κ(2σ + (b − σ)ω) to both sides,
insert (b), and use κ = 1 − b + σ: κ − M + 2σκ + κ(b − σ)ω = 4σb − (b − σ)²ω, with 4a² = 4σb. (e) is the order-1 part of
(a) with κ − M = O(1). All five are **checked symbolically** (`algebra`, A1–A6, sympy over the symbols σ, b, ω, e). ∎

**Lemma 4 (size of E).** For the huge root with u ≤ 1/500, y ∈ [7/2, 9/2] and |e| ≤ (77/25)u: |E| ≤ K_E u², K_E = 1. The supremum
of the right side of (3) on the box is 2000/3493 = 0.57257 (θ = 0, u = 1/500, ω = 4/7): *proved* by hand and enclosed independently (#484,
[`conical_review_constants.md`](conical_review_constants.md) §5–§8), so K_E = 1 holds with margin 1.75. `E_numeric`'s sample maximum is
0.5714; the limit u → 0 is 4/7.

*Proof.* |e| ≤ (77/25)u: #168 Lemma 2 gives |ê| ≤ u(αy² + βy), so |e| ≤ u(α + β/y) ≤ 3.0743u at y = 7/2. Put θ = σ/u ∈
[0, 1], e = εu, |ε| ≤ 77/25. By (2) and (c), with 4a² = 4σb = 4θ(1 − θ)u²,

    E/u² = [4θ(1 − θ)((u(ε + 2θ))² − ω²)/(1 − εu)² − (1 − 2θ)²ω] / (1 − u(1 − 2θ)),                  (3)

a rational function of (θ, u, ω, ε) with a positive denominator on the box (κ ≥ 0.998). Exact interval arithmetic over
Fractions on 32 pieces of θ, 4 of ω ∈ [4/9, 4/7], 4 of ε, with u ∈ [0, 1/500] gives |E|/u² ≤ 0.6140 ≤ K_E (`E_bound`,
**certified**). Independently, 1500 random points at 40 digits (Newton on P for the root, the fixed-point equation
solved separately) give the same bound with room (`E_numeric`, **numerical evidence**; it also checks (2) to 1e-20u²). ∎

**Lemma 5 (decomposition).** With y = 4 + ζ and E as above,

    f = −ζ²/2 − σy(2y + g − 1) + y²E/2,
    z′ = −4(g + 7) − ζ(15 + g) − ζz/2 − 2ζ² + y²E/(2σ),   z := ζ/σ.                                         (4)

*Proof.* ê/2 = y²e/2 = y²E/2 − σy² − (σ y(g − 1)) (use e = E − 2σ − (b − σ)ω, ω = 2/y, b − σ = σ(g − 1)), so f = −ζ²/2 +
y²E/2 − 2σy² − σy(g − 1). Next y(2y + g − 1) = 28 + 4g + 15ζ + gζ + 2ζ². Finally z′ = ζ′/σ + 2z = f/σ (σ′ = −2σ).
**Checked symbolically** (`algebra`, A7, A8). ∎

The shape of f follows without E: ∂Φ/∂e = −1 at (σ, e) = (0, 0) for Φ(e) = (1 − e)²(κ(1 − e) − M) − 4gσ²Q (the
fixed-point function), so e = e*(ζ, σ, g) is analytic, e*(ζ, 0, g) = 0, and f(ζ, 0, g) = −ζ²/2, f_ζ(0, 0, g) = 0, f_σ(0,
0, g) = −4(g + 7), f_g(ζ, 0, g) = 0 (`f_shape`, **checked symbolically**). This is the Jordan coupling of #168 §1: (4)
says that z grows linearly, z′ → φ₁ = −4(g_∞ + 7).

## 2. The asymptotic phase

By #168 Theorem B and M10, the series of the solution has ζ̃ = σ(c + φ₁t) + O(σ²(1 + t)²), t = ln η, φ₁ = −4(g_∞ + 7),
and C = F_∞(F_∞² + 15 − c)/4 (M10: c = F_∞² + 15 − 4C/F_∞; checked symbolically there, and re-run here as `deps`). So

    c = lim_{t→∞} (z − φ₁t),    C = F_∞(F_∞² + 15 − c)/4.                                                  (5)

**Proposition 6 (the phase integral).** For data (G₀, ζ₀) at η₀ in Theorem A's class,

    c = η₀²ζ₀ + 4(g_∞ + 7) ln η₀ + I,    I = ∫₀^∞ ρ dτ,    ρ = −4(g − g_∞) − ζ(15 + g) − ζz/2 − 2ζ² + y²E/(2σ),    (6)

and |I| ≤ R(η₀, G_b, a) := R_i + … + R_v for G₀ ≤ G_b, |ζ₀| ≤ a, σ₀(1 + G_b²) ≤ 1/1000, with a = |ζ₀|_max, b̄ = 50ū, ū =
e^{9σ₀/2}σ₀(1 + G_b²), g_hi = (G_be^{9σ₀/4})²:

    R_i   = 9 g_hi σ₀,                                      R_ii = 1.14(15 + g_hi)(a/2 + b̄/4),
    R_iii = (1.14²/2)η₀²(a²/2 + ab̄/2 + b̄²/4),              R_iv = 2·1.14²(a²/4 + ab̄/8 + b̄²/32),
    R_v   = (81/16)K_E σ₀(1 + g_hi)².

*Proof.* z′ = φ₁ + ρ by (4), z(0) = η₀²ζ₀, and t = ln η₀ + τ: z − φ₁t = η₀²ζ₀ − φ₁ ln η₀ + ∫₀^τ ρ; ρ is integrable by
the bounds below, which gives (6) with (5). Bounds, all from Theorem A (a)–(e) of #168 (ζ: |ζ| ≤ 1.14(a + b̄τ)e^{−2τ}, y
∈ [7/2, 9/2], G increasing to G_∞ ≤ G₀e^{9σ₀/4}, |ln(G/G_∞)| ≤ (9/4)σ) and Lemma 4: (i) 0 ≤ g_∞ − g = g_∞(1 − e^{−2λ}) ≤
2λg_∞ ≤ (9/2)σg_hi with λ = ln(G_∞/G); ∫4·(9/2)σg_hi dτ = 9g_hiσ₀ since ∫₀^∞e^{−2τ} = 1/2. (ii) |ζ|(15 + g) ≤ 1.14(15 +
g_hi)(a + b̄τ)e^{−2τ}; ∫e^{−2τ} = 1/2, ∫τe^{−2τ} = 1/4. (iii) |ζz|/2 = ζ²/(2σ) ≤ (1.14²/2)η₀²e^{2τ}(a + b̄τ)²e^{−4τ};
∫e^{−2τ} = 1/2, ∫τe^{−2τ} = 1/4, ∫τ²e^{−2τ} = 1/4. (iv) 2ζ² ≤ 2·1.14²(a + b̄τ)²e^{−4τ}; ∫e^{−4τ} = 1/4, ∫τe^{−4τ} =
1/16, ∫τ²e^{−4τ} = 1/32. (v) y²/2 ≤ 81/8, |E|/σ ≤ K_Eu²/σ = K_Eσ(1 + g)² ≤ K_Eσ(1 + g_hi)², ∫σ = σ₀/2. ∎

The constants are exact rationals in the code (`R_real`, with a rigorous upper bound of the exponential, `exp_upper` of
#168). The planted and the real R are checked against the true I in `remainder` (**numerical evidence**: eight data,
|I|/R ≤ 0.761).

## 3. Theorem D: every pair is realized

**Theorem D.** Let F_∞ = f > 0 and C ∈ ℝ, c* := f² + 15 − 4C/f, and η₀ an integer with the exact-rational conditions of
`certificate(f, C, η₀)` (below). Then there are G₀ > 0 and |ζ₀| ≤ 1/4 such that the solution of N = 0 with F(η₀) = G₀,
η₀³F′(η₀)/G₀ = 4 + ζ₀ on the huge root exists on [η₀, ∞), tends to F_∞ = f, and has the coefficient C in its series
(#168 Theorem B). For f < 0 apply the symmetry of Theorem C.

**Theorem C (symmetry).** N(−F, −F′, −F″; η) = N(F, F′, F″; η) (#168 §1(d), re-checked as `symmetry` against #167's
printed a₃…a₀). So F is a solution iff −F is; both have the same y, ζ and ω, hence the same phase c. The series of −F
has the limit −F_∞, and its η⁻⁴ coefficient is −(C + F_∞(F_∞² + 7) ln η), so its constant is −C (the series of Theorem B
is unique given the limit and C). The link c = F_∞² + 15 − 4C/F_∞ is invariant under (F_∞, C) ↦ (−F_∞, −C), as it must
be.

*The conditions.* σ₀ = η₀⁻², G_a = f(1 − 5σ₀/2), G_b = f(1 − 3σ₀/2), t_lo ≤ ln η₀ ≤ t_hi exact rational bounds
(`ln_bounds`: the atanh series of ln 2 and ln(n/2^k), integer arithmetic with an outward tail bound), e_lo = 1 + (7/4)σ₀
≤ e^{7σ₀/4}, e_hi ≥ e^{9σ₀/4} (`exp_upper`), g_lo = (G_ae_lo)², g_hi = (G_be_hi)², R = R(η₀, G_b, 1/4):

  1. box: σ₀(1 + G_b²) ≤ 1/1000;
  2. G_ae_hi < f;
  3. G_be_lo > f;
  4. η₀²/4 + 4(g_lo + 7)t_lo − R > c*;
  5. −η₀²/4 + 4(g_hi + 7)t_hi + R < c*.

*Proof.* Let B = [G_a, G_b] × [−1/4, 1/4] ∋ (G₀, ζ₀). By (1), Theorem A applies to every point of B: |ζ₀| ≤ 1/4, u₀ =
σ₀(1 + G₀²) ≤ σ₀(1 + G_b²) ≤ 1/1000, and |ê₀| ≤ 58u₀ ≤ 1 by Lemma 2 (the data are on the huge root: F″(η₀) is the root's
value). So every point of B gives a solution on [η₀, ∞) with a limit G_∞ and a phase c (5), and Φ(G₀, ζ₀) := (G_∞, c) is
defined on B.

*Φ is continuous.* On [0, T] the solution depends continuously on (G₀, ζ₀) (analytic ODE (1) on the compact set of
Theorem A, in which the huge root is analytic: #168 Step 4). The tails are uniform: |ln(G_∞/G(T))| ≤ (9/4)σ(T), and the
tail of I after T is bounded by the integrals (i)–(v) of Proposition 6 restricted to [T, ∞), which are ≤ K(1 +
T)²σ₀e^{−2T}η₀² uniformly on B. So Φ is a uniform limit of continuous maps (the phase of the truncated solution, with
the finite-T terms of (6)), hence continuous.

*Signs on the faces.* On G₀ = G_a: G_∞ ≤ G_ae^{9σ₀/4} ≤ G_ae_hi < f (condition 2, Theorem A (e)): G_∞ − f < 0. On G₀ =
G_b: G_∞ ≥ G_be^{7σ₀/4} ≥ G_be_lo > f (3): G_∞ − f > 0. On ζ₀ = +1/4, by (6) and Proposition 6: c ≥ η₀²/4 + 4(g_∞ + 7)ln
η₀ − R ≥ η₀²/4 + 4(g_lo + 7)t_lo − R > c* (4) (g_∞ ≥ (G₀e^{7σ₀/4})² ≥ g_lo; ln η₀ ≥ t_lo > 0). On ζ₀ = −1/4: c ≤ −η₀²/4
+ 4(g_hi + 7)t_hi + R < c* (5). Here R is monotone in G_b, a and g_hi, so the bound of the box applies on every face.

*Poincaré–Miranda* (Miranda 1940, "Un'osservazione su un teorema di Brouwer", Boll. Un. Mat. Ital. (2) 3, 5–7; checked against the Jahrbuch record JFM 66.0217.01, journal page not seen, see [literature.md](../literature.md)): a continuous (Φ₁, Φ₂): [α₁, β₁] × [α₂,
β₂] → ℝ² with Φ₁(α₁, ·) ≤ 0 ≤ Φ₁(β₁, ·) and Φ₂(·, α₂) ≤ 0 ≤ Φ₂(·, β₂) has a zero. Apply it to (G_∞ − f, c − c*) as a
function of (G₀, ζ₀): the signs are those just shown (G₀: −, +; ζ₀: −, + because c − c* < 0 on ζ₀ = −1/4 and > 0 on ζ₀ =
+1/4). So there is a point of B with G_∞ = f and c = c*; by (5), C = f(f² + 15 − c*)/4 is the coefficient of that
solution's series. ∎

The five conditions are **certified** in exact rational arithmetic (`certificate`: Fractions, no floating point). The proof's
assumed facts are in §10.

**What it does and does not say.** For the pair (f, C) the solution exists on [η₀, ∞) for every η₀ ≥ η_R(f, C), η_R the
first integer for which the conditions hold. It is the same germ at infinity for every such η₀ (Theorem E). Where this
germ stops being regular below η_R (the throat) is not decided here; it is #167's and #183's question (§7).

## 4. A closed form for η₀

**Proposition 7.** Let f > 0, C ∈ ℝ, c* = f² + 15 − 4C/f, K₁(f) = 23/10 + (4/25)f², B(f) = (3/2)(f² + 7), w = 91/400 (= 1/4 −
9/400), and η₀ an integer with

    η₀² ≥ 2000(1 + f²),   wη₀² > c* + K₁,   wη₀² − Bη₀ − (K₁ − c*) > 0.                                      (7)

Then the conditions 1–5 of Theorem D hold. So (7) holds at η_*(f, C) := ⌈max(√(2000(1 + f²)), √(max(0, c* + K₁)/w), [B +
√(B² + 4w max(0, K₁ − c*))]/(2w))⌉ + 1, and for every larger integer, for every real C and every f > 0: **every pair is
realized**, with η₀ explicit.

*Proof (by hand).* σ₀(1 + f²) ≤ 1/2000, so σ₀ ≤ 1/2000 and σ₀(1 + G_b²) ≤ 1/2000 ≤ 1/1000: condition 1. Condition 2
holds for every σ₀ (G_a e^{9σ₀/4} = f(1 − 5σ₀/2)e^{9σ₀/4} < f). Condition 3: (1 − 3σ₀/2)(1 + 7σ₀/4) = 1 + σ₀/4 − 21σ₀²/8
> 1 iff σ₀ < 2/21. For R (a = 1/4, G_b ≤ f): ū ≤ e^{9/4000}/2000 ≤ 5.012·10⁻⁴, so b̄ ≤ 0.02506; g_hi ≤ f²e^{9σ₀/2} ≤
1.0023f². Then R_i ≤ 9·1.0023f²σ₀ ≤ 0.0046; R_ii ≤ 1.14(15 + 1.0023f²)(0.125 + 0.006265) ≤ 2.2446 + 0.15f²; R_iii ≤
(1.14²/2)(0.03125 + 0.0031325 + 0.000157)η₀² ≤ 0.02245η₀²; R_iv ≤ 2·1.14²(0.015625 + 0.00078325 + 0.0000196) ≤ 0.0427;
R_v ≤ (81/16)(1.0023)²σ₀(1 + f²)² ≤ 0.00255(1 + f²). Sum: R ≤ 0.02245η₀² + 2.2944 + 0.1525f² ≤ 0.0225η₀² + K₁(f).
Condition 4: the term 4(g_lo + 7)t_lo ≥ 0, so the left side is ≥ (1/4 − 0.0225)η₀² − K₁ = wη₀² − K₁ > c* by (7).
Condition 5: 4(g_hi + 7) ≤ 4.01(f² + 7) and ln η₀ ≤ η₀/e (so t_hi ≤ η₀/e + 2⁻¹⁰⁰), giving 4(g_hi + 7)t_hi ≤ 1.4752(f² +
7)η₀ + … ≤ Bη₀; then −η₀²/4 + Bη₀ + R ≤ −wη₀² + Bη₀ + K₁ < c* is the third inequality of (7). ∎

`suff` checks that R ≤ 0.0225η₀² + K₁(f) at ten values of f (10⁻³ … 10³) and four values of η₀ ≥ √(2000(1 + f²)) with
the exact `R_real`, and that the conditions 1–5 hold at η_*, 2η_* and 10η_* for 980 grid pairs and 300 random pairs
(**certified**, exact rationals). The closed form is generous (η_*/η_R up to 26.73 on the grid: the step ln η₀ ≤ η₀/e
costs the most); the table of §6 uses η_R.

## 5. Theorem E: injective and open

**Theorem E.** Let two solutions of (1) on the huge root, both in Theorem A's class (on possibly different intervals
[η₀, ∞) and [η₀′, ∞)), have the same F_∞ and the same phase c. Then they agree on [max(η₀, η₀′), ∞). In particular, at
fixed η₀ the map Φ(G₀, ζ₀) = (G_∞, c) is injective on Theorem A's class, (F_∞, C) is a complete invariant of the germ at
infinity within the class, and Φ is open on the interior of B (so the set of realized pairs contains an open
neighborhood of every pair that Theorem D realizes).

*Proof.* Work in the absolute variable t = ln η, σ = e^{−2t}. Let λ = ln G₁ − ln G₂ and ξ = z₁ − z₂, z = ζ/σ. Then λ′ =
σ(ζ₁ − ζ₂) = σ²ξ (the prime is d/dt up to the factor 1 of dt = dτ), and z′ = Z(σ, z, g) := f(σz, σ, g)/σ, which is
analytic in (σ, z, g) near σ = 0 (Lemma 5: f(ζ, σ, g) + ζ²/2 = σh(ζ, σ, g), h analytic, f(ζ, 0, g) = −ζ²/2). Write the
partial derivatives through f: Z_z = f_ζ(σz, σ, g), Z_g = f_g(σz, σ, g)/σ. By `f_shape`, f_ζ(0, 0, g) = 0 and f_g(ζ, 0,
g) = 0 for all ζ. Hence, on the box |ζ| ≤ 1/2, u = σ(1 + g) ≤ 1/500 (Theorem A (a), (d); #418) there are constants k_ζ(g_hi), k_g with
|f_ζ(ζ, σ, g)| ≤ k_ζ(|ζ| + σ) and |f_g(ζ, σ, g)| ≤ k_gσ for g ≤ g_hi, and k₁ with

    |Z_z| ≤ kσ(1 + |z|),    |Z_g| ≤ k,    and |z| ≤ k₁(1 + t) along both solutions (Theorem A (c): |z| ≤ 1.14η₀²(|ζ₀| + 50ūτ) with τ = t − ln η₀),
    |ξ′| ≤ k′σ(1 + t)|ξ| + k″|λ|    (mean value theorem; |g₁ − g₂| ≤ 2g_hi|λ|, since G_i ≤ F_∞ along both solutions; #418).                    (8)

Now the common limits give λ → 0 and ξ → 0 as t → ∞ (c₁ = c₂ and g_∞ equal, so z_i − φ₁t → c with the same φ₁). Hence
λ(t) = −∫_t^∞ σ²ξ and |λ(t)| ≤ (σ(t)²/4)Ξ(t), Ξ(t) := sup_{s ≥ t}|ξ(s)|. From (8), ξ(t) = −∫_t^∞ ξ′:

    Ξ(t) ≤ Ξ(t)·[k′∫_t^∞ σ(s)(1 + s)ds + k″σ(t)²/16] =: Ξ(t)ε(t),    ε(t) → 0 (t → ∞).

Pick t₁ with ε(t₁) < 1: then Ξ(t₁) = 0, so (λ, ξ) ≡ 0 on [t₁, ∞). The two solutions have then the same (G, ζ) at t₁ and,
by Lemma 3, the same F″ on the huge root, so the same state (F, F′, F″). The ODE N = 0 is, on the huge root, a smooth
explicit ODE for (G, ζ) by (1) (the root is analytic in the data: #168 Step 4), so uniqueness for ODEs gives the
agreement on the common interval as far down as both stay in the class. For Φ at fixed η₀ this is the whole of [η₀, ∞):
the two solutions agree at η₀, so (G₀, ζ₀) are equal.

Openness: B is compact, Φ: B → ℝ² is continuous (Theorem D) and injective, hence a homeomorphism onto its image; by
Brouwer's invariance of domain (Brouwer 1912, "Beweis der Invarianz des n-dimensionalen Gebiets", Math. Ann. 71, 305–313; first and last
page read in the scan, see [literature.md](../literature.md)) Φ maps the interior of B onto an open set. The zero of Poincaré–Miranda has strict signs on the faces,
so it is an interior point. ∎

The constants are explicit (#418, [`conical_params_constants.md`](conical_params_constants.md)). On the box: k_ζ(g_hi) ≤ 16 + 1.01 g_hi,
k_g ≤ 4.74 (*certified*, fixed-point interval arithmetic); k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū), ū = e^{9σ₀/2}σ₀(1 + g_hi) (the best constant of the form k₁(1 + t) from Theorem A (c)),
k′ = k_ζ(1 + k₁), k″ = 2g_hi k_g with g_hi = F_∞² (*proved* by hand from Theorem A (a), (c), (e) and the certified k_ζ, k_g; re-derived
independently, #488, [`conical_review_constants.md`](conical_review_constants.md) §1). The η₁ are the thresholds for two solutions that
both start at η_R with Theorem D's data. Then ε(t) ≤ 1/2 for t ≥ ln η₁, with η₁ = 79, 137, 114, 323, 3596, 474767, 9526,
2936833 for the eight cases of #418 (2.2 to 117 times η_R); ODE uniqueness extends the agreement down to η₀.

**Numerical evidence for the openness (`jacobian`).** The Jacobian determinant of Φ at η₀ = 100 on a 5 × 5 grid of (G₀,
ζ₀) ∈ [G_a, G_b] × [−0.24, 0.24] at F_∞ = 1, by central differences of the integrator at relative step 1e-6, divided by
η₀², is in [0.8902, 1.1320] (the expected value is ∂c/∂ζ₀ · ∂G_∞/∂G₀/η₀² ≈ 1). It does not vanish: this is the local
statement behind injectivity.

## 6. The η_R table

`eta_R(F_inf, C)` is an integer η₀ at which the five conditions of Theorem D hold in exact rationals, and the first one except at
the 27 pairs (F_∞ = 1.5: 57 against the table's 58; F_∞ = 3: 100 against 101) where the box condition holds one integer below the
search's start `isqrt(1000(1 + f²)) + 1` (#416; checked with this script's `certificate`) (F_∞ > 0;
F_∞ < 0 is (−F_∞, −C)). The full table (980 pairs, with the recheck at 1.5 η_R and 2 η_R) is `eta_table.csv` in the raw
folder; the printout below is columns of it.

```
  eta_R(F_inf, C), first integer eta_0 at which the certificate holds (F_inf > 0; F_inf < 0 is (-F_inf, -C)):
     F_inf C=-100000000  C=-100000    C=-3000     C=-100        C=0      C=100     C=3000   C=100000 C=100000000
     0.001    1319640      41731       7228       1320         32       1320       7229      41731    1319640
     0.002     933127      29509       5111        933         32        934       5112      29509     933127
     0.005     590161      18663       3233        590         32        591       3233      18663     590161
      0.01     417307      13197       2286        417         32        419       2286      13197     417307
      0.02     295081       9332       1616        295         32        297       1617       9332     295081
      0.03     240933       7619       1320        240         32        243       1320       7620     240933
      0.05     186626       5902       1022        186         32        189       1023       5902     186626
      0.07     157728       4988        864        157         32        160        865       4988     157728
       0.1     131964       4173        723        131         32        135        724       4174     131964
      0.15     107749       3408        590        106         32        111        591       3408     107749
       0.2      93313       2951        511         91         33         97        512       2951      93313
      0.25      83462       2640        457         81         33         87        458       2640      83462
       0.5      59017       1867        323         56         36         64        325       1867      59017
      0.75      48187       1524        263         44         40         54        266       1525      48187
         1      41731       1320        228         45         45         48        231       1321      41731
       1.5      34073       1078        185         58         58         58        189       1079      34073
         2      29509        933        160         71         71         71        165        934      29509
         3      24094        761        128        101        101        101        138        764      24094
         4      20866        659        131        131        131        131        131        662      20866
         5      18663        588        162        162        162        162        162        594      18663
         6      17037        536        193        193        193        193        193        544      17037
         8      14754        461        255        255        255        255        255        476      14755
        12      12046        381        381        381        381        381        381        404      12048
        16      10431        507        507        507        507        507        507        507      10435
        24       8514        760        760        760        760        760        760        760       8525
        32       7368       1013       1013       1013       1013       1013       1013       1013       7389
        64       5167       2025       2025       2025       2025       2025       2025       2025       5281
       128       4048       4048       4048       4048       4048       4048       4048       4048       4048
```

Reading the table (numbers from `table_stats.py` on `eta_table.csv`, raw folder `logs/table_stats.txt`). Two regimes.
(a) The box condition σ₀(1 + F_∞²) ≤ 1/1000 gives η₀ ≥ ⌈√(1000(1 + F_∞²))⌉, and η_R equals it at C = 0 for 27 of the 28
values of F_∞ (F_∞ = 3: 101 against 100, because the search starts at `isqrt(1000(1 + f²)) + 1`; the first integer is 100, and at
F_∞ = 1.5 it is 57 where the table has 58, #416); it is the floor of the whole table (32 at F_∞ = 0.001). (b) Where |C| is
large, c* = F_∞² + 15 − 4C/F_∞ is large and the c-faces need η₀²/4 ≳ |c*|, so η_R ≈ 4√(|C|/F_∞): over the 300 pairs with
F_∞ ≤ 1 and |C| ≥ 3000 the ratio of η_R to 4√(|C|/F_∞) is in [1.040, 1.054]. This is why η_R is largest at small F_∞ and
large |C|.

Of the 980 pairs, 263 have η_R ≤ 200 and 479 have η_R ≤ 1000. For the F_∞ values of #167's grid (0.25 … 4) and |C| ≤
3000, η_R ≤ 200 for 126 of 136 pairs: the ten above 200 are F_∞ ∈ {0.25, 0.5, 0.75, 1} at C = ±3000 and F_∞ = 0.25 at C
= ±1000; the maximum is 458 (F_∞ = 0.25, C = 3000).

Figure: `I180-rpi5/eta_R_vs_C.svg` in the raw repository (script `graph_eta_table.py`, numbers in `logs/graph_eta_table.txt`)
draws η_R against |C| for F_∞ ∈ {0.001, 0.25, 1, 8, 128} and both signs of C, with η = 200 marked. C = 0 is not drawn.

## 7. Germs only: what this does not say about the throat

Theorem D realizes (F_∞, C) as a **germ at infinity**: a solution on [η_R, ∞) in Theorem A's class. It says nothing about the
continuation of that solution inward to η = 0.

#167 integrated inward from the series at η = 200 or beyond for 187 pairs, and #183 for 818 off-grid points with |F_∞| ∈
[0.001, 128]. None crossed regularly (`THROUGH` 0 of 1005), and the answer **No** of
[`conical_global.md`](conical_global.md) concerns that continuation. It is unchanged. What this note changes is the
premise behind the scans: every pair they sampled is realized (for η₀ ≥ η_R), so the family in #168 is not empty and not
thin. The obstruction is the continuation, not the existence of the germ.

Caveat on the scans' start. For 717 of the 980 pairs of the table of §6 the certificate needs η₀ > 200, up to 1319640
(F_∞ = 0.001, C = −10⁸). The scans started at the smallest rung of 200·4^k where the series satisfies N = 0 to 1e-20, not always at 200. For
1636 of the 1638 scanned pairs with η_R > 200 that rung is at or beyond η_R, so the start lies in the certified region
and agrees with #180's state within the series' truncation estimate (#417, [`conical_params_starts.md`](conical_params_starts.md),
**numerical evidence**). For the remaining 2 it is 200 < η_R = 255 and agrees too. Below η_R nothing is certified: the
certified state continued inward from η_R stops in #180's reduced variables for 452 of those pairs (η* from 205.3 to 20000; F
itself was not examined), and the series is not a solution of N = 0 at 200 for any of the 1131 that reach it.

## 8. Proposed text for the other notes (not applied)

For [`conical_attraction.md`](conical_attraction.md), replace "Not claimed: that every pair (F_∞, C) is realized by an actual
solution; …" (line 30) with:

> **Realized (#180, [`conical_params.md`](conical_params.md)):** every pair (F_∞ ≠ 0, C ∈ ℝ) is the limit data of a
> solution of N = 0 on [η₀, ∞) for every integer η₀ ≥ η_R(F_∞, C) (Theorem D there: **certified** in exact rational
> arithmetic; conditional on Theorem A, Lemma 2 and Theorem B above, on Poincaré–Miranda, and on N = 8ρ⁶D). The solution
> is unique in Theorem A's class (Theorem E there: **proved**, with non-explicit analytic constants), and (F_∞, C) is a
> complete invariant of the germ at infinity. η_R is ≤ 200 for 263 of the 980 tabulated pairs; for small |F_∞| and large
> |C| it is larger (maximum 1319640 (F_∞ = 0.001, C = −10⁸)). Not claimed: anything about solutions without a limit, or
> defined only on a bounded interval; the global question on all of η ∈ ℝ (#167: No on the pairs scanned, germs only);
> closure on the family (#172). The facts N = 8ρ⁶D and D's entries are those of #65, #80 and #159 (assumed, §10).

and in §9's table add the row "every pair realized | η₀ ≥ η_R(F_∞, C), exact rationals | **certified**", and change the
follow-up line to "#135 row 33 (L1–L9, and J1–J6 of conical_params.md)".

For [`conical_global.md`](conical_global.md), at the end of "Not covered" add:

> The pairs of the scan are all realized as germs at infinity (#180: every (F_∞ ≠ 0, C) is, for η₀ ≥ η_R(F_∞, C), and
> the germ is unique). The answer No is about the continuation of those germs to η = 0. For the pairs whose η_R exceeds
> 200 the scan's start at η = 200 is outside what #180 certifies.

## 9. Lemmas for Lean (#135)

Proved here, stated for formalization (names J1–J6 are local to this note; the row numbers in #135 are the coordinator's):

| name | statement | kind | what it needs |
|---|---|---|---|
| J1 | Lemma 3 (a)–(e): the identities for the huge root, E = O(2) | polynomial identities in (σ, b, ω, e) | `ring`, `field_simp` |
| J2 | Lemma 5: f and z′ decompose as in (4) | polynomial identity | `ring` |
| J3 | Lemma 4: \|E\| ≤ u² on the box (3), u ≤ 1/500 | bound for a rational function on a box | interval cover, `nlinarith` per cell or `norm_num` on 512 rational cells |
| J4 | Proposition 6: \|I\| ≤ R(η₀, G_b, a) given Theorem A (a)–(e) | calculus, five integrals of x^k e^{−2x}, e^{−4x} | `integral_exp_mul`, `integral_pow_mul_exp_neg` |
| J5 | Theorem D's five conditions imply a zero of (G_∞ − f, c − c*) in the box | with Poincaré–Miranda as a hypothesis (the n = 2 case; check Mathlib) | J4, continuity (hypothesis) |
| J6 | Theorem E: Ξ ≤ εΞ with ε → 0 ⇒ Ξ = 0 for large t | Grönwall-type, with the constants as hypotheses | `norm_num`, integral estimates |

The hypotheses of J5 that stay assumed: Theorem A and Lemma 2 of #168, the continuity of Φ (§3), and Poincaré–Miranda.

## 10. What the code proves, and what is assumed

**What `conical_params.py` proves** (exit code 0 means every check below holds; each is run with `--mutate` and must fail):

| check | what it establishes | status |
|---|---|---|
| `algebra` | Lemma 3 (a)–(e) and Lemma 5 as identities in sympy | **checked symbolically** |
| `symmetry` | #167's printed a₃…a₀ (parsed from `conical_global.py`'s text) equal #168's θ-form: the equation N is the same | **checked symbolically** |
| `f_shape` | f(ζ, 0, g) = −ζ²/2, f_ζ(0, 0, g) = 0, f_σ(0, 0, g) = −4(g + 7), f_g(ζ, 0, g) = 0, Φ_e = −1 | **checked symbolically** |
| `E_bound` | \|E\| ≤ K_E u², K_E = 1, on 512 interval cells of (θ, ω, ε), u ≤ 1/500 | **certified** (exact rational intervals), independently reviewed (#484) |
| `certificate`, `eta_table`, `suff` | the five conditions of Theorem D hold at the stated η₀; R ≤ 0.0225η₀² + K₁(f); η_* works | **certified** (Fractions only) |
| `E_numeric`, `remainder`, `realize`, `jacobian`, `direct_n`, `link_m11`, `deps` | the same facts against 40-digit points, the true I, Newton on the integrator, the Jacobian, an independent integration of N = 0, and M11 | **numerical evidence** |
| `planted_map`, `planted_cert`, `planted_neg` | the whole argument (R, faces, Newton preimage) on the model (ln G)′ = 4σ, ζ′ = −2ζ − 4σ(g + 7) with a closed-form map; and the rate-1 plant is rejected | planted truth |
| `conical_params_constants.py` (#418) | enclosures of k_ζ, k_g on the box; ε(η₁) ≤ 1/2 for the eight cases | **certified** (fixed-point interval arithmetic) given the declared constants; `class_numeric`, `class_fz` **numerical evidence** |

**What the proof assumes (not checked by the code):**

1. Theorem A, Lemma 2 and Theorem B of #168 (certified there, assumed here): the huge root exists and is analytic on the class,
   the inequalities (a)–(e) of Theorem A, and the series with the link M10, c = F_∞² + 15 − 4C/F_∞.
2. N = 8ρ⁶D and the entries of D (#65, #80, #159). `symmetry` shows the a-form of #167 equals the θ-form but does not re-derive N.
3. Poincaré–Miranda (Miranda 1940, Boll. Un. Mat. Ital. (2) 3, 5–7) and Brouwer's invariance of domain (Math. Ann. 71,
   305–313); the citations are checked in [literature.md](../literature.md). Both theorems are classical; neither is formalized here.
4. The continuity of Φ on B: argued in §3 (uniform tails), not computed.
5. In Theorem E, the derivation of k₁, k′, k″ from Theorem A (c) and the proof up to (8) (hand; independently re-derived, #488); k_ζ and k_g are enclosed by
   `conical_params_constants.py` (#418).
6. The hand estimates (i)–(v) of Proposition 6. The code evaluates R and tests |I| ≤ R on eight data (max ratio 0.761); it does not
   prove the estimate. The proof is the five integrals written in §2, and it needs the independent review of §10's opening line. Reviewed by #416: the five integrals re-derived by hand,
   K_E = 1 re-derived by hand with a margin of 1.7; the table is blind to R_i, R_iv, R_v (breaking any of them moves 0 of 980 pairs).
7. For F_∞ < 0: Theorem C. The evenness of N is checked (`symmetry`); the transfer of C ↦ −C uses the uniqueness of the series (item 1).

**Shared machinery** (the checks are not independent of these): P's coefficients and `Iv` (`ca.cubic_params`, #168),
`exp_upper`, `ca.solve_series`, `ca.N_TH`, `ca.rk4`, `ca.G`, `ca.p`, `ca.q`, `ca.nu`. `direct_n` integrates N = 0 with
its own RK4 and its own Newton on the printed a-form, so it shares N (through `symmetry`) but not the reduced system
(1), the fixed-point e or the link (5). `phase` extraction is shared by the planted and real integrators, so a slip in
it fires many checks (see `phi1-6` in §11). `conical_params_constants.py` (#418) shares only P's coefficients, formula (1) and
the η_R table with `conical_params.py` (as printed text); its interval arithmetic and Newton are its own.

**Error bars.** η_R is an integer at which an exact-rational certificate holds (the first, except at 27 pairs, §6): a rigorous sufficient value, not a
threshold. The truth can be smaller. R is an upper bound for I, not an estimate. Any "ratio" printed (|I|/R) is a measured
ratio of the true I to that bound, not an error.

## 11. Planted truth, checks and controls

**Planted first, through the same code.** The plant is the real system with f replaced by its leading part: (ln G)′ =
4σ, ζ′ = −2ζ − 4σ(g + 7) (y = 4 exactly). It is Jordan-shaped as #168's P1 is, with the same coupling z′ = φ₁ = −4(g_∞ +
7), and it has a closed form: G = G_∞e^{−2σ}, G_∞ = G₀e^{2σ₀}, c = η₀²ζ₀ + 4(g_∞ + 7) ln η₀ + 2g_∞·Ein(4σ₀), Ein(x) = γ
+ ln x + E₁(x). Its remainder is R_plant = 8g_hiσ₀. The controls written down before the run, and what they gave:

| id | what it must do | result |
|---|---|---|
| P1 `planted_map` | the integrator `phi` reproduces the closed form at 4 data | max \|Δc\| 4.55e-13 (≤ 1e-7), max \|ΔG/G\| 5.55e-15 (≤ 1e-11) |
| P2 `planted_cert` | the same `certificate` function: targets from the closed form, a certified target has a Newton preimage in the box, a target outside is refused | 6 of 6 inside certified and found, 3 of 3 outside refused |
| P3 `planted_neg` | the limit test rejects a plant whose c diverges (z′ = z − 4(g + 7)) and accepts the rate-2 plant | rejected (c 8.29e7 against c(T − 3) 4.13e6), accepted (526.847263 both) |

**Checks** (17 in the run of record, all passed; the full text is in `conical_params_output.txt`):

| check | result |
|---|---|
| `planted_map`, `planted_cert`, `planted_neg` | as above |
| `algebra` | A1–A8 True |
| `symmetry` | a₃…a₀ of #167's text equal the θ-form of #168; N even under F → −F |
| `E_bound` | sup \|E\|/u² ≤ 0.6140 (K_E = 1) on 512 exact interval cells |
| `E_numeric` | 1500 points at 40 digits: sup \|E\|/u² = 0.5714, sup \|e\|/u = 1.5552 (bound 3.08); the fixed-point and P roots agree to 2.4e-32 u |
| `f_shape` | f(ζ, 0, g) = −ζ²/2, f_ζ(0, 0, g) = 0, f_σ(0, 0, g) = −4(g + 7), f_g(ζ, 0, g) = 0 |
| `remainder` | \|I\| ≤ R at 8 data, max \|I\|/R = 0.761 |
| `link_m11` | F_∞ = 1.0010119468011742 (M11's, diff 0), C = −123.013983339 (M11's, diff 1.7e-10) from G₀ = 1, ζ₀ = 1/5, η₀ = 45 |
| `certificate` | M11's pair certified at η₀ = 45, η₀ = 44 refused (box), (F_∞ = 1, C = −10⁶) refused at 45 |
| `eta_table` | 980 of 980 pairs certified, and again at 1.5 η_R and 2 η_R |
| `suff` | R ≤ 0.0225η₀² + K₁(f); η_* certifies at 1, 2, 10 η_* for 980 grid and 300 random pairs; η_*/η_R in [1.00, 26.73] |
| `realize` | Newton on the integrator at 5 targets (at η_R of the table): preimage found in the box, a second start gives the same, 12 of 12 face signs, for each |
| `direct_n` | N = 0 integrated directly (RK4, h = 1e-3 in ln η): F(200) agrees with the series to 2.7e-15 and 4.1e-15 at two data |
| `jacobian` | det/η₀² in [0.8902, 1.1320] on a 5 × 5 grid |
| `deps` | #168's `conical_attraction.py --only=n_identity,shape,ehat,theorem_a,reduction,expansion_link`: 6 of 6 |

**Controls.** Each `--mutate=NAME` was run in a development run first and its effect read; the targets were then
declared in the script (`MUTATIONS`). The run of record runs each as a subprocess and requires that exactly the declared
checks fail. A mutation of shared code (the certificate, the integrator's phase) has several targets.

| mutation | what it changes | checks that failed (= declared targets) | verdict |
|---|---|---|---|
| `E-sign` | E typed with -(b - sigma) omega | algebra, E_numeric | fired on target only |
| `KE-half` | K_E = 1/2 in place of 1 | E_bound, E_numeric | fired on target only |
| `phi1-6` | phi_1 = -4 (g + 6) in the extraction of c | planted_map, planted_cert, planted_neg, remainder, link_m11, direct_n | fired on target only |
| `link-15` | C = F (F^2 + 14 - c)/4 | link_m11, direct_n | fired on target only |
| `R-drop3` | R without the zeta z/2 term | remainder | fired on target only |
| `faces-swap` | the two c-face inequalities exchanged | planted_cert, certificate, eta_table, suff, realize | fired on target only |
| `Gb-low` | G_b = F_inf (1 - 2 sigma_0) in place of (1 - 3 sigma_0/2) | planted_cert, certificate, eta_table, suff, realize | fired on target only |
| `box-shift` | the box of realize shifted by 1/(1 + 2 sigma_0) | realize | fired on target only |
| `c-nozeta` | the face values without the eta_0^2/4 term | planted_cert, certificate, eta_table, suff, realize | fired on target only |
| `f-zeta` | f typed with an extra zeta/10 | f_shape | fired on target only |
| `int-zeta` | the integrator's f with an extra zeta/10 | remainder, link_m11, direct_n, jacobian | fired on target only |
| `phi-noz` | the integrator starts at z_0 = 0 whatever zeta_0 | planted_map, planted_cert, remainder, link_m11, realize, direct_n, jacobian | fired on target only |
| `plant-E1` | the planted closed form with E1(2 sigma_0) in place of E1(4 sigma_0) | planted_map, planted_cert | fired on target only |
| `plant-const` | the planted certificate with G_inf in [G_0 e^{sigma_0}, G_0 e^{sigma_0}] | planted_cert | fired on target only |
| `plant-neg-accept` | the rate-1 plant integrated with rate 2 | planted_neg | fired on target only |
| `a-form-typo` | a_2 of the a-form with an extra F F' eta | symmetry, direct_n | fired on target only |
| `deps-mut` | #168's theorem_a run with --mutate=A-u0 | deps | fired on target only |
| `K1-low` | K_1(f) = 1/2 + f^2/10 | suff | fired on target only |

Two things the controls do not do. (1) `R` is not tested on the plant (R_plant = 0 would also be sound), so `plant-E1`
and `plant-const` control the planted closed form and certificate, and `R-drop3` controls R on the real model only. (2)
The mutations `phi1-6` and `phi-noz` change the integrator's phase, which every numeric check reads; their long target
lists are the shared code, not a loose control. The development run of four controls first ended in a Python exception
(an unhandled `None` in the `eta_table` printout; a singular Jacobian in `newton_solve`); the script now records an
exception as a failed check, and the logs of the first batch are kept (`dev/ctl/*.crash1.log`).

## 12. The record

| item | value |
|---|---|
| script | `conical_params.py`, sha256 `0a12853e12f4a142ca34c1cb753bd4d0bb9390b53e5364c3525d2af0bfd051be`, frozen before the run |
| command | `systemd-run --user --unit=nm-i180-run01 … nice -n 10 python conical_params.py --logdir=<raw>/I180-rpi5/logs` from `notes/warp` |
| result | exit 0; 17 checks passed, 0 failed; 18 controls fired on target only; stdout is `conical_params_output.txt` |
| cost | 8 min 20 s wall (the checks take 20 s, the controls the rest), maximum resident 122 MB, one process, nice 10, one thread |
| raw | [negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I180-rpi5/`: README (route, check table, amendments A1–A12), `logs/` (stdout, stderr, `time -v`, 18 control logs and exit codes, `eta_table.csv`, `table_stats.txt`, `graph_eta_table.txt`), `dev/` (exploration and development control logs), `table_stats.py`, `graph_eta_table.py`, `data_graphs.py`, `eta_R_vs_C.svg` |
| shared with #168 | `ca.cubic_params`, `Iv`, `exp_upper`, `ca.solve_series`, `ca.N_TH`, `ca.rk4`, `ca.G`, `ca.p`, `ca.q`, `ca.nu`; Theorem A, Lemma 2 and Theorem B are assumed |

Follow-ups (proposed, not opened): §8 lists the text for the two notes; §9 the lemmas for #135.
