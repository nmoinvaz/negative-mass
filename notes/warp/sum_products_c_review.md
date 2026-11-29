# Independent review of #182: the hand steps of case (c)

November 2026, issue [#460](https://github.com/nmoinvaz/negative-mass/issues/460), reviewing [#182](https://github.com/nmoinvaz/negative-mass/issues/182)
([`sum_products_c.md`](sum_products_c.md) on main at fabfb55). Script [`sum_products_c_review.py`](sum_products_c_review.py),
its stdout [`sum_products_c_review_output.txt`](sum_products_c_review_output.txt). Raw output: negative-mass-raw,
folder `I460-mac/`. Status words as in AGENTS.md.

## Answer

**Every hand step of §2 to §5 reproduces; no gap found.** Two statements are corrected or sharpened, neither changes
the theorem: §4's unit ideal is not needed (the coefficient of P² gives A′ ≡ 0 at once), and f₈, f₉, f₁₀ are not
typed in the note (I supply them). The theorem stands as **proved** (by hand, reviewed) with its exact identities
**checked symbolically** here by code that shares with #182 the formula for D, E′'s typed coefficients, the planted cases
and the shape of the §5 argument (§9).

| step | verdict | what I used from #182 |
|---|---|---|
| §1 E′: 12 monomials, coefficients, compact form, v, gauge, reflection | agrees; f₈, f₉, f₁₀ were not typed: supplied below | the typed f₁ to f₇, f₁₁, f₁₂ and the compact form, as comparison targets |
| §2 Noetherian shrinking to a prime 𝔭 | agrees (by hand, no coefficient) | the statement |
| §3 dim 3 | agrees | the statement |
| §3 dim 2, deg_S φ = 0 and 2 | agrees | the statement |
| §3 dim 2, deg_S φ = 1: S = σ(R, P) | agrees | the statement |
| §3 dim 1: R algebraic over ℝ(ρ) | agrees (by hand, no coefficient) | the statement |
| §4 weights (1, 2): σ ∈ span{1, R, R², P} | agrees | the statement and the support of E′ |
| §4 unit ideal of the nine equations | agrees with a correction: true (19.6 s, sympy) but not needed; s₃² = A² closes it | the statement |
| §5 no pole at a finite ρ | agrees | the statement |
| §5 pole at ∞: f₁₂ = 0, f₁₁ = λ f(R²P) | agrees | the statement |
| §5 x-side: A = x^(1/2), x^(−2/5), the B family, λ | agrees | the statement |
| §5 final classes: unit ideal | agrees; a hand chain replaces the ideal (k = 0, then P = 0) | the statement and the quoted 205k⁴, 704k⁴/125 |
| §6 d_G table (not a proof step) | agrees | the table |

What I did not review: the reduction of #169's case (c) to "R₂ = 1, A′ ≢ 0, R′ ≢ 0" (the first paragraph of the Answer
uses #169's definitions of V_X, α, W), and #65's lemma that D = 0 is the algebraic stage.

## What is shared with #182

Used: the formula D = h(h² − P² − Q² + Y² + Z²) − P(Y² − Z²) + 2QYZ (shared by #80, #160, #169, #182), the coefficients
of §1 as typed targets, the statements of §2 to §5. I read the whole note, including §6 to §10 (the d_G table and the
proposed text), before the derivations below were written; nothing in §6 to §10 entered a derivation, and C8 reproduces
§6's table because it was in the issue's reading list. I read `sum_products_c.py` and `sum_products_c_output.txt`
**after** the derivations were written (§9 below records the comparison). I did not open raw `I182-rpi5`. Nothing from `sum_products.py` is
imported; the script of record imports only sympy.

## 1. E′ (C1)

With u = A(x)R(ρ) + B(x) (v absorbed, below) the jets are u_x = A′R + B′, u_xx = A″R + B″, u_ρ = A R′, u_xρ = A′R′,
u_ρρ + u_ρ/ρ = A S, S = R″ + R′/ρ. Then h = ½A²R′², Q = −½AS, Z = ½A′R′, Y = R′(A(A′R + B′) + ½A′(AR + B)) = R′ y/2
with y = 3AA′R + 2AB′ + A′B = 3AA′R + m. Every term of 8D carries R′² or S: h³ ~ R′⁶, hQ² ~ R′²S², hY² ~ R′⁴, P(Y² − Z²)
~ R′², QYZ ~ R′²S. So 8D = R′²E′ with E′ polynomial in (R, P = R′², S). The division by R′² has remainder 0, and E′ has
exactly 12 monomials (C1a). By expansion (`d01_eprime`), with m = 2AB′ + A′B:

| monomial | coefficient |
|---|---|
| S² | −A⁴ |
| S | −2AA′m |
| RS | −6A²A′² |
| P² | A⁶ |
| P | A²(m² + A′²) |
| RP | 6A³A′m |
| R²P | 9A⁴A′² |
| 1 (f₈) | −2(BB″ + B′²)(2A²BB″ − 2A²B′² − 4AA′BB′ − A′²B² + A′²) |
| R (f₉) | −2(4A³BB″² − 8A²A′BB′B″ − 12A²A′B′³ + 4A²A″B²B″ − 7AA′²B²B″ − 14AA′²BB′² + AA′²B″ − 4AA′A″B²B′ − 2A′³B²B′ + 2A′³B′ − A′²A″B³ + A′²A″B) |
| R² (f₁₀) | −2(2A⁴B″² − 4A³A′B′B″ + 8A³A″BB″ − 11A²A′²BB″ − 25A²A′²B′² − 8A²A′A″BB′ + 2A²A″²B² − 16AA′³BB′ − 7AA′²A″B² + AA′²A″ − A′⁴B² + A′⁴) |
| R³ (f₁₁) | −2A(4A³A″B″ − 5A²A′²B″ − 4A²A′A″B′ + 4A²A″²B − 22AA′³B′ − 11AA′²A″B − 6A′⁴B) |
| R⁴ (f₁₂) | −2A²(AA″ + A′²)(2AA″ − 7A′²) |

The nine typed coefficients agree exactly (C1b). f₈, f₉, f₁₀ have degrees 4, 3, 2 in the jets of B (C1h). The compact
form A²E′ = U₁U₂ − U₃² holds exactly (C1c), which fixes f₈, f₉, f₁₀ independently of the table. **v**: u + v = AR +
(B + v), so E′(B, v) = E′(B + v, 0) (C1d). **Gauge**: the jets scale E′(κA; R, P, S) = κ²E′(A; κR, κ²P, κS) (C1e).
**Reflection**: every monomial of E′ has even total degree in the odd-order jets (A′, B′), so E′ is invariant under
(A′, B′) → (−A′, −B′) (C1f, exact). E′ equals 8D/R′² from derivatives of an explicit
u at three exact points (C1g; blind to an error in D's formula, which is shared). Status: **checked symbolically**.

## 2. §2: the prime (by hand)

Suppose A′ ≢ 0 and R′ ≢ 0. Choose x₀ with A′(x₀) ≠ 0 and ρ₀ with R′(ρ₀) ≠ 0. By continuity AA′R′ ≠ 0 on a subbox
(A′(x₀) ≠ 0 makes x₀ an isolated zero of A at worst). Fix it, I × J. Γ(ρ) = (R, P, S)(ρ) is continuous (R ∈ C², so
P = R′² ∈ C¹ and S ∈ C⁰). For J′ ⊂ J put 𝔭(J′) = {φ ∈ ℝ[R, P, S] : φ∘Γ = 0 on J′}. J″ ⊂ J′ gives 𝔭(J″) ⊇ 𝔭(J′).
ℝ[R, P, S] is Noetherian, so the family {𝔭(J′)} has a maximal member 𝔭 = 𝔭(J′), and every subinterval of J′ has
the same ideal. 𝔭 is prime: if φψ ∈ 𝔭, then J′ = {φ∘Γ = 0} ∪ {ψ∘Γ = 0}, two closed sets; a finite union of closed sets
with empty interior has empty interior (the complements are open dense), so one of them, say the first, contains an
interval J″; then φ ∈ 𝔭(J″) = 𝔭. 𝔭 ≠ (1). For every x, E′_x ∈ 𝔭. The transcendence degree of ℝ(R, P, S) mod 𝔭, that is,
of the field of germs generated by R, P, S, is 1, 2 or 3, not 0 (R is not constant; a function algebraic over ℝ takes
finitely many values and is constant). **Agrees.** Status: **proved** (by hand).

## 3. §3: the dichotomy (by hand; C2)

**dim 3.** 𝔭 = 0, so E′_x ≡ 0 as a polynomial. Its S² coefficient is −A⁴ ≠ 0 (C2a). Contradiction.

**dim 2.** ℝ[R, P, S] is a UFD and a prime of height 3 − 2 = 1 is principal: 𝔭 = (φ), φ irreducible. E′_x = φk_x gives
deg_S φ ≤ 2, and in ℝ[R, P][S] the S-leading coefficients multiply: −A⁴ = lc(φ)lc(k_x).
- deg_S φ = 0: φ ∈ ℝ[R, P] divides −A⁴, a nonzero constant, so φ is a unit, not in a proper prime.
- deg_S φ = 2: deg_S k_x = 0, so lc(φ) and k_x = lc(k_x) are polynomials in R, P with product the constant −A⁴. Both are
  constants. E′_x = c(x)φ with c(x) = k_x ≠ 0, so the coefficient vector of E′_x is proportional to φ's, and the ratio
  of two coefficients is x-independent. f(P²)/f(S²) = A⁶/(−A⁴) = −A², so A² is constant, A′ ≡ 0 (C2b).
- deg_S φ = 1: φ = aS + b, k_x = k₁S + k₀, a k₁ = −A⁴: a, k₁ are constants, so **S = σ(R, P)** with σ = −b/a ∈ ℝ[R, P].
  R, P are algebraically independent (dim 2).

**dim 1.** R is transcendental over ℝ (not constant), so P, S are algebraic over ℝ(R). R′ ≠ 0, so R is a local diffeomorphism
and, away from finitely many values, P = P̂(R) with P̂ analytic (a branch of an algebraic function). From P = R′², P̂_R·R′
= 2R′R″, so P̂_R = 2R″. With S = Ŝ(R): q = S − P̂_R/2 = R′/ρ, so ρ = R′/q = ±√P̂/q is algebraic over ℝ(R). Hence ρ and R
are algebraic over each other: **R is algebraic over ℝ(ρ)**. **Agrees.** Planted (C2c): at A = 1, B = cx, E′ = (P +
2c²)² − S², two prime factors of S-degree 1 (σ = ±(P + 2c²)); this is the additive family (dim 2, deg_S φ = 1).
Status: **proved** (by hand), items C2a to C2c **checked symbolically**.

## 4. §4: S = σ(R, P) (by hand; C3)

The S-monomials of E′ are S², S, RS (C2a), so E′ = −A⁴S² + (f₂ + f₃R)S + H(R, P), H ∈ span{P², P, RP, R²P, 1, R, R²,
R³, R⁴}. Weights wt R = 1, wt P = 2. The weights of H's monomials are at most 4 (P², R²P, R⁴ attain it), the term
(f₂ + f₃R)σ has weight ≤ d + 1, and −A⁴σ² has top form −A⁴σ_top² ≠ 0 of weight 2d (a square in a domain). If 2d >
max(d + 1, 4) the top form of E′(R, P, σ) is −A⁴σ_top² ≠ 0. So 2d ≤ max(d + 1, 4), that is, d ≤ 2, and σ ∈ span{1,
R, R², P} (C3a). With an extra monomial P³ the bound becomes 3.

Write σ = s₀ + s₁R + s₂R² + s₃P. The weight-4 part of E′(R, P, σ) is (C3b)

    (A⁶ − A⁴s₃²)P² + (9A⁴A′² − 2A⁴s₂s₃)R²P + (f₁₂ − A⁴s₂²)R⁴.

So s₃² = A² (e₁), 2s₂s₃ = 9A′² (e₂), A⁴s₂² = f₁₂ (e₃). **Short route.** σ is one fixed polynomial: the s_i are
x-independent, 𝔭 does not depend on x. e₁ makes A² = s₃² constant, so A′ ≡ 0. Contradiction with A′ ≠ 0 (C3c). The
unit ideal is not needed.

**Without constancy.** The three top equations alone do not contradict: with e₁ = s₃² − A², e₂ = 2s₂s₃ − 9A′², e₃ =
A⁴s₂² − f₁₂ one has the exact identity (C3d)

    4e₃ − A²[e₂(e₂ + 18A′²) − 4s₂²e₁] = A²(4AA″ − 5A′²)²,

so they force 4AA″ = 5A′² at every point, a constraint on A that the six remaining equations then contradict (the
ideal below). The short route above needs none of this.

**The note's ideal.** The nine coefficient equations of R^iP^j (i + 2j ≤ 4) in E′(R, P, σ) with t·A·A′ − 1 generate the
unit ideal over ℚ: sympy `groebner` in ℚ[t, A, A′, A″, B, B′, B″, s₀, …, s₃], grevlex, [1] in 19.6 s on the Mac (C3e). The
additive point (A, A′, A″, B′, B″) = (1, 0, 0, 3/10, 0), s = (2c², 0, 0, 1) solves the nine equations (C3e), so the
ideal with t·A − 1 only is proper. **Agrees with a correction:** the ideal is true and reproduced, but §4's conclusion
follows from the P² coefficient alone. The proposed text is in §8. Planted (C7): at c = 3/10 the σ-system has
exactly σ = ε(P + 2c²); the perturbed X = cx + x²/10 (B″ = 1/5) gives the unit ideal; the perturbed ρ-side R + ρ³/10
gives E′ ≠ 0 at three exact points, both ε. Status: **proved** (weights, by hand), the ideal **checked symbolically**.

## 5. §5: R algebraic (by hand; C4, C5, C6)

K = ℂ(ρ, R) is the function field of a smooth projective curve X, d/dρ acts on K, R ∈ K is not constant, and
E′_x(R, P, S) ∈ K is zero for each x (an algebraic function that vanishes on an interval is zero on the Riemann
surface). Order of vanishing at a place 𝔓 is a valuation: ord(fg) = ord f + ord g, ord(f + g) ≥ min, equality when the
orders differ. So if one monomial has strictly the least order among the monomials with nonzero coefficient, the sum
has that order and is nonzero. **Only the exactness of that one term's order is used; the other terms need an order bound
from the right side only**: ord S ≥ γ − 2 (finite pole), deg S ≤ γ − 2 (pole at ∞). This is weaker than the note's
"nonzero leading coefficients of P and S" and sufficient.

**Finite pole** (ρ₀ ∈ ℂ, ρ₀ = 0 allowed). R = cΔ^γ(1 + …), Δ = ρ − ρ₀, γ = −m/e < 0, c ≠ 0 (Puiseux in Δ^(1/e)). Then
R′ = cγΔ^(γ−1)(1 + …), P = c²γ²Δ^(2γ−2)(1 + …), exact since γ ≠ 0; S = R″ + R′/ρ has order ≥ γ − 2 (R′/ρ has order ≥
γ − 1). C4c verifies the leading terms on 15 exact series (γ ∈ {−1/2, −1, −3/2, −2/3, −3}, ρ₀ ∈ {0, 1, 5/2}): P
~ c²γ²Δ^(2γ−2), S ~ cγ(γ − 1)Δ^(γ−2) at ρ₀ ≠ 0 and cγ²Δ^(γ−2) at ρ₀ = 0. The monomial R^iP^jS^k has order ≥ iγ + j(2γ − 2) +
k(γ − 2) (C4a). For γ < 0 the exponent 4γ − 4 of P² is strictly less than each of the other eleven; the differences are

| monomial | exponent − (4γ − 4) |
|---|---|
| S² | 2γ − 4 − 4γ + 4 = −2γ |
| S | γ − 2 − 4γ + 4 = 2 − 3γ |
| RS | 2γ − 2 − 4γ + 4 = 2 − 2γ |
| P | 2γ − 2 − 4γ + 4 = 2 − 2γ |
| RP | 3γ − 2 − 4γ + 4 = 2 − γ |
| R²P | 4γ − 2 − 4γ + 4 = 2 |
| 1 | −4γ + 4 |
| R | −3γ + 4 |
| R² | −2γ + 4 |
| R³ | −γ + 4 |
| R⁴ | 4 |

Each is positive on γ < 0 (C4b computes the eleven forms exactly and tests positivity at both ends). So the order of the
sum is 4γ − 4 and its leading coefficient is f(P²)c⁴γ⁴ ≠ 0 with f(P²) = A⁶ ≠ 0. Contradiction: **no finite pole**.

**Pole at ∞.** R = cρ^γ(1 + …), γ > 0, degree exponents add. R′ ~ cγρ^(γ−1), P ~ c²γ²ρ^(2γ−2), S ~ cγ²ρ^(γ−2) (C4d1,
seven exact series), and deg S ≤ γ − 2 suffices. The exponent iγ + j(2γ − 2) + k(γ − 2) of R⁴ is 4γ, the strict
maximum on γ > 0 (the eleven differences 4γ − (…) are positive on γ > 0; C4d2). So **f₁₂ = 0 for every x**. Then,
without R⁴ (the same difference table, C4e):
- 0 < γ < 2: R³ (3γ) is the strict maximum of the remaining eleven, so f₁₁ = 0.
- γ > 2: R²P (4γ − 2) is the strict maximum, so f(R²P) = 9A⁴A′² = 0. Impossible.
- γ = 2: R³ and R²P are the only monomials of degree 6 (R³: c³ρ⁶; R²P = c²ρ⁴·4c²ρ² = 4c⁴ρ⁶; the others have degree ≤
  4), so f₁₁c³ + 9A⁴A′²·4c⁴ = 0, that is **f₁₁ = −4c f(R²P)** (C4e3).
In every surviving case f₁₂ ≡ 0 and f₁₁ = λf(R²P), λ real and x-independent (λ = −4c, both sides real functions of x,
the place fixed). **Agrees.** Status: **proved** (by hand), C4 **checked symbolically**.

**The x-side (C5).** f₁₂ = 0 on I: the set where AA″ + A′² = 0 and the set where 2AA″ − 7A′² = 0 are closed and cover I
(A ≠ 0 on I), so one contains an interval. Identically, (A²)″ = 2(AA″ + A′²) and (A^(−5/2))″ = −(5/4)A^(−9/2)(2AA″ −
7A′²) (C5a, exact). So A² is affine, or A^(−5/2) is affine. With A′ ≠ 0, a translation, a reflection and the gauge κ give
A = x^(1/2) or A = x^(−2/5) on x > 0. For A = x^s, f₁₂ = 2s²(2s − 1)(5s + 2)x^(6s−4) (C5a): roots 0, 1/2, −2/5. f₁₁ is
linear in B with B″ coefficient (9/2)x^(1/2) resp. −(72/25)x^(−4) (nonzero), and on B = x^a

    A = x^(1/2):   f₁₁ = (9/8)(2a − 1)(2a + 1) x^(a−3/2),
    A = x^(−2/5):  f₁₁ = −(72/625)(5a + 1)(5a + 2) x^(a−6),

(C5b), with f(R²P) = (9/4)x resp. (36/25)x^(−22/5). B = x^(5/2) gives f₁₁ = 12·(9/4)x ⇒ λ = 12k for B = kx^(5/2); B = kx^(8/5)
gives λ = −(36/5)k (C5c, exact in x). The general solution of the linear equation f₁₁ = λf(R²P) is the particular one
plus the two homogeneous solutions x^(1/2), x^(−1/2) resp. x^(−1/5), x^(−2/5). **Agrees.**

**The classes (C6).** Substitute x = y² (A = y, B = ky⁵ + β₁y + β₂/y) resp. x = y⁵ (A = y⁻², B = ky⁸ + β₁/y + β₂/y²). E′ becomes
a Laurent polynomial in y with coefficients in ℚ[R, P, S, k, β₁, β₂]: 12 resp. 18 distinct powers (C6a). Since distinct
powers of x are independent on an interval, every class vanishes along Γ. The top class is free of R, P, S: 205k⁴
resp. 704k⁴/125 (C6b); by hand for A = x^(1/2), B = kx^(5/2): BB″ + B′² = 10k²x³, the second factor of f₈ at the k²-part is
−(41/4)k²x⁴ (the k⁰ term A′² is dropped), so f₈'s k⁴ part is 2·10·(41/4)k⁴x⁷ = 205k⁴x⁷. f₈ is the only coefficient of
degree 4 in the jets of B, so the class of the highest power x⁷ is 205k⁴. k = 0 follows. At k = 0 the
class of the lowest power (y⁶ resp. y⁻¹²) is exactly P² (C6c), so P = R′² = 0, contradicting R′ ≠ 0. (The classes with tP − 1 also generate the
unit ideal over ℚ in ℚ[t, R, P, S, k, β₁, β₂], [1] in under 1 s (C6d); the hand chain needs no ideal.) **Agrees.**
Status: **proved**, the classes and the ideal **checked symbolically**.

## 6. Mutations and controls

Each control changes one coefficient, exponent or generator of my own pipeline; the script exits non-zero unless exactly the
declared set of items fails (`EXPECT`, computed in development runs before the run of record, raw `I460-mac/dev/round2/`).
All 36 items fail under at least one control. Steps with no algebraic content have no control: §2 (Noetherian shrinking,
primality), §3's principal-ideal case split and R algebraic over ℝ(ρ), the Puiseux embedding and additivity of
valuations in §5. Blind spot: C1g uses D itself, so a wrong D is caught only by C1b and C1c (`m-d-sign`, `m-d-drop-h3`).
Disclosed in the raw README: eight controls were added after development round 1 because eight items failed under no
control, `m-d-sign` fires C1b and C1c (not C1a, as first declared), and C3c and C3d were rewritten to read E′(R, P, σ).

| `--mutate=` | change | items that fail |
|---|---|---|
| `m-d-sign` | 2QYZ → −2QYZ in D | C1b C1c |
| `m-compact-sign` | U₃ = A³S − A′y in the compact form | C1c |
| `m-v-shift` | B₀ → B₀ − v in the v item | C1d |
| `m-gauge-pow` | κ³ for κ² in the gauge identity | C1e |
| `m-reflect-one` | A₁ → −A₁ only in the reflection item | C1f |
| `m-s2-R` | S² coefficient −A⁴ → −A⁴(1 + R) | C1c C1e C1g C2a C2c C3b C3d C3e C7a C7b |
| `m-p2-const` | P² coefficient A⁶ → A⁴ | C1b C1c C1e C1g C2b C3b C3c C3d C3e C6c |
| `m-p3-extra` | extra monomial P³ in E′ | C1c C1e C1g C2c C3a C3b C3e C4b C4d2 C4e2 C4e3 C6a C7a C7b |
| `m-f12-6` | f₁₂ factor 7 → 6 | C1b C1c C1g C3d C3e C5a C6a |
| `m-f11-22` | the 22 in f₁₁ → 21 | C1b C1c C1g C5b C5c C6a |
| `m-fam-lam` | λ = 13k in place of 12k | C5c |
| `m-p2-zero` | P² coefficient → 0 | C1b C1c C1g C2b C2c C3b C3c C3d C3e C4b C6c C7a C7b |
| `m-r2p-zero` | R²P coefficient → 0 | C1b C1c C1g C3b C3d C3e C4e2 C4e3 C5c |
| `m-val-exp` | S exponent γ − 1 for γ − 2 at a finite pole | C4a C4c |
| `m-plant-c` | σ = ε(P + c²) in the planted σ-system | C7b |
| `m-fam-exp` | B family exponent 5/2 → 3/2 for A = x^(1/2) | C5c C6a C6b |
| `m-dg-s` | S exponent γ − 1 in the d_G count | C8a |
| `m-d-drop-h3` | h³ dropped in D | C1a C1b C1c C2b C2c C3b C3c C3d C3e C4b C6c C7a C7b |
| `m-f9-quartic` | E′ + R B₀⁴ (f₉ of degree 4 in B) | C1c C1e C1g C1h C2c C3e C6a C6b C7a C7b |
| `m-inf-exp` | S exponent γ − 1 for γ − 2 at a pole at ∞ | C4d1 |
| `m-r5-extra` | extra monomial R⁵ in E′ | C1c C1e C1g C2c C3a C3e C4b C4d2 C4e1 C4e2 C4e3 C6a C7a C7b |
| `m-no-tAA1` | saturation t A − 1 in place of t A A′ − 1 in C3(e) | C3e |
| `m-no-tP` | the generator t P − 1 dropped in C6(d) | C6d |
| `m-pert-zero` | B″ = 0 in the perturbed X of C7(c) | C7c |
| `m-pert-r0` | δ = 0 (no ρ³/10) in C7(d) | C7d |

## 7. Run

From the worktree root, at script commit `a04ad5c`:

    nice -n 10 ~/Source/negative-mass/.venv/bin/python notes/warp/sum_products_c_review.py \
        > notes/warp/sum_products_c_review_output.txt

Apple M5, 32 GB, shared. Exit 0. The 36 items pass in 23 s (the nine-equation Gröbner basis of C3e is 19.6 s of it);
the 25 controls run one at a time, each a subprocess with its failing set compared to `EXPECT`: 25 of 25 ok. Wall time
1376 s, peak resident 83 MB. `--no-controls` runs the 36 items alone and `--mutate=NAME` one control. The development
runs (`dev/d01` to `d07`, `dev/round1`, `dev/round2`) and the run's `/usr/bin/time -l` are in raw `I460-mac/`.

## 8. Proposed text (not applied)

For `sum_products_c.md`: (i) §1: replace "(f₈, f₉, f₁₀ are in the script as `FCOEF`.)" by the three formulas of the table above.
(ii) §4: after "σ ∈ span{1, R, R², P} (**proved**)." add "The P² coefficient of E′(R, P, σ) is A⁶ − A⁴s₃². σ is one
polynomial for all x, so A² = s₃² is constant, A′ ≡ 0: no solution. The unit ideal below is a cross-check." (iii) §5,
"and P, S have nonzero leading coefficients": add "only ord S ≥ γ − 2 (resp. deg S ≤ γ − 2) is used". (iv) §5's last paragraph: add "By
hand: the k⁴ class is the only one at its power of x, so k = 0; the lowest class at k = 0 is P²." For `sum_products.md`
line 26: replace "the hand steps await an independent read, #460" by "the hand steps were re-derived independently, #460".

## 9. Comparison with the script of #182

Read after the derivations: `sum_products_c.py` (485 lines, imports `sum_products.py` read-only) and
`sum_products_c_output.txt` (7 checks passed in 47 s; 16 controls fired on their target check only, two declared silent).

**Shared with my script** (so these are not independent):

- D's formula. #182 takes `E_SYM` and `D_of` from `sum_products.py` (#169); I typed D from `det_classify.md` (#80).
  A wrong D passes both. Mine is caught only by C1b and C1c under `m-d-sign` and `m-d-drop-h3`; C1g shares D.
- The nine typed coefficients (my comparison targets) and the compact form U₁U₂ − U₃², both from the note.
- The planted cases: the additive family A = 1, B = cx, the perturbed X = cx + x²/10 at x = 1 and the perturbed
  R + ρ³/10 are the note's own (`sum_products_c.md` lines 151 to 152), so they test my code, not the choice of cases.
- The shape of the §5 argument (exponent table iγ + j(2γ − 2) + k(γ − 2), the order of elimination, the family
  B = kx^p + β₁x^q₁ + β₂x^q₂). I re-derived each entry by hand; the structure is the note's.

**Results that agree**, each reached by a separate route: 12 monomials with the same support; gauge κ²; reflection;
the nine-equation unit ideal of §4 (their Singular and sympy, my sympy: [1] in 19.6 s); d_G = 5, 7, 8, 10, 11 at
γ = 2, 1, 2/3, 1/2, 3; A = x^(1/2) with homogeneous exponents ±1/2 and A = x^(−2/5) with −1/5, −2/5; λ = 12k and
λ = −36k/5; 12 and 18 classes, both unit ideals (mine: no ideal needed, the k⁴ class then P²).

**Differences and discrepancies** (reported to the coordinator, not fixed):

1. The docstring and the `engine` message of #182 say the 12 x-coefficients are typed independently. `F_TYPED` has nine
   entries. f₈, f₉, f₁₀ (monomials 1, R, R²) are taken from `FCOEF`, the engine's own E′. The compact form (`iv_ok`, symbolic)
   and the explicit-u check (`v_ok`, three points) do cover them, so the theorem is unaffected. The note's "f₈, f₉, f₁₀
   are in the script as `FCOEF`" points to the engine's output, not to typed text. I have the same coverage: my f₈ to f₁₀ are my
   expansion of D, fixed by the compact form (C1c), and §1 above lists them.
2. §4: #182 proves the unit ideal with the saturation t·A·A′ − 1. Its declared-silent control `c-case1-drop` (dropping the
   R³ equation leaves [1]) is the same redundancy that my correction uses: the P² coefficient alone, A⁶ − A⁴s₃² = 0 with
   s₃ a constant, forces A′ ≡ 0.
3. Granularity: #182's controls target a whole check (`engine` has seven parts), mine a single item; `c-reflect` fires
   `engine` without saying which part. #182 has 16 targeted controls and two declared silent, I have 25 with declared failing sets.
4. Not reproduced: #182's `cross` check (nine power-law ρ-sides, Laurent classes, unit ideal, no valuation argument)
   and its extra-monomial RP test in `case_i`. Neither is a by-hand step of §2 to §5; C8 reproduces only the d_G counts of `cross`.
5. Not checked by either script: §2's primality, §3's principal-ideal case split, R algebraic over ℝ(ρ), that a
   nonconstant algebraic R has a pole at a finite ρ or at ∞, additivity of valuations. These are by hand in §2, §3 and §5 above.
