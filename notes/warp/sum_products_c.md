# Case (c): u = A(x)R(ρ) + B(x) + v with det R₃ = 0

November 2026, issue [#182](https://github.com/nmoinvaz/negative-mass/issues/182). Script
[`sum_products_c.py`](sum_products_c.py), its stdout [`sum_products_c_output.txt`](sum_products_c_output.txt). It
follows [`sum_products.md`](sum_products.md) (#169) §6, whose recommended task (ii) it is. Imported read-only:
`sum_products.py` (E = 8D, 376 terms, the jet symbols, `blocks`, `D_of`, `zero`). Shared with it: the formula for D
(retyped there). Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**,
**not decided**.

## Answer

**No solution.** On a box I × J (J ⊂ (0, ∞)) with A, B ∈ C²(I), R ∈ C²(J), D = det R₃ = 0 for u = A(x)R(ρ) + B(x) + v
forces A′ ≡ 0 or R′ ≡ 0, for every real v and every B. So #169's case (c) (R₂ = 1, W_x ≠ 0, α ≠ 0, W_ρ ≠ 0) has no
solution: α ≠ 0 means 1 ∉ V_X, so A′ ≢ 0 (A′ ≡ 0 gives X₁ constant, 1 ∈ V_X), and W_ρ = −R′ ≠ 0. The two solutions
left, A′ ≡ 0 (additive, #80) and R′ ≡ 0 (planar), are excluded forms. There is nothing to send through closure.

| case | verdict | status |
|---|---|---|
| E′ = E/a₁² at R₂ = 1: 12 monomials in (R, P, S), v absorbed into B | exact | **checked symbolically** |
| dim 3, 𝔭 = 0 (R, P, S algebraically independent) | impossible, f(S²) = −A⁴ ≠ 0 | **proved** |
| dim 2, one relation φ(R, P, S) = 0 with deg_S φ = 0 or 2 | impossible (leading coefficient; A′ ≡ 0) | **proved** |
| dim 2, deg_S φ = 1: S = σ(R, P), σ = s₀ + s₁R + s₂R² + s₃P | no solution with A A′ ≠ 0: unit ideal over ℚ | **proved** (weights), ideal **checked symbolically** |
| dim 1, R algebraic: a pole of R at a finite ρ (or 0) | impossible: P² is the unique least term | **proved** (valuations), table **checked symbolically** |
| dim 1, pole at ∞, R ~ cρ^γ | f12 = 0 and f11 = λ f(R²P): A = κx^(1/2) or κx^(−2/5), B in a 3-parameter family, unit ideal | **proved**, identities and ideals **checked symbolically** |
| planted additive family u = c x + g(ρ) (A = 1, A′ = 0) | found through the same code; perturbed X and R rejected exactly | **checked symbolically** |

The rank bound of #160 (d_F + d_G ≤ 12, d_G ≥ 5) is not used. It leaves strata (§6), and the dichotomy of §3 decides
all of them. The proof has parts that only a hand argument covers (§9); an independent reading of them is the
recommended review.

## 1. E′ and its 12 terms

At R₂ = 1 (b₀, b₁, b₂ = 1, 0, 0) E = 8D of #169 is a₁² E′ (`engine`: the division is exact). With P = a₁² = R′², S =
a₂ = R″ + R′/ρ, m = 2AB′ + A′B, E′ = Σ f_k(x) · (monomial in R, P, S):

| monomial | f_k | monomial | f_k |
|---|---|---|---|
| S² | −A⁴ | R P | 6A³A′m |
| S | −2AA′m | R² P | 9A⁴A′² |
| R S | −6A²A′² | 1, R, R² | f₈, f₉, f₁₀ (quartic, cubic and quadratic in the jets of B) |
| P² | A⁶ | R³ | f₁₁ = −2A(4A³A″B″ − 5A²A′²B″ − 4A²A′A″B′ + 4A²A″²B − 22AA′³B′ − 11AA′²A″B − 6A′⁴B) |
| P | A²(m² + A′²) | R⁴ | f₁₂ = −2A²(AA″ + A′²)(2AA″ − 7A′²) |

f₈, f₉, f₁₀ (re-derived in #460, [`sum_products_c_review.md`](sum_products_c_review.md)): f₈ = −2(BB″ + B′²)(2A²BB″ − 2A²B′² − 4AA′BB′ − A′²B² + A′²) at 1; f₉ = −2(4A³BB″² − 8A²A′BB′B″ − 12A²A′B′³ + 4A²A″B²B″ − 7AA′²B²B″ − 14AA′²BB′² + AA′²B″ − 4AA′A″B²B′ − 2A′³B²B′ + 2A′³B′ − A′²A″B³ + A′²A″B) at R; f₁₀ = −2(2A⁴B″² − 4A³A′B′B″ + 8A³A″BB″ − 11A²A′²BB″ − 25A²A′²B′² − 8A²A′A″BB′ + 2A²A″²B² − 16AA′³BB′ − 7AA′²A″B² + AA′²A″ − A′⁴B² + A′⁴) at R². Only the two leading coefficients matter below: S² has −A⁴ and P² has A⁶,
constants in R, P, S; R⁴ has f₁₂, a function of A alone. Compact form (**proved** by expansion, **checked
symbolically**): with y = 3AA′R + m, Θ = u_x² + u u_xx,

    A² E′ = U₁U₂ − U₃²,   U₁ = A′² + A⁴P + 2A²Θ,   U₂ = y² + A⁴P − 2A²Θ,   U₃ = A³S + A′y.

Reductions (all in `engine`): **v** is absorbed, E′(B, v) = E′(B + v, 0), so only B + v matters and no assumption on B
is used; **gauge** (A, R) → (κA, R/κ): E′(κA; R, P, S) = κ²E′(A; κR, κ²P, κS); **reflection** x → −x: E′ is invariant
under (A′, B′) → (−A′, −B′); translation of x is trivial. E′ is also checked against 8D computed from derivatives of
an explicit u at three exact points.

## 2. Setting for the proof

Suppose D = 0 on I × J with A′ ≢ 0 and R′ ≢ 0. Take x₀ with A′(x₀) ≠ 0: then A ≠ 0 at points near x₀ (the zero of A at
x₀, if any, is isolated), and ρ₀ with R′(ρ₀) ≠ 0. So A A′ R′ ≠ 0 on a subbox, which we call I × J again, and E′_x(R,
P, S) = 0 along Γ(ρ) = (R, P, S)(ρ) for every x ∈ I. Let 𝔭 = {φ ∈ ℝ[R, P, S] : φ(Γ(ρ)) = 0 on J}. The ideals 𝔭(J′) for
subintervals J′ ⊂ J ascend as J′ shrinks, so a maximal one exists (Noetherian), and on that J′ every subinterval has
the same ideal; then 𝔭 is prime (if φψ ∈ 𝔭, the closed sets {φ∘Γ = 0}, {ψ∘Γ = 0} cover J′, one has interior, and its
ideal is 𝔭). Replace J by J′. Then E′_x ∈ 𝔭 for all x, and the transcendence degree of ℝ(R, P, S) modulo 𝔭 is 1, 2 or
3 (not 0: R′ ≠ 0).

## 3. The dichotomy

**dim 3** (𝔭 = 0): E′_x would be the zero polynomial, but its S² coefficient is −A⁴ ≠ 0.

**dim 2** (𝔭 = (φ), a principal prime of height 1 in the UFD ℝ[R, P, S], φ irreducible). E′_x = φ·k_x, so deg_S φ ≤ 2.
- deg_S φ = 0: φ divides the leading S-coefficient −A⁴ of E′_x, so φ is a unit.
- deg_S φ = 2: deg_S k_x = 0 and −A⁴ = lc_S(φ)·k_x with lc_S(φ), k_x ∈ ℝ[R, P], so both are constants. Then E′_x =
  c(x)φ for all x, the coefficient vector of E′_x is proportional to a fixed vector, and the ratio f(P²)/f(S²) = −A²
  is constant, so A′ ≡ 0.
- deg_S φ = 1: φ = aS + b, k_x = k₁S + k₀ with a k₁ = −A⁴ constant, so a, k₁ ∈ ℝ and **S = σ(R, P) with σ ∈ ℝ[R, P]**;
  R and P are algebraically independent.

**dim 1**: R, P, S are algebraic over ℝ(R) (R is not constant). P = P̂(R) is an algebraic, hence on a subinterval
analytic, function, S = Ŝ(R) too, q = S − P̂_R/2 = R′/ρ (from S = R″ + R′/ρ and P̂_R = 2R″), so ρ = √P̂/q is algebraic
in R, and **R is algebraic over ℝ(ρ)**.

## 4. dim 2: S = σ(R, P)

E′_x(R, P, σ(R, P)) = 0 is a polynomial identity in the independent R, P. In E′ the terms with S are −A⁴S², (f₂ +
f₃R)S (`case_i`: no other S-monomials) and the S-free part H has support in {P², P, RP, R²P, 1, R, R², R³, R⁴}. Give R
weight a and P weight b. If d is the weighted degree of σ then the top form of −A⁴σ² is −A⁴σ_top² ≠ 0 of degree 2d,
and the other terms have degree ≤ max(d + a, 2b, 2a + b, 4a). So d ≤ max(a, b, a + b/2, 2a). At (a, b) = (1, 2): d ≤
2, and σ ∈ span{1, R, R², P} (**proved**). The P² coefficient of E′(R, P, σ) is A⁶ − A⁴s₃². σ is one polynomial for all x, so A² = s₃²
is constant and A′ ≡ 0: no solution. The unit ideal below is a cross-check (#460).

The 9 coefficient equations of R^iP^j in E′(R, P, s₀ + s₁R + s₂R² + s₃P) are polynomials in (A, A′, A″, B, B′, B″, s₀,
…, s₃). With t A A′ − 1 they generate the unit ideal over ℚ: Singular `std` (0.1 s) and sympy `groebner` (about 40 s) agree
(`case_i`; **checked symbolically**). So no solution with A A′ ≠ 0. A control: with only t A − 1 the ideal is proper
and contains the additive point (A, A′, A″, B′, B″) = (1, 0, 0, 3/10, 0), s = (2c², 0, 0, 1), c = 3/10. Adding the
monomial R P to σ is also the unit ideal (a margin, not needed).

## 5. dim 1: R algebraic

R ∈ K = ℂ(ρ, R), a finite extension of ℂ(ρ) with the derivation d/dρ; R, P, S ∈ K and E′_x(R, P, S) = 0 in K for every
x (an algebraic function that vanishes on an interval is zero). K is the function field of a smooth projective curve
X; R is not constant on X, so R has a pole at some place 𝔓. Expand R in Puiseux series at 𝔓; the leading exponent of
each of the 12 monomials is the sum of those of its factors, and P, S have nonzero leading coefficients (`case_ii_p`); only ord S ≥ γ − 2 (resp. deg S ≤ γ − 2) is used (#460).

**No pole at a finite ρ.** At a pole above ρ₀ ∈ ℂ (ρ₀ = 0 allowed), R = cΔ^γ(1 + …), Δ = ρ − ρ₀, γ = −m/e < 0. P = R′²
has leading term c²γ²Δ^(2γ−2), S has cγ(γ − 1)Δ^(γ−2) (cγ² at ρ₀ = 0), both ≠ 0. The exponents of the 12 monomials are
iγ + j(2γ − 2) + k(γ − 2) for R^iP^jS^k. For γ < 0 the exponent 4γ − 4 of P² is strictly less than the other 11 (each
difference is a positive linear form on γ < 0, **checked symbolically**), so the leading term of Σ f_k(x)G_k is
f(P²)·c⁴γ⁴Δ^(4γ−4) ≠ 0 since f(P²) = A⁶ ≠ 0. Contradiction.

**Pole at ∞.** R = cρ^γ(1 + …), γ > 0 rational, S ~ cγ²ρ^(γ−2). The exponent 4γ of R⁴ is strictly the greatest, so
**f₁₂ = 0 for every x**. After that:
- 0 < γ < 2: R³ (3γ) strictly the greatest, so **f₁₁ = 0**.
- γ > 2: R²P (4γ − 2) strictly the greatest, so f(R²P) = 9A⁴A′² = 0, impossible.
- γ = 2: R³ and R²P are the only monomials at exponent 6, with leading coefficients c³ and c²·(2c)² = 4c⁴, so
  **f₁₁ = −4c · f(R²P)**.

In all surviving cases **f₁₂ ≡ 0 and f₁₁ = λ f(R²P) with a real constant λ**.

**The x-side.** f₁₂ = 0 on a subinterval means AA″ + A′² = 0 or 2AA″ − 7A′² = 0 (A ≠ 0). Now AA″ + A′² = (A²)″/2, so
A² is affine; and 2AA″ − 7A′² = −(4/5)A^(9/2)(A^(−5/2))″, so A^(−5/2) is affine (`case_ii_x`, **checked
symbolically**). A′ ≠ 0, so after a translation, a reflection and the gauge κ of §1: A = x^(1/2) or A = x^(−2/5), x >
0. For each, f₁₁ is a linear second-order equation in B (its B″ coefficient is nonzero) of Euler type with indicial
polynomial (2a − 1)(2a + 1) resp. (5a + 1)(5a + 2); the general solution of f₁₁ = λ f(R²P) is

    A = x^(1/2):    B = k x^(5/2) + β₁ x^(1/2) + β₂ x^(−1/2),     λ = 12k,
    A = x^(−2/5):   B = k x^(8/5) + β₁ x^(−1/5) + β₂ x^(−2/5),    λ = −36k/5.

Put this B into E′. It is a sum of 12 (resp. 18) distinct powers of x with coefficients in ℚ[R, P, S, k, β₁, β₂], so
each coefficient vanishes along Γ. With t P − 1 (P = R′² ≠ 0) they generate the unit ideal over ℚ: Singular and sympy
agree. Concretely, for A = x^(1/2) the leading coefficient is 205k⁴ and, at k = 0, one class is P²; for A = x^(−2/5)
it is 704k⁴/125 and, at k = 0, P². So there is no solution. ∎

## 6. Strata, and the rank bound

The 12 ρ-functions have d_G ≥ 5 ({1, R, …, R⁴}) and Lemma L gives d_F + d_G ≤ 12 (#169 §3). For a power-law ρ-side R =
ρ^γ the exact d_G (number of distinct exponents) is

| γ | 2 | 1 | 2/3 | 1/2 | 3 |
|---|---|---|---|---|---|
| d_G | 5 | 7 | 8 | 10 | 11 |
| d_F ≤ 12 − d_G | 7 | 5 | 4 | 2 | 1 |

and for A = x^(1/2), x^(−2/5) the four functions f(S²), f(RS), f(P²), f(R²P) are distinct powers of x, so d_F ≥ 4. The
rank bound alone therefore leaves γ = 2, 1, 2/3 on these x-sides, and excludes the others; the argument of §5 (the
valuation table) is what decides them. The dichotomy of §3 classifies the strata by the transcendence degree of ℝ(R,
P, S) rather than by d_G: d_G = 5 is the stratum S, P polynomials in R (dim 1), the additive family (A′ = 0, S = ε(P + 2c²))
is dim 2, and every other stratum is one of the two.

## 7. Planted cases

Run first, through the same code (`plant`): (a) E′ at the additive jets (A = 1, B = c x) is (P + 2c²)² − S²
identically in (R, P, S): the additive family, S = ε(R′² + 2c²); (b) the σ-system at these jets (c = 3/10) has exactly
the solutions σ = ε(P + 2c²), ε = ±1 (Gröbner basis s₁, s₂, s₀ − 2c²s₃, s₃² − 1); (c) the perturbed X = c x + x²/10 at
x = 1 gives the unit ideal (rejected, exact); (d) the perturbed ρ-side R + ρ³/10 makes E′ a nonzero polynomial in (R′,
ρ), nonzero at three exact points, for both ε.

## 8. Checks and controls

7 checks and 16 controls, each control makes exactly its target check fail; two more controls are declared silent
(below). Seconds on a Raspberry Pi 5, one process at nice 10, run of record 1: `engine` 0.7, `plant` 0.2, `case_i`
36.9 (sympy 36 s of it, Singular 0.1 s), `case_ii_p` 0.6, `case_ii_x` 2.7, `strata` 0.0, `cross` 5.5: 47 s for the
checks. The whole run with the 16 + 2 control runs took 5 min 26 s and 70 MB peak resident (`/usr/bin/time -v`), exit
0 (raw `I182-rpi5/logs/run_01.*`). The criteria and the computed effect of every control were declared before the run
(raw `I182-rpi5/README.md` at aa109f7b; script frozen at `3851a58`).

| check | what it tests | control `--mutate=` | the control's change and computed effect |
|---|---|---|---|
| `engine` | E′ = E/a₁² has the 12 monomials and the typed f_k; v absorbed; compact form; gauge; reflection; E′ against 8D from derivatives (3 exact points) | `c-compact-sign`, `c-v-shift`, `c-engine-lap`, `c-gauge-pow`, `c-reflect` | U₃ = A³S − A′y; B → B − v; no u_ρ/ρ in the explicit u; κ³ for κ²; A′ → −A′ only: the matching item is False |
| `plant` | additive family, exact σ-system, perturbed X and R rejected | `c-plant-const`, `c-plant-xpert`, `c-pert-zero` | S = ε(P + c²); B″ = 1/5 in the planted jets; δ = 0: items (b), (b), (d) False |
| `case_i` | support, weights (1, 2), unit ideal over ℚ (Singular, sympy), proper without the A′ saturation, extra monomial RP | `c-case1-nosat`, `c-case1-weight` | saturation by A only: unit-ideal items False; weights (1, 1): six allowed σ-monomials, weight item False |
| `case_ii_p` | leading coefficients, strict dominance for γ < 0 and γ > 0, the cases γ < 2, γ > 2, the tie γ = 2 | `c-pole-lap`, `c-pole-expo` | S = R″ only: coefficient item False; exponent 2γ of P: five dominance items False |
| `case_ii_x` | f12 factorization, A = x^(1/2), x^(−2/5), indicial roots, f11 = λ f(R²P) on the family, classes are the unit ideal (Singular, sympy) | `c-x-exp`, `c-x-part` | A = x^(−1/5): f12 ≠ 0; particular solutions x³, x²: λ depends on x |
| `strata` | exact d_G of R = ρ^γ, d_F ≥ 4 for power-law A | `c-strata-s` | exponent γ − 1 for S: d_G = 7, 5, 9, 8, 11 |
| `cross` | nine explicit ρ-sides, Laurent-monomial classes, unit ideal | `c-cross-s` | S = R″ only: R = ρ has 5 classes, not d_G = 7 |

**Declared silent** (README §6; not counted): `c-case1-drop` (the R³ equation dropped: the other 8 equations are
already the unit ideal) and `c-x-part-scale` (2k in place of k is a reparametrization of k). A first form of
`c-x-part` was silent because `case_ii_x` took λ from the family; the check now requires λ constant, and the control
fires.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/sum_products_c.py --no-controls     # the 7 checks, about 50 s
    python3 notes/warp/sum_products_c.py --mutate=NAME     # one control
    python3 notes/warp/sum_products_c.py                   # the checks, then every control

## 9. What the code proves, and what is assumed

Exact identities (sympy, Singular over ℚ): E′ is E/a₁² with 12 monomials and the typed coefficients; v absorbed; the
compact form; the gauge and reflection identities; E′ against 8D from derivatives at three exact points; the planted
items (a) to (d); the supports used by the weight argument and its arithmetic; the unit ideals of §4 and §5 (Singular
and sympy agree; the 21-equation ideal for σ over all R^iP^j, i ≤ 3, j ≤ 1 is the unit ideal in the dev probe
`d10_wide_sigma` of the raw folder); the leading coefficients and the strict inequalities of the valuation table; the
factorization of f12 and the two identities for AA″ + A′², 2AA″ − 7A′²; the indicial polynomials, the family B with λ
= 12k resp. −36k/5, the classes of E′ on it; the exact d_G of the power-law ρ-sides and the cross-check by
Laurent-monomial classes.

By hand (these are the steps a reviewer should read): the Noetherian shrinking to a prime 𝔭 (§2); the principal-ideal
argument and the three cases of deg_S φ (§3); the passage from transcendence degree 1 to R algebraic over ℝ(ρ) (§3);
the weighted-degree argument for σ (§4); that an algebraic identity valid on an interval holds at every place of K,
and that Puiseux leading exponents add, so that a unique extremal exponent forces its coefficient to vanish (§5); the
independence of distinct powers of x used for the classes; the reductions by translation, reflection and the gauge κ,
which put A = κ x^s into A = x^s with R, P, S rescaled.

Assumed: #65's lemma (D = 0 is the algebraic stage), the formula for D as typed (shared with #80, #160, #169), real C²
functions on a box in (x, ρ), ρ > 0, sympy 1.14.0, Singular 4.4.1. Not tested: complex solutions, regularity below C²,
boxes that touch ρ = 0. `cross` shares E′ with the proof and nothing else.

## 10. What `sum_products.md` and the warp notes should now say

Proposed, not applied. For `sum_products.md`'s Answer table, replace the row "W_xW_ρ ≠ 0 otherwise: (b) …, (c) …, (d)
…" by two rows: "(c) α ≠ 0, δ ≡ 0 (R₂ = 1): no solution, every v and every B (D = 0 forces A′ ≡ 0 or R′ ≡ 0) (#182,
*proved*)" and "(b) α ≡ 0, δ ≠ 0 and (d) both ≠ 0, in particular the x-sides with constant coefficients and complex
exponents or a double root: not decided" (the x-sides with constant coefficients are #181). In §6, "Open: (b), (c),
(d)" becomes "Open: (b), (d)"; recommended task (ii) is done by #182, and the method (the transcendence degree of ℝ(R,
P, S) and the valuation table at a pole) is the candidate for (b). For `det_classify.md`'s Answer table, the row for
sums of two products gets "with R₂ = 1: no solution (#182, *proved*)"; for `two_scalars.md`'s "Not covered" bullet on
separable shifts, "sums of two separable products with R₂ = 1 are decided (no solution); the others remain". The
remark in `mult_classify.md` that the multiplicative case is decided stays; its theorems are the B = κA subcase of
Theorem C here, reached by a different route.

Follow-ups: (b) by the same split on the x-jets (A, A′, A″); (d); an independent re-derivation of the hand steps of §9
(the coordinator's `ind182`); Lean statements (#135) for the weight lemma and the valuation table.
