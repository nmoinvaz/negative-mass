# Independent review of #346's two by-hand existence arguments (#459)

December 2026, issue [#459](https://github.com/nmoinvaz/negative-mass/issues/459), reviewing [`conical_classes.md`](conical_classes.md) (#346).
Script [`review_conical_classes459.py`](review_conical_classes459.py), stdout of record
[`review_conical_classes459_output.txt`](review_conical_classes459_output.txt). Raw logs: `negative-mass-raw/I459-negative-mass-sprite4/`.
The reviewer wrote none of #346. Status words as in AGENTS.md. Nothing here is certified.

## Answer

**Both by-hand arguments hold as written; their Jacobians, eigenvalues and smoothness were re-derived and agree.** The one thing the
note does not say is that the two eigenvalues −1 of class 1 form a Jordan block, so the approach to the balance has a (ln T)/T term,
not only a 1/T term. That changes how the note describes the tail, not the existence argument.

| claim of #346 | result of this review | status |
|---|---|---|
| exact branch II in (φ, π, ρ = 1/T) is smooth near (3/2, 3/4, 0) | B/r¹⁰ (F = φr, P = πr³, Q = qr⁵, r² = ρ) is −q² + 2φπ³ + ρ(φ²q² + 2φπ²q + 2π⁴), exact and linear in ρ; at the point G_q = −9/4 ≠ 0 and the radicand of the quadratic formula is 81/64 > 0; the closed form q = (φπ²ρ + √R)/(1 − φ²ρ) is analytic in ρ through 0 | **checked symbolically** |
| the radicand of D is positive there | D = r¹⁰R with R(3/2, 3/4, 0) = 81/64. D itself is 0 at ρ = 0 (F, P → 0), so "positive" means R, the radicand in the scaled variables | **checked symbolically** |
| Jacobian eigenvalues (3/4, −1, −1) | J = [[1/2, −1, 0], [−3/8, −3/4, −153/64], [0, 0, −1]], characteristic polynomial (λ − 3/4)(λ + 1)²; same matrix from implicit differentiation, from the closed form, and (to 1e-19) from a finite difference of the printed √D formula | **checked symbolically**; a finite-difference cross-check is **numerical evidence** |
| stable manifold is 2-dimensional and is the one orbit up to the shift of T | 2 stable and 1 unstable eigenvalue; the stable tangent plane (generalized −1 eigenspace) contains a vector with ρ ≠ 0, so it is transverse to ρ = 0; the +3/4 eigenvector (−4, 1, 0) lies in ρ = 0. Dimension count: 2 = 1 (the T-shift) + 1 (one orbit) | dimension count **proved** (by hand, re-read); the stable manifold theorem itself is cited |
| (u, ε) at (−2/5, 0): eigenvalues (1/2, 4/5) | v = Q/F; G = (1 − ε)v² + 2u²v + 2u³ + 2u⁴; fixed points u = −2/5 and u = 0 (ε = 0, v = u²); J = [[1/2, 1/25], [0, 4/5]] from implicit differentiation, from the closed form, and (to 2e-20) from a finite difference of the printed √D formula with sr = −1 | **checked symbolically** |
| radicand positive, smooth | D = F⁶R₂ with R₂(−2/5, 0) = 64/625 > 0; G_v = 16/25 ≠ 0; the root with v = 4/25 is the branch through the fixed point | **checked symbolically** |
| open set of orbits | both eigenvalues > 0 and the field is analytic in a full neighborhood of (−2/5, 0): a node, a sink as t → −∞; F = ε^(−1/2) ~ η^(−2/5), c = ε₀^(−1/2) free | **proved** (by hand, re-read) |

## 1. What was read, what is shared

Read before deriving: `AGENTS.md` and `conical_classes.md` (#346). Not opened until the result of this review was written and the
by-hand matrices were fixed in the script: `conical_classes.py`, `conical_classes_output.txt`, `conical_eta0*`.
**Shared with #346:** the polynomial B(F, P, Q) = (F² − 1)Q² + 2FP²Q + 2FP³ + 2P⁴, and the printed text of D and of
Q = (FP² + sr√D)/(1 − F²), used only to compare (check `c1.smooth`, `c2.smooth`) and as the formula of the finite-difference
cross-check (`c1.num`, `c2.num`). The scalings, the vector fields and the Jacobians are derived here from B.
Not shared: how B was obtained from N (#185); this review takes B as given.

## 2. Class 1, derived

t = ln η, T = −t, σ = ln T, ρ = 1/T = e^(−σ). With F = φT^(−1/2), P = πT^(−3/2), Q = qT^(−5/2), F_t = P and P_t = Q give

φ_σ = φ/2 − π, π_σ = 3π/2 − q, ρ_σ = −ρ,

with q the root of G(φ, π, q, ρ) = −q² + 2φπ³ + ρ(φ²q² + 2φπ²q + 2π⁴) = 0 that is +√(2φπ³) at ρ = 0 (Q > 0, sr = +1).
Fixed point at ρ = 0: φ = 2π and 3π/2 = q give 4π⁴ = 9π²/4, so π = 3/4, φ = 3/2, q = 9/8 (the only positive solution).

Implicit derivatives at the point (G_q = −9/4): q_φ = π³/q = 3/8, q_π = 3φπ²/q = 9/4, q_ρ = −G_ρ/G_q = (1377/256)(4/9) = 153/64. So

J = [[1/2, −1, 0], [−3/8, 3/2 − 9/4, −153/64], [0, 0, −1]].

The ρ row decouples, so the eigenvalues are −1 and those of the 2 × 2 block (trace −1/4, determinant −3/4): 3/4 and −1.
Both the radicand 81/64 and G_q ≠ 0 are needed for smoothness: G_q ≠ 0 gives an analytic q(φ, π, ρ) by the implicit function theorem, and
the radicand shows the same through the closed form.

## 3. Class 2, derived

u = P/F, ε = F^(−2), v = Q/F: B/F⁴ = (1 − ε)v² + 2u²v + 2u³ + 2u⁴, u_t = v − u², ε_t = −2uε.
At ε = 0, v = u² gives 5u⁴ + 2u³ = 0, so u = −2/5 (the root u = 0 is not the class), v = 4/25. Implicit derivatives (G_v = 2v + 2u² = 16/25):
v_u = −(4uv + 6u² + 8u³)/G_v = −3/10 and v_ε = v²/G_v = 1/25. So J = [[v_u − 2u, v_ε], [0, −2u]] = [[1/2, 1/25], [0, 4/5]].
Because ε = 0 is invariant the matrix is triangular and the off-diagonal 1/25 does not enter the eigenvalues. F > 0 uses sr = −1 (v = (√R₂ − u²)/(1 − ε)
= 4/25 at ε = 0); the mirror F → −F, P → −P, Q → −Q leaves B unchanged. The mirror claim was done by hand, not by the script.

## 4. Where this review adds to or differs from #346's text

1. **Jordan block.** The eigenvalue −1 of class 1 has algebraic multiplicity 2 and rank(J + I) = 2, because q_ρ = 153/64 ≠ 0.
   The note lists (3/4, −1, −1) without saying so. On the stable manifold ρ = e^(−σ) forces the block at resonance, so
   φ − 3/2 = (a + bσ)e^(−σ) with b = −153/112 = −1.3661 (exact), where a depends on the shift of T. The −1.3661 was checked on an orbit integrated
   backward in σ from T = 10⁹ (the stable manifold is attracting backward): slopes of T(φ − 3/2) per unit σ −1.37629 and −1.36673 between T = 10⁴, 10⁵, 10⁶.
2. **The tail is not 1/T.** #346 §2 says the deviation "shrinks by a factor of 10 per decade" and attributes the 1/T term to the T-translation, leaving the other
   O(1/T) terms uncomputed. By item 1 the leading term is (−0.9107 ln T + a′)/T for the F ratio. The printed ratios agree: for F₀ = 0.5 the
   deviations 1.91e-3, 4.0e-4, 6e-5 at T = 10³, 10⁴, 10⁵ fall by factors 4.8 and 6.7 per decade, and T(ratio − 1) has slope −0.908 per unit σ between 10³ and 10⁴ against −0.9107 predicted
   (printed 5 digits give ±0.03). This does not touch existence or the proximity of the orbits to the balance; it corrects a description. The graph of #346 in the raw folder was not read.
3. **"Radicand of D positive".** In unscaled variables D → 0 at both fixed points. The positive quantities are R = 81/64 (class 1) and R₂ = 64/625 (class 2) in D = r¹⁰R and D = F⁶R₂.
4. **Transversality** of the stable manifold to ρ = 0 is needed for "the one orbit up to the shift of T"; the note does not state it. It holds here (§5, `c1.stable`).
5. **Not reviewed:** the application of the stable manifold theorem is taken as the standard statement (C¹ field, hyperbolic point); the F < 0 mirror;
   that the (F, P) orbits so found are those #346 integrated numerically; B itself.

Comparison with #346's code, after the above was written (`conical_classes.py --only=symbolic --no-controls`, exit 0): it prints class 1 fixed point (3/2, 3/4) with
2 × 2 eigenvalues [−1, 3/4], class 2 u* = −2/5, slope of u_t 1/2, ε_t rate 4/5, p = 2/5. These agree with this review. Its code does not contain the 3-dimensional system, the third −1, the 1/25 entry or the radicands; those are only in this review.

## 5. Checks and controls

Seventeen checks, one run of record (`cd notes/warp && python -I review_conical_classes459.py`; see the output file; about 3 s, exit 0). Each has a `--mutate=` that changes one input of that check only; each was run once and exited 1 on its target and on no other check (`--controls` repeats all seventeen, exit 0).

| check | claim | `--mutate=` | change | fires |
|---|---|---|---|---|
| `c1.scaling` | B/r¹⁰ = −q² + 2φπ³ + ρ(…) | `c1.scaling` | (F² − 2)Q² | yes |
| `c1.field` | φ_σ, π_σ | `c1.field` | F = φT^(−1/3) | yes |
| `c1.fixed` | fixed point (3/2, 3/4, 9/8) | `c1.fixed` | 3FP³ | yes |
| `c1.smooth` | R = 81/64 > 0, G_q ≠ 0, D printed = disc/4 | `c1.smooth` | −2FP³ | yes |
| `c1.jac` | the 3 × 3 matrix, two paths | `c1.jac` | 3FP²Q | yes |
| `c1.eig` | (3/4, −1, −1) | `c1.eig` | ρ_σ = −2ρ | yes |
| `c1.stable` | 2 stable, 1 unstable, transverse, Jordan | `c1.stable` | ρ_σ = +ρ | yes |
| `c1.tail` | coefficient −153/112 of σ/T, own integration | `c1.tail` | 3P⁴ in the prediction | yes |
| `c1.table` | slope −0.9107 against the printed F ratios | `c1.table` | 6P⁴ in the prediction | yes |
| `c1.num` | finite-difference Jacobian of the printed √D field | `c1.num` | 3 in the printed D | yes |
| `c2.scaling` | B/F⁴ = (1 − ε)v² + … | `c2.scaling` | 3FP²Q | yes |
| `c2.field` | u_t = v − u², ε_t = −2uε | `c2.field` | Q = vF² | yes |
| `c2.fixed` | u = −2/5, v = 4/25 | `c2.fixed` | 3FP²Q | yes |
| `c2.smooth` | R₂ = 64/625 > 0, G_v = 16/25 ≠ 0 | `c2.smooth` | −2FP³ | yes |
| `c2.jac` | [[1/2, 1/25], [0, 4/5]], two paths | `c2.jac` | (F² − 2)Q² | yes |
| `c2.eig` | (1/2, 4/5), exponent 2/5 | `c2.eig` | ε = F^(−3) | yes |
| `c2.num` | finite-difference Jacobian of the printed √D field | `c2.num` | 3 in the printed D | yes |

Two controls were adjusted during development, recorded in the raw logs: `c1.table` with 3P⁴ **survived** (it moves the predicted slope by 0.053, under the declared tolerance 0.1, which is also the resolution of five printed digits), so the mutation was enlarged to 6P⁴ (shift 0.21) and the tolerance was not changed;
and the first versions of `c1.scaling` and `c2.scaling` also failed `c1.jac`, `c1.tail` and `c2.jac` because the closed-form path read the mutated inputs, so that path now reads the unmutated inputs.

Assumed: B as printed in #346; the stable manifold theorem, and that every orbit near a hyperbolic sink of a C¹ field converges to it. Not covered: whether the classes occur in the full N = 0 (#346 says the same), F < 0, periodic or oscillating approaches.
