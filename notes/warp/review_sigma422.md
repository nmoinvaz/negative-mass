# Independent review of #422: the sign of Σ on N = 0 and its tangential zero

December 2026, issue [#581](https://github.com/nmoinvaz/negative-mass/issues/581), a review of [`sigma_sign422.md`](sigma_sign422.md) (#422). Script
[`review_sigma422.py`](review_sigma422.py), its stdout [`review_sigma422_output.txt`](review_sigma422_output.txt). The reviewer had not seen the work. The
script does not import or read `sigma_sign422.py`, `conical_degeneration.py` or `conical_closure.py`. It takes only the definitions from the notes
(the metric, N = 8 det R₃, Σ = 4hS₁₁) and rederives everything else in its own sympy and numpy code. `det_classify.conical_N()` is imported once as a
comparison target for N, as #172 does.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**.

## Answer

**No error and no gap in the logic of Theorem 1, Lemma A, the zero surfaces Z₁ and Z₂, or Theorem 2.** Every step is confirmed. Both identities and
the two sum-of-squares identities were rederived with residual exactly 0 from an own Ricci tensor, and the inference from them to Σ ≤ 0 holds as
written. What the review found is smaller:

1. Three discrepancies in wording and notation, none of which changes a conclusion (§4).
2. Eleven hypotheses the proofs use that §6 of the note does not list (§3). None is false. Each is either an immediate consequence of a listed one or
   a numerical input that the note already labels as such, except two that deserve a sentence in §6: Σ must be real-analytic along J for "zero of even
   order", and the existence of η_z on a side rests on the form of the F → 0 end, which is **numerical evidence** (#374), so "once on each of the 90
   F → 0 sides" in the proposed text of #374 is **proved** only as "if the end is an F → 0 end".
3. One observation that bears on the note's open item (4): on N = 0, S₀₁² = S₀₀S₁₁, so the null covectors stay finite where S₁₁ has an even zero
   (§5). A pole of S at η_z is therefore not forced. This is a remark, not a proof that S is finite.

The review's own numerical checks agree with the note: on 16 member-sides continued by own code from the series, class P and B have Σ < 0 with
margin max Σ/scale between −0.53 and −0.14, class A has exactly one zero of φ₂, Σ/scale there is below 3e-16 in absolute value, Σ has a zero of order 2
(Σ at η_z(1 ± d) falls by a factor 100 per factor 10 in d), and a random sample of real roots of N = 0 has no point with Σ/scale above roundoff.

| question | answer | status |
|---|---|---|
| (I1), (I2), ℓ₂ − (η² + 1)ℓ₁ = 2η²pF | confirmed, residual exactly 0, from Σ and N of an own Ricci tensor | **checked symbolically** (`derive`, `ident`) |
| the two squares, the change of variables, N linear in F² | confirmed | **checked symbolically** (`ineq`) |
| Theorem 1: Σ ≤ 0 on N = 0, η ≠ 0 | confirmed, every step | **proved** (the note's proof, re-read line by line); inference step tested on 600000 points; sampled at 739548 real roots, max Σ/scale +5.3e-13, roundoff (**numerical evidence**) |
| Proposition: Σ = 0 exactly on Z₁ ∪ Z₂ | confirmed | **proved**; surfaces **checked symbolically** (`zeros`) |
| Lemma A, B, C | confirmed | **proved**; coefficients **checked symbolically** (`zeros`, `lead0`) |
| Theorem 2 (i), (ii), (iii) | confirmed | **proved**; continued by own code on 16 member-sides, two routes on class A (**numerical evidence**) |
| hypotheses not listed in §6 | 11 named (§3) | — |
| discrepancies | 3, all wording or notation (§4) | — |

## 1. What was rederived, and how

The metric ds² = −dt² + (dx + u dt)² + dρ² + ρ²dφ² with u = F(x/ρ). `derive` computes its Ricci tensor from the Christoffel symbols (own code), the frame
block R₃ in the coframe (dt, dx + u dt, dρ), checks R(e_φ, ·) = 0, and substitutes the jets of u = F(x/ρ) at ρ = 1 (checked against sympy's derivatives of two
test functions). N = 8 det R₃ and Σ = 4hS₁₁ (S₁₁ = R₃,₁₁ − R₃,₁₂²/h, h = R₃,₂₂) equal, as polynomials, the block printed in #172, the polynomial printed in
#374 §1, #185's η⁴N = N₀ + η²N₂ + η⁴N₄ and `det_classify.conical_N`. Everything below uses p = ηF′, q = η²F″ + ηF′ and the same names as the note.

## 2. Step by step

| # | step in the note | verdict | what was done |
|---|---|---|---|
| 1 | (I1) η²Σ = −(Fq + p²)² − p³(2F + p(1 + η²)) | confirmed | expanded residual 0 (`ident`) |
| 2 | (I2) η²Σℓ₁ + q²ℓ₂ = −η⁴N | confirmed | expanded residual 0 (`ident`) |
| 3 | ℓ₂ = (η² + 1)ℓ₁ + 2η²pF | confirmed | exact |
| 4 | η²Σ = −F⁴Q, ℓ₁ = F²L₁, ℓ₂ = F²L₂, η⁴N = F⁴(F²L₁Q − (τ − s²)²L₂); N = 0 linear in F² | confirmed | exact; powers of F in η⁴N are 4 and 6 only (`ineq`) |
| 5 | square 1: (Ea² + 2a)² − 4D = a²[((E + 2)a − 2)² + 8Ea] | confirmed | exact; both factors are ≥ 0 for E > 0, a > 0 |
| 6 | square 2: ((E + 1)Ea² + 2a)² − 4(E + 1)²D = a²((E + 1)(E + 2)a − 2)² | confirmed | exact |
| 7 | Theorem 1, case pF ≥ 0: p³(2F + p(1 + η²)) = 2p²(pF) + p⁴(1 + η²) ≥ 0, so Σ ≤ 0 | confirmed | covers F = 0 and p = 0 as well (pF = 0), so the case F = 0 of the change of variables never arises in the second case |
| 8 | case pF < 0, Σ > 0 ⇒ Q < 0 ⇒ τ² < D, D > 0 | confirmed | Q at s = −a is τ² − D (exact); η²Σ = −F⁴Q needs F ≠ 0, which pF < 0 gives |
| 9 | L₁ > 0 and L₂ > 0 from the squares | confirmed | the chain Ea² + 2a ≥ 2√D > 2|τ| is valid because Ea² + 2a > 0; 600000 random points of the lens Q < 0, 200000 of them within 1e-4 .. 1e-1 of the touch point P₂, have L₁, L₂ > 0 (`lens`) |
| 10 | contradiction with (I2) | confirmed | η²Σℓ₁ > 0 already, q²ℓ₂ ≥ 0, and −η⁴N = 0 |
| 11 | Proposition, pF > 0 ⇒ Σ < 0 | confirmed | p⁴(1 + η²) > 0 for p ≠ 0 |
| 12 | Z₁: Q = 0 and q = 0 ⇒ a = 2/(E + 2) | confirmed | a⁴ = D gives a = 2 − (E + 1)a |
| 13 | Z₂: ℓ₂ = 0 ⇒ equality in both bounds ⇒ τ = −√D and (E + 1)(E + 2)a = 2; q/F = −4/((E + 1)²(E + 2)) | confirmed | exact (`zeros`); M and Σ vanish on both surfaces for every (η, F) |
| 14 | N_q = 64F⁵/(η² + 2)³ on Z₁, −32F³(F²η² + η² + 2)/((η² + 1)³(η² + 2)³) on Z₂, nonzero | confirmed, notation | these are ∂(η⁴N)/∂q. ∂N/∂q is smaller by η⁴ (§4). Nonzero either way |
| 15 | points with F′ = 0 have Σ = −(FF″η)²; F = 0, F′ ≠ 0 has η²Σ = −p⁴(η² + 2) | confirmed | exact |
| 16 | Lemma A: N(F′ = 0) = a₃F″³, N_F″ = 3a₃F″², a₃ = 2Fη²(F² − η² − 1) | confirmed | exact. The proof is correct, and its content is that J, defined with N_F″ ≠ 0, has no interior zero of F′ |
| 17 | Lemma B: η⁴N(q = 0) = p⁴((η² + 2)²p² − 4F²) | confirmed | exact (the factored form is M(q = 0)) |
| 18 | Lemma B: θq = −4F(η² + 1)/(η² + 2)² on Z₁ | confirmed | implicit differentiation of η⁴N = 0, exact |
| 19 | Lemma C: a₃, ℓ₁, ℓ₂, q, φ₂(0) | confirmed | own series solution of N = 0 order by order: a₂ = −g²/(2f) (F″(0) = −g²/f), a₃ as in the note, a₄ does not enter ℓ₁ at η³ (`lead0`) |
| 20 | symmetries (F, g) → (−F, −g), (η, g) → (−η, −g); s, ℓ₁, φ₂ invariant, q changes sign with F | confirmed | N(−F, −F′, −F″) = N, N(−η, −F′) = N, Σ the same, s and ℓ₁ invariant (`symm`). q is invariant under the mirror, as the note says |
| 21 | Theorem 2 (i): g > 0 ⇒ pF > 0 ⇒ Σ < 0 | confirmed | uses Lemma A for the sign of F′ on J |
| 22 | Step 1: q < 0 on J₀ | confirmed | the first-zero argument needs q ∈ C¹, q′ = θq/η, and Lemma B with p < 0 < F. All three hold |
| 23 | Step 2: ℓ₁ ≠ 0 on J₀ | confirmed | if ℓ₁ = 0 then q²ℓ₂ = 0, ℓ₂ = 0 by Step 1, and 2η²pF = 0 is false |
| 24 | Step 3, class B: Σ < 0 | confirmed | ℓ₁ < 0 and ℓ₂ < 0 |
| 25 | Step 3, class A: zeros of Σ are zeros of φ₂, and conversely | confirmed | the converse uses L₂(s₂) = 2(E + 1)(τ + √D(s₂)), √D(s₂) = 4/((E + 1)(E + 2)²), s₂² = √D(s₂)/(E + 1) (all exact), and Q ≥ 0, L₂ ≥ 0, q < 0 together force τ = −√D(s₂) |
| 26 | θφ₂ = −4(2η⁴ + 4η² + 3)/((η² + 1)²(η² + 2)²) on Z₂ | confirmed | exact |
| 27 | at most one zero, simple downward crossing; η_z exists iff φ₂ < 0 somewhere on J₀ | confirmed | zero ⇒ on Z₂ ⇒ θφ₂ < 0, so two zeros would need an upward crossing between them. φ₂(0⁺) = 1 |
| 28 | Σ has a zero of even order at η_z | confirmed | Σ is real-analytic on J (unlisted hypothesis U1), not identically 0, and ≤ 0 on both sides |
| 29 | η_z exists before every F → 0 end | confirmed given the end | ηF′/F → −∞ at an F → 0 end with η* > 0. That the end is F → 0 is #374's **numerical evidence** (unlisted hypothesis U6) |

## 3. Hypotheses the proofs use that the note does not list

None of these is false on the data. They are named so §6 can list them.

| id | where used | hypothesis |
|---|---|---|
| U1 | Theorem 2 (iii), "zero of even order" | Σ(η) is real-analytic along J and not identically zero. True: F is real-analytic on J, Σ is a polynomial in (η, F, F′, F″), and Σ < 0 near 0⁺ |
| U2 | Theorem 1, Proposition | η, F, F′, F″ are real, and η ≠ 0. At η = 0, Σ = −F²F′² ≤ 0 directly, so the exclusion only comes from the division by η² |
| U3 | Theorem 1 ⇒ "w² ≥ 0, the null pair is never complex" | h ≠ 0 (F′ ≠ 0 and η ≠ 0), the decomposition R₃ = hL₂L₂ᵀ + S₁₁L₁L₁ᵀ on D = 0 of #172, and S₁₁ ≠ 0 for L₁ to exist. At S₁₁ = 0 the pair is the degenerate w = 0 (§5) |
| U4 | Step 1 | η > 0 (θ = η d/dη has the sign of d/dη). The η < 0 sides are reduced by the mirror, which also needs the mirror of a member to be a member with the mirrored J |
| U5 | Step 1, Lemma B | N_q ≠ 0 on Z₁, so that θq is determined. It is on J anyway (N_F″ ≠ 0), and the note computes it on Z₁ |
| U6 | Theorem 2 (iii), existence of η_z on the 90 sides | the end of J⁺ is an F → 0 end with η* ∈ (0, ∞) and ηF′/F → −∞. This is #374's classification of the ends (numerical evidence); Theorem 2 gives the test on any end |
| U7 | Lemma C, class assignment | F(0) = f ∉ {0, ±1}, F′(0) = g ≠ 0. Listed in the first paragraph of §3, not in §6 |
| U8 | Theorem 2 (ii), (iii) | J₀ = J⁺ ∩ {F > 0} is an interval (0, η₀): F is strictly decreasing there (Lemma A and g < 0). With F > 0 on J₀ the variables s, τ are defined |
| U9 | Theorem 2 (iii), converse | Σ ≤ 0 on N = 0 (Theorem 1) holds at the point where φ₂ = 0, so Q ≥ 0 and, with ℓ₁ > 0, L₂ ≥ 0. Theorem 2's use of Theorem 1 is not circular, but Theorem 1 is applied pointwise |
| U10 | Answer, "Σ vanishes on J only at the zero of φ₂ on a side with F(0)F′(0)η < 0 near 0 and |F(0)| < 1" | the two sides of one member are different normalized sides: for (f, g) with 0 < f < 1, g < 0 the η > 0 side is class A and the η < 0 side is class P. |
| U11 | the setting | static shift u(x, ρ) of the metric above, flat 2-sphere factor (axisymmetry about the x axis), the frame block of #65/#172. `derive` checks the block for u = F(x/ρ), so this is rederived here, but it is a hypothesis of the proofs |

## 4. Discrepancies

1. **Notation, N_q (step 14).** §2 quotes N_q = 64F⁵/(η² + 2)³ on Z₁ and −32F³(F²η² + η² + 2)/((η² + 1)³(η² + 2)³) on Z₂ for "N". Those are ∂(η⁴N)/∂q in
   (η, F, p, q). With N the jets' polynomial (#374's `NCON`, the N of (I2)) they are divided by η⁴: 64F⁵/(η⁴(η² + 2)³) on Z₁. Nonzero either way. Fix the
   wording.
2. **§6 item (4)** says S may have a pole of even order at η_z. §5 below shows the null covectors are finite there. This is a refinement, not a correction.
3. **Wording of the proposed #374 text (§7, items 1 and 2).** "S₁₁ = 0 occurs … once on each of the 90 F → 0 sides … (**proved**)" is **proved** for the
   classes P and B (never) and for class A as "iff φ₂ < 0 somewhere". The 90 are the sides whose end is F → 0, which is #374's **numerical evidence**.
   Item 2 already says this ("**proved** for the class, located on the 90 sides by two routes"). Item 1 does not.

Also confirmed, not a discrepancy: the failure of `members_A` that §4 of the note reports (the argmax of Σ/scale is not at the zero of φ₂ within 1e-8 on the
flattest sides). Near a double zero Σ/scale ≈ −C(η − η_z)² + O(10⁻¹⁶), so the argmax is only determined to about (10⁻¹⁶/C)^½. The review's own
grid maxima on class A are −1.4e-9 to −9.1e-9 (not at η_z), while Σ/scale at the located η_z is ≤ 3e-16 in absolute value. The note's bar asked for
more than the data determine. The mathematical claim does not depend on it.

## 5. The null covectors at η_z (an addition, not part of the acceptance list)

`pole` checks exactly: D = h(S₀₀S₁₁ − S₀₁²). On N = 0, S₀₁² = S₀₀S₁₁. The covector k = u_ρ(L₂ + wL₁) has the component (wL₁)₀ = w S₀₁/S₁₁ = −S₀₁/(hw)
with w² = −S₁₁/h, so (wL₁)₀² = S₀₁²/(−hS₁₁) = −S₀₀/h on N = 0 (checked exactly, `pole`). At a point where S₁₁ has an even zero and S₀₀ is finite, (wL₁)₀ stays
finite, and k, m = L₂ ± wL₁ do not blow up. The pole of L₁ is cancelled by the zero of w. This does not prove that S = O₊ + O₋ is finite at η_z, which also needs the
derivatives, but it removes the reason to expect a pole. The note's one tested side, (0.5, −1) with S finite to 40 digits, is consistent. Recommended: check
the other 89 sides, or prove that k is real-analytic at η_z when S₀₀(η_z) ≠ 0.

## 6. Numerical checks of the review

**Sample of Σ ≤ 0 on N = 0 (own root finder).** Random (η, F, F′) with |η| and |F| in [10⁻², 10²], |F′| in [10⁻³, 10³], random signs; the real roots F″ of the
cubic N = 0 by numpy roots, polished by Newton, kept when |N|/scale ≤ 1e-12. Two more batches put F′ within relative 10⁻⁶ .. 10⁻¹ of the value p = −2F/((η² + 1)(η² + 2)) of Z₂ (or the
p of Z₁), where a root lies near the surface. Σ/scale is Σ over the sum of the absolute values of its monomials.

| batch | draws | real roots | max Σ/scale | roots above −1e-3 |
|---|---|---|---|---|
| wide | 200000 | 471372 | −2.7e-14 | not counted |
| F′ near Z₂ | 50000 | 124502 | +5.3e-13 | 95299 |
| F′ near Z₁ | 50000 | 143674 | +1.4e-16 | not counted |

The bar was 1e-9. The positive values are at points that lie on Z₂ or Z₁ to within the acceptance of the root polish (|N|/scale ≤ 1e-12), where Σ = 0 exactly: roundoff of that size is expected, not a violation.

The test can fail: at 20000 random jets off N = 0, Σ > 0 at 549 of 20000. Its control `samp-n` (N with 3 for 2 on F³F″³η²) fires.

**Own continuation of N = 0 from the series** (16 member-sides: f ∈ {±0.3 … ±3}, both signs of g, η > 0 and η < 0). The start is the own series through η⁴ at η = ±2e-3.
Route 1 integrates (F, F′, F″) with F‴ = −(N_η + F′N_F + F″N_F′)/N_F″ and a Newton projection of F″ onto N = 0 at every evaluation (DOP853, rtol 1e-13). Route 2
integrates (F, F′) with F″ the real root of the cubic nearest the previous one, which is valid only until a fold, and is used on class A only.

| side | class | end η | η_z | Σ/scale at η_z | max Σ/scale elsewhere |
|---|---|---|---|---|---|
| (0.5, −1), η > 0 | A | 0.251393 | 0.1654753361 | 0 to 4e-17 | −4.1e-9 (grid) |
| (0.3, −0.2) | A | 0.779956 | 0.4701274651 | −5.5e-17 | −1.4e-9 |
| (0.9, −3) | A | 0.150407 | 0.0998063829 | 4.2e-17 | −7.4e-9 |
| (0.5, −0.05) | A | 5.01771 | 1.6429855576 | −2.2e-16 | −6.5e-9 |
| (0.7, −0.5) | A | 0.730028 | 0.4445438836 | 3.3e-17 | −9.1e-9 |
| (−0.5, 1), η > 0 | A | 0.251393 | 0.1654753361 | 0 | −4.1e-9 |
| (0.5, 1), η < 0 | A | −0.251393 | −0.1654753361 | 0 | −4.1e-9 |
| (−0.5, −1), η < 0 | A | −0.251393 | −0.1654753361 | 0 | −4.1e-9 |
| (2, −1) | B | 0.527635 | 0.4644 (φ₂ = 0, Σ/scale −0.45) | — | −0.334 |
| (1.5, −5) | B | 0.0653844 | 0.06286 (Σ/scale −0.72) | — | −0.398 |
| (3, −0.3) | B | 1.80318 | 1.2438 (Σ/scale −0.54) | — | −0.531 |
| (−2, 1), η > 0; (2, 1), η < 0 | B | ±0.527635 | ±0.4644 | — | −0.334 |
| (0.5, 1) | P | 0.133395 | none | — | −0.449 |
| (2, 1) | P | 40 | none | — | −0.141 |
| (0.8, 0.1) | P | 0.285052 | none | — | −0.199 |

The same sides under F → −F or η → −η give the same η_z and margins to the digits printed, so the symmetries of §3 hold on the flows. On every class A and B side q·sign F(0) < 0
and ℓ₁ has the sign 2fg/(f² − 1) (+ on A, − on B), on all samples with |η| > 10⁻² and |F| > 10⁻² f. Class B has a zero of φ₂ with Σ/scale far from 0, as the note says. The
order of the zero: for (0.5, −1), Σ at η_z(1 ± 10⁻⁴) is −2.066e-8 and −2.064e-8, the note's −2.07e-8; the ratios of successive |Σ| at d = 10⁻², 10⁻³, 10⁻⁴ are 103.5, 100.3, so
the zero has order 2 (the same on the other four class A sides: 99 to 104). Route 2 gives the same η_z on all class A sides to 1e-8 relative. The identity Σ = −q²ℓ₂/(η²ℓ₁) holds
to 3.2e-39 at 50 digits at the worst state of each side. In double it is 2e-8 to 3e-8 near the F → 0 ends (4.8e-4 on (0.5, −0.05), whose flow stalls at F = 0.097),
and does not change with a tighter tolerance: float cancellation, not integration error.

**A trap found on the way.** Route 2 on (1.5, −5), class B, jumps to another root of the cubic near η = 0.034 (two real roots 15 apart, one moving by 10 per step) and then
reports a sign change of ℓ₁ at η = 0.0654. That is a tracking error: route 1, which chooses no root, has ℓ₁ < 0 up to the end (F² − η² − 1 → 0, F′ → −3e6). A root-tracking
continuation needs a step bound against this. Route 2 also steps through folds (class P) and is not used there.

## 7. Controls

Each control changes one input, runs the same checks, and exits 1. All 12 exit 1.

| control `--mutate=` | the change | failing checks | exit |
|---|---|---|---|
| `der-ricci` | the Ricci contraction without Γ^a_cd Γ^d_ab | `derive` (N differs from the printed N by 4F³F′⁵η + 2F³F′⁴F″η² + …) | 1 |
| `id-i1` | (I1) with p³(2F + p) | `ident` (residual −η²p⁴) | 1 |
| `id-l2` | ℓ₂ with (η² + 2) | `ident` ((I2) leaves 4 terms) | 1 |
| `ineq-sq` | second square with (E + 1)(E + 3) | `ineq` | 1 |
| `lens-l2` | L₂ with +2s | `lens` (L₂ ≤ 0 at 449465 of 800000 points) | 1 |
| `zeros-q` | Z₂'s q with (E + 1)³ | `zeros` (4 of 16 identities fail: N and Σ on Z₂, N_q on Z₂, θφ₂) | 1 |
| `lead-a3` | a₃ with 4f²g² | `lead0` | 1 |
| `symm-eta` | mirror without F′ → −F′ | `symm` (N not ±N, Σ not invariant) | 1 |
| `pole-id` | D/h = S₀₀S₁₁ + S₀₁² | `pole` | 1 |
| `samp-n` | N with 3 for 2 on F³F″³η² | `sample_n0` (max Σ/scale +7.0e-2, 43762 roots) | 1 |
| `flow-sig` | Σ with 1 for 2 on the term 2F′²η²FF″ | `members`, `members_roots`, and also `sample_n0` (max +1.0e-1), because the sampler shares the Σ function | 1 |
| `flow-phi2` | φ₂ with (E + 1)(E + 3) | `members`, `members_roots` | 1 |

Eleven controls fail only their target. `flow-sig` fails one more check than its target, for the reason given. The controls ran with `--nsamp=20000`.

## 8. Not covered by this review

(1) The F(0) = ±1 families and the even solution, as in the note. (2) Whether η_z exists on a class A member whose J ends before φ₂ < 0 (the note's item (1)). (3) The
claims about #374's 376 sides themselves (the ends, the labels, the 1.5e-13 agreement of two routes): this review continued 16 member-sides from the series, with its own integrators, and
did not reproduce the 376. (4) The compact-form claims of §7 "Proposed text" beyond the wording point in §4. (5) The null covectors at η_z (§5).

## 9. Record

Raw folder `I581-negative-mass-sprite2`: the README with the criteria written before the run and three amendments (A1 the identity-residual bar, A2 route 2 limited to class A, A3 the
count of off-N points with Σ > 0), `record/run_of_record.log`, `ctl/ctl_NAME.log` and `.exit`, `run_controls.sh`.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/review_sigma422.py                       # all 11 checks, about 5 min
    python3 notes/warp/review_sigma422.py --mutate=NAME         # one control (add --nsamp=20000 to shorten sample_n0)
    python3 notes/warp/review_sigma422.py --only=derive,ident,ineq,zeros,lead0   # the symbolic checks, about 20 s

Compute: the run of record 202 s, the controls 122 to 140 s each at nice 10 and at most 4 processes, on a sprite.
