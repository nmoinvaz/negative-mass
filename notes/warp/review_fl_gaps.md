# Independent review of #74's two Frank–Loss proofs

Issue #92. Reviewed: [fl_gaps.md](fl_gaps.md), [fl_gaps.py](fl_gaps.py) and [fl_gaps_output.txt](fl_gaps_output.txt) at
main 38938e2. My own script is [review_fl_gaps_check.py](review_fl_gaps_check.py), with output
[review_fl_gaps_check_output.txt](review_fl_gaps_check_output.txt). It shares no code with `fl_gaps.py`. Run from the
repository root as `python notes/warp/review_fl_gaps_check.py` (about 2.5 min with the controls and 45 s without, one
thread, below-normal priority, 258 MB peak resident). It exits 1 unless every check passes and every `--mutate=` control
fires; `--only=a,b` runs selected checks and `--no-controls` skips the controls. The reviewer is the
`negative-mass-sprite1` agent, which had not seen #74's work.

Order of work. [FL21] Section 2 and [FL22] Section 1 (with Remark 4), Section 2 and Section 3 were read first, from the
arXiv sources, before `fl_gaps.md` was opened. Both sources were fetched on 2026-12-16 as e-prints, and title, authors
and dates were checked against the arXiv API.

| paper | version read | source file | lines | sha256 (first 16) |
|---|---|---|---|---|
| [FL21] arXiv:2012.13646 | v2 (2022-01-10, the latest; v1 is 2020-12-25) | `draft112921.tex` | 1868 | b6846b2c407c5144 |
| [FL22] arXiv:2201.03610 | v1 (2022-01-10, the only version) | `sharpbound4.tex` | 1243 | 5a4c54394ce5568b |

A line reference below, such as FL21 l.396, is a line of that source file. A search of both sources for text addressed
to an AI agent found none.

## Verdict

No error and no gap found in the steps reviewed. Every step is confirmed, and no step needs a hypothesis that
`fl_gaps.md` does not list. Two standard facts that the proofs use are missing from the note's list of recalled facts
(section "Hypothesis audit"). They are not hypotheses. The two gaps in [FL22] that #74 reports are real: Remark 4 and
Section 3 do not say where ψ ∈ Ḣ¹ comes from (G1, FL22 l.208–216 and l.583), and Step 3 asserts ∇f ∈ L^d for an f that
depends on ψ (G2, FL22 l.525). Both repairs hold. Six observations (O1 to O6) are below. None changes a status, and none
is an error in #74.

| # | Step | Verdict | Checked against |
|---|---|---|---|
| V1 | G1 step 0, the matrix M = gψ†/\|ψ\|² | confirmed | FL22 l.208–212 (hypotheses of Remark 4), FL21 l.396 and l.415 (the equation and the splitting, with σ·A in the place of M) |
| V2 | G1 step 1, ψ = Γ∗(Mψ) | confirmed | FL21 l.390–400 |
| V3 | G1 step 2, the duality bound with G† | confirmed | FL21 l.401–469, with l.417 (F, G Hermitian-valued), l.424 (χ_ε), l.428 (decomp), l.431–455 (the two bounds), l.461–469 |
| V4 | G1 step 3, ψ ∈ Ḣ¹ and ‖∇ψ‖₂ = ‖g‖₂ | confirmed | no counterpart in FL21. FL22 l.583 states the conclusion without argument (O2). Proved here by hand |
| V5 | G2 part 1, (S3) for ψ ∈ C_c^∞ | confirmed | FL22 l.494–535 (preliminary identity, then the chain rule for ∂_j f) |
| V6 | G2 part 2, both sides of (S3) continuous on Ḣ¹ | confirmed | FL22 l.486–491 for (S3), l.437–458 for the pointwise forms of the terms |
| V7 | G2 part 3, density of C_c^∞ in Ḣ¹ | confirmed | FL22 l.500 |
| V8 | The continuity estimate (the bounds on K and B, and the convergence argument) | confirmed | by hand, and `contbounds` |
| V9 | "The rest of the proof is as in [FL22]": Steps 4 and 5 on all of Ḣ¹ | confirmed | FL22 l.539–578 |
| V10 | The gap itself: ∇f ∉ L^d for f = χ\|ψ\|_ε^(−2/(d−1)) | confirmed | FL22 l.494 and l.525, with `gradfLd` |

`fl_gaps.py`, run from the repository root as `~/venv/bin/python notes/warp/fl_gaps.py`, exits 0, passes 17 of 17
checks, and all 13 controls fire (section "Running `fl_gaps.py`").

```
 FL22 Remark 4 (l.208)                                   FL22 Prop. 7 (l.407)
   ψ ∈ L³, |γ·∇ψ| ≤ |A||ψ|                                  ψ ∈ Ḣ¹
          │                                                      ▲
   G1 steps 0–2: ψ ∈ L^r, all 3/2 < r < ∞  (V1, V2, V3)         │  G2 (V5, V6, V7, V9)
          │                                                      │
   G1 step 3: ψ ∈ Ḣ¹, ‖∇ψ‖₂ = ‖g‖₂  (V4) ───────────────────────┘
          │
          ▼
   FL22 Section 3 (l.583): drop the nonnegative term, Sobolev, Hölder  ⇒  ‖A‖_d² ≥ d S_d/(d−2)
```

## Reading

The sources were read first, with these points noted before the lemmas were opened.

- [FL21] Section 2 (l.366–474) proves ψ ∈ L^r for all 3/2 < r < ∞ for a zero mode ψ ∈ L^p of σ·(−i∇ − A)ψ = 0, with A ∈
  L³. The argument is the integral equation ψ = Γ∗(σ·Aψ), the splitting σ·A = F + G, and a duality bound on S_M. The
  coefficient σ·A is Hermitian, and the splitting is stated for Hermitian-valued F and G (l.417). The integral equation
  is integrated against φ with χ_ε := G_ε(Γ∗φ) (l.424), which is the same as G_ε† (Γ∗φ) only because G_ε is Hermitian.
- [FL22] Remark 4 (l.208–216) assumes 0 ≢ ψ ∈ L^{2d/(d−1)} and |γ·∇ψ| ≤ |A||ψ| and says the conclusion of Theorem 1
  follows. A ∈ L^d is the standing assumption (l.136). Section 3 (l.583) uses ψ ∈ Ḣ¹ and says nothing about where it
  comes from, even for Theorem 1.
- [FL22] Proposition 7 (l.407) is proved for ψ ∈ Ḣ¹. Step 3 (l.486–535) takes f = χ|ψ|_ε^(−2/(d−1)) in a preliminary
  identity that is proved for bounded, compactly supported f with ∇f ∈ L^d, and then says "which also implies ∇f ∈ L^d"
  (l.525).
- The statement of Remark 4 does not say how |γ·∇ψ| is meant when ψ is not known to be differentiable.

## G1

Lemma G1 (`fl_gaps.md` l.40): A ∈ L³(ℝ³), 0 ≢ ψ ∈ L³(ℝ³, ℂ²), g := σ·(−i∇)ψ a function with |g| ≤ |A||ψ|. Then ψ ∈ L^r
for every 3/2 < r < ∞, ψ ∈ Ḣ¹ and ‖∇ψ‖₂ = ‖g‖₂.

Hypotheses of the lemma against Remark 4, d = 3. N = 2, and every set of Hermitian anticommuting 2×2 matrices is
unitarily equivalent to the Pauli matrices (FL22 l.132), so σ loses nothing. p = 2d/(d−1) = 3. A ∈ L^d is the standing
assumption. The lemma needs only |A|. Reading R of the note (g is a function) is the weakest reading of "|γ·∇ψ|
≤ |A||ψ|". Any reading that makes every ∂_jψ a function implies it, so the lemma covers those too.

### V1. Step 0, the matrix — confirmed

M := gψ†/|ψ|² where ψ ≠ 0 and 0 elsewhere. Then Mψ = g(ψ†ψ)/|ψ|² = g. Where ψ = 0, the inequality gives g = 0 a.e. M has
rank one, so its operator norm is |g||ψ|/|ψ|² = |g|/|ψ| ≤ |A|, and |M| ∈ L³. M is measurable, being built from
measurable g and ψ. The equation is then FL21 l.370 and l.396 with σ·A replaced by M. Nothing in the later steps uses M
= M† except the one use that step 2 replaces.

### V2. Step 1, the integral equation — confirmed

Γ = (1/4π)(−iσ·∇)(1/|x|) = (i/4π)σ·x/|x|³, since ∇(1/|x|) = −x/|x|³. So σ·(−i∇)Γ = (1/4π)(−Δ)(1/|x|) = δ, and |Γ| =
1/(4π|x|²) because (σ·x)² = |x|². This is the kernel of FL21 l.392. With ψ ∈ L³ and |A| ∈ L³, |g| ∈ L^{3/2}. The
kernel |x|^(−2) in ℝ³ maps L^{3/2} to L³ by HLS (1/3 = 2/3 − 1/3, and 1 < 3/2 < 3). For g_n ∈ C_c^∞ with g_n → g in
L^{3/2}, σ·(−i∇)(Γ∗g_n) = g_n, and both sides converge in distributions, so σ·(−i∇)(Γ∗g) = g. Then h := ψ − Γ∗g ∈ L³
satisfies σ·(−i∇)h = 0, hence −Δh = (σ·(−i∇))²h = 0. Weyl's lemma makes h smooth and harmonic. Its average over B_r(a)
is at most |B_r|^(−1/3)‖h‖₃ → 0, so h = 0 by the mean value property. This is FL21 l.398–400 with p = 3.

### V3. Step 2, the a priori bound with the adjoint — confirmed

Compared line by line with FL21 l.401–469 at p = 3 (p ≥ 3, so the range of r is all of (3/2, ∞) at l.401 and no
iteration is needed, l.475).

- The exponent s. 1/s = 1/r + 1/3 gives 1 < s < 3 exactly when 3/2 < r < ∞ (FL21 l.431). Then s < 3 = p, so ps/(p − s)
  is finite, and 1/r = 1/s − 1/3 is the HLS relation for the first term (FL21 l.433).
- S_Λ ≤ Λ‖ψ‖₃ < ∞ by Hölder (FL21 l.406).
- The splitting. |G| ≤ |M|1{|x| ≥ R or |M| ≥ R} ≤ |A|(1{|x| ≥ R} + 1{|A| ≥ R}) → 0 in L³ by dominated convergence. F is
  bounded with compact support, so F ∈ L^m for every m, and ‖Fψ‖_s ≤ ‖F‖_r‖ψ‖₃ since 1/s = 1/r + 1/3 (FL21 l.435). The
  constant η is fixed first, then R, and nothing depends on Λ afterwards.
- The adjoint. For φ ∈ L^{3/2} ∩ L^{r′} and Gψ ∈ L^{3/2}, ∫∫|φ(x)||Γ(x−y)||Gψ(y)| ≤ C‖φ‖_{3/2}‖Gψ‖_{3/2} by bilinear HLS
  with 2/3 + 2/3 + 2/3 = 2, so Fubini applies. Γ(z)† = (−i/4π)σ·z/|z|³ = Γ(−z). Hence ∫⟨φ, Γ∗(Gψ)⟩ = ∫⟨(Γ∗φ)(y),
  G(y)ψ(y)⟩dy = ∫⟨G(y)†(Γ∗φ)(y), ψ(y)⟩dy. FL21 l.424 has G_ε in place of G_ε†, which agrees because G_ε is
  Hermitian-valued (l.417). This is the only place where the note's argument differs from [FL21]'s, and the difference
  is correct.
- The two bounds on χ = G†(Γ∗φ). |G†| = |G|, so |χ| ≤ |G||Γ∗φ|. In L^{3/2}: 2/3 = 1/3 + 1/3, and ‖Γ∗φ‖₃ ≲ ‖φ‖_{3/2} by
  HLS, so ‖χ‖_{3/2} ≤ C₁η‖φ‖_{3/2} ≤ C₁ηΛ (FL21 l.435–438 with p′ = 3/2). In L^{r′}: 1/r′ = 1/3 + 1/s′, since 1/s′ = 1 −
  1/s = 1/r′ − 1/3, and ‖Γ∗φ‖_{s′} ≲ ‖φ‖_{r′} needs 1 < r′ < 3, which is r > 3/2 (FL21 l.439–442). So χ/(C₁η) is
  admissible, and S_Λ ≤ C₂‖F‖_r‖ψ‖₃ + C₁ηS_Λ.
- Closing. S_Λ < ∞ and η = 1/(2C₁) give S_Λ ≤ 2C₂‖F‖_r‖ψ‖₃ for all Λ (FL21 l.461–469). Every bounded compactly supported
  φ lies in L^{3/2}, so letting Λ → ∞ and taking the supremum over such φ with ‖φ‖_{r′} ≤ 1 gives ψ ∈ L^r by duality
  (FL21 l.411).

### V4. Step 3, Ḣ¹ — confirmed

r = 6 gives g ∈ L² (1/2 = 1/3 + 1/6), and g ∈ L^{3/2} by step 1. Take g_n ∈ C_c^∞ with g_n → g in L^{3/2} and in L² (cut
off and mollify, one sequence serves both). ψ_n := Γ∗g_n is smooth, O(|x|^(−2)), with ∇ψ_n = O(|x|^(−3)), so ψ_n, ∇ψ_n ∈
L² and the boundary terms of integration by parts vanish. For such ψ_n, ∫|σ·∇ψ_n|² = ∫|∇ψ_n|²: the diagonal terms
give |∇ψ_n|², and for j ≠ k ∫⟨∂_jψ, σ_jσ_k∂_kψ⟩ = −∫⟨ψ, σ_jσ_k∂_j∂_kψ⟩ = ∫⟨∂_kψ, σ_jσ_k∂_jψ⟩ = −∫⟨∂_kψ, σ_kσ_j∂_jψ⟩, so
the pair of terms cancels. Hence ‖∇(ψ_n − ψ_m)‖₂ = ‖g_n − g_m‖₂, and (ψ_n) is Cauchy for ‖∇·‖₂. The space Ḣ¹ in the
sense of FL22 l.401 is complete for this norm and embeds in L⁶, so ψ_n → ψ̃ in L⁶ with ∇ψ̃ ∈ L². By HLS and step 1, ψ_n
→ ψ in L³. Two L^p limits of one sequence agree a.e. on a subsequence, so ψ = ψ̃, ∇ψ ∈ L², {|ψ| > τ} has finite measure
by Chebyshev from ψ ∈ L⁶, and ‖∇ψ‖₂ = lim‖g_n‖₂ = ‖g‖₂.

## G2

### V10. The gap — confirmed

FL22 l.494 proves the preliminary identity for a fixed f with ∇f ∈ L^d, passing to the limit in ψ through (∇f)ψ_n →
(∇f)ψ in L², which needs ∇f ∈ L^d by Hölder with ψ ∈ L^{2d/(d−2)}. At l.514–525 f = χ|ψ|_ε^(−2/(d−1)) depends on ψ, and
∇f = −(2/(d−1)) χ|ψ|_ε^(−1−2/(d−1))∇|ψ|_ε + …, with ∇|ψ|_ε = Re⟨ψ, ∇ψ⟩/|ψ|_ε, which is in L² and has no reason to be in
L^d. The note's example is ψ = (1 + r²)^(−3/2)(a + x̂·b), a, b_j ∈ ℂ², for which ∇ψ ~ 1/r near 0, in L²_loc and not in
L³_loc. `gradfLd` of mine, with its own gradient code and a 40 × 64 sphere rule, reproduces the note's decades of ∫|∇f|³
over 10^(−i−1) < r < 10^(−i) at ε = 0.5 (0.58528, 0.58122, 0.58118, 0.58118, 0.58118, the note's seed read as data), so
the integral grows like 0.2524 ln(1/s). Its planted control is ψ = (1 + iσ·x̂)φ₀ w(r), for which |ψ| is constant on each
sphere. There ∇ψ ∉ L³ still, but the angular part of ∇f vanishes, the decades fall by a factor 10⁻⁶ each (1.2×10⁻¹⁷,
1.2×10⁻²³, 1.2×10⁻²⁹), and the check accepts it. `--mutate=gradf_flat` sets b = 0 and the check fails. So the printed
step does not apply to this f, and G2 is needed.

### V5. Part 1, smooth ψ — confirmed

For ψ ∈ C_c^∞ and ε > 0, s = |ψ|_ε is smooth with s ≥ ε, so f = χ s^(−2/(d−1)) is smooth with compact support and ∇f ∈
L^d trivially. FL22's preliminary identity (l.494–512) is two integrations by parts, with the second-derivative terms
cancelling by the anticommutation of the γ's, and l.514–535 derive (S3) from it by the chain rule for ∂_j f. I
re-derived l.514–535. The sum over j < k becomes Σ_{j≠k}∫(∂_jf)⟨ψ, γ_jγ_k∂_kψ⟩. The ∂_js part of ∂_jf, with
Σ_{j≠k}∂_js⟨ψ, γ_jγ_k∂_kψ⟩ = ⟨γ·(∇s)ψ, γ·∇ψ⟩ − ∇s·⟨ψ, ∇ψ⟩ and Re⟨ψ, ∇ψ⟩ = s∇s, gives the cross term of (S3) and, through
s^(−2/(d−1))|∇s|² = ((d−1)/(d−2))²|∇s^β|², the term 2(d−1)/(d−2)²∫|∇s^β|²χ. The ∂_jχ part gives the last term. The
imaginary part drops because the left side of the identity is real. This is what FL22 prints, and `grid` tests (S3) on
smooth fields for d = 3, 4, 5 (below).

### V6. Part 2, both sides continuous on Ḣ¹ — confirmed

The convention is ψ_n → ψ in Ḣ¹ meaning ∇ψ_n → ∇ψ in L². Then ψ_n → ψ in L^{2d/(d−2)} by Sobolev (d ≥ 3, ψ_n − ψ ∈ Ḣ¹),
and a subsequence converges a.e. The five terms of (S3), with s = |ψ|_ε ≥ ε and β = (d−2)/(d−1), are as follows. ∇s =
Re⟨ψ, ∇ψ⟩/s a.e. by the chain rule (C¹ function with bounded gradient, FL22 l.437).

| term | pointwise form | bound |
|---|---|---|
| 1 | s^(−2/(d−1))\|∇ψ\|² | ≤ ε^(−2/(d−1))\|∇ψ\|² |
| 2 | \|∇s^β\|² = β²s^(2β−4)\|Re⟨ψ, ∇ψ⟩\|² | ≤ β²s^(−2/(d−1))\|∇ψ\|², because 2β − 2 = −2/(d−1) and \|ψ\| ≤ s |
| 3 | s^(−2/(d−1))\|γ·∇ψ\|² | ≤ d s^(−2/(d−1))\|∇ψ\|² |
| 4 | s^(−1−2/(d−1))\|Re⟨γ·(∇s)ψ, γ·∇ψ⟩\| | ≤ √d s^(−2/(d−1))\|∇ψ\|², from \|γ·a ψ\| = \|a\|\|ψ\| for real a and \|∇s\| ≤ \|∇ψ\| |
| 5 (linear in ∇ψ) | s^(−2/(d−1))Σ_{k≠j}Re⟨γ_jψ, γ_k∂_kψ⟩ | ≤ √(d−1) s^((d−3)/(d−1))\|∇ψ\|, since \|ψ\| ≤ s |

Terms 1 to 4 are ∫K(ψ)[∇ψ, ∇ψ]χ with K a continuous function of the value ψ(x), and ‖K‖_∞ ≤ Cε^(−2/(d−1)). The
splitting |K(ψ_n)Q_n − K(ψ)Q| ≤ ‖K‖_∞|Q_n − Q| + |K(ψ_n) − K(ψ)||Q| holds for Q = ∇ψ⊗∇ψ. The first piece tends to 0 in
L¹ because Q_n → Q in L¹. The second tends to 0 by dominated convergence along an a.e. subsequence, with majorant
2‖K‖_∞|Q|. Term 5 is ∫B(ψ)[∇ψ]∂_jχ with B continuous and |B(ψ)|² ≤ C(1 + |ψ|²), because 2(d−3)/(d−1) < 2. On the compact
set supp ∂_jχ, |ψ_n|² → |ψ|² in L¹, so by the generalized dominated convergence theorem B(ψ_n) → B(ψ) in L², and
B(ψ_n)∇ψ_n → B(ψ)∇ψ in L¹ by Cauchy–Schwarz. Every subsequence has a further subsequence with the same limit, so the
whole sequence converges. Both sides of (S3) are therefore continuous for fixed χ and ε. For d = 3, B is bounded and
plain dominated convergence suffices. For d > 3, B grows sublinearly, which is why the generalized theorem is needed.
The note uses it.

### V7. Part 3, density — confirmed

(S3) holds on C_c^∞ (V5), both sides are continuous (V6), and C_c^∞ is dense in Ḣ¹ (FL22 l.500). The density is
standard. The cut-off step works because ‖ψ∇θ_R‖₂ ≤ ‖ψ‖_{L^{2d/(d−2)}(R<|x|<2R)}‖∇θ_R‖_d → 0, and the mollification step
is as usual. So (S3) holds on all of Ḣ¹.

### V8. The continuity estimate — confirmed

The estimate of the note is the table of V6 plus the convergence argument. Every constant in the table is explicit and
independent of ψ. `contbounds` samples 12 000 random (ψ, ∇ψ, ε) with d = 3, 4, 5 (N = 2, 4, 4), |ψ| over six decades,
and finds the ratio of each term to its bound below 1, with the largest ratios 1.000 (term 1, sharp), 0.280, 0.871,
0.190 and 0.897. Its control, `--mutate=bnd_eps`, claims |B| ≤ ε^((d−3)/(d−1)) in place of s^((d−3)/(d−1)). That is true
for d = 3 and false for d > 3 with |ψ| large, and the check fails.

### V9. The rest of Proposition 7 on Ḣ¹ — confirmed

Step 4 (l.539–564) lets χ_R = Φ(x/R) → 1. The first three limits are dominated convergence with majorant
Cε^(−2/(d−1))|∇ψ|² ∈ L¹. The fourth is monotone convergence for Φ radially nonincreasing. The cut-off term is bounded by
ε^(−2/(d−1))C|x|^(−1)1{|x| ≥ cR}|ψ||∇ψ|, which is in L¹ by Hardy and Cauchy–Schwarz and tends to 0 pointwise and then in
L¹. Hardy's inequality holds on Ḣ¹ by density. Step 5 (l.566–578) is algebra on (comp1), (comp2), (comp3) and (penrose).
I re-derived all four by hand and checked them with `pointwise` (d = 3, 4, 5, N = 2, 4, 4) and the collection of terms
with `step5` (symbolic in d). (comp3) is (S3) with χ = 1.

## Hypothesis audit

The acceptance criterion is that no step needs a hypothesis the note does not list. The list below is every hypothesis I
found a step to need, with where the note lists it.

| hypothesis | used in | listed in the note |
|---|---|---|
| A ∈ L³ (only \|A\| is used), ψ ∈ L³ (0 ≢ ψ is not used) | G1 | Lemma G1 |
| g := σ·(−i∇)ψ is a function with \|g\| ≤ \|A\|\|ψ\| a.e. | G1 | Reading R |
| d = 3, N = 2 | G1 | "at d = 3", and "The case d > 3 is not examined" |
| Hermitian σ_j and the Clifford relations | G1 steps 1 to 3 | table "Where Hermiticity is used" |
| d ≥ 3, any N, Hermitian anticommuting γ_j | G2 | Proposition 7's setting, [FL22] |
| ε > 0 fixed, χ ∈ C_c^∞ | G2 | Lemma G2 |
| ψ ∈ Ḣ¹ in the sense of [FL22] l.401 | G2 | "Ḣ¹" and "[FL22]'s sense" |
| HLS (linear and bilinear), Weyl, Fubini, Hardy, Sobolev, generalized dominated convergence, chain rule, density of C_c^∞ in Ḣ¹ | G1, G2 | "What the checks do not cover" and "References", as recalled |
| completeness of Ḣ¹ for ‖∇·‖₂, and duality for the L^r norm | G1 steps 2 and 3 | not listed |

The last row is two standard facts that are not on the note's list. Completeness of Ḣ¹ is used in step 3, and the
characterization of ‖ψ‖_r by testing against φ ∈ L^{r′} is used in step 2 (and is FL21 l.411). Neither is a hypothesis
on the data. I treat both as standard and mark them *(unverified)*, like the others. Under the criterion as worded ("a
hypothesis the note does not list") they are an omission from the list of recalled facts and not a missing hypothesis,
so I do not mark any step as failing.

## Observations

None changes a verdict. Each is reported here and not fixed in the note.

1. **O1. G1 covers d = 3 only, and d > 3 needs an iteration.** Remark 4 is stated for every d ≥ 3. `fl_gaps.md` says the
   argument is the same with 3 replaced by d. For d = 3, p = 2d/(d−1) = 3 is already ≥ d, so one pass gives all r. For d
   > 3, p = 2d/(d−1) < d, and the admissible r is r ≤ dp/(d−p) at each pass (the condition s ≤ p of FL21 l.431), so the
   proof must iterate p → dp/(d−p), as FL21 l.475–476 does for 3/2 < p < 3. The iteration ends in finitely many passes.
   `exp3` checks, in exact fractions, every exponent identity of the proof for d = 3 to 12 at each pass. The passes
   needed are 0, 1, 1, 2, 2, 3, 3, 4, 4, 5 for d = 3, …, 12. The note's claim holds, with that qualification, as
   *numerical evidence* for the exponents and as an argument by hand for the rest. #63 uses d = 3.
2. **O2. FL22's Section 3 does not justify ψ ∈ Ḣ¹ for Theorem 1 either.** At l.583 it says γ·(−i∇)ψ ∈ L² and
   "consequently ψ ∈ Ḣ¹". With ψ ∈ L^{2d/(d−2)} that is the content of G1 step 3 (at d = 3, with g = γ·Aψ), which
   `fl_gaps.md` proves only for the inequality. The note says "In Theorem 1, Ḣ¹ comes from [FL21]'s regularity theorem
   and the equation". That leaves out that the step from L² to Ḣ¹ is itself not written in [FL22]. It does not touch
   #63, which gets Ḣ¹ by construction.
3. **O3. FL22 l.514 has a typo.** "We may assume that φ is real-valued" should read χ (or f). (S3) is complex-linear in
   χ, so it holds for complex χ whenever it holds for real χ. The note's Lemma G2 does not say χ is real, and that is
   fine.
4. **O4. The G2 test is at d = 3, N = 2, and mine is at smooth fields.** `fl_gaps.py` tests the identity along
   approximants of four non-smooth fields at d = 3, N = 2. My `grid` check tests Proposition 7, (S3) and (comp3) on a
   smooth field at d = 3, 4, 5 (N = 2, 4, 4) on Cartesian grids, with ∂φ and ∂s^β by fourth-order differences and no use
   of the chain-rule formulas. Neither tests the continuity lemma at d > 3 on a non-smooth field. That part rests on the
   hand proof (V6) and `contbounds`.
5. **O5. The command as quoted needs a different interpreter here.** `python notes/warp/fl_gaps.py` fails on this
   machine with `ModuleNotFoundError: No module named 'numpy'`, because `python` is a system interpreter without numpy.
   I ran `~/venv/bin/python notes/warp/fl_gaps.py` instead. This is the machine and not the note.
6. **O6. The `exponents` check of `fl_gaps.py` is bookkeeping.** It checks admissibility (1 < s < 3, 1 < r′ < 3) and the
   consistency of the dual exponents for 6754 pairs. It does not and cannot check that HLS holds. That is as the note
   says. It sets s from 1/s = 1/r + 1/3 and then checks 1/r = 1/s − 1/3, which cannot fail. What it can fail on is the
   range conditions (1 < s ≤ p, 1 < r′ < 3) and the dual-exponent identities. `--mutate=hls_exp` does fail it.

## Independent checks

All are in [review_fl_gaps_check.py](review_fl_gaps_check.py). Planted cases come first, and each control breaks one
input.

| check | what it tests | result | control that fails it |
|---|---|---|---|
| `clifford` | γ matrices for d = 3, 4, 5 are Hermitian and anticommute (planted, before any use) | defects 0 | `gamma_bad`: γ₁ + 0.3iγ₂ |
| `exp3` | every exponent identity of G1 steps 1 to 3 at d = 3 (387 values of r) and for d = 3 to 12 with the iteration of O1 | 0 violations. Passes needed: 0, 1, 1, 2, 2, 3, 3, 4, 4, 5 | `hls_half`: 1/s = 1/r + 1/2 |
| `adjoint` | ∫⟨φ, Γ∗(Gψ)⟩ = ∫⟨G†(Γ∗φ), ψ⟩ for a general complex G on a 60-node cloud | 1.3×10⁻¹⁵ (Hermitian G: 9.2×10⁻¹⁶) | `adjoint_drop`: G in place of G† |
| `pointwise` | (penrose), (comp1), (comp2) at 300 random (ψ, ∇ψ) per d, d = 3, 4, 5 | ≤ 8.7×10⁻¹⁶ | `comp1coef`: 2d(d−1) → 2d(d−2) |
| `step5` | step 5's collection of terms with (comp3) gives Proposition 7's right side, symbolic in d | difference 0 | `comp3cross`: 2/(d−1) → 2/d |
| `contbounds` | the bounds of the table in V6 | every ratio ≤ 1: 1.000, 0.280, 0.871, 0.190, 0.897 | `bnd_eps` |
| `gradfLd` | the decades of ∫\|∇f\|³, and the planted \|ψ₀\| = const case | 0.58528, 0.58122, 0.58118 ×3. Coefficient 0.2524. Planted 1.2×10⁻¹⁷, 1.2×10⁻²³, 1.2×10⁻²⁹ | `gradf_flat`: b = 0 |
| `grid` | Proposition 7, (S3) and (comp3) on a smooth field, d = 3, 4, 5 | ≤ 8.0×10⁻⁹ for d = 3 and 4, ≤ 1.8×10⁻⁷ for d = 5 | `prop7coef`, `dropcut` |

Details of `grid`: Prop. 7, (S3) with χ = exp(−|x − x₀|²/(2·1.5²)), and (comp3) on ψ = e^(−|x|²)(a + x·b), ε = 0.7, with
the integral of e^(−2|x|²) as the planted case.

| d | N | grid | planted ∫e^(−2\|x\|²), relative error | Prop. 7, LHS vs RHS | (S3), LHS vs RHS | (comp3), LHS vs RHS |
|---|---|---|---|---|---|---|
| 3 | 2 | 51³, h = 0.2 | 2.2×10⁻¹⁵ | 7.61163762 vs 7.61163768 | 18.96108698 vs 18.96108705 | 26.30948934 vs 26.30948940 |
| 4 | 4 | 37⁴, h = 0.25 | 2.2×10⁻¹⁶ | 24.04254209 vs 24.04254202 | 40.06020276 vs 40.06020271 | 58.08580740 vs 58.08580733 |
| 5 | 4 | 23⁵, h = 0.4 | 4.0×10⁻¹³ | 56.05300035 vs 56.05300012 | 71.90652746 vs 71.90654045 | 117.92651607 vs 117.92651585 |

`prop7coef` (d → d + 0.1 in the bracket) moves only the Proposition 7 column, to relative differences 2.8×10⁻², 9.1×10⁻³
and 6.0×10⁻³. `dropcut` moves only the (S3) column, to 2.1×10⁻², 4.6×10⁻² and 1.1×10⁻². The agreement of 10⁻⁹ to 10⁻⁷ is
the accuracy of the trapezoid sum and of the differences, and the controls are 10⁵ to 10⁷ times larger.

What the two scripts share. Both evaluate the statements of Proposition 7 and (S3) as printed in [FL22], and the
convention ⟨u, v⟩ = u†v. `gradfLd` reads the random seed of the note's T4 as data. Beyond that the code differs. Mine
uses Cartesian grids, finite differences for ∂φ and ∂s^β, general d and N, and exact fractions for the exponents. The
note's uses polar quadrature at d = 3, N = 2 with analytic gradients.

## Running `fl_gaps.py`

The command, from the repository root at 38938e2, under `nice -n 10`, one process:

```
~/venv/bin/python notes/warp/fl_gaps.py
```

The output is kept in [review_fl_gaps_run_output.txt](review_fl_gaps_run_output.txt).
[fl_gaps_output.txt](fl_gaps_output.txt) is unchanged.

| item | result |
|---|---|
| exit status | 0 |
| checks | 17 passed, 0 failed (340 s) |
| controls | 13 of 13 fired, none silent |
| total time, peak resident memory of the main process | 1227 s (20.5 min), 224 MB |
| platform | `negative-mass-sprite1`, Python 3.14.4, numpy 2.5.4, mpmath 1.3.0 |

Each control is one run of the same script with one input broken. A control counts as fired if the script exits 1 and
its target checks fail.

| `--mutate=` | exit | checks that failed |
|---|---|---|
| `mtranspose` | 1 | `m_matrix`, `integral_equation` |
| `adjoint_drop` | 1 | `duality`, `audit` |
| `hermpart` | 1 | `norm_bound` |
| `gamma_nonherm` | 1 | `kernel`, `duality`, `h1_step` |
| `hls_exp` | 1 | `exponents` |
| `gamma_i` | 1 | `integral_equation` |
| `prop7coef` | 1 | `planted_extremal`, `prop7_smooth`, `prop7_nonsmooth` |
| `step3coef` | 1 | `step3_smooth`, `step3_nonsmooth` |
| `dropt5` | 1 | `step3_smooth`, `step3_nonsmooth` |
| `weakonly` | 1 | `prop7_limit` |
| `smoothf` | 1 | `gradf_Ld` |
| `quadbug` | 1 | `planted_norms` |
| `coarse` | 1 | `planted_norms`, `planted_extremal`, `quad_converged` |

These are the failing checks that the note's control table lists, for all 13 controls. This run agrees with the stored
output of the note (run on the Windows machine `win2` on 2026-11-13, 848 s) in every pass, fail and fired line. It
differs in the header, in the time, and in the last printed digit of four rounding-level numbers (for example the
relative error of `planted_norms`, 1.1×10⁻¹⁶ against 2.3×10⁻¹⁶, and of `integral_equation`, 5.7×10⁻¹⁵ against
5.6×10⁻¹⁵). The run took 20.5 min on this machine and the note says about 14 min on its own.

## What this review does not cover

- HLS, Weyl's lemma, Sobolev's and Hardy's inequalities, completeness of Ḣ¹ and the density of C_c^∞ in it were recalled
  and not re-read *(unverified)*.
- The rest of [FL22] (the equality cases and the Appendix) and [FL21] outside Section 2 were not read.
- G1 at d > 3 was checked for exponents only (O1).
- The numerical tests are *numerical evidence*. The proofs are by hand, and their status is that of the note: *proved*
  (by hand) in G1 and G2, now independently read.

## Status

G1 steps 0 to 3: *proved* (by hand), independently reviewed, for d = 3. G2, all three parts and the continuity estimate:
*proved* (by hand), independently reviewed, for every d ≥ 3 and every N. The numerical tests of the note and of this
review are *numerical evidence*. Task 2 of `fl_gaps.md` (moving the status text) may therefore say "independently
reviewed" for G2 and, for G1, "for d = 3".

## References

- [FL22] R. L. Frank, M. Loss, "A sharp criterion for zero modes of the Dirac equation", arXiv:2201.03610v1. Sections 1
  (with Remark 4), 2 and 3 read from the arXiv e-print, checked against the arXiv API. Journal version *(unverified)*.
- [FL21] R. L. Frank, M. Loss, "Which magnetic fields support a zero mode?", arXiv:2012.13646v2. Section 2 read from the
  arXiv e-print, checked against the arXiv API. Journal version *(unverified)*.
- Hardy–Littlewood–Sobolev, Weyl's lemma, Sobolev's and Hardy's inequalities, the chain rule for weakly differentiable
  functions, the completeness of Ḣ¹ and the generalized dominated convergence theorem are standard and were recalled
  *(unverified)*.
