# GMG96's charged modes at q → 0 against the free test field (#38)

2026-12-17. Closes the two open items in [`critical_ghost.md`](critical_ghost.md) (CG) §2.3 item 3 ("argued, not checked
against their text") and §6 ("Not read: the GMG96 perturbation section"), and finishes the reconciliation that
[`bh_to_wormhole.md`](bh_to_wormhole.md) (BW) §3 begins. Nothing in CG or BW is edited here. §6 has proposed text.

Status words as in AGENTS.md. Script: [`gmg96_check38.py`](gmg96_check38.py), output
[`gmg96_check38_output.txt`](gmg96_check38_output.txt). Raw logs and hashes: negative-mass-raw `I38-negative-mass-sprite3/`.

## 0. Answer

- **The identification is confirmed, in D = 4.** GMG96 say it in words (§2, quotes 1 and 2) and their equation (7) at q = 0 is the free wave
  equation on Choptuik's background (**checked symbolically**, §3). Their "imaginary" charged modes at q → 0 are the
  test-field modes computed here.
- **One difference.** Their statement "Re μ_i > 0 for all i" leaves out the μ = 0 mode δφ = iφ_*, which solves their own
  equation (**checked symbolically**, S1). They treat it as the U(1) gauge freedom. It carries no charge (**argued**, §5.1).
  The spectrum here has it too (CG §2.3 item 3 already says so).
- **The convention is τ_o = −τ_G, so μ_o = −μ_G** (§4). Their μ₁ = 0.362 ± 0.012 is μ = −0.362 ± 0.012 here. The
  determinant's −0.3651202372 lies 0.0031 away, 0.26 of their printed error. Their λ₁ = −2.674 is +2.674 = 1/γ here, and
  their δ = −(μ₁ + 2)/λ₁ is MGM26's (D − 2 − μ)γ at D = 4.
- **Not established by their text:** the number 0.362 and "Re μ_i > 0" are both quoted from their method in [G2]
  (gr-qc/9604019), not derived in GMG96. Their error bar is a step-size convergence estimate. Whether μ₁ is the
  least-damped mode overall, not only on the real axis, stays open on our side (§5).

## 1. What was read

| item | value | how verified |
|---|---|---|
| paper | C. Gundlach, J. M. Martín-García, "Charge scaling and universality in critical collapse" | arXiv abs page |
| identifier | arXiv:gr-qc/9606072, v1 26 Jun 1996, v2 17 Sep 1996 (read: v2) | arXiv abs page |
| journal | Phys. Rev. D 54, 7353–7360 (1996), doi:10.1103/PhysRevD.54.7353 | INSPIRE 420116 and Crossref agree |
| authors | Gundlach; Martín-García | INSPIRE, Crossref, arXiv |
| files read | PDF sha256 f59656894e9ad57bc8d3f592de06fe14df1a5a38b1c0e63c29b624b44f013912; TeX source (`charge.tex` of the e-print) sha256 ebaa56c7c3398da5c2c52be56f75285eb40ba1cdcd5237ab2a120d4f3ff7f2ff | `sha256sum` |

Read in full: §II (equations), §III (critical solution, including III.B "Perturbation spectrum"), §IV "Linear
perturbations", §V and §VI (mass and charge scaling, where μ₁ is quoted). The equations were typed from the TeX source. The
printed equation numbers were checked against the v2 PDF's numbering ((5) the τ, ζ definition; (7) the X_± equation;
(17) real perturbations; (19), (20) the imaginary expansion; (21), (22) the coupled equations for δ_{in}Z). The paper is
data: nothing in it was run. The whole TeX source was searched for text addressed to an AI agent (instruction, assistant, agent, ignore, please): none.

[G2] is C. Gundlach, "Understanding critical collapse of a scalar field", PRD 55, 695 (1997), arXiv:gr-qc/9604019
(INSPIRE 417456; verified). Only its abstract was read here: "The solution has exactly one growing perturbation mode …
My results carry over to the free complex scalar field."

## 2. What GMG96 state

Their action is R/8 − ½|(∇ + iqA)φ|² − ¼F² (c = 2πG = 1, §II). Their time and radius coordinates are τ = ln(t/r₀) and
ζ = ln(r/t) − ξ₀(τ), Eq. (5); "any spherical self-similar spacetime has a curvature singularity, with R ∼ e^{−2τ}"
(§III.A), so τ → −∞ is the singularity.

Quotes, with their place:

1. **§III.B**: "This obeys an equation where (a) once more the terms with q
   have been set equal to zero, and where (b) the background dependence is only through Z₀. … In consequence, the spectrum
   is the same in the presence of the coupling to electromagnetism, or in its absence."
2. **§IV**, after Eqs. (19)–(22): "The equation for δ_{i0}Z describes purely imaginary perturbations of the scalar field,
   not coupled to the electromagnetic field or the metric. … A solution exists only for discrete values of μ. From this
   equation one obtains the spectrum {μ_i} of perturbations. This equation is in fact that for the perturbations, around
   the real solution, of the complex scalar field model without electromagnetism. They have already been considered in
   [G2], with the result that Re μ_i > 0 for all i."
3. **§IV**: "The electromagnetic field comes in to order e^τ, that is q, because the purely imaginary perturbation δ_{i0}φ
   of the real background scalar field φ_* gives rise to a charge distribution … To order e^{2τ}, or q², the scalar field
   perturbations acquire a real part and in consequence couple to metric perturbations".
4. **§V**, after Eq. (23): "we also keep the most slowly decaying of the imaginary perturbations (which alone carry
   charge), associated with μ₁."
5. **§VI**, after the charge-scaling result: "Numerical values for the Lyapunov exponents are λ₁ = −2.674 ± 0.009 [G2] and
   μ₁ = 0.362 ± 0.012. μ₁ has been calculated by the same method [G2] as λ₁, but converges somewhat more slowly with
   decreasing step size, so that the estimated numerical error in μ₁, and in consequence in δ, is somewhat larger. We
   obtain critical exponents γ = −1/λ₁ = 0.374 ± 0.001 for the mass and δ = −(μ₁ + 2)/λ₁ = 0.883 ± 0.007 for the charge."

The structure of their expansion, Eqs. (19), (20): δZ_imaginary = Σ_i D_i e^{μ_iτ} δ_iZ, with δ_iZ = Σ_n e^{nτ} δ_{in}Z and
each δ_{in}Z periodic in τ with the echoing period Δ. The n = 0 term obeys the q = 0 equation with periodic boundary
conditions "and … regularity conditions at ζ = −∞ and ζ = 0" (centre and past light cone). The exponents μ_i are fixed by
this term alone.

## 3. The identification, checked

**Setup.** Metric ds² = −α²dt² + a²dr² + r²dΩ². X = (r/a)φ_{,r}, Y = (r/α)φ_{,t}, X_± = X ± Y, g = a/α (their Eq. (3)).
At q = 0, F = A = 0, real background, the perturbation δX_± = i x_±. The terms of Eq. (7) that remain are

```
x_±,ζ [1 ± (1+ξ₀′) e^{ζ+ξ₀} g] = [½(1−a²) − a²X_∓²] x_± − x_∓ ± e^{ζ+ξ₀} g x_±,τ
```

(|X_∓|² has no first-order term in an imaginary perturbation; the script takes the O(ε) part of the printed Eq. (7) with
X_± → X_± + iεx_± and compares it with this form, L1.)

**Our side.** □s = 0 on the same background, the test field of CG §2.3 item 3 and
[`wormhole_next.md`](wormhole_next.md) §1.1, with the map

```
x_± = (r/a) s_,r ± (r/α) s_,t .
```

**Result (M1, M2, M3).** With ∂_ζ = r∂_r, ∂_τ = t∂_t + (1+ξ₀′) r∂_r (the chain rule of Eq. (5)), the left side minus the right
side of the linearized (7)_± equals −(1/α) W[s], where W[s] = ∂_t(a r² s_,t/α) − ∂_r(α r² s_,r/a) = α a r² □s. This holds
for generic a(t, r), α(t, r), φ(t, r), s(t, r) once the first derivatives a_,r, α_,r, a_,t are replaced by the background
equations. The factor ξ₀′ and the unconstrained α_,t cancel. Both signs give the same identity, so (7)_+ and (7)_− are one
wave equation, with the first-order system written in X_±.

- **Independence.** The background equations were taken twice: from the printed (8), (9), (13), and from the Einstein tensor
  of the metric with G_ab = 4T_ab, T_ab = ∂_aφ∂_bφ − ½g_ab(∂φ)² (8πG = 4 at 2πG = 1), computed in sympy. The two agree (E1–E3);
  the identity holds with either (M1, M2 with the derived, M3 with the printed).
- **Planted truth (P1, P2).** Flat space (a = α = 1, X_± = 0) with the exact solution s = [F(t+r) − F(t−r)]/r, F = e^{ku} and
  u³ + 2u: residual zero. Schwarzschild (exact a, α, no substitution) with generic s: residual zero. Both backgrounds have
  X_± = 0, so they cannot see the cubic term. The script says so in its mutation table (the `coef` mutation is not a
  target of P1, P2).
- **Mutations (each exits 1).** A flipped or doubled Y in the map, a dropped −X_∓ term, g = α/a, the coefficient 3 on
  a²X_∓² (the real-perturbation count), and a doubled matter term in (9) each fire their declared checks
  ([`gmg96_check38_output.txt`](gmg96_check38_output.txt), end).
- **The symmetry mode (S1).** x_± = X_± (δφ = iεφ_*) solves the q = 0 equation once the background wave equation is used.

**What this checks and does not.** It checks that the printed n = 0 equation, at D = 4, equals □s = 0 on Choptuik's
background. It does not solve the eigenproblem; the eigenvalue is compared in §4. Boundary conditions match by their
words (periodic in τ, regular at the centre and at the past light cone, §IV) and by CG §2.3; they are not checked in the
script. It does not check the finite-q terms (the e^{nτ} series, §5.5).

## 4. The μ₁ convention against −0.3651

Conventions. Here τ_o = −ln(−t) (BW §3, CG §2.3), so τ_o → +∞ at the singularity and a mode e^{μτ_o} decays if μ < 0.
GMG96: τ_G = ln(t/r₀) with τ_G → −∞ at the singularity, so t there is a time measured to the singularity (|t|); the script
and this note use |t| (the printed equations (7) and (13) are unchanged by t → −t together with X_+ ↔ X_−, **argued** by hand,
so nothing below depends on the orientation). Each change as an equation:

| step | equation |
|---|---|
| time | τ_G = ln(|t|/r₀) = −τ_o − ln r₀ |
| mode | e^{μ_G τ_G} = r₀^{−μ_G} e^{−μ_G τ_o} ≡ const · e^{μ_o τ_o}, so **μ_o = −μ_G** |
| growing mode | e^{λ_G τ_G} gives **λ_o = −λ_G = 2.674 = 1/γ** (γ = −1/λ_G = 0.37397, printed 0.374 ± 0.001; CLD's D = 4 value 0.37396) |
| decay | Re μ_G > 0 for all i is **Re μ_o < 0** (except the symmetry mode, §5.1) |
| charge exponent | δ = −(μ_G + 2)/λ_G = (2 + μ_G)γ = (2 − μ_o)γ, which is MGM26's δ_Q = (D − 2 − μ)γ at D = 4 (the relation BW §3 quotes) |
| scale-free form | μ_G/|λ_G| = μ_G γ = 0.13538 (theirs) against |μ_o|γ = 0.36512 × 0.37396 = 0.13654 (ours), independent of the normalization of τ |

Numbers (C2–C5 of the script):

| quantity | GMG96 (printed) | converted | this repository | difference |
|---|---|---|---|---|
| μ | μ₁ = 0.362 ± 0.012 | μ_o = −0.362 ± 0.012 | −0.3651202372 (test-field determinant, [`wormhole_next.md`](wormhole_next.md) §1.3) | 0.0031 = 0.26 σ |
| γ | 0.374 ± 0.001 | 0.37397 = 1/(2.674) | 0.37396 (CLD) | 1×10⁻⁵ |
| δ | 0.883 ± 0.007 | (2.362)(0.37397) = 0.8833 | (2.36512)(0.37396) = 0.8845 | 0.0012 |

**Error bar, in the sense of AGENTS.md.** Their ±0.012 is an estimate of numerical error that "converges somewhat more slowly
with decreasing step size". It is neither a spread over fit choices nor an enclosure. The printed ±0.007 on δ lies between
the quadrature sum (0.0054) and the linear sum (0.0075) of the printed ±0.012 and ±0.009 (C5); the paper does not say which.

## 5. Differences, gaps and open points

1. **The μ = 0 mode.** "Re μ_i > 0 for all i" (§IV) is literally false for the n = 0 equation, since δφ = iφ_* (S1) is a
   periodic solution with μ = 0. GMG96 name the U(1) freedom φ → e^{ic}φ in §III.A, item 1, and do not mention it again in
   §IV. Its charge density, Im(φ*∂φ) with φ = φ_*(1 + iε), vanishes at O(ε), while a general δφ = iχ has Im(φ*∂φ) = φ_*∂χ − χ∂φ_*
   (**argued**). So it is not one of the modes "which alone carry charge" (§V). The two spectra then agree: all non-symmetry
   modes decay, and the symmetry mode is the boost here.
2. **Where the numbers come from.** Both "Re μ_i > 0" and μ₁ = 0.362 are given by the method of [G2], with no equation or
   table for μ in GMG96. [G2] was read at the abstract only (its abstract covers the complex field and one growing mode).
   Our determinant is the independent check of the number (CLD's code, different variables, D-dimensional), as BW §3 says.
3. **"Most slowly decaying" against "least damped on the real axis".** GMG96's μ₁ is the most slowly decaying mode (§V). CLD's
   D = 4 counts (wormhole_next.md §1.2–1.3) find −0.3651 on the real axis and nothing on Im μ = ω for −0.7 < Re μ < −0.02,
   and count no zero off the lines only for Re μ > −0.114. A complex pair with −0.365 < Re μ_o < −0.114 is not excluded
   here. The agreement to 0.26 σ is evidence that both mean the same mode, not a proof that no complex mode is less damped.
   GMG96 give no argument that μ₁ is real. Open on both sides.
4. **Dimension.** GMG96 treat D = 4 only. The D = 5 comparison (−0.4430 here against −0.448 in MGM26) is not touched by this
   check.
5. **Finite q.** For n ≥ 1 they say "the boundary conditions admit no homogeneous solution", which fails if μ_i + n equals
   another eigenvalue of the n = 0 problem (a resonance). Not checked here, and not needed at q → 0.
6. **Orientation of t.** Their τ = ln(t/r₀) needs t > 0 on the way to the singularity, so t is not the usual forward time.
   A notation point, shown not to matter in §4.

No disagreement was found with CG or BW. BW's reference line for GMG96 ("Sec. VI: λ₁ = −2.674 ± 0.009, μ₁ = 0.362 ± 0.012 with
τ = ln(t/r₀), γ = −1/λ₁, δ = −(μ₁ + 2)/λ₁") matches the paper.

## 6. Proposed text (not applied)

**CG §2.3 item 3, replacing the last bullet** ("Identifying GMG96's charged modes at q → 0 …"):

> - **The identification with GMG96's charged modes is checked against their text** (#38). Their §IV says the n = 0 term of
>   the charged perturbations "describes purely imaginary perturbations of the scalar field, not coupled to the
>   electromagnetic field or the metric", the perturbations "around the real solution, of the complex scalar field model
>   without electromagnetism" (§IV, after Eqs. (19)–(22)); and the spectrum "is the same in the presence of the coupling to
>   electromagnetism, or in its absence" (§III.B). At q = 0 their Eq. (7) linearized in an imaginary perturbation is
>   −(1/α) × (α a r² □s) under x_± = (r/a)s_,r ± (r/α)s_,t, on the real background (**checked symbolically**, D = 4,
>   [`gmg96_check38.py`](gmg96_check38.py), with planted solutions and mutations that fire). One difference: their "Re μ_i > 0 for all i" omits the μ = 0
>   mode δφ = iφ_*, which solves their equation; it is the U(1) gauge freedom of their §III.A and carries no charge.
>   Their μ₁ = 0.362 ± 0.012 (§VI; τ = ln(t/r₀) there) is μ = −0.362 here, 0.26 of their printed error from the
>   determinant's −0.3651 (wormhole_next.md §1.3). Their value and "Re μ_i > 0" come from [G2]'s method and are not
>   derived in GMG96. Details: [`gmg96_check38.md`](gmg96_check38.md).

**CG §6, "Not read":** delete the line "the GMG96 perturbation section (only its abstract and the LRR summary);" and add
"[G2]'s text (abstract only; GMG96 take their spectrum from it)". In the reference block, change "not re-read here except
[LC96], [HE97] and [GMG96]'s abstract" to "… except [LC96], [HE97] and [GMG96] (§§III–VI read in #38)", and add

> - [G2] C. Gundlach, "Understanding critical collapse of a scalar field", PRD 55, 695 (1997), arXiv:gr-qc/9604019,
>   doi:10.1103/PhysRevD.55.695 (INSPIRE 417456; abstract read).

**CG §2.3 item 3, the quote from [LRR07, §3.5, summarizing GMG96]:** unchanged; it still says what the review says.

**BW §3, the "published:" bullet, replacing "(… who write it as +0.362 with the opposite sign of τ; …)":**

> - published: μ = −0.362 ± 0.012 at D = 4 ([GMG96], §VI, who write μ₁ = +0.362 with τ_G = ln(t/r₀), which runs to −∞ at the
>   singularity, so τ_G = −τ − ln r₀ and μ = −μ₁; likewise λ = −λ₁ = 1/γ). Their δ = −(μ₁ + 2)/λ₁ = (2 + μ₁)γ = (2 − μ)γ is
>   MGM26's (D − 2 − μ)γ at D = 4. The value agrees with −0.3651 (0.0031, 0.26 of their printed numerical error; the
>   charged modes at q → 0 are the test-field modes, CG §2.3 item 3, [`gmg96_check38.md`](gmg96_check38.md)); and
>   μ = −0.448 at D = 5 [MGM26], …

The second sentence of the BW reference line for GMG96 stays as it is.

## 7. Commands

From `notes/`, `nice -n 10 ~/venv/bin/python`:

| command | exit | time |
|---|---|---|
| `gmg96_check38.py` | 0 (16 checks) | 4 s |
| `gmg96_check38.py --mutate=<name>` for each of the nine names in `--list` | 1 each | 4 s each |
| `gmg96_check38.py --mutate=all` | 0 (all nine on target) | 45 s |
