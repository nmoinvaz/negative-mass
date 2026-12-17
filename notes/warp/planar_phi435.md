# Finite-amplitude Φ′ ≡ 0 for planar closure data: a corner theorem and an area sum rule

December 2026, issue [#435](https://github.com/nmoinvaz/negative-mass/issues/435). Script
[`planar_phi435.py`](planar_phi435.py), its stdout [`planar_phi435_output.txt`](planar_phi435_output.txt). It continues
[`planar_equal_limits.md`](planar_equal_limits.md) (#170): §2 (Theorem A, Corollaries A1 and A2), §4, and its
recommended task 1. The script is standalone (numpy, scipy, sympy); it retypes the step S and the live data of #170 §4
and does not import `planar_equal_limits.py`.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**, **conjecture**,
**not decided**.

## Answer

**(a) Φ′ ≡ 0 forces K ≡ 0 at every amplitude for data that keep one sign near one corner of supp K (Theorem C,
proved; algebraic steps checked symbolically).** Write h₀ < h₁ for the ends of supp H′ and j₀ < j₁ for those of
supp J′. If H′ and J keep one sign on (h₁ − δ, h₁) and (j₀, j₀ + δ), then Φ is 0 for s ≤ (j₀ − h₁)/√2 and nonzero, of
the sign of H′J, at some s in every interval just above it. The same holds with the pair (H, J′) at that corner when
ΔH = 0, and at the opposite corner (h₀, j₁) with the pair (H, J′), or (H′, J) when ΔJ = 0, for Φ − ΔHΔJ. Since Φ′ ≡ 0
needs ΔHΔJ = 0 and then Φ ≡ 0, any one of the four conditions excludes Φ′ ≡ 0 unless K ≡ 0. Nothing is assumed about
the amplitude or about focusing. The live data of #170 §4 meet three of the four conditions at every ε, and the corrected
data of #170 P7 meet one of them. So for both, θ_∞ = 2Φ′ takes both signs and there is no global chart at any
amplitude.
Before, this was known for small ε (Corollary A2) and at ε = 0.05 from the numerical θ_∞.

**(b) An exact area sum rule (Proposition H, proved; steps checked symbolically; planted check N1a met, N1b not met
as declared, §5).** With q
as time, a geodesic is a trajectory of the one-degree-of-freedom Hamiltonian −e^{2H(p)J(q)}/Z, Z = e^ℓ. For every q,
∫(e^ℓ − 1) dP = ∫^q (e^{2ΔH J} − 1) dq′ over the curve of all geodesics at time q, with no assumption on focusing.
Consequence (Corollary H1): Φ ≡ 0 with ΔH = 0 needs ∫(e^{2ΔJ H(p)} − 1) dp = 0, and with ΔJ = 0 needs
∫(e^{2ΔH J(q)} − 1) dq = 0. Since e^x − 1 ≥ x, Φ ≡ 0 forces K ≡ 0 whenever ΔH = 0 and ΔJ ∫H dp ≥ 0, or the mirror
(Corollary H2, proved), with no condition at the corners.

**(c) Not decided: data that change sign infinitely often at both corners** and meet the integral condition of H1 (for
instance any data with ΔH = ΔJ = 0 and wild corners). **Conjecture:** K ≡ 0 is forced there too. The linear version is
Titchmarsh's convolution theorem; near a corner the finite-amplitude equation is a first-kind Volterra equation whose
kernel is a small, data-dependent deformation of a convolution kernel, and no uniqueness theorem for that is used or
proved here.

**(d) Exact L′ ≡ 0 on an interval: not decided.** Theorem C does not reach it: the slices of the window of #170 §4 meet
supp K away from its corners. The ill-posed linearization closes the implicit-function and Nash–Moser routes from the
planted data, and it is why numerical residuals cannot separate existence from non-existence (§4.3). It does not imply
non-existence: the linear-order solution of #170 §4 is itself an exact zero of the same ill-posed operator, found by
structure rather than by inversion.

## 1. Setup

Data as in #170 §1: H, J ∈ C^∞(ℝ), H = J = 0 on (−∞, 0], H′ and J′ of compact support, σ = HJ,
g₂ = −2e^{2σ} dp dq, K = 2H′J′e^{−2σ}, ΔH = H(+∞), ΔJ = J(+∞). Let h₀ = min supp H′, h₁ = max supp H′,
j₀ = min supp J′, j₁ = max supp J′. Then H = 0 on (−∞, h₀] and H = ΔH on [h₁, ∞), the same for J, and σ = 0 on
{p ≤ h₀} ∪ {q ≤ j₀}. K ≢ 0 iff H′ ≢ 0 and J′ ≢ 0. The unit normal geodesics of S₀ = {p + q = −2} are labeled by s; before
they reach {p > h₀, q > j₀} they are the lines q − p = √2 s.

**Geodesics in the time q (checked symbolically, S1).** The Christoffel symbols of g₂ are Γ^p_pp = 2σ_p,
Γ^q_qq = 2σ_q. With w = 1/ṗ and ℓ = ln(w/√2) (ℓ = 0 before the lump), the geodesic equations and 2e^{2σ}ṗq̇ = 1 give

    dq/dp = e^{2ℓ − 2σ},   dℓ/dp = 2H′(p)J(q),   equivalently   dp/dq = e^{2σ − 2ℓ},   dℓ/dq = 2H′(p)J(q) e^{2σ − 2ℓ},

and Φ(s) = ℓ(+∞)/2 = ∫H′(p)J(Q_s(p)) dp, as in #170 Propositions 1 and 2.

**Lemma 1 (graphs and a slope bound; proved).** Every geodesic is the graph q = Q_s(p) of an increasing function on ℝ,
with e^{−M} ≤ Q_s′ ≤ e^{M}, M = 2 sup|HJ| + 4 sup|J| ∫|H′| dp. *Proof.* p and q increase and run over ℝ (#170
Proposition 1). |ℓ| ≤ 2 sup|J| ∫|H′|, so |2ℓ − 2σ| ≤ M. ∎

**Lemma 2 (every point lies on a geodesic; proved).** For every (p*, q*) there is s with Q_s(p*) = q*. *Proof.* Start the
p-time system at a fixed p_i < h₀, where the geodesic s is at q = p_i + √2 s with ℓ = 0: the data depend continuously
on s, so Q_s(p*) does. For s → −∞ the line q = p + √2 s reaches p = p* inside {q ≤ j₀}, so Q_s(p*) = p* + √2 s → −∞.
For s → +∞, Q_s(max(p*, h₀)) ≥ h₀ + √2 s → +∞. The intermediate value theorem gives s. ∎

**Lemma 3 (two forms of Φ; checked symbolically, S3).** Φ(s) = ∫H′(p)J(Q_s(p)) dp = ΔHΔJ − ∫H(P_s(q))J′(q) dq, P_s the
inverse of Q_s. *Proof.* d[H(p)J(Q_s(p))] = H′J dp + HJ′ dq along the curve, and HJ runs from 0 to ΔHΔJ. ∎

## 2. Theorem C (corners)

Say f *keeps one sign* on an interval if f ≥ 0 on all of it or f ≤ 0 on all of it.

**Theorem C (proved).** Let H, J be as in §1 with K ≢ 0, and s_BR = (j₀ − h₁)/√2, s_TL = (j₁ − h₀)/√2. Then Φ = 0 for
s ≤ s_BR and Φ = ΔHΔJ for s ≥ s_TL, and:

- (i) if H′ keeps one sign on (h₁ − δ, h₁) and J on (j₀, j₀ + δ) for some δ > 0, then every interval (s_BR, s_BR + η)
  contains s with Φ(s) ≠ 0, and every nonzero value of Φ there has the sign of H′J;
- (ii) if ΔH = 0, the same with the pair (H, J′) and the sign of −HJ′;
- (iii) if H keeps one sign on (h₀, h₀ + δ) and J′ on (j₁ − δ, j₁), then every interval (s_TL − η, s_TL) contains s with
  Φ(s) ≠ ΔHΔJ, and Φ − ΔHΔJ has the sign of −HJ′ there;
- (iv) if ΔJ = 0, the same as (iii) with the pair (H′, J) and the sign of H′J.

In particular, if one of (i)–(iv) applies, Φ′ ≢ 0.

*Proof of (i).* For s ≤ s_BR the geodesic is the line q = p + √2 s while q ≤ j₀; it reaches q = j₀ at p = j₀ − √2 s ≥ h₁,
so J(Q_s) = 0 where p < h₁ and H′ = 0 where p > h₁: Φ(s) = 0. Now take δ as in (i) and δ′ = δ/(1 + e^M). Since h₁ is the
right end of supp H′, there is p* ∈ (h₁ − δ′, h₁) with H′(p*) ≠ 0, and since J ≢ 0 on every (j₀, j₀ + η) (otherwise
J′ ≡ 0 there), there is q* ∈ (j₀, j₀ + δ′) with J(q*) ≠ 0. Lemma 2 gives the geodesic s through (p*, q*). Let p_b be the
p where it crosses q = j₀ and q_e the q where it crosses p = h₁. By Lemma 1, p* − p_b ≤ (q* − j₀)e^M and
q_e − q* ≤ (h₁ − p*)e^M, so p_b > h₁ − δ and q_e < j₀ + δ. The integrand H′(p)J(Q_s(p)) of Φ vanishes for p < p_b
(J(Q) = 0) and p > h₁ (H′ = 0); for p_b < p < h₁ the point (p, Q_s(p)) lies in (h₁ − δ, h₁) × (j₀, j₀ + δ), where H′J
keeps one sign; the integrand is continuous and nonzero at p*. So Φ(s) ≠ 0 with the sign of H′J. On its straight part
the geodesic has q − p = √2 s, so s = (j₀ − p_b)/√2 ∈ (s_BR, s_BR + δ/√2); shrinking δ gives every η. Every nonzero
value of Φ in (s_BR, s_BR + δ/(√2 (1 + e^M))) has that sign by the same localization. ∎

*Proof of (ii).* With ΔH = 0, Lemma 3 gives Φ = −∫H(P_s(q))J′(q) dq. The integrand vanishes for q < j₀ (J′ = 0) and
for q > q_e (P_s > h₁, where H = ΔH = 0). The rest is the proof of (i) with H(p*) ≠ 0 and J′(q*) ≠ 0 (H ≢ 0 near h₁⁻
since H′ ≢ 0 there and H(h₁) = 0). ∎

*Proof of (iii) and (iv).* Lemma 3: Φ − ΔHΔJ = −∫H(P_s(q))J′(q) dq; the integrand vanishes for p < h₀ (H = 0) and
q > j₁ (J′ = 0). For s ≥ s_TL the geodesic crosses p = h₀ at q = h₀ + √2 s ≥ j₁, so Φ = ΔHΔJ. Near s_TL the piece with
p > h₀, q < j₁ lies in (h₀, h₀ + δ) × (j₁ − δ, j₁) by Lemma 1, as before. For (iv), with ΔJ = 0, Φ − ΔHΔJ = Φ =
∫H′(p)J(Q_s(p)) dp has an integrand that vanishes for p < h₀ and q > j₁ (J = ΔJ = 0). ∎

*Last statement.* If Φ′ ≡ 0 then Φ is constant; it is 0 for s ≤ s_BR and ΔHΔJ for s ≥ s_TL, so ΔHΔJ = 0 and Φ ≡ 0,
which (i)–(iv) contradict. ∎

**Remarks.**

1. Theorem C uses no smallness and no condition on A: the geodesics may focus. It is the elementary half of a
   Titchmarsh-type statement: near a corner of supp K the integral defining Φ sees only the corner square, and there the
   integrand keeps one sign. The linear analogue for data that change sign infinitely often at the corner is
   Titchmarsh's convolution theorem (E. C. Titchmarsh, *The zeros of certain integral functions*, Proc. London Math.
   Soc. (2) 25 (1926) 283–302, doi:10.1112/plms/s2-25.1.283; title, volume and pages checked against the publisher's DOI
   record, the paper itself not read here); Corollary A2 of #170 uses Paley–Wiener instead.
2. "Keeps one sign near the end of its support" fails only for functions whose sign changes accumulate at that end,
   such as e^{−1/x} sin(1/x) near 0. The data of #170 keep one sign at the corners listed in Corollary C2; other data
   have to be checked case by case.

**Corollary C1 (global charts at finite amplitude; proved).** If ΔHΔJ = 0 and one of (i)–(iv) applies, the normal
geodesics of S₀ give no global PG chart, at any amplitude. For any ΔHΔJ, a global chart needs H′J ≥ 0 near (h₁, j₀)
under the hypothesis of (i), and HJ′ ≥ 0 near (h₀, j₁) under that of (iii). *Proof.* Theorem A of #170 needs Φ′ ≥ 0,
Corollary A1 then Φ ≡ 0 when ΔHΔJ = 0; Theorem C gives the signs. ∎

**Corollary C2 (the data of #170; proved).** For the live data H = ε[S(p) − S(p − 1) − S(p − 6) + S(p − 7)],
J = ε[S(q) + S(q − 6)] (h₀ = 0, h₁ = 8, j₀ = 0, j₁ = 7, ΔH = 0, ΔJ = 2ε), at every ε > 0:

| corner | pair | signs on the corner square | Φ near the corner |
|---|---|---|---|
| (8, 0), (i) | (H′, J) | H′ = εS′(p − 7) > 0 on (7, 8), J = εS(q) > 0 on (0, 1) | Φ > 0 |
| (8, 0), (ii) | (H, J′) | H = −ε(1 − S(p − 7)) < 0, J′ = εS′(q) > 0 | Φ > 0 (same) |
| (0, 7), (iii) | (H, J′) | H = εS(p) > 0 on (0, 1), J′ = εS′(q − 6) > 0 on (6, 7) | Φ < 0 |

So Φ takes both signs, θ_∞ = 2Φ′ takes both signs, and there is no global chart at any ε. The corrected data of #170 P7
add bumps supported in [5, 9] to H; near (0, 7) nothing changes, so (iii) gives Φ < 0 near s_TL, Φ ≢ 0, and no global
chart, whatever the 44 coefficients and ε. This replaces the leading-order argument and the numerical confirmation in
#170 §6 item 5. N3 shows the predicted signs at ε = 0.05, 0.5 and 1 (numbers in §5).

## 3. The area sum rule

**Hamiltonian form (checked symbolically, S2).** With q as time, (p, Z), Z = e^ℓ, are canonical for

    h̃(p, Z, q) = −e^{2H(p)J(q)} / Z:   ∂h̃/∂Z = e^{2σ − 2ℓ} = dp/dq,   −∂h̃/∂p = 2H′J e^{2σ − ℓ} = dZ/dq.

This is the usual reduction of the geodesic Hamiltonian of g₂ to one degree of freedom with q as time; Z is √2 times
the conjugate momentum of p up to sign.

**Proposition H (proved; steps checked symbolically, S2).** Fix q₀ < j₀ and label the geodesics by their p₀ at q = q₀.
Let P(q, p₀), ℓ(q, p₀) be their p and ℓ at time q. For every q,

    B(q) := ∫ (e^{ℓ(q, p₀)} − 1) ∂P/∂p₀ dp₀ = ∫_{q₀}^{q} (e^{2ΔH J(q′)} − 1) dq′.

Nothing is assumed about focusing: ∂P/∂p₀ may change sign (it reaches −80 in N1b).

*Proof.* At fixed q the integrand vanishes outside a compact set of p₀: for p₀ > h₁ the geodesic stays in p > h₁, where
H′ = 0, so ℓ = 0; for p₀ < h₀ − (q − q₀)e^M it is still in p < h₀ at time q (Lemma 1). B(q₀) = 0. Differentiating,
and integrating (Z − 1)∂_{p₀}∂_qP by parts (no boundary term, Z = 1 outside a compact set),
dB/dq = ∫(∂_qZ ∂_{p₀}P − ∂_{p₀}Z ∂_qP) dp₀. By Hamilton's equations the integrand is −∂_{p₀}[h̃(P, Z, q)] (the flux
identity of S2), so dB/dq = −[h̃]_{p₀ → −∞}^{p₀ → +∞}. At both ends Z = 1; for p₀ → +∞, H = ΔH and h̃ = −e^{2ΔH J(q)},
for p₀ → −∞, h̃ = −1. So dB/dq = e^{2ΔH J(q)} − 1. ∎

**Corollary H1 (proved; S3).** If Φ ≡ 0 and ΔH = 0, then ∫(e^{2ΔJ H(p)} − 1) dp = 0. If Φ ≡ 0 and ΔJ = 0, then
∫(e^{2ΔH J(q)} − 1) dq = 0.

*Proof.* Take q ≥ j₁. There J = ΔJ, and ℓ along the rest of the geodesic solves dℓ/dp = 2ΔJ H′ with ℓ(+∞) = 2Φ, so
ℓ = 2Φ + 2ΔJ(H(P) − ΔH) (S3). If ΔH = 0 and Φ ≡ 0, e^ℓ − 1 = f(P) with f = e^{2ΔJ H} − 1 of compact support, and
B(q) = ∫f(P(q, p₀)) ∂_{p₀}P dp₀ = ∫f(p) dp, because P(q, ·) is C¹ with P → ±∞ as p₀ → ±∞ (an antiderivative of f
composed with P; monotonicity is not needed). Proposition H gives B(q) = 0. If ΔJ = 0 and Φ ≡ 0, ℓ = 0 for q ≥ j₁,
so 0 = B(q) = ∫(e^{2ΔH J} − 1) dq′, and J = 0 outside [j₀, j₁]. ∎

**Corollary H2 (proved).** If ΔH = 0, ΔJ ≠ 0 and ΔJ ∫H dp ≥ 0, then Φ ≡ 0 forces H ≡ 0, so K ≡ 0. The mirror holds with
ΔJ = 0, ΔH ≠ 0, ΔH ∫J dq ≥ 0. *Proof.* e^x − 1 ≥ x with equality only at x = 0, so
∫(e^{2ΔJ H} − 1) dp ≥ 2ΔJ ∫H dp ≥ 0, with equality only if H ≡ 0; H1 needs equality. ∎

H2 needs no sign condition at the corners. It covers, for example, every H that is a nonnegative bump when ΔJ > 0, and
every H with ∫H = 0. Together with Theorem C it leaves the cases listed in Answer (c).

## 4. What stays open

### 4.1 Wild corners

Not covered by Theorem C or Corollary H2: data for which, at each of the two corners, every applicable pair has a member
whose sign changes accumulate at the corner, and for which ∫(e^{2ΔJ H} − 1) dp = 0 (if ΔH = 0) or
∫(e^{2ΔH J} − 1) dq = 0 (if ΔJ = 0). With ΔH = 0 and ΔJ ≠ 0, for instance, H must change sign infinitely often near h₁⁻
(or H′ near h₁⁻ and J′ near j₀⁺), the same at the corner (h₀, j₁), and meet the integral condition. Near the corner
(h₁, j₀), with x = h₁ − p₀, Φ = 0 reads

    ∫ H(P_x(q)) J′(q) dq = 0 for all small x > 0,   P_x(q) = h₁ − x + (q − j₀) + O(sup|σ| + sup|ℓ| on the corner square),

a first-kind Volterra equation for J′ whose kernel H(P_x(q)) differs from the convolution kernel H(h₁ − x + q − j₀) by
a deformation that depends on H and J themselves. For the convolution kernel, Titchmarsh's theorem gives uniqueness.
For other kernels that vanish to infinite order on the diagonal the usual route to uniqueness (differentiate until the
diagonal value is nonzero, then use a second-kind equation) is closed, and no uniqueness theorem for this class is used
here, so the linear theorem does not transfer by itself. **Conjecture:** Φ′ ≡ 0 forces K ≡ 0 for all data
of §1.

### 4.2 L′ ≡ 0 on an interval

The slices of the window of #170 §4 cross the supports of the two cross rectangles in their interior, not at a corner
of supp K, so Theorem C has no bearing on them. The analogue of Theorem C for slices only says that L′ ≠ 0 just after
the first slice that touches supp K, when H′ and J keep one sign near (h₀, j₀): L′(t) = 2∫H′(p)J(Q_t(p)) dp is then an
integral over a small corner triangle (by hand, not checked; the window of #170 is far from it). Proposition H concerns
the time q, not the slices, and gives no condition on L′. Exact existence stays **not decided**; #170's linear-order
existence (**proved**) and corrected residual 2.8e-9 (**numerical evidence**) stand.

### 4.3 What the ill-posed linearization implies

The derivative of the window residual δH ↦ L′[H + δH, J] at #170's planted data is T δH = 2(δH ∗ J′) on the window.
Since J′ ∈ C_c^∞, T is compact from any C^k or Sobolev space of δH into C⁰ of the window. *Implies:* its range is not
closed and it has no bounded inverse on its range, so the implicit function theorem and Newton–Kantorovich do not apply
at the planted data; Nash–Moser does not either, because the inverse of a convolution with a C^∞ kernel, where it
exists, loses all derivatives rather than a fixed number, so no tame estimate holds. A residual floor such as #170's
2.8e-9 is what a first-kind equation with a smoothing operator produces, solvable or not. *Does not imply:* that no exact
solution exists. Existence concerns the range of the nonlinear map, possibly at data far from the planted ones. The
linear problem itself shows the gap: (F ∗ G) = 0 on an interval is an equation for the same ill-posed operator, and
#170 §4 solves it exactly by a translation cancellation, not by inversion.

The same applies to (a). The linear map F ↦ F ⋆ G is injective (Paley–Wiener) and compact, so inf ‖F ⋆ G‖/‖F‖ = 0: a
numerical search would find arbitrarily small residuals for a problem that has no solution. Theorem C is qualitative for
the same reason (Φ ≠ 0 near the corner, with no lower bound), and the numerical checks below illustrate it; they do not
measure how far data are from Φ′ ≡ 0.

## 5. Checks and controls

Criteria were fixed in the raw README (`negative-mass-raw/I435-mac/README.md`) before the run of record; the development
runs that set them are listed there and in §8. Run of record: script 6ffb9aa, `run_01_checks.log` (stdout in
[`planar_phi435_output.txt`](planar_phi435_output.txt)), 10 min of wall time at nice 10 on a loaded machine. From the
worktree root:

    nice -n 10 ~/Source/negative-mass/.venv/bin/python notes/warp/planar_phi435.py --no-controls

| check | what | criterion | result |
|---|---|---|---|
| S1 | Christoffel symbols, p- and q-time geodesic systems | residuals 0 | pass, all 0 |
| S2 | Hamilton's equations, flux identity, end values, dB/dq | residuals 0 | pass, all 0 |
| S3 | parts identity, late-region ℓ, its limit, Z on the late curve | residuals 0 | pass, all 0 |
| N0 | S″ against a difference of S′ | ≤ 1e-8 | pass, 1.6e-11 |
| N1a | planted area rule, Theorem E data (right side ≠ 0) | ≤ 1e-9, spread ≤ 1e-10 | pass, 1.7e-13, spread 1.4e-13 |
| N1b | planted area rule, bump (right side 0, focusing) | ≤ 1e-9, spread ≤ 1e-10 | **fail**, 3.6e-9 at q_f = 1.5, spread 3.6e-9 |
| N2 | Φ/ε² against Φ₂ (no ODE) | ≤ 1e-3 at ε = 0.005, log2 ratio in [1.8, 2.2] | pass, 5.65e-4, 2.0000 |
| N3 | corner signs of Theorem C, ε = 0.05, 0.5, 1; routes (a), (b) | signs as predicted, premise at 3 smallest x, ≤ 1e-9 | pass, all signs as predicted, 3.2e-10 |

N1b at q_f = 0.5 and 3.0 met the criterion (2e-16, 2.1e-11); at q_f = 1.5, 800 panels gave B = −8.7e-8 against 0
with scale 24.4, and 1600 panels agreed with 0 to about 1e-11 of the scale (the spread equals the error). A post hoc
diagnosis at q_f = 1.5 (`diag_n1b.log`; not a check, the criterion is not changed) points to the quadrature in p₀, not
the ODE:

| panels | rtol | B | relative to the scale |
|---|---|---|---|
| 600 (dev12) | 1e-12 | +2.5e-9 | 1.0e-10 |
| 800 | 1e-12 | −8.673e-8 | 3.6e-9 |
| 800 | 1e-13 | −8.674e-8 | 3.6e-9 |
| 1000 | 1e-12 | −3.0e-9 | 1.2e-10 |
| 1200 | 1e-12 | −1.2e-10 | 5.0e-12 |

The tolerance of the ODE changes B by 6e-12; the panel count moves it non-monotonically. Where the geodesics focus,
|∂P/∂p₀| reaches 23 at q_f = 1.5, so the integrand varies in p₀ on scales that much shorter than H's; uniform panels
do not follow that, and 800 panels hit a bad case. So N1b does not confirm the sum rule to 1e-9 at the declared
resolution; it confirms it to 3.6e-9 of the scale, and every other resolution tried agrees with 0 to ≤ 1.2e-10.
Proposition H itself rests on the proof and S2, not on N1b.

Controls, each run once (`run_02_controls.log`, same script):

| `--mutate=` | check | exit | fired |
|---|---|---|---|
| metric-exp1 | S1 | 1 | yes (Γ^p_pp, Γ^q_qq wrong; dℓ/dp, q″ residuals nonzero) |
| ham-sigma | S2 | 1 | yes |
| late-sign | S3 | 1 | yes |
| d2-drop | N0 | 1 | yes, 1.36 |
| area-noflux | N1a | 1 | yes, relative difference 1.0 |
| lin-shift | N2 | 1 | yes, 1.02 |
| corner-flip | N3 | 1 | yes, every ε and corner |
| area-exp2 | N1b | 1 | uninformative: N1b fails without it; it moves B by 0.25 of the scale |
| area-exp2, post hoc on N1a (`run_03_control_exp2_N1a.log`) | N1a | 1 | yes, 0.86 |

The values of N3 at the smallest distance scale as ε² between ε = 0.05 and 0.5 (1.975e-10, 1.975e-8): there the corner
is in the linear regime. At ε = 1, DOP853 printed overflow warnings in exp for the corner (0, 7) batch; the
steps were rejected and the two routes still agree to 3.5e-11.

## 6. What the code proves, and what is assumed

*Proved by hand (the code tests, does not prove):* Lemmas 1–3, Theorem C, Corollaries C1 and C2, Proposition H,
Corollaries H1 and H2.

*Checked symbolically (sympy, undefined H, J, P, Z):* the Christoffel symbols of g₂ and the p- and q-time geodesic
systems with ℓ = ln(w/√2) (S1); Hamilton's equations of h̃ = −e^{2σ}/Z, the flux identity, the end values of h̃ and
dB/dq = e^{2ΔH J} − 1 (S2); d[H J(Q)] = H′J dp + HJ′ dq, the late-region ℓ and its limit, and Z on the late curve when
Φ = ΔH = 0 (S3).

*Numerical evidence:* N1a (the sum rule on Theorem E's data, where the right side is nonzero, to 1.7e-13), N1b (a bump
with ΔH = 0, whose geodesics focus: failed as declared, 3.6e-9 against 1e-9, quadrature; §5), N2 (Φ/ε² against its
leading order, computed without the ODE), N3 (the predicted corner signs at three amplitudes, and the two forms of Φ of
Lemma 3 against each other).

*Assumed:* the setup of #170 §1 (C^∞ data, H = J = 0 on (−∞, 0], compact supports of H′, J′); the covering facts of
#170 Theorem A used in Corollary C1. Quadrature and DOP853 errors are spreads over two resolutions, not enclosures.

*Not claimed:* anything about data with wild corners beyond Corollary H2 (conjecture); exact L′ ≡ 0 on an interval.

## 7. Proposed replacement text for `planar_equal_limits.md` (not applied)

**§10, task 1, replace by:**

> 1. *Partly done by #435* ([`planar_phi435.md`](planar_phi435.md)). Φ′ ≡ 0 forces K ≡ 0 at every amplitude when, at
>    the corner (h₁, j₀) of supp K, H′ and J (or, if ΔH = 0, H and J′) keep one sign, or at the corner (h₀, j₁), H and
>    J′ (or, if ΔJ = 0, H′ and J) do (Theorem C), and when ΔH = 0, ΔJ ≠ 0, ΔJ ∫H dp ≥ 0, or the mirror (Corollary H2),
>    **proved**. Left open: data whose sign changes accumulate at both corners and that meet ∫(e^{2ΔJ H} − 1) dp = 0
>    (or the mirror), for instance by a finite-amplitude form of Titchmarsh's convolution theorem; and whether L′ ≡ 0 on
>    an interval is exactly attainable (**not decided**).

**Status text that changes:**

- §2, last sentence after Corollary A2 ("For finite amplitude the statement Φ′ ≡ 0 ⇒ K ≡ 0 is **not decided**."):
  "At finite amplitude Φ′ ≡ 0 ⇒ K ≡ 0 is **proved** for data that keep one sign near one corner of supp K and for
  ΔH = 0, ΔJ ∫H ≥ 0 or the mirror ([`planar_phi435.md`](planar_phi435.md), Theorem C, Corollary H2); it is **not
  decided** for data whose sign changes accumulate at both corners. The example of §4 has a global chart for no ε."
- Answer (a), after "so no such family has a global chart.": "At finite amplitude the same holds for data that keep one
  sign near one corner of supp K, in particular for the data of §4 at every ε (#435, Theorem C, **proved**)."
- §4, "The chart of the corrected data is a slab chart", after "so by Proposition 2 and Theorem A (ii) the chart is not
  global": "(at every ε and for every correction supported in [5, 9]: Theorem C (iii) of
  [`planar_phi435.md`](planar_phi435.md) gives Φ < 0 near s = 7/√2, **proved**)".
- §6, "Assumed, not tested", item 5, replace by: "A global chart for the corrected data is excluded at every ε by
  Theorem C (iii) of [`planar_phi435.md`](planar_phi435.md) (**proved**; the correction does not touch the corner
  (0, 7)); the numerical θ_∞ at ε = 0.05 (both signs, ±1.16e-2 ≈ 4.6 ε²) agrees."
- §6, "Not claimed": replace "anything about finite-amplitude Φ′ ≡ 0" by "finite-amplitude Φ′ ≡ 0 for data whose sign
  changes accumulate at both corners (#435)".

- Answer, last sentence of the first paragraph ("A global chart with equal limits at every t is excluded at leading
  order and is **not decided** beyond it."): "A global chart with equal limits at every t is excluded at leading order,
  and for these data at every ε (#435, Theorem C, **proved**); for data whose sign changes accumulate at both corners of
  supp K it is **not decided**."
- The proposed `planar_closure.md` table in #170 §7, row "equal limits (L2) for every t ∈ ℝ, nonlinear": as below.

**Suggested for `planar_closure.md` §5 (not part of this task's files):**

- Row "global PG chart for K of both signs", answer: append "; none at any amplitude for data with ΔHΔJ = 0 that keep one
  sign near one corner of supp K, or with ΔH = 0, ΔJ ∫H ≥ 0, or the mirror (#435)". Status stays **proved**.
- Row "equal limits (L2) for every t ∈ ℝ, nonlinear", answer: "needs ΔHΔJ = 0 and, for a global chart, Φ ≡ 0; with a
  global chart excluded at linear order and, at every amplitude, for data that keep one sign near one corner of supp K or
  have ΔH = 0, ΔJ ∫H ≥ 0, or the mirror (#435, **proved**)". Status: "**not decided** for data with wild corners".

## 8. Discrepancies and slips

- The brief for #435 writes "Φ′ ≡ 0 (equivalently ΔHΔJ = 0)". The two are not equivalent: Φ′ ≡ 0 implies ΔHΔJ = 0
  (Φ runs from 0 to ΔHΔJ), not conversely. The question answered here is Φ′ ≡ 0 for data with ΔHΔJ = 0.
- Two commit titles on the branch exceed the 72-character limit of AGENTS.md (a007dae, 78; 3195afd, 73). They were
  pushed before the length was checked and are not amended (pushed commits are not rewritten).
- Development changes before the raw README (all in `I435-mac/dev`): N0's step and tolerance; N1's panel counts, the
  dropped ε = 1 case, and the live data at ε = 0.5 replaced by a bump (cost: 11 min at 1000/2000 panels, spread
  1.97e-10 at q_f = 3.5 against the spread tolerance 1e-10); N2's amplitudes; N3's distances and tolerances, and rtol
  1e-13 for N3's profile. Each is listed in the raw README with the values that prompted it.
- N1b, the planted area rule on focusing bump data, failed as declared in the run of record (3.6e-9 against 1e-9, and
  the spread 3.6e-9 against 1e-10). The cause found post hoc is the uniform quadrature in p₀ (§5); the criterion and
  the code were not changed after the run. Its control `area-exp2` was therefore uninformative on N1b and was run once
  more, post hoc, on N1a, where it fires.
- N3's smallest distance in the development runs (x = 0.05) could not be computed reliably in double precision (a
  value −4.2e-37 with atol 1e-13; smaller atol did not finish in 5 min); the run of record starts at x = 0.2, so the
  theorem's "every interval just above s_BR" is sampled only down to 0.2/√2 from the corner.
- At ε = 1, DOP853 printed overflow warnings in exp for the (0, 7) batch of N3; the results passed.

## 9. Recommended tasks

1. Wild corners: decide Φ′ ≡ 0 ⇒ K ≡ 0 for data whose sign changes accumulate at both corners (with ΔH = ΔJ = 0, or
   with the integral of Corollary H1 equal to 0). A route: a uniqueness theorem for the corner Volterra equation of §4.1,
   using that its kernel is a convolution kernel deformed by O(sup|σ| + sup|ℓ|) on the corner square.
2. Lean (#135, as in #170 §8): Lemma 3, Theorem C (elementary, given Lemma 1 and the intermediate value theorem) and
   Proposition H (Hamilton's equations, one integration by parts) are short.
3. N1b: rerun the planted area rule with panels placed by |∂P/∂p₀| (or adaptive quadrature in p₀) and a declared
   criterion, to turn the bump case into a passing planted check.
4. An exact construction or an obstruction for L′ ≡ 0 on an interval that does not go through the ill-posed
   linearization, for instance an identity for the slices analogous to Proposition H.
