# Equal limits for closure-passing planar shifts: when the chart is global, and an interval of equal limits

November 2026, issue [#170](https://github.com/nmoinvaz/negative-mass/issues/170). Script
[`planar_equal_limits.py`](planar_equal_limits.py), its stdout [`planar_equal_limits_output.txt`](planar_equal_limits_output.txt).
It continues [`planar_closure.md`](planar_closure.md) (#161), §3 (Theorem E) and §4 (L2). The script is standalone: it
imports numpy and scipy only and does not import `planar_closure.py`.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**, **conditional**,
**conjecture**, **not decided**. Error estimates in the output are spreads over two resolutions, not enclosures.

## Answer

**(a) The chart is global exactly when A > 0 until the geodesic leaves the lump and the late-time slope is nonnegative.**
For H, J smooth with H = J = 0 on (−∞, 0] and H′, J′ of compact support, the normal geodesics of S₀ = {p + q = −2} give a
global Painlevé–Gullstrand (PG) chart iff A > 0 along every geodesic up to its exit from supp K *and* Φ′ ≥ 0, where
A_τ(∞, s) = 2Φ′(s) and Φ(s) = ∫H′(p)J(q_s(p))dp (Theorem A, **proved**). K ≥ 0 gives A ≥ 1; K ≤ 0 on a geodesic with K ≢ 0
there always focuses; for mixed signs a Sturm bound gives no focusing before τ_a + π/(2√κ), and the closed-form version
π/(2√κ_cf) is a lower bound for the first focusing time (Proposition 4, **proved**; ratios 6.7 and 5.8 against the
measured first focusing time on two data sets, and 1.16 and 1.07 per geodesic, **numerical evidence**).
∫A_τ(∞, s)ds = 2ΔHΔJ (**proved**), so equal limits at late times need Φ ≡ 0; for a family (εH̃, εJ̃) with ΔH̃ΔJ̃ = 0
this forces H̃′ ≡ 0 or J̃′ ≡ 0 (Corollary A2, **proved**), so no such family has a global chart. At finite amplitude the same
holds for data that keep one sign near one corner of supp K, in particular for the data of §4 at every ε (#435, Theorem C,
**proved** (independent review pending, #585)).

**(b) ∫K dx = 0 can hold on every slice of an interval of times, at linear order exactly, and beyond it to numerical
accuracy; exact existence is a conjecture.** With H = H₁(p) − H₁(p − D), J = J₁(q) + J₁(q − D), the linear-order
∫K dx = 2√2 ε²(H′∗J′)(c) vanishes identically for c ∈ (3, 12) while K ≠ 0 for c ∈ [6, 9] (**proved**; 6.9e-18 against a
scale 3.3e-2). At ε = 0.05 the uncorrected data leave max |L′| = 4.37e-5 on the window c ∈ (6.6, 8.4) (R = 7.0 ε⁴), and a
correction δH of 44 smooth bumps with |δH| ≤ 0.052 ε reduces it to 2.76e-9, with max |∫K dx| = 1.85e-7 (**numerical
evidence**, tolerances fixed first). The chart of the corrected data is a slab chart (A > 0 for t < 92.9), not a global
one. A global chart with equal limits at every t is excluded at leading order, and for these data at every ε (#435, Theorem C,
**proved** (independent review pending, #585)); for data whose sign changes accumulate at both corners of supp K it is **not decided**.

## 1. Setup and exact identities

Data: H, J ∈ C^∞(ℝ), H = J = 0 on (−∞, 0], H′ and J′ of compact support (so H, J are constant beyond a finite point;
ΔH = H(+∞), ΔJ = J(+∞)). σ = HJ, g₂ = −2e^{2σ} dp dq, K = 2H′J′e^{−2σ}, R = K g₂, so closure holds for every H, J
([`planar_closure.md`](planar_closure.md) §1). On p + q ≤ 0 one has σ = 0 and g₂ is flat. S₀ = {p + q = −2} is parametrized
by arclength s: p = −1 − s/√2, q = −1 + s/√2. E(τ, s) = (p, q) is its unit normal geodesic map, A the Jacobi field
(A_ττ = KA, A(0) = 1, A_τ(0) = 0), t = τ, and

    L(t) = ∫A ds,  L′ = ∫A_τ ds = b_− − b_+,  L″ = ∫KA ds = ∫K dx.

"Equal limits on an interval" means L′ ≡ 0 there. Write F = H′, G = J′ and c = p + q = √2 t − 2 on the flat part.

**Proposition 1 (geodesics; proved).** With w = 1/ṗ the geodesic equations and 2e^{2σ}ṗq̇ = 1 read ṗ = 1/w,
q̇ = w e^{−2σ}/2, ẇ = 2H′(p)J(q), w(0) = √2. Since dτ = w dp, d ln w = 2H′(p)J(q) dp, so

    w = √2 exp(2 ∫ H′(p) J(q) dp) > 0.

J is bounded and ∫|H′| is finite, so ln w stays within 2 sup|J| ∫|H′| of ln √2 and w can neither vanish nor blow up in
finite time. Hence the geodesic is complete and ṗ, q̇ > 0 for all τ, and (p + q)˙ ≥ 2√(ṗq̇) = √2 e^{−σ} ≥ √2 e^{−σ⁺}
with σ⁺ = max(max σ, 0). Both p and q leave supp H′ and supp J′ in finite time, so K = 0 on each geodesic after an exit
time τ_ex(s), and A is affine there. The Jacobi field is A = −p_s w = −p_s/ṗ, and the Jacobian of (τ, s) ↦ (p, q) is
p_τ q_s − p_s q_τ = +A e^{−2σ}. *Discrepancy with the printed* `planar_closure.md` §3: it prints A = p_s/ṗ and the Jacobian
−A e^{−2σ}. At τ = 0, p_s = −1/√2, so both printed signs are reversed. Theorem E uses only A ≠ 0 and is unaffected. P2
tests A = −p_s/ṗ against the Jacobi ODE.

**Proposition 2 (late-time identity; proved).** Let Φ(s) = ∫H′(p)J(q_s(p))dp along the geodesic s. Then
w_∞(s) = √2 e^{2Φ(s)}, A_τ(τ, s) = θ_∞(s) = 2Φ′(s) for τ ≥ τ_ex(s), Φ(−∞) = 0, Φ(+∞) = ΔHΔJ. Hence

    ∫θ_∞(s)ds = 2ΔHΔJ.

*Proof.* After the exit p is affine in τ with slope 1/w_∞(s), so p_s = α(s) + τ ∂_s(1/w_∞) and A = −p_s w_∞ has
A_τ = w_∞′/w_∞ = ∂_s ln w_∞ = 2Φ′. For s → −∞ the geodesic starts beyond supp H′ in p, so Φ = 0. For s → +∞ it starts
beyond supp J′ in q, so J(q) = ΔJ along the part with H′ ≠ 0 and Φ = ΔJ ∫H′ = ΔHΔJ. ∎ The identity does not need A > 0:
P3 checks it for data whose A passes through 0 (min A = −0.98).

**Proposition 3 (slab chart and pushforward; proved).** Let A > 0 on [0, t] × ℝ. Then p_s = −Aṗ < 0 and
q_s = −p_s q̇/ṗ > 0, so each slice Σ_τ is the graph q = Q_τ(p) of a decreasing function defined for all p (for |s| large the
geodesics are the straight lines of the flat region). ∂_τ Q_τ(p) = A e^{−2σ}/(−p_s) > 0, so the slices are strictly
nested, E is injective on (−∞, t] × ℝ, and it is a diffeomorphism onto {q ≤ Q_t(p)}. Since A dτ ds = e^{2σ} dp dq, we have
K dArea = 2H′(p)J′(q) dp dq and

    L′(t) = ∫₀ᵗ∫KA ds dτ = 2∬_{q<Q_t(p)} H′(p)J′(q) dp dq = 2∫H′(p) J(Q_t(p)) dp.

To leading order in the amplitude Q_t(p) = c − p, so L′(c) = 2(H′∗J)(c) and L″(c) = 2√2 (F∗G)(c). (Theorem E's
L′ = 2∬H′J′ over the part of the plane below the slice is this identity with H′J′ ≥ 0.) P1 reproduces it for the planted
data, P5 and P6 use the linear form.

## 2. (a) When is the chart global?

**Theorem A (proved).** For data as in §1 the map E is a diffeomorphism of ℝ² onto ℝ² (a global PG chart) iff
(i) A > 0 on {τ ≤ τ_ex(s)} for every s, and (ii) Φ′(s) ≥ 0 for every s.

*Proof.* If E is a diffeomorphism its Jacobian A e^{−2σ} ≠ 0, so A > 0 (A(0) = 1); A affine after τ_ex then forces
θ_∞ ≥ 0. Conversely (i) and (ii) make A > 0 for all τ (an affine function with nonnegative slope and a positive value at
τ_ex). E is then a local diffeomorphism. It is proper: if E(τ_n, s_n) stays in a compact set, the bounds p₀ ≤ P and q₀ ≤ Q
bound |s_n| (p and q increase along the geodesic), (p + q)˙ ≥ √2 e^{−σ⁺} bounds τ_n above, and for τ_n < 0 the geodesics
are straight lines of the flat region p + q ≤ 0. A proper local diffeomorphism ℝ² → ℝ² is a covering, hence a
diffeomorphism. ∎

**Corollary A1 (necessary conditions; proved).** If the chart is global then Φ is nondecreasing and ΔHΔJ ≥ 0. If
ΔHΔJ = 0 then Φ ≡ 0, hence θ_∞ ≡ 0.

**Corollary A2 (families with ΔHΔJ = 0; proved).** Let H = εH̃, J = εJ̃ with ΔH̃ΔJ̃ = 0, H̃, J̃ fixed as in §1. If the chart
is global for every small ε > 0, then H̃′ ≡ 0 or J̃′ ≡ 0.

*Proof.* On a flat geodesic q − p = √2 s, so Φ(s; ε) = ε²∫H̃′(p)J̃(p + √2 s)dp + O(ε⁴) and
θ_∞/ε² → 2√2 ∫H̃′(p)J̃′(p + √2 s)dp = 2√2 (F̃⋆G̃)(√2 s), the cross-correlation (the geodesics depend smoothly on ε and
Φ′ has support in a fixed compact s-range, so the remainder is O(ε²) uniformly). By A1, θ_∞ ≡ 0 for every ε, so
F̃⋆G̃ ≡ 0. Its Fourier transform is conj(F̂̃)·Ĝ̃, a product of entire functions (Paley–Wiener), which vanishes only if one
factor does. ∎ So the example of §4 (ΔH = 0) has a global chart for no ε small enough. At finite amplitude Φ′ ≡ 0 ⇒ K ≡ 0
is **proved** for data that keep one sign near one corner of supp K and for ΔH = 0, ΔJ ∫H ≥ 0 or the mirror
([`planar_phi435.md`](planar_phi435.md), Theorem C, Corollary H2; independent review pending, #585); it is **not decided** for
data whose sign changes accumulate at both corners. The example of §4 has a global chart for no ε.

**Sufficient and necessary pieces.**

- K ≥ 0 (H′J′ ≥ 0): A ≥ 1 and θ_∞ = ∫KA dτ ≥ 0, so (i) and (ii) hold (Theorem E, **proved**).
- K ≤ 0 along a geodesic with K ≢ 0: A is concave with A_τ(0) = 0, so A_τ(τ_ex) < 0 and A reaches 0 at a finite time
  (**proved**). P4 on H = 0.8S(p), J = −0.8S(q): 130 of 240 sampled geodesics focus before t = 12 (the others either miss
  the lump or focus later; the script does not separate them).
- Mixed signs: (i) follows from the Sturm bound (§3) if every geodesic leaves the lump before it; (ii) is a separate
  condition on Φ.

## 3. Focusing time against a closed-form bound

**Proposition 4 (Sturm bound; proved).** Let A″ = KA, A(0) = 1, A′(0) = 0, K ≥ 0 on [0, τ_a] and K ≥ −κ on [τ_a, ∞) with
κ > 0. Then A(τ_a) ≥ 1, A′(τ_a) ≥ 0 and A(τ) ≥ A(τ_a)cos(√κ(τ − τ_a)) > 0 for τ_a ≤ τ < τ_a + π/(2√κ). So the first
focusing time of that geodesic is at least τ_a + π/(2√κ).

*Proof.* B = A(τ_a)cos(√κ(τ − τ_a)) solves B″ = −κB, B(τ_a) = A(τ_a), B′(τ_a) = 0. For W = A′B − AB′ one has
W′ = (K + κ)AB and W(τ_a) = A′(τ_a)A(τ_a) ≥ 0. Let τ* be the first zero of A in the interval, if any. On [τ_a, τ*), A > 0
and B > 0, so W′ ≥ 0, W ≥ 0 and (A/B)′ = W/B² ≥ 0, hence A ≥ B there; at τ* this gives A(τ*) ≥ B(τ*) > 0, a
contradiction. ∎

**Closed form.** K = 2H′J′e^{−2HJ} ≥ −κ_cf with κ_cf = 2 max(H′J′)₋ exp(2 max(HJ)₋), (x)₋ = max(−x, 0), and τ_a ≥ 0, so
every geodesic is focus-free for τ < π/(2√κ_cf). The per-geodesic form uses τ_a(s) and κ_s = −min_τ K along the geodesic.

| data | first focusing time | π/(2√κ_cf) | ratio | min per-geodesic T_f / (τ_a + π/(2√κ_s)) | focusing geodesics |
|---|---|---|---|---|---|
| NEG: H = 0.8S(p), J = −0.8S(q) (κ_cf = 18.415) | 2.4559 | 0.3660 | 6.71 | 1.1600 | 130 of 240 |
| DIP: the live data at ε = 0.5 (κ_cf = 5.437) | 3.8771 | 0.6737 | 5.76 | 1.0687 | 49 of 240 |

The closed-form bound is loose by a factor 6–7. The per-geodesic bound is within 7 % and 16 % of the measured
focusing time at its tightest geodesic. (P4; the bound is a lower bound in both columns.) The data with A < 0 in P3
(MIX, min A = −0.98) are not run through P4.

## 4. (b) Can ∫K dx = 0 hold on every slice of an interval?

**Linear order (proved).** With H → εH, J → εJ, Proposition 3 gives L″(c) = 2√2 ε²(F∗G)(c) + O(ε⁴). Let F₁ = H₁′,
G₁ = J₁′ with H₁ = ε[S(p) − S(p − d)], J₁ = εS(q), and Ψ = F₁∗G₁, supported in [0, d + 2]. Take

    H = H₁(p) − H₁(p − D),  J = J₁(q) + J₁(q − D).

The two cross terms F₁(p)G₁(q − D) and −F₁(p − D)G₁(q) convolve to ±Ψ(c − D) and cancel exactly, so
F∗G = Ψ(c) − Ψ(c − 2D), which is 0 for c ∈ (d + 2, 2D), whereas K ∝ F(p)G(q) ≠ 0 for p ∈ supp F₁(· − D), q ∈ supp G₁,
i.e. at c ∈ [D, D + d + 2]. For d = 1, D = 6: F∗G ≡ 0 on (3, 12) and K ≢ 0 on [6, 9]. The part c ∈ (3, 6) is dead
(K = 0: ΔH₁ = 0 and J = const, the slice runs through flat space). The window (6.6, 8.4) is live: min ∫|F||G|dp =
0.729 ε² (P5.live). The cancellation is exact: max |F∗G| = 6.9e-18 against max ∫|F||G| = 3.28e-2 (P5.cancel). This does
not contradict the Paley–Wiener statement of `planar_closure.md` §4 (3): F∗G ≡ 0 on all of ℝ forces F or G to vanish,
whereas here F∗G vanishes only on an interval.

**Nonlinear residual (numerical evidence).** At finite ε, Proposition 3 gives L′ = 2∫H′J(Q_t)dp with Q_t ≠ c − p. On the
window max |L′| = 4.372e-5 at ε = 0.05 and 7.022e-4 at ε = 0.1, log₂ ratio 4.0055, R/ε⁴ = 7.0 (P6). The ε² term is the
exact cancellation above, and the ε³ term vanishes because (H, J) → (−H, −J) leaves σ and K invariant, so L′ is even in
ε. The leading-order data are therefore not an exact chart (P6.nonzero: R = 7.0e-4 ≥ 1e-7).

**Correction (numerical evidence).** Add δH = ε³ Σⱼ xⱼ φⱼ(p), φⱼ = S(u)S(1 − u), u = (p − aⱼ)/0.2, 44 bumps tiling
[5, 9], to H. The linear response of L′ to δH is 2(δH∗J′)(c) (integration by parts). Its kernel J′ is a compactly
supported C^∞ function, so the Fourier transform decays faster than any power and the inverse is ill-posed. Four
Gauss–Newton steps with the frozen response and a Tikhonov parameter 1e-3 (relative to the largest singular value) on 41
fit points give a max |L′| on the fit grid of 4.37e-5, 5.24e-8, 2.80e-9, 2.85e-9, 2.86e-9. On 101 fresh points of
(6.6, 8.4): max |L′| = 2.762e-9 (tolerance 1e-7), quadrature spread 8.7e-12, max |L″| = max |∫K dx| = 1.849e-7 (tolerance
1e-6; uncorrected 1.510e-4), min ∫|K|A ds = 2.03 ε² (the window is live), and |δH| ≤ 0.0523 ε (P7). The floor of
about 2.8e-9 on the fit grid is not set by the Tikhonov parameter: in a development run of the control `lam-zero`
(parameter 1e-9, `dev/dev2_mut_lam-zero.log` in the raw folder, not of record) the fit-grid history ends at 2.72e-9, the
same floor, while the correction grows to 9.1 ε and the residual on fresh points worsens to 4.4e-8. Its cause (the finite
basis or the frozen Jacobian) is not analyzed.

**Conjecture (exact existence).** There are C^∞ data H, J with L′ ≡ 0 on an interval of t and K ≢ 0 there. The
linearization at the planted data is a convolution with a C^∞ compactly supported kernel; its inverse loses all
derivatives, so a Newton scheme does not close by a tame estimate. Whether another route does is **not decided**.

**The chart of the corrected data is a slab chart.** For t ≤ 13: min A = 0.8999 > 0 and L′(13) = 5.8e-13 (the sum rule
gives 0 for ΔH = 0), and K(13, s) = 0 for every geodesic, so A is affine afterwards. The late-time slope takes both signs
(min −1.155e-2, max +1.157e-2), so by Proposition 2 and Theorem A (ii) the chart is not global (at every ε and for every correction supported in [5, 9]:
Theorem C (iii) of [`planar_phi435.md`](planar_phi435.md) gives Φ < 0 near s = 7/√2, **proved** (independent review pending, #585)); A reaches 0 at t ≈ 92.9
(the window is t ∈ [6.08, 7.35]). The PG chart exists for t < 92.9 and b is defined there with b_+(t) = b_−(t) on the
window up to the numbers above.

**Band margin (numerical evidence).** Every L′ integrates s over the leading-order band [(a_J − b_H)/√2 − 0.05,
(b_J − a_H)/√2 + 0.05], while at finite amplitude q − p drifts by O(ε²). P8 recomputes L′ of the corrected data at the same
101 verification points with the margin 0.5 in place of 0.05 (s ∈ [−6.676, 5.450] against [−6.226, 5.000], 156 against
144 panels): the maximum difference is 3.681e-12 (tolerance 1e-10) and max |L′| is 2.760e-9 against 2.762e-9. The check was
added as amendment A1 after run_02 (raw README), its control `band-narrow` (margin −0.3) gives 1.425e-5.

## 5. Checks and controls

Runs of record, raw folder `I170-rpi5` of negative-mass-raw (stdout of all three in `planar_equal_limits_output.txt`):

| run | script | what | result |
|---|---|---|---|
| `run_01_P1` | c220346 | planted check P1 (posted on the issue first) | 4 of 4, exit 0, 2 s |
| `run_02_full` | c220346 | P0 to P7, then 22 controls | 24 of 24 checks, 22 of 22 fired, exit 0, 50 min |
| `run_03_P7P8` | 1e59af0 | P7 again (refactor) and P8, `--only=P7,P8 --no-controls` | 7 of 7, exit 0, 1119 s; P7 numbers identical to run_02 |
| `run_04_band-narrow` | 1e59af0 | `--mutate=band-narrow` | P8.band FAIL (1.425e-5), exit 1: fired, 495 s |

All on a Raspberry Pi 5 at nice 10, one process, one thread. 1e59af0 differs from c220346 by amendment A1 only
(`script_diff_A1.patch`): the fit block of P7 became the function `fit_x`, `Lprime` and `window_Lp` take a `margin`
argument (default 0.05), and P8 and `band-narrow` were added. P0 to P6 and the other 22 controls stand as run_02: 25 checks
and 23 controls in total. Checks only: `python3 notes/warp/planar_equal_limits.py --no-controls` (about 20 min, P7 and
P8 10.4 and 8.3 min); one control: `--mutate=NAME`; everything: no argument. Tolerances were written in the raw README
before the first run (P8's before its first unmutated run, as amendment A1); development runs of the same script
(`dev/` in the raw folder) gave the same numbers.

| check | what it tests | value | tolerance | controls |
|---|---|---|---|---|
| P0.deriv | profile derivative against a central difference | 7.5e-10 | 1e-8 | bump-deriv |
| P1.value | planted Theorem E: L′(10) − 4.5 | 3.55e-14 | 1e-9 | plant-h, kernel-sign |
| P1.spread | 48 against 96 panels | 6.9e-14 | 1e-10 | coarse-quad |
| P1.monotone, P1.Amin | L′ nondecreasing, A ≥ 1 | 0, 1.0 | 1e-12 | kernel-sign |
| P2.jacobian | A against −p_s/ṗ (fourth-order stencil), δ = 0.0025 | 1.49e-6 | 1e-5 | kernel-exp, jacobi-factor |
| P2.order | error ratio δ = 0.005 / 0.0025 | 16.15 | 12 to 20 | stencil-2nd |
| P3.sum | MIX (min A = −0.98): L′(13) − 2ΔHΔJ | 1.26e-14 | 1e-9 | sum-rule-half |
| P3.theta | A_τ(13, s) − 2Φ′(s) | 1.75e-7 | 1e-6 | theta-half |
| P4.estimator | first-zero routine on cos(√3.7 t) | 3.7e-13 | 1e-8 | zero-linear |
| P4.closed | first focusing time ≥ π/(2√κ_cf) | ratio 6.71, 5.76 | ≥ 1 | kappa-scale |
| P4.geodesic | per-geodesic Sturm bound | ratio 1.160, 1.069 | ≥ 1 | bound-pi |
| P5.cancel | max \|F∗G\| on (6.6, 8.4), relative | 2.1e-16 | 1e-12 | shift-D, lin-asym |
| P5.live | min ∫\|F\|\|G\| dp | 0.729 ε² | 0.1 ε² | dead-lin |
| P6.slope | log₂ R(0.1)/R(0.05) | 4.0055 | 3.8 to 4.2 | eps-flat |
| P6.nonzero | R(0.1) | 7.0e-4 | 1e-7 | dead-nonzero |
| P7.residual | max \|L′\| after correction, 101 fresh points | 2.76e-9 | 1e-7 | no-correction |
| P7.spread | 96 against 144 panels | 8.7e-12 | 1e-10 | coarse-b |
| P7.lpp | max \|L″\| = max \|∫K dx\| | 1.85e-7 | 1e-6 | no-correction |
| P7.live | min ∫\|K\|A ds | 2.03 ε² | 1e-3 ε² | dead-window |
| P7.amp | max \|δH\| | 0.0523 ε | 0.25 ε | lam-zero |
| P7.chart | min A (t ≤ 13), \|L′(13)\|, max_s \|K(13)\| | 0.8999, 5.8e-13, 0 | > 0, 1e-9, 0 | chart-early |
| P8.band | L′ of the corrected data, band margin 0.05 against 0.5 | 3.68e-12 | 1e-10 | band-narrow |

Outcomes of the 22 controls of the run of record: 22 fire on every named target check. Seven also fire a check that
the README did not name for them: `coarse-quad` (P1.value), `kernel-exp` and `jacobi-factor` (P2.order), `stencil-2nd`
(P2.jacobian), `dead-nonzero` (P6.slope), `lam-zero` and `coarse-b` (P7.lpp). Two controls leave a neighboring check
silent by construction:
`bound-pi` fires P4.geodesic and not P4.closed (the closed-form bound is loose by a factor 6.7), which is why
`kappa-scale` exists; `dead-lin` fires P5.live while P5.cancel passes (0 = 0). In the `no-correction` run the line
"uncorrected nan" is the unset reference value of the uncorrected L″ (cosmetic). No control was silent.

## 6. What the code proves, and what is assumed

*Proved by hand (the code tests, does not prove):* Propositions 1–4, Theorem A and Corollaries A1, A2, the exact
cancellation of the cross terms in §4, and the evenness of L′ in ε.

*Tested by the code at stated tolerances (numerical evidence at finite sample):* L′(10) = 2hj for the planted data
(P1); A = −p_s/ṗ (P2); ∫A_τ(∞, s)ds = 2ΔHΔJ and A_τ(∞, s) = 2Φ′ on data with A < 0 (P3); the closed-form and
per-geodesic focusing bounds on two data sets (P4); the exact cancellation of F∗G (P5); the ε⁴ scaling of the residual
(P6); the residual of the corrected data, its spread, ∫K dx, liveness, amplitude and the slab chart conditions (P7).

*Assumed, not tested:*

1. Gauss–Legendre and DOP853 error estimates are spreads over two resolutions, not enclosures. The integrands are C^∞
   with compact support, so the quadrature converges faster than any power of the panel width, but only the spread is
   certified.
2. Every L′ integrates s over the band [(a_J − b_H)/√2 − 0.05, (b_J − a_H)/√2 + 0.05], the leading-order range of
   geodesics that meet supp H′ × supp J′ (q − p = √2 s on flat geodesics). At finite amplitude q − p drifts by O(ε²); no
   check of P0 to P7 enlarges the band. P8 does so for the corrected data of P7 only (margin 0.5, difference 3.7e-12). For
   P2 to P6 the band is not tested; P1's agreement with the exact 4.5 (3.6e-14) covers the planted data.
3. The data are C^∞ steps S(x) = f(x)/(f(x) + f(1 − x)), f = e^{−1/x}; nothing here uses more than their values.
4. The statements about t > 13 (A affine, first focusing time 92.9) assume K = 0 for all geodesics at t = 13, which
   P7.chart checks on the integrated band only (item 2). P8 shows L′ is unchanged by a wider band; it does not evaluate
   K(13) outside the narrow band.
5. A global chart for the corrected data is excluded at every ε by Theorem C (iii) of [`planar_phi435.md`](planar_phi435.md)
   (**proved** (independent review pending, #585); the correction does not touch the corner (0, 7)); the numerical θ_∞ at ε = 0.05 (both signs,
   ±1.16e-2 ≈ 4.6 ε²) agrees.

*Not claimed:* exact existence of L′ ≡ 0 on an interval (conjecture); finite-amplitude Φ′ ≡ 0 for data whose sign changes accumulate at both corners (#435); the corner
theorem (dropped).

## 7. Proposed replacement text for `planar_closure.md` §4 and §5 (not applied)

**§4, replace the last paragraph ("The full nonlinear question … is made here.") by consequences 4–6:**

> 4. *Leading order, an interval of times* (#170). Equal limits on an interval do not contradict Paley–Wiener. For
>    H = H₁(p) − H₁(p − D), J = J₁(q) + J₁(q − D) one has F∗G = Ψ(c) − Ψ(c − 2D), which is 0 for c ∈ (d + 2, 2D) although
>    K ≠ 0 for c ∈ [D, D + d + 2] (`planar_equal_limits.md` §4, `P5`, **proved** at linear order).
> 5. *Beyond linear order* the leading-order data leave max |L′| = 7.0 ε⁴ on the window, and a Tikhonov Gauss–Newton
>    correction of H on 44 bumps reduces it to 2.8e-9 at ε = 0.05 (`P6`, `P7`, **numerical evidence**). Exact existence is a
>    **conjecture**.
> 6. *Global chart* (`planar_equal_limits.md` §2, Theorem A, **proved**): E is a diffeomorphism of ℝ² iff A > 0 along
>    every geodesic until it leaves the supports and Φ′ ≥ 0, where A_τ(∞, s) = 2Φ′(s) and ∫A_τ(∞, s)ds = 2ΔHΔJ. A family
>    (εH̃, εJ̃) with ΔH̃ΔJ̃ = 0 has no global chart for small ε unless K ≡ 0 (Corollary A2). For the corrected data the
>    chart is a slab chart: first focusing time 92.9.

**§5, replace the row "equal limits (L2), K of both signs, nonlinear" by:**

| question | answer | status |
|---|---|---|
| equal limits (L2) on an interval of t, K of both signs, linear order | exists: F∗G = Ψ(c) − Ψ(c − 2D) = 0 on (d + 2, 2D) with K ≢ 0 on [D, D + d + 2] | **proved** |
| the same, nonlinear | residual 7.0 ε⁴ before and 2.8e-9 after a 44-bump correction at ε = 0.05 | **numerical evidence**; exact existence a **conjecture** |
| global PG chart for K of both signs | iff A > 0 until exit and Φ′ ≥ 0 (Theorem A); none for a family with ΔH̃ΔJ̃ = 0 | **proved** |
| equal limits (L2) for every t ∈ ℝ, nonlinear | needs ΔHΔJ = 0 and, for a global chart, Φ ≡ 0; excluded at linear order | **not decided** |

**§3, correct two signs:** A = −p_s/ṗ (p_s = −1/√2 at τ = 0), and the Jacobian of (τ, s) ↦ (p, q) is +A e^{−2σ}.
Theorem E uses only A ≠ 0 and is unchanged.

## 8. Lemmas for Lean (#135)

For data H, J ∈ C^∞(ℝ), H = J = 0 on (−∞, 0], H′, J′ compactly supported, σ = HJ.

1. *Monotone geodesics* (Proposition 1): w = √2 exp(2∫H′(p)J(q)dp) > 0, so ṗ, q̇ > 0 for all τ.
2. *Late-time identity* (Proposition 2): A_τ(∞, s) = 2Φ′(s), Φ(−∞) = 0, Φ(+∞) = ΔHΔJ, so ∫A_τ(∞, s)ds = 2ΔHΔJ.
3. *Slab pushforward* (Proposition 3): if A > 0 on [0, t] × ℝ the slices are nested graphs and L′(t) = 2∫H′(p)J(Q_t(p))dp.
4. *Sturm bound* (Proposition 4): elementary Wronskian comparison.
5. *Theorem A*: a proper local diffeomorphism ℝ² → ℝ² is a diffeomorphism (a covering-space fact), with the late-time
   bounds of Proposition 1.
6. *Cancellation*: (Ψ(c) − Ψ(c − 2D)) = 0 for c < 2D when supp Ψ ⊂ [0, d + 2] and d + 2 < 2D.

No Lean statement is claimed for the corrected data (numerical evidence only).

## 9. Discrepancies and slips

- `planar_closure.md` §3 prints A = p_s/ṗ and the Jacobian −A e^{−2σ}; the correct signs are A = −p_s/ṗ and +A e^{−2σ}
  (§1). Reported to the coordinator; not edited.
- A first development version of P2 failed at its tolerance 1e-6: the fourth-order stencil truncates (3.8e-4, 2.4e-5,
  1.5e-6 at δ = 0.01, 0.005, 0.0025). The check was redesigned before the README (1e-5 at the finest step, plus P2.order).
  A first P7.spread failed at 48 against 96 panels (2.8e-9); the fit and verification now use 96 and 144.
- Other changes made after seeing development values (all before the README): the first live data set had lobe spacing
  1.5 and a dead dip in its window (now 1.0); a P5 test failed at 6e-10 on 64 panels (now 256 panels, relative 1e-16); a
  basis of wide correction bumps needed an amplitude 0.66 ε and stalled at 1.5e-8 (now 44 bumps of width 0.2).
- Seven controls fire extra checks; none was silent. The README named one target per control (three for `kernel-sign`,
  two for `no-correction`), so the extras are listed as observed, not predicted.

## 10. Recommended tasks

1. *Partly done by #435* ([`planar_phi435.md`](planar_phi435.md)). Φ′ ≡ 0 forces K ≡ 0 at every amplitude when, at the corner
   (h₁, j₀) of supp K, H′ and J (or, if ΔH = 0, H and J′) keep one sign, or at the corner (h₀, j₁), H and J′ (or, if ΔJ = 0,
   H′ and J) do (Theorem C), and when ΔH = 0, ΔJ ≠ 0, ΔJ ∫H dp ≥ 0, or the mirror (Corollary H2), **proved** (independent review pending, #585). Left open:
   data whose sign changes accumulate at both corners and that meet ∫(e^{2ΔJ H} − 1) dp = 0 (or the mirror); and whether
   L′ ≡ 0 on an interval is exactly attainable (**not decided**).
2. Replace the Tikhonov correction by an enclosure: a rigorous bound on the residual of the corrected data, not a
   spread over panels (the floor 2.8e-9 and its cause are open).
3. Lean #135: lemmas 1, 2, 4, 6 are short; 3 and 5 need the covering fact.
