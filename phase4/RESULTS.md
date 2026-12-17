# Phase 4: mass bounds with a signed source T = T₊ − T₋ (gap 6)

**Summary.** Witten's identity gives a bound on each slice: the mass is at least minus the phantom
sector's energy on that slice, weighted by |ε|². The bound is exact up to the gravitational gradient
term. On the Shirokov phantom star it is tight to 0.7 %. But it is **not a bound in terms of E₋ alone**,
and it is **not uniform in time**:
- The weight |ε|² is unbounded on compact phantom configurations. There are DEC-satisfying data with
  E₋ → 0 and M → −∞.
- E₋ is not conserved. The Bondi runaway pair is a configuration in which E₋ (and E₊) grow without
  bound at fixed total mass.

So as a *dynamical* statement ("a radiating system cannot lose more than X") the Witten argument
reduces to something close to trivial. It bounds the loss at time u by the phantom content at time u,
and nothing bounds that content. Unbounded loss is neither excluded nor shown.

Units G = c = 1. Scripts: `witten_bound.py`, `sobolev_bound.py` (outputs `*_output.txt`).

## 1. Witten identity with a signed source

Setup. (Σ, g, K) is a complete asymptotically flat initial data set (one end, g − δ = O(r^−q), q > ½,
K = O(r^−q−1), μ, J ∈ L¹). It is spin automatically in 3D. The source is μ = μ₊ − μ₋ and J = J₊ − J₋,
where μ± = T±(n, n) and J±_i = −n^a T±_ai are the normal projections of T±. **DEC sector by sector:**
μ± ≥ |J±|. ε₀ is a constant spinor at infinity with |ε₀| = 1, aligned with P so that the boundary term is
E − |P|. ε solves the hypersurface Dirac equation D̃ε = 0 with ε → ε₀. The boundary term E − P·ξ₀, and E − |P| for
ξ₀ = P/|P|, is checked for g − δ = O(r⁻¹), K = O(r⁻²) and ε − ε₀ = O(r⁻¹) (notes/warp/mass_bounds.md, "The boundary
term", #100). The wider class q > ½ rests on the standard argument.

The conventions are those of notes/warp/mass_bounds.md, "Conventions". The gammas are
γ⁰ = i diag(1, 1, −1, −1) and γ^j = [[0, σ_j], [σ_j, 0]], with ⟨a, b⟩ = a†b, and
∇̃_i = ∇_i + ½K_ij γ^jγ⁰ and D̃ = γ^i∇̃_i in an orthonormal frame e_j of Σ. That ∇̃ is the spacetime spin
connection restricted to the slice, after γ⁰ ↦ −γ⁰, for any lapse and shift with a conformally flat slice ψ⁴δ (#67)
or a diagonal slice diag(A², B², C²), also in its frame rotated about z (#86) (notes/warp/conventions.py, *checked
symbolically*), and for any slice by #67's hand argument (*proved*).

The Witten / Parker–Taubes identity (checked numerically below to 1.6×10⁻⁷, including normalisation) is

  E − |P| = (1/4π) ∫_Σ |∇̃ε|² dV + ∫_Σ T(ξ_ε, n) dV,  ξ_ε = |ε|² n + ξ⃗,  ξ⃗ = ξ^j e_j,  ξ^j = ⟨ε, γ⁰γ^j ε⟩.

ξ_ε is future causal, |ξ⃗| ≤ |ε|². Its time component |ε|² is not ⟨ε, γ⁰γ⁰ε⟩, which is −|ε|² in these
gammas. With J_i = −n^a T_ai as above, T(ξ_ε, n) = μ|ε|² − J·ξ⃗. The integrand identity, with its divergence
written out, holds pointwise on conformally flat and on diagonal slices, on the latter also in frames rotated about z
(notes/warp/mass_bounds.md, "The causal vector", #87, #99, #130).

Each T± satisfies the DEC, so T₊(ξ_ε, n) ≥ 0 and 0 ≤ T₋(ξ_ε, n) = μ₋|ε|² − J₋·ξ⃗ ≤ (μ₋ + |J₋|)|ε|².

**Lemma A (per slice).** If the Witten spinor exists, then
  E − |P| ≥ −∫_Σ T₋(ξ_ε, n) dV ≥ −∫_Σ (μ₋ + |J₋|) |ε|² dV ≥ −2 ∫_Σ μ₋ |ε|² dV.
The first inequality is an identity up to the two non-negative terms (1/4π)∫|∇̃ε|² and ∫T₊(ξ_ε, n).

*Existence caveat.* Parker–Taubes prove existence from the DEC of the *total* T (coercivity). With a
signed source, existence is an extra hypothesis: D̃ must have no decaying kernel. In the time-symmetric
case, existence follows from the κ < 1 condition of Lemma B.

*Normalisation caveat.* ξ is not normalised. |ε|² → 1 at infinity, but in the interior it can be
anywhere in (0, ∞). Nothing gives |ε|² ≤ 1 or |ε|² ≥ 1 in general. The examples below have |ε|² ≫ 1
inside compact phantom matter.

**Lemma A′ (conformally flat time-symmetric data, exact).** For g = ψ⁴δ and K = 0, ε = ψ⁻²ε₀ is an
explicit Witten spinor, by conformal covariance of the Dirac operator in n = 3. Then
  M = (3/2π) ∫ |∂ψ|² ψ⁻⁴ d³x + ∫ μ₊ ψ⁻⁴ dV − ∫ μ₋ ψ⁻⁴ dV,
so M ≥ −W₋, with W₋ := ∫ μ₋ ψ⁻⁴ dV. No existence assumption is needed, and all spherical data are
covered. The weight ψ⁻⁴ = (r_iso / r_areal)² is the local "redshift" factor.

**Lemma B (a priori bound, time-symmetric).** Take K = 0, so J = 0 and ε is a harmonic spinor. Let
S_g be the Sobolev constant, ∫|∇h|² ≥ S_g ‖h‖²_{L⁶(g)}. Let a = ‖μ₋‖_{L^{3/2}(g)} and E₋ = ∫ μ₋ dV_g. If
  κ := 8πa / (3 S_g) < 1,
then the Witten spinor exists and
  **M ≥ −E₋ / (1 − κ).**

*Proof sketch.* Put u = |ε| and v = u − 1 ∈ L⁶. The refined Kato inequality for harmonic spinors in 3D
gives |∇ε|² ≥ (3/2)|∇u|². The identity gives 4πM ≥ (3/2)∫|∇v|² − 4π∫μ₋u². For any t > 0,
u² ≤ (1 + 1/t) + (1 + t)v². Hölder and Sobolev then give ∫μ₋v² ≤ (a/S_g)∫|∇v|². Choose 1 + t = 1/κ: the
gradient terms cancel and 1 + 1/t = 1/(1 − κ). The same estimate with ε₀ = 0 shows that D has no
decaying kernel, which gives existence (Fredholm, index 0).

For g = ψ⁴δ, S_g ≥ 3(π/2)^{4/3} (inf ψ / sup ψ)². With the plain Kato inequality the constant is
4πa/S_g instead. This is the spinor analogue of Shi–Tam's L^{3/2} bound (§5), and it carries the same
weakness: it needs the phantom sector to be dilute in L^{3/2}. Once κ ≥ 1 it says nothing, and §3(b)
shows that this is unavoidable.

**Lemma B′ (K ≠ 0; added 2026-12-17, #13; full text `phase4/lemma_b_k13.md`).** Put w = (|J| − μ)₊, k = ½|K|_op,
A = 8π‖w‖_{3/2}/(3S_g), B = ‖k‖²_{L³}/S_g, κ(s) = A/(1−s) + B/s and κ_K = min_s κ(s) = (√A + √B)². If κ_K < 1, the
Witten spinor exists and, for every s with κ(s) < 1,
  E − |P| ≥ −[ ∫w + (3(1−s)/(8πs)) ∫k² ] / (1 − κ(s)).
The proof replaces the refined Kato inequality by a version shifted by K: for D̃ε = 0, |∇̃ε|² ≥ (3/2)|∇|ε| − q|², with
q_i = ½K_ij ξ^j/|ε| and |q| ≤ k|ε|. The 3/2 and the factor k are both sharp. The second numerator term, from the K potential,
does not appear for K = 0; there the bound is Lemma B with w = (−μ)₊ ≤ μ₋. Status: *proved* by hand given the Witten identity
of this section, algebra *checked symbolically*, existence *conditional* on the Fredholm index-0 statement quoted from
HKP (arXiv:2612.03733, Prop. 3.5). On the boosted phantom star (slice t = vx, E − |P| = −γ(1+v)|M|) the bound is valid
at every tested v from 0 to 0.97 and is tight to 0.12 % at v = 0. At v = 0.9 it is 1.5 times the true value (at s*). At
v = 0.98, κ_K = 1.68 and it is empty. Scripts `lemma_b_k13.py`, `lemma_b_k13_boost.py` (outputs `*_output.txt`).

**Theorem C (conformal weight, K = 0; added 2026-12-17, #14; full text `phase4/weight14.md`).** Put L = −8Δ_g + R,
Q(f) = ∫(8|∇f|² + Rf²)dV_g. If Q is coercive (Q > 0 on Ḣ¹∖0, the Yamabe constant is positive), there is a unique u > 0 with Lu = 0, u → 1, and ĝ = u⁴g is scalar-flat, so
  M = ∫μ u dV_g + m(ĝ) ≥ ∫μ u dV_g ≥ −∫μ₋ u dV_g,
with m(ĝ) ≥ 0 by the positive mass theorem. Conversely u > 0 exists only if Q is coercive. (Corrected 2026-12-17: the first posting assumed only Q > 0 on C_c^∞, which is too weak
in the critical case, `weight14.md` §3.) A sufficient condition is
κ_c = 2π‖μ₋‖_{3/2}/S_g < 1, and κ_c = (3/4)κ, so it admits κ up to 4/3. The weight is u (Lemma A's is |ε|²). On
g = ψ⁴δ, u = ψ⁻¹ whenever ψ > 0, so Q is coercive automatically and the bound is an equality, M = ∫μ̃ d³x, at every |M| for which g
is a metric (W₋ ≫ |M| there). On Brill data g = ψ⁴[e^{2q}(dρ² + dz²) + ρ²dφ²] with signed μ (21 rows, shells and a phantom star) the bound
holds, M − ∫μu = 2a_w > 0. A control g = ĝ with Q < 0 violates it, so Q > 0 cannot be dropped. In the control family the threshold
Q = 0 is 6 to 7 times the κ = 1 threshold. Status: *proved* by hand (existence step sketched), algebra *checked symbolically*,
the Brill rows *numerical evidence*. The identity for R ≥ 0 and the Yamabe-positivity criterion are in print (Chen–Wang,
arXiv:2102.07717, recorded in `notes/literature.md`; the id is corrected in the review of #14); no novelty is claimed for the signed version. Scripts
`weight14_alg.py`, `weight14_sph.py`, `weight14_axi.py` (outputs `*_output.txt`).

## 2. Bondi version

On an asymptotically null slice Σ_u ending on the cut S_u of 𝒥⁺, the Horowitz–Perry /
Ludvigsen–Vickers / Reula–Tod identity has the same structure, with T(ξ_ε, n) in the bulk. So, given a
Witten spinor on Σ_u,

  **M_B(u) ≥ −∫_{Σ_u} T₋(ξ_ε, n) dV =: −W₋(u)**, and in the time-symmetric-like regime of Lemma B,
  M_B(u) ≥ −E₋(u)/(1 − κ(u)).

Mass loss. Shirokov's fields are massive (m = 1), so no matter flux reaches 𝒥⁺ and
dM_B/du = −(1/4π)∮|N|² ≤ 0. The decrease is monotone and purely gravitational, whatever the sign of the
matter. (For a *massless* ghost the phantom's own flux would *raise* M_B: then
dM_B/du = −(1/4π)∮(|N|² + |∂_u(rφ₊)|² − |∂_u(rφ₋)|²), which is no longer monotone.)

Combining the two: the energy radiated between u₀ and u satisfies M_B(u₀) − M_B(u) ≤ M_B(u₀) + W₋(u).
That is a genuine bound **only if W₋(u) is bounded**. It is not:

- **E₋ is not conserved.** ∇_a T₋^{ab} = 0 holds sector by sector, but without a Killing field
  ∫T₋(∂_t, n) changes through the gravitational coupling.
- **The runaway pair is the explicit "pair production at fixed M".** Bondi's pair, Shirokov's
  simulation, and our phase-3 1PN integrations all show m₊ and m₋ = −m₊ accelerating together at fixed
  total mass ≈ 0. The sector energies grow like E± ≈ γ m, and the Witten weight on the phantom grows like
  ∫(μ₋ + |J₋|) ≈ γ(1 + v)E₋⁽⁰⁾. So W₋(u) → ∞ along the runaway (rough numbers for the Shirokov star are
  in `witten_bound_output.txt`: 0.016 at v = 0.1, 0.205 at v = 0.99).
- **The constraints allow unbounded E± at M = 0.** Take T₊ = T₋ pointwise, i.e. two fields with
  identical data. Then T = 0, the metric is flat for all time, M = 0, and E₊ = E₋ is arbitrary. This
  case is stable: each field evolves freely, and E± is constant.

**Conclusion for task 2.** The proposed claim, "M_B(u) ≥ −E₋(u) and E₋ is conserved, so extraction is
bounded", is **refuted** on both halves. The best correct statement is
M_B(u) ≥ −∫_{Σ_u} T₋(ξ_ε, n). It bounds the loss at time u by the phantom sector's weighted energy *at
time u*, and in the runaway that energy grows without bound. Whether M_B can actually go to −∞ depends on
the gravitational-wave luminosity of the runaway pair. That luminosity has not been computed (relativistic
regime, Bičák-type boost-symmetric radiation), and it is the open question this phase leaves.

## 3. Numerical checks (`witten_bound.py`, `sobolev_bound.py`)

**(a) Shirokov stars.** Spherical data use Lemma A′ (areal → isotropic, ψ⁻⁴ = (r_iso/r)²).

| star | M_ADM | E = ∫ρ dV | W = ∫ρψ⁻⁴ dV | G = (1/4π)∫\|∇ε\|² | M − (G ± W) |
|---|---|---|---|---|---|
| canonical ω = 0.750 | +0.0146260 | 0.0146623 | 0.0145169 | 1.09e−4 | +1.6e−7 |
| phantom ω = 0.7603 | −0.0145805 | 0.0145445 | 0.0146883 | 1.08e−4 | −1.7e−7 |

- The naive bound M ≥ −E₋ is **violated**: |M|/E₋ = 1.0025. The phantom's negative "binding energy"
  makes |M| > E₋. The canonical star is the mirror case, M/E₊ = 0.9975.
- The Witten bound −W₋ = −0.014688 holds with slack G = 0.74 % of W₋.
- The bound sup ψ⁻⁴ · E₋ = 1.0133 E₋ gives −0.014738.
- The Lemma B bound −E₋/(1 − κ) gives −0.014597, with κ = 3.6×10⁻³. It is tight to **0.11 %**. At
  ω = 0.905: −0.008392 vs M = −0.008387.

**Mixed pair.** M_tot = +4.5×10⁻⁵. While the phantom star stays slow and dilute, the bound is
M_B ≥ −W₋ ≈ −0.0147. That is about 320 × |M_tot|, so the bound allows the total mass to fall far below
zero even before any growth of W₋. During the runaway the floor itself moves down like γ(1 + v).

**(b) Phantom shells: no bound M ≥ −C·E₋.** These are conformally flat, time-symmetric shells with
μ₋ ≥ 0 and J = 0, so the DEC holds sector-wise. Analytically, for a thin shell at isotropic radius R:
ψ_in = 1 − |M|/2R, E₋ = |M|ψ_in, W₋ = |M|ψ_in⁻³. As |M| → 2R the proper energy E₋ → 0 while M = −2R.
Taking R large then gives **M → −∞ at E₋ → 0** (the areal radius of the shell → 0). Numerically, with
Gaussian shells of width 0.05 at R = 1:

| \|M\| | ψ_min | E₋ | \|M\|/E₋ | W₋ | identity residual |
|---|---|---|---|---|---|
| 0.1 | 0.950 | 0.0952 | 1.05 | 0.116 | 1e−12 |
| 1.0 | 0.501 | 0.515 | 1.94 | 7.33 | 1e−8 |
| 1.8 | 0.102 | 0.229 | 7.84 | 1006 | 2e−5 |
| 1.95 | 0.027 | 0.107 | 18.3 | 27582 | 1e−3 (resolution) |

The Witten bound −W₋ holds throughout but becomes useless (W₋ ≫ |M|). Lemma B holds where κ < 1
(|M| = 0.1: −0.110 vs −0.100; |M| = 0.5, width 0.3: −1.10 vs −0.50) and is void beyond that. Caveat: these
shells are generic DEC matter. A phantom scalar realises them on one slice, but no static solution has them as a
slice, for any V (#18, update below).

*Update 2026-12-17 (#18, `phase4/scalar_shell18.md`).* Stage A: a phantom scalar with V = 0 and φ̇ = 0 reproduces the
four shells above on one slice (μ rebuilt to 5e-16, identity residual to the printed values), and the canonical sign
gives M > 0 on the same data. Stage B: no static solution with a regular centre, no throat and an AF end has a slice
with μ ≤ 0 everywhere (μ ≢ 0), for any V. A static scalar has p_t = −μ, so (r²N p_r)′ = −μ w with w = (r²N)′. While
p_r ≥ 0 the lapse equation with m ≤ 0 gives w > (3/2) N r, and y = r²N p_r starts at 0 and does not decrease, so p_r
stays ≥ 0. Hence y(∞) = ∫(−μ) w dr > 0 and N grows like ln r (proved; #18 proved the identity and checked w > 0 and y(∞)
on the four rows, the review closed the step for every such μ). Static phantom solutions with V ≥ 0, one AF end and no
throat exist and carry μ of both signs: V > 0 core, K > V tail; their V > 0 sector breaks the sector-wise DEC, though
the slice conditions of Lemma A′ hold. In a search over piecewise linear non-increasing V (eight targets), |M|/E₋ rises
from 1.06 at ψ_min 0.892 to 1.83 at ψ_min 0.047, against 7.84 at 0.102 and 18.3 at 0.027 for the shells; one
non-monotone V adds +0.2% at ψ_min 0.093. This is numerical evidence and a lower bound on the static family, not a
supremum. The row |M| = 1.8 printed 7.85 until this review: `witten_bound_output.txt` prints 7.845, and
`scalar_shell18_a_output.txt` 7.8447.

**(c) Mixed shells.** The bound holds in all 5 cases tested, including M_tot = −1.5 with E₋ = 0.32.

*Update 2026-12-17 (#14).* For the shells of (b) (and the star of §3(a)) the conformal weight ψ⁻¹ of Theorem C (§1) gives
−∫μ₋ψ⁻¹dV_g = M exactly, to 7e−13 (shells) and 7e−10 (stars), for every |M| ≤ 1.95 for which ψ > 0. At |M| = 1.95 the bound is −1.95
against −W₋ = −27582 (`weight14_sph_output.txt`). So on these data the Witten weight loses the whole of M, and the conformal weight loses none.

## 4. What is proven / what is open

Proven (modulo standard Witten-spinor analysis, which is only sketched here):
- Lemma A: E − |P| ≥ −∫T₋(ξ_ε, n), under DEC per sector and existence of the spinor.
- Lemma A′: an exact identity for conformally flat time-symmetric data.
- Lemma B: M ≥ −E₋/(1 − κ) for time-symmetric data with κ < 1, with existence included.
- The Bondi analogue of Lemma A on each cut. For massive fields, M_B is monotone.

Refuted:
- Any bound M ≥ −C E₋ with universal C.
- Conservation of E₋.
- Hence any uniform-in-time floor for M_B from this method.

Open:
1. Does the runaway pair radiate enough for M_B → −∞? This needs the GW luminosity of a relativistically
   accelerating ± pair.
2. A non-time-symmetric Lemma B. Kato fails for ∇̃ when K ≠ 0, so |K| control is needed.
   *Update 2026-12-17 (#13):* done in the form of Lemma B′ (§1) under κ_K < 1 with K in L³ (|K|_op) and L². The unshifted
   refined Kato inequality does fail, as written here. A shifted one holds with the sharp constant 3/2. Existence is
   conditional on the Fredholm index-0 statement (HKP Prop. 3.5). Not done: a K ≠ 0 dense datum other than the scaled-K
   test star and the boosted star near v_max, so the role of κ_K ≥ 1 is shown only by an empty bound and a formula that
   cannot be continued (`lemma_b_k13.md` §7.4).
3. Whether a sharper weight exists. One candidate is a different spinor or a sector-adapted ε₀ that
   captures T₊'s positivity against T₋.
   *Update 2026-12-17 (#14):* for K = 0 the conformal weight u of Theorem C (§1) is one, under Q coercive. It is exact on conformally
   flat data, and on Brill data with signed μ it holds in 21 of 21 rows. Where κ < 1 (3 rows) it is above Lemma B's bound. It does
   not need κ < 1. It still needs Q coercive (a control without it breaks the bound) and K = 0. For K ≠ 0 it is not done, and W₋ was not computed
   for the non-flat rows, so the comparison there is with Lemma B only.
4. Existence of the Witten spinor without κ < 1.
   *Update 2026-12-17 (#14, `phase4/weight14.md` §9):* the obstruction is an L² harmonic spinor on an AF metric on ℝ³.
   (a) The Berger sphere g_T = (1,1,T) on S³ has a harmonic spinor first at T = 4 (kernel dimension 2 over ℂ, R = −24), and none for
   T < 4: *checked symbolically* for j ≤ 6, *proved* by hand for every j (T² ≥ 16c² ≥ 16). The cross-checks are the round spectrum,
   the FLV j = ½ roots and the Koszul ν and R. (b) The conformal blow-up of that metric at a point is AF with R̂ = O(r⁻⁴) and an L²
   harmonic spinor: *argued*, its two ingredients (D̂(φ⁻²ψ) = φ⁻⁴Dψ, r⁻² decay) *checked symbolically*. For a point with ψ₀(p) ≠ 0 no
   constant ε₀ ≠ 0 extends to a Witten spinor on it: *argued*. (c) **Theorem D**: if Q (Theorem C) is coercive, there is no decaying
   harmonic spinor, so the Witten spinor exists; this includes κ_c < 1, that is κ < 4/3 for K = 0, beyond Lemma B's κ < 1. *Proved* by
   hand, *conditional* on Fredholm index 0 (as Lemma B). Hijazi 1986 and Hitchin 1974 were not read, so no novelty is claimed.
   (d) For 2 < T < 4 the blow-ups have Y < 0 and trivial kernel: the Witten spinor exists where Theorem C's u does not (*argued*).
   Not settled: any mass bound at T = 4, and K ≠ 0. `weight14_berger.py --selftest`: base exit 0, 8 of 8 mutations exit 1.

## 5. Literature status (searched Oct 2026)

No paper found that states a positive-energy / Witten bound for a signed sum of two DEC tensors, or for
ghost / phantom matter. The inequality of Lemma A is a one-line corollary of Witten's identity and would
be regarded as folklore. **Do not claim novelty.** Related work:

- **Shi & Tam 2004**, math/0406559, "Some lower estimates of ADM mass and Brown–York mass", Thm 3.1. It
  gives a lower bound on ADM mass without R ≥ 0, in terms of ∫R₊, ∫R₋ and ‖R₋‖_{L^{n/2}} vs the Sobolev
  constant. It needs ‖R₋/4‖_{n/2} < Λ/2. This is the Riemannian (time-symmetric) analogue of Lemma B and
  has the same structure. Our Lemma B is essentially a spinor re-derivation.
- **Cecchini, Lesourd & Zeidler 2023**, arXiv:2307.05277. Positive mass for spin initial data with the
  DEC violated inside, provided a "dominant energy shield" (μ − |J| ≥ σ > 0 on a collar) is present.
  Witten argument with a modified connection.
- **de Aguiar Alves, Landulfo & Arderucio Costa 2024**, arXiv:2408.00154, "Positive mass in GR without
  energy conditions". Uses Penrose–Sorkin–Woolgar, ANEC and the dynamical instability of
  barotropic negative-mass stars. Qualitative only, with no bound in terms of the negative energy.
- **Deffayet, Held, Mukohyama & Vikman 2023**, arXiv:2305.09631. Classical ghost + positive-energy
  systems with bounded motion for all data (integrable classes); runaway in other classes. No gravity.
- Tafel 2015, arXiv:1505.07775: a Trautman–Bondi lower bound that assumes the DEC.
- Cline, Jeon & Moore 2004 (quantum ghost decay via gravitons), already in the notes.
- **Caridi, Corelli & Pani 2026**, arXiv:2603.13210, "Challenging the Weak Cosmic Censorship with Phantom Fields",
  accepted in Phys. Rev. D, doi:10.1103/3c7y-437m (from the arXiv page, verified). Spherical numerical-relativity
  collapse of phantom scalar packets: every configuration disperses, with no trapped surface and no negative-mass end
  state. Context for open item 1 of §4, not a bound.

Not found: any analysis of whether gravitationally coupled classical ghost matter can drive the Bondi mass
to −∞.
