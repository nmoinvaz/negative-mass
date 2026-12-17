# A sharper weight than W₋: the conformal route (issue #14, Open 3)

Written 2026-12-17 on rpi5. Status words are those of AGENTS.md. Units G = c = 1. Commands run from the repository root
with `~/Source/negative-mass-venv314/bin/python`. Stage 2 (Open 4) is in §9.

## 1. Result

Let (Σ, g) be smooth, complete, asymptotically flat (g − δ = O(r^−q), q > ½, one end, Σ ≅ ℝ³, so spin), time-symmetric
(K = 0), with R = 16πμ and μ = O(r^−3−δ). Write L = −8Δ_g + R, Q(f) = ∫(8|∇f|² + Rf²) dV_g, and A for the 1/r coefficient of u.

**Theorem C (conformal weight).** *Assume Q(f) > 0 for every nonzero f ∈ Ḣ¹(Σ), equivalently Q is coercive,
Q(f) ≥ c‖∇f‖² with c > 0, equivalently the Yamabe constant of the class is positive.* Then there is a unique u with
Lu = 0, u → 1, and u > 0. With u = 1 + A/r + o(r⁻¹), A = −½∫μu dV_g, and

  **M = ∫μ u dV_g + m(ĝ),   ĝ = u⁴g,   m(ĝ) ≥ 0,   so   M ≥ ∫μ u dV_g ≥ −∫μ₋ u dV_g.**

Equality in the first inequality holds iff ĝ is flat. Conversely, if a u > 0 with Lu = 0, u → 1 exists, then Q is coercive.
The condition "Q coercive" is the analogue of κ < 1. A sufficient condition is **κ_c := 2π‖μ₋‖_{L^{3/2}(g)} / S_g < 1**, with
κ_c = (3/4)κ for Lemma B's κ = 8π‖μ₋‖_{L^{3/2}}/(3S_g). So κ < 1 implies κ_c < 1, and κ_c < 1 allows κ up to 4/3.

**Correction to the Stage 1 post (reported, 2026-12-17).** The post and the first version of this file assumed only
Q > 0 on C_c^∞. That is too weak: Q > 0 on C_c^∞ means inf Q(f)/‖∇f‖² ≥ 0, and the infimum can be exactly 0, attained by a ground state
w ∈ Ḣ¹ with w ~ 1/r. Then no u → 1 exists (§3, critical case). The compactness step of the first version used "Q > 0" on Ḣ¹. Every
number, threshold and control of §8 is unchanged: they locate where the infimum reaches 0, which is the same under either reading,
and §8 never relies on a case with the infimum equal to 0.

Status: *proved* (by hand, §2–§3) given the positive mass theorem for ĝ (Schoen–Yau 1979; Witten 1981 for spin) and the
standard Lax–Milgram and maximum-principle steps of §3, which are sketched. Each algebraic step is also *checked symbolically*
in `phase4/weight14_alg.py` (§7). The numbers in §8 are *numerical evidence*.

## 2. Derivation

**(a) Scalar curvature of ĝ = u⁴g (n = 3).** R̂ = u⁻⁵(−8Δ_g u + R u) = u⁻⁵ L u. So Lu = 0 gives R̂ = 0. This is the
conformal Laplacian with c(3) = 4(n−1)/(n−2) = 8. The step is the same formula as the one used for ψ in the conformally
flat case (R = −8ψ⁻⁵Δψ with g = ψ⁴δ). *Checked symbolically*, `alg` A1.

**(b) The equation for u.** With R = 16πμ and u = 1 + v: −8Δ_g v = −R u, so Δ_g v = (R/8) u = 2πμ u. Let u → 1 with v = A/r + o(r⁻¹). Then
the flux through large spheres is ∮∂_r v r² dΩ → −4πA, and by the divergence theorem −4πA = ∫Δ_g v dV_g = 2π∫μu dV_g. So

  **A = −½ ∫ μ u dV_g.**

**(c) The mass shift.** If h_ij = (4A/r) δ_ij then ∂_j h_ij − ∂_i h_jj = −2·4A ∂_i(1/r) = 8A x_i/r³, and (1/16π)∮8A (x_i/r³) n_i r² dΩ
= (1/16π)(8A)(4π) = 2A. The metric ĝ_ij = (1 + 4A/r + O(r^−1−δ)) g_ij, so m(ĝ) = m(g) + 2A. The other terms are O(r^−1−δ) times
a metric with g − δ = O(r^−q) and they do not contribute in the limit. *Checked symbolically*, `alg` A3, including the case g = (1 + m/2r)⁴δ,
where uψ = 1 + (m/2 + A)/r gives m(ĝ) = m + 2A exactly.

**(d) Combine.** M = m(g) = m(ĝ) − 2A = m(ĝ) + ∫μ u dV_g. For u > 0, ĝ is a smooth complete AF metric with R̂ = 0.
The positive mass theorem gives m(ĝ) ≥ 0, with equality iff ĝ is flat. Hence M ≥ ∫μu dV_g = ∫μ₊u − ∫μ₋u ≥ −∫μ₋u dV_g, since u > 0.
The step "R̂ = 0 is scalar-flat, so R̂ ≥ 0" needs ĝ in the class where the PMT holds. ĝ − δ = O(r^−min(q,1)) and R̂ = 0, so it is.

**(e) Where the hypothesis enters.** Only u > 0 (so ĝ is a metric) is used. The sign of μ is not.

## 3. The existence condition

**Necessity** (*proved*). Suppose Lu = 0, u > 0. For f ∈ C_c^∞ put h = f/u. Then
Q(f) = 8∫u²|∇h|² dV_g + ∫h² u Lu dV_g = 8∫u²|∇h|² dV_g,
because ∇·(u h²∇u) integrates to zero (compact support) and Lu = 0. So Q(f) > 0 unless h is constant, which is not compactly supported.
Since 1/C ≤ u ≤ C and ∇u ∈ L³ (u − 1 ~ 1/r), the identity extends to Ḣ¹ by density, and ‖∇f‖ ≤ C′‖∇h‖ gives Q(f) ≥ c‖∇f‖²: **u exists ⇒ Q coercive.**
The pointwise identity 8|∇(uh)|² + R u²h² = 8u²|∇h|² + 8∇·(u h²∇u) + h² u Lu is *checked symbolically*, `alg` A5.

**Sufficiency** (*proved* by hand, standard). Take R ∈ L^{6/5} ∩ L^{3/2}. By Hölder and the Sobolev inequality
∫|∇f|² ≥ S_g‖f‖₆², |∫Rf²| ≤ ‖R‖_{3/2}‖f‖₆² bounds Q on Ḣ¹. If Q(f) ≥ c‖∇f‖² (coercive), Lax–Milgram gives a unique v ∈ Ḣ¹ with
Q(v, φ) = −∫Rφ dV for all φ, so u = 1 + v solves Lu = 0 weakly. Test with u⁻ = max(−u, 0) ∈ Ḣ¹ (the set {v < −1} has finite measure
since v ∈ L⁶): Q(u⁻) = 0, so u⁻ = 0 by coercivity. Then u ≥ 0, and Harnack (u ≢ 0 since u → 1) gives u > 0. Since R ∈ L^{3/2},
the form ∫Rf² is compact on Ḣ¹, so Q > 0 on Ḣ¹∖0 implies Q coercive (the infimum of Q(f)/‖∇f‖² over ‖∇f‖ = 1 is attained or equals 8,
and it is not 0 if Q > 0 on Ḣ¹∖0). I did not write this compactness step out in full. It is the standard one for L^{3/2} potentials.

**Critical case** (*argued*; the radial version is *checked symbolically*, `berger` B7). Q > 0 on C_c^∞ does not suffice. Take (S³, g₂), the
Berger metric with T = 2, which has R = 8 − 2T² = 0 (`berger` B1). Let G > 0 solve −ΔG = δ_p − 1/V (V the volume; a constant is added so that G > 0), G = 1/(4πρ) + a + O(ρ).
Then ĝ = G⁴g₂ on S³∖p is AF with R̂ = G⁻⁵(−8ΔG) = −8G⁻⁵/V ≤ 0. Because Q_ĝ(f) = Q_{g₂}(Gf) = 8∫|∇(Gf)|² and Gf is not constant for f ≠ 0,
Q_ĝ > 0 on C_c^∞(S³∖p). The function w = 1/G ~ 4πρ ~ 1/r has Q_ĝ(w) = Q_{g₂}(1) = 0. A solution u → 1 of L̂u = 0 would give U = Gu with
ΔU = 0 off p and U = 1/(4πρ) + O(1), so ΔU = −δ_p and ∫_{S³}ΔU = −1, which the divergence theorem on a closed manifold forbids. So no u exists, with Q > 0 on C_c^∞.
The regularity of G at p and of ĝ's end is not written out. The radial case is exact: R_c = −24(1+r²)⁻² on ℝ³ has the ground state
w = (1+r²)^−½ and the second solution y₂ = w(r − 1/r), which tends to 1 at ∞ and to −∞ at 0 (so no regular solution tends to 1).

**Sobolev sufficient condition** (*proved*). Q(f) ≥ 8‖∇f‖² − 16π‖μ₋‖_{3/2}‖f‖₆² ≥ (8 − 16π‖μ₋‖_{3/2}/S_g)‖∇f‖². So κ_c < 1 gives Q coercive.
Lemma B's κ (sobolev_bound.py: κ₀ = 4π‖μ₋‖/S_g, κ = 2κ₀/3) gives κ_c = κ₀/2 = (3/4)κ.

**Conformally flat data** (*proved*). g = ψ⁴δ with ψ > 0, ψ → 1. Conformal covariance L_{φ⁴g}(φ⁻¹f) = φ⁻⁵L_g f with g = δ and f = 1 gives
L(ψ⁻¹) = ψ⁻⁵ L_δ(1) = 0 (*checked symbolically*, `alg` A1). So u = ψ⁻¹ > 0 and Q is coercive always: **the condition is never binding on the
phantom stars and shells, for every |M| for which g is a metric (ψ > 0).** κ_c < 1 can still fail there (it does, §8). The bound is then
an equality, M = ∫μψ⁻¹dV_g = ∫μψ⁵d³x = ∫μ̃ d³x, with m(ĝ) = 0 since ĝ = (ψ⁻¹ψ)⁴δ = δ.

**Comparison with the Witten weight.** On g = ψ⁴δ the Witten weight is |ε|² = ψ⁻⁴ and the conformal weight is ψ⁻¹, so the conformal
weight is smaller exactly where ψ < 1 (the phantom region) and larger where ψ > 1. In d³x: ψ⁻⁴dV_g = ψ² d³x against ψ⁻¹dV_g = ψ⁵ d³x.

## 4. Non-conformally-flat data: the Brill reduction

Take g = ψ⁴ĝ with ĝ = e^{2q}(dρ² + dz²) + ρ²dφ², q(ρ, z) = O(ρ²) at the axis and decaying. Then R_ĝ = −2e^{−2q}Δ₂q,
Δ₂ = ∂_ρ² + ∂_z², and Δ_ĝ f = e^{−2q}Δf for axisymmetric f, Δ the flat Laplacian (*checked symbolically*, `alg` A2).
By covariance, L_g(ψ⁻¹w) = ψ⁻⁵L_ĝ w, so with P := Δ + ¼Δ₂q:

- Hamiltonian constraint, with μ̃ := μψ⁵ given: **P ψ = −2π e^{2q} μ̃**, ψ → 1.
- Conformal Laplacian: **u = w/ψ with P w = 0, w → 1** (Brill's equation, independent of μ̃).
- Mass: with ψ = 1 + a_ψ/r + …, w = 1 + a_w/r + …, and q decaying fast, m(g) = 2a_ψ and m(w⁴ĝ) = 2a_w.
- Green's identity ∫(wPψ − ψPw)d³x = 4π(a_w − a_ψ) gives **M = ∫e^{2q} μ̃ w d³x + 2a_w**, which is (d) with ∫μu dV_g = ∫e^{2q}μ̃ w d³x
  (since dV_g = ψ⁶e^{2q}d³x and μ = μ̃ψ⁻⁵). *Checked symbolically* (`alg` A4) and numerically (§8).
- u > 0 needs w > 0 and ψ > 0. Q_g(f) = Q_ĝ(ψf), and Q_ĝ(f) = 8∫(f_ρ² + f_z² − ¼Δ₂q f²) d³x: positivity is that of the
  Schrödinger operator −Δ − ¼Δ₂q on ℝ³. It fails when the attractive part of −¼Δ₂q binds (a zero-energy resonance at λ_c, where a_w → ∞).

## 5. Prior work (read and recorded in `notes/literature.md`, #14)

Nothing here is a claim that a result is new. What I read, and what it says about each piece:

- **The identity** m(g) = m(ĝ) + ∫μu with R̂ = 0 is stated for R ≥ 0 by Chen–Wang (2021, arXiv:2102.07717, after Theorem 1.4 and
  Corollary 1.5, eq. (1.6)): the mass drop from g₀ to the scalar-flat g_∞ = u_∞⁴g₀ is a multiple of ∫R_{g₀}u_∞ dV_{g₀}, with constant
  1/(2(n−1)ω_{n−1}) (1/16π for n = 3 if ω_{n−1} is the unit sphere's area). They attribute the minimizing property of the scalar-flat
  metric to Schoen–Yau 1979, which I did not read. They state it for R ≥ 0. Theorem C takes R of either sign, with the positivity of u as the
  one hypothesis. I make no claim about whether the signed version is in print: the sources that would settle it (Schoen–Yau 1979,
  Cantor–Brill 1981, Maxwell 2005) were not read. The six searches in `notes/literature.md` found none.
- **The existence condition** Q coercive is Yamabe-positivity of the AF class (Q > 0 on C_c^∞ alone is weaker, §3). Chen–Wang Proposition 3.2 states: on a C^{k+α}_{−τ} AF
  manifold, Y(M,[g]) > 0 iff the class contains a scalar-flat AF metric φ⁴g with φ − 1 ∈ C^{k+α}_{−τ}. They cite Cantor–Brill 1981,
  Maxwell 2005 and Dilts–Maxwell 2018 for it, none of which I read. §3's necessity and Sobolev sufficiency are derived here independently.
- **Brill's equation** is the case ĝ = Brill of the reduction in §4. I did not read Brill 1959 and make no claim about what it contains.
- **Not in the papers read:** a bound of the form M ≥ −∫μ₋u or M ≥ ∫μu for signed μ, a comparison with a Witten weight or with Lemma B's
  κ < 1, or numbers on phantom matter.
- The formulas above were derived from scratch (§2–§4) and are *checked symbolically* in `weight14_alg.py`.

## 6. Pass criteria, written before any run

Every check exits non-zero when it fails. Every check has a `--mutate=` that fires. No threshold is changed after a run.

**Planted, spherical (`weight14_sph.py`)** — data: the phantom star (w = 0.7603) and the canonical star (w = 0.750) of `witten_bound.py`;
Gaussian phantom shells R = 1, width 0.05, |M| ∈ {0.1, 0.5, 1.0, 1.5, 1.95}. Solve (ψ²r²u′)′ = 2πμ̃ψ r² u by shooting (regular at 0),
normalize at infinity with the exterior solution u = u_∞ − F/(r + M/2), F = ψ²r²u′.
- S1: max_r |u ψ − 1| ≤ 1e−8 on the grid for the shells (analytic μ̃, ψ by ODE) and ≤ 1e−6 for the stars (their ψ and μ come from a
  numerical solution and a cumulative-trapezoid gauge map, so u = ψ⁻¹ holds only to the data's own constraint residual).
- S2: |∫μ u dV_g − M|/scale ≤ 1e−8 (shells), 1e−6 (stars) and |M + 2A|/scale ≤ the same, with M the data's own ∫μ̃ d³x (stars: m(r_c) of the
  data, cross-checked against ∫4πr²μ dr to 1e−6, D0) and A read from the exterior of the solved u (m(ĝ) = M + 2A must vanish).
  scale = ∫|μ̃|d³x, equal to |M| for one-sign data. The criterion first read |M|, and the mixed row with M = 0 made it undefined, so
  the scale was changed after the first shell run. No row was near a threshold.
  The star integrals first used a trapezoid sum on the solver's grid (steps up to 0.05) and failed D0 and S2 at 1.1e−5. The quadrature
  now integrates the cubic interpolant; the thresholds are unchanged and the star data satisfy D0 to 7e−10.
- S3 (phantom data, μ ≤ 0): −∫μ₋ u dV_g = M to the S2 tolerance, and −W₋ < M for every row. For the canonical star (μ ≥ 0) ∫μ u dV_g = M to the S2 tolerance.
- S4: u > 0 everywhere, ψ > 0 everywhere. The table prints κ_c and whether it is below 1.
- Mutations: `coef` (8 → 4 in L), `u4` (weight u⁴ for the integral), `psi5` (u from ψ⁻⁴), `sign` (flip μ in the equation). Each must make S1 or S2 fail.

**Planted, axisymmetric solver (`weight14_axi.py --part=mms`)** — manufactured h_m with l = 0, 2, 4, 6 content and the q of §8;
the solver, given the source −(Δh_m + U h_m), must return h_m.
- M1: max |h − h_m| ≤ 1e−9 on the grid at the production resolution, and the error falls under refinement.
- Mutations: `nocouple` (drop U), `robin` ((l+1)/R → l/R), `legendre` (wrong normalization of the l ≠ l′ block). Each must make M1 fail.

**Profile and units (fixed before the axisymmetric runs).** q = λ (ρ/s)² exp(−r²/s²), r² = ρ² + z², so λ is dimensionless. s = 1 for the
shells (R = 1, width 0.05) and s = 3 for the phantom star (w = 0.7603, areal-gauge data of `witten_bound.py` mapped to isotropic r,
99% of |M| inside r = 5.8). For the shells the matter source is μ̃ = μψ⁵ held fixed (the conformal method), so μ = μ̃ψ⁻⁵ has the sign of μ̃.
Galerkin: clamped B-splines of degree 5 in r on [0, R_out] (R_out = 10 s), even Legendre modes l ≤ 20 in x = cos θ, exterior Robin
f_l′ = −(l+1) f_l/R_out, Gauss–Legendre in r (12 points per knot interval) and in x (48 points).

**Planted, independent first-order check (`--part=pt`)** — dM/dλ at λ = 0 by 1D quadrature of ∫∫U₁ψ₀ r² dr dx + 4π∫∫q₁ μ̃ r² dr dx
(U₁ = ¼Δ₂q₁, ψ₀ the spherical solution from a 1D ODE; the formula is the λ-derivative of M = ∫∫Uψ r² + 2π∫∫e^{2q}μ̃ r², which is the
l = 0 part of the equation and does not use the l ≠ 0 modes the solver carries). The solver's central difference [M(λ) − M(−λ)]/(2λ) must match:
- P1: relative difference ≤ 2e−3 at λ = 0.01 and ≤ 5e−4 at λ = 0.005 (error O(λ²), so the second is a quarter of the first).
- D1: U₁ against a fourth-order central finite difference of q₁ at 20 random points, ≤ 1e−7 relative.
- Mutation `ucoef` (¼ → ½ in the solver's U) must fire P1 and D1.

**Real, Brill q on the phantom star and the shells (`--part=real`)** — matter μ̃ = μψ⁵ held fixed. Rows: phantom shells |M| ∈ {0.1, 0.5, 1.0, 1.5}
(R = 1, width 0.05; |M| = 1.95 is left out, ψ_min = 0.027 at λ = 0); two signed shell pairs, phantom −0.5 at R = 1 with +0.5 at R = 2, and
−1.0 at R = 1 with +0.5 at R = 2 (so μ has both signs and −∫μ₋u ≠ M); the phantom star w = 0.7603 (s = 3).
*First version of the λ list (revised after the first run):* λ ∈ {0.25, 0.5, 0.9} × λ_c⁺ of the control. The first run (27 s, exit 1) showed the
mistake. u exists up to λ_c⁺ (Q depends on ĝ only), but ψ > 0 is lost much earlier for the phantom shells (ψ_min = 0.074 at λ = 5 for |M| = 0.1,
ψ_min < 0 for every |M| ≥ 0.5 at 0.25 λ_c⁺), so those rows are not metrics and R4 fired as designed. All other checks on those rows (R0, R1, R3)
passed. The first run also compared the ADM flux at 5 s = 15 with the exterior multipole form of the star, but the star's matter extends to 23.7,
so R2 fired at 5e−7 for a reason that is not the code. **Revised list (written before the second run):** λ_ψ(row) is the first λ > 0 with ψ_min = 0, found by a scan
(λ_k = 0.01·1.25^k) and root bracketing to 1e−6 relative. λ_max = min(λ_c⁺, λ_ψ). λ ∈ {0.25, 0.5, 0.9} × λ_max. Both λ_ψ and the number
of rows with λ_ψ < λ_c⁺ are printed. The star radii for R2 are 30 and 45 (outside the matter, r_c = 23.7) with R_out = 80. Shells first kept 5 s and 7 s, and the second run (85 s, exit 1)
fired R2 only at 5 s: the difference was 8e−9 … 1.1e−7, proportional to λ, against 1e−9 … 1e−8 allowed, and 1e−12 at 7 s. The cause is the Gaussian tail of q at 5 s
(e^{−25} r⁴ ≈ 1e−9 λ), which makes ψ there not exactly source-free, so the multipole form is not its exterior. The radii for the shells are now 7 s and 9 s (R_out = 10 s). The threshold is unchanged.
The exterior mesh was made uniform fine (h/r ≤ 0.01) after the first run showed the 7 s flux off by 3.7e−8 (error 1.8e−13 once refined). The thresholds are unchanged.
- R0 (λ = 0 cross-check): the Galerkin M at λ = 0 equals the 1D ODE value M₀ to 1e−8 relative.
- R1 (Green's identity): |M − (∫e^{2q}μ̃ w d³x + 2a_w)|/max(|M|, 1) ≤ 1e−9, and ∫μu dV_g taken as μ·u·ψ⁶e^{2q} with μ = μ̃ψ⁻⁵, u = w/ψ equals ∫e^{2q}μ̃ w d³x to 1e−11 · max(1, |M|).
- R2 (literal ADM surface integral of the full Cartesian g = ψ⁴ĝ, from the computed ψ(r, x) on spheres r₁, r₂ outside the matter, against the same integral of the
  exterior multipole expansion ψ = 1 + Σ c_l P_l/r^{l+1} of that solution): ≤ 1e−8 · scale at both radii. This tests the surface formula and the l = 0
  read-out, not the PDE solve. The flux at finite radius is not M (it is M + O(M²/r) even for Schwarzschild in isotropic r), so the limit is checked from
  the multipole form: |flux_mp(10⁵ r₂) − 2a_ψ| ≤ 1e−4 · |flux_mp(r₁) − 2a_ψ| (expected ratio r₁/(10⁵ r₂), valid when M ≪ r₁; it is not asked for rows with |M| ≥ r₁/4).
- R3 (the bound): M ≥ ∫μu dV_g − 1e−12 and 2a_w ≥ −1e−12; R3′: ∫μu dV_g ≥ −∫μ₋u dV_g − 1e−12 (equal for one-sign μ ≤ 0 data, up to that); R3″: where κ < 1, M ≥ −E₋/(1 − κ) − 1e−12 (Lemma B with S_g as below). A violation stops the work.
- R4: w > 0 and ψ > 0 everywhere. min w, min ψ printed.
- R5 (grid): M changes by ≤ 1e−9 relative between the production grid and one refined by 1.5 in every direction (shell |M| = 1.0 at 0.5 λ_max).
- R6 (scale): λ_c⁺ computed with s = 3 equals λ_c⁺ with s = 1 to 1e−6 relative (Q is scale covariant).
- Lemma B uses S_g ≥ S₀ ψ_min² e_min/(ψ_max² e_max^{1/3}), e_min = min(1, min e^{2q}), e_max = max(1, max e^{2q}) and −∫μ₋u dV_g, −E₋/(1−κ) are printed with M.
  W₋ needs the Witten spinor of ĝ, a Dirac solve on a non-flat ĝ. It is not computed.
- Mutations: `nocouple`, `robin`, `u4`, `flux` (wrong sign in the ADM flux), `green` (drop 2a_w). Each must make R1, R2 or R3 fail.

**Control (`--part=control`)** — g = ĝ (ψ = 1), q = λ q₁ with q₁ = ρ² exp(−(ρ² + z²)/s²), scan λ.
- C0 (added after the first full selftest): e₀(0) = (π/2R)² to 1e−8 relative, the l = 0 flat Robin ball (R = 10 s, 0.0246740110 at s = 1); the scan is skipped if
  it fails. The first form of C0, e₀(0) > 0, could not tell the `robin` mutation (e₀(0) = ±1e−17, sign set by rounding) from a pass, and that mutation then crashed the scan.
  The selftest also found that a failed λ_c search crashed the `real` part under `robin` (a missing value was formatted); it now fails R6. No threshold of an existing check changed.
- C1: the lowest eigenvalue e₀(λ) of the Galerkin form Q_R (Robin-closed) crosses 0 at λ_c, found by root bracketing to 1e−9 absolute, and |e₀(λ_c)| ≤ 1e−8 · e₀(0).
- C2: for λ < λ_c, w > 0 and a_w(λ) increases to ∞. For λ slightly above λ_c, w changes sign.
- C3: above λ_c the formula M ≥ ∫μu dV_g is false (M = 0, ∫μ u dV = −2a_w > 0 since a_w < 0). So the bound has no content past the threshold. The cause is known and is the failure of its hypothesis.
- C4: the order of the three thresholds is printed: λ_B (κ = 1), λ_s (κ_c = 1), λ_c (Q = 0). The claim κ < 1 ⇒ κ_c < 1 ⇒ Q > 0 requires λ_B ≤ λ_s ≤ λ_c. It is *checked*, not assumed.
- C5 (added after the first control run, which passed C0–C4 at the production mesh): λ_c⁺ and λ_c⁻ change by ≤ 1e−6 relative on a mesh refined by 1/0.7 with l ≤ 26, 14 points per interval in r and 64 in x.
- Mutations (added with C5): `ucoef`, `nocouple`, `robin`, `legendre`. Each must make C0, C1, C3 or C5 fail (C0 was added to this list with C0 itself, after the first full selftest; C3 holds the Green identity ∫μu dV_g = −2a_w, whose μ comes from the analytic Δ₂q).
- If no λ_c exists up to λ = 400 for q₁, the profile is replaced by q₁ = ρ² exp(−((ρ² + z²)/s²)²) and the change is reported.

## 7. Files and commands

| File | Content |
|---|---|
| `phase4/weight14_alg.py` | symbolic checks A1–A6 and mutations |
| `phase4/weight14_sph.py` | planted spherical check S1–S4 |
| `phase4/weight14_axi.py` | B-spline × Legendre Galerkin solver, MMS planted, real, control |
| `phase4/weight14_berger.py` | Berger-sphere Dirac spectrum, harmonic spinor walls, conformal covariance, radial critical potential (B0–B7) |
| `phase4/weight14_*_output.txt` | outputs of record |

```
cd ~/Source/negative-mass-i14   # from the repository root
OMP_NUM_THREADS=1 nice -n 10 ~/Source/negative-mass-venv314/bin/python phase4/weight14_berger.py --selftest
```
`--part=B4` and `--mutate=wall` run one part or one mutation. The selftest takes 29 s on one core of the rpi5.

## 8. Results

All numbers are in the output files of §7 and are *numerical evidence*. The selftest of `weight14_axi.py` ends with
"selftest: base passes and every mutation fires" (base exit 0, 136–139 s on one core; 14 mutation/part pairs exit 1, each with a FAIL line and no crash).
The mutations are in the table at the end of this section.

### Planted truth (criteria of §6, written before the runs)

| Check | Data | Result | Bar |
|---|---|---|---|
| S1 u = ψ⁻¹ (ODE solver, no use of ψ) | 10 shell rows (6 phantom, 3 mixed, canonical) | max \|uψ − 1\| ≤ 6.9e−13 | 1e−8 |
| S1 same | 3 boson stars (areal gauge) | ≤ 5.8e−8 | 1e−6 |
| S2 M = ∫μu dV and M = −2A | shells / stars | ≤ 6.8e−13 / ≤ 1.6e−9 (scaled) | 1e−8 / 1e−6 |
| D1 U against finite differences | q₁, 20 points | 1.6e−9 | 1e−7 |
| MMS error of the solver, mesh 2 → 1 | λ = 0.5 | 3.0e−9 → 4.7e−11 | falls; ≤ 1e−9 at mesh 1 |
| PT dM/dλ, central difference vs 1D quadrature | shell M₀ = −1 | 6.4e−6 (λ = 0.01), 1.6e−6 (0.005) | 2e−3, 5e−4 |
| R0 Galerkin at λ = 0 vs 1D ODE | 4 shells, 2 pairs, star | M agrees to the 10 digits printed | 1e−8 |
| C0 e₀(0) = (π/2R)² | flat Robin ball | 0.0246740110 both | 1e−8 |

### Real data (non-conformally-flat, signed μ)

Brill profile q = λ(ρ/s)²e^{−r²/s²} added to the phantom data (shell: R = 1, width 0.05, s = 1; star: s = 3). λ is 0.25, 0.5, 0.9
of min(λ_c⁺, λ_ψ), λ_ψ the λ at which ψ reaches 0. M is read from the asymptotic form of ψ, not from a flux at a finite radius (R2).
λ_c⁺ = 20.00500755 for s = 1 and s = 3 (R6: 1.2e−11).

| datum | λ | M | ∫μu dV | −∫μ₋u dV | Lemma B | 2a_w | ψ_min |
|---|---|---|---|---|---|---|---|
| shell, M(λ=0) = −0.1 | 1.29444 | -0.12019658 | -0.17575373 | -0.17575373 | -0.30759921 | +5.556e-02 | 0.7871 |
| shell, M(λ=0) = −0.1 | 2.58888 | -0.13221888 | -0.33682723 | -0.33682723 | — | +2.046e-01 | 0.6280 |
| shell, M(λ=0) = −0.1 | 4.65999 | -0.48004675 | -1.09208158 | -1.09208158 | — | +6.120e-01 | 0.1979 |
| shell, M(λ=0) = −0.5 | 0.63458 | -0.63716890 | -0.65126328 | -0.65126328 | — | +1.409e-02 | 0.6104 |
| shell, M(λ=0) = −0.5 | 1.26917 | -0.81485695 | -0.86836785 | -0.86836785 | — | +5.351e-02 | 0.4514 |
| shell, M(λ=0) = −0.5 | 2.28450 | -1.27352237 | -1.43556184 | -1.43556184 | — | +1.620e-01 | 0.1116 |
| shell, M(λ=0) = −1.0 | 0.33069 | -1.14019942 | -1.14413601 | -1.14413601 | — | +3.937e-03 | 0.3955 |
| shell, M(λ=0) = −1.0 | 0.66139 | -1.30258004 | -1.31785398 | -1.31785398 | — | +1.527e-02 | 0.2791 |
| shell, M(λ=0) = −1.0 | 1.19050 | -1.62654140 | -1.67390897 | -1.67390897 | — | +4.737e-02 | 0.0620 |
| shell, M(λ=0) = −1.5 | 0.14229 | -1.58738188 | -1.58812430 | -1.58812430 | — | +7.424e-04 | 0.1936 |
| shell, M(λ=0) = −1.5 | 0.28458 | -1.68065703 | -1.68358521 | -1.68358521 | — | +2.928e-03 | 0.1324 |
| shell, M(λ=0) = −1.5 | 0.51224 | -1.84390786 | -1.85319352 | -1.85319352 | — | +9.286e-03 | 0.0276 |
| pair -0.5 @1, +0.5 @2 | 0.69815 | -0.11996366 | -0.13692748 | -0.66962701 | — | +1.696e-02 | 0.7187 |
| pair -0.5 @1, +0.5 @2 | 1.39629 | -0.28574927 | -0.34990543 | -0.92226525 | — | +6.416e-02 | 0.5388 |
| pair -0.5 @1, +0.5 @2 | 2.51332 | -0.77278000 | -0.96640375 | -1.61809949 | — | +1.936e-01 | 0.1372 |
| pair -1.0 @1, +0.5 @2 | 0.39122 | -0.65058355 | -0.65606133 | -1.17354786 | — | +5.478e-03 | 0.4988 |
| pair -1.0 @1, +0.5 @2 | 0.78244 | -0.83179662 | -0.85294917 | -1.39006025 | — | +2.115e-02 | 0.3563 |
| pair -1.0 @1, +0.5 @2 | 1.40839 | -1.21688779 | -1.28210304 | -1.85521440 | — | +6.522e-02 | 0.0810 |
| phantom star w=0.7603 | 2.79127 | +0.66385413 | -0.04228039 | -0.04228039 | -0.04356519 | +7.061e-01 | 0.7680 |
| phantom star w=0.7603 | 5.58254 | +2.41240360 | -0.17565019 | -0.17565019 | -0.28075212 | +2.588e+00 | 0.6530 |
| phantom star w=0.7603 | 10.04857 | +6.04115550 | -2.80024231 | -2.80024231 | — | +8.841e+00 | 0.3229 |

Reading the table:

- M ≥ ∫μu dV ≥ −∫μ₋u dV in all 21 rows (R3, R3′), and M − ∫μu dV = 2a_w > 0 (R1 to 4.5e−13, bar 1e−9; R1′ to 8.9e−16, bar 1e−11). The bound holds
  and is never violated. The ADM flux at two radii equals the multipole form to ≤ 9.5e−11 (bar 1e−8 · scale) and tends
  to 2a_ψ as r → ∞ (R2). R5: M changes by < 1e−12 under 1.5× refinement.
- On pair rows μ has both signs, so ∫μu (it includes the positive shell) lies above −∫μ₋u dV by a wide margin. The bound used is the first inequality.
- The gap 2a_w grows with λ. For the M(λ=0) = −1.0 shell it is 0.35% of |M| at λ = 0.33 and 2.9% at λ = 1.19. For conformally flat data (λ = 0) it is 0.
- Lemma B (κ < 1) is available in 3 of 21 rows. There it is weaker than −∫μ₋u: −0.3076 against −0.1758 (shell), −0.0436 against −0.0423 and
  −0.2808 against −0.1757 (star). In the other 18 rows κ > 1 (and κ_c > 1.5: κ_c < 1 in the same 3 rows and no other) and Lemma B says nothing,
  while the conformal bound still holds, with ψ_min down to 0.028.
- The star rows have M > 0 while ∫μu < 0: the bound is true and loose there (the phantom star at λ = 10 has M = 6.04 against −2.80).
- −W₋ was not computed for non-conformally-flat data. For the conformally flat rows it is −0.1161 against M = −0.1 (|M| = 0.1),
  −1.15 against −0.5, −7.33 against −1.0, −75.7 against −1.5 and −27582 against −1.95, while the conformal bound equals M (`weight14_sph_output.txt`).

### Control: where u > 0 fails

g = ĝ (ψ = 1, M = 0, μ = −e^{−2q}Δ₂q/8π). The lowest eigenvalue e₀(λ) of the Q form crosses zero at λ_c, where w → ∞ and a_w changes sign.

| sign of q | λ_B (κ = 1) | λ_s (κ_c = 1) | λ_c (Q = 0) | λ_c/λ_B |
|---|---|---|---|---|
| + | 2.8607 | 3.3917 | 20.0050 | 7.0 |
| − | 1.0727 | 1.2324 | 6.5134 | 6.1 |

(C1–C5 pass: λ_c changes ≤ 1e−6 under refinement; ordering λ_B ≤ λ_s ≤ λ_c.) Below λ_c: w > 0, a_w > 0, and M = 0 ≥ ∫μu dV = −2a_w,
as the theorem says. Above λ_c, e₀ < 0, w has a node, a_w < 0, and ∫μu dV = −2a_w > 0 exceeds M = 0 (rows 1.001 to 1.100 of λ/λ_c):
**the inequality M ≥ ∫μu dV is false there**. So the bound has no content once Q ≤ 0, and the hypothesis Q > 0 cannot be dropped.

### Mutations (each must fail its check)

| Script | Mutation | Part | Exit | Fired |
|---|---|---|---|---|
| alg | coef, rsign, fac, green, gs, kap, brill | — | 1 each | A1–A6 as listed in the output |
| sph | coef, sign, shift, u4, psi5 | — | 1 each | S1, S2, S3 |
| axi | nocouple | mms, control, real | 1 | M1, C3, R1 |
| axi | robin | pt, control, real | 1 | P1, C0, R6 |
| axi | legendre | mms, control | 1 | M1, C0 |
| axi | ucoef | d1, pt, control | 1 | D1, P1, C3 |
| axi | green | real | 1 | R1 |
| axi | u4 | real | 1 | R1, R3′ |
| axi | flux | real | 1 | R2 |

**Discrepancy found by the selftest, and its fix.** The first full selftest crashed twice: `robin` (the exterior Robin term dropped) made
e₀(0) = ±1e−17, so C0 as first written (e₀(0) > 0) passed or failed by rounding, and a failed λ_c search was then formatted in R6. The fix adds the
exact value (π/2R)² to C0 (the flat l = 0 Robin ball) and makes a missing λ_c fail R6. No bar of any other check changed. The output of
record is from the run after the fix.

## 9. Stage 2: Witten spinors beyond κ < 1 (Open 4)

Written before `phase4/weight14_berger.py` existed. Results are in §9.4 and are added after the run.

**9.1 Question.** Lemma B gives the Witten spinor for K = 0 when κ < 1. Is there an AF metric on ℝ³ (R of either sign) with an
L² harmonic spinor, the obstruction? If so, how is it tied to the hypothesis Q > 0 of Theorem C?

**9.2 Plan.** (i) Hitchin 1974 and Bär 1996 are not readable (the publisher returns a block page), so the Berger-sphere Dirac
spectrum is rederived from the group structure. (ii) A harmonic spinor on (S³, g) gives one on (S³∖p, G⁴g) by conformal covariance
of D (n = 3), and S³∖p ≅ ℝ³ with G ~ 1/ρ at p is AF. (iii) Lichnerowicz connects this to Q.

**9.3 Pass criteria** (fixed before the first run; no threshold is changed afterwards). Metric g = Σ a_j² θ_j², θ_j dual to left-invariant
e_j with [e_j, e_k] = 2ε_jkl e_l, so a = (1,1,1) is the unit round S³. W_j(a) = Σ_k (2/a_k) σ_k L_k + ν on ℂ² ⊗ V_j, with L_k the spin-j
matrices; each eigenvalue has multiplicity 2j + 1 in L²(S³; spinors).

| ID | Check | Pass |
|---|---|---|
| B0 | planted: a = (1,1,1), j = ½ … 6 | eigenvalues with multiplicity equal ±(k + 3/2) with multiplicity (k+1)(k+2) for k ≤ 10, exactly |
| B1 | ν and R from a Koszul spin connection (no use of the rep matrices) | ν = (a₁²+a₂²+a₃²)/(2a₁a₂a₃) and R = 2(2Σa_i²a_j² − Σa_i⁴)/(a₁a₂a₃)² as identities in a; R(1,1,1) = 6; R(1,1,T) = 8 − 2T² |
| B2 | j = ½ block, generic a, against Fang–Levitin–Vassiliev (6.8)–(6.11) | the four roots equal ν − Σ1/a_k, ν − 1/a₁ + 1/a₂ + 1/a₃ and its two cyclic partners, identically in a |
| B3 | Lichnerowicz D² ≥ R/4 where R > 0, on a = (1,1,T) for 60 values of T ∈ (0.2, 1.99), j ≤ 6 | every eigenvalue obeys λ² ≥ R/4 − 1e-12 |
| B4 | kernel of W_j(1,1,T) | (a) block determinant: zero exactly at T² = 8c² + √(64c⁴ + (4m+2)²), c² = (j−m)(j+m+1); (b) c² ≥ 1 so every wall has T ≥ 4, with equality only at (j,m) = (½,−½); (c) the full matrix has min|λ| < 1e-9 at each wall T (j ≤ 6); (d) nullity at T = 4 is 2 (counting multiplicity 2j+1) and 0 at T = 3.99 and 4.01; (e) min|λ| > 1e-3 on 80 values of T in (0.2, 3.99), j ≤ 6 |
| B5 | conformal covariance D̂(φ⁻²ψ) = φ⁻⁴ Dψ (n = 3) from the Koszul connection of the frame f̂_k = φ⁻² f_k with φ a symbolic function, Berger structure constants | difference simplifies to 0 |
| B6 | L² on the end: \|ψ̂\| ~ r^−2 and ∫ r^−4 r² dr, and G²\|ψ\|² dV ~ ∫ ρ^−2 ρ² dρ | both finite; a decay r^−½ diverges |
| B7 | Theorem C hypothesis, radial planted potential R_c = −24(1+r²)⁻², w = (1+r²)^−½ on flat ℝ³ | (a) −8Δw + R_c w = 0; (b) R_c ∈ L^{3/2}; (c) Q(f) = 8∫w²\|∇(f/w)\|² so Q > 0 on C_c^∞; (d) w ∈ Ḣ¹ and Q(w) = 0; (e) the second solution y₂ = w(r − 1/r) has y₂ → 1 and \|y₂\| → ∞ at 0, so there is no regular u → 1 |

Mutations, each must exit non-zero: `nu` (ν × 1.1) fires B0, B1; `sign` (flip the 1/a₁ term) fires B0; `koszul` (drop the third Koszul
term) fires B1; `wall` ((4m+2)² → (4m+1)²) fires B4; `mult` (multiplicity 2j instead of 2j + 1) fires B0, B4; `conf` (φ⁻¹ for φ⁻²) fires B5;
`decay` (r^−½) fires B6; `crit` (R_c = −20(1+r²)⁻²) fires B7. `--selftest` runs the base case and all eight.

What the script can and cannot show. B0–B4 *check symbolically* (with exact or 1e-9 numerics where stated) that g_T on S³ has a nonzero harmonic
spinor exactly when T² is a wall value, the first being T = 4. B5–B6 check the two ingredients of "conformal blow-up gives an L² harmonic
spinor on an AF end". B7 tests a claim of Stage 1. That the blow-up is AF for G = 1/ρ + A + O(ρ), the kernel identification between
(S³, g) and the end, and the Fredholm alternative are *argued* in §9.4, not computed.

**9.4 Result.** `weight14_berger.py --selftest` exits 0: B0–B7 pass (output of record `weight14_berger_output.txt`) and all eight
mutations exit 1, each with a FAIL line on its target (`nu` B0, B1, B2; `sign` B0; `koszul` B1; `wall` B4; `mult` B0, B4;
`conf` B5; `decay` B6; `crit` B7). Three changes to §9.3 after it was written, none of which loosens a bar: (i) B4(c) takes the worst
wall (the largest of the per-wall smallest |λ|, 1.15e-14) instead of any wall; (ii) B2 has one more check, the closed form below;
(iii) B4(b) is a numerical check of T² ≥ 16c² ≥ 16 over the 78 walls with j ≤ 6, and the all-j statement is the hand proof below.

| ID | Found | Status |
|---|---|---|
| B0 | round S³ spectrum ±(k + 3/2), multiplicity (k+1)(k+2), 0 stray eigenvalues, j ≤ 6 | planted, met |
| B1 | ν = (Σa²)/(2a₁a₂a₃) and R(1,1,T) = 8 − 2T² from the Koszul connection | met |
| B2 | j = ½ block equals the four FLV roots; zero iff (a₃−a₁−a₂)² = 4a₁a₂ | met |
| B3 | λ² − R/4 ≥ 0.6668 on 60 values of T < 2 (bar −1e-12) | met |
| B4 | 78 walls j ≤ 6, first T = 4 at (½,−½), next 5.667849 (j = 1), 6.952054 (j = 3/2), 8 (j = 3/2); nullity 2 at 4, 0 at 3.99, 4.01; min\|λ\| = 0.005 below | met |
| B5 | D̂(φ⁻²ψ) = φ⁻⁴Dψ with Berger structure constants, φ symbolic | met |
| B6 | r⁻² decay on the end: ∫r⁻⁴r²dr = 1, finite | met |
| B7 | R_c = −24(1+r²)⁻²: Lw = 0, Q(w) = 0, w ∈ Ḣ¹, ∫\|R_c\|^{3/2} = 3√6π, y₂ → 1 at ∞ and −∞ at 0 | met |

**Findings, with status words.**

1. *Checked symbolically* (j ≤ 6, exact charpolys and 1e-9 numerics) and *proved* by hand for every j: on S³ with a =
   (1,1,T), the Dirac operator has a nonzero kernel iff T² = 8c² + √(64c⁴ + (4m+2)²) for some half-integers j > 0 and m
   ∈ {−j, …, j−1}, c² = (j−m)(j+m+1) ≥ 1. Proof: J₃ = L₃ + σ₃/2 commutes with W_j(1,1,T), so W_j is block diagonal. The
   two end blocks are ν + 2j/T > 0. The other blocks are [[ν + 2m/T, 2c], [2c, ν − 2(m+1)/T]] with determinant (T⁴ −
   16c²T² − (4m+2)²)/(4T²). Then T² ≥ 16c² ≥ 16, with equality iff 4m + 2 = 0 and c² = 1, which is (j,m) = (½, −½). So
   **g_T has no harmonic spinor for T < 4, and exactly a 2-dimensional complex kernel at T = 4** (R = −24, constant).
   For j = ½ the zero is ν − Σ1/a_k = ((a₃−a₁−a₂)² − 4a₁a₂)/(2a₁a₂a₃) = 0, i.e. a₃ = (√a₁ ± √a₂)². The closed form of
   the spectrum is Hitchin's (dim 3) and Bär's by the account of Weingart and Dowker; I rederived it and checked it
   against FLV (6.8)–(6.11). None of the papers I read states the first crossing.
2. *Proved* by hand: Y(g₄) < 0. The kernel dimension is a conformal invariant in n = 3 (B5), so the class has no metric
   with R > 0 (Lichnerowicz: D² = ∇*∇ + R/4). If Y = 0 the class would hold a scalar-flat metric with a harmonic spinor,
   which is parallel, so Ricci flat, so flat, which S³ is not.
3. *Argued*, with its two ingredients *checked symbolically* (B5, B6): **an AF metric on ℝ³ with an L² harmonic spinor
   exists.** Take ψ₀ in the kernel of g₄, p ∈ S³, any smooth φ > 0 on S³∖p with φ = 1/ρ + a + O(ρ), and ĝ = φ⁴g₄. In
   inverted coordinates ĝ − δ = O(r⁻¹) and R̂ = φ⁻⁵(−8Δφ + Rφ) = O(r⁻⁴). The spinor ψ̂ = φ⁻²ψ₀ solves D̂ψ̂ = 0 and |ψ̂|
   ~ r⁻², so ∫|ψ̂|²dV̂ ~ ∫r⁻⁴r²dr < ∞. The regularity of the end is not written out. This is the obstruction asked for.
   It is a harmonic spinor of an AF metric with R̂ of both signs, and Y < 0 for its class.
4. **Theorem D** (*proved* by hand, *conditional* on Fredholm index 0 of D on the weighted spaces, the same condition as
   Lemma B). If Q is coercive, the Witten spinor exists for every constant asymptotic ε₀. Proof: coercive Q gives u > 0
   (Theorem C), ĝ = u⁴g is scalar-flat and AF, a decaying harmonic spinor ψ of g gives ψ̂ = u⁻²ψ harmonic for ĝ
   (conformal covariance), and the Lichnerowicz identity with a cutoff gives ∫|∇̂ψ̂|² = 0, so ψ̂ = 0 (the boundary term vanishes: a decaying solution
   decays like r⁻², since flat harmonic spinors have homogeneity degree ≥ 0 or ≤ −2, and r²·r⁻²·r⁻³ → 0). With no decaying
   kernel and index 0, Dψ = 0 with ψ → ε₀ has a solution. So **Lemma A's existence hypothesis holds on all of Q
   coercive, which contains κ_c < 1, that is κ < 4/3 (K = 0), not only κ < 1.** The compact analogue (Y > 0 ⇒ no
   harmonic spinor) is the argument I recall from Hitchin 1974 and the refinement is Hijazi 1986. I read neither (§5),
   so I claim no novelty for Theorem D.
5. *Argued*: the obstruction is real. Let ε₀ be the asymptotic constant and ψ̂_h the harmonic spinor of item 3. Solving
   Dψ_c = −Dε₀ needs ⟨Dε₀, ψ̂_h⟩ = 0, and by the divergence theorem this pairing is the flux of ⟨c(n)ε₀, ψ̂_h⟩ through
   large spheres, which tends to 4π⟨ε₀, ψ₀(p)⟩ up to a Clifford factor. The kernel is quaternionic (dimension 2 over ℂ),
   so ψ₀ and jψ₀ span ℂ² at p when ψ₀(p) ≠ 0, and ψ₀ cannot vanish on an open set. So for such p **no ε₀ ≠ 0 admits a
   Witten spinor on ĝ.** The Witten route fails on this ĝ, and so does the conformal route (Y < 0).
6. *Argued* (item 1 for T < 4, item 3 for the end, Fredholm index conditional): for 2 < T < 4 the sphere g_T has
   constant R_T = 8 − 2T² < 0, so Y(g_T) < 0 (a metric of constant negative scalar curvature is its class's Yamabe
   minimizer). Deleting a point does not change that infimum, so every blow-up ĝ = φ⁴g_T on ℝ³ has Y < 0, Q is not
   coercive and Theorem C has no u. (ĝ itself has R̂ = O(r⁻⁴), not constant; the constant belongs to g_T.) The L² kernel
   of ĝ is trivial: an L² harmonic spinor ψ̂ of ĝ gives ψ = φ²ψ̂, harmonic for g_T on S³∖p and bounded (|ψ̂| ≲ ρ²,
   φ² ~ ρ⁻²), so it extends over p, and g_T has none for T < 4. So the Witten spinor exists (Lemma A applies). **The two routes cover
   different ranges**: the conformal weight needs Q coercive, the Witten weight needs only a trivial L² kernel. Which of
   the two bounds is sharper where both apply is Open 3's question and is not answered here. *Correction 2026-12-17:*
   the first version of this item said the blow-up has constant R_T; the constant is the scalar curvature of g_T.
7. **Not settled.** Whether M ≥ ∫(…) in any form holds at the walls (T = 4 blow-ups), where there is no Witten spinor
   and no u. Whether the L² kernel is the only obstruction to the Witten spinor when K = 0 (Fredholm theory says yes,
   given index 0, which I did not prove). The case K ≠ 0.

**What this does not show.** The T = 4 zero is the j = ½ root ν − Σ1/a_k, which I read in FLV (6.8) and which is not
computed by my code. B2 shows that my W_½ has the same four roots identically in a, so the first crossing has one
independent source. The other walls (j ≥ 1) rest on my W_j alone, validated by the round spectrum for every j ≤ 6, the
Koszul ν and R (B1), and Lichnerowicz (B3). B0, B2, B3 and B4 share the matrices L_k and Pauli matrices; B1 and B5 do
not. No read source gives a crossing for j ≥ 1 or states the T = 4 harmonic spinor. A direct discretization of D on S³
that shares none of this was not done.

## 10. Review (coordinator, 2026-12-17)

Merged into main from `wip/i14-sharper-weight` (1bbc453). Rerun on the Mac (`.venv`, Python 3.14, one thread, nice 10):
`weight14_berger.py --selftest` exits 0 with all eight mutations firing, and every line equals the output of record except the
largest wall residual (6.65e−15 against 1.15e−14). `weight14_axi.py --part=real` exits 0 in 24 s, and the masses of the real table
match the output of record to every printed digit (residual lines differ at 1e−12 and below). `weight14_sph.py` exits 0 with
residuals that differ at 1e−14, and `--mutate=u4` exits 1 on S2 and S3. The derivation of §2 (A = −½∫μu, m(ĝ) = M + 2A) and the
wall algebra of §9.4 item 1 (T² ≥ 16c² ≥ 16, equality only at (j, m) = (½, −½), R(1,1,T) = 8 − 2T²) were redone by hand and agree.

Discrepancy, fixed in review: the Theorem C paragraph in `phase4/RESULTS.md` §1 gave Chen–Wang the id arXiv:2612.25842, which
is Dai 2026. Chen–Wang is arXiv:2102.07717 (checked against arXiv: "The Yamabe flow on asymptotically flat manifolds", Eric Chen
and Yi Wang, 2021), as §5 and `notes/literature.md` have it.

Follow-ups: #592 (an independent Dirac code on the Berger sphere), #593 (read Hitchin, Bär, Hijazi, Schoen–Yau and the
existence references, and settle novelty), #594 (W₋ on the Brill rows), #595 (K ≠ 0). The Fredholm index-0 condition of
Theorem D is the one #591 already reviews for Lemma B′. Theorem D is not relied on until #591 and #593 report.
