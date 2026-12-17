# A sharper weight than W₋: the conformal route (issue #14, Open 3)

Written 2026-12-17 on rpi5. Status words are those of AGENTS.md. Units G = c = 1. Commands run from the repository root
with `~/Source/negative-mass-venv314/bin/python`. Stage 2 (Open 4) is in §9 once it is done.

## 1. Result

Let (Σ, g) be smooth, complete, asymptotically flat (g − δ = O(r^−q), q > ½, one end, Σ ≅ ℝ³, so spin), time-symmetric
(K = 0), with R = 16πμ and μ = O(r^−3−δ). Write L = −8Δ_g + R, Q(f) = ∫(8|∇f|² + Rf²) dV_g, and A for the 1/r coefficient of u.

**Theorem C (conformal weight).** *Assume Q(f) > 0 for every nonzero f ∈ C_c^∞(Σ).* Then there is a unique u with
Lu = 0, u → 1, and u > 0. With u = 1 + A/r + o(r⁻¹), A = −½∫μu dV_g, and

  **M = ∫μ u dV_g + m(ĝ),   ĝ = u⁴g,   m(ĝ) ≥ 0,   so   M ≥ ∫μ u dV_g ≥ −∫μ₋ u dV_g.**

Equality in the first inequality holds iff ĝ is flat. Conversely, if a u > 0 with Lu = 0, u → 1 exists, then Q > 0.
The condition "Q > 0" is the analogue of κ < 1. A sufficient condition is **κ_c := 2π‖μ₋‖_{L^{3/2}(g)} / S_g < 1**, with
κ_c = (3/4)κ for Lemma B's κ = 8π‖μ₋‖_{L^{3/2}}/(3S_g). So κ < 1 implies κ_c < 1, and κ_c < 1 allows κ up to 4/3.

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
The pointwise identity 8|∇(uh)|² + R u²h² = 8u²|∇h|² + 8∇·(u h²∇u) + h² u Lu is *checked symbolically*, `alg` A5.

**Sufficiency** (*proved* by hand, standard). Take R ∈ L^{6/5} ∩ L^{3/2}. By Hölder and the Sobolev inequality
∫|∇f|² ≥ S_g‖f‖₆², |∫Rf²| ≤ ‖R‖_{3/2}‖f‖₆² bounds Q on Ḣ¹. If Q(f) ≥ c‖∇f‖² (coercive), Lax–Milgram gives a unique v ∈ Ḣ¹ with
Q(v, φ) = −∫Rφ dV for all φ, so u = 1 + v solves Lu = 0 weakly. Test with u⁻ = max(−u, 0) ∈ Ḣ¹ (the set {v < −1} has finite measure
since v ∈ L⁶): Q(u⁻) = 0, so u⁻ = 0 by coercivity. Then u ≥ 0, and Harnack (u ≢ 0 since u → 1) gives u > 0. Since R ∈ L^{3/2},
the form ∫Rf² is compact on Ḣ¹, so Q > 0 on C_c^∞ implies Q coercive (the infimum of Q(f)/‖∇f‖² over ‖∇f‖ = 1 is attained or equals 8,
and it is not 0 if Q > 0). I did not write this compactness step out in full. It is the standard one for L^{3/2} potentials.

**Sobolev sufficient condition** (*proved*). Q(f) ≥ 8‖∇f‖² − 16π‖μ₋‖_{3/2}‖f‖₆² ≥ (8 − 16π‖μ₋‖_{3/2}/S_g)‖∇f‖². So κ_c < 1 gives Q > 0.
Lemma B's κ (sobolev_bound.py: κ₀ = 4π‖μ₋‖/S_g, κ = 2κ₀/3) gives κ_c = κ₀/2 = (3/4)κ.

**Conformally flat data** (*proved*). g = ψ⁴δ with ψ > 0, ψ → 1. Conformal covariance L_{φ⁴g}(φ⁻¹f) = φ⁻⁵L_g f with g = δ and f = 1 gives
L(ψ⁻¹) = ψ⁻⁵ L_δ(1) = 0 (*checked symbolically*, `alg` A1). So u = ψ⁻¹ > 0 and Q > 0 always: **the condition is never binding on the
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

## 5. What is not new

The identity M = ∫μu dV + m(ĝ) with R̂ = 0 is the standard use of the conformal Laplacian in the positive mass literature, and Brill's
equation is the case ĝ = Brill. I read neither Brill 1959 nor Schoen–Yau 1979 (paywalled; see `notes/literature.md`, #14), so I make
no claim about what they contain. The formulas above are derived here from scratch.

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

**Real, Brill q on the phantom star and the shells (`--part=real`)** — λ values are fixed fractions of the control threshold: λ ∈ {0.25, 0.5, 0.9} × λ_c⁺ (λ_c⁺ from the control
below, same s), both for the star and the shells |M| ∈ {0.1, 0.5, 1.0, 1.5} (shell |M| = 1.95 is left out: ψ_min = 0.027 at λ = 0 and ψ may hit 0 for λ ≠ 0, which is reported as a result).
- R1 (Green's identity): |M − (∫e^{2q}μ̃ w d³x + 2a_w)|/max(|M|, 1) ≤ 1e−9.
- R2 (literal ADM surface integral of the full Cartesian g = ψ⁴ĝ, from the computed ψ(r, x) on spheres r₁ = 5 s and r₂ = 7 s, against the same integral of the
  exterior multipole expansion ψ = 1 + Σ c_l P_l/r^{l+1} of that solution): ≤ 1e−8 · scale at both radii. This tests the surface formula and the l = 0
  read-out, not the PDE solve. The flux at finite radius is not M (it is M + O(M²/r) even for Schwarzschild in isotropic r), so the limit is checked from
  the multipole form: |flux_mp(10⁵ s) − 2a_ψ| ≤ 1e−4 · |flux_mp(5 s) − 2a_ψ| (expected ratio 5e−5).
- R3 (the bound): M ≥ ∫μu dV_g − 1e−12 and 2a_w ≥ −1e−12. A violation stops the work.
- R4: w > 0 and ψ > 0 everywhere. min w, min ψ printed.
- R5 (grid): M changes by ≤ 1e−9 relative between the production grid and one refined by 1.5 in every direction.
- Lemma B (κ < 1 only, with S_g ≥ S₀ ψ_min² e_min/(ψ_max² e_max^{1/3}), e_min = min(1, min e^{2q}), e_max = max(1, max e^{2q})) and −∫μ₋u dV_g are printed.
  W₋ needs the Witten spinor of ĝ, a Dirac solve on a non-flat ĝ. It is not computed.
- Mutations: `nocouple`, `robin`, `u4`, `flux` (wrong sign in the ADM flux), `green` (drop 2a_w). Each must make R1, R2 or R3 fail.

**Control (`--part=control`)** — g = ĝ (ψ = 1), q = λ q₁ with q₁ = ρ² exp(−(ρ² + z²)/s²), scan λ.
- C1: the lowest eigenvalue e₀(λ) of the Galerkin form Q_R (Robin-closed) crosses 0 at λ_c, found by bisection to 1e−8, and e₀(λ_c) = 0 to 1e−8 of its scale.
- C2: for λ < λ_c, w > 0 and a_w(λ) increases to ∞. For λ slightly above λ_c, w changes sign.
- C3: above λ_c the formula M ≥ ∫μu dV_g is false (M = 0, ∫μ u dV = −2a_w > 0 since a_w < 0). So the bound has no content past the threshold. The cause is known and is the failure of its hypothesis.
- C4: the order of the three thresholds is printed: λ_B (κ = 1), λ_s (κ_c = 1), λ_c (Q = 0). The claim κ < 1 ⇒ κ_c < 1 ⇒ Q > 0 requires λ_B ≤ λ_s ≤ λ_c. It is *checked*, not assumed.
- If no λ_c exists up to λ = 400 for q₁, the profile is replaced by q₁ = ρ² exp(−((ρ² + z²)/s²)²) and the change is reported.

## 7. Files and commands

| File | Content |
|---|---|
| `phase4/weight14_alg.py` | symbolic checks A1–A5 and mutations |
| `phase4/weight14_sph.py` | planted spherical check S1–S4 |
| `phase4/weight14_axi.py` | B-spline × Legendre Galerkin solver, MMS planted, real, control |
| `phase4/weight14_*_output.txt` | outputs of record |
