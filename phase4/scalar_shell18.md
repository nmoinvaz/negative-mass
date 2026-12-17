# Scalar-field realisation of the §3(b) phantom shells (#18)

Status words as in AGENTS.md. Units G = c = 1, κ = 8π. This file is written in two parts. **Part 1 (pass criteria)
was committed before any script of record ran.** Part 2 (results) is added after the runs.

## Part 1. Definitions and pass criteria (written before the runs)

**Matter.** A real scalar φ with stress T_μν = ε[∂_μφ ∂_νφ − ½ g_μν (∂φ)²] − g_μν V(φ); ε = +1 canonical,
ε = −1 phantom. For φ = φ(r) on a static slice: K := ½ g^{rr} φ′², μ = εK + V, p_r = εK − V, p_t = −εK − V = −μ.
For φ̇ = 0 the slice has J = 0 and K_ij = 0.

**Slice split.** μ = μ₊ − μ₋ with μ± ≥ 0. E₋ = ∫μ₋ dV_g, E₊ = ∫μ₊ dV_g (proper). W± = ∫μ± ψ⁻⁴ dV_g.
Compression is ψ_min (conformal factor of g = ψ⁴δ; ψ → 0 as the areal radius of the shell → 0). Ratio J = |M|/E₋.
The table rows of RESULTS §3(b) have ψ_min = 0.950, 0.501, 0.102, 0.027 and J = 1.05, 1.94, 7.85, 18.3.

**Caveat carried through.** A phantom with V > 0 has a sector whose 4D energy density is −V < 0, so the sector-wise
DEC that RESULTS §3(b) quotes does not hold for it. Only the slice conditions μ₋ ≥ |J₋| enter Lemma A′. Every
statement below about "E₋" is about this slice quantity.

### Stage A (initial data; one slice only)

- **A1.** With V = 0 and φ̇ = 0, φ_ρ = ψ² √(2 μ₋) (isotropic ρ). Rebuilding μ from this φ_ρ and ψ reproduces the shell
  μ = −μ₋ to 1e−12 relative, and ψ from `solve` obeys Δψ + 2π μ ψ⁵ = 0 on the interior grid to 1e−6 relative
  (central second difference, away from the grid ends).
- **A2.** For |M| = 0.1, 1.0, 1.8, 1.95 the script reproduces the table: ψ_min and E₋ to the printed digits, J to the
  printed digits, and the identity residual M − (G − W₋) within a factor 10 of the printed value (1e−12, 1e−8, 2e−5,
  1e−3 — the last two are resolution limits, not new errors).
- **A3 (control).** The same φ_ρ with ε = +1 gives μ = +μ₋ ≥ 0 everywhere and M > 0 for the same 4 values.
  M/E₊ is printed, not tested.
- **A4 (mutations).** `--mutate=sign` (treat μ as canonical in the φ_ρ rebuild), `--mutate=psi5` (drop ψ⁵ in μ̃),
  `--mutate=scale` (μ̃ × 1.01 in the identity) each exit non-zero.

### Stage B (static solutions)

- **B1 symbolic.** For ds² = −A dt² + dx²/A + r²dΩ²: (i) r″/r = −(εκ/2)φ′²; (ii) (r²A′)′ = −2κ r² V;
  (iii) p_t = −μ; (iv) in areal gauge ds² = −N²dt² + dr²/(1−2m/r) + r²dΩ² the Bianchi identity holds for arbitrary
  m, N and, with p_t = −μ, gives (r²N p_r)′ = −μ (r²N)′; (v) D²N = −8πNV. Residual after `simplify` is exactly 0.
  Mutations: `--mutate=eps`, `--mutate=factor`, `--mutate=pt`, `--mutate=weight` each exit non-zero.
- **B2 planted truth (inverse method).** Choose r(x) from r″ = q(x) r with Gaussian q (zero scalar charge, canonical
  and phantom sign allowed); the closed form A = 2r² ∫ ξ r⁻⁴ dξ gives the metric; read off V(r), K(r), m(r), N(r).
  Feed only V(r) (cubic spline on 20000 nodes) to the forward areal-gauge solver. Pass: max|m − m_true| ≤ 1e-6 max|m|,
  max|N − N_true| ≤ 1e-6, max|K − K_true| ≤ 1e-5 max K, and |M_Komar − c/3| ≤ 1e-6|M|. With 10000 nodes the errors
  are ≥ 3× larger (convergence). This planted V takes both signs; it tests the solver, not V ≥ 0.
  Mutations: `--mutate=ndot` (flip the sign of K + V in N′), `--mutate=gsrc` (drop the factor in g′) exit non-zero.
- **B3 obstruction.** (a) On the planted solution y = r²N p_r obeys y′ = −μ w, w = (r²N)′, to 1e−6 relative, and
  y(r_max) → 0. (b) For each §3(b) row (μ = −μ₋ ≤ 0 as a function of areal radius), the unique regular-centre
  solution has w > 0 on the whole grid, so ∫μ w dr_A < 0 strictly and y(∞) ≠ 0: the row is not a slice of a static
  scalar solution with a single AF end, for any V. If w ≤ 0 anywhere the script prints which row and exits non-zero
  (the argument would then not apply).
- **B4 static family with V ≥ 0.** Free V(r) ≥ 0, non-increasing, regular centre, K ≥ 0, N > 0, 1 − 2m/r > 0.
  (a) Planted identity: for every member, M_Komar = −2∫N V dV_g agrees with the ADM mass (m at large r, extrapolated)
  to 1e-3 (stated tolerance: the tail correction is O(1/r)); (b) the Witten/Lemma A′ identity
  M_K − (G + W₊ − W₋) ≤ 1e-6 after a 1/R extrapolation over three cutoffs; (c) the Klein–Gordon residual
  (r²A φ′)′ φ′/r² + dV/dx = 0 (F1 members) ≤ 1e-6 relative; (d) V ≥ 0, K ≥ 0 on the whole grid.
  **Result to report:** J against ψ_min for the best members found (a search, not a supremum), the weak-field
  bound J ≤ 1 + 1e-2 at ψ_min ≥ 0.97 (from ∫μ w dr = 0 at first order; a violation is reported as a discrepancy),
  and the compression at which the family ends (N → 0).
- **B5 control (canonical sign).** With ε = +1 and 200 random V ≥ 0 profiles (compact support, either monotonicity)
  the solver finds 0 valid members (valid = K ≥ 0, N > 0, 1 − 2m/r > 0, AF end). With ε = −1 on the same profiles it
  finds ≥ 1 valid member. `--mutate=eps` (swap the sign inside the solver) must make this control fail.
- **B6 mutations of the family checks.** `--mutate=negv` (V → V − 0.1 max V) fires (d); `--mutate=komar` (V sign flip
  in M_K) fires (a).

### Part 1 addendum (2026-12-17, written before `scalar_shell18_b4.py` first ran on the search records)

B4 as stated above is made precise. Every item is evaluated for each valid record of `search_*.jsonl`, re-solved at
nseg = 3000, n_ext = 2000, rtol = 1e-12 out to r = 2.6e5.

- **B4a.** |M_Komar − M_ADM| ≤ 1e-3 |M_ADM| at the largest cutoff.
- **B4b.** Lemma A′ residual at cutoffs R = 2.6e3, 2.6e4, 2.6e5, least squares a + b/R over the three: |a| ≤ 1e-6
  (absolute; the relative value is printed too, and a miss is reported as NOT MET, not loosened).
- **B4c (KG).** In the quasi-global gauge (dx = N dr/f, A = N²), with u = r² A φ_x, φ_x = √(2K/A): the residual of
  ε φ_x u_x / r² = V_x, with V_x = V′(r) r_x taken from the profile, is ≤ 1e-6 of max |V_x| on r in [0.02, 2.5], excluding
  3 grid cells around each node of V. Planted data (B2's metric through the same function) must meet the same bound.
- **B4c′ (independent engine).** On the same stored arrays, the quasi-global Einstein equations (i) r″/r = −ε(κ/2)φ_x²
  and (ii) (r²A′)′ = −2κ r²V by cubic-spline derivatives in x on a 1e-3 grid. Residual ≤ 1e-4 of the largest term.
  Shared with the solver: only the stored arrays (m, N, g and the grid). The planted B2 metric must meet the same bound
  through the same function.
- **B4d.** min V ≥ 0, min K ≥ −1e-9 max K, max(2m/r) < 1 on the grid.
- **B4e (weak field).** 40 random members with small V (θ drawn from U(−11.5, −6.5)); the ones with ψ_min ≥ 0.97 (at
  least 10 required) have J ≤ 1.01, and |J + E₊/E₋ − 1| is printed (first order: M = E₊ − E₋, so J = 1 − E₊/E₋).
- **B4f (family end).** The V of the most compressed record is scaled by factors in [0.5, 3]; for each factor the script
  reports valid or not, ψ_min, J, and for a failure which event stopped the solver (horizon or N → 0) and the radius.
  Printed, not tested, except that at least one factor must fail (else the family is not shown to end in that direction).
- **Mutations.** `--mutate=negv` (subtract 0.1 max V before B4d), `--mutate=komar` (flip the sign of M_Komar before
  B4a), `--mutate=qg` (flip ε in B4c and B4c′, on the real and the planted data), `--mutate=weak` (J × 1.5 before B4e)
  each exit non-zero.

**Amendment to B4c and B4c′ (2026-12-17, after the first pilot run of B4 on a 3-iteration record; thresholds unchanged).**
The check as written above failed its own controls, so the method was changed. The thresholds 1e-6 and 1e-4 were not.

- *Planted canonical, KG 1.3e-6 (bound 1e-6).* Cause: the planted V near the centre (r < 0.05) is limited by the
  planted grid. KG at r > 0.02 with the planted grid at 2e5, 4e5, 8e5 points: 4.2e-5, 1.3e-6, 1.4e-7; for r > 0.1 it is
  2e-8 to 2e-9 at all three. B4 now uses B2's own resolution (nx = 800001).
- *Real record, KG 0.34, (i) 9e-4, (ii) 3e-4.* Cause 1: the exclusion window was written in x (3e-3), but the x spacing is
  2e-3 to 7e-3, under one cell. Cause 2: with the window as written (3 cells) a global spline smooths the kinks of V′
  (KG 1.1e-2; 1.3e-6 only at ±10 cells). B4 now fits a cubic spline separately on each segment between V's nodes and
  drops sample points within 1e-7 of a node (V′ is two-valued there). No window is needed.
- *Cause 3: the square root.* K rises 2.5-fold within 2.5e-4 of the node r = 0.05, so φ_x = √(2K/A) and u = r²Aφ_x are not
  resolved by the spline. KG is now tested multiplied by u, which is ½ (2g)_x = ε r⁴ A V_x with g = r⁴ A K (smooth).
  This is the solver's own g′ equation written in x with r_x and A from the stored arrays, so what is independent of the
  solver is the quasi-global change of variable and the arrays N, m, K, not the form of the equation. Stated as such.
- The sample spacing is 2.5e-4 (was 1e-3). The planted (i), (ii) fall as h² (7.9e-6, 1.9e-6, 4.8e-7 at 1e-3, 5e-4, 2.5e-4).

**Amendment to B4b (2026-12-17, after B4 ran on the first two search records; threshold unchanged).**
At target 0.7 the criterion as written (least squares a + b/R over R = 2.6e3, 2.6e4, 2.6e5, |a| <= 1e-6) gives
a = 3.3e-6 with misfit 2.8e-6: NOT MET as written. The cutoff residuals there are -6.3e-5, -5.6e-7, +6.8e-8; the first two fall by 112,
not 10, so the cutoff tail is O(1/R^2) (the 1/R terms cancel against the 1.5 M^2/R in G) and the 1/R model is misspecified.
B4 now prints the as-written result (PASS or NOT MET) and tests a + b/R^2 with the same bound 1e-6; the exit code follows the
amended form. At target 0.9 both forms pass (a = 1.4e-7 as written).

**Second amendment to B4b (2026-12-17, after B4 ran on the eight monotone records; written before the run it names).**
B4b′ (a + b/R², R = 2.6e3, 2.6e4, 2.6e5, |a| ≤ 1e-6) FAILS at targets 0.5 to 0.05 (a = −1.8e-6 at 0.5, −6.1 at 0.05). It
stays in B4 and in the exit code, unchanged. Diagnosis (scratchpad scripts, reproduced by B4b″ below): the cutoff
residual follows −c M³/R² with c = 0.3 to 1.06 while R/|M| is below about 1e3, so with |M| up to 2000 the three fixed
cutoffs (R/|M| = 1.3 to 130 at target 0.05) are not in the asymptotic range and the two-term fit is misspecified.
Past R ≈ 1e3 |M| the residual flattens to a plateau (0.5: +2.0e-7, 0.05: +6.0e-3). A grid refinement (nseg 1500, 3000,
6000) converges that plateau (0.05: 4.88e-3, 5.34e-3, 5.36e-3) and the ODE tolerance does not move it (rtol 1e-10 to
1e-13: 5.331e-3 to 5.336e-3), so it is neither quadrature nor integration error. At 0.05 the terms that cancel are
G = 2.89e5 and W₋ = 2.95e5 (M = −2.0e3).

- **B4b″.** Cutoffs R = 1e3 |M|, 1e4 |M|, 1e5 |M| (each at least 1e3 |M|), the same fit a + b/R², the same bound
  |a| ≤ 1e-6 absolute, for every valid record at nseg 3000, n_ext 2000, rtol 1e-12, rmax = 1e5 |M|. Printed, not
  tested: |a|/|M| and |a|/max(G, W₋).
- **Prediction written before the run.** Pass at targets 0.9, 0.7 and 0.5 (plateaus 1e-7 or below). FAIL at 0.3 and
  below if the plateau scales with the size of the cancelling terms, as the 0.05 numbers suggest. If B4b″ fails at
  depth the report says the identity holds to |a|/max(G, W₋) of that size and not to 1e-6 absolute, and does not
  loosen the bound. The source of the nonzero plateau stays open unless a further test of its own isolates it.
- **Mutation `--mutate=ident`.** Drops the 1.5 M²/R term of G from the residual; B4b″ must fire at targets 0.9 and 0.7.
- **Option `--targets=0.9,0.7`** restricts B4 to those records. It is used for the mutation runs, where the
  unmutated exit code is 0 (the full run is not).

**Cause of the plateau (tested after B4b″ was run on targets 0.5 and 0.05; criterion for B4b‴ written before it runs).**
The prediction above left the plateau's source open. `scalar_shell18_b4_diag.py` tests one hypothesis: the solve starts at
r0 = 1e-3 and the Komar integral and the G, W integrals leave out the core r < r0, which is ∝ r0³ (Komar part
2 N₀ V₀ (4π/3) r0³, N₀ = N(0)/N(∞); the W₋ part carries (ρ/r)² = ψ⁻⁴, large at depth). Pre-stated check: the residual at
R = 2.6e6 falls by a factor in [6, 12] for r0 = 4e-3 → 2e-3 and 2e-3 → 1e-3 at both records (8 for r0³); `--mutate=r0`
adds 1e-3 to the residuals and must fire it. M_ADM and J are printed against r0 and must agree to 6 digits.

- **B4b‴.** B4b″ with the solve started at r0 = 2.5e-5 (core below the Komar and W₋ terms by (r0/1e-3)³ = 1.6e-5),
  same cutoffs 1e3, 1e4, 1e5 |M|, same fit, same bound |a| ≤ 1e-6 absolute. Prediction: passes at every record,
  including 0.05, where the r0³ scaling from the 1e-3 plateau gives 6.0e-3 × 1.6e-5 = 1e-7. B4b″ stays in B4 and in the
  exit code at the record's own start radius, so the deep-record failure of B4b″ is reported, not replaced.
- `--mutate=ident` also fires B4b‴ (it drops 1.5 M²/R from both residuals).

**Result of B4b‴ on targets 0.5 and 0.05, and the last step (criterion written after a scan on those two records only).**
B4b‴ passes at 0.5 (a = −7.3e-8) and FAILS at 0.05 (a = −9.1e-5; predicted 1e-7). The prediction was wrong: removing
the core cut the 0.05 residual by 65×, not 6e4×. A resolution scan at r0 = 2.5e-5 (`diag_nseg`, now section 4 of
`scalar_shell18_b4_diag.py`) shows `a` falling by about 16× per doubling of nseg (0.05: −1.5e-3, −9.1e-5, −5.7e-6,
−3.6e-7 at nseg 1500, 3000, 6000, 12000; 0.5: −1.1e-6, −7.3e-8, −5.4e-9, −1.2e-9), the h⁴ of the Simpson quadrature, so
B4b‴ at nseg 3000 is under-resolved at depth, not a failure of the identity.

- **B4b-hi.** B4b‴ at nseg 12000, n_ext 8000, rtol 1e-12; same cutoffs, same fit, same bound |a| ≤ 1e-6 absolute, for
  every record. Prediction: pass at all eight. Targets 0.5 and 0.05 are already known to pass at this resolution
  (−1.2e-9, −3.6e-7), so for them it is not a blind test; targets 0.9, 0.7, 0.3, 0.2, 0.15 and 0.1 are. B4b, B4b′, B4b″
  and B4b‴ stay in B4 and in the exit code, so their failures at depth are reported, not replaced.
- **Diag check 4 (pre-stated).** At r0 = 2.5e-5, |a| falls with nseg (3000 > 6000 > 12000) and |a(12000)| ≤ 1e-6 at both
  records; `--mutate=r0` (adds 1e-3 to every residual) must fire it.
- Search order of the variants: B4b (1/R) → B4b′ (1/R², fixed cutoffs) → B4b″ (cutoffs scaled by |M|) → B4b‴ (core
  removed) → B4b-hi (resolution). Each step followed a failure with a stated and tested cause.

## Part 2. Results

(added after the runs)
