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

## Part 2. Results (2026-12-17)

Run from `phase4/` with `~/Source/negative-mass-venv314/bin/python`; every script exits 0 only when its checks pass.
Raw output, the eight search records, the free-profile record and the graph are in
`negative-mass-raw/I18-rpi5/` (commit 411df6ded). Literature: `notes/literature.md`, section "Static phantom-scalar
solutions with one asymptotically flat end (#18)" (36f2f5d).

### Answer

The §3(b) shells are not static slices for any V, because their μ has one sign (B3, proved; evaluated on the four rows).
A static phantom-scalar solution with V ≥ 0, one AF end and no throat exists, and it needs μ of both signs; its
|M|/E₋ grows only from 1.06 to 1.83 as ψ_min falls from 0.89 to 0.047, against 7.85 at ψ_min 0.102 and 18.3 at 0.027
for the shells (numerical evidence: a search, so a lower bound on the family, not a supremum).
Non-monotone V, the one extra freedom tried, adds +0.2% at ψ_min 0.093.

### Acceptance

| Item | Status | Evidence |
|---|---|---|
| Stage A data satisfy the constraints to witten_bound.py's residual (A1, A2) | met | `scalar_shell18_a.py`: mu rebuild 5e-16, residual 1.3e-12, 1.4e-8, 2.2e-5, 1.5e-3 against printed 1e-12, 1e-8, 2e-5, 1e-3 (limit ×10) |
| A1 Poisson, as written (≤ 1e-6) | NOT MET as written at \|M\| = 0.1 and 1.0 | 1.037e-6 and 1.0016e-6 (9.995e-7 and 9.989e-7 at 1.8 and 1.95): the trapezoid floor h²/(4w²) = 1.0e-6; amended to that floor and met |
| Canonical-sign control, Stage A (A3) | met | ε = +1 gives μ ≥ 0, M > 0 at all four values |
| Symbolic static equations (B1) | checked symbolically | residual 0 after simplify; 4 mutations exit 1 |
| Planted truth, solver (B2) | met | m, N, K, M to the stated bounds; ndot and gsrc mutations exit 1 |
| Obstruction (B3) | proved from B1; w > 0 and the integral evaluated on four rows (numerical evidence) | y(end) = ∫(−μ)w dr = 0.018, 0.79, 40.6, 644.8 > 0, w > 0 everywhere; weight and flipmu mutations exit 1 |
| Canonical-sign control, static (B5) | met | 0 of 200 valid for ε = +1, 52 of 200 for ε = −1; eps mutation exits 1 |
| B4a Komar = ADM | met at 9 of 9 | relative difference 1e-8 to 9e-5 |
| B4b Lemma A′ residual, a + b/R, as written | NOT MET at 8 of 9 | only target 0.9 passes (a 1.4e-7); see flags |
| B4b′, B4b″, B4b‴ | NOT MET at depth | 1/R² tail with fixed cutoffs: fails at 0.5 to 0.05; cutoffs scaled by \|M\|: fails at 0.3 to 0.05; core removed: fails at 0.3 to 0.05 |
| B4b-hi (last variant) | met at 9 of 9 | \|a\| ≤ 5.0e-7 (limit 1e-6); relative to max(G, W₋) ≤ 4.1e-11 |
| B4c KG, B4c′ Einstein (independent engine) | met at 9 of 9 | KG ≤ 3.3e-7, (i) ≤ 7.9e-5, (ii) ≤ 4.3e-5 |
| B4d V ≥ 0, K ≥ 0, 2m/r < 1 | met at 9 of 9 | max 2m/r 0.136 to 0.488 |
| B4e weak field | met | 40 members; J ≤ 0.866 at ψ_min ≥ 0.97 (limit 1.01) |
| B4f the family ends | met | scaled V invalid for s ≥ 1.143 (K < 0 or lapse out of range, then N → 0) |
| Mutations of B4 | each fires | `scalar_shell18_b4_mutations_output.txt`: negv, komar, qg, weak, ident exit 1; unmutated exit 0 |
| \|M\|/E₋ grows past 7.85 as the shell is compressed, or the realisation is shown to stop earlier | stops earlier (numerical evidence) | J 1.83 at ψ_min 0.047; shells 7.85 at 0.102 |

The full `scalar_shell18_b4.py` run exits 1 by design: B4b, B4b′, B4b″ and B4b‴ are kept in the exit code, so their
failures stay visible. The mutation file and `scalar_shell18_b4_diag.py` carry the controls for B4b-hi.

### The obstruction (B3; proved from B1, evaluated on the four rows)

For a static scalar in the areal gauge with p_t = −μ, the Bianchi identity gives (r²N p_r)′ = −μ (r²N)′. With a regular
centre and an AF end, r²N p_r vanishes at both ends, so ∫μ w dr = 0 with w = (r²N)′. If μ ≤ 0 everywhere and w > 0,
the integral is negative. The §3(b) shells have μ = −μ₋ ≤ 0, and the regular-centre solution has w > 0 on the whole
grid for all four rows (y(end) above). So they are not a t = const slice of a static solution, whatever V is. This is
why Stage A, which is one slice with φ̇ = 0 and V = 0, does not extend to a static solution.

A static member needs μ of both signs: a V > 0 core with μ > 0, and a wall and tail with K > V. For V ≥ 0 the Komar
integral M N∞ = −2 ∫ N V dV_g gives M ≤ 0 (checked against the ADM mass in B4a).

### The family (B4; numerical evidence)

V piecewise linear and non-increasing on 12 fixed nodes (r = 1e-3, ten geometric nodes 0.05 to 2.0, 2.6; V = 0 beyond),
11 parameters. Differential evolution, seed 1, maxiter 40, 4510 evaluations per target; cost −J + 30 (ψ_min − target)².
For non-increasing V and ε = −1, K ≥ 0 holds by construction.

| target ψ_min | ψ_min | \|M\|/E₋ | M_ADM | E₋ | E₊ | N(0)/N(∞) |
|---|---|---|---|---|---|---|
| 0.9 | 0.8921 | 1.0567 | −1.162 | 1.100 | 0.0138 | 3.6 |
| 0.7 | 0.6905 | 1.2094 | −6.290 | 5.201 | 0.0691 | 12.0 |
| 0.5 | 0.4878 | 1.3881 | −35.51 | 25.58 | 0.124 | 43.8 |
| 0.3 | 0.2819 | 1.5772 | −113.10 | 71.71 | 0.165 | 211 |
| 0.2 | 0.1880 | 1.6730 | −409.4 | 244.7 | 0.243 | 662 |
| 0.15 | 0.1416 | 1.7224 | −868.7 | 504.3 | 0.316 | 1750 |
| 0.1 | 0.0953 | 1.7732 | −1665.3 | 939.2 | 0.135 | 5431 |
| 0.05 | 0.0466 | 1.8326 | −1999.5 | 1091.1 | 0.0288 | 22982 |
| 0.1, non-monotone V | 0.0932 | 1.7767 | −1360.8 | 765.9 | 0.0415 | 6004 |

Against the shells of §3(b), at about the same ψ_min:

| ψ_min | shell \|M\|/E₋ | best static \|M\|/E₋ |
|---|---|---|
| 0.95 | 1.05 | 1.06 (ψ_min 0.892) |
| 0.50 | 1.94 | 1.39 (ψ_min 0.488) |
| 0.10 | 7.85 | 1.77 (ψ_min 0.095) |
| 0.027 | 18.3 | 1.83 (ψ_min 0.047, the lowest target) |

The graph is `scalar_shell18_J_vs_compression.svg` in the raw folder; its numbers are in `scalar_shell18_plot_output.txt`.

- **Shape of the best members.** V is flat near the centre (8.3 to 8.8 for r ≤ 0.075 at target 0.05, then 1.2 at r = 0.11,
  0.08 at r = 0.26) and the lapse ratio N(0)/N(∞) reaches 2.3e4. J rises more slowly at depth: dJ/d ln(1/ψ_min) is
  0.36 between targets 0.7 and 0.2 and 0.11 between 0.2 and 0.05.
- **Scaling probe.** Scaling the V of the 0.05 record by s: valid at s = 0.996 (ψ_min 0.0552, J 1.808) and at s = 1 (the
  record), invalid from s = 1.143 (K < 0 or lapse out of range) and from s = 1.506 (N → 0 at r = 154, then 2.98 and below).
- **Weak field.** J ≈ 1 − E₊/E₋ ≤ 1 (max 0.866 at ψ_min ≥ 0.97), as the first-order identity says.
- **Finite-R mass.** At the deepest record M_ADM is 1999.5275 at R = 2.6e5 and 1999.5901 at R = 2.6e6 (3e-5
  relative), so J at depth is quoted to four digits.

### The freedom tried, and what remains

Tried: non-increasing V (eight targets); one non-monotone V (target 0.1, seeded from the monotone record, K ≥ 0 tested,
not automatic): J 1.7767 against 1.7732, +0.2%, M_ADM less negative (−1361 against −1665). Not tried: V on other
nodes or with more nodes; support beyond r = 2.6; targets below ψ_min 0.047; non-monotone searches at other targets;
a different search method or seed. Any of these can raise the lower bound. The gap at ψ_min ≈ 0.1 is 7.85 against 1.77;
whether more freedom closes it is not known.

### Flags (discrepancies and amendments, reported, not fixed)

1. **A1 Poisson as written.** The check missed its bound at |M| = 0.1 and 1.0 by 3.7% and 0.16%; the error sits on the
   trapezoid floor h²/(4w²). The criterion was amended to that floor (recorded in Part 1). The mu rebuild and A2 did not change.
2. **B4b through B4b-hi.** B4b as written (a + b/R over three cutoffs) fails at 8 of 9: the residual has a 1/R² tail
   with −c M³/R² terms (c = 0.3 to 1.06) that a 1/R fit absorbs. B4b′ (1/R², fixed cutoffs) fails at 0.5 and deeper:
   the cutoffs are not asymptotic at large |M|. B4b″ (cutoffs scaled by |M|) fails at 0.3 and deeper: the omitted core
   r < 1e-3 (the residual falls as r0³, ratio checked in `scalar_shell18_b4_diag.py`). B4b‴ (core r0 = 2.5e-5) fails at
   0.3 and deeper: the Simpson quadrature is under-resolved, |a| falling 16-fold per doubling of nseg. B4b‴'s pre-stated
   prediction (a ≈ 1e-7 at 0.05) was wrong: a = −9.1e-5. B4b-hi (nseg 12000) passes at all nine, |a| ≤ 5.0e-7. Each step
   followed a failure with a tested cause, and each failed variant stays in the exit code. The thresholds did not move.
   Targets 0.9, 0.7, 0.3, 0.2, 0.15, 0.1 and the free record were blind tests of B4b-hi; 0.5 and 0.05 were not (the scan
   had run on them).
3. **B4c and B4c′** were changed in method, not in threshold, after the first pilot (Part 1 amendment).
4. **7.85 against 7.8447.** RESULTS §3(b) prints J = 7.85 for |M| = 1.8; `scalar_shell18_a.py` computes 7.8447, which
   rounds to 7.84. A2 allows one unit for double rounding, so it passes. The printed value is 0.005 above the computed one.
5. **RESULTS §3(b) caveat.** Its last sentence says a static profile with V ≥ 0 "should be able to supply any smooth
   μ₋". On a static slice with one AF end it supplies μ₋ only together with a μ₊ core (B3). The sentence was left as it
   stands; the dated paragraph after it records this.
6. **Sector-wise DEC.** A phantom with V > 0 has a sector with 4D energy density −V < 0, so the DEC that §3(b) quotes
   holds only on the slice (μ₋ ≥ |J₋|), which is all Lemma A′ uses. Static members satisfy the slice conditions; they
   do not satisfy the sector-wise DEC.
7. **Process.** Each search writes its record once, at the end (the incremental-write rule is not met). The library was
   edited (a backward-compatible `info` parameter and a finite guard) after the search workers launched; the workers
   kept the old copy, and B4 re-solves every record with the new one and passes. `scalar_shell18_search.py` is frozen
   at f88fe23. Two SIGSTOP and SIGCONT pauses of a worker (exact PID) are in `queue.log`; they kept the load within
   the two-process limit.
8. **Literature.** The task gave the 2001 reference (PRD 64, 064013) the title of Bro18, "Scalar fields as sources for
   wormholes and regular black holes" (Particles 1, 56). The verified title of PRD 64, 064013 is "Spherically
   symmetric false vacuum: no-go theorems and global structure"; the notes use it.
9. **Conclusion strength.** "The static family stops short of 7.85" is numerical evidence from searches that give a
   lower bound on the family. No upper bound on |M|/E₋ for static members is proved.

### Commands

From the `phase4/` directory of the worktree; the outputs are the `scalar_shell18_*_output.txt` files beside the scripts.

```
PY=~/Source/negative-mass-venv314/bin/python
RAW=~/Source/negative-mass-raw/I18-rpi5
$PY scalar_shell18_sym.py                         # B1, exit 0 (--mutate=eps|factor|pt|weight exit 1)
$PY scalar_shell18_a.py                           # Stage A, exit 0
$PY scalar_shell18_b2.py; $PY scalar_shell18_b3.py; $PY scalar_shell18_b5.py     # exit 0
for t in 0.9 0.7 0.5 0.3 0.2 0.15 0.1 0.05; do
  $PY scalar_shell18_search.py $t 1 --maxiter=40 --out=$RAW/search_$t.jsonl; done
$PY scalar_shell18_search_free.py 0.1 1 --seedfrom=$RAW/search_0.1.jsonl --maxiter=40 --out=$RAW/search_free_0.1.jsonl
$PY scalar_shell18_b4.py --raw=$RAW               # exit 1 by design: B4b and its first three variants fail
$PY scalar_shell18_b4.py --raw=$RAW --targets=0.9,0.7 --mutate=ident     # exit 1; also negv|komar|qg|weak
$PY scalar_shell18_b4_diag.py --raw=$RAW          # exit 0; with --mutate=r0 exit 1
$PY scalar_shell18_plot.py --out=$RAW/scalar_shell18_J_vs_compression.svg     # exit 0
$PY scalar_shell18_lit.py                         # Table I of arXiv:0805.3211, exit 0
```

## Part 3. Review (coordinator, 2026-12-17)

Scope: 27 files, all in `phase4/` plus `notes/literature.md`, as the task named. Merged into main as 73e8477.

Reruns on the Mac from `phase4/` (`../.venv/bin/python`, Python 3.14, `OMP_NUM_THREADS=1`, `nice -n 10`):

| Command | Exit | Time | Against the stored output |
|---|---|---|---|
| `scalar_shell18_b3.py` | 0 | 3.2 s | equal line for line (the stored file adds the mutation summary at the end) |
| `scalar_shell18_b3.py --mutate=flipmu` | 1 | | 11 FAIL lines, as stored |
| `scalar_shell18_a.py` | 0 | 1.4 s | equal line for line (stored file adds the mutation summary) |

The searches and `scalar_shell18_b4.py` were not rerun.

**B3 for every μ ≤ 0.** Part 2 proves the identity and checks w > 0 on the four rows. The step holds for any μ ≤ 0,
μ ≢ 0, with a regular centre and no throat. Since μ ≤ 0, m(r) ≤ 0 and r − 2m ≥ r. The lapse equation gives
w/(rN) = 2 + (m + 4πr³p_r)/(r − 2m), and m/(r − 2m) > −1/2. So w > (3/2) rN wherever p_r ≥ 0. Let r* be the first
zero of w. On (0, r*), y′ = −μ w ≥ 0 and y(0) = 0, so y ≥ 0 and p_r ≥ 0, hence w(r*) ≥ (3/2) r* N(r*) > 0, so no
such r* exists. Then y(∞) = ∫(−μ) w dr > 0, and N′ ≈ 4π y(∞)/r makes N grow like ln r, against an AF end. The
argument uses only p_t = −μ, which every static scalar has for any V and either sign. It does not need V ≥ 0. For
the phantom with V ≥ 0 the end comes sooner: p_r = −K − V ≤ 0, while y ≥ 0 forces p_r ≥ 0. Status: proved (by hand).
No novelty is claimed; it is a two-line consequence of the TOV equation, and Bronnikov's no-go theorems (Bro01, in
`notes/literature.md`) cover nearby ground.

**Edits to `RESULTS.md` §3(b).** The |M| = 1.8 row reads 7.84 (`witten_bound_output.txt` prints 7.845,
`scalar_shell18_a_output.txt` 7.8447). The caveat sentence that a static V ≥ 0 profile "should be able to supply any
smooth μ₋" is replaced, since B3 shows it false. The dated paragraph states B3 for every μ ≤ 0 and keeps the search
numbers as numerical evidence and a lower bound.

**Process.**
- B4b went through four forms written after failures (B4b′, B4b″, B4b‴, B4b-hi). The 1e-6 bound never moved, each
  failed form stays in the exit code, and B4b-hi was blind on seven of nine records. B4b-hi was declared the last form
  mid-run. B4b checks the Lemma A′ identity on the static members; no claim rests on it beyond that.
- A1 was amended to its predicted trapezoid floor after the data; the as-written line stays in the output.
- Commits 36f2f5d, c79c0ce, 2ffc1c6, 3285d50 and 89086b4 use `scalar_shell18: Capitalized` titles, against the
  conventional style. They are pushed and stay.
- The searches write their records once, at the end, against the incremental-write rule.
