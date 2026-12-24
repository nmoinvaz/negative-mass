# Polar ℓ = 1 and ℓ = 2 modes of the M-AdS wormholes

December 2026, #243. Code `polar_mads.py` (output `polar_mads_output.txt`); imports `polar.py`, `polar_derive.py` and `stability.py` of #218 and #212
unchanged. Source: `polar.md` (#218; its §1 the linearization, §2 boundary conditions, §3 the planted cases P2, P3, P5, §4 the counts).
Status words as in AGENTS.md. Raw output: negative-mass-raw folder `I243-negative-mass-sprite2`.

## 0. Design (written before any run of record)

This section was saved as `DESIGN.md` before the runs of record. What was run before it was development only: the stored #218 results were reproduced
(`polar.py planted`, exit 0; `polar.py mads 0.001 --res=R2`, W = 1.1827579902764753, the stored value), and a sympy exploration of the exponents at
the AdS end of #218's two polar systems was done, which found the exponents {0, −1, −1, −2} (ℓ = 2) and {0, −1, −1} (ℓ = 1). The record run must
reproduce them; nothing below is changed by what the record runs give.

### 0.1 What is derived

The M-AdS wormholes (c > 0) have, as ρ → −∞, `A = 2cρ² + (1 + 2c) − (4c/3π)/|ρ| + O(|ρ|⁻³)` (the exact series is check E1), R² = ρ² + 1, φ₀′ = √2/R², and the
effective scalar mass `m²ℓ² = 2` (ℓ² = 1/2c), so the scalar falls like 1/r and 1/r². "Gravitational Dirichlet" means: the sources are fixed, that is the
boundary metric `g⁽⁰⁾ = −2c dt² + dΩ²` and the scalar source (the coefficient of 1/r), **up to the symmetries of the boundary** (a diffeomorphism
T₀ Y e^{Wt}, S₀ ∂Y e^{Wt}, and a Weyl rescaling σ, which a bulk diffeomorphism ξ^ρ = σ r induces). The RW and the ℓ = 1 gauges of #218 are not Fefferman–Graham
gauges, so the condition is derived as follows (E-checks, sympy, polar_mads.py `derive`):

1. E1: the AdS series of A; E2: the leading matrix N of each polar system at u = 1/|ρ| → 0 and its exponents; E3: the formal solutions at two rational
   parameter sets (c, W², L), logs allowed: the log coefficients must vanish and the dimension must be 4 (ℓ = 2) and 3 (ℓ = 1).
2. E4: the boundary data (a, b, d, e, α) = (tt, tA, trace of AB, traceless AB, scalar source) of a perturbation, and their shifts under the boundary
   symmetries (x₁ from ξ^ρ = x₁ r, T₀, S₀), from the Lie derivative of g and φ₀ (sympy); each shift must equal the closed form used.
3. E5: each basis solution of the ℓ = 2 system is carried to Fefferman–Graham form (h_ρρ = h_ρt = h_ρA = 0) by solving the three gauge equations as
   series; the r¹ terms of the result must vanish (else the data are not boundary data) and the invariant data must be (K₀, F₁), the u⁰ coefficient
   of K and the u¹ coefficient of F.
4. E6: ℓ = 1, the same, with the gauge solution g of #218 (ξ^θ = √A/R) which must satisfy the derived condition identically.

The expected form, to be confirmed or refuted by E4–E6: ℓ = 2 keeps the solutions with K₀ = 0 and F₁ = 0 (2 of 4) and removes the two that carry a source;
ℓ = 1 has no graviton source, keeps the solutions with F₁ = κ H0∞ (2 of 3, one of them g), κ = √2 c/(2c + W²). If E4–E6 give another condition, the other
condition is used and this paragraph is reported as wrong.

### 0.2 Numerics (polar_mads.py)

- Determinant: ℓ = 2: `det[QL | QR]`, QR as in `polar.py` (two solutions decaying at ρ → +∞, integrated inward), QL the two kept solutions
  started by the series (numerical Taylor coefficients of the system in u = 1/|ρ| by FFT at 40 digits, recursion with the resonances at orders 0, 1, 2
  solved on the kept subspace, no-log inconsistency checked ≤ 1e-9) at ρ₀ = −ads·max(100, 100/√c, 50 W/c) and integrated to ρ = 0 (geometric chunks in the
  AdS region, chunks of 8/W inside). ℓ = 1: `det[QL | QR | g]`, QL one kept solution not parallel to g. No throat treatment is needed: the RW fields
  have no singular point at ρ = 0 (#218 §1) and A > 0.
- Counts: real W on a log grid, 60 points (R1: rtol 1e-9, ads 1) and 150 points (R2: rtol 1e-12, ads 2), sign changes (Brent) and interior minima
  of |D| below 1e-3 of both neighbors counted twice, as `polar.find_roots`. **Range [0.01, 24] per b**, ℓ = 1 and 2, at the 12 values c = 1e-4, 1e-3, 0.01,
  0.03, 0.1, 0.2, 0.5, 1, 2, 3, 5, 10 (48 runs). Declared limits: counts of R1 and R2 equal; roots equal to 1e-6 relative; determinants at W = 0.01, 0.1, 1, 3, 8, 24 equal
  to 1e-6 relative.
- S6 (spectral check, Chebyshev, shares none of the series start, the shooting or the root search): the pencil Φ′ = (M₀ + W² M₁)Φ of the same
  matrices on ρ ∈ [−X_L, X_R], N = 240 (S-A) and 360 (S-B) nodes, the kept conditions at the left end as local conditions on the fields (K = 0 and F′ = 0
  at ρ = −X_L; the finite cut gives an error of order 1/X_L, so rates are compared to 5e-2 (S-A) and 2e-2 (S-B) only where the shooting has a root),
  two generic conditions at X_R. Eigenvalues λ = W² off the closed negative real axis are growing modes. The count of growing modes (real or complex) must equal the count of the
  shooting for c ≥ 0.1 (the cut does not resolve smaller c; there only the existence of any complex eigenvalue is reported). A complex eigenvalue that
  appears at both resolutions (to 2e-2 relative) is refined by complex shooting (Re W > 0, real ρ) to |ΔW|/|W| ≤ 1e-6 over the two resolutions R1, R2; if it does not converge it is reported as spurious.
- Limit c → 0⁺ (the issue's planted case): the complex-W root of D near the Ellis polar quasinormal mode, ℓ = 2 (P2, start 1.7377 − 0.3051i in ω, W = −iω) and ℓ = 1
  (P3, start 0.6814 − 0.6177i), at c = 1e-4, 3e-4, 1e-3, contour ρ = s e^{iθ} through the throat on both sides (θ = 0.5, 0.9 as in #218), the series start along the same ray. Compared
  to #218's Ellis values computed by `polar.py` in the same run. Declared: (i) the roots converge (|D| ≤ 1e-8 after the root search); (ii) |ω(c) − ω_Ellis|/c is
  between c = 1e-4 and 1e-3 within 30% of constant (a shift linear in c, as the radial W² shift 1.86c of P5); (iii) the quadratic extrapolation to c = 0 of the three roots is within 1e-7 of the
  Ellis value; (iv) the Ellis value is within the P2 tolerance (5e-3, 5e-4) of [ABCKY23] for ℓ = 2. The distance at c = 1e-4 and 1e-3 is reported.
- `polar_mads.py check`: N1 the numerical Taylor coefficients against the exact A series (the FFT series of A against E1); N2 the kept series of ℓ = 1 contains g (the
  closed form of #218) to 1e-9; N3 the ODE residual of the kept series at three points; each exits non-zero on failure.

### 0.3 Controls (each run once; each must fire)

| id | mutation | what it breaks | must fire |
|---|---|---|---|
| E4 | `data_sign` | the sign of the Weyl shift of the trace data | E4, E5 fail |
| E6 | `kappa` | κ → √2 c/(2c − W²) | E6 fails; N2 fails |
| E1 | `ads_series` | a wrong coefficient of the AdS series of A | E1 fails |
| count | `L_sign` | L → −L, an attractive angular term | the count at (ℓ = 2, c = 0.5) differs from the unmutated count |
| count | `ads_flip` | the kept space replaced by {K₀ = 0, H0₁ = 0} (the scalar condition swapped) | the count differs at (ℓ = 2, c = 0.5), or it is reported as a control that does not change the count |
| count | `rmax` | far boundary at ρ = 4 | count differs at (ℓ = 1, c = 0.5) |
| limit | `qnm_L` | L → L + 1 in the contour code | the limit check (ii)–(iii) fails |
| S6 | `spec_sign` | the sign of λ in the pencil | S6 fails |

A control that stays silent is replaced or retargeted before the record, and the note says so (as #218 did). A control that fires on real data stops the work.

### 0.4 What would make the result wrong

A count of 0 everywhere would be uninformative if `L_sign` or `ads_flip` also gave 0, so one of them must change the count at some member.
If the kept space of E5/E6 is not 2-dimensional or has log terms, the AdS condition is not a Dirichlet condition and no count is reported.
The counts are for real W; complex W is covered only by S6 (finite cut, c ≥ 0.1) and its refinements, not by an argument-principle count (#242).

### 0.5 Amendments (development timing and checks, before any run of record; saved as `DESIGN_amendment.md` at 00:5x)

1. **R2 tolerance.** R1: rtol 1e-8; R2: rtol 1e-10 (not 1e-12). Development: at rtol 1e-12 one determinant at (c = 1e-3, W = 24) took 111 s against 2 s at 1e-10, and the orthonormal frame
   is the same to 2.6e-14 (projector difference). R1 and R2 still differ in grid (60, 150 points), far boundary, AdS start radius (×1, ×2) and tolerance (×100).
2. **Matrices at the AdS end.** `polar.py`'s coefficient tables cancel terms of order ρ⁴ numerically there; polar_mads.py carries tables with A = 2cρ² + a, A′ = 4cρ + b substituted
   (`polar_mads.py emit`), checked against `polar.py`'s at moderate ρ and against 50-digit evaluation at ρ = −3000 (check N4). N4 found `polar.py`'s own tables accurate to 2.0e-13 there (the emitted ones to 1.6e-16),
   so the amendment was not needed for accuracy; the noise at rtol 1e-12 has another origin (not investigated).
3. **Chunks** of the left integration limit the growth e^{W dx} (dx = dρ/A) to e^{15} per chunk and the step to 0.6|ρ| (at W/c large a solution grows by more than e^{700} in the AdS region).
4. **Orientation jumps.** The sign of det[QL | QR] depends on the orientation of the random start frame at ρ → +∞ (seed 3, as in `polar.py`) and flips, with |D| continuous, where the overlap of the start
   frame with the dominant subspace passes through zero (development: c = 1e-4, W = 0.89; the same W at c = 0.5; other seeds flip elsewhere or not). A sign change in the grid is therefore a root only if |D| at its Brent
   refinement is below 1e-6 of the neighboring grid values; otherwise it is an orientation jump, reported and not counted. Interior minima of |D| (double roots) are counted twice only where no sign change lies in the
   bracket (`polar.find_roots` counted a simple root next to a grid point twice). A counted root must be stable under two other start seeds (check in the record: seeds 5 and 11, same root to 1e-9).
5. R1-R2 comparison of determinants is by |D| (the sign is the orientation above).

### 0.6 Amendments after the limit check failed (saved with the report; the failed check is reported as failed, its thresholds are unchanged)

6. The complex-W limit of 0.2 (roots near the Ellis quasinormal mode) failed at the first run (both ends on the rotated contour) and again with the left frame on the real axis
   (the stable direction for the kept subspace). Cause and evidence in §3.4. Added afterwards, with its pass rule declared before it was run: **L5**, `limitreal`: |D| of the M-AdS
   determinant against |D| of #218's Ellis determinant (`polar.D_l2`, `polar.D_l1` at c = 0, unchanged code) at real W = 0.3, 0.7, 1.5, 3, 6; relative difference at c = 1e-4 at most 1e-2 and at most one third of that
   at c = 1e-3. Controls added: `limitreal --mutate=L_sign`, `spectral --mutate=L_sign` (ℓ = 2, c = 0.5), `spectral --mutate=kappa` (ℓ = 1, c = 0.5).
7. S6 for ℓ = 1 uses a generic condition at the right end (H0 = F = 0) which does not remove the gauge direction of the exact solution g; its rates are therefore compared to 2e-2 (S-B) as declared but
   are expected to carry that error; the existence of a growing eigenvalue is the check. S6 compares roots with 0.1 <= W <= 8 only.

## Result

Status words as in AGENTS.md. Numbers are in `polar_mads_output.txt` (assembled from the raw folder `I243-negative-mass-sprite2`).

- **The AdS condition** (*checked symbolically*, E1–E6, two parameter sets each). At ρ → −∞ the ℓ = 2 system Φ = (H0, Π, K, F) has the exponents r^s, s = 0 (K), −1 (H0), −1 (F), −2 (Π) and no logarithm;
  the ℓ = 1 system (H0, H2, F) has s = 0 (H0), −1, −1. Dirichlet means that the sources vanish up to the boundary diffeomorphisms and the Weyl rescaling. **ℓ = 2 removes the two solutions that carry a
  source, K → const (a boundary metric perturbation that is no Weyl rescaling) and F ~ 1/r (the scalar source), and keeps H0 ~ 1/r and Π ~ 1/r²** (2 of 4). **ℓ = 1 has no graviton source** (the three
  boundary metric components are removable by (x₁, T₀, S₀) for W² ≠ −2c); it removes the one solution with a scalar source, F₁ ≠ κ H0∞, κ = √2 c/(2c + W²), and keeps two of three, one of them
  the gauge solution g of #218 (E6b: g satisfies the condition identically). The same data map gives #218's radial condition β = 0 (in the gauge δφ = 0, K = 2Y/R, K∞ = −2β; by hand, not a run).
- **Counts** (*numerical evidence*, real W in [0.01, 24] per b, 12 values of c = 1e-4 … 10, the counts of R1 and R2 are equal at all 24 members). **ℓ = 1: exactly one growing mode for 0.03 ≤ c ≤ 10**, none in range for c ≤ 0.01
  (the root is below W = 0.01 there: W/c = 0.675 at c = 0.03, so W ≈ 0.007 at c = 0.01, not searched). Rates W = 0.0203 … 13.894 per b, e-folding time 49.4 … 0.072 b. **ℓ = 2: none for c ≤ 5; two at c = 10**
  (W = 1.0495, 10.572). Supplementary R1 members: none at c = 6, two at c = 7, 8, 9. A growing mode is therefore not a property of every M-AdS wormhole at ℓ = 2, but is at ℓ = 1 from c = 0.03 on, in the range searched.
- **The limit c → 0⁺ is not reproduced as posed** (§3.4). The complex roots of the M-AdS determinant do not approach the Ellis polar quasinormal modes: |D| at the Ellis mode is 0.184 (ℓ = 2) and 0.301 (ℓ = 1),
  independent of c from 1e-4 to 1e-3. What does hold: at real W, |D| of the M-AdS determinant approaches #218's Ellis determinant linearly in c (relative difference 8.5e-5 at ℓ = 2 and 2.3e-4 at ℓ = 1 at c = 1e-4, a factor
  10 below c = 1e-3), and the ℓ = 1 rate goes to 0 with c. The first is the check L5, added after the failure (§0.6).
- **Checks.** R1 and R2: counts equal, roots equal to 4.7e-9 or better; the declared 1e-6 on |D| at the probes is **not met** at W = 0.01 for ℓ = 1, c ≥ 0.2 (§3.1). S6 (Chebyshev): ℓ = 2 counts agree at all 9 members
  tried, with a root at c = 10 to 3.3e-4; ℓ = 1 finds a growing eigenvalue at c ≥ 0.2 to 1–3.4%, but its count is spoiled by spurious eigenvalues near W = 0.1–0.14 at 4 members (§3.2).
  Complex Chebyshev eigenvalues (W ≈ 0.1 + 1.0 … 3.7i) do not refine to roots by complex shooting (§3.3).
- **Controls.** `L_sign` changes the count at (ℓ = 2, c = 0.5) from 0 to 12 and fires. `ads_flip` and `rmax` do **not** change the counts (the ℓ = 1 rate moves from 0.4622 to 0.3643 and 0.5210); eight other mutations fire (§3.5).

## 1. The AdS end of the polar systems

Set u = 1/|ρ|. A = 2c/u² + (1 + 2c) − (4c/3π) u + (4c/15π) u³ − … (E1: against the closed form at ρ = −40 and as a solution of A″ = 2(A − 1)/R², to u⁶), R² = 1 + 1/u², φ₀′ = √2/R². The scalar mass at the end
is m²ℓ² = 2 (V_φφ → 4c, ℓ² = 1/2c): falloffs 1/r and 1/r². `derive` takes the matrices of `polar_derive.py` (D.reduce_l2, D.reduce_l1 and the gauge solution; unchanged), expands them in u (E2),
solves the system as a formal series with the logarithms allowed (E3), maps each solution to Fefferman–Graham gauge (h_ρρ = h_ρt = h_ρA = 0, by series; E5, E6) and reads the boundary data
(a, b, d, e, α) = (tt, tA, trace of AB, traceless AB, scalar source) at order r² and 1/r:

| item | ℓ = 2, Φ = (H0, Π, K, F) | ℓ = 1, (H0, H2, F), K = −H2 |
|---|---|---|
| exponents r^s (E2) | 0 (K), −1 (H0), −1 (F), −2 (Π); eigenvalues independent of c, W, L | 0 (H0), −1, −1 |
| logarithms (E3) | none; 4 free parameters K₀, H0₁, F₁, Π₂ | none; 3 free parameters |
| data of the RW fields | (a, b, d, e, α) = (0, 0, K₀, 0, F₁); no r¹ term after the transformation (E5) | (a, b, d, α) from H0∞ = H0(u = 0), F₁ |
| shifts under x₁ (ξ^ρ = x₁ r), T₀, S₀ (E4, from the Lie derivative) | a: 4c x₁ − 4cW T₀; b: −2c T₀ + W S₀; d: −2x₁ − L S₀; e: 2 S₀; α: √2 x₁ | same, L = 2, no e |
| invariants | K₀ and F₁ (S₀ = T₀ = x₁ = 0 from e, b, a) | α_inv = F₁ − κ H0∞, κ = √2 c/(2c + W²) (E6a, both parameter sets) |
| kept (Dirichlet) | K₀ = 0, F₁ = 0: span of the H0₁ and Π₂ solutions | α_inv = 0: span of g and the solution with H0∞ = 0, F₁ = 0 |
| removed | the K₀ and F₁ solutions | the solution with F₁ ≠ κ H0∞ |

"Dirichlet" is conditional on this reading (sources fixed up to boundary diffeomorphisms and Weyl rescaling; the scalar in the standard quantization, whose source is the 1/r coefficient; the other
quantization, F₁ free, is not computed). E6b is an independent test of κ: the closed form of g (not the series machinery) has F₁ = κ H0∞ at c = 1/3, W² = 2 and c = 2, W² = 3/5.

## 2. Counts

R1: rtol 1e-8, 60 points, ads ×1; R2: rtol 1e-10, 150 points, ads ×2 (§0.5). Real W in [0.01, 24] per b, Dirichlet at the AdS end. n = roots + 2 (flagged dips) with the rule of §0.5.4; every counted root
is stable under two other start seeds (|D| ≤ 5.1e-14 at the root for 5 and 11). "Orientation jumps" (sign changes of D with |D| ≈ 0.6–0.9, not roots) are in the last column.

| c | ℓ = 1 modes (R1, R2) | ℓ = 1: W per b (R2) | W² | 1/W | ℓ = 2 modes (R1, R2) | ℓ = 2: W per b (R2) | orientation jumps ℓ = 2 (R2) |
|---|---|---|---|---|---|---|---|
| 0.0001 | 0, 0 | - | - | - | 0, 0 | - | 0.911 |
| 0.001 | 0, 0 | - | - | - | 0, 0 | - | 0.911 |
| 0.01 | 0, 0 | - | - | - | 0, 0 | - | 0.911 |
| 0.03 | 1, 1 | 0.02025834 | 0.0004104 | 49.36239 | 0, 0 | - | 0.911 |
| 0.1 | 1, 1 | 0.07217458 | 0.00520917 | 13.85529 | 0, 0 | - | 0.911 |
| 0.2 | 1, 1 | 0.15573172 | 0.0242524 | 6.42130 | 0, 0 | - | 0.911 |
| 0.5 | 1, 1 | 0.46217372 | 0.213605 | 2.16369 | 0, 0 | - | 0.911, 1.982 |
| 1 | 1, 1 | 1.08617227 | 1.17977 | 0.92066 | 0, 0 | - | 0.911, 1.040 |
| 2 | 1, 1 | 2.46433668 | 6.07296 | 0.40579 | 0, 0 | - | 0.911, 1.364 |
| 3 | 1, 1 | 3.88059058 | 15.059 | 0.25769 | 0, 0 | - | 0.911, 1.981 |
| 5 | 1, 1 | 6.73493334 | 45.3593 | 0.14848 | 0, 0 | - | 0.911 |
| 10 | 1, 1 | 13.89370007 | 193.035 | 0.07198 | 2, 2 | 1.04948222, 10.57224093 | 0.911, 20.170 |

Supplementary (R1 only, ℓ = 2): c = 6: none; c = 7: 1.869469, 5.575660; c = 8: 1.447750, 7.381434; c = 9: 1.210327, 9.011806. The ℓ = 1 rate: W/c = 0.675, 0.722, 0.779, 0.924, 1.086, 1.232, 1.294, 1.347, 1.389 at c = 0.03 … 10.
The radial rates of #218 for comparison at c = 0.5, 1, 10: 1.7098, 2.3784, 15.2214.

## 3. Checks

### 3.1 R1 against R2
Counts equal at all 24 (ℓ, c). Roots agree to 4.7e-9 relative (worst: ℓ = 1, c = 0.03). The determinants at W = 0.01, 0.1, 1, 3, 8, 24 agree in |D| to 3.8e-10 for ℓ = 2 and to 1.6e-6 for ℓ = 1 at W ≥ 0.1;
**at W = 0.01 for ℓ = 1 the relative difference is up to 1.5e-4 at c ≥ 0.2 (1.9e-6 at c = 0.2), against the declared 1e-6**: there |D| is only 1.2e-6 … 1.8e-4 over the members (the ℓ = 1 determinant vanishes as W → 0) and the absolute
difference is at most 6.5e-10. `report` therefore exits 1; the declared tolerance is not loosened.

### 3.2 S6, Chebyshev
Two domains: u = 1/|ρ| ∈ (0, 0.1] with the kept conditions exact at u = 0, ρ ∈ [−10, 60] with two generic conditions at ρ = 60, N = 70 and 100 (the system matrices and the conditions are shared with the shooting;
the series, the integration, the matching and the root search are not). Real eigenvalues 0.1 ≤ W ≤ 8 are counted per resolution (§0.6.7). See the S6 block of `polar_mads_output.txt`.

- ℓ = 2: the real count equals the shooting count (0) at c = 0.03 … 5, and 1 at c = 10 (W = 1.0453 S-A, 1.0498 S-B, shooting 1.04948; the second root, 10.57, is outside the window).
- ℓ = 1: a growing eigenvalue near the shooting root at c = 0.2 … 5 (S-B within 3.4e-2, 1.5e-2, 1.5e-2, 1.2e-2, 1.1e-2, 1.0e-2; declared 2e-2, met from c = 0.5; S-A declared 5e-2, met at c = 1, 2, 3, 5).
  **The count criterion is met only at c = 1, 2, 3.** It fails at c = 0.03, 0.1 (S-A has an eigenvalue at W = 0.110, 0.141, none in the shooting window), c = 5 and 10 (S-B has W = 0.105, 0.142) and at c = 0.2, 0.5
  by the rate tolerance. The eigenvalue at W ≈ 0.14 (c = 0.1) is a numerical artifact: it is present at N = 70, X_R = 60, absent at N = 100, and at X_R = 90 it is 0.24 (N = 70) and 0.11 (N = 100) (`xr_dependence.txt` in the output file);
  none of these is claimed as a growing eigenvalue. The right-end condition H0 = F = 0 of the ℓ = 1 problem does not remove the gauge direction, so S6 is weaker there.

### 3.3 Complex eigenvalues
Chebyshev eigenvalues with Re W > 0 and Im W ≠ 0 present in both resolutions (W ≈ 0.1 + (1.0 … 3.7)i at ℓ = 1 and ℓ = 2, nearly independent of c, so from the right end) were refined by complex shooting
(real ρ, R1; `refine`): see the refinement block of `polar_mads_output.txt`, 14 start values (ℓ = 1: c = 0.03 … 5, ℓ = 2: c = 0.03, 0.1, 0.2, 2). None converged to a root. The searches ended at |D| = 0.33 … 0.54 away from
the start, or at W ≈ 1e-7 where the ℓ = 1 determinant vanishes trivially (|D| ≈ 1e-13, the gauge column), or did not move (ℓ = 2, c = 0.2, 2: |D| = 0.35, 0.54); the two ℓ = 2 starts with the largest |Im W| (c = 0.03, 0.1)
reached the 420 s cap with no result. None is counted. This is not an argument-principle count: complex roots away from these starting values are not excluded (#242).

### 3.4 The limit c → 0⁺ (the issue's planted case; **not met as posed**)
- First version (both ends on the rotated contour of `polar.py`, ℓ = 2 and 1): the root searches did not converge near the Ellis mode (|D| at the end 1.2e-4 … 0.18 at ℓ = 2; at ℓ = 1 they ran to ω ≈ 13 − 16i).
  Second version (left frame on the real axis, right frame rotated): ℓ = 2: the root search stalls at |ω − ω_E| = 1.4e-4, 5.2e-4, 1.9e-5 (c = 1e-4, 3e-4, 1e-3) with |D| = 0.18; L1–L3 fail. Both logs are in the output file.
- Cause (diagnostic `limitdiag`): |D| at the Ellis mode W = −iω_E is **0.184 (ℓ = 2) and 0.301 (ℓ = 1) at c = 1e-4, 3e-4, 1e-3, with the left frame on the real axis, and the same with both ends rotated** (except the
  rotated ℓ = 2 run at c = 1e-4, 1.2e-4, where the frame spans e^{60}): the same function at two contours, converging to a limit that is not zero at ω_E. The hypothesis consistent with this: the AdS end reflects. For Re W < 0
  the kept solution is dominated at the throat by the incoming wave, with relative weight e^{2|Re W| x_L} (x_L the tortoise distance to the end, ≈ 1/√c), so the closed system has no root near the open system's mode; its roots
  lie near the real axis. This explanation was not tested further (a test would be a determinant with an absorbing left end, which is the Ellis code).
- P2 and P3 of `polar.py` themselves reproduce (L0, L4: ω = 1.737692 − 0.305138i against 1.74 − 0.305i; 0.681367187 − 0.617753448i against the master equation to 1.5e-12).
- **L5, added after the failure (§0.6), passes**: |D| at real W = 0.3 … 6 against `polar.D_l2` and `polar.D_l1` at c = 0: 8.5e-4 (ℓ = 2) and 2.3e-3 (ℓ = 1) at c = 1e-3, 8.5e-5 and 2.3e-4 at c = 1e-4. This tests the new code path
  (series start, matrices, nodes, matching) against #218's at c → 0⁺, not the quasinormal modes.

### 3.5 Controls and symbolic and numerical checks

| control | breaks | result |
|---|---|---|
| `derive --mutate=data_sign` | sign of the Weyl shift of the trace data | exit 1, E4 and E5 fail |
| `derive --mutate=kappa` | κ → √2c/(2c − W²) | exit 1, E6a and E6b fail |
| `derive --mutate=ads_series` | one coefficient of the A series | exit 1, E1 fails |
| `check --mutate=ser_coef` | Taylor coefficients | exit 1, N1 fails |
| `check --mutate=emit_coef` | the emitted matrices | exit 1, N4 fails |
| `count 2 0.5 --mutate=L_sign` | L → −L | **count 0 → 12, fires** |
| `count 1 0.5 --mutate=ads_flip` | kept space replaced by the F direction | count 1 → 1, root 0.4622 → 0.3643: **silent as a count control** |
| `count 2 0.5 --mutate=ads_flip` | same, ℓ = 2 | 0 → 0, silent (not investigated why) |
| `count 1 0.5 --mutate=rmax` | far boundary at ρ = 4 | count 1 → 1, root 0.4622 → 0.5210: silent as a count control |
| `limitreal 2 --mutate=L_sign` | L → −L | exit 1, L5 fails |
| `spectral 2 0.5 --mutate=L_sign` | L → −L in the pencil | exit 1: Chebyshev eigenvalues at W = 0.13 … 1.7 where the unmutated has none |
| `spectral 1 0.5 --mutate=kappa` | κ sign | exit 1: eigenvalue at W = 1.07 against 0.46 |

Silent controls are reported as such (the design allowed for it, §0.3); the one the issue asks for (a control that changes the count) is `L_sign`. The first version of the S6 rule (an eigenvalue had to appear within 2% in both
resolutions) left `spectral --mutate=L_sign` silent; the rule was changed to per-resolution counts (§0.6), and the first-version outputs are kept in the raw folder (`results/spectral_v1_both_resolutions_filter`).
Symbolic and numerical checks of record: E1–E6 pass (`derive`, exit 0); N1–N4 pass (`check`, exit 0): the Taylor coefficients to 4.7e-11, the emitted matrices to 1.6e-16 against 50 digits (`polar.py`'s own tables, 2.0e-13),
g in the kept span to 8e-9, 6.8e-10, 5.2e-10, the kept series against integration to 1e-14.

## 4. Where this disagrees or failed

- The limit c → 0⁺ (§3.4): not met as posed. P2/P3 of #218 are unchanged and reproduce.
- `polar.find_roots` (#218) counts a simple root next to a grid point three times (a sign change and a flagged dip at the same W: development, ℓ = 1, c = 0.5 gave n = 3). #218's counts, all zero, are not affected.
  The sign of det[QL | QR] with a random start frame (`polar.py`'s seed 3) flips with |D| continuous where the start frame's overlap with the dominant subspace passes through zero (here W = 0.89 and 0.91); `polar.py`
  has the same start frames, so its counts are exposed to the same artifact if a sign change were found; none was.
- Declared tolerances not met: 1e-6 on |D| at W = 0.01 (ℓ = 1, c ≥ 0.2); S6 at ℓ = 1 (§3.2); L1–L3 (§3.4). The R2 tolerance was changed from 1e-12 to 1e-10 before the record (§0.5).
- ℓ = 1 and the end condition: the ℓ = 1 rate depends on the AdS condition (0.4622 against 0.3643 with the flipped kept space); the ℓ = 2 count at c = 0.5 does not change with it. The ℓ = 1 result rests on E6.

## 5. What this does not show

- Real W only for the counts, plus Chebyshev eigenvalues (c ≥ 0.03, a finite cut at ρ = 60 and a window 0.1 ≤ W ≤ 8) and their refinement. No complex-plane count (#242). The ℓ = 1 root for c ≤ 0.01 is below W = 0.01 and not searched.
- ℓ = 1, 2 only; 12 values of c (plus 4 supplementary at ℓ = 2, R1); W above 24 not searched. The ℓ = 2 roots at c = 10 are confirmed by S6 for the lower one only (10.57 is above the S6 window).
- The scalar quantization with F₁ free and any other boundary condition (Neumann, mixed) are not computed. The static region only; no nonlinear evolution (#244).
- The growing ℓ = 1 modes are not interpreted (no check that they are physical dipole modes rather than a feature of the condition E6); the explanation of §3.4 is a hypothesis.

## Reproduce

From this directory, `~/venv/bin/python` (numpy, scipy, sympy, mpmath, numba), `NUMBA_CACHE_DIR` set:

```
polar_mads.py derive; polar_mads.py check; polar_mads.py emit
polar_mads.py count ELL c --res=R1|R2 --out=F.json; polar_mads.py report DIR
polar_mads.py spectral ELL c --ref=DIR/mads_lELL_c_R2.json --out=F.json; polar_mads.py refine ELL c Wre Wim --res=R1
polar_mads.py limit ELL; polar_mads.py limitdiag ELL; polar_mads.py limitreal ELL
```

`polar_mads_output.txt` is these outputs of record (assembled by `assemble_output.py` of the raw folder). The 48 count runs took about 26 min of wall time on three processes (R2 at c = 1e-4 and ℓ = 2 alone 20 min),
`derive` 96 s, `check` 55 s, the limit runs 3–4 min per c.

## References

[ABCKY23], [BCK18], [BKZ12], [BF06]: as in `polar.md`. No other source was used; the AdS/CFT reading of the boundary conditions (sources fixed up to diffeomorphisms and Weyl rescaling) was derived here and checked
against the Lie derivative; it was not compared with a published treatment.

## Coordinator's review (#243)

- **Scope.** The branch adds this note, `polar_mads.py` and its output, and one pointer line at the end of `polar.md`
  §4. `polar.py` and `polar_derive.py` are imported unchanged. The design was saved at 23:52 UTC as `DESIGN.md`, before
  the runs of record. §0.5 was saved before those runs; §0.6 was written after the limit check failed and is marked so.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `derive` (E1–E6, 26 min) and `check` (N1–N4) pass, with the stored
  verdicts. `count 1 1.0 --res=R1` gives the root W = 1.0861722716746138 against the stored 1.0861722716746136.
  `derive --mutate=kappa` fails E6a and E6b, as stored. Raw: `I243-negative-mass-sprite2/mac_review`.
- **The first criterion was ill-posed**, in the issue, not in the work. A reflecting AdS end has normal modes, not
  quasinormal modes. As c → 0⁺ the AdS end recedes, but the determinant's zeros need not approach the Ellis
  quasinormal modes. L5, the real-W limit, added after the failure with its rule fixed before it ran, is the planted
  case that applies. No threshold was moved.
- **The ℓ = 1 growing mode** at c = 0.03 … 10 is the main result. It rests on three things this work does not check
  independently:
  - the derived AdS condition (E5, E6), conditional on reading Dirichlet as sources fixed up to boundary diffeomorphisms
    and Weyl rescaling;
  - the standard quantization of the scalar;
  - that the root's solution is not the gauge solution g. The AdS kept space contains g, and S6 does not remove the gauge
    direction at ℓ = 1. The determinant vanishes on g only near W ≈ 1e-7 (§3.3), so the root at W ~ 1 is probably
    physical, but no gauge-invariant check of it was made.

  `ads_flip` moves the root (0.4622 to 0.3643) but does not remove it. The Chebyshev check S6 confirms the rate only to
  1–3 % and only at c ≥ 0.2. All three are filed as a follow-up.
- **Other disclosures.** `report` exits 1, because the declared 1e-6 on |D| at the W = 0.01 probes is not met for ℓ = 1,
  c ≥ 0.2. `ads_flip` and `rmax` do not change the counts. The S6 rule was changed after `L_sign` left it silent, and the
  first outputs are kept. `polar.py`'s random start frame and `find_roots`' triple count are added to #666.
- **Status.** The counts are *numerical evidence* on real W in [0.01, 24] per b. The ℓ = 1 mode is *conditional* on the
  AdS condition and the quantization named above. E1–E6 are *checked symbolically*.
