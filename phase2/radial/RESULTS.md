# Radial (l = 0) stability of the signed-source sextic boson stars

Model as in `../boson_star.py` (Shirokov arXiv:2608.24577): λ = 10240, μ = λ²/4.8, m = 1, G_ab = 8πε T_ab,
ε = +1 canonical, ε = −1 phantom. Perturbations ∝ e^{iσt}; **σ² < 0 is unstable**.
Throughout, **ω is the physical frequency** (α(∞) = 1), and N is the Noether particle number
N = ∫ 4π r² ω φ² (a/α) dr, which does not depend on ε.

## 1. Equations (`derive_radial.py`, output in `derive_radial_output.txt`)

Metric e^{ν}, e^{λ} perturbed by n(t,r), l(t,r). Field Φ = [φ₀ + F + iG] e^{−iωt}, and everything ∝ e^{iσt}
(F → A, G → B, n → N_, l → L). sympy builds G_ab − 8πεT_ab and the KG equation from the metric, linearizes
them, and reduces as follows:

- background: reproduces the `boson_star.py` equations exactly (residual 0). The θθ equation follows from Bianchi.
- (tr) constraint: L = 8πε [r φ₀' A − ω (a/α) Ψ / r]
- Ψ (the perturbation of the enclosed charge) is defined by iσΨ = r²(α/a)(φ₀B' − φ₀'B). With the
  gauge invariant G̃ = iσB + ωφ₀N_/2, the imaginary KG equation (current conservation) integrates to
  Ψ' = r²(a/α) φ₀ (G̃ − ωφ₀L/2 − 2ωA)
- (rr) constraint: N_' is algebraic in (A, A', G̃, Ψ), with no undifferentiated N_ (gauge).
- the Ψ definition becomes −σ²Ψ = r²(α/a)(φ₀G̃' − φ₀'G̃ − ωφ₀²N_'/2)
- the real KG equation gives A'' = (…) − σ² (a/α)² A + …, linear in σ².

The result is a closed 4th-order system for (A, A', G̃, χ = Ψ/φ₀) that contains σ only as σ², with ε kept
symbolic. **Check:** with the reduced system substituted back, the residuals of all six linearized equations
(tt, tr, rr, θθ, KG_R, KG_I) simplify to exactly 0. The full expressions are printed in
`derive_radial_output.txt`. `radial_rhs_generated.py` is generated from them, so no hand transcription is
involved. The structure (one Noether-charge function, one gauge-invariant phase, metric removed by the two
constraints) matches Gleiser–Watkins/Jetzer/Kain. I did not compare against their printed equations term by
term. The symbolic residual check is the validation of the derivation.

## 2. Numerical method

**Background (`background.py`).** The shooting stars of `boson_star.py` are trustworthy only to r ≈ 23. I
re-solve each star as a two-point BVP (`scipy.solve_bvp`, tol 1e-9, R = max(60, 30/√(1−ω²))) in the variables
ψ = ln φ, u = φ'/φ, m, ν:
- regular series at r₀ = 1e-3;
- decaying Yukawa tail u(R) = −√(1−ω²) − 1/R;
- Schwarzschild matching for ν(R), which normalizes α(∞) = 1.

The log variable keeps the exponentially small tail well conditioned (φ(R)/φ_c ~ 1e-20). Families are
continued in ω, in N with ω free (this passes ω-folds), or in α(0) with ω free (this passes N-extrema). At
the campaign stars the BVP reproduces `boson_star.py`: M = +0.014626 at ω = 0.75 and M = −0.014580 at
ω = 0.7603.

**Eigenproblem (`radial_modes.py`).** I used shooting with the compound-matrix (bivector) method:
- the 2-plane of regular solutions is integrated from r₀ (A₀, G̃₀ free; χ = O(r³));
- the 2-plane of decaying solutions is integrated inward from R. It starts on the spectral projector of the
  far-field matrix in the variables (A, A', G̃, χ/r²), whose eigenvalues reproduce ±√(1−(ω±σ)²) (checked);
- the two planes are matched at r_m (where φ = 10⁻³ φ_c);
- D(σ²) is the normalized wedge product, and eigenvalues are its zeros.

Why this method: plain 2-column shooting failed. The two decaying solutions have different rates, so their
span collapses numerically and D jumped by orders of magnitude. The bivector method keeps the plane
orthonormal. Bound modes exist only for σ² < (1−ω)², the threshold of the continuum.

**Independent check (`fd_check.py`, `complex_check.py`).** This is a second-order box-scheme finite-difference
discretization of the same first-order system on a stretched grid. It gives a generalized pencil
(K₀ + σ²K₁)y = 0, which I solve by dense QZ (cond K₀ ~ 1e22 defeats sparse shift-invert). It shares only the
derived equations with the shooting code. It also returns **complex** σ², which shooting along the real
σ²-axis cannot see. One spurious exact σ² = 0 eigenvector appears; it is localized in the outer tail, where
φ₀ underflows, and is discarded.

## 3. Validation on the canonical family (ε = +1)

Scan (`scan_canonical.py`, `scan_eps+1.json`):

| ω | M | N | lowest σ² |
|---|---|---|---|
| 0.750 | +0.0146260 | 0.0159284 | none in [−4, (1−ω)²) → stable |
| 0.800 | +0.0114777 | 0.0118555 | none (stable) |
| 0.850 | +0.0094304 | 0.0093676 | none (stable) |
| 0.880 | +0.0086225 | 0.0084324 | none (stable) |
| 0.900 | +0.0082617 | 0.0080267 | +9.462e-3 (just below threshold 1.0e-2) |
| 0.910 | +0.0081437 | 0.0078962 | +6.205e-3 |
| 0.920 | +0.0080761 | 0.0078223 | +2.376e-3 |
| 0.925 | +0.0080647 | 0.0078099 | +3.448e-4 |
| 0.930 | +0.0080709 | 0.0078166 | **−1.685e-3** |
| 0.935 | +0.0080974 | 0.0078450 | −3.638e-3 |
| 0.940 | +0.0081478 | 0.0078988 | −5.431e-3 |
| 0.950 | +0.0083413 | 0.0081034 | −8.177e-3 |
| 0.960 | +0.0087168 | 0.0084964 | −9.236e-3 |

Fine scan with 17 stars on ω ∈ [0.923, 0.931] (`crossing.py`, `crossing_p.txt`), using polynomial fits:

| | ω |
|---|---|
| dM/dω = 0 | 0.92584446 |
| dN/dω = 0 | 0.92584446 |
| σ² = 0 | **0.92584444** |

**The zero crossing of the fundamental mode coincides with the extremum of M and N to 2×10⁻⁸ in ω.** The
extremum is a minimum of M. The stable side is ω < 0.9258, where dM/dω < 0 and dN/dω < 0, as expected.
The first law dM = ω dN holds to ~5×10⁻⁵ by finite differences, which independently checks the background
and the M/N extraction.

**Update from #194** (`taylor_radial.md`, `taylor_radial_output.txt`):
- The crate's double-double stars put σ² = 0 at ω = 0.92584445575959772786, dN/dω = 0 at ...802 and dM/dω = 0 at ...803.
  These are equal to 1.6×10⁻¹⁹. The fits above are off by 1.6×10⁻⁸, 4.2×10⁻⁹ and 4.2×10⁻⁹, so "coincides to 2×10⁻⁸"
  describes the stored fits, not the stars.
- *Added by the coordinator:* the review's own shooting code (negative-mass-raw `I194-mac-review`, K1b) puts dM/dω = 0
  at 0.9258444559, 1.9×10⁻¹⁰ from the crate.

Convergence (`convergence.py`, `convergence_output.txt`). The eigenvalue changes by ≤ 2×10⁻¹⁰ (relative
≤ 3×10⁻⁷) under each of the following:
- integrator rtol 1e-10 → 1e-12;
- r_m × 0.7 or × 1.4;
- eigen-solver R − 15;
- background tol 1e-9 → 1e-10;
- background R + 30.

For example, ω = 0.94 gives σ² = −5.4314738e-3 in every variant. The FD check gives σ² = −5.449e-3 at
n = 300, consistent with O(h²) (more resolutions are in `fd_check_output.txt`, see §6). **Update from #194:** the crate gives σ² = −5.43147383546923512697530554200×10⁻³ at ω = 0.94, equal to every stored digit; the FD value is off by 3.2×10⁻³ relative, its discretization. FD finds no complex
eigenvalue with |σ²| < 0.3 at ω = 0.75 or 0.94 (n = 300 and 600).

Canonical low-ω / strong-field part (`lowscan.py`, `strongfield.py`; `low_p.txt`, `strong_p.txt`,
`strong_p_turn.txt`).
- Along the canonical family **N and M keep growing down to ω ≈ 0.200, where N peaks at ≈ 42.73
  (M ≈ 11.93, max 2m/r ≈ 0.66)**. The value "ω_min = 0.316" corresponds to N ≈ 9.2, not to a turning point.
- At the 11 values of N from 0.3 to 42.6 in `low_p.txt` (160 + 160 grid points, §6) the fundamental σ² is
  positive, falling from 8.57e-2 to 4.04e-5.
- The fundamental σ² stays positive and drops toward 0 as that maximum is approached:

| α(0) | ω | N | M | σ²₀ |
|---|---|---|---|---|
| 0.9 | 0.3812 | 2.017 | 0.872 | 2.25e-2 |
| 0.8 | 0.3286 | 7.048 | 2.632 | 7.57e-3 |
| 0.7 | 0.2949 | 13.95 | 4.776 | 3.48e-3 |
| 0.6 | 0.2671 | 21.97 | 7.025 | 1.73e-3 |
| 0.5 | 0.2426 | 30.30 | 9.146 | 8.49e-4 |
| 0.4 | 0.2210 | 37.79 | 10.88 | 3.59e-4 |
| 0.35 | 0.2116 | 40.638 | 11.4994 | 1.96e-4 |
| 0.30 | 0.20353 | 42.4079 | 11.86739 | 6.59e-5 |
| 0.28 | 0.200834 | 42.69442 | 11.925379 | +2.00e-5 |
| 0.27 | 0.199631 | 42.72676 | 11.931862 | **−2.01e-6** |
| 0.26 | 0.198538 | 42.67740 | 11.922043 | **−2.36e-5** (past the maximum, N falling) |

**The second turning point also reproduces the criterion.** A rescan from α₀ = 0.280 to 0.262 in steps of
0.001 (`strong_p_turn.txt`, #9 on win2, raw `I9-win2` at 30241af) has one sign change of σ₀², between
α₀ = 0.271 (+1.68e-7, ω = 0.199746) and 0.270 (−2.01e-6, ω = 0.199631). `strong_refine.py`
(`strong_refine_output.txt`) puts σ₀² = 0 at α₀ = 0.270923 and the maxima of N and M at 0.270924, from
parabolas through the largest row and its neighbours. They agree to 1.3×10⁻⁶ in α₀, against the 0.001 step.
Beyond it the star is unstable.
(The value "ω_min = 0.316" corresponds to N ≈ 9.2, not to a turning point; the family continues to ω ≈ 0.199.)

## 4. Phantom family (ε = −1)

High-ω scan (`scan_eps-1.json`):

| ω | M | N | lowest σ² |
|---|---|---|---|
| 0.7500 | −0.0154193 | 0.0168547 | none (stable) |
| **0.7603 (campaign)** | **−0.0145805** | **0.0157438** | **none in [−4, 0.0575) → stable** |
| 0.8000 | −0.0119681 | 0.0123897 | none (stable) |
| 0.8500 | −0.0097452 | 0.0096881 | none (stable) |
| 0.9000 | −0.0084615 | 0.0082156 | none (stable) |
| 0.9200 | −0.0082351 | 0.0079664 | +3.597e-3 |
| 0.9250 | −0.0082129 | 0.0079424 | +1.603e-3 |
| 0.9275 | −0.0082081 | 0.0079372 | +5.801e-4 |
| 0.9300 | −0.0082078 | 0.0079369 | **−4.501e-4** |
| 0.9350 | −0.0082222 | 0.0079523 | −2.494e-3 |
| 0.9400 | −0.0082593 | 0.0079919 | −4.446e-3 |
| 0.9500 | −0.0084205 | 0.0081623 | −7.705e-3 |
| 0.9600 | −0.0087488 | 0.0085059 | −9.475e-3 |

Fine scan (`crossing_m.txt`):

| | ω |
|---|---|
| dM/dω = 0 | 0.92890838 |
| dN/dω = 0 | 0.92890838 |
| σ² = 0 | **0.92890846** |

The crossing coincides with the extremum to 8×10⁻⁸. The phantom first law is **dM = εω dN = −ω dN**, which
holds to ~8×10⁻⁵. The extremum is a maximum of M, i.e. a minimum of |M|. Because dM = εω dN, M and N always
have their extrema at the same ω, for either sign of ε.

**Update from #194:**
- The crate puts σ² = 0 at ω = 0.92890843105816652504, dN/dω = 0 at ...522 and dM/dω = 0 at ...524, equal to 1.8×10⁻¹⁹.
- The stored dN/dω = 0 and dM/dω = 0 (0.92890838) are off by 5.1×10⁻⁸, so "coincides to 8×10⁻⁸" is the stored fit's error.
- *Added by the coordinator:* the review's shooting code gives dM/dω = 0 at 0.9289084310, 3.6×10⁻¹¹ from the crate.

For the campaign star there is no sign change of D on σ² ∈ [−4, (1−ω)²) at two tolerances
(`deep_negative_output.txt`, `convergence_output.txt`). That excludes real growth rates up to |σ| = 2 in code
units (e-folding time ≥ 0.5) and beyond. The FD complex-spectrum check for ε = −1 finds no complex eigenvalue; see §6.

Low-ω / strong-field phantom (`lowscan.py` via N-continuation, `strongfield.py` via α(0); `low_m.txt`,
`strong_m.txt`):
- The phantom family has a **fold in ω (ω_min ≈ 0.42226 at N ≈ 5.6)**. N and |M| are monotone through it,
  and ω turns back up.
- The fundamental σ² stays positive and smooth across the fold. No mode crosses there.

| α(0) / N | ω | N | M | σ²₀ |
|---|---|---|---|---|
| N = 0.3 | 0.4947 | 0.30 | −0.171 | 1.02e-1 |
| N = 1 | 0.4477 | 1.00 | −0.496 | 5.23e-2 |
| α₀ = 1.10 | 0.4313 | 2.04 | −0.950 | 3.59e-2 |
| α₀ = 1.15 | 0.4228 | 4.34 | −1.932 | 2.49e-2 |
| α₀ = 1.17 (fold) | 0.42226 | 5.46 | −2.404 | 2.25e-2 |
| α₀ = 1.20 | 0.4230 | 7.33 | −3.193 | 1.99e-2 |
| α₀ = 1.25 | 0.4269 | 10.92 | −4.718 | 1.72e-2 |
| N = 12 | 0.4284 | 12.00 | −5.181 | 1.66e-2 |
| α₀ = 1.30 | 0.4328 | 15.07 | −6.502 | 1.55e-2 |
| α₀ = 1.40 | 0.4479 | 24.91 | −10.84 | 1.36e-2 |
| α₀ = 1.50 | 0.4653 | 36.65 | −16.20 | 1.27e-2 |

Over the whole range reached (max |2m/r| ≈ 0.69 at α₀ = 1.5), no extremum of N or M was found on the
phantom low-ω side, and no unstable radial mode.

## 5. Conclusions

1. **Canonical:** reproduced the textbook result at both turning points of the family. The fundamental
   mode crosses σ² = 0 at the weak-field extremum of M and N (ω = 0.925844), to 2×10⁻⁸. It crosses again
   at the strong-field maximum of N and M (ω ≈ 0.1997, N ≈ 42.727), to 1.3×10⁻⁶ in α₀. The stable
   side is dN/dω < 0 between them.
2. **Phantom:** the campaign star ω = 0.7603 is **radially (l = 0) linearly stable**.
   - The family is stable for ω ≲ 0.9289 and unstable above it. The instability sets in exactly at the
     common extremum of M and N (minimum of |M|).
   - **For this family the turning-point criterion carries over to ε = −1, if it is stated in N:**
     instability onset at dN/dω = 0, stable side dN/dω < 0. Stated in M, the sign of the stable-side
     inequality flips, since dM/dω = −ω dN/dω > 0 there. The "dM/dω < 0" rule is not ε-invariant; the
     N-rule is.
   - Plausible reason, not proven here: at dN/dω = 0, ∂_ω(background) is a σ = 0 solution with δN = 0. That
     argument is kinematic and does not use the sign of the energy functional. Which side is stable is not
     given by that argument. Here it was found numerically.
   - The ω-fold of the phantom family (ω ≈ 0.4223) is **not** a stability change, as expected: neither M nor
     N is extremal there.
3. **Physical caveat on the high-ω result.** At ω ≈ 0.93 the stars have |M|/R ~ 10⁻³. The instability there
   is essentially the flat-space Vakhitov–Kolokolov (Q-ball) instability, dN/dω > 0, and gravity is a
   perturbation. That is why the two signs give almost the same numbers: σ² crosses at 0.92584 vs 0.92891.
   It is a weak test of how ε enters. The strong-field phantom branch (|2m/r| up to 0.69 at α₀ = 1.5, and 7.5 at ω → 1 in §7) is the more
   meaningful test, and it is stable with no turning point within the range reached.

## 6. Caveats / open items

- **Root grids.** `lowest_modes` brackets roots on a fixed σ² grid, so a pair of roots between two grid
  points is lost. #9 (win2, raw `I9-win2` at 30241af) ran `lowscan.py` at 16 + 16, 80 + 80 and 160 + 160
  points. The 80 and 160 point rows agree root for root in all 14 rows (`cmp_lowscan.py`). The 16-point
  grid missed the lowest root at ε = +1, N = 3 (1.637e-2, where it listed 1.749e-1) and at ε = −1, N = 12
  (1.661e-2, where it listed 1.379e-1), and higher roots in 7 more rows. No row has a negative root at any
  grid. `low_p.txt` and `low_m.txt` hold the 160-point rows.
  - **Update 2026-12-18 (#56; raw `I56-rpi5` at 6143f4dd8, numerical evidence).** The grids of `scan_canonical.py`
    (16 + 16), `crossing.py` (8 + 8, first root only) and `strongfield.py` (24 + 40 on [−0.2, 0.1]) were rechecked:
    each stored table was rerun at 5 times the grid points and compared row by row with `cmp_scans.py` (rtol 2e-5;
    a row agrees when the root count, the `?` flags and every root agree). Every row of every table agrees, so no
    row was rerun at 10×, and the lowest root changes sign in no row. All nine stored tables stand and none is edited.

    | table | grid, stored → 5× | rows | rows that differ | lowest-root sign changes | largest root difference |
    |---|---|---|---|---|---|
    | `scan_eps+1.json` | 16 + 16 → 80 + 80 | 13 | 0 | 0 | 3.4e-11 relative |
    | `scan_eps-1.json` | 16 + 16 → 80 + 80 | 12 | 0 | 0 | 8.5e-11 relative |
    | `fine_p.txt` | 16 + 16 → 80 + 80 | 6 | 0 | 0 | none (same digits) |
    | `fine_m.txt` | 16 + 16 → 80 + 80 | 5 | 0 | 0 | none |
    | `crossing_p.txt` | 8 + 8 → 40 + 40 | 17 | 0 | 0 | none |
    | `crossing_m.txt` | 8 + 8 → 40 + 40 | 17 | 0 | 0 | none |
    | `strong_p.txt` | 24 + 40 → 120 + 200 | 11 | 0 | 0 | none |
    | `strong_m.txt` | 24 + 40 → 120 + 200 | 8 | 0 | 0 | none |
    | `strong_p_turn.txt` | 24 + 40 → 120 + 200 | 19 | 0 | 0 | none |

    The two json tables differ from the stored roots by at most 9.2e-14 absolute, inside the root finder's
    tolerance. The crossings of `crossing_p.txt` and `crossing_m.txt` do not move: dM/dω = 0, dN/dω = 0 and
    σ² = 0 fall at 0.92584446, 0.92584446 and 0.92584444 for ε = +1, and at 0.92890838, 0.92890838 and 0.92890846
    for ε = −1, in the stored and the rerun tables alike. In `strong_p_turn.txt` the lowest σ² crosses zero
    between α_c = 0.2710 (+1.6831e-07) and 0.2700 (−2.0145e-06) in both. The comparer's self-test (a dropped
    root) and a scaled-root mutation fired on all nine pairs, and a flipped `?` flag on the seven tables whose rows
    carry one (`crossing.py` rows carry none).
    This is a spread between two grid densities of the same code: it shows that no pair of roots hides between the
    stored grid points of these rows, not that D is right.
  - **Coordinator's review (2026-12-18).** Branch `wip/i56-root-grids` at 289ddf1 (one commit, the normal identity,
    this update only), raw `I56-rpi5` at 6143f4dd8. The ten commands (`jobs.txt` there) are the pilot and the nine
    fixed in #56 before it was assigned, so no design commit was needed. Rerun on the Mac from `phase2/radial`:
    `python3 scan_canonical.py -1 0.925,0.9275,0.93,0.9325,0.935 --nneg=80 --npos=80` (212 s) writes a log identical to
    the Pi's `fine_m_5x.log`, and `python3 cmp_scans.py fine_m.txt <that log> --selftest` passes 5 of 5 rows with its
    self-test (a dropped root) firing. The json roots differ from the Pi's by at most 1.1e-13 absolute, the size of
    brentq's xtol, and the backgrounds by 1e-12 relative (another machine and Python stack). Recommended task 3, a
    root below −0.2 in the strongfield rows, is filed: continuity in α does not exclude one for the phantom rows,
    whose spectrum can be complex, so a pair could reach the real axis below the window.
  - The grids are log-dense near 0, where the sign question lives. **Negative σ² can still be missed only if an
    even number of roots sits between grid points.** The stronger statement for the campaign stars, "no root on
    [−4, 0)", comes from 40 log-spaced points plus the FD spectrum.
- **FD and complex-spectrum checks** (the cells a container restart cut off were completed by #9):
  - FD lowest σ² converge under n = 250/400/550 and agree with shooting: ε=+1 ω=0.94 −5.437e-3 (shooting
    −5.431e-3); ε=−1 ω=0.94 −4.4599e-3, −4.4514e-3, −4.4487e-3 (shooting −4.446e-3); ε=−1 ω=0.9275
    +5.816e-4 (shooting +5.801e-4); ε=−1 ω=0.7603 no bound mode (lowest FD value 0.05844 sits above the
    continuum threshold 0.05746).
  - Complex spectrum (|σ²| < 0.3): none for ε=+1 ω=0.75, 0.94 and ε=−1 ω=0.7603, 0.85, 0.94 at n = 300 and
    600. At ε=−1 ω=0.94 the real bound σ² is −4.456e-3 (n = 300) and −4.448e-3 (n = 600), matching shooting
    −4.446e-3.
- The FD pencil is extremely ill-conditioned because coefficients carry φ₀ ~ e^{−kr}. Eigenvalues are
  stable under refinement where checked, but the dense solve limits n to ≈ 1200.
- Masses here are true ADM masses; the +2 % difference from the paper is the paper's 5 %-radius mass
  convention (see ../mass_check/RESULTS.md). Does not affect the stability statements.
- Only l = 0. The phantom star could still be unstable to l ≥ 1 or to non-linear perturbations.
- The full (unfolded) phantom family beyond α₀ = 1.5 and whether it develops an N-extremum: checked in §7 (#10),
  to where the solver stops at ω → 1. Still not checked: l ≥ 1, non-linear perturbations, and anything past ω = 1.

## 7. Phantom family beyond α₀ = 1.5, to ω = 1 (#10, rpi5)

**N and |M| rise strictly along the whole branch, from the ω-fold at α₀ = 1.172 to where the solver stops, and there is
no extremum of N.** The solver stops where ω reaches 1 (ω = 0.99994 at α₀ = 4.017906, N = 801.96, M = −610.49). That is
a limit of the boundary condition, not of the star: with a tail condition that has no k the star continues smoothly
through ω = 1, at N = 802.084, M = −610.617. The turning-point rule therefore predicts no change of radial stability on
this branch, and none of the ten stars scanned has a negative σ² (status: *numerical evidence*).

Raw output is in `negative-mass-raw/I10-rpi5` (commit 2feb44d), the code is `phantom_follow.py`,
`phantom_checks.py`, `phantom_modes.py`, `phantom_converge.py`, `phantom_fd.py`, `phantom_stop.py` and
`phantom_graph.py`, all written on rpi5 (one process at a time, `nice -n 10`). The table `phantom_family.txt` and the
figure `phantom_family.svg` are made from `follow.jsonl` and `modes.jsonl` by `phantom_graph.py`.

![N, |M|, σ² and the size of the star along the branch](phantom_family.svg)

### Reruns first

`fold_scan.py` was rerun over its stored range before anything was extended (`fold_rerun_check.py`, raw
`fold_rerun_p.log`, `fold_rerun_m.log`).
- ε = +1, `fold_scan.py 1 0.33 43` against `fold_p.txt`: all 40 rows equal to the printed digits (the mesh node counts
  differ
  in every row, by 1 to 152 nodes), and the same final failure ("maximum number of mesh nodes", N = 42.7327).
- ε = −1, `fold_scan.py -1 0.5 40`, against the 11 stored phantom rows of `strong_m.txt` and `low_m.txt`, interpolated in
  ln N: worst relative difference 1.4×10⁻⁵ (the printed precision).
- σ² of the lowest mode at α₀ = 1.10, 1.20 and 1.50 against `strong_m.txt`: worst relative difference 1.2×10⁻⁵ (the
  5 printed digits), though R is now 60, 64 and 87 instead of 60.

### The branch (`phantom_follow.py`, 295 stars)

The family is continued in the central lapse α₀ with ω free (as `strongfield.py` does), from α₀ = 1.10, with the outer
radius R = rs + 30/k at every star (rs where φ = 10⁻³φ_c, k = √(1−ω²)). `strongfield.py` kept R = 60, which leaves
R − rs = 6.7 at α₀ = 1.5 and none beyond. Every star has BVP tolerance 1×10⁻⁸ and a maximum rms residual below 1.0×10⁻⁸ on
2000 to 5400 mesh nodes. The star is a thin-wall bubble: φ ≈ φ_c = 0.0187 inside and a wall a few units wide at r_half
(r_half = 158 at the end).

| α₀ | ω | N | M | max abs 2m/r | rs | R |
|---|---|---|---|---|---|---|
| 1.10 | 0.431253 | 2.0373 | −0.9504 | 0.110 | 22.5 | 60 |
| 1.17 (fold) | 0.422264 | 5.4600 | −2.4039 | 0.200 | 29.5 | 62 |
| 1.30 | 0.432827 | 15.0674 | −6.5015 | 0.381 | 39.9 | 72 |
| 1.50 | 0.465340 | 36.6533 | −16.1991 | 0.690 | 53.3 | 87 |
| 2.00 | 0.564546 | 120.1487 | −59.4357 | 1.614 | 81.6 | 117 |
| 2.50 | 0.670180 | 240.1079 | −133.7659 | 2.751 | 106.7 | 147 |
| 3.00 | 0.777898 | 393.2877 | −244.9464 | 4.099 | 130.6 | 178 |
| 3.50 | 0.886646 | 578.1103 | −399.0392 | 5.659 | 153.6 | 217 |
| 3.90 | 0.974103 | 748.1340 | −557.3624 | 7.060 | 171.8 | 299 |
| 4.00 | 0.996015 | 793.6764 | −602.2265 | 7.432 | 176.3 | 446 |
| 4.015 | 0.999304 | 800.6119 | −609.1458 | 7.488 | 177.0 | 678 |
| 4.0179 (last) | 0.999941 | 801.9588 | −610.4921 | 7.499 | 177.1 | 1919 |

**Update from #233** (2026-12-23; `taylor_radial.md` §11.10, raw `I233-dh610`): the stall at α_c = 3.9935 is lifted by `layout=1` with `tailbc=1`. The crate reproduces the rows 4.0 and 4.015 and, at α_c = 4.01790625, the last row by the bound of §11.6 (the star at the label 4.017906 does not: 5.6 to 12.2 half-units). D has no sign change on any sampled grid at 3.5, 3.9, 4.0 and 4.015: no root below the continuum (numerical evidence).

(`phantom_family.txt` has every tenth star.) ω has the one fold, ω_min = 0.42226 at α₀ = 1.172 (`phantom_checks.py` C4), [**Update from #194:** the polynomial of the crate's arclength path gives ω_min = 0.42225985865266326181 at α_c = 1.1718557760503; the stored 0.42226358 is a fit. The crate reproduces the stored rows to 9×10⁻⁹ in ω and 5×10⁻⁸ in N and M (10 of 105 printed tokens differ in the last digit, by 1.03 to 1.45 half-units); its Newton stepping in α_c stalls at 3.9935489, so rows 4.0, 4.015, 4.017906 and the scans at 3.5 to 4.015 were not reproduced, and the stop at α₀* = 4.0181766 stands as the stored solver's.]
and then rises monotonically to 1, with dω/dα₀ ≈ 0.22 throughout the last stretch. dN/dα₀ rises from 40 (α₀ = 1.1) to
464 and is positive on every step (C2). dM = −ω dN holds on every step to 1.1×10⁻⁵ of |dM| (C3, limit 1×10⁻⁴).

**No horizon.** m < 0 throughout, so a² = 1/(1 + |2m/r|) ≤ 1, and g_rr = 0.12 at the largest field (|2m/r| = 7.5).

### Where the solver stops, and why

`phantom_follow.py` stops at α₀ = 4.017906 (k = 0.0109, R = 1919): the next solve (R = 2933) reports "A singular Jacobian
encountered when solving the collocation system" (scipy status 2, not the node limit). An earlier run of the same
code on a different step sequence stopped at α₀ = 4.018025, k = 0.0082, R = 3851, with the same message, so the point
depends on the steps and not on the star. `phantom_stop.py` (raw `stop.log`) tells the cause apart from the alternatives:

| test | result | verdict |
|---|---|---|
| S1 ω(α₀) over the 8 rows with k < 0.15 is a quadratic (residual 7×10⁻¹⁰), and reaches 1 at α₀* = 4.0181766 | the stop is 2.7×10⁻⁴ below α₀* | PASS |
| S2 the last star on R = 600 instead of R = 1919 | ω, N, M differ by 1×10⁻¹¹, 2×10⁻¹⁰, 3×10⁻¹⁰ | PASS |
| S3 Yukawa tail on a fixed R = 600 goes on to α₀ = 4.0181764 (ω = 0.99999997, k = 2.5×10⁻⁴), N = 802.0840, M = −610.6174 | fails 1.5×10⁻⁷ below α₀*, where ω ≥ 1 has no real k | PASS |
| S4 a tail u(R) = −κ − 1/R with κ = a√(1 − ω²/α²) (no k) agrees with the Yukawa star at α₀ = 4.0 to 3×10⁻¹⁰, and goes on through ω = 1 to ω = 1.0026 | N rising, second differences ≤ 5×10⁻⁴ of the first; N(ω=1) = 802.0841, M(ω=1) = −610.6175 | PASS |

The mutation of S1 (ω shifted by 0.05) and of S4 (the Yukawa condition put back) each fail, and the S1 planted family
recovers its α₀* to 10⁻⁹ (`phantom_stop.py --selftest`).

So the cause is the loss of the Yukawa branch of the far field at ω = 1:
- The tail condition u(R) = −k − 1/R has k = √(1 − ω²), which has a square-root branch point at ω = 1, and the rule
  R = rs + 30/k then sends R to infinity. The collocation Jacobian becomes singular at R of a few thousand (S1, S3).
- It is not stiffness (mesh below 5400 nodes, residuals at tolerance on all 295 stars, S3 reaches k = 2.5×10⁻⁴ on
  R = 600) and not a horizon (m < 0).
- It is not the star: N, M and ω are independent of R to 3×10⁻¹⁰ at k = 0.011 (S2), and the core is smooth through ω = 1
  (S4). A wrong-sign κ in the tail condition gives the same star, because the BVP core does not feel its outer condition.
- The family of bound stars does end at ω = 1: for ω > 1 the field oscillates at infinity, so no static decaying star
  exists there, and N and M have finite limits (802.084, −610.617) at ω = 1. Reasoning, not checked: with m < 0 the
  tail κ² = 1 − ω²/α² stays positive at ω = 1, so the exact ω = 1 star decays like e^{−2√(2|M|r)}, and the end of the
  bound family is the mass threshold, not a loss of normalizability.
- Past ω = 1 only a quasi-bound star can exist (complex ω, outgoing tail). Its design (#112) is the next subsection.

### Past ω = 1: the quasi-bound continuation (design, #112)

**Status: design, written and committed before any run of record.** The only numbers below are the barrier estimate of
`phantom_barrier.py` (`python phantom_barrier.py ../../../negative-mass-raw/I10-rpi5/follow.jsonl`, output in
`phantom_barrier_output.txt`). Everything else is a plan, with its pass rules fixed here.

**Problem.** Φ = φ(r)e^{−iωt}, ω = ω_R + iω_I, ω_R > 0, outgoing at infinity, so ω_I < 0 and N(t) ∝ e^{2ω_I t}. For
ω_R < 1 the outgoing branch is the decaying one and ω_I = 0 (the bound stars of #10). Beyond ω = 1 the star is a pole on
the other sheet of the square root k = √(1 − ω²).

**Why the leak is hard to see.** The exterior is f = 1 − 2M/r = 1 + 2|M|/r with a⁻² = α² = f. The radial equation is
φ″ + pφ′ + Qφ = 0, p = 2/r + f′/f, Q = (1/f)(ω²/f − 1) (the potential is negligible there). For ω > 1 the zone
rs < r < r_t = 2|M|/(ω² − 1) is forbidden (κ² = −Q > 0, a repulsive 1/r barrier) and |ω_I| ∝ e^{−2I}, I = ∫κ dr over it.
As ω → 1⁺, 2I → 2π|M|/√(ω² − 1) (the Gamow integral of the flat 1/r barrier, by hand). The estimate for the last star:

| ω | r_t | 2I | log₁₀ e^{−2I} |
|---|---|---|---|
| 1.001 | 6.1×10⁵ | 78331 | −34019 |
| 1.1 | 5814 | 3365 | −1461 |
| 1.5 | 977 | 422 | −183 |
| 2.0 | 407 | 87.8 | −38.1 |
| 2.3 | 285 | 31.6 | −13.7 |
| 2.6 | 212 | 6.5 | −2.8 |
| 2.8 | 178.5 | 0.06 | −0.02 |

(M and rs of the last star, no prefactor; the solver computes the real quantity.) So |ω_I| is below the underflow of a
double (10⁻³⁰⁸) for ω below a value between 1.3 and 1.5, and a complex solve in double precision cannot resolve it until
ω ≈ 2.3. The design carries ln(−ω_I), not ω_I, and keeps the imaginary parts in separate variables, never as a small
difference.

**Fields and approximations.** ψ = ln φ = ψ_R + iψ_I and u = ψ′ = u_R + iu_I are complex, as is ω; ψ_I is a pure phase and
drops out. m and ν stay real and static, sourced by |φ|² = e^{2ψ_R}, |φ′|² = |φ|²(u_R² + u_I²) and |ω|²|φ|²/α².
(A1) A decaying field has a time-dependent stress, so the static metric is right only to relative O(|ω_I|/ω_R).
(A2) Beyond R_c (below) the metric is the vacuum one with m = M_c = m(R_c); the stress of the radiating zone (∝ e^{−2I}
times a factor linear in r) is dropped. With ω² = ω_R² − ω_I² + 2iω_Rω_I and V′ taken on |φ|²:

    u_R′ = −u_R² + u_I² − p u_R + a²(dV2 − (ω_R² − ω_I²)/α²)
    u_I′ = −2u_R u_I − p u_I − 2ω_Rω_I a²/α²
    ψ_R′ = u_R,  m′, ν′ as in §1 with the sources above.

The u_I equation integrates to the flux identity, exact to first order in ω_I:

    ω_I = −2π R² (α/a) e^{2ψ_R} u_I / N(R)  at R,   N(R) = 4π ω_R ∫₀^R r²(a/α)|φ|² dr.   (F)

N and M of a leaking star are N(R_c) and m(R_c), with R_c inside the barrier. The energy of the radiated field grows
linearly in r outside r_t, so M(∞) is not defined; the leak removes N and, by dM = −ω dN, raises M.

**Outgoing tail.** With Φ = e^{−∫p/2}χ, χ″ = K²χ, K² = −Q̃ = −Q + p²/4 + p′/2 (for p = 2/r this is S4's κ²). The tail at R
is u = −p/2 − K − (K²)′/(4K²) + (second WKB order, derived in the script and checked by its Riccati residual), with K > 0
where K² > 0 (the decaying branch, S4's −κ − 1/R plus corrections) and K = −i√Q̃ where K² < 0 (the outgoing wave,
u_I = +√Q̃ > 0, so the flux (F) is positive and ω_I < 0). The ingoing choice u_I < 0 is the wrong sign. R_c lies in the
barrier; R_far is the first r beyond r_t with ξ = |Q̃′|/Q̃^{3/2} ≤ ξ₀ = 10⁻², where the residual ingoing amplitude
ε ≈ ξ³ changes ω_I by relative O(ε).

**Method.** Three pieces. The first two cover the thick barrier (2I ≥ 40, |ω_I|/ω_R below 10⁻¹⁷), the third the thin one.
1. *Core* (real). `phantom_follow.solve_lapse` with the corrected tail at R_c, continuation in α_c from the last star of
   `follow_ckpt.npz`. R_c is the first r of the previous star with ψ_c − ψ(r) ≥ X_c = 24, so a wrong outer condition
   reaches the star damped by about e^{−30} (S4a agreed to 3×10⁻¹⁰ at R = 280).
2. *Leak.* From R_far inward to R_c, the Riccati system for (u_R, L = ln u_I) with L′ = −2u_R − p (no source beyond R_c),
   then (F): ln(−ω_I) = L(R_c) + 2ψ_R(R_c) + ln(2πR_c²α/a) − ln N(R_c), with ψ_R and N from the core. Inward the
   decaying branch is stable, and L does not underflow.
3. *Coupled* (complex). `solve_bvp` on (ψ_R, u_R, m, ν, u_I) with parameters ω_R, ω_I: the boundary conditions of §2 plus
   u_I(r₀) = −(r₀/3)·2ω_Rω_I a²/α² and u_I(R) = the outgoing value. It resolves ω_I only above about 10⁻¹². Used
   (i) at ω_R < 1, where the outgoing value is 0 and ω_I must come out 0, and (ii) for 2I < 30 if the branch reaches it.
   Between 30 and 40 the star is reported from piece 2 and marked as an estimator.

The continuation parameter is α₀ (real, as in #10). Each star writes a row with the fields of `follow.jsonl` plus ω_R,
ln(−ω_I), R_c, R_far and 2I (WKB, for reference), so `phantom_checks.py` C1 to C3 run on the rows unchanged.

**Controls before any star beyond ω = 1.** One script, `phantom_quasi.py`, one code path; each row has a `--mutate=...`.

| id | test | pass | mutation that must fire |
|---|---|---|---|
| P1 | planted: flat Coulomb well, p = 2/r, Q = E − g/r − U₀·1[r < R₀]; exact complex E from mpmath Coulomb functions; five cases, ln Γ from −10 to −600 | \|Δ ln(−Im E)\| ≤ 1×10⁻⁴ | `ingoing`, `nonorm` (N doubled in (F)) |
| P2 | planted: the same well in the f = 1 + 2\|M\|/r exterior, four cases with ln(−ω_I) from −19.4 to −14.4 (a fifth case at −7.1 is reported only: the leading-order formula has a relative error O(\|ω_I\|/ω_R) there); direct complex shooting and Newton in double precision | \|Δ ln(−ω_I)\| ≤ 1×10⁻⁴ | `ingoing`, `pq` (p without f′/f) |
| P3 | p, Q of piece 2 against `background.odes` at the vacuum state (ψ = −60, m = M, ν = ln f), 5 points | rel 1×10⁻¹² | `pq` |
| K1 | piece 3 on ≥ 5 stored stars at ω < 1, among them the last ten rows of `follow.jsonl` (restarts from `snap/` and `follow_ckpt.npz`), at depth X_c = 24, starting from ω_I ≠ 0 | ω, N, M rel 1×10⁻⁸ against the row; \|ω_I\| < 1×10⁻¹² | `u_i=0.05` (u_I(R) = 0.05 at depth 6, where ω_I = u_I/g is 10⁻³ and not 10⁻²⁸) |
| K1X | the α₀ = 1.3 star of K1, moved here after K1 missed it (discrepancies): core with the WKB tail against the stored tail at tol 10⁻¹⁰; the stored row against the converged value, reported | tails agree to 1×10⁻⁹ | `shallow` (R_c at depth 6) |
| K2 | flux identity: piece 3 on the α₀ = 4.0 star at depth 6 (ω_I about 2×10⁻⁷) with u_I(R) = 0.05 imposed, against (F) from its own ψ_R and N | rel 1×10⁻⁶ in ω_I | `nonorm` |
| K3 | sign, on the star at α₀ = 4.024 (ω = 1.0013): the leak returns u_I > 0 with a finite ln(−ω_I), and piece 3 with u_I(R) = +0.05 gives ω_I < 0 | both signs right | `ingoing` |
| K4 | R-independence on the same star: R_c against 1.5R_c (core and leak), ξ₀ against ξ₀/2 (leak) | ω, N, M rel 1×10⁻⁸; \|Δ ln(−ω_I)\| ≤ 1×10⁻⁴ | `shallow` (R_c at depth 6, where A2 moves M and N by about 10⁻⁵) |
| K5 | the S4 rows of `stop.json` at α₀ = 4.009, 4.018, 4.021, 4.027, 4.03 (the last three beyond ω = 1), core only, restarted from the snap at 4.0 in steps of 0.003 | ω, N, M rel 1×10⁻⁸ | `yukawa` (the Yukawa condition put back) |

At depth 24, ω_I = u_I(R)/g(R) with g ~ 10²⁶, so no error of the tail can move ω_I above 10⁻¹²: the K1 bound alone cannot fail there, and its mutation is run at depth 6. A wrong-sign tail does not change the core (above), so K3 is the check that fires: the sign of the flux and of ω_I.
K2 runs at depth 6 for the same reason (ω_I about 10⁻⁷ there, 10⁻²³ at depth 24). The planted cores P1 and P2 are Riccati
shooters that share the leak and (F) with the star but not its BVP, and their depth is in ∫K dr, where the star's is in
Δψ. The leak integrates ln u_I in chunks of at most 20 at rtol 10⁻¹⁰ (the result is the same to 10⁻⁹ at 10⁻¹³). A
control that fails on a real star stops the work until the cause is known; no tolerance is changed.

**Checks on the continued branch.** B1: `phantom_checks.py` C1 to C3 on the rows (α₀ rises, an N extremum is reported,
first law at 1×10⁻⁴). B2: ln(−ω_I) within 10 of −2I of the star's own barrier (an estimator range, not an error bar; the
P1 offsets are listed beside it; `--mutate=omega` shifts ω by 1% in the leak and must fire). B3: if 2I < 30 is reached,
piece 2 against piece 3, |Δ ln(−ω_I)| ≤ 1×10⁻³ on three stars; if not, the entry is "not tested on a star".

**Pilot.** α₀ from 4.017906 on, at most 60 stars or 30 minutes, stopping on a failed solve, a step below 10⁻⁶, 2I < 30
or α₀ > 12; one process at `nice -n 10`. It reports seconds per star, rss and ln(−ω_I) at ω = 1.0026. The full run is
planned from it, and if that projects past 24 hours the reduced plan is posted first.

**N extremum.** If B1 finds one, M is extremal there too (dM = −ω dN), and the fundamental σ² is taken with
`phantom_modes.py`'s method on the core star with closed-channel tails. The perturbation channels have effective
frequencies ω ± σ, and a channel with |ω ± σ| > 1 is a resonance too. The method applies while each such channel's
barrier has 2I ≥ 40; the Yukawa k of each channel is replaced by the K of the tail above. It must first reproduce #10's σ²
on five stars at ω < 1 to 1×10⁻⁸. If no extremum exists the test is vacuous and the entry says so.

**Status words for the results.** ω_I = 0 for ω < 1: proved (Yukawa tail). ln(−ω_I) for ω > 1: numerical evidence,
conditional on A1 and A2. Im ω → 0 as ω → 1⁺: the exponent follows from the Gamow integral by hand; the solver's values
are numerical evidence.

### Past ω = 1: results (#112)

**Status: runs of record done. Numerical evidence for every value of ω_I and every row beyond ω = 1, conditional on (A1)
and (A2); ω_I = 0 below ω = 1 is proved (Yukawa tail); the Gamow exponent of the flat 1/r barrier is by hand.** The
design above is unchanged except for the items in "Discrepancies and changes to checks". Raw output is in
`negative-mass-raw/I112-rpi5/` (`run/`); the controls and the selftest ran from commit 51188c4, the pilot and the
follow from 7302b12 (the commit between them changed only the K1 target set).

**What N and M are for a leaking star.** N = N(R_c) plus the norm of the barrier tail from R_c to r_t, and M = m(R_c),
with R_c the first r of the previous star with ψ_c − ψ(r) ≥ 24. The tail adds less than 10⁻¹⁵ relative to N on every
row (it is e^{−42} to e^{−44} of N), so N = N(R_c) to rounding. M is defined at R_c only: beyond r_t the energy of the
radiated field grows linearly in r and M(∞) does not exist. N and M are those of the star as the quasi-bound state
describes it before it has leaked; the leak itself is ω_I (flux identity (F)).

**Controls (all pass, run of record `run/controls_record.log`).**

| id | result | bound |
|---|---|---|
| P1 | five planted Coulomb cases, ln(−Im E) from −11.4 to −615: \|Δ\| ≤ 5.1×10⁻⁶ | 1×10⁻⁴ |
| P2 | four planted cases in the f = 1 + 2\|M\|/r exterior: \|Δ\| ≤ 8.0×10⁻⁶ (the fifth case, ln(−ω_I) = −7.1, differs by 8.2×10⁻³ and is not in the pass, as designed) | 1×10⁻⁴ |
| P3 | p, Q of the leak against `background.odes` at five vacuum points: rel p ≤ 4.8×10⁻¹⁴, Q 0 | 1×10⁻¹² |
| K1 | piece 3 on 12 stored stars (α₀ = 2.0, 3.0, 3.95 … 4.017906): core ≤ 6.3×10⁻¹⁰, piece 3 ≤ 7.4×10⁻⁹, \|ω_I\| = 0 | 1×10⁻⁸, 1×10⁻¹² |
| K1X | α₀ = 1.3: WKB and stored tails agree to 7.8×10⁻¹⁴ at tol 10⁻¹⁰; the stored row (tol 10⁻⁸) is itself 8.3×10⁻⁹ off the converged value | 1×10⁻⁹ |
| K2 | flux identity at depth 6, α₀ = 4.0: ω_I = −1.990943×10⁻⁷ from piece 3 and from (F), rel 2.1×10⁻¹² | 1×10⁻⁶ |
| K3 | α₀ = 4.024 (ω = 1.001277): u_I > 0, ln(−ω_I) = −68841.3 from the leak, ω_I < 0 from piece 3 | signs |
| K4 | 1.5 R_c: rel ω 4.5×10⁻¹³, N 1.1×10⁻¹¹, M 1.5×10⁻¹¹, Δ ln(−ω_I) 1.4×10⁻⁵; ξ₀/2: Δ ln(−ω_I) 4.6×10⁻⁸ | 1×10⁻⁸, 1×10⁻⁴ |
| K5 | S4 rows at α₀ = 4.009 … 4.03 (three beyond ω = 1): ≤ 2.0×10⁻¹⁰ | 1×10⁻⁸ |

`python phantom_quasi.py controls --raw DIR` (from `phase2/radial/`) runs them all. `python phantom_quasi.py selftest --raw DIR` runs each of the 11 mutations in the table above in its own process, and all 11 fire (`run/selftest_record.log`).

**The continued branch.** 807 rows, α₀ from 4.018406 to 12 (ω from 1.0000504 to 2.770579); the pilot made the first 60
and the follow the other 747, both from the last bound star of #10 (α₀ = 4.017906, ω = 0.99994). All 807 solved with
2I(r_s) ≥ 1244, so the barrier never thins and piece 3 is never needed beyond ω = 1 (B3 is not reached by a star).
`python phantom_quasi_summary.py ../../../negative-mass-raw/I112-rpi5/run/rows_all.jsonl` prints the numbers below
(`phantom_quasi_summary_output.txt`; mutations `--mutate=bump|flip` exit 1).

| α₀ | ω | N | M | ln(−ω_I) | 2I(r_s) |
|---|---|---|---|---|---|
| 4.01791 (last of #10) | 0.999941 | 801.959 | −610.492 | ω_I = 0 | |
| 4.01841 | 1.000050 | 802.191 | −610.724 | −374681 | 374665 |
| 4.02243 | 1.000932 | 804.056 | −612.591 | −81688 | 81673 |
| 4.38507 | 1.080539 | 980.286 | −796.101 | −5437 | 5422 |
| 5.58507 | 1.345032 | 1674.910 | −1642.203 | −2208 | 2192 |
| 7.18507 | 1.699292 | 2863.703 | −3460.407 | −1605 | 1590 |
| 9.18507 | 2.143603 | 4767.157 | −7134.706 | −1378 | 1363 |
| 12.00000 | 2.770579 | 8226.931 | −15682.861 | −1258.6 | 1244.1 |

- **Im ω as ω → 1⁻ and beyond.** ω_I = 0 for ω < 1 (K1, 12 stars, |ω_I| = 0 within 10⁻¹²; proved, since the Yukawa tail
  is the decaying one). For ω > 1, ω_I < 0 and ln(−ω_I) is strictly increasing along the branch (the star lives
  longer as it gets stronger) from −374681 at ω = 1.00005 to −1258.6 at ω = 2.77. The first value is e^{−374681}, below
  any double; ω_I at ω = 1.00005 is not reached by a solve in doubles, which is why the exponent is carried. Im ω → 0⁻
  as ω → 1⁺ faster than any power of ω − 1 (numerical evidence; |ω_I| ~ e^{−c/√(ω−1)} from the Gamow integral by hand).
- **The exponent against the Gamow integral by hand.** 2I(r_s)·√(ω² − 1)/(2π|M|) is 0.980 at ω = 1.00005, 0.901 at
  1.0013 and 0.0326 at 2.77; 1 − ratio ≈ 2.66 √(ω − 1) over the first ten stars (largest residual 4×10⁻³), so the ratio
  tends to 1 as ω → 1⁺ as the by-hand limit says. Further out the barrier ends at r_t, well short of the flat-1/r value,
  and the by-hand formula over-states 2I by a factor of about 31 at ω = 2.77.
- **N and M.** dN/dα₀ ≥ 463.7 on the continued part (max 1390) and dM/dα₀ ≤ −463.8; dω/dα₀ stays within 0.2192 to
  0.2230. The first law dM = −ω dN holds on the continued rows to 4.5×10⁻⁷ (relative, midpoint ω). |M| exceeds N from
  α₀ = 5.725.
- **Checks on the rows** (`python phantom_quasi.py check ../../../negative-mass-raw/I112-rpi5/run/rows_all.jsonl
  --stored ../../../negative-mass-raw/I10-rpi5/follow.jsonl`, output `run/check_all.log`): C1 to C4 PASS on the 1102 rows
  (295 stored, 807 continued), B2′ PASS (807 rows, largest deviation 7.34 of 10). Each fires under its mutation
  (`bump`: C2 and C3; `eps`: C3; `fold`: C3 and C4; `omega`: B2′ on 3 of 810 rows, largest deviation 50.05).
- **Cost.** Pilot 60 stars, 755 s (the first star 188 s); follow 747 stars, 715 s (0.7 s a star at the end); one process
  at `nice -n 10`, rss at most 177 MB. The controls take about 3 minutes with cached references (P2 alone 113 s with a fresh one), the selftest about 19 minutes. The whole
  continuation to α₀ = 12 is 25 minutes of one core, against the 24-hour budget.

**N extremum and radial stability.** None. N rises on the whole branch (min dN/dα₀ = 40.3 at α₀ = 1.10 over all 1102
rows, and 463.7 on the continued part), so M has none and the criterion σ² = 0 at dM/dω = 0 never applies up to α₀ = 12.
The test with `phantom_modes.py`'s method on the complex star is vacuous and was not built. Whether the fundamental σ²
stays positive beyond ω = 1 is not computed. By the extremum criterion of #10 it would, if that criterion carries over
to a quasi-bound star (a conjecture: it was checked on the bound ones only, and A1 says the star changes on the time
scale 1/|ω_I|, which is e^{374681} to e^{1258} here). The branch was stopped at α₀ = 12 by the design's rule, not by
a feature of the family; ω is still rising there at 0.22 per unit α₀, and 2I (1244) falls by about 28 per unit α₀, more slowly each step.

### Coordinator's review (#112)

Reviewed on the Mac (2026-12-21) after merging `wip/i112-quasi-bound`, from this directory with `../../.venv/bin/python`.

- **Controls of record, rerun.** `phantom_quasi.py controls --raw DIR` with an empty DIR, so the P1 and P2 references are recomputed in
  mpmath: exit 0, P1 to P3 and K1, K1X, K2 to K5 all PASS. The log equals `I112-rpi5/run/controls_record.log` except timings and one
  printed P1 difference (5.01e-07 against 5.00e-07).
- **Mutation.** `controls K3 --mutate=ingoing` exits 1: u_I and ω_I change sign and ln(−ω_I) is nan, as on the Pi.
- **The follow ran before the controls passed.** The brief asked for the controls first. Between 326894f (the pilot) or 7302b12 (the follow)
  and 51188c4, where the controls passed, the script changes only the second secant point of `ext_tortoise_lnEI`, which only `control_P2`
  calls, and the K1 target list. So no row of `follow.jsonl` depends on the change, and the five-star rerun agrees with that.
- **K1 at α₀ = 1.3.** The Mac's K1X agrees with the explanation. #10's solver and this one agree to 7.8e-14 at tol 1e-8, 1e-9 and 1e-10.
  The stored row is 8.1e-9 (N) and 8.3e-9 (M) off the converged value. So the miss is the stored row's tolerance, and the issue's "to 10⁻⁸"
  could not be met at that star by any solver. The replacement check is stricter than the row it replaced.
- **B2′.** The added factor e^{2ψ(r_s)} is |φ(r_s)|², the amplitude at the turning point that a leak rate carries. It is still a change
  made after the rows were seen, and it is marked so above. Neither B2 nor B2′ is a control on the result.
- **The result.** Im ω on the continued branch has no independent code. The planted wells test the machinery, and the Gamow exponent tests
  the leading order. The status (*numerical evidence*, conditional on A1 and A2) stands. All six commit titles follow the conventional form.

### Radial stability along the branch (`phantom_modes.py`, raw `modes.jsonl`)

Same `lowest_modes` as `strongfield.py`, on σ² ∈ [−0.2, (1−ω)²) with 24 points below 0 and 32 above (57 grid points).

| α₀ | ω | (1−ω)² | σ² roots | R / rm |
|---|---|---|---|---|
| 1.10 | 0.431253 | 3.235e-01 | 3.5940e-02, 1.4917e-01 | 60 / 23 |
| 1.20 | 0.422999 | 3.329e-01 | 1.9926e-02, 7.6515e-02, 1.7287e-01 | 64 / 32 |
| 1.50 | 0.465340 | 2.859e-01 | 1.2704e-02, 4.2725e-02, 9.3272e-02 | 87 / 53 |
| 2.00 | 0.564546 | 1.896e-01 | 1.2843e-02, 3.7466e-02, 7.8791e-02 | 117 / 82 |
| 2.50 | 0.670180 | 1.088e-01 | 1.5289e-02, 4.0335e-02, 8.2368e-02 | 147 / 107 |
| 3.00 | 0.777898 | 4.933e-02 | 1.8685e-02, 4.5649e-02 | 178 / 131 |
| 3.50 | 0.886646 | 1.285e-02 | none | 217 / 154 |
| 3.90 | 0.974103 | 6.707e-04 | none | 299 / 172 |
| 4.00 | 0.996015 | 1.588e-05 | none | 446 / 176 |
| 4.015 | 0.999304 | 4.850e-07 | none | 678 / 177 |

No root is negative (C5). The fundamental σ² stays between 1.27×10⁻² and 1.87×10⁻² from α₀ = 1.5 to 3.0 and then meets
the falling continuum threshold between α₀ = 3.0 and 3.5, after which the star has no discrete mode below the
continuum. So the **criterion at an N-extremum is vacuous: N has none, and the fundamental σ² does not cross 0 anywhere
on the branch**, which is what the rule asks (stated for the sampled stars, not between them).

Checks on this scan:
- Planted data: `phantom_modes.py --selftest` and `--compare` (raw `modes.log`); the root at α₀ = 1.10, 1.20 and 1.50
  agrees with the stored one to 1.2×10⁻⁵ (limit 6×10⁻⁵, the print precision), and a 10⁻³ shift fires.
- Root grids: α₀ = 3.0 and 4.0 rerun on 113 grid points (48 below 0, 64 above) against 57: the same roots to 10⁻⁸ and
  no extra root, none below 0 (`phantom_modes.py --grids`, raw `modes_grids.log`; the mutations drop and shift of the
  finer grid's lowest root fail it). As in §6, a pair of roots between grid points would still be missed; the stars
  of α₀ ≥ 3.5 have no sign change of D anywhere on [−0.2, (1−ω)²).
- Independent discretization (`phantom_fd.py`, `fd.json`; dense QZ of the first-order system, which shares only the
  derived equations): no negative real and no complex σ² with |σ²| < 0.3 at n = 250 and 550 for α₀ = 2.0 and 3.0 (F2,
  PASS). The lowest FD root converges to the shooting root from above, as a second-order scheme should (plain differences
  21%, 9.6%, 5.4% at n = 250, 400, 550 for α₀ = 2.0, and 19%, 9.7%, 5.6% for α₀ = 3.0). After Richardson extrapolation
  in n the difference is 6.0×10⁻³ at α₀ = 2.0 (limit 1×10⁻², PASS) and **1.04×10⁻² at α₀ = 3.0 (limit 1×10⁻², FAIL by
  a hair)**. The α₀ = 1.5 star, whose root is known from shooting, extrapolates to 2.2×10⁻³, and the ε = +1 mutation on
  that star fires (extrapolated value 37% off). The order of the three FD values on a thin wall is below 2 (1.44 at α₀
  = 2.0, 1.09 at α₀ = 3.0), so the
  extrapolation is not reliable to 1%: extrapolating with the fitted order gives 2.0% and 4.2% below shooting, so the
  shooting root lies between the two extrapolations at both stars. The FD check supports "no instability" and cannot
  confirm σ₀² better than a few percent at α₀ ≥ 2. **Update from #194:** the crate's σ₀² is 1.28430640508399647929969563322×10⁻² (α₀ = 2.0) and 1.86850874779842754263187486000×10⁻² (α₀ = 3.0); the stored shooting doubles are off by 6.1×10⁻¹⁰ and 3.6×10⁻⁹. The crate's spread over five method choices is 0 to 2×10⁻¹⁴ (an estimator range, not an enclosure); an eigenvalue solver independent of its planes is not yet built.
  **Update from #234 (2026-12-24):** an eigenvalue solver with σ² as an unknown, which shares none of #194's planes, gives
  σ₀² = 1.28430640508399647929969563322×10⁻² (α₀ = 2.0) and 1.86850874779842754263187486021×10⁻² (α₀ = 3.0), within
  3.3×10⁻³⁰ and 1.1×10⁻²⁸ of #194's values (numerical evidence, not an enclosure: it shares the star, J and the regular start
  with the crate). That ends "not yet built" above. See `taylor_radial.md` §12.9.
  **Update from #113 (2026-12-21):** the numbers above are those of the old grid r = r₀ + (R − r₀)(0.6 s² + 0.4 s), which has
  9 to 18 points across the wall at n = 250 to 550, and they stand as they are. On a grid mapped to the wall (point
  density 1 + 10 sech²((r − r_half)/d), r_half where φ₀ = φ_c/2, d = r(0.1 φ_c) − r(0.9 φ_c) = 4.0, 5.0, 6.9 at
  α₀ = 1.5, 2.0, 3.0; analytic, so the box scheme stays second order) the plain FD root is within 5.3×10⁻⁴, 6.0×10⁻⁴ and
  5.7×10⁻⁴ of shooting at n = 800 for α₀ = 1.5, 2.0, 3.0 (F3, required at 2.0 and 3.0, PASS; the old grid at n = 550 is
  5.4×10⁻² and 5.6×10⁻²). The order fitted to n = 400, 550, 800 is 2.002, 1.997, 2.009 (F4, band [1.8, 2.2], PASS). F1,
  unchanged, passes at all three stars (extrapolated with order 2: 9.5×10⁻⁷, 3.5×10⁻⁷, 1.5×10⁻⁶ from shooting).
  Extrapolated with the fitted order the root is −3.1×10⁻⁷, −1.7×10⁻⁶, +4.9×10⁻⁶ from shooting, and −1.7×10⁻⁶ and
  +4.9×10⁻⁶ from #194's values at 2.0 and 3.0; these are spreads over the fit choice, not enclosures. F2 holds at all four
  n. `--mutate=eps` fires F1 and F3 (49% and 59% off at n = 550 for α₀ = 2.0, 3.0). `--mutate=oldgrid` returns #10's
  numbers (orders 1.437 and 1.092, Richardson 6.0×10⁻³ and 1.04×10⁻²) and fires F3 and F4. The selftest passes. So the FD
  spectrum, which shares only the derived equations with shooting, now confirms σ₀² to 5×10⁻⁶ at α₀ ≤ 3 (numerical
  evidence), and the FAIL above is the old grid's. Raw `I113-rpi5` (`fd_wall.jsonl`, `final.log`, `fd_convergence.svg`; from
  `phase2/radial`: `RAW=../../../negative-mass-raw; python phantom_fd.py $RAW/I10-rpi5/snap $RAW/I10-rpi5/modes.jsonl
  /tmp/final.json --alphas 1.5,2.0,3.0 --ns 250,400,550,800 --cache=$RAW/I113-rpi5/fd_wall.jsonl`, which reads the cache). n = 1100 was not reached: the pilot hit its 2 h cap, and one solve at n = 800 takes 1.7 h on one
  thread.
  **Coordinator's review (#113, 2026-12-21, on the Mac).** `phantom_fd.py ... --alphas 2.0 --ns 250,400,550` (wall grid, no cache) exits 0
  with F1 to F4 PASS and order 1.997. Its plain roots equal `fd_wall.jsonl` to 1×10⁻¹⁰ at n = 250 and to 8.6×10⁻⁷ and 2.1×10⁻⁷ at
  n = 400 and 550 (dense QZ, a different LAPACK), far below the errors judged. The same run with `--mutate=oldgrid` printed F3 and F4
  FAIL but exited 0. The mutation switched the grid kind to old, and for that kind the exit counted only F1 and F2. On the Pi it
  exited 1 only because F1 fails at α₀ = 3.0. Fixed in eb94570: under `oldgrid` the exit also counts F3 and F4, and the α₀ = 2.0 run
  now exits 1. The clean wall-grid path is unchanged, so no number above moves. The same commit reads the peak rss in bytes on macOS.
  The result stands: on the wall grid the FD spectrum confirms σ₀² to about 5×10⁻⁶ at α₀ ≤ 3 (*numerical evidence*), and #10's F1
  miss at α₀ = 3.0 was the old grid's. The raw README (5824c532a) precedes the pilot, and all four commit titles follow the
  conventional form.
- Background convergence (`phantom_converge.py`, raw `converge.log`): at α₀ = 1.5, 2.5, 3.5, 4.0, 4.015 the same star
  on R × 1.5 differs by at most 5×10⁻¹⁰ in ω, N and M, and at tolerance 1×10⁻⁹ and 1×10⁻¹⁰ by at most 1.8×10⁻⁸
  (the BVP's own tolerance), against a limit of 1×10⁻⁷ set before the run. The mutation (the ν(R) matching dropped)
  does not converge and fails the check, and the planted star at α₀ = 1.3 passes it.

**Update from #194:** the root lists above stop at three roots. The crate finds a fourth root at α₀ = 1.20 (0.3097), 1.50 (0.1647, 0.2574) and 2.00 (0.1370), all positive; the stored roots agree with the crate's to 2×10⁻⁸ or better (`taylor_radial_output.txt`, F).

### Discrepancies and changes to checks

- **§4 and §5.3 say "max |2m/r| ≈ 0.4 at α₀ = 1.5"; the value is 0.690** (0.381 at α₀ = 1.3, where it is about 0.4). The
  phantom star at α₀ = 1.5 is already as strong as the canonical turning point (0.66), and the field here grows to 7.5.
  Corrected in §4 and §5.3 by the coordinator after review.
- The first run of the first-law check (C3) failed at the first step (2.0×10⁻⁴, limit 1×10⁻⁴). The cause was the
  trapezoid rule in the check (error (ΔN)² ω_NN / 12 where ω(N) bends near N = 2), not the stars, so the integral is now
  a cubic through four rows, with the limit unchanged. The result is 1.1×10⁻⁵.
- The FD criterion F1 was changed after the α₀ = 1.5 selftest from "the plain FD value at n = 550 within 3×10⁻²"
  (3.9×10⁻² there) to the extrapolated one above, before the α₀ = 3.0 result was seen. The plain verdicts stay in
  `fd.json`
  as `F1_plain`. The extrapolated limit of 1×10⁻² was set at that time; α₀ = 3.0 misses it.
- **#113, ladder ends at n = 800.** The pilot at n = 1100 (α₀ = 3.0, wall grid) was ended by its 2 h cap, a stop condition
  written before the run, and the fitted order uses n = 400, 550, 800. F3 and F4 are new checks; F1 and F2 are unchanged and
  no limit moved. The timings in raw were taken with two of the runner's processes sharing the machine.
- The mutation "κ with the wrong sign" in the WKB tail did not fire (the star does not feel its outer condition), and
  was replaced by putting the Yukawa condition back.
- **#112, order of the runs.** The design says the controls come before any star beyond ω = 1. The pilot (60 stars, to
  α₀ = 4.535, ω = 1.1135) ran from 326894f at the same time as the first controls run, and the follow (747 stars) ran from
  7302b12 while the second controls run was showing the K1 miss below. So every row beyond ω = 1 was produced before the
  controls had all passed at 51188c4. The two later commits change the P2 reference's secant and the K1 target list, and
  neither is on the path of `follow` (core, leak, row). The first five stars beyond ω = 1 rerun from 51188c4 (`bash launch_I112_rerun.sh` in RAW, output `run/rerun_final_code/compare.txt`) are identical to the pilot's: no numeric field differs but the timings, the memory and the step count (447 s). The other 802 rows were not rerun.
- **#112, P2 first failed in the run of record** (`run/run2_old_script/controls_record_run1_P2_FAIL.log`, case 1:
  pipeline −19.371407, tortoise −6.219720). The cached reference's D no longer matched the new D (the RTOL change moved D
  by 5.1×10⁻¹² relative), so the reference was recomputed, and the secant of the independent shooter (second point
  1.2×10⁻⁶ from the guess, against a resonance width of 3.9×10⁻⁹) went to another root. The pipeline value was right. The
  second point is now one width from the guess (7302b12), the bound is unchanged, and P2 passes on four cases with a
  fresh reference (`run/p2_fresh/`).
- **#112, K1 first failed at α₀ = 1.3** (`run/run2_old_script/controls_record_run2_K1_1p3_FAIL.log`: core 1.2×10⁻⁸
  against 1×10⁻⁸). The stored row, written at tol 10⁻⁸, is itself 8.3×10⁻⁹ off the converged value; the two tails agree
  to 7.8×10⁻¹⁴ (K1X). The star was moved from K1 to K1X (51188c4), which is a change of the target set after the result
  was seen. The bound is not loosened and K1 still has 12 stars (2.0, 3.0 and the last ten).
- **#112, B2 was amended after the rows were seen.** B2 as designed (ln(−ω_I) within 10 of −2I(r_s)) fails on all 807
  rows by up to 15.35: the design left out the amplitude factor e^{2ψ(r_s)} that (F) carries. B2′ is |ln(−ω_I) + 2I(r_s) −
  2ψ(r_s)| ≤ 10 and passes on all 807 (largest 7.34). B2 as designed is printed as INFO.
- **#112, other changes to the design before the controls of record** (326894f, in the text above): the sign of the
  source in the u_I equation and of u_I(r₀) (d3d4ea6 had +); the P2 range ln(−ω_I) ∈ [−20, −6] became four cases
  from −19.4 to −14.4 plus an INFO case at −7.1 (the leading-order formula has a relative error O(|ω_I|/ω_R) there);
  the mutations of K1, K2 and K4 are run at depth 6 (`u_i=0.05`, `shallow`), because at depth 24 ω_I = u_I(R)/g(R) with
  g ~ 10²⁶ and no error of the tail can reach the bound; K3 and K5 were given their stars and restarts. The core does not feel the sign of the
  tail (its effect on ω is e^{−2·depth}), so K3 tests the sign through the leak and the flux, not through the core.
- **#112, cached references** (`controls_refs.json`): matched on D to 1×10⁻¹² relative, so a change of D at that level
  recomputes them silently. The P2 failure above was one such case.

## Files
| file | role |
|---|---|
| `derive_radial.py` → `derive_radial_output.txt`, `radial_eqs.txt`, `radial_rhs_generated.py` | sympy derivation + verification + codegen (~45 s) |
| `background.py` | BVP stars; continuation in ω, N, α(0) |
| `radial_modes.py` | compound-matrix shooting eigen-solver |
| `fd_check.py`, `complex_check.py` | independent FD discretization, complex spectrum |
| `scan_canonical.py` (both ε) → `scan_eps±1.json`, `fine_*.txt` | high-ω scans |
| `crossing.py` → `crossing_eps±1.json`, `crossing_*.txt` | σ² = 0 vs dM/dω = 0 vs dN/dω = 0 |
| `convergence.py` → `convergence_output.txt` | tolerance/radius convergence |
| `deep_negative.py` → `deep_negative_output.txt` | no real growth rate up to \|σ\| = 2 at the campaign stars |
| `fold_scan.py` → `fold_p.txt` | N-continuation of the families (folds) |
| `lowscan.py` → `low_p.txt`, `low_m.txt` | low-ω spectra: `python lowscan.py 1 0.3,1,3,6,9.2,15,25,35,40,42,42.6 160 160` and `python lowscan.py -1 0.3,1,12 160 160` |
| `strongfield.py` → `strong_*.txt` | strong-field spectra; `strong_p_turn.txt` is `python strongfield.py 1 0.280,0.279,0.278,0.277,0.276,0.275,0.274,0.273,0.272,0.271,0.270,0.269,0.268,0.267,0.266,0.265,0.264,0.263,0.262` |
| `cmp_lowscan.py` | compares the roots of two `lowscan.py` outputs (`--selftest`) |
| `strong_refine.py` → `strong_refine_output.txt` | σ₀² = 0 against the maxima of N and M: `python strong_refine.py ../../../negative-mass-raw/I9-win2/strongfield_eps+1.json --selftest` |
| `fold_rerun_check.py` | a `fold_scan.py` rerun against the stored rows: `python fold_rerun_check.py p fold_p.txt <rerun.log>`, `python fold_rerun_check.py m <rerun.log> strong_m.txt low_m.txt`, `--selftest` |
| `phantom_follow.py` | phantom family in α₀ beyond 1.5 with a moving R: `python phantom_follow.py --alpha-start 1.1 --alpha-stop 20 --out follow.jsonl --snap-dir snap --targets 1.10,1.15,...` |
| `phantom_checks.py` | C1 to C5 on `follow.jsonl` and `modes.jsonl`, `--table`, `--selftest`, `--mutate=bump\|eps\|fold\|sigma` |
| `phantom_modes.py` | σ² of the snapshot stars, `--compare` with `strong_m.txt`, `--grids`, `--selftest` |
| `phantom_converge.py`, `phantom_fd.py`, `phantom_stop.py` | R and tolerance convergence, independent FD spectrum (`--grid=wall\|old`, `--cache`; `--mutate=eps\|oldgrid`), the reason for the stop; each has `--selftest` and `--mutate=...` |
| `phantom_graph.py` → `phantom_family.txt`, `phantom_family.svg` | the table and figure of §7 |
| `phantom_barrier.py` → `phantom_barrier_output.txt` | tunnelling exponent 2I of the barrier outside the last bound star (#112 design) |
| `phantom_quasi.py` | the quasi-bound continuation of #112: `controls` (P1 to P3, K1, K1X, K2 to K5), `selftest` (every `--mutate`), `follow`, `check` |
| `phantom_quasi_summary.py` → `phantom_quasi_summary_output.txt` | the numbers of the continued branch quoted in §7 (`--mutate=bump\|flip`) |
