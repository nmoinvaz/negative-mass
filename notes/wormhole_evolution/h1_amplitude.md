# Derive H1: what fixes the expanding throat's late amplitude A (#280)

Driver: [h1_amplitude.py](h1_amplitude.py), output of record: [h1_amplitude_output.txt](h1_amplitude_output.txt). Raw output: negative-mass-raw
`I280-negative-mass-sprite2` (README, `dev/`, `logs/`). The evolutions are #230's stored runs (negative-mass-raw `I230-dh610`, `I213-dh610`), read
with `throat_scaling.py`, `expansion.py` and `dn.py` imported unchanged. Status words as in AGENTS.md. No sentence here says a result is new.

## 0. Design (written before any run of the new script; the copy saved at that time is `DESIGN_v1.md` in the raw folder, with `DESIGN.saved_at`)

### 0.1 What is to be shown

#230's closed form (checked symbolically there): in the late state of the mirror-symmetric expanding throat, in null coordinates u = P(x⁺),
v = P(x⁻) with rⁿ = u + v, φ = A arcsin((u − v)/(u + v)), giving k = 2/(nA² − n − 1) and c = n²A²/2. **H1** says A = (2/π) φ_end, where φ_end is
the end value of the data's field along the initial null ray (the static Ellis wormhole's φ_∞ = (π/2)√(n/(n−1)) for #230's family, and
φ_∞ + b with a step b added, the jump test). To be shown: (i) what makes the late-state edge value equal φ_end, (ii) why the amplitude is
(2/π) times the edge value, (iii) φ_∞ in closed form, (iv) the chain checked on #230's stored columns and runs. H1 is not reworded if a step fails.

### 0.2 Route and the status each step is aimed at (the result section assigns the final word, and says which step it hangs on)

| step | claim | aimed status | how |
|---|---|---|---|
| L1 | (E3) is the conservation law ∂₊(rⁿφ₋) + ∂₋(rⁿφ₊) = 0; with rⁿ = u + v it is φ_uv + (φ_u + φ_v)/(2(u + v)) = 0 (the wedge wave equation φ_XX = φ_TT + φ_T/T, T = (u+v)/2, X = (u−v)/2) | proved + checked symbolically | by hand; sympy S1, S2 |
| L2 | the solution of degree 0, odd in X, regular in the wedge T > \|X\|, is A arcsin(X/T); the flux potential F with dF = rⁿ(φ₊dx⁺ − φ₋dx⁻) is 2A√(uv) | checked symbolically | sympy S2 |
| L3 | the circle average ⟨F(X + T cos α)⟩ solves the wedge equation for every smooth F; for F = φ_e sign(s) it is (2φ_e/π) arcsin(X/T) in the wedge and ±φ_e outside it. So a field that is ±φ_e outside the wedge makes the wedge profile (2φ_e/π) arcsin, with no free constant: the 2/π | proved (measure of an arc) + checked symbolically | sympy and mpmath, S3 |
| L4 | φ_∞ of the static wormhole: Q² = n(n−1) from the constraint and φ_∞ = Q ∫ dl/rⁿ = (π/2)√(n/(n−1)); then A, k, c as exact rationals for D = 4 to 10 and with b | proved (substitution w = r^{-(n−1)}) + checked symbolically | sympy S4 |
| L5 | exterior estimate: on a strip x⁻ ≤ M, with (AF) r ≥ c x⁺ and \|r₊\|, \|r₋\| ≤ C, the system ∂₊(rⁿᐟ²φ₋) = −(n/2)(r₋/r) rⁿᐟ²φ₊, ∂₋(rⁿᐟ²φ₊) = −(n/2)(r₊/r) rⁿᐟ²φ₋ and Gronwall give \|rⁿᐟ²φ₋\| ≤ C_M, hence \|φ(x⁺,x⁻) − φ_end\| ≤ C_M' rⁿᐟ² (decay as u^{-1/2}) for every x⁻ ≤ M | *conditional* on (AF), itself not shown | by hand; E2 reads the rate on the columns |
| L6 | matching: ψ = φ − (2φ_end/π) arcsin ξ obeys Lψ = σ with σ the sphere-term and coefficient defect, \|σ\| ≤ C(\|φ_u\| + \|φ_v\|) S^{-1-θ}; Riemann's method with the kernel R = P_{-1/2}(z), 0 < R ≤ 1, R → 0, and edge data δ → 0 of finite variation (from L5) gives ψ → 0 at fixed ξ | conditional on (SP) θ > 0, (GR) the gradient bound, and the textbook kernel facts, unless PL1 and S5 say otherwise | by hand; PL1 (planted), SS1, S5 |
| L7 | H1: A = (2/π) φ_end from L3 (edge value) with L5 (edge value = φ_end) and L6 (the edge value is the wedge's) | follows from L3, L5, L6: *conditional* on (AF), (SP), (GR) | |

Hypotheses named in L5 and L6: **(AF)** the strip x⁻ ≤ M stays asymptotically flat as x⁺ → ∞ (r ≥ c x⁺, bounded r₊, r₋);
**(SP)** with w = rⁿ = u + v + Δ (u, v from the run's diagonal, so Δ = 0 there), |Δ| ≤ C S^{1−θ} and |Δ_u|, |Δ_v| ≤ C S^{−θ} for some θ > 0, in u, v ≥ M;
**(GR)** |φ_u| ≤ C √v/(√u S), |φ_v| ≤ C √u/(√v S) in u, v ≥ M (the closed form has C = A).
The sphere-term estimate of #230 step 5 (e^{−f}/(2r₊r₋) → 0 when nA² > n + 1) is the evidence for (SP), not a proof of it for the nonlinear solution.
If these cannot be removed, the result is *conditional* on them and the report names them. A derivation that does not close is reported with what was shown.

### 0.3 Planted cases (written before the code is run)

- **PL0** the solver of the wedge equation (finite differences on the Goursat problem, mine, no code from dn.py): edge data from the exact arcsin
  solution with A = 1.3·2/π, corner M = 10, h = 0.5, T up to 4000. Pass: max over ξ ∈ [−0.9, 0.9] of |φ − A arcsin ξ| ≤ 5e-3 at T = 250, 1000, 4000.
- **PL1** the attractor: edge data g(u) = (2φ_e/π) arcsin((u−M)/(u+M)) + δ(u), δ(u) = B(u−M)/(u−M+L)^{3/2} (B = 3, L = 25: δ ∝ u^{-1/2}, the rate L5 gives),
  mirror edge −g, φ_e = 1.3 (A_known = 2φ_e/π). Second variant: δ(u) = 0.2 sin(0.2(u−M)) e^{−(u−M)/200} (a layer-sized, non-monotone edge defect). Pass:
  sup over ξ ∈ [−0.8, 0.8] of |φ − A_known arcsin ξ| decreases over T = 250, 1000, 4000, is ≤ 0.35 of its T = 250 value at T = 4000, and is ≤ 0.05 at T = 4000.
  The control: edge data tending to 1.05 φ_e (the edge limit shifted by 5 %) must fail the same test.
- **PL2** the end-value reader (fit of φ(s) = φ_end − c₁ s^{−(n−1)} − c₂ s^{−3(n−1)} on the last half of the ray nodes): planted rays from `dn.ellis_dense` (n = 2, 3, 4)
  with a step b (0, 0.2, −0.03), read at X = 60 and 200. Pass: |φ_end,read − (φ_∞ + b)| ≤ 1e-6 (relative to nothing: absolute).
- **PL3** the A-fit reader on planted columns: the exact closed form with A_known on a synthetic diagonal (as #230's PS), n = 3. Pass: A_fit within 1e-6 (relative) of A_known; with A scaled by 1.02 the
  test against A_known must fail (relative difference > 3e-3).

### 0.4 Checks, bars and what they read (each can fail; the bars of #230 are copied, not changed)

`derive` (sympy/mpmath, exit 1 if one fails): **S1** (E3) ⇔ conservation law ⇔ the wedge equation with rⁿ = u + v, n = 2 to 6; **S2** A arcsin ξ solves it for A free, F = 2A√(uv);
**S3** ⟨sign(X + T cos α)⟩ = (2/π) arcsin ξ to 1e-15 on 41 values of ξ and the circle average of s^m solves the wedge equation, m = 0 to 8; **S4** Q² = n(n−1), φ_∞ = (π/2)√(n/(n−1))
(symbolic integral for n = 2 to 10), k = 2(n−1) and c = n³/(2(n−1)) exact for D = 4 to 10, and k(b), c(b) of the jump test as functions of A = (2/π)(φ_∞ + b); **S5** the kernel P_{-1/2}(z), z = [2uv + 2ūv̄ + (u−v)(ū−v̄)]/((u+v)(ū+v̄)), solves the adjoint equation in (u, v) to 1e-12 (mpmath), is 1 at P = Q,
and is in (0, 1] and decreasing along u = v on 200 points (report only: textbook ingredient).

`plant`: PL0, PL1, PL2, PL3 above (exit 1 if one fails).

`analyze --i213=DIR --i230=DIR` (the stored runs, as `throat_scaling.py analyze`; exit 1 if a gated check fails). A_form(n, b) = (2/π)(φ_∞(n) + b) is the derivation's output;
A_read is (2/π) times PL2's reader applied to the run's own initial ray (rebuilt with `dn.ellis_rays`, the same call as the run).

| id | what | bar |
|---|---|---|
| R0 | the table lines of `throat_scaling.py` from my reading of the 25 runs equal those in `throat_scaling_output.txt` | string equality |
| E1 | A_read against A_form on every run | 1e-5 (relative) |
| E2 | edge approach (L5): at x⁻ = 5 and 10 on the columns x⁺ = X/4, X/2, X, \|φ_end − φ\| at X over its value at X/4 | ≤ 0.8 (theory 0.5), every run with X ≥ 60 |
| SP1 | rⁿ = P⁺ + P⁻ on the columns, x⁻ ≥ 20 (#230's SP1) | 1e-3 (relative) |
| SP2D | φ = A_form arcsin((P⁺ − P⁻)/(P⁺ + P⁻)) on the same columns (#230's SP2 with A from the derivation) | 1e-2 (absolute, #230's declared bar) |
| SPA | A fitted to the columns (least squares of φ on arcsin ξ, one fit per column) against A_form | 3e-3 (relative) |
| SS1 | (SP): max \|rⁿ/(P⁺ + P⁻) − 1\| at the column X over its value at X/4, runs with X ≥ 60 | ≤ 0.9 |
| JTK | jump test, 11 runs (D = 4, 5, 6): k_inf (#230's estimator, `summarize`) against 2/(nA_form² − n − 1) | 1e-3 (relative, #230's bar) |
| JTC | c at r = 50a (or 0.8 r_end) against n²A_form²/2 | 1e-3 (relative, #230's bar; one member missed it there at 1.06e-3 and is expected to again) |
| JTCX | c extrapolated (#230's `limit_fit`, post hoc there) against n²A_form²/2 | 1e-3 (relative) |
| FC | the Ellis-family runs (D = 4: 4 members and X = 800; D = 5: 2; D = 6: 3 and the h = 0.006 run): c at r = 50a against n²A_form²/2 | 1e-3 (relative, #230's bar) |
| FKT | the same runs: k from the throat-relation series extrapolated (`limit_fit` of `k_from_relation`) against 2/(nA_form² − n − 1) | 1e-3 (relative) |

K5F, K6X and WS of #230 compare estimators, not H1, and are not re-gated; their verdicts appear only inside R0.

### 0.5 Mutations (each computed in a development run before it is declared; the table of what each fires is added as addendum 1 below, before the runs of record)

`--mutate=` on every command: `no_2pi` (A = φ_end, the factor 2/π dropped), `n_minus_1` (φ_∞ = (π/2)√((n−1)/n)), `b_off` (the step b left out of A_form), `no_tail` (the reader omits the fit's tail term),
`epd_coef` (the coefficient 1/(2S) replaced by 1/S in S1 and in the solver), `edge_shift` (PL1's edge limit 1.05 φ_e), `phi_end_shift` (E2's reference φ_end·1.05), `p_half` (P = rⁿ/2.2 in the spatial reader),
`wedge_sign` (S3 claims (1/π) arcsin), `ts_fit_unit` (#230's own `fit_unit`, through `throat_scaling.MUT`, to show R0 fires).
Expected targets, from reading the code (to be replaced by the computed ones): `no_2pi` S3, S4, PL1, PL3, SP2D, SPA, JTK, JTC, JTCX, FC, FKT; `n_minus_1` S4, E1, SP2D, SPA, JT*, FC, FKT; `b_off` E1, SP2D, SPA, JT*;
`no_tail` PL2, E1; `epd_coef` S1, S2, S5, PL0, PL1; `edge_shift` PL1; `phi_end_shift` E2; `p_half` SP1, SS1, SP2D?; `wedge_sign` S3; `ts_fit_unit` R0.

### 0.6 Runs, resources, stop rules

At most 4 processes, `nice -n 10`, OMP_NUM_THREADS=1, PYTHONDONTWRITEBYTECODE=1, one run under about 20 minutes, results written line by line. No evolution is run: the stored columns and runs of #230 are read. The wedge solver (PL0, PL1) is N = 16000 cells per side at h = 0.5 in
anti-diagonal sweeps. A control that fires on real data stops the work until the cause is known; no bar is changed after a run of record has been seen. Discrepancies go in the report.

### 0.7 Addendum 1 (written after the development runs and before the run of record; the development logs are in the raw folder `dev/`)

What happened between the design above and this addendum, none of it changing a bar:

1. **A planted control fired and the reader's model was changed.** PL2 failed at its first run (worst 1.4e-5 at n = 3, X = 60, bar 1e-6). Cause: the exterior of the static wormhole is a power series in 1/s starting at
   s^{-(n-1)} with an offset between l and r for n ≥ 3, not the two terms s^{-(n-1)}, s^{-3(n-1)} of the design. The reader now fits φ_end − Σ_{j=0}^{5} c_j s^{-(n-1+j)} on the upper half of the nodes. The bar is unchanged and
   PL2 passes (worst 1.2e-10). The reader was changed on the planted data only.
2. **The stored runs were read once before the mutation effects were declared** (`dev/dev_02_analyze.log`, `dev/dev_05_analyze.log`). Every bar of 0.4 stood as written. Two checks did not pass there and still do not: SS1 and JTC (below).
3. **The first two mutation sweeps were flawed or incomplete** and are kept: `mut_round1_cache_flaw` (the development cache held A_form and the column fits computed without the mutation, so the mutations did not reach the real-data checks;
   the cache now keeps only the stored-run summaries and the rays) and `mut_round2_before_S6_S7_AF1diag` (before the checks below were added).
4. **Checks added after the first reading of the stored runs** (bars set now, before the record): **S6** Riemann's representation of χ = S^{1/2}φ from its edge data, on the exact arcsin solution (corner M = 10, three points), to 1e-15;
   **S7** the wedge operator minus the exact (E3) when rⁿ = u + v + Δ is [φ_u(Δ − SΔ_v) + φ_v(Δ − SΔ_u)]/(2S(S + Δ)) (sympy); **AF1** for (AF): min(r(x⁺, x⁻ = 5), r_diag(x⁺))/x⁺ stays above 0.2 on every stored column and the last column's value is at least 0.8 of
   the first's. S5 is stated for χ = S^{1/2}φ (χ_uv + χ/(4S²) = 0), whose kernel P_{-1/2}(z) equals 1 on the characteristics; the kernel of φ is (S_Q/S_P)^{1/2}P_{-1/2}(z). PL1's claimed amplitude is the derivation's `A_of_end(φ_e)`, so `no_2pi` reaches it.
5. **S4's symbolic integral** (sympy with the integral over r of 1/(rⁿ√(1 − r^{−2(n−1)})) for n = 2..10) did not finish. It is replaced by the substitution w = r^{−(n−1)} (checked symbolically for n = 2..10, ∫₀¹dw/√(1−w²) = π/2) and a numerical quadrature of the original integral (1e-6).
6. E2 and SS1 compare the smallest stored column (x⁺ ≥ 30) with x⁺ = X; at X = 60 the pair is a factor 2 apart, so E2's bar for factor-2 pairs is 0.9. The jump runs at D = 5 (X = 60) have one stored column and are skipped by E2, SS1 and AF1's ratio.

**Computed effect of each mutation** (`dev/mut/dev_<name>.log`, final script; the checks that fail beyond the two that fail without a mutation, SS1 and JTC):

| mutation | checks that newly fail |
|---|---|
| none | – (SS1 and JTC fail: JTC worst 1.06e-3, SS1 on 2 runs) |
| `no_2pi` | S4, PL1, PL3, SP2D, SPA, JTK, JTCX, FC, FKT (JTC worst 1.06e-3 → 0.595) |
| `n_minus_1` | S4, E1, SP2D, SPA, JTK, JTCX, FC, FKT |
| `b_off` | E1, SP2D, SPA, JTK, JTCX (JTC worst → 1.10) |
| `no_tail` | PL2, E1 |
| `epd_coef` | S1, S2, S5, S7, PL0, PL1 |
| `edge_shift` | PL1 |
| `phi_end_shift` | E2 |
| `p_half` | SP1 (SS1: failing runs 2 → all runs with two columns, ratio 0.999 to 1.0) |
| `wedge_sign` | S3 |
| `kernel_nu` | S6 |
| `af_break` | AF1 |
| `ts_fit_unit` | R0 |

Every check but SS1 and JTC is fired by at least one mutation. For SS1 and JTC the mutation changes the number and the number of runs it fails, but the check already fails; they are reported as measurements.

## 1. Answer

**H1 is not proved.** What is derived is a chain of steps with four named hypotheses, and the chain is *conditional* on them. Two kinds of fact are separated:

- **Proved or checked symbolically (no hypothesis):** where the 2/π comes from (L3), the value φ_∞ = (π/2)√(n/(n−1)) and the exact table k = 2(n−1), c = n³/(2(n−1)) for D = 4 to 10 (L4), the equivalence of (E3) with a conservation law and the wedge equation (L1, L2), the source term of the matching estimate (S7), and Riemann's representation on the exact solution (S6).
- **Conditional:** that the edge value of the late state is the end value φ_end of the data's field, and that the interior profile is (2φ_end/π) arcsin ξ. This is *conditional* on (AF), (SP), (GR) (L5, L6), which are *numerical evidence* on the stored columns and not derived (SS1 does not hold on two runs, below). That k and c follow from A needs one more hypothesis, (DC).

| hypothesis | statement | evidence in this note | status |
|---|---|---|---|
| (AF) | on the strip x⁻ ≤ M the solution stays asymptotically flat as x⁺ → ∞: r ≥ c x⁺, \|r₊\|, \|r₋\| ≤ C; on the diagonal c x ≤ r_diag(x) and r_diag′ ≥ c | AF1 | *numerical evidence*; no proof |
| (SP) | with rⁿ = u + v + Δ (u = P(x⁺), v = P(x⁻), P = r_diagⁿ/2): \|Δ\| ≤ C S^{1−θ}, \|Δ_u\|, \|Δ_v\| ≤ C S^{−θ}, θ > 0, for u, v ≥ M | SP1 (4.5e-4), SS1 (**not met**) | *numerical evidence* for the size, not for the decay |
| (GR) | \|φ_u\| + \|φ_v\| ≤ C_G (uv)^{−1/2} for u, v ≥ M | none directly; SP2D and SPA constrain φ, not its derivatives | *conjecture* |
| (DC) | S φ_u → A on the diagonal (the flux potential grows as A rⁿ) | JTK, JTC, JTCX, FC, FKT test the consequences k, c | *numerical evidence* for the consequence |

With the hypotheses, A = (2/π) φ_end, and with φ_end = φ_∞ + b the amplitude of #230's closed form is A = (2/π)(φ_∞ + b), which is H1 and its shifted form. So **k = 2(n−1) is *conditional* on (AF), (SP), (GR), (DC), not *proved***.
The hypotheses are the content of items 1 to 3 of #230's list in a form that can be tested: item 1 (decay estimate in the exterior) is L5 given (AF); item 2 (the layer) is crossed by L5 and L6 without solving the layer (below); item 3 (attractor) is L6 given (SP), (GR).

The numbers (all from `h1_amplitude_output.txt`, `python3 h1_amplitude.py all --i213=... --i230=...`, exit 1):


| check | what | verdict | number (bar) |
|---|---|---|---|
| S1, S2 | (E3) ⇔ conservation law ⇔ wedge equation (n = 2..6); A arcsin ξ and F = 2A√(uv) | pass | residuals 0 |
| S3 | ⟨sign(X + T cos α)⟩ = (2/π) arcsin ξ; circle average of s^m solves the wedge equation, m = 0..8 | pass | 2.0e-31 (1e-15) |
| S4 | Q² = n(n−1), φ_∞ = (π/2)√(n/(n−1)) (n = 2..10), k = 2(n−1), c = n³/(2(n−1)) exact, D = 4..10 | pass | exact; quadrature of the integral to 1e-6 |
| S5 | kernel P_{−1/2}(z) solves χ_uv + χ/(4S²) = 0, is 1 on the characteristics through P | pass | 0.0 (1e-12) |
| S6 | Riemann's representation reproduces the exact arcsin solution from its edge data | pass | 5.2e-26 (1e-15) |
| S7 | wedge operator minus exact (E3) = the source of L6 | pass | residual 0 |
| PL0 | wedge solver on exact arcsin data (h = 0.5, M = 10) | pass | 8.3e-7 (5e-3) |
| PL1 | wedge data with edge limit φ_e = 1.3 relax to (2φ_e/π) arcsin ξ | pass | u^{−1/2} defect: 4.1e-2, 5.3e-3, 5.1e-4 at T = 250, 1000, 4000; oscillating defect: 6.1e-2, 2.5e-2, 1.2e-3 |
| PL2 | end-value reader on planted rays (n = 2, 3, 4; b = 0, 0.2, −0.03) | pass | 1.2e-10 (1e-6), after the model change of 0.7 |
| PL3 | column reader on the exact closed form; +2 % amplitude flagged | pass | −1.1e-8 (1e-6); 2.0e-2 (> 3e-3) |
| R0 | my reading reproduces the 52 table lines of `throat_scaling_output.txt` | pass | 0 not found |
| E1 | A from each run's own initial ray against (2/π)(φ_∞ + b), 22 runs | pass | 5.2e-11 (1e-5) |
| E2 | \|φ_end − φ\| at x⁻ = 5, 10 falls from the smallest column to x⁺ = X | pass | worst ratio/bar 0.549 (38 pairs) |
| SP1 | rⁿ = P⁺ + P⁻, columns, x⁻ ≥ 20 | pass | 4.48e-4 (1e-3) |
| SP2D | φ = A_form arcsin ξ, same columns (#230's SP2, A from the derivation) | pass | 1.30e-3 (1e-2, #230's bar) |
| SPA | A fitted to each column against A_form | pass | 6.84e-4 (3e-3) |
| **SS1** | (SP): the sphere-term deviation at x⁺ = X over its value at the smallest column ≤ 0.9 | **not met** | worst ratio 1.400 (D = 6, b = −0.03); 1.191 (D = 6, b = +0.1); 17 of the 19 runs with two or more columns pass; the 3 D = 5 jump runs have one column |
| AF1 | (AF): min(r(x⁺, 5), r_diag)/x⁺ above 0.2, last/first at least 0.8 | pass | min 0.637; last/first ≥ 1.011 |
| JTK | jump test, 11 runs: k_inf against 2/(nA² − n − 1), A = (2/π)(φ_∞ + b) | pass | 2.16e-4 (1e-3) |
| **JTC** | jump test: c at r = 50a against n²A²/2 | **not met** | 1.06e-3 (1e-3), D = 4, b = +0.4 (next 6.4e-4) |
| JTCX | jump test: c extrapolated | pass | 2.38e-5 (1e-3) |
| FC | Ellis-family runs (11): c at r = 50a against n²A²/2 | pass | 3.70e-4 (1e-3) |
| FKT | Ellis-family runs: extrapolated throat-relation exponent | pass | 1.05e-5 (1e-3) |

22 of 24 pass. The jump test by dimension (k_inf, c at r = 50a, c extrapolated; worst relative deviation from A = (2/π)(φ_∞ + b)):

| D | members (b) | k | c at r = 50a | c extrapolated |
|---|---|---|---|---|
| 4 | +0.05, +0.1, +0.2, +0.4, −0.05 | 1.0e-5 | 1.06e-3 | 3.4e-6 |
| 5 | +0.2, +0.5, −0.03 | 2.2e-4 | 6.4e-4 | 2.4e-5 |
| 6 | +0.1, +0.3, −0.03 | 6.4e-6 | 3.6e-4 | 4.9e-6 |

k from 0.64 to 12.6 across the 11 members. The spatial test reads A_form with the derivation's φ_∞ and b, not a fitted value: A_read, taken from each run's own initial ray, equals it to 5.2e-11 (E1), so the spatial and jump checks use the same A.

**The mutations of record** (`logs/mut/rec_*.log`, the final script, the stored runs read without the cache; each exits 1): the sets of failing checks equal the development sets of 0.7, `none` aside.

| mutation | newly failing |
|---|---|
| `no_2pi` | S4, PL1, PL3, SP2D, SPA, JTK, JTCX, FC, FKT |
| `n_minus_1` | S4, E1, SP2D, SPA, JTK, JTCX, FC, FKT |
| `b_off` | E1, SP2D, SPA, JTK, JTCX |
| `no_tail` | PL2, E1 |
| `epd_coef` | S1, S2, S5, S7, PL0, PL1 |
| `edge_shift` | PL1 |
| `phi_end_shift` | E2 |
| `p_half` | SP1 |
| `wedge_sign` | S3 |
| `kernel_nu` | S6 |
| `af_break` | AF1 |
| `ts_fit_unit` | R0 |

## 2. The derivation

Notation: w = rⁿ; u = P(x⁺), v = P(x⁻) with P(x) = r_diag(x)ⁿ/2, so that w = u + v + Δ with Δ = 0 on the diagonal; S = u + v, T = S/2, X = (u − v)/2, ξ = X/T. (E3) is
φ₊₋ = −n(r₊φ₋ + r₋φ₊)/(2r); n r_±/r = w_±/w, so it is φ₊₋ + (w₊φ₋ + w₋φ₊)/(2w) = 0, and this form is unchanged by x^± → u(x⁺), v(x⁻).

**L1 (*proved*, *checked symbolically* S1).** Multiply (E3) by 2w: ∂₊(wφ₋) + ∂₋(wφ₊) = 0. So ω = w(φ₊dx⁺ − φ₋dx⁻) is closed, with a potential F (F₊ = wφ₊, F₋ = −wφ₋). With w = u + v: φ_uv + (φ_u + φ_v)/(2S) = 0, which in T, X is φ_XX = φ_TT + φ_T/T, the wave equation for axisymmetric waves in the plane (radius T, time X). The wedge u, v > 0 is T > |X|: points spacelike to the vertex.

**L2 (*checked symbolically* S2).** φ = A arcsin ξ solves it for every A; F = 2A√(uv) = 2A T cos(arcsin ξ).

**L3: the 2/π (*proved*, *checked symbolically* S3).** For smooth F, φ = ⟨F(X + T cos α)⟩ (the average over α ∈ [0, 2π]) solves φ_XX = φ_TT + φ_T/T. (This is Poisson's mean-value solution of the Euler–Poisson–Darboux equation, the classical form of the axisymmetric wave equation; the proof is repeated here for the step.) Proof: φ_XX = ⟨F″⟩, φ_TT = ⟨cos²α F″⟩, φ_T = ⟨cos α F′⟩, and
⟨sin²α F″⟩ = −(1/T)⟨sin α ∂_α[F′(X + T cos α)]⟩ = (1/T)⟨cos α F′⟩ by parts on the circle. For F(s) = φ_e sign(s) (a limit of smooth steps, bounded convergence): sign(X + T cos α) = +1 on |α| < α₀ with cos α₀ = −ξ, so
⟨sign⟩ = (2α₀ − (2π − 2α₀))/(2π) = (2/π) arcsin ξ for |ξ| < 1, and φ = φ_e sign X for |X| > T. So a step of height φ_e in the field, spread over the plane by the axisymmetric wave equation, is the wedge profile (2φ_e/π) arcsin ξ, equal to ±φ_e on the cones T = |X| and outside them. A is not a free constant of the wedge once the field outside is known: **A = (2/π)φ_e**. This is the whole content of the 2/π.

**L4: φ_∞ (*proved*, *checked symbolically* S4).** Static, a = 1: r″ + (S_φ/n) r = 0 with S_φ = −φ′² (ghost), φ′ = Q/rⁿ, and the first integral r′² = 1 − r^{−2(n−1)} give r″ = (n−1)r^{1−2n} = Q² r^{1−2n}/n, so Q² = n(n−1). Then φ_∞ = Q ∫₀^∞ dl/rⁿ = Q ∫₁^∞ dr/(rⁿ √(1 − r^{−2(n−1)})); with w = r^{−(n−1)} the integral is (1/(n−1))∫₀¹dw/√(1−w²) = π/(2(n−1)),
so φ_∞ = (π/2)√(n/(n−1)). Then A = (2/π)φ_∞ = √(n/(n−1)), nA² − n − 1 = 1/(n−1), k = 2(n−1), c = n³/(2(n−1)) (exact, D = 4 to 10 in the output).

**L5: the exterior estimate (*conditional* on (AF)).** Put α = r^{n/2}φ₊, β = r^{n/2}φ₋. (E3) gives the closed linear system ∂₊β = −(n/2)(r₋/r)α, ∂₋α = −(n/2)(r₊/r)β. On the strip 0 ≤ x⁻ ≤ M, x⁺ ≥ x₀ with (AF), let a(x⁺) and b(x⁺) be the suprema over x⁻ of |α| and |β|. Then
a ≤ a₀ + (n/2)(C M/(c x⁺)) b, where a₀ = |α| on the initial ray (≲ r^{−n/2}), and b(x⁺) ≤ b(x₀) + (n C/(2c)) ∫ a/x′ dx′. Eliminating a: b(x) ≤ b₀ + (nC/2c)∫a₀/x′ dx′ + (n²C²M/4c²)∫ b/x′² dx′, and Gronwall gives
b ≤ B_M, because ∫dx′/x′² and ∫a₀/x′ converge. So |φ₋| ≤ B_M r^{−n/2}, |φ(x⁺, x⁻) − φ(x⁺, 0)| ≤ M B_M (c x⁺)^{−n/2}, and with φ(x⁺, 0) → φ_end:
**φ(x⁺, x⁻) → φ_end as x⁺ → ∞, uniformly on x⁻ ≤ M, at the rate u^{−1/2}** (u ≍ x⁺ⁿ by (AF)). The same system gives |φ₊| ≲ r^{−n/2}(a₀ + M B_M/x⁺), so |φ_u| ≲ u^{−3/2} at x⁻ = M. This step uses only the exact (E3) and the bounds of (AF): it does not use that the sphere term is
small, so it crosses the layer where the sphere term is of the size of r₊r₋ without solving it. The layer is at x⁻ ≲ a few and fixed, x⁺ → ∞; there r₊, r₋ are bounded and r ≍ x⁺. E2 reads the rate on the stored columns.

**L6: the matching (*conditional* on (SP), (GR), Riemann's representation and the kernel bound 0 < K ≤ 1).** In u, v ≥ M, by S7 the true φ obeys φ_uv + (φ_u + φ_v)/(2S) = σ, σ = [φ_u(Δ − SΔ_v) + φ_v(Δ − SΔ_u)]/(2S(S + Δ)), and by (SP), (GR) |σ| ≤ C S^{−1−θ}(uv)^{−1/2}. Let φ₀ = (2φ_end/π) arcsin ξ, ψ = φ − φ₀, χ = √S ψ. Then χ_uv + χ/(4S²) = √S σ.
Riemann's representation with the corner Q₀ = (M, M) (on the diagonal, where φ = φ₀ = 0) and K(P; Q) = P_{−1/2}(z) ∈ (0, 1], z = [2uv + 2ūv̄ + (u−v)(ū−v̄)]/((u+v)(ū+v̄)):

χ(P) = ∫_M^u K ∂_{u′}χ(u′, M) du′ + ∫_M^v K ∂_{v′}χ(M, v′) dv′ + ∬ K √S′ σ du′dv′

(S6 checks the first two terms and the corner term on the exact arcsin solution to 5e-26; the source term is the standard Duhamel term). With δ(u) = ψ(u, M): L5 gives |δ| ≲ u^{−1/2} (the arccos of the arcsin edge is also O(u^{−1/2})) and |δ′| ≲ u^{−3/2}, so
the edge terms are ≤ C ∫ (S′^{1/2}|δ′| + |δ|/(2S′^{1/2})) du′ ≤ C ln S. The source term, in S′ = ρ, u′ = ρt: ≤ C ∫ρ^{1/2 − 1 − θ}ρ^{−1}ρ dρ ∫dt/√(t(1−t)) = Cπ ∫ρ^{−1/2−θ}dρ ≲ S^{1/2−θ} (θ < 1/2). Dividing by √S:
**sup_{|ξ| ≤ ξ₀} |φ − (2φ_end/π) arcsin ξ| ≲ S^{−min(θ, 1/2)} ln S → 0.** The layer enters only through the edge data at v = M, and the corner value is zero by the mirror symmetry. PL1 runs the same Goursat problem numerically on planted edge data with an edge defect of order u^{−1/2}.

**L7 (*conditional*).** L5 and L6 with L3: A = (2/π) φ_end. For #230's data φ_end = φ_∞ (L4) and, with a step b added on the ray, φ_∞ + b (E1 reads it from the run's own ray). So A = (2/π)(φ_∞ + b).

**From A to k and c (*conditional* on (DC)).** On the diagonal (Δ = 0 there, w = S), H = e^{f/2}(r₊ + r₋)/(√2 r) = √2 e^{f/2} r₊/r with n r₊/r = P′(1 + Δ_u)/S, and ρ = −e^f φ₊² with φ₊ = P′φ_u, so |ρ|/H² = n²(Sφ_u)²/(2(1 + Δ_u)²). With (DC) and Δ_u → 0, c = n²A²/2. The throat relation 1/k = c/n − (n+1)/2 (an identity of the field equations, with the sphere term → 0) gives k = 2/(nA² − n − 1).
(DC) is a statement about the derivative of φ on the diagonal; the uniform convergence of φ in L6 does not give it (the wedge equation is hyperbolic, with no smoothing). It is tested through its consequences: FC, FKT and the jump test.

**Where nA² > n + 1 enters.** (SP) can only hold if the dropped term decays, which needs nA² > n + 1 (#230 step 5). With A = (2/π)(φ_∞ + b) this fails for b below b_c = (π/2)(√((n+1)/n) − √(n/(n−1))) (S4 report: −0.2976, −0.1100, −0.0576 at D = 4, 5, 6). The runs with b = −0.1 and −0.2 at D = 4
collapse in #230's development run although they are above b_c (D = 4); so the hypotheses carry a condition that is not implied by nA² > n + 1 alone: that the data stay in the expanding branch (no trapped region). The stored runs do not include them.

## 3. What the stored data show about each hypothesis

- **(AF)** AF1: r(x⁺, 5)/x⁺ and r_diag/x⁺ are at least 0.637 on every stored column and do not fall from the smallest column to x⁺ = X (last/first at least 1.011). E2: the distance of φ at x⁻ = 5 and 10 from φ_end falls between columns by at most 0.549 of the bar. *Numerical evidence*, up to X = 800 at D = 4.
- **(SP)** SP1: the relative size of the sphere-term correction to rⁿ = P⁺ + P⁻ is at most 4.5e-4 on every column. Its decay with x⁺ (SS1) holds on 17 of the 19 runs with two or more columns and is **not met** on two; see 4.
- **(GR)** not tested.
- **(DC)** and the whole chain: FC, FKT and JTK, JTC, JTCX read k and c from the runs' diagonal against A = (2/π)(φ_∞ + b); the only miss is JTC's 1.06e-3 at one member, where the extrapolated c gives 3.4e-6.
- **H1 itself, in data:** E1 gives A from the data's own ray; SPA fits A from the columns; they differ by at most 6.8e-4 (relative). SP2D gives 1.3e-3 in φ. The shift b moves A over 1.14 to 1.67 across the runs, and SPA, JTK and FC follow it (`b_off` breaks them).

## 4. What failed, what disagrees, what is not known

1. **SS1 not met** on D = 6, X = 60: ratios 1.191 (b = +0.1) and 1.400 (b = −0.03). The columns are x⁺ = 30 and 60 only. Diagnostic runs (`diag/`, `throat_scaling.py job` unchanged, read with this script's column reader, reported and gating nothing):
   for b = −0.03 the deviation is 3.20e-4, 4.48e-4 at x⁺ = 30, 60 (h = 0.012) and 4.50e-4 at x⁺ = 60 (h = 0.006), so it is not a resolution effect; the X = 120 run gives 3.20e-4, 4.48e-4, 2.73e-4 at x⁺ = 30, 60, 120, so it rises and then falls (0.61 from 60 to 120).
   For b = +0.1 the values are 4.1e-6, 4.9e-6 (h = 0.012) and 4.7e-6, 5.4e-6 (h = 0.006): at the 1e-6 level the value changes by 13 % with h, so the ratio there is at the discretization floor. The decay from 60 to 120 at b = −0.03 is slower than the diagonal sphere term's x^{−(A²−(n−1)/n)}
   would give (about 0.22 for the same change in rⁿ): the compared quantities differ (a column maximum over x⁻ ≥ 20 against the diagonal) and this is not resolved. Nothing was changed; (SP)'s decay stays *numerical evidence* with this exception.
2. **JTC not met** at D = 4, b = +0.4: 1.06e-3 against 1e-3, the same member and value as in #230. Unchanged. The extrapolated JTCX passes at 2.4e-5.
3. **A planted control fired during development** (PL2, first run 1.4e-5 against 1e-6): the reader's two-term tail model omitted the offset between l and r for n ≥ 3. The model was changed, the bar was not (0.7). The reader was then applied to the stored runs, where it agrees with the closed form to 5.2e-11.
4. **Development harness flaw, kept and disclosed:** the first mutation sweep was run through a cache that held A_form and the column fits computed without the mutation, so the real-data checks did not see the mutations (`dev/mut_round1_cache_flaw`). Fixed before any mutation was declared (0.7).
5. **The stored runs were read once before the mutation effects were declared** (dev_02, dev_05 in `dev/`). The bars of 0.4 were not changed after that reading. S6, S7 and AF1 were added after it (0.7), with bars set before the record run.
6. **A condition not contained in nA² > n + 1:** the D = 4 runs at b = −0.1 and −0.2 collapse in #230's development run although b_c(D = 4) = −0.2976 (S4 report). (SP) and (AF) cannot hold for a collapsing run; the theorem therefore presupposes an expanding evolution. No stored run tests this.
7. **Textbook ingredients not verified here:** Riemann's method for the Goursat problem (Courant and Hilbert, *Methods of Mathematical Physics* II, ch. V) and 0 < P_{−1/2}(z) ≤ 1 for z ≥ 1 (DLMF ch. 14) *(unverified)*. S6 checks the representation on one exact solution at three points; S5 reports the bound on 200 points of one path.
8. **(GR) is stated in a weaker form in section 1 than in 0.2** (|φ_u| + |φ_v| ≤ C_G (uv)^{−1/2}, not the closed form's √v/(√u S)); the estimate of L6 uses only the weaker form, and the edge derivative bound it also needs comes from L5. (DC) was identified when the step from A to k, c was written out; no bar was set for it, its consequences are FC, FKT and the jump checks.
9. **No disagreement with #230:** R0 reproduces its 52 table lines, and `throat_scaling.py analyze` run unchanged on the stored runs reproduces `throat_scaling_output.txt` (same four failed checks: K5F, K6X, WS, JTC; `logs/repro_analyze.log`).

## 5. Limits

- The result is for the mirror-symmetric expanding throat with data on two null rays, a ghost scalar, a static Ellis tail and a Gaussian pulse (plus a step b). (AF) is a statement about the evolution, checked on the stored columns to X = 800 (D = 4) and X = 200 (D = 6), not proved.
- L6 gives convergence of φ at fixed ξ with the rate S^{−min(θ, 1/2)} ln S; it gives no statement about φ_u, which is (DC).
- The constants in L5 and L6 are not computed; the rate is read only through E2 (a ratio test), PL1 (planted) and S6.
- The hypotheses were not shown to hold for any run beyond what AF1, E2, SP1 and SS1 report.

## 6. Recommended follow-ups

1. **(AF) for Ellis data plus a compact pulse**, by domain of dependence and perturbation of the static exterior on the strip x⁻ ≤ M (small-data stability of the exterior); it removes the hypothesis behind L5 and half of L6.
2. **(GR) and (DC)** from the Riemann representation differentiated once (a bound on φ_u, φ_v in terms of the edge data and the source). Acceptance: |φ_u| + |φ_v| ≤ C (uv)^{−1/2} and S φ_u → A on the diagonal, with C computed.
3. **SS1 at D = 6, b = −0.03 to X = 240 or more** at h = 0.012 and 0.006: whether the sphere-term deviation decays as the closed form requires (a direct test of (SP)'s θ).
4. **Why D = 4, b = −0.1 and −0.2 collapse** above b_c = −0.2976: which hypothesis fails first. Stored runs of the collapse would help.
5. **Asymmetric ends (#281):** L3 with different edge values φ_R, φ_L gives φ = (φ_R + φ_L)/2 + ((φ_R − φ_L)/π) arcsin ξ (the circle average of a step from φ_L to φ_R), so A = (φ_R − φ_L)/π and a constant offset; the closed form's k, c depend on A only. This is the prediction to test in #281 (*conditional* on the same hypotheses at each edge).
6. A reference check of the textbook kernel facts in item 7 above.

## 7. Files

`h1_amplitude.py`, `h1_amplitude_output.txt` (the run of record: `python3 h1_amplitude.py all --i213=<negative-mass-raw>/I213-dh610 --i230=<negative-mass-raw>/I230-dh610`, exit 1 because SS1 and JTC are not met), this note; raw `negative-mass-raw/I280-negative-mass-sprite2`
(README, `DESIGN.md` and `DESIGN_v1.md` with their save times, `logs/` with the record, the 12 mutation records and the reproduction of #230's `analyze`, `dev/` with the development runs, `diag/` with the SS1 diagnostic runs).

## Coordinator's review (#280)

Read: the design (`DESIGN.md`, saved before the runs of record, with addendum 1 dated in raw), the derivation of §2, the report
and the diff. The files are those the task names.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), from this directory, into raw
`I280-negative-mass-sprite2/mac_review`:

```
python h1_amplitude.py all --i213=../../../negative-mass-raw/I213-dh610 --i230=../../../negative-mass-raw/I230-dh610
```

- 22 of 24 checks pass, exit 1, failing SS1 and JTC as on the sprite, 10 s. Every verdict and every number of record equals the
  sprite's except two planted-reader residuals at the 1e-11 level (PL2 2.35e-11 against 1.16e-10, E1 1.75e-11 against
  5.23e-11; tolerances 1e-06 and 1e-05).
- One mutation, `no_2pi`: 13 of 24, failing S4, PL1, PL3, SP2D, SPA, JTK, JTCX, FC and FKT besides SS1 and JTC, the set the
  record lists.
- By hand: L3's proof (⟨sin²α F″⟩ = φ_T/T by parts on the circle; α₀ = π/2 + arcsin ξ, so ⟨sign⟩ = (2/π) arcsin ξ).

Edits by the coordinator, wording only: "proved given (…)" is written *conditional* on (…), the status word of AGENTS.md (four
places, L5 and L6 and the summary); L3 credits Poisson's mean-value solution of the Euler–Poisson–Darboux equation, which it
is. No number or verdict changed. The result stays as the note states it: H1 is *conditional* on (AF), (SP), (GR), and k, c
from A on (DC); k = 2(n − 1) stays *conditional*.
