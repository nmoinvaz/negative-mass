# An M-AdS wormhole on #217's double-null kernel: the AdS boundary and the growing radial mode (#244)

Code [evolve_mads.py](evolve_mads.py) (imports `evolve.py`, `evolve_potential.py`, `stability.py`, `polar.py` and `../wormhole_evolution/dn.py`, all unchanged);
output of record [evolve_mads_output.txt](evolve_mads_output.txt), assembled from negative-mass-raw `I244-negative-mass-sprite1`.
Sources: [evolution.md](evolution.md) (#217), [evolve_families.md](evolve_families.md) (#240), [polar.md](polar.md) (#218, Sec. 2 and 4).
Status words as in AGENTS.md. Every rate, error and order here is *numerical evidence*; the relations of Sec. D2 are *checked symbolically* only where stated.

## Design (written before the runs of record)

This section was saved as `DESIGN.md` in the raw folder before the first run of record. The development runs that preceded it are listed at its end (Sec. D6).
Phase 1 is the boundary and its checks; phase 2 (A\*ₕ at second order and the lifetime slope at two h) runs only if the phase-1 gate below is met.

### D1. Scope

c = 0.5 first, then c = 3 (W = 1.7097870029 and 5.2037281506, [polar.md](polar.md) Sec. 4). Nothing at c ≤ 0 (#232, #250).

### D2. Where the AdS boundary lies, and what the grid does there

- **Position.** With dρ/dl = A and A ≈ 2cρ² as ρ → −∞, l(ρ) has a finite limit: l∞ = −∫_{−∞}^{1} dρ/A. The AdS end is the timelike line x⁺ − x⁻ = √2 l∞ in the
  null coordinates x^± = (t ± l)/√2 of #217's tortoise gauge (e^{−f} = A, t the Killing time). Near it r ≈ 1/(2c (l − l∞)) and e^{−f} ≈ 1/(2c (l − l∞)²).
- **Cutoff.** A uniform grid of step h cannot follow r ~ 1/Δ (Δ = l − l∞): r changes by a fraction h/(√2 Δ) per cell. The grid ends at ρ_b < 0, a timelike line at the
  tortoise coordinate l_b = l(ρ_b), with ρ_b = −6 at c = 0.5 (Δ_b = l_b − l∞ = 0.164, l∞ = −1.968) and ρ_b = −3 at c = 3 (Δ_b = 0.053, l∞ = −0.653). The cutoff changes the growth rate by the amount of the
  table in D6 (a 1D computation that shares only the radial equation of #212/#218): 2.1e-5 (c = 0.5) and 1.3e-3 (c = 3), relative.
- **Grid.** Node (i, j) is at x⁺ = i h, x⁻ = j h. One data ray, x⁻ = 0, carries the member from the boundary corner (node (0, 0), l = l_b) to large l; the boundary line
  is i = j; the observer (ρ = 1, l = 0) is at i − j = m, so h = √2 |l_b| / m. The sweep fills row j + 1 from row j: a boundary node (j + 1, j + 1) from the boundary
  condition, then #217's diamond update (`evolve.row_step`, unchanged, on slices) for i > j + 1. A left ray is not used: the first design (two rays, the boundary reached at row m)
  would have needed the left ray from later rows of the run that extracts the mode, and those are nonlinear.
- **Boundary condition (declared scheme `dirichlet`).** Three conditions on the node (r, f, φ), with r = R_b, f = f_b the member's values at l_b, and
  Φ = r²(φ − φ_m(r)) with zero normal derivative at the midpoint of the boundary edge S N (second order: the two nodes E, E3 lie on its normal line):
  Φ_N = (9Φ_E − Φ_E3)/4 − Φ_S. φ_m(r) is the member's φ as a function of the areal radius. At linear order Φ = √2 Y (1 + O(1/ρ²)), Y = δr − (ρR/√2) δφ (#212's gauge-invariant
  variable), so Φ_ρ = 0 is Y_ρ = 0, the source-free condition β = 0 of [polar.md](polar.md) Sec. 2 (δφ ~ √2(β/ρ + α/ρ²)) applied at ρ_b; its error is O(y₂/ρ_b³) in β/α, which is the
  1D table in D6. The first boundary node is the corner's values (the member's boundary nodes are all equal).
- **What this scheme does not do (known before the runs).** The line is the surface r = R_b with a fixed lapse; the constraint C₋₋ = r₋₋ + f₋r₋ − (r/2)φ₋² = 0 is not imposed at
  the boundary node, and r C₋₋ is constant along each row (∂₊(r C₋₋) = 0 on solutions), so a violation there enters the whole row. The scheme is a rigid wall: for a perturbation it
  fixes both r and f at the wall and then C₋₋ and C₊₊ together require ∂_T r₊ = (r/4)(φ₊² − φ₋²) there (derived in D6), which the interior does not obey unless the wall carries a surface stress.
  The checks B3, LR and B4 are there to see whether this matters.

### D3. Planted cases, controls and pass rules (fixed here; each can fail)

| id | what | pass rule | mutation that must fire it |
|---|---|---|---|
| R1 | #218's M-AdS root at c = 0.5, 3 through `polar.mads_mismatch` (R2 settings), unchanged | within 1e-9 of the stored 1.7097870029, 5.2037281506 | none (a mismatch is the failure) |
| R2 | `evolve.job(-1.5, 0.01)`, unchanged, against #240's stored lo = −7.041130273137242e-07 | within 1e-9 (same code, same machine class) | none |
| W1 | the cutoff problem (Y′ = 0 at ρ_b) by 1D shooting through the throat arc, against #218's W | relative ≤ 5e-5 (c = 0.5), ≤ 2e-3 (c = 3); the control Y = 0 at the cutoff must differ by ≥ 1% | the control is the mutation |
| B1 | static member on the strip: max over rows ≤ t_chk of the error of r, f, φ against the exact member, three m | orders log₂(err_m / err_2m) in [1.75, 2.25] for both pairs and all three fields; error at the finest m ≤ 1e-4. c = 0.5: m = 512, 1024, 2048, ρ_b = −6, t ≤ 3.0; c = 3: m = 1024, 2048, 4096, ρ_b = −3, t ≤ 0.8 (the unstable mode multiplies seeds by e^{Wt}, so the window is short at large W) | `rb_off` (R_b × 1.001), `bc_f_sign` (f_b + 0.01 at the wall) |
| B2a | a test scalar in pure AdS (φ = φ_b = −π/√2, V′ = 0, A = 1 + 2cr², conformally coupled, u = rδφ obeys u_tt = u_ll) reflected off the cutoff at R_b = 10, c = 0.5, against the exact reflection off the cutoff (the Robin condition ∂_l(ru) = 0 solved by an ODE, sharing nothing with the grid code) | error/peak ≤ 2% at m = 1024 (acc); order of convergence m = 512 → 1024 ≥ 1.75 (order) | `bc_phi_sign` (acc), `bc_dirichlet` (Φ_N = 0; acc) |
| B2b | the same against the true source-free reflection at r = ∞ (u odd about l∞) | the cutoff error falls by ≥ 3 per doubling of R_b = 5, 10, 20 at m = 1024 | `bc_dirichlet` |
| B3 | the growth rate of Y at the observer from the untuned member's truncation seed, ln|Y| over the last two time units (c = 0.5: t ∈ [7, 9], m = 1024; c = 3: t ∈ [2, 3], m = 2048), against the cutoff problem's W_b | within 1.5% (#217's E5 bar) | none declared (it is the test of the closure) |
| LR | the odd part of Y for ± a compact pulse of 1e-6 (constraint solved for r), c = 0.5, t ∈ [7, 9], m = 1024 (the truncation seed cancels) | within 1.5% of W_b | none |
| B4 | diagnostic, no pass rule: C₋₋ (grid minus the exact member's grid) on the observer's column at t = 7 against Y | reported | |

**Gate for phase 2:** B1, B2a, B2b and B3 at c = 0.5 all pass. **A control that fires on real data stops the work until the cause is known; no threshold is loosened.**
B2a's order bar of 1.75 is declared as the scheme's design order (the midpoint rule is second order); in development it measured 0.99 (D6), so the unmutated run is expected to fail B2a.order and the note
reports it.

### D4. Phase 2 as designed (not built here)

- **Family:** member + A × δ̂ with δ̂ the mode's shape in the code's own gauge, the row of the untuned run at the first observer cell with |Y| ≥ 2e-4, minus the member, divided by Y at the observer node; on the one data
  ray there is no left ray. (#240's analytic route is not available: it needs Y(ρ) through the throat and a gauge map to the strip.)
- **Lifetime:** the first row at which |Y − Y_ref| ≥ 2e-5, Y_ref the tuned run's (A\*ₕ) Y, since the reflected truncation error rings at 1e-3 (h = 0.01) and must cancel; fate = sign of Y − Y_ref.
  A\*ₕ by bisection to 1e-14 on the sign of Y at |Y| = 1e-2. Series A = A\* ∓ 10^{−e}, e = 5 to 11.5, fits as `ev.fit_set`, two h at least, one constant per side.
- **Outcome rule (collapse and expansion):** the side on which the weighted finder (r₊ < 0, r₋ < 0, 2e^f r₊r₋ ≥ 0.02, #217) fires at a cell before the boundary's reflection reaches it is *collapse*; the side
  without it is *expansion*. Planted check: the finder applied to the exact static nodes (r₊r₋ ≤ 0) finds nothing, and to hand-built cells with r₊ = r₋ = ∓0.5, f = 0 classifies trapped / anti-trapped.
- **The sign-flip control of the issue.** Replacing δ̂ by −δ̂ maps A − A\* to −(A − A\*): the two outcomes swap sides, they do not merge, so "does not separate the outcomes" cannot fail as worded. What the control can
  detect: a sign or offset error in how the family or the fate is built. Pass rule: A\*ₕ(flipped) = −A\*ₕ to the bisection tolerance, the fates swap, and the T series of the two sides equal the other sides' of the
  unflipped run.
- **√2 mutation:** `time_unit` scales T by √2 in the fit; the slope comparison with 1/W_b must fail.
- **Planted series:** `ev.check_planted`'s oracle through `ev.bisect`, `ev.series`, `ev.fit_set` at W_b of each member (slope recovered, √2 rejected).

### D5. Fit errors (what an error bar is)

OLS SE (statistical), the spread over the five windows and sides (the envelope of s ± 2 SE), and the difference of the two finest h: three different things, as #217.

### D6. Development record (before this design; logs in `I244-negative-mass-sprite1/dev`)

- **Reproductions (done first, rc 0):** `polar.py mads 0.5 --res=R2` gives W = 1.7097870028547713, equal to the stored value; `evolve.py job --c=-1.5 --h=0.01` gives lo = −7.041130273137242e-07, hi = −7.04113021492958e-07.
- **Cutoff problem (1D, Y′ = 0 / Y = 0 at ρ_b), c = 0.5:** ρ_b = −4: 1.709940 / 1.792995; −6: 1.709822 / 1.758421; −10: 1.709793 / 1.735888; −20: 1.709788 / 1.721757 (W = 1.7097870029).
  **c = 3:** ρ_b = −2: 5.224873 / 6.031752; −3: 5.210632 / 5.689351; −4: 5.206756 / 5.542498; −6: 5.204652 / 5.412655; −10: 5.203931 / 5.321084 (W = 5.2037281506). A second-order Robin condition
  (Y′ = −(W² − 4c² − 4c) Y/(12c²ρ³)) is closer still (c = 3, ρ_b = −3: 5.202408) and was not used.
- **Geometry:** the first design (two rays, boundary reached at row m) was dropped: the left ray of the mode's data needs the column of the untuned run at later rows, where the run has collapsed; the plain two-ray kernel
  at c = 0.5 and the two-ray strip also show a truncation front from the AdS tail (Y jumps at t ≈ 3, before the boundary can act; the jump falls by 3.9 on halving h). The one-ray strip replaced them.
- **Boundary closures tried** (all with r = R_b except where noted; static test t ≤ 3, growth of the seed): f from C₋₋ integrated along the column; f from the normal-derivative relation
  r₊(f₊ − f₋) = (r/2)(φ₊² + φ₋²) + 2r₊₋ at the midpoint rule; r from C₋₋ with e^{−f}/r² fixed (the physical conformal condition) and with f fixed; f from C₋₋ at E by leapfrog, Euler, and along the line by
  Adams–Bashforth; local Robin conditions from the falloffs (∂_n(Δδr) = 0, ∂_n δf = 0, ∂_n(r²δφ) = 0); ghost nodes with a parity for each deviation (8 combinations). All of them that leave r or f dynamic are unstable
  (errors e^{κt}, κ ≈ 6 to 17, the pole rate √2 r₋/r of r ~ 1/Δ and the slope ∂G/∂f of the f relation); under-relaxing f or r toward the constraint value (θ ≤ 0.2) is stable and second order and gives the same
  growth rate as the rigid wall. Only the rigid wall `dirichlet` and the under-relaxed ones are stable; `dirichlet` is declared. `evolve_mads.py variants` prints the table.
- **Growth of the seed with the declared scheme, c = 0.5, ρ_b = −6:** 0.758 at h = 0.0025 (0.739 at ρ_b = −4, 0.759 at −10; 0.739 at h = 0.0048 and 0.0012 with ρ_b = −4), against W_b = 1.7098. At c = 0.1, 0.2, 0.3 it is 1.20, 1.11, 0.99
  against 1.264, 1.359, 1.5. At c = 3: 0.3 to 0.9 against 5.21. Not clean enough to call it a mode before the runs of record; the shape of Y on a constant-t slice at c = 0.1 is close to the 1D eigenfunction, at
  c = 0.5 it is not.
- **B2a in development:** 0.0075, 0.0038, 0.0019 of the peak at m = 256, 512, 1024 (order 0.99); against the true reflection 0.59, 0.18, 0.03, 0.004 at R_b = 5, 10, 20, 40. Mutation sets: `rb_off`, `bc_f_sign` fire B1 (all four
  sub-checks); `bc_phi_sign` (unstable, NaN) and `bc_dirichlet` fire B2a.acc, B2a.order and B2b.
- **Constraint relation at a rigid wall (symbolic, by hand, D2):** with r and f constant along the line, C₊₊ − C₋₋ gives ∂_T r₊ = (r/4)(φ₊² − φ₋²); with the background φ₀₊ = −φ₀₋ ≠ 0 this is a linear relation between δr₊ and δφ at
  the wall, not a free scalar reflection.

## Amendments after the design (reasons; no criterion or threshold moved)

- **A1.** B4c, a control for the B4 diagnostic: the same C₋₋ measure on #217's unchanged kernel at c = −1.5, where the nonlinear code reproduces #212's W. Added because B4 alone has no scale.
- **A2.** B3c0 and B3x: the growth rate of the strip at c = 0 (Ellis; the wall needs no stress there) and at c = 0.1, 0.2, 0.3. Added after the c = 0.5 and 3 failures, to see whether the failure comes with c.
  B3c0 is a control that must pass; it uses B3's bar (1.5%). B3x has no pass rule. D1 said "nothing at c ≤ 0"; it meant the black universes (c < 0, #232, #250): c = 0 is the Ellis wormhole, the limit of the family.
- **A3.** The `spectrum` command: the linear spectrum of the code's own one-row map about the member (the Jacobian by finite differences, with an outflow right end). It is a diagnostic, not a check.
- **A4.** `evolve_mads.py` was edited after the first full `check` (A1 to A3, a guard in the c = 0 geometry); the output of record is the rerun with the final file. The first run's log is `check_first.log`;
  its 13 of 17 verdicts are the same as the rerun's on the common checks.
- **A5.** In the saved design (`DESIGN.md`) Sec. D2 gave Δ_b = 0.083 for c = 0.5 and 2.0e-5 for the cutoff error; the values are 0.164 (1/(2c|ρ_b|) = 0.167) and 2.1e-5 (W1). The text above is corrected; the saved copy is not.
  No check uses either number.
- The two reproductions (R1, R2) and all of D6's development numbers were obtained before the design; the mutated runs, the variants table and the check of record after it.


## Results

All numbers are from `evolve_mads_output.txt`. Status: *numerical evidence* unless stated.

### Answer

The phase-1 gate is **not met**, so A\*ₕ and the lifetime slope were not run. What holds: the static member stays static on the strip to second order at c = 0.5 and c = 3; a test scalar in pure AdS
reflects off the cutoff to 0.19% of the peak (first order in h, not the second the design asked for); at c = 0 the same strip reproduces the Ellis growth rate (1.1821 against the cutoff problem's 1.1820).
What does not: at c = 0.5 the strip's seed grows at 0.757 and a pulse's linear response at 0.754, against the cutoff problem's W_b = 1.7098 (#218's W = 1.7097870), and at c = 3 the discrete linear problem has no growing eigenvalue
against W = 5.2037. The same wall gives 1.186, 1.102, 0.983 at c = 0.1, 0.2, 0.3 against 1.264, 1.359, 1.467. The cause is not found; the evidence and the two readings that fit it are in "What disagrees".

### Checks (`evolve_mads.py check`, rc 1; failing: B2a.order, B3 at both c, LR)

| id | result | verdict |
|---|---|---|
| R1 | #218's roots through `polar.mads_mismatch`: 1.7097870029 and 5.2037281506, relative 2.6e-11 and 1.3e-12 | pass |
| R2 | `evolve.job(-1.5, 0.01)`: lo = −7.041130273137242e-07, equal to #240's stored value, relative 0 (95 s) | pass |
| W1 | cutoff problem: W_b = 1.70982241 at c = 0.5 (ρ_b = −6), 2.1e-5 from W; 5.21063229 at c = 3 (ρ_b = −3), 1.3e-3 from W. Control Y = 0 at the cutoff: 1.75842 (2.8%), 5.68935 (9.3%) away | pass |
| B1 | static member on the strip: orders 2.00 to 2.00 (all fields, both pairs, both c); error at the finest m 2.5e-5, 5.2e-5, 2.5e-5 (c = 0.5, m = 2048, t ≤ 3) and 1.1e-6, 2.8e-6, 1.5e-6 (c = 3, m = 4096, t ≤ 0.8) | pass |
| B2a.acc | AdS vacuum, R_b = 10, against the exact reflection off the cutoff: 0.0075, 0.0038, 0.0019 of the peak at m = 256, 512, 1024 | pass |
| B2a.order | the same, order m = 512 → 1024: **0.99** (bar 1.75) | **FAIL** |
| B2b | against the true source-free reflection: 0.596, 0.179, 0.033 at R_b = 5, 10, 20: the cutoff error falls by 3.3 and 5.5 per doubling | pass |
| B3 c = 0.5 | growth rate of Y at the observer, t ∈ [7, 9], m = 1024: **0.7567** against W_b = 1.7098 (−55.7%) | **FAIL** |
| B3 c = 3 | t ∈ [2, 3], m = 2048: **0.4603** against 5.2106 (−91.2%) | **FAIL** |
| LR | odd part of Y for ± 1e-6 pulses (constraint solved), c = 0.5, t ∈ [7, 9]: **0.7541** (−55.9%) | **FAIL** |
| B3c0 (A2) | control, c = 0, ρ_b = −6, t ∈ [5, 8]: 1.18214 against W_b = 1.18197 (+1.5e-4) | pass |

Mutations (`check --only=... --mutate=...`, rc 1 each; the declared sets): `rb_off` and `bc_f_sign` fire all four B1 sub-checks (orders −0.02 to 0.00 at c = 0.5; largest error at the finest m 0.14 and 0.19);
`bc_dirichlet` fires B2a.acc (0.676 of the peak, no convergence), B2a.order and B2b; `bc_phi_sign` fires the same three (the evolution is unstable, NaN). B3 and LR fail unmutated, so no mutation was
declared for them.

### The cutoff problem against #218 (1D, shares polar.py's radial equation)

| c | ρ_b | W_b (Y′ = 0) | W (#218) | relative | Y = 0 at ρ_b |
|---|---|---|---|---|---|
| 0.5 | −6 | 1.70982241 | 1.7097870029 | 2.1e-5 | 1.75842112 |
| 3 | −3 | 5.21063229 | 5.2037281506 | 1.3e-3 | 5.68935077 |

h = √2 |l_b| / m: c = 0.5, |l_b| = 1.804021: h = 0.00498, 0.00249, 0.00125 (m = 512, 1024, 2048); c = 3, |l_b| = 0.5996: h = 8.3e-4, 4.1e-4, 2.1e-4 (m = 1024, 2048, 4096).

### Boundary closures tried (`evolve_mads.py variants`, c = 0.5, ρ_b = −6; static orders at m = 512, 1024, 2048 and the error at m = 2048; growth rate of the seed at m = 1024)

| closure | static | rate (W_b = 1.7098) |
|---|---|---|
| `dirichlet` (declared: r, f pinned, Φ Neumann) | orders 2.0, 2.0; 5.2e-5 | 0.757 |
| f from the normal-derivative relation, midpoint rule | unstable (overflow) | none |
| r from C₋₋, e^{−f}/r² fixed (the conformal condition), unrelaxed | unstable | none |
| the same, r relaxed toward the constraint value (θ = 0.1) | orders 2.02, 2.01; 5.3e-5 | 0.757 |
| r from C₋₋ with f fixed, relaxed (θ = 0.2) | orders 2.06, 2.03; 5.3e-5 | 0.755 |
| f from C₋₋ at E, leapfrog, unrelaxed | unstable | none |
| the same, relaxed (θ = 0.05) | orders 1.95, 1.98; 3.6e-4 | 0.748 |
| f from C₋₋ at E, Euler; f along the line by Adams–Bashforth | unstable | none |
| local Robin conditions from the falloffs (∂ₙ(Δδr) = 0, ∂ₙδf = 0, ∂ₙ(r²δφ) = 0) | unstable | none |
| ghost nodes with deviations of parity (r, f, φ) = (e, o, o) / (e, e, e) | 1.81, 1.99; 1.9e-3 / unstable | none |

The unrelaxed closures that leave r or f dynamic grow like e^{κt}, κ ≈ 6 to 17 (the pole rate √2 r₋/r of r ~ 1/Δ; the slope ∂G/∂f ≈ 25 of the f relation). The relaxed ones are stable and second order, and
their rate is the rigid wall's: their boundary r stays within 3e-6 of R_b and f within 6e-6 of f_b (`runs/relaxed_conformal_rb.log`), and the profile of C₋₋ along the row is the same as the rigid wall's to 1% (`runs/cprofile.log`): they are the rigid wall in practice.

### The growth rate against c (strip, ρ_b = −6, m = 1024, t ∈ [5, 8]; B3x)

| c | strip | W_b | relative |
|---|---|---|---|
| 0 | 1.1821 | 1.1820 | +1.5e-4 |
| 0.1 | 1.1857 | 1.2639 | −6.2% |
| 0.2 | 1.1021 | 1.3586 | −18.9% |
| 0.3 | 0.9830 | 1.4670 | −33.0% |
| 0.5 (t ∈ [7, 9]) | 0.757 | 1.7098 | −55.7% |
| 3 (ρ_b = −3, t ∈ [2, 3]) | 0.460 | 5.2106 | −91.2% |

### The linear spectrum of the code's own one-row map (A3; `spectrum`, outflow right end, ρ_b = −4 (c = 0.5), −6 (c = 0, 0.1), −3 (c = 3))

| c | m | the leading real eigenvalue | other eigenvalues with Re > 0 |
|---|---|---|---|
| 0 | 384 | 1.18194 (the Ellis rate) | 0.105; 0.170 ± 0.380i; 0.062 ± 0.974i; 0.007 ± 1.355i (h = 0.026, coarse) |
| 0.1 | 256 | 1.2036 | 0.126 ± 1.383i; 0.110 ± 1.649i; 0.075 ± 2.706i; 0.059 ± 2.237i; 0.056 |
| 0.5 | 256 | 0.7422 (lmax = 3); 0.7433 (lmax = 4) | none (the next real one is −0.021 at lmax = 4, the complex ones have Re ≤ −0.001) |
| 3 | 256 | none; the leading real eigenvalue is −0.030 | none (complex, Re ≤ −0.44) |

At c = 0.5 the single growing eigenvalue equals the time-domain rate at the same ρ_b (0.739 at m = 512, 1024, 2048) and does not depend on the length of the box (3 or 4); there is no eigenvalue near W_b. A first version of
the diagnostic with a reflecting right end gave complex growing pairs at Re ≈ 0.45 (`spectrum_c0.5_m256.log`); they are an edge effect and are superseded.

### Constraint (B4; diagnostic)

C₋₋ on the observer's column (grid minus the exact member's grid) against Y there, ρ_b = −6, m = 1024:

| c | t | C₋₋ | Y | ratio |
|---|---|---|---|---|
| 0.5 | 4 | −1.06e-4 | +2.98e-4 | −0.356 |
| 0.5 | 6 | −5.01e-4 | +1.32e-3 | −0.381 |
| 0.5 | 8 | −2.30e-3 | +5.99e-3 | −0.384 |
| 0 | 5 | +1.3e-6 | +4.25e-4 | +0.003 |
| 0 | 7 | +9.6e-7 | +4.54e-3 | +0.000 |
| −1.5, #217's unchanged kernel, no boundary | 14 | +8.5e-8 | +6.84e-4 | +0.0001 |

At c = 0.5 the violation is a fixed fraction of the growing mode; at c = 0 and on #217's kernel it is zero to the truncation. r·C₋₋ is constant along the row from l = −0.9 to the observer (−1.52e-3 at t = 7,
`runs/cprofile.log`), as ∂₊(r C₋₋) = 0 requires, and larger toward the wall (−2.6e-2 at k = 2): the violation enters at the wall.

### The kernel at c = 0.5 (not a check of this design; the unchanged `planted_family.py case`)

#277's exact time-dependent family (#269) at c = 0.5, β = ±0.05, Xp = 2.0, Xm = 2.4 (the left ray reaches ρ ≈ −4): the sup error of r, f, φ falls by 4.0 per halving of h = 0.02 … 0.0025
(r: 3.3e-4 → 5.2e-6 at β = +0.05; 1.6e-3 → 2.5e-5 at β = −0.05). The kernel, the potential, the throat and the AdS tail are reproduced to second order.

### Acceptance (the issue's four, and the design's)

| criterion | result |
|---|---|
| The static member stays static to the truncation error with the AdS boundary condition | met for the scheme as built (B1: second order at c = 0.5 and 3; the scalar reflection B2a/B2b). The scheme is a rigid wall and does not carry the growing mode (B3, LR, B4): "static" holds for the wall system |
| A\*ₕ at second order | **not run** (gate) |
| The slope equals 1/W within a stated fit error at two resolutions | **not run** (gate); the growth rate of the linear problem is 0.757 against 1.7098 at c = 0.5 |
| A control with the mode's sign flipped does not separate the outcomes | **not run**; as worded it cannot fail (D4) |
| Design: R1, R2, W1, B1, B2b, B3c0 pass; B2a.order, B3 (c = 0.5, 3), LR fail | the gate (B1, B2a, B2b, B3 at c = 0.5) is not met |

## What disagrees

- **B3, LR and B4 at c > 0** (above). The strip's linear problem has one growing eigenvalue at c = 0.5 (0.742) and none at c = 3, against W_b = 1.710 and 5.211. The cutoff itself is not the cause: the 1D cutoff
  problem is within 2.1e-5 and 1.3e-3 of #218's W, and putting Y = 0 at the cutoff instead of Y′ = 0 moves W by 2.8% and 9.3%, not by 55% and 100%.
- **At c = 3 the observer's Y is linear in t, not exponential** (`runs/c3_early_strip.log`, m = 2048): −1.31e-6 at t = 1, −2.76e-6 at t = 2, −4.38e-6 at t = 3, with a local rate that falls like 1/t from 1.2 to 0.4;
  this holds before the first reflection could reach the observer (2|l_b| = 1.2). The unchanged two-ray kernel without a boundary (development) grows at 4 to 5 over t ∈ [0.5, 0.9] at c = 3, before a truncation front from its left-ray end
  arrives; I did not establish whether that growth is the mode or a transient.
- **B2a.order:** 0.99 against the declared 1.75. One boundary step on exact member nodes has errors that fall by 8 per halving of h in development (second order locally), and the planted reflection converges at first order.
  Cause not found. The error is 0.2% of the peak at m = 1024, so it does not decide anything here.
- **Two readings fit the evidence; neither is shown.**
  (a) *The wall is over-determined.* With r and f both held at the wall, the two null constraints give ∂_T r₊ = (r/4)(φ₊² − φ₋²) there (D6); the interior solution does not obey it, and the violation of C₋₋ enters at the
  wall and is carried along each row (r·C₋₋ constant, `runs/cprofile.log`). It follows the mode (C₋₋/Y = −0.38 from t = 4 on at c = 0.5, +0.000 at c = 0, +1e-4 on #217's kernel at c = −1.5), and the failure
  grows with c as the stress such a wall must carry does (0, −6%, −19%, −33%, −56% at c = 0, 0.1, 0.2, 0.3, 0.5; the mode is absent at c = 3). The closures that keep the constraint by leaving r or f dynamic are unstable
  in this gauge (variants table); the stable relaxed ones do not move r or f.
  (b) *The linear problem of the code at c > 0 is not #212's Y-equation for a reason that is not the wall.* Against it: the kernel reproduces #269's exact family at c = 0.5 to second order (the throat and the AdS tail
  included), the strip reproduces the Ellis rate at c = 0, and #212's equation is generic in c. For it: nothing independent of the wall closure has been run at c > 0. The two are not separated by anything here.
  Nothing in this note says #218's W is right or wrong as the growth rate of the dynamical problem.

## What this does not show

- Nothing about A\*ₕ, the lifetime slope, the sign-flip control or the collapse and expansion outcomes at an M-AdS wormhole: phase 2 was not run.
- That the cutoff of this strip approximates the AdS end for the dynamics at c > 0: the rigid wall at ρ_b is a wall that fixes r and f, and a stable boundary condition that keeps the constraints was not found.
- Anything at other cutoffs for the dynamics (ρ_b = −6 and −3 in the checks, −4 in the spectra; the rate at c = 0.5 changes by 0.020 over ρ_b = −4, −6, −10), at c other than 0, 0.1, 0.2, 0.3, 0.5, 3, or beyond t ≈ 9 (c = 0.5).
- The spectra are those of the rigid wall with a first-order outflow end; they say what that discrete problem contains, not what AdS contains.

## Recommended follow-ups

1. **A constraint-keeping, stable boundary closure.** Candidates: the wall node solved implicitly together with the first interior cells (the feedback that destabilizes C₋₋-from-f is local); constraint damping at the
   wall (a change to the kernel, as #217 did for the potential); or the boundary at r = ∞ with rescaled variables (r·Δ, f + 2 ln Δ) in a new kernel. Acceptance for any of them, each of which can fail: B3c0 (c = 0 must pass),
   B3x (the rate follows W_b at c = 0.1, 0.2, 0.3, 0.5, 3 to 1.5%), B4 (C₋₋/Y ≈ 0 as on #217's kernel), B2a at second order, the mutations of D3.
2. **Separate (a) from (b)** without a wall: a time-domain solver of #212's Y-equation through the throat's regular singular point (a series through ρ = 0) for the same pulse, against the kernel's linear response
   before the first reflection (t < 2|l_b|), at c = 0.1, 0.5 and 3.
3. **B2a's first order:** find which term of the wall's midpoint rule loses an order (the data are the one-step errors, `dev_bc3.py`, and the planted reflection).
4. **Phase 2** (D4) only after 1 passes: A\*ₕ at three or four h, the slope at two h against 1/W_b and 1/W, the sign-flip control, the √2 mutation, and the outcome rule with its planted check.

## Reproduction

```
python evolve_mads.py check [--only=R1,R2,W1,B1,B2,B3,LR,B4] [--mutate=rb_off|bc_f_sign|bc_phi_sign|bc_dirichlet]    # about 7 minutes (R2: 95 s, W1: 3 min); exit 1 when a check fails
python evolve_mads.py variants                              # the closures table, about 4 minutes
python evolve_mads.py spectrum --c=0.5 --rho_b=-4 --m=256 --lmax=3.0     # the linear spectrum of the one-row map; 1 to 3 minutes; c = 0, 0.1, 3 as in the table
python evolve_mads.py wb --c=0.5 --rho_b=-6                 # the cutoff problem and #218's W
python planted_family.py case --c=0.5 --beta=0.05 --h=0.005 --Xp=2.0 --Xm=2.4      # the kernel against #269's exact family at c = 0.5
```

Run from `notes/black_universe` with `~/venv/bin/python` (numpy, scipy, sympy, mpmath, numba), `nice -n 10`, one thread, at most four processes. `polar.py mads 0.5 --res=R2` (158 s) and `evolve.py job --c=-1.5 --h=0.01` (99 s)
were run first, unchanged, and agree with the stored values. The development scripts and logs are in the raw folder (`dev/`).

## Coordinator's review (#244)

- **Scope.** The branch adds this note, `evolve_mads.py` and its output, and one pointer line in `evolution.md`.
  `evolve.py`, `evolve_potential.py`, `dn.py`, `stability.py`, `polar.py` and `planted_family.py` are unchanged. The design
  was saved at 01:58 UTC, before the runs of record. The development runs before it are recorded in D6, and the
  amendments name their reasons.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `check` exits 1 in 15 min, with the same four failures and the
  same numbers as stored (B2a.order 0.99, B3 0.7567 and 0.4603, LR 0.7541). The other 14 pass, including R1 and R2 against
  #218 and #217 exactly. `check --only=B1 --mutate=rb_off` fails all four B1 checks. Raw:
  `I244-negative-mass-sprite1/mac_review`.
- **Reading.** Phase 1's gate failed, so phase 2 was not run. Nothing was loosened, and the issue stays open. The wall
  keeps the static member static at second order and reflects a test scalar, but it does not carry the growing mode at
  c > 0. The failure grows with c (rate −6 % to −56 % from c = 0.1 to 0.5, no growth at c = 3), and the constraint C₋₋ is
  violated from the wall. The c = 0 control passes. Readings (a), an over-determined wall, and (b), a code problem that is
  not the wall, are not separated. Nothing here bears on #218's W or on #243's ℓ = 1 mode.
- **Status.** The static and reflection checks are *numerical evidence* for the wall as built. The failure to carry the
  mode is *numerical evidence* about this closure only.
