# #217's lifetime law at c = −1 along class R and along a tuned family (#250)

Code [evolve_classr.py](evolve_classr.py) (imports `evolve.py`, `evolve_potential.py`, `linear.py` and `horizon_sector.py`, all unchanged);
output of record [evolve_classr_output.txt](evolve_classr_output.txt), assembled from negative-mass-raw `I250-negative-mass-sprite1`.
Sources: [linear.md](linear.md) (#232: class R, corner constants, the horizon sector, the truncation seed, task 3), [horizon_sector.md](horizon_sector.md) (#248: c₂ as a
functional of slice data, `c2_from_slice`), [evolution.md](evolution.md) (#217: the lifetime law and its c = −1 control), [evolve_families.md](evolve_families.md) (#240: the decayed
pulse reading, the planted series, the √2 `time_unit` mutation). Status words as in AGENTS.md. No sentence here says a result is new.

## Design (written before the runs of record)

This section was saved as `DESIGN.md` beside the raw folder before the first run of record. The development runs that preceded it are listed at its end.

### Question and the two families

#217's control at c = −1 found a lifetime law with slope 1/κ = π/2 = 1.5708 because its family `member + A × δ̂` (δ̂ taken from the code's own truncation-seeded
departure) lies in the horizon sector, c₂ ≠ 0 (#232). #232's task 3 asks for the same law along a family with c₂ = 0 and one with c₂ tuned. c₂ is now a datum (#248):
`c₂ = ∂_V δr` at the horizon crossing, a functional of slice data. Both families use the data of #232 on the two rays through the corner ρ_c = 1 of #217's kernel
(`ev.member_rays`: δφ = A (g(s) − g(0)), g a Gaussian of centre 3 and width 0.5 in the ray parameter s, δf = 0, r from the nonlinear constraint along the ray).
The linear solver of #232 (`linear.py`, the same corner and the same pulse) has the linearization of these data.

| family | data | c₂ of the member with amplitude A |
|---|---|---|
| **R** (class R) | pulse on the **+ ray** (right, ingoing; the ray x⁻ = 0), the − ray unperturbed | c₂ᴿ A with c₂ᴿ = 0 up to the truncation seed (linear solver, slices at p = 1, 2, 4) |
| **T** (tuned) | pulse on the **− ray** (left; the ray x⁺ = 0 that crosses the horizon at V = 1), the + ray unperturbed (#232's class L) | c₂ᴸ A with c₂ᴸ = −0.1474 (development value, h = 0.01 and 0.005; the value of record is table C2), so c₂ = 0 at A = 0 and at the one amplitude A\*ₕ where the data's c₂ cancels the truncation seed's |
| reference | #217's mode family at c = −1 (stored, `I217-mac/runs/c-1_h*`) | c₂ ≠ 0, unmeasured there |

**How c₂ is tuned.** In family T, c₂(A) = c₂ᴸ A is linear in A (the linear solver is linear in the amplitude). The kernel's truncation error adds a seed of c₂ at order h² that A cannot
remove except at A\*ₕ = −seed/c₂ᴸ = O(h²), the tuned member, where the lifetime diverges. Near it the law is T = c + s ln(1/|A − A\*ₕ|) and, since c₂(A) − c₂(A\*ₕ) = c₂ᴸ (A − A\*ₕ),
the same s is the slope against ln(1/|c₂ − c₂\*|). c₂ of each member is c₂ᴸ A (linear solver, Richardson of h = 0.005 and 0.0025, exact for the linearized data) and is stated in the
tables; the nonlinear kernel's own growth coefficient is read separately, from Y.

### Readouts

Both read Y = δr − (ρR/√2) δφ on the diagonal cell (the static observer at ρ_c), t = (x⁺ + x⁻)/√2 of the cell centre, as #217 and #240 (`ev.evolve_dep`).

- **Family T (as #240's decayed pulse):** the departure is the first row with t ≥ t_min = 7 and |Y| ≥ Y₀ = 2·10⁻⁵; fate = sign of Y there; T = t. A point is used only if T ≥ t_min + 1 = 8.
  The pulse's own response is decayed when |Y(t; A\*ₕ)| ≤ 0.05 Y₀ for every t in [7, 9] (checked on every h, each can fail).
- **Family R:** the pulse's own response is not decayed at Y₀ (development: it stays at about 0.15 A on t = 8 to 10, so for A = 10⁻³ it is 1.5·10⁻⁴ = 7.5 Y₀), so the level is raised:
  departure = first row with t ≥ t_R = 8 and |Y| ≥ Y_L = 2·10⁻³, fate = sign of Y, T_L = t, or **no departure to t = 30**. Each run goes to t = 30 or to the excision of the diagonal cell.
  The seed is read without a level: ρ(A; h) = Y(12; A, h)/Y(12; A, h/2) on the diagonal, the same t = 12 at every h.

### The rule for a divergent lifetime (fixed here)

Scan A on the ordered grid **A ∈ {0, ±1e-5, ±3e-5, ±1e-4, ±3e-4, ±1e-3}** (11 points; 10⁻³ is #232's amplitude). At one h the family has a **divergent lifetime** if (i) some grid point has no
departure to t = 30, or (ii) two neighbours of the ordered grid have opposite fates (a threshold lies between them, where T grows without bound). Otherwise **none**.
The rule sees only sign changes between grid points; a double root inside one interval is not seen. Not gated, reported only: A = +2e-3, +3e-3, +1e-2, −3e-3 at h = 0.005, and the same rule on them.

### Planted cases and controls (each can fail), pass criteria fixed here

| id | what | pass criterion | mutation that must fire it |
|---|---|---|---|
| K1 | `evolve.py job --c=-1` at h = 0.02 and 0.01, unchanged, against #217's stored summaries (not bit for bit: #240 found E0 is not portable) | A\*ₕ within 1e-6 relative of `I217-mac/runs/c-1_h*/summary.json` | `vterm_sign` (evolve's own) |
| K2 | `horizon_sector.run_class(−1, "L", h)`, h = 0.0025, 0.00125 Richardson, `c2_from_slice` at V = 0, 0.5, 1 against the stored table (`horizon_sector_output.txt`, class L c₂ = −9.610862e-04) | each within 1e-6 relative | `fn_aT`, `fn_dirU` (horizon_sector's own) |
| K3 | the same slice functional on the linear solver's solution for family T's data: c₂ᴸ at slices p = 1, 2, 4 after Richardson of h = 0.005, 0.0025 equal to each other and to the horizon fit (the coefficient of e^{bp}) | 1e-6 relative | `fn_dirU`, `fn_b` |
| K4 | planted lifetime series: Y(t) = s[μ|A − A\*| + f_side] e^{κt} + own response A g(t), row quantization √2 h, h = 0.005; 40 seeds; μ ∈ [0.05, 0.4], floor f ∈ [1e-3, 3e-3] of μ|A\*|…, own response ≤ 0.04 Y₀; through `ev.bisect`, `ev.series`, `ev.fit_set` with this note's windows and rules | A\* to 1e-12 relative in 40 of 40; primary slope within 2.5 % of 1/κ in ≥ 36; 1/κ inside the fit spread in ≥ 36 | `pstar_off`, `time_unit` |
| K5 | the same with T scaled by √2 (`time_unit`): the 5 % comparison must reject | 40 of 40 rejected | |
| K6 | planted family R, no root: growth coefficient S(A) = h² (s₀ + s₁ A) + K A² with s₀, K > 0, s₁² < 4 K s₀, and a tail 0.15 A on t = 8 to 10 (the development tail); 40 seeds, h = 0.005, 0.0025, through the classifier | "none" in 40 of 40 | `cls_fate_flip` |
| K7 | planted family with a root: s₀ < 0, K > 0, a root at A = +√(−s₀/K) h inside the grid | "divergent" in 40 of 40, and the bisection of the fate (`ev.bisect`) finds it with T growing by ≥ 3 over the last six halvings | `cls_blind` |

Mutations declared before their run: `vterm_sign` fires K1; `fn_aT` fires K2 (and K3); `fn_dirU` fires K2, K3; `fn_b` fires K3; `pstar_off` fires K4; `time_unit` fires K4, K5 and, in `analyze`, G5;
`cls_fate_flip` fires K6 and G1 (it flips the fate of A < 0); `cls_blind` fires K7. **A control that fires on real data stops the work until its cause is known; no threshold is loosened.**

### Grids, fits, windows (fixed here)

| item | value |
|---|---|
| member | c = −1, ρ_c = 1, κ = 2/π, 1/κ = 1.57080, X = 24, N = X/h |
| h | 0.02 (reported, T only), 0.01 (reported), **0.005, 0.0025 (gated)**; family R: 0.01 (reported), 0.005, 0.0025 |
| bisection (T) | bracket ±1e-4, hi − lo ≤ 1e-14, fate = sign of Y at the departure, as `ev.bisect` |
| series (T) | A = A\*ₕ ∓ |A\*ₕ| 10^{−q}, q = 0.75 to 2.75 step 0.125 (17 points per side); the window is relative to |A\*ₕ| because the floor and the pulse's response both scale as h² |
| windows (T), in |A − A\*ₕ|/|A\*ₕ| | primary [5e-3, 1e-1]; [1e-2, 1e-1]; [5e-3, 5e-2]; [1e-2, 5e-2]; [5e-3, 2.5e-2]; joint and each side: 15 fits, the fit spread is the envelope of s ± 2 SE |
| error bars | OLS SE, fit spread, difference of the two finest h: three different things, as #217 |
| c₂ (linear solver) | `linear.mksetup(−1, h, 6, spec)`, spec R or L = (1e-3, 3.0, 0.5), h = 0.01, 0.005, 0.0025; slice functional (`horizon_sector.slice_V_derivative`, the body of `c2_from_slice` with a = δr) at p = 1, 2, 4 divided by b e^{bp} |

### Pass rules

| # | criterion (the issue's) | rule | where |
|---|---|---|---|
| G0 | class R has c₂ = 0 to the seed, falling by 4 per halving, before any lifetime is read | per unit A: max over slices p = 1, 2, 4 of \|c₂ᴿ\| ≤ 1e-4 \|c₂ᴸ\| at every h, and its ratio per halving in [3.5, 4.5] for 0.01 → 0.005 and 0.005 → 0.0025 | `analyze` G0 |
| G1 | no divergent lifetime to t = 30 | the rule above gives "none" at h = 0.005 and 0.0025 on the gated grid | `analyze` |
| G2 | the seed falls by 4 per halving | ρ(A; h) ∈ [3.5, 4.5] at A = 0, +1e-5, −1e-5, for the pairs 0.01 → 0.005 and 0.005 → 0.0025 | `analyze` |
| G4 | A\*ₕ of family T at second order | successive orders log₂(A\*ₕ / A\*ₕ/₂) within [1.75, 2.25] over h = 0.02, 0.01, 0.005, 0.0025; Richardson value reported | `analyze` |
| G5 | the slope is 1/κ within a stated fit error at two h | at h = 0.005 and 0.0025: primary joint slope within 2 OLS SE of 1/κ **and** 1/κ inside the fit spread **and** |relative deviation| ≤ 5 %; the two slopes differ by ≤ 2 √(SE₁² + SE₂²) | `analyze` |
| G6 | the own response is decayed when read, nothing clipped | |Y(t; A\*ₕ)|/Y₀ ≤ 0.05 on [7, 9]; no primary-window point with T < 8; every h | `analyze` |

Reported without a gate: the amplitude at which the family R growth coefficient leaves the seed (S(A, h)/S(0, h) = 2), the c₂ of each member, the h = 0.02 and 0.01 slopes, the reference
slopes of #217's mode family at c = −1 (1.57170 ± 0.00218, 1.57042 ± 0.00045 at h = 0.005, 0.0025, `evolve_output.txt`).
A pass of G1 to G2 shows that no threshold exists on this grid at these h; it does not show that no data of c₂ = 0 has one. A pass of G5 for one pulse family is *numerical evidence* for the slope in a
nonlinear code, as #217 and #240, and does not show that generic data approach the member.

### Development record (before this design)

Raw `I250-negative-mass-sprite1/dev`. Reproduction first: `evolve.py job --c=-1 --h=0.02` gives A\*ₕ = −3.398727631e-06 (stored −3.398727620e-06), 27 s on this machine; h = 0.01 started. Pilots at c = −1, diagonal Y(t) of
`member + A × pulse` on the + ray, to t = 30 (`pilot_R.py`): at A = 0 Y(12) = 1.68e-3, 4.23e-4 for h = 0.01, 0.005 (and 6.72e-3 at 0.02): the seed falls by about 4 per halving.
At A = ±10⁻³ Y(14) = 3.59e-2, 3.17e-2 (A = +) and 9.24e-2, 9.33e-2 (A = −) at h = 0.01, 0.005: **it does not fall with h**, and the A = −10⁻³ and −10⁻² runs collapse (diagonal excised) at t ≈ 15 and 12.
So the class R family has a growth coefficient that is not the truncation seed at A = 10⁻³; development reading: a term even in A (A² K, K of order 6e4 in Y(14) per A²) plus an odd part, both
h-independent. I expect, before the runs, that S(A, h) falls by 4 per halving for |A| ≲ 2e-4 and does not for |A| ≳ 1e-3, and that the sign of the growth at the grid points is +; these are expectations, not criteria.
The linear solver (`pilot_c2.py`, same data): class R slices c₂ = −8.8e-14, −1.7e-9, −1.4e-10 (p = 1, 2, 4; amplitude 1e-3, h = 0.01) and 4.0 times smaller at h = 0.005; class L c₂ = −1.4741e-4 (amplitude 1e-3) at all slices.
Family T pilots (`pilot_L.py`, Y₀ = 2e-5, t_min = 6): A\*ₕ = 5.855e-05, 1.4626e-05, 3.655e-06 at h = 0.02, 0.01, 0.005 (ratios 4.0, 4.0); the slope over the window ΔA ∈ [1e-7, 1e-5] is 1.54 ± 0.08 at h = 0.01; the series
leaves the log law at |A − A\*ₕ| ≈ 2e-3 |A\*ₕ| (the floor); the own response at A\*ₕ (h = 0.01) is −0.056, −0.035, −0.024, −0.029 Y₀ at t = 6, 7, 8, 9, which sets t_min = 7. The windows, the grid and the bars above were set from these.

## Amendments after the design (reasons; no criterion or threshold moved)

- **A1.** `analyze` gained, after the runs, three printed diagnostics that no rule uses: the even and odd parts of Y(12; A, h) about A = 0, each side's slope alone, and diagnostic D (a fit with a
  shifted zero). It also gained the mutation `seed_pair` (the seed ratio paired 0.01 with 0.0025), declared here to fire G2; the design table did not list it.
- **A2.** The bisection of family T at h = 0.0025 ran in one process (37 runs, `summary.json`); that process was stopped after the bisection and the 34 series points ran on three processes
  (`tuned_part`, `tuned_finish`), to fit the time. The points are the same function of (h, A\*ₕ, q).
- **A3.** Declared sets that did not hold: `pstar_off` was declared to fire K4 and fires K4 and K5 (K5 reads A\*ₕ through the same `ev.pstar_of`). In `analyze`, `pstar_off` fires G5 (not declared), `cls_blind` fires nothing, as it changes only K7.
- `evolve.py check` was not run (E0 is a same-machine bit-for-bit check, #240); the reproduction is K1.

## Results

All numbers are from [evolve_classr_output.txt](evolve_classr_output.txt). Status: *numerical evidence* unless stated.

### Answer

- **c₂ of class R is zero to the truncation seed, falling by 4.000 per halving (G0 met).** Per unit amplitude the largest slice value (p = 1, 2, 4) is 1.73e-06, 4.32e-07, 1.08e-07 at h = 0.01, 0.005, 0.0025,
  which is 7.3e-07 of class L's |c₂| = 0.147413 at h = 0.0025.
- **No divergent lifetime to t = 30 for family R at h = 0.005 and 0.0025 (G1 met), with the seed falling by 4 per halving (G2 met):** every fate on the gated grid is +, the longest T_L is 14.46 and 16.63,
  and Y(12; 0, h)/Y(12; 0, h/2) = 3.984 and 4.003 (3.95 to 4.04 at A = ±1e-5). T_L at A = 0 is 12.28, 14.46, 16.63 for h = 0.01, 0.005, 0.0025: +2.17 per halving, ln 4/κ = 2.18.
- **But class R is c₂ = 0 only in the linearization.** About A = 0 the growth at t = 12 has an even part E = K A² with K = 4.33e3 (4.28e3 to 4.40e3 over A = 1e-4 to 1e-3, and over h = 0.01 to 0.0025): it does not fall with h.
  It overtakes the seed at A_x = 6.3e-4, 3.1e-4, 1.6e-4 (h = 0.01, 0.005, 0.0025). So the seed falls by 4 per halving only for |A| ≪ A_x; the gated amplitude 1e-3 is above A_x at every h
  (Y(12; 1e-3)/Y(12; 0) = 3.3, 10.4, 38 at h = 0.01, 0.005, 0.0025). No threshold appears because K A² has the sign of the seed (+), so nothing cancels it, not because the horizon sector is unexcited at A = 1e-3.
  The reading that K A² is a second-order c₂ (the pulse's flux through the horizon) is not tested here: no second-order c₂ was computed.
- **Family T (c₂ tuned): A\*ₕ is at second order and the slope is 1/κ within its stated fit error at h = 0.005 and 0.0025 (G4, G5, G6 met), but the error is large and not the same on the two sides.**
  c₂ = c₂ᴸ A with c₂ᴸ = −0.147413 (linear solver); A\*ₕ = 5.85541e-05, 1.46257e-05, 3.65521e-06, 9.13695e-07 (orders 2.001, 2.000, 2.000), i.e. c₂(A\*ₕ) = −1.35e-07 at h = 0.0025 cancels the seed.
  Primary joint slope 1.61955 ± 0.07831 (h = 0.005, +3.1 % of 1/κ = 1.57080) and 1.61296 ± 0.07797 (h = 0.0025, +2.7 %): within 2 OLS SE, inside the fit spreads [1.0793, 2.1750] and [1.0744, 2.1493], the two slopes differ by 0.0066.
  #217's mode family at c = −1 has 1.57170 ± 0.00218 and 1.57042 ± 0.00045: the standard error here is 170 times larger at h = 0.0025 and does not shrink with h.

### What disagrees or is open

- **The two sides of family T give different slopes** (primary window, each side alone): A < A\*ₕ 1.9480 ± 0.0340 and A > A\*ₕ 1.2911 ± 0.0277 at h = 0.005; 1.9413 ± 0.0313 and 1.2847 ± 0.0272 at h = 0.0025. They sit +24 % and −18 % from 1/κ and
  do not move with h; #217's mode family has its sides within 1 %. The joint slope is their compromise. The pattern is that of a zero of the mode amplitude displaced from the fate flip A\*ₕ: diagnostic D (not gated) fits T = c_side + s ln(1/|A − A\*ₕ − δ|) and
  gives δ = −1.85e-03 |A\*ₕ| at h = 0.005 and 0.0025 (−1.65e-3, −1.85e-3 at 0.02, 0.01) with slope 1.52861 ± 0.03566 and 1.52272 ± 0.03599 (−2.7 %, −3.1 % of 1/κ), rms residual 0.21, so the model is not exact. The offset is the same fraction of |A\*ₕ| at every h, which is why the
  error does not shrink: **the relative windows set from the h = 0.01 pilot keep the offset's weight fixed**, where #217's absolute windows move away from its floor as h falls (design weakness, reported, windows not changed). The cause of the offset (floor, pulse response, or a second seed) is not found.
- The gate G5 is met with a 5 % standard error; it supports "1/κ within about 5 %", not the 0.1 % of the mode family.
- `pstar_off`, `cls_blind` and the declared sets: see A3.
- The reproduction of #217's job at h = 0.02 differs from its stored A\*ₕ by 1.1e-07 (six digits; the raw summary by 3.4e-09), at h = 0.01 it is bit for bit (`repro/`); E0 not run.

### Checks

| id | result |
|---|---|
| K1 | A\*ₕ = −3.398728e-06 against the stored −3.39873e-06, relative 1.1e-07 (bar 1e-5) |
| K2 | `c2_from_slice` on class L, h = 0.0025, 0.00125 Richardson, against #248's table: 2.3e-08, 2.2e-08, 1.4e-08 (slices), 2.2e-08 (fit); bar 1e-6 |
| K3 | class L c₂/A = −1.47413041e-01 from the slices p = 1, 2, 4 (differ by 1.5e-11) and the horizon fit (2.0e-10) |
| K4, K5 | planted family T: A\* recovered 40/40, slope within 2.5 % 40/40 (mean error −5.2e-05, max 3.5e-03), 1/κ inside the spread 40/40; the √2 series rejected 40/40 |
| K6, K7 | planted family R: none in 40/40; a planted root: divergent in 40/40 and found by `ev.bisect` with T growing, 40/40 |
| mutations | `vterm_sign` K1; `fn_aT`, `fn_dirU` K2, K3; `fn_b` K3; `time_unit` K4, K5; `cls_fate_flip` K6; `cls_blind` K7; `pstar_off` K4, K5 (declared K4). In `analyze`: `time_unit` G5, `cls_fate_flip` G1, `seed_pair` G2, `pstar_off` G5; all exit 1 |

### Acceptance of #250

| criterion | verdict | numbers |
|---|---|---|
| class R: no divergent lifetime to t = 30 at h = 0.005 and 0.0025 | met on the gated grid (|A| ≤ 1e-3; extras A = −3e-3, +2e-3, +3e-3, +1e-2 at h = 0.005 also none) | T_L max 14.46, 16.63; all fates + |
| the seed falls by 4 per halving | met at A = 0, ±1e-5; **not** for |A| ≳ A_x(h) | 3.984, 4.003; K A² h-independent |
| c₂ = 0 shown to the seed before any lifetime is read | met (linear) | 1.73e-6, 4.32e-7, 1.08e-7 per unit A, ratios 4.000, 4.000 |
| tuned family: slope 1/κ within a stated fit error at two h | met with a 5 % error | +3.1 %, +2.7 %, SE 0.078; sides 1.95 / 1.29 |

### What this does not show

- Family R is one pulse (centre 3, width 0.5, + ray) and the grid has 11 gated points: a root between two neighbours with equal fates, or at another placement, is not excluded. Whether K A² and the seed always share a sign is not tested.
- c₂ is measured by the linear solver and the slice functional, on the linearized data. The nonlinear kernel's growth coefficient is read from Y; c₂ at second order is not computed.
- Family T is a nonlinear-code slope for one pulse family: it does not show that generic data approach the member (#217). Only c = −1, one corner, one potential, radial; nothing about polar modes.
- No claim here that the lifetime law's slope along family R is anything: there is no threshold, so no law.

### Recommended tasks

1. **c₂ at second order along class R.** *What:* the second-order horizon coefficient of the pulse (flux through the horizon) from the nonlinear kernel in the Kruskal chart through the horizon, or from the second-order linear problem. *Acceptance:* it equals K = 4.33e3 (Y(12) per A²) after the map from c₂ to Y(12) fixed by family T's c₂ᴸ and its Y(12) response; a wrong sign or a wrong ray fails. *Depends on:* #250, #248.
2. **A family where K A² and the seed have opposite signs.** *What:* the same scan with other pulse placements or a pulse of either sign of the seed's competitor; a root would sit at |A| ≈ A_x(h) ∝ h. *Acceptance:* the classifier finds a divergent lifetime exactly where the sign changes (K7's rule) or none for every placement.
3. **Family T with the offset removed.** *What:* windows in absolute |A − A\*ₕ| that move away from the floor as h falls (a longer series at h = 0.0025, T ≥ 8), or a series about the zero of the mode amplitude. *Acceptance:* the sides agree within 5 % and the joint slope has a standard error below 1 %.

## Reproduce

From this directory, `~/venv/bin/python` (numpy, scipy, sympy, mpmath, numba 0.68.1), `nice -n 10`, `OMP_NUM_THREADS=1`, at most four processes:

```
evolve_classr.py check [--only=K1,K2,..] [--mutate=NAME]      # 7 checks, about 70 s; NAME = vterm_sign|fn_aT|fn_dirU|fn_b|pstar_off|time_unit|cls_fate_flip|cls_blind
evolve_classr.py c2 --out=RAW/runs/c2.jsonl                    # 30 s
evolve_classr.py scanR --h=0.005 [--extras] --out=RAW/runs/scanR_h0.005.jsonl     # h = 0.0025: about 2.5 min
evolve_classr.py tuned --h=0.005 --out=RAW/runs/tuned_h0.005   # 2.5 min; h = 0.0025: bisection 330 s, then the 34 series points (about 8 min on three processes: tuned_part --part=i/3, then tuned_finish)
evolve_classr.py analyze --raw=RAW [--mutate=time_unit|cls_fate_flip|seed_pair|pstar_off|cls_blind]
```

`evolve_classr_output.txt` is `check`, `analyze` and the fired sets of the mutations of the runs of record (negative-mass-raw `I250-negative-mass-sprite1`).

## Coordinator's review (#250)

- **Scope.** The branch adds this note, `evolve_classr.py` and its output, and one pointer line under `linear.md`'s task 3.
  `evolve.py`, `linear.py` and `horizon_sector.py` are imported unchanged. The design was saved at 02:29 UTC, and the
  first run of record started at 02:32 (raw `dev/` holds the pilots before it). Runs at h = 0.0025 take 12 to 14 s each,
  because a run stops once its fate is read, so the run times are consistent with the logs.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `check` passes K1 to K7 in 161 s, with the stored verdicts.
  `check --mutate=fn_b` fires exactly K3, as declared. `analyze` on the stored runs gives the stored lines. Raw:
  `I250-negative-mass-sprite1/mac_review`.
- **Class R.** The acceptance as worded is met: no divergent lifetime to t = 30 at h = 0.005 and 0.0025, and the seed
  falls by 4 per halving. But c₂ = 0 holds only for the linearized data. The nonlinear family grows as K A² with
  K = 4.33e3, independent of h, and it overtakes the seed above A_x = 6.3e-4 to 1.6e-4, which halves with h. #232's
  amplitude 1e-3 is above A_x at every h. Reading K A² as a second-order c₂ is untested.
- **Tuned family.** The slope is 1/κ within its 5 % fit error at two h (+3.1 %, +2.7 %), with A*ₕ at second order. The
  error does not shrink with h, and the two sides disagree (+24 % and −18 % alone). A zero offset of −1.85e-3 |A*ₕ| fits,
  as a diagnostic that is not gated. #217's own family at c = −1, also in the horizon sector, reads 1/κ to 0.14 %, so
  the excess here is unexplained.
- **Mutation sets.** `pstar_off` fires K4 and K5 where K4 alone was declared. `seed_pair` was added after the design. Both
  are disclosed and do not change a verdict.
- **Status.** Every lifetime and slope is *numerical evidence*. That the class R family has no threshold is shown only
  for |A| below A_x(h) and for this placement.
