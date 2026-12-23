# Two more families for #217's lifetime slope at c = −1.5: a decayed pulse and the analytic mode (#240)

Code [evolve_families.py](evolve_families.py) (imports `evolve.py`, `evolve_potential.py`, `stability.py` and `../wormhole_evolution/dn.py`, all unchanged);
output of record [evolve_families_output.txt](evolve_families_output.txt), assembled from negative-mass-raw `I240-negative-mass-sprite2`.
Source: [evolution.md](evolution.md) (#217), [evolution_design.md](evolution_design.md), #212's master equation in [README.md](README.md) and `stability.py`.
Status words as in AGENTS.md. Every slope and A\*ₕ is *numerical evidence*; the gauge algebra of G1 is *checked symbolically*.

## Design (written before the runs of record)

The development runs that preceded this design are listed at its end. This section was saved as `DESIGN.md` in the raw folder before the first run of record.

### Scope

c = −1.5 only. #232 showed that #217's lifetime law at c = −1 is the horizon sector (growth at κ), and #212's master equation has no growing mode there, so
there is no analytic mode at c = −1 to build; #250 covers c = −1. Nothing here is run at c = −1.

### Question and the two families

Does #217's lifetime slope at c = −1.5 depend on the family? #217's mode family, member + A × δ̂ with δ̂ extracted from the code's own departure, gives 1/W
(2.02338 against 1/W = 2.02359 at h = 0.0025). The one-sided pulse read by a finder event gave 43 % below, because its first trapped cell lags the departure by
a delay that depends on A − A\*. Two families are added. Both are read like the mode family: **the departure of Y = δr − (ρR/√2) δφ on the diagonal, the first row
with |Y| ≥ Y₀ = 2·10⁻⁵, fate = sign of Y, T = t of that cell** (`evolve.evolve_dep`, no finder). The mode family at the same h is #217's stored jobs
(`I217-mac/runs/c-1.5_h*`, window |A − A\*| ∈ [1e-7, 1e-5], 15 fits, the primary slope joint), refitted here by `ev.fit_set`.

1. **Decayed pulse.** The one-sided Gaussian pulse in φ on a ray, the constraint solved for r (`ev.member_rays`, #40's family O), amplitude A.
   Three placements: **P1** (primary) the − ray, centre 1.5, width 0.3; **P2** the + ray, same; **P3** the − ray, centre 3, width 0.5 (#217's family O placement).
   - *"Decayed", and how it is measured.* A pulse of amplitude A\*ₕ = O(h²) carries its own response A\*ₕ g(t) on the diagonal; at A = A\*ₕ the mode is tuned away,
     so |Y(t; A\*ₕ)| / Y₀ on the diagonal is the pulse's own response (plus the floor's seed, which reaches 0.05 Y₀ only after t ≈ 10 in the development runs).
     The response is **decayed** when |Y(t; A\*ₕ)| ≤ 0.05 Y₀ for every t in [tmin, tmin + 2]. The departure is read only from t ≥ tmin (`evolve_dep(tmin=...)`),
     tmin = 5.0 (P1, P2), 6.0 (P3), and a fitted point needs T ≥ tmin + 1. Both are checked on every pulse job (D1 and FC, each can fail).
   - The fate is the sign of Y at the departure row, so it does not depend on any finder. Own response at A = A\*ₕ ± 10⁻⁵ is the same to O(10⁻⁵/A\*ₕ).
2. **Analytic mode.** #212's Y(ρ) at c = −1.5 on the whole static region ρ > ρ_h (no throat: ρ_h = 0.3396), the gauge transformation to data on the two rays in the
   kernel's gauge (δf = 0 on the rays), and data = member + A × δ̂ with δ̂ normalized to Y = 1 at the corner (so A is Y at the corner, as the mode family's).
   - Y(ρ): `stability.rhs_zeta` from the horizon (ingoing) and `stability.rhs_x` from ρ = 300 (decaying), joined at ρ_c = 1; W is the root of `stability.mismatch`
     near #212's W (DOP853, rtol 1e-13). It shares nothing with the extracted δ̂ of #217.
   - Gauge transformation (derived and checked in `evolve_families.py`, `ring`): in #212's gauge (δφ = 0, diagonal (t, ρ) metric, all ∝ e^{Wt}) δλ = L = (Y′ − A′Y/2A)/R′
     (t-ρ equation), δν′ = L′ − (2Y/R)′ + 2LA′/A (scalar equation: A R² φ₀′ = √2 A), δν = N from that with N(+∞) = 0. The gauge vector ξ^± = Ξ^±(x) e^{Wt} + (b(x⁺), a(x⁻))
     with ∂₊ξ⁻ = ∂₋ξ⁺ = (L − N) e^{Wt}/2 puts h₊₊ = h₋₋ = 0. Then δr = Y e^{Wt} + ξ^x A R′, δφ = ξ^x A φ₀′, δf = h₊₋/A. The free functions b, a are fixed by δf = 0 on each
     ray (a first-order linear ODE along the ray, RK4 on the grid h/2) with b(0) = a(0) = 0 and b′(0) = a′(0) = u, u from δf(corner) = 0 (a boost and two translations are the
     residual gauge; all are gauge, and Y is invariant under them). Ray data are the nodal values; the nonlinear constraint is violated at O(A²), as for the mode family.

### Planted cases and controls (each can fail), pass criteria fixed here

| id | what | pass criterion | mutation that must fire it |
|---|---|---|---|
| repro | `evolve.py job --c=-1.5 --h=0.01`, unchanged, against #217's stored job (the planted case of this run); `evolve.py check` and one mutation | A\*ₕ and all 91 points bit-identical; check as on the Mac except the E0 bar (see Development record) | `vterm_sign` fires E1, E4, E5, E7 |
| XI | the mode family at X = 16 (the rectangle of this note's runs) against the stored X = 50 job, h = 0.01 | A\*ₕ and all 91 points bit-identical: the diagonal cell's domain of dependence does not reach X | none (a mismatch is the failure) |
| G1 | the transformed #212 perturbation solves the linearized kernel equations r₊₋, f₊₋, φ₊₋, C₊₊, C₋₋ (with the member's V) about the member, with h₊₊ = h₋₋ = 0; the member solves them at order 0. sympy, c symbolic, a, b jets free, 3 random jets at c = −1.5, −0.3, −1.01, −2.2, 50 digits | max residual ≤ 1e-40 over 12 expressions | `L_sign`, `N_coef`, `xi_sign`, `S0_sign` |
| G2 | the constraint C₊₊ linearized about the member (δf = 0) along the + ray of the built data, C₋₋ along the − ray; second differences, h = 0.002 | ≤ 1e-4 relative to the largest term | the same four |
| G3 | the double-null code evolves the data as #212 says: the odd part of Y on the diagonal for A = ±1e-4 equals A e^{Wt} Y(ρ_c) for t ≤ 10 (h = 0.01) | max relative deviation ≤ 1e-3 | the four, and `W_off` |
| G4 | the root W of the mismatch equals #212's W; the two solutions join at ρ_c with the same Y′/Y | both ≤ 1e-9 relative | `W_off` (W 10 % off) |
| PP | planted pulse series: Y(t) = s [μ|A − A_c| + f_side] e^{Wt} + A g(t), g a damped oscillation, row quantization √2 h, μ ∈ [0.05, 0.10], two floors f, peak own response 0.08 to 0.3 Y₀ (the ranges of the development runs); through `ev.bisect`, `ev.series`, `ev.fit_set` with P1's windows and the tmin rule; 40 seeds | A\* recovered to 3e-14 in 40 of 40; primary slope within 2.5 % of 1/W in ≥ 36; within the 5 % comparison in ≥ 36 | `time_unit`, `pstar_off` |
| PX | the same with T scaled by √2 | rejected by the 5 % comparison in 40 of 40 | |
| PS | the same with the own response decaying six times slower (undecayed at tmin) | fails the 2.5 % slope rule in ≥ 20 of 40: the decay rule can fail | |
| PL | `ev.check_planted` (slope 1/W at c = −0.3 and −1.5, 40 seeds, the mode family's window), for the analytic family's fits | as #217's: 1/W inside the fit spread in ≥ 36, √2 rejected in 40 | `time_unit` (PL, PX), `pstar_off` (PL) |

Mutation targets were computed in the development runs `check_dev_*.log` before this table was written: `L_sign`, `N_coef`, `xi_sign`, `S0_sign` fire G1, G2, G3;
`W_off` fires G3, G4; `time_unit` fires PP, PL, PX; `pstar_off` fires PP, PL. **A control that fires on real data stops the work until its cause is known; no
threshold is loosened.**

### Grids, fits, windows (fixed here)

| item | value |
|---|---|
| member | c = −1.5, ρ_c = 1 (as #217), X = 16, N = X/h, Y₀ = 2e-5 |
| h | 0.02 (reported), 0.01, 0.005, 0.0025 (at least two are run; P2, P3: 0.01 and 0.005) |
| bisection | bracket ±1e-4 (analytic), ±3e-5 (pulse), hi − lo ≤ 1e-14, fate = sign of Y at the departure |
| series | A = A\* ∓ 10^−e; analytic e = 5 to 9 step 0.25 (as the mode family; below 1e-7 run, not fitted); pulse e = 4.75 to 7 step 0.125 |
| fit | T = c_side + s ln(1/|A − A\*|), common slope, one constant per side (`ev.fit_joint`); 5 windows × (joint, each side) = 15 fits; the fit spread is the envelope of s ± 2 SE |
| windows, analytic | #217's: [1e-7, 1e-5] primary, [3e-7, 1e-5], [1e-7, 3e-6], [3e-7, 3e-6], [1e-7, 1e-6] |
| windows, P1, P2 | in e: [5, 6] primary, [5.25, 6], [5, 5.75], [5.25, 5.75], [5, 5.5], i.e. |A − A\*| from 1e-6 to 1e-5 |
| windows, P3 | in e: [5.25, 6] primary, [5.5, 6], [5.25, 5.75], [5.5, 5.75], [5.25, 5.5] |
| why these pulse windows | above e = 5 the pulse's own response reads the departure before tmin (T = 1.8 to 2.0 at e = 4.5; at e = 4.8 and h = 0.01 one side reads 2.0); below e = 6 the two floors move the sides apart (T differs by 0.17 at e = 6.2 and 0.35 at e = 6.5, h = 0.005) |
| error bars | OLS SE, fit spread, difference of the two finest h; three different things, as #217 |
| time unit | T is t of the diagonal cell; the comparison with the mode family is in t |

The mode family's primary window is [1e-7, 1e-5] (its T runs from 1.4 to 10.7); the pulse's is [1e-6, 1e-5] (T 6.4 to 11.1 at h = 0.005): a mode amplitude μ|A − A\*| with
μ ≈ 0.085 for the pulse (T of the pulse is 5.0 above the mode family's at e = 5, h = 0.005 and 0.01), so the pulse's window is about 40 % shorter in ln|A − A\*|.

### Pass rules (the issue's acceptance, made exact)

| # | criterion | rule | where |
|---|---|---|---|
| 1 | each family has A\*ₕ at second order | successive orders log₂(A\*ₕ/A\*ₕ/₂) within [1.75, 2.25] over h = 0.02, 0.01, 0.005, 0.0025, for **P1** and for the **analytic** family; Richardson value reported | `analyze` FA8 |
| 2a | pulse slope within 5 % of the mode family's | P1's primary joint slope against the mode family's primary joint slope at the same h, h = 0.005 and 0.0025 (0.01 reported) | `analyze` FS[P1] |
| 2b | analytic slope within 1 % | the same, analytic family | `analyze` FS[AN] |
| 3 | √2 time-unit mutation fails the comparison | `analyze --mutate=time_unit` scales the family's T (not the mode family's) by √2; FS fails for P1 and the analytic family, exit 1 | `analyze --mutate=time_unit` |
| D1, FC | the pulse is decayed when read | |Y(t; A\*ₕ)|/Y₀ ≤ 0.05 on [tmin, tmin + 2]; no primary-window point with T < tmin + 1; every pulse job | `analyze` |

P2 and P3 are reported against rule 2a without being gated (a different placement is a different family; if they differ, that is the finding). A pass of rule 2
at two h with fit errors of 0.3 % (h = 0.005) and 0.14 % (0.0025) for the mode family is *numerical evidence* that the slope does not depend on these families. It does
not show that generic data approach the member.

### Development record (before this design)

Logs in `I240-negative-mass-sprite2/dev` (scripts `pilot_pulse.py`, `gauge_sym.py`, `an_dev.py`, `f3_dev.py`, `g2_dev.py`; `check_dev_*.log`).

- Reproduction (done first): `evolve.py job --c=-1.5 --h=0.01` gives A\*ₕ = −7.04113e-07 (lo −7.041130273137242e-07, hi −7.04113021492958e-07) and all 91 points equal to
  #217's stored job, in 162 s on this machine (the Mac: 42 s). `evolve.py check`: 9 of 10; **E0 fails: max |dG| = 2.5e-33 where the bar is exactly 0** (dead masks equal;
  x86 Linux, numba 0.68.1, against the Mac's bit-identity). Reported, not changed. `check --mutate=vterm_sign` fires E0, E1, E4, E5, E7 (declared E1, E4, E5, E7; E0 fails unmutated here).
- Pulse pilots (`pilot_pulse.py`, tmin = 0, bracket ±3e-5, series e = 4.5 to 8): P1 at h = 0.01, 0.005: A\*ₕ = 8.2286e-06, 2.0602e-06; own response at A\*ₕ peaks at 0.33 Y₀ (t = 2.3, sampled)
  and 0.083 Y₀ (t = 2.3), and is 0.049 / 0.012 Y₀ at t = 4, 0.034 at t = 5.1 and 0.02 at t = 6.2 (h = 0.01); P2 at h = 0.01: A\*ₕ = 1.611e-05, own response −0.89 Y₀ at t = 2.3, then a plateau of 0.08 rising
  to 0.2 Y₀ at t = 10 that does not decay (a shift of the member, as #217's D1; **P2 at h = 0.01 is expected to fail D1**, it scales with A\*ₕ); P3 (family O's placement) at h = 0.01: A\*ₕ = 9.507e-06,
  peak 0.28 Y₀ (t = 4.5), 0.038 at t = 5.7, 0.026 at t = 6.2, 0.013 at t = 7.9. tmin, the windows and the 0.05 bar above were set from these. The pilots at h = 0.0025 were still running when this design was saved.
- Analytic mode: `an_dev.py`, `gauge_sym.py`, `f3_dev.py`, `g2_dev.py`. First result: the kernel evolves the data as A e^{Wt} to 1.3e-4 (G3), G1's residuals are 3e-50, G2 4e-6;
  the fired sets of the mutations are the table above. No analytic-family A\*ₕ or slope had been computed at the time of this design.

## Amendments after the design (reasons; no criterion or threshold moved)

- **A1.** P1 at h = 0.02: A\*ₕ = 3.29e-05 lies outside the declared bracket ±3e-5 (the first job failed with "does not straddle", kept in `failed/`). Rerun with `--bracket=1e-4`.
- **A2.** P1 at h = 0.0025 with X = 16: the bisection reached A = 5.127e-07 with no departure before t = 22.6 (`failed/`); the design's "T up to 20.4" held for the analytic family, not for the pulse at this h. Rerun with
  `--X=26` (the extras P2 and P3 at h = 0.0025 also use X = 26). XI shows X does not change a job where it is large enough (h = 0.01).
- **A3.** Code changes after the design, none touching a check: the options `--bracket` and `--X`; `load()` skips directories that are not family jobs (the first analysis picked up the XI job as the analytic h = 0.01 job
  and took the failed jobs as P1's; both were moved out of `runs/` and the analysis rerun; the log of record is the rerun).
- P2 and P3 at h = 0.0025 were run as extras (the design lists 0.01 and 0.005).

## Results

All numbers are from `evolve_families_output.txt`. Status: *numerical evidence* unless stated.

### Code checks (`evolve_families.py check`, 9 of 9; each mutation fires exactly its declared set)

| id | result |
|---|---|
| G1 | residuals 3.2e-50 over 12 expressions (*checked symbolically*, 50 digits): the transformed #212 perturbation solves the linearized kernel system and h₊₊ = h₋₋ = 0 |
| G2 | 4.0e-06 (+ ray), 2.7e-07 (− ray), bar 1e-4 |
| G3 | the code evolves the analytic data as A e^{Wt} to 1.3e-04 (bar 1e-3), t ≤ 10 |
| G4 | W = 0.49417116749 (relative to #212's 9.2e-12); the two solutions join with Y′/Y mismatch 3.4e-12 |
| PP, PX, PS | planted pulse series: A\* recovered 40 of 40, slope within 2.5 % 40 of 40 (mean error −1.2e-2, max 2.1e-2), √2 rejected 40 of 40; the slow-decay control fails the 2.5 % rule in 21 of 40 |
| PL, PX (mode window) | 1/W inside the fit spread 40 of 40 at c = −0.3 and −1.5, √2 rejected 40 of 40 |
| mutations | `L_sign`, `N_coef`, `xi_sign`, `S0_sign`: G1, G2, G3; `W_off`: G3, G4; `time_unit`: PL, PP, PX; `pstar_off`: PL, PP (all equal to the declared sets, rc 1) |
| XI | the mode family at X = 16 equals the stored X = 50 job, A\*ₕ and 91 points, bit for bit |
| repro | `evolve.py job --c=-1.5 --h=0.01`: A\*ₕ and 91 points bit-identical to #217's. `evolve.py check` 9 of 10 (E0, below) |

### A\*ₕ and its order (rule 1: met for P1 and the analytic family)

| family | h = 0.02 | 0.01 | 0.005 | 0.0025 | orders | Richardson (order 2) |
|---|---|---|---|---|---|---|
| mode family (#217) | −2.85416e-06 | −7.04113e-07 | −1.77257e-07 | −4.52288e-08 | 2.019, 1.990, 1.971 | −1.2e-09 |
| analytic | −2.76048e-06 | −6.90234e-07 | −1.73017e-07 | −4.34315e-08 | 2.000, 1.996, 1.994 | −2.4e-10 |
| P1 | +3.29129e-05 | +8.22858e-06 | +2.06019e-06 | +5.16229e-07 | 2.000, 1.998, 1.997 | +1.6e-09 |
| P2 | | +1.68893e-05 | +4.23147e-06 | +1.06319e-06 | ratios 3.991, 3.980 | |
| P3 | | +9.50653e-06 | +2.38049e-06 | +5.96594e-07 | ratios 3.994, 3.990 | |

The analytic A\*ₕ differs from the mode family's by 3.3 % (h = 0.02) to 4.0 % (0.0025): both are second order and both extrapolate to zero.

### The lifetime slope against the mode family's (rules 2a and 2b)

Primary joint slope ± OLS SE; relative to the mode family's primary slope at the same h (in brackets). 1/W = 2.02359.

| family | h = 0.02 | 0.01 | 0.005 | 0.0025 |
|---|---|---|---|---|
| mode family (#217) | 2.07676 ± 0.03950 | 2.03377 ± 0.01579 | 2.02528 ± 0.00706 | 2.02338 ± 0.00291 |
| analytic | 2.06735 ± 0.03984 (−4.5e-3) | 2.02783 ± 0.01068 (−2.9e-3) | 2.02405 ± 0.00317 (−6.1e-4) | 2.02343 ± 0.00096 (+2.5e-5) |
| P1 | 2.09232 ± 0.04337 (+7.5e-3) | 2.05097 ± 0.01227 (+8.5e-3) | 2.04851 ± 0.00442 (+1.15e-2) | 2.04821 ± 0.00258 (+1.23e-2) |
| P2 | | 2.08168 ± 0.10950 (+2.4e-2) | 1.99672 ± 0.03125 (−1.4e-2) | 1.98863 ± 0.00971 (−1.7e-2) |
| P3 | | 2.04875 ± 0.02733 (+7.4e-3) | 2.03997 ± 0.00849 (+7.3e-3) | 2.03931 ± 0.00302 (+7.9e-3) |

- **Rule 2b (analytic, 1 %): met**, at h = 0.005 and 0.0025 (−0.06 %, +0.0025 %). The slope equals 1/W to 2.3e-4 and −7.8e-5. The mode that shares none of the extraction code gives the extracted mode's lifetime law.
- **Rule 2a (P1, 5 %): met**, at h = 0.005 and 0.0025 (+1.15 %, +1.23 %).
- **Rule 3 (√2): met.** `analyze --mutate=time_unit` fails FS[P1] (+43 %) and FS[AN] (+41 %), exit 1. `--mutate=pstar_off` fails FA8[AN].
- D1 and FC (the pulse is decayed when read): pass for P1 at h = 0.01, 0.005, 0.0025 (own response 0.035, 0.009, 0.002 Y₀ on [5, 7]); **D1 fails for P1 at h = 0.02 (0.138)** and for P2 at h = 0.01 (0.083, expected in the design); no clipped point anywhere.

### What disagrees or is open

- **P1 is 1.2 % above the mode family's slope and 1/W, and that is outside its own error at h = 0.0025.** The mode family's 2.02338 and 1/W = 2.02359 are both outside P1's fit spread [2.0280, 2.0736] at h = 0.0025 (and inside at h = 0.005, 0.01).
  The joint fits run from 2.040 to 2.065 and the side-alone fits from 2.022 to 2.069 (`p1_fits.log`), rising when the window's lower edge rises (|A − A\*| ≥ 3.2e-6: 2.065). The bias does not shrink from h = 0.005 to 0.0025 (+1.15 %, +1.23 %). Cause not found. The planted pulse series (PP) shows a floor bias of
  −1.2 % in the other direction, so the floor does not explain it.
- **Placement matters at about the 2 % level**: P2 (+ ray) is 1.4 % and 1.7 % below the mode family's slope at h = 0.005, 0.0025; P3 (family O's placement, read by Y) is 0.7 % to 0.8 % above, P1 1.2 % above. All three are within 5 %. The 43 % deficit of #217's family O is therefore the finder delay and not the pulse.
- **E0 of `evolve.py check` fails on this machine** (x86 Linux, numba 0.68.1): max |dG| = 2.5e-33 against the bar 0 (the Mac gave 0). Dead masks equal; E1 to E7, PL, PX pass. `check --mutate=vterm_sign` fires E0, E1, E4, E5, E7 (declared without E0). Not changed.
- The floor of the pulse series (|A − A\*| ≈ 2e-7 to 7e-7 at h ≤ 0.005) is the mode family's floor divided by the coupling μ ≈ 0.085; the analytic family's floors are 1.0e-8 (h = 0.0025), 1.8e-8, 3.2e-8, 5.6e-8 (0.005 to 0.02), as #217's.

### What this does not show

- A slope within 5 % (pulse) or 1 % (analytic) of the mode family's, at two h, for a family through the static member tests the growth rate in the nonlinear code. It does not show that generic data approach the member.
- Only c = −1.5, one corner (ρ_c = 1), one potential, three pulse placements. Nothing at c = −1 (#250) or c = −0.3.
- The analytic route fixes b(0) = a(0) = 0 and b′(0) = a′(0): other residual-gauge choices are the same physical mode and were not run.
- The cause of the floor (#239) and of P1's 1.2 % excess is not found.

## Reproduction

```
python evolve_families.py check [--mutate=NAME]        # about 20 s unmutated; 9 checks
python evolve_families.py job --family=analytic --h=0.005 --out=DIR              # 3 min; h = 0.0025: 11 min
python evolve_families.py job --family=pulse --pulse=P1 --h=0.005 --out=DIR      # 3 min; h = 0.0025 needs --X=26 (20 min); h = 0.02 needs --bracket=1e-4
python evolve_families.py analyze --raw=I240-negative-mass-sprite2/runs --mode=I217-mac/runs [--mutate=time_unit|pstar_off]
python evolve_families.py xi --mode=I217-mac/runs --out=DIR
```

Run from `notes/black_universe` with `~/venv/bin/python` (numpy, scipy, sympy, mpmath, numba 0.68.1), `nice -n 10`, one thread, at most four processes. The jobs of record took 15 s to 22 min each on this machine (four lanes).

## Coordinator's review (#240)

- **Scope.** c = −1.5 only, as ruled on the issue (#232: at c = −1 the law is the horizon sector, and #212 has no mode to
  build; #250 covers c = −1). The branch adds this note, `evolve_families.py` and its output, and a pointer at the end of
  `evolution.md`'s task 4; `evolve.py`, `evolve_potential.py`, `dn.py` and `stability.py` are unchanged. The design was saved
  at 22:46 UTC, before the runs of record. Amendments A1 to A3 (a bracket, X = 26 for P1 at h = 0.0025, a filter in `load()`)
  came after it and are disclosed; no criterion, window or bar moved.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `check` passes 9 of 9 in 50 s, with the stored verdicts.
  `check --mutate=W_off` fires exactly its declared G3 and G4. Raw: `I240-negative-mass-sprite2/mac_review`.
- **Reading.** The analytic family is the independent δ̂ that #217's task 4 asked for: it shares no code with the extraction,
  and its slope equals 1/W to 7.8e-5 at h = 0.0025. The decayed pulse P1 meets the 5 % bar (+1.15 %, +1.23 %), so #217's 43 %
  deficit was the finder's delay. P1's +1.2 % does not shrink with h and lies outside its own fit spread, and the placements
  scatter by about ±1.7 %. Both are below the bar and unexplained. #239's finding that the floor's second-order part depends on
  the family's extraction may bear on them.
- **E0 of `evolve.py check`** (bit-for-bit, bar exactly 0) fails on x86 Linux at 2.5e-33 and holds on aarch64. It is a
  same-machine check; its bar is not changed, and this note records where it holds.
- **Status.** Every slope and A*ₕ is numerical evidence; the gauge algebra G1 is checked symbolically.
