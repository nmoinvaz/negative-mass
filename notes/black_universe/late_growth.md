# Datum G of #258 at late times: the rate of Y(x = 0) in the (p, σ) chart of #232 (#279)

Code [late_growth.py](late_growth.py) (transfer, reader, checks, mutations; imports `horizon_sector.py`, `linear.py`, `full_slice.py`, `horizon_basis.py`, `remainder.py` unchanged), output of record [late_growth_output.txt](late_growth_output.txt),
assembled from negative-mass-raw `I279-negative-mass-sprite1`; the design is the first section and was saved as `DESIGN.md` before the first run of record. Sources: [full_slice.md](full_slice.md) (#258: datum G, c₂, class R, recommended task 3), [linear.md](linear.md) (#232: the (p, σ) chart, class R, the truncation seed),
[remainder.md](remainder.md) (#322: the model aV + b + d/V, Y_∞, f₀, the V-independent part), [evolve_classr.md](evolve_classr.md) (#250). Status words as in AGENTS.md: every number from the solver is *numerical evidence*. No sentence here says a result is new.

## Design (written before the runs of record)

This section was saved as `DESIGN.md` beside the raw folder before the first run of record. The development runs that preceded it are listed at its end; none is a result of record.

### Question

#258 built datum G (compact δφ and ∂_Nδφ on the slice V + U = 0 through S, support |s| ≤ 0.75, amplitude 1e-3), solved both constraints on the slice, and evolved it to V = 3 in the Kruskal chart of #248. Its c₂ = −6.653514770e-4
is the coefficient of V in the horizon values, Y_h = c₁ + c₂V. #232's solver (the (p, σ) chart) reaches t = 20. The task: put the evolved G on two null rays into the (p, σ) chart, evolve to t = 20 and read the rate of Y(x = 0, t).
Acceptance (issue): the rate equals κ = 2/π to 1e-3; a class R datum (one-sided, away from S) decays through the same path; each check has a `--mutate=` whose effect is computed before it is declared.
"G" below is #258's compact datum. #232's own pulse data ("data G" of `linear.md`) and #322's "class G" are different data and are not used.

### The transfer

**Chart map.** Both charts are conformally flat in a null pair, V = α e^{bp}, U = −Q(σ)/α, with b = √2κ = 0.900316, Q(σ) = sinh(b(σ* − σ))/sinh(bσ*), σ* = 16, α = 1. Then Π = −VU = e^{bp}Q(σ) = e^{2κx}, the product of #232,
and the map sends the Kruskal horizon U = 0 to σ = σ*, the future interior to σ > σ*, and V = e^{κv}. The corner of the (p, σ) rectangle, (p, σ) = (0, 0), is the point (V, U) = (1, −1) = the slice point s = 1 of V + U = 0 (Π = 1, ρ = 1).
α = 1 is the smallest α with the corner in the future of the slice (V + U ≥ 0), and 1/α = 1 is at or beyond the support of both data (G: 0.75; R: 1.0).

**The two rays.**

| ray | (p, σ) | Kruskal | data |
|---|---|---|---|
| A | p = 0, σ ∈ [0, σ*] | V = 1, U ∈ [−1, 0] | the evolved Kruskal solution of #258's right-half march (`full_slice.run_half`, `vmax` = 1) on the line V = 1, interpolated to the σ nodes |
| B | σ = 0, p ∈ [0, 14.2] | U = −1, V ∈ [1, 3.4·10⁵] | exactly zero: the point (V, −1) depends on the slice interval [1, V] (domain of dependence), where G and R vanish with all derivatives. T4 checks it on the Kruskal march to V = 3 |

The Kruskal march of #258 covers V ≤ 3, which is why ray B cannot carry non-zero data to V = 3.4·10⁵ (t = 20): compact data is chosen so that it need not. The only non-zero data of the evolution is ray A, the (p, σ) analogue of #232's class L (left ray).
The sliver of ray A beyond the horizon node (σ ∈ (σ*, σ_max], U ≤ 1.5·10⁻⁷) is extrapolated by the last six Kruskal nodes. It reaches only nodes with σ > σ*, since the cell scheme of `linear.py` takes node (i + 1) from nodes of σ-index ≤ i + 1;
the readouts (x ≥ −0.5 exterior, the horizon node) do not use it.

**The fields.** (δr, δF, δφ) of the Kruskal solver are (δr, δf, δφ) of the linear solver, node by node: the coordinate map p(V), σ(U) is a function of the background only, so the perturbation of f = F − ln V_p − ln U_σ is δF, and δr, δφ are scalars.
Not a gauge change: the Kruskal gauge (δF = δF_N = 0 on the slice, evolved δF ≠ 0 off it) is kept. T1 checks the background jets (ρ, e^{−f}, f_p, f_σ of `linear.bg` against the Kruskal jets under the map) at 12 points; T2 checks the map of the perturbation on an exact pure gauge solution
(Kruskal values at the Kruskal nodes, interpolated, against both the exact Kruskal gauge solution and `linear.gauge_solution` with ξ^p = ξ^V/V_p, η^σ = η^U/U_σ).

**Interpolation.** The σ nodes spacing in U is dU/dσ = 0.9 at σ = 0 and 10⁻⁶ near σ*, so the Kruskal line (spacing h in U) is over-sampled near the horizon and sampled at about the same rate far from it. Degree-5 Lagrange (six nodes), error ∝ h⁶, against the O(h²) of both marches.
The Kruskal step is the (p, σ) step: h_K = h_p = h_σ = h.

**Constraints on the rays (check T3).** On ray A (σ direction) and on ray B (p direction), `C = δr'' + f' δr' + r' δf' + (ε/2) φ'² δr + ε r φ' δφ'`, ε = −1, ' = ∂_σ or ∂_p, with the background jets of `linear.bg`; this is #261's C_VV, C_UU
rewritten in the null coordinate of the ray (r_pp + f_p r_p = V'²(r_VV + F_V r_V): the f-terms carry the coordinate change). 4th-order differences at the σ nodes nearest U = −0.9, −0.7, −0.5, −0.3, −0.2, −0.1, −0.05. The residual, relative to the largest of the five terms, must fall by 4 per halving of h.

**Observer and time.** x = 0 is Π = 1 (ρ = 1, R = √2), the nodes of `linear.Setup.observers`: m = p − √2x, σ = σ_of_m(m), Y by cubic Lagrange in σ through four nodes; t = (p + m)/√2 = √2p − x, so t = √2p at x = 0, and V = e^{κ(t + x)}.
P = 14.2, t_end = 20.08. Horizon values Y_h(p) = Y at the node σ = σ* (g = ρR/√2 = 0 there). **c₂ in the (p, σ) chart** is the coefficient of V = e^{bp} in the least-squares fit Y_h = c₁ + c₂V over p ∈ [0, 4] (V ≤ 36.6), the same functional as #258's E4 (the coefficient of V; #258's fit used V ≤ 3).

### The rate reader (fixed here, before the runs of record)

Primary model, on t ∈ [8, 20] (V from 1.6·10² to 3.4·10⁵): Y = a e^{λt} + b + d e^{−λt}, the three amplitudes by weighted linear least squares (weights 1/|Y|, relative errors), λ by a grid (0.2 … 1.2, step 0.05) and a bounded refinement of the residual (`rate_model`).
It carries the constant and the decaying term of #322 (Y_rem/R = aV + b + d/V). The error of the rate is the largest of: the spread of λ over the six windows [6, 20], [8, 20], [10, 20], [12, 20], [14, 20], [16, 20]; the difference to the two-amplitude model (a e^{λt} + b);
the change between the two finest h. Also reported: the log slope over [16, 20] (#232's reader, `linear.window_rate`) and local log slopes of width 2 at t = 9, 11, …, 19. **An error bar here is a spread over h, windows and models, not an enclosure.**
The acceptance is |λ − κ| ≤ 1e-3 (absolute, κ = 0.6366198), with error bar ≤ 1e-4.

The amplitude at fixed ρ is read with λ = κ fixed (a V + b + d/V, V = e^{κ(t + x)}, unweighted, t ∈ [8, 20]) at four observers x = −0.5, 0, 0.5, 1 (ρ = 0.7055, 1, 1.338, 1.708), and compared with #322's closed form 1 + Q(ρ) = Y_∞/Y_ref (`remainder.Q_pred`): a/(c₂R) = 1 + Q.
This is #322's result in the Kruskal chart; here it is a cross-check of the (p, σ) path with bar 2e-3 (#322's D1).

### Cases and controls (planted before real data)

| id | what | pass rule (written before the runs of record) | mutation that must fire it |
|---|---|---|---|
| T0a | #258's c₂ of G from `full_slice.py` unchanged, against `full_slice_output.txt` | the string `-6.653514770e-04` is in the file; relative difference ≤ 1e-9 | `quote` |
| T0b | one stored #232 run, `linear.py check --only=R3` unchanged (data G of #232, h = 0.01, 0.005, rate of Y(x = 0) over [16, 20]), against `linear_output.txt` | the verdict line is equal | none (a reproduction; `repro`) |
| T1 | the background in both charts, 12 points (horizon, interior) | ρ, e^{−f}, f_p, f_σ relative ≤ 1e-9 | `map_b` |
| T2 | planted pure gauge through the transfer, h = 0.005, 0.0025 | against the Kruskal exact values and against `linear.gauge_solution` (U ≤ −0.05) ≤ 1e-8 (relative to the field maximum, three fields) | `map_b`, `interp_lin`, `df_map`, `k_off` |
| T3 | constraint residual of the transferred G on ray A | every ratio per halving ≥ 3.5 and the last in [3.5, 4.5]; ≤ 1e-4 at h = 0.0025 (0.00125 when it is the third h) | `df_map`, `k_off`, `interp_lin` |
| T4 | ray B carries zero: Kruskal march of G and R to V = 3, line U = −1/α, h = 0.005, 0.0025 | max over the three fields ≤ 1e-13 | `corner_in` (α = 1.5: the line U = −2/3 is inside the support) |
| T5 | c₂ in the (p, σ) chart against #258's | raw at the finest h ≤ 1e-5 relative, Richardson of the two finest h ≤ 1e-6, raw errors fall by 4 per halving (same ratio rule) | `quote`, `no_rich`, `map_b`, `df_map`, `k_off`, `corner_in` |
| P1 | planted exact growing mode of #262 (Y = c₂VR, β = 2e-3, c₂ = 1e-3) through the same transfer (Kruskal march of its ray data from V = 0.05 to V = 1, transfer to ray A; ray B the exact data on U = −1), evolution and reader | max \|Y/Y_exact − 1\| over t ∈ [8, 20] ≤ 2e-5 at h = 0.0025 and falls by 4 per halving; c₂ of the horizon values the same (error vs 1e-3); reader rate − κ ≤ 1e-5 at the two finest h | `t_unit`, `map_b`, `df_map`, `k_off`, `corner_in` |
| P2 | planted pure gauge (Y = 0, amplitude 1e-3, ξ^V = V ψ(ln V/b), η^U a cubic in U) through the same path | numerical Y(x = 0) is truncation error: its coefficient a of e^{κt} (λ = κ fit) ≤ 1e-4 of G's at the finest h; a and max \|Y\| on [8, 20] fall by 4 per halving | `gauge_B` (ray B left zero), `map_b`, `df_map`, `k_off` |
| P3 | the decay rule of R2b on planted series (no solver): decaying + seed, constant − 1.5e-3 + decaying, constant 2e-6 against 1e-3 | first met, the other two not met | `b_off` |
| A1 | **acceptance 1**: G, rate of Y(x = 0) | \|λ − κ\| ≤ 1e-3 at the finest h and error bar ≤ 1e-4 | `t_unit` |
| A2 | G, a/(c₂R) at four ρ against 1 + Q(ρ) | ≤ 2e-3 at each | `map_b`, `corner_in` |
| R1 | class R: c₂ on the slice, and in the (p, σ) chart | slice \|c₂\| ≤ 1e-15; (p, σ) \|c₂ᴿ\| ≤ 1e-5 of G's at the finest h; falls by 4 per halving (the ratio rule) | `R_O1` (two-sided data away from S: c₂ = −3.18e-4) |
| R2a | class R: no growth. a (λ = κ, unweighted) of Y(x = 0) | ≤ 1e-4 of G's at the finest h; falls by at least 3.5 per halving (no upper bound; see the development record) | `R_O1` |
| R2b | **acceptance 2 as worded**: class R decays. No growth (the R2a bound at the finest h) and the constant b of Y(x = 0) = a e^{κt} + b + d e^{−κt} on [8, 20] of the Richardson series of the two finest h | \|b\| ≤ 1e-3 of max \|Y\| over t ∈ [8, 12]. If not met the script prints NOT MET, exits 3 (not 1), and the report says "not met as worded" with b and its profile against #322's f₀ | not a control: P3 shows the decay rule can pass and fail; `b_off` flips its verdict |

Second-order falls need not be exactly 4 at coarse h (T3, R1, R2a were pre-asymptotic in the development runs); the ratio rule above is the one that the issue's wording ("falls by 4 per halving") needs, with the last ratio in [3.5, 4.5] where the issue says 4.
**A control that fires on real data stops the work until its cause is known; no threshold is loosened.**

**Also run and reported, not gated:** O1, #258's two-sided datum supported away from S (|s| ∈ [0.6, 1.0] on both sides, c₂ = −3.18e-4 on the slice): c₂ and rate through the same path, h = 0.01 … 0.00125 (it is the data of `R_O1`).

### Grids, runs and the number of record

| item | value |
|---|---|
| member | c = −1, κ = 2/π, ρ_c = 1, σ* = 16, P = 14.2, observers x = −0.5, 0, 0.5, 1 |
| h (= h_K = h_p = h_σ) | 0.01 (reported), 0.005, 0.0025, **0.00125**; the numbers of record (rate, c₂, amplitudes) are read at the two finest, 0.0025 and 0.00125, with the change between them stated and Richardson (4f(h/2) − f(h))/3 where a Richardson value is quoted |
| cost | one march: 2.5 s (h = 0.01), 10 s (0.005), 40 s (0.0025), 146 s (0.00125) on this machine, 140 MB; the Kruskal march of the transfer 1 to 2 s |
| pilot of the hardest case | G to t = 20 at h = 0.00125 under `timeout 1200`, stop condition: more than 1200 s, or a horizon-fit residual that does not fall; it ran 145.8 s of march and 1.8 s of data transfer (development record). No run of record passes 20 minutes |
| processes | at most 4, `nice -n 10`, `OMP_NUM_THREADS=1` |
| mutations | each run at h = 0.005, 0.0025, 0.00125 (`--hs=`); cases the mutation does not touch are taken from the cache of record |
| reproductions | T0a, T0b (`repro`), unchanged scripts, before `check` |
| exit codes of `check` | 0 all controls and gated checks pass and class R decays; 1 a control or gated check fails; 3 all controls pass and the class R decay is not met as worded |

### Mutations (effects computed in development runs before they were declared)

Each mutation is a flag of `late_growth.py`; the fired set is the set of checks that print `[FAIL]` at h = 0.005, 0.0025, 0.00125. Declared from the development run of the same code; the target check of each is in its set.

| name | change | declared fired set | effect in the development run |
|---|---|---|---|
| `map_b` | V = α e^{1.01 b p}: the map and the c₂ read use a b 1 % off | T1 T2 T5 A2 P1 P2 | T1 worst relative difference 0.12 (bar 1e-9); T5 Richardson 0.035; P1 Y error 4.7e-2 at every h; A2 3.3e-3 |
| `df_map` | δf := 0 on ray A | T2 T3 T5 P1 P2 R1 R2a | T2 1.0; T3 0.30 with ratio 1.00; T5 0.13; P2 \|a\| 4.3e-5 (17 % of G's) |
| `interp_lin` | degree-1 interpolation to the σ nodes | T2 T3 R1 R2a | T2 2.8e-5; T3 residual 1.4 to 2.0; R1, R2a ratios 2.0 |
| `k_off` | ray A shifted by one σ node | T2 T3 T5 P1 P2 R1 R2a | T2 1.0; T3 5.3e-3 (ratio 2.0); T5 3.4e-4; P1 c₂ error 1.06; R1 relative to G 1.2e-3 |
| `corner_in` | α = 1.5: ray B at U = −2/3, inside the support, still taken as zero | T4 T5 A2 P1 R1 R2a | T4 6e-5 (G) and 3e-3 (R) against 1e-13; T5 0.053; A2 4.6e-2 |
| `t_unit` | the reader's t scaled by √2 | A1 P1 | A1 rate 0.4502 against κ = 0.6366; P1 rate − κ = 0.1865 |
| `gauge_B` | planted gauge: ray B left zero (not the gauge's values) | P2 | \|a\| 5.3e-5 (21 % of G's) at every h |
| `R_O1` | the "class R" run is #258's two-sided datum O1 (support ±0.8, away from S) | R1 R2a | c₂ = −3.18e-4 at every h (0.48 of G's); a = 1.2e-4 |
| `no_rich` | Richardson replaced by the finer h | T5 | relative error 1.5e-6 against the bar 1e-6 |
| `b_off` | the decay rule ignores b | P3 | the constant series are "met" (ratio 0) |
| `quote` | the quoted c₂ of #258 changed by 0.1 % | T0a T5 | relative difference 1.0e-3 |

`R2b` is a result, not a control: its verdict is not in any fired set. Not covered by a mutation: T0b (a comparison of two lines of text; it fails if the line differs).

### Development record (before this design; none of these is a result of record)

Raw `dev/`. The pilots ran the code of this script at h = 0.01 … 0.00125 for G, R, O1, the planted mode and the planted gauge and the checks of this section on that cache; the bars above were written after seeing them and leave a margin of 2.5 or more over them
(G: rate − κ = 3.5e-6, 1.2e-6, 6.6e-7, 5.2e-7 at h = 0.01 … 0.00125; c₂ relative error 9.6e-5, 2.4e-5, 6.1e-6, 1.5e-6; T3 residual 9.0e-4, 1.4e-4, 1.6e-5, 4.1e-6; class R: Y(x = 0) at t = 8 … 20 constant near −1.5e-3 with a seed growth that falls with h). Changes made to the script after the first pilots and before this design was saved:

- **T0a** quoted the number with a one-digit exponent; the file prints `-6.653514770e-04`. Fixed.
- **P3** first planted a decaying series at rate 0.5, which is not in the reader's basis (e^{−κt}); b leaked 4e-2 into the rule. The planted decay is now e^{−κt} and the rule is unchanged.
- **R2a** first required the last ratio of |a| per halving in [3.5, 4.5]; the pilot gave 4.73, 5.10, 4.87 (while c₂ᴿ of R1, which the issue's wording is about, gave 4.66, 4.83, 4.00). a is the e^{κt} coefficient of a window fit of data that contain a constant of 1.5e-3: at h = 0.00125 the c₂ seed times R(1 + Q) is −9.7e-10 against a = −7.1e-10, so the rest (+2.5e-10) is leakage from the model and other seeds, which does not fall as h². R2a is a bound from above: ratios ≥ 3.5 each, with no upper bound, and ≤ 1e-4 of G's at the finest h. R1 keeps the two-sided rule.
- **R2b** first read only the constant b; with `R_O1` the growth of O1 made b small against max |Y| and the rule "met". It now also requires the R2a bound.
- **`b_off` and `quote`** were added to cover P3 and T0a, after the first development mutation runs (`map_b`, `df_map`, `t_unit`); their effects were computed before the design table was written.
- The ratio rule of T3, T5, R1, P1, P2 needs h = 0.00125 as the last pair: pre-asymptotic ratios 6.6, 8.3 (T3), 4.7, 4.8 (R1) occur at h ≥ 0.0025 (each ratio ≥ 3.5; the last in [3.5, 4.5]).

After the design was saved, two reporting-only edits: `DECLARED` (the fired sets of the table above, used by `mutations`) and the class R window lines of `table` (b over the six windows, the two-amplitude b, \|Y(20)\|/\|Y(8)\|, raw Y(20) at each h). No rule, bar or check changed; `check` of record run again after them gives an identical log. The saved `DESIGN.md` differs from this section in two places, both in this record: the pilot rate − κ values (corrected here from a misquote) and this paragraph.

## Answer

**G grows at κ in the (p, σ) chart to t = 20, and a one-sided datum away from S keeps a constant instead of decaying.** All numbers are *numerical evidence*; the output of record is [late_growth_output.txt](late_growth_output.txt).

- **Rate.** Y(x = 0, t) of G, t ∈ [8, 20] (V = e^{κt} from 1.6·10² to 3.4·10⁵), model a e^{λt} + b + d e^{−λt}: λ = 0.6366204 (h = 0.0025) and 0.6366203 (h = 0.00125) against κ = 0.6366198, a difference of +5.2e-7 at the finest h (bar 1e-3).
  The error bar is 1.9e-6 (window spread 1.9e-6, model spread 1.4e-6, change between the two h 1.4e-7), a spread over windows, models and h, not an enclosure. The log slope over [16, 20] is 0.6366200; local slopes of width 2 are 0.63659 at t = 9 and 0.63662 from t = 11 on.
- **The transfer works.** c₂ read in the (p, σ) chart equals #258's −6.653514770e-4 to 1.5e-6 relative (raw, h = 0.00125; errors fall by 4.0 per halving) and to 3.4e-9 after Richardson of the two finest h. The constraint residual on ray A falls by 4.01 at the last halving. The planted exact mode of #262 returns the rate to 5.4e-8 and its amplitude to 9.5e-7.
- **The late profile is #322's.** Y = a V + b + d/V at four fixed ρ (0.7055, 1, 1.338, 1.708) gives a/(c₂R) = 1 + Q(ρ) = Y_∞/Y_ref to 2.1e-7, 1.4e-7, 7.8e-8, 3.6e-8, to V = 3.4·10⁵ (#322: to 4.3e-4, V ≤ 24, in the Kruskal chart).
- **Class R, as worded: not met.** c₂ is 0 on the slice and the horizon fit in the (p, σ) chart is a truncation seed (|c₂| = 2.6e-9 at h = 0.00125, 3.8e-6 of G's, ratios 4.66, 4.83, 4.00). The e^{κt} coefficient is a seed (|a|/|a_G| = 2.8e-6 at h = 0.00125, raw; +2.1e-10, 8e-7 of G's, after Richardson).
  But Y(x = 0, t) does not decay. After Richardson of the two finest h it is −1.603e-3, −1.532e-3, −1.492e-3, −1.465e-3 at t = 8, 12, 16, 20, a constant b = −1.510e-3 (−1.523e-3 … −1.476e-3 over the windows [6, 20] … [16, 20]) with |Y(20)|/|Y(8)| = 0.914. Its profile is #322's f₀: b/f₀(ρ) = −1.363e-3, −1.359e-3, −1.358e-3, −1.357e-3 at the four ρ, a spread of 4.6e-3 relative.
  #322 found a V-independent part for #248's class R to V = 24; #258's datum R, a different datum, shows a constant to V = 3.4·10⁵ with the same profile f₀. Whether the 3 % drift of |Y| from t = 8 to 20 is a slow decay or the residual of the Richardson series (a = +2.1e-10, which is 4.6 % of b at t = 20) was not separated.

```
 U
 ↑
 0  ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─ ─  H⁺ (U = 0 = sigma*, the horizon node, Y_h = c₁ + c₂V)
 │                │
 │                │  ray A: V = 1, p = 0, sigma = 0 … 16: the evolved Kruskal solution of G (class R: of R)
 │                │
−1  ─ ─ ─ ─ ─ ─ ─ ● ═══════════════════════►  ray B: U = −1, sigma = 0, p = 0 … 14.2 (V = 1 … 3.4·10⁵): zero data
 │          corner (V, U) = (1, −1) = (p, sigma) = (0, 0) = the slice point s = 1 of V + U = 0
 └────────────────┴─────────────────────────► V      observer x = 0: Pi = 1, t = √2 p
                  1
```

## Acceptance of the issue

| acceptance | result |
|---|---|
| rate of Y(x = 0, t) equals κ = 2/π to 1e-3 | met: +5.2e-7 (h = 0.00125), +6.6e-7 (h = 0.0025); error bar 1.9e-6 (A1) |
| a class R datum (one-sided, away from S) decays through the same path | **not met as worded**: no e^{κt} growth (R2a), but a constant b = −1.510e-3 at x = 0 (\|Y(20)\| = 0.97 \|b\|); b ∝ f₀(ρ) (R2b) |
| each check has a `--mutate=` whose effect is computed before it is declared | 11 mutations, effects computed in development runs and declared in the design, 11 of 11 fired sets equal the declared ones; every check has one except T0b (a comparison of two text lines) |

## Checks

13 of 13 controls and gated checks pass in the run of record (`check`, exit 3: the class R decay is the one result not met). 2 reproductions pass.

| id | what | result |
|---|---|---|
| T0a | #258's c₂ of G, `full_slice.py` unchanged | −6.653514770e-04 (relative difference 1.3e-11 from the quoted value; right start the same) |
| T0b | `linear.py check --only=R3` unchanged against `linear_output.txt` (data G of #232) | the verdict line is equal (0.636627 against κ; 15 s) |
| T1 | the member in both charts at 12 points | worst relative differences 1.5e-15 (ρ), 1.1e-14 (e^{−f}), 2.1e-13 (f_p), 2.0e-13 (f_σ) |
| T2 | planted pure gauge through the transfer | 5.8e-10, 5.7e-11 (h = 0.005); 1.0e-11, 9.0e-13 (h = 0.0025); against the Kruskal exact values and `linear.gauge_solution` |
| T3 | constraint residual of G on ray A (h = 0.01 … 0.00125) | 9.0e-4, 1.4e-4, 1.6e-5, 4.1e-6; ratios 6.60, 8.35, 4.01. The exact mode: 1.4e-4, 4.5e-5, 1.1e-5, 2.9e-6. Ray B of G: 0 |
| T4 | ray B carries zero (Kruskal march to V = 3, line U = −1) | 3.4e-16 (G), 1.6e-17 (R) at both h |
| T5 | c₂ of G in the (p, σ) chart against #258's | relative errors 9.6e-5, 2.4e-5, 6.1e-6, 1.5e-6, ratios 3.96, 3.99, 3.99; Richardson (0.0025, 0.00125) −6.653514747e-04, 3.4e-9 |
| A1 | rate of G, bar 1e-3 | +5.2e-7, error bar 1.9e-6 |
| A2 | late profile at four ρ | 2.1e-7, 1.4e-7, 7.8e-8, 3.6e-8 (bar 2e-3) |
| P1 | planted exact growing mode of #262 | Y error 6.1e-5, 1.5e-5, 3.8e-6, 9.5e-7 (ratios 4.00); c₂ error 1.1e-4 … 1.7e-6 (4.00); rate − κ = 3.1e-6, 7.6e-7, 2.0e-7, 5.4e-8 |
| P2 | planted pure gauge (Y = 0) | \|a\| = 6.3e-10, 1.6e-10, 3.9e-11, 9.8e-12 (ratios 4.00), 2.5e-6 of G's at h = 0.0025; max \|Y\| on [8, 20] 2.2e-4 … 3.4e-6 |
| P3 | the decay rule on planted series | b = 0 met (1e-15); −1.5e-3 not met (1.00); 2e-6 not met (0.24) |
| R1 | class R: c₂ | slice 0; (p, σ) \|c₂\| = 2.3e-7, 4.9e-8, 1.0e-8, 2.6e-9 (ratios 4.66, 4.83, 4.00), 3.8e-6 of G's at h = 0.00125 |
| R2a | class R: no e^{κt} growth | \|a\| = 8.4e-8, 1.8e-8, 3.5e-9, 7.1e-10 (ratios 4.73, 5.10, 4.87), 2.8e-6 of G's |
| R2b | class R decays as worded | NOT MET: b = −1.510e-3, \|b\|/max\|Y\| = 0.94 |

O1, #258's two-sided datum away from S (not gated): c₂ = −3.182495047e-4 at h = 0.00125 against the slice value −3.182496326e-4 (4.0e-7), rate 0.63662025 (+4.8e-7). The dependence on h of the rates:

| h | G rate − κ | exact mode rate − κ | O1 rate − κ |
|---|---|---|---|
| 0.01 | +3.50e-6 | +3.07e-6 | +3.27e-6 |
| 0.005 | +1.23e-6 | +7.60e-7 | +1.14e-6 |
| 0.0025 | +6.60e-7 | +1.98e-7 | +6.10e-7 |
| 0.00125 | +5.18e-7 | +5.42e-8 | +4.77e-7 |

The exact mode's error falls by 4 per halving. G's falls more slowly (−65 %, −46 %, −22 % per halving of the rate − κ) to a level of 5e-7, set by the reader's window and model spread (1.9e-6), not by h.
**What is shared.** T3, T5 and A2 use the Kruskal march of #258 (`full_slice.py`, `horizon_sector._cellK`) for the data and the cell of `linear.py` for the evolution; the two cells have the same B-matrices (`coefK` against `coef`) and both share the background potential and the lnE table (`KChart` reuses `linear.Chart`). T1 is the only check of the map between the charts that
does not use an evolution. The planted mode and gauge enter only through exact formulas (#302's ξ-line ODE, `gaugeK`); the closed form 1 + Q of A2 is #322's and shares nothing with the march. The (p, σ) solver and the Kruskal solver are both from #232/#248, not independent codes.

## Cost

| run | wall |
|---|---|
| pilot of the hardest case, G to t = 20 at h = 0.00125 (`timeout 1200`) | 145.8 s march, 1.8 s of data transfer |
| runs of record, h = 0.01, 0.005, 0.0025, 0.00125 | 2.6 s, 9.7 s, 37.3 s, 142.7 s (G); the other cases the same to 2 s |
| `check` on the cache | 27 s (T2, T4 run Kruskal marches; the log is the same on a second run) |
| `warm`, one case, four h | about 200 s |
| the 11 mutations | about 13 min for each of the four that touch every case (two at a time) |

No run came near 20 minutes.

## Mutations

11 of 11 fired sets equal the declared ones (`late_growth_output.txt`, `mutations`). The effects are in the design table above and equal the development values (the runs of record are the same code on the same cache of unaffected cases).
Every check has at least one mutation that fires it except T0b. R2b is not in any fired set: it is a result, and its rule is exercised by P3 (`b_off` fires P3 and flips R2b to MET). `R_O1` fires R1 and R2a: with #258's two-sided datum in the class R slot, c₂ = −3.18e-4 and a = 1.2e-4 (0.48 of G's).

## What failed or disagrees

- **Acceptance 2 as worded is not met** (R2b). Not reinterpreted: the e^{κt} growth of class R is a truncation seed that falls with h, and what remains is a constant.
- **Pre-asymptotic ratios.** T3 (6.60, 8.35), R1 (4.66, 4.83) and R2a (4.73, 5.10, 4.87) are not 4.0 until h = 0.00125 (T3, R1) or not at all (R2a, which is a window fit of a signal with a constant). The rules were written for this (design); R2a's was changed after the first pilot and before any run of record, with the reason in the development record.
- **#232's decay is not reproduced.** #232's combination of three pulses with c₁ = c₂ = 0 decays at −0.1768 over [10, 14] at x = 0 (`linear.md` L3b; open in #322). Here class R, which also has c₁ = c₂ = 0, keeps b = −1.5e-3. The data differ (#232 cancels Y_h at p = 0 and 2 for Gaussian pulses on the left ray; here the datum is one-sided away from S on the slice); no test of whether the two are the same sector was made.
- **The 1e-3 bar of the rate is loose against the result** (5.2e-7), so the rate does not discriminate κ from a rate off by 1e-4. The planted mode shows the reader returns κ to 5e-8 at h = 0.00125.
- The bars of the design were written after pilots of the same code (development record), with a margin of 2.5 or more.

## What this does not show

- Whether class R's constant decays later than t = 20 (V = 3.4·10⁵): the 3 % drift of |Y| is not separated from the Richardson residual.
- That the (p, σ) data of G are independent of #258's: the Kruskal march is #258's. The evolution after the corner is #232's solver on #258's ray data.
- Other data. G is one datum; R and O1 are one one-sided and one two-sided datum. The rate κ and the profile Y_∞ are those of any datum with c₂ ≠ 0 (#322); the constant of class R is one datum's.
- The rate at x ≠ 0 was not read (the profile a/(c₂R) at four ρ was).
- Nonlinear fate; other members.
- Literature: none was read for this note. No sentence here says a result is new.

## Recommended tasks

1. **Where the constant of class R comes from.** *What:* y₁ of #322 (the V-independent coefficient, profile f₀) from the slice data of #258's R, and its relation to b = −1.510e-3 here. *Why:* b/f₀ is the same at four ρ, so the constant is the y₁f₀ term; the value of y₁ from the data would close it. *Acceptance:* y₁ from the slice equals b/f₀(ρ)·(R-factor) to 1e-3; a wrong f₀ fails. *Depends on:* #335, #279. 2026-12-24: #335 reads y₁ˢ = 0 from #258's R against b/f₀ = −1.36e-3 (not met, decided); see static_amplitude.md.
2. **A c₂ = 0 datum that is not one-sided.** *What:* the combination of G-type two-sided data with c₁ = c₂ = 0 (as #232's L3b) through the same path to t = 20. *Why:* #232's combination decays, class R here keeps a constant; two data of the same sector disagree. *Acceptance:* the constant b of the combination with its error at two h, planted constant and planted decay recovered by the same reader. *Depends on:* #279, #232.
3. **A longer run.** *What:* class R to t = 40 (V = 10¹¹) at h = 0.005, 0.0025, with the seed removed by Richardson of the same h pair. *Why:* separates a slow decay from the Richardson residual. *Acceptance:* b over [20, 40] with its error against the constant of this note. *Depends on:* #279. The truncation seed grows as e^{κt}: at t = 40 it is 10⁵ times larger than at t = 20 and the Richardson residual has to be below 1e-9 of it.

## Reproduce

From this directory, with the environment of the other scripts (numpy, scipy, numba, sympy, mpmath), one thread:

```
late_growth.py repro                                                                    # T0a, T0b: 20 s
late_growth.py warm --cache=DIR [--items=G,R,O1,mode,gauge] [--hs=0.01,0.005,0.0025,0.00125]   # about 200 s per case at four h, DIR 8 MB
late_growth.py check --cache=DIR [--only=T0,T1,T2,T3,T4,T5,A1,A2,P1,P2,P3,R1,R2a,R2b] [--hs=...] [--mutate=map_b|df_map|interp_lin|k_off|corner_in|t_unit|gauge_B|R_O1|no_rich|b_off|quote]
late_growth.py table --cache=DIR
late_growth.py mutations DIR PREFIX                                                     # fired sets of DIR/PREFIX<name>.log against the declared ones
```

`--only=T0` selects T0a. `late_growth_output.txt` is `repro`, `check`, `table` and `mutations` of the runs of record (negative-mass-raw `I279-negative-mass-sprite1/runs`, cache `cache/`), in that order, with the exit codes of the 11 mutated runs. The mutated runs use `--hs=0.005,0.0025,0.00125` and the cached cases the mutation does not touch.
`check` exits 0 when all controls pass and class R decays, 1 when a control or gated check fails, 3 when only the class R decay is not met as worded.

## Coordinator's review (#279)

Read: the saved design (`DESIGN.md` in raw, saved before the first `warm`), the development record, the answer and the diff. The
files are those the task names.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, numba 0.68.1, one thread each, `nice -n 10`), from a fresh
cache, into raw `I279-negative-mass-sprite1/mac_review` (`run_review.sh` there runs it): `warm` of the five items at the four h
(5 processes, 3 min 46 s wall), then `check` and `check --hs=0.005,0.0025,0.00125 --mutate=t_unit`.

- `check`: 13 pass and R2b NOT MET, exit 3, as on the sprite. The lines of A1 (rate 0.6366203, |rate − κ| = 5.182e-7), A2,
  P1, P2, R1, R2a and R2b (b = −1.5100e-3) are equal character for character. T1, T3, T4, T5 and P3 differ in the last printed
  digit or at the roundoff floor (T3 4.081e-6 against 4.082e-6; T5's Richardson 3.403e-9 against 3.404e-9; T1, T4, P3 at
  1e-12 to 1e-17).
- `t_unit` fails A1 (rate 0.450) and P1, the declared set.

Remarks.
- R2a's ratio rule lost its upper bound after the first pilot (development record). The "no growth" verdict rests on the size
  bar (|a| ≤ 1e-4 of G's at the finest h; 2.8e-6), not on the ratio, and R1 keeps the two-sided rule. Accepted as disclosed.
- A2 reproduces #322's late profile to 2e-7 here, against 4.3e-4 in #322. The window (V to 3.4·10⁵ against 24) and the explicit
  b and d terms make the difference; it is the same result.
- Class R's constant is the V-independent part #322 found for #248's class R, with the same profile f₀. Where its size comes
  from is #335's question, now with this datum added. Whether it decays after t = 20 is not shown.

Status: *numerical evidence*. Acceptance 1 met, acceptance 2 not met as worded, acceptance 3 met.
