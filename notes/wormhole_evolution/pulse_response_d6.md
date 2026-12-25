# The linear throat response to #255's pulses at D = 6, and the speed #325 measured (#351)

Driver: [pulse_response_d6.py](pulse_response_d6.py) (imports `pulse_response.py` (#289) and through it `ellis_spectrum.py` (#272's `Evo`) and `dn.py` unchanged). Output of record: [pulse_response_d6_output.txt](pulse_response_d6_output.txt).
Raw output: negative-mass-raw `I351-negative-mass-sprite1` (README, `DESIGN.md`, `cache/` with the matched slice data, `logs/`, `logs/mut/`, `dev/`).
Status words as in AGENTS.md: every number is *numerical evidence* unless marked *checked symbolically*. No sentence here says a result is new.
Units: throat radius a = 1, t the proper time of the static wormhole, 8πG = 1, n = D − 2 = 4.

## Design (written before the runs of record; copy in the raw folder as DESIGN.md)

**Order of work, stated honestly.** The driver, the symbolic check at n = 4, the slice data, the planted cases, the D = 5 control and one development pass of the mutations came first (`dev/` in the raw folder).
The development pass was read. It changed five things before this section was saved, all listed here; none touches a bar of the issue's acceptance.
No sourced response of the pulses at D = 6 (a ṙ or a ρ of the record) was read: the development run of the record stage was made only under `--mutate=no_projection`, whose numbers are the growing mode's.
One number of the real data was seen: the planted check PL-tuned6 printed A_lin* = 0.79604 B² (one linear h).

1. **Slice data at D = 6.** `match` stopped at #289's cap of 16 iterations with a residual of the χ data of 7.3e-6 (bar 1e-6). The cap is 30 at D = 6 (residual 3.7e-7 at h = 0.01); it stays 16 at D = 5.
2. **PL-sep's pass rule.** The first draft asked for 1e-3 on the raw error of Y(t, 0) at h ≤ 0.01. The raw errors are 3.6e-2 and 9.0e-3 (order 1.98: the truncation of the operator on a mode that grows as l). The rule is now the observed order in [1.8, 2.2] and 1e-3 on the Richardson combination of the two record h (measured 1.5e-4).
3. **CTL5-Alin.** #289's A_lin*/B² = 0.92988 at D = 5 was reproduced in one process and 0.93003 in another on identical data. ARPACK's start vector depends on the process, so the left and right eigenvectors, and with them Λ∞ (a late-time sum), move by 1.6e-4 (0.929878, 0.930031 in two draws of one process, `dev/alin_probe.py`). The speeds, which do not use Λ∞, equal #289's printed digits in both. #289's note says A_lin* does not depend on the draw; it does, at 1.6e-4 (a discrepancy, reported). The bar of CTL5-Alin is 5e-4 relative; the six speed checks keep the printed digits.
4. **NL-A6 and NL-N6.** At the grid of #289 (h = 0.00707, 0.00354) and the window [3.2, 4.4] (the window of #289 scaled to the same W t: 4.0 and 5.5 times 1.728/2.165) both failed (Richardson 8.3 % and 7.2 %; the coarse run is 69 % off at t = 4.4 because the h² error grows as e^{Wt}, W = 2.165). Two changes, with the window and the bars (1 %, 5 % Richardson, 5 %, 10 % finest) unchanged: the nonlinear h are 0.00354 and 0.00177, and the linear reference is read off its 0.1 grid by a cubic spline (np.interp's error, up to 1 % on e^{2.2t}, had produced a sawtooth at the odd 0.05 points and a max at t = 3.25 to 3.75). First outputs: `dev/first_windows/`. These two are fitted after a look and are read as such.
5. **The mutations** below, with the effects computed in `dev/mut/` and `dev/`.

### What is evolved

The linear problem of #289 at n = 4: Y_tt = DY + S in #272's gauge, Y = δr − (r₀′/φ₀′) δφ_ghost, with the ghost pulse A (first order, data only), the normal pulse B (second order: data from the ray constraint, and the source `S = −2(n−1) G / r₀`, `G = M / (r₀ⁿ⁻¹ r₀′)`, `M′ = r₀ⁿ (χ_t² + χ_l²)/(2n)` of the field χ = B g on the static wormhole), Y even about the throat, half the ray data, the unstable mode removed at every step (T1, #272's code), slice data matched to the ray by #289's iteration.
Dropped: A², A B², B⁴ and the effect of the metric perturbation on χ (at B = 0.01 the nonlinear r_th − 1 is 1.5e-3).

Where #289's code is tied to D ≤ 5: `Setup`, `evolve`, `match`, `ray_data`, `source`, `t2_correction`, `lam_inf` and the estimators take n as an argument and are used unchanged at n = 4. Not general: the dictionaries of the shift-invert guess of W² in `stage_match` and `responses` (D = 4, 5) and the n = 3 and n = 2 cases of its `planted` and `nonlin` stages. The new file has its own `stage_match`, `responses`, `stage_planted`, `stage_nonlin` and `stage_record` with the guess 4.6866 (#195's W² = 4.6866205) and n = 4. No n = 4 term is added: the source formula is #289's, checked symbolically at n = 4 (SYM, below).

### The amplitude A (the one input from the nonlinear runs)

The ghost pulse A is #325's tuned p*ₕ(B, h) with its h² offset removed. At B = 0.01 p*ₕ = 2.311749e-3, 6.353808e-4, 2.185717e-4 at h = 0.005, 0.0025, 0.00125 (observed order 2.01 at B = 0.01 and 0.014): p*ₕ(0, h) = 88.8 h² is the scheme's own perturbation (#352).
**A(B) = (4 p*ₕ(0.00125) − p*ₕ(0.0025)) / 3** (second order): 7.9635e-5 at B = 0.01 (A/B² = 0.7964), from the pair (0.005, 0.0025) it is 7.659e-5. The numbers are read from `drift_b6_output.txt` by the script. The check TUNE-D6 compares A_lin*(the amplitude of the linear problem with no growing mode, −Λ_N/Λ_A) with this A/B² extrapolated to B² → 0 from B = 0.01, 0.014.

### Readings of record

| quantity | definition |
|---|---|
| ṙ(t) | slope of a linear fit of Y(t, 0) over t ± 0.5 (#325's reading; ±0.25 and ±1 are reported) |
| ṙ(8) at B = 0.01 | of the sum A U_A + B² U_N, T1 projection, U the Richardson combination of the linear h = 0.01 and 0.005 |
| ρ | ṙ(10)/ṙ(8) − 1 |
| grids | linear `Evo` staggered, RK4, dt = 0.4 h, domain t + 40; the two h, then second-order Richardson |
| B | 0.01 (the issue's), 0.014, 0.02, 0.03, 0.04 (reported) |

Reported, not gated: T2 (late-time subtraction of the growing mode), T3 (the exactly tuned member A = A_lin* B²), A from the coarser pair of p*ₕ, the window ±0.25, ±1, the linear h separately, the ghost and normal parts, the exponent of ṙ(8) between B = 0.01 and 0.014 (the data: 2.105; the linear problem is ∝ B² except through A/B², which moves by 0.3 % over that interval).
Hypothesis stated before the record (not gated beyond ACC2): ρ > 0, a rise of the speed between t = 8 and 10 as at D = 5, where the mean speed over [6.5, 12] was 0.69 of the fit's asymptote (#289). The value of ṙ(8) is not predicted.

### Planted truth and controls (same code path, written before the record)

| id | case | known answer | pass rule |
|---|---|---|---|
| SYM-*-n4 (6) | #289's symbolic checks at n = 4 (`pr.sym_run(nvals=(4,))`) | difference 0 | exactly 0 |
| PL-kick6 | #272's Gaussian kick (c = 3, w = 0.5), D = 6, through this driver, h = 0.01, 0.005, Richardson | #325's stored Y/P = 11.4067, 13.8769, 16.3466 at t = 8, 10, 12 | 5e-4 relative (measured 3.5e-6) |
| PL-sep | **a separable source with a closed-form solution**: S = f″(t) r₀(l), f = 1 − cos 0.8 t, time carried by a clock field χ = t through the same RK4 loop; exact Y = f(t) r₀ (D r₀ = 0) | Y(t, 0) = f(t), t ≤ 12, projection on | order in [1.8, 2.2] over h = 0.02, 0.01, 0.005; Richardson of 0.01, 0.005 within 1e-3 of max f |
| PL-static6 | the source assembly for χ = c t: S = −((n−1)/n) c² ∫₀ˡ r₀ⁿ / (r₀ⁿ r₀′) against a quadrature | | 1e-3 and order in [1.7, 2.3] (h = 0.02, 0.01) |
| PL-est | the estimators on Y with v = a (1 − 0.5 e^{−0.8 (t − 6.5)}) | ṙ(8) = the derivative, ρ = 0.1415 | ṙ(8) within 3 % (the regression's factor 3(x cosh x − sinh x)/x³ = 1.016 at x = κ w = 0.4), ρ within 0.01 |
| PL-pstar-B0.01, B0.014 | the h law of the quoted p*ₕ | order 2 | observed order over h = 0.005, 0.0025, 0.00125 in [1.8, 2.2] |
| PL-ray6-A, B | the linearised ray ODE against `dn.ellis_rays`' constraint solution (A = 1e-5; B = 0.01), D = 6 | | 2e-3 of max \|Y\|, s in [2, 60] |
| PL-match6 | the cached slice data against the half ray data, t ≤ 8 | the ray values | 2e-5 of the scale |
| PL-energy6 | a compact χ pulse, even and odd, t = 12 | ∫ rⁿ (χ_t² + χ_l²) conserved | 1e-3 |
| PL-tuned6 | the T2 series against a literal unprojected evolution of A_lin* y_A + y_N, t in [1, 8] | equal | 2e-3 |
| NL-A6 | ghost only, D = 6, A = ±2e-4, nonlinear h = 0.00354, 0.00177: the odd part of r_th(t) − 1 over 2A (`throat_locus.sweep`, no tuning) against the linear unprojected y_A, t in [3.2, 4.4] | equal to O(A²) | Richardson of the two h within 1 %, the finest within 5 % and no worse than the coarse |
| NL-N6 | the normal pulse alone, B = 0.02, 0.04 extrapolated to B² → 0 | y_N, the source and the second-order data | 5 % (Richardson), 10 % (finest) |
| CTL5-* (7) | **the control before D = 6**: this driver at D = 5, B = 0.02 on its own slice data (h = 0.01, then 0.005 from its corrections) | #289's printed numbers: fit ṙ∞ 1.7896e-04, mean speed 1.2395e-04, h = 0.01: 1.7638e-04, h = 0.005: 1.7832e-04, p*ₕ of h = 0.00707: 1.6637e-04, T2: 1.6760e-04; A_lin*/B² 0.92988 | the speeds to the printed digits (5.1e-9); A_lin* 5e-4 relative; CTL5-data: this driver's slice data against #289's cached data, 1e-6 |

NL-A6 and NL-N6 test the source, the ray data and the dropped terms against a code that shares only `ellis_dense`'s background with this one (`dn.py`); the throat window of record, t in [6.5, 12], is beyond them (the untuned nonlinear run has left the linear regime), as at D = 5.

### Acceptance criteria and controls of the record

| id | rule | what must happen |
|---|---|---|
| ACC1-D6 | ṙ(8) at B = 0.01 within 30 % of the Richardson value 3.76e-4 (quoted in `drift_b6.md`) | can fail |
| ACC2-D6 | ρ = ṙ(10)/ṙ(8) − 1 within 0.03 of 0.054 | can fail |
| CTL-flip-source-D6 | S → −S (data unchanged) must fail ACC1 (ACC2 is reported) | the issue's control |
| TUNE-D6 | A_lin* B² against A: A_lin*/B² within 2 % of the B² → 0 extrapolation of A/B² (B = 0.01, 0.014) | the relative weight of the ghost data and the source, tested against the nonlinear solver |
| H-D6 | the two linear h: ṙ(8) within 5 %, ρ within 0.01 (B = 0.01) | |
| METH-D6 | the spread of ṙ(8) over T1, T2, T3 within 10 % of T1 | the error of the method, gated |

### Mutations (`--mutate=NAME`), effect computed before it is declared

Computed in `dev/` and `dev/mut/` (the stage in brackets), on the code that is unchanged since.

| mutation | what it breaks | checks that fire |
|---|---|---|
| `coef_n` | (n−1) → n in the source | SYM-src_E1tl/E1tt/E1ll-n4 (sym); PL-static6, PL-match6 (planted); NL-N6 (nonlin); CTL5-Alin and the six speeds (control5). Record, by the same coefficient: TUNE-D6 |
| `grad_sign` | the sign of the (r₀′/φ₀′) A g term in the ray data | PL-ray6-A, PL-match6 (planted); CTL5-data (a D = 5 `match` under the mutation against #289's data). No effect on the stages that read cached data |
| `no_projection` | the growing mode kept | PL-kick6 (planted); all seven CTL5 (control5); record: ACC1-D6, ACC2-D6, TUNE-D6, H-D6 (computed; the numbers are the growing mode's) |
| `no_match` | the ingoing wave without the iteration | PL-match6, PL-tuned6 (planted) |
| `t2_sign` | the sign of the late-time subtraction | PL-tuned6 (planted); CTL5-T2_projection (control5); record: METH-D6 if the T2 correction exceeds about 5 % of T1 (the flipped spread is twice it; computed from the structure, the size is not known before the record) |
| `flip_source` | S → −S in the sum of record | NL-N6 (nonlin); the six CTL5 speeds (control5, computed); record: ACC1-D6 and, because CTL-flip then holds the unflipped sum, CTL-flip-source-D6, **if the unmutated ACC1 is met** (D = 5: the flipped speed was −1.04 of the target) |
| `flip_relative` | the normal part's sign against the ghost part's | the six CTL5 speeds (control5, computed); record: ACC1-D6 unless the ghost part is at least 85 % of the total (the flipped total is (2f − 1) T for the ghost fraction f; D = 5: f = −0.07) |
| `rho_swap` | ρ = ṙ(8)/ṙ(10) − 1 | PL-est (planted); record: ACC2-D6 (computed: ρ in the pass band [0.024, 0.084] maps to [−0.078, −0.023], at least 0.077 from 0.054) |
| `est_window` | the fit window ±0.5 → ±2 | PL-est (planted: the regression's factor is 1.28 at x = 1.6, 28 % against the bar 3 %) |
| `pstar_raw` | A = p*ₕ(0.00125) without the Richardson (A/B² = 2.186 against 0.795) | TUNE-D6 (computed from the quoted numbers) |
| `pstar_scale` | p*ₕ(0.00125) × 1.5 | PL-pstar-B0.01, B0.014 (planted: order 2.45); record: TUNE-D6 (A/B² = 2.25) |
| `sep_sign` | the planted separable source's sign | PL-sep (planted) |
| `ghost_sign` | the sign of the reference in NL-A6 (a sign check of the comparison) | NL-A6 |
| `ray_B_sign` | the sign of the B part of the reference in PL-ray6-B (the same kind) | PL-ray6-B |
| `chi_p` | n → n + 1 in the χ operator of PL-energy6 | PL-energy6 |

The controls that carry no value of the data (`ghost_sign`, `ray_B_sign`) check the comparison's sign, not the data.
A mutation whose declared fire set differs on the record is reported as a discrepancy and not repaired.

### Limits declared

First order in A, second in B; t ≤ 20 on the slice (T2's late-time sum needs t_k ≫ t); only the even sector; the nonlinear comparison reaches t = 4.4, not the window of the speed; B = 0.01 to 0.04.
A control that fires on the record stops the work until its cause is known; no bar is changed to make a check pass.

## Answer

**The stress of the pulses, put into #272's linear problem as a source at D = 6, gives ṙ(8) = 3.600e-4 at B = 0.01 (0.957 of #325's Richardson value 3.76e-4: met) and ṙ(10)/ṙ(8) − 1 = 0.0479 (0.0061 below 0.054: met). The flipped source gives −4.04e-4 and fails.**
The speed in the linear problem is not flat either. It rises from 3.600e-4 at t = 8 to 3.772e-4 at t = 10 and 3.815e-4 from t = 17 on (ṙ(8)/ṙ(19) = 0.944), so the 5 % rise #325 found is the transient of the source's response at first order in A and second in B (*numerical evidence*). The flat 1.235 P belongs to a Gaussian datum; for the pulses' stress the late speed is constant and the approach is not.
The amplitude law is met by construction (every part is ∝ B², except A/B², which moves by 0.3 % between B = 0.01 and 0.014); the flatness is not a property of the linear problem with this source, and its ρ = 0.048 does not depend on B (0.0479 to 0.0480 at B = 0.01 … 0.04), while #325's Richardson ρ is 0.054, 0.101, 0.094, 0.131, 0.148 at B = 0.01, 0.014, 0.02, 0.03, 0.04.

| acceptance (issue #351) | verdict | numbers |
|---|---|---|
| ṙ(8) at B = 0.01 within 30 % of the Richardson value 3.76e-4 | **met** | 3.5999e-4, ratio 0.957; the two linear h: 3.548e-4, 3.587e-4 (1.1 %); T2 3.594e-4, exactly tuned A = A_lin* B² 3.594e-4 (0.2 % below T1); A from the coarser pair of p*ₕ 3.607e-4; ghost part −1.77e-5 (−4.9 % of the total), normal part +3.776e-4 (of which the data −4.5e-6) |
| ṙ(10)/ṙ(8) − 1 within 0.03 of 0.054 | **met** | 0.0479 (difference −0.0061); window ±0.25, ±1: 0.0495, 0.0451; the two linear h: 0.0362, 0.0450 (third h: below) |
| a flipped source sign fails | **met** | S → −S: ṙ(8) = −4.044e-4 (ratio −1.075), ρ = 0.0391 (ACC2 would pass); `flip_source` on the record fails ACC1-D6 and CTL-flip-source-D6 as declared |
| each check has a `--mutate=` whose effect is computed before it is declared | **met, with two gaps** | 15 mutations, 14 fire exactly their declared set; `flip_relative` also fired CTL-flip-source-D6 (not declared, explained below); METH-D6 has no mutation that fires it on the record (`t2_sign` moves it by 0.4 %) |

What the numbers say:
- **The source is tested against the nonlinear solver.** The linear tuning amplitude A_lin* = 0.79650 B² (no growing mode) is 0.37 % from #325's A/B² extrapolated to B² → 0 (0.79351) (TUNE-D6, bar 2 %; D = 5: 0.3 %, D = 4: 0.2 % in #289). `coef_n` (n−1 → n, a 33 % change of the source) moves it to 1.0637 and fires TUNE-D6. It moves ṙ(8) to 4.874e-4 (ratio 1.296), which ACC1's 30 % band does not catch: **ACC1 alone does not test the source coefficient; TUNE-D6 and NL-N6 do.**
- **The nonlinear comparison** (NL-A6, NL-N6, t in [3.2, 4.4], nonlinear h = 0.00354, 0.00177 against the linear Richardson of h = 0.01, 0.005): Richardson 0.29 % and 0.31 % (bars 1 %, 5 %), finest h 2.5 % and 2.1 % (bars 5 %, 10 %). At #289's grid (h = 0.00707, 0.00354) the same comparison fails (8.3 % and 7.2 %, `dev/nonlin_h289grid.log`): the nonlinear solver's h² error is amplified by e^{Wt} with W = 2.165.
- **The late speed** (B = 0.01): 3.772e-4 at t = 10, 3.803e-4 at 12, 3.815e-4 from t = 17 (T1, Richardson of the linear h; `late`). #325's fit asymptote at B = 0.01 is 3.69e-4 ± 1.1e-6 at h = 0.00125 (one h, no Richardson, the h² part of ṙ not removed: not comparable at better than the 3 % it differs by). The speed has structure before t = 8 (3.97e-4 at 6, 3.33e-4 at 7) that is not read.
- **The comparison value.** #325's Richardson 3.76e-4 rests on h = 0.0025 and 0.00125 with a resolution part of 30 % at the coarser; #352 gives ṙ(8) of B = 0.01 minus the static wormhole's own, h-independent to 0.5 %: 3.42e-4 + 3.25e-5 = 3.745e-4 at h = 0.00125 (`drift_b6.md`). The linear value is 0.961 of that.
- **The ρ**: 0.0479 in the linear problem at every B, because the problem is linear (A/B² moves by 3.9 % over B = 0.01 … 0.04 and ρ by 1e-4). The data at B = 0.014 and 0.02 (0.101, 0.094) are twice the linear value and at B = 0.03, 0.04 (0.131, 0.148) three times it. The part of #325's rise that the linear problem explains is 0.048 of 0.054 at B = 0.01; the excess at B ≥ 0.014 is not a first-order effect, and a factor 2 between B = 0.01 and 0.014 is not a smooth B² correction (0.006 at B = 0.01 would be 0.012 at B = 0.014). That step is not explained here.

**A third linear h** (post hoc, `h3`, reported and not gated; slice data at h = 0.0025 from `match --D=6 --h=0.0025` with the corrections of h = 0.005, 1152 s for the N part): ṙ(8) = 3.548e-4, 3.587e-4, 3.597e-4 and ρ = 0.03615, 0.04498, 0.04718 at h = 0.01, 0.005, 0.0025. The observed order is 1.99 for ṙ(8) and 2.00 for ρ. The Richardson combination of the finer pair, 3.59999e-4 and 0.047914, differs from the record's (3.59993e-4, 0.047924) by 6e-9 and 1e-5. The h dependence of ρ in H-D6 is the second-order error of the linear scheme and is removed by the extrapolation of record.

## What was run

| stage | command (from `notes/wormhole_evolution`) | result |
|---|---|---|
| sym | `python3 pulse_response_d6.py sym` | 6 of 6 |
| match | `python3 pulse_response_d6.py match --D=6\|5 --h=0.01\|0.005 --cache=<raw>/cache[_D5]` (h = 0.005 from h = 0.01's corrections) | residual of the ray 3.3e-7 to 7.7e-7 of the scale; 170 to 340 s each (h = 0.0025: see H3) |
| planted | `python3 pulse_response_d6.py planted --cache=<raw>/cache` | 11 of 11 |
| nonlin | `python3 pulse_response_d6.py nonlin --cache=<raw>/cache` | 2 of 2 |
| control5 | `python3 pulse_response_d6.py control5 --cache=<raw>/cache_D5 --match5=<I289 raw>/cache` | 8 of 8 |
| record | `python3 pulse_response_d6.py record --cache=<raw>/cache` | 6 of 6 |
| late, h3 | `python3 pulse_response_d6.py late\|h3 --cache=<raw>/cache` | reported only; h3 needs `match --D=6 --h=0.0025 --corr0=<raw>/cache/corr_D6_h0.005.npz` first |
| rerun | sym, planted, nonlin, control5, record again with the final file (`logs/final_rerun/`) | the same verdicts; the lines equal the runs of record except A_lin* (0.79636 against 0.79650) and PL-tuned6's 9.56e-7 (9.51e-7) |

Exit codes are in the output file and the raw `logs/`. The record, the planted cases, the nonlinear comparison and the control have no failing check; the failures are in the mutated runs, as declared.

## The control at D = 5 (before D = 6)

This driver on its own slice data at D = 5 (h = 0.01, then h = 0.005 from its corrections) reproduces #289's printed numbers: the slice data equal #289's cached data (max relative difference 0.0), and the speeds at B = 0.02 equal the printed digits: fit 1.7896e-04, mean speed 1.2395e-04, h = 0.01: 1.7638e-04, h = 0.005: 1.7832e-04, p*ₕ of h = 0.00707: 1.6637e-04, T2: 1.6760e-04. A_lin*/B² = 0.92988 in this process; 0.93003 in another (see Discrepancies, 1).

## Checks and mutations

33 checks in the unmutated runs of record (sym 6, planted 11, nonlin 2, control5 8, record 6): all pass.
Mutations (`logs/mut/`, copied in `pulse_response_d6_output.txt`), each with the checks that fire on the run of record:

| mutation | fires (record) | declared |
|---|---|---|
| `coef_n` | sym: SYM-src × 3; planted: PL-static6, PL-match6; nonlin: NL-N6; control5: CTL5-Alin and 6 speeds; record: TUNE-D6 | as declared |
| `grad_sign` | planted: PL-ray6-A, PL-match6; control5 (D = 5 `match` under the mutation): CTL5-data | as declared |
| `no_projection` | planted: PL-kick6; control5: all 7; record: ACC1-D6, ACC2-D6, TUNE-D6, H-D6 | as declared |
| `no_match` | planted: PL-match6, PL-tuned6 | as declared |
| `t2_sign` | planted: PL-tuned6; control5: CTL5-T2_projection; record: none (T2 correction 0.2 % of T1) | as declared (METH-D6 only if the correction exceeds about 5 %) |
| `flip_source` | nonlin: NL-N6; control5: 6 speeds; record: ACC1-D6, CTL-flip-source-D6 | as declared |
| `flip_relative` | control5: 6 speeds; record: ACC1-D6 (ṙ(8) = −3.95e-4), **CTL-flip-source-D6** | **CTL-flip-source-D6 not declared** |
| `rho_swap` | planted: PL-est; record: ACC2-D6 (ρ = −0.046) | as declared |
| `est_window` | planted: PL-est; record: none (ṙ(8) 3.518e-4, ρ 0.0689, both inside the bars) | as declared |
| `pstar_raw` | record: TUNE-D6 (A/B² = 2.186) | as declared |
| `pstar_scale` | planted: PL-pstar-B0.01, B0.014; record: TUNE-D6 | as declared |
| `sep_sign`, `ghost_sign`, `ray_B_sign`, `chi_p` | PL-sep; NL-A6; PL-ray6-B; PL-energy6 | as declared |

## Discrepancies and things to know

1. **A_lin* depends on the process.** ARPACK's start vector in `Evo.unstable` is not fixed: A_lin*/B² at D = 5 is 0.929878 (#289's printed 0.92988) in one process and 0.930031 in a second call of the same process and in another run; Λ∞ moves from −9.1e-2 to −6.4e-2 (#289's discrepancy 4). #289 says A_lin* and the series do not depend on the draw; A_lin* does, at 1.6e-4 (the speeds, T1 and the printed digits of #289, do not). The bar of CTL5-Alin is 5e-4 for that reason. At D = 6 the same draw dependence shows: A_lin*/B² = 0.79650 in the run of record and 0.79636 in the rerun with the final file (1.8e-4); TUNE-D6's 2 % bar is far above it.
2. **`flip_relative` also fires CTL-flip-source-D6.** The control's flipped sum carries the mutation's relative sign, so under it the "flipped" sum is the true one and passes ACC1. The declared set was {ACC1-D6}. Not repaired.
3. **ACC1 does not test the source coefficient** (`coef_n`: ratio 1.296 against the bar 1.30); TUNE-D6 and NL-N6 do. `pstar_raw`, A × 2.7, moves ṙ(8) by 9 % (the ghost part is small), also inside ACC1.
4. **METH-D6 has no mutation that fires it on the record**: the three ways of removing the growing mode agree to 0.2 %, and `t2_sign` makes the spread 0.4 %; with `pstar_raw` and `pstar_scale` it is 9.4 % and 9.9 % (the A in T3 is A_lin* in both, A in T1 is not).
5. **Changes after the development pass** (design, "Order of work"): the iteration cap at D = 6, PL-sep's rule, CTL5-Alin's bar, NL-A6/NL-N6's grid and interpolation. NL-A6 and NL-N6 were fitted after a look and a first window at #289's grid failed.
6. **The linear h of ρ.** The two linear h give ρ = 0.0362, 0.0450, a difference of 0.0088 against H-D6's bar 0.01; the record's 0.0479 is their second-order Richardson, which adds 0.0029. The third h (above) gives the order 2.00 and the same Richardson value to 1e-5.
7. **#325's Richardson 3.76e-4** is built on h = 0.0025, which is 30 % low at B = 0.01; the h-independent combination from #352 is 3.745e-4. Both are within 4 % of the linear value.
8. The development pass ran the record stage once, under `--mutate=no_projection` only; one number of the real data was seen before the design was saved (A_lin* = 0.79604 at one h, in PL-tuned6).

## Limits

- First order in A, second in B, no A B², B⁴, A² terms; at B = 0.04 the linear speed is 5.75e-3 against #325's 9.3e-3 at t = 8 (h = 0.00125): 0.62.
- t ≤ 20 on the slice (T2's late-time sum needs t_k ≫ t); the speed is read from t = 6.
- Only the even sector. The nonlinear comparison reaches t = 4.4, not the window of the speed; the throat window of record is checked through TUNE-D6 only.
- The linear h are 0.01, 0.005 (and 0.0025 for the order); the nonlinear comparison uses h = 0.00354, 0.00177.

## Files

`pulse_response_d6.py`, `pulse_response_d6_output.txt`, this note; raw `negative-mass-raw/I351-negative-mass-sprite1` (README, `DESIGN.md`, `cache/`, `cache_D5/`, `logs/`, `logs/mut/`, `dev/`).

## Coordinator's review (#351)

Read: the design (raw `DESIGN.md`, saved 2026-12-24 21:08:46 UTC per `DESIGN.saved_at`, with the code's sha256), the
results, the report's list of changes after the development pass, and the diff. The diff holds only the three new files
the task names.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, copies of the raw `cache/`),
into raw `I351-negative-mass-sprite1/mac_review` (`run_review.sh` there):
- `record`: exit 0 in 99 s, 6 of 6 pass. Every PASS line and every printed ṙ and ρ is identical to the record's
  `logs/record.log`.
- `record --mutate=flip_source`: exit 1, failing ACC1-D6 and CTL-flip-source-D6, the record's set. Its TUNE-D6 line
  reads A_lin* = 0.79636 against 0.79650 in the record, the process dependence of discrepancy 1.
The other stages and mutations were not rerun.

Remarks.
- ACC1 does not see a 33 % change of the source coefficient (discrepancy 3); TUNE-D6 and NL-N6 do. The verdict on the
  issue's first bar rests on those two checks as much as on ACC1.
- One real number (A_lin* at one h) was seen before the design was saved (discrepancy 6); it enters no bar.
- The comparison value 3.76e-4 is itself uncertain at the 4 % level (discrepancy 7).
- The linear ρ is 0.048 at every B, so the linear transient accounts for #325's ρ at B = 0.01 and not at B ≥ 0.014
  (discrepancy 8, open).

Status: *numerical evidence* for both bars; the source at n = 4 is *checked symbolically*.
