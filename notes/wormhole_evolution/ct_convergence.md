# The event time of #213's D = 5 collapse control: second order once read below the row lattice, and a truncation seed at coarse h (#231)

The D = 5 normal-pulse control of #213 (A = 0.05, [expansion.md](expansion.md), "Control: a positive-energy pulse collapses") has first-trapped-cell times 3.815, 3.887, 3.914 at h = 0.00707, 0.00354, 0.00177, and its CT check
(two h within 4√2 h) was not met. Here the same control, the S ghost control and the pulse-free static wormhole are run at h = H0/2^m, H0 = 0.01/√2 (m = 0 … 3 declared; m = 4, 5, 6 extra), with a sweep that keeps the row minimum of
max(r₊, r₋) instead of the stored grid. Driver: [ct_convergence.py](ct_convergence.py) (imports `dn.py`, `checks.py`, `expansion.py` unchanged). Output of record: [ct_convergence_output.txt](ct_convergence_output.txt)
(`python3 ct_convergence.py analyze --raw=<negative-mass-raw>/I231-dh610 > ct_convergence_output.txt`, from this directory; exit 1 because CT4a is not met). Figure: [ct_convergence.svg](ct_convergence.svg)
(`python3 ct_convergence_graph.py --raw=<negative-mass-raw>/I231-dh610`). Raw output, with the criteria and the mutations' computed effects written before the runs of record: negative-mass-raw `I231-dh610` (README parts 1 to 3, commit c8bae164).
Status words as in AGENTS.md: every number is *numerical evidence* unless marked. No sentence here says a result is new.

## Answer

**The event time converges at second order; at tol 1e-2 the first two ratios of the four-h set are below the band, and the cause is a truncation seed that is not yet small at h = 0.00707 and 0.00354.**
Interpolated within its row (the first trapped cell fixes only the row; the crossing of the row minimum g = −tol is placed linearly between that row and the one before), the event time of the normal pulse at tol 1e-2 is

| m | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| h | 0.00707 | 0.00354 | 0.00177 | 0.000884 | 0.000442 | 0.000221 | 0.000110 |
| first trapped cell, t | 3.81500 | 3.88750 | 3.91375 | 3.92062 | 3.92156 | 3.92172 | 3.92180 |
| interpolated, t | 3.80612 | 3.88653 | 3.91236 | 3.91940 | 3.92120 | 3.92165 | 3.92177 |
| ratio of successive differences, first trapped cell | 2.76 | 3.82 | 7.33 | 6.00 | 2.00 | | |
| ratio of successive differences, interpolated | 3.11 | 3.67 | 3.91 | 3.98 | 4.01 | | |

(the ratio in column m uses levels m, m+1, m+2.) The extrapolated limit is **3.92181** (pair, triple and quadruple Richardson fits in h², h⁴, h⁶ on the finest levels agree to 1e-5; 3.92174 to 3.92181 over the choices m = 3 … 6).
At tol 1e-3 the interpolated times are 3.18058, 3.31761, 3.34677, 3.35382, 3.35557, 3.35600, 3.35611 (ratios 4.70, 4.14, 4.03, 4.01, 4.02; limit 3.35615).

- **The acceptance as worded is not met at tol 1e-2 and is met at tol 1e-3.** Both ratios of the four-h set must lie in #213's second-order band [3.36, 4.76] (log₂ ∈ [1.75, 2.25]): CT4a, tol 1e-2, 3.113 and 3.670
  (orders 1.64, 1.88), **FAIL**; CT4b, tol 1e-3, 4.699 and 4.137 (orders 2.23, 2.05), pass. The ratios approach 4 from below as h falls (|r − 4| = 0.89, 0.33, 0.095, 0.024 at tol 1e-2; 0.70, 0.14, 0.03, 0.008 at 1e-3; PRE met).
  The order is not different from 2: |r − 4| falls by 2.7, 3.5, 4.0 at successive halvings, toward the factor 4 that an h⁴ term gives.
- **The first-trapped-cell time has no usable ratio below m = 2.** It sits on a lattice of √2 h in t (the first trapped cell is on the diagonal at every h, tolerance and kind; DG): 0.0100, 0.0050, 0.0025, 0.00125 for m = 0 … 3. Its differences
  (0.0725, 0.0263, 0.0069, 0.00094, 0.00016, 0.00008) are one to a few rows from m = 3, so the ratios are 7.3, 6.0, 2.0. The interpolation removes the lattice (t_cell − t_I ∈ (0, √2 h], at most 0.990 of a row; IN). #213's 2.8 is the first-trapped-cell ratio at its two
  coarsest pairs (3.11 interpolated).
- **The field converges at second order at fixed x⁻.** The row minimum g(x⁻) has ratios 4.00 to 4.02 over the four h at x⁻ = 1.0, 1.5, 2.0, 2.5 and 2.7 (the event is at x⁻ = 2.77; FE met). At x⁻ = 2.7, g = −1.029e-2, −8.62e-3, −8.21e-3, −8.10e-3 against
  g_∞ = −8.068e-3: the h² correction is 27.6 %, 6.9 %, 1.7 %, 0.43 % of g. The event time is where g crosses −tol, so a 28 % correction at h = 0.00707 moves it by Δt ≈ 0.12 and its h² series is not yet in its linear regime.
- **The cause of the shortfall: a truncation seed, amplified by the unstable mode, adds to the pulse's.** The pulse-free static wormhole (A = 0) is not static on the grid. Its g at x⁻ = 1 is −0.6675 h², the same to the last digit as the normal pulse's
  (the pulse has not arrived), and it leaves the throat (first trapped cell, tol 1e-2) at t_dep = 4.68317, 5.48563, 6.28805, 7.09045, 7.89283: **+0.80246, 0.80242, 0.80240, 0.80239 per halving of h**, which is ln 4/W = 0.80239 for #195's
  W = 1.727703 (D = 5; W read from the last difference: 1.727710; this slope is reported, not a declared check). If the two seeds add and the trajectory leaves along the unstable manifold, the event is shifted in time by
  t_∞ − t = ln(1 + e^{−W (t_dep − t_∞)})/W, with no free parameter beyond t_∞. The observed and predicted shifts (SEED, bar 30 %; m = 2 and 3 were blind at declaration):

  | m | 0 | 1 | 2 | 3 |
  |---|---|---|---|---|
  | shift t_∞ − t, observed | 0.11568 | 0.03527 | 0.00944 | 0.00240 |
  | shift, predicted | 0.13760 | 0.03758 | 0.00963 | 0.00242 |
  | relative error | 0.190 | 0.066 | 0.020 | 0.010 |
  | truncation seed / pulse seed, e^{−W (t_dep − t_∞)} | 0.268 | 0.067 | 0.0168 | 0.0042 |

  The truncation seed is a quarter of the pulse's at h = 0.00707 and falls by exactly 4 per halving (ratios 4.001, 4.000, 4.000, 4.000). The model is a description to 1 to 19 %, not an exact law (*numerical evidence*; the manifold picture is the conjecture it tests).
- **The h dependence is a time translation.** The gap t(1e-2) − t(1e-3) is 0.62554, 0.56892, 0.56559, 0.56558, 0.56563, 0.56565, 0.56566 for m = 0 … 6 (GAP: m = 2 and 3 agree to 2e-5), and the resolution difference at m ≥ 2 is the same at both tolerances
  (0.00704 and 0.00705, 0.00180 and 0.00175, 0.00045 and 0.00044, 0.00011 and 0.00011). At m = 0, 1 it is not (0.0804 against 0.1370, 0.0258 against 0.0292): there the truncation part is not a pure translation.

## The tolerance, and the CT bar

| | tol 1e-2 | tol 1e-3 |
|---|---|---|
| event time at h = 0.000884 (m = 3), interpolated | 3.91940 | 3.35382 |
| limit t_∞ | 3.92181 | 3.35615 |
| difference between the two tolerances at m = 3 | 0.56558 | |
| resolution difference m = 2 → 3 | 0.00704 | 0.00705 |
| tolerance difference over resolution difference | 80 | |

The tolerance moves the time by 80 times the resolution difference at the finest of the four h (314 at m = 4, 1250 at m = 5, 5000 at m = 6); the event time is a quantity defined with its tolerance, and the same tolerance must be used across h.
Across smaller tolerances the time falls further (normal pulse, m = 6: 3.54733, 3.35611, 3.19233, 3.06524 at 3e-3, 1e-3, 3e-4, 1e-4), and at the coarse h the small-tolerance events are the truncation noise itself (tol 1e-4: 2.03, 2.80, 3.02, 3.06, 3.06 over
m = 0 … 4), while at tol 1e-3 the shift between resolutions is under 0.01 from m = 2 on.

#213's bar, |Δt| ≤ 4√2 h of the coarser h, per consecutive pair at tol 1e-2 (first trapped cell | interpolated):

| pair (h coarse → fine) | bar | normal | ghost |
|---|---|---|---|
| 0.00707 → 0.00354 | 0.0400 | 0.0725 \| 0.0804 not met | 0.0025 \| 0.0070 met |
| 0.00354 → 0.00177 | 0.0200 | 0.0263 \| 0.0258 not met | 0.0038 \| 0.0017 met |
| 0.00177 → 0.000884 | 0.0100 | 0.0069 \| 0.0070 met | 0.0006 \| 0.0004 met |
| 0.000884 → 0.000442 | 0.0050 | 0.0009 \| 0.0018 met | 0.0003 \| 0.0001 met |
| 0.000442 → 0.000221 | 0.0025 | 0.0002 \| 0.0005 met | 0.0005 \| 0.00003 met |
| 0.000221 → 0.000110 | 0.00125 | 0.00008 \| 0.00011 met | |

CT as #213 worded it is met from the pair h = 0.00177, 0.000884 on, and not met for the two coarsest pairs, which is where #213 looked. The bar is proportional to h and the error to h², so the bar is the harder of the two only at large h (|t − t_∞| = 0.116, 0.035, 0.0094,
0.0024 against 0.040, 0.020, 0.0100, 0.0050 at m = 0 … 3).

## The ghost control

The S ghost pulse (A = −0.05) meets #213's CT at every pair of the declared four h and of the extras (GH; the ghost at m ≥ 2 was blind). Its interpolated times are 2.96544, 2.97246, 2.97420, 2.97464, 2.97475, 2.97478 (m = 0 … 5), second order from
the first ratio (4.04, 3.99, 4.00, 4.01), limit 2.97478 (all estimators agree to 1e-5); its first-trapped-cell times (2.97500, 2.97250, 2.97625, 2.97562, 2.97531, 2.97484) wander within ±0.002 on the lattice. Its shift at h = 0.00707 is 0.0093, one twelfth of the normal pulse's.
The additive-seed model was applied to the normal pulse only; no sentence here says why the ghost's shift is smaller.

## Checks and mutations

14 checks (README part 2): 13 pass, CT4a fails. ST (the streamed events are #213's stored events at m = 0, 1, 2, normal and ghost), ST2 (the streamed first trapped cell and the row minimum g are `dn.evolve`'s stored grid's, tol 1e-2 and 1e-3, m = 0, 1), DG, IN,
PL1 to PL3 (planted series through the same code), FE, CT4b, PRE, GAP, SEED, GH pass; CT4a fails. The 12 mutation runs on the committed code (10 mutations, two of them also on the six-level suite) each fire exactly the declared set
(`runs/mut_*` in the raw folder; `dn.py`'s `finder_sign` and `theta_coef`, `expansion.py`'s `control_ghost`, and `interp_off`, `interp_row`, `amp_h`, `ghost_h`, `static_pulse`, `w_scale`, `ratio_inv`). ST and ST2 share `dn.row_step` with the sweep and differ in the
event finder; nothing independent of `dn.py` reproduces the evolution, so the checks do not cross-check the scheme.

| run | exit | wall | peak memory |
|---|---|---|---|
| normal m = 0 … 3, 4, 5, 6 | 0 | 22 s, 79 s, 294 s, 1119 s | 0.20 to 0.24 GB |
| ghost m = 0 … 3, 4, 5 | 0 | 19 s, 52 s, 202 s | 0.19 to 0.21 GB |
| static m = 0 … 3, 4 | 0 | 36 s, 153 s | 0.20 GB |
| `analyze` | 1 (CT4a) | 16 s | 2.4 GB |

The machine was shared (load 16 to 20), so the walls are upper bounds; the pilot, normal m = 2 alone, took 2.3 s on a quiet machine.

## Discrepancies and things that failed

1. **CT4a is not met** (tol 1e-2: 3.113, 3.670). Not changed; the second branch of the acceptance, the cause, is carried by FE, PRE, GAP and SEED above.
2. The development logs of two earlier code states (`dev/old_3a5a311`, `dev/old_089c272`) and the first `ghost_h` log (slope 60, which fired only ST) are superseded and kept; the coefficient was raised to 400 at 47252dd before the declaration.
3. Report-only lines (the static run's slope, the seed fraction, g's h² correction and the ghost's limit) were added at 9ad65d4 **after** the runs of record; the check lines of `analyze` at 60531d3 and at 9ad65d4 are identical (`runs/analysis_*`).
4. The criteria on the normal pulse were written after the development output was seen (README part 1); only GH, SEED at m ≥ 2, the ghost at m ≥ 2, the static run at m ≥ 2 and the normal pulse at m = 6 were blind.
5. The static run's slope equal to ln 4/W and the seed fractions were looked at after the declaration; they were not declared checks.
6. The amplitude of the pulse's own seed (its A dependence), and the physical meaning of t_∞ beyond "the time the tolerance is reached", were not tested.

## Proposed text for `expansion.md` (not applied)

```diff
@@ Answer, bullet "Control."
 - **Control.** A positive-energy (normal-field) pulse and the S pulse of the other sign collapse at both h at D = 4 and 5. The declared bar on the event times at two h is **not met for the D = 5 normal pulse**
-  (|Δt| = 0.0725 against 0.040); a third h shows the event time converging (3.815, 3.887, 3.914). CT is reported as not met.
+  (|Δt| = 0.0725 against 0.040). #231 (h = 0.00707 … 0.00011) shows the event time converges at second order to 3.9218 (interpolated within its row: ratios of successive differences 3.11, 3.67, 3.91, 3.98, 4.01),
+  that the bar is met from the pair h = 0.00177, 0.00088 on (0.0069 against 0.0100), and that the coarse-h difference is the static wormhole's truncation seed (27 % of g at h = 0.00707) amplified by the unstable
+  mode. CT is reported as not met at the declared h.
@@ "Control: a positive-energy pulse collapses", the paragraph after the table
-run after the runs of record, `runs/extra/`) gives 0.0263, a ratio of 2.8 between successive differences; its pair with the second h is also outside 4√2 h (0.020). The collapse and the mass at the horizon are robust; the event time of the D = 5 normal pulse
-converges slowly. CT is reported as not met.
+run after the runs of record, `runs/extra/`) gives 0.0263, a ratio of 2.8 between successive differences; its pair with the second h is also outside 4√2 h (0.020). The collapse and the mass at the horizon are robust.
+[ct_convergence.md](ct_convergence.md) (#231) runs h = 0.00707 … 0.00011: the first trapped cell sits on a lattice of √2 h in t, the interpolated time has ratios 3.11, 3.67, 3.91, 3.98, 4.01, and the
+slow convergence is a pre-asymptotic term, not a different order. CT is reported as not met at the declared h.
@@ "Discrepancies and things that failed", item 1
-1. **CT not met** (D = 5 normal pulse, event times at two h: 0.0725 against 0.040). Not changed.
+1. **CT not met** (D = 5 normal pulse, event times at two h: 0.0725 against 0.040). Not changed; #231: second order with a truncation seed, met from h = 0.00177 on.
@@ recommended task 4
-4. **CT at D = 5.** What: the event-time convergence of the normal-pulse collapse at D = 5 (h = 0.00177 and 0.00088) and the dependence on the trapped tolerance (1e-2). Acceptance: the three-h ratio of differences near 4 or the cause named. Depends on: none.
+4. **CT at D = 5.** Done in #231 ([ct_convergence.md](ct_convergence.md)).
```

*Update from #453* ([`ct_seed_amp.md`](ct_seed_amp.md)): at A = 0.025, 0.1, 0.2 the seed model misses the coarse-h shift by
factors 1.65 to 4.2, and t_∞ is not linear in ln A. SEED is a description at A = 0.05, not a law; the shift stays second order at every A.

*Update from #454* ([`ct_static_slope.md`](ct_static_slope.md)): the static run's slope ln 4/W_exact per halving holds at D = 4 (to 1e-5,
m ≤ 3) and D = 6 (to 5e-4, m ≤ 5) and departs at the finest pair at both D (+11.7 %, −0.53 %); declared test failed. #490: at D = 4 the departure is roundoff (three
realizations spread by more than it); at D = 6 about 1.3e-3 remains beside a roundoff spread of the same size.

## Recommended tasks

1. **The amplitude of the pulse's seed.** What: the normal pulse at A = 0.025, 0.1, 0.2 at m = 0 … 3, the same sweep. Why: SEED says the event shift is ln(1 + (truncation seed)/(pulse seed))/W; the pulse seed should scale as a power of A, and
   t_∞(A) = t₀ − (q/W) ln A would give q. Acceptance: t_∞ linear in ln A over the three A (residual under 1e-3) and the SEED shift at each A within 30 %; fails if either breaks. Depends on: #231.
2. **The same at D = 4 and 6.** What: static run, normal pulse and ghost at D = 4 (W = 1.182) and D = 6 (W = 2.165). Why: the slope of t_dep against ln h should be 2/W at each D (here 0.80239 = ln 4/W at D = 5 to 4e-6). Acceptance: that slope within 1e-3
   relative of ln 4/W_exact at both D. Depends on: #231.
3. **Use the interpolated event in later control checks.** What: report event times from the row minimum instead of the first trapped cell in `expansion.py`-style controls. Why: the cell time is lattice-quantized (ratios 7.3, 6.0, 2.0 here). Acceptance: planted PL1 passes in the new
   place. Depends on: none.
