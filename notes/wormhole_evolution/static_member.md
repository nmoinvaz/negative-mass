# The asymmetric static Ellis member as data, and its e-fold on the throat locus (#254, #225 task 2)

Driver: [static_member.py](static_member.py). Output of record: [static_member_output.txt](static_member_output.txt). Raw output and the
runs: negative-mass-raw `I254-negative-mass-sprite2`. Status words as in AGENTS.md. No sentence here says a result is new.

## Design (written before the runs of record)

This section was written after the development runs listed at its end and before any run of record. The bars below are the `CRIT`
and `MUTATIONS` tables of `static_member.py` in words. A check that fails is reported as a result, a control that fires on real data
stops the work until the cause is known, and no bar is changed after a run of record.

### What is built

The static member of the two-parameter family (r_th, s_th), s_th = r_th N′/N at the throat, as characteristic data on the two rays
of #39's double-null grid, with the corner at the throat (lt = 0, r = r_th, r_s = 0). In dn's gauge e^{−f} = N_dn², dlt = dl/N_dn,
lt = (x⁺ − x⁻)/√2; r, f, φ depend on lt only. On the ray x⁻ = 0 (the "+" ray) lt = s/√2, on x⁺ = 0 lt = −s/√2. The ghost has
φ_l = q/(N r^n), q² = n(n−1) r_th^{2(n−1)} (N_th = 1), (at s_th = 0 this is `dn.ellis_rays`' data).

Two routes build the same fields:

- **Closed form (D = 4).** GGS09a's family with b = 1, γ₀ = 0: N = e^{γ₁ atan x}, r = e^{−γ₁ atan x} √(1 + x²), φ = Q atan x,
  Q² = 2(1 + γ₁²); the throat is at x = γ₁, r_th = √(1 + γ₁²) e^{−γ₁ atan γ₁} (`throat_locus.ggs_closed`). In dn's gauge
  dx/dlt = nth e^{2γ₁ atan x − γ₁ atan γ₁}, f = −2 ln nth − 2γ₁ (atan x − atan γ₁), φ = q e^{γ₁ atan γ₁}(atan x − atan γ₁), q = √2 r_th.
  A scale b multiplies r and lt (a symmetry of the equations), so #225's stall member (γ₁ = 0.048, r_th = 1.0028) is b = 1.0028/0.99885.
  `nth` is the lapse at the throat (1 for the members; 1.3 for the planted gauge case).
- **Solver (any n).** The static equations in dn's variables, integrated in |lt| on each side by DOP853 (rtol 1e-13): the state (r, r_l, ln N, φ)
  with r r″ = −(n−1)(r′² − 1) − r r′ N′/N, N′ = K/r^n, K = s_th r_th^{n−1}. Used at D = 5, where no closed form is in the repository.

A one-sided pulse is added on the "+" ray: a Gaussian ghost pulse (`dn._pulse`, xc = 3, w = 0.5, #40's family O). Its radius solves the constraint
r_ss + f_s r_s − (r/n) φ_s² = 0 by RK4 with the member's f_s and φ_s plus the pulse's, added to the member's exact r as RK4(A) − RK4(0), so that A = 0
is the exact member and the data are continuous in A. The evolution is #39's `dn.row_step`, unchanged, on #225's streamed triangle sweep
(`throat_locus.sweep`) with the locus of every slice t = const tracked.

### How τ, r_th and λ are read (as #225)

- **The locus:** on each slice t = (x⁺ + x⁻)/√2 = const the minimum of r (parabolic refinement), its position l and drift v = dl/dt.
- **τ:** the proper time on the locus, dτ = e^{−f/2} √(1 − v²) dt (`throat_locus.locus_series`). For the member the throat sits at lt = 0 and
  τ = nth t.
- **r_th:** the member's throat radius as built (the design value: 0.886697 at γ₁ = 0.5, 1.0028 at γ₁ = 0.048, 1.1 at D = 5). The locus's r_min
  in the reader's window is reported beside it.
- **λ:** the evolution is tuned by bisection of A (`threshold.bisect`, read-only): fate on the locus is collapse at r_min = 0.5 (−1) or
  expansion at r_min = 2 (+1), bracket (−0.01, 0.01), widened by 4 if it does not straddle, until hi − lo ≤ 1e-10. Every step is kept. The pair
  is the two ends (lo, hi) of the bracket after a step, d(τ) = r_min(hi) − r_min(lo) on the slices both runs have. λ is the OLS slope of
  ln |d| against τ over the window: τ ≥ 8 and 1e-9 ≤ |d| ≤ 1e-3, ending at the first slice above 1e-3. The pairs used are the bisection steps with
  1e-10 ≤ hi − lo ≤ 1e-8 (seven per job). 1/λ of a job is the mean over its pairs.
- **What the error bar is:** the spread (max − min)/mean of 1/λ over those seven pairs, that is over |A − A*| (a factor of 64 in the separation).
  It is not a statistical error and not a rigorous enclosure. The second spread is over h. The lifetime series, T = c + (1/λ) ln(1/|A − A*|)
  over |A − A*| from 1e-9 to 1e-5 (`threshold.fit_joint`), is a second reader of the same runs, reported and not a criterion.
- **Compared with:** T(γ₁) r_th, with T from `ellis_efold.py` method A (`throat_locus.efold_ggs`): T(1/2) = 0.75835715, T(0.048) = 0.844776, T(0) = 1/W = 0.846045.
  At D = 5 only the symmetric 1/W (#195) is known; the asymmetric value is the measurement.

### Cases and grids

| case | D | member | what it is | h |
|---|---|---|---|---|
| D4g05 | 4 | γ₁ = 0.5, r_th = 0.886697 | acceptance | 0.02, 0.01, 0.005 |
| D4g048 | 4 | γ₁ = 0.048, r_th = 1.0028 | acceptance, #225's stall member | 0.02, 0.01, 0.005 |
| D5a | 5 | s_th = 0.15, r_th = 1.1 | acceptance | 0.00707, 0.00354, 0.00177 (#225's h) |
| PS4 | 4 | γ₁ = 0, r_th = 1 | planted symmetric, 1/W = 0.846045 (#195) | 0.01, 0.005 |
| PS5 | 5 | s_th = 0, r_th = 1.1 | planted symmetric, r_th/W = 0.636667 (#195) | 0.00354, 0.00177 |
| PG4 | 4 | D4g05 with nth = 1.3 | planted gauge: τ = 1.3 t | 0.02, 0.01 |
| PV4 | 4 | D4g05 from the solver | the D = 5 builder planted at D = 4 | 0.02, 0.01 |

**Why s_th = 0.15 and r_th = 1.1 at D = 5:** #225's D = 5 stall member has s_th = 0.12 to 0.17 and r_th drifting 1.06 to 1.21. s_th = 0.15 is the middle of that
range and r_th = 1.1 is near the middle of its radii, so the planted member is the member whose e-fold #225's CMP1 (−1.9 %) compared with the
symmetric r_th/W. PS5 has the same r_th, so the ratio T(0.15)/T(0) at D = 5 is read at equal r_th.

### Checks, bars and the mutation of each (`static_member.py checks`, `analyze`)

| id | what | pass rule | mutation (fires) |
|---|---|---|---|
| EC, EC2 | the closed form satisfies the θθ, ll, scalar and tt equations (sympy, symbolic γ₁: *checked symbolically*); its returned derivatives equal centred differences | residual 0 identically; 1e-7 | `charge` (EC) |
| BC | **the D = 4 solver against `ggs_closed`'s closed form**: γ₁ = 0.5, 0.048 at r_th 1.0028, nth = 1.3, γ₁ = 0; r, r_lt, f, f_lt, φ, φ_lt at 2001 points on lt ∈ [−30, 30] | max difference ≤ 1e-9 | `asym_sign`, `charge` |
| SG | s_th > 0 gives f_lt < 0 on both sides (D = 5 solver, D = 4 closed form): the sign of the asymmetry, which T (even in γ₁) cannot see | sign | `asym_sign` |
| CN | the data (member + pulse A = 0.3) satisfy the constraint with `dn.constraints`' centred differences | order 2 ± 0.25 at three h | `cons_sign`, `data_shift` |
| ST | **the member stays static at second order**: at fixed t the departure from the exact member (sup over the nodes of the slice, of r, f, φ) of the A = 0 evolution falls by 4 per halving of h, at three h | observed order in [1.75, 2.25] at each halving, on the slices t = m/√2, m = 3 … 9 (D = 4) and t = 2 … 6 (D = 5) where the departure at the coarsest h ≤ 1e-2 and at the finest ≥ 1e-12 | `data_shift`, `charge` |
| PR | the reader on a planted pair: d = w[e^{τ/0.7} + 5 e^{−τ} cos 3τ] saturating at 0.2, τ = 0.86 t | 1/λ = 0.7 within 1e-4 | `tau_t`, `tau_sqrt2` |
| TE, TE0 | T(1/2) = 0.75835715 within 1e-7; T(0) = 1/W | | |
| A4 | **λ within 1 % of T(γ₁) r_th at D = 4**, γ₁ = 0.5 and 0.048, at every h run | ±1 % | `tau_sqrt2`, `rth_double`; `T_sym` (γ₁ = 0.5 only) |
| H4 | the two finest h agree | 0.5 % | |
| A5 | **at D = 5, 1/λ at the two finest h agree** | 0.5 % | |
| SP | the spread of 1/λ over the pairs of every job | ≤ 0.5 %, at least 3 pairs | |
| PM | planted symmetric members through the whole chain (data, tuning, pair, reader) | within 1 % of 1/W (D = 4) and 1.1/W (D = 5), every h | `tau_sqrt2`, `rth_double` |
| PG | planted gauge, nth = 1.3 (τ = 1.3 t): the same chain | within 1 % of T r_th | `tau_t`, `tau_sqrt2`, `rth_double`, `T_sym` |
| PV | solver-route data at D = 4 through the chain | 1/λ equals the closed route's within 1e-4 | |
| TU | **the time-unit mutations move 1/λ off T r_th**: `tau_t` on PG4, `tau_sqrt2` and `rth_double` on PG4 and D4g05 | by more than 2 % | (the check is the mutation) |

`tau_t` replaces τ by t. On the members nth = 1, so the lapse at the throat is 1 and τ = t: the mutation is silent on D4g05 by construction and
fires on PG4, which is why PG4 exists. `T_sym` is silent on D4g048: T(0.048) is 0.15 % from T(0), under the 1 % bar, so A4 at γ₁ = 0.048 tests r_th and the unit,
and A4 at γ₁ = 0.5 tests T(γ₁). The asymmetry's sign is not seen by any λ check (T is even in γ₁); BC and SG test it. The mutation targets (`MUTATIONS`) were computed
in the development runs: `checks --mutate=` for the first group, `analyze --mutate=` on the development record for the second.

Reported, not criteria: r_th(locus) against the design r_th, max |l| and |v| of the locus in the window (the member should not drift), T(0.15)/T(0) at D = 5 against
the same s_th at D = 4, the lifetime-series slope.

### Cost

Development timings: one evolution of the D = 5 finest grid (h = 0.00177) to t = 14 took 22 s, to t = 22 44 s; a job is 30 evolutions (D5a at h = 0.00354: 304 s) (bracket
(−0.01, 0.01) to 1e-10). Estimate for the set: D5a and PS5 at h = 0.00177 about 25 min each, everything else under 12 min each, about 100 CPU-min
in all, about 40 min on four lanes under `nice -n 10`: under the 2 h limit, so every job of the issue is run.

### Development runs that preceded this design (kept in raw `dev/`)

1. The builders: solver against closed form to 2e-12; constraint residuals of the data; the first scan of A at D = 4, γ₁ = 0.5, h = 0.02:
   A = 0 expands (the truncation error seeds the unstable mode), A* = −3.0e-4 at h = 0.02, A* ≈ −1.9e-5 at h = 0.005, +2.98e-4 at D = 5 (h = 0.00707). A* is the amplitude that cancels the mode's seed; it falls with h.
2. Bisections to 1e-10: D4g05 at h = 0.02, 0.005, D5a at h = 0.00707 (and a stopped run at 0.00354). The reader's pairs gave 1/λ = 0.6724 against T r_th = 0.67243 at h = 0.02 and 0.6313 (D = 5, r_th = 1.1).
   The pairs of width 7.6e-9 read 0.1 % higher than the narrowest, because the window then reached |d| = 3e-3 where the second order of the mode's amplitude shows. **The window's upper bound was lowered from 3e-3 to 1e-3 and the minimum number of window points from 200 to 100 after this** (before any run of record).
3. Mutations of `checks` (`asym_sign`, `charge`, `data_shift`, `cons_sign`, `tau_t`, `tau_sqrt2`) and of `analyze` on a development record of the coarse jobs (h = 0.02, 0.01 at D = 4; 0.00707, 0.00354 at D = 5): the targets in `MUTATIONS`.
   That record has one h of each of PS4 and PS5, so PM fails in it for want of two h (the deviations are +0.003 % and +0.001 %); the runs of record have two.

## Answer

**The planted asymmetric member's e-fold on the locus is T(γ₁) r_th at D = 4, and at D = 5 two h agree to 3e-5.** All 13 + 12 checks pass
(`static_member_output.txt`: `checks` exit 0, `analyze` exit 0). Every number below is *numerical evidence* except EC (*checked symbolically*).

| acceptance (issue #254) | result |
|---|---|
| the static member stays static at second order | departure at fixed t falls by 4.00 per halving at three h for γ₁ = 0.5, γ₁ = 0.048 and D = 5 (s_th = 0.15): orders 1.99 to 2.00 on every slice used (ST) |
| λ within 1 % of T(γ₁) r_th at D = 4 | 1/λ / (T r_th) − 1 = +0.052, +0.041, +0.027 % (γ₁ = 0.5, h = 0.02, 0.01, 0.005; 0.758357 r_th = 0.672433) and +0.004, +0.006, +0.003 % (γ₁ = 0.048; 0.844776 r_th = 0.847141) |
| at D = 5, 1/λ at two h agree within 0.5 % | 0.631324, 0.631305 at h = 0.00354, 0.00177: −0.003 % (h = 0.00707: 0.631269, −0.006 % from the finest) |

| member | h | 1/λ in τ | ± pair spread | T r_th | 1/λ / (T r_th) − 1 |
|---|---|---|---|---|---|
| D = 4, γ₁ = 0.5, r_th = 0.886697 | 0.02, 0.01, 0.005 | 0.672785, 0.672711, 0.672615 | 0.17, 0.04, 0.009 % | 0.672433 | +0.052, +0.041, +0.027 % |
| D = 4, γ₁ = 0.048, r_th = 1.0028 | 0.02, 0.01, 0.005 | 0.847172, 0.847192, 0.847171 | 0.005, 0.010, 0.005 % | 0.847141 | +0.004, +0.006, +0.003 % |
| D = 5, s_th = 0.15, r_th = 1.1 | 0.00707, 0.00354, 0.00177 | 0.631269, 0.631324, 0.631305 | 0.010, 0.021, 0.016 % | not known | |
| planted symmetric, D = 4, r_th = 1 | 0.01, 0.005 | 0.846072, 0.846104 | 0.011 % | 0.846045 (1/W) | +0.003, +0.007 % |
| planted symmetric, D = 5, r_th = 1.1 | 0.00354, 0.00177 | 0.636692, 0.636709 | 0.026, 0.021 % | 0.636667 (r_th/W) | +0.001, +0.004 % |
| planted gauge, D = 4, γ₁ = 0.5, nth = 1.3 | 0.02, 0.01 | 0.671778, 0.672318 | 0.040, 0.019 % | 0.672433 | −0.097, −0.017 % |

**T(γ₁) at D = 5.** T5 = 1/λ / r_th = 0.57391 at s_th = 0.15 (h = 0.00177), against 0.57883 for the symmetric member at the same r_th
(#195's 1/W: 0.57880): T(0.15)/T(0) = 0.9915 (0.9916 at h = 0.00354). At D = 4 at the same s_th (γ₁ = 0.1517) the ratio is 0.9857. The asymmetry lowers the D = 5 e-fold
by 0.85 %, less than at D = 4.

**Against #225's CMP1.** CMP1 compared 1/λ = 0.6013 with the symmetric r_th/W = 0.6130 at r_th = 1.0585, −1.9 %. The asymmetry correction at s_th = 0.15 is −0.85 %. #225's member at t = 6 had
s_th about 0.12 to 0.17 and a drifting radius. The correction scales roughly with s_th² (D = 4: T(γ₁) is even), so at s_th = 0.12 it would be about −0.5 %. This is an
interpretation, not a measurement: it leaves about −1 % of CMP1 that the static asymmetric member does not give (the drift of #225's member, `throat_locus.md`, is the candidate; it is task 3 of that note).

## What each control did

- **EC (checked symbolically):** the closed form satisfies the θθ, ll, scalar and tt equations identically for symbolic γ₁ with Q² = 2(1 + γ₁²); the charge ×1.1 does not (mutation `charge`).
- **BC:** the D = 4 solver against `ggs_closed`'s family: ≤ 2.7e-12 on all six fields (bar 1e-9). The solver then built D = 5. PV: the solver's data through tuning and reading give the closed route's 1/λ to 7e-7.
- **SG:** the sign of the asymmetry is tested by sign (T is even in γ₁); at D = 5 the mirror member is also static, so ST cannot see `asym_sign` there (BC and SG do).
- **PR, PM, PG:** the reader recovers a planted 0.7 to 2e-6; the planted symmetric members recover 1/W and r_th/W to 0.007 % at D = 4 and 0.004 % at D = 5 through the whole chain; the gauge case (τ = 1.3 t) recovers T r_th in τ to 0.1 %.
- **TU:** `tau_t` moves PG4 by −23.1 %, `tau_sqrt2` PG4 and D4g05 by +41.2 and +41.5 %, `rth_double` by −50.0 %. `tau_t` on D4g05 moves 1/λ by +0.02 %: the lapse at the member's throat is 1, so τ = t there.
- **Mutations:** each fires exactly its declared set (`checks --mutate=asym_sign charge data_shift cons_sign tau_t tau_sqrt2`, `analyze --mutate=tau_t tau_sqrt2 rth_double T_sym`, all exit 1; raw `analysis/`).

## Tuning

A*, the amplitude that cancels the unstable mode's seed, is the truncation error of the data and falls by 4.0 per halving of h (D4g05: −3.0012e-4, −7.4996e-5, −1.8747e-5; D5a: +2.9764e-4, +7.4405e-5, +1.8601e-5).
So the tuned member is the planted member to O(h²); the locus's r_th over the window is 0.886670 (design 0.886697), 1.002786 (1.0028) and 1.099946 (1.1), and the locus's position and drift stay below 2e-3 in the window.

## What disagrees or is not shown

1. The window's upper bound was lowered from 3e-3 to 1e-3 after a development run (design, item 2); the bar and the acceptance did not move.
2. A4 at γ₁ = 0.048 cannot see T(γ₁): T(0.048) is 0.15 % from T(0) (`T_sym` is silent there). A4 at γ₁ = 0.5 can (+11.6 %).
3. The 1/λ at D = 4 is 0.003 to 0.052 % above T r_th at every h and falls with h at γ₁ = 0.5 (0.052, 0.041, 0.027 %); inside the pair spread at h = 0.02 and 0.01 (0.17, 0.04 %), outside it at h = 0.005 (0.009 %). The cause is not separated here; the bar is 1 %.
4. The D = 5 asymmetric e-fold has no independent value: #195's 1/W is the symmetric one. The lifetime-series slope (a second reader of the same runs) is 0.63070 ± 0.00030 at h = 0.00177, 0.1 % below the pair value; at D = 4 it is within 0.02 % of the pair value at γ₁ = 0.048 and within 0.07 % at γ₁ = 0.5 (0.02 % at h = 0.005).
5. A development bisection (D5a, h = 0.00354) was stopped to stay within four processes; its lanes were repeated in the record. The jobs of the coarse development record are reproduced bit for bit by the record (the same A* brackets).
6. The pulse is a one-sided ghost pulse on the "+" ray only (as #40's family O); a pulse on the other ray, a normal-field pulse and other widths were not run.

## Files

`static_member.py`, `static_member_output.txt`, this note; raw `negative-mass-raw/I254-negative-mass-sprite2` (README, DESIGN.md, `runs/`, `analysis/`, `dev/`). Cost: 17 jobs, 65 CPU-min, 22 min wall on four lanes (D5a and PS5 at h = 0.00177: 18 and 19 min).

## Coordinator's review (#254)

- **Scope.** The branch adds this note, `static_member.py` and its output, and one line under `throat_locus.md`'s task 2.
  `dn.py`, `throat_locus.py`, `threshold.py`, `settled_mass_b.py` and `ellis_efold.py` are imported unchanged. The design
  was saved at 03:35:56 UTC, before the first run of record at 03:36:26. One development finding changed the reader before
  it was saved: the window's upper bound 3e-3 became 1e-3, and no bar moved. After the design, the code changed only by
  a print of A* in `analyze`.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10; raw `I254-negative-mass-sprite2/mac_review`). `checks` passes 12
  of 12 in 14 s, with the stored verdicts. `analyze` on the stored runs gives the stored lines, 13 of 13.
  `analyze --mutate=T_sym` fails A4_D4g05 and PG, as stored.
- **Reading.** At D = 4, 1/λ in the locus's proper time equals #151's T(γ₁) r_th to +0.03 to +0.05 % at γ₁ = 0.5 and
  +0.003 to +0.006 % at γ₁ = 0.048, with A* falling by 4 per halving. T(γ₁) comes from a linear eigenproblem that shares
  no code with the evolution, so the D = 4 agreement is an independent check of the reader and of the member as data. At
  D = 5 (s_th = 0.15, r_th = 1.1) the two finest h agree to 3e-5, and T₅(0.15)/T₅(0) = 0.9915.
- **Not independent at D = 5.** The D = 5 value shares `throat_locus.sweep` with #225, and no linear solve checks it.
  That the asymmetry explains about −0.85 % of #225's CMP1 of −1.9 % is an interpretation from s_th² scaling, not a run
  with #225's member. Both are follow-ups.
- **Status.** All the rates are *numerical evidence*. The closed form's field equations are *checked symbolically*.
