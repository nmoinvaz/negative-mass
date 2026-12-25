# Does V3's refit over the fourteen and X1–X3 predict a route at leverage above 1 in its design, blind? (#333)

The design is the first section below; the selection, the mutations and the results follow it ("Results" has the answer). Nothing above "Stage 1b" was edited after the first run of record.

Code: `settled_mass_route7.py`; output of record: `settled_mass_route7_output.txt`. Status words as in AGENTS.md: every number is *numerical evidence*.
Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, δ = 1e-8, M = r/2 on the apparent horizon, h = 0.005, M₀ = 0.223086.

## Design (written before any script, any selection and any run of this issue; copy at `~/out333/DESIGN.md`)

This section is not edited after the first run of record. Later sections (stage 1b: the selection and the freeze; stage 2: the mutation effects; results) are appended below it.

### 1. What is asked

Freeze five predictors, the route rule and the bars in one file (`FROZEN.json`, a copy of this section with the coefficients at full precision) before any member of the new route is evolved.
Select a route by the rule of §3 from stored data only. Run its three members at h = 0.01 and 0.005, then predict each member's settled mass M blind with the five frozen predictors.

**Acceptance (each can fail; issue #333):**

| id | criterion |
|---|---|
| A1 | each new member's M within 6e-5 of each frozen prediction, or the residuals reported with the member's leverage in each design |
| A2 | the frozen file exists, unmodified, with its sha256 printed, and every file of the route's runs is newer than it (the commit and push are the coordinator's: this agent has no credentials, so the pushed state is not checked here) |
| A3 | every check has a `--mutate=` whose effect is computed before it is declared |

### 2. The five predictors (frozen before the rule of §3 is applied)

The form is M_pred = r_th (M₀ + a γ₁ + b γ₁² + c ṙ_th), M₀ = 0.223086, at h = 0.005. The bar is 6e-5 for every predictor and member.

| key | reading | fitted over | (a, b, c) | from |
|---|---|---|---|---|
| V3X | ε = 1e-2, B = 0's offsets (r_th − 1 = −1.41156e-4, ṙ_th = −3.23968e-4) subtracted | the fourteen and X1–X3 (17) | issue: 0.2292, 0.1480, 0.5276 | `bl.make_fit` procedure of #317's post hoc 3 (`E.fit_pred` over the seventeen), full precision computed by `freeze`; must print as the issue's four digits (REP17) |
| V3 | the same | the fourteen | 0.22960639483387427, 0.1315486787876192, 0.5587343497009509 | `I317-mac/frozen_v3.json`, key `V3_1e-2`, copied unchanged |
| ALL24 | ε = 1e-3, REF reading, no subtraction | #343's 24 members | printed 0.22917, 0.29798, 0.71565 | #343's `plan_for` / `scan_fit`, plan `ALL.with` |
| ALL23 | the same | #343's 24 without e12 | printed 0.22849, 0.30721, 0.70870 | plan `ALL.noe12` |
| P15 | the same | the fifteen | 0.2296318924, 0.2834170383, 0.7657657062 | #295's frozen P4 (`s3.CRIT3["P4"]`) |

The fourteen are B0.025, B0.05, B0.1, B0.125, e7, e9, e10, e11, W1–W3, C1–C3 (`bl.FIT`); X1–X3 are #305's members. V3X is a description on points that include X, which is what makes the new route a blind test of it.
The five coefficient sets are not refitted after the route is read.

### 3. The route rule (written before it is applied; stored data only, no new tuning, no run)

**Candidates.** The TUNED lines of `I295-mac/dev/logs/tune_xc*_w*_h0.02*.log` and `I305-mac/dev/logs/tune_xc*_w*_h0.02*.log` (a later log of the same (x_c, w) replaces an earlier one), each with a stored h = 0.02 run
(#305's scan; #342's stage 1 lists the sixteen). **Excluded as used:** N (3.5, 0.75), X (4.0, 1.5), Y (5.0, 0.7), #320's (5.0, 1.0), #342's (4.0, 1.0), and W (3.0, 1.0), C (4.0, 0.5).

**A candidate counts if** (a) all three targets (γ₁ = 0.012, 0.048, 0.075) have a TUNED member, and the stored run reads at ε = 1e-2 and 1e-3 with finite (γ₁, r_th, ṙ_th, t_dep); and
(b) in the **seventeen-point design** (the seventeen members of V3X at ε = 1e-2, B = 0's offsets subtracted, design columns γ₁, γ₁², ṙ_th'; leverage L = aᵀ(AᵀA)⁻¹a) the largest of the three members' leverage,
read from the stored h = 0.02 run at ε = 1e-2 with the offsets subtracted, lies in [1.0, 2.2] (the issue's "above 1"; X2, X3 are at 2.2 and 3.5 in the fourteen's design).

**Selected:** the counting candidate with the largest S = L₁ + L₂ + L₃; candidates whose S is within 0.01 of the largest are ordered by the smaller largest |ṙ_th'|.

**Declared fallback** (if no candidate counts only because of the leverage band in (b)): the candidate that satisfies (a) with the largest of the three leverages in the seventeen-point design, if that is at most 2.2, same tie-break.
The pick is then reported with LEV7 **not met**, and the residuals are reported as for any other. If no candidate satisfies (a), or none is at most 2.2, I stop and report; no condition is relaxed further.
The offsets and the design are the frozen ones at h = 0.005; the rule reads h = 0.02 members for γ₁ and ṙ_th' only and evaluates no predictor and no M.

### 4. What I knew before this rule was written (stated, not hidden)

1. I read #342's note, its raw README and its script (read-only, from the unmerged branch). Its stage 1b table gives the leverage of the stored candidates in the **fourteen-point** design: (4.5, 1.0) largest 1.200, (5.0, 1.0) largest 1.942 (S 2.119, 3.281), every other unused candidate at most 0.763 (largest 0.542, 0.488, 0.454 at the three x_c = 2.5, 3.0 candidates).
   #313's P4-design table gives 1.13 and 1.85 for the same two.
2. #320 ran (5.0, 1.0): P4 missed all three members by more than the bar, up to 2.6e-4. #342 ran (4.0, 1.0): V3 held to 0.78 in leverage, and V3 misses X2, X3 at 2.2 and 3.5.
3. **I have not computed the leverage of any candidate in the seventeen-point design, nor any prediction on any candidate.** Adding X1–X3 to the design should lower the leverage of members near X in (γ₁, ṙ_th), which (4.5, 1.0) and (5.0, 1.0) are, so I expect the seventeen-point leverage of (4.5, 1.0) to fall **below** 1.0, and the fallback to act.
   This is a prior, not an input.
4. Because (5.0, 1.0) and (4.0, 1.0) are excluded, I expect the pick to be (4.5, 1.0) by the main rule or the fallback.
5. Prior (not a criterion): V3 (fourteen) misses the members of leverage above about 1 in its own design, V3X holds closer because X is in its fit; I do not know whether the third member passes 6e-5.

### 5. The checks (gating unless marked; a failure is reported as *not met* with its numbers, and no bar, rule or threshold is changed after the first run of record)

| id | what | can fail by |
|---|---|---|
| **PV3X, PV3, PA24, PN23, P15** (A1) | M − predicted within 6e-5 at all three new members, h = 0.005, each predictor; reported with each member's leverage in the fourteen-point and seventeen-point designs, γ₁, ṙ_th', the static fit's rms | the data (outcome checks) |
| **LEV7** | at h = 0.005, in the seventeen-point design, every new member's leverage ≤ 2.2 and the largest ≥ 1.0 | the data (outcome check) |
| **ORDER7, FRZ7** (A2) | every file of `runs/` is newer than `FROZEN.json` and than this section's copy; `FROZEN.json` equals the five predictors recomputed now from the stored runs (V3X, ALL24, ALL23 to 1e-9, V3 bit for bit with `I317-mac/frozen_v3.json`, P15 with #295's constants) and its sha256 of the route rule text equals the one recorded | a stale or edited frozen file, an out-of-order run |
| **REP17, REP317, REP343** | V3X's coefficients equal the issue's 0.2292, 0.1480, 0.5276 to half a unit of the last digit and #317's printed seventeen-point line (in-sample maximum 2.31e-5); V3 equals #317's printed line; ALL24, ALL23 equal #343's printed REF rows | a wrongly rebuilt fit |
| **RDREF** | `E.read` at ε = 1e-3 returns #343's REF reading and plateau M bit for bit on its 24 stored members | a different reader |
| **CFG7, CONS7, RUNS7** | the frozen file's constants (bar, M₀, h, ε, member counts), two code paths agree on the new runs (1e-12), every member reads at both ε with finite values | |
| **SEPY7** | each new member's r_th or ṙ_th at departure differs from each earlier route's curve at the same γ₁ (X, Y, #342's Z) by more than 5 times the member's own h difference (#313's SEPY rule) | a route that coincides with an earlier one |
| inherited (#313's code, unchanged, by import) | CFG, FAM0, RUNS, BR, STL, EVT, RC5, RC4, RC8, RH (≤ 5e-5), TGT (γ₁ within 3 % of its target), HST, FITQ (≤ 1e-4; #313's FITQ already fails on the stored Y and on the reproduction point X2, an inherited failure that is a result), LEVB (P4's design, outcome), SEP*, P4, REP5 (#305's X2 reproduced bit for bit), FRZ | |

### 6. Planted truth before real data (controls and pass criteria written first)

All run by `planted` before the freeze, on stored readings, and again inside `analyze`:

| id | planted case | pass |
|---|---|---|
| PPRED | #314's planted data through #343's fit and prediction code (`rf.check_ppred`) | #314's own criterion, unchanged |
| PL7_EXACT | for each of the five predictors, members that follow its form exactly (V3 and V3X with B = 0's offsets in their readings), through the analysis's prediction function | max \|M − predicted\| ≤ 1e-12 |
| PL7_A, PL7_C, PL7_OFF | the same with a × 1.05, with c × 0.8 and with the offsets × 1.5 at the test members | each fires: max miss > 6e-5 |
| **PL7_MISS** | a planted route whose three members miss V3X's prediction by the known amounts +1.2e-4, −9.0e-5, +3.0e-5 (members at the real stored Y readings), judged by the same verdict function as the real members | the recovered misses equal the planted ones to 1e-12; the verdict is *missed* at the first two and *held* at the third; the same with misses of ±5.99e-5 (held) and ±6.01e-5 (missed) |
| PLEV7 | the leverage function in the seventeen-point design equals the hat-matrix diagonal, and its sum over the seventeen training members is 3 (the number of parameters) | to 1e-9 |
| PBAND7 | the LEV7 decision on planted triples: (0.2, 0.5, 0.99) false, (0.2, 0.5, 1.0) true, (0.2, 0.5, 2.2) true, (0.2, 0.5, 2.21) false, (1.5, 0.1, 0.1) true | all five |
| inherited | #313's PMEM, PDEP, PTD, PFIT, PPRED4, PSEP3, PLEV, PBAND (`s3.check_planted`, `s4.check_plev`, `s5.check_pband`) | as theirs |

A planted control that fires on real data stops the work until the cause is known; no threshold is loosened.

### 7. Mutations (`--mutate=NAME`; effects are computed on the development part before they are declared, and each is run once at the record)

The **development part** runs the analysis, frozen file included, on the stored Y route of #313 (read only) as a stand-in for the new route, so no member of the new route is evolved to compute an effect.
New: `frozen_stale7` (V3X's a + 1e-6 after loading), `swap_triples` (ALL24 and ALL23 exchanged), `order_skew7` (the frozen file's time shifted by 9.5 years), `rd_eps7` (RDREF reads at 1e-2), `sepy_self7` (SEPY compares a member with itself), `lev7_hi` (the band's upper bound 1.0 → 0.5),
`lev7_lo` (lower bound 1.0 → 3.0), `no_member_dep7` (PL7_OFF's planted offset factor 1.5 → 1.0), `bar_shift7` (bar 1e-4 in CFG7), `cons_skew7` (M × (1 + 1e-9) in CONS7), `no_run7` (a member read treated as missing),
`miss_bar7` (PL7_MISS judged with a bar of 1e-3), `plev_trace7` (PLEV7's design is the fourteen's, not the seventeen's), `sel_design14` (the rule reads the fourteen-point design: `select` must change its selection or leverages), `v3x_is_v3` (V3X's coefficients replaced by V3's after loading).
From #317's and #313's drivers (unchanged code): `coef_a`, `coef_c`, `no_rscale`, `no_subtract`, `sub_sign`, `eps_swap`, `test_swap`, `no_speed`, `m0_shift`, `asym_sign`, `no_run`, `mass_exponent`.
Mutations whose effect cannot be computed in the time (3 h on this machine) are reported as *not computed*, not declared. A check that fails without a mutation cannot newly fire under one, so a mutation's declared set is read less the checks failing in the record's own baseline.

### 8. Runs, order and stop conditions

1. This section, saved. 2. `settled_mass_route7.py freeze` writes `FROZEN.json` (the predictors, the rule text, the bars; before `select`). 3. `select` (log kept; stored data only) writes `route.json`; `planted` runs; both before any run of the route.
4. Development part and its mutations (stage 2 appended). 5. Brackets at h = 0.005 and 0.01 (first sign change of the fate over A = 1e-4 × 2^k, #283's), `pstar`, `job`, `member` per point and h, `nice -n 10`, at most 4 processes, `OMP_NUM_THREADS=1`.
**Pilot:** the costliest member (the largest B, at h = 0.005) first, timed. If the six runs project beyond 2.5 hours, the projection goes into REPORT.md and h = 0.01 is run for all three first.
A single run not finished in 20 minutes is stopped (by PID) and reported. Logs are never overwritten. 6. `analyze` (record), then the mutations of record, then the post hoc blocks (gate nothing: the five predictors at the other readings, refits including the new route, the member's h change).
Raw output goes to `~/out333/raw/I333-negative-mass-sprite1/` (README first); `RAW_ROOT` of the imported modules is reassigned from `--raw` (`~/raw333/r`) after import, no imported file edited.
Route members are named U1, U2, U3 (the letter is unused in earlier notes).

## Stage 1b: the freeze and the selection (before any member of the route was evolved)

`planted` (`dev/planted_1.log`, exit 0, 16 checks, 18:58) ran first: #314's PPRED, PL7_EXACT, PL7_A, PL7_C, PL7_OFF, PL7_MISS, PLEV7, PBAND7 and #313's eight pass.
`freeze` (`dev/freeze.1.log`, exit 0, 18:59:00) wrote `FROZEN.json` (design sha256 368d7da2…): V3X (a, b, c) = 0.2292092702, 0.1480344618, 0.5275881417 (in-sample maximum 2.309e-5, leave-one-out maximum 3.124e-5),
V3 as #317 froze it, ALL24 0.2291699596, 0.2979825995, 0.7156500395, ALL23 0.2284901435, 0.3072079555, 0.7086964154, P15 as #295 froze it.
`select` ran after it (`dev/select.1.log` stopped on a bug in the JSON write, before any file was written; `dev/select.2.log` is the same selection, exit 0; stored data only, no M and no prediction).

**No stored candidate reaches leverage 1.0 in the seventeen-point design, as stage 1 expected (§4 item 3).** The design's training maximum is 0.581 (X3), mean 0.1765, sum 3.000000. Of the sixteen stored tunings:

| (x_c, w) | leverage in the seventeen-point design, γ₁ = 0.012, 0.048, 0.075 (stored h = 0.02, ε = 1e-2) | in the fourteen-point design | S (17) | note |
|---|---|---|---|---|
| **(2.5, 0.25)** | 0.045, 0.129, 0.385 | 0.054, 0.144, 0.542 | **0.558** | selected by the declared fallback (largest of the three leverages) |
| (2.5, 0.35) | 0.045, 0.126, 0.362 | 0.055, 0.138, 0.488 | 0.532 | |
| (3.0, 0.25) | 0.045, 0.122, 0.353 | 0.056, 0.131, 0.454 | 0.520 | |
| (4.5, 1.0) | 0.057, 0.174, 0.287 | 0.135, 0.784, 1.200 | 0.518 | the only candidate above 1 in the fourteen-point design; X's members (in the fit) take its leverage down to 0.29 |
| (3.5, 0.35), (4.0, 0.35), (3.5, 1.0), (4.5, 0.7), (4.0, 0.7) | largest 0.316, 0.301, 0.241, 0.244, 0.244 | | 0.475, 0.455, 0.413, 0.412, 0.402 | |
| (2.0, 0.25), (2.0, 0.35), (2.5, 0.7) | | | | rejected (a): no stall or no member at the three targets |

Not candidates (used): N (3.5, 0.75), X (4.0, 1.5), Y (5.0, 0.7), #320's (5.0, 1.0), #342's (4.0, 1.0). The primary rule found nothing in [1.0, 2.2]; the declared fallback picked **(x_c, w) = (2.5, 0.25), B = 0.0407, 0.08452, 0.1105** (γ₁ = 0.01192, 0.04779, 0.07436 and ṙ_th' = −1.48e-4, +6.82e-4, +2.54e-3 at ε = 1e-2 in the stored h = 0.02 runs; the third member's speed is the largest positive one of the stored candidates).
The members are named U1, U2, U3. (Seen at the runs: the third member's ṙ_th at ε = 1e-3, +1.99e-3 at h = 0.005, is above the fourteen's fitted range, which ends at +1.6e-3.)
**LEV7 (leverage in [1.0, 2.2] in the seventeen-point design) cannot be met by any stored candidate, so it is not met by construction; the pick has the largest leverage reachable from stored data (0.385, inside the training range of the design).**
The pick is a narrow pulse (w = 0.25) far from X's wide one (w = 1.5) and from Y, Z (#342), #320's: what it tests is the speed and the shape, not the leverage.
Brackets (`brackets.1.log`): h = 0.005 and 0.01 the same, U1 [0.0064, 0.0128], U2 [0.0256, 0.0512], U3 [0.0512, 0.1024].

**Development part** (`dev/ana_dev1.log`, `--part=dev`, the stored Y route of #313 as the stand-in, read only; 56 checks, 3 gating fail, 48 s): the failures at baseline are **FRZ** (#295's refit recomputed from the stored fifteen on this machine differs from its frozen
(a, b, c) by 1.8e-8 against the bar 1e-9; the plateau of B = 0 differs from M₀ by 1.8e-7, bar 1e-6: a difference between this machine's numerics and the Mac's that wrote the stored runs' fits; inherited, not changed; **a discrepancy, reported**), **FITQ** (the reproduction point X2's rms 1.5e-4, inherited, as in #313 and #342)
and **LEV7** (the stand-in's seventeen-point leverage is 0.05 to 0.24). Y under the five predictors: V3X −6.5e-6, −3.29e-5, −5.97e-5; V3 +3.2e-6, −5.8e-6, −3.02e-5; ALL24 +1.0e-6, −1.82e-5, −4.92e-5; ALL23 +3.5e-6, −1.51e-5, −5.25e-5; P15 +2.87e-5, +5.28e-5, +1.83e-5.

## Stage 2: the mutations and what is declared (written after the development runs, before the mutations of record)

The development part (`dev/ana_dev3.log`, the final code; `dev/ana_dev2.log` the same before the declared table was inserted: the same pass and fail set) fails FRZ, FITQ and LEV7 at baseline (above).
`dev/mut_a/` is a first pass made before the stand-in's SEP7Y reference (route X) was added, and is superseded (its runners were stopped by PID); the effects declared in `MUTATIONS` of `settled_mass_route7.py` are those of `dev/mut_b/`
(26 mutations, baseline `dev/ana_dev2.log`, exit 1 each, so each watched fire at least one check) and `v3_stale7` added after it (`dev/mut_b/v3_stale7.log`, fires FRZ7 and REP317, the one check the others did not reach).
`sel_design14` acts on `select` only: with the rule reading the fourteen-point design it selects (4.5, 1.0) by the main rule, S = 2.119, leverage 0.135, 0.784, 1.200 (`dev/select_mut_sel_design14.log`, exit 0): the effect is on the selection.
Checks that fail at baseline cannot newly fire under a mutation: FRZ, FITQ, LEV7 on the development part, and at the record also HST, REP5, PN23 (the declared set of a mutation is read less the checks failing in the record's own baseline, as in the script's `finish`).

| mutation | newly fires (development part) |
|---|---|
| `frozen_stale7` (V3X's a + 1e-6) | FRZ7 |
| `v3_stale7` (V3's a + 1e-6) | FRZ7, REP317 |
| `v3x_is_v3` (V3X's coefficients replaced by V3's) | FRZ7, REP17 |
| `swap_triples` | CFG7, FRZ7, REP343 |
| `order_skew7` | ORDER7 |
| `rd_eps7` | RDREF |
| `bar_shift7` | CFG7 |
| `cons_skew7` | CONS7 |
| `no_run7` | RUNS7 |
| `sepy_self7` | SEP7S, SEP7Y, SEP7Z |
| `lev7_hi`, `lev7_lo` | PBAND7 (LEV7 fails at baseline) |
| `no_member_dep7` | PL7_OFF |
| `miss_bar7` | PL7_MISS |
| `plev_trace7` | PLEV7 |
| `coef_a` | P15, P4, P4-ph, PA24, PL7_A, PL7_EXACT, PL7_MISS, PN23, PPRED4, PV3, PV3X |
| `coef_c` | P15, P4, P4-ph, PA24, PL7_C, PL7_EXACT, PL7_MISS, PN23, PPRED, PPRED4, PV3, PV3X |
| `no_rscale` | P15, P4, P4-ph, PA24, PL7_EXACT, PL7_MISS, PN23, PPRED, PPRED4, PV3, PV3X |
| `no_subtract`, `sub_sign` | FRZ7, PL7_EXACT, PL7_MISS, PV3, PV3X |
| `eps_swap` | FRZ7, PV3, PV3X |
| `test_swap` | CONS7, P15, PA24, PL7_EXACT, PL7_MISS, PN23, PV3, PV3X |
| `no_speed` | FRZ7 |
| `m0_shift` | FRZ7, PPRED |
| `asym_sign` | FRZ7, P15, P4, P4-ph, PA24, PMEM, PN23, PTD, PV3, PV3X, SEP7S, SEP7Y, SEP7Z, SEPC, SEPN, SEPW, SEPX, TGT |
| `mass_exponent` | CONS7, P4, P4-ph, RC4, REP5 |
| `no_run` | CONS7, HST, LEVB, P4, RH, RUNS, SEP7S, SEP7Y, SEP7Z, SEPB, SEPC, SEPN, SEPW, SEPX, TGT |

Every new check fires under at least one mutation except LEV7, which fails by construction (its decision, PBAND7, fires under `lev7_hi` and `lev7_lo`). The outcome checks PV3X, PV3, PA24, PN23, P15 fire under `coef_a`, `coef_c`, `no_rscale`, `no_subtract`.
Not covered: the inherited checks BR, STL, EVT, RC5, RC8, FAM0, CFG, FRZ, PFIT, PSEP3, PLEV, PBAND, REP5 other than through `mass_exponent`, and FITQ and HST, whose own mutations (#313's `bisect_early`, `evt_side`, `flux_sign`, `no_settle`, `w_scale` and others) were not rerun here (not computed; #313's declared effects stand for the code it owns).

## Results (the analysis of record: `settled_mass_route7_output.txt`, from `python3 settled_mass_route7.py analyze --part=record --rn=<raw>/runs_rn`, exit 1: 57 checks, 1 post hoc, 6 gating checks fail)

Raw folder `I333-negative-mass-sprite1` (`runs/` the six runs, `runs_rep/` and `runs_rep2/` the X2 reproduction and its repeat, `runs_rn/` the second realization, `mut/` the 27 mutations of record, `dev/`, `scripts/`).
Runs on a slow Linux machine (`negative-mass-sprite1`): the pilot (U3, h = 0.005) took 203 s, the X2 reproduction 196 s; the other five runs, on three lanes, took 4.4 minutes of wall time, so the projection to 2.5 hours never applied and h = 0.01 was not run first.

### Answer

**V3X, the refit over the fourteen and X1–X3 frozen before the route was selected, predicts the three members of the selected route to 5.6e-6, 1.5e-7 and 3.4e-5 (bar 6e-5), but the route has leverage 0.045, 0.129, 0.386 in V3X's design, not above 1.**
No stored h = 0.02 tuning reaches leverage 1.0 in the seventeen-point design (the largest is 0.385, then (4.5, 1.0) at 0.287; the design's training maximum is 0.581, because X2 and X3 are in it). The declared fallback picked (x_c, w) = (2.5, 0.25) (U1 to U3), a narrow pulse whose third member has the largest positive speed of the held-out members (ṙ_th = +1.99e-3 at ε = 1e-3, +2.54e-3 as ṙ_th' at ε = 1e-2; the fourteen's fitted range of ṙ_th ends at +1.6e-3).
So the test the issue asked for, leverage above 1 in the seventeen-point design, **was not run**; what was run is a blind prediction at leverage up to 0.386 in that design (0.545 in the fourteen-point design) and at a speed outside the fourteen's range.

| acceptance (issue #333) | verdict | numbers |
|---|---|---|
| each new member within 6e-5 of the frozen prediction, or the residuals reported with the leverage | **met for V3X, V3, ALL24, P15; ALL23 misses U3** | table below; the reported residuals are in it with the leverage in both designs |
| the frozen file committed and pushed before any new member is read | **not checked here** (no credentials: the coordinator commits) | ORDER7 passes: the 90 files of `runs/` (19:01:19 to 19:09:30) are newer than `FROZEN.json` (18:59:00), `ROUTE.json` (19:00:23) and `DESIGN.md` (18:54); `FROZEN.json` sha256 c45b52f6… |
| each check has a `--mutate=` whose effect is computed before it is declared | **met, 26 of 27 match at the record** | 27 mutations computed on the development part (`dev/mut_b/`), then declared in `MUTATIONS`; `swap_triples` differs (below) |
| leverage above 1 in the seventeen-point design (the issue's "What") | **not met, by construction** | LEV7 fails; see the route paragraph |

### The route and the members (h = 0.005)

The route is the Gaussian normal pulse of width 0.25 at centre 2.5 (family G, ghost pulse unchanged), B = 0.0407, 0.08452, 0.1105 (the stored h = 0.02 tuning of #305's scan; targets γ₁ = 0.012, 0.048, 0.075 hit to 0.62 %, 0.11 %, 0.09 %).

| point | B | p*ₕ | t_dep | γ₁ | r_th (ε = 1e-3) | ṙ_th (ε = 1e-3) | ṙ_th' (ε = 1e-2) | leverage (14) | leverage (17) | M | static-fit rms |
|---|---|---|---|---|---|---|---|---|---|---|---|
| U1 | 0.0407 | 7.96897e-3 | 13.341 | 0.011925 | 0.998918 | −2.294e-4 | −1.461e-4 | 0.054 | 0.045 | 0.225434 | 3.5e-6 |
| U2 | 0.08452 | 3.46408e-2 | 13.551 | 0.047949 | 1.005468 | +3.363e-4 | +6.844e-4 | 0.145 | 0.129 | 0.236273 | 1.4e-5 |
| U3 | 0.1105 | 5.91949e-2 | 13.756 | 0.074935 | 1.020351 | +1.990e-3 | +2.542e-3 | 0.545 | 0.386 | 0.248367 | 1.5e-4 |

M − predicted, bar 6e-5, every predictor frozen before the route was selected (`FROZEN.json`):

| predictor | fitted over | (a, b, c) | U1 | U2 | U3 | largest, fraction of the bar |
|---|---|---|---|---|---|---|
| V3X | 14 + X1–X3 (17), ε = 1e-2 | 0.229209, 0.148034, 0.527588 | −5.62e-06 | +1.50e-07 | +3.40e-05 | 3.40e-5, 0.57 |
| V3 | 14, ε = 1e-2 | 0.229606, 0.131549, 0.558734 | −3.47e-06 | −2.48e-06 | +1.61e-05 | 1.61e-5, 0.27 |
| ALL24 | 24, ε = 1e-3 | 0.229170, 0.297983, 0.715650 | −1.95e-05 | −1.22e-05 | +5.86e-05 | 5.86e-5, 0.98 |
| ALL23 | 23 (no e12), ε = 1e-3 | 0.228490, 0.307208, 0.708696 | −1.43e-05 | +1.62e-06 | **+7.19e-05** | 7.19e-5, **1.20, missed** |
| P15 | 15, ε = 1e-3 | 0.229632, 0.283417, 0.765766 | −1.14e-05 | −1.77e-05 | +5.01e-06 | 1.77e-5, 0.30 |

- **Not an error of the chain.** The chain's checks (BR, STL, EVT, RC5, RC4 to 1.3e-4, RC8, RH ≤ 1.1e-5, TGT, the separation checks against B, W, C, N, X, Y, #342's route and #320's route, CONS7, RDREF) pass.
- **h and roundoff.** M at h = 0.005 minus h = 0.01: −1.10e-5, −1.06e-5, −4.5e-6. At h = 0.01 the residuals are V3X −2.8e-6, +4.7e-6, +3.40e-5; ALL24 U3 +5.87e-5; ALL23 U3 +7.20e-5. The second realization (p*ₕ bisected from another bracket, p*ₕ differing by −7.9e-14, +2.5e-15, +3.0e-14) changes M by +4.3e-7, +5.5e-7, −9.3e-8 and no residual by more than that.
  **ALL24's pass at U3 has a margin of 1.4e-6, below the h change (4.5e-6) and above the roundoff change (1e-7)**; ALL23's miss is outside both (1.2e-5 over the bar).
- **The fits' own errors.** In-sample and leave-one-out maxima: V3X 2.31e-5 and 3.12e-5; V3 2.05e-5 and 2.97e-5; ALL24 9.9e-5 and 1.18e-4; ALL23 6.0e-5 and 8.8e-5; the fifteen's 5.5e-5 and 7.9e-5. The largest miss, U3 under ALL23 (7.2e-5), is inside ALL23's own leave-one-out maximum.
- **Where the misses sit.** All five predictors' largest residual is at U3, the member with the largest speed and leverage; the sign at U3 is positive for all five (M above the prediction), at U1 negative for all five, and mixed at U2.

### Held-out members (post hoc, gates nothing; descriptions)

M − predicted at every stored member outside the fits of all five predictors except X (in V3X's fit), with the leverage in each design and ṙ_th' (from `settled_mass_route7_output.txt`):

| route | members | leverage (14) | leverage (17) | V3X | V3 | ALL24 | ALL23 | P15 |
|---|---|---|---|---|---|---|---|---|
| N (#295) | N1–N3 | 0.07, 0.19, 0.33 | 0.05, 0.11, 0.26 | ≤ 1.5e-5 | ≤ 2.1e-6 | ≤ 3.4e-5 | ≤ 2.6e-5 | ≤ 2.2e-6 |
| X (#305; in V3X's fit) | X1–X3 | 0.29, 2.20, 3.50 | 0.08, 0.39, 0.58 | ≤ 1.45e-5 (in-sample) | **+3.3e-5, +7.3e-5, +7.7e-5** | +3.7e-5, +6.7e-5, +3.1e-5 | +3.6e-5, +6.0e-5, +1.4e-5 | +9.0e-5, +2.1e-4, +2.0e-4 |
| Y (#313) | Y1–Y3 | 0.10, 0.50, 0.78 | 0.05, 0.14, 0.24 | −6.5e-6, −3.3e-5, −5.97e-5 | +3.2e-6, −5.8e-6, −3.0e-5 | +1.0e-6, −1.8e-5, −4.9e-5 | +3.5e-6, −1.5e-5, −5.3e-5 | +2.9e-5, +5.3e-5, +1.8e-5 |
| #342's route | 3 members | 0.11, 0.53, 0.76 | 0.05, 0.14, 0.25 | ≤ 1.8e-5 | ≤ 1.5e-5 | ≤ 1.8e-5 | ≤ 1.8e-5 | ≤ 5.2e-5 |
| #320's route (5.0, 1.0) | 3 members | 0.17, 1.17, 1.94 | 0.06, 0.23, 0.38 | +1.7e-6, −1.6e-5, −4.7e-5 | +1.6e-5, +2.7e-5, +4.8e-6 | +3.9e-5, +1.3e-4, +1.3e-4 | +3.9e-5, +1.3e-4, +1.2e-4 | +7.9e-5, +2.5e-4, +2.6e-4 |
| U (this issue) | U1–U3 | 0.05, 0.15, 0.55 | 0.05, 0.13, 0.39 | −5.6e-6, +1.5e-7, +3.4e-5 | −3.5e-6, −2.5e-6, +1.6e-5 | −1.9e-5, −1.2e-5, +5.9e-5 | −1.4e-5, +1.6e-6, +7.2e-5 | −1.1e-5, −1.8e-5, +5.0e-6 |

- **V3 holds at #320's route, at leverage 1.17 and 1.94 in its own design, to 2.7e-5, and misses X2, X3 at 2.20 and 3.50 by 7.3e-5, 7.7e-5.** V3 and V3X were not fitted on #320's route, which was run before this issue by #320 against P4 only, so these are descriptions on stored members, not blind predictions of this run.
  Leverage in V3's design does not separate the members V3 misses from those it holds: the Spearman correlation of |residual| with the seventeen-point leverage over the 18 held-out and new members is +0.59 (V3X), +0.48 (V3), +0.42 (ALL24), +0.39 (ALL23), +0.38 (P15) (output). ALL24, ALL23 and P15 miss #320's route by 1.2e-4 to 2.6e-4 at the members of leverage 1.17 and 1.94 in V3's design.
- **Where leverage 1 is.** In the seventeen-point design the leverage stays below 1.0 for ṙ_th' between −1.1e-3 and +4.0e-3 at γ₁ = 0.075, between −2.55e-3 and +3.05e-3 at γ₁ = 0.048, and is above 1 at every ṙ_th' for γ₁ = 0.10 and 0.12 (the fourteen-point design: above 1 at every ṙ_th' at γ₁ = 0.10). The stored targets stop at γ₁ = 0.075, so a route at leverage above 1 in this design needs a target beyond it or a speed beyond X's.
- **Refits including U** (descriptions on points that include the tested ones): V3's procedure over the fourteen, X and U (20): (a, b, c) = (0.2291, 0.1495, 0.5306), in-sample 3.05e-5, with U3 at +2.4e-5.

### Controls that fail, and why

| check | result | cause |
|---|---|---|
| LEV7 (the largest leverage in [1.0, 2.2] in the seventeen-point design) | fails: 0.045, 0.129, 0.386 | no stored candidate reaches 1.0 (stage 1b); an outcome check |
| PN23 (ALL23 within 6e-5) | fails: U3 +7.19e-5 | the data; reported |
| **REP5** (#305's X2 reproduced bit for bit) | fails: p*ₕ differs by 1.7e-14 (relative 2e-12); dM +7.9e-8, d(γ₁, r_th, ṙ_th, t_dep) +5.3e-10, −5.4e-9, +8.5e-9, +3.8e-6 | the first 25 of the 42 bisection points are bit-identical to #305's stored run; the 26th, at a bracket narrower than about 2e-10, is the first to differ (in the lifetime T), and 12 of the 42 differ; **the same point run twice on this machine is bit-identical** (`rep_selfcmp.log`: points, p*, series, locus, member rows). So the difference is this machine's floating-point arithmetic against the Mac's, amplified by the critical sensitivity of the bisection; it is of the size of the roundoff realizations above (≤ 5.5e-7 in M), far below 6e-5. The check is #313's and is not loosened. **Runs on another machine differ from these by about that much.** |
| FRZ (#295's refit recomputed from the stored fifteen on this machine) | fails: |Δ(a, b, c)| 1.8e-8 against 1e-9; the plateau of B = 0 differs from M₀ by 1.8e-7 | the same platform difference in the readings of the stored runs; V3 recomputed here differs from #317's frozen coefficients by 1.3e-7; both are far below any bar, and the frozen coefficients are #317's and #295's own (FRZ7 passes, with V3 equal to the file bit for bit) |
| HST (#283's h agreement) | fails: γ₁ relative 8.4e-5, 9.6e-5, **1.04e-4** (bar 1e-4) | U3 is 4 % over the bar; the narrow pulse's member changes with h more than the earlier routes' (an outcome check) |
| FITQ (static-fit rms ≤ 1e-4) | fails: U3 1.46e-4 (and the reproduction point X2, 1.5e-4); U1 3.5e-6, U2 1.4e-5 | inherited; U3 has the largest positive speed |

### Mutations of record

27 mutations (`mut/`, baseline `analyze_record.4.log`, each exit 1 so each fired at least one check): **26 match their declared sets; `swap_triples` differs.** Declared CFG7, FRZ7, REP343 (computed on the development part, where the swapped triples both pass); at the record it also fires PA24,
because PA24 then uses ALL23's coefficients, which miss U3 by 7.19e-5. An outcome-check dependence on the data, as #342's `rdot_nolapse`; reported, not changed. Checks failing at the record's own baseline (FITQ, FRZ, HST, LEV7, PN23, REP5) cannot newly fire.

## What this says, and does not

- *Numerical evidence:* at D = 4, δ = 1e-8, h = 0.005, V3X (fitted over the fourteen and X1–X3) predicts the settled mass of a narrow-pulse route (x_c = 2.5, w = 0.25) at leverage 0.045 to 0.386 in its design and speeds ṙ_th' from −1.5e-4 to +2.5e-3 to 3.4e-5 at most; V3 (fourteen) to 1.6e-5; ALL24 to 5.9e-5 (0.98 of the bar, within the h change); the fifteen's P4 to 1.8e-5; ALL23 misses the third member by 7.2e-5.
- *Not shown:* any prediction at leverage above 1 in the seventeen-point design (no stored candidate has it); that V3X holds above the design's training maximum 0.581; that the result holds for another pulse shape, γ₁ above 0.075, D = 5, 6, δ ≠ 1e-8, h ≠ 0.005.
- *Not claimed:* a threshold in leverage at which V3 fails. The post hoc table has V3 holding at leverage 1.17, 1.94 and missing at 2.20, 3.50.

## Limits

- The selection came from the fallback, written in the design before the rule was applied (§3) and expected in §4 item 3; its pick has the largest leverage reachable from the stored tunings, not leverage above 1.
- Frozen-file order is checked by file times on this machine, not by a pushed commit.
- The first look at the pilot's logs (to time it) read the departure times of U3's member output and the number of bisection points; no M or prediction was read before the analysis of record.
- The cross-platform difference (REP5, FRZ) is of the size of a roundoff realization; the six runs here are one realization on this machine.

## Recommended tasks

1. *A tuned route at leverage above 1 in the seventeen-point design.* What: tune three members at γ₁ = 0.09, 0.105, 0.12 (leverage above 1 at every speed for γ₁ ≥ 0.10 in the output's post hoc table) on one stored pulse (e.g. (5.0, 0.7) or (4.5, 1.0)) at h = 0.02, write the rule first, freeze V3X, V3 and the triples as here, run at h = 0.01 and 0.005. Why: this issue could not test the one thing it asked for. Acceptance: each member within 6e-5 or the residuals reported with the leverage in both designs; a check that the target is reachable (all three stall) before the run. Needs new tuning. Depends on: this note.
2. *Where V3 fails, by speed rather than leverage.* What: on the stored held-out members (N, X, Y, #342's, #320's and U: 18 points), regress |M − V3| on ṙ_th' and γ₁ separately, with a planted case first; V3 holds at leverage 1.94 (#320) and misses at 2.2 (X). No run. Acceptance: a stated quantity orders the 18 misses better than the leverage's Spearman +0.48, fixed before it is evaluated, or the note says none was found.
3. *The same six runs on the Mac.* What: the coordinator reruns U1 to U3 at both h on the machine that wrote the stored runs and compares M with this machine's to 1e-6; the cross-platform difference of M in REP5 is 7.9e-8. Why: it measures the platform part of the roundoff realization on the new route, where ALL24's margin is 1.4e-6.

## Coordinator's review (#333)

Read: the saved design (raw `DESIGN.md`, 18:54 UTC), the freeze and the route (`FROZEN.json` 18:59, sha256 c45b52f6…, `ROUTE.json`
19:00), stage 2, the results and the diff. The 90 run files are dated 19:01 to 19:09, after all three. The files are those the
task names.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I333-negative-mass-sprite1/mac_review` (`run_review.sh` there), 70 s: `analyze --part=record` exit 1, without `--rn`, so
without the second-realization block. The check list equals the record's except FRZ and FRZ7, and the residual lines are equal.
`--mutate=swap_triples` exits 2 (differs), as on the sprite.

Remarks.
- **The issue's test was not run.** No stored h = 0.02 tuning reaches leverage 1 in the seventeen-point design: the highest is
  0.385. The issue's 0.17, 1.19, 1.85 for (5.0, 1.0) are leverages in #295's fifteen-point design, and the coordinator's brief
  repeated the issue's wording without checking that. The fallback rule was written before it was applied. The route it
  chose, (2.5, 0.25), is a weak test (leverage at most 0.386). Its third member's speed is above the fourteen's fitted range.
- **FRZ and FRZ7 each pass only on the machine that wrote their reference.** FRZ, #295's refit from the stored points against
  its Mac-made coefficients, fails on the sprite (1.8e-8) and passes on the Mac (3.4e-11). FRZ7, the triples recomputed against
  the sprite-made `FROZEN.json`, passes on the sprite and fails on the Mac: V3X differs by at most 6.3e-8. Both stay failed
  where they fail. The predictions move by about 1e-8, against the 6e-5 bar. REP5 (a bit-for-bit reproduction of #305's X2,
  M within 7.9e-8) is the same platform difference.
- **ALL23's miss at U3** (+7.19e-5) is larger than both the h change (4.5e-6) and the second realization (at most 5.5e-7).
  ALL24's pass there has a margin of 1.4e-6, smaller than the h change.
- **The script is not portable as written:** it reads `FROZEN.json`, `ROUTE.json` and `DESIGN.md` from `~/out333`, the
  sprite's path. The rerun linked `~/out333` to the raw folder. Not changed here.

Status: every number is *numerical evidence*. Over the 15 (member, predictor) pairs the issue's acceptance is met by reporting,
and the leverage criterion is not met.
