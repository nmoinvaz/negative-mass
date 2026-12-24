# Does the frozen prediction move with the member's own motion between ε readings? (#332)

Code: [settled_mass_trajectory.py](settled_mass_trajectory.py), a driver over #323's `settled_mass_eps_scan.py` (the reader `ref_read`, the planted stored runs, B0, the printed-number parsers),
#296's `settled_mass_eps.py` (`read`, the form's fit) and #317's `settled_mass_blind.py` (`make_fit`, `predict`, `leverage`, the fourteen), all imported unchanged; through them #313's, #305's, #295's, #283's, #266's and #267's scripts.
Stored runs only; nothing is evolved. Status words as in AGENTS.md: every number is *numerical evidence*. No sentence here says a result is new.
Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, δ = 1e-8, h = 0.005, M₀ = 0.223086.

## Design (written before any run of record; copy saved as `~/out332/DESIGN.md` at that moment)

Nothing below was changed after the first run of record. Staging, in order: (1) this section; (2) `--part=controls`: the controls and planted cases and the effect of every mutation on them, which compute no table of the
quantity; (3) the declared mutation effects (section "Controls and mutations", filled from step 2); (4) `--part=record`: controls, planted cases, then the table and the verdicts; (5) the mutations on the record.
One load of the stored runs and two readings (Y3 at ε = 1e-3 and 2e-2) were made before this section to see that the loaders work with `--raw`; no prediction and no quantity was computed.

### The quantity

For a member n read at ε (the reference reading: #266's `member_at` on the pair's mean profile at the first t where |odd|/r reaches ε, #267's `speed_at` there; imported through `settled_mass_eps_scan.ref_read`) the frozen V3 form is

    pred_ε(n) = r_th'(n, ε) · (M₀ + a_ε γ₁ + b_ε γ₁² + c_ε ṙ_th'(n, ε)),    r_th' = r_th − (r_th(B0) − 1),  ṙ_th' = ṙ_th − ṙ_th(B0)  both at the same ε,

with (a_ε, b_ε, c_ε) the least-squares fit of y = M/r_th' − M₀ over the **fourteen** (B0.025, B0.05, B0.1, B0.125, e7, e9, e10, e11, W1–W3, C1–C3; the fifteen without e12) at the same ε, as #317 froze it at ε = 1e-2
(`blind.make_fit`, `blind.predict`, unchanged). M is the plateau, one number per member. The quantity is

    D_n(a, b) = pred_b(n) − pred_a(n)    for the ε pairs (a, b) of {2e-3, 5e-3, 1e-2, 2e-2}: six pairs (three consecutive: 2e-3→5e-3, 5e-3→1e-2, 1e-2→2e-2).

This is #317's post hoc block 4 with ε = 1e-3 replaced by the pairs above. Because M is one number, D_n(a, b) = (M − pred_a) − (M − pred_b): the difference of two residuals (check IDENT).
Reported beside it, non-gating: D split into a **state part** pred_b(state_b) − pred_b(state_a) (the member's motion through the fit at b) and a **coefficient part** pred_b(state_a) − pred_a(state_a); the same D
with one fixed fit (the ε = 1e-2 fit applied to the readings at every ε, B0 at 1e-2 subtracted: `D_fix`).

Members. **The fourteen** (fit set), **N1–N3** (#295), **X1–X3** (#305), **Y1–Y3** (#313): 14 + 3 + 3 + 3 = **23** members. The 23 is the count of every verdict below. #317's text says 21; I cannot reproduce 21 as the
fourteen plus N plus X (that is 20). 21 = the fifteen (with e12) + N + X (the set before Y was stored), and 24 = all stored members; both are reported as sensitivity sets (S21, S24), **not** used for a verdict.
e12 is a table row (marked), because its D is a prediction by a fit that does not contain it.

### Readings and the 2e-2 reading

ε = 2e-3, 5e-3 and 1e-2 (and 1e-3, which block 4 needs) are the readings #323 printed for all 24 members; they must equal its printed member table before anything else is computed (REP323).
**ε = 2e-2 is the only new reading.** It was computed by #317's post hoc code for the fourteen, N and X, and printed there as residuals and in-sample errors, not as readings, and for Y not at all.
The 2e-2 readings are controlled by #317's printed V3 residuals at X1–X3, its largest N, its in-sample maximum and B0's offsets at 2e-2 (REP317E), and by the planted reader at 2e-2 (PRD2).

### Columns of the table (every pair, every member)

D, its two parts, D_fix; Δṙ_th, Δr_th, Δγ₁ between the readings (V3-corrected, the values that enter the form; the raw reading's Δṙ_th is also printed: it differs from the corrected by B0's change, common to all members);
leverage in the V3 design of the fourteen at ε = b (`blind.leverage`); the static fit's rms at each reading: FITQ's quantity, `settled_mass_route4.rms_at(entry, t_dep)`, the largest rms of the static-member fit among the stored rows
within 0.5 of the reading's departure time (#283's FITQ, the code the training scripts import), at ε = a, ε = b and their maximum. The fourteen's largest |D| per pair (their spread) is printed per pair.

### Acceptance and the rules written before the data

1. **CR1.** With S = 2.0e-5 (the issue's spread of the fourteen; it is #317's 2.01e-5 at the pair 1e-3→1e-2). **CR1-Y**: |D| ≤ S at each of Y1, Y2, Y3 at every one of the six pairs. **CR1-X**: |D| ≥ 2S = 4.0e-5 at each of X1, X2, X3
   at every one of the six pairs. CR1 = both. If it fails the table is the report. Non-gating beside it: the same rules with S taken as the fourteen's own largest |D| at that pair (the issue's 2.0e-5 may not be their spread at a pair
   other than 1e-3→1e-2; if the fourteen exceed 2.0e-5 at a pair that is printed as a discrepancy of the premise, not repaired), the rules at the three consecutive pairs only, and N1–N3 against S.
2. **CR2.** Spearman ρ (scipy `spearmanr`, average ranks) between |D_n| and |Δṙ_th'(n)| over the 23 members, at each of the six pairs; **ρ ≥ 0.8 at all six**. Non-gating beside it: the same on the raw Δṙ_th; the pooled value (23 × 6);
   ρ over S21 and S24; ρ of |D| against |Δr_th|, |Δγ₁|, leverage and the rms (the question "motion between readings rather than leverage" is read from these side by side).
3. A mutation per check; its effect is computed in step 2 before it is declared.

Exit codes. Without a mutation the script exits 1 if any check fails, outcome checks included (CR1, CR2: "can fail"); 0 otherwise. Controls and planted checks always run first and all of them are evaluated; **if one fails on the stored data the
table is not computed** (the work stops until the cause is known; no threshold is changed to make a control pass). With `--mutate=NAME` the exit code is 1 when the mutation newly fires exactly its declared set, 3 when the fired set differs from the declared one,
4 when it fires nothing; the printed line says MATCH or DIFFERENT. A mutation never exits 0.

### Controls (stored data; all gating, all before the table)

| id | what must hold |
|---|---|
| CFG | M₀ = 0.223086 equals B0's plateau to 1e-6; the fourteen are those of #317; the 23 and the six pairs; S = 2.0e-5, factor 2, ρ bar 0.8 |
| RUNS | every member and B0 reads finite at ε = 1e-3, 2e-3, 5e-3, 1e-2, 2e-2 |
| RDR | `ref_read` (used here) equals #296's `E.read` (through #317's `load_stored` for X, Y) in t_dep, γ₁, r_th, ṙ_th and M to 1e-12 at every member and ε (what the two share is the `member_at`/`speed_at` calls) |
| REP323 | the readings at ε = 1e-3, 2e-3, 5e-3, 1e-2 (γ₁, r_th, ṙ_th, t_dep; 24 members) equal #323's printed member table to half a unit of the last printed digit (384 numbers) |
| B0CTRL | B0's t_dep, r_th − 1, ṙ_th at 1e-3, 2e-3, 5e-3, 1e-2 **and 2e-2** equal #296's printed table (`parse296_b0`) to half a unit |
| RMSCTRL | the rms of FITQ's quantity at ε = 1e-3 of all 24 members and B0 equals the printed rms(fit) of #313's output (3 digits) to half a unit |
| FRZ317 | the V3 fit at ε = 1e-2 over the fourteen equals #317's frozen (a, b, c) (`I317-mac/frozen_v3.json`) to 1e-9 and B0's offsets to 1e-12 |
| REP317 | the frozen prediction at ε = 1e-2 equals #317's printed values: (a, b, c), in-sample and leave-one-out maxima, X1–X3 (r_th', ṙ_th', M, predicted, M − predicted) and N1–N3's M − predicted, to half a unit of the last printed digit |
| REP317D | D at the pair 1e-3→1e-2 for the fourteen, N and X (20 numbers) equals #317's block 4 to half a unit of its two digits (this tests the quantity's definition at a pair #317 printed) |
| REP317E | at ε = 2e-3, 5e-3, 2e-2: V3 residuals at X1–X3, the largest N and the in-sample maximum equal #317's post hoc block 2 (3 and 2 digits); B0's offsets (this tests the fits and the new readings at 2e-2) |
| IDENT | D equals (M − pred_a) − (M − pred_b) computed by `settled_mass_eps_scan.scan` (a different fit and prediction code, `s3.fit`) from `reading_sets`' V3 readings, to 1e-10, all members and pairs |

### Planted cases (through the same code, controls and pass rules written here)

- **PRD2** (reader at 2e-2): #323's `check_prd` (planted pairs with a second-order part −1.41 ε² and drift, four trajectories, h = 0.01 and 0.005), its GRID set to (2e-2,): the planted reading equals the independent expectation
  within #323's bars (t_dep 2e-5, γ₁ 1e-5, r_th 1e-7, ṙ_th 5e-6; WJ's γ₁ and r_th). Reported, not gating: the reading against the exact analytic value.
- **PLD** (the quantity and the rank, closed form): 24 synthetic members at the stored names, per-ε readings given directly to the table code (M per ε is the planted form value, so the fourteen are fitted exactly at every ε:
  the planted (a, b, c) = (0.2296, 0.1315, 0.5587)), B0 and a common offset (−1.41 ε², −3.24 ε²) at every reading; per member a planted drift of ṙ_th' of distinct size, ≥ 8 % apart, signs mixed, u(ε) = (0, 0.3, 0.7, 1.0) × the member's d_n;
  γ₁ and r_th' fixed. Known: D_n(a, b) = r_th' c d_n (u_b − u_a) to 1e-12 (check at all six pairs), ρ(|D|, |Δṙ_th'|) = 1 exactly at all six pairs; the **raw** ρ against the planted raw Δṙ_th is given by an independent
  rank formula (1 − 6Σd²/(n(n²−1)) on `argsort`-ranks) and must equal the code's to 1e-12. The planted X-like (d ≥ 3e-4) and Y-like (d ≤ 3e-5) members pass CR1 on this plant, as designed.
- **PLD-anti** (the Spearman rule must fail): the same, but the drift is in γ₁ (|Δγ₁| ranks reversed against |Δṙ_th'|, the ṙ_th' drift 1e-3 of the γ₁ part). Known by construction: ρ = −1 at all six pairs. The code's ρ equals −1 to 1e-9 and CR2's rule returns **fail**.
- **PLR1** (rule of CR1): fixed arrays: a pass case (Y ≤ 1.5e-5, X ≥ 5e-5, all pairs) returns met; fail cases each return not met in exactly the declared half: one X at one pair 3.9e-5; one Y at one pair +2.1e-5; one Y at one pair −2.5e-5 (sign).
- **PLR2** (rule of CR2): block reversals of the rank vector of 23 (n(n²−1) = 12144): reversing 10 ranks gives ρ = 1 − 6·330/12144 = 0.8370 (must pass), 12 ranks gives 1 − 6·572/12144 = 0.7174 (must fail). The code's ρ equals these to 1e-12.
- **PLE** (end to end through readers): #323's 24 planted stored runs (`planted_set`, `planted_entry`; drift, second-order part −1.41 ε², the planted B0, M from P4's form at the true state at 1e-3), through `ref_read`, the V3
  fits over the 14 (p8 dropped as e12) and D at the six pairs of the new grid. Expected: an independent implementation (`planted_truth`'s root-found departure and interpolated rows, normal equations) agrees to 1e-6 (#323's PL2 bar);
  its largest D is printed so that the test is not vacuous (must exceed 1e-5).

### Mutations (names declared here; the effect of each is computed in step 2 and written into the section "Controls and mutations")

`sub_off` (no V3 subtraction in the fits and predictions), `b0_stale` (B0's offsets at 1e-3 for every ε), `fit_fixed` (the ε = 1e-2 fit for every reading), `sign_flip` (D = pred_a − pred_b), `keep_e12` (fit over the fifteen),
`m0_shift` (M₀ = 0.223095), `test_swap` (the M of N, X, Y rolled by one), `rd_eps_swap` (#323's reader reads 1e-2 at 1e-3), `rd_dep_eps` (reader's departure criterion × 10), `rms_scale` (rms × 10), `rho_signed` (ρ on the signed Δṙ_th'),
`rho_shuffle` (|Δṙ_th'| rolled by one member before ρ), `bar_spread` (S = 4.0e-5), `bar_factor` (factor 1), `bar_rho` (0.5), `no_abs` (|D| not taken in CR1), `pair_drop` (CR1 over five pairs, the last dropped).
Each is meant to fire the check its name aims at; the others it fires are listed from the computation, not from this guess.

### Limits written before the run

- One reading (the reference reading, ε = 1e-3 to 2e-2), h = 0.005, δ = 1e-8, D = 4; the fits are over the fourteen at each ε (the form's coefficients move with ε: #317), so D contains a coefficient part.
- Y1–Y3 were stored after #317 froze its fit; #317's block 4 had no Y.
- What is read from D is a description of the form along each member's own trajectory; it is not a cause of #305's miss (*conjecture* if stated as one).

## Departures from the design, found by the first controls run (before any table was computed)

The first `--part=controls` run (`dev/controls_base.1.log` in the raw folder, 19:03) failed three checks on the stored data. None changed a pass rule of CR1 or CR2. What each is, and what was done:

- **REP317E: a bug in my parser** (the in-sample column of #317's block 2 was read from the wrong field: it compared with the largest N of the unsubtracted fit). Fixed in the script; the other 18 numbers of that check
  had passed.
- **FRZ317 fails as designed.** The V3 fit at ε = 1e-2 over the fourteen differs from #317's `frozen_v3.json` by 1.5e-9, 2.4e-8, 4.1e-8 in (a, b, c) against the bar 1e-9 (the bar was copied from #317's same-machine check).
  B0's offsets agree to 1e-17, REP317 (26 printed numbers) and REP317D (20 printed D) pass, and the readings of all 24 members equal #323's printed table to its digits. All five frozen fits differ the same way (coefficients by 3e-8 to 5e-8, in-sample maxima by 5e-14 to 1e-10), the
  inputs hash of the stored readings is not #317's, and the design matrix has singular values 0.183, 3.1e-3, 1.1e-3: a perturbation of y of 2e-11 moves the coefficients by 3e-8 (measured on this design, 20 draws; raw `scripts/frz.py`, `dev/diag_frz.log`; the five fits: `scripts/frz2.py`, `dev/diag_frz2.log`), so inputs that differ from the Mac's at the 1e-11 level
  (bit-level platform differences in the readings) explain it. That is a cause consistent with the numbers, **not isolated** (the Mac's unrounded inputs are not stored). FRZ317 stays in the script as designed and stays FAIL in the output; it is listed in `KNOWN` and does not
  stop the table. A prediction-level check, **FRZ317P** (gating), was added before any table: the predictions at ε = 1e-2 of all 24 members from this fit and from #317's frozen coefficients on the same states differ by at most 1e-9, a bar derived from the measured coefficient
  differences (worst case 5e-10), not from the data.
- **PRD2 fails as designed**, at h = 0.01 and 0.005: the planted reading's ṙ_th at ε = 2e-2 is 1.25e-5 (h = 0.01) and 5.1e-6 (h = 0.005) below the independent expectation, against #323's bar 5e-6 (it was 2e-6 at ε = 1e-2 and h = 0.01). γ₁, r_th and t_dep pass. The expected value is #267's window
  estimator evaluated exactly at the true departure; the reader interpolates the same estimator from the grid. Diagnostic (raw `scripts/prd.py`, `dev/diag_prd.log`): the estimator evaluated at the reader's own t_dep equals it at the true departure to 1e-18, so the difference is the reader's grid evaluation and interpolation of the
  local slope, not the departure time; it is the same for the four planted trajectories (1.25e-5 each) and falls from h = 0.01 to 0.005 by 2.4 times. A reading error that is the same for every member is removed by V3's subtraction of B0's reading (the planted B0 has the same second-order part),
  and **PLE passes** (the planted stored runs through the reader, the V3 fits and D at the six pairs equal an independent implementation to 3.6e-8, bar 1e-6, expected D up to 6.2e-5). PRD2 is listed in `KNOWN`: printed FAIL, in the exit code, not stopping the table. Whether the same bias is common to
  real members at ε = 2e-2 is not tested here; D at the three pairs that end at 2e-2 carries up to c × 5e-6 = 3e-6 if it is not (*conjecture* for the size; the planted bias is the same at all trajectories).

These three are the only changes made after the first run. They were made before the second controls run and before any table.

Two more changes, both to mutations and before the record: `rd_dep_eps` was a factor 10 in the design and crashed (`numpy.linalg.LinAlgError` in the fit: ε × 10 = 0.2 is beyond the stored rows, which end at 0.1; log `dev/mut/rd_dep_eps_x10_crashed.log`),
so it is a factor 2; `no_run` (W1 at ε = 1e-2 treated as missing) was added because RUNS had no mutation.

## Controls and mutations (effects computed on `--part=controls` against its unmutated log, before the record)

Unmutated `--part=controls` (`dev/controls_base.2.log`): 18 checks (CFG, RUNS, RDR, REP323, B0CTRL, RMSCTRL, FRZ317, FRZ317P, REP317, REP317D, REP317E, IDENT, PRD2, PLD, PLD-anti, PLR1, PLR2, PLE); 16 pass, FRZ317 and PRD2 fail
(known, above), exit 1. Printed-number reproductions pass: 384 readings of #323's member table, 25 of #313's rms(fit), B0's offsets at five ε, 26 numbers of #317's record, 20 of its block 4, 21 of its block 2 (which covers the new ε = 2e-2 fits).
The planted checks pass: PLD (D to 6.0e-17 of its closed form; ρ = 1 and the raw-reading ρ recovered), PLD-anti (ρ = −1, CR2's rule fails as it must), PLR1, PLR2 (ρ = 0.8370 passes, 0.7174 fails), PLE (end to end, 3.6e-8 against an independent implementation, expected D up to 6.2e-5).
The mutation runs exit 5 ("effect not declared") at this stage; with the effects below declared in the script a run exits 1 when the newly fired set equals the declared one. FRZ317 and PRD2 fail without a mutation, so no mutation can newly fire them
(no mutation of theirs is claimed). CR1 and CR2 are outcome checks; their rules are tested by PLR1, PLR2, PLD and PLD-anti, whose mutations are `bar_*`, `no_abs`, `pair_drop`, `rho_*`.

| mutation | what it breaks | newly fires (computed on `--part=controls`, then declared) |
|---|---|---|
| `b0_stale` | B0's offsets at 1e-3 for every ε | FRZ317P, IDENT, REP317, REP317D, REP317E |
| `bar_factor` | factor 1 | CFG, PLR1 |
| `bar_rho` | ρ bar 0.5 | CFG, PLR2 |
| `bar_spread` | S = 4.0e-5 | CFG, PLD, PLR1 |
| `fit_fixed` | the ε = 1e-2 fit for every reading | IDENT, PLD, PLD-anti, PLE, REP317D |
| `keep_e12` | fit over the fifteen | FRZ317P, IDENT, REP317, REP317D, REP317E |
| `m0_shift` | M₀ = 0.223095 | CFG, FRZ317P, PLE, REP317, REP317D, REP317E |
| `no_abs` | \|D\| not taken in CR1 | PLD, PLR1 |
| `no_run` | W1 at 1e-2 treated as missing | RUNS |
| `pair_drop` | CR1 over five pairs | PLR1 |
| `rd_dep_eps` | reader's departure criterion × 2 | B0CTRL, FRZ317P, IDENT, RDR, REP317, REP317D, REP317E, REP323, RMSCTRL |
| `rd_eps_swap` | reader reads 1e-2 at 1e-3 | B0CTRL, FRZ317P, PLE, RDR, REP317, REP317D, REP323 |
| `rho_shuffle` | \|Δṙ_th'\| rolled by one member | PLD, PLD-anti, PLR2 |
| `rho_signed` | ρ on signed Δṙ_th' | PLD, PLD-anti, PLR2 |
| `rms_scale` | rms × 10 | RMSCTRL |
| `sign_flip` | D = pred_a − pred_b | PLD, PLD-anti, REP317D |
| `sub_off` | no V3 subtraction in fits and predictions | FRZ317P, IDENT, PLD, PLD-anti, PLE, REP317, REP317D, REP317E |
| `test_swap` | M of N, X, Y rolled by one | RDR, REP317, REP317E |


## Answer

**Neither acceptance rule is met; the table is reported.** The frozen V3 prediction for X moves more between readings than it does for the fourteen and N, but |Δṙ_th'| does not rank the members' movement.

- **CR1 not met.** Y1–Y3 stay within S = 2.0e-5 at all six ε pairs (largest 1.64e-05, Y1 at 2e-3 → 2e-2). X is not at least 2S = 4.0e-5 at every pair: the smallest |D_X| is 1.06e-05 (X1, 5e-3 → 1e-2). X1–X3 are all at least 4.0e-5
  only at 2e-3 → 2e-2 (4.63e-05, 7.56e-05, 7.41e-05). At the pair #317 printed, 1e-3 → 1e-2, they are +4.4e-05, +1.0e-04, +6.7e-05 (reproduced, REP317D).
- **CR2 not met.** Spearman ρ(|D|, |Δṙ_th'|) over the 23 members is +0.523, +0.453, +0.296, +0.402, +0.057, +0.052 at the six pairs (minimum 0.052; pooled over the 138 points +0.395; S21 and S24 and the raw Δṙ_th give the same picture).
- **The fourteen's own spread is not 2.0e-5 at the tested pairs.** Their largest |D| is 7.95e-06, 1.17e-05, 1.85e-05, 4.82e-06, 1.14e-05, 7.02e-06 at the six pairs; 2.0e-5 holds only at 1e-3 → 1e-2 (2.01e-05), a pair that is not one of the six. With S taken as the fourteen's own largest |D|
  at each pair (not gating), X is at least 2S at all six pairs (the smallest ratio of X's smallest |D| to S is 2.05, at 1e-2 → 2e-2), and Y is within S at four pairs, not within at 5e-3 → 1e-2 (5.33e-06 against 4.82e-06) and 1e-2 → 2e-2 (7.78e-06 against 7.02e-06).
- **N1–N3** stay at or below 7.0e-06 at every pair.

| acceptance (issue #332) | verdict | numbers |
|---|---|---|
| Y1–Y3 within the fourteen's spread (2.0e-5) at every ε pair tested | **met** | largest |D_Y| 1.64e-05 over six pairs |
| X at least 2 times that spread at every ε pair tested | **not met; table reported** | smallest |D_X| 1.06e-05 against 4.0e-5; met at 2e-3 → 2e-2 only |
| Spearman ≥ 0.8 of |D| with |Δṙ_th| over the 23 members | **not met; correlation reported** | ρ 0.052 to 0.523 at the six pairs |
| each check has a `--mutate=` whose effect is computed before it is declared | **met for the controls and planted checks**; CR1 and CR2 through their planted rule checks | 18 mutations, effects computed on `--part=controls` (`dev/mut/`), declared in the script, then 18 of 18 MATCH on the record (exit 1 each) |

The verdict set is the 23 (fourteen, N1–N3, X1–X3, Y1–Y3). #317's "21" is the fifteen (with e12) plus N plus X; it is reported as S21, and S24 is all stored members. Neither is a verdict.

## What was run

- `python3 settled_mass_trajectory.py analyze --raw=~/raw332/r --part=controls` (controls and planted cases, 215 s, exit 1: FRZ317 and PRD2 known-firing), then the 17, later 18, mutations on it; then `--part=record` (195 s, exit 1: FRZ317, PRD2, CR1, CR2 fail),
  then the 18 mutations on the record. Output of record: [settled_mass_trajectory_output.txt](settled_mass_trajectory_output.txt). Raw logs: negative-mass-raw folder `I332-negative-mass-sprite2` (README, `dev/`, `record/`, `mut/`, `scripts/`).
- Reading: the reference reading of #323 at ε = 1e-3, 2e-3, 5e-3, 1e-2, 2e-2 (`ref_read`); the form's fits: #317's `make_fit` (V3, M₀ = 0.223086, over the fourteen) at each ε; D, its state and coefficient parts, the leverage, the rms of FITQ's quantity, six pairs, 24 rows (e12 marked).
- Independence: IDENT recomputes D from `settled_mass_eps_scan.scan` (`s3.fit`, its own V3 readings); RDR compares the reader with #296's `read`. The two readers call the same `member_at` and `speed_at`; the fits share least squares. The rest of what is checked is printed numbers of #296, #313, #317, #323.

## The table in words (every number is in the output file)

- **D is the remainder of two large parts.** For the pair 1e-2 → 2e-2, X3: the state part (the member moved through the fit at 2e-2) is +2.00e-04 and the coefficient part (the fit moved at the member's earlier state) is −1.70e-04, D = +2.98e-05; N3: +3.43e-04 and −3.40e-04, D = +2.98e-06; W3: +3.24e-04 and −3.17e-04.
  The refit absorbs most of every member's motion; what is left is D. The same prediction with one fit for all readings (Dfix) is −2.6e-4 to −6.6e-4 at the 23 members at this pair (e12 −9.05e-4), so the coefficient part is not a small correction.
- **Δṙ_th' ranks D poorly.** At 1e-2 → 2e-2 |Δṙ_th'| is largest, among the 23, at X3 (4.44e-04), Y3 (2.98e-04), X2 (2.96e-04), and |D| is largest at X3, X2, X1 (2.98e-05, 1.82e-05, 1.44e-05; e12, outside the fit and the 23, has −3.48e-04).
  Members with |Δṙ_th'| of 1.5e-04 to 2.3e-04 (B0.125, e7, W3, C3, N3) have |D| at most 7.02e-06.
- **Leverage and the rms rank D no better.** ρ(|D|, leverage) is +0.633, +0.619, +0.432, +0.540, +0.202, +0.166 and ρ(|D|, rms) +0.632, +0.592, +0.354, +0.325, +0.103, −0.047 over the six pairs; |Δr_th'| +0.519, +0.512, +0.368, +0.292, +0.294, +0.089; |Δγ₁| +0.329, +0.313, +0.106, +0.235, −0.006, −0.028.
  None reaches 0.8. At every pair leverage ranks D better than Δṙ_th' does.
- **e12** (outside the fit; the member whose pair mean carries a first-order mode, #318) has D = −3.6e-04 at 1e-3 → 1e-2 and −3.5e-04 at 1e-2 → 2e-2, 3.5 and 11.7 times X's largest at those pairs.

## Error bars (kept separate, not mixed)

| kind | what | size |
|---|---|---|
| value | plateau mean over the last 1.0 of x⁺, h = 0.005, δ = 1e-8 | stored runs |
| refit | the fourteen's in-sample error at each ε (V3) | 2.0e-5 at 1e-2, 3.1e-5 at 2e-3, 1.6e-5 at 2e-2 (REP317E reproduces #317's) |
| reading, estimator | planted: the reader's ṙ_th at ε = 2e-2 against the independent expectation (PRD2) | 5.1e-6 (h = 0.005), 1.25e-5 (h = 0.01), the same at four trajectories; times c = 0.56 up to 3e-6 in D if it is not common to all members |
| reading, definition | ε itself (this note's subject) | D |
| platform | #317's frozen coefficients against this machine's refit | 4.1e-8 in c, 1.2e-10 in the predictions (FRZ317P) |
| rank | Spearman ρ over 23 members | no interval computed; the ρ near 0.05 and 0.5 are far from 0.8 on any reading of 23 points |

## What this says, and does not

- *Numerical evidence:* the frozen V3 prediction for X1–X3 moves by 1.1e-05 to 7.6e-05 between readings in the ε range 2e-3 to 2e-2, by 2.1e-05 to 3.4e-05 between consecutive early readings, more than for the fourteen (at most 1.85e-05) and N (at most 7.0e-06); Y1–Y3 stay within 1.64e-05.
  X's movement is above 2 times the fourteen's own largest at the same pair at all six pairs (CR1's rule with the fourteen's own spread, not gating).
- *Numerical evidence:* the movement does not follow |Δṙ_th'| in rank (ρ ≤ 0.52, ≤ 0.06 at the two latest pairs), and D is the small remainder of a state part and a coefficient part that nearly cancel.
- *Not shown:* what carries the movement. Leverage (ρ to 0.63) and the rms (to 0.63) do not rank it either. The three-parameter form with refitted coefficients is a description at each ε; D measures how the description changes, and that it is larger at X is not shown to be the cause of #305's miss (*conjecture*).
- *Not shown:* that the reading's estimator bias at ε = 2e-2 is common to real members (PRD2 fails by 5.1e-6 at h = 0.005 on planted ones, all trajectories alike); that other readings (WJ), other h, δ, D = 5, 6 or other routes behave alike; that D at X would shrink with a fit that includes X (not computed).
- *Mutations on the record* all stop at the controls (each fires at least one control or planted check, so no mutated table is computed): CR1 and CR2 on real data have no mutation effect of their own, their rules are exercised on the planted arrays (PLR1, PLR2, PLD, PLD-anti).

## Stale or conflicting text found (for the coordinator; none was edited)

1. #317's "21 members" in its recommended task 1 (`settled_mass_blind.md`): the verdict set of the issue is 23 (it counts Y); 21 is the fifteen plus N plus X.
2. #317's "at most 2.0e-5 over the fourteen" (block 4) is the spread at the pair 1e-3 → 1e-2 only; at the six pairs of this note the fourteen's largest |D| is 4.8e-06 to 1.85e-05, so S = 2.0e-5 is a looser bar for Y than the fourteen's own spread (Y exceeds the fourteen's own at two pairs).
3. #317's frozen coefficients (`frozen_v3.json`) do not reproduce to 1e-9 on this machine (4.1e-8 in c); its own FRZ check passes on the machine that wrote them. See the departures above.

## Limits

- D, ρ and the verdicts are for the reference reading at ε = 2e-3 to 2e-2, h = 0.005, δ = 1e-8, D = 4, the fits over the fourteen at each ε, M₀ = 0.223086; six pairs, 23 members, one route each for X and Y.
- Two controls fail on this machine (FRZ317, PRD2); the table was computed after their causes were examined (above), a decision the coordinator may reverse; the cause of FRZ317 is not isolated.
- The mutations' effects on CR1 and CR2 of the real data were not observed (every mutation stops at a control).

## Recommended tasks

1. *Refit with X in the fit and read D at X again.* What: V3 over the fourteen and X1–X3 (and, separately, N1–N3 and Y1–Y3) at each ε, D at the six pairs for all members. Why: #317's refit with X describes seventeen members to 2.3e-5; if D at X falls to the fourteen's level the movement belongs to the form's extrapolation, if it stays the form does not hold along X's trajectory. Acceptance (can fail): |D| at X1–X3 at most 2.0e-5 at every pair after the refit, or reported. Stored runs only.
2. *Read the same D with WJ and with the speed at fixed t.* What: replace the reading (#323's WJ; #314's S3) and recompute CR1 and CR2. Why: PRD2 shows the speed reading at 2e-2 has an estimator bias of 5e-6 on planted members; whether the ranks change under another speed reading decides whether ρ ≤ 0.52 belongs to the reading. Acceptance: ρ at each pair reported with each reading. Stored runs only.
3. *Cross-machine reproducibility of the stored readings.* What: on the machine that wrote `frozen_v3.json` print the unrounded inputs of the fourteen's fit; compare with this machine's. Why: FRZ317's 4.1e-8 is attributed, not shown, to platform floating point. Acceptance: the inputs equal to 1e-12, or the difference located. Stored runs only.

## Files

`settled_mass_trajectory.py` (command `analyze --raw=PATH [--part=controls|record] [--mutate=NAME] [--baseline=FILE]`), `settled_mass_trajectory_output.txt` (the record), this note;
raw `negative-mass-raw/I332-negative-mass-sprite2` (README, `dev/` the controls runs and the 18 mutation effects, `record/`, `mut/` the 18 mutations of the record, `scripts/`).

## Coordinator's review (#332)

Read: the saved design (raw `DESIGN.md`), the departures section, the results and the diff. The files are those the task
names. Stored runs only; no evolution was started.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python -I`, one thread, `nice -n 10`), into raw
`I332-negative-mass-sprite2/mac_review` (`run_review.sh` there), 3 min: `analyze --part=record` exit 1, with the same checks and
verdicts as the record except FRZ317, which passes on the Mac. `--part=controls --mutate=sign_flip` exit 1, newly firing PLD,
PLD-anti and REP317D, its declared set.

Ruling on the runner's judgment call (it continued past FRZ317 and PRD2):
- **FRZ317** is #317's same-machine check, and its reference was written on the Mac. It fails on the sprite (up to 4.1e-8)
  and passes on the Mac, as FRZ did in #333. The cause is the platform; it stays failed in the sprite's record.
- **PRD2 fails on both machines.** The reader at ε = 2e-2 reads ṙ_th 5.1e-6 below the planted value at h = 0.005, against a bar
  of 5e-6. The three pairs that end at 2e-2 rest on a reader that misses its planted bar, and are marked so in the table.
- **The verdicts do not depend on those pairs.** CR1's X part fails at 5e-3 → 1e-2 (1.06e-5 at X1). CR2 is at most +0.523 at
  every pair, and below 0.8 at the three without 2e-2. So the table is used, with the 2e-2 pairs flagged.
- The issue's "fourteen's spread (2.0e-5)" is #317's value at 1e-3 → 1e-2 only. The runner applied it as written and reported
  the per-pair spread beside it. That is right; the per-pair version gates nothing.

Status: *numerical evidence*. Both acceptance rules are not met and the table is reported. The cause of X's larger move is
not shown.
