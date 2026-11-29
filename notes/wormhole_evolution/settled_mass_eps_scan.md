# Does the departure threshold ε move the miss of the frozen refit at the held-out nine? (#323)

Code: [settled_mass_eps_scan.py](settled_mass_eps_scan.py), a driver that imports #314's `settled_mass_speed.py` (WJ, the fifteen's loader) and #296's `settled_mass_eps.py` (the static member B0, the number parser) unchanged, and through them #305's, #295's, #283's, #266's, #267's, #41's, #253's, #40's, #225's, #39's and #255's scripts.
Stored runs only; nothing is evolved.
Output of record: [settled_mass_eps_scan_output.txt](settled_mass_eps_scan_output.txt) (`python3 settled_mass_eps_scan.py analyze`, exit 1: 72 checks, **26 gating fail, all of them outcome checks** (PX, and PN, PY at ε = 1e-2 for the two readings without the subtraction, NOEXIT and XCLOSE); the 16 controls and planted checks pass).
Figure: [settled_mass_eps_scan.svg](settled_mass_eps_scan.svg), drawn by [settled_mass_eps_scan_graph.py](settled_mass_eps_scan_graph.py).
Raw output, with the criteria, the planted cases and the mutations declared before the held-out nine were read at any ε: negative-mass-raw `I323-mac` (README stage 1, `dev/`, `record/`, `scripts/`).
Status words as in AGENTS.md: every number is *numerical evidence*. No sentence here says a result is new. Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, h = 0.005, δ = 1e-8, M₀ = 0.223086.

![M − predicted at N1 to N3, X1 to X3, Y1 to Y3 against the departure threshold ε, for four readings (#323)](settled_mass_eps_scan.svg)

## Answer

**No. At no ε from 1e-3 to 1e-2 are all nine held-out members within 6e-5 of a refit that also describes the fifteen: X2 and X3 stay beyond the bar at every ε under all four readings, except X3 at ε = 1e-2 under the two readings without the subtraction (−1.0e-5, −5.3e-6), where the fifteen's own in-sample error is 3.7e-4.**
N1–N3 and Y1–Y3 stay within the bar to ε = 5e-3 under the reference reading and WJ (largest N 2.5e-5 at 5e-3, largest Y 5.3e-5 at 1e-3), and leave it at ε = 1e-2 (N up to 9.3e-5, Y up to 1.2e-4; on the post hoc fine grid between 7.5e-3 and 1e-2).
With B0's reading at the same ε subtracted (#296's V3: the static member's second-order part) they stay within it at all four ε (N ≤ 3.7e-5, Y ≤ 5.4e-5), and leave it at 2e-2.
X's miss does not follow ε: its largest value is 2.13e-4, 1.97e-4, 2.02e-4 at 1e-3, 2e-3, 5e-3 (reference), and with the subtraction 2.14e-4, 2.01e-4, 2.29e-4, 1.67e-4 at 1e-3 to 1e-2. Per member, X1 and X2 fall by 63 % and 52 % at 1e-2 under the subtraction (X1 enters the bar, +3.3e-5; X2 stays at +1.0e-4); X3 falls by 16 %.
So the definition of departure is not the reading that removes #305's miss. What remains is the form outside its data (leverage up to 3.06) or a reading not varied here.

M − predicted after refitting P4 over the fifteen at the same ε (bar 6e-5; reading as in the next section; V3 = B0's r_th − 1 and rdot_th at the same ε subtracted from every member):

| ε | reading | N1 | N2 | N3 | X1 | X2 | X3 | Y1 | Y2 | Y3 | fifteen: in-sample / LOO |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1e-3 | REF | -4.77e-07 | -2.15e-06 | +1.21e-06 | +9.00e-05 | +2.13e-04 | +1.98e-04 | +2.87e-05 | +5.28e-05 | +1.83e-05 | 5.51e-05 / 7.90e-05 |
| 1e-3 | WJ | -1.24e-06 | -2.56e-06 | +1.64e-06 | +3.92e-05 | +1.43e-04 | +1.83e-04 | +9.54e-06 | +2.51e-05 | +1.26e-05 | 5.16e-05 / 7.84e-05 |
| 1e-3 | REF-V3 | -1.86e-06 | -1.58e-06 | +9.17e-07 | +8.89e-05 | +2.14e-04 | +1.99e-04 | +2.74e-05 | +5.37e-05 | +1.85e-05 | 5.52e-05 / 7.91e-05 |
| 1e-3 | WJ-V3 | -2.41e-06 | -2.07e-06 | +1.39e-06 | +3.83e-05 | +1.44e-04 | +1.84e-04 | +8.42e-06 | +2.58e-05 | +1.28e-05 | 5.16e-05 / 7.82e-05 |
| 2e-3 | REF | +4.73e-06 | -3.82e-06 | +4.66e-06 | +8.53e-05 | +1.79e-04 | +1.97e-04 | +2.06e-05 | +1.83e-05 | -6.11e-06 | 8.59e-05 / 1.20e-04 |
| 2e-3 | WJ | +3.79e-06 | -4.24e-06 | +4.70e-06 | +6.16e-05 | +1.48e-04 | +1.92e-04 | +1.14e-05 | +5.29e-06 | -8.87e-06 | 7.86e-05 / 1.10e-04 |
| 2e-3 | REF-V3 | -4.39e-07 | -1.62e-06 | +3.56e-06 | +8.11e-05 | +1.84e-04 | +2.01e-04 | +1.56e-05 | +2.15e-05 | -5.41e-06 | 8.61e-05 / 1.20e-04 |
| 2e-3 | WJ-V3 | -1.01e-06 | -2.20e-06 | +3.68e-06 | +5.76e-05 | +1.53e-04 | +1.95e-04 | +6.80e-06 | +8.27e-06 | -8.22e-06 | 7.88e-05 / 1.10e-04 |
| 5e-3 | REF | +2.54e-05 | -2.09e-05 | +9.67e-06 | +8.87e-05 | +1.42e-04 | +2.02e-04 | +3.52e-05 | -3.01e-06 | +7.96e-06 | 1.90e-04 / 2.44e-04 |
| 5e-3 | WJ | +2.31e-05 | -1.97e-05 | +9.00e-06 | +7.66e-05 | +1.29e-04 | +1.95e-04 | +2.98e-05 | -7.33e-06 | +4.21e-06 | 1.71e-04 / 2.19e-04 |
| 5e-3 | REF-V3 | -3.85e-06 | -7.01e-06 | +3.70e-06 | +6.67e-05 | +1.79e-04 | +2.29e-04 | +7.62e-06 | +1.83e-05 | +1.50e-05 | 1.92e-04 / 2.45e-04 |
| 5e-3 | WJ-V3 | -4.21e-06 | -6.77e-06 | +3.42e-06 | +5.61e-05 | +1.62e-04 | +2.19e-04 | +4.04e-06 | +1.25e-05 | +1.07e-05 | 1.72e-04 / 2.20e-04 |
| 1e-2 | REF | +6.67e-05 | -9.34e-05 | +1.24e-05 | +7.65e-05 | -8.80e-05 | -1.01e-05 | +6.47e-05 | -1.20e-04 | -5.82e-05 | 3.74e-04 / 4.31e-04 |
| 1e-2 | WJ | +6.27e-05 | -8.61e-05 | +1.16e-05 | +6.85e-05 | -8.46e-05 | -5.31e-06 | +5.94e-05 | -1.14e-04 | -5.77e-05 | 3.30e-04 / 3.80e-04 |
| 1e-2 | REF-V3 | -2.01e-05 | -3.65e-05 | -1.37e-06 | +3.26e-05 | +1.02e-04 | +1.67e-04 | -1.24e-05 | -2.09e-05 | +8.36e-07 | 3.86e-04 / 4.43e-04 |
| 1e-2 | WJ-V3 | -1.80e-05 | -3.29e-05 | -1.17e-06 | +2.78e-05 | +9.33e-05 | +1.60e-04 | -1.23e-05 | -2.18e-05 | -2.56e-06 | 3.41e-04 / 3.91e-04 |

The refit's coefficients move with ε (REF; (a, b, c) of the fifteen):

| ε | 1e-3 | 2e-3 | 5e-3 | 1e-2 |
|---|---|---|---|---|
| REF | +0.2296, +0.2834, +0.7658 | +0.2307, +0.2161, +0.7283 | +0.2343, +0.1077, +0.6651 | +0.2405, +0.0345, +0.5100 |
| REF-V3 | +0.2295, +0.2845, +0.7661 | +0.2302, +0.2202, +0.7299 | +0.2317, +0.1285, +0.6788 | +0.2330, +0.0719, +0.6013 |

| acceptance (issue #323) | verdict | numbers |
|---|---|---|
| at each ε: the held-out residuals, bar 6e-5 | **met (reported)** | the two tables above; 56 outcome checks, 30 pass and 26 fail (PX_ρ@ε: 0 of 16 pass; PN, PY at 1e-2 fail under REF and WJ) |
| the ε at which N1–N3 and Y1–Y3 first leave the bar, or the report that they do not | **met** | REF and WJ: ε = 1e-2 on the declared grid (within the bar at 5e-3; fine grid: N crosses between 7.5e-3 (5.1e-5) and 1e-2 (9.3e-5), Y between 7.5e-3 (5.5e-5) and 1e-2 (1.2e-4)). REF-V3 and WJ-V3: they do not on the grid (NOEXIT passes); at 2e-2 (post hoc) N 1.4e-4, Y 2.3e-4 |
| whether X's miss moves with ε, with the second-order part subtracted and not | **met (reported)** | declared rule (largest of X1–X3 changes by more than 25 % of its 1e-3 value): REF and WJ "moves" (2.13e-4 to 8.8e-5 at 1e-2, where the fifteen's in-sample error is 3.7e-4), REF-V3 and WJ-V3 "does not move" (2.14e-4, 2.01e-4, 2.29e-4, 1.67e-4; 1.84e-4, 1.95e-4, 2.19e-4, 1.60e-4). Per member under the subtraction X1 and X2 fall by half at 1e-2, X3 does not |
| control: at ε = 1e-3 the reference reading reproduces #314's residuals to half a unit of the last digit | **met** | CTRL314R: 18 printed residuals (REF and WJ, N, X, Y) reproduced; CTRL296: REF at N reproduces #296's printed residuals at 1e-3, 2e-3, 5e-3, 1e-2 (12 numbers) |
| XCLOSE (declared, #314's recommended acceptance): at some ε all nine within 6e-5 and the fifteen's in-sample error at most 6e-5 | **not met**, all four readings | in-sample 5.5e-5 at 1e-3 (X beyond there), 8.6e-5 at 2e-3 and above |

## What is read

Per member and ε, from the stored `member.json` rows and `locus.npz` (the pair p* ∓ 1e-8):

| reading | what |
|---|---|
| REF | #266's `member_at` at the departure of \|odd\|/r = ε (r_th, γ₁ interpolated linearly in t between the two bracketing profile slices, 0.5 apart), #267's `speed_at` there |
| WJ | the same departure; (r_th, s_th) fitted jointly from M₊ and M₋ with equal weights (#314); the speed is REF's |
| V3 | REF or WJ with B0's (r_th − 1) and rdot_th at the same ε subtracted from every member (B0: REF −1.50e-6, −5.43e-6, −3.53e-5, −1.41e-4 and −3.26e-6, −1.30e-5, −8.10e-5, −3.24e-4 at the four ε; WJ's r_th − 1 is +5.1e-7, −2.0e-6, −1.7e-5, −7.5e-5) |

The form is P4 of #295 with M₀ = 0.223086 fixed: y = M/r_th − M₀ = aγ₁ + bγ₁² + c·rdot_th, plain least squares over the fifteen (B0.025 to B0.125, δ = 1e-7 and 1e-9 to 1e-12 at B = 0.1, W1–W3, C1–C3) read at the same ε.
A scale of rdot_th on all members is absorbed by the refit (#314), so a reading that differs from the reference by a factor common to all 24 moves nothing: the scan sees only what differs between the fifteen and the nine.

## N and Y: where they leave the bar

Largest |M − predicted| over N1–N3, X1–X3, Y1–Y3 on the post hoc fine grid (ε = 1e-3 × 10^(k/8), then 2e-2, 5e-2; the declared grid has no entry between 5.6e-3 and 1e-2):

| ε | REF: N | X | Y | REF-V3: N | X | Y |
|---|---|---|---|---|---|---|
| 1.000e-3 | 2.15e-06 | 2.13e-04 | 5.28e-05 | 1.86e-06 | 2.14e-04 | 5.37e-05 |
| 1.334e-3 | 2.43e-06 | 1.95e-04 | 3.28e-05 | 1.44e-06 | 1.97e-04 | 3.43e-05 |
| 1.778e-3 | 3.23e-06 | 1.90e-04 | 2.10e-05 | 2.35e-06 | 1.92e-04 | 2.35e-05 |
| 2.371e-3 | 6.29e-06 | 1.96e-04 | 2.03e-05 | 2.37e-06 | 2.00e-04 | 1.93e-05 |
| 3.162e-3 | 1.08e-05 | 2.07e-04 | 2.30e-05 | 3.50e-06 | 2.16e-04 | 1.87e-05 |
| 4.217e-3 | 1.90e-05 | 2.09e-04 | 2.98e-05 | 5.22e-06 | 2.26e-04 | 1.81e-05 |
| 5.623e-3 | 3.10e-05 | 1.98e-04 | 4.02e-05 | 9.45e-06 | 2.34e-04 | 1.84e-05 |
| 7.499e-3 | 5.11e-05 | 1.40e-04 | 5.47e-05 | 1.92e-05 | 2.19e-04 | 1.83e-05 |
| 1.000e-2 | 9.34e-05 | 8.80e-05 | 1.20e-04 | 3.65e-05 | 1.67e-04 | 2.09e-05 |
| 2e-2 | 2.11e-04 | 7.40e-04 | 3.78e-04 | 1.38e-04 | 3.94e-04 | 2.29e-04 |
| 5e-2 | 2.07e-04 | 7.47e-04 | 3.65e-04 | 2.12e-04 | 9.56e-04 | 3.98e-04 |

- N under REF grows about as ε² (1.08e-5, 5.11e-5, 9.34e-5 at 3.2e-3, 7.5e-3, 1e-2). REF-V3's N at the four declared ε (1.86e-6, 3.56e-6, 7.01e-6, 3.65e-5) equals #296's printed T2-V3 row (1.9e-6, 3.6e-6, 7.0e-6, 3.7e-5), and REF's N (2.15e-6, 4.73e-6, 2.54e-5, 9.34e-5) its T2 row, to the printed digits.
- The subtraction removes the exit of N and Y by 1e-2 and not the fifteen's own misfit (in-sample 3.9e-4, not 3.7e-4): the held-out members are predicted better than the fitted ones are described, as in #296 (its e12 point).
- Under the subtraction Y1–Y3 are within 5.4e-5 at every grid ε, near the bar only at 1e-3 (Y2, 5.4e-5; 5.3e-5 under REF).
- WJ differs little from REF at N and Y (largest N 8.6e-5 at 1e-2, Y 1.14e-4).

## X's miss

- X2 and X3 are beyond the bar at every grid ε under every reading, except X3 at 1e-2 under REF and WJ (−1.01e-5 and −5.31e-6). That point is not a closure: the refit there has an in-sample error of 3.7e-4 (3.3e-4 under WJ), the coefficients have moved to (0.2405, 0.0345, 0.5100), and N and Y leave the bar.
- X1 is beyond under REF at all four ε, inside under WJ at 1e-3 only, and inside under both subtractions at 1e-2 (+3.26e-5, +2.78e-5; WJ-V3 also at 1e-3 to 5e-3, +3.8e-5, +5.8e-5, +5.6e-5).
- The speed that would close the miss under REF (+(M − pred)/(r_th c)): +1.18e-4, +2.82e-4, +2.63e-4 at 1e-3 (10.5, 10.3, 10.8 % of |rdot_th|, #314's numbers), +1.18e-4, +2.50e-4, +2.76e-4 at 2e-3 (11.8, 11.2, 16.3 %), +1.34e-4, +2.18e-4, +3.10e-4 at 5e-3 (14.6, 12.4, 33.2 %). The reading's own rdot_th at X1, X2, X3 changes between 1e-3 and 5e-3 by −19, −36, −62 % (−1.130e-3, −2.733e-3, −2.439e-3 to −9.17e-4, −1.756e-3, −9.34e-4; #305: 6, 40, 73 % to 1e-2), and the refit moves c by 13 % (0.766 to 0.665), so the miss in M is nearly unchanged (largest 2.13e-4 to 2.02e-4).
- The speed estimator at larger ε (post hoc): #314's quintic S3 differs from `speed_at` by 0.22 to 0.45 % at X at 1e-3, 0.8 to 1.8 % at 5e-3 and 2.7 to 7.1 % at 1e-2 (the ±0.5 window of `speed_at` on the growing second-order part). The refit with S3 gives the same picture: X +8.9e-5, +2.1e-4, +2.0e-4 at 1e-3; +8.7e-5, +1.5e-4, +2.0e-4 at 5e-3; +8.0e-5, −5.6e-5, +2.4e-5 at 1e-2; N max 8.5e-5 and Y max 1.04e-4 at 1e-2 (exit as under REF).

## Error bars and defects (kept separate)

| kind | what | size |
|---|---|---|
| reading, interpolation | planted pairs: linear interpolation between rows 0.5 apart of the drift and the second-order part, REF and WJ r_th against the exact planted value (PRD, reported) | up to 2.6e-5 (2e-3); 1.6e-5 at 1e-2 |
| reading, speed window | planted: `speed_at`'s ±0.5 window against the exact derivative of the mean throat radius | 2.0e-6, 9.8e-6, 2.2e-5, 6.0e-5 at the four ε |
| reading, second-order part | B0's r_th − 1 and rdot_th; WJ's r_th − 1 is about half of REF's at 1e-2 | −1.41 ε², −3.24 ε² (REF); −7.5e-5 at 1e-2 (WJ) |
| the refit | the fifteen's in-sample and leave-one-out maxima, REF | 5.5e-5 / 7.9e-5 at 1e-3; 8.6e-5 / 1.2e-4 at 2e-3; 1.9e-4 / 2.4e-4 at 5e-3; 3.7e-4 / 4.3e-4 at 1e-2 |
| roundoff realization | M of the earlier members | ≤ 2.1e-6 (#283, #295; not remeasured) |

Defects, all mine, none changing a declared criterion:

- **REFRD** (the reference reading of every member equals #296's printed table) compared X1–X3 and Y1–Y3 with a table that does not hold them: record 1 stopped there with a `KeyError` after RUNS, DEPX and MONO passed and before any residual was printed (`I323-mac/record/analyze_record.1.log`). Fixed (compare the 18 members #296 printed); record 2 follows.
- The post hoc X table of record 2 printed its columns under a different order than its rows (REF, WJ, REF-V3, WJ-V3 against the header's REF, REF-V3, WJ, WJ-V3); numbers right, header wrong, fixed in record 3. Record 4 (the output of record) changes a mutation-only path (below) and equals record 3 apart from the first line and the timing.
- **`wj_swap`'s record-only expectation was wrong.** I declared that swapping M₊ and M₋ in WJ would fire CTRL314R. It does not: the swap flips the sign of γ₁ under WJ (a → −0.2293), which the refit absorbs, so every residual is unchanged; the mutation fires CTRL314, WJ314 and PRD_WJ as computed in development. CTRL314R is blind to a sign of γ₁ in the WJ reading. 13 of the 14 mutations of the record match their declared sets; `wj_swap` is DIFFERENT on that one control.
- Two mutations crashed on the record, not on the dev partition: `dep_eps` (a post hoc reading at ε × 10 beyond the stored rows, `lstsq` on non-finite readings) and `grid_drop` (CTRL296 indexed the dropped ε). Both fixed in code (the post hoc block of a mutated run is reported, not run; CTRL296 reads its own four ε) and rerun: both MATCH (`record/mut_2/`). The other twelve ran on the code before that edit (`record/mut/`).
- `rdot_nolapse` was not given a record-only expectation (a nearly uniform scale is absorbed by the refit); it fires CTRL296 and CTRL314R, because the lapse is not uniform over members.
- The README's prior (X beyond at every ε; Y leaves between 5e-3 and 1e-2 under REF) is met, with the exception of X3 at 1e-2 above.

## Controls and mutations

72 checks: 16 controls and planted checks pass (CFG, RUNS, DEPX 1.8e-6, MONO 1.949 to 2.065, REFRD 144 numbers, B0CTRL, REF15 60 numbers, CTRL314, WJ314, FRZ 3.4e-11, CTRL314R, CTRL296, PRD_REF, PRD_WJ, PL2, PL3), 56 outcome checks.
Planted: PRD_REF (t_dep 7.2e-6, γ₁ 4.8e-10, r_th 1.6e-8, rdot_th 2.0e-6 against bars 2e-5, 1e-5, 1e-7, 5e-6), PRD_WJ (γ₁ 4.3e-10, r_th 1.6e-8), PL2 (24 planted members with drift and a second-order part α = −1.41: the scan equals the analytic expectation to 6.6e-8, bar 1e-6, where the expected misses reach 1.7e-4), PL3 (a known speed deformation per group and ε: the table to 3.6e-17, the first exits N 1e-2, X 5e-3, Y none, N and X move, Y does not).
Mutations: 14, effects computed on the dev partition (the fifteen only, four stand-ins held out of an eleven-point fit, `I323-mac/dev/mut_final/`) before the nine were read; on the record 13 of 14 newly fire exactly their declared sets, including the record-only controls.

| mutation | what it breaks | newly fires (declared, matched on the record) | record-only controls (declared) |
|---|---|---|---|
| `eps_swap` | reading at 1e-2 is the one at 1e-3 | B0CTRL, DEPX, MONO, PL2, PRD_REF, PRD_WJ, REF15, REFRD | CTRL296 ✓ |
| `dep_eps` | departure criterion × 10 | B0CTRL, CTRL314, FRZ, PL2, PRD_REF, PRD_WJ, REF15, REFRD, WJ314 | CTRL296, CTRL314R ✓ |
| `rdot_nolapse` | speed against t | B0CTRL, CTRL314, FRZ, PRD_REF, REF15, REFRD | not declared; fires both |
| `speed_t1` | speed read at t_dep(1e-3) | B0CTRL, PL2, PRD_REF, REF15, REFRD | CTRL296 ✓ |
| `wj_swap` | M₊ and M₋ swapped in WJ | CTRL314, PRD_WJ, WJ314 | CTRL314R **not met** (absorbed) |
| `coef_c`, `m0_shift`, `no_rscale` | c × 0.8; M₀ = 0.223095; no r_th factor | CTRL314, PL2, PL3, REF15 (m0_shift also FRZ) | CTRL296, CTRL314R ✓ |
| `drop_pt` | e12 dropped | CTRL314, FRZ, REF15 | CTRL296, CTRL314R ✓ |
| `v3_sign`, `b0_stale` | B0 added; B0 at 1e-3 for every ε | PL2 | none ✓ |
| `exit_last`, `moves_never` | wrong first-exit finder; "moves" always False | PL3 | none ✓ |
| `grid_drop` | 5e-3 dropped from the grid | CFG, PL3 | none ✓ |

Outcome checks flip under some mutations (printed apart in `record/mut/*.log`); they are results, not controls.

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, δ = 1e-8, h = 0.005, refitting P4 over the fifteen at ε = 1e-3, 2e-3, 5e-3, 1e-2, X2 and X3 miss by 8.5e-5 to 2.3e-4 under the reference reading, WJ and each with B0's second-order part subtracted at every ε, except X3 at 1e-2 (−1.0e-5, −5.3e-6) where the fifteen's in-sample error is 3.7e-4; N1–N3 and Y1–Y3 stay within 6e-5 to 5e-3 and, with the subtraction, to 1e-2.
- *Tested in #344* ([`settled_mass_eps_below.md`](settled_mass_eps_below.md)): refitting the fifteen (and the fourteen without e12) at ε = 3e-4 and 1e-4 predicts N1–N3 within the bar (≤ 1.7e-5) and misses Y1–Y3 (up to 2.7e-4 and 2.0e-3) and X3 (+4.1e-4 at both); the largest X miss rises from 2.13e-4 at 1e-3 to 4.07e-4. The relation holds, for N and Y, for ε from about 1e-3 to 7.5e-3.
- *Shown:* the fifteen's in-sample error is within the bar only at ε = 1e-3 (5.5e-5) among the four, and the subtraction does not change it (3.9e-4 at 1e-2).
- *Shown:* the definition of departure, over this grid and these two readings, does not remove #305's miss. It was the reading #314 left open as able to matter at the miss's size.
- *Not shown:* where the miss belongs. The form outside its data (leverage up to 3.06) remains, and so does a reading not varied: h (only 0.005 here), the static member's second-order part per member (B0's value is used for all, measured to 4 % at γ₁ = 0.048 only), the locus's own throat radius, τ, ε below 1e-3 (#344, below), other routes, D = 5, 6.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_speed.md`, "Where the miss belongs, after this" (last bullet: "The definition of departure moves ṙ_th at X by 6 %, 40 %, 73 % ... it is the reading that can matter at the size of the miss") and "Recommended tasks" 1: done here; the refit absorbs that change of the speed (c moves by 13 % by 5e-3; the reading's speed at X changes by −19, −36, −62 % from 1e-3 to 5e-3) and the miss in M is nearly unchanged (2.13e-4 to 2.02e-4).
2. `critical_ghost.md` §1.3, after "Update from #314": its last sentence ("So #305's miss belongs to the three-parameter form, not to how the member is read") can take this note's result.
3. Paper V (`paper/5-ellis-threshold/main.tex`), the paragraph ending "... because the reading then carries the mode's second-order part (`...settled_mass_eps.md`)": add this note's result.

## Proposed text (for the coordinator; none applied)

**`settled_mass_speed.md`**, end of "Where the miss belongs, after this": "*Tested in #323* (`settled_mass_eps_scan.md`): refitting the fifteen at ε = 2e-3, 5e-3 and 1e-2 as well leaves X2 and X3 beyond the bar at every ε (the largest X miss is 2.13e-4, 1.97e-4, 2.02e-4 at 1e-3, 2e-3, 5e-3, and with the static member's second-order part subtracted 2.14e-4, 2.01e-4, 2.29e-4, 1.67e-4 at 1e-3 to 1e-2), while N1–N3 and Y1–Y3 stay within it to 5e-3 (to 1e-2 with the subtraction). The definition of departure is not the reading that removes the miss." Recommended task 1: "done in #323".

**`critical_ghost.md` §1.3**, after the "Update from #314" bullet:

> - *Update from #323* (`wormhole_evolution/settled_mass_eps_scan.md`; *numerical evidence*):
>   - The frozen form was refitted over the fifteen at ε = 1e-3, 2e-3, 5e-3 and 1e-2, with the reference reading and with the member fitted jointly (WJ), and the held-out nine predicted. N1–N3 and Y1–Y3 stay within the bar to ε = 5e-3 and leave it at 1e-2 (N up to 9.3e-5, Y up to 1.2e-4); with the static member's second-order part (−1.41 ε²) subtracted they stay within it at all four ε (largest 3.7e-5 and 5.4e-5).
>   - X2 and X3 stay beyond the bar at every ε under every reading by 8.5e-5 to 2.3e-4, except X3 at 1e-2 without the subtraction (−1.0e-5), where the refit's own error on the fifteen is 3.7e-4; that error is within the bar only at 1e-3 (5.5e-5; 8.6e-5 at 2e-3).
>   - So the definition of departure does not remove #305's miss; it belongs to the form outside its data, or to a reading not varied.

**Paper V**, after the sentence ending "... carries the mode's second-order part (`notes/wormhole_evolution/settled_mass_eps.md`).":

> Scanning the threshold from $10^{-3}$ to $10^{-2}$, the held-out members of the third route and of the route of width $0.7$ at the centre $5.0$ stay within the bar to $5\times10^{-3}$ and leave it at $10^{-2}$; with the static member's second-order part removed they stay within it at all four thresholds. The two members of largest leverage of the route of width $1.5$ stay beyond the bar at every threshold, by $8.5\times10^{-5}$ to $2.3\times10^{-4}$, except the last at $10^{-2}$ without that removal, where the refit misses its own members by $3.7\times10^{-4}$. So the definition of departure does not remove the miss (\texttt{notes/wormhole\_evolution/settled\_mass\_eps\_scan.md}).

`paper_numbers.py` would check the sixteen residual rows' X maxima, the N and Y maxima at 5e-3 and 1e-2 and the in-sample errors from `settled_mass_eps_scan_output.txt`.

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `settled_mass_eps_scan.py`, `.md`, `.svg`, `_graph.py` and `_output.txt`, the files the issue names
  plus a figure.
- **Rerun on the Mac** (raw `I323-mac-review`): `analyze` (exit 1, the 26 outcome checks fail as stored) equals the output of record
  apart from the header.
- **Independent check** (`ind323.py`, the coordinator's reader from ind317, shares the raw runs only). With V3 over the fifteen it
  reproduces this note's REF-V3 rows at X to 8e-7, with X2 and X3 beyond the bar at all four ε and N, Y within it (largest 5.4e-5).
  Over #317's fourteen at 1e-2 it reproduces #317 to 5e-7. The mutations `no-sub` and `one-eps` fire. My first run stopped on a
  parse error, before any check (README).
- **Qualifier.** "X's miss does not follow ε" holds for the fifteen, which include e12. Over the fourteen (no e12, the pair whose
  mean carries a first-order mode, #318) X2 and X3 fall steadily, from 1.77e-4 and 1.44e-4 at 1e-3 to 7.4e-5 and 7.8e-5 at 1e-2.
  X2 and X3 stay beyond 6e-5 at every ε either way, so the conclusion stands: the definition of departure does not remove the miss.
- **Applied.** `settled_mass_speed.md` (Where the miss belongs, task 1), `critical_ghost.md` §1.3 with the qualifier, and Paper V, a
  sentence after #318's. `paper_numbers.py` passes 298 of 298 and has the mutation `escan_PN`.
- **Follow-ups.** Recommended tasks 1 and 2 are #343 and #344; task 3 was done by #318.

## Limits

- D = 4, δ = 1e-8, family G with its ghost pulse unchanged, the stored points at h = 0.005 only; ε = 1e-3, 2e-3, 5e-3, 1e-2 (the fine grid, 2e-2 and 5e-2 post hoc); the frozen form with M₀ = 0.223086; the reference reading and WJ.
- The post hoc blocks (fine grid, extension, S3 speed, the X tables) are descriptions on points that include the held-out nine; they were declared in the README before the record and gate nothing. The "25 %" of the moves rule is mine, declared before the record; the per-member falls above are not covered by it.
- V3 subtracts B0's reading from every member; its equality across members is not measured here (#296: δ scan at γ₁ = 0.048, four pairs, 4 %). #317 (a parallel runner, V3 frozen at 1e-2 over 14 points) was not read; this note refits over the fifteen at each ε, a different procedure.
- The speed's window bias and the rows' interpolation grow as ε² with the second-order part (planted above); at 1e-2 they are of the size of the speed shifts that matter, so the readings at 1e-2 are less firm than at 1e-3.

## Recommended tasks

1. *Does P4 describe the 24 members at all?* What: from the same stored readings at ε = 1e-3 (REF and WJ), refit P4 over all 24 and report the in-sample errors at X1–X3 and at the fifteen; refit over the fifteen, N and Y (21) and predict X; leave out one route (B, δ, W, C, N, X, Y) at a time and predict it. Why: the scan excludes ε as the cause; what remains is the form outside its data, and a refit that includes X shows whether three parameters can describe X to the bar at any coefficients. Acceptance (can fail): in-sample maximum over the 24 at most 6e-5 and X predicted from the 21 within 6e-5, or the residuals reported; the planted data of #314's PPRED through the same code first. Depends on: this note. Stored runs only.
2. *The scan below ε = 1e-3.* (Done in #344.) What: the same scan at ε = 3e-4 and 1e-4 for the 24 and B0 (the rows start at t = 3, and the departures are at t ≥ 9.6). Why: X's miss is flat from 1e-3 to 5e-3 under the subtraction; whether it converges as ε → 0, where the second-order part vanishes, is the one direction of ε not read. Acceptance: X1–X3 residuals reported at both ε; N and Y within 6e-5; the control at 1e-3 reproduces this note's rows. Depends on: this note. Stored runs only.
3. *The member dependence of the second-order part* (#296's recommended task 3, four pairs, new runs): V3 changes the exits of N and Y; its assumption (B0's −1.41 ε² for every member) is measured to 4 % at γ₁ = 0.048 only.

## Files

`settled_mass_eps_scan.py` (commands `analyze [--part=dev|record|dryrun] [--mutate=NAME] [--baseline=FILE]`), `settled_mass_eps_scan_output.txt` (record 4, apart from the timing equal to record 3), `settled_mass_eps_scan_graph.py`, `settled_mass_eps_scan.svg`, this note;
raw `negative-mass-raw/I323-mac` (`README.md`: stage 1 criteria, planted cases, 14 mutations with their development effects; `dev/` the development logs, `dev/mut_final/` the mutation runs, `analyze_dryrun.1.log`; `record/analyze_record.1..4.log`, `record/mut/` and `record/mut_2/` the 14 mutations of the record, `record/graph.1.log`; `scripts/run_muts.sh`).
