# Outcome map of regular-centre normal plus ghost data (#46)

Design, fixed 2026-12-18 before any run of record. Results are added below the design at the end of the work. Code:
`omap.py` (driver and classifier), `omap_report.py` (tables), `check_omap.py` (controls K1–K5), all in this directory.
The solver `admix.py` is #45's, unchanged. Raw output: `negative-mass-raw/I46-rpi5/`.

## 1. Question and what the code can answer

[`bh_to_wormhole.md`](../bh_to_wormhole.md) §1 says that on an outer trapping horizon the sign of T₊₊ decides between a
spacelike horizon (black hole, T₊₊ > 0) and a timelike one (throat, T₊₊ < 0). §6 item 1 argues that with a regular centre
the first marginally trapped sphere is made by the normal field, so a throat needs negative flux afterwards.
[`critical_ghost.md`](../critical_ghost.md) §4 item 4 asks for the outcome map of normal plus ghost data. #45 sampled
only small ghost amplitudes (B ≤ 0.12) near Choptuik's threshold. This note maps the (p, B) plane out to ghost
energy several times the normal energy, and reads T₊₊ on the first sphere that is about to be marginally trapped.

What the polar-areal code cannot see (premise 1 of the task, restated here so no result is read past it):

- Polar-areal gauge cannot pass the first sphere where 2m/r → 1. A throat and a horizon both appear as a → ∞.
  The code classifies a run as dispersal, or as a sphere about to be marginally trapped, and reads T₊₊ there.
- It cannot follow the sphere afterwards. A throat that opens after a horizon has formed (the transient throats of
  [NRM12]) is out of reach. [NRM12] evolved a different model (a charged normal scalar with a phantom dilaton or a
  Maxwell field); its outcomes are not a test of this one and are not used as one.
- `wormhole_evolution/dn.py` (#39) can follow a throat but has no regular centre (its design.md §5.5). The centre is not
  part of this task. A double-null evolution with a regular centre would follow T₊₊ along the horizon after it forms and
  would say whether a negative flux ever arrives. It is recommended as a follow-up (§9).

## 2. Family

D = 4 (n = 2), ℓ = 0, two massless scalars, normal (ε = +1) and ghost (ε = −1), polar-areal gauge with central slicing,
exactly as `admix.py` (equations in `admix.md`). Time-symmetric Gaussian data, #45's profiles:

| field | amplitude | centre | width |
|---|---|---|---|
| normal χ_N | p | 3 | 1 |
| ghost χ_G | B | 2 | 0.7 |

φ₁ → −φ₁ and φ₂ → −φ₂ are symmetries, so p ≥ 0, B ≥ 0 cover the plane. The profiles must differ: with the same profile,
(χ_N, χ_G) = (p, B) f is a boost of one field (normal of amplitude √(p² − B²) if p > B, pure ghost of amplitude
√(B² − p²) if B > p, flat if p = B). That proportional family is the planted control K1 (§6).

Initial ghost-to-normal energy ratio. At t = 0 the fields are time symmetric, so the energies are W_i = ∫ 2 r² X_i² (flat)
or ∫ 2 r² X_i² / a² (with the constraint's a). The flat ratio depends only on the amplitudes:

W_G/W_N (flat) = c (B/p)², c = 0.639927 (`python3 omap_report.py flat`).

Equal flat energies are at B/p = 1.250. The a-weighted ratio (with the a of the t = 0 constraint, as `omap.py` computes
it) is smaller than the flat one at large B. The "at least 3" of the task is met on the flat ratio: at the D|H edge it is
3.66 at B = 1.2, 4.87 at B = 1.5 and 6.69 at B = 2.0 (11.05 at the F5 edge of B = 2.0). The a-weighted ratio at the first
non-D bracket peaks at 1.52 (B = 0.8) and stays between 1.3 and 1.5 for B ≥ 0.8; it does not reach 3 anywhere in this
grid. Where the largest flat ratios sit, the ghost is not outweighing the normal field in the constraint. That is a
property of the family, not a gap in the grid. Both ratios are stored for every run and the results report both.

## 3. Grid, from the dev scan

A dev scan at dx = 2e-3 (not a run of record; raw `I46-rpi5/dev/`, table by `python3 omap_report.py devmd
<raw>/I46-rpi5/dev`) evolved 15–19 values of p at each of 12 values of B, then bisected every class change to 1e-3.

| B | first non-D p bracket | class there | W_G/W_N flat | W_G/W_N with a | evolutions | D | H | F | U | W |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | [0.184961, 0.185059] | H | 0.00 | 0.00 | 24 | 8 | 16 | 0 | 0 | 0 |
| 0.1 | [0.199609, 0.199805] | H | 0.16 | 0.17 | 23 | 10 | 13 | 0 | 0 | 0 |
| 0.2 | [0.233594, 0.233789] | H | 0.47 | 0.50 | 23 | 8 | 15 | 0 | 0 | 0 |
| 0.3 | [0.274219, 0.274414] | H | 0.76 | 0.82 | 39 | 10 | 21 | 8 | 0 | 0 |
| 0.4 | [0.315625, 0.317187] | H | 1.02 | 1.07 | 39 | 8 | 23 | 5 | 3 | 0 |
| 0.5 | [0.355078, 0.355273] | H | 1.27 | 1.28 | 37 | 10 | 20 | 7 | 0 | 0 |
| 0.6 | [0.389648, 0.389844] | H | 1.52 | 1.41 | 38 | 12 | 20 | 6 | 0 | 0 |
| 0.8 | [0.440625, 0.441016] | H | 2.11 | 1.52 | 38 | 11 | 22 | 5 | 0 | 0 |
| 1 | [0.473437, 0.473828] | H | 2.85 | 1.49 | 38 | 13 | 17 | 8 | 0 | 0 |
| 1.2 | [0.500781, 0.501563] | H | 3.66 | 1.42 | 36 | 5 | 23 | 8 | 0 | 0 |
| 1.5 | [0.5375, 0.54375] | H | 4.87 | 1.32 | 36 | 6 | 16 | 12 | 2 | 0 |
| 2 | [0.475, 0.48125] | F | 11.05 | 1.50 | 36 | 9 | 13 | 14 | 0 | 0 |

Columns: the first bracket where the class leaves D (width 1e-3 relative at most), its class, the flat
and the a-weighted W_G/W_N at t = 0 at the upper end of that bracket, and the counts of the evolutions by class.

What the scan shows, which sets the grid:

- The first non-D class edge rises with B, far more slowly than the hyperbola of K1: p = 0.185 at B = 0, 0.474 at B = 1,
  0.501 at B = 1.2, against √(0.185² + B²) = 1.02 at B = 1. At B = 2 an F5 band opens at p = 0.475–0.481 (the run does not
  disperse and does not reach 0.99 by t = 15), closes at 0.575–0.581, and the first H starts at 0.6125–0.619.
- F bands (§4) sit inside the collapse region from B = 0.3 and widen with B. At B ≥ 1.2 they alternate with H bands out to
  p = 2.5. U appears at B = 0.4 (3 runs) and B = 1.5 (2 runs), next to F bands, always with T₊₊ > 0 at 0.9 and 0.99 and
  < 0 at 0.999 (magnitudes 6e-2 to 7e-1, far above roundoff).
- No W in the dev scan (407 evolutions). The prediction P1 of §7 was written from the note's argument, not from
  this scan; the scan is disclosed here because it was read before the grid was fixed.
- The largest p at which a run first leaves D is 0.62 (B = 2.0); H or F persists to p = 2.5, the largest value tried, at
  B = 1.2, 1.5 and 2.0, so the grid runs past the largest collapse threshold.

**Grid of record.**

| | values |
|---|---|
| B (12) | 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0 |
| p (19) | 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 2.5 |

228 grid points per resolution. The map is a sampled map: a class band narrower than the p spacing (0.05 at p ≤ 0.7) can be
missed between two grid points of the same class, and the refinement of §5 only looks at pairs whose classes differ.

## 4. Classes

Applied by `omap.classify` to one stored run; nothing in a report is read from a stored class. T₊₊ = Σ ε (Pt + X)²/a² and
T₋₋ = Σ ε (Pt − X)²/a² are read at the grid point R_h where max m first reaches a threshold, as `admix.horizon_diag`
does (energies inside R_h, the constraint identity `hc`, W_G/w(R_h) are stored with them). Thresholds 0.5, 0.9, 0.99 and
0.999 are stored. The sign is read at 0.9, 0.99 and 0.999.

A snapshot is *readable* when the cell R_h is not the filler the constraint march writes beyond the first cell with
m ≥ 0.999999 (a = 1e6 there; the test is a < 1e4, real cells have a ≤ 1e3). A filler cell gives a T₊₊ of order 1e-10 that
is noise.

| class | rule |
|---|---|
| D | status 0 (no trapped sphere, no floor, no cap), ended by #45's dispersal rule (t > 7, max m over r ≤ 6 below 0.1 of its peak and below 0.3), or with max m ≤ 0 at all times (peak 0) at t_end = 15 |
| H | readable snapshot at 0.99, and T₊₊ > 0 at every readable one of 0.9, 0.99, 0.999 |
| W | the same with T₊₊ < 0 at every one |
| U | readable snapshot at 0.99, and the signs at the readable thresholds differ or one is 0 |
| F | any other end |

F has five sub-cases, stored with the run: **F1** status 2 (time step below the floor) with no readable snapshot at 0.99;
**F2** status 1 (the constraint march reached m ≥ 0.999999 inside one step) with none; **F3** status 3 (step cap 3e6);
**F4** a non-finite number in the final state; **F5** status 0 but a snapshot at 0.99, peak max m ≥ 0.99, last max m ≥ 0.3,
or t_end reached with peak > 0 (not dispersed). In #45 status 2 counted as collapse; here it does not by itself.

F2 needs a word. The march integrates the Hamiltonian constraint outward; when m passes 1 inside a time step the next state
has no cell between 0.9 and 0.999999, so there is nothing to read at 0.99. This is a statement about the step, not about the
physics, and it is the case the task calls a CFL-dependent breakdown. §5 tests it.

Recorded for every run, not part of the classes: T₋₋ and W_G/w(R_h) at each threshold, the peak, the end time, the step
count. For F runs the report also prints the sign of T₊₊ at the highest readable lower threshold (0.9 or 0.5), as a
reading only; it is never used to assign H or W.

## 5. Runs, boundaries, agreement

**Evolutions.** Each (B, p) is one evolution of `admix.run` through `omap.py job`: Lg = 125 dx, r_max = 30, CFL 0.3
recomputed each step, dt floor 1e-7 dx CFL, KO ε = 0.5, t_end = 15. One job is one B at one dx; it evolves the 19 values of p,
then bisects (stage "refine").

**Boundary rule.** Each pair of neighbouring evolved points with different classes is bisected along p at fixed B, at both dx,
until the pair is at most 1e-5 wide relative to its upper point; for an F|H or F|U pair the width is 1e-3 (the edge of a
band where nothing can be read is not a sharp object, and bisecting it to 1e-5 would cost a third more). A job stops
bisecting after 120 refine evolutions and then exits with code 1; the pairs left wider are listed.

**What an error bar is here.** A reported boundary is the bracket [p_lo, p_hi] where bisection ended, a spread of one
estimator at one dx, not an enclosure. Near a threshold #45 found classification that is not monotone on a scale of about
1.5e-6 relative (at dx = 1e-3 and 4e-4; 1.5e-8 at 1e-4), below the 1e-5 width; so a bracket can hide further class changes
inside it. The difference between the two dx is a second, separate spread; two dx do not make a convergence order.

**Two resolutions.** dx_f and dx_c = 2 dx_f, chosen by the pilot of §8 between (1e-4, 2e-4) and (2e-4, 4e-4).

**Agreement rule between the two dx** (declared before data). At each B:

1. *Grid agreement*: a grid point agrees if it has the same class at both dx. Reported as a count per B.
2. *Boundary agreement*: a boundary of one dx (a pair of classes X|Y) agrees with the other dx if the other has the same
   X|Y pair and the two bracket midpoints differ by at most 3e-5 of the midpoint (3e-3 for F|H and F|U).
3. The map's statement for a point or boundary is *numerical evidence at both dx* if it agrees, and *one resolution* if not.
   A disagreement is reported with the size of the shift; nothing is averaged.

**F and CFL.** Every F grid point of the map, at both dx, is rerun at CFL 0.15 and 0.45, and so is every grid point of B = 0.5
and B = 1.0 (which also tests that D and H do not move with CFL). Reported per point: the class and sub-case at each CFL, and
whether F moves, meaning the class at either CFL is not F. At dx = 2e-3 the dev probe (12 points, B = 0.3, 0.5, 1.0, three
D, three H, six F) gave the same class, end time and peak at all three CFL to the printed digits, so the F2 bands were not
a function of the step there; the map repeats this at the dx of record.

**Stops.** A W anywhere (including a refine point) stops the map: no new job is launched, running jobs finish. The W is rerun
at both dx and at dx_f/2, with T₊₊ printed at each threshold; K4 is rerun; it is posted as a result, not as a control failure,
and the coordinator decides. A control that fires on real data (for example a trapped sphere at p = 0, K2) stops the work
until the cause is known. A memory reading never stops anything.

## 6. Controls

Each is run through the same driver and classifier by `check_omap.py Kn`, exits non-zero when it fails, and has a
`--mutate=` that makes it fail. Each mutation is run once before its control is relied on. Bounds are fixed here; the dev
runs at dx = 2e-3 that calibrated K1's T₊₊ bound are in `I46-rpi5/dev/controls_dev/` and are not runs of record.

| id | what is planted | pass | mutation |
|---|---|---|---|
| K1 | boost family, `--proportional` (ghost profile = normal profile, centre 3 width 1): (χ_N, χ_G) = (p, B) f is one normal field √(p² − B²) | the B = 0 column is the seven normal amplitudes p′ ∈ {0.12, 0.17, 0.2, 0.25, 0.4, 0.8, 1.5}, bisected to 1e-5; at B ∈ {0.5, 1.0, 2.0} the images p = √(p′² + B²) are evolved and bisected to 1e-5; then (a) at every evolved point of the B column the class equals the B = 0 class at p′ = √(p² − B²) (evolved there if not already); (b) T₊₊ at 0.9, 0.99, 0.999 equal to relative 1e-8 at every such point at least 1e-3 (relative) from the B = 0 first edge (nearer, only the class, which contains the sign, is compared and the T₊₊ difference is printed); (c) the first edge that leaves D has its bracket midpoint at √(p0² + B²) to relative 2e-5, p0 the B = 0 first-edge midpoint; (d) only D, F and H occur (no W, no U) | `ghostsign_ham` |
| K2 | pure ghost, p = 0, B ∈ grid, B > 0 | status 0, class D, peak max m ≤ 1e-12, max m over all sampled times ≤ 1e-12, t = t_end | `ghostsign_ham` |
| K3 | the B = 0 column against #45's stored p*₀ at dx = 2e-4 (raw `I45-rpi5/d4/B0_dx2e-4.jsonl`, also `1e-4`) | (b, before the map) same config as #45's; the stored bracket ends `lo` (D) and `hi` (not D) rerun through the same evaluator give the same class, status, end time and peak to relative 1e-9; (a, after the map) the map's B = 0 first non-D bracket at that dx contains #45's p*₀ within relative 1e-5 | `ham_coeff`, and `lapse_coeff` (each tested at dx = 2e-4 on the stored ends before this note was fixed: lo no longer D, hi changed) |
| K4 | the classifier on 16 planted records with known T₊₊ signs: H, W, two U, an H with two thresholds, an H whose 0.99 snapshot is filler, F1–F5, D and a pure-ghost D; and two planted T₊₊ values (0.03 and −0.21) | every record gets its planted class; T₊₊ from `admix.horizon_diag` on planted snapshots equals the planted value to 1e-12 | `cls_sign`, `cls_status2`, `cls_filler` (each must change at least one planted class) |
| K5 | the energy identity hc = (W_N + ε_G W_G − w(R_h))/w(R_h) of `horizon_diag` (`check_admix.py`'s bound) | \|hc\| ≤ 1e-9 at every readable snapshot of the boost-family collapsing runs (`k5`) and of every job of the map (`hc PATH...`) | `ghostsign_ham` |

K1 as first written compared the pairs of class edges of the two bisections and a T₊₊ bound at every point. Dev runs at
dx = 2e-3 (`I46-rpi5/dev/controls_dev/v1_stale`, `v2_stale`, not runs of record) showed two defects of the control, not of the
code. (1) At B = 0.5 the bisection of the B column landed on the pairs D|H, H|F, F|H and that of B = 0 on D|F, F|H: the
region just above the edge is a thin D, H, F, H sequence (about 3e-5 wide), and the two bisections sample different points of
it. Evaluating B = 0 at the image of every point the B column evolved (24 of 24 at B = 0.5) gave the same class at all of
them, so the equivalence holds and only the pair comparison was wrong. (2) T₊₊ at 0.99 differed by 1.76e-8 at one point
2.7e-5 from the edge: shifting the B = 0 input by 3e-15 relative (the roundoff of the image p) moves T₊₊ at 0.99 by 8e-9
(1e-14: 2.5e-8, 1e-13: 2.6e-7, linear), so T₊₊ is not conditioned that close to the edge. K1 now tests the class at every
point and the first edge's position, and T₊₊ only where it is conditioned. The two bounds, 1e-8 (calibrated at 1.4e-11
worst over nine grid pairs) and 2e-5, are not changed by these findings.

K1's mutation is `ghostsign_ham`, the sign of the ghost in the Hamiltonian constraint. #45's table
(`I45-rpi5/planted/mutations_table.md`) shows this mutation does not give the exact circle p² + B² = p*₀² of ε_G = +1 data
(at B = 0.1 the mutated edge is 0.20287, the circle is 0.15567): the slicing condition keeps its ghost sign. K1 therefore
tests against the hyperbola and prints the mutated result next to it; the mutation only has to make K1 fail.

The boost equivalence is exact in the discrete scheme, so K1 does not depend on dx; it runs at dx = 2e-3 and again at the
coarser dx of record. K2 runs at the coarser dx of record for every B > 0, and at the finer dx for B = 0.5, 1.0 and 2.0
(a pure-ghost run lasts to t_end = 15 and costs about 100 times a dev run at 10 times finer dx). K3 (b) runs at dx = 2e-4,
which both pairs of §8 contain. K4 has no dx. K5 reads K1 and every job of the map.

The K3 (a) comparison is against the first *non-D* edge. #45's stored B = 0 bracket at dx = 2e-4 is D|F1 (its `hi` end is a
status-2 run with peak about 0.97 and no 0.99 snapshot), so a thin F band sits between D and the first H at B = 0 and
the map's B = 0 column has a D|F and an F|H edge (at dx = 2e-3 their midpoints are 5.5e-6 apart, relative 3.0e-5).

## 7. Predictions, written before the map

- **P1** (from `bh_to_wormhole.md` §6 item 1): no W. Every run that reaches 0.99 has T₊₊ > 0 at the first marginally trapped
  sphere, at every B and p of the grid. A W is a result, not a control failure; §5 says what then happens.
- **P2**: a U or F is not a W. F says that the code could not read; U says that the sign changed between 0.99 and 0.999, which
  is a statement about T₊₊ at the sphere at two successive times, not about the throat.
- **P3** (K1, exact): along the boost family the first non-D edge is the hyperbola, and T₊₊ > 0 on every H.

## 8. Pilot, resolutions, schedule

The hardest case is the largest B near its boundary at the finer dx. Pilot: B = 2.0 at p = 0.48125 (an F5 run that lasts to
t_end), 0.6125 (D side of the dev edge) and 0.61875 (H side), at dx = 1e-4, one process each, nice 10.
**Stop condition:** if the slowest of the three takes more than 300 s of wall time, or is not done at 900 s (stopped by
its exact PID), the pair of record is (4e-4, 2e-4); otherwise it is (2e-4, 1e-4). Either pair contains dx = 2e-4 of #45's
stored B = 0 runs (K3). The pilot and its choice are posted before the controls are run.

Schedule: pilot; controls K1–K5 and their mutations (§6); map at dx_c and dx_f as jobs of one B each, in a load-gated
queue (jobs.txt, `flock`, a job starts only when the 15-minute load is below 4), at most 3 single-thread processes while
choptuik-large-d is idle and 1 otherwise, `nice -n 10`, `OMP_NUM_THREADS=1`, launched with `setsid nohup` so a session
restart cannot end them, one jsonl line per evolution; CFL reruns; report. Estimated cost: 12 B × (19 + about 60) evolutions
per dx; the pilot gives the per-run time.

## 9. Results

Written 2026-12-19, after the map of record. Every number below is read from a file listed in §9.13, produced by the
command beside it. Status words are AGENTS.md's. Every statement about T₊₊ is *numerical evidence* at the thresholds the
code can read (the first sphere where max m reaches 0.9, 0.99 and 0.999, at two grid spacings). Nothing is read at m = 1.

### 9.1 Answer

No W appeared. Of 1546 evolutions none has T₊₊ < 0 at every readable threshold, and every H run has T₊₊ > 0 at 0.9, 0.99
and 0.999, so P1 holds at the thresholds the code can read. 55 runs are U (T₊₊ positive at 0.9 and negative at 0.999, or
in six runs at 0.99) and 361 are F (nothing readable at 0.99), so the sign of T₊₊ at m → 1 is not decided there. The
first edge that leaves D rises from p = 0.185 at B = 0 to 0.541 at B = 1.5 and is the same bracket at both dx. None of
the 75 F grid points rerun at CFL 0.15 and 0.45 changes class (§9.7).

### 9.2 What ran

| step | what | result |
|---|---|---|
| pilot | B = 2.0 at p = 0.48125, 0.6125, 0.61875, dx = 1e-4 | 203 s the slowest, under the 300 s stop, so the pair of record is (dx_c, dx_f) = (2e-4, 1e-4) |
| controls | K1–K5 plain, 7 runs | all rc 0 |
| controls | K1–K5 with `--mutate=`, 9 runs | all rc 1: 16 of 16 on target (§9.8) |
| map | 24 jobs (12 B × 2 dx), 1546 evolutions | all rc 0, no `STOP_W`; wall time in the table below |
| after the map | K3 (a) at both dx; K5 on the 24 files | K3 (a) passes; K5 fails on 2 of 24 files (§9.8, §9.9) |
| CFL reruns | 48 jobs, 274 evolutions (137 grid points at CFL 0.15 and 0.45) | all rc 0, no `STOP_W`; 4.25 h of one process (§9.7) |

| dx | evolutions | wall (h) |
|---|---|---|
| 0.0002 | 790 | 6.56 |
| 0.0001 | 756 | 13.87 |

The queue ran 2026-12-18 23:54 to 2026-12-19 07:00 on three workers, about 7.1 h. The sum of the wall times
is 20.43 h of one process. §8's count was 12 × (19 + about 60) = 948 evolutions per dx; 790 and 756 ran (−16.7%, −20.3%).
The launch comment on #46 (id 7863458041) estimated about 35 h on one process and about 12 h on three; the run took
20.43 h and 7.1 h (−41.6% and −40.8%).

Commands, from `notes/ghost_admixture` (`PY=~/Source/negative-mass-venv314/bin/python`,
`R=../../../negative-mass-raw/I46-rpi5/map`):

```
$PY omap_map.py map $R --csv=outcome_map > outcome_map_report.txt        # exits 1: a U run exists
$PY outcome_map_graph.py $R --out=outcome_map.svg > outcome_map_graph.out
$PY omap_report.py signs $R > outcome_map_signs.txt
$PY omap_report.py edges outcome_map_boundaries.csv > outcome_map_edges.txt
$PY omap_map.py cfl $R $R/cfl > outcome_map_cfl.txt
$PY omap_report.py cflspread $R $R/cfl > outcome_map_cflspread.txt
```

### 9.3 The map

Class at every grid point, dx_c / dx_f (one letter when equal), columns B. Rows are in `outcome_map_report.txt`, which
recomputes every class from the stored runs.

| p \ B | 0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.8 | 1 | 1.2 | 1.5 | 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.1 | D | D | D | D | D | D | D | D | D | D | D | D |
| 0.2 | H | H | D | D | D | D | D | D | D | D | D | D |
| 0.25 | H | H | H | D | D | D | D | D | D | D | D | D |
| 0.3 | H | H | H | H | D | D | D | D | D | D | D | D |
| 0.35 | H | H | H | F | H | D | D | D | D | D | D | D |
| 0.4 | H | H | H | H | F | H | H | D | D | D | D | D |
| 0.45 | H | H | H | H | H | F | H | H | D | D | D | D |
| 0.5 | H | H | H | H | U | H | F | H | H | D | D | F |
| 0.55 | H | H | H | H | H | H | H | F/H | H | H | H | F |
| 0.6 | H | H | H | H | H | H | H | F | F | F | H | D |
| 0.65 | H | H | H | H | H | H | U/H | H | F | F | F | H |
| 0.7 | H | H | H | H | H | H | H | H | H | F | F | H |
| 0.8 | H | H | H | H | H | H | H | H | H | H | H | F |
| 0.9 | H | H | H | H | H | H | H | H | U/H | H | H | H |
| 1 | H | H | H | H | H | H | H | H | H | H | H/U | H |
| 1.2 | H | H | H | H | H | H | H | H | H | H | F | H |
| 1.5 | H | H | H | H | H | H | H | H | H | H | H | F |
| 2 | F | F | F | F | F | F | F | F | F | H | H | H |
| 2.5 | F | F | F | F | F | F | F | F | F | F | F | H |

![outcome map](outcome_map.svg)

`outcome_map.svg` draws the same classes from the raw records (`outcome_map_graph.py`); `outcome_map_graph.out` prints
its numbers. Grid points by class and F sub-case, from `outcome_map_signs.txt`:

| dx | D | F1 | F2 | F5 | H | U | total |
|---|---|---|---|---|---|---|---|
| 0.0002 | 58 | 20 | 16 | 2 | 129 | 3 | 228 |
| 0.0001 | 58 | 20 | 15 | 2 | 131 | 2 | 228 |

Reading the map:

- D is below the first edge and H above it, at every B ≤ 1.5. At B = 2.0 an F5 band (the run neither disperses nor reaches
  0.99 by t = 15) sits between p = 0.480 and 0.578, a D point follows at p = 0.6, and H starts at p = 0.614.
- F2 points (the constraint march passes m = 1 inside one step) start at B = 0.3 (p = 0.35), just above the first edge,
  widen to three grid points at B = 1.2 (p = 0.6, 0.65, 0.7), and recur at p = 1.2 (B = 1.5) and p = 0.8, 1.5 (B = 2.0).
- F1 points (the time step falls below its floor, peak max m 0.984–0.992, no snapshot at 0.99) fill the high-p end:
  p = 2.0 and 2.5 for B ≤ 1.0, p = 2.5 for B = 1.2 and 1.5, none at B = 2.0. Their lower edge is at p ≈ 1.65–1.68 (B = 0)
  to 2.27–2.29 (B = 1.5), §9.4. No F3 or F4 occurs.
- 224 of 228 grid points have the same class at both dx. The four that differ: (B, p) = (0.8, 0.55) F/H,
  (0.6, 0.65) U/H, (1.0, 0.9) U/H, (1.5, 1.0) H/U. Each lies next to an F or U band.

### 9.4 Boundaries

first edge that leaves D: bracket midpoints, relative widths, and the hyperbola sqrt(p0^2 + B^2) of the boost family

| B | pair | p* dx_c | width dx_c | p* dx_f | width dx_f | (p*_f - p*_c)/p*_c | hyperbola | p*_c / hyperbola |
|---|---|---|---|---|---|---|---|---|
| 0 | D|H | 0.185026 | 8.25e-06 | 0.185026 | 8.25e-06 | +0.0000% | 0.1850 | 1.000 |
| 0.1 | D|H | 0.199660 | 7.64e-06 | 0.199660 | 7.64e-06 | +0.0000% | 0.2103 | 0.949 |
| 0.2 | D|H | 0.233651 | 6.53e-06 | 0.233651 | 6.53e-06 | +0.0000% | 0.2725 | 0.858 |
| 0.3 | D|H | 0.274323 | 5.56e-06 | 0.274323 | 5.56e-06 | +0.0000% | 0.3525 | 0.778 |
| 0.4 | D|H | 0.315819 | 9.66e-06 | 0.315819 | 9.66e-06 | +0.0000% | 0.4407 | 0.717 |
| 0.5 | D|H | 0.355107 | 8.59e-06 | 0.355107 | 8.59e-06 | +0.0000% | 0.5331 | 0.666 |
| 0.6 | D|H | 0.389815 | 7.83e-06 | 0.389815 | 7.83e-06 | +0.0000% | 0.6279 | 0.621 |
| 0.8 | D|H | 0.440816 | 6.92e-06 | 0.440816 | 6.92e-06 | +0.0000% | 0.8211 | 0.537 |
| 1 | D|H | 0.473665 | 6.44e-06 | 0.473665 | 6.44e-06 | +0.0000% | 1.0170 | 0.466 |
| 1.2 | D|H | 0.500883 | 6.09e-06 | 0.500883 | 6.09e-06 | +0.0000% | 1.2142 | 0.413 |
| 1.5 | D|H | 0.541051 | 5.64e-06 | 0.541051 | 5.64e-06 | +0.0000% | 1.5114 | 0.358 |
| 2 | D|F | 0.480299 | 6.35e-06 | 0.480318 | 6.35e-06 | +0.0038% | 2.0085 | 0.239 |
| 2 | D|H | 0.613919 | 9.94e-06 | 0.613919 | 9.94e-06 | +0.0000% | 2.0085 | 0.306 |

last H|F edge above p = 1.5 (an F1 band: the step falls below the floor, no snapshot at 0.99)

| B | p* dx_c | width dx_c | p* dx_f | width dx_f | shift of the midpoint |
|---|---|---|---|---|---|
| 0 | 1.65283 | 5.91e-04 | 1.68311 | 5.80e-04 | +1.83% |
| 0.1 | 1.65576 | 5.90e-04 | 1.68506 | 5.79e-04 | +1.77% |
| 0.2 | 1.66357 | 5.87e-04 | 1.69385 | 5.76e-04 | +1.82% |
| 0.3 | 1.67725 | 5.82e-04 | 1.70654 | 5.72e-04 | +1.75% |
| 0.4 | 1.69482 | 5.76e-04 | 1.72412 | 5.66e-04 | +1.73% |
| 0.5 | 1.72607 | 5.66e-04 | 1.74854 | 5.58e-04 | +1.30% |
| 0.6 | 1.75732 | 5.56e-04 | 1.78369 | 5.47e-04 | +1.50% |
| 0.8 | 1.82764 | 5.34e-04 | 1.85596 | 5.26e-04 | +1.55% |
| 1 | 1.92432 | 5.07e-04 | 1.94971 | 5.01e-04 | +1.32% |
| 1.2 | 2.03027 | 9.62e-04 | 2.04980 | 9.52e-04 | +0.96% |
| 1.5 | 2.27051 | 8.60e-04 | 2.29199 | 8.52e-04 | +0.95% |

boundaries by class pair (both dx), and how many agree by the rule of section 5

| pair | listed | agree |
|---|---|---|
| D|F | 2 | 0 |
| D|H | 24 | 24 |
| F|D | 2 | 0 |
| F|H | 24 | 19 |
| F|U | 1 | 0 |
| H|F | 44 | 20 |
| H|U | 7 | 0 |
| U|F | 3 | 0 |
| U|H | 5 | 0 |
| all | 112 | 63 |

What an error bar is here: a bracket is where bisection stopped, a spread of one estimator at one dx. It is not an
enclosure and not a convergence order. The shift between the two dx is a separate number and does not give an order.
Thin bands inside a bracket are not excluded: the next paragraph shows one.

- **First edge.** The D|H brackets are the same dyadic interval at both dx for every B ≤ 1.5 and for the D|H edge of
  B = 2.0, so the shift is below the bracket width, at most 1e-5 relative. 24 of 24 D|H boundaries agree. The edge is 0.949 of the
  boost hyperbola at B = 0.1 and 0.358 at B = 1.5 (column "p*_c / hyperbola").
- **B = 2.0 has two first edges**: D|F at 0.480299 (dx_c) and 0.480318 (dx_f), which differ by +0.0038% (more than 3e-5, so
  the rule marks it as not agreeing), and D|H at 0.613919 at both dx.
- **Ghost content at the first edge.** At the first non-D bracket of B = 2.0 the flat W_G/W_N(t = 0) is 11.10 and the
  a-weighted one 1.51 (`outcome_map_first_edge.txt`). The flat ratio passes the "at least 3" of the task from B = 1.2
  (3.67); the a-weighted ratio is at most 1.52 (design §2). The p*(B) column is a reading of these data, not a prediction:
  the hyperbola is the edge of the boost family, whose fields have equal profiles.
- **The F1 edge at high p is a numerical limit, not a physical edge.** It moves +0.95% … +1.83% between dx_c and dx_f
  (table above). At the F1 grid points it does not move with CFL, but the F1 trigger contains no CFL (§9.7).
- **Interior band edges.** 20 of 22 H|F boundaries below the F1 edge agree, and 19 of 24 F|H boundaries. The ones that do
  not are at B = 1.5 and 2.0 (rule: 3e-3). F|H at B = 1.5: 0.7895 and 0.7941 (+0.59%), and 1.2697 at dx_c with no F|H
  within the rule at dx_f (nearest 1.2802, +0.83%). F|H at B = 2.0: 1.8071 and 1.7935 (−0.76%). H|F at B = 2.0: 1.3857 and 1.3998 (+1.02%).

**B = 0.** The design expected a D|F and an F|H edge here (§6, last paragraph). The map finds D|H at both dx, bracket
[0.18502502, 0.18502655] (relative width 8.25e-6). #45's stored F run at p = 0.1850259425293188 (K3 (b), class F1, peak
0.9728) lies inside that bracket. So a thin D, F, H structure sits inside it, and bisection, which refines only the pair it
is handed, ended on the pair D|H. This is the non-monotone structure §5 warns about, not a failure of K3 (a), which passes
(both brackets contain #45's p*₀ = 0.185025942 at dx_c and 0.185025941 at dx_f).

### 9.5 T₊₊, T₋₋ and W_G/w(R_h)

T₊₊ at every readable snapshot (R_h is the first cell where max m reaches the threshold; a snapshot is readable when its
cell is not the constraint march's filler):

| threshold | T_++ > 0 | T_++ < 0 | T_++ = 0 |
|---|---|---|---|
| 0.9 | 1143 | 0 | 0 |
| 0.99 | 864 | 6 | 0 |
| 0.999 | 220 | 49 | 0 |

| threshold | T_-- > 0 | T_-- < 0 | T_-- = 0 | max W_G/w(R_h) |
|---|---|---|---|---|
| 0.9 | 869 | 274 | 0 | 30926.4 |
| 0.99 | 727 | 143 | 0 | 27612.7 |
| 0.999 | 198 | 71 | 0 | 581.18 |

U runs, signs at 0.9, 0.99, 0.999 ('.' = no readable snapshot):

| B | dx | signs | runs | p range | T_++ at 0.999, min | T_++ at 0.999, max |
|---|---|---|---|---|---|---|
| 0.4 | 0.0002 | ++- | 12 | 0.491354 ... 0.500558 | -7.537e-02 | -5.346e-05 |
| 0.4 | 0.0001 | ++- | 9 | 0.491388 ... 0.506305 | -5.916e-02 | -1.428e-04 |
| 0.6 | 0.0002 | ++- | 8 | 0.65 ... 0.659064 | -8.565e-02 | -2.319e-05 |
| 1 | 0.0002 | ++- | 11 | 0.849951 ... 0.952533 | -6.114e-02 | -6.905e-05 |
| 1.5 | 0.0002 | +-. | 5 | 1.17187 ... 1.275 | - | - |
| 1.5 | 0.0001 | ++- | 9 | 0.997656 ... 1.28203 | -6.308e-02 | -5.481e-08 |
| 1.5 | 0.0001 | +-. | 1 | 1.28232 ... 1.28232 | - | - |

- **No W.** No run has T₊₊ < 0 at every readable threshold. 815 runs are H: T₊₊ > 0 at 0.9, 0.99 and 0.999 wherever they
  are readable. The smallest relative margin T₊₊/(|T₊₊,N| + |T₊₊,G|) at 0.99 in H is at least 0.094 at every B and dx
  except B = 1.5 at dx_f (3.558e-3, `outcome_map_graph.out`). That value is the refine point p = 1.2826171875 (T₊₊ at 0.99
  is 8.473e-9, W_G/w 22.9), 3e-4 above the +−. run at p = 1.2823 whose T₊₊ at 0.99 is −3.189e-8: T₊₊ at 0.99 goes through
  zero between them. A second case: at B = 1.5, dx_f, p = 1.02686767578125 (H, refine) T₊₊ at 0.999 is +3.225e-5, relative
  2.26e-5, next to the U|H edge at 1.026859 (rows of `outcome_map_points.csv`).
- **U, the ++− pattern (49 runs).** T₊₊ is positive at 0.9 and 0.99 and negative at 0.999, at B = 0.4, 0.6, 1.0 and 1.5,
  with T₊₊ at 0.999 from −8.565e-02 to −5.481e-08. The design's P2 describes this pattern.
- **U, the +−. pattern (6 runs, all B = 1.5, p from 1.1719 to 1.2823).** T₊₊ is positive at 0.9 and negative at 0.99; there
  is no readable cell at 0.999. The six readings are −4.757e-09 … −1.489e-07 against T₊₊,N and T₊₊,G of order 3e-7 … 1e-6
  (relative −0.0045 … −0.078), with |hc| ≤ 5.2e-15. These are not roundoff, and five of the six are at dx_c. P2's wording
  (a sign change between 0.99 and 0.999) does not cover this pattern; it is reported as it is.
- **The U bands do not match between the two dx.** 0 of 16 boundaries with a U side agree by the rule (§9.4). U occurs
  at B = 0.4 at both dx, at B = 0.6 and 1.0 only at dx_c, and at B = 1.5 at both dx but in different p intervals. A U band
  is a place where the sign of T₊₊ at the sphere changes between successive times; its position depends on the grid.
- **T₋₋** takes both signs: negative at 274 of 1143 readable snapshots at 0.9, 143 of 870 at 0.99 and 71 of 269 at 0.999
  (table above). T₋₋ is not the sign that decides the horizon type (§1), so this is a reading, not a class.
- **W_G/w(R_h)** reaches 30926 at 0.9, 27613 at 0.99 and 581 at 0.999 (table above; all three maxima are at B = 2.0). The energy identity
  (K5) gives W_N = W_G + w(R_h) at the sphere, so W_G/W_N < 1 there by construction; a large W_G/w means a net mass w
  left over from two nearly cancelling energies, and T₊₊ is a sum of two nearly cancelling terms in the same way.

### 9.6 Predictions

| id | statement | result |
|---|---|---|
| P1 | no W: T₊₊ > 0 at every run that reaches 0.99 | holds at 0.9, 0.99 and 0.999 for the 815 H runs; 55 U runs and 361 F runs are not covered (*numerical evidence*) |
| P2 | a U or F is not a W | holds; the ++− pattern fits the wording, the +−. pattern (6 runs) does not, see §9.5 |
| P3 | K1 exact along the boost family: hyperbola, T₊₊ > 0 on every H | K1 passes at dx = 2e-3 and 2e-4 (*numerical evidence*, §9.8) |

### 9.7 F and CFL

The 137 grid points of the plan (every F point at both dx, and every grid point of B = 0.5 and 1.0) were rerun at CFL 0.15
and 0.45 with `--norefine`: 274 evolutions in 48 jobs, all rc 0, no `STOP_W`. The sum of the `wall` fields is 4.25 h of one
process; the queue ran 2026-12-19 07:04 to 08:39 on three workers. The table prints a class as the letter and the sub-case,
so `FF1` is class F, sub-case F1 (`outcome_map_cfl.txt`, one row per point).

| class at CFL 0.3 | points at dx_c | points at dx_f | same class and sub-case at CFL 0.15 and 0.45 |
|---|---|---|---|
| D | 12 | 12 | 24 of 24 |
| H | 18 | 19 | 37 of 37 |
| U | 1 | 0 | 1 of 1 |
| F1 | 20 | 20 | 40 of 40 |
| F2 | 16 | 15 | 31 of 31 |
| F5 | 2 | 2 | 4 of 4 |
| all | 69 | 68 | 137 of 137 |

**F does not move with CFL at any of the 75 F grid points** (*numerical evidence*, CFL 0.15 to 0.45, grid points only). The
T₊₊ sign pattern is also equal at all 274 comparisons. A second table, `outcome_map_cflspread.txt`, was added after the
runs to read how much the stored end time and peak max m change; it is post hoc and no class rule uses it.

- **F2** is the informative case, and it is the one the task calls a breakdown that may depend on CFL. All 31 points end
  with status 1 at every CFL. The end time differs from CFL 0.3's by at most 6.0e-5. The peak max m differs by at most
  2.5e-5 where both peaks are below 1; in 6 of 62 comparisons one peak is above 1, an overshoot in the last step (1.7186
  against 0.9873 at B = 0.8, p = 0.6, dx_c, CFL 0.15), so the peak is not a reading there.
- **F1 is not a test of CFL.** The floor is `dt_floor_rel × dx × cfl` and `dt` is `cfl` times a function of the state
  (`admix.py`, `cfl_dt` and its caller), so the trigger does not contain CFL. In 78 of the 80 F1 comparisons the run stops
  before its first step, at t = 0: the initial data trip the floor. The other two (B = 1.0, p = 2.0, dx_f) stop at
  t = 7.4e-10 after 179, 357 and 119 steps at CFL 0.3, 0.15 and 0.45. So at these points F1 is set by the initial data and
  a trigger without CFL. The evolutions that bisect the H|F1 edge (p* from 1.65 at B = 0 to 2.29 at B = 1.5) were not
  rerun, and §9.4's statement that this edge moves with dx is unchanged.
- **F5** (B = 2.0, p = 0.5 and 0.55, both dx) has status 0 at all three CFL.
- **D, H and U** give the same class at every CFL. One end status moves: B = 1.0, p = 0.55, dx_c ends with status 2 at CFL
  0.3 and 0.15 and status 1 at 0.45, 1.6e-9 apart in end time. The class is H at all three, since H needs only the
  snapshots at 0.9, 0.99 and 0.999.

What this does not cover: CFL below 0.15 or above 0.45; the boundaries (not rerun); and the U bands at B = 0.4, 0.6 and
1.5, which are not in the set. The one U point in the set, B = 1.0, p = 0.9 at dx_c, is U at all three CFL with the same
sign pattern, and the same point is H at dx_f at all three CFL. So at that point the change of class between dx_c and dx_f
(§9.4) is a dx dependence, not a CFL dependence.

### 9.8 Controls

| id | result | numbers (raw `controls/*.log`) | mutation |
|---|---|---|---|
| K1 | pass at dx = 2e-3 and 2e-4 | class equal to B = 0 at every evolved point (18 of 18, 17 of 17, 15 of 15 at B = 0.5, 1, 2 at 2e-3); T₊₊ worst relative difference 6.48e-10 (bound 1e-8); first edge within 2.25e-6 of the hyperbola (bound 2e-5) | `ghostsign_ham` fails both dx |
| K2 | pass at both dx | 6 of 6 values of B > 0 at each dx: D, status 0, t = 15, max m 0 | fails at 11 of 11 values of B (class W, status 2, from B = 0.3; class D with a peak of 7.2 and 2.6 at B = 0.1, 0.2) |
| K3 | (b) pass, (a) pass at both dx | stored ends: class and status equal to 1e-9; map bracket [0.18502502, 0.18502655] contains #45's p*₀ | (b) `ham_coeff` and `lapse_coeff` fail; (a) with the B = 0.1 edge in place of B = 0 fails |
| K4 | pass | 0 of 16 planted classes missed; planted T₊₊ 0.03 and −0.21 recovered | 4, 1 and 2 of 16 missed under the three mutations |
| K5 | pass on K1's runs (12 snapshots, worst 1.83e-14); **fails on 2 of 24 map files** | B = 2.0 at both dx: one snapshot each over 1e-9 (9.51e-9 and 1.04e-8) | `ghostsign_ham`: 10 of 10 over, worst 0.97 |

The K5 failure is real data firing a control, and the bound is not loosened. The cause: with W_G/w(R_h) of order 3e4 the
quantity hc = (W_N − W_G − w)/w is conditioned about ratio × 1.1e-16. `omap_report.py hccond` reads |hc| in units of
ε × the largest term: 24 of 24 files have a worst value of at most 20 (`hccond_map.txt`, raw `map/post/`), and the two B = 2.0
files are at 10.06 and 6.93, so the 1e-9 of the design is the wrong bound at large W_G/w. This conditioned reading was chosen
after the failure, and it is labeled post hoc. K5 is reported FAILED on 2 of 24 files. The other 22 files pass the bound as
written.

### 9.9 Discrepancies

1. **B = 0 first edge** is D|H, where §6 expected D|F then F|H (§9.4). A known F point lies inside the bracket.
2. **K5** fails on the two B = 2.0 files, cause above (§9.8). The design's bound does not account for cancellation.
3. **The dev scan** (§3) said U runs "always" have T₊₊ > 0 at 0.9 and 0.99 and < 0 at 0.999 with magnitudes 6e-2 to 7e-1.
   The map has T₊₊ at 0.999 as small as −5.481e-08 (B = 1.5, dx_f) and six +−. runs, and U at B = 0.6 and 1.0 which the dev
   scan did not show.
4. **P2's wording** covers the ++− pattern only (§9.5).
5. **Cost** was 41.6% under the launch estimate and 16–20% under §8's evolution count (§9.2).
6. **U and F boundaries do not agree** between dx_c and dx_f by the rule of §5: 49 of 112 boundaries do not (§9.4). This is a
   finding of the map, not a defect, and it is why the map's statement for those points is *one resolution*.
7. **F1 is not a CFL test.** The design (§5) reruns every F point at two other CFL. For F1 the trigger has no CFL and 78 of
   the 80 comparisons stop before the first step (§9.7). The F1 reruns agree by construction; the F2 points are the test.

### 9.10 What the polar-areal code cannot see

- It cannot pass the first sphere where 2m/r → 1. It reads T₊₊ at m = 0.9, 0.99 and 0.999, not at m = 1. In 55 U runs
  the sign changes inside that range, so the sign on the trapped sphere is not determined here.
- It cannot follow a trapped sphere after it forms. A throat that opens on an outer trapping horizon after formation (the
  transient throats of [NRM12], a different model) is out of reach. The map says only that the sphere about to be trapped
  has positive T₊₊ wherever it can be read.
- It cannot read an F run: 361 runs have no readable cell at 0.99 (step floor, or the march passing m = 1 inside one step).
- It has a regular centre and ℓ = 0 only, in D = 4, with #45's Gaussians (normal centre 3 width 1; ghost centre 2 width 0.7).
  Other profiles are not mapped.

A **double-null evolution with a regular centre** would add four things. It continues past m = 1, so T₊₊ is read on the
trapping horizon itself and not at m = 0.999. It follows the horizon after formation, so a negative flux that arrives
later is seen, and it can say whether the horizon becomes timelike. It reads the U and F runs, which this gauge cannot. And
it can be checked against this map at m < 0.999, where both codes read. `wormhole_evolution/dn.py` (#39) has the null
coordinates but no regular centre (its `design.md` §10, question 7); adding one is the follow-up of §9.12.

### 9.11 Status words

| claim | status |
|---|---|
| no W at the first sphere that can be read, at 0.9, 0.99, 0.999, both dx | *numerical evidence* |
| the first non-D edge p*(B) of the table in §9.4 | *numerical evidence* at both dx (a bracket, not an enclosure) |
| the high-p F1 edge is a numerical limit that moves with dx | *numerical evidence*; its edge evolutions were not rerun at other CFL (§9.7) |
| no F grid point moves with CFL 0.15 to 0.45 (75 of 75; the F2 points, 31, are the test, F1 is not) | *numerical evidence* |
| U runs exist; their sign pattern and location depend on dx | *numerical evidence* |
| the sign of T₊₊ at m = 1 in U and F runs | undetermined here |
| §6 item 1 of `bh_to_wormhole.md` (first sphere is made by the normal field) | *conjecture*, not contradicted at 0.9–0.999 |
| the boost family is exact in the discrete scheme (K1) | *numerical evidence*, to 6.48e-10 relative in T₊₊ |

### 9.12 Follow-ups

1. **Double-null evolution with a regular centre, two scalars (the follow-up of #39's code).** Reads T₊₊ on the trapping
   horizon after formation. Acceptance: the boost family reproduces K1's hyperbola and T₊₊ > 0 on every H, and a
   `--mutate=ghostsign_ham` fails it; the first D|H edge at B = 0, 0.5, 1.0, 1.5 matches `outcome_map_edges.txt` to 1e-3 relative;
   T₊₊ at m = 0.999 agrees in sign with this map at 20 H points; the sign on the horizon at one point of each U band
   (B = 0.4, 0.6, 1.0, 1.5) is printed, and a W is posted as a result. Depends on a regular-centre boundary for `dn.py`.
2. **A finer probe of the U bands in this code.** `omap.THR` stops at 0.999 and a run ends at max m ≥ 0.9999 (status 1), so
   the thresholds 0.9995 and 0.9999 can be added in a new driver file, with `admix.py` unchanged. Acceptance: at dx_f and
   dx_f/2, T₊₊ at those thresholds is printed for the 55 U runs with the sign pattern, and the pattern at 0.9, 0.99 and
   0.999 reproduces this map's at the same runs. Cost: a dx_f/2 run takes about 4 times the 130–203 s of the pilot.
3. **K5's bound written as a multiple of ε × the largest term.** Acceptance: the 24 map files and K1's runs pass, and
   `ghostsign_ham` still fails (10 of 10 over the old bound).

### 9.13 Files

All in `notes/ghost_admixture/` of branch `wip/i46-outcome-map`; raw output in `negative-mass-raw/I46-rpi5/`.

| file | content | produced by |
|---|---|---|
| `outcome_map_report.txt` | the grid table, boundaries, per-B counts, F runs | `omap_map.py map` |
| `outcome_map_points.csv`, `outcome_map_boundaries.csv` | one row per run, one per boundary | `omap_map.py map --csv=outcome_map` |
| `outcome_map.svg`, `outcome_map_graph.out` | the figure and its numbers | `outcome_map_graph.py` |
| `outcome_map_signs.txt` | class counts, T₊₊ and T₋₋ signs, U runs, negative readings | `omap_report.py signs` |
| `outcome_map_edges.txt` | first edge, F1 edge shift, agreement by pair | `omap_report.py edges` |
| `outcome_map_first_edge.txt` | first non-D bracket per B and W_G/W_N at both dx | `omap_report.py devmd` |
| `outcome_map_cfl.txt` | the CFL reruns, one row per point | `omap_map.py cfl` |
| `outcome_map_cflspread.txt` | end time, peak and T₊₊ signs across CFL (post hoc) | `omap_report.py cflspread` |
| raw `controls/`, `map/`, `map/post/`, `map/cfl/`, `pilot/`, `dev/` | logs and jsonl | see the raw README |


## Coordinator's review

Under review: `wip/i46-outcome-map` at 7aca5f9, raw `I46-rpi5` at 3554ebb89. Every commit is the project's normal
identity, every title is within 72 characters, and the branch writes only what the task allowed: new files in
`notes/ghost_admixture/` and the two dated pointers. `admix.py` is unchanged. The design commit 163a0b2 (22:43)
precedes the pilot (raw 1fe96aab1, 22:48), the controls of record (cd1994fb2, 23:53) and the map (25fd09ee3, 07:06).

- **Rerun on the Mac.** `python3 check_omap.py k1 --dx=2e-3` exits 0 in 50 s. Every class, edge and verdict line equals
  the Pi's `controls/k1_dx2e-3.log`; the T₊₊ differences differ at roundoff (worst 6.8e-11 here, 8.4e-11 there, bound
  1e-8). `--mutate=ghostsign_ham` exits 1 with the same nine FAIL lines as `k1_dx2e-3_ghostsign_ham.log`.
- **K1's rewrite** came from a failure on plain data in dev runs before the design commit. The cause was found (the class
  band D, H, F, H within 3e-5 of the edge, and T₊₊'s sensitivity to roundoff of the boost image near it), both bounds
  stayed as written, and the failed versions are in raw 06272a82c. Acceptable.
- **K5 fired on real data** (the two B = 2.0 files) and is reported as failed, with the bound unchanged. The cause is
  known: hc is a difference of energies whose ratio W_G/w(R_h) reaches 3e4 there, and in units of ε times the largest
  term every file is at most 20 (`hccond`, post hoc, labeled so). This does not cast doubt on the classes at B = 2.0. The
  bound for later use is folded into the U-band follow-up.
- **Added after the runs**: the `hccond` reading (f19e5a8), the CFL spread table and the `shiftB` mutation of the CFL
  comparison (4fde59a). The CFL statement rests on the plain comparison (0 of 75 F points move), and `shiftB` shows the
  comparison can fail. Most F1 points stop at t = 0 because the initial data trip the time-step floor (§9.7), so F1 at
  the high-p end is a property of the data, not an outcome.
- **The result is narrower than the issue.** No W at the thresholds the gauge can read, and T₊₊ > 0 on every H run. The
  U bands (T₊₊ changing sign between m = 0.9 and 0.999) move with dx, so the sign on the trapped sphere is open in 55
  runs. A black-hole/throat boundary is neither seen nor excluded, and the transient throats need a code that continues
  past the first trapped sphere.
- Follow-ups: §9.12 item 1 (a double-null code with a regular centre, which #222 also needs) and item 2 (the U-band
  probe, with item 3's K5 bound folded in) are filed.
