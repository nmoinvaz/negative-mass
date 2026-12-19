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

(to be written)
