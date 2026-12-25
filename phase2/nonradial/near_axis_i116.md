# #116: the zeros of D next to the imaginary axis (design, fixed before the runs of record)

Status of this file: the design only. The results go into RESULTS.md §5.1 ("Not covered", dated update) and into the
issue; every number quoted from a run comes from `negative-mass-raw/I116-rpi5` (README first) and its commit. Statuses
used: *numerical evidence* for a count, *certified* for nothing here, *conditional* where a hypothesis is named.

## What is counted

A count is zeros minus poles of D(s) for the phantom campaign star (ω = 0.7603, ε = −1) at l = 2 and 3, by winding2's
counter (`taylor_polar.count_winding`, the port of #188, run at `--guard=all` with a planted factor in the same
evaluations) with the crate's complex lane as the evaluator (`dserve`, f64) instead of scipy. The strips #5 could not
reach, as #116 states them:

| strip | Im s | Re s | l |
|---|---|---|---|
| A2 | 0.23 < Im ≤ 2.5 | 0 < Re < 0.01 | 2 |
| A3 | 0.23 < Im ≤ 2.5 | 0 < Re < 0.03 | 3 |
| B2, B3 | 2.5 < Im ≤ 6 | 0 < Re < 0.03 | 2, 3 |

Lower half plane: D(s̄) = conj D(s) holds bit for bit in the crate (relative difference 0.0 at the Mini and A2 points
tried, see the raw README), so a lower strip has its mirror's count and an upper box is not doubled, as in #274.

**Edges.** The crate integrates along real r with s on the principal sheet of k± = √(1 + (s ∓ iω)²), whose cut lies on
Re s = 0 above Im s = 1 − ω = 0.2397 and above 1.7603. It has no continuation across the cut (that is #123's, scipy
only). So every strip box has its left edge at Re s = x_lo > 0 and the cut is never crossed. The lowest edge is
x_lo = 10⁻⁴, the edge of #5's near-axis box n1 below Im s = 0.23. **The sliver 0 < Re s < 10⁻⁴ is not counted**:
R_s = r_m + 40 / min Re k grows as 1/Re s (3.8×10⁵ at 10⁻⁴ for the A strips) and so does the cost of D.

**Ladder.** One box is a rung: Re s ∈ [x_lo, x_hi], an upper box at its own R_s from its own lower edge, the planted
zero in the same evaluations. The edges are 0.01 (A2) or 0.03, 0.008, 0.004, 0.0016, 6.4×10⁻⁴, 2.56×10⁻⁴ and 10⁻⁴,
six rungs per strip, 24 boxes in all (`near_axis_i116.py --list`). A rung's count is its own; the counts add, because a
zero on a shared edge is excluded by the margin of each of the two boxes (min |D| and the step margins are printed
per box).

## Controls (all before any strip count, through the same code path: `dserve`, the strip phase, `count_winding`)

The four Mini BS I zeros and the plant are counted in boxes with isolating edges (Mini star: ε = +1, ω = 0.853087,
λ = μ = 0, l = 2; threshold 1 − ω = 0.1469; the boxes lie below Im s = 0.1438 and straddle Re s = 0 with no cut). The
crate's star needs `phiclo`, `phichi` and `flip` (a bracket option added to `star.rs` and `main.rs` in commit 128447c;
the default is unchanged).

**Step 1: the crate's own checks and controls on rpi5 (aarch64).** `python taylor_polar.py --complex` was rebuilt and rerun on
rpi5 with `--features=complex` (run_05 to run_17: R1, R2, P1C, W0, CX2, XRc, L1C, CXZ, X1, X1b, XR, TC; run_30 to run_59: the 21
controls, each exit 1). `python step1_compare_i116.py RAW/I116-rpi5` reads every CHECK line of both machines by (mutate, check):
49 verdicts, **0 differ** (XR is FAIL on both, as declared on the Mac; every control fails the checks it targets), and its own
mutation `--mutate=flip` (one stored PASS read as FAIL) exits 1. Walls are 2 to 13 times the Mac's (CX2 8:18 against 230 s,
XRc 17:52 against 494 s, L1C 11:59 against 334 s, `reverse` 13:56 against 69 s). Step 1 used the base commit's crate (binary `target/complex`, sha256 71d27438…); the strip runs use `target/i116`, built from
128447c (c39265df41bce1ff…), whose only difference is the star options `phiclo`, `phichi` and `flip`, off by default.
**Not rerun: run_11**, #186's default-mode
checks (19 verdicts, T1 to V4), the scipy references of run_01 to run_04 (the stored files were used: the Pi's X1 and X1b read the
Mac's `I188-mac/ref`) and `tc_big_rs.py`.

(a) **Mini zeros and a planted zero.** Re s ∈ [−2×10⁻⁴, 0.1]; each box has a plant at Re s = 10⁻³. The boxes and counts
expected, from scipy polishes of the zeros (`polish_zero.py --mini`):

| box | Im s | expected count |
|---|---|---|
| mini_a, mini_b, mini_c, mini_d | 0.09–0.125, 0.09–0.14, 0.1225–0.14, 0.1225–0.1285 | 1, 3, 2, 0 (#5's three boxes and the gap) |
| mini_z2, z3, z4 | 0.1285–0.1345, 0.1345–0.139, 0.139–0.1412 | 1 each (zeros 2, 3, 4) |
| mini_all4 | 0.09–0.1412 | 4 (§5.1's four zeros) |
| mini_z5, z6, all6 | 0.1412–0.1428, 0.1428–0.1438, 0.09–0.1438 | 1, 1, 6 |

The series does not stop at four: the zeros at Im s = 0.142188 (Re s −4.787×10⁻⁶) and 0.143347 (−3.151×10⁻⁶) are the
fifth and sixth, found by the first development run of this driver as a count of +2 in a box meant for one zero, and
confirmed by scipy's own D (secant polish, `polish_zero.py --mini 0.0,0.1195 -4.8e-6,0.142188 -3.2e-6,0.143347`, run_140 in the raw folder: −4.787439×10⁻⁶ + 0.14218794i
and −3.150679×10⁻⁶ + 0.14334651i, spreads under 4×10⁻¹⁶, the control reproducing the published mode). §5.1 is extended, not contradicted (its four zeros are all at Im ≤ 0.14).
Counter controls on the stored evaluations: `reverse`, `wrongdouble` and `misplant` must each fail the count or the plant
check. `onesided` (the planted factor of a symmetric box without its mirror) does not apply: every box here is an upper
box, whose planted factor is already a single (s − s0); the driver reports it as not applicable and does not count it
as a control. It was in the first list of controls and is dropped here. A full count with `conj_s` (evaluate D(s̄)) must fail the count on every Mini box (the count's sign
flips); `strip_off` is run as a full count too and reported, but it cannot be required to fail the count: the strip is
single valued on a closed contour, so removing it changes the phase steps, not the winding. That differs from the wording of #116's
acceptance criterion (1); it fails the phase and stored-value checks instead, and the first one it trips is reported.

(b) **#274's comparison** (`--cmp=c274_5000,c274_10000`): the crate against scipy at rtol 1e-8 at five points of a strip at
R_s 5000 and at 10⁴, at l = 2 and 3. Each point gives the modulus ratio and the phase difference; the strip's margin is
compared with 10 times the largest phase difference. A strip below that is reported as not counted.

(c) **#188's comparison** (`--c188=scipy`, then `--c188=compare`): one short strip, Re s ∈ [0.03, 0.034], Im s ∈
[1.1, 1.3] at l = 2 (R_s 1190), counted by `winding2.py` itself at RTOL 1e-12 and by the crate in f64 and in double-double
(`--lane=dd`). The three counts and the planted differences must be equal (COUNTS_EQUAL), and in each lane the crate's
smallest margin must be at least 10 times the largest phase difference to scipy over the common points, with #274's floor
of 3.1×10⁻⁶ rad (PHASE). Control `cmp_conj` (the crate's values conjugated before the comparison) must fail PHASE; it
cannot change a count.

(d) **E per rung.** The phase error E that a rung's margin is held against is the largest of 3.1×10⁻⁶ rad (#274's floor),
the crate's f64 against dd at 4 to 6 points of the rung (`--evalcmp=dd`), and the change of D when the Zerilli start
radius is 3 times larger (`--evalcmp=zf`; the start contamination decays like exp(−2 Re s (r_far − r_m)), so it is not
damped near the axis), and the crate against scipy where (b) measured it.

(e) **Mirror** (`--mirror`): D(s̄) = conj D(s) to 10⁻¹² at nine points of three boxes; `--mirror --mutate=noconj` must fail.

The evaluation controls `jsign`, `star_eps`, `rs_shift`, `strip_off`, `conj_s` change eight stored points per box and
must fail the stored-value check; `kmin_shift` (R_s 1 percent off) must fail INPUT, which compares R_s with the value
frozen in `near_axis_i116.py` as `rs_design` at this commit.

## Pass rules (fixed here; none is loosened to make a run pass)

| check | rule |
|---|---|
| COUNT | winding within 0.05 of an integer; planted difference within 0.05 of 1; every phase step under 0.45 rad; with `expect`, equal to it |
| SETUP | every evaluation started the scalar plane at R_s (the crate's `r_s` field) |
| INPUT | R_s equals the frozen design value to 0.051 |
| MARGIN | the smallest margin without and with the plant (thresholds 0.4, 0.4 and 0.1 rad) is at least 10 E of the rung; a box below that is reported as not counted, not as 0 |
| E | f64 against dd within the rung's measured E; the Mini boxes and the c188 box are also counted in dd |

A control that fires on real data (a plant not returned, a Mini box off its expected count, a margin under 10 E) stops
the work until the cause is known. A box whose count is not an integer within 0.05, or whose planted difference is not 1,
is reported with its raw values.

**Poles.** D has a pole at each zero of the decaying Zerilli solution Z(r_m; s) (§5.3, #121). The crate does not count
them. The counts here are zeros minus poles unless `zerilli_zeros.py --axis` is run on the same boxes, which is a separate
step (its own box list and result) and is stated in the update to §5.1.

## Cost (pilots of this design, f64 lane, one `dserve` per box, nice 10, Raspberry Pi 5, load 2 to 3.5)

| box | R_s | D evaluated | wall | per D | per D per 10³ of R_s | result |
|---|---|---|---|---|---|---|
| A2_r1 | 4783.1 | 272 | 442 s | 1.63 s | 0.341 s | winding 0, plant +1.0000, margin 1.52×10⁻³ rad (9.83×10⁻⁴ with the plant) |
| A2_r2 | 9542.1 | 296 | 868 s | 2.93 s | 0.307 s | winding 0, plant +1.0000, margin 5.14×10⁻⁴ rad (same with the plant) |
| B3_r6 | 395623.7 | 10 | 1272 s | 127 s | 0.322 s | stopped at its 1200 s limit, as the stop condition says (no count) |

(`results_pilot/`, `jsonl_pilot/` in the raw folder; run before the design above was frozen, with `rs_design` unset. The
counts of these two rungs are development results, not records; they are counted again as records.) Time per D is
0.32 s per 10³ of R_s, linear in R_s; a box asks for about 300 D (272 and 296 at Im s in [0.23, 2.5]). For one A box
(l, 300 D) the six rungs cost 0.13, 0.26, 0.64, 1.6, 4.0 and 10.2 CPU hours, 16.8 h in all, of which rung 6 is 61 percent.
A B box (Im s from 2.5 to 6, a longer edge) is expected at 1.5 times as many D and a higher cost per D; B2_r1 and B3_r1
give both before the B rungs are queued. The four strips take about 70 to 100 CPU hours, so with three processes
(choptuik-large-d not running) about 1 to 1.5 days.

Order of the records: the controls; then rungs 1 to 4 of the four strips; then rung 5; then rung 6 of A2 and A3, then B2 and B3.
A rung that cannot be counted in 48 h (the box limit), or whose margin is under 10 E, is reported as not counted, with
the strip's remaining edge named, and the strip's count then covers Re s from the lowest rung counted.

## Addendum 2026-12-21: a lost turn at A3_r4, and the dense recount (rules fixed here, before any dense run of record)

A3_r4 (Re s 6.4×10⁻⁴ to 1.6×10⁻³, Im s 0.23 to 2.5, l = 3) counted −1.0000 with plant +1.0000, margin 6.0×10⁻³ and
`maxstep` 0.39: every rule above passed. The unwrapped phase total of its vertical edges (turns, from the points the count
used, `near_axis_dense_i116.py --edges`) shows the cause is not a zero:

| x = Re s | A2 left edge | A3 left edge | A3 right edge |
|---|---|---|---|
| 0.008 | −0.9363 | −1.4543 | −1.3520 |
| 0.004 | −1.0008 | −1.5417 | −1.4668 |
| 0.0016 | −1.0635 | −1.6218 | −1.5601 |
| 6.4×10⁻⁴ | −1.1038 | **−0.6695** | −1.6419 |

The totals drift by 0.04 to 0.1 turns per rung. A3_r4's left edge is one turn off the trend and its right edge is on it.
D's residual phase turns by about −2π within a few times x of each branch point on the cut (Im s = 1 − ω = 0.2397 and
1 + ω = 1.7603); the width on Re s = x is about 7.5 x (measured at x = 1.6×10⁻³: Im s 1.7481 to 1.7623). At x = 6.4×10⁻⁴ it
is 0.005, and the count's steps there were 0.028 wide: one step spans the turn with two halves that agree, so neither the
0.4 rad bisection nor the midpoint guard sees it. A synthetic function (s − s₁)² with s₁ = 2×10⁻⁴ left of the box at the
branch point's height reproduces this through `count_winding` (`near_axis_dense_i116.py --alias`: 40 segments count +1
for a box with no zero, 10 segments miss a real double zero). A count by `count_winding` alone is therefore not a
certificate against a feature narrower than its steps; the frozen margin does not measure that.

**EDGE** (stored points, no crate call; `--edges`, mutation `--mutate=lose2pi` adds one turn to one edge and must fire in
every strip). Per strip, with Φ the edge total of a box: (E1) a shared edge of two rungs agrees to 0.1 turns (observed
0.001 to 0.02); (E2) the totals at neighbouring x differ by under 0.25 turns (observed 0.1 at most). A lost turn is 1.0.
The two thresholds sit between the observed drift and a lost turn and were set after A3_r4 showed the symptom; they
have not been tried on rungs 5 and 6 or on any rung of the dense recount. The plain-count totals are kept in
`results/edges_plain.json` (`--snapshot`, never overwritten) before any dense point is added to a box's jsonl file.

**Dense recount** (`--dense=BOX`, A boxes; B boxes hold no branch point and get EDGE only). The box is cut in Im s at the
ends of a window [y_b − 8 x₁, y_b + 4 x₁] around each branch point y_b inside it (x₁ the box's upper Re s). Each slab is
a closed contour counted by the same `count_winding` (`guard="all"`, a plant (s − s₀) at its middle, expected +1); window
slabs with 24 segments per edge and again with 37 (the nodes differ), the others with 10. D is evaluated at the box's R_s
and appended to its jsonl file. The total is the sum of the slabs' windings. Checks, each must hold:

| check | rule |
|---|---|
| DCOUNT | every slab's winding within 0.05 of an integer, planted difference within 0.05 of 1, every step under 0.45 rad |
| DAGREE | the totals of the two grids agree to 0.05 |
| DMARGIN | the smallest margin of any slab, without and with the plant, is at least 10 E of the box |
| DSETUP | every evaluation started at the box's R_s |
| EDGE | E1 and E2 hold with this run's totals in place of the box's plain totals |

A box whose dense total differs from its plain count is reported with both and the edge totals; the dense total is the
count of record only when the five checks hold. Controls: `--alias` (synthetic; plain count fooled at 40 segments, dense
recount 0 on both grids, +2 with a double zero in the window; `--alias --mutate=nowindow` must fail); on A3_r4,
`--mutate=nowindow` (the plain nodes: EDGE must fire), `reverse`, `wrongdouble`, `misplant` (DCOUNT must fire).
Rung 6 may be recounted on one grid if 48 h would otherwise pass; that is reported. What this does not exclude: a feature
narrower than the nodes anywhere else on an edge, and a pair of lost turns that cancel (EDGE sees neither unless the
totals drift).

### Addendum 2026-12-21 (later): what the dense recount costs, and which boxes get one grid (rules fixed before any dense run on rungs 5 and 6)

The dense pilot on A2_r1 (`run_199`) asked 759 points on grid 24 and 957 on grid 37 and evaluated 733 and 628 new D (the
first design estimate was 200). Per slab, the window slabs ask 216 (grid 24) and 316 or 328 (grid 37), the two others 172
and 150, which is the plain count again; the bisection to 0.4 rad on the vertical edges costs about 61 points an edge
whatever the grid. One grid therefore costs about 760 D and the second about 630 more.

| rung | s per D (A) | one grid | two grids |
|---|---|---|---|
| 1 to 3 | 1.5 to 7.6 | 0.3 to 1.6 h | 0.6 to 3 h |
| 4 | 19 | 4 h | 7 h |
| 5 | 48 | 10 h | 18 h |
| 6 | 125 | 26 h | 47 h |

Rules:
- Rungs 1 to 3 and A3_r4: both grids (A3_r4 is the box that lost a turn). A2_r4, A2_r5 and A3_r5: one grid (24).
- Rung 6 (A2_r6, A3_r6): the dense recount on one grid **replaces** the plain count (it counts the same box, in slabs, with the
  same `count_winding`, and carries DCOUNT, DMARGIN, DSETUP and EDGE). Its E runs (`--evalcmp=dd` and `zf`, 3 points) follow on the
  points it stored. These two boxes have no plain count and no plain-against-dense comparison; `--collect` lists them "not run"
  and `--dcollect` holds them. Rung 6 B boxes hold no branch point and keep the plain count.
- With one grid DAGREE is not evaluated (reported `n/a`, not `ok`), so a one-grid verdict rests on DCOUNT, DMARGIN, DSETUP, EDGE.
- Control mutations (`nowindow`, `reverse`, `wrongdouble`, `misplant`) run once, on A3_r4, through the same code path.

## Addendum 2026-12-23: a grid under margin (A3_r5), and what counts then (rule fixed before the second grid ran)

A3_r5's dense recount on grid 24 (job 309, `results/dense/A3_r5.json`) returned total 0 (five slabs, every winding 0, every planted
difference +1.0000, EDGE ok at −1.7019 and −1.6904 turns), but its smallest margin is 1.28×10⁻⁶ rad: in the window slab Im s 0.23458 to
0.24226 one step is 0.39999872 rad, 1.3×10⁻⁶ under the bisection threshold 0.4. The box's 10 E is 3.1×10⁻⁵, so DMARGIN fails and by
the margin rule above the rung is not counted on that grid. Nothing is changed in the threshold.

Rule for a grid under margin (added before any further grid ran):
- A grid whose smallest margin is under 10 E is **reported and does not count**. The box counts when at least one grid meets 10 E and
  passes DCOUNT. The totals of **all** completed grids must be integers and agree (DAGREE), the under-margin grid included, so a grid
  that is under margin still has to give the same count.
- The next grid is 37, then 31, so the window nodes move. A box with no grid at or above 10 E after grids 24, 37 and 31 is reported not
  counted, with the strip's remaining edge named. No other grid number is tried.
- `near_axis_dense_i116.py` keeps the stored grids of a box and adds the ones named by `--grids`, so `--grids=37` after `--grids=24`
  gives a two-grid record (the first grid's wall time and evaluations stay as stored). Control: `--rules` runs six synthetic grid sets
  through the same function (both grids meet the margin; one under margin and one meets it; both under; one under and the other
  disagrees; one grid under; one grid with total 0.3) and exits 1 on a mismatch; `--rules --mutate=ignorethin` counts every grid
  whatever its margin and must exit 1.
- The rule changes nothing for the boxes already counted: A2_r1 to r3, A3_r1 to r4 have both grids at or above 10 E, A2_r5 has one.
  It applies to A2_r4, A2_r6 and A3_r6 as well when a grid of theirs is under margin.
- Cost: a second grid at rung 5 is about 1000 D at 49 s, 13.6 h; at rung 6 it would be about 26 h.

## Addendum 2026-12-24: collectors, wall times, and what the conj_s count control covered

- `near_axis_i116.py --collect` no longer lists the never-run `pilot_a2` (the final design has no pilot box beyond the `results_pilot`
  runs), and a box that has only a dense recount prints "no plain count, dense recount only (`near_axis_dense_i116.py --dcollect`
  decides)". It exits 0 with "RESULT: 36 of 36 boxes OK" on the stored output and 1 on a raw folder with no records (checked).
  The mutation table also names which checks fired.
- The dense table's wall column was the longest single grid, which under-counted A3_r5 (13.13 h shown, 23.56 h run, two grids in
  two jobs). It is now the sum over all jobs of the box. `--summary` adds a per-strip wall table (job wall, not elapsed time):
  plain 43.2 h, dense 142.2 h, 185.4 h together.
- The second addendum's "`--collect` lists A2_r6 and A3_r6 as not run" no longer holds: both ran (A2_r6 dense, one grid, 41.65 h;
  A3_r6 dense, one grid, 42.10 h).
- Scope of the conj_s control. The design note says a full count with `conj_s` must fail the count on every Mini box. It was run
  as a full count on mini_a and mini_z4 only, and it fired COUNT on both (mini_a counted -1 for a box that holds +1, mini_z4 had a
  planted difference of +3). On mini_z5 and A2_r1 it was run as the stored-value check only, and that check (MARGIN) fired on all
  four boxes. So COUNT fired on 2 of the 4 boxes the mutation was run on; the other two have no full count under `conj_s`.
- The dense controls (`reverse`, `wrongdouble`, `misplant`, `nowindow`) ran on A3_r4 only, the box whose plain count lost a turn:
  the first three fire DCOUNT and EDGE, `nowindow` fires EDGE with a total of -1 on both grids.

## Coordinator's review (#116)

Read: the design and its four addenda (each dated before the runs it governs), the results in `RESULTS.md` §5.1, the
closing post's list of failures and the diff. The files are those the task names; the crate gains the star options
`phiclo`, `phichi` and `flip`, off by default.

The branch was based on main before the 2026-12-22 rewrite of commit titles. Its 14 commits were rebased onto the new main
unchanged (the same diff as `wip/i116-near-axis` at 56b2076), and main, by then holding #355's crate, was merged in. The
crate's conflict was resolved by keeping both: #355's `late` classes, anchored ladder and `f_tol`, and #116's three
options, with `flip` applied wherever a class is read, the anchored ladder included. With the options off each changed line
computes what main computes.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw `I116-rpi5/mac_review`
(`run_review.sh` there), on the stored evaluations:
- the regeneration quoted in `RESULTS.md` §5.1, run as written from this directory: all six commands exit 0, and the output
  is byte-identical to `near_axis_i116_output.txt` (`--collect` ends "RESULT: 36 of 36 boxes OK");
- `near_axis_dense_i116.py --rules --mutate=ignorethin` and `--alias --mutate=nowindow`: both exit 1 and print that the
  control fired;
- the merged crate: `campaign` and `mini` (with `phiclo`, `phichi` and `flip` on) give the stored pc and zc of `stars.json`
  to all printed digits (`merge_stars.txt`), and #355's a1.30 thin-wall star is unchanged (`merge_355/`).
No box was recounted.

Remarks.
- The count is 0 in every rung of the four strips from Re s = 10⁻⁴, conditional on the Zerilli column being D's only pole
  source (§5.5). The sliver 0 < Re s < 10⁻⁴ and Im s > 6 are not counted.
- The plain counter's blind spot next to the branch points of k± was found on the way (A3_r4 lost a turn); every A rung
  was recounted with a dense window, under rules fixed before the dense runs. The EDGE check came after A3_r4 showed the
  problem, as the addendum says.
- Two more damped Mini BS I zeros were found (−4.787439×10⁻⁶ + 0.14218794 i, −3.150679×10⁻⁶ + 0.14334651 i), so §5.1's
  list of four is at least six.
- XR fails as declared (the premise of R_s independence is false), so each count holds for its box's fixed R_s.

Status: *numerical evidence*, conditional as stated.
