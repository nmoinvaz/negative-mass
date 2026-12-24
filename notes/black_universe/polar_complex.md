# Growing polar modes of the black universes in the complex W plane (#242)

December 2026, #242, depends on #218 (`polar.md`). Code `polar_complex.py` (imports `polar.py` and `stability.py`
unchanged), output `polar_complex_output.txt`, raw `I242-negative-mass-sprite1` in negative-mass-raw. Status words as in
AGENTS.md. Every count below is *numerical evidence* unless marked otherwise; nothing here is *certified*.

## 1. Design (written 2026-12-23, before any run of record)

Exploratory runs before this section, not of record, used to size the work and to find the points of 1.1 on normalization (logs in
raw `dev/`): one determinant evaluation takes 0.01 to 0.5 s at R1 (up to 2.4 s at R2 at Re W = 0.01, Im W = 8); #218's
stored determinants at five W were reproduced bit for bit through `polar.py` (raw `repro_probes.log`); `polar.py
planted` passed (raw `repro_planted.log`).

### 1.1 The function and the contour

D(W) = det[QL | QR] at the matching point of `polar.py` (l = 2: two ingoing frame columns and two decaying columns; l =
1: one of each and the pure-gauge column g), for complex W, e^(Wt). W enters through W² and through the horizon exponent
μ = W/A′(ρ_h); the decaying columns are analytic for Re W > 0. Contour: **the upper half of the rectangle Re W in [0.01,
8], |Im W| ≤ 8**, counterclockwise from (8, 0) up, left along Im W = 8, down to (0.01, 0). D is real on the real axis
and D(conj W) = conj D(W) (checked, D-S), so the full rectangle's winding is N = Δarg D / π along this half, and N =
(real zeros) + 2 (zeros in the upper half). The real axis [0.01, 8] is #218's range. **Why 8 for the height:** it equals
the real range, so the contour is a square in W of half-diagonal 11.3 per b; the largest angular term of the problems is
L/R² = 6 (l = 2) and the radial scale is b = 1. It is a choice, not a bound: the polar systems are not self-adjoint, so
no bound on |Im W| of a growing mode is available. Not covered and so not excluded: 0 < Re W < 0.01 (the edge is 0.01
from the continuum Re W = 0, where the decaying solutions decay over 100 b), Re W > 8, |Im W| > 8. A spot check at |Im
W| ≤ 16 is run for three members at R1 (1.5).

**Normalization (what keeps D analytic times a positive real, so that the winding counts zeros).**
- Frames are orthonormalized by QR with a positive real diagonal of R between chunks: the wedge of the columns changes
  by a positive real factor only.
- The decaying columns are integrated in the scaling exp(+W x*) (x* the tortoise coordinate, shift +W/A in the ODE; at c
  = 0 the left end uses −W/A), so that no fast phase accumulates; the ingoing columns are divided by the entire factor
  exp(n W T), n = 2 (l = 2) or 1 (l = 1), T = ∫ dρ/A from ρ_h + z0 to the matching point. Entire and nowhere zero: no
  zero count changes.
- The far boundary is ρ_far = max(rmax0, rmaxW / Re W): R1 (150, 16), R2 (300, 24) (e^(−2·16) ≈ 1e-14 contamination),
  continuous in W.
- **Start frame at ρ_far** = P_dec(W) E, P_dec the Riesz projector (from the eigen-decomposition of the scaled matrix at
  ρ_far) onto the decaying space (the eigenvalues of smallest real part; l = 1 one, l = 2 two), E a fixed real matrix (a
  basis of the decaying space at W = 1, ρ = 150). Its wedge is analytic in W and the minimum of |wedge(P_dec E)| over
  the region is checked (D-START: ≥ 0.1 on a grid of 40 x 41 points, all problems). A random start frame, as `polar.py`
  uses, has a wedge component along the decaying wedge that vanishes at isolated W; D then changes sign there although
  |D| is smooth (found at the Ellis wormhole, l = 2, W between 0.3 and 1.0, with the location depending on the seed).
  Control `rand_start`.
- **The divisor.** (i) l = 2 horizon, exponent −1 + μ: the Frobenius vector normalized by its Π component (the
  eigenvector is (A′ μ, 1, 0, 0), Π ≡ 1; sympy in `dev/dev3.py`, raw) has a **simple pole at μ = 1/2, i.e. W = κ =
  A′(ρ_h)/2**, where the outgoing exponent 1 − μ equals −1 + μ + 1 (the recursion is inconsistent there: 0.73 at W = κ,
  6e-10 at 1 − 1e-6 of κ). κ is real and lies in the contour for all 19 members with a horizon (0.117 to 0.668). D is
  multiplied by (μ − 1/2): entire, and (D × (μ − 1/2)) has no sign change across κ. No other pole for Re W > 0 (the
  exponents of the ingoing vectors are the highest, or differ from an outgoing exponent by an integer only at μ = 1/2
  and μ = 0). The ingoing exponent of l = 1 (μ) is above both outgoing ones (−μ, −1/2) for Re μ > 0: no pole. (ii) The
  normalizing component: `polar.py` normalizes the −1 + μ vector by its K component, which is **identically zero** at
  leading order (the eigenvector above), so it divides by round-off (its sign was stable at the 40 W values of the
  stored runs; D-SIGN below checks the sign of D × (μ − 1/2) here against `polar.py`'s D at the real nodes). The Π
  component of l = 2 and the H̃2 component of l = 1 (eigenvector (0, −2√2, (2μ+1)(ρ_h² + 1))) never vanish. Reported as
  a discrepancy, not corrected in `polar.py`.

### 1.2 Counting

Phase increments between nodes are arg(D_(k+1)/D_k). Level 1: initial nodes (right edge 16 intervals; top edge 30
log-spaced in Re W; left edge 40 with Im W = 8 (i/40)^3), every interval with |increment| > 0.7 rad bisected (depth ≤
12). Level 2: every interval of level 1 halved once, then the same rule. Evaluations are cached. **Pass rules, each can
fail:** (a) the raw N is within 0.05 of an integer at both levels; (b) the integers are equal; (c) no increment above
0.7 rad at level 2; (d) R1 and R2 integers equal (R2 run on the R1 level-1 nodes, then refined by the same rule); (e)
the count equals the real-root count where one is given (D-REAL: sign changes of D on 60 log-spaced real W in [0.01, 8],
the same grid as #218's R1). min |D| on the contour with its W is reported.

### 1.3 Coverage

R1 at all 20 members (c = −10 ... −0.01, from `stability.MEMBERS`) and l = 1, 2: 40 problems. **R2 at the declared
subset c = −10, −3, −1.5, −1, −0.5, −0.3, −0.1, −0.01** (seven plus c = −1) at both l. The Ellis wormhole (c = 0) is run
at R1 and R2 as a further row (the polar problem has no growing mode there, by positivity, `polar.md` Sec. 1). **c = −1
(ρ_h = 0) is reported in its own row and is not folded into the tally**: #249 argues the horizon condition removes a
regular branch there; the count at c = −1 is conditional on the horizon condition of `polar.py`.

### 1.4 Planted cases and controls (criteria fixed here)

| id | what | known answer | pass |
|---|---|---|---|
| P-AP | F(W) = (W−0.3)(W−0.7)(W−1±0.4i)(W−3)(W−0.031)(W−9)(W−0.005)(W−4−9i)(W−4+9i) e^W / (W−0.5) on the contour | zeros inside: 0.3, 0.7, 1±0.4i, 3, 0.031 = 6, one pole: N = 5 | integer margin, levels agree, step, count 5 |
| P-QNM2 | Ellis l = 2 on a rotated contour (ρ = s e^(iθ), θ = 0.5), the rectangle ±0.2 around W = −iω, ω = 1.737692 − 0.305138i (#218 P2) | the two polar fields are degenerate: **N = 2** | levels agree, N = 2, and the same rectangle shifted by +0.6 in Re W gives 0 |
| P-QNM1 | Ellis l = 1, θ = 0.9, ±0.2 around ω = 0.681367187 − 0.617753448i (#218 P3) | **N = 1** | same |
| P-QNM34 | Ellis l = 3, 4 (ω = 2.952415 − 0.409984i, 4.076253 − 0.449105i), θ = 0.5 | **N = 2** each | same |
| P-RHP | Ellis l = 2 at L = −1, contour of 1.1 (right half-plane, the code of the members): bound states of the master equation 0.421976, 1.473675, each double (P4) | **N = 4**, no zero off the real axis | levels agree, N = 4 |
| D-S | D(conj W) = conj D(W) at 5 points, c = −0.3, l = 2 and l = 1, c = 0 | 1e-9 relative | |
| D-SIGN | sign of D × (μ − 1/2) against `polar.py`'s D on 20 real W per problem, c = −0.3, −1.5, −10, l = 1, 2, c = 0 | one fixed sign per problem | |
| D-START | min over the region of \|wedge(P_dec E)\| | ≥ 0.1 | |
| R0 | `polar.py` unchanged at five real W against #218's stored probes, c = −0.3, l = 1, 2, R2 | equal to 1e-12 | done (raw) |

Predictions of the controls, written before they are run (each run once; the exit status must be 1 and the named check
must fail):

| mutation | run | predicted target |
|---|---|---|
| `ap_conj` (orientation reversed) | P-AP | count −5: P-AP count |
| `ap_open` (left edge dropped) | P-AP | integer margin |
| `ap_coarse` (3 nodes per edge, no refinement) | P-AP | count or step |
| `qnm_L` (L + 1) | P-QNM2 | N = 0 in the rectangle: P-QNM2 count |
| `no_divisor` (no factor μ − 1/2) | member c = −0.3, l = 2, R1 | N = −1 (the pole counted): count ≠ real-root count 0 |
| `rand_start` | Ellis l = 2, R1 | a sign change of D on the real axis (D-REAL ≠ 0) |
| `no_fastphase` | c = −10, l = 2, R1 | increment above 0.7 rad at the depth limit: step |
| `L_sign` (L → −L, #218's control) | c = −0.3, l = 2, R1 | N ≥ 23: **N = 23 + 2 (complex pairs); the count under this control is also computed on the real axis by `polar.py` (23, R1); each complex pair is located and refined by Newton on D (|D| < 1e-8 of the contour median), N and the list must agree**; unmutated: N = 0 |
| `scale_sign` (right scaling −W) | c = −0.3, l = 2, R1 | D-REAL, margin or step fails |

The control `L_sign` is the issue's control. Accept: N(L_sign) ≥ 23 and N = 23 + 2 p with p located-and-refined
upper-half zeros; if not all are located, N is reported as is and the difference stated. A mutation that misses its
target is reported as such and not adjusted.

### 1.5 Output, limits

JSON per problem in the raw folder; lines `PASS` / `FAIL` with the declared bound; every command exits 1 when a
criterion fails. The spot check of 1.1 (|Im W| ≤ 16, R1, c = −10, −0.3, −0.01, l = 2 and 1) is an extra and not part of
the acceptance. Limits: 4 processes, nice 10, `OMP_NUM_THREADS=1`, 3 hours of work.

### 1.6 Amendments made after the design and after the first planted run (before any member run of record)

- **A1, P-RHP.** The declared count N = 4 used the two double roots of #218's P4, whose search starts at W = 0.2. The
  first planted run gave raw winding 8.0000 at both levels (107 and 211 nodes): **P-RHP as declared FAILS** and stays
  failed in the record. The finite-difference code of `polar.py` (`fd_bound_states`, here with L = −1, two grids and
  Richardson, X = 400 and X = 2000; raw `logs/fd_bound_L-1.txt`, run after the count of 8) gives four bound states with
  W ≥ 0.01: 1.473675, 0.421976, 0.058011 and 0.010959 (0.010971 at X = 2000; a fifth, 0.001515, lies outside the
  contour), each a double root: 8. The declared design had the wrong planted truth, not the count; a second line P-RHP2
  (known 8) is added. Both lines are in `polar_complex_output.txt`. The fourth state is 0.001 to 0.0010 inside the left
  edge, so this case also tests the edge region.
- **A2.** The R2 count of a member runs on the level-1 nodes of its R1 count, then the same rule (as #236): `count
  --res=both`.
- **A3.** Wall times: 0.01 to 2.4 s per determinant, 40 to 300 s per R1 count: the height 8 of 1.1 is kept.

- **A4, the ingoing start phase (first runs, kept in raw `first_run/`).** The first member runs divided the ingoing
  columns by exp(n W T) only, and left the start factor z0^(nμ) of the Frobenius vectors in D, a phase of n Im W
  ln(z0)/A′ (13.8 rad per unit Im W at c = −10). Four problems failed (c = −10, l = 1 and 2; c = −0.01, l = 1 and 2): R1
  level 1 / level 2 and R2 level 1 / level 2 were: c = −10, l = 2: 44 / −8 and −10 / 0 (1269 nodes, 1088 s); l = 1: 24 /
  0 and −4 / 0; c = −0.01, l = 2: 42 / −8 and 50 / −4 (1123 nodes, 803 s); l = 1: 12 / 0 and 14 / 0. All four fail rule
  (b), the other 38 passed. The rule of 1.2 admits an increment of 2π k + δ with |δ| ≤ 0.7 at level 1 as an increment of
  δ (aliasing); level 2 caught it at two of the four (both l = 1) and not at the two l = 2 problems (−8 at R1, −4 at R2
  for c = −0.01). The factor is now exp(n W (T + ln(z0)/A′)) (entire, nowhere zero): R1 of those four then gives N = 0
  at both levels with 89 to 110 nodes in 16 to 22 s (raw `dev/a4_dev/`). **All 42 problems of record below were re-run
  with the amended factor**; the first runs are not the record. `fp_old` restores the first factor.
- **A5, planted l = 1 contour.** The first planted run used θ = 0.9 for l = 1 with the rectangle ±0.2; at its corners
  Re(W e^(iθ)) ≤ 0, the far radius 22/Re(W e^(iθ)) diverges and the run did not finish in 47 minutes (killed). The
  record uses θ = 1.1 (< π/2, so no singular point ρ = ±i lies in the sector).
- **A6, the control `L_sign`.** The first control run flipped L inside the determinant, after the horizon series and the
  start frame had been built with L = +6, so its system was inconsistent (N = 12 and 0 real sign changes by accident of
  the count; discarded, raw `control_first/`). `L_sign` is now applied when the problem is built.
- **A7, rule (e).** As first run, (e) compared N with this code's own real sign changes, so `rand_start` at the Ellis
  wormhole (N = 1 and 1 sign change) did not exit 1. (e) now compares N with #218's stored count of real roots at the
  member (0), as the issue states; `controls` has a per-control timeout of 600 s. The member counts are unchanged by
  this (all N = 0 and 0 sign changes).

## 2. Results

Status: *numerical evidence*. The contour is the upper half of Re W in [0.01, 8], |Im W| ≤ 8 (1.1); a zero outside it is
not excluded. Output of record: `polar_complex_output.txt`; raw JSON and logs in `I242-negative-mass-sprite1`. All
counts are of zeros of the analytic determinant with multiplicity, real axis included, in the full rectangle (N = real
zeros + 2 upper-half zeros).

### 2.1 Answer

**No zero of the polar l = 1 or l = 2 determinant of any of the 20 black universes lies in Re W in [0.01, 8], |Im W| ≤
8**: N = 0 at both contour resolutions at R1 for all 40 problems, and at R2 for the declared subset (c = −10, −3, −1.5,
−1, −0.5, −0.3, −0.1, −0.01, both l). The count equals the number of real roots of #218 (0). The same holds for the
Ellis wormhole (c = 0, the extra row) and, at R1, for |Im W| ≤ 16 at c = −10, −0.3, −0.01 (both l). c = −1 is in its own
row of the table and is *conditional* on the horizon condition of `polar.py` at ρ_h = 0 (#249).

### 2.2 Planted cases and checks (`polar_complex_output.txt`, from `planted`, `checks`, `repro`)

| id | result |
|---|---|
| R0 | `polar.py` unchanged at W = 0.01, 0.1, 1, 3, 8: #218's stored l = 1, 2 determinants at c = −0.3 (R2) reproduced exactly (relative difference 0) |
| P-AP | 5 against 5 (raw winding 5.0000 at 104 and 205 nodes, largest increment 0.343 rad) |
| P-QNM | Ellis l = 2, 3, 4: N = 2 at both levels and 0 for the rectangle shifted by +0.6 in Re W; l = 1: N = 1 and 0 (A5). The multiplicity 2 at l ≥ 2 is the two degenerate polar fields |
| P-RHP | **as declared (N = 4): FAIL**, N = 8 (A1); P-RHP2 (N = 8, from the independent finite-difference code): passes at both levels |
| D-S | D(conj W) = conj D(W) to 4e-14 relative |
| D-SIGN | sign of D × (μ − 1/2) against `polar.py`'s D: one fixed sign at all 8 problems tested (c = −0.3, −1.5, −10, 0; l = 1, 2) |
| D-START | min over the region of \|wedge(P_dec E)\|: 0.527 (l = 2) and 0.555 (l = 1), declared ≥ 0.1; run for c = −0.3, −1.5, −10 and 0, both l (8 problems), not for all 42 as 1.1 says |
| D-DIV | rectangle ±0.05 around W = κ at c = −0.3: N = 0 for l = 2 and 1; with `no_divisor` the l = 2 rectangle gives N = −1 |

### 2.3 The counts

N is the integer winding at level 1 and level 2; the number after R2 is the integer winding at R2 (rtol 1e-12, ρ_far up
to 24 / Re W) on the R1 level-1 nodes. Largest distance of a raw winding from an integer 8e-14; largest phase increment
at level 2 0.39 rad (R2: 0.40); sign changes of D on the 60 real nodes: 0 at all 42; largest |Im D| / |D| on the real
nodes 2.4e-13. The 42 jobs (R1, and R1 plus R2 at the subset) took 1664 s of CPU in all, 16 to 90 s per R1 count.

| c | κ | ℓ = 2: N (level 1, 2), R2 | ℓ = 1: N (level 1, 2), R2 | nodes at level 2 (ℓ = 2, ℓ = 1) | largest margin | largest step (rad) |
|---|---|---|---|---|---|---|
| -10 | 0.1165 | 0, 0, R2 0 | 0, 0, R2 0 | 215, 175 | 8e-14 | 0.39 |
| -3 | 0.3514 | 0, 0, R2 0 | 0, 0, R2 0 | 217, 175 | 5e-14 | 0.39 |
| -2 | 0.4705 | 0, 0 | 0, 0 | 211, 175 | 2e-14 | 0.38 |
| -1.5 | 0.5517 | 0, 0, R2 0 | 0, 0, R2 0 | 209, 175 | 3e-14 | 0.38 |
| -1.1 | 0.6210 | 0, 0 | 0, 0 | 209, 175 | 3e-15 | 0.38 |
| -1.01 | 0.6351 | 0, 0 | 0, 0 | 211, 175 | 4e-15 | 0.38 |
| -1.001 | 0.6365 | 0, 0 | 0, 0 | 211, 175 | 2e-14 | 0.38 |
| -1.0001 | 0.6366 | 0, 0 | 0, 0 | 211, 175 | 2e-14 | 0.38 |
| -1 (own row, #249) | 0.6366 | 0, 0, R2 0 | 0, 0, R2 0 | 211, 175 | 1e-14 | 0.38 |
| -0.9999 | 0.6366 | 0, 0 | 0, 0 | 211, 175 | 7e-15 | 0.38 |
| -0.999 | 0.6368 | 0, 0 | 0, 0 | 211, 175 | 8e-15 | 0.38 |
| -0.99 | 0.6381 | 0, 0 | 0, 0 | 211, 175 | 5e-15 | 0.38 |
| -0.95 | 0.6438 | 0, 0 | 0, 0 | 211, 175 | 5e-15 | 0.38 |
| -0.9 | 0.6504 | 0, 0 | 0, 0 | 211, 175 | 1e-14 | 0.38 |
| -0.7 | 0.6682 | 0, 0 | 0, 0 | 211, 175 | 1e-14 | 0.38 |
| -0.5 | 0.6609 | 0, 0, R2 0 | 0, 0, R2 0 | 209, 175 | 2e-14 | 0.37 |
| -0.3 | 0.6013 | 0, 0, R2 0 | 0, 0, R2 0 | 211, 175 | 7e-15 | 0.37 |
| -0.2 | 0.5328 | 0, 0 | 0, 0 | 209, 175 | 1e-14 | 0.37 |
| -0.1 | 0.4095 | 0, 0, R2 0 | 0, 0, R2 0 | 211, 175 | 3e-15 | 0.38 |
| -0.01 | 0.1401 | 0, 0, R2 0 | 0, 0, R2 0 | 217, 175 | 2e-15 | 0.39 |
| 0 (Ellis, extra) | - | 0, 0, R2 0 | 0, 0, R2 0 | 243, 175 | 9e-17 | 0.39 |

### 2.4 The control `L_sign` (c = −0.3, l = 2): the count is 12, not 23

#218's control (`polar.py count 2 -0.3 --res=R1 --mutate=L_sign`) gives 23 "modes": 11 sign changes of its determinant plus 6 flagged dips counted twice. Here, under the same mutation
(applied to the series, the start frames and the ODEs alike, A6):

- the winding N = **12** at both levels and at R1 and R2 (raw 12.0000; margins 0), against 0 unmutated; the control
  changes the count.
- the 12 zeros are the 6 flagged dips of #218: `dips` finds the dips of |D| at W = 0.026517, 0.091131, 0.273660,
  0.660853, 1.285586, 2.121052 (|D| at the minimum 8e-20 to 2.5e-18, 3e-16 to 5e-14 of the neighbours), the winding in a
  rectangle of ±3 % around each is 2, total 12 (the same six W as #218's flagged dips, to 6 digits). A search of the
  upper half (`locate`, 36 x 36 nodes from Im W = 0.02) finds no zero with Im W > 0.02: the 12 are double real zeros, or
  pairs closer than 0.02 to the axis (the depth of the dips, √ratio = 2e-8 to 2e-7, suggests |Im W| ≲ 1e-6 W for a pair;
  a heuristic).
- the other 11 of #218's 23 are **not zeros**. `lsign_compare` evaluates `polar.py`'s determinant at each of its 11
  sign-change "roots": |D| = 0.007 to 0.64 at ten of them (it jumps there, it does not vanish), 7e-24 at the eleventh
  (the dip at 2.12105, where the sign of a value of 1e-24 is noise); this file's determinant is smooth and without a
  sign change at the ten (|D| 4e-4 to 0.13).

So the acceptance line "at least 23 and equal to 23 plus complex zeros" is **not met**: N = 12, all on the real axis,
and the 23 of #218 contains 10 spurious sign changes and one noise sign change. See 2.5.

Other controls (each run once; `polar_complex_output.txt`):

| mutation | run | predicted (1.4) | observed |
|---|---|---|---|
| `ap_conj` | P-AP | count −5 | −5 against 5: fires |
| `ap_open` | P-AP | integer margin | raw winding 5.1791: fires |
| `ap_coarse` | P-AP | count or step | count 1 against 5, largest increment 2.38 rad: fires |
| `qnm_L` | P-QNM l = 2 | N = 0 | 0 against 2: fires |
| `no_divisor` | `checks`; c = −0.3, l = 2 | N = −1 | N = −1 at both levels; D-DIV and D-SIGN fail: fires |
| `rand_start` | Ellis, l = 2, R1 | a sign change on the real axis | N = 1 and one sign change. **First run exit 0** (rule (e) compared N with the sign changes found by the same code: 1 and 1); after A7 exit 1: fires |
| `no_fastphase` | c = −10, l = 2, R1 | an increment above 0.7 rad at the depth limit | **silent**: N = 0, largest increment 0.38 rad; it costs nodes (277 against 215 at level 2). Prediction missed |
| `L_sign` | c = −0.3, l = 2 | N ≥ 23 | **N = 12** (2.4); the count changes from 0, the predicted size is not met |
| `scale_sign` | c = −0.3, l = 2 | D-REAL, margin or step | **no result in 600 s** (the wrong scaling makes the decaying columns the growing ones; not a firing) |

### 2.5 What disagrees, and what it means

1. **The control count of #218 (23) is not reproduced; 12 is.** The sign changes of `polar.py`'s determinant under
   `L_sign` at |D| = O(0.1) are discontinuities: The cause is not isolated here. `polar.py` starts its frames from a
   random matrix and takes the final determinant of an unsigned QR; a random start has a component along the decaying
   wedge that changes sign at isolated W where |D| is smooth, which this file's code shows at the Ellis wormhole when it
   too starts from a random matrix (`rand_start`: one sign change, N = 1), and the final QR does not fix the sign. At L
   = +6 (the real members) the sign of `polar.py`'s D equals that of the analytic D × (μ − 1/2) at all tested W
   (D-SIGN), so #218's real counts of 0 stand, and the complex count confirms them. That agreement was not guaranteed by
   the construction.
2. **`polar.py` normalizes the ingoing l = 2 vector of exponent −1 + μ by its K component, which is exactly zero** at
   leading order (the eigenvector is (A′μ, 1, 0, 0), sympy in raw `dev/dev3.py`); it divides by round-off. Direction and
   span are right; the scale and sign of that column are not controlled. Not changed in `polar.py`.
3. **A simple pole of the l = 2 ingoing frame at W = κ = A′(ρ_h)/2** (the vector of exponent −1 + μ), not mentioned in
   `polar.md` (its recursion check is for the in-family resonance only). Inside every contour of the 19 members with a
   horizon. `no_divisor` gives N = −1 against 0 at c = −0.3. The determinant of `polar.py` has no sign change at κ:
   D-SIGN with `no_divisor` shows the sign of this file's D against `polar.py`'s differing on the two sides of κ.
4. **The planted truth of P-RHP in 1.4 was wrong** (A1): 4 declared, 8 found and confirmed by the finite-difference
   code.
5. **The first member runs aliased at four small-A′ problems** (A4). The recorded runs are the amended ones.

### 2.6 What this does not show

- Only zeros in Re W in [0.01, 8], |Im W| ≤ 8 (16 at three members, R1). The strip 0 < Re W < 0.01, Re W > 8 and larger
  |Im W| are not covered. An argument-principle count is evidence by a finite number of nodes (186 to 1269) and two
  refinements; a zero of tiny multiplicity structure between nodes would need an increment of more than 0.7 rad unseen,
  which the level-2 halving and the R1/R2 agreement test but do not exclude.
- l = 1, 2 only; the static region ρ > ρ_h; the listed members. The count is of zeros of this determinant: any zero
  hidden by the horizon boundary condition (c = −1, #249; or a pole cancelling a zero) is not seen.
- The divisor analysis (1.1) is of the Frobenius exponents at the horizon and of the normalizing components; poles of
  the decaying frame (none for Re W > 0 by construction) and the start frame (D-START) are checked numerically on a
  grid, not proved.
- The M-AdS wormholes (c > 0) are not covered; the Ellis row has no horizon.

## Reproduce

From this directory, `OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -I`: `polar_complex.py repro`; `polar_complex.py
planted`; `polar_complex.py checks`; `polar_complex.py count ELL c --res=R1|both [--out=F.json] [--height=16]`;
`polar_complex.py report DIR`; `polar_complex.py controls`; `polar_complex.py dips 2 -0.3 --mutate=L_sign`;
`polar_complex.py locate 2 -0.3 --mutate=L_sign`; `polar_complex.py lsign_compare`. The raw README lists the run order
and the job file.


## Coordinator's review (#242)

- **Scope.** The branch adds this note, `polar_complex.py` and its output, and one pointer line at the end of `polar.md`
  §7. `polar.py`, `stability.py` and `bounce_complex.py` are unchanged. The design was saved at 23:42 UTC, before the
  planted and member runs. Amendments A1 to A7 came later and are disclosed, with the first runs kept in raw
  (`first_run/`).
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `checks` passes 28 of 28 in 28 s, with the stored verdicts.
  `checks --mutate=no_divisor` fires D-DIV at ℓ = 2 (N = −1 against 0), as declared. `repro` passes, at 1.0e-15 (ℓ = 2)
  and 1.9e-13 (ℓ = 1) against #218's stored determinants; the sprite read 0, so these are not bit-identical across
  machines, and both are within the declared 1e-12. Raw: `I242-negative-mass-sprite1/mac_review`.
- **One review change.** `repro` read #218's raw folder from the sprite's own path. It now reads `I218_RAW`, which
  defaults to `negative-mass-raw/I218-dh610` beside the checkout.
- **The control is not met as worded.** Under `L_sign` the winding is 12, not #218's 23. The 12 are #218's six flagged
  dips, each a double zero. The other 11 of #218's 23 are sign changes of `polar.py`'s determinant where it does not
  vanish. So #218's control count is wrong, though the control still fires. #218's real counts at L = +6 stand: there
  `polar.py`'s sign agrees with this file's determinant at every tested W (D-SIGN), and the complex count confirms 0.
- **#218's code.** `frob_vec` divides the ℓ = 2 ingoing vector of exponent −1 + μ by its component 2. That component is
  zero at leading order, so the column's scale and sign are set by roundoff. This and the random start frame are both
  candidate causes of the 11 sign changes; which one it is is filed as a follow-up. The pole of that frame at W = κ is
  not in `polar.md`.
- **Two mutations are silent.** `no_fastphase` leaves N unchanged and `scale_sign` gave no result in 600 s. Every
  declared check has another mutation that fires.
- **Status.** The count is *numerical evidence*, for Re W in [0.01, 8] and |Im W| ≤ 8 (≤ 16 at six problems). The c = −1
  row is *conditional* on #249's horizon condition.
