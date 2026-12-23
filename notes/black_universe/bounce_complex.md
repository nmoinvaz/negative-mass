# Growing modes of #223's members in the complex W plane, and the weak modes by finite differences (#236)

December 2026, #236, depends on #223 (`README.md`, "Sourced black bounce and magnetic black universes (#223)"). Code
`bounce_complex.py` (imports `bounce.py` unchanged), output `bounce_complex_output.txt`, raw
`I236-negative-mass-sprite1` in negative-mass-raw. Status words as in AGENTS.md. Every count below is *numerical
evidence* unless marked otherwise.

## 1. Design (written before any run of record, 2026-12-23)

Exploratory runs before this section, not of record and used only to size the work: `mismatch_c` of `bounce.py` at 15
complex W (0.05 to 0.16 s at R1 for Re W >= 0.1, 2.4 to 14.8 s at R1 and 7.6 to 48 s at R2 for Re W = 0.004 with
Im W = 0.3 to 2); A(x) at x = 1e3, 1e4 for four members; the horizon search of B1 at q = 0.7595 ... 0.78 (at q = 0.78
p = -1.5e-3 < 0, outside the family B, no horizon: it is **not counted**; the crossing x_h = 0 lies at q = 0.7594).

### 1.1 What is shared with #223 and what is not

| | shared with `bounce.py` | not shared |
|---|---|---|
| Part A (argument principle) | `Bg` background, the shooting determinant `mismatch_c` pieces (`left_solution_c`, `right_solution_c`, the throat half circle), `member_spec` | the winding code, the contours, the step halving, the real positive normalization (see 1.2), the merger solver |
| Part B (finite differences) | the background only: `Bg.A`, `Bg.Ap`, `Bg.RL`, `Bg.a_over_z`, `Bg.xh`, `Bg.A1`, and the expression of V̂ in them (re-evaluated in a form without cancellation at the horizon; checked equal to `Bg.Vhat` to 1e-12 where `Bg.Vhat` is accurate) | `stability.run_chunks`, every `solve_ivp`, the start vectors, the half circle, the matching, Brent, the Chebyshev spectral code, the tortoise ODE |

Part B integrates no ODE: the grid is in ζ = ln(x - x_h) and the operator uses only closed forms.

### 1.2 Part A: the argument-principle count

**Function.** D(W) = the Wronskian mismatch of `bounce.mismatch_c` (left solution ingoing at the horizon or decaying at
x -> -inf, continued through the throat on the upper half circle; right solution decaying at +inf). `bounce.normc`
divides by Y + c Y_x, which is analytic in W but can vanish, and each zero of that divisor is a **pole** of D that the
winding would subtract. Here `normc` is replaced (inside `bounce_complex.py`, by assigning `bounce.normc`) by division
by max(|Y|, |Y_x|), a real positive number: it leaves the phase of D unchanged and adds no pole. D is then the
analytic determinant times a positive real, so the winding of its phase is the number of zeros. For the S family D
is real on the real axis and D(conj W) = conj D(W) (checked in 1.5, D-S).

**Winding.** Closed rectangle, counterclockwise; the phase increment between neighbouring nodes is arg(D_(k+1) / D_k)
in (-pi, pi]; N = sum / 2 pi. Level 1: n0 = 20 intervals per 2.0 of edge length, every interval with |increment| >
0.7 rad bisected (depth at most 10). Level 2: every interval of level 1 halved once, then the same rule. Evaluations are
cached, so level 2 reuses level 1. Pass rules (each can fail): (a) the raw N is within 0.05 of an integer at both
levels; (b) the integers are equal; (c) no increment above 0.7 rad at level 2; (d) the integers at R1 (rtol 1e-9) and
R2 (rtol 1e-12) are equal, where R2 is evaluated on the level-1 nodes of R1 and refined by the same rule. min |D| on the
contour is reported with its W so that a zero near the contour is visible.

**Regions** (W = growth rate, the mode is e^(W t)):
- C1: Re W in [0.03, 2.0], |Im W| <= 1.2. All members.
- C0: Re W in [0.004, 0.03], |Im W| <= 0.1. S m = 0.3, 0.35, 0.4, 0.45 only, at R1 (the edge at Re W = 0.004 needs the
  solution out to r = 7500, 4 to 15 s per node at |Im W| >= 0.3; the strip is thin for that reason).
- Not covered, and so not excluded: Re W < 0.03 with |Im W| > 0.1; |W| beyond the rectangles. A single large contour
  Re in [0.03, 4], |Im| <= 3 at R1, level 1 only, is run at S m = 0.1, 0.2, 0.45 and B1 q = 0.77 as a spot check.

**Members.** S: m = 0.05, 0.10, ..., 0.45 (9; the throat is in the static region for all, `kind = twoend`). B1 (m =
2/pi): q = 0.74, 0.745, 0.75, 0.755, 0.76, 0.765, 0.77, 0.775 (8; x_h > 0 for q <= 0.7594, x_h < 0 above; q = 0.78 is
excluded, p < 0). For x_h > 0 the left solution is the horizon solution integrated to the matching point (own
function; `bounce.left_solution_c` is for x_h < 0 only). The B1 members with x_h > 0 are self-adjoint: a complex zero
there is a failure of the code. S m = 0.5 and B2 have a horizon at the throat and are not in Part A.

**Spectral comparison.** For each member, the eigenvalues of `bounce.spectral_member(spec, "S-A"|"S-B", W_ref)`
(W_ref = 0.03; 0.01 for C0) whose W = sqrt(lambda), Re W > 0, lie inside the same rectangle. The spectral count is
*stable* where S-A and S-B give the same count; the criterion A-spec: **AP count (R1 and R2) = spectral count where the
spectral count is stable**; where it is not, or where #223's S6 was not met, the difference is reported with the
member's S6 verdict. #223's own roots (the table in its Sec. 4 and 7) restricted to the rectangle are a third column.
Predictions from #223 (C1): S m = 0.1: 2, 0.2: 2 (the pair), 0.3: 2 (the pair), 0.4: 0 (C0: 1), 0.45: 1; B1 q = 0.74: 2,
0.76: 2, 0.77: 3 (one real and the pair), 0.775: 1. The other members (S 0.05, 0.15, 0.25, 0.35; B1 0.745, 0.75, 0.755,
0.765) have no #223 value and no prediction.

### 1.3 Part A: the merger

The two real roots of S at m = 0.1 (0.55641, 0.608131) and the pair at m = 0.2 (0.506993 +- 0.36810i).
- **M1, real-axis count.** Sign changes of D on W in [0.2, 1.0] (80 log-spaced points, R1) as a function of m; bisect
  on "2 real roots" against "0 real roots" until the bracket is <= 2e-4 wide.
- **M2, off-axis count.** The AP count on Re W in [0.2, 1.0], Im W in [0.01, 0.8] (zeros with Im W > 0.01 only; the
  pair has Im W ~ 1.2 sqrt(m - m*), so the bias in m is about 1e-4): 0 against 1; bisect to <= 2e-4.
- **M3, double root.** (D, dD/dW) = 0 solved for (W, m) real from the midpoint of the M1 bracket (dD/dW by central
  difference, step 1e-5); m* to about 1e-6. The positive real normalization does not move a double root.
- **Total count.** The AP count on Re W in [0.2, 1.0], |Im W| <= 0.8 at m = 0.10, 0.11, ..., 0.20: 2 throughout
  (the pair is created, not lost), against the real-root count falling from 2 to 0 once.
Pass rules: M1 and M2 each end with a bracket <= 2e-4 wide; |m*_M1 - m*_M2| <= 1e-3 and |m*_M3 - m*_M1| <= 1e-3 (the
merger **located to 1e-3**); the total count is 2 at each of the 11 values; the real-root count is monotone with one
step; at m = 0.1 the two real roots equal #223's within 1e-5 relative and at m = 0.2 the pair equals #223's (0.506993,
0.36810) within 1e-4 (the reference, so that the mutations below can fail it).

### 1.4 Part B: weak modes by mapped finite differences with Richardson extrapolation

**Operator.** u_(x*x*) = (V̂ + W^2) u with dx*/dx = 1/A, in ζ = ln(x - x_h): d/dx* = a(ζ) d/dζ with a = A / (x - x_h)
(a -> A1 = A'(x_h) at the horizon, no cancellation). With ζ = ζ(τ), P = a / ζ_τ and w = ζ_τ / a:
-(P u_τ)_τ + w V̂ u = E w u, E = -W^2, second-order three-point conservative scheme on a uniform τ-grid with
Dirichlet ends: -(P_(j+1/2)(u_(j+1) - u_j) - P_(j-1/2)(u_j - u_(j-1))) / dτ^2 + w_j V̂_j u_j = E w_j u_j.
Map: ζ_τ = h0 (1 + e^(-ατ)) (the horizon side expands exponentially, the right side is uniform in ζ, i.e. geometric in
x), h0 = 0.04 and α = 0.03 per interval at the coarsest grid. Boxes: right end x - x_h = K / W, left end ζ_min =
ζ(core) - A1 K / W, K = 30 (and K = 40 as a check); V̂ is set to 0 for ζ < -40.
**Members with x_h >= 0** (B2 q = 0.1, S m = 0.6): w > 0, the matrix is real symmetric after w^(-1/2) scaling, and the
eigenvalues E in (-0.1^2, 0) come from `eigh_tridiagonal` with a value range (complete: the Sturm count of the matrix
equals the number of eigenvalues found).
**Members with the throat in the static region** (B3 q = 0.03, 0.06, 0.09): V̂ has the pole 2 A^2 / x^2 at x = 0, where
the problem is the continuation through the throat. The grid contour is deformed in the complex ζ plane, ζ = ζ_r + i
η exp(-((ζ_r - ζ_0)/0.4)^2) with ζ_0 = ln(-x_h), η = 0.5 (x passes above x = 0 on x = x_h + e^ζ), the operator is
complex symmetric, and the eigenvalues near E in (-0.1^2, 0) come from shift-invert `scipy.sparse.linalg.eigs`
at E = -0.07, -0.03, -0.01, -3e-3, -1e-3, -3e-4 (k = 12 each, union). A and V̂ are analytic there (`Bg` accepts complex
x). Checks of the deformation: eta = 0.3 and 0.5 agree to 1e-4 relative, and eta = -0.5 (below the pole) is reported;
a difference between the two sides would mean a logarithmic term at the throat.
**Grids.** Intervals n1, n2 = 2 n1, n3 = 4 n1 with n1 fixed by the box (about 800 to 1200). Richardson: W from
E = (4 E_(2n) - E_n) / 3 for the pairs (n1, n2) and (n2, n3). n1 and the map were tuned on the planted cases only.
**Reference.** #223's shooting at R2, 10 digits, from `bounce_output.txt` (B3 q = 0.03: 0.0015382718, 0.06:
0.0062920317, 0.09: 0.0146503994; B2 q = 0.1: 0.0037625403; S m = 0.6: 0.0023933649), and each re-shot here with
`bounce.mismatch` (R2, Brent in a 2 % bracket) as a reproduction.
**Pass rules.** (B1) for each of B3 q = 0.03, 0.06, 0.09 and S m = 0.6, both pairs give W within **1e-3 relative**
of the shooting (absolute differences are also printed; a bound of 1e-3 absolute would be 65 % of the smallest rate);
(B2) the two pairs agree to 3e-4 relative; (B3) K = 30 and K = 40 agree to 1e-4; (B4) exactly one eigenvalue with
3e-4 <= W <= 0.1 at each of the five; (B5) the re-shot value equals the table to 1e-8 relative. **B2 q = 0.1 has
its horizon at rho_h = 0 (x_h = 0): it is computed and reported, and not counted** in the tally of B1 to B5 (the
brief for #249 differs for that horizon).
**Planted (run first, controls and criteria fixed here).** V = -nu (nu + 1) sech^2(x*), nu = 3e-3: one bound state,
W = nu exactly (P-B1, real path, a = 1); the same with the deformed complex path and eta = 0.5 (P-B2); and
V = 2 k^2 / sinh^2(k x*) with k = 0.01, one bound state u = 1/sinh(k x*), W = k, through the pole by the complex path
(P-B3: a weakly bound state through the throat code; the pole is the 2/x^2 of the throat). Criteria: Richardson
W within 1e-6 relative of exact at (n2, n3); the error of the extrapolated value below that of the unextrapolated one;
the observed order of the unextrapolated errors between 1.7 and 2.3.

### 1.5 Planted cases, controls and their mutations (every one run once; each must exit non-zero)

| id | planted or check | known answer | mutation | target (predicted before running) |
|---|---|---|---|---|
| P-A1 | F(W) = (W-0.3)(W-0.7)(W-1.0-0.4i)(W-1.0+0.4i)(W-3)(W-0.031) e^W on C1 | 5 zeros inside (0.031 is 0.001 inside the edge, 3 outside) | `ap_conj` | count -5 or non-positive: P-A1 fails |
| P-A1 | same | 5 | `ap_open` (last edge dropped) | raw N not an integer: P-A1 fails |
| P-A1 | same | 5 | `ap_coarse` (n0 = 3 per edge, no refinement, no halving) | wrong count (aliasing): P-A1 fails |
| P-A2 | the shooting determinants of Poeschl-Teller with nu = 2.3+0.2i and its conjugate, product, W in [0.1, 3] x [-0.6, 0.6] | zeros nu-n, conj(nu)-n, n = 0, 1, 2: **6**, a conjugate pair at each; on [1.0, 3.0] x [-0.6, 0.6]: 4 | `pt_depth` (depth x 0.2: zeros near 0.83 +- 0.1i) | counts 2 and 0: P-A2 fails |
| P-A2 | same | 6, 4 | `ap_conj` | P-A2 fails |
| D-S | D(conj W) = conj D(W) for S m = 0.2 at 5 points | to 1e-6 | `norm_analytic` (the divisor Y + c Y_x of `bounce.normc` in place of the real one) | the symmetry or the integer margin fails |
| A (real data) | S m = 0.2 and 0.3 on C1 | 2, 2 (the pair) | `eps` (kinetic sign) | count differs from 2 at S m = 0.2: A-pred fails |
| A (real data) | S m = 0.45 on C1 | 1 | `ned_off` | count differs: A-pred fails (reported if it does not) |
| M | m = 0.1 roots, m = 0.2 pair | #223's values | `ned_off` | the reproduction of #223's roots fails |
| M | the merger | single step | `merge_wrong` (the real-root count on W in [0.2, 0.3] only) | no real roots at either end: M1 fails |
| P-B1, P-B2, P-B3 | planted bound states of 1.4 | exact W | `fd_box` (box K = 0.5, the mode cannot fit) | the mode is lost: P-B fails |
| P-B3, B3 members | the throat pole | exact W | `fd_wall` (Dirichlet node at the pole, no continuation) | the mode is lost or moved: fails |
| P-B3 | | | `fd_nodeform` (eta = 0, the contour on the pole) | wrong W: fails |
| B1 to B5 | the real members | | `fd_vhat` (V̂ x 1.05) | W moves by more than 1e-3 or a mode is added: B1 or B4 fails |
| B1 to B5 | the real members | | `fd_norich` (unextrapolated n1 value) | B1 fails if the unextrapolated error exceeds 1e-3, reported if it does not |

A mutation that misses its predicted target is reported as such and not adjusted.

### 1.6 Output, exit codes and checks of the script

`bounce_complex.py` writes JSON per case to the raw folder and prints lines `PASS` or `FAIL` with the declared bound;
every command exits 1 when any criterion fails (a mutated run must exit 1). Numbers quoted in sections 2 onward come
from `bounce_complex_output.txt`. Limits: 4 processes, nice 10, `OMP_NUM_THREADS=1`.

### 1.7 Amendments made after the design and before any run of record

Development runs, not of record (logs in raw `dev/`), preceded these. Each amendment is stated with the run that caused it.

- **A1, Part B grids.** The design's h0 = 0.04, alpha = 0.03 did not resolve the planted pole case V = 2 k^2 / sinh^2(k x*)
  (k = 0.01): the energy error is about 3 r^2 for a relative grid spacing r in the long 2/x*^2 tail, against E = 1e-4,
  and the three grids were not in the asymptotic regime. Settings now: members without a throat in the static region and
  P-B1: h0 = 0.02, alpha = 0.03; members with the pole and P-B2: h0 = 0.002, alpha = 0.01; the planted pole case P-B3
  (now k = 0.03, E = 9e-4) alpha = 0.003. The throat members B3 q = 0.09, S m = 0.6 and B2 q = 0.1 were each run once with
  these settings in development (Richardson within 1e-8 to 1e-7 of the shooting) before the runs of record; the settings
  were not changed afterwards. P-B3 with k = 0.01 is dropped (its tail is far stiffer than the members' V̂).
- **A2, planted tolerances.** The eigenvalue solvers have a round-off floor of about 1e-16 |S| in E, with |S| ~ 4 / h^2 for
  the finest core spacing h: P-B1 declared 1e-5 (design 1e-6), P-B2 1e-6, P-B3 1e-4 on W at (n2, n3). The order criterion
  uses the first pair of grids only (the third is at the round-off floor). Stated here before the runs of record.
- **A3.** `fd_box2` (box K = 0.2) is added as a second box control: at K = 0.5 the planted state at W = 3e-3 is moved
  (13 %), not lost.
- **A4, Part A.** The dedupe of ARPACK copies of one eigenvalue uses 1e-5 relative, and each is refined by Rayleigh quotient
  iteration on the complex symmetric pencil.
- **A5, the fast phase of D.** D carries the factor exp(i Im W S), S = r0_left + r0_right (the start radii of the two
  solutions; 2 r0 = 300 at R1 for S), a winding of the phase of about 300 rad per unit Im W along a vertical edge that
  has no zeros and costs hundreds of nodes. D is multiplied by exp(-i Im W S): entire, nowhere zero, of modulus 1,
  so no zero count changes. (Found when a development run of S m = 0.2 on C1 passed 10 minutes without finishing.)
  The same factor is used in the planted Poeschl-Teller determinants (S = 2 r0).
- **A6, R2.** To fit the time limit, R2 is run at S m = 0.1, 0.2, 0.3, 0.45 and B1 q = 0.74, 0.77 only (on the level-1
  nodes of R1, refined by the same rule); the other members are R1 at two levels.
- **A7, after the first planted run of Part B.** The (n1, n2) Richardson bound is 1e3 times the (n2, n3) bound (written
  in the code before the runs of record). P-B3 failed as declared; P-B4 (k = 0.08) was added after that, and P-B5 (the Ellis
  wormhole through the pole code, W^2 = 1.397052434332 from `stability_output.txt`) was added as a second planted case with a pole.
  `fd_box2` is added (A3).
- **A8, additions after the first argument-principle outputs.** C0 is also run at S m = 0.05 ... 0.25; the spectral rule
  of 2.2 (Re W >= 0.1 for the Y-form) was fixed after the first spectral output showed the box line at Re W = 0.04 to 0.06;
  `follow` (the pair of S followed in m from 0.30 to 0.45) and `refine` (the shooting root of each pair that disagrees with
  #223) were added after the counts differed from #223's at S m = 0.4, 0.45 and B1 q = 0.775; the larger contour spot check
  runs both levels (not level 1 only). `--part` (planted_ap) and `--quick` (merger) were added to keep the control runs inside the
  time limit: a quick merger run checks only the ends of the real-root count and the reproduction of #223's roots.

## 2. Results

Everything below is *numerical evidence* (floating-point shooting at two tolerances, a spectral check and a finite-difference
solve); nothing here is *certified*. The contours are rectangles with a stated cover, and a zero outside them is not
excluded. Output of record: `bounce_complex_output.txt`; raw logs and JSON in `I236-negative-mass-sprite1`.

### 2.1 Planted cases (run before any member) and the controls

| id | what | known answer | result |
|---|---|---|---|
| P-A1 | six-factor function with a complex pair and a zero 0.001 inside the edge, through `ap_count` | 5 zeros in C1 | 5, raw winding 5.0000 at both levels (106 and 208 nodes) |
| P-A2 | Poeschl-Teller determinants for nu = 2.3+0.2i and its conjugate, through the shooting code at R1 and R2 | 6 zeros on [0.1, 3] x [-0.6, 0.6] (three conjugate pairs), 4 on [1, 3] x [-0.6, 0.6] | 6 and 4 at R1 and R2, margins <= 1e-4 |
| D-S | D(conj W) = conj D(W), S m = 0.2 | 0 | 4.5e-10 |
| P-B1 | PT, nu = 3e-3, real path | W = 3e-3 | Richardson (n2, n3) 6.1e-8 relative; order 2.02 |
| P-B2 | the same through the complex contour (bump above x = 0) | W = 3e-3 | 4.1e-11; order 1.82 |
| P-B5 | Ellis wormhole (2/x^2 pole, short tail), complex contour | W^2 = 1.397052434332 | 2.9e-11 |
| P-B3 | V = 2 k^2 / sinh^2(k x), k = 0.03, a pole with a 2/x^2 tail, W = k | W = 0.03 | **FAIL as declared** (below) |
| P-B4 | the same with k = 0.08 (added after P-B3 failed) | W = 0.08 | **FAIL** (below) |

**P-B3 and P-B4 are not met.** P-B3 (run `planted_fd_run1.log`): the mode is lost at n1, found at n2 and n3 at 22 % and
5 % below the exact energy, with 2 to 6 copies of eigenvalues per grid (ARPACK copies of one eigenvalue within 1e-5) and
one extra eigenvalue of -2.1e-6 at n3. P-B4 (`planted_fd2.log`): the right eigenvalue at all three grids and an
extra eigenvalue of -2.7e-6 and -1.7e-7 at n1 and n2 (none at n3). Both fail the declared "exactly one eigenvalue" criterion.
What is known of the cause: (i) the same P-B4 in the smaller box K = 0.5 (X = 500, the `fd_box` control run) has one eigenvalue at all three
grids and Richardson errors of 2.7e-5 (n1, n2) and 1.7e-6 (n2, n3), so the planted pole itself is resolved and the extra eigenvalue belongs to the
long box (X = 3e4) at coarse grids, where it shrinks to zero as n grows; (ii) in the development runs of k = 0.01 the energy error was about
3 r^2 for the relative grid spacing r in the 2/x^2 part of the tail, against E = k^2 (A1), which is what makes P-B3 (E = 9e-4) lose its mode at n1.
The five members have exactly one eigenvalue in [3e-4, 0.1] at every grid (B4), so the extra eigenvalue does not occur there. The weak planted
state through the smooth contour (P-B2) and the pole with a short tail (P-B5) pass, so the combination "weak state through a 2/x^2
pole" is not demonstrated by a planted case. No threshold was loosened; P-B3 and P-B4 stay failed in the record.

Controls (each run once; exit status 1 means the mutation was caught; all as predicted in section 1.5 unless stated):

| job | command | exit | criteria that failed |
|---|---|---|---|
| mut_ap_S_m0.2_eps | `ap S_m0.2 --region=C1 --res=R1 --mutate=eps` | 1 | S_m0.2 C1 count against #223's roots |
| mut_ap_S_m0.45_ned_off | `ap S_m0.45 --region=C1 --res=R1 --mutate=ned_off` | 1 | S_m0.45 C1 count against #223's roots |
| mut_fd_B3_q0.09_fd_box2 | `fd B3_q0.09 --mutate=fd_box2` | 1 | B3_q0.09 B1 against the shooting |
| mut_fd_B3_q0.09_fd_vhat | `fd B3_q0.09 --mutate=fd_vhat` | 1 | B3_q0.09 B1 against the shooting |
| mut_fd_B3_q0.09_fd_wall | `fd B3_q0.09 --mutate=fd_wall` | 1 | B3_q0.09 B4 one mode in [3e-4, 0.1]; B3_q0.09 B3 box |
| mut_fd_S_m0.6_fd_box | `fd S_m0.6 --mutate=fd_box` | 1 | S_m0.6 B1 against the shooting |
| mut_fd_S_m0.6_fd_norich | `fd S_m0.6 --mutate=fd_norich` | 1 | S_m0.6 B1 against the shooting |
| mut_fd_S_m0.6_fd_vhat | `fd S_m0.6 --mutate=fd_vhat` | 1 | S_m0.6 B1 against the shooting |
| mut_merger_merge_wrong | `merger --quick --mutate=merge_wrong` | 1 | M1 ends (quick) |
| mut_merger_ned_off | `merger --quick --mutate=ned_off` | 1 | M1 ends (quick); M reproduction m = 0.1; M reproduction m = 0.2 |
| mut_planted_ap_ap_coarse | `planted_ap --part=A1 --mutate=ap_coarse` | 1 | P-A1 (c) step; P-A1 known count |
| mut_planted_ap_ap_conj | `planted_ap --part=A1 --mutate=ap_conj` | 1 | P-A1 known count |
| mut_planted_ap_ap_conj_A2 | `planted_ap --part=A2 --mutate=ap_conj` | 1 | P-A2 R1 P known count; P-A2 R1 Pp known count |
| mut_planted_ap_ap_open | `planted_ap --part=A1 --mutate=ap_open` | 1 | P-A1 (a) integer margin; P-A1 known count |
| mut_planted_ap_norm_analytic | `planted_ap --part=DS --mutate=norm_analytic` | 1 | D-S |
| mut_planted_ap_pt_depth | `planted_ap --part=A2 --mutate=pt_depth` | 1 | P-A2 R1 P known count; P-A2 R1 Pp known count |
| mut_planted_ellis_fd_nodeform | `planted_ellis --mutate=fd_nodeform` | 1 | P-B5 mode count |
| mut_planted_ellis_fd_vhat | `planted_ellis --mutate=fd_vhat` | 1 | P-B5 mode count |
| mut_planted_ellis_fd_wall | `planted_ellis --mutate=fd_wall` | 1 | P-B5 mode count |
| mut_planted_fd2_fd_box | `planted_fd2 --mutate=fd_box` | 1 | P-B1 Richardson; P-B1 order; P-B2 Richardson; P-B2 order |
| mut_planted_fd2_fd_box2 | `planted_fd2 --mutate=fd_box2` | 1 | P-B1 mode count; P-B2 mode count |
| mut_planted_fd2_fd_nodeform | `planted_fd2 --mutate=fd_nodeform` | 1 | P-B2 Richardson; P-B2 order; P-B4 mode count |
| mut_planted_fd2_fd_wall | `planted_fd2 --mutate=fd_wall` | 1 | P-B2 mode count; P-B4 mode count |

What the controls did, against section 1.5: `eps` at S m = 0.2 changes the count from 2 to 3 and `ned_off` at S m = 0.45 from 3 to 4 (the latter
runs fail the comparison with #223's roots, which the unmutated S m = 0.45 also fails; the change of count is what shows they fire). `merge_wrong` loses
both real roots at m = 0.10; `ned_off` moves the roots at m = 0.1 and the pair at m = 0.2 away from #223's. `pt_depth` gives counts 2 and 0 as predicted.
`fd_vhat` (V̂ x 1.05) moves the B3 q = 0.09 mode from W = 0.014650 to 0.0622 and the S m = 0.6 mode from 0.0023934 to 0.0084554. `fd_wall` removes the B3 q = 0.09 mode at
all grids. `fd_box` (K = 0.5) moves the planted state at W = 3e-3 by 14 % instead of losing it; `fd_box2` (K = 0.2) loses it. `fd_nodeform` on P-B2 (no
pole) only moves the result to the round-off floor of the real solver (2.7e-6 against the declared 1e-6); it removes the mode at P-B4 and P-B5, where there is a pole.
The first `fd_nodeform` run on P-B5 stopped with an exception (infinite V at the node on the pole, `nodeform_ellis_run0_crash.log`); the repaired run is in the table.
`ap_coarse` gives count -1 against 5.

### 2.2 The argument-principle counts

Counts of zeros of D(W) (growing modes e^(W t)) on the rectangles of 1.2. "AP" is the integer winding at level 1 and level 2
(the raw winding at level 2 in brackets, within 1e-15 of an integer on C1); "R2" is the same on the level-1 nodes at
rtol 1e-12. "Spectral" is `bounce.spectral_member` S-A (N = 401) and S-B (N = 801) on the same rectangle; its Y-form
(throat in the static region) output has a line of box eigenvalues at Re W = 0.04 to 0.06 (X = 800, `spec_*.json`) that is not a
mode, so only eigenvalues with Re W >= 0.1 are counted there, plus the AP's own real roots below 0.1 (a rule fixed after the
first spectral output, not before). The C0 rows are the thin strip Re W in [0.004, 0.03], |Im W| <= 0.1.

| member | region | x_h | AP R1, level 1 / 2 (raw winding) | AP R2 | real roots in the region (R1 scan) | zeros off the real axis | spectral S-A / S-B (see text) |
|---|---|---|---|---|---|---|---|
| S_m0.05 | C0 | none | 0 / 0 (-0.0000) | - | - | - | - |
| S_m0.1 | C0 | none | 0 / 0 (-0.0000) | - | - | - | - |
| S_m0.15 | C0 | none | 0 / 0 (0.0000) | - | - | - | - |
| S_m0.2 | C0 | none | 0 / 0 (0.0000) | - | - | - | - |
| S_m0.25 | C0 | none | 0 / 0 (0.0000) | - | - | - | - |
| S_m0.3 | C0 | none | 0 / 0 (0.0000) | - | - | - | 0 / 0 |
| S_m0.35 | C0 | none | 0 / 0 (-0.0000) | - | - | - | 0 / 0 |
| S_m0.4 | C0 | none | 1 / 1 (1.0000) | - | - | - | 1 / 1 |
| S_m0.45 | C0 | none | 0 / 0 (0.0000) | - | - | - | 0 / 0 |
| B1_q0.74 | C1 | 0.2644 | 2 / 2 (2.0000) | 2 (2.0000) | 0.050290, 0.224485 | 0 | 2 / 2 |
| B1_q0.745 | C1 | 0.2199 | 2 / 2 (2.0000) | - | 0.056086, 0.215116 | 0 | 2 / 2 |
| B1_q0.75 | C1 | 0.1655 | 2 / 2 (2.0000) | - | 0.064003, 0.202855 | 0 | 2 / 2 |
| B1_q0.755 | C1 | 0.09411 | 2 / 2 (2.0000) | - | 0.076162, 0.185329 | 0 | 2 / 2 |
| B1_q0.76 | C1 | -0.01472 | 2 / 2 (2.0000) | - | 0.102543, 0.152211 | 0 | 12 / 2 |
| B1_q0.765 | C1 | -0.3313 | 2 / 2 (2.0000) | - | none | 2 | 6 / 2 |
| B1_q0.77 | C1 | -1.437 | 3 / 3 (3.0000) | 3 (3.0000) | 0.039552 | 2 | 5 / 3 |
| B1_q0.775 | C1 | -2.805 | 3 / 3 (3.0000) | - | 0.073779 | 2 | 5 / 3 |
| S_m0.05 | C1 | none | 2 / 2 (2.0000) | - | 0.233819, 0.969092 | 0 | 2 / 2 |
| S_m0.1 | C1 | none | 2 / 2 (2.0000) | 2 (2.0000) | 0.556410, 0.608131 | 0 | 2 / 2 |
| S_m0.15 | C1 | none | 2 / 2 (2.0000) | - | none | 2 | 2 / 2 |
| S_m0.2 | C1 | none | 2 / 2 (2.0000) | 2 (2.0000) | none | 2 | 2 / 2 |
| S_m0.25 | C1 | none | 2 / 2 (2.0000) | - | none | 2 | 2 / 2 |
| S_m0.3 | C1 | none | 2 / 2 (2.0000) | 2 (2.0000) | none | 2 | 2 / 2 |
| S_m0.35 | C1 | none | 2 / 2 (2.0000) | - | none | 2 | 2 / 2 |
| S_m0.4 | C1 | none | 2 / 2 (2.0000) | - | none | 2 | 2 / 2 |
| S_m0.45 | C1 | none | 3 / 3 (3.0000) | 3 (3.0000) | 0.094289 | 2 | 5 / 3 |
| S_m0.1 | C1big | none | 2 / 2 (2.0000) | - | - | - | - |
| S_m0.2 | C1big | none | 2 / 2 (2.0000) | - | - | - | - |
| S_m0.45 | C1big | none | 3 / 3 (3.0000) | - | - | - | - |

Findings:
- **Counts.** All 17 members on C1 have an integer winding at both levels, equal at the two levels, with no increment above
  0.7 rad (`PASS` (a), (b), (c) in every log); R1 and R2 agree at the members where R2 was run (S m = 0.1, 0.2, 0.3, 0.45,
  B1 q = 0.74, 0.77). On C1 the smallest |D| on a contour is 0.235 of the median |D| (S m = 0.4), so no zero lies close to a node.
- **Against the spectral count.** With the rule above, S-B equals the AP count at all 17 members of C1. S-A agrees at 12 of 17
  and gives 5 at S m = 0.45, B1 q = 0.77 and 0.775, 12 at B1 q = 0.76 and 6 at 0.765 (box eigenvalues above 0.1 at N = 401): those
  S-A counts differ from S-B and are not counted as a disagreement of the AP. The C0 strip: AP 0, 0, 1, 0 at S m = 0.3, 0.35, 0.4, 0.45 against
  spectral S-A = S-B = 0, 0, 1, 0 (S m = 0.4: the real mode W = 0.0107 of #223); AP is also 0 at S m = 0.05 ... 0.25.
- **Against #223's roots.** 6 of the 9 members of #223's tables that lie inside C1 agree (and 3 of 3 on the C0 strip). **Three do not**: S m = 0.4 (AP 2: a complex pair; #223 lists only 0.0107, which is outside C1), S m = 0.45 (AP 3: the real
  root 0.094289 and a pair; #223 lists only the real root) and B1 q = 0.775 (AP 3: the real root 0.073779 and a pair; #223 lists only the real
  root). Each pair is a root of the shooting determinant at R1 and R2 (`refine`, residual <= 2e-12, R1 against R2 <= 5e-10), and
  the S-B spectral output contains it:

| member | W (Re, Im) | lambda = W^2 |
|---|---|---|
| S m = 0.35 | 0.332574042 +- 0.352725014i | -0.013809 +- 0.234614i |
| S m = 0.4 | 0.257973275 +- 0.288756513i | -0.016830 +- 0.148983i |
| S m = 0.45 | 0.172272583 +- 0.181222500i | -0.003164 +- 0.062439i |
| B1 q = 0.775 | 0.134780682 +- 0.131786846i | +0.000798 +- 0.035525i |

  Cause of the miss in #223: its spectral check keeps eigenvalues with Re lambda > 1e-3 (`LAM_MIN`, 1e-6 in the code) and its complex search
  starts from those; a pair with |Im W| > Re W has Re lambda < 0 and is dropped. The continuation of the pair of S m = 0.3 in m
  (`follow_pair`, R1, residual <= 1e-12) crosses Re lambda = 0 near m = 0.3 and stays a root up to m = 0.45
  (0.3984 + 0.3872i at 0.30, 0.2580 + 0.2888i at 0.40, 0.1723 + 0.1812i at 0.45). The other members without a value in #223's tables are S m = 0.05 (real roots 0.2338 and 0.9691, no #223
  value to compare), S m = 0.15, 0.25, 0.35 (a pair each) and B1 q = 0.765 (a pair, no real root: the two real roots of q = 0.76 have merged).
- **A transition in B1.** Real roots 0.102543 and 0.152211 at q = 0.76, a pair alone at q = 0.765, a real root and a pair at q = 0.77 and 0.775.
  The horizon crosses the throat at q = 0.7594 (x_h = -7e-4 at q = 0.7595); q = 0.78 has p < 0 and no horizon and is not counted.
- **Horizon at rho_h = 0.** B2 q = 0.1 has x_h = 0; it is computed in 2.4 and not counted. No member of the argument-principle runs has
  a horizon at x = 0 (S m = 0.5 and the B2 family are outside them).
- **Spot check on the larger contour** (Re W in [0.03, 4], |Im W| <= 3, R1): S_m0.1: 2 / 2 (raw 2.000, 416 nodes); S_m0.2: 2 / 2 (raw 2.000, 436 nodes); S_m0.45: 3 / 3 (raw 3.000, 1168 nodes)

### 2.3 The merger of the two real roots of S

| method | result |
|---|---|
| real-axis count (240 points of W in [0.4, 0.8], R1), bisection on m | 2 roots -> 0 in m in [0.100195, 0.100391], m* = 0.10029 |
| zeros with Im W > 0.01 on Re [0.2, 1], Im [0.01, 0.8] (AP, R1), bisection | 0 -> 1 in the same bracket, m* = 0.10029 |
| double root (minimum of D over W = 0, R2, Brent in m) | m* = 0.1003101 at W = 0.582102 |

The merger is at **m = 0.1003** (M1, M2 and M3 agree to 1.7e-5; the issue asked 1e-3). The real roots at m = 0.1 are 0.5564 and 0.6081, 3e-4 below
m*: the pair opens as the square root of m - m* with a large coefficient (about 3). The total count on Re [0.2, 1.0] x [-0.8, 0.8] is 2 at all
eleven values m = 0.10, 0.11, ..., 0.20; the real-root count is 2, 0, 0, ..., 0. #223's roots at m = 0.1 (0.55641, 0.608131) and the pair at m = 0.2
(0.506993 +- 0.36810i) are reproduced to 1e-5 and 1e-4. The pair at m = 0.2 is the product of this merger, which sits
just above the m = 0.1 of #223's table.

### 2.4 The weak modes by mapped finite differences

Reference: #223's R2 shooting (10 digits, `bounce_output.txt`), re-shot here (B5: 2.9e-9 to 8.6e-9 relative). The unextrapolated grid values are
shown to give the size of the discretization error; Richardson pairs are (n1, n2) and (n2, n3), n1 = 6241 to 6297 (throat members) or 814 and 847.

| member | x_h | reference W (shooting R2) | FD, unextrapolated n1 / n2 / n3 | Richardson (n1, n2) | Richardson (n2, n3) | relative difference (n2, n3) | note |
|---|---|---|---|---|---|---|---|
| B3_q0.03 | -0.93831 | 0.0015382718 | 0.0015542939 / 0.0015422776 / 0.0015392733 | 0.0015382513 | 0.00153827051 | -8.4e-07 | counted |
| B3_q0.06 | -0.97444 | 0.0062920317 | 0.0063081299 / 0.0062960563 / 0.0062930378 | 0.00629202662 | 0.00629203137 | -5.2e-08 | counted |
| B3_q0.09 | -1.0401 | 0.0146503994 | 0.014666521 / 0.01465443 / 0.014651407 | 0.0146503973 | 0.0146503993 | -8.0e-09 | counted |
| S_m0.6 | 0.66332 | 0.0023933649 | 0.0023989496 / 0.0023947608 / 0.0023937138 | 0.00239336285 | 0.0023933647 | -8.5e-08 | counted |
| B2_q0.1 | 0 | 0.0037625403 | 0.0037630983 / 0.0037626797 / 0.003762575 | 0.00376254019 | 0.00376254008 | -6.0e-08 | horizon at rho_h = 0, not counted |

All five members have exactly one eigenvalue with 3e-4 <= W <= 0.1 on each of the three grids (B4), the pairs of Richardson values agree to
1.3e-5 or better (B2, declared 3e-4), the box K = 30 and 40 agree to 9e-9 or better (B3), and the contour at eta = 0.3 against 0.5 agrees to
7e-7 or better (B6). Below the pole (eta = -0.5) the throat members give the same W to 1e-8 or better (reported, not gated):
there is no logarithmic term at the throat to that accuracy. **B1 holds for the four counted members with 8e-9 to 8.4e-7 (n2, n3) where 1e-3 was
asked; B2 q = 0.1, with its horizon at rho_h = 0, gives 6e-8 and is not counted.** The weak modes of #223's R1 and R2 shooting are
therefore reproduced by a method that shares with it only the background A(x), A'(x), R L_R and the expression of V̂ (`vhat_check`, run after the finite-difference runs: equal to
`Bg.Vhat` to 7.3e-12 at worst over 200 radii in [1e-2, 50] per member). A 5 % change of V̂ (`fd_vhat`) moves W at S m = 0.6 and B3 q = 0.09 by far more than 1e-3.

### 2.5 What this does not show

- Only the rectangles of 1.2: a zero with Re W < 0.03 and |Im W| > 0.1, or with |W| beyond the rectangles, is not excluded. The larger contour is a spot check at
  four members only.
- The pair of S m = 0.45 and the weak real mode at m = 0.4 are counted, but nothing is said about S m in (0.45, 0.5] or about the B2 family.
- The AP count assumes D is analytic in Re W > 0 up to the real positive scaling; the throat continuation is #223's (upper half circle), and the
  finite-difference check at B3 agrees with it above and below the pole.
- The planted case "weak state through a 2/x^2 pole" is not met (P-B3, P-B4).
- Radial modes in the static region only, as #223.

## 3. Reproduce

From this directory, `~/venv/bin/python` (numpy, scipy, sympy, mpmath), `OMP_NUM_THREADS=1`, `nice -n 10`:

```
bounce_complex.py planted_ap; bounce_complex.py planted_fd; bounce_complex.py planted_fd2; bounce_complex.py planted_ellis
bounce_complex.py ap ID --region=C1|C0|C1big --res=both|R1 --out=F.json; bounce_complex.py spectral_count ID --region=C1|C0 --out=F.json
bounce_complex.py ap_report DIR; bounce_complex.py merger [--quick]; bounce_complex.py follow; bounce_complex.py refine ID Re Im
bounce_complex.py fd ID --out=F.json; bounce_complex.py fd_report DIR; bounce_complex.py vhat_check; every command above takes --mutate=NAME
```

Cost on this machine at nice 10 (one process each): `ap` at R1 on C1 1 to 3.5 min, R2 4 to 40 min; C0 about 10 s; `merger` 12 min; `fd` at a throat
member 10 to 15 min (the grids go to 25 000 points), at the other members under 1 min; `planted_ap` 16 min.

## Coordinator's review (#236)

- **Scope.** The branch adds this note, `bounce_complex.py` and its output, and one pointer line at the end of README §7, as
  the task allowed; `bounce.py` is unchanged. The design was saved at 18:09:59 UTC on 2026-12-23, before any run of record.
  The spectral rule for the Y-form and the reduced R2 coverage (A6) were fixed after the first output, and the note says so.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `ap S_m0.4 --region=C1 --res=R1` gives winding 2.0000 at both
  levels in 167 s. Its verdict lines equal the sprite's, including the stored FAIL against #223's roots (2 against 0).
  `planted_ap --part=A1` exits 0 and `--mutate=ap_conj` exits 1. Raw: `I236-negative-mass-sprite1/mac_review`.
- **What the count confirms.** Part A counts the zeros of #223's own shooting determinant (`bounce.py`'s shooting pieces),
  so it confirms that determinant's pairs and finds the ones #223's filter dropped. It does not test the continuation through
  the throat that defines the determinant at wormhole members; #237's evolution of S at m = 0.3 does.
- **#223's table** misses pairs at S m = 0.4, 0.45 and B1 q = 0.775 (and lists no member at 0.15, 0.25, 0.35, 0.765),
  because its filter kept Re λ > 1e-3. This is a discrepancy in #223, recorded by the README pointer, not fixed in its text.
- **Part B.** At S m = 0.6 the static region has no throat (x_h = 0.663), and P-B2 covers that path. At B3 q = 0.03, 0.06
  and 0.09 the weak modes go through the 2/x² pole, the one combination whose planted cases (P-B3, P-B4) fail. Those three rows
  are agreement between two methods that share only the background and V̂, not a method validated by a planted case.
- **Status.** Every count, root and the merger m* = 0.1003 are numerical evidence.
