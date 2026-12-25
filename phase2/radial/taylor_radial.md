# #194: the radial boson-star modes and the phantom family on multishoot and multisolver (Rust, `taylor_radial`)

Status: **numerical evidence**. The crate `taylor_radial/` reproduces what it was asked to reproduce for the canonical star and for
the phantom family up to alpha_c = 3.9, and four declared criteria are **not met** or **not computed** (section 6). Every number
below is in `taylor_radial_output.txt` (run_13_final) or in the raw folder `negative-mass-raw/I194-mac` (README first; last
commit when this note was written: e7336a6). No sentence here claims novelty.

| What | Verdict |
|---|---|
| Planted truth (Poeschl-Teller blocks mixed by a variable-coefficient shear), three lanes | passed: f64 7.4e-15, dd 5.1e-31, qd 4.1e-63 on the roots |
| Canonical scan table (13 rows, lowest sigma^2, M, N) | passed: 39 of 39 tokens equal the stored print |
| Crossing, eps = +1 and eps = -1 | passed: sigma^2 = 0, dN/dw = 0, dM/dw = 0 agree to 1.6e-19 and 1.8e-19. Against the stored table: eps = +1 within 3e-8, **eps = -1 not met** (5.11e-8) |
| Phantom rows alpha_c = 1.10 to 4.017906 (C1) | **not met**: 86 of 105 tokens equal; 10 differ by 1.03 to 1.45 half-units; 9 not computed (rows 4.0, 4.015, 4.017906) |
| The family by multisolver's arclength to 4.017906 (C2) | **not met as worded**: arclength to alpha_c = 2.0 only (Amendment A2) |
| Phantom modes (F) | **not met**: 34 of 38 tokens; 3.5, 3.9 not computed under the star gate, 4.0, 4.015 not computed |
| sigma_0^2 at alpha_0 = 2.0 and 3.0 (Z) | reported to 30 digits with the spread over five variants; the independent multishoot eigenvalue solver is **not done** |

## 1. What it is

- **Crate** `taylor_radial/` (Cargo.toml, Cargo.lock, 17 files in src/, 4145 lines). Rust 1.94.0, multishoot 4.2.0, multisolver 0.2.2,
  multidouble 5.1.0. No change to any of the three libraries was needed; no library PR exists.
- **Driver** `taylor_radial.py` builds the crate, regenerates `src/rgen.rs` (`--gen`), runs the checks, runs one stage of the family
  (`--stage=arc|stepA|stepB|stepC|stepS|arcm`), and runs a control with `--mutate=NAME`. `taylor_radial_gen.py` writes `rgen.rs`.
- **Output** `taylor_radial_output.txt`, produced from `phase2/radial` by

      python taylor_radial.py --arc-log=$RAW/run_09_arc.jsonl,$RAW/run_05_stepA.jsonl,$RAW/run_10_stepB.jsonl,$RAW/run_07_stepC.jsonl \
          --supp-log=$RAW/run_11_stepS.jsonl            # RAW=../../../negative-mass-raw/I194-mac

  The stage logs are the runs of record. Without `--arc-log` the driver runs every stage itself, each child capped at 3600 s of wall
  time (about 1 h of stages and 25 min of checks). A stage alone: `python taylor_radial.py --stage=arc --tag=NAME`. The driver exits
  1 when a check fails; run_13_final: 17 passed, 4 failed, 1 skipped.
- **Machine and timing.** Apple M5, 10 cores, 32 GB, macOS; `RAYON_NUM_THREADS=2`, `nice -n 10`, one process at a time; other users'
  jobs were running (load averages 2 to 11, listed). From the `.err` and `.load` files of the raw folder:

| run | rc | wall s | CPU s | peak RSS MB | load at start / end |
|---|---|---|---|---|---|
| run_04_arc (arclength to 2.0, 4 scans) | 0 | 286 | 444 | 501 | 2.7 3.2 4.5 / 2.5 3.0 4.1 |
| run_09_arc (the same with the qd variant) | 0 | 522 | 769 | 437 | 11.0 6.0 4.2 / 4.0 5.5 5.0 |
| run_05_stepA (rows 2.1 to 4.017906, stalls) | 1 | 1189 | 2134 | 598 | 2.1 2.9 3.9 / 2.5 2.9 3.5 |
| run_06_stepB (scans 2.5, 3.0) | 0 | 229 | 374 | 877 | 2.5 2.9 3.5 / 3.3 3.3 3.5 |
| run_07_stepC (rows 3.5, 3.9) | 0 | 669 | 1211 | 352 | 3.3 3.3 3.5 / 3.3 3.7 3.7 |
| run_11_stepS (supplement) | 0 | 779 | 1372 | 290 | 3.5 4.3 4.5 / 4.1 4.2 4.4 |
| run_13_final (the driver) | 1 | 1470 | 1705 | 147 | 2.6 3.2 3.6 / 3.4 3.0 3.0 |

  A star by BVP takes 2.6 s in dd, a D evaluation 0.07 s (dd, omega = 0.94) and 4.4 s in qd (order 30, omega_0, R about 2200);
  S3's qd shooting takes about 300 s per star.

## 2. Method

- **Star.** (P, u, m, Z) = (phi_0^2, phi_0'/phi_0, m, alpha^-2) by multishoot's boundary-value layout (`Equations`, `Shooting`,
  `plan_segments`, `newton`), with the exact regular start at r_s = 1e-8 (leading-order series, error O(r_s^5)). Two layouts:
  k = sqrt(1 - w^2) global with a pin row (the canonical family, the crossing), and alpha_c global with k a constant field (the family in
  alpha_c; this is what `in_global` hands to multisolver). Outward segments at most 2.5/k, tail segments at most 10/k, r_t = r_cut + 40/k
  with r_cut where P falls to 1e-44; right end: u = -k - 1/r_t, Z = 1/(1 - 2m_R/r_t), k' = 0. Newton to a scaled residual 1e-28 with
  iterate scaling (`Scaling::Iterates`; without it Newton stalled at 2e-24 on tail unknowns of size 1e-70). The model is lambda = 10240,
  mu = lambda^2/4.8, with pi, lambda and mu as double-doubles in every lane (one model in all lanes).
- **J.** `rgen.rs` is the syntax-tree translation of `radial_rhs_generated.py` (J0 + sigma^2 J1 for y = (A, A', G~, chi)), written by
  `taylor_radial_gen.py`. **The symbolic source is shared with `radial_modes.py`; it is not independent.** J is stored as Taylor tables
  along the star's steps, order 30.
- **D(sigma^2).** The regular 2-plane (from r_s outward to r_m) and the decaying 2-plane (from r_far inward to r_m) are
  orthonormalized after every step (Gram-Schmidt, positive diagonal, twice); D = det of the two planes at r_m. The decaying plane
  starts from the spectral projector of the frozen matrix (matrix sign function in the lane): an arbitrary start plane gave a
  spurious sign change of D that moved with R (Amendment A1.1). r_far = r_m + 40/kappa_min (dd; f64 19, qd 74).
- **Lanes.** f64, double-double (the default), quad-double (the check lane); the J table carries 30 coefficients in every lane, so the
  qd integrator runs at order 30 on a table that is itself dd-accurate: **the qd lane of D is a lane check of the integrator, not a
  qd star.** Roots: sign changes on the declared grid, Illinois to 1e-9, secant polish.
- **Continuation.** `arclength::continuation` on the alpha_c-pinned layout, chunks of 10 points; after each chunk the star at its end
  is solved again on a fresh layout (new nodes and Taylor plan). Rows at the stated alpha_c by Newton from the nearest path point.

## 3. Where multishoot and multisolver fit, and where they do not

| Part | Used | Note |
|---|---|---|
| The star (both layouts) | multishoot `Equations`, `Shooting`, `newton`, `in_global` | S2: its recursion equals the crate's own `Num`-lane recursion to the 1e-28 bar |
| The family in alpha_c | multisolver `arclength::start`, `continuation` | to alpha_c = 2.0 through the omega-fold; 210 points, 2 refused steps |
| The omega-fold | multisolver detection (sign change of t_k) | `locate_fold` **did not converge** on the k-pinned family (section 6) |
| D(sigma^2) | neither | the planes need an orthonormalization between steps and the layout has no place for it (#186's finding) |
| An independent eigenvalue solver with sigma^2 global | not built | **NOT DONE** |

Nothing is wrong with the libraries that I could show. `par = false` in my own `exact_f` made the corrector serial: with `par = true`
(multishoot documents that the result does not depend on it) one chunk of 10 points gives 7 identical JSON lines, residual norms and 30-digit
rows included (dev_06, dev_07), and took 12.9 s instead of 16.5 s (one measurement, load 8 to 11).

## 4. Planted truth first, through the same code

Two Poeschl-Teller blocks (lambda = 18/5, b = 4, c = 2 and lambda = 27/10, b = 3, c = 1) mixed by a variable-coefficient shear
S = (I + g1 e12)(I + g2 e21), g1 = (2/5)/(1 + (r/8)^2), g2 = 3/10 + r/20; exact s = (b - (lambda - n)^2)/c for odd n: -1.38, 0.11, 1.82.

| Check | f64 | dd | qd | limit (f64, dd, qd) |
|---|---|---|---|---|
| P1 roots, worst relative, 3 of 3 found | 7.44e-15 | 5.14e-31 | 4.08e-63 | 1e-10, 1e-24, 1e-50 |
| P2 D against mpmath (Legendre) at 5 non-eigenvalues | 1.93e-15 | 1.07e-31 | 6.13e-61 | 1e-9, 1e-24, 1e-48 |
| P3 planted extremum (degree 8) | | 6.68e-51 | | 1e-14 |

The orientation of the start plane (the sign of det C) is constant on the grid in every lane (P1 prints it).

## 5. Results

### 5.1 Checks of the star and J

| Check | Result |
|---|---|
| G1, J against `radial_rhs_generated.py` in mpmath at 70 digits, exact rationals, 12 points | 1.61e-30 over 144 entries (limit 1e-24) |
| G2, the table's shifted jets against the direct series, orders 0 to 11, 8 radii | 6.84e-22 (limit 1e-20) |
| S1, the star against `solve_star` (scipy, tol 1e-9) at 10 radii, alpha, a, phi_0, u | 4.15e-8 (eps = +1, w = 0.75), 4.10e-8 (eps = -1, w = 0.7603); limit 1e-7. This is scipy's boundary condition at r_0, not the crate |
| S2, multishoot's recursion against the crate's own | passed (1e-28) |
| S3, the dd boundary-value star against the qd Taylor shooting (alpha = 1 at r = 60, tol 1e-62): P_c, Z_c, M | 3.0e-33, 4.8e-32, 9.2e-32 (eps = +1); 3.5e-32, 4.4e-32, 5.2e-32 (eps = -1); limit 1e-26. **Not a qd boundary-value solution** |
| S4, largest scaled Newton residual of the 13 stars of the window | 6.6e-30 (limit 1e-28) |
| S5, first law dM = eps w dN, 13 stars at spacing 1e-4 at w = 0.93, degree 12 | 1.55e-27 (limit 1e-18) |

### 5.2 The canonical scan table (check A)

All 39 tokens equal the stored print; the largest distance from a token is 0.988 half-units of its last digit (limit 1). Lowest sigma^2:

| w | 0.90 | 0.91 | 0.92 | 0.925 | 0.93 | 0.935 | 0.94 | 0.95 | 0.96 |
|---|---|---|---|---|---|---|---|---|---|
| sigma^2 (4 digits) | +9.462e-3 | +6.205e-3 | +2.376e-3 | +3.448e-4 | -1.685e-3 | -3.638e-3 | -5.431e-3 | -8.177e-3 | -9.236e-3 |

No sign change of D on the grid at w = 0.75, 0.80, 0.85, 0.88. At w = 0.94: sigma^2 = -5.43147383546923512697530554200e-3 (dd).
The stored full-precision values differ by 8.6e-12 there and by 2.1e-7 at w = 0.90 (scipy's error; reported, not judged).

### 5.3 The crossing (X1), by the secant method on D(0; w) and the extremum of the interpolating polynomial of N(w), M(w)

| eps | sigma^2 = 0 | dN/dw = 0 | dM/dw = 0 | the three agree to |
|---|---|---|---|---|
| +1 | 0.9258444557595977278577 | 0.9258444557595977280211 | 0.9258444557595977280332 | 1.6e-19, 1.2e-20 |
| -1 | 0.9289084310581665250429 | 0.9289084310581665252239 | 0.928908431058166525237 | 1.8e-19, 1.3e-20 |

The tolerance set before the run was 1e-12 on both differences: met by seven orders. Error bars, named: **E1** is a spread over the fit window
and degree, not an enclosure: 1.7e-19 (eps = +1), 1.9e-19 (eps = -1). **E3**, the shift of omega_0 under R x 1.5 and under order 24 at tol 1e-22:
1.1e-31 and 7.8e-28 (+1), 5.8e-32 and 6.4e-24 (-1). **E2**, omega_0 with D in qd on the same dd star: 2.5e-27 (+1), 1.1e-28 (-1); omega_N and omega_M in
qd would need a qd star at every omega: not done.

Against the stored table (0.92584444, 0.92584446, 0.92584446 and 0.92890846, 0.92890838, 0.92890838), within 3e-8 each:

| eps | sigma^2 = 0 off by | dN/dw = 0 off by | dM/dw = 0 off by | verdict |
|---|---|---|---|---|
| +1 | 1.58e-8 | 4.24e-9 | 4.24e-9 | met |
| -1 | 2.89e-8 | **5.11e-8** | **5.11e-8** | **not met** |

The stored values are polynomial fits to 17 stars at boundary-value tolerance 1e-9, so the 5.1e-8 is the stored fit's error. The criterion is not reworded.

### 5.4 The phantom family (check C1; stored rows are boundary-value solutions at 1e-8)

13 rows at alpha_c <= 2.0 (arclength path, 210 points, 2 refused steps; the path reaches 2.0184) and 19 distinct rows 2.1 to 3.9 by Newton stepping
in alpha_c (A2). **Rows 4.0, 4.015 and 4.017906: not computed.** The ten tokens that are not equal to the stored token:

| alpha_c | quantity | stored | crate (to the stored digits) | crate (16 digits) | half-units | relative |
|---|---|---|---|---|---|---|
| 2.0 | N | 120.14873 | 120.14872 | 120.1487245048392 | 1.10 | 4.6e-8 |
| 2.1 | N | 141.36645 | 141.36644 | 141.3664447506266 | 1.05 | 3.7e-8 |
| 2.3 | omega | 0.62757001 | 0.62757000 | 0.627570004505126 | 1.10 | 8.8e-9 |
| 2.4 | N | 213.38902 | 213.38901 | 213.3890127494153 | 1.45 | 3.4e-8 |
| 2.4 | M | -116.14250 | -116.14249 | -116.142494219367 | 1.16 | 5.0e-8 |
| 2.8 | omega | 0.73465189 | 0.73465188 | 0.734651884514128 | 1.10 | 7.5e-9 |
| 2.8 | N | 328.15125 | 328.15124 | 328.1512430989620 | 1.38 | 2.1e-8 |
| 3.5 | N | 578.11028 | 578.11027 | 578.1102733974376 | 1.32 | 1.1e-8 |
| 3.9 | omega | 0.97410304 | 0.97410303 | 0.974103033967024 | 1.21 | 6.2e-9 |
| 3.9 | N | 748.13401 | 748.13400 | 748.1340048394089 | 1.03 | 6.9e-9 |

All other 76 computed tokens are equal. The criterion is "each equal to the stored token": **not met** for these ten, each by 1.03 to 1.45 half-units of its last printed digit, and
for the nine tokens of the three rows not computed. The declared information tier (relative 2e-8) is exceeded by five tokens (N at 2.0, 2.1, 2.4, 2.8, M at 2.4).
max |2m/r| and r_s are printed beside every row in the output.

**The stall.** Newton in alpha_c with halving (first step 0.01, at most 0.05, x1.3 after a success, halved after a refusal; a step is taken when the scaled
residual is <= 1e-24 and |d ln k| <= 0.25) stalled at **alpha_c = 3.9935489** (target 4.0; k = 0.1038, omega = 0.99460): the residual stays at 2e-6 to 8e-6 for every step
down to 1e-7, with a first iterate of 1.5. The stored family is smooth there (no turning point in alpha_c). The rule of the ruling was applied: stop, report, no other method.
362 solves, 106 refused (run_05_stepA). The accepted rows' scaled residuals are not a clean function of alpha_c (2.2e-27 at 3.0, 1.5e-29 to 3.9e-29 at 3.1 to 3.4), and rise from 6.6e-29 at 3.5 through 2.7e-28, 1.3e-27, 5.5e-27 to 7.3e-27 at 3.9.

### 5.5 The omega-fold

multisolver's arclength in k detects the fold (a sign change of t_k between k = 0.9064748256 and 0.9064748213, 160 path points); the family in alpha_c crosses it in
chunk 4 (alpha_c 1.1443 to 1.1834; the path minimum of omega is 0.42226152 at alpha_c 1.17311, a path point). `locate_fold` **did not converge** at s = 1.2877e-2 (not located; Amendment A1.7). The
polynomial of omega(alpha_c): **omega_min = 0.42225985865266326181 at alpha_c = 1.1718557760503** (window 1.6e-2, degree 8; spread to the 3e-2 window, degree 10: 4.3e-18 in omega_min,
1.4e-14 in alpha_c, a spread over fit choices, not an enclosure). Stored: omega_min = 0.42226 at alpha_0 = 1.172 (a fit in `phantom_checks.py` C4).

### 5.6 Phantom modes (F) and sigma_0^2 (Z)

Roots of D on [-0.2, (1 - w)^2) (declared grid and a 4 x denser one: the same roots); the stored tables list at most three roots, the crate finds more where noted.

| alpha_0 | omega | (1 - w)^2 | roots (5 digits) | further roots (10 digits) | verdict |
|---|---|---|---|---|---|
| 1.10 | 0.431253 | 3.235e-1 | 3.5940e-2, 1.4917e-1 | | equal |
| 1.20 | 0.422999 | 3.329e-1 | 1.9926e-2, 7.6515e-2, 1.7287e-1 | 0.3096768717 | equal |
| 1.50 | 0.465340 | 2.859e-1 | 1.2704e-2, 4.2725e-2, 9.3272e-2 | 0.1647328544, 0.2573865297 | equal |
| 2.00 | 0.564546 | 1.896e-1 | 1.2843e-2, 3.7466e-2, 7.8791e-2 | 0.1369650961 | equal |
| 2.50 | 0.670180 | 1.088e-1 | 1.5289e-2, 4.0335e-2, 8.2368e-2 | | equal |
| 3.00 | 0.777898 | 4.933e-2 | 1.8685e-2, 4.5649e-2 | | equal |
| 3.50, 3.90 | | | | | **not computed** under A1.8's gate (the star's residual 1.02e-28 and 7.6e-27 against 1e-28) |
| 4.00, 4.015 | | | | | **not computed** (the stall above) |

F: 34 of 38 tokens. **Supplementary run, outside A1.8's gate (Amendment A3), no verdict:** on the stars as Newton converged them, D has no sign change on the grid or on the 4 x denser grid at 3.5 (star
residual 1.0e-28) and at 3.9 (7.6e-27). F stays not computed there.

**sigma_0^2, the lowest root, in dd** (E3 variants: R x 1.5, order 24 at tol 1e-22, layout dmax 6, f64 lane, and E2: D in qd on the same dd star; relative differences from the dd value):

| alpha_0 | sigma_0^2 | R x 1.5 | order 24, 1e-22 | layout dmax 6 | f64 lane | qd lane (E2) |
|---|---|---|---|---|---|---|
| 2.0 | 1.28430640508399647929969563322e-2 | 0 | 4.2e-24 | 6.2e-28 | 8.4e-15 | 5.9e-30 |
| 3.0 | 1.86850874779842754263187486000e-2 | 0 | 1.4e-25 | 8.0e-29 | 2.0e-14 | 1.1e-28 |

These are spreads over choices of the method, not rigorous enclosures. The qd lane agrees to 1e-28 or better (limit 1e-20), which is the dd star's accuracy: the star itself is not in qd. The stored double values
(1.284306405866834e-2 and 1.868508754613376e-2) are off by -6.1e-10 and -3.6e-9. `phantom_fd.py`'s extrapolated finite-difference values were 6.0e-3 and 1.04e-2 away from the crate's values.
The third declared error bar, the independent multishoot eigenvalue solver, is **NOT DONE**.

## 6. Not met, not computed, not done

| Item | Status | Why, with the numbers |
|---|---|---|
| X1b, eps = -1, stored dN/dw = 0 and dM/dw = 0 | not met | off by 5.11e-8 against 3e-8: the stored 17-star fits' error |
| C1, rows against the stored tokens | not met | 10 tokens differ by 1.03 to 1.45 half-units (table 5.4); the stored rows are 1e-8 boundary-value solutions |
| C1, rows 4.0, 4.015, 4.017906 | not computed | stall at alpha_c = 3.9935489, k = 0.1038 |
| C2, the arclength continuation to 4.017906 as worded | not met | arclength to 2.0184 only: the cost, 1370 points to 3.736 (dev_02: 2168 s), 3.0 s per point under load (dev_05); the projection to 4.017906 is 1900 to 3600 points, 0.9 to 3 h; run_03 was stopped at 2 h 29 min |
| F at 3.5, 3.9 | not computed | A1.8's gate (Newton to 1e-28): the stars reached 1.02e-28 and 7.6e-27 |
| F at 4.0, 4.015 | not computed | the stall |
| `locate_fold` on the k-pinned family | not located | the corrector did not converge at s = 1.2877e-2, tolerance 1e-23 (A1.7); the fold is detected and omega_min is from the polynomial |
| E2 for omega_N, omega_M, and a qd boundary-value star | not done | needs a qd star at every omega (the table carries 30 coefficients; S3 compares one star by shooting) |
| The independent multishoot eigenvalue solver (sigma^2 the global) | **NOT DONE** | not built |

**Where the work went wrong, so that it is not repeated:** run_03 asked for one arclength run to 4.017906 under a 45 to 60 min estimate that ignored dev_02's 37 min to 3.736; the driver held the child's
output in a pipe (nothing visible for 2 h 29 min) and its timeout was 3 h. G1 ran at 4 points where the README says 12 (run_08), and `:g` formatting turned the target 4.017906 into 4.01791.
My step test also required Newton's own flag (tolerance 1e-28) beyond A2's residual 1e-24 (dev_09). All four are fixed in the code and noted in the raw README.

## 7. Hypotheses, untested (no run spent on them)

1. **The arclength step length.** The step stays near 1e-3 in alpha_c per point (d ln k per point 6e-4 on the weak side, 1.6e-3 at k = 0.35). The scaled step norm
   (`Scaling::Iterates`, needed so that Newton sees the tail unknowns of size 1e-44 and below) may let the tail, ln P about -2kr over 44 decades, set the step. Not tested.
   2026-12-25: tested in section 13 (#235) and not supported; the step cap `ds_max` binds instead.
2. **The floor at k < 0.104.** The layout's outer radius R = r_t against the decay length 1/k = 9.6 at the stall, or the accuracy of the tail condition u = -k - 1/r_t (no O(1/r^2)
   or gravitational correction) at that radius. r_t of the rows is 377.5 (alpha_c = 3.7, k = 0.367), 425.0 (3.8, 0.305), 514 to 516 (3.9, 0.226); the same layout rule
   (r_cut = r_x + ln(P(r_x)/1e-44)/(2k), r_t = r_cut + 40/k) extrapolated from these three rows gives R of about 930 to 980 at the stall (an extrapolation, not a measurement), against
   R = 1919 at k = 0.0109 in `phantom_follow.py`. The rows' residuals rise from 6.6e-29 at 3.5 to 7.3e-27 at 3.9, and the first iterate is 1.5 at a step of 1e-7, so the layout rebuilt from the previous star's
   profile does not reproduce it at this k. `RESULTS.md` section 7 says the old solver's stop near omega = 1 is a limit of the boundary condition, not of the star; the crate neither confirms nor refutes this.

## 8. What `RESULTS.md` should now say

- **Section 3, the crossing (lines 83 to 91 and 158 to 166).** For eps = +1: omega_0 = 0.92584445575959772786, omega_N = 0.92584445575959772802, omega_M = 0.92584445575959772803, equal to
  1.6e-19 (E1 spread 1.7e-19); the stored fits were off by 1.6e-8, 4.2e-9, 4.2e-9, so "coincides to 2e-8" describes the stored fits, not the star. For eps = -1: 0.92890843105816652504,
  ...52522, ...52524, equal to 1.8e-19; the stored dN/dw = 0 and dM/dw = 0 (0.92890838) are off by 5.1e-8, so "coincides to 8e-8" is the stored fit's error.
- **Section 3, w = 0.94 (line 104).** The crate gives sigma^2 = -5.43147383546923512697530554200e-3, equal to every stored digit; the finite-difference value -5.449e-3 is off by 3.2e-3 relative:
  the finite-difference discretization, not the root.
- **Section 7, sigma_0^2.** At alpha_0 = 2.0 and 3.0: 1.28430640508399647929969563322e-2 and 1.86850874779842754263187486000e-2. The stored doubles are off by 6.1e-10 and 3.6e-9; the
  finite-difference extrapolations were 6.0e-3 and 1.04e-2 away. A sentence saying that the FD check confirms the root to a few percent should go.
- **Section 7, the table and the stop.** The stored rows are reproduced to 9e-9 in omega and 5e-8 in N and M (10 of 105 tokens differ in the last digit); rows 4.0, 4.015, 4.017906 and the scans at
  3.5 to 4.015 were not reproduced (the crate stalls at alpha_c = 3.9935489). The statement about the boundary condition at omega = 1 stands as the stored solver's, with the crate's stall as an
  open, different observation (hypothesis 2). The "none at alpha_0 >= 3.5" is consistent with the supplementary scans at 3.5 and 3.9 (outside the gate), not confirmed by a verdict.
- **Section 6, caveats.** The stored root lists are capped at three: the crate finds a fourth root at alpha_0 = 1.20 (0.3097), 1.50 (0.1647, 0.2574) and 2.00 (0.1370).
  The stored omega_min = 0.42226358 at alpha_0 = 1.172 is a fit: the polynomial of the crate's family gives 0.42225985865266326181 at alpha_c = 1.1718557760503.

## 9. Controls (`--mutate=NAME`; targets from development runs, Amendment A4 of the raw README)

Each control fired or stayed silent on its declared checks in the runs of record (`run_ctl_*`, `run_ctlf_*`), as in the development runs. Silent is a result.
`Cs` and `Fs` are C1 and F restricted to alpha_c <= 1.30 and alpha_0 = 1.10, on the stage `arcm` run under the mutation (the unmutated `arcm` passes both).

| control | fires on | silent on |
|---|---|---|
| `jsign` (a J entry's sign) | A, X1a, Fs | G1 (the entry is flipped in the table, not in `jeval`'s series), Cs |
| `jomega` (omega in J off by 1e-6) | A, X1a, Fs | Cs |
| `jmu` (mu in J times 1 + 1e-6) | X1a | |
| `eps` (eps = +1 in the phantom star) | S1, S5, Cs, Fs (the arclength stage never reaches 1.10: stopped at its 600 s cap) | S4 |
| `noqr` (no orthonormalization), f64 lane | P1, P2, A | the dd and qd lanes never finish (1800 s cap) |
| `lowsum` (Taylor sum cut at order 8), f64 lane | P1, P2 | G2, A |
| `shortR` (R - r_m = 3/kappa), qd lane | P1 | Cs, Fs (the scan at 1.10); Z at 2.0 and 3.0 was not run under it |
| `start` (wrong leading term of chi) | | A, X1a, X1b (eps = +1) |
| `plant_sign` | P1, P2 | |
| `fit_deg` (degree 3) | P3, X1a | X1b (eps = +1) |
| `tailk` (u(R) = -k + 1/R) | | S1, S4, S5, Cs, Fs (silent by construction: the star does not feel its far condition; replaced by `znorm`) |
| `znorm` (Z(R) = 1) | S1, S5, Cs, Fs | S4 |
| `nonewton` (one Newton step) | Cs, Fs | S4, S5 |
| `arcfold` (tangent flipped at the first point) | Cs, Fs | |
| `arbstart` (arbitrary decaying plane) | A (374.6 half-units at the worst token) | |
| `start_term` (wrong leading coefficient of u) | | S1, S2, A |
| `shift_off`, `wide_table` (table shift, step width) | G2, A | |
| `recip_dd` (reciprocals in dd inside qd), qd lane | P1 (1.14e-33 against 1e-50) | |

X1b for eps = -1 fails unmutated, so it is not read as an effect. 16 of the 19 controls fire on at least one check; `start`, `tailk` and `start_term` are silent on everything declared for them.

## 10. Recommended tasks

| Title | What | Why | Failable acceptance | Depends on |
|---|---|---|---|---|
| Phantom endpoint: the star solver at k < 0.104 | Diagnose the stall at alpha_c = 3.9935489 (outer radius, tail condition, residual floor) with a star checkpoint (dump and restart) so that an experiment starts at 3.9; then rows 4.0, 4.015, 4.017906 and the scans at 3.5 to 4.015 | The three end rows and the scans test the far boundary | rows 4.0, 4.015, 4.017906 equal the stored tokens or differ by a stated 1e-8 bound; the scans at 3.5 to 4.015 under a gate declared before the run show no sign change | this crate |
| A star gate that scales with the star | Replace "Newton to 1e-28" by a gate that holds for stars with k < 0.4 (the rows' residuals rise from 6.6e-29 at 3.5 to 7.3e-27 at 3.9), or a change of unknown (ln P) | F at 3.5 and 3.9 is not computed only because of the gate | scans at 3.5 and 3.9 inside the declared gate | this crate |
| Independent eigenvalue solver on multishoot | sigma^2 the global, the mode normalized by an extra row, on the layout | the third error bar of Z; shares J and the star, none of the planes, matching or root grid | sigma_0^2 at 2.0 and 3.0 equal the crate's to 1e-18 | this crate |
| A qd boundary-value star | the star BVP in the Quad lane (4-part data) and the J table at order 56 | E2 for omega_N, omega_M; S3 compares one shot | omega_N, omega_M dd against qd within 1e-20 | this crate |
| The step-length hypothesis | Run the arclength with the tail unknowns excluded from the step norm (or with ln P as the unknown) | cost of the family: 3.0 s per point and about 1e-3 in alpha_c per point | points to alpha_c = 3.7 fewer than 1370 at the same tolerances, rows unchanged | this crate |
| `RESULTS.md` sections 3, 6, 7 | the edits of section 8 | the stored statements of "2e-8" and "a few percent" are the stored solvers' errors | each quoted number is in `taylor_radial_output.txt` | this note |

## Files

`taylor_radial/` (crate), `taylor_radial.py` (driver), `taylor_radial_gen.py` (J generator), `taylor_radial_output.txt` (run_13_final), this note. Raw logs, stage logs
(`*.jsonl`), the amendments A1 to A4 and the index of runs: `negative-mass-raw/I194-mac/README.md`.

## Coordinator's review

Review of branch `wip/i194-radial-crate` at 2ed755e and raw `I194-mac` at e7336a6, recorded in negative-mass-raw
`I194-mac-review` (criteria 849e2b7; amendments A1 and A2 before runs 2 and 3). On the Mac, nice 10.

- **Scope.** The branch adds the crate, the driver, the generator, the output and this note under `phase2/radial/`, nothing
  else. No library change.
- **Rerun.** `taylor_radial.py` over the stage logs of record (run_13_final) gives rc 1 with 17 passed, 4 failed and 1
  skipped. **All 820 lines equal `taylor_radial_output.txt`** once wall times and loads are removed.
- **Independent check** (`ind194.py` in the raw folder). The coordinator's own shooting code, in float64 with DOP853 and a
  numba right-hand side, shares only the field equations of `boson_star.py`'s docstring.
  - **The crossing.** Over a ±4 % window (K1) its dM/dω = 0 lay 4.7e-9 above the crate's at both signs of ε. K1 is not met:
    the cause was the window's fifth-order content. Over ±0.5 % (K1b) at rtol 1e-11 it gives 0.9258444559483 and
    0.9289084310226, **+1.9e-10 and −3.6e-11 from the crate**.
  - K1b is not met as worded, because its two tolerances differ by about 2e-9: the narrow window amplifies the rtol 1e-10
    error. So the crate's crossing is confirmed to 2e-10, and the stored fits' 4.2e-9 and 5.1e-8 are the stored fits' errors.
  - **The first law.** dM = εω dN along the canonical family holds to 1.3e-12 at ω = 0.95 (K0). The points at ω = 0.90
    and for ε = −1 were not computed before the 2 h stop, so K0 is not met as worded.
  - **Not computed.** The strong-field phantom rows, thin-walled stars of radius 80 to 170, cannot be held by shooting
    from the centre in float64 (A1). So C1's ten last-digit differences are not arbitrated by the review. The crate's own
    S3 check, dd BVP against qd shooting at 9e-32, is the evidence for the crate there.
- **Applied.**
  - RESULTS.md carries updates from #194: the crossings, ω = 0.94, σ₀² at α₀ = 2.0 and 3.0, ω_min, the fourth roots, and
    the rows and the stall.
  - Paper II quotes the crossings as 0.9258444558 and 0.9289084311, coinciding with the extrema to 2×10⁻¹⁹, and names
    this code in its method.
  - The note's proposal to delete RESULTS.md's sentence on the finite-difference check was not taken. The sentence
    describes what that check can show, and it stays beside the crate's values.
- **Follow-ups.**
  - #233: the end of the phantom family, the stall and the star gate (tasks 1 and 2).
  - #234: an eigenvalue solver independent of the planes, and a qd star (tasks 3 and 4).
  - #235: the arclength step norm (task 5).

## 11. The end of the family (#233)

Design, fixed before the runs of record (raw `I233-dh610`, machine dh610-fedora, the crate's first run on Linux). Nothing
below is a result; section 11.10 is filled after the runs. Status words follow AGENTS.md. Commands run from
`phase2/radial/taylor_radial/` after `cargo build --release -j 2`, as `target/release/taylor_radial <command> key=value ...`.

### 11.1 What the code says about the stall (a hypothesis, to be measured by E0)

The layout rule (`nodes_from_profile`) extrapolates P from r_x (P = 1e-9 P_c) to 1e-44 with the global k:
r_cut = r_x + ln(P(r_x)/1e-44) / 2k and r_t = r_cut + 40/k. With M < 0 the exterior has f = 1 - 2M/r > 1, so the local decay
is kappa(r)^2 = (f - omega^2)/f^2 = 0.18 to 0.25 (kappa = 0.43 to 0.50) while k falls to 0.01. The rule overshoots: the
true P at r_t is far below 1e-44. A rough estimate (P_c = 0.1, r_x from the stored r_s, M from the stored rows; it
reproduces the crate's r_t at 3.5 (328 against 327.62) and 3.9 (525 against 515.88)):

| alpha_c | k | r_t by the rule | ln P(r_t), estimate | P(r_t) |
|---|---|---|---|---|
| 3.5 | 0.462 | 328 | -171 | 1e-74 |
| 3.9 | 0.226 | 525 | -319 | 1e-139 |
| 3.9935 (the stall) | 0.104 | 942 | -712 | 1e-309 |
| 4.0 | 0.0892 | 1067 | -836 | 1e-363 |
| 4.015 | 0.0373 | 2301 | -2048 | 1e-889 |
| 4.017906 | 0.0109 | 7450 | -6210 | 1e-2697 |

The f64 range ends at 2.2e-308 (ln P = -708.4), and double-double's low word is denormal for P below 1e-292. So the stall
sits where P(r_t) leaves the range of the number system, and rows 4.0, 4.015 and 4.017906 cannot be held by this layout
in any lane. The first iterate 1.5 at every step size, and residual floors that jump with the step (6e-6, 3.9e-23, 3.1e-5 at
h = 1.8e-6, 9e-7), are what relative errors of O(1) in denormal components would give. The rising floors at 3.5 to 3.9
(6.6e-29 to 7.3e-27) are a separate effect, H-F below (tail segments up to 10/k long, so a shooting segment may amplify roundoff by
exp(kappa L)); the estimate is of order only, E0 measures it. (11.10 corrects the first iterate: it is not 1.5.)

Candidates, one per experiment: H-U (P underflows at r_t: the layout), H-T (the right condition u = -k - 1/r_t is far from
the local decay, u = -0.5 at r_t = 942), H-R (the outer radius itself), H-F (a residual floor from segment length, not from
the range of P).

### 11.2 The checkpoint

`ckpt.rs`: a star's `StarInfo` as text, every float as the hex of its bits (a double-double as two words):
cfg (eps, rs, dmax, kt, plan_tol, p_tail, x_ratio, tail, layout, cut_back), k, omega, pc, zc, alpha_c, mass, r_t, nodes, fnorm,
converged, and every Taylor step (lo, hi, x0 and 4 x 67 coefficients, KMAX + 1 per series). `step ... ckpt=DIR` writes `DIR/ckpt_<alpha_c>.txt` at
each target row and `DIR/last.ckpt` at each accepted step (written to a temporary file and renamed). `step ... restart=FILE`
starts the stepping from a checkpoint instead of the weak-field ladder. Controls:

- K1: `ckpt_check` solves a star (alpha_c = 1.5, from the ladder), writes the checkpoint, reads it, writes it again. Pass: every
  field of the read star equals the original bit for bit, the two files are byte-equal, and a solve at alpha_c = 1.55 from the
  read star and from the original give omega, N, M with equal bits. Mutation `ckpt_lo` (the writer drops the low words) must fail it.
- K2: the stored row 3.9: the crate re-solves alpha_c = 3.9 from `ckpt_3.9.txt` (written by the base run) and its omega, N, M are
  compared with `phantom_family.txt` by the bound of 11.6. Fails if the restart does not reproduce the row.

### 11.3 Experiments on the stall

All start from checkpoints of the base run (run_01: `stepA` as in #194, with `ckpt=`; it must stall at 3.9935489 on Linux
too, or the first Linux difference is reported). Each run changes one thing.

| Run | From | Change | Prediction under H-U | Refuted (H-U) if |
|---|---|---|---|---|
| E0 `diag` | `last.ckpt`, `ckpt_3.9.txt` | none; prints per node P (hi word), ln P, the local decay -u - 1/r, the row scale, the count of nodes with P < 1e-250, < 1e-292, < 2.2e-308 | at `last.ckpt` ln P(r_t) < -690 and at 3.9 ln P(r_t) > -400; the row scale of the last block is 2^(+1000) or inf | at `last.ckpt` P(r_t) > 1e-250 |
| E1 outer radius | `last.ckpt` | `layout=1`: r_cut where the profile's own P < 1e-44, r_t = r_cut + 40/kappa(r_cut), segments capped at 10/kappa(r_cut) | the first iterate falls below 1e-2, a step of h = 1e-4 converges to <= 1e-24, and the stepping passes 3.9935489 | the floor at h = 1e-7 stays above 1e-6 |
| E2 tail condition | `last.ckpt` | `tailbc=1` (the local decay and its O(1/r), O(1/r^2) terms, 11.4), layout of the base run | the stall is unchanged: floor at h = 1e-7 above 1e-6, first iterate 1.5 | the stall lifts |
| E3 floor against the range | `ckpt_3.9.txt` | the tail of 40/k grown in steps of 20/k to 280/k (arm a) and 340/k (arm b), each solve from the one before, arm a: rule of the base run; arm b: `layout=1` segments | the floor stays <= 1e-24 until ln P(r_t) < -690 and then jumps above 1e-6 with a first iterate near 1.5, in both arms at the same ln P(r_t) (+-30) | arm b passes ln P(r_t) = -709 with a floor <= 1e-24 (then the cause is segment length, H-F), or the jump is not at the same ln P(r_t) |

If E1 lifts the stall and E2 does not, the cause is named H-U (the layout) and the fix is `layout=1`. If E3 arm b passes,
the cause is H-F. `ln P` as the unknown is not taken unless `layout=1` fails before 4.017906 with P(r_t) in range;
if the cause is H-U it is worth stating for #235: the unknown vector of the arclength spans 1e-79 to 1 with `layout=1`, and
1e-2697 to 1 with the base rule, so the base rule needs ln P at any step norm.

The range in E3: ln P(r_t) falls by 2 for each unit of tail (in 1/k). Arm a starts at -315 (tail 40) and reaches -715 at 240 and -795 at
280; arm b starts at -186 and reaches -706 at 300 and -786 at 340. (The tails first written, up to 160, stop at -555 and -421 and
could not reach the -690 of the prediction.)

### 11.4 The tail condition and its test (K3)

Base: u(r_t) = -k - 1/r_t. `tailbc=1`: with f = 1 - 2m_R/r_t and kappa^2 = (f - omega^2)/f^2 (omega^2 = 1 - k^2), the first
terms of the decaying branch of the Riccati equation u' + u^2 + (2/r + f'/f) u + (omega^2/f - 1)/f = 0:
u = -kappa - 1/r - f'/(2f) - kappa'/(2 kappa), with f' = 2 m_R/r^2 and kappa' from f. Its error is of order 1/(kappa r^2).
K3 integrates the Riccati equation inward from r = 40 r_t, with classical RK4 in double precision (step 0.02, and 0.01 to show
the integral's own error, which must be <= 1e-9 relative) and u = -k - 1/r there, to r_t, for m_R = -600,
omega = 0.9946 and r_t = 400 and 900, and requires the `tailu` command (the crate's formula) to agree with the integral to 1e-4
relative at both; it shares no code with the crate. The base condition is also printed (error O(1): -0.104 against -0.50);
that is not a failure, it is why E2 is a separate cause from E1. Mutation `tailbc_off` (drops the f'/2f and kappa'/2kappa terms)
must fail K3.

### 11.5 The star gate

The gate of #194 (`converged`: Newton's own flag, 1e-28) refused F at 3.5 and 3.9 (6.6e-29 and 7.3e-27; the rows' floors rise
with the tail's segment length). The new gate has three parts, all measured on the star and relative to it; it is fixed here
before the scans and applies to rows 3.5, 3.9, 4.0 and 4.015:

1. G1: Newton's final scaled residual <= 1e-24 (the stepping rule's own, kept).
2. G2: the star re-solved on a second layout (`tail` 60 in place of 40, dmax 6 in place of 8) agrees in omega, N, M to a
   relative 1e-22 (a spread over layout choices, not an enclosure).
3. G3: D on the base grid computed from the two stars has equal signs at every grid point and a relative difference <= 1e-12 at
   each (the verdict uses only signs: this measures what moves them).

Amended before any scan (A11, and the coordinator's ruling A12): D is defined up to a positive factor that depends on the
matching radius r_m (the first table step boundary where P < 1e-6 P_c), which differs between the two layouts, so G3 as
declared compared two such factors. G3 is both (a) the signs of D at each star's own r_m are equal at every grid point and
(b) D of both stars at one r_m (the first star's) has a relative difference <= 1e-12 at each point. The scans state the r_m
they used. The declared form's failures stay in the report, labeled "declared form, ill-posed (A11)".

A star that fails any part gives no verdict, and no tolerance changes after the data. Mutation `gate_skew` perturbs the second
layout's omega by 1e-18 (relative) and must make G2 refuse.

### 11.6 The rows against the stored tokens

Rows 4.0, 4.015, 4.017906 (omega, N, M) against `phantom_family.txt` (omega 0.99601529, 0.99930359, 0.99994074; N 793.67637,
800.61189, 801.95879; M -602.22647, -609.14576, -610.49215), by the bound **1e-8**: |value - token| <= half a unit of the
token's last printed digit + 1e-8 |token| (the stored rows are boundary-value solutions at 1e-8; #194's rule "rounds to the
token" is also printed). A row outside the bound is a discrepancy: it is reported, not fixed.

### 11.7 The scans and the verdict

D(sigma^2) on #194's declared grid (24 log-spaced on [-0.2, -1e-7], 0, 32 positive: 16 log on [1e-7, 0.2 thr], 16 linear on
[0.25 thr, 0.995 thr], thr = (1 - omega)^2), and a 4 x denser rerun (96 / 128), in double-double, with the grid unchanged. At 4.015
(thr = 4.85e-7) 0.2 thr is below the lower end 1e-7 of the log block, which then holds no range of sigma^2 in (0, 1e-7): the
dense rerun therefore also runs with that end at min(1e-7, 1e-3 thr) (`grid_lo=1`; the other grids are those of #194).
Verdict at each of 3.5, 3.9, 4.0, 4.015: **no root below the continuum** (numerical evidence, over the sampled grids: a pair
of roots between two grid points would not show) when the star passes the gate and D has no sign change on any of the
grids. Any sign change is polished in double-double, reported, and the verdict is the different one. The qd lane and the variants
of #194's Z are not rerun.

### 11.8 Controls

| Mutation | Piece | Check that must fire |
|---|---|---|
| `ckpt_lo` | restart | K1 |
| `tailbc_off` | tail condition | K3 |
| `gate_skew` | gate | G2 |
| `gate_dskew` | gate (star 2's D times 1 + 1e-6) | G3 (b) |
| `gate_dsign` | gate (star 2's D negated at the first grid point, at its own r_m) | G3 (a) |
| `layout_off` | layout rule: rule 0 forced (r_cut extrapolated with k, kappa(r_cut) = k) | E1's pilot: the stall returns (floor at h = 1e-7 above 1e-6) |
| #194's 19 | | as in section 9, unchanged; `--mutate=NAME` of the driver |

Planted truth first: K1 and K3 run before any real star; E3 arm a is the planted case of H-U (the same star, the range pushed
by hand, the stall predicted). A control that fires on real data stops the work until the cause is known.

### 11.9 Pilot and cost

The pilot is E1's first step: from `last.ckpt` (3.9935489) with `layout=1`, h = 1e-4 to 3.99365, timed, stopped at 10 min of
wall time. #194's costs: stepA to the stall 1189 s, a star by BVP in dd 2.6 s, stepC (two scans) 669 s. The projection of the
rest (3 rows by stepping, 4 scans with the 4 x denser rerun and the second-layout star) is posted before the run; above 24 h
at the parallelism of the day (1 or 2 processes, `nice -n 19`) a reduced plan is posted instead.

### 11.10 Results

Raw `I233-dh610` (dh610-fedora, native build with `-C target-cpu=native`: -67.1% in time against the default build, identical
outputs; 1 or 2 processes at load 24 to 33). Raw commit bfe5c01, crate b863c48, driver eb89256, amendments A1 to A13 in the raw README. Every number
below is in a file of that folder (`summary.txt` is made by `python3 summarize.py` from the jsonl files, run from the folder).

**The stall.** The base run stops at alpha_c = 3.99371291302 on Linux (#194: 3.9935489), after 137 solves of which 50 were
refused (h below 1e-7). The refused solves end at Newton floors of 1e-16 to 1e-18. E0, ln P(r_t) under the base rule: -238.9
(3.8), -314.9 (3.9), -694.9 (the stall); under `layout=1` it is -185.9 at all three. At the stall 59 steps have c0 < 1e-250 and
32 have c0 < 1e-292. E3 (tail grown by 20/k from the star at 3.9) converges to 1e-27 (arm a, base rule) up to ln P(r_t) = -664
and to 3e-28 (arm b, `layout=1`, from tail 100; at tails 40 to 80 the base right condition leaves a floor of 0.14 to 0.42)
up to -668, and gives a non-finite pivot from -753 (arm a) and -718 (arm b): both fail only
beyond the f64 range (-708). The base rule needs ln P(r_t) = -836, -2048 and -6210 at the three end rows (11.1's estimates),
so it cannot hold them in any lane (numerical evidence).

| Run | Change | Result |
|---|---|---|
| E1 | `layout=1`, from the stall star, h = 1e-4 | every step refused, floor 0.19, first residual 0.33 (H-U's prediction fails) |
| E2 | `tailbc=1` alone, base layout | 10 of 10 refused, stall unchanged |
| X3 | `layout=1` alone, tail 100, stall star | floor 0.27 |
| X1 | `layout=1 tailbc=1`, star at 3.9 | 5.3e-28 from first residual 3.0e-6, 9.6 s |
| X2 | `layout=1 tailbc=1`, stall star | 7.1e-28 from 3.0e-6, 9.9 s |
| E1b | pilot: `layout=1 tailbc=1`, h = 1e-4 | first solve at 3.9938 accepted, 16 s |

Named cause of the stall: the base layout's r_t together with its right condition u = -k - 1/r_t (numerical evidence). Neither
change alone lifts the stall (E1, E2, X3); both together do (X2, E1b), so their separate parts are not separated. H-F (segment
length) is not supported: E3 arm b converges up to the range limit. The outer radius was changed only together with the layout.
With `layout=1 tailbc=1`, ln P(r_t) = -185.9 at every star run (3.8, 3.9, the stall, 4.01790625), so ln P as the unknown is
not needed for #235 on this layout.

**The rows** (R1: waypoints 3.995 and 4.01, 26 solves, 10 refused, 615 s), against the tokens by the bound of 11.6:

| alpha_c | omega | N | M | half-units (omega, N, M) | K4 |
|---|---|---|---|---|---|
| 4.0 | 0.996015290021 | 793.676373066 | -602.226466352 | 0.00, 0.31, 0.36 | PASS |
| 4.015 | 0.999303588094 | 800.611890529 | -609.145758037 | 0.19, 0.05, 0.20 | PASS |
| 4.017906 | 0.999940683898 | 801.958669829 | -610.492028490 | 5.61, 12.02, 12.15 | **FAIL** |
| 4.01790625 (K4L) | 0.999940738707 | 801.958785735 | -610.492144389 | 0.13, 0.43, 0.56 | PASS |

K4 stays FAIL at 4.017906 as labeled; the bound is not loosened. The re-solve at 4.01790625, the value `phantom_quasi.py`
records for #10's last star and the table prints as 4.017906, is inside the bound (fnorm 5.6e-28): numerical evidence that the
token is the star at 4.01790625 and that its printed label is rounded. The row's k is 0.0108917 and r_t 387.5.

**The gate.** G1 and G2 pass at 3.5, 3.9, 4.0 and 4.015 (G1 fnorm <= 5.2e-28; G2 relative difference of omega, N, M <= 1.1e-30).
G3 in the declared form, each star at its own r_m, fails at all four with equal signs at all 57 points:

| alpha_c | max relative difference of D, declared form, ill-posed (A11) |
|---|---|
| 3.5 | 4.61e-3 |
| 3.9 | 2.63e-3 |
| 4.0 | 1.25e-4 |
| 4.015 | 1.86e-3 |

The difference is nearly constant in the grid point (4.5e-3 to 4.6e-3 at 3.5). `rmscan` (4.0 and 4.015) shows the cause: D from
the two stars at the same r_m agrees at all 57 points to the f64 value (largest relative difference 0), and d ln D / d r_m =
-1.24e-2 at both rows (-2.19 / r_m; that the factor is Abel's factor of the 4-plane system is not checked). Under A11 and A12,
G3 (a) holds at all four rows and G3 (b) is 0 there (the declared form's numbers above are the same two stars at their own
r_m). The two stars share the code that computes D; what is independent is the
layout, the grid of steps and the matching radius.

| alpha_c | r_m (record star) | r_m (second layout) | r_far | D sign (57 points) |
|---|---|---|---|---|
| 3.5 | 153.7219 | 154.0434 | 1927.3 | negative |
| 3.9 | 171.7899 | 171.9961 | 3786.8 | not dumped |
| 4.0 | 176.2300 | 176.2400 | 9235.8 | negative |
| 4.015 | 177.1085 | 176.9583 | 21706.5 | negative |

**The scans** (double-double, order 30; base grid of 57 points and the 4 x denser rerun of 225 points, `grid_lo=1` on the dense
rerun), on the record star and on the second layout's star at its own r_m: no sign change on either grid at any of the four
rows (8 scans of each grid), so no root, and the verdict at 3.5, 3.9, 4.0 and 4.015 is **no root below the continuum**
(numerical evidence, over the sampled grids; a pair of roots between two grid points would not show). The verdict is the same
with both layouts' r_m at every row, and queue 10 (an earlier build of the same source, own-r_m scans of record) agrees: 0
sign changes at all four rows.

**Controls** (each was broken on purpose and fired):

| Mutation | Run | Result |
|---|---|---|
| `ckpt_lo` | K1 | fails as required (177 steps differ) |
| `tailbc_off` | K3 | fails as required |
| `layout_off` | C1, E1b | 10 of 10 refused, stops at 3.99371291302 |
| `gate_skew` at 3.5 | C2 | G2 refuses (relative omega 1.0e-18 against 1e-22; unmutated 7e-33) |
| `gate_dskew` at 4.0 | C3 | G3 (b) refuses (max relative 1.0e-6) |
| `gate_dsign` at 4.0 | C4 | G3 (a) refuses, (b) stays 0 |

**Cost.** A solve takes 16 to 40 s at load 25. The rows took 615 s, a gate 1.4 min. A record star's scans take 94 s (3.5), 148 s
(3.9), 180 s (4.0) and 325 s (4.015) including the table preparation, and the whole of queue 11 took 37.6 min. The base run to the
stall took 6681 s. The total is far under the 24 h of 11.9.

**Disagreements with the text above.** (1) 11.1's "first iterate 1.5": the first residual is 0.50 at 3.9 (it converges to 8e-27),
0.2 to 0.4 with `layout=1`, and the stall's floors are 1e-16 to 1e-18, not O(1). (2) 11.1's estimate of ln P at the stall is -712;
E0 measures -694.9, inside the f64 range, so the stall is not where P(r_t) leaves it. (3) E1's prediction (`layout=1` alone
lifts the stall) fails. (4) E3's jump has the predicted location (between -668 and -718, within 30 of -690) but a different
form: a non-finite pivot, not a floor above 1e-6. (5) The stall is at 3.99371291 here against #194's 3.9935489. (6) G3's
declared form compared quantities defined up to a factor (A11). (7) K4 fails at 4.017906 as labeled (K4L passes). (8) K4L's first
run failed because the driver omitted `layout=1 tailbc=1`; fixed in eb89256 and rerun, with no criterion changed.

### 11.11 Coordinator's review (#233)

Read: the design (commit 6b9310d, 09:23 on 2026-12-23, before raw's first run at 10:09), amendments A11 and A12 as ruled on the
issue, 11.10 and the closing comment. The files are those the brief names. Rerun on the Mac (aarch64, default build, one
thread), into raw `I233-dh610/mac_review`, from `phase2/radial/taylor_radial/`:

```
target/release/taylor_radial step eps=-1 layout=1 tailbc=1 hmax=0.05 dlnk=0.25 gate=star grid_lo=1 alt=1 \
  restart=../../../../negative-mass-raw/I233-dh610/ckpt/ckpt_3.4.txt alphas=3.5 modes=3.5 verbose=1
```

- **The declared check at 3.5** (queue 11's `s1`, from the stored checkpoint at 3.4): the star, the gate and the four scans
  equal dh610's record bit for bit. ω, N, M agree to the 30 printed digits; G1 9.93e-29, G2 relative ω 6.95e-33, G3 (b) 0 and
  G3's own-r_m difference 4.61e-3 agree; r_m is 153.72190034254598 and 154.04338493658335 on the two layouts; there are 0 sign
  changes on the base (57) and dense (225) grids of both layouts. 192 s.
- **One mutation**: `gate_dsign` at 3.5, the same command with `mutate=gate_dsign` and without `grid_lo` and `alt`: the gate
  refuses (G3 (a): signs differ at the stars' own r_m; (b) stays 0) and no scan is run, as C4 did at 4.0 on dh610.
- `python3 summarize.py` in raw `I233-dh610` reproduces `summary.txt` byte for byte.

Not rerun: the rows, the stall runs, K1 to K4L and the scans at 3.9, 4.0 and 4.015. Two remarks, neither changes a verdict.
(1) A refused gate makes `step` print the gate line and skip the scans, so no verdict is issued from a refused star, but the
binary exits 0, and `summarize.py` prints the controls without checking them against the declared outcome: the fired controls
are read by eye from `summary.txt`. (2) The stored label 4.017906 is not the star that matches the stored tokens (K4 fails, K4L
passes at 4.01790625); this is reported as a discrepancy with `phantom_quasi.py`'s label, and the RESULTS.md row is unchanged.

## 12. An eigenvalue solver for sigma_0^2 and a quad-double star (#234)

Status: design, committed before any run of record. Nothing in 12.1 to 12.8 is a result; the results are appended as 12.9
and later, with status words. Where the code differs from this design, the difference is a numbered amendment in the raw
folder's README (`I234-dh610`) and a line in 12.9; no bar below is changed after data.

### 12.1 What is asked, and what is not

sigma_0^2 is the lowest root of D(sigma^2) (5.6): 1.28430640508399647929969563322e-2 at alpha_0 = 2.0 and
1.86850874779842754263187486000e-2 at alpha_0 = 3.0. D is built from two orthonormalized 2-planes matched at r_m, and every
check of it so far is that method or a coarser one: the stored shooting doubles (off by -6.1e-10 and -3.6e-9) and #113's
wall-grid spectrum (about 5e-6). The third declared error bar of 5.6 is an eigenvalue solver whose unknowns include
sigma^2: a boundary-value problem on multishoot's layout with no planes, no Gram-Schmidt, no matching determinant and no root
grid. 12.2 to 12.4 design it. 12.5 designs the second part: omega_N and omega_M (the omega of the extrema of N(omega) and
M(omega) at the crossing, 5.3) from quad-double stars, the E2 of 6 and 10 that was not done.

Not asked, and not claimed:

- That the root found is the **lowest**. Newton on the eigenproblem converges to a root near its start. That no lower root
  exists is the sign-change count of the crate's scans (5.6) and #113's spectrum, not this solver.
- A quad-double model. N and M do not read the J table (12.5), and pi, lambda and mu stay double-doubles in every lane (2),
  so a quad-double star solves the same model as the double-double one. The comparison of 12.5 tests the arithmetic of the
  star solver and its truncation, not the constants.

### 12.2 The eigenproblem

The state of a lane is y = (A, A', G~, chi, s) with y' = J(r; s) y on the first four components and s' = 0, where
J = J0 + s J1 is the star's Taylor table (exactly linear in s, 5.6). s is the sigma^2 of the problem.

**sigma^2 is a constant fifth field, not a layout global.** multishoot's globals are shared by all 8 lanes of a POINTWISE
layout, so one normalization row per lane would fix 8 amplitudes of one sigma^2. As `StarZ` does for k, s is a field with
zero derivative: its value at a node is the eigenvalue, continuity of s across the nodes makes it one unknown, and each of
the 8 lanes is a self-contained square problem. This is the one place where the design departs from the wording of the issue
("sigma^2 as the global"). The eight lanes carry eight different gauges (below), so what would be eight copies is a check.

Per lane the unknowns are

| Part | Unknowns | Definition |
|---|---|---|
| left data (NL = 3) | a, b, s_L | y(r_s) = a Y1 + b Y2 with Y1, Y2 the regular start at r_s for (A0, G0) = (1, 0), (0, 1) and sigma^2 = s_L; s = s_L |
| K nodes | 5 K | (A, A', G~, chi, s) at the node |
| right data (NR = 3) | c, d, s_R | y(r_t) = c Z1 + d Z2, Z1, Z2 a fixed generic pair, s = s_R |

and the residual is the K + 1 matching blocks (5 rows each) and one normalization row n_j . (a, b) = 1, so 5 K + 6 unknowns
against 5 (K + 1) + 1 rows: square. This is NL + NR = NF + 1 with NG = 0 and one `ExtraRow` per lane. multishoot asserts no
squareness, so the solver asserts it.

- **Normalization and gauge.** n_j = (1, t_j) with t = (0.37, -0.61, 1.9, 0.12, -1.3, 2.6, 0.8, -0.2) for lanes 0 to 7. A
  generic vector is needed because the planted modes of 12.4 can have a = 0. sigma^2 does not depend on n; the 8 lanes'
  sigma^2 must agree (G1). The normalization row is what keeps y = 0 from being a solution for every sigma^2 (`eignorm`).
- **Left state.** The crate's two-term regular series at r_s (chi0 = r_s^3 (G0 - 2 omega A0) a/alpha / 3,
  f0 = J10 A0 + J12 G0 + J13 chi0, y = [A0 + f0 r_s^2/6, f0 r_s/3, G0, chi0]), written again in lane arithmetic with J(r_s; s)
  from the table and s the lane's field. Its content is shared with the crate (12.3).
- **Right state.** A fixed generic pair Z1, Z2 in (A, A', G~, q = chi/r^2), the variables in which the far-field matrix tends to
  a constant, with chi = r_t^2 q. It is **not** the spectral projector: the inward flow from r_t contracts any plane onto the
  decaying pair by e^{-(kappa_1 + kappa_2)(r_t - r_m)}, and r_t = r_m + far_factor/kappa_min (dd 40, qd 74), so the
  contamination is below e^{-80}. #194's A1.1 found that an arbitrary plane made the **determinant** D change sign (the plane's
  component along the decaying pair, det C, changes sign with sigma^2) and move with R. Here the right data (c, d) are
  unknowns, so no determinant and no such factor enter; what is needed instead is det C != 0 at the root, which G1 tests: the
  8 lanes carry 8 different pairs, and a pair with det C near 0 would make its lane's Jacobian ill-conditioned or its sigma^2
  differ. If more than 2 lanes fail, the fallback is `rbc=proj`: Z1, Z2 from the projector of the crate's `decaying_start`
  frozen at the start sigma^2. That shares `linalg::matsign` with the crate, and would be an amendment before any run of record.
- **Layout.** The left boundary is r_s = 1e-8 (the crate's), the right boundary r_t = r_m + 40/kappa_min with r_m the crate's rule
  (first table-step boundary with P < 1e-6 P_c). The match node is the first node at or beyond r_m; segments on its left run
  outward from r_s, those on its right inward from r_t. Nodes lie on table-step boundaries and every segment is a run of whole
  table steps, each one Taylor step of order NS = 30 starting at the table step's own x0, so the step uses the table's series
  (c0, c1) with no shift and no re-expansion. The recursion is the Cauchy product of J_j(s) = c0_j + s c1_j with the state's
  series, formed once per step and lane.
- **Growth, and why no orthonormalization.** #186 found that D's planes need an orthonormalization between steps and
  multishoot's layout has none. The eigenproblem does not: a node holds the solution itself, with its growth. The regular
  solution grows outward over the matter region (r < r_m); the decaying one grows inward from r_t, and that direction is stable. A
  segment is the longest run of whole table steps whose largest frozen growth, the integral of max Re lambda(J(x; s_start)) dx,
  is at most 6 e-folds, so an error at a node is amplified by at most e^6 = 4e2 through its segment and the block rows stay
  bounded. The unknowns span about e^{-80} (e^{-148} in qd), the range `Scaling::Iterates` was made for (the star's tail). The
  eigenvalues for placing the nodes come from a few lines of f64 QR iteration written for the layout; they place nodes and do
  not enter the result (L1 moves them).
- **Start.** sigma^2 from the stored shooting doubles of 5.6 (1.284306405866834e-2 at 2.0, 1.868508754613376e-2 at 3.0), which
  come from #113's code and not from the crate's D. The node states come from plain Taylor integration of this solver's own
  equations at that sigma^2, with no planes and no Gram-Schmidt: the regular columns outward, the Z columns inward, and the
  coefficients (a, b, c, d) the smallest singular direction of their 4 x 4 mismatch at the match node. Two tries on the start
  decide the basin (B1): the stored double, and the stored double times 1 + 1e-3.
- **Newton.** multishoot `newton::<Double>` with `NewtonOpts { tol: 1e-28, max_iter: 25, scaling: Iterates { floor: 1e-250 } }`,
  the star's. sigma^2 is read from the node values; the solver asserts that s is equal at every node and at both ends to 1e-30.
  If Newton does not converge in 25 iterations the segments are halved (6 -> 3 e-folds), reported as a deviation. A tolerance
  is never changed.
- **Cost risk.** The dense Jacobian has 8 (5 K + 6) unknowns, about 2400 at K = 60 and 4000 at K = 100, eight times what one
  problem needs. If the pilot (12.7) puts a Newton step above 30 min, the routes are `newton_lowered` (residual in dd, Jacobian
  in f64; the accuracy is the residual's) and the staircase storage of `fast.rs` after folding the normalization into the left
  parametrization (NL = 2, (a, b) = p + t q with n . p = 1, n . q = 0). Either is an amendment, with the pilot's numbers.

### 12.3 What is shared with the crate, and what is not

| Part | Shared with the crate's D | Consequence |
|---|---|---|
| the star (profile, steps, r_m rule), `prepare` | yes | S3 (5.1) checks the star; a star error moves both numbers |
| J's symbolic source, `rgen.rs`, the Taylor tables | yes (and with `radial_modes.py`) | an error in J moves both; 5.6's shooting doubles share it too |
| the regular start at r_s | content: the same two-term series, lane code new | an error in the derivation of that series moves both |
| multishoot (Taylor engine, Newton) | library only; D uses none of it | |
| the planes, Gram-Schmidt, `plane.rs` | **no** | |
| the spectral projector, `matsign` | **no** (only under `rbc=proj`, 12.2) | |
| the matching determinant at r_m, its r_m-dependent factor | **no**: matching rows, a normalization row | |
| the root grid, Illinois, secant | **no**: Newton | |
| the start sigma^2 | **no**: the stored shooting double of 5.6 | the start picks the root, not its value |
| whether the root is the lowest | **no**, and not decided here | the crate's scan and #113 |

So the new number is independent of the planes, the orthonormalization, the projector, the matching and the root finding, and
dependent on the star, J and the regular start. The comparison tests the first group. It cannot find an error of the second.

### 12.4 Planted truth first

The eigensolver runs the planted problem of 4 through the same code, with `Planted::j_at` as the J source in place of the
star's table: two Pöschl-Teller blocks, (lambda, b, c) = (18/5, 4, 2) and (27/10, 3, 1), the shear S = (I + g1 e12)(I + g2 e21)
with g1 = (2/5)/(1 + (r/8)^2) and g2 = 3/10 + r/20, exact s = (b - (lambda - n)^2)/c for odd n: -1.38, 0.11, 1.82. The left data
are exact at r = 0 (the S(0) columns, as `d_planted`), the right pair a fixed generic pair at R as in P1.

- **Roots.** From starts -1.4, 0.1 and 1.8 (1.4%, 9%, 1.1% off), 3 of 3 distinct roots, each in two lanes with different
  gauges n_j, in the dd lane and the qd lane (`newton::<Quad>`).
- **Pass bars, written before any run:** absolute error against the exact root at most 1e-24 in dd and 1e-50 in qd (P1's
  limits; the crate's D reached 5.1e-31 and 4.1e-63). The two gauges of a root agree to the same bar.
- **Mutations.** `eignorm` must make a root miss its bar, and `eigj1drop` must stop Newton (12.6).

A planted failure stops the work until the cause is known.

### 12.5 The quad-double star

N is the integral of the star's own series (`family::noether`) and M the star's mass: **neither reads the J table.** A J
table cut back to order 30 therefore cannot move omega_N or omega_M, and the issue's control "a J table cut to order 30 must make
omega_N or omega_M miss 1e-20" cannot fire by construction. `jt30` is run and predicted bit-identical, which shows that the star
lane does not read the table. The orders that matter for omega_N and omega_M are the star's Taylor order and plan
tolerance (`qdtol`, `qdorder30`). The J table at order 56 matters only for D and sigma_0^2 in a qd lane (Q2).

**Q1, the stars.**

- The star BVP in the Quad lane: `z` with 4 parts (`zset`/`zget` of 4 parts beside the 2-part ones), the Taylor order 56
  (`KMAX = 66` holds it), `Plan { kt: 56, tol: 1e-62, hmax: 4.0 }`, Newton to 1e-56 with `Scaling::Iterates`. The start is the
  dd solution at the same omega with parts 3 and 4 zero. `newton_lowered::<Quad>` (residual in qd, Jacobian in dd) is tried
  first and the full qd Jacobian is the fallback; the final residual in qd must be at most 1e-56 whichever is used.
- The tail: the right end is u = -k - 1/r_t as in the dd star, with the tail 80/k instead of 40/k, so the error damped by
  e^{-2 k tail / k} is about 1e-70 and not 1e-35, and P is cut at about 1e-88. ln P(r_t) is then about -350, inside the range
  (> -690) where #233's E3 found the floor at most 1e-24.
- The constants: pi, lambda and mu as double-doubles in every lane (2). The model of the qd star is the dd star's.
  Two-double constants are not done; their effect would be at most 1e-30 in both lanes alike.
- `noether` is generic over `Num` (it is double-double only in `family.rs`) and `steps_layout` builds `StarStep<QD>` at order 56.
- **The window.** omega_N and omega_M as in 5.3 (`check_X1`): stars at the 9 omega of the window "E", w0 + (i - 4) h with
  h = 2.5e-4, w0 the 22-digit omega_0 of 5.3's table, the interpolating polynomial of degree 8 in mpmath at 50 digits and the
  root of its derivative nearest the middle (`poly_extremum`), at eps = +1 and -1: 18 stars per lane. "The same alpha_c points"
  is read as the same 9 omega in both lanes: both pin k = sqrt(1 - omega^2) as a double-double, so their alpha_c agree to about
  1e-30. The dd values are recomputed in the same run on the same window, and compared with 5.3's stored table as a
  reproducibility check on this machine (informal, 1e-18).
- **Bar and prediction.** |omega_N(qd) - omega_N(dd)| and |omega_M(qd) - omega_M(dd)| at most 1e-20 for both eps. The window's
  polynomial truncation is the same in both lanes and cancels, so the bar measures the dd stars' accuracy (their residual
  1e-28), amplified by about 1e3 to 1e4 through the derivative of the fit (h = 2.5e-4, N'' about 6): the predicted
  difference is at most 1e-22. It does not shrink 5.3's spread over fit choices (1.7e-19 and 1.9e-19, window E1).
- **S3q.** The qd star against qd Taylor shooting (`star_ref.rs`, tol 1e-62) as S3 does for the dd star: P_c, Z_c, M agree to
  at most 1e-45 (S3: 3e-33 to 9e-32 against 1e-26). If the shooting is what limits it, that is reported with its own
  convergence, not a loosened bar.

**Q1b (optional).** The window E1 (h = 4e-4, 11 stars) in the qd lane, which gives a spread over fit choices of the stars
without their own noise; only if the pilot's projection leaves the budget.

**Q2 (optional).** The J table at order 56 in QD: `build_table` generic over the lane with NS = NB = 56 and TAIL 1e-33 (table
steps then accurate to about 1e-33 x 0.3^56 = 5e-63), the dd path bit-identical to the stored table, and sigma_0^2 by the
eigensolver in the qd lane on a qd star at alpha_0 = 2.0 and 3.0, agreeing with 5.6 to 1e-24 (the dd value is accurate to
about 6e-28). `jt30` on this lane (the table cut to order 30) is predicted to move sigma_0^2 by about 1e-30 or less: not a
miss of the bar, a check that the order is read. Q2 is run only after Q1 and the dd results; if it is not run, 12.9 says "not done".

### 12.6 Controls and mutations

Each mutation is runnable as `--mutate=NAME` and each expected outcome is fixed here, before any run. A mutation is run from the
same start as the real run. #194's 19 controls (9) and #233's 11.8 stay as they are.

| Mutation | Piece | Expected, written before running | Check that fires |
|---|---|---|---|
| `eignorm` | normalization rhs 0 | y = 0 solves every sigma^2: the state shrinks, the sigma^2 column of the Jacobian goes to 0, sigma^2 stays at its start (6.1e-10 and 3.6e-9 off the crate's from the stored doubles; 1e-3 off from the perturbed start) or the LU fails | E1 (1e-18), P-E |
| `eigj1drop` | J1 left out of J | s decouples, its Jacobian column is 0: Newton fails or does not converge in 25 iterations | E1, P-E: the solver reports non-convergence |
| `eigj1scale` | J1 times (1 + 1e-6) | the root moves to sigma_0^2/(1 + 1e-6): relative shift -9.99999e-7, matching that prediction within 1e-20 | E1 misses by 1e-6 |
| `eigR` | r_t = r_m + 3/kappa_min | the plane's contamination after contraction is about e^{-6}: sigma^2 moves by 1e-6 to 1e-1 relative | E1, R1 |
| `qdtol` | qd star at order 30, plan tol 1e-20 | N and M change by 1e-20 or more: omega_N, omega_M move by at least 1e-17 | E2 |
| `qdpi` | pi of the qd star times (1 + 1e-16) | omega_N, omega_M move by about 1e-16 | E2 |
| `qdorder30` | qd star at order 30, plan tol 1e-32 | truncation about 1e-32 per step: omega_N, omega_M move by 1e-26 or less. **No miss is predicted**; if it misses 1e-20, the order matters and that is reported | E2 (should hold) |
| `jt30` | J table cut to order 30 | N and M bit-identical (they do not read it) | none; shows the star lane does not read the table |

Controls without a mutation, at the dd lane and Newton's bar 1e-24 unless stated:

| Id | Control | Predicted |
|---|---|---|
| G1 | the 8 lanes' gauges (n_j and the right pair) give the same sigma^2 | spread at most 1e-26 (a spread over gauges, not an error bar) |
| B1 | start at the stored double and at 1 + 1e-3 times it | same root, at most 1e-26 apart |
| L1 | segments of 6 and of 3 e-folds; the match node moved one node | same root, at most 1e-26 apart |
| R1 | r_t at 1x and 1.5x | same root, at most 1e-26 apart |
| C1 | the crate's D root from the same checkpoint star, same command | \|sigma^2_eig/sigma^2_D - 1\| at most 1e-18, predicted at most 1e-26 |

### 12.7 Pilot, cost, order of the runs

Stars come from the crate's `step` with `ckpt=`, so the checkpoint is shared by the controls and the runs; the eigensolver
restarts from `ckpt_<alpha_c>.txt` and computes the crate's D root from the same star in the same command (C1), so both numbers
come from one star. Runs start under `systemd-run --user --unit=nm-i234-...` at `nice -n 19` with `OMP_NUM_THREADS=1`
and `RAYON_NUM_THREADS=1`, one process while the 1-minute load average is above 18 and two below it, from the native build
(-67.1% in time with identical output in #233; its hash in the file name of the binary).

**Pilot, before any run of record**: (E) one eigensolve at alpha_0 = 3.0 in the dd lane from the stored double, stopped at
90 min of wall time, or when one Newton step takes more than 30 min, or at iteration 25; (Q) one qd star at eps = +1, omega = w0,
stopped at 60 min or when the residual is not 1e-56 after 8 iterations. The slower of the two is the pilot of record. Both are
timed with the load.

**Projection**: the eigen solves are 2 runs of record, 2 L1, 2 R1, 1 B1, 5 mutations on the star (`eignorm` x 2, `eigj1drop`,
`eigj1scale`, `eigR`) and the planted runs, so about 12 times the pilot's time; Q1 is 18 qd stars and 18 dd stars, `qdtol`,
`qdpi`, `qdorder30` at eps = +1 (one window each, 27 stars), and S3q (2 stars). The total is posted on the issue before the runs
of record. If it exceeds 24 h at the day's parallelism, a reduced plan is posted instead, in this order: planted case and
`eignorm`; sigma_0^2 at 3.0 with C1; sigma_0^2 at 2.0; the qd window at eps = +1; the qd window at eps = -1; the other
mutations; Q1b, Q2.

### 12.8 Acceptance criteria

| Id | Criterion | Bar | Fires under |
|---|---|---|---|
| P-E | planted: 3 of 3 roots, two gauges each, dd and qd | 1e-24 dd, 1e-50 qd, absolute | `eignorm`, `eigj1drop` |
| E1 | sigma_0^2 at alpha_0 = 2.0 and 3.0 against the crate's D root from the same star | 1e-18 relative | `eignorm`, `eigj1scale`, `eigR` |
| G1, B1, L1, R1 | gauge, start, layout and far radius change nothing | 1e-24 | `eigR` (R1) |
| E2 | omega_N, omega_M, qd stars against dd stars, eps = +1 and -1 | 1e-20 | `qdtol`, `qdpi` |
| S3q | qd star against qd shooting | 1e-45 | |
| C | the mutations behave as 12.6 predicts | the stated outcomes | |

Status words after the runs: *numerical evidence* for sigma_0^2 and for omega_N, omega_M; the rest as measured. Not met is
stated as not met.

### 12.9 What ran, and the results of record

Binary `taylor_radial.197d08e.native` (native build of the Rust crate at 197d08e), driver `taylor_radial.py` at 87c5ee3, one
process at `nice -n 19` on dh610-fedora at a load average of 27 to 29 (shared with other projects). Raw output is in
`negative-mass-raw/I234-dh610`; its README holds amendments A1 to A18, one for every deviation from 12.2 to 12.7, and its
commit is named in 12.12. The commands are in `run_03_queue.sh`; every number below is a line of `run_03_eig.log` or
`run_03_q1.log` there.

| Id | Result | Bar | Verdict |
|---|---|---|---|
| P-E | planted roots -1.38, 0.11, 1.82 in 8 lanes each: worst absolute error 2.6e-31, lane spread 0 | 1e-24 | met in the dd lane; the qd lane is not done (A13c) |
| E1, alpha_0 = 2.0 | eigen 1.2843064050839964792996956332157e-02; against the crate's D from the same star 9.69e-27 relative; against 5.6's value 3.3e-30; lane spread 2.5e-31 relative | 1e-18 | met |
| E1, alpha_0 = 3.0 | eigen 1.8685087477984275426318748602138e-02; against D 1.49e-28; against 5.6's value 1.1e-28; lane spread 2.2e-31 relative | 1e-18 | met |
| G1, B1, R1 | 8 gauges, start x1.001, far radius x1.5, at both alpha_0: at most 4.0e-33 absolute | 1e-24 (predicted 1e-26) | met |
| L1 | match node moved one node: 4.0e-33 and 4.0e-33; the 6 e-fold layout: 2.0e-33 and 2.0e-33, **not converged** (residual 8.3e-27 and 3.1e-27, Newton's bar 1e-28) | 1e-24 | met for the match node; the 6 e-fold solve stalls, see below |
| E2, eps = +1 | omega_N 5.9e-30, omega_M 3.2e-30, qd stars against dd stars (9 each) | 1e-20 | met |
| E2, eps = -1 | omega_N 8.8e-30, omega_M 2.0e-30 | 1e-20 | met |

*Numerical evidence*, not an enclosure: sigma_0^2 = 1.28430640508399647929969563322e-2 (alpha_0 = 2.0) and
1.86850874779842754263187486021e-2 (alpha_0 = 3.0) from the eigenvalue solver, which shares the star, J and the regular start
with the crate (12.3). They agree with the crate's values in 5.6 to 3.3e-30 and 1.1e-28 relative. The omega_N and omega_M of the
qd stars agree with those of the dd stars to 1e-29. The dd values agree with the table of 5.3 only to 2.5e-23 to 4.8e-23 (informal,
different stars and a different root finder).

- **The crate's D root at alpha_0 = 2.0 may sit at its noise floor.** The eigen value differs from D's root on the same star by
  9.69e-27 but from 5.6's value, a different star, by 3.3e-30. D's root-finding ended after 26 evaluations at |D| = 1.8e-31. This
  is a likely cause, not tested; no run was spent on it.
- **The 6 e-fold layout stalls.** At 6 e-folds per segment the solve at alpha_0 = 3.0 stops at a residual of 8e-27 (A12); the
  layout of record is 3 e-folds, as 12.2 allows ("the segments are halved"). L1 therefore compares a converged solve with one
  that is not, and they still agree to 2e-33. The bar of the residual, 1e-28, is not changed.
- **Three deviations from 12.2 and 12.4**, each in the raw README: the start carries each 2-plane as an orthonormal frame (A12a),
  the gauge of a lane whose normalization row is nearly orthogonal is replaced (A13a: at alpha_0 = 2.0 lane 3 uses -0.12 for
  0.12), and the qd planted lane is not done (A13c). `eigR` scales the far radius by 3/40 so that R1's pair stays a pair (A13b).
- **Not done**: the qd planted lane, Q1b, Q2 (the qd eigen lane).

### 12.10 Mutations

Each ran from the same stars as the real runs (`controls/<name>/` of the raw folder; `run_03_m_<name>.log`, and
`run_05_m_eigj1drop.log` for `eigj1drop`). Expected outcomes are those of 12.6, written before any run.

| Mutation | Expected (12.6) | Measured | Fires | As predicted |
|---|---|---|---|---|
| `eignorm` | sigma^2 stays at its start, 6.1e-10 and 3.6e-9 off | P-E fails at 2.0e-2 absolute; E1 6.10e-10 (alpha_0 = 2.0) and 3.65e-9 (3.0) | yes | yes |
| `eigj1drop` | Newton fails or does not converge | P-E and E1 fail: "singular or non-finite pivot", not converged, sigma^2 stays at its start (6.10e-10 and 3.65e-9 off) | yes | yes |
| `eigj1scale` | shift -9.99999e-7 relative | E1 1.00e-6; shift -9.99999000e-07 against the predicted -9.99999000e-07 (difference 4.5e-23) | yes | yes |
| `eigR` | sigma^2 moves by 1e-6 to 1e-1 | E1 5.76e-7 and 5.84e-7 (lane 0; lane spread 4.4e-7 and 3.2e-6); R1 5.4e-9 and 1.1e-8; G1 5.7e-9 and 5.9e-8 | yes | lane 0 is below the range, the lane spread at 3.0 is inside it; far above the bar either way |
| `qdtol` | N, M move by 1e-20 or more; omega_N, omega_M by at least **1e-17** | N, M move by -3.1e-20 to -3.8e-20; omega_N 1.1e-20, omega_M 1.5e-20 | yes, at 1.1 to 1.5 times the bar | **no**: the omega shift is 6e2 to 9e2 times below the prediction |
| `qdpi` | omega_N, omega_M move by about **1e-16** | omega_N, omega_M 3.4e-19; M moves by a uniform 2.201e-16, N by -1.8e-18 | yes, at 34 times the bar | **no**: the omega shift is 3e2 times below the prediction |
| `qdorder30` | no miss; at most 1e-26 | omega_N 5.8e-30, omega_M 3.2e-30; the check passes | no miss | yes |
| `jt30` | N, M bit-identical | not run | | |

- **Why the two predictions were off** (raw A17, `star_shifts.py` and `star_shifts.txt`). omega_N and omega_M are locations of the
  extremum of an interpolating polynomial over nine stars, so a shift that is smooth or uniform across the window moves them
  little. Under `qdtol` the star shifts are smooth in omega (spread over the window 2.2e-21 in N and 2.6e-21 in M, against shifts of
  3e-20), and the omega shift follows the slope, not the level; the factor 1e3 between the star shift and the omega shift in 12.6 had no derivation. Under `qdpi` the
  mutation multiplies eps by 1 + 2.2e-16 (the double's epsilon, not 1e-16), which scales M(omega) by a uniform 2.201e-16 (spread
  6e-20) and cannot move its extremum; omega moves by the spread. Both explanations are read from the per-star shifts; no run
  tested them separately.
- **`qdtol` fires by a factor of only 1.1 to 1.5 over the bar.** The check E2 would not detect a plan-tolerance error somewhat
  smaller than this mutation's. If the omega shift scales with the tolerance (not tested), a tolerance below about 7e-21 passes.
  The bar of 1e-20 is unchanged.
- **`eigj1drop`** first ended in a driver exception: the E1 and P-E lines formatted a failed Newton's `fnorm` (a message, not a
  number) as a float. The lines now print the message (87c5ee3, `fn1`); the rerun above is on that driver. The first run's files stay
  as `run_03_m_eigj1drop.*`.

### 12.11 S3q: the qd star against the qd shooting

**Result of record: not met at the declared settings.** The qd boundary-value star and the qd Taylor shooting (tol 1e-62, M at
r = 60, rs 1e-8, r_class 90) differ by 2.1e-36 relative at the worst (bar 1e-45), in `run_05_s3q.log` on 197d08e (the same
numbers as the draft `run_02_s3q`).

| eps (omega) | rel P_c | rel Z_c | rel M | shooting time |
|---|---|---|---|---|
| +1 (0.75) | 8.2e-38 | 2.7e-37 | 5.4e-37 | 1275 s |
| -1 (0.7603) | 3.4e-37 | 1.1e-36 | 2.1e-36 | 1427 s |

**Cause (numerical evidence; the runs below are a post hoc diagnosis, labeled so in the raw README, A14 to A22).** The BVP
fixes Z (1 - 2 m / R) = 1 at its far node R = r_t = r_cut + 80 / k, about 200. The shooting fixes it at r_norm = 60. The field
energy beyond r_norm makes Z (1 - 2 m / r) - 1 nonzero there, so the two stars differ by an amount that falls as exp(-2 k r_norm)
(k = 0.66144 at eps = +1, 0.64957 at eps = -1). The model is M_rel(r_norm) = c exp(-2 k (r_norm - 60)) with one constant c per
eps, taken from the declared run (5.4e-37 at eps = +1); P_c and Z_c follow at 0.15 and 0.5 of it. It has no absolute prefactor, so
only its scaling in r_norm is tested. Rule A14a (declared before the runs): N1, at r_norm 40 and 50 each of M, P_c, Z_c within a
factor 10 of the model; N2, M(80) <= 5.4e-41 (it checks the direction and size of the fall, not the predicted value).

| r_norm | rel P_c | rel Z_c | rel M | model M | M / model |
|---|---|---|---|---|---|
| 40 | 3.83e-26 | 1.25e-25 | 2.54e-25 | 1.67e-25 | 1.52 |
| 50 | 5.50e-32 | 1.79e-31 | 3.64e-31 | 3.00e-31 | 1.21 |
| 60 (declared, the anchor) | 8.2e-38 | 2.7e-37 | 5.4e-37 | 5.4e-37 | 1 |
| 80 | 1.99e-49 | 6.50e-49 | 1.32e-48 | 1.75e-48 | 0.76 |
| 100 | 4.62e-61 | 4.40e-54 | 2.05e-60 | 5.64e-60 | 0.36 |
| 100, eps = -1 | 5.53e-60 | 1.74e-59 | 3.45e-59 | 5.7e-59 | 0.60 |

All at eps = +1 except the last row, relative to the BVP star, r_class = r_norm + 30, rs 1e-8, `graphs/s3q_rnorm.py` (table and
graph, `graphs/s3q_rnorm.svg`).

- **N1 and N2 hold** (the largest ratio at 40 and 50 is 1.53; M(80) = 1.32e-48). The model predicts M over 60 orders of
  magnitude to within a factor 3 at every r_norm but the anchor. The ratio drifts 1.5, 1.2, 1, 0.76, 0.36:
  the measured fall is about 2.3 % faster in the exponent than 2 k, not explained.
- **At r_norm 80 and 100 (eps = +1) and 100 (eps = -1) every value is below the bar 1e-45** (the agreement at a matched radius). The declared
  r_norm = 60 is what makes S3q miss; a larger r_norm in the check (cost: 1968 s at 100 against 1275 s at 60) would meet it.
  That is a change of the check's design and is the coordinator's to decide.
- **Z_c at r_norm 100 (4.4e-54, 1.6e6 above the model) is explained by a floor of the qd BVP** (B1, declared in A18 before the
  stars ran; results A22 and A24, `bvp_floor.py`, `bvp_floor.txt`). D, the largest relative change |Z_c / Z_c(decl) - 1| of the
  BVP's Z_c under four changed settings (far node at tail 100 and 120, Newton stop 1e-60, plan tolerance 1e-58), is 1.96e-53, against the
  rule's 4.4e-55; it also holds at the excess itself (D / excess = 4.5). It is a spread over settings, a lower bound on the BVP's
  error. Post hoc, the shooting's Z_c equals the star with Newton stop 1e-60 to all 60 printed digits, so the declared star's
  last Newton step (stop 1e-56) accounts for the excess. P_c and M of the star move by at most 2.6e-60 and 2.0e-58. This does not
  touch the declared S3q, whose differences are 1e-37.
- **The rs and r_class series (A15, post hoc, `series_p1p2.py` and `series_p1p2.txt`; rules P1 and P2 declared before the
  runs).** At r_norm 100 the shooting was run at rs = 1e-7, 3e-8, 3e-9 and r_class = 160, 190, beside the declared 1e-8 and 130. P1
  holds: every relative P_c, Z_c, M is at most 6.8e-54, 9 orders below the bar 1e-45, and the largest is 1.5 times that of the
  declared run (limit 1e4). The r_class values reproduce the declared run to all 16 printed digits. The rs values move P_c by 1.2
  to 1.3 times and M by 1.6 to 2.5 times (M stays at the size of the normalization mismatch, 5.6e-60), and Z_c from 1.7e-54 to
  6.8e-54 as rs falls from 1e-7 to 3e-9, a trend that is not a convergence and stays inside the BVP's own Z_c spread. P2 holds: at
  r_norm 60 relative M with rs 1e-7 and with r_class 120 is 1.009 times 5.4e-37, and agrees with the declared run to 2.4e-13 and
  1.1e-13, so neither setting moves the declared miss. `--mutate=scale` (every value times 1e10) fires P1 and P2. What limits
  the shooting is therefore its normalization radius (M, P_c) and, for Z_c, the BVP's floor; not rs over 3e-9 to 1e-7, and not
  r_class over 130 to 190. rs = 1e-9 is not tried: at order 30 the plan's step underflows (A10).

Rerun, from `negative-mass-raw/I234-dh610`: `~/Source/negative-mass-venv314/bin/python -I bvp_floor.py` (B1, A22),
`python3 series_p1p2.py` (P1, P2), `cd graphs && python3 s3q_rnorm.py` (the table and `s3q_rnorm.svg`).

### 12.12 Open items, raw data, recommended tasks

**Raw data.** `negative-mass-raw/I234-dh610`, commit 306f25bc4 (on main in the merge 0b3f752f9). `README.md` holds
amendments A1 to A25, one for every deviation from 12.2 to 12.7 and every post hoc diagnosis; `commit.txt` names the crate (197d08e)
and the driver (87c5ee3); the binary is `taylor_radial.197d08e.native`, built with `-C target-cpu=native`.

**Not done or not explained.**
- The qd planted lane of the eigen solver (A13c), Q1b and Q2 (the qd eigen lane), and the `jt30` mutation.
- Whether the crate's D root at alpha_0 = 2.0 sits at its noise floor (12.9): a likely cause, not tested.
- The measured fall of the S3q difference with r_norm is about 2.3 % faster in the exponent than 2 k (12.11): not explained.
- The model of 12.11 has one fitted constant per eps; an anchor-free prefactor needs the BVP star's own Z (1 - 2 m / r) - 1 at
  r = 60, which `qdstar` does not print.
- S3q is not met at the declared settings; changing the check's r_norm is a design decision (12.11).

**Recommended tasks** (for the coordinator to file; none is opened).
1. *S3q at a matched normalization radius.* What: set S3q's r_norm to 80 (or to the BVP's far node less a margin) at both eps and
   rerun it on 197d08e. Why: 12.11 shows the declared miss is the radius, and the values at 80 and 100 are below 1e-45.
   Accept: relative P_c, Z_c, M at most 1e-45 at both eps, and a mutation (r_norm 60) that reproduces 5.4e-37 and 2.1e-36.
   Depends on: #234.
2. *The qd lane of the eigen solver (planted qd lane, Q2, Q1b).* What: run P-E in the qd lane, the J table at order 56 in qd
   (Q2) and the E1 window in qd (Q1b). Why: all three were optional in 12.5 and are not done; they give sigma_0^2 in qd and
   its spread over fit choices. Accept: planted roots to 1e-50 in the qd lane, the qd sigma_0^2 within 1e-28 of the dd value,
   and `eignorm` firing in qd. Depends on: #234.
3. *A `qdtol` mutation that clears its bar by a margin.* What: a plan tolerance of 1e-17 instead of 1e-20 in `qdtol`.
   Why: the present mutation fires at 1.1 to 1.5 times the bar (12.10). Accept: the mutated omega_N, omega_M miss 1e-20 by at
   least 10 times, the unmutated run passes. Depends on: #234.
4. *Anchor-free prefactor for the S3q model.* What: print Z (1 - 2 m / r) - 1 at r = 60 and its derivative with respect to Z_c
   from the BVP star. Why: the model's constant is a measurement. Accept: M_rel(60) predicted within 10 % of 5.45e-37 at eps = +1
   and 2.1e-36 at eps = -1, and a sign-flipped prefactor that misses. Depends on: #234.
5. *Whether D's root at alpha_0 = 2.0 is a noise floor.* What: rerun the crate's D root finder with a tighter stop on the same star.
   Why: it differs from the eigen value by 9.69e-27 against 3.3e-30 for 5.6's value. Accept: the D root agrees with the eigen value
   to 1e-29, or the difference is shown to persist at the tighter stop. Depends on: #234.

### Coordinator's review (#234)

Read: the design (12.1 to 12.8), the raw README's amendments A1 to A24, the results and the diff. The files are those the
task names.

Rerun on the Mac, with a portable release build of the crate at the branch head (`cargo build --release --locked`, not
native) and `~/Source/negative-mass/.venv/bin/python -I`, from copies of the stored checkpoints, into raw
`I234-dh610/mac_review` (`run_review.sh` there):
- `--only=PE,E1,EG`: exit 0 in 3 min. Its three CHECK lines equal `run_03_eig.log`'s at every printed digit, the 31-digit
  σ₀² at both α₀ included; only the build and solve times differ.
- `--only=PE,E1 --mutate=eignorm`: exit 1, PE and E1 fail with the record's numbers.
The qd window (Q1), S3q and the other mutations were not rerun.

Rulings, as posted on the issue.
- **S3q stays not met** at the declared r_norm = 60 (2.1e-36 against 1e-45). The rows at r_norm 80 and 100 are post hoc
  and do not change the verdict; recommended task 1 becomes the follow-up, with r_norm 80 declared before it runs.
- The 2.3 % excess of the measured fall over 2k in the exponent is an open discrepancy.

Remarks.
- E1 compares the eigensolver with the crate's D root on the same star, and they share the star, J and the regular start
  (12.3). The eigensolver is independent of #194's planes and of D's root finding, not of the star.
- At α₀ = 2.0 the eigen value is 9.7e-27 from D's root on the same star but 3.3e-30 from 5.6's value. D's root may sit at its
  noise floor; this is untested.
- The qd planted lane, Q1b and Q2 are not done.

Status: *numerical evidence* for σ₀² at α₀ = 2.0 and 3.0 and for ω_N, ω_M of the qd stars.

## 13. Arclength step norm (#235)

Design, written before the pilot and every run of record (raw `I235-negative-mass-sprite2`, machine
negative-mass-sprite2; the copy `~/out235/DESIGN.md` is dated by its file time). Nothing in 13.1 to 13.7 is a result;
13.8 is filled after the runs. Status words follow AGENTS.md. Commands run from `phase2/radial/taylor_radial/` after
`cargo build --release --locked -j 4`; `RAW` is the raw folder; every run is `nice -n 10` with `RAYON_NUM_THREADS=1
OMP_NUM_THREADS=1`.

### 13.1 What is asked, and the premise

#235 asks for #194's arclength path of the phantom family (eps = -1) to reach alpha_c = 3.7 in fewer than 1370 points at the
same tolerances, with the rows at 2.0, 3.0 and 3.5 unchanged from #194's to their printed digits, and a control that
restores the full norm showing the old count. #194 (A2) stopped the family's arclength at 2.0184: 1370 points reached
3.736 in dev_02 (137 chunks of 10, 2168 s). #233 then changed the layout (`layout=1 tailbc=1`), after which ln P(r_t) =
-185.9 at every star run (11.10), so the tail unknowns are of size e^-186 = 1e-81 at most, not 1e-70 to 1e-300.

**The premise is checked first** (the pilot, 13.5): #194's arclength run to alpha_c = 3.7 on main's crate with `layout=1
tailbc=1`, default norm, counting points. If it already takes fewer than 1370 points, the change is not needed for the
issue's count; the report then gives that count and the three rows, and the change is still made only for the reason
stated in 13.2 (the comparison against the pilot's own count, which is the fair baseline, since #194's 1370 is on the
old layout). The pilot is stopped at 2 h of wall time.

`arc` took no layout options (it built `StarCfg::new`); the pilot needs them, so the one enabling edit, before the
pilot, is `cmd_arc` in `src/main.rs` building its config with `end::cfg_args(a, eps)`, which is `StarCfg::new` plus
`dmax` and, only when given, `tail`, `layout`, `tailbc`, `ext`: with none of them given the config is the same value
(13.6, check D).

**Count definition.** Points = the sum of the chunks' `points` up to and including the first chunk whose `alpha_end` is
at least 3.7 (chunks of 10 points, as #194's 137 x 10 = 1370; `track` length). Also reported: the number of path points
with alpha_c < 3.7 from `dump=1`. #194's own count to 3.7 is read from dev_02's chunk lines (first chunk end at or above
3.7).

### 13.2 The change, and why this one of the two

Where the step is set. `continuation` takes ds from the first corrector contraction theta_0 (target 0.125): the next ds
is ds sqrt(0.125 / theta_0) within [ds/2, 2 ds]. theta_0 = |dz_bar| / |dz| is measured in NLEQ-ERR's scaled norm,
weights w_i = max(floor, (|z_i| + |z'_i|) / 2), because `cont::opts` sets `Scaling::Iterates { floor: 1e-250 }` (needed
for the star solves: without it Newton stalled at 2e-24 on tail unknowns). In that norm each unknown counts relative to
its own size, so a tail P that falls by a factor e^(2 r dk) per unit change of k has a relative predictor error of order
(d ln P)^2 / 2 and can set theta_0 and so the step. The tangent itself is normalized in the plain 2-norm (|t| = 1 in
f64), in which tail unknowns do not count; the length ds is that 2-norm's. This is hypothesis 1 of section 7 (numerical
evidence is what 13.8 reports, not what this paragraph says).

**Chosen: exclude the tail from the step norm by raising the weights' floor in the arclength corrector only**
(`arcfloor=F`, default 1e-250, the present value, so the default path is the same). Unknowns below F then count in
absolute terms against F, so a tail P of 1e-40 contributes 1e-40 / F of its relative size. Newton's convergence test is
the residual (tol 1e-26 on the scaled rows), not the norm, so the tail rows are still solved; only the damping and the
contraction measure ignore them. Reasons for this and against ln P as the unknown:

- It is the library's own knob (`Scaling::Iterates { floor }`, "the size below which an unknown counts as small in
  absolute terms"). It needs one number in `cont::opts`, no change to multisolver, multishoot or multidouble, and no
  change to the star solves or the layout.
- ln P as the unknown needs a wrapper `Family` that replaces P at every node (8 lanes each, the right data included) by
  its logarithm, with the columns of the Jacobian and dF/dp scaled by P and the layout's row scales kept consistent;
  multidouble 5.1.0 has no double-double exp or ln for the back-transform in the residual, so P = exp(y) would come from
  f64 and cost the digits the rows are printed in. That is a larger change with a precision risk, for the same effect on
  the norm.
- The cost of the floor is that it cuts by size, not by field: any unknown below F is excluded, including small m and u
  at the first node (r = 1e-8; m of order 1e-24, u of order 1e-8) and P in the tail beyond where it falls to F. Their
  relative changes are smooth, so excluding them is harmless to the step; the sweep (13.4) shows whether F matters.

If multisolver's `arclength` lacked what this needs, the work would stop and say so. It does not: `ArcOpts.newton`
carries the scaling, and `continuation` passes it to the corrector unchanged.

### 13.3 Controls, planted truth first

**Planted case (before any real star), command `arcplant`.** A toy family z = (x, y), p in [0, 1], through the same
`arclength::start` and `continuation` with the same options as `cont::opts`: F1 = x - p^2, F2 = 2^232 (y - (1 -
p/2)^230). The exact branch is x = p^2, y = (1 - p/2)^230 (from 1 to 8e-70: a tail unknown that falls by 69 decades
while x is smooth). It is run at floor 1e-250 (full norm) and floor 1e-12.

| Pass rule | Statement | Why it can fail |
|---|---|---|
| P1 | at every path point of both runs |x - p^2| <= 1e-14 and |y / (1 - p/2)^230 - 1| <= 1e-9 | `plant_skew` (the check uses exponent 231) |
| P2 | points(full) >= 3 x points(floor 1e-12), both reaching p = 1 | `plant_nofloor` (the floored run uses 1e-250) |

Prediction for P2 (written before the run): relative predictor error of y over a step dp is about (115 dp)^2 / 2 to (230
dp)^2 / 2 (d ln y / dp = -230 / (2 - p)), so theta_0 reaches 0.125 at 115 dp to 230 dp of about 0.5, a step of 2e-3 to
4e-3 in p: about 250 to 500 points for the full norm; x = p^2 has relative curvature of order 1, so the floored run's
step is limited by x and by ds_max, which is at most about 30 points. If the full norm does not come out an order larger
than the floored, the mechanism of 13.2 is not what the library does, and that stops the work before any star run.

**Checks on the real runs** (the script `check235.py` in the raw folder; each exits 1 on failure):

| Check | Statement |
|---|---|
| A1 | points to 3.7 of the new path < 1370 (the issue), and < the pilot's points to 3.7 (same layout, default norm) |
| A2 | rows at 2.0, 3.0, 3.5 of the new path equal #194's printed tokens (omega 8 decimals, N and M 5 decimals) against the 30-digit rows of raw `I194-mac` (`run_09_arc.jsonl` at 2.0, `run_10_stepB.jsonl` at 3.0, `run_07_stepC.jsonl` at 3.5); and (A2b) the new path's rows at 1.5, 2.0, 2.5, 3.0, 3.5 equal the pilot's to relative 1e-20 in omega, N, M |
| A3 | the control `arcnorm_full` (floor restored) gives the pilot's chunk lines exactly (points, refused, alpha_end to all printed digits) up to the alpha_c it reaches, and so the old count |
| D | default path, option off: `tr.main` and the changed binary give the same `arc` output (timing fields aside) and the stored rows of #194 and #233 reproduce (13.6) |
| S | every chunk of every run converged (no `arc_error`, no `stalled`), and every row's fnorm <= 1e-24 |

If A2 fails at 2.0, 3.0 or 3.5 because #194 used layout 0 and this path uses layout 1 (the last printed digit of N
differs at 2.0 and 3.5 in #194 itself: its crate's N at 2.0 is 120.14872 against the stored 120.14873), that is reported
as a discrepancy with both values, and A2b, which holds the layout fixed, decides whether the norm changed the rows. A2
is not loosened.

**Mutations** (`mutate=NAME`; each run once, with its declared fire set and the effect computed before the run):

| Mutation | What it does | Fires | Silent | Expected effect |
|---|---|---|---|---|
| `arcnorm_full` | with `arcfloor` given, the floor is 1e-250 again | A1 (second clause) | A2, A2b, A3, S | the path is the pilot's: same chunk lines, the pilot's count (difference 0) |
| `arcrows_skew` | printed N of every row times (1 + 1e-6) | A2, A2b | A1, A3, S | N off by 1.2e-4 (2.0), 3.9e-4 (3.0), 5.8e-4 (3.5) = 24, 79, 116 half-units of 5e-6; omega, M unchanged |
| `arcdefault_perturb` | with the option off, theta_target 0.126 instead of 0.125 | D | A1, A2, S | the ds growth after each step is 1.004 times larger; alpha_end of chunk 1 differs from `tr.main`'s at about 1e-5 (a difference far above the 1e-15 of reproduction) |
| `plant_skew`, `plant_nofloor` | 13.3 | P1; P2 | | exponent 231 against 230: relative error of y up to 2 - 1 = 1 at p = 1; the floored run at full norm: ratio 1 against 3 |

### 13.4 The floor sweep (development, not of record)

At the pilot's layout, `arc` to alpha_c = 2.0 (the path through the fold, about 21 chunks in #194), floors 1e-30, 1e-12,
1e-6, one process each, beside the pilot. Rule written now: the floor of the run of record is the one with the fewest
points to 2.0 among those with no stalled chunk and no `arc_error` and refused steps at most those of the pilot's chunks
to 2.0 plus 2; tie to the smaller floor. If no floor shortens the path to 2.0 by at least 10% against the pilot's count
to 2.0, the hypothesis is not supported in this form: no run of record to 3.7 is made with the floor, the theta_0 traces
(`arcdiag=1`) are reported, and the report says so; ln P as the unknown is then the follow-up, not done here.

### 13.5 Runs, in order

1. **Pilot** (the premise; stopped at 2 h): `tr.wired arc eps=-1 omega=0.66 omega_to=0.45 dw=0.003
   alphas=1.5,2.0,2.5,3.0,3.5 alpha_stop=3.7 chunk=10 ds=0.05 ds_max=5 verbose=1 dump=1 layout=1 tailbc=1`, as `arc` of
   `taylor_radial.py` (#194 stage `arc`) but with #233's layout, to 3.7.
2. Planted case (`arcplant`) and its two mutations.
3. Check D: `tr.main` against the changed binary on `arc` to 1.30 at the defaults (layout 0), `arcdefault_perturb`, and
   #233's stored row at 3.5 by `step` from `ckpt_3.4.txt`.
4. The floor sweep (13.4).
5. The run of record with the chosen floor, same arguments as the pilot plus `arcfloor=F arcdiag=1`, and the control
   `arcnorm_full` with `arcfloor=F` (to 3.7 if the pilot's projected wall time to 3.7 is under 100 minutes, else to 2.0,
   where its chunk lines must equal the pilot's, and its count to 3.7 is the pilot's because the path is the same code
   at the same inputs; the report says which).
6. `check235.py` on the raw folder (A1, A2, A2b, A3, S) and under `arcrows_skew`.

Stop at 3 h of work. Failed runs are reported with their exit codes.

### 13.3a Amendment A1 (before any run of the second toy; the pilot was already running)

The planted case of 13.3, run once (`plant_01_P2_failed.jsonl`, exit 1): P1 passed (max |x - p^2| 1.8e-32, max relative
error of y 5e-27 at the floored run), **P2 failed**: 36 points at the full norm against 27 at floor 1e-12, ratio 1.33
against the required 3; the prediction of 250 to 500 points for the full norm was wrong. Cause (analysis, not yet a
measured one): in that toy y depends on p alone and F2 = y / (1
- p/2)^230 - 1 is linear in y. The first Newton step removes the predictor's whole relative error of y, so it enters
  |dz| and not
|dz_bar|; theta_0 =
|dz_bar| / |dz| stays small, and a large relative tail error makes the step longer, not shorter. In the star the tail P
depends on the smooth unknowns (k, u, m), through an exponential, so the correction of the smooth unknowns changes the
tail by a second-order term that no Newton step removes. P2 is not loosened and stays failed in the report. A second toy
carries that coupling and is the planted case for the mechanism: `arcplant toy=2`: F1 = x - p^2, F2 = y / g(x) - 1 with
g(x) = (1 - x/4)^500, p in [0, sqrt 2], branch x = p^2, y = g(p^2) (from 1 to 3e-151). Pass rules P1' (|x - p^2| <=
1e-14, |y / g - 1| <= 1e-9 at every point, both floors) and P2' (points at the full norm >= 3 x points at floor 1e-12)
are the same as P1 and P2, fixed now. The prediction: d ln g / dx = -500 / (4 - x) = -125 to -250, the tail's relative
second-order error after a step with a predictor error dx in x is (125 dx)^2 / 2 and more, against theta_target 0.125 at
|125 dx| near 0.5, dx near 4e-3, which with x'' = 2 is a step of 0.06 in p; the smooth unknown alone permits the ds_max of 5 (curvature O(1)). So the
full norm should need at least 3 times the points of the floored one. If P2' fails too, hypothesis 1 is **not supported
by a planted case** and the star sweep of 13.4 is then the only test left of it; its rule (a floor shortening the path
to 2.0 by at least 10%) is unchanged. The star sweep and the pilot run regardless: the idle cores and the pilot's own 2
h limit make waiting for P2' cost more than the sweep. The design's sentence that a failed P2 "stops the work before any
star run" is withdrawn by this amendment for the sweep (a development run, not of record) and kept for the run of
record: it is made only if the sweep's rule selects a floor, and its report names P2 and P2'.

### 13.5a Amendment A2 (before the pilot's rerun)

The pilot and the three sweep runs were started on the default build (`cargo build --release --locked -j 4`, binary
`tr.wired` and `tr.new`) at 15:42 and 15:48 and stopped by their PIDs at 15:54, with no chunk finished: the star ladder
alone (70 solves, 54 s on #194's Mac) had run 9 minutes (pilot) and 3 minutes (sweep) and was not done; the machine is a
2.4 GHz Xeon whose default build has no AVX2 (the CPU has avx2, fma, avx512f). #233's A5 found `RUSTFLAGS="-C
target-cpu=native"` 67.1% faster with the same outputs in the printed digits on a Linux host, and used it. All runs of
record use `tr.new.native`, built by `CARGO_TARGET_DIR=$HOME/out235/target_native RUSTFLAGS="-C target-cpu=native" cargo
build --release --locked -j 2` (`build_native.log`). The pilot is the same binary with the option off, so pilot, sweep,
run of record and control share one binary (A3 compares chunk lines of one binary). Check D compares the default builds
of `tr.main` and `tr.new` (the unmodified checkout and the change), and runs `tr.new.native` against `tr.new` on one
short path, to show that the native build changes no printed digit of
#194's rows. The aborted runs' files are in `aborted_default_build/`.

### 13.4a Amendment A3 (after the first sweep and the diagnostic, before the second sweep)

Result of the first sweep (floors 1e-30, 1e-12, 1e-6, `dev_01_*`): to alpha_c >= 2.0 the pilot takes 210 points (2
refused), each floor 220 points (0, 0 and 1 refused). No floor shortens the path (the rule of 13.4 asks for 10%). The
diagnostic (`arcdiag=1`, `dev_02_diag`, chunks 1 to 3, default floor) puts the corrector's scaled predictor error, per
accepted step, 43 to 86% on the P unknowns of the nodes (the largest single unknown carries 1 to 8% of it), 7 to 70% on
the u unknowns of the nodes at r of 7 to 15, and 2 to 9% on the right data P. So the error is carried by P and u over
the body edge and the tail together, not by the tail beyond 1e-6 alone, and a floor of 1e-6 leaves P in [1e-6, 1] and u
in the norm. Added before running: the floors 1e-3, 1e-2 and 1e-1 (`dev_03_*`, same command as `dev_01_*`), which
exclude P below that size from the measure, and with it the edge of the body. The rule of 13.4 is unchanged (a floor
that shortens the path to 2.0 by at least 10% against the pilot's 210 points, fewest points, tie to the smaller floor;
if none, no run of record to 3.7 with a floor). The diagnostic run was stopped at chunk 4 by its PID to free a process.
A floor this large is no longer "the tail": it measures every unknown below it in absolute terms, so the report says so.

### 13.4b Amendment A4 (before any star run of ln P)

13.2 chose the floor over ln P and 13.4 said ln P is "the follow-up, not done here". The time left (the pilot needs
about an hour more) and the diagnostic's shares (P unknowns carry 43 to 86% of the scaled predictor error) make the
other option of the issue the next test, so it is built here: `arclogp=1` runs the arclength on a wrapper family
(`src/logp.rs`) whose unknowns are y = ln P at every P unknown of the layout (left P_c, the P of each node, the right
data's P; 8 lanes each) and the other unknowns as they are; F'(y, p) = F(exp y, p), the Jacobian's columns of the P
unknowns times P, dF/dp unchanged; exp and ln are written in double-double (multidouble 5.1.0 has none). The planted run
of the wrapper (`arcplant toy=1|2 logp=1`, files `plant_toy1_logp.jsonl`, `plant_toy2_logp.jsonl`, run before this
text): P1 passes (the wrapper's path is on the exact branch: max |x - p^2| 9e-33 and 2e-27, max relative error of y
7e-30 and 2.6e-25), and the points at ln y against the plain unknown are 39 against 36 (toy 1) and 76 against 38 (toy
2): ln P does not shorten the toys' paths; the toys' P2 is not defined for it and is not read. The star rule, written
now: `arc` to alpha_c = 2.0 with `arclogp=1` at the default floor and at `arcfloor=1e-2` (`dev_04_*`); ln P gets a run
of record to 3.7 only if one of them takes at most 189 points to 2.0 (10% below the pilot's 210) with no stalled chunk
and no `arc_error`. Prediction (computed from the diagnostic before the run): P carries 65 to 85% of the squared scaled
error, so the rest is 15 to 35% of it, the scaled error falls to 0.4 to 0.6 of its value and the ds that holds theta_0
at its target grows by 1.3 to 1.6 times (ds control: theta_0 scales as ds^2 ... the error as ds^2 and ds as the square
root of the error ratio): 130 to 160 points to 2.0. A weight |ln P| is small near P = 1 (ln P = 0), which the floor of
1e-2 is there to test. The control for this change is the same mutation `arcnorm_full` (it restores the plain unknowns
and the 1e-250 floor).

### 13.4c Amendment A5 (before the theta_0 measurement)

The sweep counts and the ln P run say that a larger floor and ln P both shorten the step; the mechanism offered (a tail
P's relative predictor error is removed by the first Newton step, enters |dz| and not |dz_bar|, and so lowers theta_0)
is an inference from points and a toy. Direct measurement, `arcdiag=2` (a development option): at every accepted step of
a path (same start, same ds, same tangent) the corrector is run again with floors 1e-250, 1e-6, 1e-2 and 1e-1 (the
arclength `step` of multisolver, the same options but the floor) and theta_0 and the Newton iterations are printed
(`arc_theta_floors`). Written before the run: **at the same point and the same ds, theta_0 at floor 1e-1 is larger than
at 1e-250 at every step where both converge, with a median ratio of at least 1.2**, and the ratio rises with the floor.
If it is not, the mechanism is not what the sweep counts show and the report says so. The run: `arc ... alpha_stop=1.3
arcdiag=2` at the pilot's layout (chunks 1 to about 15, past the fold).

### 13.4d Amendment A6 (before any run with another ds_max; found in `dev_05_default_diag`, the default path to 2.0)

Neither option of the issue shortens the path (13.8): the floors lengthen it, ln P makes the steps about ten times
shorter, and the direct measurement of theta_0 at fixed point and step (A5) shows why in part. The default-path run with
`arcdiag=1` (`dev_05_default_diag`, the final source, no option) shows something else that the pilot's chunk lines do
not: from chunk 10 (alpha_c about 1.6) every step but the first of each chunk is taken at **ds = ds_max = 5**, 95 of 189
steps in all, with median theta_0 per chunk falling from 0.115 (chunk 9) to 0.074, 0.028, 0.015, 0.006 and 0.003 to
0.004 (chunks 10, 12, 14, 18, 20 to 21), against the target 0.125. The step control does not limit the path there; the
cap does. `ds_max` is the argument `ds_max=5` of `arc` (the driver of #194 passes 5), not a tolerance: the Newton
tolerance (1e-26), theta_target (0.125), theta_max (0.5), ds_min (1e-9) and the layout are untouched. This is outside
the two options the issue names, tested because the data point to it; whether `ds_max` counts as "the same tolerances"
is for the coordinator, and the report says which of the two readings each number belongs to. Prediction, computed from
the table above before any run (theta_0 grows as ds^2, so the ds that holds theta_0 at 0.125 is 5 sqrt(0.125 /
theta_0)): about 7 at chunk 10, 10 at chunk 12, 14 at chunk 14, 22 at chunk 18, and 25 to 28 at chunks 20 and 21; the
points of chunks 10 to 21 (110 of the 210) shrink by a mean factor near 3, so **points to alpha_c = 2.0 of about 135 to
150 for `ds_max` = 50 (at least 28% fewer than 210), about 150 to 160 for 20, and about 170 to 180 for 10**; `ds_max` =
50 and 20 end up close together near alpha_c = 2.0 because theta_0 then holds the step. Sweep (development): `ds_max` =
10, 20, 50 at the pilot's arguments to alpha_c = 2.0 (`dev_07_*`). Rule written now: the `ds_max` of the run of record
is the one with the fewest points to 2.0 among those with no stalled chunk, no `arc_error`, refused steps at most the
pilot's plus 4, and rows at 1.5 and 2.0 equal to the pilot's to relative 1e-20 (A2b); tie to the smaller `ds_max`; if
none is at least 10% below the pilot's 210, nothing more is run. The run of record is then `arc` to alpha_c = 3.7 with
that `ds_max`, rows at 1.5, 2.0, 2.5, 3.0, 3.5 (A1, A2, A2b, S). The control is the mutation `arcdsmax_old` (the crate
reads `ds_max` as 5 whatever is given): at the run of record's arguments and to alpha_c = 2.0 it must give the pilot's
chunk lines (A3), and its count to 3.7 is then the pilot's.

### 13.4e Amendment A7 (after the `ds_max` sweep, before the supplementary run)

Result of the sweep of A6 (`dev_07_*`): points to alpha_c >= 2.0 are **160** for `ds_max` = 10, 20 and 50 (the pilot:
210; predicted 135 to 150, 150 to 160 and 170 to 180: the prediction of at least 28% fewer for 50 is **not met**, 24%
fewer; the three equal each other, not the ordering predicted), and the rows at 1.5 and 2.0 equal the pilot's to 1.7e-30
in relative terms (A2b holds). The refused steps in those chunks are 22, 24 and 27 against the pilot's 2, and the wall
time of the last chunks is 24 s (10), 47 s (20) and 70 s (50) against the pilot's 22 s. By the rule of A6 (refused steps
at most the pilot's plus 4) **none of the three qualifies, so no run of record is made**; the rule is not loosened. One
run outside the rule is made, as supplementary and reported as such: `ds_max` = 10 (the fewest refused steps and the
smallest cap among the equal points) to alpha_c = 3.7 at the pilot's other arguments (`run_02_dsmax10`), because the
issue's acceptance counts points, not refused steps, and the coordinator may want the number. Its control is
`arcdsmax_old` at the same arguments to alpha_c = 2.0 (`ctl_arcdsmax_old`): it must give the pilot's chunk lines (A3),
so its count to 3.7 is the pilot's. Prediction for the supplementary run, from the sweep (points per unit of alpha_c
fall 24% to 2.0 and the cap binds more at larger alpha_c, where the pilot's theta_0 is lower still): 800 to 1000 points
to 3.7 against the pilot's count, with refused steps of the order of one in seven points. The binary of these two runs
is `tr.final2.native` (the source as in the worktree).


### 13.8 Results

**Answer.** Neither change of the issue shortens the path. Excluding the unknowns below a floor from the corrector's
norm (floors 1e-30 to 1e-1) makes the path to alpha_c = 2.0 5% to 14% longer than the default norm's 210 points; ln P as
the unknown makes the steps about ten times shorter. A direct measurement says why: at the same point and the same ds,
theta_0 is larger when the small unknowns are out of the norm (median ratio 1.3 to 1.6), not smaller: hypothesis 1 of
section 7 is **not supported** (numerical evidence). The premise of the issue does not hold either: the unchanged path
on #233's layout takes **1340 points** to alpha_c = 3.7, below 1370 (#194's own count at 3.7 is also 1340; the 1370 is
its count to 3.736). What limits the path from alpha_c of about 1.6 is the step cap `ds_max` = 5 of the driver, not the
norm: 95 of 189 steps to 2.0 are taken at the cap with theta_0 of 0.005 to 0.05 against a target of 0.125. With `ds_max`
= 10 the path to 3.7 takes **730 points** (-45.5%), with the rows unchanged to 1.7e-30; that is a change outside the
issue's two options, made as a supplementary run, and it costs 22 refused steps against 2 (and its wall time is 1920 s
against 3325 s, indicative). The recommendation is for the coordinator to decide whether it is the "same tolerances" the
issue means.

Commands, from `phase2/radial/taylor_radial/` after `RUSTFLAGS="-C target-cpu=native" cargo build --release --locked -j
4` (the runs used that build, 13.5a; the scripts are in the raw folder; `A` below is the pilot's argument list):

    A="arc eps=-1 omega=0.66 omega_to=0.45 dw=0.003 alphas=1.5,2.0,2.5,3.0,3.5 alpha_stop=3.7 chunk=10 ds=0.05 ds_max=5 verbose=1 dump=1 layout=1 tailbc=1"
    target/release/taylor_radial $A                                   # run_01_pilot
    target/release/taylor_radial $A alpha_stop=2.0 arcfloor=1e-6 arcdiag=1   # dev_01, dev_03: floors 1e-30 to 1e-1 (alphas=1.5,2.0)
    target/release/taylor_radial $A alpha_stop=2.0 arclogp=1 arcdiag=1       # dev_04 (also arcfloor=1e-2)
    target/release/taylor_radial $A alpha_stop=2.0 arcdiag=1                 # dev_05, the default path with the diagnostic
    target/release/taylor_radial $A alpha_stop=1.3 arcdiag=2                 # dev_06, theta_0 under several floors
    target/release/taylor_radial $A alpha_stop=2.0 ds_max=10 arcdiag=1       # dev_07 (10, 20, 50)
    target/release/taylor_radial $A ds_max=10                                # run_02_dsmax10
    target/release/taylor_radial $A alpha_stop=2.0 arcfloor=1e-6 mutate=arcnorm_full   # ctl_arcnorm_full
    target/release/taylor_radial $A alpha_stop=2.0 ds_max=10 mutate=arcdsmax_old       # ctl_arcdsmax_old
    target/release/taylor_radial arcplant toy=2 floor=1e-12 [logp=1] [mutate=plant_skew|plant_nofloor]
    python3 check235.py count|rows|same|conv|cmp ...                   # in the raw folder; ./make_summary.sh makes checks.txt and summary.txt

(`alphas`, `alpha_stop` and `chunk` of the development runs are in each script; check D is `arc` at the defaults with
`alphas=1.10 alpha_stop=1.10` and `step eps=-1 layout=1 tailbc=1 hmax=0.05 dlnk=0.25 restart=<I233 ckpt_3.4.txt>
alphas=3.5`.)

Raw `I235-negative-mass-sprite2` (negative-mass-sprite2; every number below is in `summary.txt` and `checks.txt` of that
folder, made by `make_summary.sh` from the files there). All runs of record are one thread, `nice -n 10`, the native
build (13.5a). Status of every statement: **numerical evidence** unless stated. No claim here is that a result is new.

**Premise (the pilot).** `layout=1 tailbc=1`, default norm, `arc` to alpha_c = 3.7: exit 0, 3325 s, **1340 points** to
the first chunk end at or above 3.7 (chunk 134, alpha_end 3.702213), 2 refused steps, 134 chunks of 10. #194's dev_02
(layout 0, an earlier Newton) reached 3.7 at **1340 points** too (chunk 134, alpha_end 3.708968, 2 refused); its 1370 is
the count to 3.736 (137 chunks). So the issue's bar "fewer than 1370 points to alpha_c = 3.7" **is met by the unchanged
path** (1340 < 1370), before any change. The layout of #233 does not change the count. At 2.0 both take 210 to 230
points (the pilot 210, dev_02 230). The rows of the pilot at 2.0, 3.0 and 3.5 equal #194's printed digits (A2: all nine
tokens, relative differences 0 to 1.7e-30 against the 30-digit rows of raw `I194-mac`; `checks.txt`). The step cost:
3325 s for 1340 points is 2.5 s per point on this machine (native build).

**Planted case (13.3, A1).** P1 passes for both toys and for the ln P wrapper (the path is the exact branch: max |x -
p^2| 1.8e-32 and 2.5e-32 at the full norm, max relative error of y 6e-29 and 5e-28). **P2 fails, in both toys**, as
`plant_skew`'s and `plant_nofloor`'s runs show:

| toy | full norm | floor 1e-12 | ln P | ratio full / floored | P2 (>= 3) |
|---|---|---|---|---|---|
| 1 (y depends on p) | 36 points, 7 refused | 27 points, 15 refused | 39 points, 0 refused | 1.333 | **fails** |
| 2 (y depends on the smooth unknown x) | 38 points, 6 refused | 37 points, 19 refused | 76 points, 0 refused | 1.027 | **fails** |

The prediction of 250 to 500 points (toy 1) and of at least 3 times (toy 2) was wrong: the toys do not show a tail that
sets the step.

**The floor sweep (13.4, A3).** Points and refused steps to the first chunk end at or above alpha_c = 2.0, the pilot 210
and 2:

| floor | points | refused | median ds | median theta_0 |
|---|---|---|---|---|
| 1e-250 (the pilot; theta and ds from the default-path run `dev_05`) | 210 | 2 | 5.00 | 0.031 |
| 1e-30 | 220 | 1 | 4.64 | 0.048 |
| 1e-12 | 220 | 0 | 4.24 | 0.058 |
| 1e-6 | 220 | 0 | 3.71 | 0.075 |
| 1e-3 | 230 | 0 | 3.59 | 0.078 |
| 1e-2 | 230 | 0 | 3.42 | 0.083 |
| 1e-1 | 240 | 0 | 3.07 | 0.071 |

No floor is 10% below the pilot; every floor is longer (+5% to +14%). By the rule of 13.4 no run of record to 3.7 is
made with a floor, and none was.

**ln P as the unknown (A4).** `arclogp=1`, to 2.0, stopped by its PID after 4 and 5 chunks: alpha_c = 1.0754 (default
floor) and 1.0774 (floor 1e-2) at the end of chunk 4 and 5, where the pilot is at 1.1834 (chunk 4). About a tenth of the
pilot's alpha_c per chunk. The scaled predictor error is then 99.9% on the u unknowns (it was 75% on P, 12% on u, 13% on
the right data's P). The rule (at most 189 points to 2.0) is not met and no run of record was made; the predicted 130 to
160 points is refuted.

**The predictor error and theta_0 (A3, A5).** In the default-path run to 2.0 (189 steps, `dev_05`), the corrector's
scaled predictor error is 74.8% on the P unknowns of the nodes, 12.4% on u of the nodes and 12.8% on the right data's P
(the largest single unknown carries a median 2% of it, at most 8.2%). At the same point and the same ds (`arcdiag=2`, 63
steps to alpha_c 1.33, `dev_06`), theta_0 against the default floor has the median ratio 1.33 (floor 1e-6), 1.59 (1e-2)
and 1.51 (1e-1), larger at 48, 58 and 57 of the 63 steps. **A5's prediction** (ratio above 1 at every step and a median
of at least 1.2 at 1e-1, rising with the floor) **holds for the median and fails for "every step" and "rising"** (6 of
63 steps are below 1 at floor 1e-1, the smallest ratio 0.78, and 1e-1 is below 1e-2). The direction is that the tail's P
error lowers theta_0 when it is in the norm: excluding it raises theta_0 and shortens the steps, the opposite of
hypothesis 1 (section 7).

**What binds (A6).** In the default path to 2.0 (`dev_05`), the steps taken at ds = ds_max = 5 are 0 of 36 (chunks 1 to
4), 0 of 36 (5 to 8), 23 of 36 (9 to 12), 32 of 36 (13 to 16) and 40 of 45 (17 to 21): 95 of 189. The median theta_0 of
those groups is 0.093, 0.111, 0.049, 0.014 and 0.005 against the target 0.125. From alpha_c of about 1.6 the cap, not
the step control, sets the step. With the cap raised (`dev_07`):

| ds_max | points to 2.0 | refused | alpha_end | steps at the cap (chunks 13 to 16) | median theta_0 (chunks 13 to 16) | wall of the run |
|---|---|---|---|---|---|---|
| 5 (the pilot; theta and cap from `dev_05`) | 210 | 2 | 2.011843 | 32 of 36 | 0.014 | 505 s (`dev_05`, 21 chunks) |
| 10 | 160 | 22 | 2.011062 | 29 of 36 | 0.040 | 496 s |
| 20 | 160 | 24 | 2.061455 | 2 of 36 | 0.094 | 512 s |
| 50 | 160 | 27 | 2.064860 | 0 of 36 | 0.094 | 535 s |

Points fall 24% (the prediction for 50 was at least 28%: **not met**), by the same amount at 10, 20 and 50; the rows at
1.5 and 2.0 equal the pilot's to 1.7e-30. The refused steps rise from 2 to 22 to 27, and the wall time of the runs to
2.0 does not fall (496 to 535 s for 16 chunks against 505 s for the pilot's 21): the saving in points is paid in refused
steps. By the rule of A6 (refused at most the pilot's plus 4) no `ds_max` qualifies.

**Supplementary run, `ds_max` = 10 to 3.7 (A7; outside the rule of A6, not one of the issue's two options).**
`run_02_dsmax10`: exit 0, 1920 s, **730 points** to the first chunk end at or above 3.7 (chunk 73, alpha_end 3.712092),
22 refused steps (all by chunk 16; none after 2.0), against the pilot's 1340 points, 2 refused, 3325 s: **-45.5% in
points, -42.3% in wall time** (indicative: the pilot ran beside three or four other processes, this run beside two or
three). A7's prediction of 800 to 1000 points is not met (730). The rows at 1.5, 2.0, 2.5, 3.0 and 3.5 equal the pilot's
to a relative 0 to 1.7e-30 (A2b, bar 1e-20, 15 of 15 tokens) and the nine tokens at 2.0, 3.0, 3.5 equal #194's printed
digits (A2). No stalled chunk, no `arc_error`, every row's fnorm below 1e-24 (S). The control `arcdsmax_old` (the crate
reads `ds_max` as 5): `ctl_arcdsmax_old`, exit 0, 21 chunks, **identical chunk lines to the pilot's** (A3, 0 of 21
differ), 210 points to 2.0, rows relative 0. The control ran to 2.0 as A7 says, not to 3.7: its count to 3.7 is the
pilot's 1340 because the path is the same code at the same inputs, not a measurement.

**Controls and mutations** (each run once; fire set declared in 13.3 and A1 to A7):

| Mutation | Declared fire set | Observed (`checks.txt`) | Computed effect | Observed effect |
|---|---|---|---|---|
| `arcnorm_full` (floor given, restored) | A1 second clause; silent: A2, A2b, A3, S | A1 second clause FAIL (exit 1); A3, A2, A2b ok | the pilot's path: 0 chunk lines differ, count 210 at 2.0 | 21 of 21 chunk lines equal, 210 points, rows relative 0 |
| `arcdsmax_old` (cap read as 5) | A1 second clause; silent: A3 | A1 second clause FAIL (exit 1); A3 ok | the pilot's path | 21 of 21 chunk lines equal, 210 points, rows relative 0 |
| `arcrows_skew`, through `step` at 3.5 | A2 | A2 FAIL (exit 1) at N only | N off by 5.8e-4 = 116 half-units; omega, M unchanged | 578.11085 against 578.11027 (5.8e-4); omega, M ok |
| the checker's `--mutate=rows_skew` on the control's rows | A2, A2b | A2 FAIL at 2.0 N; A2b FAIL at 1.5 and 2.0 N (exit 1) | 2.0: 1.2e-4 = 24 half-units; relative 1e-6 | 120.14884 against 120.14872; relative 1.00e-06 |
| `arcdefault_perturb` | D | D FAIL (exit 1), 5 of 7 lines differ | alpha_end of chunk 1 differs by about 1e-5 | 1.083695 against 1.083754: 5.9e-5 (a factor 6 larger; the fire is the same) |
| `plant_skew` | P1 | P1 false in both toys (exit 1) | relative error of y up to 1 | 1.1 |
| `plant_nofloor` | P2 | **not readable**: P2 fails unmutated in both toys | ratio 1 against 3 | 1.000 (unmutated 1.333 and 1.027) |

D (default path, option off): `tr.main.native` (f402220) against the changed binaries (`tr.new`, `tr.final`, `tr.theta`,
`tr.final2`, all `.native`): `arc` to 1.10 at layout 0 (7 lines) and #233's `step` row at 3.5 from `ckpt_3.4.txt` (4
lines), **0 lines differ** in each of the four pairs, timing fields aside; the row at 1.10 equals the stored 30-digit
row of `I194-mac` and the row at 3.5 equals `run_11_s1.jsonl` of `I233-dh610`. The default-path diagnostic run `dev_05`
equals the pilot's 21 chunk lines.

**Acceptance (the issue's three criteria, and the design's checks).**

| Criterion | Result |
|---|---|
| Fewer than 1370 points to alpha_c = 3.7 | **Met by the unchanged path: 1340** (pilot; #194's dev_02 also 1340 at 3.7; its 1370 is the count to 3.736). The issue's two changes: no floor shortens the path (220 to 240 against 210 points to 2.0), ln P lengthens it; no run to 3.7 under either; **not met**. Supplementary `ds_max` = 10: **730** (-45.5%), met, outside the two options |
| Rows at 2.0, 3.0, 3.5 unchanged from #194's to their printed digits | **Met**: pilot 9 of 9 tokens, supplementary run 9 of 9; supplementary run against the pilot 15 of 15 tokens to 1.7e-30 |
| A control that restores the full norm shows the old step count | **Met for the controls run**: `arcnorm_full` and `arcdsmax_old` give the pilot's chunk lines (21 of 21) and 210 points at 2.0; to 3.7 not measured (13.8, run above) |
| D (default path bit for bit, option off) | Met: 0 of 4 pairs differ; the stored rows of #194 (1.10) and #233 (3.5) reproduce to all 30 digits |
| S (no stall, no `arc_error`, fnorm <= 1e-24) | Met in the pilot and in the supplementary run |
| P1 (planted, solution on the exact branch) | Met, three toys' runs; **P2 (planted mechanism) not met**, both toys |

**Disagreements with the design and with the text above.** (1) 13.3's P2 prediction failed for both toys. (2) The
default build was too slow (A2). (3) A5's prediction holds for the median only. (4) A6's prediction for 50 (28% fewer)
is not met (24%); the order of the three caps is not the predicted one. (5) `arcdefault_perturb`'s predicted effect
(about 1e-5 in chunk 1's alpha_end) is off by 6: 5.9e-5; it fires either way. (6) `plant_nofloor` cannot be read: P2
fails unmutated. (7) `arcrows_skew` was run through `step` at 3.5 (a single row, 116 half-units as computed), not
through `arc`; A2b under the mutation is the checker's own `rows_skew`. (8) The issue's wording "fewer than 1370 points
to 3.7" compares a count to 3.7 with #194's count to 3.736. (9) The design sentence that a failed P2 stops the work
before any star run was withdrawn in A1 for the sweep; the runs of record were never made under a floor. (10) The
control for the supplementary run went to 2.0, not to 3.7 (A7). (11) A7's prediction (800 to 1000 points) is not met:
730. (12) A3, A4, A5, A6 and A7 each extend the design after data; each is dated and written before the run it names.

**What multisolver lacks for the issue as worded.** `Scaling::Iterates { floor }` can exclude unknowns only by their
size. An exclusion of a named set (the tail's P and nothing else) would need a per-unknown weight in the scaling or in
`ArcOpts`; a column scaling by a wrapper family does not give it, since the scaled norm is invariant to a rescaling of
an unknown. The measurement above says that such an exclusion would not help (theta_0 rises when P leaves the norm); no
library change is asked for.

**Files changed** (`phase2/radial/taylor_radial/`): `src/cont.rs` (the floor option `arcfloor`, `arcdiag`, the ln P path
`arclogp`, the mutations `arcnorm_full` and `arcdefault_perturb`), `src/main.rs` (`arc` takes `layout`, `tailbc`,
`tail`, `ext` through `end::cfg_args`, flags `arcfloor`, `arcdiag`, `arclogp`, the mutations `arcrows_skew` and
`arcdsmax_old`, the command `arcplant`), `src/arcplant.rs` (new), `src/logp.rs` (new). With none of the new options and
mutations given, `arc`, `step` and the rows are byte-identical to `main` at f402220 apart from timing fields (check D,
`checks.txt`).


### Coordinator's review (#235)

Read: the design (raw `DESIGN.md`, before the runs of record), amendments A1 to A7 (each before the run it names), the
results, the report's list of what failed and the diff. The files are those the task names: the crate's `cont.rs` and
`main.rs`, the new `arcplant.rs` and `logp.rs`, and this section. The one line added at hypothesis 1 of section 7 is the
coordinator's. The message of commit 42f21c2 lists the step cap `ds_max` among the options added; `ds_max` was already an
option of `arc`, and the commit adds only its mutation `arcdsmax_old`.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, the crate built from the
branch with `-C target-cpu=native`), into raw `I235-negative-mass-sprite2/mac_review` (`run_review.sh` there):
- `run_checks.sh` on a copy of the folder: `checks.txt` equals the record's line for line, every exit code included.
  `check235.py` reads #194's log at the sprite's path `~/raw235/r/I194-mac`, so it was run with `HOME` mapping that path
  onto the raw clone. The checker is not portable as written.
- Check D: `arc` to 1.10 at the defaults on the branch's crate gives the sprite's `d1_main` and `d1_final` lines, 0 of 7
  differ, on another architecture; with `mutate=arcdefault_perturb`, 5 of 7 differ and the check exits 1, as recorded.
No path to 2.0 or 3.7 was rerun.

Ruling on `ds_max`. The issue asks for fewer points "at the same tolerances" through one of two named changes. The step cap
is a step control, not a tolerance on the solution (the Newton tolerance, theta targets, ds_min and the layout are
unchanged). But it is neither of the two changes, and the run broke A6's refused-step rule (22 refused against the pilot's
2). So `ds_max` = 10's 730 points to 3.7 stand as a supplementary result, outside the acceptance, and adopting it is a
follow-up.

Remarks.
- The acceptance's first line is met by the unchanged path (1340 < 1370), because the issue compared a count to 3.7 with
  #194's count to 3.736. The issue's question, whether the step norm sets the step, is answered no: hypothesis 1 is not
  supported, and theta_0 is larger with the small unknowns out of the norm.
- P2, the planted mechanism, failed in both toys at its declared threshold, and the threshold was not changed.

Status: *numerical evidence*.
