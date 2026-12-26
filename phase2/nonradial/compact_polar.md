# #6: polar scans and κ_eff on compact phantom stars

Status: **numerical evidence**. At three compact phantom stars (max |2m/r| = 0.11, 0.24, 0.38) the real-γ polar scans at
l = 2, 3 have no sign change of D(γ) on 100 log-spaced points in [10⁻³, 300], which reaches 29 to 975 times the
point-mass rate. `verify_polar.py`'s residual check passes on all three stars at the script's own radii, and fails at
the wall for a reason that is the check's, not J's. Every D is scipy's `PolarProblem`; the crate cannot build these
stars.
Every number is in `compact_polar_output.txt` (made by `python compact_polar.py report` from the raw folder
`negative-mass-raw/I6-mac`, README first with the criteria, the planted cases and the mutations, declared before the
runs of record).
No sentence here claims novelty.

## Answer

| issue criterion | result |
|---|---|
| `verify_polar.py`'s residual check passes on a compact background | **pass on 3 of 3** (T10 star, radii 0.3 to 6): worst 3.25e-7, 3.12e-7, 3.01e-7 against the weak-field bar 7e-7. It **fails at the wall** (6.2e-6, 7.5e-5, 1.2e-4 on T10; 4.3e-3 on #10's own star) |
| scans at each star reach above the point-mass rates at l = 2, 3 | **yes**: 143, 479, 975 times (l = 2) and 29, 96, 195 times (l = 3), 0 sign changes at all six |
| a weak-field star through the same driver reproduces the existing result | **yes**: 100 + 91 stored scan points to 9.4e-9, κ_eff table to 8.7e-9, `mini_bs.py` σ = 0.119519 − 5.35×10⁻⁵ i, `verify_polar` lines |
| sign of κ_eff − κ_c per star, or a growing mode | **tabulated**: positive at all 31 γ in 5 of 6 (star, l) cases; **negative for γ ≤ 4.4×10⁻³ at α₀ = 1.30, l = 2** (9 of 31), through a pole of q_int at γ = 6.43×10⁻³. No growing mode: κ_eff − κ_ext > 0 at all 31 γ in all six cases |

1. **No growing polar mode at l = 2, 3 for compact phantom stars up to |2m/r| = 0.38** (*numerical evidence*, real γ
   only, the grid caveat of RESULTS.md §7 applies: a pair of roots closer than the 14 % step is excluded only by the
   smoothness of ln|D|, whose largest step is 0.38).
2. **The weak-field statement "κ_eff > κ_c at every γ" does not extend to the most compact star at l = 2.** There
   q_int(γ → 0) < g, so κ_eff − κ_c = s²/(q_int − g) is negative at small γ. This is not an instability: the mode
   condition is κ_eff = κ_ext (D = 0), and κ_eff − κ_ext ≥ 4.5×10⁻⁷ at every γ, with D < 0 throughout. The large-R
   threshold −(l+1)/R is also off from κ_c by 5 to 27 % here (R = r_m/|M| = 8 to 35).
3. **The crate does not cover these backgrounds.** There is no crate-against-scipy cross-check on a compact star.

## What was run

Stars: the phantom family in the central lapse, `phantom_follow.py` on #10's steps (R = r_s + 30/k). "T8" is #10's star
(BVP tolerance 1e-8), "T10" the same star re-solved at 1e-10 (4148 to 4993 mesh nodes, rms 1e-10), the background of
every scan.
T8 equals #10's printed ω, N, M, max |2m/r| at α₀ = 1.10 and 1.30, and ω at 1.20.

| α₀ | ω | N | M | max \|2m/r\| | R | r_s | r_half | r_m (φ₀ = 10⁻⁹) | γ_PM, l = 2 | γ_PM, l = 3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1.10 | 0.431253 | 2.0373 | −0.9504 | 0.110 | 60.0 | 22.5 | 15.6 | 33.30 | 2.104 | 10.52 |
| 1.20 | 0.422999 | 7.3267 | −3.1925 | 0.240 | 64.3 | 32.1 | 24.8 | 43.30 | 0.6265 | 3.132 |
| 1.30 | 0.432827 | 15.0674 | −6.5015 | 0.381 | 72.4 | 39.9 | 32.2 | 51.69 | 0.3076 | 1.538 |
| control | 0.7603 | 0.015744 | −0.014580 | 6.8×10⁻³ | 60 | 10.2 | | 24.11 | 137.2 | 685.9 |

γ_PM(l) = (l−1) l (l+1) (l+2) / 12 / |M|. Not run: α₀ = 1.15 and 1.25 (snapshots kept), α₀ > 1.30.

## `verify_polar.py` (criterion 1)

`verify_polar.check` as it stands (FD step h = 1e-4), s ∈ {0.05, 0.7, 5}, l = 2, 3, seed 0 in the script's order. Bar:
every residual ≤ 7×10⁻⁷ (RESULTS.md §1), y″ control ≥ 10⁻⁵ on tt, rr, ang_tr, KGR, KGI.
"IVP" is background.py's equations integrated by DOP853 (rtol 10⁻¹³) from T10's central data: a solution of the same
equations, not the star (it differs from T10 by 8 % in the lapse at the wall), so it cannot carry a scan.

| α₀ | set | T8 | T10 | IVP |
|---|---|---|---|---|
| 1.10 | A: r = 0.3, 1.5, 3, 6 | 3.24e-7 pass | **3.25e-7 pass** | 5.81e-7 pass |
| 1.10 | B: wall (7.8 to 22.5) | 2.33e-4 fail | 6.16e-6 fail | 2.11e-5 fail |
| 1.20 | A | 3.60e-7 pass | **3.12e-7 pass** | 4.48e-7 pass |
| 1.20 | B (12.4 to 32.1) | 5.40e-4 fail | 7.55e-5 fail | 5.30e-5 fail |
| 1.30 | A | **1.02e-6 fail** | **3.01e-7 pass** | 6.44e-7 pass |
| 1.30 | B (16.1 to 39.9) | 4.31e-3 fail | 1.23e-4 fail | 1.39e-4 fail |

- The scans use T10. #10's T8 star fails set A at α₀ = 1.30 (1.0e-6) and the wall at all three; the cause is the cubic
  Hermite interpolant of `solve_bvp` on a mesh of 10⁻² at the wall.
- The wall residual on T10 and on the IVP background is limited by the check's fixed h = 1e-4. (tt) at r_half, s = 0.05,
  l = 2, against h (`fd_sweep`, equal to `check` at h = 1e-4 to 0.0):

| α₀ | star | h = 1e-3 | 3e-4 | 1e-4 | 3e-5 | 1e-5 |
|---|---|---|---|---|---|---|
| 1.10 | T10 | 6.5e-5 | 5.8e-6 | 8.1e-6 | 4.8e-5 | 4.8e-4 |
| 1.10 | IVP | 5.5e-5 | 5.1e-6 | 3.8e-7 | 1.2e-5 | 5.8e-4 |
| 1.20 | T10 | 2.2e-4 | 8.9e-6 | 1.8e-5 | 3.7e-5 | 2.2e-5 |
| 1.20 | IVP | 1.2e-5 | 7.3e-7 | 3.3e-6 | 1.4e-4 | 8.4e-4 |
| 1.30 | T10 | 7.4e-4 | 2.8e-6 | 1.1e-4 | 1.1e-3 | 1.4e-2 |
| 1.30 | IVP | 1.5e-5 | 9.4e-7 | 1.3e-5 | 1.8e-5 | 2.4e-3 |

  The minimum over h is 3.8e-7 to 9.4e-7 on the IVP background (bar 7e-7), 2.8e-6 to 8.9e-6 on T10. The V shape in h is
  the signature of truncation plus rounding of the FD J′, and the check passes at the script's radii: the wall failure
  is the check's resolution, not an error in J.
  `verify_polar_exact.py` (#8) checks the same equations in exact arithmetic for any background that solves the
  background equations, and is independent of the star.
- D(T8)/D(T10) − 1 at γ = 1, 10, 100 (l = 2): 1.5e-10 to 5.0e-9 at all three stars, same sign. The difference between
  the two backgrounds is 10⁻⁹, far below the 10⁻⁴ variant spread, so which background the scans use does not matter for
  D.
- Weak-field control, same code: worst 5.17e-7 (stored 6.3e-7 for tt; rounding-limited, platform-dependent), controls
  equal the stored lines to the printed digits, rth, ang_tr, KGR equal them to 5 %.

## Scans (criterion 2)

100 log-spaced γ ∈ [10⁻³, 300], rtol 10⁻¹⁰, φ_cut 10⁻⁹ (`scan_growing.py`'s settings), T10, two workers per scan, wall
times at load 5 to 24.

| α₀ | l | \|M\| | γ_PM | reach (× PM) | sign changes | D at 10⁻³ | D at 300 | max \|Δ ln\|D\|\| | wall |
|---|---|---|---|---|---|---|---|---|---|
| 1.10 | 2 | 0.9504 | 2.104 | 143 | 0 | −7.10e-2 | −6.04e-10 | 0.38 | 23 min |
| 1.10 | 3 | | 10.52 | 29 | 0 | −1.00e-1 | −1.55e-9 | 0.38 | 17 min |
| 1.20 | 2 | 3.1925 | 0.6265 | 479 | 0 | −5.48e-2 | −4.24e-10 | 0.38 | 26 min |
| 1.20 | 3 | | 3.132 | 96 | 0 | −8.01e-2 | −1.14e-9 | 0.38 | 21 min |
| 1.30 | 2 | 6.5015 | 0.3076 | 975 | 0 | −4.25e-2 | −3.53e-10 | 0.38 | 34 min |
| 1.30 | 3 | | 1.538 | 195 | 0 | −6.86e-2 | −1.00e-9 | 0.38 | 24 min |

Control (weak field, stored grids): l = 2 100 points, max |D/D_stored − 1| = 9.4e-9; l = 3 the 91 points with γ ≤ 300,
1.2e-9; D < 0 at all.

**Convergence** (`convergence.py`'s variants: base, rtol 10⁻¹², φ_cut 10⁻¹² (r_m = 40.9, 51.1, 59.8 against 33.3, 43.3,
51.7), R × 1.25, r₀ = 3×10⁻³) at γ ∈ {10⁻³, 0.03, 0.3, 1, 3, 10, 40, 137}: D < 0 in all five variants at all 8 γ for all
six cases; the spread over the four variants at the same r_m is 1.3×10⁻⁴ to 2.0×10⁻⁴ (weak field: ≤ 2.6×10⁻⁴; bar 10⁻³).

## κ_eff (criterion 4)

31 γ ∈ [10⁻⁴, 150], T10, units |M| = 1, `kappa_eff.py`'s formulas. κ_eff − κ_c = s²/(q_int − g) holds to 3.2e-9 or
better, and κ_c(R) = −g(R) to 4e-16.

| α₀ | l | R = r_m/\|M\| | κ_c(R) | −(l+1)/R | n(κ_eff − κ_c > 0) | κ_eff − κ_c at 10⁻⁴ | min(κ_eff − κ_ext) |
|---|---|---|---|---|---|---|
| 1.10 | 2 | 35.03 | −9.198e-2 | −8.563e-2 | 31 of 31 | +2.89e-6 | +2.95e-6 |
| 1.10 | 3 | 35.03 | −1.197e-1 | −1.142e-1 | 31 of 31 | +5.86e-5 | +5.87e-5 |
| 1.20 | 2 | 13.56 | −2.665e-1 | −2.212e-1 | 31 of 31 | +7.61e-7 | +9.95e-7 |
| 1.20 | 3 | 13.56 | −3.323e-1 | −2.949e-1 | 31 of 31 | +1.62e-5 | +1.64e-5 |
| 1.30 | 2 | 7.950 | −5.204e-1 | −3.774e-1 | **22 of 31** | **−5.83e-8** | +4.47e-7 |
| 1.30 | 3 | 7.950 | −6.137e-1 | −5.032e-1 | 31 of 31 | +7.73e-6 | +8.13e-6 |

- α₀ = 1.30, l = 2: κ_eff − κ_c < 0 at the nine γ from 10⁻⁴ to 4.4×10⁻³, > 0 from 7.1×10⁻³. q_int has a pole at γ =
  6.430×10⁻³ (`qpole`, post hoc, not a declared criterion): 1/q_int crosses 0 smoothly while 1/q_ext = −3.1, and D =
  −4.17×10⁻² there. The sign change is the pole's, not a zero of q_int − q_ext.
- The mode condition D = 0 ⟺ q_int = q_ext ⟺ κ_eff = κ_ext. κ_eff − κ_ext > 0 at all 31 γ in all six cases, and the scan
  agrees (no sign change).
- Weak-field control: the l = 2 table equals `kappa_eff_l2_w0.7603.csv` (q_int, q_ext, κ_eff, κ_ext) to 8.7e-9.

## Planted truth, controls and mutations

Run alone, each fires its check (effects computed in development runs before they were declared; README table):

| | check | result |
|---|---|---|
| P1 | a planted root at γ = 6.5319×10⁻³ through the scan's analysis (α₀ = 1.30, l = 2) | found, 3.5e-14 relative, root-like |
| P2 | a planted pair at 0.99 and 1.01 times a level-1 midpoint | level 0 sees 0, level 1 sees 2, in the intervals that hold them |
| `mini_bs.py` | published QNM through the same `PolarProblem` | σ = 0.119519 − 5.35×10⁻⁵ i (paper 0.1195 − 5×10⁻⁵ i) |
| `verify --mutate=eps` | ε flipped in J | worst residual 2.0 (bar 7e-7) |
| `verify --mutate=omega` | ω × 1.001 in J | 2.4e-2 |
| `scan --mutate=jump` | one D × 10³ | max \|Δ ln\|D\|\| 7.03 (bar 1.0) |
| `scan --mutate=gmax` | scan stops at 0.5 × PM | reach 0.50 (bar 1.25) |
| `kappa --mutate=qext_sign` | q_ext on its growing branch | κ_eff − κ_ext ≤ 0 at 16 of 31 γ |
| `planted --mutate=coarse` | level 1 not evaluated | finest level sees 0 (needs 2) |
| `report --mutate=stale` | every stored reference × 1.01 | 8 of 8 control lines fail |

The planted cases test the scan's detection and refinement, not the solver's response to a physical mode; that is
`mini_bs.py`.

## Defects and discrepancies found

- **The crate cannot build these stars.** `taylor_polar star` panics "no bracket of the central amplitude" at α₀ = 1.10
  to 1.30. `star.rs`'s `bracket_pc` scans φ_c ∈ [0.008, 0.03] in steps of 10⁻⁴; the overshoot window of a thin-wall star
  is about 10⁻⁵ wide (at α₀ = 1.30 the star is at φ_c = 0.018806, and the shot is class "+" at 0.01880 and at 0.01885).
  The coordinator is filing it. Not changed.
- **#10's BVP stars fail the residual check at the wall** (4.3e-3 in tt, rr at α₀ = 1.30, l = 2) and at the script's own
  radii at α₀ = 1.30 (1.0e-6 against 7e-7). The tolerance-1e-10 star passes the latter. Nothing in #10's results depends
  on the check.
- The stored `verify_polar_output.txt` has tt = 6.3e-7 and rr = 5.2e-7 at the weak-field l = 2; this Mac gives 5.2e-7
  and 3.8e-7 (controls, rth, ang_tr, KGR equal to the printed digits). These residuals are limited by rounding of the FD
  J′ and vary by 20 % between platforms; the bar 7e-7 sits within that noise.
- RESULTS.md §6 item 4 and Paper II's Discussion say the star supplies κ_eff > κ_c. That holds for the weak-field star
  and for five of the six compact cases, not at α₀ = 1.30, l = 2 (above). The large-R reading "κ < κ_c ≈ −(l+1)/R" is
  also not valid at R = 8 to 35 (κ_c differs from −(l+1)/R by 5 to 27 %).
- The development runs (`dev/`) are not part of the records. The dev `jump` mutation (grid γ ≤ 3) gave a step of 6.97,
  the record (γ ≤ 300) 7.03: different grids.

## Proposed text (not applied)

**`phase2/nonradial/RESULTS.md` §7**, replace "Weak-field stars only (|M|/R ~ 3×10⁻³). Nothing here says what happens
for compact phantom stars." by:

> - Weak-field stars (|M|/R ~ 3×10⁻³) in §3 to §5. For compact phantom stars, #6 (`compact_polar.md`) scans l = 2, 3 at
>   α₀ = 1.10, 1.20, 1.30 (max |2m/r| = 0.11, 0.24, 0.38; M = −0.950, −3.193, −6.502) on 100 log-spaced γ ∈ [10⁻³, 300],
>   which reaches 29 to 975 times the point-mass rate: no sign change of D at any of the six scans, D < 0 throughout, in
>   five variants. *Numerical evidence.* Real γ only. Not covered: complex s, l ≥ 4, α₀ > 1.30 (|2m/r| up to 7.5 on the
>   branch of `radial/RESULTS.md` §7), the axial sector, and the canonical compact family. The scans are scipy's; the
>   crate cannot build these stars (thin-wall bracket).

and add to §4 (κ_eff): "For compact stars κ_eff − κ_c is not positive at every γ: at α₀ = 1.30, l = 2 it is negative for
γ ≤ 4.4×10⁻³ and changes sign through a pole of q_int at γ = 6.43×10⁻³. The mode condition is κ_eff = κ_ext, and κ_eff −
κ_ext > 0 at all 31 γ (`compact_polar.md`)."

**`phase2/RESULTS.md`** (Non-radial stability), replace the last bullet's "compact phantom stars," and add:

> - Compact phantom stars (#6): polar l = 2, 3 at α₀ = 1.10, 1.20, 1.30 (max |2m/r| up to 0.38): no growing mode on γ ∈
>   [10⁻³, 300] (29 to 975 times the point-mass rate); κ_eff − κ_ext > 0 at all 31 γ. κ_eff − κ_c is negative at small γ
>   for α₀ = 1.30, l = 2 (through a pole of q_int), so "κ_eff > κ_c" is a weak-field statement. *Numerical evidence.*

**Paper II**, Sec. *Non-radial stability*, after the κ_eff paragraph (the existing "never supplies the κ < κ_c" sentence
stays for the dilute star):

> For compact phantom stars (|2m/r| up to 0.38, $|M|$ up to 6.5 in units of the scalar mass) the polar scans at
> $\ell=2,3$ again show no growing mode, over a range of $\gamma$ that contains the point-mass rate by factors of 29 to
> 975. Here $\kappa_{\rm eff}>\kappa_c$ no longer holds at every $\gamma$ ($\ell=2$ at the most compact star,
> $\gamma\lesssim4\times10^{-3}$); what matters is that $\kappa_{\rm eff}$ stays above the exterior's decaying-solution
> value $\kappa_{\rm ext}$, which it does at every tabulated $\gamma$.

and in the Discussion replace "Extending the non-radial scans … to compact phantom stars, where …" by the same sentence
minus "compact phantom stars" and add "Compact phantom stars up to $|2m/r|=0.38$ were scanned at $\ell=2,3$ with the
same result; stars beyond that and complex growth rates remain open."

## Recommended tasks

1. **Complex-s windings for the compact stars.** What: the argument-principle boxes of #5 (Re s ∈ [0.1, 2], |Im s| ≤
   2.5, with planted pairs) on α₀ = 1.30, l = 2, 3 (T10). Why: this note covers real γ only. Acceptance: count 0 in each
   box with the planted pair recovered at guard 1 and `--guard=all`, and a mutation that fires. Depends on: none; the
   cost in scipy is the open question, and the crate fix would cut it.
2. **Axial positivity on the compact phantom stars.** What: V_ax = e^ν [l(l+1)/r² − 6m/r³ + 4πε(ρ − p_r)] > 0 for α₀ =
   1.10 to 4.0. Why: §7's axial result is weak-field. Acceptance: r²V_ax/(α² l(l+1)) ≥ 1 − 10⁻⁶ on the grid at every
   star, a flipped-sign mutation that fires. Depends on: none (cheap).
3. **Stars beyond α₀ = 1.30.** What: this driver at α₀ = 1.5 (max |2m/r| 0.69), 2.0 (1.6), 3.0 (4.1), l = 2, 3. Why: the
   issue's range stops at 0.4; the branch is radially stable to 7.5. Acceptance: the criteria of this note, with
   `verify` at set A on T10. Depends on: none (`stars --targets` takes the values; the cost per scan grows with r_m).
4. **Halve the scan step** (397 points) at α₀ = 1.30, l = 2, 3, as #5 did for the weak-field star, to exclude pairs
   closer than 14 %. Acceptance: sign counts equal at the last two levels and a planted pair found. Depends on: none
   (about 1.5 h on two lanes).
5. **Higher l at α₀ = 1.30** (l = 4, 5, 6; γ_PM = 1.9 to 21). Acceptance: this note's criteria at each l. Depends on:
   none.
6. **Crate against scipy on a compact star.** Once the bracket of #6's finding is fixed: D at γ = 1, 10, 100, 300 on α₀
   = 1.30, l = 2, 3 in both evaluators and the J-table check of #192. Acceptance: agreement to 10⁻⁸ or a named
   difference. Depends on: the crate issue.
   2026-12-24: the bracket is fixed (#355); γ = 1, 10, 100 at l = 2 on α₀ = 1.10 to 1.30 are compared with scipy in
   `taylor_polar.md`, "Thin-wall stars (#355)". γ = 300, l = 3 and the J-table check of #192 are still open.

## Files

| file | role |
|---|---|
| `compact_polar.py` | the driver: `stars`, `starrows`, `verify`, `dcmp`, `scan`, `kappa`, `conv`, `planted`, `minibs`, `qpole`, `report`; imports `phantom_follow.py`, `background.py`, `polar_solver.py`, `verify_polar.py`, `mini_bs.py`, `dg_spectrum/common.py` |
| `compact_polar_output.txt` | `python compact_polar.py report` on the raw data; exits 1 when a criterion fails (here 0) |
| `compact_polar.md` | this note |

Raw folder `negative-mass-raw/I6-mac`: README (criteria, mutations, amendments), `stars/snap` (the BVP snapshots),
`data/` (scan CSVs and JSON, κ tables, convergence JSONL, verify, planted), `logs/` (every run, `rec_NN_*`), `dev/`
(development runs), `pilot/` (the pilot's scratch scripts and their reruns).
Re-run: `RAW=<raw>/I6-mac python run_records.py main` then `post` (in the raw folder) and `python compact_polar.py
report`.

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I6-mac-review`, 392f8f71), with criteria declared before any rerun:
- **Reruns.** `report` reproduces `compact_polar_output.txt` unchanged. `dcmp a1.10` in a scratch copy of the raw folder
  reproduces its three D_T8 and D_T10 values bit for bit.
- **Own parse.** `ind6.py` reads the six scan CSVs: 100 points each, D < 0 throughout, no sign change. It reads the six κ
  tables: κ_eff − κ_c < 0 at 9 of 31 γ for α₀ = 1.30, l = 2 only, and κ_eff − κ_ext ≥ 4.47e-7. Each mutation fires.
- **Reported.** At γ = 300, |D| is 3.5e-10 to 1.5e-9. The sign there rests on the five convergence variants and on T8
  against T10 (2.6e-10 relative at γ = 100).
- **Applied.** The proposed text is in `RESULTS.md` §4 and §7, in `phase2/RESULTS.md` and in Paper II (Sec. 5 and the
  Discussion).
- **Follow-ups.** The thin-wall bracket is #355. Recommended tasks 1 to 6 are #366 to #371.

*Update from #369 and #370* (`compact_polar_370.py`, output `compact_polar_370_output.txt`; raw `I370-win`; *numerical evidence*): at
α₀ = 1.30 the scans at l = 4, 5, 6 have no sign change of D, reaching 65, 27.9 and 13.9 times γ_PM, with C1 (spread 2e-4) and K1
passing and κ_eff − κ_c > 0 at all 31 γ. At l = 2, 3 the 397-point grid (step quartered) has no sign change at 100, 199 or 397 points,
reproduces #6's stored D to 8.6e-8 and 2.7e-9 on another machine, and finds a planted root pair 2.5 steps wide at three places
where the 100-point grid misses two of them.

*Update from #366 (coordinator; `compact_polar_zero366.py`, output `compact_polar_zero366_output.txt`; **numerical evidence**,
not yet independent):* the polar determinant D(s) of the α₀ = 1.30 star at l = 2 has a zero off the real axis with a positive real part,
s₁ = 9.92681e-5 + 0.0190681 i (and its conjugate), found where #366's box n1 (left edge Re s = 1e-4) passed 7e-7 from it, and a
second, s₂ = 6.8925e-7 + 0.2154688 i, found from box n3b's count of 2 (both zeros lie in Re s ∈ [0, 2e-4], none in [−1e-3, 0]). It is the same
to 7 digits under #6's five convergence variants and to 2e-10 with the Zerilli start moved 2, 4 and 8 times farther out, and winding2
counts exactly one zero in Re s ∈ [5e-5, 1.5e-4], Im s ∈ [0.018, 0.020] (planted check passes). s₂ is equally stable under the variants and the Zerilli start, but at its tiny Re s the growing and decaying Zerilli
solutions differ by only e^0.004 at the start radius, so its sign rests on the solver's continuation of the outgoing condition. They would be
oscillatory l = 2 polar instabilities with growth rates 9.9e-5 and 6.9e-7 at frequencies 0.019 and 0.215 (units of the scalar mass), in the small-s range where κ_eff < κ_c at this star
(§κ_eff). The real-axis scans of #6, #369, #370 stand (no real zero); the statement "no growing polar mode" at this star does not. The
solver is #6's (polar_solver), so an independent code is needed before this is relied on.

*Update from #502 (numerical evidence, same solver; `compact_polar_track502.md`):* s₁ is followed from α₀ = 1.30 to 1.25 in steps of 0.01 and is a
growing oscillatory mode at every star (Re s from 9.93×10⁻⁵ to 1.09×10⁻⁴, Im s from 0.0191 to 0.0229, growing at all 8 variants, spread ≤
2.9×10⁻¹⁰; a winding2 count with a planted zero finds exactly one zero in the box around it at each of 1.29 … 1.25). κ_eff − κ_c at γ = 10⁻⁴ is
negative only at α₀ = 1.30 among these stars (+8.4×10⁻⁹ at 1.29, +3.0×10⁻⁷ at 1.25), so the sign of κ_eff − κ_c at small γ does not mark where
s₁ grows. Re s does not reach 0 on this interval; where it does is not known. s₂ (Re s = 6.9×10⁻⁷ at 1.30) was not followed: its determinant has
a zero narrower than 10⁻⁵ on a plateau of 4×10⁻³, and the secant is lost within a step of 0.0025. The coordinator's Mac reproduces s₁ at α₀ =
1.25 from #6's own snapshot to 7×10⁻¹⁰.

*#366's box coverage (raw `I366-win`, c5968373):* on the laptop, winding2 at α₀ = 1.30 finished only the boxes near the axis: n1b_l2
(Re s ∈ [2e-4, 0.1], |Im s| ≤ 0.23) has no zero, n3b_l2 (Re s ∈ [−1e-3, 2e-4], Im s ∈ [0.01, 0.23]) has two (s₁ and s₂), and the box
around s₁ has one; their planted checks pass. The large boxes (Re s up to 2, Im s up to 2.5 at ℓ = 2, 3, and Im s up to 10) and the strips
reaching Im s = 2.5 did not finish an edge in 8 h each (R_s up to 1300 near the scalar thresholds Im s = 1 ∓ w), so this star has **no
statement about complex modes away from the axis**; the `--guard=all` reruns and winding2's mutations were not run on this star.

*Update from #505 (numerical evidence, same solver; `compact_polar_onset505.md`):* s₁ is followed on α₀ ∈ [1.10, 1.51] (59 stars; at the 53
stars of this task a winding2 count with a planted zero finds exactly one zero in the box around it). It is a growing oscillatory mode at every
star, growing at all 8 variants (spread ≤ 5.0×10⁻¹⁰): Re s is 1.44×10⁻⁴ at 1.10, 1.09×10⁻⁴ at 1.25, 9.93×10⁻⁵ at 1.30 and 5.41×10⁻⁵ at 1.51,
and Im s falls from 0.0528 to 0.0098. Re s does not change sign on this interval, so the onset is not located; above 1.51 one D evaluation
takes 145 to 340 s and the track was given up at 1.56. A line through the top stars reaches Re s = 0 near α₀ = 1.75; that is an extrapolation
of a slope that is not constant. The statement "no growing polar mode" does not stand at 1.10, 1.20 or 1.30 for complex s; the real-axis
scans stand. At ℓ = 3, α₀ = 1.30, winding2 finds N = 2 zeros in Re s ∈ [−10⁻³, 10⁻³], Im s ∈ [0.005, 0.3] (planted check passes, `misplant`
fails it); the lower, s = 4.18×10⁻⁵ + 0.0397 i, is polished and growing, the upper (Im s ≈ 0.259) is not polished. The coordinator's Mac
reproduces s₁ at α₀ = 1.10 from #6's own snapshot to 3×10⁻⁹.

*Update from #512 (numerical evidence, same solver; `compact_polar_dilute512.md`):* s₁ is followed from α₀ = 1.10 down to 1.0575 (15 stars
after the start). It is growing at all 8 variants at every star (spread ≤ 6.6×10⁻¹⁰): Re s rises from 1.44×10⁻⁴ at 1.10 to 1.66×10⁻⁴ at
1.0575, Im s from 0.0528 to 0.0862. A winding2 count with a planted zero finds +1 in the box around s₁ at each of the 15 stars (`misplant`
fails it). The track is lost at 1.055 (secant, at the minimum step); boxes at 1.0575, 1.0550 and 1.0525 count +1, and a box of width
6×10⁻⁴ in Re s and 2.5×10⁻³ in Im s at 1.0550 holds a zero, so the loss looks like the secant's. The secant's basin around s₁ is narrow:
at α₀ = 1.08 starts 10⁻⁴ away converge to s₁ (the coordinator's Mac reproduces the root to 3×10⁻¹⁴), starts 3×10⁻⁴ away can escape. The
dilute star (α₀ = 1.00958) is not reached. #5's two boxes at the dilute star count 0 again (#5's commands, and this task's star); a line
through the lowest stars puts s₁ at Re s ≈ 2×10⁻⁴, Im s ≈ 0.13 to 0.19, inside one of them, so the extrapolation fails or s₁ leaves before
the dilute star; this is not decided. At ℓ = 3, α₀ = 1.30, the upper zero is polished, s = 1.3609×10⁻⁶ + 0.258711 i (|D| 1.2×10⁻⁹, spread
over 8 variants 7.6×10⁻¹², growing).

*Update from #517 (numerical evidence, same solver; `compact_polar_restart517.md`):* the zero of the lost star 1.0550 is s₁: s = +1.675×10⁻⁴ +
0.08971 i (spread over 8 variants 6.9×10⁻¹⁰). The restart follows s₁ to α₀ = 1.0175, s = +2.314×10⁻⁴ + 0.2537 i, 10 stars with a CB box counting
+1 at each and a spread of at most 1.2×10⁻⁹. s₁ is growing at every star. Im s₁ crosses 0.23 at α₀ ≈ 1.0196, so #512's extrapolation of s₁ into
#5's `n1_l2` is not supported. The star 1.0125 is given up at 7200 s: the dilute star is not reached and s₁'s position there is not known, so
#5's count of 0 there is neither confirmed nor contradicted. A box sweep at 1.0175 over Re −10⁻² to 0.1, Im 0.01 to 0.23 counts +1, in Re −10⁻²
to −10⁻³, Im 0.12 to 0.23; that zero is not s₁ and is not identified. The coordinator's Mac reproduces s₁ at 1.0175 and 1.03 to 10⁻¹⁴.


*Update from #520 (numerical evidence, same solver continued along a complex-rotated ray; `compact_polar_branch520.md`):* s₁ stays
a growing zero of the physical-sheet D down to α₀ = 1.0128, s = +2.102×10⁻⁴ + 0.31931 i, where Im s is 1.008 (1 − ω), above the branch point
of k₋ = √(1 + (s + iω)²). Between 1.0128 and 1.0125 Re s changes sign (−5.97×10⁻⁵ at 1.0125): the zero crosses the cut Re s = 0 onto the other
sheet of k₋ and decays (Re s = −2.61×10⁻² at 1.0100). The physical-sheet boxes count +1 at 1.0128 and 0 at every star from 1.0125 to 1.0100
(Re s ≥ 10⁻⁴), and the θ = 0 determinant vanishes at the ray root of 1.0128 only. So s₁ does not reach the dilute star (α₀ = 1.0096), which
is consistent with #5's count of 0 there. The coordinator's Mac reproduces both roots to 10⁻¹⁵ and both box counts with fresh caches
(`negative-mass-raw/I520-mac-review`). An independent code is #501.

*Update from #501 (numerical evidence; `indep_polar501.md`):* an independently written solver (own derivation, Chebyshev collocation,
bordered Newton) finds the ℓ = 2 zero at α₀ = 1.30, s = 9.926839×10⁻⁵ + 0.01906807 i (2.7×10⁻⁸ from #366's), and s₁ at 1.10,
s = 1.441502×10⁻⁴ + 0.05283095 i, with Re s > 0 at six grids each. It shares the model, the snapshots, the gauge and the Moncrief
form of the outgoing condition, and makes no winding count. The coordinator's Mac reproduces both roots to 10⁻¹⁵ and a finer grid
to 5×10⁻¹¹ (`negative-mass-raw/I501-mac-review`).

*Update from #528 (numerical evidence; `indep_polar501_count.md`):* the argument principle of #501's determinant counts +1 in
Re s ∈ [5×10⁻⁵, 1.5×10⁻⁴], Im s ∈ [0.018, 0.020] at α₀ = 1.30 and in the box of the same shape around s₁ at 1.10, at two resolutions each,
and a trace integral agrees; the coordinator's Mac reproduces both and counts +1 in a box 20 times taller reaching Re s = 10⁻⁵
(`negative-mass-raw/I528-mac-review`). The planted ℓ = 3 check of #501's solver fails (5.9×10⁻⁶ and 5.0×10⁻⁴ from #6's mini-star zeros
at L = 60, falling with L; Newton stalls at L ≥ 70 on conditioning), so #512's ℓ = 3 zeros are not yet checked independently (#531).

*Update from #531 (numerical evidence; `indep_polar501_ell3.md`):* an equilibrated Newton solve does not rescue the planted ℓ = 3 check:
it converges at none of L = 70, 80, 90 for either mini-star zero, because σ_n/σ_1 of the collocation matrix sits at the double-precision
floor (2×10⁻¹⁷ to 3×10⁻¹⁷) over about 10⁻³ in s near the zero; the loss begins between L = 60 and 62. The option leaves the default path
unchanged (the coordinator's Mac: the α₀ = 1.30 root equal in every digit, `negative-mass-raw/I531-mac-review`). A contour locator or
extended precision is #532; the ℓ = 3 zeros still rest on #6's solver.

*Update from #532 (numerical evidence; `indep_moment532.md`):* #501's stored mini star (`own_star` solved to R = 60) has no
background beyond r = 60. The spline's last cubic continues there, so u(70) = −2.947 against −0.528 on the same star solved to
R = 130, and the outer condition at R = 60 leaves an error of 9.5×10⁻³ in u at r = 60 (3.4×10⁻⁷ at r = 50). Every mini-star cell at
L > 60 of #528 and #531 therefore ran on a wrong background. On the R = 130 star (its M equals #6's mini star to 4×10⁻¹²) the double
Newton still does not converge at (L, N) = (70, 631), so #531's floor attribution holds there; a binary128 residual with the double LU
as preconditioner converges. It reaches #6's s_3a to 9.2×10⁻⁷ at L = 70 and 1.9×10⁻⁶ at L = 80, so the planted gate of 10⁻⁶ holds in
1 of 6 cells; s_3b and L = 90 do not converge, and the double contour first moment fails at L ≥ 70. The zero is ill-conditioned in
this discretization: the slope of σ_min along s is 6.6×10⁻¹², 9×10⁻¹⁴ and 8×10⁻¹⁶ at L = 60, 70, 80, and a 10⁻¹¹ change of the
background or a 10 % change of N moves it by 5×10⁻⁷ to 4×10⁻⁶. The coordinator's Mac and rpi5 reproduce the record table, the
background checks and two binary128 cells (`negative-mass-raw/I532-mac-review`). The ℓ = 3 zeros at α₀ = 1.30 still rest on #6's
solver.

*Update from #541 (numerical evidence; `indep_bg541.md`):* a mini-star background solved by binary128 collocation agrees between
outer radii 120 and 150 to 3.3×10⁻¹⁶. #6's own star equations, integrated node to node over it, agree to 1.7×10⁻¹⁵ (the coordinator's
Mac, `negative-mass-raw/I541-mac-review`). On it, #501's binary128 Newton meets the planted gate for s_3a in all 12 cells
(5.4×10⁻⁸ to 6.1×10⁻⁷ from #6's zero at L = 70 and 80), with replicate spreads 9.6×10⁻¹⁰ (L = 70) and 1.5×10⁻⁷ (L = 80, all in Re s).
The L = 70 offset of 6.1×10⁻⁷ is common to every replicate and is attributed to the box's truncation. #532's larger spreads came from
its old backgrounds. A smooth 10⁻¹¹ change of u moves the zero by 4.5×10⁻¹², while the same size alternating at the stored nodes moves
the Newton's limit by 2×10⁻³, so the zero is sensitive to node-scale structure of the background (#542). #6's own method reproduces its
s_3a and s_3b to 4.6×10⁻¹² and 2.9×10⁻¹² over star, matching radius and tolerance. The α₀ = 1.30 ℓ = 3 zeros are #544.

*Update from #544 (numerical evidence; `indep_ell3_544.md`):* #501's independent solver finds both ℓ = 3 zeros at α₀ = 1.30 in double
precision at L = 50 to 70: s = 4.180438895×10⁻⁵ + 0.03969344329 i and s = 1.360890525×10⁻⁶ + 0.2587111369 i. They lie 3.4×10⁻¹⁰ and
3.8×10⁻¹⁰ from #6's, both with Re s > 0 in all 32 converged cells, Re s 4.3×10⁴ and 2.8×10³ times the replicate spread. The ℓ = 2 control
and the `qsign` and `ell` mutations behave as declared. Limits: every start came from #6's values. The snapshot rows share #6's star.
The 3×10⁻¹⁰ offset, mostly in Im s, does not fall with L and is unexplained. At L = 30 neither zero converges.

*Update from #547 (numerical evidence; `indep_ell3_547.md`):* from a grid of 206 starts at (L, N) = (50, 451) that uses none of #6's
values, #501's solver finds both zeros, from starts 0.0042 and 0.0036 away, with 14 and 11 hits. The grid was cut 58 starts short by
the compute cap (rows Im s 0.786 to 0.996 not run). Two further points pass the declared stability rule between L = 50 and 60:
c03 = 3.05×10⁻⁸ + 0.387770 i and c04 = 2.42×10⁻⁹ + 0.512637 i. Their Re s is 3 and 0.25 times the stability bar 9.8×10⁻⁹, so their
sign is not resolved, and they rest on two resolutions and one tail. They are candidates, not zeros (#548).

*Update from #548 (numerical evidence; `indep_ell3_548.md`):* #547's grid is complete (264 starts) and finds no further point. c03 is
stable from L = 50 to 60 to 2×10⁻¹³, with Re s = 3.05×10⁻⁸ above ten times its spread. #6's own needle polish converges to it
5.6×10⁻¹⁰ away (|D| 8×10⁻¹⁰), growing, while #6's secant ladder does not. Against it: at L = 40 it moves by 3.7×10⁻⁷ (the known zeros
move by 2.4×10⁻⁷ and 4.9×10⁻⁸ there too), and 4 of its 8 variant roots miss #512's |D| bar. So c03 is a third growing ℓ = 3 candidate
at α₀ = 1.30, not yet a zero (#549). For c04, #6's solver finds no root on either route, and its sign is not resolved.

*Update from #549 (numerical evidence; `indep_ell3_549.md`):* #6's determinant scatters by 1.1×10⁻⁸ near c03 at integrator
tolerance 10⁻¹⁰, which is #512's |D| bar and accounts for the four variant roots that missed it. At tolerance 10⁻¹² it scatters by
1.9×10⁻⁹, and all eight variant roots meet the bar, agreeing to 1.9×10⁻¹³ with Re s > 0. So c03 = 3.0539×10⁻⁸ + 0.387770 i is a third
growing ℓ = 3 zero at α₀ = 1.30, found by both solvers. Along c04 #6's |D| has a minimum 3×10⁻⁵ times its surroundings. A root lies
6×10⁻¹⁰ above c04 in Im s, with Re s = +2.42×10⁻⁹ in all eight variants, equal to #501's to 1.6×10⁻¹⁴. Its sign is still not resolved
by #548's declared rule, which uses the complex spread 7.7×10⁻⁹. The two solvers share the star snapshot and the equations; the
agreement between variants is a spread, not an enclosure.

*Update from #550 (numerical evidence; `indep_ell3_550.md`):* a third α₀ = 1.30 star, from binary128 collocation at R = 80, lies
3.5×10⁻⁸ from the snapshot and 2.9×10⁻¹⁰ from #533's own star. On it and the other two backgrounds, c03 has Re s = +3.0539×10⁻⁸ and
c04 has Re s = +2.4245×10⁻⁹ to +2.4248×10⁻⁹, positive in all 8 values. The spread over backgrounds at a fixed grid is at most
7.8×10⁻¹⁴. So by #550's declared rule (the same sign on all three backgrounds) c04 is growing too. #548's rule, whose spread is set by
the shift of Im s, still fails for c04. Not met: one variant (`v:phi_cut`) cycles from one of the two new starting offsets, and the
registered floor mutation did not fire on the new star. The spreads are over choices, not enclosures.

*Update from #518 (numerical evidence; `compact_polar_follow518.md`):* followed along α₀ with #6's solver, c03 stays growing at 14
of 15 accepted stars from 1.51 down to 1.15. Its Re s falls from +3.05×10⁻⁸ at 1.30 to +2.3×10⁻¹⁰ at 1.175 (that star's class is
undetermined), then rises to +8.9×10⁻⁹ at 1.15. No star in (1.175, 1.20) passed the |D| bar, so whether Re s touches or crosses zero
there is not decided. A ring at 1.1812 puts a zero within 10⁻⁸ of Re s = 0. The upper zero stays growing at 9 stars from 1.30 to 1.10,
with Re s falling from 1.36×10⁻⁶ to 2.7×10⁻⁷. Extrapolated, it reaches zero near α₀ ≈ 1.08; that is not a result. Caveat: the planted
continuation P4, which the issue required to pass first, failed its phase check C3 (0.39° and 0.32° against 0.2°), with the cause open
(#551).

*Update from #551 (numerical evidence; `compact_polar_touch551.md`):* C3's miss has a cause. #6's `q` integrates the Riccati equation
on the real axis and lands on the wrong branch for Re s below about −4×10⁻³. A ray-integrated `q_ref` brings P4a and P4b to 0.005°,
and the declared mutation restores the miss. The declared rule C3X was not met in one clause (X10a): the production error is a band in
Re s, not monotone. It does not move roots near Re s = 0 (they agree to 7×10⁻¹⁴ at 1.30, 1.20, 1.175). It reaches the class only
through compass rings that dip to Re s ≈ −2×10⁻². On a finer grid c03's Re s is +2.3×10⁻¹⁰ (1.1750), +5.0×10⁻¹¹ (1.1781),
+6.1×10⁻¹³ (1.1812) and +2.5×10⁻¹⁰ (1.1875). Seven of eight variants agree in Re s to 2×10⁻¹⁸ at 1.1812; the eighth (`phi_cut`) has no
resolved root, so that star is undetermined. Whether Re s touches zero or crosses it twice near α₀ ≈ 1.181 is open. The classes at
1.1750, 1.1781 and 1.1875 use a secant start declared after data were read (route 3, planted-checked). The registered rule classes
only 1.2000.

*Update from #552 (numerical evidence; `compact_polar_upper552.md`):* the upper ℓ = 3 zero stays growing on all 12 stars of
two chains, 1.0688 to 1.1000 and 1.3000 to 1.5100, with ring winding +1 at rtol 10⁻¹⁰ and 10⁻¹². Up to 1.51, Re s stays between
1.29×10⁻⁶ and 1.37×10⁻⁶. Going down, Re s falls to +4.2×10⁻⁹ at 1.0750 (Im s 0.5078, 1 − ω 0.5567) and rises again to
+1.1×10⁻⁷ at 1.0688 (Im s 0.5331, 1 − ω 0.5520). So #518's extrapolated sign change near 1.08 does not happen. Between 1.0750
and 1.0688 there is no star, so a touch or a short crossing there is open. The chain stops at 1.0656, where the guess lies 0.002
below the branch point, above the compass ring's guard. That makes this a second dip of a growing ℓ = 3 zero toward Re s = 0,
after c03's near 1.181, both below the scalar threshold. #553's hypothesis allows a touch or a positive minimum there, but not a
crossing. c04 was not run (compute cap). The step rule below 0.0125 (amendment A6) was approved after 1.0750 was read.

*Update from #554 (numerical evidence; `realaxis554.md`):* a real-frequency resonance code tests #553's hypothesis H. It
shares with #6 and #501 only the background stars and #501's coefficient module, and uses no determinant or complex root finder.
- At α₀ = 1.30 the four ℓ = 3 resonances have widths equal to the stored Re s to a relative 8×10⁻⁶ or better, with a negative
  time delay (growing), all below 1 − ω.
- At c03's four stars (1.1750 to 1.1875) and the upper zero's three (1.0875 to 1.0688), the delay is negative at every star.
  The radiative coupling g changes sign: between 1.1781 and 1.1812 (interpolated zero 1.18088) and between 1.0750 and 1.0875
  (1.0767 to 1.0775).
- The ratio Re s / g² varies by ±6 % over c03's stars and ±19 % over the upper zero's, while Re s varies about 400-fold.

So both dips are **touches**, Re s ∝ g² ≥ 0, not crossings, as H's P3 predicted for c03. No star lies at g = 0. The width test
does not test the energy balance L_GW / (2|E|), since |E| was not computed. Misses: the planted `window` mutation (amended with
`window3`, which fires), and the scalar Robin-sign mutation `kappa`, which no check at r_far = 110 can see. The spreads are over
fit choices and numerical variants, not enclosures.

*Update from #555 (numerical evidence; `count555.md`):* #554's code was run with the gravitational-wave component closed by a
reflecting wall. Trapped modes are the real frequencies in (0, 1 − ω) that do not move between five walls.
- At ℓ = 3 the trapped modes match the growing zeros one for one: 4 = 4 at α₀ = 1.30 and 1 = 1 at 1.10, each within its
  leading-order bar.
- All 19 trapped modes found for ℓ = 2 to 5 have negative energy (negative delay). None has positive energy.
- At ℓ = 2 the counts differ. The rule misses s₁, whose width (Re s ≈ 1e-4) equals the clustering tolerance; a planted broad mode
  reproduces the miss. It also finds two modes per star with no known zero: σ = 0.3397 and 0.4619 at 1.30, 0.3551 and 0.5633
  at 1.10. Under H each is a growing zero the complex searches missed (#560).
- Predictions for ℓ = 4 and 5 are registered on #555: 4 and 3 growing zeros at 1.30, 1 and 1 at 1.10, with their Im s.
- Misses: the wall and variant checks fail at 1.30 for ℓ = 2 and 5, the raw shifted-wall control fails at 1.30 ℓ = 2, and the
  mutations `kappa` and `bgshift` (under `lval`) do not fire.

*Update from #560 (numerical evidence; `ell2cand560.md`):* #555's four ℓ = 2 trapped modes with no known zero are growing zeros.

| mode | α₀ | Re s | real-axis code (#554) | #6's D | #501's determinant |
|---|---|---|---|---|---|
| L2a | 1.30 | 2.16×10⁻⁸ | growing | found | found |
| L2b | 1.30 | 2.24×10⁻¹¹ | growing | not found (0 of 18 starts) | found |
| L2c | 1.10 | 3.17×10⁻⁷ | growing | found | found |
| L2d | 1.10 | 2.13×10⁻⁸ | growing | found | not found (0 of 6 starts) |

Im s values are 0.33974, 0.46189, 0.35508 and 0.56332. All three codes read the same snapshots, and #554's and #501's share
`indep_polar501_bg` and `_coef`. L2b's Re s is below the star-to-star move #533 recorded, so its sign rests on the snapshot. With
these, the ℓ = 2 growing zeros below 1 − ω and the negative-energy trapped modes agree at both stars, apart from s₁, which #555's
rule cannot see (its width ≈ the clustering tolerance). The two misses go to #561.

*Update from #556 (numerical evidence; `ellscale556.md`):* #555's nine registered ℓ = 4 and 5 modes are all growing in #554's
code, with negative delay. At α₀ = 1.30 there are four at ℓ = 4 (Re s 2.19×10⁻⁵, 1.81×10⁻⁶, 2.1×10⁻⁸, 1.5×10⁻⁸) and three at
ℓ = 5 (1.32×10⁻⁵, 2.0×10⁻⁶, 5.7×10⁻⁹). At 1.10 there is one of each (5.2×10⁻⁸, 2.17×10⁻⁵). None is below the 10⁻¹¹ floor.
#6's D finds the two fastest ℓ = 4 zeros at rtol 10⁻¹², with Re s equal to the real-axis values to a relative 4×10⁻⁶. Float64
suffices at ℓ = 4. Re s does **not** fall with ℓ: a step in ℓ changes it by a factor of 0.19 to 6.1, so the compact-source law
(σR)^(2ℓ+2) (#556's issue, not part of H) fails at every registered mode. Misses: RP as declared (A3 adds RP-L, which passes),
the known-mode control at 1.30 ℓ = 2 n1, and `p3_registered`, which is not needed at these widths.

*Update from #557 (numerical evidence; `energy557.md`):* the energy of the perturbation is computed from the second-order action,
independent of the time delay that #555 used for its sign. The Noether current is conserved symbolically. At three complex zeros of
#6's solver, 2 Re s E(<R) + F(R) = 0 holds at five radii to 9.4×10⁻⁸, 7.8×10⁻⁸ and 2.7×10⁻⁵ (bar 10⁻⁴), and mutations fail it.

| quantity | result at the 21 modes (α₀ = 1.30, 1.10; ℓ = 2 to 5) |
|---|---|
| sign of E | negative at all 21 |
| phantom scalar's share of E | 0.75 to 1.00 (split in #6's gauge) |
| golden rule −4 L_out/(2E) against Re s | 0.9999 to 1.0079 |
| A1 (within a factor 3 at 11 of 12 known modes) | met at its limit: 110l2n3 fails only the settled test |

The factor 4 comes from writing the real standing wave as the outgoing mode plus its incoming partner. It was fixed on the planted toy
after the toy's first P2 failed, and before any real-axis run. The order of the four ℓ = 3 rates at 1.30 is reproduced. They fall
because the radiated amplitude per unit energy falls ×2.9×10⁶ from n1 to n4, while the flux factor σ² (ℓ+2)!/(ℓ−2)! rises ×167.
Why it falls is not derived (#563). The polished zeros differ from the stored ones by 1–3×10⁻⁶ relative in Re s.

*Update from #558 (numerical evidence; `gzero558.md`):* stars at the coupling's two zeros and in the upper zero's dip. No family
changes sign. η = ρg² holds with ρ between −0.32 and −0.38, but η and g come from the same code. In the table, S is #554's code and
D is #6's D with route 3.

| α₀ | D class | Re s (S) | g |
|---|---|---|---|
| 1.0719 | growing | 3.50×10⁻⁸ | −3.3×10⁻⁴ |
| 1.0771 | growing | 7.97×10⁻¹¹ | 1.5×10⁻⁵ |
| 1.0781 | growing | 1.73×10⁻⁹ | 6.8×10⁻⁵ |
| 1.18088 | undetermined (below D's 10⁻¹³ floor) | 2.17×10⁻¹⁶ | 2.4×10⁻⁸ |

E < 0 at all four. The golden rule gives 1.0000 at the three upper stars, but its check E0 fails at 1.18088, so the energy numbers
there are not validated. A `kappa` check now fires (K3 at r_far = 28, a contrast bar set after K2's data). Four mutations did not
fire: P3 `synth_noisyroot`, E `drop_H0F`, E `Ecut3` and M `r2_nocenter`. Whether the minimum is exactly 0 needs the next order in g
(#564).

*Update from #559 (numerical evidence; `chain559.md`):* c03 below α₀ = 1.15 and c04 both ways from 1.30. Neither has a sign change.
- **c03:** growing by the root rule and the delay sign at 1.15, 1.1375 and 1.1344. At 1.1344, Im s = 0.5533 is 0.9608 of 1 − ω = 0.5759.
  The chain stops at its window guard, 0.97 (1 − ω), so P4 holds as far as tested but is not scored to the threshold (#565).
- **c04:** growing by the delay sign at seven stars from 1.2469 to 1.3031, and by the root rule at 1.3000 only. The other six stars'
  box counts were skipped for budget. Its g changes sign between 1.2500 and 1.2750 with η < 0 throughout, a third touch.

E < 0 and the golden rule gives 1.0000 at the five stars where #557's code ran. D and S share the snapshots, `tail_coef`, the
coefficient matrix and the `r_edge` rule. Misses:
- the chain checks F4, C3, F7 and F11;
- K2/K3 at c04;
- the E mutations `drop_H0F` and `Ecut3`, which did not fire;
- #549's c04 estimate is not a root of D.

*Update from #561 (numerical evidence; `miss561.md`):* the four ℓ = 2 zeros L2a to L2d grow (η < 0, delay < 0) on #529's own star
and #550's builder as well as on the snapshot. L2b's η is −2.2431×10⁻¹¹, −2.2433×10⁻¹¹ and −2.2433×10⁻¹¹, which moves by 10⁻⁴ of
itself, so its sign does not rest on the snapshot (this corrects #560's caveat). A +10⁻⁹ shift of η flips L2b only. Neither
one-solver miss is closed:
- **L2b in #6's D:** its zero sits about 7×10⁻¹⁰ i above #501's root, 3.3 fitted widths. Route 3 steps along the imaginary axis,
  where its basin is |y| < 1, so the starts lie outside it. The planted needle's checks DS (rms 0.688) and DP (108 of 144) fail.
- **L2d in #501:** the iteration ends at Re s ≈ 10⁻⁵ from 12 of 12 starts, a floor that grows with the grid. A planted pole on the
  same grids is recovered to 10⁻¹⁵, so it is not yet decided whether this is a floor or a missing zero.

Both go to #566.

*Update from #565 (numerical evidence; `thresh565.md`):* c03 is followed from 1.1344 down to 1.1281 and grows by the root rule and the
delay sign at all four new stars.

| α₀ | Re s | Im s / (1 − ω) |
|---|---|---|
| 1.1328 | 2.88×10⁻⁸ | 0.9670 |
| 1.1313 | 3.15×10⁻⁸ | 0.9729 |
| 1.1297 | 3.46×10⁻⁸ | 0.9793 |
| 1.1281 | 3.80×10⁻⁸ | 0.9859 |

So P4 holds to 0.986 (1 − ω). The chain stops at its declared guard, 0.994 (1 − ω). A line through a² puts the branch point near
α₀ = 1.1246 (no bar). E < 0 and the golden rule gives 1.0000 at the last three stars. Misses:
- `box_coarse` does not fire at the anchor, because the base grid is already finer than π/3. `box_n4`, added before its run, does fire.
- The E mutations `drop_H0F`, `Ecut3` and `noBW` are silent again, as in #558 and #559. `noBW` is caught by E1, but E1 is not in the
  job's exit code.

Crossing the branch point needs the k sheet (#567). #568 fixed the mutation defects (`mut568.md`):
- `box_n4` fires at three anchors and in S2.
- E1 and SETTLED are now in the E job's exit code, so `noBW` and `Ecut3` fire.
- `drop_H0F` is retired from the star job, because only the gate and the low-σ modes see it.
- The nominal outputs are byte-identical across 75 files.

*Update from #569 (proved by hand, steps checked symbolically; `energy569.md`):*
- **Balance:** 2 Re s E(<R) + F(R) = 0 holds for a mode e^{st} whenever the centre is regular.
- **Total energy:** a growing mode's total energy is zero. This is conditional on the exterior decaying, the standard behaviour,
  which is assumed. The energy inside R is negative exactly where the flux through R is outward, and outside the star the phantom
  scalar's energy density is negative definite. So #557's "E < 0 at 21 modes" is the energy of the real-frequency standing wave
  inside R_E, not of the growing mode. Paper II's paragraph was corrected to say so.
- **The factor 4:** conditional on B1 to B5. The outgoing amplitude vanishes at −s̄, the mode sits 2 Re s from that zero and the
  standing wave Re s from it, so (2)² = 4. The golden rule's error is O(Re s), but only with the scalar tail beyond R included.
- **Toy:** #557's 1 % toy floor was that tail.
- **Star:** the mirror-zero Breit–Wigner check gives 0.4486 and 0.4474 at two modes, against 1/√5 = 0.4472.
- **Review:** the two theorems await an independent review (#570).

*Update from #570 (independent review, `review_energy569.md`):* Lemmas 1 and 2 and Theorems A and B are confirmed under
the note's hypotheses, with no error. Separately written closed-form code reproduces the mirror zero, the zero total energy,
the balance, the factor 4 and the rate formula. The four gaps (the tail fraction τ_E not computed, a > w used unlabeled in
A.4, F moving with the current, three checks without a mutation) are #576. Paper II now names the static frame and
Regge–Wheeler gauge, and says the tail beyond R_E was not computed.

*Update from #576 (`energy569.md`, "Update from #576"):*
- **Closed:** a > w is now hypothesis Ha, checked on both snapshots (smallest a beyond the edge 1.0157 and 1.0861, ω ≈ 0.43).
  T0, T1 and C2 have mutations, and `energy569_star_mirror.py` reproduces its stored output on the Mac.
- **Held:** the scalar tail estimate gives τ_E ≤ 9.0e-6 of |E| at all 21 modes, which would leave the 0.8 % unchanged.
  Two of its controls fire, though: SH at 10 of 21 modes (up to 3.2e-3, bar 1e-3; probable cause the metric source of the
  scalar rows, not established) and RR at 110l2n3 and 130l4n4 (roundoff-grown fast sideband in #557's E). So the estimate is
  not used, and Paper II keeps "was not computed", until #577 finds SH's cause.

*Update from #562 (numerical evidence; `ell4slow562.md`):* #6's D with route 3 finds the two slowest ℓ = 4 zeros at α₀ = 1.30,
130l4n3 (Re s 2.139914e-8) and 130l4n4 (1.479267e-8), from six of six starts each, within 2.5e-14 and 6.6e-15 of |η| of #556.
Route 3 is not exercised there: the plain secant (`p3_registered`) also finds both. The planted-needle gate DP3 fails its PB2 bar
(32 of 768, all on the widest needle at steps 1e-11 and 1e-12), so the real runs went ahead under a waiver registered before them.
#561's needle fit cannot fit these profiles (start widths end at 1e-9, the width is near 4e-8), so no width is recorded.
The `ell` control has no verdict at 130l4n4 (job limit).

*Update from #577 (`energy577_sourced.py`, `energy569.md`):* SH's cause is the free continuation, which leaves out the
metric source in the scalar rows. A continuation with that source passes SH at all 21 modes (largest 1.2e-5, bar 1e-3) and
equals #554's inward exterior solution to 3.8e-7. τ_E moves by at most 4.3e-3 of itself and stays ≤ 9.0e-6 of |E|. RR's
misses come from the carry's growing solution beyond r_c; the re-read ratio of 110l2n3 is +1.22e-4 (stored −2.65e-5). The
tail estimate is now used in Paper II. A new check, MZ (vacuum Zerilli metric against the recorded one), misses its 1e-6
bar at 130l2n4 by the scalar back-reaction (1.1e-6), bounded by PI.

*Update from #567 (rpi5, `ksheet567.md`; numerical evidence, one determinant D):* a tracker in the k plane
(k = √(1 + (s + iω)²)) carries c03 through the branch point at α₀ = 1.124788 with Re s > 0 on both sides: 11 of 11 determinate
stars below 1 − ω grow, so P4 is supported. Re s then changes sign by a flip of Re k between α₀ = 1.11556 and 1.11557, at
Im s = 1.043 (1 − ω), above the threshold, so P2 is consistent. The box count is +1 at both ends. The planted checks, the s₁
control and the anchors pass. Of the side readers, the delay sign (T) cannot run above 1 − ω, #556's record (C) fails within
2.3e-4 of it, and #557's energy (E) passes at 1.1281 only. Follow-ups: #579 (re-solve 1.11581 and repeat the bracket on a
second background solve), #580 (E at a registered plateau radius).

*Update from #529 (numerical evidence; `indep_star529.md`):* an independent static-star solver (own derivation and collocation, no
code of `background.py`) reproduces ω of the α₀ = 1.30 and 1.10 snapshots to 4×10⁻¹⁰ and M to 4.9×10⁻⁸ and 2.7×10⁻⁸; the M bar of
10⁻⁸ is not met, and the gap is the snapshots' `solve_bvp` tolerance 10⁻⁸ by its diagnostic D2. The coordinator's Mac reproduces the
1.30 values and the gap in every printed digit (`negative-mass-raw/I529-mac-review`). #501's solver on these backgrounds is #533; a
refresh of the snapshots is #534.

*Update from #533 (numerical evidence; `indep_ownbg533.md`):* on #529's own stars #501's ℓ = 2 zeros move by at most 1.4×10⁻⁹
(Re s > 0), and #528's four boxes count +1 with both control boxes 0. The coordinator's Mac rebuilds the α₀ = 1.30 star and reproduces
its zero to 7×10⁻¹⁶ (`negative-mass-raw/I533-mac-review`). The two polar codes now share the model and the scalar outer condition
u = −k − 1/r, whose variants move s by 1.4×10⁻⁷; the true tail is #535.

*Update from #534 (`snap_refresh534.py`, output `snap_refresh534_output.txt`):* re-solving the two snapshots from their stored
solution at solve_bvp tolerance 10⁻⁸, 10⁻⁹, 10⁻¹⁰, 10⁻¹¹ brings M to #529's independent value: gaps −2.4×10⁻⁸, −1.5×10⁻⁹, −1.1×10⁻¹⁰,
+4×10⁻¹¹ (α₀ = 1.10) and −3.8×10⁻⁸, −3.0×10⁻⁹, −2.4×10⁻¹⁰, −3×10⁻¹¹ (1.30), with ω within 1.5×10⁻¹¹. So #529's M gap is the snapshots'
tolerance (the prediction declared in the script was met), and the polar runs, which re-solve at 10⁻¹⁰, see backgrounds within 2.4×10⁻¹⁰.

*Update from #527 (numerical evidence, #520's code; `compact_polar_cross527.md`):* at α₀ = 1.01265 s₁ is still growing,
s = +1.356896×10⁻⁴ + 0.32108883 i (11 variants to 1.1×10⁻¹⁰; the θ = 0 determinant vanishes there to 5×10⁻¹⁰), so the crossing of the cut lies
in (1.0125, 1.01265). The strip 10⁻⁶ ≤ Re s ≤ 10⁻⁴ counts 0 at 1.0125, 1.0122 and 1.0119 (planted control first), closing #520's limit 2
down to |Re s| < 10⁻⁶. The coordinator's Mac reproduces the root to 1×10⁻¹⁵ (`negative-mass-raw/I527-mac-review`). The moment estimate
of a count-1 box was biased by about 10⁻⁴ (cause open); an early non-monotone reading of Re s that came from it is retracted in #527's README.

*Update from #535 (`indep_tail535.md`):* the true Yukawa tail u = −k − (1 − M(2ω² − 1)/k)/r, checked against the field
equation's expansion to 4.8×10⁻¹⁶, moves the independent solver's real zeros by at most 3.5×10⁻¹³ (8.7×10⁻¹⁰ on the star at its stored
radius) and brings the planted mini-star zero to 5×10⁻⁹ of #6's. The coordinator's Mac reproduces the α₀ = 1.30 true-tail zero to
5×10⁻¹⁶ (`negative-mass-raw/I535-mac-review`). The scalar outer condition the codes shared does not affect the zeros; the declared A5
(the wrong sign of M moves the zero further than the true tail) failed at 3 of 4 settings because both shifts sit at rounding level there.

*Update from #538 (numerical evidence, #520's code; `compact_polar_cross538.md`):* at α₀ = 1.012575 s₁ is still growing,
s = +5.470688×10⁻⁵ + 0.32193081 i (11 variants to 1.4×10⁻¹⁰), so the crossing of the cut lies in (1.0125, 1.012575). A box straddling the
cut, Re s ∈ [−2×10⁻⁶, 2.6×10⁻⁶], counts 0 there and a wider one counts 1, each with its planted control, as the root says. The coordinator's
Mac reproduces the root to 8×10⁻¹⁶ (`negative-mass-raw/I538-mac-review`).

*Update from #539 (numerical evidence, #520's code; `compact_polar_moment539.md`):* the 10⁻⁴ bias of #527's moment is a non-holomorphic
factor of the cached ray determinant, D_cached = h e^q with h holomorphic and q = Re G − lg + Ĩ. Here lg is the log of the QR
normalizations, and Ĩ is the transport of the scalar plane from R_c to its s-dependent start R_s. A winding count reads only the argument,
so the counts are unaffected; a first moment also reads the modulus. #538's e^(Re G) alone overshoots the bias 48 to 456 times. The full q
predicts it to 0.98–1.00 on eleven boxes of four stars, and dividing it out brings the moment to 8×10⁻⁸ to 7.5×10⁻⁷ of the root. The form
was chosen after the first declared candidates failed. The coordinator's Mac tested it out of sample on a count-1 box at α₀ = 1.012575 that
the runner never saw: ratio 0.999, corrected moment 1.4×10⁻⁷ from #538's root against a raw bias of 1.2×10⁻⁴
(`negative-mass-raw/I539-mac-review`). A secant started from the corrected moment reaches the root in 6 evaluations (14 from the raw one).