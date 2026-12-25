# #196: where scipy's polar D(γ) drifts from the crate as γ grows

Status: **numerical evidence**. At (l = 5, γ = 1000, 2000, 3000) the gap between scipy's D and the crate's is the rounding floor of scipy's interior plane
times D's conditioning, not a drift in an input. The declared rules **do not name a cause** ("not established": statuses below); the reading that the data support
is given after them and marked post hoc. Every number is in `taylor_drift_output.txt` (the runs of record; raw folder `negative-mass-raw/I196-mac`, README first with the
criteria, the checks and their controls, and amendments A1 to A7, each declared before the data it concerns). Two things are not met: 7 of the 24 P0 cells were not run (time box, A7), and COMPLETE fails on them.
No sentence here claims novelty.

## Answer

1. **At these γ the gap is realization noise.** It changes sign and size when only the chunk grid changes (one extra chunk of `_integrate_plane` moves D by 4e-10 to 2e-8, as much as the gap, 1.5e-11 to 1.7e-8),
   and the win laptop's stored D differs from this Mac's by 5.6e-10 at (5, 1000). It falls with rtol in the base cells from 1e-11 to 1e-13 (1.2e-9 to 4.9e-11 at 1000, 5.7e-9 to 2.8e-10 at 2000) and not in the φ_cut cells (7.8e-10 to 6.9e-10 at 1000),
   and each point is one realization. On the exact-J system (below) the scatter falls by 0.55, 0.90, 0.16 from rtol 1e-10 to 1e-13 to a floor of 1.6e-10 … 6e-10 that neither rtol nor atol lowers.
2. **The error is in scipy's interior plane at r_m.** The largest principal angle between scipy's interior plane and the crate's double-double plane is 4e-16 … 4e-14 (median 7e-15 at (1000, base), 2.2e-14 at (3000, base));
   the exterior plane agrees to 3.3e-16 and its metric direction to the last bit. D is the product of the sines of the three principal angles between the two planes; the smallest is 4.8e-5 at γ = 1000 and 1.6e-5 at 3000
   (base; half that for φ_cut), so 2e-14 in the plane is 1e-9 in D.
3. **Not the star or M_ext** (P1: the crate's star in `PolarProblem` moves D by less than three times the chunk-grid scatter in 5 of 6 cells), **not the exterior** (the scalar plane at r_m is the local attractor: star J and vacuum J give the same
   D to the last bit; D's sensitivity to q's relative error is 0.2 … 1.5, q's own error 6e-14), **not atol** (1e-14 to 1e-17: no change), **not the interpolation kinks** of the `solve_bvp` star (the scatter does not fall with the crate's smooth star),
   and **not the generated J's rounding alone** (the crate's tables, J rounded once from double-double, rms 1.1 ulp per entry against 3e7 ulp, give scatter 3e-10 … 3e-9 against 7e-10 … 2e-8).
4. **#187's step "the gap grows with γ, so it is not a static input" does not follow, and its conclusion stands by direct test.** The plane error is about the same size at every γ and grows only as γ; the smallest sine falls as 1/γ.
   Post hoc: gap ≈ ε_Y/sin θ_min with ε_Y ∝ γ and sin θ_min ∝ 1/γ is ∝ γ². Fixed at γ = 1000 (A = 1.5e-10 base, 4.4e-10 φ_cut) it gives 5.3e-9 and 1.6e-8 at (5, 6000) against the stored 5.4e-9 and **4.7e-8 (CAP5c's failing cell)**,
   and 2.1e-8 and 6.3e-8 at (6, 12000) against 1.9e-8 and 5.1e-8. CAP5c's bar 1e-8 was below scipy's own floor at that γ.

## What was run

| name | what | cases |
|---|---|---|
| reference | the crate's D (double-double, order 30, tol 1.2e-30), against order 24 at 1e-22 (≤ 4.5e-24) and, at 1000, quad-double (3.9e-27, 1.1e-26) | 6 cells |
| P0 | `PolarProblem` as `convergence.py` builds it (scipy's `solve_bvp` star), base and φ_cut, γ = 1000, 2000, 3000, rtol 1e-10 … 1e-13 | 17 of 24 |
| P1 | the crate's star and its M_ext in `PolarProblem`, rtol 1e-10; r_m is the same grid point (check RMX, last bit) | 6 |
| N0, N1 | P0 and P1 with one extra chunk: the realization noise η | 6 + 6 |
| CJE | the exact-J system: the crate's star, M_ext and J tables; 3 cells × (rtol, atol) ∈ {(1e-10, 1e-14), (1e-13, 1e-14), (1e-13, 1e-17)} × 8 chunk grids | 72 |
| CJV, CJQ, CJN | the same with the exterior scalar plane in vacuum; with q planted 1e-13, 1e-12 too large; with planted per-entry noise of 1, 10, 100 ulp | 24, 4, 12 |
| planes | scipy's two orthonormal planes at r_m against the crate's (`rows planes=1`); the number of renormalizations 1/4 … 8 times | 24 + 4 + 4 |
| PLN | scipy's integrator on #186's planted system (exact J, D ≈ γ⁻³): D error 4e-14 … 2.3e-13, plane error 4e-17 … 3e-16 | 6 |

Not run: P0 at (2000, φ, 1e-11), (3000, base and φ, 1e-11), (3000, base and φ, 1e-12), (3000, base, 1e-13: stopped by its alarm after 7200 s wall, 55 min of it paused by me) and (3000, φ, 1e-13).
The load on the Mac was 4 to 50 from other users, which doubled the times. One (5, 1000) case takes 136 s with the generated J and 11 s with the crate's tables.

## The gap against rtol, the issue's first bullet (|D_scipy / D_crate − 1|, one realization per cell)

| γ | variant | rtol 1e-10 | 1e-11 | 1e-12 | 1e-13 | η: one extra chunk, rtol 1e-10 |
|---|---|---|---|---|---|---|
| 1000 | base | 3.4e-10 | 1.2e-9 | 1.1e-10 | 4.9e-11 | 6.8e-10 |
| 1000 | φ_cut | 7.8e-10 | 5.2e-11 | 6.4e-10 | 6.9e-10 | 1.9e-9 |
| 2000 | base | 2.6e-9 | 5.7e-9 | 9.4e-10 | 2.8e-10 | 1.7e-9 |
| 2000 | φ_cut | 1.5e-11 | not run | 4.1e-9 | 1.6e-9 | 6.8e-9 |
| 3000 | base | 1.7e-8 | not run | not run | not run | 2.1e-8 |
| 3000 | φ_cut | 1.3e-9 | not run | not run | not run | 3.9e-10 |

The crate's D is the reference, so these are the gaps of the issue's text; the signs are mixed (the report prints them). The classifier of the rtol curve (gap(1e-13) / gap(1e-10) ≤ 0.1 truncation, ≥ 0.5 floor) labels the four cells with both ends:
1000 base 0.14 mixed, 1000 φ 0.87 floor, 2000 base 0.11 mixed, 2000 φ 104 floor. A single point cannot tell a trend from its own scatter, so the ensembles below carry the conclusion.

## The planted input, the issue's second bullet (the crate's star and M_ext in `PolarProblem`, rtol 1e-10)

| γ | variant | D moves | 3 η | moves D beyond 3 η | gap without → with |
|---|---|---|---|---|---|
| 1000 | base | 4.1e-10 | 2.0e-9 | no | 3.4e-10 → 6.4e-11 |
| 1000 | φ_cut | 1.2e-9 | 5.6e-9 | no | 7.8e-10 → 1.9e-9 |
| 2000 | base | 3.2e-9 | 5.2e-9 | no | 2.6e-9 → 5.8e-9 |
| 2000 | φ_cut | 4.3e-9 | 2.0e-8 | no | 1.5e-11 → 4.3e-9 |
| 3000 | base | 1.4e-8 | 6.2e-8 | no | 1.7e-8 → 3.4e-9 |
| 3000 | φ_cut | 1.1e-8 | 1.2e-9 | yes (η = 3.9e-10 is one small draw) | 1.3e-9 → 1.2e-8 |

**The planted input does not move the gap beyond the realization noise**: D moves by 4e-10 to 1.4e-8, always at the scale of the chunk-grid scatter, and the gap goes up as often as down. With the crate's star the scatter η is as large as with scipy's (η1/η0 = 1.5, 0.6, 4.9, 0.6, 0.3, 22).
"The crate's r_m" is scipy's r_m to the last bit on both stars (RMX), so substituting it changes nothing.

## The exact-J ensembles (CJE: 8 chunk grids per cell, signed D/D_crate − 1)

| cell | rtol | atol | mean | std | t = mean / (std/√8) |
|---|---|---|---|---|---|
| 1000 base | 1e-10 | 1e-14 | −1.2e-10 | 3.0e-10 | −1.1 |
| 1000 base | 1e-13 | 1e-14 | +8.2e-11 | 1.6e-10 | +1.4 |
| 1000 base | 1e-13 | 1e-17 | −3.4e-11 | 3.5e-10 | −0.3 |
| 1000 φ_cut | 1e-10 | 1e-14 | −4.7e-10 | 6.5e-10 | −2.1 |
| 1000 φ_cut | 1e-13 | 1e-14 | +3.0e-10 | 5.8e-10 | +1.5 |
| 1000 φ_cut | 1e-13 | 1e-17 | +2.3e-10 | 5.1e-10 | +1.3 |
| 3000 base | 1e-10 | 1e-14 | −6.1e-10 | 2.9e-9 | −0.6 |
| 3000 base | 1e-13 | 1e-14 | **−1.3e-9** | 4.6e-10 | **−8.2** |
| 3000 base | 1e-13 | 1e-17 | **−1.6e-9** | 6.1e-10 | **−7.2** |

At (3000, base) the 8 realizations share an offset of −1.3e-9 to −1.6e-9 (all 16 negative) that neither rtol, atol, the vacuum scalar plane (CJV: identical to the last bit) nor q (CJQ) moves.
The planes show where it comes from: ε_Y = 2.4e-14, 7.8e-15, 2.7e-14, 2.0e-14 on four chunk grids, signed gaps −1.5e-9, −4.9e-10, −1.7e-9, −1.3e-9 (sin θ_min = 1.6e-5). That the sign repeats is not explained here.

## Where the error is, and how it scales

| cell (rtol 1e-13, exact J) | ε_Y (interior), 4 chunk grids | median | ε_Z (exterior) | its metric direction | sin θ_min |
|---|---|---|---|---|---|
| 1000 base | 4.2e-15, 4.6e-15, 9.5e-15, 2.0e-14 | 7.0e-15 | ≤ 3.3e-16 | 0 | 4.8e-5 |
| 1000 φ_cut | 5.7e-15, 1.6e-14, 1.4e-14, 7.0e-15 | 1.0e-14 | ≤ 3.3e-16 | 0 | 2.4e-5 |
| 3000 base | 2.4e-14, 7.8e-15, 2.7e-14, 2.0e-14 | 2.2e-14 | 2.2e-16 | 0 | 1.6e-5 |

The median ε_Y grows 3.1 times from γ = 1000 to 3000 (γ ratio 3) and sin θ_min falls 3 times, so the gap ε_Y/sin θ_min grows 9 times. Dose-response to planted per-entry noise on the exact-J system at (1000, base):
std of the signed gap 3.0e-10 at none (the tables' own 1.1 ulp), 1.0e-9 at 1 ulp, 4.8e-9 at 10 ulp, 2.8e-8 at 100 ulp (4 seeds each; no rule was declared for this reading). Scipy's integrator on the planted exact-A system of #186, whose entries are dyadic,
has a plane error of 4e-17 … 3e-16: the same integrator, chunking and tolerances, with no rounding of the data. **Reading, post hoc:** rounding of J's entries to double (about 1 ulp per entry, which no f64 J avoids; the crate's own f64 lane
differs from its double-double lane by 5e-11 … 2.8e-9 at these cells) is amplified by the dynamics to a plane error of ~γ·ε_mach and by D's conditioning to the gap.
The number of renormalizations of the interior plane changes ε_Y little (median 1.6e-14, 9.6e-15, 7.0e-15, 5.5e-15, 6.9e-15, 1.4e-14 at 1/4, 1/2, 1, 2, 4, 8 times; H8's rule gives *undecided*).

## The hypotheses by the declared rules

| | hypothesis | read on | result | status |
|---|---|---|---|---|
| H1 | truncation by rtol | std(rtol 1e-13)/std(1e-10) on the exact-J ensembles: 0.55, 0.90, 0.16 | | undecided |
| H2 | the star and M_ext as inputs | P1 against 3 η: moves D in 1 of 6 cells | | ruled out |
| H3 | rounding in the generated J_and_h | η(crate J tables)/η(J_and_h): 0.33, 0.82, 0.62 | | undecided |
| H4 | kinks of the `solve_bvp` interpolant | η(crate star)/η(scipy star), 6 cells: 1.5, 0.6, 4.9, 0.6, 0.3, 22 | | ruled out |
| H5 | truncation by atol | std(atol 1e-17)/std(1e-14): 2.2, 0.88, 1.3 | | ruled out |
| H6 | the exterior scalar plane through the star's J | the mean gap at (3000, base): −1.33e-9 both ways | ratio 1.00 | ruled out |
| H7 | the Riccati of the exterior q at rtol 1e-11 | D's sensitivity 0.43 × q's error 6e-14 against the offset 1.3e-9: 2e-5 | | ruled out |
| H8 | roundoff accumulation of the renormalizations | median ε_Y at 8× over 1×: 2.0, at 1/4× over 1×: 2.3 | | undecided |

**Cause: not established** (no single hypothesis supported with the rest ruled out). Ruled out: H2, H4, H5, H6, H7. The post hoc reading above is numerical evidence and is the proposal to test next (task 1).

## Checks (`python taylor_drift.py check`; each control run alone and fires)

| check | result | control | effect |
|---|---|---|---|
| IDENT | pass | `ident_atol` | D differs by 1.2e-8, fail |
| CS | pass, 1.9e-16 | `cs_order` | 4.5e-6, fail |
| RMX | pass | `rm_cut` | r_m 30.82 against 34.21, fail |
| CJ | pass, 1.12 ulp rms | `cj_shift` | 1.8e15 ulp, fail |
| REP | pass, 1.5e-9 | `rep_variant` | 1.0, fail |
| REF | pass, 4.5e-24 | `ref_tol` | 1.7e-14, fail |
| CLS | pass | `cls_swap` | labels swapped, fail |
| PLN0 | pass, 1.1e-14 | `pln_sign` | 2.0, fail |
| COMPLETE | **fail**: 147 of 154 | `drop_cell` | 146 of 154 (on a complete synthetic set it passes and the control fails it, `dev_43`, `dev_44`) |

## Proposed section for `taylor_polar.md`

> ## #196: where scipy's D drifts from the crate
>
> Status: **numerical evidence**; cause by the declared rules not established. At (l = 5, γ = 1000 … 3000) the gap between `PolarProblem`'s D and the crate's is not a drift: one extra chunk moves scipy's D by 4e-10 … 2e-8,
> and the gap does not fall with rtol (1e-10 … 1e-13) or atol (1e-14 … 1e-17). The crate's star and M_ext in `PolarProblem` move D by no more than that scatter; the exterior (the scalar plane, q), the star's interpolation and the generated J's rounding
> do not make it. Scipy's interior plane at r_m differs from the crate's double-double plane by 4e-16 … 4e-14, the exterior plane by 3e-16; D is the product of the sines of the three principal angles between the planes, the smallest 4.8e-5 at γ = 1000 and
> 1.6e-5 at 3000, so the plane error is amplified 2e4 … 6e4 times. **#187's "the gap grows with γ, so it is not a static input" does not follow**: a plane error that grows as γ and a sine that falls as 1/γ give a gap ∝ γ².
> Post hoc, A = ε_Y/sin θ_min at γ = 1000 gives A (γ/1000)² = 5.3e-9 and 1.6e-8 at (5, 6000) against the stored 5.4e-9 and 4.7e-8 (CAP5c), 2.1e-8 and 6.3e-8 at (6, 12000) against 1.9e-8 and 5.1e-8: **CAP5c's bar 1e-8 was below scipy's own floor**.
> Scipy with the crate's J tables (J rounded once from double-double) runs 10 times faster (11 s at (5, 1000)). Raw `I196-mac`; script `taylor_drift.py`, note `taylor_drift.md`.

## Defects and discrepancies found

- **#187's text** ("so it is not a static input such as the star or M_ext, which would be the same at every γ", `taylor_polar.md`) rests on a step that does not follow (above). The conclusion it draws about the star and M_ext holds by direct test (P1, planes).
- `PolarProblem.zerilli_q` hard-codes `rtol = 1e-11, atol = 1e-14` and ignores `self.rtol`: the issue's rtol sweep never reaches the metric exterior. It does not matter here (CJQ), and it is worth knowing for a sweep of `PolarProblem`.
- `scalar_plane` integrates through the star's J up to r = 60 where the crate uses vacuum J. At r_m the plane is the local attractor and the two give the same D to the last bit (`dev_48`).
- **Generated J in f64 loses digits**: against the same source at 60 digits, rms 2651 ulp per entry for r ≥ 0.5 and 3e7 ulp from r = 0.002, but 1.05 ulp of its row maximum (`jround`). The integrator does not thrash on it, and D is as noisy with exact J.
- The unit of a "realization": scipy's `D` is deterministic on one machine (the dev and record values at (1000, base) are equal to the last bit) and differs between machines by 3.8e-10 … 1.5e-9; the stored comparisons of #187 are single draws.
- **Not met:** 7 of the 24 P0 cells (time box); COMPLETE fails. The case (3000, base, 1e-13) was stopped by its own alarm, which counted a pause I made. The planted-noise cases at 0.1 ulp of the row maximum were not run (0.01 ulp took 500 s a case, `dev_38`, `CJN`).
- My mistakes (each in the raw README): no pilot of the planted-noise knob before the first run (`dev_38`), `set -- $m` in zsh in the first control loop (`dev_09` … `dev_13`), a python heredoc with backticks that ran them, six amendments after reading partial data (each declared before the data it concerns).

## Recommended tasks

1. **Test the post hoc reading at (5, 6000) and (6, 12000).** What: the CJE and planes protocol with the crate's J tables at those γ (minutes each, not hours), with 8 realizations per cell, and the gap of #114's stored values against the ensemble.
   Why: CAP5c's failing cell and #198's comparison. Accept: for each cell the std of the signed gap and the median ε_Y, a prediction A (γ/1000)² made before the run, and a fail if the predicted rms is more than 3 times off or #114's stored value lies beyond 3 std from the ensemble mean. Depends: none.
   *Done in #271:* base and φ_cut pass at (5, 6000) and (6, 12000) with 8 realizations each (rms 0.6 … 2.6 times A (γ/1000)², #114's stored values within 1.1 std); the `tol` ensembles were not completed. See "#271" below.
2. **Set #198's bar from the floor.** What: before the l = 6 value of #114 is compared, the bar is 3 × the predicted rms (task 1), not 1e-8. Accept: the bar is committed before the value is read. Depends: 1, #114.
3. **Why the sign repeats.** What: at (3000, base) the 16 realizations of CJE share a negative offset of 1.3e-9 … 1.6e-9, with ε_Y 8e-15 … 3e-14. Candidates: a systematic part of the interior plane's rounding. Accept: a planted test that moves the offset, or the offset gone with the interior plane in double-double. Depends: none; low priority.
4. **A double-double scipy path.** What: `PolarProblem` with J and the plane arithmetic in double-double (or the crate's `d_eval` with the chunking of scipy). Why: the only direct test that the floor is f64 rounding of J. Accept: the gap against the crate falls to 1e-14 or better at (5, 3000). Depends: none.

## #271: scipy's polar D floor A (γ/1000)² at (5, 6000) and (6, 12000)

Status: **numerical evidence** when it is done; this part is the design, written and saved (`~/out271/DESIGN.md`, copied from this
section) before the first run at γ = 6000 or 12000. The results follow it under "Results". No sentence claims novelty.
Files: `taylor_drift.py` modes `floor-cplanes`, `floor-run`, `floor-check`; the output is appended to `taylor_drift_output.txt`;
the raw folder is `negative-mass-raw/I271-negative-mass-sprite2` (README first).

### Design

**What is tested.** #196's post hoc reading: the signed gap g = D_scipy / D_crate − 1 of scipy's polar D carries a floor of rms
A (γ/1000)², because the interior plane's rounding error ε_Y grows as γ and the smallest sine of the angles between the two planes
falls as 1/γ (D is the product of the three sines). The test is whether that holds at γ = 6000 (l = 5) and γ = 12000 (l = 6) when
A is fixed at γ = 1000 and l = 5, and where #114's stored scipy values fall in the ensembles.

**Not blind.** #114's stored values at both cells (the l = 6 rtol 1e-12 value included) are public (#114's closing comment, the
I114-mac-review README "For #198"; the values were read here from `I114-win/convergence_l{5,6}_w0.7603.partial.csv`), and #196 has set its
post hoc γ² numbers against them (5.3e-9 and 1.6e-8 against the stored 5.4e-9 and 4.7e-8 at (5, 6000); 2.1e-8 and 6.3e-8 against 1.9e-8
and 5.1e-8 at (6, 12000)). So A (and the γ² form) was chosen knowing the stored values. What is new data: no realization at γ = 6000 or
12000 had been run before this issue. The rms test (PRED) uses only the new ensembles and A from γ = 1000, so it can fail on its own.
The STORED test sets the public values against the new ensemble. The φ_cut (5, 6000) value 4.7e-8 is 3.0 times the predicted rms
1.58e-8, so with an ensemble std equal to the prediction that test is at its limit before any run.

**The ensembles.** Six, each of 8 realizations e = 0 … 7 (`extra_chunks` = e, the `crate_j` plant: the crate's star, M_ext and J tables,
`PolarProblem` otherwise; atol 1e-14; the number of chunks of the interior and of the scalar plane is PolarProblem's plus e):

| name | scipy variant | rtol | crate row | stored #114 value |
|---|---|---|---|---|
| base | base (φ_cut 1e-9) | 1e-10 | `base` | "base (rtol1e-10, phi_cut1e-9, R60)" |
| phi | φ_cut 1e-12 (larger r_m) | 1e-10 | `phi` | "phi_cut 1e-12 (larger r_m)" |
| tol | base | 1e-12 | `tol` | "rtol 1e-12" |

at (l, γ) = (5, 6000) and (6, 12000). The reference D is the crate's double-double row of the same name (negative-mass-raw `I187-mac`
`rows_l{5,6}_dd.jsonl`; order 30, tol 1.2e-30; the `tol` row has Taylor tol 1e-12 and differs from `base` by 1.4e-14 at (5, 6000) and
1.7e-15 at (6, 12000), below every number here). The two rows near the cells were checked against order 24 (check C_REF). The J tables
come from the crate's `jtable` at l = 5 (the table of #196, byte-identical to a regeneration here) and l = 6 (generated here; 32 s, 464 steps, 24
entries). Each realization also takes scipy's two orthonormal planes at r_m and their largest principal angle ε_Y to the crate's double-double
interior plane (`rows planes=1`, one call per ensemble), and the three sines of the angles between scipy's planes.

**Definitions.** For an ensemble of n realizations with signed gaps g_e: mean m = (1/n) Σ g_e; std s = sqrt(Σ (g_e − m)² / (n − 1));
rms = sqrt((1/n) Σ g_e²) (about zero, so it contains the mean). The prediction is P(l, γ, name) = A_name (γ / 1000)²,
the same A at every l, with A = 1.5e-10 for `base` and `tol` and 4.4e-10 for `phi`: #196's median ε_Y / sin θ_min at (5, 1000), rtol 1e-13, over four
chunk grids (recomputed from the I196 files by check C_ANCHOR: 1.46e-10 and 4.36e-10). **PRED (the issue's first test):** an ensemble
passes iff P / 3 ≤ rms ≤ 3 P. A cell passes iff its three ensembles pass; the issue's test passes iff both cells pass. **STORED:** with g114 = D_stored / D_crate − 1
(the crate row of the same name), the ensemble passes iff |g114 − m| ≤ 3 s. The stored variants tested are the three of the table
(base and `tol` rtol 1e-10 and 1e-12, φ_cut rtol 1e-10); the stored "background R=90" and "r0 = 3e-3" variants have no ensemble here and are not tested.
With n = 8 the relative error of s is about 27%, so the rules are not sharp. The tests of the mechanism are reported with the verdict and are
not part of the issue's pass: EPS (median ε_Y within 3 of ε_Y(1000) γ / 1000 = 4.2e-14, 8.4e-14 for base and 6.3e-14, 1.25e-13 for φ_cut at 6000, 12000) and
SIN (median smallest sine within 3 of sin θ_min(1000) 1000 / γ = 8.0e-6, 4.0e-6 base; 4.0e-6, 2.0e-6 φ_cut). The std of the signed gap and the median ε_Y are reported for every ensemble.

**The predictions (written before any run at γ = 6000 or 12000).**

| (l, γ) | name | P = A (γ/1000)² | PRED window [P / 3, 3 P] |
|---|---|---|---|
| (5, 6000) | base | 5.4e-9 | 1.8e-9 … 1.6e-8 |
| (5, 6000) | phi | 1.58e-8 | 5.3e-9 … 4.8e-8 |
| (5, 6000) | tol | 5.4e-9 | 1.8e-9 … 1.6e-8 |
| (6, 12000) | base | 2.16e-8 | 7.2e-9 … 6.5e-8 |
| (6, 12000) | phi | 6.34e-8 | 2.1e-8 … 1.9e-7 |
| (6, 12000) | tol | 2.16e-8 | 7.2e-9 … 6.5e-8 |

**Carrying A to l = 6.** #196 measured only l = 5, so A_6 = A_5 is an assumption, made because the crate's D at γ = 1000 differs by 1.43 between
l = 6 and l = 5 (2.76e-10 against 1.93e-10, `I187-mac`), D being the product of three sines whose smallest is 4.8e-5 at l = 5, so the smallest
sine moves by at most that factor; J has the same 24-entry pattern at both l with λ = (l − 1)(l + 2)/2 entering in polynomials; and a measurement of A_6
would need the same ensembles at l = 6, γ = 1000. The test at (6, 12000) therefore tests γ² and l-independence together, and a failure there with a pass at (5, 6000) does not separate
them. A diagnostic (AUX, not a pass criterion, run after the cells if time allows): the same protocol at (6, 1000), `base` and `phi`, 8 realizations each, gives A_6 = median ε_Y / sin θ_min,
reported against A_5 within 3.

**#198's bar (own line).** At (6, 12000) with rtol 1e-12 (the variant "rtol 1e-12"), the predicted rms is 1.5e-10 × 144 = 2.16e-8, so #198's bar, 3 × that, is **6.5e-8** (6.48e-8) in |D_scipy / D_crate − 1|.
It is set here from the prediction, before the ensemble at (6, 12000) is run; if PRED fails there, the bar stands as the rule's output but is not supported by the data.

**Checks, controls and mutations.** Every check below is run on planted data with a known answer before the real data, with its pass criterion written here;
`python taylor_drift.py floor-check --dir=D --raw=RAW [--only=...] [--mutate=NAME]` exits non-zero if any check fails. The effect of each mutation was computed (on the planted data or the stored
I196 data, which exist before any γ = 6000 run) before it is declared here (`dev_03_mutation_effects.log`).

| check | what it needs to hold | control: mutation, its computed effect |
|---|---|---|
| C_ANCHOR | declared A within 10% of ε_Y / sin θ_min from the I196 planes files | `anchor_shift` (the γ = 3000 planes for base): 811% off, fail |
| C_STAT | the statistics function reproduces the 9 (mean, std) pairs of this note's CJE table within one unit of its last digit (one pair, 2.95e-10 against 3.0e-10, is a rounding of the note) | `stat_ddof0`: 8 std values off by 6.5%, fail |
| C_PRED | planted ensembles with rms = scale × P pass at scale 1 (all 6 rows) and at 2.9 and 1/2.9, fail at 3.1, 1/3.1, 4, 1/4 and 1/6 (the linear-in-γ prediction) | `gamma_exp1` (P linear in γ): the scale-1 rows fail; `factor10`: scales 3.1, 4, 1/4, 1/6 pass, fail |
| C_STORED | a planted stored value at z = 0, ±2.9 passes, at ±3.1 fails | `nstd10`: ±3.1 pass, fail |
| C_SCALE | planted ε_Y and sin θ_min at the predicted scaling pass EPS and SIN; ε_Y / 6 and sin × 6 are rejected | `epsy_const`, `sin_nogamma` (no γ factor): the scaling rows fail |
| C_COMPLETE | a synthetic set of 6 ensembles of 8 distinct realizations is complete | `drop_real`: 6 ensembles short; `dup_real`: 6 ensembles repeated |
| C_IDD | \|D\| = product of the three sines, on the stored I196 records at (5, 1000) and (5, 3000): 7.3e-13 (bar 1e-6) | `idd_drop` (smallest sine dropped): 1.0, fail |
| C_REF | the crate's dd D against order 24 at the two cells: 1.3e-24, 2.4e-26 (bar 1e-20) | `ref_tol` (the `tol` row in place of `base`): 1.4e-14, 1.8e-15, fail |
| CJ5, CJ6 | the crate's J tables in f64 against the generated J at 60 digits, 12 radii: bars 10 ulp rms, 100 ulp max; here 1.00 and 1.02 rms, 3.4 and 3.0 max | `cj_shift` (h from the step's end): 1.8e15 and 1.3e15 ulp rms, fail |
| REPRO | the new mode at (5, 1000, base, rtol 1e-10), 8 realizations, against #196's 8: std ratio in [1/3, 3], means within 3 standard errors, median ε_Y within 3 of #196's (rtol 1e-13 there) | `repro_scale` (gaps × 10): std ratio 9.97, fail (unmutated: std 2.94e-10 against 2.95e-10, means z +1.58, median ε_Y 1.39e-14 against 7.0e-15, ratio 1.98) |
| COMPLETE, IDD, PRED, STORED, EPS, SIN | the same functions on the realizations of the cells; the planted controls above stand for their code paths | each mutation above, run on the real data after it exists |

Planted truth: the rms rule and the 3-std rule are run on planted ensembles (C_PRED, C_STORED) through the functions the real data uses (`fl_checks`, `fl_within`,
`fl_zscore`) before the cells. At γ = 6000 and 12000 the rms window distinguishes the exponent p of A (γ/1000)^p only within |p − 2| ≈ 0.61 and 0.44; the linear
reading (p = 1) and p = 3 are separated. A control that fires on real data stops the work until its cause is known; no threshold is changed after data.

**Runs, cost and what is cut.** At most 4 processes under `nice -n 10`, `OMP_NUM_THREADS=1`; one realization per process; the crate's planes and D once per ensemble.
Scipy here is 1.18.1, numpy 2.5.4, Python 3.14.4 (x86-64, Xeon 2.4 GHz), the versions `requirements.txt` pins (#114's win run: Python 3.14.10, same scipy and numpy; #196's Mac: Python 3.14.7 on an M5; its
scipy version is not recorded in `I196-mac`). Measured before the design: (5, 1000, base) takes 36 s a realization here (11 s … 26 s on the Mac), so the cells are expected at
about 6 and 12 times that, 4 … 8 and 8 … 15 minutes; the (6, 12000) pilot (one realization of `tol`, one of `base`) gives the total before the rest is started. If the estimate at 4 processes is above 2 h, (5, 6000) is run in full
and (6, 12000) as many realizations e = 0, 1, 2 … of the three ensembles together as fit, no job is started after 06:20 UTC, and the number n per ensemble is reported; a job not finished in 2700 s is recorded as stopped and is not a realization.
With n < 8 an ensemble's PRED and STORED are still computed and COMPLETE fails.

**Seen before the design (all at γ = 1000, none at the cells).** The eight realizations of the new mode at (5, 1000, base, rtol 1e-10) have rms 3.0e-10, so the ratio of the rms to the declared A is
already 2.0 at γ = 1000 for the rtol 1e-10 ensembles (1.7 for φ_cut from #196's file: rms 7.7e-10 against 4.4e-10), because A is the median ε_Y / sin θ_min at rtol 1e-13 and
not the rms. If the γ² law holds, rms / P is then about 2 at the cells, which leaves a factor 1.5 to the upper edge of the PRED window. The median ε_Y at rtol 1e-10 is 1.39e-14, 2.0 times #196's rtol 1e-13 value that
EPS is declared against. The recalibrated reading (A = the rms of #196's CJE at (5, 1000), rtol 1e-10: 3.0e-10 base, 7.7e-10 φ_cut, `tol` taken as base) is printed beside the verdict as information and is not the rule.

**What the test cannot show.** The ensemble is the exact-J system; #114's values come from `PolarProblem` with scipy's `solve_bvp` star, the generated J, on another machine. #196 found the star
moves D by no more than the scatter (H2) and left the generated J undecided (H3). A STORED failure therefore does not say the floor is wrong. A pass says the stored value is a draw from the
distribution the exact-J ensemble gives, to 3 std.

### Amendment A1 (declared 04:50 UTC, after the pilots, before any realization e ≥ 1 at the cells)

Pilot walls with 4 processes running (one realization each): (5, 6000, base) 249 s, (5, 6000, tol) 1080 s, (6, 12000, base) 520 s; (6, 12000, tol) was not
finished after 1150 s and is expected near 2200 s. φ_cut is not piloted (assumed 1.4 times base, from r_m 34.2 against 24.1). Serial cost of the full plan: about 41000 s, 2.9 h on 4 processes,
above the 2 h of the design, so the design's reduction applies, with these changes (the design's "(5, 6000) in full" is not met for `tol`):
(1) the (5, 6000) `tol` ensemble is limited to the realizations that fit, because it costs 4.3 times `base` for the one stored value it serves;
(2) the cut-off "no job after 06:20 UTC" becomes: no job is started whose estimated end (wall by the pilot values above, `tol` at (6, 12000) 2240 s) is after 06:40 UTC;
(3) the queue order is: (6, 12000) `tol` e = 1, 2, 3 (the long jobs first); (6, 12000) `phi` e = 0 … 3; (6, 12000) `base` e = 1 … 3; (5, 6000) `phi` e = 0 … 7; (5, 6000) `base` e = 1 … 7; (5, 6000) `tol` e = 1 … 3;
then (6, 12000) e = 4 (`tol`, `base`, `phi`), (5, 6000) `tol` e = 4 … 7, (6, 12000) e = 5 …, in that order, as time allows. The per-job limit stays 2700 s.
n per ensemble is reported; with n < 8 COMPLETE fails, and PRED and STORED are computed on the n there are (std needs n ≥ 2; a verdict at n < 4 is not given).

### Amendment A2 (written 05:17 UTC, the jobs it names were started 05:17:11 UTC; no realization e ≥ 1 at the cells had finished)

The pilot (6, 12000, tol, e = 0) was stopped by its own limit after 2700 s (05:16 UTC); its record is in `stopped/` of the raw folder and it is not a realization. The three realizations of that ensemble
started under A1 (e = 1, 2, 3, started 04:50 UTC, 1580 s old) were stopped by hand at 05:17 UTC as certain to meet the same limit; their logs are in `stopped/`. Changes: (1) the per-job limit of the (6, 12000) `tol` job is 5400 s
(one job, e = 1, started at once; its estimate for the cut-off is 3600 s); the other limits stay 2700 s. (2) The queue after it is by e, so that the ensembles grow together:
for e = 0 … 7, (6, 12000) `phi`, (6, 12000) `base`, (5, 6000) `phi`, (5, 6000) `base` (finished ones skipped); then (5, 6000) `tol` e = 1 … 7 and (6, 12000) `tol` e = 2 … if time is left; the cut-off rule of A1 stands (06:40 UTC).
(3) The `tol` ensembles will have n = 1 … 2 (5, 6000: e = 0 done, 1080 s) and n ≤ 2 (6, 12000), which gives no verdict (n < 4): they are reported as single values against the prediction and the stored value.
Their PRED and STORED rows are then "no verdict" and COMPLETE fails. The #198 bar stands as the rule's output (above), tested by the `base` ensemble at (6, 12000) only through the A-carries-over reading of `tol`.

### Results

Status: **numerical evidence**. Every number is in `taylor_drift_output.txt` (the section "#271", from `floor-check`; raw folder `negative-mass-raw/I271-negative-mass-sprite2`).
Run 2026-12-24 on a sprite (Python 3.14.4, numpy 2.5.4, scipy 1.18.1, 4 processes). **Not complete**: 33 of the 48 declared realizations exist (COMPLETE fails);
the `tol` ensembles are 1 realization at (5, 6000) and none at (6, 12000) (see Amendments A1 and A2 and "What failed").

**Answer.** At both cells the floor A (γ/1000)² holds within the declared factor 3 for `base` and `phi` (n = 8 each), and #114's stored values for those variants lie inside the ensembles
(|z| ≤ 1.09). The test as the issue states it (PRED and STORED) passes for the four ensembles that have a verdict. The ensembles' rms is 1.2 … 2.6 times the prediction at three of the four,
not 1.0: the declared A is low by about 2 at l = 5 (it was already low by 2.0 and 1.7 at γ = 1000 at rtol 1e-10). No ensemble has a verdict at rtol 1e-12.

| (l, γ) | name | n | mean | std | rms | predicted rms P | rms / P (PRED: 1/3 … 3) | #114 stored gap | z = (stored − mean) / std (STORED: ≤ 3) | median ε_Y (predicted) | median sin θ_min (predicted) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (5, 6000) | base | 8 | −9.4e-10 | 1.48e-8 | 1.39e-8 | 5.4e-9 | 2.57 pass | +5.44e-9 | +0.43 pass | 8.5e-14 (4.2e-14) | 8.0e-6 (8.0e-6) |
| (5, 6000) | phi | 8 | +1.0e-8 | 3.38e-8 | 3.32e-8 | 1.58e-8 | 2.10 pass | +4.70e-8 | +1.09 pass | 1.2e-13 (6.3e-14) | 4.0e-6 (4.0e-6) |
| (5, 6000) | tol | 1 | −1.5e-9 | none | 1.5e-9 | 5.4e-9 | no verdict | +3.11e-9 | no verdict | 1.2e-14 (4.2e-14) | 8.0e-6 |
| (6, 12000) | base | 8 | −6.5e-9 | 2.71e-8 | 2.62e-8 | 2.16e-8 | 1.21 pass | −1.92e-8 | −0.47 pass | 1.5e-13 (8.4e-14) | 5.7e-6 (4.0e-6) |
| (6, 12000) | phi | 8 | −1.8e-8 | 3.78e-8 | 3.95e-8 | 6.34e-8 | 0.62 pass | −5.07e-8 | −0.88 pass | 1.1e-13 (1.25e-13) | 2.9e-6 (2.0e-6) |
| (6, 12000) | tol | 0 | none | none | none | 2.16e-8 | no verdict | +1.34e-8 | no verdict | none | none |

Checks (`floor-check`: 16 pass, 1 fails; each of 14 mutations exits non-zero): PRED, STORED, EPS (median ε_Y within 3 of the prediction: ratios 2.03, 1.90, 1.80, 0.89), SIN (1.00, 1.00, 1.43, 1.43), IDD (|D| = product of the sines, 3e-12),
REPRO ((5, 1000, base) here against #196's: std 2.94e-10 against 2.95e-10, means z +1.58, median ε_Y 1.39e-14 against 7.0e-15), C_REF, CJ5 and CJ6 (the crate's J tables: 1.00 and 1.02 ulp rms) and the planted controls pass; COMPLETE fails.
The reproduction of #196's cell: the one realization (5, 1000, base, e = 0) differs from #196's by 4.1e-10 in D (the std of the ensemble is 2.9e-10, and #196 measured 3.8e-10 … 1.5e-9 between machines).

**Information, not checks.** The exponent of the rms between γ = 1000 (#196's CJE, rtol 1e-10) and 6000 at l = 5 is p = 2.14 (base) and 2.10 (phi); the PRED window cannot tell p from 2 within 0.61 at this γ ratio, so this is the finer reading.
ε_Y / sin θ_min / (γ/1000)² is 2.96e-10 and 8.26e-10 at (5, 6000) (1.46e-10 and 4.36e-10 at γ = 1000, rtol 1e-13 there and 1e-10 here), and 1.84e-10 and 2.71e-10 at (6, 12000): A at l = 6 is 0.62 and 0.33 times A at l = 5, and the smallest sine at l = 6 is 1.43 times its 1/γ value
(the factor the design gave for the carry). With A recalibrated on the rms of #196's CJE at γ = 1000 (3.0e-10 and 7.7e-10) the ratios are 1.28 and 1.20 at (5, 6000) and 0.61 and 0.36 at (6, 12000).

**#198's bar, from the prediction.** (6, 12000), rtol 1e-12: P = 2.16e-8, bar = 3 P = 6.5e-8. There is no `tol` ensemble there. At rtol 1e-10 (`base`) all 8 realizations have |gap| ≤ 3.8e-8 and `phi` ≤ 5.3e-8; #114's rtol 1e-12 value is +1.34e-8 and is inside the bar.
The stored `phi` (5, 6000) value 4.70e-8, CAP5c's failing cell, is 1.09 std from the ensemble mean (std 3.38e-8): it is within scipy's own spread, as #196 read.

**What failed or does not hold.**
- The `tol` ensembles. A `tol` realization costs 4.3 times a `base` one at (5, 6000) (1080 s against 249 s) and more than 10 times at (6, 12000) (the pilot and the e = 1 job were stopped at 2700 s and 5400 s, with 4 processes running); I assumed under 2240 s. There is no verdict at rtol 1e-12.
- The AUX diagnostic (A_6 at (6, 1000)) was not run. The l = 6 test therefore tests γ² and the carry of A together; A_6 / A_5 = 0.62 and 0.33 at the cells says A is not l-independent, but the rule's window absorbs it.
- PRED at (5, 6000, base) is at 2.57 of 3; with n = 8 the std has a 27% error. A failure of the rule at 3.0 would have been inside the sample error.
- The STORED test compares a `PolarProblem` value (scipy's star, generated J, the win laptop) with exact-J ensembles on another machine; it passes, which does not separate the pieces.
- Discrepancy with #196's note: the std of #196's (1000, base, 1e-10) ensemble is 2.95e-10, the note's table prints 3.0e-10 (a rounding; C_STAT takes one unit of the last digit and prints it).
- The rule "no verdict below 4 realizations" (A1) was coded after partial data (n = 1 … 2) had been printed; the rule itself predates them, and the mutation `min_n1` shows its effect (PRED and STORED fail on the n = 1 ensemble, nan std).
  The exponent, A_eff and signed-gap lines were added to the printout after the data; no threshold was changed. `factor10` and `nstd10` fire in their planted controls; on the real data PRED and STORED pass under them because the data lie inside the windows.
- Amendments A1 and A2 (the queue and the limits) were written after the pilot and during the runs; each says what it was declared before.

### Coordinator's review (#271)

Read: the design (saved 04:23 UTC on 2026-12-24 as `DESIGN.md`, kept as `DESIGN_0423_original.md` in raw, before any realization at
the cells), A1 and A2, the report and the diff. The diff adds only (no existing line of `taylor_drift.py`, of the earlier sections or
of `taylor_drift_output.txt` changes), as the task required.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, `taylor_polar` built with
`cargo build --release` in `taylor_polar/`), from this directory:

```
D=../../../negative-mass-raw/I271-negative-mass-sprite2
python taylor_drift.py floor-check --dir=$D/jsonl --raw=../../../negative-mass-raw --steps=$D/crate_star_steps.jsonl \
  --jtable5=$D/crate_jtable_l5.jsonl --jtable6=$D/crate_jtable_l6.jsonl            # add --mutate=gamma_exp1 --only=C_PRED,PRED
```

- `floor-check` on the stored realizations: 16 pass and COMPLETE fails (33 of 48), exit 1, as on the sprite. Every line equals the
  sprite's except CJ5 and CJ6, whose 60-digit star is recomputed here: rms 1.15 and 1.13 ulp, max 3.9 ulp, against 1.00, 1.02 and
  3.4, 3.0 on the sprite (bars 10 and 100).
- One mutation, `gamma_exp1` on C_PRED and PRED: exit 1, the same lines as on the sprite.
- The three copies of the l = 5 J table in raw (`crate_jtable_l5.jsonl`, `crate_jtable_l5_from_I196.jsonl`,
  `dev_jsonl/jtable_l5_regen.jsonl`) and `I196-mac/crate_jtable_l5.jsonl` have one sha256 (fe789b23…c119); raw keeps the first.

Not rerun: the realizations, `floor-cplanes` and the other 13 mutations. The verdicts stand as the section states them: PRED and
STORED pass for the four ensembles with n = 8, and there is no verdict for the two `tol` ensembles (n = 1 and 0), so #198's
rtol 1e-12 value at (6, 12000) is read against the declared bar 6.5e-8 with no rtol 1e-12 ensemble behind it.

## Coordinator's review

Review of branch `wip/i196-polar-drift` at 64b4e35 and raw `I196-mac` at edd24a2a, recorded in negative-mass-raw `I196-mac-review`.
On the Mac, nice 10, under a load of 20 to 60 from other projects.

- **Scope.** The branch adds the script, its output and this note. The crate gains commands only: `starsteps`, `jtable`, the variant
  `phio24`, and `rows planes=1`. `DOut` gains the two planes. The default rows are unchanged (REP, and #187's rows through `rows`).
- **Rerun.** `taylor_drift.py check` on the stored runs, with the crate built in the review worktree, gives the note's verdicts: 8
  pass, and COMPLETE fails on the seven cases not run. The first two rerun attempts failed on the coordinator's side, from missing
  arguments and an unbuilt crate; their logs are kept.
- **No independent code.** This is a diagnostic study. Its claims rest on controlled comparisons: the extra-chunk realizations, the
  exact-J ensembles, and the plane angles against the crate's double-double planes. REP compares this Mac with the win laptop's stored D,
  so two machines enter.
- **Status.** The cause is "not established" by the declared rules, as the note says. The γ² reading is post hoc, and it predicts
  #187's top-γ gaps to within a factor of 3.
- **Applied.** `taylor_polar.md` gains the proposed #196 section and a correction of #187's step that does not follow.
- **Follow-ups.**
  - Task 1 (test the reading at (5, 6000) and (6, 12000)) is #271.
  - Task 2 (#198's bar from the floor) is added to #198.
  - Tasks 3 and 4 are not filed: the offset's sign and a double-double scipy path matter only if #271 fails.

## #686: the l = 6 floor coefficient A_6 at γ = 1000, and the exponent between 1000 and 12000

Status: **numerical evidence** when it is done; this part is the design, written and saved (`~/out686/DESIGN.md`, copied from this section) before the first
run at (l, γ) = (6, 1000). The results follow it under "Results". No sentence claims novelty.
Files: `taylor_drift.py` mode `a6-check` (new; `floor-cplanes` and `floor-run` are used as they are), the output appended to `taylor_drift_output.txt`
(heading "#686"); raw folder `negative-mass-raw/I686-negative-mass-sprite1` (README first).

### Design

**What is tested.** #271 carried A, the floor coefficient of the signed gap g = D_scipy / D_crate − 1 (rms ≈ A (γ/1000)², A = median ε_Y / median sin θ_min),
from l = 5 to l = 6 unchanged, so its test at (6, 12000) tested γ² and the carry together. Here A_6 is measured at (6, 1000) with #271's protocol
(`floor-cplanes` once per ensemble, `floor-run` for `extra_chunks` e = 0 … 7, the exact-J system, rtol 1e-10, atol 1e-14, scipy variants `base` and `phi`),
and the exponent p of the floor between γ = 1000 and 12000 is read with #271's (6, 12000) ensembles (8 realizations each, rtol 1e-10), against 2.

**Not blind in one respect.** #271's (6, 12000) ensembles and its (5, 1000, base) ensemble are in hand and were read before this design to write the predictions
below. No realization at (6, 1000) exists. The window sizes were set from the bootstrap spread of the existing ensembles (below), not from any (6, 1000) number.
Not available here: negative-mass-raw `I187-mac` and `I114-win` (the clone holds `I196-mac` and `I271-negative-mass-sprite2`), so the reference D of every gap is the crate's
double-double D of the same `rows` call, stored as `d` in each `cplanes_*.json` (the row #271 used from `I187-mac` is the same call; check C6_STATS reproduces #271's printed statistics from it).

**Definitions.** Per ensemble of n realizations: gaps g_e as in #271 (`fl_stats`: mean, std with ddof = 1, rms about zero). A_eff = median ε_Y / median of the realizations' smallest sine
(the definition of #196 and #271; the smallest sine is the same to 3 digits in every realization of an ensemble, so A_eff is the median ε_Y over a fixed sine). **A_6 = A_eff(6, 1000)**.
**Ensemble error of A:** the bootstrap standard deviation (4000 resamples of the n realizations with replacement, seed 686, each resample takes the median ε_Y and the
median smallest sine of the drawn realizations), given as an absolute value and relative to A_6, with the 16 … 84 % range of the resamples. This is a spread over chunk grids, not a rigorous bound.
**Exponent.** p_rms = ln(rms_12000 / rms_1000) / ln 12, rms of the signed gaps (as in #271's PRED) of the (6, 12000) and (6, 1000) ensembles of the same name (rtol 1e-10 at both).
Its error is the bootstrap SD of p_rms (4000 draws, each ensemble resampled on its own). p_A = ln(A_eff,12000 / A_eff,1000) / ln 12 with the same A_eff but not divided by (γ/1000)² is the
mechanism's exponent (ε_Y / sin θ_min ∝ γ^p). Both are computed for `base` and `phi`.

**Predictions (written before any run at (6, 1000)).** Basis B1: #271's effective values at its cells with the γ² law exact, A_eff(6, 12000) / 144 (from `floor_l6_g12000_*_e*.jsonl`):

| ensemble | A_eff(5, 6000) / 36 (#271) | A_eff(6, 12000) / 144 (#271) | **predicted A_6** | predicted A_6 / A_5 (B1) | A_5 matched (rtol 1e-10, γ = 1000) | basis B2: A_6 / A_5 from the crate's D |
|---|---|---|---|---|---|---|
| base | 2.96e-10 | 1.84e-10 | **1.84e-10** | **0.62** | 2.88e-10 (8 realizations of #271, in hand) | 0.70 |
| phi | 8.26e-10 | 2.71e-10 | **2.71e-10** | **0.33** | none in hand (S5 below; the declared A of #196 is 4.4e-10 at rtol 1e-13) | 0.70 |

B2: the crate's D at γ = 1000 is 2.76e-10 at l = 6 and 1.93e-10 at l = 5 (the note's "Carrying A to l = 6", from `I187-mac`; the l = 5 value is also in `cplanes_l5_g1000_base.json`), ratio 1.43. If ε_Y is the same at both l and the
whole ratio sits in the smallest sine (D is the product of three sines), A_6 / A_5 = 1 / 1.43 = 0.70. B1 is the prediction that carries the pass rule; B2 is reported beside it.
Predicted mechanism values at γ = 1000 (from #271's (6, 12000) ensembles, ε_Y and sine exactly ∝ γ and 1 / γ): smallest sine 6.88e-5 (base), 3.42e-5 (phi) (the l = 5 values 4.81e-5 and 2.39e-5 times 1.43);
median ε_Y 1.25e-14 (base), 9.2e-15 (phi). Predicted rms of the gaps at (6, 1000) = rms_12000 / 144 = 1.82e-10 (base), 2.74e-10 (phi), which gives p_rms = 2 by construction.

**Pass rules (each can fail).**

| name | rule | miss |
|---|---|---|
| A6 | A_6 within a factor 2 of the B1 prediction, for `base` and for `phi` (both) | either outside [½, 2] × prediction |
| RATIO | A_6 / A_5 (matched A_5, rtol 1e-10) within a factor 2 of 0.62 (`base`) and 0.33 (`phi`) | outside; `phi` has no verdict without S5 |
| SIN6 | median smallest sine within a factor 1.2 of 6.88e-5, 3.42e-5 | outside: the sine is not ∝ 1 / γ at l = 6 |
| EPS6 | median ε_Y within a factor 2 of 1.25e-14, 9.2e-15 | outside |
| EXPO (the issue's test) | \|p_rms − 2\| ≤ 0.30, for `base` and for `phi` (both) | either outside |
| EXPO_A (information, not part of the issue's pass) | \|p_A − 2\| ≤ 0.30 | reported with the discrepancy if EXPO and EXPO_A differ in verdict |

The factor 2 of A6, RATIO and EPS6: the bootstrap relative SD of A_eff in #271's ensembles is 0.18 (5, 1000, base), 0.21 and 0.39 (5, 6000), 0.27 and 0.16 (6, 12000), so the difference of
a new and a predicted ln A has an SD of about 0.3 … 0.4 and ln 2 = 0.69 is about 1.8 to 2.3 SD. The sine is deterministic to 3 digits, so 1.2 is generous. The bar 0.30 of EXPO:
for Gaussian gaps with n = 8 at both γ the SD of ln rms is 1 / √(2n) = 0.25 each, so SD(p_rms) = 0.25 √2 / ln 12 = 0.142 and 0.30 is 2.1 SD (C6_EXPO_MC checks this by simulation).
**Power, stated before the data.** A pass of EXPO means p is not ruled out within 0.30; a true p of 2.3 passes half the time and a true p = 2 misses 5 % of the time. A6 and RATIO cannot separate B1 from the carry
A_6 = A_5 for `base` (2.88e-10 / 1.84e-10 = 1.57 < 2): A6 passing at `base` does not show the carry wrong. For `phi` the carry is outside the window if the matched A_5 is near #271's A_eff(5, 6000, phi) = 8.26e-10 (a ratio of 3.1 to the prediction).
What counts as a miss of the whole prediction: any of A6, RATIO, SIN6, EPS6, EXPO outside its rule; the report then names which, and no threshold is changed.

**Supplementary S5 (not in the issue; declared here).** The matched A_5 for `phi` at rtol 1e-10 does not exist (#196's is at rtol 1e-13; #271's `phi` ensembles are at 6000 only), and #271's own
REPRO showed that rtol 1e-10 doubles ε_Y against rtol 1e-13. S5 = (5, 1000, phi), 8 realizations, same protocol, run after the (6, 1000) ensembles; used only for the denominator of RATIO and
for the information line "A_6 against the carried A_5"; its absence leaves `phi`'s RATIO without a verdict.

**Controls, planted truth first (each run with its mutation once; `a6-check` exits non-zero when any check fails).**

| check | pass criterion (written before) | mutation, and what it must do |
|---|---|---|
| C6_STATS | `fl_stats` on #271's stored ensembles, gaps against the cplanes `d`, reproduces #271's printed mean, std, rms (12 values, the four ensembles (5, 6000) and (6, 12000), `base`, `phi`) within one unit of the last printed digit | `stat_ddof0`: std off by 6.5 %, fail |
| C6_EXPO | deterministic planted ensembles with rms_12000 / rms_1000 = 12^p exactly: p = 2, 2.29, 1.71 pass; 2.31, 1.69, 1, 3 fail; p recovered to 1e-9 | `gamma_ratio6` (ln 6 for ln 12): p = 2 reads 2.77, fail |
| C6_EXPO_MC | 4000 simulated Gaussian ensemble pairs (n = 8, seed 686), true p = 2: share with \|p − 2\| ≤ 0.30 within [0.90, 0.99]; true p = 1.5 and 2.5: share ≤ 0.20 | `gamma_ratio6`: share at p = 2 falls below 0.90, fail |
| C6_A | planted records (ε_Y, sine at the predicted values, 5 % spread): A6 passes at scale 1, 1.9, 1 / 1.9; fails at 2.1, 1 / 2.1, 4; the bootstrap SD of a planted ensemble with identical members is 0 and of one with known spread matches a direct computation to 10 % | `factor10` (window 10): the scale 2.1, 4 rows pass, fail |
| C6_SCALE | planted ε_Y ∝ γ and sine ∝ 1 / γ pass EPS6 and SIN6; ε_Y / 6 and sine × 6 fail | `sin_nogamma`, `epsy_const`: fail |
| C6_COMPLETE | a synthetic set of the planned ensembles of 8 distinct realizations is complete | `drop_real` (one realization dropped, i.e. A from 7 realizations) and `dup_real`: fail |
| C6_DQUOTE | the crate's D at (6, 1000, base) from `cplanes_l6_g1000_base.json` within 1 % of 2.76e-10 and at (5, 1000, base) within 1 % of 1.93e-10 (the note's quoted values) | `dquote_swap` (l = 5 value for l = 6): 43 % off, fail |
| C6_BUILD | the crate built here reproduces #271's `cplanes_l5_g1000_base.json`: D to 1e-20 relative, both planes' largest principal angle ≤ 1e-14 | `build_l6` (compared with #271's (6, 12000) planes in place of (5, 1000)): fail |
| C6_REPRO | one realization (5, 1000, base, e = 0) rerun here (`floor-run`) against #271's record: \|ΔD / D\| ≤ 3e-12 (a hundredth of the ensemble std 2.9e-10; bit-identical is expected on the same image and thread count), ε_Y within a factor 2 | `repro_e1` (compared with #271's e = 1): ΔD ~ 1e-10 … 1e-9, fail |
| C6_J6 | `jtable --l=6` regenerated here, byte-identical (md5) to #271's `crate_jtable_l6.jsonl`; the crate's star steps byte-identical to `crate_star_steps.jsonl`; `check_CJ_l` at (6, 1000): rms ≤ 10 ulp, max ≤ 100 ulp (#271's bars) | `cj_shift` (existing): fail |
| IDD | \|D\| = product of the three sines on every new realization (bar 1e-6, #271's) | `idd_drop`: fail |

A control that fires on real data stops the work until the cause is known; no threshold is changed after data. The existing `floor-check` is not changed and needs `I187-mac` and `I114-win`, which are not
in this clone, so it is not rerun here (said in the report); every existing mode's behavior is checked unchanged by `git diff` of the script (additions only, no existing line changed) and by running
`check` and `floor-check` with the same arguments on a copy of the original script and on the edited one (their outputs are compared with `diff`; both stop on the missing `I187-mac` in the same way).

**Cost and limits.** At most 4 processes, `nice -n 10`, `OMP_NUM_THREADS=1`, one realization per process. Estimated 50 s a realization at (6, 1000) (36 s at (5, 1000) in #271), the crate's planes and D
once per ensemble. A job not finished in 1500 s is recorded as stopped and is not a realization. Stop at 3 h of work.

**A1 (wording only, 2026-12-24 14:21 UTC, before any run at (6, 1000); the original is kept as `DESIGN_1421_original.md` in raw).** Two sentences were corrected: the `phi` carry sentence under "Power" and the sentence on how unchanged modes are checked. No number, rule or prediction changed.

**A2 (written 2026-12-24 14:27 UTC, after C6_REPRO fired and before any realization at (6, 1000); e = 0 of the control, the three kernel runs below and e = 1, 2 of C6_REPRO8 had run).**
C6_REPRO fired: (5, 1000, base, e = 0) rerun here gives D = −1.93018596409e-10 against #271's −1.93018596339e-10, \|ΔD / D\| = 3.6e-10 (bar 3e-12), ε_Y 3.7e-14 against 2.0e-14. C6_BUILD, C6_J6_FILES and CJ6 passed.
The stop rule applied and the cause was sought before any run of record. Tests (`repro_dx/` in raw, same job, one process): a rerun here is bit-identical (D −1.9301859640858825e-10); `OPENBLAS_CORETYPE=Haswell` bit-identical to the default (so presumably the kernel this machine selects; not read from OpenBLAS);
`Sandybridge` gives −1.930185963457361e-10 (ε_Y 2.2e-14); `Nehalem` −1.93018596286386e-10 (ε_Y 7.0e-15); `SkylakeX` stops with an illegal instruction (no AVX-512 here). This machine is an AMD EPYC (family 25, AVX2, FMA);
#271's sprite2 was an Intel Xeon. So the declared expectation "bit-identical on the same image" was wrong: scipy's integrator at this γ returns a different draw of the rounding floor when the BLAS kernel differs, and kernels follow the CPU.
It is not a defect of the build (C6_BUILD: D identical, planes within 3e-16) or of the inputs (C6_J6_FILES byte-identical). That sprite2 ran the SkylakeX kernel is not tested (it cannot be here).
**Consequence.** C6_REPRO keeps its declared bar and **stays a failing check** (the final `a6-check` therefore exits 1 on it, and the report says so). A new check is added, declared here before its data is complete:
**C6_REPRO8**: the eight realizations (5, 1000, base) e = 0 … 7 rerun here against #271's eight, with #271's own REPRO criteria (written before its data): std ratio within [1/3, 3], means within 3 standard errors of their difference, median ε_Y within a factor 3; mutation `repro_scale` (gaps × 10). Its pass says the realizations here are draws of
the distribution #271's ensembles sample, which is what the exponent between the two machines' ensembles needs; its failure would mean the (6, 1000) ensembles cannot be compared with #271's (6, 12000) ones and the exponent would not be read. No (6, 1000) number is used for it.
The (5, 1000, base) ensemble of this machine also gives a second A_5 (matched, this machine), reported beside #271's. No rule, prediction or window of the design changed.

**A3 (written 2026-12-24 14:29 UTC, after the eight (5, 1000, base) realizations of this machine, before any realization at (6, 1000)).**
C6_REPRO8 passes (gap std 2.94e-10 here and 2.94e-10 in #271's ensemble, means z +0.06), but the median ε_Y here is 5.85e-15 against #271's 1.39e-14 (ratio 0.42, inside the bar 3), so A_5 (median ε_Y / median sine, rtol 1e-10, γ = 1000, `base`) is
1.22e-10 here and 2.88e-10 on sprite2. The kernel dependence of D (A2) shows in ε_Y. The B1 predictions come from sprite2's (6, 12000) ensembles, so A6 and EPS6 compare two machines. Changes, declared before any (6, 1000) data:
(1) **RATIO is computed with the A_5 of the same machine**: `base` from the eight realizations of C6_REPRO8 here, `phi` from S5 here (the rule and the factor 2 are unchanged; the predictions 0.62, 0.33 are ratios of sprite2's own cells). RATIO_271 (A_5 of #271's ensemble, `base` only) is information.
(2) Information, not a rule: A_6 × (A_5 of sprite2 / A_5 here) for `base`, the machine-corrected A_6, against 1.84e-10; and the same correction for `phi` if S5 here exists, with #271's `phi` A_5 unavailable at γ = 1000, so none for `phi`.
(3) A6, EPS6, SIN6 and EXPO are as designed (the miss rule stands whatever the machine does). If A6 or EPS6 miss and the machine-corrected value is inside the window, the report says that the miss is read as a machine effect and not as an l effect, as a reading and not as a pass.
(4) Supplementary S12 (not in the issue), run only if time is left after S5: the (6, 12000) `base` ensemble rerun here, to separate the machine from l in A_eff; it costs about 515 s a realization on sprite2 (4 processes, 8 realizations, about 25 min per 4). It is read as information beside A6 and EXPO_A, with no rule of its own.

**A4 (written 2026-12-24 14:33 UTC, after the (6, 1000) realizations had finished and their checks had been read once; S5 not finished).**
Read once: A6, EPS6, SIN6, EXPO and EXPO_A pass; RATIO (A3's same-machine A_5) fails for `base`: A_6 / A_5 = 1.40 against 0.62 (ratio 2.26 > 2), because A_5 here is 1.22e-10 against sprite2's 2.88e-10 (the eight ε_Y here: 3.7e-14 … 1.4e-15, median 5.9e-15; sprite2's: 2.0e-14 … 3.0e-15, median 1.4e-14).
Whether this is the machine or the draw of eight is open. Supplementary **S5b** (information, no rule, nothing in the issue's pass depends on it): (5, 1000, base) e = 8 … 23 here, 16 more realizations of the same protocol, to read A_5 here on 24 and its bootstrap SD.
The line "machine-corrected A_6" of A3 (2) assumes the machine factor of l = 5 holds at l = 6; A_6 here (1.7e-10) is already inside 10% of sprite2's (6, 12000) value, so the correction is not applied to any verdict and is printed only. RATIO's verdict stands as declared in A3.

### Results

Status: **numerical evidence**. Every number is in `taylor_drift_output.txt` (the section "#686", from `a6-check`; raw folder `negative-mass-raw/I686-negative-mass-sprite1`, README first).
Run 2026-12-24 on a sprite (`negative-mass-sprite1`, AMD EPYC; #271's ensembles are from `negative-mass-sprite2`, an Intel Xeon), 4 processes. 16 of 16 declared realizations at (6, 1000) exist (COMPLETE6 passes);
S5 (8) and S5b (16 more) and S12 (8) were also run, as information. `a6-check` on the data of record: 19 pass, 2 fail (C6_REPRO and RATIO), exit 1; each of the 14 mutations exits 1 on the checks it concerns (the mutation of C6_REPRO cannot show anything, the check fails without it).

**Answer.**

1. **A_6 at γ = 1000** (median ε_Y / median smallest sine, rtol 1e-10; error = bootstrap SD over the 8 realizations, 4000 resamples, a spread over chunk grids and not a bound):

| ensemble | A_6 | bootstrap SD (relative) | 16 … 84 % | predicted (B1) | A_6 / prediction (A6: ½ … 2) | median ε_Y (predicted) | smallest sine (predicted) |
|---|---|---|---|---|---|---|---|
| base | 1.71e-10 | 3.8e-11 (22 %) | 1.38e-10 … 1.97e-10 | 1.84e-10 | 0.93 pass | 1.17e-14 (1.25e-14) | 6.877e-5 (6.88e-5) |
| phi | 2.58e-10 | 7.2e-11 (28 %) | 1.90e-10 … 2.90e-10 | 2.71e-10 | 0.95 pass | 8.8e-15 (9.2e-15) | 3.419e-5 (3.42e-5) |

   A6, EPS6 and SIN6 pass. The smallest sine at l = 6 is 1.43 times the l = 5 value (4.81e-5) at γ = 1000 and falls as 1/γ to 12000 (SIN6 ratio 1.000), as #271 read at the cells.
2. **The exponent between 1000 and 12000** with #271's (6, 12000) ensembles (EXPO, bar |p − 2| ≤ 0.30): p_rms = **1.98** (bootstrap SD 0.08) for `base` and **1.88** (SD 0.13) for `phi`; both pass. The mechanism's exponent (EXPO_A, information) is p_A = 2.03 (SD 0.17) and 2.02 (SD 0.14).
   The two ensembles come from two machines; S12 (the (6, 12000) `base` ensemble rerun here, 8 realizations) gives the same-machine values p_rms = 1.92 (SD 0.11) and p_A = 1.84 (SD 0.14).
   The bar 0.30 is 2.1 SD of the sampling spread of p_rms for n = 8 (C6_EXPO_MC: 95.3 % of simulated ensemble pairs with true p = 2 fall inside; 8.6 % and 8.8 % at true p = 1.5 and 2.5).
3. **A_6 / A_5 is not what was predicted for `base`** (RATIO fails, as declared in A3 with the A_5 of the same machine):

| ensemble | predicted (B1; B2) | A_5 here (rtol 1e-10, γ = 1000, n = 8) | A_6 / A_5 here | RATIO (factor 2 of B1) | A_6 / A_5 with #271's sprite2 A_5 (2.88e-10, information) |
|---|---|---|---|---|---|
| base | 0.62; 0.70 | 1.22e-10 | 1.40 (ratio to the prediction 2.26) | **fail** | 0.59 |
| phi | 0.33; 0.70 | 4.2e-10 (S5) | 0.61 (ratio 1.85) | pass | no A_5 at γ = 1000 on sprite2 |

   With the 24 realizations of S5b (e = 0 … 23) A_5 here is 1.57e-10 (bootstrap SD 16 %) and A_6 / A_5 = 1.09. The carry A_6 = A_5 is within a factor 2 of the measurement for both ensembles (1.40 and 0.61 times it); the ratio 0.62 of #271's cells is outside the same-machine measurement for `base` only.
   The ensembles do not separate A_6 / A_5 = 0.62, 0.70 and 1 at n = 8: the values run from 0.59 to 1.40 with the machine and the draw.

| acceptance criterion | result |
|---|---|
| A_6 at γ = 1000 with its ensemble error | 1.71e-10 ± 0.38e-10 (base), 2.58e-10 ± 0.72e-10 (phi), bootstrap SD |
| exponent between 1000 and 12000 against 2, stated bar | p_rms = 1.98 ± 0.08 and 1.88 ± 0.13, bar 0.30: pass |
| the prediction for A_6 / A_5 written before the run | in "Predictions" above (saved 14:21 UTC; A1 is wording; A2 and A3 were declared before any (6, 1000) realization; A4, the supplementary S5b, after one reading of the checks, information only) |
| each check can fail | 14 mutations, each exit 1; C6_REPRO fails unmutated |

**What failed or disagrees.**
- **C6_REPRO** (bit-level reproduction of one #271 realization) fails: |ΔD / D| = 3.6e-10. Cause found (A2): the BLAS kernel; `OPENBLAS_CORETYPE` Sandybridge and Nehalem give other D at the same size, a rerun and Haswell are bit-identical. Not tested: that sprite2 used SkylakeX (not runnable here).
  C6_REPRO8 (distribution level, #271's REPRO criteria) passes: gap std 2.94e-10 against 2.94e-10, means z +0.06.
- **A_5 differs between the machines**: median ε_Y 5.9e-15 here (n = 8; 7.6e-15 on 24) against 1.4e-14 on sprite2 (Mann-Whitney p = 0.057), A_5 1.2e-10 (1.6e-10 on 24) against 2.9e-10. At (6, 12000) `base` the same comparison gives median ε_Y 9.4e-14 here against 1.5e-13 (p = 0.57; A_eff 1.65e-8 against 2.64e-8).
  The gap's own rms agrees (S12 rms 2.24e-8 against 2.62e-8; (5, 1000) std 3.04e-10 against 2.94e-10). So ε_Y, and with it A, shifts by a factor of about 0.5 to 0.6 with the machine at both l, at a significance near 2 SD, and the rule A6 compares A_6 here with sprite2's cells.
  The "machine-corrected A_6" line (4.0e-10) multiplies by the l = 5 factor 2.4 and is not supported by the l = 6 comparison (S12, factor 0.6); it is printed as information only.
- **RATIO fails for `base`** (above). Its rule was set in A3 after C6_REPRO8 showed the A_5 difference and before any (6, 1000) number; the predictions 0.62 and 0.33 are ratios of sprite2's own cells.
- **`floor-check` of #271 and the stored-#114 tests were not rerun** (`I187-mac` and `I114-win` are not in the clone here); the reference D of every gap is the cplanes `d` of the same crate call, and C6_STATS reproduces #271's twelve printed statistics from it.
- A2, A3 and A4 were written during the work; each says what had run before it. S5b's first launch wrote to the C6_REPRO8 folder by mistake and was stopped by PID before any file was written (four logs in `dev/` of the work directory, not in raw).
- The unchanged modes: `git diff` shows additions only (0 deletions in the script, the note and the output file). The original script (`git archive HEAD`, in a temporary folder) and the edited one give identical output (paths and line numbers normalized, `diff` empty, exit 1 on both) for `floor-check` (24 lines; both stop at the missing `I187-mac`) and for `check` on `I196-mac` (both pass IDENT, CS and RMX and stop at `check_CJ`, which needs `--jtable`); the logs are in raw `dev_unchanged/`.

**Recommended follow-ups.**
1. Run `floor-check`'s stored-#114 tests once with `I187-mac` and `I114-win` present, and rerun `a6-check` on the Mac (kernel dispatch there differs again) to see the third machine's A_5 and A_6.
2. Pin the BLAS kernel (`OPENBLAS_CORETYPE`) in the floor protocol, or record it in each realization, so the ensembles of one issue are comparable; ε_Y and A move by about 2 with the machine.
3. Give A at both l from one machine at a larger n (S5b took 16 realizations in 3 minutes at (5, 1000)): 24 or more at (6, 1000) would decide 0.62 against 1 for A_6 / A_5.
4. Nothing here separates A_6 from A_5 inside #271's factor-3 window, so the carry costs nothing against this data; it is not shown to hold more tightly than that.

### Coordinator's review (#686)

Read: the design as first saved (raw `DESIGN_1421_original.md`, 14:21 UTC, before any run at (6, 1000)), amendments A1 to A4,
the results, the discrepancies and the diff. The files are those the task names; `taylor_drift.py` gains the `a6-check` mode
and no existing mode changes (no line deleted).

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python` with numpy on Accelerate, one thread, `nice -n 10`), into raw
`I686-negative-mass-sprite1/mac_review` (`run_review.sh` there):

- `a6-check` on the stored realizations: 19 of 21, C6_REPRO and RATIO failing, the sprite's verdicts.
- `a6-check --mutate=gamma_ratio6`: C6_EXPO, C6_EXPO_MC, EXPO and EXPO_A fail, the declared set.
- One realization on a third machine, (5, 1000, base, e = 0) through `floor-cplanes` and `floor-run` (`repro_mac/`): the crate's
  D is the same to all printed digits; the signed gap g = D_scipy / D_crate − 1 and ε_Y are

  | machine (BLAS) | g | ε_Y |
  |---|---|---|
  | #271, sprite2, Intel (OpenBLAS) | +4.17e-10 | 2.0e-14 |
  | #686, sprite1, AMD EPYC (OpenBLAS) | +7.79e-10 | 3.7e-14 |
  | Mac, Apple M (Accelerate) | +6.07e-12 | 5.7e-16 |

  One realization, read post hoc; it is not an ensemble. It says the floor's size is set largely by the BLAS: a factor of about
  70 between Accelerate and the two OpenBLAS kernels here, against the factor 2 between the two OpenBLAS kernels that A2 found.
  2026-12-25: not borne out by ensembles. In #720 (below) A on Accelerate is 0.76 to 1.57 times A on OpenBLAS, and this
  realization is the second lowest of its 24.

Rulings and remarks.
- RATIO stays failed for `base` as declared. A3's switch to a same-machine A_5 came before any (6, 1000) number and is kept; with
  the Mac datum above, an A measured on one BLAS does not carry to another, so the ratio's miss is read as a machine question,
  as the section says.
- C6_REPRO stays failed at its declared bar (bit identity); C6_REPRO8, added in A2, passes.
- A_6 and the exponent (p = 1.98 ± 0.08, 1.88 ± 0.13) hold on one BLAS (the AMD sprite's, with #271's Intel ensembles at
  γ = 12000; S12 on one machine gives 1.92 ± 0.11). Status: *numerical evidence*.
- The two 19 MB copies of #271's J table (`inputs/`, `repro/…_regen`) are byte-identical to `I271-negative-mass-sprite2/
  crate_jtable_l6.jsonl` (md5 4878a41b…) and are not kept in negative-mass-raw; the review ran against #271's file.

## #720: the floor A per BLAS at l = 5 and 6

Status: **numerical evidence** when it is done; this part is the design, committed and posted on the issue before any realization of record. The results follow it under "Results".
No sentence claims novelty.
Files: `taylor_drift.py` modes `blas-info` and `blas-check` (new) and the option `--record-blas` of `floor-run` (new; no existing mode's output changes; `floor-cplanes` and `floor-run` are used otherwise as they are),
`taylor_drift_i720_mac.sh` (the Accelerate part, run by the coordinator on the Mac), the output appended to `taylor_drift_output.txt` (heading "#720"); raw folders `negative-mass-raw/I720-dh170` and `I720-mac` (README first).

### Design

**What is tested.** #271 and #686 measured the floor A of the signed gap g = D_scipy / D_crate − 1 (rms ≈ A (γ/1000)², A_eff = median ε_Y / median smallest sine) on OpenBLAS.
#686's review ran one realization, (5, 1000, base, e = 0), on the Mac (Accelerate): g = +6.07e-12 and ε_Y = 5.67e-16, against ε_Y of 2.0e-14 (sprite2, Intel Xeon) and 3.7e-14 (sprite1, AMD EPYC) for the same realization.
That is a factor of about 70 between BLAS and about 2 between OpenBLAS kernels (#686, A2). A, measured on OpenBLAS, may not carry to another BLAS, and #198's bar (the comparison of #114's (6, 12000) value) is built on A.
Here A is measured per BLAS and kernel at both l with #686's protocol.

**Not blind in one respect.** The Mac's single realization and sprite1's 24 realizations at (5, 1000, base) are in hand and were read before this design to write the predictions below. No realization of this issue exists.
The windows below were set from the spread of ε_Y in sprite1's ensemble and the planted calibration; no number of an ensemble of this issue was used.

**Ensembles.** 24 realizations (`extra_chunks` e = 0 … 23) at each of (l, γ) = (5, 1000) and (6, 1000), `base` (rtol 1e-10, atol 1e-14, the exact-J system), through `floor-cplanes` once per l and `floor-run`, unchanged, on:

| tag | BLAS and kernel | machine | folder |
|---|---|---|---|
| `hsw` | OpenBLAS, `OPENBLAS_CORETYPE=Haswell` | dh170-fedora (Intel Core i7-7700, AVX2, no AVX-512) | `I720-dh170/hsw_l5`, `hsw_l6` |
| `nhm` | OpenBLAS, `OPENBLAS_CORETYPE=Nehalem` | the same | `I720-dh170/nhm_l5`, `nhm_l6` |
| `acc` | Accelerate | the coordinator's Mac (its CPU is in each sidecar), run by the coordinator | `I720-mac/acc_l5`, `acc_l6` |

The default kernel here is Haswell (probed: unset → Haswell). Haswell is pinned in `hsw` so the tag is not the machine's default; Nehalem is the kernel with the widest single-draw spread in #686 (A2: Haswell ε_Y 3.7e-14, Nehalem 7.0e-15, Sandybridge 2.2e-14 on sprite1).
Probed here: `Zen` falls back to Haswell, and `SkylakeX` is reported but stops with an illegal instruction, so neither is a kernel of this issue. One thread per process (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`), `nice -n 10`.
The wheels (numpy 2.5.4, scipy 1.18.1, and their two bundled OpenBLAS libraries, 0.3.34.106.0 for numpy and 0.3.31.dev for scipy) are those of the sprites. Both libraries enter: numpy's through `np.linalg`, scipy's through the integrator and `scipy.linalg`.

**Each kernel is shown to be the one used.** `threadpoolctl` is not installed in the shared environment and is not added. `blas-info` loads numpy and scipy and calls `np.linalg.qr`, reads the loaded libraries from `/proc/self/maps` (`_dyld_image_*` on macOS) and asks
each OpenBLAS library for its own report (`scipy_openblas_get_corename[64_]`, `get_num_threads`, `get_config`, via ctypes), so the kernel is what the library chose and not what the environment asked for.
(1) Every realization writes this in its own process as a sidecar `floor_l{l}_g1000_base_e{e}.blas.json` beside its record (`floor-run --record-blas`), with the machine's name and CPU, versions, the environment variables and the libraries; the record's fields are not changed, and a sidecar does not match the record glob of `fl_load`.
(2) B_TAG reads the sidecars: one BLAS, kernel, CPU, machine and set of versions per ensemble; the kernel named by both OpenBLAS libraries equals the tag's; one thread each; `OPENBLAS_CORETYPE` equals the tag's.
(3) B_PIN starts fresh processes under each `OPENBLAS_CORETYPE` and under none, and checks the same. (4) The two kernels give different bits (information line: how many of the 24 D agree, and D of e = 0 under each).

**Recording.** The option `--record-blas` of `floor-run`, as above. The Mac runs the same code with the same option.

**Reuse first.** Before any new realization, `floor-run` runs #686's stored (5, 1000, base, e = 0) on this machine with `OPENBLAS_CORETYPE` unset (folder `I720-dh170/repro`). B_REPRO: D (the printed string), ε_Y and the three sines bit-identical to sprite1's stored record
(`I686-negative-mass-sprite1/repro/floor_l5_g1000_base_e0.jsonl`), the sidecar says Haswell, and the pinned `hsw_l5` e = 0 is the same record. The same wheels and the same kernel are expected to give the same bits on a different x86 CPU (sprite1 is AMD, here Intel);
if they do not, the difference is stated and diagnosed before any other run. Information line: how many of the 24 Haswell-pinned realizations have D bit-identical to sprite1's 24 (predicted: all).

**Definitions.** As #686: A_eff = median ε_Y / median of the smallest sines (`a6_A`); the error of A is the bootstrap SD of ln A (4000 resamples of the 24 realizations with replacement, seed 720; the draws are those of `a6_boot(a6_A, ...)` from the same stream, bit for bit, B_PLANT_EQ),
a spread over chunk grids and not a rigorous bound. The rms gap A_rms = rms(g) / (γ/1000)² is reported beside A_eff with its bootstrap SD; no rule rests on it. R = A_Accelerate / A_OpenBLAS (per l and per kernel); its error is the bootstrap SD of ln R with the two ensembles resampled on their own.
The smallest sine is the same to 3 digits in every realization, so R is the ratio of median ε_Y.

**Predictions (written before any realization of this issue).**

| name | prediction | rule | basis |
|---|---|---|---|
| P_RATIO | R = 0.075 on both OpenBLAS kernels at l = 5 and 6 | window "Mac": R in [0.0125, 0.45] (a factor 6 about 0.075); window "carry": R in [0.5, 2]. The windows are disjoint | 5.67e-16 (Mac, one realization) / 7.55e-15 (median ε_Y, sprite1's 24) = 0.075. A factor 6 is exp(2 × 0.89), 0.89 the SD of ln ε_Y of sprite1's 24, the SD of a single draw; a factor 2 is #686's A2 |
| P_KERNEL | A_Nehalem / A_Haswell in [½, 2] at each l | held iff inside | #686's A2 read a factor 2 between OpenBLAS kernels; its single draws (Nehalem 5.3 times below Haswell) are consistent with either |
| P_L | on one BLAS, A_6 / A_5 is 0.62 (#271's B1) or 1 (the carry) | per ensemble group: with r = A_6 / A_5 and s the bootstrap SD of ln r, H(h) is rejected iff \|ln r − ln h\| > 2 s; the data decide iff exactly one of H(0.62), H(1) is rejected | #271's B1 and the carry of #196 |
| P_BIT | the 24 Haswell-pinned (5, 1000, base) are bit-identical to sprite1's 24 | information | same wheels, same kernel |

The verdict on P_RATIO per (l, kernel), from R and s: **carry** if R is in the carry window and the interval R exp(±2 s) misses the Mac window; **mac** if R is in the Mac window and the interval misses the carry window; **undecided** if R is in one window and its interval reaches the other;
**neither** if R is in neither. The combined statement "A carries between BLAS" needs carry at all four (l, kernel); "A does not carry" needs mac at all four; any other result is reported per case and no combined statement is made.
For P_L the two OpenBLAS kernels are pooled (n = 48 per l) only if P_KERNEL holds at both l and the Mann-Whitney p of ε_Y between the kernels is ≥ 0.01 at both; if not, P_L is read per kernel. Accelerate is its own group.
P_RATIO, P_KERNEL, P_L and P_BIT are printed as `PRED` lines (held, not held, undecided) and do not count toward the exit code; a miss is a finding that is reported, and no window changes after data.

**Planted case first (written before the real ensembles are read; each can fail, B_PLANT_*).** Ensembles of known A through the same estimator and bootstrap: ε_Y = A × (sine) × exp(σ z), z standard normal, σ = 0.89 at l = 5 and 0.54 at l = 6 (the SDs of ln ε_Y of sprite1's (5, 1000) and (6, 1000)), the real smallest sines
(4.8138e-5, 6.877e-5), Gaussian gaps of rms 1.9 A (sprite1's 2.98e-10 / 1.568e-10), n = 24, A = 1.57e-10 and 70 A. 1000 planted ensembles per row, bootstrap of 1000 resamples, seed 720. The bars were set on the planted data, not on a real ensemble.

| check | pass rule | what it shows |
|---|---|---|
| B_PLANT_EQ | the vectorized bootstrap draws of ln A_eff equal ln of `a6_boot(a6_A, ...)` from the same stream, bit for bit | the estimator and bootstrap of the planted case are #686's |
| B_PLANT_A | at A and at 70 A: the share of ensembles with \|ln Â − ln A\| ≤ 2 s in [0.85, 0.97], for A_eff and for the rms gap | the estimator's error bar means what it says, at both sizes of the floor |
| B_PLANT_R | pairs of ensembles with true A_Accelerate / A_OpenBLAS = 1: carry ≥ 0.50 and mac ≤ 0.02; = 1/13.3: mac ≥ 0.90 and carry ≤ 0.02; = 1/70: carry ≤ 0.02 (mac and neither are expected) | the verdict separates a carry from the Mac's ratio |
| B_PLANT_L | true A_6 / A_5 = 0.62 and 1: the true H rejected ≤ 0.12, the other H rejected ≥ 0.30 | P_L's rule; its power at n = 24 is stated |
| B_PLANT_H | split-half Mann-Whitney (ln ε_Y and \|g\|, smaller p ≥ 1e-3): homogeneous ensembles pass ≥ 0.99; the second half from another BLAS (ε_Y × 0.075, g × 0.02) is flagged ≥ 0.95 | B_HOMOG's power |
| B_PLANT_T | 24 copies of this process's sidecar pass the tag check | B_TAG's pass |

Power, from the planted case (design-stage run, in `taylor_drift_output.txt`): at true R = 1 the verdict is carry in 66 %, undecided in 33 % and neither in 1 % (it never says mac); at 1/13.3 it says mac in 100 %; at 1/70 it says mac in 65 % and neither in 35 %, never carry.
For P_L at n = 24 the wrong hypothesis is rejected in 42 % and the true one in 4 – 5 %, so the data decide in about two of five ensembles; if they do not, that is the result (the data do not decide), not a miss to be repaired.

**Pass rules on the realizations (each can fail; `blas-check` exits non-zero when any control or check fails).**

| name | rule | miss |
|---|---|---|
| B_PRIOR | the basis of the predictions recomputed from #686's raw within its bar: median ε_Y 7.55e-15, A_eff 1.57e-10, the Mac's ε_Y 5.7e-16 and g 6.07e-12 (1 %), their ratio 0.075 (3 %), SD of ln ε_Y 0.89 and 0.54 (5 %), smallest sines (0.1 %) | the predictions rest on other numbers |
| B_COMPLETE | each of the six ensembles has e = 0 … 23, 24 pairwise different D | an ensemble is short or repeats a draw |
| B_IDD | \|D\| = product of the three sines on every realization (bar 1e-6, #271's) | |
| B_CRATE | the crate's D (`d` of the cplanes file) equal to 1e-20 relative across all folders of an l, and the cplanes files byte-identical across the dh170 folders of an l; every record's `crate_D` equals its folder's | two ensembles do not have one reference |
| B_TAG | as above, per ensemble | an ensemble mixes BLAS, kernels or machines, or is not on the kernel it is tagged with |
| B_HOMOG | split-half Mann-Whitney p ≥ 1e-3 per ensemble (e < 12 against the rest) | the first and the second half differ |
| B_REPRO | as under "Reuse first" | |
| B_PIN | as above | |
| `floor-check`, C_STORED and STORED | once, on #271's raw ensembles (`I271-negative-mass-sprite2/jsonl`), with `--raw` holding `I187-mac`, `I114-win`, `I196-mac`: STORED passes iff #114's stored gap of every cell with a stored value, (5, 6000) and (6, 12000), `base`, `phi` and `tol`, is within 3 std of the mean of the ensemble (z); C_STORED (planted, the existing control) passes | a stored value outside 3 std is reported with its z; no bar changes |

A control that fires on real data stops the work until the cause is known; no threshold is changed after data. B_PLANT_* and B_PRIOR are run now, before the first realization of record, on #686's sprite1 ensemble.
The stored-#114 run is the first one with `I187-mac` and `I114-win` present (#686's review ran without them); it reads #271's ensembles and does not depend on the new ones.

**Mutations, each run once with its effect computed first (`--mutate=NAME`; each must fail the checks named).**

| mutation | what it breaks | effect computed first | must fail |
|---|---|---|---|
| `mix_blas` | mixes realizations of two BLAS in one ensemble: the second half of the 24 gets ε_Y × 0.075, g × 0.02 and Accelerate's sidecar (the Mac's ratios) | on sprite1's (5, 1000, base) 24: A_eff 1.57e-10 → 3.3e-11 (−79 %); split-half Mann-Whitney p ≈ 1e-4 on ln ε_Y and 4e-5 on \|g\| (bar 1e-3); BLAS, kernel, CPU and machine differ in the ensemble | B_HOMOG, B_TAG, B_PLANT_H, B_PLANT_T |
| `kernel_swap` | wants the other kernel than the one in use | a Haswell process wanted as Nehalem (and the reverse) | B_PIN, B_TAG, B_PLANT_T |
| `ratio_inv` | reads R as 1 / R | the planted R = 1 stays carry (R = 1 is its own inverse); 1/13.3 reads 13.3 and 1/70 reads 70, in neither window | B_PLANT_R |
| `l_swap` | reads A_5 / A_6 for A_6 / A_5 | true 0.62 reads 1.61, 0.95 away in ln against 2 s of about 0.4, so the true H(0.62) is rejected in most ensembles (the bar allows 12 %); true 1 is unchanged | B_PLANT_L |
| `boot8` | bootstraps the first 8 of the 24 | the bootstrap SD of ln A grows (n = 8 instead of 24), so more verdicts are undecided and P_L's power falls | B_PLANT_EQ (draws differ), B_PLANT_R, B_PLANT_L; B_PLANT_A was meant to fail and did not at its first bar (D1) |
| `prior_l6` | reads the basis from the (6, 1000) ensemble in place of (5, 1000) | median ε_Y 1.17e-14 against 7.55e-15 (+55 %), the Mac ratio 0.048 | B_PRIOR |
| `drop_real` | drops one realization from each ensemble | 23 realizations, not 24 | B_COMPLETE |
| `idd_drop` | drops the sine of each record's product | \|D\| vs product off by order 1 | B_IDD |
| `repro_e1` | compares e = 0 here with sprite1's e = 1 | the draws differ (different chunk grid) | B_REPRO |
| `crate_l` | compares the l = 5 crate D with the l = 6 one | the crate's D differs by 43 % (1.93e-10 against 2.76e-10) | B_CRATE |

`mix_blas` and `kernel_swap` are applied in memory (a planted Accelerate sidecar and scale, a wanted kernel) because no second BLAS exists on this machine; B_PIN's `kernel_swap` runs on the real fresh processes' sidecars.
`repro_e1` and `crate_l` need this issue's folders and are run with the realizations of record.

**Cost and limits.** At most 4 processes, one thread each, `nice -n 10`, started with `systemd-run --user` so they outlive the shell; this machine is shared with other sessions (load average about 7 before the first run), so the walls are not a measurement.
Estimated 35 – 60 s per realization (35 s on sprite1 at four processes), 97 realizations (96 plus the reproduction) and two `floor-cplanes` of about 40 s: 20 – 30 min. A job not finished in 1500 s is recorded as stopped and is not a realization. Stop at 2 h of work.
Nothing stops a process because of its memory use. The Mac's 48 realizations at about 20 s each and two processes take about 8 – 10 min of wall.

**Amendments.**
**D1 (written before any realization; the design-stage run of `boot8`).** I had computed that `boot8` multiplies the bootstrap SD by √3 and takes B_PLANT_A's coverage to 0.9995, above its upper bar of 0.99. The run gave 0.983 (A_eff) and 0.985 at 70 A, 0.988 for the rms gap, below 0.99: B_PLANT_A did not fire (B_PLANT_EQ, B_PLANT_R and B_PLANT_L did). The bootstrap SD of the median does not scale as √(n) at n = 8.
The upper bar was moved from 0.99 to 0.97 before any realization of this issue; the unmutated coverage is 0.908 – 0.936 (bar 0.85 – 0.97) and `boot8` is now flagged. The first run's output is not kept; the second is in `taylor_drift_output.txt`. No other bar changed.
**D2 (written after the real ensembles were read).** One `INFO` line was added to `blas-check` (commit 743489c7): where #686's one Mac realization sits among the
24 Accelerate ones. It carries no bar and does not count toward the exit code. No rule, bar or window changed.

### Results of #720

**Status.** numerical evidence. Raw: negative-mass-raw `I720-dh170` and `I720-mac` at 1c4d4a407 (the Mac's folder was committed at 4d1618d96).
Output: `taylor_drift_output.txt`, section "#720: the floor A per BLAS (realizations of record)". Code: branch `wip/i720-floor-blas`, the realizations
at 4545d8ea, the `blas-check` and `floor-check` runs at 743489c7. Graph: raw `I720-dh170/floor_blas_A.svg`, from `scripts/graph_floor_blas.py`.
From `phase2/nonradial`, with `RAW` the raw root:

    python taylor_drift.py blas-check --raw=$RAW --dir=$RAW/I720-dh170 --mac=$RAW/I720-mac --pin
    python taylor_drift.py floor-check --dir=$RAW/I271-negative-mass-sprite2/jsonl --raw=$RAW --only=C_STORED,STORED

**Answer.** The prediction R = 0.075 is not held: the Accelerate-to-OpenBLAS ratio of A is 0.76 to 1.57 in the four (l, kernel) cases, inside the carry window
in all four and outside the Mac window in all four. #686's factor of 70 was one draw: its ε_Y is the second smallest of the 24 Accelerate realizations
(z = −2.02 in ln ε_Y) and its |g| is the smallest of the 24. The written rule gives carry on Haswell at both l and undecided on Nehalem at both l, so it makes no
combined statement; A_6 / A_5 is undecided at every group.

**Reuse first.** (5, 1000, base, e = 0) on this machine's default kernel (Haswell, i7-7700) is bit-identical to #686's stored sprite1 record in D, ε_Y and the three
sines (`B_REPRO`, whose last clause compares it with the Haswell-pinned e = 0). All 24 Haswell-pinned realizations have D bit-identical to sprite1's (P_BIT held).
The Mac's e = 0 here is bit-identical to #686's Mac review record (D, ε_Y, sines).

**Planted case** (`B_PLANT_*`, unchanged from the design stage, run again on the real folders): coverage of |ln Â − ln A| ≤ 2 s is 0.936 and 0.933 for A_eff at A
and 70 A (bar 0.85 – 0.97); the R verdicts and the P_L rejection rates are as written in the design, and the 24 real ensembles pass `B_HOMOG` (smallest p 0.089, bar 1e-3).

**A per BLAS and kernel** (γ = 1000, `base`, n = 24 each; s the bootstrap SD of ln A_eff, a spread over chunk grids, not a bound):

| l | BLAS, kernel | median ε_Y | SD ln ε_Y | A_eff | s | 16 – 84 % of the bootstrap | rms gap |
|---|---|---|---|---|---|---|---|
| 5 | Accelerate | 1.18e-14 | 1.30 | 2.461e-10 | 0.286 | 2.140e-10 .. 3.295e-10 | 3.40e-10 |
| 5 | OpenBLAS Haswell | 7.55e-15 | 0.89 | 1.568e-10 | 0.162 | 1.466e-10 .. 1.896e-10 | 2.98e-10 |
| 5 | OpenBLAS Nehalem | 1.36e-14 | 0.70 | 2.819e-10 | 0.235 | 2.321e-10 .. 3.474e-10 | 4.44e-10 |
| 6 | Accelerate | 1.01e-14 | 1.07 | 1.467e-10 | 0.184 | 1.331e-10 .. 1.708e-10 | 2.45e-10 |
| 6 | OpenBLAS Haswell | 9.73e-15 | 0.53 | 1.415e-10 | 0.179 | 1.306e-10 .. 1.949e-10 | 2.01e-10 |
| 6 | OpenBLAS Nehalem | 1.32e-14 | 1.10 | 1.924e-10 | 0.287 | 1.601e-10 .. 2.917e-10 | 2.93e-10 |

The six A_eff lie between 1.415e-10 and 2.819e-10, a ratio of 1.99.

**P_RATIO, R = A_Accelerate / A_OpenBLAS** (predicted 0.075; Mac window 0.0125 – 0.45, carry window 0.5 – 2):

| l | kernel | R | s of ln R | 2 s interval | verdict |
|---|---|---|---|---|---|
| 5 | Haswell | 1.569 | 0.326 | 0.817 .. 3.014 | carry |
| 5 | Nehalem | 0.873 | 0.372 | 0.415 .. 1.837 | undecided (the interval reaches 0.45) |
| 6 | Haswell | 1.036 | 0.259 | 0.618 .. 1.738 | carry |
| 6 | Nehalem | 0.763 | 0.341 | 0.385 .. 1.509 | undecided (the interval reaches 0.45) |

"A carries between BLAS" needs carry at all four and is not met; "A does not carry" needs mac at all four and is not met by any. The 2 s interval of every R excludes 0.075.

**P_KERNEL** (A_Nehalem / A_Haswell, window 0.5 – 2): held at both l, 1.798 (s of ln 0.282) at l = 5 and 1.359 (0.338) at l = 6; Mann–Whitney p of ε_Y 0.012 and 0.197.
Nehalem's median ε_Y is above Haswell's at both l. No D is the same under the two kernels (0 of 24 at both l).

**P_L, A_6 / A_5** (H(0.62) and H(1) each rejected iff |ln r − ln h| > 2 s; the kernels pooled, since P_KERNEL held at both l and p ≥ 0.01 at both):

| group | A_6 / A_5 | s of ln r | 2 s interval | H(0.62) | H(1) | verdict |
|---|---|---|---|---|---|---|
| Haswell | 0.903 | 0.241 | 0.557 .. 1.463 | not rejected | not rejected | undecided |
| Nehalem | 0.682 | 0.371 | 0.325 .. 1.434 | not rejected | not rejected | undecided |
| Accelerate | 0.596 | 0.337 | 0.304 .. 1.170 | not rejected | not rejected | undecided |
| OpenBLAS pooled (n = 48 per l) | 0.927 | 0.215 | 0.604 .. 1.425 | not rejected | not rejected | undecided |

The data do not decide between 0.62 and 1. The planted pairs said how often they would: with n = 24 the wrong H is rejected in 0.42 of ensembles and the true one in 0.04 – 0.05.
The two hypotheses are 0.48 apart in ln. Haswell's s of 0.241 falls as 1/√n, so 96 realizations per l give about 0.12 (an extrapolation, not a measurement).

**Mutations on the folders of record** (each once; exit lines in the output file):

| mutation | checks that fired | exit |
|---|---|---|
| (none) | none, 14 of 14 pass | 0 |
| `boot8` | B_PLANT_EQ, B_PLANT_A, B_PLANT_R, B_PLANT_L | 1 |
| `ratio_inv` | B_PLANT_R | 1 |
| `l_swap` | B_PLANT_L | 1 |
| `mix_blas` | B_PLANT_H, B_PLANT_T, B_HOMOG, B_TAG, and B_PIN, B_REPRO | 1 |
| `kernel_swap` | B_PLANT_T, B_PIN, B_TAG, and B_REPRO | 1 |
| `prior_l6` | B_PRIOR | 1 |
| `drop_real` | B_COMPLETE | 1 |
| `idd_drop` | B_IDD | 1 |
| `repro_e1` | B_REPRO | 1 |
| `crate_l` | B_CRATE | 1 |

The effect computed first for `mix_blas` is the one measured: Haswell l = 5 goes from A_eff 1.568e-10 to 3.28e-11 (−79 %), split-half Mann–Whitney p 3.7e-5 against the bar 1e-3.
Beyond the design's lists, `B_PIN` and `B_REPRO` fire under `mix_blas` and `B_REPRO` under `kernel_swap`. They read the sidecars the mutation plants: `B_PIN`'s kernel and BLAS check
and `B_REPRO`'s tags clause fail, while its D, ε_Y and sines clauses still hold. That is a consequence of planting the tags in memory, not a miss.

**Stored #114** (`floor-check --only=C_STORED,STORED` on #271's ensembles; it reads #114's values from `I114-win` and the anchor from `I196-mac` under `--raw`): `STORED` passes at the four cells with
at least 4 realizations, z = +0.43 (5, 6000, base), +1.09 (5, 6000, phi), −0.47 (6, 12000, base) and −0.88 (6, 12000, phi); `C_STORED` passes. With `--mutate=nstd10` `C_STORED` fails (exit 1).
Not tested: (5, 6000, tol) has one realization in #271 (its stored gap is +3.114e-09, 0.58 of the prediction) and (6, 12000, tol) has none, so the design's "base, phi and tol" is met for base and phi only.

**Discrepancies and limits.**
- The prediction P_RATIO is a miss at all four cases. The basis, #686's one Mac draw, was the second lowest of 24 in ε_Y and the lowest in |g|; no window changed.
- `INFO` line added after the real data (D2).
- `blas-check --only=B_REPRO` printed FAIL before the Haswell-pinned folder existed (its last clause needs it); with the six ensembles it passes.
- The per-job exit codes of the 96 `floor-run` jobs are not recorded (`xargs`); every record has status `done`, every sidecar is present, and no log holds a traceback.
- 48 of the 96 dh170 logs and 24 of the Mac's 48 carry a RuntimeWarning: an overflow at `taylor_drift.py:179`, and on dh170 also invalid values in scipy's `rk.py` (lines 684 and 685). Every such record is `done`; I did not look into the cause and did not compare with sprite1's logs.
- The recorded load: 2.8 to 9.7 on dh170 (8 threads, shared with other jobs), 47 to 427 on the Mac (the coordinator's reviews ran there too). The results do not depend on timing, and no job came near the 1500 s limit.
- The Mac ran Python 3.14.7, dh170 3.14.10; numpy 2.5.4 and scipy 1.18.1 on both.
- A is measured for `base` only. The rtol 1e-12 variant (`tol`) is not measured here.

**Cost.** dh170: `floor-cplanes` 45 s per l (two at once), the reproduction 38 s, the 96 realizations 30 min 41 s at four processes (16:58:56 to 17:29:37 UTC),
`blas-check` about 30 s per run, the 11 runs about 5.5 min. The Mac (the coordinator): 48 realizations, 16:59:06 to 17:24:53 UTC, two processes.

**For #198's bar (proposal; the coordinator decides).** Carry one A across BLAS with a factor 2 either way, from the six cells' range 1.4e-10 – 2.8e-10 at γ = 1000, and drop the Mac-specific factor 0.075.
#198's bar, |D_crate/D_scipy − 1| ≤ 1e-8 at (6, 12000), is below the `base` floor measured there (rms 2.62e-8 on #271's eight, `floor-check`), and #114's stored `base` gap there, −1.916e-08, is at z = −0.47 of that ensemble.
So a `base` gap above 1e-8 at that cell is within the floor on this evidence, and the bar cannot separate a crate error from the floor for `base`.
The `tol` (rtol 1e-12) floor, which is the variant the bar is for, is not measured on any BLAS: #271 has one realization at (5, 6000, tol), rms 1.54e-09, 0.29 of the `base` prediction. One draw is not a basis, and no statement about the bar for that variant rests on this issue.

### Coordinator's review (#720)

Read: the design (commit 4545d8ea and issue comment 8071647206, before any realization of record), D1 and D2, the results
and the diff. The files are those the task names: `taylor_drift.py` gains `blas-info`, `blas-check` and `floor-run
--record-blas`, no existing mode's output changes, and `taylor_drift_i720_mac.sh` is new. The Mac's 48 realizations were run
by the coordinator with that script, unchanged (raw `I720-mac`).

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, `nice -n 10`), into raw `I720-dh170/mac_review` (`run_review.sh`
there), on the committed folders:
- `blas-check ... --pin` as quoted above: every RESULT and PRED line equals the record's, and 13 of 14 checks pass. B_PIN
  fails, because it asks a fresh process on the machine it runs on which OpenBLAS kernel loads, and the Mac has Accelerate.
  The quoted command therefore exits 0 only on an OpenBLAS machine. Without `--pin`, 13 of 13 pass (with
  `VECLIB_MAXIMUM_THREADS=1`; without it B_PLANT_T fires, as it should).
- `blas-check --pin --mutate=mix_blas`: exit 1, with the record's fired set (B_PLANT_H, B_PLANT_T, B_HOMOG, B_TAG, B_PIN,
  B_REPRO).
No realization was rerun.

Ruling on #198. The BLAS no longer blocks it: A carries between Accelerate and two OpenBLAS kernels within a factor 2 at
γ = 1000, so no Mac-specific factor applies. What still blocks it is the `tol` (rtol 1e-12) floor, the variant #198's bar is
for, which is not measured on any BLAS. #198 waits on #685, which measures it.

Remarks.
- The prediction R = 0.075, built on #686's one Mac realization, is falsified at all four (l, kernel) cases. The written rule
  gives carry on Haswell and undecided on Nehalem, so it makes no combined statement, and none is made here.
- A_6 / A_5 is undecided in every group; the planted pairs said n = 24 would be weak.
- B_PIN and B_REPRO under `mix_blas`, and B_REPRO under `kernel_swap`, fire beyond the design's lists, on the planted tags.

Status: *numerical evidence*. The error bars are bootstrap spreads over chunk grids, not bounds.
