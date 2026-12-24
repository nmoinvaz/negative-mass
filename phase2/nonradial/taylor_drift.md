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
