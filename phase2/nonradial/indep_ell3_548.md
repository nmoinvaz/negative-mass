# #548: #547's two l = 3 candidates c03 and c04 at alpha_0 = 1.30, and the rest of its grid

Status word throughout: *numerical evidence*. Nothing here is proved or certified. Every number below is in
`indep_ell3_548_output.txt`, made by `indep_ell3_548_record.sh` from the logs of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I547-rpi5/` (read only) and `I548-rpi5/`
(pre-registration in its README, written before any run of record; route B was declared after route A's result and before its
first run, and says so). Run from `phase2/nonradial`, it needs `~/Source/negative-mass-raw` beside the checkout:

```
./indep_ell3_548_record.sh > indep_ell3_548_output.txt
```

It exits 1 on the real data because Z, SIGN (c04), X and XB (c04) fail (below); the failed checks are results, not script
errors. Code: `indep_ell3_548_{jobs,record,record_planted,graph,ref6,needle}.py`, with #547's `indep_ell3_547_{grid,record}.py`,
#544's `indep_ell3_544.py` and `indep_polar501.py` unchanged. Steps 1 and 2 import none of `polar_solver.py`,
`compact_polar*.py`, `winding2*.py` or the #366 to #520 scripts (`indep_ell3_544_imports.py`, check I). Step 3 imports #6's
solver on purpose (`ref6` and `needle`); it is not independent of #6.

## Result

All 264 declared starts are logged. The 58 added starts (Im s 0.78625 to 0.99625) end at 3 converged points, all already in
#547's list (c05 twice, c07 once), so the grid adds no zero. c03 (Re s +3.0539e-08, Im s 0.3877696) keeps its place and sign
over L = 50 to 60 (2.0e-13), has Re s above 10 S(60), and #6's own needle polish converges to it, 5.6e-10 from #501's value,
with a growing verdict; Z as the issue states it fails at L = 40, as it does for the two known zeros. c04 (Re s +2.4e-09,
Im s 0.5126371) is not settled: its sign is not resolved, and #6's solver finds no root at it on either route.

## Acceptance

| id | step | claim | bar | result |
|---|---|---|---|---|
| GRID | 1 | every declared start has one line | 0 missing, 0 undeclared | PASS: 264 of 264 (206 from #547, 58 here) |
| K, SZ | 1 | each known zero found from a start > 1e-3 away, >= 2 starts | #547's | PASS: lower 14 hits (nearest 0.0042), upper 11 (0.0036) |
| NK | 1 | the N rule counts both known zeros | stable and moving | PASS |
| N | 1 | each new distinct end point has its two confirmation runs | 0 missing | PASS: 0 new end points, 0 runs needed |
| Z c03 | 2 | max(\|s40 - s50\|, \|s60 - s50\|) | 9.768e-09 | **FAIL**: 3.72e-07 (L = 40) |
| Z c04 | 2 | the same | 9.768e-09 | **FAIL**: 3.46e-06 (L = 40) |
| Z60 c03, c04 | 2 | \|s60 - s50\| (the N rule's comparison) | 9.768e-09 | PASS: 2.01e-13, 1.43e-10 |
| SIGN c03 | 2 | Re s > 10 S(60), Re s > 0 in the four cells | 6.11e-09 | PASS: Re s +3.054e-08, resolved growing |
| SIGN c04 | 2 | the same | 7.69e-09 | **FAIL**: Re s +2.424e-09, not resolved |
| XK | 3 | #6's secant from #544's (60, 541) cell of each known zero ends at #6's value | 1e-8 | PASS: 5.1e-14 (lower), 1.8e-12 (upper) |
| X c03 | 3 | #6's secant (ladder, 6 cells) converges within 1e-8 of s(60, 631) | 1e-8 | **FAIL**: 0 of 6 cells converge, ends 8.8e-05 away |
| X c04 | 3 | the same | 1e-8 | **FAIL**: 0 of 6 cells converge, ends 1.0e-04 away |
| XP | 3 | planted zero, growing, damped, not resolved | 1e-10 | PASS: 0 away, 0 away, 7.7e-26 away |
| XBK | 3B | #6's needle polish from #544's (60, 541) upper cell ends at #6's value | 1e-8 | PASS: 1.7e-12 |
| XBP | 3B | planted cone at c03 and at c04 recovered | 1e-9 | PASS: 0 and 0 |
| XBW | 3B | the planted cone at c04 with the window at 0.5 ends `window` | status | PASS |
| XB c03 | 3B | the needle ends converged within 1e-8 of s(60, 631) | 1e-8 | PASS: 5.6e-10, \|D\| 8.0e-10, last step 9.9e-15 |
| XB c04 | 3B | the same | 1e-8 | **FAIL**: ends 4.2e-07 away at \|D\| 3.2e-03, not converged |
| XBS | 3B | verdict of 9 values; opposite resolved signs are a disagreement | report | c03 growing (Re s +3.0539e-08, spread 2.2e-14); c04 not read; no disagreement |
| I | 1, 2 | no forbidden #6 script imported | 0 | PASS: 13 local scripts in the closure |

Step 2 cells (L, N, tail), #501's solver, snapshot star; all 12 runs here converge (6 per candidate, plus #547's (60, 541)):

| cand | s(40, 361) | s(50, 451) | s(60, 631) | S(60) | S(60) without own star | Re s over the 7 cells |
|---|---|---|---|---|---|---|
| c03 | +2.939459e-08 + 0.3877699725 i | +3.053873e-08 + 0.3877696003 i | +3.053871e-08 + 0.3877696003 i | 6.11e-10 | 5.35e-13 | +2.939e-08 to +3.054e-08 |
| c04 | +2.997571e-09 + 0.5126405919 i | +2.424469e-09 + 0.5126371315 i | +2.424469e-09 + 0.5126371314 i | 7.69e-10 | 2.69e-13 | +2.424e-09 to +2.998e-09 |

S(60) is the largest complex distance between the four L = 60 cells (N 541 and 631, `true1`, yukawa, own star). The own
star (#533's) sets it, by Im s: the four cells spread by 6.1e-10 and 7.7e-10 in Im s and by 4.4e-13 and 2.5e-13 in Re s.
Without the own star S(60) is 5e-13 and 3e-13. The bar is the declared one, on the complex distance, and was not changed.

Mutations (`./indep_ell3_548_record.sh` runs each on the real logs; each fails the check named): `grid_drop` (GRID), `k_shift`
(K, SZ), `n_L40` and `n_noell` (NK), `z_shift` (Z60), `sign_neg` (SIGN c03), `x_ell` (XK), `xp_shift` (XP), `xbk_ell` (XBK),
`xbp_shift` (XBP), `xbw_on` (XBW), `xb_ell` (XB c04) and `xb_ell3` (XB c03). The planted-log test
(`indep_ell3_548_record_planted.py`) holds all 16 expectations and all 13 mutations. Check I fails for both planted imports.

Jobs: steps 1 and 2, 41 of 41 exit 0. Step 3, 20 jobs: 11 exit 0, 9 exit 1 (both ladder runs at c03 and c04, the four `ell`
runs, and the needle runs `c04`, `x_ell_c04` and the window-0.5 plant); an exit 1 there is "not converged", a result.
Compute: 17286 s (4.80 h) of the 21600 s cap.

| part | s | note |
|---|---|---|
| step 1, 58 starts | 9959 | mean 172 s, longest 329 s |
| step 2, 12 cells | 387 | longest 53 s |
| step 3 ladder, known zeros, candidates, `ell` | 2612 | |
| step 3 route B, 8 needle runs | 4254 | real star 903 to 1445 s each; planted cones 0 s |
| development | 74 | not counted toward any bar |

## What it shows and does not show

Shows:

* The 58 added starts, at rows where Re s 0.0025 and 0.0075 start Newton, converge at 3 of 58 and add no zero. The grid is
  complete as declared; its coverage is not (below).
* c03 is a growing l = 3 point in two solvers on the same star: #501's (stable to 2e-13 from L = 50 to 60, Re s resolved) and
  #6's needle polish (5.6e-10 from #501's value; the root and its 8 variants agree in Re s to 2.2e-14).
* #6's ladder secant does not find c03 or c04. That is not evidence against them: its first step is 1e-4, a hundred times the
  needle's width (#512), and the same secant from the known zeros' (60, 541) cells converges (XK).

Does not show:

* That c03 is a zero of the star's problem rather than of the snapshot star's discretization: both solvers read the same
  a1.3000 snapshot and share the star, the equation set and `true1`. The own star moves Im s by 6.1e-10 (c03) and 7.7e-10
  (c04) and Re s by less than 5e-13.
* That c04 is or is not a zero. #501's solver has it stable to 1.4e-10 over L = 50 to 60 with Re s 2.4e-09, below the 10 S(60)
  of 7.7e-09, which the own star's shift of Im s sets; over the four L = 60 cells Re s spreads by 2.5e-13, and over the seven
  cells of step 2 it stays between +2.42e-09 and +3.00e-09. That is a reading of #501's side only: #544's cells sit 3.7e-10
  from #6's values at the known zeros (#547), and the offset at c04 is untested. #6's solver finds no root at c04: the ladder
  secant ends 1.0e-04 away, and the needle polish ends 4.2e-07 away at \|D\| 3.2e-03 on the plateau, not converged. In its
  scan (`I548-rpi5/ref6/logs/n/c04.log`) \|D\| at c04's own start is 3.7e-04 (8.8e-05 at c03's), and the linear model's
  residual stays between 0.08 and 0.6 in all five rounds (c03's falls to 2.5e-03 by round 5). The cause is not found.
* A count. Im s above 0.99625 and Re s above 0.0075 were not searched, and 55 of the 58 added starts did not converge.

## Failed or unmet

* Z as the issue states it fails for both candidates, at L = 40 (shift 3.7e-07 and 3.5e-06). #544's L = 40 cells of the known
  zeros move 2.4e-07 and 4.9e-08, so they fail it too; the 3.5e-06 at c04 is 70 times the upper zero's. Z60, the comparison
  of the N rule, passes for both. B_STAB was not changed.
* X fails for both candidates on route A (the ladder). Route B (the needle polish, declared after) passes for c03 and fails for
  c04. Both routes are reported under their own ids.
* SIGN fails for c04 as declared: Re s 2.424e-09 against 10 S(60) = 7.69e-09, where S(60) is the complex distance (set by Im s).
  The Re s-only spread (2.5e-13) is printed as information and is not a registered check; it is not used for a verdict.
* Three of #512's own checks in `cmd_needle`, printed and not part of XB, fail at c03: `NP-fit` (every round's linear model
  nearer than its grid point; it fails for the known upper zero too, whose start is already within a grid step of the root),
  `L3-box` (Im s in (0.005, 0.3); built for the upper zero) and `L3-variants`. In `L3-variants` 4 of the 8 variant roots miss
  the \|D\| 1e-8 bar, at 1.3e-8 to 2.1e-8 (`ref6/logs/n/c03.log`), while all 9 agree in Re s to 2.2e-14. c03's root is not certified by #512's full
  check list.
* `xb_ell` is vacuous on the real data (XB c04 fails without it). `xb_ell3` was added after the route B result; it fires on a
  check that passes. No bar, check text or declared mutation was changed.
* Planted expectation E16 had the real c03 Re s in its text where the planted value belongs; text error, claim unchanged,
  fixed before the run of record.
* The graphs `I548-rpi5/graph/indep_ell3_548_{search,cells}.svg` were not looked at in a renderer (none on rpi5) and not
  opened (rpi5 is not the coordinator's machine). Both parse as XML, with no NaN and no negative sizes.

Predictions in the README against the result:

| quantity | predicted | result |
|---|---|---|
| step 1 compute | 5500 s, longest under 450 s | 9959 s, longest 329 s |
| step 1 converged ends | 20 to 30 of 58 | 3 of 58 |
| step 1 new distinct end points | 1 to 3 | 0 |
| Z | fails at L = 40 | holds: fails at L = 40 |
| Z60 | passes | holds |
| SIGN | c03 resolved, c04 not | holds |
| X c03, X c04 | 60 %, 50 % | both fail |
| XB c03, XB c04 | 40 %, 30 % | passes, fails |

## Proposed text (not applied)

For the update paragraph of Paper II's l = 3 discussion that #547 added:

> *Update from #548 (numerical evidence; `indep_ell3_548.md`):* the remaining 58 starts of the grid (Im s 0.786 to 0.996)
> converge at 3 and add no point. c03 = 3.0539×10⁻⁸ + 0.387770 i is stable to 2×10⁻¹³ from L = 50 to 60 and its Re s is five
> times 10 S(60); #6's own needle polish converges to it 6×10⁻¹⁰ away, with Re s > 0, but 4 of its 8 variant roots miss the
> determinant bar and the stability bar of L = 40 fails (as it does for the known zeros). If c03 holds, Paper II's count of
> growing l = 3 modes at α₀ = 1.30 is three, not two. c04 = 2.4×10⁻⁹ + 0.512637 i remains unresolved in sign (Re s 0.3 times
> 10 S(60)), and #6's solver finds no root at it.

## Recommended tasks

1. c04's D in #6's solver: a profile of \|D\| along Re s and Im s around 0.5126371 on a grid finer than the scan's 4e-07,
   at rtol 1e-12, to separate "no root" from "a needle narrower than the scan" and from noise in \|D\| at that Im s.
2. c03's four variant roots that miss \|D\| 1e-8: the noise floor of \|D\| at Im s 0.3878, and whether tightening the secant's
   tolerance moves them below the bar. This decides whether c03 enters Paper II's count.
3. A second background for both candidates, one that is not the snapshot star and not #533's own star, to test the two
   solvers' shared-star caveat. The own star moves Im s by 6.1e-10 and 7.7e-10.
4. Rows above Im s 0.99625, and Re s above 0.0075, if the count of growing l = 3 modes is to be settled.

Bearing on the named issues: #518 (growing l = 3 modes): c03 as a third candidate after task 2, c04 none until task 1. #506
(l = 2, s₂ near Im 0.215): none. #511 (boxes away from the axis): none.
