# #547: a grid of starts for the alpha_0 = 1.30 star's l = 3 zeros, without #6's values

Status word throughout: *numerical evidence*. Nothing here is proved or certified. Every number below is in
`indep_ell3_547_output.txt`, made by `indep_ell3_547_record.sh` from the logs of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I547-rpi5/` (pre-registration in its README, written
before any run of record). Run from `phase2/nonradial`, it needs `~/Source/negative-mass-raw` beside the checkout:

```
./indep_ell3_547_record.sh > indep_ell3_547_output.txt
```

It exits 1 on the real data because GRID fails (below). Code: `indep_ell3_547_{grid,record,record_planted,dev,graph}.py`
with #544's `indep_ell3_544.py` and `indep_polar501.py` unchanged. None of `polar_solver.py`, `compact_polar*.py`,
`winding2*.py` or the #366 to #520 scripts is imported (`indep_ell3_544_imports.py`, check I).

## Result

A grid of 206 starts (Re s 0.0025 and 0.0075, Im s 0.01375 to 0.77875) with #501's solver at (L, N) = (50, 451) ends at
both of #6's l = 3 zeros, from starts 0.0042 and 0.0036 away, and at 5 further converged points. Two of those, at
Im s = 0.38777 and 0.51264 with Re s = +3.05e-08 and +2.42e-09, are stable from L = 50 to (60, 541) and move under `ell`,
so they count as zeros by the issue's rule. The grid is incomplete: the compute cap stopped it before the 29 rows from
Im s 0.78625 to 0.99625, so GRID fails.

## Acceptance

| id | claim | bar | result |
|---|---|---|---|
| P | the planted l = 2 zero is found by the same code path | >= 2 of 8 planted starts, N rule | PASS: 8 of 8, \|s60 - s\| 1.0e-10 |
| GRID | every declared start has one line | 0 missing | **FAIL**: 58 of 264 missing (rows 103 to 131) |
| K | each known zero found from a start > 1e-3 away | >= 1 hit within 1e-8 of #544's cell value | PASS: lower 14 hits (nearest start 0.0042), upper 11 (0.0036) |
| SZ | sizing: >= 2 hits per known zero | >= 2 | PASS: 14 and 11 |
| NK | the N rule counts both known zeros | both stable and moving | PASS: \|s60 - s\| 6.4e-11 and 5.3e-12 against B_STAB 9.768e-09 |
| N | every other converged zero, with Re s | a report | below: 5 zeros, 2 count |
| I | none of the forbidden scripts is imported | 0 | PASS: 10 local scripts in the closure |

Mutations (`./indep_ell3_547_record.sh` runs each; each fails the check named): `k_shift`, `k_ell`, `k_qsign` fail K and
SZ; `p_shift`, `p_ell` fail P; `n_L40`, `n_noell` fail NK; `grid_drop` fails GRID. The planted-log test of the record
script (`indep_ell3_547_record_planted.py`, six planted zeros) holds all 8 expectations and all 8 mutations. 123 of 123
jobs exit 0. Compute: 25103 s (6.97 h) of the 28800 s cap, of which stage A is 19634 s for 206 starts.

## The other converged zeros

Single linkage of the converged ends, radius 1e-7: 7 distinct points, two of them #6's. B_STAB = 9.768e-09 is ten times
#544's largest S(L = 50, 60). "Moves" is the rule's `ell` clause: the run does not converge or ends more than 1e-4 away.

| id | Re s | Im s | starts | \|s60 - s\| | counts | note |
|---|---|---|---|---|---|---|
| c03 | +3.053873e-08 | 0.387769600 | 23 | 6.6e-13 | yes | in region |
| c04 | +2.424469e-09 | 0.512637132 | 15 | 1.4e-10 | yes | in region |
| c05 | -7.158970e-08 | 0.635817561 | 15 | 1.8e-07 | no | unstable; Re s < 0, out of region |
| c06 | +9.070978e-08 | 0.635817561 | 9 | 1.8e-07 | no | unstable |
| c07 | -2.255948e-08 | 0.715132304 | 4 | (60, 541) run did not converge | no | unstable; Re s < 0, out of region |

* c03 and c04 do not converge under `ell` in 30 steps; c05 to c07 do not either, but end only 8.4e-05, 8.4e-05 and 1.8e-06
  from their start, so for them "moves" rests on non-convergence alone. Only the lower known zero converges elsewhere
  under `ell` (2.3e-02 away).
* c05 and c06 are 1.6e-07 apart at (50, 451). Their (60, 541) runs end 1.1e-10 apart in Re s at Im s 0.6358177, so they are
  probably one zero that scatters at (50, 451). Each is 1.8e-07 from its (50, 451) value, 18 times B_STAB. CLUSTER and
  B_STAB were not changed.
* c04's Re s of 2.4e-09 is 6.5 times the 3.7e-10 offset of #544's cell values from #6 at the known zeros. Its sign is the
  same at (60, 541) (the shift is 1.4e-10). The offset at c04 itself is untested.
* Im s differences: c02 to c03 0.129, c03 to c04 0.125, c04 to c05 0.123, c05 to c07 0.079. No pattern is claimed.
* I found no earlier mention of c03 or c04 in the `.md` files of negative-mass-raw or of `phase2/`. That is a search of
  my notes, not a literature check, and no novelty is claimed.

## What it shows and does not show

Shows: the independent solver reaches both of #6's zeros from starts that are not #6's, at 14 and 11 of the 206 starts, in
agreement with #544's cell values to 1e-8. Two more l = 3 points are stable over L = 50 to 60 and N = 451 to 541, and the
`ell` mutation moves them.

Does not show:

* That c03 and c04 are zeros of the star's problem. Two resolutions and one tail (`true1`) are the whole evidence; #544's
  L = 30 point 3.49e-04 + 0.2767 i moved with L, and two points on the L axis cannot separate a trend from a pair.
* That #6's solver has them. It was not run here, by the independence rule.
* A count: Im s above 0.77875 was not searched, and the zeros of Re s < 0 or Re s > 0.01 are outside the region.
* The basins: 115 of 206 starts did not converge, so a zero can be missed by a start between hits.

## Failed or unmet

* GRID FAIL. The plan predicted about 70 s per start; stage A took 95 s (non-converged starts up to 222 s), so the 6.5 h cap
  ended it after row 102 (Im 0.77875). The 29 rows from Im 0.78625 to 0.99625 (58 starts) were not run. The cap was not
  raised and no row was rerun.
* The graph `I547-rpi5/graph/indep_ell3_547_search.svg` was not looked at in a renderer (none on rpi5) and not opened
  (rpi5 is not the coordinator's machine). It parses as XML with no NaN and no negative sizes.
* The prediction that most other converged ends fail the N rule holds for 3 of 5; the two that pass were not predicted.

## Proposed text (not applied)

> Starting Newton from a grid of 206 points in 0 <= Re s <= 0.01, 0.01 <= Im s <= 0.78 (L = 50, N = 451), the second
> solver converges to both of #6's l = 3 zeros and to five further points. Two of these, s = 3.05e-08 + 0.38777 i and
> 2.42e-09 + 0.51264 i, change by no more than 1.4e-10 from (L, N) = (50, 451) to (60, 541) and do not survive the
> replacement of the equations by those of l + 1; the other three change by 1.8e-07 or do not converge. The region above Im s = 0.78 was not searched.

## Recommended tasks

1. Run the 29 missing rows (Im s 0.78625 to 0.99625, 58 starts, about 1.5 h at 95 s each) from the declared grid, to
   finish GRID without changing it.
2. Put c03 and c04 on a third point of the L axis, (40, 361), and a second tail if one exists, with #544's recipe; two
   starts, minutes of compute. A zero must keep both its stability and its sign of Re s.
3. Run c05 to c07 at (50, 541) and (50, 631) to separate the 1.8e-07 shift from a resolution effect.
4. Run `polar_solver.py` (the code #6 used) from starts at c03 and c04. If it finds both, they bear on #518 as two more
   growing l = 3 candidates with Re s of 3e-08 and 2e-09, and #518 would follow them as it follows the upper zero.

Bearing on the named issues: #518, c03 and c04 as above, only after task 4. #506 (l = 2, s₂ near Im 0.215): none; P's l = 2
zero is at Im 0.019. #511 (boxes away from the axis): none.
