# ksheet567: c03 through the branch point s = i (1 - omega) on the k sheet

The record of the run is `negative-mass-raw/I567-rpi5/` (README = declared checks and amendments 1-5, REPORT.md = results, REPORT_tables.md = the generated tables, ksheet567.svg = the graph).
This file is the code map and the proposed text. Nothing here is applied to another note.

| file | role |
|---|---|
| `ksheet567.py` | the tracker in the k plane (k = sqrt(1 + (s + i omega)^2) = a + i b): cone stage, second cone probe (Amendment 4), sign bracket, secant, predictor, class, bisection of a class change; `selftest` (planted cases A-G, T1-T8), `ctrl`, `keys`, `starcheck` |
| `ksheet567_box.py` | argument-principle count of D in a square of the k plane about a root, by #565's `box_winding` (Amendment 5); `selftest` (N1a-c, N2, N0, NP) |
| `ksheet567_report.py` | writes `REPORT_tables.md` from the stored runs: control, planted checks, track, bracket, boxes, T/C/E per key, E reach |
| `ksheet567_graph.py` | the graph (`data_graphs`, the skill's vendored copy): Re s and Im s / (1 - omega) of c03 against alpha_0, the s1 control |

All other modules are imported unchanged: #6's `compact_polar` through `compact_polar_cross527`, #520's ray (`RayProblem2`), #554's `chain559_real.py run554` (T), #556's `cand` (C), #568's
`mut568_energy.py` (E), #565's `box_winding`.

## Why the k plane

D of #520's ray is analytic in k, not in s. s(k) = -i omega + i sqrt(1 - k^2) is even in k, so the s plane folds the sheets together at k = 0 (s = i (1 - omega)) and every root path is
sqrt-singular there. With k^2 = x + i eta, x = a^2 - b^2, eta = 2 a b = 2 Re s (1 + O(k^2)): Im s - (1 - omega) = -x/2 + O(k^4). A change of the sign of eta at x < 0 is a change of the sign of a at
b > 0 (above 1 - omega); at x > 0 it is a change of the sign of b at a > 0 (below 1 - omega).

## Result

See `negative-mass-raw/I567-rpi5/REPORT.md`. The numbers below are filled from it when the run ends.

## Proposed text for `mechanism553.md` (not applied)

(written with the final numbers)

## Not met, from the run

(written with the final numbers)
