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

c03 is followed from alpha_0 = 1.1281 to 1.1150 in the k plane, 38 stars, every one by the root rule R1-R4 (max abs(D) 2.6e-10, max variant spread 4.6e-14).
The branch point (x = a^2 - b^2 = 0) is passed at alpha_0 = 1.124788 with Re s = +4.60e-8 on both sides: no sign change there.
Re s peaks at +6.93e-8 near 1.1173, then falls and changes sign by a flip of a = Re k at b > 0 between 1.11556 (Re s -2.3e-10) and 1.11557 (Re s +1.2e-9), at
Im s / (1 - omega) = 1.0431. The winding number of D on a square of half-width 5e-4 about the root is +1.000000 at both ends (61 and 62 nodes, largest step 1.05 <= pi/3).
P4 is supported (11 of 11 determinate stars below 1 - omega growing; T agrees at the 5 stars where it runs); P2 is consistent (the one bracket is above 1 - omega).
The control, s1's crossing, is reproduced by the same tracker (C1 to 1.6e-15, bracket [1.01253, 1.01254], ratios 1.0342 / 1.0352).
Numerical evidence, one determinant D; the error bar on s is a spread over numerical choices of the ray, not an enclosure.

## Proposed text for `mechanism553.md` (not applied)

Replace the end of the Tests paragraph, "and #565 (c03 grows up to 0.986 (1 - omega) at alpha_0 = 1.1281; the s-plane chain cannot cross the branch point, so P4 above 0.986 is untested)", by

> and #565 (c03 grows up to 0.986 (1 - omega) at alpha_0 = 1.1281) and #567 (a k-plane chain carries c03 through the branch point at alpha_0 = 1.124788 with Re s > 0 on both sides, so P4 holds; Re s then changes sign by a flip of Re k at Im s = 1.043 (1 - omega), between alpha_0 = 1.11556 and 1.11557, above 1 - omega as P2 asks; numerical evidence for one zero of one determinant, the delay sign cannot be evaluated above 1 - omega, and the energy balance holds at one star only)

and in the P4 and P2 items add "tested for c03 in #567".

## Not met, from the run

- E (#557's balance) passes at 1.1281 only; at 1.12640, 1.12558, 1.12518 it fails or is *E unsettled* and at 1.12498 it crashes (registered R_E beyond rfar); 6 stars are blocked by C. A radius rule from the plateau is a recommended task.
- C (#556's record) fails at the 6 stars within 2.3e-4 of 1 - omega (exit 1).
- T (#554) cannot run within 3e-4 of 1 - omega or above it: it exits 2 at all 24 stars tried there.
- The star 1.11581, which stopped the earlier run, was not re-solved (the extension's step schedule did not land on it).
- The crossing location carries the unmeasured error of one star per label; a second background solve was not run.
- The `box_coarse` mutation was redefined once (2 nodes per side did not fire) before any run of record.
- The box count is one whole square, not #565's R and L halves.
