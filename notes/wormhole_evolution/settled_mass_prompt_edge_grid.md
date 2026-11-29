# Where G's ET edge leaves p*ₕ, on #286's 0.001 grid of B (#410)

Script `settled_mass_prompt_edge_grid.py` (coordinator), output of record `settled_mass_prompt_edge_grid_output.txt`. Runs on
surface-laptop-4, raw `I410-win` (5ead4d0e; A1 after attempt 1), with #395's cells (`I395-mac`). Criteria declared in `I410-win`'s
README before the runs; `settled_mass_prompt_edge.py` (#395) unchanged except the Windows `resource` stub (68a321d).

**At each h the ET edge leaves p*ₕ in exactly the B interval where #286's stall ends: between B = 0.156 and 0.157 at h = 0.005, and
between 0.160 and 0.161 at h = 0.01. In every cell the lifetime gains at p*ₕ read "stall" where the edge sits at p*ₕ and "prompt"
where it has left (numerical evidence on x± ≤ 30, two h).**

| h | B | e = edge/p*ₕ − 1 | gains at p*ₕ (−, +) | class |
|---|---|---|---|---|
| 0.005 | 0.155 (#395) | −1.0e-9 | 4.48, 5.62 | stall |
| 0.005 | 0.156 | −1.0e-9 | 4.49, 5.65 | stall |
| 0.005 | 0.157 | −1.34e-4 | 0.00, 0.21 | prompt |
| 0.005 | 0.158 | −5.69e-4 | 0.00, 0.06 | prompt |
| 0.005 | 0.159 | −6.37e-4 | 0.00, 0.05 | prompt |
| 0.005 | 0.160 (#395) | −7.57e-4 | 0.00, 0.04 | prompt |
| 0.01 | 0.160 (#395) | −9.5e-10 | 4.54, 5.76 | stall |
| 0.01 | 0.161 | −1.64e-3 | 0.00, 0.01 | prompt |
| 0.01 | 0.162 | −9.75e-4 | 0.00, 0.03 | prompt |
| 0.01 | 0.1625 (#395) | −1.86e-3 | 0.00, 0.01 | prompt |

- DET passes at both h; CLS passes in every cell (no cell where the gain class and the edge disagree). An e of −1e-9 is half the
  bracket width: the edge's ET end is p*ₕ itself.
- **RUNS fails at one cell, as declared:** B = 0.156, h = 0.005 has a bracket width of 2.013e-9 against the 2e-9 bar (7.81e-11 in A
  against 7.76e-11), flagged by the runner. The cell's e (1.0e-9) and its detached neighbours (1.3e-4 and more) differ by five
  orders, so the verdict does not depend on it.
- At h = 0.01 the detached e is not monotone in B (−1.64e-3 at 0.161, −0.98e-3 at 0.162, −1.86e-3 at 0.1625). At h = 0.005 it is
  monotone. Not examined.
- PL (a planted table with a known detachment) passes; the mutation `shift_e` (the first detached cell's e set to 0) moves DET at
  both h.

## What it changes

#395 bracketed the detachment on a 0.0025 to 0.005 grid. On #286's own 0.001 grid it coincides with the stall's end at each h. So the
prompt-branch edge and the end of the stall are one transition of family G at this resolution. That is a coincidence of brackets on
one grid, not a mechanism. The bisected p*ₕ is the flip of the trapped-cell test on both sides of it.

## Recommended task

- The h dependence of the transition: #411 (h = 0.0025 between B = 0.155 and 0.16), now sharper. On #286's finest h the stall ends
  at 0.156 to 0.157, as at h = 0.005.
