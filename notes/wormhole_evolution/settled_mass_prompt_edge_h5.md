# G's ET edge offset at five h, B = 0.175 and 0.2 (#498)

Script `settled_mass_prompt_edge_h5.py` (coordinator; written and its planted check run before the new edges existed), output of record
`settled_mass_prompt_edge_h5_output.txt`. Runs: surface-laptop-4, raw `I498-win` (55cdb146): stall scans and `edge --tol=5e-11` at h = 0.02
and 0.0125 (#411's driver, unchanged after bb90649's portable memory guard). e(0.01), e(0.005) are #382's bisections, e(0.0025) is #397's.
Criteria declared in `I498-win/README.md` before the runs.

**As declared, e(h) = edge/p*ₕ − 1 is not one power law over the five h: FIT fails at both B (rms 1.4e-4 and 3.2e-4 against 1e-6),
and at B = 0.2 e is not monotone in h (MONO fails: h = 0.0125 lies above both neighbours). The three finest h converge monotonically
at both B, with shrinking differences, so the coarse two are outside the asymptotic range. No order or limit h → 0 is quoted.**

| h | e, B = 0.175 | e, B = 0.2 | source |
|---|---|---|---|
| 0.02 | −3.6201e-3 | −9.0942e-3 | #498 |
| 0.0125 | −4.3842e-3 | −8.4436e-3 | #498 |
| 0.01 | −5.1000e-3 | −9.4173e-3 | #382 |
| 0.005 | −5.3597e-3 | −9.5314e-3 | #382 |
| 0.0025 | −5.5100e-3 | −9.5720e-3 | #397 |

- Every edge is the same transition (label ET to RC, monotone ladder, the same rungs at each B: lad_0.003 | lad_0.005 at B = 0.175 for
  h = 0.02, 0.0125, lad_0.007 | lad_0.01 at B = 0.2 at every h), with w ≤ 1.2e-9. The non-monotone value at B = 0.2 is not a ladder artifact.
- At B = 0.175 the change per unit h is 0.10 (0.02 to 0.0125), 0.29 (0.0125 to 0.01), 0.052 and 0.060: not smooth across h = 0.01.
- PL (planted power laws with 1e-8 noise) recovers p to 2e-4 and 1.2e-3. `--mutate=drop_h` changes p (1.44 to 4.0 at B = 0.175).
- The records' `ps_src` reads `I397-dh610/...` for this folder's scans; that is the driver's label for its own `--raw` folder (line 54), and
  the values are this folder's.

What it changes: `settled_mass_prompt_edge0025.md`'s E3 reading stands for the finest three h only, and an order of convergence of the edge
needs h below 0.0025 (dh610-sized, as #499).
