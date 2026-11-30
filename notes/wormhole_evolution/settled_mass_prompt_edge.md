# Where the ET edge of family G leaves p*ₕ, B = 0.155 to 0.175 (#395)

Script: `settled_mass_prompt_edge.py` (imports #382's `settled_mass_prompt_fate.py` and #381's
`settled_mass_prompt_late.py`, read only). Output: `settled_mass_prompt_edge_output.txt`. Raw:
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I395-mac/` (README with the declared checks, bars,
mutations and their effects; edge, gain and point records; logs; `edge_vs_B.svg`). Status word throughout: *numerical
evidence*, family G at D = 4 on the square [0, 30]² (X = 28 for #286's T), h = 0.01 and 0.005, `rcut` = 0.05. Every
number below is in the output file.

**Answer.** The ET edge sits at p*ₕ (within the 1e-10 bracket) at B = 0.155 at both h and at B = 0.16 at h = 0.01, where
the lifetime gains at the edge read #286's stall (4.45 to 5.77). At B = 0.16 (h = 0.005) and from B = 0.1625 up it lies
7.6e-4 to 5.4e-3 below p*ₕ (9.4e-3 and 9.5e-3 at B = 0.2, from #382) and the gains read prompt (0.0000 and 0.0000). By
the declared rule the edge first exceeds its h-difference at B = 0.1625; per h it leaves p*ₕ between B = 0.16 and 0.1625
at h = 0.01 and between 0.155 and 0.16 at h = 0.005.

## Method

p*ₕ is #266's stall-scan value (the flip of dn's trapped test, #381; it is not a fate boundary). The ET edge is the
highest A below p*ₕ + 1e-8 at which #382's label leaves ET going down. A 12-point ladder (p*ₕ ± 1e-8 and A = p*ₕ(1 − d),
d = 1e-6 to 1e-2) brackets it and bisection takes the bracket to ≤ 1e-10 in A; the edge is the bracket's midpoint, e =
edge/p*ₕ − 1, w = bracket width/p*ₕ. B = 0.175 is the control, from #382's p*ₕ, and reproduces #382's bracket midpoint
to 8e-12 (h = 0.01) and 2e-11 (h = 0.005) in A, and its p*ₕ ∓ 1e-8 tables bit for bit (EB2, R1).

- **Detached** at (B, h): |e_h| > D(B) = |e(0.01) − e(0.005)| and |e_h| > 2 w_h. Detached at B if both h are. Declared
  before the records.
- **Refinement** (declared, one level): the flag changed between B = 0.16 and 0.165, so B = 0.1625 was added, with p*ₕ
  from #266's `stallscan` at both h (4.2578542941e-02 at h = 0.01, 4.2568933291e-02 at h = 0.005, hi − lo 5.8e-13).
- **Gain** (#286's measure): T(c − 1e-8) − T(c − 1e-6) and T(c + 1e-8) − T(c + 1e-6) from `threshold.point` at X = 28;
  stall if both ≥ 2.0, prompt if both < 2.0. #286's bands: stall 4.4 to 5.8, prompt 0.00 to 0.25.
- An error bar here is the spread between two h and a bisection width. Two h give no convergence order.

## Results

The edge against p*ₕ. #382's B = 0.175 and 0.2 are rows of the same table (0.175 is also run here as the control; the
two edges agree to 4.1e-10 in e or better, EB2).

| B | e, h = 0.01 | e, h = 0.005 | D(B) | detached at h = 0.01 | at h = 0.005 | at B |
|---|---|---|---|---|---|---|
| 0.155 | −1.02e-9 | −1.02e-9 | 4.1e-13 | no | no | no |
| 0.16 | −9.5e-10 | −7.57e-4 | 7.57e-4 | no | yes | no |
| 0.1625 | −1.86e-3 | −1.99e-3 | 1.31e-4 | yes | yes | yes |
| 0.165 | −2.37e-3 | −2.73e-3 | 3.66e-4 | yes | yes | yes |
| 0.17 | −3.83e-3 | −3.99e-3 | 1.59e-4 | yes | yes | yes |
| 0.175 (#382) | −5.10e-3 | −5.36e-3 | 2.60e-4 | yes | yes | yes |
| 0.2 (#382) | −9.42e-3 | −9.53e-3 | 1.14e-4 | yes | yes | yes |

Lowest detached B = 0.1625 and B_det = 0.1625. The bracket widths w are 1.3e-9 to 2.0e-9 at B = 0.155 to 0.17 and 1.2e-9
for #382's brackets (B = 0.175, 0.2).

- **The cells at p*ₕ.** At B = 0.155 (both h) and B = 0.16 (h = 0.01) e = −w/2: the top of the bracket is p*ₕ itself
  (the first bisection midpoint, which reads ET), and the edge is p*ₕ to the width of the bracket. The edge is not
  resolved below that.
- **B = 0.16.** The combined flag is no only because h = 0.01 is at p*ₕ. At h = 0.005 the edge is 7.57e-4 below p*ₕ
  against 2w = 2.7e-9. D(0.16) equals that offset, so the D test is marginal by construction when one h sits at p*ₕ; the
  w test is not.
- **Sign and h.** At every B from 0.16 up (six B) e at h = 0.005 is below e at h = 0.01, by D = 1.1e-4 to 7.6e-4. D does
  not change monotonically with B. Two h do not give an order.
- **The gap 0.16 to 0.1625** is not refined (one level only). The step is 0.0025 in B.

The lifetime gains at the edge, at the edge's bracket midpoint (gains at p*ₕ read the same class in all twelve cells):

| B | h = 0.01: gain_m, gain_p, class | h = 0.005: gain_m, gain_p, class |
|---|---|---|
| 0.155 | 4.4548, 5.6286, stall | 4.4831, 5.6286, stall |
| 0.16 | 4.5396, 5.7700, stall | 0.0000, 0.0000, prompt |
| 0.1625 | 0.0000, 0.0000, prompt | 0.0000, 0.0000, prompt |
| 0.165 | 0.0000, 0.0000, prompt | 0.0000, 0.0000, prompt |
| 0.17 | 0.0000, 0.0000, prompt | 0.0000, 0.0000, prompt |
| 0.175 | 0.0000, 0.0000, prompt (also at #382's edge) | 0.0000, 0.0000, prompt (also at #382's edge) |

All twelve cells fall in #286's bands and there is no mixed cell (GC1, gate at B = 0.155 and 0.175). The class at the
edge is stall in the three cells where the edge is at p*ₕ, and prompt in the nine where it is detached. At p*ₕ the
gain_p of a prompt cell is 0.0000 to 0.0354.

The class has the same B-dependence as #286's stall end: at h = 0.01 the stall is at B = 0.16 and the first prompt B is
0.1625 (#286: 0.160 and 0.161), at h = 0.005 the stall is at 0.155 and the first prompt B is 0.16 (#286: 0.156 and
0.157). The edge detaches in the same grid interval as the stall ends at each h; the grid (0.0025 to 0.005 in B) is
coarser than #286's 0.001, so this is a bracket, not a coincidence of two B.

Second-run start (supplementary; the start x⁺ of the second trapped stretch at the edge − 1e-8 against − 1e-6, reader as
in #382):

| B | h = 0.01 | h = 0.005 |
|---|---|---|
| 0.155 | 4.35 | 4.35 |
| 0.16 | 4.27 | 4.275 |
| 0.1625 | 4.27 | 4.26 |
| 0.165 | 4.26 | 4.27 |
| 0.17 | 4.29 | 4.295 |
| 0.175 | 4.34 | 4.345 |

The start moves out by 4.26 to 4.35 across two decades of distance at every B scanned, so the second stretch does not
tell the stall from the prompt cells apart. The quantity is a start in x⁺, not the T of the table above.

## Checks

| check | result |
|---|---|
| analysis: 112 checks, 20 planted and 92 on the records | exit 0; every gate passes |
| PS1 (p*ₕ equals the other stored p*ₕ to 1e-11) | 8 of 8; no comparison at B = 0.1625 and 0.17 (no second source) |
| EP0, EB1, EM1 at the ten cells B = 0.155 to 0.17; E1 at both references | pass (10 each, 20 for E1); all ladders monotone |
| R1, EB2 at the control B = 0.175 | pass; A equal to #382's, tables bit for bit, edges within 2e-11 in A |
| GR1 (T at p*ₕ ∓ 1e-6, 1e-8 equals #266's stored scan) | 12 of 12 |
| GC1 (gate at B = 0.155, 0.175; supplementary elsewhere) | 14 of 14 |
| SG2 (supplementary) | **fails at B = 0.175, h = 0.005**: gain 4.345, predicted 4.262 (#382's s = −0.9255), bar 0.071. Passes at h = 0.01: 4.34 against 4.343 |
| planted P1 to P4d, PE1 to PE3, DET1, DET2, GN1 to GN3, SG1 | 20 of 20 |

The SG2 failure is a discrepancy with #382's fit, not a repair target: this record's start gain at h = 0.005 implies s =
−0.9435, the value of the h = 0.01 fit (−0.9430), where #382's h = 0.005 fit has −0.9255. Not investigated here.

Every check has a `--mutate=` whose effect was computed in development before any was declared (README, "Mutation
effects"). Blind cells, stated there: `em_off` is blind on real data by construction (PE3 carries it), and `side_swap`,
`edge_flip`, `fate_swap`, `ps_off` and `family_B` have inherited, not recomputed, planted effects. At B = 0.1625 GR1
compares T with the scan made in this folder, which uses the same code path, so it checks reproduction, not
independence.

## What this does not show

- Nothing between B = 0.16 and 0.1625 is read. The detachment is bracketed there at h = 0.01, and between 0.155 and 0.16
  at h = 0.005.
- The agreement of the detachment with #286's stall end is a bracket on a coarse grid. It is not a mechanism: the edge
  being at p*ₕ where the gains read stall is observed at 3 cells and the converse at 9.
- p*ₕ is a flip of a trapped test, not a lifetime boundary, and the edge is a label boundary of #382's reader. A
  different reader may place both differently.
- No limit h → 0 is taken. #286's stall-end bracket is not monotone in h (last stall B 0.159, 0.160, 0.156 at h = 0.02,
  0.01, 0.005).

## Proposed text (not applied)

**`settled_mass_b_end.md`**, after the line on the prompt side's trapped region:

> *Update from #395* (`settled_mass_prompt_edge.md`; *numerical evidence*): the ET edge of G (D = 4, X = 30) is within
> 1e-10 of p*ₕ where the gains at the edge read the stall (B = 0.155 at both h, 0.16 at h = 0.01) and 7.6e-4 to 9.5e-3
> below it where they read prompt (B = 0.16 at h = 0.005, B ≥ 0.1625; 9.5e-3 at B = 0.2, from #382). By the declared
> rule it first exceeds its h-difference at B = 0.1625; per h it leaves p*ₕ between 0.16 and 0.1625 (h = 0.01) and
> between 0.155 and 0.16 (h = 0.005), the grid intervals of #286's stall end.

**`critical_ghost.md` §1.3**, under "The stall ends between B = 0.155 and 0.165":

> *Update from #395* (`wormhole_evolution/settled_mass_prompt_edge.md`; *numerical evidence*): on the prompt side the ET
> edge of the ghost amplitude leaves p*ₕ in the same grid interval of B as the stall ends at each h (0.0025 to 0.005 in
> B): it is at p*ₕ at B = 0.155 (both h) and 0.16 (h = 0.01), and 0.076 % to 0.95 % below it at the other B up to 0.2.

**Paper V** (`paper/5-ellis-threshold/main.tex`): no sentence names the B at which family G's stall ends, so none is
proposed. If one is added, take the sentence above and say that p*ₕ is a flip of the trapped test and the edge a label
boundary of one reader.

## Recommended tasks

- Refine B between 0.16 and 0.1625 at h = 0.01, and between 0.155 and 0.16 at h = 0.005, on #286's 0.001 grid, to place
  the detachment against the stall end at each h.
- Run h = 0.0025 at B = 0.155 to 0.16 to see whether the detachment follows #286's finest-h stall end (0.156 to 0.157). *Done in #411 for
  B = 0.155 to 0.158 (`settled_mass_prompt_edge0025.md`): the detachment is between 0.156 and 0.157, as the stall end.*
- Recompute #382's h = 0.005 start-gain fit at B = 0.175 (s = −0.9255 against −0.9435 here).

## Reproduce

From the repository root, on branch `wip/i395-edge-scan`, with the repository's `.venv` and the raw repository cloned
beside it:

    NUMBA_NUM_THREADS=1 .venv/bin/python notes/wormhole_evolution/settled_mass_prompt_edge.py table --raw=../negative-mass-raw/I395-mac --bs=0.155,0.16,0.1625,0.165,0.17
    NUMBA_NUM_THREADS=1 .venv/bin/python notes/wormhole_evolution/settled_mass_prompt_edge.py report --raw=../negative-mass-raw/I395-mac --bs=0.155,0.16,0.1625,0.165,0.17

The output file is `I395-mac/run_output.sh OUT`'s: the two commands above, the p*ₕ scans of B = 0.1625 and the analysis
record (`analyze`, driver commit e9149e2; the `report` command was added after it and runs no checks). The records are
in `I395-mac` of the raw repository; the graph is `I395-mac/edge_vs_B.svg` (`graph_edge_scan.py`).
