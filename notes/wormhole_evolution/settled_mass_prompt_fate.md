# G's lasting fate against the ghost amplitude A, at B = 0.175 and 0.2 (#382)

Script: `settled_mass_prompt_fate.py` (imports #381's `settled_mass_prompt_late.py`, read only). Output:
`settled_mass_prompt_fate_output.txt` (the header names the code commit). Raw:
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I382-mac/` (README with the declared grids, bars and
mutations; points, runs, bisections, planted records, logs, graphs). Status word throughout: *numerical evidence*, on the
square [0, 30]², h = 0.01 and 0.005, `rcut` = 0.05. Every number below is in the output file.

**Answer.** By #381's reader there is a lasting-fate boundary at B = 0.175 and 0.2, and it is not p*ₕ. The reads at
p*ₕ ∓ 1e-8, 1e-6 and 1e-4 are all ET. The ET edge lies 0.51 % to 0.54 % (B = 0.175) and 0.94 % to 0.95 % (B = 0.2) below p*ₕ
(two h). Below the edge the reads are RC for a window of 8.8e-5 to 2.4e-4 in A/p*ₕ, then LTd (one trapped stretch to the dead
cells) down to A = 0. There is no LT on the grid, because every collapse-side read ends at dead cells before x⁺ = 30. There is
no LT or LTd above p*ₕ, up to 10 p*ₕ. Near the edge the start of the second trapped stretch moves out as
x⁺ = c + s ln(distance to the edge) with s = −0.93 to −1.04 at both B and both h.
Step 3 is not met as worded: at B = 0.15 and 0.155 the collapse side reads RC, not LT, at both h.

## Method

#381's reader (`evolve_read`, `classify`) on x⁺ = x⁻ = 30, unchanged. One label is added, **LTd**: class U, end `dead`, exactly
one trapped stretch, and it reaches the last crossing. It is a trapped region that runs to the singularity. BH-like = LT or
LTd. The end cause (`reaches`, `top`, `dead`) is printed with every label. An LT or LTd read with end `top` or `dead` is a
weaker claim than `reaches`: r₊ = 0 leaves the grid at x⁺ ≈ 10 to 14.

A = p*ₕ ∓ δ (δ = 1e-8, 1e-6, 1e-4, 1e-2, absolute) and A = f p*ₕ: down f = 0.99, 0.98, 0.97, 0.95, 0.93, 0.9, 0.85, 0.8, 0.7,
0.6, 0.5, 0.3, 0.1, 0 (14 points), up f = 1.01, 1.02, 1.03, 1.05, 1.07, 1.1, 1.15, 1.2, 1.3, 1.5, 1.7, 2, 3, 5, 10 (15 points).
p*ₕ is #287's (B ≥ 0.165) and #286's (B = 0.15, 0.155) stored bisection at the same h. The issue says "upward". Collapse is at
A < p*ₕ in #266 and #286, and t2x confirmed the issue's direction was an error, so both directions were scanned.

The declared bisection brackets (not BH-like | BH-like) to 1e-10 in A, RC counting as not BH-like. The post hoc ET-edge
bisection brackets (ET | not ET) the same way, with the same code and the same 1e-10.

## Results

Step 1, the labels at A = p*ₕ ∓ δ. Both h give the same label at every point (HA1).

| δ | A = p*ₕ − δ | A = p*ₕ + δ |
|---|---|---|
| 1e-8 | ET | ET |
| 1e-6 | ET | ET |
| 1e-4 | ET | ET |
| 1e-2 | LTd, end `dead` (A/p*ₕ = 0.802 at B = 0.175, 0.854 at B = 0.2) | ET |

At δ = 1e-2 the trapped stretch ends at x⁺ = 7.11 (h = 0.01) and 7.795 (h = 0.005) at B = 0.175, and at 7.88 and 8.335 at
B = 0.2. An ET read has one early stretch (3.65 to 5.06 at p*ₕ, B = 0.175, r₋ down to −2.4e-2) and r₋ = +0.705 at its last
crossing.

Scan (both h agree, HA2):

| direction | result at B = 0.175 and 0.2 |
|---|---|
| down, 14 points | LTd at every point; first LT: none; first LT or LTd: f = 0.99 |
| up, 15 points | ET at every point, except U at B = 0.2, f = 1.03 (both h); first LT or LTd: none |

The U at B = 0.2, f = 1.03 is a miss of the stretch rule. The minimum of r₋ after x⁺ = 2 is −1.0783e-3 (4 crossings below the
cut −1e-3) at h = 0.01 and −1.0029e-3 (2 crossings) at h = 0.005. No trapped stretch of length 0.1 forms (`gaps` section).

Brackets, in A/p*ₕ (the printed 6 digits; the brackets are 6.0e-11 wide in A at B = 0.175 and 8.1e-11 at B = 0.2):

| B | h | ET edge (ET above, RC below) | declared (RC above, LTd below) | RC window |
|---|---|---|---|---|
| 0.175 | 0.01 | 0.994900 | 0.994811 | 8.9e-5 |
| 0.175 | 0.005 | 0.994640 | 0.994552 | 8.8e-5 |
| 0.2 | 0.01 | 0.990583 | 0.990341 | 2.42e-4 |
| 0.2 | 0.005 | 0.990469 | 0.990227 | 2.42e-4 |

Both boundaries move down with h: the ET edge by 2.6e-4 at B = 0.175 and 1.14e-4 at B = 0.2 from h = 0.01 to 0.005. That
is a two-h difference, not an extrapolation. The labels along A in the bisected span (A/p*ₕ from 0.99 to 1) are monotone
at all four: LTd, then RC, then ET. At the B = 0.175, h = 0.01 edge the ET end has the early stretch 3.64–6.67 and ends
at x⁺ = 24.06 (`top`). The RC end adds a second stretch 20.45–25.89 (`dead`).

Step 3, B = 0.15 and 0.155 (S3a: A and the first event's cell equal #266's at all four points):

| B | A = p*ₕ − 1e-8 | A = p*ₕ + 1e-8 |
|---|---|---|
| 0.15 | RC: 3.62–7.21 and 12.47–17.46 (h = 0.01), 12.47–18.13 (h = 0.005), end `dead` | ET: 3.62–7.20 and 3.62–7.21 |
| 0.155 | RC: 3.62–7.09 and 12.76–17.67 (h = 0.01), 12.76–18.21 (h = 0.005), end `dead` | ET: 3.62–7.09 |

At B = 0.15 and 0.155 the two sides are 2e-8 apart and read RC and ET, so an RC | ET change lies in that interval.

## Checks and controls

92 check lines run, and the S3 line fails at all four (B, h) (output: `92 checks, failed ['S3']`). Each mutation's effect was
computed in a development tree before it was declared (raw README). A check fires under a mutation when it fails there.

| id | what | result | mutations that fire it (development) |
|---|---|---|---|
| P1, P2 | planted Schwarzschild r_h = 4 reads LT; r₋, r, x₋ equal the exact horizon | pass, both h | P1: `cls_sign`, `rm_sign`, `rp_sign`, `cls_gap0`. P2: `rm_sign`, `rp_sign`, `xp_scale`, `rm_onesided`, `rm_order1` |
| P3, P3b, P3c | planted Roberts reads ET; r₋ equals its exact value; error ratio 3.97 | pass | P3: `cls_sign`, `rm_sign`, `rp_sign`, `throat_max`. P3b, P3c: `rm_sign`, `rp_sign`, `rm_order1` |
| P4, P4d | Schwarzschild r_h = 1 ends at a dead node and reads LTd | pass | P4: `rp_sign`, `alive_off`. P4d: those, `cls_sign`, `rm_sign`, `cls_gap0` |
| PF1–PF5 | planted families `up`, `dn`, `none`, `dn_d`: first LT or LTd on the grid, bisection to 1e-10, h agreement | pass | `fate_swap`, `scan_dir`, `grid_off`, `bis_flip`, `cls_sign`, `cls_gap0` (each fires a subset, README) |
| R1, E1, S3a | δ = 1e-8 records equal #381's tables bit for bit; first event; A and cell equal #266's | pass | `side_swap`, `ps_off`, `family_B`, and the reader mutations for R1 |
| HA1, HA2 | labels, first LT and first LT or LTd equal at both h | pass | `ha_swap` fires HA1 and PF5; HA2 has no development read |
| **S3** | at B = 0.15, 0.155, both h: LT (collapse side) and ET (expansion side) | **FAIL** at all four: RC and ET | none: a result |
| S3d (supplementary) | the same with LTd allowed | FAIL: RC and ET | none |
| PFE1–PFE3 (post hoc) | planted families bisected at their ET edge | pass | `edge_flip` fires all three |
| EB1 (post hoc) | each real ET-edge bracket ≤ 1e-10, ET inner end, not ET outer end | pass at all four | none (reads records) |
| G1 (post hoc) | synthetic hole of 0.40 (merged) and 0.60 (split) in a trapped run | pass | `cls_gap0` fires both |
| GAP1 (supplementary) | gap between the first two runs above 0.5 at the RC end, at most 0.5 at the LTd end | pass at all four | none (reads records) |
| ES1, ES2 (post hoc) | fit of planted laws c + s ln(dist), slopes −1 and −0.5 | pass, slope to 1e-9 | `es_lin` fires both |

`throat_nodead` was blind in development and no effect is claimed for it. The step-1 and scan labels of the real member are
reads and have no mutation of their own.

Acceptance, line by line:

| line | verdict |
|---|---|
| fates at the δ of step 1, both B, two h | done: ET, except LTd at p*ₕ − 1e-2 |
| the scan's verdict per B | down: LTd to A = 0, no LT; up: no LT or LTd; declared bisection ends at RC \| LTd; the ET edge is bracketed |
| step 3 agrees with #266's sides | **not met**: events and A agree (S3a), the classes are RC and ET, not LT and ET |
| a planted LT and a planted ET, each with a mutation that changes its class | met: P1 and P3, PF1–PF4; `cls_sign` changes both |

### The S3 failure

The development read at the stall (B = 0.1, h = 0.01) was RC on the collapse side and U on the expansion side. It was recorded
in the README before any record of the folder was read. The collapse side reads RC at B = 0.15 and 0.155 as that predicted.
The expansion side reads ET, not U. The bar stays as declared. #266's two sides, p*ₕ ∓ 1e-8, are an RC read and an ET read at
these two B, and the declared bar names LT, a class that never occurs on this grid.

## Post hoc: the declared boundary is the merge gap

The declared bisection ends at RC | LTd at all four (B, h). The two ends have two trapped runs each. The gap between them is
0.510 at the RC end and 0.500 at the LTd end (B = 0.175, h = 0.01), and 0.505 and 0.500 at B = 0.2, h = 0.005, against the
reader's merge gap of 0.5 (`gaps`, GAP1 passes). The declared boundary is where one gap crosses that tolerance. It is not a
change of fate. The issue's boundary is the ET edge, bisected afterwards with the same code. Its checks (PFE1–PFE3, EB1, G1,
GAP1) and its mutations were written in the README before the runs. Four bisections of 16 to 18 new runs each, all exit 0.

The `edgescale` reading fits the start x⁺ of the second trapped run against the distance to the edge (A in absolute units,
edge = midpoint of the bracket) over the RC reads with 2 bracket widths ≤ dist ≤ 1e-4 A:

| B | h | reads | dist range | start x⁺ range | s per e-fold | rms of the fit |
|---|---|---|---|---|---|---|
| 0.175 | 0.01 | 5 | 8.69e-7 to 1.50e-10 | 9.77 to 17.97 | −0.943 | 0.024 |
| 0.175 | 0.005 | 6 | 5.78e-7 to 1.50e-10 | 10.18 to 17.84 | −0.9255 | 0.017 |
| 0.2 | 0.01 | 10 | 2.45e-6 to 2.03e-10 | 9.95 to 19.65 | −1.032 | 0.018 |
| 0.2 | 0.005 | 11 | 5.32e-6 to 6.92e-10 | 9.06 to 18.43 | −1.041 | 0.030 |

The fit was written after the two h = 0.01 edge records were read (README). The h = 0.005 rows are out of sample: their
slopes are within 0.02 (B = 0.175) and 0.01 (B = 0.2) of the h = 0.01 ones. No bar was declared for them. The rms is the
spread of the reads about the line, not an error of s. The edge is known to the bracket width, which moves ln(dist) of the
nearest read by at most 0.4 (README). The nearest read lies 1.5e-10 to 6.9e-10 from the midpoint, against bracket widths of
6.0e-11 and 8.1e-11. The line spans 4 to 6 e-folds.

Reading, a *conjecture*: the fate near the edge is decided by the sign of the coefficient of one growing mode. Its growth
rate in x⁺ is 1/|s|, about 1, and the later trapped stretch starts when the mode reaches order one. If so, the edge is a
log-delay threshold and a taller square moves it by about exp(−ΔX/|s|) in distance, below the bracket width. This is a
prediction, not a result. The reads stop at x⁺ = 20 to 28 on a square of 30.

*Update from #394* ([`settled_mass_prompt_x60.md`](settled_mass_prompt_x60.md); *numerical evidence*): on X = 60 at h = 0.01 the edge
is the same to the 1e-10 bracket at both B (shift 0), and to 1e-16 it moves by 0 (B = 0.175) and +5.0e-15 (B = 0.2), against the log
law's 4.3e-16 and 9.3e-15. The law's prediction of the second stretch's start fails (K10, max residual 4.6 and 2.0 against bars of
0.071 and 0.053), and below 1e-15 the starts stay at 26 to 34. The ET and RC labels interleave within 1.3e-14 of the edge, the same on
dn's two kernels (coordinator's review, `I394-mac-review`).

## What it changes

- "No lasting apparent horizon at δ = 1e-8" (#287) stands for δ ≤ 1e-4. At δ = 1e-2 the collapse side is LTd, and below the
  ET edge every read is RC or LTd.
- p*ₕ at B = 0.175 and 0.2 is not a lasting-fate boundary: the reads at p*ₕ ∓ 1e-4 are ET and the lasting trapped region
  begins 0.5 % and 0.9 % below it. At B = 0.15 and 0.155 an RC | ET change lies within 2e-8 of p*ₕ. Where the edge detaches from
  p*ₕ, between B = 0.155 and 0.175, is not scanned.

## Proposed text (not applied)

`settled_mass_b.md`, after the "*Update from #287*" sentence (line 128):

> *Update from #382* (`settled_mass_prompt_fate.md`; *numerical evidence*): at B = 0.175 and 0.2 the reads at p*ₕ ∓ 1e-4 are
> ET and the lasting-fate edge lies below p*ₕ, at A/p*ₕ = 0.99490 and 0.99464 (B = 0.175, h = 0.01, 0.005) and 0.99058 and
> 0.99047 (B = 0.2). Below it the reads are RC, then LTd (trapped to the dead cells; no LT on X = 30). At B = 0.15 and 0.155
> p*ₕ ∓ 1e-8 read RC and ET.

`settled_mass_b_end.md`, after line 61:

> *Update from #382* (*numerical evidence*): above the end p*ₕ is not the fate threshold. The ET edge is 0.5 % (B = 0.175) and
> 0.9 % (B = 0.2) below it, and below the edge a trapped region lasts to the dead cells on X = 30 (RC, then LTd).

`critical_ghost.md`, after line 324:

>   *Update from #382* (`wormhole_evolution/settled_mass_prompt_fate.md`; *numerical evidence*): at B = 0.175 and 0.2 the
>   lasting-fate edge lies 0.5 % and 0.9 % below p*ₕ, not at it. Below it the start of a second trapped stretch moves out as
>   x⁺ = c + s ln(distance to the edge), s = −0.93 to −1.04 (two h, X = 30).

Paper V (`paper/5-ellis-threshold/main.tex`), after line 482 ("... and the chain does not apply."):

> Above $B\approx0.16$ the bisected $p^*_h$ is not where the lasting fate changes: at $B=0.175$ and $0.2$ the reads at
> $p^*_h\mp10^{-4}$ are expanding, and a trapped region that lasts to the dead cells appears only below $0.9946$ to
> $0.9949\,p^*_h$ and $0.9905$ to $0.9906\,p^*_h$ (\texttt{notes/wormhole\_evolution/settled\_mass\_prompt\_fate.md};
> numerical evidence, $X=30$, two $h$).

## Discrepancies and limits

1. The issue said "upward". The scan ran both ways and LTd is reported beside LT. No LT was found, so the "LT/ET boundary" of
   the issue did not exist as worded.
2. S3 fails as declared (RC, not LT). The bar was not changed.
3. The declared bisection's boundary is the reader's merge-gap crossing, not a change of fate. The ET edge and `edgescale`
   were added after the declared records were read, and `edgescale` after the h = 0.01 edge records.
4. The nearest RC reads start their second stretch at x⁺ = 17.8 to 19.7 on a square of 30. A trapped stretch that starts
   beyond the grid reads ET, so LTd, RC and the edge are statements about X = 30. An LT or LTd claim with end `dead` is
   weaker than `reaches`. *Update from #394*: on X = 60 the nearest RC reads start their second stretch at x⁺ = 22 to 34 and
   end `dead`. LTd, RC and the edge hold on X = 60 at every stored point; two fine points within 5.3e-15 of the edge at
   B = 0.2 change label from U or ET to RC.
5. Two h only (no h = 0.02, no third h). The boundaries shift with h by 8.8e-5 to 2.6e-4 in A/p*ₕ, and the end of a dead-cell
   stretch by 0.5 to 0.7 in x⁺. No convergence claim.
6. `rcut` = 0.05 was not varied. #381's reader cuts (r₋ < −1e-3, gap 0.5, minimum length 0.1) were not varied. The B = 0.2,
   f = 1.03 U sits 0.3 % (h = 0.005) and 7.8 % (h = 0.01) past the r₋ cut.
7. The two SVGs (`fate_vs_A.svg`, `rm_min_vs_A.svg`, script `graph_prompt_fate.py` in the raw folder) were checked in a browser
   in dark mode. Light mode was not inspected.

## Recommended tasks

1. Bisect the ET edge on a taller square (X = 60) at B = 0.175 and 0.2. It tests the `dead` and `top` ends and the log law.
2. Scan B between 0.155 and 0.175, at A just below p*ₕ and at the ET edge. It finds where the edge detaches from p*ₕ and
   whether RC turns LTd there.
3. Read the trapped region's radius and mass at the edge, first and second stretch, to see whether a mass gap exists. Done in #396
   ([`settled_mass_prompt_gap.md`](settled_mass_prompt_gap.md); *numerical evidence*): below the ET edge of G at B = 0.175 and 0.2 the
   Misner–Sharp mass M = r_AH/2 of the last trapped stretch rises toward the edge, by 0.06 to 0.14 between the flat part (0.54 to 0.55,
   d = 1e-7 to 1e-3) and d = 1e-13, in the lowest three decades at both h and at both X (30, 60). A logarithm (0.012 per decade at
   B = 0.175; 0.015 to 0.020 at B = 0.2) and a power d^−0.009 (d^−0.014) fit equally. It does not tend to a limit by the declared test
   and does not fall as a power. M_max ≥ 0.52 over all reads.
4. A third h (0.0025) or a Richardson pair for the edge's h dependence.
5. Vary `rcut` and the reader's cut and gap at the four edges.
6. Follow up the B = 0.2, f = 1.03 U read, a stretch-rule miss.
