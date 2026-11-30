# The trapped region's radius and mass below the ET edge of family G (#396)

Raw folder: `I396-mac` of negative-mass-raw (series, profiles, planted logs, graphs). Scripts:
`settled_mass_prompt_gap.py` (reads, planted checks, analysis), `settled_mass_prompt_gap_table.py` (tables),
`I396-mac/graph_gap.py` (graphs). Outputs of record: `settled_mass_prompt_gap_output.txt`,
`settled_mass_prompt_gap_table_output.txt`. Every point is re-evolved with `dn.evolve` (nf = 4, rcut = 0.05) and read
by #381's reader. The edges come from #394 (h = 0.01), #382 (h = 0.005) and #395 (B = 0.155).

## Answer

Below the ET edge of G (D = 4) at B = 0.175 and 0.2, neither declared form holds: M does not tend to a plateau and does
not fall as a power. M = r_AH / 2 of the last trapped stretch rises toward the edge, by 0.06 to 0.14 (11 % to 25 %)
from its flat part (about 0.54 to 0.55, d from 1e-7 to 1e-3) to d = 1e-13 (X = 60), at both h in the lowest three
decades and at both X (identical). A logarithm (0.012 per decade at B = 0.175, 0.015 to 0.020 at B = 0.2) and a small
negative power (d^-0.0093, d^-0.0134) fit equally, to 0.1 % rms, so the form is not decided. At the stall B = 0.155 the
declared test returns LIMIT, M_gap = 0.529, but the window is 6.1 decades and the local slope is still negative, so it
cannot be told from a slow rise (*numerical evidence*).

A lower bound holds on every series: M_max >= 0.517 at all included points (0.522, 0.538, 0.517 at B = 0.175, 0.2,
0.155). The rise cannot be extrapolated: M = 1 (r_AH = 2 a) is reached at d ~ 1e-45 (log) or 1e-36 (power) at B = 0.175
and 1e-29 or 1e-25 at B = 0.2, all below double precision at A ~ 0.05 (about 1e-17). Whether M saturates is open.

## What was declared (README of `I396-mac`, before any record of record was read)

Verdict quantity M_max, over the last trapped stretch, d = edge - A, included points with 2 bracket widths <= d <=
1e-2, d >= d_floor = 1e-13 (#394's floor), label RC or LTd, the stretch ending at dead cells. LIMIT: S1 = (max - min) /
mean over the last three decades <= 0.05. POWER (not LIMIT): six-decade log-log fit with rms <= 0.05 and gam >= 0.007.
LOG (neither): M = c + kappa ln d over six decades, rms / mean <= 0.03. Coverage: six decades with two points in each.
LOG is a form reported, not one asked for.

## Acceptance

| id | check | result |
|---|---|---|
| G0 | planted Schwarzschild r_h = 4 and 1 through the reader (r_AH and M = r_h / 2 to the O(h^2) bar), a synthetic table, planted series laws, rows through `assemble` | 15 of 15 at h = 0.01 and at 0.005 |
| G1 | each rerun point has its stored label | all: 61 of 61, 50 of 50, 43 of 43, 38 of 38, 69 of 69, 66 of 66, 19 of 19 (twice); stretch lists all equal; crossings bit-equal where a table is stored (2 to 9 per series) |
| G3 | six decades, two points in each | pass on all 8 series (spans 6.15 to 10.99 decades); the fill step was run |
| G5 | the two h agree in outcome and in M_gap or exponent | pass at B = 0.175 (log, log), 0.2 (log, log), 0.155 (M_gap 0.5289, 0.5290) |
| G6 | X = 30 and X = 60 give the same start and M_start at the common A | pass: 39 of 39 (B = 0.175), 39 of 39 (B = 0.2) |
| G7 | the two X give the same outcome | pass at both B (log, log) |

`analyze`: 25 checks, 0 fail. Every check has a kept mutation (README of `I396-mac`). A real-data mutation of G1
(`rm_sign` on the read of B = 0.2, h = 0.01) turns 26 of 44 labels into U and every stretch list wrong, so G1 can fail
on real data. Several analysis mutations (`win_first`, `frac_loose`, `log_off`, `fit_lin`, `floor_off`, `es_off`,
`end_any`) are blind on the synthetic analysis and fire on the planted series checks; the README lists which.

## M and r_AH at the smallest distance

At the smallest included d, M_start equals M_max (the stretch is widest at its start), r_AH max = 2 M_max.

| series (B, h, X) | n | d_lo | M_start = M_max | r_AH max | M_end | outcome | S1 | gam over three decades |
|---|---|---|---|---|---|---|---|---|
| 0.175, 0.01, 30 | 54 | 7.0e-13 | 0.6010 | 1.202 | 0.3232 | log | 0.064 | -0.0095 |
| 0.175, 0.005, 30 | 50 | 1.2e-10 | 0.5723 | 1.145 | 0.3117 | log | 0.060 | -0.0092 |
| 0.175, 0.01, 60 | 56 | 1.0e-13 | 0.6112 | 1.223 | 0.3364 | log | 0.054 | -0.0093 |
| 0.2, 0.01, 30 | 39 | 2.4e-11 | 0.6420 | 1.284 | 0.3621 | log | 0.081 | -0.0141 |
| 0.2, 0.005, 30 | 40 | 6.9e-10 | 0.6123 | 1.225 | 0.3425 | log | 0.095 | -0.0138 |
| 0.2, 0.01, 60 | 53 | 1.0e-13 | 0.6910 | 1.382 | 0.3807 | log | 0.086 | -0.0134 |
| 0.155, 0.01, 30 | 20 | 2.7e-10 | 0.5373 | 1.075 | 0.2905 | limit (M_gap 0.5289) | 0.029 | -0.0054 |
| 0.155, 0.005, 30 | 20 | 2.7e-10 | 0.5373 | 1.075 | 0.2837 | limit (M_gap 0.5290) | 0.029 | -0.0054 |

M at the edge-most point grows with the depth reached: 0.601 (d = 7e-13), 0.611 (1e-13) at B = 0.175; 0.642 (2.4e-11),
0.691 (1e-13) at B = 0.2. The two h meet where they overlap (section "Error bars"), so the h = 0.005 rows are lower
only because they stop at d >= 1.2e-10 and 6.9e-10 (bracket widths 6e-11 and 8e-11). M_end, the mass at the end of the
stretch on the dead cells, is 0.28 to 0.38 and also rises toward the edge; it is not tested.

## The form of the rise

The rise against the flat part, the reader bias and the two forms (table F; flat = median M_max over 1e-7 <= d <=
1e-3):

| series | flat | M at d_lo | rise | rise / flat | bias bar on M | ln-ln rms | log rel. rms | d (M = 1), log | d (M = 1), power |
|---|---|---|---|---|---|---|---|---|---|
| 0.175, 0.01, 30 | 0.541 | 0.601 | 0.060 | 0.110 | 7.7e-3 | 1.2e-3 | 1.9e-3 | 1e-46 | 4e-36 |
| 0.175, 0.01, 60 | 0.541 | 0.611 | 0.070 | 0.129 | 8.4e-3 | 8.2e-4 | 9.8e-4 | 8e-45 | 1e-36 |
| 0.2, 0.01, 30 | 0.554 | 0.642 | 0.088 | 0.158 | 5.9e-3 | 1.3e-2 | 1.3e-2 | 1e-35 | 5e-25 |
| 0.2, 0.01, 60 | 0.554 | 0.691 | 0.137 | 0.247 | 7.8e-3 | 7.9e-4 | 7.0e-4 | 4e-29 | 1e-25 |

The h = 0.005 rows (0.039 and 0.056 above the flat part, bias 1.5e-3 and 1.3e-3) stop at d_lo = 1.2e-10 and 6.9e-10 and
include the bend in their six decades, so their extrapolations are not quoted. The two forms are equal in rms to 0.1 %:
M changes by 11 % to 25 % over the range, so a log and a power of exponent -0.01 differ by less than the scatter. A
constant log-log slope (power) and a constant slope in ln d (log) differ across the window by the relative change of M,
11 % to 25 %; the measured windows (table D) do not separate them at the rms of the fits.

Sliding three-decade windows of the log-log slope of M_max against d, B = 0.175, h = 0.01, X = 60 (table D, negative: M
rises toward the edge):

| window (d_lo 10^(k-1) to d_lo 10^(k+2)) | w0 | w1 | w2 | w3 | w4 | w5 | w6 | w7 |
|---|---|---|---|---|---|---|---|---|
| gam | -0.0093 | -0.0095 | -0.0094 | -0.0092 | -0.0082 | -0.0024 | 0.0028 | 0.0032 |

The rise is log-linear over the lowest five to six decades (d from 1e-13 to about 1e-8 at X = 60; 1e-12 to 1e-8 at X =
30 and h = 0.01), then M_max is flat at about 0.54 from about 1e-8 to 1e-3 and falls near d = 1e-2 (minimum 0.522 at B
= 0.175, 0.538 at B = 0.2). The six-decade log fit M = c + kappa ln d, which the declared test uses, spans the bend at
h = 0.005 (relative rms 0.015, against 0.001 to 0.002 at h = 0.01, X = 30 and 60 at B = 0.175). It also spans the bend
at B = 0.2, h = 0.01, X = 30 (0.013).

| series | kappa (six decades) | dM per decade | rel. rms |
|---|---|---|---|
| 0.175, 0.01, 30 | -0.00516 | 0.0119 | 0.0019 |
| 0.175, 0.01, 60 | -0.00542 | 0.0125 | 0.0010 |
| 0.175, 0.005, 30 | -0.00264 | 0.0061 | 0.0152 |
| 0.2, 0.01, 30 | -0.00655 | 0.0151 | 0.0134 |
| 0.2, 0.01, 60 | -0.00873 | 0.0201 | 0.0007 |
| 0.2, 0.005, 30 | -0.00464 | 0.0107 | 0.0153 |

The h = 0.005 values are smaller because their six decades start at 1.2e-10 and 6.9e-10 and include the flat part. The
three-decade slopes of the lowest windows agree between the h to 3.5e-4 and 2.4e-4 (B = 0.175: -0.0095, -0.0092; B =
0.2: -0.0141, -0.0138).

Descriptively (table E, numerical evidence, not a law): over the six lowest decades of the series that reach x+ >= 10
(RC points whose last stretch is the second, h = 0.01), M_max is linear in the start x+ of the stretch with slope
0.0056 (B = 0.175, X = 30), 0.0058 (X = 60) and 0.0080 (B = 0.2, X = 60) per unit x+, rms 2e-4 to 1e-3, and the start
moves as x_start = c + s ln d with s = -0.93, -0.94 and -1.09 (#382's law, rms 0.02 to 0.10). The other rows of table E
mix LTd points, whose only stretch starts at x+ ~ 3.6, and mean nothing. The rise goes with the start sliding out; this
note does not test that it is the cause.

## Error bars

The kind of each is named; no rigorous enclosure is involved.

1. **Window spread S1** (not a statistical error): 0.054 to 0.095 at B = 0.175 and 0.2, above the LIMIT bar 0.05 by
   0.004 (B = 0.175, X = 60) to 0.045. B = 0.175, X = 60 misses the LIMIT bar narrowly; the other five series miss it
   clearly, and the slope over the three lowest decades (-0.0093 to -0.0141) is far outside the noise of the fit (rms
   4e-5 to 9e-4).
2. **Reader bias** (planted Schwarzschild, 0.5 (h x+ / r^2)^2 + 2e-4 on r_AH / r, evaluated at the smallest-d point, an
   upper bound growing with x+): 7.7e-3 (B = 0.175, h = 0.01, X = 30), 8.4e-3 (X = 60), 5.9e-3 and 7.8e-3 (B = 0.2);
   1.5e-3 and 1.3e-3 at h = 0.005. It is 6 % to 13 % of the rise at h = 0.01 (table F), so it cannot make the rise, but
   the bar grows with x+ and x+ grows toward the edge: it can add to the slope. The h comparison bounds it on the
   overlap: for an O(h^2) error the h = 0.01 error is 4/3 of the h difference, at most 8.5e-5 at B = 0.175 and 6.5e-4
   at B = 0.2 for d >= 1.2e-10 and 6.9e-10 (x+ of the start up to about 18). Below that the bar is the only bound.
3. **h difference** (the h = 0.01 series interpolated in ln d at the h = 0.005 distances, X = 30): where both neighbors
   carry the same label, max 6.4e-5 (median 5.5e-6) at B = 0.175, max 4.8e-4 (median 7.2e-6) at B = 0.2, max 8.2e-6 at
   B = 0.155. At the points beside the RC | LTd flip the interpolated difference is 1.5e-2, an interpolation artifact
   (caveat 1).
4. **X difference** (X = 60 against X = 30, h = 0.01, at the same A, where the X = 30 stretch ends before x+ = 29):
   exactly 0 at 39 points (B = 0.175) and 20 points (B = 0.2). The stretch is the same; X = 60 only reaches deeper
   (down to d = 1e-13).
5. **Edge**: the distance depends on the edge convention. h = 0.01 edges are known to 5.6e-17 and 8.3e-17 (#394),
   irrelevant for d >= 1e-13 (2 bracket widths). h = 0.005 edges are known to 6e-11 and 8e-11, so the first d = 1.2e-10
   and 6.9e-10 carry an uncertainty in ln d of up to about 0.5 and 0.1. #412 measured the same edge effect on the start
   law (0.037 in s over the bracket).

## Caveats

1. **The RC | LTd boundary sits at slightly different d at the two h.** The last RC and first LTd point are at d =
   4.46995e-6 and 4.47001e-6 (h = 0.01) and 4.47381e-6 and 4.47387e-6 (h = 0.005) at B = 0.175, and 1.650092e-5 and
   1.650100e-5 against 1.650904e-5 and 1.650912e-5 at B = 0.2: offsets of 3.9e-9 (0.09 %) and 8.1e-9 (0.05 %) in d.
   M_max jumps from 0.5263 to 0.5415 (B = 0.175) and from 0.5404 to 0.5558 (B = 0.2) across it, equally at both h, so
   the 1.5e-2 in error bar 3 is an interpolation across the label flip, not a difference of M between the h. RC means
   two or more trapped stretches and LTd one (#381's reader merges stretches whose gap is <= 0.5), so above the flip
   the last stretch is the merged one. The lowest three decades of every series hold RC points only (7 to 16 points per
   series), so the declared three-decade tests do not cross the flip. The six-decade fits (kappa6, rrel6, rms6 and the
   d(M = 1) of table F) of five X = 30 series do cross it (LTd points in the six decades: 12 of 41 at B = 0.175 h =
   0.005, 9 of 31 and 16 of 33 at B = 0.2 h = 0.01 and 0.005, 7 of 19 at B = 0.155), so those fits mix both labels.
   Whether the flip causes the bend that lowers their slopes was not tested.
2. **B = 0.155 has only 6.15 decades** (d_lo = 2.7e-10) and the ET edge is the stall edge there. The declared test
   gives LIMIT (S1 = 0.029, M_gap 0.529). The three-decade slope is -0.0054, the next window -0.0043, then +0.0031 and
   +0.0039 above. A rise at half B = 0.175's rate (gam = -0.005) gives a factor 10^(3 x 0.005) = 1.035 over three
   decades and stays under the S1 bar of 0.05, so the test cannot tell it from a plateau. Points below d = 2.7e-10 were
   not read; they would decide.
3. **Below d = 1e-13** the stretch-start law fails and the ET and RC labels interleave (#394). 34 points of the X = 60
   series were read below that floor (19 and 15) and are not in the verdict. They are in `I396-mac/series/`; the
   analysis excludes them (`excluded: floor`). The X = 30, h = 0.01 series exclude 7 (B = 0.175) and 4 (B = 0.2) points
   whose last stretch does not end at dead cells (`excluded: end`).
4. **The Mac was heavily loaded** (load about 21 on 10 CPUs). It changes wall time, not results: the reruns reproduce
   the stored labels and stretch lists and, where tables exist, the crossings bit for bit.
5. **Which stretch**: the verdict is on the *last* trapped stretch. In an RC point the first collapse (x+ ~ 3.6 to 6)
   is a different trapped region, with its own radius. This note does not read it.

## Proposed text (not applied)

`settled_mass_prompt_fate.md`, recommended task 3, replace with: "Done in #396 (`settled_mass_prompt_gap.md`;
*numerical evidence*). Below the ET edge of G at B = 0.175 and 0.2 the Misner–Sharp mass M = r_AH / 2 of the last
trapped stretch rises toward the edge, by 0.06 to 0.14 between the flat part (0.54 to 0.55, d = 1e-7 to 1e-3) and d =
1e-13, in the lowest three decades at both h and at both X (30, 60). A logarithm (0.012 per decade at B = 0.175; 0.015
to 0.020 at B = 0.2) and a power d^-0.009 (d^-0.014) fit equally. It does not tend to a limit by the declared test (S1
= 0.054 to 0.095 against 0.05) and does not fall as a power. M_max >= 0.52 over all reads. The rise goes with the start
of the stretch sliding out, dM / dx+ = 0.0056 to 0.0080 per unit x+."

`settled_mass_b_end.md`, after the #395 update: "*Update from #396* (`settled_mass_prompt_gap.md`; *numerical
evidence*): below the ET edge of G the mass of the last trapped stretch is not a settled mass: it rises toward the edge
(M = 0.61 at d = 1e-13, B = 0.175; 0.69 at B = 0.2; a logarithm and a small negative power fit equally) and is at least
0.52 everywhere. At the stall edge B = 0.155 it reads 0.529 over 6 decades with a slope that cannot be told from zero."

`critical_ghost.md`, under the #382 update: "*Update from #396* (`wormhole_evolution/settled_mass_prompt_gap.md`;
*numerical evidence*): the apparent horizon of the lasting trapped region below the ET edge has r_AH = 1.1 to 1.4 a (M
= 0.52 to 0.69 a) and no mass gap in the sense of a limit: M rises toward the edge (0.012 per decade at B = 0.175 if
logarithmic) over the five decades 1e-13 to 1e-8, in the lowest three decades at both h and at both X. It is the mass
of the last trapped stretch at dead cells, not the settled mass of #41, and is not compared with it."

Paper V: no change until a graph of M against d is wanted; if so, `M_vs_d.svg` of `I396-mac` is the figure (M_max
against d, three B, both h and X, with r_AH = 2 M on the right axis).

## Recommended tasks

1. *(Done in #470 and #481, [`settled_mass_prompt_gap470.md`](settled_mass_prompt_gap470.md),
   [`settled_mass_prompt_x60h005.md`](settled_mass_prompt_x60h005.md): the h comparison holds to d = 1e-13 on X = 60.)* Bisect the h = 0.005 ET edge at B = 0.175 and 0.2 to 1e-14 (as #394 did at h = 0.01) and read the series to d =
   1e-13 at h = 0.005. It removes the one open h comparison below 1.2e-10 and tests the 6.1-decade slope of the stall
   at B = 0.155.
2. Extend B = 0.155 to d = 1e-13 at h = 0.01 (its bracket is 7.8e-11 wide: bisect it to 1e-14 first, with #395's
   driver). The declared test then decides LIMIT or LOG there.
3. Read M of the *first* trapped stretch of the RC points against d. It has x+ ~ 3.6 to 6 and its own radius. It would
   show whether the first collapse's mass is d independent.
4. Test dM / dx+ = 0.0056 to 0.0080 on a third family member (D = 4, B = 0.16, 0.19), to separate a property of G from
   the shape of its stretch law.
5. A third h (0.0025) at B = 0.175 for d >= 1e-8: whether the lowest-decade slope is the same.

## Commands (from the repository root; the Mac venv)

```
cd notes/wormhole_evolution
PY=~/Source/negative-mass/.venv/bin/python
$PY settled_mass_prompt_gap.py planted
$PY settled_mass_prompt_gap.py read --raw=../../../negative-mass-raw/I396-mac --B=0.175 --h=0.01 --X=30 --limit=60     # a series, resumable
$PY settled_mass_prompt_gap.py analyze --raw=../../../negative-mass-raw/I396-mac --out=../../../negative-mass-raw/I396-mac
$PY settled_mass_prompt_gap_table.py ../../../negative-mass-raw/I396-mac/analysis_real.json > settled_mass_prompt_gap_table_output.txt
$PY ../../../negative-mass-raw/I396-mac/graph_gap.py ../../../negative-mass-raw/I396-mac/analysis_real.json ../../../negative-mass-raw/I396-mac
```

`PY` is the Mac venv (numpy); the system `python3` has none. Mutations: `--mutate=NAME` on `planted`,
`analyze` or `read` (README).
