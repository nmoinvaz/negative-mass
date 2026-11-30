# G's last-trapped-stretch mass at h = 0.005 on X = 60 (#481)

Script `settled_mass_prompt_x60h005.py` (new; it imports #394's `settled_mass_prompt_x60.py` and #396's
`settled_mass_prompt_gap.py` unchanged), output of record `settled_mass_prompt_x60h005_output.txt` (analysis, exit 0),
`settled_mass_prompt_x60h005_detail_output.txt` (report, no bar). Runs on dh610-fedora (i7-12700), raw `I481-dh610`
(eb03b612), code branch `wip/i481-x60-h005` (the analysis ran at 426aad6; `detail` is the only later addition). Two lanes (B
= 0.175 and 0.2), 2 h 47 m, 22.3 GB per X = 60 point (N = 12000). Criteria, bars and mutations were written in the raw
README before any series record. Status: *numerical evidence*.

**At h = 0.005 the X = 60 square reads G's last trapped stretch down to d = 1.0e-13 at B = 0.175 and 0.2, and #396's test
gives LOG at both (S1 0.055 and 0.081 against the LIMIT bar 0.05; M rises toward the edge, κ₆ = −0.0055 and −0.0087 per unit
ln d), with M_gap 0.6006 and 0.6723. On the common window d ≥ 1.0e-13 the h = 0.01 series of #396 and this h = 0.005 series
have the same outcome and the same M_gap to 1e-4 and 1.3e-3 (relative). No row is cut by `end`: the X = 30 square stopped
the same series at 6.9e-13 and 2.2e-11 (#470). Every gated check passes (exit 0); four supplementary checks fail: K9
(roundoff-scale interleave at the edge) and G6H at both B (X = 30 rows stored by other machines).**

## Result

Source: `settled_mass_prompt_x60h005_output.txt`, lines 70 to 81 (the declared test on M_max; last three decades d ≤ 1e3
d_lo, six decades d ≤ 1e6 d_lo; κ₆ is the slope of M = c + κ ln d over the six decades, rrel6 the relative rms of that fit).

| series | n | d_lo | S1 | M_gap | γ₆ | κ₆ | rrel6 | outcome |
|---|---|---|---|---|---|---|---|---|
| X60 B 0.175 h 0.01 (#396) | 56 | 1.00e-13 | 0.054 | 0.6007 | −0.0094 | −0.0054 | 0.0010 | LOG |
| **X60 B 0.175 h 0.005** | 52 | 1.00e-13 | 0.055 | 0.6006 | −0.0095 | −0.0055 | 0.0020 | **LOG** |
| X30 B 0.175 h 0.005 (#470) | 56 | 7.52e-13 | 0.057 | 0.5821 | −0.0091 | −0.0051 | 0.0017 | LOG |
| X60 B 0.2 h 0.01 (#396) | 53 | 1.00e-13 | 0.086 | 0.6714 | −0.0137 | −0.0087 | 0.0007 | LOG |
| **X60 B 0.2 h 0.005** | 54 | 1.00e-13 | 0.081 | 0.6723 | −0.0137 | −0.0087 | 0.0014 | **LOG** |
| X30 B 0.2 h 0.005 (#470) | 41 | 2.15e-11 | 0.084 | 0.6159 | −0.0106 | −0.0062 | 0.0145 | LOG |

The X = 30 d_lo is measured from this machine's edge (7.52e-13; #470 gives 6.86e-13 from I470-win's, see "The edge at
1e-14"). The bars (#396's): LIMIT needs S1 ≤ 0.05 and M_gap ≥ 0.05; POWER needs γ₆ ≥ 0.007 (γ₆ is negative: M rises); LOG
needs rrel6 ≤ 0.03. At B = 0.175 S1 is 8 % (h = 0.01) and 10 % (h = 0.005) above the LIMIT bar; the verdict depends on that declared bar, not on
a gap in the data. M_gap is the mean of M_max over the last three decades and moves with the window: extending the h = 0.005
series from 7.5e-13 and 2.2e-11 to 1.0e-13 raises it from 0.5821 to 0.6006 and from 0.6159 to 0.6723. M_max at d = 1.0e-13
is 0.6115 (B = 0.175) and 0.6877 (B = 0.2) at h = 0.005, against 0.6112 and 0.6910 at h = 0.01
(`logs/graph_x60h005_20261130T010313.log` in the raw folder).

Graphs (raw folder, `graph_x60h005.py`): `M_vs_d_x60_h.svg` (M_max against d, both h, both B) and `dM_vs_d_x60_h.svg` (h =
0.005 minus h = 0.01). Rendered here in light mode only; dark mode is the vendored `data_graphs.py`'s swap and was not
rendered.

## Acceptance

| criterion | verdict | numbers |
|---|---|---|
| #396's test with its bars on X60 B 0.175 and 0.2 at h = 0.005 | LOG at both | S1 0.055, 0.081; γ₆ −0.0095, −0.0137; rrel6 0.0020, 0.0014 |
| series reaches d = 1e-13 (D1, bar d_lo ≤ 2e-13; the issue asks 1e-13) | met | d_lo 1.00e-13 at both; 52 and 54 included, 6 and 6 cut by d_floor, 0 by `end` |
| G3 coverage (six decades, ≥ 2 points each) | met | span 10.99 and 10.98 decades; per decade [11, 2, 2, 2, 2, 2] at both |
| G5X against #396's X = 60 h = 0.01 series, common window | met | outcomes LOG, LOG; M_gap 0.6007 / 0.6006 and 0.6714 / 0.6723 (relative 1e-4, 1.3e-3); windows 1.00 apart |
| a pilot of one point first, stop condition 3 h | done | 62.7 s (ET), peak 22.84 GB (21.8 GiB); the stop was not near |
| two points at once at most, none below 25 GB available | followed | the guard checks 25 GB available before each start; MemAvailable still fell to 4.99 GB once (see Memory) |
| #396's checks (G0, G1, G3, G5, G6, G7) and #394's gated checks on the new records | pass | 91 pass lines, 0 gated fail; K6 exact on 89 and 91 re-reads |
| every check fires under its mutation on the real data | met, with exceptions | 13 analysis mutations fire; exceptions in "Checks that failed or disagree" |

## The h comparison, by decade

Source: output lines 131 to 161 (supplementary, no bar). Median of M_max in each decade of d, h = 0.005 minus h = 0.01 (n in
the output):

| decade of d | B = 0.175 | B = 0.2 |
|---|---|---|
| 1e-13 | −0.0011 | −0.0006 |
| 1e-12 | −0.0003 | +0.0044 |
| 1e-11 | +0.0016 | +0.0006 |
| 1e-10 | −0.0004 | −0.0005 |
| 1e-9 | +0.0012 | −0.0064 |
| 1e-8 | −0.0024 | −0.0052 |
| 1e-7 | −0.0015 | −0.0028 |
| 1e-6 | −0.0152 | −0.0005 |
| 1e-5 to 1e-3 | ≤ 0.0001 | ≤ 0.0001 |

The −0.0152 is the RC | LTd flip, not an h difference. M_max steps from 0.5263 to 0.5415 at d = 4.47e-6 (B = 0.175) and from
0.5404 to 0.5558 at 1.65e-5 (B = 0.2), at the same d at both h (`detail` output, "step of M_max"); #396's caveat 1 states it
for X = 30. The decade median and the interpolation of `dM_vs_d_x60_h.svg` both span it. Both flips lie above the six-decade
window of every test. The G5X difference is a spread over two grids, not an error bar on h → 0: with two h there is no
extrapolation.

## What stopped the X = 30 square and what stops this series

At X = 30 the last trapped stretch of the points nearest the edge ends past x+ = 29 and `end` cuts them (#470: 3 and 5
rows). At X = 60 it ends at dead cells: 0 rows are cut by `end`. The d_floor = 1e-13 of #396 cuts 6 and 6 rows that were
read (`detail`):

| B | d of the rows below the floor | M_max |
|---|---|---|
| 0.175 | 1.83e-14, 3.16e-14, 4.22e-14, 4.77e-14, 5.62e-14, 7.50e-14 | 0.6208, 0.6147, 0.6140, 0.6146, 0.6119, 0.6111 |
| 0.2 | 2.37e-14, 3.16e-14, 4.22e-14, 5.47e-14, 5.62e-14, 7.50e-14 | 0.6933, 0.6898, 0.6995, 0.6948, 0.6890, 0.6871 |

They are 2.4 to 10 bracket widths (7.3e-15, 9.9e-15) from the edge. At B = 0.175 M_max is higher at the smallest d (0.6208
at 1.83e-14 against 0.6111 at 7.50e-14) and not strictly monotone; at B = 0.2 it scatters by 0.01. Not part of any test; the
floor stays at 1e-13.

## The edge at 1e-14 depends on the machine

The edge of ET at h = 0.005 is a bracket of width 7.3e-15 (B = 0.175) and 9.9e-15 (B = 0.2) on this machine (`fine30`, then
X = 60 shows the same bracket: SH0, shift 0.000, unresolved). I470-win's X = 30 bracket of the same grid differs:

| B | this machine's midpoint minus I470-win's | in bracket widths |
|---|---|---|
| 0.175 | +6.599e-14 | 9 |
| 0.2 | −9.936e-15 | 1 |

At the pilot (B = 0.2) two of four stored I470-win bracket ends did not reproduce here, in opposite directions (raw README,
amendment 1). `xm` (report) compares this machine's X = 30 re-read of 89 and 91 of I382's A with the stored rows (I382 and
I470-win): 9 of 84 and 10 of 90 common A differ in label or stretch list, out to d = 1.1e-9 and 3.3e-9; G1 reruns the stored
X = 30 series rows here and finds 0 of 9 and 0 of 8 crossings bit equal. The X = 60 and X = 30 reads on this machine agree
exactly (K6: 89 of 89 and 91 of 91 stretch lists). So the X = 30 input was rebuilt on this machine (amendment 1, declared
before any series record), and the stored rows of other machines enter only G6H, G7H and the X = 30 rows of the table above.
Those X = 30 series still give #470's verdicts and M_gap to four digits (0.5821, 0.6159) although d is now measured from
this machine's edge.

## Checks that failed or disagree

- **K9 (supplementary) fails at both B**, as at h = 0.01 (#394). ET records lie below the first not-ET record at d = 1.8e-15
  to 2.4e-14 (B = 0.175: lad_06, 14, 15; within 3.2 bracket widths) and 4.2e-16 to 1.0e-14 (B = 0.2: lad_01, 02, 04, 05, 10,
  12; within 1.0). Roundoff scale, below d_floor, in no series. The edge's error bar is a bracket width, not a rigorous
  enclosure (the predicate is not monotone below about 1e-14).
- **G6H (supplementary) fails at both B**: 17 of 40 and 21 of 39 common A equal to 1e-12 (x+ and M_start of the last
  stretch). Every differing row has an X = 30 side made by another machine (I382, I470-win). The relative difference of
  M_start falls with d: at most 2.3e-4 in the 1e-12 decade, 2.7e-8 at 1e-8, 9.9e-10 at 1e-6, 6.9e-11 at 1e-5, about 1e-12
  from 1e-4. The same-machine control K6 passes. That another machine's roundoff is the cause is consistent with the section
  above and not tested: no X = 30 series was read here (task 1). G6H's own mutation (`x60_shift`) cannot show it fires: G6H
  fails without it. #396's gated G6 fires under it (both B).
- **`shift_sign` does not fire SH0** on the real data (the shift is 0; it fired at h = 0.02). **`hx_shift` does not fire
  G5X396** (the raw README's table listed it; #396's G5 asks only the same outcome for LOG, which holds). **`drop_dec` does
  not fire G7H** on the real data (it did at h = 0.02).
- **`rm_sign` on the read** (#381's reader, B = 0.2, 5 real X = 60 points): the three deepest RC points keep label RC with
  stretch lists unequal to the stored (0 of 3); the two LTd points (d = 1.65e-5, 7.1e-4) read U. G1 gates on labels, so it
  fires on LTd and not on the RC rows.
- **Path mistake**: the first `rm_sign` call used a relative `--raw` and wrote
  `notes/wormhole_evolution/I481-dh610/mut_rm_sign/` in the code worktree (untracked, never committed); it was moved into
  the raw folder. The real series were not touched (58 and 60 rows, none mutated).
- **The 28 GB `control` run of #394 was not run** (K6 is its h = 0.005 stand-in on one machine, as declared).
- **Memory.** MemAvailable fell to 4.99 GB at 00:20:43 (22 of 347 samples under 25 GB, one under 10 GB; swap peaked at 4.3
  GB). The two lanes' X = 60 points peaked at 22.35 GB each beside choptuik-large-d's `form_s.py` (19.3 GB RSS at 00:21).
  The guard checks MemAvailable when a point starts and cannot see a running point's growth to its peak. No OOM event in the
  kernel log; nothing was stopped. Claude Code ended my first background waiter for low memory; the lanes, separate units,
  kept running.

## What it changes

#396's "the one open h comparison below 1.2e-10" and #470's "reading h = 0.005 below that needs X = 60" are closed: at h =
0.005 the rise of M toward the edge is read to d = 1.0e-13 on X = 60 at both B, and it is the h = 0.01 curve (M_gap to 1e-4
and 1.3e-3, κ₆ to 1e-4). The X = 30 window's M_gap at h = 0.005 (0.5821, 0.6159) was low by 0.019 and 0.056 because LOG has
no plateau: M_gap is a window quantity here. B = 0.155 is not touched: its LIMIT remains a statement about the declared bar
(#470).

## Proposed text (not applied)

`settled_mass_prompt_gap470.md`, "What it changes", replace "Reading h = 0.005 below that needs X = 60 at h = 0.005, about
22 GB per point, a dh610-sized job." with: "Done in #481 (`settled_mass_prompt_x60h005.md`; *numerical evidence*): X = 60 at
h = 0.005 reads the series to d = 1.0e-13 at both B, LOG at both (S1 0.055, 0.081), and its M_gap (0.6006, 0.6723) equals
the h = 0.01 series' to 1e-4 and 1.3e-3 over the common window."

`settled_mass_prompt_gap.md`, recommended task 1, replace "*(Done in #470, ...)*" with "*(Done in #470 and #481,
`settled_mass_prompt_gap470.md`, `settled_mass_prompt_x60h005.md`: the h comparison holds to d = 1e-13 on X = 60.)*" and, in
the answer's list of where the rise is seen, add "and at h = 0.005 on X = 60 to d = 1e-13 (#481)".

`critical_ghost.md`, under the #396 update: "*Update from #481* (`wormhole_evolution/settled_mass_prompt_x60h005.md`;
*numerical evidence*): the rise of the last trapped stretch's mass toward the ET edge is read at h = 0.005 on X = 60 down to
d = 1e-13 (M = 0.61 at B = 0.175, 0.69 at B = 0.2), logarithmic by the declared test, and agrees with h = 0.01 there. The
edge at the 1e-14 level depends on the machine (6.6e-14 between two machines at B = 0.175)."

## Recommended tasks

1. Read the X = 30 series on dh610 with `gap read --X=30` from `x30root`'s points (about 100 rows per B at ~20 s, 5 GB each)
   and rerun G6H on it: it decides whether G6H's failure is cross-machine roundoff.
2. Bisect the ET edge at h = 0.005 on a third machine (the Mac) and compare the three brackets at B = 0.175 and 0.2: the
   machine dependence of the edge at 1e-14 is a spread of at least 6.6e-14 here.
3. The 28 GB `control` of #394 at h = 0.005 (X = 60 against X = 30 bit for bit, K1 to K5; one process, 28 GB).
4. The d = 1e-13 floor cuts 6 rows per B that were read to 1.8e-14; a lower floor needs an edge known below 1e-14, which K9
   says the predicate does not give at this h. The h = 0.0025 edge (#397, #411) is the way to a smaller d.
5. A memory guard that reserves a running point's expected peak, for two lanes beside a large neighbor.

## Commands

From `notes/wormhole_evolution`, with `negative-mass-raw` cloned beside this repository (the lanes' commands are
`run_lane.sh` in `I481-dh610`):

```
python3 settled_mass_prompt_x60h005.py analyze --raw=I481-dh610 --i382=$HOME/Source/negative-mass-raw/I481-dh610/x30root --out=$(mktemp -d)
python3 settled_mass_prompt_x60h005.py detail
python3 settled_mass_prompt_x60h005.py planted
python3 settled_mass_prompt_x60h005.py analyze --raw=I481-dh610 --i382=$HOME/Source/negative-mass-raw/I481-dh610/x30root --out=$(mktemp -d) --mutate=hx_shift   # exit 1: G5X fails
```
