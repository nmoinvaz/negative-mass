# G's ET edge on a taller square, X = 60, at B = 0.175 and 0.2 (#394)

Script: `settled_mass_prompt_x60.py` (imports #381's `settled_mass_prompt_late.py` and #382's
`settled_mass_prompt_fate.py`, read only). Output: `settled_mass_prompt_x60_output.txt` (the header names the code
commit). Raw: [negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I394-mac/` (README with every check,
bar and mutation written before the X = 60 records; points, bisections, controls, planted records, logs; `graph_x60.py`,
`labels_x30_x60.svg`, `start_vs_dist.svg`). Status word throughout: *numerical evidence*, family G (D = 4), the square
[0, 60]², h = 0.01 only, `rcut` = 0.05. Every number below is in the output file. No novelty claim is made.

**Answer.** Doubling the square does not move the ET edge beyond the declared 1e-10 bracket at either B, and no ET point
on X = 60 shows a trapped stretch after x⁺ = 30. The frozen #382 log law fails out of sample (K10, both B): its
residuals reach 0.4 (B = 0.175) and 0.9 (B = 0.2) in x⁺ by a distance of 1e-13, 5 and 17 times the declared bar, and 1.3
to 4.6 below 1e-15, where the starts stay at 26 to 34 instead of diverging. Within 1e-14 of the edge the ET and RC
labels interleave at roundoff scale (K9), so the edge there is a set of A values, not a point.

## Method

#381's reader on x⁺ = x⁻ = 60 (N = 6000, h = 0.01) through the same `dn.evolve`, plus #382's LTd label. A node of the
row sweep depends only on lower-index nodes, so the [0, 30]² corner of an X = 60 run is the X = 30 run. The reader's
stretches on x⁺, x⁻ ≤ 30 are then compared with #382's stored ones (K1–K6). Inputs, read only: #382's 77 stored points
per B, its two bisection brackets (`bisend_dn_et_in`, `bisend_dn_et_out`), its fit rows. The log law (c, s) per B is
frozen from #382's stored RC rows with dist ≥ 1.5e-10 (`law_frozen.json`, LAW0 recomputes it) before any X = 60 record.
One X = 60 process at a time: 6.9 to 7.8 GB and 5 to 17 s per point (`/usr/bin/time -l`). h = 0.005 on X = 60 needs
about 28 GB per point and was not run.

What each error bar is:

| quantity | its error bar | what it is |
|---|---|---|
| edge, declared | 6.007e-11 (B = 0.175), 8.139e-11 (B = 0.2) | bracket width of #382's bisection, kept because X = 60 reads ET and RC at the two ends |
| edge, fine (post hoc) | 5.55e-17, 8.33e-17 | bracket width after 20 more runs: 8 and 6 ulps of A. Not a threshold, see K9 |
| K10 bar | 0.0714, 0.0527 (3 × rms of #382's fit) | declared spread of the fit's reads about the line, not an error of s |
| s, c | none | the fit has 5 (B = 0.175) and 10 (B = 0.2) rows over 4 to 6 e-folds |
| residual scatter at dist < 1e-15 | 1 to 4 in x⁺ | spread of a roundoff-scale set. Cause open |

## Results

Checks: 70 in `analyze` (60 pass, 10 fail), exit 1. The gated failures are K10 at both B. The other eight failures (K9
×2, K10lit, K10b ×2, K10o ×2, SH at B = 0.175) are supplementary and are reported below, with no bar changed.

**Step 1, the control.** For the four stored bracket ends (both B, ET end and RC end) the X = 60 run restricted to [0,
30]² equals the X = 30 run at the same A and h **bit for bit**: max |ΔG| = 0.0, the same ray tables, dead masks (923 939
and 885 897 dead nodes at the RC ends, 0 at the ET ends), crossing tables restricted to x⁺, x⁻ ≤ 29.99 and the first
3000 throat rows. The reason is that the sweep reads only lower-index nodes and uses the same operations in the same
order. The X = 30 rerun equals #382's stored tables bit for bit (K4b), so the reader's output on x⁺, x⁻ ≤ 30 equals
#382's stored point. K1–K5, K4b and K3b all pass.

**Step 2, re-reads.** All 77 stored points per B were re-read on X = 60. The restricted stretches equal the stored X =
30 stretches (K6 passes), and every stored label equals its X = 30 label. Tier 1 holds 3 ET, 3 RC and 1 LTd per B (K13
passes). On the post hoc X = 30 fine points (20 per B) the labels change at two A, both at B = 0.2 and within 5.3e-15 of
the edge:

| B = 0.2, A | dist from the X = 60 edge | X = 30 | X = 60 | second stretch on X = 60 |
|---|---|---|---|---|
| 0.06763193314570046 | −5.3e-15 | U (start 29.99) | RC | |
| 0.06763193314570543 | −3.5e-16 | ET | RC | start 31.18, `dead` |

Compared at the same A over the stored and fine X = 30 rows: B = 0.175, 97 compared, 0 differ. B = 0.2, 91 compared, 2
differ.

**Step 3, the edge.** The declared X = 60 bracket equals the X = 30 one (the ends read ET | RC on X = 60, 0 new runs),
so the shift is 0 within the widths. Post hoc, 20 more X = 60 runs and 20 more X = 30 runs per B bracket the edge to
1e-16:

| | B = 0.175 | B = 0.2 |
|---|---|---|
| X = 60 fine bracket | [0.050137868141935535, 0.05013786814193559] | [0.06763193314570573, 0.06763193314570581] |
| width | 5.55e-17 | 8.33e-17 |
| X = 30 fine bracket | the same | [0.06763193314570076, 0.06763193314570085], ends ET \| U |
| shift X = 30 → X = 60 (midpoints) | 0 | +4.968e-15 (resolved) |
| shift predicted by the frozen law | 4.27e-16 | 9.31e-15 |
| A/p*ₕ at the X = 60 edge | 0.994899960 | 0.990582685 |

The edge at B = 0.2 moves up by 5.0e-15, 0.53 of the law's prediction (SH passes at B = 0.2, within the declared factor
4). At B = 0.175 it does not move and the law's 4.3e-16 is 7 ulps below the resolution (SH fails there). Against the
declared bracket widths the shifts are 0 and 6e-5 of a width: nil.

**Step 4, the log law out of sample (K10).** Frozen, per B (h = 0.01): start = c + s ln(dist), dist = edge − A.

| | B = 0.175 | B = 0.2 |
|---|---|---|
| s, c | −0.9430, −3.3729 | −1.0324, −3.3556 |
| rms of #382's fit | 0.0238 | 0.0176 |
| bar, 3 × rms (declared) | 0.0714 | 0.0527 |
| origin | X = 60 fine edge (measured) | X = 60 fine edge (measured) |
| gate: new RC records with start > 27 and dist ≥ 7.3e-16 (1.6e-15) | 3 | 18 |
| max residual in the gate | 4.57 | 2.04 |
| K10 | **fails** | **fails** |

The origin was fixed in development (before any X = 60 record) to the measured fine edge, because #382's edge is 2e-11
away in A at B = 0.175 and reading dist from it measures the bracket's width. The literal reading, K10lit, is kept: max
residual 13.95 at B = 0.175 (8 records, all at dist 2.09e-11).

The residuals of the new X = 60 RC records by decade of dist, in x⁺ (a descriptive table, not the gate):

| dist | B = 0.175 mean (min to max), n | B = 0.2 mean (min to max), n |
|---|---|---|
| 1e-12 | −0.139, 1 | +0.379 (+0.319 to +0.438), 2 |
| 1e-13 | −0.118 (−0.388 to +0.053), 12 | +0.613 (+0.447 to +0.881), 10 |
| 1e-14 | +0.064 (−0.316 to +0.320), 8 | +0.753 (+0.245 to +1.741), 9 |
| 1e-15 | −0.903 (−1.356 to +0.099), 5 | +0.537 (−0.761 to +2.043), 4 |
| 1e-16 | −1.509 (−3.069 to +4.572), 6 | −1.444 (−2.216 to −0.672), 2 |
| < 1e-16 | −2.832, 2 (starts 29.05 to 29.33) | −1.475, 1 (start 34.11) |

The law is a fit of 4 to 6 e-folds at dist ≥ 1.5e-10. Over the next four e-folds (1e-11 to 1e-14) the mean residual is
within 0.14 (B = 0.175, 2 bars) and 0.75 (B = 0.2, 14 bars), and single residuals reach 0.39 and 1.74. The bar is
exceeded before the gate's start > 27 range is reached. At B = 0.2 the residual drifts up by 0.2 to 0.9 (a post hoc
refit over 1e-14 ≤ dist ≤ 1e-11 gives s = −1.002 and −1.119, rms 0.16 and 0.27, n = 21 each, against the frozen −0.943
and −1.032). Below 1e-15 the starts do not follow the law: they stay between 26 and 34 and scatter by 1 to 4. A's ulp is
6.9e-18 at B = 0.175 and 1.4e-17 at B = 0.2, so dist = 1e-16 spans 15 and 7 ulps, and one ulp of A moves the law's start
by 0.07 to 0.14. That is far below the scatter, so the scatter would have to come from roundoff inside the sweep,
amplified by the same growing mode. This is a *conjecture*, untested here (task 2).

**K9, monotonicity (supplementary, fails at both B).** ET labels appear below the first RC. B = 0.175: ET at five ladder
points, dist 1.8e-15 to 1.3e-14 below the fine edge. B = 0.2: ET at eight ladder points, dist 4.2e-16 to 3.2e-15, and RC
again from 4.2e-15. The fine edge is the highest-A transition the bisection found. The predicate is not monotone below
about 1e-14, so a smaller bracket would not be a better edge.

**Step 5, ends.** End causes on X = 60 (counts of records):

| B | ET | RC | LTd | U |
|---|---|---|---|---|
| 0.175 | `top` (48) | `dead` (48) | `dead` (29) | none |
| 0.2 | `top` (51) | `dead` (50) | `dead` (24) | 1, `top` (f = 1.03, a U on both X) |

Zero ET records on X = 60 have a trapped stretch ending after x⁺ = 30. An ET record has only the first stretch (x⁺ =
3.64 to 6.67 at B = 0.175 and 3.65 to 6.25 at B = 0.2) and r₋ > 0 at its last crossing. The second stretch of an RC
record starts up to 33.77 (B = 0.175) and 34.11 (B = 0.2) and ends `dead` at the singularity, so a trapped stretch that
starts beyond x⁺ = 30 is an RC record on X = 60 (#382's limit 4). LTd keeps one stretch to the dead cells (x⁺ = 13.8 at
B = 0.175 for the nearest LTd read).

**Step 6, graph.** `labels_x30_x60.svg` (labels against A/p*ₕ, X = 30 and X = 60, both edges) and `start_vs_dist.svg`
(the law and its residuals), script `graph_x60.py`, stdout in `settled_mass_prompt_x60_output.txt`. Both were opened in
Safari and their QuickLook dark-mode renders were inspected panel by panel. Light mode was not inspected. 20 ET points
per B at A/p*ₕ > 1.1 are not drawn in the top row (the footnote says so).

**Mutations.** Declared in the raw README with their effects measured in development (h = 0.02 stand-in). On the real
records the analysis-side mutations fire as follows (`--groups=logic,law,shift,reads,bisect`, 33 checks, K10 fails
unmutated):

| `--mutate=` | additional failures |
|---|---|
| none | none |
| `fate_swap` | PX5 |
| `edge_flip`, `bracket_swap` | PX2a, PX2b |
| `shift_sign` | PX2a |
| `law_s` | PX4, PX4b |
| `es_lin` | LAW0, PX4 |
| `store_xless` | none: it acts in the `reads` command (K12), which prints only when it fails |

`x_as_30`, `A_shift`, `ray_noise`, `filter_off`, `filter_i_only`, `throat_full` and `family_B` act in the commands that
run the evolutions and were measured in development only. A development measurement is not a record. The effects at h =
0.01 were not rerun.

## What it changes

- #382's prediction that a taller square moves the edge "by about exp(−ΔX/|s|) in distance, below the bracket width"
  holds at the bracket width (shift 0 within 6e-11 and 8e-11) and at the 1e-16 resolution (0 and +5e-15 against 4e-16
  and 9e-15).
- #382's log law is a fit to dist ≥ 1.5e-10. It extrapolates to about 0.4 (B = 0.175) and 0.9 (B = 0.2) in x⁺ down to
  1e-13, and not to the last 1e-14.
- #382's LTd, RC and edge statements on X = 30 stand on X = 60 at every stored and ladder point except two at B = 0.2
  within 5.3e-15 of the edge.
- The edge is a set of A values at roundoff scale, 1.3e-14 wide at B = 0.175 and 3.2e-15 wide at B = 0.2 in this run.
  "The ET edge" is a statement to the declared bracket (1e-10), and to about 1e-14 as a position with the interleave
  below it.

## Proposed text (not applied)

`settled_mass_prompt_fate.md`, after its "Reading, a *conjecture*" paragraph:

> *Update from #394* (`settled_mass_prompt_x60.md`; *numerical evidence*): on X = 60 at h = 0.01 the edge is the same to
> the 1e-10 bracket at both B (shift 0), and to 1e-16 it moves by 0 (B = 0.175) and +5.0e-15 (B = 0.2), against the log
> law's 4.3e-16 and 9.3e-15. The law's prediction of the second stretch's start fails (K10, max residual 4.6 and 2.0
> against bars of 0.071 and 0.053), and below 1e-15 the starts stay at 26 to 34. The ET and RC labels interleave within
> 1.3e-14 of the edge.

`settled_mass_prompt_fate.md`, limit 4, append:

> *Update from #394*: on X = 60 the nearest RC reads start their second stretch at x⁺ = 22 to 34 and end `dead`. LTd, RC
> and the edge hold on X = 60 at every stored point; two fine points within 5.3e-15 of the edge at B = 0.2 change label
> from U or ET to RC.

`settled_mass_b_end.md`, after the "*Update from #382*" paragraph:

> *Update from #394* (`settled_mass_prompt_x60.md`; *numerical evidence*): the ET edge of G at B = 0.175 and 0.2 is
> unchanged by doubling the square (X = 60, h = 0.01) to 1e-10 in A, and no ET point shows a trapped stretch after x⁺ =
> 30.

`critical_ghost.md`, after the "*Update from #382*" paragraph of the same item:

> *Update from #394* (`wormhole_evolution/settled_mass_prompt_x60.md`; *numerical evidence*): on X = 60 at h = 0.01 the
> edge does not move beyond the 1e-10 bracket, and the log law of the second stretch's start extrapolates to 0.4 to 0.9
> in x⁺ down to a distance of 1e-13 and fails below 1e-15 (starts stay at 26 to 34), where the ET and RC labels
> interleave.

Paper V (`paper/5-ellis-threshold/main.tex`), after the sentence that carries #382's numbers: no change. The sentence is
a statement on $X=30$ and the result agrees with it to 1e-10. If it is widened, add "(also on $X=60$, $h=0.01$)".

## Discrepancies and limits

1. K10 fails at both B, as a gate and in all three supplementary readings (K10lit, K10b, K10o). The bar was not changed.
2. SH fails at B = 0.175: the shift is 0 (width 5.6e-17) and the law predicts 4.3e-16, which the bracket resolves (7.7
   widths). It passes at B = 0.2 (ratio 0.53).
3. K9 fails at both B: the labels are not monotone in A within 1.3e-14 (B = 0.175) and 3.2e-15 (B = 0.2) of the fine
   edge.
4. The X = 30 fine bracket at B = 0.2 ends ET | U, not ET | RC. The U (start 29.99, the last grid cell) reads RC on X =
   60.
5. K12 prints only when it fails. The 70 checks do not include it, K7 (all 125 and 126 records carry X = 60 and N =
   6000) covers it.
6. One h only. h = 0.005 on X = 60 needs about 28 GB per point and does not run on this Mac. No convergence claim.
7. The fine brackets, the ladder, the fine X = 30 points and the post hoc slopes were added before and after the
   declared records as the README says; the declared bracket is the one the gate used for the shift. The fine edge is
   the K10 origin, fixed in development before any record.
8. The first launch of the b0.2 RC control passed the wrong stored directory (`rc` for `out`); it was stopped (exit 143,
   own PID), the logs were kept as `ctl_b0.2_rc_aborted_wrong_stored.*`, and a guard on the argument was added before
   the rerun.
9. `rcut` = 0.05 and the reader's cuts were not varied. The SVGs were inspected in dark mode only.
10. An error bar on the edge is a bracket width. Neither bracket is a rigorous enclosure of a threshold: the predicate
    is not monotone at the fine scale (K9).

## Recommended tasks

1. **h = 0.005 on X = 60, larger machine.** Run the control, the re-reads and the declared bisection of this note on a
   machine with at least 32 GB free per point (about 28 GB at h = 0.005). Why: h = 0.005 is the other half of #382's two
   h. Accept: the X = 60 run restricted to [0, 30]² equals the X = 30 run bit for bit; the edge shift is within the
   1e-10 bracket; the re-read labels equal #382's at h = 0.005. Depends on a machine only.
2. **The roundoff floor of the second stretch's start.** At the fine edge, perturb one data cell by one ulp (not A) and
   read the spread of the start at fixed dist = 1e-13, 1e-14, 1e-15. Why: K10 fails where the scatter is 1 to 4, and the
   cause is open. Accept: the spread at 1e-13 is at most 0.3 (the law's residual there) and at 1e-15 is at least 1;
   either a failure of the first or the second shows the scatter is not roundoff. Depends on nothing.
3. **The same edge in a higher-precision sweep.** Rerun the B = 0.2 ladder at dist 4e-16 to 3e-15 with a double-double
   or float128 row sweep, if one can be built for `dn`. Why: it separates a roundoff interleave from a physical fine
   structure. Accept: the ET labels inside the RC window (K9) disappear if the interleave is roundoff, and persist if
   not. Depends on a higher-precision `dn.evolve`, which is not in the repository.
