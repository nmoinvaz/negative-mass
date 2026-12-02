# #517: s1 restarted at alpha_0 = 1.0550 and followed to 1.0175, short of the dilute star

Status words as in AGENTS.md. Everything below is **numerical evidence**; the determinant D is #6's `polar_solver`, shared with #6, #366, #502, #505 and #512.
Output of record: `compact_polar_restart517_output.txt` (commands at its top). Graph: `compact_polar_restart517.svg`.
Raw: `negative-mass-raw/I517-rpi5` (commit c3138e1e; its README holds every declaration, written before the run it covers, and a "Results and deviations" section).

## Answer

The scan-and-fit from the quadratic predictor finds a root at alpha_0 = 1.0550 inside #512's `ln2` box: s = +1.6750e-04 + 0.089714521i, F7 spread over the 8 variants 6.88e-10.
It is taken as the continued s1 (the predictor's start error is 3.39e-05). A count does not identify a zero, so this identification rests on the track. The restart follows s1 to
**alpha_0 = 1.0175**, s = +2.3144e-04 + 0.253684i: 10 accepted stars after the anchor at 1.0575, each with a CB box counting +1 and a spread of at most 1.21e-09 (bar 1e-08).
Re s rises from 1.6558e-04 to 2.3144e-04, Im s from 0.0862 to 0.2537. s1 is growing at every star.

The next star, 1.0125, is **given up at the 7200 s limit** with no secant evaluation. The dilute star (alpha_c = 1.0095759485) is not reached, so F4 and F5 fail.

Reconciliation with #5's count of 0. Accepted Im s1 crosses 0.23, the top edge of #5's boxes, at alpha_0 = 1.0196 (linear interpolation between 1.0200 and 1.0175).
Below that star s1 lies above both boxes. #5's boxes count 0 at the dilute star again (#5's commands and this star), so the count is not in conflict with s1 above 0.23.
It is not confirmed either: s1 is not tracked to the dilute star, and the quadratic predictor gives Im s1 = 0.377 there against 1 - w = 0.2397, an extrapolation past the
branch point of the method. #512's straight-line extrapolation (Im 0.13 to 0.19, inside `n1_l2`) is not supported: Im s1 is already 0.2537 at 1.0175.

The box sweep at 1.0175 (Re -1e-2 to 0.1, Im 0.01 to 0.23) counts +1 in `ALL`, all in tile `t02` (Re -1e-2 to -1e-3, Im 0.12 to 0.23). That zero is not s1
(s1 has Im 0.254 and lies outside the region) and is not identified.

## What ran

Exit codes are the queue's `done/*.rc`; a nonzero code of a control is the declared outcome.

| what | result | rc | wall |
|---|---|---|---|
| planted P11 (restart, predictor, scan, secant, step rule, window, exact end), development | 12 of 12 | 0 | |
| RS: scan-and-fit from s1 +- (2e-6 + 1e-3i) at 1.0575 and 1.08, development | 12 of 12 after the NP-fit amendment (round 1 failed it) | 0, 1 | |
| step-1 boxes `PC_a1.0800`, `A_a1.0550`, `A_a1.0800` (3), `step1` | 4 of 4; counts 1, 1, 1 | 0 | 5.0 to 5.1 min each |
| their `misplant` and `reverse` controls | 6, fire as declared | 1 | under 1 min |
| `track_s1`, 1.0575 to 1.0175, detached | 10 accepted stars, 1.0125 given up | 0 | 3.7 h (19:38 to 23:20), 2 h of it the 1.0125 limit |
| `track_s1_report` | 16 of 19 (F4, F5, NP-scan fail) | 1 | |
| CB boxes `on_s1_a*_CB` (10) and `boxcheck` | 10 of 10 | 0 | 4.8 to 8.0 min each |
| `dilute` (#5's `n1_l2`, `n3_l2` at #5's star and at this star, each with `misplant`) | 6 of 6; counts 0, 0, 0, 0 | 0 | |
| sweep at 1.0175: 14 boxes (`sw_*`), 2 lanes | `sweep` 16 of 16; counts in the table below | 0 | 3.4 to 5.8 min each, 23:24 to 23:56 |
| their `misplant` and `reverse` controls | 28, fire as declared | 1 | under 1 min |
| `diag_threshold.py` (reads the track only, no D) | thresholds, below | 0 | |

## Acceptance

| id | check | result |
|---|---|---|
| P11 | planted restart first | pass, 12 of 12; run before any real track |
| RS | scan-and-fit returns #512's s1 from 4 starts | pass, 12 of 12, after the NP-fit amendment (Discrepancies) |
| S1, S2 | step-1 boxes with `misplant`, `reverse`; `PC_a1.0800` counts 1 | pass, 4 of 4; counts PC 1, `A` at 1.0550 1, `A` at 1.0800 1 |
| F7 | 8 variants at the root of 1.0550 and every later star | pass: 6.88e-10 at 1.0550, at most 1.21e-09 over the 10 stars (bar 1e-08), class growing |
| T1', F3, F6, F8, P8 | anchor re-solved; window rule; star identity; window guard; predictor start | pass |
| F4 | track reaches 1.0095759485 | **fail**: reached 1.0175 |
| F5 | no star given up at the limit | **fail**: 1.0125 given up at 7200 s |
| NP-scan | the secant moves the scan's estimate by at most 1e-08 | **fail** at 4 of 10 scanned stars: 1.0300 (4.65e-04), 1.0250 (1.66e-03), 1.0225 (1.61e-03), 1.0200 (7.96e-04), all "grid edge" |
| NP-fit | each round's model lands at most 0.5 times as far from the root as its grid point | pass, 23 qualifying rounds, 11 excluded by the amendment |
| `report` | the track's checks | 16 of 19 |
| B1 | CB box at every accepted star: rc 0, count 1, planted difference 1 | pass, 10 of 10 |
| B3, B6 | #5's `n1_l2`, `n3_l2`: planted, `misplant`, #5's count reproduced | pass, 6 of 6; counts 0, 0 (#5's commands), 0, 0 (this star) |
| B4 | tracked s1 at the dilute star lies in a box of #5 that counted at least 1 | **not evaluated**: the track does not reach the dilute star |
| SW1 to SW4 | every sweep box and control; tiles sum to `ALL`; `PC` counts the root; the root's tile | 16 of 16 pass; SW4 skipped (the root lies outside the region) |

## Results

| alpha_0 | Re s | Im s | Im s / (1 - w) | spread over 8 | secant evals | s per star |
|---|---|---|---|---|---|---|
| 1.0575 (anchor, #512) | +1.6558e-04 | 0.086217093 | 0.1595 | | | |
| 1.0550 | +1.6750e-04 | 0.089714521 | 0.1669 | 6.88e-10 | 5 | 298 |
| 1.0500 | +1.7175e-04 | 0.097728846 | 0.1844 | 7.57e-10 | 5 | 319 |
| 1.0450 | +1.7669e-04 | 0.107478622 | 0.2063 | 8.37e-10 | 5 | 376 |
| 1.0400 | +1.8253e-04 | 0.119610980 | 0.2346 | 9.25e-10 | 5 | 486 |
| 1.0350 | +1.8961e-04 | 0.135135616 | 0.2727 | 1.02e-09 | 5 | 593 |
| 1.0300 | +1.9842e-04 | 0.155706884 | 0.3266 | 1.13e-09 | 15 | 326 |
| 1.0250 | +2.0969e-04 | 0.184180808 | 0.4085 | 1.21e-09 | 9 | 307 |
| 1.0225 | +2.1648e-04 | 0.202848148 | 0.4673 | 1.21e-09 | 12 | 382 |
| 1.0200 | +2.2397e-04 | 0.225647998 | 0.5457 | 1.16e-09 | 13 | 407 |
| 1.0175 | +2.3144e-04 | 0.253683779 | 0.6544 | 1.01e-09 | 5 | 718 |

The rows after the anchor are in the output of record (graph table, `report`); evaluations and seconds are in `runs/down_s1.json` and `logs/track_s1.log` of the raw folder.
Re s stays positive and rises as alpha_0 falls (1.9e-06 between 1.0575 and 1.0550, 7.5e-06 between 1.0200 and 1.0175); Im s rises from 0.0862 to 0.2537.
There is no bracket of Re s = 0.

## The end of the track

| alpha_0 | step | attempt | what happened |
|---|---|---|---|
| 1.0200 | 0.005 | rejected, `nonconv` | the secant ended at -1.9644e-02 + 0.2953i, start error 7.7e-02 |
| 1.0225, 1.0200 | 0.0025 | accepted | after the step halved |
| 1.0150 | 0.005 | rejected, `window` | ended at -1.8505e-02 + 0.3139i, outside the window 0.312 |
| 1.0175 | 0.0025 | accepted | 718 s, the longest accepted star |
| 1.0125 | 0.005 | given up, `timeout` | 7200 s, 0 secant evaluations, no scan |

The two rejected end points are not the tracked root and are not identified. The edges of the decaying-plane method near the end of the track (from `diag_threshold.py`,
which reads the track only):

- The method's branch point is s = i (1 - w) (Re k_- -> 0 for k_- = sqrt(1 + (s + iw)^2)); the window is 0.88 (1 - w). The accepted Im s / (1 - w) rises to 0.6544 at 1.0175.
- The quadratic predictor through 1.0225, 1.0200, 1.0175 meets Im s = 1 - w at alpha_0 = 1.0128 and the window at 1.0141. Its guess at 1.0125 is Im 0.3255 against 1 - w = 0.3108.
- At the 1.0125 guess Re k_- = 1.46e-03, so the fixed start radius of winding2, 40 / Re k_-, is 27467. It is 48 to 80 at the accepted stars.
- *Hypothesis, not tested:* the timeout is the cost of D at the 1.0125 guess, where that start radius is 27467. No D evaluation was timed at 1.0125.

## Sweep at 1.0175

Region Re -1e-2 to 0.1, Im 0.01 to 0.23: 12 tiles (columns Re -1e-2, -1e-3, 1e-4, 1e-2, 0.1; rows Im 0.01, 0.06, 0.12, 0.23), the union `ALL`, and `PC`, a box of
Re +-0.003, Im 0.2477 to 0.2597 around the tracked root. Every box has a planted difference of 1 and `misplant` and `reverse` controls.

| tile | Re | Im | count |
|---|---|---|---|
| t00, t10, t20, t30 | each of the four columns | 0.01 to 0.06 | 0, 0, 0, 0 |
| t01, t11, t21, t31 | each of the four columns | 0.06 to 0.12 | 0, 0, 0, 0 |
| t02 | -1e-2 to -1e-3 | 0.12 to 0.23 | **+1** |
| t12, t22, t32 | -1e-3 to 1e-4, 1e-4 to 1e-2, 1e-2 to 0.1 | 0.12 to 0.23 | 0, 0, 0 |
| `ALL` | -1e-2 to 0.1 | 0.01 to 0.23 | +1 |
| `PC` | around s1 at 1.0175 | 0.2477 to 0.2597 | +1 |

The tiles add up to `ALL` (SW2) and `PC` counts s1 (SW3), so the code counts a zero at Im 0.254 and finds s1 outside the region. A count is signed and does not
exclude a cancelling pair. The +1 in `t02` is a zero of D with Re s in -1e-2 to -1e-3 and Im s in 0.12 to 0.23. Step 1 found a net +1 in Re -1.2e-2 to -6e-3, Im 0.112 to 0.124 at 1.0550
and 1.0800 (the box around the attractor of #512's failed secants, -8.7e-3 + 0.118i). The two may be one zero; this is not tracked or identified.

## Discrepancies and open points

- F4, F5 and NP-scan fail. No bar, step, limit or HMIN was changed after reading them.
- **NP-scan.** The scan stopped on the edge of its grid at 1.0300, 1.0250, 1.0225 and 1.0200, and the secant then converged to a root (accepted; F7 spreads at most 1.21e-09).
  My reading, not tested: the quadratic predictor's start was further from the root than the scan's grid reaches (start errors 1.2e-03 to 2.9e-03 at these stars).
- **Amendment made after development data (bar unchanged).** `02131ae` judged NP-fit on every round. Round 1 of RS failed it at ratios 18.04, 18.30, 19.74, 20.19
  (4 of 4 starts). `fb8adce` counts a round only if its grid point is at least
  3 residuals from the root; the bar 0.5 is unchanged. Declared in part 2 of the raw README before the step-1 counts and the track of record. Under it 23 rounds qualify and 11 are excluded.
- **#512's extrapolation (Re 1.9e-4 to 2.2e-4, Im 0.13 to 0.19 at the dilute star) is not supported.** Im s1 is 0.2537 at 1.0175, above the extrapolated range, so the
  extrapolation was too low in Im s. This is consistent with #5's count of 0 in boxes that end at Im 0.23. The data do not decide where s1 is at the dilute star, and so B4.
- The ETA in the plan post was too optimistic: it assumed an equal cost per star. The track took 3.7 h because 1.0125 hit the 2 h limit.
- The P11 predictor error estimate printed in development was corrected (2.38e-4, not 1.2e-4).
- **Inert controls.** `no_window` changes nothing on any track here (the largest step ratio on the planted track is 2.3 against the rule's 10); F3's control is an edited
  track (`dev_P11_edit_f3_report` fails F3). `tile_off` is inert on the real logs (SW4 is skipped because s1 lies outside the region; 16 of 16 still pass); its control is the synthetic
  `dev/fake_sw_*` set. `sum_off` fires SW2 and `pc_off` fires SW3 on the real logs. `variant_noop` was measured by two development runs on the real 1.0550 star (`dev_s1055*`),
  which read D there before the step-1 counts; they are not of record.
- `report` crashed on an anchor-only development track (fixed in the code of record, the crash log kept in `logs/superseded/`) and on a track file written before the track finished
  (`KeyError: 'reached'`, `logs/track_s1_partial_1.0550.txt`, kept; in imported code, not fixed). The report of record reads the finished track.
- `lists/cb.txt` was empty at first; `cb_feeder.err` shows a harmless `FileNotFoundError`.
- `data_graphs.py` `host_specs()` returns "" on this aarch64 board; the graph script reads `/proc/device-tree/model`, the vendored copy is unchanged.
- Every number rests on one determinant, #6's `polar_solver`. The winding2 counts share D but not the secant. #501 (an independent code) is the check this needs.
- **Text that this does not support.** `compact_polar_dilute512.md`'s Answer, its proposed text and its Recommended task 2 describe an s1 that reaches Im 0.13 to 0.19 at the dilute star.
  `phase2/RESULTS.md` line 111 (no growing mode for the dilute phantom star, omega = 0.7603) is not contradicted: the dilute star's s1 is not known. Not edited.

## Proposed text (not applied)

For `compact_polar.md`, after the #512 update:

> *Update from #517 (numerical evidence, same solver; `compact_polar_restart517.md`):* the zero of the lost star 1.0550 is s₁: s = +1.675×10⁻⁴ + 0.08971 i (spread over 8 variants 6.9×10⁻¹⁰).
> The restart follows s₁ to α₀ = 1.0175, s = +2.314×10⁻⁴ + 0.2537 i, 10 stars with a CB box counting +1 at each and a spread of at most 1.2×10⁻⁹. s₁ is growing at every star.
> Im s₁ crosses 0.23 at α₀ ≈ 1.0196, so #512's extrapolation of s₁ into #5's `n1_l2` is not supported. The star 1.0125 is given up at 7200 s: the dilute star is not reached and
> s₁'s position there is not known, so #5's count of 0 there is neither confirmed nor contradicted. A box sweep at 1.0175 over Re -10⁻² to 0.1, Im 0.01 to 0.23 counts +1,
> in Re -10⁻² to -10⁻³, Im 0.12 to 0.23; that zero is not s₁ and is not identified.

## Recommended tasks

1. **Track the Re s < 0 zero of tile `t02`** in alpha_0 (1.0175 up to 1.0550) and compare it with step-1 box `A` (count +1 at 1.0550 and 1.0800).
   Why: decides whether they are one zero and whether #5's boxes are affected. Acceptance: a planted continuation first; the boxes are not moved after the count is seen. Depends on: this branch's script.
2. **Time one D evaluation at the 1.0125 guess and at 1.0150, then continue s1 past Im s = 1 - w** (alpha_0 below 1.0128) with a start radius that does not scale as 40 / Re k_-
   (or on the other sheet of k_-). Why: the track's end is where the method stops. A method change, not a parameter change. Acceptance: planted first; F3 to F8 at every star; a star with no root after 2 h is given up and recorded.
3. **Repeat the steps 1.0300 to 1.0200 with a smaller step or a cubic predictor.** Why: tests whether the scan then stays inside its grid and NP-scan passes. Acceptance: NP-scan at every scanned star. Depends on: none.
4. **Decide #5's count at the dilute star by a route that does not extrapolate s1** (an independent code, as #501 is). Why: this track extrapolates Im s1 = 0.377 there, past 1 - w = 0.2397.
   Acceptance: the planted check passes first; the position and the count agree, or the disagreement is reported.

## Files

`compact_polar_restart517.py` (frozen at e10afd0; subcommands `sim`, `track`, `restart`, `report`, `boxes`, `boxcheck`, `step1jobs`, `step1`, `sweepjobs`, `sweep`, `dilute`),
`compact_polar_restart517_graph.py` and `.svg`, `compact_polar_restart517_output.txt`, this note. Imports `compact_polar_dilute512.py` and, through it, #505's, #502's, #6's and #366's
modules unchanged. The raw folder also holds `scripts/make_output517.sh` (writes the output of record), `scripts/diag_threshold.py`, `scripts/post_close.py` (writes the closing post),
`scripts/launch_I517.sh` and the job lists in `lists/`.
