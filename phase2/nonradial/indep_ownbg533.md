# #533: #501's polar solver on #529's own backgrounds at alpha_0 = 1.30 and 1.10

Status words: *numerical evidence* throughout. Nothing here is proved or certified. Proposed text only; no other file
was changed. Every number below is in `indep_ownbg533_output.txt`, produced by `indep_ownbg533_record.sh` from the logs
of negative-mass-raw `I533-rpi5` (README there: bars and mutations written before the runs, predictions, independence
record, results). `indep_ownbg533_graph.py` draws the shift graph from the same files.

## Result

With the static stars of #529's solver as the background instead of the stored snapshots, #501's l = 2 zeros move by at
most 1.4e-9 in s, keep Re s > 0, and #528's counter finds +1 in all four boxes and 0 in the two control boxes. Every
registered check met its bar (A1 to A4). One prediction missed (T1, below).

| star | (L, N) | zero of #501 | zero on the own star | abs shift | box count (phase) |
|---|---|---|---|---|---|
| alpha_0 = 1.30 | (60, 541) | 9.926838544073e-05 + 1.906807296608e-02i | 9.926840804536e-05 + 1.906807430485e-02i | 1.339e-9 | +1 |
| alpha_0 = 1.30 | (50, 451) | 9.926837643706e-05 + 1.906807286389e-02i | 9.926840118489e-05 + 1.906807428664e-02i | 1.423e-9 | +1 |
| alpha_0 = 1.10 | (50, 451) | 1.441502263494e-04 + 5.283094642579e-02i | 1.441502271200e-04 + 5.283094725089e-02i | 8.251e-10 | +1 |
| alpha_0 = 1.10 | (60, 541) | 1.441483971453e-04 + 5.283094349710e-02i | 1.441483976417e-04 + 5.283094434880e-02i | 8.517e-10 | +1 |

The two traces at (50, 451) give +1.000000 - 1.83e-8i (1.30) and +1.000000 - 6.33e-11i (1.10). The controls E130 and
E110 count 0 (winding +0.000000 and -0.000000). The shift is the same to 6 % at the two grids of a star, so it is a
background effect and not grid noise. It is 1000 times below the A2 bar (1e-6). Moving a star from (50, 451) to (60,
541) changes Im s by 2.9e-9 at 1.10 and 1.0e-10 at 1.30 for #501's zeros; the shift is a difference at one grid, so
those spreads do not enter it.

| id | check | bar | result |
|---|---|---|---|
| A1 | default path reproduces #501's base roots, line by line | exact | pass at all four settings; `snap2` fires at both stars |
| A2 | abs(s_own - s_501) and Re s > 0 at the four settings | 1e-6 | pass, 8.3e-10 to 1.4e-9; `lameps` fires (3.8e-6 at 1.10, 9.3e-6 at 1.30); `qeps` does not (5.5e-8, 5.8e-8) |
| A3 | four boxes +1, controls 0, two traces +1, zeros in boxes | #528's | pass; `orient` gives -1, exit 1 |
| A4 | `qeps` and `lameps` move s more than the shift found | strict | pass, ratios 66 and 4603 (1.10), 42 and 6951 (1.30); the identity mutation fails |
| A0 | ODE residual of the own star in #501's check | 1e-5 | pass, at most 8.9e-11 (1.10) and 8.0e-10 (1.30); `bgq`, `bglam` fire |

The own stars are #529's equations with the profile regenerated at N = 2000, 4000, 8000, 16000 cells and extrapolated
(order 8) onto 2001 nodes: omega 0.4312526775601 and M -0.950398248007 at 1.10 (R = 60), omega 0.4328271210900 and M
-6.501539941258 at 1.30 (R = 72.43074). They differ from the snapshots at the collocation nodes by 7.9e-8 and 3.5e-8 in
max |du| / max |u| and by 2.7e-8 and 4.9e-8 in M.

## What an error bar is here

abs(s_own - s_501) is the shift between two backgrounds under one perturbation solver at one (L, N). The solver's
discretization error cancels to first order. It is neither a rigorous enclosure nor an estimator range. D and T1 below
are spreads over a choice (extrapolated against raw profile; outer radius and exterior continuation), not errors. The
counts are integers of a phase winding with the guards of #528.

## Proposed text (not applied)

> The l = 2 zeros at alpha_0 = 1.30 and 1.10 were recomputed with the static stars of an independently written solver as
> the background instead of the stored snapshots. They move by at most 1.4e-9 in s, and the box counts do not change (+1
> in each zero's box, 0 in the control boxes). The two codes share the model, the first-order formulation and the outer
> condition u = -k - 1/r; changing that condition moves s by 1.4e-7.

## What the two codes share

Model and constants; the first-order formulation; #501's perturbation equations, Newton and counter (the same code on
both backgrounds, so a wrong perturbation equation shifts both zeros alike); the outer condition u = -k - 1/r with k =
sqrt(1 - omega^2), read from the snapshot solver; the snapshots as the reference. Not shared: the star solver (sympy
derivation from the action, trapezoid collocation with Richardson extrapolation against `solve_bvp`) and the profile
reader (`Star529BG`, a degree-9 B-spline, against the snapshot's own interpolation).

The true tail is u ~ -k - (1 - M (2 omega^2 - 1) / k) / r. The variants `flat` (m = 0 beyond R) and `nolog` (u = -k) at
the 1.10 star on #529's radius move s by 1.46e-7 and 1.40e-7. These are below the A2 bar, so A2 does not test the outer
condition. They are also 100 times the shift found. The weakly bound planted star is far more sensitive to it (1e-2), so
the planted star is #501's own R = 60 star and the mini tail is not validated by this run.

## Diagnostics (no bar)

| what | 1.30 | 1.10 |
|---|---|---|
| D: raw 16000-cell profile against the extrapolated one | 3.707e-7 | 1.120e-7 |
| T1: star on #529's mesh radius against the primary | 2.802e-10 | 7.925e-10 |
| T1: `flat` tail against `yukawa` | | 1.456e-7 |
| T1: `nolog` tail against `yukawa` | | 1.397e-7 |

The registered prediction for the shift against #501 was 2e-9 (range 2e-10 to 2e-8) at 1.30 and 5e-9 (5e-10 to 5e-8) at
1.10. The values 1.3e-9 and 8.3e-10 are inside, at the low end at 1.10. **The T1 prediction missed**: the registered
range was 1e-8 to 1e-5 (1.30) and 1e-8 to 1e-6 (1.10, point 1e-7), and the values are 2.8e-10 and 7.9e-10, below both.
The basis was the `flat` and `nolog` effect, taken as the size of a radius effect. The radius effect is small and the
cause was not investigated.

Post hoc, not registered (`stage4_posthoc.sh`): the raw 16000-cell profile is 3.3e-6 (1.30) and 1.3e-6 (1.10) from the
extrapolated one in max |du| / max |u|, against 3.5e-8 and 7.9e-8 for the snapshot. Scaling D by that ratio predicts
shifts of 3.9e-9 and 6.8e-9; the shifts found are 1.3e-9 and 8.3e-10, 3 and 8 times smaller. A max-norm distance does
not carry the shape of the difference, so this is an order-of-magnitude consistency and not a test. A relative change of
Q by 1e-6 moves s by 5.5e-8 to 5.8e-8 (`qeps`); read linearly, the shift found equals a change of Q of 1.5e-8 (1.10) and
2.3e-8 (1.30), the order of the relative M gaps between the snapshots and the own stars (2.9e-8 and 7.6e-9). Linearity
was not tested.

## Checks that failed or could not fire

* No registered check failed. Every mutation expected to fire exited 1.
* A2 cannot fire for `qeps` (5.5e-8 and 5.8e-8, bar 1e-6). A4 catches it, but A4's reference is the shift found, which is
  tiny, so A4 shows only that a background change of 1e-6 in Q is resolved.
* At the planted mini star: `qeps` at P2 (1e-9 against a bar of 1e-7) cannot fire and barely fires P1 (1.5e-8 against 1e-8);
  `lameps` cannot fire (Lam = 0); `rich_odd` does not fire (X4 reads 2.8e-11 against the bar 1e-10).
* A2 does not test the outer condition (above).
* B1 is "the default path reproduces #501's root", not "the new reader reproduces it given the snapshot". The reader is
  tested on a planted star (P1, P2: 7.4e-10 from #501's value) and on the real stars at A0 and X6, not on the snapshot.
* Mistakes in the session: a stray `rm -f /dev/null` in a bash command, twice (permission denied, nothing removed); a `>`
  redirect overwrote one development log (old files to Trash). The stage scripts refuse to overwrite.

## Recommended tasks

1. Test the outer condition: put the true tail u ~ -k - (1 - M (2 omega^2 - 1) / k) / r into the zero solver and the star
   solver and compare s with the 1.4e-7 of the variants. The planted mini star, where s moves by 1e-2 with the radius, can
   validate the tail form.
2. Nothing else in the chain needs the snapshots replaced: the shift found is 1e-9, below the 1e-6 bar and below the grid
   spread of #501 at 1.10.
