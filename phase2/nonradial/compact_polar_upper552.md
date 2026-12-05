# #552: the upper l = 3 zero of the compact star below alpha_0 = 1.10 and above 1.30

Proposed text, not applied to any notes file. Status word: numerical evidence. Raw output: negative-mass-raw
`I552-rpi5/` (README = the declarations in order, with the amendments; `runs/`, `logs/`, `done/`, `queue.log`). Quoted
numbers: `compact_polar_upper552_output.txt`, produced by `python3 compact_polar_upper552_summary.py` (reads the raw
folder); the graph is `compact_polar_upper552.svg`.

## Answer

The upper zero is growing on all 12 stars of the two chains, 1.0688 to 1.1000 and 1.3000 to 1.5100, and Re s = 0 is not
bracketed. Above 1.30 Re s stays between +1.29e-06 and +1.37e-06; below 1.10 it is +2.71e-07, +8.56e-08, +4.17e-09 and
+1.09e-07 at 1.1000, 1.0875, 1.0750 and 1.0688, so it dips and rises again between 1.0875 and 1.0688. The down chain
ends at 1.0656, where the zero reaches the ring guard 0.97 (1 - w) of the compass; c04 was not followed (cap).

## Step 1: the down chain

Start #518's zero at 1.10, secant route 3, classes by the root-based rule R1 to R5, compass rings with `q_ref` below Re
s -2e-3, all as fixed by #551. Four earlier records lost the chain (`up_down` at 1.0875, `up_down2` at 1.0750,
`up_down3` at 1.0750, `up_down4` at 1.0625); each prompted an amendment declared before the next run (A1, A2, A5, A6; A3
and A4 repaired controls). The record of the table is `up_down5` (A6: steps below 0.0125 down to 0.003125, approved on
#552 after 1.0750 and the 1.0625 loss). `1 - w` is the height of the branch point of k; the ring guard is 0.97 of it.

| alpha_0 | Re s | Im s | 1 - w | 1 - w - Im s | class (8 variants, spread) |
|---|---|---|---|---|---|
| 1.1000 | +2.712884e-07 | 0.4323718535 | 0.56875 | 0.13638 | growing, 9.9e-13 |
| 1.0875 | +8.562170e-08 | 0.4655525020 | 0.56378 | 0.09823 | growing, 6.9e-13 |
| 1.0750 | +4.172553e-09 | 0.5077789700 | 0.55665 | 0.04887 | growing, 2.6e-13 |
| 1.0688 | +1.093724e-07 | 0.5330517360 | 0.55197 | 0.01892 | growing, 3.3e-13 |
| 1.0656 (stopping guess) | +2.0144e-07 | 0.54722 | 0.54917 | 0.00195 | lost: guess above the ring guard 0.53269 |

- The 1.0750 star's verification ring shifted the order-0 root by 2.01e-09 (bar 1e-09), so its secant started from the
  ring centre (A5); its root equals `up_down4`'s.
- Re s is not monotone: it falls to +4.17e-09 at 1.0750 and is +1.09e-07 at 1.0688. The gap 1.0750 to 1.0688 holds no
  star, so touch versus crossing is open there.
- The distance of the zero under the branch point, 1 - w - Im s, shrinks 0.136, 0.098, 0.049, 0.019. The next guess is
  0.00195 under the branch point and above the guard, so the compass ring top would pass above 0.97 (1 - w); the chain
  stops there. The zero is not shown to reach the branch point; the continuation is what ends.

## Step 2: the up chain

Eight stars, 1.3000 to 1.5100, 22 of 22 checks pass. Re s is +1.360885e-06 at 1.30, peaks at +1.370109e-06 at 1.35 and
is +1.294811e-06 at 1.51 (5.5% below the peak). Im s falls from 0.25871 to 0.21976; 1 - w - Im s stays 0.308 to 0.317.
The zero is far from both Re s = 0 and the branch point; no extrapolation beyond 1.51 is made.

## Step 3: classes

Ring winding of D about each root is +1 at rtol 1e-10 and 1e-12 on all 12 stars. The box (right and left halves) was run
where the declared rule asks (anchor, last star, |Re s| < 1e-7): at 1.0688, 1.0750, 1.0875, 1.1000, 1.3000 and 1.5100 it
gives (+1, 0) at both tolerances; the other six were waived (|Re s| >= 1e-07). R1 to R5 are ok everywhere and
`verdict_down`, `verdict_up` find no bracket. The six `parts` mutations and six `verdict` mutations each fail their
target check (R1 to R5).

## Step 4: C3 on the real stars

C3 fails on `up_down5` at 1.0875 (0.3261 deg) and 1.0750 (0.6648 deg), bar 0.20, and passes at 1.0688 (0.0583 deg; ring
radius 3.0e-4). The diagnostic `c3scale` at 1.0875 gives 0.0033, 0.0370, 0.333 and 3.71 deg at ring radii 3e-4, 1e-3,
3e-3 and 1e-2, so r^2; #6's own `q` gives the same value to four digits (0.33281 against 0.3328 at 3e-3). The failure is
the truncation of the order-1 fit at that radius, not an error of `q`. The mutation `p5_no_qref` did not make C3 fire,
so the control does not show the link between `q_ref` and C3.

## Failures and disagreements

F4 (no chain reaches 1.0125); F11 as declared cannot pass on a record that ends in a window loss (the guess lies beyond
the guard, 0 evaluations), reported as a miss, not changed; C2 (the A5 star), C3 (report only); `p5_no_qref` did not
fire C3; discrepancy W: the ten earliest records ran at WIN_FRAC 0.88 against the declared 0.97 (F9 fails on them; the
two anchors and the P5 plant were re-run at 0.97 and agree to 0.0, `p5_a2` passes 16 of 16); P7 missed its declared bar
and P7b replaced it; A4: F10 and F11 are vacuous on a start-only record; the F14 scope clause failed on the planted
control (an error of my check, found by the control) and its `ZERO_ARG` clause has no mutation; amendments A1 to A6 are
post hoc; c04 and `p6_a2` not run (compute cap: 6.87 h counted + 1.0 h declared bound for development runs = 7.87 h of 8
h).

## Recommended tasks

1. Stars in the gap: 1.0813, 1.0781, 1.0719 and 1.0703 with the `up_down5` tools. Re s dips to +4.2e-09 at 1.0750 and
   rises on both sides; this decides touch against crossing, as #551 did for c03.
2. A continuation that works where the zero is within 0.002 of the branch point: a compass ring that avoids the cut
   (half ring, or the continued sheet of k). Changes the compass, so a decision for the coordinator.
3. c04 (2.42e-9 + 0.5126i at 1.30), both ways, with the A6 step rule.
4. Restate F11 so that it applies to attempts that reach D; as written it fails on every chain that ends in a window
   loss.
