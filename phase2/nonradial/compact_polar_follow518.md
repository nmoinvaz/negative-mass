# #518: the growing ℓ = 3 needle zeros of the compact star followed in α₀

Status: **numerical evidence**, one determinant (#6's even-parity ℓ = 3 `D`, the shared source of every check that touches a real star). The zero c03
(Re s = +3.0539e-8 at α₀ = 1.30) stays at Re s > 0 at every accepted star from 1.51 down to 1.15 and its Re s falls to about +2e-10 near α₀ = 1.175.
No sign change was found and no bracket exists. The numbers are in `compact_polar_follow518_output.txt` (script `compact_polar_follow518_summary.py`); the
Re s curve is `compact_polar_follow518.svg` in the raw folder (unviewed). Raw: `negative-mass-raw/I518-rpi5`, README first. No sentence here claims novelty.
The proposed text at the end is not applied to any paper.

## What ran

- **Tracker** `compact_polar_follow518.py`: a compass start (arg D alone, joint two-ring phase fit, `compact_polar_follow518_compass.py`), then #502's secant at rtol 1e-12,
  #505's window rule with `--win-cap 0.58 --win-frac 0.97`, the 8 variants and the class at each star, and box counts (winding of D around R = [0, 1e-7] and
  L = [-1e-7, 0] boxes). `compact_polar_follow518_ring.py` gives the winding of D on a ring at two tolerances. `_c3diag.py` and `_c3pts.py` diagnose C3.
  `_graph.py` draws the SVG. Registered checks, bars and `--mutate=` names are in the raw README.
- **Order**: S and SB with mutations, P4a/P4b/P4m with mutations, c03 down and up, the upper zero down, then boxes and the near-touch runs.
  Counted compute 9.24 h of 10 h (7.24 h logged plus the 2.00 h bound for development runs). The upper zero up and c04 did not run.

## Results

| zero | direction | stars accepted | end | class at all stars | checks failing |
|---|---|---|---|---|---|
| c03 | up | 8 (1.30 to 1.51) | reached 1.51 | growing, 8 of 8 | none |
| c03 | down | 8 (1.30 to 1.15) | lost at 1.1375 by the window (F4) | growing 7, undetermined 1 (1.175) | F4, C3 (4 of 9 attempts, max 0.70°), F7 at 1.20, 1.175, 1.15 |
| upper | down | 9 (1.30 to 1.10) | reached 1.10 | growing, 9 of 9 | C3 (2 of 10 attempts, max 0.42°) |
| upper | up | not run | | | |
| c04 | both | not run | | | |

c03 down, Re s: +3.054e-8 (1.30), +1.507e-8 (1.25), +1.836e-9 (1.20), +2.307e-10 (1.175), +2.641e-9 (1.1625), +8.898e-9 (1.15). Upper zero down, Re s: +1.361e-6 (1.30)
to +2.713e-7 (1.10). Straight-line and quadratic extrapolations of the upper zero's three stars in the last 0.05 (1.10, 1.125, 1.15) reach Re s = 0 at 1.077 and 1.084. They are extrapolations; the
spread over the two is not an error bar on a crossing.

- **Bracket.** The registered rule (`bracket_sorted`, #505) returned (1.1625, 1.175) because the 1.175 star is classed "undetermined" (7 of 8 variants agree on Re s = +2.307e-10; the
  8th stalls), and an undetermined star counts as not growing. That is not a sign change. Its four boxes, plain and planted, were run as registered: B1 to B5 PASS (R holds the zero
  at both stars, L none, a plant adds one).
- **Between 1.175 and 1.20 no star was accepted.** At 1.1875 the compass and the secant agree to 3e-14 at Re s +2.5169e-10, Im s 0.4710782, but |D| = 3.5e-8 is over the bar
  1e-8 (the floor of |D| in this region is 1e-8 to 4e-8). The attempt at 1.18125 was off the 4-decimal star grid (the star built was 1.1812), so its identity check failed; that is an
  error in how I specified the run, not a result. The halved attempt at 1.1906 failed the compass verification ring.
- **Evidence at the star 1.1812** (not acceptance rows): a ring of radius 1e-8 about the compass root (Re s +2.2007e-12) has winding +1 at rtol 1e-10 and at 1e-12 (the control about the
  1.1875 root gives +1 at both, and its shifted-centre mutation gives 0), so a zero of D lies within 1e-8 of Re s = 0 at both tolerances. A box at rtol 1e-10 holds it on R (+1), none
  on L (0). `synthbox_near` recovers 32 of 32 planted zeros 1e-12 to 1e-10 from the box edge, and its mutation fires. The ring cannot give the sign of Re s inside it.
  Whether Re s touches 0 or crosses it twice between 1.175 and 1.20 is not decided.

## Failures and disagreements (reported, no bar changed)

- **P4a and P4b fail C3** (stage-1 phase rms against 0.2°) at their first 1.25 attempt (max 0.39° and 0.32°); P4m passes every check. `c3diag`: X2 (integrator noise) and X4 (curvature) both
  refuted, the cause is open. C3 then fails on 4 of 9 real c03-down attempts and passes on every c03-up attempt. C1 and C2 pass wherever C3 fails.
- **F7 fails** at 1.20, 1.175 and 1.15 of c03 down: the spread over the 8 variants is small (1.7e-13, 9.3e-5 at 1.175, 1.1e-12) but 1, 5 and 1 variant roots miss the root bars where |D| sits at 1e-8 to 4e-8.
- **Controls that did not fire as registered**: `p4m_secant_cap` exited 0 (the compass start is exact, so the cap never binds), replaced by `p4s_secant_cap0`, which fires F1 and F4;
  `synth_one_ring` crashed, replaced by `synth_one_ring2`, which fires S (10 of 24). Both are in README notes 3 and 7.
- **The window** stops c03 down at 1.1375: the iterate ended at Im s 0.5639 (Re s +1.4e-2, not a needle root), over the bound 0.97 (1 - w) = 0.5589. The 1.125 and 1.10 attempts end the same way. The loss is the registered rule's.

## Proposed text (not applied)

> Following #6's even-parity ℓ = 3 determinant in α₀, the zero that has Re s = +3.05e-8 at α₀ = 1.30 stays in Re s > 0 at every accepted star from 1.51 to 1.15. Below 1.30 its Re s
> falls to +2.3e-10 at 1.175 and rises again to +8.9e-9 at 1.15. The tracking below 1.15 stopped at the window rule, and no star between 1.175 and 1.20 passed the |D| bar, so
> whether Re s reaches zero in between is not decided. Numerical evidence.

## Recommended next

- Decide the c03 near-touch in (1.175, 1.20) by an acceptance rule on the root (variant agreement and a ring or box at both tolerances) and not on |D| <= 1e-8, whose floor there is 1e-8 to 4e-8.
- Explain C3 (X2 and X4 refuted).
- Follow the upper zero up from 1.30 and below 1.10 (its Re s is falling), then c04.
