# #551: why #518's planted continuation missed C3, and c03 near alpha_0 = 1.18

Proposed text, not applied to any notes file. Status word: numerical evidence. Raw output: negative-mass-raw `I551-rpi5/` (README = the declarations
in order, with the amendments; `runs/`, `logs/`, `done/`, `queue.log`). Quoted numbers: `compact_polar_touch551_output.txt`, produced by
`python3 compact_polar_touch551_summary.py` (reads the raw folder).

## Answer

c03 stays growing on every star of the grid that can be classified (1.1750, 1.1781, 1.1875, 1.2000) and the grid has no bracket. Re s of the root
is 2.31e-10, 4.98e-11, 6.10e-13 and 2.52e-10 at 1.1750, 1.1781, 1.1812 and 1.1875; the minimum is at 1.1812, which stays undetermined under the
rule (R2: one variant, `phi_cut 1e-12`, has no resolved root). C3X is not met by its registered rule (X10a fails).

## Step 1: C3

- Cause: `zerilli_q` integrates the exterior Riccati equation along the real axis. For Re s < 0 the start error grows like exp(-2 Re s Dr) and the
  integration can end on the other branch. A ray `r = r_m + t u`, `u = conj(s)/|s|`, contracts for every sign of Re s.
- Change: replace `q` by the ray value `q_ref` and nothing else. Planted failA and failB go from 0.3206 and 0.3925 deg to 0.0054 and 0.0042 deg (bar 0.2);
  the passing attempt stays at 0.0074 deg with `max |q_prod/q_ref - 1|` 1.74e-5.
- Mutation: `--mutate=ray_real` (u = 1) restores 0.3925 deg and fires X6.
- Not met: X10a. The production error is a band, not a dose. At the 1.25 star, rms of production is 0.30 deg at Re z0 = -4e-3, 48.8 at -6e-3, 6.9 at -8e-3,
  0.14 at -1e-2, and 0.006 at -1.5e-2 and -2e-2 (bar: >= 1 deg at -2e-2). `q_ref` stays at 0.006 deg at all nine centres.
- Bearing on the class of a root: production `q` and `q_ref` give the same root to <= 7e-14 at 1.30, 1.20 and 1.175 (Re s shift <= 4.7e-14), and `q` agrees
  to 2.1e-6 at |Re s| <= 1e-5. B1 fails at 1.175 on its |D| <= 1e-8 clause only (2.2e-8). So C3 does not move a root at Re s of 1e-8 to 1e-10. It bears on the
  class through the compass: its rings reach Re s -2e-2 and the registered compass failed at 1.1938 (85.9 deg) and 1.1812 (53.2 deg).

## Step 2: classes

Rule R1 to R5 (root; 8 variants; ring winding; two boxes; root class = box class), no |D| bar. Amended = route-3 records, a post hoc change of the secant's second point
(1e-10 instead of 1e-6 relative; amendment 6), declared with planted checks and mutations before it ran.

| alpha_0 | root Re s | amended class | registered class |
|---|---|---|---|
| 1.2000 | +1.8358e-09 | growing | growing |
| 1.1938 | none | undetermined (R1 to R5) | undetermined (R1 to R5) |
| 1.1875 | +2.5169e-10 | growing | undetermined (R2) |
| 1.1812 | +6.1004e-13 | undetermined (R2) | undetermined (R1 to R5) |
| 1.1781 | +4.9786e-11 | growing | undetermined (R2) |
| 1.1750 | +2.3069e-10 | growing | undetermined (R2) |

- Cause of the registered failures: #366's `Z.secant` starts its second point at s0 (1 + 1e-6). The c03 zero is a needle of width about 4e-10; the second point lies on its
  plateau (|D| 5e-3) and the iteration cycles. `F.secant_fine` reports "converged" for any return, so the last step <= 1e-10 is the test.
- 1.1812 R2: under route 3 seven of eight variants agree with the root to 2e-18 in Re s and 5e-13 in Im s. `phi_cut 1e-12` ends 1.7e-7 away. A ring estimate puts its zero 7e-15 from the
  base root, and the secant from that estimate did not converge (last step 1.85e-10, 42 evaluations, final Re s -1.35e-10). Undecided whether the variant's zero is displaced.
- Mutations: the six `verdict` mutations and five star mutations fire; `synth_noisyroot` does not fire S4; route 2 failed its planted check and is withdrawn.

## Failures and disagreements

X10a; B1 at 1.175 (|D| clause); `synth_noisyroot` did not fire; route 2 and P2 (2 of 4); the registered secant at 1.1812 and the R2 stalls; amendments 6 to 8 are post hoc;
tier-2 stars not run (compute); the first X-phi control crashed on a script bug, kept; `vzero` printed "converged" for the unconverged `phi_cut` secant (record field false).

## Recommended tasks

1. R2 start for a variant: the variant's own ring estimate, then a secant with a second point at the needle width, with a planted check on `phi_cut`-like variants. Decides 1.1812.
2. Tier-2 stars around the minimum: 1.1797, 1.1828, 1.1844 with route 3. Re s of c03 dips to +6e-13 at 1.1812 and rises on both sides; this decides touch against crossing.
3. A ray (or analytically continued) `q` in #6 for Re s < -2e-3, so the compass rings of #518 and #520 are on the decaying branch. Changes #6, so a decision for its owner.
