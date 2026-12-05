# The four l = 2 trapped-mode candidates as growing zeros (#560)

Output: [ell2cand560_output.txt](ell2cand560_output.txt), from `python ell2cand560_record.py` and `python ell2cand560_ends.py`
in this directory. Raw output, logs and every run's json: negative-mass-raw `I560-rpi5/` (README there holds the checks, bars
and mutations, written before any run). Status word: *numerical evidence*. Convention: time dependence e^{s t}; a growing
zero has Re s > 0, and #554's pole width eta = -Re s.

## Answer

All four candidates have a real-axis pole of negative delay and negative eta (growing), with the three width guesses and
ten variants agreeing to 1e-14 or better. Two of them (L2a, L2c) are also found as a zero of #6's D and of #501's determinant
within #555's P bar of sigma_T, with Re s equal to |eta|, so acceptance Z is met there. At L2b only #554 and #501 find the zero
(#6's route ends at Re s = -0.03 from all 18 starts); at L2d only #554 and #6 do (#501 does not converge from any of 6 starts).
Z is not met at L2b and L2d: no zero is found by #6 within the declared box at L2b, none by #501 at L2d.

## Acceptance

| id  | alpha0 | sigma_T     | #554 \|eta\| = Re s | #6 Re s, class   | #501 Re s, class | Z   | sign resolved by both |
|-----|--------|-------------|---------------------|------------------|------------------|-----|-----------------------|
| L2a | 1.30   | 0.339739575 | 2.1599e-08          | 2.1599e-08 FOUND | 2.1599e-08 FOUND | met | yes                   |
| L2b | 1.30   | 0.461890451 | 2.2433e-11          | none (NOT FOUND) | 2.2432e-11 FOUND | not met | no (#6 absent)    |
| L2c | 1.10   | 0.355080223 | 3.1688e-07          | 3.1688e-07 FOUND | 3.1663e-07 FOUND | met | yes                   |
| L2d | 1.10   | 0.563323264 | 2.1304e-08          | 2.1304e-08 FOUND | none (NOT FOUND) | not met | no (#501 absent)  |

Im s - sigma_T against the P bar (|sigma_T - Im s| <= 20 Re s + 2e-8), and |Re s - |eta554|| against B_ETA:

| id  | solver | Im s - sigma_T | P bar     | \|Re s - \|eta554\|\| | B_ETA    |
|-----|--------|----------------|-----------|-----------------------|----------|
| L2a | #6     | +5.716e-08     | 4.520e-07 | 4.4e-14               | 4.32e-10 |
| L2a | #501   | +5.667e-08     | 4.520e-07 | 2.7e-14               | 4.32e-10 |
| L2b | #501   | +2.106e-10     | 2.045e-08 | 1.8e-15               | 4.49e-13 |
| L2c | #6     | -3.003e-08     | 6.358e-06 | 5.3e-13               | 6.34e-09 |
| L2c | #501   | -3.225e-08     | 6.353e-06 | 2.5e-10               | 6.34e-09 |
| L2d | #6     | +2.736e-08     | 4.461e-07 | 5.8e-14               | 4.26e-10 |

Every root lies within 0.13 of the P bar. The #554 delay sign is negative at all four. The error bars are spreads over
the variants each solver ran (#554: ten star variants; #6: eight variants of `run_variants`, spread 7.7e-14 to 1.3e-12;
#501: the six starts and the (60, 541) cell, spread 1.6e-12 to 4.7e-10). They are not enclosures, and they do not cover the
background: all three read the same two star snapshots.

## What the three share

| pair        | shared code and data                                                             |
|-------------|----------------------------------------------------------------------------------|
| all three   | the two star snapshots (`star_a1.3000.npz`, `star_a1.1000.npz`), `ell2cand560_lib` |
| #554, #501  | `indep_polar501_bg`, `indep_polar501_coef` (background and coefficient code)        |
| #6          | no other code with #554 or #501 (`ell2cand560_imports.py` checks it)               |

So #6's agreement with either is an agreement of independent solvers on one background. The #554-#501 agreement is
weaker: they share the background and coefficient code.

## Checks

All registered checks pass except DP, which fails as declared (48 of 216 runs, all at planted width 1e-11; the 144 gate
rows at widths 5e-8 and 4e-10 pass, and `p3_registered` fires on every candidate). Every mutation fires (exit 1): RP
conj, rate2, noise; DP2 and DP `p3_registered`; DFP nolin, double; IP offp; R1 ell and qsign; RC, DC, IC `c_shift`; D1 and I1
`ell`; X `x_shift`. `D1_<c>_p3_registered` is reported only: the registered step 1e-10 still finds the zero at L2a, L2c and
L2d, and fails at L2b.

## Discrepancies and failures

1. **L2b, #6: NOT FOUND.** Of 18 starts (S1 to S6 at steps 1e-10, 1e-11, 1e-12), none converged; the ends sit near
   Re s = -0.03, Im s = 0.483 (|D| down to 2e-11 there) or elsewhere, and none lies in B. DP fails at width 1e-11 for the
   registered step, which fits a capture radius of about one width, but that is not tested on the real D. The #554 and
   #501 starts at this width are about one width apart in Im s (0.461890451232 and 0.46189045121056). A development run
   before the record (log not kept, not a result) reached Re s equal to |eta554| to five digits at an Im s tens of widths
   from #554's sigma0, with |D| above the 1e-8 bar; the 18 starts of record did not reproduce it.
2. **L2d, #501: NOT FOUND.** All six starts stop at the 30-iteration cap with last steps 2.7e-9 to 2.4e-8, the size of
   Re s (2.13e-8). All six ends lie in B (Re s 2.2e-9 to 3.0e-8, mean 1.94e-8); that is a noise-limited walk, not a root,
   and is not counted. The IC controls cover Im s <= 0.2155, below this mode (0.563). Cause open.
3. **B_STAB2 = 3.45e-8** (from IC) exceeds Re s at L2a, L2b and L2d (2.2e-11 to 2.2e-8). The N rule is therefore weak for
   them; the sign rests on the S test (`re_range` < Re s / 10). For L2b #501: s(60, 541) has Re s 2.2487e-11 (0.25 % from
   the (50, 451) root) and Im s moves by 2.15e-11, one width.
4. **L2c #6 against #501**: Re s differ by 2.5e-10 (0.08 %), inside B_ETA 6.3e-9.
5. **#6's D floor** (21-point fit, `indep_ell3_549_noise.fit`): L2a 1.2e-09 against |D| 2.8e-09 at the root; L2c 9.1e-11
   against 1.6e-10; L2d 2.5e-11 against 1.8e-11. The root sits at the floor in each case; the position scale of the floor
   is 1.1e-14 to 1.5e-14 in s.
6. **Background.** The snapshots are the only backgrounds used. L2b's Re s (2.2e-11) is below the move of 1.4e-9 that
   #533's handover records for zeros between its own stars and the snapshot, so its sign is conditional on the snapshot
   until the same run is repeated on another star.
7. Process time 7.7 h (sum of the runs' own timers), 4.9 h wall on two processes.

## Proposed text (not applied)

> At l = 2 the four negative-energy trapped modes of #555 (alpha0 = 1.30: sigma_T = 0.3397, 0.4619; alpha0 = 1.10:
> 0.3551, 0.5633) each have a real-axis pole with negative delay and Re s = 2.16e-8, 2.24e-11, 3.17e-7 and 2.13e-8
> (numerical evidence, snapshot background). The modes at 0.3397 (1.30) and 0.3551 (1.10) are also found as zeros of #6's D
> and of #501's determinant within #555's P bar of sigma_T with the same Re s. The mode at 0.4619 (1.30) is found by
> #554 and #501 and not by #6; the mode at 0.5633 (1.10) is found by #554 and #6 and not by #501. This is consistent with
> hypothesis H for all four; two of the four meet the two-solver criterion.

No graph: the data are four agreeing rows, and the failures are counts, both given as tables above.
