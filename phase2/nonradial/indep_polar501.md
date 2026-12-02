# #501: independent confirmation of the growing l = 2 polar zero of the compact phantom star

Status words: *numerical evidence* throughout. Nothing here is proved or certified. Proposed text only; no other file
was changed. Every number below is in `indep_polar501_output.txt`, produced by `indep_polar501_record.sh` from the logs
of negative-mass-raw `I501-rpi5` (README there: bars and mutations written before the runs, independence record,
diagnostics).

## Result

An independently written frequency-domain solver (`indep_polar501.py`: own Palatini derivation of the l = 2 polar
equations in (t, r, cos theta, phi), Regge-Wheeler gauge, Chebyshev collocation on the positive half line, bordered
Newton in s, outgoing Zerilli condition from an inward Riccati integration, vacuum Schwarzschild exterior) finds on the
stored backgrounds:

| star | zero found (L = 60 / 50, N = 541 / 451) | reference | Re s over the grid | box starts |
|---|---|---|---|---|
| alpha_0 = 1.30 (T10) | 9.926839e-5 + 0.01906807 i | 9.92681e-5 + 0.0190681 i (#366, #6) | > 0 at 6 of 6, spread 9.8e-12 | 5 of 5 within 1.1e-14 of the base run |
| alpha_0 = 1.10 | 1.441502e-4 + 0.05283095 i | 1.4415e-4 + 0.0528 i (runner's memory of #505, rounded) | > 0 at 6 of 6, spread 4.2e-9 | 5 of 5 within 9e-16 of the base run |

The 1.30 zero is 2.7e-8 from the printed reference (Re 2.7e-10, Im 2.7e-8); the Re difference exceeds the 5e-11 rounding
of the printed digits and is not interpreted. The grid is L in {50, 60, 70} (1.10: {40, 50, 60}) with N = 9 L and 12 L,
outer Riccati radius 1000 to 4000 and two drop rules; the sign of Re s does not depend on any of them. "Two precisions"
is met as two tolerances and a solve with every matrix entry rounded to float32, which at both stars keeps Re s > 0
(T10: 1.1e-7 shift). There is no extended-precision run.

## Proposed text for Paper II's compact-star paragraph (not applied)

> A second frequency-domain solver, written independently of the one that found the zero, recovers it on the stored
> alpha_0 = 1.30 background: s = 9.92684e-5 + 0.0190681 i, within 3e-8 of the earlier value, with Re s > 0 at six
> combinations of outer radius and resolution (the spread of Re s is 1e-11). The two codes share the model, the
> background, the Regge-Wheeler gauge and the form of the outgoing condition. The same code gives s_1 = 1.44150e-4 +
> 0.0528309 i at alpha_0 = 1.10. These are numerical evidence for one zero each; no count of zeros in the box was
> made.

## What the two codes share

Model and constants; the background snapshots (`I6-mac/stars/snap`, so a background error is common; the ODE residual of
the snapshot, 5e-12 at 1.30 and 4e-12 at 1.10, is the only check of it); the Regge-Wheeler gauge; the concept and the
printed Moncrief map of the outgoing condition at finite radius; the reference numbers; the runner's auto-memory of
#502-#520 (counts as shared knowledge; recorded in the README). Not shared: the derivation path, the unknowns, the
discretization, the Newton variable, the outer scalar condition, the exterior code. `derive_nonradial.py` was read in
full before the own derivation was written, so the derivation is not blind to its structure; the own equations agree
with it at 7 random states (8 pairs, 1.5e-15).

## Checks that failed or could not fire

- 1.10 noise test, T2b: the float32-rounded solve moves s by 1.2e-9, the linear projection from i.i.d. matrix noise
  gives 1.3e-7 (ratio 0.01, bar 0.1 to 10). By the rule written before the run, the projection is not trusted at 1.10.
  The response to noise is linear (r = 3.775 per unit eps from 1e-10 to 3.4e-8), componentwise noise and noise only on
  inexact float32 parts also move s about 90 times more than float32 rounding does. The cause is open. The check passes
  at the planted mini BS (0.18) and at T10 (0.24).
- T1 `kappa` is not seen at T10 at L = 60 (shift 1e-14: phi(60) = 8.8e-13); it fires at L = 40 (7.5e-4).
- The planted mini BS misses 1e-6 at L = 40 (1.44e-6) and meets it for L >= 50 (<= 4e-8); the reference omega is a
  six-digit print (a 5e-7 rounding of omega moves Im s by 5e-7).
- R3 `cdrift` is caught by c6 only; `bglam` cannot fire on the Lam = 0 planted star.
- Newton from five starts finds one zero. It does not exclude a second zero in the box.

## Recommended tasks

1. **Winding count of the box with the independent code.** What: argument principle for the bordered determinant of this
   collocation problem on the boundary of Re s in [5e-5, 1.5e-4], Im s in [0.018, 0.020] at 1.30 and the 1.10 box, with
   a count per box. Why: this run reproduces a zero; it does not count zeros. Criteria that can fail: the planted mini
   BS mode counted once in a box around -5.35e-5 + 0.1195 i; a box with no zero counts 0; a mutation (`qsign`) moves or
   removes the planted count; the count at 1.30 is 1. Depends on: #501.
2. **Independent re-solve of the two backgrounds.** What: own static-star solver reproducing omega and M of the 1.30 and
   1.10 snapshots. Why: the background is the largest common input; the ODE residual cannot see a wrong star that
   satisfies the ODEs. Criteria: omega and M within 1e-8 of the snapshots; a planted star with Lam != 0 first (not
   obtained here: `own_star` found no central amplitude for T10, `logs/background/own_t10.log`); the `bgq` and `bglam`
   mutations of its ODEs shift omega or M by more than the bar. Depends on: #501.
3. **Cause of the float32 gap at 1.10.** What: why float32 rounding of the assembled matrix moves s 100 times less than
   noise of equal rms at (L = 50, N = 451). Why: it decides whether T2b is a bad proxy or the float64 roundoff bound is
   unestablished. Criteria: a named mechanism with a prediction of the ratio at the mini BS (0.18), T10 (0.24) and 1.10
   (0.01) within a factor 2; a mutation that removes the mechanism restores a ratio in [0.1, 10]. Depends on: #501.
4. **Same code at l = 3 (and the other l = 2 zeros).** What: run `--ell 3` at both stars on the same grid after a
   planted l = 3 check on the mini BS. Why: Paper II quotes more than one zero. Criteria: planted l = 3 mode reproduced
   to 1e-6; `ell` mutation fires; grid spread bars as here. Depends on: #501, task 1 for counts.

