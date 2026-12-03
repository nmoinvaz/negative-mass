# #535: the true Yukawa tail as the outer condition of #529's star solver and #501's polar zero solver

Status words: *checked symbolically* for the tail form, *numerical evidence* for every zero and shift. Nothing here is
proved or certified. Proposed text only; no other file was changed. Every number below is in `indep_tail535_output.txt`,
produced by `indep_tail535_record.sh` from the logs of negative-mass-raw `I535-rpi5` (README there: bars and mutations
written before the runs, predictions, independence record, results). `indep_tail535_graph.py` draws the planted sweep.

## Result

The tail u = -k - (1 - M (2 omega^2 - 1) / k) / r, with k = sqrt(1 - omega^2), is the first term of the exterior
expansion of the scalar's equation. It is in both solvers as an option (`true1`), with the old condition u = -k - 1/r
as the default. On the planted mini star it brings the zero to within 5e-9 of #6's six-digit value, the resolution of
that print. On the real stars at the snapshot radii it moves #501's l = 2 zeros by at most 3.5e-13 in s, with Re s > 0.
The `flat` and `nolog` exterior variants still move the stored-radius 1.10 zero, by 1.4e-7 and 4.8e-8. One registered
check missed (A5, below), and its premise failed.

| acceptance (issue #535) | checks | result |
|---|---|---|
| tail form agrees with the field equation's expansion | C1, C1b, C2, C3, C4 | met: 4.8e-16 over 12 points (bar 1e-13); c1 within 2.3e-7 of the integrated equation at nine cases; all mutations fire |
| planted zero moves toward #6's as the outer radius grows, and less with the true tail | C5, C6, C7 | met in the registered form: C6 true1 7.8e-6 falling to 5.0e-9 over L = 20 to 50; C7 true1 / yukawa 0.04 to 0.10 (bar 0.15), 5.0e-9 at R = 60 against 3.9e-8; wrong forms fire |
| real zeros move by at most 1e-6, Re s > 0 | A2t, A2s, A2p | met: 9.2e-16 to 3.5e-13 against #533, 8.3e-10 to 1.4e-9 against #501; Re s 1.4415e-4 (1.10), 9.927e-5 (1.30) |
| `flat` and `nolog` still fire | F1 | met: 1.449e-7 and 4.755e-8 against the bar 1e-8 |
| wrong sign of M moves the zero further than the true tail (registered) | A5 | NOT MET at three of four settings: 0.63, 0.59, 0.00 where both shifts are at most 3.5e-13; met at 1.30 (50, 451), 1.90 |

The registered reading of "moves toward #6's as the outer radius grows" did not hold for the star radius R. Below R = L
the exterior continuation acts and the distance to #6's zero rises with R for every tail (dev data, before any real
zero); C7 became a ratio of true tail to old tail, and C6 (the polar radius L) carries the monotone reading. At R >= L the
distance is flat at the floor (5.0e-9 true tail, 3.9e-8 old tail, R = 50, 55, 60).

The shifts of the real zeros, one tail variable at a time, against #533's zero (old tail on both solvers):

| star | (L, N) | s with the true tail | abs(tt - yy) | abs(ty - yy) | abs(yt - yy) | abs(msign - tt) | A5 ratio |
|---|---|---|---|---|---|---|---|
| alpha_0 = 1.30 | (60, 541) | 9.926840804475e-05 + 1.906807430485e-02i | 3.950e-15 | 3.046e-15 | 8.004e-16 | 2.500e-15 | 0.63 |
| alpha_0 = 1.30 | (50, 451) | 9.926840118150e-05 + 1.906807428647e-02i | 1.757e-13 | 0 | 1.757e-13 | 3.337e-13 | 1.90 |
| alpha_0 = 1.10 | (50, 451) | 1.441502271201e-04 + 5.283094725089e-02i | 9.162e-16 | 6.117e-16 | 9.816e-16 | 5.420e-16 | 0.59 |
| alpha_0 = 1.10 | (60, 541) | 1.441483979905e-04 + 5.283094434879e-02i | 3.489e-13 | 3.490e-13 | 4.660e-16 | 1.327e-15 | 0.00 |

`tt` is the true tail on the star and in the polar Robin row, `ty` on the star only, `yt` in the row only, `msign` the
true tail with M reversed in the row. The snapshot stars end at R = 60 (1.10) and 72.43 (1.30), at or beyond L, so the
analytic exterior is not used. The row's rho - u_bg is (k_p - k_bg) + (c1_p - c1_bg) / r; under the old tail
c1_p = c1_bg and the c1 term cancels, and under the true tail it survives as +0.071 (1.10) and +0.186 (1.30), a
correction that the zero does not resolve. The largest star-side change, 3.5e-13, is at 1.10 (60, 541), where R = L.

Where the star's exterior acts (the stored-radius stars, #529's mesh radius R = 47.62 < L = 50 at 1.10):

| what | value |
|---|---|
| true tail against old tail, stored-radius 1.10 star | 8.690e-10 (d Re -7.852e-10, d Im -3.724e-10) |
| post hoc: `msign` against the true tail | 1.739e-9 |
| post hoc: `msign` against the old tail | 8.695e-10 |
| T1: stored-radius against snapshot-radius star, true tail, 1.10 | 2.476e-10 |
| T1, old tail, 1.10 | 7.925e-10 |
| T1: true tail, 1.30 (R = 64.18, L = 60) | 2.802e-10 |
| F1 `flat` against the true baseline (old tail: 1.456e-7) | 1.449e-7 |
| F1 `nolog` against the true baseline (old tail: 1.397e-7) | 4.755e-8 |

The wrong sign of M moves the stored-radius zero 2.00 times as far from the true-tail zero as the old tail does. The
shift is linear in c1 there: yukawa -1, true -0.338, msign -1.66 (1.10), the last two at equal distance from yukawa.
That is the registered estimate of A5 (2, range 1.2 to 4), reached where the shift is above the resolution. It was
computed after A5 failed, has no bar, and is not part of the acceptance.

## What an error bar is here

abs(s_a - s_b) is a shift between two outer conditions under one solver at one (L, N); the discretization error cancels
to first order. It is neither an estimator range nor a rigorous enclosure. The distances to #6's s6 are distances to a
value printed to six digits (Re within 5e-10, Im within 5e-9), so they show agreement only to about 5e-9. The spreads in
C6c and C7c, and the F1 shifts, are spreads over a choice (L, R, exterior form), not errors. At the snapshot radii the
shifts are 1e-15 to 3.5e-13, six or more orders below the bar. The last Newton step is 7e-16 at 1.10 (50, 451). Which
shifts are real and which rounding was not separated, except that `ty` or `yt` reproduces `tt` where one side is the whole
effect (1.30 (50, 451), 1.10 (60, 541)); those two are deterministic.

## Proposed text (not applied)

> The outer condition u = -k - 1/r was replaced by the first two terms of the exterior expansion,
> u = -k - (1 - M (2 omega^2 - 1) / k) / r, in the star solver and in the Robin row of the l = 2 perturbation. The
> tail form was checked symbolically against the field equation and numerically by inward integration. On a planted
> star whose zero is sensitive to the outer radius it brings the zero to the resolution of the reference (5e-9). On the
> real stars at alpha_0 = 1.30 and 1.10 the l = 2 zeros move by at most 3.5e-13 in s, because the outer radius of the
> stars is not smaller than the outer radius of the zero solver. Where it is smaller, the true tail moves the zero by
> 8.7e-10. The two codes share the model, the first-order formulation and the exterior field equation.

## What the two codes share

Model and constants; the first-order formulation; #501's perturbation equations, Newton and counter (the same code on
every variant, so a wrong perturbation equation shifts all zeros alike); the scalar's equation in the exterior, which
is the equation the tail solves. The tail is derived here by sympy and coded twice, `indep_star529.tail_u` and
`indep_polar501_bg.tail_coef`; C1 tests each against sympy and C2 against an integration of the equation, C3 compares the
star solver's action-generated ODE with the Riccati form. #6's s6 is a printed number used as the reference. `polar_solver.py`,
`compact_polar*.py`, `winding2*.py`, `background.py` and `boson_star.py` were not opened or imported.

## Checks that failed or could not fire

* A5 failed at three of four settings (0.63, 0.59, 0.00). At 1.10 (50, 451) and 1.30 (60, 541) every shift is 1e-15 to
  4e-15. At 1.10 (60, 541) abs(tt - yy) = 3.49e-13 is a star-side change (`ty` equals it, R = L), while the row's own
  shifts are `yt` 4.7e-16 and `msign` 1.3e-15 (ratio 2.8; at that size the comparison may be rounding). A5 sets a row
  change against the whole shift, so it cannot fire there. The criterion was not changed.
* The predictions for abs(tt - yy) were 1e-7 (1.10) and 3e-7 (1.30), range floors 1e-8 and 3e-8: missed by five to six
  orders. The prediction scaled #533's `nolog` shift, which is an effect of the star's exterior (L > R), as if it were an
  effect of the Robin row. abs(ty - yy), predicted 1e-10 (floor 1e-12), is below range at all four settings. abs(yt - yy)
  is within 10 % of abs(tt - yy) at two of four settings, where both are above rounding. F1 `flat`, F1 `nolog` and T1
  were inside their ranges.
* The nolog shift is 0.34 of the old tail's, consistent with a shift linear in the dropped c1 term (-0.338 against
  -1). That reading was not tested.
* C6b and C7b cannot tell a true-tail zero from #6's below about 5e-9; true1 and true2 are both 4.9e-9 to 5.0e-9 there,
  so the floor is the print or the solvers' common discretization, not the tail. `true2` is the better planted form by
  C7a (ratio 0.002 to 0.005) and C7c, and is not needed at the real stars.
* The graph `graph/indep_tail535_planted.svg` was viewed in light mode in headless Firefox after the results were written;
  a callout overlapped two series and was moved. Dark mode was not viewed.
* A correction on the issue: the progress post gave 1.45 to 2.45 for the C7a ratios of `msign`; the log has 0.99 to 2.45.
  The post was edited in place with a note.
* Mistakes in the session: a stray `rm -f` of a constant path in a development shell; a development launcher that waited on
  its own output, stopped by its PID; lane scripts not executable at the first scratch test; `--box -1,0,-1,1` read as
  options, found before stage 2 and changed to `--box=-1,0,-1,1`.

## Recommended tasks

1. A registered A5 at settings where the star's exterior acts: the 1.10 stored-radius star at L = 50, and 1.30 at
   L > 64.18, with `msign` against the true tail and the old tail. The post hoc ratio at 1.10 is 2.00.
2. Nothing else in the chain needs the tail: at the snapshot radii the real zeros do not feel it (3.5e-13), and at the
   stored radius the true tail moves them by 8.7e-10, below the 1e-6 bar and below the 1.4e-7 of the exterior variants.
   Which exterior continuation beyond R is right is a separate question from the Robin tail.
