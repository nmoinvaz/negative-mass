# The D = 5 static throat's drift at B = 0, subtracted from #273's small-B speeds (#392)

Scripts `throat_drift_b0.py` (the runs) and `throat_drift_b0_sub.py` (the analysis), both coordinator's; output of record
`throat_drift_b0_sub_output.txt`. Runs on surface-laptop-4, raw `I392-win` (ee06fb3c), criteria declared there before the runs.

**Subtracting the B = 0 pair removes the h-dependence of the small-B offset but not of the speed. dr = r_B − r_0 at t = 8 agrees
between h = 0.00354 and 0.00177 to 0.05 %, yet the subtracted speed over t = 8 to 14 differs by 31 % (B = 0.01) and 11 % (0.014). So
SUB and EXP fail as declared: the exponent between B = 0.01 and 0.014 is 2.05 at the finer h and 1.56 at the coarser, with an error
of 0.25 against the bar of 0.1.**

## Runs

#255's bisection and pair at B = 0 with the bracket (0, 2e-3). On the grid the B = 0 threshold is truncation-sized, not 0: p*ₕ(0) =
5.77e-4 at h = 0.00707 (B = 0.01: 6.70e-4). Both jobs rc 0, hi − lo 9.3e-13, no stop.

## Results

| | h = 0.00354 | h = 0.00177 |
|---|---|---|
| B = 0: own mean speed, t = 8 to 14 | −2.12e-5 | −1.09e-5 |
| B = 0: r − 1 at t = 8 | −9.14e-5 | −2.28e-5 |
| B = 0.01: subtracted speed (unsubtracted) | 5.48e-5 (3.36e-5) | 4.16e-5 (3.07e-5) |
| B = 0.014: subtracted speed (unsubtracted) | 9.25e-5 (7.13e-5) | 8.30e-5 (7.21e-5) |
| B = 0.03: subtracted speed (unsubtracted) | 5.81e-4 (5.59e-4) | 5.85e-4 (5.74e-4) |

- PL passes. SUB passes at B = 0.03 (−0.7 %) and fails at 0.01 (+31.5 %) and 0.014 (+11.4 %). EXP fails: 2.05 (h = 0.00177), 1.56
  (h = 0.00354), error 0.25. The mutation `no_sub` fails SUB at B = 0.01, as declared.
- The B = 0 pair's own speed halves with h (first order in h), while its offset r − 1 falls by 4 (second order). The B = 0 member
  sits at its own threshold, a different ghost amplitude from the small-B members' (5.8e-4 against 6.7e-4 at h = 0.00707). So its
  drift is not the small-B members' truncation drift, and the two do not add: the subtraction fixes the offset and not the slope.
- Exponents of the subtracted speed, finer h: 2.05 [0.01, 0.014], 2.56 [0.014, 0.03], 2.41 [0.01, 0.03]. At the smallest B they lie
  near the linear 2, but not at the precision the issue asked for.

## Recommended task

1. *A third h at small B.* (Done in #393, [`throat_drift_h3.md`](throat_drift_h3.md): the declared three-h test fails because the pair
   means carry the unstable mode at p*ₕ's roundoff offset; with it removed post hoc the exponent is 2.17.) What: #273's B = 0.01 and 0.014 and this B = 0 at hk = 3 (h = 0.000884; about 2.5 h per job on the
   laptop), and the subtracted speed's Richardson value in h. Why: the subtracted speed at B = 0.01 moves by 31 % between the two h,
   and its order in h is unknown. Accept: the observed order from three h, and the Richardson exponent [0.01, 0.014] with an error
   below 0.1. Depends: #392.
