# The D = 4 throat tail of family G at B = 0.01, 0.014, 0.03 (#304)

#291's ensembles (eight bisections of p*ₕ and their pairs p*ₕ ∓ 1e-12 per B and h, D = 4, family G, h = 0.01 and 0.005) at three more
normal amplitudes, run on surface-laptop-4 (raw `I304-win`: 48 groups, every bisection to hi − lo ≤ 9.1e-15, every pair collapsing on
the − side and expanding on the + side; three lanes, 64 min). Scripts: [throat_tail_b.py](throat_tail_b.py) (sets #291's
`throat_tail.py` to the amplitude B and calls it unchanged), [throat_tail_b_jobs.py](throat_tail_b_jobs.py) (the lanes),
[throat_tail_b_analysis.py](throat_tail_b_analysis.py) (the analysis). Outputs of record:
[throat_tail_b_output.txt](throat_tail_b_output.txt) (`analyze --raw=<raw>/I304-win`) and
[throat_tail_b_planted_output.txt](throat_tail_b_planted_output.txt) (`planted`). The method, the declared analysis and the planted
case were written in the raw README before any run of record was read. Every number is *numerical evidence*.

## Answer

**The tail's exponent rises slowly with B and is the same at both h; its late constant is not resolved.**

| B | h | rate × t at t = 10 | rate × t at t = 15 | fit p | late constant c | c / (7.8e-6 (B/0.02)^3.16) |
|---|---|---|---|---|---|---|
| 0.01 | 0.01 | 2.084 | 2.162 ± 0.008 | 2.230 | −8.5e-7 ± 4.0e-7 | −0.98 |
| 0.01 | 0.005 | 2.091 | 2.163 ± 0.011 | 2.207 | −6.3e-7 ± 4.3e-7 | −0.72 |
| 0.014 | 0.01 | 2.101 | 2.224 ± 0.009 | 2.040 | +2.0e-6 ± 0.9e-6 | 0.80 |
| 0.014 | 0.005 | 2.104 | 2.210 ± 0.016 | 2.093 | +1.0e-6 ± 1.1e-6 | 0.41 |
| 0.03 | 0.01 | 2.193 | 2.478 ± 0.001 | 2.068 | +1.8e-5 ± 1.7e-6 | 0.65 |
| 0.03 | 0.005 | 2.194 | 2.465 ± 0.002 | 2.289 | +2.0e-6 ± 2.0e-6 | 0.07 |

- rate × t = −t d ln|v|/dt is the ensemble mean's, with the standard error of the eight members (below 5e-4 at t = 10). The two h
  agree to 0.014 at every B. At t = 15 it rises from 2.16 (B = 0.01) to 2.47 (B = 0.03); #291's B = 0.02 lies between (2.23 at
  t = 13, 2.32 at 16).
- The fit v = A t^(−p) + c over t = 10 to the end of #291's clean window (17.6 to 19.8) gives p from 2.04 to 2.29. Its error bar is the
  spread of the eight members' own fits; the OLS one is far smaller and does not describe the error (the planted case below).
- The constant c is not resolved at this window. At the finer h it is within 1σ of zero at B = 0.014 and 0.03 and negative at B =
  0.01 (1.5σ). At B = 0.03 it falls by a factor 9 between the two h. So the data do not support a late constant that scales as
  B^3.16 (#273, #255): c/prediction is −0.98 to 0.80 and not stable in h.

## Planted truth

#291's `planted_ensemble` (its measured noise and the pairs' offsets of spread 3.41e-14 on the unstable-mode profile of #291's stored
B = 0.02 member) with the speed −A(τ/15)⁻³ scaled by (B/0.02)² plus the predicted constant, through the same window, ensemble mean and
fit: p 3.013, 3.032, 2.998 and c within 8 %, 16 % and 1.4 % at B = 0.01, 0.014, 0.03 (PL passes). The mutation `c_off` fails it at
every B, and `noise10` (ten times the offset spread) at B = 0.014 (32 %). The planted error of c (7e-8 to 4e-7) is 10 to 20 times the
fit's OLS error, which is why the real-data error bar is the members' spread.

## Limits

- The clean window ends at t ≈ 18 to 20 (the ensemble's roundoff rule of #291); a constant of the predicted size is a small part of
  the speed there, and the fit trades it against p.
- D = 4, family G, δ = 1e-12, two h; the planted case tests the estimator with #291's noise model, not the evolution.

## What the other notes should now say

- `throat_tail.md`, recommended task 3: done in #304; the exponent rises slowly with B (rate × t at 15 from 2.16 to 2.47 over B = 0.01
  to 0.03, h-independent), and the late constant is not resolved at the clean window.
- `throat_drift.md` (the B^3.16 of #255's ṙ∞ at D = 5) and #273: the D = 4 tail gives no support for a constant ∝ B^3.16 at t ≤ 20.

## Recommended tasks

1. *A longer clean window at D = 4.* The constant is the speed's value at late times; the window ends where the pairs' roundoff
   offsets dominate (#291). #284 (G's stall past the pair's roundoff floor to t = 40) is the route; at B = 0.03 the constant, if it is
   2.8e-5, would be resolved there. Depends on: #284.
