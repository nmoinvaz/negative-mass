# The D = 5 small-B throat speed at a third h (#393)

Scripts `throat_drift_h3.py` (the runs) and `throat_drift_h3_analyze.py` (the reading; coordinator), output of record
`throat_drift_h3_analyze_output.txt`. Runs on surface-laptop-4, raw `I393-win` (6aa8cc26); the hk = 1, 2 pairs are #273's (`I273-win`)
and #392's (`I392-win`). Criteria declared in `I393-win`'s README before the runs.

**As declared, the test fails: the subtracted speed of #392 does not converge over the three h (B = 0.01: 5.48e-5, 4.16e-5, 4.78e-5),
and the exponent of the Richardson speed between B = 0.01 and 0.014 is 2.27 from h = 0.00354, 0.00177 and 0.66 from 0.00177,
0.000884 (error 1.61, bar 0.1). Post hoc, the cause is the pair mean's share of the unstable mode. With that share removed, the speed
converges at second order and the exponent is 2.167 at every h.**

## Runs

- Family G at D = 5, h = 0.000884 (hk = 3), B = 0, 0.01, 0.014: bisected to hi − lo 8.05e-13 to 8.06e-13 in 34 runs each with no stop,
  pairs p*ₕ ∓ 1e-12 stored (RUNS passes). p*ₕ = 9.010e-6 (B = 0; a truncation-sized threshold, falling by 4 per halving), 1.0213e-4
  (B = 0.01), 1.9175e-4 (B = 0.014). 2 h 37 min for the three lanes; 0.32 GiB per job.

## Results as declared

| B | V, h = 0.00354 | 0.00177 | 0.000884 | observed order |
|---|---|---|---|---|
| 0.01 | 5.475e-5 | 4.162e-5 | 4.784e-5 | none (the differences change sign) |
| 0.014 | 9.254e-5 | 8.305e-5 | 6.742e-5 | −0.72 |

V is #392's subtracted speed, (dr(14) − dr(8))/(τ(14) − τ(8)) with dr = r_B − r_0. REXP fails: 2.268 (hk 1, 2) against 0.655
(hk 2, 3). The mutations `no_sub` and `p_one` move it (2.10 and 2.95 apart). PL, the planted V₀ + ch², passes.

## Why (post hoc, gates nothing)

- Every pair is readable over the window: |odd| ≈ 1e-4 at t = 14 at every h, and above 3e-4 only from t = 14.2 to 14.7.
- B = 0's r(8) − 1 converges cleanly: −9.14e-5, −2.28e-5, −5.69e-6, ratios 4.0 and 4.0. Its mean speed over t = 8 to 14 does not:
  −2.12e-5, −1.09e-5, +5.47e-6.
- A fit r = a + bτ + cτ² + α·odd on t = 8 to 14 lowers the rms by 10 to 2000 times (B = 0: 8.5e-6 → 2.8e-8). The pair means carry the
  unstable mode at α = −0.77 to +0.71 times the pair's odd part. That is p*ₕ's roundoff offset from the tuned member, in units of δ = 1e-12.
  #227 found the D = 5 threshold fixed by roundoff to about 2e-13, and #284 found the same effect at D = 4, at 0.5 % to 4.9 % of δ. α varies
  from h to h and B to B like a realization, and its share of the window speed, 4e-6 to 1.6e-5, is as large as the h-differences.
- With α·odd removed from r_B and r_0:

  | B | V, h = 0.00354 | 0.00177 | 0.000884 | observed order | Richardson (hk 1, 2) | (hk 2, 3) |
  |---|---|---|---|---|---|---|
  | 0.01 | 4.28992e-5 | 4.29226e-5 | 4.29282e-5 | 2.06 | 4.29304e-5 | 4.29300e-5 |
  | 0.014 | 8.89382e-5 | 8.89862e-5 | 8.89981e-5 | 2.01 | 8.90022e-5 | 8.90021e-5 |

  The exponent between B = 0.01 and 0.014 is 2.167 from either pair of h and at each h alone.

## What it changes

- #273's and #392's small-B exponents (2.24 to 2.54 between B = 0.01 and 0.014) carry this contamination. The mode-removed reading puts
  the D = 5 speed between B = 0.01 and 0.014 at B^2.17, near the linear theory's B² (#272, #325) and well below #255's |B|³. That is
  post hoc and rests on one fit form. The follow-up declares it as a test.
- The B = 0 subtraction of #392 removes the truncation offset of r. Here the truncation part of the speed converges by itself, and the
  realization's mode does not subtract out, because its α differs between B and B = 0.

## Recommended tasks

1. *The mode-removed reading, declared.* (Done in #431, [`throat_drift_modefree.md`](throat_drift_modefree.md): passes; exponents 2.167, 2.442, 2.874.) What: fit and remove α·odd (the form above, window t = 8 to 14) at B = 0.01, 0.014, 0.03,
   0.04 and at hk = 1, 2, 3 where stored; a planted pair with a known α and a known drift through the same fit first. Why: here it was
   found after the declared test failed. Acceptance: the observed order in (1.5, 2.5) at each B with three h; the exponent between
   adjacent B with error below 0.05; the planted α and drift recovered to 1e-3 relative. Stored runs only.
2. *A second realization.* What: the pair at δ = 1e-10 at hk = 2 for B = 0.01 (larger δ, so α·δ-offset is relatively smaller), read
   both ways. Why: if the offset is the cause, the mode share falls 100 times. Acceptance: |α| below 0.01 at δ = 1e-10, and its
   mode-removed V within 1e-8 of this note's.
