# The roundoff floor of the D = 5 settled mass at half #246's finest h (#300, the D = 5 part)

Script `settled_mass_d56_fine.py` (coordinator), output of record `settled_mass_d56_fine_output.txt` (`analyze`). Runs on
surface-laptop-4, raw `I300-win` (9849248e), criteria declared there before the runs.

**At k = 3 (h = 0.000884), the D = 5 roundoff floor is approached, not reached. #246's ratio of the 2⁻⁵² scatter to the h-difference
is R = 0.47 for S and 0.26 for G, against 0.003 to 0.12 at k = 2. M_AH still converges at second order, and so does the plateau:
observed order 1.97 (S) and 2.01 (G) from k = 1, 2, 3.**

## Runs

- p*ₕ bisected at h = h(k=2)/2 to hi − lo = 6.3e-15 (S) and 6.0e-15 (G), with no stop, inside #246's k = 2 value ∓ 4 |p*(k=1) − p*(k=2)|.
  p*ₕ = 4.50512e-6 (S; k = 2: 1.80209e-5, the ratio 4.0 of a truncation-sized p*) and 0.0106898 (G; k = 2: 0.0107157).
- #246's job unchanged at δ = 1e-8, K = 28: the noise-free run and #246's five ulp-noise realizations, all at the chain's limit
  (e^{−f} to 4.02e8).
- Peak memory per job on the laptop: S 11.5 GB, G 13.8 to 17.1 GB. Both lanes together reached 22.5 GiB of working set, and free memory
  fell to 0.05 GiB at one sample; nothing failed. The README's estimate (about 10 GB for both lanes) was wrong.

## Results

| family | window x⁺ − x⁺_f | E(k = 2 vs 3) | 2⁻⁵² scatter (u = 1, three seeds) | u = 64 | R | 2²⁰ / 2⁻⁵² |
|---|---|---|---|---|---|---|
| S | [0, 1.5] | 7.32e-5 | 3.43e-5 | 3.03e-5 | 0.469 | 82.5 |
| S | [1.5, 3] | 7.31e-5 | 3.43e-5 | 3.03e-5 | 0.469 | 82.4 |
| S | [3, end] | 7.36e-6 | 6.20e-7 | 4.12e-7 | 0.084 | 819 |
| G | [0, 1.5] | 1.54e-4 | 3.95e-5 | 1.96e-6 | 0.257 | 121 |
| G | [1.5, 3] | 1.54e-4 | 3.96e-5 | 1.97e-6 | 0.257 | 122 |
| G | [3, end] | 2.30e-5 | 2.04e-6 | 3.70e-7 | 0.089 | 603 |

| family | plateau k = 1 | k = 2 | k = 3 | observed order | Richardson (k = 2, 3) |
|---|---|---|---|---|---|
| S | 0.145837524 | 0.145859036 | 0.145864525 | 1.971 | 0.145866355 |
| G | 0.263842956 | 0.263923719 | 0.263943710 | 2.014 | 0.263950374 |

- **The issue's test (R ≥ 1) is not met at k = 3.** The scatter stays near its k = 2 size while E falls by 4 per halving, so R grows
  about 4 times per halving: from #246's at most 0.12 to 0.47 and 0.26 here. One more halving (k = 4) would put S at about 1.9 and G at
  about 1.0. That needs about 4 times the memory per job, 46 GB (S) to 68 GB (G), more than any free machine has.
- RNR passes: the 2²⁰ dose moves M by 82 to 819 times the 2⁻⁵² scatter (bar 10). The mutation `rnr_swap` fails RNR, and `e_coarse`
  (E from k = 1 against 2) lowers R to 0.12 and 0.063, flipping G's verdict.
- The scatter is not monotone in the dose at the realizations run. G's u = 64 scatter (2.0e-6) is 20 times below its u = 1 scatter
  (4.0e-5, the largest of three seeds). One seed per dose cannot separate dose from realization. #285 found that each realization
  carries its own p*ₕ, which fits.
- The settled values move by +5.5e-6 (S) and +2.0e-5 (G) from k = 2 to 3, within #246's h-error bars. The Richardson values above are
  extrapolations with the observed order near 2, not enclosures.

## D = 6

Not run. #246's D = 6 G job needs 0.80 GiB at k = 0 and 2.77 GiB at k = 1 (Mac), a factor 3.4 per halving, so k = 3 needs about
33 GiB per run (#300's comment). It waits for a machine with about 40 GiB free (follow-up issue).

## Proposed text (not applied)

- `settled_mass_d56.md`, after "The roundoff floor of #226 is **not reached** … (ratios 0.003 to 0.12, below).": "*Update from #300*
  (`settled_mass_d56_fine.md`): at half the finest h (k = 3) the D = 5 floor is approached, R = 0.47 (S) and 0.26 (G), and the plateau
  still converges at second order (1.97, 2.01)."
