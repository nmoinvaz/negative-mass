# The D = 5 small-B pairs at δ = 1e-10: testing #393's roundoff-offset reading (#432)

Script `throat_drift_delta10.py` (coordinator), output of record `throat_drift_delta10_output.txt`. Runs on surface-laptop-4, raw
`I432-win` (f139982d); the δ = 1e-12 pairs are #273's and #392's. Criteria declared in `I432-win`'s README before the runs.

**As declared, the test fails: at δ = 1e-10 the pair means carry α = −0.031 of the odd part at B = 0.01 (bar 0.01), and the
mode-removed speed differs from #393's by −5.1e-8 (bar 1e-8). The cause is the window: at δ = 1e-10 the odd part reaches 1.3e-2 by
t = 14, so the mode's own second order enters the fit. With an odd² term (post hoc), α at δ = 1e-10 is 0.0100 and 0.0101 times its
δ = 1e-12 value at B = 0.01 and 0.014, the ratio of the δ: one absolute offset of p*ₕ divided by δ. That supports #393's reading.**

| B | α, δ = 1e-12 | α, δ = 1e-10 (declared fit) | α, δ = 1e-10 (with odd²) | ratio | β (odd²) |
|---|---|---|---|---|---|
| 0 | −0.3729 | −0.0356 | −0.0104 | 0.028 | −1.72 |
| 0.01 | −0.6975 | −0.0311 | −0.0070 | 0.0100 | −1.66 |
| 0.014 | −0.6647 | −0.0293 | −0.0067 | 0.0101 | −1.59 |

- RUNS passes: the bisections are bit-identical to #273's and #392's (same code, same machine), so both pairs share one p*ₕ. Its
  offset from the true threshold is then one absolute number, and α = offset/δ must scale as 1/δ, which it does to 1 % at B > 0.
- β is nearly the same at every B: the mode's own second order, not a realization effect. At B = 0 the ratio is 0.028, not 0.010; there
  the polynomial and odd² parts are less well separated (its δ = 1e-12 window has the smallest odd part).
- With β odd² removed too, V at δ = 1e-10 differs from δ = 1e-12's mode-removed V by +1.6e-7 (B = 0.01) and +3.2e-7 (0.014): the
  second-order removal is not exact over a window that reaches |odd| = 1e-2. The δ = 1e-12 readings (#431) stay the record.
- The mutation `same_delta` (the δ = 1e-12 pairs read as if 1e-10) fails ALPHA, as declared.

## What it changes

#431's mode-removed exponents stand, and their α is now identified as p*ₕ's roundoff offset in units of δ (at B > 0). A cleaner test
would read δ = 1e-10 pairs on a window ending where |odd| < 1e-3 (t ≤ 11.5 here), with the conditioning that window allows.
