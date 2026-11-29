# The D = 5 small-B throat speed with the mode removed, declared (#431)

Script `throat_drift_modefree.py` (coordinator), output of record `throat_drift_modefree_output.txt`. Stored runs only (`I273-win`,
`I392-win`, `I393-win`, `I255-dh610`); criteria declared in negative-mass-raw `I431-mac`'s README (35b4780b) before the run.

**With each pair mean's share of the unstable mode removed (#393's form, now declared) and the static throat's drift subtracted
(#392), the mean speed over t = 8 to 14 converges at second order over three h at B = 0.01 and 0.014 (observed order 2.06, 2.01), and
its exponent against B is 2.167 (B = 0.01 to 0.014), 2.442 (0.014 to 0.03) and 2.874 (0.03 to 0.04), each the same at two or three h
to 0.001. The exponent rises with B from near the linear theory's 2 (numerical evidence).**

| B | V, hk = 1 | hk = 2 | hk = 3 | α_B (hk 1, 2, 3) |
|---|---|---|---|---|
| 0.01 | 4.28992e-5 | 4.29226e-5 | 4.29282e-5 | −0.18, −0.70, +0.71 |
| 0.014 | 8.89382e-5 | 8.89862e-5 | 8.89981e-5 | −0.53, −0.66, −0.65 |
| 0.03 | 5.72130e-4 | 5.72391e-4 | — | −0.39, +0.12 |
| 0.04 (δ = 1e-10) | 1.30795e-3 | 1.30845e-3 | — | −0.034, −0.042 |

- PL, ORD (both B) and EXP (three intervals) pass; the mutation `no_mode` (#392's reading) fails every check except PL.
- α at δ = 1e-12 is of order one and varies from h to h, as a roundoff offset of p*ₕ in units of δ would. At B = 0.04 with δ = 1e-10 it
  is −0.03 to −0.04, smaller but not 100 times smaller. So part of α may be a physical, non-polynomial part of r(τ) that the fit form
  shares with odd(t). #432 (pairs at δ = 1e-10 at B = 0, 0.01, 0.014) tests this.
- The speed here is the mean over t = 8 to 14, not #255's fitted ṙ∞, so 2.874 at B = 0.03 to 0.04 is not #255's 3.16 at B = 0.04 to 0.1.

## What it changes

#273's and #392's exponents (2.24 to 2.54 between B = 0.01 and 0.014) carried the mode share and were h-dependent. With it removed the
small-B exponent is 2.17, near the linear B² (#272, #325), and rises to 2.87 by B = 0.04: a crossover, not one power law, as at D = 6
(#325, #352).
