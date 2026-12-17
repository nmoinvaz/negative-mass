# #557: energy balance of the l = 2..5 growing modes (proposed text, not applied)

Raw output: negative-mass-raw `I557-rpi5` (README declares every check and bar before the runs).  Code: `energy557_*.py` in this
directory.  The tables below are in `energy557_table.txt`, `energy557_collect.txt` and `energy557_summary.txt`; they are produced by

```
python energy557_summary.py --dir=~/Source/negative-mass-raw/I557-rpi5/real/none
python energy557_table.py   --dir=~/Source/negative-mass-raw/I557-rpi5/real/none
python energy557_collect.py --raw=~/Source/negative-mass-raw/I557-rpi5
```

## Result

At all 21 modes of #554/#556 the canonical energy E of the real-axis eigenfunction is negative, and the golden-rule rate
Re s = -4 L_out / (2 |E|) reproduces the known Re s to 0.8 % (0.9999 to 1.0079, nine l = 4, 5 modes 0.9999 to 1.0033).  The rate
falls with frequency because the squared radiative amplitude per unit energy falls faster than the flux factor sigma^2 rises.
The negative sign of E sits in the phantom scalar (kinetic plus gradient-and-potential parts, 0.75 to 1.00 of E, 0.985 to 0.997 for
sigma >= 0.21); the metric part is at most 2 % of E except at the lowest frequencies, and the cross part changes sign.

## What is derived and what is checked

* The polar second-order rows (`energy557_linearize.py`) are self-adjoint and the Noether pair (e, j) with
  d_t e + d_r j + u_t (P u) = 0 holds exactly (*checked symbolically*, `energy557_current.py`).  On Re(u e^{st}) it gives
  2 eta e_H + d_r j_H = 0, hence 2 Re s E(<R) + F(R) = 0.
* Identity gate at three of #6's zeros, five radii each (*numerical evidence*): max relative residual 9.4e-8 (l = 2 s1), 7.8e-8
  (l = 3 c01), 2.7e-5 (l = 3 c03, Re s 3.05e-8), bar 1e-4.  `drop_H0F`, `swapFG`, `noH0p` fail at 0.11 to 1.8.  The zeros polish to
  Re s 9.92681e-5, 4.18044e-5, 3.05387e-8; they differ from the stored values in the sixth digit of Re s (2.6e-6, 1.2e-6, 1.5e-6
  relative), within the noise of #6's D at the polish stop (|D| 1e-9 to 1.6e-8).
* Planted toy: P1 identity and exact rate to 1.4e-14, signs as declared.  The golden rule needs the factor 4 (L_e = 4 L_out: on the
  real axis the outgoing component carries half the emitted amplitude); error 4.4 %, 1.75 %, 1.09 % at g0 = 0.1, 0.05, 0.025.  The
  error falls with g0 but more slowly than g0^2; the cause is not identified.  `drop_cross`, `inL`, `noBW` fail.
* Real-axis map from #554's y to (H0, H1, H2, K, F, G): the six rows hold on the mapped fields to 1.2e-7 at every node of all 21
  modes (R0, bar 1e-6), so the same check compares #554/#501's coefficient code with the rows shared by #6.  `swapab`, `c2`, `noH0p`,
  `noi`, `csign` fail at 0.26 to 1.5.

## Acceptance (declared in the raw README before the l = 4, 5 modes were read)

| item | result |
|---|---|
| A1: predicted/known Re s within [1/3, 3], E < 0, E settled, at 11 of 12 known l = 2, 3 modes | 11 of 12 (met at the limit); the 12th, 110l2n3, has ratio 1.0000 and fails only the settled test |
| O: order of the four 130 l = 3 rates | met: 4.18e-5 > 1.36e-6 > 3.05e-8 > 2.42e-9, predicted 4.21e-5, 1.36e-6, 3.05e-8, 2.42e-9 |
| `Ecut3` (E inside the scalar tail) must fail A1 | fails: 6 of 12, O fails |
| `noBW` (L_out in place of 4 L_out) must fail A1 | fails: 0 of 12 |
| `drop_H0F` (sensitivity, no criterion) | 11 of 12, ratios 0.999 to 2.095: A1 cannot see this mutation, the identity gate does |

The settled test (spread of E over R_E + (-3, 0, 3, 6) at most 10 %) failed at 110l2n3 because the outward carry degrades
beyond about r_edge + 36 when the slowest scalar sideband decays at kappa = 0.104.  The probable cause is the roundoff-grown partner
of the faster sideband (rate 0.99, 1e-16 e^{36} of order 1); this was not tested.  E(<R) is constant to 3e-5 between R = 32.8 and 48.1 and then jumps at R = 51.1 and 54.1
(`real/none/110l2n3.npz`).  The rule R_E = r_edge + max(12, ln(1e3)/(2 kappa)) is unchanged.  130l4n4, also near threshold, has
spread 1.0e-2.

## Flux constant

L_out / (|W_in|^2 sigma^2 (l+2)!/(l-2)!) = 6.216990e-4 = 1/(512 pi) at all 21 modes, to 4e-10 (`energy557_table.txt`, T2), for
l = 2..5 and sigma 0.019 to 0.56.  Martel and Poisson (arXiv gr-qc/0502028, Eq. 6.16, read at ar5iv) give
<dE/du> = (1/64 pi) (l-1) l (l+1) (l+2) <|Psi_dot|^2>; with the time average 1/2 and |W_in| = 2 |A_out| the constant is
1/(8 64 pi) = 1/(512 pi).  This holds if the Zerilli variable Z of #554 is their Psi_even; that identification is not checked here
(*numerical evidence*, conditional).

## Energy by parts (fractions of E, `energy557_table.txt` T1)

| modes | kin | grad (gradient, potential, w^2 term) | metric | cross |
|---|---|---|---|---|
| sigma < 0.21 (6 modes: 130l2n1, 130l3n1, 130l4n1, 130l5n1, 110l2n1, 110l5n1) | 0.06 to 0.19 | 0.69 to 0.88 | -0.10 to 0.02 | -0.01 to 0.35 |
| sigma >= 0.21 (15 modes) | 0.48 to 0.51 | 0.47 to 0.52 | 0.00 to 0.02 | -0.01 to 0.00 |

The scalar parts are negative at all 21 modes; the metric part is negative at 20 (positive, +0.095 of |E|, at 130l2n1); the cross
part is negative at 11.  The negative-energy field is the phantom scalar, as in the toy.

## Rate against node count (l = 3, alpha_0 = 1.30)

Re s = 2 f Q with f = L_out/|W|^2 = sigma^2 (l+2)!/(l-2)!/(512 pi) (kinematic) and Q = |W|^2/|E| (squared outgoing amplitude per
unit energy; independent of the normalization of the mode).

| mode | sigma | f / f(n1) | Q / Q(n1) | Re s / Re s(n1) |
|---|---|---|---|---|
| 130l3n1 | 0.0397 | 1 | 1 | 1 |
| 130l3n2 | 0.2587 | 42.5 | 7.6e-4 | 3.2e-2 |
| 130l3n3 | 0.3878 | 95.4 | 7.6e-6 | 7.3e-4 |
| 130l3n4 | 0.5126 | 166.8 | 3.5e-7 | 5.8e-5 |

Q falls by 1.3e3, 1e2 and 22 per step, and f rises by 42, 2.2 and 1.7.  This splits the fall into a known kinematic rise and a
collapse of Q; why Q falls with node count is not derived here.

## Not done

* The overlap of the cavity eigenfunction with the l-pole source (why Q falls with n) is not computed.
* E was read at one R_E per mode, with a plateau test; the energy of the scalar tail at the 1.30 star (E(<r_edge + 3)) is not the
  cavity energy (`Ecut3`).
* The toy's golden-rule error floor (1 % at g0 = 0.025) is unexplained.
* Polishing the three zeros stops at |D| 1e-9 to 1.6e-8 after 8 to 10 secant steps.

## Proposed text for the paper

"The conserved energy of the polar perturbation about the phantom star is E = int e dr with e the Noether density of the second-order
action; for a mode with s = -eta + i sigma it satisfies 2 Re s E(<R) + F(R) = 0 with F the flux through the sphere R.  At the 21 modes
of Table X, E is negative and sits in the phantom scalar, and the rate follows the golden rule Re s = 2 L_out / |E| (the factor 4 of
the emitted amplitude on the real axis) to 0.8 %."

*Note from #577 (`energy569.md`, "Update from #577"):* the stored E(<R_E) of 110l2n3 in `energy557_table.txt` is 1.48e-4
too large in magnitude. The outward carry's roundoff-grown solution adds energy beyond the matching radius. Re-read with the
scalar fields continued from r_c, its ratio − 1 is +1.2196e-4 (stored −2.65e-5); 130l4n4 moves from +1.219e-5 to
+1.2386e-5. The table is left as stored. The 0.8 % agreement is unchanged.
