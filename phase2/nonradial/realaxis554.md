# Real-frequency test of #553's mechanism: widths, delay signs and the sign of g (#554)

Status: **numerical evidence**. Every number below is in `realaxis554_output.txt`, produced by `realaxis554_output.sh` from the runs of
record in the raw folder `I554-rpi5` (negative-mass-raw). Declarations (estimators, leading-order error, bars, amendments) are in that
folder's README, written before the runs of record.

## Result

- At alpha_0 = 1.30 all four growing l = 3 zeros appear as real-axis resonances of the star's own S-matrix with a negative pole
  delay, and the width matches the stored Re s to 8e-6 or better, more than 1000 times inside the declared 2 % bar.
- On c03 (four stars, 1.1750 to 1.1875) and on the upper zero (three stars, 1.0875 to 1.0688) the delay sign is negative at every star
  and g changes sign once, so the classifier says **O1 TOUCH** for both, under all ten numerical variants.
- That is the outcome #553's P3 predicted for c03 and no crossing was found, so H and P3 are not falsified. P3's claim that the
  minimum of Re s is exactly 0 is not tested: no star lies at g = 0.

## Method

The S-matrix is computed by shooting, with no determinant and no root finder: the star's regular interior solutions are integrated
outward (QR per panel), the exterior columns inward from r_far = 110 against #501's tail coefficients, and the Zerilli exterior is the
code's own (Wronskian f (Zc Zs' - Zs Zc') = sigma, checked to 1e-9). With time dependence exp(i sigma t) and s = i sigma, a pole
p = sigma0 + i eta of S gives the delay tau = -d arg S / d sigma = 2 eta / (u^2 + eta^2) + tau_bg. So eta > 0 decays with a positive
delay, and eta < 0 grows with a negative one, and Re s = -eta.

- Width: a full unimodular fit of S (rational factor times exp of a polynomial), started from a variable-projection fit. The stored
  zero is the starting guess only. The sample range runs to 300 w, w = max(|eta|, 1e-6).
- Delay sign: finite differences of arg S near the pole and far from it (E2). The pole part must exceed ten times the difference of
  the two far values to count as valid.
- g: the residue R of the star's field at the pole (five references: the scalar amplitude a at four radii and the scalar amplitude b at one), g = Re[R exp(-i phi0 / 2) i^k] with phi0 the unwrapped background phase and k frozen at the first star. Only the sign
  along a family means anything. The scale of g depends on the reference.

## Error bars

| name | what it is |
|---|---|
| spread | half the range of eta over 27 fit choices of E1.3 (degree 1 to 3, window 30 to 300 w, inner cut 0.5 to 10 |eta|); a spread over fit choices, not a confidence interval and not an enclosure |
| variant spread | half the range of eta over the ten numerical variants of `realaxis554_check.py` (r_m, r_far, Gauss order, mesh, r00); separate from, and larger than, the fit spread |
| rel diff to stored | the S-pole eta against the stored Re s (#550 and #548 at 1.30, #551 for c03, #552 for the upper zero); the two codes share the background snapshots, `tail_coef` and T, c, nothing else |

The leading-order error of the one-pole fit (README, "Leading-order error") is estimated by the fit spread. On the eight PL1 cases the
spread is at least as large as the actual error in every case. The W bar was max(2 % of Re s, 3 spread). The energy balance Re s = L_GW / (2|E|) is **not** tested here, only that the pole's
imaginary part equals the stored Re s.

## Planted truth (PL)

A mass on a string end (PL1) and an oscillator on a string with a wall (PL2), each with eps = +1 (positive energy, damping) and
eps = -1 (negative energy, growing), through the same estimators. All 8 PL1 cases (clean, noise, background phase, neighbor pole)
recover the rate to 5e-10 or better and the sign; the PL2 touch family gives O1 TOUCH and the control family O2 NO SIGN CHANGE, for both
signs of eps. Mutations: `conj`, `rate2`, `noise`, `branch` and `window3` fire. `window` (all windows cut at 3e-2) **missed** the 1 %
bar. The README records the miss and the amendment (a spread gate and the wider `window3`), written before the star runs were read.

## W (alpha_0 = 1.30)

The four resonances (stored Re s 4.18e-5, 1.36e-6, 3.05e-8, 2.42e-9) all pass: eta < 0, delay sign -1 and valid, Im s below
1 - omega = 0.5672. The largest relative difference to the stored Re s is 7.8e-6 (c04); the fit spread there is 1.3e-17, so the
agreement is limited by the two codes' backgrounds, not by the fit. (c01 has a spread of 1.1e-7, 0.3 % of its Re s.) The c04 resonance gives the same result under the ten variants
(variant spread 3.2e-16 of 2.42e-9). The S-pole sigma0 sits 1.4e-10 or less from the stored Im s (on the T stars it sits 0.5e-9 to 7.1e-9 below it, reported, no bar).

## T: the two dips

c03 (`T c03` in the output file): delay sign -1 and valid at all four stars, |eta| > 3 spread, 1 - omega = 0.5777 against
Im s 0.471 to 0.486. g is +2.57e-5, +1.17e-5, -1.29e-6, -2.54e-5. The sign change lies between 1.1781 and 1.1812. Linear interpolation
on that pair puts g = 0 at 1.18089, and a cubic through all four at 1.18088. #553's cubic through Re s had its minimum at 1.18088. Both are
interpolations through the same four stars, so they agree on the location but do not add a star there. The nearest star, 1.1812, has
Re s = 6.10e-13 and still a negative delay. All five references give the same signs. The phase never jumps by more than 0.81 rad.

Upper zero: delay sign -1 and valid at all three stars, Im s 0.466 to 0.533 against 1 - omega 0.5520 to 0.5638. g is +4.39e-4, -1.07e-4,
-6.00e-4 at 1.0875, 1.0750, 1.0688. The sign change lies between 1.0750 and 1.0875, where the linear interpolation puts g = 0 at 1.07745
(the quadratic at 1.07666). There is no star in that gap. So the upper zero's dip is O1 TOUCH only in the sense of the declared
classifier: g changes sign between two stars with the delay sign constant at all the stars measured. Whether Re s stays above 0 at g = 0
there is the question the missing stars 1.0781 and 1.0719 were to answer. They were not run (see below).

The ratio -eta/g^2 is 0.348 to 0.390 on c03 and 0.304 to 0.445 on the upper zero. This is reported, not a bar: the scale of g is relative
and |E| is not computed, so a constant ratio would be the form of H's Re s = L_GW / (2|E|) with |E| slowly varying, and nothing more.

## Mutations (`--mutate=NAME`)

| set | fired | missed |
|---|---|---|
| PL | conj, rate2, noise, branch, window3 | window |
| S-code checks | moncrief, ell, noreal, outgoing, bgshift | kappa |
| W (on c04) | qsign, omega, swap, ell, noreal, outgoing, bgshift | kappa, moncrief |

`moncrief` shifts eta by 0.9 % on c04, inside the 2 % W bar, and fires at the vacuum check, as declared. `kappa` (the sign of the scalar
Robin condition at r_far) changes S by 2e-9 at r_far = 110, 3.8e-3 at 40 and 0.74 at 30 (rm = 20), so it acts (not monotonically at the smallest r_far), but it is below every bar at
r_far = 110, which is consistent with the inward integration relaxing onto the decaying scalar solution; that reading is not tested further. No bar was changed.

## What is not done

- The stars 1.0781 and 1.0719 do not exist as snapshots, and locating their zero on the real axis would need a root finder, which #554's
  independence rules forbid. #552's chain has no star there.
- No star lies at the interpolated g = 0 of c03 (1.18088), so the minimum of Re s being exactly 0 is open.
- The check that g and eta share the proportionality of H's balance, |E| included, is not made.
- The independent code shares #501's background snapshots, `tail_coef` and the T and c coefficients with #6. Everything else, the
  shooting, the exterior and the estimators, is new here.

## Reproduce

From `phase2/nonradial`, with the venv:

    bash realaxis554_output.sh > realaxis554_output.txt
    python realaxis554_graph.py            # realaxis554.svg

`realaxis554_run.py` runs one resonance, `realaxis554_pl.py` the planted models, `realaxis554_check.py` the S-code checks; the job lists
and launchers are in the raw folder's `scripts/`.
