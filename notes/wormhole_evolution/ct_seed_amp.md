# The A dependence of the D = 5 normal pulse's truncation seed (#453)

Script `ct_seed_amp.py` (coordinator), output of record `ct_seed_amp_output.txt`. Runs on surface-laptop-4, raw `I453-win` (6553142c), with
#231's A = 0.05 and static runs (`I231-dh610`); `ct_convergence.py` (#231) unchanged except the `--A=` option (fabfb55). Criteria declared
in `I453-win`'s README before the runs.

**Both declared tests fail. The limit of the event time is not linear in ln A: t_∞ = 4.5846, 3.9218, 3.5106, 3.2878 at A = 0.025, 0.05,
0.1, 0.2, falling by 0.66, 0.41, 0.22 per doubling (residual of a line in ln A 0.12, bar 1e-3). #231's additive-seed model predicts the
coarse-h shift within 30 % only at its own A = 0.05. At A = 0.025 it overpredicts by up to 75 %, at 0.1 and 0.2 by factors 3 and 4.2.
The shift itself stays second order at every A (ratio 4 per halving from m = 1).**

| A | t_∞ (limit4, m = 1 … 4) | shift t_∞ − t(m = 1) | seed model's shift at m = 1 | ratio |
|---|---|---|---|---|
| 0.025 | 4.584589 | 0.0671 | 0.1107 | 1.65 |
| 0.05 (#231) | 3.921806 | 0.0353 | 0.0376 | 1.07 |
| 0.1 | 3.510577 | 0.00624 | 0.01877 | 3.0 |
| 0.2 | 3.287838 | 0.00309 | 0.01284 | 4.2 |

- RUNS passes (15 of 15 runs with an event).
- The seed model treats the pulse as a seed of the static wormhole's unstable mode, shifting the event by ln(seed)/W, with the static run's
  truncation seed added. A t_∞ linear in ln A is that model's prediction for the pulse. Neither holds across A: the pulse does not act as a
  pure seed of the mode at these amplitudes, so #231's agreement at A = 0.05 (1 % to 19 %) is a description at one A, not a law.
- The mutation `lnA_sq` cannot show anything here, since LIN fails on the record.

## What it changes

`ct_convergence.md`'s SEED is a description at A = 0.05. The coarse-h shift is still second order at every A, so #231's convergence result
stands. Why the shift falls faster with A than the seed model allows is open.
