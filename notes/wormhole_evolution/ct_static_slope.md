# The static run's departure time per halving of h at D = 4 and 6 (#454)

Script `ct_static_slope.py` (coordinator), output of record `ct_static_slope_output.txt`. Runs on surface-laptop-4, raw `I454-win`
(5ef8c09e), with `ct_convergence.py job --D --X` (9b847eb; #231's code otherwise unchanged). Criteria declared in `I454-win`'s README
before the runs.

**SLOPE fails as declared at both D: between the two finest h (m = 5, 6) the static run's t_dep grows by 1.309545 at D = 4 (+11.7 %
against ln 4 / W_exact = 1.172868) and 0.636947 at D = 6 (−0.53 % against 0.640362). At coarser h the slope is ln 4 / W_exact to
1.1e-5 at D = 4 (m = 0 … 3) and to 4.8e-4 at every D = 6 pair through m = 5, so #231's D = 5 observation holds at D = 4 and 6 where the
truncation seed dominates. The departure at the finest h is not monotone at D = 4 (−5.9e-3 at m 4 → 5, then +0.117), which a second
seed of either sign would give; that is not tested.**

| pair m → m + 1 | D = 4 slope | relative | D = 6 slope | relative |
|---|---|---|---|---|
| 0 → 1 | 1.172881 | +1.1e-5 | 0.640669 | +4.8e-4 |
| 1 → 2 | 1.172872 | +3.8e-6 | 0.640486 | +1.9e-4 |
| 2 → 3 | 1.172863 | −3.9e-6 | 0.640402 | +6.3e-5 |
| 3 → 4 | 1.172386 | −4.1e-4 | 0.640376 | +2.2e-5 |
| 4 → 5 | 1.165972 | −5.9e-3 | 0.640336 | −4.1e-5 |
| 5 → 6 | **1.309545** | **+1.17e-1** | **0.636947** | **−5.3e-3** |

- RUNS met: every static run has an event at tol 1e-2 inside its square (X = 20 at D = 4, 12 at D = 6). The mutation `w_swap` fails SLOPE.
- Reported: the normal pulse's event converges to 4.419754 (D = 4) and 3.731155 (D = 6), the ghost pulse's to 3.135888 and 2.864846
  (limit4 over m = 1 … 4).
- Cost on the laptop: D = 4 m = 5 took 31 min and m = 6 about 2 h; each halving cost 4.3 to 5.5 times the last.

## What it changes

`ct_convergence.md`'s D = 5 observation (t_dep grows by ln 4 / W_exact per halving) holds at D = 4 and 6 over five and six halvings and
fails at the finest. A test of the cause (the m = 6 runs with a second roundoff realization, or the stored tolerance ladder at m = 4 … 6)
is #490.

## Why the finest pair departs (#490)

Part 1 (coordinator, stored files): the departure is the same at every tolerance of the ladder from 1e-2 to 1e-4 (D = 4: −4.1e-4,
−5.9e-3, +1.17e-1 for the pairs 3 → 4, 4 → 5, 5 → 6; D = 6 at m 5 → 6: −5.33e-3 to −5.27e-3), so it is not an event-definition artifact.

Part 2 (`ct_static_noise.py`, output `ct_static_noise_output.txt`; runs raw `I490-win` 3edfc067, `ct_convergence.py job --noise=1
--seed=S`, da4daf2): the m = 6 static runs under two more roundoff realizations (relative 2⁻⁵² noise on the data, #253's `add_noise`).
**At D = 4 the departure is roundoff:** t_dep(m = 6) = 16.538847, 16.397461, 16.379887 over the three realizations, a spread of 0.159
against #454's departure of 0.137, and the m 5 → 6 slope is −0.40 % and −1.9 % from ln 4/W under the other two (against +11.7 %).
**At D = 6 it is not roundoff of this kind** by the declared rule (spread 0.0026 against the departure 0.0034); under both new
realizations the slope is −0.13 % to −0.14 % (with m = 5 from the same realization), so a departure of about 1.3e-3, just beyond the bar
1e-3, remains at the finest pair besides a roundoff spread of the same size. The mutation `shrink` flips the D = 4 verdict.
