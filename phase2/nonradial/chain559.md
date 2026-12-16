# chain559: c04 both ways and c03 below alpha_0 = 1.15

The record of the run is `negative-mass-raw/I559-rpi5/` (README = declared checks and amendments A1-A8, REPORT.md = results). This file is the code map.

| file | role |
|---|---|
| `chain559.py` | D side: `track` (#518 compass-ring tracker with #552's A2, A5, A6), `report` (F, C, P checks), `parts` (root rule R1-R5, box counts), `verdict`, `plan`, `keys`, `gate`, `selftest`, `steps`, `qcheck`, `synth`, `p3` |
| `chain559_lib.py` | repoints #558's `gzero558_*` modules at the #559 keys and folder; `E.PRED_ELLS = ()` (no registered prediction) |
| `chain559_real.py` | S side: `run554` (T run: eta, spread, delay sign), `cand` (ladder of three guesses), `plant` |
| `chain559_star.py` | background build, `kappa`, `kappa_e` (tail checks K2, K2e) |
| `chain559_energy.py` | #557's energy identity at one star |
| `chain559_summary.py` | tables: `checks`, `stars`, `claims`, `p4`, `energy`, `g`, `k3`, `all`; mutations `claims --mutate=d_shift`, `stars --mutate=rv_shift`, `k3 --mutate=same` |

Class of a star: the D class is the root rule R1-R5 (#551) on the star's record; the S class is the T run's eta and delay sign, and a ladder star also needs the ladder verdict `rv`
(#556's rule, rebuilt from the ten T variants when `cand` did not write it). Final class: both determined and equal gives that class, different gives DISAGREE, one gives "(D only)" or "(S only)".

Shared by D and S: background snapshots, `tail_coef`, the coefficient matrix, the `r_edge` rule. The energy check takes the S pole and the same snapshot.
