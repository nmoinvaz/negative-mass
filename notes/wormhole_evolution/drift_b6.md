# The D = 6 throat drift speed of family G against B = 0.01 … 0.2, and #272's linear response (#325)

The D = 6 half of #273. Family G of #40 (a ghost pulse A tuned to p*ₕ plus a normal pulse B on the same ray) at D = 6, with the normal amplitude B = 0.01, 0.014, 0.03 and 0.15 added to #228's 0.02, 0.04, 0.07, 0.1
and 0.2. The runs are #228's driver `g_d6.py drift bisect|stall` unchanged; the analysis is [drift_b6.py](drift_b6.py) (imports `g_d6.py`, `throat_drift.py`, `threshold.py`, `throat_locus.py` and `ellis_spectrum.py` unchanged).
Output of record: [drift_b6_output.txt](drift_b6_output.txt) (`python3 drift_b6.py analyze`, exit 1: the failures are listed below). Figure: [drift_b6.svg](drift_b6.svg) (`python3 drift_b6_graph.py`).
Raw output, with the criteria written before the runs of record and the post hoc runs declared as such: negative-mass-raw `I325-dh610` (README parts 1, 2a, 2b, 2c, 2d). Status words as in AGENTS.md: every number below is
*numerical evidence*. No sentence says a result is new.

## Answer

**ṙ ∝ B² as B → 0, and the local exponent of ṙ(8) over the nine B rises to 2.7 and falls to 0.76.** At the finest h with both B (h = 0.00125 for B ≤ 0.1 and h = 0.0025 above) the exponent of the local speed ṙ = dr_th/dτ at t = 8 is

| B | 0.01 → 0.014 | 0.014 → 0.02 | 0.02 → 0.03 | 0.03 → 0.04 | 0.04 → 0.07 | 0.07 → 0.1 | 0.1 → 0.15 | 0.15 → 0.2 |
|---|---|---|---|---|---|---|---|---|
| α, finest h | 2.250 | 2.272 | 2.415 | 2.617 | 2.724 | 2.220 | 1.365 | 0.757 |
| window part | 0.000 | 0.000 | 0.000 | 0.001 | 0.004 | 0.001 | 0.005 | 0.002 |
| resolution part (h = 0.00125 minus 0.0025) | −0.598 | −0.242 | −0.100 | −0.044 | −0.016 | −0.003 | −0.0001 (#326) | +0.0000 (#444) |

*Update from #352* ([`drift_b6_static.md`](drift_b6_static.md)): the resolution part of ṙ(8) at B ≤ 0.03 is the static wormhole's own.
At B = 0, tuned to p*ₕ(0, h) = 89.3, 88.9, 88.8 h², ṙ(8) = −5.83e-4, −1.33e-4, −3.25e-5 at h = 0.005, 0.0025, 0.00125 (order 2.16; extrapolated
to h = 0: −3e-6), and ṙ(8) of B = 0.01, 0.014, 0.03 minus it is h-independent to 0.5 %, 0.4 %, 0.08 %. With it subtracted the exponent is
2.11 (0.01 to 0.014) and 2.30 (0.014 to 0.03) at each of the three h (Richardson without it: 2.105, 2.299).
| Richardson (second order) | 2.105 | 2.202 | 2.384 | 2.602 | 2.719 | 2.219 | | |

The window part is the spread over τ ± 0.25, 0.5, 1 where the pair is linear; "none": one h only at one of the B. The Richardson exponent between B = 0.01 and 0.014, 2.105, lies in the declared linear band [1.8, 2.3] (LIN4 met);
with the order observed over h = 0.005, 0.0025, 0.00125 (2.16, 2.16 for B = 0.01, 0.014; 2.19 at 0.03; post hoc, `PHORD`) it is 2.124. The exponent at h = 0.0025 alone, 2.848, is wrong by +0.74: ṙ(8) at h = 0.0025 is low by 1.0e-4 at every
B ≤ 0.04 (0.000240 against 0.000342 at B = 0.01: 30 % of the finer value) and by 5e-5, 0 at B = 0.07, 0.1. The fit ṙ(τ) = ṙ∞ + c e^{−κτ} converges at B = 0.01 … 0.07 (κ = 0.93, 0.76, 0.75, 0.53, 0.47, 1.10) and not at 0.1, 0.15, 0.2 (κ → 0): there
the local ṙ is the speed. The exponent of ṙ∞ at the finest h (Richardson) is 2.32 (2.19) for B = 0.01 → 0.014, 2.29 (2.20), 2.58 (2.55), 2.76 (2.75) for 0.03 → 0.04, and 2.44 (2.44) for 0.04 → 0.07. At B = 0.02 ṙ∞ is 0.001817 ± 6.0e-6 at h = 0.00125 (Richardson 0.001847) against #228's 0.001727 at h = 0.0025. The speed saturates above B ≈ 0.07 (ṙ(8) = 0.094, 0.163, 0.203 at B = 0.1, 0.15, 0.2).
D = 5's ṙ∞ ∝ B^3.16 (#255) is a middle value of a curve that starts at 2, not a law; D = 6 peaks at 2.7 to 2.8.

**#272's linear response cannot give ṙ∞ at B = 0.02; its amplitude law (B²) holds in the limit and its flat speed does not.** `ellis_spectrum.py` returns the throat speed per unit P, the momentum conjugate to the scale mode, not P: the pulses enter as a second-order
source and the code has no source term (#272's recommended task 1 is not done; the code is not changed here). It does run at n = 4 (never run there before; LIN1: W² = 4.6866207 against #195's 4.6866205, relative 4.0e-8; at n = 3 it reproduces #272's v/P = 0.2815):
at D = 6 the linear response is a **constant speed**, v/P = 1.23522, 1.23497, 1.23474 at t = 8, 10, 12 (d ln v/dt = −9.7e-5; at D = 5 it is the slow t^−0.2 fall, −2.4e-2). So the prediction is ṙ∞ = 1.235 P, a speed without transient. Against #228's 0.00173 at B = 0.02 (h = 0.0025; 0.001817 at h = 0.00125)
the linear response needs P = ṙ∞/(v/P) = 1.47e-3 = 0.027 E_net (1.40e-3 = 0.026 E_net from #228's value); D = 5's implied value in #272 is 0.049 E_net. The tests that the data could fail:

- **LIN4 met**: the exponent in the linear limit is 2.105 (above).
- **LIN3 not met**: ρ = ṙ(10)/ṙ(8) − 1 at h = 0.0025, δ = 1e-11 is 0.152, 0.138, 0.108, 0.091, 0.078 at B = 0.04, 0.03, 0.02, 0.014, 0.01. It falls strictly with B, but ends above the declared bar 0.05. Post hoc at h = 0.00125 it is 0.149, 0.132, 0.098, 0.099, 0.058
  (Richardson 0.148, 0.131, 0.094, 0.101, 0.054) at B = 0.04 … 0.01: flat between B = 0.02 and 0.014, and still above the bar at B = 0.01 by a small margin (B^1.6 between 0.014 and 0.01). The speed rises by 5 to 15 % between t = 8 and 10 at amplitudes (r_th − 1 = 1.5e-3 at B = 0.01) where the nonlinear
  corrections are far smaller (r_th − 1 changes by a factor of 24 over the same B while ρ changes by 2.6), so the transient is not a small nonlinear correction to a flat linear speed. Its cause is not established (the code's datum is a Gaussian Y_t, not the stress of the pulses).
- The implied P = ṙ(8)/(v/P) per E_net, at the finest h: 0.0203, 0.0220, 0.0243, 0.0287, 0.0343, 0.0517 at B = 0.01, 0.014, 0.02, 0.03, 0.04, 0.07 (Richardson at the two smallest B: 0.022, 0.023): not constant, but it rises slowly at small B and 0.049 (D = 5, #272) is of the same size.
  ṙ∞/E_net^(3/2) (D = 5: 0.110, constant) is 0.231, 0.184, 0.143, 0.120, 0.112, 0.083 at B = 0.01, 0.014, 0.02, 0.03, 0.04, 0.07: it rises as B falls, so E_net^(3/2) is not the law at D = 6 either.

| acceptance (issue #325) | verdict | numbers |
|---|---|---|
| local exponent of ṙ against B, window and resolution parts (two h at two of the B) | **met** (0.03 and 0.01, and 0.014 added) | table above; resolution parts at 0.01 → 0.014, 0.03 → 0.04, 0.04 → 0.07, 0.07 → 0.1 |
| #272's prediction for ṙ∞ at B = 0.02, declared before the runs, against the measured value | **cannot be given**: no source term; shape and amplitude law tested instead | ṙ∞ = 1.235 P; P implied 0.026 E_net; LIN4 met (2.105), LIN3 not met (0.078 against 0.05) |
| each check has a `--mutate=` whose effect was computed before it was declared | **met** | README part 2b; effect on the record below |
| p*ₕ to 1e-12, the pair p*ₕ ∓ 1e-10, ṙ at t = 8 and 10 (12 where linear), the fit where it converges | **met**, ṙ(10) only for B ≥ 0.07 at δ = 1e-10 | ṙ(10) of the pairs at δ = 1e-11 for B ≤ 0.04; ṙ(12) only at B ≥ 0.1; 8 of 8 bisections of record to 1e-12 |

## What ran

dh610-fedora, one thread per run, `nice -n 10`, at most 4 compute processes, systemd units `nm-i325-*`, 2026-11-28 04:29 to 07:20 (load 12 to 20 of 20 threads, shared with choptuik-large-d).

| run | h | cost (wall, one thread) |
|---|---|---|
| bisection B = 0.15 (the pilot, kept as the run of record) | 0.0025 | 3848 s (40 runs, 243 MB) |
| bisections B = 0.01, 0.014, 0.03 | 0.0025 | 1001, 1076, 698 s (36, 37, 36 runs; B = 0.01, 0.014 needed one doubling of hi) |
| bisections B = 0.03, 0.01, 0.014 | 0.00125 | 3066, 3029, 3102 s (36, 33, 34 runs) |
| bisection B = 0.02 (extra) | 0.00125 | 2685 s (35 runs) |
| pairs p*ₕ ∓ 1e-10, B = 0.01, 0.014, 0.03, 0.15 | 0.0025 | 187, 185, 130, 245 s |
| pairs p*ₕ ∓ 1e-10, B = 0.03, 0.01, 0.014, 0.02 (extra) | 0.00125 | 522, 627, 670, 453 s (300 MB) |
| pairs p*ₕ ∓ 1e-11, B = 0.01, 0.014, 0.02, 0.03, 0.04 | 0.0025 | 129, 176, 179, 178, 156 s |
| post hoc: pairs ∓ 1e-11, B = 0.01, 0.014, 0.02, 0.03, 0.04; bisections and pairs at h = 0.005 for B = 0.01, 0.014, 0.03 | 0.00125; 0.005 | 425 to 663 s; 230 to 357 s and 48 to 51 s |

Every bisection ended with hi − lo ≤ 1e-12 and none needed more than one doubling of its bracket. Costs and exit codes of every run: raw `runs/SUMMARY.txt`. The pilot was the costliest bisection, as the task said; README part 2a's first estimate of 10 to 20 min was wrong and is corrected in part 2b.

## The drift (finest h at each B; the pair's mean is the tuned member)

ṙ = dr_th/dτ by a linear fit over τ ± 0.5, only where |odd| ≤ 3e-4 over the window; t_L is the time at which the δ = 1e-10 pair leaves it (the pairs at δ = 1e-11 leave it at t_L = 10.97, 10.97, 11.03, 11.15, 11.34 for B = 0.01, 0.014, 0.02, 0.03, 0.04). Values in the log in parentheses are outside it.

| B | h | p*ₕ | t_L | ṙ(8) | ṙ(10) | ṙ(12) | fit ṙ∞ ± SE, κ |
|---|---|---|---|---|---|---|---|
| 0.01 | 0.00125 | 2.185717e-4 | 9.90 | 0.000342 | 0.000361 (δ = 1e-11) | outside | 0.000369 ± 1.1e-6, 0.93 |
| 0.014 | 0.00125 | 2.954971e-4 | 9.92 | 0.000728 | 0.000800 (δ = 1e-11) | outside | 0.000803 ± 3.5e-6, 0.76 |
| 0.02 | 0.00125 | 4.600962e-4 | 9.95 | 0.001637 | 0.001797 (δ = 1e-11) | outside | 0.001817 ± 6.0e-6, 0.75 |
| 0.03 | 0.00125 | 8.702528e-4 | 10.05 | 0.004360 | 0.004937 (δ = 1e-11) | outside | 0.005171 ± 2.7e-5, 0.53 |
| 0.04 | 0.00125 (#228) | 1.461444e-3 | 10.19 | 0.009256 | 0.010632 (δ = 1e-11) | outside | 0.011438 ± 6.3e-5, 0.47 |
| 0.07 | 0.00125 (#228) | 4.564393e-3 | 11.19 | 0.042505 | 0.044695 | outside | 0.044871 ± 2.6e-5, 1.10 |
| 0.1 | 0.00125 (#228) | 1.069693e-2 | 13.27 | 0.093815 | 0.087232 | 0.079006 | not converged (κ → 0) |
| 0.15 | 0.0025 | 3.412239e-2 | 17.85 | 0.163174 | 0.141387 | 0.122990 | not converged (κ → 0) |
| 0.2 | 0.0025 (#228) | 7.681203e-2 | none | 0.202887 | 0.175240 | 0.151396 | not converged (κ → 0) |

Resolution (ṙ(8) at h = 0.0025 → 0.00125): 0.000240 → 0.000342 (B = 0.01), 0.000627 → 0.000728 (0.014), 0.001537 → 0.001637 (0.02), 0.004261 → 0.004360 (0.03), 0.009161 → 0.009256 (0.04), 0.042455 → 0.042505 (0.07), 0.093818 → 0.093815 (0.1). The difference
is +1.0e-4 at B ≤ 0.04 and falls to zero at B = 0.1; ṙ∞ at B = 0.02 differs by +9.0e-5 (5 %). The order over h = 0.005, 0.0025, 0.00125 is 2.16 (B = 0.01 and 0.014) and 2.19 (0.03) for ṙ(8), 2.17, 1.98, 2.29 for ṙ(10) at δ = 1e-11 (post hoc; ṙ(8) at h = 0.005 is −0.000211 at B = 0.01). The
p*ₕ itself has an h² part, p*ₕ(B) = p*(B) + c h² with c ≈ 89 at B = 0.03 (1.2856e-3, 8.7025e-4 at h = 0.0025, 0.00125: 4.153e-4 over 4.69e-6; at B = 0.02: 8.7635e-4, 4.6010e-4): a ghost pulse of that size is needed even at B → 0, and its scale-mode momentum is the
h² part of ṙ.

## Checks of record and mutations

`drift_b6_output.txt`: 72 checks, 69 pass, 3 fail; the failures are results and no criterion was moved.

| check | verdict | numbers |
|---|---|---|
| BIS (11: the 8 of record and the 3 post hoc at h = 0.005) | all pass | hi − lo 5.3e-13 to 9.8e-13, not stopped |
| JOB6 (16 pairs at δ = 1e-10) | 14 pass, **2 fail** (met in #326) | B = 0.15 and B = 0.2: fates (−1, 0), the + side's event lies beyond t = 34. #326: fates (−1, +1), T = 27.12, 38.80 and 33.67, 50.03 on X = 70 |
| WIN8 (16) | all pass | t_L = 9.89 to 13.27 (B = 0.15: 17.85, B = 0.2: beyond the series); ṙ(8) is inside the window at every B |
| JOB6d, DLT (10 pairs at δ = 1e-11) | all pass | fates (−1, 1); ṙ(8) of the two δ agrees to 4.4e-4 (B = 0.01, h = 0.00125) or better |
| LIN1, LIN2 | pass | W² 4.0e-8; v/P(n = 3) 5.3e-5 from #272's; |d ln v/dt| = 9.7e-5 at n = 4 |
| LIN3 | **fail** | ρ(B = 0.01) = 0.078 against 0.05; falls strictly with B (0.152, 0.138, 0.108, 0.091, 0.078) |
| LIN4 | pass | Richardson exponent 2.105 in [1.8, 2.3] |
| PLX, PLL | pass | 8.9e-16 against the analytic exponents; LIN3 and LIN4 pass the planted linear-limit family and fail the planted bad one |
| PL1_6, PL2_6, PL3_6 (#228's, unchanged) | pass | |

Mutations (`drift_b6.py mutate-all` and `mutate --mutate=tau_unit|rth_diag` on the frozen record, `runs/mut/`; the verdicts that change against the unmutated analysis, compared with the sets declared in README part 2b):

| mutation | changes on the record | declared in 2b |
|---|---|---|
| `odd_scale` (|odd| × 100) | WIN8 at all 12 pairs with B ≤ 0.07, DLT (10, skipped), LIN3, LIN4 (skipped: no value inside the window) | WIN8 at B = 0.02, 0.04, 0.07; DLT skipped (the record has more B, and LIN3, LIN4 had no data in development) |
| `bis_tol` | BIS, all 11 | BIS at the four bisections then present |
| `fate_swap` | JOB6 at the 14 pairs that pass (B = 0.15, 0.2 fail either way) | JOB6 at the 7 of #228's 8 that pass |
| `dl_scale` | DLT, all 10 | DLT[B = 0.04] |
| `b_label` | LIN4, PLL, PLX | PLX, PLL (LIN4 had no data) |
| `res_swap` | PLX | PLX |
| `rich_order` | PLX | **PLX, PLL: the part 2b table is wrong**; `dev/mut_all_quick` and the record give PLX only (the planted good family keeps its exponent inside [1.8, 2.3]) |
| `lin_n3` | LIN1, LIN2 | LIN1, LIN2 |
| `rho_swap` | PLL | PLL (LIN3 fails with and without it) |
| `alpha_scale` (exponent × 1.3) | LIN4, PLL | PLL (LIN4 had no data) |
| `tau_unit` (#255's) | PL3_6 | PL3_6 |
| `rth_diag` (#228's) | PL2_6, LIN4 | PL2_6 (LIN4 reads the radius) |

Each fires its declared set or a superset made of checks that had no data in development; the one wrong entry is part 2b's `rich_order` (PLL), corrected in the README.

## What the other notes should now say (proposals; not applied)

**`throat_drift.md`**
- "Limits", the D = 6 bullet (after #228's proposal): at D = 6 the local exponent of ṙ(8) against B is 2.1 (B = 0.01 → 0.014, second-order Richardson; the linear value is 2), 2.6 (0.03 → 0.04), 2.7 (0.04 → 0.07), 2.2 (0.07 → 0.1), 1.4 (0.1 → 0.15),
  0.76 (0.15 → 0.2) (#325); ṙ∞ converges for B ≤ 0.07 and not for B ≥ 0.1. At h = 0.0025 ṙ(8) is low by 1.0e-4 at B ≤ 0.04 (an h² part, second order), so exponents below B = 0.04 need the second h.
- The row on a generalized zero mode (Jordan block), after #272's verdict: that verdict is for D = 4 and 5. At D = 6 the same code gives a constant linear speed, v/P = 1.235 (|d ln v/dt| = 1e-4), and the measured speed rises by 5 to 15 % between t = 8 and 10 at B ≤ 0.04: the
  constant speed is not what the data do, and the rise is not a small nonlinear correction (cause not established).

**`g_d6.md`**
- "The drift", the exponent bullet: "(2.7, 2.2 at t = 8 between 0.04–0.07 and 0.07–0.1; 1.1 between 0.1 and 0.2)" → the nine-B curve above (1.4 between 0.1 and 0.15, 0.76 between 0.15 and 0.2); the fall below B = 0.04 is 2.6, 2.5 (h = 0.0025 only), 2.1 (Richardson).
- Recommended task 2 is done (#325); discrepancy 9: B = 0.2 has one h; B = 0.02 has two (#325's extra: ṙ∞ = 0.001817 at h = 0.00125 against 0.001727, 5 %).

**`critical_ghost.md` §1.3**, after the #272 update, add:
*Update from #325* (`wormhole_evolution/drift_b6.md`; *numerical evidence*): at D = 6 the local exponent of the throat speed ṙ(8) against B is 2.1 (B = 0.01 to 0.014, second-order Richardson; the linear value is 2), 2.6 (0.03 to 0.04), 2.7 (0.04 to 0.07),
2.2 (0.07 to 0.1), 1.4 (0.1 to 0.15) and 0.76 (0.15 to 0.2); the fitted ṙ∞ converges for B ≤ 0.07 only. #272's code at n = 4 gives a constant linear speed, 1.235 P, whose amplitude law (∝ B²) the data meet at B = 0.01 to 0.014 and whose flatness they do not
(ṙ(10)/ṙ(8) − 1 = 0.05 to 0.15 for B ≤ 0.04). The cause of the rise is not established.

**Paper V** (`paper/5-ellis-threshold/main.tex`), the drift paragraph (l. 372 to 383), after the $D=5$ sentences:
In $D=6$ the exponent of the throat speed against $B$ rises from $2.1$ ($B=0.01$ to $0.014$, the linear value $2$) to $2.7$ ($0.04$ to $0.07$) and falls to $0.76$ ($0.15$ to $0.2$), so the $B^{3.16}$ of $D=5$ is a value in the middle of a curve, not a law (\#325);
and at l. 585: "and in $D=5$ the lifetime is not one logarithm (\#255, \#267)" → add "; in $D=6$ the speed is not a power of $B$ either (\#325)".

## Discrepancies and things that failed

1. **LIN3 is not met** by its declared bar: ρ(B = 0.01) = 0.078 against 0.05 (h = 0.0025, δ = 1e-11). It falls strictly with B (the other half of the criterion). Post hoc at h = 0.00125 it is 0.058 (Richardson 0.054); the bar is not moved.
2. **JOB6 fails at B = 0.15** (and, as in #228, at B = 0.2): fates (−1, 0), the + side's event of #40 lies beyond the triangle t ≤ 34 at δ = 1e-10. Only B = 0.2 was declared to fail. The speed is read at t ≤ 12 and the pair is linear to t_L = 17.85, so ṙ is not affected;
   B = 0.15's bisection used its own cap (to hi − lo = 9.8e-13). Repaired by #326: the pairs reach t = 70, and ṙ(8, 10, 12) of both B equal
   their values here to 2.8e-8 or better.
3. README part 2a's cost estimate for the pilot (10 to 20 min) was wrong (3848 s); the extra B = 0.15 at h = 0.00125 was therefore dropped (3.3 × 3848 s exceeds the 2 h stop); the resolution part was defined with the opposite sign in part 2a and changed to #228's before any pair;
   the times written into parts 2a, 2b and 2d were first estimates and are corrected in place (README says so).
4. **#272's wording** "no bounded secular solution exists, so the drift is not a Jordan block" is a statement at D = 4 and 5 (its Z2, Z3 at n = 2, 3). The same code at n = 4 gives a constant speed. In the canonical variable Y₁ ∼ l^{−1} at n = 4 and ∫u² converges (by hand, not checked here), the
   marginal case of D = 5 (∫u² ∼ ln l) becoming normalizable; whether t Y₁ + Y is bounded at n = 4 is not tested. The sentence applied to Paper V by the coordinator is general and should say D = 4 and 5.
5. `ellis_spectrum.evolve` was run at n = 4 here for the first time. LIN1 checks it by the unstable W² (4.0e-8 from #195's) and by reproducing #272's v/P at n = 3 (0.281553 against 0.2815); v/P = 1.235 at n = 4 is not cross-checked by a second code (ind272 was run at D = 4, 5).
6. The linear response is for a Gaussian Y_t at l = 3, not the pulses' stress: flat speed makes the time offset of the data irrelevant, but the amplitude is not predicted (no source term).
7. ṙ(10) at δ = 1e-10 is outside the linear window at B ≤ 0.04 (t_L = 9.90 to 10.19), so LIN3 reads the pairs at δ = 1e-11 (an amendment written before any pair, README 2b). Their mean carries up to 5 % of their odd part; DLT: ṙ(8) of the two δ agree to 1.7e-4 or better at five B.
   ṙ(12) is outside the window at every B ≤ 0.07.
8. The Richardson exponents assume second order in h; the observed order of ṙ(8) at B = 0.01, 0.014, 0.03 is 2.16, 2.16, 2.19 (ṙ(10): 2.17, 1.98, 2.29; post hoc) and the exponent from the observed-order extrapolation, 2.124, differs from the Richardson 2.105 by 0.02.
9. B = 0.2's p*ₕ is #228's, read from its stopped bisection (bracket 7.0e-12); B = 0.2 has one h in #228's record and B = 0.15 here, so the exponents 0.1 → 0.15 → 0.2 had no resolution part; B = 0.02 got its second h as an extra. *Update*: #326 and #444, #445
   ([`drift_b6_h2.md`](drift_b6_h2.md)) give them: −0.0001 and +0.0000.

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `drift_b6.py`, `.md`, `.svg`, `_graph.py` and `_output.txt`, the files the brief names plus a figure.
- **Rerun on the Mac** (raw `I325-mac-review`): `analyze` gives the record's verdicts. It differs only in the header, the timing and
  the ṙ∞ of the fits marked "NOT converged", as #228's did.
- **Independent check** (`ind325.py`, ind228's drift reader, shares the raw pairs only): the eight local exponents of ṙ(8) equal this
  note's to the printed digit, and ṙ(8) at B = 0.1, 0.15, 0.2 is 0.0938, 0.1632, 0.2029. The mutations `t-not-tau` and `h-coarse` fire.
- **Discrepancy accepted.** Paper V's "no bounded secular solution exists, so the drift is not a Jordan block" was #272's statement
  at D = 4 and 5; Paper V now says so and adds that at D = 6 the same code gives a constant speed the data do not follow.
- **Applied.** `throat_drift.md` (the D = 6 limits bullet and the Jordan-block row), `g_d6.md` (the exponent bullet and task 2),
  `critical_ghost.md` §1.3, and Paper V (the D = 6 exponents in the drift paragraph, the Jordan-block sentence and the limits bullet).
  `paper_numbers.py` passes 300 of 300 and has the mutation `drift6_rd8`.
- **Follow-ups.** Tasks 1 and 2 are #351 and #352; task 3 is added to #326.

## Recommended tasks

1. **The pulses' stress as a source of #272's linear problem at D = 6.** What: put the stress of the ghost pulse (first order in A) and of the normal pulse (second order in B) into Y_tt = DY + S and evolve with `ellis_spectrum.evolve`'s code at n = 4. Why: the speed is 1.235 P and P is not
   known; the amplitude law (B²) is met at B = 0.01 to 0.014 and the flat speed is not. Acceptance (can fail): ṙ(8) at B = 0.01 within 30 % of the Richardson 3.76e-4 and ṙ(10)/ṙ(8) − 1 within 0.03 of 0.054; a flipped source sign must fail. Depends on: #272 (its task 1), this note.
2. **A planted null for the h² part of ṙ.** (Done in #352.) What: the pair around A = p*ₕ(0, h) on the static wormhole (B = 0), by a bisection from a hand bracket (0.3, 3) × 89 h² (the declared bracket is degenerate at B = 0), at h = 0.005, 0.0025, 0.00125. Why: ṙ(8) at B = 0.01 is −2.1e-4, +2.4e-4, +3.4e-4 at
   those h against 3.7e-4 extrapolated: an additive h² part of about −1.3e-4 at h = 0.0025. Acceptance (can fail): ṙ(8) at B = 0 equal to −5.8e-4, −1.3e-4, −2.9e-5 (the difference of the ṙ(8) of B = 0.01 from its extrapolation) within 30 %. Depends on: this note.
3. **B = 0.15 and 0.2 with a longer triangle.** (Done in #326; B = 0.15 also got a second h, ṙ(8) 0.163159 at h = 0.00125 against 0.163174 at 0.0025, so the resolution part at 0.1 → 0.15 is −0.0001.) What: #228's task 3 (and #326, B = 0.2), extended to B = 0.15 (JOB6 fails there too): the pair run to t = 70. Why: JOB6 at B = 0.15 and 0.2. Acceptance: JOB6 met; ṙ(8, 10, 12) reproduced to 1e-6 (the triangle does not change t ≤ 12). Depends on: #326.

## Files

`drift_b6.py`, `drift_b6_output.txt`, `drift_b6_graph.py`, `drift_b6.svg`, this note; raw `negative-mass-raw/I325-dh610` (README with the criteria, `runs/` bisections, pairs, `runs/analysis/`, `runs/mut/`, `dev/`, `scripts/`).
