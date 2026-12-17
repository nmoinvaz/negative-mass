# #562: the two slowest l = 4 zeros at alpha_0 = 1.30 with #6's D, and route 3

Status: *numerical evidence*. Proposed text, not applied to any paper or note. Raw output: negative-mass-raw
`I562-rpi5` (README there has every bar, mutation and amendment). Record: `ell4slow562_output.txt`, produced by
`ell4slow562_record.py`. Map: `ell4slow562_dp3_map.svg` (`ell4slow562_graph.py`).

## Result

#6's D with route 3 (#551, as #556 ran it) finds both zeros, 130l4n3 and 130l4n4, from all six #556 starts each. The roots
sit inside the box at Re s = 2.139914e-8 and 1.479267e-8, within 2.5e-14 and 6.6e-15 of |eta| of #556's real-axis result.
The eight D variants agree to 1.2e-13 (bar 1e-8). This was run without the planted-needle gate: DP3 did not meet its
registered bar (below), and the gate waiver was registered before the first real run.

## What did not hold

- **DP3 (planted needles).** PB1 (starts at 0.5 w, every direction) holds, 0 of 768 fail. PB2 (starts on the Re axis at
  every distance) fails, 32 of 768. All 32 are on the widest needle (w 5e-8) at second-point steps 1e-11 and 1e-12 and start
  distances 2 w to 5 w. The cause, as read from the map, is the noise floor of the plant (absolute 1.5e-7 on a plateau of 1.7e-2) against a secant
  slope of K/w = 3.4e5 times the step. The real profile's floor is 2e-9 to 6e-9, so the plant is pessimistic there. The bar
  was not changed.
- **Registered prediction 1.** Diagonal starts were predicted to fail at distance as the Im starts do. They succeed in
  every cell with step <= w, except the noise-limited cells at w 5e-8 and step 1e-12 (24 of 48 at 2 w, 16 of 48 at 5 w).
  Starts along the Im axis fail from 2 w (0 of 24) at w <= 4e-10 and at w 5e-8 with step 1e-10. Re-axis starts converge
  from any distance, except the 32 PB2 cells.
- **A2 (route 3 exercised).** `p3_registered` (the secant with its second point at s0(1 + 1e-6)) exits 0 at both modes.
  It still finds the root from 3 of 6 (n3) and 2 of 6 (n4) starts. By the registered rule, route 3 is not exercised on the
  real modes: the plain secant also finds them. The mutation is not vacuous (it fires on DP3), the real roots are simply not
  hard enough for it to matter.
- **`ell` control.** n3 exits 1 (6 of 6 starts fail). n4 timed out at its job limit (exit 124), so no verdict.
- **DS fit and refit.** #561's needle fit fails at both modes (rms 0.683 and 0.804, bar 0.3), because its start widths stop
  at 1e-9 and the profile's width is near 4e-8. The wide-grid refit also fails on planted needles A and B, so it is not a
  measurement. The `shuffle` and `narrow` mutations exit 1 but are vacuous, the unmutated runs fail too. Width of record:
  none. Rough estimate, plateau/|slope|: 4.5e-8 (n3), 3.9e-8 (n4).

## Timestamp

Amendment 1 of the raw README is headed 18:45 PST. The DP3 results were read at about 18:40. Amendment 3 records it.
