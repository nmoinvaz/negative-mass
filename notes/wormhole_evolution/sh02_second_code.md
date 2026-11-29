# [SH02]'s threshold mass read with a second code on their own data (#245)

Code: [sh02_second_code.py](sh02_second_code.py) (imports numpy, scipy and numba only; none of `dn.py`, `checks.py`, `settled_mass.py`). Output of
record: [sh02_second_code_output.txt](sh02_second_code_output.txt). Figure: [sh02_second_code.svg](sh02_second_code.svg). Raw output, with the criteria
written before the runs of record: negative-mass-raw `I245-dh610` (README, `runs/`, `mut/`, `dev/`). Status words as in AGENTS.md: every mass below is
*numerical evidence*; what is not shown is marked *conjecture*. No sentence here says a result is new. Units: a = 1 is the throat radius of the initial
static wormhole, G = 1 as in [SH02], D = 4, E = ½r[1 − g⁻¹(dr, dr)] = r/2 (1 + 2e^f r₊r₋).

## Answer

On a uniform grid of [SH02]'s size (9601 points over x⁺ ∈ [0, 20], no zoom, no excision) the second code finds a clear common point of E(12, x⁻),
E(16, x⁻), E(20, x⁻) in all six rows of their Table I, as their Fig. 7 describes, and the mass there is **M_c = 0.216, 0.215, 0.218, 0.250, 0.241,
0.236 a**: 27 % to 40 % below their 0.296 to 0.42, so the 5 % criterion is met in 0 of 6 rows and the mismatch stands. The reading is not what an
unresolved horizon spoils: the common point lies 7 to 9 nodes before the grid loses the horizon, where a planted Schwarzschild of known mass is recovered to
0.2 % or better; M_c stays below #41's settled values, as the first law requires (by 0.007 to 0.011 a at their N, by 0.002 to 0.008 a from N = 19200 to 76800,
8 times finer than theirs); and in none of 54 runs do the three curves agree within even 10 % at a value near theirs. The conjecture of #41 (their value is a
resolution-limited reading of the common point) is therefore **not supported in that form**, and the discrepancy with [SH02] remains.

## A. What was built

One file, written from the field equations and [SH02]'s data, not from `dn.py`.

| | second code (this note) | #39's `dn.py` (as its README describes it; the source was not read) |
|---|---|---|
| variables | node state (r, f, φ, r₊, r₋, f₊, f₋, φ₊, φ₋): first-order dual-null system | (r, f, φ) on nodes |
| update | N from W along x⁺ and from E along x⁻, each a trapezoid; r, f, φ at N the mean of the two routes; right-hand sides at (W + N)/2, (E + N)/2 iterated 4 times (8 iterations change M_c by 6.4e-10 at most) | cell update, predictor plus one corrector, second order |
| structure | the steps 1 to 5 of [SH02] Sec. II B, without their excision and without their 1e-5 stopping rule | not that |
| grid | uniform, Δx⁺ = Δx⁻ = 20/N, x⁻ ≤ 10 | uniform rectangle (and #41's zoom chain) |
| mass, horizon | E from the node state; horizon = first + to − zero of r₊ along x⁻ per column | `mass_nodes`; #41's finder |

```
 x⁻ ▲
 10 ┤ Σ₋ (x⁺ = 0): static wormhole          E is read down three columns, from x⁻ = 0
    │                                       to the last live node of each
    │                x⁺ = 12   x⁺ = 16   x⁺ = 20
    │                  │         │         │
x_H⁻ ┤ ╲ ╲ ╲ ╲ ╲ ╲ ╲ ╲ ╲╲ ╲╲ ╲╲ ╲╲ ╲╲   apparent horizon: a layer of width ~ r e^f in x⁻,
    │                  │         │         │    far below Δ at x⁺ ≥ 12; cells past it have r ≤ 0 or
    │                  │         │         │    non-finite values and are dead (with their future)
  0 ┼──────────────────┴─────────┴─────────┴───▶ x⁺ (0 to 20)
    Σ₊ (x⁻ = 0): static wormhole + Gaussian pulse in ℘₊
```

**What it shares with the first code:** the field equations (derive.py Part B, read as equations; [SH02] (2.4) to (2.8)); [SH02]'s data definition (their
(2.35), (3.1)) and the six rows of their Table I, read from the paper's PDF (the file #41 hashed); the Gaussian-in-l reading of the pulse (checked here
independently through E₀: 0.962 to 0.966 of theirs for the Gaussian in l = x⁺/√2, 0.83 to 0.88 for a Gaussian in x⁺); numpy and numba. The runner read
`settled_mass.py` lines 819 to 950 (its `sh02_rays` and `SH02_ROWS`) before writing the data code; the ray integrator is its own and is checked against the
closed form (D0, 5e-14). **It shares no code, cell update, grid, horizon finder or mass formula.** The cross-check against #41 reads #41's
`sh02_h0.005.json` from its raw folder, read-only.

## B. Planted cases and controls (10 of 10 pass; 8 mutations each fire exactly their declared set)

| id | what | result |
|---|---|---|
| **PL1** | **planted Schwarzschild**, M = 0.3, f = 0 on both rays (r₊ = 0.5 at the corner r = 1), through its horizon at x⁻ = 1; exact in Kruskal U, V | max \|E − M\| = 1.9e-2, 4.7e-3, 1.2e-3, 3.1e-4 at h = 0.02 … 0.0025; r, f, E second order (orders 2.13, 2.01, 2.00 / 2.14, 2.00, 1.99 / 2.02, 1.93, 1.96); the apparent horizon is at x⁻_H to 3.0e-5 with r = 2M to 9.5e-5 and E = M to 5.9e-5 |
| **PL2** | the same Schwarzschild on [SH02]'s grid size (x⁺ ≤ 20; e^{−f} on the horizon 1.3e7, 4.2e8, 7.2e8 at x⁺ = 12, 16, 20) | E = M to 0.37 % at 5 or more nodes before the last live node of a column, to 0.029 % at 20 or more; **the last live node reads E above M by +4.5 % to +6.5 % (N = 4800), +15 % to +24 % (9600), +31 % to +52 % (19200)** |
| PL3 | exact dynamical ghost solution (Roberts, r² = a(x⁺² + x⁻²) − x⁺x⁻, a = 3/4) | r, φ, E, f second order (1.83 to 1.98); E error 1.0e-5 at h = 0.005 |
| ST | static Ellis wormhole | r, E second order (1.98 to 1.99) |
| D0, D1 | ray data against the closed static solution; E₀ of the six rows | 5e-14; E₀ here/[SH02] = 0.962, 0.963, 0.963, 0.964, 0.966, 0.966 |
| RD | the reading on planted curves with a known crossing | recovered to 1e-12 |

Mutations (each target computed in development before it was declared, `dev/` of the raw folder; the runs of record repeat them): `sphere_coef` fires PL1a to c,
PL2a, PL2b, PL3, ST; `f_coef` PL1a to c, PL2a, PL3, ST; `ghost_sign` and `scalar_coef` PL3, ST (silent on the vacuum plants by design); `mass_coef` D1, PL1a, PL1b,
PL2a, PL3, ST; `window` (the reading's window ends at x⁻ = 2) RD on the planted curves and GR, RC1, RC3, RC4 on the runs; `grid_ignored` GR.

## C. The reading on [SH02]'s grid, N = 9600

The reading follows the caption of their Fig. 7 ("the energy for different x⁺ coincides at the final horizon location x⁻_H … M = E(∞, x⁻_H)"): x_c is the node
where (max − min)/mean of the three curves is smallest, M_c their mean there. The range is the range of that mean over the consecutive nodes within
max(1e-3, 2 × minimum) of the minimum: an estimator range, not a bound (the minimum is flat where the curves merge and E rises there, about 0.75 per unit x⁻).

| c_a | c_b | spread at x_c | x_c | M_c | range | [SH02] M | M_c / M | [SH02] x⁻_H | within 5 % |
|---|---|---|---|---|---|---|---|---|---|
| −1e-4 | 3 | 6.9e-4 | 8.175 | 0.2159 | 0.2159 to 0.2174 | 0.296 | 0.729 | 8.42 | no |
| −1e-3 | 3 | 2.7e-4 | 6.913 | 0.2145 | 0.2130 to 0.2161 | 0.310 | 0.692 | 6.98 | no |
| −1e-2 | 3 | 1.3e-4 | 5.567 | 0.2176 | 0.2160 to 0.2208 | 0.325 | 0.670 | 5.64 | no |
| −1e-1 | 3 | 1.7e-4 | 4.250 | 0.2502 | 0.2470 to 0.2534 | 0.420 | 0.596 | 4.46 | no |
| −1e-1 | 6 | 1.5e-4 | 4.594 | 0.2406 | 0.2374 to 0.2437 | 0.38 | 0.633 | 4.82 | no |
| −1e-1 | 9 | 1.1e-4 | 4.758 | 0.2356 | 0.2324 to 0.2402 | 0.35 | 0.673 | 4.90 | no |

The data are read right: E₀ is 3.4 % to 3.8 % below [SH02]'s in every row, as in #41. The common point's x⁻ is below their x⁻_H by 0.07 to 0.25 in every row.
That offset is #41's finding as well (its x⁻_H 8.08, 6.92, 5.59, 4.27, 4.61, 4.78 against 8.42, 6.98, 5.64, 4.46, 4.82, 4.90) and it is not explained: a stronger pulse
(their E₀ is higher) would move x⁻_H earlier, not later.

## D. The grid-size mutation and the resolution trend (M_c, a; x⁻_c in the output)

| N (points − 1) | −1e-4, 3 | −1e-3, 3 | −1e-2, 3 | −1e-1, 3 | −1e-1, 6 | −1e-1, 9 |
|---|---|---|---|---|---|---|
| 800 | 0.2005 | 0.1869 | 0.1897 | 0.2342 | 0.2211 | 0.2128 |
| 1600 | 0.2045 | 0.2007 | 0.2054 | 0.2372 | 0.2256 | 0.2212 |
| 3200 | 0.2116 | 0.2123 | 0.2147 | 0.2423 | 0.2334 | 0.2325 |
| 4800 | 0.2139 | 0.2107 | 0.2150 | 0.2479 | 0.2368 | 0.2337 |
| 6400 | 0.2141 | 0.2135 | 0.2161 | 0.2482 | 0.2387 | 0.2346 |
| **9600 ([SH02])** | **0.2159** | **0.2145** | **0.2176** | **0.2502** | **0.2406** | **0.2356** |
| 19200 | 0.2184 | 0.2165 | 0.2197 | 0.2584 | 0.2486 | 0.2443 |
| 38400 | 0.2195 | 0.2179 | 0.2230 | 0.2551 | 0.2432 | 0.2410 |
| 76800 | 0.2193 | 0.2183 | 0.2216 | 0.2536 | 0.2440 | 0.2396 |
| #41's chain, settled M_AH | 0.2232 | 0.2237 | 0.2278 | 0.2603 | 0.2507 | 0.2462 |

- **A grid-size mutation changes M** (GR): N = 9600 → 4800 changes M_c by 0.9 %, 1.8 %, 1.2 %, 0.9 %, 1.6 %, 0.8 % (bar 0.3 %), so the number printed
  depends on the grid. It is not a large dependence: 1 % to 2 % per halving at SH02's size.
- **The trend** is not monotone to the finest grid (TR: 0 of 6 rows non-decreasing from N = 1600 to 76800). M_c rises with N to N = 19200 in five of six rows (the c_a = −1e-3 row dips by 0.0016 at N = 4800) and
  from N = 19200 to 76800 changes by 0.0009, 0.0018, 0.0019 (up, c_a = −1e-4, −1e-3, −1e-2) and −0.0048, −0.0046, −0.0047 (down, the three c_a = −0.1 rows). With the estimator
  ranges at N = 76800 (0.217 to 0.221, 0.214 to 0.221, 0.216 to 0.226, 0.247 to 0.258, 0.237 to 0.249, 0.233 to 0.244) this is a plateau of the estimator, not a convergence.
- **Against #41's chain** (RC3, RC4; same data, nothing else shared): M_c is below the chain's settled M_AH at every N (−0.007 to −0.011 at N = 9600, −0.002 to −0.008 at N = 19200); at N = 76800 M_c − M_chain is −0.0039, −0.0054, −0.0062, −0.0067,
  −0.0067, −0.0066 (band [−0.01, +0.002]: E on a column cannot exceed the horizon mass, ∂₋E = ½e^f℘₋²ϑ₊ ≥ 0 outside the apparent horizon), and the common point's x⁻
  agrees with the chain's x⁻_H to 0.011 to 0.015 in rows 2 to 6 (row 1, whose x⁻_H depends on the truncation seed, to 0.224). Separately (`coincide`, added after the runs of record):
  **the highest E at which the three curves agree within 1 % is 0.2248, 0.2251, 0.2291, 0.2630, 0.2519, 0.2477 at N = 76800**, 0.5 % to 1.0 % above the chain's settled
  0.2232 … 0.2603 (+0.0012 to +0.0027; the planted bias is 0.3 % to 0.9 % at three to five nodes from the layer). Two codes on two different grids therefore agree on the
  settled mass of [SH02]'s data to about 1 %. This was not a declared check.
- What the remaining 0.004 to 0.007 between M_c and M_AH is (a reading before the horizon, or the apparent-to-event-horizon difference of [GGS09b], #41's task 5) is **not separated here**.

## E. What the unresolved layer produces, and the other readings

- **The last live node** (R2). At x⁺ = 12, 16, 20 the three columns' last live node reads E = 0.228, 0.257, 0.274 / 0.233, 0.246, 0.254 / 0.261, 0.291, 0.310 / 0.321, 0.378, 0.418 /
  0.278, 0.300, 0.314 / 0.259, 0.267, 0.272 at N = 9600 (rows in Table order), and over N = 800 to 76800 values from 0.21 to 0.505 that change erratically with N and usually increase with x⁺ (the planted Schwarzschild does the same: +15 %, +20 %, +24 % at N = 9600).
  They are not a common point: the three values differ by 26 % in row 4 at N = 9600 and by up to 47 % elsewhere. Of 162 such values 2 lie within 5 % of [SH02]'s M, both at N = 9600 in the
  x⁺ = 20 column (0.310 against 0.325 and 0.418 against 0.42); the other four x⁺ = 20 values at N = 9600 are 7 % to 22 % below theirs, and the same columns at N = 19200 are 0.315, 0.251, 0.240, 0.276, 0.324, 0.260.
- **No coincidence at their values.** In none of the 54 primary runs (6 rows × 9 N) do the three curves agree within 10 % (or 1 %) at E ≥ 0.95 of [SH02]'s M.
- **[SH02]'s excision rule** (|ϑ±| or e^{−f} above 25, S1, N = 9600 and 19200): the curves end at the excision front before they have merged (best spread 0.5 % to 2 %); M_c = 0.2023, 0.2035, 0.2064, 0.2340, 0.2261, 0.2227
  at N = 9600. It lowers the reading.
- **The Gaussian in x⁺** (S2, "the pulses hit the throat at x⁺ = x⁻ = 3"): M_c = 0.2145, 0.2138, 0.2161, 0.2410, 0.2328, 0.2297 at N = 9600, within 0.0007 to 0.009 of the Gaussian in l. The answer does not depend on that
  reading, though its E₀ (0.83 to 0.88 of theirs) is worse.

## F. What this says about #41's conjecture

#41 conjectured that [SH02]'s uniform grid cannot resolve a horizon with e^{−f} of 1e3 or more at x⁺ = 12 to 20, so the E they read there is not a resolved horizon's. Tested here on a grid
of their size with an independent code:

1. The horizon is not resolved at those x⁺ (the planted e^{−f} on it is 1e7 to 7e8; no column finds the horizon, R3). **This is true.**
2. The unresolved layer does make E read high, by +4.5 % to +52 % of M at the last live node in the planted case, and 0.21 to 0.51 in the real rows. **This is true.**
3. But the common point of the three curves that their Fig. 7 reads lies 7 to 9 nodes before the layer at their N (1 to 4 nodes at N ≤ 3200, 39 to 57 at N = 76800), where the planted E is accurate to
   0.2 % (0.1 % to 1.7 % at 9 to 2 nodes, PL2), and its value is 0.215 to 0.250 a at their grid size and 0.218 to 0.254 a at N = 76800. **A reading of that point on their grid does not give 0.296 to 0.42.**

So whatever produced their Table I values, it is not the common point of this code's curves on a grid of their size. **Not tested:** their scheme (their stopping rule is 1e-5 on the route gap; this code's route gap first exceeds 1e-5 at x⁻ = 8.183, 6.923, 5.579, 4.263, 4.606, 4.773 at N = 9600, three to five nodes before
the last live node, and this code iterates a fixed 4 times; how theirs behaves there is not known); how they located "the common point" on a log plot; their excision. The first is a recommended task below.

## Proposed text (for the coordinator; not applied)

`settled_mass.md`, "What could cause the difference", the last bullet from "**Conjecture:**" to the end, and the Limits bullet "The tail of the SH02 explanation (their grid's resolution) is a conjecture. …", become:

> *Tested in #245* (`sh02_second_code.md`; *numerical evidence*): a second double-null code, written from the field equations and sharing no code with `dn.py`, on [SH02]'s data on a uniform grid of their
> size (9601 points over x⁺ ∈ [0, 20], no zoom) finds the common point of E(x⁺, x⁻) at x⁺ = 12, 16, 20 in all six rows, with M_c = 0.216, 0.215, 0.218, 0.250, 0.241, 0.236 a against their 0.296 … 0.42
> (0 of 6 within 5 %). Its values stay below this chain's settled M_AH (by 0.007 to 0.011 at their N, 0.002 to 0.008 from N = 19200 to 76800), and the highest E at which the curves agree within 1 % is within 1 % of it. The unresolved
> horizon does make E at the last live node read 5 % to 50 % high (planted Schwarzschild), but not as a common point. The conjecture that their value is a resolution-limited reading of the common point is not supported; the discrepancy remains.

Paper V, Sec. "Settled mass", after "Shinkai and Hayward's 0.30a is not reproduced." (the sentence that ends "…while the mass is still falling (Fig. mass)."): add

> A second code, written from the field equations and sharing no code with the first, read their data on a uniform grid of their size (9601 points) at the point where $E(x^+,x^-)$ for $x^+=12$, $16$, $20$ meet, as their
> Fig.~7 does: it finds $0.215a$ to $0.250a$ against their $0.296a$ to $0.42a$. The horizon is not resolved on such a grid at those $x^+$, and the energy at the last grid node before it reads $5\%$ to $50\%$ too high
> in a planted Schwarzschild of known mass, but the point where the three curves meet lies before that node and is not affected.

(Numbers to be checked against `paper_numbers.py` if they enter the paper.)

## Limits

- D = 4, [SH02]'s six rows, one second code. Their scheme is not available; this code follows their described step structure, not their source. A mismatch here is a statement about this code on their data.
- M_c's location is uncertain to a few 1e-3 where the curves merge (the range above), and M_c is not monotone in N at the finest grids; its plateau, 0.218 to 0.254 at N = 76800, is a plateau of the estimator.
- The bars RC3, RC4, GR, NI and those of PL1 to PL3 were set after development runs (raw README, "Changes made during development"); the reading R1 was fixed from the caption of Fig. 7 after the six rows had been looked at in
  development, and no other reading was chosen. `coincide` and the figure were added after the runs of record and change no check.
- x⁻ ≤ 10, N up to 76800 (8 times [SH02]'s grid); the runs are in double precision, one thread each, no zoom.
- The code of record is 16ea4e6 for `planted`, `run` and `read`; the later commit 57113ff adds `graph` and `coincide` only.

## Recommended tasks

1. *[SH02]'s stopping rule and excision in this code.* What: add the iteration of their steps 3 to 4 until max|u_E→N − u_W→N| < 1e-5 (absolute, with a cap of 10 and of 100 iterations) and their cut at |ϑ±| or e^{−f} above 25,
   with the planted Schwarzschild at their grid size as a control. Why: it is the one structural difference left from their text, and the rule cannot be met at the layer. Acceptance: M_c within 5 % of their six values at
   N = 9600, or a stated mismatch with the planted E = M recovered at five or more nodes before the layer; a mutation of the cap changes M_c. Depends on: this note.
2. *Which data move x⁻_H to theirs.* What: scan c_a, c_b, c_c, the Gaussian's argument and the pulse's amplitude convention for the pulse whose E₀ is 1.000 of theirs and x⁻_H the six printed values, on the chain or this code at N = 9600.
   Why: x⁻_H is lower here and in #41 by 0.05 to 0.24 in every row, and a stronger pulse would make it lower still, so the data are not the whole story. Acceptance: E₀ within 0.5 % and x⁻_H within 0.03 of the six rows, or none found over the scan. Depends on: this note, #41.
3. *The mass at the common point against the event horizon.* Joins #247's event-horizon task: compare r_EH/2 with this note's plateau of M_c (0.2193, 0.2183, 0.2216, 0.2536, 0.2440, 0.2396 at N = 76800).
   Acceptance: r_EH/2 within the estimator range of M_c in each row, or the difference stated. Depends on: #247.

## Files

`sh02_second_code.py` (commands `planted`, `run`, `read`, `coincide`, `graph`), `sh02_second_code_output.txt`, `sh02_second_code.svg`, this note; raw `negative-mass-raw/I245-dh610`
(`runs/`: 84 runs of record (json + npz), `runs_logs/`, `planted_record.log`, `read_record.log`, `coincide_record.log`; `mut/`: the eight mutated analyses; `dev/`: development logs and scripts; `scripts/`: launchers).
