# #41's settled mass of family S followed past its limit (#247, part 1)

Script `settled_mass_s_long.py` (coordinator), output of record `settled_mass_s_long_output.txt` (`analyze_a1`). Runs on
surface-laptop-4, raw `I247-win` (K = 28 record 718ee15e, amendment A1 34e85fa4), criteria declared there before each run.

**Family S's apparent-horizon mass at D = 4 stays settled past #41's limit. With K = 34 zoom levels, e^{−f} reaches 2.6e10 at
x⁺ − x⁺_f = 15.25, and from x⁺ − x⁺_f = 8 to 15, M stays within 3.8e-6 of M(8) at h = 0.0025 and 7.9e-6 at 0.005. The deeper chain
only appends to #41's series: on #41's window the mean agrees with #41's to 5e-8 at the two finest h.**

## Method

- #41's `settled_mass.py` with K = 34 (A1; the record used 28) and dxp = 18, δ = 1e-8, #41's p*ₕ at h = 0.02, 0.01, 0.005,
  0.0025. Nothing else changes.
- The record at K = 28 failed PL and LIM as declared, for reasons of the check's design: K = 28 ends at x⁺ − x⁺_f = 12.75, short of 15,
  and PL compared means over different windows while M was still falling. Amendment A1 (raw README) fixed both before the K = 34 runs.
  Its flatness window [8, 15] and its two gated h were chosen after the K = 28 readings.

## Results (A1)

| h | v end | PREF (K = 34 vs 28) | PLc: mean on [5, 9.45] − #41's | FLAT: max \|M(v) − M(8)\|, v ∈ [8, 15] | plateau mean [8, 15] |
|---|---|---|---|---|---|
| 0.02 | 15.24 | 0 | −4.60e-6 | 1.39e-4 | 0.223136039 |
| 0.01 | 15.24 | 0 | −1.11e-6 | 3.16e-5 | 0.223092977 |
| 0.005 | 15.25 | 0 | +4.46e-8 | 7.86e-6 | 0.223084207 |
| 0.0025 | 15.25 | 0 | −5.26e-8 | 3.84e-6 | 0.223082469 |

- LIM34, PREF, PLc, FLAT (gated at 0.005 and 0.0025, bar 1e-5) and PT34 pass. The planted Schwarzschild at K = 34 has e_M 1.44e-4,
  3.46e-5, 8.90e-6, 2.27e-6. The mutation `pl_shift` fails FLAT alone, as declared.
- The plateau over [8, 15] converges with observed order 2.30 and 2.34. The Richardson value from h = 0.005 and 0.0025 is
  0.22308189; that is an extrapolation, not an enclosure.
- The issue's first line ("unchanged to 1e-5 up to x⁺ − x⁺_f = 15") holds at h = 0.005 and 0.0025. At h = 0.02 and 0.01 the horizon
  reading scatters by more than 1e-5 (FLAT 1.4e-4 and 3.2e-5).

## Cross-machine (coordinator's review)

- The Mac's rerun of the K = 34, h = 0.0025 job against the laptop's: same columns, |ΔM| ≤ 1.6e-6 everywhere, and the [8, 15] plateau
  means differ by 8e-8 (0.22308239 against 0.22308247). Mac FLAT is 3.6e-6.
- At h = 0.02 the K = 28 series differ by up to 9.1e-5 between the machines, from the first columns on (8.8e-8 at v = 1). That is
  within the coarse h's own scatter (FLAT 1.4e-4). #41's review put the settled value's cross-machine reproducibility at about 2e-5,
  which these numbers bound at the finest h.

## Not done here

Part 2 of #247, the event horizon (the outgoing null ray that stays on the horizon, and r_EH/2 against M_AH), needs new code. It is
filed as a follow-up.
