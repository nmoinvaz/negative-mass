# G at D = 6 at h = 0.00125: B = 0.15 to 1e-12 and B = 0.2 at a second h (#444, #445)

Script `drift_b6_h2.py` (coordinator), output of record `drift_b6_h2_output.txt`. Runs on surface-laptop-4, raw `I444-win` (6c583540),
with `drift_b6_long.py` (#326) unchanged; compared with #326's pairs (`I326-dh610`). Criteria declared in `I444-win`'s README before the runs.

**Every declared check passes. Halving h moves the throat speed ṙ by at most 1.5e-5 at t = 8 and 3.5e-6 at t = 10, 12, at both B, and
the exponent of ṙ between B = 0.15 and 0.2 is 0.7572 at t = 8 at both h: its resolution part is +0.0000 (−0.0001 to +0.0001 at
t = 10, 12). So 0.757 has no h dependence to 1e-4.**

| check | B = 0.15 (#445) | B = 0.2 (#444) |
|---|---|---|
| BIS | hi − lo 9.46e-13 (bar 1e-12), 40 runs (29 stored from #326), p*ₕ 3.379532949516932e-2 | 4.30e-10 (bar 5e-10), 32 runs, p*ₕ 7.658660195953138e-2 |
| JOB | fates (−1, +1), T = 27.17, 38.74, X = 60 | both h: fates (−1, +1), T = 26.4 to 40.9 |
| RD, ṙ(8, 10, 12) | h 0.00125 against #326's h 0.0025 (both ∓ 1e-10): −1.38e-5, −3.25e-6, +3.54e-6 | h 0.00125 against 0.0025 (both ∓ 3e-9): −1.53e-5, −1.20e-6, +1.60e-6 |
| NO, max \|odd\| over t ≤ 12 | 3.26e-6 | 2.78e-5 (h 0.00125), 2.80e-5 (h 0.0025) |
| center offset | — | not run (not a step of the kit) |

- Bar on RD: 1e-4; on NO: 3e-4. The mutation `rdot_off` (+2e-4 on the h = 0.00125 ṙ) fails RD at both B.
- Reported: B = 0.15's new pair (∓ 1e-10) against #326's h = 0.00125 pair at ∓ 1e-8 differs by 5e-7 to 1.7e-5; B = 0.2's h = 0.0025 pair
  at ∓ 3e-9 against #326's at ∓ 1e-10 by 6e-10 to 1.2e-8. The pair half-width does not matter at this level.
- Cost on the laptop: 2 h 12 min (B = 0.15) and 2 h 42 min (B = 0.2), 0.2 to 0.46 GiB per run.

## What it changes

`drift_b6.md`'s exponent table gets its last two resolution parts (−0.0001 from #326, +0.0000 here), and caveat 9 no longer holds.
The center-offset effect of #444's acceptance was not measured.
