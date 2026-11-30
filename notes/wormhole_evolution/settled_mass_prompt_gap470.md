# G's last-trapped-stretch mass at the finer ET edges (#470)

Script `settled_mass_prompt_gap470.py` (coordinator; #396's `analyze_cmd` unchanged on #396's series with I470-win's three in place),
output of record `settled_mass_prompt_gap470_output.txt`. Runs on surface-laptop-4, raw `I470-win` (469fcc49): `fine30` at h = 0.005
(B = 0.175, 0.2) and `edge --tol=1e-14` at h = 0.01 (B = 0.155, resumed from #395's points), then `read` and `read --fill`; code main
db4ee7a (#470's options). 10 steps, 22 min 43 s; 5.55 GiB per h = 0.005 point. Criteria declared in `I470-win`'s README before the runs.

**#396's verdicts stand and the h comparison now reaches the edge's last three decades at both B: at h = 0.005 the mass of the last
trapped stretch again rises toward the edge as a logarithm (LOG at B = 0.175 and 0.2), and the two h give the same M_gap to 1.1e-3
(B = 0.175, window from 6.9e-13) and 2e-4 (B = 0.2, from 2.2e-11). The h = 0.005 series do not reach d = 1e-13: below 6.9e-13 (B = 0.175)
and 2.2e-11 (B = 0.2) the last trapped stretch does not end on the X = 30 square, as at h = 0.01, where #394 needed X = 60. At B = 0.155
(h = 0.01, to d = 1.9e-13) the declared test reads LIMIT (S1 0.042, bar 0.05), but M_gap moved from 0.529 (#396, window from 2.7e-10)
to 0.551: the "limit" depends on the window.**

| series | d_lo, #396 | d_lo, #470 | S1 | M_gap | κ₆ | outcome |
|---|---|---|---|---|---|---|
| X30 B 0.175 h 0.005 | 1.23e-10 | 6.86e-13 | 0.057 | 0.5821 | −0.0051 | LOG (#396: LOG, 0.5540) |
| X30 B 0.175 h 0.01 (#396) | 6.97e-13 | — | 0.064 | 0.5810 | −0.0052 | LOG |
| X30 B 0.2 h 0.005 | 6.92e-10 | 2.15e-11 | 0.084 | 0.6159 | −0.0062 | LOG (#396: LOG, 0.5805) |
| X30 B 0.2 h 0.01 (#396) | 2.38e-11 | — | 0.081 | 0.6161 | −0.0065 | LOG |
| X30 B 0.155 h 0.01 | 2.73e-10 | 1.86e-13 | 0.042 | 0.5507 | −0.0033 | LIMIT (#396: LIMIT, 0.5289) |

- RUNS met: every step rc 0; brackets 7.3e-15, 9.9e-15 (ET | RC) and 9.5e-15; the B = 0.155 bisection resumed from #395's stored
  points (21 new runs). The series' smallest read d are 4.0e-14, 2.5e-14, 3.3e-14; points below 1e-13 are read and reported apart by
  #396's floor, and 3, 5, 1 rows are excluded because their last stretch does not end at dead cells (`end`).
- #396's 25 checks all pass on the combined root, G3 (coverage) included.
- G5 at B = 0.155 compares h = 0.01 (now from 1.9e-13) with #396's h = 0.005 (from 2.7e-10): different windows, so its pass (0.040 against
  0.05) is not an h comparison. At B = 0.175 and 0.2 the windows agree to 2 % and 10 %, so those passes are.

## What it changes

#396's "the one open h comparison below 1.2e-10" is closed at B = 0.175 to 6.9e-13 and at B = 0.2 to 2.2e-11. Done in #481
([`settled_mass_prompt_x60h005.md`](settled_mass_prompt_x60h005.md); *numerical evidence*): X = 60 at h = 0.005 reads the series to
d = 1.0e-13 at both B, LOG at both (S1 0.055, 0.081), and its M_gap (0.6006, 0.6723) equals the h = 0.01 series' to 1e-4 and 1.3e-3 over
the common window. The B = 0.155 LIMIT is a statement about the declared bar, not a
settled mass: M_gap rose by 0.022 over three more decades.
