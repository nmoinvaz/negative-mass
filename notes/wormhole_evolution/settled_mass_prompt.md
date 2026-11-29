# The prompt branch of family G above the end of the stall (#287)

Script `settled_mass_prompt.py` (coordinator), output of record `settled_mass_prompt_output.txt` (`summary`); maps run on
surface-laptop-4, raw `I287-win` (912c5e73), criteria declared there before the runs. Independent check `I287-mac-review/ind287.py`.

**G's collapse side above the stall (B = 0.165, 0.175, 0.2, D = 4, p*ₕ − 1e-8) has no lasting apparent horizon. Along the r₊ = 0
curve, r₋ is negative only on a stretch x⁺ ≈ 3.6 to 4.7–5.4, then turns positive and keeps growing to the end of level 0 (+0.47 to
+0.58 at x⁺ ≈ 8.3–8.8). #41's chain reports "horizon lost" because this trapped stretch ends, not because its finder fails. The issue's
settled mass does not exist at δ = 1e-8.**

## Method

- #41's level 0 on G's member at p*ₕ − 1e-8 (#266's p*ₕ: its bisection at B = 0.2, its stall-scan rows at 0.165 and 0.175, hi − lo
  ≤ 1e-12). Every + to − zero of r₊ along x⁻ in every column is recorded, with r, r₋ and e^{−f} there (`map`, `mapall`).
- A first look raised #41's trapped bar as r₋ < −tol min(1, e^{−f}) (`track_prompt`). It reproduces #266's B = 0.1 chain bit for bit
  and carries the B = 0.2 tracker six columns further, to the same end. The diagnosis is posted on the issue.

## Results

| B | h | trapped stretch (x⁺) | max r on it | r₋ at the last crossing (x⁺) |
|---|---|---|---|---|
| 0.165 | 0.02 | 3.630 to 5.750 | 1.0731 | +0.391 (9.19) |
| 0.165 | 0.01 | 3.635 to 5.435 | 1.0733 | +0.461 (8.84) |
| 0.165 | 0.005 | 3.633 to 5.363 | 1.0734 | +0.472 (8.75) |
| 0.175 | 0.02 | 3.650 to 5.210 | 1.0840 | +0.506 (8.69) |
| 0.175 | 0.01 | 3.645 to 5.055 | 1.0843 | +0.522 (8.46) |
| 0.175 | 0.005 | 3.648 to 5.038 | 1.0844 | +0.534 (8.45) |
| 0.2 | 0.02 | 3.690 to 4.770 | 1.1145 | +0.578 (8.29) |
| 0.2 | 0.01 | 3.675 to 4.755 | 1.1146 | +0.577 (8.26) |
| 0.2 | 0.005 | 3.678 to 4.748 | 1.1147 | +0.582 (8.26) |

- The stretch is the part after x⁺ = 2 with r₋ < −1e-3. Before x⁺ ≈ 1.6 the crossing is the static throat (r₋ = 0 to rounding,
  e^{−f} = 1), and r₋ > 0 from there to x⁺ ≈ 3.6.
- **TS:** the stretch's ends agree between h = 0.01 and 0.005 within 1.35 % (B = 0.165), 0.35 % and 0.16 % (bar 2 %). The end at
  B = 0.165 converges slowest. **UT:** r₋ > 0 at every crossing from the stretch's end + 0.5 to the end of level 0, in all nine maps.
  The mutation `h_mix` fails TS.
- **Independent check** (`ind287.py`, dn.evolve and node differences, sharing only the data and dn's field equations): the stretch at
  h = 0.01 is (3.68, 4.75) at B = 0.2 and (3.63, 5.43) at B = 0.165, against the map's (3.675, 4.755) and (3.635, 5.435). r₋ stays
  positive after it (+0.51 and +0.21 at x⁺ = 8). 4 of 4 pass; the mutation `rm_sign` fails all four.

## What it changes

- Paper V and `settled_mass_b.md` read B ≥ 0.16 as "prompt collapse". At δ = 1e-8 the collapse side forms a trapped region that does
  not last. What #40's fate test calls collapse there is the first trapped cell, not a black hole.
- #286's end of the stall (between B = 0.155 and 0.16) is bracketed by that fate test. Whether the bisected p*ₕ above it separates
  black-hole formation from expansion is now open.
- Level 0 ends at x⁺ ≈ 8.3 to 9.2. *Update from #381 and #386* (`settled_mass_prompt_late.md`; *numerical evidence*): at B = 0.175,
  0.2, p*ₕ ∓ 1e-8, squares to x⁺ = x⁻ = 30 (h = 0.01, 0.005) and 100 (h = 0.02) have one trapped stretch, then r₋ ≈ +0.705 on r₊ = 0
  to the top of the grid, and a throat radius that grows. Both sides are an expanding throat.

## Recommended tasks

1. *The fate of the prompt branch past level 0.* What: evolve G's member at B = 0.175, 0.2 (p*ₕ ∓ 1e-8) to x⁺ = 30 with dn.evolve and
   follow r₊ = 0, r₋ and the throat radius. Why: the trapped stretch ends at x⁺ ≈ 5 and r₋ grows to x⁺ ≈ 8; the late fate is not
   known. Accept: the outcome at x⁺ = 30 (a lasting trapped region, an expanding throat or a recollapse) at two h, with a planted
   Schwarzschild through the same reader. Depends: #287.
2. *What p*ₕ separates above the stall.* What: at B = 0.165, 0.175, 0.2, classify p*ₕ ∓ 1e-8 and ∓ 1e-6 by the lasting fate (task 1's
   reader), not by the first trapped cell. Why: #40's fate test may be bisecting the onset of a transient trapped region there, which
   would move #286's stall end. Accept: the two sides' late fates per B, and whether #286's bracket stands. Depends: task 1.
