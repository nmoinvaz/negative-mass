# G's D = 4 stall restarted a second time at t = 34 (#388)

Code: [settled_mass_restart2.py](settled_mass_restart2.py) (the second restart, its checks and mutations; imports #284's
`settled_mass_restart.py` and through it #266's `settled_mass_b.py`, #225's `throat_locus.py`, #40's `threshold.py`,
#39's `dn.py` and #255's `throat_drift.py`, all unchanged).
Output of record: [settled_mass_restart2_output.txt](settled_mass_restart2_output.txt)
(`python3 settled_mass_restart2.py analyze --raw=<negative-mass-raw>/I388-mac --i284=<negative-mass-raw>/I284-mac/runs`
from `notes/wormhole_evolution`, exit 1: 2 of 51 checks fail, `T3:resolve` at both h, below).
Raw output, with the criteria written before the runs of record: negative-mass-raw `I388-mac` (README with every check,
bar and mutation; `runs/`, `pilot/`, `dev/`, `scripts/`, `settled_mass_restart2.svg`).
Status words as in AGENTS.md: every number is *numerical evidence*; what is not shown is marked *conjecture*.
Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, t = (x⁺ + x⁻)/√2, τ the proper time
of the throat locus.

![r_th and its speed for both restarts and both h, the second restart against the first, and the h-difference](settled_mass_restart2.svg)

The figure is drawn by `plot_settled_mass_restart2.py` in the raw folder named above.

## Answer

**The tuned member of G keeps its stall to t = 59 to 60 at both h, and its speed levels off: dr_th/dτ rises from
1.52e-3 at t = 36 to 1.556e-3 at t = 45 and stays there to t = 55 (1.558e-3 at 50, 1.552e-3 to 1.554e-3 at 55).**
A second restart at t = 34 of #284's pair, with the mode's amplitude bisected again to the rounding of the data, reads
to t = 59.0 (h = 0.01, where |odd| reaches 3e-4) and to the reach of #284's rays, t = 59.3 (h = 0.005, |odd| = 1.3e-4
there, 3e-4 extrapolated at t = 60.1): the first pair ended at t = 40.9 to 42.6.
r_th = 1.03434 at t = 40, 1.04192 at 45, 1.04953 at 50, 1.05714 at 55 (h = 0.005, grid arm); γ₁ = 0.046429, 0.046083,
0.045743, 0.045411.
A fit dr_th/dτ = a + c e^{−κ(τ−τ₀)} on t = 36 to 56 gives a = 1.5569e-3 (h = 0.01) and 1.5576e-3 (0.005), κ = 0.31 and
0.30 (grid arm), against #284's 1.54e-3 to 1.59e-3 and κ = 0.13 to 0.19 from windows that ended at t = 38 to 40.
The radius still rises at this speed at t = 55; no limit is seen.
#284's r_th(40) = 1.03436 (h = 0.005) carried 2.5e-5 of the unstable mode (its mean was off the threshold by 0.23 of
its pair's half-width, and its |odd| is 1.1e-4 there); the second restart gives 1.03434 (at h = 0.01 #284's 1.03432 was 1.1e-5 low).
The issue's test is met on the grid arm (r_th differs from #284's by 1.3e-7 and 2.8e-7 for t ≤ 36, bar 1e-5) and not met
on the resolve arm (1.24e-5, 1.42e-5): the resolve arm's first pair is itself contaminated to |odd₁(36)| = 1.7e-5 and
3.2e-5, and the difference is 0.74 and 0.44 of that (below).

| acceptance (issue #388) | verdict | numbers |
|---|---|---|
| second restart at t₂ = 34 on the first pair's own throat locus, A₂ bisected on the fate to the rounding floor (fate runs to t = 80), pair read to the end of its readable stall | **met** | 42 fate runs per arm and h, hi − lo = 8.3e-36 = 1e-12 × 2δ′, none undecided; α* = A₂*/δ′ = +0.719, −0.235 (grid, h = 0.01, 0.005), −0.129, +0.521 (resolve): the first mean was 0.13 to 0.72 half-widths off the threshold; lifetimes at the floor 58 to 73 (median 69.2, 67.9 grid; 63.7, 63.7 resolve; the first restart's: 40 to 54); read to t = 59.0 / 59.3 (grid), 55.8 / 55.3 (resolve) |
| planted and reproduction before the real reading, each with a mutation | **met** | unchanged members' own rays through corner 2 reproduce #284's continuation window bit for bit (REP2); the unchanged pair read from corner 2 reproduces #284's stored locus exactly (REP2c: 0.0 in r on 1729 to 4759 common slices) and its collapse event in the same cell at the same time (REP2d); planted mode ± 0.3δ′ recovered to 4e-9 to 6e-8 (bar 1e-5); a moving throat through two restarts at the first restart's truncation error (PLANT2-MOVE); 16 of 16 mutations fire exactly their declared sets |
| r_th(t) of the second restart equals #284's (same h, grid arm) for t ≤ 36 to 1e-5 | **met on the grid arm; not met on the resolve arm** | grid: max |Δr| = 1.3e-7 (h = 0.01), 2.8e-7 (0.005), and r₂ − r₁ = α* odd₁(t) to 5e-8, 1e-7 (T3b) out to t = 42.6, 40.9; resolve: 1.24e-5, 1.42e-5 at t = 36 |
| speed at t = 40, 45, 50, 55, r_th, γ₁ and the end of the pair at both h, with the h-difference | **reported** | table below |
| graph of r_th(t) and dr_th/dτ(t), both restarts, both h | **done** | figure above |

Controls: 51 checks, 49 pass, 2 fail (`T3:resolve` at h = 0.01 and 0.005). The criteria were not moved: the README
with the bars and the mutation sets was committed (raw f0c9a6ed, code 8d90c88) before the runs of record. In the
development set (h = 0.02) four things were changed, before the README was written: the bracket (−δ′, +δ′) is no longer required to hold the
threshold of the resolve arm (it does not at h = 0.02: α* = +40, see Limits), T3b applies to the grid arm only, END
counts the reach of the rays, and PLANT2-SHIFT's bar went from 1e-2 to 1e-5.

## What was run

- The pair of #284 (its final bracket A*₁ ∓ δ′ of each arm, δ′ = 4.5e-24, a few ulp of the data) rebuilt with
  `Restart.data` and evolved with `dn.row_step` (`rays_of`) to corner 2 = the node (x⁺₂, x⁻₂) of its own throat locus at
  the slice s₂ = round(34√2/h) (the stored locus; corner (2576, 2232) h at h = 0.01 and (5152, 4465) h at 0.005,
  t = 33.998 and 34.001, l = 2.43, r_th = 1.02537; the node lies 2.2e-5 and 3.8e-6 above the locus' minimum, bar
  h²/4). The two rays through it are kept as far as #284's rays reach (t = 59.3 on the diagonal), with a 200 × 200 window.
  The pair's odd part at the corner is 1.9e-8 (h = 0.01) and 1.3e-7 (0.005) on the grid arm, 1.8e-6 and 3.4e-6 on the resolve
  arm, growing at 1.15 per unit t.
- The second restart is #284's `Restart` unchanged on these rays: fields mean + A₂ Q₂, Q₂ = (b − a)/(2δ′), so that
  A₂ = ∓δ′ are the members; r unchanged (grid) or re-solved from the ray constraint (resolve).
  A₂ is bisected on the fate (#40's events through `dn.evolve`, rectangle to t = 80) from (−δ′, +δ′) to hi − lo ≤
  1e-12 × 2δ′ in 42 fate runs (40 to 48 s at h = 0.01, 170 to 190 s at 0.005 on the loaded Mac). The pair read is the final
  bracket, through #284's `read_cmd` (sweep of the triangle, the corner's t and l offsets added, locus, τ, r_th, γ₁ on
  the mean profile every 0.5 in t from 4 after the corner).
- The fate runs end at the floor at t = 58 to 73, so the horizon t = 80 decides every run (the pilot at h = 0.005 gave
  61 to 70). An expansion event is #40's diagonal cell of the rectangle, so its time depends on the corner (2 later at
  corner 1 than at corner 2 for the same member); the collapse event's does not, and REP2d compares it.
- Per h: 13 commands in two lanes (one per arm), all exit 0; 2.8 min (h = 0.01) and 9.8 min (h = 0.005) wall on the
  loaded Mac, nice 10, one thread each. Development at h = 0.02 and 16 mutation sets: `dev/` in the raw folder.

## The tuned member to t = 55

Grid arm, both h; the resolve arm is in the output. dr_th/dτ is #255's local slope of the pair's mean; the mean may carry
the unstable mode up to |odd|, so its speed is uncertain by up to 1.15 |odd| (3.8e-6 at t = 55, h = 0.01; 1.2e-6 at 0.005).

| t | h | r_th | dr_th/dτ | γ₁ | \|odd\| | #284's r_th | #284's dr_th/dτ |
|---|---|---|---|---|---|---|---|
| 36 | 0.01 | 1.0283330 | 1.5210e-3 | | 2.6e-15 | 1.0283329 | 1.5208e-3 |
| 36 | 0.005 | 1.0283394 | 1.5212e-3 | | 4.2e-15 | 1.0283397 | 1.5216e-3 |
| 40 | 0.01 | 1.0343278 | 1.5437e-3 | 0.046428 | 2.7e-13 | 1.0343165 | 1.5302e-3 |
| 40 | 0.005 | 1.0343351 | 1.5439e-3 | 0.046429 | 8.2e-14 | 1.0343604 | 1.5738e-3 |
| 45 | 0.01 | 1.0419079 | 1.5561e-3 | 0.046082 | 6.2e-11 | | |
| 45 | 0.005 | 1.0419163 | 1.5564e-3 | 0.046083 | 1.9e-11 | | |
| 50 | 0.01 | 1.0495210 | 1.5578e-3 | 0.045742 | 1.6e-8 | | |
| 50 | 0.005 | 1.0495305 | 1.5580e-3 | 0.045743 | 4.8e-9 | | |
| 55 | 0.01 | 1.0571248 | 1.5521e-3 | 0.045410 | 3.8e-6 | | |
| 55 | 0.005 | 1.0571370 | 1.5542e-3 | 0.045411 | 1.2e-6 | | |

| | h = 0.01 | h = 0.005 |
|---|---|---|
| end of the readable pair (\|odd\| = 3e-4), second restart, grid | t = 59.00 | beyond the reach of the rays, t = 59.32 (\|odd\| = 1.3e-4; 3e-4 extrapolated at 60.09 from the last 3, growth 1.09 per unit t) |
| the same, resolve arm | t = 55.83 | t = 55.26 |
| the first pair's end, grid / resolve | t = 42.64 / 38.57 | t = 40.92 / 37.99 |
| h-difference of r_th (0.01 minus 0.005, grid) at t = 40, 45, 50, 55 | −7.3e-6, −8.4e-6, −9.5e-6, −1.2e-5 | |
| h-difference of dr_th/dτ at t = 40, 45, 50, 55 | −2.4e-7, −2.3e-7, −2.4e-7, −2.1e-6 (the last inside the bound 4e-6) | |
| speed fit a + c e^{−κ(τ−τ₀)}, t = 36 to 56, \|odd\| ≤ 1e-5, grid | a = 1.5569e-3 ± 2e-7, c = −3.9e-5, κ = 0.307 ± 0.008 | a = 1.5576e-3 ± 1.4e-7, c = −3.9e-5, κ = 0.295 ± 0.006 |

- **The speed levels off.** It rises by 1.2e-5 from t = 40 to 45, by 1.7e-6 from 45 to 50, and is 1.552e-3 to 1.554e-3 at
  55 (within its bound of 50). The fit's a is 1.557e-3 at both h (they differ by 7e-7, and the formal errors are 2e-7:
  the windows are the same, so this is the resolution's difference); κ = 0.30 against #284's 0.13 to 0.19.
  Post hoc: the fit and the `max` line in the output were added after the runs of record were read, and gate nothing.
- **r_th(t) beyond t = 40 rises at the constant speed** 1.557e-3: 0.0288 from t = 36 to 55. Whether the member departs later is not
  decided: the pair is at |odd| = 1e-4 at the reach of the rays.
- **γ₁ keeps falling**, 0.046429 at t = 40 to 0.045411 at 55 (h = 0.005), by 6.6e-5 per unit t over t = 50 to 55 (7.1e-5 at
  t = 30 in #284); both h agree to 1e-6 (grid; the resolve arm to 9e-6 at t = 55).
- **The two h** differ in r_th by 5e-6 at t = 30 (#284), 7.3e-6 at 40 and 1.2e-5 at 55: the difference grows slowly with
  t and is below 1e-5 to t = 50; the speed differs by 2.4e-7 to t = 50.
- **#284's numbers at t = 40 carried the mode.** Its r_th(40) = 1.0343604 (h = 0.005) is 2.5e-5 above this restart's;
  its speed there, 1.5738e-3, is 3.0e-5 above. The difference is α* odd₁(t) to 1e-7 (T3b), as it should be: the first
  restart's mean was off the threshold by α* = −0.235 (h = 0.005) and +0.719 (h = 0.01) half-widths of its pair, whose
  |odd₁| is 1.1e-4 (h = 0.005) and 1.6e-5 (0.01) at t = 40 (so #284's r_th(40) at h = 0.01 was 1.1e-5 low, and its speed
  1.35e-5 low). At t ≤ 36 the two restarts agree to 1.3e-7 and 2.8e-7.

## What failed, and what it is made of

`T3:resolve`: r_th(second) − r_th(first) = −1.24e-5 (h = 0.01) and +1.42e-5 (0.005) at t = 36, bar 1e-5. On the resolve
arm, the first restart's pair has |odd₁(36)| = 1.68e-5 and 3.22e-5 (its floor is higher than the grid arm's: its pair
ends at t = 38.6 and 38.0, the grid arm's at 42.6 and 40.9), and |r₂ − r₁| / |odd₁| = 0.74 and 0.44 at t = 36, inside
the mean's contamination bound; on the grid arm |odd₁(36)| = 1.8e-7 and 1.2e-6, and the ratio is α* to 5 digits.
The re-solve also changes the data on the window rays by 6.7e-6 (h = 0.01) and 5.0e-7 (0.005) in r (4e-5 and 1e-6 over
the window): those carry a part of the unstable mode (that is why T3b is stated for the grid arm only), and the resolve
arm's difference is not only the removed mode. So the failure is the bar (1e-5, the issue's) meeting the first resolve
pair's own contamination (post hoc reading, computed from the stored runs; not tested otherwise).
The issue's test is stated for the grid arm, where it holds with a margin of 35 to 80.

## Error bars of r_th and of the speed (kept separate)

| kind | what | size | what it is |
|---|---|---|---|
| value | pair mean of the final bracket, r_th at t = 40 / 55 | 1.034335 / 1.057137 (h = 0.005, grid) | |
| h | r_th(40), 0.01 against 0.005 | −7.3e-6 (grid), −1.5e-5 (resolve) | two resolutions; second order would give a Richardson correction of 1/3 of it |
| data construction | resolve minus grid, r_th(40) | −1.0e-5 (h = 0.01), −2.5e-6 (0.005) | two ways to give r on the rays |
| contamination of the mean | \|odd\| of the pair at t | 8e-14 (40), 1.9e-11 (45), 4.8e-9 (50), 1.2e-6 (55) at h = 0.005; 3.8e-6 at 55 for h = 0.01 | the final bracket's own odd part, an upper bound for the mean's error and 1.15 times it for the speed |
| #284's restart | what its r_th(40) carried | +2.5e-5 (h = 0.005), −1.1e-5 (0.01) | α* odd₁(t); removed here |

## What this says, and does not

- *Shown (numerical evidence):* after the second restart the tuned member of G at D = 4, B = 0.1 reads to t = 59 to 60 at
  both h. Its radius rises from 1.0283 (t = 36) to 1.0571 (t = 55) at a speed that rises from 1.52e-3 to 1.556e-3 by t = 45
  and then stays within 6e-6 of it; γ₁ falls from 0.04643 (t = 40) to 0.04541 (t = 55). The two h agree in r_th to 1.2e-5 and in the
  speed to 2.4e-7 (t ≤ 50). The second restart reproduces #284's continuation bit for bit on unchanged data and its r_th to
  1.3e-7 to 2.8e-7 for t ≤ 36 (grid arm); a planted mode is recovered to 6e-8 and a planted moving throat to the scheme's
  truncation error through two restarts.
- *Not shown:* any limit of r_th (the pair is at the reach of the rays at h = 0.005, and ends at t = 59.0 at h = 0.01); that
  the speed stays at 1.557e-3 after t = 55 (the fit's a is read over t = 36 to 56 at |odd| ≤ 1e-5); the settled mass
  beyond t_dep = 38 (no chain was run from the second corner; #387's task 2); the order in h of the restart (two h); that
  the resolve arm's higher floor is the RK4's rounding (a reading of #284, not tested).
- A₂* is the offset of the first restart's *mean* from the threshold, in half-widths of its pair: so the first restart's
  r_th(t) beyond t ≈ 36 carries α* odd₁(t) of the mode, and the second restart's carries ≈ 0.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_restart.md` *Answer* ("r_th = ... 1.03436 at t = 40 (h = 0.005, grid arm)"; "speed ... still slowly
   rising"): the second restart gives 1.03434, and the speed levels off at 1.557e-3 by t ≈ 45.
2. `settled_mass_member.md` Limits ("the speed ... keeps rising, to 1.52e-3 at t = 36", "1.52e-3 at t = 36, still rising")
   and Recommended task 2: the speed is 1.557e-3 from t ≈ 45 to 55, no longer rising.
3. `critical_ghost.md` §1.3 *Update from #284* ("1.52e-3 at t = 36") and `throat_drift_b3.md` ("At D = 4, #284 found the same:
   the speed still rising to t = 36"): same; the ratio to #255's 0.026 is then 17 to 25 at t = 20 to 36 and 17 at t ≥ 45.
4. `settled_mass_restart.md` Recommended task 2 (this issue): done here.

## Proposed text (for the coordinator; none applied)

**`settled_mass_restart.md`**, after the *Answer*: "A second restart at t = 34 (#388, `settled_mass_restart2.md`) removes
the mode that #284's mean carried (+2.5e-5 in r_th at t = 40, h = 0.005): r_th(40) = 1.03434, and the speed levels off at
1.557e-3 from t ≈ 45 (grid arm, h = 0.01 and 0.005); the pair reads to t = 59 to 60."

**`settled_mass_member.md`**, Limits bullet on the speed: replace "still rising" by "levels off at 1.557e-3 from t ≈ 45
to 55 (#388; fit a + c e^{−κτ}, κ = 0.30, t = 36 to 56)".

**`critical_ghost.md` §1.3**, after the *Update from #284* bullet:

> - *Update from #388* (`wormhole_evolution/settled_mass_restart2.md`; *numerical evidence*):
>   - A second restart of #284's pair at t = 34, with the mode's amplitude bisected again to the rounding of the data, carries the tuned member of family G (D = 4, B = 0.1) to t = 59 to 60.
>   - r_th = 1.0343 a at t = 40, 1.0495 a at t = 50, 1.0571 a at t = 55 (h = 0.005); γ₁ = 0.04643, 0.04574, 0.04541. The speed of the radius rises from 1.52e-3 at t = 36 to 1.556e-3 at t = 45 and stays there to t = 55.
>   - No limit of the radius is seen. That the settled mass follows it is #387's question (M/r_th = 0.2356 to t_dep = 38).

**Paper V**, the sentence added by #284: replace "followed by restart to $t=40$, is still rising there ($1.034a$, speed
$1.5\times10^{-3}$; \#284)" by "followed by two restarts to $t=55$, rises at the constant speed $1.56\times10^{-3}$
($1.057a$ at $t=55$; \#284, \#388)". `paper_numbers.py` would check 1.0343, 1.0571 and 1.556e-3 from
`settled_mass_restart2_output.txt`.

## Limits

- D = 4, B = 0.1, family G; h = 0.01 and 0.005 (0.02 is the development set); two restarts, corners at t = 18 and 34;
  the second pair reads as far as the first restart's rays reach (t = 59.3), so at h = 0.005 its end is not seen.
- The second restart's data are #284's pair (A*₁ ∓ δ′, δ′ a few ulp of the data): the pair's own A scale is not exact (its
  data differ at the rounding), so A₂* is read in half-widths of that pair (α*), not as a physical amplitude.
- The bracket (−δ′, +δ′) holds the threshold of both arms at h = 0.01 and 0.005 (α* = −0.13 to +0.72), but not at h = 0.02
  for the resolve arm (α* = +40: the re-solve's O(h²) data change is 7e-5, larger than the pair's odd part there).
- The speed is read at |odd| ≤ 1e-5; the fit's a is read at t = 36 to 56 and the two h differ by 7e-7. r_th and γ₁ are read at
  |odd| ≤ 3e-4.
- The resolve arm's T3 fails by the first pair's contamination (above); the resolve arm's second pair ends at t = 55 to 56
  and its speed there is off (1.4e-3 and 1.76e-3 at t = 55, |odd| = 1.2e-4 and 2.3e-4).
- The run-level mutations were rerun at h = 0.02 only; `Unmut` keeps #284's first restart unmutated, so a mutation of the
  `Restart` hits only the second.
- The code shares `dn.row_step` and the readers with #284 and #267; what is new (the corner from the stored locus, the rays
  through it, the second bisection) is tested by the planted cases and the reproduction checks, not by an independent code.

## Recommended tasks

1. *M beyond t_dep = 38 from the second corner* (#387's task 2). What: #387's chain from the second restart's rays at
   t_dep = 38 to 55, and t_dep = 30, 34 from both corners. Why: M has no limit in sight; the second restart carries the
   member to t = 59. Acceptance: M at t_dep = 30, 34 from the second corner within 3e-5 of #387's; M(t_dep) and M/r_th
   reported to t_dep = 50. Depends on: this note; #387.
2. *A third restart.* What: the pair of this note restarted at t₃ ≈ 50 (|odd| ≈ 1e-8) with a first-restart base whose rays
   are regenerated to t_cap = 90 (check first that the first nr + 1 nodes of the grid arm's rays, 4812 and 9621, are
   bit-identical to #284's). Why: the pair is at the reach of #284's rays at h = 0.005 and |odd| = 3e-4 is at 60. Acceptance: r_th(t)
   equals this note's for t ≤ 52 to 1e-5 (grid arm); the speed at t = 60, 65, 70 reported with the end of the pair.
   Depends on: this note.
3. *The speed's relaxation* (#389). What: #272's D = 4 linear spectrum against κ = 0.30 and a = 1.557e-3 of the fit
   here (t = 36 to 56). Why: the windows of #284 gave κ = 0.13 to 0.19 and disagreed by 3 % in a; this window is longer and
   both h agree to 7e-7 in a. Acceptance as in #272. Depends on: #272.
4. *Is the resolve arm's higher floor the RK4's rounding?* What: the re-solve of r by RK4 in double-double (or the
   grid's r with the re-solve's O(h²) change removed) at corner 1 of #284 at h = 0.01. Why: #284 read the resolve pair's
   earlier end (t = 38.6, 38.0, against 42.6, 40.9) as the re-solve's rounding, untested; it makes T3 fail here.
   Acceptance: the resolve pair's end within 1 of the grid pair's, or the reading is false. Depends on: #284.

## Files

- [settled_mass_restart2.py](settled_mass_restart2.py): `base2`, `tune2`, `read2`, `repro2`, `move2`, `analyze`; `CRIT`,
  `MUTATIONS`.
- [settled_mass_restart2_output.txt](settled_mass_restart2_output.txt): `analyze` on the runs of record (exit 1).
- negative-mass-raw `I388-mac`: README (criteria, mutations, development findings), `runs/h<h>/<arm>/`, `pilot/`, `dev/`,
  `scripts/{run_h,run_muts}.sh`, `plot_settled_mass_restart2.py`, `data_graphs.py`, `settled_mass_restart2.svg`,
  `settled_mass_restart2_graph_output.txt`.
