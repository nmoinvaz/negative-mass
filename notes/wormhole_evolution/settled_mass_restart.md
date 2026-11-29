# G's D = 4 stall followed past the pair's roundoff floor by restart (#284)

Code: [settled_mass_restart.py](settled_mass_restart.py) (the restart, the checks and their mutations; imports #266's
`settled_mass_b.py` and through it #225's `throat_locus.py`, #40's `threshold.py`, #39's `dn.py`, and #255's
`throat_drift.py` unchanged),
[settled_mass_restart_tables.py](settled_mass_restart_tables.py) and
[settled_mass_restart_post.py](settled_mass_restart_post.py) (tables and post hoc, gating nothing).
Output of record: [settled_mass_restart_output.txt](settled_mass_restart_output.txt)
(`python3 settled_mass_restart.py analyze --raw=<negative-mass-raw>/I284-mac` from `notes/wormhole_evolution`, exit 1: 8
of 45 checks fail, listed below),
[settled_mass_restart_tables_output.txt](settled_mass_restart_tables_output.txt),
[settled_mass_restart_post_output.txt](settled_mass_restart_post_output.txt).
Raw output, with the criteria written before the runs of record: negative-mass-raw `I284-mac` (README with every check,
bar and mutation; `runs/`, `dev/`, `scripts/`,
`settled_mass_restart.svg`). Status words as in AGENTS.md: every number is *numerical evidence*; what is not shown is
marked *conjecture*. Units: a = 1 is the throat radius of the initial static wormhole,
8πG = 1, D = 4, t = (x⁺ + x⁻)/√2, τ the proper time of the throat locus. Re-tuning by restart is the usual way past a
bisection's floor.

![The tuned member's r_th, its speed, the h-difference and γ₁ beyond #267's floor (#284)](settled_mass_restart.svg)

The figure is drawn by `plot_settled_mass_restart.py` in the raw folder named above.

## Answer

**The throat radius of G's tuned member keeps rising to t = 38 to 43, and its speed does not stay at 1.26e-3: it grows
from 1.04e-3 at t = 20 to 1.52e-3 at t = 36, still slowly rising.**
A restart at t = 18 of #267's pair 1e-11, with the mode's amplitude bisected to the rounding of the data, holds the
stall to the rounding floor: the lifetimes of the last ten fate runs are 40 to 54 (the original pair's floor is a
departure at t = 22).
At h = 0.01 and 0.005 the pair's mean reads to t = 38 to 43 (|odd| ≤ 3e-4): r_th = 1.01960 at t = 30, 1.02834 at t = 36
and 1.03436 at t = 40 (h = 0.005, grid arm), γ₁ = 0.04713 at t = 30 and 0.04643 at t = 40.
The extrapolation r_th(20) + 1.26e-3 (τ − τ₂₀) is met at t = 30 (residual +3.4e-4 against 5e-4) and then fails by the
change of speed (+1.7e-3 at t = 36, +2.8e-3 at t = 40).
No limit of the radius is seen. If the settled mass follows r_th as it does at t < 22 (dM/dr_th = 0.277, #267's post
hoc), the plateau at δ ≈ 1e-21 would be about 0.245 a. *Measured in #387* (`settled_mass_restart_chain.md`): the chain
from this restart gives 0.2430 a at t_dep = 38 (δ′ = 9e-21), with dM/dr_th falling to 0.2275, so the 0.245 a is not supported. A second restart at t = 34 (#388, `settled_mass_restart2.md`)
removes the mode this pair's mean carried (+2.5e-5 in r_th at t = 40, h = 0.005): r_th(40) = 1.03434, and the speed levels off at
1.557e-3 from t ≈ 45 (grid arm, h = 0.01 and 0.005); the pair reads to t = 59 to 60.
Eight of the 45 checks fail (the reference's own offset, the re-solve's change of the data, and the noise of a base
realization; below); none of them touches the extrapolation or the speed.

| acceptance (issue #284) | verdict | numbers |
|---|---|---|
| r_th(t) at two h against r_th(20) + 1.26e-3 (τ − τ₂₀) within 5e-4 at t = 30, or the change of speed reported (EXT) | **met at t = 30 at both h and both arms; the speed change is reported** | residual +3.4e-4 to +3.5e-4 (four runs: h = 0.01, 0.005, resolve, grid). dr_th/dτ = 1.04e-3 (t = 20), 1.45e-3 (30), 1.52e-3 (36); residual +7.4e-4 at t = 32, +1.7e-3 at 36. HDIFF: r_th(30) differs by 9.4e-6 (resolve), 5.0e-6 (grid) between the two h (bar 1e-4) |
| the method reproduces #267's r_th(t) to 1e-6 for t ≤ 20 (R20, R20c, G1) | **not met as worded; met after removing the reference's offset (R20c) except resolve at h = 0.01; G1 not met at h = 0.005** | R20 (max over t = 18.5 .. 20): grid 8.5e-7 (h = 0.01, met), 7.6e-6 (0.005); resolve 1.55e-6, 7.9e-6. R20c: grid 1.9e-8, 1.8e-8; resolve 1.40e-6 (not met), 3.5e-7. G1: ≤ 7.4e-6 at h = 0.01, 3.8e-5 at 0.005 (bar 1e-5) |
| a planted case with a known mode and drift goes through the same restart | **mode: met at h = 0.01, not met at h = 0.005 (the base's noise, post hoc); drift: met** | PLANT-SHIFT: the planted shift of ∓3e-12 recovered to 0.6 % and 0.5 % (h = 0.01), and to 0.2 % and **4.1 %** (h = 0.005; bar 1 %). Post hoc: 15 shifts per h give A*(c) = −1.0002 c − 1.9e-14 (h = 0.01) and −1.0106 c + 4.6e-14 (0.005), scatter 1.3e-14 and 3.8e-14. PLANT-MOVE (throat at v = 0.13, r_th = 1): l, r, τ, f errors 1.5e-5, 1.0e-4, 9.2e-5, 2.1e-4 (h = 0.01), 3.8e-6, 2.5e-5, 2.3e-5, 5.1e-5 (0.005): second order. PLANT-EXACT (r re-solved on exact data with f ≠ 0): 3.8e-8, 2.3e-9. PLANT-SERIES met |

Controls: 45 checks, 37 pass, 8 fail (R20 ×3, R20c ×1, G1 ×2, PLANT-SHIFT ×2). 12 of 12 mutations fire exactly their
declared set on the development set (h = 0.02). The criteria were not moved: the README with
the bars and the mutation sets was committed (raw d711dad6, code 9ffdae4) before the runs of record, and R20 (both
arms), R20c (resolve) failed in the development set, as the README says; G1 and PLANT-SHIFT at h = 0.005 passed in it (h
= 0.02).

## What was run

- Base: #267's pair p*ₕ ∓ 1e-11 (its stored p*ₕ, fixed to 5.7e-15) of family G at D = 4, B = 0.1, evolved with
  `dn.row_step` row by row (the call of `dn.evolve` and of `throat_locus.sweep`) to the corner of its throat locus at
  the slice
  s₁ = round(18√2/h): (x⁺₁, x⁻₁) = (1347, 1199) h at h = 0.01 and (2693, 2398) h at h = 0.005, t_c = 18.00, where the
  pair's odd part is 1.6e-4 of r. The two rays through the corner are kept to t = 52 for both members, with a 200 × 200
  window of the continuation;
  the full grid is not stored.
- Restart data (`dn.Data` with `x0p`, `x0m`): the fields are mean + A·Q, Q = (b − a)/(2δ) of the two members. Two arms
  for r. *resolve* (the ruling): r re-solved from the ray constraint r'' + f' r' + (S/n) r = 0 (the form with f = 0 is
  the ruling's; the
  evolved rays have f ≠ 0) by RK4 from the corner's r, r' of mean + A·Q, with φ' and f' from a quintic spline. *grid*
  (added): r = mean + A·Q unchanged. The two differ on the window rays by 7.0e-6 (h = 0.01) and 5.2e-7 (0.005) in r, and
  the grid arm differs from the members' own rays by 2e-16.
- A bisected on the fate of the restart's future (#40's events through `dn.evolve`, rectangle to t = 60) from the
  members' bracket (∓δ) to hi − lo = 9.1e-24 in 43 fate runs. The pair read is the final bracket (A_lo, A_hi), through
  `throat_locus.sweep` on the triangle to t = 52 with the
  corner's t and l offsets added, and the readers of #266 and #267 (locus, τ, r_th, γ₁ on the mean profile every 0.5 in
  t from 4 after the corner, #255's local slope).
- Per h: 14 commands in two lanes, all exit 0; 4 min (h = 0.01) and 10 min (h = 0.005) wall on the loaded Mac, nice 10,
  one thread each. Development at h = 0.02: `dev/` in the raw folder.

## The tuned member beyond t = 22

h = 0.005, grid arm (the resolve arm agrees to 1.4e-6 at t = 30, 6e-6 at 35; h = 0.01 to 5e-6). The extrapolation is
r_th(20) + 1.26e-3 (τ − τ₂₀). `-`: the pair's |odd| is above 3e-4 (r_th, γ₁) or 1e-5 (the speed).

| t | r_th | dr_th/dτ | γ₁ | extrapolation | r_th − extrapolation | \|odd\| |
|---|---|---|---|---|---|---|
| 20 | 1.0069553 | 1.044e-3 | | 1.0069554 | −1.1e-7 | 4e-14 |
| 22 | 1.0091354 | 1.180e-3 | 0.047670 | 1.0094162 | −2.8e-4 | 5e-14 |
| 24 | 1.0115391 | 1.279e-3 | 0.047561 | 1.0118734 | −3.3e-4 | 1.2e-12 |
| 26 | 1.0141144 | 1.353e-3 | 0.047419 | 1.0143356 | −2.2e-4 | 1.5e-11 |
| 28 | 1.0168143 | 1.407e-3 | 0.047277 | 1.0167982 | +1.6e-5 | 1.4e-10 |
| 30 | 1.0196028 | 1.449e-3 | 0.047134 | 1.0192568 | +3.5e-4 | 1.4e-9 |
| 32 | 1.0224670 | 1.480e-3 | 0.046992 | 1.0217201 | +7.5e-4 | 1.3e-8 |
| 34 | 1.0253848 | 1.504e-3 | 0.046851 | 1.0241837 | +1.2e-3 | 1.3e-7 |
| 36 | 1.0283379 | 1.522e-3 | 0.046709 | 1.0266431 | +1.7e-3 | 1.2e-6 |
| 38 | 1.0313287 | - | 0.046568 | 1.0291071 | +2.2e-3 | 1.1e-5 |
| 40 | 1.0343620 | - | 0.046428 | 1.0315712 | +2.8e-3 | 1.1e-4 |

- **The speed is not constant.** dr_th/dτ rises from 1.04e-3 at t = 20, crosses #267's 1.26e-3 at t ≈ 23.6, and is
  1.52e-3 at t = 36 (grid arm, both h), still growing by 1.5e-5 per 2 in t there. The mean over t = 20 to 30 is
  1.295e-3, which is why the extrapolation holds at t = 30.
  A fit a + c e^{−κ(τ−τ₀)} on t = 24 to the end of the pair gives a = 1.54e-3 (h = 0.01) and 1.59e-3 (h = 0.005), κ =
  0.19 and 0.13: the two windows disagree by 3 % in a, so this is a description, not a measurement of ṙ∞.
- **γ₁ keeps falling**, 0.04767 at t = 22 to 0.04643 at t = 40, by 7.1e-5 per unit t at t = 30 (7.6e-5 in #267). r_th
  and γ₁ move along one curve: dγ₁/dr_th = −0.054 over t = 22 to 27 (−0.056 at h = 0.01).
- **The two h agree**: r_th(30) differs by 5.0e-6 (grid) and 9.4e-6 (resolve); the speed by 2.6e-7 at t = 20 to 32
  (HDIFF, bar 1e-4).
- **The data construction's systematic** (resolve minus grid, r_th): +2.7e-7 (t = 20), −1.4e-6 (30), −6.3e-6 (35) at h =
  0.005; +1.1e-6, −5.8e-6, −2.4e-6 at h = 0.01. It is far below the 5e-4 of EXT.
- **The tuning reaches the floor.** The collapse lifetime grows by 2.03 to 2.06 per decade of 1/|A − A*| (TUNE2;
  ln10/1.15 = 2.0) until the last decades, where it saturates: T of the last ten fate runs is 40.5 to 54 (the median 42
  to 45, TUNE3, bar 40), against a departure at t = 22 for the original pair.
  The bracket's two ends are the pair, so the pair's odd part bounds the mean's contamination: |odd| = 1.4e-9 at t = 30
  and 1.1e-4 at t = 40 (h = 0.005, grid); the resolve arm's pair ends 3 to 4 in t earlier (|odd| = 3.7e-8 at 30, 2.9e-3
  at 40; the readable stall ends at t = 38.0 and 38.6, the grid arm's at 40.9 and 42.6), presumably because the
  re-solved r carries the RK4's rounding over 10⁴ nodes (a reading, not tested).
  A* = +4.3e-15 and −1.3e-15 (grid), +8.1e-14 and +1.7e-14 (resolve) in units of the base parameter, at h = 0.01 and
  0.005 (single draws of the base's rounding realization, scatter 1.3e-14 and 3.8e-14, below).

## What failed, and what it is made of

1. **R20 (as worded): the e12 reference carries its own offset.** (r_restart − r_e12)/Q_r(t), with Q_r = odd/δ of the
   e11 pair, is constant in t (grid arm: −5.5e-15 at t = 19.5, 20, 20.5, 21 for h = 0.01; +4.9e-14 for h = 0.005): the
   difference is the reference's offset
   ε Q_r(t), which is 8e-7 at t = 20 at h = 0.01 and 7.6e-6 at h = 0.005 and grows by e^{1.15 t}. The offset is 0.5 %
   and 4.9 % of δ = 1e-12, so its t_dep is shifted by 0.005 and 0.041 (#285's scatter of t_dep at 1e-12: 0.020 and
   0.043: the same size).
   After the one fitted ε (R20c) the grid arm reproduces #267's r_th to 1.9e-8 and 1.8e-8 over t = 18.5 .. 20. The
   restart is tuned to the rounding of its data and carries no such offset.
2. **R20, R20c for the resolve arm at h = 0.01 (1.55e-6, 1.40e-6): the re-solve changes the data** by O(h²) (7.0e-6 on
   the window rays at h = 0.01; the same kind of change as the grid solution's own constraint residual). At h = 0.005
   the change is 5.2e-7 and R20c is met (3.5e-7). The resolve arm's r_th is higher than the grid's by 1.1e-6 at t = 20
   (h = 0.01).
3. **G1 at h = 0.005 (3.8e-5): the same offset moves γ₁.** At the four G1 slices (t = 22.5 .. 24) #267's e12 pair
   differs from the restart in r_th by +1.4e-4 to +1.0e-3 (it is past its departure there, |odd| = 3e-3 .. 2e-2) and in
   γ₁ by −5.1e-6 to −3.8e-5, a constant −0.036 to −0.038 per unit of r_th, against dγ₁/dr_th = −0.054 along the stall
   (post hoc, `settled_mass_restart_post_output.txt`).
   At h = 0.01 the e12 pair's offset is 9 times smaller and G1 is met (7.4e-6).
4. **PLANT-SHIFT at h = 0.005, planted shift −3e-12 (4.1 %): the bar sat at the base's noise.** Fifteen planted shifts c
   = ±1e-14 .. ±6e-12 per h (post hoc, grid arm): A*(c) = −1.0002 c − 1.9e-14 at h = 0.01 and −1.0106 c + 4.6e-14 at h =
   0.005.
   The scatter of A* + c about its mean is sd 1.3e-14 (h = 0.01) and 3.8e-14 (h = 0.005; 2.6e-14 over |c| ≤ 1e-12),
   against the declared bar of 3e-14 (1 % of c). The c = −3e-12 base sits 7.6e-14 (2 sd) above the mean. The scatter
   grows by 2.9 from h = 0.01 to 0.005 as #285's t_dep scatter at δ = 1e-12 does by 2.15. #285's σ(t_dep)/1.15 × δ is
   1.7e-14 and 3.7e-14 (0.020 and 0.043 at δ = 1e-12), against 1.3e-14 and 3.8e-14 here: the scatter is the rounding
   realization of the base evolution (not the data path).
   The mean of A* + c, the offset of #267's p*ₕ from the tuned threshold, is −1.9e-14 ± 3.3e-15 (h = 0.01) and +4.6e-14
   ± 9.9e-15 (h = 0.005), 3 and 8 of #267's brackets (5.7e-15 each); the e12 offset of R20c (−5.4e-15, +4.9e-14) is of
   the same size and sign at h = 0.005.

## Error bars of r_th and of the speed (kept separate)

| kind | what | size | what it is |
|---|---|---|---|
| value | pair mean of the final bracket (A_lo, A_hi), r_th at t = 30 | 1.01960 (grid, both h) | |
| h | r_th(30), 0.01 against 0.005 | 5.0e-6 (grid), 9.4e-6 (resolve) | two resolutions of this code; second order would give a Richardson correction of 1/3 of it |
| data construction | resolve minus grid, r_th(30) | 1.4e-6 (h = 0.005), 5.8e-6 (0.01) | two ways to give r on the rays; both are the ruling's or an unchanged restart |
| contamination of the mean | \|odd\| of the pair at t | 1.4e-9 (t = 30), 1.2e-6 (36), 1.1e-4 (40) | the final bracket's own odd part, an upper bound for the mean's error and 1.15 times it for the speed |
| base realization | the base pair's own offset of the mode: sd of A* + c over 15 planted shifts (post hoc) | 1.3e-14 (h = 0.01), 3.8e-14 (0.005) in A | rounding realization of the base evolution; it moves A*, not r_th (A is tuned) |

## What this says, and does not

- *Shown (numerical evidence):* the radius of G's tuned member at D = 4 rises from 1.0086 (t = 21.6, #267's end) to
  1.0344 at t = 40 (h = 0.005), γ₁ falls from 0.04770 to 0.04643, and the speed of the radius rises from 1.04e-3 at t =
  20 to 1.52e-3 at t = 36;
  the two h agree to 5e-6 in r_th(30); the restart reproduces #267's r_th to 2e-8 after the reference's one offset is
  removed (grid arm), and its own planted cases to the scheme's truncation error; #267's p*ₕ is offset from the
  restart's threshold by −1.9e-14 (h = 0.01) and +4.6e-14 (0.005), 3 and 8 of its own brackets (post hoc).
- *Not shown:* any limit of r_th or of the speed (the pair ends at t ≈ 38 to 43; a second restart from t ≈ 34 would
  carry it to t ≈ 60; #388); that the settled mass follows r_th with #267's slope beyond t = 22 (#387: it rises with
  slope 0.233, not 0.277);
  the mechanism of the rising speed (#272, #273); D = 5, 6; the second order in h of the restart itself (two h only, and
  the h-difference of 5e-6 is the size of the data construction's systematic of 1e-6 to 6e-6); that the planted shift is
  recovered to 1 % at h = 0.005 (it is recovered to the base's noise).
- A* is the offset of the *base pair's mean* from the tuned member, so a single A* is a draw of the base's rounding
  realization (plus the family's nonlinearity at δ = 1e-11); the mean of A* + c over 15 planted bases is the offset of
  #267's p*ₕ from the tuned threshold.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_member.md`, Recommended task 2 ("the speed ṙ∞ = +0.00126 still tends to a constant at t = 22"):
   measured here; the speed keeps rising to 1.52e-3 at t = 36.
2. `settled_mass_member.md`, "Not shown: ... the member's speed still tends to a constant at t = 22, and if M keeps
   following r_th the plateau keeps rising by about 5e-4 per decade": the radius keeps rising to t = 40 (+2.6e-2 from t
   = 21.6); the mass is not measured.
3. `critical_ghost.md` §1.3 (the *Update from #267* bullet, "20 times slower than #255's D = 5 value"): the speed is
   1.04e-3 at t = 20 and 1.52e-3 at t = 36, so the ratio to #255's 0.026 is 17 to 25 there, not a constant.

## Proposed text (for the coordinator; none applied)

**`settled_mass_member.md`**, after the Limits bullet on the roundoff floor: "Measured in #284
(`settled_mass_restart.md`): a restart of the pair 1e-11 at t = 18, with the mode's amplitude bisected to the rounding
of the data, holds the stall to t ≈ 41 to 45;
r_th = 1.0196 at t = 30 and 1.0344 at t = 40, dr_th/dτ = 1.04e-3 at t = 20 and 1.52e-3 at t = 36, γ₁ = 0.04643 at t = 40
(h = 0.005). #267's pair 1e-12 is offset from the tuned member by 0.5 % (h = 0.01) and 4.9 % (h = 0.005) of δ."

**`critical_ghost.md` §1.3**, after the *Update from #267* bullet:

> - *Update from #284* (`wormhole_evolution/settled_mass_restart.md`; *numerical evidence*):
>   - Restarting #267's pair at t = 18 and bisecting the unstable mode's amplitude to the rounding of the data carries the tuned member of family G (D = 4, B = 0.1) from t = 22 to t = 38 to 42.
>   - r_th rises to 1.0196 a at t = 30 and 1.0344 a at t = 40; γ₁ falls to 0.0464. The speed of the radius is not constant: 1.04e-3 at t = 20, 1.52e-3 at t = 36.
>   - The extrapolation r_th(20) + 1.26e-3 (τ − τ₂₀) holds at t = 30 (+3.4e-4) and fails beyond. No limit of the radius is seen. That the settled mass follows it is a *conjecture*; no chain was run from the restart.

**Paper V**, the sentence in the list of results ("and $0.2355a$ for G at $\delta=10^{-8}$, still changing with $\delta$
at $10^{-12}$"): append "; the throat radius of the tuned member, followed by restart to $t=40$, is still rising there
($1.034a$, speed $1.5\times10^{-3}$; \#284)". `paper_numbers.py` would check 1.0196, 1.0344, 0.0464 and 1.52e-3 from
`settled_mass_restart_tables_output.txt`.

## Limits

- D = 4, B = 0.1, family G; h = 0.01 and 0.005 (0.02 is the development set); base pair 1e-11 from #267's stored p*ₕ,
  corner at t = 18. One restart; the pair ends at the rounding floor.
- The pair is the final bracket of A, so its odd part is at the floor and bounds the mean's error; the speed is read
  only where |odd| ≤ 1e-5. r_th and γ₁ are read at |odd| ≤ 3e-4 (#255's bar), where the speed would already be off.
- The re-solve is the ruling's (with f' r' kept); the grid arm was added by this task, after the development set showed
  the re-solve changes the data by more than R20's bar at h = 0.02.
- R20 compares with #267's e12 pair, which has an offset (above); G1 compares with its rows at t ≤ 24, after that pair
  departed (t_dep = 21.6).
- The mutations of the run-level checks (q_scale .. tol_loose) were rerun at h = 0.02 only.
- The speed's fit is not a measurement of ṙ∞ (windows disagree by 3 %).
- The comparison with #267 shares `dn.row_step` and the readers with it; what is new, the rays, the data and the bisection, is
  tested by the planted cases (REP, PLANT-SHIFT, PLANT-EXACT, PLANT-MOVE) and not by an independent code.

## Recommended tasks

1. *Does the settled mass follow the radius beyond t = 22?* (Done in #387, `settled_mass_restart_chain.md`: no, slope 0.233.) What: #41's chain from the restart data (the pair A_lo − δ″
   … , δ″ from 1e-3 of r to the floor) at departure states t_dep = 26, 30, 34, 38, with the member read as in #266. Why:
   the 0.245 a above is a *conjecture* from dM/dr_th = 0.277 at t < 22. Acceptance (can fail): M at each t_dep within
   6e-5 of M(1e-12) + 0.277 (r_th − 1.0086), or the failure reported. Depends on: this note; new chain code from
   characteristic data at a corner.
2. *A second restart.* (#388.) What: restart the pair at t₂ = 34 (|odd| ≈ 1e-7) with the same code (`rays_of`, `Restart` take
   any corner) and follow the stall to t ≈ 55. Why: the speed is still rising at t = 36 and the pair ends at t ≈ 38 to
   42. Acceptance: r_th(t) of the second restart equals this note's for t ≤ 36 to 1e-5 (grid arm), and the speed at t =
   40 to 55 is reported with the end of its pair. Depends on: this note.
3. *The speed's relaxation.* What: the linear spectrum of the throat radius's drift at D = 4 (#272's D = 4 half) against
   κ = 0.13 to 0.19 of the fit here. Why: the single exponential fits disagree between windows. Acceptance as in #272.
   Depends on: #272.
4. *The base realization's offset.* What: the scatter of A* over the planted shifts at h = 0.005 against #285's σ of
   t_dep, with eight noisy realizations as #285. Why: PLANT-SHIFT at h = 0.005 meets the base's own noise. Acceptance:
   σ(A*) against #285's σ(t_dep)/λ. Depends on: #285.

## Files

`settled_mass_restart.py` (commands `base`, `tune`, `read`, `repro`, `resolve_exact`, `move`, `analyze`; `--mutate=`),
`settled_mass_restart_tables.py`, `settled_mass_restart_post.py`, `settled_mass_restart_output.txt`,
`settled_mass_restart_tables_output.txt`,
`settled_mass_restart_post_output.txt`, this note; raw `negative-mass-raw/I284-mac` (`README.md` with the criteria and
the mutation sets; `runs/h<h>/{c0,cp,cm,scat,planted}`; `dev/` the development set at h = 0.02 and the mutated reruns;
`scripts/` (`run_h.sh`, `run_muts.sh`, `run_scatter.sh`); `plot_settled_mass_restart.py` with the vendored
`data_graphs.py`, and `settled_mass_restart.svg`).
