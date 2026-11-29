# Does the settled mass of G follow the radius beyond t = 22? #41's chain from #284's restart corner (#387)

Code: [settled_mass_restart_chain.py](settled_mass_restart_chain.py) (the chain from a corner, the departure, the checks and their mutations; imports #284's
`settled_mass_restart.py`, #267's `settled_mass_member.py`, #266's `settled_mass_b.py` and through them #41's `settled_mass.py`, #253's `settled_mass_g.py`, #40's
`threshold.py`, #225's `throat_locus.py`, #39's `dn.py` unchanged), [settled_mass_restart_chain_tables.py](settled_mass_restart_chain_tables.py) (reports, gating nothing).
Output of record: [settled_mass_restart_chain_output.txt](settled_mass_restart_chain_output.txt)
(`python3 settled_mass_restart_chain.py analyze --raw=<negative-mass-raw>/I387-mac` from `notes/wormhole_evolution`, exit 1: 14 of 142 gating checks fail (7 after dropping h), all PRED, the issue's test),
[settled_mass_restart_chain_tables_output.txt](settled_mass_restart_chain_tables_output.txt).
Raw output, with the criteria written before the runs of record: negative-mass-raw `I387-mac` (README with every check, bar and mutation; `runs/`, `dev/`,
`mut_records/`, `scripts/`, `settled_mass_restart_chain.svg`). Inputs read only: `I284-mac` (the restart rays and the bisected amplitudes), `I267-mac` (the members it is compared with).
Status words as in AGENTS.md: every number is *numerical evidence*; what is not shown is marked *conjecture*. Units: a = 1 is the throat radius of the initial static wormhole,
8πG = 1, D = 4, t = (x⁺ + x⁻)/√2.

![M of G against the throat radius at departure, the residual against the issue's line, and M / r_th (#387)](settled_mass_restart_chain.svg)

The figure is drawn by `plot_settled_mass_restart_chain.py` in the raw folder named above.

## Answer

**No. The settled mass keeps rising with the radius beyond t = 22, but at 0.233 per unit r_th, not 0.277, so the issue's test fails at every departure time from t_dep = 26: the
residual is −1.3e-4 at 26 and −8.9e-4 at 38 against a bar of 6e-5, the same at both h and both arms.**
At h = 0.005, from the restart member that departs at t_dep = 26 (δ′ = 6.9e-15) to the one at 38 (δ′ = 8.9e-21) the throat radius at departure rises from 1.0141 a to 1.0313 a and the plateau of M_AH from
0.239005 a to 0.243018 a, against M = 0.237622 a at δ = 1e-12 (#267). The line M(1e-12) + 0.277 (r_th − 1.0086) would give 0.239137 a and 0.243907 a.
The local slope dM/dr_th falls from 0.257 (t_dep = 22 → 24) to 0.2275 (36 → 38); the ratio M / r_th stays at 0.2356 to 0.2357 (a variation of 1e-4, with a maximum near t_dep = 30). The restart at #267's own t_dep
(21.6) reproduces its M through the relation to −1.2e-6 (h = 0.005): the test fails by the slope, not by the data path.
The mass has no limit in sight: it rises by 6.7e-4 per decade of δ at t_dep = 26 to 38. #284's 0.245 a at δ ≈ 1e-21 is not supported: extending the last slope to r_th = 1.0344 gives 0.2437 a
(an extrapolation, a *conjecture*, not measured).

| acceptance (issue #387) | verdict | numbers |
|---|---|---|
| chain from a corner: planted exact Schwarzschild through an interior corner recovers M to #41's bar (PLC1, PLC2) | **met** | corners (1.5, 2.0) and (2.5, 3.5): max abs(M − 0.3) = 6.0e-6, 5.9e-6 at h = 0.005 (bar 1e-4), orders 1.94 to 2.14 over h = 0.02 … 0.0025; horizon x⁻ to 1.8e-5, 2.3e-5 and ln F to 1.2e-4, 9.6e-5 (bars 5e-5, 3e-4) |
| the unchanged base rays through the corner reproduce the base run's own chain to its rounding level (REPC, REPD) | **met** | member a's own rays: every array of #267's e11 chain to 3.6e-15 (xₘ rounding), M exactly, first trapped cell + corner equal, at both h; the grid arm's data(A = −δ): max abs dM 6.6e-9 (h = 0.005), 6.8e-8 (0.01) (bar 5e-5, roundoff scatter) |
| restart members at t_dep = 26, 30, 34, 38 with the collapse side departing at the target (DEPT), h = 0.01 and 0.005, chain run to its limit (CHL, CHF, CHS) | **met** | \|t_dep − target\| ≤ 0.016 (grid arm, gating; 0.019 over all grid members; bar 0.05) in 1 to 3 pair reads; every chain ends at status `limit` (F = 1.55e6 to 1.57e6); first law ≤ 1.3e-4, plateau change ≤ 6.7e-6, flux ≤ 2.1e-7 |
| M within 6e-5 of M(1e-12) + 0.277 (r_th(t_dep) − 1.0086) at each t_dep, or the failure reported (PRED) | **not met at 26, 30, 34, 38; failure reported** | residual (M − line), grid arm, h = 0.01 / 0.005: −1.37e-4 / −1.33e-4 (26), −3.48e-4 / −3.43e-4 (30), −6.02e-4 / −6.03e-4 (34), −8.93e-4 / −8.89e-4 (38); the resolve arm to 1e-5 of these (26 to 34); with the issue's literal 1.0086 the residuals are 1.2e-5 (h = 0.005) to 4.3e-5 (0.01) more negative |
| graph of M against r_th(t_dep) with #267's members, the line and the bar | **done** | `settled_mass_restart_chain.svg` |

Controls: 307 checks (142 gating, 165 post hoc), 128 gating checks pass, **14 fail (7 after dropping h): PRED at t_dep = 26, 30, 34, 38 (grid arm) and 26, 30, 34 (resolve arm), at both h**, which is the set the README declared before the runs of
record from the development set. 14 of 14 mutations fire exactly their declared sets in the development set (h = 0.02), and the 8 analysis-level ones again on the runs of record (`mut_records/`).
The criteria were not moved: the README with the bars and the mutation sets was committed (raw e0ebb7dc, code 0baa611) before the runs of record. 19 post hoc checks fail: the resolve arm at t_dep = 38 (DEPT, TRAJ ×2, HDM) and PRED at the supplementary t_dep (15; below).

## What was run

- **Base and corner.** #284's: the pair p*ₕ ∓ 1e-11 of #267 evolved to the corner of its throat locus at t = 18, (x⁺₁, x⁻₁) = (1347, 1199) h at h = 0.01 and (2693, 2398) h at 0.005; the two rays through it, to t = 52, and the amplitudes A\*
  of the unstable mode bisected on the fate to hi − lo = 9.1e-24 (grid arm: A\* = +4.33e-15 and −1.27e-15 in units of the base parameter at the two h). Both arms of #284 are run: *grid* (mean + A Q) and *resolve* (r re-solved on the ray).
- **The chain from the corner.** `settled_mass.chain` (#41, unchanged; F₁ = 1.5, K = 20, Nc = 960 at h = 0.005) is called on the restart rays with the corner's `xp0 = i1 h`, `xm0 = j1 h`: #40's fates at A\* ∓ δ′ on the
  rectangle to t = 60 first, then the chain from the first trapped cell, sized as `run_real_g` (12 in x⁺, 3 in x⁻). 21 levels, 1066 to 2168 columns, 7 to 66 s per grid member at the gating t_dep (4 to 129 s over all members).
- **δ′ for a target t_dep.** The pair A\* ∓ δ′ has the odd part δ′ Q_r(t); its departure is #267's (the first t where |odd| = 1e-3 r, linear between slices) read through the sweep of #284 and the readers of #266/#267
  (the member on the pair's mean profile, the speed by #255's local slope). δ′ comes from #284's final-bracket pair and is corrected by the measured departure until |t_dep − target| ≤ 0.02: 1 to 3 reads (grid arm). The first
  guess misses by +1.0 in t (h = 0.01) and +2.7 (h = 0.005), the same at every target: the final bracket's odd part is larger than (half its width) × Q_r by 3 and 20 (the fate fuzz of the floor), so the first δ′ is too small.
  The resolve arm's first guess often has no readable departure (4 to 6 reads).
- **Members.** Per h and arm: t_dep = 26, 30, 34, 38 (gating), 22, 24, 28, 32, 36 (supplementary), and the link member at #267's own t_dep(1e-12) (21.664 at h = 0.01, 21.613 at 0.005). 42 commands (21 per h), all exit 0; 3 min (h = 0.01)
  and 10.5 min (0.005) wall on the loaded Mac, nice 10, two lanes, one thread each.
- **The test.** M is the plateau over the last 1.0 of x⁺ at e^{−f} = 1.57e6 (#267's); the reference M(1e-12) and r_th(1e-12) are #267's e12 at the same h (0.237622, 1.008642 at 0.005; 0.237667, 1.008753 at 0.01).

## Results

Grid arm, both h (`settled_mass_restart_chain_tables_output.txt`; the resolve arm agrees to ≤ 9.2e-6 in M and 2e-5 in r_th for t_dep = 26 to 34):

| t_dep | r_th (h = 0.005) | M (0.005) | line | residual (0.005) | residual (0.01) | δ′ (0.005) | speed | γ₁ |
|---|---|---|---|---|---|---|---|---|
| 22 | 1.009120 | 0.237748 | 0.237755 | −6.7e-06 | −1.4e-05 | 6.7e-13 | 1.18e-3 | 0.047671 |
| 24 | 1.011539 | 0.238369 | 0.238424 | −5.6e-05 | −5.7e-05 | 6.7e-14 | 1.28e-3 | 0.047561 |
| 26 | 1.014113 | 0.239005 | 0.239137 | −1.33e-04 | −1.37e-04 | 6.9e-15 | 1.35e-3 | 0.047419 |
| 28 | 1.016811 | 0.239654 | 0.239885 | −2.31e-04 | −2.34e-04 | 7.1e-16 | 1.40e-3 | 0.047277 |
| 30 | 1.019603 | 0.240316 | 0.240658 | −3.43e-04 | −3.48e-04 | 7.3e-17 | 1.45e-3 | 0.047134 |
| 32 | 1.022465 | 0.240983 | 0.241451 | −4.68e-04 | −4.70e-04 | 7.6e-18 | 1.48e-3 | 0.046993 |
| 34 | 1.025382 | 0.241656 | 0.242259 | −6.03e-04 | −6.02e-04 | 8.0e-19 | 1.50e-3 | 0.046851 |
| 36 | 1.028339 | 0.242337 | 0.243078 | −7.41e-04 | −7.47e-04 | 8.4e-20 | 1.52e-3 | 0.046709 |
| 38 | 1.031331 | 0.243018 | 0.243907 | −8.89e-04 | −8.93e-04 | 8.9e-21 | 1.53e-3 | 0.046568 |

(t = 22 and 24 are supplementary; the member at t_dep = 21.6, #267's e12, has residual 0 by construction, and the restart member that departs there gives M = 0.237630 against 0.237622: LINK −1.2e-6 at 0.005, −3.8e-6 at 0.01.)

- **The residual is the slope.** A least-squares line through the seven members t_dep = 26 … 38 has slope dM/dr_th = 0.2329 (both h; rms 1.2e-5), against 0.277. The residual grows by 1.4e-4 per two units of t_dep late on, which is
  (0.277 − 0.2275) × the rise of r_th. dM/dt_dep = 3.35e-4 per unit t (6.7e-4 per decade of δ), against 5.7e-4 per decade between 1e-11 and 1e-12 (#267).
- **M / r_th is nearly constant.** 0.235599 (22), 0.235650 (24), 0.235679 (26), 0.235695 (30), 0.235675 (34), 0.235635 (38) at h = 0.005: a rise of 1e-4 and a fall of 6e-5. #267's post hoc "excess" dM − (M/r_th) dr_th per decade
  (+4.65e-4, +3.02e-4, +1.97e-4, +1.32e-4, +0.86e-4 for δ = 1e-7 … 1e-12) continues: +5.1e-5 (22 → 24), +2.9e-5, +1.4e-5, +3.3e-6 (28 → 30), then −7.7e-6, −1.4e-5, −1.6e-5, −2.5e-5. It changes sign between t_dep = 30 and 32.
- **The h agree.** |M(0.01) − M(0.005)| ≤ 1.3e-5 for every grid member (HDM, bar 5e-5), r_th(t_dep) to 3.3e-5, and the residuals to 7e-6: the failure is not truncation. The arms agree to 9.2e-6 in M (26 to 34).
- **#267's post hoc three-parameter relation** (y = M / r_th − M₀ = 0.2300 γ₁ + 0.272 γ₁² + 0.78 ṙ_th, coefficients fixed from its note, fitted post hoc on nine points) predicts these nine members to −1.3e-5 (22) … −5.6e-5 (38) at h = 0.005,
  grid: within 6e-5 at h = 0.005, and at h = 0.01 except t_dep = 38 (−6.2e-5); the error grows by about 2.4e-6 per unit t_dep late on and would pass 6e-5 at t_dep ≈ 40. A *post hoc* reading, not a test of the issue; it is
  an out-of-sample use of coefficients that #283 tested on other routes.
- **The mode and the departure.** The pair's unstable mode grows at 1.147 → 1.125 per unit t over [t_dep − 4, t_dep] (t_dep = 22 → 38, both h), the rate #267 and #284 found (1.15); the restart pair's r_th(t_dep) equals #284's
  final-bracket pair's at the same t to 6.7e-6 (grid arm, gating members) and 4.0e-6 (resolve arm, 26 to 34) (TRAJ, bar 5e-5).

## What failed, and what it is made of

1. **PRED (the issue's test): 14 gating instances (7 after dropping h) and 15 supplementary.** The residual is monotone in t_dep and the same at both h and both arms (above). It is not a failure of the chain (REPC, PLC, CHF, CHS pass), of the departure (DEPT, TRAJ,
   PLD) or of the link to #267 (LINK: −1.2e-6 .. −7.7e-6 at the four h and arms). The slope 0.277 was measured between 1e-11 and 1e-12 (t_dep 19.6 to 21.6) and is not the slope beyond.
2. **The resolve arm at t_dep = 38 (post hoc, gates nothing): DEPT, TRAJ (both h), HDM, PRED (both h) fail.** Its pair is readable to about 38 only: t_dep reads 38.51 (h = 0.005) and 38.01 (0.01) after 6 reads, r_th differs from #284's pair by −5.0e-4 and
   +2.1e-4, and the plateaus differ by 1.2e-4 between the h. The grid arm's A\* has the lower floor (#284). Not used.
3. **Supplementary PRED at t_dep = 24, resolve arm, h = 0.01 (−6.25e-5):** just outside the bar; the grid arm at both h gives −5.6e-5 to −5.7e-5. The supplementary t_dep = 28, 32, 36 fail as the gating ones do. Post hoc.

## Error bars (kept separate)

| kind | what | size | what it is |
|---|---|---|---|
| value | plateau of M_AH, last 1.0 of x⁺, h = 0.005 | table above | |
| h | \|M(0.01) − M(0.005)\| | ≤ 1.3e-5 | two resolutions; the roundoff scatter of the plateau (#253: 6.6e-6 at 0.005, 2.5e-5 at 0.01) is of this size |
| data construction | resolve minus grid | ≤ 9.2e-6 in M (26 to 34) | two ways to give r on the rays |
| departure | the r_th(t_dep) from the pair | ≤ 1.1e-5 at t_dep = 38 from the final bracket's odd part | the pair's mean is contaminated by the offset ε Q_r; bounds it |
| t_dep | measured against the target | ≤ 0.019 (grid) | moves M by dM/dt_dep × 0.019 = 6e-6 |
| reference | M(1e-12) and r_th(1e-12) of #267's e12 | h-specific; the roundoff realization of its pair moves t_dep by 0.02 (0.01) and 0.043 (0.005) (#285) | LINK bounds the combined effect at 7.7e-6 |

The residual at t_dep = 38 (8.9e-4) is 15 times the bar and 70 times the largest of these (1.3e-5).

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, B = 0.1, family G, the settled mass of the collapse side that departs at t_dep = 26, 30, 34, 38 (δ′ from 7e-15 to 9e-21, h = 0.01 and 0.005, two ways to construct the restart data) is
  0.2390, 0.2403, 0.2417, 0.2430; the 0.277 line of #267 over-predicts it by 1.3e-4, 3.4e-4, 6.0e-4, 8.9e-4; M rises with r_th at 0.233 per unit (0.2275 late), M / r_th is flat to 1e-4, and the chain from a corner reproduces
  #267's chain and its e12 member.
- *Not shown:* any limit of M as δ → 0 (M rises by 6.7e-4 per decade at t_dep = 38); the plateau beyond t_dep = 38 (#284's pair ends at t ≈ 40 to 43; the 0.2437 a at t = 40 is an extrapolation); why the slope falls (the three-parameter
  relation describes it post hoc; no mechanism); that M(t_dep) is independent of the corner (one restart, t = 18); D = 5, 6; an independent code for M (the chain is #41's; what is new, the call from a corner, δ′, the departure, is tested
  by planted Schwarzschild, REPC, LINK, two h and two arms).
- *Conjecture dropped:* #284's "about 0.245 a at δ ≈ 1e-21 if M follows r_th (dM/dr_th = 0.277)" — it would need the slope of the first decades.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_restart.md`, *Answer*: "If the settled mass follows r_th as it does at t < 22 (dM/dr_th = 0.277, #267's post hoc), the plateau at δ ≈ 1e-21 would be about 0.245 a": measured here, the slope falls to 0.2275 and the plateau at δ = 9e-21 is
   0.2430 a; recommended task 1 there is done by this note.
2. `settled_mass_member.md`, Limits and *Not shown*: "if M keeps following r_th the plateau keeps rising by about 5e-4 per decade": M keeps rising, by 6.7e-4 per decade of δ at t_dep = 26 to 38, but not by following r_th with 0.277; and the sentence
   "the post hoc decay of the excess": the excess changes sign near t_dep = 31.
3. `critical_ghost.md` §1.3, *Update from #284*, last bullet ("That the settled mass follows it is a *conjecture*; no chain was run from the restart"): the chain was run.
4. Paper V's sentence waits for this note (#284 left it open).
5. The raw README's development text said M / r_th is "flat to 5e-5" (h = 0.02: 0.23566 … 0.23577 is 1.1e-4, an arithmetic slip); at the runs of record the variation is 1e-4. The README is corrected in its Results section, the committed text is not edited.

## Proposed text (for the coordinator; none applied)

**`settled_mass_member.md`**, after the Limits bullet on #284's restart: "Measured in #387 (`settled_mass_restart_chain.md`): #41's chain from #284's restart corner at departure times t_dep = 26, 30, 34, 38 (δ′ = 7e-15 … 9e-21, h = 0.01 and 0.005)
gives M = 0.2390, 0.2403, 0.2417, 0.2430 a at r_th(t_dep) = 1.0141, 1.0196, 1.0254, 1.0313 a. The line M(1e-12) + 0.277 (r_th − 1.0086) misses by −1.3e-4 … −8.9e-4 (bar 6e-5): dM/dr_th falls to 0.2275, and M / r_th stays at 0.2357 to 1e-4."

**`critical_ghost.md` §1.3**, after the *Update from #284* bullet:

> - *Update from #387* (`wormhole_evolution/settled_mass_restart_chain.md`; *numerical evidence*):
>   - The chain run from #284's restart corner at t_dep = 26 … 38 (δ′ down to 9e-21) gives a settled mass 0.2390 … 0.2430 a that keeps rising, by 6.7e-4 per decade of δ, with no limit in sight.
>   - It does not follow the throat radius with slope 0.277: dM/dr_th falls from 0.257 (t_dep = 24) to 0.2275 (38), and M / r_th stays at 0.2357 to 1e-4, so the 0.277 line misses by 1.3e-4 … 8.9e-4 (bar 6e-5). #284's 0.245 a at δ ≈ 1e-21 is not supported (extrapolated: 0.2437 a, a *conjecture*).

**Paper V**, the sentence "and $0.2355a$ for G at $\delta=10^{-8}$, still changing with $\delta$ at $10^{-12}$ … the throat radius of the tuned member, followed by restart to $t=40$, is still rising there ($1.034a$, speed $1.5\times10^{-3}$; \#284)":
append "; the settled mass of the member that departs at $t=38$ ($\delta'\approx10^{-20}$) is $0.2430a$, still rising by $6.7\times10^{-4}$ per decade of $\delta$, with $M/r_{\rm th}$ constant at $0.2357$ to $10^{-4}$ while $r_{\rm th}$ rises from $1.009a$ to $1.031a$ (\#387)".
`paper_numbers.py` would check 0.243018, 0.239005, 0.2329 and 0.2275 from `settled_mass_restart_chain_output.txt` and `settled_mass_restart_chain_tables_output.txt`.

## Limits

- D = 4, B = 0.1, family G; h = 0.01 and 0.005 (0.02 is the development set); one restart, corner at t = 18, A\* from #284's bisection (single draws of its rounding realization); t_dep ≤ 38.
- The plateau is at e^{−f} = 1.57e6 on the apparent horizon, #41's chain unchanged; the reference M(1e-12) is #267's e12 with its own roundoff realization (#285).
- The member at departure is #267's reading (ε = 1e-3, the pair's mean profile). The post hoc relations (the slope, M / r_th, #267's three-parameter relation) were read after PRED failed and gate nothing.
- The two arms share #284's base and corner; the grid arm is primary at t_dep = 38 because its floor is lower.
- Not run: a third h, an independent grid for one member (#41's AN). *Measured in #400* (`settled_mass_restart_chain2.md`): from #388's second corner
  (t = 34) the members t_dep = 38 … 54 (δ″ = 4e-22 … 8e-30) give M = 0.2430, 0.2444, 0.2458, 0.2471, 0.2485 a at r_th = 1.0313 … 1.0556 a; the
  member at 38 equals this note's from corner 1 to 9.1e-6; M rises by 3.42e-4 per unit t_dep (7.1e-4 per decade of δ″) in a straight line to 54,
  dM/dr_th = 0.2266 → 0.2237.

## Recommended tasks

1. *(Done in #399, [`settled_mass_restart_order.md`](settled_mass_restart_order.md): from h = 0.01 down the plateau is converged to roundoff,
   the finest differences 1e-6 to 5e-6 below #253's scatter.)* *The order in h of the plateau at the restart members.* What: this note's members t_dep = 26 and 38 at h = 0.02 and 0.0025 beside the two h (the base and tune of #284 at 0.02 exist; 0.0025 needs a base and a tune). Why: the h-difference
   of the plateau is 1.3e-5 at two h, which does not give an order. Acceptance: the observed order of M(h) in (1.5, 2.5) or the h-differences shown to be roundoff scatter (#253's 6.6e-6 at 0.005). Depends on: #284's `run_h.sh` at 0.0025.
2. *M beyond t_dep = 38 and the corner independence.* What: #388's second restart (corner t = 34) with this note's chain from a corner at t_dep = 38 … 50, and the t_dep = 30 and 34 members from both corners. Why: the plateau rises by 6.7e-4 per
   decade with no limit, and one corner is used. Acceptance: M at t_dep = 30 and 34 from the second corner within 3e-5 of this note's (the h-difference scale); M(t_dep) and M / r_th to t_dep = 50 reported. Depends on: #388.
3. *Why the slope falls.* What: the first-law bookkeeping along the stall: the settled mass M_end against the mass the static member of #267 carries at departure (its (γ₁, r_th, ṙ) through #225's `member_M`), per t_dep, with the horizon flux accreted after
   formation (`flux05`, `M_start − M_end`, already in `member.json`). Why: M / r_th is flat to 1e-4 while γ₁ falls by 2.3 % and ṙ rises by 30 %; the three-parameter relation is a post hoc description. Acceptance: M_end − M_start of each member
   against the flux integral to 2e-2 (#41's RC4), and the difference of M_start from the member's mass reported against t_dep. Depends on: this note.
4. *Blind test of #267's three-parameter relation to t_dep = 50.* What: freeze the coefficients (0.2300, 0.272, 0.78; M₀ = 0.223086) and predict the members of task 2 beyond t_dep = 38 before reading them. Why: the relation passes the nine members here
   at −1.3e-5 … −5.6e-5 with a growing error (−2.4e-6 per unit t_dep). Acceptance: the prediction within 6e-5 at each new t_dep or the first t_dep where it fails reported. Depends on: task 2.

## Files

`settled_mass_restart_chain.py` (commands `planted`, `member`, `repc`, `analyze`; `--mutate=`), `settled_mass_restart_chain_output.txt`, `settled_mass_restart_chain_tables.py`, `settled_mass_restart_chain_tables_output.txt`, this note;
raw `negative-mass-raw/I387-mac` (`README.md` with the criteria, the mutation sets and the results; `runs/h<h>/{repc,grid/t<T>,resolve/t<T>}` with `member.json`, `series.npz`, `pair.npz`, `rows.json`; `dev/` the development set at
h = 0.02 and its mutated reruns `dev/mut/`, `dev_a/` the first development set, `mut_records/` the analysis-level mutations on the runs of record; `scripts/` (`run_h.sh`, `run_muts.sh`, `verify_muts.sh`);
`plot_settled_mass_restart_chain.py` with the vendored `data_graphs.py`, `settled_mass_restart_chain.svg` and its printed table).
