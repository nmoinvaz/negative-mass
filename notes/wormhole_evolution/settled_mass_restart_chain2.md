# #387's chain from a second corner, to t_dep = 54, and #267's relation read blind (#400, #402)

Code: [settled_mass_restart_chain2.py](settled_mass_restart_chain2.py) (the departure read from corner 2, the gated blind prediction, the corner-2 chain, the checks and their
mutations; imports #387's `settled_mass_restart_chain.py` and #388's `settled_mass_restart2.py` and through them #284, #266, #267, #41, #40, #39 unchanged).
Output of record: [settled_mass_restart_chain2_output.txt](settled_mass_restart_chain2_output.txt)
(`python3 settled_mass_restart_chain2.py analyze --raw=<negative-mass-raw>/I400-mac` from `notes/wormhole_evolution`, exit 1: 225 checks, 8 gating instances fail (4 after dropping h),
all BLIND, the test of #402). Raw output, with the criteria, the checks and the mutations written before the runs of record: negative-mass-raw `I400-mac` (README; `runs/`, `blind/`,
`dev/`, `mut_records/`, `scripts/`, `pilot/`, `settled_mass_restart_chain2.svg`). Inputs read only: `I388-mac` (corner 2's rays and A₂\*), `I284-mac`, `I387-mac` (the members compared with), `I266-mac` (M₀).
Status words as in AGENTS.md: every number is *numerical evidence*; what is not shown is marked *conjecture*. Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, t = (x⁺ + x⁻)/√2.

![M of G against the throat radius at departure with #267's relation frozen before the chains, the residual, M / r_th and dM/dr_th (#400, #402)](settled_mass_restart_chain2.svg)

The figure is drawn by `plot_settled_mass_restart_chain2.py` in the raw folder named above.

## Answer

**The corner does not matter and M keeps rising, straight in t_dep to t_dep = 54; #267's relation, frozen and committed first, misses the bar at every new t_dep (first at t_dep = 42, by 2e-6 and 4e-7),
and the miss is a nearly constant +7e-5 that grows by 1.1e-6 per unit t_dep.**
From corner 2 (t = 34) the member that departs at t_dep = 38 has M = 0.243016 (h = 0.005) and 0.243028 (0.01), against #387's 0.243018 and 0.243019 from corner 1 (t = 18): differences −1.3e-6 and +9.1e-6 (bar 3e-5);
t_dep = 36 (supplementary) −2.0e-6 and −4.6e-7. Further out, at h = 0.005, M = 0.244383, 0.245753, 0.247116, 0.248481 at t_dep = 42, 46, 50, 54 (r_th = 1.037358, 1.043439, 1.049510, 1.055615; δ″ = 4.7e-24 … 8.3e-30).
A straight line through the nine members t_dep = 38 … 54 gives dM/dt_dep = 3.417e-4 (h = 0.005; 3.419e-4 at 0.01; rms 1.7e-6 and 3.1e-6), which is 7.1e-4 per decade of δ″ over 7.7 decades: no limit in sight, and #387's 6.7e-4 per decade
(t_dep = 26 … 38) has risen slightly. dM/dr_th falls on, 0.2266 (38 → 42) to 0.2237 (50 → 54); M / r_th, flat to 1e-4 up to t_dep = 38, now falls monotonically, 0.235635 to 0.235390 (−1.6e-5 per unit t_dep).
The frozen relation (0.2300, 0.272, 0.78; M₀(h)) predicts M to +6.2e-5, +6.7e-5, +7.2e-5, +7.6e-5 (h = 0.005) and +6.0e-5, +6.7e-5, +7.6e-5, +7.2e-5 (0.01) at t_dep = 42, 46, 50, 54, against the bar 6e-5.

| acceptance | verdict | numbers |
|---|---|---|
| #400: planted corner-Schwarzschild through corner 2's path, and an unchanged #387 member through corner 2 to its rounding level, before the real members (PLC1P, PLC2P, REPC2) | **met** | exact Schwarzschild on corner 1's rays, evolved to corner 2, then the chain: max abs(M − 0.3) = 6.0e-6 at h = 0.005 (bar 1e-4), orders 2.02, 2.14, 1.98, horizon x⁻ 1.8e-5, ln F 1.2e-4 (bars 5e-5, 3e-4); #387's t_dep = 38 member through corner 2: every array of the chain to 7.1e-15, M exactly, first trapped cell equal, both h |
| #400: members at t_dep = 34 and 38 from corner 2 within 3e-5 of #387's (same h) | **met for t_dep = 38; t_dep = 34 cannot be made** | 38: −1.3e-6 (h = 0.005), +9.1e-6 (0.01); r_th differs by −5.9e-6, +2.0e-5 (bar 2e-5); the supplementary t_dep = 36: −2.0e-6, −4.6e-7. t_dep = 34 departs at the corner itself (no slice before it to read the departure) and t_dep = 30 comes from no corner at t = 34 |
| #400: members at t_dep = 42, 46, 50, (54) from corner 2, both h; M(t_dep), r_th, M / r_th, dM/dr_th reported | **done, 54 included** | table below; every chain ends at the limit (F = 1.55e6 to 1.57e6), first law ≤ 1.2e-4, plateau change ≤ 9.1e-6, flux ≤ 2.1e-7; \|t_dep − target\| ≤ 0.012 in 1 to 3 reads; both h read t_dep = 54 |
| #402: prediction committed to raw before the chains; each M within 6e-5 of it, or the first failing t_dep | **not met; first failing t_dep = 42 at both h** | prediction `53ca6dd8` (pushed) before the chains (`3df6df39`); residuals +6.2e-5 / +6.0e-5 (42), +6.7e-5 / +6.7e-5 (46), +7.2e-5 / +7.6e-5 (50), +7.6e-5 / +7.2e-5 (54) at h = 0.005 / 0.01; the gate, the order and the state the prediction was made on are checked (BLINDORD, PREDREP: 44 of 44 pass) |
| graph of M against r_th with #387's members and the relation's prediction | **done** | `settled_mass_restart_chain2.svg` |

Controls: 225 checks (105 gating, 120 post hoc), 205 pass, **20 fail: BLIND at t_dep = 42, 46, 50, 54 at both h (the 8 gating failures), BLIND at the supplementary t_dep (11) and TRAJ at t_dep = 56, h = 0.01 (post hoc)**.
19 of 19 mutations fire exactly their declared sets in the development set (h = 0.02), the 12 analysis-level ones again on the runs of record, where each fires the same checks at every gating t_dep (the declared sets list the
two t_dep of the development set). The criteria were not moved: the README with the bars and the mutation sets was committed (raw `6669de6b`, code `f9f36d5`) before the departure reads of record.

## What was run

- **Corner 2.** #388's: the first pair (A₁\* ∓ δ′, δ′ = 4.5e-24) evolved to the node of its own throat locus at t = 34, (2576, 2232) h at h = 0.01 and (5152, 4465) h at 0.005; the rays through it as far as #284's reach (t = 59.3),
  A₂\* bisected on the fate to the rounding of the data (α\* = +0.719 and −0.235 half-widths). **Grid arm only**: #388's resolve arm fails its T3 and its pair is readable to t = 55 only.
- **The member for a target t_dep.** The pair A₂\* ∓ δ″: its odd part is δ″ Q₂(t), and Q₂ is the odd part of the first pair, so δ″ for a target comes from the first pair's stored locus (its growth extended beyond its end at t ≈ 42 with the
  rate of its last 2 in t), then #387's loop corrects it by the measured departure (|odd| = 1e-3 r_th, linear between slices) to 0.02: 1 read to t_dep = 44, 2 to 3 to 54 (the first guess misses by +0.03 .. +0.54 at h = 0.005 and
  +0.03 .. +2.4 at 0.01 beyond 46). #387's guess from the final bracket missed by +1.0 .. +2.7 at t_dep = 26 … 38: the bracket's odd part carries the rounding.
- **Departure state.** r_th and γ₁ from the pair's mean profile on the rows (every 0.5 in t) that bracket t_dep, ṙ_th by #255's local slope: 5 radii from t_dep = 40, 4 at 38, 3 at 36 (the rows start 1 after the corner;
  a row has a profile fit from 3 radii and its γ₁ is good from 5: at 38 and 36 γ₁ is off by 4.6e-5 and 1.5e-4 against the 5-radius trend and #387's, M_pred by 1.2e-5 and 4e-5).
- **The blind order.** README → 22 departure reads (11 t_dep × 2 h, 4 min, no fate run, no chain) → `predict` → `blind/prediction.json` committed and pushed (`53ca6dd8`) → 22 chains (≤ 4 s at h = 0.01, ≤ 13 s at 0.005, exit 0),
  which refuse to run unless the file is the pushed commit's content and record the commit. Prediction: M = r_th (M₀(h) + 0.2300 γ₁ + 0.272 γ₁² + 0.78 ṙ_th), M₀ = 0.223095 (h = 0.01), 0.223086 (0.005); with the issue's 0.223086 at h = 0.01 the
  predictions are 9.5e-6 r_th lower and the residuals 7.0e-5 … 8.6e-5.
- **Members.** Gating t_dep = 38, 42, 46, 50, 54 (54 read at both h); supplementary 36, 40, 44, 48, 52, 56. M is the plateau over the last 1.0 of x⁺ at e^{−f} = 1.57e6 (#267's, #387's).
- **Pilot** (h = 0.005, before the README): the departure of t_dep = 54 and 50 and their fate runs; the chain needs 5840 and 5223 of the 7161 nodes of corner 2's rays.

## Results

Grid arm, corner 2; the members at both h are in the output (`settled_mass_restart_chain2_output.txt`).

| t_dep | h | r_th | M | M / r_th | γ₁ | ṙ_th | δ″ | M_pred | M − M_pred | dM/dr_th (from previous gating) |
|---|---|---|---|---|---|---|---|---|---|---|
| 38 | 0.005 | 1.031325 | 0.243016 | 0.235635 | 0.046522 (4 radii) | 1.531e-3 | 4.1e-22 | 0.242948 | +6.79e-5 (post hoc) | |
| 42 | 0.005 | 1.037358 | 0.244383 | 0.235582 | 0.046290 | 1.547e-3 | 4.7e-24 | 0.244321 | **+6.22e-5** | 0.2266 |
| 46 | 0.005 | 1.043439 | 0.245753 | 0.235522 | 0.046014 | 1.554e-3 | 5.5e-26 | 0.245686 | **+6.73e-5** | 0.2252 |
| 50 | 0.005 | 1.049510 | 0.247116 | 0.235458 | 0.045744 | 1.555e-3 | 6.8e-28 | 0.247043 | **+7.23e-5** | 0.2245 |
| 54 | 0.005 | 1.055615 | 0.248481 | 0.235390 | 0.045477 | 1.551e-3 | 8.3e-30 | 0.248405 | **+7.61e-5** | 0.2237 |
| 38 | 0.01 | 1.031318 | 0.243028 | 0.235648 | 0.046520 (4 radii) | 1.531e-3 | 2.8e-21 | 0.242955 | +7.24e-5 (post hoc) | |
| 42 | 0.01 | 1.037351 | 0.244389 | 0.235589 | 0.046289 | 1.547e-3 | 3.2e-23 | 0.244328 | **+6.04e-5** | 0.2256 |
| 46 | 0.01 | 1.043427 | 0.245758 | 0.235530 | 0.046013 | 1.554e-3 | 3.8e-25 | 0.245692 | **+6.65e-5** | 0.2254 |
| 50 | 0.01 | 1.049520 | 0.247130 | 0.235470 | 0.045742 | 1.555e-3 | 4.5e-27 | 0.247054 | **+7.58e-5** | 0.2252 |
| 54 | 0.01 | 1.055605 | 0.248490 | 0.235400 | 0.045476 | 1.558e-3 | 5.6e-29 | 0.248417 | **+7.24e-5** | 0.2234 |

(Bold: gating, bar 6e-5.) The supplementary members (t_dep = 36, 40, 44, 48, 52, 56) lie on the same curve: the output lists them.

- **Corner independence (#400).** The corner-2 members at t_dep = 38 and 36 equal #387's within 9.1e-6 in M and 2.0e-5 in r_th (the +2.0e-5 at h = 0.01 is 1.3e-5 of #387's t_dep(38) = 37.9913 and passes the bar 2e-5 by 2e-7).
  The h = 0.02 development set had +9.1e-6 (38) and +2.7e-5 (36); at the runs of record the 36 difference is below 2e-6 (post hoc: the development value was an h = 0.02 effect). M of the unchanged #387 member through corner 2 is
  exactly #387's, so the path (the corner's offsets, the rays) adds nothing; the corner-2 data differ from #387's only by being re-tuned (A₂\*) and linear in A₂ (second-order terms of the first restart's evolution to t = 34).
  Beyond t_dep = 38 #387's corner-1 members carry the first restart's mean offset (α\*₁ odd₁: 2.5e-5 in r_th at t = 40, #388) and were not rerun: the continuation is by the trend. **Not shown**: M at t_dep = 30 or 34 from corner 2.
- **M(t_dep) is straight.** Fits over t_dep = 38 … 54 (post hoc, h = 0.005 / 0.01): dM/dt_dep = 3.417e-4 / 3.419e-4 (rms 1.7e-6 / 3.1e-6), dM/dr_th = 0.2249 / 0.2250 (4.3e-6 / 4.0e-6),
  dM/dlog₁₀ δ″ = −7.11e-4 / −7.11e-4. The straight line in ln δ″ means M(δ) has not bent in 7.7 decades; #387's members t_dep = 28 … 38 have 3.2e-4 … 3.4e-4 per unit t_dep.
- **The relation.** The residual M − M_pred is +6.0e-5 … +7.6e-5 from t_dep = 42 to 54 at both h: mean +7.0e-5 / +7.1e-5, slope +1.1e-6 / +1.3e-6 per unit t_dep, rms about the line 6.4e-7 / 3.6e-6 (post hoc). From #387's
  corner-1 members the same formula gives +1.3e-5 (22) … +5.6e-5 (38) at h = 0.005 (growth 2.4e-6 per unit t_dep); the growth has halved beyond 38, and the corner-2 member at 40 (+5.9e-5, +6.0e-5) is inside the bar. The relation
  tracks M to 1.3 % of the 5.5e-3 that M rises from 38 to 54, with a constant-looking offset of M / r_th of +6.7e-5; whether three free parameters absorb it is not tested (recommended task 1).
- **t_dep = 56 (supplementary, post hoc).** δ″ = 9.3e-31 (h = 0.005), 6.4e-30 (0.01), 100 and 700 times the data's rounding floor (1e-9 × 2δ′ = 9e-33): r_th(56) agrees between the two h to 1.7e-5, the speed does not (1.534e-3 and 1.584e-3, against 1.551e-3 and
  1.558e-3 at 54), which moves M_pred by −1.4e-5 and +2.1e-5, and TRAJ fails at h = 0.01 (+3.1e-5; at h = 0.005 −1.7e-5 passes by 3e-6). M at 56 (0.249156, 0.249170) continues the line.
- **The h agree.** |M(0.01) − M(0.005)| ≤ 1.8e-5 for all 11 members (HDM, bar 5e-5), ≤ 1.4e-5 at the gating t_dep; r_th to 2.1e-5; the residuals of the relation differ by ≤ 4.5e-6 between h (gating).

## What failed, and what it is made of

1. **BLIND (the test of #402): 8 gating instances (4 after dropping h), 11 supplementary.** M is *above* the frozen relation's prediction by +6.0e-5 to +7.6e-5; the bar is 6e-5. It is not a failure of the
   data path (REPC2, PLC1P, PLC2P pass), of the departure reader (PLD2, DEPT, TRAJ pass), of the order (BLINDORD, PREDREP pass) or of the h (HDM ≤ 1.8e-5): the relation, fitted post hoc by #267 on nine members and
   tested by #283 on other routes, carries a +7e-5 offset in this stretch. The margins over the bar (4e-7 to 1.6e-5) are of the size of the h-difference of M (≤ 1.4e-5), so no single instance separates the relation from the bar;
   all 8 gating instances lie above it, and the mean residual over t_dep = 42 … 54 (+7.0e-5, +7.1e-5) is above it at both h. The first failing t_dep is 42, by 2.2e-6 (h = 0.005) and 4e-7 (0.01).
2. **The supplementary members t_dep = 36 and 38** fail BLIND post hoc (+9.2e-5, +6.8e-5 at h = 0.005): their γ₁ is read on 3 and 4 radii. **TRAJ at t_dep = 56, h = 0.01 (+3.1e-5, post hoc)**: the floor (above).

## Error bars (kept separate)

| kind | what | size | what it is |
|---|---|---|---|
| value | plateau of M_AH, last 1.0 of x⁺ | table above | |
| h | \|M(0.01) − M(0.005)\| | ≤ 1.8e-5 | two resolutions; the plateau's roundoff scatter (#253: 6.6e-6 at 0.005, 2.5e-5 at 0.01) is of this size |
| departure | r_th(t_dep) against #388's pair at the same t (TRAJ) | −1.7e-6 … +4.6e-6 (gating) | the mean's mode content and the second-order even part; bounds M by 0.23 × that |
| t_dep | measured against the target | ≤ 0.012 (gating) | moves M by 3.4e-4 × 0.012 = 4e-6 |
| floor | δ″ / (1e-9 × 2δ′ = 9e-33) | 900 (h = 0.005) and 6200 (0.01) at t_dep = 54; 100 and 700 at 56 | moves t_dep by 1/(1.1 × ratio): 1e-3 at 54 (M 4e-7), 9e-3 at 56 (M 3e-6) |
| prediction | γ₁ on 3, 4 or 5 radii | 1.5e-4 (36), 4.6e-5 (38); small from 40 | M_pred by 4e-5, 1.2e-5 at 36, 38; not new t_dep |
| reference | #387's M at the same t_dep | its own roundoff realization (#285) | CIND bounds the combined effect at 9.1e-6 |

The residual of the relation at t_dep = 54 (7.6e-5) is 1.3 times the bar and 4 times the largest of these (1.8e-5).

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, B = 0.1, family G, the settled mass of the member that departs at t_dep = 38, 42, 46, 50, 54 from corner 2 (δ″ = 4e-22 … 8e-30, h = 0.01 and 0.005) is 0.2430, 0.2444, 0.2458, 0.2471,
  0.2485 a at r_th = 1.0313 … 1.0556 a; it equals #387's at t_dep = 38 and 36 to 9.1e-6, rises straight in t_dep (7.1e-4 per decade of δ″), and the chain from a corner (PLC1P/2P, REPC2) and the departure reader (PLD2) are
  tested against planted truth and #387's own chain. #267's relation, frozen and committed first, under-predicts M by +6.0e-5 to +7.6e-5 at the four new t_dep and misses the bar at each.
- *Not shown:* any limit of M as δ → 0 (M is straight in ln δ″ over 7.7 decades); M at t_dep = 30, 34 from corner 2; the corner independence beyond t_dep = 38 (one corner at t = 18 is the only other); a mechanism for the falling M / r_th and dM/dr_th;
  that the relation's offset is constant beyond t_dep = 54; the resolve arm; h = 0.02 or 0.0025; D = 5, 6; an independent code for M (the chain is #41's).
- *Conjecture (extrapolation):* the relation's residual keeps growing by about 1.1e-6 per unit t_dep.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_restart_chain.md`, Limits: "one restart, corner at t = 18 … t_dep ≤ 38" and "Not run: … a second corner (#388 restarts at t = 34)": run here to t_dep = 54. *Not shown*: "that M(t_dep) is independent of the corner" is shown at t_dep = 36, 38 (≤ 9.1e-6).
2. `settled_mass_restart_chain.md`, the post hoc relation: "the error grows by about 2.4e-6 per unit t_dep late on and would pass 6e-5 at t_dep ≈ 40": measured, the error crosses 6e-5 at t_dep = 42 as stated, but the growth beyond 38 is 1.1e-6 per unit t_dep.
3. `settled_mass_restart_chain.md`, Recommended tasks 2 and 4 are done by this note; task 2's "t_dep = 30 and 34 from both corners" cannot be (above).
4. The issues' text (#400): "t_dep = 34 from corner 2" is not possible, a member departing at the corner has no slice to be read before it.
5. The raw README says "its gamma_1 does not exist" at t_dep = 36: true at h = 0.02 (development), not at the runs of record (3 radii at h = 0.01 and 0.005); the committed text is not edited.
6. `settled_mass_restart2.md` (#388), Answer: "The radius still rises at this speed at t = 55; no limit is seen" holds to t = 56 here (speed 1.551e-3 at 54, 1.534e-3 / 1.584e-3 at 56 within the floor's contamination).

## Proposed text (for the coordinator; none applied)

**`settled_mass_restart_chain.md`**, Limits, replace "one restart … t_dep ≤ 38" and the last bullet: "Measured in #400 (`settled_mass_restart_chain2.md`): from #388's second corner (t = 34) the members t_dep = 38 … 54 (δ″ = 4e-22 … 8e-30)
give M = 0.2430, 0.2444, 0.2458, 0.2471, 0.2485 a at r_th = 1.0313 … 1.0556 a; the member at 38 equals this note's from corner 1 to 9.1e-6; M rises by 3.42e-4 per unit t_dep (7.1e-4 per decade of δ″) in a straight line to 54, dM/dr_th = 0.2266 → 0.2237."

**`settled_mass_member.md`**, after the bullet on #387: "Measured in #400, #402 (`settled_mass_restart_chain2.md`): the three-parameter relation, frozen and committed before the chains, predicts the members t_dep = 42, 46, 50, 54 of the second corner to +6.2e-5, +6.7e-5, +7.2e-5, +7.6e-5
(h = 0.005; bar 6e-5, first failing t_dep 42): the offset is nearly constant, growing by 1.1e-6 per unit t_dep."

**`critical_ghost.md` §1.3**, after the *Update from #387* bullet:

> - *Update from #400, #402* (`wormhole_evolution/settled_mass_restart_chain2.md`; *numerical evidence*):
>   - The chain run from #388's second corner at t_dep = 38 … 54 gives a settled mass 0.2430 … 0.2485 a that equals #387's from the first corner at t_dep = 38 (9.1e-6) and keeps rising, straight in t_dep (7.1e-4 per decade of δ″), with no limit in sight.
>   - #267's three-parameter relation, committed before the chains, misses by +6.0e-5 … +7.6e-5 (bar 6e-5) at t_dep = 42 … 54; M / r_th falls from 0.23564 to 0.23539 and dM/dr_th from 0.2266 to 0.2237.

**Paper V**, the sentence ending "… with $M/r_{\rm th}$ constant at $0.2357$ to $10^{-4}$ … (\#387)": append "; from a second restart of the same member the settled mass at $t_{\rm dep}=54$ ($\delta''\approx10^{-29}$) is $0.2485a$ at $r_{\rm th}=1.0556a$, still rising by $7.1\times10^{-4}$ per decade of $\delta$, with $M/r_{\rm th}$ now falling slowly ($0.23564\to0.23539$) (\#400)".
`paper_numbers.py` would check 0.248481, 0.247116, 3.417e-4 and 0.2237 from `settled_mass_restart_chain2_output.txt`.

## Limits

- D = 4, B = 0.1, family G; h = 0.01 and 0.005 (0.02 is the development set); grid arm; one second corner (t = 34) of one first restart (t = 18); t_dep ≤ 54 gating, 56 supplementary and at the data's floor.
- The plateau is at e^{−f} = 1.57e6 on the apparent horizon, #41's chain unchanged; M₀(h) is #266's B = 0 plateau at that h; the relation's coefficients are #267's, frozen.
- The member at departure is #267's reading (ε = 1e-3, the pair's mean profile); γ₁ at t_dep = 36 and 38 is read on 3 and 4 radii.
- Not run: the resolve arm; a third h; a third corner (the pair's data end at t = 59.3 on the diagonal, so t_dep > 56 meets the floor); M at t_dep = 30, 34 from corner 2.

## Recommended tasks

1. *Refit the three-parameter relation on the stored members.* What: least squares of (a, b, c) with M₀ free and with M₀ fixed, over #267's nine members, #387's nine and these 22 (both h), then leave-the-corner-out
   (fit on corner 1 and #267, predict corner 2; fit on corner 2, predict #387); no new runs. Why: the relation misses by a nearly constant +7e-5 whose growth halved beyond 38; the refit says whether the form holds with other
   coefficients or fails. Acceptance: refit rms ≤ 1e-5 and a held-out member within 2e-5, or a residual trend against t_dep above 3 σ shown (either is the answer). Depends on: this note.
2. *A third corner at t ≈ 50 to push t_dep to 70.* What: #388's construction on the second restart's pair (evolve A₂\* ∓ δ″ to the node of its locus at t = 50, bisect A₃, read, chain); the first restart's base rays must reach x⁺ ≥ 90
   (a longer base; check REP bit-for-bit). Why: M is straight in ln δ to 54 and the second corner's members meet the floor at 56. Acceptance: REP3 bit for bit; r_th(t) of the third pair equals the second's for t ≤ 50 within 1e-5;
   M at t_dep = 54 within 3e-5 of this note's (corner independence again); M(t_dep) and M / r_th to t_dep = 70 reported. Depends on: this note, #388.
3. *Why M / r_th and dM/dr_th fall* (#387's task 3, still open): the range is now t_dep = 22 … 54; M / r_th is flat to 1e-4 to 38 and then falls 2.4e-4 to 54 (−1.6e-5 per unit t_dep).

## Files

`settled_mass_restart_chain2.py` (commands `planted`, `depart`, `predict`, `chain`, `repc2`, `analyze`; `--mutate=`), `settled_mass_restart_chain2_output.txt`, `settled_mass_restart_chain2.svg`, this note;
raw `negative-mass-raw/I400-mac` (`README.md` with the criteria and the results; `runs/h<h>/t<T>/{dep.json,pair.npz,rows.json,member.json,series.npz}`, `runs/h<h>/repc2`, `blind/prediction.json` and `blind/predict.log`,
`pilot/`, `dev/` (`set_a`, `set_b`, `mut/`), `mut_records/`, `logs/`, `scripts/` (`run_depart.sh`, `run_chain.sh`, `run_dev.sh`, `run_muts.sh`, `verify_muts.sh`),
`plot_settled_mass_restart_chain2.py` with the vendored `data_graphs.py`, `settled_mass_restart_chain2.svg` and its printed table).
