# The settled-mass members read with the pair's first-order mode projected out (#341)

Code: [settled_mass_projected.py](settled_mass_projected.py), importing `settled_mass_b.py`, `_member.py`, `_eps.py`, `_eps_scan.py`, `_refit24.py`, `_mode1.py` and
`_second.py` unchanged. The measurement of m1 is #340's (`settled_mass_mode1.py`, `mac_scan`, `m1_of`); the readings and the fit are #296's and #343's. Output of record:
[settled_mass_projected_output.txt](settled_mass_projected_output.txt) (`python3 settled_mass_projected.py analyze --part=record --raw=<negative-mass-raw>/I341-mac/record`, run from
`notes/wormhole_evolution`; exit 0: 21 checks, 7 reported, **0 gating checks fail**, 3 reported checks fail: ACC3b, ACC3c, T3_0.001; 563 s). The record refuses to start unless the raw README's
line "Stage 2: criteria declared" is committed and pushed. Raw output, with the method, criteria and mutations written before the record: negative-mass-raw `I341-mac` (README stages 0 to 2;
`dev/`, `record/`, `record_mut/`, `scripts/`). Figure: `I341-mac/projected.svg`, drawn by `I341-mac/scripts/graph_projected.py` from `record/projected_data.json`. Status words as in
AGENTS.md: every number below is *numerical evidence*. No sentence here says a result is new. Units: a = 1, 8πG = 1, D = 4, family G, B = 0.1, h = 0.005, M₀ = 0.223086.

## Answer

**Projecting e11 and e12's first-order mode out brings e12 back into the fit: its in-sample error at ε = 1e-2 falls from +386e-6 to +2.0e-6 (V3, the fifteen), and the fourteen change by
at most 8.5e-7 when it is added.** Both gating criteria are met, with m1(e12) = −0.0469 from the crossing times of its two pairs and m1(e11) = +0.0010. The m1 at which e12's in-sample error is
zero is −0.0472, 0.2 measurement standard deviations from the measured value; the third criterion's bar (5e-6) is about one measurement standard deviation wide, so its pass is marginal. At ε = 1e-3
the projection does not close the δ route: leaving it out, e12 is predicted to +9.8e-5, at #285's 9.6e-5 and above the 6e-5 bar.

| acceptance (issue #341) | verdict | numbers |
|---|---|---|
| the planted m1 is recovered to 5 % first (PLP2, gating) | **met** | m1 = −0.14, −0.045, +0.045, +0.14 recovered to −0.1401, −0.0452, +0.0451, +0.1403 (worst error 0.5 %), scatter over 16 phases ≤ 0.0017; the mode's effect on the residual is removed to 0.5 % |
| e12's in-sample error at ε = 1e-2 is ≤ 6e-5 under V3 (ACC2, gating) | **met** | +1.96e-6 (unprojected +3.86e-4); (a, b, c) = +0.22976, +0.12782, +0.56341 (unprojected +0.23301, +0.07186, +0.60134); all fifteen ≤ 20.5e-6 |
| the other fourteen change by ≤ 5e-6 (ACC3, gating; read as the effect of bringing e12 back) | **met, marginally** | max 8.5e-7 (e11). Either pair's m1 alone: 7.1e-6 (pair 1, m1 −0.0446), 5.5e-6 (pair 2, −0.0492), both above the bar |
| the same, read as unprojected against projected fifteen (ACC3b, reported) | **not met** | 8.18e-5: the fourteen's refit moves when e12's +386e-6 pull is removed (7.7e-5 of it) and e11's reading shifts |
| the same, read as the fourteen's readings alone (ACC3c, reported) | **not met** | e11 −9.5e-6 (m1 +0.0010); the other thirteen are bit-identical |
| T1V3, T2V3 (#296, reported) | inside the bar | 2.40e-5 (W3) and 2.05e-6; unprojected 7.76e-5 and 3.65e-5 |
| T3 (coordinator, reported): the 19 outside δ predict e7–e12, ε = 1e-2 | inside the bar | e12 +4.69e-5 (unprojected +4.61e-4); largest of the five 4.90e-5 (e11) |
| T3 at ε = 1e-3 | **not inside the bar** | e12 +9.76e-5 (unprojected +1.49e-4), against #285's 9.6e-5; e11 +8.78e-5, e10 +6.19e-5 |

The issue words the third criterion as "the other fourteen change by ≤ 5e-6". Three readings are possible; the gated one (ACC3) is declared in the raw README before the record, the other two are
reported. They give a pass and two fails, so the criterion as worded is ambiguous (see the discrepancies).

## What was run

| run | command (from `notes/wormhole_evolution`) | exit | time |
|---|---|---|---|
| planted checks | `settled_mass_projected.py planted` (`dev/planted_dev.3.log`; logs 1 and 2 stopped on a brentq bracket and an array truth value, fixed) | 0 | 101 s |
| development baselines | `analyze --part=dev` (`dev/analyze_dev.{1,2,3,4}.log`; log 1 fails REP343 on its first tolerance, see the discrepancies) | 0 (log 4) | 120 to 159 s |
| mutation sweeps | `scripts/run_mutations.sh`, 22 mutations, sweep 4 on the final module (`dev/mut/*.4.log`) | 22 of 22 MATCH, 0 | two lanes |
| dry runs | `analyze --part=dryrun` (m1 = 0: the record's code path, nothing projected; `dev/dryrun.{1,2}.log`) | 1 by design (ACC2 and ACC3 fail) | 349 s, 359 s |
| record | `analyze --part=record` (`record/analyze_record.1.log`) | 0 | 563 s |
| record mutations (reported, not declared) | `scripts/run_record_mutations.sh 1`: `m1_sign`, `m1_half`, `rdot_off`, `s_off` on the real record (`record_mut/`) | 1, 1, 1, 0 | 651 to 790 s each |

## The reading

A pair is centred on p*ₕ and run at p*ₕ ∓ δ (side a collapses, side b expands). Its mean is tuned + m1 · odd, odd = ½(r_b − r_a), m1 = D/δ (#318). With w_a = ½(1 + m1), w_b = ½(1 − m1):

- the tuned locus and clock are w_a (side a) + w_b (side b), exact for fields linear in the mode; the departure time is where |odd|/r_tuned = ε, and ṙ_th is `rdot_local` of the weighted locus at that time;
- the rows' throat radius is r_th − m1 (r_th − r_th_a), exact; the profile's s is s − m1 (s − s_a), first order (the profile fit is not linear in the throat radius), and γ₁ = s/√(1 − s²);
- the fit is #296's P4, y = M/r_th − M₀ = aγ₁ + bγ₁² + cṙ_th, plain least squares, V3 (B = 0's r_th − 1 and ṙ_th at the same ε subtracted), the bar 6e-5.

With m1 = 0 the reading is `settled_mass_eps_scan.ref_read` bit for bit (PROJ0, 192 numbers). m1 is the mean of the two crossing pairs, as #340 measures it: e11 +0.00203 and 0.0 (mean +0.00101), e12
−0.04456 and −0.04921 (mean −0.04689).

## Planted checks (before the record)

- **PLP0** the planted rows' profile fit returns the planted s to 5e-9. **PLP1** a planted mode m1 = ±0.14, ±0.05, ±0.045 shifts r_th, ṙ_th, γ₁ and the form's residual S as the analytic model
  (to 4 %: 3.7e-2 at worst) and the projection with m1 supplied removes it to 1.4e-9. **PLP2** the planted mode through the whole chain (planted crossing times, 16 phases, #340's measurement, the projection):
  m1 recovered to 0.5 % at worst, and S's remainder to 0.5 %. **PLREC0, PLREC_U, PLREC2, PLREC3** the planted record (the fifteen generated by the law, with a mode planted in the readings): without the mode the fit
  returns the law to 2.8e-17; unprojected the plant gives e12 +3.5e-4 and a change of the fourteen of 7.3e-5; projected, 1e-16 and 8e-17. **PLREC_N** the plant with m1 = −0.047 measured through the chain
  (16 phases): e12's rms 1.2e-5, the fourteen's change at most 6.7e-6 (reported: the measurement noise of m1 alone can exceed the 5e-6 bar).
- **Controls on printed numbers:** REP15 (#296's fifteen refit, to 5e-7 in the coefficients and 0.5e-6 in the in-sample errors), REP343 (#343's leave-δ-out misses at ε = 1e-3, within half a unit of each
  printed last digit), REP296V3 (#296's T1 and T2 under V3, 7.76e-5 and 3.65e-5).

## Result at ε = 1e-2: the fifteen's in-sample errors (V3, ×1e-6)

| member | unprojected | projected | leave-one-out, unprojected | leave-one-out, projected |
|---|---|---|---|---|
| B0.025 | −7.7 | −1.3 | −7.8 | −1.3 |
| B0.05 | −25.3 | −2.1 | −26.7 | −2.2 |
| B0.1 | −52.9 | −6.6 | −59.5 | −7.5 |
| B0.125 | −16.0 | +0.9 | −26.5 | +1.4 |
| e7 | −32.0 | −3.0 | −42.6 | −4.1 |
| e9 | −60.6 | −2.8 | −71.8 | −3.2 |
| e10 | −62.1 | +3.7 | −82.8 | +4.6 |
| e11 | −73.2 | +8.6 | −114.5 | +11.7 |
| e12 | +386.1 | +2.0 | +442.5 | +2.9 |
| W1 | −12.7 | +5.5 | −13.8 | +6.0 |
| W2 | −17.0 | +10.2 | −23.5 | +14.1 |
| W3 | +28.7 | +18.7 | +49.1 | +30.9 |
| C1 | −25.0 | −3.6 | −26.7 | −3.9 |
| C2 | −49.6 | −11.4 | −58.3 | −13.6 |
| C3 | −25.0 | −20.5 | −36.3 | −29.7 |

Largest in-sample 386.1 → 20.5, largest leave-one-out 442.5 → 30.9. The fit moves from (+0.23301, +0.07186, +0.60134) to (+0.22976, +0.12782, +0.56341): the speed's coefficient c falls 6 %, b rises 78 %.
At the other ε of #296's grid, e12's in-sample error is +5.52e-5 → +1.64e-5 (1e-3), +8.61e-5 → +1.04e-5 (2e-3), +1.92e-4 → +4.69e-6 (5e-3); the largest |in-sample| over the fifteen falls to 3.99e-5, 3.08e-5, 2.42e-5.

The figure (`I341-mac/projected.svg`) draws these errors against δ, and the leave-δ-out misses of the five δ members at ε = 1e-3 and 1e-2, each with and without the projection.

## The coordinator's check: leave the δ route out

The 19 outside the δ route predict e7, e9, e10, e11, e12 (V3), with e11 and e12 projected, against #285's roundoff scatter of e12's P4 residual (9.6e-5, h = 0.005, eight realizations):

| ε | e7 | e9 | e10 | e11 | e12 | e12 unprojected |
|---|---|---|---|---|---|---|
| 1e-3 | −2.59e-5 | +3.40e-5 | +6.19e-5 | +8.78e-5 | +9.76e-5 | +1.49e-4 |
| 1e-2 | −8.63e-6 | +2.27e-5 | +3.78e-5 | +4.90e-5 | +4.69e-5 | +4.61e-4 |

At ε = 1e-2 all five are inside the bar. At ε = 1e-3 e10, e11 and e12 are not, and e11's miss grows by 1.1e-6 when its m1 = +0.001 is projected; the misses rise from e7 (−2.6e-5) to e12 (+9.8e-5) as δ falls, and projecting e11 and e12 does not remove that trend. e12's +9.76e-5 equals #285's 9.6e-5 to 2 %; the projection removes the +5.1e-5 that the realization's m1 contributed, and what remains is the
size of the scatter the other realizations of e12 would add or remove (they carry other m1).

## Post hoc (declared in the README before the record; gates nothing)

| m1 projected out at e12 | e12 in-sample (1e-2) | fourteen's change, max | e12 leave-δ-out miss (1e-3, 1e-2) |
|---|---|---|---|
| 0 | +3.84e-4 | 7.66e-5 | +1.49e-4, +4.61e-4 |
| pair 1, −0.0446 | +1.69e-5 | 7.11e-6 | +1.00e-4, +6.75e-5 |
| pair 2, −0.0492 | −1.24e-5 | 5.53e-6 | +9.50e-5, +2.63e-5 |
| mean, −0.0469 | +1.96e-6 | 8.5e-7 | +9.76e-5, +4.69e-5 |
| 2 × mean, −0.0938 | −1.95e-4 | 1.30e-4 | +4.60e-5, −3.68e-4 |
| −0.02 | +2.05e-4 | 6.12e-5 | +1.27e-4, +2.85e-4 |
| −0.07 | −1.18e-4 | 6.47e-5 | +7.22e-5, −1.58e-4 |
| −0.10 | −2.08e-4 | 1.45e-4 | +3.92e-5, −4.24e-4 |

- **The zero.** e12's in-sample error vanishes at m1 = −0.0472; the measurement gives −0.0469 ± 0.0016 (the planted chain's scatter over 16 phases; the two real pairs differ by 0.0047). No m1 enters the
  fit; the measurement and the m1 that makes e12 consistent with the other fourteen agree to 0.2 of the measurement's standard deviation.
- **Sensitivity.** e12's leave-δ-out miss at ε = 1e-2 moves 8.9e-3 per unit m1 (the two pairs: 4.1e-5 over 0.0047); its in-sample error moves 6.3e-3 per unit (the refit absorbs part). The measurement
  noise, ±0.0016, is ±1.4e-5 in the miss. ACC3's change of the fourteen moves about 2.4e-3 to 3.0e-3 per unit, so its 5e-6 bar is ±0.0017 to ±0.0021 in m1 around the mean.
- **The weights that the plant does not exercise.** The clock's weights (τ) change ṙ_th by +4.6e-7 at e12 and −8.9e-9 at e11; the locus weights move the departure time by +4.1e-4 at e12 (r_th +3.5e-7,
  ṙ_th −2.8e-7) and −8.8e-6 at e11. Both are below every bar, which is why `locus_off` is the one mutation no planted check detects (see below).

## Controls and mutations

22 mutations, each newly firing exactly its declared set in the development run (22 of 22 MATCH, `dev/mut/*.4.log`; the effects were computed first in `dev/mut/*.3.log`, declared in `MUTATIONS`, then
verified): `m1_sign`, `m1_half`, `proj_off`, `rdot_off`, `rows_off`, `w_swap`, `plant_scale` (each fires PLP1, PLP2, PLREC2, PLREC3, PLREC_N), `s_off` (PLP1), `s_sign` (PLP1, PLREC3), `plant_kappa` (PLP1),
`s_fit_radius` (PLP0, PROJ0), `w_bias` (PROJ0), `m1_trend_off` (PLP2), `m1_lam_off`, `m1_plant_scale` (PLP2, PLREC_N), `plant_off` (PLREC2, PLREC3, PLREC_N, PLREC_U), `plateau_kick` (PLREC0), `cfg_off` (CFG),
`rep15_drop` (REP15), `rep343_ref` (REP343), `rep296_ref` (REP296V3), `locus_off` (nothing: blind).

- **Blind spots.** `locus_off` moves the departure time by about m1 ε (4e-4 in t at e12), below every planted bar; the record prints its real effect (above). The τ weights are not exercised by the plant
  (its two sides share τ); the record prints the speed with τ weighted and unweighted. `s_off` is detected by PLP1's per-quantity check only (γ₁ is about 1 % of the form's shift). The first-order s
  correction is checked against the plant's formula, which is the formula it implements; PLP0 checks the fit, not the physics.
- **ACC2 and ACC3 on the real data.** The development partition refuses to read the real e11 and e12 with m1 ≠ 0, so ACC2 and ACC3 are not in the sweep; their declared effects equal PLREC2's and
  PLREC3's (the same function, `acc_eval`, on the planted record). The dry run (m1 = 0) fails ACC2, ACC3 and T1V3, as it must. After the record, the reading's mutations were run on the real
  record (reported, not declared): `m1_sign`, `m1_half` and `rdot_off` fire both gating criteria: e12's in-sample error +7.17e-4, +1.77e-4, +2.89e-4 against 6e-5, and the fourteen's change 1.74e-4, 5.59e-5, 5.76e-5 against 5e-6. So ACC2 and ACC3
  can fail on the real data. They also fire reported checks that the declared sets do not list (T1V3 under `m1_sign` 3.50e-4 and `m1_half` 6.47e-5, T2V3 under `m1_sign` 1.47e-4, T3_0.01 under all three, e12 +8.75e-4, +2.54e-4, +3.51e-4),
  so each prints DIFFERENT and exits 1 by construction. `s_off` (s not projected) fires PLP1 only (MATCH, exit 0): ACC2 −1.01e-6 and ACC3 4.4e-7, so the s correction moves e12's in-sample error by 3.0e-6 and no acceptance criterion
  sees it (`record_mut/`, 651 to 790 s each).
- **Not independent of #340.** The measurement of m1 is #340's code (imported); the planted chain shares nothing with the real data but the relation m1 = −tanh(λ(dT − c(δ))/2).

## Error bars (kept separate, not mixed)

| kind | what | size | what it is |
|---|---|---|---|
| value | each pair is one deterministic run; PROJ0 | bit for bit | |
| measurement | m1 of a pair, from integer crossing indices and the trend of e7–e10 | ±0.0016 (planted chain, 16 phases) | per pair, random phase |
| roundoff, between realizations | sd of m1 at δ = 1e-12 (#340) | 0.0875 | the projection corrects this realization's offset only; another realization carries another m1 |
| effect of the measurement | on e12's leave-δ-out miss at ε = 1e-2 | ±1.4e-5 | 8.9e-3 per unit m1 |
| effect of the measurement | on the fourteen's change (ACC3) | ±(3 to 5)e-6 | the bar is ±0.002 in m1 |
| fit | plain least squares over 15 | no standard errors | a spread over fit choices is #323's and #343's, not repeated here |

## What this says, and does not

- *Shown (numerical evidence):* with e11's and e12's first-order mode projected out, the form fitted over the fifteen describes all fifteen to 20.5e-6 at ε = 1e-2 (386e-6 without), predicts #283's six
  to 2.4e-5 and #295's three to 2.1e-6, and e12's offset is the mode m1 = −0.0469 measured from its crossing times, to 0.0003.
- *Shown:* the first-order mode is the whole of e12's pull at ε = 1e-2 (the in-sample error and the fourteen's refit); a projection with half or twice m1 is not (post hoc table: −1.2e-4 at −0.07,
  −1.95e-4 at 2 × mean).
- *Not shown:* that the form holds at δ = 1e-12 in general. m1(e12) is 0.5 standard deviations from 0 of the realizations' scatter (#340), so this removes one realization's offset. Whether another
  realization, projected with its own measured m1, lands inside the bar is the first recommended task below.
- *Not shown:* that the δ route is predicted at ε = 1e-3 (e10, e11, e12 at +6.2e-5, +8.8e-5, +9.8e-5 after projection), nor that X's miss (#305, #317, #343) is roundoff; X is not touched by this task.
- *Not done:* the WJ reading is not projected. The chain's plateau M of e11 and e12 is unprojected (a settled value of the run, not a locus), and no check here bears on whether M depends on m1.
- *Credit:* the mode and its sign are #318's (post hoc there); the roundoff reading of e12's m1 and the measurement are #340's; the form, V3 and the fifteen are #296's and #317's; the leave-route-out
  table and the 9.6e-5 are #343's and #285's. This task adds the projection and its use in the fit.

## Discrepancies, reported

1. **The third criterion is ambiguous.** "The other fourteen change by ≤ 5e-6" is met under the gated reading (8.5e-7, the effect of bringing e12 back) and not under the other two (ACC3b 8.18e-5, ACC3c
   9.5e-6 at e11). The gated reading was fixed in the raw README before the record; the other two are reported.
2. **ACC3 is marginal in m1.** The two crossing pairs' own m1 values give 7.1e-6 and 5.5e-6, above the bar; the mean passes with 8.5e-7. A single pair's m1 would have failed the criterion while passing
   ACC2 (+1.7e-5, −1.2e-5).
3. **Prediction against result.** The README predicted e12's in-sample error at −2e-5 to −3e-5 ± 3e-5 (it is +2e-6, inside the scatter) and ACC3b to fail on e11 alone (9e-6). ACC3b fails at 8.2e-5,
   mostly because the fourteen's refit moves when e12's unprojected pull is removed (7.7e-5, seen in the dry run); the verdict was right, the reason incomplete.
4. **REP343's tolerance.** The first draft compared #343's printed misses to 5e-8; the table prints three significant digits, so the tolerance is half a unit of each printed last digit
   (dev log 1 fails, log 2 passes, with the printed numbers unchanged).
5. **A plant's measurement noise alone exceeds the third bar.** PLREC_N: m1 = −0.047 measured through 16 phases gives a change of the fourteen up to 6.7e-6 (rms of e12 1.2e-5), above 5e-6 (reported,
   gates nothing). The real record's 8.5e-7 is inside it.
6. **`locus_off` is blind** in the planted checks (above); its real effect is in the post hoc lines.
7. **The ACC3c reading** fails by one pair, e11 (m1 = +0.0010 changes its reading's prediction by −9.5e-6); scaled linearly, 5e-6 would need m1(e11) ≤ 5e-4. The issue lists e11 among the readings to project.

## Stale or conflicting text found (for the coordinator; none was edited)

None contradicted. One statement gains a mechanism: `critical_ghost.md` §1.3, "Update from #343", says e12's pull on the fits "is about one roundoff standard deviation". #340 found e12's m1 to be roundoff, and
here the pull at ε = 1e-2 is the mode: projecting the measured m1 removes +3.8e-4 of e12's in-sample error and leaves +2e-6.

## Proposed text (for the coordinator; none applied)

**`critical_ghost.md` §1.3**, after the "Update from #343" bullet:

> - *Update from #341* (`wormhole_evolution/settled_mass_projected.md`; *numerical evidence*):
>   - e11 and e12 were read with the pair's first-order mode projected out, m1 from #340's crossing-time measurement (e11 +0.0010, e12 −0.0469). With the mode planted, the measurement recovers it to
>     0.5 % and the projection removes its effect on the form's residual to 0.5 %.
>   - At ε = 1e-2, V3, e12's in-sample error in the fifteen's fit falls from +386e-6 to +2e-6, the fourteen change by at most 8.5e-7, #296's T1 and T2 fall from 7.8e-5 and 3.6e-5 to 2.4e-5 and 2e-6,
>     and the m1 at which e12's error vanishes (−0.0472) is within 0.0003 of the measured one.
>   - At ε = 1e-3 the δ route left out is predicted to +9.8e-5 at e12 and +8.8e-5 at e11, not within the bar. The projection corrects one realization's offset, not the roundoff scatter of #285.

**`settled_mass_blind.md`**, Answer, after "refitted over the fifteen without δ = 1e-12": add "(with e12's first-order mode projected out, #341, the fifteen including δ = 1e-12 are described to 2.1e-5 in sample at ε = 1e-2, and #296's T1 and T2 are 2.4e-5 and 2.1e-6; X was not read with that fit)".

**Paper V**, after "(one standard deviation over eight ulp-noise realizations, `settled_mass_rn.md`)":

> With the first-order mode of that pair projected out (its amplitude $m_1=-0.047$, measured from the crossing times of its two runs), the member is described with the other fourteen to $2\times10^{-6}$ at
> $\epsilon=10^{-2}$ and the largest of the fifteen is $2.1\times10^{-5}$ (\texttt{notes/wormhole\_evolution/settled\_mass\_projected.md}); the mode is a property of the realization, and at $\epsilon=10^{-3}$
> the $\delta$ route left out is still predicted only to $9.8\times10^{-5}$.

`paper_numbers.py` would check +386.1, +2.0, 20.5, 8.5e-7, 2.40e-5 and 9.76e-5 from `settled_mass_projected_output.txt`.

## Limits

- One point (B = 0.1, D = 4), one machine (the Mac), h = 0.005. m1 is #340's relation's reading; its slope on the shifted centres is 0.81 to 0.86 there, not 1, so an absolute m1 may be 15 % low, and the
  coincidence of the measured m1 with the m1 that zeroes e12's error (−0.0472) is evidence that this bias is smaller than the measurement noise here, not that it is zero.
- The first-order s correction and the clock's weights are not exercised by the plants (above), and the s correction is below every acceptance criterion on the real record (`s_off`: 3.0e-6 at e12). The fit is plain least squares with no error bars; the 6e-5 bar is #296's.
- Criteria are not loosened. The failed checks (ACC3b, ACC3c, T3_0.001) are reported results.

## Recommended tasks

1. *Project the eleven shifted centres of #340.* What: read #340's stored pairs at δ = 1e-12 (eleven centres, m1 from −0.19 to +0.16, `I340-mac/runs/<centre>/h0.005/e12/member/`) as e12-like members with
   their own measured m1, projected and unprojected, and predict each from the 19 outside the δ route (V3, ε = 1e-2). Why: it tests the projection on eleven different offsets of one member without a new run,
   and so tests the caveat that the projection corrects only this realization's offset. Acceptance (can fail): the sd over the eleven of the projected misses is ≤ 3e-5 (the unprojected is
   expected near 1e-3 from 8.9e-3 per unit m1 × sd(m1) 0.11), and the largest projected |miss| is ≤ 6e-5. Dependencies: #340's stored pairs; this note.
2. *Refit all 24 with e11 and e12 projected.* What: #343's four readings, ε = 1e-3, all 24, the 21 without X, each route left out, e11 and e12 projected, V3. Why: #343 found no (a, b, c) within 6e-5 for
   the 24 (minimax 7.0e-5) and put e12 as the member that does not fit; this test removes e12's mode from that fit. Acceptance (can fail): the least-squares largest error over the 24 is ≤ 6e-5
   (unprojected 9.9e-5, at e12), and X1–X3 are predicted by the 21 to ≤ 6e-5 (unprojected +7.7e-5, +1.78e-4, +1.60e-4), or the failing member and its size are reported. Dependencies: this note, #343.
3. *Does the settled mass M depend on m1?* What: the plateau M of #340's eleven pairs at δ = 1e-12 against their m1 (the stored `member.json`; linear fit with its standard error). Why: M, the chain's plateau, is the
   one input of the reading not projected; if dM/dm1 · 0.047 is near the 6e-5 bar, the in-sample error of +2e-6 is partly cancellation. Acceptance (can fail): |dM/dm1| · 0.047 ≤ 5e-6 over the 11
   centres (linear fit with standard error), or the slope and its size in the form's residual are reported. Dependencies: #340's stored pairs; this note.

## Files

`settled_mass_projected.py` (commands `planted`, `analyze`; `--part=dev|dryrun|record`, `--raw=`, `--mutate=`, `--baseline=`), `settled_mass_projected_output.txt` (= `I341-mac/record/analyze_record.1.log`), this note;
raw `negative-mass-raw/I341-mac`: `README.md` (stages 0 to 2), `dev/` (`analyze_dev.*.log`, `planted_dev.*.log`, `dryrun.*.log`, `mut/`), `record/` (`analyze_record.1.log`, `projected_data.json`),
`record_mut/` (the reading's mutations on the record), `scripts/` (`run_mutations.sh`, `run_record_mutations.sh`, `graph_projected.py`, `data_graphs.py`), `projected.svg`.
