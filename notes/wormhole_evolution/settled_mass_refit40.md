# #267's three-parameter relation refitted on the 40 stored members, leaving the corner out (#447)

Family G, D = 4, B = 0.1. M = r_th (M₀ + a γ₁ + b γ₁² + c ṙ_th), the settled plateau M against the member's state at departure. Stored runs only; nothing is evolved. Status words as in AGENTS.md: *numerical evidence*.
Code `settled_mass_refit40.py` (commit 51f425d; imports #401's loader), output of record `settled_mass_refit40_output.txt`, raw `negative-mass-raw/I447-mac` (README with the criteria, committed before the records).

## Answer

- **The refit does not hold.** Least squares in M over the 40 members gives rms 1.97e-5 (M₀ fixed at the B = 0 plateau of the h) and 2.11e-5 (M₀ free), against the bar 1e-5.
- **Leaving a corner out fails.** Fitting #267 and corner 1 (#387) and predicting corner 2 (#400, 22 members) misses by up to 5.9e-5 (fixed) and 6.8e-5 (free); the bar is 2e-5, the predictive standard error 7e-6 and the mean miss +3.5e-5 (fixed), +4.0e-5 (free).
  Fitting corner 2 and predicting corner 1 misses by up to 3.4e-4 and 3.0e-4 (that fold is ill-conditioned, cond 7.5e3 and 8.8e6, but 3.4e-4 is 9 times the largest predictive standard error, 3.9e-5).
- **The residuals trend with t_dep on the stall members**: +1.27e-6 ± 2.0e-7 per unit t_dep (6.2 σ, M₀ fixed) and +1.43e-6 ± 2.1e-7 (6.7 σ, free) over #387 and #400. Over all 40 members the slope is +5.2e-7 ± 3.1e-7 (1.7 σ) and +5.7e-7 ± 3.3e-7 (1.8 σ): below 3 σ.
  So the issue's second branch ("a residual trend above 3 σ shown") is met only by the stall-member test I declared beside the all-member test before the records (TRENDS); the all-member test (TREND) fails. The fit absorbs part of the trend into c.

## Acceptance (17 checks: 9 pass, 8 fail as outcomes; exit 1)

| id | what | bar | M₀ fixed | M₀ free |
|---|---|---|---|---|
| PLR0 .. PLR4 | planted relation, noise, +7e-5 on one corner, drift (through the same `run_fits`) | as declared | pass | pass |
| XSOL | lstsq against scipy's gelsy | 1e-6 | pass (2.1e-15) | pass (7.8e-16) |
| RMS | refit rms over the 40 | 1e-5 | **fails** 1.97e-5 | **fails** 2.11e-5 |
| HELD2 | LO2: every S400 member within | 2e-5 | **fails** 5.87e-5 | **fails** 6.82e-5 |
| HELD1 | LO1: every S387 member within | 2e-5 | **fails** 3.43e-4 | **fails** 3.03e-4 |
| TREND | residual against t_dep, all members, per-t_dep means | 3 σ | **fails** 1.7 σ | **fails** 1.8 σ |
| TRENDS | the same, S387 + S400 | 3 σ | pass 6.2 σ | pass 6.7 σ |

RMS, HELD2, HELD1, TREND and TRENDS are the issue's outcome checks: each reads as the data say and none was changed after the records. The first branch of the acceptance (refit holds) is not met; the second is met by TRENDS only.

## Coefficients

| | a | b | c | M₀ |
|---|---|---|---|---|
| frozen (#267, post hoc; #402) | 0.2300 | 0.272 | 0.78 | 0.223086 (h = 0.005), 0.223095 (0.01) |
| refit, M₀ fixed | 0.23102 ± 0.00055 | 0.2466 ± 0.0096 | 0.8226 ± 0.0069 | |
| refit, M₀ free | 0.23101 ± 0.00106 | 0.2456 ± 0.0132 | 0.8254 ± 0.0076 | 0.22309 ± 0.00002 |

The refit moves c by +0.043 (+5.5 %, 6 σ) and b by −0.025 (−2.6 σ); a stays. The frozen relation on these members misses by +1.3e-6 (S267, rms 1.9e-5), +3.5e-5 (S387), +7.1e-5 (S400, +4.8e-5 .. +9.3e-5), as #387 and #400 found.

## Variants (post hoc, reported; they gate nothing)

| set | members | rms (fixed / free) | LO2 max miss | LO1 max miss | trend, all | trend, stall |
|---|---|---|---|---|---|---|
| **P40** (S267 and S387 at h = 0.005, S400 both h) | 40 | 1.97e-5 / 2.11e-5 | 5.9e-5 / 6.8e-5 | 3.4e-4 / 3.0e-4 | 1.7 / 1.8 σ | 6.2 / 6.7 σ |
| P40− (without S400 t_dep = 36, 38, 56) | 34 | 1.86e-5 / 2.02e-5 | 4.1e-5 / 5.1e-5 | 3.3e-5 / 6.4e-6 | 1.9 / 2.0 σ | 20.9 / 22.4 σ |
| ALL (both h, every set) | 58 | 2.13e-5 / 2.16e-5 | 6.0e-5 / 6.4e-5 | 3.4e-4 / 3.0e-4 | 2.3 / 2.3 σ | 7.4 / 7.4 σ |
| H0.005 (one h, all sets) | 29 | 2.11e-5 / 2.11e-5 | 5.8e-5 / 5.8e-5 | 3.0e-4 / 4.2e-4 | 2.5 / 2.5 σ | 10.1 / 10.1 σ |
| H0.01 | 29 | 2.15e-5 / 2.15e-5 | 6.1e-5 / 6.0e-5 | 4.7e-4 / 4.4e-4 | 2.0 / 2.0 σ | 4.4 / 4.3 σ |

In every variant the rms is 1.9e-5 .. 2.2e-5, LO2 misses by 4.1e-5 .. 6.8e-5, the all-member trend is below 3 σ (1.7 .. 2.5) and the stall trend above (4.3 .. 22). The one LO1 within the bar (P40−) has a predictive standard error up to 3e-4 and cond 2.6e7: it
says nothing.

## What the residuals look like (P40, M₀ fixed, h = 0.005)

- S387: −2.8e-5 (t_dep = 22) rising by +1.5e-6 per unit t_dep to −3e-6 (38), a line.
- S400: +3.4e-5 (t_dep = 36), 0 at 40, then rising to +2.5e-5 (56): a bowl, with the two h within 1e-5 of each other except at t_dep = 56 (−1.7e-5 at h = 0.01, +2.5e-5 at 0.005).
- S267: +5.5e-5 (e7), −3.0e-5 .. −4.1e-5 (e9 .. e11), +1.0e-5 (e12); the four B points within 6e-6.

The planted noise of 3e-6 gives rms 3.1e-6 (PLR1): the residuals are structure, not noise, at 2e-5 to 5e-5.

## Discrepancies and caveats (reported, nothing fixed quietly)

- **The first run on the records took the wrong h** for S267 and S387 (`max(hs)`, the coarser 0.01, where the README declares the finer 0.005). I saw its output (`I447-mac/logs/analyze_records_run1_wrong_h.log`: rms 2.04e-5 / 1.93e-5, LO2 6.05e-5 / 6.04e-5, LO1 3.4e-4 / 3.0e-4, trends 1.7 σ / 5.9 σ stall), fixed the selection to the declared one
  (commit 51f425d, nothing else changed) and ran again. The outcome is the same in both. The two single-h variants were not affected.
- "These 22" of #400 are both h, so the 40 = 9 + 9 + 22 mixes h: #267 and #387 at h = 0.005 only. I read "#267's nine" as the nine points of the relation's own post hoc fit (#266's B = 0.025, 0.05, 0.1, 0.125 and #267's δ = 1e-7, 1e-9 .. 1e-12), not the ten stored chains. ALL, H0.005, H0.01 and P40− cover the other readings.
- S267 is the post hoc set (the relation was fitted on it); LO1 on S267 misses by 1.9e-3, reported.
- Before the README I read #401's table of record (r_th, M_start and the plateau of every member at both h), so the plateaus and throat radii were seen; no refit, residual or fold had been computed.
- Mutations ran in development (h = 0.02): five declared, each fires its set (README); `m_off` was blind and is not in the code. At h = 0.02 S400 has 3 members, so LO1 was not meaningful there.

## Proposed text (not applied)

`settled_mass_member.md`, after the #401 paragraph:
> *Update from #447* (`settled_mass_refit40.md`; *numerical evidence*): refitting y = M/r_th − M₀ = a γ₁ + b γ₁² + c ṙ_th by least squares in M over 40 stored members (#267's nine, #387's nine, #400's 22) gives (0.2310, 0.247, 0.823) with rms 2.0e-5 (bar 1e-5).
> Fitted on #267 and corner 1 it predicts corner 2 to 5.9e-5 at worst (bar 2e-5); fitted on corner 2 it predicts corner 1 to 3.4e-4. The residuals trend with t_dep on the stall members, +1.3e-6 per unit (6 σ), and not over all members (1.7 σ).

`critical_ghost.md` §1.3, sub-bullet of the #387 update:
> - *Update from #447*: the three-parameter relation refitted on 40 members leaves rms 2.0e-5, predicts the other restart corner only to 5.9e-5 (bar 2e-5), and its residuals trend with t_dep (stall members, 6 σ).

Paper V, after the sentence on the relation along $B$: none now; the sentence "this is a relation along one family, not a test that the mass depends on the member alone" already covers it. If the relation is quoted with its third parameter, add:
> A refit of the three-parameter form on 40 members does not reach $10^{-5}$ (rms $2\times10^{-5}$) and predicts the other restart corner only to $6\times10^{-5}$.

## Recommended tasks

1. **A fourth term for the relation.** What: add one candidate regressor at a time (ṙ_th γ₁, ṙ_th², γ₁³, r_th − 1) to the refit and fit on corner 1 + #267, predict corner 2, and the reverse. Why: the residuals have structure of 2e-5 to 5e-5 (S387 linear in t_dep, S400 a bowl); a third parameter does not carry it.
   Acceptance (can fail): rms ≤ 1e-5 and both folds ≤ 2e-5 for some single added term, with a planted term recovered to 1e-6; any success is post hoc until task 2. Depends on: this note. Stored runs only.
2. **A third restart corner.** What: chain from #388's restart at a time other than 18 and 34 (for example t = 26), t_dep = 38 .. 56, h = 0.01 and 0.005. Why: every refit so far is fitted on the same members it is judged on, or on a corner it was shaped by; a blind test needs a corner no fit has seen. Acceptance: the frozen refit of task 1 (or this note's) predicts each new member within 2e-5, or the miss is reported.
   Depends on: task 1; new evolution (hours of Mac time).
3. **Apply the proposed text** to the places above after review (coordinator).

## Reproduce

From `notes/wormhole_evolution`, `~/Source/negative-mass/.venv/bin/python`, `NUMBA_NUM_THREADS=1`, with #401's `states_records.json` (`settled_mass_first_law.py states --hs=0.01,0.005 --out=states_records.json`):

    python settled_mass_refit40.py analyze --states=states_records.json --hs=0.01,0.005 --out=DIR      # exit 1: the outcome checks fail

Mutations: `no_speed m0_swap fold_leak fold_swap trend_perm` (`raw I447-mac/scripts/verify_muts.py --workers=1`, declared sets in the README).
