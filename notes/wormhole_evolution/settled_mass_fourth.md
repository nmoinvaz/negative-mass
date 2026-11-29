# A fourth departure quantity in the settled-mass refit's residual (#306)

Code: [settled_mass_fourth.py](settled_mass_fourth.py), importing `settled_mass_eps_scan.py` (#323's readings and loader),
`settled_mass_refit24.py` (#343's routes and planted design) and `settled_mass_projected.py` (#341's projected reading, merged
into this branch from `wip/i341-mode-projected`, `8492d6e`) unchanged. Output of record:
[settled_mass_fourth_output.txt](settled_mass_fourth_output.txt) (`python3 settled_mass_fourth.py analyze --part=record
--json=results.json`, run from `notes/wormhole_evolution`; code `e49644d`; exit 1 by design: 96 checks, 4 post hoc, **63
gating checks fail, all of them outcome checks**, every control and planted check passes; 170 s). The record refuses to start
unless the raw README's line "Stage 2: criteria declared" is committed and pushed. Raw output, with the criteria, the
column, the priors and the mutations written before the record: negative-mass-raw `I306-mac` (README stages 0 to 2 and a
dated section; `controls/`, `dev/`, `dryrun/`, `mutations_dev/`, `record/`). Figure: `I306-mac/record/residuals.svg`, drawn by
`I306-mac/record/graph_residuals.py` from `record/results.json`. Status words as in AGENTS.md: every number below is
*numerical evidence*. No sentence here says a result is new. Units: a = 1, 8πG = 1, D = 4, family G, h = 0.005, ε = 1e-3,
δ = 1e-8, M₀ = 0.223086; M the settled mass, r_th and ṙ_th the throat radius and speed at the departure, γ₁ the first-order
amplitude.

## Answer

**No fourth column meets the issue's bar. The one fixed beforehand, r_th − 1, leaves the fifteen's in-sample maximum at 5.2e-5
(e12) and the leave-one-out maximum at 7.5e-5, against 1e-5 and 2e-5, and it predicts X, Y and T no better than P4.** Its
coefficient over the 30 members is −5.4e-5, a term of 1e-6 in M: on the fifteen (−3.3e-3) it fitted the fifteen's own
structure. No column of the six, under any of five readings, describes the 30 members within 6e-5 in sample; the smallest
best-possible largest error is 6.3e-5 (WJ, t_dep), and e12's roundoff alone is 9.6e-5 (#285).

| acceptance (issue #306) | verdict | numbers (REF, e12 in the fit, unless stated) |
|---|---|---|
| the fourth term is fixed before the held-out points are read | **met** | rule fixed in the raw README before the record; on the fifteen alone it chose `rm1` (score 2.31e-5; P4 7.93e-5, the others 7.97e-5 to 4.20e-4); SEL passes |
| in-sample < 1e-5 on the fifteen | **not met** | 5.23e-5 at e12; 1.58e-5 at e7 without e12 (WJ 4.88e-5, 1.52e-5) |
| leave-one-out < 2e-5 on the fifteen | **not met** | 7.52e-5 at e12; 2.50e-5 at e7 without e12 (WJ 7.02e-5, 2.41e-5) |
| the term tested on N1–N3 | **done, passes, does not discriminate** | +3.2e-7, −1.0e-6, +1.7e-6 (P4 −4.8e-7, −2.2e-6, +1.2e-6, already inside by 28×) |
| X1–X3 (#305) as in-sample points | done | in-sample maximum over the 24 members 9.72e-5 (P4 9.93e-5), over the 30 1.12e-4 (P4 1.12e-4) |
| the static member's rms (#305) | done, post hoc | Spearman rank with the rms: \|γ₁ṙ\| +0.83 (X, Y, Z, T +0.86), \|ṙ\| and ṙ² +0.79 (+0.71), \|r_th − 1\| +0.49 (+0.36), t_dep +0.46 (+0.55) |
| Y1–Y3 (#313) | done | held out: +4.2e-5, +9.4e-5, +7.2e-5 (P4 +2.9e-5, +5.3e-5, +1.8e-5) |
| #314's WJ weighting as a second reading | done | `rm1`: fifteen in-sample 4.88e-5, leave-one-out 7.02e-5; held-out X 1.85e-4, Y 6.8e-5, T 2.8e-4 |
| #343's comment: one column at a time, in-sample, minimax, X from the other 21, with and without e12 | done | table below |

The README's priors held: the issue's bar is not met, the limit is e12's roundoff, and X fails.

## What was run

| run | command (from `notes/wormhole_evolution`) | exit | time |
|---|---|---|---|
| planted and plan checks | `settled_mass_fourth.py controls` (`controls/controls.2.log`, commit `e49644d`; log 1 is an earlier state) | 0 (13 checks) | 19 s |
| development partition (the fifteen and B0 only) | `analyze --part=dev` (`dev/dev.4.log`; logs 1 to 3 are earlier states) | 0 (20 checks) | 55 s |
| mutation runs, development | 20 mutations (`mutations_dev/verify/`) | 20 of 20 MATCH, 0 | two lanes at nice 10 |
| dry run | `analyze --part=dryrun` (the record's code path on the fifteen duplicated; numbers mean nothing) | 1 by design | |
| record | `analyze --part=record --json=results.json` (`record/record.1.log`) | 1 by design (63 outcome checks) | 170 s |
| mutation runs, record | `proj_off`, `lev_off`, `sign_res`, `z_as_t` (`record/mutations/`) | 3 MATCH, `z_as_t.1` DIFFERENT, `z_as_t.2` MATCH | 170 to 175 s each |

## The model, the columns and the rule

P4 is #295's frozen form, y = M/r_th − M₀ = aγ₁ + bγ₁² + c·ṙ_th, plain least squares in y, no intercept, no weights, the
residual M − r_th(M₀ + y). One column is added at a time:

| column | what |
|---|---|
| g3 | γ₁³ |
| v2 | ṙ_th² |
| gv | γ₁ṙ_th |
| rm1 | r_th − 1 |
| m0f | a free M₀ (a constant column) |
| td | t_dep − 13.5, the departure time |

Members: the fifteen (B 4, δ 5, W 3, C 3), N, X, Y (the 24 of #343), #342's Z1–Z3 (route (4.0, 1.0)) and #320's T1–T3 (route
(5.0, 1.0); #320 calls them Z1–Z3), 30 in all. Readings: REF, WJ, REF-V3, WJ-V3 (#323's) and PROJ (#341's e11 and e12 with
the first-order mode projected out). The verdict reading is REF.

**The rule** (fixed beforehand, on the fifteen alone, REF, e12 neither fitted nor scored): the column with the smallest
largest |M − predicted| when B, δ, W and C are left out in turn.

| column | P4 | g3 | v2 | gv | **rm1** | m0f | td |
|---|---|---|---|---|---|---|---|
| score | 7.93e-5 | 7.99e-5 | 9.40e-5 | 8.46e-5 | **2.31e-5** | 7.97e-5 | 4.20e-4 |

`td` cannot be chosen by this rule: it is large only on the δ members (t_dep 11.6 to 21.6; the other 25 are within 13.3 to
13.9), and with δ left out its coefficient is set by noise (planted td recovered by the rule in 8 of 20 seeds on the made-up
design and 16 of 20 on the real one; post hoc, gating nothing).

## Result: the fifteen's fit with `rm1` against P4 (REF, e12 in the fit)

| held-out route | `rm1`, M − predicted | P4 | bar 6e-5 |
|---|---|---|---|
| N1–N3 | +3.2e-7, −1.0e-6, +1.7e-6 | −4.8e-7, −2.2e-6, +1.2e-6 | pass |
| X1–X3 | +9.5e-5, +2.2e-4, +2.0e-4 | +9.0e-5, +2.1e-4, +2.0e-4 | **fail** |
| Y1–Y3 | +4.2e-5, +9.4e-5, +7.2e-5 | +2.9e-5, +5.3e-5, +1.8e-5 | **fail** |
| Z1–Z3 | +2.9e-5, +5.8e-5, +4.7e-5 | largest 5.2e-5 | pass (Z2 at 5.8e-5) |
| T1–T3 | +9.3e-5, +2.9e-4, +3.1e-4 | +7.9e-5, +2.5e-4, +2.6e-4 | **fail** |

`rm1` is no better than P4 on any of X, Y, Z, T. Under the other four readings the same form misses X, Y and T the same way
(largest per route, `rm1`, X / Y / T: WJ 1.85e-4, 6.8e-5, 2.8e-4; WJ-V3 1.85e-4, 6.9e-5, 2.8e-4; REF-V3 2.2e-4, 9.5e-5,
3.1e-4; PROJ 2.0e-4, 8.4e-5, 2.8e-4).

The coefficient of `rm1` moves with the members it is fitted to:

| set | members | d4 (REF, e12 in) | term in M, d4 × max\|(r_th − 1) r_th\| |
|---|---|---|---|
| S15 | the fifteen | −3.30e-3 | |
| S24 | + N, X, Y | −2.91e-3 | |
| S30 | + Z, T | −5.44e-5 | −1.07e-6 |

Z and T alone take it from −2.9e-3 to −5.4e-5. The column is the prior alternative: a term that explains the fifteen and
vanishes on the 30.

## The 24 and the 30, one column at a time (REF; #343's comment)

Largest |M − predicted| in sample, best possible (minimax) and X1–X3 predicted by the other 21, e12 in the fit, then e12 out.

| column | S24 in-sample | S24 minimax | X from 21 | S30 in-sample | S30 minimax | S30 leave-route-out |
|---|---|---|---|---|---|---|
| P4 | 9.93e-5 / 5.99e-5 | 7.00e-5 / 5.07e-5 | 1.78e-4 / 1.54e-4 | 1.12e-4 / 1.03e-4 | 8.49e-5 / 7.18e-5 | 1.65e-4 / 1.65e-4 |
| g3 | 9.83e-5 / 5.86e-5 | 6.98e-5 / 5.05e-5 | 1.77e-4 / 1.54e-4 | 1.11e-4 / 1.01e-4 | 8.43e-5 / 7.09e-5 | 1.66e-4 / 1.66e-4 |
| v2 | 6.08e-5 / 4.88e-5 | 4.43e-5 / 3.58e-5 | 6.24e-5 / 6.00e-5 | 1.18e-4 / 1.07e-4 | 7.47e-5 / 6.97e-5 | 2.01e-4 / 1.89e-4 |
| gv | 9.75e-5 / 6.10e-5 | 7.00e-5 / 5.06e-5 | 1.79e-4 / 1.54e-4 | 1.09e-4 / 1.02e-4 | 8.37e-5 / 7.17e-5 | 2.02e-4 / 2.02e-4 |
| rm1 | 9.72e-5 / 5.44e-5 | 6.09e-5 / 4.20e-5 | 1.64e-4 / 1.36e-4 | 1.12e-4 / 1.03e-4 | 8.18e-5 / 7.05e-5 | 1.69e-4 / 1.66e-4 |
| m0f | 9.82e-5 / 5.83e-5 | 7.00e-5 / 5.06e-5 | 1.76e-4 / 1.54e-4 | 1.11e-4 / 1.01e-4 | 8.48e-5 / 7.17e-5 | 1.65e-4 / 1.65e-4 |
| td | 5.71e-5 / 5.69e-5 | 4.69e-5 / 4.69e-5 | 1.14e-4 / 1.22e-4 | 9.79e-5 / 9.81e-5 | 7.14e-5 / 7.14e-5 | 3.46e-4 / 3.46e-4 |

- On the 24 two columns reach the bar in sample with e12 in: `v2` (6.08e-5, just above; PROJ 4.95e-5) and `td` (5.71e-5).
  Only `v2` predicts X from the other 21 near the bar (+5.3e-5, +5.3e-5, +6.2e-5; without e12 +5.2e-5, +6.0e-5, +5.1e-5).
- On the 30 neither survives. `v2` has the largest in-sample maximum (1.18e-4, at T3) and its leave-route-out is 2.0e-4 at X.
  Its coefficient changes by 12 % from S24 (+22.7) to S30 (+20.1) while the in-sample maximum doubles. Whether the 24's
  coefficients predict Z and T was not computed.
- `td` has the smallest in-sample maximum on the 30 (9.79e-5, at T2; e12 is +1.2e-5 in it). Its term reaches +1.5e-4 in M at
  e12 (t_dep 21.6), the column is large only on the five δ members, and leaving the δ route out it predicts the route to
  3.5e-4. Its coefficient is set by the δ members, e12 above all, so it cannot be told from e12's roundoff here.
- No minimax over the 30 is within 6e-5 under any column or reading. The smallest is 6.31e-5 (WJ and WJ-V3, `td`, e12 in or
  out), then 6.45e-5 (WJ-V3 `gv`, e12 out). The smallest in-sample maximum is 7.59e-5 (WJ-V3, `td`).
- The static fit's rms (#305, 1.5e-4 and 2.1e-4 on X) is a post hoc lead only: it ranks most with |γ₁ṙ_th| (Spearman +0.83
  over the 30, +0.86 over X, Y, Z, T) and ṙ_th² (+0.79, +0.71), and less with r_th − 1 (+0.49, +0.36) or t_dep (+0.46, +0.55).

## Controls and mutations

Controls (record, all pass): CFG (the frozen P4, the bar, the nine routes), FRZ, CTRL323 (#323's numbers through this code,
20), CTRL341 and CTRL341P (#341's e7–e12 predictions), CTRL343 (104 numbers), CTRL342 (Z predicted by P4 as #342 printed),
CTRL320 (T's 15 printed numbers), CTRL323R (36), LEV342 (leverage 0.1090, 0.5171, 0.7124), SEL, MMX and MMX_REAL (the linear
program equals an exhaustive search to 1e-9 and 2e-16). Planted: PL_EXACT (coefficients return to 1e-9, residuals to 1e-12, with
P4 leaving 1e-4 in sample), PL_OFF (an independent implementation agrees to 1e-14 with offsets on X and e12), PL_SEL and
PL_SEL_REAL (the rule recovers each of g3, v2, gv, rm1, m0f in 20 of 20 seeds at noise 1e-5).

Mutations: 20 on the development partition, each newly firing exactly its declared set (20 of 20 MATCH; effects computed
first in `mutations_dev/sweep2`, declared in `MUTATIONS`, then verified). Four of them (`proj_off`, `lev_off`, `sign_res`,
`z_as_t`) act through members the development partition does not read, so their dev sets are empty or small (`sign_res`:
PL_OFF); they were rerun on the record, where the record-only controls can fire:

| mutation | declared to fire | observed |
|---|---|---|
| `proj_off` | CTRL341P | CTRL341P: MATCH |
| `lev_off` | CTRL342, LEV342 | CTRL342, LEV342: MATCH |
| `sign_res` | CTRL320, CTRL323R, CTRL341, CTRL341P, CTRL342, CTRL343 | the six: MATCH |
| `z_as_t` | CTRL320, CTRL342, LEV342 | `z_as_t.1`: nothing (DIFFERENT, the mutation was blind); `z_as_t.2`: the three (MATCH) |

- **Not independent of #323, #341, #342, #343 and #320.** The readings, the loader and the form are imported, and every
  CTRL reproduces their printed numbers; the planted checks share only the least-squares code. The minimax is checked against an
  exhaustive search.
- **Post hoc, gating nothing.** `PL_SEL_TERM`, the selection rule on a planted column of largest term 2e-4 in M, fails: g3 is
  recovered in 7 of 20 seeds (v2 20, gv 19, rm1 20, m0f 20). The cause was not investigated. The rule chose `rm1` on the real
  fifteen with a score 3.5× below the next column's (2.31e-5 against 7.97e-5), and `PL_SEL_REAL` recovers rm1 in 20 of 20.

## Error bars (kept separate, not mixed)

| kind | what | size | what it is |
|---|---|---|---|
| value | each member's M, r_th, ṙ_th, γ₁ | one deterministic run per member | no spread |
| roundoff | e12's residual under ulp-noise (#285) | 9.6e-5 | one standard deviation over eight realizations; the 24's in-sample 9.9e-5 (P4) is of that size, the fifteen's 5.2e-5 below it |
| fit choices | the five readings | rm1 in-sample on the fifteen 4.9e-5 to 5.2e-5 (PROJ 1.8e-5 with e12 projected) | a spread over readings, not a standard error |
| fit | plain least squares, no standard errors | | |
| estimator | the minimax over the 30 | 6.3e-5 to 8.5e-5 | the best possible largest error at any coefficients, an exact linear program |

`PROJ` takes e12's first-order mode out (#341): `rm1` then has fifteen in-sample 1.81e-5 and leave-one-out 2.82e-5 with e12
and 1.66e-5, 2.63e-5 without, still above 1e-5 and 2e-5, so the bar is not met under the third reading either.

## What this says, and does not

- *Shown (numerical evidence):* r_th − 1, chosen before any held-out member was read, does not meet the issue's bar on the
  fifteen under any reading, and predicts X, Y, Z and T no better than P4 (X +2.2e-4, T +3.1e-4 at the worst member).
- *Shown:* with the fifteen's term in r_th − 1 (−3.3e-3) the fifteen's maximum falls to 5.2e-5 in sample, but over 30 members the
  coefficient is −5.4e-5. The term describes the fifteen and not the routes.
- *Shown:* adding one column to P4 does not describe 30 members within 6e-5 under any reading, in sample or best possible; the
  smallest best possible is 6.3e-5, not far above the bar, and e12's roundoff (9.6e-5) exceeds it.
- *Not shown:* that a fourth term exists. The leads are post hoc and weak: ṙ_th² predicts X from the other 21 near the bar and
  does not survive Z and T; t_dep has the smallest 30-member maximum and is the δ route's offset.
- *Not shown:* that two columns together, or a different functional form, would reach the bar. No such test was run; the 30
  members and e12's roundoff limit what a larger model can be told from noise.
- *Credit:* the form, P4 and the fifteen are #295's; X is #305's, Y #313's, Z #342's and T #320's; the readings are #314's,
  #317's and #323's; the 24-member refit and its minimax are #343's; e12's roundoff is #285's; the projected reading is #341's.
  This task adds the six columns, the selection rule and the 30-member tables.

## Discrepancies, reported

1. **The `z_as_t` mutation was blind as declared.** It swapped the Z and T specs together with their names, so each member kept
   its data under its own name and nothing fired (`record/mutations/z_as_t.1.log`, DIFFERENT, exit 1). The defect was the
   mutation's, not a check's or the record's. Fixed in `d98486a`; `z_as_t.2.log` fires CTRL320, CTRL342 and LEV342, MATCH. The
   README has a dated section. The record ran at `e49644d`; `d98486a` changes only that mutation's branch.
2. **The planted selection check's first amplitude was replaced before the record.** A planted column with largest term 2e-4 in M
   recovered g3 in 7 of 20 seeds; the amplitude was redefined as what P4 leaves in sample (1e-4), and the first definition
   stays as the post hoc `PL_SEL_TERM`, which fails. `PL_SEL` and `PL_SEL_REAL` pass under the redefinition. The redefinition
   was made after seeing the failure, on planted data, before any held-out member was read.
3. **The dry run's mutation runs show `PL_SEL_TERM` as newly fired** when run without `--baseline`; it fails in every run and
   the baseline removes it. Reported, nothing changed.
4. **The prior held.** The README predicted the bar not met, e12's roundoff as the limit, and `HO_X` failing; all three occurred.
5. **The loaded host.** The record ran at load above 50 on 10 cores (nice 10, at most two processes); the numbers are
   deterministic and do not depend on it, the times do.

## Stale or conflicting text found (for the coordinator; none was edited)

None contradicted. `critical_ghost.md` §1.3's "Update from #343" gives e12's pull as "about one roundoff standard deviation"
and does not list what a fourth column does; it gains one bullet below.

## Proposed text (for the coordinator; none applied)

**`critical_ghost.md` §1.3**, after the "Update from #320" bullet:

> - *Update from #306* (`wormhole_evolution/settled_mass_fourth.md`; *numerical evidence*):
>   - One column was added to P4 at a time (γ₁³, ṙ_th², γ₁ṙ_th, r_th − 1, a free M₀, t_dep), over the 30 members read at
>     ε = 1e-3 (the 24, #342's Z and #320's T), under five readings. The fourth term was chosen on the fifteen alone, before N, X,
>     Y, Z, T were read: r_th − 1.
>   - On the fifteen it leaves 5.2e-5 in sample and 7.5e-5 leave-one-out, against the issue's 1e-5 and 2e-5, and its coefficient
>     falls from −3.3e-3 (fifteen) to −5.4e-5 (30 members). It predicts X, Y and T to the same misses as P4 (X +2.2e-4, T +3.1e-4).
>   - No column describes the 30 within 6e-5 in sample or at the best possible coefficients (smallest 6.3e-5). ṙ_th² predicts X
>     from the other 21 to 6.2e-5 and does not survive Z and T; t_dep is carried by the δ route's five members.

**Paper V**, `paper/5-ellis-threshold/main.tex`, after the sentence ending "(\texttt{notes/wormhole\_evolution/settled\_mass\_refit24.md})." and before the $D=5$
paragraph:

> Adding one more quantity of the departure to the form, one at a time among $\gamma_1^3$, $\dot r_{\rm th}^2$,
> $\gamma_1\dot r_{\rm th}$, $r_{\rm th}-1$, a free $M_0$ and the departure time, does not close the gap. The term chosen on the
> first fifteen members alone, $r_{\rm th}-1$, leaves $5.2\times10^{-5}$ in sample against the $10^{-5}$ asked for, and its
> coefficient falls from $-3.3\times10^{-3}$ over those fifteen to $-5.4\times10^{-5}$ over thirty members. With any one term
> added, the thirty are not described within the bar, in sample or at the best possible coefficients; the smallest best possible
> largest error is $6.3\times10^{-5}$ (\texttt{notes/wormhole\_evolution/settled\_mass\_fourth.md}).

`paper_numbers.py` would check 5.23e-5, 7.52e-5, 5.44e-5 and 6.31e-5 from the output, and −3.30e-3 from `results.json` (in the raw folder).

## Limits

- One point (D = 4, family G, ε = 1e-3, h = 0.005), one machine (the Mac), stored runs only; nothing was evolved.
- Plain least squares, no standard errors; the 6e-5 bar is #296's. The readings differ in the throat speed, not in the data.
- 30 members on nine routes. Left out in turn (e12 in), the δ route misses the bar under every column (1.3e-4 to 3.5e-4) and so
  does T (1.3e-4 to 1.7e-4); any new term has to explain those, and e12's roundoff limits the first.
- Criteria are not loosened. The 63 failed checks are reported results.

## Recommended tasks

1. *e12's roundoff against the 30-member fits.* What: read #285's eight ulp-noise realizations of e12 (`I285-mac`, `I285-win`;
   `settled_mass_rn.md` says they are in `runs/`) as the departure quantities (γ₁, r_th, ṙ_th, t_dep, M), and refit P4 and the six
   columns over the 30 with each realization in turn. Why: the 30-member in-sample maximum (1.12e-4) is at e12, the same size as
   its roundoff (9.6e-5); a statement about any fourth column needs that scatter measured on the fit, not quoted. Acceptance (can
   fail): the sd over the eight realizations of the in-sample maximum is ≤ 1e-5 for P4, or the realization dependence of each
   column's in-sample maximum and minimax is tabulated; and at least one column's minimax over the 30 is ≤ 6e-5 in some
   realization, or none is and the smallest is reported (6.31e-5 now). Dependencies: #285's stored runs; this note.
2. *Is the `t_dep` term the δ route's offset or a property of the family?* What: evolve W2 and C2 again at δ = 1e-10 (t_dep rises
   by about 4, by the members' own relation t_dep ≈ 13.6 + 2 (−log₁₀δ − 8); first check that no stored run is at that δ), and read
   their departures. Why: the `td` fit over the 30 puts +1.9e-5 in M per unit of t_dep, so each member's residual M − P4 should
   rise by about +7.7e-5 against its δ = 1e-8 partner (W2, C2) if the term belongs to the family, and by 0 ± 1e-5 if it is e12's
   and the δ route's offset (#285: roundoff scatter 1e-5 at δ = 1e-11). Acceptance (can fail): both rises are within 3e-5 of
   +7.7e-5 (term true) or both within 3e-5 of 0 (term false); anything between, or one of each, is reported as neither. It needs
   new runs, so the coordinator decides. Dependencies: this note; the family-G run code.
3. *`ṙ²` and `t_dep` together, frozen, against the task-2 members.* What: fit P4 + `v2` + `td` over the 30, freeze it, and
   predict the task-2 members and the six held-out of any later route. Why: `v2` nearly describes the 24 (6.1e-5, PROJ 4.95e-5)
   and `td` has the smallest in-sample maximum on the 30; the pair has not been tested, and the 30 members have all been read for
   these two leads, so they are in sample for it. Acceptance (can fail): the frozen pair predicts each new member within 6e-5
   and better than P4 does on the same members. Dependencies: task 2's members; this note; the pair declared in the README
   before they are read.

## Files

`settled_mass_fourth.py` (commands `controls`, `analyze`; `--part=dev|dryrun|record`, `--mutate=`, `--baseline=`, `--json=`),
`settled_mass_fourth_output.txt` (= `I306-mac/record/record.1.log`), this note; raw `negative-mass-raw/I306-mac`: `README.md`
(stages 0 to 2 and the dated section), `controls/`, `dev/`, `dryrun/`, `mutations_dev/`, `lane.sh`, `record/` (`record.1.log`,
`results.json`, `mutations/`, `graph_residuals.py`, `data_graphs.py`, `graph_residuals.out.txt`, `residuals.svg`).
