# Does the frozen form P4 describe all 24 settled-mass members, and does it predict a route it was not fitted to? (#343)

Code: [settled_mass_refit24.py](settled_mass_refit24.py), a driver that imports #323's `settled_mass_eps_scan.py` (the readings REF, WJ and their V3
variants, the printed table it is controlled against) and through it #314's `settled_mass_speed.py` and #296's `settled_mass_eps.py`, unchanged.
Stored runs only; nothing is evolved.
Output of record: [settled_mass_refit24_output.txt](settled_mass_refit24_output.txt) (`settled_mass_refit24.py analyze --part=record` from this
directory, with the raw clone beside the checkout; exit 1: 83 checks, **33 gating fail, all of them outcome checks** (P24, PX21, PLO); the 11 controls
and planted checks pass).
Raw output, with the criteria, the planted cases and the mutations declared before any fit that holds X was read: negative-mass-raw `I343-mac`
(README stages 1 and 2, `dev/`, `record/`).
Status words as in AGENTS.md: every number is *numerical evidence*. No sentence here says a result is new. Units: a = 1 is the throat radius of the
initial static wormhole, 8πG = 1, D = 4, h = 0.005, δ = 1e-8, ε = 1e-3, M₀ = 0.223086, bar 6e-5.

## Answer

**No. At ε = 1e-3 no (a, b, c) makes P4 describe all 24 members within 6e-5: the best possible largest error is 7.0e-5 (REF; 6.04e-5 for WJ), and the
least-squares fit has 9.9e-5, at e12. P4 over the 21 members that are not X misses X1–X3 by +7.7e-5, +1.78e-4, +1.60e-4 (REF), and by at least 1.3e-4 at
its largest under every reading, with and without e12.**
Without e12 the other 23 members can be described (least squares 5.99e-5, best possible 5.07e-5, REF), but only with c = 0.709, 7.5 % below the fifteen's
0.766, and X is still not predicted from the 20 that are neither X nor e12 (+7.0e-5, +1.54e-4, +1.24e-4).
Leaving out one route at a time, B, W, N and C are predicted within the bar (largest 3.1e-5, 2.9e-5, 3.8e-5, 5.9e-5, REF with e12; B 4.4e-5 without); Y is at the bar (6.02e-5, 6.42e-5
without e12; 5.45e-5 and 5.81e-5 under WJ); δ misses by 1.48e-4 (e12, and e10, e11 by 6.1e-5, 8.6e-5) and X by 1.78e-4.

M − predicted, REF, bar 6e-5 (e12 in the fit set; the readings and the fits are described below):

| fit | n | a | b | c | M − predicted (in-sample maximum for ALL) |
|---|---|---|---|---|---|
| fifteen (#323, #295) | 15 | +0.22963 | +0.28342 | +0.76577 | X1–X3 +9.00e-05, +2.13e-04, +1.98e-04 (in-sample 5.51e-05) |
| ALL | 24 | +0.22917 | +0.29798 | +0.71565 | in-sample maximum **9.93e-05** (e12); LOO 1.18e-04 |
| X21 = LO_X | 21 | +0.22966 | +0.28509 | +0.75462 | X1 +7.69e-05, X2 +1.78e-04, X3 +1.60e-04 |
| LO_B | 20 | +0.22945 | +0.29333 | +0.71445 | B0.025 −5.65e-06, B0.05 −2.24e-05, B0.1 −3.12e-05, B0.125 +3.08e-05 |
| LO_δ | 19 | +0.22744 | +0.32150 | +0.69784 | e7 −2.67e-05, e9 +3.32e-05, e10 +6.11e-05, e11 +8.59e-05, e12 +1.48e-04 |
| LO_W | 21 | +0.22938 | +0.29436 | +0.71494 | W1 −1.61e-05, W2 −1.84e-05, W3 +2.86e-05 |
| LO_C | 21 | +0.22939 | +0.29615 | +0.71691 | C1 −2.58e-05, C2 −5.88e-05, C3 −4.41e-05 |
| LO_N | 21 | +0.22938 | +0.29516 | +0.71542 | N1 −2.10e-05, N2 −3.83e-05, N3 −2.83e-06 |
| LO_Y | 21 | +0.22902 | +0.30176 | +0.71326 | Y1 +7.44e-07, Y2 −2.27e-05, Y3 −6.02e-05 |

The same without e12 (e12 out of the fit set; its own residual is in the last column):

| fit | n | a | b | c | M − predicted | e12 |
|---|---|---|---|---|---|---|
| ALL | 23 | +0.22849 | +0.30721 | +0.70870 | in-sample maximum 5.99e-05 (X2); LOO 8.82e-05 | +1.18e-04 |
| X21 = LO_X | 20 | +0.22903 | +0.29504 | +0.74313 | X1 +7.01e-05, X2 +1.54e-04, X3 +1.24e-04 | +8.26e-05 |
| LO_B | 19 | +0.22871 | +0.30300 | +0.70647 | B0.025 −4.34e-06, B0.05 −1.75e-05, B0.1 −1.75e-05, B0.125 +4.44e-05 | +1.20e-04 |
| LO_δ | 19 | +0.22744 | +0.32150 | +0.69784 | the same fit as with e12 | in the row |
| LO_W | 20 | +0.22867 | +0.30389 | +0.70813 | W1 −1.24e-05, W2 −1.09e-05, W3 +3.15e-05 | +1.18e-04 |
| LO_C | 20 | +0.22872 | +0.30508 | +0.71021 | C1 −2.17e-05, C2 −4.91e-05, C3 −3.70e-05 | +1.11e-04 |
| LO_N | 20 | +0.22869 | +0.30445 | +0.70856 | N1 −1.70e-05, N2 −2.92e-05, N3 +3.16e-06 | +1.15e-04 |
| LO_Y | 20 | +0.22830 | +0.31169 | +0.70628 | Y1 +3.65e-06, Y2 −1.90e-05, Y3 −6.42e-05 | +1.20e-04 |

Largest |M − predicted| over the fit's group, all four readings (bold: beyond 6e-5; ALL is the in-sample maximum over its fit set):

| reading | e12 | ALL | X21 = LO_X | LO_B | LO_δ | LO_W | LO_C | LO_N | LO_Y |
|---|---|---|---|---|---|---|---|---|---|
| REF | with | **9.93e-05** | **1.78e-04** | 3.12e-05 | **1.48e-04** | 2.86e-05 | 5.88e-05 | 3.83e-05 | **6.02e-05** |
| REF | without | 5.99e-05 | **1.54e-04** | 4.44e-05 | **1.48e-04** | 3.15e-05 | 4.91e-05 | 2.92e-05 | **6.42e-05** |
| WJ | with | **8.95e-05** | **1.63e-04** | 2.36e-05 | **1.37e-04** | 2.97e-05 | 5.29e-05 | 2.56e-05 | 5.45e-05 |
| WJ | without | 5.20e-05 | **1.32e-04** | 2.13e-05 | **1.37e-04** | 3.23e-05 | 4.66e-05 | 1.72e-05 | 5.81e-05 |
| REF-V3 | with | **9.95e-05** | **1.79e-04** | 3.09e-05 | **1.49e-04** | 2.82e-05 | 5.84e-05 | 3.79e-05 | **6.04e-05** |
| REF-V3 | without | **6.06e-05** | **1.56e-04** | 4.38e-05 | **1.49e-04** | 3.12e-05 | 4.86e-05 | 2.87e-05 | **6.44e-05** |
| WJ-V3 | with | **8.97e-05** | **1.64e-04** | 2.33e-05 | **1.37e-04** | 2.94e-05 | 5.33e-05 | 2.52e-05 | 5.46e-05 |
| WJ-V3 | without | 5.23e-05 | **1.32e-04** | 2.08e-05 | **1.37e-04** | 3.19e-05 | 4.70e-05 | 1.68e-05 | 5.83e-05 |

| acceptance (issue #343) | verdict | numbers |
|---|---|---|
| planted data of #314's PPRED through the same code first | **met** | PPRED passes with #314's criterion unchanged (coefficients 5.6e-15, planted miss 0, c × 0.8 misses 4.09e-4, displaced point's LOO error 1.00e-4); PL_EXACT, PL_OFF, MMX pass (raw README stage 1) |
| in-sample maximum over the 24 at most 6e-5, and X predicted from the 21 within 6e-5; or the residuals reported, with and without e12 | **not met as stated; residuals reported** | P24: 5 of 8 fail (all four with e12: 9.93e-5, 8.95e-5, 9.95e-5, 8.97e-5; REF-V3 without e12 6.06e-5); PX21: 8 of 8 fail (1.32e-4 to 1.79e-4); tables above |
| each check has a `--mutate=` whose effect is computed before it is declared | **met** | 15 mutations, effects computed on the development partition, all MATCH; record: 15 of 15 MATCH, the seven declared CTRL323R expectations included (`record/mut_lane1/`, `record/mut_lane2/`) |

The leave-one-route-out verdicts, 56 checks: 20 fail (δ 8 of 8, X 8 of 8, Y 4 of 8: REF and REF-V3, with and without e12); the other 36 pass.

## What is read, and the fits

Readings at ε = 1e-3 (the departure of |odd|/r = 1e-3), from `settled_mass_eps_scan.reading_sets` (imported): REF (#266's `member_at`, #267's
`speed_at`), WJ (#314's joint fit of (r_th, s_th), the speed REF's), and each with B0's reading at the same ε subtracted (V3, #296). REF is the headline.
Form: P4 of #295, y = M/r_th − M₀ = aγ₁ + bγ₁² + c·ṙ_th, M₀ = 0.223086 fixed, plain least squares, no intercept, no weights (`s3.fit`).
Members: B0.025, B0.05, B0.1, B0.125 (B); e7, e9, e10, e11, e12 (δ = 1e-7, 1e-9 to 1e-12 at B = 0.1); W1–W3; C1–C3 (these 15 are #295's fifteen);
N1–N3 (#295); X1–X3 (#305); Y1–Y3 (#313). "e12" is the δ = 1e-12 member.
Fits: ALL (all 24, or 23 without e12), X21 (the 21, or 20, that are not X1–X3, predicting X), LO_r (the members outside route r predicting r), for
r = B, δ, W, C, N, X, Y. X21 and LO_X are the same fit; LO_δ with and without e12 is the same fit (e12 is in the route left out). 18 fits per reading, 72 in all.

## Where the misfit sits

In-sample M − predicted of the 24-member fit, REF, ×1e-6 (with e12 / without e12; e12's entry without it is out of sample; bar 60):

| route | members |
|---|---|
| B | B0.025 −4.7 / −3.5, B0.05 −19.4 / −14.8, B0.1 −28.5 / −16.7, B0.125 +23.5 / +33.5 |
| δ | e7 −44.3 / −37.4, e9 −4.9 / +10.0, e10 +17.5 / +34.6, e11 +38.5 / +57.1, **e12 +99.3** / +118.5 |
| W | W1 −13.8 / −10.5, W2 −16.3 / −9.6, W3 +23.5 / +26.0 |
| C | C1 −23.9 / −19.8, C2 −52.7 / −43.3, C3 −36.3 / −30.1 |
| N | N1 −18.8 / −15.0, N2 −34.4 / −26.0, N3 −2.8 / +2.3 |
| X | X1 +37.1 / +36.1, **X2 +67.3** / +59.9, X3 +31.3 / +13.8 |
| Y | Y1 +1.0 / +3.5, Y2 −18.2 / −15.1, Y3 −49.2 / −52.5 |

- **The 24-member fit absorbs X at the cost of c and of e12.** X1–X3 are +37, +67, +31 in-sample, against +90, +213, +198 under the fifteen's fit. c falls from
  0.766 to 0.716 (0.709 without e12), a = 0.2296 → 0.2292 and b = 0.283 → 0.298, and e12 goes from +55 (#323's fifteen) to +99 in-sample.
  Two members are beyond the bar in-sample: e12 and X2.
- **X and e12 pull c in opposite directions.** Adding X lowers c by 0.039 (21 → 24) or 0.034 (20 → 23): 4.6 to 5.2 %. Adding e12 raises it by 0.011 (20 → 21) or 0.007 (23 → 24): 1.0 to 1.5 %.
  Together, with three parameters, the largest error cannot go below 7.0e-5 (REF); without e12 it can (5.07e-5).
- **The δ route drifts monotonically.** Predicted from the other 19, e7, e9, e10, e11, e12 miss by −2.7e-5, +3.3e-5, +6.1e-5, +8.6e-5, +1.48e-4: in the order
  of decreasing δ, under every reading (WJ: −1.4e-5, +3.5e-5, +5.9e-5, +8.1e-5, +1.37e-4; the V3 readings differ from these by at most 1e-6). e12 is the largest, not the only one near the bar.
  The in-sample column shows the same order (−44, −5, +18, +39, +99).
- **X is far from the others in the design.** The leverage of the predicted members in their fits (a(AᵀA)⁻¹aᵀ in y, not #305's normalization) is 0.14, 0.96,
  1.45 for X1–X3, at most 0.38 for every other predicted member. X is predicted from the others at 1.3e-4 to 1.8e-4 at its largest (1.2e-4 to 1.5e-4 at X3 and X2 without e12), the other routes at 6.4e-5 or less except δ.
- **Margins of the three marginal verdicts are inside the reading's reproducibility.** P24_REF_noe12 (5.988e-5, passes), PLO_Y_REF_with (6.02e-5, fails) and
  PLO_C_REF_with (5.88e-5, passes) lie within 1.2e-6 of the bar, less than the roundoff realization of M (≤ 2.1e-6, #283, #295, not remeasured), and WJ's
  best possible largest error over the 24 (6.044e-5) is 4.4e-7 beyond it. They are reported as declared, not as decided.

The best possible largest error (the minimax: the smallest largest |M − predicted| at any (a, b, c), M₀ fixed; linear program, checked against an exhaustive
search over four-member active sets, which agree to 6.5e-18; 16 sets):

| reading | e12 | ALL: minimax | ALL: least squares | X21: minimax | X1, X2, X3 at the X21 set's minimax coefficients |
|---|---|---|---|---|---|
| REF | with | 7.003e-05 (n 24) | 9.925e-05 | 4.211e-05 (n 21) | +8.02e-05, +1.93e-04, +1.89e-04 |
| REF | without | 5.066e-05 (n 23) | 5.988e-05 | 3.421e-05 (n 20) | +6.03e-05, +1.27e-04, +9.21e-05 |
| WJ | with | 6.044e-05 (n 24) | 8.947e-05 | 4.239e-05 (n 21) | +2.72e-05, +1.16e-04, +1.64e-04 |
| WJ | without | 4.229e-05 (n 23) | 5.204e-05 | 3.522e-05 (n 20) | +9.06e-06, +5.64e-05, +7.69e-05 |
| REF-V3 | with | 7.003e-05 (n 24) | 9.953e-05 | 4.211e-05 (n 21) | +7.84e-05, +1.93e-04, +1.89e-04 |
| REF-V3 | without | 5.066e-05 (n 23) | 6.062e-05 | 3.421e-05 (n 20) | +5.86e-05, +1.27e-04, +9.22e-05 |
| WJ-V3 | with | 6.044e-05 (n 24) | 8.971e-05 | 4.239e-05 (n 21) | +2.57e-05, +1.16e-04, +1.64e-04 |
| WJ-V3 | without | 4.229e-05 (n 23) | 5.233e-05 | 3.522e-05 (n 20) | +7.63e-06, +5.64e-05, +7.69e-05 |

So even the coefficients that fit the 21 (or 20) best predict X no better than the least-squares ones (+1.9e-4 at X2, X3 with e12), except under WJ without
e12, where X3 alone (+7.7e-5) is beyond the bar. The two sets are not described by one triple under REF.

Post hoc (declared in the raw README, gates nothing): the ALL and X21 fits at the other thresholds of #323's grid, in-sample maximum of ALL (with e12 /
without e12) and the largest miss at X from the 21 (20):

| ε | reading | ALL with e12 | ALL without e12 | X21 with e12 | X21 without e12 |
|---|---|---|---|---|---|
| 2e-3 | REF | 1.26e-04 | 6.92e-05 | 1.90e-04 | 1.43e-04 |
| 2e-3 | WJ | 1.16e-04 | 6.72e-05 | 1.93e-04 | 1.50e-04 |
| 2e-3 | REF-V3 | 1.27e-04 | 6.99e-05 | 1.92e-04 | 1.45e-04 |
| 2e-3 | WJ-V3 | 1.17e-04 | 6.79e-05 | 1.95e-04 | 1.52e-04 |
| 5e-3 | REF | 2.23e-04 | 5.58e-05 | 1.93e-04 | 1.09e-04 |
| 5e-3 | WJ | 2.02e-04 | 5.55e-05 | 1.90e-04 | 1.15e-04 |
| 5e-3 | REF-V3 | 2.29e-04 | 5.97e-05 | 2.11e-04 | 1.26e-04 |
| 5e-3 | WJ-V3 | 2.07e-04 | 5.91e-05 | 2.07e-04 | 1.31e-04 |
| 1e-2 | REF | 3.83e-04 | 1.65e-04 | 9.86e-05 | 8.78e-05 |
| 1e-2 | WJ | 3.38e-04 | 1.54e-04 | 8.99e-05 | 8.03e-05 |
| 1e-2 | REF-V3 | 4.04e-04 | 4.79e-05 | 1.85e-04 | 1.00e-04 |
| 1e-2 | WJ-V3 | 3.58e-04 | 4.81e-05 | 1.80e-04 | 1.06e-04 |

At no ε of #323's grid is X predicted within 6e-5 from the 21 or 20, with or without e12 (smallest 8.0e-5). The 23 members without e12 are described within 6e-5 in-sample at
5e-3 (all four readings, 5.6e-5 to 6.0e-5) and at 1e-2 under the two V3 readings (4.8e-5), and not at 2e-3 (6.7e-5 to 7.0e-5); with e12 in the fit the in-sample error grows from 9.9e-5 at 1e-3 to 4.0e-4 at 1e-2.

## Error bars and defects (kept separate)

| kind | what | size |
|---|---|---|
| reading choice | the spread of each table entry over the four readings | ALL with e12 8.95e-5 to 9.95e-5; X21 1.32e-4 to 1.79e-4; LO_δ 1.37e-4 to 1.49e-4; LO_Y 5.45e-5 to 6.44e-5 |
| roundoff realization | M of the earlier members | ≤ 2.1e-6 (#283, #295; not remeasured) |
| reading, interpolation and speed window | planted pairs in #323 (not remeasured here) | r_th up to 2.6e-5 (at 2e-3; not given at 1e-3), the speed's window 2.0e-6 at 1e-3 |
| the fits | single deterministic least-squares and linear-program solutions on the stored readings | no spread; the minimax is exact for the readings as read |

No threshold was changed after any data was seen. The mutations' record-only expectations and the one defect of mine are below.

Defects and discrepancies, all mine, none changing a declared criterion:

- **The prior for W was wrong.** The README's prior said leaving W out misses by more than 6e-5. In the 24 it is 2.9e-5 (REF). The development partition's leave-W-out of the fifteen
  alone misses W3 by +8.6e-5; that miss falls once N, X, Y are in the fit set (c 0.766 → 0.715).
- **The driver was edited once after the first development pass** (PLAN gained the X21 = LO_X identity, the output gained the by-route in-sample maxima and the minimax over the X21 set; no check id
  changed). The development baseline, the 15 development mutations and the controls were rerun on the final code; a half-done dry-run mutation pass was stopped by its PID and kept as
  `dev/mut_dryrun_stopped_1/`.
- **X21 and LO_X are the same 21-member fit.** The issue lists both; both are carried and printed, and PLAN asserts the identity.
- **The first progress post on the issue said Y under REF and V3 is "within 4e-6" of the bar.** The excess is 2e-7 to 4.4e-6 (6.02e-5 to 6.44e-5); corrected in the closing comment.
- Three verdicts lie within 1.2e-6 of the bar (above); they stand as declared and are marked as not decided by the data.
- No discrepancy with #323, #314 or #295: CTRL323R reproduces #323's printed residuals at N, X, Y for four readings, FRZ reproduces #295's coefficients.

## Controls and mutations

83 checks: 11 controls and planted checks pass (CFG, PLAN, PLAN_PLANTED, FRZ, CTRL323 (20 numbers), CTRL323R (36 numbers), PPRED, PL_EXACT, PL_OFF, MMX, MMX_REAL),
72 outcome checks (39 pass, 33 fail).
Planted: PPRED (#314's data and criterion through this code); PL_EXACT (24 planted members on P4's form with coefficients (0.2296, 0.2834, 0.7658): all 18 fits
return them to 6.6e-15, residuals at most 5.6e-17); PL_OFF (the same with offsets X +9.0e-5, +2.13e-4, +1.98e-4 and e12 +1.5e-4: all 18 fits equal an independent
implementation, normal equations and the hat matrix, to 2.7e-14, and the fits that leave out X and e12 return the offsets); MMX (planted minimax 0 for exact
data; with offsets LP 7.687241e-05 equals the exhaustive search; least squares 9.914727e-05).

| mutation | what it breaks | newly fires (computed in development) | record |
|---|---|---|---|
| `coef_c` | c × 0.8 in every prediction | CTRL323, PL_EXACT, PL_OFF, PPRED | MATCH, CTRL323R fires (declared) |
| `m0_shift` | M₀ = 0.223095 | CTRL323, FRZ, PL_EXACT, PL_OFF, PPRED | MATCH, CTRL323R fires (declared) |
| `no_rscale` | prediction without the r_th factor | CTRL323, PL_EXACT, PL_OFF, PPRED | MATCH, CTRL323R fires (declared) |
| `keep_e12` | the without-e12 fits keep e12 | PLAN, PLAN_PLANTED, PL_OFF | MATCH |
| `x_leak` | X1 in the X21 fit set | PLAN, PLAN_PLANTED, PL_OFF | MATCH |
| `route_off1` | each leave-out keeps the route's first member | PLAN, PLAN_PLANTED, PL_OFF | MATCH |
| `e12_move` | e12 filed under route B | CFG, PLAN, PLAN_PLANTED | MATCH |
| `sign_res` | residual = predicted − M | PL_OFF | MATCH, CTRL323R fires (declared) |
| `max_skip` | the maxima skip the last member | PL_OFF | MATCH |
| `wj_as_ref` | WJ and WJ-V3 read as REF and REF-V3 | CTRL323 | MATCH, CTRL323R fires (declared) |
| `v3_off` | V3 readings without the subtraction | CTRL323 | MATCH, CTRL323R fires (declared) |
| `drop_e12_ctrl` | the control's fifteen drops e12 | CTRL323, FRZ | MATCH, CTRL323R fires (declared) |
| `bar_loose` | bar 6e-4 | CFG, PPRED | MATCH |
| `mmx_l2` | the minimax replaced by the least-squares maximum | MMX, MMX_REAL | MATCH |
| `loo_no_refit` | leave-one-out = in-sample residual | CTRL323, PL_OFF | MATCH |

The record-only control CTRL323R was declared by reasoning for `coef_c`, `m0_shift`, `no_rscale`, `sign_res`, `wj_as_ref`, `v3_off`, `drop_e12_ctrl`, and for none of the others.
Outcome checks flip under some mutations (printed apart in `record/mut_lane*/*.log`); they are results, not controls.

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, δ = 1e-8, h = 0.005, ε = 1e-3, under the four readings, three coefficients with M₀ = 0.223086 do not describe all 24
  members within 6e-5 (best possible 7.0e-5 REF and V3, 6.04e-5 WJ), and the refit over the 21 that are not X misses X1–X3 by 1.3e-4 to 1.8e-4 at its largest.
- *Shown:* without e12 three coefficients do describe the other 23 (best possible 5.07e-5 REF, 4.23e-5 WJ; least squares 5.99e-5, 5.20e-5), with c 7.5 % below the fifteen's.
  X is not predicted from the 20 that are neither X nor e12 (1.2e-4 to 1.5e-4 REF).
- *Shown:* leaving one route out, B, W, N, C are predicted within the bar under all four readings (largest 5.9e-5), δ (e12, with e10 and e11 close) and X are not,
  and Y is at the bar (6.0e-5 to 6.4e-5 REF and V3; 5.5e-5 and 5.8e-5 WJ).
- *Not shown:* why X departs. Adding X moves c down by 4.6 to 5.2 %, the direction #314's needed shift names (c 10.5 % smaller on that route, or ṙ_th read 12 % too large in magnitude),
  but a refit cannot tell a form that needs a smaller c from a reading of ṙ_th at X that is too large; #314 and #323 excluded the second for the readings they varied.
- *Not shown:* that a fourth term would close the 24 (#306), that a first-order mode projected out of e12 changes the fit (#341), the behavior of the 24 at ε below
  1e-3 (#344), the prediction along each member's trajectory (#332), or a blind route at leverage 0.4 to 1.0 (#342). D = 4 only.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_eps_scan.md`, "Recommended tasks" 1: done here (its acceptance, "in-sample maximum over the 24 at most 6e-5 and X predicted from the 21 within 6e-5, or the
   residuals reported", is met as reported). Its "What this says" ends with the form outside its data and a reading not varied; this note finds that no triple of
   coefficients describes the 24 under any of the four readings with e12, and that e12, whose pair #318 found to carry a first-order mode, is the member that fits worst once X is in the fit set.
2. `critical_ghost.md` §1.3: after the "Update from #323" bullet, the proposed text below.
3. Paper V: after the sentence ending "... (`notes/wormhole_evolution/settled_mass_eps_scan.md`).", the proposed sentence below.

## Proposed text (for the coordinator; none applied)

**`critical_ghost.md` §1.3**, after the "Update from #323" bullet:

> - *Update from #343* (`wormhole_evolution/settled_mass_refit24.md`; *numerical evidence*):
>   - The form was refitted at ε = 1e-3 over all 24 members, over the 21 that are not X1–X3, and with each of the seven routes left out, with the
>     reference reading, WJ and each with the static member's second-order part subtracted, each with and without e12.
>   - No coefficients describe all 24 within 6e-5: the best possible largest error is 7.0e-5 (WJ 6.04e-5), the least-squares fit has 9.9e-5 at e12, and X2
>     is the only other member beyond the bar (6.7e-5). The 21 predict X1–X3 to +7.7e-5, +1.78e-4, +1.60e-4 (at least 1.3e-4 at the largest under every reading).
>   - Without e12 the other 23 are described (least squares 5.99e-5, best possible 5.07e-5) with c = 0.709, 7.5 % below the fifteen's, and X is still not
>     predicted from the 20 (1.2e-4 to 1.5e-4). X lowers c by 4.6 to 5.2 %, e12 raises it by 1.0 to 1.5 %.
>   - Leaving one route out, B, W, N and C are predicted within the bar (largest 5.9e-5); Y is at it (6.0e-5 to 6.4e-5 under REF, 5.5e-5 and 5.8e-5 under WJ);
>     δ misses by 1.48e-4 (e12; e10 and e11 by 6.1e-5 and 8.6e-5, in the order of decreasing δ) and X by 1.78e-4.
>   - So three parameters cannot take X and e12 together; with e12 out they take X at the cost of c, and still do not predict it.

**Paper V**, after the sentence ending "... (`notes/wormhole_evolution/settled_mass_eps_scan.md`).":

> Refitting the form over all $24$ members, no three coefficients describe them within the bar: the smallest possible largest error is $7.0\times10^{-5}$
> and the least-squares fit's is $9.9\times10^{-5}$, at the member with the smallest perturbation ($\delta=10^{-12}$). Without that member, three
> coefficients do describe the other $23$ ($5.1\times10^{-5}$, least squares $6.0\times10^{-5}$), with the speed's coefficient $7.5\,\%$ below its value over the
> first fifteen members, and the three members of the route of width $1.5$ are still predicted from the others to $7.0\times10^{-5}$, $1.5\times10^{-4}$ and
> $1.2\times10^{-4}$. Leaving out one of the seven routes at a time, the held-out members of five are predicted within the bar or at it (largest
> $6.4\times10^{-5}$), those of the $\delta$ series ($1.5\times10^{-4}$) and of the route of width $1.5$ ($1.8\times10^{-4}$) are not
> (\texttt{notes/wormhole\_evolution/settled\_mass\_refit24.md}).

`paper_numbers.py` would check the in-sample maxima of ALL (with and without e12), X21's three residuals and the minimax of ALL from `settled_mass_refit24_output.txt`.

## Limits

- D = 4, δ = 1e-8, family G with its ghost pulse unchanged, the stored points at h = 0.005 only; ε = 1e-3 for every gating verdict (the other thresholds are post hoc);
  the frozen form with M₀ = 0.223086; REF, WJ and their V3 variants.
- The post hoc blocks (the coefficients of the 24 against the fifteen's, the other thresholds) and the minimax description are on points that include the held-out nine; they were
  declared in the README before the record and gate nothing, except that the minimax's linear program is checked against an exhaustive search (MMX, MMX_REAL).
- The leverage column is mine (a(AᵀA)⁻¹aᵀ in y over the fit set), not #305's.
- The per-route verdicts of three members at 6.0e-5 are decided inside the roundoff realization (above).

## Recommended tasks

1. *Freeze the 23-member and 24-member refits before #342's blind route is read.* What: write the coefficients of ALL (with e12: 0.22917, 0.29798, 0.71565; without:
   0.22849, 0.30721, 0.70870; REF, ε = 1e-3) and the fifteen's into a frozen file in the raw folder of #342 before its route is read, and predict its members at
   leverage 0.4 to 1.0 with each. Why: this note shows c can move 7.5 % to describe the 23; whether that triple predicts a route it was not fitted to is the test it has not had.
   Acceptance (can fail): the route's members within 6e-5 under the without-e12 triple, or the residuals reported with the fifteen's for comparison; planted data of
   #314's PPRED first. Depends on: this note, #342.
2. *A fourth column on the 24 (for #306).* What: add one column at a time to P4 (γ₁³, ṙ_th², γ₁ṙ_th, r_th − 1, a free M₀) and report the in-sample and minimax over the 24 with and
   without e12, and over the leave-X-out and leave-δ-out fits. Why: P4 cannot take X and e12 together (minimax 7.0e-5); #306 asks which fourth quantity the residual follows, and
   this note's residual table (X +37 to +67, e12 +99, C2 −53, e7 −44, Y3 −49 ×1e-6) is the data. Acceptance: for each column the in-sample maximum over the 24 and the
   X21 prediction, with a planted column of known coefficient recovered first; a column that brings the 24 within 6e-5 is checked by leave-one-route-out before it is believed. Depends on:
   this note, #306.
3. *e12 and the δ route.* What: the δ route's miss grows in the order of decreasing δ (e7 −2.7e-5 to e12 +1.48e-4); #318 found a first-order mode in e12's pair. Compute the same
   leave-δ-out prediction with the first-order mode projected out of the pair's mean (the reading of #341). Why: if the δ drift is the mode, the 24 loses its worst member and the two
   routes stop pulling c in opposite directions. Acceptance: e7 to e12 within 6e-5 of the other 19, or the residuals reported; planted mode of known size first. Depends on: #341 (open), this note.

## Files

`settled_mass_refit24.py` (commands `controls [--part=record]` and `analyze [--part=dev|record|dryrun] [--mutate=NAME] [--baseline=FILE]`, about 1 min), `settled_mass_refit24_output.txt` (record 1),
this note; raw `negative-mass-raw/I343-mac` (`README.md`: stage 1 controls, stage 2 criteria, planted cases and 15 mutations with their development effects, results; `dev/` the development logs
(`analyze_dev.*`, `analyze_dryrun.*`, `controls_record.*`, `mut_1/`, `mut_final/`, `mut_final_2/`, `mut_dryrun_stopped_1/`, `mut_dryrun_2/`); `record/analyze_record.1.log`,
`record/mut_lane1/`, `record/mut_lane2/`; `scripts/run_muts.sh`).

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I343-mac-review`, cff669a3), with criteria declared before any rerun:
- **Rerun.** `analyze --part=record` reproduces the output of record except the elapsed time on its last line.
- **Independent refits.** `ind343.py` refits the 24 printed readings with its own least squares and Lawson's minimax, which
  shares no code with a linear program or an active-set search. Every in-sample maximum, leave-one-out maximum and predicted
  residual of the 16 REF fits agrees within 5.6e-7, and the four minima within 5.1e-8.
- **My own coefficient bar failed.** The coefficients differ by up to 7.2e-5, against a bar of 3e-5 that was too tight for
  readings printed to 6 decimals. Rounding them spreads b by 1.7e-4, and the rerun reproduces the full-precision values.
- **e12 against #285.** #285 measured the roundoff scatter of e12's P4 residual at 9.6e-5 (h = 0.005). e12's in-sample
  9.93e-5 and leave-one-out 1.18e-4 are about one standard deviation of that, so a fit that includes e12 is limited by roundoff
  at that member.
- **Applied.** `critical_ghost.md` §1.3 and Paper V take the proposed text, with #285's roundoff of e12; Paper V has 307
  checks.
- **Follow-ups.** Recommended task 1 is part of #342 (the triples frozen there before its route is run), task 2 feeds #306,
  and task 3 feeds #341.
