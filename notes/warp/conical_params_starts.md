# Do the scans' series starts lie on #180's certified solutions?

November 2026, issue [#417](https://github.com/nmoinvaz/negative-mass/issues/417) (the second recommended task of
[#180](https://github.com/nmoinvaz/negative-mass/issues/180)). Script [`conical_params_starts.py`](conical_params_starts.py),
its stdout [`conical_params_starts_output.txt`](conical_params_starts_output.txt). It imports `conical_params.py` unchanged
([`conical_params.md`](conical_params.md): Theorem D, the reduced system, η_R) and reads the scans' own records
(#167's and #183's dumps). Status words as in AGENTS.md. Every number below is a line of the output file.

## Answer

At all 3068 (pair, start) points of the scans the series start agrees with #180's certified state within the series'
truncation estimate (largest ratio 0.0098 of the allowed difference), so the check does not fail. It was not the
comparison the issue describes: of the 1638 pairs with η_R > 200, 1636 start at or beyond η_R, inside the certified
region; only 2 start below it (η_R = 255, L = 200). **Numerical evidence** for the agreement; the existence of the
certified state is #180's, not rerun here. One check of the script fails: `start_rule`, 4 of 6109 records (§5).

## 1. The premise

The issue text: for the pairs with η_R > 200, integrate the certified solution from η_R down to 200 and compare it with
the series start the scans used. The scans do not start at 200 for these pairs. Their start is the smallest rung of the
ladder 200·4^k (k = 0 … 6; #167 used k ≤ 4) at which the series satisfies N = 0 to abs(N) / Σ abs(terms) ≤ 1e-20, and
that rung is at or above η_R for 1636 of the 1638 pairs. The comparison therefore runs at the scans' own start L, where
#180's solution exists (L ≥ η_R). The literal comparison at 200 is kept as a descriptive stage (§4).

| class | definition | pairs or points |
|---|---|---|
| planted | η_R ≤ 200, start inside the certified region by the issue's own reckoning | 755 points |
| scan | η_R > 200 and L ≥ η_R | 2311 points, 1636 pairs |
| outside | L < η_R, the certified state continued inward | 2 points (F = ±8, C = ∓3000, η_R = 255, L = 200) |
| at200 | η_R > 200 and every scan start above 200, continued inward to 200; no bar | 1636 pairs attempted (§4) |

2256 pairs, 3068 (pair, start) points, 6109 stored records, all from `I183-rpi5/dump_run_03a|03b`. The ladder rule is
the crate's `pick_start`, `adaptive_start` and `lk_extra`, and reproduces #167's start counts on its 187 grid points
(200: 115, 800: 58, 3200: 14, `grid167`).

## 2. Method

State at η from the reduced system of #180 (§1 there): τ = ln(η/η₀), L = ln G, z = ζ/σ, σ = σ₀e^{-2τ}, y = 4 + ζ. The
certified germ at η₀ = η_R (an integer) is the root of Φ(G₀, ζ₀) = (F_∞, c*), found by Newton in mpmath at 44 digits
(residuals ≤ 9.8e-33, `germ_resid`); it is integrated to each scanned L by a GBS integrator (n_j = 2j, Richardson,
KMAX = 10, tolerance 1e-34). The state is p = σyG, q = −x p², F′ = p/η, F″ = (q − p)σ; F < 0 uses (F, C) → (−F, −C).

The series is the one of the scans, through η⁻¹⁷ (`series_k17.pkl`, sha256 `58a82bb71f93247d9a42809fd29967378f9f4fbf4a0c689419fde5b4f9a4a3e4`),
re-evaluated in mpmath. The comparison was fixed before the run, per component c of (F, F′, F″):

- d_c = abs(cert − S17), the difference between the certified state and the series start;
- τ_c = abs(S17 − S15), the difference between the series through η⁻¹⁷ and through η⁻¹⁵;
- allowed_c = τ_c + 1e-30 abs(S17_c); r_c = d_c / allowed_c; the point passes iff r_c ≤ 1 in all three components.

**What the error bar is.** τ_c is a truncation estimate, the change between two truncation orders. It is not a rigorous
bound on the series' error, and it is not a spread over fit choices. The true error of S17 is smaller than τ_c wherever
the series converges. The term 1e-30 abs(S17_c) covers the working precision (dd rounding of the scans, 5e-32, and the
germ). d_c contains the integrator's error (44 against 52 digits: worst relative difference 3.09e-36, `prec`) and the
germ's residual. A failure would mean a start more than one truncation step away from the certified solution.

## 3. Result

| class | points | max r in F | max r in F′ | max r in F″ | points with r > 1 | max relative difference in F, F′, F″ |
|---|---|---|---|---|---|---|
| planted | 755 | 0.0031 | 0.0034 | 0.0038 | 0 | 1.1e-25, 1.9e-20, 1.1e-19 |
| scan | 2311 | 0.0098 | 0.0088 | 0.0072 | 0 | 6.3e-27, 1.7e-20, 1.0e-19 |
| outside | 2 | 0.0016 | 0.0016 | 0.0017 | 0 | 7.4e-29, 1.4e-23, 9.9e-23 |

The largest ratio of each class: planted (F = 5, C = −6256764444071811/35184372088832, L = 200) 0.0038; scan
(F = 0.01, C = −1000, L = 51200) 0.0098; outside (F = 8, C = −3000, L = 200) 0.0017. The difference in F as an equivalent
shift of C (abs(dF) L⁴, absolute): maximum 2.80e-10, median 6.69e-18 over the 3068 points.

Independent of the mpmath integrator and the reduced variables: a float64 RK4 on N = 0 (`conical_params.direct_run`,
h = 1e-3; it shares N with the script) gives F(L) of the germ to 1.91e-15 relative on 4 sample pairs (`indep`). The
state map and the mpmath port are checked against the float64 code of #180 (`port` 1.79e-16, `phi_f64`, `state_def`
1.17e-45). The stored crate residuals of the scans against my recomputed ones: 27346 values, 0 differ, worst relative
difference 1.35e-6 (`series_on_N`, where the stored value is ≥ 1e-26).

## 4. The comparison at 200 (descriptive, no bar)

For the 1636 scan-class pairs the certified state was continued from η_R inward to 200, below η_R, where #180 certifies
nothing. The output line "1131 pairs … 505 inward continuations did not reach 200" is worded as if 505 were part of
1131. The correct decomposition is 1131 reached 200 and 505 did not, 1131 + 505 = 1636 (a wording slip of the script; the
output file is the run of record and is not edited).

| continuation | pairs | F > 0 | F < 0 | η* min | η* median | η* max |
|---|---|---|---|---|---|---|
| stopped (`ContinuationStop`), class scan | 452 | 279 | 173 | 205.3 | 1224.7 | 20000.0 |
| `e_solve` did not converge, class scan | 53 | 32 | 21 | | | |

1131 pairs reached 200. No stop is printed for the class outside (its 2 pairs start at 200, so have no inward stage) and no
wall cap fired (the report prints those lines only when they occur; `coverage`: 2256 of 2256 pairs have a result, 0 raised).

η* = η_R e^{t_stop} is where the **reduced continuation stops**, not a claim about F. The stop is a floor of 1e-10 on an
accepted step of the integrator; in the diagnosed pairs (F = −128, C = 1e8 and 3e7) z = ζ/σ of #180's reduced system
grows without bound at a finite τ while ln G stays near 4.85. Whether F or F′ itself diverges there was not examined; below
η_R nothing is certified, and the two reduced variables are not F.

For the 1131 pairs that reached 200 the series does not satisfy N = 0 to 1e-20 at 200 in any case (0 of 1131; this is why
the scans started higher). The relative difference in F between the continued certified state and the series at 200 is
9.18e-26 at the least, 4.35e-8 at the median, 1.00 at the most. This says nothing about the scans: the series at 200 is not
a solution there, and the scans never used it.

## 5. The failing check

`start_rule` fails: 4 of 6109 records differ. All 4 are `series --lk 6` records, two pairs in two precision files each,
(F = 0.001, C = 1e5) and (F = 1, C = 1e8) in `dump_run_03a`: the first line of each file is the command line
(`series --prec dd|qd --mode conserve --fi … --c … --lk 6`), so the start L = 819200 was forced, not picked by the rule.
They carry no list of residuals. The check, as declared before the run, compares the rule with "the last rung of the stored
residual list where there is one" and with the stored L where there is none. For these 4 the rule's rung is 204800 (my
residual at 204800 is ≤ 1e-20), and the scan records of the same two pairs (`offgrid_32ffbd0f50`, `offgrid_88925cb0ec`)
list residuals ending at 204800 and an `l` of 819200 (the `--lk` extra rung), so the rule and the scans agree. The six `--lk 6`
dumps without a list are 3 pairs; the third (F = 0.1, C = 3e7) passes because its rule rung is 819200 itself.

The bar was not changed and the script was not rerun. The effect on the comparison is none: those 4 records are among the
points compared at their stored L = 819200, where the series residual is 1e-31 and r ≤ 0.0098. Proposed refinement (not applied,
needs a rerun of the report, 34 min): apply `start_rule` only to records that carry a residual list, and read the forced
start of the other records from the first line of their file.

## 6. Checks and controls

28 checks, 27 pass, 1 fails (§5). 11 controls (a broken input per control, `--mutate=…`), 11 of 11 fire on the declared
checks only: `port-km`, `phi-z`, `q-sign`, `start-bar`, `ser-k13`, `shift-C`, `mirror-sign`, `cmp-F-only`, `prec-low`,
`no-guard`, `no-cap`. Planted truth before data: `planted_noise` offsets the certified state by 0.5 and 2 times the allowed
difference in each component, and r equals the offset to 1e-3 with the verdict following (0 of 6 wrong); `stall_guard`
(y′ = y², pole at t = 1: stops at 0.999999997946 in 0.7 s); `cap_timer` (a 4 s loop capped at 1 s: 1.00 s).

## 7. What the code proves, and what is assumed

Proves nothing in the sense of a theorem: this is a numerical comparison (**numerical evidence**). Assumed: #180's
Theorem D (the germ exists for η₀ ≥ η_R, **certified** in exact rationals there; here only its numerical solution is
formed and its residual checked), N = `det_classify.conical_N()`, the scans' series table, and the crate's stored `l`
and residuals as the record of what the scans started from. Shared with the thing under test: N and the series (the
comparison needs them); not shared: the integrator and the state map (`indep` uses an own RK4 on N = 0).

## 8. Proposed text for the other notes (not applied)

For [`conical_global.md`](conical_global.md), replace the last sentence of the paragraph after "Not covered" ("For the pairs
whose η_R exceeds 200 the scan's start at η = 200 is outside what #180 certifies (#417).") with:

> The scans start at the smallest rung 200·4^k at which the series satisfies N = 0 to 1e-20. For 1636 of the 1638 pairs
> whose η_R exceeds 200 that start is at or beyond η_R, inside #180's certified region; the 2 others (F_∞ = ±8,
> C = ∓3000, η_R = 255) start at 200. At all 3068 (pair, start) points the series start agrees with #180's certified
> state within the truncation estimate abs(S₁₇ − S₁₅) (largest ratio 0.0098; **numerical evidence**, #417).

For [`conical_params.md`](conical_params.md) §7, replace "The scans started at η = 200 from the formal series (order 36)
… is #183's question … not decided here." with:

> The scans started at the smallest rung of 200·4^k where the series satisfies N = 0 to 1e-20, not always at 200. For
> 1636 of the 1638 scanned pairs with η_R > 200 that rung is at or beyond η_R, so the start lies in the certified region
> and agrees with #180's state within the series' truncation estimate (#417, **numerical evidence**). For the remaining 2
> it is 200 < η_R = 255 and agrees too. Below η_R nothing is certified: the certified state continued inward from η_R
> the reduced continuation stops for 452 of those pairs (η* from 205.3 to 20000; F itself was not examined) and the series
> is not a solution of N = 0 at 200 for any of the 1131 that reach it.

## 9. The record

| item | value |
|---|---|
| script | `conical_params_starts.py` at 5a728f2 (49ee987 was the first; its attempt is kept, §10), sha256 `eec3f8f18eeb1050ebfdc72c7ad119232a368ab28fb5433647f726f3c88ab611` |
| run | `--run=i/2` workers (resumable, two processes at nice 10, one thread each) wrote `results/pairs_{0,1}of2.jsonl`, 1128 rows each; then `python conical_params_starts.py` (the report) from `notes/warp` |
| result | report exit 1 (27 of 28 checks, `start_rule` fails 4 of 6109); 11 of 11 controls fire on target; 2008 s; stdout is `conical_params_starts_output.txt` |
| pair run | 2256 of 2256 pairs have a result, 0 raised, 0 over the wall cap |
| raw | [negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I417-rpi5/`: README (route, checks, targets, run history), `results/`, `results_attempt1/`, `logs/` |

## 10. Discrepancies and slips

- Attempt 1 (script 49ee987) stalled: no floor on an accepted GBS step, so the at-200 continuation of two pairs never
  finished (99.9 % CPU for 10 h); the coordinator had the workers stopped. The README's run history has the diagnosis and
  the dated amendment; the 33 rows of that attempt are in `results_attempt1/` and were not mixed in.
- The first commit's title was 78 characters (over 72); it is pushed.
- `start_rule` fails 4 of 6109 (§5); the at-200 line's wording (§4).
