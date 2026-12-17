# κ r_S c₁ = −c/π at c = −1e-3 and −1e-4, and the floor of T1 (#339)

Code [static_c1_near0_339.py](static_c1_near0_339.py), output of record [static_c1_near0_339_output.txt](static_c1_near0_339_output.txt), assembled from negative-mass-raw `I339-negative-mass-sprite4/runs`; the bars and the declared mutation sets, written before the runs of record,
are in `I339-negative-mass-sprite4/README.md`. Follows #310 ([static_c1_all.md](static_c1_all.md), its recommended task 3) and #301 ([static_c1_members.md](static_c1_members.md)).
Status words as in AGENTS.md. No sentence says a result is new.

Conventions as in #310: G = c = 1, r_S = R(ρ_h), R = √(1 + ρ²), κ = A′(ρ_h)/2, c₁ = R_h/2 + R′_h/(2κ) per unit δL, A = 1 + cR² + K(ρ + R² arctan ρ), K = −2c/π.

## Answer

**κ r_S c₁ = −c/π holds at c = −1e-3 and −1e-4 in closed form: 6.3e-47 and 2.5e-45 at 50 digits (bar 1e-12), and to 7.2e-44 at worst over 13 values of c from −1e-2 to −1e-5** (T1x, *numerical evidence*: mpmath at two precisions, root polished by Newton, not an enclosure; the same closed c₁ and
−c/π agree with the derivative of r_S(L) and of the Misner–Sharp mass at 120 digits to 8e-16 at worst, X1).

**The double-precision constants of T1 do not hold the identity to 1e-12 there.** T1 reads 1.5e-12 at c = −1e-3 and 5.5e-11 at c = −1e-4 (the imported `check_T1` fails its bar at both), and 8.6e-9 at −1e-5.
The error rises as |c|^−1.5, not 1/|c|: the largest error over the last bits of ρ_h is **4.7e-15 |c|^−1.48** (fit over 13 values; fixed at p = 1.5, the error times |c|^1.5 lies in 2.1e-15 … 4.3e-15). The floor is roundoff in ρ_h and in the double evaluation, amplified by
the cancellation in c₁ (amp = (R_h/2 + |R′_h|/(2κ))/c₁ ∝ |c|^−1.5, 7.0e4 at c = −1e-3). It reaches 1e-12 near |c| = 2.7e-2 (envelope) and is a roundoff lottery: at c = −0.01, #310's 6.0e-13 is one sample of 4.3e-14 … 2.1e-12 over ±8 ulp of ρ_h.

| acceptance of the issue | result |
|---|---|
| T1x ≤ 1e-12 at c = −1e-3 and −1e-4 | 6.3e-47 and 2.5e-45 (50 digits), 8.0e-77 and 1.9e-76 (80 digits); K at the horizon, κ R_h² + ρ_h = −2c/π, 7.5e-47 and 3.0e-45; both pass. All 13 values: ≤ 7.2e-44 |
| T1's floor against 1/\|c\| | error ≈ 4.7e-15 \|c\|^−1.48 (max over ±8 ulp of ρ_h), median 2.7e-15 \|c\|^−1.47; amp ∝ \|c\|^−1.50. Not 1/\|c\|: the exponent is 1.5 (F1: slopes 1.48 and 1.50) |
| each check has a `--mutate=` that exits 1 | 8 mutations, all exit 1; 4 of the 8 fired sets differ from the declared ones (Sec. 5) |

## 1. What is taken from #310

`static_c1_all.py` is imported unchanged (and through it `static_c1_members.py`). Used: the class `Ellis` (double-precision A, A′, κ, r_S, R′_h), `check_T1` (run as it is, through `scm.check_T1`), `exact_ref` and `mp_family` (c₁ and dM from the derivative of r_S(L) and of the Misner–Sharp mass at 120 digits),
`kap_c`, `rs_c`, `c1_closed`, and the mutations `rs_one`, `c1_noshift`, `kappa_off` (set through `scm.MUT`); `Ellis2` for the one check R310. One change, in memory: a class `EllisSmall` with the horizon scan |ρ| ≤ 15/√|c|, because `Ellis` scans |ρ| ≤ 6 and `Ellis2` |ρ| ≤ 30
(ρ_h = −22.3 at c = −1e-3, −70.7 at −1e-4, −223.6 at −1e-5; `Ellis2(−1e-4)` raises "no horizon"). numba is not installed on this machine; a stub module with an identity `njit` lets the imports run, and nothing here calls a jitted function.

## 2. T1x and X1

T1x: ρ_h by Illinois then 8 Newton steps, κ = A′(ρ_h)/2, r_S = R(ρ_h), c₁ = R_h/2 + R′_h/(2κ); κ r_S c₁ against −c/π, and K at the horizon, at 50 and 80 digits; |A(ρ_h)| ≤ 1e-40. No double constant enters.
X1 shares nothing with the closed c₁ but the definition of A: c₁ against the central difference of √L R(ρ_h(L)) and −c/π against that of the Misner–Sharp mass at ρ = 1e20 (`exact_ref`).

| c | ρ_h | κ | r_S | κ r_S c₁ = −c/π | T1x, 50 digits | T1x, 80 digits | X1: c₁ | X1: dM vs −c/π |
|---|---|---|---|---|---|---|---|---|
| −1e-2 | −7.00216 | 0.140086 | 7.07320 | 3.18309886184e-3 | 1.6e-49 | 1.3e-78 | 0 | 0 |
| −1e-3 | −22.3385 | 0.0446775 | 22.3609 | 3.18309886184e-4 | 6.3e-47 | 8.0e-77 | 0 | 0 |
| −1e-4 | −70.7036 | 0.0141407 | 70.7107 | 3.18309886184e-5 | 2.5e-45 | 1.9e-76 | 0 | 2.1e-16 |
| −1e-5 | −223.605 | 0.00447209 | 223.607 | 3.18309886184e-6 | 2.3e-44 | 1.4e-74 | 0 | 8.0e-16 |

T0n: A′ > 0 on [−15/√|c|, 15/√|c|] and A(−X) < 0 < A(X) at all 13 values, so each has one simple horizon *(numerical evidence on a grid of 12001 points; the identity of #301 is proved for every c < 0 with a simple horizon)*.
The dM column of X1 contains the truncation of the limit at ρ = 1e20.

## 3. T1 against 1/|c|

T1 as #310 forms it: the double constants (ρ_h by brentq, κ, r_S, c₁ = R_h/2 + R′_h/(2κ)) against mpmath at 40 digits and against `exact_ref`. T1 is the largest of its three numbers (constants; c₁ and dM against the references; the identity). The c₁ number and the identity number agree to two digits and are the largest at every c here
(κ and r_S are good to 4e-16, ρ_h to 3e-14 absolute at c = −1e-5). "±8 ulp" moves the double ρ_h by −8 … 8 ulp and recomputes κ, r_S, c₁ and the identity from it with the imported functions. amp = (R_h/2 + |R′_h|/(2κ))/c₁ in mpmath.

| c | T1 at ρ_h | T1 over ±8 ulp of ρ_h (min … median … max) | imported `check_T1` vs 1e-12 | amp | max/(u amp) |
|---|---|---|---|---|---|
| −1e-2 | 4.3e-14 | 4.3e-14 … 1.2e-12 … 2.1e-12 | passes | 2.2e3 | 8.7 |
| −1e-3 | 1.5e-12 | 1.5e-12 … 4.9e-11 … 9.3e-11 | fails | 7.0e4 | 12.0 |
| −1e-4 | 5.5e-11 | 5.5e-11 … 1.8e-9 … 3.6e-9 | fails | 2.2e6 | 14.7 |
| −1e-5 | 8.6e-9 | 4.8e-9 … 4.0e-8 … 7.6e-8 | fails | 7.0e7 | 9.7 |

All 13 rows are in the output. The fit of y = a |c|^−p over the 13 values (a is the envelope max y |c|^p):

| quantity | p | a | floor at c = −1e-3, −1e-4, −1e-5 |
|---|---|---|---|
| T1 identity, max over ±8 ulp | 1.48 | 4.7e-15 | 1.3e-10, 4.0e-9, 1.2e-7 |
| T1 identity, median over ±8 ulp | 1.47 | 2.7e-15 | 6.9e-11, 2.0e-9, 6.0e-8 |
| T1 identity at ρ_h | 1.36 | 1.5e-15 | 1.9e-11, 4.2e-10, 9.7e-9 |
| amp | 1.50 | 2.2 | 7.0e4, 2.2e6, 7.0e7 |

The fit of the identity at ρ_h alone (p = 1.36) is a sample of one root per c; the max over ±8 ulp is the floor and follows amp (F1; max/(u amp) between 8.5 and 17.5, envelope of T1m is 100 u amp). The envelope reaches 1e-12 at |c| = 2.7e-2.
The two parts, with the error of ρ_h only (exact formulas at the double root) and of the evaluation only (double formulas at the exact root rounded to double), have the same exponent (1.40 and 1.43); neither dominates.

**Why |c|^−1.5.** *(Hand estimate; not checked by the script.)* With r_S c₁ = R²/2 + ρ/(2κ) the identity is κ R_h² + ρ_h = K. At the horizon A″ = 2(A − 1)/R² = −2/R² (S0 of #301), so d(κR² + ρ)/dρ = 2κρ and a rounding of ρ_h by u|ρ_h| changes the relative
error of the identity by π κ ρ_h² u/|c|. For small |c|, κ ≈ √(2|c|) and ρ_h ≈ −1/√(2|c|) (κ = 0.01414, ρ_h = −70.7 at c = −1e-4), which gives 2.2 u |c|^−1.5 = 2.5e-16 |c|^−1.5 per rounding. The measured values per ulp are of this order (Sec. 3 table).
#310 Sec. 1 puts the amplification at 1.1e3 at c = −0.01 using one of the two terms of c₁ (3.54/3.2e-3); amp here takes both (7.07/3.2e-3 = 2.2e3).

## 4. Controls

- **P0 (planted).** The fit routine on synthetic data a|c|^−p, scatter 0.3 … 3, 13 points, p = 1, 1.5, 2 returns 0.935, 1.427, 2.027 (bar 0.2). `--mutate=fit_flip` (fit against |c|) fires it alone.
- **T1rep.** The identity error computed here equals the figure of the imported `check_T1` at c = −1e-2, −1e-3, −1e-4, −1e-5 (4.3e-14, 1.5e-12, 5.5e-11, 8.6e-9).
- **R310.** The imported `check_T1` with `Ellis2` at c = −0.01 reads 6.0e-13, as in #310. With `EllisSmall` the brentq bracket differs, the root differs by one ulp, and the same check reads 4.3e-14. Over ±8 ulp of ρ_h the error runs 4.3e-14 … 2.1e-12 (Sec. 3 table).

## 5. Mutations

Eight, each run once; every run exits 1 and the unmutated run exits 0 (59 of 59 checks). The fired sets were declared in the raw README before the runs. Five of the eight `mutations` comparisons are equal (with the unmutated run: 5 of 9); four of the eight mutated runs differ from the declared set, for reasons each of which the logs show:

| mutation | effect | fires | declared | difference |
|---|---|---|---|---|
| `sign_off` (rhs +c/π) | T1x: 2 | T1x at 13 | same | none |
| `cpi_off` (π → 3.14159) | T1x: 8.4e-7 | T1x at 13 | same | none |
| `root_loose` (ρ_h × (1 + 1e-8)) | T1x | T1x and X1 at 13 | T1x | X1 also fires: the closed c₁ it checks is built from the perturbed root |
| `kappa_off` (κ × 1.01) | 1.0e-2 everywhere | T1x, T1m at 13, R310, F1 | no F1 | F1 also fires: the error no longer rises with 1/\|c\| (exponent 0.00) |
| `rs_one` | 1 − 1/r_S | T1x, T1m at 13, F1, R310 | same | none |
| `c1_noshift` | 1.1e3 at c = −0.01 | T1x, X1, T1m at 13, R310, F1 | no F1 | F1 also fires: error ∝ \|c\|^−1.5 against amp exponent 0.00 |
| `kappa_1e9` (double κ × (1 + 1e-9)) | T1 error 1.0e-9 at c = −0.01 | T1m at 5 (−1e-2 … −1e-3), T1rep at 4, F1 | T1m at 13, R310 | T1m is silent below c = −1e-3 (the error floor and the envelope 100 u amp are above 1e-9 there), and R310 does not use the code of this file |
| `fit_flip` | slope sign | P0 | same | none |

The envelope of T1m cannot see a relative error in a double constant smaller than the floor: at c = −1e-5 the envelope is 7.8e-7. That is the same fact as the floor. The declared sets were not edited; `mutations` exits 1 for that reason.
`rs_one` and `c1_noshift` act on the imported functions through `scm.MUT` and fire the imported `check_T1` reading at c = −0.01 (R310).

## 6. Discrepancies and changes made during the work

- **1/|c| against |c|^−1.5.** #310 says T1's error "rises as 1/|c|", from c = −0.2 (1.7e-15) and c = −0.01 (6.0e-13). Over 13 values to −1e-5 the exponent of the envelope is 1.48 (1.36 at the root alone) and amp ∝ |c|^−1.50. The 1/|c| of #310 was two points, one of them a single last-bit sample.
- **6.0e-13 at c = −0.01 is a sample.** Over ±8 ulp of ρ_h the identity error runs 4.3e-14 … 2.1e-12 there, so T1 passes its bar 1e-12 at c = −0.01 by the last bit of ρ_h, and the envelope exceeds the bar below |c| ≈ 2.7e-2.
- **The imported T1 cannot be built at c = −1e-4 with `Ellis2`** (scan |ρ| ≤ 30 ends at ρ_h = −70.7); this file's class `EllisSmall` replaces it. `exact_ref` needs no change: a first version widened the bracket of `mp_family`, the floats returned were equal, and it was removed.
- **Four declared fired sets were wrong** (Sec. 5). They are reported and not edited.
- The first mutation runs of `rs_one` and `kappa_off` crashed in the final report (fitted exponent ≤ 0 overflowed a power) and exited 1 through the traceback; fixed in `report()` and everything rerun, with the same fired sets (raw `dev/runs_v1`).
- numba is missing here (Sec. 1). The jitted slice code was not run, and T1 does not use it.

## 7. What this does not show

- Members with |c| < 1e-5, and the slice code (T4, T7) at |c| ≪ 0.01: not run. Their closed-form constants are the same as T1x's, but the double-precision charts and the solver have their own roundoff.
- That 100 u amp is a bound: it is a declared envelope, and the measured maximum is 8.5 … 17.5 u amp over 13 values.
- The error bars here are spreads over the last bits of ρ_h (±8 ulp) and a fit over 13 values of c; they are not rigorous enclosures. T1x is not an enclosure either (mpmath at two precisions agree to 1e-30 or better).
- Why #310's T4 shows Θ_gen + r_S c₁ at 1.2e-10 at c = −0.01 (cause not isolated there) is not touched.

## 8. Proposed text (the files are not touched here)

**`static_c1_all.md`**, Sec. 1 ("The floor of T1 at small |c|"), last two sentences, replace by: *The identity at 40 digits holds to 7.4e-35. At c = −1e-3 and −1e-4 it holds in closed form to 6.3e-47 and 2.5e-45 (#339); the double constants read 1.5e-12 and 5.5e-11, with a floor of 4.7e-15 |c|^−1.48
(largest over ±8 ulp of ρ_h; 6.0e-13 at c = −0.01 is one sample of 4e-14 … 2e-12). A member with |c| ≲ 1e-2 needs the closed-form check.* Sec. 9, task 3: done in #339.

## 9. Recommended tasks

1. **Say which T1 numbers are samples.** *What:* in the notes that quote T1 at small |c| (#310), quote the envelope over the last bits of ρ_h, not one root. *Acceptance:* no figure of T1 at |c| ≤ 1e-2 without its range. *Depends on:* #339.
2. **The slice code at |c| ≪ 0.01.** *What:* T4 and T7 of #310 at c = −1e-3 (ρ_h = −22.3, κ = 0.0447) with the anchor ρ_h + 1 and a table sized by κ. *Why:* the chart table grows as 1/(2κ); the double constants cost 1.5e-12 at that member (this note). *Acceptance:* the bars of #301. *Depends on:* #310, #339, and #337 if its guard is wanted.

## 10. Reproduce

From this directory, `~/venv/bin/python -I`, one process, 3 s per run (numpy, scipy, mpmath; numba is stubbed if absent):

```
static_c1_near0_339.py check [--mutate=NAME]      # 59 checks and the tables of Sec. 3; exit 1 when a check fails
static_c1_near0_339.py mutations DIR PREFIX       # fired sets of DIR/PREFIX<name>.log against the declared ones
```

`NAME` is one of `sign_off cpi_off root_loose kappa_off rs_one c1_noshift kappa_1e9 fit_flip`. `static_c1_near0_339_output.txt` is `check` (exit 0), the count line of each mutation (all exit 1) and `mutations` of the runs of record.
