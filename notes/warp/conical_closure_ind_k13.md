# #347's typed O table extended to K = 13

Issue [#433](https://github.com/nmoinvaz/negative-mass/issues/433), from the first recommended task of #372
([`conical_actual_ind.md`](conical_actual_ind.md)). Script [`conical_closure_ind_k13.py`](conical_closure_ind_k13.py),
output of record [`conical_closure_ind_k13_output.txt`](conical_closure_ind_k13_output.txt), the O series it produces
[`conical_closure_ind_k13_table.txt`](conical_closure_ind_k13_table.txt), raw `negative-mass-raw/I433-rpi5` (README
with every check, tolerance and mutation, written before the run of record). Status words as in AGENTS.md: the exact
checks are **checked symbolically**, the comparisons with an integrator and with #372's printed table are **numerical
evidence**.

## Answer

#159's n = 10 and n = 12 terms (11 new entries, 21 in the table through n = 12, odd n zero) are typed into #347's table
in the module's own process, and #347's pipeline on that input gives ρ³O₊ through ν¹³ and ρ³O₋ through ν¹⁵ (ρ⁶O₊O₋
through ν¹⁷), in place of ν⁸ and ν¹⁰. With this table, #372's own `actual_k8`, unmodified, passes: worst relative
difference 6.06e-11 against the 1e-8 acceptance, and its `--mutate=start-coef` still fires. All 12 checks pass and all
17 mutations fire exactly their declared checks.

| acceptance criterion of #433 | result | status |
|---|---|---|
| `actual_k8` of `conical_actual_ind.py` passes | worst 6.06e-11 at (2, 1/2), η = 100, O₊ (limit 1e-8); the committed script still fails it by design at 1.26e-6, with the K = 8 reference | numerical evidence |
| `--mutate=start-coef` still fires | committed `conical_actual_ind.py --mutate=start-coef --only=start_series,actual` exits 1 with failed set exactly {actual, start_series}; in this module it fails actual_k8 (worst 2.3e-3), matches_372 and pair_planted13 | numerical evidence |
| the typed entries are #159's | 21 of 21 equal #159's formal solver run in the process of record, exact; no odd n | checked symbolically |
| det R₃ of the typed series vanishes through the known order | no nonzero coefficient below ν²⁰ in #347's own Ricci tensor and in N of `conical_limit.md` | checked symbolically |

## 1. What was done

`conical_closure_ind.py` (#347) keeps the table of #159's series, F = F_∞ + Σ a_{n,j} ν^n T^j with ν = 1/η, T = ln η,
as typed strings in F_∞ and C = a_{4,0} through n = 8. The module adds the 11 strings of n = 10 (five, T-degrees 0 to
4) and n = 12 (six, T-degrees 0 to 5), transcribed from #159's solver output, to that table in its own process and
calls #347's functions (`series_input`, Ricci block, `pair_ser`, Frobenius coefficient, `obstruction_ser`) with K = 13.
No file of the repository is edited: `conical_closure_ind.py`, `conical_actual_ind.py` and `conical_limit.py` are
imported and the `deps` check has them byte-equal to HEAD. For `actual_k8` the module replaces #372's `series_table`
(the start coefficients, unchanged) and `o_series` (the reference O series, now the K = 13 one) in its own process, and
calls #372's check as is.

The new O series (`conical_closure_ind_k13_table.txt`) agrees with #347's table at ν⁴, ν⁶, ν⁸ (check `obstruction13`
and #347's own `compare172` in `planted_k8`), and adds ν¹⁰ and ν¹² for O₊ and ν¹⁰, ν¹², ν¹⁴ for O₋. The odd orders are
zero.

## 2. The checks

| check | what it asserts | result |
|---|---|---|
| `planted_k8` | #347's five checks, unchanged, on the table after the extension (K ≤ 8, new entries not read) | pass |
| `transcription` | the 21 typed entries equal #159's solver run in this process (fresh; its output is byte-identical to #372's cached table) | 21 of 21, none only typed, none only in the solver |
| `resid13` | det R₃ and N have no nonzero coefficient below ν²⁰; a_{n,j} + 1 first shows at ν^(n+6): 16 (n = 10), 18 (n = 12), 15, 17, 19 (n = 9, 11, 13); the perturbation polynomials at ν^(n+6) have rank 5 of 5 (n = 10) and 6 of 6 (n = 12) at (F, C) = (3/2, −5/7) | pass, as predicted |
| `series_pair13` | Δ = 16F⁴ν⁶ + … with root 4F²ν³ + …; R_ab = (k₊ₐk₋ᵦ + k₋ₐk₊ᵦ)/4 on all six entries to the known orders (14, 14, 15, 16, 15, 16), each ≥ 14 | pass |
| `obstruction13` | ρ³O₊ = −64F³ν⁴ + …, ρ³O₋ = 64Fν⁴ + …, product −4096F⁴ν⁸ + …, no C; known through ν¹³, ν¹⁵, ν¹⁷ as predicted; ν⁴, ν⁶, ν⁸ equal #172's table | pass |
| `trunc13` | O± of the K = 4, 6, 8, 10, 12 inputs equal those of K = 13 wherever both are known | pass |
| `direct13` | the explicit K = 13 function (sympy differentiation in x and ρ, 900 digits, (F, C) = (3/2, −5/7)) against the series at ν = 1e-10, 1e-20, 1e-40: q = \|r\|/ν^p grows by 69.6, 66.7 (O₊) and 68.5, 66.2 (O₋), bound (T₂/T₁)^D = 256 with D = 8; the planted 1e-3 ν^(p−1) gives 1.25e18 and 6.25e17 | pass |
| `pair_planted13` | #372's `pair_planted` (exact jets of the series by dual numbers) against the typed O series | worst 3.3e-10 (η = 100), 9.49e-13 (200), 6.79e-19 (1000), 5.03e-28 (10000); tolerances 1e-9, 1e-9, 1e-15, 1e-22 |
| `explains_372` | \|O(K = 13) − O(K = 8)\| / \|O(K = 8)\| from the two typed series equals #372's printed "vs K = 8 series" column, three digits | 16 of 16 cells |
| `actual_k8` | #372's check, unmodified, with the K = 13 typed reference | worst 6.06e-11 (limit 1e-8) |
| `matches_372` | the 16 numbers of `actual_rows(8, 13)` against #372's printed "vs K = 13 series" column | 16 of 16 to three digits |
| `deps` | the three scripts unmodified; committed `actual_k8` still fails (1.26e-6); committed `--mutate=start-coef` still fires on {actual, start_series} | pass |

The sixteen cells (relative differences of the integrated ρ³O± of the K = 8 start from the O series), the K = 13 column
being the numbers `matches_372` compares and the K = 8 column those `explains_372` reproduces from the two typed
series:

| (F_∞, C) | η | vs K = 13 series, O₊ / O₋ | vs K = 8 series, O₊ / O₋ |
|---|---|---|---|
| (1, 0) | 200 | 2.27e-14 / 2.76e-16 | 1.11e-8 / 3.13e-12 |
| (1, 0) | 100 | 1.06e-11 / 5.67e-15 | 4.54e-7 / 4.43e-10 |
| (−1, 2) | 200 | 1.75e-14 / 2.37e-16 | 9.51e-9 / 2.55e-12 |
| (−1, 2) | 100 | 7.84e-12 / 3.78e-15 | 3.78e-7 / 3.5e-10 |
| (1/3, −1) | 200 | 7.75e-15 / 1.28e-16 | 5.87e-9 / 1.32e-12 |
| (1/3, −1) | 100 | 3.3e-12 / 1.13e-15 | 2.28e-7 / 1.74e-10 |
| (2, 1/2) | 200 | 1.25e-13 / 1.07e-15 | 3.04e-8 / 1.25e-11 |
| (2, 1/2) | 100 | 6.06e-11 / 5.21e-14 | 1.26e-6 / 1.8e-9 |

The K = 8 column is the truncation of #347's old O series. The K = 13 column is the agreement of #372's integrator with
the new one; it falls by about 485 from η = 100 to 200 at (2, 1/2) (6.06e-11 to 1.25e-13), the fall expected of a
series truncated at a higher order, not of a fixed offset.

## 3. Controls

17 mutations, each run as its own process, each fires on exactly its declared checks (the sets are in the raw README
and in the `MUTATIONS` dict, declared before the run of record from the development runs).

- Six on the typed table: a10-typo (287F for 286F), a10-lead (8640001 for 8640000), a12-tail (399F for 398F), a12-sign,
  a12-drop and odd-11. Three of them (a10-lead, odd-11, a12-tail) leave `actual_k8` under 1e-8 (6.06e-11, 6.06e-11,
  2.58e-10 in the development runs): that check alone does not see them. `transcription`, `resid13`, `series_pair13`
  and `matches_372` do.
- Three of #347's own (ser-a2, pair-vieta, frob-rho) and two of #372's (start-coef, f3-sign), run through this module's
  checks.
- Six aimed at this module's own checks: rank-dup (resid13's rank test with a repeated polynomial), trunc-skew (the K =
  10 and 12 truncations from a skewed table), dir-wrong (a planted error in `direct13`), ref-k8 (the reference left at
  K = 8: reproduces #372's failure, 1.26e-6, on `actual_k8` alone), digit-1pct (my numbers scaled by 1.01 against the
  printed digits) and deps-expect.

Each new check was broken once on purpose in a development run before its target set was declared; `rank-dup` and
`trunc-skew` were added because no development mutation had `resid13`'s rank test or `trunc13` as its sole target.

## 4. What is shared, and what the checks prove

- Shared: #159's solver is the source of the typed strings, and `transcription` compares them with a fresh run of it.
  The Ser class, the Ricci block, the pencil roots and the Frobenius coefficient are #347's, used by `resid13` to
  `explains_372` and by #372's `pair_planted`.
- Independent of the solver: `resid13`. det R₃ = 0 comes from #347's Ricci tensor and N from `conical_limit.md`; the
  typed coefficients satisfy it to ν¹⁹, and the rank test says each a_{n,*}, n = 6, 8, 10, 12, is fixed by it
  given the lower orders: det M_n = (−16 n (n − 4))^(n/2) F^(3n/2), independent of C and of the T-degree of the ansatz (*checked
  symbolically*, #483; n = 4 is the free constant C). `resid13` itself still tests one point.
- Blind by construction to a wrong a_{n,j}: `direct13` and `pair_planted13` compare a series computed from the input
  with a function computed from the same input (`direct13` passed under every table mutation). They test the Taylor and
  pencil-root machinery at K = 13.
- Independent of the series route: `explains_372`, `actual_k8` and `matches_372` read #372's integrator and printed
  table, which share the start data (#159) and nothing else with the O route.
- Error bars: exact rationals for the symbolic checks; `direct13`'s bound is a criterion derived from the structure of
  the remainder (r = ν^p P(T), T-degree up to 6), an estimator range and not an enclosure; the comparisons with the
  integrator and the printed table are float with the stated tolerances, three printed digits.

## 5. Not claimed

- That the K = 13 series is the O series of an actual solution: that step stays as in #372 (*numerical evidence*) and
  #168 Theorem B (*conditional*).
- That #159's solver is right at n = 10 and 12 beyond what `resid13` shows and what #372's integrator
  shows at the four pairs and two values of η.
- Anything about η < 100.

## 6. Message of `actual_k8`

`conical_actual_ind.py` prints "K = 8 reference series" in `actual_k8`'s message whatever the table. Under this module
the reference is the typed K = 13 series; the module's check line says so ("ca's text says K = 8"). The number is
unchanged.

## 7. Proposed text (not applied)

For `conical_actual_ind.md` §5, the first bullet ("**K = 8 acceptance fails**"): append "Resolved by #433
([`conical_closure_ind_k13.md`](conical_closure_ind_k13.md)): with #347's typed O table extended to K = 13 (ρ³O₊
through ν¹³, ρ³O₋ through ν¹⁵), this check, unmodified, passes at 6.06e-11 (*numerical evidence*), and the 16 cells of
§2 are reproduced to three digits from the two typed series."

For `conical_closure_ind.md` §3, after the table of the series: "The table through ν¹² for O₊ and ν¹⁴ for O₋ (K = 13),
typed from
#159's solver output, is in [`conical_closure_ind_k13_table.txt`](conical_closure_ind_k13_table.txt) (#433; *checked
symbolically*: det R₃ = 0 through ν¹⁹)."

## 8. Commands

From `notes/warp`, the baseline (12 checks, about 2.5 minutes with the solver run fresh, exit 0):

    ~/Source/negative-mass-venv314/bin/python conical_closure_ind_k13.py --no-controls

The run of record adds the 17 controls (about 17 minutes, exit 0), with a cache that the run writes, the logs and the
table:

    ~/Source/negative-mass-venv314/bin/python conical_closure_ind_k13.py --sercache=ser13.txt --logdir=DIR --table=TABLE

A rerun of the baseline as quoted reproduces `conical_closure_ind_k13_output.txt` apart from timings. The script has to
run from a git checkout (`deps` calls `git diff`).

## Rank of the perturbation matrices at 21 points and over Q(F, C) (#483)

`conical_closure_ind_k13_rank.py` imports this module unchanged and repeats `resid13`'s rank statement. Row j of M_n
holds the coefficients of T^0..T^5 in the ν^(n+6) coefficient of det R₃ after a_{n,j} + 1 (rows j = 0..n/2 − 1). It ran
at #433's point and 20 random rational (F, C) (seed 483, F ≠ 0), and over Q(F, C), by three routes. Route A is
`perturbed_det` on the symbolic series, route B the same function with the point put in before the arithmetic, route C
a derivation of the ν^(n+6) response from an explicit function of (x, ρ) that shares only #347's Ricci block and
a_{2,0} = −2F with A and B.

| statement | result (`conical_closure_ind_k13_rank_output.txt`) |
|---|---|
| rank of M_10 and M_12 at 21 points | 5 of 5 and 6 of 6 at every point (route B, exact) |
| route A at the point = route B | equal entry by entry, n = 2..12, 126 matrices |
| the entries | contain F and T only; no C; lower triangular in the T basis (T-degree ≤ j); first order ν^(n+6) except a_{4,0} |
| det M_n over Q(F, C), n = 6, 8, 10, 12 | −7077888 F⁹, 68719476736 F¹², −815372697600000 F¹⁵, 13132496513412366336 F¹⁸ |
| closed form (route C, symbolic n) | λ₀(n, F) = −16 F³ n (n − 4); det M_n = λ₀^(n/2); rows equal route A for n = 4..12 |
| n = 4 | λ₀(4, F) = 0: M_4 has rank 1 of 2, a_{4,0} = C is the free constant of #159 |
| `rank-dup` of this module | `--only=resid13 --mutate=rank-dup` still fails `resid13` alone |
| controls | 15 of 15 fire on exactly their declared checks, each check has a sole-target mutation |

Status: *checked symbolically* (exact arithmetic over Q(F, C), two routes plus an independent derivation).

- The determinant is a nonzero constant times a power of F, so it is not identically zero as a polynomial in F, C, and
  it vanishes only at F = 0, the flat case, which the points exclude. It does not depend on C.
- Because M_n is lower triangular in the T basis, the full-rank statement does not depend on the T-degree of the ansatz.
- The n = 12 and n = 10 statements come from route A over Q(F, C) and route B at the points. The closed form for other
  n comes from route C and was compared with route A for n = 4..12 only.
- For n = 4..12 route A's response to the step of 1 equals the linearization (route C), so the step is in the linear
  range there. At n = 2 it is not: a_{2,0} is the background, det R₃ at ν⁸ is D(a) = −8 a³ (2F + a), and `perturbed_det`'s step of 1 gives
  D(−2F + 1) − D(−2F) = 8 (2F − 1)³ in place of the derivative λ₀(2, F) = 64 F³. The rank of M_2 is 0 at F = 1/2 for
  that reason (one of the 21 points has F = 1/2). Nothing in the K = 13 statements above depends on n = 2.

Proposed text (applied by the coordinator's review of #483). In "What the checks do not show" and where `resid13` is described as a one-point check
(lines 101 to 103 and 117), "at the sampled point the rank test says each a_{n,*} is fixed by it given the lower
orders. That is a check at one point (F, C) = (3/2, −5/7) and within the T-degrees of the typed ansatz" would become
"the rank test says each a_{n,*}, n = 6, 8, 10, 12, is fixed by it given the lower orders: det M_n = (−16 n (n − 4))^(n/2)
F^(3n/2), independent of C and of the T-degree of the ansatz (*checked symbolically*, #483; n = 4 is the free
constant C). `resid13` itself still tests one point", and "beyond what `resid13` shows at one point" would drop
"at one point".

Run from `notes/warp`, from a git checkout (the baseline takes about 4 minutes; with the 15 controls about 55):

    ~/Source/negative-mass-venv314/bin/python conical_closure_ind_k13_rank.py --no-controls
    ~/Source/negative-mass-venv314/bin/python conical_closure_ind_k13_rank.py --logdir=DIR
