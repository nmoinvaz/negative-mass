# An independent check of #349's F(0) = ±1 and even families near η = 0

November 2026, issue [#428](https://github.com/nmoinvaz/negative-mass/issues/428). Script
[`conical_closure_eta0_ind2.py`](conical_closure_eta0_ind2.py), its stdout
[`conical_closure_eta0_ind2_output.txt`](conical_closure_eta0_ind2_output.txt). It recomputes the Frobenius coefficients
O₊ = k ∧ dk and O₋ = m ∧ dm of the null pair of R₃ on the two families of #349 (`conical_closure_eta0.md`, branch
`wip/i349-closure-eta0`, d8a9313) that #376 ([`conical_closure_eta0_ind.md`](conical_closure_eta0_ind.md)) did not
cover: F(0) = ±1 with F′(0) = g, and the even solution F = 1 + 2/5 η² − 22/125 η⁴ + …. The pair and Frobenius code is
#347's ([`conical_closure_ind.md`](conical_closure_ind.md)) through #376's series layer, never #172's `pair` and `EB`.
The Taylor recursions of N = 0 on these two families are new code here (at F(0) = ±1 the slope in a_{j+2} vanishes, so
#376's recursion does not apply). `conical_closure_eta0.py` was not read. What is shared is in §5.

Status words as in AGENTS.md. For F(0) = ±1 the comparisons with #349 are exact equalities of elements of ℚ(g), with g a
symbol (*checked symbolically* through the printed orders), and exact rational equalities at five values of g; on the
even solution they are exact rational equalities.

## Answer

#349's ρ³O₊, ρ³O₋, h = R_ρρ and S₁₁ are reproduced exactly on F(0) = +1 and on F(0) = −1 (ranges below), on the even
solution, at every value tried (F(0) = 1: g = 1/3, 2, −3/2, 5/4, 7/3; F(0) = −1: the first three negated; even: no
parameter), and as identities in ℚ(g) on both F(0) = ±1 families. The leading terms:

| family | ρ³O₋ | ρ³O₊ | h | S₁₁ |
|---|---|---|---|---|
| F(0) = 1 | −4(24g² + 1)/3 · η⁰ | −g²/3 · η² | g²/2 · η² | −1/2 · η⁻² |
| F(0) = −1, F′(0) = g | +4(24g² + 1)/3 · η⁰ | +g²/3 · η² | g²/2 · η² | −1/2 · η⁻² |
| even | −3712/125 · η² | −288/3125 · η⁶ | 8/25 · η⁴ | −2 · η⁻² |

(The F(0) = −1 row is in the g of F(0) = −1. F(0) = −1 at g is F(0) = +1 at −g with F → −F coefficientwise, so O± change
sign and h and S₁₁ do not (`mirror`); the leading terms are even in g.) At g = 2, F(0) = 1: −388/3 and −4/3.

Printed ranges compared: F(0) = ±1: O₊ η²…η⁸, O₋ η⁰…η⁸, h η²…η¹², S₁₁ η⁻²…η⁸ (K = 12). Even: O₊ η⁶…η¹⁰, O₋ η²…η¹⁰,
h η⁴…η¹⁶, S₁₁ η⁻²…η¹⁰ (K = 14). Only even exponents occur on the even solution.

By hand, the leading terms are consistent with the normalized obstructions in #349's note (table of k̂ ∧ dk̂ and
m̂ ∧ dm̂): with k = u_ρ k̂ (k̂_ρ = 1) and m = u_ρ m′, m̂ = −(g/2)η² m′, ρ³O₊ = u_ρ² k̂ ∧ dk̂ and ρ³O₋ = 4η⁻² m̂ ∧ dm̂ at
ρ = 1, where u_ρ = −ηF′ = −gη + …. The printed k̂ ∧ dk̂ = −1/3 gives −g²/3 η², and m̂ ∧ dm̂ = −(24g² + 1)/3 η² gives
−4(24g² + 1)/3 η⁰, as found. This is a consistency reading of #349's table, not an independent derivation of it.

**One discrepancy with #349 and the issue**, reported, not fixed (§4): here the leading coefficient of O₊ is known and
final from a₃ on F(0) = ±1 and from a₆ on the even solution, where #349's note and output print a₅ and a₁₀.

## 1. The route, and how it differs from #349

Metric ds² = −dt² + (dx + u dt)² + dρ² + ρ²dφ², u = F(x/ρ), η = x/ρ; coordinates (t, x, ρ).

| step | here | #349 |
|---|---|---|
| Ricci tensor | #347's; 8 det R₃(ρ = 1) from it equals #167's typed N (`own_n`) | #172's hats |
| F(0) = ±1 jets | order 0 of N vanishes for every a₂; order j ≥ 1 is linear in a_{j+1}, a_{j+2} does not enter (asserted); solved from trial values with linearity asserted; slope 12 j (j + 1) g³ read off, not input | own series class |
| even jets | orders 0…3 vanish at F = 1 + Bη²; order 4 is 64B³(5B − 2), unique nonzero rational root b₁ = 2/5 asserted; a_{2k} linear at order 2k + 2 | own series class |
| null pair, Frobenius coefficient | #376's `pair_eta` and `frob` on #347's `Ser` | `pair`, `EB` of #172 |
| numerical path | #347's `direct_functions` | `coord_num` |

F(0) = ±1: F″(0) = F(0)(1/6 − g²), so a₂ = f(1/6 − g²)/2 (`taylor_pm1`, `taylor_pm1m`). At g = 2, F(0) = 1: a₂ … a₅ =
−23/12, 9757/2592, −10534603/1119744, 7029969277/268738560. At g = 1/3: 1/36, 11/1296, −349/93312, −10307/11197440. The
slope of order j in a_{j+1} is 12 j (j + 1) g³ for j = 1…11 at six values of g (*checked symbolically*, and with g a
symbol in `symbolic_g`; the pattern for all j is not proved here).

Even: the order-4 polynomial is 64B³(5B − 2), with rational roots 2/5 (simple) and 0 (triple), so b₁ = 2/5. On the b₁ =
0 branch F = 1 + Cη⁴ + Bη⁶ gives N = −8192C³η¹⁰ + … with orders below 10 zero (`taylor_even`); the branch is not
followed further here. The coefficients a₂, a₄, a₆ = 2/5, −22/125, 998/10625 are those printed in `conical_global.md`
§2. The slope of a_{2k} at order 2k + 2 is 1024/25, 8704/125, 13312/125, 18944/125, 1024/5, 6656/25 for k = 2…7, each
equal to 128/125((2k + 2)² + 4). The formula is **conjecture** beyond k = 7; it is a check on the recursion, not an
input to it.

## 2. Planted truth, through the same functions

`plant_jets`: a planted F with arbitrary rational coefficients through a₁₂ (a₁ = 3/2 for F(0) = 1, a₁ = −2/3 for
F(0) = −1, a₂ = 3/7 for the even form) makes N(F) = r a nonzero series. The recursions of the real run (`jets_pm1`,
`jets_even`, given r as the source) solve N(F) = r and return a₀…a₁₀ equal to the planted ones, exactly.

`plant_pair`: blocks R = (k m + m k)/4 from hand-typed covector pairs in the valuation regimes of the two families: a
big covector (1/η)(1, ψ′, ψ − ηψ′ + δ) and a small one whose first component is η² (F(0) = ±1 form) or η³ (even form).
The pair is recovered, ρ³O of the big and small covector equal the typed values (6 and η²(2 − 5η); 30η² and 2η⁶),
checked also by sympy differentiation in (x, ρ), and √Δ equals its typed polynomial exactly.

#347's four guards and #376's planted-pair guard run first on the code that is imported.

## 3. The series

ρ³O± on F(0) = 1 at g = 2, from the output of record:

| η^n | ρ³O₋ | ρ³O₊ |
|---|---|---|
| 0 | −388/3 | |
| 1 | 10625/27 | |
| 2 | −5924111/3888 | −4/3 |
| 3 | 1284356971/209952 | 47/27 |
| 4 | −10932424882493/453496320 | −45401/3888 |
| 5 | 61163115475464761/653034700800 | 18248879/209952 |

The even solution: ρ³O₋ = −3712/125 η² + 3641344/53125 η⁴ − 327076448/3453125 η⁶ + …, ρ³O₊ = −288/3125 η⁶ +
172672/1328125 η⁸ − 46361672/431640625 η¹⁰ + …. The mirror (`mirror`, from this script's own series, three values of g):
ρ³O± of F(0) = −1 at g equal minus ρ³O± of F(0) = +1 at −g, h and S₁₁ equal.

`direct` tests the series without `Ser`: #347's `direct_functions` build the explicit K = 8 truncated F, differentiate
it in (x, ρ) and evaluate it at 100 digits at η = 10⁻² and 10⁻⁴, at g = 2 (F(0) = 1), g = −2 (F(0) = −1) and the even
solution. The remainder of the series against it falls like η^prec: the ratio of the two remainders is below
(10⁻²)^(prec−1)/10 in all six cases (the numbers are in §6). This is **numerical evidence**.

## 4. Discrepancy: the order of F the leading coefficient of O₊ needs

#349 (note, row "orders of F needed"; output, check `truncation`) says: runs with F through a_m agree with the largest run
on every common coefficient, the leading coefficient of O₋ is first known and final at m = 3 (F(0) = ±1) and m = 6
(even), and that of O₊ at m = 5 (F(0) = ±1) and m = 10 (even). The issue repeats these numbers.

Here (`truncation`, #376's series layer on #347's `Ser`; F(0) = ±1 at g = 2 and −2 against K = 9, the even solution
against K = 14): the leading coefficients of **both** O₋ and O₊ are first known at m = 3 (F(0) = ±1) and m = 6 (even)
and equal the K = 9 (K = 14) value at every larger m. They are also known and equal at #349's m (3 and 5; 6 and 10),
which is what the check asserts. It reports the first m at which this script's series layer calls them known and does
not assert that #349's m is minimal. The leading value of O₊ is −4/3 (F(0) = 1, g = 2) and −288/3125 (even), so a₄, a₅,
… do not enter it.

The same check compares K = 12 with K = 15 (even: 14 with 18): O₋, O₊, h and S₁₁ agree on every common known
coefficient, and the known order grows by 3 (even: 4). At K = 12 the F(0) = ±1 series are known below η¹⁰ (O₋, S₁₁), η¹²
(O₊) and η¹⁴ (h); at K = 14 the even series below η¹¹ (O₋, S₁₁), η¹⁵ (O₊) and η¹⁷ (h). All printed ranges compared lie
inside them.

Undecided here: whether #349's m for O₊ is a bound rather than the first order, or whether it rests on a different
definition of "known", or one of the two series layers is wrong about the order. #349's code was not read, so this note
cannot say. No printed coefficient is affected: all compared ones are equal.

## 5. What is shared, and what the code proves

Shared with #349: the metric; the normalization k_ρ = m_ρ = u_ρ and the closure ⟹ Frobenius step (#162 §1); N = 0 (both
come from det R₃, and #167); sympy 1.14, mpmath 1.3. Typed comparison targets, never inputs: #349's printed series of
ρ³O₊, ρ³O₋, h, S₁₁ on three families (113 lines, the excerpt `TARGETS_349`, verbatim from its output at d8a9313, sha256
d4554c14…d7f750 of that file, checked by `targets`), #167's N, the statements of `conical_global.md` §2.

Shared with #347 and #376 (imported read-only, files unedited): the Ricci tensor, `block_polys`, `jets_rho1`,
`frob_rho1`, `frob_xy`, `pencil_sym`, `Ser`, `direct_functions` and its four guards (#347); the series layer around η =
0, `pair_eta`, `frob`, `n_ser`, `ser_laurent`, `same_through`, the planted-pair guard (#376). Both paths of this script
share #347's Ricci block; an error in it that survives #347's guards, `own_n` and the exact agreement with #349 would
have to be shared by #172's code.

Not shared with #349: `pair`, `EB`, the printed block, `Ts`, the Taylor recursion and the series class. #172's
`conical_closure.py` was not read or run. Not shared with #376: the recursions (#376's are for f ∉ {0, ±1}).

The code proves, as exact identities: N from #347's Ricci equals #167's typed N; the jets solve N = 0 and the
determinant of the six block entries through the known order; Δ is a square and R = (k m + m k)/4 rebuilds all six
entries; the printed coefficients (`obstruction_*`, `points_pm1`, and in ℚ(g) `symbolic_g`); the known order is stable
under K → K + 3 (even K → K + 4). It computes **numerical evidence** in `direct`. By hand: that the leading coefficients
match #349's normalized table (§Answer).

Not tested: orders beyond the printed ranges; whether F exists and is analytic on these families (#167's question; #375
gives numerical evidence of a positive radius); the middle interval; η < 0 separately; the b₁ = 0 branch beyond
N = −8192C³η¹⁰; the generic family (#376).

## 6. Checks and controls

23 checks all pass in the run of record; 30 controls, each fails exactly the checks declared for it. The declared sets
are the effects computed in development runs (raw `I428-rpi5/dev/ctl/`, one log per mutation) before they were declared
(raw README §0, §5). The full table of declared sets, with the remarks on which controls fire by an exception, is in the
raw README §5.

| check | what it tests | controls (`--mutate=`) that fire it |
|---|---|---|
| `ricci_guard`, `conical_guard`, `homog_guard`, `planted_bessel_guard`, `planted_eta_guard` | #347's and #376's checks of the code used pass (Ricci tensor against sympy, chain-rule jets, homogeneous O, planted Bessel and closed pairs) | `ric-gamma`, `jets-urr`, `frob-rho`, `plant-pass`, `plant-fail`, `pair-vieta`, `norm2` |
| `own_n` | 8 det R₃(ρ = 1) from the Ricci tensor equals #167's typed N exactly | `ric-gamma`, `jets-urr`, `typed-n` |
| `targets` | the typed excerpt of #349's printed series has the recorded sha256, #349's output file has the recorded sha256, and the typed lines equal the lines cut from the file | `tgt-typo` |
| `plant_jets` | planted F (F(0) = 1, F(0) = −1, even) with arbitrary rational coefficients through a₁₂: N(F) = r is a nonzero series; the recursion on N = r returns a₀…a₁₀ equal to the planted coefficients exactly | `ric-gamma`, `jets-urr`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `jets-even-b1`, `jets-even-solve`, `jets-even-a6`, `plantj-src` |
| `plant_pair` | planted blocks R = (k m + m k)/4 in the valuation regimes of pm1 and even: the pair is recovered through the stated order, ρ³O₋, ρ³O₊ and √Δ equal the hand-typed closed forms, and the typed O of each planted covector equals sympy differentiation in (x, ρ) | `frob-rho`, `pair-vieta`, `norm2`, `plantp-pass`, `plantp-fail` |
| `taylor_pm1`, `taylor_pm1m` | at g = 1/3, 2, −3/2 (pm1) and the negatives (pm1m): a₂ = f(1/6 − g²)/2; the slope of a_{j+1} at order j is 12 j (j + 1) g³ for j = 1…11; N(F) = 0, #167's typed N(F) = 0 and the determinant of the six entries 0, each through the order the series layer knows (K − 1) | `ric-gamma`, `jets-urr`, `typed-n`, `deta-prec`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `slope-typo` |
| `taylor_even` | the order-4 polynomial in B is 64B³(5B − 2); a₂, a₄, a₆ = 2/5, −22/125, 998/10625; the slope of a_{2k} at order 2k + 2 is 128/125((2k + 2)² + 4) for k = 2…7 (found, not derived); N(F) = 0, typed N, determinant 0 through the known order; the b₁ = 0 branch F = 1 + Cη⁴ + Bη⁶ gives −8192C³η¹⁰ with orders below 10 zero | `ric-gamma`, `jets-urr`, `typed-n`, `jets-even-b1`, `jets-even-solve`, `jets-even-a6`, `even-slope`, `even-cubic`, `even-b0` |
| `pair_pm1`, `pair_pm1m`, `pair_even` | Δ = g²/4 + … (pm1, pm1m; even: 16/25 η² + …), √Δ = \|g\|/2 + … (even: 4/5 η + …); (k m + m k)/4 rebuilds the six entries to the known order; ρ³O₋ starts at η⁰ and ρ³O₊ at η² (even: η² and η⁶, even exponents only in O±, h, S11) | `ric-gamma`, `jets-urr`, `frob-rho`, `pair-vieta`, `norm2`, `deta-prec`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `jets-even-b1`, `jets-even-solve`, `jets-even-a6` |
| `obstruction_pm1`, `obstruction_pm1m`, `obstruction_even` | at g = 1/3, 2, −3/2 (pm1), their negatives (pm1m), and on the even series: ρ³O₊, ρ³O₋, h and S11 over the range #349 prints equal #349's printed coefficients, exact rational equality | `ric-gamma`, `jets-urr`, `frob-rho`, `pair-vieta`, `norm2`, `tgt-typo`, `tgt-pm1`, `tgt-pm1m`, `tgt-even`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `jets-even-b1`, `jets-even-solve`, `jets-even-a6` |
| `points_pm1` | the same at the two further values g = 5/4, 7/3 on pm1 | `ric-gamma`, `jets-urr`, `frob-rho`, `pair-vieta`, `norm2`, `tgt-typo`, `tgt-pm1`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5` |
| `symbolic_g` | with g a symbol (an element of ℚ(g), #347's field generator F): a₂, the slopes, N = 0 and the six-entry determinant, and O±, h, S11 over the printed range equal #349's printed polynomials in g as field elements; pm1 and pm1m | `ric-gamma`, `jets-urr`, `frob-rho`, `typed-n`, `pair-vieta`, `norm2`, `deta-prec`, `tgt-typo`, `tgt-pm1`, `tgt-pm1m`, `jets-pm1-solve`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `slope-typo` |
| `mirror` | from this script's own series: ρ³O± of F(0) = −1 at g equals minus ρ³O± of F(0) = +1 at −g; h and S11 equal | `ric-gamma`, `jets-pm1-a3`, `jets-pm1-a5`, `jets-pm1m-a4`, `mir-sign` |
| `truncation` | the leading coefficients of ρ³O₋ and ρ³O₊ are known and equal to the large-K value at the m #349 prints (3, 5 for pm1, pm1m; 6, 10 for even), and from the first m this script reports them known up to K = 9 (14 for even); K and K + 3 (even: K + 4) agree on every common known coefficient of O₋, O₊, h, S11 and the known order grows by 3 (4) | `ric-gamma`, `jets-urr`, `deta-prec`, `trunc-lead` |
| `direct` | pm1 at g = 2, pm1m at g = −2 and the even series, K = 8: the explicit truncated function differentiated in (x, ρ) (#347's `direct_functions`) at 100 digits, at η = 1e-2 and 1e-4; the remainders of the series for O₋ and O₊ against it fall like η^prec (ratio < (1e-2)^(prec−1)/10, the remainder-ratio test of #376) | `ric-gamma`, `jets-urr`, `frob-rho`, `dir-norm`, `pair-vieta`, `norm2` |

The direct path (`direct`, K = 8, 100 digits; the ratio is remainder at η = 10⁻⁴ over remainder at η = 10⁻² against the
bound (10⁻²)^(prec−1)/10 for a series known below η^prec; the F(0) = 1 and F(0) = −1 lines are identical):

| series | known through | remainder at 10⁻² | remainder at 10⁻⁴ | ratio | bound |
|---|---|---|---|---|---|
| F(0) = ±1, O₋ | η⁵ | 2.33e-7 | 3.57e-19 | 1.53e-12 | 1e-11 |
| F(0) = ±1, O₊ | η⁷ | 2.2e-11 | 1.37e-28 | 6.25e-18 | 1e-15 |
| even, O₋ | η⁴ | 9.47e-11 | 9.47e-23 | 1.0e-12 | 1e-9 |
| even, O₊ | η⁸ | 1.08e-21 | 1.07e-41 | 9.99e-21 | 1e-17 |

The run of record ([`conical_closure_eta0_ind2_output.txt`](conical_closure_eta0_ind2_output.txt), script e79bab1,
sha256 63e8a5d6…6856, raw folder `I428-rpi5`, `logs/run_02.*`, raw commit 928a5339): exit 0; the 23 checks take 261
s (`symbolic_g` 57 s, `truncation` 60 s, `taylor_pm1` and `taylor_pm1m` 34 s each, `direct` 26 s, `points_pm1` 21 s,
`plant_jets` 14 s), the 30 controls bring the run to 2 h 10 min 08 s wall on a Raspberry Pi 5 (one process, nice 10),
peak 134 MiB, stderr empty.

No control was silent and none failed a check outside its declared set. Two of the declared sets deserve a remark.
`ric-gamma` fails 16 of its 19 checks by an exception, not by a False: with the Christoffel sign flipped the jet
recursion finds that order 0 of N does not vanish and asserts. The four single-coefficient `jets-*` mutations are not
seen by `truncation`: it compares runs of the same mutated recursion at different K, and the changed coefficient is the
same at every K that contains it.

History of the script. Development runs (raw `dev/`) preceded the frozen script; the one criterion changed after a
number was seen is `truncation`, which first expected #349's m for the leading coefficient of O₊ to be the first known
order (5 and 10) and was rewritten to test the coefficient at #349's m and report the first m measured here (§4; raw
README §0, §7). It was changed in development, before the criteria were committed to raw and before run_01 (the planted
checks and guards, 9 of 9, 24 s) and run_02. The four single-coefficient `jets-*` mutations first fired `truncation` by
a `KeyError` inside the mutation code, which is a fire for the wrong reason; they were guarded (`3 in a`, …) and
measured again (the first logs are kept in raw `dev/ctl/superseded_keyerror/`). No criterion changed between the
criteria commit and run_02.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/conical_closure_eta0_ind2.py --no-controls          # the 23 checks, about 4.5 min on a Raspberry Pi 5
    python3 notes/warp/conical_closure_eta0_ind2.py --mutate=NAME          # one control, about 4.5 min
    python3 notes/warp/conical_closure_eta0_ind2.py --only=plant_jets,plant_pair   # the planted checks, about 15 s
    python3 notes/warp/conical_closure_eta0_ind2.py                        # the checks, then every control (about 2 h 10 min)

## 7. Proposed text for `conical_closure_eta0.md` (not applied)

In §3, after the sentence on #376, add: "#428 ([`conical_closure_eta0_ind2.md`](conical_closure_eta0_ind2.md))
recomputed the F(0) = ±1 families and the even solution with #347's pair and its own Taylor recursions: O₊ η²…η⁸, O₋
η⁰…η⁸, h η²…η¹², S₁₁ η⁻²…η⁸ (F(0) = ±1) and O₊ η⁶…η¹⁰, O₋ η²…η¹⁰, h η⁴…η¹⁶, S₁₁ η⁻²…η¹⁰ (even) equal the printed series
exactly, at five values of g and as identities in ℚ(g) for F(0) = ±1 (*checked symbolically*)."

In the row "orders of F needed", replace "of O₊ through η⁶ and η⁵; on the even solution η⁶ and η¹⁰" by the measured
values on F(0) = ±1 and the even solution, or add "#428 finds the leading coefficient of O₊ known and final from a₃
(F(0) = ±1) and from a₆ (even)"; the generic family (η⁶) is not covered by #428.

In §5, add "For the F(0) = ±1 families and the even solution the independent route of #428 shares only the metric, the
normalization and N."
