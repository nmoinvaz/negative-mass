# #377: the four weight-7 masters of #316 by Euler sums

Status: the four masters #316 left identified by PSLQ, ⟨lt⁴D₃⟩, ⟨lt⁴θC⟩, ⟨lt³θK₂⟩ and ⟨lt²CK₂⟩, are **derived** here and equal #316's closed forms **coefficient by coefficient** (exact, sympy) and, as numbers, to 117.9 … 120.7 digits against #316's 119-digit quadrature (criterion F) and to 39.8 … 44.3 digits against a quadrature of their definitions made here (QD).
The first three come from Euler sums of weight 7, each reduced to ζ(7), π²ζ(5), π⁴ζ(3) by exact linear algebra on the relations among multiple zeta values; the fourth follows from the first three and ⟨lt⁴P₁₂⟩ by the exact relation of #316. Every step has a check; each check has a mutation that fires it (17 controls of record, 17 on target).
No PSLQ value of #316 is an input: its closed forms are read by the last check only (declared in the raw README before any master was evaluated).
With the four masters derived, **Ω₆ and f₇ are derived** (#316's reduction with its four identified masters replaced by these), modulo what #316 lists as not re-derived and the relations among multiple zeta values listed below, which are taken from the literature.
No sentence here claims novelty. Prior work used: #263 (the Beta function of ∫(2 cos θ)^a cos 2nθ, Euler sums), #264, #316 (the exact system and the masters), the references below.
Raw folder `negative-mass-raw/I377-mac` (README first, with the criteria, the amendments A1 and A2 and the declared sets). Every number is in `order8_masters_output.txt` (the runs of record) unless it names another raw file.

## Result

| master | derived (exact) | equals #316's closed form | against #316's quadrature (119 digits) | against own quadrature |
|---|---|---|---|---|
| ⟨lt⁴D₃⟩ | π(−43π⁴ζ(3) + 48π²ζ(5) + 7560ζ(7))/384 | yes | 120.7 digits | 39.9 |
| ⟨lt⁴θC⟩ | π(−43π⁴ζ(3) − 20π²ζ(5) + 5400ζ(7))/320 | yes | 119.4 | 44.3 |
| ⟨lt³θK₂⟩ | π(−16π⁴ζ(3) + 48π²ζ(5) + 837ζ(7))/384 | yes | 119.6 | 41.2 |
| ⟨lt²CK₂⟩ | π(−19π⁴ζ(3) + 120π²ζ(5) + 1050ζ(7))/960 | yes | 117.9 | 44.3 |
| ⟨lt⁴P₁₂⟩ (intermediate) | π(8π⁴ζ(3) + 12π²ζ(5) − 675ζ(7))/96 | not in #316's list | not in its files | 39.8 |

`run_02_nominal` (18 checks) and the run of record `run_03_nominal` (19 checks, MZ5 added) pass every check, exit status 0, no stderr; the controls are below. The derived values are the same in both.

## The derivation

Notation as `omega6_reduction.md`: lt = ln(2 cos θ), C = Cl₂(π − 2θ), D₃ = Cl₃(π − 2θ) + ¾ζ(3), K₂ = ∫₀^θ lt², P₁₂ = Re S₁,₂(−e^{2iθ}), ⟨f⟩ = ∫₀^{π/2}f dθ.

1. **Generating function.** For g(x) = Σ_{n≥1}ã_nxⁿ and x = −z = −e^{2iθ}, Re g on the circle is Σã_n(−1)ⁿcos 2nθ, and ∫₀^{π/2}(2 cos θ)^b cos 2nθ dθ = (π/2)G(b)(−1)ⁿ(−b/2)ₙ/(1 + b/2)ₙ with G(b) = Γ(b + 1)/Γ(b/2 + 1)² (the Beta function, #263). The signs cancel:

       ⟨(2 cos θ)^b Re g⟩ = (π/2)G(b) Σ_n ã_n (−b/2)ₙ/(1 + b/2)ₙ,    ⟨lt^j Re g⟩ = j! [b^j] of it.

   With β = b/2: (−β)ₙ/(1 + β)ₙ = −β/(n + β) · exp(−2Σ_{j odd}β^jH^{(j)}_{n−1}/j), and G(b) = exp(Σ_{k≥2}(−1)^kζ(k)(1 − 2^{1−k})b^k/k) = 1 + ζ(2)b²/4 − ζ(3)b³/4 + … Define T_i(g) = Σ_nã_n[β^i](−β)ₙ/(1 + β)ₙ; then ⟨lt^j Re g⟩ = j!(π/2)Σ_{i=1}^{j}2^{−i}T_i[b^{j−i}]G.
2. **The four g** (f = ln(1 − x) = lt + iθ on the circle; S_{s…}(m) the nested harmonic sums Σ_{m≥k₁>…≥1}Πk_i^{−s_i}):

   | g | ã_n | Re g(−z) |
   |---|---|---|
   | Li₃(x) | 1/n³ | D₃ − ¾ζ(3) |
   | f Li₂(x) | −[H^{(2)}_{n−1}/n + 2H_{n−1}/n²] | lt(θ² − π²/12) + θC |
   | S₁,₂(x) | H_{n−1}/n² | P₁₂ |
   | f S₁,₂(x) | −[S_{2,1}(n−1)/n + 3S_{1,1}(n−1)/n²] | lt P₁₂ − θ(K₂ − θ³/3) |
   | f Li₃(x) (second route) | −[H^{(3)}_{n−1}/n + H^{(2)}_{n−1}/n² + 2H_{n−1}/n³] | lt(D₃ − ¾ζ(3)) − θ(2θ³/3 − π²θ/6) |

   The masters: ⟨lt⁴D₃⟩ = ⟨lt⁴Re Li₃⟩ + ¾ζ(3)⟨lt⁴⟩; ⟨lt⁴θC⟩ = ⟨lt⁴Re f Li₂⟩ − ⟨lt⁵θ²⟩ + (π²/12)⟨lt⁵⟩; ⟨lt⁴P₁₂⟩ = ⟨lt⁴Re S₁,₂⟩; ⟨lt³θK₂⟩ = ⟨lt⁴P₁₂⟩ + ⅓⟨lt³θ⁴⟩ − ⟨lt³Re f S₁,₂⟩ (f S₁,₂ has weight 4, so its weight-7 term is b³, not b⁴ as the issue text says).
   The Beta moments ⟨ltⁿθ^{2j}⟩ come from (π/2)Γ(b + 1)/(Γ(1 + (b + a)/2)Γ(1 + (b − a)/2)) (19 of weight ≤ 7, BETA). ⟨lt²CK₂⟩ is the exact relation of #316 (MV, `order8_reduce_mv2.py`, 4 s):
   ⟨lt²CK₂⟩ = ⅔⟨lt³θK₂⟩ − ⅙⟨lt⁴P₁₂⟩ + (1/18)⟨lt⁴D₃⟩ − (1/18)⟨lt⁴θC⟩ + (713/34560)π⁵ζ(3) + (5/96)π³ζ(5) − (27/16)πζ(7); the four others are its free masters.
3. **Euler sums.** The product ã_n·[β^i](…) is a polynomial in 1/n and nested sums at n − 1; the stuffle (quasi-shuffle) product writes it as Σ n^{−p}S_c(n − 1), and Σ_nn^{−p}S_c(n − 1) = ζ(p, c) (n > k₁ > …, p ≥ 2). All 18 sums T_i of weight ≤ 7 (the weight is wg + i) are Q-combinations of 1 … 30 convergent MZVs, none alternating. In π, ζ(3), ζ(5), ζ(7):

   | g | T₁ | T₂ | T₃ | T₄ |
   |---|---|---|---|---|
   | Li₃ | −π⁴/90 | −π²ζ(3)/3 + 5ζ(5) | −67π⁶/11340 + 3ζ(3)² | −7π⁴ζ(3)/45 − 2π²ζ(5)/3 + 105ζ(7)/4 |
   | f Li₂ | π⁴/72 | −π²ζ(3)/2 + ζ(5)/2 | 109π⁶/22680 + 6ζ(3)² | −17π⁴ζ(3)/60 − π²ζ(5) + 15ζ(7) |
   | S₁,₂ | −π⁴/360 | π²ζ(3)/6 − ζ(5) | π⁶/3240 − 3ζ(3)²/2 | 7π⁴ζ(3)/90 + π²ζ(5)/3 − 75ζ(7)/8 |
   | f S₁,₂ | ζ(5)/2 | π⁶/11340 − 2ζ(3)² | 19π⁴ζ(3)/72 − π²ζ(5)/4 − 313ζ(7)/16 | — |
   | f Li₃ | −π²ζ(3)/6 + 3ζ(5) | −31π⁶/3780 + 5ζ(3)²/2 | −4π⁴ζ(3)/15 − π²ζ(5)/6 + 85ζ(7)/2 | — |

   (f S₁,₂ and f Li₃ have weight 4, so T_i has weight 4 + i and only i ≤ 3 is of weight ≤ 7.) The weight-7 content of the three Euler masters is T₄(Li₃), T₄(f Li₂), T₄(S₁,₂) and T₃(f S₁,₂), the last a sum of 22 MZVs, the first 8, 30 and 15.
   **By hand, ⟨lt⁴D₃⟩:** ⟨lt⁴Re Li₃⟩ = 12π[T₄/16 + ζ(2)T₂/16 − ζ(3)T₁/8] = (3π/4)(−17π⁴ζ(3)/90 + π²ζ(5)/6 + 105ζ(7)/4), and ⟨lt⁴⟩ = 19π⁵/480, so ⟨lt⁴D₃⟩ = π[−(17/120 − 19/640)π⁴ζ(3) + π²ζ(5)/8 + (315/16)ζ(7)] = π(−43π⁴ζ(3) + 48π²ζ(5) + 7560ζ(7))/384.
4. **The multiple zeta values** (`order8_masters_mzv.py`). For the 63 admissible ζ(s₁, …, s_k) (s₁ ≥ 2) of weight 2 … 7 the unknowns are the values; the relations, weight by weight, are the stuffle and shuffle products of every pair of admissible values (ζ(a)ζ(b) is a known polynomial of lower weight), duality, and Hoffman's relation
   Σ_iζ(s₁, …, s_i + 1, …, s_k) = Σ_iΣ_{j=0}^{s_i−2}ζ(s₁, …, s_i − j, j + 1, …, s_k). Solved exactly over Q with ζ(2) and the odd ζ(w) as symbols:

   | weight | unknowns | relations | rank | free |
   |---|---|---|---|---|
   | 3 | 2 | 2 | 1 | ζ(3) |
   | 4 | 4 | 5 | 4 | none |
   | 5 | 8 | 16 | 7 | ζ(5) |
   | 6 | 16 | 36 | 16 | none |
   | 7 | 32 | 96 | 31 | ζ(7) |

   (weight 3 to 7: the system is consistent and fixes every value except ζ(w) at odd w: MZ4.) Every one of the 63 closed forms agrees with an evaluator that shares only the encoding of a composition as a word (iterated integrals split at ½, power series, 60 digits) to 3e-60 (MZ3). Examples: ζ(4, 3) = 17ζ(7) − 10ζ(2)ζ(5), ζ(5, 1, 1) = 5ζ(7) − 2ζ(2)ζ(5) − ζ(2)²ζ(3)/2; ζ(q, 1) for q = 2 … 6 equals Euler's formula (MZ5). The table of all 63 is in `order8_masters_output.txt` (`ZETA…`). At weight 8 the same system leaves one free value, ζ(6, 2) (`dev_w8_rank_probe.log`).

## Which results are taken from the literature, which are derived here

- **Taken** (named, not re-proved): the Beta integral (as #263); the stuffle and shuffle products and duality of multiple zeta values (Borwein, Bradley, Broadhurst, Lisoněk, *Special values of multiple polylogarithms*, Trans. Amer. Math. Soc. 353 (2001) 907–941, arXiv math/9910045: bibliographic data verified, the statements not re-read in this task); Hoffman's relation (Hoffman, *Multiple harmonic series*, Pacific J. Math. 152 (1992) 275–290: the paper's existence and pages verified at msp.org, **the form of the relation above not read from the paper** (*unverified* as a citation; the relation is checked in use by the 63 numerical values and its absence fires MZ4 under `no_hoffman`)); Cauchy's theorem and #316's exact system (as #316).
- **Context, not used as an input:** Flajolet and Salvy, *Euler sums and contour integral representations*, Experiment. Math. 7 (1998) 15–35 (verified): that an Euler sum of weight w is a Q-combination of MZVs of weight w. Euler's formula for ζ(q, 1) (*unverified* reference) is compared in MZ5 and not used.
- **Derived here:** the 18 Euler sums, the 63 MZV closed forms (exact linear algebra; every one against the evaluator), the four masters and ⟨lt⁴P₁₂⟩.
  The seven classical Euler sums of #263 and the closed forms of Ω₀ … Ω₅ are inputs of #316 and not re-derived here.

## Checks and their controls

`order8_masters.py` (parts `mzv series es quad low w7 final table`; `--mutate=NAME`) has the checks below in the nominal run of record (`run_03_nominal`, exit status 0); each can fail.

| id | check | result |
|---|---|---|
| MZ1 | stuffle expansions against exact nested sums, m = 12, 25 (30 products) | exact |
| MZ2 | evaluator against 8 classical values | ≥ 60 digits |
| MZ3 | 63 closed forms against the evaluator | 3e-60 |
| MZ4 | the relation system is consistent; free unknowns as in the table | pass |
| MZ5 | ζ(q, 1), q = 2 … 6, against Euler's formula | ≤ 1e-50 |
| BT1 | the series formula against quadrature of the polylogarithm form, b = 2, 4, 6 (the sum terminates; several values are exactly 0), five g | ≤ 3e-60 |
| BT1odd | b = 1, 3 (series to n = 3000 and a tail fit) | ≤ 9e-19 |
| BT2 | the Taylor coefficients exactly against explicit convolutions to n = 100; generating functions at |x| = 0.4 | exact; ≤ 1.5e-42 |
| BT3 | the β-expansion of (−β)ₙ/(1 + β)ₙ against exact series, n = 1, 2, 7, 12 | exact |
| BT4 | G(b) through b⁷ against mpmath | pass |
| BETA | 19 Beta moments against `order8_reduce_mv2.py` and 6 against quadrature | exact; ≥ 52 digits |
| ES | each of the 18 Euler sums: closed form against the MZV evaluator and against the partial sums of the definition (the β-series by successive multiplication) with a tail fit | 60 digits; 10.0 … 18.3 digits |
| ID | the generators' definitions against the polylogarithm forms | 2.3e-46 |
| MVq | the relation for ⟨lt²CK₂⟩ against my own quadrature of the five masters | 1.6e-40 |
| MV | #316's system re-solved: four free masters, the relation as above | exact |
| LOW | 14 masters of weight ≤ 6 from the same code against the exact system (no free master below weight 7): **planted truth, declared before the weight-7 orders** | exact, all 14 |
| QD | derived masters against my quadrature | 39.8 … 44.3 digits |
| XR | ⟨lt⁴D₃⟩ from f Li₃ at b³ (other Euler sums) equals ⟨lt⁴D₃⟩ from Li₃ at b⁴ | exact |
| F | the four masters against #316's closed forms (exact) and quadrature | exact; 117.9 … 120.7 digits |

**Controls: 17 mutations of record, 17 on target** (`order8_masters_output.txt`, last section; the set of FAIL lines equals the set declared in the raw README, amendment A2, exit status 1, no stderr; commit 2bacd42). The sets were declared from development runs `dev_*` and `dev2_*` before the runs of record, as #316 and #263 did; the first declaration of the README (before any code) was wrong for nine of them (raw README A2 lists the differences).
Groups: formula and coefficients (`beta_sign`, `an_fL2`, `an_S12`, `an_fS12`, `rho_h3`, `G_coef`, `beta_moment`, `xr_term`) 8; reduction (`stuffle_diag`, `shuffle_drop`, `hoffman_sign`, `no_hoffman`, `zeta_closed`, `mid_split`) 6; conversion and assembly (`conv_stuffle`, `mv_coef`, `assemble_third`) 3.
Each mutation fires at least the check of its own step: `beta_sign` BT3 and BT1, `an_*` BT2, `rho_h3` BT3, `G_coef` BT4, `beta_moment` BETA, `stuffle_diag` MZ1, `conv_stuffle` BT3 and ES, `shuffle_drop`, `hoffman_sign`, `no_hoffman` MZ4 (the relation set loses rank or becomes inconsistent: the 63 closed forms do not exist, so ES, LOW, QD, XR and F are marked FAIL as well),
`mid_split` MZ2, `zeta_closed` MZ3z and MZ5, `mv_coef` MVq, `xr_term` XR, `assemble_third` F and QD. F fires on every mutation that changes a master of weight 7 and on none of `xr_term` and `mid_split`.

## Defects and discrepancies

- **run_01 marked F FAIL by my bug** (`run_01_nominal.*`, kept): the 119-digit quadrature strings of #316 were parsed at the 60-digit working precision of the run, so the numeric part read 61 digits; the exact part held. Fixed in the check only (140-digit comparison); I had seen F's exact result when the later runs were made. The derivation was not changed in response (raw README A1).
- **Declared sets that were wrong** (raw README A1, A2): `mid_split` cannot fire F (the evaluator is not on the path of the closed forms); the declared set of `beta_sign` and others lacked checks they reach (XR, QD) or listed LOW where it is silent; 63 values (not 60) in MZ3; the check MV as declared could not see a wrong coefficient (MVq added).
- **Declared silences that are results.** `G_coef` (the b³ coefficient of G) and `rho_h3` (the H^{(3)} term) leave LOW silent: both first enter at weight 7, so the planted weight ≤ 6 orders cannot see them; BT4, BT3, QD, F and XR do. `mid_split` fires only the evaluator's checks.
- **The task text** says "expanded to b⁴" for all four g: f S₁,₂ is of weight 4, its weight-7 order is b³.
- **Tail fits.** The partial-sum check of ES agrees to 10.0 … 10.7 digits for T₄(f Li₂), T₄(S₁,₂) and T₃(f S₁,₂) (the fit limit with logs at n = 3000), 15.7 … 18.3 for the other 15; its bar is 7 digits. The exact agreement with the MZV closed forms is the stronger check.
- **Shared machinery.** The conversion of sums to MZVs and the relations use one stuffle function (checked by MZ1 against exact nested sums, and by ES against partial sums of the definitions). The closed forms and the evaluator share only the composition-to-word encoding. #316's exact system and `beta_family` are inputs and the Beta table of this script is checked against it (BETA) and against quadrature.
  The independent checks of the masters are #316's PSLQ closed forms (F, exact), #316's quadrature, and my own quadrature through polylogarithms (QD), none of which is on the derivation's path.

## What the code proves, and what it assumes

*Checked symbolically* (exact rationals or sympy residual 0): the stuffle expansions (MZ1), the β-expansion (BT3), the Taylor coefficients (BT2), the exact solution of the relation system and the closed forms of the 63 MZVs given the relations (MZ4), the 18 Euler sums as combinations of MZVs, the assembly of the masters (LOW, XR), the exact equality with #316's closed forms (F, part a).
*Numerical evidence*: BT1, BT1odd, BT4, BETA (against quadrature), MZ2, MZ3, MZ5, ES, ID, MVq, QD, F part b.
*Assumed facts*, named: the relations (stuffle, shuffle, duality, Hoffman) are true as stated (the code generates them; MZ1 tests its stuffle, the 63 numerical values test the whole system, and the relation set would have to be wrong in a way that preserves 60-digit agreement for all 63 values to fail unnoticed); the Beta integral and the exchange of the sum and the integral on |z| = 1 (checked numerically by BT1 and BT1odd for the five g, not proved here: the series converges absolutely for Li₃, f Li₂ and S₁,₂, conditionally for f S₁,₂ and f Li₃ (ã_n ~ −ζ(3)/n), and the sum is the limit of the integral over |z| = r < 1 as r → 1);
the inputs of #316 (E0, Ω₀ … Ω₅, the lemmas of #264, the finite-part calculus, Cauchy's theorem for the mean-value relations).
**This is a computer-assisted derivation. It has had no independent review.** The solver's uniqueness (rank 31 of 32 at weight 7) means the values follow from the relations; it does not prove that the relations are all that hold, and nothing here depends on that.

## Proposed text (not applied)

- **omega6_reduction.md.** In the status paragraph and "What each status word covers": the four masters are *derived* by Euler sums (#377, `omega6_masters.md`), equal to the identified closed forms coefficient by coefficient; replace "Ω₆ is therefore **not** claimed derived: three of its coefficients rest on PSLQ through four masters" by "Ω₆ is derived (the four weight-7 masters from Euler sums reduced by exact linear algebra on relations among multiple zeta values, #377), with the inputs listed above as not re-derived". The "Identified" bullet becomes "Derived (#377); PSLQ had found the same closed forms". Recommended task 1 is done.
- **omega6.md, status line** (after #316's replacement): "… *derived* (#316, #377): the weight-7 part rests on four masters derived by Euler sums of weight 7".
- **README.md, Result.** Ω₆: "computed (two grids, 430.8 digits) and reproduced by a by-hand reduction of G₈ (#316), *derived* with the four weight-7 masters from Euler sums (#377)".
- **Paper III (#210).** "The eighth term is derived: #316's reduction of G₈ gives Ω₆ in terms of 105 masters of weight ≤ 7 fixed by the Beta function, mean values of holomorphic monomials and integrations by parts, and four masters of weight 7 that are Euler sums of weight 7; these reduce to ζ(7), π²ζ(5), π⁴ζ(3) by the stuffle and shuffle products, duality and Hoffman's relation among multiple zeta values." The "how this work was done" section records the language model, sympy and mpmath as AGENTS.md asks.

## Recommended tasks

1. **Weight 8 for #378 (where ζ(5, 3) enters).** What: run `order8_masters_mzv.py` at weight 8 (the system leaves one free value, ζ(6, 2) ≡ ζ(5, 3) mod products, `dev_w8_rank_probe.log`), take the free masters at weight 8 that the exact system of #316 extended to weight 8 leaves, and derive each by Euler sums as here. Why: it would make f₈ derived as f₇ now is. Acceptance: the rank test at weight 8 (63 of 64), every weight-8 MZV against the evaluator to 40 digits, each master against a PSLQ in a basis with ζ(5, 3) and against quadrature, a control per step. Depends on #377, #378.
2. **G₉ for #379.** The chain, integrand and integrations by parts of `order8_reduce_ibp.py` cost seconds at G₉; only the masters of weight 8 are new (the same list as task 1). Depends on task 1.
3. **A second derivation of the T_i by a different method** (Flajolet–Salvy contour integrals, or the Mellin–Barnes form of the b-expansion), for the weight-7 sums only: a check that shares no relation with the double-shuffle system. Acceptance: T₄(Li₃) and T₃(f S₁,₂) equal the closed forms above to 30 digits and symbolically, with a control. Low priority, since the evaluator already checks all 18 to 60 digits.

## Files

- `order8_masters.py` (parts `mzv series es quad low w7 final table`; `--mutate=NAME`, `--out=FILE`), `order8_masters_mzv.py` (compositions, stuffle, shuffle, duality, Hoffman, the exact solver, the numeric evaluator), `order8_masters_output.txt` (the runs of record, then the controls' summary).
  The commands run as written from `notes/wormhole_largeD` with the project's `.venv` (mpmath, sympy), the raw clone beside the checkout: `python3 order8_masters.py` (the nominal run, about 3 min on a loaded M5) and `python3 order8_masters.py --mutate=conv_stuffle` (a control). It imports `order8_reduce_mv2.py` (the exact system, #316) and reads `negative-mass-raw/I316-mac/masters_119*.json` in the last check only.
- Raw: `negative-mass-raw/I377-mac`: README with the criteria, amendments and declared sets, `run_*` (nominal), `dev_*`, `dev2_*`, `ctl_*` (controls), `masters_derived_*.json`, `ctl_queue.sh`, `ctl_summary.py`, `declared_sets.json`.
