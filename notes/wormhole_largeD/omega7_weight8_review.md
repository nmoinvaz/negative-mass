# #413: an independent derivation of #378's six free weight-8 masters

A language model (Claude Code, run for the author) wrote the script and this note and ran them; no person has reviewed either yet.

Status: all six weight-8 masters of #378's table, `⟨lt²θC P₁₂⟩`, `⟨lt³C K₂⟩`, `⟨lt³θ³C⟩`, `⟨lt⁴θK₂⟩`, `⟨lt⁵D₃⟩`,
`⟨lt⁵θC⟩`, were derived again by a separate implementation and **agree with #378 in all 24 coefficients, exactly**
(*checked symbolically*, exact rational arithmetic, two routes of mine against each other and against #378). Each master also
agrees with my own quadrature of its definition to 5·10⁻¹⁸ or better (*numerical evidence*, 25 digits). No sentence here claims novelty.

**The review is not blind.** Before computing anything I read `omega7_weight8.md` whole, so I had seen #378's coefficient table
(the brief asked for the definitions only). What stands in for blindness is that my route has no free parameter and nothing in it was
fitted to a value I had seen; it has planted controls with known answers (below); and the numerical agreement with the definitions is
my own. I did not open `order8_masters_mzv.py`, `order9_reduce*.py` or any other #378/#379 code.

**The route is not independent of #378's method, only of its code.** #378 also closes the system with #377's Euler-sum route, so both
routes expand the Beta integral and sum an Euler sum. What differs: the organization (a bivariate generating function in the exponent
`b` of `2 cos θ` and the phase `ε` of `e^{iεθ}`, against #378's), the representation of the real generators (holomorphic polynomials
with coefficients in Q(i)[θ, ζ₂, ζ₃], rather than real and imaginary parts), the reduction of the Euler sums (the Data Mine table
`mzvlow.h` and my own duality, rather than #378's relation solver and MZV module), and every line of code.
A mistake that sits in the Beta-integral/Euler-sum idea itself would not be caught by agreement between the two routes; it is caught
by my quadrature of the definitions (column "quadrature" below) and by #378's own quadrature, which agrees with its closed
forms to 117.5–119.7 digits.

Raw folder `negative-mass-raw/I413-mac` (README first: every check, bar and mutation, with its effect in a development run, written
before any weight-8 value). Script `omega7_weight8_review.py`, output `omega7_weight8_review_output.txt`, mutation runs on real data
`omega7_weight8_review_mutations_output.txt`.

## Result

Each master is π × (c₁π⁸ + c₂π²ζ(3)² + c₃ζ(3)ζ(5) + c₄ζ(5, 3)). "Mine" is route A (inversion identities) and equals route B
(real and imaginary parts, no inversion identity) exactly. "#378" is its table, parsed from `omega7_weight8.md` by the script, last.

| master | c₁ (π⁸) | c₂ (π²ζ(3)²) | c₃ (ζ(3)ζ(5)) | c₄ (ζ(5, 3)) | #378 | my quadrature, difference |
|---|---|---|---|---|---|---|
| ⟨lt²θC P₁₂⟩ | 12049/54432000 | −15/64 | 17/16 | −41/80 | agree | 9·10⁻²⁸ |
| ⟨lt³C K₂⟩ | −21821/7257600 | 27/64 | 285/16 | 81/16 | agree | 5·10⁻²⁸ |
| ⟨lt³θ³C⟩ | −587/483840 | 9/16 | 9/4 | 9/4 | agree | 4·10⁻²⁷ |
| ⟨lt⁴θK₂⟩ | −42937/18144000 | 15/32 | 141/8 | 81/20 | agree | 8·10⁻²⁰ |
| ⟨lt⁵D₃⟩ | −19337/1814400 | 55/32 | 465/16 | 27/4 | agree | 5·10⁻¹⁸ |
| ⟨lt⁵θC⟩ | −57803/7257600 | 15/8 | 75/2 | 27/4 | agree | 2·10⁻²⁶ |

"Agree" means the four rationals are equal to #378's, as fractions. What was shared with #377/#378 is the same for every row:
the notation and the definition of the master (taken from `omega7_weight8.md`), the Beta integral and the Euler-sum idea, and the
Data Mine table as a third-party source (#414/#415 already read #378's MZV values against it). Not shared: the relation solver,
the MZV module, the IBP/chain/F-polynomial code, the representation of the generators, the code. The weight-7 forms of #377 are used
as planted truth only.

The `⟨lt⁵D₃⟩` difference, 5.2·10⁻¹⁸, is the largest and is inside the declared bar of 10⁻¹⁷. The closed form is exact, so this
is the size of the quadrature's error (probably the logarithmic endpoint singularity of `lt⁵` at θ = π/2; not tested).

## Method

x = −e^{2iθ}. Then f = ln(1 − x) = lt + iθ, L = Li₂(x) = (θ² − ζ₂/2) − iC, Re Li₃ = D₃ − ¾ζ₃, Im Li₃ = −ζ₂θ + 2θ³/3, S = S₁,₂(x).
Each real generator is a polynomial in (θ, L, Li₃, S) with coefficients in Q(i)[ζ₂, ζ₃]:

- C = i(L − θ² + ζ₂/2)
- D₃ = Li₃ + iζ₂θ − (2i/3)θ³ + ¾ζ₃
- P₁₂ = ½(Li₃ − 2iθL + (4i/3)θ³ + ζ₃)
- K₂ = −iS + (i/2)Li₃ + θL − θ³/3 + (i/2)ζ₃

They follow from conj L = −L − ζ₂ + 2θ², conj Li₃ = Li₃ + 2iζ₂θ − (4i/3)θ³, conj S = −S + Li₃ − 2iθL + (4i/3)θ³ + ζ₃ and
K₂ = Im S + θ³/3, each derived by differentiating in θ (d L/dθ = −2if, d Li₃/dθ = 2iL, d S/dθ = i f²) with the constant fixed at θ = 0.

For a monomial H in (f, L, Li₃, S) with Taylor coefficients aₙ, the Beta integral gives

F_H(b, ε) = (1/π) ∫₋π/₂^π/₂ (2 cos θ)^b e^{iεθ} H(x) dθ = a₀ G − G Σₙ≥₁ aₙ (v/n) ∏ⱼ<ₙ (1 − v/j) / ∏ⱼ≤ₙ (1 + u/j),

u = (b + ε)/2, v = (b − ε)/2, G = Γ(1 + b)/(Γ(1 + u)Γ(1 + v)). The product is expanded as exp of harmonic sums in (b, ε); the n-sum
is a Q-combination of ζ(p, c) of depth ≤ 3, whose Taylor coefficients come from my own stuffle and shuffle code. They are reduced by
the Data Mine table. The moment is ∫ ltʲθᵐ H dθ = π (−i)ᵐ j! m! [bʲεᵐ] F_H, and a master is half of the full circle.

## Checks and their controls

Every check is in the script and was declared, with its bar and its development-run effect, in the raw README before any
weight-8 value was computed. Final runs: 50 planted checks, 0 FAIL; 18 checks on the six masters, 0 FAIL; 19 in the comparison, 0 FAIL.

| group | what it shows |
|---|---|
| TAB1–TAB7 | `mzvlow.h` has the declared sha256 and 71 entries; 56 more words follow by my duality; all 127 values equal my iterated-integral evaluator to 5·10⁻⁴⁰ (my evaluator shares no code with the table); stuffle and shuffle products of table values hold exactly at weight 8 |
| ALG1–ALG6 | my stuffle and shuffle against exact finite sums and series (776 and 1872 products); Taylor coefficients of every monomial of weight ≤ 8 (490); the n-th term against direct expansion; G against Γ; F_H against quadrature, the residual scaling as t^(D+1) |
| ID | the polynomial forms of C, D₃, P₁₂, K₂ and the four conjugation identities against the definitions, 4 angles, 40 digits |
| PL-F | planted truth: H = fᵐ against the same integrals with f = lt + iθ, 120 integrals through weight 8, which exercises the whole path including ζ(5, 3) and ζ(6, 2) |
| PL-L, PL-Li₃ | planted: the polynomial parts of Re L and Im Li₃ |
| PL-CONJ | ∫ ltʲθᵏ H = (−1)ᵏ ∫ ltʲθᵏ conj H for every monomial of weight ≤ 8, 404 identities, exactly |
| PL7 | PLANT7: the five weight-7 masters of #377, both routes, exactly, before any weight-8 value; own quadrature to 10⁻¹⁹ |
| M-AB, M-Z, M-Q | the six masters: route A = route B; imaginary and parity-odd parts vanish; own quadrature of the definition |
| CMP | #378's table, read last: exact equality; with one #378 coefficient changed by 1/1000 it fires |

Mutations on the real masters (`--mutate=NAME`; development-run effects on planted data are in the raw README):

| name | change | fires on the six masters |
|---|---|---|
| `table_z53` | ζ(5,3) coefficient of ζ(6,2) in the table, −1/5 | M-AB ×5, M-Q ×6 |
| `dual_noswap` | duality without the 0↔1 swap | crash row (no value for a word) |
| `stuffle_diag` | stuffle without the merge term | M-AB ×5, M-Q ×6 |
| `shuffle_drop` | shuffle drops the interleavings that start with the second word | M-AB ×4, M-Q ×2 |
| `en_shift` | Hₙ for Hₙ₋₁ in the v part | M-AB ×5, M-Q ×6 |
| `G_coef` | sign of the ζ(3) term of ln G | M-AB ×5, M-Q ×6 |
| `sign_sum` | the n-sum added | M-AB ×5, M-Q ×6 |
| `theta_phase` | iᵐ for (−i)ᵐ | M-AB ×5, M-Q ×5 |
| `conjS_sign` | sign of ζ₃ in conj S | M-AB, M-Q |
| `K2_third` | θ³/6 for θ³/3 in K₂ | M-AB ×2, M-Q ×2 |
| `half_factor` | full circle for half | M-Q ×6 (route A = route B still) |
| `compare_perturb` | #378's c₃ of `⟨lt³θ³C⟩` + 1/1000 | CMP |
| `conjLi3_sign` | sign of iζ₂θ in conj Li₃ | **does not fire** |

`conjLi3_sign` is a blind spot of the real masters. The flipped term `iζ₂θ` of D₃ is odd in θ, so I expect it to drop out of the
symmetric integral (not tested separately), and only `⟨lt⁵D₃⟩` contains D₃ at all. The check that catches it is ID (conj Li₃ and D₃) and PL-CONJ, both on planted data, where it fires.
`half_factor` is seen by the quadrature only; routes A and B share the factor ½, and the weight-7 control PL7 fixes it.

## What the code proves, and what it assumes

It proves, in exact arithmetic, that for each master the integral equals the stated combination **if** these hold:

1. the inversion identities (derived by hand by differentiating in θ; checked numerically at four angles to 10⁻³⁰ and, through
   PL-CONJ, exactly on 404 integrals);
2. termwise integration of the Taylor series of H over the circle in the Beta integral, valid by analytic continuation in `b`
   (assumed; checked by ALG6 at degrees up to 7 and by PL-F, PL-CONJ and PL7 exactly);
3. the Data Mine table `mzvlow.h` (third-party; assumed; its 127 values are checked numerically to 5·10⁻⁴⁰ against my evaluator
   and its products against stuffle and shuffle, which a wrong entry would break, TAB4/6/7 and `table_z53`);
4. my duality and my stuffle/shuffle (tested above).

It does not prove ζ(5, 3) irreducible or the basis (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)) independent; both are conjectural at the level
of the Data Mine table and are not used for the comparison, which is equality of rationals in a fixed basis.
It does not test #378's relation solver, the rank 63 of 64, the count "98 of 124 masters carry ζ(5, 3)", or the 270 derived masters
other than these six; it says nothing about #379's step from G₉ to the masters.

## Defects and discrepancies

None in the values. Slips of the process, all reported in the raw README: reading #378's table first (above); the first
version of ALG6 failed by series truncation, not by an engine error, and was replaced by the scaling test; ALG3's first run failed on a
float in the test's own series; TAB5 was vacuous (no dual pair inside the table) and was deleted; a sign of conj Li₃ in the planning
notes was wrong and the code had the right one. The last four were fixed before any weight-8 value; the first five mutation
runs of the development table used the first ALG6.

## Proposed text (not applied)

For `omega7_weight8.md`, after the table in "Result":

> The six closed forms were derived again, independently of this note's code, in #413: a separate implementation of the Beta-integral
> and Euler-sum route (generators as holomorphic polynomials, reduction by the Data Mine table `mzvlow.h`) gives all 24 coefficients
> exactly as above, by two routes of its own, and agrees with a 25-digit quadrature of each definition to 5·10⁻¹⁸ or better. The
> reviewer had read the table before computing. The route shares the Beta integral and the Euler-sum idea with this note, not its code,
> relation solver or MZV module.

For the "Computations and checks" section of a paper that quotes the table: one sentence naming #413 and its folder, with the
words "not blind" and "same method family".

## Recommended tasks

1. Evaluate all 124 weight-8 masters of #378 with this engine (it takes any monomial in f, L, Li₃, S, and θ, lt powers) and compare
   with #378's derived values. That tests the relation system, rank 63 of 64 and the 98-of-124 count, which this review does not.
2. A review of #379's step from G₉ to the masters, which `omega7_weight8.md` does not cover and this note does not touch.
3. Apply the proposed text, or decline it.

## Files

- `notes/wormhole_largeD/omega7_weight8_review.py`: engine, checks, `--mutate=`; parts `tab alg alg6 id plant plant7 masters quad cmp`.
- `omega7_weight8_review_output.txt`: runs 1–3 of record. `omega7_weight8_review_mutations_output.txt`: the 13 mutation runs on real data.
- Raw `negative-mass-raw/I413-mac`: README (checks, bars, mutations, amendments), `dev/` (planted-data development runs, mutation effects).

## #475: all 124 weight-8 masters

Task: evaluate every weight-8 master of #378's table (`I378-mac/table_270.json`, 124 entries) with this engine and compare with
#378's closed forms. This tests #378's relation system, its rank 63 of 64 and the count "98 of 124 carry ζ(5, 3)", which #413's six
masters did not. Raw folder `negative-mass-raw/I475-mac` (README first: every check, bar and mutation with its development-run
effect, written before any value of the table; `real/forms_all124.json` committed before the table was opened). Output of record:
`omega7_weight8_review_all_output.txt`.

### Result

| stage | entries | agree | differ | ζ(5, 3) in |
|---|---|---|---|---|
| 1: only lt, θ, C, D₃, K₂, P₁₂ | 43 | 43 | 0 | 36 |
| 2: the 17 masters of `I439-mac/contrib_B.csv` (10 are in stage 1) | 7 new | 7 | 0 | 7 |
| 3: the rest | 74 | 74 | 0 | 55 |
| all | 124 | **124** | **0** | **98** |

- **Exact equality** of the four rational coefficients of ⟨m⟩/π in (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)) for each of the 124 entries.
  The table of the 124 entries (master, my form, #378's form, agree) is in the output file.
- **ζ(5, 3) count**: 98 entries have a nonzero ζ(5, 3) coefficient in my forms, 98 in #378's, the 98 of `omega7_weight8.md`.
- **Controls.** One coefficient shifted by 1/1000, every entry and position in turn: the comparison fires in 496 of 496.
  `--mutate=cmp_perturb8` (the ζ(3)ζ(5) coefficient of `lt^2*C*Q13` + 1/1000) fires CMP8 on that entry. The five weight-7 masters of
  #377 (PLANT7, both routes) pass in the regression run.
- **Two routes.** 98 entries have at most one Nielsen-type factor (K₂, P₁₂, P₁₃, Q₁₃, P₂₂, Q₂₂, P₁₄, Q₁₄, P₂₃, Q₂₃, P₃₂, Q₃₂, counted
  with multiplicity): route A (every generator through conjugation maps) and route B (no conjugation for the Nielsen factor, the
  polylog types from Bernoulli polynomials) are equal exactly. The other 26 have route A only; their checks are PL-CONJ8 (exact), ID8
  (numeric) and the quadrature.
- **Quadrature.** All 124 entries are integrated numerically from their definitions (own code: `clsin`/`clcos`, the Nielsen integral,
  s = π/2 − θ; 40 digits) and compared with my forms: 124 of 124 agree to 1.5·10⁻²⁹ or better (`lt^8`; the log singularity at θ = π/2 is the likely cause, not tested; the next is 3.0·10⁻³³ and all others are below 1.4·10⁻³⁴; bar 10⁻²⁵). The ten drawn with `random.Random(475).sample(sorted(keys), 10)`
  (seed declared in the raw README before the draw) agree to 2.4·10⁻³⁷ or better (worst `lt^4*P13`; 40-digit quadrature):
  `D3*P23, C*D3*K2, th*G4*P12, lt^3*th^2*D3, lt^2*th^3*K2, lt^4*P13, lt^2*C*G4, th*D3*G4, th^4*P22, th^2*C*G4`.

Commands, from `notes/wormhole_largeD` with `python -I` (about 40 s for the first, about 10 min for the second):

    python3 omega7_weight8_review.py --part=id8,plant8,cmp8,spot --stage=all --out=omega7_weight8_review_all_output.txt
    python3 omega7_weight8_review.py --part=quadall --stage=all

### Named changes to the #413 engine

#413's code is unchanged except for these, which t2x approved (an input loop alone does not reach G₄..G₇ or the Nielsen parts):

| id | change |
|---|---|
| C1 | holomorphic variables 4 → 13: f, L, Li₃, S, Li₄..Li₇, S₁₃, S₂₂, S₁₄, S₂₃, S₃₂ |
| C2 | `gen_conj`: conjugation maps of the new variables, from D′ₙ,ₚ = −2i Dₙ₋₁,ₚ with the constant at θ = π/2 (`zeta_poly`); the maps for L, Li₃, S equal #413's hand-coded ones (ID8-REG, exact) |
| C3 | route A real generators G₄..G₇, Pₙₚ, Qₙₚ; route B polylog generators from Bernoulli polynomials; `entry_forms` |
| C4 | parts `id8 plant8 all8 quadall spot cmp8`, flags `--stage=`, `--json=` |
| C5 | mutations `conjgen_const conjgen_anti bern_sign G5_eta PQ_swap quad_G4_sign cmp_perturb8` |

Regression: the unchanged #413 parts (`tab alg alg6 id plant plant7 masters quad`) give the same 68 checks, all PASS, as #413's run of record
(`I475-mac/dev/regression_413_parts.txt`), and 13 of the 14 #413 mutations (all but `compare_perturb`, which needs #378's note) fire as before. The new mutations fire (README, `dev/`).
`conjgen_anti` fires through the derivation's own guard (the value at π/2 must be real), not through a numerical check.

### What was read, and in what order

- **Keys before values: held for my forms.** The 124 forms were computed from the keys alone and committed (`I475-mac/real/forms_all124.json`,
  RAW 16df9f4e) before any value of the table was opened. The code loads the JSON file for its keys in `weight8_keys` and keeps only
  those; values are used only in part `cmp8`.
- **Not blind**: (1) four rows of #378's table seen by an accidental grep of `omega7_g9_followups.md` before I started
  (`lt^2*C*Q13`, `lt^3*th*Q13`, `lt^2*C*G4`, `lt^3*th*G4`); (2) the six masters of #413, whose #378 forms stand in #413's note;
  (3) after the forms were committed, the format of the values, from a dozen entries of weight 0–7, and, in a grep of `I378-mac/README.md`
  for the ζ(5, 3) symbol, its lines on the range of the ζ(5, 3) coefficients (−81/10 … 81/5, 46 negative, 52 positive) and the
  planted control A11 (not a table value). None of these entered a form.
- **Generator lines read** (t2x's rule: definitions only): `order9_reduce_num.py` lines 1–95 (`eta`, `_nielsen_x`, `direct_K2`, `direct_gens`, the
  docstring); `order8_reduce_mvr.py` line 28 (a weight-4 relation among generators, seen in a grep, unused); `I378-mac/README.md` lines 1–30.
  Each adopted definition was checked against its derivative or a direct `mp.quad` at three nodes (`I475-mac/dev/gen_defs_check.py`, agreement
  to 1e-31; repeated as ID8 in the engine at 35 digits, bar 1e-27). I did not read the relation system, the solver, the MZV module or any other table value.

### What the code proves, and what it assumes

The comparison is equality of rationals in a fixed basis. It assumes the Data Mine table (`mzvlow.h`, sha256 eb5a2bc8…) and my duality, tested as in
#413 (TAB1–TAB7). It does not use the irreducibility of ζ(5, 3) or the independence of the basis. It shares with #378 the Beta integral,
the idea of the Euler sum and the definitions of the generators; it shares no code, relation solver or MZV module. The quadrature is numerical
evidence at 37 digits and more, not a proof. The agreement of routes A and B is an exact check only for the 98 entries that have both.

### Defects and discrepancies

None in the values: 124 of 124 agree. Slips of the process: the accidental grep above; `CMP8-CTL` shifts the parsed #378 coefficients and
compares them with themselves (equal to my forms whenever the entry agrees, which all do); the first version of the conj mutations
crashed instead of firing a check, and was changed to mutate the last step only.

### Proposed text (not applied)

For `omega7_weight8.md`, after the table in "Result":

> All 124 weight-8 masters were evaluated again in #475, with the engine of #413 extended to G₄..G₇ and the Nielsen parts, and
> agree exactly with this table: the four rational coefficients of each, in the basis (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)).
> ζ(5, 3) appears in 98 of them in both. The evaluation shares with this note the Beta integral and the idea of the Euler sum,
> not its code, relation solver or MZV module; it is not blind for ten entries (four rows seen by accident, the six of #413).
> Every entry also agrees with an independent 40-digit quadrature of its definition.

For the "Computations and checks" section of Paper III: one sentence naming #413, #475 and the folder `negative-mass-raw/I475-mac`,
with the words "ten entries not blind" and "same method family", and the agreement count 124 of 124.

### Recommended tasks

1. Apply the proposed text, or decline it.
2. A review of #379's step from G₉ to the masters, which this evaluation does not touch.

### Files

- `omega7_weight8_review.py`: parts `id8 plant8 all8 quadall spot cmp8` and the mutations above, besides those of #413.
- `omega7_weight8_review_all_output.txt`: the table of the 124 entries, the ζ(5, 3) count, the spot quadrature, ID8 and PLANT8.
- Raw `negative-mass-raw/I475-mac`: README, `dev/` (development runs, mutation effects), `real/` (forms, stage outputs, quadrature).
