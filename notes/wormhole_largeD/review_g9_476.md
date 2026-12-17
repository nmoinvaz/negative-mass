# #476: G₉ reduced to u-free monomials a second time, by code that shares nothing with #379's

Status: **checked symbolically** (every algebraic step is an exact identity in a differential ring) and **numerical evidence** (digits below).
A second reduction of G₉ was written from README.md's order equations, #264's two lemmas and #316's description of the method. Its I_final equals
#379's I_final **monomial by monomial and coefficient by coefficient** (0 of 76 monomials differ, exact in ln 2, π, ζ(3), ζ(5), ζ(7) and Ω₇)
once three differences of representation are named (below). The slope dG₉/dΩ₇ = −4π is recovered exactly. The same code reproduces
Ω₂ … Ω₆ from G₄ … G₈ to 45.0 … 46.4 digits and Ω₇ to 46.3 digits against the 576-decimal value of #315's grids (and 39.7 digits against the 41 that
`omega7_g9.md` quotes, which is the quote's limit). This reviews the step from G₉ to the masters; it does not review #378's table of masters, #264's lemmas
or the closed forms of Ω₀ … Ω₆, which the code takes as inputs (list below). It changes no status word; whether it counts as the independent review
AGENTS.md asks for is the coordinator's call. No sentence here claims novelty.
Raw folder `negative-mass-raw/I476-negative-mass-sprite4` (README first, with the criteria and the amendments A1, A2).
Every number is in `review_g9_476_output.txt` unless it names a raw file.

**Not blind.** Before the first run I had read #379's note, which gives the number of integrations by parts (190), of final monomials (76),
the extra generators (D₄, N₃, NL, MX), ten of the monomials (the layer-A table of #439) and the value of Ω₇. #315's f₈ was in a line printed by
a `grep`. No coefficient of any of them entered the code. `order9_reduce*.py`, `omega7_g9*.py` and `order8_reduce*.py` were not opened until my
coefficients were written (raw `I_final_k9.txt` of the first nominal run); then `omega7_g9_red.BC` was run once to dump #379's I_final
(`review_g9_476.py --dump379=…`, about 3 minutes) and `--compare379=…` compares.

## Result

| acceptance item | result |
|---|---|
| second reduction of G₉ by code sharing neither `order9_reduce*.py` nor `omega7_g9*.py` | `review_g9_476.py`: own ring, derivation, integrator, series at both ends, numerics. Order k = 9: 1297 integrations by parts (240 distinct functional monomials), I_final 93 u-free monomials in my basis, 72 in #379's after the translation (the coefficient of each: raw `I_final_k9.txt`; numeric table in the output) |
| equal to #379's I_final as monomials, or differences named | **0 of 76 differ** (CMP379), after: (1) G₀ = K₂C − 2NL, G₁ + 8G₂ = 2θC² − MX; (2) end values at closed forms; (3) four of #379's 76 monomials (K₂, C, θ, lt·C) have coefficient 0 at those closed forms. The different counts (76 against 93) are discussed below |
| the slope −4π in Ω₇ recovered | exactly: Ω₇ enters only the monomial 1, with coefficient −8, and not the boundary sum, so dG₉/dΩ₇ = −8⟨1⟩ = −4π (SLOPE_X); numerically 54.2 … 59.8 digits over k = 4 … 9 (SLOPE) |
| planted reduction with known answer through the same code first | G₄ … G₈ reproduce Ω₂ … Ω₆ (PLANT_4 … PLANT_8, 45.0 … 46.4 digits; PLANT_7 is the weight-6 case, Ω₅); W₄ of k = 6 and P₄ of k = 7 equal #264's printed formulas (PL264); ten planted elements recovered by the integrator (PLANT_INT) |
| a changed integration-by-parts coefficient fires | `ibp_coeff`: RD2, RD2N and BSUM0 at every k, PLANT_4 … 8, K9, K9b (controls below) |

## What the code is

One code path for every order k (`review_g9_476.py`, about 11 s for k = 4 … 9 plus the checks):

1. **Ring.** Polynomials in u = tan θ (negative powers allowed), θ, lt = ln(2 cos θ), C = Cl₂(π − 2θ), D₃ = 2∫C, K₂ = ∫lt², K₃ = ∫lt³,
   N₂ = ∫K₂, N₃ = ∫K₃, D₄ = 2∫D₃, the formal order functions Y_m, L_m, and constants (ln 2, π, ζ's, Ω's, end values). d/dθ is a table
   (`DER`); Y_m′ = 2uF_{m−1} and L_m′ = (2h_m + L_m)(u + 1/u) with h_m = S L_{m−1} + Σ_{j<m}Y_jc_{m−j} + Y_m/2 and the c_m of E0 written
   as A_m + S·B_m so that c_m/S and c_m(u + 1/u) stay Laurent polynomials in u. Nothing is divided by 1 + u².
2. **Chain.** E1 at k: 2(h_k − Ω_{k−1})/S = 2L_{k−1} + 2F_{k−1} + 2(σ_k − Ω_{k−1})/S + d(−cot θ Y_k). Then for m = k − 1 … 4: Lemma L
   (αL_m = d(P L_m cot θ) − 2P h_m/S, P′ = αu, P(0) = 0) and Lemma Y (βY_m = d(W Y_m) − 2uW F_{m−1}, W′ = β, W(π/2) = 0).
   **Every step is an exact identity in the ring**: old integrand − new integrand = d(boundary expression), checked with `deriv` (E1_k, L_m, Y_m).
3. **Primitives.** `integrate` peels u^e and u^−n by integrations by parts and solves the u-free remainder by an exact echelon form of
   the images of lt-free monomials; what it cannot integrate becomes a new generator. At k = 9 it creates three, all of weight 5:
   G₀′ = lt²C, G₁′ = lt⁴, G₂′ = θ·lt·C. No new generator is needed for k ≤ 8. P(0) = 0 is imposed by the series at 0, W(π/2) = 0 by the
   finite part at π/2 (strict: no divergence, no logarithm).
4. **Closed forms** Y₀ … Y₃, L₀ … L₃ by the same integrator from the order equations (Y₃ has 10 terms, L₃ 15), substituted; the Laurent polynomial
   in u has u⁻² … u²: 2286 terms at k = 9.
5. **Integrations by parts.** `peel` removes u² … u⁻² (I ← I − dF with F = u^{e−1}M/(e−1), −lt^{a+1}M_r/(a+1), −u^{−(n−1)}M/(n−1)); the identity
   integrand = d(ΣF) + I_final is checked exactly (RD2) and at θ = 0.6 with numeric generators and a numeric derivative (RD2N, 42 digits).
6. **Boundary terms** B[F] = FP F(π/2) − FP F(0) from series of every generator at both ends (Laurent in x = π/2 − θ with ln x).
7. **Masters** ⟨monomial⟩ from series of the generators about 0 and about π/2, joined at θ = 0.6; end values of the cumulative generators come
   from the matching, not from quadrature (NT1: against closed forms and `mp.quad`, 41 … 45 digits; DERN 40.9).
8. **Solve** G_k(Ω_{k−2}) = 0 with Ω₀ … Ω_{k−3} at their closed forms; Ω_{k−1} must drop out (OCANCEL) and the slope must be −4π.

## Results by order

| k | unknown | primitives (distinct) | monomials of I_final | Ω against closed form | slope −4π |
|---|---|---|---|---|---|
| 4 | Ω₂ | 19 (11) | 4 | 45.6 digits | 59.8 digits, exact |
| 5 | Ω₃ | 35 (14) | 6 | 45.1 | 59.8, exact |
| 6 | Ω₄ | 69 (26) | 13 | 45.6 | 57.1, exact |
| 7 | Ω₅ | 181 (51) | 25 | 45.0 | 56.6, exact |
| 8 | Ω₆ | 532 (124) | 49 | 46.4 | 54.6, exact |
| 9 | Ω₇ | 1297 (240) | 93 | 46.3 (against #315's grids; 39.7 against #379's 41 printed digits) | 54.2, exact |

The boundary sum of the integrations by parts is 0 numerically at every order (BSUM0: 3e-43 … 4e-39) once the end values (K₂(π/2) = π³/24,
K₃(π/2) = −3πζ(3)/4, ⟨lt⁴⟩ = 19π⁵/480, ⟨θ·lt·C⟩ = −π⁵/1440 and the numeric N₂, N₃, D₄, G₀) are used; #379 reports 0 exactly for its sum.

## The comparison with #379's I_final

`omega7_g9_red.BC` (#379's chain and its 190 integrations by parts) gives 76 monomials in lt, θ, C, D₃, K₂, K₃, N₂, D₄, N₃, NL, MX with
NL′ = lt·K₂ and MX′ = 2C² − lt⁴. Mine are in lt, θ, C, D₃, K₂, K₃, N₂, N₃, D₄ and G₀ … G₂. The two rings differ in three named ways:

1. **Generators.** G₀ = ∫lt²C = K₂C − 2NL (d(K₂C) = lt²C + 2lt·K₂). G₁ and G₂ enter my I_final only as G₁ + 8G₂ (every coefficient is in the
   ratio 1 : 8), and ∫C² = θC² − 4G₂ gives G₁ + 8G₂ = 2θC² − MX. #379 got there with NL and MX directly and has no G₀ … G₂.
2. **End values.** My coefficients carry the end values K₂(π/2), K₃(π/2), ⟨lt⁴⟩, ⟨θ lt C⟩ as symbols (from the W(π/2) = 0 constants); #379's carry Jmx.
   Set at their closed forms they agree (ENDVAL, 44 digits). The first comparison, with the symbols left in, differed in 13 of 85 monomials, all
   in those symbols (raw README, A2).
3. **Counting.** I count 1297 primitives of 240 distinct functional monomials and 93 final monomials in my basis; #379 counts 190 steps and 76.
   Not the same procedure: #316's description, which #379 follows, finds each primitive of the chain by a linear ansatz over the ring's monomials, while
   `integrate` peels and solves only the u-free remainder; the generators created differ accordingly. After the translation the final forms are equal, and four of #379's 76 monomials (K₂, C, θ, lt·C) vanish at the closed forms.

**What this shows.** #379's own check that ∫I = ΣB + ∫I_final (RD6) stayed at 28.5 digits against its bar of 30, for a cause that lies in the grid's cutoff (#437).
This comparison does not repair RD6. It confirms the algebra of the chain and of the 190 integrations by parts by a route with no grid: the coefficients of
I_final are reproduced exactly by an independent derivation, and the boundary sum and Ω₇ to 45 digits. It does not show that the two share no assumption (next section).

## What is shared, what is taken, what is not checked

- **Shared inputs, not re-derived:** E0 (README's order equations and c_m), the closed forms of Ω₀ … Ω₆, #264's Lemma L and Lemma Y with their hypotheses
  (G₂ … G₈ = 0, W(π/2) = 0 and the growth bounds of L_m, Y_m at π/2), the finite-part calculus of #264 §8. (No relation among masters and no Cauchy or Euler-sum step is used here: the masters are numbers.)
  PLANT_4 … PLANT_8 test the hypotheses G₄ … G₈ = 0 only through their consequence (each Ω_{k−2} comes out equal to its closed form); G₂ = G₃ = 0 are taken.
- **What the code does check at the ends:** P/u = O(θ) and W = O(1/θ) at 0, both = O(x) at π/2 (BND: 4, 8, 12, 16, 20 conditions at k = 5 … 9, none at k = 4); not the growth of Y_m and L_m, which is #264's.
- **Independent of #379's code and of #316's:** ring, derivation, integrator, finite parts, numerics. **Shared with them only through the statement of the method.**
  The generators coincide where the problem forces them (lt, C, D₃, K₂, K₃, N₂, N₃, D₄).
- **No table of masters is used.** The 93 masters are evaluated by series; #378's relations and its table are not needed for this comparison, so
  this review is independent of #378's 270 closed forms and of #413. (The comparison of 38 monomials after the relations is not made: both I_finals are in the same 76 monomials before them.)
- **FP of the boundary terms** (logarithms dropped at π/2, negative powers dropped at 0) is the calculus of #264 §8.

## Controls

`--mutate=NAME` breaks one thing; each exit status is 1 and every control fires at least the set declared in the raw README (A1, A2); the extra fires are listed. Table in the output of record
(raw `stdout_<name>.txt`, `exit_<name>.txt`, `ctl_summary.txt`). 115 checks in the nominal run, exit 0.

| control | what is broken | fired |
|---|---|---|
| `alpha7` | the primitive of the L rule at m = 7 is made from α + 1, the step uses α | L7 at k = 8, 9; SLOPE, SLOPE_X, PLANT_8 at k = 8; K9, K9b, CMP379; BSUM0 at k = 8, 9 |
| `beta5` | the same for W of the Y rule at m = 5 | Y5 at k = 6 … 9; PL264 (both); PLANT_6 … 8; K9, K9b, CMP379; BSUM0 at k = 6 … 9 |
| `e1_sign` | the sign of 2L_{k−1} in E1 | E1_k and SLOPE_X at every k; PL264 (both); an error at every k (ERR_k), so no comparison |
| `ibp_coeff` | the first primitive of the integrations by parts with a nonzero boundary term carries a changed coefficient | RD2, RD2N, BSUM0 and PLANT_k at k = 4 … 8 (and at k = 9 RD2, RD2N, BSUM0); K9, K9b. **Not** CMP379: I_final is unchanged, only its boundary sum is |
| `om3` | the π⁴ coefficient of Ω₃ | OM1_3; PLANT_5 … 8; K9, K9b; BSUM0 at k = 9; CMP379 |
| `cm_sign` | the sign of the S-term of c_m | PL264 (both); PLANT_4 … 8; BSUM0 at every k; K9, K9b; ENDVAL (⟨lt⁴⟩, MX); CMP379 |
| `der_C` | C′ = lt instead of 2 lt in the ring | DERN; PL264 (both); RD2N at every k; PLANT_5 … 8; BND, BSUM0 at k = 9; K9, K9b; CMP379 |
| `w_const` | W is not shifted to W(π/2) = 0 | BND at k = 7, 8, 9, and nothing else |
| `num_c` | the numeric series use C′ = lt (the ring keeps 2 lt) | NT1 (D₃, ⟨lt²C⟩, ⟨θ lt C⟩); DERN; RD2N at every k; PLANT_5 … 8; BSUM0 at k = 9; K9, K9b; ENDVAL (2). **Not** CMP379 (I_final is unchanged) |

Two declared silences, as in #316: a rule weight changed consistently (the first `alpha7`, `beta5`) cannot be seen by the step's own identity, only by the end
result, so the controls change the primitive instead (raw README A1); and `w_const` (W not shifted to W(π/2) = 0) fires only BND, not PLANT_k: the divergent
boundary term W·Y_m at π/2 has no finite part, so the number does not see the constant, and BND is its only guard.

## Discrepancies and open points

- **Count of steps and monomials differs** (1297 / 240 / 93 against 190 / 76): different procedure and basis; equal after the translation. Reported, not an error.
- **K9 digits.** 39.7 digits against the 41 printed in `omega7_g9.md` is the rounding of the quote; against #315's 576 decimals (K9b) it is 46.3 digits.
- **My numerics stop at about 45 digits** (series with 100 terms, fixed point 340 bits); #379's masters are exact (table) and its numbers go further.
  Equality of I_final is exact; equality of Ω₇ is to 45 digits here.
- **The end values were chosen after the first comparison** (raw README A2). They are checked numerically to 44 digits, not derived.
- #264's boundary behaviour of Y_m, L_m at π/2 is used and not checked here (BND checks P and W only).

## Recommended follow-ups

1. Derive ⟨lt³⟩ = −3πζ(3)/4 and ⟨θ lt C⟩ = −π⁵/1440 (and MX(π/2) = −49π⁵/1440) from the Beta moments; they are numerical here (44 digits).
2. Check the growth of Y_m and L_m at π/2 (the hypotheses behind BND at the outer end) on an independent hierarchy at k = 8 and 9 (#264 did it for G₆ and G₇).
3. Extend the same code to k = 10 (Ω₈, #440): the chain, the primitives and the integrations by parts cost seconds; only the weight-9 masters are new.

## Files

`review_g9_476.py` (checks and controls; `--mutate=NAME`, `--raw=DIR`, `--dump379=PATH`, `--compare379=PATH`), `review_g9_476_output.txt` (nominal run of record, with the comparison).
Run from `notes/wormhole_largeD` with the repository venv: `python review_g9_476.py --compare379=<raw>/theirs_If.json --raw=<raw>` (about 12 s; the file `theirs_If.json` is made by
`python review_g9_476.py --dump379=<raw>/theirs_If.json`, about 3 minutes, which imports `omega7_g9_red`).
