# Closure fails near η = 0 on every conical shift regular there

November 2026, issue [#349](https://github.com/nmoinvaz/negative-mass/issues/349). Script
[`conical_closure_eta0.py`](conical_closure_eta0.py), its stdout [`conical_closure_eta0_output.txt`](conical_closure_eta0_output.txt). It
continues [`conical_closure.md`](conical_closure.md) (#172, closure at large η), [`conical_eta0.md`](conical_eta0.md) (#185, the classes at
η = 0) and [`conical_global.md`](conical_global.md) §2 (#167, the Taylor recursion). It imports `hats`, `pair`, `EB`, `printed_block`,
`O_closed`, `JETS_B` and `coord_O` from `conical_closure.py` unchanged. New code: the Laurent-series class `Ts`, the Taylor recursion, the
checks.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically** (exact arithmetic to the order computed), **numerical evidence**,
**conditional** (hypothesis named).

## Answer

Closure of [`two_scalars.md`](two_scalars.md) fails on a punctured neighborhood 0 < |η| < η₁ of η = 0 for every conical shift u = F(x/ρ) with
det R₃ = 0 that is regular at η = 0, in each of the three families of #167 and #185: the analytic two-parameter family (the only C¹ solution with F(0) ∉ {0, ±1},
F′(0) ≠ 0, #185 §3), the one-parameter family through F(0) = ±1 and the even solution (formal series; their exclusions of other classes are conditional on H_EL, #185). Both Frobenius
coefficients, O₊ = k ∧ dk and O₋ = m ∧ dm, are nonzero there, at their leading orders, on every member.

h = u_ρ²/2 vanishes at η = 0, so the pair of #172 (both covectors carry u_ρ in dρ) is singular there: on the analytic and F(0) = ±1 families k = O(η) and m = O(η⁻¹). O± are Laurent
series in η (ρ = 1, ρ³O±; coefficients exact in ℚ(f, g)). With f = F(0), g = F′(0):

| family | O₊ = k ∧ dk (k regular at η = 0) | O₋ = m ∧ dm |
|---|---|---|
| analytic, f ∉ {0, ±1}, g ≠ 0 | 0 through η²; −2g³(f² + 1)/(f² − 1) η³ + 2g⁴(5f⁴ + 15f² − 2)/(f(f² − 1)²) η⁴ + … | −8g(f² − 1) η⁻¹ − 4g²(3f² + 5)/f + … |
| F(0) = 1, g ≠ 0 | −g²/3 η² + g(12g² − 1)/54 η³ + … | −4(24g² + 1)/3 + 2(702g⁴ − 150g² − 7)/(27g) η + … |
| F(0) = −1, g ≠ 0 | g²/3 η² + g(12g² − 1)/54 η³ + … (the negative of the F(0) = 1 series at −g) | 4(24g² + 1)/3 + … |
| even, F = 1 + 2/5 η² − … | −288/3125 η⁶ + … (0 through η⁴) | −3712/125 η² + 3641344/53125 η⁴ − … |

In the normalization with smooth, nonvanishing covectors at η = 0 (k̂ = k′ = L₂ + wL₁, m̂ = −(g/2)η²(L₂ − wL₁), m̂(0) = (1, F(0), 0)), k̂ ∧ dk̂ =
E + wB and m̂ ∧ dm̂ = (g²/4)η⁴(E − wB) are:

| family | k̂ ∧ dk̂ | m̂ ∧ dm̂ | at η = 0 |
|---|---|---|---|
| analytic | −2g(f² + 1)/(f² − 1) η + … | −2g(f² − 1) η + … | both 0 |
| F(0) = 1 | −1/3 + … | −(24g² + 1)/3 η² + … | k̂ ∧ dk̂ = −1/3, m̂ ∧ dm̂ = 0 |
| F(0) = −1 | +1/3 + … | +(24g² + 1)/3 η² + … | k̂ ∧ dk̂ = +1/3, m̂ ∧ dm̂ = 0 |

| question | answer | status |
|---|---|---|
| O± at η = 0 as functions of (F(0), F′(0)) | the two tables; in #172's normalization O₋ has a pole and O₊ a zero of order 3 at η = 0, in the regular normalization both obstructions vanish at η = 0 on the analytic family, to first order | **checked symbolically** (exact in ℚ(f, g), orders tracked; `obstruction`, `normalization`) |
| zero set in the (f, g) plane | the leading coefficients −8g(f² − 1) and −2g³(f² + 1)/(f² − 1) vanish only on g = 0 and f = ±1, the loci where the analytic family does not exist; f² + 1 has no real zero. On the F(0) = ±1 families (24g² + 1) has no real zero and g² vanishes only at g = 0, excluded. The even solution has no parameter and no zero. Empty on every family | **checked symbolically** (`zero_set`) |
| the zero set off η = 0 (the next order) | there is none to carry: at η = 0 the regular-normalization obstructions vanish on the whole analytic family (the zero set is the whole family), and the next Taylor order, the η¹ slope above, vanishes nowhere on it | **checked symbolically** |
| closure on η ≠ 0 near 0, analytic family | fails on 0 < |η| < η₁ for every (f, g): F is analytic (Picard–Lindelöf and analytic dependence on F″ = G(η, F, F′), #185 §3), h > 0, S₁₁ < 0, w² > 0 there, so O± are Laurent series with the leading terms above | coefficients **checked symbolically**; analyticity by hand (**proved** from #185 §3) |
| closure beyond η₁, analytic family | fails on every open subset of the interval (0, η_a) (and, by the mirror, (−η_b, 0)) on which F is real-analytic, h S₁₁ ≠ 0 and w² > 0 (a real pair): the sum S = O₊ + O₋ = 4hE and the product P = O₊O₋ = 4h²(E² − w²B²) are rational in (η, F, F′, F″, F‴), F‴ is analytic by implicit differentiation of N = 0 where ∂N/∂F″ ≠ 0, so S is analytic there and its leading term −8g(f² − 1)/η is nonzero near 0; the zeros of a nonzero analytic function on an interval are isolated, and closure needs S = P = 0 on an open set | **proved** (by hand, identity theorem) from the checked-symbolic leading term; S is meromorphic on the real-analytic interval of the member, so F′ = 0 and S₁₁ = 0 are poles of S, not ends of the argument; it stops at the end of the real member (a fold, an F → 0 end, a pole of F″), which on 188 members and both sides is also the first degeneration (#374, [`conical_degeneration.md`](conical_degeneration.md), **proved**; the ends **numerical evidence**) |
| closure near 0, F(0) = ±1 families and the even solution | fails on 0 < |η| < η₁ for any solution that is C^∞ at 0 with these jets; whether one exists is #167's question (the series are formal here; #375 gives numerical evidence of a positive radius). η₁ (the leading terms of O± dominate by the margin 1/2) is 0.0482 … 0.5629, 0.27 to 0.61 of #375's R, on the eight members tested (#427, [`eta1_radius427.md`](eta1_radius427.md), **numerical evidence**); between η₁ and R, O₊ and O₋ do not vanish together, and the null pair is real there (h > 0, S₁₁ ≤ 0, w² ≥ 0 on (−cap, cap) minus 0, all eight members, by series, Padé and an integration of N = 0), so closure fails on every open subset of (−cap, cap) (#584, [`null_pair584.md`](null_pair584.md), **numerical evidence**, conditional on #375's series being solutions). On η < 0 of the five members F(0) = 1, g ≥ 1/2, S₁₁ and w² vanish together at one point, a tangential zero of Σ at the zero of #422's φ₂ | **conditional** (existence); coefficients **checked symbolically** |
| orders of F needed | on the analytic family the leading coefficient of O₋ is known and final from F through η¹ (a₁) and that of O₊ from F through η⁴ (a₄), measured by replacing the later coefficients with free symbols in #376's layer (#477: the ηⁿ coefficient of O₊ depends on exactly the a_j with m < j ≤ n + 1, of O₋ on m < j ≤ n + 2); #428 gives a₃ (F(0) = ±1) and a₆ (even) for O₊. The orders η³, η⁶ and η⁵, η⁶, η¹⁰ that this code prints are the first truncations at which its series class certifies the coefficient (precision above its power), upper bounds. One more order changes nothing (runs with F through a_m, m = 3 … 11 or 14, agree on every common coefficient) | **checked symbolically** (`truncation`; `order_sym`, `order_law`, #477) |
| the numbers | at (f, g) = (2, 1), η = 0.01, ρ = 1/2: O₊ = −2.5488e-5, O₋ = −1.9473e4, from the coordinate components with numerical derivatives at 40 digits; the series agrees to 1.7e-9 and 8e-17 relative | **numerical evidence** (`coord_num`) |

#172 covers |η| > η₀ of every member with a limit; this note covers |η| < η₁ of the shifts regular at η = 0. The interval between is not covered, and #167 found no
global member.

## 1. What is computed

The own-Ricci hats of #172 give ρ²R₃ as polynomials in (η, F, F′, F″). With ρ = 1, a function of η alone has ∂ₓ = d/dη and ∂_ρ = −η d/dη, so `EB`
(which takes any objects with + − × ÷ and the two derivations) runs on a series class. `Ts` stores Σ dₙ ηⁿ with exact coefficients in ℚ(f, g) and the
first unknown exponent `prec`; products, inverses, square roots and derivatives lower it as they must. `pair` and `EB` are #172's, imported unchanged;
w = ±√(w²) with the sign chosen so that w = (f/g)η⁻²(1 + …), which makes k = L₂ + wL₁ the covector that is smooth at η = 0.

The Taylor coefficients of F come from N = 0 order by order. Order j of N is linear in the newest unknown, a_{j+2} on the analytic family (coefficient
2g²f(f² − 1)(j + 2)(j + 1)) and a_{j+1} on the F(0) = ±1 family (coefficient 12j(j + 1)g³, from j = 1); each is solved from the values at 0, 1 and
checked for linearity at 2. The even solution takes b₁ = 2/5 from the order-4 cubic 64b³(5b − 2) and solves a_{2k} at order 2k + 2.

The leading data of the pair at η = 0: h = g²η²/2 + …, S₁₁ = −f²/(2η²) + …, w² = f²/(g²η⁴) + … (analytic family); the pair is real on the punctured
neighborhood (h > 0, S₁₁ < 0). L₂ has the pole −(1, f, 0)/(gη²) in the frame (θ⁰, θ¹, θ²) and L₁ → (1/f, 1, 0), so the null lines at η = 0 are
θ² = dρ (k) and θ⁰ + fθ¹ (m).

## 2. Planted truth, through the same functions

`planted_bessel`: #162's family u = cx + g(ρ) through `Ts` (coefficients in ℚ(x), the jets of g from the ODE g″ + g′/ρ = ε(g′² + 2c²)), `pair` and
`EB`, at the 5 exact jets of #172 and ε = ±1: O₊ + O₋ = 2g′(g′² + 4c²) and {O₊, O₋} = {O_k, O_m} exactly (e.g. (677/15, −167/15), (−763, 3465),
(0, 34) at ε = +1), x drops out. `planted_series`: for a degree-8 polynomial shift off N = 0, the sum 4hE and the product 4h²(E² − w²B²) from `Ts`
equal the exact rational functions of sympy (own `printed_block`, `pair`, `EB` with sympy derivatives, Laurent series by series division in ℚ(x)),
coefficient by coefficient through the tracked precision, for a truncated and for the exact F; √ of a perfect square is exact.

## 3. Independent checks

`taylor_num`: N = 0 integrated from η = 0 by `mpmath.odefun` with Newton on F″, for three (f, g), against the exact a₀ … a₁₁: 1e-11 at η = 1/100, 1/50.
`coord_num`: k = u_ρ(L₂ ± wL₁) built numerically from u(x, ρ) = F(x/ρ), k ∧ dk by numerical derivatives of the components at 40 digits with no E and no B
(`coord_O` of #172), against the series at 12 points on all four families. `symmetry`: F → −F maps O± to −O± (16 coefficients), the mirror η → −η maps sum and
product to their values at −η, the F(0) = −1 series is the F(0) = 1 series at −g with the sign. What is shared with #172: the hats, `pair`, `EB`. An independent
rederivation of the pair is #347's.
#428 ([`conical_closure_eta0_ind2.md`](conical_closure_eta0_ind2.md)) recomputed the F(0) = ±1 families and the even solution with #347's pair and its own
Taylor recursions: O₊ η²…η⁸, O₋ η⁰…η⁸, h η²…η¹², S₁₁ η⁻²…η⁸ (F(0) = ±1) and O₊ η⁶…η¹⁰, O₋ η²…η¹⁰, h η⁴…η¹⁶, S₁₁ η⁻²…η¹⁰ (even) equal the printed
series exactly, at five values of g and as identities in ℚ(g) for F(0) = ±1 (*checked symbolically*). It shares only the metric, the normalization and N.

## 4. Checks and controls

11 checks, all pass in the run of record (`conical_closure_eta0_output.txt`; exit 0, 203 s on the Mac, peak 90 MB under `/usr/bin/time -l`). 15 controls, each exits 1 with its
target check failing and no other check failing (every control ran all 11 checks; logs `ctl_A/`, `ctl_B/` in the raw folder). Per check, in seconds: `hats_n` 0, `planted_bessel` 2,
`planted_series` 13, `taylor` 115 (it computes the jets that the later checks reuse), `taylor_num` 2, `obstruction` 21, `normalization` 1, `truncation` 47, `symmetry` 0,
`zero_set` 0, `coord_num` 1.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `hats_n` | the own-Ricci hats give `conical_N`; the two identities at η = 0 | `n-ysign` | Y of the hats with the opposite sign |
| `planted_bessel` | #162's family through `Ts`, `pair`, `EB`: the sum, w², the pair {O_k, O_m} | `bes-sum`, `bes-ode` | expects 2g′(g′² + 2c²); the ODE with −ε |
| `planted_series` | `Ts` against exact rational functions, truncated and exact F; √ | `ser-dr`, `ser-trunc`, `ser-prec` | +ηf′ for ∂_ρ; a coefficient inside the claimed range lost; two orders over-claimed |
| `taylor` | the jets of the three families: linearity, #167's coefficients, N = 0 exactly | `tay-a2`, `tay-even` | a₂ = −g²/f; b₁ = 1/2 |
| `taylor_num` | the generic jets against `odefun` from η = 0 | `num-g` | start from 1.001 g |
| `obstruction` | the leading orders and coefficients of O±, the real pair | `eb-cross` | the L₂ ∧ d(w²) ∧ L₁/(2w²) term dropped from B |
| `normalization` | k̂, m̂ regular; k̂ ∧ dk̂ and m̂ ∧ dm̂ | `norm-scale` | m̂ = −(g/2)η m′ |
| `truncation` | one more order changes nothing; the orders needed | `trunc-drop` | the m = n − 1 run has a_{n−2} = 0 |
| `symmetry` | F → −F, η → −η, the F(0) = −1 series, parity | `sym-sign` | expects +O±(f, g) |
| `zero_set` | the zero sets of the leading coefficients | `zset-add` | O₋'s leading coefficient times (g − 1) |
| `coord_num` | numerical k ∧ dk at 40 digits against the series, 12 points | `coord-u` | k_t = α − βu |

The computed effect of each control, before it was declared, is in the README of the raw folder (`dev/ctl_dev` has the development runs). One control, `trunc-over` (the shorter run
claims two more orders), did not fire in its development run, since the comparison range is capped by the longer run, and was replaced by `trunc-drop` before the README. Two
checks' points moved after the first draft because the series' own truncation exceeded the tolerance: `taylor_num` (η = 1/100, 1/50 in place of 1/50, 1/20: 7.9e-9 at (1/2, 1)) and
`coord_num` (η = 1/100, 1/200 in place of 1/50, 1/100: 1.1e-7 for O₊ at (2, 1)). The criteria were written after scratch runs of the pipeline on all families (README).

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/conical_closure_eta0.py --no-controls      # the 11 checks, about 3.5 min
    python3 notes/warp/conical_closure_eta0.py --mutate=NAME       # one control (all 11 checks, about 3.5 min)
    python3 notes/warp/conical_closure_eta0.py                     # the checks, then every control (about 55 min sequentially)
    python3 notes/warp/conical_closure_eta0.py --controls=n1,n2 --skip-baseline --logdir=DIR   # some controls

Times are on the coordinator's Mac (Apple M5, shared), nice 10; the controls of record ran as two processes.

## 5. What the code proves, and what is assumed

The code proves, as exact identities (sympy, rational arithmetic in ℚ(f, g), ℚ(g), ℚ(x) or ℚ): the hats of R₃ against `det_classify`'s typed N and the two identities at
η = 0 of #167 (`hats_n`); #162's sum identity and closed forms through the new series class (`planted_bessel`); the equality of the series pipeline with exact rational
functions, with the precision tracking exercised on a truncated shift (`planted_series`); the Taylor jets of the three families to a_11 and a_14, with the linearity of
each order in its unknown and the exact vanishing of N through the order the unknowns reach (`taylor`); the Laurent series of O± and the covectors, their leading
coefficients, the orders needed, the symmetries and the zero sets (`obstruction`, `normalization`, `truncation`, `symmetry`, `zero_set`). It computes **numerical
evidence** in `taylor_num` (30 digits) and `coord_num` (40 digits).

By hand: closure ⟹ k ∧ dk = 0 and m ∧ dm = 0 (#162 §1, #172 §1); the null pair of a rank-2 block of signature (1, 1) and its normalization (#172 §1); the homogeneity
wiring ∂ₓ = d/dη, ∂_ρ = −η d/dη on functions of η at ρ = 1 (tested by `planted_series` against sympy's own derivatives of F(x/ρ)); that F is analytic on the analytic
family (#185 §3: the finite root F″ = −g²/f is simple, so N = 0 is an analytic ODE F″ = G(η, F, F′) near η = 0); that the pair is real on 0 < |η| < η₁ (h > 0, S₁₁ < 0,
w² > 0 are the leading terms of `obstruction`); that O± of an actual solution equal the series (the expansions are exact for analytic F, and for a C^∞ solution with the same jets).

Shared with #172: the hats, `pair`, `EB` and the sign and normalization conventions. #347 is the independent rederivation of the pair. Shared with #167 and #185: N. For the analytic family the independent route of #376 ([`conical_closure_eta0_ind.md`](conical_closure_eta0_ind.md)) shares only the metric, the normalization and N: it recomputed O₊ η³…η⁸, O₋ η⁻¹…η⁸, h η²…η¹² and S₁₁ η⁻²…η⁸ with #347's pair and its own Taylor recursion, equal to the printed series exactly at (f, g) = (2, 1), (1/2, 1/3), (−3, 1/2), (3, −2), (5/4, 7/3) (*checked symbolically* at those points), and the product ρ⁶O₊O₋ = 16g⁴(f² + 1) η² + 8g⁵(9 − 22f² − 7f⁴)/(f(f² − 1)) η³ + O(η⁴).
The Taylor recursion here is not #167's code (own series class); it reproduces #167's printed F″(0) = −g²/f, F″(0) = ±(1/6 − g²), and the even series 2/5, −22/125, 998/10625.

Assumed: two real minimally coupled scalars with a Lorentzian kinetic form and any potential (λ = 0, #65's lemma); G_ab = 8πT_ab; an axisymmetric shift u = F(x/ρ) that is C³ at least
(more for O₊: C⁷ on the analytic family), a solution of N = 0 near η = 0 (so that det R₃ = 0); sympy 1.14.0 and mpmath 1.3.0.

Not tested: the middle interval beyond an a₃ → 0 end and beyond |η| = 200 (decided on the real-analytic interval of each member by #374); shifts with F(0) = 0 (none regular but F ≡ 0, conditional on H_EL, #185); non-analytic C¹ solutions at η = 0, flat and
oscillating approaches (H_EL); whether the F(0) = ±1 family and the even solution are actual solutions (#167: the series are formal; #375: **numerical evidence** of a positive radius for F(0) = 1 at F′(0) ∈ {1/10 … 4} and for the even solution, R between 0.125 and 1.002; not proved); the
region η < 0 separately (the series is in η, valid on both sides; the isometry of #172 maps it to the F(−η) family); `two_scalars.closure` on any member (no branch left to run).

## 6. What `conical_closure.md`, `conical_eta0.md` and `two_scalars.md` should now say

There is no separate warp README. Proposed text, not applied.

**`conical_closure.md`**, Answer, after the table's last row: add the row "closure near η = 0, shifts regular there | fails on 0 < |η| < η₁ for the analytic family (every (f, g)),
and for the F(0) = ±1 family and the even solution of #167 | **checked symbolically** (#349, [`conical_closure_eta0.md`](conical_closure_eta0.md)); conditional on a C^∞ solution for the last
two". In §7, "Not tested: … the region η < η₁ on a member (closure there is a different question…)" becomes "the region between η₁ and η₀; the shifts regular at η = 0 are decided near
η = 0 by #349". The follow-up list's task 2 is #349 (done).

**`conical_eta0.md`**, Answer table, rows "F(0) = f ∉ {0, ±1}, F′(0) = g ≠ 0, F ∈ C¹" and "f = ±1": append "closure fails on 0 < |η| < η₁ (#349: O₋ = −8g(f² − 1)/η + …,
O₊ = −2g³(f² + 1)/(f² − 1) η³ + … on the analytic family; −4(24g² + 1)/3 and −g²η²/3 on F(0) = 1; −3712/125 η² and −288/3125 η⁶ on the even solution)". §7 "Not covered": add "closure
at the middle interval".

**`two_scalars.md`**, "Not covered", the conical bullet: replace "closure fails on η > η₀ of every member ([`conical_closure.md`](conical_closure.md), #172, *checked symbolically*, *conditional* on
#168's Theorem B for the derivatives);" with "closure fails on η > η₀ of every member ([`conical_closure.md`](conical_closure.md), #172, *checked symbolically*, *conditional* on #168's Theorem B
for the derivatives) and on 0 < |η| < η₁ of every shift regular at η = 0 ([`conical_closure_eta0.md`](conical_closure_eta0.md), #349, *checked symbolically*; *conditional* on existence for the
F(0) = ±1 family and the even solution);".
