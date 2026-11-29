# The order of F that O₊'s leading coefficient needs on #349's generic family

November 2026, issue [#477](https://github.com/nmoinvaz/negative-mass/issues/477). Script
[`conical_closure_eta0_ind3.py`](conical_closure_eta0_ind3.py), its stdout
[`conical_closure_eta0_ind3_output.txt`](conical_closure_eta0_ind3_output.txt). On the generic analytic family
F(0) = f ∉ {0, ±1}, F′(0) = g, #349 (`conical_closure_eta0.md`) prints ρ³O₊ = −2g³(f²+1)/(f²−1) η³ + … and
ρ³O₋ = −8g(f²−1) η⁻¹ + …, and states that their leading coefficients need F through η⁶ (a₆) and η³ (a₃), "the first
truncations at which this code's series class certifies the coefficient", an upper bound. #428
([`conical_closure_eta0_ind2.md`](conical_closure_eta0_ind2.md)) measured the order on F(0) = ±1 and the even solution;
the generic family was not measured. This note measures it with #376's series layer
([`conical_closure_eta0_ind.py`](conical_closure_eta0_ind.py), on #347's Ricci tensor and `Ser`), imported unedited.
`conical_closure_eta0.py` was not read. The imports and what is shared are in §3.

Status words as in AGENTS.md. The orders and the leading coefficients are exact: elements of ℚ(f, g) with f, g symbols
(*checked symbolically*, K = 8) and exact rationals at five values of (f, g). The explicit-function path is *numerical
evidence*.

## Answer

| | O₊ (ρ³O₊ at η³) | O₋ (ρ³O₋ at η⁻¹) |
|---|---|---|
| smallest m with the leading coefficient from F through a_m equal to the full one in ℚ(f, g) | **4** | **1** |
| #349's stated m | 6 | 3 |
| the layer's own precision bookkeeping, true jets through a_K: coefficient known from | K = 4 | K = 2 |

The leading coefficient of ρ³O₊ is known and final from a₄: with F through a₄ and the later coefficients free symbols,
the η³ coefficient has no free symbol and equals −2g³(f²+1)/(f²−1) as an element of ℚ(f, g). One order lower, with F
through a₃ and a₄ free, it does not: the η³ coefficient minus the full one is exactly

  24 g (f²−1)/f · (T₄ − a₄),

and at m = 1, 2 the valuation of ρ³O₊ is 2, not 3 (the η² coefficient, zero for the true jets, carries T₃ and, at m = 1, T₂). At the five points the slope is 36, −12,
−32, −128 and 126/5 at (f, g) = (2, 1), (1/2, 1/3), (−3, 1/2), (3, −2), (5/4, 7/3), with full leading coefficients of
(O₊, O₋) of (−10/3, −24), (10/81, 2), (−5/16, −32), (20, 128), (−28126/243, −21/2). The leading coefficient of ρ³O₋
does not depend on any coefficient beyond a₁ (m = 1 is the smallest case: g is a parameter of the family, so m = 0 is
not one).

**The law behind both numbers.** For every m from 1 to 7, the coefficient of ρ³O₊ at η^n that the layer knows
depends on exactly the free coefficients a_j with m < j ≤ n + 1, and the coefficient of ρ³O₋ at η^n on exactly those with
m < j ≤ n + 2, and is the full value when that set is empty (84 coefficients at each of the symbolic point and the five
points). At n = 3 for O₊ the set is {a₄} for m = 3 and empty from m = 4; at n = −1 for O₋ it is empty from m = 1.

**Compared with #349.** The measured orders are 2 below the stated ones for both leading coefficients. #349's numbers are
upper bounds from its own precision rule; they are not wrong as bounds. Why its series class certifies the
coefficient two orders later is not decided here (its code was not read). #376's layer, with the true jets through a_K, reports
O₊ η³ known from K = 4 (equal to the measured order) and O₋ η⁻¹ from K = 2 (one above the measured 1).

## 1. Proposed text for `conical_closure_eta0.md` (not applied)

Replace the row "orders of F needed" with:

> | orders of F needed | on the analytic family the leading coefficient of O₋ is known and final from F through η¹ (a₁) and that of O₊ from F through η⁴ (a₄), measured by replacing the later coefficients with free symbols in #376's layer (#477: the η^n coefficient of O₊ depends on exactly the a_j with m < j ≤ n + 1, of O₋ on m < j ≤ n + 2); #428 gives a₃ (F(0) = ±1) and a₆ (even) for O₊. The orders η³, η⁶ and η⁵, η⁶, η¹⁰ that this code prints are the first truncations at which its series class certifies the coefficient (precision above its power), upper bounds | **checked symbolically** (`order_sym`, `order_law`; #477) |

The sentence on "one more order changes nothing" stays as it is. The row is the only place in that note that states
an order for the generic family.

## 2. What is computed

Metric ds² = −dt² + (dx + u dt)² + dρ² + ρ²dφ², u = F(x/ρ), η = x/ρ. Where det R₃ = 0, R = (k m + m k)/4, and ρ³O± are
the dt∧dx∧dρ coefficients of k∧dk and m∧dm with k_ρ = m_ρ = u_ρ, at ρ = 1, x = η. The jets of F come from N = 8 det R₃ = 0
order by order: order j is linear in a_{j+2} with slope 2g²f(f²−1)(j+2)(j+1), and a₂ = −g²/(2f) (found here from three
trial values, linearity asserted; typed targets in `jets_typed`).

"The leading coefficient from F through a_m": replace a_j for j > m by free symbols T_j, run #376's layer on
F = a₀ + … + a_m η^m + T_{m+1} η^{m+1} + … + T₈ η⁸, and read the coefficient at the valuation. The coefficient field of
#347's `Ser` is replaced in the process by ℚ(F, C, T₂, …, T₈) (F = f, C = g); no file is edited. The order is the smallest m
for which, at every m′ from m to 7, that coefficient has no T_j and equals the one from the true jets (valuation and
element). Done with f, g symbols and at the five points of #376 (`REQ + EXTRA`).

## 3. Shared, and not shared

Shared with #349: the metric, the normalization k_ρ = m_ρ = u_ρ, the cubic N = 0, sympy. Not shared with #349: its
recursion, `pair`, `EB` and series class.

Imported unedited from #376 and #347: the Ricci tensor, `Ser`, `n_ser`, `eval_block_eta`, `pair_eta`, `frob`.
The measurement is **of #376's layer on a different coefficient field**, not a second implementation of the layer, so a
fault in the layer's precision rule would be in the result. What does not use the layer:

- `direct_indep`: #347's `direct_functions` (the explicit function differentiated in (x, ρ) at 100 digits), at (2, 1), F
  through a₄ with random a₅ … a₈, η = 1e-3 and 1e-6: ρ³O₊/η³ → −10/3 with a remainder that falls as η (ratio 1e-3
  against the bound 3e-3), and a₄ + 1/3 moves the limit to −10/3 + 12 = 26/3, as the slope 36 of `order_points` says. Only coefficients up to
  a₈ are tested there; a₉ and beyond are not.
- The planted dependences (`planted_order`): O₊'s η³ coefficient plus λ(a_P − true a_P) returns order max(4, P) and the exact
  slope λ for P = 3, 5, 7, and 4 for λ = 0, through the same search code.
- The typed leading coefficients of #349 (`order_sym`) and #376's K = 12 run (`link376`, `order_points`).

Not shown: that no a_j with j > 8 enters. The law says the dependence set stops at j ≤ n + 1 and the layer's precision
rule agrees, but a_9 was not a symbol.

## 4. The checks

| check | passes if |
|---|---|
| `ricci_guard`, `conical_guard`, `homog_guard`, `planted_bessel_guard`, `planted_eta` | #347's and #376's checks of the code used pass (Ricci tensor against sympy, chain-rule jets, homogeneous O, planted Bessel and closed pairs) |
| `jets_typed` | symbolic (f, g): a₂ = −g²/(2f); the slope of a_{j+2} at order j equals 2g²f(f²−1)(j+2)(j+1) for j ≤ 6; N(F) = 0 through the order the layer knows |
| `link376` | at the five points: own a₀…a₈ equal #376's `taylor_jets` (rationals); the replaced-field run with the full jets equals #376's K = 12 O₊ (η⁰…η⁷) and O₋ (η⁻¹ … known order); the symbolic run evaluated at the point equals them too |
| `planted_order` | the search run on O₊'s η³ coefficient plus λ(a_P − true a_P) returns max(4, P) for (P, λ) = (3, 2/3), (5, 2/3), (7, −5/4), 4 for λ = 0, at the symbolic point and (2, 1); at m = P − 1 the difference from the full value is exactly λ(T_P − a_P) (P ≥ 5) |
| `order_sym` | symbolic: order of O₊ = 4, of O₋ = 1; the full leading coefficients are #349's printed ones (typed); at m = 3 the η³ coefficient minus the full one is exactly 24g(f²−1)/f (T₄ − a₄); the valuation of O₊ at m = 1, 2 is 2 |
| `order_points` | at the five points the same orders; the full leading coefficients equal #376's K = 12 ones; the m = 3 difference is the typed slope (evaluated at the point) × (T₄ − a₄) |
| `order_law` | for m = 1 … 7, every coefficient of O₊ (η³ …) and O₋ (η⁻¹ …) the layer knows depends on exactly the T_j with m < j ≤ n + 1 (O₊ η^n) and m < j ≤ n + 2 (O₋ η^n), and is the full value when that set is empty; symbolic and five points |
| `bookkeeping` | the layer's own known order (`prec` above the valuation, true jets through a_K): O₊ η³ is known from K = 4 and O₋ η⁻¹ from K = 2, at the symbolic point and (2, 1); equal to the orders by free tails |
| `direct_indep` | explicit function at (2, 1), 100 digits, η = 1e-3 and 1e-6, seed 477: F through a₄ with random a₅ … a₈, O₊/η³ → c₃ (the K = 12 value), remainder ratio below 3e-3, remainder at 1e-3 more than 5 times that of the true a₅ … a₈; a₄ + 1/3 gives c₃ + slope/3 (shift seen: far from c₃ at 1e-6) |
| `vs349` | #349's sentence with the stated orders is in its note (typed, in the note's own text); the measured orders (4, 1) are at most the stated ones (6, 3) |

Every check has a `--mutate=NAME` control that makes it fail; the 24 controls fire exactly their declared checks
(README of the raw folder, section 5). Four checks (`ricci_guard`, `conical_guard`, `homog_guard`,
`planted_bessel_guard`) are #347's and #376's, delegated unchanged; no mutation fires only one of them.

## 5. What happened in development

The probes (`dev/probe1.py` … `probe6.py` in the raw folder) were run before the criteria were written down, and the
expected values in the script (orders 4 and 1, slope 24g(f²−1)/f, the law, K = 4 and 2) come from them. One criterion was
changed in development, before the run of record: the liveness bar of `direct_indep` could not tell random tails from true
tails (`dir-tails-true` was silent) and was replaced by a comparison with the true-tail remainder (bar 5, chosen after seeing a factor 22). In the run of record the factors are 22 (0.341 against 0.0153) and 12 (0.356 against 0.0302).
Details and the other slips in the raw README, sections 0 and 8.

## 6. Recommended follow-up

See the closing comment on #477.
