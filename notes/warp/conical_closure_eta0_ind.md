# An independent check of the product O₊O₋ near η = 0 on #349's analytic family

November 2026, issue [#376](https://github.com/nmoinvaz/negative-mass/issues/376). Script
[`conical_closure_eta0_ind.py`](conical_closure_eta0_ind.py), its stdout
[`conical_closure_eta0_ind_output.txt`](conical_closure_eta0_ind_output.txt). It recomputes the Frobenius coefficients
O₊ = k ∧ dk and O₋ = m ∧ dm of the null pair of R₃ on the analytic family of #349 (`conical_closure_eta0.md`, branch
`wip/i349-closure-eta0`, a8099d6) with the pair and Frobenius code of #347
([`conical_closure_ind.md`](conical_closure_ind.md)), and never with #172's `pair` and `EB`, which #349 used. The Taylor
jets of N = 0 are its own. `conical_closure_eta0.py` was not read. What it shares is listed in §4.

Status words as in AGENTS.md. The comparisons with #349 are exact rational equalities at five points (f, g): *checked
symbolically* at those points, not as identities in ℚ(f, g).

## Answer

#349's O₊, O₋, h = R_ρρ and S₁₁ are reproduced exactly at (f, g) = (2, 1) and (1/2, 1/3), and at (−3, 1/2), (3, −2),
(5/4, 7/3), over the ranges #349 prints (O₊ η³…η⁸, O₋ η⁻¹…η⁸, h η²…η¹², S₁₁ η⁻²…η⁸). The product ρ⁶O₊O₋ computed from
#347's pair equals the Cauchy product of #349's printed O± through η⁷ at all five points. It starts at

    ρ⁶ O₊O₋ = 16 g⁴(f² + 1) η² + 8g⁵(9 − 22f² − 7f⁴)/(f(f² − 1)) η³ + O(η⁴).

| (f, g) | η² | 16g⁴(f² + 1) | η³ | 8g⁵(9 − 22f² − 7f⁴)/(f(f² − 1)) |
|---|---|---|---|---|
| (2, 1) | 80 | 80 | −764/3 | −764/3 |
| (1/2, 1/3) | 20/81 | 20/81 | −196/729 | −196/729 |
| (−3, 1/2) | 10 | 10 | 63/8 | 63/8 |
| (3, −2) | 2560 | 2560 | 8064 | 8064 |

#349's note and output print no product. The η² term follows from the leading terms of its printed O±. The η³…η⁷
closed forms in ℚ(f, g) are Cauchy products of its printed O± (check `product`; η⁴…η⁷ are in the output). The pair gives
the product through η¹⁰ at K = 12; the coefficients at η⁸…η¹⁰ are beyond what #349 prints, and no second exact route
compares with them. They are tested by `truncation` (K = 12 against 15) and by `direct` (§3).

## 1. The route, and how it differs from #349

Metric ds² = −dt² + (dx + u dt)² + dρ² + ρ²dφ², u = F(x/ρ), η = x/ρ; at ρ = 1, ∂ₓf = f′ and ∂_ρf = −f − ηf′. The family
is F(0) = f, F′(0) = g, F″(0) = −g²/f, with f ∉ {0, ±1}, g ≠ 0, the Taylor jets a_j of N = 0 beyond.

| step | here | #349 |
|---|---|---|
| Ricci tensor | #347's, by Christoffel symbols; 8 det R₃(ρ = 1) from it equals #167's typed N (`own_n`) | #172's hats |
| Taylor jets | order j of N is linear in a_{j+2}, slope 2g²f(f² − 1)(j + 2)(j + 1), solved from three trial values with the linearity asserted; own code | own series class, not #167's code |
| null pair | roots s of R_xx + 2R_xρ s + R_ρρ s² = 0 on l = (0, 1, s), κ = R l scaled to κ_ρ = u_ρ; the root without cancellation from the numerator of lower η-power, the other by Vieta; Δ = (fg/2)² + … is a square | `pair` of #172 |
| Frobenius coefficient | #347's `frob_rho1` with d/dη as the derivation | `EB` of #172 |
| series arithmetic | #347's `Ser`, first label read as the power of η, d/dη lowers the known order by 1 | own class |
| numerical path | #347's `direct_functions` | `coord_num` |

At η = 0, h = u_ρ²/2 vanishes (#349), so the pair is singular there and one root of the quadratic cancels in its numerator.
Which root is taken by division and which by Vieta is what the `pair-vieta` control mutates.

For the jets at (2, 1): a₂ = −1/4, a₃…a₆ = 13/72, −137/576, 443/1152, −461447/622080. At (1/2, 1/3): a₂ = −1/9 and
a₃…a₆ = 0, −23/324, 1/30, −1/18. All five points are in the output (`taylor`).

## 2. Planted truth, through the same functions

`planted_eta` runs the η-series path (`deta_z`, `pair_eta`, `frob_rho1`) on cases with a known answer, expectations
typed by hand and fixed:

| case | expected | result |
|---|---|---|
| k = a(η)(1, ψ′, ψ − ηψ′), two choices of a, ψ | O = 0 | 0 through η¹⁰ and η⁸ |
| κ = b(1, χ′, χ − ηχ′ + δ), b = 1/η + 2, χ = 2η + η³, δ = η² − 3η³ | ρ³O = b²δ′ = 2/η − 1 − 28η − 36η² | equal through η¹⁰ |
| block R = (km + mk)/4, k = (1/η, 4/η + 4, −2η) closed, m = (1/η, 4η², −2η) not, u_ρ = −2η | pair recovered, (O_k, O_m) = (0, −4/η + 12η), Δ = 4 + … | equal through η¹⁰ |

The pair recovery is the check the real data cannot give: a planted block has a known pair. The four guards of #347
(`ricci`, `conical`, `homog`, `planted_bessel`) also run first on the code that is imported.

## 3. The series

At (f, g) = (2, 1) and (1/2, 1/3), ρ³O± and the product, from the output of record:

| η^n | ρ³O₋ (2, 1) | ρ³O₊ (2, 1) | ρ⁶O₊O₋ (2, 1) | ρ⁶O₊O₋ (1/2, 1/3) |
|---|---|---|---|---|
| −1 | −24 | | | |
| 0 | −34 | | | |
| 1 | −47/6 | | | |
| 2 | 1459/18 | | 80 | 20/81 |
| 3 | −2361/8 | −10/3 | −764/3 | −196/729 |
| 4 | 27616207/25920 | 46/3 | 8875/9 | 3940/2187 |
| 5 | −1107916657/311040 | −1111/18 | −33074/9 | 51716/19683 |
| 6 | 6075171371/544320 | 145345/648 | 8300027/648 | 317750/19683 |
| 7 | −3405252124217/104509440 | −3828539/5184 | −81644855/1944 | 41086112/885735 |

(The product starts at η² = η⁻¹ · η³. The O± columns at (1/2, 1/3), and the product at η⁸…η¹⁰, are in the output.)

The leading coefficients agree with the table of #349's Answer: O₋ = −8g(f² − 1) η⁻¹ − 4g²(3f² + 5)/f + … gives −24 and −34 at
(2, 1); O₊ = −2g³(f² + 1)/(f² − 1) η³ + … gives −10/3.

`direct` tests the series without `Ser`: the explicit K = 8 truncated function F is differentiated in (x, ρ) by sympy
and evaluated by mpmath at 100 digits at η = 10⁻² and 10⁻⁴ at (2, 1). The remainder ratio is below (10⁻²)^(prec−1)/10 for
O₋ (known through η⁵; remainder 1.1·10⁻⁸ and 1.1·10⁻²⁰, ratio 1.0·10⁻¹² against 10⁻¹¹), for O₊ (through η⁷; ratio
1.0·10⁻¹⁶ against 10⁻¹⁵) and for the product (through η⁶; ratio 1.0·10⁻¹⁴ against 10⁻¹³). This is **numerical evidence**.

## 4. What is shared, and what the code proves

Shared with #349: the metric; the normalization k_ρ = m_ρ = u_ρ and the closure ⟹ Frobenius step (#162 §1); the family
and N = 0 (from the determinant of R₃, and #167); sympy 1.14.0 and mpmath 1.3.0. Typed comparison targets, never inputs:
#349's printed series of O₊, O₋, h, S₁₁ (the excerpt `TARGETS_349`, verbatim from its output at a8099d6, sha256 d4554c14…f750 of
that file) and #167's typed N.

Shared with #347 (imported read-only, the file unedited): the Ricci tensor, `block_polys`, `jets_rho1`, `frob_rho1`,
`frob_xy`, `pencil_sym`, `Ser`, `direct_functions`, and its four guard checks. Both paths of this script (the series path
and `direct`) therefore share #347's Ricci block. An error in it that survives #347's guards, `own_n` and the exact
agreement with #349 would have to be shared by #172's code.

Not shared with #349: `pair`, `EB`, the printed block, `Ts`, the Taylor recursion and the series class. #172's
`conical_closure.py` was not read or run.

The code proves, as exact identities in ℚ at the five points: N from #347's Ricci equals #167's typed N, and the jets
solve N = 0 and the determinant of the six block entries through η¹⁰ (`own_n`, `taylor`); Δ is a square and R = (km + mk)/4
rebuilds all six entries through η¹⁰ (`pair`); the printed coefficients (`obstruction`, `points`); the product's η² and η³
coefficients (`product`); the known order is stable under K → K + 3 (`truncation`). It computes **numerical evidence** in
`direct` (§3).

By hand: closure ⟹ k ∧ dk = 0 and m ∧ dm = 0 (#162 §1); the homogeneity reduction to ρ = 1; that ρ⁶O₊O₋ is invariant
under k → λk, m → m/λ (O₊ scales as λ², O₋ as λ⁻²), so the product does not depend on how k and m are scaled, while O₊
and O₋ separately do (fixed by k_ρ = m_ρ = u_ρ).

Not tested: the families F(0) = ±1 and the even solution of #349; that F is analytic on the analytic family
(#185 §3, assumed here as in #349 §5); the middle interval between |η| < η₁ and |η| > η₀; η < 0 separately.

## 5. Checks and controls

13 checks all pass in the run of record; 15 controls, each fails exactly the checks declared for it. The declared sets
are the effects computed in development runs (raw `I376-rpi5/dev/mut/`, and `dev/mut_tgt_prod_*.log` for the 15th)
before they were declared (raw README §0, §5 and §7).

| check | what it tests | controls (`--mutate=`) that fire it |
|---|---|---|
| `ricci_guard` | #347's Ricci block against det_classify's R₃ | `ric-gamma` |
| `conical_guard` | jets of F(x/ρ), printed entries, θ-form of N | `ric-gamma`, `jets-urr` |
| `homog_guard` | ρ = 1 evaluation of O against full differentiation | `jets-urr`, `frob-rho` |
| `planted_bessel_guard` | the Bessel family and its sum identity | `ric-gamma` |
| `planted_eta` | closed pairs, δ → b²δ′, a planted block, through the η-series path | `frob-rho`, `plant-pass`, `plant-fail`, `pair-vieta`, `norm2` |
| `own_n` | 8 det R₃(ρ = 1) = typed N | `ric-gamma`, `jets-urr`, `typed-n` |
| `taylor` | jets: a₂, slope, N(F) = 0, determinant of the block | `ric-gamma`, `jets-urr`, `typed-n`, `jets-a2`, `jets-a3`, `jets-a6`, `deta-prec` |
| `pair` | Δ square, block rebuilt, valuations | `ric-gamma`, `frob-rho`, `pair-vieta`, `norm2`, `jets-a2`, `jets-a3`, `jets-a6`, `deta-prec` |
| `obstruction` | #349's printed series at (2, 1), (1/2, 1/3), exact; product; η², η³ closed forms | `ric-gamma`, `jets-urr`, `frob-rho`, `pair-vieta`, `norm2`, `jets-a2`, `jets-a3`, `jets-a6`, `tgt-sign` |
| `points` | the same at three further points | the same nine |
| `product` | η² and η³ closed forms from the printed O± alone | `tgt-prod` |
| `truncation` | K = 12 against 15 | `ric-gamma`, `deta-prec` |
| `direct` | explicit function at 100 digits | `ric-gamma`, `jets-urr`, `frob-rho`, `dir-norm`, `pair-vieta`, `norm2` |

The run of record (`conical_closure_eta0_ind_output.txt`, script b2e294a, raw folder `I376-rpi5`, `logs/run_03.*`, raw
commit 77a266e5): exit 0; the 13 checks take 70 s (`taylor` 35 s, `direct` 13 s, `truncation` 12 s), the 15 controls
bring the run to 18 min 17 s wall on a Raspberry Pi 5 (one process, nice 10), peak 117 MB, stderr empty. The full list
with the failing checks of each control is in the raw README §5 and §7.

History of the script. Run_01 (the planted checks, 5 of 5, 9 s) and run_02 (13 of 13 checks, 14 of 14 controls, 17 min
7 s) ran the script at 9880c35. While this note was written, the `product` check was found to be fired by none of the
14 controls (it reads the typed series directly, so `tgt-sign` does not reach it). The control `tgt-prod` was added, its
effect computed in a development run (exactly `product` fails), and run_03 from b2e294a is the run of record. The 13
check lines of run_02 and run_03 are identical. No criterion changed. Run_01 and run_02 are kept in raw.

No control was silent. Two of the declared sets deserve a remark. `ric-gamma` fails 7 of its 10 checks by an exception,
not by a False: with the Christoffel sign flipped the jet solver finds that N is not linear in a₂ and asserts. The
`jets-*` controls do not fail `direct`: the explicit function is built from the mutated jets, so only checks that test
N = 0 or the printed targets see them. `deta-prec` is not seen by `obstruction`: the orders it over-claims lie beyond the
compared range at K = 12; `truncation` and `pair` see it.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/conical_closure_eta0_ind.py --no-controls          # the 13 checks, about 70 s on a Raspberry Pi 5
    python3 notes/warp/conical_closure_eta0_ind.py --mutate=NAME           # one control, about 70 s
    python3 notes/warp/conical_closure_eta0_ind.py --only=planted_eta      # the planted checks, 0 s
    python3 notes/warp/conical_closure_eta0_ind.py                         # the checks, then every control (about 18 min)

## 6. Proposed text for `conical_closure_eta0.md` (not applied)

In §3, after "An independent rederivation of the pair is #347's.", add: "#376
([`conical_closure_eta0_ind.md`](conical_closure_eta0_ind.md)) recomputed the analytic family with #347's pair and its own
Taylor recursion: O₊ η³…η⁸, O₋ η⁻¹…η⁸, h η²…η¹² and S₁₁ η⁻²…η⁸ equal the printed series exactly at (f, g) = (2, 1),
(1/2, 1/3), (−3, 1/2), (3, −2), (5/4, 7/3) (*checked symbolically* at those points; the F(0) = ±1 families and the even
solution are not rederived there)."

In §5, after "Shared with #172: the hats, `pair`, `EB` and the sign and normalization conventions.", add "For the analytic
family the independent route of #376 shares only the metric, the normalization and N."

In the table of the Answer, a row for the product of the analytic family: "ρ⁶O₊O₋ = 16g⁴(f² + 1) η² + 8g⁵(9 − 22f² −
7f⁴)/(f(f² − 1)) η³ + O(η⁴) (the Cauchy product of the printed O±; recomputed by #376 with #347's pair, exact at five
points)". The product is not printed in the output of `conical_closure_eta0.py`; if it should be, its η²…η⁷ coefficients
are the `product` check of `conical_closure_eta0_ind_output.txt`.
