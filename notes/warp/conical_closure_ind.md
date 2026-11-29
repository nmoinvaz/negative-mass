# An independent rederivation of #172's closure obstruction on the conical family

November 2026, issue [#347](https://github.com/nmoinvaz/negative-mass/issues/347). Script
[`conical_closure_ind.py`](conical_closure_ind.py), its stdout
[`conical_closure_ind_output.txt`](conical_closure_ind_output.txt). It rederives
[`conical_closure.md`](conical_closure.md) (#172) with code that shares none of #172's: its own Ricci tensor, its own
null pair of R₃ by a different factorization, and its own Frobenius coefficients and series arithmetic. It imports
nothing from the repository, and `conical_closure.py` was not read. What it does share with #172 is listed in §5.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically** (exact, to the order computed),
**numerical evidence**, **conditional**.

## Answer

The result of #172 is reproduced. With k and m normalized by k_ρ = m_ρ = u_ρ (#162), O₊ and O₋ the coefficients of dt
∧ dx ∧ dρ in k ∧ dk and m ∧ dm, on the series of #159:

    ρ³ O₊ = −64 F_∞³ η⁻⁴ + O(η⁻⁶ ln η),    ρ³ O₋ = +64 F_∞ η⁻⁴ + O(η⁻⁶ ln η),    ρ⁶ O₊O₋ = −4096 F_∞⁴ η⁻⁸ + O(η⁻¹⁰ ln η).

Both covectors fail Frobenius at the same order for every real F_∞ ≠ 0 and every C. The coefficients of #172's table
at ν⁶ and ν⁸ (with the logarithms) are reproduced as polynomials in F_∞, C, T.

| acceptance criterion of #347 | result | status |
|---|---|---|
| planted Bessel family: O₊ + O₋ = 2g′(g′² + 4c²) through the same code | exact for ε = ±1 with a symbolic g′; {O₊, O₋} = {O_k, O_m} of #162 in closed form and at its 10 exact jets | **checked symbolically** |
| planted closed pairs give 0 | (0, 0) at 4 points for 2 closed pairs; non-integrable pairs give the direct-derivative values and, for d(x − t) ± x dρ, the hand value ∓(N/x)² | **checked symbolically** (30 digits at exact points) |
| ρ⁶ O₊O₋ = −4096 F_∞⁴ η⁻⁸ + O(η⁻¹⁰ ln η), no C at that order | the ν⁸ coefficient is exactly −4096F⁴ (no C, no T), the ν⁹ and ν¹¹ coefficients are 0, the ν¹⁰ coefficient is 1024F³(20C + 20F³T − F³ + 140FT − 47F), of T-degree 1, so C and ln η first enter at η⁻¹⁰; known through ν¹² | **checked symbolically** |
| a mutation of a₄,₁ changes the order or the coefficient as predicted | a₄,₁ = F(F² + 8): coefficient 1024F²(1 − 4F²), order unchanged; a₄,₁ = 5F³ + 7F: the η⁻⁸ term vanishes and the product starts at η⁻¹⁰ (with ln² η) | **checked symbolically**, predicted before the runs (raw README §5) |

The two individual leading coefficients and the sum and difference agree with #172: ρ³O₊ + ρ³O₋ = −64F(F² − 1)η⁻⁴
(real zeros F = −1, 0, 1, where O₊ and O₋ are each nonzero), ρ³O₊ − ρ³O₋ = −64F(F² + 1)η⁻⁴ (real zero 0).

## 1. The route, and how it differs from #172

**Ricci tensor** (`ricci_generic`). Christoffel symbols and R_bd = ∂_aΓ^a_bd − ∂_dΓ^a_ba + Γ^a_aeΓ^e_bd − Γ^a_deΓ^e_ba
of the metric ds² = −dt² + (dx + u dt)² + dρ² + ρ²dφ², u(x, ρ) undefined, in the coordinates (t, x, ρ, φ), as
polynomials in the jets of u. `ricci` checks R(φ, ·) = 0, that only second derivatives of u occur, and that the frame
block on (e₀ = ∂_t − u∂_x, ∂_x, ∂_ρ) is [[P − h, Q, Z], [Q, −P − h, Y], [Z, Y, h]] of
[`det_classify.md`](det_classify.md) Setup, identically. `conical` checks the chain-rule jets of F(x/ρ) against sympy
differentiation, ρ²R₃ against the printed entries of
#172 §1, and 8 det R₃ = A₀ + ν²A₁ + ν⁴A₂ of [`conical_limit.md`](conical_limit.md) §1.

**Null pair, by a quadratic** (`pencil_sym`, `pair_ser`). Where det R = 0 the null cone of R is two planes through the
kernel, ker k and ker m. Its trace on t = 0 is two lines l = (0, 1, s), the roots of

    R_xx + 2 R_xρ s + R_ρρ s² = 0,    Δ = R_xρ² − R_xx R_ρρ.

If l ∈ ker k then R l = (k m(l) + m k(l))/4 is proportional to k. So k = R l with s the root for ker k, scaled to k_ρ
= u_ρ, and m = R l′ with the other root. The kernel is transversal to t = 0 where Δ ≠ 0. On the series Δ = 16F⁴ν⁶ + …,
a perfect square with √Δ = 4F²ν³ + …, so the roots are real and distinct for every real F ≠ 0 (`series_pair`). This
replaces #172's completion of the square at h and then at S₁₁ (a Schur complement, with w² = −S₁₁/h).

**The two routes give the same pair, also off shell** (**proved** by hand, not by a check). R l has no R_tt in it,
because l has no t component, and #172's defect R₃ − (hL₂L₂ᵀ + S₁₁L₁L₁ᵀ) = diag(D/(hS₁₁), 0, 0) sits in the tt entry
only (the (0,0) frame entry multiplies dt ⊗ dt). Both construct the pair of the same rank-2 matrix R − (D/(hS₁₁)) dt ⊗
dt. So #172's statement that O₊ depends on a₄,₁ (§4 there) and the a₄,₁ mutations here have the same effect, and
`truncation` reproduces #172's free-coefficient run, ρ³O₊ = 16(B − 5F³ − 7F)ν⁴, ρ³O₋ = 64Fν⁴, without having used it.

**Frobenius coefficient.** For a static covector, k ∧ dk = (k_t(∂_xk_ρ − ∂_ρk_x) + k_x∂_ρk_t − k_ρ∂_xk_t) dt ∧ dx ∧
dρ. For u = F(x/ρ), R_ab ~ ρ⁻² and k_a ~ ρ⁻¹, so ρ³O is evaluated at ρ = 1, x = η, with ∂_xf = f′ and ∂_ρf = −f − ηf′
(the two terms in f cancel in O, so the formula is ρ³O = κ_tκ_ρ′ − κ_ρκ_t′ + η(κ_tκ_x′ − κ_xκ_t′)). `homog` checks it
against differentiation in (x, ρ) of the explicit k(x, ρ) at 4 exact points of 2 functions to 1e-30.

**Series** (`Ser`). Truncated Laurent series in ν = 1/η, coefficients polynomials in T = ln η over Q(F, C, B), with
the first unknown order tracked through every product, inverse, square root and derivative. The entries of R are
evaluated on
#159's series through ν⁸; Δ, √Δ and the roots by series arithmetic (the small root from the product of the roots).

## 2. Planted truth, through the same functions

- `planted_pairs`: R = (k m + m k)/4 for explicit pairs through `pencil_sym` and `frob_xy`; the recovered pair
  rebuilds R to 1e-20. Closed pairs e^−χ d(t + x + ρ), e^χ d(t − x + ρ²/2) with χ = 2x + ρ³/3 and e^−χ d(t + xρ), e^χ
  d(t + ρ − x²/2) with χ = xρ: (0, 0). Non-integrable (d(x − t) + x dρ, d(x − t) − x dρ): (−(N/x)², +(N/x)²) with N
  the normalization; a scaled pair (e^x(−1, 1, xρ), ρ(−1, 1, −xρ)): the values of direct differentiation.
- `planted_bessel`: u = cx + g(ρ), g″ + g′/ρ = ε(g′² + 2c²). det R₃ = 0, Δ = g′²(g′² + 2c²)/4, O₊ + O₋ = 2g′(g′² +
  4c²) with no use of the ODE beyond the pair's existence, the pair equal to #162's closed forms O_k, O_m (up to the
  swap that √Δ → −√Δ makes), and the five exact jets of #162's table at ε = ±1 (for example (c, g′, ρ) = (2, 1, 5/7):
  {677/15, −167/15} at ε = +1).

## 3. The series

| order | ρ³O₊ (k ∧ dk) | ρ³O₋ (m ∧ dm) |
|---|---|---|
| ν⁴ | −64F³ | 64F |
| ν⁶ | 8F²(28C − 11F³ − 85F) + 224F³(F² + 7)T | −24(4C + 3F³ − 3F) − 96F(F² + 7)T |
| ν⁸, T⁰ | −8F(56C² − 30CF³ − 298CF + 29F⁶ + 76F⁴ + 283F²) | 4(32C² + 12CF³ − 92CF + 17F⁶ + 106F⁴ − 51F²)/F |
| ν⁸, T¹ | −16F²(F² + 7)(56C − 15F³ − 149F) | 16(F² + 7)(16C + 3F³ − 23F) |
| ν⁸, T² | −448F³(F² + 7)² | 128F(F² + 7)² |

The table to K = 13 (typed series through n = 12; ρ³O₊ known through ν¹³, ρ³O₋ through ν¹⁵), typed from #159's solver output,
is in [`conical_closure_ind_k13_table.txt`](conical_closure_ind_k13_table.txt) (#433; *checked symbolically*: det R₃ = 0 through ν¹⁹).

These are #172's coefficients; `compare172` checks equality as polynomials in F, C, T with the table typed from #172
§3. The labels: k₊ is the covector with k_x/k_ρ ~ η (the larger x component), k₋ the one with k_x/k_ρ ~ ν. The
product, `obstruction`:

    ρ⁶ O₊O₋ = −4096F⁴ ν⁸ + 0·ν⁹ + 1024F³(20C + 20F³T − F³ + 140FT − 47F) ν¹⁰ + 0·ν¹¹ + …

The T-degree of the ν⁸⁺²ᵐ coefficient is m, so every term from ν¹⁰ on is O(η⁻¹⁰ ln η) (the degree is read here only
through ν¹⁰; it is not proved for all orders). `truncation`: the series through ν⁴ already gives the leading
coefficients (K = 4: O₊ known through ν⁴, O₋ through ν⁶), K = 4, 6, 8 agree where known, and with a₄,₁ = B free: ρ³O₋
= 64Fν⁴ (no B, no C), ρ³O₊ = 16(B − 5F³ − 7F)ν⁴ (no C), product 1024F(B − 5F³ − 7F)ν⁸.

`series_resid` is the check that #159's series is a solution of my own det R₃ = 0: no nonzero coefficient below ν¹⁵
(the series is known to ν⁸ and the next unknown, a₁₀, enters at ν¹⁶), and each of a₂,₀, a₄,₁, a₄,₀, a₆,₀, a₈,₃ moved
by 1 makes det R₃ first nonzero at ν⁸, ν¹⁰, ν¹², ν¹², ν¹⁴ (a₄,₀ = C is free, and a₆,₀ is tied to it).

## 4. The a₄,₁ mutation, predicted and observed

Predicted before the mutated runs by the explicit-function path (`direct`, which does not use `Ser`) at F = 3/2, with
the formulas coded in `b41_effect`:

| a₄,₁ | ρ³O₊/ν⁴ | ρ⁶O₊O₋/ν⁸ | det R₃/ν¹⁰ | observed (series) |
|---|---|---|---|---|
| F(F² + 7) (the series) | −64F³ | −4096F⁴ | 0 | as in the Answer |
| F(F² + 8) | 16F(1 − 4F²) | 1024F²(1 − 4F²) | 64F⁴ | equal (`--mutate=b41-plus`, `b41_effect` passes) |
| 5F³ + 7F | 0 | 0, the product starts at ν¹⁰ | 256F⁶ | equal (`--mutate=b41-kill`, `b41_effect` passes) |

`direct` evaluates all three values of a₄,₁ on an explicit K = 4 function at ν = 1e−12 and 100 digits: the three
leading coefficients and the det R₃ coefficient agree with the formulas to 1e−9. The series changes at the order where
a₄,₁ first enters the equation (ν¹⁰ in det R₃, ν⁴ in O₊) and nowhere earlier.

## 5. What is shared, and what the code proves

Shared with #172: the metric and the coframe (the pair is built in coordinates here); the normalization k_ρ = m_ρ =
u_ρ, k(ξ)m(ξ) = 2R(ξ, ξ) and the closure ⟹ Frobenius step, from #162 §1; the reduction to u = F(x/ρ) and the ODE det
R₃ = 0, from #80; **#159's series** through ν⁸ (typed from `conical_limit.md` §3 and `conical_limit_output.txt`, not
rederived; `series_resid` tests it against this note's own det R₃); sympy 1.14.0 and mpmath 1.3.0. Typed comparison
targets, not inputs: R₃ of `det_classify.md`, the printed entries and the θ-form of N, #162's table, #172's table. Not
shared: the Ricci code, the factorization, the Frobenius coefficient, the series arithmetic and the numerics.

The code proves, as exact identities (sympy, rational arithmetic with symbolic F, C, B): the frame block of the own
Ricci tensor for a generic shift (`ricci`) and the conical entries (`conical`); the planted cases (`planted_pairs`,
`planted_bessel`); that #159's series solves det R₃ = 0 through ν¹⁴ (`series_resid`); the pair on the series and its
reconstruction R = (k₊k₋ + k₋k₊)/4 in all six entries through ν⁸ at least (`series_pair`); the coefficients of ρ³O±
and of the product, the sum and difference zeros, the truncation and a₄,₁ results (`obstruction`, `compare172`,
`truncation`). It computes **numerical evidence** at 100 digits in `homog` (1e-30) and `direct` (remainders that fall
like ν^prec).

By hand: the equality of this route and #172's Schur route off shell (§1); closure ⟹ k ∧ dk = 0 and m ∧ dm = 0 (#162
§1); the homogeneity reduction; that the sign of √Δ only swaps k and m.

Not tested here: that an actual solution of N = 0 follows the formal series in F′, F″, F‴ (#172 §5 is *conditional* on
#168 Theorem B for these, with numerical tests of its own; [`conical_actual_ind.md`](conical_actual_ind.md) (#372) integrates N = 0 numerically from the K = 8 and K = 13 starts and agrees with this note's O series at K = 13 to 6.1e-11; at K = 8 the series differs by up to 1.3e-6); the region
of small
|x/ρ|; non-axisymmetric or time-dependent deformations. #172's conditional step stands as it is.

## 6. Checks and controls

11 checks (and the effect check of the a₄,₁ mutations) all pass in the run of record; 17 controls, each fails exactly
the checks declared for it. The declared effects were computed in development runs before the criteria were declared
(README of the raw folder `I347-rpi5`, §5).

| check | what it tests | controls (`--mutate=`) |
|---|---|---|
| `ricci` | own Ricci tensor against det_classify's R₃ | `ric-typed-y`, `ric-gamma` |
| `conical` | jets, printed entries, θ-form of N | `typed-a1`, `jets-urr` |
| `planted_pairs` | closed pairs give 0, non-integrable the direct values | `plant-pass`, `plant-fail` |
| `planted_bessel` | the Bessel family and its sum identity | `bes-sum`, `bes-ode` |
| `homog` | ρ = 1 evaluation of O against full differentiation | `frob-rho` |
| `series_resid` | #159's series solves det R₃ = 0, sensitivity of the check | `ser-a2`, `b41-plus`, `b41-kill` |
| `series_pair` | √Δ a square, R rebuilt from the pair | `pair-vieta` |
| `obstruction` | leading coefficients, product, orders, zero sets | `obs-sign`, `b41-plus`, `b41-kill` |
| `compare172` | #172's table through ν⁸ | `cmp-sign` |
| `truncation` | K = 4, 6, 8 and the free a₄,₁ run | `trunc-coef` |
| `direct` | explicit function at 100 digits against the series; a₄,₁ predictions | `dir-norm` |

The run of record (`conical_closure_ind_output.txt`, script f42ff1e, raw folder `I347-rpi5`, `logs/run_02.*`): exit 0;
the 11 checks take 43 s, the 17 controls bring the run to 13 min 2 s wall on a Raspberry Pi 5 (one process, nice 10),
peak 121 MB. The planted checks alone ran first (`logs/run_01.log`, 10 s). The full list with the failing checks of
each control is in the raw README §5. Three controls were silent in the first development run and were rewritten
(README §7): `frob-rho` (the terms in f cancel in O, so dropping them changes nothing; it now drops η), and
`plant-pass`, `plant-fail` (the planted check compared the pencil result with direct derivatives of the already
mutated pair).

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/conical_closure_ind.py --no-controls     # the 11 checks, about 45 s on a Raspberry Pi 5
    python3 notes/warp/conical_closure_ind.py --mutate=NAME      # one control
    python3 notes/warp/conical_closure_ind.py                    # the checks, then every control (about 13 min)

## 7. Proposed text for `conical_closure.md` (not applied)

In the first paragraph, after "the Ricci tensor, the null pair, the Frobenius coefficients, the series arithmetic and
the numerics are its own code.", add: "Rederived independently in #347
([`conical_closure_ind.md`](conical_closure_ind.md)): own Ricci tensor, a different factorization of R₃, own Frobenius
coefficients and series arithmetic; the coefficients of ρ³O± through ν⁸ and ρ⁶O₊O₋ = −4096F_∞⁴η⁻⁸ + O(η⁻¹⁰ ln η) are
reproduced (*checked symbolically*; #159's series is shared as input)."

In the "Coordinator's review", the bullet "**Not independently rederived here.** …" becomes "**Independently rederived
in #347** ([`conical_closure_ind.md`](conical_closure_ind.md)): …; the step from the formal series to actual solutions
(§5, *conditional*) is not rederived there."

In the table of the Answer, the row "what the order rests on" may add "(independent route: #347)".

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I347-mac-review`, eea4bd47), with criteria declared before any rerun:
- **Independence.** The script imports nothing from the repository (the standard library, sympy, mpmath).
- **Rerun.** `--no-controls` reproduces the 11 check lines of the output of record apart from the timings.
- **Controls.** `b41-plus` and `obs-sign` fail exactly their declared checks.
- **Applied.** The proposed text is in `conical_closure.md`: its first paragraph, and its review bullet, now "independently
  rederived".
