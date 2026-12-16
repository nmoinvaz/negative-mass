# Closure fails on the conical family at large x/ρ, for every limit F_∞ ≠ 0 and every C

November 2026, issue [#172](https://github.com/nmoinvaz/negative-mass/issues/172). Script
[`conical_closure.py`](conical_closure.py), its stdout [`conical_closure_output.txt`](conical_closure_output.txt). It
continues [`conical_limit.md`](conical_limit.md) (#159), [`conical_attraction.md`](conical_attraction.md) (#168) and the
Frobenius route of [`bessel_closure.md`](bessel_closure.md) (#162). It imports from the repository only the series solver
of `conical_limit.py` and `det_classify.conical_N` (a comparison target); the Ricci tensor, the null pair, the Frobenius
coefficients, the series arithmetic and the numerics are its own code. Rederived independently in #347
([`conical_closure_ind.md`](conical_closure_ind.md)): own Ricci tensor, a different factorization of R₃, own Frobenius
coefficients and series arithmetic; the coefficients of ρ³O± through ν⁸ and ρ⁶O₊O₋ = −4096F_∞⁴η⁻⁸ + O(η⁻¹⁰ ln η) are
reproduced (*checked symbolically*; #159's series is shared as input).

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically** (to the order computed, not proved for all
orders), **numerical evidence**, **conditional** (hypothesis named).

## Answer

Closure of [`two_scalars.md`](two_scalars.md) fails on the open set η = x/ρ > η₀ for every conical shift u = F(x/ρ) with
det R₃ = 0 that has a limit F_∞ ≠ 0 at η → +∞ (and, by the isometry (t, x) → (−t, −x), at η → −∞), for every C. The two
null covectors of R, k = u_ρ(L₂ + wL₁) and m = u_ρ(L₂ − wL₁) (the normalization of #162: both have the dρ-component u_ρ, and
k(ξ)m(ξ) = 2R(ξ, ξ)), have, with O₊ and O₋ the coefficients of dt ∧ dx ∧ dρ in k ∧ dk and m ∧ dm, on the series of #159:

    ρ³ O₊ = −64 F_∞³ η⁻⁴ + O(η⁻⁶ ln η),        ρ³ O₋ = +64 F_∞ η⁻⁴ + O(η⁻⁶ ln η).

Both are nonzero for every real F_∞ ≠ 0 and every C, at the same order η⁻⁴. C and the logarithm first enter at η⁻⁶.

| question | answer | status |
|---|---|---|
| first order and coefficient, as a function of (F_∞, C) | η⁻⁴; −64 F_∞³ for k ∧ dk, +64 F_∞ for m ∧ dm; no C, no ln η at this order | **checked symbolically** (series through η⁻¹³, own pair, own Ricci tensor) |
| zero set in the family (F_∞ ≠ 0) | empty. The leading coefficients vanish only at F_∞ = 0, where there is no family | **checked symbolically** |
| the sum O₊ + O₋ | −64 F_∞ (F_∞² − 1) η⁻⁴: it vanishes at F_∞ = ±1, where O₊ = ∓64 η⁻⁴ and O₋ = ±64 η⁻⁴ are each nonzero | **checked symbolically** |
| what the order rests on | the series through η⁻⁴; a₂,₀ = −2F_∞ alone for O₋; also the logarithm's coefficient a₄,₁ = F_∞(F_∞² + 7) for O₊; K = 4, 6, 9, 13, 17 agree | **checked symbolically** |
| closure fails on η > η₀ for an actual solution with a limit | O± ≠ 0 there, so no χ exists on any open subset | **proved** (#348, [`theoremB_deriv348.md`](theoremB_deriv348.md): p, q, θq follow the series with explicit constants for m ≤ 3, and the ν⁴ coefficients −64F_∞³, 64F_∞ follow; a second route needs only #168 Theorem A; independent review pending, #573); **numerical evidence** below |
| closure on all of η ∈ ℝ | not asked: #167 found no global solution | — |
| closure near η = 0, shifts regular there | fails on 0 < \|η\| < η₁ for the analytic family (every (f, g)), and for the F(0) = ±1 family and the even solution of #167 | **checked symbolically** (#349, [`conical_closure_eta0.md`](conical_closure_eta0.md); #376 recomputed the analytic family with #347's pair); *conditional* on a C^∞ solution for the last two (#375: numerical evidence of a positive radius) |
| closure on a member between η₁ and η₀ | fails on every open subset of its real-analytic interval, up to a fold, an F → 0 end or a pole of F″ (the first degeneration of 188 members and both sides) | **proved** from #349's leading term (#374, [`conical_degeneration.md`](conical_degeneration.md)); the ends **numerical evidence** |

So `det_classify.md` §10's "closure on the conical family: not tested" is decided for every solution with a limit
(F_∞ ≠ 0 is all of them, #168 Theorem C, except the constants, where R = 0). It needs no global solution: closure is
local, and the region η > η₀ is open.

**This is the issue's alternative "nonzero at some order", at the lowest order and for both covectors.** The branch "both
vanish to every order, then run the full closure test" did not occur, so `two_scalars.closure` was not run on the family.

## 1. The null pair and the two coefficients

Coframe θ⁰ = dt, θ¹ = dx + u dt, θ² = dρ. The own Ricci tensor of a generic static u(x, ρ) has the frame block
R₃ = [[P − h, Q, Z], [Q, −P − h, Y], [Z, Y, h]] of [`det_classify.md`](det_classify.md) Setup and R(e_φ, ·) = 0
(`ricci`, exact). Completing the square at h gives R₃(ξ, ξ) = h L₂(ξ)² + S₀₀ξ₀² + 2S₀₁ξ₀ξ₁ + S₁₁ξ₁², with L₂ = (Z/h, Y/h, 1)
and S the Schur complement. The identity

    R₃ − (h L₂L₂ᵀ + S₁₁ L₁L₁ᵀ) = diag(D/(h S₁₁), 0, 0),   L₁ = (S₀₁/S₁₁, 1, 0),   D = det R₃,

is exact for a symbolic block (`factor`). On D = 0, R₃(ξ, ξ) = h (L₂ + wL₁)(ξ) (L₂ − wL₁)(ξ) with w² = −S₁₁/h. Where h > 0
and S₁₁ < 0, w is real and R = aa − bb has real a, b; the pair k, m is the pair of null lines of #162 (unique up to
k → λk, m → m/λ and a swap, by unique factorization of the quadratic form R(ξ, ξ)).

For a covector a₀θ⁰ + a₁θ¹ + a₂θ² that does not depend on t the coordinate components are (a₀ + a₁u, a₁, a₂). Write Wd(a, b)
for the coefficient of dt ∧ dx ∧ dρ in a ∧ db. With dw = d(w²)/(2w),

    (L₂ + wL₁) ∧ d(L₂ + wL₁) = E + wB,    (L₂ − wL₁) ∧ d(L₂ − wL₁) = E − wB,
    E = Wd(L₂, L₂) + w² Wd(L₁, L₁),   B = Wd(L₂, L₁) + Wd(L₁, L₂) + (L₂ ∧ d(w²) ∧ L₁)/(2w²),

so, with k = u_ρ(L₂ + wL₁), O₊ = 2h(E + wB), O₋ = 2h(E − wB), O₊ + O₋ = 4hE. A rescaling k → λk changes O to λ²O: whether
O vanishes does not depend on the normalization, the order in 1/η and the coefficient do. In the normalization with the dρ
component 1 (k′ = L₂ + wL₁) the obstruction is ρ⁻¹(E + wB) = −4F_∞ ρ⁻¹ + … for k′ and ρ⁻¹(E − wB) = (4/F_∞) ρ⁻¹ + … for m′
(from 2h = 16F_∞²η⁻⁴ + …), at order η⁰.

**Closure ⟹ k ∧ dk = 0 and m ∧ dm = 0** (**proved**, [`bessel_closure.md`](bessel_closure.md) §1): if e^χ k is closed then
dk = −dχ ∧ k, so k ∧ dk = 0; likewise e^−χ m closed gives dm = dχ ∧ m and m ∧ dm = 0. The test is necessary, not
sufficient; failing it at one point of an open set is failure of closure on that set.

For u = F(x/ρ), ρ²R₃ depends on η alone: P = −(F′² + FF″), Q = −ηw/2, Z = −w/2, Y = −(ηF′² + Fw/2), h = η²F′²/2 with
w = F′ + ηF″ (`ricci`). With ν = 1/η, p = ηF′ = θF, q = θ²F, θ = η d/dη: F′ = νp, F″ = ν²(q − p), and a function f(η) has
∂ₓf = νθf/ρ, ∂_ρf = −θf/ρ. So ρ³O is a Laurent series in ν with powers of T = ln η when F is the series of #159, computed by
exact arithmetic in Q(F_∞, C) with the first unknown order tracked through products, inverses and the square root. `series_resid`
finds h = 8F_∞²ν⁴ + …, S₁₁ = −2F_∞²ν² + …, w² = ν⁻²/4 + … for every real F_∞ ≠ 0, so the pair is real and R = aa − bb.

## 2. Planted truth, through the same functions

`planted_bessel`: the Bessel family u = c x + g(ρ) of #162, own Ricci tensor, the same `pair` and `EB`, on the ODE
g″ + g′/ρ = ε(g′² + 2c²), ε = ±1. Exactly, E = (g′² + 4c²)/g′ and w² = (g′² + 2c²)/g′², so O₊ + O₋ = 4hE =
2g′(g′² + 4c²), as #162's Lemma 2. At the exact jets (c, g′, ρ) = (2, 1, 5/7), (6, 17, 5/7), (3, 7/2, 2/3), (−6, 7, 3/11),
(−2, 1, 4/39) the pair {O₊, O₋} equals {O_k, O_m} of #162: (677/15, −167/15), (1595569/95, −196979/95), (38507/88, −8785/88),
(−763, 3465), (0, 34) at ε = +1, and the closed forms at ε = −1.

`planted_pairs`: the closed pair (dρ, dt) gives (O₊, O₋) = (0, 0); the boosted closed pair k = e^−χ d(t + x + ρ),
m = e^χ d(t − x + ρ²/2), χ = c x + g(ρ), gives (0, 0); the non-integrable (dt, x dρ) gives {O₊, O₋} = {−2, 2}, the value
predicted from 2(m_ρ/k_ρ)O(k) and 2(k_ρ/m_ρ)O(m) with O(k), O(m) taken by direct derivatives. `factor` also compares E ± wB
with a direct sympy derivative of the explicit covector L₂ ± wL₁ of a polynomial shift at four exact points.

## 3. The series

With F = F_∞ + Σ aₙ,ⱼ ν^n T^j of #159 §3 (generated here from this file's own N = 8 det of the hats, which `ricci` compares with
`det_classify.conical_N()` and with the typed A₀ + ν²A₁ + ν⁴A₂), `series_resid` finds that the determinant of the hats of R₃
has no nonzero coefficient below ν²⁰, the order to which it is known. The series of ρ³O± through ν⁸
(`conical_closure_output.txt` has ν¹⁰; the series is known below ν¹⁴):

| order | ρ³ O₊ (k ∧ dk) | ρ³ O₋ (m ∧ dm) |
|---|---|---|
| ν⁴ | −64F³ | 64F |
| ν⁶ | 8F²(28C − 11F³ − 85F) + 224F³(F² + 7) T | −24(4C + 3F³ − 3F) − 96F(F² + 7) T |
| ν⁸, T⁰ | −8F(56C² − 30CF³ − 298CF + 29F⁶ + 76F⁴ + 283F²) | 4(32C² + 12CF³ − 92CF + 17F⁶ + 106F⁴ − 51F²)/F |
| ν⁸, T¹ | −16F²(F² + 7)(56C − 15F³ − 149F) | 16(F² + 7)(16C + 3F³ − 23F) |
| ν⁸, T² | −448F³(F² + 7)² | 128F(F² + 7)² |

(F = F_∞.) Sum and difference at ν⁴: −64F(F² − 1) and −64F(F² + 1). The real zeros of −64F³ and 64F are {0}; of the sum {−1, 0, 1};
of the difference {0} (`zero_set`). At F_∞ = +1: (O₊, O₋) = (−64, 64) η⁻⁴ρ⁻³, at F_∞ = −1: (64, −64). So sign O₊ = −sign F_∞ and
sign O₋ = sign F_∞ at leading order. A criterion built on the sum alone, as in the Bessel case, would have found zeros at F_∞ = ±1
and no more; closure needs both, and each is nonzero there.

## 4. What the order rests on, and a higher truncation

`truncation` runs the series through ν⁴, ν⁶, ν⁹, ν¹³ and ν¹⁷. Each gives O± known below ν^(K+1), and each equals the
K = 13 series wherever both are known (including the ν⁴ coefficients above). The lowest-order claim therefore needs only the
series through η⁻⁴. With a₂,₀ = −2F_∞ and the two coefficients at ν⁴ free, a₄,₀ = C and a₄,₁ = B, and nothing beyond ν⁴ (the run
is exact):

    ρ³ O₋ = 64 F_∞ ν⁴ + …  (no C, no B),         ρ³ O₊ = 16 (B − 5F_∞³ − 7F_∞) ν⁴ + …  (no C).

At the value B = F_∞(F_∞² + 7) that the ODE forces (the resonance of #159 §3, proved in #168 Theorem B) this is −64F_∞³. So
O₋ ≠ 0 at ν⁴ alone gives the failure, whatever a₄,₀ and a₄,₁ are; for O₊ the logarithm's coefficient enters, and it is determined.
A higher truncation adds terms at ν⁶ and beyond and changes none of these coefficients. This says nothing about whether the
higher coefficients vanish: they do not need to.

## 5. Actual solutions, and η → −∞

The series is the formal expansion; the solutions are #168's. Three computations on actual or explicit functions (all at 40
digits, **numerical evidence**):

- `jets_num`: N = 0 integrated inward by `mpmath.odefun` from the K = 13 series at η = 1000, for (F_∞, C) = (1, 0), (−1, 2),
  (1/3, −1), (2, 1/2). At η = 200 and 100, F‴ from the implicit derivative of N = 0, and O± from the exact-jet formula, agree
  with the series to 1e-8 relative (worst 6.1e-11, at η = 100; at η = 200 the worst is 1.2e-13, so the difference is the series'
  truncation, which falls as ν¹⁰). Checked independently in #372 ([`conical_actual_ind.md`](conical_actual_ind.md)): an own
  40-digit integrator, an own implicit F‴ and #347's pair and Frobenius code give the same O± to 6.1e-11 at worst against the K = 13
  series (the K = 8 O series differs by up to 1.3e-6, its own truncation; the K = 8 and K = 13 starts agree to 1e-14), and the mirror
  pair to 4e-32 (*numerical evidence*, the formal series and #347's pair code shared); all 76 printed numbers of the table below
  are reproduced.
- `coord_num`: k = u_ρ(L₂ ± wL₁) built numerically from u(x, ρ) = F(x/ρ), and k ∧ dk by numerical differentiation of its
  components (`mpmath.diff`), with no use of E and B: agrees with the series to 1e-8 relative (worst 3.3e-10 at η = 100).
- `mirror`: u = F(−x/ρ) at −x gives the same unordered pair {O₊, O₋} as F(x/ρ) at +x, to 1e-12 relative (it agrees to rounding).
  The map (t, x) → (−t, −x) is an isometry between the metrics of F(η) and F(−η), keeps dt ∧ dx ∧ dρ and the dρ normalization,
  and so exchanges η → +∞ with η → −∞ (N contains η only as η², #159 §1).

| (F_∞, C) | η | ρ³O₊ solution | ρ³O₊ series | ρ³O₋ solution | ρ³O₋ series | −64F_∞³η⁻⁴, 64F_∞η⁻⁴ |
|---|---|---|---|---|---|---|
| (1, 0) | 200 | −3.986391885e-8 | −3.986391885e-8 | 3.993650473e-8 | 3.993650473e-8 | −4.0e-8, 4.0e-8 |
| (1, 0) | 100 | −6.325666974e-7 | −6.325666974e-7 | 6.364793833e-7 | 6.364793833e-7 | −6.4e-7, 6.4e-7 |
| (−1, 2) | 100 | 6.330088472e-7 | 6.330088472e-7 | −6.366696234e-7 | −6.366696234e-7 | 6.4e-7, −6.4e-7 |
| (1/3, −1) | 100 | −2.348365986e-8 | −2.348365986e-8 | 2.12406134e-7 | 2.12406134e-7 | −2.4e-8, 2.1e-7 |
| (2, 1/2) | 100 | −5.037823891e-6 | −5.037823891e-6 | 1.269858555e-6 | 1.269858555e-6 | −5.1e-6, 1.28e-6 |

(The remaining rows, η = 200 for the other three pairs, are in the output.)

**From the formal series to solutions** (**proved** in #348, [`theoremB_deriv348.md`](theoremB_deriv348.md); independent review pending, #573). #348's Theorem B′
gives |X − X^(2m)| ≤ M_m η^(−2m−2)(1 + ln η)^m for X = F, p = ηF′, q = θp and θq, m = 1, 2, 3, with M_m explicit in
(F_∞, C, η₀), and derives the ν⁴ coefficients of O± both from the m = 2 jets and from #168 Theorem A alone. The reading
below is the one #348 replaces. Let F ∈ C² solve N = 0 on [η₀, ∞) with a limit. By #168 Theorem C, F is
eventually constant (u constant: R = 0, flat in boosted coordinates) or in the family. For the family, #168 Theorem B has
|F − F⁽²ᵐ⁾| ≤ M_m η^(−2m−2)(1 + ln η)^m for F; its proof has ζ and ê* analytic in (ζ, σ, G²), so p = ηF′ and q = θp are analytic
functions of (ζ, σ, G) with the termwise expansions, and so is θq (F‴ is the derivative along the analytic system (1) of #168).
O± are rational in (η, F, F′, F″, F‴) and w, with the denominators h and S₁₁ nonzero at large η, so they have the expansion above.
That reading of Theorem B for F′, F″, F‴ is not written out in #168 or here; `jets_num` tests it on integrated solutions. Given it,
ρ³O₊η⁴ → −64F_∞³ ≠ 0 and ρ³O₋η⁴ → 64F_∞ ≠ 0, so there is η₁ with O₊ ≠ 0 and O₋ ≠ 0 on {x/ρ > η₁}, and no χ exists on any open
subset of it. For a solution with a limit at −∞ the same holds on {x/ρ < −η₁} (the mirror image F(−η) is in the family).

## 6. Checks and controls

11 checks, all pass in the run of record (`conical_closure_output.txt`; exit 0, 206 s on the Mac, peak 116 MB under
`/usr/bin/time -l`). 15 controls, each exits 1 with its target check failing and no other check of those it runs failing
(logs `final_<name>.log` in the raw folder; the 12 controls that do not name a numerical check ran with `--skip-num`, so they do
not test that the numerical checks are untouched, and the baseline run holds those). Per check, in seconds: `ricci` 1, `factor` 1,
`planted_bessel` 1, `planted_pairs` 0, `series_resid` 30, `obstruction` 1, `truncation` 132, `zero_set` 1, `jets_num` 38,
`coord_num` 2, `mirror` 1.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `ricci` | own Ricci block, R(e_φ, ·) = 0, hats, 8 det = `conical_N`, θ-form | `ric-ysign` | Y built as u u_xρ/2 − u_x u_ρ |
| `factor` | Schur identity, E ± wB against a direct derivative | `fac-pivot`, `eb-cross` | L₁ = (S₀₁/S₀₀, 1, 0); the term L₂ ∧ d(w²) ∧ L₁/(2w²) dropped |
| `planted_bessel` | 4hE = 2g′(g′² + 4c²), w², 5 exact jets against #162 | `bes-sum`, `bes-ode` | expects 2g′(g′² + 2c²); the ODE with −ε |
| `planted_pairs` | closed pairs give 0, (dt, x dρ) gives {−2, 2} | `plant-pass`, `plant-fail` | the boosted m with x dρ for ρ dρ; the closed (dt, ρ dρ) for (dt, x dρ) |
| `series_resid` | det of the hats of R₃ vanishes to ν²⁰; h > 0, S₁₁ < 0, w² > 0 | `ser-b8`, `ser-a2` | a₄,₁ = F_∞(F_∞² + 8); a₂,₀ = −F_∞ |
| `obstruction` | the series of ρ³O±, leading coefficients, sum, difference | `obs-sign` | expects +64F_∞³ and −64F_∞ |
| `truncation` | K = 4, 6, 9, 13, 17 agree; the free-coefficient run | `trunc-b` | the K = 9 member has a₄,₁ = F_∞(F_∞² + 8) |
| `zero_set` | real zeros of the leading coefficients, sum, difference | `zset-sum` | the sum is −64F(F² + 1) |
| `jets_num` | integrated solution against the series, 1e-8 | `jets-f3` | F‴ with the wrong sign of the F′N_F term |
| `coord_num` | numerical k ∧ dk against the series, 1e-8 | `coord-u` | k_t = α − βu |
| `mirror` | {O₊, O₋} at −x equals the pair at +x, 1e-12 | `mirror-f` | the mirror image −F(−η) |

The computed effect of each control, before it was declared, is in the README of the raw folder. `bes-ode` leaves the sum and
w² True (both are even in ε) and fails the jets; `eb-cross` leaves the two algebraic identities True and fails the direct
derivative. `mirror-f` fires with a margin of only 1.7e-3 against 1e-12 at F_∞ = ±1, because there O₊ ≈ −O₋ and the negated pair
is close to the original.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/conical_closure.py --no-controls      # the 11 checks, about 3.5 min (K = 17 in `truncation` takes 2 min of it)
    python3 notes/warp/conical_closure.py --mutate=NAME       # one control (add --skip-num unless it targets a numerical check)
    python3 notes/warp/conical_closure.py                     # the checks, then every control (about 44 min: the checks 3.5 min, the 15 controls 40 min)

Times are on the coordinator's Mac (Apple M5, shared), nice 10; the run of record ran the checks and the controls side by side as two processes.

## 7. What the code proves, and what is assumed

The code proves, as exact identities (sympy, rational arithmetic, symbolic F_∞ and C): the frame block of the own Ricci tensor
for a generic shift and the hats of the conical one (`ricci`); the Schur identity and the formula E ± wB (`factor`); #162's
sum identity and closed forms through the same functions (`planted_bessel`); the planted pairs; the series of ρ³O± through ν¹³,
its leading coefficients, the sum and the difference, its independence of the truncation from K = 4 on, and the real zeros
(`obstruction`, `truncation`, `zero_set`). It computes **numerical evidence** at 40 digits in `jets_num`, `coord_num`, `mirror`.

By hand: closure ⟹ Frobenius (#162 §1); the null pair of a rank-2 block of signature (1, 1) and the normalization; the dρ
normalization's sign irrelevance; the homogeneity reduction (θ-calculus); the mirror isometry; the passage from the formal series to
solutions (§5, proved in #348).

Shared with other notes: the metric, N and the series of F are #80's and #159's (here regenerated from the own Ricci tensor and
checked against `conical_N` and the typed θ-form; the solver `conical_limit.formal_series` is imported, and its output was
rederived by the coordinator's `ind159` through n = 9 and by #167's crate through n = 17); the normalization of k, m is #162's;
the planted Bessel values are #162's printed ones.

Assumed: two real minimally coupled scalars with a Lorentzian kinetic form and any potential (so λ = 0, #65's lemma); G_ab = 8πT_ab;
an axisymmetric shift u = F(x/ρ) of class C³ (O needs F‴, which exists on the family by implicit differentiation of N = 0);
sympy 1.14.0 and mpmath 1.3.0.

Not tested: `two_scalars.closure` on the conical family (no branch left to run, and no exact jet on N = 0 with F‴ at hand);
non-axisymmetric or time-dependent deformations; whether a given pair (F_∞, C) is realized by an actual solution; closure on all
of η ∈ ℝ (#167: no global solution found); the continuation of a member past an a₃ → 0 end (#374; the region η < η₁ is
decided by #349 and #374).

## 8. Lemmas for Lean (#135)

Statements only; ℝ throughout.

1. **Schur identity** (`field_simp`, `ring`). For a symmetric 3 × 3 block with h ≠ 0 and S₁₁ ≠ 0, R₃ − (h L₂L₂ᵀ + S₁₁L₁L₁ᵀ) =
   diag(det R₃/(h S₁₁), 0, 0).
2. **Frobenius coefficient**. For covectors with coordinate components (a₀ + a₁u, a₁, a₂) independent of t, the coefficient of
   k′ ∧ dk′ for k′ = L₂ + wL₁ is E + wB with E, B as in §1, given dw = d(w²)/(2w).
3. **Closure ⟹ Frobenius** (as #162 Lemma 6). dk = −ω ∧ k ⟹ k ∧ dk = 0.
4. **Leading coefficients** (`ring` on the series of §3). With a₂,₀ = −2F_∞, a₄,₁ = F_∞(F_∞² + 7): O₊ = −64F_∞³ν⁴ + …,
   O₋ = 64F_∞ν⁴ + …, and −64F³ = 0 or 64F = 0 only at F = 0.

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `conical_closure.py`, `.md` and `_output.txt`, the files the issue names.
- **Rerun on the Mac** (`--no-controls`, 259 s): 11 of 11, equal to the output of record apart from timings.
- **Independently rederived in #347** ([`conical_closure_ind.md`](conical_closure_ind.md)): its own Ricci tensor, null
  pair (the roots of the quadratic on t = 0), Frobenius coefficients and series arithmetic. It gives the same ρ³O± through ν⁸
  and ρ⁶O₊O₋ = −4096 F_∞⁴ η⁻⁸ with no C, and its a₄,₁ mutations move the coefficient as predicted. The step from the formal
  series to actual solutions (§5, *conditional*) is not rederived there.
- **Applied.** `det_classify.md` (the table row, an update after #159's paragraph, §10 and §12), `conical_limit.md` §6 (c), and
  `two_scalars.md`'s "Not covered" bullet; `conical_global.md`'s answer names the result.
- **Follow-ups.** Recommended tasks 1 and 2 are #348 and #349 (done).

## 9. What `det_classify.md`, `conical_limit.md` and `two_scalars.md` should now say

There is no separate warp README; the files that mention closure on the conical family are these three. Proposed text, not applied.

**`det_classify.md`**. Row "conical b = F(x/ρ)" of the table: replace the closure column "not run" by "fails for η > η₀ on every
limit member (#172)". After the "Update from #159" paragraph of §6, add: "**Update from #172** ([`conical_closure.md`](conical_closure.md)):
closure fails on the region η > η₀ of every solution with a limit. The null covectors k, m of R = aa − bb on the family of #159 have
ρ³ k ∧ dk = −64F_∞³η⁻⁴ + O(η⁻⁶ ln η) and ρ³ m ∧ dm = 64F_∞η⁻⁴ + O(η⁻⁶ ln η) (normalization of #162), nonzero for every F_∞ ≠ 0 and every
C (*checked symbolically* through η⁻¹³; for actual solutions *conditional* on #168 Theorem B for F′, F″, F‴, with *numerical evidence*)."
In §10, "Not tested at all: closure on the conical family" becomes "closure on the conical family: decided at large |x/ρ| by #172;
not tested for the part of a solution at small |x/ρ|". In §12, delete "closure on the conical family" from the list of what is not classified.

**`conical_limit.md`**. §6, item (c) "closure (ω) on this family" is decided: add "*Update from #172:* (c) closure fails for η > η₀ on every
member (`conical_closure.md`)." In §8, the sentence for `two_scalars.md` "what closure says is not decided" becomes "closure fails
for η > η₀ on every member with a limit (#172)".

**`two_scalars.md`**, the "Not covered" bullet on shifts: replace "so localization in x is not excluded; whether a global bubble exists, and what
closure says, is not decided." with "so localization in x is not excluded; closure fails on η > η₀ of every member
([`conical_closure.md`](conical_closure.md), #172, *checked symbolically*, *conditional* on #168 Theorem B for the derivatives); whether
a global bubble exists is not decided (#167: none found)."
