# Theorem E's constants k, k′, k″ by interval arithmetic (#418)

Task 4 of #180's recommendations. `conical_params.md` §5 proves Theorem E (injectivity of (G₀, ζ₀) ↦ (F_∞, c)) with
constants k, k′, k″ that it only asserts finite. `conical_params_constants.py` encloses them by interval arithmetic
and checks the proof's contraction Ξ ≤ εΞ with them. Output of record: `conical_params_constants_output.txt`; raw logs
in `negative-mass-raw/I418-mac/` (README first, then `logs/`). Nothing in `conical_params.md` is changed; proposed text
is in §8.

Status words: *certified* (interval or exact arithmetic, the trusted code named), *conditional* (the assumed facts of §3
named), *numerical evidence* (sampled).

## 1. Result

| item | value | status |
|---|---|---|
| k_ζ(g_hi) = sup \|f_ζ\|/(\|ζ\| + σ) over \|ζ\| ≤ 1/2, u ≤ 1/500, g ≤ g_hi | ≤ 16 + 1.01 g_hi for every g_hi ≥ 0; enclosures at four g_hi in §4 | *certified* on the box |
| k_g = sup \|f_g\|/σ over the same box, all g | ≤ 237/50 = 4.74, enclosure [4.51805414, 4.7339151] | *certified* on the box |
| k₁, k′ = k_ζ(1 + k₁), k″ = 2 g_hi k_g | per case in §5 | *proved* (by hand) from Theorem A, §3; independently re-derived (#488) |
| ε(t) = k′σ(2t + 3)/4 + k″σ²/16 ≤ 1/2 | on t ≥ ln η₁, η₁ per case in §5 | *certified* given the declared k_ζ, k_g, k₁; *conditional* as a proof of Theorem E |

The enclosures are tight: the certified upper bound U is within 1.05 of a rigorous point lower bound L of the same
supremum (k_ζ at four g_hi: 1.036–1.049; k_g: 1.0478), and the independent mpmath sample equals L to 8 digits.

## 2. What the code proves, and what it does not

`conical_params_constants.py` proves, in fixed-point interval arithmetic on Python integers (100 bits, outward rounding;
the trusted code is the class `IV`, tested by `iv_fuzz`):

1. For every (ζ, θ, u) in |ζ| ≤ 1/2, θ ∈ [0, 1], u ∈ [0, 1/500] (σ = θu, b = (1 − θ)u, g = (1 − θ)/θ, y = 4 + ζ,
   ω = 2/y), the cubic Φ(ε; σ, b, ω) = 0 has exactly one root with |ε| ≤ 77/25 (ε = e/u). Proof: a parametric
   interval Newton step N(X) ⊂ X on X = [−77/25, 77/25] for each cell of a subdivision (existence and uniqueness),
   for all cells of the final subdivision. The cell enclosure of ε gives enclosures of D = ye − e_ω − 2σy
   (so f_ζ = −ζ + D) and of e_b (so f_g = σ(y²/2)e_b) by implicit differentiation.
2. The supremum of |f_ζ|/(|ζ| + σ) over the box with g ≤ g_hi is ≤ U (per tabulated g_hi), and
   sup_g [|f_ζ|/(|ζ| + σ) − B(s − 1)] ≤ U_aff < A = 16 with s = 1/θ = 1 + g and B = 101/100, so
   k_ζ(g_hi) ≤ 16 + 1.01 g_hi for every g_hi ≥ 0. The supremum of (y²/2)|e_b| over the box is ≤ U_g < 237/50.
3. With the declared k_ζ, k_g and the hand-derived k₁, in exact rationals and `mpmath.iv` logarithm bounds:
   ε(η₁) ≤ 1/2 < ε(η₁ − 1), ε decreasing, and the box conditions σ₀(1 + F_∞²) ≤ 1/1000 and ū ≤ 1/500, for the
   eight (F_∞, C, η_R) of §6 of `conical_params.md`.

Each lower bound L is a rigorous enclosure's lower end at a point of the box, from the same code path. Best-first
branch and bound with no pruning: U is the largest cell bound over all leaves, so it bounds the supremum.

It does not prove Theorem E, Theorem A, Lemma 2, the derivation of k₁, k′, k″ from Theorem A, or anything beyond the box.
`class_numeric` and `class_fz` are *numerical evidence* (36 RK4 integrations of (1) at η₀ = 45 and 381); they test
|z| ≤ k₁(1 + t), (8) and |f_ζ| ≤ k_ζ(|ζ| + σ) along trajectories and cannot fail a certified bound.

## 3. Assumed facts (not proved by the code)

1. Theorem A (a)–(e) of `conical_attraction.md`: y ∈ [7/2, 9/2] (|ζ| ≤ 0.451), u ≤ ū, |z| ≤ 1.14η₀²(|ζ₀| + 50ūτ), and G
   increasing to G_∞ = F_∞ (so G ≤ F_∞ along both solutions).
2. Lemma 2: the huge root has |e| ≤ u(51/25 + (181/50)/y) ≤ (538/175)u < (77/25)u for y ≥ 7/2, so the unique root in
   [−77/25, 77/25]u of item 1 above is the huge one.
3. P's coefficients and the identity Φ = 4a²P(−x), and formula (1) (f = −ζ²/2 + y²e/2 − σy², ζ′ = −2ζ + f, (ln G)′ = σy),
   as printed. The script is built from the text and imports neither `conical_params.py` nor `conical_attraction.py`.
4. Theorem E's proof up to (8), including the mean value step on the segment between the two solutions (convex in
   (ζ, g) inside the box), and the derivations
   - |z| ≤ k₁(1 + t) with k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū), ū = e^{9σ₀/2}σ₀(1 + g_hi), g_hi = F_∞²;
   - k′ = k_ζ(1 + k₁), since |Z_z| ≤ kσ(1 + |z|) ≤ kσ(1 + k₁)(1 + t) for t ≥ 0;
   - k″ = 2g_hi k_g, since |g₁ − g₂| ≤ 2g_hi|λ| (§7).
5. The η_R table of `conical_params.md` §6 (eight triples typed in the script).
6. The box contains the class: Theorem A gives |ζ| ≤ 0.451 and u ≤ 1.0046e-3 for η₀ ≥ η_R; the script checks
   σ₀(1 + F_∞²) ≤ 1/1000 and ū ≤ 1/500 per case.

Shared with the mpmath checks: P's coefficients and the definition of f (item 3). They do not share the interval
machinery or Newton.

## 4. Enclosures

Run of record `main_20261129T085313.log`. L, U: rigorous point lower bound and certified upper bound; "sampled" is the
independent mpmath maximum over corners and 100 random points.

| constant | declared bound | enclosure [L, U] | sampled maximum | cells | what the code proves |
|---|---|---|---|---|---|
| k_ζ(g) − 1.01 g, all g | A = 16 | [15.001996, 15.752082] | – | 198815 | sup_g [ratio − B g] ≤ 15.752082 ≤ 16 |
| k_ζ(g_hi = 0.001) | 16.00101 | [15.00299, 15.542312] | 15.00299 | 7 | sup \|f_ζ\|/(\|ζ\| + σ), g ≤ 0.001 |
| k_ζ(g_hi = 1) | 17.01 | [16, 16.782238] | 16 | 123 | same, g ≤ 1 |
| k_ζ(g_hi = 100) | 117 | [115.19447, 120.8813] | 115.19447 | 55 | same, g ≤ 100 |
| k_ζ(g_hi = 16384) | 16563.84 | [16431.828, 17164.84] | 16431.828 | 59 | same, g ≤ 16384 |
| k_g | 4.74 | [4.5180541, 4.7339151] | 4.5180541 | 27 | sup (y²/2)\|e_b\| = sup \|f_g\|/σ, all g |

The per-g enclosures are not the bound used: the affine line is. At g_hi = 100 and 16384 the per-g U exceeds the declared
affine value (120.88 > 117; 17164.84 > 16563.84) because U is within 1.05 of L while the line sits about 1 % above L.
The line is certified by the affine run (first row), which bounds ratio − 1.01 g over all g at once.

## 5. The contraction

ε(t) = k′σ(2t + 3)/4 + k″σ²/16 with σ = e^{−2t}, from ∫_t^∞ σ(1 + s)ds = σ(2t + 3)/4 and |λ| ≤ σ²Ξ/4 (checked against
`mpmath.quad`, relative difference 1.9e-30). ε decreases for t > −1: d/dt[σ(2t + 3)] = −4σ(t + 1) and σ² decreases. η₁
is the least integer ≥ η₀ with ε(ln η₁) ≤ 1/2. Then Ξ ≤ εΞ ≤ Ξ/2 gives Ξ = 0 on t ≥ ln η₁. ln η₁ is bounded above by
`mpmath.iv`.

| F_∞ | C | η_R | g_hi | k_ζ | k₁ | k′ | k″ | ε(η_R) | η₁ | ε(η₁) | η₁/η_R |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.001 | 0 | 32 | 1e-6 | 16 | 65.351 | 1061.6 | 9.48e-6 | 2.574 | 79 | 0.4992 | 2.47 |
| 0.5 | −100 | 56 | 0.25 | 16.253 | 177.85 | 2906.8 | 2.37 | 2.561 | 137 | 0.4971 | 2.45 |
| 1 | 0 | 45 | 1 | 17.01 | 120.07 | 2059.4 | 9.48 | 2.698 | 114 | 0.4941 | 2.53 |
| 3 | 0 | 101 | 9 | 25.09 | 570.25 | 14333 | 85.32 | 4.296 | 323 | 0.4999 | 3.20 |
| 12 | 0 | 381 | 144 | 161.44 | 8265.3 | 1.3345e6 | 1365.1 | 34.21 | 3596 | 0.4999 | 9.44 |
| 128 | 0 | 4048 | 16384 | 16564 | 9.3395e5 | 1.547e10 | 1.5532e5 | 4629 | 474767 | 0.5 | 117.3 |
| 0.1 | −1e5 | 4173 | 0.01 | 16.01 | 5.3157e5 | 8.5105e6 | 0.0948 | 2.404 | 9526 | 0.5 | 2.28 |
| 0.001 | −1e8 | 1319640 | 1e-6 | 16 | 3.2884e10 | 5.2614e11 | 9.48e-6 | 2.356 | 2936833 | 0.5 | 2.23 |

(Values printed to the digits shown; exact rationals in the log. k_ζ is the declared 16 + 1.01 g_hi.) The interval of t
on which ε ≤ 1/2 is [ln η₁, ∞) in every case. `conical_params_constants_eps.svg` plots ε(η) per case.

η₁ lies above η_R in all eight cases, by a factor 2.2–117. This does not weaken Theorem E: both solutions agree on
[η₁, ∞), hence have the same state at η₁, and ODE uniqueness (the last step of the proof) carries the agreement down to
η₀. It does show where the explicit proof is expensive: k₁ ∝ η₀² gives ε(η_R) ≈ k_ζ·1.14·max(…)(2 ln η_R + 3)/4, which is
2.4–4629 here, so the contraction never holds at η_R. η₁/η_R is 2.2–3.2 where k_ζ ≤ 25 and 9.4–117 for g_hi ≥ 144: at
large F_∞ the factor 1.01 g_hi in k_ζ drives η₁.

## 6. Checks, bars, mutations

All 30 checks of the run of record pass (exit 0) and all 12 mutations fire (controls exit 0). Bars and the mutation
for each check were written in the raw README before the run of record; the table there is canonical.

| mutation | fires | | mutation | fires |
|---|---|---|---|---|
| `iv-nearest` | `iv_fuzz` | | `halve-kz` | `kzeta_affine`, `kzeta_g*`, `class_fz`, `contraction_pin` |
| `phi-sign` | `symbolic`, `mp_root` | | `halve-kg` | `kg`, `class_numeric` |
| `deriv-sign` | `mp_deriv` | | `halve-k1` | `contraction_pin`, `class_numeric` |
| `newton-nocheck` | `planted_noroot` | | `eps-t1` | `eps_quad`, `contraction_pin` |
| `newton-midderiv` | `planted_root` | | `eps-drop2` | `eps_quad` |
| `newton-nozero` | `planted_double` | | `bnb-drop` | `planted_ratio_*`, `planted_affine_*` |

The acceptance criterion "a constant halved fails the contraction or the enclosure" is met by `halve-kz` (the
enclosure checks fail at A = 8 < 15.752 and at all four g_hi) and `halve-kg` (`kg` fails: 2.37 < 4.518). `halve-k1`
fails the contraction pin (η₁ moves by far more than 2 %) and `class_numeric` (|z|/(k₁(1 + t)) reaches 1.754 in the
development run; the controls log prints check names only).

Planted truth, run through the same `bnb`, `cell_eval`, `newton`, `ObjRatio`, `ObjKg` before f_ζ and f_g: two models with
a closed-form root (Φ linear and Φ(1 + ε)); sup ratio 15 + g_hi at four g_hi (U/L ≤ 1.0487), affine sup 15
(U = 15.7497, about 46000 cells), k_g sup 4.5 (U 4.6286, 4.6609); six planted roots inside (widest 5.5e-30);
a root outside the box and a double root both give no enclosure.

Independent checks: `mp_root` (150 points, `mpmath.polyroots`, no start value) and `mp_deriv` (120 points,
`mpmath.diff`) agree with the enclosures to 1.7e-29 and 1.5e-29; `symbolic` (sympy, 24 exact points) to 3.9e-29.

## 7. Disagreements and disclosures

1. **The compact set.** §5 says the constants hold on |ζ| ≤ 1, σ ≤ 1/1000. The script uses |ζ| ≤ 1/2 and u = σ(1 + g) ≤
   1/500, the box of Theorem A (y ∈ [7/2, 9/2], u ≤ ū). The constants are for that box. Lemma 2's start box needs y ≥ 7/2,
   so ζ ∈ [−1, −1/2) is not covered; the statement as printed is not what is computed.
2. **The factor e^{|λ|}.** (8) has |g₁ − g₂| ≤ 2g_hi|λ|·e^{|λ|}. With G_i ≤ F_∞ along both solutions (Theorem A), the
   mean value theorem for e^{2 ln G} gives |g₁ − g₂| ≤ 2F_∞²|λ| without it. k″ uses the latter. The proof is unchanged
   otherwise.
3. **η₁ ≫ η_R** (§5).
4. **k₁ ∝ η₀².** k′/k_ζ = 1 + k₁, and k₁ = 1.14η₀² max(…) is the only constant that grows with η₀. At F_∞ = 0.001, η_R
   = 32 a k₁ of order 1 would give ε(η_R) ≈ 16(1 + k₁)·σ(2 ln η_R + 3)/4 ≈ 0.04(1 + k₁) (hand estimate, not computed);
   Theorem A (c)'s z-bound, not k_ζ, is what pushes η₁ above η_R at small g_hi.
5. **Development-phase changes** (all before the run of record; the raw README lists them): `k_g` was declared 5 and
   became 237/50 after the development run (the bar decl ≤ 1.05 L was kept); the per-g check first required
   U ≤ declared, which fails at g_hi 100 and 16384, and became L ≤ declared, S ≤ declared, S ≤ U, with the affine run
   certifying the bound; `class_fz` was added because `class_numeric` alone did not fire under `halve-kz` ((8) is
   dominated by the k″ term at the sampled pairs); `newton-nozero` was added for `planted_double`; the η₁ pin
   `ETA1_DECL` was set from the development run, so `contraction_pin` guards against a change of constants and does not
   certify. FACTOR, FACTOR_MP, FACTOR_AFF kept their first values.
6. **Sampled values are not bounds.** `class_numeric` (max ratios 0.8772 for |z|, 0.8429 for (8)) and `class_fz`
   (0.9856) are *numerical evidence*. The 0.9856 is close to 1: |f_ζ| along trajectories reaches 98.6 % of
   k_ζ(|ζ| + σ), as expected since k_ζ is a supremum over the box and the trajectories are inside it.

## 8. Proposed text for `conical_params.md` (not applied)

§5, replacing "(mean value theorem; |g₁ − g₂| ≤ 2g_hi|λ|^{1}·e^{|λ|})" and the compact set sentence:

> Hence, on the box |ζ| ≤ 1/2, u = σ(1 + g) ≤ 1/500 (Theorem A (a), (d)), there are constants … |g₁ − g₂| ≤ 2g_hi|λ|,
> since G_i ≤ F_∞ along both solutions.

§5, replacing "The constants k, k′, k″ are *not explicit* … none is made.":

> The constants are explicit (#418, `conical_params_constants.py`). On the box: k_ζ(g_hi) ≤ 16 + 1.01 g_hi, k_g ≤ 4.74
> (*certified*, interval arithmetic); k₁ = 1.14η₀² max((1/4)/(1 + ln η₀), 50ū), k′ = k_ζ(1 + k₁), k″ = 2g_hi k_g with
> g_hi = F_∞² (*conditional* on Theorem A (c)). Then ε(t) ≤ 1/2 for t ≥ ln η₁, with η₁ = 79, 137, 114, 323, 3596,
> 474767, 9526, 2936833 for the eight cases of §6; ODE uniqueness extends the agreement down to η₀.

§10, one row in the table of what the code proves:

> | `conical_params_constants.py` | enclosures of k_ζ, k_g on the box; ε(η₁) ≤ 1/2 for the eight cases | **certified** (fixed-point interval arithmetic) given the declared constants; `class_numeric`, `class_fz` **numerical evidence** |

§10, replacing assumed item 5:

> 5. In Theorem E, the derivation of k₁, k′, k″ from Theorem A (c) and the proof up to (8) (hand); k_ζ and k_g are
>    enclosed by `conical_params_constants.py`.

§10, "Shared machinery": add "`conical_params_constants.py` shares only P's coefficients, formula (1) and the η_R table
with `conical_params.py` (as printed text); its interval arithmetic and Newton are its own."

## 9. Reproduce

From `notes/warp`, with `~/Source/negative-mass/.venv/bin/python` (Python 3.14, mpmath 1.3.0, sympy 1.14.0):

    bash conical_params_constants_run.sh <log dir>          # the run of record: full checks and --controls, detached
    python -I conical_params_constants.py                    # all 30 checks, about 2 min
    python -I conical_params_constants.py --controls         # nominal, then each of the 12 mutations
    python -I conical_params_constants.py --mutate=halve-kz --only=kzeta_aff,kzeta,contraction,class_numeric
    python -I conical_params_constants_graph.py <main log> conical_params_constants_eps.svg
