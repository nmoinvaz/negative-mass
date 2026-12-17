# η₁ of #349 lies inside the series radius R of #375 on every member tested (numerical evidence)

December 2026, issue [#427](https://github.com/nmoinvaz/negative-mass/issues/427). Script [`eta1_radius427.py`](eta1_radius427.py), its stdout
[`eta1_radius427_output.txt`](eta1_radius427_output.txt). It continues [`conical_closure_eta0.md`](conical_closure_eta0.md) (#349, the leading
terms of O± and the punctured neighborhood 0 < |η| < η₁) and [`conical_series_radius.md`](conical_series_radius.md) (#375, the radius R of the
series through F(0) = 1 and of the even solution).

Status words as in AGENTS.md. The coefficients below are exact rationals (*checked symbolically* where they equal #349's printed values).
Every η₁ and every radius is **numerical evidence**: a root of a truncated series, with the spread over truncation and over Padé order stated.
That the series are actual solutions on |η| < R is #375's **numerical evidence**, not proved.

## Answer

η₁ is smaller than R for all eight members, by a factor of 1.6 to 3.8 (η₁ / R between 0.265 and 0.608), with the margin μ = 1/2 declared
before the runs: η₁ is the smallest |η|, over O₊, O₋ and both signs of η, at which |O − lead| = |lead|/2, where lead is the leading term
that #349 prints. The interval (η₁, R) is not empty for any member, and the leading terms do not dominate there.

| member | R of #375 [lo, hi] | R, 80 terms | η₁ (μ = 1/2) | set by | η₁ / R | η₁ / R_lo | η₁ / min R(O±) |
|---|---|---|---|---|---|---|---|
| even | 0.9259 [0.9188, 0.9318] | 0.9188 | 0.5629 | O₋, η > 0 | 0.608 | 0.613 | 0.620 |
| g = 1/10 | 0.3711 [0.3701, 0.3761] | 0.3689 | 0.0982 | O₋, η > 0 | 0.265 | 0.265 | 0.269 |
| g = 1/4 | 0.9325 [0.9223, 0.9428] | 0.9244 | 0.3148 | O₋, η > 0 | 0.338 | 0.341 | 0.347 |
| g = 1/2 | 1.0017 [0.9908, 1.0155] | 0.9897 | 0.4692 | O₊, η < 0 | 0.468 | 0.474 | 0.487 |
| g = 3/4 | 0.6872 [0.6852, 0.6968] | 0.6827 | 0.3079 | O₊, η < 0 | 0.448 | 0.449 | 0.460 |
| g = 1 | 0.5245 [0.5235, 0.5320] | 0.5176 | 0.2300 | O₊, η < 0 | 0.438 | 0.439 | 0.447 |
| g = 2 | 0.2523 [0.2520, 0.2531] | 0.2523 | 0.1000 | O₋, η < 0 | 0.396 | 0.397 | 0.398 |
| g = 4 | 0.1253 [0.1253, 0.1253] | 0.1253 | 0.0482 | O₋, η < 0 | 0.385 | 0.385 | 0.385 |

The members are F(0) = 1 with F′(0) = g, and the even solution F = 1 + 2/5 η² − …; η₁ for the even solution is a value of |η| (O± are even
in η there). F(0) = −1 and F′(0) < 0 members have the same η₁ up to η → −η: `mirror` finds O±(F(0) = −1, g) = −O±(F(0) = 1, −g) exactly
through η²⁷ at g = 1/2 and 2. Each η₁ is located by the polynomial of the computed O± series (76 to 78 terms, tail gauge ≤ 1e-23 at η₁) and by
Padé [n/n], n = 24 … 34; the two agree to 1e-3 and the Padé half-range is below 1e-12 on all eight binding crossings. At η₁ itself the
coordinate route (#349's `coord_O`: explicit covectors, numerical derivatives, no E and no B) gives |O/lead − 1| = 1/2 to 1e-17 or better.

The margin matters, so the same quantity at three margins (the smallest crossing over O± and both signs; "none" means |O − lead| < μ |lead|
on the whole interval below the cap 0.95 min(R, R(O±))):

| member | μ = 1/10 | μ = 1/2 | μ = 9/10 |
|---|---|---|---|
| even | 0.2147 | 0.5629 | none |
| g = 1/10 | 0.0247 | 0.0982 | 0.1483 |
| g = 1/4 | 0.0772 | 0.3148 | 0.4951 |
| g = 1/2 | 0.2258 | 0.4692 | 0.5724 |
| g = 3/4 | 0.1253 | 0.3079 | 0.3763 |
| g = 1 | 0.0719 | 0.2300 | 0.2812 |
| g = 2 | 0.0291 | 0.1000 | 0.1372 |
| g = 4 | 0.0139 | 0.0482 | 0.0664 |

At μ = 9/10 the crossing is still below R on every member where it exists (largest 0.5724 against R = 1.0017). The conclusion η₁ < R does not
depend on the margin chosen between 1/10 and 9/10.

What lies between η₁ and R. Closure needs O₊ = O₋ = 0 at the same η. On the interval below the cap, the minimum over η of
max(|O₊/lead|, |O₋/lead|) is 0.83 to 1.0 on the seven family members and 0.39 on the even solution (at the end of the interval); see the
last block of the output. So on (−cap, cap) one of O₊, O₋ stays at least about 40 % of its leading term away from zero. O₊ changes sign on the negative side for g = 3/4, 1, 2, 4 and O₋ also for g = 1, 2, 4 (first zeros 0.593 (O₊);
0.438 (O₊), 0.474 (O₋); 0.215, 0.233; 0.107, 0.116), at different η: O₊ at 0.83 to 0.86 of R, O₋ at 0.90 to 0.93 of R for g = 1, 2, 4. Only the members' O± series are used; whether the null pair stays real there is not tested
(see "Not tested").

Two observations that disagree with, or sharpen, #375, reported and not corrected:

- R of #375 (60 coefficients) is 0.6 % to 1.3 % above the Padé estimate from 80 coefficients on the L2 members (even 0.9259 → 0.9188,
  g = 1/2 1.0017 → 0.9897, g = 1 0.5245 → 0.5176). For g = 1 and g = 1/2 the 80-term value lies below #375's stated range
  [lo, hi]. The estimators of #375 are used here unchanged; this is their own drift with the number of terms. It does not change the
  comparison: the largest η₁ / R is 0.608 on the 60-term values and 0.613 on the 80-term values.
- The O± series themselves have a radius 0.2 % to 2.5 % below F's (R(O±) column of the output: g = 1 0.5149 and 0.5148 against 0.5245;
  even 0.9086 and 0.9090 against 0.9259). Whether this is the same singularity seen with a different weight, or a nearer one that F does not
  have (a zero of w² or of h), is not decided here. η₁ / min R(O±) is at most 0.620.

## 1. What is computed, and what is reused

For a member, #375's exact engine gives F = Σ aₖ ηᵏ to η⁸⁰ (η¹⁶⁰ for the even solution) in `fractions.Fraction`. #349's `core` is run on it with
Fraction coefficients: the own-Ricci hats, `cc.pair` and `cc.EB` of #172, on its series class `Ts`, with the first unknown exponent tracked.
O₊ = 2h(E + wB) and O₋ = 2h(E − wB), w the square root of w² with the sign of its leading coefficient f/g (5/2 for the even solution), so
that O₊ is the covector regular at η = 0, as in #349. The results are Laurent series known through η⁷⁷ (η¹⁵⁷).

With n₀ the leading exponent, q(x) = O(η) / (c₀ η^{n₀}) = 1 + q₁ x + …, x = η (x = η² for the even solution). Then

    η₁(μ, O, ±) = the smallest t > 0 with |q(±t) − 1| = μ        (the rest is μ times the leading term)

by the polynomial of all computed q_k (and of q cut 10 lower), and by the diagonal Padé approximants [n/n], n = 24 … 34, each scanned on a
400-point grid on (0, 0.95 min(R, R(O₊), R(O₋))] and bisected. Also computed: the first real zero of q, the all-directions crossing
Σ|q_k| tᵏ = μ (the rest below μ on the whole disc |x| ≤ t, which cannot exceed the real-axis crossing), and the joint minimum above.

Reused unchanged:

- from `conical_closure_eta0.py` (#349): `Ts`, `core`, `rat`, `explicit_u_poly`, `exact_SP`, `laurent_rational`, `PLANT_A`. Its module constant
  `CAPREL` (40, the relative precision given to an inverse or square root) is set to 1000 for the members and 70 for the planted shift. With
  40 the O± would be known to about η³⁸.
- from `conical_closure.py` (#172) through #349: `hats`, `pair`, `EB`, `coord_O`.
- from `conical_series_radius.py` (#375): `get_series`, `n_terms`, `solve_series`, `member_schedule`, `nser`, `ds_estimates`, `pade_estimate`,
  `verdict`, `to_eta`, `poch_series`, `pair_series`, `TOL`. The same estimators are run on the first 61 coefficients (the radius R of #375), on all
  81 (R, 80 terms) and on the q_k of each O (R(O±)).

New code: the Fraction-coefficient wrapper of `core`, the dominance scan, the Padé evaluator, the majorant, the joint minimum, the checks.

## 2. Planted truth, through the same functions

`planted` runs the dominance scan and #375's radius estimators on functions whose radius and crossings are known without a series:

| planted | known | result |
|---|---|---|
| (a) q = (1 − x/ρ)^(−1/2), ρ = 3/5 | radius 0.6; crossings at μ = 1/10: 0.104132231405 (x > 0), 0.140740740741 (x < 0); at μ = 1/2: 1/3 (x > 0), none below 0.95ρ (x < 0, it is at 3ρ) | radius 0.6 (L1); polynomial and Padé equal the closed form to 12 digits |
| (b) q = Re (1 − x e^{iθ})^(−3/2), θ = atan(12/5) | radius 1; four crossings 0.4173, 0.6897, 0.1385, 0.6197 | radius 0.99882 (L2); all four to 11 digits |
| (c) S = 4hE and P = 4h²(E² − w²B²) of #349's degree-8 shift through `core` with Fraction coefficients | exact Laurent coefficients to η⁵⁶; nearest pole 0.35607 of the exact rational function (the factored denominator); crossings of the closed form | coefficients equal; S radius 0.35606 (L1), P 0.35478 (verdict COLLAPSED, within 0.4 %); four crossings per function (two margins, two signs) to 1e-9 |

The criteria were written in the README of the raw folder before the run of record. Case (c) is where the pipeline is exercised the way the
members are: `core`, `cc.pair`, `cc.EB`, the square-free rational S, then dominance and radius. It is not a solution of N = 0, so it only tests
the machinery.

## 3. Checks and controls

Seven checks, all pass in the run of record (`eta1_radius427_output.txt`, exit 0, 580 s with the controls; the checks 214 s on 4 processes).
Nine controls, each exits 1 with its target checks failing and no others.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `reuse` | #375's estimators on the regenerated series give #375's printed R_η, lo, hi to 1e-4 | `pade-scale` | Padé fed c_k 2^k (also fails `planted`) |
| `taylor` | N = 0 exactly through η⁷⁹ (even: η¹²⁰) on the regenerated series | `taylor-coef` | a₁₀ + 1/1000 |
| `printed` | the first two coefficients of O₊, O₋ equal #349's printed values exactly, all 8 members | `lead-coef` | expects −g²/2 for O₊'s η² |
| `planted` | the three planted cases above | `core-dr`, `dom-lead`, `dom-side`, `pade-scale` | +ηf′ for ∂_ρ; the whole q as the rest; positive side scanned at −t; Padé scaled |
| `eta1` | binding crossing: tail gauge ≤ 1e-4, polynomial = Padé to 1e-3, truncations to 1e-6, Padé spread; majorant ≤ real; joint minimum polynomial = Padé | `poly-drop` | the 30th coefficient lost |
| `coord_near` | O± at ±η₁/2 and |O/lead − 1| = 1/2 at η₁ by the coordinate route | `coord-u` | k_t = α − βu |
| `mirror` | O±(−1, g) = −O±(1, −g) | `mirror-sign` | expects + |

Development before the declaration: the declared failing sets come from `dev/` in the raw folder. Two controls (`dom-lead`, `dom-side`) did not
fire at first because the closed-form truth called the same mutated function; the truth was changed to its own comparison and the controls
re-run. The first planted pure pole made #375's Padé matrix singular and was replaced by a branch point. The joint-minimum agreement test was
moved from the cap to 0.8 R_ref after the polynomial and Padé differed near the cap, where the 76-term polynomial's tail (0.95⁷⁶) is not small;
the Padé value up to the cap is reported separately.

What is independent. The coordinate route shares the Taylor polynomial of F (the same 81 coefficients) with the series route, and shares
nothing of `pair`, `EB`, the hats or the Laurent bookkeeping. `taylor` uses #375's `nser`, so it shares N with the engine and with #349; an
independent integration of N = 0 is #349's `taylor_num`. The exact Laurent comparison of case (c) uses sympy's rational functions.

## 4. What the code proves, and what is assumed

Exact: the printed leading coefficients of O± on the eight members (`printed`), N = 0 through the stated order (`taylor`), the planted Laurent
coefficients (`planted`), the mirror relation to η²⁷ (`mirror`). Everything else, every η₁ and every radius, is **numerical evidence**.

The O± series are known through η⁷⁷ (η¹⁵⁷). A crossing is claimed only if it is below 0.95 times the smallest radius estimate (R of #375 and
R(O₊), R(O₋)), where the polynomial's tail gauge |q_M| tᴹ / μ is at most 1e-23 at the binding crossings, and the Padé approximants of orders
24 to 34 agree. Crossings of the non-binding O and sign that are "none" are absent only on that interval.

Assumed: #375's numerical evidence that these series converge on |η| < R and are solutions; #349's definitions of O± and of the covector
regular at η = 0; sympy 1.14 and mpmath as in `setup.md`.

Not tested:

- Whether the null pair stays real (h > 0, S₁₁ < 0, w² > 0) on (η₁, R). #349 shows it at the leading orders only. Without it "closure fails on
  (η₁, R)" is not claimed; what is shown is that the leading terms do not dominate there and that O₊, O₋ have no common zero below the cap.
- Anything beyond the cap, 0.95 of the smallest radius estimate, and the continuation of O± beyond R by integrating N = 0 (the interval
  from R to η₀).
- F′(0) < 0 and F(0) = −1 beyond `mirror` at K = 30 (the symmetry is exact, so η₁ is shared).
- The cause of R(O±) < R, and of the 60 to 80 term drift of R.
- The singularity types of the complex pairs (#375).

## 5. What `conical_closure_eta0.md` and `conical_series_radius.md` should now say

Proposed text, not applied.

**`conical_series_radius.md`**, §5 "Not tested", replace "#349's η₁ against R" by "(#427: η₁ of #349 at the margin 1/2 is 0.27 to 0.61 of R on
every member, [`eta1_radius427.md`](eta1_radius427.md), **numerical evidence**)". Add to the §6 text for `conical_closure_eta0.md` the sentence
"R of #375 drifts 0.6 % to 1.3 % lower between 60 and 80 coefficients on the L2 members (#427)".

**`conical_closure_eta0.md`**, answer table row "closure near 0, F(0) = ±1 families and the even solution", append: "η₁ (leading terms of O±
dominate by the margin 1/2) is 0.0482 … 0.5629, 0.27 to 0.61 of #375's R, on the eight members tested (#427, **numerical evidence**)". In §5
"Not tested", the interval between η₁ and η₀ becomes "the interval from R (not η₁) to η₀ for these members; between η₁ and R the leading terms
do not dominate but O₊ and O₋ do not vanish together (#427)".

## Reproduce

From the repository root, with `~/venv/bin/python`:

    nice -n 10 python3 notes/warp/eta1_radius427.py --build-cache --procs=3      # the 8 series, about 100 to 170 s each, once
    nice -n 10 python3 notes/warp/eta1_radius427.py --procs=4 > notes/warp/eta1_radius427_output.txt   # checks (214 s), then 9 controls (about 6 min)
    python3 notes/warp/eta1_radius427.py --mutate=NAME --only=CHECK --members=1,even    # one control

The series cache directory defaults to `~/out427/raw/I427-negative-mass-sprite2/cache` and is set with `--cache=DIR`; an empty one is filled
inside the run (add about 12 minutes on 4 processes). Times are on a shared Fly sprite (8 cores, 4 used). Raw logs: `I427-negative-mass-sprite2/` of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw).
