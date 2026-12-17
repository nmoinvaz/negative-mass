# The null pair stays real below the cap on #427's members, with one tangential zero on five of them (numerical evidence)

December 2026, issue [#584](https://github.com/nmoinvaz/negative-mass/issues/584). Script [`null_pair584.py`](null_pair584.py), its stdout
[`null_pair584_output.txt`](null_pair584_output.txt). It continues [`eta1_radius427.md`](eta1_radius427.md) (#427, η₁ < R and no common zero of
O₊ and O₋ below the cap), on the series of [`conical_series_radius.md`](conical_series_radius.md) (#375) and the pair of
[`conical_closure_eta0.md`](conical_closure_eta0.md) (#349), and adds [`sigma_sign422.md`](sigma_sign422.md) (#422, Σ ≤ 0 on N = 0).

Status words as in AGENTS.md. Every sign below is **numerical evidence**: a grid of 400 points per side, by two routes, confirmed at every 5th point by a third (an integration of N = 0), below a cap that is
itself a radius estimate. That the series are actual solutions of N = 0 on |η| < R is #375's **numerical evidence**, not proved.

## Answer

On (−cap, cap) minus η = 0, cap = 0.95 min(R, R(O₊), R(O₋)) as in #427 (its last column: the lower ends of #375's spread for R from 61 coefficients and of the Padé spread for R(O±)), every member has h > 0 (F′ ≠ 0), S₁₁ ≤ 0 and w² ≥ 0.
The pair is real on the whole interval. It is strictly real (S₁₁ < 0, w² > 0) except at one point on five members: on η < 0 for F(0) = 1 and
g = 1/2, 3/4, 1, 2, 4, S₁₁ and w² reach 0 together at η_z, the zero of φ₂ = ηF′/F + 2/((η² + 1)(η² + 2)) of #422, with Σ of order 2
there (no sign change). At η_z the pair degenerates (w = 0). On the even solution, on η > 0 of every family member, and on η < 0 for g = 1/10, 1/4,
the signs are strict.

| member | cap | min F′/lead | η > 0: min q(S₁₁), q(w²) | η < 0: min q(S₁₁), q(w²) | η_z | \|η_z\|/cap | min max(\|O₊/lead\|, \|O₋/lead\|) |
|---|---|---|---|---|---|---|---|
| even | 0.8627 | 0.585 | 0.987, 1 | (even in η) | none | | 0.390 |
| g = 1/10 | 0.3464 | 0.657 | 1, 1 | 0.35, 0.811 | none below the cap | | 0.826 |
| g = 1/4 | 0.8601 | 0.769 | 1.01, 1 | 0.0445, 0.0753 | none below the cap | | 0.995 |
| g = 1/2 | 0.9153 | 0.873 | 1.01, 1.01 | 7.8e-7, 5.1e-7 | −0.631947 | 0.690 | 0.964 |
| g = 3/4 | 0.6348 | 0.777 | 1.01, 1.01 | 2.5e-6, 1.2e-6 | −0.433730 | 0.683 | 0.893 |
| g = 1 | 0.4871 | 0.745 | 1.01, 1.01 | 4.9e-8, 2.0e-8 | −0.328773 | 0.675 | 0.868 |
| g = 2 | 0.2381 | 0.724 | 1, 1.01 | 4.4e-8, 1.6e-8 | −0.166095 | 0.698 | 0.850 |
| g = 4 | 0.1186 | 0.718 | 1, 1.01 | 3.6e-7, 1.2e-7 | −0.083262 | 0.702 | 0.846 |

q is the quantity divided by its leading term (q → 1 at η = 0). The F′/lead column is the minimum over both
sides; F′ keeps the sign of g everywhere. The last column is #427's joint minimum, recomputed here: both O± are never small together.

A third route, the integration of N = 0 itself from η = ±0.01 to ±cap (DOP853, #375's integrator; no series beyond the starting state, no Padé), gives F to
1.7e-9 or better against the Padé medians, Σ/scale to 7.7e-8, Σ/scale ≤ 0 at all its points (79 per side at most), and the zero of φ₂ at the same η_z to 1e-13 (relative) on all five members.

What this gives with #427. O₊ and O₋ have no common zero below the cap (joint minimum ≥ 0.39), and the pair is real on (−cap, cap) except at
one isolated point η_z on five members. Closure needs O₊ = O₋ = 0 on an open set where the pair is real, so closure fails on every open subset of
(−cap, cap) for each of the eight members (**numerical evidence**; conditional on the series being solutions, #375). η_z is a single point and
does not change this. #427's statement that the pair's reality was "not tested" is closed for the interval below the cap.

Where #422 applies.

- **Theorem 1** (Σ ≤ 0 at every real point of N = 0 with η ≠ 0, **proved**, reviewed in #581) applies to any real solution, so to the sum of each
  series on |η| < R given #375. It is what makes the near-zero points tangent and not a sign change: Σ cannot go positive between grid points.
  The grid measures max Σ/scale between −7.9e-7 and −1.15e-8 on the five members' η < 0 sides, and ≤ −2.8e-2 on every other side.
- **The equality Proposition** (Σ = 0 at F, F′ ≠ 0 only on Z₁ ∪ Z₂) is the test used: on each side φ₂ has at most one sign change, in the same
  cell by both routes; (|d₁| + |q|)/|F| ≥ 0.697, so Z₁ is not met; F ≥ 0.232. At the zero of φ₂ (a bisection, series and Padé equal to 1e-9) Σ/scale
  is between 2.5e-29 and 4.5e-21 in modulus by Padé (1.7e-18 to 9.2e-15 by the polynomial, which has the larger tail), q(S₁₁) and q(w²) are 1e-19 or smaller, and Σ(η_z(1 ± ε))
  falls by a factor 100 per decade of ε (log₁₀ ratios 2.0, 2.0 on both sides of η_z).
- **Theorem 2** (the classes P, B, A) does not apply: it is for the analytic family F(0) ∉ {0, ±1}, g ≠ 0 and starts from Lemma C there. What is
  observed here has the shape of its class A (a tangential zero at the zero of φ₂ on the side with F(0)F′(0)η < 0, once), on F(0) = 1 with
  g ≥ 1/2. That is an observation on five series, not a theorem for the F(0) = 1 family.

Discrepancies, reported and not corrected:

- The issue says the pair "stays real". It does, in the sense w² ≥ 0 and h > 0; the strict S₁₁ < 0, w² > 0 fails at the single point η_z on five of
  eight members. #422 says S₁₁ = 0 occurs only as a tangential zero, and that is what is found here. The strict form of the question is "no" for those five.
- g = 1/4 on η < 0 has min q(S₁₁) = 0.0445 at the cap, and φ₂ = 0.217 there. The zero of φ₂, if there is one, is beyond the cap. The same may hold
  for g = 1/10 (φ₂ ≥ 0.82 at its cap).
- R(F′) from #375's estimators on the 80 coefficients is 0.9181 (even) and 0.5177 (g = 1), equal to #427's 80-term R of F (0.9188, 0.5176) and below #375's 60-term
  values (0.9259, 0.5245): the drift of #427's first bullet, not a new one. The cap stays below every R of F′, S₁₁ and w² (cap / min R between 0.937 and 0.946).

## 1. What is computed

For each member, #375's exact series of F through η⁸⁰ (η¹⁶⁰ for the even solution) and #349's `core` on it (as #427 runs it) give h, S₁₁, w² and
O± as Laurent series with exact rational coefficients. With ρ = 1, h = η²F′²/2, S₁₁ = Σ/(4h), w² = −Σ/(4h²) and
Σ = F′²η²(2FF″ − F′²η² + 2F′²) − (FF′ + FF″η + 2F′²η)² (#374, #422). Each quantity X = c₀ ηⁿ⁰ q(x), x = η (η² for the even solution), q = 1 + q₁x + …,
q known to about 77 terms (76 to 78).

Grid: t_j = cap · j/400, j = 1 … 400, on each side (one side for the even solution). Two routes, which share the coefficients and nothing else:

- series: the polynomial of all computed q_k.
- Padé: the diagonal approximants [n/n], n = 24 … 34, at 120 digits, the median over n. A sign is the sign of the median; no single n may have the other sign.

A third route, `ode`, integrates N = 0 (F″ the real root of the cubic nearest the series' F″, #375's `OdeSolver`) from η = ±0.01, where it takes the series' F and F′, to ±cap, and reads
Σ, φ₂ and the sign of F′ off the integrated (F, F′, F″) at every 5th grid point from 0.012 on, and the zero of φ₂ on the dense output.

Reused unchanged by import:

- from `eta1_radius427.py` (#427): `get_series`, `obstruction_fraction`, `qlist`, `Pade`, `horner`, `radius_estimate`, `majorant_cross`,
  `printed_expect`, `root_of`, `MEMBERS`, `PADE_DPS`.
- through it from `conical_closure_eta0.py` (#349): `Ts`, `core`, `INF` (and `CAPREL` = 1000 as #427 sets it).
- through it from `conical_series_radius.py` (#375): `get_series`, `nser`, `n_terms`, `OdeSolver`, the Domb–Sykes and Padé estimators.

New code: the closed-form Σ series, the grid and its two routes, the sign detector with bisection, the jets-based Σ, φ₂, Z₁ tests, the refinement at the zero of φ₂,
the planted cases. The series cache is #427's `--build-cache` run into the raw folder (members 69 to 126 s each on 3 processes); the derived pair
series are cached beside it (`derived/`).

Σ of the jets (F, F′, F″) from each route is evaluated pointwise at 60 digits from the 7-monomial form of #422 (`sigma_scaled`), scale = sum of the absolute values of
the monomials. It is compared with 4hS₁₁ from the pair: 3e-16 of the scale for t ≤ cap/2 by the series, ≤ 1.3e-7 by the Padé medians on the whole grid.

## 2. Planted truth, through the same functions

`planted` runs the grid, the sign detector and the bisection on series with a known sign change, written down before the run:

| planted | known | result |
|---|---|---|
| (A) each member's own series of F′, S₁₁, w² times 1 − x/x\*, x\* at 0.6 cap on η > 0 | one sign change, at x\*; none on η < 0 | both routes find it to ≤ 1e-8 (relative) on all eight members, for the three quantities |
| (A) w² times (1 − x/x\*)² + 10⁻⁴ | no sign change | none flagged by either route, all members |
| (A) w² times (1 − x/x\*)² − 10⁻⁴ | two changes at x\*(1 ± 1/100), 4.8 cells apart | both found by both routes, all members |
| (B) polynomial shift F = 1 − 2(η − 2/5) + (η − 2/5)²/2 + (η − 2/5)¹⁴/1000 through `core` (exact F), a window of w² < 0 | the two real roots of the exact Σ (sympy, 30 digits) 0.1707236056, 0.5320424296 | both routes find both to 1e-8; `core`'s S₁₁, w² equal the closed forms over 40+ orders |
| (B) even shift F = 1 + η²/2 + η¹⁴/1000, Σ < 0 | no real root | none flagged |

A window of w² < 0 narrower than one cell (cap/400) is not seen by a grid. The windows above are 4.8 cells wide. For Σ that is excluded by
Theorem 1 where it applies; for F′ nothing excludes a double zero of F′ narrower than a cell except the margin (F′/lead ≥ 0.58 on every grid point, and
Lemma A of #422: F′ = 0 forces ∂N/∂F″ = 0).

## 3. Checks and controls

Nine checks, all pass in the run of record (`null_pair584_output.txt`, exit 0, 184 s on 4 processes with the derived series cached). The bars were declared
in the README of the raw folder before that run (with four amendments, §4). Nine controls, each exits 1 with its target checks
failing; the failing sets declared come from `dev/` in the raw folder (every check, members 1 and even), and the controls of record run only the target checks.

| check | what it tests | control `--mutate=` | the control's change | declared failing set |
|---|---|---|---|---|
| `taylor` | N = 0 exactly through the order of the cached series (#375's `nser`) | `taylor-coef` | a₁₀ + 1/1000 | taylor |
| `printed` | O± leading coefficients equal #349's printed values | `lead-coef` | expects −g²/2 for O₊'s η² | printed |
| `identity` | `core`'s h, S₁₁, w² equal the closed forms of F, F′, F″, exact, 60+ orders | `sigma-coef` | 5/2 F′²η in the second square | identity, planted |
| `routes` | signs of F′, h, S₁₁, w² by series and Padé agree at all 800 points per member; values to 1e-9(1 + \|q\|) for t ≤ cap/2, 1e-3 + 0.05\|q\| overall | `pade-scale` | Padé fed c_k 2^k | routes, real_pair, sigma422, joint, ode, planted |
| `real_pair` | h > 0, S₁₁ < 0, w² > 0 on both routes, near-zero points only at the zero of φ₂ | `expect-flip` | S₁₁ expected positive | real_pair |
| `sigma422` | Σ/scale ≤ 1e-9 on the jets; Z₁, Z₂ tests; order 2 at φ₂ = 0; Σ(jets) = 4hS₁₁ | `samp-sig` | #374's wrong monomial in Σ | sigma422 |
| `joint` | max(\|O₊/lead\|, \|O₋/lead\|) ≥ 0.2 on the grid | `joint-min` | min in place of max | joint |
| `ode` | N = 0 integrated from ±0.01 to ±cap: Σ/scale ≤ 1e-9, F′ keeps its sign, F and Σ/scale equal the Padé medians (1e-6), zero of φ₂ equal to 1e-6 | `ode-coef` | one coefficient of the integrated ODE times 1 + 1e-4 | ode |
| `planted` | §2 | `sign-lead` | the sign read from the leading term only | planted |

`pade-scale` is a mutation of the Padé route, which six checks read (`ode` compares with the Padé medians), so its failing set is six. `samp-sig` is caught by the tie of the jets' Σ to the
pair's 4hS₁₁ (0.2 off), not by the sign test: the wrong Σ is also ≤ 0 there.

What is independent. The series route and the Padé route share the exact coefficients and nothing else. The `ode` route shares N (the cubic) and the series' state at η = ±0.01 and the choice
of the cubic's root nearest the series' F″ (the other real roots of the cubic, where there are any, are 0.24 to 0.87 away in relative terms); it shares nothing of the Padé route, of the coefficients
beyond order 1 of the state, or of `core`. The closed form of Σ shares the formula of #374, which
#581 rederived from a separately computed Ricci tensor (residual 0, [`review_sigma422.md`](review_sigma422.md)); `identity` ties it exactly to `core`'s pair. The signs are
not recomputed from explicit covectors by numerical derivatives (#374's `coord_s` does that for S on other members; not run here).

## 4. What the code proves, and what is assumed

Exact: `identity` (core's h, S₁₁, w² equal the closed forms, and so the series of §1 are the series of the formulas), `taylor`, `printed`, the planted
Laurent equalities of (B). Everything else is **numerical evidence**: every sign on the grid, the cap, the zero of φ₂, the order of the zero.

The text of #422's Theorem 1 is used as a theorem for real points of N = 0; the hand proofs of #422 were reviewed in #581. Theorem 2 is not used.

Assumed: #375's series are solutions on |η| < R (**numerical evidence** there); #349's definitions; the cap of #427; sympy 1.14 and mpmath as in `setup.md`.

Amendments from the scratch runs, kept in the raw folder with the criteria (A4, the `ode` check, was added after a first full run of record and before the final one; that run is in `record_v1/`): the whole-grid comparison of Σ with 4hS₁₁ moved from the series (failed at 1.4e-2 to 2.4e-2 on η > 0 of
g = 1, 2, 4, where the polynomial's tail is not small) to the Padé medians; the first planted shift of degree 2 made every Padé matrix singular and got a degree-14 tail;
`real_pair` first required strict signs and got the near-zero rule after the scratch run showed q(S₁₁) down to 5e-8.

## 5. Not tested

- The interval from the cap to R and beyond (the integration could be continued to the nearest real singularity, #375; not done here). #427's continuation by integrating N = 0 is still open, and the zero of φ₂ of g = 1/10 and 1/4 on η < 0, if any, is
  beyond their caps.
- Whether the tangential zero is an exact zero or a very close pair of simple zeros: Σ ≤ 0 (Theorem 1) excludes a sign change for an actual solution; the order-2
  fall-off and Σ/scale ~ 1e-20 at φ₂ = 0 are what the series give.
- F(0) = −1 and F′(0) < 0 members: Σ and N are invariant under (F, g) → (−F, −g) and (η, g) → (−η, −g) (#422), so the signs carry over; not rerun.
- A signs-from-coordinates check of S₁₁ and w² (explicit covectors, numerical derivatives) on these members.
- What O± and L₁ do at η_z (#422 §6 (4)): the O± series are finite there and the joint minimum is ≥ 0.846 on the five members; S and L₁ are not examined.
- A double zero of F′ narrower than one grid cell; any quantity's own radius smaller than the cap (none found, §1 of the output).

## 6. What `eta1_radius427.md`, `conical_closure_eta0.md` and `sigma_sign422.md` should now say

Proposed text, not applied.

**`eta1_radius427.md`**, §4 "Not tested", first bullet: replace "Whether the null pair stays real (h > 0, S₁₁ < 0, w² > 0) on (η₁, R)" with "(#584, [`null_pair584.md`](null_pair584.md):
on (−cap, cap) h > 0, S₁₁ ≤ 0 and w² ≥ 0 on all eight members, strictly except at one tangential zero on η < 0 for g ≥ 1/2, **numerical evidence**)", and
the "closure fails on (η₁, R)" sentence: "closure fails on every open subset of (−cap, cap) on each member (#584)".

**`conical_closure_eta0.md`**, answer table, the row "closure near 0, F(0) = ±1 families and the even solution": append "closure fails on every open subset of (−cap, cap) of the eight
members tested, where the pair is real except at one tangential zero on five (#584, **numerical evidence**)".

**`sigma_sign422.md`**, §6 "Not covered" (3): add "on the F(0) = 1 members of #427 with g ≥ 1/2 the same structure is found on η < 0: one tangential zero of Σ at the zero of φ₂, order 2
(#584, **numerical evidence**)".

## Reproduce

From the repository root, with `~/venv/bin/python`:

    nice -n 10 python3 notes/warp/eta1_radius427.py --build-cache --procs=3 --cache=DIR      # #427's series, about 12 minutes, once
    nice -n 10 python3 notes/warp/null_pair584.py --no-controls --procs=4 --cache=DIR --derived=DIR2 > notes/warp/null_pair584_output.txt   # the checks, 184 s (cold derived cache: add 116 s)
    nice -n 10 python3 notes/warp/null_pair584.py --controls-only --procs=4 --cache=DIR --derived=DIR2 --logdir=LOGS     # the 9 controls, about 7 minutes, one process each
    python3 notes/warp/null_pair584.py --mutate=NAME --only=CHECK --members=1,even                          # one control

The cache directories default to `~/out584/raw/I584-negative-mass-sprite4/{cache,derived}`. Raw folder: `I584-negative-mass-sprite4/` of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) (README with the criteria, `dev/`, `record/`).
