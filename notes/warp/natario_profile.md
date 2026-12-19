# Natário's drive: the shift profile that minimises E₋/v

December 2026, issue [#90](https://github.com/nmoinvaz/negative-mass/issues/90), after #66 ([natario.md](natario.md)).
Script [`natario_profile.py`](natario_profile.py), its stdout [`natario_profile_output.txt`](natario_profile_output.txt),
run from the repository root as `python notes/warp/natario_profile.py` (and `--controls` for the mutations). It loads
[`natario.py`](natario.py) unmodified, without running it, for `tanh_profile`, `fields_nat`, `volume_integrals` and the
reference numbers. This file is the design. It was committed before any run of record; the results section is added after.

Status words: **proved** (by hand), **checked symbolically**, **certified** (computer-assisted, code named),
**conditional**, **conjecture**, **numerical evidence**.

## Question

#66 found E₋ = O(v) with coefficient ½∫|J| dV, for one profile family (tanh, σR = 8 and others). The question is which
monotone profile n(r), n = ½ for r ≤ R₁ and 0 for r ≥ R₂, makes the coefficient smallest at fixed R₁ < R₂, with
R = (R₁ + R₂)/2 = 1. The result is a number per width and the shape that attains it.

## The functional

X = v[2n e_x + n′(r e_x − x r̂)] and J = −∇²X/16π. Write g = n′. Per unit v, with u = cosθ,

    |J|/v = (1/16πr) sqrt(4w²u² + q²(1 − u²)),   w = 4g + r g′,   q = (r w)′ = 4g + 6r g′ + r² g″.

Put a = 2w = 8g + 2r g′ and b = q. Then

    L(g) := lim_{v→0} E₋/v = ½∫|J| dV / v = (1/16) ∫ r A(a, b) dr,    A(a, b) = ∫₋₁¹ sqrt(a²u² + b²(1 − u²)) du.

A is a norm in (a, b), and (a, b) are linear in g, so **L is convex in g** (**proved**; the reduction is also checked
against natario.py's ½∫|J|, control R below). Closed form, for a, b > 0: A = a + (b²/c) asinh(c/b) with c = √(a² − b²)
when a > b, and A = a + (b²/c) asin(c/b) with c = √(b² − a²) when a < b. A(a, 0) = a, A(0, b) = (π/2) b.

Constraints on g: g ≤ 0 (monotone n), g(R₁) = g(R₂) = 0 (n′ continuous), ∫g dr = −½ (n drops by ½). With n ∈ C², n″
= g′ is continuous and n‴ = g″ may jump.

**Sandwich** (**proved**). With E_Eul the Eulerian energy, E₋ = ½∫|J| + ½|E_Eul| + ½∫(|μ| − |J|)₊ so

    |E_Eul|/(2v) ≤ E₋/v − L ≤ |E_Eul|/v.

The first inequality is an equality only if (|μ| − |J|)₊ = 0. The reported E₋ at v = 0.001 and 0.01 is checked against this
band. E_Eul is O(v²), so the band is O(v) wide in E₋/v.

## The class, and why L is an upper bound on the infimum

A minimising sequence in C² has g″ → a measure: the thin-wall problem min ∫|n‴| = 8 for drop ½ over width 1 is not
attained in C² (its minimiser is a triangle g with a kink). The class is therefore closed in BV: g continuous, g′ of
bounded variation. For a vector measure the cost of a jump in g′ of size m at radius x is the recession function of the
integrand, (1/16) x (π/2)(x² m) = (π/32) x³ |m| (Goffman–Serrin relaxation of a convex 1-homogeneous functional). The
jumps from 0 at R₁ and R₂ are charged the same way. The infimum over C² equals the infimum over this closure by ramp
smoothing of each jump; I derived this by hand and it has no independent review. What the code computes is a minimum over
a finite-dimensional subset of the closure, so it is an **upper bound on the infimum** over the C² class, and
**numerical evidence** for the infimum as the subset grows. The script also builds an actual C² profile from each
solution (below) and runs it through natario.py, which makes the upper bound concrete.

Not used, with reasons found in pilots: C¹ quadratic B-splines for g (convergence O(1/K), dense LP) and C⁰ piecewise
linear g (the sum of knot norms overcounts smooth curvature, so it converges to the wrong value: 3.80 against an analytic
2.4167 on a smooth test profile).

## Discretisation

g is continuous and piecewise quadratic on a mesh x₀ = R₁ < … < x_K = R₂, with nodal values gᵢ and cell midpoint values
mᵢ as unknowns (g₀ = g_K = 0). Slope jumps at knots are allowed and cost (π/32) xₖ³ |jumpₖ|, including the end jumps. The
objective is the quadrature of (1/16) r A(a, b) over Gauss–Legendre nodes in each cell (q = 8 per cell) plus the jump
costs, with A in closed form.

Monotonicity: gᵢ ≤ 0 and the Bernstein mid coefficient 2mᵢ − (gᵢ + gᵢ₊₁)/2 ≤ 0 in every cell. This is sufficient, not
necessary (a quadratic can be ≤ 0 with a positive Bernstein coefficient only if it touches zero inside; the sufficient
set misses those). Under bisection of a cell the de Casteljau coefficients of a non-positive quadratic stay non-positive,
so the feasible sets are nested for nested meshes and the minimum cannot rise with N.

Mesh: x_i = R₁ (R₂/R₁)^{i/N}, plus the points R₁ + h₁/2ʲ and R₂ − h₂/2ʲ for j = 1 … 6 + log₂(N/8), where h₁ and h₂ are
the end cells of the N = 8 geometric mesh (one more grading level per doubling of N). The mesh for 2N contains the mesh for
N, which the script checks by comparing knots. A first version measured the grading from the end cells of each N's own
mesh; the unmutated nested check caught that the meshes were then not nested, and the definition above replaced it. The
graded ends matter: at Δ = 1.8, K = 32 the minimum is 0.08742 with no grading and 0.08476 with p = 6 (0.08475434 at p = 16).

Solver: the convex program is an LP with tangent cuts of A. Variables are the unknowns, an epigraph variable per jump
(≥ |jump|) and per quadrature node (≥ A). Initial cuts are four sign quadrants × 6 angles per node; each round adds the
cut at the LP point at every node where A exceeds the epigraph variable by 10⁻¹⁰ relative. The LP value is a lower
bound on the discrete minimum (a relaxation) **up to HiGHS's feasibility tolerance**: it is the solver's value, not a
certified bound. A evaluated exactly at the LP point plus the jump costs is an upper bound up to the same tolerance on the
monotone rows. The bracket closes to (UB − LB)/UB < 10⁻⁶; it is a convergence test of the cut loop, with status
*numerical evidence*. Where 0.5 < |a|/|b| < 2 the norm and its gradient use 96-point Gauss–Legendre in u (error below
10⁻¹⁵ there); elsewhere the closed form.

Two numerical choices made after the design was committed, both found by runs that failed the bracket check.
(1) The program is homogeneous of degree 1 in (g, jump variables, epigraph variables), so the equality ∫g = −½ is solved
as ∫g = −½P with P = 10³ and the solution divided by P. Without it HiGHS's absolute feasibility tolerance (10⁻⁷ per row,
summed over the nodes) left a floor of 2.5 to 5 × 10⁻⁵ on (UB − LB)/UB at Δ = 1.8 (L ≈ 0.09), and the 60-round budget ended
with the gap unchanged from round 8; with P = 10³ the same case closes to 4.6 × 10⁻⁷ in 6 rounds. The planted cases (target
mode) keep P = 1. (2) Each node's epigraph variable is scaled by the node weight, and the solve falls back from HiGHS
simplex to interior point to dual simplex without presolve; at Δ = 0.05 the unscaled rows (1/h² up to 2.8 × 10¹²) gave
status 15 (unknown). Neither changes a pass threshold.

## The reported profile

From the optimum, **Ramped** builds a C² profile: each interior knot's slope jump becomes a linear ramp of g′ over
[xₖ − e, xₖ + e], e = ρ × (smaller neighbouring cell), ρ = 1/16. That ramp keeps g unchanged outside it. At R₁, g′ rises
linearly from 0 over [R₁, R₁ + 2e₀]; at R₂ it falls linearly to 0 over [R₂ − w, R₂] with w = 2ρ × (last cell). The two end
ramps leave g(R₂) off by a small amount ε, and a hat added to g′ inside the cell with the lowest midpoint value (area −ε,
so g is unchanged elsewhere except for a shift of size ε after that cell) restores g(R₂) = 0 exactly. (The version
committed first solved the width of the right ramp so that g(R₂) = 0. It failed at Δ = 1.8, N = 256, where the optimum has
almost no kink at R₂ and the width needed was 0.31, about 10³ times the last cell. A second version made both end ramps
area-neutral with an overshoot; that doubles the total variation of g′ at the ends, and L was 49 % high at Δ = 0.05.)
The pass thresholds are unchanged. The profile is scaled so that n(R₁) = ½ exactly (scale factor reported, within 3·10⁻⁴ of 1 in the pilots).
n, n′, n″ are continuous and n‴ is piecewise constant, as the task requires. This profile's L is computed from the same
formula, and its E₋ at v = 0.001 and 0.01 comes from natario.py's `fields_nat`, `volume_integrals` and `minus_density`
with the radial nodes replaced by Gauss nodes on each ramp piece (a patch of `AB.radial_nodes` in this process; the file
is not edited).
The nodes are 32 per ramp piece for E₋ and 64 for L. In the table the sandwich is evaluated with ½∫|J|/v from the same
nodes as E₋; a first version used L from another rule and showed a 12 % violation of the lower bound at Δ = 1.8, which was
the difference between the rules (L at 8, 16, 32, 64 nodes per piece: 0.0831064, 0.0831080, 0.0831101, 0.0831103).

## Widths

Table abscissa: Δ = R₂ − R₁ with R = 1, so R₁ = 1 − Δ/2. Seven widths from thick to thin: 1.8, 1.2, 0.8, 0.4, 0.2, 0.1,
0.05.

"Width" of a profile for the tanh comparison has to mean the same thing for both families, and tanh has no compact
support, so Δ itself cannot be used. Primary: **Δ_w = √(12 var)** where var is the variance of the probability density
−n′ (normalised, r ≥ 0), which equals the wall width for a uniform density. Secondary: **Δ_s = ½/max|n′|** (the width
of the uniform wall with the same peak slope). For each optimum the tanh σ is found by root-finding on each definition,
and L_tanh is evaluated at that σ with the same formula. The table reports the ratio L_opt/L_tanh at both widths.

Thin-wall hand estimates, to be compared with the table (**proved** as 1-D problems, **numerical evidence** for the
limit): min ∫|n‴| = 8 for drop ½ over width 1, with dual certificate the Chebyshev polynomial 8s² − 8s + 1, so
L_min → (π/4) R³/Δ². The tanh thin wall gives (π/(24√3)) σ² with Δ_w = π/σ. The triangle g has Δ_w = Δ/√2, so at equal
Δ_w the ratio is π/8 ÷ π³/(24√3) = 0.527.

## Controls (on the same code path as the optimiser) and pass criteria

Thresholds below were fixed from pilots (disclosed in the next section) and are not changed after a run of record. Each
check has a `--mutate=` that must make it fail; `--controls` runs all of them as subprocesses, and fails if any named
check does not fail.

| id | check | pass | mutation |
|---|---|---|---|
| anchor | tanh σR = 8, E₋/v at v = 0.001 and 0.01 through `volume_integrals` = natario_output.txt (5.13859, 5.15338) | rel 1e-5 | `jweight` (\|J\| → 1.01 \|J\| in the fields) |
| reduce | L from (a, b, A) for the tanh profile = natario.py's ½∫\|J\|/v | rel 1e-5 | `bterm` (drop r²g″ from b) |
| sandwich | E₋/v − L within \|E_Eul\|/(2v) … \|E_Eul\|/v | 1e-6 slack | `lweight` (L × 1.01) |
| A | A and both partials against 25-digit mpmath quadrature at 60 random (a, b), ratios 1e-6 … 1e6 | rel 1e-10 | `closed_form` (wrong branch) |
| TV | planted: min total variation of g′ = 8 for drop ½ over width 1, K = 16, 32, 64 (even) and 15, 31 (odd) | even 1e-8; odd excess ≤ 1.5/K² | `wrongdrop` (drop 0.55), `endvalues` (end values free), `nojump` (no jump cost) |
| pinned | planted: with ∫ₓ₀^½ g = 0 pinned and a knot at ½, the monotone minimum is exactly 32 (24 without the monotone constraint) | 1e-8 | `nomono` |
| target | planted: for a g* in the space, min ∫ r A(a − a*, b − b*) with the same constraints returns g* | objective < 1e-6 L(g*), max\|g − g*\|/max\|g*\| < 1e-4 | `endpin` (g(R₁) = g(R₂) = −0.02 forced) |
| thin | L Δ²/((π/4) R³) within 1 % of 1 at Δ = 0.02 and closer to 1 than at Δ = 0.1 | 1e-2 | `bterm`, `nojump` |
| bracket | (UB − LB)/UB | < 1e-6 | `cutsign`, `loose_gap` |
| nested | each coarse mesh's knots are fine-mesh knots, and L(2N) ≤ L(N) | 1e-6 slack | `nonnested` |
| ends | optimum has g(R₁) = g(R₂) = 0 | exact | `endpin` |
| ramp | L of the ramped C² profile within 1e-3 of the LP value, at Δ = 0.4 and 0.1 | 1e-3 | `ramp_avg` (ramp replaced by the mean slope) |
| C² | ramped profile: n(R₁) = ½, g(R₂) = 0, max g ≤ 0, n continuous | 1e-9 | `ramp_area` |

Notes. `--controls` requires, for each mutation, the checks listed in `MUT_EXPECT` to fail: `jweight` anchor, reduce,
sandwich; `lweight` reduce, sandwich; `bterm` reduce, thin; `nomono` pinned; `endvalues` TV; `endpin` ends, target;
`wrongdrop` TV; `nojump` TV, thin; `cutsign` and `loose_gap` bracket; `nonnested` nested; `ramp_area` C²; `ramp_avg` ramp;
`closed_form` A. The `target` check shares the space and the A code with the optimiser, so it tests the solver (cut loop,
equality constraint, monotone rows) and not the functional. The functional is tested by anchor, reduce, sandwich, A and thin, which
do not share the LP. `nojump` and `bterm` are caught by thin because the optimum at small Δ is all jump (93 % of L at
Δ = 0.1 in the pilots). Under any mutation the cut loop stops at 30 s and each HiGHS call at 60 s, so a mutated run cannot hang (`nojump`, which
removes the jump costs, otherwise runs for many minutes). `endvalues` alone leaves g(R₁) = g(R₂) = 0 at the optimum, so it
fails TV and not ends; `endpin` is the mutation that fails ends.

A control that fails on real data stops the work. No threshold is loosened after a run.

## Pilots, not of record (scratchpad runs with earlier versions of the code)

| case | result |
|---|---|
| P2 geometric mesh, Δ = 1.8, N = 8, 16, 32, 64, 128 | L = 0.10365, 0.09074, 0.08416, 0.08133, 0.08020 |
| P2 uniform mesh, Δ = 1.8, K = 8 … 128 | 0.10088, 0.08977, 0.08476, 0.08236, 0.08078 |
| Δ = 0.4, N = 8, 16 (p = 6, q = 8) | 5.18873, 5.18079 |
| Δ = 0.1, N = 8, 16 | 80.2497, 80.2239 |
| planted TV, K = 16, 32, 64 / 15, 31 | 8 to 1e-15 / excess 1.5e-3, 3.5e-4 |
| thin ratio L Δ²/(π/4), Δ = 0.1, 0.02 (N = 16) | 1.02144, 1.00468 |
| ramp, ρ = 1/16, relative to LP: Δ = 0.4 / 0.1 | 4.4e-5 / 2.2e-4 (without end grading: 1.8e-2 to 3.3e-2) |
| jump share of L at the optimum, Δ = 0.4 / 0.1 | 0.71 / 0.92 |

The ramp check needs the end grading: on a mesh with no grading the first and last cells are large and the ramp is 2 to 3 %
off. The table uses p = 6.

## Convergence plan, and what I expect

The bar (task): the table changes by < 1e-3 relative when the spline nodes double and when the quadrature nodes
double. I apply it as follows, per width.

- **Spline doubling.** N = 16, 32, 64, 128, 256. The bar is on L(N_max)/L(N_max/2) − 1.
- **Quadrature doubling.** At N = 32: q = 8 → 16 per cell, and the 96-point u rule → 192.

Both are reported as measured. From the pilots I expect the thin widths to pass spline doubling and the thick widths
(Δ ≥ 1.2) to **fail** it at N_max = 256: at Δ = 1.8 successive differences fall by only about 0.4 per doubling (0.08133 →
0.08020 is −1.4 % at N = 64 → 128). The cause is structure near small r, where the weights r and r² are small and the
optimum has fine features. If it fails I report the failure, the raw differences and an Aitken Δ² extrapolation of the
last three values labelled **numerical evidence**; the extrapolation is not used to pass the bar.

## What the result will and will not show

It will show the smallest L found in the closure class on a nested sequence of spaces, with a converged bracket
(numerical evidence, see the solver note) on each discrete minimum, an explicit C² profile that attains the reported L to
within the ramp error, and its E₋ at two small v.
It will not show that the infimum over the class is attained, that it equals the table value (an upper bound), or anything
about E₋ at v not small. The first sandwich inequality bounds the difference between E₋/v and L by the Eulerian term, so
at v = 0.001 the quoted E₋/v is L plus a bounded O(v) term; it does not say that the profile minimising L minimises E₋ at
finite v.

## Cost and files

Pilot times for the geometric mesh with 6 end points: N = 32 about 5 s, N = 64 about 18 s, N = 128 about 74 s per width;
N = 256 is expected at about 5 min. One process, `nice -n 10`, `OMP_NUM_THREADS=1`. The raw output goes to
`negative-mass-raw/I90-rpi5/` (jsonl per width, logs). This directory holds only the script, its stdout and this note.

## Results of record (2026-12-19)

Every number below is in `natario_profile_output.txt` (logs and `table.jsonl` in negative-mass-raw `I90-rpi5/runs/`).
Status word for every value of L and every extrapolation: **numerical evidence**; L is an upper bound on the infimum over
C² (the LP minimum over C⁰ piecewise-quadratic g, realised to within the ramp error by the ramped C² profile). Both
runs started at HEAD fdbeaa5. The summary part of the script was added after the launch and only reads the jsonl.

**Controls.** All 86 checks of the table run and the 15 lines of the `--controls` driver pass; none fails. The tanh
anchor gives 5.138587 and 5.153383 against 5.13859 and 5.15338 (relative 5.9·10⁻⁷, 6.2·10⁻⁷). Each of the 14 mutations
fails the checks named for it in `MUT_EXPECT` (fails 1 to 3 named checks), and the unmutated run passes.

**Table.** Δ = R₂ − R₁ with R = 1. L at N = 256. "Spline" is L(256)/L(128) − 1 against the 1·10⁻³ bar, "quad" is the larger
change in L for q 8 → 16 and the 96-point u rule → 192 at N = 32.

| Δ | min L | tanh L at Δ_w | ratio | tanh L at Δ_s | ratio | spline | quad |
|---|---|---|---|---|---|---|---|
| 1.8 | 0.07976364 | 3.4935 | 0.0228 | 8.60107 | 0.0093 | −5.39e-3 **not met** | 9.6e-5 met |
| 1.2 | 0.4717477 | 1.77264 | 0.2661 | 1.74346 | 0.2706 | −5.52e-4 met | 3.6e-6 met |
| 0.8 | 1.24738 | 2.9263 | 0.4263 | 2.25139 | 0.5540 | −1.46e-4 met | 4.8e-7 met |
| 0.4 | 5.17557 | 9.8442 | 0.5257 | 7.29233 | 0.7097 | −2.49e-5 met | 1.0e-7 met |
| 0.2 | 20.37311 | 37.7535 | 0.5396 | 29.2891 | 0.6956 | −8.64e-6 met | 9.2e-9 met |
| 0.1 | 80.21011 | 149.512 | 0.5365 | 118.562 | 0.6765 | −4.95e-6 met | 9.9e-9 met |
| 0.05 | 317.6887 | 596.788 | 0.5323 | 478.327 | 0.6642 | −2.74e-6 met | 1.2e-9 met |

The widths of the minimiser are Δ_w/Δ = 0.268, 0.589, 0.665, 0.699, 0.706, 0.707, 0.707, so "equal width" means a tanh
narrower than Δ for the thick rows. Every LP bracket (UB − LB)/UB is below 9.7·10⁻⁷. The bracket uses HiGHS's own LP
value as the lower bound (not a certified bound).

**Convergence.** Δ = 1.8 does not meet the bar: L at N = 16 … 256 is 0.0904911, 0.0840143, 0.0812904, 0.0801959,
0.0797636, and each doubling removes about 0.4 of the previous change. The Aitken Δ² extrapolation of the last three
values is 3.5·10⁻³ below L(256) (0.07948); that is a statement about the sequence, not an error bar, and is not used to
pass the bar. About N = 1000 would be needed to put the change under 1·10⁻³ at this rate. The Δ = 1.8 row is therefore an
upper bound that may still fall by about 0.4 %. Δ = 1.2 passes the spline bar (−5.5·10⁻⁴) with Aitken −2.2·10⁻⁴, the others pass by one
to four orders of magnitude. Quadrature doubling passes at every width. The ramp check (L of the ramped C² profile within
1·10⁻³ of the LP value, evaluated at N = 256) passes at every width: relative −7.1·10⁻⁵, +4.1·10⁻⁴, +6.9·10⁻⁵,
+1.2·10⁻⁵, +1.4·10⁻⁵, +1.5·10⁻⁵, +1.5·10⁻⁵ from Δ = 1.8 to 0.05.

**Shape.** For Δ ≤ 0.4 the minimiser is a tent: −n′ rises linearly from 0 at R₁ to its apex and falls linearly to 0 at
R₂, with jumps in g′ = n″ at R₁, R₂ and the apex (kinks in n′), so n″ is piecewise constant and n‴ is three point masses;
the ramped C² profile replaces each jump by a short linear ramp. At Δ = 0.05, −n′/max
at t = (r − R₁)/Δ = 0.1, 0.3, 0.5, 0.7, 0.9 is 0.216, 0.630, 0.988, 0.579, 0.187 (a tent gives 0.2, 0.6, 1, 0.6, 0.2).
The apex is at t = ½ − Δ/8 to 1 % for Δ ≤ 0.2 (the column (½ − t)/Δ is 0.1259, 0.1253, 0.1255). The end jumps carry 0.49
of L at Δ = 0.05 (0.43 at 0.4). For Δ ≥ 0.8 the minimiser moves to the inner edge (apex at t = 0.03 for Δ = 1.8,
0.17 for Δ = 1.2, 0.30 for Δ = 0.8) and has almost no kink at R₂ (−10⁻³ at Δ = 1.8): the outer boundary condition is
nearly inactive. There, "equal width" compares profiles at different radii (the minimiser sits at r ≈ 0.16 for Δ = 1.8,
tanh at R = 1), so the two small ratios are not a like-for-like gain.

**Thin-wall scaling.** L Δ²/((π/4) R³) = 1.054, 1.038, 1.021, 1.011 at Δ = 0.4, 0.2, 0.1, 0.05; the local exponent
d ln L/d ln Δ is −1.977, −1.977, −1.986 between those widths, and the excess over 1 divided by Δ is 0.136, 0.188, 0.213,
0.225. So L_min → (π/4) R³/Δ² with a relative correction of about 0.23 Δ/R. The ratio to tanh at equal Δ_w (0.5323 at
Δ = 0.05) approaches the tent value 3√3/π² = 0.5265, because the minimiser has Δ_w/Δ → 1/√2 (0.70729 at Δ = 0.05). The
limit follows from the hand estimate above and is **numerical evidence**; the tent is an upper bound at leading order and
I have no hand lower bound.

**E₋ of the ramped C² profile** (ρ = 1/16, from `fields_nat`, `volume_integrals`, `minus_density`), and the sandwich.

| Δ | L (ramped) | E₋/v at v = 0.001 | E₋/v at v = 0.01 | E₋/v − L at 0.01 | \|E_Eul\|/v at 0.01 |
|---|---|---|---|---|---|
| 1.8 | 0.079758 | 0.07977203 | 0.07989769 | 1.3962e-4 | 2.7925e-4 |
| 1.2 | 0.4719422 | 0.4720391 | 0.4729079 | 9.6531e-4 | 1.9306e-3 |
| 0.8 | 1.247466 | 1.247792 | 1.250718 | 3.2516e-3 | 6.5033e-3 |
| 0.4 | 5.175633 | 5.178143 | 5.200737 | 2.5101e-2 | 5.0131e-2 |
| 0.2 | 20.3734 | 20.39358 | 20.57835 | 0.20494 | 0.40337 |
| 0.1 | 80.21128 | 80.37522 | 82.0534 | 1.8421 | 3.2674 |
| 0.05 | 317.6934 | 319.0568 | 336.9355 | 19.242 | 26.372 |

E₋/v − L lies between |E_Eul|/(2v) and |E_Eul|/v at every width and both v (checked). The finite-v excess is large for the thin
walls (+6 % at v = 0.01, Δ = 0.05), which is why L, the v → 0 limit, is the quantity minimised.

**What it shows.** At the seven widths, an explicit C² profile whose L is within the ramp error of the LP value, and the
convergence of that value in N (met for Δ ≤ 1.2, not for 1.8). It does not show that the LP value is the infimum over C²,
that the tent is the thin-wall minimiser (no hand lower bound), or anything about E₋ minimisation at finite v.

**Discrepancies and cosmetics.**
- Δ = 1.8: spline doubling bar not met (above).
- The design expected the ramp check to be the weakest at Δ = 1.8. It is Δ = 1.2 (+4.1·10⁻⁴); both pass.
- In the table checks the sandwich lines still carry the label "(tanh sigma R = 8)" from the anchor control; the values are the
  optimum's.
- The first end-ramp construction failed at Δ = 1.8 (above); the pilots with the old code are not of record.

**Cost.** Table run 38 min of LP and profile time (Δ = 1.8: 548 s, 1.2: 352 s, 0.8: 339 s, 0.4: 320 s, 0.2: 257 s, 0.1: 260 s,
0.05: 217 s), wall about 38 min; the `--controls` driver took 5 min. One process each, `nice -n 10`, `OMP_NUM_THREADS=1`.

## Coordinator's review (#90)

- Branch `wip/i90-natario-profile` (2c592b2 … 0400d35), raw `I90-rpi5` (9aa81bd7b). Nine commits with the normal
  identity, writing only the three new files. The design (2c592b2, 10:55) precedes the runs of record, which started at
  fdbeaa5 (11:52). Its edits at 11:52 change the LP scaling, the end ramps and the sandwich nodes, and no pass
  threshold. The pilots before the design are listed as not of record.
- The nine commit titles do not follow the project's commit style (`natario_profile: Capitalized …`). Five exceed 72
  characters and two lack the issue number. They were pushed, and the raw README and graphs cite fdbeaa5, 7670a0c and
  128f186, so they were merged unchanged rather than rewritten. The raw folder was committed once, at the end, not
  before the run as AGENTS.md asks. The pass criteria were fixed in the design commit first.
- Rerun on the Mac (Apple M5, the repository venv, `OMP_NUM_THREADS=1`, `nice -n 10`):
  - `python notes/warp/natario_profile.py --part=controls` exits 0 in 3 s. 20 of its 23 check lines equal the Pi's
    in raw `runs/table_all.txt`. The other three differ only in roundoff-level residuals (about 1e-16 and 1e-14).
  - `--part=controls --mutate=jweight` exits 1 with the anchor at both v, the sandwich and the A-form check failing,
    the four failures `--controls` recorded.
  - `--part=table --widths=0.05 --nmax=256` exits 0 in 46 s. L at N = 16 … 256 and L_ramped agree with the Pi's
    `runs/table.jsonl` to 3e-12 relative, and E₋/v at v = 0.001 and 0.01 to 2e-11 and 1.5e-10.
- The table's LP values are upper bounds on the C² infimum only through the ramp argument of "The class", which has
  no independent review. The bounds that need no argument are the ramped C² profiles' L, at most 4.1e-4 above.
- Δ = 1.8 misses the spline-doubling bar (−5.4·10⁻³), as reported. Above Δ = 0.8 the minimiser moves to the inner
  edge, so its ratio to the tanh family is not a like-for-like comparison. The thin-wall limit (π/4)R³/Δ² and the ratio
  3√3/π² are *numerical evidence*, with no hand bound.
- The sandwich check lines in `--part=all` carry the anchor's label "(tanh sigma R = 8)" while reporting the optimum's
  values; the label is wrong, not the check.
