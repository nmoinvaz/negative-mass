# The null constraint in its flux form (#257)

## Design (fixed before the runs of record)

#226 ([constraint_plateau.md](constraint_plateau.md)) showed that #40's constraint maximum stops falling because the
second difference in C₊₊ carries roundoff. Its recommended task 1 asks for a diagnostic without it, built on the
Misner-Sharp mass and its flux.

### Why not one difference per cell

The issue's brief asked for "first differences of M along each null direction against the flux, per cell". That wording
was wrong. M = r^(n−1)(1 + 2 eᶠ r₊ r₋)/2 holds r₊, so the difference of M between neighbouring nodes holds a second
difference of r. The exact statement, for any r, f, φ (no field equation used), is

    ∂₊M + (rⁿ/n) eᶠ r₋ Σ ε φ₊² = r^(n−1) eᶠ (r₋ C₊₊ + r₊ E),    E = r₊₋ + (n−1)(r₊ r₋ + e⁻ᶠ/2)/r,

and the same with + and − exchanged (*proved*, by hand; *checked symbolically*: `python3 constraint_flux.py symbolic`,
and `--mutate=sym_flux` fails). E = 0 is the evolution equation of r. On a solution the residual of one cell is
therefore the constraint itself times r^(n−1) eᶠ r₋, with its roundoff. The edge check of `dn.edge_flux_residual` is
different: it sums from the ray, and there the second differences cancel between neighbouring cells. The coordinator
agreed on 2026-12-24: the summed form carries the acceptance and the per-cell form is run beside it as a contrast.

### The two residuals

M is `dn.mass_nodes` (node derivatives of `dn.node_derivs`: centred, three-point at the edges). The fluxes are the one
in `dn.edge_flux_residual` and its mirror (`derive.py` C1, C2):

    Φ₊ = −(rⁿ/n) eᶠ r₋ Σ ε φ₊²,    Φ₋ = −(rⁿ/n) eᶠ r₊ Σ ε φ₋².

| name | at node (i, j), x⁺ = i h, x⁻ = j h |
|---|---|
| summed, A | M(i,j) − M(0,j) − trapezoid sum of Φ₊ from x⁺ = 0 |
| summed, B | M(i,j) − M(i,0) − trapezoid sum of Φ₋ from x⁻ = 0 |
| per cell, a | (M(i+1,j) − M(i,j))/h − (Φ₊(i,j) + Φ₊(i+1,j))/2 |
| per cell, b | (M(i,j+1) − M(i,j))/h − (Φ₋(i,j) + Φ₋(i,j+1))/2 |

The slab is #226's, less its last diagonal: nodes with i + j ≤ S_c − 1, S_c = floor(T_c √2/h), so that every derivative
is the same centred one in both engines. A cell counts when both its ends are in. A run's **summed maximum** is the
largest |A|, |B| over the slab, its **per-cell maximum** the largest |a|, |b|. Both are in mass units (per cell: mass per
unit of x), and neither is comparable in size to C.

### Truncation and roundoff (predictions)

Truncation is h² in every form: the scheme and the derivatives are second order. For roundoff the model is #226's: a
rounding d of a node of r is a step in the quadrant above it (the update is N = E + W − S + h²F). A first difference in
x⁺ keeps the steps of the column it straddles, one per row, so it carries about (d/h) √(x⁻/h); a second difference
carries (d/h²) √(x⁻/h). In A the second differences cancel: M(i,j) − M(0,j) holds r₊ at i and at 0 only, and the sum of
Φ₊ holds first differences of φ with weight h. The same holds for B along x⁻.

| residual | what it holds | truncation | roundoff | roundoff / truncation |
|---|---|---|---|---|
| C₊₊, C₋₋ (#226) | second differences | h² | ε h^(−5/2) | ε h^(−9/2) |
| per cell, a and b | second differences | h² | ε h^(−5/2) | ε h^(−9/2) |
| summed, A and B | first differences at two ends | h² | ε h^(−3/2) | ε h^(−7/2) |

The summed form has its own limits. On a solution of the evolution equations A(x⁺, x⁻) = ∫₀^{x⁺} r^(n−1) eᶠ r₋ C₊₊ dx⁺,
so it does not see C₊₊ where r₋ = 0 (the throat of the static solution), lobes of opposite sign can cancel, and it
weights large r.

### Runs

h, D = 5: 0.00707, 0.00354, 0.00177 and the extension 0.000884; D = 6: 0.005, 0.0025, 0.00125 and 0.000625
(k = 0, 1, 2, 3).

| set | amplitude | T_c at D = 5, 6 | X at D = 5, 6 | float64 | binary128 |
|---|---|---|---|---|---|
| static (reference) | no pulse | 4, 4 | 6, 6 | k = 0..3 | k = 0..3 |
| S −, S + | p*ₕ − 1e-8, p*ₕ + 1e-8 | 10, 8 | 15, 12 | k = 0..3 | k = 0..3 |
| bracket lo | #40's amplitude; at k = 3 #226's bisection bracket (#40 has none) | 16, 12 | 18, 15 | k = 0..3 | k = 0..3 |
| bracket hi | the same | 16, 12 | 18, 15 | k = 0..3 | none |

- **Noise:** #226's uniform relative noise a·2⁻⁵² on every node (seed 1), S −, a = 1, 16, 256 at k = 0, 2 and a = 256
  at k = 3.
- **Planted violation:** #226's `ray_pert`, r → r (1 + δ g) on both rays, δ = 1e-7, g = exp(−((x − 5)/0.5)²), on S − at
  k = 2 (and k = 3, a measurement). On the + ray f = 0, so the violation is ΔC₊₊ = δ (r g″ + 2 r′ g′). Since
  ∂₋(r^(n−1) C₊₊) = 0 on solutions, the identity gives the extra part of A before the run:
  P_A(x⁺, x⁻) = ∫₀^{x⁺} eᶠ r₋ Q dx⁺, Q = r^(n−1) ΔC₊₊ taken on the ray, eᶠ r₋ from the perturbed run. The same for B.
- **Lattice:** A, B, a, b (and P) are also stored at the nodes whose x⁺ and x⁻ are multiples of 16 h(k = 0), which every
  h of a D shares, for the two criteria that compare runs node by node.

### Acceptance

| id | criterion | pass |
|---|---|---|
| R1 (issue) | summed maximum, float64, S −, S +, bracket lo and hi, D = 5, 6 | every ratio of a halving (k = 0→1, 1→2, 2→3) in #39's band [3.364, 4.757] |
| R2 (issue) | noise a = 256, S −, k = 2 | the summed maximum rises by a smaller factor than the maximum of C in the same pair of runs (#226: ×113 at D = 6, ×57 at D = 5) |
| R3 (issue) | planted 1e-7 is seen, S −, k = 2 | the summed maximum rises by more than ×1.4 (upper end of #226's scatter band D1) |
| R4 | the rise is the planted violation | on the lattice, max \|A_pert − A_clean − P_A\| ≤ 0.05 max \|P_A\|, and the same for B |
| R5 | roundoff over truncation, S −, k = 1, 2, 3 | with N = rms over the lattice of (float64 − binary128) and T = rms of binary128, p = log₂[(N/T)₃/(N/T)₁]/2 is in [3.0, 4.0] for the summed form (predicted 3.5) and in (4.0, 5.0] per cell (predicted 4.5) |

The per-cell ratios, noise factor and response to the planted violation are reported with no pass requirement. The
static set is a reference.

### Controls (a control that fails stops the work)

| id | control | mutation that must fire it |
|---|---|---|
| K0 | same code path: each run's maxima of C₊₊, C₋₋ equal #226's stored record of the same job, difference 0 | `hook_writes`: the capture changes r by 1e-12 in what the engine keeps |
| K1 | A on an edge x⁻ = const and B on an edge x⁺ = const against `dn.edge_flux_residual` on a stored grid (A through the transposed grid), coarse h, ≤ 1e-12 of the edge's mass change | `left_rule`: left-rectangle sum in place of the trapezoid |
| K2 | the row engine and the float64 diagonal engine give the same A, B, a, b over a whole coarse slab, ≤ 1e-12 relative | `diag_shift`: the diagonal engine takes Φ from the neighbouring node |
| K3 | no excised node in any slab | `rcut`: excision below r = 1.5 |
| K4 | the identity above | `sym_flux`: the sign of the flux flipped |

### Mutations of the verdicts, with the effect expected

| mutation | change | expected |
|---|---|---|
| `flux_sign` (`dn`'s) | Φ → −Φ | the residual is twice the flux sum plus h²: every summed ratio 1.00 ± 0.05, R1 fails |
| `mass_exponent` (`dn`'s) | M with rⁿ | the residual is ∫(r₊ M + (r − 1) Φ₊) dx⁺ plus h²: summed ratios 1.00 ± 0.05, R1 fails |
| `q_exp` | Q with rⁿ | P grows by r at x = 5 (3.5 to 4.5): R4's quotient is 1 − 1/r, 0.7 to 0.8, fails |
| `no_pert` | δ = 0 | R3's factor is 1.00, fails |
| `scale_lift` | the noisy summed maximum × 1000 | R2 fails |
| `swap_forms` | each R5 band applied to the other form | p differs by about 1 between the forms, R5 fails |

`flux_sign` and `mass_exponent` are rerun (S −, k = 0, 1, 2); the other four act on the stored runs.

### Code path and order of work

`constraint_flux.py` imports `constraint_plateau.py` and `dn.py`, both unchanged. It drives #226's `stream` and
`stream_diag` and reads their fields by wrapping the kernel they call: `dn.row_step` in float64, `dn.cell_np` in the
diagonal sweep, whose E and W arguments are the finished previous diagonal, noise included.

Controls first. Then the plant (S −, k = 2: clean, planted, binary128). Then the pilot, D = 6, bracket lo, k = 3,
binary128, with `timeout 14400`. Then the runs, one process at nice 10. The guess from #226's costs is about 6 h on one
core; if the pilot projects past 24 h, a reduced plan is posted first.
