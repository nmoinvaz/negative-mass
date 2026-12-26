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

## Results

**Ruled on 2026-12-25, after the stop on control K3.** K3 stays failed on `blo_D5_k3` and `bqlo_D5_k3`; the cause is in
the design (Causes). R1 is not met as declared, with the k = 3 brackets. R5 is met by the summed form, the acceptance
check; the per-cell form is the contrast. No bar changed. All verdicts are *numerical evidence*. Every number is in
[constraint_flux_output.txt](constraint_flux_output.txt). From this directory:

    I226=../../../negative-mass-raw/I226-rpi5 RAW=../../../negative-mass-raw/I257-rpi5/runs
    python3 constraint_flux.py analyze --i226=$I226 --raw=$RAW    # exit 1
    python3 constraint_flux.py causes --i226=$I226 --raw=$RAW

### Verdicts

| id | verdict | numbers |
|---|---|---|
| K0 to K4, before the runs | pass | each control mutation fired |
| K0 over the runs | pass | 38 of 45 runs per D have a record of #226, none differs |
| K3 over the runs | **FAIL** at D = 5 | `blo_D5_k3`, `bqlo_D5_k3` have excised nodes |
| R1 | **NOT MET** | passes on S ∓ at D = 5 only (table below) |
| R2 | met | noise a = 256, k = 2: summed ×2.90 against C ×56.9 (D = 5), ×16.8 against ×113 (D = 6) |
| R3 | met | planted 1e-7: summed ×11.6 (D = 5), ×55.9 (D = 6) |
| R4 | met | quotient 0.0016 (D = 5), 0.0005 (D = 6) |
| R5, summed (acceptance) | met | p = 3.42 (D = 5), 3.33 (D = 6) |
| R5, per cell (contrast) | **NOT MET** | p = 3.58 (D = 5), 3.72 (D = 6), band (4, 5] |

### Summed maximum per halving (R1, band [3.364, 4.757])

Ratios for k = 0→1, 1→2, 2→3. Bracket hi has no binary128 run.

| slab | D = 5, float64 | D = 5, binary128 | D = 6, float64 | D = 6, binary128 |
|---|---|---|---|---|
| static | 4.02, 4.01, 4.01 | 4.02, 4.01, 4.01 | 4.02, 4.01, 4.01 | 4.02, 4.01, 4.01 |
| S − | 4.03, 4.01, 4.01 | 4.03, 4.01, 4.01 | 8.26, 4.84, 4.01 | 8.27, 4.84, 4.01 |
| S + | 4.03, 4.01, 4.01 | 4.03, 4.01, 4.01 | 8.26, 4.84, 4.01 | 8.27, 4.84, 4.01 |
| bracket lo | 6.81, 4.01, excised | 6.81, 4.01, excised | 14.25, 9.30, 2.65 | 14.24, 9.92, 6.18 |
| bracket hi | 6.81, 4.01, 2.85 | | 14.24, 9.26, 2.21 | |

Post hoc, without the k = 3 brackets, each bracket row keeps its first two ratios: 6.81, 4.01 at D = 5; 14.25, 9.30
(lo) and 14.24, 9.26 (hi) at D = 6, all in float64. R1 is still not met.

For comparison, max \|C\| on S − in float64 gives 3.96, 3.36, 0.59 (D = 5) and 4.07, 1.93, 0.39 (D = 6).

The per-cell maximum falls by 2.01, 2.01, 2.00 on every slab without excised nodes (the last halving of D = 6 bracket lo
in float64 gives 1.98): it is first order.

### Roundoff

rms of float64 − binary128 over the lattice, S −:

| D | form | k = 1 | k = 2 | k = 3 |
|---|---|---|---|---|
| 5 | summed | 2.8e-10 | 9.5e-10 | 2.0e-09 |
| 5 | per cell | 2.7e-08 | 1.6e-07 | 9.6e-07 |
| 6 | summed | 1.7e-09 | 2.6e-09 | 1.0e-08 |
| 6 | per cell | 1.9e-07 | 1.1e-06 | 8.1e-06 |

The per-cell maximum does not show this noise, nor the planted violation (×1.000): its first-order truncation is
larger than both.

### Causes (looked at after the verdicts; they change none of them)

- **K3 is a fault of the design.** At k = 3 the bracket is #226's bisection pair, 1.8e-10 wide at D = 5, against #40's
  1e-14 at k ≤ 2. #226 did not run these two slabs. Its D = 5 lo member collapses at t = 13.32, inside T_c = 16; binary128
  excises too. At D = 6 the lo member collapses at t = 11.75, inside T_c = 12, with no node excised by then.
- **R1 above the band is truncation.** Below t = 3.5 every time bin of the S − and bracket slabs falls by 3.99 to 4.07.
  The excess appears later, at coarse h, where the maximum sits far from the throat (|x| of 3.6 to 10.5), and binary128
  has it too. Its source term is not identified.
- **R1 below the band** (bracket, D = 6, k = 2→3) is roundoff on the lo member: 7.9e-07 in float64 against 3.2e-07 in
  binary128. For the two hi members (2.85, 2.21) it is inferred from lo, not measured.
- **R5 per cell.** The design said every form is second order. That is wrong per cell on the two ray edge lines. There
  the derivative in M changes from one-sided to centred between the two nodes of a cell, their h² errors differ, and the
  cell divides the difference by h (*proved*, by hand). Measured, post hoc: T falls by 2.00 per halving on all nodes and
  on the edge lines alone. With them dropped it falls by 4.04, 4.00 (D = 5) and 4.63, 4.05 (D = 6), and p = 4.57, 4.68,
  inside the band. The criterion stands as declared.

### Mutations of the verdicts

| mutation | result | as declared |
|---|---|---|
| `flux_sign` | every summed ratio 1.000, R1 fails | yes |
| `mass_exponent` | every summed ratio 1.000 to 1.001, R1 fails | yes |
| `q_exp` | R4 quotient 0.76 (D = 5), 0.77 (D = 6), fails | yes |
| `no_pert` | R3 factor 1.000, fails | yes |
| `scale_lift` | R2 fails | yes |
| `swap_forms` | fails on the summed form only | **no** |

`swap_forms` was declared to fail on both forms. The measured per-cell p (3.58, 3.72) lies inside the summed band, so the
swapped per-cell check passes.

### Cost

One process at nice 10, about 160 MB.

| step | time |
|---|---|
| controls | 16 min |
| plant | 26 min |
| pilot (`bqlo_D6_k3`) | 81 min |
| 95 runs | 7 h 39 min |

## Recommended tasks

1. *Bracket slabs with T_c declared before each event.* What: lo and hi at D = 5, 6, all four h, in float64 and
   binary128, with T_c and the rule that sets it written down before any run. Why: at k = 3 the lo member collapses at
   t = 13.32 (D = 5) and 11.75 (D = 6), inside T_c, and hi has no binary128 run. Acceptance: no excised or non-finite
   node in any run; every halving of the summed maximum within [3.364, 4.757] in float64. Cost: under 8 h on one core
   (the bracket jobs here took 4.48 h, 3.21 h of it binary128). Depends on: this note.
2. *The far-field truncation term of the summed residual.* What: derive the leading truncation terms from the scheme and
   compare them with the measured residual at the nodes of its maximum for t > 3.5. Why: R1's excess above the band is
   truncation whose source is not identified. Acceptance: the derived terms give the residual at the maximum within 10 %
   at k = 0 and 1 on S - at D = 6, after a planted term of known size is recovered; otherwise it fails. Depends on: this
   note.

## Coordinator's review (#257)

Read: the design (before the runs of record), the stop on K3 and the ruling of 2026-12-25 (issue comment 8069793653), the
results and the diff. The files are those the task names, plus a pointer line in `constraint_plateau.md`.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, `nice -n 10`), into raw `I257-rpi5/mac_review`
(`run_review.sh` there), on the stored runs: `analyze`, exit 1, its output equal line for line to the analyze section of
`constraint_flux_output.txt` (blank lines aside); `analyze --mutate=flux_sign`, exit 1, the record's R1 lines. No run was
repeated.

Remarks.
- The acceptance check is R5 in the summed (ray-integrated) form, as approved before the runs: met (p = 3.42, 3.33). The
  per-cell form is the contrast and misses its band, because the two ray edge lines are first order.
- R1 is not met as declared. Without the k = 3 brackets the values are printed beside it, post hoc, and change no verdict.
- K3 failed on two bracket runs whose lo member collapses inside T_c; the cause is in the design. Bracket slabs with T_c
  declared first are recommended task 1.
- `swap_forms` fired on the summed form only, not on both as declared, because the measured per-cell p lies inside the
  summed band. Reported, not changed.

Status: *numerical evidence*. The flux form removes the 1/h² roundoff of the per-cell constraint (R2, R3). Its roundoff
over truncation grows as h^(−p) with p = 3.42 and 3.33 at D = 5 and 6, inside [3.0, 4.0] (predicted 3.5), against 3.58
and 3.72 per cell, where 4.5 was predicted (R5).
