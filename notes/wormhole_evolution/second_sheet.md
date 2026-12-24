# The second sheet of the Ellis resolvent and |W| < 0.2: a scan for a pole near κ, D = 4 and 5 (#290)

Driver: [second_sheet.py](second_sheet.py) (imports `ellis_spectrum.py` unchanged). Output of record: [second_sheet_output.txt](second_sheet_output.txt) (commands and exit codes under "Commands").
Raw output, with the design written before the runs of record: negative-mass-raw `I290-negative-mass-sprite1` (README, `dev/`, `runs/`, `runs/mut/`). Builds on #272 ([ellis_spectrum.md](ellis_spectrum.md)).
Status words as in AGENTS.md: every number is *numerical evidence* unless marked otherwise; no sentence says a result is new. Units: throat radius a = 1, W a rate per unit proper time.

## Design (written before the runs of record)

Everything in this section was fixed before any run of record. Development runs came first, are listed under "What was seen in development", and set the bars marked (dev).
Status words as in AGENTS.md. No sentence here says a result is new.

### What is computed

For the linear E2 of #272 (`Y'' − pY' + qY = W²Y`, `ellis_spectrum.py` imported unchanged) and each parity, the analytic function

**J(W) = [Y_th′ Y_out − Y_th Y_out′] ρ^{n/2} e^{−Wρ} / (r₀′² r₀ⁿ)** at the matching point l_m, n = D − 2, ρ = l + c₀ (c₀ = lim (r₀ − l): 0 at D = 4, 0.59907 at D = 5),

with Y_th the throat solution (even: Y(0) = 1, odd: Y ∼ l³, #272's Frobenius series) integrated on the real axis to l_m, and Y_out the solution that decays along the ray
l = l_m + s e^{iθ}, normalized to ρ^{n/2} e^{−Wρ} at infinity. The weight r₀′² r₀ⁿ is the exponential of ∫p, so the Wronskian over it does not depend on l_m. The far start is
the exact Bessel form `sqrt(2z/π) e^z K_ν(z)`, z = Wρ, ν = (n − 1)/2 (ν = ½ at D = 4, 1 at D = 5), which has the relative error O(1/(W l³)) from the c/l⁴ tail at D = 4. The zeros of J are the poles of the resolvent.
#272's M(W) equals J times a nonvanishing factor (checked, C1a).

### The sheet, and which rays in which order

The ray needs Re(W e^{iθ}) > 0. #272 used θ ∈ [−1.87, 0] for Im W ≥ 0. Below the negative real axis the same function is continued in W: with φ = arg W taken in (π/2, 3π/2)
(continuous across the axis), θ(W) = clip(π/2 − μ − φ, θ_min, 0), margin μ = 0.3. Tiers, tried in this order, each accepted when the margin left is at least 0.15; if none, again with 0.05:

| tier | l_m | θ_min | nearest singularity of the background, angle seen from l_m (D = 4 / D = 5) |
|---|---|---|---|
| 1 | 2 | −2.4 | −2.678 / −2.850 |
| 2 | 5 | −2.8 | −2.944 / −3.020 |
| 3 | 8 | −2.95 | −3.017 / −3.070 |

(singularities at l = ±i at D = 4 where r₀ = sqrt(1 + l²), at l = ±0.5991 i at D = 5, where r₀ = 0.) No ray reaches the singularity, so the wedge swept from θ = 0 contains none.
**This departs from the issue's wording.** With l_m = 2 and θ ≥ −2.4, tier 1 (margin 0.15) reaches only arg W ≤ π/2 − 0.15 + 2.4 = 3.82, that is Im W ≥ −0.81 |Re W| below the axis.
The corner of the box with small |Re W| and Im W ≈ −0.4 needs tiers 2 and 3 (tier 3 reaches arg W ≤ 4.47, Im W ≥ −4.1 |Re W|, which covers the whole region). J does not depend on l_m,
so the zeros do not move; C2 tests that. A zero inside the tier-1 region is reached with the issue's rays; the others only with l_m = 5 or 8.

### The planted problem and its known pole

u″ = (W² + V) u on l ≥ 0, even (u′(0) = 0), outgoing u → e^{−Wl}, V(l) = 3/(l² + 1)² − 0.3435/(l² + 0.25)²: a c/l⁴ tail with c = 3.0 − 0.3435 = 2.6565, regular on the real axis,
double poles at ±i and ±0.5 i (angle from l_m = 2: −2.678, −2.897, outside tier 1; from l_m = 5: −2.944, −3.042), so the continuation is a branch-point sheet like the Ellis one.
J = u_th′ u_out − u_th u_out′. Its zero on the continued sheet, W* ≈ −0.2817 − 0.0958 i (|Im| ≤ 0.1, Re ∈ [−0.5, −0.2]), is **known from an independent route** (REF): mpmath Taylor stepping of
(l²+1)²(l²+0.25)² u″ = [W²(·) + 3(l²+0.25)² − 0.3435(l²+1)²] u with its own step control, its own asymptotic-series start (in mpmath), at 30 and 45 digits, along two paths (ray −2.3 from l_m = 2, ray −2.0 from l_m = 3),
Wronskian taken at l_m; it shares with the scanning code only the formula of V. Control box without a pole: the same potential with the second term removed (g = 0), whose nearest zero is far away.

### Counting

A box (x₁, x₂, y₁, y₂) of the W plane: J at points of its edge at spacing h₁ = 0.02 and h₂ = 0.01, each point with its own ray (the planner), the winding from the sum of angle(J_{k+1}/J_k) over the loop.
Printed per box: winding at both spacings, smallest |J| on the edge at both spacings and where, the largest phase step, the median |J|. **Resolved** iff |w − round(w)| ≤ 0.05 at both spacings, the two roundings agree,
and the largest phase step at h₂ is ≤ 0.6 rad (this is the margin: a zero closer to an edge than 1.6 h₂ = 0.016 raises the step above 0.6). A box that is not resolved is split (at 0.382 of the longer side, depth ≤ 4, no piece below 0.04)
and **not counted**; a leaf that stays unresolved is reported and fails E1. The count of a box is the sum of the roundings of its resolved leaves. If the zero is near an edge shared by two reporting boxes,
the interior edges are moved (by 0, −0.05, +0.05, −0.1, +0.1) until all boxes resolve (`partition`). If the winding is zero and the box is resolved, J has no zero in the box, and by the minimum modulus principle
|J| ≥ the smallest |J| on the edge inside it: that is the "down to what |M|" statement. Zeros of a counted box are found by splitting down to 0.06 and a secant polish from each piece at two settings:

| setting | far-point parameter T (sfar = T / Re(W e^{iθ})) | margin μ | tolerance | first tier |
|---|---|---|---|---|
| S1 | 24 | 0.3 | 1e-12 | 1 |
| S2 | 32 | 0.45 | 1e-11 | 1 |
| S3 (C2 only) | 24 | 0.3 | 1e-12 | 3 |

### Boxes

Region of the issue: Re W ∈ [−1.4, −0.1], Im W ∈ [−0.4, 0.05]. F = the whole region; A = Re [−1.4, −0.7], B = [−0.7, −0.4], C = [−0.4, −0.1], all Im ∈ [−0.4, 0.05].
Sectors: D = 4, 5 × even, odd. Every box has a control: the planted J with a box of the same size shifted so that W* lies inside (P3-A, B, C, F: count it, locate it to 1e-6),
and, where #272 has a zero, #272's zero (D = 4 even −2.6187 + 0.1527 i, D = 4 odd −4.1310 + 0.2149 i, D = 5 even −4.2347 + 0.3743 i; D = 5 odd has none) inside a box of the same size (E3).

### Checks and bars

| check | what | bar |
|---|---|---|
| REF1 | independent planted pole: spread over two precisions and two paths | 1e-20 |
| REF2 | scan's J equals the independent J at 3 points (second sheet, cut) | 1e-9 relative |
| REF3-P1, -P2 | independent winding of the P1 box, of the empty box, at edge steps 0.05 and 0.025 (20 digits) | 1 and 0, within 0.05 |
| C1a | #272's `Ma_e2` equals J × the known amplitude factor on the first-sheet strip Im W ∈ {0, 0.03, 0.05}, Re W ∈ {−1.2, −0.8, −0.5, −0.3, −0.15}, #272's ray | D = 4: 1e-9, D = 5: 5e-4 (dev) |
| C1b | J on the ray θ = −2.3 against J on #272's ray, same strip: the sheet is continuous through the overlap | D = 4: 1e-4, D = 5: 1e-5 (dev) |
| C2 | J on the second sheet (14 points, Im W < 0) at tiers 1/2/3, settings S1, S2, S3 | 1e-5 (dev), ≥ 8 points with two valid settings |
| P1 | planted pole: count 1, no unresolved leaf, located by S1 and S2 | within 1e-6 of the independent route |
| P2 | empty box counts 0 | exact |
| P3-A, B, C, F | shifted boxes of the Ellis sizes contain W*: count equals the zeros located, W* among them | 1e-6 |
| P4 | two tiles whose shared edge passes through W*: both flagged, the shifted partition resolves with total count 1 | 1e-6 on the pole |
| E1 | each Ellis box A, B, C resolved (no unresolved leaf) | exact |
| E2 | F resolved and its count equals the sum over A, B, C | exact |
| E3 | the shifted-onto-#272's-zero box counts and locates it | within 5e-4 of #272's four-digit value |
| S | a located zero agrees between S1 and S2 | 1e-6 |
| REF4 | a zero found in an Ellis box is re-found by an independent mpmath route (D = 4: Y(l) with r₀ = sqrt(1 + l²), D = 5: r₀ as the variable), two precisions, two paths | spread 1e-20, scan within 1e-9 |
| X1 | (D = 5 only) #272's own `Ma_e2` at l_m = 2, θ = −2.4 finds the zero | 1e-6 |

The counts are results, not checks: a box with count ≥ 1 is a finding, a box with count 0 an exclusion. The exit status is 1 when any check fails.

### Controls (`--mutate=NAME`): effect computed in development, declared here

| mutation | what it changes | fires in development (and nothing else in the stage run) |
|---|---|---|
| `ref_pert` | REF1: the second path integrates g × (1 + 1e-6); REF4: the second path's equation has one coefficient × (1 + 1e-6) | REF1; REF4 (D = 4 even, D = 5 odd) |
| `scan_a` | REF2: the scanning code's planted potential has a = 1.001 | REF2 |
| `ref_box` | REF3: the independent winding of the P1 box is taken on a box that excludes the pole | REF3-P1 |
| `across_branch` | C1b: the ray beyond −π/2 is taken 0.2 rad past the nearest singularity of the background | C1b (D = 4, 5; even, odd) |
| `no_weight` | J without the weight r₀′² r₀ⁿ | C1a and C2 (D = 4, 5; even, odd) |
| `scan_c` | P stage: the scanned potential has c × 1.01 | P1, P3-A, P3-B, P3-C, P3-F, P4 |
| `empty_pole` | P2: the empty box is given the potential with the pole | P2 |
| `shift_off` | the shifted control boxes (P3, E3) are moved so the zero lies outside | P3-A, B, C, F; E3-A, B, C (D = 4 odd) |
| `no_split` | a flagged box at depth 0 is accepted as resolved | P4 |
| `first_sheet` | for Im W < 0, J is replaced by conj J(conj W), the first sheet from below, with no continuation through the cut | planted: P1, P2, P3-A, B, C, F, P4; D = 4 even: E1-A, B, C, E3-A, B, C |
| `coarse_edges` | edge spacings 0.2 and 0.1 | planted: P1, P3-A, B, C, F, P4; D = 4 even: E1-B, E1-C, E2, E3-A, B, C |
| `mono_ray` | rays limited to θ ≥ −π/2 (no continuation below the axis) | planted: P1, P2, P3-A, B, C, F, P4; D = 4 even: E1-A, B, C, E2, E3-A, B, C |
| `x1_shift` | X1: the zero is compared after a shift of 1e-4 | X1 (D = 5 odd) |

### What was seen in development (before this design was fixed)

- **Setup.** `second_sheet.py` imports `ellis_spectrum.py` (`path`, `frob`, `rhs_e2`, `secant`, `Ma_e2`) unchanged. Development logs: raw `dev/`, `dev/mut/`.
- **A bug of mine, found and fixed.** The first planted J started the back-integration with the potential evaluated at l_m instead of at l_far (`E.path` takes the starting point; #272's E2 right-hand side does not depend on l, so the same call pattern is harmless there).
  With it the planted cut looked absent (J real on the negative axis to 1e-9). The independent route (REF2) would have caught it: 7e-12 now.
- **Amplitude at D = 4.** A start in ρ = r₀(l) gave a ray dependence of J of 1.3e-2 (D = 4), because r₀ − l = 1/(2l) there; the start in l + c₀ gives 2e-5. D = 5 was 5e-7 either way. The bars of C1b and C2 (dev) are about ten times these.
- **Planted potential.** g was scanned from −0.35 to −0.29 with the pole followed from W = −0.35 − 0.12 i; g = −0.3435 gives W* = −0.2817 − 0.0958 i. Zeros of other g are not used.
- **Candidates seen in development, before the checks REF4 and X1 were written.** D = 4 even: one zero at −0.20008 − 0.26200 i, only reachable with l_m = 5 or 8 (θ beyond −2.4 at l_m = 2); D = 5 odd: one zero at −0.38528 − 0.32113 i;
  D = 4 odd and D = 5 even: none. The checks REF4 and X1, the partition rule (shifted interior edges) and the S2 setting were designed after that; the counts of record come from the runs of record, not from development.
- **Settings changed in development.** S2 first used l_m = 5 as its first tier: at the control zeros (|W| = 2.6 to 4.2) its tolerance 1e-10 was too coarse (positions 7e-3 and 1.2 off), so S2 now uses tier 1, T = 32, μ = 0.45, tolerance 1e-11.
  REF3 first used one ray angle (−2.3) for all points of the box, invalid at the corner (−0.2, −0.2) (Re(W e^{iθ}) < 0); it passed with winding 1.000 on garbage values (max phase step 1.42). It now uses the planner's ray at each point (max phase step 0.63).
  The `no_split` mutation first did not fire P4: with the zero exactly on the shared edge the two windings are 1 and 0 whichever way the rounding falls, so P4 now tests that the counting rule itself leaves both tiles uncounted.
  Mutations `x1_ray` (a ray with Re(W e^{iθ}) < 0 hangs the integrator) and `x1_parity` (the secant wanders) were replaced by `x1_shift`.
- **Dev runs of the stages** (one process each): REF 235 s for REF1 and 2.5 min for REF2, REF3; SHEET 70 s; PLANTED 3 to 4 min; one ELLIS sector 3 to 5 min with the mpmath checks.

## Answer

**Region Re W ∈ [−1.4, −0.1], Im W ∈ [−0.4, 0.05], on the sheet reached from the upper half plane through the negative real axis (rays below −π/2): one zero of the resolvent's Wronskian at D = 4 (even sector) and one at D = 5 (odd sector); none in the other two sectors.**

| sector | box A: Re [−1.4, −0.7] | box B: Re [−0.7, −0.4] | box C: Re [−0.4, −0.1] | whole region F | zero |
|---|---|---|---|---|---|
| D = 4 even | 0 | 0 | **1** | **1** | W = −0.2000786 − 0.2620006 i |
| D = 4 odd | 0 | 0 | 0 | 0 | |
| D = 5 even | 0 | 0 | 0 | 0 | |
| D = 5 odd | 0 | 0 | **1** | **1** | W = −0.3852820 − 0.3211301 i |

(Im W ∈ [−0.4, 0.05] in every box. At D = 5 odd the zero lies 0.0147 from the edge Re = −0.4, inside the margin, so the interior edges were moved by −0.05: boxes A, B, C are Re [−1.4, −0.75], [−0.75, −0.45], [−0.45, −0.1]. All counts: windings at edge spacings 0.02 and 0.01 agree and are integers to 1e-3; no leaf unresolved.)

```
 Im W
  0.05 ┌──────────────────────────┬─────────────┬────────────────┐
  0.00 │ cut (negative real axis) ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·│ → W = 0 (J ∼ W)
 -0.05 │      A                   │      B      │       C        │
 -0.10 │                          │             │                │
 -0.15 │      the second sheet: J continued through the cut       │
 -0.20 │                          │             │                │
 -0.25 │                          │             │          × D = 4 even  −0.2001 −0.2620 i
 -0.30 │                          │             │ × D = 5 odd  −0.3853 −0.3211 i
 -0.40 └──────────────────────────┴─────────────┴────────────────┘
      −1.4                      −0.7          −0.4            −0.1   Re W
```

**The two zeros.** Positions are the means of the two settings S1 and S2 (agreeing to 7e-12 and 1.2e-11) and are re-found by mpmath routes that share only the equation with the scan (30 and 40 digits, two paths each; spread 3e-31 and 7e-31; scan minus route 1.2e-12 and 4.3e-13).
At D = 5 #272's own `Ma_e2` at l_m = 2 on θ = −2.4 finds the same zero (3.6e-13).

| | D = 4 even | D = 5 odd |
|---|---|---|
| W | −0.20007856396 − 0.26200061439 i | −0.38528204895 − 0.32113011125 i |
| rate −Re W (e-folding time) | 0.20008 (5.00) | 0.38528 (2.60) |
| frequency Im W (period) | 0.26200 (23.98) | 0.32113 (19.57) |
| the rate against κ of #255, #272 | 0.244: 18 % below | 0.495: 22 % below |
| reached with the issue's rays (l_m = 2, θ ≥ −2.4) | **no**: arg W = 4.060 is above π/2 + 2.4 = 3.971; found with l_m = 5 and 8 (θ = −2.7, −2.9, ...) | yes (θ = −2.4, margin 0.134) |
| the sector excites the throat radius (even Y) | yes | no (odd Y) |

- **D = 4.** A zero sits on the second sheet 0.26 below the axis with the rate 0.2001. Its Re W is 8e-5 outside the issue's window [−0.5, −0.2]. It is the kind of pole the issue describes ("a pole just across the cut near W = −0.2 to −0.5"), and its rate is not κ = 0.244.
- **D = 5.** The only zero is in the odd sector, which the even initial data of #272's time domain do not excite. In the even sector, the one that carries the throat radius, there is no zero in F: nothing with a rate in [0.1, 1.4] and a frequency in [−0.05, 0.4] on this sheet,
  so κ = 0.495 is not a pole here, as #272 found on the first sheet.
- **What the empty boxes exclude.** For a box with winding 0 and no unresolved leaf, J has no zero inside and, by the minimum modulus principle, |J| inside is at least its smallest value on the edge. The smallest |J| on the edges at spacing 0.01
  (J is normalized by the Wronskian weight and has its own zero at W = 0, which makes the right edges small) is:

| sector | box A | box B | box C | box F |
|---|---|---|---|---|
| D = 4 even | 1.816 | 0.5492 | 0.0970 (1 zero inside) | 0.0970 (1 zero inside) |
| D = 4 odd | 5.796 | 4.784 | 3.422 | 3.422 |
| D = 5 even | 1.640 | 0.6622 | 0.09638 | 0.09638 |
| D = 5 odd | 1.417 | 0.2607 | 0.2607 (1 zero inside) | 0.3354 (1 zero inside) |

  The values for boxes with a zero inside are edge minima, not bounds. The median of |J| on the edge of F is 2.97, 7.12, 1.85, 1.72 (D = 4 even, odd, D = 5 even, odd).

### Acceptance (issue #290)

| acceptance | verdict | numbers |
|---|---|---|
| the planted pole is found to 1e-6 | **met** | count 1, no unresolved leaf; S1 and S2 differ from the independent route by 2.4e-13 and 1.0e-12 (P1); the same in four box sizes (P3-A, B, C, F) and with a tile edge through the pole (P4); the independent route's two precisions and two paths agree to 9e-31 (REF1) |
| the number of zeros in each box, at each D | **met**, table above | 0, 0, 1 / 0, 0, 0 / 0, 0, 0 / 0, 0, 1 for A, B, C at D = 4 even, odd, D = 5 even, odd |
| a case with no pole counts 0 | met | P2: count 0, independent winding 0.000 (REF3-P2) |
| each box has a control | met, except one | planted pole in a box of the size of A, B, C, F (P3); #272's zero in a box of the size of A, B, C at D = 4 even, odd and D = 5 even (E3); D = 5 odd has no zero of #272's, so its control is the planted one only |
| the sheet is continuous with #272's first-sheet values | met | C1a, C1b, C2 below |

## What was run

- **The sheet.** J is the Wronskian of the throat and outgoing solutions divided by r₀′² r₀ⁿ (design above). The rays in order: at each W the planner takes tier 1 (l_m = 2, θ ≥ −2.4) if it leaves a margin of 0.15 rad, then tier 2 (l_m = 5, θ ≥ −2.8), then tier 3 (l_m = 8, θ ≥ −2.95); at the axis θ = −1.87 as in #272,
  at Re W = −0.4: θ = −1.75, −1.87, −2.12, −2.33, −2.40 (l_m = 2) and −2.66 (l_m = 5) at Im W = +0.05, 0, −0.1, −0.2, −0.3, −0.4; at Re W = −0.15: l_m = 8 for Im W ≤ −0.3 (output, "rays used").
- **Continuity with #272 (C1a, C1b, bars declared above).** On the strip Im W ∈ {0, 0.03, 0.05}, Re W ∈ {−1.2, −0.8, −0.5, −0.3, −0.15}: #272's `Ma_e2` on its own ray equals J times the known amplitude factor to 4.8e-13 and 3.6e-13 (D = 4 even, odd), 7.9e-5 (D = 5; the leading-order start of #272's `Ma_e2`),
  and J on θ = −2.3 equals J on #272's ray to 2.0e-5 (D = 4) and 4.6e-7 (D = 5).
- **Independence of the matching point (C2).** At 14 points with Im W < 0, J at l_m = 2, 5, 8, with three far points and tolerances, agrees to 1.4e-6 (D = 4) and 6.1e-8, 1.6e-7 (D = 5).
- **The planted problem.** V(l) = 3/(l² + 1)² − 0.3435/(l² + 0.25)²; W* = −0.28171900516759418103 − 0.095839408061409035126 i by mpmath at 30 and 45 digits along two paths (spread 9.0e-31). The scanning code finds it at S1 and S2
  (−0.2817190052 − 0.0958394081 i, errors 2.4e-13 and 1.0e-12). The scan's J equals the independent J to 7.3e-12 (REF2). The independent windings are 1.000 (P1 box) and 0.000 (empty box) at edge steps 0.05 and 0.025.
  With a tile edge through the pole the unsplit windings are 1.000 and −0.000 with phase step 3.11: both tiles are flagged, split and left uncounted; the partition shifted by −0.05 counts 0 and 1.
- **Known zeros of #272 as controls.** D = 4 even −2.61874348 + 0.15268659 i, D = 4 odd −4.13102398 + 0.21484542 i, D = 5 even −4.23470343 + 0.37426005 i (S1), each within 5e-4 of the four-digit values of #272.

## Checks and controls of the runs of record

53 checks in six commands, all pass (exit 0): REF 4, sheet and planted 19 (C1a 4, C1b 4, C2 4, P1, P2, P3 ×4, P4), D = 4 even 9, D = 4 odd 7, D = 5 even 7, D = 5 odd 7 (E1 ×3, E2, E3 ×3 where #272 has a zero, S, REF4, X1 where a zero is found).
The counts are results; a check fails only when a box is unresolved, a control is missed, a bar is exceeded or an independent route disagrees.

The 19 controls were run again on the final code (`runs/mut/`, summarized at the end of the output file). Each exits 1 and fails exactly the set declared in the design:
`ref_pert` (3 runs), `scan_a`, `ref_box`, `across_branch`, `no_weight`, `scan_c`, `empty_pole`, `shift_off` (planted and D = 4 odd), `no_split`, `first_sheet` (planted and D = 4 even), `coarse_edges` (planted and D = 4 even),
`mono_ray` (planted and D = 4 even), `x1_shift`. No control exists for REF3-P2 and for S (S1 against S2); E1 and E2 are exercised at D = 4 even only, E3 at D = 4 even and odd. In the `first_sheet` run at D = 4 even the whole box F counts 0: the first sheet below the axis, with no continuation through the cut, has no zero where the continued sheet has one.

## Against the power-law reading of #291

Numbers from [throat_tail.md](throat_tail.md) (nonlinear data, D = 4, B = 0.02) and [ellis_spectrum.md](ellis_spectrum.md) (linear response), not recomputed here:

| t | rate of the throat speed, #291 | rate × t, #291 | rate, #272 linear | rate × t, #272 | a constant rate 0.2001: rate × t = 0.2001 t |
|---|---|---|---|---|---|
| 10 | 0.213 | 2.13 | 0.245 | 2.45 | 2.00 |
| 12 | 0.182 | 2.19 | 0.216 | 2.59 | 2.40 |
| 15 | 0.153 | 2.29 | 0.182 | 2.74 | 3.00 |
| 16 | 0.145 | 2.32 | | | 3.20 |

The two readings predict different shapes: the envelope of one pole has a constant rate 0.2001 (with an oscillation of period 24.0 on top, whose phase is not known), a power law has a falling rate and a slowly rising rate × t.
The data fall in between: the measured rate falls by 32 % (#291) from t = 10 to 16 while the pole's envelope does not fall at all.
**This note does not decide between them.** The zero gives a rate and a frequency but no amplitude: a pole on the second sheet enters the response through the cut integral, and its weight (the residue of 1/J at the zero, the cut integrand,
the overlap with the data of #255) was not computed, and nothing was fitted. What the scan shows is that the candidate #272 left open exists at D = 4 even, at rate 0.2001 and not at 0.244, and does not exist at D = 5 even.

## Discrepancies and things to know

- **The issue's rays do not reach the D = 4 zero.** With l_m = 2 and θ ≥ −2.4 the sheet below the axis is reached for arg W ≤ π/2 + 2.4 = 3.971 (less the margin); the zero has arg W = 4.060. It is found with l_m = 5 and 8 (θ = −2.7, −2.9),
  and J does not depend on l_m (C2: 1.4e-6 at D = 4). The tiers were added for this; the design says so.
- **The D = 4 zero lies 8e-5 outside the issue's window** Re W ∈ [−0.5, −0.2]. Its rate 0.20008 is 18 % below κ = 0.244.
- **A bug of mine in development** (the planted J evaluated the potential at l_m on the way in from l_far, which made the cut look absent) and **a weak first REF3** (one ray for the whole box, invalid at the corner (−0.2, −0.2)) are described in the design's development notes. Both are fixed; the runs of record are on the fixed code.
- **P3-B and P3-C are the same box size** (0.3 × 0.45), as are their E3 counterparts; they are kept as the boxes B and C of the issue's grid.
- **D = 5 odd has no control zero of #272.** Its box controls are the planted ones; the zero it contains is re-found by two independent routes (REF4: mpmath with r₀ as the variable; X1: #272's `Ma_e2`), and by the S1 and S2 settings.
- **The partition at D = 5 odd was moved** (interior edges −0.75, −0.45) because the zero is 0.0147 from Re = −0.4; the counts of A, B, C are for the moved boxes. F is unchanged.
- **Kinds of error bar.** 7e-12 and 1.2e-11 are spreads over ray, far point and tolerance of one code (S1 against S2); 3e-31 and 7e-31 are spreads over precision and path of another route; 1.2e-12 and 4.3e-13 are the scan minus that route.
  None is a rigorous enclosure: the zeros are *numerical evidence* (the argument principle on sampled edges is not a validated count).
- **A statement in the design that was not re-checked.** The design says the g = 0 control potential's nearest zero is far away; that came from a development scan made with the buggy J (above). The check that counts is REF3-P2, the independent winding of the empty box, 0.000.
- **The counts are not claims about other sheets.** The first sheet below the axis (the mirror of #272's upper half plane) is not what is scanned here; `first_sheet` shows that it has no zero at D = 4 even where this one has.

## Limits

- Im W ≥ −0.4 only. The zero set below Im W = −0.4 on this sheet is not scanned; the D = 5 odd zero at Im W = −0.32 is near the edge, so more may lie below.
- The planted problem is a Schrödinger toy with a c/l⁴ tail and double poles at ±i, ±0.5 i. It tests the continuation, the counting and the margin rule; it is not the Ellis equation.
- The residue, the cut integral and the weight of the zero in the throat response (#272, #255) are not computed.
- The mirror zeros (W̄ on the sheet reached from below) follow by J(W̄) = conj J(W) and are not listed.
- The tier-1 region (the issue's rays) covers the D = 5 odd zero only; for D = 4 even the continuation to l_m = 5, 8 rests on C2 (ray and matching point independence at 14 points) and on the independent route's two paths.

## Recommended follow-ups

1. **The weight of the zero in the response.** What: compute the Green function's cut integral and the residue of the D = 4 even zero, and the response of #272's data with and without it. Why: this note gives rate 0.2001 and frequency 0.262 but not the amplitude, so the power-law reading and the pole reading stay open.
   Accept (can fail): the reconstructed response equals #272's time series (Y(t, 0), t ∈ [8, 25]) to 1e-3 of Y; removing the zero's residue changes it by an amount stated in advance. Depends on: this note, #272.
2. **Below Im W = −0.4.** What: extend the scan of the second sheet to Im W ∈ [−1.2, −0.4], Re W ∈ [−1.4, −0.1], with the same code and tiers, D = 4, 5, both parities. Why: the D = 5 odd zero sits at −0.32 and the D = 4 even one at −0.26; others may follow. Accept: counts per box with the planted control. Depends on: this note.
3. **The odd sector of the time domain at D = 5.** What: evolve odd data at D = 5 and compare the late rate with 0.385. Why: the only D = 5 zero is odd. Accept: the local rate of the odd response within 20 % of 0.385 at the t where the even response's rate is read, or the contrary stated. Depends on: this note, #272.

## Commands

All from `notes/wormhole_evolution/`, `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 10`; the six commands of record (output: [second_sheet_output.txt](second_sheet_output.txt), exit codes in its header):

```
python3 second_sheet.py run --only=ref
python3 second_sheet.py run --only=sheet,planted
python3 second_sheet.py run --only=ellis --sector=4,even
python3 second_sheet.py run --only=ellis --sector=4,odd
python3 second_sheet.py run --only=ellis --sector=5,even
python3 second_sheet.py run --only=ellis --sector=5,odd
```

(`python3 second_sheet.py run` without `--only` runs all stages in sequence, about 40 minutes on this machine, the sum of the stage times.) The controls: `--mutate=NAME` with the stage arguments of the table above; their exit codes and failing sets are in the output file's last section.

## Files

`second_sheet.py`, `second_sheet_output.txt`, this note; one pointer line under recommended task 2 of `ellis_spectrum.md`; raw `negative-mass-raw/I290-negative-mass-sprite1` (README, `DESIGN.md`, `dev/`, `runs/`, `runs/mut/`).

## Coordinator's review (#290)

Read: the saved design (raw `DESIGN.md`, 13:33:46 UTC, before the runs of record), the results, the discrepancies and the diff.
The files are those the task names; `ellis_spectrum.md` gains only the done mark under task 2.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I290-negative-mass-sprite1/mac_review` (`run_review.sh` there), 8 min 26 s at four processes:

- `run --only=ellis --sector=4,even`: 9 of 9; the zero at −0.20007856 − 0.26200061 i, as recorded.
- `run --only=ellis --sector=5,odd`: 7 of 7; the zero at −0.38528205 − 0.32113011 i, as recorded.
- `run --only=sheet,planted`: 19 of 19; the planted pole to 2.9e-13 and 1.5e-12 against the independent route (2.4e-13 and
  1.0e-12 on the sprite; bar 1e-6).
- `run --only=ellis --sector=4,even --mutate=first_sheet`: E1 and E3 in boxes A, B and C fail, the declared set.

Remarks.
- The answer to #272's open candidate is mixed. A second-sheet zero exists at D = 4 in the even sector that the throat data
  excite, but its rate 0.2001 is 18 % below κ = 0.244. At D = 5 the even sector has none in the box; the odd sector's zero has
  rate 0.385 against κ = 0.495, and the even data do not excite it. So no zero sits at κ. Whether the D = 4 zero carries the
  transient, against #291's power-law reading, needs its residue and the cut's weight; nothing here decides it.
- The counts rest on the argument principle at two edge spacings, not a validated count, and the positions on two routes that
  share only the equation. Status: *numerical evidence*.
- Checks without a control of their own (REF3-P2, S) are reported as such in the report.
- The runner's shell once ended itself with `pkill -f` on the sprite. No run of record was affected; the jobs it ended are in
  `dev/mut/killed/`. The sprite tasks now forbid `pkill`.
