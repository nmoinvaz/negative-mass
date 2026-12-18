# The charged pair's merge limit ε₂*(D − 2)² → 1 at leading order (#29)

Written 2026-12-17. The real growth rates of the even sector of the symmetric charged wormhole meet and become a
complex pair at ε₂* (RESULTS.md §3.5). BGKKN25 (arXiv:2510.11406) found the merge at D = 4 and the branch that rises
from the zero mode. This note derives where the pair meets at large D, to leading order, and compares the derivation
with the finite-D data. Status words follow AGENTS.md: *proved* (by hand), *checked symbolically*, *certified*,
*conditional*, *conjecture*, *numerical evidence*. Commands run from `notes/wormhole_largeD/general`, with `PY` the
project's Python (`~/Source/negative-mass-venv314/bin/python`). Raw logs are in `negative-mass-raw/I29-rpi5`.

This is the first version of the note, committed before any finite-D run of section 6. Sections 1 to 5 hold the
premise check, the scaled problem, the derivation and the pass criteria; results of the runs are added below them.

## 1. Premise check: which problem holds the merge

Two large-D problems are in the repository.

| Problem | Scaling | Charge | Where |
|---|---|---|---|
| fixed-ε₂ near zone | Ŵ = (D − 3)√ω, ε₂ fixed | order one in the near-zone system | `leading.py` |
| the symmetric member's own expansion | Ŵ² = N₁ w, ε₂ = e/N₁², e fixed, N₁ = D − 3 | enters at relative order 1/N₁² | this note |

The merge is in the second. The measured merge has ε₂*(D − 2)² between 0.76 and 0.94 for D = 4 to 20 (RESULTS.md
§3.5), so ε₂* falls like 1/D². At fixed ε₂ and large D the charge is far above the merge, and `leading.py 0 0.05` finds
only a complex root (RESULTS.md §3.5). In `leading.py`'s variables the merge sits at ε₂ = e/N₁² → 0 and
ω = Ŵ²/N₁² = w/N₁ → 0 (Ŵ² = N₁ w, section 2), the boundary of the domain where its Ŵ = (D − 3)√ω scale holds, so that
problem does not show it.

The shift of the rate by the charge confirms the scale. With ε₂ = e/(D − 2)² and e = 0.1 held fixed, the shift of Ŵ²
from its uncharged value grows with N₁ = D − 3, and shift/(e N₁) tends to the value (w₀(0.1) − 2)/0.1 = −0.5132 of
section 3:

Command: `$PY merge_premise_shift_probe.py 0.1 6 10 14 20 30 40`

Log: `merge_premise_shift_e0.1.log`
```
D=6 N1=3 e=0.1: What^2(0)=4.68662054 What^2(e)=4.43356968 shift=-0.253051 shift/N1=-0.084350 shift/(e N1)=-0.843503 22s
D=20 N1=17 e=0.1: What^2(0)=31.57511013 What^2(e)=30.57390111 shift=-1.001209 shift/N1=-0.058895 shift/(e N1)=-0.588946 17s
D=40 N1=37 e=0.1: What^2(0)=71.37985211 What^2(e)=69.35091571 shift=-2.028936 shift/N1=-0.054836 shift/(e N1)=-0.548361 17s
```

shift/(e N₁) falls in size, −0.8435, −0.6867, −0.6283, −0.5889, −0.5613, −0.5484 at D = 6, 10, 14, 20, 30, 40, toward
−0.513. *Numerical evidence*, one value of e; the comparison with the derived w₁ at several e is section 6.

The D = 4 branch from the zero mode. At ε₂ = 0 the even sector has the exact zero mode Ŵ = 0 (the symmetric
solution is a static deformation). As ε₂ grows a branch rises from it and the uncharged branch falls until they meet:

Command: `$PY charged_scan.py merge_premise_zero_mode_D4.csv 0.01 1.6 0.02 4,0,0.002 4,0,0.01 4,0,0.03 4,0,0.06
4,0,0.1 4,0,0.15`

Log: `merge_premise_zero_mode_D4.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.002: real roots in [0.01, 1.6] 1.1784011608 (sector 0), 20 s
D = 4, gamma1 = 0.0, eps2 = 0.01: real roots in [0.01, 1.6] 0.0157280091 (sector 0), 1.1639578731 (sector 0), 17 s
D = 4, gamma1 = 0.0, eps2 = 0.03: real roots in [0.01, 1.6] 0.0476015256 (sector 0), 1.1265644350 (sector 0), 18 s
D = 4, gamma1 = 0.0, eps2 = 0.06: real roots in [0.01, 1.6] 0.0977190167 (sector 0), 1.0663665453 (sector 0), 18 s
D = 4, gamma1 = 0.0, eps2 = 0.1: real roots in [0.01, 1.6] 0.1727143302 (sector 0), 0.9754432695 (sector 0), 18 s
D = 4, gamma1 = 0.0, eps2 = 0.15: real roots in [0.01, 1.6] 0.2956589603 (sector 0), 0.8295517082 (sector 0), 18 s
```

The lower root is the zero-mode branch (Ŵ = 0.0157, 0.0476, 0.0977, 0.1727, 0.2957 at ε₂ = 0.01 to 0.15, linear in ε₂
at the small end) and the upper root is the uncharged one; they meet at ε₂* = 0.1903 (RESULTS.md §3.5). *Numerical
evidence.* The same lower branch at D = 10 (`merge_premise_lower_branch_D10.log`) has Ŵ² ≈ 136 ε₂ at the smallest
ε₂, not Ŵ ∝ ε₂; the large-D lower root N₁ w₋ = N₁(1 − √(1 − e)) predicts Ŵ² ≈ N₁³ε₂/2 = 171 ε₂, of which the data are
0.79 (an O(1/N₁) correction is of that size at N₁ = 7). That the small-ε₂ power changes between D = 4 and D = 10 is not
explained here (section 9).

## 2. The scaled problem

Setup (`master_general.py`, `derive_general.py`). The symmetric charged member has γ₁ = 0, Λ² = −ε₂ and, in the
harmonic coordinate y ∈ (−π/2, π/2),

ν = −ln cos(√ε₂ y), ν'' = ε₂ e^{2ν}, ν'² − ν'' = Λ² = −ε₂,

and η = ν + (n − 1)β = −ln((n − 1) e^c cos y), P² = n(1 − ε₂)/(n − 1), q² = n ε₂ e^{−2c}/(n − 1), n = D − 2. The throat is
y = 0, ν(0) = 0, and the choice e^c = 1/N₁ gives throat radius a = 1, so Ŵ = W exactly. The master equation is
Y'' + p Y' + q Y = 0, regular at y = 0 with exponents 0 and 3 (the even sector is the solution with no y³ term).

Scaling: x = 1/N₁, ε₂ = e x², Ŵ² = w/x. Charge enters through ε₂ = e x² alone, so it can first appear at order x² in
p and q. The series of the exact coefficients at fixed y is, with `s`, `c`, `t` for sin y, cos y, tan y,

p = −2/(s c) − 2t x + 2e (cot y − y/s²) x² + 2e y x³ + O(x⁴),
q = (1 − w) sec²y x + [2e y/(s c) − 2e + 2w ln c sec²y + t²] x² + [e w y² sec²y − e − 2w ln²c sec²y] x³ + O(x⁴).

*Checked symbolically* by `merge_scaled.py` (check `series`: every coefficient from x⁻² to x³ of the series of the
exact A₁/A₂ and A₀/A₂ of `master_general.master_coeffs()`, with the exact ν, λ, r, P, q substituted, simplifies to the
claimed one). The series at orders 0 to 3 are the first ones that carry e. Three further checks:

- `bg` (*checked symbolically*): ν'' = ε₂e^{2ν} and ν'² − ν'' = −ε₂ for ν = −ln cos(√ε₂ y), and
  `master_general.background_exprs()` gives the same ν at γ₁ = 0.
- `near` (*checked symbolically*): `leading.py`'s near-zone first-order system at ω = 0, expanded to first order in ε₂
  (its Λ² terms), gives the e-parts of p₂ and q₂. The charge terms of the fixed-ε₂ system and of this expansion agree.
- `master_general.py verify` (the existing background and on-shell check, RESULTS.md §1) reruns with output identical to
  `verify.log` (largest background residual 1.94e-121, on shell 3.78e-124; `diff` of the two, wall time and exit line
  removed, is empty).

Where the charge enters at leading order. The equation at orders x⁻¹ to x¹ (p₀, p₁, q₁) has no e: it is the uncharged
problem with the frequency w. e first appears in p₂ and q₂, the same order at which w is fixed (the solvability
condition of section 3 is at order x²). So the O(N₁) rate is a function of e, and the charge is a shift of the
O(N₁) coefficient w₀, not a small correction.

## 3. Derivation

Write Y = 1 + x Y₁ + x² Y₂ + …, w = w₀ + x w₁ + x² w₂ + …. With L Y = Y'' + p₀Y' = tan²y (cot²y Y')' and the order-k
source F_k, the ladder is L Y_k = −F_k:

F₁ = q₁ (so Y₁ = (w₀ − 1) ln cos y),
F₂ = p₁Y₁' + q₁Y₁ + q₂, F₃ = p₁Y₂' + p₂Y₁' + q₁Y₂ + q₂Y₁ + q₃ (with q₁ at w₀ and the w₁ parts of the q's included).

(cot²y Y_k')' = −cot²y F_k. The solution regular at y = 0 with no y³ term has cot²y Y_k' = −f.p.∫₀^y cot²F_k, where f.p.
drops the 1/y divergence (F_k(0) ≠ 0 gives Y_k ~ F_k(0)y²/2) and the constant term. Near y = π/2, Y_k' = tan²y · G_k
with G_k(y) the same integral. Unless G_k(π/2) = 0, Y_k grows like (π/2 − y)⁻¹ and cannot match the decaying far-zone
solution. This is the hypothesis H (the far zone admits no tan²y growth, order by order); it is the standard
solvability condition of the matching and is *conditional*. The planted checks of section 5 test it where an answer is
known. With

I_k(w₀, e) = f.p. ∫₀^{π/2} cot²y F_k dy,

the condition is I_k = 0 at each order.

Order 2 (by hand, closed forms). The integrals needed are ∫₀^{π/2} cot²y tan²y dy = π/2, f.p.∫ csc²y ln cos y dy = −π/2
and J = ∫₀^{π/2} cot²y (y/(s c) − 1) dy = π/4, and give

I₂ = (π/2)(w₀² − 2w₀ + e).

So w₀ = 1 ± √(1 − e). *Proved (by hand), conditional on H*; the closed form equals the quadrature of F₂ to 1e-55 at six
points (`merge_scaled.py`, check `ladder`).

Consequences: e = 0 gives w₀ = 2, the uncharged rate Ŵ² ≈ 2(D − 3), and w₀ = 0, the zero mode. The two roots
approach each other as e grows, are equal at

**e* = 1, w₀* = 1,**

and are the complex pair w₀ = 1 ± i√(e − 1) for e > 1. That is the leading-order merge: ε₂* N₁² → 1, and since
(D − 2)²/N₁² → 1, ε₂*(D − 2)² → 1.

Order 3 gives the next term. I₃ is linear in w₁, with coefficient ∂I₂/∂w₀ = π(w₀ − 1), so w₁ = −I₃'/(π(w₀ − 1)) with
I₃' = I₃ at w₁ = 0. At e = 0, w₀ = 2 this is w₁ = −4 ln 2, the known uncharged coefficient; at w₀ = 0, w₁ = 0. At the
merge w₀ = 1 the coefficient vanishes and the order-3 condition is a shift of the double root instead of a value of w₁:
(π/2)((w − 1)² − (1 − e)) + x I₃'(1, 1) = 0 with I₃'(1, 1) = 3π/2 (by hand, and numerically to 1e-30), so

e*_N = 1 − 3x + O(x²), with e = ε₂N₁²,

and in the task's variable e_task = ε₂(D − 2)², u = 1/(D − 2), x = u/(1 − u), e_task = e(1 + x)²:

ε₂*(D − 2)² = 1 − u + O(u²).

The second coefficient c₁ = −1 is a prediction beyond the task (order 3 fixes it). The coefficient c₂ would need order 4
(Y₃ and I₄); it is not derived here. The free fit of RESULTS.md §3.5 (−1.1224) is the number c₁ is compared with.

## 4. What the three claims rest on

| Claim | Status | Rests on |
|---|---|---|
| p, q series to x³ equal the exact master equation | *checked symbolically* | `merge_scaled.py series` |
| e* = 1 (w₀² − 2w₀ + e = 0) | *proved (by hand), conditional on H* | order-2 solvability; closed form checked to 1e-55 |
| c₁ = −1 | *proved (by hand), conditional on H*, I₃'(1,1) = 3π/2 to 1e-30 | order-3 solvability |

## 5. Pass criteria, written before the finite-D runs

**Planted truth for the scaled problem** (`merge_scaled.py`, each must hold to 1e-30 unless stated).

| Check | Pass criterion |
|---|---|
| P1 e = 0 | roots of I₂ are w₀ = 2 and 0; w₁(2, 0) = −4 ln 2; w₁(0, 0) = 0 |
| P2 slope | the w₁ coefficient of I₃ equals π(w₀ − 1) at four (e, w₀) points |
| P3 solvable family | for Y = cos(y)^(−κx) (q₁ = κ sec²y, q₂ = −κ² tan²y, q₃ = 0, p₁ = p₂ = p₃ = 0), Y₁ = −κ ln cos y and Y₂ = κ²ln²cos y/2 solve the ladder to 1e-45 and I₂ = I₃ = 0 |
| M1 | numeric roots of I₂ at e = 1 ∓ δ (δ = 0.2, 0.01) are 1 ± √δ (real) and 1 ± i√δ (complex) |
| M2 | I₂(1, 1) = 0, ∂I₂/∂w₀(1, 1) = 0, I₃'(1, 1) = 3π/2 |

The e = 0 limit is a second known answer (the uncharged rate of the repository, RESULTS.md §3.3) reproduced by the
charged code path, since e is a symbol in the same F_k. Each check has a mutation that must exit 1 (section 7):
`bg`, `near`, `q3`, `q2e`, `ladder`, `integral`, `family`, `y2`.

**Order of work, stated plainly.** Before this section was written, e* = 1 and c₁ = −1 had been derived and checked
(`merge_scaled.py`), and the existing D ≤ 20 readings had been fitted in exploratory ways (free-limit fits gave
0.997 to 1.010 depending on the order of the polynomial, so those data do not fix the limit better than about 1 %;
with E = 1 fixed and only c₁, c₂ free they do not fit at all). So the finite-D criteria below are not blind to the old
data. They are written before any new point (D = 30 to 80, pairs at D = 10 to 60) was computed.

**Finite-D comparison** (`merge_roots.py`, `merge_fit.py`). u = 1/(D − 2), e_task = ε₂*(D − 2)².

| Check | Pass criterion |
|---|---|
| R1 extraction (`merge_roots.py planted`) | on synthetic real pairs with a known ε₂* (0.0029156, 0.00098, 0.0137717; noise 1e-11 in Ŵ) the cubic and quartic zeros of d = (Ŵ₂ − Ŵ₁)² recover ε₂* to max(2 × their spread, 1e-9 ε₂*); `--mutate=notsquared` must exit 1 |
| R2 calibration | at D = 10 and 20 the new quartic reading agrees with `charged_merge.py`'s quadratic reading (from `charged_complex_D*_regen.csv`) to max(2 × new spread, 2 × old \|quad − lin\|, 1e-6) in ε₂* |
| R3 pairs | at e = 0.3, 0.5, 0.7 and D = 10, 20, 30, 40, 60 (e = ε₂N₁²), on each branch r = Ŵ² − N₁w₀ − w₁ falls in size with D, and N₁r at D = 60 and D = 40 agree within 30 %; e = 0.9 is printed only |
| R4 fit | with E = 1 fixed, e_task = E + c₁u + … + c_K u^K weighted by σ = (reading error) × (D − 2)²: in window A (D ≥ 10) or window B (D ≥ 20), for K = 2 up to the largest K that leaves 2 degrees of freedom, at least one case has every residual within 3σ |
| R5 controls | in each window, at the smallest K that passes R4, the same fit with E = 0.99, 1.01 and 1.0025 has a residual above 3σ |
| R6 c₁ | at the same cases, c₁ = −1 within 2 standard errors (formal errors times max(1, √(χ²/dof))) |
| P planted | `merge_fit.py` draws synthetic rows at the real D's and σ's from E = 1, (c₁…c₆) = (−1, 1.3, −2, 3, −4, 5) plus noise of 1σ, 40 draws: R4 passes in at least 36, and each control limit is excluded (R5 at the smallest passing K) in at least 36; `--mutate=plantE` (truth E = 1.01) must exit 1 |

**Amendment, before any fit of real rows.** R4 was first written with K ≤ 4 in window A and K ≤ 3 in window B, R5
and R6 at every passing case, and a planted truth with c₁…c₄. The first new reading (D = 10, ε₂* = 0.01377163666, spread
7.2e-13, so σ ≈ 1e-9 in e_task after the floor) showed that this cannot work whatever the limit is: a term c₅u⁵ of order
one is 3e-5 at D = 10, four orders above σ, and no K ≤ 4 absorbs it. The change is the range of K above, R5 and R6 at the
smallest passing K (the fewest parameters), and a planted truth with c₅, c₆. Thresholds (3σ, 2 standard errors, 36 of
40) are unchanged. The first form of R4 is still computed and printed as `R4-first`; it is superseded and does not set the
exit code, and its result is reported in section 6. One more change of the same kind, also before any fit of real
rows: where a new reading exists at the same D (10 and 20), the old reading is left out of the fits (it is still compared
in R2), so that one quantity is not fitted twice.

**Amendment 2, after the D = 10, e = 0.7 pairs run and before the D = 20 and D = 30, e = 0.9 outputs were read.** The
pairs run at D = 10, e = 0.7 found no real pair and exited. This is not a failure of the scan. The merge reading at D = 10
(ε₂* = 0.01377163666) corresponds to e = ε₂*(D − 3)² = 0.675, below 0.7, so the pair is complex there. The same reading
at each D predicts which of the 20 grid points (D = 10, 20, 30, 40, 60; e = 0.3, 0.5, 0.7, 0.9) have a real pair:

| D | merge value e = ε₂*(D − 3)² | e = 0.9 |
|---|---|---|
| 10 | 0.675 | no pair (0.7 also none) |
| 20 | 0.8426 | no pair |
| 30 | 0.8966 | no pair |
| 40 | 0.9231 | pair |
| 60 | 0.9491 | pair |

New check **R3a**: a real pair exists at a grid point exactly when e is below the merge value read at the same D, and each
absent point is seen in a log (the D = 10, e = 0.9 point was never reached by the queue, since the process exits at e = 0.7;
it is run separately into `merge_roots_pairs_extra.log`). R3 is then read on the points that exist (e = 0.7 has D = 20,
30, 40, 60). Nothing in R3 is loosened: its trend and 30 % tests apply as written to every point with a pair. R3a is a
real test: the merge value comes from the extrapolation of d over real pairs below the merge, the absence from a root
scan above it.

The reading error of an old row is |quadratic − linear| in ε₂* (at least 1e-6); of a new row, |quartic − cubic|
(at least 1e-9 ε₂*). Both are spreads over fit choices, not enclosures. `--mutate=wrongE` takes E = 1.01 as the
derived limit and R4 must fail.

If R4 fails, or R5 fails for a wrong limit, that is the finding and is reported; no threshold is changed. The starting
guess of each `merge_roots.py merge` run, e_task = 1 − 1.2u, only places the first scan points on the real side of the
merge; the reading does not use it.
