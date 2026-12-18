# The charged pair's merge limit ε₂*(D − 2)² → 1 at leading order (#29)

Written 2026-12-17. The real growth rates of the even sector of the symmetric charged wormhole meet and become a
complex pair at ε₂* (RESULTS.md §3.5). BGKKN25 (arXiv:2510.11406) found the merge at D = 4 and the branch that rises
from the zero mode. This note derives where the pair meets at large D, to leading order, and compares the derivation
with the finite-D data. Status words follow AGENTS.md: *proved* (by hand), *checked symbolically*, *certified*,
*conditional*, *conjecture*, *numerical evidence*. Commands run from `notes/wormhole_largeD/general`, with `PY` the
project's Python (`~/Source/negative-mass-venv314/bin/python`). Raw logs are in `negative-mass-raw/I29-rpi5`.

Sections 1 to 5 hold the premise check, the scaled problem, the derivation and the pass criteria. They were committed
(e9f3120, amended in 78b9eda, 2cb3615 and 2933470 as section 5 records) before any finite-D reading was fitted. Sections
6 to 9 hold the results of the runs, the mutations, the status of each step and the limits. Two declared checks failed
(R4, and R3 on one branch) and are reported as they came; a post hoc reading of the same data is labeled as such.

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

## 6. Finite-D results

Conventions of the logs: each log is the output of the command above it, with `/usr/bin/time -f "wall %e s"` and an
`exit` line added by the launcher. The logs named in this section are in this directory and are the same bytes as in the
raw folder. `PY` is the project's Python. The runs of this section ran one process at a time at `nice -n 10` with
`OMP_NUM_THREADS=1`.

### 6.1 Extraction on planted pairs (R1)

Command: `$PY merge_roots.py planted; $PY merge_roots.py planted --mutate=notsquared` (both runs are in the log)

Log: `merge_roots_planted.log`
```
planted eps2* = 0.0029156: stage 1 0.002915576895, cubic 0.002915599845, quartic 0.002915599985; recovered to -5.2e-09 relative, spread 4.8e-08  ok
planted eps2* = 0.00098: stage 1 0.0009799922337, cubic 0.0009799999479, quartic 0.0009799999949; recovered to -5.2e-09 relative, spread 4.8e-08  ok
planted eps2* = 0.0137717: stage 1 0.01377159086, cubic 0.01377169927, quartic 0.01377169993; recovered to -5.2e-09 relative, spread 4.8e-08  ok
PASS
planted eps2* = 0.0029156: stage 1 0.002929491496, cubic nan, quartic nan; recovered to +nan relative, spread nan  FAIL
planted eps2* = 0.00098: stage 1 0.0009846692502, cubic nan, quartic nan; recovered to +nan relative, spread nan  FAIL
planted eps2* = 0.0137717: stage 1 0.01383731583, cubic nan, quartic nan; recovered to +nan relative, spread nan  FAIL
```

The extraction recovers the three planted ε₂* to −5.2e-09 relative with spread 4.8e-08, inside the limit of max(2 ×
spread, 1e-9 ε₂*); R1 passes. With the wrong analytic structure (`notsquared`) the cubic and quartic come out as NaN and
the stage-1 zero misses by 0.5 % each (0.0029295 against 0.0029156, 0.0009847 against 0.00098, 0.013837 against
0.0137717): the mutation fires and the run exits 1. It fires through NaN, not through a finite miss of the
extrapolation. *Numerical evidence* that the extraction recovers a zero of this form to 5.2e-9 relative; it says nothing
about the real series having this form.

### 6.2 The six merge readings (R2)

Command, for D = 10, 20, 30, 40, 60, 80 with the starting guess 0.85, 0.9333333333333333, 0.9571428571428572,
0.968421052631579, 0.9793103448275862, 0.9846153846153847 (1 − 1.2/(D − 2)): `$PY merge_roots.py merge
merge_roots_merge.csv 10 0.85`

Log: `merge_roots_merge.log`
```
D = 10: eps2* = 0.01377163666 (quartic), 0.01377163666 (cubic), spread 7.24e-13; eps2* (D - 2)^2 = 0.88138475, spread 4.63e-11; 198 s
D = 20: eps2* = 0.002915625616 (quartic), 0.002915625615 (cubic), spread 2.24e-13; eps2* (D - 2)^2 = 0.94466270, spread 7.27e-11; 206 s
D = 30: eps2* = 0.001229964422 (quartic), 0.001229964422 (cubic), spread 3.56e-14; eps2* (D - 2)^2 = 0.96429211, spread 2.79e-11; 206 s
D = 40: eps2* = 0.0006742887178 (quartic), 0.0006742887173 (cubic), spread 5.02e-13; eps2* (D - 2)^2 = 0.97367291, spread 7.24e-10; 218 s
D = 60: eps2* = 0.0002921372035 (quartic), 0.0002921372036 (cubic), spread 1.22e-13; eps2* (D - 2)^2 = 0.98274955, spread 4.10e-10; 222 s
D = 80: eps2* = 0.0001622573463 (quartic), 0.0001622573467 (cubic), spread 4.34e-13; eps2* (D - 2)^2 = 0.98717369, spread 2.64e-09; 235 s
```

Each reading is the zero of d = (Ŵ₂ − Ŵ₁)² read from nine real pairs below the merge (two stages,
`merge_roots_merge.csv`); the error printed is the cubic-quartic spread, at most 2.7e-9 of the reading (at D = 80) and
5e-11 to 7e-10 elsewhere. Each took 198 to 236 s. R2, the same two quantities at D = 10 and 20 from `charged_merge.py`'s
quadratic reading of the older complex-side data:

Log: `merge_fit.log`
```
ok   R2 D = 10: new reading against the old quadratic reading: difference -1.80e-08, limit 2.00e-06
ok   R2 D = 20: new reading against the old quadratic reading: difference -5.44e-10, limit 2.00e-06
```

Both agree to far better than the limit (1.8e-8 and 5.4e-10 against 2e-6): R2 passes.

The readings in the fitted variable e_task = ε₂*(D − 2)², with the remainder over the derived two terms 1 − u, (e_task −
1 + u)/u², which is c₂ + c₃u + … if c₁ = −1:

Command: `$PY merge_fit.py`

Log: `merge_fit.log`
```
     D  10 new: eps2* = 0.01377163666 +- 1.38e-11; e_task = 0.88138475 +- 8.81e-10; (e_task - 1 + u)/u^2 = +0.4086
     D  20 new: eps2* = 0.002915625616 +- 2.92e-12; e_task = 0.94466270 +- 9.45e-10; (e_task - 1 + u)/u^2 = +0.0707
     D  30 new: eps2* = 0.001229964422 +- 1.23e-12; e_task = 0.96429211 +- 9.64e-10; (e_task - 1 + u)/u^2 = +0.0050
     D  40 new: eps2* = 0.0006742887178 +- 6.74e-13; e_task = 0.97367291 +- 9.74e-10; (e_task - 1 + u)/u^2 = -0.0163
     D  60 new: eps2* = 0.0002921372035 +- 2.92e-13; e_task = 0.98274955 +- 9.83e-10; (e_task - 1 + u)/u^2 = -0.0305
     D  80 new: eps2* = 0.0001622573463 +- 4.00e-13; e_task = 0.98717369 +- 2.43e-09; (e_task - 1 + u)/u^2 = -0.0352
```

| D | e_task | 1 − u (derived) | (e_task − 1 + u)/u² |
|---|---|---|---|
| 10 | 0.88138475 | 0.875 | +0.4086 |
| 20 | 0.94466270 | 0.94444 | +0.0707 |
| 30 | 0.96429211 | 0.96429 | +0.0050 |
| 40 | 0.97367291 | 0.97368 | −0.0163 |
| 60 | 0.98274955 | 0.98276 | −0.0305 |
| 80 | 0.98717369 | 0.98718 | −0.0352 |

e_task rises monotonically toward 1 and the remainder stays finite and flattens (+0.41 to −0.035, with the last two
steps 0.0142 and 0.0047). A wrong c₁ would make it grow like (c₁ + 1)(D − 2). That is the pattern 1 − u + c₂u² asks for;
section 6.4 tests it in the way declared.

### 6.3 Real pairs on the scaled branches (R3, R3a)

Command, for D = 10, 20, 30, 40, 60 (the D = 10, 20, 30 runs end with the exit 1 of the first absent point, section 5,
Amendment 2): `$PY merge_roots.py pairs merge_roots_pairs.csv 10 0.3 0.5 0.7 0.9`. D = 10, e = 0.9 was run on its own
into `merge_roots_pairs_extra.log`: `$PY merge_roots.py pairs extra_pairs.csv 10 0.9` (no csv is written, the scan finds
no pair).

R3a, a real pair exists exactly when e = ε₂(D − 3)² is below the merge value read at the same D (section 5, Amendment
2).

Log: `merge_fit.log`
```
ok   R3a D = 10, e = 0.7: real pair absent (merge value 0.67481): absent, observed
ok   R3a D = 10, e = 0.9: real pair absent (merge value 0.67481): absent, observed
ok   R3a D = 20, e = 0.7: real pair present (merge value 0.84262): present
ok   R3a D = 20, e = 0.9: real pair absent (merge value 0.84262): absent, observed
```

All 20 grid points agree with the prediction (R3a: 20 of 20 ok), and each of the four predicted absences (D = 10 at e =
0.7 and 0.9, D = 20 and 30 at e = 0.9) is a root scan that returned no even roots (`merge_roots_pairs.log`,
`merge_roots_pairs_extra.log`), not a run that was skipped. *Numerical evidence.* The merge values come from a different
extraction (the zero of d) than the root scan that confirms them.

R3, N₁r with r = Ŵ² − N₁w₀ − w₁, where w₀ = 1 ∓ √(1 − e) and w₁ is the order-3 value of section 3 (`merge_scaled.log`).
If w₁ were wrong r would tend to a constant; if right, N₁r tends to the next coefficient w₂:

| Branch | D = 10 | 20 | 30 | 40 | 60 | ratio D = 60 to 40 | verdict |
|---|---|---|---|---|---|---|---|
| e = 0.3 lower | +0.1685 | +0.0929 | +0.0779 | +0.0718 | +0.0664 | 0.925 | ok |
| e = 0.3 upper | +4.7909 | +4.9223 | +4.7785 | +4.6794 | +4.5675 | 0.976 | ok |
| e = 0.5 lower | +1.1583 | +0.7680 | +0.6885 | +0.6553 | +0.6258 | 0.955 | ok |
| e = 0.5 upper | +3.3473 | +3.6605 | +3.5731 | +3.5050 | +3.4257 | 0.977 | ok |
| e = 0.7 lower | none | +4.3360 | +3.7106 | +3.4768 | +3.2789 | 0.943 | ok |
| e = 0.7 upper | none | −0.4863 | −0.0412 | +0.0940 | +0.1908 | 2.030 | **FAIL** |
| e = 0.9 lower | none | none | none | +51.3618 | +38.5835 | printed only | |
| e = 0.9 upper | none | none | none | −48.3791 | −35.6949 | printed only | |

Log: `merge_fit.log`
```
ok   R3 e = 0.3 lower: |r| falls with D = [10, 20, 30, 40, 60] and N1 r agrees within 30 % at D = 40, 60: ratio 0.925
ok   R3 e = 0.3 upper: |r| falls with D = [10, 20, 30, 40, 60] and N1 r agrees within 30 % at D = 40, 60: ratio 0.976
ok   R3 e = 0.5 lower: |r| falls with D = [10, 20, 30, 40, 60] and N1 r agrees within 30 % at D = 40, 60: ratio 0.955
ok   R3 e = 0.5 upper: |r| falls with D = [10, 20, 30, 40, 60] and N1 r agrees within 30 % at D = 40, 60: ratio 0.977
FAIL R3 e = 0.7 upper: |r| falls with D = [20, 30, 40, 60] and N1 r agrees within 30 % at D = 40, 60: ratio 2.030
     e = 0.7 upper: r = What^2 - N1 w0 - w1 D 20: -0.02860 (N1 r -0.4863), D 30: -0.00152 (N1 r -0.0412), D 40: +0.00254 (N1 r +0.0940), D 60: +0.00335 (N1 r +0.1908)
```

Five of the six scored branches pass: r falls with D on both branches at e = 0.3, 0.5 and on the lower branch at 0.7,
and N₁r at D = 40 and 60 agree to 2 to 8 %. This is *numerical evidence* that w₀ and w₁ are right to the order they are
tested at (a wrong w₁ leaves a constant r, which does not fall with D). **The e = 0.7 upper branch fails R3 as
declared**: N₁r changes sign between D = 30 and 40 and is still rising at D = 60, so the 30 % test (ratio 2.03) is not
met. It was not loosened. A reading that fits the four values is N₁r = w₂ + w₃/N₁ + … with a small positive w₂ and a
larger w₃ of the other sign, which would make the branch converge later than the others; w₂ is not derived here, so this
is an interpretation that is not tested. The e = 0.9 branches (D = 40, 60, printed only, not scored) are large and fall
with D; they are the closest to the merge, where w₁ ∝ 1/(w₀ − 1) is large.

### 6.4 The fit of e_task against 1/(D − 2) (R4, R5, R6), declared form

Window A is D ≥ 10: the old row at D = 14 and the new rows at D = 10, 20, 30, 40, 60, 80 (7 rows; an old row is left out
where a new one exists, section 5). Window B is D ≥ 20: the new rows at D = 20 to 80 (5 rows). The old rows at D = 4, 6,
8 are in no fit. With E = 1 fixed and σ the reading error times (D − 2)² (`fit rows` line of the log):

Log: `merge_fit.log`
```
     E = 1.0: window A K = 2: n = 7, dof 5, chi2 214727824319.90, max |r|/sigma 324897.97, c1 = -1.0236 +- 0.0042, c2 = +0.5953 +- 0.0378
     E = 1.0: window A K = 3: n = 7, dof 4, chi2 183004730.70, max |r|/sigma 8520.37, c1 = -0.9968 +- 0.0004, c2 = -0.2810 +- 0.0129
     E = 1.0: window A K = 4: n = 7, dof 3, chi2 1458248.75, max |r|/sigma 880.94, c1 = -0.9993 +- 0.0001, c2 = -0.1167 +- 0.0086
     E = 1.0: window A K = 5: n = 7, dof 2, chi2 495.52, max |r|/sigma 17.72, c1 = -1.0001 +- 0.0000, c2 = -0.0229 +- 0.0012
     E = 1.0: window B K = 2: n = 5, dof 3, chi2 1380634619.15, max |r|/sigma 26089.37, c1 = -1.0044 +- 0.0010, c2 = +0.1468 +- 0.0212
     E = 1.0: window B K = 3: n = 5, dof 2, chi2 4368394.17, max |r|/sigma 1539.58, c1 = -0.9987 +- 0.0002, c2 = -0.1693 +- 0.0127
FAIL R4 E = 1.0: at least one (window, K) with max |r|/sigma <= 3.0: passing cases none
FAIL R4-first (K <= 4 in window A, K <= 3 in window B; superseded, not counted): none
```

The six `E = 1.0` lines are the declared block (the log prints the same table again after "POST HOC"). **R4 fails as
declared**: the best case (window A, K = 5, 7 points, 2 degrees of freedom) has max |r|/σ = 17.7 against the limit 3,
and the other cases are far above. R4-first (the superseded form) also fails. R5 and R6 are defined at passing R4 cases
and have none, so they were not evaluated. The planted control passes (39 of 40 draws pass R4, 39 of 40 exclude each of
E = 0.99, 1.01, 1.0025: the four `ok   P` lines of the log), so the fit machinery has the declared power on data of this
size; the data do not fit at σ ≈ 1e-9.

Free-E fits at the declared σ (information only, not checks): window A K = 3 gives E = 0.999946, K = 4 gives 0.999983,
window B K = 2 gives 1.000116, and window A K = 2 gives 1.000661 (`free-E fits` lines of the log). They sit within 7e-4
of 1, but their χ² is far above the degrees of freedom, so their formal errors do not describe the scatter.

### 6.5 Why R4 failed: repeat readings with moved points

The cubic-quartic spread is a spread over fit choices. To measure the reading error directly, the stage-2 points were
moved (`--scale2`, section 5 amendment of `merge_roots.py`, default unchanged) and the reading repeated, at D = 20
(scales 0.6, 1.5) and at D = 80 (0.6, 1.5).

Command: `$PY merge_roots.py merge merge_roots_repeat.csv 20 0.9333333333333333 --scale2=0.6` (and `--scale2=1.5`, and
the same at D = 80 with 0.9846153846153847)

Log: `merge_roots_repeat.log`
```
D = 20: eps2* = 0.002915625616 (quartic), 0.002915625616 (cubic), spread 2.49e-14; eps2* (D - 2)^2 = 0.94466270, spread 8.08e-12; 203 s
D = 20: eps2* = 0.002915625616 (quartic), 0.002915625615 (cubic), spread 1.07e-12; eps2* (D - 2)^2 = 0.94466270, spread 3.47e-10; 204 s
D = 80: eps2* = 0.0001622573468 (quartic), 0.000162257347 (cubic), spread 2.08e-13; eps2* (D - 2)^2 = 0.98717370, spread 1.27e-09; 234 s
D = 80: eps2* = 0.0001622573508 (quartic), 0.0001622573509 (cubic), spread 1.16e-13; eps2* (D - 2)^2 = 0.98717372, spread 7.06e-10; 232 s
```

| Reading | ε₂* base | ε₂* repeat 0.6 | repeat 1.5 | largest move, relative |
|---|---|---|---|---|
| D = 20 | 0.002915625616 | 0.002915625616 | 0.002915625616 | 0 at the 12 digits printed |
| D = 80 | 0.0001622573463 | 0.0001622573468 | 0.0001622573508 | 2.77e-8 |

At D = 80 the reading moves by 2.8e-8, about ten times its cubic-quartic spread (2.7e-9 of the reading), so the declared
reading error was too small at the largest D. At D = 20 it does not move at the digits printed. The error at D = 10, 30,
40, 60 was not measured.

### 6.6 Post hoc reading (not declared in advance)

After R4 failed, `merge_fit.py` was extended (its docstring says so) to repeat P, R4, R5, R6 with the error of every new
row raised to the largest move seen, 2.77e-8 relative. That value comes from two repeats at one D, was chosen after the
failure, and is applied to D = 10, 30, 40, 60 without a repeat there. It is a description of the data, **not a check
that was passed**, and the declared R4 above stays FAIL.

Log: `merge_fit.log`
```
     repeat readings: D 20: 0.00e+00, D 20: 0.00e+00, D 80: 3.08e-09, D 80: 2.77e-08; floor 2.77e-08 relative, applied to every new row
ok   P post hoc planted truth E = 1.0 fitted with E = 1: R4 passes in at least 36 of 40 draws: 39 of 40
ok   P post hoc planted truth, control E = 0.99 excluded in at least 36 of 40 draws: 39 of 40
ok   P post hoc planted truth, control E = 1.01 excluded in at least 36 of 40 draws: 39 of 40
ok   P post hoc planted truth, control E = 1.0025 excluded in at least 36 of 40 draws: 39 of 40
ok   R4 post hoc E = 1.0: at least one (window, K) with max |r|/sigma <= 3.0: passing cases A5
ok   R5 post hoc control E = 0.99, window A K = 5: max |r|/sigma 7460.18
ok   R5 post hoc control E = 1.01, window A K = 5: max |r|/sigma 7458.43
ok   R5 post hoc control E = 1.0025, window A K = 5: max |r|/sigma 1863.95
FAIL R6 post hoc window A K = 5: c1 = -1: c1 = -1.0001 +- 0.0000, -7.10 standard errors
     E = 1.0: window A K = 5: n = 7, dof 2, chi2 1.37, max |r|/sigma 0.87, c1 = -1.0001 +- 0.0000, c2 = -0.0242 +- 0.0016
```

Results. R4 passes at one case only (window A, K = 5, χ² = 1.37 on 2 degrees of freedom, max |r|/σ = 0.87). R5: the
wrong limits are excluded at 7460 (0.99), 7458 (1.01) and 1864 (1.0025) σ there. The planted controls pass (39 of 40).
**R6 fails**: c₁ = −1.0001 at that case is 7.1 formal standard errors from −1 (the formal error is about 1e-5, printed
as 0.0000).

c₁ over K = 2, 3, 4, 5 in window A is −1.0228, −0.9971, −0.9994, −1.0001 (post hoc block), so the truncation spread
(successive changes 2.6e-2, 2.3e-3, 7e-4) is far larger than the formal error and sets the real uncertainty of c₁. c₁ =
−1 is inside that spread and the sequence moves toward it, but the declared test is the formal one and it fails; I do
not report R6 as met. The case has two degrees of freedom, so the post hoc fit has little power. Free-E fits post hoc: E
= 1.000541, 0.999953, 0.999986 (window A, K = 2, 3, 4) and 1.000095 (window B, K = 2). c₂ over K = 2 to 5 is +0.589,
−0.274, −0.110, −0.024: it is not determined by these data, and the order-4 derivation that would give it is not done.
For comparison, the fit of RESULTS.md §3.5 (E = 1.0025, c₁ = −1.1224, c₂ = 1.2803 from D ≤ 20, free E, K = 2) is a fit
of this kind; here its coefficients change with the degree and the window (declared σ, free E, window A: c₁ = −1.048 at
K = 2, −0.9929 at K = 3, −0.9973 at K = 4), so I do not take them as the series coefficients.

### 6.7 Verdict per criterion

| Check | Verdict |
|---|---|
| R1 extraction on planted pairs | pass; `notsquared` fires |
| R2 old against new reading, D = 10, 20 | pass (−1.8e-08, −5.4e-10 in ε₂*) |
| R3a pair present exactly below the merge | pass, 20 of 20 |
| R3 w₁ on the scaled branches | 5 of 6 pass; e = 0.7 upper FAIL (ratio 2.03) |
| R4 E = 1 fixed, declared σ | **FAIL** (best max \|r\|/σ = 17.7) |
| R5 wrong limits excluded | not evaluated (no passing R4 case); post hoc: excluded at 1864 to 7460 σ |
| R6 c₁ = −1 | not evaluated; post hoc **FAIL** (−7.1 formal standard errors, c₁ = −1.0001) |
| P planted truth, 4 criteria | pass (39 of 40 each) |

The finite-D data approach the derived limit and the derived second coefficient (the six readings rise to 0.9872 and the
free fits give E within 7e-4 of 1), but no declared test of the limit and of c₁ passed on the real rows. This is
*numerical evidence*, not a confirmation at the declared level.

## 7. Mutations

Each new check has a mutation that breaks one input once and must make the check fire. Counts are the lines `FAIL ` of
the log. The unmutated `merge_scaled.py` has 39 ok lines and 0 FAIL, exit 0 (56 s). The unmutated `merge_fit.py` exits 1
because of the failures of section 6, so for it the evidence is which named check flips from ok to FAIL, not the exit
code.

| Mutation | Input broken | Checks that fire | Exit |
|---|---|---|---|
| `merge_scaled.py --mutate=bg` | ν = −ln cosh instead of −ln cos | bg Liouville, bg Λ², bg equals `master_general` (3) | 1 |
| `--mutate=near` | Λ² = +ε in `leading.py`'s expansion | near p at ε₂¹, near q at ε₂¹ (2) | 1 |
| `--mutate=q3` | the −e term of q₃ dropped | series q x³, merge I₃' = 3π/2 (2) | 1 |
| `--mutate=q2e` | the e y/(s c) term of q₂ halved | near q, series q x², ladder Y₂, ladder I₂, merge group raised (5) | 1 |
| `--mutate=ladder` | p₁ dropped from the ladder | merge I₃' = 3π/2, and the planted and table groups raised ZeroDivisionError (3) | 1 |
| `--mutate=integral` | J = π/2 instead of π/4 | ladder I₂ closed form against quadrature (1) | 1 |
| `--mutate=family` | sign of κ²tan²y flipped in the solvable family | Y₁Y₂ residual, I₂ = 0, I₃ = 0 (3) | 1 |
| `--mutate=y2` | closed-form Y₂ changed by +1 in B | ladder Y₂, w₁ at e = 0 (two), merge I₃' (4) | 1 |
| `merge_roots.py planted --mutate=notsquared` | extrapolates Ŵ₂ − Ŵ₁ instead of its square | all three planted ε₂* (3) | 1 |
| `merge_fit.py --mutate=plantE` | planted truth E = 1.01, fitted with E = 1 | the eight P checks, 39 of 40 → 0 of 40 | 1 |
| `merge_fit.py --mutate=wrongE` | E = 1.01 taken as the derived limit | R4 post hoc flips ok → FAIL; R5, R6 post hoc no longer run | 1 |

Log: `merge_scaled_mutate_q3.log`
```
FAIL series q x^3: simplify left -e; sample points differ by 2.2e+0  [14 s]
FAIL merge: I3'(1, 1) = 3 pi / 2: I3' = 3.14159265358979323846264338328, 3 pi/2 = 4.71238898038468985769396507492  [42 s]
```

Log: `merge_fit_mutate_wrongE.log`
```
FAIL R4 post hoc E = 1.01: at least one (window, K) with max |r|/sigma <= 3.0: passing cases none
```

Two things the mutations do not show. The `ladder` and `q2e` mutations also fire through an exception in a check group
(`raised ZeroDivisionError`, `raised ValueError`), which stops the checks after it from running, so their FAIL counts
are lower than the number of checks they disable (29 ok lines left of 39). Under `wrongE` the declared R4 was already
FAIL, so only the post hoc R4 shows the flip; the declared R4 cannot show a mutation firing. Neither is a wrong verdict,
but both mean those two mutations are weaker evidence than the other nine.

Logs: `merge_scaled_mutate_{bg,near,q3,q2e,ladder,integral,family,y2}.log`, `merge_roots_planted.log` (second run),
`merge_fit_mutate_plantE.log`, `merge_fit_mutate_wrongE.log`.

## 8. Status of each step

| Step | Result | Status |
|---|---|---|
| 1 Premise | the merge sits at ε₂ = e/N₁², outside the fixed-ε₂ near-zone problem; the D = 4 zero-mode branch meets the uncharged branch at ε₂* = 0.1903 (BGKKN25 found the D = 4 merge) | *numerical evidence* |
| 2 Scaled problem | p, q series from x⁻² to x³ equal the exact master equation; background and near-zone checks; 39 checks, 0 FAIL | *checked symbolically* |
| 3 Planted truth, e = 0 | roots w₀ = 2, 0; w₁ = −4 ln 2; w₁(0) = 0; slope π(w₀ − 1); solvable family I₂ = I₃ = 0; all to 1e-30 or better | *numerical evidence* (50-digit quadrature against known answers) |
| 4 Merge condition | w₀² − 2w₀ + e = 0, e* = 1 (w₀ = 1 double root), complex pair above | *proved (by hand), conditional on H* |
| 4 Next term | e_task = 1 − u + O(u²), c₁ = −1 from I₃'(1, 1) = 3π/2 | *proved (by hand), conditional on H* |
| 5 Roots below and above the merge | quadrature roots 1 ∓ √δ and 1 ± i√δ at e = 1 ∓ δ (scaled problem); at finite D the real pairs (R3, 5 of 6 branches) and their absence above the merge (R3a, 20 of 20) | *numerical evidence* (50-digit quadrature; real-pair scans) |
| 6 Finite-D fit | six readings D = 10 to 80 rise to 0.9872; declared R4 FAIL; post hoc fit at K = 5 has E = 1, c₁ = −1.0001, c₂ = −0.024 but post hoc R6 FAIL | *numerical evidence*, not met at the declared level |
| 7 Record | this note; one dated line in RESULTS.md §3.5; `check_results.py` exits 0 | done |

*Conditional on H*: the far zone admits no tan²y growth, order by order (section 3). The tests of H are (i) the e = 0
limit, which is a known answer and is reproduced at orders 2 and 3, and (ii) the finite-D readings; the first passes,
the second is the section 6 result. H is not proved here.

The task's statement, ε₂*(D − 2)² → 1 at leading order, is the e* = 1 line: derived conditional on H, with the finite-D
readings approaching it (0.8814, 0.9447, 0.9643, 0.9737, 0.9827, 0.9872 at D = 10, 20, 30, 40, 60, 80) and the free fits
giving 0.99995 to 1.0007.

## 9. Limits and what was not done

- H is a hypothesis. No proof that the far zone admits no tan²y growth is given, so both e* = 1 and c₁ = −1 are
  conditional. The order-2 and order-3 statements are one by-hand derivation each, with their integrals checked
  numerically to 1e-55 and 1e-30; no independent derivation exists.
- c₂ is not derived (it needs Y₃ and I₄), and the data give K-dependent values (+0.589, −0.274, −0.110, −0.024 at K = 2
  to 5) that fix only its size, not its value.
- The declared R4 failed (best max |r|/σ = 17.7) and R6 post hoc failed (−7.1 formal standard errors). The post hoc
  reading has two degrees of freedom, a σ floor chosen after R4 failed, and a floor that was measured at D = 20 and 80
  and applied at 10, 30, 40, 60. More readings (D = 12, 16, 24, 50, 100, about 3.5 min each) would allow K = 6 or 7 and
  more degrees of freedom; they are not run, and adding them would itself be a post hoc extension.
- The reading error is a spread over fit choices, not an enclosure. The measured scatter at D = 80 (2.8e-8) is ten times
  the spread; at other D the scatter is not measured.
- R3 on the e = 0.7 upper branch failed (ratio 2.03). The sign change of N₁r between D = 30 and 40 is observed; its
  cause is not established (section 6.3 offers an untested reading).
- The small-ε₂ power of the lower branch differs between D = 4 (linear in ε₂) and D = 10 (Ŵ² ∝ ε₂, section 1) and the
  change is not explained here.
- The old rows (D = 4, 6, 8, 14; the D = 10 and 20 ones only in R2) come from an earlier exploratory pipeline and had
  been fitted freely before the criteria were written (section 5), so the finite-D test is not blind to them. D = 4, 6,
  8 are in no fit; the old D = 14 row is in window A with σ = 1.44e-4 against about 1e-9 for the new rows, so it has
  almost no weight, and six rows effectively constrain a fit of up to five parameters.
- RESULTS.md §3.5 prints a limit 1.0025 and a quadratic with c₁ = −1.1224, c₂ = 1.2803 from D ≤ 20, and says the scaling
  1/(D − 2)² holds "only in the limit, if at all". Against this note the quadratic's coefficients are not stable in the
  degree (section 6.6) and the limit 1 is derived, so that text is incomplete rather than contradicted; nothing in §3.5
  was changed except one added pointer line.
- The pairs log at D = 60 has four scipy `RuntimeWarning` lines (invalid value in `dot`). They come from the first three
  grid points of the e = 0.3 scan (Ŵ = 0.755 to 0.944, far below both roots), where the determinant is finite
  (`merge_roots_nanprobe.py 60 0.3`, `merge_roots_nanprobe.log`); the other scans were not probed.
- The scans take the roots of an even-sector determinant on an 80- or 120-point grid; two roots closer than a grid step
  would be missed. The scan insists on exactly two even roots and stops otherwise, which it did where the pair is absent
  (R3a).
- Not done: the order-4 coefficient; D between 40 and 60 and above 80; the e = 0.9 and e > 1 pairs beyond printing; a
  check of H by an independent route (for example the far-zone matching).

## 10. Review (coordinator, 2026-12-17)

Merged into main as 4c353be (`--no-ff` of 5a1edef). The branch has 9 commits under the normal identity. Its 33 files are
all under `notes/wormhole_largeD/general/`, and `RESULTS.md` gains only the dated pointer in §3.5.

Rerun on the Mac (`.venv` Python, `OMP_NUM_THREADS=1`, `nice -n 10`, from this directory):

| Command | Exit | Against the committed log |
|---|---|---|
| `merge_scaled.py` | 0 | 39 ok, 0 FAIL; equal to `merge_scaled.log` apart from timings (16 s here, 56 s on the Pi) |
| `merge_scaled.py --mutate=integral` | 1 | fires (I₂ check off by 3.46); equal to `merge_scaled_mutate_integral.log` apart from timings |
| `check_results.py` | 0 | PASS |

Spot check, by hand: w₀ = 1 ± √(1 − e) gives w₀ = 2 and 0 at e = 0 (the uncharged rate Ŵ² ≈ 2(D − 3) and the zero mode),
and 1 − 1/(D − 2) at D = 80 differs from the reading 0.98717369 by about 6e-6, which is c₂/78² with c₂ near the
remainder column's −0.035.

Not reviewed independently: `merge_scaled.py`'s `ladder` check compares the order-2 closed form with a quadrature of
the same F₂ the derivation uses, so an error in F₂ would pass it. The merge limit and c₁ = −1 therefore stay *proved (by
hand), conditional on H*, until #614. The declared R4 failure stands; #613 measures the reading scatter that caused it.

Follow-ups: #613 (reading scatter, more D, the declared refit), #614 (independent derivation and a far-zone test of H),
#615 (c₂ at order 4 and the e = 0.7 R3 failure). The D = 4 small-ε₂ power is noted on #611.
