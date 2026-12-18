# Ghost admixture at Choptuik's threshold in 1+1: design and pass rules (#45)

Written 2026-12-17 on rpi5-ubuntu, before any run of record. Branch `wip/i45-ghost-admixture`, cut from origin/main
07fdbc9. Raw output goes to negative-mass-raw, folder `I45-rpi5/`. Results are added after §11 in later commits; §1 to
§10 are not edited after the design commit except to correct a mistake, and any correction is listed in §11.

Adapted from choptuik-large-d (CLD) `solver/matter/ell_collapse.py` at commit
8524d1aedb531563682f0efda6ad9eb5dd640714 (sha256 4f4b876baf08ee47c7246b3a206e6110dde0b13950e90f62009e7208476ca83e),
ℓ = 0. CLD's checkout is read, never changed.

## 1. Question

[`critical_ghost.md`](../critical_ghost.md) §4 item 3 says a ghost admixture should be irrelevant at Choptuik's
threshold, from a linear analysis of the critical solution, and that no evolution has tested it. This note fixes an
evolution test. Claims under test, for a normal (ε = +1) plus a ghost (ε = −1) massless scalar in D = n + 2, ℓ = 0:

1. The critical exponent γ and the echoing period Δ equal the pure-normal values.
2. The ghost energy at horizon formation, relative to the black hole's, falls like δ^(2|μ|γ), δ = |p − p\*| / p\*, where
   μ < 0 is the decay rate of the ghost-sector perturbation of Choptuik's solution.
3. The sphere where m first reaches 1 is a black-hole horizon (T₊₊ > 0), not a throat (T₊₊ < 0).

Reference values. γ and Δ are from CLD `all_values.csv` at 8524d1a, rows `gamma,l0 scalar field,D` (lines 2557 and
2561) and `Delta,l0 scalar field,D` (lines 43 and 47); μ and 2|μ|γ are from
[`notes/wormhole_next.md`](../wormhole_next.md) §1.3 (table rows D = 4, 5), also in `notes/wormhole_next/ghost_mu.jsonl`.
The same numbers are in `admix_analyze.REF`.

| D | γ | Δ | μ | 2\|μ\|γ |
|---|---|---|---|---|
| 4 | 0.37396071598076647 | 3.445452402227821 | −0.3651202372 | 0.2731 |
| 5 | 0.41312693606744594 | 3.2217019446266639 | −0.4430361582 | 0.3661 |

CLD's own error entries (4e-9 on γ(4), 1.1e-22 on Δ(4), 2.2e-20 on Δ(5), none on γ(5)) belong to its method and are far
below anything an evolution on this machine reaches. They are not used as tolerances.

## 2. Equations and changes from `ell_collapse.py`

Polar-areal gauge ds² = −α² dt² + a² dr² + r² dΩ_n, central slicing α(t, 0) = 1 (t is the central proper time),
normalization G_ab = 2n Σᵢ εᵢ (∂ₐφᵢ ∂_bφᵢ − ½ g_ab (∂φᵢ)²). Both fields obey □φ = 0; ε enters only through the
stress tensor. With c = α/a, fields χᵢ, Xᵢ = χᵢ,r, Pₜᵢ = (a/α) χᵢ,t (i = 0 normal, i = 1 ghost):

```
χ_t = c Pt        X_t = (c Pt)_r        Pt_t = r^-n (r^n c X)_r          (each field; no ε)
K   = r Σ ε (X² + Pt²)               w = r^(n-1) (1 - 1/a²)
w_r + 2 K w = 2 r^(n-1) K            i.e.  w_r = 2 r^n Σ ε (X² + Pt²) / a²     (Hamiltonian constraint)
(ln α)_r = K + (n-1)(a² - 1)/(2r)                                              (slicing condition)
a_t / a = 2 r c Σ ε Pt X                                                       (momentum constraint)
```

The momentum constraint is not used in the evolution. It is a residual check (§6). m = 1 − 1/a² and a marginally trapped
sphere is m = 1. D = 4 is n = 2 and D = 5 is n = 3.

Changes from `ell_collapse.py` (everything not listed is the same code: grid r = L sinh(x/L) with uniform dx, second
order differences with Evans differencing at the origin, RK4, Kreiss–Oliger dissipation eps = 0.5, outgoing condition at
r_max = 30, CFL step cfl = 0.3 recomputed every step, status rules, black-hole flag at max m ≥ 0.9999, dispersal rule):

1. Two fields. Arrays have shape (2, N). ε enters the Hamiltonian constraint (`eh`) and the slicing condition (`es`) as
   separate switches so that each can be broken on its own. The ε-free field equations are unchanged.
2. ℓ = 0 only. The ℓ terms, `L` and `l` arguments and the χ² terms are dropped. The power table `pw` has the
   rows CLD's `evolve` takes at ℓ = 0; rows 1 to 3 are singular at r = 0 and multiply zero fields, so they are set to 0
   there (bit-identical to CLD: check `cld`, which builds the same table for CLD's `evolve`).
3. Initial data: a ghost Gaussian is added to CLD's normal Gaussian (§3).
4. `dt_floor_rel` is 1e-7, not CLD's 1e-3. At B = 0.08, dx = 1e-3 the two floors give bit-identical p\* (dev files
   `fl_1e-3.jsonl`, `fl_1e-7.jsonl`: p\* = 0.19499561192933468 in both, 33 evaluations each). The lower floor lets a
   collapse run on to a larger peak max m (0.998 against 0.972 at p = 0.2125, same files), so more thresholds of
   §4.5 are reached; near p\* the peak is still only about 0.92, so the horizon fits use runs further out.
5. Added status 3 (step cap 4e7 steps). A run with status 3 stops the driver (exit 2).
6. Added outputs: peak ρ_c = Σ ε Pt(0)² over time, max Pt_N(0)² and Pt_G(0)², the extrema times of χ_N(0, t), the
   momentum residual (§6), and the full state at the first step where max m reaches each of 0.5, 0.9, 0.99, 0.999.
7. Mutation switches (§6), off by default and bit-neutral.

Collapse means status 1 (max m ≥ 0.9999) or status 2 (dt below the floor). The code cannot tell a black-hole horizon
from a throat ([#46](https://github.com/nmoinvaz/negative-mass/issues/46), #39), so a collapse flag alone is not a
horizon. Claim 3 and the T₊₊ sign in §4.6 address this.

## 3. Families

Time-symmetric Gaussians, both with Pt = 0 at t = 0:

```
normal   χ_N = p exp(-((r - 3) / 1)²)         p tuned (bisection)
ghost    χ_G = B exp(-((r - 2) / 0.7)²)       B fixed, centre 2.0, width 0.7
```

The ghost has a different centre and width from the normal shell, as the task asks. B ∈ {0, 0.04, 0.08, 0.12}. A dev scan
at dx = 1e-3 (not kept; the runs of record show it again) found a p\* up to B = 0.16, so the nonzero B are inside the
range where it exists. D = 4 first;
D = 5 uses the same Gaussians with its own B list fixed in a separate commit before any D = 5 run (§8).

Planted family (checks only): the ghost has the normal shell's centre 3 and width 1, so χ_G = (B/p) χ_N.

## 4. Measurements

All in `admix_bisect.py` (driver, one jsonl line per evolution) and `admix_analyze.py` (fits). x = ln δ.

4.1 **p\*** by bisection on collapse (status 1 or 2) in [0.1, 0.4] to relative width 1e-10, about 35 evaluations. p\* is
the midpoint of the final bracket.

4.2 **Ladder** at each (family, dx): δⱼ = 10^(−1.6 − 0.4 j), p = p\*(1 ± δⱼ), both signs, j = 0 … jmax (jmax = 12 at
dx = 2e-4, 16 at 1e-4 and 5e-5). A ladder point on the wrong side of the classification is a misclassification: the
driver exits 1, and a misclassified point inside the resolved window of 4.3 stops the work until the cause is known.

4.3 **γ** from the subcritical runs (status 0). ρ_c = max over t of Σ ε Pt(t, 0)², lc = ρ_c^(−1/2), and
(1/2) ln ρ_c = −γ ln δ + const. A run enters the fit if lc ≥ 25 dx (κ = 25, see §5) and δ ≤ 3e-2. Fits: plain
(y = s x + c) and periodic (adds cos and sin at the period P = Δ/γ in x). **The periodic fit is the primary value**
(fixed here, before data); the plain fit is reported next to it. P uses the measured Δ and CLD's γ.
Supercritical ρ_c is capped by the dt-floor stop and is not used.

4.4 **Δ** from the extrema of χ_N(0, t) (parabola vertex through three steps). Δ = −2 ln[(t₃ − t₂)/(t₂ − t₁)] for
successive extrema, two extrema per echo. CLD's rule: take the prefix of the extrema with shrinking gaps, require at
least 5, and average the second and third triple. The estimate is the mean over the three closest runs on each side of
p\*.

4.5 **Ghost energy at the first marginally trapped sphere.** At the first step where max m ≥ thr, R_h is the first grid
radius with m ≥ thr. Primary thr = 0.99, checks 0.9 and 0.5 (0.999 is stored and rarely reached). Inside R_h,
W_i = ∫ 2 rⁿ (Xᵢ² + Pt_i²) / a² dr (trapezoid), W_N − W_G = w(R_h) = R_h^(n−1) m exactly in the discrete scheme (the
solver's own trapezoid), so the energy-identity residual (`hc` in the code) of about 1e-16 tests the
diagnostic's sign consistency only. The ghost energy
relative to the black hole's is **W_G / w(R_h)** (raw ratio).

*Boost modulus.* (φ_N, φ_G) = (cosh β, sinh β) φ̃ leaves K unchanged, so β is a marginal (λ = 0) modulus of the
critical solution. The raw ratio therefore tends to a constant (sinh² β at the limit), not to zero. Only the
boost-orthogonal remainder fades like δ^(2|μ|γ). With the weight 2 rⁿ / a² on [0, R_h], t_b = ⟨χ_G, χ_N⟩ / ⟨χ_N, χ_N⟩
(the projection of the ghost on the normal field in X and Pt together) and ψ = φ_G − t_b φ_N, then
W_G = t_b² W_N + W_ψ. **The fade test goes on W_ψ / w(R_h)** (fixed before data). The raw ratio and t_b are reported.
Caveat: W_ψ is a difference of nearly equal numbers (§9).

4.6 **T₊₊** = Σ ε (∂₊φ)² with ∂₊φ = (Pt + X)/a, at R_h, for every collapsing run at every reached threshold. T₊₊ > 0 is
a black hole (spacelike horizon), T₊₊ < 0 a throat.

## 5. Resolution rules, error bars, pass rules

**Resolution.** κ = 25: a run enters the γ fit if lc ≥ 25 dx and δ ≤ 3e-2, and a horizon fit if R_h ≥ 25 dx and
δ ≤ 3e-2. From the dx = 4e-4 against 2e-4 ρ_c comparison in the dev runs (`dev/bis_dx4e-4.log`, `dev/bis_dx2e-4.log`), ρ_c
agrees where lc ≥ 25 dx.

**Error bars.** Each quantity gets err = max of the parts below, and the parts are listed beside it.

| quantity | part | kind |
|---|---|---|
| γ, fade slope | least-squares standard error (independent scatter assumed) | statistical |
| γ, fade slope | spread of the slope over fit windows with 0.5 decade cut from one or both ends | spread over fit choices |
| γ, fade slope | \|value(dx) − value(neighbor dx)\|, neighbor = next finer dx (next coarser for 5e-5) | resolution |
| fade slope | \|value(thr 0.99) − value(thr 0.9)\| | spread over threshold choice |
| Δ | range of the Δ values over the (up to six) closest runs | spread over runs |
| Δ | mean over those runs of half the difference of CLD's two triples | estimator range |
| Δ | \|value(dx) − value(neighbor dx)\|, as for γ | resolution |

err = ∞ when a fit has no degrees of freedom. None of these is a rigorous enclosure.

**Rates of the rules on planted noise.** `python3 check_admix.py rates --N=100` runs `admix_report.py` on 100 planted
ladder sets (noise 5e-4, wiggle 4 %, B in 0 and 0.08, dx in 1e-4 and 5e-5) with no real effect. A correct estimator is
then expected to flag a rule at about the rate its error bar implies. Measured (`dev/mut2/rates.log`): R1 flagged in
7 of 100, R3 in 8 of 100, R2 and R4 in 0. With γ(B > 0) scaled by 1.01, R3 flags 100 of 100. The error bars are
therefore a little tight for R1 and R3 (a one-in-twelve false alarm on each), not loose. A flagged R1 or R3 is
reported as *not met* with its numbers and these rates beside it. The rule and its window are not changed afterwards.

**Pass rules** (D = 4; D = 5 uses the D = 5 reference values), evaluated at the finest dx (5e-5) with the parts above:

| id | rule | status word when met |
|---|---|---|
| R1 | control (B = 0): \|γ − 0.37396071598\| ≤ err(γ), and the same at dx = 1e-4; ≥ 5 decades of δ in the fit at 5e-5 | numerical evidence |
| R2 | control (B = 0): \|Δ − 3.4454524022\| ≤ err(Δ), and the same at dx = 1e-4 | numerical evidence |
| R3 | admixture: for each B > 0, \|γ(B) − γ(0)\| ≤ √(err(B)² + err(0)²), same for Δ, at 5e-5 and at 1e-4 | numerical evidence |
| R4 | fade: for each B > 0, \|s − 0.27308\| ≤ err(s), s the periodic-fit slope of W_ψ / w against δ, ≥ 4 decades resolved at 5e-5, all W_ψ > 0 in the window | numerical evidence |
| R5 | T₊₊ > 0 on every collapsing run at every reached threshold; any T₊₊ ≤ 0 is reported with its p and δ | numerical evidence |

R1 and R2 gate the rest. The B = 0 runs go first (dx = 2e-4, then 1e-4). If R1 or R2 fails at dx = 1e-4 with the error
including the 2e-4 comparison, no B > 0 run starts until the cause is known. No threshold is changed to make a rule pass.
A rule that is not met is reported with its numbers as *not met*. A rule whose fit has too few resolved points, fewer
decades than R1 or R4 ask for, an infinite error part (no neighbor dx, no degrees of freedom) or no collapsing
threshold is *undetermined*, not met. `admix_report.py` exits 1 for any *not met*, 3 for *undetermined* with none
*not met*, 0 when all are met.
Claims 1 to 3 inherit the status word of the rules that bear on them. Nothing here is *proved*, *certified* or
*checked symbolically*. R1 to R5 are evaluated by `admix_report.py`, written and mutation-checked before the first
ladder of record finishes; this section is the authority if the two differ.

## 6. Checks and mutations (`check_admix.py`)

Each check exits 1 when it fails and has `--mutate=NAME`, which breaks one input on purpose. Mutation names of the
solver are in `admix.MUT`: `ghostsign_ham` (ghost sign flipped in the Hamiltonian constraint only), `ghostdrop_slice`
(ghost term dropped from the slicing condition), `ghostsign_slice` (ghost sign flipped in the slicing condition only),
`ghost_speed` (ghost field propagates 0.1 % too fast), `lapse_coeff` and `ham_coeff` (the slicing and Hamiltonian
sources scaled by 1 + 1e-6). Estimator mutations: `period`, `window`, `gamma_plant`, `tpp_sign`, `psi_input`.

| check | what it tests | pass rule | mutations that must fire | known not to fire, and why |
|---|---|---|---|---|
| `cld` | B = 0 equals `ell_collapse.py` at ℓ = 0, n = 2 and 3, dx = 2e-3, t = 3, same grid and data. Shares machinery: **not independent** | max \|diff\| ≤ 1e-13 on χ, X, Pt, same status and t | `lapse_coeff`, `ham_coeff` | the ghost mutations (B = 0, ghost field is zero) |
| `equiv` | Proportional data (ghost = (B/p) normal) must run exactly like one normal field p′, p′² = p² + ε_G B², at dx = 1e-3, p′ = p\*₀(1 + d), d = ±1e-3 and ±1e-4 (p\*₀ = 0.18536889422684907 from the B = 0 bisection at that dx), B = 0.05 and 0.15, hyperbola and circle. No bisection | equal status and step count, \|Δt\| and \|Δpeak\| ≤ 1e-9 | `ghostsign_ham`, `ghostdrop_slice`, `ghostsign_slice`, `ghost_speed` | `lapse_coeff`, `ham_coeff` (they act on both runs equally) |
| `planted` | p\*(B) through the bisection at dx = 1e-4, Lg = 0.0125 (4e-4 and 1e-3 failed, §10 D4 and D6): hyperbola p\*² = p\*₀² + B² (ε_G = −1) and circle p\*² = p\*₀² − B² (ε_G = +1), B = 0.05, 0.10, 0.15 | relative error ≤ 5e-8 (five times the bisection tolerance 1e-8, unchanged since the first run) | `ghostsign_ham`, `ghostdrop_slice` | the other ghost mutations are covered by `equiv` |
| `constraint` | momentum-constraint residual of the evolved fields at dx = 4e-3, 2e-3, 1e-3 (p = 0.12, B = 0.06, t ≤ 4), normalized by the largest \|M\|. Independent of the update of a (which uses the Hamiltonian constraint) | observed order between 1.6 and 2.4, finest residual ≤ 5e-3 | `ghostsign_ham`, `ghostsign_slice` | `ghost_speed` (1e-3), `lapse_coeff`, `ham_coeff` (1e-6): below the residual's resolution |
| `diag` | at the m = 0.99 sphere of a proportional run: `hc` ≤ 1e-9, raw ratio = B²/(p² − B²) to 1e-9, W_ψ/w ≤ 1e-9, t_b = B/p to 1e-6, T₊₊ > 0; synthetic snapshots with known T₊₊ (negative and positive) and with known t_b and W_ψ (from `scipy.integrate.quad`, not the trapezoid) | as stated | `ghostsign_ham`, `tpp_sign`, `psi_input` | `ghostsign_slice`, `ghostdrop_slice` (the identities hold for any slicing) |
| `fits` | the γ, fade-slope and Δ estimators on planted ladders with the same code path: three seeds each, 4 % log-periodic wiggle at P = Δ/γ, noise 5e-4, truth γ and 2\|μ\|γ of D = 4 | fit within its err of the truth, err ≤ 0.01; Δ to 1e-9; prefix rule keeps 6 of 7 | `period`, `window`, `gamma_plant` | none |
| `report` | `admix_report.py` on synthetic ladder files with the real record keys (`synth_file`): B = 0 and B = 0.04, 0.08 at dx = 1e-4 and 5e-5, planted γ, Δ, fade slope 2\|μ\|γ and t_b, noise 5e-4, 4 % wiggle. Then the seam test: the real driver at dx = 4e-3 (B = 0.04, tol 1e-4, ladder jmax 3) must write the same key sets as `synth_file` (cfg, result, evaluations, hz) and `admix_report` must read it | all of R1 to R5 met on the plant, and the seam test passes | `plant_gamma`, `plant_Delta`, `plant_fade`, `plant_tpp`, `plant_control`, `one_dx`, `seam_key` | none |

A mutation that fires nowhere would mean the checks cannot see that error. Then work stops. The observed matrix
(which mutation fired in which check) is a results table in a later section, with exit codes.

*Independence.* `cld`, `equiv` and `planted` use the solver itself, and `equiv` and `planted` share its constraint
solver and update with the one-field path they are compared against. They are independent of the ghost-specific lines
(signs, slicing, speed), which are what the mutations break. `constraint` shares the fields but not the update of a.
`diag`'s synthetic parts take their expected values from `scipy.integrate.quad`, which shares no code with the
trapezoid sums of `horizon_diag`. `fits` runs the same estimators on planted data. No check
shares nothing with the solver: there is no second code for the full problem.

## 7. Pilot, cost, plan

**Pilot.** One bisection of B = 0 at dx = 1e-4, Lg = 0.0125, tol 1e-10, bracket [0.1, 0.4], no ladder, launched
detached, timed (`admix_bisect.py --B=0 --dx=1e-4 --Lg=0.0125 --tol=1e-10`). Lg is proportional to dx at dx/Lg = 0.008, so
the grid is refined at the origin and the grid next to the shell stays as at dx = 4e-4, Lg = 0.05 (CLD's default).
Stop condition: the pilot is stopped (by exact PID) if it passes 2 h of wall time, or on a step cap. The pilot gives the
mean wall time of a collapsing evaluation t_c and a non-collapsing one t_s from its last ten evaluations.

**Projection.** t(dx) = t_pilot × (1e-4 / dx), because the cost scales as 1/dx: Lg ∝ dx keeps N almost constant
(it grows only logarithmically) while the step count grows as 1/dx. Measured, 2 processes running:

| dx | Lg | N | collapsing run | subcritical run |
|---|---|---|---|---|
| 4e-4 | 0.05 | 887 | 10 s | 18 s |
| 2e-4 | 0.025 | 974 | 21 s | 39 s |

and a 28-evaluation bisection to tol 1e-8 took 387 s at 4e-4 and 798 s at 2e-4
(`dev/bis_dx4e-4.log`, `dev/bis_dx2e-4.log`).

```
wall ≈ (1/2) Σ over (family, dx) of [ n_c t_c(dx) + n_s t_s(dx) ]
n_c = n_s = 18 + (jmax + 1)           bisection evaluations plus the ladder, half on each side
```

(1/2) is for two processes. With one process, the wall time equals the CPU sum. If the projected wall time for the full
plan exceeds 48 h of Pi time, work stops after the pilot and the cost and a reduced plan are reported. The reduced plan
is B ∈ {0, 0.08} at dx = 2e-4 and 1e-4 with jmax = 12.

**Plan (D = 4).** Four families (B = 0, 0.04, 0.08, 0.12) at dx ∈ {2e-4, 1e-4, 5e-5} (Lg = 0.025, 0.0125, 0.00625).
Each (family, dx) is one job: bisection at tol 1e-10 then the ladder, with the run states of the ladder written to
`--rundir` as npz. Order: B = 0 at 2e-4 and 1e-4, the R1/R2 gate, then B = 0 at 5e-5, then B = 0.08, 0.04, 0.12 at each dx.
Estimated 15.4 CPU hours, about 8 h wall with two processes, from the dev timings; the pilot replaces the estimate.

**Planted check of record.** `check_admix.py planted --dx=1e-4 --Lg=0.0125` is 7 bisections (B = 0, three hyperbola, three
circle) at about 1600 s each, 3.1 CPU hours, and its two mutations (`ghostsign_ham`, `ghostdrop_slice`, `--Bs=0.10`, same
output directory, one hyperbola and one circle bisection each) add 4 bisections, 1.8 CPU hours. It runs on the second
process beside the pilot, so the whole project is about 20 CPU hours, about 10 h wall. This is inside the 48 h.

**Launch rules.** At most 2 processes, each `nice -n 10`, `OMP_NUM_THREADS=1`. The second starts only when the
15-minute load is below 4 (CLD's processes count). Jobs are launched detached (`setsid nohup`) and write one jsonl
line per evolution, so a restart replays the finished evaluations. Nothing is stopped because of memory use; memory
is only reported. A process is stopped only by its exact PID.

## 8. D = 5

D = 5 runs if D = 4 meets R1 and R2 and the check `cld` passes at n = 3 and time allows within the 48 h. It uses n = 3,
the same Gaussians and the same rules with γ = 0.41312693607, Δ = 3.2217019446 and 2|μ|γ = 0.3661. The bracket for p\*
and the B list are not known: a dev scan at dx = 1e-3 finds them, and they are committed in a separate step before the
first D = 5 run of record. If D = 4 does not meet its controls, D = 5 is recommended, not run.

## 9. Limits

- Three nonzero B at D = 4 (D = 5 fixes its own list), one ghost geometry, two values of D. A result is about these.
- The resolved window is set by lc ≥ 25 dx. At dx = 5e-5 it is about 6 decades of δ; at 2e-4 it is shorter than the
  5 decades R1 asks for, so 2e-4 is a convergence point only.
- W_ψ is a small difference of two nearly equal energies (in a dev run, not kept, it changed by a factor of 14 between
  thr 0.9 and 0.99 at δ = 0.01). R4 can come out *undetermined*, and that would be the result.
- The bisection p\* is the boundary of the discrete classification. Near p\* the classification is not monotone at
  dx = 1e-3 and 4e-4 (§10, D4 and D6), so p\* from a bisection depends on its path at the 1e-6 level there. It is
  monotone on a 25-point scan at 2e-4; finer dx is not scanned before the pilot. The ladders carry the
  misclassification stop of 4.2, and `planted` (§6) measures the path dependence at the record dx.
- A throat and a horizon are told apart only by the T₊₊ sign at the sphere, not by tracing the future of the sphere.
- The fits assume independent scatter for the standard error; the spread over windows is the honest part.

## 10. Dev findings that shaped the design

All in RAW `I45-rpi5/dev/` (copied from the scratchpad), none are runs of record.

- D1. B = 0 equalled `ell_collapse.py` at ℓ = 0 bit for bit (max difference 0.0) in an early dev run, not kept; the
  check `cld` repeats it.
- D2. The dt floor does not change classification (item 4 of §2).
- D3. p\*₀ at dx = 4e-4 (Lg = 0.05) is 0.1850259447470307 and at 2e-4 (Lg = 0.025) is 0.18502594139426945, a relative
  difference of 1.8e-8.
- D4. **The first planted run failed.** `check_admix.py planted` at dx = 1e-3, Lg = 0.05 (the cheap setting), three
  hyperbola and three circle points: three of six exceeded the 5e-8 bound, by 1.1e-6 to 5.2e-6
  (`dev/planted_dx1e-3_failed/check.log`). Cause: at that resolution the classification is not monotone near p\*.
  `dev/equiv.py` (log `dev/equiv_dx1e-3.log`) ran the proportional data and the one-field data at 18 points: χ_N
  equal to 2.9e-15 at scale 0.116 at t = 3, identical status and step count at every point, and a dispersal at
  p\*₀(1 + 1e-6) between collapses at 3e-7 and 3e-6.
  The bisection from two brackets lands on different roots of a non-monotone function. The ghost sector is not the
  cause. The bound stays at 5e-8. The `equiv` check (no bisection) was added, the `planted` bisections moved to
  dx = 4e-4 where D3 shows agreement to 1.8e-8 (that move failed too, D6), and §4.2 got the misclassification stop.
- D5. The sizing run with the driver at dx = 4e-4, tol 1e-8 reproduced D3's p\* bit for bit (415.7 s with two processes,
  30 evaluations, dt floor 1e-3 as the driver then defaulted; the driver now defaults to 1e-7).
- D6. **The planted run failed at dx = 4e-4 too**: five of six points passed (1.7e-9 to 2.0e-8) and the hyperbola
  at B = 0.05 failed at 1.52e-6 against the bound 5e-8 (`dev/planted_dx4e-4_failed/check.log`, 3054 s). Cause: the same
  non-monotone window as D4. `dev/same_pprime.py` runs the B = 0.05 ghost data and the B = 0 data at the same p′ (7 records
  between p′/p\*₀ − 1 = +1.42e-6 and +1.69e-6): status, t, peak and step count agree to every printed digit in all 7
  (`dev/same_pprime.log`), including four dispersals followed by collapse from +1.6385e-6. The B = 0 bisection ended at p\*₀
  (dispersal at +1.0e-8 and +1.47e-8 above it in the scan below, collapse from +2.15e-8) and the B = 0.05 bisection at
  the switch near +1.63e-6. The ghost sector is
  not the cause, and the bound stays at 5e-8.
  `dev/scan_islands.py` (B = 0, 25 points p\*₀(1 + ε), ε = 1e-8 … 1e-4 at six per decade, table by `dev/islands_table.py`,
  `dev/islands/table.txt`) gives, for the points that dispersed:

  | dx | dispersal at ε |
  |---|---|
  | 1e-3 | 6.81e-07, 1.00e-06, 1.47e-06 |
  | 4e-4 | 1.00e-08, 1.47e-08, 1.47e-06 |
  | 2e-4 | none |

  The window narrows with dx. At 2e-4 the collapse time at ε = 1.47e-6 is still off the smooth trend (3.8260 against
  3.8246 at 1.0e-6 and 3.8227 at 2.15e-6, `dev/islands/dx2e-4.jsonl`), so a feature at ε ≈ 1.5e-6 is present at all three
  dx and its cause is not known. dx = 1e-4 and 5e-5 are not scanned before the pilot; the ladder of 4.2 has points at
  δ = 1.0e-6 and 2.5e-6, and a misclassified one stops the work. The `planted` check is rerun, unchanged (bound, B list,
  both families, estimator), at dx = 1e-4, Lg = 0.0125, because 1e-4 is the finest dx the pilot times and is a record
  dx. If it fails there it is reported as not met with the cause above, and not moved to a coarser or easier case.
- D7. Two bugs in the checks themselves, found and fixed before any run of record: `equiv` used the wrong sign in
  p′ = √(p² − ε_G B²) for the circle (the check failed unmutated, `dev/mut/equiv_void_signbug.log`), and `cld` passed
  CLD's dt floor 1e-3 to CLD and 1e-7 to `admix.run`, which stops the collapse at a different t, and its mutation runs
  crashed on a numba cache load (`dev/mut/cld_void_floor_mismatch_and_cache_crash.log`). Both logs are void and kept.
  The valid logs are `dev/mut/*.log` and `dev/mut2/*.log`. `report` has a seam test (§6) so that its synthetic files cannot drift from the
  driver's record keys.

## 11. Corrections after the design commit

None yet.
