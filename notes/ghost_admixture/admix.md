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

Item 1 corrects a prediction in §6; items 2 to 8 are events and results that differ from what the design expected. §1 to
§10 are otherwise as committed.

1. §6, row `equiv`, last column: `lapse_coeff` and `ham_coeff` are listed as silent ("they act on both runs equally").
   They fire (exit 1). `check_equiv` runs its one-field reference without the mutation, so the 1e-6 scaling acts on the
   ghost run only. The prediction was wrong. The check is not weakened, and no threshold or mutation was changed.
2. §7 projected about 20 CPU hours for the project. Observed 25.8 CPU hours (§12.1).
3. `planted` at dx = 1e-4 is not met: circle B = 0.15 misses by 5.16e-8 against the bound 5e-8 (§12.3). §10 D6 said a
   miss would be reported and the check not moved; it was neither moved nor loosened.
4. R2 is not met at B = 0 (§12.5). The B > 0 jobs started after the per-triple table of B = 0 (`admix_delta_triples.py`)
   had shown the cause, a transient in triple 2, as §5 requires. The rule and the estimator are unchanged.
5. §4.2: the ladder point δ = −1e-8 of B = 0.08 at dx = 1e-4 was misclassified (collapsed). It is outside the resolved
   window, so the stop rule does not apply. It enters no fit; that job exited 1 (§12.1).
6. The first run of the wrong-map control of `dev/same_pprime_planted.py` (post hoc, §12.3) crashed on p′² < 0. The
   script now skips such points and the control was rerun; the crashed output was moved to Trash. The unmutated run used
   the earlier version of the script, which differs only by that skip.
7. Two runs have many late extrema of χ_N(0, t): 103 (B = 0, dx = 1e-4, δ = −1e-8 side) and 95 (B = 0.12, dx = 1e-4,
   same rung) against 5 to 9 elsewhere. Δ uses the first extrema only and the two runs' triple values continue the trend
   of their neighbors (`$RAW/results/delta_triples_all.md`). The cause of the extra extrema was not investigated.
8. The planted noise of the check `fits` (5e-4) is far below the real scatter of W_ψ / w (residual rms about 0.7 in ln
   units), so the planted check of the fade fit does not exercise the real scatter (§12.5).

## 12. Results, D = 4

Run 2026-12-17 to 2026-12-18 on rpi5-ubuntu from the design commit 1c9f59c and the code of d5cc56f (`admix.py`,
`admix_bisect.py`, `admix_analyze.py`, `admix_report.py`, `check_admix.py`, unchanged since). Raw output is in
negative-mass-raw `I45-rpi5/` (folder README lists every file). Tables below are copied from files in that folder; the
command that makes each one is given under it and runs from this directory with `RAW=<path of
negative-mass-raw>/I45-rpi5`.

### 12.1 Jobs and exit codes

Twelve (B, dx) jobs, each a bisection to relative width 1.7e-11 plus the ladder of 4.2. Exit code of each:

| B | dx = 2e-4 | dx = 1e-4 | dx = 5e-5 |
|---|---|---|---|
| 0 | 0 | 0 | 0 |
| 0.04 | 0 | 0 | 0 |
| 0.08 | 0 | 1 | 0 |
| 0.12 | 0 | 0 | 0 |

`B0.08_dx1e-4` exited 1: its ladder point δ = −1e-8 (p = p\*(1 − 1e-8)) collapsed (status 2). That is outside the
resolved window (δ ≥ 3.98e-7 at dx = 1e-4), so the stop rule of 4.2 does not apply. The point is left out of the Δ
ladder by `ladder_points` and enters no fit. This is the non-monotone classification near p\* described in §9 and D6,
here at a relative offset of 1e-8 from a p\* that differs by 1.9e-8 (relative) between dx = 5e-5 and 1e-4.

Cost, from the "wall" field of every evaluation (`python3 admix_cost.py $RAW`), one process per run:

| group | evaluations | CPU hours |
|---|---|---|
| D = 4 families | 808 | 19.47 |
| planted, unmutated | 209 | 3.88 |
| planted, mutated | 119 | 2.42 |
| total | 1136 | 25.77 |

The pilot (B = 0, dx = 1e-4, 36 evaluations, 0.65 h) timed 48.0 s per collapsing and 86.9 s per non-collapsing
evaluation and projected 18.1 CPU h for the four families and 7.1 CPU h for the planted check (`pilot/projection.txt`).
Observed: 19.47 and 6.30 (unmutated plus mutated). The families came out +7.6 % over the projection, the planted check
−11.3 %.

### 12.2 Checks and mutations, from the committed code

`controls/run_controls.sh` ran 36 (check, mutation) pairs of §6 from the committed code, one process at a time. The
three `planted` rows are from the planted run of record (§12.3), which is too long to repeat. `python3
admix_controls_md.py $RAW` reads the exit codes and prints the table, with the expected value from §6 beside the
observed one; it exits 1 on any MISMATCH.

| check | mutation | expected | exit code | observed |
|---|---|---|---|---|
| `cld` | none | pass | 0 | pass |
| `cld` | lapse_coeff | fires | 1 | fires |
| `cld` | ham_coeff | fires | 1 | fires |
| `cld` | ghostsign_ham | silent | 0 | silent |
| `equiv` | none | pass | 0 | pass |
| `equiv` | ghostsign_ham | fires | 1 | fires |
| `equiv` | ghostdrop_slice | fires | 1 | fires |
| `equiv` | ghostsign_slice | fires | 1 | fires |
| `equiv` | ghost_speed | fires | 1 | fires |
| `equiv` | lapse_coeff | silent | 1 | fires MISMATCH |
| `equiv` | ham_coeff | silent | 1 | fires MISMATCH |
| `planted` | none | pass | 1 | fails declared NOT MET |
| `planted` | ghostsign_ham | fires | 1 | fires |
| `planted` | ghostdrop_slice | fires | 1 | fires |
| `constraint` | none | pass | 0 | pass |
| `constraint` | ghostsign_ham | fires | 1 | fires |
| `constraint` | ghostsign_slice | fires | 1 | fires |
| `constraint` | ghost_speed | silent | 0 | silent |
| `constraint` | lapse_coeff | silent | 0 | silent |
| `constraint` | ham_coeff | silent | 0 | silent |
| `diag` | none | pass | 0 | pass |
| `diag` | ghostsign_ham | fires | 1 | fires |
| `diag` | tpp_sign | fires | 1 | fires |
| `diag` | psi_input | fires | 1 | fires |
| `diag` | ghostsign_slice | silent | 0 | silent |
| `diag` | ghostdrop_slice | silent | 0 | silent |
| `fits` | none | pass | 0 | pass |
| `fits` | period | fires | 1 | fires |
| `fits` | window | fires | 1 | fires |
| `fits` | gamma_plant | fires | 1 | fires |
| `report` | none | pass | 0 | pass |
| `report` | plant_gamma | fires | 1 | fires |
| `report` | plant_Delta | fires | 1 | fires |
| `report` | plant_fade | fires | 1 | fires |
| `report` | plant_tpp | fires | 1 | fires |
| `report` | plant_control | fires | 1 | fires |
| `report` | one_dx | fires | 1 | fires |
| `report` | seam_key | fires | 1 | fires |
| `rates` | none | pass | 0 | pass |

Two rows differ from §6 and are corrections (§11, items 1 and 3): `equiv` with `lapse_coeff` and `ham_coeff` fires where
§6 predicted silence, and `planted` unmutated fails. Every mutation that §6 requires to fire fired, and every case that
§6 calls silent was silent apart from those two.

### 12.3 Planted p\*(B) (check `planted`, dx = 1e-4, Lg = 0.0125)

The ghost field is proportional to the normal one, so the exact p\*(B) is known: p\*² = p\*₀² ∓ B² (hyperbola for ε_G =
−1, circle for ε_G = +1), p\*₀ from the B = 0 bisection of the same run. Bound 5e-8, set in the design and not changed.

| plant | B | p* measured | p* exact | rel. error | bound | result |
|---|---|---|---|---|---|---|
| hyperbola | 0.05 | 0.1916627191 | 0.1916627220 | 1.49e-08 | 5e-08 | PASS |
| hyperbola | 0.1 | 0.2103202291 | 0.2103202296 | 2.57e-09 | 5e-08 | PASS |
| hyperbola | 0.15 | 0.2381902583 | 0.2381902580 | 1.39e-09 | 5e-08 | PASS |
| circle | 0.05 | 0.1781420755 | 0.1781420753 | 1.18e-09 | 5e-08 | PASS |
| circle | 0.1 | 0.1556746575 | 0.1556746575 | 2.30e-10 | 5e-08 | PASS |
| circle | 0.15 | 0.1083263485 | 0.1083263541 | 5.16e-08 | 5e-08 | FAIL |

**Not met: circle B = 0.15 misses by 3 % of the bound (5.16e-8 against 5e-8).** Five of six points pass. The two
mutations of §6 give errors of 3.5e-2, 5.5e-3 (`ghostsign_ham`) and 1.1e-1, 1.7e-1 (`ghostdrop_slice`) and fail as
required (`planted/mutations_table.md`). The cause is the non-monotone classification near p\* (§9, D4, D6): over the
313 distinct evaluations of the pilot, the B = 0 job at dx = 1e-4 and the seven planted bisections, each mapped to the
equivalent normal amplitude p′ (`dev/union_dx1e-4.py`, log `dev/union_dx1e-4.log`), the lowest p′ that collapsed is
1.4391e-8 below p\*₀ (relative) and the highest that dispersed is 4.7189e-11 below it, so the two sets overlap (the
script prints "INVERTED"). The check was not moved to another case and the bound was not changed.

*Post hoc test of that cause* (written after the miss; not part of the design). `dev/same_pprime_planted.py` runs, for
each bisection evaluation of a planted family at dx = 1e-4, the ghost run and the one-field run at p′ with p′² = p² +
ε_G B² and compares status, step count, t and peak (tolerance 1e-9, as `equiv`). `dev/ulp_sensitivity.py` reruns the
one-field case at p′ moved one unit in the last place up and down and asks whether the ghost-versus-normal difference is
within 10 times that change (the factor 10 and the 1e-9 floor were fixed before the run). The wrong-map control uses p′²
= p² − ε_G B² and must fail.

| test | pairs | result |
|---|---|---|
| same p′, ghost against one-field (`same_pprime_planted.py`, tolerance 1e-9) | 12 | status and step count equal in 12; t and peak equal to 1e-9 in 1 |
| one-ulp change of p′ (`ulp_sensitivity.py`) | 12 | ghost difference within 10 times the one-ulp difference in 12; largest ratio 3.7 (t), 6.5 (peak) |
| wrong map p′² = p² − ε_G B², same comparison (must fail) | 10 of 12 (2 skipped) | step count equal in 0, t and peak equal in 0 |
| wrong map, one-ulp test (must fail) | 10 | within 10 times in 0 |

The ghost run and the one-field run end with the same status and step count in all 12 pairs. They agree to 1e-9 in t and
peak in 1 pair. The remaining 11 differ by up to 1.2e-8 in t and 1.7e-7 in peak, and all 12 are within 10 times the
effect of a one-ulp change of p′ (largest ratio 3.7 in t and 6.5 in peak): the near-p\* evolution amplifies a
rounding-size change of the input to that size, and the ghost sector adds nothing beyond it that this test (factor 10)
can see. The wrong-map control fails on all 10 pairs it ran (2 pairs have p′² < 0 and are skipped; the first run of the
control crashed on them and the script was changed to skip them, §11 item 6). This is *numerical evidence* that the miss
is the classification and not the ghost sector. It does not remove the miss from the planted check, which stays not met.

### 12.4 Families

p\*, γ and Δ per (B, dx), from `python3 admix_results_md.py $RAW/results/analyze_B0*_dx*.json` (the error bar here is
the fit's own, the larger of the least-squares standard error and the spread over fit windows, and for Δ the larger of
the spread over runs and the estimator half-range; the neighbor-dx part is in 12.5). γ periodic is the primary value
(4.3), γ from R_h is the same exponent from the horizon radius of the supercritical runs. None is a rigorous enclosure.

| B | dx | p* | bracket width | evals | γ periodic | γ plain | γ from R_h | Δ | decades |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 5e-05 | 0.185025937666 | 1.7e-11 | 70 | 0.3816 ± 0.0084 | 0.3821 ± 0.0079 | 0.3749 ± 0.0020 | 3.3835 ± 0.0582 | 5.60 |
| 0 | 0.0001 | 0.185025941036 | 1.7e-11 | 70 | 0.3841 ± 0.0835 | 0.3840 ± 0.0159 | 0.3732 ± 0.0067 | 3.3831 ± 0.0578 | 4.80 |
| 0 | 0.0002 | 0.185025942521 | 1.7e-11 | 62 | 0.4017 ± 0.1087 | 0.3954 ± 0.0235 | 0.3781 ± 0.0081 | 3.1585 ± 0.3200 | 4.00 |
| 0.04 | 5e-05 | 0.187537533251 | 1.7e-11 | 70 | 0.3817 ± 0.0084 | 0.3822 ± 0.0079 | 0.3752 ± 0.0031 | 3.3850 ± 0.0567 | 5.60 |
| 0.04 | 0.0001 | 0.187537533636 | 1.7e-11 | 70 | 0.3788 ± 0.0395 | 0.3788 ± 0.0162 | 0.3749 ± 0.0078 | 3.3839 ± 0.0557 | 5.20 |
| 0.04 | 0.0002 | 0.187537538211 | 1.7e-11 | 62 | 0.4019 ± 0.1086 | 0.3956 ± 0.0235 | 0.3754 ± 0.0094 | 3.1606 ± 0.3189 | 4.00 |
| 0.08 | 5e-05 | 0.194664357728 | 1.7e-11 | 70 | 0.3819 ± 0.0084 | 0.3824 ± 0.0080 | 0.3758 ± 0.0024 | 3.3887 ± 0.0526 | 5.60 |
| 0.08 | 0.0001 | 0.194664361430 | 1.7e-11 | 70 | 0.3845 ± 0.0832 | 0.3843 ± 0.0160 | 0.3738 ± 0.0067 | 3.3811 ± 0.0479 | 4.80 |
| 0.08 | 0.0002 | 0.194664360172 | 1.7e-11 | 62 | 0.4024 ± 0.1075 | 0.3958 ± 0.0235 | 0.3779 ± 0.0065 | 3.1636 ± 0.3156 | 4.00 |
| 0.12 | 5e-05 | 0.205424315881 | 1.7e-11 | 70 | 0.3821 ± 0.0084 | 0.3827 ± 0.0080 | 0.3757 ± 0.0031 | 3.3938 ± 0.0474 | 5.60 |
| 0.12 | 0.0001 | 0.205424320037 | 1.7e-11 | 70 | 0.3848 ± 0.0841 | 0.3845 ± 0.0160 | 0.3742 ± 0.0072 | 3.3936 ± 0.0473 | 4.80 |
| 0.12 | 0.0002 | 0.205424319129 | 1.7e-11 | 62 | 0.4032 ± 0.1067 | 0.3962 ± 0.0237 | 0.3771 ± 0.0086 | 3.1709 ± 0.3123 | 4.00 |

Fade of W_ψ / w(R_h) against δ (thr 0.99, periodic fit), the raw ratio W_G / w, the boost parameter t_b and the T₊₊
sign:

| B | dx | fade slope of W_ψ/w | fit error | decades | raw W_G/w slope | t_b first, last | W_G/w first, last | T++ signs |
|---|---|---|---|---|---|---|---|---|
| 0.04 | 5e-05 | 0.2029 | 0.1425 | 5.60 | -0.0184 ± 0.0123 | -0.0265, -0.0311 | 0.0008, 0.0010 | [1] |
| 0.04 | 0.0001 | 0.1916 | 0.4789 | 4.80 | -0.0172 ± 0.0891 | -0.0263, -0.0326 | 0.0008, 0.0011 | [1] |
| 0.04 | 0.0002 | 0.1576 | 0.3331 | 4.40 | -0.0130 ± 0.1408 | -0.0265, -0.0318 | 0.0008, 0.0010 | [1] |
| 0.08 | 5e-05 | 0.2026 | 0.1410 | 5.60 | -0.0185 ± 0.0123 | -0.0495, -0.0579 | 0.0029, 0.0034 | [1] |
| 0.08 | 0.0001 | 0.1731 | 0.2835 | 5.20 | -0.0203 ± 0.0397 | -0.0491, -0.0603 | 0.0028, 0.0038 | [1] |
| 0.08 | 0.0002 | 0.1716 | 0.3428 | 4.40 | -0.0126 ± 0.1441 | -0.0494, -0.0595 | 0.0028, 0.0036 | [1] |
| 0.12 | 5e-05 | 0.1959 | 0.1499 | 5.60 | -0.0198 ± 0.0138 | -0.0665, -0.0789 | 0.0051, 0.0063 | [1] |
| 0.12 | 0.0001 | 0.1767 | 0.2954 | 5.20 | -0.0207 ± 0.0408 | -0.0660, -0.0817 | 0.0050, 0.0069 | [1] |
| 0.12 | 0.0002 | 0.1623 | 0.3510 | 4.40 | -0.0142 ± 0.1489 | -0.0665, -0.0807 | 0.0051, 0.0067 | [1] |

Shift against B = 0 at the same dx (paired by side and δ for Δ and its triples; `$RAW/results/results_tables.md`):

| B | dx | p* - p*(B=0) | (p* - p*(B=0)) / B² | γ(B) - γ(0) | runs in common | Δ(B) - Δ(0) | triple 2 | triple 3 |
|---|---|---|---|---|---|---|---|---|
| 0.04 | 5e-05 | 0.002511596 | 1.5697 | +0.00009 | 6 | +0.0014 | +0.0030 | -0.0001 |
| 0.04 | 0.0001 | 0.002511593 | 1.5697 | -0.00535 | 5 | -0.0034 | +0.0029 | -0.0097 |
| 0.04 | 0.0002 | 0.002511596 | 1.5697 | +0.00023 | 3 | +0.0020 | +0.0030 | +0.0011 |
| 0.08 | 5e-05 | 0.009638420 | 1.5060 | +0.00025 | 6 | +0.0052 | +0.0108 | -0.0003 |
| 0.08 | 0.0001 | 0.009638420 | 1.5060 | +0.00036 | 4 | +0.0053 | +0.0108 | -0.0002 |
| 0.08 | 0.0002 | 0.009638418 | 1.5060 | +0.00064 | 3 | +0.0051 | +0.0108 | -0.0006 |
| 0.12 | 5e-05 | 0.020398378 | 1.4166 | +0.00052 | 6 | +0.0102 | +0.0211 | -0.0006 |
| 0.12 | 0.0001 | 0.020398379 | 1.4166 | +0.00070 | 5 | +0.0105 | +0.0211 | -0.0000 |
| 0.12 | 0.0002 | 0.020398377 | 1.4166 | +0.00148 | 3 | +0.0124 | +0.0212 | +0.0035 |

### 12.5 Pass rules (`python3 admix_report.py` on all 12 files; exit code 1; `$RAW/results/report_all.txt`)

| rule | status | numbers |
|---|---|---|
| R1 γ(B = 0) | **met** | dx = 5e-5: 0.38162 ± 0.0084 against 0.37396 (difference 0.0077, within); dx = 1e-4: 0.38414 ± 0.083 (within); 5.60 decades at 5e-5 |
| R2 Δ(B = 0) | **not met** | dx = 5e-5: 3.3835 ± 0.058 against 3.4455 (difference 0.062); dx = 1e-4: 3.3831 ± 0.058 (difference 0.062) |
| R3 γ(B), Δ(B) = B = 0 | **met** | 12 of 12 comparisons (B = 0.04, 0.08, 0.12 at dx 5e-5 and 1e-4); largest γ difference 0.0053 against bar 0.092, largest Δ difference 0.011 against bar 0.075 |
| R4 fade slope | **met**, weak | slopes 0.2029, 0.2026, 0.1959 (B = 0.04, 0.08, 0.12 at 5e-5), errors 0.14, 0.14, 0.15, against 0.27308; 5.60 decades |
| R5 T₊₊ > 0 | **met** | 403 collapsing runs, 1206 thresholds, none not positive |

R2 is not met at both dx. Per-triple values (`python3 admix_delta_triples.py $RAW/results/analyze_B0*_dx*.json`,
`$RAW/results/delta_triples_all.md`) show why: at B = 0, dx = 5e-5, the mean of triple 2 is 3.3253 and of triple 3 is
3.4417 (CLD's value 3.4455). The rule averages them. Triple 2 is 3.3253 at dx = 5e-5 and 3.3252 at 1e-4, and varies by
7e-4 among the runs at one dx, so it is a transient of the data and not noise. Triple 3 is 0.0038 below CLD's Δ on
average, and runs from 3.406 to 3.484 over the runs. That reading is post hoc: the rule, the estimator and the bar are
not changed and R2 stays not met.

R4: the bar is the spread over fit windows (0.14), because the real W_ψ / w is far noisier than the planted noise of the
check `fits` (5e-4): the residual rms of the fit is 0.68 to 0.73 in ln units, with a log-periodic oscillation, and the
plain least-squares error is 0.05. `python3 admix_r4_power.py $RAW/results/analyze_B0.08_dx5e-5.json
$RAW/d4/B0.08_dx5e-5.jsonl` (`$RAW/results/r4_power.txt`, post hoc) plants q = δ^s with the real δ values and
independent noise of the real rms and runs the same fit 2000 times. For s = 0.27308 the test |s_fit − 0.27308| ≤ err
passes in 87 % of runs; for s = 0 it passes in 0.4 to 0.5 % at dx = 5e-5 and in 7 % (B = 0.08) to 30 % (B = 0.04) at
1e-4. That noise is independent, and the real scatter is structured (its fit error is 1.7 to 1.8 times the planted one),
so these rates flatter the test. On the real data the bar is 0.14 and zero lies 0.20 from the slope: 1.4 bars. R4 met
means the fade slope is consistent with 0.273; it does not separate 0.273 from a slower fade or from none.

### 12.6 Claims

| claim | result | status word |
|---|---|---|
| 1. γ and Δ equal the pure-normal values | γ(B) − γ(0) ≤ 5.2e-4 at dx = 5e-5 (0.0053 at 1e-4) and Δ(B) − Δ(0) ≤ 0.010 at 5e-5 (0.011 at 1e-4) for B ≤ 0.12, against bars 0.012 (0.092) and 0.075 (R3); absolute γ at B = 0 within its bar of CLD's (0.0077 against 0.0084); absolute Δ at B = 0 is 0.062 (1.8 %) below CLD's, R2 not met | *numerical evidence* for the equality with the B = 0 run; none for Δ's absolute value |
| 2. Ghost energy relative to the black hole's falls like δ^(2\|μ\|γ) | the raw ratio does not fade (slope −0.018 ± 0.012, boost mode); W_ψ / w fades with slope 0.20 ± 0.14 against 0.273 | *numerical evidence*, weak (1.4 bars from no fade) |
| 3. The first sphere with m = 1 is a horizon, T₊₊ > 0 | 403 runs, 1206 thresholds, all positive | *numerical evidence* (a throat is told apart from a horizon only by the sign at the sphere, §9) |

The shift of p\* with B is large and clean: p\*(B) − p\*(0) = 0.0025116, 0.0096384, 0.020398 for B = 0.04, 0.08, 0.12,
the same to 1e-8 at the three dx, and (p\*(B) − p\*(0)) / B² = 1.570, 1.506, 1.417. Triple 2 of Δ moves with B by
+0.0030, +0.0108, +0.0211 at all three dx (third table of 12.4), triple 3 by less than 1e-3 at dx = 5e-5. The data
cannot say whether that transient shift is the leading irrelevant ghost mode or the dependence of the approach on the
initial data, and this note does not claim either.

### 12.7 D = 5 and the dependence of #617

D = 5 runs only if D = 4 meets R1 and R2 (§8). R2 is not met, so D = 5 was not run and no D = 5 bracket or B list was
scanned. #617 depends on this issue's D = 5 stage and stays blocked on it.

### 12.8 Recommended tasks

1. Fix Δ's estimator before D = 5: plant a transient of the size seen here (triple 2 at −3.5 %, triple 3 within 0.1 %)
   in the planted extrema, show the CLD rule misses it and an estimator from triples 3 and later does not, then rerun D
   = 4 B = 0 at dx = 5e-5.
2. Run D = 5 (n = 3): dev scan for the bracket and the B list at dx = 1e-3, committed first; B = 0 at dx = 2e-4, 1e-4,
   then the families.
3. Test the fade (claim 2) with a larger signal: larger B, or a ghost profile with a smaller projection on the normal
   field, so that W_ψ is larger against its scatter, and a longer resolved δ range from a finer dx (the window is set by
   lc ≥ 25 dx, §9).
4. Scan the classification at dx = 1e-4 and 5e-5 near p\*₀ (the islands of D6 were scanned only at 2e-4 and coarser): a
   bisection that keeps the lowest collapse and highest dispersal would give p\* with a defined error and may clear the
   planted miss.
5. A second ghost geometry and an ℓ = 1 perturbation: the note covers one profile and ℓ = 0 only.

## Coordinator's review

Under review: `wip/i45-ghost-admixture` at 01e22b3, raw `I45-rpi5` at 4390adf84. Every commit is the project's normal
identity, and the branch changes only `notes/ghost_admixture/` and the dated item in `notes/critical_ghost.md` §4. The
design commit 1c9f59c (2026-12-17 23:29) precedes the first run of record (the pilot, raw 562664c13 at 00:10).

- **Rerun on the Mac.** `python3 admix_report.py $RAW/d4/*.jsonl` on the 12 stored ladders exits 1, as on the Pi. Its
  text equals `$RAW/results/report_all.txt` in every value and verdict it prints. The only differences are the last two
  digits of five error-bar parts (about 1e-15 relative), Mac against Pi linear algebra.
- **One check and one mutation.** `python3 check_admix.py equiv` exits 0 (10 s), and its log equals the Pi's except the
  timing line. `--mutate=ghostsign_ham` exits 1 with the same FAIL lines. Two peak values of collapsing runs differ by
  3e-9 (6.543007127 against 6.543007130), cross-machine roundoff in a quantity that grows without bound.
- **The stop rules held.** R2 failed at B = 0. The B > 0 jobs started only after the per-triple table showed the cause
  (the CLD rule averages triples 2 and 3, and triple 2 is 3.5 % low). D = 5 was not run, as §8 requires, so #617 stays
  blocked. The planted miss (circle B = 0.15, 5.16e-8 against 5e-8) is kept as a failure, with its bound unchanged.
  Its cause, the overlap of collapsing and dispersing amplitudes near p\*₀ at dx = 1e-4 (§12.3), is a property of the
  classification, so p\* at that level has no defined error. The γ and Δ fits use only rungs inside the resolved window.
- **Commit titles.** 327afc1 (73 characters) and 57080a9 (79) are over the 72-character limit.
- Follow-ups: the recommended tasks 1 to 5 are filed. Task 2 (D = 5) depends on task 1.
