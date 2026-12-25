# The end state on the A > A\* side of #217's black universes: design and results (#241)

Design note (§0 to §9), written before the build, and the results (§10). #217's code is [evolve.py](evolve.py),
[evolve_potential.py](evolve_potential.py) and [dn.py](../wormhole_evolution/dn.py), all imported unchanged; its findings
are in [evolution.md](evolution.md). The new script is `evolve_endstate.py`. Development scripts and logs:
negative-mass-raw `I241-rpi5/dev`. Status words as in AGENTS.md. **The criteria below were written after development
runs** at c = −1.5 and −1, so they are not blind to what those runs showed (§0).

Notation: ds² = −2e^{−f}dx⁺dx⁻ + r²dΩ². A row is x⁻ = const (an outgoing ray), a column is x⁺ = const (an ingoing ray).
M = (r/2)(1 − (∇r)²), (∇r)² = −2e^f r₊r₋. ψ = φ/√2.

## 0. What development found, and what it changes

1. **#217's gauge cannot reach the late state.** In the tortoise gauge every row x⁻ → ∞ tends to the event ρ = ρ_h on the
   initial ingoing ray. At c = −1.5, A − A\* = 1e-4, the late state sits on rows that start behind it, down to
   ρ\* = ρ_h − 1.05e-3. Keeping r₋ in #217's gauge is therefore not enough: the gauge must continue past the member's horizon.
   This differs from the issue's premise and from #217's recommended task 5.
2. **The late state found in development is not static.** The smallest r on a column grows about as 0.7 x⁺:

   | min r on the column x⁺ = | 10 | 20 | 40 | 60 | 80 | 100 | 119.5 |
   |---|---|---|---|---|---|---|---|
   | c = −1.5, h = 0.01 | 1.21 | 5.38 | 18.42 | 32.13 | 46.01 | 59.96 | 73.60 |
   | c = −1, h = 0.02 | 1.82 | 7.54 | 21.08 | 34.96 | | | |

   Behind that minimum q = (∇r)²/r² → −2c and φ → −π/√2 at large x⁻: the de Sitter values of §1.
3. **What development ran.** Everything else in §3 is the blind part, in particular A − A\* = 1e-5 and 1e-3 and the late
   columns at h = 0.005.

   | c | h | A − A\* | what was looked at |
   |---|---|---|---|
   | −1.5 | 0.02, 0.01 | 1e-4 | the gauge, the bisection, columns to x⁺ = 119.5, K2 |
   | −1.5 | 0.01 | 0, 1e-9 | the planted static member and two of its mutations |
   | −1 | 0.02 | 1e-4 | columns to x⁺ = 60 |
   | −1.5 | 0.02, 0.01, 0.005 | 1e-4 | #217's own gauge and `evolve_dep` to t = 41 with δ̂ of the three h (§9) |
   | −1.5, −1 | 0.02, 0.01 grid | 1e-4 | columns at x⁺ = 40, 80, 119.5 with δ̂ of the other h, on matched rays (§9) |
   | −1.5, −1 | 0.02, 0.01, 0.005 | − | δ̂ itself (§9) |

   Development extracted δ̂ at h = 0.01 with X = 75 and took A\* at h = 0.01, also for its h = 0.02 runs. The runs of record
   extract δ̂ and take A\* at their own h.

## 1. Candidate end states

**Potential** ([BF06] (14), `evolve_potential.py`): V = −c(3 − 2cos²ψ) − K(3 sinψ cosψ + ψ(3 − 2cos²ψ)), K = −2c/π.
dV/dψ factors as 4c cosψ [(2/π)(cosψ + ψ sinψ) − sinψ], so the critical points are cos ψ = 0 and ψ = π/2 − θ with
tan θ = θ. In −π/2 ≤ ψ ≤ π/2 only ψ = ±π/2 remain: V(π/2) = 0 (the flat end) and V(−π/2) = −6c > 0. The other critical
points lie outside that range; the runs report the range of φ, and a φ outside it reopens this list.

**Static solutions.** For a static metric the null constraint gives r″ = r φ′²/2 ≥ 0 in the gauge g_tt g_ρρ = −1.
So r has at most one minimum, and **a static solution has the same minimum of r on every ingoing ray that crosses it**, and
the same M(r) and φ(r) on each side of the minimum. This holds for any static solution of this V, in closed form or not.

| candidate | φ | M(r) | min r on a column | λ = r cos ψ on a column | expansion as r → ∞ |
|---|---|---|---|---|---|
| Schwarzschild | π/√2 | constant | none | 0 | none, M/r → 0 |
| Schwarzschild–de Sitter (de Sitter at M₀ = 0; Nariai, r = 1/√(−6c)) | −π/√2 | M₀ + H²r³/2 | none | 0 | H² = V/3 = −2c |
| [BF06] family with throat b (same V; other c, c′ = cb²; ADM mass mb³) | √2 arctan ρ | (r/2)(1 − (A(ρ) + 1/b² − 1) b²ρ²/(1+ρ²)), r = b√(1+ρ²) | b, constant | b, constant | interior → −cr³ + cb²r, H² = −2c |
| other static solutions with varying φ (not in closed form) | varies | a function of r on each side | constant | | |
| **not static:** #269's exact family, r = λ(v)√(1+ρ²), λ² = 1 + βe^{Kv} | √2 arctan ρ | [exact_mode.md](exact_mode.md) | λ(v), grows as e^{Kv/2} | λ(v), constant | q = (∇r)²/r² → −H² |

A(ρ) is the member's A. On the exterior of an asymptotically flat solution r₊ → 1/√2, M/r → 0, φ → π/√2. In a
de Sitter region M/r → H²r²/2 and q → −V/3. r₋ changes sign at the minimum of r on a column.

At c = −1 the horizon sits at the throat (ρ_h = 0) and #212 has no mode. The growth #217 ran there is the horizon sector's
(#232, rate κ). The data are still #217's δ̂ at c = −1, so the run says where that family goes, not where a mode of the
c = −1 member goes.

## 2. The gauge

A relabeling of x⁻ only, so the equations and the kernel (`evolve.row_step`) are unchanged.

- **Initial ingoing ray** (x⁺ = 0): ρ(x⁻) = ρ_t + k(ρ_tort(x⁻) − ρ_h), k = (ρ_c − ρ_t)/(ρ_c − ρ_h), f = f_tort(x⁻) − ln k.
  Here ρ_tort, f_tort are the member's tortoise ray and ρ_t < ρ_h is where the ray ends as x⁻ → ∞. The initial outgoing ray
  takes f − ln k too.
- **Perturbation.** A δ̂ is a function of ρ. Below ρ_h it is continued by a cubic fitted on 3e-4 < ρ − ρ_h < 3e-2. The
  continuation covers only ρ_h − ρ_t ≈ 1e-3. #217's data do not fix the solution there; the continuation is a choice (K3).
- **ρ_t = ρ\*** by bisection: a ρ_t for which some row ends by r > r_max = 1e5 is too low. r → ∞ at finite x⁻ in a
  de Sitter region, so ρ\* puts the last outgoing ray of the grid next to that boundary.
- **The δ̂ extraction** is #217's (`extract_mode`, |Y| = 2e-4, t > 6) with X = 145, so δ̂ on the outgoing ray covers the
  whole grid x⁺ ≤ 120. A\*ₕ is read from negative-mass-raw `I217-mac/runs/c*_h*/summary.json`.
- **Cuts.** Excision r < 0.05 and r > r_max. #217's cut on f is off.

## 3. Runs

| what | values |
|---|---|
| members | c = −1.5, −1 |
| A − A\*ₕ | 1e-5, 1e-4, 1e-3 (the floor is 2e-8 to 3e-8) |
| h | 0.01 and 0.005 everywhere; 0.02 also at 1e-4, for the order (8.4: 0.005 and 0.0025 at c = −1) |
| grid | x⁺ ≤ 120, x⁻ ≤ 25 |
| slices | columns x⁺ = 40, 80, 119.5; they meet #217's diagonal near t = √2 x⁺ = 57, 113, 169 |

**Pilot:** c = −1.5, h = 0.005, A − A\* = 1e-4. It stops with a non-zero exit if the bisection has no bracket, if a cell of a
recorded column is not finite before the column's cut, or after 3 h of wall time. (8.4 replaces this pilot.)

## 4. The comparison and the verdicts

M(r) on a slice is taken on both sides of the minimum of r, at cell centers. d = |M/M_cand − 1| at the same r and the same
side. (§8.3 to §8.6 change how two h are compared, which finest h c = −1 takes, and which cells count there.)

- **Match.** A candidate matches a slice iff max d over the whole column (x⁻ from 0 to 25 or to the cut) is ≤ 1e-3, at both
  finest h. Its free constants (b; M₀) are those that minimize max d.
- **Shown not to match.** The best candidate's max d is > 1e-3, and M at equal r differs between h = 0.01 and 0.005 by at
  most a tenth of that. Otherwise the verdict is *undecided*.
- **#269's family** (coordinator's ruling). Its constants are L and β; the rate K = −2c/π is fixed by V
  ([exact_mode.md](exact_mode.md)). On a column the family has r cos(φ/√2) = λ, the column's min r. So φ(r) = ±√2 arccos(λ/r)
  (+ before the minimum, − behind) and M(r) = (r/2)(1 − λ²ρ[ρ(A(ρ) + 1/λ² − 1) + 2μ]/(1+ρ²)), ρ = ±√(r²/λ² − 1),
  μ = (K/2)(1 − L/λ²). L is fitted to M, one value for all slices. β is fitted to min r on the recorded columns with
  v = √2 x⁺ (#277's chart map); a fit with K free is reported beside it. It matches iff on every slice |φ − φ₂₆₉| ≤ 1e-3 and
  |M/M₂₆₉ − 1| ≤ 1e-3, and the min r fit holds to 1e-3. The φ test uses no map and no fitted constant.
- **No static solution at all.** Two slices give a minimum of r that differs by more than 1e-3, or M at equal r and side
  differs by more than 1e-3, with the same resolution condition.
- **Parts of a slice** are reported beside the verdict and do not change it: the largest x⁻ (and r) to which the member
  (b = 1) holds to 1e-3 from the initial ray, and the smallest r beyond which de Sitter (M₀ fitted) holds to 1e-3.
- **What the state does** is reported as min r against x⁺, 2M/r, r₊, r₋, q against −V/3, λ along a column, and #217's
  diagonal values (M = 0.45, 0.38, 0.36 and r = 3.8, 8.1, 12.8 at t = 20, 30, 40) at the same events.

## 5. Controls, run first

Each exits non-zero when it fails. `--mutate=` must make the named check fail.

| id | check | pass | mutation that must fire it |
|---|---|---|---|
| S1 | sympy: dV/dψ's factorization; the [BF06] family with b in the three evolution equations and both constraints | exact zero or < 1e-30 at 30 digits | `Kpot` (K × 1.01) |
| K0 | δ̂ with X = 145 equals δ̂ with X = 75 on the common part | bit for bit | `yext` (Y = 4e-4) |
| K1 | with ρ_t = ρ_h the data and the evolution equal #217's `mode_rays` + `rows_iter` on x⁺, x⁻ ≤ 25 | bit for bit | `shift` (ρ_t = ρ_h − 1e-12) |
| K2 | the ρ\* run against #217's gauge at the same events, x⁺, x⁻₂₁₇ ∈ {5, 10, 20}: r, φ, M | ≤ 1e-4 at h = 0.01, and falls by ≥ 3 from h = 0.02 | `nolnk` |
| K3 | cubic against quadratic continuation below ρ_h: min r and M on the slices | differ by ≤ 1e-3; a failure is the finding below | `cont_jump` |
| R0 | r₋ is kept: the roundoff bound r e^f \|r₊\| ulp(r)/h on M, over M, at every recorded point | ≤ 1e-4 | `gauge217` (ρ_t = ρ_h to x⁻ = 50) |
| R1 | the null constraint C₋₋, which the kernel does not use, on the slices: median relative residual in x⁻ bands [0, 8), [8, 14), [14, 20), [20, 25) | falls by ≥ 3 from h = 0.01 to 0.005 | `Vp_sign` |
| P1 | planted static member at c = −1.5 and −1: A = A\*ₕ, columns x⁺ = 6, 8, both sides, through the whole comparison | member matches, fitted b = 1 to 1e-3, the two columns read as static | `pot101` (c, K × 1.01 in the kernel) |
| P2 | planted member of another c: the family with b = 1.2 (c′ = 1.44c), evolved from its own tortoise rays | fitted b = 1.2 to 1e-3, b = 1 does not match | `b1` (b held at 1) |
| P3 | planted non-static: #269's data at c = −1.5, β = +0.05 ([planted_family.py](planted_family.py)), columns x⁺ = 2.5, 3 | min r = λ(√2 x⁺) to 1e-3, §4's #269 rule accepts it, and the two columns read as not static | `beta0` |

P3's columns are chosen from the exact family: at x⁺ ≤ 1 a column does not reach the minimum of r within x⁻ ≤ 16, and by
x⁺ = 3.5 rows have left for r → ∞. The planted static member is read on x⁺ ≤ 8 because the member is unstable and
truncation seeds its departure near x⁺ = 10. In development P1 gave d ≤ 2.6e-5 at x⁺ = 8, and `pot101` and `nolnk` gave
3.6e-2 and 3.8e-3 on the exterior. K2 gave 3.2e-6 at h = 0.01, falling by 4.1 from h = 0.02, and 0.25 with `nolnk`. The R0
bound was below 1e-8 and R1 fell by about 4 from h = 0.02 to 0.01. P2 and P3 have not been run.

A control that fails on real data stops the work until the cause is known. K3 is the one exception (coordinator's ruling):
if the slices depend on the continuation beyond 1e-3, the end state is set by data behind the member's horizon, which
#217's data do not fix. That is then reported as the finding, and the continuation is not tuned. K3 compares two smooth
continuations; passing it does not bound the effect of other data behind the horizon.

## 6. Cost

One core, nice 10. A case is the bisection for ρ\* (about 48 evolutions) and the recorded run: about 2 min at h = 0.02,
9 min at h = 0.01 and 35 min at h = 0.005, from development at X = 75. The twelve runs of §3 and the two at h = 0.02 take
about 4.5 h.

## 7. Output

`evolve_endstate_output.txt` holds every check line and the result table (c, A − A\*, h, x⁺ and t of the slice, best
candidate, max d, its r range, verdict). Raw columns, logs and graphs go to negative-mass-raw `I241-rpi5`. Every evolution
result is *numerical evidence*; S1 is *checked symbolically*.

## 8. Amendments

All before any run of record. 8.1 and 8.2 follow a control that failed in a development run, and leave the criteria and
the controls of §5 unchanged, mutations included. 8.3 follows the finding that #217's δ̂ depends on h. 8.4 and 8.5 follow
what the planted cases showed, and 8.6 follows P5's failure.

**8.1, 2026-12-23: K0** (coordinator's ruling, option A). δ̂ extracted with X = 145 and with X = 75 was not bit-identical
on the common part (h = 0.02):

| | offsets that differ | largest difference in δ̂ |
|---|---|---|
| c = −1.5, dR / dL | 283 / 560 of 3444 | 1.6e-7 / 1.5e-8 |
| c = −1, dR / dL | 235 / 1294 of 3523 | 4.2e-8 / 3.4e-8 |

- **Cause.** DOP853 clips its last step at the end of a ray, so `evolve.tortoise_rho`'s values there depend on where the
  ray ends (up to 1.8e-11 in r and 9.2e-13 in f, in the last step only). Solved to a common end, no node differs.
  negative-mass-raw `I241-rpi5/dev/dev19_*`, `dev20_*`.
- **Change.** The extraction solves its initial rays to x = ±300 (`RAY_END`), one constant for every case, through a
  wrapper in `evolve_endstate.py`. `evolve.py` is unchanged.
- **A\*ₕ stays #217's.** On the offsets #217's runs use (x ≤ 50) the change moves δ̂, of size 11 to 16, by at most 1.3e-7:
  at most 1.3e-10 in the data at |A| = 1e-3. #217's member rays differ from this work's by at most 6.7e-12. The floor of
  |A − A\*| is 2e-8 and the smallest A − A\* here is 1e-5. K1 prints these numbers.

**8.2, 2026-12-23: K1** (coordinator's ruling, option A). With 8.1 in, the data and every row differed from #217's in f
only; r and φ were identical, and so was δ̂ on x ≤ 25:

| | data values that differ | largest difference in f, data / rows |
|---|---|---|
| c = −1.5, h = 0.02 | 71 | 3.9e-14 / 3.7e-13 |
| c = −1.5, h = 0.01 | 145 | 3.9e-14 / 1.7e-12 |
| c = −1, h = 0.02 | 97 | 2.5e-14 / 6.0e-13 |
| c = −1, h = 0.01 | 199 | 2.5e-14 / 1.7e-12 |

- **Cause.** The same clip: the runs' x⁻ ray ended at 25 and #217's at 50, so f differed on x⁻ ∈ [22.6, 25].
  negative-mass-raw b9dc59bf6, `I241-rpi5/dev/dev21_*` to `dev24_*`.
- **Change.** Every ray the script solves goes to the fixed end 300, the runs' rays as well as the extraction's. #217's
  side, its δ̂ and its rays, stays at its own extents and is never wrapped.
- **One exception.** P3's two rays are solved by `planted_family.py`, imported unchanged. Its outgoing ray cannot be
  solved to 300 (the integration fails), and P3 compares with the exact family at 1e-3, not bit for bit.
- A later control that fails by the same clip takes the same rule, with a note on the issue. A failure with any other
  cause stops the work.

**Clarification of §4** (same date, no run of record). "min r on the recorded columns" means the columns that reach their
minimum inside x⁻ ≤ 25; a column still falling at its last cell has none.

**8.3, 2026-12-23: comparing two runs** (coordinator's ruling, option A, after that finding). #217's δ̂ carries a
coordinate part that depends on h, so the same x⁺ label in two runs is not the same ingoing ray. The smallest r on a ray
is geometric.

- **Where it applies.** §4's resolution condition (h = 0.01 against 0.005), K3 (cubic against quadratic continuation)
  and the planted checks P1 to P4. The reference a is the coarser run (K3: the cubic one), b the finer run (K3: the
  quadratic one).
- **Matched ray.** Take a's column at a slice x⁺ = X, with smallest r = r_c. b records columns at X and X − 0.5, and a
  straight line through their smallest r gives a guess g. b then records columns from g − 0.2 to g + 0.2 in steps of
  0.02, up to its largest x⁺. The ray is where the smallest r is r_c, **linear in x⁺** between the two neighboring columns.
- **M on it.** ln M at equal r − min r, linear in x⁺ between the same two columns. The difference is max |M_a/M_b − 1|
  over every cell of a's column that both columns have. No cell is left out. On rays of equal min r, equal r − min r is
  equal r.
- **A static solution** singles out no ray: if r_c and b's smallest r at X and X − 0.5 agree to 1e-3, b's column at
  x⁺ = X is compared at equal r, as before.
- **No bracket** (no two neighboring columns around r_c): the runs are not comparable there, and the verdict is
  *undecided*.
- **Unchanged.** Every tolerance and bar. A candidate's d is still taken on each run's own column at x⁺ = X. Differences
  of the smallest r (between h, and in K3) are still taken at the same x⁺, since they vanish on matched rays by
  construction.
- **Both printed.** The output gives the same-x⁺ difference of M beside the matched one.

The controls change as follows. P1, P2 and P3 must also agree in M(r) to 1e-3 between h = 0.01 and 0.005 through this
rule. One control is added, a planted truth for the rule itself:

| id | check | pass | mutation that must fire it |
|---|---|---|---|
| P4 | #269's exact family at h = 0.01 from two corners, v = V0 and V0 + 0.3. Ingoing rays are v = const, so a's column x⁺ = X is b's x⁺ = X − 0.3/√2, and x⁻ is relabeled too. Columns x⁺ = 2.5, 3 | the ray found is within 1e-3 of x⁺ = X − 0.3/√2 and M on it within 1e-3; M at the same x⁺ differs by more than 1e-3 | `match_x` (b's column at x⁺ = X) |


**8.4, 2026-12-23: the planted cases** (coordinator's ruling on the P1 and P2 failures). No run of record had started.
The 1e-3 bar is unchanged. What failed, negative-mass-raw `I241-rpi5/logs/controls_a.log` and `controls_b.log`:

| control | failure |
|---|---|
| P1, c = −1.5 | the column x⁺ = 6 has no minimum of r, so the static test read its last value: min r differs by 2.3e-2 |
| P1, c = −1 | on x⁺ = 8, max d = 0.11 at h = 0.01 and 0.92 at h = 0.005; the column runs to r = 53 and 1.4e4 |
| P2 | at b = 1.2 the columns x⁺ = 6, 8 have no minimum, so 8.3 had no ray; d itself is ≤ 5e-7 |

- **No minimum.** A column with no minimum of r, a's or b's, is compared with b's column at the same x⁺ at equal r. The
  output says which columns did. Where only b's column at X − 0.5 has none, the first guess uses X + 0.5.
- **c = −1 takes finer h.** Its two finest h are 0.005 and 0.0025, for P1, R1 and the runs of record. c = −1.5 keeps
  0.01 and 0.005.
- **r_max.** `evolve_endstate.py planted` reads the planted static member column by column (`I241-rpi5/logs/planted.log`).
  The smallest r of a cell beyond 1e-3 of the member, at the coarser / finer h:

  | c | x⁺ = 6 | 7 | 7.25 | 7.5 | 8 | 8.25 | 8.5 | 9 |
  |---|---|---|---|---|---|---|---|---|
  | −1.5 | none | none | none | none | none | none | 7.2 / 16.6 | 3.2 / 7.0 |
  | −1 | none | 28 / 60 | | 10 / 21 | 6.2 / 12.9 | | 4.1 / 9.4 | 2.9 / 6.5 |

  The bad r falls as x⁺ grows, so this is the member's departure seeded by truncation, not only an error at large r.
- **P1's columns.** At c = −1.5: x⁺ = 6, 7.25, 8, 8.25, the static test on 7.25 and 8.25. Columns have a minimum from
  x⁺ = 7.25 on and lose cells from 8.5 on, so this is the widest pair of the scan. At c = −1: x⁺ = 6, 8, as declared.
  r_max is the largest r to which P1's columns meet 1e-3 at both finest h: **6.2 at c = −1**, none at c = −1.5.
- **Runs of record** take the same r_max. Each verdict states the r it covers and what it leaves out. (8.5 replaces this.)
- **Pilot:** c = −1, h = 0.0025, A − A\* = 1e-4, stopped after 4 h.
- **Open, asked on #241:** every late slice at c = −1 has its smallest r above 6.2 (21 to 77 in development), so this
  r_max leaves those slices no cell. Ruled in 8.5.

**8.5, 2026-12-23: what r_max bounds** (coordinator's ruling on 8.4's open point: option A with four conditions). No run
of record had started.

- **r_max = 6.2 at c = −1 bounds what P1 states.** The runs of record keep all cells.
- **The h rule**, every row: a match needs M on matched rays to agree to 1e-3 between the two finest h (0.005 and 0.0025
  at c = −1); "shown not" needs that difference ≤ d/10.
- **Order at c = −1.** Above r = 6.2 there is no planted truth, only self-convergence. At each cell of a verdict, the
  h = 0.0025 column, (M₀.₀₁ − M₀.₀₀₅)/(M₀.₀₀₅ − M₀.₀₀₂₅) on matched rays must lie in #39's band
  [2^1.75, 2^2.25] = [3.364, 4.757]. A cell outside it, or not compared, is *not shown*. So h = 0.01 is run at all three
  A − A\*, not at 1e-4 only.
- **How that enters a row** (fixed here). A match needs every cell in band. "Shown not" takes d from the candidates
  refitted on the cells in band, and the h difference over all cells ≤ d/10. Otherwise the row is *undecided*. The M part
  of "no static solution" uses the same cells.
- **Each c = −1 row** says that it rests on self-convergence above r = 6.2 and gives the r range of the cells used. A
  c = −1 "match" is *numerical evidence* from self-convergence, not checked against a planted case.
- **Not done**, to be listed as a recommended task: a planted check at large r and late x⁺ at c = −1. #269's exact family
  through the same code is one candidate.

One control is added for the order:

| id | check | pass | mutation that must fire it |
|---|---|---|---|
| P5 | the order on #269's exact data (c = −1.5) at h = 0.01, 0.005, 0.0025, columns x⁺ = 2.5, 2.75, the coarser two brought to the finest's cells by the matching rule | ≥ 90 % of the finest run's cells in band, and the median in it | `order1` (each run's M × (1 + h/5)) |

**P5 failed on its first run** (raw `logs/controls_p5.log`): no cell in band, median ratios 2.92 and 1.05. Cause: the
order check took the coarser runs' M linear in x⁺ between columns 0.02 apart, as 8.3 does, an error that does not fall
with h. At x⁺ = 2.5 it is about 5e-4 in M, against 4e-5 between h = 0.005 and 0.0025. The order check now takes four
columns and a cubic in x⁺, for the ray and for ln M. The h comparison of 8.3 stays linear. With the cubic the median
ratios are 3.999 and 3.994.

**P5 still fails** on its criterion (raw `logs/controls_p5_cubic.log`, `dev/dev42_p5out.out`, `dev/dev43_p5reach.out`).
About half of the finest run's cells have no partner at equal r − min r. Past the minimum r levels off on #269's rays,
at a value that rises fast with x⁺. The cubic's lowest column is 0.02 to 0.04 below the ray and reaches only 82 to 87 %
of its r − min r there. All unpartnered cells but 23 (x⁺ = 2.5) and 22 (2.75) lie above that. Of the cells with a
partner, 3111 of 3217 and 2904 of 2993 are in band. The others are within 0.15 % of min r, where the match in
r − min r is ill-conditioned, and their M at h = 0.005 and 0.0025 agrees to 2.4e-5. Ruled in 8.6.

**Column labels.** A column labelled X is made of the cells that end at x⁺ = X, so its values are at X − h/2. The
matched ray uses that. The comparisons "at the same x⁺" (8.3, 8.4) are between columns of one label, (h_a − h_b)/2
apart in x⁺.

**8.6, 2026-12-23: cells with a partner** (coordinator's ruling on P5: option A with three conditions). No run of record
had started.

- **Partner.** A cell has a partner when all three runs give M on its matched ray. P5 and every c = −1 verdict count only
  those cells: at least 90 % of them in band, and the median in band. This replaces 8.5's share of all cells and its
  "every cell in band".
- **d and the h difference** of a c = −1 row are read on the cells in band. Every other cell is *not shown*.
- **Each c = −1 row** gives the counts (all, partnered, in band), their r range, the band near min r that is left out,
  and as a diagnostic the finest-h difference of M on the cells left out.
- **The cubic** of the order check is accepted.
- **The h comparison.** Linear interpolation in x⁺ also enters it, since rays of equal min r lie at different x⁺ for
  different h. Before any run of record `evolve_endstate.py xinterp` takes b's M on the matched rays both ways, on P1's
  columns (both c) and on the stored c = −1 slices (h = 0.02 against 0.01, A − A\* = 1e-4). If the two differ by more
  than 1e-4 (relative) at any cell that both give, the runs of record take the cubic. Otherwise the linear form stays.
- **Direction in a c = −1 row.** The h difference is read on the finest run's cells, so there the finest run is a and
  h = 0.005 is b, the reverse of 8.3. d at h = 0.005 is taken on the same cells with that run's M on the matched ray;
  φ and min r, which #269's d also uses, are the finest run's.
- **An h difference is required**, at both c. The code passed "shown not" when d and the h difference were both infinite
  (no bracket, or M ≤ 0). Fixed before any run of record: a missing difference leaves the row *undecided*.
- **A control on the verdict rules** (coordinator's ruling), V1 below. It found two more holes of the same kind, both
  fixed before any run of record (raw `dev/dev44_v1_unfixed.out`): a NaN d of one candidate could be skipped when the
  best candidate was taken, and a NaN h difference of one slice was dropped from the static-solutions line.
- **Infinite differences** (coordinator's ruling). d = ∞ says that the two differ by at least 1, and the rules count it
  so. It is kept only where that is a defined result. Every other difference that is not a finite number is NaN, and a
  NaN in d or in the h difference shows neither a match nor a non-match.

| source | value |
|---|---|
| a candidate's M is 0 where the run's is not | ∞ |
| no constant of a candidate brings its error in M below 1 (the exact tests below) | ∞ |
| no β at the fitted L, or no (L, β), brings #269's error below 1 (the exact tests below) | ∞ |
| the scan with K free finds no K with a min r error below 1 (printed only, in no verdict) | NaN |
| the quotient of the two M overflows | NaN |
| a value of M in the candidate or the other run is not finite | NaN |
| 0/0 | NaN |
| M ≤ 0 in the run, so no candidate is fitted and no reference is interpolated in ln M | NaN |
| a candidate's fixed part or coefficient is not finite | NaN |
| #269: no column with a minimum of r, or a min r that is not finite | NaN |
| #269: φ is not finite | NaN |
| no matched ray (no bracket) | NaN |

**Exact tests** (coordinator's ruling: ∞ is defined only where a test is exact on the whole interval of the constant). At
a value d each cell allows its candidate M ∈ [M/(1+d), M/(1−d)]. The least d is found by bisection on whether one constant
serves every cell, which can only start to hold as d grows. No verdict rests on a sampled scan or an optimizer.

| candidate | constant, interval | why the test at a value d is exact |
|---|---|---|
| Schwarzschild | M₀ ∈ ℝ | each cell allows an interval of M₀; their intersection, in closed form |
| Schwarzschild–de Sitter | M₀ ∈ ℝ | the same, with M = −cr³ + M₀ |
| family b | b > 0 | monotone pieces, below |
| #269, L | L ∈ ℝ | M₂₆₉ is affine in L; closed form |
| #269, β at that L | β ∈ ℝ | each column allows an interval of β, closed form: its min r within d of √(L + β e^(Kv)) |
| #269, L and β together | ℝ² | β is eliminated: each pair of columns allows L a half line, intersected with M's interval |

- **Family b.** With t = b/r and s the side, 2M_b/r = F(t) = t² − cr²(1 − t²)(1 − (2s/π)(arccos t + t√(1−t²))) for t ≤ 1,
  and F = 1 for t ≥ 1 (cells below b take M = r/2, as in the code since the design). F′ = 2t g with
  g = 1 + cr²(1 − (2s/π)ψ) and ψ = arccos t + 2t√(1−t²). ψ rises to t = 1/2 and falls after it, so g has at most one
  root on each half, and F is monotone on at most three pieces of (0, 1]. A cell so allows at most one interval of b per
  piece, found by bisection, and [r, ∞) when F = 1 is allowed. A sweep over the intervals' ends finds a common b.
- **b above the smallest r** is allowed by that definition (coordinator's ruling: b ∈ (0, ∞) stays, as the design declared
  it). P1 at c = −1, x⁺ = 8 has b = 1.000346. A row that family b decides prints b and whether it is above the column's
  min r, so that M = r/2 holds on some of its cells. Where it is, a "shown not" row also prints the least d with b ≤ min r.
  No verdict uses that second number.
- **Family b before this** came from a scan of b up to max(3, 1.5 min r) and a local search, which the ruling does not
  accept. It fed every "shown not" row, not only those with d = ∞.
- **#269 before this** took L from M, then β from min r (§4). That d is at least the least over (L, β), so it cannot carry
  "shown not". A match still needs it ≤ 1e-3. "Shown not" now needs every candidate's least d > 1e-3, which for #269 is
  the larger of the joint test and the φ difference (φ uses no constant), and the h difference ≤ that least d/10.
- **K free** (§4, beside the rule) is a scan over K ∈ (1e-4, 3) and a local search. It enters no verdict, and is NaN
  where the scan finds no K.

| id | check | pass | mutation that must fire it |
|---|---|---|---|
| V1 | 41 cases through the row rule and the static-solutions rule that `verdicts()` uses: planted pairs of d and h difference, and each source above | neither match nor non-match on a NaN in either or an infinite h difference; a small h difference gives *match*, *shown not* (a defined d = ∞ included) and "none"; a source gives ∞ or NaN as listed | `noguard` (the d/10 rule without its finite guard); `unknown_inf` (the NaN sources give ∞); `seqbound` (#269's §4 d used as its least) |
| S2 | family b's F(t) against the form through A(ρ) (sympy; and floats against 50 digits, r/b up to 6e4); the fit on planted cells | identities hold; floats within 1e-12; planted b = 1.2 and 7 returned, also with a cell below the throat; on cells off the family d is not above any of 4000 sampled b; limited to b ≤ min r, b stays there and d is not above any sampled b | `mbK` (the sign of the side), `onepiece` (F taken as monotone), `noclamp` (no [r, ∞) interval), `nolimit` (the limit ignored) |

**Results of the exact tests** (raw `I241-rpi5/logs/controls_exact_*.log`). S2, V1 and P3 pass, and `mbK`, `onepiece`,
`noclamp`, `noguard`, `unknown_inf` and `seqbound` each fail their check. P1 passes with the b of the run before; one d
moves from 3.8e-6 to 3.7e-6. P3's joint bound is 6.6e-4 at h = 0.01 and 1.7e-4 at h = 0.005. On stored development
columns (`dev/dev46_exact_vs_scan.out`) the exact d equals the scan's to 6 digits at the four slices where the scan gave
d < 1. At c = −1, x⁺ = 80 and 119.5, the scan's 1.09 and 2.11 are now ∞.

**Results under 8.6.** P5 passes (raw `I241-rpi5/logs/controls_p5_86.log`): 96.7 % and 97.0 % of the partnered cells in
band, medians 3.9985 and 3.9936. `order1` fails it (`controls_p5_86_order1.log`). The finest-h difference of M is 7.9e-6
and 3.2e-5 on the cells out of band, and 6.3e-5 and 1.3e-4 on those without a partner. `xinterp` (`logs/xinterp.log`):
the linear and cubic references differ by at most 2.2e-6, so the h comparison stays linear.

## 9. What δ̂ of another h changes

`evolve_endstate.py gauge`, output in [evolve_endstate_output.txt](evolve_endstate_output.txt). *Numerical evidence.*

**Most of the difference is a relabeling.** δ̂ of h against δ̂ of 0.01 on 0 ≤ x ≤ 50. A relabeling G of a ray shifts ρ, and
Y = δr − (ρR/√2)δφ does not see it. G is fitted to the difference; the last column is what it leaves of δr, δφ and of G
itself from δf, each as a share of that part of the difference.

| c | h | ray | max \|Y/Y₀.₀₁ − 1\| | max \|Δδφ\| (max \|δφ\|) | left after G: δr, δφ, G from δf |
|---|---|---|---|---|---|
| −1.5 | 0.02 | outgoing | 8.7e-3 | 0.49 (1.32) | 0.02 %, 0.47 %, 0.03 % |
| −1.5 | 0.02 | ingoing | 1.0e-2 | 2.35 (8.74) | 2.5 %, 0.18 %, 0.32 % |
| −1.5 | 0.005 | outgoing | 3.4e-3 | 0.55 (1.32) | 0.02 %, 0.19 %, 0.01 % |
| −1.5 | 0.005 | ingoing | 5.6e-3 | 2.76 (8.74) | 1.2 %, 0.08 %, 0.13 % |
| −1 | 0.02 | outgoing | 2.6e-3 | 0.23 (0.46) | 0.15 %, 0.69 %, 0.96 % |
| −1 | 0.02 | ingoing | 1.4e-2 | 2.11 (10.2) | 12 %, 0.22 %, 1.1 % |
| −1 | 0.005 | outgoing | 1.6e-3 | 0.22 (0.46) | 0.02 %, 0.14 %, 0.25 % |
| −1 | 0.005 | ingoing | 7.4e-3 | 2.12 (10.2) | 6.2 %, 0.12 %, 0.44 % |

The same fit on δ̂ itself leaves 41 to 85 % of δr, so it is not a relabeling.

**On matched rays (8.3) the runs agree.** A − A\* = 1e-4, max |M_a/M_b − 1| on the slices. "All cells" is what the rule
uses; "off the minimum" leaves out r − min r ≤ 1e-4 min r and is shown only.

| c | x⁺ | δ̂ 0.02 vs 0.01: same x⁺ | matched, all cells | matched, off the minimum | grid 0.02 vs 0.01: same x⁺ | matched, all cells | matched, off the minimum |
|---|---|---|---|---|---|---|---|
| −1.5 | 40 | 1.04 | 1.1e-3 | 1.8e-5 | 0.32 | 2.6e-3 | 2.0e-4 |
| −1.5 | 80 | 1.50 | 1.4e-3 | 1.2e-5 | 0.36 | 7.6e-4 | 3.0e-4 |
| −1.5 | 119.5 | 1.53 | 2.7e-3 | 1.4e-5 | 0.58 | 3.9e-4 | 3.9e-4 |
| −1 | 40 | 0.88 | 1.2e-3 | 4.8e-5 | 0.30 | 4.7e-4 | 3.9e-4 |
| −1 | 80 | 1.35 | 8.2e-3 | 1.6e-5 | 0.37 | 5.3e-4 | 5.3e-4 |
| −1 | 119.5 | 1.38 | 1.1e-3 | 1.5e-5 | 0.42 | 6.0e-4 | 6.0e-4 |

The matched ray's x⁺ label differs from a's by −0.032 (c = −1.5) and −0.027 (c = −1) for the δ̂ pair, and by −0.0017 and
−0.0012 for the grid pair, the same at all three slices.

**A discrepancy in #217's record.** #217's own gauge and kernel, c = −1.5, A − A\* = 1e-4, on the diagonal, grid h = 0.005:

| δ̂ from h | r at t = 20, 30, 40 | M at t = 20, 30, 40 |
|---|---|---|
| 0.02 | 3.502, 7.792, 12.445 | 0.463, 0.391, 0.366 |
| 0.01 | 3.644, 7.962, 12.621 | 0.455, 0.388, 0.364 |
| 0.005 | 3.778, 8.119, 12.784 | 0.448, 0.385, 0.361 |

[evolution.md](evolution.md) gives r = 3.8, 8.1, 12.8 and M = 0.45, 0.38, 0.36: the values with h = 0.005's δ̂. At a fixed δ̂
the grid h changes r by at most 0.012. δ̂'s h moves r by +0.13 to +0.18 and M by −0.002 to −0.008 per halving, with no sign of
converging. The diagonal is a coordinate event, so these are not h-converged numbers. evolution.md is not changed for this.

## 10. Results

*Numerical evidence* unless marked. `record` ran at script `3a41f16454b7` (commit b66c19a) and exits 1. Outputs are in
[evolve_endstate_output.txt](evolve_endstate_output.txt); data and logs are in negative-mass-raw `I241-rpi5`, with M
against x⁻ graphed in `graph_endstate.svg`.

**No late slice matches a named static solution of V, at c = −1.5 or c = −1.** Of the 18 slices (two c, three A − A\*,
x⁺ = 40, 80, 119.5), 15 are *shown not to match* at the 1e-3 bar and 3 are *undecided* (c = −1, A − A\* = 1e-3, order
check not met, 10.3). In all six runs the three slices are not slices of one static solution: the column's smallest r
moves outward by about 0.70 per unit x⁺. The state is not #269's exact family either. One control, R1, is **not met**
(10.1). The coordinator ruled that its cause is known and that the verdicts are read with it shown as failed.

### 10.1 R1 is not met

R1 asks the constraint C₋₋, which the kernel does not use, to fall by at least 3 between the two finest h in every x⁻
band of the slices. 13 of the 14 checks of `record` pass. Coarse over fine of the median residual, finest pairs, with
the 10 ratios below 3 in bold:

| c | A − A\* | h | x⁻ in [0, 8) | [8, 14) | [14, 20) | [20, 25) |
|---|---|---|---|---|---|---|
| −1.5 | 1e-5 | 0.01 → 0.005 | **0.58** | **0.80** | 3.92 | 4.00 |
| −1.5 | 1e-4 | 0.01 → 0.005 | **0.86** | **1.65** | 3.93 | 4.01 |
| −1.5 | 1e-3 | 0.01 → 0.005 | **1.17** | 3.97 | 4.01 | 4.06 |
| −1 | 1e-5 | 0.005 → 0.0025 | **0.19** | **1.31** | 3.98 | 4.07 |
| −1 | 1e-4 | 0.005 → 0.0025 | **0.19** | **2.85** | 4.01 | 4.23 |
| −1 | 1e-3 | 0.005 → 0.0025 | **0.42** | 3.86 | 3.71 | 3.95 |

The pair 0.02 → 0.01 at A − A\* = 1e-4 passes at both c (lowest ratio 3.49).

**The cause is float64 rounding in the march at low x⁻.** `reorder` is a post hoc diagnostic that gates nothing (script
`65ac975a7339`, commit 3eb2314). It repeats the finer run of each pair with E + (W − S) in place of (E + W) − S in the
kernel's predictor and corrector. In the original order it reproduces the stored run bit for bit (0 of 150000 values).
Reordered, the residual in x⁻ < 8 moves by 31 to 70 %, and in x⁻ ≥ 14 by at most 4 %.

**Why this does not move a verdict.** Reordered against stored, on the three slices of the six finest runs, M at equal r
differs by at most 1.7e-5 and min r by at most 1.2e-10. That is about 60 times under the 1e-3 bar. It is post hoc
numerical evidence: the difference of two summation orders estimates the rounding and does not bound it. The verdicts
were not recomputed on the reordered runs.

**Post hoc B, which gates nothing.** Count a band only where the finer residual moved by less than 10 % when reordered.
Then every counted ratio is at least 3 in all six pairs, with two to four bands counted. The rule was chosen after
seeing the data. Under it the mutation `Vp_sign` still fails (one band counted, ratio 1.07). `Vp_sign` through R1 itself
did not run, since R1 fails without it.

**A discrepancy in R0.** R0's one-ulp model, r e^f |r₊| ulp(r)/h over M, gives at most 5.3e-7 on the 17 runs and R0
passes as declared (bar 1e-4). The reorder moves M by up to 1.7e-5, 30 times the model. It is not a bound on the
rounding that accumulates over a march.

### 10.2 Controls

| id | what | result |
|---|---|---|
| S1 | the static equations and [BF06]'s family | residuals at most 9.1e-159 (*checked symbolically*) |
| S2 | family b's exact test | identities 2.3e-159; floats within 1.4e-13 of 50 digits |
| K0, K1 | δ̂ with a longer ray; this data against #217's own | 0 values differ |
| K2 | this gauge against #217's at the same events | 3.2e-6 (c = −1.5), 6.6e-6 (c = −1); falls by 4.38 and 4.25 |
| K3 | continuation below ρ_h, cubic against quadratic | M at the same x⁺ within 3.2e-6, min r within 1.6e-10 |
| P1 | planted static member | returned by family b: d ≤ 6.2e-5 at c = −1.5; d ≤ 9.2e-4 (h = 0.005) and 2.6e-4 (h = 0.0025) at c = −1, r ≤ 6.2 |
| P2 | planted member with b = 1.2 | b = 1.200000, d ≤ 4.8e-7; b = 1 gives d = 0.58 to 0.61 |
| P3 | planted #269 data | accepted by the #269 rule, reads as not static |
| P4 | matched rays on #269 data | M to 5.1e-5 and 3.8e-4, against 1.38 and 2.36 at the same x⁺ |
| P5 | order of convergence per cell | 96.7 % and 97.0 % in band, medians 3.9985 and 3.9936 |
| V1 | the row rule on planted d | 41 cases as planted |
| R0 | one-ulp roundoff | passes, see above |
| R1 | constraint convergence | **FAILS** (10.1) |

The 17 mutations of `controls` each make their check fail. `gauge217`, run by hand after the batch, fails R0.

K3 answers the design question of how much the late state depends on the continuation below ρ_h, which #217's data do
not fix: not at the 1e-3 level, between the two continuations tried.

### 10.3 The verdicts

d is the largest relative difference of M(r) on the cells used. "h" is M between the two finest h on matched rays
(8.3), and "same x⁺" is the comparison declared first, shown beside it. At c = −1 every row rests on self-convergence
above r = 6.2, where there is no planted truth.

| c | A − A\* | x⁺ (t) | best candidate | max d | r used (cells) | h | same x⁺ | verdict |
|---|---|---|---|---|---|---|---|---|
| −1.5 | 1e-5 | 40 (57) | family b | 0.998 | 16.2 to 106.9 (5000) | 4.8e-4 | 0.64 | shown not |
| −1.5 | 1e-5 | 80 (113) | family b | 1.00 | 43.7 to 1018 (5000) | 1.9e-4 | 0.80 | shown not |
| −1.5 | 1e-5 | 119.5 (169) | family b | 1.00 | 71.3 to 5.56e4 (5000) | 1.1e-2 | 1.04 | shown not |
| −1.5 | 1e-4 | 40 (57) | family b | 0.999 | 18.4 to 136.8 (5000) | 7.1e-5 | 0.57 | shown not |
| −1.5 | 1e-4 | 80 (113) | family b | 1.00 | 46.0 to 1149 (5000) | 9.3e-5 | 0.87 | shown not |
| −1.5 | 1e-4 | 119.5 (169) | family b | 1.00 | 73.6 to 6.42e4 (5000) | 1.9e-4 | 0.87 | shown not |
| −1.5 | 1e-3 | 40 (57) | family b | 0.999 | 20.7 to 170.7 (5000) | 1.4e-4 | 0.38 | shown not |
| −1.5 | 1e-3 | 80 (113) | family b | 1.00 | 48.3 to 1287 (5000) | 9.4e-5 | 0.50 | shown not |
| −1.5 | 1e-3 | 119.5 (169) | family b | 1.00 | 75.9 to 6.69e4 (5000) | 1.1e-4 | 0.57 | shown not |
| −1 | 1e-5 | 40 (57) | family b | 0.998 | 19.3 to 366 (9678) | 1.2e-4 | 0.35 | shown not |
| −1 | 1e-5 | 80 (113) | Schwarzschild-de Sitter | 1.00 | 47.1 to 3093 (9837) | 3.4e-5 | 0.53 | shown not |
| −1 | 1e-5 | 119.5 (169) | Schwarzschild-de Sitter | 1.00 | 74.8 to 8.28e4 (9734) | 3.9e-5 | 0.55 | shown not |
| −1 | 1e-4 | 40 (57) | family b | 0.998 | 21.1 to 436 (9029) | 2.6e-5 | 0.40 | shown not |
| −1 | 1e-4 | 80 (113) | Schwarzschild-de Sitter | 1.00 | 48.9 to 3375 (9668) | 3.5e-5 | 0.50 | shown not |
| −1 | 1e-4 | 119.5 (169) | Schwarzschild-de Sitter | 1.00 | 76.6 to 8.40e4 (9722) | 3.9e-5 | 0.52 | shown not |
| −1 | 1e-3 | 40 (57) | family b | 0.999 | 22.8 to 514 (5846) | 3.3e-5 | 0.31 | undecided |
| −1 | 1e-3 | 80 (113) | Schwarzschild-de Sitter | 1.00 | 50.7 to 3673 (6647) | 4.2e-5 | 0.32 | undecided |
| −1 | 1e-3 | 119.5 (169) | Schwarzschild-de Sitter | 1.00 | 78.4 to 8.49e4 (7355) | 4.7e-5 | 0.35 | undecided |

The h difference of 1.07e-2 at c = −1.5, A − A\* = 1e-5, x⁺ = 119.5 is within the declared bound d/10. Every row's h
difference is on matched rays. Where family b is the best candidate its b is not above the column's smallest r, so the
second number of 8.6 does not arise.

The cells of the c = −1 rows (8.5), of 10000 on each slice. A cell has a partner when both coarser runs reach its r. "In
band" is the order band of #39, and "%" is of the partnered cells. "Within" is how far out of band cells reach above the
column's smallest r. The M columns are the difference of the two finest h on the cells no verdict uses.

| A − A\* | x⁺ | partnered | in band | % | median ratio | out of band | within | M there | no partner | M there |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e-5 | 40 | 9845 | 9678 | 98.3 | 3.992 | 167 | 0.25 % | 7.4e-4 | 155 | 2.8e-4 |
| 1e-5 | 80 | 9982 | 9837 | 98.5 | 3.994 | 145 | 0.042 % | 4.0e-4 | 18 | 5.2e-4 |
| 1e-5 | 119.5 | 9992 | 9734 | 97.4 | 3.997 | 258 | 12 % | 1.9e-3 | 8 | 1.9e-4 |
| 1e-4 | 40 | 9201 | 9029 | 98.1 | 3.938 | 172 | 0.3 % | 8.9e-4 | 799 | 3.2e-4 |
| 1e-4 | 80 | 9839 | 9668 | 98.3 | 3.950 | 171 | 0.038 % | 4.2e-4 | 161 | 6.8e-4 |
| 1e-4 | 119.5 | 9965 | 9722 | 97.6 | 3.960 | 243 | 8.9 % | 7.7e-4 | 35 | 5.3e-4 |
| 1e-3 | 40 | 8387 | 5846 | 69.7 | 4.012 | 2541 | 21 % | 4.0e-4 | 1613 | 5.7e-4 |
| 1e-3 | 80 | 9319 | 6647 | 71.3 | 4.003 | 2672 | 9.8 % | 2.8e-4 | 681 | 9.0e-4 |
| 1e-3 | 119.5 | 9772 | 7355 | 75.3 | 4.020 | 2417 | 6.4 % | 4.0e-4 | 228 | 5.0e-4 |

At A − A\* = 1e-3 fewer than 90 % of the partnered cells are in band, so the rows are undecided. At least a tenth of
their cells have a ratio of 2.15 or less, near first order. The cause was not looked for.

### 10.4 Against each candidate

**No static solution of V.** A static solution has the same smallest r on every ingoing ray and the same M(r) on every
slice (§1). Both fail between the slices at x⁺ = 40, 80 and 119.5, by these relative differences at the finest h:

| c | A − A\* | smallest r | M at equal r |
|---|---|---|---|
| −1.5 | 1e-5 | 0.77 | 2.7e3 |
| −1.5 | 1e-4 | 0.75 | 2.3e3 |
| −1.5 | 1e-3 | 0.73 | 1.3e3 |
| −1 | 1e-5 | 0.74 | 1.1e4 |
| −1 | 1e-4 | 0.73 | 1.1e4 |
| −1 | 1e-3 | 0.71 | 2.7e3 |

So no static solution of V matches, in closed form or not, [BF06]'s family at another throat b (c′ = cb²) included.
This does not use the order check, so it holds at A − A\* = 1e-3 too.

**Schwarzschild, Schwarzschild-de Sitter, family b.** d is 1.00 for the first two and at least 0.998 for family b,
wherever it is a number.

**#269's exact family** is not the late state:

- At L fitted from M (L = 1), no β brings the smallest r within 100 % on 9 to 12 of the 12 columns. Over every L and β
  the largest difference is at least 1.
- φ along the slices differs from that family's ±√2 arccos(r_min/r) by 1.88 to 2.12 rad. This uses no fitted constant.
- With K free on the slices the fit takes K = 0.022 to 0.026, against −2c/π = 0.955 (c = −1.5) and 0.637 (c = −1), and
  the smallest r is still off by 8.8 to 12 %.
- λ = r cos(φ/√2) is constant along a column in that family. At c = −1.5, A − A\* = 1e-4 it runs from 1.001 to 39, 97
  and 154 along the three slices.

### 10.5 What the state does

**The smallest r on a column moves outward.** From x⁺ = 100 to 119.5 it grows by 0.699 to 0.702 per unit x⁺ in all six
runs.

| c | A − A\* | x⁺ = 6 | 10 | 20 | 40 | 60 | 80 | 100 | 119.5 |
|---|---|---|---|---|---|---|---|---|---|
| −1.5 | 1e-5 | 1.06 | 1.07 | 3.53 | 16.20 | 29.87 | 43.73 | 57.67 | 71.31 |
| −1.5 | 1e-4 | 1.06 | 1.21 | 5.38 | 18.43 | 32.14 | 46.02 | 59.97 | 73.61 |
| −1.5 | 1e-3 | 1.14 | 1.99 | 7.39 | 20.66 | 34.41 | 48.30 | 62.26 | 75.91 |
| −1 | 1e-5 | 1.01 | 1.18 | 5.90 | 19.32 | 33.17 | 47.14 | 61.15 | 74.84 |
| −1 | 1e-4 | 1.05 | 1.82 | 7.54 | 21.08 | 34.95 | 48.93 | 62.95 | 76.64 |
| −1 | 1e-3 | 1.38 | 3.00 | 9.22 | 22.84 | 36.73 | 50.71 | 64.74 | 78.43 |

**At small x⁻ a slice still follows the member.** M stays within 1e-3 of the member's M(r) up to these x⁻ (r there):

| c | A − A\* | x⁺ = 40 | x⁺ = 80 | x⁺ = 119.5 |
|---|---|---|---|---|
| −1.5 | 1e-5 | 9.00 (20.6) | 9.93 (47.6) | 10.34 (75.0) |
| −1.5 | 1e-4 | 5.82 (22.7) | 6.68 (49.9) | 7.07 (77.3) |
| −1.5 | 1e-3 | 2.64 (24.9) | 3.44 (52.2) | 3.81 (79.5) |
| −1 | 1e-5 | 6.88 (23.0) | 7.55 (50.4) | 7.86 (77.9) |
| −1 | 1e-4 | 4.39 (24.7) | 5.02 (52.2) | 5.32 (79.7) |
| −1 | 1e-3 | 1.88 (26.4) | 2.48 (54.0) | 2.77 (81.5) |

**Then M leaves the member and grows as r³.** At c = −1.5, A − A\* = 1e-4:

- At x⁻ = 2 the slices have r₊ = 0.69 to 0.70, r₋ within 0.1 % of −r₊, and 2M/r at most 0.027.
- r₋ changes sign at the column's smallest r: x⁻ = 13.7, 14.1 and 14.3 on the three slices. At c = −1 it is x⁻ = 10.7,
  10.9 and 11.1.
- At x⁻ = 25, q = −2.793, −2.980, −2.9999 against −V/3 = −2.838, −2.986, −3.0000, and φ is −1.81, −2.10, −2.218
  against −π/√2 = −2.221.

So the region behind the smallest r approaches de Sitter at large x⁻. It is not one Schwarzschild-de Sitter spacetime:
the M₀ fitted to M = M₀ + (V/3)r³/2 there is −1.6e5 to −6.4e7 and differs between slices.

**#217's diagonal stays before the smallest r.** Its events sit here at x⁻ = 8.73 to 8.75 (c = −1.5) and 7.89 (c = −1),
with r = 3.8, 8.1, 12.8 and M = 0.448, 0.385, 0.362 at t = 20, 30, 40 (c = −1.5, A − A\* = 1e-4), as in §9 with
h = 0.005. This x⁻ settles while #217's x⁻ = t/√2 keeps growing. The slices have r₋ = −0.66 to −0.69 at x⁻ = 8 to 9.
So #217's r₋ → −5e-10 is its own x⁻ compressing, not r₋ vanishing in the geometry.

### 10.6 What this does not show

- Nothing after x⁺ = 119.5 or x⁻ = 25.
- At c = −1 above r = 6.2 the numbers rest on self-convergence. No planted truth reaches large r at late x⁺.
- R1 is not met. The reorder comparison is an estimate of the rounding, not a bound.
- Three slices are undecided.
- Below ρ_h the data are a continuation that #217's solution does not fix. Two continuations were compared (K3).

Not done: compensated sums in the kernel, and whether the low-x⁻ residual then converges at the finest pairs; a planted
check at large r and late x⁺ at c = −1.

### 10.7 Cost

One core of the Raspberry Pi 5. Development runs are not counted.

| stage | wall time |
|---|---|
| pilot | 3.1 h |
| controls, their mutations and planted | 0.25 h |
| runs | 10.0 h |
| record | 0.64 h |
| reorder | 0.25 h |
| gauge (for §9, and again after `record`) | 0.16 h |
| total | 14.3 h |

## Coordinator's review (#241)

Read: the design (§1 to §7), the amendments (§8), the results, the rulings on the issue and the diff. The files are those
the task names, plus a pointer line in `evolution.md`.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`, a copy of raw `I241-rpi5`), into
raw `I241-rpi5/mac_review` (`run_review.sh` there), with the branch head's script (65ac975a7339; the record's is
3a41f16454b7, and the later commits add post hoc diagnostics only):
- `record`: exit 1 in 21 min. Each of the 14 controls has the record's verdict, R1 failing as before. All 18 slice
  verdicts are the record's: 15 shown not to match, 3 undecided. The nine c = −1.5 rows are identical. In the nine c = −1
  rows a few diagnostic counts differ in the fourth digit (for example 9837 against 9835 cells in band, median ratio
  3.9919 against 3.9892); no verdict moves.
- `controls --only=K1 --mutate=shift`: exit 1, K1 fails.

Rulings, as posted on the issue.
- R1 stays not met (13 of 14 pairs), and `record` exits 1. A and B are not the check; B is printed post hoc.
- The verdicts proceed, quoting the reorder bound (M ≤ 1.7e-5, min r ≤ 1.2e-10) as post hoc evidence.
- R0's one-ulp model is a discrepancy. Compensated sums (C) become a recommended task.

Status: *numerical evidence*. No late slice on the A > A* side matches a named static solution of V, or #269's family. The
column's smallest r moves outward by about 0.70 per unit x⁺.
