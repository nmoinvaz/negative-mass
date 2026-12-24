# The V ln V term of #269's exact family at finite β, in #321's ray chart (#327)

Code [log_at_S_beta.py](log_at_S_beta.py), output of record [log_at_S_beta_output.txt](log_at_S_beta_output.txt), assembled from negative-mass-raw `I327-negative-mass-sprite1/runs`. Imports #321's ray and chart code
([log_at_S.md](log_at_S.md), `log_at_S.py`, read-only). Status words as in AGENTS.md: the order-by-order algebra is *checked symbolically* (truncated formal series, not a proof for all orders), the fits are
*numerical evidence*. No sentence here says a result is new (the literature was not read for it).

## 1. Design (written before the runs of record)

Written before the script `log_at_S_beta.py` and before any run of record (copy: `DESIGN.md` in the raw folder). Only a timing run of #321's ray code (one ray,
β = 0.3, 30 s to V = 1e-16) and a 10-line estimate of how much a truncated fit basis contaminates a slope (synthetic
series data, 6e-6 at a window top of 1e-5) preceded it. Status words as in AGENTS.md. No sentence says a result is new.

### 1. Problem and setting

#269's family at c = −1, b = 1 (K = κ = 2/π, L = 1), ingoing chart, β finite:
`r = λR, λ² = 1 + βe^{Kv}, F = A − 2ρλ′/λ + 1/λ² − 1`, so `F = A(ρ) − (1 + Kρ) s/(1 + s)`, s = βe^{Kv}.
`A(y) = −y² + κ(y + (y² + 1) arctan y) = 2κy − y² + (2κ/3)y³ − …`.

Chart of #321 Route B (imported, not copied: `log_at_S.Fam`, `Fam.ray`, `Fam.Fin`, `check_B1`, `growing_values`, `amplitudes`,
`Pi_of`, `build_background`): V = e^{κv}, L = ln V; the outgoing ray `dρ/dv = F/2` is labelled by U = −ρ_b/V_b, its ρ at the
base ray V_b. The observable is ρ(V; V_b, U, β) along the ray. In V: `V ρ_V = F/(2κ)`.

Series ansatz `ρ = Σ_{n≥1} Vⁿ P_n(L)`, deg P_n ≤ n. Order n of the ODE: `(n − 1)P_n + P_n′ = S_n(L)` (′ = d/dL), S_n built from
lower orders. n = 1 is the resonance: `P_1′ = −β/(2κ)`, so `P_1 = C − (β/(2κ)) L`; C = C(U, V_b, β) is the constant of
integration. Every order n ≥ 2 is solved uniquely. **The prediction: the coefficient of V ln V in ρ is c₁ = −β/(2κ) at every β,
for every ray, whatever A is.** (The label U enters only through C.)

### 2. How the coefficient is read (two readings, a bar for each)

| reading | what | status | bar |
|---|---|---|---|
| **O**, order by order | solve `(n−1)P_n + P_n′ = S_n` over ℚ(κ, β, C), N = 6; read the L coefficient of P_1; the ODE residual of the series vanishes through V^N | *checked symbolically* (truncated formal series, not a proof for all orders) | exact: difference simplifies to 0 |
| **F**, fit | integrate the ray with `Fam.ray` (30 digits), sample q = ρ/V at V = 10^(−k/2), k = 10 … 32 (23 points, V = 1e-5 … 1e-16), least squares (QR, 50 digits, scaled columns) on `{1, L, V·L^{0..2}, V²·L^{0..3}}`; c₁ is the L coefficient | *numerical evidence* | \|c₁/(−β/(2κ)) − 1\| < 1e-6 (the issue's bar; expected ~1e-10) |

Series against numerics (N2): the series of reading O at numeric β, κ, with C found by matching ρ at V₀ = 1e-4, reproduces ρ at
V = 1e-5, 1e-6, 1e-8, 1e-12 to 1e-12 relative (truncation at N = 6 is ~1e-21 by estimate), and C agrees with the fit's constant to 1e-10.

### 3. Planted truth and controls (written first)

**Series mode (`series`, exact):**

| id | planted case | pass rule |
|---|---|---|
| S0 | (a) the coefficients of A from the closed formula equal sympy's series of A; (b) at β = 0 the series equals #321's static background `build_background(1)["rho"]` with Π = CV: `P_n = g_n Cⁿ`, n ≤ N; (c) planted resonant ODE `Vρ_V = ρ − βV/(2κ)`: `P_1 = C − (β/2κ)L`, `P_n = 0` (n ≥ 2); (d) planted non-resonant `Vρ_V = ρ − βV²/(2κ)`: `P_1 = C`, `P_2 = −β/(2κ)`, no L anywhere | all exact (difference 0) |
| S1 | reading O on the family: c₁ = −β/(2κ); no dependence of c₁ on C; ODE residual through V^N is 0 | exact |
| S2 | reparametrization to first order in a: ρ_a(V) = ρ(V(1 + aβ ln V)), `D = ∂_aρ_a|₀ = β L (Vρ_V)`. From the series: V L coefficient of D is `β(C − β/(2κ))`, V L² coefficient is `−β²/(2κ)`; so the log coefficient of ρ_a is `−β/(2κ) + aβ(C − β/(2κ))`, and C is the only place U enters | exact |
| S3 | K ≠ κ: forcing exponent p = 1 + δ at order 1 gives `−β/(2κδ) V^{1+δ}`, no log; `lim_{δ→0} [−β/(2κδ)](V^{1+δ} − V) = −(β/(2κ)) V ln V` | exact |
| S4 | linear limit: δφ = √2 ∂_βρ at β = 0 (ρ = O(V)), so the ln V coefficient of ∂_Vδφ is √2·c₁/β = −√2/(2κ) = −(√2/κ)c₂ with c₂ = 1/2, the coefficient of #321 (Route A, q = −c₂/κ in δθ); at κ = 2/π, −(π/√2)c₂ | exact |

**Check mode (`check`, 30 digits):**

| id | what | pass rule |
|---|---|---|
| F1 | `log_at_S.check_B1` (the family solves vv, vρ, ρρ, θθ and the scalar equation of #321's Ricci tensor, β = 0.3, −0.4) | #321's bar, 1e-20 |
| P1 | planted resonant ray, `Fin = 2κy − βV` through `Fam.ray`: ρ vs closed form `V(C − (β/2κ)L)`; then the fit | ray vs closed form < 1e-20 relative at 6 V; fit c₁/(−β/2κ) − 1 < 1e-12 |
| P2 | planted non-resonant ray, `Fin = 2κy − βV²`: closed form `CV − βV²/(2κ)`; fit | closed form < 1e-20; \|c₁\| < 1e-12 |
| P3 | planted near-resonant ray, `Fin = 2κy − βV^{1.01}`: closed form `V(C − (β/(2κδ))V^δ)`, δ = 0.01. The estimator must tell it from the resonant case | closed form < 1e-20; \|c₁/(−β/2κ) − 1\| > 0.05 (expected ~0.2, from V^δ ~ 0.8) |
| N1 | reading F on the family at β = ±0.3, ±0.05, six rays each: (V_b, U) = (1, −0.5), (1, −1), (0.05, −0.5), (0.05, −1) (#321's four), (1, 0), (1, 0.5) | \|c₁/(−β/2κ) − 1\| < 1e-6 at all 24 |
| N2 | series against numerics (Sec. 2), same 24 rays | 1e-12 relative at 4 V; C to 1e-10 |
| N3 | reparametrization: D(V) = [ρ(V(1 + hβL)) − ρ(V(1 − hβL))]/(2h), h = 1e-8, sampled at the same V, fit on `{1, L, L²; V·L^{0..3}; V²·L^{0..4}}` (D/V). VL coefficient vs `β(C − β/(2κ))`, V L² coefficient vs `−β²/(2κ)`, C from reading F of ρ itself | each to 1e-6 relative to `|β|(|C| + |β|/(2κ))`, all 24 rays; the regression of D_VL on C over the six rays has slope β and intercept −β²/(2κ) to the same bar |
| T1 | β → 0 through #321's code: (i) `growing_values` at (V_b, U) = (1, −0.5) with ε = 1e-9, slope of ∂_Vδφ over `−(π/√2)c₂` (c₂ from `amplitudes`), #321's B2 reading: bar 1e-4 (their value 1.00000175); (ii) my reading F at β = ±1e-5, `c_lin = (c₁(+) − c₁(−))/(2β)`, √2 c_lin over `−(π/√2)c₂`: bar 1e-6; (iii) U-proportional at first order in β: D_VL/β at β = 1e-5 against `Π(ρ_b)/V_b` (= −U_K, #321's Kruskal label) | (i) < 1e-4, (ii) < 1e-6, (iii) < 1e-3 absolute (the O(β) remainder is ~1e-5) |

Reading of the issue's second item (settled by S2 before the runs): the shift of the V ln V coefficient is `aβ(C − β/(2κ))`
to first order in a, not `aβC`. It is linear in the ray's own V-coefficient C, so it vanishes on one ray and is the only place
U enters; but "proportional to U" holds exactly only at first order in β, where C = Π(ρ_b)/V_b = −U_K. At finite β the
split of the shift into a U-proportional and a U-independent part depends on where U = 0 is put (C depends on the base ray: C(0) ≈ (β/2κ) ln V_b),
and the constant −aβ²/(2κ) is O(β²). N3 tests the exact relation; T1(iii) tests the first-order-in-β reading. Reparametrization
at finite a (not first order) is not a power series in V and ln V (`V = V′/(1 + aβ ln V)`), so it is not tested.

### 4. Mutations: declared fire sets (before the runs of record)

Each is run once and must exit non-zero; its fired set (checks with `[FAIL]`, union over its jobs) is compared with the declared one.
Mutation names differ from #321's. In `check`, K101 and beta_sign set `log_at_S.MUT` to #321's own `rate` and `beta` before building the family.

| mutation | mode | what | declared fire set |
|---|---|---|---|
| K101s | series | forcing exponent at order 1 is 1.01 (K → 1.01κ): no resonance | S1, S2, S4 |
| a2s | series | A″(0) × 1.01 in the series | S0 (S1 stays: c₁ does not depend on A) |
| K101 | check | K → 1.01κ in the family (#321's `rate`), chart still V = e^{κv} | F1, N1, N2, N3, T1 |
| beta_sign | check | sign of β in F only (#321's `beta`) | F1, N1, N2, N3, T1 |
| window | check | fit window V = 10^(−k/2), k = 2 … 14 (up to 0.1) | N1, N2, N3, T1 |
| fit_bias | check | fit basis `{1, L}` for ρ/V, `{1, L, L²}` for D/V: the Vⁿ columns dropped | P2, N1, N2, N3, T1 |
| reparam_sign | check | D from V(1 − aβ ln V) in place of V(1 + aβ ln V) | N3, T1 |

P1 and P3 are fired by no mutation (P1's closed form lies in every basis; P3 asserts a difference). The planted S0(b–d) are fired
by `a2s` only through (b); S0(c), (d) have no mutation. Blind spots are kept in the note.

### 5. Process

Series 1 process. Check: one β per job (N1–N3, six rays, ~4 min), one misc job (F1, P1–P3, T1). At most 4 processes at once, each
under ~20 min, results line by line, logs in the raw folder. Stop at 3 h.

## 2. Answer

**1. The coefficient of V ln V in ρ is −β/(2κ) at every β tried, to 1e-19.** Order by order, the ODE `Vρ_V = F/(2κ)` has the resonance `P_1′ = −β/(2κ)`, so `ρ = V(C − (β/(2κ)) ln V) + O(V² ln² V)` for every
ray, with C the only place the label enters (S1: exact, residual zero through V⁶). The fit of the integrated rays gives the same number at β = ±0.3, ±0.05 on 24 rays (N1: relative errors ≤ 1.3e-19; bar 1e-6), and the
series reproduces the rays to 1e-19 (N2). At β → 0 it is #321's linear coefficient: S4 exactly, and through #321's code T1 (ii) −3e-22 against the linear reading of #321 (its own B2 reading, 1.75e-6 at V = 1e-8, is its finite-V remainder).

**2. The reparametrization shifts the log coefficient by `aβ(C − β/(2κ))` to first order in a, not by `aβC`.** The shift is linear in the ray's own V-coefficient and is the only place U enters; the U-independent part −β/(2κ) is
the same on every ray (S2 exact; N3: 1e-15 on 24 rays; regression slope β and intercept −β²/(2κ) to 1e-19). "Only U-proportional terms" holds exactly at first order in β, where C = Π(ρ_b)/V_b = −U_K (T1 (iii): D_VL/β
differs from it by 6.5e-6 at β = 1e-5, the O(β) remainder). At finite β C(U) depends on the base ray and has no preferred zero: the constant −aβ²/(2κ) is O(β²), and the split into a "U-proportional" and "U-independent" part
depends on where U = 0 is put. A reparametrization at finite a is not a series in V and ln V (S2's note) and was not tested.

**3. K → 1.01κ removes the V ln V term, and the estimator sees it.** Order 1 then has `−β/(2κδ) V^{1+δ}` (δ = 0.01; S3, with the limit δ → 0 giving −(β/2κ)V ln V). Over V = 1e-5 … 1e-16 the fit still reads a
slope, 0.7388 of −β/(2κ), the window average of V^δ (the planted P3 gives 0.738828 on the closed form; K101 gives 1 − 0.261 = 0.739 on the family). N1 fires at 0.261 against the bar 1e-6.

| acceptance of the issue | result |
|---|---|
| the V ln V coefficient of ρ against −β/(2κ) to 1e-6 at β = ±0.3, ±0.05 | S1 exact; N1 ≤ 1.3e-19 at 24 rays; N2 series against rays 1.1e-19 (β = 0.3) |
| a reparametrization V → V(1 + aβ ln V) shifts only U-proportional terms | the shift is `aβ(C − β/(2κ))` (S2 exact, N3 ≤ 4e-15): linear in the ray's own coefficient C, equal to U-proportional at first order in β (T1 iii); not U-independent-free at finite β, see answer 2 |
| a mutation K → 1.01κ removes the log | S3 exact: no V ln V in the series; K101 fires F1, N1, N2, N3, T1 as declared (N1 relative error 0.261) |
| each check has a mutation with a declared fire set | 6 of 7 observed sets equal the declared ones; `narrow` fired a subset; `window` was replaced (Sec. 4) |

## 3. Numbers

N1, per β (six rays each, `log_at_S_beta_output.txt`): the fit constants, c₁ = −β/(2κ) = ∓0.2356194490192 (±0.3), ∓0.0392699081699 (±0.05).

| β | max N1 relative error | N2 series vs ray (max) | N3 D_VL error (max, relative to scale) | regression intercept (−β²/2κ) |
|---|---|---|---|---|
| 0.3 | 1.3e-19 | 1.1e-19 | 3.8e-15 | −0.07068583471 (same) |
| −0.3 | 2.2e-21 | 3.6e-22 | 3.8e-15 | −0.07068583471 (same) |
| 0.05 | 3.5e-20 | 1.0e-21 | 1.2e-16 | −0.001963495408 (same) |
| −0.05 | 3.9e-21 | 5.8e-23 | 1.2e-16 | −0.001963495408 (same) |

The constant of integration depends on the base ray: at V_b = 1, U = 0, C = 0.052847 (β = 0.3), 0.050881 (−0.3), 0.0014452 (0.05), 0.0014361 (−0.05): not 0 although Π(0) = 0 at β = 0; C(0) ≈ 0.57 … 0.59 β² on these four.
Between V_b = 1 and 0.05 at β = 0.05, U = −0.5: C = 0.8406 and 0.3946. Planted P1–P3 (closed forms against the integrated ray: 2.8e-30; the fit returns −β/(2κ) to 1e-29 in P1, c₁ = −2e-31 in P2).
T1: #321's B2 reading at V = 1e-8: 1.000001748 (their 1.00000175); my c₁/β against the linear value −1/(2κ): −3.1e-22; D_VL/β at β = 1e-5: 0.7653849345 against Π(ρ_b)/V_b = 0.765378426.

The V² ln² V coefficient of ρ is `−β²/(8κ³)` (the printed P_2 of the series output), a closed form for the first term past the resonance.

## 4. Mutations: declared against observed

| mutation | mode | declared | observed | |
|---|---|---|---|---|
| K101s | series | S1, S2, S4 | S1, S2, S4 | equal |
| a2s | series | S0 | S0 | equal |
| K101 | check | F1, N1, N2, N3, T1 | F1, N1, N2, N3, T1 | equal |
| beta_sign | check | F1, N1, N2, N3, T1 | F1, N1, N2, N3, T1 | equal |
| fit_bias | check | P2, N1, N2, N3, T1 | P2, N1, N2, N3, T1 | equal |
| reparam_sign | check | N3, T1 | N3, T1 | equal |
| narrow | check | N1, N2, N3, T1 | N2, N3 | **different** |
| window (superseded) | check | N1, N2, N3, T1 | none | **different** |

**What went wrong.** `window` (fit window up to V = 0.1) was declared to fire N1, N2, N3 and T1. Its N job crashed (a ray from V_b = 0.05 cannot be evaluated at V > V_b: ValueError) and its M job fired nothing: with the full
basis the fit reads T1 (ii) to 5e-10 even at V = 0.1. I replaced it by `narrow` (V = 1e-2 … 1e-5, 13 points, the same declared set) and ran it once. It fired N2 (C differs by 1e-7) and N3 (errors 4e-9 … 6e-6), and not N1
(relative errors about 1e-7 …, below the bar 1e-6) or T1. The bar 1e-6 is therefore not sensitive to the fit window; it is sensitive to the basis (`fit_bias`: N1 2.5e-5) and to the physics (K101, beta_sign). Neither declared
set was retuned and no bar was changed. The logs of `window` are kept in the raw folder (`mut_window_*`).

Blind spots, kept: P1 and P3 and S0 (c), (d) are fired by no mutation; F1 is fired only by the two mutations of the family; the series mutations act on the order-1 exponent and on A″(0) only; the series and the fit share the ODE
(N2 ties them, but both are built from the same F; the independent part is #321's `Fam.ray`, its Taylor integrator and `check_B1`).

## 5. What this does not show

- That the nonlinear solution is not smooth at S. The log is in ρ(V, U; β) at fixed U in the chart V = e^{κv}. The first-order reparametrization changes the coefficient by `aβ(C − β/(2κ))`, which depends on U through C, so no
  single V → V(1 + aβ ln V) removes the term on all rays; but reparametrizations at finite a, other functions of V, and gauges that mix V and U were not examined.
- Behavior at U = 0 (H⁺) beyond the rays U = 0 at V_b = 1 and 0.05: the log is read along rays at V → 0 (near H⁻); rays with U = 0 at V_b are rays from the throat, whose label is base-ray dependent at finite β.
- Other members and L ≠ 1. c = −1, b = 1 only (K = κ = 2/π).
- Anything beyond V = 1e-16 … 1e-5, and anything past the truncation N = 6 of the series (the series matches the rays to 1e-19 at V ≤ 1e-5, which tests orders ≤ 6 only).
- The decaying partner (ln U at V → 0 along the other family of rays).

## 6. Reproduce

From this directory, `~/venv/bin/python`, `OMP_NUM_THREADS=1`, `nice -n 10`:

```
log_at_S_beta.py series [--mutate=K101s|a2s]                              # S0–S4, 6 s
log_at_S_beta.py check N --beta=0.3 [--mutate=K101|beta_sign|narrow|fit_bias|reparam_sign]   # N1–N3, six rays, 165 s per β (0.3, -0.3, 0.05, -0.05)
log_at_S_beta.py check M [--mutate=K101|beta_sign|narrow|fit_bias|reparam_sign]              # F1, P1–P3, T1, 170 s
log_at_S_beta.py mutations DIR mut_                                      # fired sets of DIR/mut_<name>_*.log against the declared ones
```

`log_at_S_beta_output.txt` is the final `series`, the four `check N`, `check M` and `mutations` (the logs `final_*` and `mut_*` of the raw folder). The first runs of record (same results line by line, script before the
`narrow` replacement) are `check_N_b*`, `check_M`, `series_run`.

## Coordinator's review (#327)

Read: the design (raw `DESIGN.md`, written before the script and the runs of record), the results, the discrepancies and the
diff. The files are those the task names; `log_at_S.md` gains only the done mark under task 1.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I327-negative-mass-sprite1/mac_review` (`run_review.sh` there), 5 min: `series` 5 of 5; `check N --beta=0.3` 3 of 3;
`check M` 5 of 5; `check N --beta=0.3 --mutate=K101` fails N1, N2 and N3. All are the sprite's verdicts.

Remarks.
- The coefficient of V ln V in ρ is −β/(2κ) at every β tested, *checked symbolically* order by order (N = 6) and fitted to
  1e-19 on 24 rays. This is a statement about #321's ray chart. Whether some reparametrization removes the term, and so whether
  the nonlinear solution is smooth at S, is not settled here. To first order in a, a ray-independent V → V(1 + aβ ln V) cannot
  remove it, because the shift aβ(C − β/(2κ)) varies with the ray through C. Finite a is open.
- The issue's "shifts only U-proportional terms" holds at first order in β. At finite β the shift has a ray-independent part
  −aβ²/(2κ). This is reported as a difference from the issue's statement.
- `window` was a faulty mutation (it crashed in N and fired nothing in M). `narrow` fired N2 and N3 but not N1 or T1. The 1e-6
  bar does not see a narrow fit window; the note lists this among its blind spots. No bar moved.

Status: the resonance *checked symbolically*; the fits *numerical evidence*.
