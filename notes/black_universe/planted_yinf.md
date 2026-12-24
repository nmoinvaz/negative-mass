# Planted Y_∞: exact data of #262's second solution through #322's solver (#336)

Code [planted_yinf.py](planted_yinf.py). Builds on #322 ([remainder.md](remainder.md), `remainder.py`, read-only imports), #302 ([horizon_basis.md](horizon_basis.md)), #262 ([cminus1_mode.md](cminus1_mode.md)) and #248
([horizon_sector.md](horizon_sector.md)). Raw output: negative-mass-raw `I336-dh170/`. Python 3.14.10, numpy 2.5.4, scipy 1.18.1, sympy 1.14.0, numba 0.68.1 (`~/Source/negative-mass-venv314/bin/python`).
Status words: *checked symbolically*, *numerical evidence*. This section is the design, written and committed before any run of record; it says nothing is new.

## 1. Design (fixed before the runs of record)

**The question.** #322 found that the remainder of smooth data grows at the rate κ with Y_rem/R = a V + …, a/c₂ = −J/I₀ = Y_∞/Y_ref − 1. Its planted controls had the rates of Y_ref's time reverse and known functions at
the nodes. None was a solution of the linear system with rate κ. Here the exact solutions V Y_b and V Y_∞ of #262 are built as ray data, evolved by #322's marcher, and read by #322's fit.

### 1.1 The exact data

Background (c = −1, κ = K = 2/π): R = √(1+ρ²), φ = √2 arctan ρ, A(ρ) = −ρ² + K(ρ + R² arctan ρ) = ρ a(ρ), a(0) = 2K, A′ = 2(K − ρ + ρA)/R², tortoise dx = dρ/A, e^{2κx} = ρe^{2H}, H′ = K/A − 1/(2ρ),
J(ρ) = ∫₀^ρ w, w = 2Kρe^{−2H}/(AR²), I₀ = J(∞) = 1.0149036099284.

**Ingoing chart.** ds² = −F dv² + 2G dv dρ + r² dΩ² with background r = R, F = A, G = 1 and φ fixed. A mode `e^{κv}(δr, δF, δG) = e^{κv}(Y, f, g)(ρ)`, δφ = 0, is built from Y:

| piece | formula | where it comes from |
|---|---|---|
| Y_ref | Y = R, f = −2(1 + Kρ), g = 0 | #302's growing mode (twice its β = 1 unit) |
| Y_b | Y = R J | #262 |
| Y_∞ | Y_ref − Y_b/I₀ | #262, regular on the horizon, outgoing at infinity |
| g′ | 4K²e^{−2H} T/a², T = (arctan ρ − ρ)/ρ³ (series for \|ρ\| < 0.1), g(0) = 0 | (ρρ) equation; g(0) is the gauge constant of v → v + c e^{κv} |
| f − 2Ag | X/R³, X a combination of Y, Y′, Y″ with coefficients polynomial in ρ and A (`prof` in the code) | (vρ) and (vv) equations; they depend on (f, g) only through f − 2Ag |
| f | (f − 2Ag) + 2Ag | |

f(0) = −4K for Y_b, −2 for Y_ref; f, g and the profiles are analytic through ρ = 0 (no 1/ρ, no 1/A). The vector v → v + c e^{κv} adds (f, g, Y) = (2κcA, κc, 0), which is why only f − 2Ag is fixed.
Y_b ∼ ρ^{3/2} in the tortoise variable x (e^{2κx} = ρe^{2H}), which is not smooth at the horizon. In the Kruskal chart the function V Y_b = V R J(ρ(Π)) is analytic: J(ρ) = ρ − 7ρ³/18 + … is analytic in ρ, and ρ is analytic in Π through Π = 0.

**Double-null gauge.** The Kruskal chart of #248 has V = e^{κv}, U = −e^{−κu}, Π = −VU, metric −2e^{−F}dVdU. The vector ξ^u with

```
W = g − f/A,   ∂_V ξ^u = W(ρ(Π))/κ,   ξ^u = 0 on V = V0,   ∂_U ξ^u = −(1/κ) ∫ V′ W_ρ G dV′  (G = κ e^{−F})
δr  = Y V − ξ^u A ρ/(2R),    δφ = −ξ^u A/(√2 R²),    δF = ½A′ ξ^u + κ U ∂_U ξ^u − g V
```

brings the mode to double-null form (#302 for Y_ref, where g = 0 and the formulas are `horizon_basis.g_fields`). The data are amp × these fields on the two rays of #322's march, RECT_G = (V0, V1, U0, U1) = (0.05, 24, −2, 0.06):
the ray V = V0 (ξ^u = 0, along U, through the horizon U = 0) and the ray U = U0 (ξ^u from the quadrature, along V, at Π = 2V ≥ 0.1). amp = β/2 = 1e-3, so the Y_ref datum has c₂ = 1e-3 as in #322, the Y_b datum has
Y/R = amp V J(ρ(Π)) and the Y_∞ datum Y/R = amp V (1 − J(ρ(Π))/I₀). All three are built (`ref` is the control).

### 1.2 Smoothness

- Y_b, Y_∞ and Y_ref in V·Y form are analytic in (V, U) for V > 0, including both horizons and the interior to Π ≈ −0.30 (the cap of #322's march; the interior ends at Π = −0.37, ρ → −∞).
- ξ^u = B(V, U)/U with B analytic for V ≥ V0 > 0 (W = g − f/A has a simple pole at the horizon A = 0, since f(0) ≠ 0). A ξ^u and U ∂_U ξ^u are analytic, so the 1/U terms of δF cancel. The check S1 tests this on the fields, not on the argument.
- The ray V = V0 has ξ^u = 0: the data are the analytic functions of the closed form through ρ = 0. The ray U = U0 = −2 has A ≠ 0 (ρ ≥ 0.04). The gauge vector ξ^u is singular only at V = 0 (the lower end of its integral); V0 = 0.05 is the lower edge #302 used. **If S1 or C2 had failed on a ray, this section would stop here and report it; they pass (Sec. 1.3).**

### 1.3 The checks of the data (before any evolution)

All thresholds are set here. Each can fail (Sec. 1.6). A failing check on real data stops the work until its cause is known; no threshold is loosened.

| id | check | threshold |
|---|---|---|
| E0 | the static ingoing background solves the (vv), (vρ), (θθ) equations with one V(ρ) (sympy 4D Ricci, `derive`) | spread of V ≤ 1e-12 |
| E1 | (Y, f, g) of Y_ref, Y_b, Y_∞ solve the linearized (vv), (vρ), (ρρ), (θθ) and wave equations of the ingoing chart at ρ = −0.9 … 3 (the equations are derived from the 4D Ricci tensor, independent of the builder; f′, f″ by sixth-order differences) | residual ≤ 2e-9 |
| C0 | the builder's Y_ref equals `hb.growing_ray_data(β = 2)` on both rays (h = 0.01) | ≤ 1e-10 |
| C1 | J(ρ), I₀ of the script equal `rm.closed_form` and #262's I₀ | 1e-11, 1e-12 |
| C2 | linearized Raychaudhuri equations along the two actual data arrays: δr_VV + F_V δr_V + r_V δF_V − ½φ_V² δr − rφ_V δφ_V = 0 and its U form (jets from `hs.jetsK`, sixth-order differences, h = 0.0025) | residual ≤ 1e-6 of the largest term |
| C3 | #322's linear system U_VU = B₀U + B_pU_V + B_mU_U (`hs.coefK`) at 8 interior points (Π = 0.88, 0.75, 3, −0.1, −0.15, −0.1, −0.2, −0.06) for the three data, fourth-order differences at steps 0.01 V and 0.02 V (and 0.01 \|U\|, 0.02 \|U\|), extrapolated | residual ≤ 1e-6 of the largest term |
| S1 | the fields at V = 1 across U = 0 (12 points, none at 0) fit a degree-9 polynomial | relative residual ≤ 1e-8 |
| C4 | Y_∞ built directly equals Y_ref − Y_b/I₀ built separately | ≤ 1e-9 |

C2 and C3 share no code with the builder except the fields they test; C3 uses #322's own coefficients, so it tests the data against the system the marcher solves. The sign of the constraint in C2 is fixed by Y_ref, whose data is #302's.
In development (`planted_yinf.py cchecks`, `derive`) all pass: E1 ≤ 6.3e-10, C0 1.1e-12, C1 4.2e-13, C2 ≤ 1.2e-8, C3 ≤ 4.1e-9, S1 ≤ 3.0e-10, C4 8.3e-13. The runs of record repeat them.

### 1.4 The reading (unchanged, by import)

`rm.stream_run(UL, UR, RECT_G, h, PIS_ALL, centers)` with h = 0.00125, 0.000625, 0.0003125 and centers Hp05, Hp1 (V = 0.5, 1 on U = 0); `rm.c_read(ro, "g")` for (c₁, c₂); `rm.series` at Π = −0.1, 0.5, 1 (ρ = −0.3114,
0.6819, 1.0000) with 8-point interpolation; `rm.analyse` (Richardson of the two finest pairs, `fit_poly3`: Y_rem/R = aV + b + d/V on V ∈ [8, 24]; `fit_power` for the window exponent α). Q = a/c₂.

For Y_∞ the remainder is −c₂ V J(ρ(Π))/I₀ exactly, so the planted answer is a = c₂Q_pred, Q_pred = −J/I₀, b = d = 0. For Y_b the horizon values vanish (c₁ = c₂ = 0), Y/R = amp V J(ρ(Π)) and a/amp = J(ρ(Π)).
The control `ref` is #322's planted zero (P1) through this builder.

### 1.5 Acceptance (fixed here; abs = absolute)

| id | what | threshold |
|---|---|---|
| A0 | Y_ref: max \|Y_rem/R\|/(\|c₂\|V) over V ∈ [8, 24] falls by 3.5 … 4.5 per halving of h and is ≤ 1e-5 after Richardson (#322's P1) | as stated |
| A1 | Y_∞: \|a/c₂ − Q_pred\| (Richardson h = 0.000625, 0.0003125) at the three Π; \|Q(R1) − Q(R2)\| (the pair 0.00125, 0.000625); \|c₂/amp − 1\|; \|α − 1\| | 1e-3 abs; 1e-3 abs; 1e-3; 0.01 |
| A2 | Y_b: \|a/amp − J(ρ(Π))\| at the three Π; the pair change; \|c₁\|, \|c₂\|, \|b\| over amp | 1e-3 abs; 1e-3 abs; 1e-3 |
| A3 | linearity of the evolution: Y_∞'s series equals the Y_ref series − Y_b series / I₀ on the window, over amp | ≤ 1e-8 |
| A4 | h² convergence of the raw readings (no Richardson) at h = 0.00125, 0.000625, 0.0003125: errors \|a_h/c₂ − Q_pred\| (Y_∞) and \|a_h/amp − J\| (Y_b) at each Π; each ratio of consecutive errors in [3.5, 4.5] where the first error of the pair is ≥ 1e-4 (the second, a quarter of it, is then above #322's P1 floor 1e-5); the other ratios are only reported | as stated |

### 1.6 Mutations and their expected effects

`--mutate=NAME` on `derive`, `cchecks`, `check`. Data mutations are judged on E, C, S checks (they change the data, so the evolved result would only be a different non-solution). Reading mutations are judged on
the A checks from the stored readouts. The expected effects are computed (`planted_yinf.py predict`) from the linear operators applied to the closed-form change of the data, or from the closed form (J, I₀) of the readings.
The declared fired sets are over E0, E1, C0–C4, S1, A0–A4; `planted_yinf.py mutations DIR PREFIX` compares them with the stored logs.

| mutation | what it does | expected effect (computed) | declared fired set |
|---|---|---|---|
| `h_sign` | f − 2Ag → −(f − 2Ag) in Y_b, Y_∞ | E1 residual 1.94e1 (Y_b), 1.92e1 (Y_∞); W's residue at A = 0 flips sign, so the 1/U terms of δF no longer cancel: S1 2.1e-1; C2 1.2, C3 1.7 | E1, C2, C3, S1 |
| `g_drop` | g = 0 (f kept) in Y_b, Y_∞ | E1 residual 3.21 (Y_b), 3.16 (Y_∞); C2 4.7e-2, C3 5.9e-1 (Y_b) | E1, C2, C3 |
| `xi_off` | ξ^u = 0 everywhere | C0 deviation 1.04e2 (the dropped terms of β = 2 data on the ray U = −2, from `hb.xi_line`); the E equations do not see ξ^u; C2 1.2 (Y_ref), C3 2.2 | C0, C2, C3 |
| `dF_off` | δF without −gV | C2 2.9e-2 (U = −2), 2.5e-2 (V = 0.05) of the largest term (ΔF = gV, Y_b); C3 3.9e-1; Y_ref has g = 0 and is unchanged | C2, C3 |
| `I0_off` | Y_∞ = Y_ref − Y_b/(1.01 I₀) | Q = −J/(1.01 I₀): \|ΔQ\| = 0.0099 \|J/I₀\| = 2.9e-3, 5.7e-3, 7.3e-3 at Π = −0.1, 0.5, 1 (A1 fires at all three); the data is still a solution (E1, C2, C3 pass); C4 3.9e-1 and A3 compare with the true I₀; A4: the error does not fall with h | C4, A1, A3, A4 |
| `J_sign` | the sign of J in the predictions | \|ΔQ\| = 2\|J\|/I₀ = 0.592, 1.147, 1.465 (A1); \|Δ(a/amp)\| = 2\|J\| = 0.601, 1.165, 1.487 (A2); A4: errors constant in h | A1, A2, A4 |
| `pi_off` | the series are read at 1.05 Π | \|ΔQ\| = 1.8e-2, 1.2e-2, 9.6e-3 (A1); \|Δ(a/amp)\| = 1.8e-2, 1.2e-2, 9.7e-3 (A2); A4: errors constant in h; A0 (Y_rem = 0 at every Π) and A3 do not change | A1, A2, A4 |
| `c2_sign` | c₂ → −c₂ in the subtraction | Y_rem gains 2c₂V: A0 floor ≈ 2, A1 \|ΔQ\| = 2, A4 errors constant in h | A0, A1, A4 |

The numbers of the E, C and S rows are from development runs of each mutation (`derive`, `cchecks`); the A rows are computed from the closed forms (`planted_yinf.py predict`). Reading mutations leave E, C, S unchanged and those checks are not rerun under them.

(The no-effect cases are also fixed: `J_sign`, `pi_off`, `c2_sign`, `I0_off` leave E, C, S unchanged because they act on the readings or on a combination coefficient; `c2_sign` leaves A2 and A3 unchanged: c₂ ≈ 0 for Y_b, so the shift 2c₂/amp is small, and the mutation is linear in the data. If A2 fires under `c2_sign` it is a discrepancy and is reported.)

### 1.7 Runs, cost, stop conditions

| item | what | runs |
|---|---|---|
| `ref` | Y_ref, the planted zero | 3 (h = 0.00125, 0.000625, 0.0003125) |
| `b` | V Y_b | 3 |
| `inf` | V Y_∞ | 3 |
| `inf_I0off` | Y_∞ with 1.01 I₀ (the mutation `I0_off`) | 3 |

#322 measured about 280 s per item over the three h on its machine; the finest h dominates. Projected here at one process at `nice -n 19`: 12 evolutions, well under 24 h (the coordinator's limit), so no reduced plan.
The pilot is h = 0.0003125 of `inf`, timed, under `systemd-run --user -p RuntimeMaxSec=7200` (stop condition: 2 h of wall, about 20 × the expected time, or a non-finite value in the readout). Up to 2 processes
while the 1-minute load average of the machine is ≤ 18, 1 above it; `OMP_NUM_THREADS=1`. The readouts (npz) stay in the local cache; raw folder `I336-dh170` holds logs, readout series and the figure.

Results follow in Sec. 2 after the runs.
