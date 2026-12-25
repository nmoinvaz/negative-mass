# Does the c = −1 growing mode have finite energy at S? (#328)

Code [mode_energy.py](mode_energy.py), output of record [mode_energy_output.txt](mode_energy_output.txt), assembled from negative-mass-raw `I328-negative-mass-sprite1/runs`. Imports #321's series solver
([log_at_S.md](log_at_S.md), `log_at_S.py`, read-only). Sources read before the design: #321 (`log_at_S.md`, `log_at_S.py`), #302 (`horizon_basis.md`), #322 (`remainder.md`), #327 (`log_at_S_beta.md`), and Paper IV's
item "Regular data, singular mode" (`paper/4-black-universes/main.tex`, l. 399–406). Status words as in AGENTS.md. No sentence here says a result is new (the literature was not read for it).

## 1. Design (written before the runs of record)

Written before `mode_energy.py` existed and before any run of record (copy: `DESIGN.md` in the raw folder and in `~/out328`). The only run that preceded it is an exploration of #321's solver (`dev/explore.py` in the raw folder):
N = 5, which fields carry `ln V` terms in the particular solution and in the solution space, and how long the exact solve takes (seconds). It computed no integral. Python `~/venv/bin/python`, one thread, `nice -n 10`,
at most 4 processes, `PYTHONDONTWRITEBYTECODE=1`, 40 digits.

### 1.1 The question and the energy

The mode is the perturbation with gauge-invariant `Y = c₂ V R(ρ(Π))` (#302), taken as #321's particular solution of the log-extended linearized system: fields are polynomials in V, U times 1 or `ln|V|`, double-null
gauge (δr, δΩ, δθ; h_VV = h_UU = 0), N = 7, κ = 2/π, b = 1, G₀ = 1, c₂ = ∂_Vδr on H⁺ = 1 (all results are per c₂², they scale as c₂²), θ = φ/√2. Slice through S: V = s, U = −s, s ∈ (−a, a), normal ∂_N = ∂_V + ∂_U,
tangent ∂_T = ∂_V − ∂_U. On s < 0 the logarithm is `ln|V|` (the formal system holds for either sign, since ∂_V ln|V| = 1/V); this "even-log continuation" is a convention, the constant `B` of
`∂_Nδφ = A ln|s| + B± + …` is not fixed by the equations at S (the homogeneous solution of #302's M′ is regular and ≈ 1), and the checks below use B₊ = B₋.

**Which energy.** The scalar's second-order stress-energy, `T⁽²⁾_ab = ε(δφ_a δφ_b − ½ g_ab (∇δφ)²)` (ε = −1; the potential term `½𝒱″δφ²` is bounded and does not enter finiteness; the sign of ε is dropped, "energy" means this quadratic form).
Three measures, all per unit solid angle (the factor 4π is dropped):

| id | quantity | definition |
|---|---|---|
| E1 | the issue's integral | `∫_{−a}^{a} (∂_Nδφ)² ds` on V = s, U = −s |
| E2 | energy on the slice through S | `E2 = ½ ∫ r² [(n·∂δφ)² + (t̂·∂δφ)²] dℓ`, n the unit normal, `dℓ = √(2Ω₀) ds` the proper length; `= ∫ w(s) [(δφ_V)² + (δφ_U)²] ds`, `w = r₀²/√(2Ω₀)`, `Ω₀(S) = G₀/κ = π/2` |
| F_V | flux through V = ε | `F_V(ε) = ∫_{−u}^{u} r₀² (∂_Uδφ)² dU` at V = ε, u = 0.05 (T_UV has no kinetic part, so the flux of `T⁽²⁾` through V = const along `∂_N` is this) |
| F_U | flux through H⁺ (U = 0) | `F_U(a) = ∫_0^a r₀² (∂_Vδφ)² dV` at U = 0 (the surface on which the log lives: ∂_Vδφ ∼ ln V) |

**Why this decides "finite-energy perturbation".** E2 is the norm of the Cauchy data (δφ, ∂_Nδφ) in H¹ × L² on a slice through S, the space in which the linearized wave equation is well posed for finite-energy data; F_V and
F_U are the fluxes through the two null surfaces that bound the neighborhood of S. In spherical symmetry gravity has no radiative degree, so the null flux of the second-order stress-energy is what the second-order Raychaudhuri
equation integrates. Not computed and not claimed: the gravitational part of the canonical energy of the linearized Einstein–scalar system (terms in δr, δΩ). Instead R9 lists the logarithms of every field of the solution.
#303's Φ is not used: it is linear in the perturbation (it reads c₁) and is not an energy.

### 1.2 Closed forms (stated before the runs)

With `A = −(π/√2) c₂ = −√2/κ` (#302, #321), `B = √2 (f₁₀ + g₁₀ + f₀₁)` and `B_V = √2 (f₁₀ + g₁₀)`, `C_U = √2 f₀₁` (f_ij the V^iU^j, g_ij the V^iU^j ln|V| coefficients of δθ), `L = ln a`, `J(L) = L² − 2L + 2`:

```
∂_N δφ|slice = A ln|s| + B + O(s ln s),   ∂_V δφ|slice = A ln|s| + B_V + O(s ln s),   ∂_U δφ|slice = C_U + O(s)
E1(a)  = 2a [ A² J + 2AB (L − 1) + B² ]                          + O(a³ ln²a)      (the odd cross terms cancel on (−a, a))
E2(a)  = 2a w₀ [ A² J + 2AB_V (L − 1) + B_V² + C_U² ],  w₀ = √(κ/2)   + O(a³ ln²a)
F_U(a) = a [ A² J + 2AB_V (L − 1) + B_V² ]                       + O(a² ln²a)      (r₀(V, 0) = R(0) = 1)
F_V(0) = ∫_{−u}^{u} (√2 ∂_Uδθ(0, U))² dU   exactly (polynomial);   F_V(ε) − F_V(0) = O(ε ln ε)
```

and the exact antiderivative `∫_0^a s^{m−1} lnᵏ s ds = aᵐ Σ_{n=0}^{k} (−1)ⁿ k!/(k−n)! L^{k−n}/m^{n+1}` for the truncated series itself.
The parity argument gives the error orders (a² relative for E1, E2, a for F_U). One further derivative along the slice gives `(d/ds ∂_Nδφ)² ∼ A²/s²`, whose integral diverges as 2A²/δ: the energy of
(δφ_N, ∂_s δφ_N) is infinite and the data are not in H² × H¹ (R8).

### 1.3 Planted truth first (no series solver)

| id | planted case | pass rule |
|---|---|---|
| P1 | `f = A ln|s| + B + Cs` (A, B, C = −1.3, 0.7, 2.1) and `f = ln²|s|`; known integrals from sympy's symbolic integral, over (−a, a), a = 1, ½, 10⁻³ | the production quadrature (`mp.quad`, tanh-sinh on [0, a] and [−a, 0]) equals the sympy value to 1e-12 relative, six cases |
| P2 | divergence detector: tail decades `T_k = ∫_{10^{−k−1}<\|s\|<10^{−k}} f²`, k = 3 … 12; flagged iff `T₁₂/T₈ > 0.1`. Planted: `\|s\|^{−1/2}` and `1/s` (diverge), `ln\|s\|`, `ln²\|s\|`, `\|s\|^{−0.2}` (converge) | the two divergent cases are flagged and the three convergent cases are not (margin ≥ 2 decades: ratios 1, 1 and ≤ 2e-4, 4e-3 …) |
| P3 | a synthetic series `δθ = q V ln\|V\| + f₁₀V + f₀₁U + f₁₁VU + f₂₀V² + g₂₁V²U ln\|V\|` (q = −0.8, 0.3, −0.5, 0.4, 0.25, 0.6) through the whole series → slice code: A, B, B_V, C_U read; E1(a), E2(a) with the planted weight `w = 1 + 2s²` at a = 10⁻³ by (i) the exact antiderivative of the slice polynomial, (ii) the direct quadrature of a numerical derivative of the series (5-point stencil, h = 10⁻⁵\|s\|), against sympy's exact integral of the explicit expression | A, B, B_V, C_U equal to 1e-14; the three E1 and the three E2 values agree to 1e-12 |
| P4 | the same series with weight `r² = 1 + 3Π`, Π = −VU, flux `F_V(ε) = ∫_{−0.05}^{0.05} r² (√2 ∂_Uδθ)² dU` at ε = 10⁻³, 10⁻⁶ against sympy's exact integral, and its limit ε → 0 against the polynomial `F_V(0)` | to 1e-12 relative; `F_V(ε) − F_V(0)` has the sign and size of the planted `ε ln ε` term (its coefficient from sympy, to 1e-3 at ε = 10⁻⁹) |

### 1.4 Checks on the solution of #321

| id | what | pass rule |
|---|---|---|
| R1 | the coefficient of `ln\|s\|` in `∂_Nδφ` along the slice, read from the exact solution by my restriction code | equals `−(π/√2) c₂` to 1e-12 relative |
| R2 | E1 of the series by two routes: the exact antiderivative of the restricted series, and the quadrature of the numerical-derivative evaluator; a = 10⁻², 10⁻⁴ | 1e-12 relative |
| R3 | the issue's acceptance: the closed form E1(a) of Sec. 1.2 (A claimed, B from the series) against the quadrature of the series, a = 10⁻⁵, 10⁻⁶ | relative difference < 1e-6 at both; the difference at 10⁻⁵ over that at 10⁻⁶ in [30, 300] (a² scaling, expected 100); reported at 10⁻⁴ |
| R4 | the same under the solution space: 6 random combinations (seeded) of #321's null vectors added to the particular solution (gauge, and unfixed top-degree coefficients) | A unchanged (1e-12) for each; E1 closed form (A claimed, own B) < 1e-6 at a = 10⁻⁵ for each; B differs between combinations by more than 1e-3\|A\| (the check would be vacuous otherwise) |
| R5 | E2 closed form (A claimed, w₀ from the background closed form, B_V, C_U from the series) against the quadrature of the series with the weight built from my series of r₀ and Ω₀, a = 10⁻⁵, 10⁻⁶ | < 1e-6 at both |
| R6 | flux through V = ε: `F_V(ε)` by quadrature of the evaluator for ε = 10⁻³ … 10⁻¹¹ against the closed polynomial `F_V(0)` | deviation decreasing in ε over the last four decades and < 1e-6 of `F_V(0)` at ε = 10⁻¹⁰ and 10⁻¹¹; `F_V(0)` > 0 |
| R7 | flux through H⁺: F_U closed form (A claimed, B_V from the series) against the quadrature of the series, a = 10⁻⁹, 10⁻¹⁰ | < 1e-6 at both |
| R8 | the divergence detector on real data: the second-order integrand `(d/ds ∂_Nδφ)²` is flagged, its decade integral is `18A²·10ᵏ` to 1e-3 at k = 10; the first-order integrands of E1 and E2 are not flagged | all three |
| R9 | logs of the solution: no term `U^j ln V` with V⁰ in δθ or δr, in the particular solution or any null vector (so ∂_Uδφ is finite on V = 0); the lowest-degree log term of each field is printed | none found |

### 1.5 Mutations, with the checks each must fire (declared before the runs)

Every mutation is run once, `--mutate=NAME`, and the check must exit non-zero. `mutations DIR PREFIX` compares the fired set of each stored log with this table.

| mutation | command | what it does | fires |
|---|---|---|---|
| qscale | series | the claimed log coefficient A in the closed forms × 1.01 (the issue's mutation) | R1, R3, R4, R5, R7, R8 |
| qseries | series | every `ln V` coefficient of the solution (particular and null vectors) × 1.01 | R1, R3, R4, R5, R7, R8 |
| bscale | series | the constant B (B_V) in the closed forms × 1.01 | R3, R4, R5, R7 |
| gl | plant, series | quadrature on [0, a] replaced by 20-point Gauss–Legendre | P1, P3 (plant); R2, R3, R4, R5, R7 (series) |
| half | series | E2 without the tangential term | R5 |
| omega | series | Ω₀ × 2 in the weight of E2 | R5 |
| swapuv | plant, series | flux through V = ε built from ∂_Vδφ | P4 (plant); R6 (series) |
| detect | plant, series | the detector never flags | P2 (plant); R8 (series) |
| logV0 | series | a term `U² ln V` added to δθ | R6, R9 |
| rweight | plant | weight r² → r in the fluxes | P4 |

Expected blind spots: R9 and R6 are not fired by the log scalings; P-checks do not see the series code except P3, P4; the weight r² is tested only by P4 (on the real data r₀² = 1 + O(s⁴) at the grids used);
`gl` does not fire P4, R6 (smooth integrands), P2 (smooth decades).

### 1.6 Grids and bars, fixed

E1, E2: a = 10⁻⁴ (reported), 10⁻⁵, 10⁻⁶ (bar). F_U: a = 10⁻⁹, 10⁻¹⁰. F_V: ε = 10⁻³ … 10⁻¹¹, u = 0.05. No bar is changed after a run. A control that fires on real data stops the work until the cause is known; the result is then
reported as a discrepancy, not fixed quietly.

### 1.7 Amendments, made before the runs of record and listed here because they change the text above

The design was not run against the solver before it was frozen, and four things in it did not survive contact with the code. None changes a bar that a run of record had missed; the logs of the runs that exposed them are in the raw folder (`dev/`).

| # | what the design said | what was found | what replaced it |
|---|---|---|---|
| 1 | P4: the planted `ε ln ε` coefficient to 1e-3 at ε = 10⁻⁹ | the plain `ε` term is smaller by 1/\|ln ε\| ≈ 5 %, so the first run failed (2.8 % off; `dev/plant_first.log`). The planted series also had no `V U ln V` term, so no `ε ln ε` term existed to test | the planted series gained `0.7 V U ln\|V\|`; the rule compares with both first-order terms, `c₁ ε ln ε + c₂ ε`, from sympy, to 1e-6 (stricter) |
| 2 | R4: "random combinations of #321's null vectors" | the solver returns null vectors with a common denominator (entries ≈ 4e110), so the weights meant nothing and the first run passed vacuously (B ≈ 1e111) | each null vector is divided by its largest entry before the combination; the rule is unchanged |
| 3 | R6: `F_V(ε)` against `F_V(0)`, relative, with `F_V(0) > 0` | in the particular solution `δθ(0, U) ≡ 0`: Y = VR fixes δφ up to gauge, so the mode has no data on H⁻ and `F_V(0) = 0` exactly; the first run divided by it (`dev/series_first.log`) | R6: `F_V(0) = 0` from the closed polynomial, the quadrature equals the exact polynomial in ε and ln ε to 1e-12 at nine values, falls, and `\|F_V − F_V(0)\| < 1e-6` at 10⁻¹⁰, 10⁻¹¹. R6b: the 6 combinations of R4, whose null vectors include a translation of V (a constant ∂_Uδφ on H⁻), have `F_V(0) > 0` and the relative rule of the design (absolute 1e-6) applies. `swapuv` and `logV0` gain R6b in their declared sets (written before their mutated runs) |
| 4 | `half`: "E2 without the tangential term" | the first code dropped the ∂_U term of the (V, U) form, which is O(s) and would not fire R5 | E2 is evaluated as `½ ∫ w [(∂_Nδφ)² + (∂_Tδφ)²] ds`, and `half` drops the second term, as the design says |

A note on R7: in this solution `∂_Vδφ` on U = 0 is exactly `A ln V + B_V` (the series has no `V^i ln V` or `V^i` term with i ≥ 2 at U = 0), so the closed form agrees with the series to the quadrature error and not only to O(a); the bar of 1e-6 stands.

## 2. Answer

**1. Yes: the c = −1 growing mode is a finite-energy perturbation at S in the scalar sector, and it is not smooth.** On the slice V = s, U = −s through S, `∂_Nδφ = −(π/√2) c₂ ln|s| + B + O(s ln s)` with B = −3.0200177 c₂ in the particular solution, and the three energies are finite:

| quantity (per c₂², solid angle dropped) | closed form | series (quadrature of the evaluator) |
|---|---|---|
| E1(a) = ∫_{−a}^{a}(∂_Nδφ)² ds, a = 10⁻⁴ | 0.07830310214 | 0.07830310148 |
| a = 10⁻⁵ | 0.01237640698 | 0.01237640698 (difference 8.6e-11) |
| a = 10⁻⁶ | 0.001796905649 | 0.001796905649 (difference 8.8e-13) |
| E2(a), slice energy, a = 10⁻⁵ | 0.006982639901 | 0.0069826399 (difference 1.6e-10) |
| a = 10⁻⁶ | 0.00101379545 | 0.00101379545 (difference 1.6e-12) |
| F_U(a), flux through H⁺, a = 10⁻⁹ | 2.051316072e-6 | 2.051316072e-6 |
| a = 10⁻¹⁰ | 2.540259095e-7 | 2.540259095e-7 |

with `E1(a) = 2a[A²(ln²a − 2 ln a + 2) + 2AB(ln a − 1) + B²]` (Sec. 1.2); the leading term is `2A²a ln²a = π² c₂² a ln²a`, since A² = π²c₂²/2. The relative difference between the closed form and the series falls by 98.2 per decade-pair, as the a² of the parity argument requires (8.4e-9, 8.6e-11, 8.8e-13 at a = 10⁻⁴, 10⁻⁵, 10⁻⁶).

**2. The flux through V = ε tends to zero.** In the particular solution `F_V(ε) = 4u ε⁴ (f₂₁ + g₂₁ ln ε)²` to the digits printed (ratio 1.0 at ε = 10⁻³, 10⁻⁶, 10⁻⁹; f₂₁ = −0.0930665, g₂₁ = −2.24344), i.e. 4.75e-11 at ε = 10⁻³ and 6.4e-42 at ε = 10⁻¹¹ (u = 0.05). The reason is in R6: Y = VR is zero on H⁻ and fixes δφ there up to gauge, so the mode brings no data in through H⁻. Of the 31 null vectors of #321's system only four have a `V⁰` term in δθ: two with `U¹` (translations) and two with `U⁶`, `U⁷` (the top degrees of the truncation); the particular solution has none. The gauge freedom that reaches `∂_Uδφ` on V = 0 is a translation of V, which moves S and gives a constant `∂_Uδφ`; with it `F_V(ε) → F_V(0) > 0` (R6b, 6 combinations, F_V(0) from 0.0098 to 0.043), deviations falling by about 9 per decade, as ε ln ε does (at most 3.9e-10, 4.3e-11, 4.8e-12 at ε = 10⁻⁹, 10⁻¹⁰, 10⁻¹¹). The logarithm of the mode lives in `∂_Vδφ`, so the energy it carries crosses U = const surfaces (F_U above) and not V = const ones.

**3. One more derivative is not finite.** `(d/ds ∂_Nδφ)² ∼ A²/s²`: the decade integral is `18A²·10ᵏ` to 1.3e-19 at k = 10, so `∫_{δ<|s|<a} = π²c₂²(1/δ − 1/a)`. The data (δφ, ∂_Nδφ) are in H¹ × L² near S and not in H² × H¹. The same detector does not flag the E1 or E2 integrands (R8), and flags the planted `|s|^{−1/2}` and `1/s` (P2).

**4. What is gauge and what is not.** The ln² coefficient and finiteness are shared by every solution of #321's system (R4: 6 combinations of null vectors, A unchanged to 2e-41, closed form to 9.0e-11 at worst). The value of E1 is not: B ranges from −3.82 to −2.54 and E1(10⁻⁵) from 0.011599 to 0.012861 over the six combinations (±5 %); translations of S and the unfixed top-degree coefficients move it. The logarithms of the other fields (R9): δr has its first log at degree 3 (V²U ln V; 4 in the null vectors), δθ at degree 1 (V ln V), δΩ at degree 1 in the particular solution and at degree 0 in a null vector (a gauge `ξ^V ∼ V ln V`, #321), with no `V⁰ ln V` term in δθ or δr in any of them, so `∂_Uδφ` is finite on V = 0.

| acceptance of the issue | result |
|---|---|
| the closed form of the integral against #321's series solution to 1e-6 | R3: 8.6e-11 (a = 10⁻⁵) and 8.8e-13 (a = 10⁻⁶); R5 (E2) 1.6e-10, 1.6e-12; R7 (F_U) 2e-22; R2 (exact antiderivative against the quadrature of an independent derivative evaluator) 8.9e-22 |
| a mutation scaling the log coefficient by 1.01 fails | `qscale` (closed form A × 1.01): R1 off by 0.0099; R3, R5, R7 off by 0.022, 0.022, 0.021; R4, R8 fail. `qseries` (the solution's `ln V` coefficients × 1.01): the same set |
| planted truth first | P1 (3.7e-38), P2 (flags 2 of 2 divergent, 0 of 3 convergent), P3 (5.9e-22), P4 (agrees with sympy to 1e-12 and to 1e-6 in the first-order terms) |
| each check has a mutation with a declared fire set | 10 of 10 fired sets equal the declared ones (Sec. 4) |

## 3. Status of the statements, and the proposed text for Paper IV

| statement | status |
|---|---|
| `∫ ln²|s| ds` and the closed forms of Sec. 1.2, the parity argument for their error orders | *proved* (by hand; elementary) |
| the series of #321 and its log coefficient | *checked symbolically* in #321 (truncated formal series, N = 7 here) |
| the integrals of the series, the agreement to 1e-6, the flux through V = ε | *numerical evidence* (40 digits, quadrature) and exact polynomial arithmetic |
| "the mode is a finite-energy perturbation at S" | *conditional* on the formal log series being the expansion of the actual solution at S (#321, "What this does not show"), and on the scalar energy being the right norm (Sec. 1.1) |

Proposed sentence for the item "Regular data, singular mode" of Paper IV (not applied, the paper is not edited here), to follow "… so its scalar field carries $\partial_N\delta\varphi=-(\pi/\sqrt2)\,c_2\ln|s|$ there, in every gauge …":

```
The singularity is mild. The logarithm is square integrable, $\int_{-a}^{a}(\partial_N\delta\varphi)^2\,ds=\pi^2c_2^2\,a\,(\ln^2a-2\ln a+2)+O(a\ln a)$, so the scalar energy on a slice through $S$ and the
flux through $H^+$ are finite and the flux through $V=\epsilon$ tends to zero as $\epsilon\to0$ (formal series; this solution has no data on $H^-$): the mode is a finite-energy perturbation that is not smooth.
The energy of one more derivative diverges, $\int_{\delta<|s|<a}(\partial_s\partial_N\delta\varphi)^2ds=\pi^2c_2^2(1/\delta-1/a)$, so the data are in $H^1\times L^2$ and not in $H^2\times H^1$.
```

The number "O(a ln a)" there is the B-dependent term of Sec. 1.2 (gauge dependent); the leading `π²c₂² a ln²a` and the finiteness are not.

## 4. Checks and mutations

| id | what | result |
|---|---|---|
| P1 | planted log functions, quadrature against sympy | 3.7e-38 |
| P2 | divergence detector on 2 divergent and 3 convergent planted integrands | flagged 2 of 2; 0 of 3 (T₁₂/T₈ = 1.0, 1e4 against 2.2e-4, 4.8e-4, 4e-3) |
| P3 | planted series through the slice code, E1 and E2 by three routes | 5.9e-22 |
| P4 | planted flux, the limit and the first-order terms | 1e-12; deviation 2.8213e-9 against 2.8213e-9 |
| R1 | the coefficient of ln\|s\| from the exact solution | −2.2214414690792 = −π/√2, relative 2e-41 |
| R2 | E1: exact antiderivative against the independent quadrature | 8.9e-22 (a = 10⁻²), 4.5e-22 (10⁻⁴) |
| R3 | E1 closed form against the series | 8.6e-11, 8.8e-13; ratio 98.2 |
| R4 | 6 combinations of null vectors | A unchanged (2e-41); closed form ≤ 9.0e-11 (a = 10⁻⁵); spread of B 1.28 |
| R5 | E2 closed form against the series | 1.6e-10, 1.6e-12 |
| R6 | flux through V = ε, particular solution | F_V(0) = 0; exact = quadrature; 6.4e-42 at ε = 10⁻¹¹ |
| R6b | the same for the 6 combinations | F_V(0) 0.0098 … 0.043; deviations ≤ 2.0e-12 at ε = 10⁻¹¹ |
| R7 | F_U closed form against the series | 2e-22 |
| R8 | the divergence detector on real data | second order flagged, T₁₀ = 8.882644e11 = 18A²·10¹⁰ (1.3e-19); E1, E2 not flagged |
| R9 | no V⁰ ln V in δθ, δr | none found |

All 14 pass in the runs of record (`plant` 4 of 4, 3 s; `series` 10 of 10, 36 s). Ten mutations, each run once and each exiting 1, with the fired set declared in Sec. 1.5 (and amended in 1.7 for `swapuv` and `logV0`):

| mutation | fires (declared = fired) | effect in the run of record |
|---|---|---|
| qscale | R1, R3, R4, R5, R7, R8 | A × 1.01: R1 0.0099; R3 0.022 (a = 10⁻⁵); R5 0.022; R7 0.021; R8 0.02 |
| qseries | R1, R3, R4, R5, R7, R8 | the solution's `ln V` coefficients × 1.01: R1 0.01; R3 0.023; R5 0.023; R7 0.022; R8 0.02 |
| bscale | R3, R4, R5, R7 | B × 1.01: R3 0.0024; R5 0.0024; R7 0.0012 |
| gl | P1, P3, R2, R3, R4, R5, R7 | 20-point Gauss–Legendre: P1 0.12; P3 9e-4; R2 1.8e-3; R3 4.3e-4; R7 1.7e-4 |
| half | R5 | the tangential term dropped: 0.5 |
| omega | R5 | Ω₀ × 2 in the weight: 0.293 |
| swapuv | P4, R6, R6b | ∂_Vδφ instead of ∂_Uδφ: P4 98; F_V(10⁻³) = 15.2, growing as ε → 0 |
| detect | P2, R8 | the detector never flags: P2 divergent cases unflagged |
| logV0 | R6, R6b, R9 | `U² ln V` added: F_V(0) does not exist; R9 finds it |
| rweight | P4 | r² → r in the flux: 9.4e-10 |

Blind spots, kept: the weight r² is tested by P4 only (on the real data r₀² = 1 + O(s⁴) at the grids used, and r(V, 0) = 1); `omega` and `half` fire R5 only; R1, R2, R8 are not fired by `gl`; R6 and R6b are fired by `swapuv` and `logV0` only; R9 is fired by `logV0` only; the checks that use the series share #321's solver, so a wrong solution would pass them (that is #321's check, B2/X1, not repeated here).

## 5. What this does not show

- **Not the gravitational part of the canonical energy.** E1, E2, F_U, F_V are the scalar's second-order stress-energy. The metric variables enter R9 only as a list of logarithms (δΩ has `V ln V` at degree 1 in the particular solution, and `ln V` at degree 0 in a null vector, which is a gauge: there `∂_VδΩ ∼ 1/V` is not square integrable). Whether the perturbation is of finite canonical energy in a gauge-invariant sense was not computed.
- **Formal series only**, N = 7, as in #321. The statement that the true solution is a finite-energy perturbation needs the log series to be its expansion at S; that was not proved. The Sobolev classes quoted (H¹ × L², not H² × H¹) are read from the log, by hand, not from a theorem about the wave equation on this background.
- **The continuation across S.** The even-log continuation `ln|V|` is a convention. The equations do not tie the constants B₊ and B₋ (#302's M′ has a regular homogeneous solution), so a jump in `∂_Nδφ` across S is not excluded; it would not change finiteness (a bounded jump), but it would change E1 by an amount that is gauge-and-data dependent. It was not computed.
- **No dynamics.** The Killing field vanishes at S, the phantom scalar has a negative-sign energy (ε = −1), and neither a conservation law nor a positive-definite energy was used: "finite" means the norm of the data. That it stays finite under evolution was not tested.
- **The decaying partner** `c₂′UR`: by the V ↔ U symmetry the same numbers with the roles of the two horizons exchanged (#321 did not run it separately, nor was it run here).
- **Other members and finite β**: b = 1, κ = 2/π, linear order only; the nonlinear family of #327 has the same `V ln V` in ρ at every β, and its energy was not computed.

## 6. Recommended tasks

1. **The gravitational part.** *What:* the canonical energy of the linearized Einstein–scalar system (or a norm built from Y and its constraint) for the log mode, in a gauge-invariant form. *Why:* the scalar energy is finite; the question left open is whether δΩ's logarithm is a gauge artifact in the energy as well. *Acceptance:* the quadratic form evaluated on pure gauge perturbations of #321 (including `ξ^V = V ln V`) is zero, and on the mode it equals a closed form to 1e-6. *Depends on:* #328, #321.
2. **Evolve log data.** *What:* put data with `∂_Nδφ = A ln|s| + B` on a slice that stays off S (the [0.3, 1.6] range of #258) and evolve; read the energy E2 on later slices. *Why:* tests that the finite energy is carried, not only present at one slice. *Acceptance:* E2 on slices of the evolved data is conserved or follows the flux through the boundary to 1e-6; a mutation scaling A by 1.01 fails. *Depends on:* #328, #258.
3. **The jump B₊ − B₋.** *What:* which constants the evolution from smooth data selects across S. *Acceptance:* B₊ − B₋ against a closed form to 1e-6. *Depends on:* #302, #328.

## 7. Reproduce

From this directory, `~/venv/bin/python`, one thread, `nice -n 10`, `PYTHONDONTWRITEBYTECODE=1`:

```
mode_energy.py plant  [--mutate=gl|swapuv|detect|rweight]                       # P1–P4, 3 s
mode_energy.py series [--mutate=qscale|qseries|bscale|gl|half|omega|swapuv|detect|logV0]   # R1–R9, 36 s (27 s of it #321's exact solve)
mode_energy.py mutations DIR PREFIX            # fired sets of the stored logs DIR/PREFIX<name>_<command>.log against the declared ones
```

`mode_energy_output.txt` is `plant`, `series` and `mutations` of the runs of record (negative-mass-raw `I328-negative-mass-sprite1/runs`, `mut_` logs). The exact solve is repeated in every run; it is not cached.

## Coordinator's review (#328)

Read: the saved design (raw `DESIGN.md`, 16:29:52 UTC, before the first run of any script), its amendments (Sec. 1.7), the
results and the diff. The files are those the task names. The coordinator added a dated update under "What survives" in
`horizon_basis.md`. The proposed sentence for Paper IV is not applied here; it waits for the paper's next rebuild.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I328-negative-mass-sprite1/mac_review` (`run_review.sh` there), 48 s: `plant` 4 of 4; `series` 10 of 10;
`series --mutate=qscale` fails R1, R3, R4, R5, R7 and R8, the declared set.

Remarks.
- The answer is about the scalar sector. The scalar energy on a slice through S and the flux through H⁺ are finite, and the
  flux through V = ε tends to 0 for #321's particular solution; the gravitational part of a canonical energy is not computed.
  "Finite-energy perturbation" is *conditional* on the formal series being the expansion of the solution at S and on the scalar
  energy being the right norm, as the note states.
- E1's value is gauge dependent (±5 % over six combinations of null vectors); its finiteness and its log coefficient are not.
- The amendments of Sec. 1.7 (P4's bar made stricter, R4's normalization, R6 split into R6 and R6b, `half` corrected) came from
  development runs before the runs of record. None loosens a bar.

Status: the closed forms *proved* by hand, the series *checked symbolically* (#321), the integrals *numerical evidence*, the
energy statement *conditional*.
