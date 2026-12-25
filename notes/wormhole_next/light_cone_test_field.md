# The light cone adds no condition on μ for the test field at orders n⁰ and n⁻¹ (#363)

Script: `light_cone_test_field.py`, output of record `light_cone_test_field_output.txt`. Raw output (every mutation run,
the README with the checks declared before each run): `negative-mass-raw/I363-dh170`. The comparison code is
choptuik-large-d (CLD) at f72e324ee61cc67e0266926eea10beafdca55f3a, read only. Environment: python 3.14.10, sympy 1.14.0,
mpmath 1.3.0 (pure Python, no gmpy2), numpy 2.5.4.

## Result

For a massless test field on the critical background (δb = δc = 0), CLD's Proposition 3 holds with μ symbolic: the fast
mode e^{−nΦ(x)}, Φ' = 1/(x(1−x²)), has the transport equation

    x(1−x²)A_x − 2x²(μ + ω∂θ)A = (1 + x − 2x²F(θ)²)A

at order n⁰, the same equation as the full linearization. Its transport map A₀ ↦ A is a multiplier times a shift of θ,
and is invertible for every complex μ. The size e^{−nΦ} is 1 at x = 1/√2 for every n, which fixes the normalization. At
order n⁻¹ the solvability equation is first order along the same characteristics, with leading coefficient κx(1−x²) ≠ 0
on (0,1), so a₁ exists for every μ. **No condition on μ arises at order n⁰ or at order n⁻¹.** The light cone does not
select μ at either order.

CLD argues the same for the full linearization (LARGE_D.md, after Proposition 3): a solution regular at the origin has
A₀ = 0 on every characteristic, at every WKB order, so any selection is a Stokes quantity beyond all orders. I did not
rederive that argument. The result here is the finite-order statement for the test field, with the order named.

What does select μ is the connection at x = 1 between this mode and the solution regular at the origin. That
coefficient C(μ) is a product of invertible maps and #34's inner quantity S(μ), so C = 0 is #34's condition carried
outward. It adds no number: the value to quote is #34's μ∞ = −1.0020 ± 0.0026 (M = 5; M = 3 gives −0.96515).

| statement | status |
|---|---|
| order n⁰: the combination (1+x)E3 − (1−x)E4 is −2/(1+x) × the transport target, for the test field and the full linearization, μ symbolic; a₁, b₁, δb, δc, m₃, c₂, b₃ absent | **checked symbolically** (R5, R6) |
| the closed form solves the transport equation along θ = θ₀ + ω ln(1−x²) | **checked symbolically** (R7a, R7b); PDE residual 3.6×10⁻³¹ at 30 digits, **numerical evidence** (R7c, R7d) |
| the multiplier x/(1−x)(1−x²)^{−μ}e^{−J} is non-zero for 0 < x < 1 and every complex μ, so the map is invertible | **proved** by hand: each factor is non-zero and J is finite for x < 1 |
| order n⁻¹: a₂, b₂ absent; a₁ enters only as κ·T_μ[a₁] with a₁_x coefficient κx(1−x²), κ = −2/(1+x); full minus test field = 8x²(1−x)F²A | **checked symbolically** (N0–N3) |
| exponent of the fast mode at x = 1, constant F: exact Frobenius = closed form through O(1) | **checked symbolically** (F1, F2) |
| C(μ) = 0 ⇔ S(μ) = 0 | **conditional** on CLD's gaps (a) Borel summability of the 1/n series, (b) uniformity in the harmonic index, (c) matching the outer amplitude (1−x)⁻¹ to the Frobenius solution at x = 1 |
| F = 0: C through my own ODE and Frobenius matching equals CLD's closed form; zeros s = −1, −2, −3, −4 and poles s = n/2−1−j only | **numerical evidence** (D1–D5) |

## Design

n = D − 2, ε = 1/n, h = √ε, x the self-similar radius, θ = ωτ. A perturbation e^{μτ}f(θ) has ∂τ → μ + ω∂θ. G = (n−1)c(b−1).
CLD's equations (README, `hp/src/model.rs`):

```
E1  x c_x = G                              E2  x b_x = b(p² + m²) − (n−1)b(b−1)
E3  x(x−c)p_x + x∂τp = Gp − cp + (n/2)c(p+m)
E4  x(x+c)m_x + x∂τm = −Gm + cm − (n/2)c(p+m)
```

The test field is E3, E4 on the frozen background (c, b). It enters E1, E2 only at second order. The background
(Proposition 1) is p = hxF, m = −p + h³m₃, c = 1 − h²F²(1−x²) + h⁴c₂, b = 1 + 2h⁴x²F² + h⁶b₃, with m₃, c₂, b₃ left as
unknown functions to show where they enter. The ansatz is δp = e^{−nΦ}(A + εa₁ + ε²a₂), δm = e^{−nΦ}(B + εb₁ + ε²b₂),
and for the full linearization δb = h³β + h⁵β₂, δc = h³γ + h⁵γ₂.

| order | what is solved | result |
|---|---|---|
| n¹ | Φ' and the null vector | Φ' ∈ {0, 1/(x(1−x²))}; B = A(1−x)/(1+x) |
| n⁰ | left null vector (1+x, −(1−x)) applied to the forcing | the transport equation above |
| n⁻¹ | the same combination at h⁴, with b₁ solved from E3 at h² | κ(T_μ[a₁] + S[A]) = 0 |

The code is my own derivation: linearized operators written by hand, d/dx on the perturbation shifted by −nΦ', powers of
h collected. CLD's `largeD_transport_sympy.py` differentiates the nonlinear equations in a parameter. The two share
E1–E4 and the ansatz and nothing else. CLD's code is not run.

A condition on μ is an equation g(μ) = 0, g not constant, left after every free function (A₀, a₁, b₁) is eliminated.
There are three places to look.

| place | what would be a condition | result |
|---|---|---|
| solvability at order n⁰, n⁻¹ | a relation with no free amplitude | none |
| the map A₀ ↦ A at fixed x | a zero of the multiplier for some x in (0,1) | none: non-zero for every complex μ |
| the connection coefficient at x = 1 | C(μ) = 0 | C = (non-vanishing maps) × S(μ): #34's condition, conditional on (a)–(c) |

## Checks, with what each must do

Every check was declared in the raw README before it ran, and each has a `--mutate=` that breaks its input once on
purpose.

| id | check | result |
|---|---|---|
| R0 | E1, E2 of the background through h²; c(1) = 1 | pass; the first non-zero order is h⁴, where m₃, c₂, b₃ enter |
| R1 | leading system singular only at Φ' ∈ {0, 1/(x(1−x²))} | pass |
| R2, R3 | null vector B = A(1−x)/(1+x); odd orders of h²E3, h²E4 vanish | pass |
| R4 | δb, δc fixed from E1, E2 | β = 4(x−1)AF, γ = 4(x−1)²(x+1)AF |
| R5 | combination at h² = −2/(1+x) × target, both fields, μ symbolic | pass; a₁, b₁, β, γ, m₃, c₂, b₃ absent |
| R6 | β, γ absent at h²; they first appear at h⁴ | pass |
| R7a–d | chain rule, ODE, PDE at 4 random points (30 digits), round trip of the map | pass; 3.6×10⁻³¹ and 2.0×10⁻³¹ |
| F1 | exact Frobenius exponent of E3 at x = 1 against the closed form's n/2 − 1 − s + F² | pass; difference O(ε) |
| F2 | m ~ u^{Λ+1}, m₁ = n/(4(Λ+1)); the (n/2)m term is absent from the indicial equation | pass |
| N0 | b₁ = null vector × a₁ + b₁p(A) leaves E4 at h² equal to the transport equation | pass |
| N1 | a₂, b₂ absent; a₁ enters only as κT_μ[a₁] | pass |
| N2 | coefficient of a₁_x = κx(1−x²) = 2x(x−1) | pass |
| N3 | full minus test field at h⁴ = 8x²(1−x)F²A | pass: no μ, no derivative, non-zero |
| D4 | my ODE for y = p − m from E3, E4 at c = 1, G = 0 equals CLD's Proposition 2 ODE | pass, identical |
| D1 | C through my ODE and Frobenius series at z = x² = 0 and w = 1−z = 0 matched at z = 1/2, against CLD's closed form | pass; worst relative difference 1.8×10⁻⁹² over six (n, s) |
| D2, D3 | scan s ∈ [−4.5, 2], step 0.0371, n = 18.5 and 40.3 | pass; zeros −1, −2, −3, −4 and poles n/2−1−j, each to 1×10⁻¹², nothing else; zeros −1, −2, −3 equal #34's heat-equation zeros to 1×10⁻¹¹ |
| D5 | r = −C sin(πΛ)Γ(1+s)/(√(π/2)n^{s+1/2}) at s = 0.6 | 0.98799, 0.99698, 0.99924 at n = 100.7, 400.7, 1600.7; n(r−1) = −1.20972, −1.20993, −1.20998 against −(s+½)² = −1.21 |
| D5p | C at working precision d and d + 60 digits | pass; 7×10⁻²²⁷ at n = 400.7, 2×10⁻⁵²⁷ at n = 1600.7 |
| D0 | the transport mode against the exact singular branch at n = 100.7, s = 1.37 | ratio 0.50097, 0.50075, 0.50047 at x = 0.5, 0.65, 0.8; spread 0.10% against a 15% bound |

D classifies a sign change between adjacent grid points by bisecting 80 times on the sign at 120 digits. With m the final
midpoint, it is a zero if |C(m)| < 10⁻¹⁰ min(|C(a)|, |C(b)|), a pole if |C(m)| > 10¹⁰ max(|C(a)|, |C(b)|), and
otherwise unclassified, which fails the check. At n = 18.5 the poles of Γ(s+1−n/2) lie at 1.25, 0.25, −0.75, −1.75,
−2.75, −3.75, all inside the scan window and spaced one unit apart. They are not far from μ∞. The zero set and the pole
set interleave, and the rule tells them apart.

## What the code proves

- Under the ansatz (integer powers of ε for the amplitudes, e^{−nΦ} with the stated Φ'), the h² and h⁴ combinations of
  E3, E4 are the stated expressions as identities in x, θ, μ, ω, F and the unknown functions. This is exact symbolic
  cancellation, not a numerical test.
- Of the background, only c₀ and G₀ enter at all. At h⁴ the combination depends on c₂, A and F and not on b₃, m₃, β, γ.
  I did not take c₂ from CLD's Proposition 1 or compute it, so the source S of the n⁻¹ equation is known up to c₂.
- It does not prove that a₁ is regular at x = 0 or at x = 1. The transport operator x(1−x²)∂ₓ has regular singular
  points at both ends. A condition on μ, if any, would come from there, and the 1/n expansion does not impose boundary
  conditions at any order. That is CLD's gap (c).
- It does not prove the exponent beyond O(1): in F1, c₂ and b₃ are set to zero, and the O(ε) term of the exact exponent
  depends on c₂'(1) and b₃(1). F1 asserts only that the difference is O(ε).
- It does not test CLD's large-n form of C. That form is for complex s = iμω. At real s the factor 1/sin(πΛ) replaces
  e^{−iπΛ}, and D5 tests the real-s form derived here, C = −√π 2^s Γ((n+1)/2)/(sin(πΛ)Γ(1+Λ)Γ(1+s)), to order 1/n.
- It does not touch F ≠ 0 in the connection problem. The check C = 0 ⇔ S = 0 at F ≠ 0 needs #34's inner solver and the
  outer chain together.
- The independent checks share E1–E4 and the ansatz with CLD, and nothing else. D1 shares with CLD the closed-form
  ₂F₁ solution only as the thing it is compared with; my C comes from my ODE and my own series.

## Controls

| mutation | change | declared | fired |
|---|---|---|---|
| `phi` | Φ' = 1/(x(1+x²)) | R1, R2, R5 | R1, R2, R5, N0–N3, D0 |
| `nexp` | exponent n → n−1 | R5 | R5, N0, N1, N3 |
| `dcord` | δb, δc at h¹ not h³ | R4, R5, R6 | R4, R5, R6; N raised IndexError |
| `bgc` | c₀ coefficient doubled | R0, R5 | R0, R5, F1, N0, N1, N3 |
| `char` | θ₀ = θ + ω ln(1−x²) | R7c | R7c, R7d |
| `mux` | μ left out of the time derivative | R5, D0 | R5 (both fields), N0, N1, N3, D0 |
| `frob` | x − c = −u(1+g) | F1 | F1 (both parts) |
| `null` | b₁ = (1+x)/(1−x) a₁ | N0 | N0 |
| `dc` | "test field" combination computed with δb, δc kept | N3, no-β/γ check | N3, no-β/γ check |
| `cwrong` | Γ((1+s)/2)Γ((2+s)/2) → Γ(s/2)Γ((1+s)/2) in CLD's closed form | D1, D2, D3 | D1 (worst relative difference 9.0), D2b at both n. D2 and D3 did not fire: they scan my own C, which does not use the closed form. See Corrections |
| `ode` | sign of E4's c·m term flipped at F = 0 | D4, D1, D2/D3, D5 | D4, and the polynomial-form precondition of D1. D1's comparison, D2, D3 and D5 were not evaluated. See Corrections |
| `ode2` | coupling n/2 → (n+1)/2 in E3, E4 at F = 0, so the ODE stays polynomial | D4, D1 at every sample, D2, D5 at n = 1600.7; not D3 | D4, D4b (both), D1 (all six samples differ, 0.13 to 2.21), D2 and D2b at both n, D5 at n = 100.7 and 1600.7, D0. D3 did not fire, as declared: the zeros do not depend on n |
| `lowdps` | flat 120 digits | D5p and D5 at n = 1600.7 only | D5p at n = 1600.7 (relative difference 1.3×10⁶⁰), D5 at n = 1600.7. Nothing else |

`gsign` of Stage 1 (sign of G flipped) fires nothing by design, because G enters one order past the transport. It is not
a control and is not counted.

## Comparison with #34

The light cone adds no equation for μ at orders n⁰ and n⁻¹, so it adds no number. #34 gives μ∞ = −1.0020 ± 0.0026 at
M = 5 (M = 3 gives −0.96515), and #361 gives the first 1/n correction at M = 3 only. Neither changes.

At F = 0 the zero set of C is s = −1, −2, −3, … , the same as the zeros of #34's planted heat equation (−1, −2, −3 to
1×10⁻¹¹ at M = 3 and M = 5). #34's −1.0020 ± 0.0026 is 0.8σ from −1. That is an observation about two numbers.
At F ≠ 0 the oscillation shifts Λ by ⟨F²⟩ and the zero set is not s = −1, and I derived nothing from it.

## Corrections and discrepancies

- The Stage 1 design said the poles of Γ(s+1−n/2) are O(n) and far from μ∞. That is wrong: they are spaced one unit
  apart and lie inside the scan window. The text above and D2's classification rule replace it.
- The declaration listed b₃ among what the h⁴ source depends on. The run shows it does not. c₂ does.
- A test run of D with a flat 120 digits returned r = −9.4×10¹¹² at n = 1600.7 (noise at the working precision). The pass
  rules were not changed. The work space is 120 + 0.4n digits, D5p checks it, and `lowdps` shows D5p can fail.
- Two more harness errors were fixed before the recorded runs: `.coeff` on an un-expanded fraction for my ODE, and a
  complex Φ in D0.
- Two controls fired less than declared. `cwrong` was declared to fail D1, D2 and D3. It failed D1 and D2b, and D2 and D3
  passed, because they scan my own C, which does not use CLD's closed form. `ode` was declared to fail D4, D1, D2/D3
  and D5. It failed D4 and then D1's precondition that the ODE has polynomial coefficients, so D1's comparison, D2, D3
  and D5 never ran for it. `ode2` was added after that to show the same chain failing numerically with a polynomial
  ODE: its effect was declared in the raw README before it ran, and it fired as declared.
- `ode2` was added after the first recorded run of the unmutated script. The unmutated run was repeated with the
  edited script. Its output equals the earlier one line for line apart from timings, and is the one in
  `light_cone_test_field_output.txt`. The other mutations were not rerun: the edit adds one flag to the part D
  derivation and no unmutated path changed (`diff` of the two unmutated outputs above).
- No discrepancy with CLD, #34 or #35 was found.

## Not examined

| item | why |
|---|---|
| CLD's gaps (a)–(c) | the claim C = 0 ⇔ S = 0 depends on them |
| S(μ) at F ≠ 0 | taken from #34, not recomputed |
| the singular structure of a₁ at x = 1 | needs the c₂ of the background and a local expansion |
| orders beyond n⁻¹ | the cap was h⁴ |

## Reproduce

From this directory, about 10 minutes on one core with sympy 1.14.0, mpmath 1.3.0 and numpy 2.5.4. The recorded run took
583 s with a second job running and other load on the machine, and the earlier run 514 s. Parts A and F take about 15 s
together and part N 20 to 27 s. Part D takes the rest:

    nice -n 10 python3 light_cone_test_field.py > light_cone_test_field_output.txt

The script exits 0 when every check passes and 1 when one fails. Parts are selected with `--parts=A,F,N,D`, a mutation
with `--mutate=NAME`, and the h⁴ expansion stops after `--stop` seconds (default 1200) and records the step reached.

## Raw output

[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw), folder `I363-dh170/`, commit f8073874: the
recorded run (`ls_output.txt`), one output per mutation (`ls_mut_<name>.txt`), the declarations written before each run
(`README.md`), the Stage 1 reproduction and the graph of C(n, s) at n = 18.5 (`c_scan_n18p5.svg`).

## Coordinator's review (#363)

Lighter review on the Mac (aarch64, Python 3.14.7, sympy 1.14.0, mpmath 1.3.0). The script reads no CLD file (it
records the clone's commit only).

| run | result |
|---|---|
| `light_cone_test_field.py` | exit 0, 54 PASS, 0 FAIL, 541 s; every line equal to `light_cone_test_field_output.txt` apart from timings, versions and the CLD path |
| `--mutate=mux` (μ dropped) | exit 1; its PASS and FAIL lines equal raw `ls_mut_mux.txt` |

**Verdict.** No condition on μ arises at n⁰ or n⁻¹ for the test field (checked symbolically, to h⁴), and the light cone
adds no number to #34's μ∞ = −1.0020 ± 0.0026. "C(μ) = 0 ⇔ S(μ) = 0" stays *conditional* on CLD's gaps (a)–(c).
The invertibility of the transport map is marked *proved*: the multiplier x/(1−x)(1−x²)^{−μ}e^{−J} has no zero on
(0, 1). The F = 0 check compares the script's own ODE and Frobenius matching with CLD's closed form, and `cwrong` fires
that comparison (D1, D2b). D2 and D3 do not fire under `cwrong` because they scan the script's own C; the declaration
was wrong, not the check. The approval's conditions (zeros told from poles by a declared rule, C through the script's
own chain, `gsign` not counted as a control) are met.

Commands: raw `I363-dh170/mac_review/run_review.sh`.
