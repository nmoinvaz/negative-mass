# #16: the sign of the Bonnor–Swaminarayan mass sum against the 1PN rigidity condition

Status: criteria written 2026-12-17, before any script ran (branch wip/i16-mass-sum). The result section is added at the
end after the runs.

## The question

PP's small-ε masses of the exact BS pair (gr-qc/9806114, §BS) are m⁽¹⁾ = ε²/(2h√(2h+2ε)) > 0 and
m⁽²⁾ = −ε²/((2h+2ε)√(2h)) < 0. With m = ε²/(2h)^{3/2} and d = ε/√(2h) they give m⁽¹⁾ + m⁽²⁾ = **+m²/d** to leading
order (`bondi_mass_check.py`, #15 R3). The Phase 3 1PN condition for a rigid (boost-symmetric) pair is
E_tot = μ₁ + μ₂ − μ₁μ₂/d = 0, i.e. μ₁ + μ₂ = **−m²/d** (`phase3/RESULTS.md`, "Is the pair rigid?"). The BS pair is
boost symmetric, so its particles keep a constant proper separation exactly. Both statements are about the same object.

## Claim to test (derived before any script, argued in the note below)

PP's m⁽ⁱ⁾ are Weyl parameters. A Weyl parameter is the flux of ∇ψ and equals the Komar mass, which carries the redshift
of the other body. The 1PN μ_A of EIH (Hadamard-regularized point particles) are the body's mass in its own local
asymptotic rest frame. In a Weyl field ψ = −m/s + ψ_e + … near body i, the local coordinates t′ = e^{ψ_e} t,
x′ = e^{−ψ_e} x (the axis has γ = 0) give

    μ_i = m⁽ⁱ⁾ e^{−ψ_e(i)},   ψ_e(i) = the potential of the other body at body i  (= −μ_j/d at leading order).

With the exact BS potential, ψ_e(1) = +m/d (the negative mass raises the potential) and ψ_e(2) = −m/d. Then
μ₁ = m(1 − ε/h), μ₂ = −m(1 − ε/2h), and Σμ = −m²/d, E_tot = 0. The opposite sign of the exponent gives
E_tot = 4m²/d, the identity map gives 2m²/d. The map is the same statement as m⁽ⁱ⁾ = μ_i(1 − μ_j/d), the Komar mass of
body i, so Σm⁽ⁱ⁾ = E_tot + E_int with E_int = −μ₁μ₂/d, and the effective strut of #15 carries −E_int.

What is argued and what is checked: the local-frame step (the mass of the body in its own asymptotic rest frame is the
1PN rest mass, "effacement") is **argued**. The planted checks test it on exact static solutions whose total mass is known.
The BS checks are **checked symbolically** to O(m²/d); the exact-solution inputs are read from the exact BS metric.

## Pass criteria (written before any of the scripts ran)

All scripts use sympy for the symbolic statements and mpmath (150 digits unless stated) for the numeric ones, exit 0 when
every check holds and 1 when any fails, and have `--mutate=NAME` options that must make the named check fail (exit 1).
A mutation that fires nothing exits 2. "→ 0" for a ratio means the sympy limit as ε → 0 at fixed h (or as m/d → 0 at fixed
mass ratio in the static solutions) is exactly 0.

### Planted truth: `mass_sum16_planted.py`

| ID | Check | Pass |
|----|-------|------|
| C1 | One Curzon particle ψ = −m/r: ψ is harmonic; the Weyl γ equations γ_ρ = ρ(ψ_ρ² − ψ_z²), γ_z = 2ρψ_ρψ_z are integrable and give γ = −m²ρ²/(2r⁴); the Komar mass (1/4π)∮∇ψ·dS over a sphere is m; the 1/r coefficient of g_tt = e^{2ψ} gives ADM mass m | all four exact (sympy), difference 0 |
| C2 | One Weyl rod of half-length σ (Schwarzschild, mass σ): Komar flux through a sphere of radius 2σ and 5σ, and the far-field coefficient of ψ | each equals σ to 1e-25 (mpmath, 40 digits) |
| C3 | Two Curzon particles at z = ±D/2: the γ cross term found by solving both Weyl equations; γ = 0 on both outer axes; γ₀ on the segment between; strut tension T = (1 − e^{−γ₀})/4 | γ₀ = −4m₁m₂/D² exactly, T = −m₁m₂/D² + O(m³/D⁴), equal to the Newtonian force m₁m₂/D² at leading order |
| C4 | Two Weyl rods (Bach–Weyl) of half-lengths σ₁, σ₂ with centres D apart: γ₀ by the line integral of γ_ρ dρ + γ_z dz from the outer axis around a rod to the segment between, along two different paths, against e^{γ₀} = (D² − (σ₁+σ₂)²)/(D² − (σ₁−σ₂)²) (recalled, not verified in print) and the tension magnitude σ₁σ₂/(D² − (σ₁+σ₂)²) | the two paths agree to 1e-15 and each agrees with the closed form to 1e-12, at three (σ₁, σ₂, D) |
| C5 | Energy bookkeeping with local masses on the double Curzon and on Bach–Weyl: ADM = m₁ + m₂ (exact, from the far field) against Σμ_A − μ₁μ₂/D + E_strut, with μ_A = m_A e^{−ψ_e(A)}, ψ_e(A) the exact potential of the other body on the axis, and E_strut = T e^{γ₀} L (L = D for Curzon, D − σ₁ − σ₂ for rods) | the m₁m₂/D coefficient of the difference is 0 (sympy series in 1/D at fixed m₁, m₂); the remainder at O(m³/D²) is reported, not tested |

Mutations for `mass_sum16_planted.py`: `identity_map` (μ_A = m_A), `opposite_map` (μ_A = m_A e^{+ψ_e}), `drop_strut`
(E_strut = 0), `strut_sign`, `wrong_gamma` (cross term with coefficient 1 instead of the solved value), `komar_half`
(Komar flux with ½). Each must make C5 (or C1–C4 for the last two) exit 1.

### The BS pair: `mass_sum16_map.py`

| ID | Check | Pass |
|----|-------|------|
| B1 | Near-particle extraction from the exact BS metric of the repo (`news_factor15_lib.lam_mu`, ε = 0.3, h = 1, t = 0): s·μ → −2m⁽ⁱ⁾ and the angle average (over a sphere of flat radius s about the particle) of μ + 2m⁽ⁱ⁾/s → 2ψ_e(i), against the exact closed forms m⁽ⁱ⁾ = a_i/A_i, ψ_e(1) = ε/(2h₁), ψ_e(2) = −ε/(2h₂), at s = 1e-40 | relative 1e-30 each |
| B2 | The slice t = 0 is of Weyl form with γ = 0 on the axis: λ + μ = 0 at ρ = 0 near each particle, between them and outside | each < 1e-30 |
| B3 | The derived map μ_i = m⁽ⁱ⁾ e^{−ψ_e(i)} as exact algebra in ε (sympy): Σμ/(−m²/d) → 1, E_tot/(m²/d) → 0, (|μ₂| − μ₁(1 + μ₁/d))/(m²/d) → 0, with d = A₁ − A₂ | all three limits exact |
| B4 | The Phase 3 acceleration (`phase3/collinear.py`, `acc`, Blanchet eq. 203 at rest) of both bodies with the derived μ: the proper-separation acceleration a₁ − a₂ + a_mid² d (as defined in `collinear.py`), divided by m²/d³ → 0; also equals −E_tot/d² | exact limit 0 |
| B5 | Boost charge: the 1PN G = Σμ_A x_A [1 − μ_B/(2d)] at x_A = A_A, t = 0, against the BS boost charge D = m d (#15: points 2D + strut −D) | G/D → 1 for the derived map; the origin-dependence A₂E_tot/D → 0 |
| B6 | Komar relation: m⁽ⁱ⁾ = μ_i(1 − μ_j/d) to O(m²/d), and Σm⁽ⁱ⁾ = E_tot + E_int = m²/d, the strut energy −D/A of #15 equals −E_int | exact leading coefficients |
| B7 | Ivanov (arXiv:1204.1269) eq. (en6) D̈ = −2Δμ/D² − μ²/D³ with 2Δμ = μ₁ + μ₂, μ² = −μ₁μ₂: equals −E_tot/d² of Phase 3 to O(Δμ²/d); the static point is D = μ²/(2\|Δμ\|) (his text prints D_FW = 2\|Δμ\|); with the derived map the BS pair sits on it | sympy identity; the static point of (en6) equals the root of E_tot = 0 |

Mutations for `mass_sum16_map.py`: `identity_map`, `opposite_map`, `swap_psi` (ψ_e(1) and ψ_e(2) exchanged), `half_map`
(exponent −ψ_e/2), `positive_only` (redshift applied to body 1 only). Each must make B3, B4 and B5 exit 1 (B3 for all of
them). B1 and B2 get their own: `wrong_m` (m⁽ⁱ⁾ with the 2 dropped from 2a_i/R_i in the comparison), `lam_sign`.

## Quantities the checks do not settle

- The exact distance between two Curzon singularities is infinite. d is the BRS-chart separation A₁ − A₂. Its difference from
  the harmonic separation of the 1PN formula is O(m) and enters E_tot at O(m³/d²) only.
- The E_tot residual at O(m³/d²) and the accuracy of the local-mass map beyond leading order need 2PN and are not tested.
- Whether the 1PN μ_A is the local asymptotic-frame mass is the effacement argument. C5 tests its consequence for the total
  energy of exact static solutions. It does not prove it.
