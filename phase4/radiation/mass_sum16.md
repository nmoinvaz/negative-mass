# #16: the sign of the Bonnor–Swaminarayan mass sum against the 1PN rigidity condition

Status: criteria written 2026-12-17, before any script ran (branch wip/i16-mass-sum). The result section follows the pass
criteria; every number in it comes from the logs in the raw folder `I16-rpi5` (`run_all.sh`) and from
`mass_sum16_planted_output.txt` and `mass_sum16_map_output.txt`, which are the base logs.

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

## Result (2026-12-17)

**The two signs are two mass definitions, and both computations stand.** PP's m⁽ⁱ⁾ = a_i/A_i are the Weyl (Komar) parameters
of the particles. The 1PN μ_A of Phase 3 are local rest masses. They are related by μ_i = m⁽ⁱ⁾e^{−ψ_e(i)}, with ψ_e(i) the
potential of the other particle at particle i. With that map the BS pair has E_tot = 0, μ₁ + μ₂ = −m²/d and
|μ₂| = μ₁(1 + μ₁/d) at O(m²/d), which is Phase 3's rigidity condition, on an exact solution. The same map written the other
way is m⁽ⁱ⁾ = μ_i(1 − μ_j/d), so Σm⁽ⁱ⁾ = E_tot + E_int = +m²/d with E_int = −μ₁μ₂/d the interaction energy. The sum of PP's
masses is the interaction energy, not a total mass.

Status words: the map's identities at O(m²/d) are *checked symbolically* (B3 to B7). The identification of μ_A with the effaced
local mass is *argued*. C5 is *checked symbolically* on two exact static families and is the evidence for that argued step.

### What each check found

| check | outcome | numbers (from the logs) |
|---|---|---|
| C1 one Curzon | PASS | ψ harmonic, γ = −m²ρ²/(2r⁴) solves both Weyl equations, Komar flux m, ADM m |
| C2 one rod | PASS | Komar flux − σ = 5.7e-42 at 2σ, 0 at 5σ; far field 1.1e-27 |
| C3 double Curzon | PASS | γ₀ = −4m₁m₂/D², T = −m₁m₂/D² + O(m³/D⁴), residuals 0 |
| C4 Bach–Weyl | PASS | γ₀ from three integration paths spread 7.2e-42, equals the closed form to the printed 15 digits, ‖T‖ − σ₁σ₂/(D² − (σ₁+σ₂)²) at most 3.6e-43, three parameter sets |
| C5 energy bookkeeping | PASS | ADM = Σμ − μ₁μ₂/D + E_strut at O(m) and O(m²/D) for Curzon and rods |
| B1 near-particle extraction | PASS | m⁽ⁱ⁾ to 6.2e-40, ψ_e(1) = ε/2h₁ and ψ_e(2) = −ε/2h₂ to 1.2e-80 |
| B2 λ + μ = 0 on the axis | PASS | below 1e-132 at seven points including 1e-20 from each particle |
| B3 sums and E_tot | PASS | Σμ/(−m²/d) → 1, E_tot/(m²/d) → 0, rigidity residual → 0 |
| B4 Phase 3 acceleration | PASS | proper-separation acceleration/(m²/d³) → 0 and = −E_tot/d² |
| B5 boost charge | PASS | G/D → 1, A₂E_tot/D → 0 |
| B6 Komar relation | PASS | m⁽ⁱ⁾ = μ_i(1 − μ_j/d), Σm⁽ⁱ⁾ = E_tot + E_int, strut energy −E_int |
| B7 Ivanov (en6) | PASS | (en6) = −E_tot/d² − Δμ²/d³, BS at his static point D_static/d → 1 |

Series of the masses in ε at fixed h (B3 prints them): μ₁/m = 1 − ε/h, μ₂/m = −1 + ε/2h; PP's m⁽¹⁾/m = 1 − ε/2h,
m⁽²⁾/m = −1 + ε/h. The negative mass is the lighter in m⁽ⁱ⁾ and the heavier in μ_A. Without the map, the PP masses give
E_tot/(m²/d) = 2 (B3 prints it).

### Controls (every one fires; exit codes in `exit_codes.txt` of the raw folder)

| script | mutation | fires | what it shows |
|---|---|---|---|
| planted | identity_map, opposite_map | C5 (curzon, rods) | wrong masses in the bookkeeping |
| planted | drop_strut, strut_sign | C5 (curzon, rods) | strut energy needed, and its sign |
| planted | wrong_gamma | C3b, C3c, C3e | wrong γ cross term |
| planted | komar_half | C1c, C2a | wrong Komar normalization |
| map | identity_map | B3a-c, B4a, B5a-b, B6a-b, B7c | E_tot/(m²/d) = 2, G/D = 3 |
| map | opposite_map | the same | E_tot/(m²/d) = 4, G/D = 5 |
| map | half_map, positive_only | the same | E_tot/(m²/d) = 1, G/D = 2 |
| map | swap_psi | the same | same limits as opposite_map (see below) |
| map | wrong_m | B1 | wrong mass extracted |
| map | lam_sign | B2 | slice not of Weyl form |
| map | ivanov_sign | B7a, B7b | wrong sign of Δμ in (en6) |

`swap_psi` is not an independent control. At leading order ψ_e(1) ≈ −ψ_e(2), so exchanging the two exponents gives the same
limits as flipping their sign. The pairing of ψ_e with the particle is tested by `positive_only` and `half_map`, which treat the
two masses differently, and by B1, which reads each ψ_e from its own particle.

### What is independent of what

- B1 and B2 read the exact BS metric through the #15 library (`news_factor15_lib.py`). That is shared with #15's checks, which
  are about the news, not the masses.
- B3, B5 and B6 are algebra on the closed forms of PP's parameters, using Phase 3's E_tot and G. B4 calls Phase 3's `acc`.
  B3 to B6 share Phase 3's EIH machinery.
- B7 compares with Ivanov's (en6), which he derives from four-momentum conservation and Fermi–Walker kinematics, not from the EIH
  Lagrangian. It shares only the formula for E_tot at leading order, and it agrees.
- C1 to C5 share nothing with the BS code. They test the map's consequence (C5) on solutions whose masses are known exactly.

### Discrepancies found (reported, not edited)

- `phase3/RESULTS.md` line 2 gives "B. V. Ivanov". arXiv, Crossref and INSPIRE give Pavel B. Ivanov (see
  `literature_notes.md`).
- Ivanov prints the static separation D_FW = 2|Δμ| (line 491 of the TeX) and D_crit = μ²/(2|Δμ|) (line 598). His (en6) gives
  the second. B7b tests that.
- PP print the masses in one parenthesis and do not define them. The definition used here is read off the metric (B1).

### Not settled

See the section below. In addition: B4 and B5 use Phase 3's formulas at leading order, so a 2PN term of order m³/d² cannot
show up in them. A 2PN check of the O(m³/d²) remainder of E_tot, and a proof of the effacement step, are the follow-ups.

## Quantities the checks do not settle

- The exact distance between two Curzon singularities is infinite. d is the BRS-chart separation A₁ − A₂. Its difference from
  the harmonic separation of the 1PN formula is O(m) and enters E_tot at O(m³/d²) only.
- The E_tot residual at O(m³/d²) and the accuracy of the local-mass map beyond leading order need 2PN and are not tested.
- Whether the 1PN μ_A is the local asymptotic-frame mass is the effacement argument. C5 tests its consequence for the total
  energy of exact static solutions. It does not prove it.

## Review (coordinator, 2026-12-17)

Merged into main from `wip/i16-mass-sum` (f64d0f5). Rerun on the Mac (`.venv`, Python 3.14, one thread, nice 10, from
`phase4/radiation`): `mass_sum16_map.py` and `mass_sum16_planted.py` exit 0, and their output equals the output of record
line for line. `mass_sum16_map.py --mutate=opposite_map` exits 1 on B3–B7. Checked by hand at O(m²/d): with ψ_e(1) = m/d,
ψ_e(2) = −m/d and m⁽¹⁾ = m(1 − m/d), m⁽²⁾ = −m(1 − 2m/d), the map gives μ₁ = m(1 − 2m/d), μ₂ = −m(1 − m/d), so
μ₁ + μ₂ = −m²/d and |μ₂| = μ₁(1 + μ₁/d).

Fixed in review: `phase3/RESULTS.md` line 2 now names P. B. Ivanov (arXiv:1204.1269 lists "Ivanov, Pavel"; checked on
arXiv). Ivanov's printed "D_FW = 2|Δμ|" was already recorded as a typo in `notes/novelty/RESULTS.md` (C2 entry).

Discrepancy: the two script commits (404e8ab, cebcb47) use the old `script: Capitalized` title form, and f64d0f5 has no
scope. They are pushed, so they stay.

Follow-up: #597 (prove the effacement step and test the O(m³/d²) remainder at 2PN).
