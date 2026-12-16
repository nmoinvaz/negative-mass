# Phase 2 results

## 1. Where the vacuum exterior can drive an instability — `vhat_negativity.py`

After Dotti–Gleiser's intertwining transformation, the even-parity problem on negative-mass
Schwarzschild is a regular Schrödinger operator Ĥ = −∂ₓ² + V̂. A negative eigenvalue needs V̂ < 0
somewhere. Using their closed-form seed (χ polynomial, eq. 55; static residual verified 0 for l ≤ 5;
χ > 0 on r > 0 for l ≤ 8), V̂ is negative only on a thin shell near the singularity:

| l | k | V̂ < 0 on r ∈ (units \|M\|) | min V̂ | \|M\|/R bound |
|---|---|---|---|---|
| 2 | 4 | [1.545, 2.674] | −19.8 | 0.374 |
| 3 | 20 | [0.618, 1.014] | −500 | 0.986 |
| 4 | 60 | [0.343, 0.552] | −4.5e3 | 1.81 |
| 5 | 140 | [0.221, 0.351] | −2.5e4 | 2.85 |
| 6 | 280 | [0.154, 0.244] | −9.8e4 | 4.09 |
| 7 | 504 | [0.114, 0.180] | −3.2e5 | 5.54 |
| 8 | 840 | [0.088, 0.139] | −8.8e5 | 7.20 |

**Statement.** If a negative-mass star has areal surface radius R with |M|/R < 0.374 (checked l ≤ 8;
the shell moves inward with l), then V̂ ≥ 0 everywhere outside the star. For any interface condition
of Robin type Ψ̂′ = κΨ̂ with κ ≥ 0 the exterior quadratic form is non-negative, so the vacuum exterior
cannot host an unstable mode by itself: any even-parity instability must be supplied by the matter
through the interface. (The odd-parity sector is already stable, GHI.) Caveat: κ is set by the matter;
the sign of κ is not established here.

## 2. Signed-source boson stars — `boson_star.py`

Shirokov's model (arXiv:2608.24577): sextic complex scalar, λ = 10240, λ²/μ = 4.8, units m = 1,
G_ab = 8πε T_ab with ε = −1 for the phantom (field equation unchanged ⇒ positive inertial/passive mass,
negative active/ADM mass). Static shooting in Schwarzschild-like coordinates, ω_phys = ω/α(∞).

| star | ω_phys | M_ADM (ours) | M_ADM (paper) | rms radius (\|φ\|-weighted) | paper | \|M\|/R |
|---|---|---|---|---|---|---|
| canonical | 0.7500 | +0.014626 | +0.014350 | 4.344 | 4.34 | 3.4e-3 |
| phantom | 0.7603 | −0.014580 | −0.014295 | 4.402 | — | 3.3e-3 |

- Radius and compactness reproduce the paper. Our masses are 1.9–2.0 % above the paper's.
  **Resolved (see `mass_check/RESULTS.md`):** the paper's solver reports the mass enclosed at the radius
  where φ falls to 5 % of φ_c (r ≈ 5.2, still inside the matter tail), not the ADM mass at infinity. Our
  enclosed mass at that radius reproduces the paper to 3×10⁻⁴; profiles agree to 1.4×10⁻⁵. Our values are
  the true ADM masses. The bias depends on frequency (0.977–0.985), so it is not a fixed factor.
- At equal frequency the phantom is heavier in magnitude (paper's Fig. 2): canonical ≈ +0.01424 vs
  phantom −0.01482 at ω ≈ 0.757. Both families lighten toward ω → 0.9 (≈ 0.57 of the campaign mass at
  ω ≈ 0.895; paper reports a floor ≈ 0.54 near ω ≈ 0.93).

| ω_phys (canonical) | M | ω_phys (phantom) | M |
|---|---|---|---|
| 0.6916 | +0.020506 | 0.7081 | −0.019763 |
| 0.7426 | +0.015218 | 0.7573 | −0.014820 |
| 0.7934 | +0.011823 | 0.8065 | −0.011620 |
| 0.8441 | +0.009624 | 0.8558 | −0.009551 |
| 0.8949 | +0.008339 | 0.9050 | −0.008387 |

**Consequence for §1.** These stars have |M|/R ≈ 3×10⁻³, two orders below 0.374. In code units the
l = 2 negative shell would sit at r ≈ 0.02–0.04, deep inside a core of rms radius ≈ 4.4. Whatever
the stability of these stars is, it is a property of the phantom matter, not of the negative-mass vacuum.

## 3. Dotti–Gleiser spectrum reproduced; exact stability thresholds — `dg_spectrum/RESULTS.md`

- Full problem, l = 2..8: E₀ = −(k/2)² to ≤3×10⁻¹³ (Chebyshev, Ψ̂ = r³u); exactly **one** negative eigenvalue in
  all 140 resolution/domain runs, confirmed by Sturm counts. (Numerical evidence for l ≤ 8, not a proof for all l.)
- φ₀ = 1/ψ₀ is an exact zero mode of Ĥ = (−∂ₓ+g)(∂ₓ+g), with a single node at r_s = 6/((l+2)(l−1)). This gives an
  exact count for the truncated (star-like) problem with Robin condition Ψ̂′ = κΨ̂ at areal radius R:
  #negative = [R < r_s] + [κ < κ_c(R)], κ_c = d ln φ₀/dx at R (closed form; matches bisection to 1e-7; 1000-case
  scan agrees).
- Thresholds (units |M|): Dirichlet unstable iff R < r_s (l=2: 1.5); Neumann/any κ ≥ 0 unstable iff R < r_*
  (l=2: 2.279, l=3: 0.879, l=4: 0.481, l=5: 0.307) — sharper than the §1 bound r_neg (2.674, 1.014, 0.552, 0.351).
  So the κ ≥ 0 statement of §1 holds with |M|/R < 1/2.279 = 0.439.
- Large R: an instability needs κ < κ_c → −(l+1)/R, i.e. a surface condition softer than the static vacuum tail by an
  O(1) factor. Small R: truncation reproduces the DG eigenvalue with error ∝ R⁴.
- Growth rate: the ~l⁴/12 growth belongs to the point singularity; any finite R with l-independent κ caps it
  (κ ≥ 0: only l ≲ 3/√R unstable; fixed κ < 0: growth ≤ |κ|). Caveat: a real star's interface condition may depend
  on l and frequency — not determined here.
- Note: DG08 eq. (27) as rendered on ar5iv has a sign slip in the l = 2 eigenfunction denominator; the correct form is
  r³(r−2M)⁴ e^{2(t−r)/|M|}/(4r³ + 12Mr² − 24M³).

## 4. Radial (l = 0) stability — `radial/RESULTS.md`

Derived with sympy (all six linearized equations residual 0), solved by compound-matrix shooting, cross-checked
by an independent FD pencil including complex eigenvalues.
- **Canonical validation:** the fundamental mode crosses σ² = 0 at the extremum of M and N (ω = 0.925844) to 2×10⁻⁸,
  and again at the strong-field maximum of N (ω ≈ 0.1997) to 1.3×10⁻⁶ in α₀.
- **Phantom (ε = −1):** the campaign star ω = 0.7603 is **radially stable** (no real growth rate up to |σ| = 2; no
  complex eigenvalue). The family is stable for ω ≲ 0.92891 and unstable above, exactly at dN/dω = 0 (to 8×10⁻⁸).
  The turning-point criterion carries over to ε = −1 **stated in N** (first law becomes dM = εω dN, so the M-form
  of the criterion flips sign). The phantom ω-fold at ω ≈ 0.4223 is not a stability change; the strong-field
  phantom branch (|2m/r| up to 0.4) is stable with no turning point found.
- Caveat: near ω ≈ 0.93 the instability is essentially the flat-space Vakhitov–Kolokolov Q-ball instability;
  the strong-field branch is the more meaningful test of how ε enters.

## 5. Proofs for all l — `dg_proof/RESULTS.md`

- **Theorem 1:** for every l ≥ 2 the Dotti–Gleiser operator Ĥ has exactly one negative eigenvalue, −(k/2)², simple; 0 is
  not an eigenvalue. Proof: ground-state identity u′² + V̂u² = φ₀²h′² + (φ₀φ₀′h²)′ (u = φ₀h) plus Glazman's lemma —
  imposing u(x_s) = 0 (one condition) makes the form non-negative, so at most one; the explicit DG mode gives one.
  This upgrades DG's numerical observation to a theorem.
- **Theorem 2:** the truncated-star count #neg = [R < r_s] + [κ < κ_c(R)] holds for all l, with closed-form κ_c; N has
  exactly one root r_* > r_s, so Dirichlet is unstable iff R < r_s, Neumann iff R < r_*, and κ ≥ 0 is stable for R ≥ r_*.
- Supporting lemmas for all l: closed-form χ coefficients, ψ₀ solves static Zerilli identically in l (previously checked
  l ≤ 5), χ > 0 on r > 0 (DG's argument verified and put in closed form), limit-point at both ends.
- κ_c asymptotics: large R, κ_c = −(l+1)/R − (l⁴+3l³+4l²+4)/(l(l−1)(l+2))R⁻² + …; small R, κ_c x_R = −1/2 − (l²+l−1)R/12 + ….
- Large l (*certified*, independently reviewed in #104; `dg_proof/RESULTS.md` §4): r_* < r_neg for every l (*proved*), and
  r_neg ≈ 9.636/((l+2)(l−1)) and r_* ≈ 8.486/((l+2)(l−1)) are limits, approached monotonically (the earlier "≈ 9/l²" is
  this law at moderate l).
- Conditional on: the sympy identities (symbolic in l; exact checks l = 2..10, root isolation l ≤ 50) and textbook
  theorems (Weyl limit-point/limit-circle, Kato form representation, Glazman's lemma); the link to metric perturbations
  rests on DG's intertwining equivalence.

## Non-radial stability (`nonradial/RESULTS.md`)
- Polar l = 2, 3: no growing mode for the phantom star (ω = 0.7603; also 0.70, 0.85 at l = 2) or the canonical star.
  Real γ scanned up to 300 (l = 2) and 1000 (l = 3), which contains the point-mass rates 137 and 686; argument-principle
  count finds no zero in 0.1 ≤ Re s ≤ 2, |Im s| ≤ 2.5.
- Axial: V_ax > 0 for all l ≥ 2, so stable.
- Exact identity κ_eff − κ_c = s²/(q_int − g); for the phantom star κ_eff > κ_c at every γ tabulated in [1e-4, 150]
  (independently re-checked from `kappa_eff_l2_w0.7603.csv`: min gap 5.4e-4 at γ = 1e-4).
- Compact phantom stars (#6): polar l = 2, 3 at α₀ = 1.10, 1.20, 1.30 (max |2m/r| up to 0.38): no growing mode on γ ∈
  [10⁻³, 300] (29 to 975 times the point-mass rate); κ_eff − κ_ext > 0 at all 31 γ. κ_eff − κ_c is negative at small γ
  for α₀ = 1.30, l = 2 (through a pole of q_int), so "κ_eff > κ_c" is a weak-field statement. *Numerical evidence.*
  These scans are on real γ only. Counting zeros of the polar determinant in the complex plane finds a slowly growing oscillatory
  l = 2 mode s₁ at every star from α₀ = 1.012575 to 1.51 (Re s = 5.4×10⁻⁵ to 2.4×10⁻⁴, Im s = 0.0098 to 0.319), and four growing
  l = 3 zeros at α₀ = 1.30 (#366, #505, #512, #517, #520; the third and fourth, Re s = 3×10⁻⁸ and 2.4×10⁻⁹, from #547 to #550; plus three and two more slowly growing l = 2 zeros at
  α₀ = 1.30 and 1.10, Re s 2×10⁻¹¹ to 7×10⁻⁷, from #502, #555 and #560; and at α₀ = 1.30 four and three growing l = 4 and 5 modes, Re s 6×10⁻⁹
  to 2×10⁻⁵ (#556); their energy near the star is negative (the total is zero, #569), mostly in the phantom scalar, and they grow by emitting
  gravitational waves:
  Re s = L/(2|E|) to 0.8 % (#557); `nonradial/compact_polar_branch520.md`). Between α₀ = 1.012575 and 1.0125 s₁ crosses
  the continuum's cut Re s = 0 above the branch point s = i(1 − ω) onto the other sheet and decays, so it does not reach the dilute star
  (α₀ = 1.0096), consistent with #5's count of 0 there. So the compact stars with α₀ ≥ 1.012575 are not shown stable (#538: s₁ = +5.47×10⁻⁵ + 0.32193 i there; the strip 10⁻⁶ ≤ Re s ≤ 10⁻⁴ counts 0 at 1.0125 to 1.0119). All of it
  rests on one determinant, except that an independently written solver (#501, `nonradial/indep_polar501.md`) finds the l = 2
  zero at α₀ = 1.30 (within 3×10⁻⁸ of #366's) and at 1.10, Re s > 0 at every grid; it shares the model, backgrounds, gauge and
  outgoing-condition form (an independent star solver, #529, reproduces the two backgrounds' ω to 4×10⁻¹⁰ and M to
  5×10⁻⁸, and on those stars the zeros move by at most 1.4×10⁻⁹, #533; the true Yukawa tail in place of u = −k − 1/r moves them
  by at most 3.5×10⁻¹³, #535); it counts exactly one zero in a small box around
  each (#528, argument principle and a trace
  integral). Its planted l = 3 check failed at first (#528, #531, #532). In binary128 on a background good to 10⁻¹³ it now meets
  it: #6's mini-star zero is reached within 6×10⁻⁷ in all 12 cells (#541). At α₀ = 1.30 it finds both l = 3 zeros within 4×10⁻¹⁰
  of #6's, both growing (#544; starts taken from #6's values). *Numerical evidence.*
- Open: l ≥ 4, slow modes Re s < 0.1, |Im s| > 2.5, compact stars beyond |2m/r| = 0.38 and complex s there, closely
  spaced real-root pairs.
