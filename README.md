# negative-mass

Working notes and code on negative (active) mass in general relativity: Bondi's 1957 runaway, the
stability of negative-mass Schwarzschild, regular negative-mass sources, and what remains open.

Repository: https://github.com/nmoinvaz/negative-mass

## Paper I — point-mass thresholds
N. Moinvaziri, *The instability of negative-mass Schwarzschild is a point-mass effect: exact thresholds for finite
stars* — [`paper/1-thresholds/main.pdf`](paper/1-thresholds/main.pdf)
- **Exactly one unstable mode.** The Dotti–Gleiser operator has exactly one negative eigenvalue for every l ≥ 2, at
  their growth rate k/(2|M|) (Theorem 1).
- **Exact count for a finite star.** With a Robin surface condition κ, the number of unstable modes is
  [R < r_s] + [κ < κ_c(R)], with κ_c in closed form (Theorem 2).
- **Thresholds.** A star with |M|/R < 0.439 and κ ≥ 0 has no unstable even-parity mode for any l; any finite radius
  caps the l⁴ growth of the point mass.
- **Large l.** r_* < r_neg for every l (proved). With c = (l+2)(l−1), c·r_* → 8.486 and c·r_neg → 9.636, both from
  above and strictly decreasing, and l²·r_neg increases to 9.636 from l = 5 (certified, independently reviewed;
  `phase2/dg_proof/RESULTS.md` §4).
- **Verified by:** `phase2/dg_proof/` (exact SymPy checks of every identity, symbolic in l and for l = 2–10),
  `phase2/dg_spectrum/` (independent numerical spectra, 1000-case scan).

![The threshold κ_c(R) of Theorem 2 for l = 2 to 5, and the point mass's l⁴ growth rate against finite stars](phase2/dg_spectrum/thresholds.svg)

## Paper II — negative-mass boson star
N. Moinvaziri, *Stability of a negative-mass boson star* —
[`paper/2-boson-star/main.pdf`](paper/2-boson-star/main.pdf)
- **Radially stable.** Shirokov's phantom star (ω = 0.7603) is stable; the family loses stability where the Noether
  charge N peaks. The first law dM = −ω dN makes the criterion flip sign when written in M.
- **Nonlinear evolution.** 1+1 simulations keep stable stars stationary to t = 1500 and reproduce linear growth rates
  of unstable ones to < 0.2 %.
- **Non-radial.** No unstable l = 2, 3 polar or axial mode; the star supplies κ_eff > κ_c, so the point-mass
  instability is not triggered. Numerical scans, not proofs.
- **Verified by:** `phase2/radial/`, `phase2/nonradial/`, `phase2/mass_check/`, `phase5/spherical/`.

![The complex growth rates s searched for polar modes of the phantom star, box by box, at true scale](phase2/nonradial/complex_s_boxes.svg)

## Paper III — ghost-scalar wormholes at large D
N. Moinvaziri, *The instability of ghost-scalar wormholes at large dimension* —
[`paper/3-wormhole-largeD/main.pdf`](paper/3-wormhole-largeD/main.pdf)
- **Growth rate.** The Ellis–Bronnikov wormhole's single unstable radial mode has
  W²a² = 2(D − 3) − 4 ln 2 + (π²/3 + 4 ln²2)/(D − 3) + … to tenth order, by matched asymptotics, with every
  coefficient through (D − 3)⁻⁸ in closed form. Ω₆ and Ω₇ are derived by hand reductions (#316, #377, #379) and agree with a
  numerical computation of the same order to 430 and 576 digits (#282, #315). Ω₇ is the first to contain a multiple zeta
  value that is not a product, ζ(5, 3). Ω₈ is computed from the order-10 matching integral on two grids that agree to 685
  digits, and its closed form, with one new constant ζ(9), is identified by an integer-relation search, not derived (#440). All 124 master integrals of weight 8 were derived again by a second code
  and agree exactly (#413, #475). All the ln 2 comes from one factor, W²a² = 2(D − 3)·2^(−2/(D−3))·F,
  with F free of ln 2 through ε⁹ (ε⁷ to ε⁹ identified by an integer-relation search).
- **Mode.** At large D the throat moves rigidly and the mode is (r/a) e^{1 − r²/a²} in the nearly flat region outside.
- **Threshold.** 1/W is the slope of the type I lifetime law between collapse and expansion; published runs in D = 4, 5, 6
  are consistent with it.
- **Verified by:** `notes/wormhole_largeD/` (symbolic check with control, two integrations against Torii–Shinkai's table,
  `paper_numbers.py`).

![The coefficients Ω₀ … Ω₆ of W²a², the estimate of Ω₇, and the error of each truncation](notes/wormhole_largeD/omega_coeffs.svg)

## Paper IV — black universes (draft)
N. Moinvaziri, *Linear radial instability of the Bronnikov–Fabris black universes, including the member whose horizon
sits at the throat* — [`paper/4-black-universes/main.pdf`](paper/4-black-universes/main.pdf)
- **One growing radial mode** for each of 19 members c ≠ −1 (c = −10 to −0.01), with a rate that tends to the
  horizon's surface gravity κ = 2/(πb) as c → −1.
- **The member c = −1**, whose horizon sits at the throat, has no normalizable mode. It grows instead through the
  horizon, δr = c₁ + c₂e^{κv}, with c₂ free in regular data and gauge invariant (proved by hand).
- **Nonlinear evolutions** give a lifetime slope of 1/W at c = −0.3 and −1.5, and 1/κ at c = −1, to 2.4×10⁻⁴.
- **Verified by:** `notes/black_universe/` (`paper/4-black-universes/paper_numbers.py`).

![Growth rate of the radial mode against c](notes/black_universe/growth_rate.svg)

More figures: [the remainder of smooth c = −1 data, whose growth coefficient follows −J/I₀](notes/black_universe/remainder.svg) (#322).

## Paper V — the Ellis threshold (draft)
N. Moinvaziri, *Near-critical evolution of the Ellis wormhole: the type I lifetime law, the settled black-hole mass and
the expanding throat* — [`paper/5-ellis-threshold/main.pdf`](paper/5-ellis-threshold/main.pdf)
- **Type I lifetime law** in D = 4, 5 and 6: two independent codes give the slope 1/W to a relative 7×10⁻⁶,
  3×10⁻⁵ and 5×10⁻⁴.
- **Settled mass** in D = 4: 0.2231a for the symmetric family. For a one-sided family it is 0.2355a and still rising as
  the data approach threshold, and it is not a function of the approached member's parameters alone.
- **The expanding throat** has H = k/(τ_s − τ), with k = 2.0000 in D = 4: it does not approach a de Sitter rate.
- **Verified by:** `notes/wormhole_evolution/` (`paper/5-ellis-threshold/paper_numbers.py`).

![Settled mass of the one-sided family against the distance from threshold, with the prediction from the member](notes/wormhole_evolution/settled_mass_member.svg)

More figures (`notes/wormhole_evolution/`):
- Settled mass: [against δ for family G](notes/wormhole_evolution/settled_mass_g.svg) (#253),
  [against the normal amplitude B](notes/wormhole_evolution/settled_mass_b.svg) (#266),
  [two more pulse routes](notes/wormhole_evolution/settled_mass_route.svg) (#283),
  [a third route, predicted blind](notes/wormhole_evolution/settled_mass_route3.svg) (#295),
  [the high-leverage route](notes/wormhole_evolution/settled_mass_route4.svg) (#305),
  [the moderate-leverage route](notes/wormhole_evolution/settled_mass_route5.svg) (#313).
- The reading of the member: [at departure ε = 1e-2](notes/wormhole_evolution/settled_mass_eps.svg) (#296),
  [eight readings of the throat speed and member](notes/wormhole_evolution/settled_mass_speed.svg) (#314),
  [the corrected reading, frozen and blind](notes/wormhole_evolution/settled_mass_blind.svg) (#317),
  [the second-order part at seven members](notes/wormhole_evolution/settled_mass_second.svg) (#318),
  [the held-out residuals against ε](notes/wormhole_evolution/settled_mass_eps_scan.svg) (#323).
- The throat: [the power-law tail of G's throat speed at D = 4](notes/wormhole_evolution/throat_tail.svg) (#291),
  [the D = 6 throat speed against B](notes/wormhole_evolution/drift_b6.svg) (#325).
- The threshold: [the binary128 bisection and its log law to 10⁻²⁰](notes/wormhole_evolution/extended_bisect.svg) (#227).

All five papers were written by Claude (Anthropic), running as agents on the author's machines; how each result was
checked is in the paper's "Computations and checks". None has been reviewed by experts yet.

## Repository layout
- `PLAN.md` — phases, status, next steps
- `paper/` — the five papers above, with the scripts that regenerate every figure from repo data
- `notes/literature.md` — papers read, with what each establishes
- `phase0/` — verification of published perturbation results for negative-mass Schwarzschild
- `phase2/` — regular negative-mass (phantom boson) stars: backgrounds, Dotti–Gleiser spectrum, radial and
  non-radial stability, mass-convention check against Shirokov
- `phase3/` — first post-Newtonian dynamics of the Bondi dipole
- `phase4/` — Witten-type lower bounds on ADM/Bondi mass with a signed source
- `review/` — code review of Shirokov's GRTeclyn (arXiv:2608.24577): `python/` (initial data, analysis),
  `cpp/` (evolution)

## Findings so far

1. **Negative-mass Schwarzschild is linearly unstable** (Dotti–Gleiser 2006/2008, reproduced). The earlier
   stability claim (Gibbons–Hartnoll–Ishibashi 2004) rests on a perturbation whose metric is discontinuous.
   Exactly one unstable mode per l — now **proven for all l** (phase2/dg_proof), localized at the singularity, growth ∝ l⁴.
2. **A regular star hides that instability.** φ₀ = 1/ψ₀ is an exact zero mode of the transformed operator, giving
   a closed-form threshold: with a non-energy-injecting surface condition (κ ≥ 0) a star is stable once
   R > r_*(l) (l = 2: 2.279|M|). The l⁴ growth belongs to the point singularity only.
3. **Shirokov's phantom boson stars reproduced.** Profiles match his tables to 1.4×10⁻⁵; his "ADM masses" are
   the mass enclosed where φ = 5 % φ_c and run 1.5–2.3 % below the true ADM mass.
4. **The phantom campaign star is radially stable.** The family loses stability exactly at dN/dω = 0; the
   turning-point criterion carries over to negative mass when stated in N (not M).
5. **The phantom point particle is Bondi's all-negative mass**: one parameter is inertial, passive and active
   mass; gravity alone cannot distinguish "positive inertial, negative active". At 1PN the dipole midpoint
   acceleration is exactly m/d² (no correction); a matched pair slowly contracts (d̈ = −E_tot/d²) — the separation law and rigidity condition were
   already found by Ivanov 2012 (arXiv:1204.1269).
6. **Mass bounds:** per slice, M ≥ −(phantom's weighted energy), tight to 0.1 % for the phantom star; no bound
   uniform in time. Radiation (phase4/radiation): the hyperbolic ± pair radiates at a constant rest-frame rate
   L₀ = (24/35)m⁶/d⁶ (checked two ways), so eternal motion loses unbounded energy. In the exact
   Bonnor–Swaminarayan solution it piles up where the particles reach null infinity (u → 0); the Bondi mass is
   positive for u > 0, and whether the cuts u < 0, where it is negative and falls without bound, are regular is open
   (#598). A 1PN back-reaction toy model suggested that a pair from rest stops accelerating, but its first step is
   unsupported at 3.5PN (#12). M_B → −∞ is not established.
7. **Review of Shirokov's code:** the runaway physics is implemented correctly (signs, couplings, diagnostics
   verified). Two real bugs off the paper's path (boosted-star Π sign; Ψ4 matter term zeroed). Precision
   claims are weaker than stated: the a = M̄/d² agreement rests on the coarse grid (fine grid 7 % higher at
   d = 10), and the acceleration rises ~11 % over the run on both fine grids. That rise is not gauge, separation,
   constraint or boundary error and barely converges between the two fine grids; field-content growth runs
   the wrong way across grids. Only the stars' slowly drifting frequency tracks it (implying ~9–11 % mass growth),
   unconfirmed. Early-time fine-grid a·d²/M̄ (true mass) ≈ 1.01–1.02; "steady to 2 %" holds only on the coarse
   grid and only to t ≈ 300.
8. **Lone stars are stationary** (phase5/spherical): an accurate 1+1 nonlinear evolution keeps both campaign
   stars (ε = ±1) stationary to t = 1500 (drifts ≤ 1e-6, 4th-order convergent; unstable-star growth rates match
   the radial analysis to < 0.6 %). Shirokov's lone-star drifts are 4–5 orders larger, so they are 3D-code or
   initial-data artefacts; his 5 %-radius seam is not the cause. The frequency→mass proxy holds to a few %.

Novelty status of each result: `notes/novelty/RESULTS.md`.

9. **No non-radial instability found** (phase2/nonradial): for the phantom star, l = 2, 3 polar perturbations have no
   growing mode (real γ up to 300 / 1000, covering the point-mass rates 137 / 686; no complex growing mode in
   0.1 ≤ Re s ≤ 2, |Im s| ≤ 2.5), and the axial sector is stable for all l. The interior supplies κ_eff > κ_c, so the
   point-mass instability is not triggered. Scans, not proofs: l ≥ 4, Re s < 0.1 and compact stars remain open.

## Setup
Software and environment: [setup.md](setup.md).
```
pip install -r requirements.txt
python phase0/verify_zerilli.py   # several minutes (symbolic limits)
python phase0/mode_width.py
```
Each phase directory has a `RESULTS.md` and per-script `*_output.txt`.
