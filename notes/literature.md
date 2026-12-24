# Literature notes

## Foundations
- **Bondi 1957**, Rev. Mod. Phys. 29, 423 — inertial / passive / active mass; runaway pair from Weyl metrics
  (negative-mass source cancels the conical defect). *Read from a PDF copy for the novelty check
  ([novelty/RESULTS.md](novelty/RESULTS.md) §C).* Chapel Hill version:
  https://edition-open-sources.org/sources/5/24
- **Bonnor & Swaminarayan 1964**, Z. Phys. 177, 240 — exact uniformly accelerated pairs.
- **Bičák, Hoenselaers & Schmidt 1983**, Proc. R. Soc. A 390, 397 & 411 — solutions without nodal singularities
  (part II: self-accelerating particles). Only pairs with one negative mass move freely without struts.
- **Bonnor 1989**, GRG 21, 1143 — assumes no runaways ⇒ all mass negative; negative-mass cosmologies;
  footnote: Bondi's same-sign-inertial / opposite-active case violates the third law but is allowed in GR.
  https://januscosmologicalmodel.com/pdf/bonnor1989.pdf
- **Forward 1990**, J. Propulsion Power 6, 28 — runaway conserves momentum and energy.

## Linear stability of negative-mass Schwarzschild
- **Gibbons, Hartnoll & Ishibashi 2004**, hep-th/0409307 — vector modes stable; scalar modes: family of BCs
  q ∈ ℝℙ¹, q_C = 2 + log(98/9), Friedrichs extension "stable". Flaw: truncation at r_C (see phase0/RESULTS.md).
- **Gleiser & Dotti 2006**, gr-qc/0604021, Class. Quantum Grav. 23 (2006) 5063–5078, doi:10.1088/0264-9381/23/15/021
  (arXiv listing and INSPIRE) — kinematic singularity at r = 3μ/(2λ); exact smooth unstable modes. Two arXiv versions,
  read 2026-11-23 (#149). v1 (5 Apr 2006) has no Lemma 1, (nv1), (im) or (cz); its expansion (exp) of the ζ-ODE at r_s
  forces ζ′(r_s) = −2λ²/(3μ(2λ+3)) ζ(r_s). v2 (29 May 2006) prints Lemma 1's (cz) (eq. 16) with +2λ²/(3μ(2λ+3)), the
  opposite of its own (exp) and (RW17). Its (nv1) (eq. 14) has the K that follows from (3)–(4), an H₁ 2/r times the
  derived one, and the sign of H₂'s ζ term reversed. The paper's explicit mode (RW24a) fits the derived map, not the
  printed H₁ and H₂ (#146, #149; phase2/dg_proof/zerilli_gauge_rs.md). Journal text not read (publisher HTTP 403),
  *(unverified)*.
- **Dotti & Gleiser 2008**, arXiv:0809.3615 — intertwiner Ψ̂ = (∂ₓ − ψ₀'/ψ₀)Ψ_z; unique self-adjoint
  extension; instability excitable by generic data. Corollary: linearly unstable. Its eq. (61) prints
  −ℓ(ℓ+1)/(4|M|x) for the x⁻¹ term of V̂; the exact coefficient is 0 (phase2/dg_proof/RESULTS.md, L2/L3; #142).
  Three arXiv versions (21 Sep 2008, 19 Jun 2009, 17 Sep 2009); Class. Quantum Grav. 26 (2009) 215002,
  doi:10.1088/0264-9381/26/21/215002 (listing and INSPIRE; journal text not read, HTTP 403, *(unverified)*). Lemma 1
  (v2, v3; unnumbered (crc) in v1): a metric perturbation is smooth iff Ψ_z is C^∞ off r_s = −3M/λ with a Laurent
  expansion Σ_{j≥−1} c_j(r − r_s)^j, c₀ = λ²c₋₁/(3M(3+2λ)). With ζ = (2λr − 3μ)Ψ_z, μ = −2M, this is
  ζ′(r_s) = −2λ²/(3μ(2λ+3)) ζ(r_s), the sign #146 derives. v1 says (crc) "fixes a sign error in the analogous equation
  (16)" of DG06 (#149).
- Related: Dotti–Gleiser–Pullin gr-qc/0607052 (super-extremal RN/Kerr); Cardoso–Cavaglia gr-qc/0604101
  (negative-mass Schwarzschild–(A)dS).

## Regular negative-mass sources
- **Mbarek & Paranjape 2014**, arXiv:1407.1457 — any nonsingular matter approaching negative-mass Schwarzschild
  must violate the DEC; DEC-satisfying perfect-fluid bubbles exist in de Sitter. Resolves the apparent tension
  with Shirokov (his phantom violates the NEC).
- Belletête & Paranjape 2013, arXiv:1304.1566; Mbarek, Savard, Paranjape, arXiv:1910.01774 (stable thin-wall bubbles).

## Radiation-driven instability of negative-energy modes (#553)
Read for `phase2/nonradial/mechanism553.md` on 2026-12-05.
- **Comins & Schutz 1978**, Proc. R. Soc. Lond. A 364, 211–226. Read: abstract, §1, the tunnelling passage of §4, and the
  closing section. A massless scalar field on a rotating ultracompact star with an ergoregion, by WKB at large m. Unstable modes
  exist for |m| > m₀, with e-folding time τ₀ exp(2βm) and β of order 1. §1 states the mechanism: a small negative-energy
  perturbation "radiates positive energy to infinity, thereby amplifying itself". The unstable modes are nearly bound states
  that tunnel out through the potential. Not in it: ghost or phantom matter, a nonrotating star, or gravitational perturbations.
- **Friedman & Schutz 1978**, ApJ 222, 281–296. Read: abstract and §I. Rotating Newtonian stars: perturbations with large m make
  the canonical energy E_c negative, so all rotating stars are unstable or marginally unstable to gravitational radiation (the
  CFS instability). Not in it: matter with negative kinetic energy, or a nonrotating star.
- **Cuccagna, Pelinovsky & Vougalter 2005**, Comm. Pure Appl. Math. 58, 1–29, doi:10.1002/cpa.20050. Read: abstract, §1, §5 and
  Proposition 5.1. In linearized NLS, unstable eigenvalues are tied to the negative-energy spectrum. Under a generic perturbation
  with a nonzero Fermi golden rule, an embedded eigenvalue of negative energy becomes an isolated complex (unstable) eigenvalue,
  and one of positive energy leaves the point spectrum. It credits Grillakis (his theorem 2.4), Tsai & Yau, and Soffer &
  Weinstein. Not in it: gravity or radiation to null infinity. The parts read give no explicit rate formula.
- **Friedman & Morsink 1998**, arXiv:gr-qc/9706073. Read: abstract. Axial (r-mode) perturbations of rotating relativistic stars
  have negative canonical energy for every m ≥ 2. Not about ghost matter.
- *Search only, not a novelty claim:* web searches on 2026-12-05 found no work on nonradial or polar perturbations of
  phantom-field stars, and none on gravitational-wave-driven growth of ghost-matter modes. The nearest hits are perturbations of
  phantom wormholes and black holes (arXiv:1205.2224, 1806.03282, 2507.02258), seen as titles only. They treat radial or axial
  sectors and wormholes, not this mechanism.
- Named, not read: Friedman 1978, Commun. Math. Phys. 62, 247 (generic instability of rotating relativistic stars); Grillakis
  1990; Tsai & Yau 2002; Moschidis 2018, Commun. Math. Phys. 358, 437 (a proof of Friedman's ergosphere instability for scalar
  waves).
- **Friedman & Schutz 1978a**, ApJ 221, 937–957, doi:10.1086/156098 (the companion of the ApJ 222, 281 paper above, which
  Paper II cites as FS1978). Read for #569 on 2026-12-16 (ADS scan): abstract and §III a–c, Eqs. (32)–(56). The perturbation
  operators are symmetric, so an action exists (Eq. 35); the symplectic product W (Eq. 39) is conserved (Eq. 40); the canonical
  energy is E_c = W(ξ̇, ξ)/2 = ∫(ξ̇ ∂L/∂ξ̇ − L) dV (Eqs. 42, 44), and for complex ξ it is the sum over real and imaginary parts.
  For a normal mode e^{iσt}, E_c = σ[(Re σ)⟨ξ, Aξ⟩ − ½⟨ξ, iBξ⟩] (Eq. 50), so "either σ is real or E_c vanishes": a conserved
  E_c must vanish for a mode that grows or decays exponentially. J_c vanishes likewise (Eq. 51), and E_c/J_c = −σ/m for real σ
  (Eq. 52), which they say holds for linear Lagrangian systems generally. §III c: E_c is not invariant under trivial
  displacements (a gauge freedom). Not in it: an infinite domain with radiation through a sphere, a flux term, or ghost matter.
  `phase2/nonradial/energy569.md` (theorem A) uses Eq. (50)'s argument in the form 2 Re s E(<R) + F(R) = 0 with F -> 0 at
  infinity for a growing outgoing mode.
- **Kollár & Miller 2014**, SIAM Rev. 56(1), 73–123, doi:10.1137/120891423, arXiv:1209.3185. Read for #569 on 2026-12-16
  (ar5iv): §1.1 to §1.3. Linearized Hamiltonian system dy/dt = JLy, energy E[u] = (Lu, u) conserved (Eqs. 1, 2). For
  JLu = νu, Eq. (7) gives Re ν (Ku, u) = 0 and (Lu, u) = −Im ν (Ku, u), K = (iJ)⁻¹, so an unstable eigenvalue (Re ν ≠ 0) has
  E[u] = 0; the Krein signature (Eq. 8) is defined only for purely imaginary eigenvalues, where E need not vanish. Not in it
  (parts read): radiation to infinity, resonances, or a rate formula. Credited in energy569.md for the zero energy of an
  unstable mode.
- Used in energy569.md without a source read: the pole-zero symmetry of a unitary S-matrix (the zero of the outgoing amplitude
  at the mirror image of a resonance pole), standard in potential scattering. energy569.md derives it from the Noether current
  (Lemma 2), not from a textbook, and makes no novelty claim for it or for the factor 4.

## Quantum
- **Cline, Jeon & Moore 2004**, hep-ph/0311312 — ghost vacuum decay via gravitons; divergent phase space;
  needs a Lorentz-violating cutoff. Carroll, Hoffman & Trodden 2003 (PRD 68, 023509).

## Numerical relativity
- **Shirokov, Aug 2026**, arXiv:2608.24577 (single-author preprint, not peer reviewed) — two complex scalars,
  phantom sector enters Einstein eqs with a minus sign (positive inertial/passive, negative active mass).
  Runaway survives full GR: a ∝ d^−2.03, signed momentum conserved, no detectable radiation; lone phantom
  star to t = 1000. Open: off-axis kicks, rigidity past t ≈ 200, relativistic-speed radiation; N = 192 test
  predicts d(400) ≈ 10.7.
- **Ghost-wormhole thresholds vs. Choptuik critical collapse** (Shinkai–Hayward gr-qc/0205041, González–Guzmán–Sarbach
  0806.0608/0806.1370, normal + ghost σ-models, phantom collapse): see `notes/critical_ghost.md`.
- **Torii & Shinkai 2013** (TS13), "Wormholes in higher dimensional space-time: Exact solutions and their linear stability
  analysis", Phys. Rev. D 88, 064027, arXiv:1309.2058, doi:10.1103/PhysRevD.88.064027. Read 2026-11-26 (#202): arXiv v1
  (9 Sep 2013, 6 pages, the only arXiv version) as page image, text layer and TeX source, which agree on Table I. Reference
  checked against arXiv, INSPIRE (recid 1253353) and Crossref (volume 88, issue 6, article 064027, issued 2013-09-13).
  Journal text not read (publisher HTTP 403): whether its Table I differs from v1 is *(unverified)*.
  - **Contains.** The ghost-scalar (ε = −1, massless) wormhole in n = D spacetime dimensions, static, spherical and
    reflection symmetric: f ≡ 1, R′ = √(1 − (a/R)^{2(n−3)}), Ellis's R = √(r² + a²) at n = 4, throat radius scaled to a = 1.
    Linear stability of the spherical modes e^{iωt}: a gauge-invariant ψ₁ with −ψ₁″ + Vψ₁ = ω²ψ₁ (V singular at the
    throat), regularized with the zero mode ψ̄₁ = 1/(R₀^{(n−4)/2}R₀′) into −Ψ₁″ + W(r)Ψ₁ = ω²Ψ₁ (3.17), W(r) =
    −[3(n−2)²R₀^{−2(n−3)} − (n−4)(n−6)]/(4R₀²) (3.18). Table I lists the one negative ω² found at n = 4 … 11, 20, 50, 100,
    each printed to 15 significant digits, and says the time scale of the instability shortens as n grows.
  - **Does not contain.** How the eigenvalues were computed (no scheme, grid, domain or tolerance; the acknowledgments
    name only the computers). Any uncertainty or statement of precision for Table I. A proof that there is exactly one
    negative eigenvalue (the abstract says "all higher-dimensional wormholes"; Table I has 11 values of n). Values at other n,
    any formula or large-n behavior, tabulated eigenfunctions (Fig. 3 only), nonlinear evolution (deferred to later papers).
  - **Table I against #195's crate** (`notes/wormhole_largeD/ts13_digits.py`, output `ts13_digits_output.txt`). W²a² = −ω²
    (a = 1, e^{Wt} = e^{iωt}). The crate's quad-double values are rounded to 15 digits here.

    | n | ω² as printed | crate W²a² | crate − (−ω²) |
    |---|---|---|---|
    | 4 | −1.39705243371511 | 1.39705243433351 | +6.18e−10 |
    | 5 | −2.98495893027790 | 2.98495893035176 | +7.39e−11 |
    | 6 | −4.68662054299460 | 4.68662054311946 | +1.25e−10 |
    | 7 | −6.46258414126318 | 6.46258414136979 | +1.07e−10 |
    | 8 | −8.28975936306259 | 8.28975936307248 | +9.89e−12 |
    | 9 | −10.1535530451867 | 10.1535530449455 | −2.41e−10 |
    | 10 | −12.0442650147438 | 12.0442650144979 | −2.46e−10 |
    | 11 | −13.9552091676647 | 13.9552091674964 | −1.68e−10 |
    | 20 | −31.5751101285105 | 31.5751101283585 | −1.52e−10 |
    | 50 | −91.3457759137153 | 91.3457759136296 | −8.57e−11 |
    | 100 | −191.283017729717 | 191.283017730359 | +6.42e−10 |

    The printed values agree with the crate to 9.35 … 12.03 significant digits, at no row to the last printed digit.
    `one_mode.log` (N4: shooting for TS13's own (3.18) potential, which `ts13_digits.py` checks equals its U exactly; no code
    shared with the crate) equals the crate at all 12 digits it prints at n = 4, 10, 20, 50. Table I minus that value is
    −6.2e−10, +2.4e−10, +1.1e−10, +1.2e−10 there. That is **numerical evidence** that Table I's digits beyond about the 9th
    to 12th significant are not accurate at those four n. At the other seven rows the evidence is the crate alone (its qd and
    od lanes agree to 60 digits but share code). growth.csv's D = 4 … 11 rows are Table I rounded to 12 decimals, so they
    carry that error; no csv digit there goes beyond the printed ones. README.md's quoted [TS13] values are roundings of
    Table I.

- **[CCP26] G. Caridi, F. Corelli, P. Pani 2026**, "Challenging the Weak Cosmic Censorship with Phantom Fields", arXiv:2603.13210 (gr-qc;
  v2, 6 Nov 2026; abstract, setup, breakdown section and conclusions read from the PDF, 2026-12-01, #507). Spherical collapse of a massless
  phantom (and, as control, canonical) scalar wave packet from flat data, fourth-order finite differences in Schwarzschild-like coordinates
  (areal radius r, so a throat with dr = 0 cannot be represented). The canonical field shows Choptuik's threshold (A* → 0.566 M̃). The
  phantom packets disperse at every amplitude studied; the evolution breaks down above an amplitude A_break that moves with the CFL factor, and
  the authors judge the breakdown numerical. No trapped surface or naked singularity is found. Bears on #509; not on Paper V's claims.
- **[WOLK26] J. Wysong, S. Overvaag, H. Lim, J.-H. Kimn 2026**, "Metastability Landscapes in Nonlinear Ghost-Normal Scalar Fields",
  arXiv:2604.25635 (math.DS; v3, 5 Nov 2026; earlier title "Numerical Investigations of Stable Dynamics in the Presence of Ghosts"; abstract
  and setup read, 2026-12-01, #507). Flat space, no gravity: one ghost and one normal scalar coupled by a quartic (and a lifted φ⁶) potential,
  spacetime finite elements; maps the time to growth against amplitude, wavenumber and spectral tilt. The coupling is a direct potential, not
  gravity, so it differs from family G (ghost and normal pulses coupled only through gravity). Bears on #510; not on Paper V's claims.

## Warp drives: matter sources, energy conditions, ADM quantities
Read for #60 on 2026-11-13. Journal data checked against INSPIRE, arXiv identifiers against arXiv. The comparison with
`notes/warp/phantom_source.md` and `notes/warp/mass_bounds.md`, the search log and what was not read are in
`notes/warp/prior_work.md`. Below, u is the 4-velocity of the matter and n the Eulerian normal.

### The metric
- **Alcubierre 1994**, arXiv:gr-qc/0009013, Class. Quantum Grav. 11, L73–L77, doi:10.1088/0264-9381/11/5/001 (checked on
  arXiv). Defines ds² = −dt² + (dx − v_s f(r_s) dt)² + dy² + dz² with the tanh profile, and gives the Eulerian energy
  density −(v_s²/32π)((y² + z²)/r_s²) f′² < 0 (Eq. 19; the arXiv text prints r_c where r_s is meant, as #57 found).
  Concludes that exotic matter is needed. Names no matter model. Reproduced in `notes/warp/alcubierre_bounds.py`.

### Matter sources
- **Santos-Pereira, Abreu & Ribeiro 2020**, arXiv:2008.06560, EPJC 80, 786. Dust T = μ u u with u = n, for a general
  shift β(t, x, y, z). The field equations force μ = 0 and β independent of y and z, which is vacuum with β obeying the
  inviscid Burgers equation (Sec. IV). Does not treat u ≠ n or any other matter.
- **Santos-Pereira, Abreu & Ribeiro 2021a**, arXiv:2101.11467, EPJC 81, 133. Perfect fluid with u = n. The field
  equations give p = 3μ (Eq. 3.4). With p constant, either β is linear in y with μ ≤ 0, or β is complex, or the
  solution is vacuum. A "parametrized perfect fluid" with extra stresses and heat flux admits μ > 0. Does not treat a
  perfect fluid with u ≠ n, or scalar fields.
- **Santos-Pereira, Abreu & Ribeiro 2021b**, arXiv:2108.10960, EPJ Plus 136, 902. Perfect fluid with Λ and u = n
  (Eqs. 3.2–3.9). Every solution is vacuum (Λ = μ = p = 0, Burgers) or has β depending on (t, y) or (t, z) only and
  complex. Same group, read only in abstract and setup: charged dust with u = n (arXiv:2102.05119, GRG 53, 23), the MG16
  summary (arXiv:2111.01298), Burgers reductions (arXiv:2510.11836, EPJ Plus 141, 921), Darmois matching to Minkowski
  (arXiv:2512.12541, EPJC 86, 46) and the thesis that collects them (arXiv:2508.20348).
- **Abellán, Bolívar & Vasilev 2023a**, arXiv:2302.13826, GRG 55, 60. Anisotropic fluid with u = n and principal axes
  x, y, z, general β. The field equations give p_x = 3ρ = ±(3/2)(p_y − p_z) (Eqs. 30–31). Dust, an isotropic fluid, or
  equal tangential pressures force ρ = p_x = 0 and β independent of y or of z, for Cartesian and cylindrical warps.
  Does not treat u ≠ n. Companion: spherical warp metrics with fluids, numerical (arXiv:2305.03736, EPJC 83, 7;
  abstract and setup read).
- **Béatrix-Drouhet 2020**, arXiv:2012.09941 (preprint, "submitted to JBIS"). Fits the Alcubierre G_ab (σ = 8, R = 1)
  with mixtures of two or three anisotropic fluids in boosted and rotated tetrads, by least squares on a grid. Lists
  seven nonzero cylindrical components (tt, XX, tX, ρρ, ρX, ρt, ϕϕ), no ϕ cross terms. Says one fluid (four unknowns,
  seven equations) gives an overdetermined system that is "usually inconsistent", without a proof.
- **Clough, Dietrich & Khan 2024** [CDK24], arXiv:2406.02466, Open J. Astrophys. 7. Initial matter is the whole
  G_ab/8π, with anisotropic stress and momentum, relaxed in time towards a stiff fluid at rest in the Eulerian frame. A
  fluid with a general rest frame is left for later work (Sec. 2.2, Conclusions).
- **Lentz 2021**, arXiv:2006.07125, CQG 38, 075015. Claims a positive-energy soliton sourced by an Einstein–Maxwell
  plasma. Disputed by Santiago, Schuster & Visser 2022 (App. C), by Celmaster & Rubin 2025 (arXiv:2511.18251, preprint:
  the Eulerian energy density is negative in regions) and by Barzegar, Buchert & Vigneron 2026 (Errors 16–17). Abstracts
  and the critiques read, the claim not checked here.
- **Fell & Heisenberg 2021**, arXiv:2104.06488, CQG 38, 155020. Zero-vorticity drive with non-negative Eulerian energy;
  Santiago et al. 2022 show other observers still see the WEC fail. Abstract read.
- **Buchert & Frackowiak 2026**, arXiv:2605.03653, Universe 12, 132. Synge's G-method for Natário-class metrics;
  proposes tilted fluid flows for later work. Abstract read.
- **González-Díaz 2007**, Phys. Lett. B 657, 15, doi:10.1016/j.physletb.2007.09.041. Phantom energy accreted onto a
  two-dimensional superluminal bubble, a test fluid, not a source of the metric. *Abstract only (INSPIRE), no arXiv
  version.*
- Modified sources, abstracts read: DeBenedictis & Ilijić 2018, arXiv:1807.09745, CQG 35, 215001 (Einstein–Cartan
  spin can restore the WEC and NEC); Huey 2024, arXiv:2311.07193, CQG 41, 135007 (thin membranes with perfect-fluid-like
  surface stress, not compact).

### Energy conditions
- **Pfenning & Ford 1997**, arXiv:gr-qc/9702026, CQG 14, 1743. Total Eulerian energy E = −(v²/12)∫ r² f′² dr (Eq. 26),
  with a thin-wall estimate (Eq. 28), and quantum-inequality bounds. No momentum density.
- **Natário 2002**, arXiv:gr-qc/0110086, CQG 19, 1157. Theorem 1.7: a non-flat warp drive (unit lapse, flat slices)
  violates the WEC or the SEC. Introduces the zero-expansion drive. Secs. 1 and 2 read in the arXiv v3 text for #66,
  whose closed-form μ equals Sec. 2's ρ ([warp/natario.md](warp/natario.md)).
- **Lobo & Visser 2004a**, arXiv:gr-qc/0406083, CQG 21, 5871, and **2004b**, arXiv:gr-qc/0412065 (Spanish Relativity
  Meeting proceedings). For null k along ± the direction of motion, the exact T_ab k^a k^b is −(v²/8π)|∇⊥f|² ±
  (v/8π)∇⊥²f (2004a Eq. 15), so the NEC fails at arbitrarily small v. The ± average is 4ρ (Eq. 16), which is T_zz = 3ρ
  in the Eulerian frame. Transverse null directions likewise (Eqs. 18–19). In linearized theory T_0i = O(v) and
  T_ij = O(v²) (2004a Sec. III), and boosted observers see ρ < 0 at O(v) (2004b Eq. 8). The O(v) term integrates to
  zero, so they quantify the net violation as O(v²) ≈ −v²R²σ. They state, without computing it, that the ADM mass is
  zero. They do not integrate |J| or split T.
- **Alcubierre & Lobo 2017**, "Warp drive basics", arXiv:2103.05610, Fundam. Theor. Phys. 189, 257–279. Review; repeats
  the NEC computation of Lobo & Visser (Eqs. 12–13).
- **Santiago, Schuster & Visser 2022**, arXiv:2105.03079, PRD 105, 064038. For unit lapse and flat slices:
  ρ = (K² − tr K²)/16π and the Eulerian flux f_i = (1/16π)(∇×∇×v)_i with v = −β (Eqs. 4.7–4.8), which is the J of
  mass_bounds.md item 1. All such drives violate the WEC, SEC and DEC, and the NEC under subsidiary conditions. For
  Alcubierre they cite G_zz = 3G_nn, "established by explicit computation" with no geometric reason given (Sec. 7.1).
  Zero-vorticity drives are Hawking–Ellis Type I. No algebraic type for Alcubierre, no matter model.
- **Helmerich et al. 2024**, arXiv:2404.03095, CQG 41, 095009 (Warp Factory), and **Fuchs et al. 2024**,
  arXiv:2405.02709, CQG 41, 095013. Numerical NEC, WEC, SEC and DEC over sampled observers. Fuchs et al. add a shift to
  a matter shell of positive ADM mass and report no violations; a larger shift adds momentum flux, which the energy
  density must exceed, and the bound is left open (Sec. 5.2). Grep-level reading. Barzegar et al. 2026 (Error 18) say
  the shell metric does not solve the Einstein equations.
- **Rodal 2026**, arXiv:2512.18008, GRG 58, 1. Eigenvalues of G^a_b for one parameter set. Alcubierre is Hawking–Ellis
  Type IV along the whole axis of motion and over the equatorial cut, except an annulus of width ≈ 2Δ about the wall,
  which is Type I (Sec. 4.2). Type IV implies NEC violation. Builds an irrotational drive that is Type I everywhere.
  Does not ask which matter could be the source.
- **Le 2026**, arXiv:2602.18023, CQG 43, 215013. Observer-complete NEC, WEC, SEC and DEC tests as matrix inequalities.
  For flat-slice, unit-lapse drives with β ∝ v, ρ_n and S_ij ∝ v² and |j| ∝ v exactly. When ĵ is a principal axis of
  S_ij, the (n, ĵ) block has complex eigenvalues iff 2|j| > |ρ_n + S_∥|, and the null witness k = n ± ĵ gives
  ρ_n + S_∥ − 2|j|, linear in |j| (Eqs. 18–19). Numerically the Alcubierre wall (f ∈ [0.1, 0.9]) has a Type I
  fraction of 1.3 % at v = 0.5, rising to 24.9 % at v = 2.5, the rest Type IV (Sec. 3, Tables 2–3). The integrated
  negative Eulerian energy scales exactly as v².
- **Barzegar, Buchert & Vigneron 2026**, arXiv:2602.16495 (preprint). Classification and errata of warp-drive papers.
  Corollary IV.37: asymptotically flat flat-slice drives violate the DEC, by the positive energy theorem. See also the
  ADM entry below.
- **Bolívar, Vasilev & Abellán 2026**, arXiv:2609.36211 (preprint). Sharp lower bound on the Lobo–Visser Eulerian
  negative energy of Natário drives, ∝ v²R⁴/Δ³. Eulerian energy only. Abstract read.
- **Bobrick & Martire 2021**, arXiv:2102.06824, CQG 38, 105009. Eulerian energy and momentum integrals; every warp drive
  is a shell of matter; a positive-energy subluminal class. Abstract read, the rest at grep level.

### ADM quantities and the Witten spinor
- **Schuster, Santiago & Visser 2023**, arXiv:2205.15950, GRG 55, 14. States that the Alcubierre and zero-expansion
  drives have identically zero ADM mass, and builds a zero-vorticity drive with ADM mass M (flow ~ √(2M/r)). ADM momentum
  not discussed.
- **Barzegar, Buchert & Vigneron 2026**, arXiv:2602.16495 (preprint). Theorem IV.19: flat-slice ("R-Warp") drives that
  are asymptotically flat have E_ADM = 0, P_ADM ≠ 0 in general, and p_ADM = 0 for Alcubierre. Theorem IV.20: with the
  DEC such a drive is Minkowski. No spinor argument.
- **Frauendiener, Nester & Szabados 2011**, arXiv:1105.5008, CQG 28, 185004. The 2-spinor Witten operator is the
  intrinsic Dirac operator plus ½χ_F t (Eq. 2.1), with χ_F = −tr K in these notes' convention (#76), so only tr K
  enters. That constant spinors solve the Witten equation on maximal, intrinsically flat slices follows from Eq. 2.1
  (conformally constant ones on maximal conformally flat slices). Sec. 1 only says the frame gauge condition "is
  expected to yield a constant spinor field" there; the explicit treatment (Secs. 3.1, 3.2, 4) is for intrinsically
  and extrinsically flat 3-space. Studies boundary conditions for nowhere-vanishing solutions. Nothing on tr K ≠ 0.
- **Frank & Loss 2022**, arXiv:2201.03610 (J. Eur. Math. Soc. 28, 305–331 (2026), doi:10.4171/jems/1475 (publisher page and Crossref; online 2024)). Zero modes of γ·(−i∇ − A)ψ = 0 on ℝ^d.
  They recall the standard argument (Sobolev, Hölder, diamagnetic inequality) that ψ ≢ 0 needs ‖A‖²_{L^d} ≥ S_d, and
  prove the sharp ‖A‖²_{L^d} ≥ d S_d/(d − 2), which is 3S₃ in three dimensions (Theorem 1). Remark 4 extends it to
  |γ·∇ψ| ≤ |A||ψ| with ψ ∈ L^{2d/(d−1)}. S₃ = 3(π/2)^{4/3} is the constant of mass_bounds.md item 5. Not about gravity.
  Earlier: Frank & Loss, arXiv:2012.13646 (magnetic-field version, abstract read).

### Lower bounds on E − |P| without the DEC, and the K ≠ 0 Kato inequality (#13)
Read for #13 on 2026-12-17 (full text of each, from arXiv). Nothing below is a claim that a result is new.
- **Shi & Tam 2004**, arXiv:math/0406559v3, "Some lower estimates of ADM mass and Brown–York mass" (published venue
  *(unverified)*). Time-symmetric only (Riemannian, scalar curvature R). Theorem 3.1: for a spin AF manifold with Sobolev
  constant Λ (their (3.1), for Δ on compactly supported f) and a = (∫(R₋/4)^{n/2})^{2/n} < Λ/2, the mass obeys
  m ≥ C(n)[(Λ − 2a)/(Λ + b − a) ∫R₊ − (Λ + 2b)/(Λ − 2a) ∫R₋] (b the same with R₊). Proof: harmonic spinor with |Ψ| → 1,
  the Witten identity (Corollary 2.3), the *plain* Kato inequality |∇Ψ| ≥ |∇|Ψ|| in (3.4), Young with a free ε, and the
  Sobolev inequality, ε chosen to cancel the (v − 1)^{2n/(n−2)} term. Does not contain: K ≠ 0, ADM momentum, E − |P|,
  a refined Kato inequality, or the value of C(n) in terms of the sharp Sobolev constant (C(n) is a dimensional constant).
- **Cecchini, Lesourd & Zeidler 2023**, arXiv:2307.05277v2 (17 Jul 2025), "Positive mass theorems for spin initial data
  sets with arbitrary ends and dominant energy shields". Initial data (M, g, k) with K = k ≠ 0, Witten's method with an
  extra timelike direction in the spinor bundle. Abstract: E ≥ |P| if the data contain a dominant-energy shield (μ − |J|
  bounded below by a positive constant on a subset), and, for an end with E < |P|, an R > 0 depending only on the end such
  that any data containing the end violate the hypotheses of Witten's proof in the R-neighborhood of the end. Lemma A.2
  (p. 18): for ∇^A = ∇ + A with |A| ∈ O(ρ^{δ−1}), δ < 0, no nonzero u ∈ H¹_δ has ∇^A u = 0, shown with plain Kato
  |∇|u|| ≤ |∇u| for the metric part. Does not contain: a norm of (|J| − μ)₊ that bounds E − |P| from below, an L^{3/2}
  or L³ hypothesis, or a refined Kato inequality for the non-metric connection with K.
- **Hafemann, Kontou & Procter 2026**, arXiv:2612.03733v1 [gr-qc] (2 Dec 2026), "Positive energy theorem with weakened
  energy conditions and applications in semiclassical gravity". The closest result found. n ≥ 3, K ≠ 0. Theorem 3.1:
  with ∫(ρ − |J|)f² ≥ −C₀‖f‖²_{L²_δ} − C₁‖df‖²_{L²_{δ−1}} for all f ∈ C_c^∞ (δ > 0), and either C₀ = 0 and λ_∇ = 0, or no
  nonzero ∇-parallel spinor asymptotic to a constant spinor, Γ̃ = (κ/2)(2C₀C_P² + C₁) max{C_K²/C_P², C_aff²} < 1 and
  κC₀‖1‖²_{L²_δ} ≤ (1 − Γ̃)λ̃_∇, then E − |P| ≥ 0 (positive if both inequalities are strict). The constants C_P ((2.28),
  from plain Kato for ∇̃), C_K ((2.29), ∇̃ against ∇ in L²), C_aff and λ_∇ ((2.30), Theorem B.1) are existence statements,
  not values. Lemma 3.4 moves the condition from f to |ψ| with plain Kato (3.11). Proposition 3.5: D: W^{1,2}_{−q} →
  L²_{−q−1} is an isomorphism under (3.12): D̃ is Fredholm of index 0 for 1 − n < s < 0 [Bartnik 1986], D = D̃ − ½(tr K)e⁰ is a
  compact perturbation because K decays faster than |x|⁻¹, so injectivity gives surjectivity. Theorem 3.2: the K = 0
  case, E ≥ 0 from an averaged condition on R̃. Does not contain: a lower bound on E − |P| when the condition fails, a
  condition in L^{3/2} on (|J| − μ)₊ or in L³ on K, a refined Kato inequality, the sharp Sobolev constant, or any example
  with a boosted slice. (HKP is also where the existence step of #13's lemma is taken from; I read Prop. 3.5 and did not
  re-derive the Fredholm statement.)
- **Feehan 2000**, arXiv:math/9903021v4, "A Kato–Yau inequality and decay estimate for eigenspinors" (published venue
  *(unverified)*). Lemma 3.1: for a Dirac bundle with a *unitary* connection ∇_A, a section with D_Aφ = 0 obeys
  |∇|φ||² ≤ ((m − 1)/m)|∇_Aφ|² on {φ ≠ 0}; the proof picks the frame e₁ along grad|φ| and uses |ρ(e)φ| = |φ|. In
  m = 3 this is the 3/2 of Lemma B. Lemma 3.2: the same for D_Aφ = µφ with the metric Friedrich connection. He cites
  Branson (Kato constants in Riemannian geometry, Math. Res. Lett. 7 (2000) 245) and Calderbank–Gauduchon–Herzlich
  (Refined Kato inequalities and conformal weights, J. Funct. Anal. 173 (2000) 214) for the optimal constants of
  injectively elliptic first-order operators *(both unverified: cited, not read)*. Does not contain: a non-unitary
  connection, i.e. any shift in the gradient of |φ| (the term that K introduces), or gravity.
- **K ≠ 0 refined Kato search (2026-12-17).** Searches for a Kato or refined Kato inequality, or an L^{3/2} or L³ estimate,
  for the hypersurface Dirac operator D̃ε = 0 with K ≠ 0 found HKP as the closest result and nothing that contains such an
  inequality. That is a statement about those searches and the four papers read, not about the literature.

### The conformal route to a lower bound on the mass with signed μ, and Witten spinors (#14)
Read for #14 on 2026-12-17 (arXiv text of each, `~/Source/negative-mass-i14-papers/`; abstract, introduction and theorem
statements, not the proofs, unless a line says more). Nothing below is a claim that a result is new.
- **Chen & Wang 2021**, arXiv:2102.07717v1, "The Yamabe flow on asymptotically flat manifolds" (published venue
  *(unverified)*). Intro, Theorems 1.1–1.4, Corollary 1.5, Proposition 3.2. After Theorem 1.4 they call it well known that
  m(g₀) ≥ m(g_∞) for R ≥ 0, "since a scalar flat AF metric minimizes the mass among scalar nonnegative metrics within its
  conformal class [SY79]", and that the difference is "a multiple of the integral of R_{g₀} against u_∞ with respect to
  the volume form of g₀", g_∞ = u_∞^{4/(n−2)} g₀. Corollary 1.5 / (1.6), for R ≥ 0, R ∈ L¹, τ > (n−2)/2:
  m(g₀) − m(g_∞) = (1/(2(n−1)ω_{n−1})) lim_t ∫R_{g(t)} dV_t, which is 1/(16π) for n = 3 if ω_{n−1} is the area of the unit
  sphere (their definition not located in the text), and then agrees with m(g) = m(ĝ) + ∫μu of #14 (μ = R/16π).
  Proposition 3.2 (they cite Cantor–Brill 1981 and Maxwell 2005, and Dilts–Maxwell 2018 for the W^{k,p} version; none
  read): for a C^{k+α}_{−τ} AF manifold, τ ∈ (0, n−2), the Yamabe constant (their (1.2): the infimum of
  4(n−1)/(n−2) ∫|∇v|² + R v² over ‖v‖²_{2n/(n−2)}) is positive iff the conformal class contains a scalar-flat AF metric
  φ^{4/(n−2)}g with φ − 1 ∈ C^{k+α}_{−τ}. That is the existence condition of #14 (Q > 0). Does not contain: R of both
  signs in the mass identity (the identity is stated for R ≥ 0), a bound M ≥ −∫R₋u, the smallness condition κ < 1 or any
  condition on ‖R₋‖_{3/2}, matter, or a numerical example.
- **Cheng & Zhu 2011**, arXiv:1109.2443v3, "Yamabe flow and ADM mass on asymptotically flat manifolds" (published venue
  *(unverified)*). Theorems 1.3–1.5. The Yamabe flow preserves asymptotic flatness (Thm 1.3). For R ≥ 0, R ∈ L¹: the mass
  is constant along the flow for n = 3, 4 (Thm 1.4), and non-increasing for τ > (n−2)/2 (Thm 1.5). Their mass is
  (1/4ω) lim ∮(∂ᵢgᵢⱼ − ∂ⱼgᵢᵢ)ν^j with ω the volume of the unit (n−1)-sphere, so 1/16π for n = 3. Does not contain: R of
  both signs, a lower bound on m in terms of R₋.
- **Han, Xiong & Zhang 2021**, arXiv:2106.13380v3, "Asymptotic behavior of solutions to the Yamabe equation with an
  asymptotically flat metric" (published venue *(unverified)*). Introduction and Theorem 1.1. For the *nonlinear* Yamabe
  equation −L_g u = n(n−2)u^{(n+2)/(n−2)} outside a compact set on an AF end and 3 ≤ n ≤ 24, a positive solution either
  is a|x|^{2−n} + O(|x|^{1−n}) or approaches a radial Fowler solution. Not the linear equation L_g u = 0 of #14. Does not
  contain: a mass identity or bound.
- **Ammann & Humbert 2008**, arXiv:math/0304043v3, "Positive mass theorem for the Yamabe problem on spin manifolds"
  (published venue *(unverified)*). Abstract and introduction. Compact spin, Yamabe-positive (M, g), locally conformally flat
  or n ∈ {3, 4, 5}: the constant term of the Green's function of the conformal Laplacian is positive unless (M, g) is
  conformal to the sphere; a Witten-type proof with no analysis on AF spaces. Does not contain: signed scalar curvature on
  an AF manifold, or any bound with R₋.
- **Degeratu & Stern 2013**, arXiv:1112.0194v2, "Witten spinors on nonspin manifolds". Abstract and introduction.
  Asymptotically constant harmonic spinors on complete AF nonspin manifolds with R ≥ 0, by excising a representative of
  the Poincaré dual of w₂. They write that they do not succeed in adapting Witten's proof that way. Not about R₋ or about
  obstructions to Witten spinors when R changes sign.
- **LeFloch 2026**, arXiv:2611.41867v1, "The positive mass theorem under integral decay and weak regularity". Abstract.
  Positive mass for H¹-tame three-dimensional AE metrics with scalar curvature non-negative in the sense of distributions.
  Cites Hitchin 1974 only for the conformal law of the Dirac operator in dimension three (its [16], line 1692 of the
  text). Does not contain: a negative part of R.
- **Dai 2026**, arXiv:2612.25842v1, "Negative energy, Dirac capacity, and singular harmonic spinors". Abstract and table of
  contents. ALE and ALF manifolds with R ≥ 0 and negative mass, from a spin structure at infinity that does not extend over
  the interior; a capacity form gives a lower bound on the mass. Not about AE ends with R₋ and not about the constant
  Witten spinor failing at κ ≥ 1. Its text has no occurrence of Hitchin or Berger and does not cite Bär 1996 (it cites
  Bär–Ballmann on boundary value problems).
- **Fang, Levitin & Vassiliev 2017**, arXiv:1605.08589v2, "Spectral analysis of the Dirac operator on a 3-sphere" (published
  venue *(unverified)*). Abstract, Section 6 and Appendix F as extracted (the text of one n = 2 formula is garbled). The
  eigenvalues of the standard S³ are ±(k + 3/2); for a left-invariant metric with semi-axes a₁, a₂, a₃ on SU(2) they give the
  four j = ½ eigenvalues in closed form ((6.8)–(6.11) as I read them: ν − Σ1/a_k and ν − 1/a₁ + 1/a₂ + 1/a₃ with its two cyclic
  partners, ν = (a₁²+a₂²+a₃²)/(2a₁a₂a₃)). I used them as the independent check B2 of `weight14_berger.py`. Does not contain:
  a statement of a harmonic spinor, a first zero crossing along the Berger family, or anything on asymptotically flat ends.
- **Weingart 2017**, arXiv:1707.06376v1, "About the Eta-Invariants of Berger Spheres" (published venue *(unverified)*).
  Abstract, Corollary 1.2 and the introduction. Generating function of the reduced η-invariants of the Dirac operator on the
  Berger spheres g^ρ = g + ργ⊗γ of S^{2n−1}. Says the spectrum of the untwisted Dirac operator is known explicitly for the Berger
  metrics, due to Hitchin (dimension 3) and Bär (general), and cites Habel for the η numerics. Does not contain: the
  spectrum itself, a zero mode, or the value of ρ at the first crossing.
- **Dowker 2023**, arXiv:2307.03100v2, "Note on a numerical equality regarding the eta invariant on Berger spheres"
  (published venue *(unverified)*). Abstract and introduction. Berger metric ds² = dθ² + sin²θ dφ² + l₃²(dψ + cos θ dφ)²
  on S³ with l₃² = 1 + ρ, ρ ≥ −1, so ρ = T² − 1 in the notation of `weight14_berger.py`. Gives the same generating function as
  Weingart, from [10] there. Does not contain: a zero mode, or the first crossing.
- None of the three papers above, and none of those read earlier for #14, states Theorem D (no decaying harmonic spinor on a
  scalar-flat AF metric, hence a Witten spinor under a positive Yamabe constant on AF), the T = 4 harmonic spinor of the Berger
  sphere, or the conformal blow-up of a harmonic spinor to an L² one on an AF end. That is a statement about the papers read.
  I make no claim about whether these are in print: the compact argument (Y > 0 gives no harmonic spinor) is Hitchin 1974 and
  Hijazi 1986 as I recall, and I did not read them.
- **Not read** (the publisher refused the download, HTTP 403, or the paper is behind a paywall); bibliographic records
  verified against Crossref on 2026-12-17 and INSPIRE where listed: Brill, Ann. Phys. 7, 466–483 (1959),
  doi:10.1016/0003-4916(59)90055-7 (INSPIRE too); Schoen & Yau, Commun. Math. Phys. 65, 45–76 (1979),
  doi:10.1007/BF01940959 (INSPIRE too); Schoen & Yau, Commun. Math. Phys. 79, 231–260 (1981), doi:10.1007/BF01942062;
  Witten, Commun. Math. Phys. 80, 381–402 (1981), doi:10.1007/BF01208277; Parker & Taubes, Commun. Math. Phys. 84, 223–238
  (1982), doi:10.1007/BF01208569 (pages from Crossref, #84); Bartnik, Commun. Pure Appl. Math. 39, 661–693
  (1986), doi:10.1002/cpa.3160390505; Schoen, J. Differential Geom. 20, 479–495 (1984), doi:10.4310/jdg/1214439291;
  Lee & Parker, Bull. Amer. Math. Soc. 17, 37–91 (1987), doi:10.1090/S0273-0979-1987-15514-5; Hijazi, Commun. Math. Phys. 104, 151–162 (1986), "A conformal lower bound for the smallest eigenvalue of the Dirac
  operator and killing spinors", doi:10.1007/BF01210797 (Crossref); Hitchin, Adv. Math. 14, 1–55
  (1974), doi:10.1016/0001-8708(74)90021-8 (the file I fetched was an HTML block page, not the paper); Bär, Geom. Funct. Anal. 6, 899–942 (1996), doi:10.1007/BF02246994. Cited by
  Chen & Wang and not verified by me: Cantor & Brill, Compositio Math. 43, 317–330 (1981); Maxwell, Commun. Math. Phys.
  253, 561–583 (2005); Dilts & Maxwell, Comm. Anal. Geom. 26, 1127–1168 (2018) *(all three unverified)*. I make no claim
  about what any of these contain beyond their titles.
- **Search (2026-12-17).** Six arXiv API queries (negative part of the scalar curvature with mass; positive mass with R not
  nonnegative and conformal; lower bound on ADM mass with negative scalar curvature and Yamabe; Yamabe with AF and mass;
  Witten spinor with conformally flat initial data; AF harmonic spinor L² kernel Dirac) returned the papers above and
  none containing M ≥ ∫μu or M ≥ −∫μ₋u for signed μ. That is a statement about those queries and the papers read, not
  about the literature. Li Ma, arXiv:2102.02399 (global Yamabe flow on AF manifolds) appeared in the results and was not read.

## Cosmology / observation
- Farnes 2018, A&A 620, A92; critique Socas-Navarro 2019, A&A 626, A5 (large-scale runaway).
- Trivedi & Loeb 2026, arXiv:2605.10976 — GW signatures of negative-mass binaries.
- ALPHA-g 2023: antihydrogen falls down, g_H̄ ≈ 0.75 ± 0.29 g; ALPHA-g, AEgIS, GBAR target 1%.

## Universe from collapse: ghost wormholes, phantom black universes, black bounces, black-hole interiors
Read 2026-11-27 for #211, from local copies of the arXiv texts. What was read of each paper, its version, and the
verification of every reference against INSPIRE and arXiv are in negative-mass-raw `I211-rpi5/README.md`. Per entry: the
claim in the paper's words; the mechanism, with the energy condition it violates and the matter; what the paper contains
(a solution, its formation, its stability); what it does not contain. "Abstract only" means the full text was not read.
The ranked list of claims that a computation here could test is [baby_universes.md](baby_universes.md). The ghost
wormhole's thresholds and exponents are in `critical_ghost.md` §1.2–1.3 and are not repeated; [GGS09a] and [TS13] are in
its reference list.

### The ghost wormhole's expanding branch
- **[SH02] Shinkai & Hayward 2002**, "Fate of the first traversible wormhole: black-hole collapse or inflationary
  expansion", PRD 66, 044005, arXiv:gr-qc/0205041 v2, doi:10.1103/PhysRevD.66.044005 (INSPIRE and arXiv checked). Read
  in full.
  - Claim: "The wormhole throat suffers a bifurcation of horizons and either explodes to form an inflationary universe
    or collapses to a black hole, if the total input energy is respectively negative or positive." "The inflationary
    case provides a mechanism for inflating, to macroscopic size, a Planck-sized wormhole formed in space-time foam." In
    Sec. III B: "This exponential expansion, combined with the horizon structure, indicates that the wormhole has
    exploded to an inflationary universe. The two trapping horizons become the cosmological horizons." In Sec. IV: "for
    one of the simplest classical exotic matter fields, wormholes can naturally inflate. The problem is only to stop the
    inflation proceeding indefinitely."
  - Mechanism: Einstein gravity with a massless ghost Klein–Gordon field, R_ab = 2∇ψ∇ψ − 2∇φ∇φ (Eq. 2.1), spherical
    symmetry, dual-null evolution that covers both universes. For null k, R_kk = −2(k·∇φ)² ≤ 0 from (2.1) (by hand): the
    NEC fails wherever the ghost varies along k. The paper's words: the Bondi energy-loss property that holds for NEC
    matter "is reversed for the ghost field".
  - Contains: evolution to x⁺ = 20 of the Ellis wormhole with Gaussian pulses in the ghost field or in a normal field.
    The sign of the initial Bondi energy E₀ decides black hole (E₀ > 0) or expansion (E₀ < 0), with the final structure
    "judged at x⁻ = 10 by the horizon structure". For the expanding case a fit r/a = 1 + b₄ exp(H(τ − b₅)) of the areal
    radius of the diagonal x⁺ = x⁻ against its proper time, with Ha = 1.56, 1.19, 1.13, 1.12 for pulse amplitudes
    10⁻¹…10⁻⁴ (Table I) and H ∼ 1.1/a (3.7). The horizon bifurcation (Figs 4–5). The paper assumes the static wormhole
    is linearly stable ("Accepting that the static wormhole is stable to linear perturbations [11, 12], we seem to have
    discovered a non-linear instability"); [GGS09a] found the linear mode.
  - Does not contain: the matter content of the "universe" (no ρ, p or w of the expanding region, no comparison with a
    de Sitter or Kantowski–Sachs solution); a run past x⁻ = 10; a mechanism or condition that ends the expansion; the
    energy bookkeeping of the expanding region. The data are asymptotically flat at both ends and the static massless
    wormhole has zero Bondi energy; that what "inflates" is the region round the throat is an inference from the setup,
    not a statement of the paper. The "throat" is the diagonal, which the paper says "loses its specific geometrical
    meaning" once perturbed (note 17). How a Planck-sized wormhole forms in foam is not treated.
  - Reproduced here (#39, `wormhole_evolution/README.md`): both fates and the sign rule of E₀, and the linear rate to
    3e-5. Its expansion probe saw no coordinate limit to t = 42 and H on the diagonal rising 0.75 → 2.9, not interpreted
    (#213).
- **[GGS09b] González, Guzmán & Sarbach 2009**, "Instability of wormholes supported by a ghost scalar field. II.
  Nonlinear evolution", CQG 26, 015011, arXiv:0806.1370 v2, doi:10.1088/0264-9381/26/1/015011 (INSPIRE and arXiv
  checked). Read: abstract, §I, §V–VII; §II–IV skimmed.
  - Claim: "In the expanding case, the wormholes seem to undergo an exponential expansion, at least during the run time
    of our simulations." "In the expanding case, we do not observe any apparent horizons and our simulations suggest
    that the wormhole expands forever."
  - Mechanism: the same ghost field in Cauchy form, throat radius b, the γ₁ family (opposite-sign ADM masses for γ₁ ≠
    0), two gauges (λ = 0, 1). The NEC fails as in [SH02].
  - Contains: for reflection-symmetric data the areal radius at x = 0 fits r(τ) = 1 + e^{(τ−p₁)/p₂}, p₂ → 0.85 as ε_c →
    0 "in good agreement with the prediction from perturbation theory" (Fig. 10, proper-time axis to 8). No apparent
    horizon in any expanding run. The scalar "does not seem to dissipate away but actually gains in strength near the
    point of reflection symmetry". The throat is slicing-dependent: in the λ = 1 gauge r shows two minima, "a pure gauge
    effect". The amplitude scan with the second collapse window is in `critical_ghost.md` §1.2.
  - Does not contain: the word "inflation" in its text (it appears only in the title of [SH02] in the reference list); a
    Hubble rate, an equation of state or any cosmological reading of the expansion; the energy of the expanding state; a
    run beyond the proper time of Fig. 10.

- **[Shi26] N. M. Shirokov 2026**, "Wormhole Dynamics: Nonlinear Collapse and Gravitational-Wave Emission", arXiv:2604.00071 (gr-qc;
  v1, 31 Mar 2026; read in full from the PDF, 2026-12-01, #507). The same author as Paper II's phantom boson stars.
  - 3D numerical relativity (GRTeclyn, CCZ4, moving-puncture gauge) of the massless-phantom Ellis–Bronnikov wormhole, D = 4 only.
  - The unperturbed run expands from truncation noise; a fit to the throat's departure gives λ ≈ 9.012/M.
  - The collapse run is forced by scaling the phantom stress-energy by S_support = 0.5 in the evolution's source terms (T_μν → 0.5 T_μν) and
    adding a quadrupolar field perturbation, so it starts from constraint-violating data and evolves a modified coupling. It forms a trapped
    surface (a proxy on 4 coordinate spheres, no elliptic horizon finder), and after horizon formation a "phantom bounce" grows at λ ≈ 0.1283/M.
  - Ψ4 is extracted at several radii; a 10³ M_⊙ source at 1 Mpc falls slightly below Advanced LIGO's design sensitivity.
  - Not in it: any threshold between the fates, a lifetime law or its slope, D > 4, the settled black-hole mass, the expansion's late law
    H(τ), or a convergence study of the rates. Paper V's results (type I law with slope 1/W in D = 4, 5, 6; settled mass; H = k/(τ_s − τ)) are
    not anticipated by it. Its λ ≈ 9.012/M is a fit to a nonlinear runaway in coordinate time, not the linear rate W (Wa = 1.182 at D = 4), and
    its 0.1283/M belongs to the modified (S_support = 0.5) system, so neither compares directly with Paper IV or V.

### Phantom black universes
- **[BF06] Bronnikov & Fabris 2006**, "Regular phantom black holes", PRL 96, 251101, arXiv:gr-qc/0511109 v1,
  doi:10.1103/PhysRevLett.96.251101 (INSPIRE and arXiv checked). Read in full, PDF and TeX.
  - Claim: "The Penrose diagram of a regular BH is Schwarzschild-like, but the singularity at r = 0 is replaced by a de
    Sitter infinity, which gives a hypothetic BH explorer a chance to survive. Such solutions also lead to the idea that
    our Universe could be created from a phantom-dominated collapse in another universe, with KS expansion and
    isotropization after crossing the horizon." In the body: "One may also speculate that our Universe could appear from
    collapse to a phantom BH in another, 'mother' universe and undergo isotropization (e.g., due to particle creation)
    soon after crossing the horizon."
  - Mechanism: a minimally coupled scalar with kinetic sign ε = −1 and a potential V(φ), static spherical metric ds² = A
    dt² − dρ²/A − r²dΩ². "Since it does not respect the usual energy conditions": Eq. (5), 2r″/r = −εφ′², gives r″ ≥ 0,
    so a minimal sphere is allowed, which ε = +1 forbids (no-go A). Eq. (9)–(14) is the inverse-problem example r = √(ρ²
    + b²), φ = √2 arctan(ρ/b), two constants c and ρ₀. It is asymptotically flat at ρ → +∞ iff 2bc = −πρ₀, m = ρ₀/3. For
    m > 0 it is a regular black hole with a de Sitter far end beyond the horizon. The paper says every model of its
    classes needs "a potential with at least two zero-slope points".
  - Contains: a classification of 16 classes of regular static solutions of a phantom scalar; the explicit family; the
    claim that de Sitter is a global attractor of isotropic phantom cosmologies with V bounded above (Faraoni), with
    "Very probably this conclusion extends to KS cosmologies after isotropization". The universe-from-collapse idea is a
    stated speculation.
  - Does not contain: a collapse or any dynamics, so no formation; a perturbation or stability analysis (its
    introduction says that "in a classical setting, a massless phantom field even shows a more stable behavior than its
    usual counterpart [12, 13]", and [12, 13] are the works [SH02] cites for linear stability of the massless wormhole,
    where [GGS09a] later found a growing mode); isotropization, which is named as possible "due to particle creation"
    and not computed.
  - Printed equations, from #212 (`black_universe/README.md` §1): (8) prints A′(h) = (ρ₀ − h)/r²(h), while (7), B′ ≡
    (A/r²)′ = 2(ρ₀ − h)/r⁴ with A(h) = 0, gives A′(h) = 2(ρ₀ − h)/r²(h). Checked here by hand from the printed (7); #212
    S3 confirms it to 40 digits. The printed (8) halves the surface gravity κ = |A′(h)|/2. #212 also finds the closed
    forms (9)–(14) satisfy (3)–(6) with residual 0 (S1, S2, *checked symbolically*).
- **[BMD07] Bronnikov, Dehnen & Melnikov 2007** (author order corrected 2026-11-27 against arXiv gr-qc/0611022 and Crossref), "Regular black holes and black universes", GRG 39, 973,
  arXiv:gr-qc/0611022 v2, doi:10.1007/s10714-007-0430-6 (INSPIRE and arXiv checked). Read: abstract, §1, concluding
  paragraphs.
  - Claim: "It also looks possible that our Universe has originated from phantom-dominated collapse in another universe
    and underwent isotropization after crossing the horizon." "We are thus facing one more mechanism of universes
    multiplication, in addition to the well-known mechanism existing in the chaotic inflation scenario."
  - Mechanism: static distributions of phantom matter in scalar-tensor gravity and k-essence, with "necessary conditions
    for the existence of black-universe solutions". The NEC fails as in [BF06].
  - Contains: a comparison of types of regular static black holes; the name "black universes" for those with an
    expanding Kantowski–Sachs region beyond the horizon. Does not contain: formation, stability or the isotropization
    computed.
- **[BKZ12] Bronnikov, Konoplya & Zhidenko 2012**, "Instabilities of wormholes and regular black holes supported by a
  phantom scalar field", PRD 86, 024028, arXiv:1205.2224 v3, doi:10.1103/PhysRevD.86.024028 (INSPIRE and arXiv checked).
  Read: abstract, §I–II, §V C, §VI; printed (36)–(41) from the TeX; §III (axial formalism) and the quasinormal-mode
  computation not read.
  - Claim: "we have shown that all configurations under study are unstable under spherically symmetric perturbations,
    except for a special class of black universes where the event horizon coincides with the minimum of the area
    function." Conclusion 2: black universes "are shown to be stable only in the special case where the horizon
    coincides with the minimum of the area function R(r) (the parameters: c = −1, b = 3πm/2) and unstable for c ≠ −1."
    On approaching c = −1: "we do not observe a decrease in the growth rate as expected ... This can be an indication
    that the only parameter for which a black universe can be stable is c = −1."
  - Mechanism: the [BF06] family with a phantom scalar, linearized about the static solution: general axial
    perturbations and the monopole polar mode, a Schrödinger problem whose potential has an infinite wall at a throat,
    regularized numerically, plus time-domain integration.
  - Contains: M-AdS wormholes unstable (regularized potentials, Figs 1–2); black universes unstable except c = −1, by
    potentials and time-domain runs at several c; axial modes stable in the static region; axial quasinormal frequencies
    at c = −1 (Table I).
  - Does not contain: nonlinear evolution (listed as open: "a full nonlinear analysis of perturbations in all relevant
    cases"); formation; polar ℓ ≥ 1; a count of growing modes or any growth rate (no rates are given); the
    Kantowski–Sachs region.
  - #212 result (`black_universe/README.md`, *numerical evidence*): the verdict agrees at all 20 members tested.
    Nineteen members (c = −10…−0.01) have exactly one growing radial mode, with rates 0.09…1.17 per b; c = −1 has none.
    The "class" is one member of a one-parameter family, and the rate tends to κ = 2/π per b as c → −1, not to zero.
  - Printed equations, from #212 (§2): the derived wave equation differs from the printed (36)–(38) and agrees with
    (40), (41). Printed (36): time-derivative coefficient e^{−2μ₂−2ν} (= 1 for e^{2ν} = A, e^{2μ₂} = A⁻¹; the paper's
    definitions give 1/A², by hand here) and δφ′ coefficient ν′ − 2μ₃′ + μ₂′ (derived: ν′ − μ₂′ + 2μ₃′ = A′/A + 2R′/R).
    Printed (37): first term ε(e^{2μ₃} − V)φ′²/μ₃′² (derived: ε(V − e^{−2μ₃})φ′²/μ₃′²) and V_φ term −2φ′V_φ/μ₃′
    (derived: +2φ′V_φ/μ₃′). Printed (38): δφ = Ψe^{μ₃} (derived: Ψ/R). Only the first row was rechecked here; the others
    are #212's sympy results.
- **[BBS12] Bolokhov, Bronnikov & Skvortsova 2012**, "Magnetic black universes and wormholes with a phantom scalar", CQG
  29, 245006, arXiv:1208.4619 v1, doi:10.1088/0264-9381/29/24/245006 (INSPIRE and arXiv checked). Read: abstract,
  opening of §1, the stability paragraph of the conclusions; the rest by search.
  - Claim: "The black universe models make possible a cosmological scenario where a phantom-dominated gravitational
    collapse in some 'mother' universe creates our Universe whose expansion begins from a horizon, and the next stages
    are isotropization and de Sitter inflationary expansion."
  - Mechanism: a phantom scalar with a potential plus a magnetic field. Contains: explicit globally regular solutions
    with 0–4 horizons. Does not contain: formation or a stability computation. It says that "Most of the known
    scalar-vacuum wormhole and black-universe solutions proved to be unstable under radial perturbations ... and it is
    of interest to find out whether or not they can be stabilized by electric or magnetic fields", left for later.
- **[BCK18] Blázquez-Salcedo, Chew & Kunz 2018**, "Scalar and axial quasinormal modes of massive static phantom wormholes",
  PRD 98, 044035, arXiv:1806.03282, doi:10.1103/PhysRevD.98.044035 (INSPIRE and arXiv checked). Read: the TeX source, §V
  (radial, scalar and axial results) and its figures' data (the EPS files).
  - Claim: "scalar, axial and radial perturbations of massive static spherically symmetric wormholes supported by a phantom
    scalar field", quasinormal modes by direct integration and WKB. The unstable radial mode at M = 0 has ω_I = −1.182 in
    its convention, i.e. W = 1.182 per r0 (#212: 1.18197); the scalar and axial modes are damped.
  - Contains: figures only, no tables. From the EPS data at M = 0 (r0 = 1; read from the plotted points, three digits): the
    scalar branches ω_R = 0.684 (ℓ = 0), 1.573 (ℓ = 1), 2.547 (ℓ = 2), and ω_I(ℓ = 1) = 0.530 (their sign convention, damped).
    #218 reproduces the ℓ = 1 value as the quasinormal mode of the *test*-scalar potential 2/R² + 1/R⁴: 1.572708 − 0.529701i.
    Does not contain: polar gravitational perturbations.
- **[ABCKY23] Azad, Blázquez-Salcedo, Chew, Kunz & Yeom 2023**, "Polar modes and isospectrality of Ellis–Bronnikov wormholes",
  PRD 107, 084024, arXiv:2212.12601, doi:10.1103/PhysRevD.107.084024 (INSPIRE and arXiv checked). Read: the TeX source and the
  PDF text of the arXiv version of 27 Dec 2022 (equation numbers below are that version's), all sections and Table 1.
  - Claim: "For massless wormholes the perturbations decouple, and we obtain two identical master equations for the scalar
    and gravitational modes, which moreover agree with the master equation for the axial modes. Consequently there is
    isospectrality with threefold degenerate modes." For C = 0, ℓ ≥ 2: Z″ + (ω² − V)Z = 0, V = ℓ(ℓ+1)/(r² + r0²) − 3r0²/(r² + r0²)²
    ((52), (53)). Table 1, row M/r0 = 0: ω r0 = 1.74 − 0.305i, 2.95 − 0.410i, 4.08 − 0.449i for ℓ = 2, 3, 4.
  - Contains: the polar system in Regge–Wheeler gauge for C ≠ 0 and C = 0, ℓ ≥ 2 numerically; ℓ = 1 and ℓ = 0 by a scalar
    equation, (69) and (72), with no numbers. Does not contain: a count of growing polar modes, members with a potential
    (black universes, M-AdS), or any value for ℓ = 1.
  - #218 (`black_universe/polar.md`, *checked symbolically* and *numerical evidence*): the derived ℓ ≥ 2 system reproduces (44)–(46) and
    the master equation (52), (53), and Table 1's M = 0 row (1.737692 − 0.305138i, 2.952415 − 0.409984i, 4.076253 − 0.449105i).
    Three disagreements with the printed text, reported and not corrected (polar.md Sec. 5): (47) has the sign of its
    (ℓ+2)(ℓ−1)K term opposite to the derivation; (69) has the sign of its 2/R² term opposite to the test scalar's, and
    neither is the derived ℓ = 1 equation (the gauge-invariant scalar obeys V = 1/R⁴, the Darboux partner of V at L = 2);
    the statement that ℓ = 1 "corresponds to the scalar branch" of [BCK18] holds, in their wording, only for the backreacted
    potential 1/R⁴, not for the test field's 2/R² + 1/R⁴.

### Black bounces
- **[SV19] Simpson & Visser 2019**, "Black-bounce to traversable wormhole", JCAP 02 (2019) 042, arXiv:1812.07114 v3,
  doi:10.1088/1475-7516/2019/02/042 (INSPIRE and arXiv checked). Read: abstract, §1, §2 text on the bounce, §5 opening
  and closing, §8 opening, §9.
  - Claim: the metric ds² = −(1 − 2m/√(r² + a²))dt² + dr²/(1 − 2m/√(r² + a²)) + (r² + a²)dΩ² "neatly interpolates
    between the standard Schwarzschild black hole and the Morris–Thorne traversable wormhole; at intermediate stages
    passing through a black-bounce (into a future incarnation of the universe), an extremal null-bounce ... and a
    traversable wormhole." In §9 the singularity "is converted into a spacelike hypersurface representing a 'bounce'
    into a future incarnation of the universe".
  - Mechanism: a metric ansatz, with no matter model. From the Einstein equations (§5) the stress-energy "clearly
    violates all the classical energy conditions": the NEC fails everywhere except on horizons. The region beyond the
    bounce is "a separate copy of our own universe", not a de Sitter region.
  - Contains: Carter–Penrose diagrams, curvature, the stress-energy and energy conditions, surface gravity, ISCO and
    photon sphere, Regge–Wheeler potentials for spin 0 and 1 test fields on the fixed background. Does not contain: a
    matter source, formation by collapse, stability of the geometry under coupled perturbations.
- **[LRSSV21] Lobo, Rodrigues, Silva, Simpson & Visser 2021**, "Novel black-bounce spacetimes: wormholes, regularity,
  energy conditions, and causal structure", PRD 103, 084052, arXiv:2009.12057 v3, doi:10.1103/PhysRevD.103.084052
  (INSPIRE and arXiv checked). Abstract only. Claim: "specific regular black holes where the 'area radius' always
  remains non-zero, thereby leading to a 'throat' that is either timelike ..., spacelike (corresponding to a 'bounce'
  into a future universe), or null". It analyzes regularity, energy conditions and causal structure of metrics from a
  mass function. The abstract names no matter source, formation by collapse or stability analysis; the text was not read
  beyond a search for stability, which finds only a citation of [BKZ12].
- **[BW22] Bronnikov & Walia 2022**, "Field sources for Simpson–Visser spacetimes", PRD 105, 044039, arXiv:2112.13198
  v1, doi:10.1103/PhysRevD.105.044039 (INSPIRE checked; the arXiv page prints "Phys. Rev. D 15", an apparent typo).
  Read: abstract, §I, the NEC statement, concluding remarks.
  - Claim: "any static, spherically symmetric SV metric can be obtained as an exact solution to the Einstein field
    equations sourced by a combination of a minimally coupled phantom scalar field with a nonzero potential V(φ) and a
    magnetic field in the framework of nonlinear electrodynamics". "SV-like geometries cannot be sourced by a scalar
    field or NED taken separately."
  - Mechanism and condition: "The NEC is necessarily violated in a neighborhood of any wormhole throat or any black
    bounce"; with r = √(x² + a²), r″/r = a²/r⁴ > 0, so the NEC fails in the whole space-time except on horizons. The
    phantom scalar carries the violation.
  - Contains: V(φ) and L(F) for the Schwarzschild-like and Reissner–Nordström-like cases; Carter–Penrose diagrams. Says
    of stability: "Another issue of importance is the stability of SV space-times, which problem cannot be formulated
    until we know their precise dynamic context", and the same geometry may have different stability with different
    sources. Does not contain: stability, formation, perturbations.
- **[PPS25] Pal, Pal & Sarkar 2025**, "Dynamical interiors of black-bounce spacetimes", JCAP 01 (2025) 069,
  arXiv:2410.17150 v1, doi:10.1088/1475-7516/2025/01/069 (INSPIRE checked; the arXiv page has no journal reference).
  Read: abstract, §I, conclusions.
  - Claim: a regular FLRW-like interior "can not be matched smoothly with the exterior black-bounce spacetime through a
    timelike hypersurface, as there always exists a thin shell of non-zero energy-momentum tensor at the matching
    hypersurface". For an initially collapsing interior the numerical solution "crosses the regular transition surface
    at l = 0 ... and goes to a separate copy of our universe".
  - Contains: Israel–Darmois matching, a surface energy density and pressure, an evolution equation for the interior
    scale factor, and the formation of an event horizon inside the cloud. Does not contain: a matter model. "In our
    analysis we have not used any detail of the dynamics of the gravitational theory under consideration", and the
    condition on the surface stress is "in a sense, arbitrary", so the bounce behavior may not hold for other
    conditions.
- **[CK21] Chakrabarti & Kar 2021**, "A wormhole geometry from gravitational collapse", PRD 104, 024071,
  arXiv:2106.14761 v1, doi:10.1103/PhysRevD.104.024071 (INSPIRE checked; the arXiv page gives the DOI only). Read:
  abstract, conclusion, passages on the energy conditions.
  - Claim: "gravitational collapse of a NEC (Null Energy Condition) violating spherically symmetric fluid distribution
    can avoid the formation of a zero proper volume singularity and eventually lead to a Lorentzian wormhole geometry".
    Conclusion: "a time-dependent wormhole geometry can arise in gravitational collapse, provided the collapsing fluid
    violates the relevant energy conditions."
  - Mechanism: a time-dependent metric conformal to the static Simpson–Visser form, with an imperfect fluid read off
    from the Einstein tensor ("So far we have not used any theory of gravity as such"). Does not contain: a matter model
    or field equations that produce the fluid, stability, or an evolution from regular data.

### Prior work on the horizon sector of the black universes (#260)
Read 2026-11-27 for #260, from local copies of the arXiv texts, against four statements of this project: S1 (the horizon
coefficient c₂ of the c = −1 member is a free number of regular Cauchy data, #248), S2 (so the member has a growing
direction of rate κ, against the "stable" verdict), S3 (a non-extremal Killing horizon at an extremum of the areal
radius makes c₂ gauge invariant, #261) and S4 (the closed form `Y = R e^{κx}` of the growing mode, #262). Verdicts and
the comparison of boundary conditions are in `black_universe/horizon_literature.md`; the queries (with hit counts), the
screening of 424 full texts, the depth of each reading and the verification of each reference are in negative-mass-raw
`I260-mac`. Per entry: the text that bears on S1–S4, with its section or equation; what the paper contains; what it does
not. Entries above this subsection ([BF06], [BKZ12], [BBS12], [SV19], [LRSSV21], [BW22]) are not changed; additions to
them are listed first. The papers' full texts are not committed (third-party content); `I260-mac/papers/downloads.tsv`
has each url and sha256.

**Additions to existing entries** (re-read in full for [BF06], [BKZ12]; passages for the others).
- [BF06], read on every page. After Eq. (14): "the throat ρ = 0 is located in the R region if c > −1 , i.e., if 3πm < 2b
  , at the horizon if 3πm = 2b and in the T region beyond it if 3πm > 2b". For ρ₀ = 0: "at c = −1 they merge into a
  double horizon". Item (C), p. 2: the no-hair theorem holds for ε = −1, V ≤ 0 "and r′ > 0 at and outside the event
  horizon. It will be seen below that there exist BH solutions where the condition r′ > 0 is violated." Eq. (8) prints
  `A′(h) = (ρ₀ − h)/r²(h)`; with Eq. (7), `B′ = 2(ρ₀ − ρ)/r⁴`, A(h) = 0 gives twice that (as #212). No erratum or
  related record on INSPIRE (queries `q16`, `q17`); no later paper of 424 repeats Eq. (8).
- [BKZ12], read on every page (reference list excluded). Gauge, §IV, Eq. (35): "Then we can use the gauge freedom and
  fix" `δψ = δμ₃ ≡ 0 ⟹ δR(r, t) = 0`. Horizon condition, §V.A: "The quasinormal boundary conditions for black hole
  perturbations imply pure incoming waves at the horizon and pure outgoing waves at spatial infinity." (Eq. 43, Ψ ∝
  e^{±iωr*}.) §V.C: "Black universes with c ≤ −1, or equivalently 3πm ≥ 2b, have no throat in the static region", so no
  regularization at c = −1; "As we have shown, black universes at c = −1 (b = 3πm/2) are stable against polar monopole
  perturbations"; "From Fig. 5 one can see that for c = −1 the effective potential has a negative gap, however,
  time-domain integration proves that in this case the black universe is stable." The method is cited, not described
  (§V.B, for the wormholes: "we have used the time-domain integration method proposed by Gundlach et al. [35]"); the
  initial data of the c = −1 run are not given. Fig. 5 caption: "The potentials vanish at the horizon." §V.A: "For
  nonzero scalar potentials V (φ), analytical expressions for static perturbations are unknown." Conclusion 2 as quoted
  above. Not in the paper: a growth rate, a count of modes, the region beyond the horizon, the nonlinear problem.
- [LRSSV21] §IV.A: "If a = 2m, the (maximally extended) spacetime has only extremal horizons, so we have a one-way
  wormhole geometry with an extremal null throat". Its introduction restates [BKZ12]'s verdict as motivation ("except
  for a special class of black universes where the event horizon coincides with the minimum of the area function"); no
  stability computation.
- [BW22]: for 2M = a "the minimum of r coincides with a single horizon" (the "one-way wormhole"); no stability analysis
  (as in the entry above).

**The black universes: stability and its gauge**
- **[BFZ11] Bronnikov, Fabris & Zhidenko 2011**, "On the stability of scalar-vacuum space-times", EPJC 71, 1791,
  arXiv:1109.6576 v2, doi:10.1140/epjc/s10052-011-1791-2 (INSPIRE and arXiv checked). Read: abstract, §1, §2.4–2.6,
  conclusions; the rest by patterns.
  - Claim, §2.5: "The gauge δβ = 0 (the same as δr = 0) is suitable for describing the perturbations at any points
    except those where r′ = 0: these are throats and other critical points of r(u)." "putting δr = 0, we forbid
    perturbations of the throat radius, while there is no physical reason for that". §2.6: "with nonzero δr on the
    throat. So it is necessary to pass on to another gauge"; Eq. (50): δr is finite in the gauge δφ = 0 if φ′ ≠ 0.
  - Contains: the S-deformation regularization of a throat's potential and the instability of the V ≡ 0 solutions. Does
    not contain: a horizon at a critical point of r, free Cauchy data, or the black universes' c = −1 member. Bears on
    S1 (nonzero δr at a critical point of r is admissible) as a statement for throats.
- **[Bro18] Bronnikov 2018**, "Scalar fields as sources for wormholes and regular black holes", Particles 1, 56,
  arXiv:1802.00098 v2, doi:10.3390/particles1010005 (INSPIRE and arXiv checked). Read: §2.2, §4.1–4.3, Fig. 5; the rest
  by patterns.
  - §4.1, after Eq. (70): "The gauge δβ = 0 is convenient for calculations but looks doubtful when applied to
    configurations with throats." "we suppose that the throat radius is not subject to perturbations, whereas its
    changes are in general admissible". Eqs. (64)–(68): δφ = ψe^{−η}, η′ = β′ + h′/2h, U with (V − e^{−2β}) and
    +2φ′V_φ/β′ (the signs of #212's derivation, not of [BKZ12]'s printed (36)–(38)).
  - §4.3: "the perturbation δφ should remain finite in the whole space and also vanish at infinities or horizons". Fig.
    5 caption: "Only one of the models under study is stable (the time-domain plot is asymptotically constant), it is
    the model where the throat coincides with the event horizon." §2.2: "if a minimum of r coincides with a horizon,
    then the same reasoning shows that NEC violation is necessary on either side in its neighborhood".
  - Contains: a review of the above; no new computation of the c = −1 member. Bears on S2 (restates the verdict and the
    horizon requirement on δφ).
- **[BBS20] Bronnikov, Bolokhov & Skvortsova 2020**, "Hybrid metric-Palatini gravity: black holes, wormholes,
  singularities and instabilities", Grav. Cosmol. 26, 212, arXiv:2006.00559 v1, doi:10.1134/S0202289320030044 (INSPIRE
  and arXiv checked). Read: abstract, §5.2–5.3, §6.
  - §5.3, item 2(i): "among the black-universe solutions there is a stable subset, in which the horizon coincides with
    the sphere of minimum radius", with [BKZ12] as the reference. §5.2: at a horizon "we have no reason to require there
    anything more than finiteness of δφ". §6: "a conformally mapped black universe with a horizon at the minimum
    radius".
  - Contains: stability results of conformally mapped solutions by mapping [BKZ12]'s boundary conditions. Does not
    contain: a new computation at c = −1. Bears on S2 (restatement) and on the list of solutions with the minimum of r
    on a horizon.
- **[Bro19] Bronnikov 2019**, "Spherically symmetric black holes and wormholes in hybrid metric-Palatini gravity", Grav.
  Cosmol. 25, 331, arXiv:1908.02012 v2, doi:10.1134/S0202289319040030 (INSPIRE and arXiv checked). Read: abstract, §3.5.
  §3.5: "if we adopt for the horizons the same boundary condition δψ = 0 as is used at infinity (which looks
  reasonable)". Bears on the horizon condition of the school.
- **[BBS21] Bronnikov, Bolokhov & Skvortsova 2021**, "Spherically symmetric space-times in generalized hybrid
  metric-Palatini gravity", Grav. Cosmol. 27, 358, arXiv:2109.01794 v1, doi:10.1134/S0202289321040046 (INSPIRE and arXiv
  checked). Read: abstract, Figs. 4 and 6.
  - Fig. 4 caption (Example 2): "At m≈ 0.212, the horizon occurs at x = 0 and coincides with the minimum of r(x)."; Fig.
    6 (Example 3): m ≈ 0.141. Einstein-frame solutions with a phantom scalar and a potential; whether the horizon is
    simple is not stated in the captions. No stability analysis there.
- **[BD11] Bronnikov & Donskoy 2011**, "Black universes with trapped ghosts", Grav. Cosmol. 17, 176, arXiv:1110.6030 v1,
  doi:10.1134/S0202289311020083 (INSPIRE and arXiv checked). Read: §2 passage. "In the intermediate case where a minimum
  of r(u) coincides with a horizon (A = 0), the condition r′′ > 0 holds in its vicinity". Solutions only; no
  perturbations.
- Other follow-ups from the same group, read by abstract and patterns (G): [BBS12] 1208.4619 (no c = −1 stability
  statement beyond the entry above), 0910.4930 (Bronnikov & Donskoy, brane-world black universes; no perturbations),
  1503.02956 (Bronnikov & Korolyov; the gauge remark "The gauge δβ = 0 is technically the simplest one, but causes
  certain problems when applied to wormholes and other configurations with throats"), 1705.05906 (Bronnikov & Korolyov,
  long throats).
- **Restatements of [BKZ12]'s verdict, no new computation** (each read at the passage): [ES13] Eiroa & Sendra 2013,
  "Regular phantom black hole gravitational lensing", PRD 88, 103007, arXiv:1308.5959 v2, doi:10.1103/PhysRevD.88.103007
  (§6: "when the horizon coincides with the throat, since it was shown in Ref. [21] that the solution is stable");
  [BFR20] Bronnikov, Fabris & Rodrigues 2020, "Instability of some k-essence spacetimes", IJMPD 29, 2050016,
  arXiv:1908.09126 v1, doi:10.1142/S0218271820500169; [KMP23] Karakasis, Mavromatos & Papantonopoulos 2023, "Regular
  compact objects with scalar hair", PRD 108, 024001, arXiv:2305.00058 v3, doi:10.1103/PhysRevD.108.024001; [Sim23]
  Simpson 2023, "Excising Curvature Singularities from General Relativity", arXiv:2304.07383 v1 (INSPIRE lists
  doi:10.26686/wgtn.22338298, no journal); [FDV23] Fabris, Daouda & Velten 2023, "Spherically Symmetric Configurations
  in Unimodular Gravity", Universe 9, 515, arXiv:2310.19037 v1, doi:10.3390/universe9120515 (§VI: "the solutions are
  unstable, except for the regular solution in the very special case the minimum of the areal function coincides with
  the horizon"); [GOPV25] González, Olivares, Papantonopoulos & Vásquez 2026, "Observational tests of regular black
  holes with scalar hair and their stability", PRD 113, 124076, arXiv:2510.18647 v2, doi:10.1103/dd4m-zs39; [BGPV26]
  Bécar, González, Papantonopoulos & Vásquez 2026, "Anomalous decay rate and greybody factors for regular black holes
  with scalar hair", PRD 113, 104020, arXiv:2602.16972 v2, doi:10.1103/gksh-s6pn; [GOPV26] González, Olivares,
  Papantonopoulos & Vásquez 2026, "Timelike geodesics of regular black holes with scalar hair", EPJ Plus 141, 1227,
  arXiv:2604.20661 v2, doi:10.1140/epjp/s13360-026-08428-4 (all INSPIRE and arXiv checked). [BGPV26] and [GOPV26] use
  test fields and geodesics on the family, with the horizon at the throat at the critical scalar charge; [BGPV26]: "This
  occurs precisely when the event horizon coincides with the minimum of the areal radius". With [Bro18] and [BBS20], 11
  papers. None examines `Y ≠ 0` on the horizon.

**Simpson–Visser black bounces and other horizons on a throat**
- **[BIK26] Bronnikov, Ibadov & Kunz 2026**, "Instabilities of Simpson–Visser black bounces sourced by a phantom scalar
  and nonlinear electrodynamics", arXiv:2611.08322 v1 (5 Nov 2026; INSPIRE record 3225530 has no journal reference)
  (INSPIRE and arXiv checked). Read: abstract, §I, §II.C, §III, §V.D, §VI.
  - Claim, abstract: all space-times under study are unstable "(the extremal case a = 2M is not analyzed separately)";
    "the leading unstable black-hole and wormhole modes approach the same limiting growth rate" M·0.10121 as a/(2M) → 1
    from either side. §II.C: "at a = 2M we obtain a regular extremal black hole with a horizon at minimum radius". §V.D:
    "This does not establish the regularity of the perturbations at the extremal horizon, which requires a separate
    analysis." §VI: "the regularity of perturbations at the degenerate horizon of the extremal configuration a = 2M
    remains to be established".
  - Gauge, §III.A: "The gauge δβ = 0 is attainable only for perturbations with δβ = 0 at the throat, whereas the gauge
    δψ = 0 is always attainable. This is the source of all subtleties discussed below."
  - Contains: the radial spectrum of the whole Simpson–Visser family except a = 2M, the rate of the Ellis limit
    (1.18197). Does not contain: a horizon at the minimum with κ ≠ 0, the horizon sector, c₂, an exact mode. Bears on S1
    (gauge), S3 (a = 2M is extremal, κ = 0; the lemma excludes it) and on S2 by contrast (the limit of the rate is not
    κ).
- **[FLV24] Franzin, Liberati & Vellucci 2024**, "From regular black holes to horizonless objects: quasi-normal modes,
  instabilities and spectroscopy", JCAP 01 (2024) 020, arXiv:2310.11990 v2, doi:10.1088/1475-7516/2024/01/020 (INSPIRE
  and arXiv checked). Read: abstract, §III, §V. Gravitational and test-field QNMs of Bardeen-like and Simpson–Visser
  black-hole mimickers with a phantom + magnetic source, up to the one-way wormhole with an "extremal null throat" at ℓ
  = 2M; no radial (monopole) sector; the Aretakis instability is mentioned as conjectured for the extremal case. Bears
  on S3 only as the extremal contrast.
- **[RJLR25] Róis, Junior, Lobo & Rodrigues 2025**, "Horizons, throats and bounces in hybrid metric-Palatini gravity
  with a non-zero potential", JCAP 07 (2025) 078, arXiv:2504.07861 v2, doi:10.1088/1475-7516/2025/07/078 (INSPIRE and
  arXiv checked). Read: abstract, §III.C, §V.C, §VI.
  - §V.C: "The former type of solutions emerges when exactly one horizon exists – either an EH or an extremal EH – and
    it is also a throat (xT = xH ), corresponding to an extremal null throat." "occurs when the minimum of R(x)
    coincides with the outermost horizon (among several), whether it is an EH or an extremal EH". §VI: "guiding future
    research into the stability properties of these solutions".
  - Contains: charged phantom-sector solutions with the minimum of R on a horizon, with Penrose diagrams. Does not
    contain: a perturbation analysis; per solution, whether the horizon is simple. Bears on the list of solutions in
    S3's scope.
- Read at the passage (G): 2409.12101 (Alencar, Nilton, Rodrigues & Silva, arXiv v2 25 Aug 2025; INSPIRE's title is
  garbled by MathML, journal not read; §VI: "the WH’s throat coincides with the event horizon, and, with this, we have a
  black throat"), 2603.05543 (Alencar, Crispim, Sáez-Chillón Gómez & Silva, Phys. Dark Univ. 53, 102427 (2026); §II.C:
  "the root of A(x) at x = 0 is degenerate (extremal horizon)"), 2609.14199 (Alencar, Bronnikov, Crispim, Sáez-Chillón
  Gómez & Silva 2026, arXiv v2 16 Sep 2026, no journal reference on INSPIRE; §II.C: "There can be an intermediate case
  where the minimum of r(x) coincides with a horizon"), 2201.01650 (Franzin, Liberati, Mazza, Dey & Chakraborty, PRD
  105, 124051 (2022); rotating Simpson–Visser, null throat on an extremal horizon, test scalar). All solution-level or
  test-field.
- **[XCY25] Xu, Chew & Yeom 2025**, "Dynamics of Bronnikov–Ellis wormhole with double-null simulation", JCAP 08 (2025)
  012, arXiv:2503.07610 v1, doi:10.1088/1475-7516/2025/08/012 (INSPIRE and arXiv checked). Read: abstract, §III.B.1,
  §IV. Nonlinear double-null evolution of the Ellis wormhole; a pulse "splits the throat into two distinct apparent
  horizons" (§III.B.1). Wormhole, no Killing horizon at the throat. Context for the nonlinear fate; not for S1–S4.

**Horizon instabilities (S3's contrast): κ = 0, test fields, inner horizons**
- **[Are11a] Aretakis 2011**, "Stability and Instability of Extreme Reissner–Nordström Black Hole Spacetimes for Linear
  Scalar Perturbations I", CMP 307, 17, arXiv:1110.2007 v1, doi:10.1007/s00220-011-1254-5; **[Are11b]** "… II", Ann.
  Henri Poincaré 12, 1491, arXiv:1110.2009 v1, doi:10.1007/s00023-011-0110-7 (INSPIRE and arXiv checked). Read: abstract
  and §1 of I; II by abstract and patterns. Abstract of I: "The fundamental new aspect of this problem is the degeneracy
  of the redshift on H+." §1.1.1: "a black hole is called extreme if the surface gravity vanishes on H+". Linear scalar
  field on extreme RN; non-decay and blow-up of transversal derivatives. Does not contain: non-extremal horizons, the
  metric perturbation.
- **[Are15] Aretakis**, "Horizon Instability of Extremal Black Holes", Adv. Theor. Math. Phys. 19, 507 (2015),
  arXiv:1206.6598 v2, doi:10.4310/ATMP.2015.v19.n3.a1 (INSPIRE and arXiv checked). Read: abstract, §1, §2.1. Abstract:
  "in stark contrast with the subextremal case for which decay is known for all derivatives along the event horizon".
  Assumption A2, Eq. (2): ∇_V V = 0 on H⁺; "The condition (2) captures the extremality of H+." The instability is
  "completely determined by local properties of extremal horizons".
- **[LMRT13] Lucietti, Murata, Reall & Tanahashi 2013**, "On the horizon instability of an extreme Reissner–Nordström
  black hole", JHEP 03 (2013) 035, arXiv:1212.2557 v2, doi:10.1007/JHEP03(2013)035 (INSPIRE and arXiv checked). Read:
  abstract, §1, contents. Abstract: the instability occurs for a massive scalar and for "coupled linearized
  gravitational and electromagnetic perturbations"; "instabilities are present for initial perturbations supported
  outside the horizon, e.g. an ingoing wavepacket". Extreme RN only. Does not contain: a non-extremal horizon, an area
  extremum.
- **[MRT13] Murata, Reall & Tanahashi 2013**, "What happens at the horizon(s) of an extreme black hole?", CQG 30,
  235007, arXiv:1307.6800 v1, doi:10.1088/0264-9381/30/23/235007 (INSPIRE and arXiv checked). Read: abstract, §1.
  Abstract: "generically the endpoint of the instability is a non-extreme RN solution". §1: "So, for a non-extreme black
  hole, outgoing radiation at the horizon decays. However, for an extreme black hole, κ = 0 so the horizon redshift
  effect is absent: outgoing radiation at the horizon does not decay."
- Read at the abstract and the patterns (G or short S): Angelopoulos, Aretakis & Gajic 1809.10037 (PRL 121, 131102
  (2018)) and 1802.05692 (CQG 35, 155007 (2018); data through the bifurcation sphere of sub-extremal RN, polynomial
  tails); Casals, Gralla & Zimmerman 1606.08505 (PRD 94, 064003 (2016), extremal Kerr); Gralla, Ravishankar & Zimmerman
  1911.11164 (JHEP 05 (2020) 094, extremal BTZ); Katagiri & Kimura 2112.09832 (PRD 105, 2022; "general static and
  spherically symmetric extremal black hole spacetimes", areal radius as the coordinate); Porfyriadis, Rosen &
  Tsaraktsidis 2512.23629 (JHEP 06 (2026) 068); Agrawal, Charalambous, Donnay, Liberati & Neri 2604.15260 (JHEP 11
  (2026) 104); Solodukhin 2610.11664 (arXiv v3, 17 Nov 2026; extremal mimickers, "Aretakis-like modes arise in a local
  analysis of the throat, they do not lead to a physical instability of the mimicker"). All have κ = 0 (or
  near-extremal) and a test field.
- **[CDLPV18] Carballo-Rubio, Di Filippo, Liberati, Pacilio & Visser 2018**, "On the viability of regular black holes",
  JHEP 07 (2018) 023, arXiv:1805.02675 v1, doi:10.1007/JHEP07(2018)023 (INSPIRE and arXiv checked). Read: §3. §3, after
  Eq. (3.6): "the mass parameter in the region A grows exponentially, on a timescale determined by the surface gravity
  of the inner horizon". An inner-horizon growth at the surface-gravity rate with generic data (ingoing tails and an
  outgoing flux), in the mass function; a different mechanism from S3.

**Gauge fixing of a horizon, minimal sections, trapping horizons (S3)**
- **[HW13] Hollands & Wald 2013**, "Stability of Black Holes and Black Branes", CMP 321, 629, arXiv:1201.0463 v4,
  doi:10.1007/s00220-012-1638-1 (INSPIRE and arXiv checked). Read: §2.1.
  - §2.1: "the linearized Raychaudhuri equation implies that, to first order in λ, the expansion must be constant along
    the horizon. Thus, the perturbed expansion δϑ must vanish on the horizon at all times"; "We now wish to argue that
    this condition can always be imposed."; with `K = κ[u∂_u − r∂_r]` (Eq. 9), "if λ1 = 0, we would have ϑ(1) = 0, i.e.
    B1 would be a MOTS lying outside the black hole, which is impossible", so "We now show that λ1 is strictly positive,
    λ1 > 0" and "we can uniquely solve the equation C(f ) = j for any smooth j". Lemma 1 is for "a stationary black hole
    spacetime satisfying the vacuum Einstein equations". "For another argument leading to the same conclusion in the
    more general context of “non-evolving horizons”, see Prop. 3 of [26]" ([Mars12]).
  - Contains: the gauge condition δϑ|_B = 0 and its proof for vacuum stationary black holes. Does not contain: matter
    with a potential, a horizon whose section is minimal, a growth rate of δr. Bears on S3 (with [Mars12]).
- **[Mars12] Mars 2012**, "Stability of MOTS in totally geodesic null horizons", CQG 29, 145019, arXiv:1205.1724 v1,
  doi:10.1088/0264-9381/29/14/145019 (INSPIRE and arXiv checked). Read: abstract, §1, Props. 2–3, Cor. 3, Thm. 1.
  - Abstract: "We link these stability properties with the surface gravity of the horizon and/or to the existence of
    minimal sections." Eq. (11): `L ψ = −Δψ + 2 s_ℓ(∇ψ) + ψ(2 div s_ℓ − ½κ_ℓθ_k + ½⟨k, tr N⟩)`; Killing horizons have N
    = 0 ("This definition includes all Killing horizons"). §1: "non-evolving horizons with non-zero and constant surface
    gravity are marginally stable if and only if they admit a section with vanishing total null expansion". Thm. 1: "If
    H admits a minimal section (i.e. a section S0 with vanishing mean curvature vector H|S0 = 0), then H is marginally
    stable."
  - Contains: the stability operator of a section of a Killing horizon and its vanishing on minimal sections, with the
    Einstein tensor in Eq. (13). Does not contain: perturbations of the spacetime, δr, a scalar source, a growth rate.
    Bears on S3.
- **[Hay09] Hayward 2009**, "Wormhole dynamics in spherical symmetry", PRD 79, 124001, arXiv:0903.5438 v1,
  doi:10.1103/PhysRevD.79.124001 (INSPIRE and arXiv checked). Read: abstract, §I, §IV. §I: "a Morris-Thorne wormhole
  throat is a double trapping horizon, which will generally bifurcate under a dynamic perturbation, such as someone
  crossing it". §IV: "In static cases, a wormhole mouth as defined above must be a double trapping horizon". Timelike
  throats; no growth rate. Also read: [Hay99] (entry above, patterns), Hayward 2002 gr-qc/0203051 and Hayward & Koyama
  2004 gr-qc/0406080 (patterns), 2104.08935, 2104.11134, 2601.05902 (patterns; no statement on S1–S4).
- Physical-process first law, read at the passage: Mishra, Chakraborty, Ghosh & Sarkar 1709.08925 (JHEP 09 (2018) 034:
  "The event horizon exhibits a teleological property and one has to impose future boundary conditions to ensure the
  stability under perturbation"), Visser & Yan 2403.07140 (JHEP 10 (2024) 029, Eq. (1.19): dδθ_v/dv = −8πG δT_vv),
  Hollands, Wald & Zhang 2402.00818 (PRD 110, 024070 (2024)). The Raychaudhuri statements agree with [HW13]; none treats
  an area extremum.

*Search limits (#260).* INSPIRE citers of [BKZ12], [BF06], [BMD07], [SV19], [Are15], [LMRT13], [MRT13] (262, 453, 197,
543, 245, 121, 105 records) downloaded whole; 15 other INSPIRE queries; 13 arXiv API queries; 8 WebSearch queries in
extended mode (`I260-mac/queries/`). 424 full texts searched with the 13 patterns of `I260-mac/screen_patterns.txt`; 59
of them read at the depth stated per entry; 52 citers of [BKZ12] without an arXiv id not read. A statement worded unlike
every pattern would be missed. AI-directed text: none (27 pattern matches, all author names, "do not report", or
disclosures of AI use).

### Other proposals of a new universe inside a black hole
- **[FMM89] Frolov, Markov & Mukhanov 1989**, "Through a black hole into a new universe?", PLB 216, 272,
  doi:10.1016/0370-2693(89)91114-3, and **[FMM90]** "Black holes as possible sources of closed and semiclosed worlds",
  PRD 41, 383, doi:10.1103/PhysRevD.41.383. No arXiv text. Bibliographic data checked on INSPIRE; the publisher pages
  answered HTTP 403, so only the INSPIRE abstracts were read.
  - Claim ([FMM90] abstract): "instead of the singularity the closed world can be formed inside the black hole". "After
    passing the deflation stage the closed world in the black-hole interior may begin to inflate and give rise to a new
    macroscopic universe." "The described model may be considered as an example of the creation of a closed or
    semiclosed world 'in the laboratory.'"
  - Mechanism (abstracts): "on the assumption that some limiting curvature exists", "the Schwarzschild metric inside the
    black hole can be attached to the de Sitter one at some spacelike junction surface which may represent a short
    transition layer", with Israel's thin-shell method. The abstracts name no matter model or energy condition. [EB01]
    says of [FMM89] and a 1992 paper of Morgan's that the matching was "postulated without any constructive realization
    (but based on the limiting curvature conjecture)".
  - Not determinable from the abstracts: formation from collapse, stability, the shell's energy conditions. Full text
    not read.
  - Reach (#224): INSPIRE gives IC/88/91 and KEK scan 2000-33-351; the KEK server rejected plain requests, the ICTP and CERN
    addresses tried failed, OSTI has the abstract only. A Schwarzschild interior glued to the expanding de Sitter wedge at
    r = r₀ needs a shell with p_x < 0 for every r₀, r_s and H (`baby_universes_junction.md` §7, *checked symbolically*, and
    rederived by the coordinator); whether [FMM90] state this is not known.
- **[Smo92] Smolin 1992**, "Did the universe evolve?", CQG 9, 173–192 (INSPIRE; [Smo06] prints 173–191),
  doi:10.1088/0264-9381/9/1/016, and **[Smo06]**, "The status of cosmological natural selection", arXiv:hep-th/0612185
  v1 (preprint, no journal reference). Read [Smo06] §1–3 in full and the INSPIRE abstract of [Smo92].
  - Claim ([Smo92] abstract): "all final singularities 'bounce' or tunnel to initial singularities of new universes at
    which point the dimensionless parameters of the standard models of particle physics and cosmology undergo small
    random changes". [Smo06], hypothesis I: "Black hole singularities bounce and evolve to initial states of expanding
    universes". The "master prediction": "almost no change in the parameters of the standard model from the present
    values will increase the numbers of black holes produced."
  - Mechanism: none stated. The bounce is cited to Wheeler and, as "theoretical evidence", to Bojowald's 2005 Living
    Reviews article (ref. 14; [Smo06] does not print its title). No matter, no energy condition, no solution. The
    hypothesis is about an ensemble of universes and its falsifiable consequences, listed in [Smo06] §3 (a neutron-star
    mass limit, single-parameter inflation, little early star formation).
  - Does not contain: any geometry of the bounce, its formation or its stability. [Smo06] §4, a reply to Vilenkin, was
    not read.
- **[EB01] Easson & Brandenberger 2001**, "Universe generation from black hole interiors", JHEP 06 (2001) 024,
  arXiv:hep-th/0103019 v1, doi:10.1088/1126-6708/2001/06/024 (INSPIRE and arXiv checked). Read: abstract, §I, start of
  §II.
  - Claim: "scenarios in which the universe is born from the interior of a black hole may not posses [sic] many of the
    problems of the Standard Big-Bang (SBB) model", the horizon, flatness and structure problems, "not necessarily
    requiring a long period of cosmological inflation". "Our conclusions are completely independent of the details of
    general models."
  - Mechanism: a Schwarzschild–de Sitter matching (Fig. 1), motivated by limiting curvature; the paper reviews the
    realizations it knows. The argument for horizon and homogeneity is that the forward light cone of a horizon point
    covers the radial direction of the de Sitter universe and that a particle may travel "about 180°" round the black
    hole. No energy condition is discussed (searched). Does not contain: a specific solution, formation, stability.
- **[BHR21] Brandenberger, Heisenberg & Robnik 2021**, "Through a black hole into a new universe", IJMPD 30, 2142001,
  arXiv:2105.07166 v1, doi:10.1142/S0218271821420013 (INSPIRE and arXiv checked). Read in full (an essay).
  - Claim: "an S-Brane which arises in the inside of the black hole horizon when the Weyl curvature reaches the string
    scale induces a continuous transition between the inside of the black hole and the beginning of a new universe."
  - Mechanism: a spacelike brane with "positive tension but vanishing energy density. This object violates the usual
    energy conditions". Israel matching of the Schwarzschild interior to a homogeneous anisotropic cosmology. "Making
    use of the equations of General Relativity coupled to matter obeying the usual energy conditions is not possible".
    Late-time isotropy needs "matter which acts for some time as an effective cosmological constant", which "is very
    difficult to obtain" from string theory in effective field theory.
  - Does not contain: a collapse that forms the brane ("We assume that there is no matter present to the past of the
    S-brane"), stability, details (deferred to arXiv:2103.02842, not read).
  - Junction check (#224, `baby_universes_junction.md`): (4)–(5) are the Israel conditions of the Schwarzschild interior and a Kantowski–Sachs cosmology with √g read as √(−f(r₀)); the printed right-hand side S is twice the one that the action (1) gives at κ = 1. Positive tension is needed for ḃ/b > 0 at every r₀ < r_s and for the volume at r₀ < 3r_s/4; the brane violates the NEC and WEC for σ > 0.
- **[Pop10] Popławski 2010**, "Radial motion into an Einstein–Rosen bridge", PLB 687, 110, arXiv:0902.1994 v3,
  doi:10.1016/j.physletb.2010.03.029, and **[Pop16] Popławski 2016**, "Universe in a black hole in Einstein–Cartan
  gravity", ApJ 832, 96, arXiv:1410.3881 v2, doi:10.3847/0004-637X/832/2/96 (INSPIRE and arXiv checked). Read:
  abstracts, introductions, closing paragraphs.
  - Claim ([Pop10]): "observed astrophysical black holes may be Einstein-Rosen bridges, each with a new universe inside
    that formed simultaneously with the black hole. Accordingly, our own Universe may be the interior of a black hole
    existing inside another universe." [Pop16]: "The collapsing matter in a black hole should therefore bounce at a
    finite density and then expand into a new region of space on the other side of the event horizon, which may be
    regarded as a nonsingular, closed universe."
  - Mechanism: [Pop16] spin–torsion coupling "generates gravitational repulsion at extremely high densities in fermionic
    matter, approximated as a spin fluid", plus particle production for a finite inflation. It does not name an energy
    condition. [Pop10] notes that the Einstein–Rosen bridge metric needs a source that "violates the energy conditions
    at the throat".
  - Does not contain: a collapse computation ([Pop16]: "The formation of trapped surfaces and wormhole throats ... could
    be explored numerically in the ECSK theory"; the merging of throats is conjectured), stability of the bounce.
- **[Hay99] Hayward 1999**, "Dynamic wormholes", IJMPD 8, 373, arXiv:gr-qc/9805019 v3, doi:10.1142/S0218271899000286
  (INSPIRE and arXiv checked). Read: abstract, first section. The framework [SH02] tests: "the null energy condition is
  violated everywhere on a generic wormhole horizon"; "if a wormhole's negative-energy source fails, it may collapse
  into a black hole. Conversely, irradiating a black-hole horizon with negative energy could convert it into a wormhole
  horizon." No universe claim.
- **[Hay06] Hayward 2006**, "Formation and evaporation of regular black holes" (arXiv title "non-singular"), PRL 96,
  031103, arXiv:gr-qc/0506126 v2, doi:10.1103/PhysRevLett.96.031103 (INSPIRE and arXiv checked). Read: abstract,
  introduction. Gives regular space-times that "describe the formation of a (locally defined) black hole from an initial
  vacuum region, its quiescence as a static region, and its subsequent evaporation". The static region "behaving as a
  cosmological constant at small radius", with a regular centre; infalling positive-energy flux in collapse and
  negative-energy flux in evaporation. A formation model of a regular black hole, with no new-universe claim and no
  throat.
- **[MSOF23] Masó-Ferrando, Sanchis-Gual, Font & Olmo 2023**, "Birth of baby universes from gravitational collapse in a
  modified-gravity scenario", JCAP 06 (2023) 028, arXiv:2304.12018 v2, doi:10.1088/1475-7516/2023/06/028 (INSPIRE and
  arXiv checked). Read: abstract, §4 results, §5 conclusions.
  - Claim: in the Palatini f(R) = R + ξR² frame, collapsing boson stars show "the formation of a finite-size,
    exponentially-expanding baby universe connected with the outer (parent) universe via a minimal area surface (a
    throat or umbilical cord)", "at all times hidden inside a horizon". In the Einstein frame "the endpoint is a
    nonrotating black hole surrounded by a quasi-stationary cloud".
  - Mechanism: a complex canonical scalar in a metric-affine theory, mapped to an Einstein-frame problem; the baby
    universe is read in the f(R)-frame metric. The paper names no energy condition in the passages read.
  - Contains: a numerical relativity evolution (BSSN, unstable boson-star branch): horizon at t ≈ 80, throat at t ≈
    84.6, apparent horizon at t ≈ 87; the expansion is "exponential and superluminal" for t ∈ [84.6, 91.8]. Does not
    contain: a run past t = 91.8 ("the region between the center and the maximal sphere becomes unreachable", from the
    slicing); a stable throat (it expects the throat to close as the scalar cloud is absorbed); the baby universe's
    matter content.
- **[BCHM25] Bueno, Cano, Hennigar & Murcia 2025**, "Dynamical formation of regular black holes", PRL 134, 181401,
  arXiv:2412.02742 v2, doi:10.1103/PhysRevLett.134.181401 (INSPIRE and arXiv checked). Read: abstract and passages on
  the new universe.
  - Claim: in a theory with "an infinite tower of higher-derivative corrections", "the shell bounces into a new universe
    through a white hole explosion"; the thin dust shell collapse is solved analytically and is "singularity-free,
    geodesically complete".
  - Mechanism: higher-curvature gravity with second-order equations on spherical metrics, whose terms give the bounce;
    the matter is a thin dust shell. No energy condition was read. Contains: "stable time evolution within spherical
    symmetry" of the theory, the shell collapse, horizons above a critical mass. Does not contain: a scalar or phantom
    source, or the stability of the inner horizon ("can also be studied in the spherically symmetric sector", left for
    later).

### Named, not read
- Farhi, Guth & Guven, "Is it possible to create a universe in the laboratory by quantum tunneling?", NPB 339, 417
  (1990), doi:10.1016/0550-3213(90)90357-J. Oshita & Yokoyama, "Creation of an inflationary universe out of a black
  hole", PLB 785, 197 (2018), arXiv:1601.03929. Chakrabarty, Abdujabbarov, Malafarina & Bambi, "A toy model for a baby
  universe inside a black hole", EPJC 80, 373 (2020), arXiv:1909.07129. Dymnikova, "Universes inside a black hole with
  the de Sitter interior", Universe 5, 111 (2019). Named in [BHR21]'s reference [3]. The INSPIRE records match; the
  texts and abstracts were not read.
- Titles only (INSPIRE citers of [SV19]): Lobo et al., "Dynamic thin-shell black-bounce traversable wormholes", PRD
  2020, arXiv:2003.09419; Franzin et al., arXiv:2201.01650, 2207.08864 and 2310.11990 (perturbations and stability of
  regular black holes and wormholes, rotating and not); Bueno et al. as above. [FMM89] and [FMM90] full texts. [BHR21]'s
  companion arXiv:2103.02842.

*Search limits.* The papers beyond the issue's list came from [BHR21]'s reference [3] and from INSPIRE citer lists of
[BF06] and [SV19] (`refersto:recid:` queries on stability, collapse, formation and dynamics in the title; raw
`inspire_citer_searches.txt`). No other search was made. Papers that cite [SH02] were covered by #50
(`critical_ghost.md` §6). AI-directed text: none found.

### The first law and the Smarr-type relation of #301 against Bardeen–Carter–Hawking and Iyer–Wald (#312)
Read 2026-12-24 for #312. Code [first_law_lit.py](black_universe/first_law_lit.py), output of record
[first_law_lit_output.txt](black_universe/first_law_lit_output.txt); the sources, queries and logs are in negative-mass-raw
`I312-negative-mass-sprite2` (the PDFs and sources are third-party content and are not committed). Equations below are quoted
from the source text (TeX or PDF text layer) in the form the source prints them, with the number printed in the PDF.
References were checked against the INSPIRE and arXiv API records (raw `queries/`); [DLXC25]'s arXiv record prints "2005" in its
journal reference for volume 85, INSPIRE gives 2025. Status words as in AGENTS.md. No sentence here says a result of the
project is new. Text in a source addressed to an AI
agent: none found (Q5, Sec. 5).

#### 1. Design (written before any run of record; saved to ~/out312/DESIGN.md at the same time)

State when written (2026-12-24): the sources of Sec. 2 are downloaded and the TeX of Iyer–Wald and Wald is read (equations are
quoted from it in Sec. 4, checked by script). No symbolic computation of Sec. 1.2 has been run. Machine: a Fly sprite, at most
4 processes, `nice -n 10`, one thread each, `PYTHONDONTWRITEBYTECODE=1`, `~/venv/bin/python` (sympy, mpmath, numpy).

**1.1 Literature part**

**Sources and depth.** Read in full from the arXiv TeX source (v1 is the only version of each): Iyer & Wald, PRD 50 (1994)
846, gr-qc/9403028; Wald, PRD 48 (1993) R3427, gr-qc/9307038. Bardeen, Carter & Hawking, CMP 31 (1973) 161: the only copies on
the permitted sites are Project Euclid and the publisher, and both answered a bot challenge (Euclid) or HTTP 503 (Springer) on
one try each. No attempt to get past a challenge is made. If BCH is not read, its entry says so, its equations are not quoted
as BCH's, and any statement of BCH's law is recorded as *second-hand* from the paper that makes it (Wald's review
gr-qc/9912119; Behiel, arXiv:2603.25171, which names BCH's Eqs. (32)–(34)), with *(unverified)* for BCH itself.
Smarr-type relations with scalar hair or a phantom field: INSPIRE queries (all recorded with their hit counts in the raw
folder `queries/`), then abstract and the Smarr/first-law section of the closest papers, depth stated per entry.

**Pass rules (each can fail).**
- Q1. Every equation or sentence quoted in the entries is a substring (whitespace-normalized) of the stored source text
  (`first_law_lit.py quotes`, exit 1 on a miss). Control: `--mutate=quote_alter` changes one character of one quote and must exit 1.
- Q2. Equation numbers are those printed in the source. For the two arXiv papers they are computed from the TeX (standard
  `article` numbering, one number per `equation` and per `eqnarray` line without `\nonumber`); a number the TeX does not fix is
  not given. Planted check: the number computed for IW's `\label{firstlaw}` equation (their (1law)) is compared with the number
  the paper's own text uses, if the text prints one; otherwise the numbers are marked *computed from TeX*.
- Q3. For each source the note states, in a table, the normalization of κ, of M (or E), of G, and of A against #301's
  (κ = A′(ρ_h)/2 for ∂_t with A → 1; M the Misner–Sharp mass at infinity; G = 1; δA_S = 8π r_S c₁). Each cell is *match*,
  *mismatch* or *not stated*, with the quote that fixes it.
- Q4. "Contains / does not contain" is stated for: static, spherical, minimally coupled scalar with potential V(φ);
  phantom sign of the kinetic term (ε = −1); a throat (R′ = 0 at or off the horizon); a Smarr-type relation with an explicit
  coordinate ρ_h. A statement is made only from text read, with the equation or section.
- Q5. Text in a source addressed to an AI agent is quoted, not acted on: both TeX files and every abstract are scanned for
  `ignore|instruction|language model|assistant|AI ` and the matches listed.

**1.2 Symbolic part:** is #303's Φ the reduced δQ_ξ − ξ·Θ(δg, δφ)?

**Theory and variables.** Action S = (1/16π) ∫ √−g [R − ε (∇φ)² − 2V(φ)] d⁴x, ε = −1, G = 1. Metric
ds² = −2 e^{−F} dV dU + r² dΩ², fields r, F, φ functions of (V, U). Perturbation δg_VU = e^{−F} δF, δg_θθ = 2 r δr,
δg_φφ = 2 r δr sin²θ, and δφ; no other component. ξ = κ (V ∂_V − U ∂_U) with δξ = 0, the fixed Killing field of the member
(Iyer–Wald's setting). The Iyer–Wald objects are taken from the source in 4D and evaluated on this ansatz, not from a
reduced Lagrangian: Θ^d = (1/16π) g^{de} g^{fh} (∇_f δg_{eh} − ∇_e δg_{fh}) (IW eq. (thgr), Θ_{abc} = ε_{dabc} Θ^d) plus the
scalar part Θ^d_φ = −(ε/8π) ∇^d φ δφ (derived by S1, not assumed); Q_{ab} = −(1/16π) ε_{abcd} ∇^c ξ^d (IW (Qegrav)). The
orientation of IW is (t, r, θ, φ) positive. With V = e^{κ(t+r*)}, U = −e^{−κ(t−r*)} one has dV∧dU = 2κ² V U dt∧dr*, negative
outside, so ε_{VUθφ} = −√−g. The sphere integral of the 2-form W = δQ_ξ − ξ·Θ is 4π f with f = W_{θφ}/sin θ (it depends on
(V, U) only; d W = 0 reads f_V = f_U = 0). Φ is #303's: Φ = r (V F_V − 1) δr + r (V δr_V + U δr_U) + ε r² V φ_V δφ + r V r_V δF.

**Prediction written before the runs.** 4π f = −κ Φ, as an identity in the first jets of (δr, δF, δφ) modulo the background
relations, with no multiple that depends on the point. Reason (by hand): at V = U = 0, ξ = 0 so ∫δQ = κ δA/8π and
Φ(S) = −r_S δr(S) = −δA/8π; at infinity ∫(δQ − ξ·Θ) = δM_ADM and #259 has δM_ADM = −κΘ. If f contains δF_V, δF_U, δφ_V or
δφ_U with a coefficient that does not vanish, the identity fails as stated and the note says what f − λΦ is.

**Checks.** Each is sympy unless it says numbers; each prints `[pass]`/`[FAIL]`; the script exits 1 on a FAIL.

| id | what | pass rule |
|---|---|---|
| S0 | Einstein and scalar equations of the action on the ansatz (G_ab computed from the metric, no reduced equations) equal the project's three evolution equations and both constraints (`linear_derive.py` header, Pi form with V0, V1) | every residual reduces to exactly 0 |
| S1 | off-shell: δ(√−g 𝓛) − ∂_a(√−g Θ^a) has no derivative of δr, δF, δφ left (it is E_r δr + E_F δF + E_φ δφ), with Θ the sum of the gravity and scalar parts above; E_φ equals the project's φ equation times a constant | coefficients of all derivative jets are exactly 0 |
| S2 | on shell, for ξ^V, ξ^U arbitrary functions of (V, U): J = Θ(φ, L_ξ φ) − ξ·𝓛 equals dQ, i.e. J_{Vθφ} = ∂_V q, J_{Uθφ} = ∂_U q with Q_{θφ} = q sin θ | exactly 0 after the field equations |
| S3 | conservation: f_V = f_U = 0 for every solution of the linearized equations (linearized S0 equations: three evolution, two constraints; background relations r_ΠΠ, F_ΠΠ, φ_ΠΠ from the evolution equations and F_Π from the constraint) | exactly 0 |
| S4 | the identification: f + (κ/4π) Φ reduced to exactly 0 as a polynomial in the first jets, same relations | exactly 0; the multiplier is found by solving, and must come out −κ/(4π) |
| S5 | pure gauge: f of L_η(member) with η^V(V), η^U(U) arbitrary (δg = L_η g computed by sympy, not the project's formula) | exactly 0, and Φ of the same perturbation exactly 0 |
| S6 | static relation: for ds² = −A dt² + dρ²/A + R² dΩ², the (θθ) equation gives V R² = 1 − ½ (A (R²)′)′ (computed from G_θθ); on shell 𝓛 = V/8π; IW's J = −ξ·𝓛 for L_ξφ = 0 integrated between the horizon and infinity gives M = κ r_S² − ∫ V R² dρ, which with the telescoped integral is κ r_S² + ρ_h = 3M | exactly 0 (sympy, generic A, R with A(ρ_h) = 0, A′(ρ_h) = 2κ, A − 1 → −2M/ρ) |
| P1 | planted, exact, vacuum: Schwarzschild mass variation in the Kruskal chart at fixed (V, U), (V, U) → r(V,U; M′) implicit, ξ = κ(V∂_V − U∂_U), κ = 1/4M; known answer 4π f = δM_ADM and 4π f = −κΦ, with Φ(S) = −r_S δr_S | 14 points (exterior, both interiors, near the bifurcation sphere), mpmath 50 digits: \|4π f − δM\| ≤ 1e-35 |
| P2 | planted, the project's exact mass mode r = √L R, F = A + 1/L − 1 at c = −1 (#259, #269; `c1_off_s.mode_jets`, read-only import): known answer 4π f = κ c₁ = 1/π per unit δL | 40 points of 4 slices w ≠ 0, \|4π f − 1/π\| ≤ 1e-8 (the bar of #303's K1 is 1e-9); only if the jets f needs are available (δF and δφ derivatives by 4th-order differences, step 1e-3, otherwise the check is not run and the report says so) |

**Mutations**, each with the checks it must fire; the fired set is computed once each in the run of record and compared
with these declarations (a difference is reported, not fixed).

| name | change | must fire |
|---|---|---|
| m_eps | ε → −ε in the stress tensor of S0 | S0, S1 |
| m_pot | potential term of S0 with factor 1 instead of 2 | S0 |
| m_thphi | sign of Θ_φ | S1, S3, S4, S5, P2 |
| m_thgr | the −∇_e δg_{fh} term of Θ dropped | S1, S3, S4, S5, P1, P2 |
| m_noxth | ξ·Θ dropped from W | S3, S4, S5, P1, P2 |
| m_q2 | Q × 2 | S2, S3, S4, S5, P1, P2 |
| m_or | ε_{VUθφ} = +√−g | S4, P1, P2 |
| m_dxi | P1 with ξ normalized to unit norm at infinity of the perturbed solution (δξ ≠ 0) | P1 |
| m_alpha | Φ with α = r V F_V (the −r dropped) | S4 |
| m_gam | sign of the δφ term of Φ | S4 |
| m_noN | Φ with r (V δr_V + U δr_U) → r s (δr_V − δr_U) | S4 |
| m_S6 | M = κ r_S² + ∫ V R² dρ in S6 | S6 |
| quote_alter | one character of one quote changed | Q1 |

**Planted truth and controls.** P1 and P2 are cases with a known answer put through the same f as the symbolic S4. A control
that fires on real data (S3 or S4 failing on the member) stops the work until the cause is known; no pass rule is loosened.
What is shared: S0 to S6 and P1 use no repository code; P2 uses #303's `mode_jets` and the Kruskal chart of
`horizon_sector.py` (read-only), so it shares their chart and the exact mode with #303's K1. The identification does not
depend on any solver data, so it is a statement about jets: it holds on every solution of the linearized equations or on
none. **Not claimed:** that Φ is δQ − ξ·Θ for another choice of Θ or Q (Iyer–Wald's ambiguities, their (ambigtheta), (Q2)) —
the note states which choice is made — and anything about a nonlinear theory.

**Changes after the design** (all before the runs of record; none moves a pass rule written above).
- Checks added: S4a (the identity with only the Killing relations, no field equation), S6 split into S6a to S6c with S6n (the
  closed forms of #212 at c = −1, −1.5, −0.3, mpmath), S6d (the dependence of the potential on c), S7 (the scalar's share of the
  surface term at infinity), D1 (the formula printed by Ding et al. against their own T, S, M, mpmath), Q5 (the AI-text scan).
  S6n's bars (1e-30, 1e-14, 1e-12) were set from the size of the neglected tail at the upper limit 1e8 (O(1e-16)) before the run
  of record; the first development run of S6n failed (a 30-digit cancellation at ρ = 1e12 and nested numerical derivatives) and
  was rewritten with the closed derivative.
- P2: the first grid gave 32 points where the design says at least 40 (the Π filter of #303's `pi_ok` removes slices); the s list
  was widened to 16 values on the 4 slices of the design, giving 50 points. The bar 1e-8 was not touched (both grids read 8e-13).
- Mutation sets: the sets declared in Sec. 1.2 were reasoned, not computed; 5 of 15 equal the fired sets (table in Sec. 5). Extra
  checks fire where they share the mutated code: S4a with S4; S2 with Θ (m_thphi, m_thgr); S1 with S0's field equations (m_pot); S5
  and P1 with Φ (m_alpha, m_gam, m_noN); S6b with Q (m_q2); S6c is the group "S6" of the design (m_S6). **Misses:** P1 does not fire
  m_thgr or m_noxth. Dropping ξ·Θ, or the second term of Θ, changes P1 by less than 1e-50, so for the Schwarzschild mass variation
  ξ·Θ vanishes at the 14 points: P1 tests the normalization of Q, the orientation and δξ = 0, not Θ. The Θ terms are tested by S1,
  S3, S4, S5 and P2. The declared sets above are not edited.
- Five launches of the mutation runs were stopped and discarded because the script was edited during or just after them (quotes
  added; S6d, Q5 and `q5_plant`; IW's (117)–(118); removal of unused names; removal of a tool name from Q5's pattern list, which now
  equals the design's); the logs of record are from one launch of an unchanged file (md5 in `runs/md5.txt`); the discarded ones
  are in `runs/dev_aborted*/`. `q5_plant` (the scan of Q5 must be able to fail) is not in the design's mutation list.
- The INSPIRE title-field syntax of the first two query batches returned almost nothing (Sec. 5, search record); the third
  batch uses the abstract
  field. All three are kept.

#### Answer
1. **Φ is the spherically reduced δQ_ξ − ξ·Θ(δg) of ξ = ∂_t, up to the factor −κ/(4π)**, for the choice of Θ and Q below:
   4π f = −κ Φ, where 4π f = ∫_{S²}(δQ_ξ − ξ·Θ) and Φ is #303's. *Checked symbolically* (S4, S4a), also at ε = +1. The
   identity holds with only V r_V = U r_U, V F_V = U F_U, V p_V = U p_U (static background): no field equation is used, so it
   holds off shell. With the field equations f is constant (S3), which is IW's closedness statement (77) in these variables.
   On pure gauge both vanish (S5). Planted: for the Schwarzschild mass variation 4π f = δM to 5e-51 at 14 points and
   4π f = −κΦ (P1); for the exact mass mode of #259 4π f = 1/π = κ c₁ to 8e-13 at 50 points of slices w ≠ 0 (P2). The choice:
   Θ of IW (62) plus the scalar part −(ε/8π)∇^dφ δφ (derived in S1), Q of IW (64), δξ = 0. Other choices of Θ and Q
   (IW's ambiguities (43) and (59) of their text) were not examined. The reading of #303's "(unverified)" can be changed to
   *checked symbolically* for this choice.
2. **The first law.** IW's Theorem 6.1 states κ/2π δS = δ𝓔 − Ω δJ (94) for any asymptotically flat solution δφ of the
   linearized equations about a stationary black hole with a bifurcate Killing horizon, not necessarily stationary. For
   Einstein gravity with a minimally coupled scalar, ξ = ∂_t of unit norm at infinity and static, 𝓔 → M_ADM + (ε/2) q δφ_∞ (S7)
   and ∫_Σ Q[ξ] = κ A/8π (S6b; IW's S = A/4 (118) holds for matter without curvature coupling), so the law reads
   δM_ADM = κ δA/8π when δφ_∞ q = 0. κ and M match #301's (table below);
   δA_S = 8π r_S c₁ is the same statement at the bifurcation sphere S of the unperturbed solution. The exact mass mode
   and the evolved classes of #301 have δφ_∞ = 0. BCH itself was **not read**: the statement of its law is second-hand
   (Wald's review, eq. (5): δM = κ δA/8π + Ω δJ, derived in BCH for stationary perturbations).
3. **The Smarr-type relation κ r_S² + ρ_h = K = 3M** follows from IW's identity and Wald's (28)–(29): J = dQ with J = −ξ·L
   gives M = κ r_S² − ∫_{ρ_h}^∞ V R² dρ (S6a–S6c, *checked symbolically*; S6n at c = −1, −1.5, −0.3 to 1e-17) and the (θθ)
   equation integrates to 2M − ρ_h. Neither IW nor Wald prints a Smarr formula. Ballesteros & Ortín print the same
   structure, M = 2ST − (1/8πG)∫ι_k⋆V (4.20). Ding et al. print T = (3M − ρ_h)/(2π(p² + ρ_h²)) for the [BF06] family, which
   is κ r_S² + ρ_h = 3M (D1, 1e-42), and then a Smarr formula M = 2TS + (2M − ρ_h) that fails with their own T, S, M by −0.594
   (c = −1.5) and −2.108 (c = −0.3); the sign-flipped form holds to 1e-41. **Discrepancy**, Sec. 3. They conclude that "the first
   law cannot be constructed"; their appendix does not vary anything.
4. **Not established.** What BCH itself prints (normalization, units, the form of the matter terms, the proof). The sources
   do not treat the phantom sign or a Killing horizon at an extremum of r; IW's hypotheses are met there (bifurcate Killing
   horizon, κ ≠ 0, one asymptotically flat end) but no source applies them.

| acceptance of the issue | result |
|---|---|
| each equation quoted from the source read | 71 quotes in 8 sources, each a substring of the stored text (Q1); each appears in this section (Q1n); the number printed in the PDF is given. BCH: no equation quoted, not read |
| match or mismatch of κ and M normalization stated for each | table in Sec. 2; BCH: *not stated* (not read), its law as printed in [LR] matches |
| #303's Φ against δQ_ξ − ξ·Θ | 4π f = −κ Φ, residual exactly 0 (S4, S4a); planted P1 5e-51, P2 8e-13; 15 mutations (Sec. 5) |

#### 2. Normalization of κ and M against #301
#301: G = c = 1; κ = A′(ρ_h)/2 is the surface gravity of ∂_t with A → 1 at infinity (Schwarzschild κ = 1/4M); M = M_ADM = the
Misner–Sharp mass at infinity; δA_S = 8π r_S c₁; δM_ADM = κ r_S c₁ = κ δA_S/8π; S0 fixes G = 1 in the action
(1/16π)∫√−g[R − ε(∇φ)² − 2V] (the normalization of φ is the one of the project's equations).

| source | κ | M | G, A, S | match with #301 |
|---|---|---|---|---|
| IW94 | κ of ξ = t + Ω_H φ (91), t "with unit norm at infinity"; "the surface gravity of the black hole" (after (94)); its defining equation is in W93 (1) | 𝓔 (83) = M_ADM for vacuum GR (89); "additional contributions" from long-range matter (after (89)) | L = R/16π (61), so G = 1; S (93) = 2π∫X^{cd}ε_cd; S_dyn = Area/4 (118) for general relativity "with matter present, provided only that the matter does not have an explicit coupling to the curvature" (after (118)); S6b gives ∫_Σ Q[ξ] = κ A/8π | κ: match. M: match without scalar tail; with a tail, 𝓔 ≠ M_ADM by (ε/2) q δφ_∞ (S7), zero for δφ_∞ = 0. A, S: match (S = A/4, (118), for a minimally coupled scalar of either sign) |
| W93 | ξ^a∇_aξ^b = κξ^b (1); ξ of unit surface gravity gives Q̃ (24) and S = 2π∫Q̃ (26) | 𝓔 "ADM mass of general relativity plus possible additional contributions" (after (20)) | not stated beyond S (26) | κ: match. M: as IW94 |
| BCH73 | not read | not read | not read | *not stated*. Second-hand: [LR] (5) δM = κδA/8π + ΩδJ has the same coefficients as #301's δM = κδA/8π |
| LR01 | not defined in the passage | M of the stationary black hole, not defined in the passage | G = 1 not stated in the passage | coefficients match; definitions *not stated* |
| GKK96 | T = κ/2π "where κ is the surface gravity" (before (1)) | ADM mass M | S = A/4 (text before (1)) | match (the coefficient of dA in (1) is κ/8π) |
| BO24 | not stated in the passages read; T and S enter M = 2ST | M with ½M at infinity from the Komar charge | G_N kept explicit | structure matches (4.20); signs of V depend on their conventions, mapped by hand only |
| DLXC25 | T printed (C4); with 2πT = κ, κ = (3M − ρ_h)/(p² + ρ_h²) | M the mass of f = 1 − 2M/ρ + … (C2) | S = A/4, A = 4π(p² + ρ_h²) (4.11 at ℓ = 0) | match: their κ equals #301's at c = −1.5, −0.3 (D1: T − f′(ρ_h)/4π ≤ 1e-42, ρ_h = 0.339617, −0.926754 as in #301) |

#### 3. The Smarr-type relation
S6a: from G_tt, G_ρρ, G_θθ of ds² = −A dt² + dρ²/A + R²dΩ² and the scalar stress tensor, V R² = 1 − ½(A(R²)′)′ (exact).
S6b: Q_{θφ}[∂_t]/sin θ = R²A′/16π, and dQ = J = −ξ·𝓛 on shell (𝓛 = V/8π on shell). Integrating between the horizon (A = 0,
A′ = 2κ) and infinity (A → 1 − 2M/ρ) and using ∫V R² dρ = [ρ − ½A(R²)′] = 2M − ρ_h gives (S6c)

```
M/8π − κ R_h²/8π = −(2M − ρ_h)/8π     ⟹     κ r_S² + ρ_h = 3 M,      M = κ r_S² − ∫_{ρ_h}^∞ V R² dρ,      r_S = R_h
```

(conditional on A = 1 − 2M/ρ + o(1/ρ) and ½A(R²)′ = ρ − 2M + o(1)). S6n: from the closed A(ρ) of #212 at c = −1, −1.5, −0.3, the
residual of κ r_S² + ρ_h − 3M is 0, 0, 7e-52; M read from ρ(1 − A)/2 at ρ = 1e8 agrees with K/3 to 4e-18, 6e-18, 1e-18; the
integral of V R² to ρ = 1e8 equals 2M − ρ_h to 9e-18, 1e-17, 3e-18. ρ_h enters through the origin of ρ (R² = 1 + ρ² fixes it
for the Ellis profile); the relation is not a statement about r_S, κ and M alone. S6d: V(φ = 0) = −c at the throat, so the
potential of each member depends on c: along the family c the theory changes and the first law of IW does not apply; the mass
mode L of #269 keeps V fixed, and #301's first law is along L.
Where the sources stand: [W93] (28), (29) and [IW94] (75), (77) contain the identity that S6 integrates (Wald's (29):
𝓔 − Ω𝒥 − ∫_Σ Q = −∫_C ξ·L − ∫_∞ t·B), with no scalar example. [BO24] (4.20) is the same integral for a canonical scalar with a
potential and (4.22) its form with a dimensionful coupling α (V = α ∂V/∂α, M = 2ST + 2αΦ_α). By hand, with their ι_k⋆V of
(4.23) and V_there = −2V_here for the action above, (4.20) reads M = 2ST − ∫R²V dρ, which is S6's; the mapping of their
conventions was not run. [DLXC25]: see the discrepancy below.

**Discrepancy (D1).** [DLXC25] print, for the black universe of [BF06] (their (C1)–(C4), p = b, M = the mass), the Komar
integrals (C7) (M − 2M) at infinity and (C8) (2TS − ρ_h) at the horizon, and from them (C9) M = 2TS + (2M − ρ_h), "very strange
to us". With their (C4) T and S = π(p² + ρ_h²) one has 2TS = 3M − ρ_h, so (C9) holds only for ρ_h = 2M (Schwarzschild).
At c = −1.5 (M = 1/π) and c = −0.3 (M = 1/(5π)) (C9) misses by −0.5940 and −2.1082; the
S6 form M = 2TS − (2M − ρ_h) holds to 1e-41. Equating their (C7) and (C8) as printed gives 2TS = ρ_h − M, not their
(C4) value; I did not locate the step in their Killing-potential term g(ρ)ω^{ab} that differs. Their (C4) alone is #301's
relation. Their conclusion that the first law cannot be constructed rests on (C9); no equation of their appendix varies M, S or
a charge. Not changed in #301: #301's κ r_S c₁ = δM_ADM and dM = κ dA/8π along L (to 2e-31, the coordinator's review) are
variations at fixed V, which (C9) does not address.

#### 4. Entries
Per entry: what was read, the passages quoted as printed (in `[...]` the number or place in the source), what the source
contains, what it does not. "Contains" and "does not contain" are statements about the text read.

- **[IW94] Iyer & Wald 1994**, "Some Properties of Noether Charge and a Proposal for Dynamical Black Hole Entropy", Phys. Rev.
  D 50, 846–864, arXiv:gr-qc/9403028 v1 (15 Mar 1994, the only version). Read from the arXiv TeX source: Secs. 1–6 in full; Sec. 7
  and the appendix by pattern (`Smarr`, `scalar`, `Komar`). Printed numbers read from the PDF text layer (my count from the TeX is
  2 too high from their (20) on). Quoted:
```
[abstract]
  We consider a general, classical theory of gravity with arbitrary matter fields in $n$ dimensions, arising from
  a diffeomorphism invariant Lagrangian, $\bL$.
[(20)]
  \delta \bL = \bE \delta \phi + d \th
[(62)]
  \th_{abc}=\eps_{dabc}\frac{1}{16\pi}g^{de}g^{fh} \left(\del_f\de g_{eh}-\del_e\de g_{fh}\right).
[(61)]
  \bL_{abcd}=\frac{1}{16\pi}\eps_{abcd}R
[(44)]
  \om (\phi, \de_1 \phi, \de_2 \phi) = \de_2 \th (\phi,\de_1 \phi)-\de_1\th (\phi,\de_2 \phi)
[(49)]
  \bJ = \th (\phi, \cal{L_\k} \phi) - \k \cd \bL
[(51)]
  \bJ = d \bQ
[(64)]
  \bQ_{ab}=-\frac{1}{16 \pi} \eps_{abcd} \del^c \xi^d
[(75)]
  \om (\phi, \de \phi, \Liek \phi) = \de \bJ - d(\k \cd \th)
[(77)]
  \int_{\partial \Xi} \de \bQ [\k] - \k \cd \th (\phi, \de \phi) = 0
[text after (77)]
  We emphasize that the only conditions needed for the validity of eq.(\ref{fundid}) are that $\phi$ be a solution
  to the equations of motion, $\bE = 0$, satisfying $\Liek \phi = 0$, and $\de \phi$ be a solution of the
  linearized equations (not necessarily satisfying $\Liek \de \phi = 0$).
[(83)]
  {\cal E} \equiv \int_\infty (\bQ [t] - t \cd \bB)
[text after (86)]
  is precisely one-half of the Komar mass
[(89), last line of the display]
  &=& M_{ADM}
[text after (89)]
  Note, however, that additional contributions to $\cal E$ in general relativity can occur when long range matter
  fields are present
[(91)]
  \k^a = t^a + \Omega_H^{(\mu)} \varphi^a_{(\mu)}
[text after (91)]
  where $t^a$ is the stationary Killing field with unit norm at infinity
[(92)]
  \de \int_{\Sigma} \bQ [\k] = \de {\cal E} - \Omega_H^{(\mu)} \de {\cal J}_{(\mu)}.
[(93)]
  S = 2 \pi \int_{\Sigma} \bX^{cd} \eps_{cd}
[(94)]
  \frac{\kap}{2 \pi} \de S = \de {\cal E} - \Omega_H^{(\mu)} \de {\cal J}_{(\mu)}
[text after (94)]
  where $\kap$ is the surface gravity of the black hole.
[Theorem 6.1]
  Let $\phi$ be an asymptotically flat stationary black hole solution with a bifurcate killing horizon, and let
  $\de \phi$ be a (not necessarily stationary), asymptotically flat solution of the linearized equations about
  $\phi$.
[(95)]
  \de \int_{\Sigma} \bQ [\k] = \frac{\kap}{2 \pi} \de S
[(117)]
  (X^{cd})_{ab} = - \frac{1}{16 \pi} {\eps_{ab}}^{cd}
[(118)]
  & = & \frac{\mbox{Area}[{\cal C}]}{4}
[text after (118)]
  so eq.(\ref{A}) also holds for general relativity with matter present, provided only that the matter does not
  have an explicit coupling to the curvature in the Lagrangian.
[Sec. 5]
  Our second example is 2-dimensional dilaton gravity
[Sec. 5]
  As our final example, we consider the special case of Lovelock gravity
```
  - Contains: Θ, ω, J, Q for any diffeomorphism-invariant Lagrangian with arbitrary matter fields (abstract); Θ and Q of
    Einstein gravity (62), (64), X^{cd} (117) and S_dyn = Area/4 (118) with the remark that it "also holds for general relativity with
    matter present, provided only that the matter does not have an explicit coupling to the curvature" (a minimally coupled
    scalar of either sign has none); the identity (75) and, for ξ with L_ξφ = 0 and any δφ solving the linearized equations,
    the closedness of δQ[ξ] − ξ·Θ(φ, δφ) (77), so that "only conditions needed" are those quoted; the first law for
    non-stationary linearized perturbations of a stationary black hole with a bifurcate Killing horizon, Theorem 6.1 with (92)
    to (95); 𝓔 = M_ADM for vacuum general relativity (89) and "additional contributions" from long-range matter.
  - Does not contain: a Smarr formula; a scalar field with a potential in four dimensions (Sec. 5 has Einstein gravity, 2D
    dilaton gravity with a "tachyon", Lovelock); a phantom sign; a Killing horizon at an extremum of the area radius; the
    matter terms of BCH.
  - For #301 and #303: IW's closedness (77) for ξ = ∂_t of the static background is, on the quotient by the sphere, a constant
    function; S3 and S4 show it is the constant Φ (factor −κ/4π). The source states the hypotheses (bifurcate Killing horizon,
    asymptotic flatness so that 𝓔 exists) that the black universes meet except that no source applies them there.

- **[W93] Wald 1993**, "Black hole entropy is the Noether charge", Phys. Rev. D 48, R3427, arXiv:gr-qc/9307038 v1 (29 Jul
  1993, the only version). Read in full from the TeX. Quoted:
```
[(1)]
  \xi^a \nabla_a \xi^b = \kappa \xi^b
[(7)]
  {\bf j} = {\bf \Theta}(\phi, {\cal L}_{\xi} \phi) - \xi \cdot {\bf L}
[(9)]
  {\bf j} = d{\bf Q}
[(14)]
  \delta {\bf j} = {\bf \Omega}(\phi, \delta \phi, {\cal L}_{\xi} \phi) + d (\xi \cdot {\bf \Theta})
[(16)]
  \delta {\cal E} = \int_{\infty} (\delta {\bf Q}[t] - t \cdot {\bf \Theta})
[text after (20)]
  Note that ${\cal E}$ corresponds to the ``ADM mass" of general relativity plus possible additional contributions
  from any long-range matter fields that may be present
[(23)]
  \delta \int_{\Sigma} {\bf Q} = \delta {\cal E} - \Omega^{(\mu)}_H \delta {\cal J}_{(\mu)}
[(24)]
  \delta {\bf Q} = \kappa \delta \tilde{{\bf Q}}
[(25)]
  \frac{\kappa}{2 \pi} \delta S = \delta {\cal E} - \Omega^{(\mu)}_H \delta {\cal J}_{(\mu)}
[(26)]
  S = 2 \pi \int_{\Sigma} \tilde{{\bf Q}}
[abstract]
  normalized so as to have unit surface gravity
[first paragraph]
  The original derivation of the laws of black hole mechanics in classical general relativity \cite{bch} used many
  detailed properties of the Einstein field equations
[?]
  Note that eq.(\ref{fl'}) has been derived only for the case of perturbations to nearby stationary black holes,
  even though eq.(\ref{fl}) holds in the more general case of non-stationary perturbations.
[?]
  the zeroth law trivially holds for spherically symmetric black holes
[(28)]
  {\bf j} = - \xi \cdot {\bf L}
[(29)]
  {\cal E} - \Omega^{(\mu)}_H {\cal J}_{(\mu)} - \int_{\Sigma} {\bf Q} = - \int_{{\cal C}}\xi \cdot {\bf L} -
  \int_{\infty} t \cdot {\bf B}
```
  - Contains: κ (1); the Noether current and charge (7), (9); (14) and (16); the first law for perturbations to nearby
    stationary black holes (23), (25) with S = 2π∮Q̃ (26), Q̃ the charge of the Killing field of unit surface gravity (24); the
    Euclidean derivation, with J = −ξ·L for the horizon Killing field (28) and the integral identity (29); that BCH's
    derivation "used many detailed properties of the Einstein field equations"; that for non-stationary perturbations (25)
    is shown only for low-derivative theories (the passage after (26)); that the zeroth law holds trivially for spherically
    symmetric black holes (text after (1)).
  - Does not contain: a Smarr formula named as such; a scalar example; the normalization of M beyond "ADM mass plus possible
    additional contributions".

- **BCH 1973**, Bardeen, Carter & Hawking, "The four laws of black hole mechanics", Commun. Math. Phys. 31, 161–170,
  doi:10.1007/BF01645742 (INSPIRE 81181 checked). **Not read.** Project Euclid returned a bot-challenge page and the publisher
  HTTP 503 (raw `papers/bch73/access_log.txt`); no other permitted copy exists, and no attempt was made to get past the
  challenge. What follows is second-hand and is not BCH's text:
  - [LR] (below): the law in the vacuum case, "In the original derivation of this law [BCH], it was required that the
    perturbation be stationary", and BCH's zeroth law needs the dominant energy condition (a phantom field violates it; for
    a static spherical solution κ is constant without it, W93).
  - [GKK96] (below) proves the scalar-moduli law "by covariant methods, following the older procedure of Bardeen, Carter and
    Hawking".
  - [Behiel26] (arXiv:2603.25171, abstract from INSPIRE 3136394; text not read): "Equation (33) feeds into the differential
    mass formula, equation (34), which is the first law of black hole mechanics." The note finds two compensating sign errors
    in BCH's matter terms (the definitions of N and S, and (33)–(34)) and says that the conclusions remain valid. The matter
    there is a fluid with particle number and entropy, not a scalar field.
  Not established: BCH's normalization of κ, M and A, its units, whether its law is stated with δA at the bifurcation
  sphere, its matter terms. A copy of the paper (any licensed one) would close this; the entry should then be redone.

- **[LR] Wald 2001**, "The Thermodynamics of Black Holes", Living Rev. Relativ. 4, 6, arXiv:gr-qc/9912119 v2 (30 Sep 2000).
  Read: Sec. 2 on the zeroth and first laws; no hit for `Smarr`. Quoted:
```
[(5)]
  \delta M = \frac{1}{8 \pi} \kappa \delta A + \Omega \delta J.
[text after (5)]
  In the original derivation of this law \cite{bch}, it was required that the perturbation be stationary.
[(7)]
  \delta M = \frac{\kappa}{2 \pi} \delta S_{\rm bh} + \Omega \delta J + ...,
[text after (7)]
  where the ``...'' denote possible additional contributions from long range matter fields
[Sec. 2]
  The second, due to Bardeen, Carter, and Hawking \cite{bch} states that if Einstein's equation holds with the
  matter stress-energy tensor satisfying the dominant energy condition, then $\kappa$ must be constant on any
  Killing horizon.
```
  - Contains: the vacuum law (5) and its extension to arbitrary diffeomorphism-covariant Lagrangians (7) with "additional
    contributions from long range matter fields"; the attribution of the stationary-perturbation proof to BCH.
  - Does not contain: BCH's normalization (G and c are not restated in the passage); a scalar example; a Smarr formula.

- **[GKK96] Gibbons, Kallosh & Kol 1996**, "Moduli, scalar charges, and the first law of black hole thermodynamics", Phys. Rev.
  Lett. 77, 4992, arXiv:hep-th/9607108 (the version of 24 Jul 1996). Read: abstract, intro and Eqs. (1)–(10) from the TeX; the
  rest by pattern. Quoted:
```
[(1)]
  dM = {\kappa dA\over 8\pi} + \Omega dJ + \psi^\Lambda dq_\Lambda + \chi_\Lambda dp^\Lambda
[text before (1)]
  the temperature $T= {\kappa \over 2\pi}$, where $\kappa$ is the surface gravity
[(3)]
  \left( {\partial M \over \partial \phi^a}\right)_{A, J, p,q} = - G_{ab}(\phi_{\infty}) \Sigma ^b
[text after (4)]
  or by covariant methods, following the older procedure of Bardeen, Carter and Hawking \cite{BCH}
[(9)]
  dM - {\kappa dA\over 8\pi} - \Omega dJ =- \Sigma^a G_{ab} d\phi^b
[(10)]
  M = {\kappa A\over 4\pi} +2\Omega J + \psi^\Lambda q_\Lambda + \chi_\Lambda p^\Lambda
```
  - Contains: the first law with a scalar-charge term for massless moduli at infinity, dM = κ dA/8π + … − Σ_a G_ab dφ^b_∞
    (9), Σ from φ = φ_∞ + Σ/r (5); the Smarr formula M = κA/4π + 2ΩJ + … (10) "remains". Same structure as S7 here.
  - Does not contain: a potential V(φ); a negative metric G_ab on the scalar manifold (the phantom sign), though the formulas
    do not use its sign; a throat.

- **[BO24] Ballesteros & Ortín 2024**, "Hairy black holes, scalar charges and extended thermodynamics", Class. Quantum Grav.
  41, 055007, arXiv:2308.04994 v2 (13 Aug 2023). Read: abstract, intro, Secs. 4 (Smarr) and the opening of 5; the rest by
  pattern. Quoted:
```
[abstract]
  We study the extended thermodynamics of these systems, deriving a first law and a Smarr formula.
[(4.20)]
  2ST -\frac{1}{8\pi G_{N}^{(4)}}
[(4.22)]
  M = 2ST +2\alpha \Phi_{\alpha}
[(4.23)]
  -R^{2}(\rho)V(\phi(\rho))d\rho \wedge \omega_{(2)}
[(4.24)]
  \Phi_{\alpha} = \frac{1}{4G_{N}^{(4)}} \int^{\infty}_{\rho_{h}} R^{2}\frac{\partial V}{\partial \alpha}d\rho
[text after (4.20)]
  The scalar potential must be proportional to one or several dimensionful coupling constants.
[Sec. 5]
  in order to derive the first law of black-hole mechanics using Wald's formalism in theories with dimensionful
  parameters such as those that must necessarily occur in the scalar potential
```
  - Contains: static spherically symmetric black holes with a scalar hair and a potential V(φ); the Smarr formula from the
    generalized Komar charge on a hypersurface between the bifurcation sphere and infinity (4.20), with 2ST and an integral of
    ι_k⋆V; its form with a dimensionful coupling α (4.22); that the first law needs the parameters of the potential dualized
    (Sec. 5).
  - Does not contain: the phantom sign (the action has one sign of the kinetic term; not checked beyond the abstract and the
    action's display); a throat; the black universes of [BF06].

- **[DLXC25] Ding, Liu, Xiao & Chen 2025**, "Phantom hairy black holes and wormholes in Einstein-bumblebee gravity", Eur. Phys. J.
  C 85, 73, arXiv:2407.16916 v2 (25 Dec 2024). Read: abstract, Sec. 4 and Appendix C in full; the rest by pattern. Quoted:
```
[abstract]
  but for no LV case, i.e., the regular phantom black hole reported in [Phys. Rev. Lett. {\bf96}, 251101], the
  first law cannot be constructed at all.
[(C2)]
  f(\rho)=1-\frac{3M}{p}\Big[\big(1+\frac{\rho^2}{p^2}\big)\big(\frac{\pi}{2}
  -\arctan\frac{\rho}{p}\big)-\frac{\rho}{p}\Big].
[(C4)]
  T=\frac{3M-\rho_h}{2\pi (p^2+\rho_h^2)}
[(C7)]
  =\big(M-2M\big)
[(C8)]
  =\big(2TS-\rho_h\big)
[(C9)]
  M=2TS+\big(2M-\rho_h\big)
[after (C9)]
  which is very strange to us. And we find that the first law cannot be constructed.
```
  - Contains: for the regular phantom black hole of [BF06] (their (C1)–(C3)): T (C4), a Komar integral with a Killing potential
    ω^{ab} (C7), (C8), a Smarr formula (C9), and the statement that the first law cannot be constructed. T equals #301's
    κ/2π (D1).
  - Does not contain: a variation of M, S or any charge for that solution; a derivation of (C9) from (C7), (C8) that agrees
    with their (C4) (Sec. 3, D1); a check of (C9) against the solution.

- **[MN25] Myung & Nakas 2025**, "Smarr formula for black holes with primary and secondary scalar hair", Phys. Rev. D 112,
  064002, arXiv:2505.02368 v1. Read: abstract and the passages on the Smarr relation, by pattern. Quoted:
```
[abstract]
  We first demonstrate that the traditional thermodynamic approach fails to yield a consistent Smarr formula for
  both solutions under consideration.
```
  - Contains: shift-symmetric beyond-Horndeski hairy black holes, where the traditional Smarr relation fails and an extended
    thermodynamics with promoted couplings restores it. Does not contain: a potential-driven static hair or a phantom field.

- *Named, not read (INSPIRE records and abstracts only).* Ballesteros, Cárdenas & Lescano, arXiv:2510.08686 (scalar charges in
  Einstein-scalar-Gauss–Bonnet, Smarr formula with nonclosed charge; abstract). Black bounce with a first law from the Noether
  charge, arXiv:2608.04461 (title). Dynamical black hole entropy from the Einstein frame, arXiv:2412.00647 (title).
  Thermodynamics of non-stationary black holes in diffeomorphism-invariant theories, INSPIRE 3156918 (title). None was
  opened beyond the record; none was found to treat a static phantom solution.

#### 5. Checks and mutations
All checks of the runs of record pass.

| id | result | what and numbers (from `first_law_lit_output.txt`) |
|---|---|---|
| S0 | pass | the 4D equations of the action on the ansatz equal the project's three evolution equations and both constraints  (5 of 5 residuals 0) |
| S1 | pass | delta(sqrt(-g) L) - d_a(sqrt(-g) Theta^a) = E_r dr + E_F dF + E_phi dphi with the equations of S0 and no derivative of dr, dF, dp  (0 derivative jets examined, 0 nonzero; coefficients off: none; 6 s) |
| S2 | pass | J = Theta(phi, L_xi phi) - xi.L equals dQ on shell for arbitrary xi^V, xi^U  (2 of 2 components 0; 2 s) |
| S3 | pass | f_V = f_U = 0 on every solution of the linearized equations about the member  (2 of 2 reduce to 0; 4 s) |
| S4 | pass | f = -(kappa/4 pi) Phi as a polynomial in the first jets of (dr, dF, dp), modulo the background relations  (multiplier f/Phi = -kappa/(4*pi); residual 0; 1 s) |
| S4a | pass | f = -(kappa/4 pi) Phi using only V r_V = U r_U, V F_V = U F_U, V p_V = U p_U (no field equation)  (residual 0) |
| S5 | pass | pure gauge L_eta(member), eta^V(V), eta^U(U): L_eta g is the ansatz perturbation; f = 0 and Phi = 0  (L_eta g matches: True; f -> 0; Phi -> 0; 3 s) |
| S6a | pass | static equations: V R^2 = 1 - (A (R^2)')'/2 from G_tt, G_rho rho, G_theta theta (computed from the metric)  (1 s) |
| S6b | pass | Q_{theta phi}[d_t] = R^2 A'/16 pi, and dQ = J = -xi.L on shell (xi = d_t)  (Q form True; residual of dQ - J: 0) |
| S6c | pass | M/8pi - kappa R_h^2/8pi = -(2M - rho_h)/8pi gives kappa r_S^2 + rho_h = 3 M  (solved M = R_h**2*kappa/3 + rho_h/3) |
| S6n | pass | c = -1, -1.5, -0.3 from the closed A(rho): kappa r_S^2 + rho_h - 3M; M from the tail of A; int V R^2 - (2M - rho_h) (upper limit 1e8)  (c=-1: 0.0e+00, -4.2e-18, -8.5e-18; c=-1.5: 0.0e+00, -6.4e-18, -1.3e-17; c=-0.3: -6.7e-52, -1.3e-18, -2.5e-18) |
| S6d | pass | V(phi = 0) = -c at the throat of the member c (V R^2 = 1 - A - rho A'), so V depends on c  (V(0) = -c, d(V R^2)/dc at 0 = -1) |
| S7 | pass | surface term of the scalar at infinity: -4 pi (xi.Theta_phi) -> (eps/2) q dphi_inf for phi = phi_inf + q/rho  (limit = -dphi_inf*q/2) |
| D1 | pass | Ding et al.'s T equals f'(rho_h)/4 pi at c = -1.5, -0.3; their printed Smarr formula M = 2TS + (2M - rho_h) fails by the amount shown; M = 2TS - (2M - rho_h) holds  (c=-1.5: rho_h=0.339617, T-f'/4pi=1.4e-42, printed misses by -0.5940, S6 form misses by 0.0e+00; c=-0.3: rho_h=-0.926754, T-f'/4pi=0.0e+00, printed misses by -2.1082, S6 form misses by -1.0e-41) |
| P1 | pass | Schwarzschild mass variation, Kruskal chart at fixed (V, U), xi = (1/4M)(V d_V - U d_U): 4 pi f = dM and 4 pi f = -kappa Phi  (14 points; max \|4 pi f - 1\| = 5.3e-51, max \|4 pi f + kappa Phi\| = 6.7e-51; background equation residual 5.3e-51) |
| P2 | pass | the exact mass mode of #259 (c = -1) through #303's chart code: 4 pi f = kappa c1 = 1/pi per unit dL  (50 points on slices w != 0; max \|4 pi f - 1/pi\| = 8.0e-13) |

Mutations, each run once (`derive` and `planted`, `quotes` for the last two); fired sets against the sets declared in Sec. 1.2:

| name | fired | declared | |
|---|---|---|---|
| m_eps | S0,S1 | S0,S1 | equal |
| m_pot | S0,S1 | S0 | DIFFERS |
| m_thphi | P2,S1,S2,S3,S4,S4a,S5 | P2,S1,S3,S4,S5 | DIFFERS |
| m_thgr | P2,S1,S2,S3,S4,S4a,S5 | P1,P2,S1,S3,S4,S5 | DIFFERS |
| m_noxth | P2,S3,S4,S4a,S5 | P1,P2,S3,S4,S5 | DIFFERS |
| m_q2 | P1,P2,S2,S3,S4,S4a,S5,S6b | P1,P2,S2,S3,S4,S5 | DIFFERS |
| m_or | P1,P2,S4,S4a | P1,P2,S4 | DIFFERS |
| m_dxi | P1 | P1 | equal |
| m_alpha | P1,S4,S4a,S5 | S4 | DIFFERS |
| m_gam | S4,S4a,S5 | S4 | DIFFERS |
| m_noN | P1,S4,S4a,S5 | S4 | DIFFERS |
| m_S6 | S6c | S6 | DIFFERS |
| m_D1 | D1 | D1 | equal |
| q5_plant | Q5 | Q5 | equal |
| quote_alter | Q1 | Q1 | equal |

5 of 15 fired sets equal the declared ones. Where a set differs it is reported here and the declared set above is not edited.
Q1n has no mutation in the script: one quote of this section was changed by hand once, `quotes --only=Q1n` failed (exit 1,
`runs/mut_note_alter.log`), and the section was restored.

*Search record (#312).* INSPIRE API (`size=12`, `sort=mostrecent`; a hit list is cut at 12) and the arXiv API, 2026-12-24;
every query, its hit count and its hit list are in `queries/` of the raw folder. BCH and the erratum-type record: `q01`,
`q02` (titles, INSPIRE 81181 and 3136394). First batch, title-field syntax (`t smarr and t scalar and t hair`, …): 12
queries, 1 with hits. Second batch, title-field syntax with `and`: 15 queries parsed (q45 returned no JSON), 3 with hits
(INSPIRE 2918255, 1342429, 2918255 again). Third batch, abstract field (`abstracts.value:smarr and abstracts.value:scalar and
abstracts.value:hair`, `… phantom`, `… wormhole`, `… "scalar potential"`, `abstracts.value:"first law" and
abstracts.value:"black bounce"`, `… "Noether charge" and … scalar`, …): 12 queries, 11 with hits. Across the three batches 39
queries returned 63 distinct records. Opened beyond the record: [BO24], [MN25], [DLXC25] (found by the third batch) and
[GKK96] (found in [BO24]'s reference list, not by a query); the 12 hits of `abstracts.value:smarr and abstracts.value:scalar
and abstracts.value:hair` and the other lists were screened by title and abstract only. Not searched: full-text search,
citers of IW94 or BCH, the Smarr formula in the dimension-two literature. WebSearch was not used. A statement worded without
the words used in the queries would be missed. Text addressed to an AI agent: Q5, none.

#### Coordinator's review (#312)

Read: the saved design (raw `DESIGN.md`, 14:08 UTC, before the code of the symbolic part and before the runs of record at
14:43), the entries, the checks and the diff. The files are those the task names. The coordinator added dated updates beside the
four *(unverified)* marks this section resolves (`c1_off_s.md` twice, `static_c1.md`, `static_c1_members.md`).

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I312-negative-mass-sprite2/mac_review` (`run_review.sh` there), 15 s: `derive` 14 of 14, `planted` 2 of 2 and `quotes` 3 of 3
(against the sources as fetched on the sprite), all with the sprite's verdicts. `derive --mutate=m_noN` fails S4, S4a and S5.

Remarks.
- The identity 4π f = −κΦ is *checked symbolically* for one choice of Θ and Q, Iyer–Wald's (62) with the scalar part and their
  (64), with δξ = 0. Their (43) and (59) ambiguities are not examined.
- The first-law reading is checked against Iyer–Wald's Theorem 6.1 and Wald (1993), not against Bardeen–Carter–Hawking, which
  could not be fetched. What is said of BCH is second-hand and marked so.
- Ding et al.'s printed (C9) disagrees with their own (C4) by the amounts D1 prints. This is recorded as a discrepancy in the
  published text and changes nothing in #301.
- 5 of 15 mutations fire exactly the declared set. The other ten also fire checks that share their code, and every one fires its
  main check. P1 does not test Θ, because ξ·Θ vanishes on the Schwarzschild mass variation; S1, S3, S4, S5 and P2 do.
- The sources (PDFs and TeX) are not kept in negative-mass-raw. `papers/SOURCES.tsv` there lists each file with its URL and
  sha256, so `quotes --src=` can be rerun after fetching them.

## Multiple zeta values (relations through weight 8)

Used by #378 for the 127 multiple zeta values of weight ≤ 8 as polynomials in ζ(2), ζ(3), ζ(5), ζ(7), ζ(5, 3), by exact
linear algebra on relations generated by code (`order8_masters_mzv.py`, `order9_reduce_mzv.py`) and checked against
evaluators (MZ1, MZ2). Read in #414: the three papers below and the Data Mine table, with each quoted statement matched
to its page and the code's form compared with it on explicit instances (raw `I414-mac` in negative-mass-raw:
`quotes.tsv`, `check_quotes.py`, `check_relations.py`, sha256 of every download in `downloads.tsv`). Does not contain:
any of the masters of the matching integral, or where ζ(5, 3) enters. Convention of all four sources and of the code:
ζ(s₁, …, s_k) = Σ_{n₁>…>n_k≥1} ∏ n_j^{-s_j}, admissible when s₁ ≥ 2; the code's word of a composition is ∏ 0^{s−1} 1
with the leftmost letter outermost.

- **Hoffman 1992** (verified, read; printed pages). M. E. Hoffman, *Multiple harmonic series*, Pacific J. Math. 152
  (1992) 275–290. Depth-2 stuffle A(i₁, i₂) + A(i₂, i₁) = ζ(i₁)ζ(i₂) − ζ(i₁ + i₂) (p. 276). Duality involution τ = Σ⁻¹
  R_n C_n Σ, example τ(3, 4, 1) = (3, 1, 1, 2, 1) (p. 281); τ(I₁I₂) = τ(I₂)τ(I₁), Proposition 3.1, and formula (2) (p.
  282). Duality is a conjecture there, proved for weight ≤ 6 (p. 275) and for A(h+1, {1}^{k−1}) = A(k+1, {1}^{h−1}),
  Theorem 4.4 (p. 286). Hoffman's relation is Theorem 5.1 (p. 286); its k = 1 case and instance A(4, 1) + A(3, 2) = A(3,
  1, 1) + A(2, 2, 1) are on p. 288. *Defect:* p. 288 prints "A(2, 2, 1) = A(4)" for n = 4; the weights differ, so it is
  a misprint, and the code does not use it.
- **BBBL 2001** (bibliographic data verified; statements read in arXiv v1, page numbers are those of v1, the journal
  pages were not checked). J. M. Borwein, D. M. Bradley, D. J. Broadhurst, P. Lisoněk, *Special values of multiple
  polylogarithms*, Trans. Amer. Math. Soc. 353 (2001) 907–941, arXiv:math/9910045 (the journal reference is from the
  arXiv metadata). Sum convention (1.1), (1.4) (pp. 1–2). Word map (4.9) (p. 11). Stuffle: the closure rule on tagged
  strings, §5.1 (p. 12), product (5.2) and Example 5.1 (p. 13). Shuffle: (5.4) as a sum over permutations and Example
  5.4 (p. 15). Duality: iterated-integral proof, (6.1) (p. 16), and (6.4) with Example 6.2 (p. 17). Sum formula (p. 17),
  conjectured by Moen and Schmidt and proved by Granville; the page prints it without the depth, and the code's check
  (RZ) fixes the depth.
- **Data Mine** (arXiv listing and file read; journal reference not checked). J. Blümlein, D. J. Broadhurst, J. A. M.
  Vermaseren, *The Multiple Zeta Value Data Mine*, arXiv:0907.2557v2; table `mzvlow.h` from
  nikhef.nl/~form/datamine/mzv/complete/ (sha256 `eb5a2bc8…`). Same sum and word conventions (pdf pp. 1, 26). The table
  keeps entries of depth < w/2 and, at depth w/2, the lexicographically first of a word and its dual (pdf p. 25), in z2,
  z3, z5, z7 and z5z3 = ζ(5, 3), which is the one new generator at weight 8 (pdf p. 11).
- **Flajolet and Salvy** (verified). P. Flajolet, B. Salvy, *Euler sums and contour integral representations*,
  Experiment. Math. 7 (1998) 15–35: an Euler sum is a Q-combination of multiple zeta values.
- **Brown** (listing verified; journal reference *unverified*; not read in #414). F. Brown, *Mixed Tate motives over Z*,
  arXiv:1102.1312: the upper bound d_w for the dimension of the weight-w multiple zeta values; that ζ(5, 3) is
  independent of the products of single zetas and π is the conjecture d₈ = 4.

Relations, as read against the code (*checked symbolically*: exact rational arithmetic on the instances named). The
checks prove no relation. Each is a theorem of the paper cited; duality is a conjecture in Hoffman 1992 and a theorem
in BBBL:

| Relation | Source | Compared with | Instances | Result |
|---|---|---|---|---|
| stuffle | BBBL 5.1, 5.2 (pp. 12–13); Hoffman p. 276 | finite sums H_N(a)H_N(b), N = 6, 7; the literal BBBL closure | 129 ordered pairs, weight ≤ 8 | equal |
| shuffle | BBBL (5.4) (p. 15) | Li_a(x)Li_b(x) to x¹⁴; the literal permutation sum | 68 unordered pairs, weight ≤ 8 | equal |
| duality | Hoffman p. 281; BBBL (6.4) (p. 17) | τ in both orders of R, C; (6.4) by blocks | all 127 | equal |
| Hoffman's relation | Hoffman Theorem 5.1 (p. 286) | a transcription of the theorem | 63 s of weight ≤ 7 | equal |
| sum formula | BBBL p. 17 | the code's 127 exact values | w = 3..8, every depth | equal |

Numerical evidence (roundoff only, 30 digits, no fit): ζ(c) = ζ(dual c) for the 56 dual pairs to 2.3e-41 (the evaluator
shares the complement-and-reverse idea with the dual, so this is not independent of it); Hoffman's relation for the 31 s
of weight ≤ 6 with residual ≤ 9.9e-32, by an evaluator that shares nothing with the relations.

*Table of the 127 values.* Compared with the Data Mine table `mzvlow.h`, the only table found and read. The 71 listed
entries of weights 2 to 8 (1, 1, 3, 4, 10, 16, 36) equal the code's values exactly, as polynomials in the same five
generators. The rule of pdf p. 25 reproduces the listed set exactly. The other 56 are not in the table: they are the
duals of listed entries, and the code's value of each equals its dual's, so for them the comparison goes through duality
only. The 71 closed forms agree with the iterated-integral evaluator to 3.9e-30. The 20 depth-2 entries, ζ(5, 3) among
them, agree to 3.5e-30 with a direct sum (Euler–Maclaurin tail, analytic derivatives, planted check on ζ(2, 1), ζ(3, 1),
ζ(2, 2) to 2.3e-41); the sum's own error estimate, the spread between 12 and 16 correction terms, is 9.9e-38 (an
estimator range, not an enclosure). The Data Mine states its entries as proven results (pdf p. 1); that was read, not
re-proved. No novelty is claimed for the table of the 127 values.

*Still unverified.* The journal pagination of BBBL and the journal reference of the Data Mine paper; Hoffman's general
stuffle product (his 1997 J. Algebra paper, reference *unverified*, not read: BBBL §5.1 states the product and the
checks above test it); Brown's journal reference. The 56 omitted values have no check independent of duality.

## Topology citations of #180 (#419)
Checked on 2026-12-17 for `notes/warp/conical_params.md` (Theorem D, openness of Φ, hypothesis 3). Raw pages and records:
negative-mass-raw `I419-negative-mass-sprite1/`.
- **Brouwer 1912**, "Beweis der Invarianz des n-dimensionalen Gebiets", Math. Ann. 71, 305–313. *Verified; read in a library scan.* The scan is the Göttingen Digitization Centre's volume 71
  (https://resolver.sub.uni-goettingen.de/purl?PPN235181684_0071, metadata year 1912). Read: the volume's table of contents
  (p. 305 listed, next paper "Beweis des Jordanschen Satzes für den n-dimensionalen Raum" at p. 314), p. 305 (title,
  author "L. E. J. Brouwer in Amsterdam", the statement of the theorem) and p. 313 (end of the proof, "W. z. b. w."). The
  middle pages 306–312 (the proof) were not read. Confirmed by the EuDML record https://eudml.org/doc/158534 (pp. 305–313,
  1912) and by Crossref, DOI 10.1007/bf01456846 (vol. 71, issue 3, pp. 305–313). What it contains that #180 uses: the
  invariance of domain, stated on p. 305 as "In einer n-dimensionalen Mannigfaltigkeit ist das eineindeutige und stetige
  Abbild eines n-dimensionalen Gebiets wiederum ein Gebiet", i.e. the injective continuous image of an n-dimensional
  domain (open, connected) in an n-manifold is a domain; #180 applies it to the interior of the box B and Φ with n = 2.
  Not in it for #180's purpose: a statement for a compact B with boundary (#180 reduces to the interior by itself).
  *Discrepancy (year):* the volume is 1912 in the scan metadata and EuDML; Crossref and Springer date issue 3 as
  September 1911. The citation keeps 1912 (the volume year). Not to be confused with the one-page companion "Zur Invarianz des
  n-dimensionalen Gebiets", Math. Ann. 72 (1912), 55–56 (DOI 10.1007/BF01456889), nor with Brouwer's fixed-point paper
  "Über Abbildung von Mannigfaltigkeiten", Math. Ann. 71, 97–115 (listed in the same table of contents).
- **Miranda 1940**, "Un'osservazione su un teorema di Brouwer", Boll. Un. Mat. Ital. (2) 3, 5–7. *Verified against the
  Jahrbuch über die Fortschritte der Mathematik, not against the journal page.* The record is JFM 66.0217.01 (Italian
  article by C. Miranda, Boll. Un. mat. Ital. (2) 3, 5–7 (1940)), read through the zbMATH Open API
  https://api.zbmath.org/v1/document/66.0217.01 (page https://zbmath.org/2506019). The scan could not be reached: the
  bdim digital library (http://www.bdim.eu/item?id=BUMI) lists series 2 only for volume 1 (1939), and zbMATH's web page is
  behind a challenge. Secondary records agree on title, volume and pages: Wikidata Q76326345 (zbMATH 66.0217.01,
  MR 4775); the MathSciNet number was not opened (paywall). What the JFM review (Max Müller) says it contains: the
  equivalence of the two statements "I", for continuous F_i on the cube |x_i| ≤ L with F_i ≥ 0 on x_i = −L and F_i ≤ 0 on
  x_i = +L the system F_i = 0 has a zero in the cube, and "II", Brouwer's fixed-point theorem for a continuous map of the
  cube into itself. That is the Poincaré–Miranda theorem for every n. #180 uses n = 2 on a box [α₁, β₁] × [α₂, β₂]
  with the opposite sign convention (≤ 0 at α, ≥ 0 at β); the two are the same theorem after F ↦ −F and an affine
  rescaling of the box, which is a remark here, not something read in Miranda's text..
- *Not checked.* The text of Miranda's note itself (no scan found); MathSciNet MR 0004775 (not opened); the pages
  306–312 of Brouwer's proof. No novelty claim is made for either result; the notes use both as classical hypotheses.

## Static phantom-scalar solutions with one asymptotically flat end (#18)
Read 2026-12-17 for `phase4/scalar_shell18.md` (Stage B). Text, PDFs and arXiv metadata of the three arXiv papers are in
negative-mass-raw `I18-rpi5/lit/` (extracted with pdftotext). Equations below are numbered as printed. No novelty claim
is made for anything in `scalar_shell18.md`; this section records what the closest papers contain.
- **[Bro01] Bronnikov 2001**, "Spherically symmetric false vacuum: no-go theorems and global structure", PRD 64, 064013,
  arXiv:gr-qc/0104092 v1, doi:10.1103/PhysRevD.64.064013 (INSPIRE 555934 and the arXiv record checked). Read in full (4 pp).
  *Discrepancy with the task text:* the task gave this reference the title "Scalar fields as sources for wormholes and
  regular black holes". That is the title of [Bro18] (Particles 1, 56, arXiv:1802.00098, entry above). The title of PRD 64,
  064013 is the one printed here.
  - Claim (abstract): "It is shown that a variable scalar field adds nothing to the list of possible structures with a
    constant ϕ field, namely, Minkowski (or AdS), Schwarzschild, de Sitter and Schwarzschild — de Sitter." "the only
    possible globally regular, asymptotically flat solutions are solitons with a regular center, without horizons and
    with at least partly negative potentials V (ϕ)."
  - Contains: the static equations (6)–(10) for the canonical sign only, in the gauge A·g_ρρ = −1. Theorem 1 (r″ ≤ 0 from
    (8) excludes regular minima of r, horns and flux tubes). Theorem 2 (the horizon list, from (9), which has no kinetic
    sign in it). Theorem 3 (no hair for V ≥ 0). Theorem 4 (a regular center, flat infinity and M > 0 need V partly
    negative) with the proof (12)–(13), M = −∫ r²V dρ from the center to infinity. §4: "Otherwise Theorem 2 alone holds
    ... r(ρ) is not necessarily monotonic, so that wormholes and horns are not forbidden", for a kinetic term of the
    wrong sign.
  - Printed errors, checked by hand: Eq. (7) prints (A′r²)′ = −r²V, but de Sitter (A = 1 − Vr²/3 for the action (1))
    gives −2r²V, which is what (12) integrates and what [BF06] Eq. (4) prints. After (12) "A(ρ) behaves ... as 1 − 2M/ρ²"
    should read 1 − 2M/ρ. (13) is right as printed.
  - Does not contain: a solution; the phantom sign worked out beyond the one sentence in §4; any statement on V ≥ 0
    with a phantom field and a regular center. By (13) such a solution has M ≤ 0, for either kinetic sign, since (13)
    does not use ε. That is the Komar sign used in `scalar_shell18.md` (checked there, not read here).
- **[BF06] Bronnikov & Fabris 2006** (entry above, read in full). Additions for #18, the static statements before the
  examples: (B) "For ε = −1, on the contrary, no PLS can appear if V(φ) ≤ 0, and PLS with mass m > 0 require a potential
  of alternating sign" (PLS = asymptotically flat with a regular center; stated without proof). (C) the no-hair theorem
  for ε = −1 needs V ≤ 0 and r′ > 0 at and outside the horizon. Eq. (4) is (A′r²)′ = −2r²V, so m = −∫ r²V dρ for a PLS
  as in [Bro01] (13).
  - Does not contain: a PLS with ε = −1 and V ≥ 0 (existence or exclusion), or a bound on |m|. The explicit family
    (9)–(14) has two ends (ρ → ±∞, Table I); its flat member with ρ₀ < 0 is a wormhole with an AdS far end, not a regular
    center. Its V is of both signs for c ≠ 0 or ρ₀ ≠ 0 by (12); not computed further here.
- **[Ell73] Ellis 1973**, "Ether flow through a drainhole: A particle model in general relativity", J. Math. Phys. 14, 104–118,
  doi:10.1063/1.1666161. *Metadata verified* (INSPIRE 86797 and Crossref); the publisher page answered 403 (a bot
  challenge) and no copy was found, so *the content is unverified*. What the papers read here say of it: [BF06] cites it
  as [22] for the free massless phantom wormhole, "well known since the 70s", and writes the case c = ρ₀ = 0 of its family
  (V ≡ 0, A ≡ 1, r = √(ρ² + b²), φ = √2 arctan(ρ/b), Eqs. (9)–(14)) as "the so-called Ellis wormhole". That has two
  asymptotically flat ends. With V ≡ 0 a regular center has M = 0 by [Bro01] (13), then A ≡ 1, r = ρ − ρ_c and φ′ = 0
  (by hand from (6), (8) there), so the V = 0 phantom has no one-ended member beyond Minkowski.
- **[Bro73] Bronnikov 1973**, "Scalar-tensor theory and scalar charge", Acta Phys. Polon. B 4, 251–266. *Metadata verified*
  (INSPIRE 87389: no DOI, no arXiv); no scan was found, so *the content is unverified*. [BF06] cites it as [24] next to
  [Ell73] for the same wormholes ("Thus for a free massless phantom field wormhole solutions are well known since the
  70s [22, 24]").
- **[DFMS08] Dzhunushaliev, Folomeev, Myrzakulov & Singleton 2008**, "Non-singular solutions to Einstein-Klein-Gordon
  equations with a phantom scalar field", JHEP 07 (2008) 094, arXiv:0805.3211 v3, doi:10.1088/1126-6708/2008/07/094
  (INSPIRE 786336 and the arXiv record checked). Read: all of §I–II and the start of §III; the perturbation equations (22)–(24)
  and the end of the stability section were not read, so its instability claim is taken from the abstract.
  - Claim (abstract): "the 4D Einstein-Klein-Gordon equations with a phantom scalar field ... has non-singular,
    spherically symmetry solutions". "A stability analysis on these solutions indicates they are unstable." Text: "it has
    an overall negative mass"; "Physically this makes sense since a field which is phantom everywhere in space could not
    form some static spherically symmetric configuration but would disperse."
  - Contains: the static equations (9)–(12) in the Schwarzschild-like gauge; a one-parameter family in Λ = κ/m² for the
    Mexican-hat potential V = −m²φ²/2 + κφ⁴/4 (Eq. 3), regular center, φ(∞) = 0 (a maximum of V), M̃(∞) < 0 at all ten
    Λ of Table I (−23.86 at Λ = 0.1 to −7.5e-4 at Λ = 1000, fit const/Λ^1.25), the equation of state w(x) with w ≤ −1 for
    x < x* ≈ 0.4 and mostly w > −1/3 beyond it (a dip to w = −1 near x ≈ 17 at Λ = 0.3), and the tail φ ∝ e^{−x}/x.
  - From Table I and Eq. (3), `phase4/scalar_shell18_lit.py` (exit 0, output `scalar_shell18_lit_output.txt`; the
    `--mutate=flip` run exits 1): V(φ(0)) > 0 at all ten rows (Λφ(0)² from 5.09 to 18.80, above the zero at 2), and V < 0
    in the tail where φ → 0. So V is positive in the core and negative in the tail, and M < 0 by [Bro01] (13) means the
    positive part outweighs the negative part.
  - Does not contain: V ≥ 0 anywhere; initial data or shells; the ratio of |M| to the negative energy of the field; the
    positive-mass or energy-condition analysis (none of the dominant energy condition, ADM positivity or Lemma-A′-style
    bounds is mentioned in the parts read).
- *Not read for this purpose.* [Bro18] beyond the passages listed in its entry; the references listed in [DFMS08] §I for
  ghost and phantom stars ([6] there, [20]–[25]).

## Spherical mode count of ghost-scalar wormholes in D > 4 (#23)
Read 2026-12-17. The record with quotes ([Q01]–[Q39], each checked against the source by `novelty/one_mode_prior23_quotes.py`),
queries and counts is `novelty/one_mode_prior23.md`; this section is the short form. TeX sources and the thesis PDF were
downloaded outside both repositories, and their sha256 sums are in negative-mass-raw `I23-rpi5/sha256_sources.txt`. No novelty
claim is made for anything in `wormhole_largeD/one_mode.md`.
- **[Cre21] F. Cremona 2021**, "On the linear instability of higher dimensional wormholes supported by self-interacting phantom
  scalar fields", PhD thesis, Univ. Milan, XXXIII ciclo, supervisor L. Pizzocchero (INSPIRE 1852143, 0 citers on 2026-12-17;
  handle 2434/820071 from INSPIRE; PDF from air.unimi.it). Read: Chapter 5 and 7.2.1 statements, 8.2, Remark 65, Appendix D.1–D.3
  and Remark 99. Not read: Chapters 2–4, 6, Appendices A–C, E beyond Remark 99, F.
  - **Contains.** The same potential as `one_mode.md` for d = D − 1 ((7.20), (D.30)–(D.31); compared by eye only). The counting
    rule N = N⁺/2 + (N⁻ − 1)/2 over the zeros of the even and odd zero-energy solutions ((D.8), (D.9)), used in any dimension.
    N ≥ 1 for every d ≥ 3 by the trial function ρ^(−d/2) ((D.13), (D.15)). N⁺ = 2 and N⁻ = 1 numerically at "many" d from 3 to
    499, then "accepted" (Remarks 93, 94, 99). The remark that its finiteness criterion (D.7) "cannot be applied" at d = 4.
    For D = 4, γ₁ = 0, a reduction to d = 3 and a Sturm-theorem sketch (Remark 95, App. D.2).
  - **Does not contain.** A proof that N⁺ = 2 and N⁻ = 1 for any d, or of N = 1 for d ≥ 4. An error estimate or control for its
    zero counts. A separate argument at d = 4. Chapter 5 says D.1 "proves" the unique eigenvalue, while D.1 gives numerical
    evidence for uniqueness.
- **[GGS09c] González, Guzmán, Sarbach 2009**, "On the instability of charged wormholes supported by a ghost scalar field", PRD 80,
  024023, arXiv:0906.0420 (INSPIRE 822042). Read: the subcritical and critical sections.
  - **Contains.** Abstract: all subcritical and all critical solutions possess one growing mode. In the critical class (Λ = 0,
    zero mode not normalizable) a family f_n of static solutions on [−n, ∞) and the conclusion that the bound state is unique,
    "from the results in Ref. [hApQ95]" (Amann–Quittner 1995, not read: publisher 403). By the printed definitions (ε = 0, γ₁ = 0
    gives Λ = 0) the uncharged symmetric wormhole falls in the critical class; the paper does not say so there.
  - **Does not contain.** D > 4. Property (iii) of f_n prints "x > n" for a family on [−n, ∞), probably a typo.
- **[CPP19] Cremona, Pirotta, Pizzocchero 2019**, GRG 51, 19, arXiv:1805.02602 (INSPIRE 1672046). Says [Gon] (GGS09a) proves
  that the discrete spectrum of the symmetric operator is exactly one eigenvalue; GGS09a states it as an expectation "by
  continuity" for γ₁ = 0 (see `novelty/one_mode_prior23.md`, Disagreements).
- **[Dz13] Dzhunushaliev, Folomeev, Kleihaus, Kunz, Radu 2013**, "Rotating wormholes in five dimensions", PRD 88, 124028,
  arXiv:1309.2448. Read: the "Unstable modes" subsection and a figure caption. **Contains.** For D = 5 with equal angular
  momenta: "the single unstable mode of the static wormhole" (numerical, three-function system); the static zero mode
  (G₂ constant) "is, however, not normalizable"; two unstable modes of the rotating wormhole at J/A = 0.05475. **Does not
  contain.** A count argument for the static case.
- **[S2610] Blázquez-Salcedo et al. 2026**, "Exact rotating wormholes in five dimensions and their exceptional-point
  instability", arXiv:2610.38659 (INSPIRE 3220189; no journal reference yet). Read: abstract, introduction and mode section.
  Repeats the single static unstable mode and the non-normalizable zero mode for D = 5 and cites TS13 for higher dimensions.
  No count argument.
- **[TS13] reread for a mode argument.** A grep of the TeX for nodal, oscillat, Sturm, node, zero mode and zero-energy finds no
  hit. Its stability analysis is numerical (Table I, entry above); it does not say a second negative eigenvalue is excluded.
- *Unavailable.* Amann–Quittner, J. Math. Phys. 36, 4553 (1995), DOI 10.1063/1.530907: HTTP 403, tried once. Weidmann, Lecture
  Notes in Math. 1258, and Simon (in *Sturm–Liouville Theory*, 2005): Springer landing pages only. Kleihaus–Kunz, "Rotating
  Wormholes", Fundam. Theor. Phys. 189, 35 (2017): abstract only. All *(unverified)* beyond their records.

## Type I and type II exponents across D (#44)
Read 2026-12-17 local (2026-12-18 UTC in the raw files). The record with the 74 queries, 16 citation trails, the claim
table and the answers is `novelty/types_across_d44.md`; `novelty/types_across_d44.py` checks it. This section is the
short form, one entry per work in that note's closest-works table. TeX sources were downloaded outside both repositories
and their sha256 sums are in negative-mass-raw `I44-rpi5/sha256_sources.txt`. "Contains" and "Does not contain" refer to
the question of #44 (a type I and a type II exponent across D, a threshold type that changes with D, a wormhole rate
beside γ(D)); the quoted fragments are claim ids of the note's table. No novelty claim is made for anything here.
- **[SL05] Sarbach & Lehner 2004**, "Critical bubbles and implications for critical black strings", Phys.Rev.D 71 026002
  (2005), arXiv:hep-th/0407265 (INSPIRE 655519).
  Read: the arXiv TeX source for #44 (tier 2).
  - **Contains.** A type I lifetime law for critical bubbles in q + 3 dimensions: τ/R₀ ≃ −Γ ln of the distance to the
    critical parameter, Γ = 1/Ω, one unstable mode, Ω a function of q only, Ω ≃ q^1/2 for large q.
  - **Does not contain.** A type II exponent, a Choptuik exponent or a self-similar solution (Choptuik appears once, in
    the acknowledgments). Ω is in units of R₀.
  - Evidence: C67 bub_pert.tex:85: `remains close to the static one obeys the relation $\tau/R_0 \simeq -`; C31
    bub_pert.tex:180: `dimensionless growth rate $\Omega$ does not depend on the parameter`; C32 bub_pert.tex:187:
    `$\Gamma = 1/\Omega$`; C33 bub_pert.tex:192: `$\Omega \simeq q^{1/2}$`; A08 1 lines match
    `Choptuik|self-similar|type[ ~-]?II\b`.
- **[GHMG25] Gundlach et al. 2025**, "Critical Phenomena in Gravitational Collapse", arXiv:2507.07636 (INSPIRE 2944628).
  Read: the arXiv TeX source for #44 (tier 2).
  - **Contains.** A table of the type of threshold per model and per dimension (perfect fluid: 2+1 type I, 4+1 to 6+1
    type II; real scalar field: 2+1 type II); cites SL05 for type I in q + 3 dimensions.
  - **Does not contain.** Exponents in the table, a comparison across D, a statement that the type changes with D. The
    2+1 fluid row is type I only.
  - Evidence: C08 critphen_lrr_maintext.tex:2071: `\citet{SarbachLehner} find type~I critical behaviour in`; C09
    critphen_lrr_maintext.tex:2100: `-- in 2+1 & I & \citep{BouGun21a, BouGun21b}`; C10 critphen_lrr_maintext.tex:2104:
    `-- in 4+1, 5+1, 6+1 & II`; C11 critphen_lrr_maintext.tex:3426: `existence and type of blowup depend on
    dimensionless parameters and on`; C68 critphen_lrr_maintext.tex:2157: `-- 2+1 & II & \citep{PretoriusChoptuik,
    HusainOlivier, JalGun15, JalGun17}`.
- **[LRR07] Gundlach & Martin-Garcia 2007**, "Critical phenomena in gravitational collapse", Living Rev.Rel. 10 5
  (2007), arXiv:0711.4620 (INSPIRE 768973).
  Read: the arXiv TeX source for #44 (tier 2).
  - **Contains.** The type I lifetime law; both types treated; γ at 5+1 (0.424), at 4+1 (0.4131, and the holographic
    prediction 0.409552) and numerical γ and Δ up to D = 14.
  - **Does not contain.** A type I quantity at more than one D, or a comparison of a type I rate with γ(D). Calls the
    0.424 "mass scaling".
  - Evidence: C01 critreview4.tex:485: `{1\over \lambda_0} \ln|p-p_*|`; C02 critreview4.tex:1515: `both type I and type
    II critical collapse in the spherical`; C03 critreview4.tex:1634: `with a DSS critical solution and mass scaling
    with $\gamma\simeq`; C04 critreview4.tex:1635: `0.424$. Birukou et al`; C05 critreview4.tex:1645: `$\gamma=0.4131\pm
    0.0001$`; C06 critreview4.tex:1649: `which had predicted $\gamma=0.409552$`; C07 critreview4.tex:1656: `noninteger
    dimension up to 14`.
- **[DEPPE12] Deppe et al. 2012**, "Critical Collapse in Einstein-Gauss-Bonnet Gravity in Five and Six Dimensions",
  Phys.Rev.D 86 104011 (2012), arXiv:1208.5250 (INSPIRE 1182044).
  Read: the arXiv TeX source for #44 (tier 2).
  - **Contains.** Einstein–Gauss–Bonnet scalar collapse at D = 5 and 6: a radius gap at D = 5, "suggestive of a first
    order transition", and none at D = 6, tied to the dimensionful Gauss–Bonnet parameter.
  - **Does not contain.** A lifetime law or any type I exponent; any D other than 5 and 6.
  - Evidence: C51 GB_Numerical_v2.tex:153: `qualitatively different in five and six dimensions`; C52
    GB_Numerical_v2.tex:153: `suggestive of a first order transition`; C53 GB_Numerical_v2.tex:551: `A radius gap is not
    unexpected given the presence of the dimensionful GB parameter`; C54 GB_Numerical_v2.tex:617: `In 6D things are
    different. There is no evidence of a radius gap`.
- **[FL21] Bourg & Gundlach 2021**, "Critical collapse of a spherically symmetric ultrarelativistic fluid in 2+1
  dimensions", Phys.Rev.D 103 124055 (2021), arXiv:2104.11940 (INSPIRE 1860805).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** One model with both types: the 2+1 perfect fluid is type I for κ ≲ 0.42 and type II for κ ≳ 0.43; its
    type II solution is quasistatic, not self-similar.
  - **Does not contain.** Any D other than 2+1.
  - Evidence: C40 2+1_spherical_fluid.tex:35: `type~II critical phenomena`; C41 2+1_spherical_fluid.tex:39: `for
    $\kappa\lesssim 0.42$`; C42 2+1_spherical_fluid.tex:41: `solution is not self-similar (as in higher dimensions),
    but`.
- **[FL21B] Bourg & Gundlach 2021**, "Critical collapse of an axisymmetric ultrarelativistic fluid in 2+1 dimensions",
  Phys.Rev.D 104 104017 (2021), arXiv:2108.03643 (INSPIRE 1902065).
  Read: title and abstract only, from the INSPIRE record (tier 3).
  - **Contains.** The rotating 2+1 fluid: type I for κ ≲ 0.42.
  - **Does not contain.** Any D other than 2+1.
  - Evidence: B03 abstract of INSPIRE 1902065: `for κ≲0.42, the critical phenomena are type I`.
- **[LD26] Wu 2026**, "Quantum critical collapse in the large $D$ limit", arXiv:2610.20705 (INSPIRE 3215465).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Quantum critical collapse at large D: the mass exponent γ = (D − 3)γ_L, a quantum Lyapunov exponent
    ω_q = D − 2 and a "Type I-like" feature, beside classical type II.
  - **Does not contain.** A classical type I rate, or a table of both exponents against D.
  - Evidence: C44 final_paper.tex:385: `\omega_q=D-2`; C45 final_paper.tex:520: `Type I instead has a stationary or
    time-periodic`; C46 final_paper.tex:524: `This is the Type I-like`; C47 final_paper.tex:710: `\gamma=(D-3)\gamma_L`;
    C48 final_paper.tex:714: `The mass exponent $\gamma$ equals the length exponent only in 4d.`.
- **[QC25] Tomašević & Wu 2025**, "Unveiling horizons in quantum critical collapse", JHEP 04 151 (2026),
  arXiv:2509.03584 (INSPIRE 2966695).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Says that whether quantum critical collapse remains type II, goes to type I with a mass gap or has new
    features "remains under debate".
  - **Does not contain.** A comparison across D; an exponent.
  - Evidence: C43 Draft_long.tex:381: `remains under debate`.
- **[K05] Kol 2005**, "Choptuik scaling and the merger transition", JHEP 10 017 (2006), arXiv:hep-th/0502033 (INSPIRE
  676109).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Type II across D at the merger transition: Δ and γ (4d 3.45 and 0.374, 6d 3.03 and 0.424), M_BH ≃ (p −
    p*)^γ, D* = 10, a call to study various D.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C25 scaling.tex:91: `studying various space-time dimensions $D$ for both systems is`; C26 scaling.tex:94:
    `critical dimension $D^*=10$`; C27 scaling.tex:532: `M_{BH} \simeq (p-p_*)^\gamma`; C28 scaling.tex:534: `\gamma
    \simeq 0.374`; C29 scaling.tex:969: `\room {\bf 4d} & 3.45 & 0.374`; C30 scaling.tex:971: `\room {\bf 6d} & 3.03 &
    0.424`; A04 0 lines match `type[ ~-]?(I|1|one)\b|mass gap|massive|soliton|lifetime|wormhole|boson`.
- **[SO05] Sorkin & Oren 2005**, "On Choptuik's scaling in higher dimensions", Phys.Rev.D 71 124005 (2005),
  arXiv:hep-th/0502034 (INSPIRE 676110).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Type II γ(D) for D ≤ 11 with an extrapolated extremum in 11 ≤ D ≤ 13; γ as a length exponent.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C22 ChoptuikD2.tex:200: `define such that the dimension of length is $[length]\propto`; C23
    ChoptuikD2.tex:204: `decrease in $\gamma$ for $D=11$ but we can not definitely determine`; C24 ChoptuikD2.tex:211:
    `between $11\leq D\leq 13$`; A06 0 lines match `type[ ~-]?(I|1|one)\b|mass
    gap|massive|soliton|lifetime|wormhole|boson`.
- **[BPBKH05] Bland et al. 2005**, "Dimension-dependence of the critical exponent in spherically symmetric gravitational
  collapse", Class.Quant.Grav. 22 5355 (2005), arXiv:gr-qc/0507088 (INSPIRE 687871).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Type II γ(D), 3.5 ≤ D ≤ 14, the fit 0.466(1 − e^(−0.408 D)), a second fit 0.4727 − 1.527/(D − 3), no
    maximum near D = 11.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C15 aug29.tex:68: `0.466(1-e^{-0.408 D})`; C16 aug29.tex:455: `near 0.466`; C17 aug29.tex:461: `with
    $A\sim B\sim 0.466$ and $C\sim 0.408$`; C18 aug29.tex:471: `we do not observe the maximum for the critical exponent
    near $D=11$`; C19 aug29.tex:477: `\beq \gamma = 0.4727 - \left({1.527\over D-3}\right)`; A03 0 lines match `type[
    ~-]?(I|1|one)\b|mass gap|massive|soliton|lifetime|wormhole|boson`; B06 abstract of INSPIRE 687871: `γ ~ 0.467(1 −
    e−0.408D)`.
- **[GCD99] Garfinkle et al. 1999**, "Choptuik scaling in six-dimensions", Phys.Rev.D 60 104007 (1999),
  arXiv:gr-qc/9908044 (INSPIRE 505541).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Type II at D = 6; mass M ∝ (p − p*)^((n − 3)γ).
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C58 ndimchop.tex:108: `scales as $(p - p*)^{(n-3)\gamma}$`; A02 0 lines match `type[ ~-]?(I|1|one)\b|mass
    gap|massive|soliton|lifetime|wormhole|boson`.
- **[BHKVO02] Birukou et al. 2002**, "Scalar field collapse in any dimension", Phys.Rev.D 65 104036 (2002),
  arXiv:gr-qc/0201026 (INSPIRE 581516).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Scalar collapse in any D; says in words that two types of behavior are observed near the transition.
  - **Does not contain.** The words "type I" (A05 = 0); an exponent for the second behavior.
  - Evidence: C63 nd5.tex:97: `Two types of behaviour are observed close to`; A05 0 lines match `type[
    ~-]?(I|1|one)\b|mass gap|massive|soliton|lifetime|wormhole|boson`.
- **[RW18] Rozali & Way 2018**, "Gravitating scalar stars in the large D limit", JHEP 11 106 (2018), arXiv:1807.10283
  (INSPIRE 1684230).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Large D scalar stars, γ = 1/2, "it remains unclear whether" that is the universal exponent; shows
    Bland's trend.
  - **Does not contain.** Type I or a lifetime.
  - Evidence: C12 collapse.tex:207: `implying a critical exponent $\gamma=1/2$`; C13 collapse.tex:209: `it remains
    unclear whether $\gamma=1/2$ corresponds to the universal critical exponent`; C14 collapse.tex:209: `the trend
    towards $\gamma=1/2$`; A07 0 lines match `type[ ~-]?(I|1|one)\b|lifetime`.
- **[XZ26] Xin & Zhang 2026**, "Dimensional dependence of critical phenomena in black hole interiors", arXiv:2611.00829
  (INSPIRE 3221845).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Attributes the exponential fit 0.466(1 − e^(−0.408 D)) to Bland et al. and calls the exponent the
    "horizon-radius" exponent.
  - **Does not contain.** A type I rate.
  - Evidence: C20 new.tex:432: `0.466(1-e^{-0.408D})`; C21 new.tex:432: `horizon-radius`.
- **[AGH11] Alvarez-Gaume & Hatefi 2011**, "Critical Collapse in the Axion-Dilaton System in Diverse Dimensions",
  Class.Quant.Grav. 29 025006 (2012), arXiv:1108.0078 (INSPIRE 921566).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Axion–dilaton collapse, D = 4 to 10, type II exponents.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: B07 abstract of INSPIRE 921566: `in dimensions ranging from four to ten`; A14 0 lines match `type[
    ~-]I\b|lifetime|mass gap`.
- **[AGGSV08] Alvarez-Gaume et al. 2008**, "Critical gravitational collapse: towards a holographic understanding of the
  Regge region", Nucl.Phys.B 806 327 (2009), arXiv:0804.1464 (INSPIRE 783100).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Perfect-fluid collapse in any D, Choptuik exponent computed at d = 5, 6, 7.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: B08 abstract of INSPIRE 783100: `critical gravitational collapse of a perfect fluid in any number of
    dimensions`; A15 0 lines match `type[ ~-]I\b|lifetime|mass gap`.
- **[EXP19] Hatefi & Antonelli 2019**, "On critical exponents for self-similar collapse", JHEP 03 180 (2020),
  arXiv:1912.06103 (INSPIRE 1770477).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Critical exponents of self-similar collapse depend on the spacetime dimension.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C56 main.tex:72: `depend on the spacetime dimension`; A13 0 lines match `type[ ~-]I\b|lifetime|mass gap`.
- **[INF25] Clark & Pimentel 2025**, "Black hole critical collapse in infinite dimensions: continuous self-similar
  solutions", JHEP 11 017 (2025), arXiv:2504.10590 (INSPIRE 2912179).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Infinite-D CSS critical solutions; critical dimensions D = 6 and D = 10.
  - **Does not contain.** Type I beyond one defining sentence.
  - Evidence: C57 Section5-Conclusions.tex:9: `We identified two critical dimensions, $D=6$ and $D=10$`; A11 1 lines
    match `type[ ~-]I\b|lifetime`.
- **[CP26] Clark & Pimentel 2026**, "Gravitational Collapse, Criticality and Universality In Infinite Dimensions",
  arXiv:2612.11918 (INSPIRE 3239686).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Infinite-D universality; γ = 1/k from the growing mode.
  - **Does not contain.** Type I, a mass gap or a lifetime.
  - Evidence: C49 main.tex:161: `\gamma=\frac{1}{k}`; A12 0 lines match `type[ ~-]I\b|lifetime|mass gap`.
- **[FLU26] Clark & Pimentel 2026**, "A Guide to the Critical Collapse of a Perfect Fluid", arXiv:2612.11898 (INSPIRE
  3239746).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** A type II perfect-fluid CSS family over 4 ≤ D ≤ 6; the sonic point changes character near D ≃ 4.58.
  - **Does not contain.** Type I beyond one defining sentence.
  - Evidence: C50 Section6-CommentsonGeneralDimension.tex:10: `reaches $w=0$ at $D\simeq4.58$`; A16 1 lines match `type[
    ~-]I\b|lifetime|mass gap`; B04 abstract of INSPIRE 3239746: `follow the critical branch over $4 \leq D \leq 6$`.
- **[GP12] Golod & Piran 2012**, "Choptuik's Critical Phenomenon in Einstein-Gauss-Bonnet Gravity", Phys.Rev.D 85 104015
  (2012), arXiv:1201.6384 (INSPIRE 1086788).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** EGB at D = 5: both the self-similarity and the mass scaling disappear at small mass.
  - **Does not contain.** A type I exponent.
  - Evidence: C55 R2Choptuik2.tex:53: `Both the self similarity and the mass scaling relation  disappear`.
- **[ST17] Shinkai & Torii 2017**, "Nonlinear Dynamics in the Einstein-Gauss-Bonnet gravity", Phys.Rev.D 96 044009
  (2017), arXiv:1706.02070 (INSPIRE 1603086).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** EGB nonlinear evolutions; says the nonlinear dynamics depends on the dimensionality.
  - **Does not contain.** Type I or type II as terms; a mass gap.
  - Evidence: C62 201707_grqc_resub.tex:37: `how the nonlinear dynamics depends on the dimensionality`; A10 0 lines
    match `type[ ~-]?(I|II)\b|mass gap`.
- **[SUR26] Suryaatmadja 2026**, "Propagation and horizon formation in Einstein--Gauss--Bonnet scalar collapse. I.
  Characteristic conditions, bounds and formation", arXiv:2610.07166 (INSPIRE 3212100).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** EGB scalar collapse, characteristic formulation.
  - **Does not contain.** Type I.
  - Evidence: A18 0 lines match `type[ ~-]I\b`.
- **[EYM17] Maliborski & Rinne 2017**, "Critical phenomena in the general spherically symmetric Einstein-Yang-Mills
  system", Phys.Rev.D 97 044053 (2018), arXiv:1712.04458 (INSPIRE 1643001).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Einstein–Yang–Mills at D = 4: "in the general system type I disappears".
  - **Does not contain.** Any D ≠ 4.
  - Evidence: C59 paper.tex:55: `in the general system type I disappears and`.
- **[CCB96] Choptuik et al. 1996**, "Critical behavior in gravitational collapse of a Yang-Mills field", Phys.Rev.Lett.
  77 424 (1996), arXiv:gr-qc/9603051 (INSPIRE 417159).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Einstein–Yang–Mills at D = 4: type I behavior with the static Bartnik–McKinnon critical solution.
  - **Does not contain.** Any D ≠ 4.
  - Evidence: C64 the2c.tex:91: `exhibits Type I behaviour: the critical solution is the static BK`.
- **[BCG97] Brady et al. 1997**, "Phases of massive scalar field collapse", Phys.Rev.D 56 R6057 (1997),
  arXiv:gr-qc/9709014 (INSPIRE 448088).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Massive scalar at D = 4: both types and their phases.
  - **Does not contain.** Any dimension other than four.
  - Evidence: C65 massive_310897.tex:163: `both Type I and Type II phase`; A17 0 lines match `higher[-
    ]dimension|spacetime dimension|dimensions`.
- **[CS22] Jimenez-Vazquez & Alcubierre 2022**, "Critical gravitational collapse of a massive complex scalar field",
  Phys.Rev.D 106 044071 (2022), arXiv:2206.01389 (INSPIRE 2091242).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Massive complex scalar at D = 4: type I and II by the width of the initial data.
  - **Does not contain.** Any D ≠ 4.
  - Evidence: C60 main.tex:60: `we obtain critical collapse of type type I and II when varying the gaussian width`.
- **[BT01] Bizon & Tabor 2001**, "On blowup for Yang-Mills fields", Phys.Rev.D 64 121701 (2001), arXiv:math-ph/0105016
  (INSPIRE 556625).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** Flat-space Yang–Mills blowup, no gravity; says the mechanism of singularity formation depends on the
    dimension.
  - **Does not contain.** Gravity.
  - Evidence: C61 blow2.tex:45: `The mechanism of singularity formation depends on the dimension`.
- **[QF26] Wu 2026**, "Quantum fate of the Choptuik naked singularity", Phys.Rev.D 114 044092 (2026), arXiv:2606.17135
  (INSPIRE 3169247).
  Read: the arXiv TeX source for #44 (tier 3).
  - **Contains.** States that the Choptuik phenomenon is now understood as type II critical collapse.
  - **Does not contain.** Type I or D.
  - Evidence: C66 draft_v2.tex:360: `This phenomenon is now understood as Type II critical collapse.`.
- **[TS13] Torii & Shinkai 2013**, "Wormholes in higher dimensional space-time: Exact solutions and their linear
  stability analysis", Phys.Rev.D 88 064027 (2013), arXiv:1309.2058 (INSPIRE 1253353).
  Read: the arXiv TeX source for #44 (wormhole side). An earlier entry exists: the entry "Torii & Shinkai 2013" (TS13)
  near the top of this file; this one records only what #44 read.
  - **Contains.** Ghost wormholes in D dimensions: instability growth rates for D = 4 to 11, 20, 50, 100; the time scale
    becomes shorter as n grows.
  - **Does not contain.** Critical-collapse language of any kind; a Choptuik exponent.
  - Evidence: C34 NdimWH_130910rev2.tex:752: `The time scale of instability becomes shorter as $n$ becomes large.`; A09
    0 lines match `critical collapse|critical exponent|critical behavio|type[ ~-]?(I|II)\b`.
- **[SH02] Shinkai & Hayward 2002**, "Fate of the first traversible wormhole: Black hole collapse or inflationary
  expansion", Phys.Rev.D 66 044005 (2002), arXiv:gr-qc/0205041 (INSPIRE 586606).
  Read: the arXiv TeX source for #44 (wormhole side). An earlier entry exists: the entry [SH02] above; this one records
  only what #44 read.
  - **Contains.** Ghost and normal pulses on a 3+1 wormhole: collapse time ∝ E₀^−0.60 and E₀^−0.61, "reminiscent of"
    Choptuik.
  - **Does not contain.** D ≠ 4; a comparison with an exponent.
  - Evidence: C35 wh_main.tex:491: `E_0^{-0.60}`; C36 wh_main.tex:533: `E_0^{-0.61}`; C37 wh_main.tex:535: `critical
    behaviour reminiscent of that found by Choptuik`.
- **[SN26] Shirokov & Nachevsky 2026**, "Binary Ellis-Bronnikov wormholes in 3+1 numerical relativity: mergers, fly-bys
  and gravitational waves", arXiv:2610.13206 (INSPIRE 3213722).
  Read: the arXiv TeX source for #44 (wormhole side).
  - **Contains.** 3+1 binary wormholes: "consistent with a type-I critical solution"; the scaling is not established.
  - **Does not contain.** D ≠ 4; a rate.
  - Evidence: C38 research.tex:476: `consistent with a type-I critical solution`; C39 research.tex:476: `do not
    establish the scaling`.
- **[GGS09b] Gonzalez et al. 2008**, "Instability of wormholes supported by a ghost scalar field. II. Nonlinear
  evolution", Class.Quant.Grav. 26 015011 (2009), arXiv:0806.1370 (INSPIRE 787653).
  Read: the arXiv TeX source for #44 (wormhole side). An earlier entry exists: the entry [GGS09b] above; this one
  records only what #44 read.
  - **Contains.** Nonlinear stability of the ghost-scalar wormholes (decay to a black hole or expansion).
  - **Does not contain.** The word "critical" anywhere in its TeX.
  - Evidence: A01 0 lines match `critical`.
- **[EMS26] Jia et al. 2026**, "Near-extremal critical dynamics driven by a phantom field in Einstein-Maxwell-scalar
  theory", arXiv:2611.00792 (INSPIRE 3221863).
  Read: title and abstract only, from the INSPIRE record (wormhole side).
  - **Contains.** A phantom field driving an Einstein–Maxwell–scalar black hole near extremality; type I logarithmic law
    of the residence time.
  - **Does not contain.** A wormhole; a D comparison.
  - Evidence: B01 abstract of INSPIRE 3221863: `obeys the logarithmic scaling law of Type I critical behavior`.
- **[ELL26] Guvendi et al. 2026**, "Exact scalarization thresholds and onset laws for a nonminimally coupled scalar
  field on the Ellis wormhole", arXiv:2611.00541 (INSPIRE 3221586).
  Read: title and abstract only, from the INSPIRE record (wormhole side).
  - **Contains.** A probe scalar field on a fixed Ellis wormhole: exact threshold spectrum.
  - **Does not contain.** A collapse threshold or a backreacted wormhole.
  - Evidence: B02 abstract of INSPIRE 3221586: `on a fixed Ellis wormhole background`.
- **[HC00] Hawley & Choptuik 2000**, "Boson stars driven to the brink of black hole formation", Phys.Rev.D 62 104024
  (2000), arXiv:gr-qc/0007039 (INSPIRE 530431).
  Read: title and abstract only, from the INSPIRE record (tier 3).
  - **Contains.** Type I critical solutions of a boson star plus massless scalar in spherical symmetry.
  - **Does not contain.** A D comparison in the abstract.
  - Evidence: B09 abstract of INSPIRE 530431: `We construct Type I critical solutions dynamically by tuning a
    one-parameter family of initial data composed of a boson star`.
- **[L2010] Hatefi & Kuntz 2020**, "On perturbation theory and critical exponents for self-similar systems",
  Eur.Phys.J.C 81 15 (2021), arXiv:2010.11603 (INSPIRE 1824435).
  Read: title and abstract only, from the INSPIRE record (tier 3).
  - **Contains.** Axion–dilaton critical collapse (continuous self-similar solutions).
  - **Does not contain.** Type I; a comparison across D.
  - Evidence: B10 abstract of INSPIRE 1824435: `Gravitational critical collapse in the Einstein-axion-dilaton system is
    known to lead to continuous self-similar solutions`.
- **[NDF99] Villas da Rocha & Wang 1999**, "Gravitational collapse of perfect fluid in N-dimensional spherically
  symmetric space-times", arXiv:gr-qc/9910109 (INSPIRE 509323).
  Read: title and abstract only, from the INSPIRE record (tier 3).
  - **Contains.** N-dimensional spherically symmetric spacetimes; FRW-like perfect-fluid solutions joined to model
    collapse.
  - **Does not contain.** A critical threshold, either type.
  - Evidence: B05 title of INSPIRE 509323: `N-dimensional`; B11 abstract of INSPIRE 509323: `As an application, all the
    Friedmann-Robertson-Walker-like solutions for a perfect fluid with an equation of state`.
