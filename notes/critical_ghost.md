# Ghost-field thresholds and Choptuik critical collapse: is it "the same coin"?

Literature check, October 2026 (branch `lit/critical-ghost`). The question is whether the knife-edge of the ghost-scalar
(Ellis) wormhole, which collapses to a black hole if perturbed one way and expands if perturbed the other way, is related
to Choptuik's threshold between dispersal and black-hole formation. The two systems are "sister equations": gravity plus a
massless scalar, with the sign of the scalar's energy flipped. Bondi, Gleiser–Dotti, the phantom stars and the mass bound
are in `notes/literature.md` and the phase RESULTS files and are not repeated here.

Follow-up: [`bh_to_wormhole.md`](bh_to_wormhole.md) works out when a black hole's horizon becomes a wormhole throat
(the sign of the energy flux through it), the Roberts family's horizons, and why a small ghost admixture fades out at
Choptuik's threshold.

Status words: **literature** (with a reference); **checked here** (by hand or sympy; scripts in the appendix);
**argued** (a derivation sketch, not a proof); **conjecture**; **unverified** (a reference detail I could not confirm).
Most papers were read through arXiv/ar5iv pages via a summarizing fetch tool, not byte-for-byte. Quoted numbers are the
papers' own.

## Summary

**The wormhole threshold is a known critical phenomenon, of type I.** The static wormholes supported by a massless ghost
scalar have exactly one unstable mode. González, Guzmán and Sarbach proved this for the asymmetric members (γ₁ ≠ 0) and
argued the reflection-symmetric one by continuity [GGS09a]; Cremona, Pizzocchero and Sarbach treat the symmetric one by a
Sturm argument [CPS20]. For the symmetric member it is now **proved** in every D ≥ 4
([`wormhole_largeD/one_mode.md`](wormhole_largeD/one_mode.md)). It also
holds numerically in every dimension computed (n = 4–11, 20, 50, 100) [TS13], and for the charged family (proven for most
members) [GGS09c]. Shinkai and Hayward's
2002 evolutions [SH02] already measured scaling at the threshold, although they did not call it type I:
- the black-hole mass tends to a finite value, M ≈ 0.30 a (a = throat radius);
- the expanding branch tends to a Hubble rate H ≈ 1.1/a;
  **Update from #211:** [SH02]'s H is the exponent of a fit r/a = 1 + b₄exp(H(τ − b₅)) to the throat's departure
  (H = 1.19, 1.13, 1.12 as the amplitude falls; their source, read in #211's review). It approaches the linear rate
  1/(0.846a) = 1.18/a. It is not shown to be a de Sitter rate; #213 asks what the expansion becomes.
- the collapse time grows like 0.60 ln(1/E₀) in their null coordinate.

That last number is what type I scaling predicts from the single unstable mode. The mode's e-folding time is 0.846 a
[GGS09a, TS13], and converting to their null coordinate x⁻ = (t − l)/√2 gives 0.846/√2 = 0.598 (**checked here**; neither
paper makes this comparison). Shinkai and Torii found the same finite-mass behaviour in 5 and 6 dimensions and in
Einstein–Gauss–Bonnet gravity [ST17]. Nobody had done a careful bisection, and the published threshold masses disagreed:
0.30 a [SH02] against 0.22 a [GGS09b]. *Update from #40 and #41:* the bisection is done (§1.3), and the settled mass here is
0.2231 a, [GGS09b]'s value; [SH02]'s 0.30 a is not reproduced. The 3+1 runs of [SN26] (massive throat, two amplitudes) follow the lifetime law
τ ln(1/ε) but, in their words, "do not establish the scaling".

**Choptuik's threshold is type II, and in the massless normal + ghost model the two live in different sectors of initial
data.**
- Choptuik's critical solution has a regular centre, is self-similar and carries no scale.
- The wormholes have two asymptotic ends and a throat, which sets their scale.
- Static solutions of any mixture of massless normal and ghost scalars cannot have a regular centre (**argued**, by Gauss's
  law, §2.4). So the regular-centre sector has no static (type I) critical solution.
- Initial data with a regular centre cannot evolve smoothly into two-ended data: a throat needs Misner–Sharp mass r/2 > 0,
  and the one exact model of wormhole formation passes through a (weak) singularity [Mae09].

A *pure* ghost field has no black-hole threshold at all. In the numerical relativity runs it always disperses
[CCP26, NRM12], and a Misner–Sharp monotonicity argument forbids trapped surfaces while the centre stays regular (§2.1,
**argued**).

**Inside the normal + ghost model, Choptuik's solution is unchanged (argued, §2.3).**
- Since T is quadratic in each field, the ghost field's coupling can be rescaled away except for its sign. So a "ghost
  fraction" is not a parameter of the equations.
- Choptuik's solution embedded in the normal field is an exact solution for either sign.
- To linear order the ghost-sector perturbations are test fields on Choptuik's background. That is the same problem as the
  imaginary-part perturbations of a complex scalar, which all decay apart from a symmetry mode [GMG96, LRR07]. So
  ghost admixture should be irrelevant at Choptuik's threshold: the same γ and Δ. No evolution has tested this. The
  linear premise is now numerical evidence at D = 4–70.5 (choptuik-large-d notes/GHOST_ADMIXTURE.md;
  [`wormhole_next.md`](wormhole_next.md)).

**What links the two sectors in the literature, and what does not.**
- No paper found connects Choptuik's solution to the wormholes, and none fine-tunes normal + ghost data. The 2025 review
  of critical collapse does not mention ghosts or wormholes [GHMG25].
- No paper found studies critical collapse in a σ-model with a Lorentzian target. Brans–Dicke with ω < −3/2 is such a
  model, and Liebling and Choptuik explicitly left it unexplored [LC96].
- The only continuous families of exact solutions that pass from the normal to the ghost sign are two:
  - the static Fisher → Schwarzschild → anti-Fisher/Ellis family, parametrized by the signed scalar charge [BFZ11];
  - the self-similar Roberts family, which runs from black hole, through critical, dispersal and Minkowski space, to
    ghost wormhole formation ([Mae09]; sign structure **checked here**).
- Both families cross between the signs at *zero field* (vacuum), not at a threshold. Their normal-side members are not
  true critical solutions (a continuum of unstable modes [BFZ11, Fro97]).

**Verdict on "the same coin".** The sister-equation relation is exact: the ghost model is the normal model with φ → iφ. It
maps the static and the Roberts families into each other. It has no real image of Choptuik's echoing solution. The two
thresholds share a mechanism, a single unstable mode giving a codimension-one boundary with a black hole on one side. But
they are two different saddle points of one dynamical system (type II with a regular centre, type I with a throat), not one
threshold seen from two sides.

The places where a real connection could still exist, all untested:
- self-similar solutions whose fields *boost* in the Lorentzian target, the analogue of Hirschmann–Eardley's
  phase-rotating solution;
- the Brans–Dicke ω < −3/2 model;
- the outcome map of regular-centre normal + ghost data, where transient throats have been seen [NRM12].

## 1. Wormholes supported by a ghost massless scalar

### 1.1 Linear instability: one unstable mode

| system | result | ref |
|---|---|---|
| Static spherically symmetric wormholes of a massless ghost scalar, the full 2-parameter family (throat radius, product of the asymptotic masses) | **Exactly one** exponentially growing mode: proven for γ₁ ≠ 0, where the operator is factorized with the zero mode 1/Ψ₀ and a nodal argument gives exactly one bound state; for γ₁ = 0 that zero mode is not normalizable, a Rayleigh–Ritz bound gives a bound state and uniqueness is asserted by continuity (the symmetric case is proved in every D in `wormhole_largeD/one_mode.md`). Time scale T = τ/r_throat, τ the proper time at the throat, T = e^{2γ₁ arctan γ₁}/(√(1+γ₁²) β) in the units b = 1, γ₀ = 0: 0.846 (γ₁ = 0), 0.758 (1/2), 0.675 (1), 0.618 (2), 0.608 (2.5), 0.594 (5), 0.5897 (10) → 0.58835 (γ₁ → ∞). Both rows of Table I are reproduced at 32 values to their 3 digits (`ellis_efold.md`, #151, #163). The limit is 1/β̂ = 0.588351 from [GGS09a]'s own limit equation, solved from the TeX ([GGS09a] print 0.588); the table's 0.590 is T at γ₁ ≈ 8–10 rounded, and T falls like γ₁⁻² to 0.58835 (numerical evidence) | [GGS09a] |
| Same, in n = 4…11, 20, 50, 100 spacetime dimensions | One negative ω² in every n. ω²a² = −1.397, −2.985, −4.687, −8.290, −12.044 (n = 4, 5, 6, 8, 10); −31.6, −91.3, −191.3 (n = 20, 50, 100). Faster in higher n | [TS13] |
| Charged (Maxwell + ghost) wormholes, 4-parameter family | Exactly one growing radial mode, proven for sub-critical and critical members ([GGS09c] IV.A, IV.B). For super-critical members the evidence is numerical and gives no count: [GGS09c] follows one root, real (growth rate β) below ν* ≈ 0.55 and complex (β + iω) above it at γ₁ = 0, from a one-term fit of the throat amplitude (IV.C) and a one-root matching (IV.D); it states no second mode, zero mode or merger (#173). For supercritical members [BGKKN25] finds two purely imaginary unstable radial modes at small mass, one from a zero mode; they merge at a critical mass and charge and continue as "two modes that possess the same imaginary part but opposite real parts", whose imaginary part tends to zero toward the extremal Reissner–Nordström limit. It calls these wormholes "not yet fully radially stable". For subcritical members the instability "does not seem to completely vanish as long as M/r_T<1" [BGKKN26]. [BGKKN25] says its bifurcation "has not been observed in" [GGS09c]; the complex eigenvalue of [GGS09c] above ν* is consistent with the pair (inference, #173) | [GGS09c], [BGKKN25], [BGKKN26] |
| Ghost scalar with a potential: Ellis–Bronnikov and an AdS wormhole | Ellis–Bronnikov: a unique bound state; the asymmetric case also has a zero-energy mode growing linearly in t (a move along the family). AdS wormhole: exactly one unstable mode | [CPS20] |
| All static V = 0 scalar-vacuum solutions, both signs | All unstable under spherical perturbations: Fisher (normal; solutions for *every* ω² < 0), anti-Fisher branches A, B and wormhole branch C. Branch A tends to Schwarzschild and its instability fades there | [BFZ11] |
| Phantom with a specific potential (M-AdS wormholes, "black universes") | Unstable; the c = −1 black universe, whose horizon sits at the area minimum, decays only for data with c₂ = 0 (#248, below). **Update from #212:** the black universes form a one-parameter family (throat radius b as the unit). Each of 19 members tested, c = −10 … −0.01, has exactly one growing radial mode, with rates 0.09 … 1.17 per b. The single member c = −1, whose horizon sits at the area minimum, has none, so the exception is one member, not an open set. As c → −1 from either side the rate tends to the surface gravity κ = 2/π per b, not to zero: a knife edge (numerical evidence, `black_universe/README.md`; c ≤ −1 rechecked by the coordinator). M-AdS wormholes: not recomputed. **Update from #223:** with the sources of [BW22] (Simpson–Visser metric, phantom scalar and magnetic NED field) and [BBS12] (Maxwell field), growing radial modes at 54 of 55 members (16 black-bounce members m = M/a = 0 … 10, 35 magnetic black universes on three slices, 4 zero-charge members); the exception is the c = −1 member at zero charge, which a Maxwell field destabilizes (W = 3.8e-3 at q = 0.1). Complex-conjugate growing pairs at S m = 0.2, 0.3 and at one magnetic member, and a second, exponentially weak real mode at 0.55 ≤ m ≤ 3 and at every q > 0 tested (numerical evidence, these sources only; `black_universe/README.md`, #223). **Update from #217:** in a double-null evolution with the potential, along the member plus A times its growing mode, the threshold A*ₕ converges at second order and the lifetime slope equals 1/W at c = −0.3 and −1.5 (to 1.6e-4 and 1.0e-4; numerical evidence, `black_universe/evolution.md`). At c = −1, where #212 and #223 count no mode, the same code shows a lifetime law with slope 1/κ (to 2.4e-4), while the 1D master equation decays; #232 asks why. **Update from #218:** polar ℓ = 1 and 2 (numerical evidence, real W in [0.01, 8] per b): no growing mode at any of the 20 black universes tested (c = −10 … −0.01, including c = −1) nor at the Ellis wormhole (there by positivity of the master potentials, checked symbolically); complex growth rates not searched (#242). M-AdS wormholes (c > 0, Dirichlet at the AdS end): exactly one growing radial mode at each of 12 values, c = 1e-4 … 10, rates 1.182 … 15.22 per b, W² → the Ellis value as c → 0⁺ (`black_universe/polar.md`).  **Update from #232:** the c = −1 "none" holds only under #212's horizon condition (Y = 0 on the horizon). With Y regular and nonzero there, the linear double-null response grows at κ (Y_h ∝ e^{κv}, numerical evidence; the regular branch exists at c = −1 alone, checked symbolically in the review), so the exception holds only against waves incident on an unperturbed horizon. **Update from #248:** they are free. The growing coefficient c₂ = ∂_V δr on the horizon is a free number of regular Cauchy data on a slice through the horizon, and the growing solution is smooth across the bifurcation surface and into the interior. So at c = −1 the linear problem has a growing direction of rate κ, and the member decays only for data with c₂ = 0, which include data supported away from the horizon (checked symbolically and numerical evidence, `black_universe/horizon_sector.md`; a full slice to spatial infinity with δM_ADM = 0 is not yet constructed). | [BKZ12], #212, #223, #217, #218, #232, #248 |
| Rotating 5D Ellis wormholes, equal angular momenta J₁ = J₂ | Rotation adds a second unstable mode, the descendant of the static wormhole's non-normalizable zero mode [BGKKKN26]. The two merge at \|J\|/A = 0.10063 for symmetric wormholes and at 0.1381 for a non-symmetric family (\|a₋∞\| = 1) [DFKKR13]. [DFKKR13] found no unstable mode beyond the merger "within the type of modes investigated" and concluded that rotation "may stabilize wormholes" if "no new unstable modes of a different type appear"; its abstract says the static mode "vanishes when the angular momentum exceeds some critical value". [BGKKKN26] (exact background, symmetric family only, cohomogeneity-one gravitational sector) puts the merger at 0.100628 and follows the pair past it as ω± = ±ω_R + iω_I, ω_I > 0: an oscillatory instability, "not stabilization". It says [DFKKR13] "correctly located the merger" but could not follow the modes past it. ω_I A^{1/3} falls to order 10⁻⁶ toward the extremal Myers–Perry limit \|J\|/A = 0.5, consistent with ω_I ∼ (\|J\|/A − 0.5)⁶, and the symmetric wormholes are linearly unstable in that sector. A is the throat area; the printed \|J\|/A need 4πG = 1, which neither paper states (recomputed from the exact solution, #152) | [DFKKR13], [BGKKKN26] |
| Slowly rotating 4D Ellis–Bronnikov wormholes, radial modes to second order in J | No first-order term. For every C studied (C = 0 to 1.4) the second-order correction weakens the static mode, which reaches zero at J_c, "about 50 % or less" of the limiting value J/A → 1/(8π) of extremal Kerr (A the throat area). A second unstable mode grows out of a static zero mode, and the two cross at J/A ≈ 0.013, "slightly above 30 %" of the limit, for C = 0 to 0.2. The authors do not follow the modes past the crossing, which "is indicating a deficiency of the applied quadratic approximation", and conjecture that they "merge and disappear" [ABKK23, ABKK24]. Later papers by overlapping authors find that the charged analogue continues as a pair (row above), say the rotating fate "can only be confirmed by a non-perturbative study" [BGKKN25], and conjecture that the 4D radial instability "will therefore be relaxed for fast rotation" [BGKKN26] (#164) | [ABKK23], [ABKK24], [BGKKN25], [BGKKN26] |
| Neutron star with a wormhole core (ghost with quartic coupling) | Linearly unstable | [DFKK13] |

Three remarks.
- The n = 4 entries agree: 1/√1.397 = 0.846 (**checked here**). #151 recomputes them by three methods: β² = 1.39705243,
  T = 0.846045 (`ellis_efold.md`).
- [GGS09a]'s proof uses the device of this repo's `phase2/dg_proof`: a static zero mode 1/Ψ₀ and its nodes count the bound
  states. The Dotti–Gleiser and GGS operators are different, but the one-mode theorem has the same structure.
- *Added by the coordinator:* the one-mode statements above concern radial perturbations. For the uncharged
  Ellis–Bronnikov family [BGKKN26] Sec. 5.1.2 reports that "the fundamental l=2 b_2 branch becomes unstable for
  M/r_T⪆0.3", a nonradial polar instability (#164).

*Large n (remark, my fit to three points of [TS13]):* |ω²|a² ≈ 2n − 8.6 for n = 20–100, so the growth rate rises like
√(2n)/a. Derived since in [`wormhole_largeD/`](wormhole_largeD/README.md): |ω²|a² = 2(n − 3) − 4 ln 2 +
(π²/3 + 4 ln²2)/(n − 3) + O(n⁻²), the third term's closed form identified numerically.

### 1.2 Nonlinear fate

- **[SH02]** (4D, dual-null code, both universes): Gaussian pulses of the ghost *or* a normal massless field. The throat
  "suffers a bifurcation of horizons." It explodes into an inflationary universe or collapses to a black hole, according
  as the total input energy E₀ is negative or positive. Normal-matter pulses (E₀ > 0) always give a black hole.
- **[GGS09b]** (4D):
  - Positive amplitude gives collapse to Schwarzschild.
  - Small negative amplitude, ε_c ∈ [−0.04, 0), gives expansion.
  - A *second* collapse window, ε_c ∈ [−0.09, −0.05], lies on the negative axis. It was scanned in steps of 0.01, with no
    bisection.
  - The expanding throat grows exponentially, with e-folding time → 0.85 as ε_c → 0, "in good agreement with perturbation
    theory". No apparent horizon forms there, and the scalar field near the throat grows.
  - *Update from #42* (`wormhole_evolution/second_window.md`, 2026-12-17; *numerical evidence*): the double-null code has no
    second collapse window on the expanding side in the three families tried. The families are S (the ghost pulse mirrored
    with odd parity), O (one-sided) and S1.5 (S with x_c = 1.5), 150 amplitudes each, |A| = 1e-3 … 1 on both signs, at h = 0.01
    and 0.005. Every A < 0 collapses and every A > 0 expands, with one change of fate between A = -1e-3 and +1e-3; the late
    check (31 members per family and h) finds no trapped cell after an expansion and no anti-trapped cell after a collapse.
    These are not [GGS09b]'s data (time-symmetric Cauchy data with a perturbed areal radius), so the result neither confirms
    nor refutes their window. Not scanned: |A| < 1e-3 and |A| > 1. Their data are not run here.
- **Update from #213** (this repository, `wormhole_evolution/expansion.md`; *numerical evidence* except where marked; two
  resolutions, and a second code in the coordinator's review):
  - Run: a symmetric two-sided ghost pulse above threshold, followed along the throat (the diagonal) to t = 283 (D = 4) and
    141 (D = 5).
  - Horizons: an anti-trapped region contains the throat from the departure on, and no trapped region forms.
  - The throat's rate H = d ln r/dτ rises without a plateau: H/W = 1.23, 1.95, 2.75 at r/a = 10, 25, 50 (D = 4).
  - 1/H is linear in proper time: H = k/(τ_s − τ) with k = 2.0000 at D = 4 and 3.99 at D = 5. r and the curvature
    scalars R and K scale as (τ_s − τ)⁻² over the range reached. This is growth without a constant H, not a de Sitter rate.
    τ_s is an extrapolation: the last cell is at τ_s − τ = 0.31.
  - [SH02]'s H ≈ 1.1/a: the least-squares exponent of ln(r/a − 1) over r/a ≤ 10 is 1.14 to 1.16/a, a window average of a
    rate that keeps rising.
  - [GGS09b]'s "no apparent horizon" agrees with no trapped cell. The marginal contours r₊ = 0 and r₋ = 0 bound the
    anti-trapped region, and the right one leaves the grid.
  - On the mirror-symmetric throat w̄ = (1 − n)/(1 + n) at every time (*proved*: the gradient is purely radial). A stiff or
    de Sitter reading of the end state cannot be made at this observer.
- **[DHNS09]** (zero-mass Armendáriz-Picón wormhole, normal Φ and ghost Ψ shells):
  - A positive-energy pulse gives collapse.
  - The sign of a Ψ pulse decides the outcome.
  - The delay before collapse "becomes longer and longer" as the amplitude falls.
  - No scaling law is given.
- **[ST17]** (n = 4, 5, 6 GR and Einstein–Gauss–Bonnet, dual-null):
  - The same two fates occur.
  - The final black-hole mass "does not depend on the injected energy", which they call "a critically formed minimum mass".
  - Near threshold a temporary trapped region of constant radius appears, and the authors *guess* "first-order transition".
  - In EGB the energy threshold becomes nonzero and rises with α_GB and n.
- **Recent:**
  - [Kai26] evolves Ellis–Bronnikov and quantum-corrected Schwarzschild wormholes: same expand/collapse dichotomy, no
    fine-tuning.
  - [Shi26a] (3D, single-author preprint) gets a collapse with ℓ = 2 gravitational waves and a "phantom bounce", from two
    runs. The collapse run scales the phantom stress-energy by 1/2 (Sec. II); the unperturbed run expands. [SN26] says the
    bounce and horizon shedding are artifacts of that halving.
  - [SN26] (3+1 numerical relativity, adaptive mesh; massive Ellis–Bronnikov throat, m/a = 1/2; v2, 24 Oct 2026):
    - one exponential mode, proper-time e-folding time T = τ α_th/R⋆ = 0.76–0.77 (α_th the throat lapse, R⋆ the throat
      radius: the same T as [GGS09a]'s, their γ₁ = m/a = 1/2) measured against its linear 0.7584; recomputed here as
      0.758357 (#151);
    - ε = ±10⁻², ±10⁻³: the outward perturbation collapses and the inward one inflates; each ±ε pair's radii cross at an
      ε-independent t× ≃ 13.0 (units of the drainhole mass parameter m);
    - horizons form at t = 11 and 25 for ε = +10⁻² and +10⁻³: lifetime ≈ τ ln(1/ε), a decade costing 11–12 M;
    - horizon radius at formation 3.88 and 3.81 against R⋆ = 3.89 M.
  - [SN26b] (4D, 3+1 numerical relativity; rotating Ellis–Bronnikov drainholes, C = 1; v2, 6 Nov 2026; angular momentum as
    a percentage of its extremal value A/8π, A the throat area, G = c = 1):
    - rotation slows the collapse: the areal radius's e-fold time rises from 5.4 (static) to 13.3 at 24 %; the fitted rate
      extrapolates to zero at 32 %, which [SN26b] sets beside "the zero of their second-order rate for this family (33 % on
      this axis)"; the 32 % is an extrapolation and not a measured endpoint;
    - no source prints 33 %. From the tables of [ABKK23], [ABKK24], the C = 1 zero of the main mode is 41.9 % of 1/(8π) with
      the printed static throat area, and the crossing of the two modes at C = 0.2 is 33.0 % (#164; recomputed in
      negative-mass-raw `I164-mac`). So [SN26b]'s 33 % matches the C = 0.2 crossing, not the C = 1 zero, unless it uses an
      area or a convention that the sources do not print;
    - [SN26b]'s summary of the perturbative papers uses words they do not contain ("nearly symmetric", "beyond the reliable
      range", "oscillating growth", "only in the extremal limit"); the sources' own words are in §1.1 (#164);
    - the 28.8 % and 33 % models expand instead; the direction depends on the effective perturbation, and the authors say this
      shows growth "without identifying a second eigenmode";
    - at 81 % (D90) no growing departure through t = 150, about 28 static e-folding times, at three resolutions; D75 and D80
      likewise over shorter intervals. The authors call this "evidence of prolonged radial stability" under the numerical
      perturbations present, and say the runs "bound growth only over that span";
    - only axisymmetric data and only C = 1 were evolved; the perturbative mode crossings they compare with concern C ≤ 0.2,
      and the perturbative τ is a linear mode in Killing time while theirs is a fit of the nonlinear areal radius;
    - v1 (21 Oct 2026) said "no evidence of instability"; v2 drops it (#152);
    - *Added by the coordinator:* the paper also notes that above about 29 % the throat's equator lies inside an ergoregion,
      and that horizonless rotating objects with an ergoregion are generically subject to a slow nonaxisymmetric instability,
      which axisymmetric runs cannot show.

### 1.3 Has the boundary been treated as a critical phenomenon?

Yes, by [SH02], and partly by [GGS09b], [ST17] and [SN26]. Nobody did it with the standard protocol: bisection to p* in a
generic family, the lifetime against ln|p − p*|, and comparison with the linear growth rate.

**Update from #40:** the protocol has now been run in this repository, for families that pass through the static wormhole.
- What was run (`wormhole_evolution/threshold.md`):
  - a ghost pulse mirrored on both null rays (S), and on one ray (O);
  - p* by bisection at three h;
  - T against ln(1/|p − p*ₕ|).
- For S and O the slope is 1/W. Over [1e-9, 1e-4] it is within 7e-6, 3e-5 and 5e-4 at D = 4, 5, 6, the larger of the two codes'
  deviations (the D = 4 figure is the first code's refit, −6.3e-6; the second code's is −2.6e-6). The deviation falls with each halving of h,
  by 2.7 to 5.4 per halving in the second code: near second order, not exactly h² (Paper V's check, 2026-11-27).
- The coordinator's review confirms this with a second code that shares only the field equations (`threshold_check.py`).
- Over [1e-11, 1e-3] the D = 6 slope is 0.5 % low, because the lifetime is not yet logarithmic above 1e-5 there.
- p*ₕ ∝ h² and the continuum p* is 0. So these families test the linear rate in a nonlinear code, not that generic data
  approach the wormhole.
- A generic one-sided family (G, with a fixed normal pulse added) gives slopes 6 %, 38 % and 115 % above 1/W at D = 4, 5, 6.
  Its throat drifts off the line where the lifetime is read, and the cause is open (#225, #42). All *numerical evidence*.
- **Update from #225** (`wormhole_evolution/throat_locus.md`; *numerical evidence*; the coordinator's review reproduced
  the analysis and the stall member's e-fold):
  - At D = 4 the cause is the observer. In the proper time of the minimum-r locus, G's slope is 0.8495 (+0.4 % over 1/W).
    That is the e-fold of the static member at the stall: γ₁ = 0.048, r_th = 1.0028 a, no normal charge,
    T(γ₁) r_th = 0.847.
  - A planted drift of 0.1 makes the diagonal read +7.8 %.
  - At D = 5 the throat radius grows during the stall (1.07 to 1.20 a). The mode's rate follows W/r_th(t), so the
    series' slope (+21 %) averages over a drifting member.
  - *Update from #324* (`wormhole_evolution/departure_lifetime.md`; *numerical evidence*): G's lifetime read as the departure time of its
    mode (deviation ε of the tuned throat, from pairs at two δ by linearity). At D = 4 the slope over e = 3–11 is 0.8492 (#225: 0.8495)
    and the level lifetime is τ_dep + 2.046; at D = 5 the slope in windows of two decades is r_th(τ_dep)/W within −0.8 … 0.0 %; at
    D = 6 within −1.1 … +2.2 %, with r_th(τ_dep)/W growing from 0.54 to 1.05 over e = 3 to 11. With the deviation ε r_th the D = 6 slope
    is 3.4 … 5.6 % higher because the threshold grows with the throat. The pair means carry the mode at their roundoff offset (c = 0.47 …
    1.44 at D = 6), as #393 found at D = 5.
- **Update from #255** (`wormhole_evolution/throat_drift.md`; *numerical evidence*; the coordinator's rerun gives the same
  48 verdicts):
  - At D = 5 the tuned state's throat radius grows at a speed that approaches ṙ∞ = 0.026 a per unit proper time at B = 0.1
    (D = 4: at most 0.0013).
  - The threshold scales as B² (p*ₕ ∝ B^2.04), but r_th − 1 scales as B^2.6 to B^2.9 and ṙ∞ as |B|^3.16. Post hoc, the latter is close
    to an odd power, which no expansion in B² gives.
  - The throat stays quasi-static (ρ_g within 4e-3 of a static throat's) and is not driven by the normal flux or the unstable
    mode. The cause is not established.
  - *Update from #272* (`wormhole_evolution/ellis_spectrum.md`; *numerical evidence*, the zero modes *checked symbolically*):
    - The symmetric wormhole's linear spectrum beyond the unstable mode has no pole near the transient's rate κ (0.495 at D = 5,
      0.244 at D = 4). The zeros it has decay at rates 2.6 to 5.7.
    - The late linear response of the throat radius is a power law. At D = 4 the shift saturates and the speed falls as t^−3; at
      D = 5 the speed is nearly constant and falls as t^−0.2, from a double pole with a logarithm at W = 0.
    - So the fitted κ is the local exponent of a tail. No Jordan block exists: the zero modes' secular partners are unbounded.
    - ṙ∞/E_net varies by a factor of 5 over B = 0.02 to 0.1, so the D = 5 speed is not linear in the injected energy.
  - The expanding member A = 0.05, run to X = 160, is class FT with k = 3.9957 at two h.
- **Update from #230** (`wormhole_evolution/throat_scaling.md`; the coordinator's review checked the closed form at n = 2 in its
  own forms): the late state of the symmetric expanding throat is a closed-form solution of the field equations with the sphere term
  dropped (*checked symbolically*): rⁿ = x⁺ + x⁻, φ = A arcsin((x⁺ − x⁻)/(x⁺ + x⁻)), H = k/(τ_s − τ) with k = 2/(nA² − n − 1) and
  |ρ|/H² = n²A²/2. A is the field's step across the throat.
  - With A = (2/π)φ_∞ of the static wormhole (hypothesis H1, not derived), k = 2(n − 1): 2, 4, 6 at D = 4, 5, 6. So #213's conjecture
    is now *conditional* on H1.
  - D = 6 (new run, h = 0.003): k_fit = 5.998 to 6.000. D = 4 to τ_s − τ = 0.155: τ_s = 17.89022, k = 2.00000.
  - A step b added to the field's end value moves k as the formula says (0.64 to 12.6 at D = 4, 5, 6, to 2e-4, *numerical evidence*).
    So the exponent is a property of the field's total step, not a universal constant.

**What [SH02] measured** (their eq. 3.5, Tables I–II):
- Ghost pulses: e^{x_H⁻ − 3} ∝ E₀^{−0.60}. Normal pulses: E₀^{−0.61}. Here x_H⁻ is the null coordinate where the final
  horizon forms.
- Amplitudes c_a = 10⁻¹…10⁻⁴ (ghost) and 0.5…10⁻² (normal).
- As E₀ → 0, M → 0.30 a for both kinds of pulse (M/a = 0.296 at E₀/a = 4.4×10⁻⁵).
- On the expanding side, H → 1.1/a.
- They describe this as "a new kind of critical behaviour reminiscent of that found by Choptuik".

**Reading it as type I (checked here, from their numbers).** Type I theory gives a lifetime of −(1/λ₀) ln|p − p*| + const,
where λ₀ is the single growing rate of a static critical solution [GHMG25, Sec. II D, eq. 20].
- The threshold is at E₀ = 0 for this family.
- E₀ is linear in the ghost-pulse amplitude (E₀/a = 4.4×10⁻⁵, 4.4×10⁻⁴, 4.3×10⁻³ for |c_a| = 10⁻⁴, 10⁻³, 10⁻²).
- E₀ is quadratic in the normal-pulse amplitude (6.86×10⁻⁵ → 1.71×10⁻³ for a fivefold amplitude). So in both cases
  p − p* ∝ E₀. This is consistent with the normal field's first-order perturbation decoupling from the metric (T is
  quadratic in it), and it explains why the two exponents agree.
- SH's coordinates are x^± = (t ± l)/√2 [SH02, eq. 2.26], so near the throat Δt = √2 Δx⁻.
- Their 0.60 therefore means 1/λ₀ = 0.60·√2 a = 0.85 a. The linear e-folding time is 0.846 a [GGS09a; TS13].
- The local slopes of their Table I (0.63 and 0.59 per e-fold in x⁻) bracket this. Their exponent carries two digits, so
  the agreement is at the percent level.

Two more details fit the same picture:
- the expansion rate on the other side tends to the same rate ([GGS09b]: e-folding → 0.85);
- [SH02]'s H ≈ 1.1/a is close to 1/(0.846 a) = 1.18/a.

**Later measurements** (none is a bisection):
- [SN26], Sec. IV H: the static throat is "consistent with a type-I critical solution"; its two amplitudes "show both
  type-I signatures but do not establish the scaling" (time scaling τ ln(1/ε) and a mass gap). Its horizons form at
  0.98–1.00 R⋆, a massive throat, so not comparable with 0.30 a or 0.22 a. Its linear e-folding time 0.7584 is [GGS09a]'s
  T at γ₁ = m/a = 1/2, recomputed as 0.758357, with τ_lin = 5.1308 m in its evolution time (their 5.13; #151,
  `ellis_efold.md`). *Added by the coordinator:* its measured τ = 5.12 and 5.23 m give T = 0.7568 and 0.7730, 0.21 %
  below and 1.93 % above the linear value; its source gives the first unrounded as 5.119 m (T = 0.7566, 0.23 % below).
- [Hay03] restates [SH02]'s critical behaviour with no new data. [ST15] writes that [SH02] suggests "an existence of
  critical solution", and that similar behaviour in their runs is "reported elsewhere".
- [Kai26], Sec. III D: the static phase lasts longer as the discretization error falls, no number. [Xu25]: collapse is
  faster for a larger pulse and slower for a larger mass, no law.

**Is the threshold black-hole mass finite?** Yes in every study, as type I requires:
- [SH02]: M → 0.30 a;
- [GGS09b]: "the final black hole mass is universal", m_AH ≈ 0.22, with r_AH 0.51 → 0.45 as ε_c 0.07 → 0, in units of the
  initial throat radius;
- [ST17]: the final mass is independent of the injected energy in n = 4, 5, 6 (their normalization of the mass is not
  reconciled here with SH's).

*Added by the coordinator (from #40):* the Misner–Sharp mass at the first trapped cell, at p*ₕ − 1e-8, is
0.494, 0.492 and 0.490 a^{D−3} at D = 4, 5, 6 in S and O, with r ≈ 0.99 a there. This is a formation value in a grid
that stretches after the horizon forms. It is not a settled mass, and it does not settle #41.

**Update from #41** (`wormhole_evolution/settled_mass.md`; *numerical evidence*; the coordinator's review reproduced the
apparent-horizon mass with a second code to 1.2e-4 up to e^{−f} ≈ 12):
- All three papers define M as a Misner–Sharp mass with G = 1 in units of the throat radius, so no unit factor separates
  them. m_AH = r_AH/2 on the apparent horizon.
- In the symmetric family S at D = 4, the mass on the apparent horizon falls from 0.494 a at the first trapped cell and
  settles at **0.22308 a** (r_AH = 0.4462 a). It is the same for p*ₕ − δ with δ from 1e-8 to 1e-3, and second order from
  h = 0.02 to 0.0025, to e^{−f} = 1.6e6 on the horizon, 9.4 time units after formation. That is [GGS09b]'s r_AH = 0.45.
- [ST17]'s E_f equals the static throat's own energy: a formation value, which is why it does not depend on the injected
  energy.
- [SH02]'s 0.30 a is not reproduced with their own data (E₀ and x_H⁻ are; M is 0.223 to 0.26). It equals this code's M_AH
  about two time units after formation, while the mass is still falling.
- So the discrepancy is resolved for [GGS09b] and [ST17] and remains for [SH02]. A resolution limit of their reading is a
  *conjecture*, not shown.
- *Added by the coordinator:* the same code on another machine reproduces the settled value to about 2e-5, so quote it as
  0.2231 a.
- *Update from #253* (`wormhole_evolution/settled_mass_g.md`; *numerical evidence*). In the one-sided family G (a ghost pulse tuned to
  p*ₕ plus a fixed normal pulse B = 0.1 on the same ray, #40) the same chain settles, to e^{−f} = 1.6e6 on the horizon, at 0.2355 a
  (r_AH = 0.4711 a) for δ = 1e-8, second order from h = 0.02 to 0.005: 0.0125 a (5.6 %) above S's. Unlike S it depends on δ: 0.2350 a
  at 1e-6, 0.2376 a at 1e-12, rising by 2e-4 to 6e-4 per decade below 1e-6. The normal field carries no flux through the horizon after
  formation; the gap is 0.0013 a at formation and 0.0112 a less ghost flux afterwards. So the settled mass is not the same for every
  family that approaches a static wormhole, and for G it is not one number. That it follows the member's parameters (γ₁, r_th at
  departure) is a *conjecture*. The coordinator's rerun on another machine gives G's plateau to 8e-7 and the δ dependence to 0.1 %.
- *Update from #266* (`wormhole_evolution/settled_mass_b.md`; *numerical evidence*):
  - With the normal amplitude B of family G varied at D = 4 and δ = 1e-8, the settled mass is 0.2231 a at B = 0 (S's value, to 4e-6),
    and 0.2236, 0.2252 and 0.2355 a at B = 0.025, 0.05 and 0.1.
  - The member the run leaves has γ₁ ≈ 4.8 B² (0.0029, 0.0118, 0.0483) and r_th = 0.9995, 0.9984 and 1.0029 a.
  - M/r_th − 0.2231 a ≈ 0.203 γ₁ + 0.85 γ₁². A leave-one-out over the three declared B misses its bar (7.9e-5 against 6e-5); one over
    four B, with B = 0.125 added post hoc, holds to 5.5e-6.
  - That is a relation along one family; that the mass depends on the member alone is still a *conjecture* (#267).
  - The stall ends between B = 0.155 and 0.165. Above that the threshold is prompt and there is no member to read.
    *Update from #287* (`wormhole_evolution/settled_mass_prompt.md`; *numerical evidence*): the prompt collapse side forms a trapped
    region that ends at x⁺ ≈ 4.7 to 5.4 (B = 0.2 to 0.165, three h, checked independently), so it has no settled mass at δ = 1e-8.
    *Update from #381, #386* (`wormhole_evolution/settled_mass_prompt_late.md`; *numerical evidence*): both sides at B = 0.175, 0.2
    expand, to x⁺ = x⁻ = 30 and 100. The threshold p*ₕ above the stall is where dn's trapped-cell test (|r±| > 1e-2) first fires, not
    a change of fate. Whether a black-hole threshold exists elsewhere above the stall is #382.
    *Update from #382* (`wormhole_evolution/settled_mass_prompt_fate.md`; *numerical evidence*): at B = 0.175 and 0.2 the
    lasting-fate edge lies 0.5 % and 0.9 % below p*ₕ, not at it: ET above, a thin RC window, then a trapped region to the dead
    cells (LTd), on X = 30 at two h. Below the edge the start of a second trapped stretch moves out as x⁺ = c + s ln(distance to the
    edge), s = −0.93 to −1.04 (a *conjecture* from 4 to 6 e-folds). Follow-ups #394 to #398.
    *Update from #395* (`wormhole_evolution/settled_mass_prompt_edge.md`; *numerical evidence*): the ET edge leaves p*ₕ in the
    same grid interval of B as the stall ends at each h (0.0025 to 0.005 in B). It is at p*ₕ at B = 0.155 (both h) and 0.16
    (h = 0.01), and 0.076 % to 0.95 % below it at the other B up to 0.2. p*ₕ is a flip of the trapped test and the edge a label
    boundary of one reader, so the coincidence is a bracket, not a mechanism. *Update from #410*: on #286's 0.001 grid the edge
    leaves p*ₕ between B = 0.156 and 0.157 (h = 0.005) and 0.160 and 0.161 (h = 0.01), the stall end's intervals at each h.
    *Update from #394* (`wormhole_evolution/settled_mass_prompt_x60.md`; *numerical evidence*): on X = 60 at h = 0.01 the edge does
    not move beyond the 1e-10 bracket. The log law of the second stretch's start extrapolates to 0.4 to 0.9 in x⁺ down to a
    distance of 1e-13 and fails below 1e-15 (starts stay at 26 to 34), where the ET and RC labels interleave.
    *Update from #396* (`wormhole_evolution/settled_mass_prompt_gap.md`; *numerical evidence*): the apparent horizon of the lasting
    trapped region below the ET edge has r_AH = 1.1 to 1.4 a (M = 0.52 to 0.69 a) and no mass gap in the sense of a limit: M rises
    toward the edge (0.012 per decade at B = 0.175 if logarithmic) over d = 1e-13 to 1e-8. It is the mass of the last trapped stretch
    at dead cells, not the settled mass of #41. *Update from #470* (`wormhole_evolution/settled_mass_prompt_gap470.md`): at h = 0.005,
    with the edge bisected to 1e-14, the rise is the same (LOG) and M_gap agrees with h = 0.01 to 1.1e-3 (B = 0.175, from d = 6.9e-13).
    *Update from #481* (`wormhole_evolution/settled_mass_prompt_x60h005.md`; *numerical evidence*): the rise is read at h = 0.005 on
    X = 60 down to d = 1e-13 (M = 0.61 at B = 0.175, 0.69 at B = 0.2), logarithmic by the declared test, and agrees with h = 0.01 there.
    The edge at the 1e-14 level depends on the machine (6.6e-14 between two machines at B = 0.175).
- *Update from #267* (`wormhole_evolution/settled_mass_member.md`; *numerical evidence*):
  - Along the stall of family G at D = 4 the member at departure is one curve in time, the same for every δ. A decade of δ moves the
    departure by 2.0 in t.
  - r_th falls to 1.0029 a at t = 13.5 and then rises at +1.26e-3 per unit proper time, 20 times slower than #255's D = 5 value.
    γ₁ falls from 0.0485 to 0.0477.
  - The settled mass rises with it, from 0.2355 a at δ = 1e-8 to 0.2376 a at 1e-12, by 5.7e-4 per decade at the end.
  - #266's relation predicts +1.2e-3 of the +2.1e-3 and misses by 9e-4 at 1e-12 (declared bar 6e-5). So the settled mass is not a
    function of the member's (γ₁, r_th) alone along this family.
  - That the throat's speed carries the difference is a *conjecture*, from a post hoc fit. No limit as δ → 0 is seen; at δ = 1e-12 the
    pair is at the roundoff floor.
- *Update from #283* (`wormhole_evolution/settled_mass_route.md`; *numerical evidence*):
  - The members γ₁ = 0.012, 0.048, 0.075 of family G (D = 4, δ = 1e-8) were reached by changing the normal pulse's width (1.0 at
    centre 3) or its centre (4.0 at width 0.5) instead of its amplitude. Their throat radii and speeds at departure differ from
    family B's at the same γ₁ (r_th by −2.2e-2 to +3.8e-3, ṙ_th by −1.1e-3 to −8.8e-5).
  - #266's relation misses the settled mass at all six points, by up to 7.6e-4 (declared bar 6e-5).
  - With the throat's speed as a third parameter and the coefficients fixed beforehand by #267's fit, the six are predicted to
    7.1e-5: five within 6e-5, and W3 misses by 1.1e-5.
  - So the settled mass is not a function of (γ₁, r_th) at departure. The throat's speed carries most of the difference; that
    (γ₁, r_th, ṙ_th) suffice is a *conjecture*, not supported at the declared bar.
- *Update from #295* (`wormhole_evolution/settled_mass_route3.md`; *numerical evidence*):
  - Refitting y = M/r_th − M₀ = a γ₁ + b γ₁² + c ṙ_th over the fifteen members of four routes (B, the δ scan, W, C) at h = 0.005
    gives (a, b, c) = (0.2296, 0.2834, 0.7658). The fit's errors reach 5.5e-5 in sample and 7.9e-5 leave-one-out.
  - Frozen before any run, it predicts three members of a third route (the normal pulse's width 0.75 at centre 3.5, γ₁ = 0.012,
    0.048, 0.075) to 2.2e-6, against the declared bar of 6e-5. The same fit without the speed misses by up to 4.55e-4.
  - The new members lie between routes W and C, inside the fitted data. So (γ₁, r_th, ṙ_th) suffice between the routes fitted,
    at the declared bar; outside them it is a *conjecture*.
- *Update from #305* (`wormhole_evolution/settled_mass_route4.md`; *numerical evidence*):
  - #295's frozen refit was tried on three members of a route chosen for leverage in its design (the normal pulse's width 1.5
    at centre 4.0, γ₁ = 0.012, 0.048, 0.075; leverage 0.27, 1.98, 3.06 against the fitted maximum 0.39; ṙ_th down to −2.7e-3
    against −6.7e-4). It misses the settled mass by +9.0e-5, +2.1e-4, +2.0e-4, against the declared bar of 6e-5.
  - The member's static-profile fit at those points has rms up to 2.1e-4 (bar 1e-4), following |ṙ_th|. The data do not say
    whether the miss belongs to the form or to the reading of the member.
  - So (γ₁, r_th, ṙ_th) with these coefficients suffice between the routes fitted (#295) and not far outside them (#305).
- *Update from #296* (`wormhole_evolution/settled_mass_eps.md`; *numerical evidence*):
  - Read at departure ε = 1e-2 instead of 1e-3, the refitted three-parameter form predicts #283's six to 1.29e-4 and #295's three to
    9.3e-5, against the bar of 6e-5 (at ε = 1e-3: 7.2e-5 and 2.2e-6).
  - The reading carries the unstable mode's second-order part: the static member reads r_th − 1 = −1.41 ε² and ṙ_th = −3.24 ε².
    With that subtracted (post hoc) the three are predicted to 3.7e-5.
  - So the relation is a statement about the reading at ε = 1e-3, not about every reading of departure.
- *Update from #313* (`wormhole_evolution/settled_mass_route5.md`; *numerical evidence*):
  - A route of moderate leverage (normal pulse width 0.7 at centre 5.0; leverage 0.10, 0.52, 0.77), chosen by a rule written
    before the runs, is predicted by #295's frozen refit within the bar: +2.9e-5, +5.3e-5, +1.8e-5 (6e-5). Y2's margin (7.2e-6) is
    below its settled mass's h change (1.3e-5).
  - The static-member fit is poor at two of the three (rms 1.5e-4, 2.3e-4), and the misses are not ordered by leverage (#305's X1
    at 0.27 missed by 9e-5). So the miss of #305's route is not explained by leverage or by the static fit's rms alone.
- *Update from #314* (`wormhole_evolution/settled_mass_speed.md`; *numerical evidence*): eight readings of the throat speed and
  the member (three speed estimators and three member weightings sharing no code with `speed_at`, plus the reference and the
  coordinator's) leave #305's X2 and X3 beyond the bar under every reading (at least 1.14e-4), while N1–N3 and Y1–Y3 stay within it.
  So the speed estimator and the member's weighting are excluded as the cause; the definition of departure was not varied there (#317).
- *Update from #317* (`wormhole_evolution/settled_mass_blind.md`; *numerical evidence*):
  - #296's corrected reading (ε = 1e-2, the static member's second-order part −1.41 ε² in r_th and −3.24 ε² in ṙ_th subtracted), with
    the form refitted over fourteen members and frozen before #305's route was read, predicts its three members to +3.3e-5, +7.3e-5,
    +7.7e-5 (bar 6e-5; at ε = 1e-3, #305: +9.0e-5, +2.1e-4, +2.0e-4). The first is inside the bar, the other two outside by 1.2 and
    1.3 times. #295's N1–N3 stay within 2.1e-6.
  - Post hoc: the form refitted with these three describes all seventeen to 2.3e-5, and its prediction for them moves by 4.4e-5 to
    1.0e-4 between the two readings of the same member (at most 2.0e-5 for the fitted ones). The remaining miss is not placed.
- *Update from #318* (`wormhole_evolution/settled_mass_second.md`; *numerical evidence*):
  - A pair at δ/10 read at ε = 1e-3 and the stored pair at δ read at ε = 1e-2 reach the same moment, and their difference is the
    second-order part of the reading. At seven members (γ₁ = 0.012 to 0.075, five routes) it is B = 0's in ṙ_th to 1.002–1.009,
    and in r_th to 0.975–1.029 on the mean locus's grid (the stored rows' linear interpolation reads it 0.89 to 0.97 times).
  - That is short of the 1.19 to 1.44 that #317's remaining miss at X2, X3 needs in ṙ_th, so the miss is not a member dependence
    of the part.
  - e12's offset is a first-order mode in that pair's mean, −4.5 % to −4.9 % of its odd part by the crossing times of its two runs
    (post hoc). The stored bisections do not predict it.
- *Update from #323* (`wormhole_evolution/settled_mass_eps_scan.md`; *numerical evidence*):
  - The form was refitted over the fifteen at ε = 1e-3, 2e-3, 5e-3 and 1e-2, with the reference reading and WJ, and the held-out nine
    predicted. N1–N3 and Y1–Y3 stay within the bar to ε = 5e-3 and leave it at 1e-2 (N up to 9.3e-5, Y up to 1.2e-4). With the
    static member's second-order part subtracted they stay within it at all four ε (largest 3.7e-5 and 5.4e-5).
  - X2 and X3 stay beyond the bar at every ε under every reading, by 8.5e-5 to 2.3e-4. The one exception is X3 at 1e-2 without the
    subtraction (−1.0e-5), where the refit's own error on the fifteen is 3.7e-4.
  - The coordinator's check: over the fifteen the miss is flat in ε, but without e12 (#318's pair with a first-order mode) it falls
    with ε, from 1.8e-4 to 7.4e-5 at X2. Either way the definition of departure does not remove #305's miss.
- *Update from #344* (`wormhole_evolution/settled_mass_eps_below.md`; *numerical evidence*):
  - Refitting the frozen form at ε = 3e-4 and 1e-4, with and without e12, N1–N3 stay within the bar (≤ 1.7e-5); Y1–Y3 leave it
    (2.7e-4 at 3e-4, 2.0e-3 at 1e-4) and the largest X miss rises from 2.1e-4 (1e-3) to 4.1e-4, X3 at +3.4e-4 to +4.1e-4.
  - In the stored rows the late-pulse routes (X, Y) are still settling at the earlier departures (Y2: γ₁ = 0.031, 0.035, 0.042,
    0.048 at t = 9.5 to 12.5), and the speed of X3 at the departure triples.
  - So lowering ε does not remove #305's miss; the relation holds for N and Y only from ε ≈ 1e-3 to 7.5e-3. B0's reading is
    −1.41 ε², −3.24 ε² only from 1e-3 up; below, the runs' h² offset dominates it.
- *Update from #343* (`wormhole_evolution/settled_mass_refit24.md`; *numerical evidence*):
  - The form was refitted at ε = 1e-3 over all 24 members, over the 21 that are not X1–X3, and with each of the seven routes
    left out, under four readings, each with and without e12.
  - No coefficients describe all 24 within 6e-5. The best possible largest error is 7.0e-5 (WJ 6.04e-5), and the
    least-squares fit has 9.9e-5 at e12. The 21 predict X1–X3 to +7.7e-5, +1.78e-4, +1.60e-4.
  - Without e12 the other 23 are described (least squares 5.99e-5, best possible 5.07e-5) with c = 0.709, 7.5 % below the
    fifteen's, and X is still not predicted from the 20 (1.2e-4 to 1.5e-4).
  - Leaving one route out, B, W, N and C are predicted within the bar, Y is at it, and δ (e12, 1.48e-4) and X (1.78e-4)
    are not.
  - e12's own roundoff moves its P4 residual by 9.6e-5 (#285, `wormhole_evolution/settled_mass_rn.md`), so e12's pull on
    the fits is about one roundoff standard deviation. X's miss is not roundoff: at δ = 1e-8 that scatter is far below the
    bar (#285: 1e-5 at δ = 1e-11).
- *Update from #320* (`wormhole_evolution/settled_mass_route_speed.md`; *numerical evidence*):
  - On the route (5.0, 1.0), at leverage up to 1.85, P4 misses by 7.9e-5 to 2.6e-4.
  - (M − P4)/ṙ_th is −0.090, −0.122, −0.168: outside the declared [−0.085, −0.040], and growing with leverage. So the residual
    is not a fixed multiple of the speed.
- *Update from #284* (`wormhole_evolution/settled_mass_restart.md`; *numerical evidence*):
  - Restarting #267's pair at t = 18 and bisecting the unstable mode's amplitude to the rounding of the data carries the tuned
    member of family G (D = 4, B = 0.1) from t = 22 to t = 38 to 42.
  - r_th rises to 1.0196 a at t = 30 and 1.0344 a at t = 40, and γ₁ falls to 0.0464. The radius's speed is not constant:
    1.04e-3 at t = 20, 1.52e-3 at t = 36.
  - The extrapolation r_th(20) + 1.26e-3 (τ − τ₂₀) holds at t = 30 (+3.4e-4) and fails beyond. No limit of the radius is seen.
    Whether the settled mass follows it: #387, next bullet.
- *Update from #388* (`wormhole_evolution/settled_mass_restart2.md`; *numerical evidence*):
  - A second restart of #284's pair at t = 34, with the mode's amplitude bisected again to the rounding of the data, carries the
    tuned member of family G (D = 4, B = 0.1) to t = 59 to 60.
  - r_th = 1.0343 a at t = 40, 1.0495 a at t = 50, 1.0571 a at t = 55 (h = 0.005); γ₁ = 0.04643, 0.04574, 0.04541. The speed of
    the radius rises from 1.52e-3 at t = 36 to 1.556e-3 at t = 45 and stays there to t = 55.
  - No limit of the radius is seen. Whether the settled mass follows it beyond t_dep = 38 is #400.
- *Update from #387* (`wormhole_evolution/settled_mass_restart_chain.md`; *numerical evidence*):
  - The chain run from #284's restart corner at t_dep = 26 … 38 (δ′ down to 9e-21) gives a settled mass 0.2390 … 0.2430 a
    that keeps rising, by 6.7e-4 per decade of δ, with no limit in sight.
  - It does not follow the throat radius with slope 0.277: dM/dr_th falls from 0.257 (t_dep = 24) to 0.2275 (38), and
    M / r_th stays at 0.2357 to 1e-4 (to t_dep = 38), so the 0.277 line misses by 1.3e-4 … 8.9e-4 (bar 6e-5). #284's 0.245 a at
    δ ≈ 1e-21 is not supported (extrapolated: 0.2437 a, a *conjecture*).
- *Update from #400, #402* (`wormhole_evolution/settled_mass_restart_chain2.md`; *numerical evidence*):
  - The chain run from #388's second corner at t_dep = 38 … 54 gives a settled mass 0.2430 … 0.2485 a that equals #387's from the
    first corner at t_dep = 38 (to 9.1e-6) and keeps rising, straight in t_dep (7.1e-4 per decade of δ″), with no limit in sight.
  - #267's three-parameter relation, committed before the chains, misses by +6.2e-5 … +7.6e-5 (bar 6e-5) at t_dep = 42 … 54;
    M / r_th falls from 0.23564 to 0.23539 and dM/dr_th from 0.2266 to 0.2237.
  - *Update from #401* (`wormhole_evolution/settled_mass_first_law.md`): along t_dep = 30 … 54 the part of the settled mass that falls
    relative to r_th is the flux after formation, with formation read at a horizon label F = e^{−f} up to 3 (from F ≈ 5 on, formation
    carries it; #478); the mass at the first trapped cell is r_th / 2 − 0.0052 (u = 0.4950, flat; h = 0.005, members within 2e-4,
    −0.00535 and 0.4948 at h = 0.01). The first
    law closes to 1.3e-4.
  - *Update from #447* (`wormhole_evolution/settled_mass_refit40.md`): the three-parameter relation refitted on 40 members leaves rms
    2.0e-5, predicts the other restart corner only to 5.9e-5 (bar 2e-5), and its residuals trend with t_dep (stall members, 6 σ).
  - *Update from #480* (`wormhole_evolution/settled_mass_corner3.md`): blind, from a third corner, that relation meets 2e-5 at four of five
    members (the fifth misses by 5.7e-5 through its departure speed reading); the masses are corner-independent to 7e-6 over three corners.
- *Update from #340, #341, #306* (`wormhole_evolution/settled_mass_mode1.md`, `settled_mass_projected.md`, `settled_mass_fourth.md`;
  *numerical evidence*):
  - e12's first-order mode (m1 = −4.5 % of the pair's odd part) is roundoff: σ_D = 8.8e-14, and the Mac's offset is 0.5 σ (#340).
  - With m1 projected out, e12 joins the fifteen. Its in-sample residual is +2.0e-6 at ε = 1e-2 (V3), and the fourteen move by at
    most 8.5e-7. Left out at ε = 1e-3, e12 and e11 still miss, by 9.8e-5 and 8.8e-5 (#341).
  - No fourth column fixed beforehand rescues the form. r_th − 1, chosen on the fifteen alone, gives 5.23e-5 in sample and 7.52e-5
    leaving one out (bars 1e-5, 2e-5), and predicts the held-out routes no better than P4. The best single column over all 30
    members, t_dep, reaches 6.31e-5, beyond the 6e-5 bar (#306).
- *Update from #325* (`wormhole_evolution/drift_b6.md`; *numerical evidence*): at D = 6 the local exponent of the throat speed ṙ(8)
  against B is 2.1 (B = 0.01 to 0.014, second-order Richardson; the linear value is 2), 2.6 (0.03 to 0.04), 2.7 (0.04 to 0.07), 2.2
  (0.07 to 0.1), 1.4 (0.1 to 0.15) and 0.76 (0.15 to 0.2); the fitted ṙ∞ converges for B ≤ 0.07 only. #272's code at n = 4 gives a
  constant linear speed, 1.235 P, whose amplitude law (∝ B²) the data meet at B = 0.01 to 0.014 and whose flatness they do not
  (ṙ(10)/ṙ(8) − 1 = 0.05 to 0.15 for B ≤ 0.04). The cause of the rise is not established.
- *Update from #246* (`wormhole_evolution/settled_mass_d56.md`; *numerical evidence*):
  - The same chain at D = 5 and 6 (M = r^{n−1}/2 on the apparent horizon; second order at three h; a planted Tangherlini recovered
    to 3e-6 to 6e-6; to e^{−f} = 4.0e8 on the horizon) gives for the symmetric family S a settled mass of 0.14587 a²
    (r_AH = 0.5401 a) at D = 5 and 0.10792 a³ (r_AH = 0.5996 a) at D = 6: E/E_throat = 0.292 and 0.216, against 0.446 at D = 4.
  - [ST17]'s E_f is the static throat's energy in each D (E = (D − 2)V_{D−2} M with the unit-ball volumes; their printed A₄ is
    twice V₄). The horizon's mass at its first trapped cell is 0.984 and 0.980 of it: a formation value, as at D = 4.
  - The one-sided family G settles higher, 0.2640 a² and 0.8629 a³ at δ = 1e-8 (0.118 a² and 0.755 a³ above S), and depends
    strongly on δ (0.2350 and 0.5679 at δ = 1e-6, the same at all three h). The gap grows with D.
- *Update from #298* (`wormhole_evolution/settled_mass_delta_d56.md`; *numerical evidence*):
  - Family G at D = 5 and 6, δ = 1e-6 to 1e-11, two h each. The member the data stall near is one curve in time, the same for every
    δ (to 1e-7). Its throat radius at departure rises from 1.08 a to 1.27 a (D = 5) and from 1.29 a to 2.02 a (D = 6) as δ falls,
    at a throat speed that tends to 0.0255 (D = 5, as in #255) and falls from 0.093 to 0.062 (D = 6).
  - The settled mass is a single-valued, smooth function of that radius (0.235 a² to 0.315 a² and 0.567 a³ to 1.462 a³), not
    proportional to r_th^(n−1): M / r_th^(n−1) varies by 3 % (D = 5) and 40 % (D = 6). A quadratic in r_th^(n−1) holds to the
    declared bar at D = 6 and not at D = 5.
  - The static member's fit leaves 3e-3 (D = 5) and 3e-2 (D = 6): the stall member drifts, and γ₁ is a poor label. The two h
    differ in r_th at departure by 1.5e-4 (D = 5) and 1.2e-3 (D = 6), second order in h.

**Type II?** Nobody reports a power law, and none is expected: the critical solution is static and has a scale.

**A difference from textbook type I (argued).** In type I the scale usually comes from a mass scale in the field equations
[GHMG25, Sec. II D]. The massless ghost model has none. The wormhole's scale is the throat, a property of the initial data
and its topology, and the static family has a scaling zero mode. So the threshold mass is non-universal. It is of the
order of a fraction of the throat radius (0.22 a for S, 0.236 a for G at δ = 1e-8, with r_th = 1.0028 a), but not a fixed one: it depends on the family and, for G, on δ (#253). Which member generic two-ended data select,
and whether [GGS09b]'s second threshold at ε_c ≈ −0.05 is the stable manifold of a *different* (rescaled or asymmetric)
member, has not been studied (**conjecture**).

## 2. Critical collapse with negative-energy or mixed matter

### 2.1 Pure ghost: no black-hole threshold

- **[CCP26]**:
  - Fully nonlinear spherical evolutions of a massless real scalar of either sign.
  - The canonical field shows Choptuik behaviour (A* ≈ 0.566 M).
  - The phantom field "always disperses". There are no trapped surfaces, naked singularities, wormholes or other stationary
    end states, even at Misner–Sharp masses near −200 M.
  - Their large-amplitude breakdown amplitude depends on the CFL number (1.43 to 6.00) and is judged numerical.
- **[NRM12]**: a phantom dilaton collapsing alone gives a non-singular spacetime at every amplitude.
- **Argued (Misner–Sharp monotonicity).** Use dual-null coordinates with ∂₊r > 0 > ∂₋r (untrapped). Then
  ∂₊E = 4πr²e^f(T₊₋∂₊r − T₊₊∂₋r) (Hayward's form, as used in [SH02]).
  - For a massless ghost, T₊₋ = 0 and T₊₊ = −(∂₊φ)² ≤ 0, so E decreases along every outgoing ray.
  - Starting from E = 0 at a regular centre, E ≤ 0 everywhere in the untrapped region.
  - A trapped or marginally trapped sphere needs 2E/r ≥ 1, and so does a throat (∇r = 0). So neither can form while the
    centre stays regular.
  - The same holds for the phantom sector of the repo's model: ε = −1 with V ≥ 0. Shirokov's sextic V is positive for
    Φ ≠ 0, since λ²/16 < μ/3. Then T₊₋ = −e^{−f}V ≤ 0 as well.
  - I did not find this argument stated in the papers read. It needs the centre to stay regular. [CCP26] and the repo's
    phase 5 runs saw no singularities.

### 2.2 Normal + ghost pairs: what has been evolved

- **No fine-tuning study of a normal + ghost massless pair was found.** The σ-model form, a target metric diag(+1, −1), was
  not found in the critical-collapse literature either.
- **[NRM12]** (Einstein–Maxwell–dilaton with a *normal* charged scalar and a phantom dilaton and/or phantom Maxwell field):
  - **Phantom Maxwell:** black holes form.
  - **Phantom dilaton:** it suppresses the singularity; for small dilaton amplitude relative to the scalar it gives a
    "dynamical wormhole".
  - **Both phantom:** non-singular, Schwarzschild-like or naked-singular outcomes; the naked singularities appear mainly at
    equal amplitudes.
  - They report transitions such as singular/non-singular near dilaton amplitude 0.2–0.25, but no critical solution or
    exponent.
- **[HY10]** (Brans–Dicke collapse of a scalar pulse, including ω < −3/2, where the BD field is a ghost in the Einstein
  frame): for ω < −1.5, oscillations of T_vv let the apparent horizon *shrink*. No critical analysis.
- **Framework for two competing massless fields** (both normal: a scalar and SU(2) Yang–Mills) [GBH19]:
  - The expected two-mode "bicritical" picture is *not* realized.
  - A quasi-DSS solution with one unstable mode connects the YM solution at large scales to Choptuik's at small scales.
  - The scalar wins at small scales because the YM perturbations of Choptuik's solution decay. §2.3 applies the same logic
    to a ghost partner.

### 2.3 Choptuik's solution inside the normal + ghost model (argued)

Model: G_ab = 8π[T_ab(φ₁) + ε T_ab(φ₂)] with □φ₁ = □φ₂ = 0, ε = ±1.

1. **The ghost "fraction" is not a parameter.**
   - φ₂ → φ₂/√|ε| maps every ε > 0 to +1 and every ε < 0 to −1, so only sign(ε) matters.
   - Equivalently, a target metric diag(1, ε) is flat for every ε. Only its signature is invariant.
   - A continuation in ε from +1 to −1 must pass through ε = 0, where φ₂ decouples from gravity. Following a fixed geometry
     through it requires φ₂ ∝ |ε|^{−1/2} → ∞.
2. **Choptuik's solution is exact for either sign.** With φ₁ = φ_Ch and φ₂ = 0, the boosts (φ₁, φ₂) → (cosh β φ₁ + sinh β φ₂,
   sinh β φ₁ + cosh β φ₂) give a non-compact family with the same metric. Along it the field amplitudes diverge as the
   direction approaches the null cone φ₁ = ±φ₂ of the target.
3. **Its linear spectrum does not see the sign.** Linearize about φ₂ = 0.
   - The φ₁ and metric sector is Choptuik's: one unstable mode, λ₀ = 1/γ, plus the gauge mode.
   - δφ₂ obeys the free wave equation on Choptuik's background, independent of ε. This is exactly the imaginary-part sector
     of a complex scalar about the real solution.
   - It contains the λ = 0 symmetry mode δφ₂ ∝ φ_Ch: the boost here, the U(1) phase for the complex field.
   - The literature says all charge-carrying perturbations of the real critical solution decay: "only one growing
     perturbation mode within the enlarged solution space" [LRR07, §3.5, summarizing GMG96].
   - In D = 5, [MGM26] fit μ = −0.448 to evolutions (the window −0.450 to −0.446; read for wormhole_next.md).
     choptuik-large-d's test-field determinant gives −0.4430 there, a discrepancy that is open
     ([`wormhole_next.md`](wormhole_next.md) §1.4). The value was first recorded here from choptuik-large-d
     `matter/LITERATURE.md` §8.
   - **The identification with GMG96's charged modes is checked against their text** (#38). Their §IV says the n = 0 term of
     the charged perturbations "describes purely imaginary perturbations of the scalar field, not coupled to the
     electromagnetic field or the metric", the perturbations "around the real solution, of the complex scalar field model
     without electromagnetism" (§IV, after Eqs. (19)–(22)); and the spectrum "is the same in the presence of the coupling to
     electromagnetism, or in its absence" (§III.B). At q = 0 their Eq. (7) linearized in an imaginary perturbation is
     −(1/α) × (α a r² □s) under x_± = (r/a)s_,r ± (r/α)s_,t, on the real background (**checked symbolically**, D = 4,
     [`gmg96_check38.py`](gmg96_check38.py), with planted solutions and mutations that fire). One difference: their
     "Re μ_i > 0 for all i" omits the μ = 0 mode δφ = iφ_*, which solves their equation; it is the U(1) gauge freedom of their
     §III.A and carries no charge. Their μ₁ = 0.362 ± 0.012 (§VI; τ = ln(t/r₀) there) is μ = −0.362 here, 0.26 of their
     printed error from the determinant's −0.3651 (wormhole_next.md §1.3). Their value and "Re μ_i > 0" come from [G2]'s method
     and are not derived in GMG96. Details: [`gmg96_check38.md`](gmg96_check38.md).
4. **Consequence (conjecture; its linear premise is numerical evidence, §4 item 3).** The black-hole threshold of
   regular-centre normal + ghost data near Choptuik's
   solution has Choptuik's γ and Δ. The ghost content decays or rides the boost mode. This is the same picture as for a
   complex scalar.

### 2.4 Is there a continuous family from Choptuik's solution to the static wormholes?

None was found. Five obstructions, the first four **argued**, the fifth from the literature:

- **(a) Static solutions have no regular centre.** For a constant target metric, each field obeys
  ∂_r(√−g g^{rr} ∂_rφ_i) = 0. So φ_i = Q_i u(r) + const, with the *same* harmonic function u.
  - The static map into the target is therefore a straight line, and T = (Q₁² + εQ₂²) T[u].
  - At a regular centre √−g g^{rr} → 0, which forces Q_i = 0.
  - So every static solution is a single effective scalar of sign sign(Q₁² + εQ₂²): Fisher (spacelike line), anti-Fisher
    and Ellis (timelike), or a vacuum metric with a T = 0 "stealth" field (null).
  - The regular-centre sector has no static solutions, and hence no static type I critical solution.
- **(b) Topology.** Choptuik's solution needs a regular centre and an analytic past light cone. The Ellis family has two
  ends. In regular-centre data a minimal sphere needs E = r/2 > 0 (§2.1), and [Mae09]'s exact wormhole formation passes
  through a curvature singularity at the moment of formation.
- **(c) Scale.** A static solution is not a fixed point of the scaling in τ = −ln(−t). Type I needs a scale, and here only
  the throat provides one (§1.3). The known type I ↔ type II changes happen in models with a scale in the equations:
  - Einstein–Yang–Mills: Bartnik–McKinnon against DSS, with a colored black hole at the boundary [CCB96, CHM99];
  - the massive scalar [BCG97].
- **(d) No model parameter to continue in** (2.3.1). The embedded Choptuik solution does not move with ε.
- **(e) The two exact normal ↔ ghost families pass through vacuum, not through a threshold.**
  - *Static:* Bronnikov's general V = 0 solution with ε = ±1 runs Fisher → (zero charge) Schwarzschild → anti-Fisher
    branches → Ellis wormholes. Fisher has a continuum of unstable modes. The wormholes have exactly one [BFZ11, GGS09a].
  - *Self-similar:* the metric ds² = −2du dv + R²dΩ² with R² = −uv + C₁v² + C₂u² is Roberts' family. Its Einstein tensor is
    G_uv = 0 and G_uu = v²(1 − 4C₁C₂)/(2R⁴), G_vv = u²(1 − 4C₁C₂)/(2R⁴) (**checked here**, appendix). So the scalar is
    normal for 4C₁C₂ < 1, absent (Minkowski) at 4C₁C₂ = 1, and ghost for 4C₁C₂ > 1 [Mae09].
    - At fixed C₂ > 0, C₁ runs through black hole (C₁ < 0), the critical member (C₁ = 0), dispersal
      (0 < C₁ < 1/(4C₂)), Minkowski, and ghost members (C₁ > 1/(4C₂)). The sign structure is checked here. The placement
      of the black-hole threshold at C₁ = 0, first read off [Mae09]'s citation of Brady 1994 for the C₁ = 0 solution, is
      checked in [bh_to_wormhole.md](bh_to_wormhole.md) §2: the horizon becomes null and shrinks to zero size there.
      [Bra94] writes the family as r² = αv² + βu² − uv, (α, β) = (C₁, C₂): α < 0 black hole, α = 0 critical, 0 < α < 1/4
      dispersal, flat space at 1/4 (β = 1). Roberts 1989 was not read. [Fro97] writes R² = u² − uv − pv², p > 0 black
      hole, p < 0 dispersal. The map is p = −C₁C₂ for C₂ > 0 (U = √C₂ u, V = v/√C₂, Φ_F = 2√π φ with the lower sign of
      [Mae09]'s ±). It sends C₁ = 0 to p = 0 and 4C₁C₂ = 1 to p = −1/4 (Minkowski) and keeps the Misner–Sharp mass.
      **Checked symbolically** in #50 (`I50-rpi5/frolov_map.py` in negative-mass-raw) and by the coordinator from the two
      papers' own formulas (`I50-mac`). Φ_F is real for p > −1/4 and imaginary for p < −1/4 (the ghost members), a range
      [Fro97] does not discuss (#50).
    - In the ghost members R² is positive definite, and the construction forms a wormhole [Mae09].
    - The normal-side critical member has a continuous unstable spectrum, 1/2 < Re k < 1, giving β = 1 instead of the
      in-family 1/2 [Fro97]. It is not a codimension-one critical solution.
  - So in both families normal and ghost meet at zero field. The black-hole threshold and the wormhole sit at opposite ends
    of the family.
- **Change of type within a family** is known in two-field σ-models:
  - DSS ↔ CSS at κ ≈ 0.0754 through a Hopf-type bifurcation [HE97, LC96];
  - a heteroclinic/Shil'nikov-type merger at η_c ≈ 0.17 in the S³ σ-model [LTHA02, GHMG25];
  - a fold in D on the σ-model's self-similar branch (choptuik-large-d `matter/SIGMA.md` §5).

  None of these produces a static solution, because these models are scale-free too.

### 2.5 Two-field σ-models with hyperbolic, spherical or Lorentzian targets

- **Hyperbolic target** (Hirschmann–Eardley κ > 0; κ = 1 is the axion–dilaton):
  - The phase-rotating self-similar solution is critical for κ > 0.0754. Below that it has three unstable modes and
    Choptuik's solution takes over, through a Hopf-type bifurcation [HE97; GHMG25 §IV A 3].
  - Liebling–Choptuik saw the smooth DSS → CSS transition in Brans–Dicke evolutions, near λ = 2/(2ω+3) ≈ 2/3 [LC96].
  - Axion–dilaton: γ = 0.2641066 [HHS96, EHH95].
  - In D dimensions the exponent depends on the conjugacy class of the self-similar ansatz (elliptic, parabolic,
    hyperbolic) [AH20b, HK21; via choptuik-large-d `matter/LITERATURE.md` §7.3]. choptuik-large-d `matter/CSS.md` follows
    the elliptic class to D = 80.
- **Spherical target** (κ < 0): [HE97] tentatively find the self-similar solutions "ever more unstable" for κ ≲ −0.28. The
  Brans–Dicke equivalence does not apply there.
- **Lorentzian target: not studied for critical collapse.**
  - In the Einstein frame, Brans–Dicke plus a massless scalar has target metric (ω + 3/2)dσ² + ½e^{−σ}dψ², with σ = ln Φ.
    Its Gaussian curvature is −1/(4(ω + 3/2)) = −2κ for κ = 1/(4(2ω+3)) (**checked here** by hand; it matches the κ-model
    curvature quoted in choptuik-large-d `matter/CSS.md` §1).
  - For ω < −3/2 the same formula gives κ < 0. But the target is then *Lorentzian*, a constant-curvature dS₂-type surface
    with the BD field as the ghost, not HE's sphere. It is the other real form of the same complexified model.
  - [LC96] stopped at ω ≈ −1.4 and wrote: "We also anticipate interesting negative mass solutions for λ<0." [HY10]
    evolved ω < −3/2 without a critical analysis.
  - The flat normal + ghost pair is the zero-curvature member of this Lorentzian family.
  - *Update from #47* (`lorentzian_css/o11_css.md`, 2026-12-18; *numerical evidence*): the O(1,1) real form of
    Hirschmann–Eardley's κ = 0 equations (φ± = φ₁ ± φ₂ = (−t)^{±ν} f±(x) for a normal scalar φ₁ and a ghost φ₂, D = 4,
    φ± real and independent) was searched for regular, light-cone-analytic boost-rotating self-similar solutions. The
    region was 0.01 < ν ≤ 12 and 1e-4 ≤ |P| ≤ 1e3 (P = f₊(0)f₋(0)), both signs of P, from 389 + 3898 Newton starts. No
    end passed the acceptance tests, so no solution is reported and there is no unstable-mode count. This describes
    the region and starts searched; it does not show that none exists. The shooter reproduces the HE κ = 0 solution
    and the flat solutions (planted controls). Two checks of the unstable-mode counter failed and are unresolved
    (`o11_css.md` §9).

## 3. Mixed positive/negative-energy configurations: thresholds and endings

Beyond `notes/literature.md` and the repo's phase 2 and phase 5 results:

- **Phantom (ε = −1) stars cannot collapse to black holes** while the centre stays regular (§2.1, argued).
  - This matches the repo's phase 5: the unstable branch migrates (δ > 0) or disperses (δ < 0).
  - It matches [Ber26]: a free ghost boson star "quickly becomes unstable, dispersing away".
  - So the phantom-star family has a stability boundary (dN/dω = 0, `phase2/radial`) but no collapse threshold.
- **Ghost matter confined in neutron stars** [Ber26] (1D NR, t ≤ 6000):
  - continuous equilibrium families;
  - unstable cases expel part of the ghost field and relax, with the star becoming more compact;
  - no black-hole collapse or threshold scan reported.
  - The predecessor treats a real ghost inside a boson star (static) [JJN23].
- **Wormhole-core stars**:
  - neutron star + ghost core: linearly unstable [DFKK13];
  - boson star with a phantom wormhole core: the throat instability persists (Dzhunushaliev et al. 2014, arXiv:1409.6978,
    already in `notes/novelty`);
  - boson stars with wormholes, static only [DMW23].
- **Black hole ↔ wormhole conversion**:
  - impulsive phantom radiation turns Schwarzschild into a static wormhole if the impulse energy satisfies |μ| < M (exact,
    [HK04]);
  - a normal scalar plus a phantom dilaton gives transient "dynamical wormholes" [NRM12];
  - the ghost Roberts solution forms a wormhole after an instantaneous weak singularity [Mae09].
- **NR with mixed-sign energy and zero total mass**:
  - a collapsing warp bubble, NEC-violating fluid [CDK24]. The bubble "collapses inwards and then dissipate[s] to
    infinity" (Fig. 1 caption), with alternating positive- and negative-energy matter waves; "the remnant is not a black
    hole" and appears to settle (Sec. III). v = 0.1–0.2, one outcome type: no threshold, exponent or throat.
  - The opposite-sign point-mass pair of Cao 2012 is already covered in `notes/novelty`.
- **No study fine-tunes a mixed (normal + ghost) star or cloud to a collapse threshold.**

## 4. What is open

1. **Precision type I scaling at the Ellis threshold.**
   - No bisection to p* in a generic family. The lifetime exponent is known to two digits [SH02] and has never been compared
     with 1/λ₀ in print.
   - The threshold mass is 0.30 a [SH02] or 0.22 a [GGS09b], unresolved. *Update from #40 and #41:* the bisection and the lifetime law are done for families through the static wormhole (#40), and the settled mass is 0.2231 a ([GGS09b]'s value; [SH02]'s not reproduced, #41). Open: generic families (#225). *Update from #225:* at D = 4 the generic family G approaches the member γ₁ = 0.048, r_th = 1.0028 a, with that member's e-fold; at D = 5 the member's radius drifts. *Update from #253:* family G settles at 0.2355 a (δ = 1e-8), and its value depends on δ. *Update from #267:* not through the member's (γ₁, r_th) alone; no δ → 0 limit is seen. *Update from #246:* S settles at 0.146 a² (D = 5) and 0.108 a³ (D = 6); [ST17]'s E_f is the formation value at D = 5, 6 too.
   - One accurate 1+1 run along the unstable manifold of the massless symmetric wormhole would settle the mass. A bisection
     with the lifetime fitted against ln|p − p*| would test the type I law.
2. **Universality on the two-ended side.**
   - Which member of the scale (and asymmetry) family do generic near-threshold data approach?
   - Is [GGS09b]'s second threshold (ε_c ≈ −0.05) the stable manifold of another member?
     *Update from #42:* no second window in the double-null families tried (§1.2), so nothing to identify there; their data are untested.
   - In n > 4 and Einstein–Gauss–Bonnet, [ST17] have threshold energies and masses but no lifetime scaling.
3. **Ghost admixture at Choptuik's threshold** (§2.3). Linear analysis says it is irrelevant: same γ and Δ, ghost content
   decaying or riding the boost mode. No evolution has tested this. At linear order the decay is now numerical evidence
   in D = 4–67 (choptuik-large-d notes/GHOST_ADMIXTURE.md; [`wormhole_next.md`](wormhole_next.md) §1): no growing
   ghost-sector mode at the eleven values of D counted from 4 to 67, and the least-damped rate falls from −0.365
   (D = 4) to −0.991 (D = 70.5). Open: D > 73 (a precision wall of the determinant), and an evolution.
   *Update from #45 (2026-12-18):* a D = 4 evolution ([`ghost_admixture/admix.md`](ghost_admixture/admix.md) §12; ℓ = 0
   polar-areal normal plus ghost field, ghost amplitude B = 0.04, 0.08, 0.12, grid steps 5e-5 to 2e-4) gives γ and Δ equal
   to the B = 0 run's within the error bars: at dx = 5e-5 they differ by at most 5.2e-4 (bar 0.012) and 0.010 (bar
   0.075), while p\* moves by 0.0025, 0.0096 and 0.0204 (*numerical evidence*). The raw ghost-to-normal energy ratio at
   horizon formation does not fall (slope −0.018 ± 0.012, the boost mode); the boost-orthogonal part falls with slope
   0.20 ± 0.14 against 2|μ|γ = 0.273 (*numerical evidence*, weak). T₊₊ > 0 at the first trapped sphere in all 403
   collapsing runs. Not met: the B = 0 Δ is 3.383 ± 0.058 against 3.445 of choptuik-large-d (the estimator meets a
   transient), and an exact-p\* check on a proportional ghost misses its bound at one of six points (5.16e-8 against
   5e-8; the cause is the non-monotone classification near p\*, a post hoc test). D = 5 was not run.
4. **The outcome map of regular-centre normal + ghost data.** Dispersal, black hole, and transient throats [NRM12] are all
   seen. Two questions are open:
   - Is there a codimension-one boundary between "black hole" and "throat/expansion" outcomes?
   - What governs it? Static solutions are excluded (§2.4a), so it would have to be dynamical or self-similar.

   *Update from #46* (`ghost_admixture/outcome_map.md`, 2026-12-19; *numerical evidence*): #45's polar-areal code mapped the
   outcomes of normal plus ghost data in (p, B), with #45's two different Gaussians, at two grid spacings (1546 runs).
   In 815 runs the first sphere that is about to be trapped is readable at m = 0.9, 0.99 and 0.999 and T₊₊ > 0 at each, and
   no run has T₊₊ < 0 at every readable threshold, so no throat outcome appeared. 55 runs change sign between m = 0.9 and
   0.999 and 361 end with nothing readable, so the sign at m = 1 and the fate after a horizon forms are not decided. The
   first edge that leaves dispersal rises from p = 0.185 (B = 0) to 0.541 (B = 1.5), the same bracket at both spacings. A
   boundary between black hole and throat is neither seen nor excluded; seeing it needs a regular-centre evolution that
   continues past the first sphere (follow-up in §9.12 of the note).
5. **Lorentzian-target self-similar solutions.**
   - Do regular, light-cone-analytic self-similar solutions exist whose fields boost under the homothety (the O(1,1) analogue
     of Hirschmann–Eardley's phase rotation)? How many unstable modes do they have?
   - Same questions for the dS₂-type target (Brans–Dicke ω < −3/2).
   - These are the only candidates found for a genuinely two-field critical solution mixing the signs.
   - *Update from #47* (2026-12-18): κ = 0, D = 4 searched, no solution found in the region (numerical evidence); §2.5.
6. **A continuous family from Choptuik's solution to the wormholes.** None is known. §2.4 lists the obstructions: no
   static regular-centre solutions, topology, scale, no ε-parameter. A connection, if any, would have to go through items
   4–5, and through a singular topology change.

## 5. What a two-field (normal + ghost) computation would need in choptuik-large-d

Read from `solver/dss.py`, `solver/spec.py`, `solver/matter/dss_ell.py`, `solver/matter/sigdss_solver.py`,
`matter/SIGMA.md`, `matter/SIGMA_DSS.md` and `matter/CSS.md`. Nothing was run.

### 5.1 Which equations change

The solver normalizes G_ab = 2n(∂φ∂φ − ½g(∂φ)²) with p = r(Φ + Π), m = r(Φ − Π). Since T enters linearly, two fields with
signs ε_i (ε₁ = +1, ε₂ = −1) give:
- x a_x = (a/2)[Σ_i ε_i(p_i² + m_i²) + (n − 1)(1 − a²)]. This is the only sign change in the shooting equations.
- x c_x = c(n − 1)(a² − 1). Unchanged: a massless field's contribution cancels in c = α/a for each field separately.
- p_i,τ + (x − c)p_i,x = c_x p_i − c p_i/x + nc(p_i + m_i)/(2x), and the mirror m-equation. Unchanged, one pair per field.
- The momentum constraint (a check, not imposed) and the Taylor recursions pick up the same ε_i.
  - In `centre_series`: Q2 = Σε_i(P_i·P_i + M_i·M_i).
  - In `ssh_series`: the a-coefficient aG.
- Horizon regularity per field: p_i,τ + (1 − c_x(1) − n/2)p_i = (n/2)m_i (the ℓ = 0 case of `dss_ell.py`'s condition).

### 5.2 What breaks and what does not

- **Positivity of a and the lapse survives.**
  - x(ln a)_x = ½[S + (n − 1)(1 − a²)] with S = Σε_i(p_i² + m_i²), so a > 0 while the fields are finite.
  - x(ln c)_x = (n − 1)(a² − 1) ≥ −(n − 1), so c ≥ c(x₀)(x₀/x)^{n−1} > 0, and α = ac > 0.
- **What is lost:**
  - a ≥ 1, i.e. Misner–Sharp mass ≥ 0;
  - monotonic c;
  - the Hamiltonian constraint's control of the field amplitude. Along the null directions p₁ = ±p₂ the fields do not
    gravitate at all, and the boost orbit is non-compact.
- **The self-similarity horizon gets safer.** Its transversality factor 1 − c_x(1) = 1 − (n − 1)(a(1)² − 1) *grows* where
  ghost energy dominates (a(1) < 1). The gauge mode's rate rises above 1. Nothing degenerates.
- **The gauge cannot represent a throat.** In polar-areal coordinates a minimal sphere on the slice (∇r = 0, E = r/2) shows
  up as a → ∞, exactly like an apparent horizon. With the regular-centre boundary condition, two-ended data are not in
  the function space at all. The static wormholes are therefore unreachable by this solver in principle, not just in
  practice. This applies equally to the repo's `phase5/spherical/evolve.py`, which uses the same gauge.
- **A new exact symmetry.** The boosts form a non-compact one-parameter family of solutions, so the Jacobian gets a null
  direction. A transversal condition is needed, e.g. ⟨p1₁, p1₂⟩_τ = 0. At (φ_Ch, 0) its derivative along the orbit is
  ⟨p1₁, p1₁⟩ ≠ 0.
  - If φ₂ is given the *opposite* half-period parity to φ₁ (φ₁ odd, φ₂ even), boosts leave the parity class, so the
    condition is automatic.
  - Both parity assignments are consistent truncations: φ₁ → −φ₁ and φ₂ → −φ₂ are each isometries of diag(1, −1).

### 5.3 Is a continuation in the ghost fraction set up naturally? No

- ε scales out (§2.3.1), and the embedded Choptuik solution is an exact, ε-independent point. There is nothing to continue
  in, and a Newton continuation in ε would just sit on (φ_Ch, 0).
- What *is* natural, in order of cost:
  1. **Ghost-sector spectrum of Choptuik's solution in D dimensions (cheap).** *Done since* in choptuik-large-d
     (notes/GHOST_ADMIXTURE.md), with the test-field sector of `hp/modecount_cx` rather than `dss_ell.py`; the rates are
     in [`wormhole_next.md`](wormhole_next.md) §1.3. The plan as first written:
     - Freeze the background (a, c) and solve the linear periodic problem for (p₂, m₂) alone, in both half-period parity
       sectors. This is the existing perturbation machinery (`mode_matrix` / `dss_ell.py` at L = 0) with the metric
       perturbation switched off.
     - Built-in checks:
       - the exact λ = 0 boost mode (δp₂ = p_Ch, odd sector);
       - [MGM26]'s μ = −0.448 at D = 5;
       - the D = 4 charge-mode decay [GMG96].
     - All other modes decaying in D means Choptuik's solution remains *the* critical solution of the normal + ghost model.
       This is the ghost analogue of the charge exponent, and it comes for every D.
  2. **Branch detection by continuation in D, not in ε.**
     - If a ghost-sector eigenvalue other than the boost mode crosses 0 at some D, a genuinely two-field echoing branch
       bifurcates there. That branch is what a two-field solver (5.1 + 5.2) would then follow.
     - Without such a crossing there is no branch to follow from Choptuik's solution.
  3. **Boost-rotating self-similar solutions (moderate).**
     - With φ± = φ₁ ± φ₂, one has φ₁² − φ₂² = φ₊φ₋. So T is built from ∂φ₊∂φ₋, the same structure as Hirschmann–Eardley's
       F, F̄ at κ = 0.
     - The O(1,1) model is the other real form of the complexified HE equations: φ₊, φ₋ real and independent instead of
       F̄ = F*. The CSS ansatz F = (−t)^{iω}f becomes φ± = (−t)^{±ν}f±(x), i.e. iω → ν, ω² → −ν².
     - `css_lateral.py` and `css_pert.py` already treat f and f̄ as independent analytic functions on the complex path. The
       change is the reality condition and ω → −iν.
     - The unknowns (ν, f₊(0)f₋(0)) after fixing the boost, against analyticity of f± at the horizon, give the same count as
       HE's (ω, |f(0)|). So the search is well posed.
     - For the dS₂-type (Brans–Dicke ω < −3/2) target, the same change applies to the κ ≠ 0 equations.
     - Existence is unknown (open item 5).
  4. **Anything with a throat (not natural).**
     - It needs a different gauge: proper radial distance, as in [GGS09a, TS13], or double-null, as in [SH02, ST17].
     - It needs two-ended boundary conditions.
     - **Update from #39:** built in double-null form (`wormhole_evolution/`, #39). Both ends are on the grid, so no
       outer boundary condition is needed. It passes the throat, and its checks are listed in its README.
     - Here the wormhole's linear problem in D dimensions is already solved [TS13], and it has no self-similar structure to
       share with the echoing solver.
- **On the evolution side**, the direct test of open items 3–4 is a two-field version of the repo's 1+1 code. It needs two
  real massless fields with signs ±1, bisection, and lifetime and mass fits. It stops at the first minimal or trapped
  sphere (a → ∞), so throat outcomes would need a double-null code.

## 6. Search log and limits

- **Searched (WebSearch, standard and extended):**
  - Shinkai–Hayward, GGS I/II/charged;
  - wormhole critical behaviour / type I / threshold / lifetime;
  - Torii–Shinkai and the higher-dimensional and Gauss–Bonnet evolutions;
  - Doroshkevich et al.;
  - charged and massive phantom wormholes (Bronnikov et al., Cremona et al., Batic–Dutykh);
  - phantom/ghost critical collapse; Caridi et al.; Nakonieczna et al.;
  - Brans–Dicke ω < −3/2 collapse; Liebling–Choptuik; Hirschmann–Eardley κ < 0;
  - Lorentzian-target σ-models; competing massless fields;
  - Roberts/Maeda self-similar wormholes; Hayward–Koyama;
  - mixed star + wormhole; phantom boson-star collapse; Clough et al.; recent wormhole NR (Kain, Shirokov);
  - the 2025 review [GHMG25].
- **Not covered:**
  - The full text of Novikov–Novikov 2019 (JETP 129, 495; paywalled, abstract read) and the journal versions of [CDK24],
    [NRM12] and [Fro97] (arXiv versions read).
- **Not read:**
  - Roberts 1989;
  - [G2]'s text (abstract only; GMG96 take their spectrum from it);
  - [MGM26] (quoted from choptuik-large-d);
  - the citers of [SH02] other than those opened (title and abstract only).
  - the radial spectrum of supercritical charged wormholes in [GGS09c], against the two unstable modes of [BGKKN25];
  - the quadrupole-perturbation paper and the rapidly rotating quasinormal-mode study that [SN26b] and [BGKKN26] cite.
- **Citers of [SH02]:** INSPIRE record 586606 had 222 citing records on 2026-11-24. All titles and 34 abstracts were read,
  and 11 papers were opened (#50; negative-mass-raw `I50-rpi5/quotes.md`, item 5). Only [SN26] calls the wormhole
  threshold a "type-I critical solution".
- **[Kai26] refs. 22–29**, from its TeX bibliography: [GGS09b], [DHNS09], [ST15], [ST17], Novikov–Novikov 2019, [NNR20],
  [CFK22], [Xu25]. Only [ST15] (one sentence), [ST17] and [Xu25] (qualitative) bear on a threshold.
- **[NRM12]'s figures** (#50): all are causal diagrams of constant-r lines; no mass, lifetime or exponent is plotted.
- **Journal references** were checked on 2026-11-13 against INSPIRE, arXiv and Crossref (#49,
  [references_check.md](references_check.md)). All arXiv ids were opened.
- **Coverage:** arXiv and INSPIRE as read on 2026-11-24 (#50).
- **AI-directed text:** none was found in the pages read.
- **Exponents across D (#44):** 74 queries, 2026-12-17: no wormhole rate beside γ(D) ([note](novelty/types_across_d44.md)).

## References

- [SH02] H. Shinkai, S. A. Hayward, "Fate of the first traversible wormhole: black-hole collapse or inflationary
  expansion", PRD 66, 044005 (2002), arXiv:gr-qc/0205041, doi:10.1103/PhysRevD.66.044005.
- [GGS09a] J. A. González, F. S. Guzmán, O. Sarbach, "Instability of wormholes supported by a ghost scalar field. I. Linear
  stability analysis", CQG 26, 015010 (2009), arXiv:0806.0608.
- [GGS09b] J. A. González, F. S. Guzmán, O. Sarbach, "… II. Nonlinear evolution", CQG 26, 015011 (2009), arXiv:0806.1370.
- [GGS09c] J. A. González, F. S. Guzmán, O. Sarbach, "On the instability of charged wormholes supported by a ghost scalar field",
  PRD 80, 024023 (2009), arXiv:0906.0420.
- [DHNS09] A. Doroshkevich, J. Hansen, I. Novikov, A. Shatskiy, "Passage of radiation through wormholes", arXiv:0812.0702
  (IJMPD 18, 1665 (2009)). A companion, arXiv:0811.2558, is withdrawn.
- [TS13] T. Torii, H. Shinkai, "Wormholes in higher dimensional space-time: exact solutions and their linear stability
  analysis", PRD 88, 064027 (2013), arXiv:1309.2058.
- [ST17] H. Shinkai, T. Torii, "Nonlinear dynamics in the Einstein–Gauss–Bonnet gravity", PRD 96, 044009 (2017),
  arXiv:1706.02070.
- [BFZ11] K. A. Bronnikov, J. C. Fabris, A. Zhidenko, "On the stability of scalar-vacuum space-times", arXiv:1109.6576
  (EPJC 71, 1791 (2011)).
- [BKZ12] K. A. Bronnikov, R. A. Konoplya, A. Zhidenko, "Instabilities of wormholes and regular black holes supported by a
  phantom scalar field", arXiv:1205.2224 (PRD 86, 024028 (2012)).
- [CPS20] F. Cremona, L. Pizzocchero, O. Sarbach, "Gauge-invariant spherical linear perturbations of wormholes in Einstein
  gravity minimally coupled to a self-interacting phantom scalar field", arXiv:1911.13103, PRD 101, 104061 (2020)
  (journal from the DOI on the arXiv page).
- [DFKKR13] V. Dzhunushaliev, V. Folomeev, B. Kleihaus, J. Kunz, E. Radu, "Rotating wormholes in five dimensions",
  arXiv:1309.2448 (PRD 88, 124028 (2013)).
- [BGKKKN26] J. L. Blázquez-Salcedo, L. M. González-Romero, F. S. Khoo, B. Kleihaus, J. Kunz, P. Navarro Moreno, "Exact
  rotating wormholes in five dimensions and their exceptional-point instability", arXiv:2610.38659 (v1, 28 Oct 2026; no
  journal reference on the arXiv page).
- [ABKK23] B. Azad, J. L. Blázquez-Salcedo, F. S. Khoo, J. Kunz, "Are slowly rotating Ellis-Bronnikov wormholes stable?",
  arXiv:2301.05243 (v2, 23 Nov 2023; PLB 848, 138349 (2024), journal reference from INSPIRE).
- [ABKK24] B. Azad, J. L. Blázquez-Salcedo, F. S. Khoo, J. Kunz, "Radial perturbations of Ellis-Bronnikov wormholes in slow
  rotation up to second order", arXiv:2403.08387 (v1, 13 Mar 2024; PRD 109, 124051 (2024)).
- [BGKKN25] J. L. Blázquez-Salcedo, L. M. González-Romero, F. S. Khoo, J. Kunz, P. Navarro Moreno, "Radial perturbations of
  charged wormholes" (v1 title "Charged wormholes can be long-lived"), arXiv:2510.11406 (v2, 13 Mar 2026; PLB 875, 140335
  (2026)).
- [BGKKN26] the same five authors, "Nonradial perturbations of static charged wormholes", arXiv:2607.18399 (v2, 8 Oct 2026;
  PRD 114, 084019 (2026)).
- [DFKK13] V. Dzhunushaliev, V. Folomeev, B. Kleihaus, J. Kunz, "Mixed neutron-star-plus-wormhole systems: linear stability
  analysis", PRD 87, 104036 (2013), arXiv:1302.5217.
- [Kai26] B. Kain, "Dynamical wormholes", arXiv:2602.18231 (2026).
- [SN26] N. M. Shirokov, I. Nachevsky, "Binary Ellis-Bronnikov wormholes in 3+1 numerical relativity: mergers, fly-bys and
  gravitational waves", arXiv:2610.13206 (v2, 24 Oct 2026; no journal reference on the arXiv page).
- [SN26b] N. M. Shirokov, I. Nachevsky, "Rotation slows the instability of Ellis-Bronnikov wormholes", arXiv:2610.29941
  (v2, 6 Nov 2026; no journal reference on the arXiv page).
- [Bra94] P. R. Brady, "Does scalar field collapse produce 'zero mass' black holes?", arXiv:gr-qc/9402023 (1994); journal
  CQG 11, 1255 (1994) from [Fro97]'s bibliography *(unverified against the publisher)*.
- [Hay03] S. A. Hayward, "Recent progress in wormhole dynamics", arXiv:gr-qc/0306051 (conference proceedings).
- [ST15] H. Shinkai, T. Torii, "Wormhole Dynamics", J. Phys. Conf. Ser. 574, 012056 (2015), doi:10.1088/1742-6596/574/1/012056.
- [NNR20] I. D. Novikov, D. I. Novikov, S. V. Repin, "Disintegration and expansion of wormholes", PRD 102, 124073 (2020),
  arXiv:2012.13788.
- [CFK22] K. Calhoun, B. Fay, B. Kain, "Matter traveling through a wormhole", PRD 106, 104054 (2022), arXiv:2210.04905.
- [Xu25] A. Xu, X. Y. Chew, D.-h. Yeom, "Dynamics of Bronnikov-Ellis wormhole with double-null simulation", JCAP 08 (2025)
  012, arXiv:2503.07610.
- [Shi26a] N. M. Shirokov, "Wormhole dynamics: nonlinear collapse and gravitational-wave emission", arXiv:2604.00071
  (2026, single-author preprint).
- [CCP26] G. Caridi, F. Corelli, P. Pani, "Challenging the weak cosmic censorship with phantom fields", arXiv:2603.13210
  (2026).
- [NRM12] A. Nakonieczna, M. Rogatko, R. Moderski, "Dynamical collapse of charged scalar field in phantom gravity",
  PRD 86, 044043 (2012), arXiv:1209.1203.
- [HY10] D. Hwang, D. Yeom, "Responses of the Brans–Dicke field due to gravitational collapses", CQG 27, 205002 (2010),
  arXiv:1002.4246.
- [GBH19] C. Gundlach, T. W. Baumgarte, D. Hilditch, "Critical phenomena in gravitational collapse with two competing
  massless matter fields", PRD 100, 104010 (2019), arXiv:1908.05971.
- [Mae09] H. Maeda, "Simple analytic model of wormhole formation", PRD 79, 024030 (2009), arXiv:0811.2962.
- [Fro97] A. V. Frolov, "Perturbations and critical behavior in the self-similar gravitational collapse of a massless
  scalar field", arXiv:gr-qc/9704040 (PRD 56, 6433 (1997)).
- [HK04] S. A. Hayward, H. Koyama, "How to make a traversable wormhole from a Schwarzschild black hole",
  arXiv:gr-qc/0406080 (PRD 70, 101502 (2004)).
- [Ber26] A. Bernal, V. Jaramillo, N. A. Montiel-Hernández, D. Núñez, N. Sanchis-Gual, "Gravitational confinement of ghost
  scalar fields in neutron stars", arXiv:2603.04400 (PRD 113, 104041 (2026)).
- [JJN23] V. Jaramillo, E. Jiménez-Vázquez, D. Núñez, "Confinement of exotic matter: static solutions",
  arXiv:2302.07889 (PRD 107, 064061 (2023)).
- [DMW23] P.-B. Ding, T.-X. Ma, T.-F. Fang, Y.-Q. Wang, "Study of boson stars with wormhole", arXiv:2305.19819
  (JHEP 04 (2024) 033).
- [CDK24] K. Clough, T. Dietrich, S. Khan, "What no one has seen before: gravitational waveforms from warp drive
  collapse", arXiv:2406.02466, doi:10.33232/001c.121868 (Open J. Astrophys., 2024).
- [GHMG25] C. Gundlach, D. Hilditch, J. M. Martín-García, "Critical phenomena in gravitational collapse",
  arXiv:2507.07636 (2025).
- [LRR07] C. Gundlach, J. M. Martín-García, "Critical phenomena in gravitational collapse", Living Rev. Relativ. 10, 5
  (2007), arXiv:0711.4620, doi:10.12942/lrr-2007-5.

Taken from choptuik-large-d `matter/LITERATURE.md` §11, where they were checked against arXiv/INSPIRE; their content was
not re-read here except [LC96], [HE97] and [GMG96] (§§III–VI read in #38):
- [GMG96] C. Gundlach, J. M. Martín-García, PRD 54, 7353 (1996), arXiv:gr-qc/9606072. δ = 0.883 ± 0.007, γ = 0.374 ± 0.001.
- [G2] C. Gundlach, "Understanding critical collapse of a scalar field", PRD 55, 695 (1997), arXiv:gr-qc/9604019,
  doi:10.1103/PhysRevD.55.695 (INSPIRE 417456; abstract read, in #38).
- [MGM26] S. Mittal, C. Gundlach, L. Martel, arXiv:2609.17207 (2026).
- [LC96] S. L. Liebling, M. W. Choptuik, PRL 77, 1424 (1996), arXiv:gr-qc/9606057.
- [HE97] E. W. Hirschmann, D. M. Eardley, PRD 56, 4696 (1997), arXiv:gr-qc/9511052.
- [HHS96] R. S. Hamadé, J. H. Horne, J. M. Stewart, CQG 13, 2241 (1996), arXiv:gr-qc/9511024.
- [EHH95] D. M. Eardley, E. W. Hirschmann, J. H. Horne, PRD 52, R5397 (1995), arXiv:gr-qc/9505041.
- [AH20b] R. Antonelli, E. Hatefi, JHEP 03 (2020) 180, arXiv:1912.06103.
- [HK21] E. Hatefi, A. Kuntz, EPJC 81 (2021), arXiv:2010.11603.
- [LTHA02] C. Lechner, J. Thornburg, S. Husa, P. C. Aichelburg, PRD 65, 081501 (2002), arXiv:gr-qc/0112008.
- [CCB96] M. W. Choptuik, T. Chmaj, P. Bizoń, PRL 77, 424 (1996), arXiv:gr-qc/9603051.
- [CHM99] M. W. Choptuik, E. W. Hirschmann, R. L. Marsa, PRD 60, 124011 (1999), arXiv:gr-qc/9903081.
- [BCG97] P. R. Brady, C. M. Chambers, S. M. C. V. Gonçalves, PRD 56, R6057 (1997), arXiv:gr-qc/9709014.

## Appendix: checks

**A1. Sign structure of the Roberts/Maeda family** (§2.4e; sympy, about 20 s):

```python
import sympy as sp
u, v, th, ph, C1, C2 = sp.symbols('u v theta phi C1 C2', real=True)
R = sp.sqrt(-u*v + C1*v**2 + C2*u**2); x = [u, v, th, ph]
g = sp.zeros(4); g[0,1] = g[1,0] = -1; g[2,2] = R**2; g[3,3] = R**2*sp.sin(th)**2; gi = g.inv()
Gam = lambda a,b,c: sum(gi[a,d]*(sp.diff(g[d,b],x[c])+sp.diff(g[d,c],x[b])-sp.diff(g[b,c],x[d])) for d in range(4))/2
G3 = [[[sp.simplify(Gam(a,b,c)) for c in range(4)] for b in range(4)] for a in range(4)]
Ric = lambda b,c: sp.simplify(sum(sp.diff(G3[a][b][c],x[a]) - sp.diff(G3[a][b][a],x[c])
      + sum(G3[a][a][d]*G3[d][b][c] - G3[a][c][d]*G3[d][b][a] for d in range(4)) for a in range(4)))
Rab = sp.Matrix(4,4,Ric); Rs = sp.simplify(sum(gi[a,b]*Rab[a,b] for a in range(4) for b in range(4)))
G = sp.simplify(Rab - Rs*g/2)
print(sp.simplify(G[0,1]), sp.factor(G[0,0]), sp.factor(G[1,1]))
```

Output: `0`, `-v**2*(4*C1*C2 - 1)/(2*(C1*v**2 + C2*u**2 - u*v)**2)`, `-u**2*(4*C1*C2 - 1)/(2*(C1*v**2 + C2*u**2 - u*v)**2)`.
A massless scalar needs G_uv = 0 and G_uu = ε(∂_uφ)²·(positive const). So ε = sign(1 − 4C₁C₂), as stated.

**A2. Arithmetic behind §1.3:**
- 1/√1.397 = 0.8461 ([TS13] n = 4) and 0.846 ([GGS09a] γ₁ = 0).
- 0.846/√2 = 0.598 against [SH02]'s 0.60 and 0.61.
- From [SH02] Table I: (8.42 − 6.98)/ln(4.38e-4/4.39e-5) = 0.626 and (6.98 − 5.64)/ln(4.32e-3/4.38e-4) = 0.585 per e-fold
  in x⁻.
- 1/(0.846 a) = 1.18/a against H ≈ 1.1/a.

**A3. Brans–Dicke target curvature** (§2.5), by hand. For A dσ² + e^{−σ}dψ²:
- K = −(1/(2√(EG)))∂_σ(G_σ/√(EG)) with E = A, G = e^{−σ}, so K = −1/(4A).
- With A = ω + 3/2 = 1/(8κ), K = −2κ.
