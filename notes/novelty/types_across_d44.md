# Type I and type II critical exponents across the dimension D: literature search (#44)

Plan written 2026-12-17 on rpi5, before the first query (plan commit `a9312f7`). Raw folder:
`negative-mass-raw/I44-rpi5` (queries, INSPIRE JSON, source hashes, greps). Searches and reading ran 2026-12-17 local,
which is 2026-12-18 UTC; the files and the tables below carry UTC dates. Checker: `types_across_d44.py`, run from the
repository root with the raw folder and the downloaded sources (kept outside both repositories; their sha256 sums are in
the raw folder) beside the checkout:

```
python3 notes/novelty/types_across_d44.py --raw ../negative-mass-raw/I44-rpi5 --papers ../negative-mass-i44-papers
python3 notes/novelty/types_across_d44.py --raw ../negative-mass-raw/I44-rpi5 --papers ../negative-mass-i44-papers --selftest
```

The first prints every check and exits 1 if any fails; the second runs the unbroken checker and then each of its
`--mutate=NAME` breaks (20 of them), and requires each to fail the check it names. Both outputs are in
`types_across_d44_output.txt`.

Nothing here claims novelty. The note records what the searches found and did not find, in the lists searched. A sentence
"not found" means: not in the records the queries returned, the citer lists screened and the texts read.

## The three questions

- **A.** Has any work compared a type I critical exponent (a static or periodic critical solution, lifetime
  T = −ln|p − p*|/λ + const) with a type II one (a self-similar critical solution, mass or size ∝ (p − p*)^γ) across the
  spacetime dimension D, in one matter model or across models?
- **B.** Is there a model in which the type of the threshold changes with D?
- **C.** In particular, has anyone set a wormhole (ghost-field) threshold's rate beside Choptuik's γ(D)?

Why it matters is narrower than the issue's first line. The graph it served (#43, on hold) compares γ(D) with 1/(W a),
and that crossing depends on the unit chosen for the wormhole, so it is not physical (#43, and #45's comment). This note
records what the literature says and draws no conclusion from the crossing.

## Answers

Each answer is "not found in the lists searched", with the nearest works. The works are recorded in
[literature.md](../literature.md) under "(#44)"; the evidence lines are claim ids (C, A, B) of the CLAIMS table below.

**A. Type I and type II exponents across D.** Not found. No tier 1 work (the tier table below). The nearest, all tier 2 or 3:

- One type I rate against dimension exists, with no type II partner. Sarbach–Lehner (SL05) give the lifetime law
  τ/R₀ ≃ −Γ ln|k − k_c| for critical bubbles in q + 3 dimensions, with Γ = 1/Ω, a unique unstable mode and Ω ≃ q^{1/2} for
  large q [C67, C31, C32, C33]. Its text has no type II exponent, no Choptuik exponent and no self-similar solution [A08].
  Ω is measured in the bubble's own length unit R₀ [C67], so it is not a number to set beside a dimensionless γ.
- The γ(D) papers give type II only, and none has an occurrence of "type I" or "lifetime" in its TeX [A02 to A07, A14, A15]:
  Garfinkle–Cutler–Duncan (D = 6), Birukou et al., Sorkin–Oren (D ≤ 11), Bland et al. (3.5 ≤ D ≤ 14), Rozali–Way (large D),
  Kol (the merger transition) and Álvarez-Gaumé et al. (a fluid at D = 5, 6, 7 and the axion–dilaton system at D = 4 to 10
  [B07, B08]). Their numbers are in the definitions table below.
- The 2025 review (GHMG25) tabulates the type per model and dimension but gives no exponents in the table [C08, C09, C10].
  The Living Review (LRR07) treats both types [C02], gives the type I lifetime law [C01], and gives γ at 5+1 [C04], at 4+1
  [C05] and up to D = 14 [C07] in separate places.
- Recent papers separate the two exponents inside one model without comparing across D: Wu (LD26) states the mass exponent
  as γ = (D − 3)γ_L [C47, C48] and a quantum Lyapunov exponent ω_q = D − 2 [C44] for a "Type I-like" feature [C45, C46],
  beside classical type II.
  Clark and coauthors (INF25, CP26, FLU26) give type II critical solutions in infinite D and 4 ≤ D ≤ 6 [C57, C49, B04].

**B. A model whose threshold type changes with D.** Not found. Nothing read says that a threshold is type I at one D and
type II at another for the same model and parameters. Items that come near, and why each does not qualify:

- GHMG25's table lists the perfect fluid P = kρ as type I in 2+1 and type II in 4+1, 5+1 and 6+1 [C09, C10]. The table does
  not say the type changes with D. Its 2+1 row conflicts with FL21, which finds type I for κ ≲ 0.42 and type II for
  κ ≳ 0.43 at 2+1 [C40, C41] (Discrepancies, item 3). So at D = 2+1 the type is set by κ.
- Deppe et al. (EGB): D = 5 has a radius gap "suggestive of a first order transition" and D = 6 has no evidence of one
  [C52, C54]. They attribute the gap to the dimensionful Gauss–Bonnet parameter [C53]. It is a statement about a gap in black
  hole radius in one model, with the coupling fixed in units of the initial data, not a classification of the threshold.
- Kol's D* = 10 is the dimension above which the off-critical oscillations of the scaling law are predicted to disappear
  [C26]. It is not a change of type.
- LD26 calls a quantum effect "Type I-like" [C46]. QC25 says that whether quantum critical collapse stays type II, goes
  to type I with a mass gap or has new features "remains under debate" [C43]. Both tie it to the quantum treatment, not
  to D. The fluid in FL21 changes type with κ, not D.
- EYM17 (D = 4): "in the general system type I disappears" [C59], a change with a model parameter.
- Flat-space statements: GHMG25 line 3426 says the existence and type of blowup of a flat-space PDE depend on dimensionless
  parameters [C11]. Its "type I" and "type II" there are blowup terms and run the other way from critical collapse's.
  Bizoń–Tabor treat Yang–Mills blowup without gravity [C61].
- FLU26 reports that in a type II perfect-fluid CSS family the sonic point changes character near D ≃ 4.58 as w → 0
  [C50]. It stays type II.

**C. A wormhole threshold's rate beside γ(D).** Not found. What exists on the wormhole side:

- Shinkai–Hayward (SH02): collapse time ∝ E₀^−0.60 (ghost pulse) and E₀^−0.61 (normal pulse), "critical behaviour reminiscent
  of that found by Choptuik" [C35, C36, C37]. 3+1 only. No dimension, no comparison with a Choptuik exponent.
- Torii–Shinkai (TS13): growth rates of the unstable mode for D = 4 to 11, 20, 50 and 100, and the sentence that the time
  scale becomes shorter as n grows [C34]. No critical-collapse language at all [A09].
- González–Guzmán–Sarbach II (GGS09b): the TeX has no occurrence of "critical" [A01].
- Shirokov–Nachevsky (SN26): "consistent with a type-I critical solution", and the scaling is not established [C38, C39].
  3+1.
- Phantom-field and wormhole papers in the trails: a phantom field driving a 3+1 black hole to a near-extremal type I
  logarithmic law [B01] (abstract only; a black hole, not a wormhole), and a probe field on a fixed Ellis wormhole [B02]
  (abstract only; not a collapse threshold).

Both rates in A and C depend on a unit: Sarbach–Lehner's Ω is in units of R₀ [C67], and the wormhole's λ depends on the
throat scale. A type II exponent is dimensionless. The note draws nothing from that for #43.

## The exponent definitions that a comparison must respect

The γ(D) papers do not all mean the same quantity. It matters here because a type I rate is the exponent of a time, and
any comparison with γ needs to say which γ.

| paper | what its γ is the exponent of | evidence |
|---|---|---|
| GCD99 (D = 6, 0.424) | length: curvature ∝ (p* − p)^−2γ, and M_BH ∝ (p − p*)^((n−3)γ) | C58 |
| SO05 | a length: [length] ∝ \|p − p*\|^γ | C22 |
| BPBKH05 | the same length exponent (XZ26 call it the "horizon-radius" exponent) | C21 |
| K05 | the mass: M_BH ≃ (p − p*)^γ, with γ ≃ 0.374 in 4d and 0.424 in 6d (Table 2) | C27, C28, C29, C30 |
| LD26 | γ = (D − 3)γ_L, "equals the length exponent only in 4d" | C47, C48 |
| LRR07 | calls GCD99's 0.424 "mass scaling" | C03 |

Kol's 6d entry 0.424 [C30] equals GCD99's length exponent [C04], while Kol defines γ through M_BH [C27] and GCD99's mass
scales with the exponent (n − 3)γ [C58]. The note does not resolve which quantity Kol's table gives; it is reported in
Discrepancies (item 8). LRR07's wording is item 4. A type I rate is the exponent of a time, so it compares with the exponent
of a length, and the mass exponent is (D − 3) times that.

Bland et al.'s fit γ = A(1 − e^(−C D)) with A ∼ B ∼ 0.466 and C ∼ 0.408 [C15, C17] reproduces the published points of
two other papers, as a sanity check on the transcription of the fit. The checker computes this table (the values come from
the claims named):

<!-- FIT -->
| quantity | value | tol | source |
|---|---|---|---|
| A | 0.466 | - | C17 |
| C | 0.408 | - | C17 |
| γ(4) | 0.374 | 0.002 | C29 (Kol, Table 2) |
| γ(6) | 0.424 | 0.002 | C30 (Kol, Table 2); C04 (GCD99 through LRR07) |
| γ(5) | 0.4131 | 0.010 | C05 (Bland–Kunstatter through LRR07; a fit residual, not a measurement) |
<!-- /FIT -->

Bland et al. also give a second fit, γ = 0.4727 − 1.527/(D − 3) [C19], which diverges at D = 3. They do not observe the
maximum near D = 11 that Sorkin–Oren extrapolate to 11 ≤ D ≤ 13 [C18, C24]; Sorkin–Oren say the D = 11 decrease may be
numerical [C23]. Rozali–Way say it "remains unclear whether γ = 1/2 corresponds to the universal critical exponent" [C13],
and Bland et al.'s asymptote is 0.466, not 1/2 [C16, C14].

## What counts as a closest work

A paper is read, not recalled: its text from the arXiv TeX source (or an open-access publisher page), the sentences quoted
in the record found by search. A paywalled text is recorded as "abstract only". Tiers, in order:

| tier | the paper | answers |
|---|---|---|
| 1 | puts a type I quantity (λ, a lifetime law, a mass gap) and a type II quantity (γ, Δ) for the same model at two or more D, in one table, figure or sentence | A |
| 1 | states that a model's threshold is type I in some D and type II in others, or gives the D range of each | B |
| 1 | sets a wormhole or ghost-field threshold's rate beside γ(D) or Choptuik's exponents | C |
| 2 | gives a type I rate or lifetime law at two or more D (one model) | A, in part |
| 2 | gives γ(D) at two or more D and says anything about type I | A, in part |
| 2 | says in words that the type of threshold, or the existence of type I, depends on D, without a result | B, in part |
| 3 | a type I threshold at one D ≠ 4, or a D-dependence of a quantity that is neither λ nor γ | background |

A tier 1 hit is a closest work. When there is none, the closest works are the tier 2 papers, ranked by how many of A, B, C
they touch. Each is recorded in `notes/literature.md` with what it does and does not contain.

## Closest works found

No tier 1 work was found. The table lists tier 2 and 3 papers read. "TeX" means the arXiv source was read, "abstract only"
means the title and abstract were read (the INSPIRE record) and nothing more. Evidence ids are in CLAIMS.

<!-- CLOSEST -->
| key | tier | read | contains | does not contain | evidence |
|---|---|---|---|---|---|
| SL05 | 2 | TeX | A type I lifetime law for critical bubbles in q + 3 dimensions: τ/R₀ ≃ −Γ ln of the distance to the critical parameter, Γ = 1/Ω, one unstable mode, Ω a function of q only, Ω ≃ q^1/2 for large q. | A type II exponent, a Choptuik exponent or a self-similar solution (Choptuik appears once, in the acknowledgments). Ω is in units of R₀. | C67 C31 C32 C33 A08 |
| GHMG25 | 2 | TeX | A table of the type of threshold per model and per dimension (perfect fluid: 2+1 type I, 4+1 to 6+1 type II; real scalar field: 2+1 type II); cites SL05 for type I in q + 3 dimensions. | Exponents in the table, a comparison across D, a statement that the type changes with D. The 2+1 fluid row is type I only. | C08 C09 C10 C11 C68 |
| LRR07 | 2 | TeX | The type I lifetime law; both types treated; γ at 5+1 (0.424), at 4+1 (0.4131, and the holographic prediction 0.409552) and numerical γ and Δ up to D = 14. | A type I quantity at more than one D, or a comparison of a type I rate with γ(D). Calls the 0.424 "mass scaling". | C01 C02 C03 C04 C05 C06 C07 |
| DEPPE12 | 2 | TeX | Einstein–Gauss–Bonnet scalar collapse at D = 5 and 6: a radius gap at D = 5, "suggestive of a first order transition", and none at D = 6, tied to the dimensionful Gauss–Bonnet parameter. | A lifetime law or any type I exponent; any D other than 5 and 6. | C51 C52 C53 C54 |
| FL21 | 3 | TeX | One model with both types: the 2+1 perfect fluid is type I for κ ≲ 0.42 and type II for κ ≳ 0.43; its type II solution is quasistatic, not self-similar. | Any D other than 2+1. | C40 C41 C42 |
| FL21B | 3 | abstract only | The rotating 2+1 fluid: type I for κ ≲ 0.42. | Any D other than 2+1. | B03 |
| LD26 | 3 | TeX | Quantum critical collapse at large D: the mass exponent γ = (D − 3)γ_L, a quantum Lyapunov exponent ω_q = D − 2 and a "Type I-like" feature, beside classical type II. | A classical type I rate, or a table of both exponents against D. | C44 C45 C46 C47 C48 |
| QC25 | 3 | TeX | Says that whether quantum critical collapse remains type II, goes to type I with a mass gap or has new features "remains under debate". | A comparison across D; an exponent. | C43 |
| K05 | 3 | TeX | Type II across D at the merger transition: Δ and γ (4d 3.45 and 0.374, 6d 3.03 and 0.424), M_BH ≃ (p − p*)^γ, D* = 10, a call to study various D. | Type I, a mass gap or a lifetime. | C25 C26 C27 C28 C29 C30 A04 |
| SO05 | 3 | TeX | Type II γ(D) for D ≤ 11 with an extrapolated extremum in 11 ≤ D ≤ 13; γ as a length exponent. | Type I, a mass gap or a lifetime. | C22 C23 C24 A06 |
| BPBKH05 | 3 | TeX | Type II γ(D), 3.5 ≤ D ≤ 14, the fit 0.466(1 − e^(−0.408 D)), a second fit 0.4727 − 1.527/(D − 3), no maximum near D = 11. | Type I, a mass gap or a lifetime. | C15 C16 C17 C18 C19 A03 B06 |
| GCD99 | 3 | TeX | Type II at D = 6; mass M ∝ (p − p*)^((n − 3)γ). | Type I, a mass gap or a lifetime. | C58 A02 |
| BHKVO02 | 3 | TeX | Scalar collapse in any D; says in words that two types of behavior are observed near the transition. | The words "type I" (A05 = 0); an exponent for the second behavior. | C63 A05 |
| RW18 | 3 | TeX | Large D scalar stars, γ = 1/2, "it remains unclear whether" that is the universal exponent; shows Bland's trend. | Type I or a lifetime. | C12 C13 C14 A07 |
| XZ26 | 3 | TeX | Attributes the exponential fit 0.466(1 − e^(−0.408 D)) to Bland et al. and calls the exponent the "horizon-radius" exponent. | A type I rate. | C20 C21 |
| AGH11 | 3 | TeX | Axion–dilaton collapse, D = 4 to 10, type II exponents. | Type I, a mass gap or a lifetime. | B07 A14 |
| AGGSV08 | 3 | TeX | Perfect-fluid collapse in any D, Choptuik exponent computed at d = 5, 6, 7. | Type I, a mass gap or a lifetime. | B08 A15 |
| EXP19 | 3 | TeX | Critical exponents of self-similar collapse depend on the spacetime dimension. | Type I, a mass gap or a lifetime. | C56 A13 |
| INF25 | 3 | TeX | Infinite-D CSS critical solutions; critical dimensions D = 6 and D = 10. | Type I beyond one defining sentence. | C57 A11 |
| CP26 | 3 | TeX | Infinite-D universality; γ = 1/k from the growing mode. | Type I, a mass gap or a lifetime. | C49 A12 |
| FLU26 | 3 | TeX | A type II perfect-fluid CSS family over 4 ≤ D ≤ 6; the sonic point changes character near D ≃ 4.58. | Type I beyond one defining sentence. | C50 A16 B04 |
| GP12 | 3 | TeX | EGB at D = 5: both the self-similarity and the mass scaling disappear at small mass. | A type I exponent. | C55 |
| ST17 | 3 | TeX | EGB nonlinear evolutions; says the nonlinear dynamics depends on the dimensionality. | Type I or type II as terms; a mass gap. | C62 A10 |
| SUR26 | 3 | TeX | EGB scalar collapse, characteristic formulation. | Type I. | A18 |
| EYM17 | 3 | TeX | Einstein–Yang–Mills at D = 4: "in the general system type I disappears". | Any D ≠ 4. | C59 |
| CCB96 | 3 | TeX | Einstein–Yang–Mills at D = 4: type I behavior with the static Bartnik–McKinnon critical solution. | Any D ≠ 4. | C64 |
| BCG97 | 3 | TeX | Massive scalar at D = 4: both types and their phases. | Any dimension other than four. | C65 A17 |
| CS22 | 3 | TeX | Massive complex scalar at D = 4: type I and II by the width of the initial data. | Any D ≠ 4. | C60 |
| BT01 | 3 | TeX | Flat-space Yang–Mills blowup, no gravity; says the mechanism of singularity formation depends on the dimension. | Gravity. | C61 |
| QF26 | 3 | TeX | States that the Choptuik phenomenon is now understood as type II critical collapse. | Type I or D. | C66 |
| TS13 | wormhole | TeX | Ghost wormholes in D dimensions: instability growth rates for D = 4 to 11, 20, 50, 100; the time scale becomes shorter as n grows. | Critical-collapse language of any kind; a Choptuik exponent. | C34 A09 |
| SH02 | wormhole | TeX | Ghost and normal pulses on a 3+1 wormhole: collapse time ∝ E₀^−0.60 and E₀^−0.61, "reminiscent of" Choptuik. | D ≠ 4; a comparison with an exponent. | C35 C36 C37 |
| SN26 | wormhole | TeX | 3+1 binary wormholes: "consistent with a type-I critical solution"; the scaling is not established. | D ≠ 4; a rate. | C38 C39 |
| GGS09b | wormhole | TeX | Nonlinear stability of the ghost-scalar wormholes (decay to a black hole or expansion). | The word "critical" anywhere in its TeX. | A01 |
| EMS26 | wormhole | abstract only | A phantom field driving an Einstein–Maxwell–scalar black hole near extremality; type I logarithmic law of the residence time. | A wormhole; a D comparison. | B01 |
| ELL26 | wormhole | abstract only | A probe scalar field on a fixed Ellis wormhole: exact threshold spectrum. | A collapse threshold or a backreacted wormhole. | B02 |
| HC00 | 3 | abstract only | Type I critical solutions of a boson star plus massless scalar in spherical symmetry. | A D comparison in the abstract. | B09 |
| L2010 | 3 | abstract only | Axion–dilaton critical collapse (continuous self-similar solutions). | Type I; a comparison across D. | B10 |
| NDF99 | 3 | abstract only | N-dimensional spherically symmetric spacetimes; FRW-like perfect-fluid solutions joined to model collapse. | A critical threshold, either type. | B05 B11 |
<!-- /CLOSEST -->

Flagged records of the trail screens that were opened or read by abstract, with what each is:

<!-- FLAGGED -->
| recid | arXiv | cites | screen hit | read | what it is |
|---|---|---|---|---|---|
| 822042 | 0906.0420 | GGS09a, GGS09b | wormhole/ghost+critical | abstract only | Charged generalization of the ghost-scalar wormhole stability analysis of GGS09a and GGS09b. |
| 823351 | 0906.3044 | SL05 | soliton/gap+critical+dim | abstract only | Short review of electric and magnetic black strings in 5D with one compact dimension; the "threshold unstable mode" is the Gregory–Laflamme mode. |
| 1408860 | 1512.02999 | BCG97, CCB96, LRR07 | typeI+typeII | abstract only | Spherical neutron-star collapse driven by a velocity profile or a scalar shell; type I critical phenomena of TOV stars. |
| 1603086 | 1706.02070 | GGS09a, GGS09b, TS13 | wormhole/ghost+critical | see above | in the closest-works table as ST17 |
| 1643001 | 1712.04458 | CCB96, LRR07 | typeI+typeII | see above | in the closest-works table as EYM17 |
| 1684230 | 1807.10283 | BPBKH05, GCD99, SO05 | soliton/gap+critical+dim | see above | in the closest-works table as RW18 |
| 1770176 | 1912.05315 | GGS09a | wormhole/ghost+critical | abstract only | A brane-world family that interpolates between black holes and wormholes; echoes in the quasinormal ringing, no collapse threshold. |
| 1811928 | 2008.06774 | BCG97, CCB96, LRR07 | typeI+typeII | abstract only | Critical black hole formation with different types of critical process; screen hit is type I + type II only, no dimension keyword. |
| 1822983 | 2010.07561 | TS13 | wormhole/ghost+critical | abstract only | Static Einstein–phantom-scalar solutions in n(≥4) dimensions, generated as (A)dS seeds; global structure. |
| 1860805 | 2104.11940 | LRR07 | soliton/gap+critical+dim; typeI+dim; typeI+typeII | see above | in the closest-works table as FL21 |
| 1902065 | 2108.03643 | LRR07 | typeI+dim; typeI+typeII | see above | in the closest-works table as FL21B |
| 1905678 | 2108.06355 | BCG97, LRR07 | typeI+typeII | abstract only | Dominant exponents across the boundary between dispersal and collapse: type II keeps the reciprocal of Choptuik's value, type I varies; dimension not stated in the abstract. |
| 2091242 | 2206.01389 | BCG97, CCB96, LRR07 | typeI+typeII | see above | in the closest-works table as CS22 |
| 2175934 | 2211.01394 | LRR07 | soliton/gap+critical+dim | abstract only | Continuously self-similar gravitational dynamics in two dimensions with a dilaton. |
| 2669609 | 2306.09990 | LRR07 | typeI+typeII | abstract only | Primordial black hole formation during inflation through trapped vacuum bubbles. |
| 2698669 | 2306.15198 | TS13 | wormhole/ghost+critical | abstract only | New exact Einstein–phantom-scalar solutions: accelerated wormholes in AdS. |
| 2877374 | 2502.05486 | GGS09a, GGS09b | wormhole/ghost+critical | abstract only | Quasinormal modes of massive static phantom wormholes by the spectral method; purely imaginary modes and an instability range. |
| 2966695 | 2509.03584 | BCG97, BHKVO02, CCB96, GCD99, GHMG25 | soliton/gap+critical+dim; typeI+dim; typeI+typeII | see above | in the closest-works table as QC25 |
| 3111470 | 2601.18191 | BCG97, CCB96 | typeI+typeII | abstract only | Massive scalar collapse in semiclassical loop quantum gravity, spherical symmetry: two types of critical behavior as in the classical case. |
| 3129166 | 2603.13210 | BCG97 | wormhole/ghost+critical | abstract only | Spherical collapse of a phantom scalar field as a test of weak cosmic censorship. |
| 3210648 | 2610.01964 | LRR07 | soliton/gap+critical+dim | abstract only | Automatic differentiation to locate critical solutions, with scalar critical collapse as the test. |
| 3215465 | 2610.20705 | GHMG25, RW18 | soliton/gap+critical+dim | see above | in the closest-works table as LD26 |
| 3221586 | 2611.00541 | GGS09a, GGS09b | wormhole/ghost+critical | see above | in the closest-works table as ELL26 |
| 3221863 | 2611.00792 | BCG97, CCB96, LRR07 | wormhole/ghost+critical | see above | in the closest-works table as EMS26 |
| 3226663 | 2611.12838 | GGS09a | wormhole/ghost+critical | abstract only | Scalar quasinormal modes of the exact spinning Morris–Thorne wormhole. |
| 448088 | gr-qc/9709014 | CCB96 | typeI+typeII | see above | in the closest-works table as BCG97 |
| 497094 | gr-qc/9903081 | BCG97, CCB96 | typeI+typeII | abstract only | Einstein–Yang–Mills collapse: a new critical behavior separating black holes formed by type I collapse from those formed by type II collapse (D = 4). |
| 468359 | hep-th/9803158 | BCG97, CCB96 | wormhole/ghost+critical | abstract only | A domain wall near a Schwarzschild black hole (generalized Plateau problem); no collapse threshold. |
| 2070770 | none | LRR07 | soliton/gap+critical+dim; typeI+dim | abstract only | A thesis with a German title: neutron stars in axisymmetry with the Whisky2D code; critical behavior of colliding neutron stars. |
<!-- /FLAGGED -->

## Where it stands (read before the first query)

- `notes/critical_ghost.md` §6 lists the searches done so far. None was aimed at a comparison across D.
- #27 (closed; `notes/novelty/paper3_prior27.md`, raw `I27-negative-mass-sprite3`) searched the large-D wormhole growth
  rate: 41 queries (Q01 to Q41) and four citation trails, 550 records. Its Q20 is the only query that touched large-D
  critical collapse. Its stored citer lists (Torii–Shinkai 2013: 65, González–Guzmán–Sarbach I: 251 and II: 163) are
  reused here from that raw folder, read only. Its queries are not repeated; they are cited as "#27 Qnn".
- #50 (closed; raw `I50-rpi5`) read the citers of Shinkai–Hayward 2002 (222 records). Only Shirokov–Nachevsky 2026 calls
  the wormhole threshold a "type-I critical solution".
- choptuik-large-d records the type II side across D (`GAMMA.md`, `LARGE_D.md`, `matter/LITERATURE.md`, read-only through
  `gh api`). Their papers are leads: each one relied on here is read and verified from its own source.
  - γ(D) papers named there: Garfinkle–Cutler–Duncan 1999, Sorkin–Oren 2005, Bland et al. 2005, Rozali–Way 2018,
    Álvarez-Gaumé and co-authors (fluids in D = 5 to 7; axion–dilaton D = 4 to 10).
  - Type I models named there: SU(2) Einstein–Yang–Mills (type I Bartnik–McKinnon and type II at D = 4; "D = 5
    non-self-similar; D ≥ 6 CSS" is about flat-space Yang–Mills blowup, not a threshold type) and the massive scalar
    (Brady–Chambers–Gonçalves 1997, D = 4 only in that table).

## Seeds

Identifiers below come from the notes named; each is verified by an INSPIRE lookup (the identification queries) before any
use. A seed whose lookup disagrees is reported as a discrepancy.

| seed | role | from |
|---|---|---|
| Garfinkle–Cutler–Duncan 1999 | type II, γ at D = 6 | choptuik-large-d notes |
| Birukou, Husain, Kunstatter, Vaz, Olivier 2002 | type II, scalar collapse in any D | search by title |
| Sorkin–Oren 2005 | type II, γ(D) to D = 14 | choptuik-large-d `GAMMA.md` |
| Bland et al. 2005 | type II, γ(D) to D = 14 | choptuik-large-d `GAMMA.md` |
| Rozali–Way 2018 | large D, scalar stars, threshold | `GAMMA.md`, #27 |
| Álvarez-Gaumé and co-authors 2009, 2012 | type II, fluids and axion–dilaton, several D | `matter/LITERATURE.md` |
| Gundlach–Martín-García 2007 (Living Reviews) | review, type I and II | `critical_ghost.md` [LRR07] |
| Gundlach–Hilditch–Martín-García 2025 | review | `critical_ghost.md` [GHMG25] |
| Brady–Chambers–Gonçalves 1997 | type I and II, massive scalar, D = 4 | `matter/LITERATURE.md` |
| Choptuik–Chmaj–Bizoń 1996 | type I and II, EYM, D = 4 | `matter/LITERATURE.md` |
| Bizoń–Tabor 2001 | YM blowup in D ≥ 5, no gravity | `matter/LITERATURE.md` |
| Shirokov–Nachevsky 2026 (2610.13206) | wormhole as "type-I critical solution" | `critical_ghost.md` [SN26] |
| Torii–Shinkai 2013, Shinkai–Torii 2015, 2017 | ghost wormhole λ(D); EGB evolutions | #27 (recids reused) |

## Queries

Every row has a date and a hit count. INSPIRE's count is `hits.total`; the arXiv API's is `totalResults`; a web search's is
the number of results returned. One request at a time: INSPIRE at most one per second (the helper waits 3 s), the arXiv API
at most one per three seconds (6 s), a generic User-Agent. `refersto:recid:` is used for citers, as in #27. The status
column is `planned` for a row in the plan commit and `added` for any row added later. The plan's placeholders in Q14 to Q24
are replaced by the record ids that Q01 to Q13 returned. A query that fails on syntax is kept with its count and redone as
an `added` row. Web searches are made in standard mode; none was repeated in extended mode.

<!-- QUERIES -->
| id | date (UTC) | source | query | hits | status |
|---|---|---|---|---|---|
| Q01 | 2026-12-18 | INSPIRE | `t "Choptuik scaling in six dimensions"` | 1 | planned |
| Q02 | 2026-12-18 | INSPIRE | `t "Scalar field collapse in any dimension"` | 2 | planned |
| Q03 | 2026-12-18 | INSPIRE | `arxiv:hep-th/0502034` | 1 | planned |
| Q04 | 2026-12-18 | INSPIRE | `arxiv:gr-qc/0507088` | 1 | planned |
| Q05 | 2026-12-18 | INSPIRE | `arxiv:1807.10283` | 1 | planned |
| Q06 | 2026-12-18 | INSPIRE | `arxiv:1108.0078` | 1 | planned |
| Q07 | 2026-12-18 | INSPIRE | `arxiv:0804.1464` | 1 | planned |
| Q08 | 2026-12-18 | INSPIRE | `arxiv:0711.4620` | 1 | planned |
| Q09 | 2026-12-18 | INSPIRE | `arxiv:2507.07636` | 1 | planned |
| Q10 | 2026-12-18 | INSPIRE | `arxiv:gr-qc/9709014` | 1 | planned |
| Q11 | 2026-12-18 | INSPIRE | `arxiv:gr-qc/9603051` | 1 | planned |
| Q12 | 2026-12-18 | INSPIRE | `arxiv:math-ph/0105016` | 1 | planned |
| Q13 | 2026-12-18 | INSPIRE | `arxiv:2610.13206` | 1 | planned |
| Q14 | 2026-12-18 | INSPIRE | `refersto:recid:505541` | 31 | planned |
| Q15 | 2026-12-18 | INSPIRE | `refersto:recid:581516` | 32 | planned |
| Q16 | 2026-12-18 | INSPIRE | `refersto:recid:676110` | 58 | planned |
| Q17 | 2026-12-18 | INSPIRE | `refersto:recid:687871` | 40 | planned |
| Q18 | 2026-12-18 | INSPIRE | `refersto:recid:1684230` | 14 | planned |
| Q19 | 2026-12-18 | INSPIRE | `refersto:recid:921566` | 16 | planned |
| Q20 | 2026-12-18 | INSPIRE | `refersto:recid:768973` | 311 | planned |
| Q20p2 | 2026-12-18 | INSPIRE | `refersto:recid:768973 (page 2)` | 311 | added |
| Q21 | 2026-12-18 | INSPIRE | `refersto:recid:2944628` | 35 | planned |
| Q22 | 2026-12-18 | INSPIRE | `refersto:recid:448088` | 112 | planned |
| Q23 | 2026-12-18 | INSPIRE | `refersto:recid:417159` | 165 | planned |
| Q24 | 2026-12-18 | INSPIRE | `refersto:recid:3213722` | 2 | planned |
| Q25 | 2026-12-18 | INSPIRE | `(abstracts.value:"type I" or abstracts.value:"type-I") and (abstracts.value:"type II" or abstracts.value:"type-II") and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior") and (abstracts.value:"dimension*")` | 0 | planned |
| Q26 | 2026-12-18 | INSPIRE | `(abstracts.value:"type I" or abstracts.value:"type-I") and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior") and (abstracts.value:"higher dimension*" or abstracts.value:"higher-dimension*" or abstracts.value:"arbitrary dimension*" or abstracts.value:"D dimensions")` | 0 | planned |
| Q27 | 2026-12-18 | INSPIRE | `t "critical collapse" and (t dimension* or t "dimensional")` | 17 | planned |
| Q28 | 2026-12-18 | INSPIRE | `abstracts.value:"mass gap" and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena") and abstracts.value:"dimension*"` | 1 | planned |
| Q29 | 2026-12-18 | INSPIRE | `(t "boson star*" or t "soliton star*" or t oscillaton* or t "Proca star*") and abstracts.value:"critical" and (abstracts.value:"higher dimension*" or t dimension*)` | 0 | planned |
| Q30 | 2026-12-18 | INSPIRE | `abstracts.value:"Yang-Mills" and abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"higher dimension*" or abstracts.value:"dimension*" or t dimension*)` | 4 | planned |
| Q31 | 2026-12-18 | INSPIRE | `abstracts.value:"Gauss-Bonnet" and abstracts.value:"critical" and abstracts.value:collapse` | 7 | planned |
| Q32 | 2026-12-18 | INSPIRE | `abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"dimension dependence" or abstracts.value:"dependence on the dimension" or abstracts.value:"depends on the dimension" or abstracts.value:"critical dimension")` | 3 | planned |
| Q33 | 2026-12-18 | INSPIRE | `(t wormhole* or abstracts.value:wormhole*) and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior" or abstracts.value:"Choptuik" or abstracts.value:"type I")` | 23 | planned |
| Q34 | 2026-12-18 | INSPIRE | `(abstracts.value:phantom or abstracts.value:ghost) and (abstracts.value:"critical collapse" or abstracts.value:Choptuik) and abstracts.value:"dimension*"` | 0 | planned |
| Q35 | 2026-12-18 | INSPIRE | `abstracts.value:"lifetime" and abstracts.value:"critical" and abstracts.value:"unstable mode" and abstracts.value:"dimension*" and abstracts.value:"collapse"` | 0 | planned |
| Q36 | 2026-12-18 | INSPIRE | `(abstracts.value:"massive scalar" or abstracts.value:Proca or abstracts.value:"complex scalar") and abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"higher dimension*" or t dimension*)` | 0 | planned |
| Q37 | 2026-12-18 | INSPIRE | `ft "type I" and ft "type II" and ft "critical collapse" and ft "spacetime dimension"` | 18 | planned |
| Q38 | 2026-12-18 | arXiv API | `abs:"critical collapse" AND abs:"type I" AND abs:dimension` | 0 | planned |
| Q39 | 2026-12-18 | arXiv API | `abs:critical AND abs:"type I" AND (abs:"higher dimension" OR abs:"higher-dimensional")` | 5 | planned |
| Q40 | 2026-12-18 | arXiv API | `abs:Choptuik AND abs:dimension AND abs:wormhole` | 0 | planned |
| Q41 | 2026-12-18 | arXiv API | `abs:critical AND abs:collapse AND abs:"mass gap" AND abs:dimension` | 3 | planned |
| Q42 | 2026-12-18 | arXiv API | `abs:"boson star" AND abs:critical AND abs:"higher dimension"` | 1 | planned |
| Q43 | 2026-12-18 | arXiv API | `abs:"Einstein-Yang-Mills" AND abs:critical AND abs:dimension` | 5 | planned |
| Q44 | 2026-12-18 | arXiv API | `abs:critical AND abs:"type II" AND abs:"type I" AND abs:"spacetime dimension"` | 3 | planned |
| Q45 | 2026-12-18 | arXiv API | `abs:threshold AND abs:"black hole" AND abs:wormhole AND abs:critical AND abs:scalar` | 1 | planned |
| Q46 | 2026-12-18 | web (standard) | `type I and type II critical collapse dependence on spacetime dimension` | 10 | planned |
| Q47 | 2026-12-18 | web (standard) | `type I critical collapse higher dimensions boson star soliton star threshold lifetime scaling` | 10 | planned |
| Q48 | 2026-12-18 | web (standard) | `critical collapse threshold changes from type I to type II with dimension` | 10 | planned |
| Q49 | 2026-12-18 | web (standard) | `ghost scalar wormhole critical exponent compared with Choptuik exponent dimension` | 10 | planned |
| Q50 | 2026-12-18 | web (standard) | `type I critical collapse Einstein-Gauss-Bonnet higher dimensions` | 10 | planned |
| Q51 | 2026-12-18 | web (standard) | `Bartnik-McKinnon higher dimensions critical collapse type I Einstein-Yang-Mills` | 10 | planned |
| Q52 | 2026-12-18 | web (standard) | `growth rate of the unstable mode versus dimension critical collapse Lyapunov exponent soliton` | 10 | planned |
| Q53 | 2026-12-18 | web (standard) | `mass gap critical collapse dimension dependence type I` | 10 | planned |
| Q54 | 2026-12-18 | INSPIRE | `abstracts.value:"type I" and abstracts.value:"type II" and abstracts.value:critical and abstracts.value:collapse` | 16 | added |
| Q55 | 2026-12-18 | INSPIRE | `abstracts.value:"type I" and abstracts.value:"type II" and abstracts.value:critical and abstracts.value:collapse and abstracts.value:dimension*` | 5 | added |
| Q56 | 2026-12-18 | INSPIRE | `abstracts.value:"type I" and abstracts.value:critical and abstracts.value:collapse and (abstracts.value:"higher dimensions" or abstracts.value:"higher dimension" or abstracts.value:"higher-dimensional" or abstracts.value:"arbitrary dimension" or abstracts.value:"D dimensions" or abstracts.value:"any dimension")` | 2 | added |
| Q57 | 2026-12-18 | INSPIRE | `(t "boson star" or t "boson stars" or t "soliton star" or t "soliton stars" or t oscillaton or t oscillatons or t "Proca star" or t "Proca stars") and abstracts.value:critical and (abstracts.value:"higher dimensions" or t dimensions or t dimensional)` | 4 | added |
| Q58 | 2026-12-18 | INSPIRE | `(abstracts.value:phantom or abstracts.value:ghost) and (abstracts.value:"critical collapse" or abstracts.value:Choptuik) and abstracts.value:dimension*` | 0 | added |
| Q59 | 2026-12-18 | INSPIRE | `abstracts.value:lifetime and abstracts.value:critical and abstracts.value:collapse and abstracts.value:dimension*` | 1 | added |
| Q60 | 2026-12-18 | INSPIRE | `(abstracts.value:"massive scalar" or abstracts.value:Proca or abstracts.value:"complex scalar") and abstracts.value:critical and abstracts.value:collapse and abstracts.value:dimension*` | 3 | added |
| Q61 | 2026-12-18 | INSPIRE | `arxiv:2611.00829` | 1 | added |
| Q62 | 2026-12-18 | INSPIRE | `arxiv:2612.11918` | 1 | added |
| Q63 | 2026-12-18 | INSPIRE | `arxiv:hep-th/0407265` | 1 | added |
| Q64 | 2026-12-18 | INSPIRE | `arxiv:gr-qc/0205041` | 1 | added |
| Q65 | 2026-12-18 | INSPIRE | `arxiv:0806.1370` | 1 | added |
| Q66 | 2026-12-18 | INSPIRE | `arxiv:1309.2058` | 1 | added |
| Q67 | 2026-12-18 | INSPIRE | `arxiv:1706.02070` | 1 | added |
| Q68 | 2026-12-18 | INSPIRE | `arxiv:1912.06103` | 1 | added |
| Q69 | 2026-12-18 | INSPIRE | `arxiv:2606.17135` | 1 | added |
| Q70 | 2026-12-18 | INSPIRE | `arxiv:2610.07166` | 1 | added |
| Q71 | 2026-12-18 | INSPIRE | `refersto:recid:655519` | 26 | added |
| Q72 | 2026-12-18 | INSPIRE | `t "Choptuik scaling and the merger transition"` | 1 | added |
| Q73 | 2026-12-18 | INSPIRE | `refersto:recid:676109` | 31 | added |
<!-- /QUERIES -->

The run totals are 74 rows: 58 INSPIRE (Q01 to Q37, Q54 to Q73, and Q20's second page), 8 arXiv API (Q38 to Q45) and 8 web
(Q46 to Q53). 53 rows are planned and 21 are added.

Added rows and why:

| rows | reason |
|---|---|
| Q20p2 | the Living Review has 311 citers; the first page holds 250 |
| Q54 | control for the phrase syntax (16 hits, so phrases work) |
| Q55 to Q60 | relaxed forms of the planned Q25, Q26, Q29, Q34, Q35 and Q36, which returned 0 hits because an INSPIRE quoted wildcard (`"dimension*"`) matches nothing; Q55 relaxes Q25, Q56 Q26, Q57 Q29, Q58 Q34, Q59 Q35, Q60 Q36 |
| Q61 to Q70 | identification lookups (one hit each) for papers found by the web searches, the screens and the reading: XZ26, CP26, SL05, SH02, GGS09b, TS13, ST17, EXP19, QF26 (cited by LD26), SUR26 |
| Q71 | citers of SL05, the one paper with a type I rate against dimension |
| Q72 | identification of Kol 2005, missing from the plan though three of the γ(D) papers cite it |
| Q73 | citers of Kol 2005 |

The six planned rows Q25, Q26, Q29, Q34, Q35 and Q36 keep their 0-hit counts in the table. Three arXiv API rows (Q42, Q44,
Q45) got HTTP 429 on the first run and were rerun with the slower helper; the failed attempts are in the raw folder's
`queries_failed.tsv`. The web rows' notes ("what mattered") are in `queries_web.tsv`: they led to XZ26, the 2+1 fluid paper,
the EGB papers, Hatefi and Álvarez-Gaumé's exponent papers and Villas da Rocha's N-dimensional fluid paper.

## Citation trails

Trails run on `refersto:recid:` (Q14 to Q24, Q71, Q73 above, and #27's stored lists). Each list is stored whole in the raw
folder and screened locally by `screen44.py` on title and abstract for: "type I", "type-I", "soliton", "boson star",
"wormhole", "mass gap", "lifetime", "unstable mode", "Gauss-Bonnet", and a dimension keyword. A record that hits a type I
keyword and a dimension keyword is opened. 16 trails, 3 of them (TS13, GGS09a, GGS09b) reused from #27. The columns after
"records held" count records that hit: type I; type I and a dimension keyword; type I and type II; wormhole or ghost and
critical; soliton or mass gap and critical and a dimension keyword. The lists are the whole citer lists; a record that cites
two seeds is counted once per list (1352 list entries in all).

<!-- TRAILS -->
| trail | recid | list from | citers | records held | type I | type I + dim | type I + II | wormhole + critical | soliton/gap + dim |
|---|---|---|---|---|---|---|---|---|---|
| GCD99 | 505541 | Q14 | 31 | 31 | 1 | 1 | 1 | 0 | 2 |
| BHKVO02 | 581516 | Q15 | 32 | 32 | 1 | 1 | 1 | 0 | 1 |
| SO05 | 676110 | Q16 | 58 | 58 | 0 | 0 | 0 | 0 | 1 |
| BPBKH05 | 687871 | Q17 | 40 | 40 | 0 | 0 | 0 | 0 | 1 |
| RW18 | 1684230 | Q18 | 14 | 14 | 0 | 0 | 0 | 0 | 1 |
| AGH11 | 921566 | Q19 | 16 | 16 | 0 | 0 | 0 | 0 | 0 |
| LRR07 | 768973 | Q20 | 311 | 311 | 21 | 3 | 8 | 1 | 4 |
| GHMG25 | 2944628 | Q21 | 35 | 35 | 1 | 1 | 1 | 0 | 2 |
| BCG97 | 448088 | Q22 | 112 | 112 | 12 | 1 | 7 | 3 | 1 |
| CCB96 | 417159 | Q23 | 165 | 165 | 16 | 1 | 8 | 2 | 1 |
| SN26 | 3213722 | Q24 | 2 | 2 | 0 | 0 | 0 | 0 | 0 |
| SL05 | 655519 | Q71 | 26 | 26 | 0 | 0 | 0 | 0 | 1 |
| K05 | 676109 | Q73 | 31 | 31 | 0 | 0 | 0 | 0 | 0 |
| TS13 | 1253353 | #27 | 65 | 65 | 0 | 0 | 0 | 3 | 0 |
| GGS09a | 787230 | #27 | 251 | 251 | 1 | 0 | 0 | 6 | 0 |
| GGS09b | 787653 | #27 | 163 | 163 | 1 | 0 | 0 | 4 | 0 |
<!-- /TRAILS -->

29 distinct records were flagged; the table above in "Closest works found" disposes each.

## Reading

Every paper in the REFS table with read = TeX was read in its arXiv source (downloaded to a directory outside both
repositories, sha256 in the raw folder's `sha256_sources.txt`) and searched with `grep`; the commands and counts are in the
raw folder's `source_greps.txt`. "Absent" claims below use one fixed pattern per row, counted as the number of lines that match,
over every `.tex` file of the source, case-insensitive; a pattern that matches a file name or an unrelated phrase gives a count that the row states.
Text addressed to an AI agent in any page read: none was found.

### References

All 40 were looked up by arXiv id in INSPIRE (the raw folder's `refs/`); the year is the arXiv year, the journal is as
INSPIRE prints it, and "none" means no journal reference was given. *(unverified)*: none of these rows; every row was
matched by id, first author and year.

<!-- REFS -->
| key | identifier | verified in | recid | first author | arXiv year | journal | read |
|---|---|---|---|---|---|---|---|
| GCD99 | arXiv:gr-qc/9908044 | INSPIRE | 505541 | Garfinkle | 1999 | Phys.Rev.D 60 104007 (1999) | TeX |
| BHKVO02 | arXiv:gr-qc/0201026 | INSPIRE | 581516 | Birukou | 2002 | Phys.Rev.D 65 104036 (2002) | TeX |
| SO05 | arXiv:hep-th/0502034 | INSPIRE | 676110 | Sorkin | 2005 | Phys.Rev.D 71 124005 (2005) | TeX |
| BPBKH05 | arXiv:gr-qc/0507088 | INSPIRE | 687871 | Bland | 2005 | Class.Quant.Grav. 22 5355 (2005) | TeX |
| K05 | arXiv:hep-th/0502033 | INSPIRE | 676109 | Kol | 2005 | JHEP 10 017 (2006) | TeX |
| RW18 | arXiv:1807.10283 | INSPIRE | 1684230 | Rozali | 2018 | JHEP 11 106 (2018) | TeX |
| AGH11 | arXiv:1108.0078 | INSPIRE | 921566 | Alvarez-Gaume | 2011 | Class.Quant.Grav. 29 025006 (2012) | TeX |
| AGGSV08 | arXiv:0804.1464 | INSPIRE | 783100 | Alvarez-Gaume | 2008 | Nucl.Phys.B 806 327 (2009) | TeX |
| LRR07 | arXiv:0711.4620 | INSPIRE | 768973 | Gundlach | 2007 | Living Rev.Rel. 10 5 (2007) | TeX |
| GHMG25 | arXiv:2507.07636 | INSPIRE | 2944628 | Gundlach | 2025 | none | TeX |
| BCG97 | arXiv:gr-qc/9709014 | INSPIRE | 448088 | Brady | 1997 | Phys.Rev.D 56 R6057 (1997) | TeX |
| CCB96 | arXiv:gr-qc/9603051 | INSPIRE | 417159 | Choptuik | 1996 | Phys.Rev.Lett. 77 424 (1996) | TeX |
| BT01 | arXiv:math-ph/0105016 | INSPIRE | 556625 | Bizon | 2001 | Phys.Rev.D 64 121701 (2001) | TeX |
| EYM17 | arXiv:1712.04458 | INSPIRE | 1643001 | Maliborski | 2017 | Phys.Rev.D 97 044053 (2018) | TeX |
| SN26 | arXiv:2610.13206 | INSPIRE | 3213722 | Shirokov | 2026 | none | TeX |
| SL05 | arXiv:hep-th/0407265 | INSPIRE | 655519 | Sarbach | 2004 | Phys.Rev.D 71 026002 (2005) | TeX |
| SH02 | arXiv:gr-qc/0205041 | INSPIRE | 586606 | Shinkai | 2002 | Phys.Rev.D 66 044005 (2002) | TeX |
| GGS09a | arXiv:0806.0608 | INSPIRE | 787230 | Gonzalez | 2008 | Class.Quant.Grav. 26 015010 (2009) | abstract only |
| GGS09b | arXiv:0806.1370 | INSPIRE | 787653 | Gonzalez | 2008 | Class.Quant.Grav. 26 015011 (2009) | TeX |
| TS13 | arXiv:1309.2058 | INSPIRE | 1253353 | Torii | 2013 | Phys.Rev.D 88 064027 (2013) | TeX |
| ST17 | arXiv:1706.02070 | INSPIRE | 1603086 | Shinkai | 2017 | Phys.Rev.D 96 044009 (2017) | TeX |
| DEPPE12 | arXiv:1208.5250 | INSPIRE | 1182044 | Deppe | 2012 | Phys.Rev.D 86 104011 (2012) | TeX |
| GP12 | arXiv:1201.6384 | INSPIRE | 1086788 | Golod | 2012 | Phys.Rev.D 85 104015 (2012) | TeX |
| XZ26 | arXiv:2611.00829 | INSPIRE | 3221845 | Xin | 2026 | none | TeX |
| CP26 | arXiv:2612.11918 | INSPIRE | 3239686 | Clark | 2026 | none | TeX |
| FLU26 | arXiv:2612.11898 | INSPIRE | 3239746 | Clark | 2026 | none | TeX |
| EXP19 | arXiv:1912.06103 | INSPIRE | 1770477 | Hatefi | 2019 | JHEP 03 180 (2020) | TeX |
| FL21 | arXiv:2104.11940 | INSPIRE | 1860805 | Bourg | 2021 | Phys.Rev.D 103 124055 (2021) | TeX |
| FL21B | arXiv:2108.03643 | INSPIRE | 1902065 | Bourg | 2021 | Phys.Rev.D 104 104017 (2021) | abstract only |
| QC25 | arXiv:2509.03584 | INSPIRE | 2966695 | Tomašević | 2025 | JHEP 04 151 (2026) | TeX |
| LD26 | arXiv:2610.20705 | INSPIRE | 3215465 | Wu | 2026 | none | TeX |
| QF26 | arXiv:2606.17135 | INSPIRE | 3169247 | Wu | 2026 | Phys.Rev.D 114 044092 (2026) | TeX |
| SUR26 | arXiv:2610.07166 | INSPIRE | 3212100 | Suryaatmadja | 2026 | none | TeX |
| INF25 | arXiv:2504.10590 | INSPIRE | 2912179 | Clark | 2025 | JHEP 11 017 (2025) | TeX |
| CS22 | arXiv:2206.01389 | INSPIRE | 2091242 | Jimenez-Vazquez | 2022 | Phys.Rev.D 106 044071 (2022) | TeX |
| EMS26 | arXiv:2611.00792 | INSPIRE | 3221863 | Jia | 2026 | none | abstract only |
| ELL26 | arXiv:2611.00541 | INSPIRE | 3221586 | Guvendi | 2026 | none | abstract only |
| NDF99 | arXiv:gr-qc/9910109 | INSPIRE | 509323 | Villas da Rocha | 1999 | none | abstract only |
| HC00 | arXiv:gr-qc/0007039 | INSPIRE | 530431 | Hawley | 2000 | Phys.Rev.D 62 104024 (2000) | abstract only |
| L2010 | arXiv:2010.11603 | INSPIRE | 1824435 | Hatefi | 2020 | Eur.Phys.J.C 81 15 (2021) | abstract only |
<!-- /REFS -->

### Claims

`has` rows: the needle is on the stated line of the stated file. `count` rows: the number of lines of all `.tex` files that
match the pattern (case-insensitive) equals the number in "expect". `abstract` and `title` rows: the needle is in the
INSPIRE record's abstract (tags stripped) or title.

<!-- CLAIMS -->
| id | key | kind | where | text | expect | supports |
|---|---|---|---|---|---|---|
| C01 | LRR07 | has | 0711.4620/critreview4.tex:485 | `{1\over \lambda_0} \ln\|p-p_*\|` | present | type I lifetime law t_p = -(1/lambda_0) ln\|p-p*\| + const |
| C02 | LRR07 | has | 0711.4620/critreview4.tex:1515 | `both type I and type II critical collapse in the spherical` | present | the review treats both types in D = 4 models |
| C03 | LRR07 | has | 0711.4620/critreview4.tex:1634 | `with a DSS critical solution and mass scaling with $\gamma\simeq` | present | the review calls GCD99's gamma (D = 6) "mass scaling" |
| C04 | LRR07 | has | 0711.4620/critreview4.tex:1635 | `0.424$. Birukou et al` | present | GCD99 gamma = 0.424 at 5+1 |
| C05 | LRR07 | has | 0711.4620/critreview4.tex:1645 | `$\gamma=0.4131\pm 0.0001$` | present | Bland-Kunstatter gamma at 4+1 |
| C06 | LRR07 | has | 0711.4620/critreview4.tex:1649 | `which had predicted $\gamma=0.409552$` | present | holographic prediction at 4+1 |
| C07 | LRR07 | has | 0711.4620/critreview4.tex:1656 | `noninteger dimension up to 14` | present | numerical gamma and Delta up to D = 14 (type II) |
| C08 | GHMG25 | has | 2507.07636/critphen_lrr_maintext.tex:2071 | `\citet{SarbachLehner} find type~I critical behaviour in` | present | SL05 find type I in q+3 dimensions |
| C09 | GHMG25 | has | 2507.07636/critphen_lrr_maintext.tex:2100 | `-- in 2+1 & I & \citep{BouGun21a, BouGun21b}` | present | table row: fluid in 2+1 is type I |
| C10 | GHMG25 | has | 2507.07636/critphen_lrr_maintext.tex:2104 | `-- in 4+1, 5+1, 6+1 & II` | present | table row: fluid in 4+1 to 6+1 is type II |
| C11 | GHMG25 | has | 2507.07636/critphen_lrr_maintext.tex:3426 | `existence and type of blowup depend on dimensionless parameters and on` | present | flat-space PDE blowup (its type I and II are not critical collapse's) |
| C12 | RW18 | has | 1807.10283/collapse.tex:207 | `implying a critical exponent $\gamma=1/2$` | present | large-D gamma = 1/2 |
| C13 | RW18 | has | 1807.10283/collapse.tex:209 | `it remains unclear whether $\gamma=1/2$ corresponds to the universal critical exponent` | present | RW18 do not claim 1/2 is universal |
| C14 | RW18 | has | 1807.10283/collapse.tex:209 | `the trend towards $\gamma=1/2$` | present | the Bland data trend to 1/2 |
| C15 | BPBKH05 | has | gr-qc_0507088/aug29.tex:68 | `0.466(1-e^{-0.408 D})` | present | the fit in the abstract |
| C16 | BPBKH05 | has | gr-qc_0507088/aug29.tex:455 | `near 0.466` | present | asymptote 0.466 |
| C17 | BPBKH05 | has | gr-qc_0507088/aug29.tex:461 | `with $A\sim B\sim 0.466$ and $C\sim 0.408$` | present | fit parameters |
| C18 | BPBKH05 | has | gr-qc_0507088/aug29.tex:471 | `we do not observe the maximum for the critical exponent near $D=11$` | present | no maximum near D = 11 |
| C19 | BPBKH05 | has | gr-qc_0507088/aug29.tex:477 | `\beq \gamma = 0.4727 - \left({1.527\over D-3}\right)` | present | second fit form |
| C20 | XZ26 | has | 2611.00829/new.tex:432 | `0.466(1-e^{-0.408D})` | present | the exponential attributed to Bland |
| C21 | XZ26 | has | 2611.00829/new.tex:432 | `horizon-radius` | present | XZ26 call it the horizon-radius exponent |
| C22 | SO05 | has | hep-th_0502034/ChoptuikD2.tex:200 | `define such that the dimension of length is $[length]\propto` | present | SO05 gamma is the exponent of a length |
| C23 | SO05 | has | hep-th_0502034/ChoptuikD2.tex:204 | `decrease in $\gamma$ for $D=11$ but we can not definitely determine` | present | the D = 11 decrease may be numerical |
| C24 | SO05 | has | hep-th_0502034/ChoptuikD2.tex:211 | `between $11\leq D\leq 13$` | present | extrapolated extremum |
| C25 | K05 | has | hep-th_0502033/scaling.tex:91 | `studying various space-time dimensions $D$ for both systems is` | present | Kol asks for the study of various D |
| C26 | K05 | has | hep-th_0502033/scaling.tex:94 | `critical dimension $D^*=10$` | present | D* = 10 |
| C27 | K05 | has | hep-th_0502033/scaling.tex:532 | `M_{BH} \simeq (p-p_*)^\gamma` | present | Kol's mass exponent definition |
| C28 | K05 | has | hep-th_0502033/scaling.tex:534 | `\gamma \simeq 0.374` | present | 4d value |
| C29 | K05 | has | hep-th_0502033/scaling.tex:969 | `\room {\bf 4d} & 3.45 & 0.374` | present | Table 2, 4d row |
| C30 | K05 | has | hep-th_0502033/scaling.tex:971 | `\room {\bf 6d} & 3.03 &  0.424` | present | Table 2, 6d row |
| C31 | SL05 | has | hep-th_0407265/bub_pert.tex:180 | `dimensionless growth rate $\Omega$ does not depend on the parameter` | present | Omega depends on q only |
| C32 | SL05 | has | hep-th_0407265/bub_pert.tex:187 | `$\Gamma = 1/\Omega$` | present | Gamma is the inverse Lyapunov exponent of the one unstable mode |
| C33 | SL05 | has | hep-th_0407265/bub_pert.tex:192 | `$\Omega \simeq q^{1/2}$` | present | Omega for large q |
| C34 | TS13 | has | 1309.2058/NdimWH_130910rev2.tex:752 | `The time scale of instability becomes shorter as $n$ becomes large.` | present | wormhole instability time scale falls with n |
| C35 | SH02 | has | gr-qc_0205041/wh_main.tex:491 | `E_0^{-0.60}` | present | collapse time exponent, ghost pulse |
| C36 | SH02 | has | gr-qc_0205041/wh_main.tex:533 | `E_0^{-0.61}` | present | collapse time exponent, normal pulse |
| C37 | SH02 | has | gr-qc_0205041/wh_main.tex:535 | `critical behaviour reminiscent of that found by Choptuik` | present | SH02: reminiscent, no exponent comparison |
| C38 | SN26 | has | 2610.13206/research.tex:476 | `consistent with a type-I critical solution` | present | SN26 type I reading |
| C39 | SN26 | has | 2610.13206/research.tex:476 | `do not establish the scaling` | present | SN26: scaling not established |
| C40 | FL21 | has | 2104.11940/2+1_spherical_fluid.tex:35 | `type~II critical phenomena` | present | 2+1 fluid: type II for kappa above 0.43 |
| C41 | FL21 | has | 2104.11940/2+1_spherical_fluid.tex:39 | `for $\kappa\lesssim 0.42$` | present | 2+1 fluid: type I below 0.42 |
| C42 | FL21 | has | 2104.11940/2+1_spherical_fluid.tex:41 | `solution is not self-similar (as in higher dimensions), but` | present | its type II solution is quasistatic, unlike higher D |
| C43 | QC25 | has | 2509.03584/Draft_long.tex:381 | `remains under debate` | present | QC25 on the quantum effect |
| C44 | LD26 | has | 2610.20705/final_paper.tex:385 | `\omega_q=D-2` | present | quantum Lyapunov exponent at general D |
| C45 | LD26 | has | 2610.20705/final_paper.tex:520 | `Type I instead has a stationary or time-periodic` | present | LD26 definition of type I |
| C46 | LD26 | has | 2610.20705/final_paper.tex:524 | `This is the Type I-like` | present | LD26 call the quantum feature Type I-like |
| C47 | LD26 | has | 2610.20705/final_paper.tex:710 | `\gamma=(D-3)\gamma_L` | present | mass exponent from the length exponent |
| C48 | LD26 | has | 2610.20705/final_paper.tex:714 | `The mass exponent $\gamma$ equals the length exponent only in 4d.` | present | mass versus length exponent |
| C49 | CP26 | has | 2612.11918/main.tex:161 | `\gamma=\frac{1}{k}` | present | infinite D: gamma from the growing mode |
| C50 | FLU26 | has | 2612.11898/Section6-CommentsonGeneralDimension.tex:10 | `reaches $w=0$ at $D\simeq4.58$` | present | fluid CSS sonic point changes character with D (type II throughout) |
| C51 | DEPPE12 | has | 1208.5250/GB_Numerical_v2.tex:153 | `qualitatively different in five and six dimensions` | present | EGB, D = 5 against D = 6 |
| C52 | DEPPE12 | has | 1208.5250/GB_Numerical_v2.tex:153 | `suggestive of a first order transition` | present | D = 5 radius gap |
| C53 | DEPPE12 | has | 1208.5250/GB_Numerical_v2.tex:551 | `A radius gap is not unexpected given the presence of the dimensionful GB parameter` | present | the gap is tied to the GB scale |
| C54 | DEPPE12 | has | 1208.5250/GB_Numerical_v2.tex:617 | `In 6D things are different. There is no evidence of a radius gap` | present | no gap at D = 6 |
| C55 | GP12 | has | 1201.6384/R2Choptuik2.tex:53 | `Both the self similarity and the mass scaling relation  disappear` | present | EGB D = 5, small-mass loss of scaling |
| C56 | EXP19 | has | 1912.06103/main.tex:72 | `depend on the spacetime dimension` | present | exponents depend on D (type II) |
| C57 | INF25 | has | 2504.10590/Section5-Conclusions.tex:9 | `We identified two critical dimensions, $D=6$ and $D=10$` | present | infinite-D CSS spectrum |
| C58 | GCD99 | has | gr-qc_9908044/ndimchop.tex:108 | `scales as $(p - p*)^{(n-3)\gamma}$` | present | GCD99 mass exponent is (n-3) gamma |
| C59 | EYM17 | has | 1712.04458/paper.tex:55 | `in the general system type I disappears and` | present | EYM at D = 4 |
| C60 | CS22 | has | 2206.01389/main.tex:60 | `we obtain critical collapse of type type I and II when varying the gaussian width` | present | massive complex scalar at D = 4 |
| C61 | BT01 | has | math-ph_0105016/blow2.tex:45 | `The mechanism of singularity formation depends on the dimension` | present | flat-space Yang-Mills blowup, no gravity |
| C62 | ST17 | has | 1706.02070/201707_grqc_resub.tex:37 | `how the nonlinear dynamics depends on the dimensionality` | present | EGB evolutions, D-dependence of the dynamics |
| C63 | BHKVO02 | has | gr-qc_0201026/nd5.tex:97 | `Two types of behaviour are observed close to` | present | general remark on two behaviours |
| C64 | CCB96 | has | gr-qc_9603051/the2c.tex:91 | `exhibits Type I behaviour: the critical solution is the static BK` | present | EYM at D = 4, type I |
| C65 | BCG97 | has | gr-qc_9709014/massive_310897.tex:163 | `both Type I and Type II phase` | present | massive scalar at D = 4 |
| C66 | QF26 | has | 2606.17135/draft_v2.tex:360 | `This phenomenon is now understood as Type II critical collapse.` | present | type II as a second-order transition |
| C67 | SL05 | has | hep-th_0407265/bub_pert.tex:85 | `remains close to the static one obeys the relation $\tau/R_0 \simeq -` | present | SL05 lifetime law tau/R_0 = -Gamma ln\|k - k_c\| (type I) |
| C68 | GHMG25 | has | 2507.07636/critphen_lrr_maintext.tex:2157 | `-- 2+1 & II & \citep{PretoriusChoptuik, HusainOlivier, JalGun15, JalGun17}` | present | table row: real scalar field in 2+1 is type II |
| A01 | GGS09b | count | 0806.1370/*.tex | `critical` | 0 | GGS II's TeX has no "critical" |
| A02 | GCD99 | count | gr-qc_9908044/*.tex | `type[ ~-]?(I\|1\|one)\b\|mass gap\|massive\|soliton\|lifetime\|wormhole\|boson` | 0 | GCD99: no type I, mass gap, massive field, soliton, lifetime, wormhole or boson |
| A03 | BPBKH05 | count | gr-qc_0507088/*.tex | `type[ ~-]?(I\|1\|one)\b\|mass gap\|massive\|soliton\|lifetime\|wormhole\|boson` | 0 | Bland et al.: same |
| A04 | K05 | count | hep-th_0502033/*.tex | `type[ ~-]?(I\|1\|one)\b\|mass gap\|massive\|soliton\|lifetime\|wormhole\|boson` | 0 | Kol: same |
| A05 | BHKVO02 | count | gr-qc_0201026/*.tex | `type[ ~-]?(I\|1\|one)\b\|mass gap\|massive\|soliton\|lifetime\|wormhole\|boson` | 0 | Birukou et al.: same |
| A06 | SO05 | count | hep-th_0502034/*.tex | `type[ ~-]?(I\|1\|one)\b\|mass gap\|massive\|soliton\|lifetime\|wormhole\|boson` | 0 | Sorkin-Oren: same |
| A07 | RW18 | count | 1807.10283/*.tex | `type[ ~-]?(I\|1\|one)\b\|lifetime` | 0 | Rozali-Way: no type I or lifetime |
| A08 | SL05 | count | hep-th_0407265/*.tex | `Choptuik\|self-similar\|type[ ~-]?II\b` | 1 | SL05: Choptuik only in the acknowledgments, no type II or self-similarity |
| A09 | TS13 | count | 1309.2058/*.tex | `critical collapse\|critical exponent\|critical behavio\|type[ ~-]?(I\|II)\b` | 0 | TS13: no critical-collapse language |
| A10 | ST17 | count | 1706.02070/*.tex | `type[ ~-]?(I\|II)\b\|mass gap` | 0 | ST17: no type I, type II or mass gap |
| A11 | INF25 | count | 2504.10590/*.tex | `type[ ~-]I\b\|lifetime` | 1 | INF25: type I appears once, in a Section 2 review sentence defining the two kinds of critical manifold |
| A12 | CP26 | count | 2612.11918/*.tex | `type[ ~-]I\b\|lifetime\|mass gap` | 0 | CP26: no type I, lifetime or mass gap |
| A13 | EXP19 | count | 1912.06103/*.tex | `type[ ~-]I\b\|lifetime\|mass gap` | 0 | EXP19: no type I, lifetime or mass gap |
| A14 | AGH11 | count | 1108.0078/*.tex | `type[ ~-]I\b\|lifetime\|mass gap` | 0 | AGH11: no type I, lifetime or mass gap |
| A15 | AGGSV08 | count | 0804.1464/*.tex | `type[ ~-]I\b\|lifetime\|mass gap` | 0 | AGGSV08: no type I, lifetime or mass gap |
| A16 | FLU26 | count | 2612.11898/*.tex | `type[ ~-]I\b\|lifetime\|mass gap` | 1 | FLU26: type I appears once, in the Section 2 line that defines Type I and Type II |
| A17 | BCG97 | count | gr-qc_9709014/*.tex | `higher[- ]dimension\|spacetime dimension\|dimensions` | 0 | BCG97: no mention of other dimensions |
| A18 | SUR26 | count | 2610.07166/*.tex | `type[ ~-]I\b` | 0 | SUR26: no type I |
| B01 | EMS26 | abstract | recid 3221863 | `obeys the logarithmic scaling law of Type I critical behavior` | present | phantom Einstein-Maxwell-scalar: type I logarithmic lifetime |
| B02 | ELL26 | abstract | recid 3221586 | `on a fixed Ellis wormhole background` | present | probe field on a fixed wormhole, not a collapse threshold |
| B03 | FL21B | abstract | recid 1902065 | `for κ≲0.42, the critical phenomena are type I` | present | 2+1 axisymmetric fluid: type I below kappa 0.42 |
| B04 | FLU26 | abstract | recid 3239746 | `follow the critical branch over $4 \leq D \leq 6$` | present | perfect-fluid CSS critical branch over D = 4 to 6 |
| B05 | NDF99 | title | recid 509323 | `N-dimensional` | present | fluid collapse in N dimensions (title) |
| B06 | BPBKH05 | abstract | recid 687871 | `γ ~ 0.467(1 − e−0.408D)` | present | INSPIRE's abstract prints 0.467 where the TeX prints 0.466 |
| B07 | AGH11 | abstract | recid 921566 | `in dimensions ranging from four to ten` | present | axion-dilaton collapse, D = 4 to 10 |
| B08 | AGGSV08 | abstract | recid 783100 | `critical gravitational collapse of a perfect fluid in any number of dimensions` | present | fluid collapse in any D, computed at d = 5, 6, 7 |
| B09 | HC00 | abstract | recid 530431 | `We construct Type I critical solutions dynamically by tuning a one-parameter family of initial data composed of a boson star` | present | boson star type I critical solutions, spherical symmetry |
| B10 | L2010 | abstract | recid 1824435 | `Gravitational critical collapse in the Einstein-axion-dilaton system is known to lead to continuous self-similar solutions` | present | axion-dilaton type II exponent |
| B11 | NDF99 | abstract | recid 509323 | `As an application, all the Friedmann-Robertson-Walker-like solutions for a perfect fluid with an equation of state` | present | N-dimensional FRW-like fluid solutions joined to model collapse, not a threshold study |
<!-- /CLAIMS -->

## Discrepancies

Reported, not fixed.

1. **Bland et al.'s asymptote.** INSPIRE's abstract prints γ ~ 0.467 and 0.467(1 − e^−0.408D) [B06]; the arXiv source's
   abstract and body print 0.466 [C15, C16, C17].
2. **Where the exponential fit comes from.** Rozali–Way show a plot "from [blandthesis]" for the trend to γ = 1/2 [C14].
   Xin–Zhang attribute the exponential to the CQG paper [C20], and the paper's TeX confirms it [C15, C17], with a second form
   [C19] that is the one with an offset. The note does not say which Rozali–Way mean.
3. **GHMG25's fluid row.** The table lists the 2+1 perfect fluid as type I [C09]; the 2+1 fluid paper reports type II for
   κ ≳ 0.43 and type I for κ ≲ 0.42 [C40, C41], and its type II solution is quasistatic, unlike the higher-D one [C42].
4. **LRR07's wording.** The Living Review calls GCD99's γ ≈ 0.424 "mass scaling" [C03], while GCD99's mass scales as
   (p − p*)^((n−3)γ) [C58]. In D = 6 the two differ by a factor n − 3 = 3 in the exponent.
5. **Seed years.** The plan's "Álvarez-Gaumé and co-authors 2009, 2012" are arXiv 2008 (published 2009) and arXiv 2011
   (published 2012). The plan's key AGH12 became AGH11 (arXiv year). The plan's D range for the fluid, 5 to 7 [B08], and the
   axion–dilaton range, 4 to 10 [B07], match the abstracts.
6. **Definition of γ.** See the definitions table: the "critical exponent" of the higher-D papers is a length exponent, and
   the mass exponent is (D − 3) times it. Kol and LD26 are explicit; LRR07 loosely calls it mass scaling. A comparison with a
   lifetime exponent must say which.
7. **Terminology.** "Type I" and "type II" blowup in the PDE literature (GHMG25 line 3426) runs the other way from critical
   collapse [C11]. The screens flagged no record on that basis.
8. **Kol's Table 2 at 6d.** The 6d entry 0.424 [C30] is GCD99's length-exponent value [C04], while K05 defines γ by M_BH [C27]
   and GCD99's mass exponent is (n − 3)γ [C58]. Not resolved here: K05's M_BH may be a length-like quantity in the table.

## Limits

- **Date convention.** Raw files carry UTC dates. 2026-12-18 UTC is the evening of 2026-12-17 on rpi5.
- **Abstract only.** The flagged records marked abstract only, EMS26, ELL26, FL21B, NDF99, HC00 and L2010 were read at title
  and abstract level. Their absence of a D comparison is a statement about the abstract, not the text.
- **Not read.** Papers outside the REFS table; the journal versions of the arXiv sources; Bland's thesis, which Rozali–Way
  cite; the later papers that cite SL05 other than by title and abstract; anything behind a paywall.
- **Lists.** INSPIRE's `refersto:` returns the records that cite a seed, not those that discuss it. A paper that treats
  type I across D without citing any of the 16 seeds and without matching the 53 + 21 queries is not in the lists.
- **Keyword screens.** The screens look at title and abstract. A relevant sentence in a body text, without a trace in the
  abstract, would not be flagged. The six wildcard queries that returned 0 hits are redone as Q55 to Q60 with the wildcard
  removed.
- **Absent claims.** A zero count says the pattern is not in the TeX files of that arXiv version. It does not cover a figure,
  a table in a graphic, a different wording ("static solution", "first-order") or another version.
- **Wormhole side.** The wormhole papers' rates (SH02, TS13, SN26) were read for the statements in C and A. No tier 1 work
  was found; the answer to C is "not found in the lists searched".
- **Type I terminology.** PDE-blowup papers use "type I" and "type II" the other way round (Discrepancies, item 7).
- **Web.** Web search results are leads, not sources. Every paper used was fetched from arxiv.org or INSPIRE and read.

## Review (coordinator, 2026-12-17)

Merged as d630573 from `wip/i44-types-across-d` 3737b66: five commits under the project's usual author, the files the
task names. The plan commit a9312f7 (20:43) precedes the note (21:36) and the checker. 4ac4010's title is 74 characters.

Rerun on the Mac from the repository root, against the raw folder at 0caf996f3 (no `--papers`: the sources are on the
runner's machine only, so C2 and the two mutations that need them were not rerun):

| command | where | exit | result |
|---|---|---|---|
| `types_across_d44.py --raw <RAW>/I44-rpi5` | branch tip | 0 | PASS |
| the same `--selftest` | branch tip | 0 | 18 mutations fire, 2 skipped (need `--papers`) |
| `types_across_d44.py --raw <RAW>/I44-rpi5` | main after the merge | 1 | G1 fails, numstat 9 0 |

G1 diffed the working tree's `notes/critical_ghost.md` against the plan commit, so #42's eight lines, merged first, made
it fail on main. The cause is known and is not in #44's work. G1 now diffs the plan commit against 3737b66, the commit
that made #44's edit, and also requires that line to be in the current file (970399c). On main the run
then passes, its other lines equal the branch-tip run, `--mutate=ghostedit` fires G1, `--selftest` passes, and deleting
the line from a scratch copy fires G1. `types_across_d44_output.txt` is the runner's run at 3737b66, with `--papers`;
only G1's label differs from what the checker prints now.
