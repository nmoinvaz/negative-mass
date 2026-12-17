# Prior work on the number of unstable spherical modes of ghost-scalar wormholes in D > 4 (#23)

Run 2026-12-17 on rpi5-ubuntu. Raw folder: `negative-mass-raw/I23-rpi5` (its README lists the files). Checks, run from the
repository root:

- `python3 -I notes/novelty/one_mode_prior23_screen.py [--raw27 DIR] [--extra DIR]`, output in
  `one_mode_prior23_screen_output.txt` and `one_mode_prior23_screen_new_output.txt`.
- `python3 -I notes/novelty/one_mode_prior23_quotes.py --greps <I23 raw folder>/source_greps.txt`, output in
  `one_mode_prior23_quotes_output.txt`. It checks every quote below against the downloaded source, and this note against
  the quote list.

This note makes no novelty claim about any result, and `one_mode.md` gets a dated update only (see "Edits"). It records what
the searches and readings found and did not find. Quotes are marked [Qnn]; the script checks each one.

## Answer

- **No paper read proves that a ghost-scalar wormhole has exactly one unstable spherical mode for any D > 4.** One work
  argues it: Cremona's PhD thesis (Milan, 2021), Appendix D.1. It writes the count as N = N⁺/2 + (N⁻ − 1)/2, with N^± the
  number of zeros of the even and odd zero-energy solutions (its D.8, D.9). It proves N ≥ 1 for every d ≥ 3 (d = D − 1)
  by a trial function. It finds N⁺ = 2 and N⁻ = 1 numerically "for many values of d between 3 and 499" and then accepts
  N = 1. It says its finiteness criterion cannot be applied at d = 4 (D = 5). Its Chapter 5 says Appendix D.1 proves the
  unique eigenvalue, while D.1 gives numerical evidence for it.
- **Other statements for D > 4 are numerical.** Torii–Shinkai 2013 (TS13) finds one negative eigenvalue for
  D = 4–11, 20, 50, 100 and has no argument that there is no second. Dzhunushaliev et al. 2013 (Dz13, D = 5 rotating
  wormholes) call it "the single unstable mode of the static wormhole" and report that the static zero mode is not
  normalizable. Neither proves a count.
- **D = 4.** González–Guzmán–Sarbach I (GGS09a) proves the count for γ₁ ≠ 0 by the nodal theorem and, for γ₁ = 0, says it
  may "expect" it "by continuity". The charged-wormhole paper (GGS09c) treats a critical class that, by its printed
  definitions, contains the uncharged symmetric wormhole, by a family of static solutions and a nodal theorem of Amann and
  Quittner (1995), which I could not read (publisher 403). Cremona–Pizzocchero–Sarbach (CPS20) and the thesis (App. D.2)
  apply "the Sturm oscillation theorem" to γ₁ = 0 in a sketch. CPP19 says GGS09a proves the count for the symmetric
  operator; GGS09a says it expects it.
- **Absence.** No other record in #27's 577 screened records, in 362 additional records, or in the other searches and
  trails of this task (61 logged rows) states or argues the D > 4 count. That shows nothing about papers outside these
  lists.

## Identifiers

| Short name | Work | INSPIRE recid | arXiv | Journal or DOI | How read |
|---|---|---|---|---|---|
| Cremona21 | F. Cremona, On the linear instability of higher dimensional wormholes supported by self-interacting phantom scalar fields, PhD thesis, Univ. Milan (Dipartimento di Matematica "Federigo Enriques"), XXXIII ciclo, A.A. 2019–2020, supervisor L. Pizzocchero | 1852143 | none | none on INSPIRE; PDF from air.unimi.it, handle 2434/820071 | PDF text, parts (below) |
| TS13 | T. Torii, H. Shinkai, Wormholes in higher dimensional space-time: Exact solutions and their linear stability analysis | 1253353 | 1309.2058 | PRD 88, 064027 | TeX, stability section and conclusion |
| Dz13 | V. Dzhunushaliev, V. Folomeev, B. Kleihaus, J. Kunz, E. Radu, Rotating Wormholes in Five Dimensions | not looked up (found from S2610's reference list) | 1309.2448 | PRD 88, 124028 | TeX, "Unstable modes" subsection and one figure caption |
| GGS09a | J. A. González, F. S. Guzmán, O. Sarbach, Instability of wormholes supported by a ghost scalar field. I. | 787230 | 0806.0608 | CQG 26, 015010 | TeX, stability section |
| GGS09c | same authors, On the instability of charged wormholes supported by a ghost scalar field | 822042 | 0906.0420 | PRD 80, 024023 | TeX, sections on the subcritical and critical cases |
| CPS20 | F. Cremona, L. Pizzocchero, O. Sarbach, Gauge-invariant spherical linear perturbations of wormholes … | 1767655 | 1911.13103 | PRD 101, 104061 | TeX, Secs. VI.1, VII.1 |
| CPP19 | F. Cremona, F. Pirotta, L. Pizzocchero, On the linear instability of the Ellis–Bronnikov–Morris–Thorne wormhole | 1672046 | 1805.02602 | GRG, DOI 10.1007/s10714-019-2501-x | TeX, two passages |
| BFZ11 | K. A. Bronnikov, J. C. Fabris, A. Zhidenko, On the stability of scalar-vacuum space-times | 929989 | 1109.6576 | EPJC, DOI 10.1140/epjc/s10052-011-1791-2 | TeX, abstract and S-deformation passage |
| BKZ12 | K. A. Bronnikov, R. A. Konoplya, A. Zhidenko, Instabilities of wormholes and regular black holes supported by a phantom scalar field | 1114144 | 1205.2224 | PRD 86, 024028 | TeX, greps only |
| KI03 | H. Kodama, A. Ishibashi, A master equation for gravitational perturbations of maximally symmetric black holes in higher dimensions | 619043 | hep-th/0305147 | PTP, DOI 10.1143/PTP.110.701 | TeX, greps only |
| GHI04 | G. W. Gibbons, S. A. Hartnoll, A. Ishibashi, On the stability of naked singularities | 660779 | hep-th/0409307 | PTP, DOI 10.1143/PTP.113.963 | TeX, greps only |
| Kimura17 | M. Kimura, A simple test for stability of black hole by S-deformation | 1602611 | 1706.01447 | CQG, DOI 10.1088/1361-6382/aa903f | TeX, greps and one passage |
| Bron18 | K. A. Bronnikov, Scalar fields as sources for wormholes and regular black holes | 1651781 | 1802.00098 | Particles, DOI 10.3390/particles1010005 | TeX, greps and one passage |
| S2610 | J. L. Blázquez-Salcedo et al., Exact Rotating Wormholes in Five Dimensions and Their Exceptional-Point Instability | 3220189 | 2610.38659 | none yet | TeX, abstract, introduction, mode section |
| S2611 | A. Guvendi, O. Mustafa, C. Furtado, Exact scalarization thresholds … on the Ellis wormhole | 3221586 | 2611.00541 | none yet | TeX, one passage |

Metadata for the arXiv works are from their arXiv abstract pages and INSPIRE records (title, authors, journal). The thesis
record is INSPIRE recid 1852143 (no arXiv number, no DOI, 0 citers on 2026-12-17). The sha256 of each downloaded file is
in the raw folder (`sha256_sources.txt`); the quote script re-hashes each file before reading it.

## Trails and searches

The full log is `queries.tsv` in the raw folder: 61 rows, each with UTC time, source, id, query and hit count. INSPIRE
JSON answers are in `inspire/`. Citer lists use `refersto:recid:<n>`; `ft "<phrase>"` is INSPIRE's full-text search.

| Kind | Ids | Rows | What |
|---|---|---|---|
| Full-text phrases | s01, s02, A01–A12 | 14 | "exactly one unstable mode", "one negative eigenvalue", "S-deformation", "nodal theorem", "oscillation theorem", each with `wormhole` or `ghost scalar` |
| Title and abstract | B01–B07 | 7 | wormhole or ghost scalar with "number of unstable modes", D-dimensional master equations, gauge-invariant spherical perturbations |
| Citer trails | C01–C09 | 9 | citers of CPS20 (14), BFZ11 (104), BKZ12 (265), CPP19 (38), GHI04 (63, and 15 filtered), KI03 filtered by wormhole or scalar (55), Kimura17 (36), Cremona thesis (0) |
| `refersto:arxiv:` | B08, B09, B10–B14, B16, B17 | 9 | did not filter; see below |
| Identifier lookups | I01–I06, rec_1852143 | 7 | one record each (I03, arXiv 1702.07912, returned none) |
| Web search | W01–W07 | 7 | 6 standard, 1 extended; 6 to 10 links each |
| Page fetches | H01, H02, five arXiv abstract pages | 7 | the thesis record page; the Springer DOI of the Kleihaus–Kunz chapter; five off-target abstracts |
| Reference trail | T01 | 1 | Dz13, found from S2610's reference list, not by a query |

- **`refersto:arxiv:<id>` does not filter.** Eight rows (B08, B10–B14, B16, B17) returned the size of the whole index
  (25,449 to 466,518) and their JSON is in `inspire/invalid/`. Their trails were redone with `refersto:recid:` (C01–C09).
  B09 used the same prefix; its 75 hits are an abstract match over all of INSPIRE and were read as that.
- **Abstract queries that reach the thesis.** The thesis record (1852143) is returned by B02, B03 and B09. It is not among
  #27's 577 records, so #27's trails did not reach it. Its INSPIRE record has no arXiv number and no citers (C08).
- **Web hits.** Standard search W01 returned TS13, GGS09a, CPS20 and GGS09c as links. W07 (the thesis title) returned the
  record page, the author's page and the CPS20 PDF at air.unimi.it. W06 (extended, 2024–2026) returned seven links, among them
  2610.38659 (S2610) and 1309.2058 (TS13), both read as above.
  Five arXiv abstract pages fetched from web results (titles as logged): 0805.1513 "Stability of asymptotically AdS
  wormholes in vacuum against scalar field perturbations", hep-th/0301191 "Classical stability of stringy wormholes in
  flat and AdS spaces", 1008.3111 "The stability of thin-shell wormholes with a phantom-like equation of state",
  gr-qc/0505124 "The Ellis wormhole with `tachyon matter`", 0712.1727 "Scalar wormholes in cosmological setting and
  their instability". None counts the unstable modes of a D > 4 ghost-scalar wormhole.
- **Dz13.** Found from S2610's reference list (row T01), not by a query.

### Re-screen of #27's INSPIRE JSON (no query)

`one_mode_prior23_screen.py` reads the stored JSON of #27 (577 distinct records, sizes checked against #27's record) and
tags each record by title and leading abstract with five flags: WH (wormhole or ghost scalar), COUNT (one or a unique
unstable or negative mode, number of eigenvalues), METHOD (nodal, oscillation, Sturm, S-deformation, Darboux), DIM (higher
dimension), STAB (stability). Tiers: T1 = WH ∧ DIM ∧ (COUNT ∨ METHOD); T2 = WH ∧ COUNT; T3 = WH ∧ METHOD;
T4 = DIM ∧ COUNT ∧ STAB. The 362 additional records from this task's own queries go through the same code
(`--extra`).

| Set | Records | WH | COUNT | METHOD | DIM | STAB | T1 | T2 | T3 | T4 |
|---|---|---|---|---|---|---|---|---|---|---|
| #27's stored JSON | 577 | 306 | 18 | 19 | 147 | 245 | 3 | 10 | 9 | 1 |
| additional records | 362 | not printed | not printed | not printed | not printed | not printed | 2 | 5 | 2 | 1 |

Controls before the real data: five planted records (P1–P5) land in their tiers, four planted negatives (N1–N4) land where
set, three real records (787230, 1253353, 822042) land in the tiers set before reading them, and the set sizes equal
#27's. Mutations `dropcount`, `dropmethod`, `dropdim`, `dropwh`, `loosedim`, `dropfile` and `narrowcount` each exit 1.
Two corrections to the screen are in its docstring:

- Control N2 was set to land in no tier. Its tier is T3 (WH ∧ METHOD); the expectation was corrected to T3, and
  `loosedim` moves it to T1 and fires.
- The COUNT pattern missed GGS09c (822042), whose abstract says "possess one exponentially in time growing mode". The
  pattern was widened (up to four words between "one" and the noun), and plant P5, a real-record check for 822042
  and the mutation `narrowcount` were added. This was a recall gap found while reading, not a loosened control.

Disposition of every record in T1–T4 (23 from #27's JSON, 10 additional). "Read" means the TeX or PDF text, in full or in
part; "abstract" means title and abstract in the stored JSON only.

| recid | arXiv | Tier | Title (shortened) | Disposition |
|---|---|---|---|---|
| 1253353 | 1309.2058 | T1 | TS13 | read |
| 1600650 | none | T1 | Kleihaus–Kunz, Rotating Wormholes (Fundam. Theor. Phys. 189, 35–61, 2017) | abstract; the DOI gave a landing page with "Buy Chapter", so unavailable. Abstract: 5D radial stability with equal angular momenta |
| 3220189 | 2610.38659 | T1 | S2610 | read in part |
| 787230 | 0806.0608 | T2 | GGS09a | read |
| 822042 | 0906.0420 | T2 | GGS09c | read |
| 1767655 | 1911.13103 | T2 | CPS20 | read in part |
| 1318825 | 1409.6978 | T2 | Boson Stars with Nontrivial Topology | abstract: 4D; the Ellis unstable mode is retained with boson matter |
| 1355205 | 1503.06386 | T2 | Collisional Penrose process in a rotating wormhole spacetime | abstract: particle collisions, off target |
| 1748182 | 1908.02012 | T2 | Spherically symmetric black holes and wormholes in hybrid metric-Palatini gravity | abstract: 4D, argues instability under monopole perturbations |
| 3208591 | 2609.33511 | T2 | Polar-metric/axial-gauge perturbations of the Maldacena–Milekhin–Popov wormhole | abstract: different spacetime, charged fermions in the throat |
| 3212631 | 2610.09847 | T2 | Axial-metric/polar-gauge perturbations of the Maldacena–Milekhin–Popov wormhole | abstract: same spacetime |
| 3232246 | 2611.28523 | T2 | Radial stability of nonlinearly scalarized black holes in Einstein-phantom scalar-Gauss-Bonnet theory | abstract: black holes (a lower branch with "one growing mode") |
| 3242515 | 2612.20890 | T2 | Stability of wormholes and black universes supported by trapped ghosts | abstract: radial stability with a trapped-ghost matter model |
| 929989 | 1109.6576 | T3 | BFZ11 | read |
| 1651781 | 1802.00098 | T3 | Bron18 | read in part |
| 3221586 | 2611.00541 | T3 | S2611 | read in part |
| 1268965 | 1312.3539 | T3 | Hairy Wormholes and Bartnik–McKinnon Solutions | abstract: node number of the background Yang–Mills field |
| 3225530 | 2611.08322 | T3 | Instabilities of Simpson–Visser black bounces with a phantom scalar and nonlinear electrodynamics | abstract: black bounces, monopole perturbations |
| 3231180 | 2611.24965 | T3 | Exact ultrastatic multi-throat wormholes | abstract: geometry and optical cavities |
| 3229947 | 2611.19808 | T3 | Multi-throat generalized Ellis–Bronnikov wormholes | abstract: geometry of the family |
| 3211567 | 2610.04960 | T3 | Polyakov backreaction in large D discretely self-similar collapse | abstract: off target |
| 560457 | hep-th/0107180 | T3 | The large M limit of noncommutative open strings at strong coupling | abstract: off target |
| 2676893 | none | T4 | Aspects of linearized perturbations of black holes and flat black strings | abstract: black holes |
| 1852143 | none | T1 (additional) | Cremona21 | read in part |
| 1787132 | none | T1 (additional) | The projective to Einstein correspondence and a kink on a wormhole (thesis) | abstract: a φ⁴ kink on a 3+1 wormhole; its "exactly one discrete mode" is the kink's spectrum, a different problem |
| 1705990 | 1811.12690 | T2 (additional) | Euclidean axion wormholes have multiple negative modes | abstract: Euclidean action, a different object |
| 1751224 | 1908.09650 | T2 (additional) | The φ⁴ kink on a wormhole spacetime | abstract: a test field |
| 2737315 | 2312.08971 | T2 (additional) | Stability of axion-dilaton wormholes | abstract: Euclidean, homogeneous perturbations |
| 2973126 | 2509.19822 | T2 (additional) | Axion boson stars with wormhole topology | abstract: boson stars with an Ellis-type wormhole |
| 3215967 | 2610.23497 | T2 (additional) | Can coupled thawing quintessence reproduce DESI DR2? | abstract: off target |
| 805903 | 0812.4037 | T3 (additional) | The induced cosmological constant as a tool for exploring geometries | abstract: off target |
| 812753 | 0902.1087 | T3 (additional) | Naked singularity in a modified gravity theory | abstract: off target |
| 1199262 | 1211.1801 | T4 (additional) | Classical stability of black holes under massless Dirac perturbations | abstract: off target |

Nine of the 33 records were read (TS13, S2610, GGS09a, GGS09c, CPS20, BFZ11, Bron18, S2611, Cremona21); 24 were judged from
title and abstract, one of them (1600650) with its DOI tried once.

Abstract-only candidates on 4D radial stability of wormholes with other matter, found in the stored JSON and not
downloaded: 1006.1527 (sine-Gordon ghost; its abstract says the wormholes are stable), 1001.1202 (exotic dust and a
magnetic field), 0911.4456 (a dust-filled Ellis–Bronnikov–Morris–Thorne wormhole), 1710.01884 (complex ghost scalar),
1705.05906 (long throats), 2403.08387 (slow rotation, l = 0; its abstract says "the unstable mode present in the static
case"), 2502.05486 (spectral-method quasinormal modes, massive phantom wormholes), 2012.06213 (Ellis wormholes in AdS),
1302.5560 (chiral fields), 2507.02258 (charged Ellis–Bronnikov), 1312.6929 ("Example of a stable wormhole in general
relativity"). By title and abstract none counts the unstable modes of the D-dimensional ghost-scalar wormhole. A full read
might say otherwise; none was made.

## Closest works

### Cremona's thesis, Appendix D.1 (the nearest work)

Read: the front matter, the Chapter 5 and Section 7.2.1 statements about the spectrum, Section 8.2, Remark 65, and Appendix D.1 to
D.3 (D.1.1–D.1.5, the Ellis–Bronnikov section D.2, the AdS section D.3) with Remark 99 (E.1), as PDF text. Not read:
Chapters 2–4 and 6, Appendices A–C, E beyond Remark 99, and F.

Setting. The thesis treats the static solution in spacetime dimension d + 1 with d ≥ 3, so D = d + 1. Its master equation
is (7.19) with potential (7.20), and Appendix D.1 studies the operator H = −d²/dx² + V on L²(ℝ). With ρ the areal
radius, the equation for χ₀⁺ is (D.30), −χ″ + (1/(4ρ²))[(d−3)(d−5) − 3(d−1)²/ρ^{2(d−2)}]χ = 0, and (D.31) is
ρ″ = (d−2)/ρ^{2d−3}, ρ(0) = 1, ρ′(0) = 0. This matches the potential of `one_mode.md` with n = d − 1, compared by eye
from the printed formulas and not checked symbolically (recommended task 3).

What it contains.

- Counting rule. For an even V it states the general facts (D.8) and (D.9): χ₀⁺ (even) and χ₀⁻ (odd) are the zero-energy
  solutions with data (1, 0) and (0, 1), "The forthcoming statements are extracted from Refs." [Q31] its reference list,
  N^± "is the number of zeroes of" [Q23] χ₀^±, and N = N⁺/2 + (N⁻ − 1)/2 is the number of eigenvalues. This is the
  parity-sector reduction, with the same two solutions as `one_mode.md` Step 3 (χ_N even, χ₀ = s odd).
- Finiteness. The criterion (D.7), limsup x²V > −1/4 ⇒ N < ∞, gives N < ∞ for every d ≠ 4, since x²V → (d−3)(d−5)/4. At
  d = 4 the limit is −1/4, "and (D.7) cannot be applied" [Q22] (Remark 93). Eq. (D.9) is used in any dimension.
- Existence. Remark 92 says the authors of Ref. [35] (Torii–Shinkai) presume at least one eigenvalue, reporting numbers
  for d = 3, 4, …, 10, 19, 49, 99. The thesis continues: "Hereafter we will prove analytically that H actually possesses
  eigenvalues" [Q20], with the trial function f = ρ^(−d/2) (D.13). Its mean value (D.15) is negative for every d ≥ 3,
  so N ≥ 1 for every d ≥ 3 (Remark 93; proved by hand in the thesis, not re-checked here), with µ₁ ≤ µ(f).
- Uniqueness. Remark 93: "there is numerical evidence that H has just one eigenvalue" [Q21], from zero counts computed
  "for many values of d between 3 and 499" [Q24] (Subsection D.1.4 says d = 3 to d = 500). D.1.4 states that "for all the
  tested values of d" [Q29] the even solution has just two zeros and the odd one "has just one zero (the point x = 0)"
  [Q30]. The figures are for d = 4. Remark 94 begins "Let us accept Eq. (D.17) in any dimension" [Q25], and Remark 99
  (start of E.1) says "from now on we accept this result as true" [Q26].
- Where the count is used. Remark 65 (Section 7.2.1) says "we can profit from the discussion in Appendices D.1 and E.1 on
  the spectra of this operator" [Q33] to build the solution of the master equation from the spectral decomposition.
- Chapter 5 (p. 114). It says "In Appendix D.1 we prove the following facts which are valid for every" [Q19] d ≥ 3 and
  every b > 0, and lists (i) a point spectrum consisting of a unique, simple eigenvalue µ₁ < 0 and (ii) the continuous
  spectrum [0, +∞). Appendix D.1 proves the existence of µ₁ and the continuous spectrum; for uniqueness it gives the
  numerical evidence above.
- Instability in any dimension. The introduction contains "and proved that it is linearly unstable, in any dimension,
  under spherically symmetric time-dependent perturbations." [Q27]. That is a statement of instability, the existence
  half (N ≥ 1), not of uniqueness.
- D = 4. Remark 95 (App. D.2) says the γ₁ = 0 operator is the d = 3 case of D.1, so its properties "can be inferred"
  from D.1 with d = 3. It then sketches "a possible proof" with the Sturm oscillation theorem (Refs. [65, 66], Weidmann and
  Simon) for each γ₁, including γ₁ = 0: the zero-energy solution has one zero. This is the argument of CPS20 [Q08].
- Other operator. Remark 97 (App. D.3, the AdS wormhole with Dirichlet ends) says "one can prove that the operator H has
  exactly one negative" [Q28] eigenvalue by the Sturm oscillation theorem (Theorem 3.4 of Simon). That operator differs
  from the Ellis one and lives on a finite interval.

What it does not contain.

- A proof of N⁺ = 2 and N⁻ = 1 for any d, or of N = 1 for any d ≥ 4. The count is numerical (to d = 500, with no error
  estimate or control stated) and then accepted.
- A separate argument at d = 4 (D = 5), where it says its finiteness criterion fails.
- The Beta-function sign, a comparison lemma, or any bound on the zero of the even solution beyond the numerics.
- INSPIRE citers: the record has none, and S2610 cites CPP19 and CPS20 instead.

### Torii–Shinkai 2013 (TS13), D = n

It derives the regular master equation in D dimensions, searches eigenfunctions numerically and reports a table of
ω² < 0 values: "find them in any dimension n. There exists one negative eigenvalue" [Q13]. The conclusion says "we showed
that the solutions have one negative mode" [Q14]. A grep of its TeX for nodal, oscillat, Sturm, node, zero mode and
zero-energy finds no hit, so it has no nodal or oscillation argument and no zero-energy solution. It does not say a second
negative eigenvalue is excluded.

### Dzhunushaliev et al. 2013 (Dz13) and S2610: D = 5, rotating

Dz13 constructs 5D rotating wormholes with equal angular momenta and perturbs them through three functions (G₀, G₁, G₂),
with the static wormhole as the limit. Its figure caption has "(a) the single unstable mode of the static wormhole,"
[Q35]. The text says "as expected, there is a normalizable unstable mode in the static case" [Q36], and refers also to a
conference poster by Shinkai and Torii, not to TS13. For the static case it finds a zero mode (G₂ constant), "which is,
however, not normalizable." [Q37]. Part (b) of the same caption shows two unstable modes of the rotating wormhole at
J/A = 0.05475. The paper has no count argument for the static case.

S2610 repeats this on an exact rotating background: "Besides the ordinary unstable mode of the static wormhole, rotation
renders the descendant of its non-normalizable zero mode normalizable." [Q34]. Its two unstable frequencies coalesce at
an exceptional point. Its introduction says "in four dimensions it possesses a single exponentially growing radial mode,
as established by several complementary formulations" [Q16], citing GGS09a, BFZ11, CPP19 and CPS20. It continues "The
instability persists for the higher-dimensional generalizations, which likewise possess a radial unstable mode" [Q17],
citing TS13 alone. It cites no thesis. Neither paper proves a static count for D = 5. Both say the D = 5 static zero mode
is not normalizable.

### González–Guzmán–Sarbach I (GGS09a), D = 4

- Abstract: the wormholes "possess precisely one unstable, exponentially in time growing mode" [Q01].
- γ₁ ≠ 0. After an S-deformation by Ψ₀ the potential is W, and the zero mode 1/Ψ₀ = (x − γ₁)/(√(1+x²) F(x)) · e^{γ₁ arctan x}
  decays, because F grows linearly. It has precisely one zero, at the throat x = γ₁. The nodal theorem (footnote:
  Courant–Hilbert) gives "that H possesses exactly one bound state" [Q02].
- γ₁ = 0. The function x/√(1+x²) does not decay. "Nevertheless, we may still expect the existence of a unique bound state
  with negative energy by continuity." [Q03] A Rayleigh–Ritz bound with the trial functions (1+x²)^(−K/2) follows, for
  W = −3/(1+x²)², "to obtain an upper bound for the ground state energy".
- Not in it: D > 4; a proof for γ₁ = 0.

### González–Guzmán–Sarbach on charged wormholes (GGS09c), D = 4

- Abstract: "We prove that all subcritical and all critical solutions possess one exponentially in time growing mode."
  [Q07]
- The classes are by Λ := √(γ₁² − e^{2γ₀}ε²): subcritical Λ > 0, critical Λ = 0 with d = γ₀ − log(1 − γ₁ y), supercritical
  Λ = iμ. At ε = 0 and γ₁ = 0 the printed formulas give Λ = 0 and d = γ₀, and the zero mode reduces to x/√(1+x²), the
  symmetric Ellis–Bronnikov mode. The paper does not say in its critical-case section that the uncharged symmetric member
  is covered, so this is my reading of its definitions.
- Critical case. The zero mode is not normalizable, "so the above argument based on the nodal theorem does not directly
  apply" [Q04]. It builds a family f_n of static solutions on [−n, ∞) and concludes: "It then follows from the results in
  Ref. [hApQ95] that there is a unique bound state with negative energy, as in the subcritical case." [Q05]
- hApQ95 is Amann–Quittner, J. Math. Phys. 36, 4553 (1995), DOI 10.1063/1.530907, "A nodal theorem for coupled systems of
  Schrödinger equations and the number of bound states". The DOI returned HTTP 403, so its hypotheses are unread
  (`doi_tries.tsv`). A guessed DOI (10.1063/1.530905) resolved to an unrelated paper and is logged as such.
- Printed property "(iii) f_n has exactly one zero on the interval x > n" [Q06], though f_n lives on [−n, ∞). It is
  probably a typo for x > −n. Reported, not corrected.
- Not in it: D > 4.

### Cremona–Pizzocchero–Sarbach 2020 (CPS20) and Cremona–Pirotta–Pizzocchero 2019 (CPP19), D = 4

- CPS20 Section VI.1 opens "Let us now sketch some spectral features" [Q11]. Its zero-energy solution has one zero, and by
  the Sturm oscillation theorem "it follows that for each γ₁ including γ₁ = 0, the Schrödinger operator in the master
  equation possesses a single bound state with negative energy" [Q08]. For γ₁ = 0 the
  solution is x/√(1+x²), "which is not normalizable but still has a single zero" [Q09].
- Section VII.1: "Due to general facts on Schrödinger operators [Ber], and to a specific analysis performed in [GGS09a] for
  the potential" [Q32] V = −3b²/(x²+b²)², the point spectrum is a unique simple eigenvalue µ₁ < 0. For γ₁ = 0 this
  rests on GGS09a's continuity remark and on the sketch above. For the Ellis case the Sturm theorem is cited to Weidmann's book and Simon's chapter "and references therein"; the
  theorem numbers (Weidmann 14.8, Simon 3.4) appear in its de Sitter and AdS sections. Neither was read (landing pages only).
- Introduction: the higher-dimensional extension is credited to Torii–Shinkai, "eventually showing that the wormhole under
  consideration is unstable in any dimension" [Q10]. That is instability, not a count.
- CPP19, the Ellis–Bronnikov–Morris–Thorne case: "In [Gon] the linear instability of the general Bronnikov solution is
  derived" [Q12], and for the operator H_a of the symmetric wormhole, "in [Gon] it is proved that the discrete spectrum of
  H_a consists of exactly one eigenvalue" [Q38]. [Gon] is GGS09a, which for γ₁ = 0 says it expects the count [Q03].
  Reported, not corrected.

### Works that name the method

- BFZ11 (D = 4): "we prove the instability of all static solutions with" [Q15] a phantom scalar and V(φ) = 0 under
  spherical perturbations. It credits the S-deformation to Ishibashi–Kodama papers (its refs kod03, kod11). It proves
  instability, not a count.
- BKZ12, KI03, GHI04: the greps in `source_greps.txt` find no count of unstable modes of a wormhole. KI03 gives the
  D-dimensional master equation for black holes and GHI04 treats naked singularities. Kimura17 says, in a toy
  model, "if h₁(x₂ − x₁) ≥ π/2, there exists at least one bound state" [Q39], a lower bound on the number.
- Bron18 (review): says the Darboux transformation, also called S-deformation, was used in kod03 and kod11 to turn a
  partly negative potential positive-definite for higher-dimensional black holes, and later by González et al. for
  anti-Fisher wormholes. No D > 4 wormhole count in the greps.
- S2611 (a test scalar with a nonminimal coupling on the fixed Ellis background): a count of unstable modes by an exact
  formula, "The inequality is strict because a threshold state does not itself grow." [Q18] It adds that the same count
  follows from the Sturm oscillation theorem on the full line. It is a different problem (a test field, not the ghost
  scalar's own perturbation).

### Unavailable

| Work | Route tried | Response |
|---|---|---|
| Amann–Quittner 1995, DOI 10.1063/1.530907 | DOI once | 403 (pubs.aip.org) |
| Weidmann, Lecture Notes in Math. 1258, DOI 10.1007/BFb0077960 | DOI once | Springer landing page, no text |
| Simon, in Sturm–Liouville Theory (Birkhäuser 2005), DOI 10.1007/3-7643-7359-8_2 | DOI once | Springer landing page, no text |
| Kleihaus–Kunz, Rotating Wormholes, DOI 10.1007/978-3-319-55182-1_3 | DOI once | Springer landing page, "Buy Chapter" |
| Courant–Hilbert (the nodal theorem, cited by GGS09a) | not tried; a book | |

## Method comparison

| Step in `one_mode.md` | Cremona21 D.1 | GGS09a | GGS09c | CPS20 | TS13, Dz13, S2610 |
|---|---|---|---|---|---|
| Parity sectors treated separately (Steps 3, 5) | yes: (D.8), (D.9) | no | no | no | no |
| Zero-energy zero counts, exact (Step 3) | numerical, d = 3–500: N⁺ = 2, N⁻ = 1 | analytic for the one zero mode, D = 4 | the f_n family, D = 4 | the same zero mode, D = 4 | none; Dz13 and S2610 note the D = 5 zero mode is not normalizable |
| Count at the continuum edge without a cited oscillation theorem (Steps 4–6) | no: (D.9) is used from the references, and (D.7) cannot be applied at d = 4 | no: continuity | no: Amann–Quittner | no: Sturm theorem | none |
| Beta-function sign for D ≥ 6 (Step 3) | no | no | no | no | no |
| Covers D = 4, γ₁ = 0 | numerics at d = 3 and a Sturm sketch (D.2) | "by continuity" | by the printed definitions (critical class), resting on Amann–Quittner | sketch | numerics (TS13) |
| Covers D > 4 | numerics, d ≤ 500 | no | no | no | numerics: TS13 to D = 100; Dz13, S2610 at D = 5 |

`one_mode.md` supplies analytically what the thesis finds numerically: its Step 3 gives the even zero-energy solution one
positive zero (so N⁺ = 2) and the odd one none beyond the throat (so N⁻ = 1), for every D ≥ 4. Its Steps 4–6 count the
eigenvalue from those two facts with a Wronskian comparison and need neither a finiteness criterion nor an oscillation
theorem at the edge of the continuum. For D = 4 and 5 `one_mode.md` needs no Beta function because H → −∞. This is a
comparison of statements as printed; it is not an independent check of either.

## What the proof must credit

- Cremona21 D.1: the reduction of the count to the two zero-energy solutions (D.8)–(D.9); the trial-function proof of at
  least one eigenvalue for every d ≥ 3 (the existence half of Step 6); the numerical zero counts for d = 3–500; the
  observation that the finiteness criterion fails at d = 4.
- TS13: the D-dimensional solution, the regular master equation (as used in Paper III), and the numerical eigenvalues for
  D = 4–11, 20, 50, 100.
- Dz13 and S2610: the D = 5 static single unstable mode in their setting, and the observation that the static zero mode is
  not normalizable.
- GGS09a: the regular master equation at D = 4 and the count for γ₁ ≠ 0; the statement for γ₁ = 0 as an expectation.
- GGS09c: the critical class and its construction, which by the printed definitions contains the D = 4 symmetric wormhole.
- CPS20: the gauge-invariant derivation at D = 4 and the Sturm-theorem sketch for γ₁ = 0.
- The comparison idea in Step 4 is Sturm's. Credit it to Sturm and to the standard sources the above papers cite
  (Courant–Hilbert; Weidmann; Simon), none of which was read.

## Disagreements with repo text

| Place | Text | Record |
|---|---|---|
| `one_mode.md`, "Relation to the literature" | "Found by two searches: nothing proving the count in D > 4." | This task logged 61 rows (46 INSPIRE queries). Nothing proves it; the thesis argues it numerically and was not reached by those two searches. |
| `one_mode.md` | "[GGS09a] … (Read through an ar5iv page via a summarizing fetch.)" | Now read from TeX. The quotes agree with its summary. |
| `one_mode.md` | "which until now rested on Torii and Shinkai's numerics in D = 4–11, 20, 50, 100 [TS13] and, at D = 4, on the arguments of [GGS09a] and [CPS20]" | Add the thesis (numerics to d = 500, parity reduction), GGS09c (critical class at D = 4) and Dz13 (D = 5 static mode). |
| `one_mode.md` | "[CPS20] … without deriving it there" | Agrees: Section VII.1 cites [Ber] and GGS09a, and Section VI.1 is a sketch. |
| Thesis, Chapter 5 | "In Appendix D.1 we prove the following facts which are valid for every" [Q19], the list including a unique eigenvalue | D.1 proves N ≥ 1; N = 1 is numerical, then accepted (Remarks 93, 94, 99). Reported, not corrected. |
| CPP19 | [Gon] "proved" exactly one eigenvalue for the symmetric operator [Q38] | GGS09a says it expects this for γ₁ = 0 [Q03]. |
| GGS09c critical case | property (iii) says "x > n" [Q06] | f_n lives on [−n, ∞). Probably a typo. |
| #27 conclusion C03 | "The literature gives no proof of 'exactly one' beyond D = 4 (GGS I)" | Holds for proofs. It omits the thesis, which argues the count by numerics and is not in INSPIRE's citer lists. |

## Recommended tasks

1. **Credit the thesis, GGS09c and Dz13 in `one_mode.md` and Paper III** (Paper III by #24).
   - What: add Cremona21 App. D.1, GGS09c and Dz13 to the literature section, with what each contains and does not (this
     note).
   - Why: the thesis is the nearest published count; omitting it misstates the record.
   - Acceptance: the section names all three, cites section and equation numbers, and a grep of it for "two searches"
     finds none. Depends on this note's merge and on #24.
2. **Read Amann–Quittner 1995, Weidmann Theorem 14.8 and Simon Theorem 3.4.**
   - What: obtain the statements through an open copy or the coordinator's library access (no route around the paywall)
     and record each theorem's hypotheses.
   - Why: GGS09c's critical case and the Sturm sketches of CPS20 and the thesis rest on them, and the question is whether
     they hold at the edge (tail ~1/x² at D = 4, tail −1/(4x²) at D = 5).
   - Acceptance: each hypothesis is quoted with its theorem number, and the record says whether the D = 4, γ₁ = 0 and
     D = 5 potentials meet it. Depends on access.
3. **Check symbolically that the thesis potential (7.20) equals `one_mode.md`'s U.**
   - What: sympy check of (D.30) against U with n = d − 1, with a mutation (one coefficient scaled) that fails.
   - Why: this note compared them by eye.
   - Acceptance: the difference simplifies to 0 for symbolic d, and the mutated version does not.
4. **Count the zeros of the thesis' own zero-energy systems (D.30)–(D.31) at D = 4, 5, 6, 8, 12, 20, 50.**
   - What: integrate the thesis' Cauchy problems independently of `one_mode.md`'s code and count the zeros of χ₀^±.
   - Why: a cross-check of Step 3 by code that shares nothing with it.
   - Acceptance: N⁺ = 2 and N⁻ = 1 at the listed D, and a mutated potential that changes a count.
5. **Read the rest of the thesis for further count statements.**
   - What: Chapters 2–4 and 6, Appendices E and F (not read here).
   - Why: this note read the parts that carry the count; a later chapter might state N = 1 with an argument.
   - Acceptance: a list of every spectral statement with page numbers, or "none".
6. **Read the abstract-only candidates and the Kleihaus–Kunz chapter.**
   - What: the 11 candidates listed above, and the chapter through the coordinator's access, for statements about the
     number of static unstable modes.
   - Why: judged from abstracts only; the chapter's static limit is the D = 5 case.
   - Acceptance: for each, a quote with page or section number of any count statement, or "none". Low priority.
     Depends on access for the chapter.

## What ran

All commands run from the repository root with `nice -n 10`, one at a time, on rpi5-ubuntu, 2026-12-17. Exit codes were read
from the shell, not through a pipe.

| Command | Exit | Result |
|---|---|---|
| `python3 -I notes/novelty/one_mode_prior23_screen.py --raw27 <I27 raw>` | 0 | all controls ok; 577 records; T1 3, T2 10, T3 9, T4 1 |
| same with `--extra <I23 raw>` | 0 | 362 additional records; T1 2, T2 5, T3 2, T4 1 |
| screen `--mutate=dropcount`, `dropmethod`, `dropdim`, `dropwh`, `loosedim`, `dropfile`, `narrowcount` | 1 each | each fires |
| `python3 -I notes/novelty/one_mode_prior23_quotes.py --greps <I23 raw>/source_greps.txt` | 0 | 15 sources hash-checked; 39 of 39 quotes found; 39 of 39 cited with the shown form |
| quote script `--mutate=altersum`, `altertext`, `dropsource`, `swapsource`, `dropcite`, `alterrecord` | 1 each | each fires |

The 61 query rows are in `queries.tsv` (raw folder). The batch scripts (`batchA.sh`, `batchC.sh`, `fetch_src.sh`) and the
helper `q23.py` are in the raw folder next to the JSON they wrote. A planted-truth control for the quote script (a quote
wrapped over two lines is found at its line, a one-word change is not found, a ligature page matches, a hyphenated word
is joined) runs before the real data.

## Limits

- The lists searched are INSPIRE (full text, titles, abstracts, citers of eight papers) and seven web searches. Papers
  that INSPIRE does not index with an abstract, that cite none of the eight, or that use words outside the patterns can be
  missed. The thesis is such a record.
- Fifteen downloaded sources were read or searched: nine records in the disposition table were read in part, six more
  (CPP19, Dz13, BKZ12, KI03, GHI04, Kimura17) came from citer trails and were read by passage or by grep. The 24 other
  records in the table were judged from title and abstract.
- Quotes are checked against the file text, not against the printed journal pages.
- Nothing here says the count is or is not in print outside these lists.

## Edits made with this note

- `notes/literature.md`: entries for the thesis, GGS09c, CPP19, Dz13 and a TS13 reread.
- `notes/novelty/RESULTS.md`: a section "D > 4 one-mode proof: prior work (#23)".
- `notes/wormhole_largeD/one_mode.md`: a dated update to "Relation to the literature". Paper III is unchanged (#24).

## Review (coordinator, 2026-12-17)

Scope: 9 files, all named by the task. Paper III is untouched, and no novelty sentence was added. Merged into main as
764e4df.

Rerun on the Mac from `notes/novelty/` (`.venv/bin/python -I`, Python 3.14, `OMP_NUM_THREADS=1`, `nice -n 10`), against
`negative-mass-raw` at 1e5e2444d:

| Command | Exit | Against the stored output |
|---|---|---|
| `one_mode_prior23_screen.py --raw27 ../../../negative-mass-raw/I27-negative-mass-sprite3` | 0 | equal line for line |
| the same with `--mutate=narrowcount` | 1 | fires, 2 checks |

The quote check was not rerun, because the downloaded sources are kept only as sha256 sums.

What this changes:
- The parity-sector reduction of the count, N = N⁺/2 + (N⁻ − 1)/2, is in [Cre21] App. D.1, together with numerical
  counts for d = 3 … 499. `one_mode.md`'s own part is narrower: the exact zero count of Step 3, with the Beta-function
  sign for D ≥ 6, and the threshold case D = 4, γ₁ = 0 handled without an oscillation theorem at the edge of the
  continuum. Any write-up must credit [Cre21] for the reduction, and GGS09c and CPS20 for the D = 4 arguments.
- The proof itself still has no independent review (#22, on hold). PLAN.md calls it proved; nothing yet calls it new.
- Five of the six commit titles lack the `(#23)` suffix. They are pushed and stay.
