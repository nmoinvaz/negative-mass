# Paper III prior work: large-D growth rate of the ghost-wormhole instability (#27)

Run 2026-12-17 on sprite3. Raw folder: `negative-mass-raw/I27-negative-mass-sprite3` (queries, INSPIRE JSON, source hashes;
its README lists the files). Check: `python3 notes/novelty/paper3_prior27.py --raw <raw folder>`, output in
`paper3_prior27_output.txt`. This note proposes a Paper III section for `notes/novelty/RESULTS.md` and wording
changes for `notes/wormhole_largeD/README.md` and `paper/3-wormhole-largeD/main.tex`. None of them is applied.

Nothing here claims novelty. It records what the searches found and did not find.

## Answer

- **No large-D treatment of the Ellis–Bronnikov ghost wormhole, or of any wormhole or throat instability, was found.**
  Not in the citers of Torii–Shinkai 2013 (65), of González–Guzmán–Sarbach I (251) and II (163), nor among the 242 citers of
  Emparan–Suzuki–Tanabe 2013. No record cites both a wormhole-instability paper above and Emparan–Suzuki–Tanabe: the
  wormhole-side lists hold 308 distinct records, the large-D list 242, and together 550 (zero overlap; the three `refersto ... and refersto ...` rows return 0).
  Absence from these lists, from 41 searches and from the paper titles and abstracts screened shows no such work in the lists searched. It does not prove that
  none exists.
- **The growth rate's dimension dependence exists only as numbers.** Torii–Shinkai Table I (11 values of n, 4 to 100)
  and the sentence "The time scale of instability becomes shorter as n becomes large". GGS I gives the 4D time scale
  (0.846 throat radii; table over a family, not over D). No formula or large-n analysis is in TS13, in its two
  conference reports, or in Shinkai–Torii 2017.
- **The nearest large-D work is about scalar collapse and black holes, not wormholes.** Clark–Pimentel 2504.10590
  (matched 1/D expansions, Lyapunov exponents of the unstable modes of a critical solution) is the closest in method.
  Large-D growth rates of black-string instabilities exist (EST13 §GL to next-to-next-to-leading order, Sadhu–Suneeta 1604.00595).
  None has a ghost field or a throat.
- **Paper III against the record: 14 claims checked; 10 agree, 3 are partial, 1 conflicts. None concerns its results.**
  - C02 (conflict): the intro says SH02 and GGS II call the expansion "inflationary". GGS II's text has no "inflat"; SH02 does.
  - C11 (partial): "the comparison with the linear growth rate does not appear in SH2002, GGS2009a" omits that GGS I gives
    the linear time scale and GGS II compares the e-folding times of single runs with it. What neither has is a lifetime
    law near threshold.
  - C07, C14 (partial): EST13 is about black holes, not compact objects in general; the search statement in the Discussion
    and the README "Limits" (three web searches) are narrower than this record.

## Identifiers

| Paper | INSPIRE recid | arXiv | Journal | Citers (INSPIRE, 2026-12-17) |
|---|---|---|---|---|
| Torii–Shinkai 2013 (TS13) | 1253353 | 1309.2058 | PRD 88, 064027 | 65 |
| González–Guzmán–Sarbach I (GGS09a) | 787230 | 0806.0608 | CQG 26, 015010 | 251 |
| González–Guzmán–Sarbach II (GGS09b) | 787653 | 0806.1370 | CQG 26, 015011 | 163 |
| Emparan–Suzuki–Tanabe 2013 (EST13) | 1221232 | 1302.6382 | JHEP 06 (2013) 009 | 242 |

Found with `q=arxiv:<id>` (Q01 to Q04); each returned one record. As the RESULTS.md note says, only `refersto:recid:<n>`
was used for citers.

## Queries and citation trails

Every row is in the raw folder (`queries.tsv`, `queries_arxiv.tsv`, `queries_web.tsv`) with its UTC time. The hit count is
INSPIRE's `hits.total`, the arXiv API's `totalResults`, or the number of results the web search returned (always 10).
The first arXiv attempt was rate-limited and is kept as `queries_arxiv_first_attempt_rate_limited.tsv`. Web searches
carry no time of day. Besides these rows there were 42 INSPIRE and 4 Crossref lookups by identifier (the 16 references of
Paper III in `refs/`, and one record per paper read in `inspire/meta/`).

<!-- QUERIES -->
| id | date | source | query | hits |
|---|---|---|---|---|
| Q01 | 2026-12-17 | INSPIRE | `arxiv:1309.2058` | 1 |
| Q02 | 2026-12-17 | INSPIRE | `arxiv:0806.0608` | 1 |
| Q03 | 2026-12-17 | INSPIRE | `arxiv:0806.1370` | 1 |
| Q04 | 2026-12-17 | INSPIRE | `arxiv:1302.6382` | 1 |
| Q05 | 2026-12-17 | INSPIRE | `refersto:recid:1253353 (page 1)` | 65 |
| Q06 | 2026-12-17 | INSPIRE | `refersto:recid:787230 (page 1)` | 251 |
| Q07 | 2026-12-17 | INSPIRE | `refersto:recid:787230 (page 2)` | 251 |
| Q08 | 2026-12-17 | INSPIRE | `refersto:recid:787653 (page 1)` | 163 |
| Q09 | 2026-12-17 | INSPIRE | `refersto:recid:1221232 (page 1)` | 242 |
| Q10 | 2026-12-17 | INSPIRE | `refersto:recid:1221232 and (t wormhole or abstracts.value:wormhole or t throat or abstracts.value:throat)` | 1 |
| Q11 | 2026-12-17 | INSPIRE | `(t "large D" or t "large dimension" or t "large number of dimensions" or t "large-D" or abstracts.value:"large D" or abstracts.value:"large-D") and (t wormhole or abstracts.value:wormhole)` | 0 |
| Q12 | 2026-12-17 | INSPIRE | `(t "large D" or t "large-D" or abstracts.value:"large D" or abstracts.value:"large-D") and (t throat or abstracts.value:throat)` | 4 |
| Q13 | 2026-12-17 | INSPIRE | `refersto:recid:1253353 and (t instab* or abstracts.value:instab* or t stability or t perturbation*)` | 10 |
| Q14 | 2026-12-17 | INSPIRE | `refersto:recid:787230 and (t "higher dimension*" or abstracts.value:"higher dimension*" or abstracts.value:"large D")` | 1 |
| Q15 | 2026-12-17 | INSPIRE | `(t wormhole or abstracts.value:wormhole) and (abstracts.value:"large D" or abstracts.value:"large number of dimensions" or abstracts.value:"large dimension" or abstracts.value:"D to infinity" or abstracts.value:"D \to \infty" or abstracts.value:"1/D")` | 8 |
| Q16 | 2026-12-17 | INSPIRE | `refersto:recid:1253353 and refersto:recid:1221232` | 0 |
| Q17 | 2026-12-17 | INSPIRE | `refersto:recid:787230 and refersto:recid:1221232` | 0 |
| Q18 | 2026-12-17 | INSPIRE | `refersto:recid:787653 and refersto:recid:1221232` | 0 |
| Q19 | 2026-12-17 | INSPIRE | `refersto:recid:1221232 and (abstracts.value:"unstable mode" or abstracts.value:"growth rate" or abstracts.value:"instabilit*" )` | 5 |
| Q20 | 2026-12-17 | INSPIRE | `(abstracts.value:"large D" or abstracts.value:"large-D" or t "large D") and (abstracts.value:"critical collapse" or abstracts.value:"Choptuik" or abstracts.value:"scalar field collapse")` | 8 |
| Q21 | 2026-12-17 | INSPIRE | `(t wormhole or abstracts.value:wormhole) and (abstracts.value:"higher dimension*" or abstracts.value:"higher-dimension*" or abstracts.value:"n-dimension*" or abstracts.value:"arbitrary dimension*") and (abstracts.value:instab* or abstracts.value:stability)` | 2 |
| Q22 | 2026-12-17 | INSPIRE | `refersto:recid:1603086` | 12 |
| Q23 | 2026-12-17 | INSPIRE | `refersto:recid:2898811` | 7 |
| Q24 | 2026-12-17 | INSPIRE | `refersto:recid:586606 and (abstracts.value:"higher dimension*" or abstracts.value:"large D" or abstracts.value:"dimension*")` | 4 |
| Q25 | 2026-12-17 | arXiv API | `abs:wormhole AND (abs:"large D" OR abs:"large-D" OR abs:"large number of dimensions" OR abs:"large dimension")` | 1 |
| Q26 | 2026-12-17 | arXiv API | `abs:"ghost scalar" AND abs:wormhole AND abs:instability AND abs:"higher dimension"` | 1 |
| Q27 | 2026-12-17 | arXiv API | `abs:Ellis AND abs:wormhole AND (abs:"higher dimension" OR abs:"arbitrary dimension")` | 1 |
| Q28 | 2026-12-17 | arXiv API | `abs:"large D" AND (abs:throat OR abs:wormhole OR abs:bounce)` | 3 |
| Q29 | 2026-12-17 | arXiv API | `abs:"large D" AND abs:instability AND abs:"effective theory"` | 6 |
| Q30 | 2026-12-17 | arXiv API | `abs:"large D" AND (abs:"unstable mode" OR abs:"growth rate")` | 5 |
| Q31 | 2026-12-17 | arXiv API | `ti:wormhole AND abs:"unstable mode" AND abs:dimension` | 2 |
| Q32 | 2026-12-17 | arXiv API | `abs:"phantom" AND abs:wormhole AND abs:"large number of dimensions"` | 0 |
| Q33 | 2026-12-17 | web (standard) | `large D limit wormhole instability growth rate ghost scalar Ellis-Bronnikov higher dimensions` | 10 results |
| Q34 | 2026-12-17 | web (standard) | `large D effective theory throat instability wormhole 1/D expansion Emparan Suzuki Tanabe` | 10 results |
| Q35 | 2026-12-17 | web (standard) | `Torii Shinkai wormholes higher dimensional space-time linear stability unstable mode growth rate D large analytic` | 10 results |
| Q36 | 2026-12-17 | web (standard) | `"large D" wormhole OR "traversable wormhole" stability analytic 1/D expansion arXiv` | 10 results |
| Q37 | 2026-12-17 | web (standard) | `Gonzalez Guzman Sarbach ghost scalar wormhole instability citations higher-dimensional growth rate dimension dependence` | 10 results |
| Q38 | 2026-12-17 | web (standard) | `1/D expansion ghost scalar field wormhole radial perturbation unstable mode eigenvalue analytic large dimension` | 10 results |
| Q39 | 2026-12-17 | web (standard) | `Ellis-Bronnikov wormhole any dimension instability time scale dimension dependence "large dimension" OR "large D" OR "D \to \infty"` | 10 results |
| Q40 | 2026-12-17 | web (standard) | `large D limit gravitational collapse critical exponent unstable mode analytic matched asymptotics scalar field Einstein-Klein-Gordon` | 10 results |
| Q41 | 2026-12-17 | web (standard) | `large D effective theory soliton boson star wormhole throat instability "large D" non-trivial dynamics near throat region width 1/D` | 10 results |
<!-- /QUERIES -->

Citation trails:

<!-- TRAILS -->
| trail | recid | citers | json file | screened by | opened |
|---|---|---|---|---|---|
| TS13 | 1253353 | 65 | `inspire/citers_ts13.json` | title and abstract, all 65 | 1309.2448, 2610.38659, 2610.29941, 1911.13103, 1805.02602, 1706.02070, 2503.07610, 2210.04905, 1365436, 1340924 |
| GGS09a | 787230 | 251 | `inspire/citers_ggsa_p1.json`, `inspire/citers_ggsa_p2.json` | title, all 251; abstract keywords | 2612.20890, 2612.23674, 2611.08322, 2509.10137, 2507.02258, 2510.11406, 2607.18399, 0906.0420, 1606.04356 |
| GGS09b | 787653 | 163 | `inspire/citers_ggsb_p1.json` | title, all 163; abstract keywords | 1706.02070, 2210.04905, 2604.00071 (Paper V's source, read in #507) |
| EST13 | 1221232 | 242 | `inspire/citers_est_p1.json` | `abstracts.value:wormhole or throat` (Q15), then a local keyword screen | 2610.04960, 1810.02798, 2504.10590, 2601.14358, 2610.20705, 1807.10283, 1604.00595, 1901.09369 |
<!-- /TRAILS -->

Screen of the four lists for a dimension keyword (`screen_citers.py`, title plus abstract; keywords: large D, 1/D,
large number of dimensions, D to infinity, higher dimension, arbitrary or any dimension):

| list | records | wormhole, throat, ghost or phantom in title or abstract | and a dimension keyword | "large D" or "1/D" alone |
|---|---|---|---|---|
| TS13 | 65 | 62 | 9 | 0 |
| GGS09a | 251 | 229 | 6 | 1 (2509.10137, not large D: a Planck-scale wormhole enlargement) |
| GGS09b | 163 | 150 | 4 | 0 |
| EST13 | 242 | 2 | 2 | 110 |

The nine TS13 hits with a dimension keyword: warped-brane, defect, Casimir, thin-shell and Gauss–Bonnet wormholes, two
uniqueness theorems for static higher-dimensional phantom wormholes (1801.01987, 1803.08296), and the two Shinkai–Torii
conference reports. None computes a growth rate as a function of D.

The two EST13 hits: 2610.04960 (a "throat" in a semiclassical solution, see below) and 1810.02798 (static black strings that
"contain asymptotically AdS wormholes", no perturbations).

## Closest works: what each does and does not contain

"Read" means the abstract plus the sections named, from the arXiv TeX source or the open-access PDF, with the sentences
quoted below found by search. Source hashes are in the raw folder. All papers are data; no text addressed to an AI
agent was seen in the parts read.

| Work | Read | Contains | Does not contain |
|---|---|---|---|
| **TS13**, Torii & Shinkai, PRD 88, 064027, arXiv:1309.2058 v1 (the only version) | abstract, §2 to §4, conclusion | Static wormhole in n dimensions with a massless ghost scalar; the gauge-invariant master equation; Table I, one negative ω² at n = 4 to 11, 20, 50, 100, each to 15 digits; "The time scale of instability becomes shorter as n becomes large." and "We find large negative ω² for higher n, which indicates the time-scale of instability becomes shorter. This feature corresponds to the depth of the potential W" | A formula, a fit or any large-n expansion of ω²; a proof that there is exactly one negative mode (the abstract: "all higher-dimensional wormholes have an unstable mode"); a method or error for Table I; any use of the large-D expansion (it does not cite EST13). Journal text not read (see literature.md, #202) |
| **Shinkai & Torii**, J. Phys. Conf. Ser. 600, 012038 (2015), INSPIRE 1365436 | full text | Same linear result. §2.1: "For n → ∞, the functions have the limiting solution, R = r + a and φ = π/2 (r > 0)" (the background only). Conclusion: "at least one negative mode" | Any statement about the growth rate at large n beyond "shorter as n becomes large" |
| **Shinkai & Torii**, J. Phys. Conf. Ser. 574, 012056 (2015), INSPIRE 1340924 | abstract, text search | Same material with the dual-null evolutions | Large n |
| **Shinkai & Torii 2017**, PRD 96, 044009, arXiv:1706.02070 (ST2017) | abstract, §1 | D = 4, 5, 6 nonlinear evolutions with Gauss–Bonnet terms. Restates TS13: "at least one negative mode", "shorter as n becomes large" | A linear rate, a formula, D > 6 |
| **GGS09a**, CQG 26, 015010, arXiv:0806.0608 | abstract, the nodal-theorem argument, "Time scale of the instability", conclusion | Proof of exactly one bound state (4D, spherical, two-parameter family); 4D time scale T = τ/r_throat = 0.846 at γ₁ = 0, falling to 0.590 as γ₁ → ∞ (a limit in the asymmetry, not in D); higher-dimensional theories listed as an open option ("iv) wormholes in modified or higher-dimensional theories of gravity") | Any D ≠ 4 |
| **GGS09b**, CQG 26, 015011, arXiv:0806.1370 | abstract, §"Time scale of the collapse", §"Time scale of the expansion" | Evolutions; e-folding time of the expanding runs p₂ → 0.85 and of the collapsing runs 0.836 for the smallest amplitude, compared with the linear 0.846 ("in good agreement with the prediction from perturbation theory"); final horizon mass m_AH ≈ 0.22; "exponential expansion" | The word "inflation" or "inflationary" anywhere in the text; a lifetime law ln(1/\|p − p*\|) (no hit for logarithm, scaling, critical in the TeX apart from an axis label); D ≠ 4 |
| **SH02**, PRD 66, 044005, gr-qc/0205041 | title, abstract, text search | "inflationary expansion" (title, abstract); e^{x⁻_H−3} ∝ E₀^{−0.60} (ghost) and E₀^{−0.61} (normal); M ∼ 0.30 a | A link of the fitted exponent to the linear mode (it assumed the static wormhole stable; GGS I found the mode) |
| **XCY2025**, JCAP 08 (2025) 012, arXiv:2503.07610 | abstract, §1 | 4D double-null pulses; says the static wormholes "possess notorious unstable radial modes in four and higher dimensions", citing GGS and TS13 | Any D dependence |
| **EST13**, JHEP 06 (2013) 009, arXiv:1302.6382 | abstract, intro, the Gregory–Laflamme section's opening | "Non-trivial black hole dynamics occurs at length scales that are 1/D times smaller than the horizon radius, and at frequencies D times larger"; the black-brane instability Ω(k) solved to next-to-next-to-leading order | The words wormhole or throat (searched). Anything off a horizon |
| **Emparan & Herzog**, Rev. Mod. Phys. 92, 045005, arXiv:2003.11394 | text search for wormhole, throat | A review of the large-D limit | A wormhole. "Throat" occurs only for AdS throats of extremal black holes and the SYK discussion |
| **Clark & Pimentel**, JHEP 11 (2025) 017, arXiv:2504.10590 | abstract, introduction, conclusions, §perturbations (outline) | Large-D matched asymptotic expansions in each of several scale regions for spherical collapse of a massless scalar; the critical solution is an unstable Einstein-like universe (its closed-FLRW reading); Lyapunov exponents of the unstable modes at large D and the mass exponent in the limit D → ∞ | A ghost field or a throat. The wormhole word appears once, in a footnote about Maloney–Meruliya–Van Raamsdonk "Ordinary wormholes" and the same FLRW equation |
| **Rozali & Way**, JHEP 11 (2018) 106, arXiv:1807.10283 | abstract, text search | Large-D scalar stars (oscillatons, boson stars), a threshold for horizon formation | A ghost field, wormhole, throat (searched in all TeX files: 0 hits) |
| **Ecker, Ecker & Grumiller**, PRL 136, 191401, arXiv:2601.14358 | abstract, text search | Analytic discretely self-similar solutions of Einstein–Klein–Gordon at large D | Wormhole, ghost, phantom, throat, growth, unstable (0 hits) |
| **Lai & Wen**, arXiv:2610.04960 | abstract, §"Throat formation" | Large-D DSS plus the Polyakov anomaly; the inner solution ends in "a local throat, or cornucopion, of the type familiar in semiclassical dilaton gravity" | A wormhole of Paper III's kind, a ghost field or any stability analysis of the throat |
| **Wu**, arXiv:2610.20705 | abstract only | Quantum growing mode with Lyapunov exponent D − 2 in large-D critical collapse | A wormhole (not in the abstract; text not read) |
| **Sadhu & Suneeta**, PRD 93, 124002, arXiv:1604.00595 | abstract only | Matched asymptotic expansions in the large-D limit for black-string perturbations | A wormhole |
| **Dzhunushaliev et al.**, PRD 88, 124028, arXiv:1309.2448 | abstract, text search | 5D rotating phantom wormholes; "the unstable mode of the static wormhole solutions vanishes when the angular momentum exceeds some critical value" | D-dependence |
| **Blázquez-Salcedo et al.**, arXiv:2610.38659 | abstract, text search | Exact 5D rotating wormholes; the static mode and an exceptional point; cites TS13 for "the higher-dimensional generalizations, which likewise possess a radial unstable mode" | A large-D analysis |
| **Cremona, Pizzocchero & Sarbach**, PRD 101, 104061, arXiv:1911.13103; **Cremona, Pirotta & Pizzocchero**, GRG 51, 19, arXiv:1805.02602 | abstracts | 4D gauge-invariant radial perturbation formalisms, a single unstable mode | D ≠ 4 |
| **2026 papers**: Bronnikov & Ibadov 2612.20890; Tangphati et al. 2612.23674; Bronnikov, Ibadov & Kunz 2611.08322; Shirokov & Nachevsky 2610.29941; Wu et al. 2507.02258; Blázquez-Salcedo et al. 2510.11406, 2607.18399 | abstracts | 4D radial stability of variants (trapped ghosts, Gauss–Bonnet shells, black bounces, rotation, charge) | D ≠ 4 in a growth-rate analysis |

Seen by title only and not read: the remaining records of the four citer lists. Whether any of the 308 wormhole-side records
contains a large-D passage that its title and abstract omit was not tested.

## Reference check of Paper III's bibliography

The bibliography has 16 items. Each was looked up by identifier in INSPIRE (`refs/<key>.inspire.json`) and, for the three
with a DOI but no arXiv number and for PSLQ, in Crossref (`refs/<key>.crossref.json`). Authors, title, volume and page agree
with Paper III's entry in all 16. MGM2026 is arXiv-only (INSPIRE has no journal data; arXiv lists S. Mittal, C. Gundlach and
L. Martel, submitted 2026-09-15, with the title Paper III uses). Bronnikov 1973 has no DOI; INSPIRE record 87389 gives
Acta Phys. Polon. B 4, 251. PSLQ is not in INSPIRE; Crossref gives doi:10.1090/S0025-5718-99-00995-3, which Paper III's entry does not print.

<!-- REFS -->
| key | identifier | verified in | INSPIRE recid |
|---|---|---|---|
| MT1988 | doi:10.1119/1.15620 | INSPIRE, Crossref | 269471 |
| Ellis1973 | doi:10.1063/1.1666161 | INSPIRE, Crossref | 86797 |
| Bronnikov1973 | inspire:87389 | INSPIRE (no DOI, no arXiv) | 87389 |
| GGS2009a | arXiv:0806.0608 | INSPIRE, arXiv TeX | 787230 |
| SH2002 | arXiv:gr-qc/0205041 | INSPIRE, arXiv TeX | 586606 |
| GGS2009b | arXiv:0806.1370 | INSPIRE, arXiv TeX | 787653 |
| TS2013 | arXiv:1309.2058 | INSPIRE, arXiv TeX | 1253353 |
| EST2013 | arXiv:1302.6382 | INSPIRE, arXiv TeX | 1221232 |
| Choptuik1993 | doi:10.1103/PhysRevLett.70.9 | INSPIRE, Crossref | 33714 |
| GMG1996 | arXiv:gr-qc/9606072 | INSPIRE | 420116 |
| CHM1999 | arXiv:gr-qc/9903081 | INSPIRE | 497094 |
| MGM2026 | arXiv:2609.17207 | INSPIRE, arXiv API, arXiv TeX | 3204115 |
| PSLQ1999 | doi:10.1090/S0025-5718-99-00995-3 | Crossref | none |
| GMG2007 | arXiv:0711.4620 | INSPIRE | 768973 |
| ST2017 | arXiv:1706.02070 | INSPIRE, arXiv TeX | 1603086 |
| XCY2025 | arXiv:2503.07610 | INSPIRE, arXiv TeX | 2898811 |
<!-- /REFS -->

## Paper III's text against the record

Verdicts: *agrees*, *partial* (true as worded, misleading or incomplete), *conflict*. Line numbers are in
`paper/3-wormhole-largeD/main.tex` at this checkout.

<!-- CLAIMS -->
| id | line | Paper III says | record | verdict |
|---|---|---|---|---|
| C01 | 56 | GGS I proved exactly one growing spherical mode | GGS09a: "H possesses exactly one bound state" by the nodal theorem; abstract: "precisely one unstable mode" | agrees |
| C02 | 58 | the throat collapses or expands "in what those papers call an inflationary region" [SH02, GGS09b] | SH02 uses "inflationary" (title, abstract, text). GGS09b's TeX has no "inflat", and says "exponential expansion" and "our simulations suggest that the wormhole expands forever" | conflict |
| C03 | 60 | TS13 found the same single unstable mode at D = 4 to 11, 20, 50, 100 | TS13 Table I: one negative ω² at exactly those n. TS13 and its follow-ups say "one negative mode" and "at least one", and give no proof that it is the only one | agrees |
| C04 | 61 | TS13 noted that the instability becomes faster as D grows | TS13 conclusion: "The time scale of instability becomes shorter as n becomes large." | agrees |
| C05 | 63 | no formula has been given | none in TS13, the two conference reports, ST2017, or the screened citers | agrees |
| C06 | 63 | a fit to their largest-D values gives about W²a² ≈ 2D − 8.6 | two-point fit through TS13 n = 50, 100 (check N1 below): slope 1.99874, intercept −8.59 | agrees |
| C07 | 64 | in large D "the gravitational field of a compact object is confined to a thin layer near its horizon" [EST13] | EST13 abstract: non-trivial dynamics "at length scales that are 1/D times smaller than the horizon radius". The paper is about black holes | partial |
| C08 | 66 | the layer here is the region near the throat, of width a/D | Paper III's own statement. EST13 and the review contain no wormhole or throat | agrees |
| C09 | 133 | the third integration reproduces TS13 to nine or more significant figures | literature.md (#202): agreement to 9.35 to 12.03 digits. Not recomputed here | agrees |
| C10 | 333 | SH02's fitted exponent is 0.60 (ghost) and 0.61 (normal) | SH02: E₀^{−0.60} and E₀^{−0.61} | agrees |
| C11 | 342 | "the comparison with the linear growth rate does not appear in Refs. [SH02, GGS09a]" | True for the lifetime law near threshold. GGS09a does give the linear time scale (0.846 at D = 4), and GGS09b compares run e-folding times (0.85, 0.836) with it | partial |
| C12 | 380 | the settled mass 0.2231 a "close to the value of" GGS09b; SH02's 0.30 a not reproduced | GGS09b: m_AH ≈ 0.22. SH02: M ∼ 0.30 a | agrees |
| C13 | 401 | −0.450 to −0.446 is the window fitted to evolutions in MGM2026 | MGM2026 TeX: "window μ ∈ [−0.450, −0.446]", adopted μ = −0.448 | agrees |
| C14 | 417 | no analytic expression or large-D analysis "in the literature we searched" | consistent with the record, which is wider than the list Paper III gives | partial |
<!-- /CLAIMS -->

**Conflicts reported (not fixed):**

- C02. Fix: say that SH02 calls the expansion inflationary, and that GGS II reports an exponential expansion.
- C07, C11 and C14 are wording. Suggested replacements are under "Proposed edits".
- No claim of Paper III's results (the expansion, its coefficients, the lifetime table) is touched by anything found.
- C03: nothing found shows more than one unstable mode at any n. The literature gives no proof of "exactly one" beyond
  D = 4 (GGS I). Paper III says "single" for TS13's computed values only, which the table supports.

### N1: the numbers in C06

TS13 Table I, as printed (ω², a = 1; W²a² = −ω²):

<!-- TS13 -->
| n | ω² |
|---|---|
| 20 | −31.5751101285105 |
| 50 | −91.3457759137153 |
| 100 | −191.283017729717 |
<!-- /TS13 -->

The line through n = 50 and 100 has slope 1.99874 and intercept −8.59 (the script recomputes both). Paper III's own
two-term form 2(D − 3) − 4 ln 2 has intercept −8.77.

## Proposed section for `notes/novelty/RESULTS.md` (not applied)

### Paper III: large-D growth rate of the ghost-wormhole instability (#27)

Search run 2026-12-17. Raw: `negative-mass-raw/I27-negative-mass-sprite3`. Full record: `paper3_prior27.md`.

**Queries.** 41 searches (24 INSPIRE, 8 arXiv API, 9 web in standard mode) and the citation trails below, listed with times and counts in
`paper3_prior27.md`. The wormhole and large-D searches: INSPIRE title or abstract with wormhole and (large D, large-D, large number of
dimensions) returned 0; with throat and large D, 4 (none a wormhole); arXiv API `abs:wormhole AND large D` returned 1
(a CFT paper), `ghost scalar, wormhole, instability, higher dimension` returned only TS13.

**Citation trails (INSPIRE `refersto:recid:`).**
- Torii–Shinkai 2013, recid 1253353: 65 citers.
- González–Guzmán–Sarbach I, recid 787230: 251; II, recid 787653: 163.
- Emparan–Suzuki–Tanabe 2013, recid 1221232: 242. Citers whose title or abstract contains wormhole or throat: 1 on INSPIRE
  (2610.04960, a semiclassical large-D collapse paper with a "throat"), and 1810.02798 (static solutions) on a local screen.
- No record cites both a wormhole-instability paper and EST13.

**Closest works.** In `paper3_prior27.md` with what each contains and lacks. In short:

| Work | Relation |
|---|---|
| Torii–Shinkai 2013 | The numerical growth rates Paper III expands. No formula, no large-n analysis |
| Shinkai–Torii 2015 (JPCS 600) | States the n → ∞ background limit R = r + a only |
| GGS I, II | 4D proof and time scale; the comparison of run e-folding times with it |
| Emparan–Suzuki–Tanabe 2013 | The large-D method; black-brane Ω(k) to NNLO. No wormhole |
| Clark–Pimentel 2025 | Closest large-D analogue: matched expansions and Lyapunov exponents of a critical solution; no ghost field |

**Verdict.** No large-D or analytic-in-D treatment of ghost-wormhole instability found in the searched lists. This is not
proof that none exists and not a novelty claim.

**Text of Paper III against this record:** 14 claims checked, 10 agree, 3 partial (C07, C11, C14), 1 conflict (C02).

## Proposed edits (not applied)

`notes/wormhole_largeD/README.md`, "Limits", replace the bullet "Prior work (searched only briefly, ...)":

```diff
-- **Prior work** (searched only briefly, three web searches). [TS13] give the numbers and say the time scale "becomes
-  shorter as n becomes large", but give no formula. No large-D analysis of these wormholes was found. This is not a
-  full literature check, and nothing here claims novelty.
+- **Prior work** (checked in #27, notes/novelty/paper3_prior27.md). [TS13] give the numbers and say the time scale
+  "becomes shorter as n becomes large", but give no formula. No large-D analysis of these wormholes was found in the
+  citers of [TS13], [GGS09a], [GGS09b] or [EST13], or in 41 searches. This is a search of those lists by title and
+  abstract, not proof that none exists, and nothing here claims novelty.
```

`paper/3-wormhole-largeD/main.tex`:

```diff
 lines 57-59:
-that, perturbed, the throat either collapses to a black hole or expands, in what those papers call an inflationary
-region~\cite{SH2002,GGS2009b}.
+that, perturbed, the throat either collapses to a black hole or expands, in what Shinkai and Hayward call an inflationary
+region~\cite{SH2002} and what González et al. find to be an exponential expansion~\cite{GGS2009b}.
```

```diff
 line 342:
-linear growth rate does not appear in Refs.~\cite{SH2002,GGS2009a}.
+linear growth rate, or a lifetime law of this form, does not appear in Refs.~\cite{SH2002,GGS2009a,GGS2009b}; Ref.~\cite{GGS2009b}
+compares the e-folding times of single runs with the linear value.
```

```diff
 line 417:
-We have not found an analytic expression for this growth rate, or a large-D analysis of these wormholes, in the
-literature we searched: Refs.~\cite{TS2013,ST2017,GGS2009a,GGS2009b,SH2002}, the recent evolution of
-Ref.~\cite{XCY2025}, and searches for large-D treatments of wormhole stability. This is not an exhaustive survey.
+We have not found an analytic expression for this growth rate, or a large-D analysis of these wormholes, in the
+papers that cite Refs.~\cite{TS2013,GGS2009a,GGS2009b,EST2013}, screened by title and abstract, or in searches
+for large-D treatments of wormhole stability. This is not an exhaustive survey.
```

Optional citations, for the coordinator to decide: Shinkai–Torii 2015 (J. Phys. Conf. Ser. 600, 012038), which states the
n → ∞ background limit; Clark–Pimentel (JHEP 11 (2025) 017) and Sadhu–Suneeta (PRD 93, 124002) as large-D growth-rate
precedents in other systems. Neither is needed for Paper III's claims.

## Limits of this check

- Citer lists were screened by title and abstract; full texts were read only for the works in the table.
- INSPIRE's abstract index was used for keyword queries; the earlier RESULTS.md note says it can be incomplete.
  The arXiv API answered the same queries and found no further record (eight queries).
- Google Scholar was not used. The web searches (standard mode, US-only) are a stand-in.
- Torii–Shinkai's journal text was not read (publisher 403 in #202); Table I is from arXiv v1.
- MGM2026 and Gundlach–Martín-García (C13 and the D = 4 value near line 401) were checked for the quoted window only.
  The μ = −0.3651 at D = 4 was not rechecked against GMG1996 here.
- No citer in the lists was contacted, and no external site was acted on.
