# Type I and type II critical exponents across the dimension D: literature search (#44)

Plan written 2026-12-17 on rpi5, before the first query. Raw folder: `negative-mass-raw/I44-rpi5` (queries, INSPIRE JSON,
source hashes). Status of this file: **plan only**. The answers, the closest works and the checker come in later commits.

Nothing here claims novelty. The note records what the searches found and did not find, in the lists searched.

## The three questions

- **A.** Has any work compared a type I critical exponent (a static or periodic critical solution, lifetime
  T = −ln|p − p*|/λ + const) with a type II one (a self-similar critical solution, mass or size ∝ (p − p*)^γ) across the
  spacetime dimension D, in one matter model or across models?
- **B.** Is there a model in which the type of the threshold changes with D?
- **C.** In particular, has anyone set a wormhole (ghost-field) threshold's rate beside Choptuik's γ(D)?

Why it matters is narrower than the issue's first line. The graph it served (#43, on hold) compares γ(D) with 1/(W a),
and that crossing depends on the unit chosen for the wormhole, so it is not physical (#43, and #45's comment). This note
records what the literature says and draws no conclusion from the crossing.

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

## Planned queries

Every row gets a date and a hit count when it runs. INSPIRE's count is `hits.total`; the arXiv API's is `totalResults`; a
web search's is the number of results returned. One request at a time: INSPIRE at most one per second (the helper waits 3 s),
the arXiv API at most one per three seconds (6 s), a generic User-Agent. `refersto:recid:` is used for citers, as in #27.
The status column is `planned` for a row in the commit that holds this plan, and `added` for any row added later, with its
reason in the raw folder's README. A query that fails on syntax is kept with its count and redone as an `added` row.

<!-- QUERIES -->
| id | date | source | query | hits | status |
|---|---|---|---|---|---|
| Q01 | planned | INSPIRE | `t "Choptuik scaling in six dimensions"` | - | planned |
| Q02 | planned | INSPIRE | `t "Scalar field collapse in any dimension"` | - | planned |
| Q03 | planned | INSPIRE | `arxiv:hep-th/0502034` | - | planned |
| Q04 | planned | INSPIRE | `arxiv:gr-qc/0507088` | - | planned |
| Q05 | planned | INSPIRE | `arxiv:1807.10283` | - | planned |
| Q06 | planned | INSPIRE | `arxiv:1108.0078` | - | planned |
| Q07 | planned | INSPIRE | `arxiv:0804.1464` | - | planned |
| Q08 | planned | INSPIRE | `arxiv:0711.4620` | - | planned |
| Q09 | planned | INSPIRE | `arxiv:2507.07636` | - | planned |
| Q10 | planned | INSPIRE | `arxiv:gr-qc/9709014` | - | planned |
| Q11 | planned | INSPIRE | `arxiv:gr-qc/9603051` | - | planned |
| Q12 | planned | INSPIRE | `arxiv:math-ph/0105016` | - | planned |
| Q13 | planned | INSPIRE | `arxiv:2610.13206` | - | planned |
| Q14 | planned | INSPIRE | `refersto:recid:<Garfinkle–Cutler–Duncan, from Q01>` | - | planned |
| Q15 | planned | INSPIRE | `refersto:recid:<Birukou et al., from Q02>` | - | planned |
| Q16 | planned | INSPIRE | `refersto:recid:<Sorkin–Oren, from Q03>` | - | planned |
| Q17 | planned | INSPIRE | `refersto:recid:<Bland et al., from Q04>` | - | planned |
| Q18 | planned | INSPIRE | `refersto:recid:<Rozali–Way, from Q05>` | - | planned |
| Q19 | planned | INSPIRE | `refersto:recid:<Álvarez-Gaumé–Hatefi, from Q06>` | - | planned |
| Q20 | planned | INSPIRE | `refersto:recid:<Gundlach–Martín-García review, from Q08>` | - | planned |
| Q21 | planned | INSPIRE | `refersto:recid:<Gundlach–Hilditch–Martín-García, from Q09>` | - | planned |
| Q22 | planned | INSPIRE | `refersto:recid:<Brady–Chambers–Gonçalves, from Q10>` | - | planned |
| Q23 | planned | INSPIRE | `refersto:recid:<Choptuik–Chmaj–Bizoń, from Q11>` | - | planned |
| Q24 | planned | INSPIRE | `refersto:recid:<Shirokov–Nachevsky, from Q13>` | - | planned |
| Q25 | planned | INSPIRE | `(abstracts.value:"type I" or abstracts.value:"type-I") and (abstracts.value:"type II" or abstracts.value:"type-II") and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior") and (abstracts.value:"dimension*")` | - | planned |
| Q26 | planned | INSPIRE | `(abstracts.value:"type I" or abstracts.value:"type-I") and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior") and (abstracts.value:"higher dimension*" or abstracts.value:"higher-dimension*" or abstracts.value:"arbitrary dimension*" or abstracts.value:"D dimensions")` | - | planned |
| Q27 | planned | INSPIRE | `t "critical collapse" and (t dimension* or t "dimensional")` | - | planned |
| Q28 | planned | INSPIRE | `abstracts.value:"mass gap" and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena") and abstracts.value:"dimension*"` | - | planned |
| Q29 | planned | INSPIRE | `(t "boson star*" or t "soliton star*" or t oscillaton* or t "Proca star*") and abstracts.value:"critical" and (abstracts.value:"higher dimension*" or t dimension*)` | - | planned |
| Q30 | planned | INSPIRE | `abstracts.value:"Yang-Mills" and abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"higher dimension*" or abstracts.value:"dimension*" or t dimension*)` | - | planned |
| Q31 | planned | INSPIRE | `abstracts.value:"Gauss-Bonnet" and abstracts.value:"critical" and abstracts.value:collapse` | - | planned |
| Q32 | planned | INSPIRE | `abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"dimension dependence" or abstracts.value:"dependence on the dimension" or abstracts.value:"depends on the dimension" or abstracts.value:"critical dimension")` | - | planned |
| Q33 | planned | INSPIRE | `(t wormhole* or abstracts.value:wormhole*) and (abstracts.value:"critical collapse" or abstracts.value:"critical phenomena" or abstracts.value:"critical behavior" or abstracts.value:"Choptuik" or abstracts.value:"type I")` | - | planned |
| Q34 | planned | INSPIRE | `(abstracts.value:phantom or abstracts.value:ghost) and (abstracts.value:"critical collapse" or abstracts.value:Choptuik) and abstracts.value:"dimension*"` | - | planned |
| Q35 | planned | INSPIRE | `abstracts.value:"lifetime" and abstracts.value:"critical" and abstracts.value:"unstable mode" and abstracts.value:"dimension*" and abstracts.value:"collapse"` | - | planned |
| Q36 | planned | INSPIRE | `(abstracts.value:"massive scalar" or abstracts.value:Proca or abstracts.value:"complex scalar") and abstracts.value:"critical" and abstracts.value:collapse and (abstracts.value:"higher dimension*" or t dimension*)` | - | planned |
| Q37 | planned | INSPIRE | `ft "type I" and ft "type II" and ft "critical collapse" and ft "spacetime dimension"` | - | planned |
| Q38 | planned | arXiv API | `abs:"critical collapse" AND abs:"type I" AND abs:dimension` | - | planned |
| Q39 | planned | arXiv API | `abs:critical AND abs:"type I" AND (abs:"higher dimension" OR abs:"higher-dimensional")` | - | planned |
| Q40 | planned | arXiv API | `abs:Choptuik AND abs:dimension AND abs:wormhole` | - | planned |
| Q41 | planned | arXiv API | `abs:critical AND abs:collapse AND abs:"mass gap" AND abs:dimension` | - | planned |
| Q42 | planned | arXiv API | `abs:"boson star" AND abs:critical AND abs:"higher dimension"` | - | planned |
| Q43 | planned | arXiv API | `abs:"Einstein-Yang-Mills" AND abs:critical AND abs:dimension` | - | planned |
| Q44 | planned | arXiv API | `abs:critical AND abs:"type II" AND abs:"type I" AND abs:"spacetime dimension"` | - | planned |
| Q45 | planned | arXiv API | `abs:threshold AND abs:"black hole" AND abs:wormhole AND abs:critical AND abs:scalar` | - | planned |
| Q46 | planned | web (standard) | `type I and type II critical collapse dependence on spacetime dimension` | - | planned |
| Q47 | planned | web (standard) | `type I critical collapse higher dimensions boson star soliton star threshold lifetime scaling` | - | planned |
| Q48 | planned | web (standard) | `critical collapse threshold changes from type I to type II with dimension` | - | planned |
| Q49 | planned | web (standard) | `ghost scalar wormhole critical exponent compared with Choptuik exponent dimension` | - | planned |
| Q50 | planned | web (standard) | `type I critical collapse Einstein-Gauss-Bonnet higher dimensions` | - | planned |
| Q51 | planned | web (standard) | `Bartnik-McKinnon higher dimensions critical collapse type I Einstein-Yang-Mills` | - | planned |
| Q52 | planned | web (standard) | `growth rate of the unstable mode versus dimension critical collapse Lyapunov exponent soliton` | - | planned |
| Q53 | planned | web (standard) | `mass gap critical collapse dimension dependence type I` | - | planned |
<!-- /QUERIES -->

Web searches are made in standard mode. Extended mode is used only for a query whose standard answer is thin or
off-target, and the row says so.

## Citation trails

Trails run on `refersto:recid:` (Q14 to Q24 above, and #27's stored lists). Each list is stored whole in the raw folder, and
screened locally by `screen44.py` on title and abstract for: "type I", "type-I", "soliton", "boson star", "wormhole",
"mass gap", "lifetime", "unstable mode", "Gauss-Bonnet", and a dimension keyword (higher dimension, D dimensions, arbitrary
dimension, "D = 5", "five dimensions", and so on). A record that hits a type I keyword and a dimension keyword is opened.
Planned trails:

| trail | seed | list from |
|---|---|---|
| GCD99 | Garfinkle–Cutler–Duncan | Q14 |
| BHKVO02 | Birukou et al. | Q15 |
| SO05 | Sorkin–Oren | Q16 |
| BPBKH05 | Bland et al. | Q17 |
| RW18 | Rozali–Way | Q18 |
| AGH12 | Álvarez-Gaumé–Hatefi | Q19 |
| LRR07 | Gundlach–Martín-García | Q20 |
| GHMG25 | Gundlach–Hilditch–Martín-García | Q21 |
| BCG97 | Brady–Chambers–Gonçalves | Q22 |
| CCB96 | Choptuik–Chmaj–Bizoń | Q23 |
| SN26 | Shirokov–Nachevsky | Q24 |
| TS13, GGS09a, GGS09b | Torii–Shinkai, González–Guzmán–Sarbach I and II | #27 raw, `inspire/citers_*.json` (read only) |

## Reading plan

1. The Living Reviews text (arXiv:0711.4620) and the 2025 review (arXiv:2507.07636): the type I and type II sections, and
   every sentence with "dimension". Any statement on the dimension dependence of either type, or of the existence of type I.
2. The type II across-D papers (GCD99, Birukou et al., Sorkin–Oren, Bland et al.): whether they say anything on type I.
3. Torii–Shinkai 2013, Shinkai–Torii 2017 and Shirokov–Nachevsky 2026: whether they set a rate beside a Choptuik exponent.
4. Brady–Chambers–Gonçalves and Choptuik–Chmaj–Bizoń: the type I and type II statements, and any D ≠ 4.
5. Every record the screens open.

Searches in the sources are by `grep` over the TeX (the commands and match counts go to the raw folder's
`source_greps.txt`). Text addressed to an AI agent in any page read is quoted in the record and not acted on.

## Answers

To be written after the searches.

## Limits

To be written after the searches.
