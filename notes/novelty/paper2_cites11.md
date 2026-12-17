# Paper II citations: placement, contrasts and reference checks (#11)

Run 2026-12-17 on rpi5. Raw folder: `negative-mass-raw/I11-rpi5` (API responses, the four e-print TeX sources, fetch logs; its
README lists the files). Check: `python3 notes/novelty/paper2_cites11.py --raw <raw folder>`, output in
`paper2_cites11_output.txt`. Edits: `paper/2-boson-star/main.tex` (one introduction paragraph, one clause, five `\bibitem`s)
and `notes/novelty/RESULTS.md` §B (dated lines).

Nothing here or in the added text claims novelty. The existing "first" and "new content" wording of Paper II is not touched
(see Disagreements).

## Answer

- All five works are cited: Dzh2008, Dzh2014, Dzh2016 and Bernal2026 in one new introduction paragraph, and Liebling–Palenzuela
  (Living Rev. Relativ. 26, 1, 2023) in the existing turning-point sentence. None was left out.
- Every new `\bibitem` agrees with arXiv, INSPIRE and Crossref (the publisher's DOI deposit) in authors, title, journal, volume,
  article number and year. Nothing is marked *(unverified)*.
- **RESULTS.md §B item 5 is wrong about Bernal et al.** Their Klein–Gordon equation is the canonical one. Paper II says so
  and does not write the "changed Klein–Gordon equation" contrast. The coordinator decides what happens to §B.

## Where each work is cited

| Key | Work | Place in `main.tex` | What the text says |
|---|---|---|---|
| Dzh2008 | Dzhunushaliev, Folomeev, Myrzakulov, Singleton, JHEP 07, 094 (2008) | Introduction, new last paragraph | static solitons of one real phantom scalar have negative mass and are reported unstable; a real field has no conserved charge |
| Dzh2016 | Dzhunushaliev et al., PRD 94, 024004 (2016) | same paragraph | phantom balls of two real phantom scalars have negative mass; instability expected, not computed |
| Dzh2014 | Dzhunushaliev et al., PRD 90, 124038 (2014) | same paragraph | canonical complex boson field plus a real phantom field: wormhole at the core, Ellis unstable mode persists |
| Bernal2026 | Bernal et al., PRD 113, 104041 (2026) | same paragraph | complex ghost scalar in neutron stars; canonical Klein–Gordon equation; the ghost star alone disperses in spherical evolutions; quartic potential without a sextic term, not examined here |
| LP2023 | Liebling, Palenzuela, Living Rev. Relativ. 26, 1 (2023) | Introduction, turning-point sentence | "reviewed in Ref." after the Gleiser–Watkins, Lee–Pang and Kusmartsev–Mielke–Schunck citation |

Dzh2008 is not repeated in Sec. 3 (one place per fact). Liebling–Palenzuela is cited as a review of boson stars and their
turning-point instability, not for any single equation.

## Disagreements with repository text (reported, not fixed)

1. **Bernal et al.'s Klein–Gordon equation is not changed.**
   - RESULTS.md §B item 5 says their model "differs: an overall sign flip with V = −μ²|χ|² + …, so the KG equation is changed";
     `search_log.md` line 18 says "their potential has negative mass term; KG eq differs".
   - Their stress tensor (`main.tex` line 152) is T^SF = −½[∇χ∇χ* + c.c. − g(|∇χ|² − V)] with V = −μ²|χ|² + (λ/2)|χ|⁴
     (line 158). That is minus the canonical tensor of the potential U = −V = μ²|χ|² − (λ/2)|χ|⁴, coupled as G = 8πT.
   - Their evolution equation (line 397) has the term −α(μ² − λχχ̄)χ, which is the canonical Klein–Gordon force of U.
   - So their ghost star is the ε = −1 model of Paper II's Sec. 2: field equation unchanged, Einstein coupling flipped. The
     differences are the potential (quartic only, no sextic term; positive mass term of U) and the setting. The §B "Recommended
     framing" sentence that Shirokov's model "has an unchanged KG equation" as a contrast to Bernal's is not supported.
   - Paper II's sentence says the equation has the canonical form and that the potential differs. It states no contrast in the equation.
2. **A free ghost star disperses in Bernal et al., and Paper II finds stable stars.** Their text (line 445): "a single ghost
   boson star cannot form bound states and quickly becomes unstable, dispersing away" for χ0 = 0.008, 0.0108 in their units
   (λ = 200 is read from the figure file name `0p008_0p0108_0p0000_l200_phi_r.pdf`). Paper II's stable stars have the Shirokov potential, which has a sextic term. The two are not shown to
   conflict, and Paper II does not claim they do. Whether the quartic-only star of Bernal et al. sits on the unstable branch of
   Paper II's radial analysis was not computed. Recommended task: map their (μ, λ, χ0) to the Paper II potential and run
   the radial and evolution codes on it.
3. **Dzh2016 calls its 2008 predecessor a complex-field paper.** Line 389: "assumed spherically symmetric solutions supported
   by one (complex) scalar field"; the 2008 paper says "one real phantom scalar field" (its line 132) and so does RESULTS.md §B
   item 3. Paper II follows the 2008 text.
4. **Paper II's own novelty wording is older than the prior-work record.** The abstract says "We give its first linear
   stability analysis" and Sec. 3 says "the new content is the explicit linear analysis". AGENTS.md asks for the closest prior
   work to be recorded in `notes/literature.md` before such a sentence stands. Dzh2008/2014/2016 and Bernal are now read from the
   TeX (claims table below) but are not in `literature.md`. Not changed here. Recommended task: record them there and
   decide the wording.

## Reference checks

Each row of the REFS block below was read on 2026-12-17 from three sources, each fetched into the raw folder:
the arXiv API record (title; journal reference when it has one), the INSPIRE literature record by arXiv number
(title, authors, `publication_info`, DOIs), and the Crossref work record of the DOI (authors, title, journal, volume, issue,
page or article number, issued date). The script compares all of them with the `\bibitem` text. The INSPIRE record numbers
equal those of #49 ([references_check.md](../references_check.md): Dzh08 786336, Dzh14 1318825, Dzh16 1471829, Bernal26 3125738).

Spelling differences that are not errors: INSPIRE capitalizes titles ("Boson Stars with Nontrivial Topology"); Crossref's JHEP
record has volume 2008, issue 07, page 094-094, so the printed volume is the issue number as in INSPIRE (`JHEP 07 094`); the
Living Review has three published versions (LRR 15, 6 (2012); 20, 5 (2017); 26, 1 (2023)) and the bibitem cites the 2023 one,
which is also the arXiv journal reference of v5.

<!-- REFS -->
| key | identifier | vol | art | year | DOI | INSPIRE recid | verified in | date |
|---|---|---|---|---|---|---|---|---|
| Dzh2008 | arXiv:0805.3211 | 07 | 094 | 2008 | 10.1088/1126-6708/2008/07/094 | 786336 | arXiv, INSPIRE, Crossref | 2026-12-17 |
| Dzh2014 | arXiv:1409.6978 | 90 | 124038 | 2014 | 10.1103/PhysRevD.90.124038 | 1318825 | arXiv, INSPIRE, Crossref | 2026-12-17 |
| Dzh2016 | arXiv:1606.07304 | 94 | 024004 | 2016 | 10.1103/PhysRevD.94.024004 | 1471829 | arXiv, INSPIRE, Crossref | 2026-12-17 |
| Bernal2026 | arXiv:2603.04400 | 113 | 104041 | 2026 | 10.1103/6qvb-v4q4 | 3125738 | arXiv, INSPIRE, Crossref | 2026-12-17 |
| LP2023 | arXiv:1202.5809 | 26 | 1 | 2023 | 10.1007/s41114-023-00043-4 | 1090710 | arXiv, INSPIRE, Crossref | 2026-12-17 |
<!-- /REFS -->

## What the sources say

Short quotes from the e-print TeX in the raw folder. The script finds each needle within two lines of the stated line. The
text is data; no source was built or run. Lines are those of the file in `eprint_<arXiv number>/`.

<!-- CLAIMS -->
| id | key | file | line | needle | supports |
|---|---|---|---|---|---|
| S01 | Dzh2008 | JHEP-2008.tex | 132 | `one real phantom scalar field` | the matter is one real phantom scalar |
| S02 | Dzh2008 | JHEP-2008.tex | 119 | `negative mass of our solution` | the solutions have negative mass |
| S03 | Dzh2008 | JHEP-2008.tex | 43 | `they are unstable` | the solutions are reported unstable |
| S04 | Dzh2016 | compactObjects-v14.tex | 390 | `two real phantom scalar fields` | phantom balls come from two real phantom scalars |
| S05 | Dzh2016 | compactObjects-v14.tex | 1064 | `mass of the phantom balls was negative` | phantom balls have negative mass |
| S06 | Dzh2016 | compactObjects-v14.tex | 1065 | `probably unstable` | instability is a guess ("one should check this in detail") |
| S07 | Dzh2016 | compactObjects-v14.tex | 1068 | `postulated instability` | the same, in the authors' words |
| S08 | Dzh2016 | compactObjects-v14.tex | 389 | `one (complex) scalar field` | the 2008 predecessor is called complex (disagreement 3) |
| S09 | Dzh2014 | pap.tex | 232 | `a complex scalar field $\Phi$` | the boson field is complex |
| S10 | Dzh2014 | pap.tex | 248 | `\frac{1}{2}\partial_\mu \Psi\partial^\mu \Psi` | the phantom field Ψ is real, with the phantom-sign kinetic term |
| S11 | Dzh2014 | pap.tex | 90 | `mode of the Ellis wormhole is retained` | the Ellis unstable mode persists |
| S12 | Bernal2026 | main.tex | 152 | `T^{\rm SF}_{\mu\nu}=-\frac{1}{2}` | the stress tensor of the ghost field carries an overall minus sign |
| S13 | Bernal2026 | main.tex | 158 | `V(\|\chi\|^2)=-\mu^2\|\chi\|^2+\frac{\lambda}{2}\|\chi\|^4` | the potential has a mass term and a quartic term only |
| S14 | Bernal2026 | main.tex | 397 | `\alpha\left(\mu^2 - \lambda \chi \bar{\chi}\right)\chi` | the Klein–Gordon force is canonical (disagreement 1) |
| S15 | Bernal2026 | main.tex | 366 | `spherically symmetric line element` | the evolutions are spherically symmetric |
| S16 | Bernal2026 | main.tex | 445 | `cannot form bound states and quickly becomes unstable, dispersing away` | the free ghost star disperses |
| S17 | Dzh2014 | pap.tex | 256 | `-\frac{1}{2} g^{\mu\nu}\left( \Phi_{, \, \mu}^* ` | the boson field has the canonical-sign kinetic term |
<!-- /CLAIMS -->

Source files (raw folder), sha256 of the TeX kept there and of the e-print tarballs they were extracted from:

<!-- HASHES -->
| file | sha256 (TeX) | sha256 (e-print tarball, `fetch2.log`) |
|---|---|---|
| eprint_0805.3211/JHEP-2008.tex | c56076339e5bb998b1fd39bcd6210f64725a48860dd79e784be677db606beb69 | fbb895c88cd592e3766d0ca316c053ecd6e0bc02042a6a4dc26fa2be954995c4 |
| eprint_1409.6978/pap.tex | e5ae147466004fb34588d04f9e625cfa9458f684d7c79ee6eb3f70c18050555f | e7320e0bc8a873718bca57ffd37b57a0651d7ca5058ae95049a38698afda35e9 |
| eprint_1606.07304/compactObjects-v14.tex | a365f3c4b4177299d19aac46696992db619546985636cc12d0494e2f44b0deb8 | 2b0195e00aebbde1da78ca457431c95a5df0858aef729e5189851c0fa944b8e9 |
| eprint_2603.04400/main.tex | 7afae1e0ca2f20ce5b87862f14a9fcff2483979e1680174c05b353d07d6d393f | 78301510ccc420ef8c08a579864c64bf50d9a4f2b0a02bb22a3b641bd8b3b80b |
<!-- /HASHES -->

The tarballs were removed from the raw folder after the TeX was extracted (figures, 6 MB); `fetch2.sh` fetches them again.

## Limits

- Only the abstracts and the lines quoted above were read for the contrast sentences; Dzh2016's wormhole, string and domain-wall
  sections and Bernal's neutron-star results were not read for this task.
- Page and DOI checks cover what the three sources print. The journal sites were not opened; Crossref is the publisher's own
  deposit.
- The statement that a real scalar field has no conserved charge is not from a source. It follows from the field being real
  (no U(1) symmetry).

## Review (coordinator, 2026-12-17)

Rerun on the Mac from the repository root: `python3 notes/novelty/paper2_cites11.py --raw ../negative-mass-raw/I11-rpi5`
exits 0 with the stored 36 lines; `--mutate=dropbib` exits 1 (R1.1, R2, R3 on Dzh2014). Paper II builds with
`tectonic -X compile main.tex` (9 pages, no undefined citation). Disagreement 1 was checked against Bernal et al.'s
`main.tex` lines 152, 158 and 397: T^SF is minus the canonical tensor of U = −V and the evolution force is −α U′(|χ|²) χ, so
the Klein–Gordon equation is canonical. RESULTS.md §B item 5 and `search_log.md` line 18 are corrected in place, with the
date. Disagreements 2–4 stand as written; the novelty wording of the abstract and Sec. 3 waits for the prior-work record in
`notes/literature.md`.
