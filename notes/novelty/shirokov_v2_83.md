# Shirokov–Nachevsky v1 against v2: the quotes and numbers used here (#83)

Run 2026-12-17 on sprite4 for [#83](https://github.com/nmoinvaz/negative-mass/issues/83). Depends on #49
([references_check.md](../references_check.md)). Raw data: `negative-mass-raw/I83-negative-mass-sprite4/`
(sha256 of the downloaded files). Check: `shirokov_v2_83.py`, output in `shirokov_v2_83_output.txt`.

## Answer

Papers I–II, `RESULTS.md` and `references_check.md` hold 47 lines that name Shirokov, Nachevsky or 2608.24577. The table
below lists 37 rows on them. Verdicts:

| Verdict | Rows |
|---|---|
| stands | A1, A2, A4, A5, A7, A9, A15, B1, B2, B4, B5, B7, B8, B9, B10, B11, B12, B13, B15, C1, C2, C4, C5, C6 |
| changed in v2 | A8, A14, B3, B14, C3 |
| removed in v2 | B6 |
| not in either version | A11, A12, A13 |
| wording differs from the paper | A3, A6, A10 |
| no number or source to check | B16 |

Five items need action. Nothing in the papers or `RESULTS.md` was edited; proposed text is below.

1. **The 1.08 ratio is v1 only (B3).** v1 gives a = 1.549×10⁻⁴ at d₀ = 10, which is a·d²/M̄ = 1.08. v2 gives
   a·d₀²/M̄ = 1.01 ± 0.01 at N = 256 (a = 1.45×10⁻⁴). The application of the 1PN result in `RESULTS.md` C2 ("1PN cannot
   produce a·d²/M̄ ≈ 1.08") has nothing to explain in v2.
2. **The slow drift of the lone star is v1 only (A14, B6).** v1: peak decays 0.632 % per 100 time units, −5.4 % at
   t = 1000. v2: peak +0.11 %, matter −2.3 %, "no sign of instability over the evolved time". Paper II l.152 cites
   "the slow drifts" without saying which version.
3. **The mass ladder flip moved (B14).** 0.995 ± 0.03 in v1 becomes 0.99 ± 0.02 in v2. The flip near equal mass stands.
4. **The enclosed-mass definition is not in either version (A11–A13).** "Mass enclosed where φ falls to 5 % of its
   central value" comes from the author's code (`phase2/mass_check/RESULTS.md`). Both versions call M an ADM mass. v2
   independently gives the junction radius r ≈ 5.2 and a tail of 1.9 % of the ADM mass, which matches our offset
   (1.9–2.0 % for the two campaign stars). The range 1.5–2.3 % is from the author's family table, not from either text.
5. **The sign of the change of d disagrees with the 1PN prediction in both versions (B3).** 1PN with E_tot > 0 gives
   −0.0155 over t ≤ 200. v1 reports +0.013 and v2 +0.005 (cores) and +0.015 (proper distance). Reported, not changed.

Two smaller discrepancies in our own text: Paper II l.53 says the stability of the phantom star "has not been
examined", but both versions evolve it alone to t = 1000 (A3); Paper II calls the star dilute with M/R ∼ 10⁻³ at l.260
and 3×10⁻³ at l.85, and both versions give 3×10⁻³ (A10).

## Sources

- arXiv abstract pages of v1 and v2 (fetched 2026-12-17): v1 submitted 25 Aug 2026 14:04 UTC, v2 26 Oct 2026 10:34 UTC,
  v2 is the latest version. The v2 comments field reads "v2: fourth-order time integration and corrected initial data,
  all simulations rerun, resolution study added, second author added; the qualitative results are unchanged".
- The PDFs and the arXiv HTML pages of both versions. Locations are the section numbers of the HTML pages. The script
  reads each number in the PDF text and in the HTML text (math in the PDF is split by fonts, so only numbers and short
  phrases are searched there). Both texts agree on every needle.
- INSPIRE API (2026-12-17): record 3195733, 1 citation, 0 without self-citations, the citer is 2610.13206.
- sha256 of the six files are in `shirokov_v2_83.py` and in the raw folder. The papers were read as data. They contain
  no text addressed to an automated reader. The footers of the HTML pages are arXiv's own boilerplate for human readers
  ("Instructions for reporting errors"), and nothing was done on them. No one was contacted.

Line references: `P1` is `paper/1-thresholds/main.tex`, `P2` is `paper/2-boson-star/main.tex`, `R` is
`notes/novelty/RESULTS.md`, `C` is `notes/references_check.md`. Status words as in AGENTS.md: a verdict "stands" means the
quoted number or wording is found in v2 as quoted.

## Table

<!-- table:begin -->
| ID | Quoted here | Claim | v1 location | v2 location | Verdict |
|---|---|---|---|---|---|
| A1 | P1:56, P2:52-53 | Full 3+1 evolutions of a canonical boson star paired with a phantom boson star of negative ADM mass; the pair self-accelerates | Abstract, §I, §II | Abstract, §I, §II | stands |
| A2 | P1:72 | A scalar-field star is a regular negative-mass configuration | §III.1 (ψ < 1, α > 1 in the core, negative ADM mass) | §III.1, same text | stands |
| A3 | P2:53 | "Whether the phantom star is itself stable has not been examined" | §V.5, §VIII(5): the lone phantom evolved to t = 1000, "not asymptotic stability" | §V.7: lone star to t = 1000, "no sign of instability over the evolved time" | wording differs: both versions test the nonlinear stability of the lone star over the evolved time. Linear stability is what neither tests. Not changed |
| A4 | P2:71-76 | Model: V(s) = ½s − ¼λs² + ⅙μs³, λ = 10240, λ²/μ = 4.8; field equation □Φ = 2V′Φ | Eq. (1), (3), §III.1 (λ = 10240, μ ≃ 2.18×10⁷, λ²/μ = 4.8) | Eq. (1), (3), Table 1 | stands |
| A5 | P2:77 | For ε = −1 the field equation is unchanged and the star gravitates with negative ADM mass | Abstract, Eq. (2)–(3) | Abstract, Eq. (3)–(4) | stands |
| A6 | P2:78-79 | "the scalar has a single mass parameter that is inertial, passive and active at once, and is negative for ε = −1" | Abstract, §II: "inertial and passive masses positive, active mass negative" | Abstract, §II: "positive inertial and passive masses but negative active and ADM masses" | wording differs from the paper's. Paper II follows `phase3/RESULTS.md` l.52 and l.220 (the paper's "positive inertial and passive" describes the unchanged field equation, not the effective point mass). Not changed |
| A7 | P1:289, P2:84-85, P2:124-125, P2:260 | "The star of Ref." is the phantom star at ω = 0.7603 (the canonical star is ω = 0.750). P2:125 quotes our own 0.3 | §III.1: canonical ω = 0.750, phantom ω = 0.7603 | §III.1, Table 1: same | stands |
| A8 | P2:85 | Our M = −0.014580 against the paper's masses | §III.1, Fig. 2: M = +0.014350 and −0.014295 ("ADM masses") | Table 1: M₊ = +0.014350, M₋ = −0.014293 | changed in the last digit, −0.014295 to −0.014293. Our M = −0.014580 stands as ours. The offset to ours is 1.95 % (v1) and 1.97 % (v2) |
| A9 | P2:85 | Our rms radius 4.40 | §III.1: canonical 4.34. §V.5: lone phantom 4.41 at the start of the t = 1000 run | §III.1, Table 1: 4.34 for the positive-mass star. No value for the phantom star | stands, ours 4.40 against 4.41. v2 gives no phantom value |
| A10 | P2:85, P2:260 | M/R ≈ 3×10⁻³ at l.85. "dilute (M/R ∼ 10⁻³)" at l.260 | §III.1: "compactness M/R ∼ 3×10⁻³" | §III.1 and §VIII: compactness 3×10⁻³ | l.85 stands. l.260 is 3 times smaller than l.85 and than both versions, so the two lines of Paper II disagree. Not changed |
| A11 | P2:86-88 | The paper's masses are "the mass enclosed where φ falls to 5 % of its central value". P2:86 also quotes Paper I's threshold 0.439, which is ours | Not stated. §III.1 and Fig. 2 call the masses "ADM masses". The rule is in the author's code (`phase2/mass_check/RESULTS.md`) | §III.1: the tabulated solution joins an analytic exterior outside r ≈ 5.2, and "the field's tail beyond the junction, which carries 1.9 % of the ADM mass, is restored by the constraint solve". Table 1 still says "ADM masses" | not in either version. v2 supports the radius and the 1.9 % independently (r(φ = 5 % φ_c) ≈ 5.2 in our code) |
| A12 | P2:88, P2:276-277 | The offset is "1.5–2.3 % smaller" and "the 2 % mass offset" | Not in the text. The range is from the author's family table (`phase2/mass_check/RESULTS.md`): 2.3 % (canonical, ω = 0.80) and 1.5 % (phantom, ω = 0.70) | §III.1: tail 1.9 % of the ADM mass | the two campaign stars stand, 1.89 % (canonical) and 1.95 % (phantom, v1) and 1.97 % (v2). The range 1.5–2.3 % is not in either text |
| A13 | P2:88, P2:276 | "the field profiles agree to 10⁻⁵" | Not a quote. The comparison is with the profile tables of the author's repository, 1.4×10⁻⁵ (`phase2/mass_check/RESULTS.md`). The paper's "∼10⁻⁵" is the tolerance on ω/α∞ | §III.1, same tolerance | not in either version. No claim about the text |
| A14 | P2:151-153 | "The slow drifts reported for a lone phantom star in 3+1". P2:151 quotes our 5 % perturbation relaxing in about 150 time units | §V.5: peak decays 0.632 % per 100 time units from t ≈ 200 (windows 0.604, 0.648, 0.608), −5.4 % at t = 1000, rms radius 4.41 to 4.83. §VII: field content +20.0 % and +20.9 % (the two lone stars) by t = 200 | §V.7, Table 3: isolated star to t = 1000 at N = 192: peak +0.11 %, matter −2.3 %, core moves 0.12 toward the centre. §VII.4: pair stars lose 2.6 % of their matter by t = 200 at N = 128 | changed. The drift is gone in v2, which attributes the losses to truncation error. Paper II should say "of v1" |
| A15 | P1:319-320, P2:304-305 | Bibliography entry: N. M. Shirokov and I. Nachevsky, title, arXiv:2608.24577 | One author, Nikita M. Shirokov | Two authors, Nikita M. Shirokov and Ilya Nachevsky. Title "positive-negative" | stands (corrected in #49) |
| B1 | R:13 | INSPIRE: Shirokov 2608.24577, recid 3195733, 1 citer | Not an arXiv text | INSPIRE 2026-12-17: recid 3195733, 1 citation (0 without self-citations), the citer is 2610.13206 | stands |
| B2 | R:28 | Shirokov gives "only nonlinear evolution of one star" | No linear analysis (no eigenvalue or mode text) | Same | stands. v2 adds three resolutions and a t = 1000 run of the same star |
| B3 | R:30, R:180 | C2 application to Shirokov: "E_tot > 0 implies contraction, and 1PN cannot produce a·d²/M̄ ≈ 1.08". R:30 also quotes Havas–Goldberg's Phys. Rev. 128, 398, which is not Shirokov's | §V.1: a = 1.549×10⁻⁴. §V.2: "(1.55 ± 0.01)×10⁻⁴ lands 8 % above M̄/d²", M̄ = 0.014322, so 1.08. Change of d at t = 200: +0.013 (cores), +0.024 (proper) | §V.3: "a d₀²/M̄ = 1.01 ± 0.01" at N = 256, a = 1.45×10⁻⁴ (Table 3), so 1.0124. Change of d: +0.05 % (cores), +0.15 % (proper) | changed. The 1.08 is v1 only, the excess is 1 % in v2. The 1PN prediction (−0.0155 for the v2 masses, E_tot = 7.75×10⁻⁵) has the opposite sign to both versions, +0.005 and +0.015 in v2. Reported, not changed |
| B4 | R:112-113 | Shirokov "constructs the ε = −1 star and claims it is 'the first asymptotically flat body of negative ADM mass evolved in numerical relativity'" | Abstract: "the first asymptotically flat body of negative ADM mass evolved in numerical relativity" | Abstract: "they are the first asymptotically flat bodies of negative ADM mass evolved in numerical relativity" | stands. The quote is v1's singular, v2 is plural |
| B5 | R:114, R:219 | v1 (2026-08-25) and v2 (2026-10-26) | Abstract page: submitted 25 Aug 2026 14:04 UTC. The PDF's own date line reads August 26, 2026 | Abstract page: 26 Oct 2026 10:34 UTC. The PDF's date line reads October 27, 2026 | stands. The date lines inside the PDFs are one day later than the arXiv dates and are not used |
| B6 | R:114 | v1: "the lone star survives to t = 1000 with a peak decay of 0.63 % per 100 time units", "not asymptotic stability" | Abstract ("alone it survives to t = 1000"), §V.5 (0.632 %, windows 0.604, 0.648, 0.608, −5.4 % at t = 1000), §VIII(5) ("0.63 % per 100 time units … not asymptotic stability") | Absent. The same star changes by +0.11 % | removed in v2. `RESULTS.md` already marks it v1 only |
| B7 | R:114 | v2: "all simulations rerun, fourth-order time integration, corrected initial data, second author I. Nachevsky" | none | arXiv comments field: "fourth-order time integration and corrected initial data, all simulations rerun, resolution study added, second author added; the qualitative results are unchanged" | stands. The comments field says the qualitative results are unchanged, but B3, B6 and B14 changed |
| B8 | R:114 | v2: "peak amplitude changes by 0.11 % to t = 1000", "A star of negative ADM mass thus shows no sign of instability over the evolved time" | none. v1's t = 1000 run was N = 128 | §V.7, verbatim. Table 3, +0.11 %, N = 192. §VIII: peak changes by less than 0.3 % | stands |
| B9 | R:114 | Both keep the first-body claim and list sideways stability as untested | §VIII(iii): "Stability against sideways perturbations: every release here is head-on" | §VIII: a transverse offset "would test whether the pair is stable against sideways perturbations" | stands |
| B10 | R:114, R:164, R:223 | Neither version cites Ivanov, Cao, Price or Havas–Goldberg | References [1]–[45] | References [1]–[48] | stands. None of the five names occurs in either text |
| B11 | R:126 | Shirokov's model has an unchanged KG equation and only the Einstein coupling flipped | Eq. (2)–(3): "the field equations of both sectors keep their canonical form" | Eq. (3)–(4): "the same Klein–Gordon equation for both" | stands |
| B12 | R:32, R:207, R:211, R:213, R:218 | Only a self-citation (2610.13206), no comment or reply, arXiv shows v1 and v2. R:32 also quotes Cao's article number 1250061 | Abstract page: "latest version 26 Oct 2026 (v2)" | v2 cites 2610.13206 as [47] and 2610.29941 as [48]. No v3 | stands on 2026-12-17 |
| B13 | R:224 | arXiv:2604.00071 is a wormhole paper cited by Shirokov | Reference [45] | Reference [46] | stands |
| B14 | R:185-186 | "Shirokov's v1 'mass ladder' flips at ratio 0.995 against a predicted 1.000 (±0.03); the word 'ladder' and the 0.995 are not in v2, which lists unequal-mass runs 0.60, 0.80, 1.33 in its run table. The 1PN / Ivanov prediction is 1.0014" | §V.6, Fig. 8: ratios 0.597, 0.800, 0.996, 1.333. "The sign flip falls at ratio 0.995, against 1.000 predicted", 0.995 ± 0.03 | §V.6, Fig. 6b, Table 3: "crosses zero at 0.99 ± 0.02, as predicted". Table 2: R0.60, R0.80, R1.33. The word "ladder" does not occur | changed, 0.995 ± 0.03 to 0.99 ± 0.02. The statement about v2's wording stands. Our 1.0014 is 0.2 sigma from 0.995 and 0.6 sigma from 0.99 |
| B15 | R:245 | The #51 rerun searched 146 runs, and Shirokov 2608.24577 v2 is one of three revised papers | none | v2 dated 26 Oct 2026, see B5 | stands. 146 is the count of #51's searches |
| B16 | R:140, R:226, R:228 | Shirokov as a paper to cite, and the target of a code review | none | none | no number or source to check |
| C1 | C:12 | The abstract pages of v1 and v2 were read in #49 | Abstract page of v1 | Abstract page of v2 | stands |
| C2 | C:52, C:121, C:143 | v1 has one author, v2 adds Nachevsky, the title is "positive-negative", INSPIRE 3195733 | Abstract page: Nikita M. Shirokov | Abstract page: Nikita M. Shirokov, Ilya Nachevsky | stands. Both abstract pages and INSPIRE spell the title with a hyphen |
| C3 | C:103-106 | v1 "reports 'thirty-four evolutions', a speed of 0.056c by t = 400 and a lone star surviving to t = 1000. v2 reports a pair that reaches a tenth of the speed of light" | Abstract | Abstract: "in the longest run the pair reaches a tenth of it". §I: 24 simulations. §V.1: 0.042c at t = 400. Table 3: 0.115c and 0.108c at t = 1000 | stands. Also changed: 34 to 24 simulations, 0.056c to 0.042c at t = 400 |
| C4 | C:104-105 | "The numbers that Paper II and RESULTS.md take from Shirokov, such as the slow drift of a lone phantom star and the mass ladder, were read in v1" | §V.5 (0.632 %), §V.6 (0.995) | Absent, absent (0.99 ± 0.02) | stands, and rows A14, B6, B14 give the v2 values |
| C5 | C:197 | Shirokov26: the INSPIRE record 3195733 lists Shirokov and Nachevsky, the note dates from 2026-10-22 when only v1 existed | Abstract page | Abstract page | stands |
| C6 | C:214, C:218, C:237 | SN26 2610.13206 (INSPIRE 3213722), 2604.00071 is Shirokov's own wormhole paper, Shi26a (INSPIRE 3138462). The numbers 110, 1155 and 124010 on C:218 are volume and article numbers of other works | none | v2 references [46] to [48] | stands. Not numbers of 2608.24577 |
<!-- table:end -->

Rows B3, B6, B14, A14 are the discrepancies. Rows A3, A6, A10 are wording differences in our text. Nothing was edited.

## Headline numbers that moved, v1 to v2

Not all of these are quoted in the four files. They are listed because `README.md`, `PLAN.md`, `phase3` and `phase5`
quote others of the same kind (next section).

| Quantity | v1 | v2 |
|---|---|---|
| Simulations | 34 | 24 |
| ΔX(200), finest grid | 3.00 ± 0.01 (N = 256) | 2.87 ± 0.03 (N = 256) |
| a at d₀ = 10 [10⁻⁴] | 1.549 (N = 256), 1.448 (N = 128) | 1.45 (N = 256), 1.27 (N = 128) |
| a·d₀²/M̄ at d₀ = 10, finest grid | 1.08 | 1.01 ± 0.01 |
| Exponent of a(d₀) | −2.03 ± 0.01 | −1.95 |
| a·d₀²/M̄ against d₀ = 8 … 20 | 1.031 falling to 1.002 (absolute, N = 128) | 0.994 rising to 1.036 (ratio to d₀ = 10, N = 128) |
| Exponent of a(M̄) | 0.97 ± 0.06 | 0.97 ± 0.16 |
| Change of d over t ≤ 200 | 1 % | 0.05 % (cores), 0.15 % (proper) |
| Speed at t = 400 | 0.056c (midpoint) | 0.042c |
| Flip ratio | 0.995 ± 0.03 | 0.99 ± 0.02 |
| Lone phantom star to t = 1000 | peak −5.4 %, 0.632 % per 100 | peak +0.11 %, matter −2.3 % |
| Signed momentum at t = 200 | under 1 % of either term | under 0.5 % (P/P⁽⁺⁾ = 0.001 in magnitude) |
| M₋ | −0.014295 | −0.014293 |

The trend of a·d₀²/M̄ with d₀ reverses between the versions. v1 reads the excess at small d₀ as a finite-size effect
that decays. v2 reads the 4 % rise as what the common truncation error does not cancel, together with finite-size
corrections. Neither is quoted in the four files.

## Proposed text (applied in #83's review, except the l.78–79 Bondi reading)

- **Paper II l.152.** "The slow drifts reported for a lone phantom star in 3+1 (arXiv:2608.24577 v1) …". In v2 the
  drift is replaced by a +0.11 % change of the peak over t ≤ 1000 and a 2.3 % matter loss, attributed to truncation
  error.
- **Paper II l.53.** "Whether the phantom star is linearly stable has not been examined." Both versions evolve it
  alone to t = 1000.
- **Paper II l.260.** "dilute (M/R ∼ 3×10⁻³)".
- **Paper II l.87–88.** Add that v2 gives the junction at r ≈ 5.2 with 1.9 % of the ADM mass beyond it, and keep the
  enclosed-mass definition marked as read from the author's code. Drop or source the range 1.5–2.3 %.
- **`RESULTS.md` C2 and l.180.** Replace "1PN cannot produce a·d²/M̄ ≈ 1.08" by: v1 gave 1.08; v2 gives 1.01 ± 0.01 at
  N = 256, so the 1PN result is not tested against an excess in v2. State that the sign of the change of d (v1 +0.013,
  v2 +0.005 and +0.015) is opposite to the 1PN contraction.
- **`RESULTS.md` l.185–186.** Replace "Recheck in #83" by: v1 0.995 ± 0.03, v2 0.99 ± 0.02, both consistent with 1.0014.

## Outside the four files

Found by grep, not rechecked line by line. These quote v1 numbers and are not covered by the script.

| Where | Quote | Status against v2 |
|---|---|---|
| `README.md` l.122–123, `PLAN.md` l.15, `findings.csv` F003, `phase2/mass_check/RESULTS.md` | masses 0.014350 and −0.014295, "5 % φ_c" definition, 1.5–2.3 % | M₋ is −0.014293 in v2. Definition and range as in A11, A12. v2 supports r ≈ 5.2 and 1.9 % |
| `README.md` l.145, `PLAN.md` l.53–56, `phase5/spherical/RESULTS.md` | "0.63 %/100", "content +12–21 % by t = 200", "Δω ≈ −0.02 to −0.03", "4–5 orders larger" | 0.63 % and the content growth are v1 only (A14, B6). Δω is from the author's data pack, not the text. v2 reports peak +0.11 % and matter loss under 1 % at N ≥ 192 |
| `PLAN.md` l.35, `phase3/RESULTS.md` l.159–185, `phase3/collinear.py` | "+6–8 % excess", "a·d²/M̄ ≈ 1.08", E_tot = 7.6×10⁻⁵, d(400) ≈ 10.7 (v1's prediction for an N = 192 run) | 1.08 is v1 only (B3). v2: d(400) = 10.84 at N = 128, where v1 had 11.85. The N = 192 run of v2 reports d = 13.5 at t = 1000. v2 gives M₋ = −0.014293, so E_tot = 7.75×10⁻⁵ |
| `notes/novelty/search_log.md` l.44, `notes/literature.md` l.94 | "mass ladder flip at ratio 0.995 vs 1.000 (±0.03)", "single-author preprint" | 0.99 ± 0.02 in v2 (B14). Two authors in v2 (A15) |
| `paper/5-ellis-threshold/main.tex` | bibitem key `Shirokov2026` | Names arXiv:2604.00071, a different paper. Not an error, but the key is the same as in Papers I–II |
| `phase4/RESULTS.md` l.129, `phase4/radiation/RESULTS.md` | bound tight to 0.11 %, m = 0.0143, d = 10 | Our own numbers, not the paper's. The 0.11 % is a coincidence with v2's +0.11 % |

## What the script checks

The table cites lines of the four files at commit c441343. The script reads them there by default (`git show`), so
the check is not broken by later edits; `--at=worktree` reads the files on disk. This pin was added by the coordinator
when the proposed text above was applied to Paper II and `RESULTS.md` (#83's review), which moves those lines.

`python3 notes/novelty/shirokov_v2_83.py --arxiv DIR` from the repository root. DIR is a new empty directory. The script
downloads the six arXiv pages there and compares sha256.

| Check | What it does | Mutation | Result |
|---|---|---|---|
| T1 | every line of the four files that names Shirokov, Nachevsky or 2608.24577 is cited in the table | `--mutate=trigger` adds an uncited line | exit 1 |
| T2 | every cited line exists and each decimal, integer of 100 or more, or integer before a percent sign on it is in the table | `--mutate=droprow` deletes row B14 | exit 1 |
| A1 | needles of the rows are present in or absent from the v1 and v2 texts (PDF and HTML must agree) | `--mutate=needle` expects 0.995 in v2 | exit 1 |
| N1 | a·d²/M̄, mass offsets, E_tot, the 1PN change of d and the flip's sigma are recomputed from the quoted inputs | `--mutate=arith` uses a = 1.449×10⁻⁴ for v1 | exit 1 |

Limits. T2 does not check integers below 100 without a percent sign. The PDF text comes from a small parser of the page
streams and holds numbers and short phrases only. Verdicts on meaning (A3, A6, A10, A11) are mine, not the script's.
