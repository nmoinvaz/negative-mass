# Reading the boost-rotation-symmetric (BRS) null-infinity sources (#17, 2026-12-17)

Runner: rpi5-ubuntu. Raw material: `negative-mass-raw/I17-rpi5/` (e-print TeX, the DOI responses, Crossref and INSPIRE
records, fetch logs). Check script: `brs_reading17_check.py`, output `brs_reading17_check_output.txt`.

Status words are the repository's: *proved*, *checked symbolically*, *certified*, *conditional*, *conjecture*,
*numerical evidence*. "Read" means the text itself was read (TeX source, with file and line). Nothing below was taken from a
summary of a paper.

## 1. Answer

1. No read source states that smooth global sections of 𝒥⁺ exist "only on the half u > 0". What the read sources do state:
   the BRS spacetimes without a nodal string have global 𝒥^± ≅ S² × ℝ with smooth spherical sections, regular except at
   four points where the worldlines start and end, and two generators are not complete. A nodal string that reaches infinity
   gives only a local 𝒥. For the two nodal-string examples the review prints, the regular half is **u < 0**, the opposite
   half to the repo's claim.
2. The u < 0 branch of the PP news and mass is printed, as the odd continuation, with no domain stated for the no-nodal pair.
   No read source interprets it. The primary sources that would (Bičák 1968, Bičák–Schmidt 1989) were not available.
3. (i) The sign of c: the review's own eq. (26) of Bičák 1968, applied to the exact BS metric, gives −1 × the news the same
   review prints for BS (*numerical evidence*, a planted control passes). (ii) No read source states that the BS
   *gravitational* field is ½(retarded + advanced). The nearest statements are the Bonnor–Swaminarayan abstract (a
   potential that is the average of retarded and advanced potentials) and the review's electromagnetic analogue.

## 2. Sources

| Source | Status | Where sought, response |
| --- | --- | --- |
| Bičák, Proc. R. Soc. A 302, 201 (1968) | **unavailable** | `https://doi.org/10.1098/rspa.1968.0004`, one request, HTTP 403, page title "Just a moment..." (Royal Society challenge page) |
| Bičák–Hoenselaers–Schmidt I, Proc. R. Soc. A 390, 397 (1983) | **unavailable** | `https://doi.org/10.1098/rspa.1983.0138`, one request, HTTP 403 (challenge page, 5382 bytes) |
| Bičák–Hoenselaers–Schmidt II, Proc. R. Soc. A 390, 411 (1983) | **unavailable** | `https://doi.org/10.1098/rspa.1983.0139`, one request, HTTP 403 (challenge page, 5382 bytes) |
| Bičák–Schmidt, Phys. Rev. D 40, 1827 (1989) | **unavailable** | `https://doi.org/10.1103/PhysRevD.40.1827`, one request, HTTP 403, title "Checking your browser \| American Physical Society" |
| Bonnor–Swaminarayan, Z. Phys. 177, 240 (1964) | **abstract only** | `https://doi.org/10.1007/BF01375497`, one request, HTTP 200, the Springer landing page (abstract and metadata; full text is behind the paywall) |
| Bičák, gr-qc/0004016 (Lect. Notes Phys. 540, 1), §11 | **read in full** | arXiv e-print TeX, `jefest.tex` lines 5347-5560 |
| Pravda–Pravdová, gr-qc/0003067 (Czech. J. Phys. 50, 333) | **read in full** | arXiv e-print TeX, `Clanavr.tex` |
| Bičák–Pravdová, gr-qc/9808068 (J. Math. Phys. 39, 6011), §§I, II, IV | **read** | arXiv e-print TeX, `ajkap1`, `ajkap2`, `ajkap4` |
| Pravda–Pravdová, gr-qc/9806114 | **read** | arXiv e-print TeX, `cvwdsint.tex` lines 404-461 |
| Bičák–Krtouš, gr-qc/0303091 | read for the 𝒥 and time-symmetry statements | `neb-x.tex` lines 131-135, 170-175, 344-364, 864-866 |
| gr-qc/0107068, 0010051, 0201025, 0412102; 0901.3971, 1001.3798, 1210.5870 | read for 𝒥 statements | arXiv e-print TeX; no new statement beyond the above (see §3.1) |

The five paywalled primaries were each requested once, by DOI, with no retry and no other route. The three Royal Society
and the APS responses are bot-challenge pages. Raw: `I17-rpi5/doi/`, `fetch2.log`. e-print sha256 values (first 16
hex digits) are in §9.

## 3. The claim about 𝒥 (RESULTS.md §1, "From memory only")

Repo text: "Bičák–Schmidt showed that 𝒥⁺ of radiative BRS spacetimes admits smooth global sections only on the half u > 0. The
particle worldlines meet 𝒥 at isolated points, and the regular part of 𝒥 is not complete."

### 3.1 What the read sources contain

Review gr-qc/0003067, §2.2 "General structure of boost-rotation symmetric spacetimes" (`Clanavr.tex` 586-882). It states
that it follows Bičák–Schmidt 1989 (line 102, 601). Lines 817-846:

> "Such solutions are asymptotically flat in the sense that they admit only local 𝒥 (two generators are singular, or missing
> so that 𝒥^± ≇ S²×ℝ)."  [the case with a nodal string reaching infinity, lines 823-826]

> "There are also solutions where no nodal singularity is necessary to cause the acceleration of the sources. Thus both the
> roof and axis (except for points where particles occur) are regular … Null infinity 𝒥⁺ and 𝒥⁻ is regular except for four
> points, where the worldlines of sources "start" and "end" (t = ±z, z → ±∞) -- the fixed points of the boost-rotation
> symmetry, i.e., the solution admits global null infinity in the sense of topology 𝒥^± ≅ S²×ℝ though two generators are not
> complete."  [lines 828-839]

The same section states (line 722) that the metric admits "a local 𝒥⁺", and (line 782) that "in regular regions of 𝒥 above
the roof the gravitational field is radiative".

Bičák gr-qc/0004016 §11 (`jefest.tex` 5473-5499, the paper's section 11 "The boost-rotation symmetric radiative spacetimes"):

> "Starting with arbitrary solutions λ and μ, and adding suitable constants to both λ and μ (Einstein's equations are then
> still satisfied), we can always guarantee that even *global* 𝒥 exists in the sense that it admits smooth spherical
> sections. For the special type of solutions for λ and μ, *complete* 𝒥 satisfies Penrose's requirements, except for four
> points in which the sources "start" and "end" (cf. Fig. 13)."  [lines 5489-5499]

> "In exceptional cases, when 𝒥 is regular except for four points, either the particles are "self-accelerating" due to their
> "inner" multipole structure, which has to include a negative mass; or there are more particles distributed along z > 0 …"
> [lines 5527-5532]

Bičák–Pravdová gr-qc/9808068 §I (`ajkap1.tex` 2-13): "There is only one class of explicitly known radiative solutions which
are asymptotically flat in the sense that null infinity is global, i.e., admits spherical sections, though its generators
are not complete: boost-rotation symmetric spacetimes". The theorem of §II (`ajkap2.tex` 280-289) is stated for a "piece" of
𝒥⁺, i.e. local null infinity ("Suppose that an axially symmetric electrovacuum spacetime admits a "piece" of 𝒥⁺ in the sense
that the Bondi-Sachs coordinates can be introduced …").

Other open papers (statements only, no theorem or section that adds to the above): gr-qc/0303091 (lines 131-135) "they admit
global smooth null infinity, this is singular at the points where particles "start" and "end"", and (170-175) "at least four
points on 𝒥 - those in which worldlines of the sources start and end - are singular"; 1001.3798 line 58 "they admit smooth
though not complete null infinity"; 1210.5870 line 58 "asymptotically flat at null infinity except, in general, at two its
generators"; gr-qc/0107068 lines 41-47 "the only axially symmetric spacetimes with an additional symmetry that are radiative
and admit global null infinity [Bičák–Schmidt 1984]".

### 3.2 What the read sources do not contain

- **Not found:** the phrase or the content "smooth global sections only on u > 0", in any of the 12 e-prints read. Searched:
  `u>0`, `u<0`, `half`, `global`, `smooth`, `complete`, `section`, in every `*.tex` of the raw folder.
- The review §3.2 (nodal-string pair, `Clanavr.tex` 1263-1337) says the opposite half is the regular one for that solution:
  > "the total Bondi mass (it is finite only for u < 0 where the news function is regular)" (line 1316)
  > "This solution has the axis regular only for u < 0 where c,u/sin²θ is a regular function in the limit sin θ → 0."
  > (lines 1334-1335; `\dsn` is sin²θ, `makro2.tex` line 206)
  The C-metric (§3.3, "The news function", lines 1915-1919) has the same pattern: "The news function is regular for u < 0
  and the total Bondi mass calculated there has qualitatively the same dependence on u as in the BS-solutions … The news
  function is singular for u > 0 at θ = 0, π due to a conical singularity connecting the particles". For the free
  (no-nodal) pair the review says "One can easily verify that the axis is regular here, i.e., c,u/sin²θ is a regular
  function in the limit sin θ → 0" (lines 1239-1240), without restricting u.
- No read source says that the global 𝒥 of the no-nodal case is smooth only on one of u > 0, u < 0.

### 3.3 Reading of the three clauses

| Repo clause | Result |
| --- | --- |
| 𝒥⁺ admits smooth global sections | **Confirmed in part.** Global 𝒥^± ≅ S²×ℝ with smooth spherical sections for the no-nodal case (review §2.2, Bičák §11). Local only when a nodal string reaches infinity. |
| "only on the half u > 0" | **Not found** in any read source. The only half-line statements (nodal-string pair, C-metric) name u < 0. These are different solutions, so this does not decide the no-nodal pair. |
| worldlines meet 𝒥 at isolated points | **Confirmed.** "four points, where the worldlines of sources "start" and "end" (t = ±z, z → ±∞)" (review §2.2). |
| the regular part of 𝒥 is not complete | **Confirmed.** "two generators are not complete" (review §2.2; BP98 §I). The incompleteness is of two generators, not of the regular part as such. |

The four points are the fixed points of the boost symmetry. On 𝒥⁺ in Bondi coordinates the boost vector is
ζ = [−u cos θ, 0, −sin θ, 0] (BP98 §II, `ajkap2.tex` line 294; the large-r form is review line 508), its orbits are w = sin θ/u = const, and the fixed points are
u = 0 at θ = 0 and π. The news c,u in the no-nodal case is smooth for u ≠ 0 at every θ and regular on the axis, so the
removed points are the two points (u = 0, θ = 0, π) on 𝒥⁺ (two more on 𝒥⁻). That is consistent with the printed statements,
but no source states it for 𝒥⁺ in these words.

Not read, so not decided: whether Bičák–Schmidt 1989 states a half-line theorem, and under which hypotheses (a theorem there
could concern the nodal case, where the repo claim would then be the u < 0 statement of the review turned around).

### 3.4 Proposed wording (not edited into RESULTS.md beyond the dated note)

"Bičák and Schmidt (1989) is not read. The review PP00 §2.2 and Bičák gr-qc/0004016 §11 state that BRS spacetimes without a
nodal string reaching infinity have global 𝒥^± ≅ S²×ℝ with smooth spherical sections, regular except at four points where the
worldlines start and end, with two generators incomplete. No read source states that smooth sections exist only for u > 0."

## 4. The u < 0 branch of PP's m(u) (RESULTS.md §5 item 2)

What is printed.

- News, review (cuBSZ) lines 1188-1198, PP98 `cvwdsint.tex` 426-433: the one-line form
  c,u = ε̃³ 3u sin²θ / (2h (u² + 2h sin²θ)^{5/2}), which is odd in u, and the w-form with "for u > 0" and "for u < 0" and
  the sign change. `brs_reading17_check.py` check **W**: the two forms agree to 3e-261 relative at 8 points of both signs.
- Mass, review (mfree) lines 1228-1236 and PP98 `cvwdsint.tex` lines 449-461: one closed form, no domain stated. Check **M**
  (60 digits): it is odd in u to rounding (0.0 relative), and dm/du = −½∫₀^π c,u² sin θ dθ holds on both signs at
  u = ±0.5, ±2 to 3.4e-24. So on u < 0 the printed formula is the odd continuation, m(−u) = −m(u), with the same decreasing
  slope, and m(0⁺) = +∞ as in `bondi_mass_check.py`.
- Review lines 1237-1238: "m as a function of u is everywhere decreasing and thus the system does radiate". Fig. pichmotaBSzap(a)
  shows m(u); the caption does not state a domain.
- Review lines 1330-1332 (nodal-string pair): "In the regular part of the spacetime, for u < 0, the dependence of m as a function of
  u is qualitatively the same as in the previous case in Fig. pichmotaBSzap", i.e. the review draws the free-pair m(u) with
  the u < 0 part regular for that comparison.

What is not in any read source: an interpretation of u < 0 for the no-nodal pair (a different branch of 𝒥⁺ reached by the
other particle, a continuation, or an excluded region). Only the formal oddness is printed. The EM analogue (review §3.1,
`Clanavr.tex` 1004-1012) relates the Bondi u to the true retarded time u* of the particle by
u = u* − √(u*² + α²) cos θ, so u < 0 is not the same as u* < 0. From #15 (not a source): at fixed θ ∈ (0, π) the u < 0 checks
pass, and near the axis the sphere u = const < 0 leaves the future wedge.

Status: **no read source states the status of the u < 0 branch.** The repo's statement in §5 item 2 stays open, with B–S
1989 unread.

## 5. (i) The sign convention of the news c

Sources.

- Review §3.3 "The news function" (`Clanavr.tex` 1832-1919, line 1896): "To express the news function we use the relation
  (26) of Ref. [bicakBS]", where bicakBS is Bičák 1968 (line 2315). The relation as printed:
  c,u = (1 − B̄ + ᾱ,U sin²ϑ)/(2 B̄ sin²ϑ), with e^μ = 1 + ᾱ/R and e^λ = B̄ at fixed U = t − R and ϑ. Bičák 1968 itself
  is not read, so the form and its signs are the review's.
- The review uses it for the C-metric and prints the C-metric news (cup)/(cum) (lines 1897-1913). It says the relation is
  "valid for a general boost-rotation symmetric spacetime that is asymptotically flat, does not contain an infinite cosmic
  string, and has hypersurface orthogonal Killing vectors as was shown in [BicTN]" (lines 1900-1903; BicTN is Bičák 1987).
- For the BS pair it prints (cuBSZ) and cites Bičák 1968 for the coordinate relation (lines 1170-1186).
- BP98 §IV (`ajkap4.tex` 84-102) agrees its general form c,u = 𝒦,w/u² with "Eq. (59) given in Ref. [bicak]". In that
  paper `[bicak]` is **Bičák–Schmidt, J. Math. Phys. 25, 600 (1984)** (`main.tex` line 93), not Bičák 1968.

The check (`brs_reading17_check.py`, planted truth first). Control C: eq. (26) applied to the review's printed C-metric ᾱ
and B̄ reproduces the review's printed C-metric news (cup)/(cum) to 1e-9 relative at 8 points (m = 1e-40, A = 0.9, both
signs of u). Test N: eq. (26) applied to the BS metric's exact (λ, μ) from `news_factor15_lib.lam_mu` at t = U + R_s,
R_s = 1e60, ε = 1e-15, h = 1.3, gives a ratio to the printed (cuBSZ) of **−1.0, constant to 1e-8** at all 8 points.
So eq. (26), as the review quotes it, gives the opposite sign for BS to the one the same review prints, while it
reproduces the review's C-metric. Status: *numerical evidence*, not a proof.

Consistency with #15: its linearized route also found −1 × the printed BS news, so the two routes agree. They share
only `lam_mu`, i.e. the BS (λ, μ) in the repository.

What this does not settle. The sign of c depends on the Bondi convention (signature (+−−−), c's sign in γ = c/r), on
the orientation of u, and on the time orientation. The review and PP98 both write the Bondi metric in one form, so I take
the printed BS news to be in that convention. The mismatch could be a misprint in (cuBSZ), a different sign convention of
(26) in the original, or a convention of the BS (λ, μ) used by the repository. A reading of Bičák 1968 (eq. (26) and eqs.
(2), (4)) is the test. **No read source states the sign convention more than the above.**

## 6. (ii) Is BS the time-symmetric ½(retarded + advanced) field?

No read source says so for the gravitational BRS field. What is found:

- Bonnor–Swaminarayan 1964, abstract only (Springer landing page): "First, the field can be described in terms of a classical
  potential which is the average of retarded and advanced potentials corresponding to the particles." This is the flat
  wave-equation potential that generates the exact solution. It is not a statement about the news. Full text unavailable.
- Review §3.1 (EM, `Clanavr.tex` 903-907): the Born field "as either the purely retarded field from the charge +e in the
  region z + t > 0 and the purely advanced field from the charge −e in the region z + t < 0, or as ½(advanced + retarded)
  fields from both charges. However, the field is purely retarded in the region t > |z| and purely advanced in t < −|z|."
  This is the electromagnetic analogue only.
- Bičák–Krtouš gr-qc/0303091 line 865 ("a symmetric combination of retarded and advanced effects from both charges") is for
  test fields in de Sitter.

So the identification (RESULTS.md §5 item 1) is argued by #15, not found in a read source. It stays open for Bičák 1968,
BHS 1983, B–S 1989 and BS64 full text.

## 7. Disagreements with repo text

| # | Repo text | What the source says | Action |
| --- | --- | --- | --- |
| D1 | RESULTS.md §1: 𝒥⁺ smooth sections "only on the half u > 0" | not found; the half-line statements in the review are for nodal-string solutions and name u < 0 | dated note in the paragraph |
| D2 | `phase4/radiation/literature_notes.md` header: "General BRS news (citing Bičák & Pravdová, gr-qc/9808068): c,u = K(w)/u²" | BP98 §IV has c,u = 𝒦,w/u² (`ajkap4.tex` 96-102). PP98 (`cvwdsint.tex` 437) writes c,u = 𝒦(w)/u² and then uses 𝒦,w in the mass integrals (lines 449-452), a notation mismatch inside PP98. The final m(u) is unaffected (it equals the review's mfree, check M) | noted in literature_notes.md §#17 |
| D3 | none in the repo; a slip in my own working notes | BP98's "Eq. (59)" is in Bičák–Schmidt, J. Math. Phys. 25, 600 (1984) (`main.tex` line 93), not in Bičák 1968 and not in PRD 40, 1827. A grep of the repository finds no text that attributes it | recorded here only |
| D4 | the review: BS news sign (cuBSZ) | eq. (26) as quoted gives −1 × (cuBSZ) for BS, +1 for the C-metric | reported (§5), nothing edited |
| D5 | RESULTS.md §1 lists the PP mass formula "quoted for u > 0" | the review prints one expression with no domain and the odd continuation holds (check M); PP98 prints no domain either | RESULTS.md §5 item 2 note |

## 8. What ran

`cd phase4/radiation && python3 -I brs_reading17_check.py` (mpmath at 260 digits; on rpi5 the interpreter is the
`negative-mass-venv314` python, since the system python3 has no mpmath; exit 1 on failure; `--mutate=NAME` runs a
deliberately broken variant; run time about a minute). Controls and pass criteria were written in its docstring before the
runs.

| Check | What it tests | Pass criterion |
| --- | --- | --- |
| C (planted) | eq. (26) on the printed C-metric ᾱ, B̄ equals the printed (cup)/(cum) | rel. error ≤ 1e-9 at 8 points |
| N | eq. (26) on the exact BS (λ, μ) is a constant multiple of (cuBSZ) | spread ≤ 1e-8; the constant is reported (−1.0) |
| W | the review's two-branch form of (cuBSZ) equals the one-line form | rel. ≤ 1e-30 at 8 points |
| M | (mfree) is odd in u and dm/du = −½∫c,u² sin θ dθ | oddness ≤ 1e-30; flux law ≤ 1e-12 at u = ±0.5, ±2 |

Mutations (each exits 1):

| `--mutate=` | Break | Fails |
| --- | --- | --- |
| `flip_dalpha` | sign of the ᾱ,U term in (26) | C, N |
| `drop_B` | B̄ set to 1 | C, N |
| `swap_a` | a₁ and a₂ exchanged in the BS metric | N |
| `wrong_pow` | the printed C-metric ᾱ with an exponent 3/2 | C |
| `w_nosign` | no sign change of 𝒦,w at u < 0 | W |
| `m_flip` | sign of the second term of (mfree) reversed | M |

Not run, and why: nothing about the nodal-string pair's regularity (the statement is the review's; not re-derived), and
no calculation of 𝒥 for the no-nodal pair (outside the reading task).

## 9. References and verification

Verified against Crossref and INSPIRE on 2026-12-17.

| Reference | Verified as |
| --- | --- |
| Bičák, Proc. R. Soc. Lond. A 302, 201–224 (1968-01-02), DOI 10.1098/rspa.1968.0004 | Crossref |
| Bičák, Hoenselaers, Schmidt, Proc. R. Soc. Lond. A 390, 397–409 (1983-12-08), DOI 10.1098/rspa.1983.0138 (I) and 411–419, DOI 10.1098/rspa.1983.0139 (II) | Crossref |
| Bičák, Schmidt, Phys. Rev. D 40, 1827–1853 (1989-09-15), "Asymptotically flat radiative space-times with boost-rotation symmetry: The general structure", INSPIRE recid 1475097 (92 citations) | Crossref, INSPIRE |
| Bonnor, Swaminarayan, Z. Phys. 177, 240–256 (1964-06), "An exact solution for uniformly accelerated particles in general relativity", DOI 10.1007/BF01375497 | Springer landing page (not in Crossref's work list: the title and pages come from that page and from Bičák's bibliography) |
| Pravda, Pravdová, gr-qc/0003067, "Boost-rotation symmetric spacetimes – review", Czech. J. Phys. 50, 333 (2000) | arXiv API |
| Bičák, gr-qc/0004016, "Selected solutions of Einstein's field equations: their role in general relativity and astrophysics", Lect. Notes Phys. 540, 1 (2000) | arXiv API |
| Bičák, Pravdová, gr-qc/9808068, "Symmetries of asymptotically flat electrovacuum spacetimes and radiation", J. Math. Phys. 39, 6011 (1998) | arXiv API |
| Pravda, Pravdová, gr-qc/9806114, "Uniformly accelerated sources in electromagnetism and gravity" | arXiv API |
| Bičák, Krtouš, gr-qc/0303091, "Radiative fields in spacetimes with Minkowski and de Sitter asymptotics" | arXiv API |
| Bičák, Kofroň, arXiv:0901.3971 (GRG 41, 153), 1210.5870; Kofroň, Bičák, 1001.3798 | arXiv API |
| Pravdová, Pravda, gr-qc/0107068; Pravda, Pravdová, gr-qc/0010051, gr-qc/0201025; Antoci, Liebscher, Mihich, gr-qc/0412102 (GRG 38, 15) | arXiv API |
| Bičák, Schmidt, J. Math. Phys. 25, 600 (1984), "Isometries compatible with gravitational radiation"; Class. Quantum Grav. 6, 1547 (1989) | as printed in the review and BP98 bibliographies; *(unverified)* against the publisher |

e-print sha256 (first 16 hex digits): gr-qc/0003067 6c3ec13d60defa5e; gr-qc/0004016 dfc86086e52b24a1; gr-qc/9806114
1809597493eb3b6d; gr-qc/9808068 b8ee88639868578d; gr-qc/0010051 2140c5b187d58ef7; gr-qc/0107068 8fe9d698e0b1515b;
gr-qc/0201025 7f9ba6248cb33239; gr-qc/0303091 e244cd0da2d8f05b; gr-qc/0412102 cb3efe6782cbdb8b; 0901.3971
6277b6ff61d418e0; 1001.3798 5ae53bde6ae0d1a3; 1210.5870 5f8559cdc4b3c49c. Full digests are in the raw folder.

## 10. Papers for #154, and what still needs a human

Open papers that cite Bičák–Schmidt 1989 (INSPIRE, 92 citers) and may restate the 𝒥 result. **Not read here**, so not
evidence; candidates only: Rinne, arXiv:0910.0139; Frauendiener–Hein, gr-qc/0207094; Griffiths, gr-qc/0511122; Krtouš,
gr-qc/0301110; Chruściel, gr-qc/0411008.

Texts for a human with a publisher login (#154):

- Phys. Rev. D 40, 1827 (1989) (the paper that answers §3 and §5).
- Proc. R. Soc. A 302, 201 (1968) (eq. (26), the BS coordinate relation, the sign of c).
- Proc. R. Soc. A 390, 397 and 411 (1983).
- Z. Phys. 177, 240 (1964), full text.
- J. Math. Phys. 25, 600 (1984) (Bičák–Schmidt, "Isometries compatible with gravitational radiation": the target of BP98's
  Eq. (59) citation).
- Class. Quantum Grav. 6, 1547 (1989) (Bičák–Schmidt, "On the asymptotic structure of axisymmetric radiative spacetimes":
  the review cites its (28) for the nodal-string BS news, line 1287; *(unverified)*, title as printed in the review).
- Bičák 1985 (in "Galaxies, axisymmetric systems and relativity", Cambridge) and Bičák 1987 (in "Gravitation and Geometry",
  Bibliopolis), the book chapters the review cites for the radiation patterns.

## 11. Files

```
phase4/radiation/
├── brs_reading17.md                    this report
├── brs_reading17_check.py              eq. (26), C and N, W and M checks, six mutations
├── brs_reading17_check_output.txt      run and six mutation runs, each exit status
├── literature_notes.md                 #17 section appended
└── RESULTS.md                          dated notes in §1 "From memory only" and §5 item 2
notes/novelty/RESULTS.md                BS64 and BHS83 entries
negative-mass-raw/I17-rpi5/             e-print TeX, DOI responses, Crossref and INSPIRE records, fetch logs
```

## Review (coordinator, 2026-12-17)

Merged into main from `wip/i17-brs-reading` (d421ac7). Rerun on the Mac (`.venv`, Python 3.14, one thread, nice 10, from
`phase4/radiation`): `brs_reading17_check.py` exits 0 and its base lines equal the output of record.
`--mutate=m_flip` exits 1 on M.

What changes: RESULTS §1 item 2, §2 ("Bondi mass") and §5 rested on the from-memory restriction of the regular cuts to
u > 0. The read sources do not state it, and PP's m(u) is odd. So if the cuts u < 0 are regular in the same Bondi frame,
the Bondi mass there is negative and unbounded below as u → 0⁻. Those three places and the README now say this is open,
and #598 asks for the computation. The README line on the back-reaction toy also now carries #12's finding.

Follow-ups: #598 (regularity of the u < 0 cuts and the BMS frame of m(u)), #599 (the five open citers), and the
paywalled papers added to #154. The sign of c against Bičák 1968 (26) waits on #154.
