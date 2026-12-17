# Literature notes (radiation of the runaway pair) — working file

Accessed (via WebFetch text extraction; direct PDF download blocked by proxy 403):
- Pravda & Pravdová, "Uniformly accelerated sources in electromagnetism and gravity", arXiv:gr-qc/9806114 (1998).
  * General BRS news (citing Bičák & Pravdová, gr-qc/9808068): c_{,u} = K(w)/u², w = sinθ/u.
  * Bonnor–Swaminarayan (BS) metric eq.(18)-(19): R = (ρ²+z²−t²)/2, R_i = sqrt((R−h_i)² + 2ρ²h_i);
    eq.(20) a1=(h1−h2)²/(2h2), a2=−(h1−h2)²/(2h1), k=1  ->  "two pairs of freely moving positive and
    negative particles" (no nodal singularities / struts).
  * Small-mass limit h2=h, h1=h+ε: m(1)=ε²/(2h sqrt(2h+2ε)) >0, m(2)=−ε²/((2h+2ε) sqrt(2h)) <0.
  * News: c_{,u} = ε³ 3u sin²θ / (2h (u²+2h sin²θ)^{5/2});  K(w)=±ε³ 3w²/(2h(1+2hw²)^{5/2}) (+ for u>0).
  * Bondi mass (o = 3ε³/2h), u>0:
    m = o² u³(5u⁴+32u²h+64h²) √2 (−ln u² + ln|−2√(2h)√(u²+2h)+u²+4h|) / (4096 h^{7/2}(u²+2h)^{7/2})
        + o²(u²+4h)(15u⁴+16u²h+32h²)/(3072 h³ u (u²+2h)³)
    (text extraction may be garbled; verified independently in bondi_mass_check.py)
  * "m as a function of u is everywhere decreasing. The system does radiate gravitational waves."
  * EM analogue: radiated rate constant in u* (boost symmetry); R(0,0)=2/3 (Larmor).
- Bičák & Kofroň arXiv:1210.5870 abstract only (no Bondi-mass content).
- Bičák, "Selected solutions...", gr-qc/0004016: only intro/outline of Sec. 11 extracted (BRS spacetimes are
  "the only known radiative solutions describing finite sources", admit global smooth sections of scri).
Not accessed: Bičák 1968 Proc R Soc A 302 201; Bičák–Hoenselaers–Schmidt 1983; Bičák–Schmidt 1989; Bonnor–Swaminarayan 1964.

## Progress log
- bondi_mass_check.py (done): PP closed form m(u) verified: dm/du = -(1/2)∫c_u² sinθdθ to 20 digits;
  m(u) = ∫_u^∞ L du' (so m(+∞)=0), m(-u) = -m(u), u·m → 3/8 (D=a=1) as u→0+, m ~ u^-7 at large u.
  Mass identification of the BS ± pair: A = m/d² exactly, D=md=ε³/(2h)². Turnaround-emission luminosity
  = 24/35 D²A⁴ = Phase-3 octupole value.
- linearized_news.py (partial output): linearized single hyperbolic ± dipole news = −BS news (exactly, at
  random points); the mirror pair doubles it -> ratio (both pairs)/BS = −2. The factor-2 normalisation
  mismatch is unresolved (likely the mass identification of PP's small-ε masses or c ↔ h convention).

## #15 (2026-12-17): what PP and BP98 contain for the news factor

Verified against the arXiv API (export.arxiv.org, 2026-12-17):
- Pravda & Pravdová, "Uniformly accelerated sources in electromagnetism and gravity", arXiv:gr-qc/9806114, v1 1998-06-29.
  arXiv carries no journal reference for it; the journal is *(unverified)*. TeX source read from the arXiv listing
  (cvwdsint.tex).
- Bičák & Pravdová, "Symmetries of asymptotically flat electrovacuum spacetimes and radiation", arXiv:gr-qc/9808068,
  J. Math. Phys. 39 (1998) 6011-6039 (arXiv metadata). TeX source read (ajkap1.tex, ajkap4.tex and others).

PP (read from TeX, lines 370-461):
- Contains: the BS metric (eqs. 18-20), the small-ε masses m(1) = ε²/(2h sqrt(2h+2ε)), m(2) = −ε²/((2h+2ε) sqrt(2h)),
  the news c,u = ε³ 3u sin²θ/(2h (u²+2h sin²θ)^{5/2}) with the equivalent K(w) forms for u > 0 and u < 0, and the Bondi
  mass m(u). The three printed news lines agree with each other, and the printed masses equal a_i/A_i with
  A_i = sqrt(2h_i) (news_factor15_linear.py T1). No transcription error found in those lines.
- Does not contain: the derivation of the news from the metric (it cites Bičák–Schmidt for the Bondi transformation), the
  sign convention of c, any statement about advanced or time-symmetric fields, the effective strut or the conserved
  source of the pair, a retarded linear computation.
- The sign: the O(ε³) part of the printed metric read with γ = c/r gives c,u = −(PP's printed c,u)
  (news_factor15_direct.py N1). PP's convention for c is in Bičák–Schmidt 1989, which is not read (#17).

BP98:
- Contains: the general form of the news of a boost-rotation-symmetric spacetime, c,u = f(sinθ/u) u^-2 (ajkap1.tex line
  174; derived in ajkap4.tex, compared there with Bičák's 1968 form), and the Bondi mass in terms of it.
- Does not contain (grep for "advanced", "time-symmetric", "retarded", "mirror" over its TeX found nothing relevant):
  the Bonnor–Swaminarayan news, the two-branch counting, a comparison with a linearized source.

I did not find the reading "the BS field is the half-retarded plus half-advanced field of its four worldlines, so its news
is one pair's retarded news" in either paper. I have not checked whether it appears in print: Bičák 1968,
Bičák–Hoenselaers–Schmidt 1983, Bičák–Schmidt 1989 and Bonnor–Swaminarayan 1964 are not read (#17).


## #16 (2026-12-17): what PP and Ivanov contain about the masses of the BS pair

Verified against the arXiv API, Crossref and INSPIRE (2026-12-17).

PP, gr-qc/9806114 (arXiv e-print of 1998-06-29, cvwdsint.tex, 530 lines, re-read for this issue; the sentence is at lines 416-419):
- Contains: the sentence "In our case of two freely falling particles in each pair in the limiting case of small masses
  (h2 = h, h1 = h + ε …) … masses are then m(1) = ε²/2h√(2h+2ε), m(2) = −ε²/(2h+2ε)√(2h)". That is all it says about them.
- Does not contain: a definition of "mass" (Weyl parameter, Komar, ADM, local rest mass), the sum m(1) + m(2), a
  separation of the particles, any comparison with a Newtonian or post-Newtonian pair, any rigidity or acceleration
  condition for the pair.
- So "PP's mass definition" is read off the metric: the coefficient of −2/s in μ on the slice t = 0 about each particle
  is 2a_i/A_i (`mass_sum16_map.py` B1, to 1e-39). That is the Weyl parameter of the particle, equal to the Komar mass
  of the static Weyl form of that slice.

Ivanov, "On relativistic motion of a pair of particles having opposite signs of masses", arXiv:1204.1269 (v2, 2012-06-03),
Pavel B. Ivanov, Phys.-Usp. 55 (2012) 1232-1238, DOI 10.3367/UFNe.0182.201212d.1319 (Crossref: volume 55, issue 12,
pages 1232-1238; INSPIRE recid 1104736, "Ivanov, Pavel"). TeX source read in full (ufn1.tex, 945 lines; arXiv API record v2 dated 2012-06-03, published 2012-04-05).
- Contains: the Newtonian pair (eqs. 1-8); a heuristic relativistic treatment with E_c = 2Δμ + μ²/D, P_c = μ Ḋ in the
  comoving frame, boosted to the lab frame (eqs. 11-14); the same law from Fermi-Walker coordinates, D̈ = −2Δμ/D² − μ²/D³
  (en6), midpoint acceleration μ/D² (en4); the static point of (en6); the attribution of the effect to Bondi 1957; a
  quotation from Bonnor 1989 (GRG 21, 1143, line 835) against runaways; the statement that second-order treatment "must be based on
  the second-order formalism of Havas and Goldberg 1962 … left for a possible future work".
- Does not contain: any exact solution. A grep of the TeX for Bonnor, Swaminarayan, Pravda, boost, Weyl, Curzon, strut,
  exact finds "Bonnor" only in the 1989 quotation and its reference [8], and "exact" only in "exactly zero". No
  comparison of (en6) with the Bonnor-Swaminarayan pair, and no relation between his μ, Δμ and the parameters of any
  metric. His masses are the rest masses of point particles in the comoving local frame, which is the 1PN μ_A of Phase 3.
- Misprints found: the TeX has m_{1,2} = μ ± Δμ in the relativistic section (line 300) but m_{1,2} = ±(μ ± Δμ) in the abstract and Sec. 2;
  only the second gives E_c = 2Δμ + μ²/D, so I read the first as a dropped outer ±. The static separation is printed
  D_FW = 2|Δμ| (line 491); the critical D = μ²/(2|Δμ|) is printed at line 598; his own (en6) gives D = μ²/(2|Δμ|) (`mass_sum16_map.py` B7b). The repo's notes/novelty/search_log.md
  already records the second.
- Author initials: `phase3/RESULTS.md` line 2 gives "B. V. Ivanov". arXiv gives "Pavel Ivanov", Crossref "Pavel B Ivanov".
  The repository's other notes (notes/references_check.md, notes/novelty) give no initials. Reported, not edited here.
- Not read: Havas-Goldberg 1962 (#153), Bondi 1957 beyond the repo's earlier reading.


## #17 (2026-12-17): what the open BRS sources contain about 𝒥, the u < 0 branch, the sign of c and time symmetry

Verified against the arXiv API, Crossref and INSPIRE (2026-12-17). All e-prints read as TeX source (raw `I17-rpi5`, sha256 in
`brs_reading17.md` §9). Full report: `brs_reading17.md`.

Pravda & Pravdová review, gr-qc/0003067 (Czech. J. Phys. 50, 333; `Clanavr.tex`, read in full):
- Contains: §2.2 "General structure of boost-rotation symmetric spacetimes", lines 823-839: with a nodal string reaching infinity
  only local 𝒥 (𝒥^± ≇ S²×ℝ); without one, "Null infinity 𝒥⁺ and 𝒥⁻ is regular except for four points, where the worldlines of sources
  "start" and "end" … the solution admits global null infinity in the sense of topology 𝒥^± ≅ S²×ℝ though two generators are not
  complete". §3.2 free pair: news (cuBSZ) with both u signs (1188-1198), Bondi mass (mfree) (1228-1236), "the Bondi mass m as a
  function of u is everywhere decreasing" (1237-1238), axis regular (1239-1240). §3.2 nodal-string pair and §3.3 C-metric:
  "regular only for u < 0", "singular for u > 0 at θ = 0, π" (1316, 1334-1335, 1915-1919). Relation (26) of Bičák 1968
  for the news, with its validity conditions (1896-1903). EM analogue: Born field purely retarded for t > |z|, purely advanced
  for t < −|z|, or ½(advanced + retarded) from both charges (903-907).
- Does not contain: any statement that smooth global sections of 𝒥⁺ exist only for u > 0; a domain for m(u) of the free pair;
  an interpretation of u < 0 for the free pair; a statement that the gravitational BS field is ½(retarded + advanced); a
  derivation of eq. (26).
- Disagrees with itself: eq. (26) as printed, applied to the BS metric (`brs_reading17_check.py` N), gives −1 × its (cuBSZ), and
  applied to its printed C-metric ᾱ, B̄ it reproduces (cup)/(cum) (C).

Bičák, gr-qc/0004016 §11 (`jefest.tex` 5347-5560, read in full):
- Contains: "we can always guarantee that even *global* 𝒥 exists in the sense that it admits smooth spherical sections. For the
  special type of solutions for λ and μ, *complete* 𝒥 satisfies Penrose's requirements, except for four points" (5489-5499);
  the exceptional cases are self-accelerating particles with a negative mass, or several particles (5527-5532); arbitrarily
  strong data on a hyperboloidal hypersurface give complete smooth 𝒥 (5544-5549).
- Does not contain: a half-line statement, a news formula, a sign convention. It points to Bičák–Schmidt 1989 for the detail.

Bičák & Pravdová, gr-qc/9808068 (J. Math. Phys. 39, 6011; §§I, II, IV read):
- Contains: §I "null infinity is global, i.e., admits spherical sections, though its generators are not complete". The §II
  theorem holds for a "piece" of 𝒥⁺ (local). §IV c,u = 𝒦,w/u² and the agreement with "Eq. (59) given in Ref. [bicak]" (`ajkap4.tex`
  84-102). In its bibliography `[bicak]` is Bičák–Schmidt, J. Math. Phys. 25, 600 (1984), not Bičák 1968.
- Notation: the header of this file says "c,u = K(w)/u²" for BP98. BP98 has 𝒦,w/u². Pravda–Pravdová gr-qc/9806114 write 𝒦(w)/u²
  (line 437) and use 𝒦,w in the mass integrals (449-452). The Bondi mass m(u) is the same either way (`brs_reading17_check.py` M).

Pravda & Pravdová, gr-qc/9806114 (`cvwdsint.tex` 404-461, re-read): news and mass with both u signs, no domain stated.

Bičák & Krtouš, gr-qc/0303091: "they admit global smooth null infinity, this is singular at the points where particles "start"
and "end"" (131-135). Its "symmetric combination of retarded and advanced effects" (864-866) concerns test fields in de Sitter.

Not available (one DOI request each): Bičák 1968 (403), Bičák–Hoenselaers–Schmidt 1983 I and II (403 each), Bičák–Schmidt
1989 PRD 40, 1827 (403, APS challenge page). Bonnor–Swaminarayan 1964: abstract only (Springer landing page, 200).
