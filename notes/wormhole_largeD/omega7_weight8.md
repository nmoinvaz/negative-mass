# #378: the reduction of #316 at weight 8, the six masters it leaves free, and where ζ(5, 3) enters

A language model (Claude Code, run for the author) wrote the scripts and this note and ran them; no person has reviewed either yet.

Status: #316's exact system (the Beta function, mean values of holomorphic monomials, integrations by parts) is extended to weight 8 and closed with #377's Euler-sum route for every holomorphic monomial of the ring.
Without the Euler sums the extended system leaves **8 masters free: 2 of weight 7 and 6 of weight 8**. With them **no master of weight ≤ 8 stays free**: all 270 are *derived* (exact linear algebra over Q on 550 relations, the multiple zeta values of weight ≤ 8 solved by stuffle, shuffle, duality and Hoffman's relation, with ζ(5, 3) the one value left free). The 270 closed forms agree with a quadrature of the definitions to 117.3 … 121.7 digits (two grids, 118 digits).
Each of the six free weight-8 masters, divided by π, is **identified** by PSLQ in the basis (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)) with exactly the coefficients the derivation gives; the identification fails in a perturbed basis and in the basis without ζ(5, 3).
**ζ(5, 3) first enters at integrand weight 8** (value weight 9, the weight of G₉'s masters): 98 of the 124 masters of weight 8 carry it, none of weight ≤ 7, and all six free ones do.
No sentence here claims novelty. Prior work used: #263, #264, #316, #377 and the references below. #315's f₈ is not an input; the comparison is the last section.
**One slip against that rule:** the planted control PC1 first used three coefficients of #315's f₈ (A11); it was repaired and the numeric stage and the two PSLQ controls were rerun. No derived value or identification depends on it.
Raw folder `negative-mass-raw/I378-mac` (README first: criteria, declared mutation sets, amendments A1 … A10). Every number is in `order9_reduce_output.txt` (the runs of record) unless it names another raw file.

## Result

The six masters of weight 8 that the exact system leaves free, each a value π × (c₁π⁸ + c₂π²ζ(3)² + c₃ζ(3)ζ(5) + c₄ζ(5, 3)); the c are the exact derived coefficients (ES route) and equal the coefficients PSLQ finds (relation vector (master/π, π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)), heights in the last column; `run_02_num.log`, PS:name; the digits are `stats_270.json`):

| master | c₁ (π⁸) | c₂ (π²ζ(3)²) | c₃ (ζ(3)ζ(5)) | c₄ (ζ(5, 3)) | digits against the quadrature | PSLQ height |
|---|---|---|---|---|---|---|
| ⟨lt²θC P₁₂⟩ | 12049/54432000 | −15/64 | 17/16 | −41/80 | 117.5 | 5.8·10⁷ |
| ⟨lt³C K₂⟩ | −21821/7257600 | 27/64 | 285/16 | 81/16 | 117.7 | 1.3·10⁸ |
| ⟨lt³θ³C⟩ | −587/483840 | 9/16 | 9/4 | 9/4 | 117.6 | 1.1·10⁶ |
| ⟨lt⁴θK₂⟩ | −42937/18144000 | 15/32 | 141/8 | 81/20 | 118.9 | 3.2·10⁸ |
| ⟨lt⁵D₃⟩ | −19337/1814400 | 55/32 | 465/16 | 27/4 | 119.7 | 5.3·10⁷ |
| ⟨lt⁵θC⟩ | −57803/7257600 | 15/8 | 75/2 | 27/4 | 118.0 | 2.7·10⁸ |

(The weight-7 masters free in the extended ring, ⟨lt⁴D₃⟩ and ⟨lt⁴θC⟩, are #377's: π(−43π⁴ζ(3) + 48π²ζ(5) + 7560ζ(7))/384 and π(−43π⁴ζ(3) − 20π²ζ(5) + 5400ζ(7))/320, reproduced by W7C and W7E.)

| quantity | value |
|---|---|
| masters of weight ≤ 8 | 270 (24 Beta moments, 246 unknowns) |
| free without the Euler-sum rows | 8: 2 of weight 7, 6 of weight 8 (old ring: 4 at weight 7) |
| free with them | 0 (550 relations, rank 246) |
| masters of weight 8 with a ζ(5, 3) term | 98 of 124 |
| masters of weight ≤ 7 with a ζ(5, 3) term | 0 of 146 |
| the six free ones identified by PSLQ, equal to the derivation | 6 of 6 (at 97 digits) |
| the same PSLQ in the perturbed basis; without ζ(5, 3) | fails; fails (6 of 6 each) |
| closed forms against the quadrature, worst by weight (digits) | 121.7, 121.0, 120.4, 119.9, 119.4, 119.0, 118.3, 118.0, 117.3 at weights 0 … 8 |

Graph: `digits_per_master.svg` (raw folder): digits of agreement of each of the 270 closed forms with the quadrature, by weight; the quadrature's tail cutoff limits both grids to about 118 digits.
The ζ(5, 3) coefficients of the 98 masters (the coefficient of πζ(5, 3)) are listed in `run_02_num.log` (ZW) and, with their factorizations, in `factor_01.log`: denominators divide 2^a·3^b·5^c, 18 distinct numerators, the largest 117 = 3²·13, the primes of the numerators 2 … 41 and none divisible by 101.
**Where ζ(5, 3) enters.** In the multiple zeta values, at weight 8 (the relations leave it free there: 63 of 64). In the masters, at integrand weight 8 (value weight 9), the weight of the masters of G₉: all six free masters carry it, so Ω₇ (from G₉) is the first order in which it can appear. Whether it does is G₉'s question (#379), not this task's.


**Independent review (#413,** [`omega7_weight8_review.md`](omega7_weight8_review.md)**).** The six closed forms were derived again,
independently of this note's code: a separate implementation of the Beta-integral and Euler-sum route (generators as holomorphic
polynomials, reduction by the Data Mine table `mzvlow.h`) gives all 24 coefficients exactly as above, by two routes of its own, and
agrees with a 25-digit quadrature of each definition to 5·10⁻¹⁸ or better. The reviewer had read the table before computing (not
blind). The route shares the Beta integral and the Euler-sum idea with this note, not its code, relation solver or MZV module. The
coordinator's 45-digit quadrature of ⟨lt⁵θC⟩ and ⟨lt³θ³C⟩ agrees with the closed forms to 44.6 and 46.0 digits (raw `I413-mac-review`).
*Update from #475* (same note, #475 section): all 124 weight-8 masters were evaluated again with the engine of #413 extended to
G₄ … G₇ and the Nielsen parts, and agree exactly with this table (the four rational coefficients of each); ζ(5, 3) appears in 98 of
them in both. The evaluation shares with this note the Beta integral and the idea of the Euler sum, not its code, relation solver or
MZV module; it is not blind for ten entries (four rows seen by accident, the six of #413), and its forms were committed before the
other values were read. Every entry also agrees with an independent 40-digit quadrature of its definition (1.5e-29 or better). The
coordinator's sympy comparison of the committed forms with `table_270.json` agrees on 124 of 124 (raw `I475-mac-review`).

## The derivation

Notation as `omega6_masters.md`: lt = ln(2 cos θ), C = Cl₂(π − 2θ), D₃ = Cl₃(π − 2θ) + ¾ζ(3), K₂ = ∫₀^θ lt², P₁₂ = Re S₁,₂(−e^{2iθ}), ⟨f⟩ = ∫₀^{π/2}f dθ; z = e^{2iθ}, f = ln(1 + z) = lt + iθ, S_{n,p} the Nielsen polylogarithms of −z; a master has the weight of its integrand and the value π × (a constant of that weight).

1. **The extended ring** (`order9_reduce_mv.py`). #316's generators (lt, θ, C, D₃, G₄ … G₇, K₂, P₁₂, Q₁₃, P₁₃) get G₈ (Li₈) and the Nielsen parts P₂₂, Q₂₂, P₁₄, Q₁₄, P₂₃, Q₂₃, P₃₂, Q₃₂: 21 generators, and ζ(5, 3) as a fifth constant beside π, ζ(3), ζ(5), ζ(7). The relations are #316's: (i) the Beta moments ⟨ltⁿθ^{2j}⟩, (ii) ⟨Re H⟩ = 0 for every holomorphic monomial H of f, Li₂ … Li₈ and the six Nielsen functions (Cauchy on |z| = 1), (iii) ⟨F′⟩ = F(π/2) for every odd lt-free monomial F. The old ring is kept as `ring="old"`; the weight-7 part is reproduced through the new code (W7A … W7E).
2. **Free masters without Euler sums** (the extended ring; unknowns exclude the 24 Beta moments):

   | weight | unknowns | relations | rank | free |
   |---|---|---|---|---|
   | 6 | 34 | 52 | 34 | 0 |
   | 7 | 64 | 89 | 62 | 2: lt⁴D₃, lt⁴θC |
   | 8 | 119 | 151 | 113 | 6: lt²θC P₁₂, lt³C K₂, lt³θ³C, lt⁴θK₂, lt⁵D₃, lt⁵θC |

   (Lower weights: all determined.) The old ring of #316 leaves four masters free at weight 7 (W7A, named in the run of record); the extended ring determines two of those four from lt⁴D₃ and lt⁴θC (W7E). The relations of the added generators that do this are traced in #415 ([`omega7_weight7_trace.md`](omega7_weight7_trace.md)): one pointwise identity, θC + P₁₂ − D₃/2 ≡ ζ(3)/8 on [0, π/2] (*proved* by hand; the coordinator's review checked it to 1e-30 at four θ), and six IBP rows with Q₁₄, Q₂₃.
3. **Euler-sum rows** (`order9_reduce_es.py`, #377's route for every holomorphic monomial instead of four chosen functions). For H(x) = Σã_nxⁿ, x = −z, Re H on the circle is Σã_n(−1)ⁿcos 2nθ and ∫₀^{π/2}(2 cos θ)^b cos 2nθ dθ = (π/2)G(b)(−1)ⁿ(−b/2)ₙ/(1 + b/2)ₙ with G(b) = Γ(b + 1)/Γ(b/2 + 1)² (#263), so ⟨(2 cos θ)^b Re H⟩ = (π/2)G(b) Σ_nã_n(−b/2)ₙ/(1 + b/2)ₙ and ⟨lt^j Re H⟩ = j![b^j]. H is a product of f, Li_n, S_{n,p}; as words in dx/x and dx/(1 − x) the product is the shuffle product and a word 0^{s₁−1}1 … has the Taylor coefficient n^{−s₁}S_{s₂ …}(n − 1) (nested harmonic sums). The b-expansion of (−b/2)ₙ/(1 + b/2)ₙ gives sums of n^{−p} times nested sums; the stuffle product turns them into ζ(p, c). The ES rows bring the system from 358 relations (Beta, mean value, integration by parts) to 550.
4. **Multiple zeta values of weight ≤ 8** (`order9_reduce_mzv.py`, `order8_masters_mzv.py` imported unchanged). The 127 admissible ζ(s₁ … s_k) of weight 2 … 8 are solved exactly over Q with ζ(2) and the odd ζ(w) as symbols:

   | weight | unknowns | relations | rank | free |
   |---|---|---|---|---|
   | 3 | 2 | 2 | 1 | ζ(3) |
   | 4 | 4 | 5 | 4 | none |
   | 5 | 8 | 16 | 7 | ζ(5) |
   | 6 | 16 | 36 | 16 | none |
   | 7 | 32 | 96 | 31 | ζ(7) |
   | 8 | 64 | 208 | 63 | ζ(5, 3) |

   At weight 8 the relations leave one value free modulo products; ζ(5, 3) is named as the free symbol and ζ(6, 2) is not an extra element: ζ(6, 2) = 2ζ(3)ζ(5) − (42/125)ζ(2)⁴ − (2/5)ζ(5, 3) (`zeta62_01.log`, every double value of weight 8 against the evaluator to 1e-71). The 127 closed forms agree with the iterated-integral evaluator to 1.4e-67 (MZ2).
5. **The system with the ES rows** has 550 relations in 246 unknowns of weight ≤ 8 (24 more are Beta moments); every unknown is determined (FULL, rank equals unknowns at every weight) and no relation is inconsistent (CONS). The solution substituted into all 358 and 550 relations leaves 0 nonzero residuals (RES0, RES1, sympy).
6. **Where ζ(5, 3) enters** (ZW). A master of weight w is π × (a weight-w constant). The weight ≤ 7 constants contain π, ζ(3), ζ(5), ζ(7) and no ζ(5, 3); at w = 8 the products π⁸, π²ζ(3)², ζ(3)ζ(5) and ζ(5, 3) span the weight-8 constants. 98 of the 124 masters of weight 8 have a nonzero ζ(5, 3) coefficient (`order9_reduce.py table`, listed in `run_02_num.log`), and none of weight ≤ 7.

## Which results are taken from the literature, which are derived here

- **Taken** (named, not re-proved): the Beta integral (#263); the stuffle and shuffle products and duality of multiple zeta values (Borwein, Bradley, Broadhurst, Lisoněk, *Special values of multiple polylogarithms*, Trans. Amer. Math. Soc. 353 (2001) 907–941, arXiv math/9910045: bibliographic data verified, the statements not re-read in this task); Hoffman's relation (Hoffman, *Multiple harmonic series*, Pacific J. Math. 152 (1992) 275–290: the paper's existence and pages verified at msp.org, **the form of the relation used not read from the paper** (*unverified* as a citation; the relation is checked in use by the 127 numerical values of MZ2 and its absence fires MZ1 under `no_hoffman`)); Cauchy's theorem and #316's exact system (as #316).
- **Context, not used as an input:** Flajolet and Salvy, *Euler sums and contour integral representations*, Experiment. Math. 7 (1998) 15–35 (verified): an Euler sum of weight w is a Q-combination of multiple zeta values of weight w. Zagier's count d₈ = 4 for the weight-8 multiple zeta values (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)) as the upper bound proved in F. Brown, *Mixed Tate motives over Z*, arXiv:1102.1312 (the arXiv listing verified; its journal reference *(unverified)*). The rank 63 of 64 found here is that count's counterpart for this relation set, not a proof that ζ(5, 3) is independent of the products (see "What the code proves").
- **Derived here:** the extended system, the ES rows for every holomorphic monomial, the 127 multiple zeta values of weight 2 … 8 as polynomials in ζ(2), ζ(3), ζ(5), ζ(7), ζ(5, 3) (exact linear algebra, each against the evaluator), the 270 closed forms of the masters, the identification of the six free ones.
- **Not re-derived, as #316 and #377:** E₀, Ω₀ … Ω₅, the lemmas of #264, the finite-part calculus.
  `notes/literature.md` holds no entry for multiple zeta values, so no priority is claimed; the entry proposed below is not applied.

## Checks and their controls

`order9_reduce.py` (parts `exact w7 num pslq table`; `--mutate=NAME`) has the checks below in the runs of record (`run_01_exact`, `run_02_num`, and `run_03_num`, which repeats `run_02_num` with PC1 repaired, A11); each can fail.

| id | check | result |
|---|---|---|
| MZ1 | the relation system through weight 8 is consistent and determined except one value at weight 8 (rank 63 of 64) | pass |
| MZ2 | 127 admissible MZVs of weight 2 … 8 against the iterated-integral evaluator | 1.44e-67 |
| TB1 … TB4 | exact tables A_n, B_n (n ≤ 8), derivative laws, values at π/2, holomorphic blocks against mpmath | ≤ 1.9e-38 |
| CONS, FULL | no relation inconsistent; with the ES rows no master of weight ≤ 8 stays free | exact |
| RES0, RES1 | the solution substituted into the 358 and the 550 relations: nonzero residuals (sympy) | 0 |
| PL8 | 74 weight-8 relations (every MV and ES row of a pure kind, one ES row per Nielsen function present; every factor f, Li₂ … Li₈, S₁₂ … S₃₂ appears) against `mp.quad` of the defining integrand at 45 digits, a code path independent of the nodes of the quadrature | 2.45e-37 (ES j = 1, f³S₂₂), bar 1e-30; 1192 s |
| W7A | **planted:** the old ring without ES reproduces #316's system (four free masters: lt³θK₂, lt⁴P₁₂, lt⁴D₃, lt⁴θC; 109 masters of weight ≤ 7 against `order8_reduce_mv2.py`) | 0 differences |
| W7B | **planted:** the old ring with ES determines all 109 masters of weight ≤ 7 and equals #316's identified closed forms (63 compared, 2 zero) | 0 differences |
| W7C | **planted:** #377's five derived weight-7 masters equal the closed forms of this code | 0 differences |
| W7D | the extended ring leaves the 109 masters of weight ≤ 7 of the old ring unchanged | 0 differences |
| W7E | the extended ring without ES leaves two weight-7 masters free and, with their ES values, reproduces #377's five | 0 differences |
| ND4, ND6 | every generator at four nodes against the direct evaluators (clcos, clsin, mp.quad) at 40 digits; K₂, ⟨1⟩, ⟨lt²⟩ at the last node against closed forms | 5.05e-41; 3.5e-121 |
| BETA | 24 Beta moments against the quadrature; seven weight-7 and 8 moments against mp.quad at 60 digits | 5.18e-119; 5.27e-58 |
| REL0, REL | every relation (358, 550) against the quadrature | 116.5 digits (IBP) |
| SOL | the 270 closed forms against the quadrature | 117.3 digits (lt⁴C²) |
| GRID | the masters on the two record grids | 117.3 digits |
| PC1 | **planted:** a weight-8 combination with coefficients of height 3.5·10⁶ from no source (A11) found in the basis, same function and budget | found at 97 digits (`run_03_num`) |
| PS:name, PS | each free weight-8 master found, equal to the derivation, fails in the perturbed basis, fails without ζ(5, 3) | 6 of 6 |
| ZW | ζ(5, 3) enters no master of weight ≤ 7 and 98 of the 124 of weight 8 | exact |

PSLQ budget: d = (digits the masters on the two grids agree to) − 20 = 97, tolerance 10^−87, height bound 10¹²; a relation counts as found when (n + 1)log₁₀(2H + 1) + 1 + 30 < d. The quadrature has about 118 digits (the tail cutoff limits it); `masters_145` and `masters_150` are two grids that differ in node count, panel width and cutoff (10880 and 10368 nodes, 242 s and 239 s).
The perturbed basis replaces ζ(5, 3) by ζ(5, 3) + √2·10⁻³.

**Controls: 23 mutations of record, 23 on target, and the nominal run (`base`) fires nothing** (`ctl_*`, `ctl_summary_01.txt`, `order9_reduce_output.txt` last section; the declared sets are in raw `declared_sets.json`, committed before the runs of record and not changed). On target means every check of the declared set fires and the run exits 1 with an empty stderr; other checks may fire as well (`also_fired` in the summary: a wrong relation also makes CONS or PL8 fail).

| mutation (what it breaks) | declared to fire |
|---|---|
| `der_P22`, `der_Q14` (the tabulated derivative of P₂₂ replaced by 2K₂, of Q₁₄ doubled) | TB2 |
| `val_P22`, `val_P23` (a wrong tabulated value of P₂₂ or P₂₃) | TB3 |
| `ab_B4`, `ab_eta` (the sign of a term in the polynomial B₄ or A₇ of the table) | TB1, TB4 |
| `mean` (the mean value of L₃ shifted by ζ(3)/8) | PL8 |
| `beta` (the Beta moment (0, 3) shifted by ζ(3)/8) | W7A |
| `ibp` (the boundary term of the third integration by parts shifted by π²ζ(3)/5) | CONS |
| `es_f_sign` (a sign in the row of f), `es_rho_h5` (the j = 5 row of the ρ sum dropped), `es_G` (the G coefficient at k = 3 doubled) | W7B |
| `es_S22` (an extra 1 in the word of S₂,₂) | PL8 |
| `no_hoffman` (Hoffman's relation omitted), `shuffle_drop` (a shuffle term dropped), `stuffle_diag` (the stuffle diagonal term dropped), `hoffman_sign` (a sign in Hoffman's relation) | MZ1 |
| `mid_split` (the split point of the iterated-integral evaluator moved to 0.6) | MZ2 |
| `sol_perturb` (one weight-8 master's solution perturbed in each system) | RES0, RES1 |
| `nd_G6`, `nd_S22` (the sign of G₆ or S₂,₂ at the nodes) | ND4, REL, SOL |
| `pslq_value` (the input shifted by 10^−48), `pslq_noz53` (ζ(5, 3) dropped from the basis) | PS |

The two PSLQ controls were repeated after A11 (`ctl03_*`, 2 of 2 on target).

## Defects and discrepancies

- **A1 and A11. PC1 used #315's numbers; repaired.** The planted PSLQ control first used −413696 (#315's coefficient of ζ(5, 3)), replaced by −387331 before any run of record, and I wrote that the other coefficients were arbitrary and none from #315. **That was wrong:** 13791394/2835, 226048 and 6190080 of the planted π⁸, π²ζ(3)², ζ(3)ζ(5) terms are #315's (the issue text quoted f₈ in full), so a #315 number did enter a check before criterion F. Found while making F. PC1 tests only that PSLQ finds a planted relation of this height; no derived value, closed form, identification or other check uses the planted coefficients. The coefficients are now (4818371/1575, −90419/7, 3517043, −387331)/10⁴ from no source (commit f73d047, three lines); `run_03_num` (16 checks PASS, PC1 found at 97 digits, table and stats equal run_02's byte for byte) and the two PSLQ controls (`ctl03_*`, 2 of 2 on target) were repeated. The logs of `run_02_num` and `ctl_pslq_*` still show the old numbers.
- **A2. PSLQ budget.** The first PSLQ development runs set d to the working precision (125 digits) while the quadrature has 118; three of the six masters were not found. The rule above (d = digits of agreement − 20) and the second record grid were added after seeing this. All six are found.
- **A3. W7E.** I expected the extended ring without ES to determine some of #377's weight-7 masters; it determines none by itself and leaves two free. The expectation was wrong; the check now compares all five after substituting the two free masters' ES values.
- **A5. Crashes under mutation** in the development runs (an inconsistent relation set raised `RuntimeError`, masters left free raised `IndexError`) fixed in the driver so that CONS and W7A … W7E fail instead; the eight jobs were rerun (`devB`).
- **A8 … A10. Queue mistakes**, all in development or around the records: a duplicate queue started and stopped after seconds; a queue script that ran the default lists when I had emptied them (`${VAR:-default}` treats an empty value as unset); a second development queue still running when the records started, which rewrote two development logs (restored from the raw commit) and ran for a while beside the records, so three of my processes ran at once for about a minute. No record log was affected.
- **Mutations of #377 not implemented here** (the hooks are in `order8_masters.py`, not imported): `conv_stuffle`, `beta_sign`, `an_*`, `rho_h3`, `G_coef`, `mv_coef`, `xr_term`, `assemble_third`, `zeta_closed`. The mutation set here covers the steps of this code (23 mutations).
- **Task text.** It lists "Li₈, ζ(8) and the weight-4 and 5 holomorphic generators"; ζ(8) is a rational multiple of π⁸ and needs no generator, so the constants are π, ζ(3), ζ(5), ζ(7), ζ(5, 3). It asks for PSLQ with "ζ(6, 2) if it stays free": it does not, ζ(6, 2) is a combination of ζ(5, 3) and products (`zeta62_01.log`).
- **#377's ES check not repeated.** #377 checked each Euler sum against partial sums of its definition; here every master's closed form is checked against a quadrature of the definition (SOL, REL), a path that shares nothing with the Euler-sum route, at 117 digits instead of 10 … 18.
- **Shared machinery.** The ES rows and the MZV relations use one stuffle function and one shuffle function (`order8_masters_mzv.py`, tested by MZ1 and MZ2). The quadrature shares with the exact side only the encoding of ζ(5, 3) and the other S_{n,p}(1) values (the iterated-integral evaluator), checked by ND4, ND6 and TB1 … TB4 against mpmath. #316's system (`order8_reduce_mv2.py`) and #377's masters are inputs to the planted weight-7 checks only.

## What the code proves, and what it assumes

*Checked symbolically* (exact rationals, sympy residual 0): the solution of the relation system through weight 8 and its consistency (CONS, FULL, RES0, RES1), the closed forms of the 127 MZVs given the relations (MZ1), the reproduction of #316's weight-7 reduction (W7A … W7E).
*Numerical evidence*: MZ2, TB1 … TB4, PL8, ND4, ND6, BETA, REL, SOL, GRID (against quadrature at 117 digits; the weakest is a statement about 118 digits, not a rigorous enclosure).
*Identified* (PSLQ): the six free weight-8 masters in the basis π × (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3)) at 97 digits, equal to the derivation. An identification at 97 digits with a height bound of 10¹² is evidence, not a proof; the derivation is what carries the claim.
*Conjecture*: that ζ(5, 3) is not a rational combination of the other three weight-8 constants (Zagier's d₈ = 4); this is open. "PSLQ fails without ζ(5, 3)" is a statement at 97 digits and height 10¹².
*Assumed facts*, named: the stuffle and shuffle products, duality and Hoffman's relation are true as stated (generated by the code; MZ1 and MZ2 test the whole system, since a wrong relation set would not reproduce 127 values to 67 digits); the Beta integral and the exchange of sum and integral on |z| = 1 (as #377: checked by the quadrature of the rows, REL and SOL at 117 digits, not proved); #316's inputs (E₀, Ω₀ … Ω₅, the lemmas of #264, the finite-part calculus, Cauchy's theorem).
**This is a computer-assisted derivation. It has had no independent review.** The rank of the relation system shows that the values follow from the relations, not that the relations are all there are; nothing here depends on that.

## Criterion F: the comparison with #315 (declared in the raw README first, made last)

Made after the controls of record were final (raw commit 85677273) and after `omega7.md` of #315 (`wip/i315-omega7`, a04a7a3) was read for the first time in this task. The issue text had quoted #315's f₈ from the start: A11 records where that reached a check and the repair. No derived value, closed form or identification depends on it.
This task reduces no G₉ (that is #379), so it computes no f₈ and compares no value with it. The comparison is qualitative.

| | #315 (`omega7.md`) | this task |
|---|---|---|
| first place ζ(5, 3) is needed | f₈, the weight-8 constants of Ω₇ (from G₉), "enters first at k = 8" | the masters of integrand weight 8, those of G₉; none of weight ≤ 7 |
| constants of weight 8 | π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5, 3) (F1) | the same four |
| without ζ(5, 3) | F7m (14 constants, height 10¹⁶): not found | each of the six free masters: not found (97 digits, height 10¹²) |
| ζ(6, 2) | ZV4 finds a relation of ζ(6, 2) with the four | ζ(6, 2) = 2ζ(3)ζ(5) − (42/125)ζ(2)⁴ − (2/5)ζ(5, 3), exact (`zeta62_01.log`) |
| coefficient of ζ(5, 3) | −413696 = −2¹²·101, in f₈ | 98 masters of weight 8 carry it, c from −81/10 to 81/5 (46 negative, 52 positive) |

- **F1: met.** ζ(5, 3) is first needed at integrand weight 8, the weight of the masters of G₉, in the place #315 finds it in f₈. The two statements are about different objects (the masters of the matching integral here, f₈ there), and both rest on PSLQ failing without it at the stated heights and digits. They are consistent; neither implies the other.
- **F2: laid beside, no claim.** `f2_02.log` (`order9_reduce_f2.py`) lists the 98 coefficients c of πζ(5, 3) with their prime factors. Their denominators divide 2^a·3^b·5^c; the numerators have 18 distinct values, the largest 117 = 3²·13; no numerator prime exceeds 41; **none is divisible by 101**; the 2-adic valuations run from −4 to 1, against 12 for f₈'s −2¹²·101.
  A prime 101, and the power 2¹², cannot come from one master's coefficient. They would come from the coefficients with which G₉'s reduction weights the masters and from the sums of products of those: that is #379's reduction, not done here. Nothing in the list contradicts #315's coefficient or predicts it.
- **Discrepancy with #315: none found.** #315's recommended task 2 (which master produces ζ(5, 3)) now has its first input, the table of all masters of weight ≤ 8 with their ζ(5, 3) coefficients.

## Proposed text (not applied)

Not applied. The coordinator decides.

- **`omega7.md` (#315), "What it is not".** Add: "#378 derives the 270 masters of weight ≤ 8 in π, ζ(3), ζ(5), ζ(7), ζ(5, 3); ζ(5, 3) is in 98 of the 124 masters of weight 8 and in none of weight ≤ 7. How it reaches Ω₇ is the reduction of G₉ (#379), not done."
  In its task 2, "Depends on #316 and #264" gains "#378 (the masters of weight 8)".
- **Paper III (#210).** One sentence for the computations section: "The masters of the order-9 matching integral of integrand weight ≤ 8 reduce, by the relations of #316 and an Euler-sum closure, to π, ζ(3), ζ(5), ζ(7) and the double zeta value ζ(5, 3) (*certified* by exact linear algebra over Q, with the 270 closed forms agreeing with a quadrature of their definitions to 117 digits); ζ(5, 3) first enters at weight 8." Say *conditional* on the stuffle, shuffle, duality and Hoffman relations as stated in the literature (references verified before use, see below). Do not call ζ(5, 3) independent of the products: that is Zagier's conjecture.
- **`notes/literature.md`, a new entry "Multiple zeta values, relations through weight 8"** (the file has none). Proposed text:

  > **Multiple zeta values (stuffle, shuffle, duality, Hoffman's relation).** J. M. Borwein, D. M. Bradley, D. J. Broadhurst, P. Lisoněk, *Special values of multiple polylogarithms*, Trans. Amer. Math. Soc. 353 (2001) 907–941, arXiv:math/9910045 (bibliographic data verified; statements not yet read in this project). M. E. Hoffman, *Multiple harmonic series*, Pacific J. Math. 152 (1992) 275–290 (existence and pages verified; the form of the relation not yet read: *unverified*). P. Flajolet, B. Salvy, *Euler sums and contour integral representations*, Experiment. Math. 7 (1998) 15–35 (verified): an Euler sum is a Q-combination of multiple zeta values. F. Brown, *Mixed Tate motives over Z*, arXiv:1102.1312 (listing verified; journal reference *unverified*): the upper bound d_w for the dimension of the weight-w multiple zeta values; that ζ(5, 3) is independent of the products of single zetas and π is the conjecture that d₈ = 4.
  > Used by #378 for the 127 multiple zeta values of weight ≤ 8 as polynomials in ζ(2), ζ(3), ζ(5), ζ(7), ζ(5, 3), by exact linear algebra on the relations as generated by code and checked against evaluators (MZ1, MZ2). Does not contain: any of the masters of the matching integral, or the place ζ(5, 3) enters. No novelty is claimed for the table of the 127 values; it is a standard computation whose output was not compared with a published table in this task (recommended task 3).

## Recommended tasks

1. **G₉ for #379.** What: reduce G₉ with the extended system (`order9_reduce_mv.py`, the chain and integrations by parts of `order8_reduce_ibp.py` extended by one order) and substitute the 270 derived masters (`table_270.json`); no master is left to identify. Why: it makes Ω₇ derived as Ω₆ now is. Acceptance: the substitution leaves no free symbol, the result equals an independent quadrature of G₉'s matching integral to at least 60 digits, and a control per step fires. The comparison with #315's Ω₇ is declared first and made last. Depends on this issue.
2. **An independent review of the weight-8 derivation** (AGENTS.md asks for one before the claim is relied on). What: re-derive five of the six free masters (one of each ES-route family) by a route that shares neither the relation solver nor `order8_masters_mzv.py`: Flajolet–Salvy contour integrals, or a published table of multiple zeta values of weight 8 (reference verified first). Why: the code's checks share one stuffle function; a second route checks the ζ(5, 3) coefficients, not only their agreement with a quadrature. Acceptance: five coefficients of ζ(5, 3) in the table above reproduced symbolically, with a control that breaks one relation. Depends on this issue.
3. **Read, not recall, the sources of the two unverified citations.** What: read Hoffman's 1992 paper for the form of the relation, and the statements of BBBL 2001 used (stuffle, shuffle, duality), and write both into `notes/literature.md` with what they do and do not contain (the entry proposed below). Why: the note's status line for these relations is *unverified* as a citation. Acceptance: the relation of `order8_masters_mzv.py`'s `hoffman` equals the paper's, or the difference is reported. Independent of the others.
4. **Trace the two weight-7 masters the extended ring determines.** What: find which relations of the added generators fix lt³θK₂ and lt⁴P₁₂ from lt⁴D₃ and lt⁴θC (W7A, W7E). Why: it would make the weight-7 reduction of #316 shorter by two masters even without Euler sums. Acceptance: the relation written by hand and checked by sympy. Low priority.


## Files

- `order9_reduce.py` (the driver, the checks, `--mutate=NAME`, `--out=FILE`, `--stats=FILE`), `order9_reduce_mv.py` (the exact system: generators, tables, Beta, mean value, integrations by parts), `order9_reduce_es.py` (the Euler-sum rows), `order9_reduce_mzv.py` (the multiple zeta values of weight ≤ 8), `order9_reduce_num.py` (the quadrature of the masters), `order9_reduce_factor.py` (prime factors of the ζ(5, 3) coefficients), `order9_reduce_zeta62.py` (the double zeta values of weight 8), `order9_reduce_f2.py` (the listing of criterion F2), `order9_reduce_output.txt` (the runs of record, then the controls' summary).
  The commands run as written from `notes/wormhole_largeD` with the project's `.venv` (mpmath, sympy), the raw clone beside the checkout. The quadratures: `python3 order9_reduce_num.py values --grid=80,1,4,34,145 --out=masters_145.json` and `--grid=96,1,3,36,150 --out=masters_150.json` (about 4 min each on a loaded M5); then `python3 order9_reduce.py exact w7 --nq=45` (about 25 min, PL8 dominates), `python3 order9_reduce.py num pslq table --masters=masters_145.json --masters2=masters_150.json --digits=100 --out=table_270.json --stats=stats_270.json` and, for a control, `python3 order9_reduce.py exact w7 --nq=20 --mutate=der_P22`. The exact commands, paths and exit codes of the runs of record are in the raw README.
- Raw: `negative-mass-raw/I378-mac`: README (criteria, amendments, declared sets), `masters_145.*`, `masters_150.*`, `run_01_exact.*`, `run_02_num.*`, `run_03_num.*` and `ctl03_*` (A11's repetition, `run_03.sh`), `ctl_*` (controls), `ctl_summary_01.txt`, `table_270.json` (the 270 derived masters), `stats_270.json`, `factor_01.log`, `zeta62_01.log`, `f2_02.log`, `table_270_run03.json`, `digits_per_master.svg` with `graph_digits.py` and the vendored `data_graphs.py`, `ctl_queue.sh`, `ctl_summary.py`, `declared_sets.json`, `dev*` (development runs, not of record).


