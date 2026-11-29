# #316: G₈ reduced by hand to masters of weight 7, and Ω₆ and f₇ from the reduction

Status: Ω₆ and f₇ come out of the reduction of G₈ **term by term equal to #282's identified closed forms** (24 and 9 rational coefficients) and equal to 130 digits (X1, `order8_reduce_output.txt`). The reduction is *checked symbolically* or numerically at every step. It is **derived**
except for four masters of weight 7 that are *identified* (PSLQ, 100 digits, bases of three constants): ⟨lt⁴D₃⟩, ⟨lt⁴θC⟩, ⟨lt³θK₂⟩, ⟨lt²CK₂⟩. They enter only the coefficients of π⁴ζ(3), π²ζ(5) and ζ(7) in Ω₆; the other 21 terms of Ω₆ have no PSLQ anywhere in their chain.
The inputs that are not re-derived here: README.md's order equations (E0), the closed forms of Y₀ … Y₃, L₀ … L₃ and of Ω₀ … Ω₅ (#26, #208, #220, #263), and the proofs of the L and Y rules at the hypotheses G₂ … G₇ = 0 and Ω₀, Ω₁ at their roots (#264).
No #282 number or relation was an input; the comparison is the last check (criterion X1, declared in the raw README before the first assembly). No sentence here claims novelty; the prior work used is #26, #208, #209, #220, #263, #264, #282, the Beta function, Cauchy's mean-value theorem and Clausen functions.
Raw folder `negative-mass-raw/I316-mac` (README first). Every number is in `order8_reduce_output.txt` (the runs of record) unless it names another raw file.

## Result

| step | what | check | result (nominal grid N = 40, w = 1/2, V = 18, 100 digits) |
|---|---|---|---|
| E1 at k = 8 | G₈ = ∫[4L₇ + 2(F₇ − L₇) + 2(S₈ − Ω₇)/S] | E1_8 | 49.2 … 50.0 digits |
| L rule at m = 7, 6, 5, 4 | ∫αL_m = −2∫P h_m/S, P′ = αu, P(0) = 0 | XS, BND, R_L*, S_L* | residual 0; 42.7 … 50.2 digits |
| Y rule at m = 7, 6, 5, 4 | ∫βY_m = −2∫uW F_{m−1}, W′ = β, W(π/2) = 0 | XS, BND, R_Y*, S_Y* | residual 0; 42.7 … 50.7 digits |
| closed forms | Y₀ … Y₃, L₀ … L₃ against the hierarchy | CF | 34.2 … 100.7 digits |
| integrand | Laurent polynomial in u, 171 monomials | RD1 | 49.1 digits against the unreduced sum |
| 99 integrations by parts | removal of u^e, 1/u^n; ΣB[F] = 0 | RD2, RD3, RD4 | I_final + ΣdF − I = 0; 40 u-free monomials; series 32.4 digits |
| numerical identity | ∫I = ΣB[F] + ∫I_final | RD6 | 30.4 digits; slope −4π exact |
| N₂ and its constant | N₂ = Ñ₂ + c₀, coefficient of c₀ is Q = 0 | C0 | Q = 0 (sympy) |
| masters | 40 monomials: PSLQ closed forms against quadrature | RD5, PQ | 116.8 digits at 145 |
| IBP among masters | 44 relations, 20 independent masters | REL | 99.0 / 130.0 digits |
| exact relations | Beta, mean value, IBP: 105 masters of weight ≤ 7 | MVR | 118.2 digits; 4 free |
| Ω₆ | from the reduction | RD7, X1, X1b | 49.0 digits against this grid's Ω₆; exact equality with #282's closed form |
| ln 2 | f₇ free of ln 2 | LN2 | d f₇/d ln 2 = 0 (sympy) |

- **Ω₆** = 3672259.162594390489657859369620626570276236684090990352394926781482389956927483434947129858452968847371327… from the reduction (the closed form below at 125 digits) and f₇ below, in the monomials of ln 2, π, ζ(3), ζ(5), ζ(7).
  Ω₆ equals #282's 24-term closed form coefficient by coefficient (`X1`: difference 0 for Ω₆ and for f₇), and to 130 digits.
- **f₇** = (7656704/2835)π⁶ + (328672/45)π⁴ζ(3) − (74752/5)π⁴ + 30720π²ζ(3) − 2176π²ζ(5) + 36864ζ(3)² + 565248ζ(3) − 307200ζ(5) + 974336ζ(7), free of ln 2 (LN2), with Ω₀ … Ω₅ at their closed forms.
- **Weights.** The chain is mechanical once the primitives are found: they are found in the ring of lt = ln(2 cos θ), u, 1/u, θ, C, D₃, K₂, K₃ with **one new generator, N₂ = ∫K₂** (N₂′ = K₂). Levels 7 and 6 repeat E2/E3 and E4 of #263 (P₇ = −4 ln cos θ, α₅ = g₄ one level up);
  levels 5 and 4 are E2W/E5 and the new steps: P₅ has 24 terms, W₅ 42, P₄ 77, W₄ 124 (the generators of each are in the output, `show`). The constants W(π/2) are −4π(Ω₁ − 2π²/3 − 8 ln²2) at level 5, as #264 found, and the corresponding combinations of Ω₀ … Ω₂ and ζ(3) at level 4; they vanish at the roots.

## The chain

E1 at k = 8 (E1, E2 at m = 7 and E3 at m = 7 combined) is a functional Σ_m ∫(α_m L_m + β_m Y_m)dθ with α₇ = 4, α_{7−j} = 2l^j/j!, β_j = 2c_{8−j}/S, β₀ = 2(c₈ − Ω₇)/S, l = −2 ln cos θ, and c_m/S in Laurent form in u (1/S = 1 + u⁻², 1/(RS) = u⁻²: TB).
The two rules are #264's Lemma L and Lemma Y, level by level, L rule first (it feeds Y_m): α_{m−1} += −2P, β_j += −2P c_{m−j}/S (j < m), β_m += −P/S; α_{m−1−j} += −2uW l^j/j! (j < m). The primitive of each weight is found by a linear ansatz over the monomials of the ring (exact, over Q; the parameters ln 2, π, ζ(3), …, Ω_i ride as coefficients).
Hypotheses: G₄ … G₇ = 0 for the L rule at m = 7 … 4 (L_m cot θ → 0), Ω₀ and Ω₁ at their roots for W(π/2) = 0. The orders at both ends are checked from series of the generators (`order8_reduce_fp.py`, RD4): P = O(θ²) and no pole at π/2, W = O(1/θ) and W = O(x lⁿ).
Levels 7 … 4 leave Y₀ … Y₃, L₀ … L₃ with closed forms. With S = u²/(1 + u²) in L₃ and Ω₀ … Ω₅ at their closed forms the integrand is a Laurent polynomial in u (exact division by 1 + u², `assemble`), with u⁻² … u² and weights up to 8 (171 monomials in 8 generators; RD1).

## The finite-part integrations by parts

`Red.remove_u` applies, in this order, I ← I − dF for F = u^{e−1}M/(e − 1) (e ≥ 2, highest power of lt first), F = −lt^{a+1}M_r/(a + 1) (u¹), F = −u^{−(n−1)}M/(n − 1) (u^{−n}, n ≥ 2). 99 steps remove every u and 1/u; **no 1/u¹ term is left and ΣB[F] = 0** (B[F] = FP F(π/2) − FP F(0) from series; symbolic).
I_final has 40 monomials lt^a θ^j C^c D₃^d K₂^k K₃^m N₂^n of weight ≤ 7 and even parity (the integrand is even under θ → −θ). RD2 is the identity in the ring; RD6 the numerical one.
The N₂ terms are N₂·p(lt) with p cubic; N₂ = Ñ₂ + c₀ with Ñ₂ = (π²/24)θ² − Σα_n cos 2nθ/(4n²) and c₀ = Jn₂ − π⁴/160 = −0.19286537158998382837582916112 an alternating constant (it carries Li₄(½)); **the coefficient of c₀ is Σ c_k J̃_k = 0 exactly (C0)**, so only Ñ₂, which has a non-alternating series, enters.

## The masters

- **Beta function.** ⟨lt^n θ^{2j}⟩ = (−1)^j n!(2j)![bⁿa^{2j}] (π/2)Γ(b + 1)/(Γ(1 + (b + a)/2)Γ(1 + (b − a)/2)) (from ∫(2cos θ)^b cos aθ dθ), exactly; J̃_n = ⟨lt^n⟩ for n ≤ 7 (BETA: equal to the PSLQ closed forms).
- **Mean values.** For f = ln(1 + z) = lt + iθ, L_n = Li_n(−z) = A_n + iB_n, S₁₂ = S_{1,2}(−z) = P₁₂ + i(K₂ − θ³/3), S₁₃ = S_{1,3}(−z) = P₁₃ + iQ₁₃ (z = e^{2iθ}, |z| = 1), Cauchy gives ⟨Re H⟩ = 0 for every holomorphic monomial H of weight ≤ 7 in f, L₂ … L₇, S₁₂, S₁₃ (they vanish at z = 0).
  The real parts are polynomials in θ for Re L_{even}, Im L_{odd}; the others are the generators C = −B₂, D₃, D₄, … (K₃ = −3Q₁₃ + (3/2)θ²C − (3/2)θD₃ + (3/4)D₄). The relations hold to 1e-99 on the 119-digit quadrature.
- **IBP.** ⟨F′⟩ = B[F] for the odd lt-free monomials F of weight ≤ 8 (44 for the K-free system without N₂; the constants F(π/2) are products of π/2, 7ζ(3)/4, ζ(5), ζ(7), π³/24, π⁴/160, …).
- Solved weight by weight, exactly (sympy): **105 masters of weight ≤ 7 are determined except four of weight 7**: ⟨lt⁴D₃⟩, ⟨lt⁴θC⟩, ⟨lt³θK₂⟩ and ⟨lt⁴P₁₂⟩ (P₁₂ = Re S_{1,2}(−z)). 54 of the 78 even monomials of the data are determined outright and agree with the quadrature (145 digits) to 118.2 digits.
  Among them are #263's and #264's ⟨lt²C²⟩ = π(¾ζ(3)² − (95/96)ζ(6)), ⟨lt³D₃⟩ = π((9/16)ζ(3)² − (11/4)ζ(6)), ⟨lt²D₃⟩, ⟨lt²θ²⟩ = 11π⁵/1440 and ⟨K₂²⟩ (through ⟨lt²θK₂⟩ = 23π⁷/181440 + 3πζ(3)²/16): these come out here from the mean-value theorem, the Beta function and IBP with no Euler sum. (Not a claim that they are new; #263 and #264 derived them with Euler sums and PSLQ.)
- **Derived (#377); PSLQ had found the same closed forms:** ⟨lt⁴D₃⟩ = π(−43π⁴ζ(3) + 48π²ζ(5) + 7560ζ(7))/384, ⟨lt⁴θC⟩ = π(−43π⁴ζ(3) − 20π²ζ(5) + 5400ζ(7))/320, ⟨lt³θK₂⟩ = π(−16π⁴ζ(3) + 48π²ζ(5) + 837ζ(7))/384, ⟨lt²CK₂⟩ = π(−19π⁴ζ(3) + 120π²ζ(5) + 1050ζ(7))/960
  (PSLQ at 100 digits in π × {π⁴ζ(3), π²ζ(5), ζ(7)}; each holds against the 145-digit quadrature to ≥ 116 digits). ⟨lt⁴P₁₂⟩ then follows from the relation that contains ⟨lt²CK₂⟩.
- With the four as symbols, Ω₆ = Ω₆^{derived} + (98304 F₃ − 24576 F₄ + (69632/3) F₁ − 147456 F₂)/π; the derived part has the coefficients −56512/15 π⁴ζ(3), −70528/3 π²ζ(5), 2618624ζ(7) in place of #282's 328672/45, −2176, 974336, so the identified masters supply 498208/45 π⁴ζ(3), 64000/3 π²ζ(5) and −1644288ζ(7).
- All 40 monomials of I_final were also identified one by one by PSLQ (the route of RD5/RD7/X1): 38 nonzero, 2 zero (⟨lt⟩, ⟨lt C²⟩), every closed form against the 145-digit quadrature to 116.8 digits. That route needs no relation and gives the same Ω₆.

## What each status word covers

*Checked symbolically*: TB, XS, BND, RD2, RD3, C0, LN2, BETA, the exact relations (MVR solves a consistent system: the controls make it inconsistent), X1. *Numerical evidence*: E1_8 … S_Y4, CF, RD1, RD4 … RD7, REL, the agreement of the derived masters with the quadrature, PQ.
*Identified*: the four masters above (and, in the second route, every master). *Derived*: Ω₆ except the weight-7 part supplied by the four. *Not re-derived here*: E0, the closed forms Y₀ … L₃ and Ω₀ … Ω₅, the lemmas of #264 (their hypotheses are those of #264), FP calculus (as #264 §8), Cauchy's theorem for the boundary values (log singularity at z = −1 is integrable; proved by integrating over |z| = r < 1 and r → 1, not written out here).
Ω₆ is derived: the four weight-7 masters are derived by Euler sums reduced by exact linear algebra on relations among multiple zeta values (#377, [`omega6_masters.md`](omega6_masters.md)), equal to the identified closed forms coefficient by coefficient, with the inputs listed above as not re-derived. The coordinator's review checked the four by an own quadrature to 1e-29 (`I377-mac-review`).

## Controls

`order8_reduce.py --cgrid` (N 24, w 1, V 12, 60 digits: about 22 digits; bars 12) with one step broken on purpose (`--mutate=NAME`). Each check has a mutation that fires it; the set of checks that fire for each of the 33 mutations was declared in the raw README (amendment A1) from development runs before the controls of record ran.
**34 controls of record (33 mutations and the nominal run on the control grid): 34 on target** (`order8_reduce_output.txt`, last section; the set of FAIL lines equals the declared set, exit status 1, no stderr). The groups: stage A 19 (`e1_sign`, `l7_alpha`, `cS_drop`; `P`/`W` at levels 7 … 4 with a constant or a dropped term), stage B and C 14
(`cf_Y3`, `cf_L3`, `rd_B`, `rd_step`, `rd_master`, `rd_J7`, `rd_Om5`, `rd_kit`, `ln2_leak`, `rel_rhs`, `c0_N2`, `mv_beta`, `mv_mean`, `mv_ibp`), nominal 1.
- **Declared silences that are results.** `e1_sign` and `l7_alpha` leave every local rule check R_* silent: each rule is an exact identity for any weights, so only E1_8 and the cumulative S_* see a wrong E1. `rd_kit` fires only RD4: the finite parts of the C terms cancel in ΣB, as at order 7.
  `rd_J7` fires only BETA (the Beta table is a check, not an input). `mv_*` fire only MVR (the system is inconsistent at weight 3) because X1 uses the route that identifies every master. `P{m}_const` fires BND and R_L{m} but not the Y-rule checks of its own level.
- Every stage A and stage B/C mutation fires at least its own step's check; `W{m}_const` fires BND because W(π/2) ≠ 0 and then the divergent next primitive makes the functionals fail.
- The controls ran on commit 87d43eb; the script of record differs from it by the definition of `show_chain` (a `NameError` in `run_05` before the fix, kept as `run_05_nominal_NameError_show.*`).

## Defects and discrepancies

- **`run_03` (kept as `run_03_nominal_RD6_precision_leak.*`)** had RD6 fail at −0.0 digits: I had lowered the working precision to 60 inside the grid's `with` block before RD6, so the Laurent integrand (terms of size e^{324} ≈ 10¹⁴⁰) cancelled to garbage at 60 digits. Fixed (`mp.workdps(60)` around RD7), `run_04` and the runs of record pass.
- **First development controls crashed** (a mutated W with a constant has a divergent next primitive; a dropped term of P is not integrable; D₄ had no nodes): the chain now records such failures and continues, and the controls fire checks instead of tracebacks. The development runs `dev_*` are kept.
- **CF first compared every node**, including those within e^{−(l_max − l)/2} of the cutoff, where the hierarchy's tail is missing (L₁ off by 284 at l = 144); it now uses the nodes with l ≤ l_max − 8·bar.
- **The README declared 21 stage A mutations; there are 19** (3 + 16). Its stage B/C table was extended after the dev runs by amendments (REL, BETA, C0, MVR, X1b; RD5's zero masters). X1 was first evaluated in a development run (`dev_*`, after the criteria were declared and before the runs of record); the reduction was not changed in response to it, but the second derivation route (MVR) was added after that look.
- **RD5 on zero masters**: ⟨lt⟩ and ⟨lt C²⟩ are zero numerically to 1e-119 (bar 1e-85); PSLQ is not run on them.
- **Shared machinery.** The hierarchy, the table of c_m and PanelK are order8.py's; the chain, the primitives, the IBP and the relations share only the generators' definitions with them. The independent check of Ω₆ is the closed form of #282 (X1), which was not an input.
- **Loaded machine**: all runs at nice 10 with at most two processes; times are in the logs.

## Recommended tasks

1. **Derive the four weight-7 masters by Euler sums** (⟨lt⁴D₃⟩, ⟨lt⁴θC⟩, ⟨lt³θK₂⟩, ⟨lt²CK₂⟩), which would make Ω₆ derived modulo classical Euler sums as Ω₅ is. What: ⟨(2cos θ)^b Re g⟩ = (π/2)G(b)Σ_n (−1)ⁿg_n (−b/2)_n/(1 + b/2)_n for g = L₃, f L₂, S₁₂, f S₁₂ (g_n the Taylor coefficients), expand to b⁴; sums of H_{n−1}^{(j)}-products over n^p of weight 7 (ζ(7), ζ(2)ζ(5), ζ(3)ζ(4)).
   Acceptance: each Euler sum against its closed form to 30 digits, the four masters equal the identified ones to 100 digits, a control per step. Depends on this issue.
2. **The same relation system at weight 8 for #315** (where ζ(5,3) enters f₈): the free masters at weight 8 are the candidates. What: extend `order8_reduce_mv2.py` to weight 8 (Li₈, ζ(8)), list the masters it leaves free, evaluate each against PSLQ in a basis with ζ(5,3). Acceptance: the list of free masters, PSLQ with a perturbed-basis control. Depends on this issue; #315.
3. **Make `order8_reduce_ibp.py`'s Ω₇ step**: the chain, the integrand and the 99 steps for G₉ cost seconds; only the masters of weight 8 are new.

## Proposed text (not applied)

- **omega6.md, status line.** Replace "it is a *conjecture* until a by-hand reduction meets it, and **no by-hand reduction of G₈ is attempted here**" by: "the closed form of Ω₆ and f₇ are reproduced term by term and to 130 digits by a by-hand reduction of G₈ (#316, `omega6_reduction.md`), *derived* except for four weight-7 masters that are *identified* (they enter the coefficients of π⁴ζ(3), π²ζ(5), ζ(7))".
- **README.md, Result.** Ω₆'s status: "computed (two grids, 430.8 digits), and reproduced by a by-hand reduction of G₈ (#316): derived except the weight-7 part, which rests on four identified masters". Limits: unchanged otherwise (Ω₇ is an estimate).
- **Paper III (#210).** The eighth term can be quoted as computed, with the closed form reproduced by a reduction of G₈ that uses E1 … E5 generalised level by level, one new generator N₂ = ∫K₂, 99 integrations by parts, and the masters from the Beta function, mean values of holomorphic monomials and IBP; four weight-7 masters are identified numerically.
  "How this work was done": the closed forms and checks were done by a language model with sympy and mpmath, as AGENTS.md asks.

## Files

- `order8_reduce.py` (parts `sym show rules stageA cf rd4 reduce masters rel x1`; `--cgrid`, `--mutate=NAME`), `order8_reduce_chain.py` (E1 and the rules, the ansatz integrator), `order8_reduce_fp.py` (series of the generators at the two ends, B[F]), `order8_reduce_ibp.py` (the ring, the integrand, the 99 steps),
  `order8_reduce_num.py` (nodes and hierarchy), `order8_reduce_masters.py` (quadrature and PSLQ of the masters), `order8_reduce_rel.py` (IBP among masters), `order8_reduce_mv2.py` (Beta, mean values, IBP: the exact system), `order8_reduce_mvr.py` (the translation to I_final), `order8_reduce_output.txt`.
  The commands run as written from `notes/wormhole_largeD` with the project's `.venv` (mpmath, sympy), the raw clone beside the checkout: `python3 order8_reduce.py` (the nominal run, about 7 min on a loaded M5), `python3 order8_reduce.py --cgrid --mutate=P5_drop sym rules stageA` (a control, 2 min),
  and `python3 order8_reduce_masters.py values --grid=80,1,4,34,150 --wmax=7 --out=../../../negative-mass-raw/I316-mac/masters_119.json` (2 min) for the quadrature values the checks read.
- Raw: `negative-mass-raw/I316-mac`: README with the criteria and amendments, `run_*`, `dev_*`, `ctl_*`, `masters_*.json`, `ctl_queue.sh`, `ctl_summary.py`.
