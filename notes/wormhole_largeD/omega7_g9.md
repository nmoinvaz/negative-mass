# #379: G₉ reduced by hand to masters of weight 8, and Ω₇ and f₈ from the reduction

Status: Ω₇ and f₈ come out of the reduction of G₉ **term by term equal to #315's identified closed forms** (37 and 13 rational
coefficients, difference 0) and equal to #315's printed Ω₇ to its 576 decimals. The reduction is *derived* from #378's
270 masters (`table_270.json`, no PSLQ in this task). Three declared checks **failed** and are reported as failed, not
repaired: SB (as declared), C0 (as declared) and RD6 (28.5 digits against a bar of 30 on the nominal grid). SB and C0
fail because the declared form leaves the constant Jmx (and Jn2) as a free symbol; with their true values they close
exactly, post hoc, and #438 restated both with the constants at their closed forms (SB1, C0r pass). The shortfall of RD6 is the
quadrature error of the grid's cumulative end integrals amplified by u at the cutoff (#437); it is gone at 48 and 56 nodes per
panel (47.0, 56.4 digits at V 18). Follow-ups: [`omega7_g9_followups.md`](omega7_g9_followups.md).

The inputs that are not re-derived here: README.md's order equations (E0), the closed forms of Y₀ … Y₃, L₀ … L₃ and of Ω₀ … Ω₅,
#264's L and Y rules, #316's scripts (`order8_reduce*.py`, copied and extended to `omega7_g9*.py`) and #378's table of masters.
#378 states that no independent review of its weight-8 derivation has been made; nothing here is independent of it.
*Review (#476, [`review_g9_476.md`](review_g9_476.md)):* a second reduction of G₉ by separately written code, sharing none of
`order9_reduce*.py`, `omega7_g9*.py` or `order8_reduce*.py`, gives I_final equal to this note's monomial by monomial (0 of 76
differ, after three named differences of representation), the slope −4π exactly, and Ω₇ = 25545344.605398429864743722995438…
from G₉ = 0 to 46 digits. Not reviewed there: the step from the 76 monomials to the 38 masters by #378's 102 odd relations.
No #315 number was an input to the reduction. #315's `omega7.md` and `order9.py` were first opened after the runs of record
(raw README A2 says so); the comparison script was written after reading them (A3).
No sentence here claims novelty.

Raw folder `negative-mass-raw/I379-mac` (README first). Every number is in `run_01_nominal.log` unless it names another raw file.

## Result

| step | what | check | result (nominal grid N = 40, w = 1/2, V = 18, 100 digits) |
|---|---|---|---|
| E1 at k = 9 | G₉ = ∫[4L₈ + 2(F₈ − L₈) + 2(S₉ − Ω₈)/S] | E1_9 | 49.7 … 50.4 digits |
| L rule, Y rule at levels 8 … 4 | primitives P′ = αu, W′ = β | XS, BND, R_*, S_* | residual 0 for the 10 rules; 41.0 … 50.2 digits (bar 30) |
| closed forms | Y₀ … Y₃, L₀ … L₃ against the hierarchy | CF | 34.2 … 100.7 digits |
| integrand | Laurent polynomial in u | RD1 | 49.5 digits |
| 190 integrations by parts | removal of u^e, 1/u^n | RD2 | I_final + ΣdF − I = 0 exactly; 76 monomials |
| boundary terms | ΣB[F] = 0 | **SB** | **fails as declared**: 12 terms, six carry Jmx; 0 exactly with Jmx = −49π⁵/1440 (post hoc) |
| boundary terms | ΣB[F] = 0 with Jn2, Jn3, Jmx at their closed forms | SB1, SBS | 0 exactly (sympy), no free symbol; ΣB = (Jmx − Jmx\*)P, P ≠ 0 (#438) |
| constants | coefficients of Jn2, Jn3, Jnl, Jmx in the total | **C0** | **fails as declared** (Jn2, Jmx coefficients nonzero); C0c: the constants c₀, c₃ of N₂, N₃ cancel |
| constants | no Jn symbol, coefficients of c₀, c₃ zero in the total | C0r | exact (#438); #379's C0 stays failed |
| slope | d(ΣB + I_final)/dΩ₇ | RD3, RD3n | −4π exactly (true constants); 48.3 digits numerically |
| numerical identity | ∫I = ΣB + ∫I_final | **RD6** | **28.5 digits, bar 30: fails**; cause and removal by N ≥ 48: #437 (NS2: 47.02, 56.43) |
| ζ(5,3) coefficient | −413696 by three routes (I_final, masters, assembled total) | T1–T3 | exact (#439); T0's clause "rational coefficients" failed as declared, the coefficients are α·π |
| relations among masters | 102 odd lt-free relations, 60 independent; 38 of 76 monomials remain | REL0, REL | 48.7 digits |
| masters | 38 monomials against quadrature | MQ | 116.3 (N 80, 145 digits) and 110.7 (N 76) against a bar of 100 |
| Ω₇ | from the reduction against the hierarchy's own | RD7 | 48.7 digits (bar 40) |
| ln 2 | d f₈/d ln 2 = 0 | LN2 | passes (sympy) |

41 checks in the nominal run: 38 pass, 3 fail (SB, RD6, C0), exit 1. The master runs (`run_02_masters`, `run_03_masters2`)
fail the same three and pass MQ.

- **Ω₇** has 37 terms (weights 8 … 3, in ln 2, π, ζ(3), ζ(5), ζ(7), ζ(5, 3)); the line `Omega_7 =` of `run_01_nominal.log`.
  Ω₇ = 25545344.60539842986474372299543836025231…
- **f₈** = (13791394/2835)π⁸ − (33657856/945)π⁶ − (565504/9)π⁴ζ(3) + (2600960/9)π⁴ + 226048π²ζ(3)² − (2695168/3)π²ζ(3)
  + (3398656/3)π²ζ(5) + 172032ζ(3)² + 6190080ζ(3)ζ(5) − 10321920ζ(3) − 3973120ζ(5) − 413696ζ(5, 3) + 7483392ζ(7),
  free of ln 2 (LN2). The coefficient of ζ(5, 3) is −413696 = −2¹²·101.
- **Weights.** The chain needs two new weight-5 generators, NL and MX, besides #316's generators and D₄, N₃; relations
  eliminate NL and MX. After the 190 integrations by parts two primitives remain in the final form (lt⁴·N₂ and lt·θ·C·N₂).

## The chain

E1 at k = 9, then the L rule and the Y rule at levels 8 … 4, as in #316 one level higher. The true primitives are N₂ = Ñ₂ − c₀
and N₃ = Ñ₃ − c₃, with c₀, c₃ from Nielsen integrals at x = −1; they cancel in the total (C0c). The values at π/2 are
Jn2 = π⁴/240 − c₀, Jn3 = −c₃ − π²ζ(3)/16 + 105ζ(5)/128 and Jmx = −49π⁵/1440 (the table's 2⟨C²⟩ − ⟨lt⁴⟩, MQ 119.9 digits).
Hypotheses: G₄ … G₈ = 0 for the L rule (L_m cot θ → 0), Ω₀ and Ω₁ at their roots for W(π/2) = 0; the orders at both ends are
checked from series (BND, RD4).

## Failed checks

**RD6 (28.5 < 30), not repaired.** The same grid passes every check that compares the reduction with the hierarchy on that grid
(RD7 48.7, REL 48.7, RD3n 48.3). Post hoc diagnostics (`omega7_g9_diag.py`, raw `diag_01` … `diag_04`), not declared checks:

| V (N 40, w 1/2, 140 digits) | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 24 |
|---|---|---|---|---|---|---|---|---|
| RD6 digits | 5.8 | 12.0 | 20.3 | 30.5 | 41.5 | 28.4 | 11.7 | 0.0 |

The graph is `rd6_by_V.svg` (raw folder). The rise to V = 16 is consistent with the neglected tail beyond the cutoff; from V = 18 the difference grows ∝ u at the
cutoff (u ~ e^{V²/2}) with a coefficient near 1e-90, independent of the working precision (100, 140, 200, 300 digits) and
nearly of N (28.4 at N 40, 29.4 at N 60). The constants Jn2, Jn3, Jmx taken from the grid's own quadrature agree with their
closed forms to 49.5, 47.6, 49.1 digits, and RD6 with the closed forms gives the same 28.5.
*Update from #437* ([`omega7_g9_followups.md`](omega7_g9_followups.md)): from V = 18 the difference is the grid's end-integral
error, which enters Φ(θ_V) at second order and is multiplied by u ≈ e^{V²/2}. It falls with the order of the rule (RD6 at V 18:
28.4, 47.0, 56.4 at N 40, 48, 56, 140 digits) and is independent of the working precision only where it lies above the roundoff
floor dps − log10 u (29.6 at 100 digits, which is why N 60 read 29.4 at 100 digits). The independent tail is 1.2e-48 at V 18.
The planted case of #437 did not reproduce the V scan to a digit (PLANT fails). The nominal grid is unchanged and RD6 on it stays failed.
*Update from #474*: a planted shift of the grid's cumulative end integrals, run through the production quadrature at N 40,
reproduces the algebra of the recorded integrations by parts from the end values alone, to 1e-4 in log10, at V = 14 … 24, and the
quadratic dependence of the difference on the end error to 1e-3. With #437's independent end values the algebra gives RD6 = 56.4 at
V 18; the plant itself reads 46.1 there, the floor of the plant (a 1/θ² term created at θ = 0 by the constant shift), not of the grid.
#316's RD6 on the same grid (N 40, w 1/2, V 18) read 30.4 digits against the same bar of 30, one digit above it.

**SB and C0 (declared, failed).** SB sums the 190 boundary terms with Jn2, Jn3, Jnl, Jmx as free symbols and declares 0; six of the
12 terms carry Jmx. C0 declares the coefficients of the constants 0; the coefficients of Jn2 and Jmx are nonzero. Both are
declared checks of the form "the result does not depend on the constants", and the form is wrong: the constants are true
numbers with known values, and the relations hold with them. Post hoc (`omega7_g9_diag_sb.py`, raw `diag_05_sb`): with
Jmx = −49π⁵/1440 the sum of the 12 terms is 0 exactly, and RD3 (which uses the true values) gives the slope −4π with no free
symbol left. The failed forms stay failed. #438 restated both with the constants declared at their closed forms
(Jn2 = π⁴/240 − c₀, Jn3 = −c₃ − π²ζ(3)/16 + 105ζ(5)/128, Jmx = −49π⁵/1440, checked against `mp.quad` to 53.7, 61.0, 59.9 digits).
ΣB is then 0 exactly and C0r holds; ΣB = (Jmx − Jmx\*)P shows that ΣB = 0 holds at that value of Jmx only.

## Controls

46 runs on the coarse grid (24 on stage A, 22 on stages B and C, the two bases). **All 46 fired exactly their declared sets**
(`ctl_summary_02.log`), `baseA` exit 0 with nothing failing and `baseC` failing {C0, SB}, as declared. The sets were declared
from development runs before the runs of record (raw README A1). Step F has three mutations of its own (below).

## Step F: the comparison with #315

Made last. `omega7_g9_stepF.py` parses Ω₇ and f₈ from the run log and from #315's `omega7.md` (a04a7a3) and subtracts monomial
by monomial: **Ω₇ 37 of 37 coefficients equal, f₈ 13 of 13, difference 0**, and the coefficient of ζ(5, 3) is −413696 =
−2¹²·101 as in #315. `omega7_g9_stepF_num.py` evaluates the reduction's Ω₇ at 200 and 570 digits against #315's printed
value (576 decimals, `order9_output.txt`): 215.7 digits (200-digit evaluation, bar 195) and 585.2 digits (570, bar 565), the latter
limited by the printed decimals. The numeric comparison also fixes the convention of ζ(5, 3): evaluated as ζ(3, 5) it agrees to
2.6 digits. #315's own agreement with its grids is 593 digits.

Three mutations of the symbolic comparison (`--mutate=md_coeff|md_drop|log_coeff`) each fire, exit 1 with the differing monomial and both
coefficients printed: #315's ζ(5, 3) coefficient raised by 1 (both displays differ, 2 monomials), a term of #315's Ω₇ display
dropped (1 monomial), the reduction's coefficient lowered by 1 (1 monomial). The base run exits 0 (`stepF_06_*`). The numeric script has `--mutate=shift|z53conv`, both exit 1 (147.4 and 2.6 digits;
`stepF_07_*`).

What the two share: the order equations E0 and the lower-order Ω_j as inputs (#315's use of them was not traced here). What they do not share:
#315 reaches Ω₇ by PSLQ on grid values at 560 digits; this reduction substitutes derived masters in a by-hand chain and uses
no PSLQ. The six weight-8 masters #378 left free without Euler sums enter through its table, derived there with #377's
Euler-sum rows and identified there by PSLQ at 97 digits as a cross-check.

## Proposed text (not applied)

For Paper III's "Computations and checks": *"The closed form of Ω₇ was also obtained by reducing the matched-expansion equation
at ninth order by hand to 38 masters of weight at most 8, with the masters taken from a table derived by Euler sums; it equals
the closed form identified by PSLQ term by term. The reduction's check of the identity between the integral and the sum of its
boundary terms agrees to 28.5 digits on the grid used, below the 30 declared, and the cause is not known."* The disclosure of
the use of AI goes in the opening line of that section in plain words, as AGENTS.md says.

For the order-by-order notes: Ω₇ and f₈ above are *derived* from #378's table (modulo that table, whose 124 weight-8 entries #413 and #475 re-derived by a second code; #379's own step from G₉ to the masters awaits #476),
equal to the *identified* forms of #315. The coefficient of ζ(5, 3) is −413696 = −2¹²·101. It is the sum of 10
contributions of the monomials of I_final (and of 17 of the masters of the translation); ζ(5, 3) enters through weight-8 masters
only, 98 of the 124 of #378's table, with coefficients α·π, α rational; no single contribution carries the factor 101 (#439).

## Files

`omega7_g9.py` (driver), `omega7_g9_ibp.py`, `_red.py`, `_rel.py`, `_mast.py`, `_num.py`, `_chain.py`, `_fp.py` (stages),
`omega7_g9_diag.py`, `omega7_g9_diag_sb.py` (post hoc diagnostics), `omega7_g9_stepF.py`, `omega7_g9_stepF_num.py` (step F).
Run from `notes/wormhole_largeD` with the repository venv. Nominal run: `python omega7_g9.py sym rules stageA cf rd4 reduce`;
the master runs and controls are the commands in the raw README (`ctl_jobs_record_all.txt`, `ctl_queue.sh`). Mutations:
`--mutate=NAME`, listed in the raw README A1.
