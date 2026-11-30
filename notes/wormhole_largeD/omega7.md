# #315: Ω₇ from the order-9 matching integral, and the ln 2 factor of F at ε⁸

Status (update): Ω₇ and f₈ are also *derived* by a by-hand reduction of G₉ (#379, [`omega7_g9.md`](omega7_g9.md)), term by term equal to the closed forms below, from #378's table of the 270 masters of weight ≤ 8 (all 124 weight-8 entries re-derived by a second code in #413 and #475, ten not blind). #378 derives those masters in π, ζ(3), ζ(5), ζ(7), ζ(5, 3); ζ(5, 3) is in 98 of the 124 of weight 8 and in none of weight ≤ 7. *Update from #440* ([`omega8.md`](omega8.md)): Ω₈ = −1093831752.3859… is computed from order 10 (two grids agree to 685 digits) and f₉ is
identified (one new constant ζ(9), ζ(5,3) stays); the estimate of Ω₈ here (−1.0938324 × 10⁹) agrees in sign and size.

Status: Ω₇ is **computed** from G₉ = 0 by method B on two grids at two precisions, agreeing to 593.1 digits. **The ln 2 structure of #263 and #282 holds one order further, as an identification, and a new constant enters:** F's eighth coefficient f₈ is a rational combination of ln 2-free monomials of π², ζ(3), ζ(5), ζ(7) **and the double zeta value ζ(5,3)**, found by PSLQ at 560 digits in the ln 2-free basis F7 (and in F6), and as the same relation with zero coefficients on every ln 2 monomial in X1, X2 and X3 (the full basis XF was not run by the declared rule, see below). ζ(5,3) is needed: the same basis without it finds nothing (F7m). The relation is *identified* (PSLQ); it is a *conjecture* until a by-hand reduction meets it, and **no by-hand reduction of G₉ is attempted here**. Ω₇'s closed form follows from f₈ by exact algebra, with Ω₀ … Ω₅ at their closed forms and Ω₆ at the form identified in #282.
Every number is in `order9_output.txt` (the runs of record, raw folder `negative-mass-raw/I315-mac`, README first) unless it names another raw file. No sentence here claims novelty; the prior equations used are README.md's order equations (matched.py, order3.py … order8.py), the closed forms of #26, #208, #220, #263 and #282, and #195's values of W².

## Result

| evaluation | method | N, w, V, working digits | Ω₇ against G1 |
|---|---|---|---|
| G1 | the hierarchy from its definitions, 228 panels | 405, 1/4, 57, 625 | (reference) |
| G2 | same, 190 panels | 428, 3/10, 57, 625 | 593.1 digits |
| B3, B2, B1 (reported) | same | 170, 1/4, 40, 285; 100, 1/4, 32, 170; 60, 2/5, 26, 100 | 250.9, 148.8, 78.1 digits |
| closed form (below) | exact algebra from the F7 relation | evaluated at 600 digits | 593.7 digits on G1, 593.0 on G2 (the digits of the grids) |
| X5 | #195's 64 values of W² (qd, 60 digits), polynomial extrapolation in 1/s with Ω₀ … Ω₆ at their closed forms | windows K = 14 … 44 | 1.6e-19 … 5.8e-17 in absolute difference |

- **Ω₇** = 25545344.6053984298647437229954383602523050683997381681772028998458592242491808028957720440289052455538120944642026752836755907588490924… (G1; G2 agrees to 593.1 digits, |difference| 2.15e-586). The difference between evaluations is a spread over grid and precision, an estimator range, **not a rigorous bound**; nothing here is a rigorous enclosure.
- **In 1/(D − 3).** Ω₇/128 = 199573.0047296752333183103359018621894711…, and the series is

  ```math
  W^2a^2 = 2(D-3) - 4\ln 2 + \frac{\Omega_1/2}{D-3} + \frac{\Omega_2/4}{(D-3)^2} + \frac{\Omega_3/8}{(D-3)^3} + \frac{\Omega_4/16}{(D-3)^4} + \frac{\Omega_5/32}{(D-3)^5} + \frac{\Omega_6/64}{(D-3)^6} + \frac{\Omega_7/128}{(D-3)^7} + O((D-3)^{-8}),
  ```
  with Ω₁/2 = 5.2116801893692586, Ω₂/4 = 18.592346681983329, Ω₃/8 = −81.605013446257016, Ω₄/16 = −799.65624125144966, Ω₅/32 = 1276.8892298289277, Ω₆/64 = 57379.049415537351, Ω₇/128 = 199573.00472967523.
- **The planted orders by the same code.** `omega_chain` finds Ω₀ … Ω₇ in turn from G₂ … G₉ = 0 with no closed form of Y_k or L_k and no input value. Ω₀ … Ω₅ against their closed forms (PL0 … PL5): G1 593.4 to 594.3 digits, G2 592.4 to 593.0 (the issue's bar: 100).
  **Ω₆ against #282's computed value** (PL6): 440.5 digits on G1 and on G2 (#282's G1 value is good to about 440 digits; bar 100), and against its identified closed form (PL6c) 594.3 and 593.3.
  The slope of G_k in Ω_{k−2} is −4π to 594.9 digits (G1 and G2) at every k = 2 … 9 (SL), and |G_k| at the chain's root is below 8.25e-612 (G1) and 8.07e-613 (G2) times |slope| (RES).
- **Rounding and grids.** The digits law of #208 holds at order 9: N = 60, 100, 170 give 78.1, 148.8, 250.9 digits of Ω₇ against G1, and G2 (N = 428) 593.1 (expected 77.1, 148.9, 253.1, 603.2; Ω₀ … Ω₅ of G1 against their closed forms 593.4 … 594.3 for the expected 602.9: the grids lose about 9 digits, as at orders 7 and 8). The working digits are the expected digits plus 22.
  The cached chain has 64 integration units for k = 2 … 9 against 192 uncached, and equals the uncached chain bit for bit (CACHE).
  Run times (Apple M5, two processes at nice 10, the machine loaded): G1 3 h 41 m 25 s (panel setup 913 s), G2 3 h 30 m 14 s (setup 1108 s), B1 … B3 8 m 44 s; peak resident sets 2272192, 1941920, 546832 kB (as `order9_output.txt` prints them). The pilot (N = 120, 200 digits) took 137 s. **The estimate before the grids was 2.4 h each and was wrong** (the first k-step took 1612 s and 1476 s; the 625-digit arithmetic costs more than I scaled for); reported on the issue and to the coordinator, who said to continue.
- **#195's W²** (the independent reference): the refit of its 64 values (qd, 60 digits, D = 50 … 10⁴) with Ω₀ … Ω₆ fixed at the closed forms, by polynomial extrapolation in 1/s through the K largest-s points, K = 14, 18, 22, 26, 30, 36, 44, gives Ω₇ to 1.6e-19, 1.1e-18, 4.2e-18, 1.1e-17, 2.0e-17, 3.7e-17, 5.8e-17 (X5, bar 1e-14, set knowing a 177-digit development value; an estimator range).
  Two methods that share nothing agree to 1.6e-19 or better in absolute difference (6.3e-27 relative at K = 14, 2.3e-24 at K = 44). The remainder of the eight-term series (rem₈ = W²a² − [s − 4 ln 2 + Ω₁/s + … + Ω₆/s⁶], s = 2(D − 3), against #195's qd W²):

  | D | s | rem₈·s⁷ | (rem₈·s⁷ − Ω₇)·s |
  |---|---|---|---|
  | 1000 | 1994 | 24990035.684641 | −1107285987.99 |
  | 2000 | 3994 | 25269791.914257 | −1100557448.42 |
  | 5103 | 10200 | 25437847.813333 | −1096467279.07 |
  | 10000 | 19994 | 25490569.343808 | −1095176580.25 |

  rem₈·s⁷ approaches Ω₇ (R8: the two-point extrapolation from D = 5103, 10⁴ gives 25545476.0, relative difference 5.16e-6 from the computed value; an estimate), and the last column is rem₉·s⁸ with this Ω₇, which approaches Ω₈ ≈ −1.094 × 10⁹ (two-point extrapolation −1.0938324 × 10⁹; **an estimate, not computed; its sign is negative**).
  R9 (the nine-term series is stable between D = 5103 and 10⁴: |rem₉·s⁸(10⁴) − rem₉·s⁸(5103)| = 1.29e6, bar 5e6) sees an error of Ω₇ of about 250 or more; X5 is the sharp check.

## The closed form of f₈ and Ω₇ (identified)

With f₈ the coefficient of ε⁸ of F(ε) = e^{4 ln 2 ε}(1 + Ω₀ε + Ω₁ε² + …) (so f₈ = Ω₇ + Σ_{j≤6}Ω_j(4 ln 2)^{7−j}/(7−j)! + (4 ln 2)⁸/8!, with Ω₀ … Ω₆ exact), PSLQ finds, at d = 560 digits (`run_06a`, `run_06b` … `run_06d`), the one relation (up to the sign of the vector)

    f₈ = (13791394/2835)π⁸ − (33657856/945)π⁶ + (2600960/9)π⁴ + 226048π²ζ(3)² + 6190080ζ(3)ζ(5) − 413696ζ(5,3) − (565504/9)π⁴ζ(3) + (3398656/3)π²ζ(5) + 7483392ζ(7)
         + 172032ζ(3)² − (2695168/3)π²ζ(3) − 3973120ζ(5) − 10321920ζ(3)

(the integer vector of F6, F7, X1, X2 and X3 is (−2835, 13791394, 640846080, 17548876800, −1172828160, −178133760, 3211729920, 21215416320, −100973568, 487710720, −2546933760, −11263795200, 819302400, −29262643200, 0, …, 0) on f₈, π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5,3), π⁴ζ(3), π²ζ(5), ζ(7), π⁶, ζ(3)², π²ζ(3), ζ(5), π⁴, ζ(3), π², 1 and the ln 2 monomials; height 2.93e10), and then (`run_07`, exact algebra)

    Ω₇ = (13791394/2835)π⁸ - (310496/315)π⁶ln²2 - (1314688/45)π⁴ζ(3)ln 2 + (704/135)π⁴ln⁴2 + 8704π²ζ(5)ln 2 + 226048π²ζ(3)² + (5120/3)π²ζ(3)ln³2
         + (512/135)π²ln⁶2 - 413696ζ(5,3) - 3897344ζ(7)ln 2 + 6190080ζ(5)ζ(3) + (333824/3)ζ(5)ln³2 + 25600ζ(3)²ln²2 - (2048/3)ζ(3)ln⁵2 + (512/315)ln⁸2
         - (30626816/2835)π⁶ln 2 - (565504/9)π⁴ζ(3) + (77824/135)π⁴ln³2 + (3398656/3)π²ζ(5) - (2048/3)π²ζ(3)ln²2 + 7483392ζ(7) + 593920ζ(5)ln²2
         - 147456ζ(3)²ln 2 - 4096ζ(3)ln⁴2 - (33657856/945)π⁶ + (315392/45)π⁴ln²2 - 122880π²ζ(3)ln 2 + 1228800ζ(5)ln 2 + 172032ζ(3)² - 32768ζ(3)ln³2
         + (299008/5)π⁴ln 2 - (2695168/3)π²ζ(3) - 3973120ζ(5) - 294912ζ(3)ln²2 + (2600960/9)π⁴ - 2260992ζ(3)ln 2 - 10321920ζ(3)

and in 1/(D − 3),

    Ω₇/128 = (6895697/181440)π⁸ - (9703/1260)π⁶ln²2 - (10271/45)π⁴ζ(3)ln 2 + (11/270)π⁴ln⁴2 + 68π²ζ(5)ln 2 + 1766π²ζ(3)² + (40/3)π²ζ(3)ln³2 + (4/135)π²ln⁶2
             - 3232ζ(5,3) - 30448ζ(7)ln 2 + 48360ζ(5)ζ(3) + (2608/3)ζ(5)ln³2 + 200ζ(3)²ln²2 - (16/3)ζ(3)ln⁵2 + (4/315)ln⁸2 - (239272/2835)π⁶ln 2 - (4418/9)π⁴ζ(3)
             + (608/135)π⁴ln³2 + (26552/3)π²ζ(5) - (16/3)π²ζ(3)ln²2 + 58464ζ(7) + 4640ζ(5)ln²2 - 1152ζ(3)²ln 2 - 32ζ(3)ln⁴2 - (262952/945)π⁶ + (2464/45)π⁴ln²2
             - 960π²ζ(3)ln 2 + 9600ζ(5)ln 2 + 1344ζ(3)² - 256ζ(3)ln³2 + (2336/5)π⁴ln 2 - (21056/3)π²ζ(3) - 31040ζ(5) - 2304ζ(3)ln²2 + (20320/9)π⁴ - 17664ζ(3)ln 2
             - 80640ζ(3).
The expression equals the grids' Ω₇ to 593 digits (ID7; its evaluation is exact algebra, so the check is the relation's, at the 580 digits of its verification: 2.83e-570 on G1 and G2, bar 1e-550).

**What it is not.** It was not derived: the closed form rests on PSLQ and on Ω₀ … Ω₆. Ω₇ has 37 terms against Ω₆'s 24; **the weights of Ω₇ are 8, 7, 6, 5, 4, 3** (the pattern continues one weight up): 15 terms of weight 8 (part 51656658.4996…), 9 of weight 7 (4745463.7799…), 6 of weight 6 (−33805413.1787…), 4 of weight 5 (−10910759.8299…), 2 of weight 4 (26266930.5243…) and ζ(3) alone of weight 3 (−12407535.1898…); nothing of weight ≤ 2. The parts partly cancel; their sum is Ω₇.
The relation has no Li₄(½) … Li₈(½), Catalan, or odd power of π term and needs none; none of them was in a basis (see "What each basis covers").

## The structure of F, one order further

F(ε) = 1 + f₂ε² + f₃ε³ + … + f₈ε⁸ + O(ε⁹), with f₂ … f₇ as in omega6.md and the new

    f₈ as above.

So **W²a² = s·2^{−4/s}F(1/s) with F free of ln 2 through ε⁸** (the first six by symbolic checks, f₇ by #282's PSLQ and checked here symbolically against the printed Ω₆ (LN2b), f₈ by PSLQ here). f₈ has all 13 monomials of weights 8 (π⁸, π²ζ(3)², ζ(3)ζ(5), **ζ(5,3)**), 7 (π⁴ζ(3), π²ζ(5), ζ(7)), 6 (π⁶, ζ(3)²), 5 (π²ζ(3), ζ(5)), 4 (π⁴) and 3 (ζ(3)), and no π² or 1: the weights of f_k are {k} … {3} as before.
**ζ(5,3) enters first at k = 8** (ζ(7) at k = 7, ζ(5) at k = 5, ζ(3) at k = 3): it is the one weight-8 Euler sum that is not a product of single zetas and π powers. Its coefficient in f₈ is −413696 = −2¹²·101.
**The pure ζ(3) coefficients** of f₄ … f₈ are −384, 3072, −36864, 565248, −10321920 (= −2¹⁵·315); #282 withdrew the pattern 96(−4)^{k−3}(k − 3)! at k = 7, and it stays withdrawn.

| basis | constants besides f₈ | n | H | budget | result |
|---|---|---|---|---|---|
| F1 weight 8 | π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5,3) | 4 | 10¹⁶ | 82.5 | not found |
| F2 weights 8, 7 | F1, π⁴ζ(3), π²ζ(5), ζ(7) | 7 | 10¹⁶ | 131.4 | not found |
| F3 weights 8 … 6 | F2, π⁶, ζ(3)² | 9 | 10¹⁶ | 164.0 | not found |
| F4 weights 8 … 5 | F3, π²ζ(3), ζ(5) | 11 | 10¹⁶ | 196.6 | not found |
| F5 weights 8 … 4 | F4, π⁴ | 12 | 10¹⁶ | 212.9 | not found |
| F6 weights 8 … 3 | F5, ζ(3) | 13 | 10¹⁶ | 229.2 | **found** |
| F7 weight ≤ 8 | F6, π², 1 | 15 | 10¹⁶ | 261.8 | **found**, the same relation, zero on π², 1 |
| F7m F7 without ζ(5,3) | the 14 | 14 | 10¹⁶ | 245.5 | **not found**: ζ(5,3) enters |
| X1 | F7 and ln 2 × 11 monomials of weight ≤ 7 | 26 | 10¹⁵ | 414.1 | **found**, the same relation, zero on the 11 ln 2 monomials |
| X2 | X1 and ln²2 × 8 of weight ≤ 6 | 34 | 10¹⁴ | 501.5 | **found**, the same, zero on the 19 |
| X3 | X2 and ln³2 × 6 of weight ≤ 5 | 40 | 10¹² | 505.3 | **found**, the same, zero on the 29 |
| XF full, weight ≤ 8 | X3 and ln⁴2 × 4, ln⁵2 × 3, ln⁶2 × 2, ln⁷2, ln⁸2 | 51 | 10⁹ | 484.7 | **real run not made** (rule, below); planted checks: `run_06e` passes (PXF: the planted relation is recovered in 2667 s, the perturbed basis finds nothing; 3 h 00 m) |

PSLQ at d = 560 digits (`mp.pslq`, tolerance 1e-530, maxsteps 4·10⁶, f₈ of G2 with the exact Ω₀ … Ω₆; the two grids share 593.1 digits, so every relation is also verified at 580 digits on both grids), bases declared before the run (raw README; the table is `order9.py table`, compared with the README by TBL), each with a planted relation recovered exactly and a perturbed basis (a constant + √2·10⁻³) that finds nothing;
a found relation counts when its budget (n + 1)log₁₀(2H + 1) + 1 **plus the slack 30** is below d and the perturbed basis finds nothing. The relation is the same in every basis that found it, residual 5.21e-551 (bar 1e-530), holds at 580 digits to 2.83e-570 on G1 and G2 (bar 1e-550).
Run times: F1 … F7m 3 m 22 s (planted and perturbed tool checks included), X1 13 m 08 s, X2 42 m 49 s, X3 1 h 48 m 52 s.
**The rule for X3 and XF (declared before the runs):** a basis with ln 2 is run on the real f₈ only if H is above the height of F7's relation, since otherwise its "not found" is a statement about H only (#282's `run_06c`). The height is 2.93e10: X1, X2, X3 (H = 10¹⁵, 10¹⁴, 10¹²) were run and found the relation; **XF (H = 10⁹) was not run on the real f₈**, and the full basis with ln 2 therefore stands on X3 (40 constants, ln 2 through ln³2) here.
XF's H = 10⁹ is what d = 560 allows at the declared budget rule (52·log₁₀(2H + 1) + 1 + 30 below d); to hold a height of 3·10¹⁰ it would need d of about 590 digits (the grids' 593 digits leave no room for the slack 30 and the verification at d + 20), so the choice of d and H, not the data, is why the full basis with ln 2 stops at X3.

**What each basis covers.** The ln 2-free monomials of weight ≤ 8 span the Euler sums of weight ≤ 8 (Zagier's dimensions 1, 0, 1, 1, 1, 2, 2, 3, 4; independence is conjectural; ZV4 finds no relation among the four weight-8 constants at H = 10¹², 550 digits, and a relation of ζ(6,2) with them, which is a check of ζ(5,3)). Odd powers of π, Catalan's constant, Li₄(½) … Li₈(½) and their products with ln 2 and π², and the alternating sums of weight 6 … 8 beyond them are in no basis: **a "not found" in F1 … F5, F7m is for these bases only**, and the "found" does not need them.

## The order equations at order 9

README.md's equations (check E0: the ε-expansion of the master equation, sympy, residual 0, now through k = 9):

    dY_k/dl = F_{k−1} = Σ_{j<k} L_{k−1−j} l^j/j!,    (R − 1)L_k′ − L_k/2 = h_k = (1 − 1/R)L_{k−1} + Σ_{j<k} Y_j c_{k−j} + Y_k/2,
    L_k = −2Ω_{k−1} + (R − 1)^{1/2}C_k,    G_k = C_k(∞) = ∫₁^∞ (h_k − Ω_{k−1})(R − 1)^{−3/2}dR = 0,

with c₁ … c₈ as in `order8.py` and the new

    c₉ = Ω₀l⁸/40320 + Ω₁l⁷/5040 + Ω₂l⁶/720 + Ω₃l⁵/120 + Ω₄l⁴/24 + Ω₅l³/6 + Ω₆l²/2 + Ω₇l + Ω₈ + l⁹/241920 − l⁸/40320 + l⁸/(40320R),

the coefficient of ε⁹ of (1 + εΩ)e^{εl} − (½ + ε)(1 − 1/R)e^{−εl} − e^{−εl}/(2R). G_k is affine in Ω_{k−2} with slope −4π; Ω₈ drops out of G₉ (it is h₉(1), subtracted), so **G₉ = 0 gives Ω₇**. Method B (order4.py's `PanelB`, shared) and the cached chain are as in omega5.md and omega6.md; `order9.py` imports `order8.py` and replaces its table `cc` by one that adds c₉.
**The by-hand reduction of G₉ is not attempted**, and #316 (a by-hand reduction of G₈, open, not mine) is not used.

## What each status word covers

*Computed*: Ω₇ on two grids (G1, G2) that use none of a reduction and share only the code, the table of c_m (E0), the analytic-at-throat condition and `PanelB`; the independent check is #195's W² refit (X5).
*Numerical evidence*: the agreement of G1, G2, the closed form and #195's fit. *Checked symbolically*: E0 (k ≤ 9), LN2 (f₂ … f₆ ln 2-free), LN2b (f₇ ln 2-free from the printed Ω₆) and TR6 (the printed Ω₆ equals the one from the f₇ relation). *Identified* (PSLQ): f₈ and, with Ω₀ … Ω₆, Ω₇. *Derived*: nothing at order 9.
The closed form of Ω₇ inherits what is under review for Ω₅ (E2W, E5: #264) and what is identified for Ω₆ (#282) only through the planted values (the chain computes Ω₅ and Ω₆ itself, equal to the closed forms to 593 … 594 digits).

## Defects and discrepancies

- **The wall projection was wrong** (2.4 h per grid before the runs; 3 h 41 m and 3 h 30 m): the first k-step took 1612 s and 1476 s. Reported at once; raw README, A1.
- **N above the issue's 330** (405 and 428): the Mac is faster than the issue's rpi5 estimate, and 596 digits let PSLQ run at 560 so that X2 and X3 hold heights up to 10¹⁴ and 10¹².
- **The README said 13 checks for `run_01`; it has 11** (A1). **Three terminal runs were not logged** (a development grid at N = 30, `sym struct cache`, two runs of `zv`); `run_01` repeats the last two.
- **`mp.zeta(s, a)` is good to about 290 digits at a = 2001** (5e-33 relative at s = 200): the first run of ζ(5,3) at 560 digits failed ZV1, ZV2, ZV2b, ZV4 at 1e-436 for that reason; `mzv2` sums the Hurwitz values by its own asymptotic series (`hz`) and passes at 1e-571.
- **Three processes of mine for 11 s** (the first starts of `dev_03` and `dev_04` beside `dev_02`): I stopped the two new ones (`*.stopped.*`); no result came from them.
- **The bars of R8, R9 and X5 were set knowing a development Ω₇** (the pilot's, 177 digits): 1e-4, 5e6 and 1e-14 (declared in the raw README). R8 does not see a relative error of Ω₇ below about 1e-4, R9 not below about 250, X5 not below 1e-14 absolute.
- **XF was not run on the real f₈** (the rule above). Its planted and perturbed-basis checks pass (`run_06e`, 3 h 00 m, PXF).
- **Controls that were silent where a firing is natural** (declared results, raw README A2): `wrong_c9` and `wrong_Om6` are seen only by X5 (Ω₇ moves by less than R8 and R9 can see; as `wrong_c8` and `wrong_Om5` at order 8: `wrong_c8` is not seen by R8, R9 and `wrong_Om5` not by R8); `short_tail` is not seen by RES, M7, RNG (both grids share the error) and `coarse_B` not by RES, RNG; `zeta53_wrong` is not seen by ZV2b (no ζ(5,3) in it) and ZV3 (bar 20 digits against a 10⁻³⁰ error); `wrong_c7` and `wrong_Om4` do not fire PL4 (Ω₄ does not depend on them).
- **Shared machinery.** G1 and G2 use the same `PanelK` and table; the independent check of Ω₇ is #195's refit (X5, 1.6e-19). The closed form is PSLQ's, not an independent evaluation; its existence (13 rational coefficients of height 2.9e10 found in 15 constants with a budget of 262 + 30 digits out of 560) is what makes a coincidence implausible.

## What README.md's "Result" and "Limits", #195, #210 and Paper III should now say (proposed, not applied)

- **README.md, Result.** Add the ninth term of the series: Ω₇/128 = 199573.00472967523… with the closed form of "The closed form of f₈ and Ω₇" above,
  **computed** from the order-9 matching integral (G₉ = 0) on two grids that agree to 593.1 digits and **identified** by PSLQ at 560 digits (the closed form is a conjecture until a by-hand reduction meets it; none is attempted), confirmed to 6e-27 … 2e-24 relative by #195's W² values.
  The remainder statement becomes: the nine terms leave Ω₈/(2(D − 3))⁸ with Ω₈ ≈ −1.09 × 10⁹ (an estimate from rem₉·s⁸; not computed; negative). Ω₇ has weights 8, 7, 6, 5, 4, 3 (Ω₆: 7 … 3); **ζ(5,3) enters first here**, the first multiple zeta value that is not a product of single zetas (ζ(7) entered at Ω₆).
  **All the ln 2 of Ω₀ … Ω₇ is that of 2^{−4/s}:** W²a² = s 2^{−4/s}F(1/s) with F free of ln 2 through ε⁸ (six terms checked symbolically; the seventh and eighth identified by PSLQ, the eighth as the same relation in the ln 2-free basis F7 and in the bases X1, X2, X3 with ln 2 through ln³2).
- **README.md, Limits.** Replace "Ω₇ is an estimate (≈ 2.55 × 10⁷), not computed" by: Ω₈ is an estimate (≈ −1.09 × 10⁹), not computed. The pure ζ(3) coefficients of f₄ … f₈ (−384, 3072, −36864, 565248, −10321920) follow no one-parameter pattern.
- **#195** (W² to 60 digits and the fit): its values give Ω₇ to 1.6e-19 with Ω₀ … Ω₆ fixed (X5); it printed no fit of Ω₇.
- **#210 (Paper III).** The ninth term can be quoted as computed and identified, not derived. The ln 2 factor can be quoted as identified through ε⁸ (PSLQ, the ln 2-free basis weight ≤ 8 with ζ(5,3), confirmed in the bases with ln 2 through ln³2). `omega_graph.py` and `paper_numbers.py` carry Ω₇ as an estimate; the identified value replaces it (the coordinator's files).

## Recommended tasks

1. **Ω₈ from order 10 and the ln 2 factor at ε⁹.** Add c₁₀ to `order9.py`'s table, run the cached chain to k = 10 (one more step of 8 units after the 64, about +13 % per grid; the grids above took 3 h 41 m and 3 h 30 m at N = 405, 428 on this Mac), N ≈ 450 for a d of about 640 digits, about 6 h per grid.
   Why: the structure holds through ε⁸ as an identification. The height of f_k's integer vector grew by 27, 49, 120, 10.6 per order (f₄ … f₈: 1.7e4, 4.7e5, 2.3e7, 2.76e9, 2.93e10), and weight 9 has five Euler sums, all products (π⁶ζ(3), π⁴ζ(5), π²ζ(7), ζ(3)³, ζ(9)), so the ln 2-free basis of weight ≤ 9 has 20 constants and no new generator. Acceptance: Ω₀ … Ω₇ planted to 100 digits, two grids agree on Ω₈ to 100 digits, each PSLQ basis has a perturbed-basis control and a relation not found is reported as such, #195's W² refit as the independent check. Depends on #315.
2. **A by-hand reduction of G₉**, or of the ζ(5,3) term of f₈ alone: which master integral produces ζ(5,3) (coefficient −413696 = −2¹²·101)? Acceptance: the coefficient of ζ(5,3) in f₈ to 100 digits from the reduction alone, each step checked symbolically or at 30 digits with a control that fires. Depends on #316 (the by-hand reduction of G₈) and #264.
3. **The full basis XF at a height that holds the relation** (H ≥ 10¹¹, d ≈ 650 digits), which needs a grid of N ≈ 440 and about 10 h of PSLQ on one process: it adds nothing to X3 unless the relation's ln 2 monomials are of power ≥ 4 (the independence of the 51 constants at that height is the new content). Low priority.

## Files

- `order9.py` (parts `sym`, `struct`, `cache`, `zv`, `table`, `plant`, `evals`, `values`, `pslq`, `closed7`, `remainder`, `grid` for development; `--mutate=NAME`, `--cgrids`, `--grids=`, `--bases=`, `--pslq-cap=`, `--save=`, `--save-rel=`, `--rel=`, `--load=`, `--ref282=`, `--w2raw=`, `--zv-dps=`, `--check=`, `--no-real`), `order9_output.txt` (the runs of record concatenated, then the control summaries), this note.
  It imports `order8.py` (and through it `PanelB` from `order4.py`, which is unchanged); `order8.py` is unchanged. The commands run as written from `notes/wormhole_largeD` with mpmath and sympy installed (`PY` the venv's python, `RAW` the raw folder), for example `python3 order9.py sym struct cache zv table --check=$RAW/README.md` (7 s),
  `python3 order9.py values remainder --load=$RAW/G1.json,$RAW/G2.json,$RAW/B.json --ref282=$RAW/inputs_I282_G1.json,$RAW/inputs_I282_G2.json --w2raw=$RAW/inputs_w2_growthD.txt` (a second),
  `python3 order9.py pslq --bases=F1,F2,F3,F4,F5,F6,F7,F7m --save-rel=rel_a.json --load=$RAW/G1.json,$RAW/G2.json` (3 minutes), `python3 order9.py closed7 --rel=rel_a.json,rel_b.json,rel_c.json,rel_d.json --load=$RAW/G1.json,$RAW/G2.json` (a second).
- Raw: `negative-mass-raw/I315-mac` (README with the criteria, grids, bases, controls and amendments; `dev_*` the development runs; `run_01` … `run_07` the runs of record; `ctl_*` the controls of record; `G1.json`, `G2.json`, `B.json` the saved Ω's; `rel_*.json` the PSLQ relations; `dev_planted_f8.json`, the planted-f₈ stand-in;
  `inputs_I282_G1.json`, `inputs_I282_G2.json`, #282's Ω₆; `inputs_w2_growthD.txt`; `make_jobs.py`, `ctl_run.py`, `ctl_summary.py`, `devrun.sh`, `runrec.sh`).

## Controls and checks

`order9.py` has 40 checks in the runs of record and PLW, which is the controls' own statement: E0, CACHE, LN2, TR6, LN2b, ZV1, ZV2, ZV2b, ZV3, ZV4, TBL (`run_01`); PL0 … PL6, PL6c, SL, RES, M7, RNG, R8, R9, X5 (`run_05`); PF1 … PF7, PF7m (`run_06a`), PX1 (`run_06b`), PX2 (`run_06c`), PX3 (`run_06d`), PXF (`run_06e`); ID7, ZL (`run_07`).
**All pass** (eleven runs, all exit status 0). **36 of the 40 have a control that fires them** (`--mutate=NAME`, 25 mutations); the four without are ZV2b and ZV3 (silent under the one mutation of ζ(5,3), see above), TBL (no mutation of the README was made) and PXF (the T2bxf controls were not made: XF has no real run, and a control at cap 300 takes about as long as `run_06e`'s 3 h).
The targets were computed in development runs before they were declared (raw README, A2, A3).
**Controls of record: 40 runs, 40 on target.** On target means that the set of checks that fire is exactly the declared set (`order9_output.txt`, last section). The groups: CHK 8 (E0, CACHE, LN2, TR6, LN2b: `wrong_h`, `wrong_c6`, `wrong_c7`, `wrong_c8`, `wrong_c9` fire E0, `stale_cache` CACHE, `ln2_struct` LN2, TR6, LN2b, and the nominal run),
ZVC 2 (`zeta53_wrong` fires ZV1, ZV2, ZV4), T1 16 (the 15 grid-dependent mutations and the nominal run on the control grids), T2 6 (the PSLQ and series mutations on the saved Ω's of record at cap 200), T2b 3 (`pslq_wrong_basis`, `pslq_wrong_target` on F2, F4, F6, F7, F7m, X1, X2, X3 at cap 300, and the nominal run),
and ST 5 (the structure verdict on the planted f₈: `ln2_leak` fires ID7 and ZL, `f8_rel` ID7, `ln2_zl` ZL, `zeta53_wrong` ID7 and ZL).
- **Off target: none.** The T2b record added X2, X3 to the bases of its development run (A3): the declared extension (PX2, PX3 fire as the other PX checks) was met.
- **Declared silences that are results:** the list in "Defects and discrepancies". PLW is silent in every `wrong_Om` run (the wrong input moved Ω_{i+1}).
- **Not made:** the T2bxf controls (two PSLQ mutations on XF).
