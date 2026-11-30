# #440: Ω₈ from the order-10 matching integral, and the ln 2 factor of F at ε⁹

Status: Ω₈ is **computed** from G₁₀ = 0 by method B on two grids at two precisions, agreeing to 685.1 digits. **The ln 2 structure of #263, #282 and #315 holds one order further, as an identification, and one constant enters that was not in any earlier f_k:** F's ninth coefficient f₉ is a rational combination of the 18 ln 2-free monomials of weights 9 … 3, with ζ(5,3) (coefficient −2¹⁵·1039/5) and the new ζ(9) (−2057216) and none of π², 1.
Every number is in `order10_output.txt` (the runs of record, raw folder `negative-mass-raw/I440-dh610`, README first) unless it names another raw file. No sentence here claims novelty; the prior equations used are README.md's order equations (matched.py, order3.py … order9.py), the closed forms of #26, #208, #220, #263, #282, #315 and #379, and the bases of #315.

## Result

| evaluation | method | N, w, V, working digits | Ω₈ against G1 | Ω₀ … Ω₇ against their closed forms |
|---|---|---|---|---|
| G1 | the hierarchy from its definitions, 82 panels | 700, 3/4, 61, 755 | (reference) | 690.2 … 691.1 digits |
| G2 | same, 124 panels | 590, 1/2, 62, 750 | **685.1 digits** | 684.3 … 685.3 |
| B3, B2, B1 (reported) | same | 170, 1/4, 40, 285; 100, 1/4, 32, 170; 60, 2/5, 26, 100 | 250.9, 148.9, 77.8 | 250.0 … 251.1; 148.1 … 149.0; 77.0 … 78.1 |
| closed form (below) | exact algebra from the F7 relation | evaluated at 760 digits | 691.0 digits on G1, 685.1 on G2 (the digits of the grids) | |
| X6 | #195's 64 values of W² (qd, 60 digits), polynomial extrapolation in 1/s with Ω₀ … Ω₇ at their closed forms | windows K = 14 … 44 | 2.6e-15 … 7.8e-13 in absolute difference | |

- **Ω₈** = −1093831752.38593349484964067934595986734394789895935242676329126589783673429118041384765379676515992087632488281966814636613301608663455042471672553854069965… (G1; G2 agrees to 685.1 digits, |difference| 8.16e-677). The difference between evaluations is a spread over grid and precision, an estimator range, **not a bound**. Its sign is negative, as the estimate of #315 (≈ −1.09 × 10⁹) said.
- **In 1/(D − 3).** Ω₈/256 = −4272780.28275755271425640890369515573181…, and the series is

  ```math
  W^2a^2 = 2(D-3) - 4\ln 2 + \frac{\Omega_1/2}{D-3} + \frac{\Omega_2/4}{(D-3)^2} + \dots + \frac{\Omega_7/128}{(D-3)^7} + \frac{\Omega_8/256}{(D-3)^8} + O((D-3)^{-9}),
  ```
  with Ω₁/2 = 5.2116801893692586, Ω₂/4 = 18.592346681983329, Ω₃/8 = −81.605013446257016, Ω₄/16 = −799.65624125144966, Ω₅/32 = 1276.8892298289277, Ω₆/64 = 57379.049415537351, Ω₇/128 = 199573.00472967523, Ω₈/256 = −4272780.2827575527.
- **The planted orders by the same code.** `omega_chain` finds Ω₀ … Ω₇ in turn from G₂ … G₉ = 0, and Ω₈ from G₁₀ = 0, with no closed form of Y_k or L_k and no input value. Ω₀ … Ω₅ against their closed forms (PL0 … PL5): G1 690.2 to 690.9 digits, G2 684.3 to 685.0 (the issue's bar: 100).
  **Ω₆ against #282's computed value** (PL6): 440.5 digits on G1 and on G2 (#282's G1 value is good to about 440 digits), and against its closed form (PL6c) 691.1 and 685.3; **Ω₇ against #315's computed value** (PL7) 593.7 digits (#315's G1 is good to about 593), and against its closed form (PL7c) 691.0 and 685.0.
  The slope of G_k in Ω_{k−2} is −4π to 693.9 digits (G1) and 686.9 (G2) at every k = 2 … 10 (SL), and |G_k| at the chain's root is below 2.22e-739 (G1) and 2.11e-733 (G2) times |slope| (RES).
- **Rounding and grids.** The digits law of #208 holds at order 10: N = 60, 100, 170 give 77.8, 148.9, 250.9 digits of Ω₈ against G1 (expected 77.1, 148.9, 253.1). **The grids gave fewer digits than the README expected** (G1 691.0 for 695, G2 685.0 for 697 against the closed forms); reported, not rerun (the README's rule). PSLQ at d = 640 needs 672 shared digits and the grids share 685.1.
  The cached chain equals the uncached chain bit for bit on a small grid (CACHE: N 24, 60 digits, worst relative difference 0.0), and the checkpointed chain used for the grids, stopped after k = 6 and resumed from its file, equals `order8.omega_chain` bit for bit (CKPT).
  Run times (i7-12700 shared with another project, load average 17 to 20 of 20 threads, nice 10, one process each): **G1 12 h 07 m 14 s (panel setup 10840 s), G2 11 h 23 m 55 s (setup 6518 s)**, B1 … B3 31 m 50 s; peak resident sets 2024800, 2389236, 567352 kB (reported only). Steps (s) k = 2 … 10: G1 3249, 3731, 3411, 4290, 3851, 3049, 4090, 3037, 4044; G2 2641, 4129, 3505, 3900, 4613, 3777, 3389, 4199, 4337: constant, not growing with k. The pilot (N = 120, 200 digits) took 470 s.
  The README's projection was 13 h (setup 4 h) and 12 h (setup 2.4 h), 7 % and 5 % high; it was made knowing #315's was 1.7 times low.
- **#195's W²** (the independent reference): the refit of its 64 values (qd, 60 digits, D = 50 … 10⁴) with Ω₀ … Ω₇ fixed at the closed forms, by polynomial extrapolation in 1/s through the K largest-s points, K = 14, 18, 22, 26, 30, 36, 44, gives Ω₈ to 2.6e-15, 1.6e-14, 5.9e-14, 1.5e-13, 2.7e-13, 5.0e-13, 7.8e-13 (X6, bar 1e-10, set knowing a 177-digit development value; an estimator range; identical on G1 and G2).
  Two methods that share nothing agree to 2.6e-15 or better in absolute difference (2.4e-24 relative at K = 14, 7.1e-22 at K = 44). The remainder of the nine-term series (rem₉ = W²a² − [s − 4 ln 2 + Ω₁/s + … + Ω₇/s⁷], s = 2(D − 3), against #195's qd W²):

  | D | s | rem₉·s⁸ | (rem₉·s⁸ − Ω₈)·s |
  |---|---|---|---|
  | 1000 | 1994 | −1107285987.99 | −2.68277e10 |
  | 2000 | 3994 | −1100557448.42 | −2.68624e10 |
  | 5103 | 10200 | −1096467279.07 | −2.68824e10 |
  | 10000 | 19994 | −1095176580.25 | −2.68885e10 |

  rem₉·s⁸ approaches Ω₈ (R9: the two-point extrapolation from D = 5103, 10⁴ gives −1.0938324 × 10⁹, relative difference 5.71e-7 from the computed value; an estimate), and the last column is rem₁₀·s⁹ with this Ω₈, which approaches Ω₉ ≈ −2.689 × 10¹⁰ (two-point extrapolation −2.6894858 × 10¹⁰; **an estimate, not computed; its sign is negative**).
  R10 (the ten-term series is stable between D = 5103 and 10⁴: |rem₁₀·s⁹(10⁴) − rem₁₀·s⁹(5103)| = 6.12e6, bar 2.5e7) sees an error of Ω₈ of about 2·10³ or more; X6 is the sharp check.

## The closed form of f₉ and Ω₈ (identified)

With f₉ the coefficient of ε⁹ of F(ε) = e^{4 ln 2 ε}(1 + Ω₀ε + Ω₁ε² + …) (so f₉ = Ω₈ + Σ_{j≤7}Ω_j(4 ln 2)^{8−j}/(8−j)! + (4 ln 2)⁹/9!, with Ω₀ … Ω₇ exact), PSLQ finds, at d = 640 digits (`run_06a`, `run_06b`), the one relation (up to the sign of the vector)

    f₉ = -(24225728/315)π⁶ζ(3) + (17512832/9)π⁴ζ(5) + (29794304/3)π²ζ(7) - 2057216ζ(9) + (8955904/3)ζ(3)³ - (1677146368/23625)π⁸ - 4775936π²ζ(3)²
         - (34045952/5)ζ(5,3) - 168067072ζ(5)ζ(3) + (4876288/9)π⁴ζ(3) - (94674944/3)π²ζ(5) - 457490432ζ(7) + (69412864/189)π⁶ - 32440320ζ(3)²
         + 23379968π²ζ(3) + 213319680ζ(5) - (93995008/15)π⁴ + 215875584ζ(3)

(the integer vector of F7, F8 and X1 is (23625, 1816929600, −45971184000, −234630144000, −70527744000, 48601728000, 1677146368, 112831488000, 3970584576000, 160867123200, −12800256000, 745565184000, 10808211456000, −8676608000, 766402560000, −552351744000, −5039677440000, 148042137600, −5100060672000, 0, 0, 0, …, 0) on f₉, π⁶ζ(3), π⁴ζ(5), π²ζ(7), ζ(3)³, ζ(9), π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5,3), π⁴ζ(3), π²ζ(5), ζ(7), π⁶, ζ(3)², π²ζ(3), ζ(5), π⁴, ζ(3), π², 1 and the 15 ln 2 monomials of X1; **height 1.08e13 = 2¹⁴·3³·5³·7²·3989**), and then (`run_07`, exact algebra)

    Ω₈ = -(55165576/2835)π⁸ln 2 - (24225728/315)π⁶ζ(3) + (1241984/945)π⁶ln³2 + (17512832/9)π⁴ζ(5) + (2629376/45)π⁴ζ(3)ln²2 - (2816/675)π⁴ln⁵2
         + (29794304/3)π²ζ(7) - 17408π²ζ(5)ln²2 - 904192π²ζ(3)²ln 2 - (5120/3)π²ζ(3)ln⁴2 - (2048/945)π²ln⁷2 - 2057216ζ(9) + 1654784ζ(5,3)ln 2
         + 7794688ζ(7)ln²2 - 24760320ζ(5)ζ(3)ln 2 - (333824/3)ζ(5)ln⁴2 + (8955904/3)ζ(3)³ - (102400/3)ζ(3)²ln³2 + (4096/9)ζ(3)ln⁶2 - (2048/2835)ln⁹2
         - (1677146368/23625)π⁸ + (61253632/2835)π⁶ln²2 + (2262016/9)π⁴ζ(3)ln 2 - (77824/135)π⁴ln⁴2 - (13594624/3)π²ζ(5)ln 2 - 4775936π²ζ(3)²
         + (8192/9)π²ζ(3)ln³2 - (34045952/5)ζ(5,3) - 29933568ζ(7)ln 2 - 168067072ζ(5)ζ(3) - (2375680/3)ζ(5)ln³2 + 294912ζ(3)²ln²2 + (16384/5)ζ(3)ln⁵2
         + (134631424/945)π⁶ln 2 + (4876288/9)π⁴ζ(3) - (1261568/135)π⁴ln³2 - (94674944/3)π²ζ(5) + 245760π²ζ(3)ln²2 - 457490432ζ(7) - 2457600ζ(5)ln²2
         - 688128ζ(3)²ln 2 + 32768ζ(3)ln⁴2 + (69412864/189)π⁶ - (598016/5)π⁴ln²2 + (10780672/3)π²ζ(3)ln 2 + 15892480ζ(5)ln 2 - 32440320ζ(3)²
         + 393216ζ(3)ln³2 - (10403840/9)π⁴ln 2 + 23379968π²ζ(3) + 213319680ζ(5) + 4521984ζ(3)ln²2 - (93995008/15)π⁴ + 41287680ζ(3)ln 2 + 215875584ζ(3)

and in 1/(D − 3),

    Ω₈/256 = -(6895697/90720)π⁸ln 2 - (378527/1260)π⁶ζ(3) + (9703/1890)π⁶ln³2 + (136819/18)π⁴ζ(5) + (10271/45)π⁴ζ(3)ln²2 - (11/675)π⁴ln⁵2
         + (116384/3)π²ζ(7) - 68π²ζ(5)ln²2 - 3532π²ζ(3)²ln 2 - (20/3)π²ζ(3)ln⁴2 - (8/945)π²ln⁷2 - 8036ζ(9) + 6464ζ(5,3)ln 2 + 30448ζ(7)ln²2
         - 96720ζ(5)ζ(3)ln 2 - (1304/3)ζ(5)ln⁴2 + (34984/3)ζ(3)³ - (400/3)ζ(3)²ln³2 + (16/9)ζ(3)ln⁶2 - (8/2835)ln⁹2 - (6551353/23625)π⁸
         + (239272/2835)π⁶ln²2 + (8836/9)π⁴ζ(3)ln 2 - (304/135)π⁴ln⁴2 - (53104/3)π²ζ(5)ln 2 - 18656π²ζ(3)² + (32/9)π²ζ(3)ln³2 - (132992/5)ζ(5,3)
         - 116928ζ(7)ln 2 - 656512ζ(5)ζ(3) - (9280/3)ζ(5)ln³2 + 1152ζ(3)²ln²2 + (64/5)ζ(3)ln⁵2 + (525904/945)π⁶ln 2 + (19048/9)π⁴ζ(3)
         - (4928/135)π⁴ln³2 - (369824/3)π²ζ(5) + 960π²ζ(3)ln²2 - 1787072ζ(7) - 9600ζ(5)ln²2 - 2688ζ(3)²ln 2 + 128ζ(3)ln⁴2 + (271144/189)π⁶
         - (2336/5)π⁴ln²2 + (42112/3)π²ζ(3)ln 2 + 62080ζ(5)ln 2 - 126720ζ(3)² + 1536ζ(3)ln³2 - (40640/9)π⁴ln 2 + 91328π²ζ(3) + 833280ζ(5)
         + 17664ζ(3)ln²2 - (367168/15)π⁴ + 161280ζ(3)ln 2 + 843264ζ(3)

The expression equals the grids' Ω₈ to 685 digits (ID8; its evaluation is exact algebra, so the check is the relation's, at the 660 digits of its verification: 3.81e-648 on G1 and G2, bar 1e-630). A second evaluation of the printed expression (`indep_eval_om8.py`, raw amendment A5: the expression parsed by sympy, ζ(5,3) summed by `nsum`, sharing only mpmath with `order10.py`) agrees with G1 and G2 to 55 digits (relative difference 7.01e-55); it checks the printed form and the code that evaluates it, not the relation.

**What it is not.** It was not derived: the closed form rests on PSLQ and on Ω₀ … Ω₇ (Ω₇ from the f₈ display of omega7.md, parsed, not retyped; TR7 checks that the 37-term display of Ω₇ equals it). Ω₈ has 55 terms against Ω₇'s 37; **the weights of Ω₈ are 9, 8, 7, 6, 5, 4, 3** (the pattern continues one weight up): 20 terms of weight 9 (part 58713977.1083…), 13 of weight 8 (−974212615.2863…), 9 of weight 7 (−626707796.7176…), 6 of weight 6 (341742854.1199…), 4 of weight 5 (423133986.3484…), 2 of weight 4 (−575996893.9294…) and ζ(3) alone of weight 3 (259494735.9708…); nothing of weight ≤ 2. The parts partly cancel (the largest is 9.7e8 against the sum −1.09e9); their sum is Ω₈.
The relation has no Li₄(½) … Li₉(½), Catalan, or odd power of π term and needs none; none of them was in a basis (see "What each basis covers").

## The structure of F, one order further

F(ε) = 1 + f₂ε² + f₃ε³ + … + f₉ε⁹ + O(ε¹⁰), with f₂ … f₈ as in omega7.md and the new

    f₉ as above.

So **W²a² = s·2^{−4/s}F(1/s) with F free of ln 2 through ε⁹** (f₂ … f₆ by symbolic checks, f₇ and f₈ as in omega7.md, f₉ by PSLQ here). f₉ has all 18 monomials of weights 9 (π⁶ζ(3), π⁴ζ(5), π²ζ(7), ζ(3)³, **ζ(9)**), 8 (π⁸, π²ζ(3)², ζ(3)ζ(5), ζ(5,3)), 7 (π⁴ζ(3), π²ζ(5), ζ(7)), 6 (π⁶, ζ(3)²), 5 (π²ζ(3), ζ(5)), 4 (π⁴) and 3 (ζ(3)), and no π² or 1: the weights of f_k are {k} … {3} as before.
**ζ(9) enters first at k = 9** (ζ(5,3) at k = 8, ζ(7) at k = 7): the five weight-9 Euler sums are π⁶ζ(3), π⁴ζ(5), π²ζ(7), ζ(3)³ and ζ(9), so no new multiple zeta value beyond ζ(9) enters at weight 9 (Zagier's dimension 5; independence is conjectural, ZV5 tests it at H = 10¹⁶). The coefficient of ζ(5,3) in f₉ is −34045952/5 = −2¹⁵·1039/5 (f₈: −413696 = −2¹²·101), and F8m without ζ(5,3) finds nothing: **ζ(5,3) stays in f₉**.
**The pure ζ(3) coefficients** of f₄ … f₉ are −384, 3072, −36864, 565248, −10321920 and **215875584** (= 2¹⁷·3³·61); the ratios are −8, −12, −15.33, −18.26 and −20.91 (= −732/35), their differences 4, 3.33, 2.93, 2.65. The README lists the earlier ratios (−8, −12, −15.3, −18.3) and makes no prediction for the next; #282 withdrew the pattern 96(−4)^{k−3}(k − 3)! at k = 7, and it stays withdrawn.
**The height of f_k's integer vector** (f₄ … f₉): 1.7e4, 4.7e5, 2.3e7, 2.76e9, 2.93e10, **1.08e13**, growing by 27.6, 48.9, 120, 10.6 and **369**: the README guessed 10¹¹ … 10¹³ for f₉ (a guess, not a result), and the height sits at the top of that range. The jump from 10.6 to 369 says that a height cannot be extrapolated from two orders.

| basis | constants besides f₉ | n | H | budget | result |
|---|---|---|---|---|---|
| F1 | the 5 monomials of weight 9 | 5 | 1e18 | 110.8 | not found |
| F2 | F1 and the 4 of weight 8 | 9 | 1e18 | 184.0 | not found |
| F3 | F2 and the 3 of weight 7 | 12 | 1e18 | 238.9 | not found |
| F4 | F3 and the 2 of weight 6 | 14 | 1e18 | 275.5 | not found |
| F5 | F4 and the 2 of weight 5 | 16 | 1e18 | 312.1 | not found |
| F6 | F5 and π⁴ | 17 | 1e18 | 330.4 | not found |
| F7 | F6 and ζ(3) | 18 | 1e18 | 348.7 | **found** |
| F8 | F7 and π², 1 (the ln 2-free basis, weight ≤ 9) | 20 | 1e18 | 385.3 | **found**, the same relation, zero on π², 1 |
| F8m | F8 without ζ(5,3) | 19 | 1e18 | 367.0 | **not found**: ζ(5,3) stays in f₉ |
| X1 | F8 and ln 2 × the 15 monomials of weight ≤ 8 | 35 | 1e16 | 587.8 | **found**, the same relation, zero on the 15 ln 2 monomials |
| X2 | X1 and ln²2 × the 11 of weight ≤ 7 | 46 | 1e12 | 579.1 | **real run not made** (height 1.08e13 above H); planted check PX2 passes |
| X3 | X2 and ln³2 × the 8 of weight ≤ 6 | 54 | 1e10 | 567.6 | **real run not made** (height above H); planted check PX3 passes |

PSLQ at d = 640 digits (`mp.pslq`, tolerance 1e-610, maxsteps 4·10⁶, f₉ of G2 with the exact Ω₀ … Ω₇; the two grids share 685.1 digits, so every relation is also verified at 660 digits on both grids), bases declared before the run (raw README; the table is `order10.py table`, compared with the README by TBL), each with a planted relation recovered exactly and a perturbed basis (a constant + √2·10⁻³) that finds nothing;
a found relation counts when its budget n·log₁₀(2H + 1) + 1 **plus the slack 30** is below d and the perturbed basis finds nothing. The relation is the same in every basis that found it (F7, F8, X1), residual 0 at the tolerance, holds at 660 digits to 3.81e-648 on G1 and G2 (bar 1e-630).
Run times: F1 … F8m 24 m 49 s (`run_06a`, planted and perturbed tool checks included; the real runs 1 … 107 s each), X1 52 m 54 s (`run_06b`, the real run only), and the planted checks PX1 49 m 02 s (`dev_13`), PX2 2 h 11 m 21 s, PX3 3 h 56 m 03 s. **The projection for PX3 was 21 h and was 5 times too high.**
**The rule for X2 and X3 (declared before the runs):** a basis with ln 2 is run on the real f₉ only if H is above the height of F8's relation, since otherwise its "not found" is a statement about H only (#282's `run_06c`). The height is 1.08e13: X1 (H = 10¹⁶) was run and found the relation; **X2 (H = 10¹²) and X3 (H = 10¹⁰) were not run on the real f₉** (height 1.08e13 above H), and the bases with ln²2 and ln³2 therefore stand on their planted checks PX2, PX3 (pass), not on a real run.
Their H is what d = 640 allows at the declared budget (46·log₁₀(2H + 1) + 1 + 30 below d); to hold a height of 1.1e13 (H = 10¹⁴) X2 would need d of about 705 digits, so the choice of d and H, not the data, is why the bases with ln 2 stop at X1. #441 owns the full basis XF.

**What each basis covers.** The ln 2-free monomials of weight ≤ 9 span the Euler sums of weight ≤ 9 (Zagier's dimensions 1, 0, 1, 1, 1, 2, 2, 3, 4, 5; independence is conjectural; ZV5 finds no relation among the 20 constants at H = 10¹⁶, 690 digits, budget 327 + 30). Odd powers of π, Catalan's constant, Li₄(½) … Li₉(½) and their products with ln 2 and π², and the alternating sums of weight 6 … 9 beyond them are in no basis: **a "not found" in F1 … F6, F8m is for these bases only**, and the "found" does not need them.

## The order equations at order 10

README.md's equations (check E0: the ε-expansion of the master equation, sympy, residual 0, now through k = 10):

    dY_k/dl = F_{k−1} = Σ_{j<k} L_{k−1−j} l^j/j!,    (R − 1)L_k′ − L_k/2 = h_k = (1 − 1/R)L_{k−1} + Σ_{j<k} Y_j c_{k−j} + Y_k/2,
    L_k = −2Ω_{k−1} + (R − 1)^{1/2}C_k,    G_k = C_k(∞) = ∫₁^∞ (h_k − Ω_{k−1})(R − 1)^{−3/2}dR = 0,

with c₁ … c₉ as in `order9.py` and the new

    c₁₀ = Ω₀l⁹/362880 + Ω₁l⁸/40320 + Ω₂l⁷/5040 + Ω₃l⁶/720 + Ω₄l⁵/120 + Ω₅l⁴/24 + Ω₆l³/6 + Ω₇l²/2 + Ω₈l + Ω₉ + l¹⁰/7257600 + l⁹/362880 − l⁹/(362880R),

the coefficient of ε¹⁰ of (1 + εΩ)e^{εl} − (½ + ε)(1 − 1/R)e^{−εl} − e^{−εl}/(2R) (the sign of the l⁹/R term is − for even m and + for odd m; `wrong_c10` flips it). G_k is affine in Ω_{k−2} with slope −4π; Ω₉ drops out of G₁₀ (it is h₁₀(1), subtracted), so **G₁₀ = 0 gives Ω₈**. Method B (order4.py's `PanelB`, shared) and the cached chain are as in omega5.md and omega6.md; `order10.py` imports `order9.py` (and through it `order8.py`) unchanged and adds c₁₀, the chain's checkpoint per k (a pickle in a directory outside every repository, `--resume` reloads it) and the bases.
**The by-hand reduction of G₁₀ is not attempted.**

## What each status word covers

*Computed*: Ω₈ on two grids (G1, G2) that use none of a reduction and share only the code, the table of c_m (E0), the analytic-at-throat condition and `PanelB`; the independent check is #195's W² refit (X6).
*Numerical evidence*: the agreement of G1, G2, the closed form and #195's fit. *Checked symbolically*: E0 (k ≤ 10), LN2 (f₂ … f₆ ln 2-free), LN2b (f₇ ln 2-free from the printed Ω₆), TR6, TR7 (the printed Ω₇ equals the one from the f₈ display) and LN2c. *Identified* (PSLQ): f₉ and, with Ω₀ … Ω₇, Ω₈; a conjecture until a by-hand reduction meets it. *Derived*: nothing at order 10.
The closed form of Ω₈ inherits what is under review for Ω₇ (#413, the table of masters of weight ≤ 8) and for Ω₅ (E2W, E5: #264) only through the planted values (the chain computes Ω₀ … Ω₇ itself, equal to the closed forms to 685 … 691 digits).

## Defects and discrepancies

- **The grids gave 685 and 691 digits, not 697 and 695** (G2 12 digits and G1 4 digits below the README's expectation): reported, not rerun. PSLQ's d = 640 still fits (it needs 672).
- **The PSLQ time projection was wrong** (PX3: 21 h projected, 3 h 56 m), the grid projection was 5 to 7 % high. The n⁵ scaling with the Mac's factor 3 overstated the PSLQ cost by 5.
- **X2 and X3 were not run on the real f₉** (the rule above); their planted checks pass.
- **The development T2 nominal run fired PF5** (control grids give d = 89 and F5's budget needs 104): F5 moved to T2b (raw README, A2). **The T2b controls of record died at their first launch** (`FileNotFoundError`: they load `G1.json`, `G2.json`, which did not exist; no PSLQ ran; logs kept as `failed_noG1_ctl_t2b_*`) and ran after the grids (A3). **Their nominal run fires PX3 (off target)**: see "Controls and checks". **PF7 had no control** (F7 was in neither T2 nor T2b); T2c was declared before it ran (A4) and its three controls are on target. ZV2b, ZV3 and TBL have none.
- **Controls that were silent where a firing is natural** (declared results, raw README A2): `wrong_c10` (moves Ω₈ by 0.0028) and `wrong_Om7` (by 0.028) are seen in the grid controls only by X6 (and `wrong_c10` by E0 symbolically); M8 (both grids share the error), RNG, R9 and R10 do not see them; `wrong_c9` and `wrong_Om6` are seen by PL7, PL7c and X6 only; `short_tail` is not seen by RES, M8 and `coarse_B` not by RES, RNG; `zeta53_wrong` is not seen by ZV2b, ZV3; `wrong_c7` and `wrong_Om4` do not fire PL4 (Ω₄ does not depend on them).
  M8 agrees with any error both grids share, so it is a check on the grids, not on the equations.
- **The bars of R9, R10 and X6 were set knowing a development Ω₈** (the pilot's, 177 digits): 1e-5, 2.5e7 and 1e-10 (declared in the raw README). R9 does not see a relative error of Ω₈ below about 1e-5, R10 not below about 2·10³ absolute, X6 not below about 1e-10 absolute.
- **`run_02_evals_G1.env` says "cores 1"**: `nproc` honors `OMP_NUM_THREADS=1`; the machine has 20 threads.
- **Five processes of mine for a while at the start** (PX3, G1, G2, `dev_13` and the T1 development worker; raw README A1); later never above four.
- **The README and notes state the structure more strongly than the evidence for the last orders.** README.md (Paper III summary) says "with F free of ln 2" with no order and no status; the evidence is through ε⁹ (f₂ … f₆ checked symbolically, f₇ … f₉ identified by PSLQ, f₇ and f₈ since derived by #316, #377, #379). notes/wormhole_largeD/README.md lines 87 and 202 still say that Ω₇ is an estimate (≈ 2.55 × 10⁷) and that F is free of ln 2 through ε⁷; omega7.md has computed and identified it. Not edited here.
- **Shared machinery.** G1 and G2 use the same `PanelK` and table; the independent check of Ω₈ is #195's refit (X6, 2.6e-15). The closed form is PSLQ's, not an independent evaluation; its existence (18 rational coefficients of height 1.08e13 found in 19 constants with a budget of 349 + 30 digits out of 640) is what makes a coincidence implausible.

## What README.md's "Growth rate", the notes, #195, #210 and Paper III should now say (proposed, not applied)

- **README.md, Paper III, Growth rate.** Replace "to ninth order … with every coefficient through (D − 3)⁻⁷ in closed form. The last two, Ω₆ and Ω₇, are derived by hand reductions (#316, #377, #379) and agree with a numerical computation of the same order to 430 and 576 digits (#282, #315). Ω₇ is the first to contain a multiple zeta value that is not a product, ζ(5, 3)" by:
  "to tenth order, by matched asymptotics, with every coefficient through (D − 3)⁻⁸ in closed form. Ω₆ and Ω₇ are derived by hand reductions (#316, #377, #379) and agree with a numerical computation of the same order to 430 and 576 digits (#282, #315). Ω₈ is computed from the order-10 matching integral on two grids that agree to 685 digits (#440), and its closed form is identified by an integer-relation search, not derived. Ω₇ is the first to contain a multiple zeta value that is not a product, ζ(5, 3); ζ(9) enters at Ω₈."
  And for the ln 2: "All the ln 2 comes from one factor, W²a² = 2(D − 3)·2^(−2/(D−3))·F, with F free of ln 2 through ε⁹ (the last three terms identified by an integer-relation search)."
- **notes/wormhole_largeD/README.md** lines 87 and 202: Ω₇ is computed (#315) and derived (#379), not an estimate; F is free of ln 2 through ε⁹ (identified for ε⁷ … ε⁹); the remainder after nine terms is Ω₈/(2(D − 3))⁸ with Ω₈ = −1093831752.3859…, computed.
- **omega7.md.** Add to its status: "Ω₈ and f₉ are computed and identified in #440 (omega8.md)"; its recommended task 1 is done; its statement that Ω₈ is "an estimate, not computed; its sign is negative" becomes the value above (the sign and size agree: the estimate −1.0938324 × 10⁹, the value −1.09383175 × 10⁹).
- **#195** (W² to 60 digits and the fit): its values give Ω₈ to 2.6e-15 with Ω₀ … Ω₇ fixed (X6); it printed no fit of Ω₈; the next remainder, rem₁₀·s⁹, gives Ω₉ ≈ −2.69 × 10¹⁰ (an estimate).
- **#210 (Paper III).** The tenth term can be quoted as computed and identified, not derived: "The order-10 integral, on two grids that agree to 685 digits, gives Ω₈ = −1093831752.385933495, whose closed form (weights 9 to 3, one new constant ζ(9)) is identified by an integer-relation search at 640 digits and is not derived (omega8.md)." The ln 2 factor can be quoted as identified through ε⁹ (PSLQ, the ln 2-free basis of weight ≤ 9 with ζ(5,3), confirmed in the basis with ln 2 to the first power). `omega_graph.py` and `paper_numbers.py` carry Ω₇ as an estimate or stop at Ω₇; the identified value replaces it (the coordinator's files).

## Recommended tasks

1. **Ω₉ from order 11 and the ln 2 factor at ε¹⁰.** Add c₁₁ to `order10.py`'s table (an `order11.py` importing it unchanged), run the checkpointed chain to k = 11 on grids like G1 and G2 (N = 700 and 590 give 685 shared digits; one more step of about 4 ks, so about 13 h each on dh610; the checkpoint lets a stop resume).
   Why: the structure now holds through ε⁹ as an identification. Weight 10 has seven Euler sums (Zagier), six of them products (π¹⁰, π⁴ζ(3)², π²ζ(3)ζ(5), ζ(3)ζ(7), ζ(5)², π²ζ(5,3)) and one new constant ζ(7,3); the ln 2-free basis of weight ≤ 10 has 27 constants plus f₁₀, budget 28·log₁₀(2H + 1) + 31 below 640 at H = 10¹⁸, but **the height may exceed that**: it grew by 10.6 and 369 per order, and one more step of 369 from 1.08e13 gives 4e15, below 10¹⁸ but not by a margin to rely on. Acceptance: Ω₀ … Ω₈ planted to 100 digits (Ω₈ from this issue's G1), two grids agree on Ω₉ to 100 digits and to 672 for PSLQ at d = 640, ζ(7,3) to 700 digits with ZV-style controls that fire, each PSLQ basis has a planted relation and a perturbed-basis control, a relation not found is reported as such with its H, and #195's W² refit is the independent check of Ω₉ (the estimate above, −2.69 × 10¹⁰, is the sanity range). Depends on #440. The full basis with ln 2 is #441's.
2. **Predict the pure ζ(3) coefficient of f₁₀ before Ω₉ exists.** Fit a formula (or a recurrence) to the six values −384, 3072, −36864, 565248, −10321920, 215875584 (ratios −8, −12, −15.33, −18.26, −20.91), and state its integer prediction for f₁₀'s ζ(3) coefficient in the issue. Why: #282 withdrew a pattern after a failed prediction; a prediction made before the next value is the only test that can fail. Acceptance: a formula that reproduces all six values exactly with at most two free parameters, the predicted integer posted before task 1's Ω₉ is read, and task 1's value either equals it or the formula is reported as failed. Depends on #440; read by task 1.
3. **A by-hand reduction of the ζ(5,3) and ζ(9) terms of f₉.** Which master integrals of G₁₀ produce ζ(5,3) (coefficient −34045952/5) and ζ(9) (−2057216), and does the coefficient follow from the masters alone? Acceptance: both coefficients to 100 digits from the reduction alone, each step checked symbolically or at 30 digits with a control that fires. Depends on #316 (the by-hand reduction of G₈), #378 (the table of masters of weight ≤ 8, which needs weight 9) and #413.
4. **Apply the proposed text and regenerate the coordinator's files.** Apply the text above to README.md, notes/wormhole_largeD/README.md, omega7.md and Paper III, and add Ω₈ to `omega_graph.py` and `paper_numbers.py`. Acceptance: `python3 paper_numbers.py` and `python3 omega_graph.py` run and print Ω₈ = −1093831752.3859…; every sentence about the structure of F names its order and status word; the stale statements listed under "Defects" are gone. Depends on #440; independent of tasks 1 to 3.
5. **Find why PX3 fails at d = 300 and rerun its control.** The T2b nominal (n = 55, H = 10⁴, den 13, d = 300, budget 237.6 + 30) did not recover the planted relation in 2194 s; the same check at d = 640 passes. Why: until PX3's nominal is silent, no control shows that PX3 fires for a wrong basis or target. Acceptance: the cause named (precision, the tolerance 1e-270, maxsteps, or the relation's norm) by a run that changes one of them; a nominal PX3 that recovers at a d the rule allows; `pslq_wrong_basis` and `pslq_wrong_target` fire PX3 and nothing else of X3's checks; the declared targets written before the runs. Cost: three PSLQ runs of 1 to 2 h at d = 300 … 400. Depends on #440.

## Files

- `order10.py` (parts `sym`, `struct`, `cache`, `ckpt`, `zv`, `table`, `evals`, `values`, `pslq`, `plant`, `closed8`, `remainder`, `grid` for development; `--mutate=NAME`, `--cgrids`, `--grids=`, `--bases=`, `--pslq-cap=`, `--save=`, `--save-rel=`, `--rel=`, `--load=`, `--ref282=`, `--ref315=`, `--w2raw=`, `--zv-dps=`, `--ckpt-dir=`, `--resume`, `--check=`, `--no-real`, `--no-planted`), `order10_output.txt` (the runs of record concatenated, then the control summaries), `order10_graph.svg` (the figure below), this note.
  It imports `order9.py` (and through it `order8.py` and `PanelB` from `order4.py`, all unchanged). The commands run as written from `notes/wormhole_largeD` with mpmath and sympy installed (`PY` the venv's python, `RAW` the raw folder, `STATE` a directory outside every repository), for example `python3 order10.py sym struct cache ckpt zv table --check=$RAW/README.md` (4 minutes),
  `python3 order10.py values remainder --load=$RAW/G1.json,$RAW/G2.json,$RAW/B.json --ref282=$RAW/inputs_I282_G1.json,$RAW/inputs_I282_G2.json --ref315=$RAW/inputs_I315_G1.json,$RAW/inputs_I315_G2.json --w2raw=$RAW/inputs_w2_growthD.txt` (6 seconds),
  `python3 order10.py pslq --bases=F1,F2,F3,F4,F5,F6,F7,F8,F8m --save-rel=rel_a.json --load=$RAW/G1.json,$RAW/G2.json` (25 minutes), `python3 order10.py closed8 --rel=rel_a.json,rel_b.json --load=$RAW/G1.json,$RAW/G2.json` (5 seconds).
- Raw: `negative-mass-raw/I440-dh610` (README with the criteria, grids, bases, controls and amendments A1 … A5; `dev_*` the development runs; `run_01` … `run_07` the runs of record; `ctl_*` the controls of record; `G1.json`, `G2.json`, `B.json` the saved Ω's; `rel_a.json`, `rel_b.json` the PSLQ relations; `dev_planted_f9.json`, the planted-f₉ stand-in; `declared_*.json`, the declared targets of the controls; `inputs_*`, #282's and #315's values and #195's W²; `make_jobs.py`, `ctl_run.py`, `ctl_summary.py`, `devrun.sh`, `runrec.sh`, `launch_grid.sh`, `launch_px.sh`, `watch_grids.sh`, `assemble_output.py`; `order10_graph.py` and `order10_graph.svg`, the figure and its script).

![The height of f_k's relation against what each PSLQ basis holds, PSLQ time against the length of the vector, and X6 against its bar and two controls](order10_graph.svg)

## Controls and checks

Every check of `order10.py` has a `--mutate=NAME` that breaks its input once on purpose (a sign, a scaled coefficient, a dropped term, a stale cache, a wrong basis or target); the checks, the mutations and the target of each (the set of checks that must fire) were written in the raw README before the real reading, from development runs (`dev_*`), except the targets of PX2, PX3 (predicted) and PF7 (T2c, amendment A4). A control of record is **on target** when exactly its declared set fires and the nominal run of its group fires nothing. `python3 ctl_summary.py ctl_t2b --declared declared_t2b.json` (from the raw folder; the other groups likewise) prints the comparison; the summaries are at the end of `order10_output.txt`.

| group | what it runs | controls, nominal included | on target |
|---|---|---|---|
| CHK | E0, CACHE, CKPT, LN2, TR6, LN2b, TR7, LN2c (`run_01`) | 11 | 11 |
| ZVC | ZV1 … ZV6 | 4 | 4 |
| T1 | the grid checks: PL0 … PL7c, SL, RES, M8, RNG, R9, R10, X6 | 18 | 18 |
| T2 | PF1, PF3 and the closed-form checks | 7 | 7 |
| T2b | PF2, PF4, PF5, PF6, PF8, PF8m, PX1, PX2, PX3 at the control grids' cap (d = 300) | 3 | **2; the nominal run fires PX3** |
| T2c | PF7 | 3 | 3 |
| ST | ID8, ZL (`run_07`) | 5 | 5 |
| | | **51** | **50** |

The 51 controls use 32 distinct mutations. **Of the 47 checks, 43 have a firing control that is demonstrated** (the target fires under a mutation and the nominal is silent on it). **Four do not: ZV2b, ZV3 and TBL (no mutation fires them; `zeta53_wrong` leaves ZV2b and ZV3 silent) and PX3 (below).**

**The T2b nominal control fires PX3 (off target; a failed control, reported).** At d = 300 (n = 55, H = 10⁴, den 13, seed 440011) PSLQ did not recover the planted relation of X3 in 2194 s, although the declared budget (n log₁₀(2H + 1) + 1 = 237.6, plus the slack 30) is below 300; the same check at d = 640 (H = 10¹⁰, budget 567.6) recovered it in 3906 s and passes (`run_06x_planted_X3`). PX2 (n = 47, budget 203.1) recovered at d = 300 in 967 s. **The cause is not established**; the budget rule did not predict this. The criterion was not changed. By the declared rule the group is off target. Per check, the other eight of T2b's nine checks are silent in the nominal run and fire under both mutations, so they stay demonstrated; PX3 fired for a reason that is not the mutation, so **the T2b controls do not show that PX3 fires for a wrong basis or a wrong target**. PX3's result at d = 640 (the one that matters for X3) is unaffected. The real f₉, Ω₈ and every other check do not depend on it. Recommended task 5 below.

**Controls that were silent where a firing is natural** are listed under "Defects"; the declared targets show that only X6 sees `wrong_c10` and `wrong_Om7` in the grid controls, that E0 sees `wrong_c10` symbolically, and that M8 is blind to errors both grids share.

The T2b controls of record first died at their launch (`FileNotFoundError`, no `G1.json` yet; logs kept as `failed_noG1_ctl_t2b_*`), were relaunched after the grids (A3); the nominal run took 7859 s. The development T2 nominal had fired PF5 (control-grid d = 89 against F5's budget 104), which is why T2b exists (A2).
