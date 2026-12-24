# An independent code for #272's near-cut zeros: a Leaver-type series about the throat, D = 5 and D = 4 (#292)

Driver: [ellis_qnm2.py](ellis_qnm2.py) (self-contained; does not import or copy `ellis_spectrum.py`). Output of record: [ellis_qnm2_output.txt](ellis_qnm2_output.txt)
(`python3 ellis_qnm2.py run`). Raw output: negative-mass-raw `I292-negative-mass-sprite2`. Status words as in AGENTS.md; every number is *numerical evidence*
unless marked *checked symbolically*. No sentence says a result is new. Units, W and the zeros are those of [ellis_spectrum.md](ellis_spectrum.md) (#272).

## Design

Written before the runs of record (a copy is saved as `DESIGN.md` beside the raw folder at that moment). Development runs came first; they are
listed under "Development" with what they fixed, and every bar that was set after seeing a development number is marked *(dev)*.

### What is asked

Confirm #272's near-cut zeros W = −4.2347 + 0.3743 i (D = 5, even) and −2.6187 + 0.1527 i (D = 4, even) to 1e-4 with a code that shares no machinery with its
shooting code; run the planted Pöschl–Teller overtones n = 0, 1, 2 through it to 1e-8 (the issue's two acceptance lines).

### The method

Units as in #272. n = D − 2, background r₀ with r₀′² = 1 − r₀^{−2(n−1)}, x = 1/r₀ ∈ (0, 1] on l ≥ 0, x = 1 at the throat, x = 0 at l = ∞.
The operator Y_tt = Y″ − pY′ + qY is written in x by the chain rule, x′ = −x² r₀′, with r₀′ = √(1 − x^{2(n−1)}) (the other side of the throat is the mirror, so
the sign is carried by the parity):

> x⁴ s² f″ + [(n+2) x³ s² + (n−1) x^{2n+1}] f′ + [n x² s² + (n−1) x^{2n} − W²] f = 0, s² = 1 − x^{2(n−1)}.

The coefficients are rational in x at both D (the square root of the background never appears), so r(l) is not needed.
Put Y = x^{−n/2} e^{−W/x} h and u = 1 − x. Then h solves a second order equation with polynomial coefficients in u and W; the throat is the singular point u = 0
(exponents 0 and 3/2 in u, that is Y ∼ 1 and Y ∼ l³: the even and odd solutions), and the next singular point is x = 0 (l = ∞) at u = 1, the radius of convergence.
Write h = u^s Σ a_k u^k, s = 0 (even) or 3/2 (odd), a₀ = 1. The coefficients obey a linear recurrence of 4 terms (D = 4) or 6 terms (D = 5),
E_m: Σ_d C_d(m, W) a_{m−d} = 0.

- The outgoing solution (the analytic continuation from Re W > 0 through Im W > 0, the sheet cut along the negative real axis) is the minimal solution of the recurrence:
  the incoming solution has coefficients growing like exp(2 Re √(2Wk)), which grows for every W off the negative real axis, including Re W < 0.
- A zero is a W for which the forward solution from a₀ = 1 is the minimal one. The code solves E_0 … E_{N−1} for a_1 … a_N and takes the residual F_N(W) of E_N with a_{N+1} = 0
  (the Hill determinant of the truncation, up to a factor). F_N is a polynomial in W. Its zeros converge to the quasinormal zeros as N grows.
  Near the cut the ratio of incoming to outgoing coefficients is only exp(2 Re √(2Wk)) with Re √(2Wk) = √(2|W|k) sin(δ/2) for arg W = π − δ: the zeros at δ ≈ 0.06 to 0.09
  need N of order 10³ to 10⁴ (expectation, from development; *conjecture* as a rate). The truncation also has exactly real zeros on the negative real axis (the cut, discretized).
  These are not near the targets and do not converge as N grows.
- No integrator, no contour rotation, no ray angle. The throat condition is the pure exponent (no boundary condition to impose); the outgoing condition is the minimality.

For the planted cases the same code (class `Series`, `residual`, `secant`) takes other equations: Pöschl–Teller in y = e^{−2l} (Y = y^{W/2} h, throat an ordinary point,
Y′(0) = 0 or Y(0) = 0 as a condition on a₀, a₁), and the tail plant below in x = 1/(l + a).

### What is shared with #272 and what is not

| item | shared with #272? |
|---|---|
| the background equation r₀′² = 1 − r₀^{−2(n−1)} | **shared** (derived again here from R_ab = 0 of the field equations, and checked symbolically: SYM-BG, BG) |
| the variable Y (areal radius perturbation, δφ = 0, L = Y′/r₀′ + g, N = L − nY/r₀ + c) and the operator DY | **shared** as the object (derived again from the linearized Ricci tensor, compared with the note's p and q: SYM-OP, SYM-CONS) |
| the throat condition: Y even or odd in l | **shared** (here: the exponents 0 and 3/2 of the series, checked in ENG-IND) |
| W: Y ∝ e^{Wt}, W² the eigenvalue of D; the sheet reached from Re W > 0 through Im W > 0 | **shared** |
| the Pöschl–Teller plant (V₀ = 2.5, α = 1, W_k = −(k + 1/2) + 1.5 i) and the references W² (#195's crate, read from #272's output file) | **shared** (data) |
| the independent variable and prefactor (x = 1/r₀, x^{−n/2} e^{−W/x}, against l and a ray) | not shared |
| the representation (a convergent Taylor series about the throat against numerical solutions of the ODE) | not shared |
| the outgoing condition (minimal solution of a recurrence against decay along a rotated ray) | not shared |
| the zero finder (secant on the truncated residual F_N(W), a polynomial in W, against a Wronskian along rays) | not shared |
| the continuation to the cut (none: F_N is analytic in W; against ray angle and far point) | not shared |
| arithmetic (mpmath, 15 and 40 digits, against double precision) | not shared |
| code | none read or copied; a `grep` of `ellis_spectrum.py` for the plant's constants printed about a dozen of its lines (PT_V0, PT_AL, the header of its Pöschl–Teller shooting routine, its mutation list, the exact-value line); none of its method was used |

What the two codes share can hide a common error: both rest on the same field equations and the same operator. The operator was derived again symbolically (SYM-OP), which removes a
transcription error but not a wrong physical model. Both rest on the same sheet convention, so a code error of the sheet would show against the plants, not against #272.

### Planted truth first, and the controls

All plants go through the same engine as the real data. Pass bars were written before the run of record; *(dev)* marks a bar set after a development number.

| id | what | truth from | settings (A; B) | pass rule |
|---|---|---|---|---|
| PT-n0, n1, n2 | Pöschl–Teller V₀ = 2.5, α = 1: W_k = −(k + 1/2) + 1.5 i, even, odd, even | the closed form | N = 60, 15 digits; N = 120, 40 digits | \|W − exact\| ≤ 1e-8 at both settings (the issue) |
| TAIL | a power-law tail beside a cut: Y″ = (W² + c/(l + a)²) Y on l > 0, ν = 17/10 (c = ν² − 1/4), a = 3/40, Y′(0) = κ Y(0). The outgoing solution is √z K_ν(Wz), z = l + a, principal branch. W₀ = −4.2347 + i b (0.0883 from the cut, as near as #272's D = 5 zero at 0.0873), b and κ fixed so that W₀ is an exact zero of the Robin condition (mpmath `besselk`, 40 digits) | mpmath's K_ν at complex argument, not the new code | N = 16000, 15 digits; N = 32000, 40 digits | \|W − W₀\| ≤ 1e-7 (A) and ≤ 1e-9 (B) *(dev: 1.3e-8, 8e-12)* |
| ANCHOR-D5, D4 | the unstable mode (Re W > 0), W² against #195's crate as #272's output records it (2.98495893035176, 1.39705243433351) | #195 | N = 1000, 15 digits; N = 4000, 40 digits | relative error of W² ≤ 1e-10 at both |
| BG-n2, n3 | R_ab = 0 integrated numerically from the throat (DOP853, rtol 1e-12): the first integral r′² − 1 + r^{−2(n−1)}, and at D = 4 the closed form √(1 + l²) (the plant for a background solver); and l(x) = ∫_x^1 dξ/(ξ² s) at l = 1, 5, 20 | the closed form, the quadrature | one setting | ≤ 1e-9; l(x) to 1e-8 |

Tail plant: the engine's exact-zero condition includes the Stokes behavior of K_ν at arg(Wz) near π; a code that took the dominant solution, or the wrong sheet, would miss W₀ by far more than the bar.
(Not checked: that the plant's tail is 1/l² and not 1/l⁴ as Ellis's; no closed form with a c/l⁴ tail and a known zero was found. What is tested is the treatment of an algebraic tail and its cut: the same engine, the same recurrence selection.)

Symbolic and structural checks (sympy, *checked symbolically*):

| id | check |
|---|---|
| SYM-BG-n2, n3, SYM-BG-closed | R_ab = 0 gives r₀″ = (n−1)(1 − r₀′²)/r₀ and F = r₀′² − 1 + r₀^{−2(n−1)} obeys F′ = −2(n−1)(r₀′/r₀)F, so F = 0 through the throat; R_ll = −2φ′² with φ′ = C/r₀ⁿ needs C² = n(n−1)/2; D = 4: r₀ = √(1 + l²) satisfies both |
| SYM-OP-n2, n3 | the linearized Ricci equations, with L = Y′/r₀′ + g, N = L − nY/r₀ + c (the integrals of E1tl and of the scalar equation), give Y_tt = Y″ − pY′ + qY − 2(n−1)g/r₀ with the note's p and q (difference reduces to 0 modulo r₀′² = 1 − r₀^{−2(n−1)}) |
| SYM-CONS-n2, n3 | E1tt and E1ll vanish at g = 0 once Y_tt = DY (and its l-derivative) is used |
| SYM-X-n2, n3 | the chain rule x = 1/r₀ turns the derived operator into the x-equation above (A, B, C each differ from the hand form by 0) |
| ENG-IND-n2, n3 | the indicial polynomial of the recurrence vanishes at s = 0 and 3/2 and not at s = 1, 1/2 |

### The zeros: settings and pass rules

Each zero at two settings. **A:** N = 4000 terms, 15 digits. **B:** N = 16000 terms, 40 digits (the change: 4× the series order and 2.7× the precision; the start of B is A's root).
The first root at N = 1000 starts from #272's value. References are read from `ellis_spectrum_output.txt` (5 decimals).

| id | zero | pass rule |
|---|---|---|
| ZERO-D5-even, ZERO-D4-even (the issue) | −4.2347 + 0.3743 i, −2.6187 + 0.1527 i | \|W − #272's\| ≤ 1e-4 at A and at B, and \|W_A − W_B\| ≤ 1e-6 *(dev: 1e-14, 2e-8)* |
| ZERO-D4-even-2, ZERO-D4-odd (extra) | −5.66677 + 0.24749 i, −4.13102 + 0.21485 i | the same, with \|W_A − W_B\| ≤ 1e-4 |
| ZERO-D5-odd-cand, ZERO-D4-odd-cand (extra) | the two candidates #272 could not confirm (spread over ray angles 1.8e-1 and 1.8e-2) | \|W − #272's\| ≤ #272's own spread, and \|W_A − W_B\| ≤ 1e-6 *(dev: both converged, 2e-14 and 2e-8; the engine's roots are 5.1e-4 and 4.5e-3 from #272's means)* |
| BLIND-D5-even, BLIND-D4-even | no start from #272's value: the argument principle on the box Re W ∈ [Re₀ − 0.3, Re₀ + 0.3], Im W ∈ [0.04, Im₀ + 0.3] at N = 500, 15 digits (spacing 0.015), bisected to 0.05 and polished | exactly one zero in the box, and the root within 2e-3 of the converged zero *(dev: N = 500 is off by 1.3e-5 and 1.1e-3)* |
| WIND-D5-even, D4-even, D5-odd-cand, D4-odd-cand | argument principle on a circle of radius 0.05 around the zero (80 points, N = 2000, 15 digits) | winding 1 and the largest phase step below 1.5 rad |

"To the digits both give": #272 prints 5 decimals; the report states whether both round to the same 5 decimals and the differences.

### Controls (`--mutate=NAME`), each computed in development and declared before the runs of record

| mutation | effect | checks that must fire (and only these, in the groups it runs) |
|---|---|---|
| `wrong_p` | the note's p with (n + 1) r₀′/r₀ in place of n r₀′/r₀ | SYM-OP-n2, SYM-OP-n3, SYM-CONS-n2, SYM-CONS-n3 |
| `bg_exponent` | the first integral with r₀^{−2n} in place of r₀^{−2(n−1)} | SYM-BG-n2, SYM-BG-n3, BG-n2, BG-n3 |
| `engine_B` | the engine's coefficient B × 1.01 | SYM-X-n2, SYM-X-n3, ENG-IND-n2, ENG-IND-n3 |
| `engine_q` | the engine's coefficient C × 1.01 (a 1 % error in q) | SYM-X-n2, SYM-X-n3, ANCHOR-D5, ANCHOR-D4, ZERO-D5-even, ZERO-D4-even, ZERO-D4-even-2, ZERO-D4-odd (the zeros move by 4e-3 to 5e-3; the candidates' bar is #272's spread, so they, BLIND and WIND do not fire) |
| `pt_V` | V₀ = 2.6 | PT-n0, PT-n1, PT-n2 |
| `pt_parity` | even and odd swapped | PT-n0, PT-n1, PT-n2 |
| `tail_nu` | the engine's ν = 9/5 against the plant's 17/10 | TAIL |
| `trunc` | every N divided by 50 | PT-n0..2, TAIL, all six ZERO, BLIND-D5-even, BLIND-D4-even, WIND-D4-even, WIND-D5-odd-cand, WIND-D4-odd-cand (ANCHOR and WIND-D5-even pass: the unstable mode converges fast) |
| `parity_swap` | s = 0 ↔ 3/2 | ANCHOR-D5, ANCHOR-D4, all six ZERO, BLIND-D5-even, BLIND-D4-even, WIND-D5-odd-cand, WIND-D4-odd-cand (the even-zero windings pass: the swapped search lands on a real cut zero, which winds once) |
| `wind_shift` | the circles centered 0.3 off | the four WIND checks |

A mutated run exits 1. The record is `runs/mut/` in the raw folder and the table under "Controls on the runs of record" below.

### Pass rules

Every check above exits the script with status 1 when it fails. A control that fires on real data (a check that fails with no mutation) stops the work until the cause is known; no bar is changed after the run of record.
Convergence of a zero in N (not only agreement with #272) is part of every ZERO check; the real zeros of F_N on the negative axis are the cut, and a root that moves with N is not reported.

### Development (before this section was written)

- The prototype engine reproduced the unstable modes (W = 1.727703, 1.181970) and the four zeros of #272 to 5 or more digits; secant from offsets of 0.1 landed on the real zeros of F_N (the discretized cut), which is why BLIND uses the argument principle and bisection.
- The first BLIND (a grid of secant starts) failed in development for that reason and was replaced.
- The prototype also found converged zeros at the two candidates #272 could not confirm; ZERO-…-cand and their WIND checks were added for that reason, with #272's own spread as the bar for agreement with its means.
- Precision: 6 digits changes a D = 5 zero by 6.6e-7 at N = 4000; 10, 12 and 15 digits by 1.1e-10, 7e-13 and 2.5e-14.
- First SYM-OP run failed on the sign and function-dependence of the g term of my own check (not of the operator); fixed, no bar moved.

## Answer

**Both zeros are confirmed by an independent code, to 4.9e-6 or better against #272's printed values (bar 1e-4), at two settings, and the Pöschl–Teller overtones n = 0, 1, 2 come out to 1.1e-15 at
15 digits and 4.8e-35 at 40 digits (bar 1e-8).** #272's second-method criterion for the near-cut zeros is met, with the limits under "Limits" (the operator and the sheet are shared with #272).

| zero | this code (setting B: N = 16000, 40 digits) | #272 (5 decimals) | \|ΔW\| | settings A and B differ by |
|---|---|---|---|---|
| D = 5, even | −4.23470341902 + 0.374260034555 i | −4.23470 + 0.37426 i | 3.4e-6 | 9.6e-15 |
| D = 4, even | −2.61874348231 + 0.152686592850 i | −2.61874 + 0.15269 i | 4.9e-6 | 2.0e-8 |

Both round to #272's five printed decimals. Setting A is N = 4000 terms, 15 digits; B is N = 16000, 40 digits. Beyond the issue: #272's other two confirmed zeros are reproduced (D = 4 even −5.66677967 + 0.24748733 i, 1.0e-5 from #272's
value, inside its own spread 3.5e-5; D = 4 odd −4.13102394 + 0.21484545 i, 6.0e-6), and the two odd candidates #272 could not confirm (S3 failed, spread 1.8e-1 and 1.8e-2 over ray angles) are converged zeros of this code:
D = 5 odd −6.78046383035 + 0.467538644698 i (5.1e-4 from #272's mean, A and B differ by 2.1e-14) and D = 4 odd −7.21379331674 + 0.26740794066 i (4.5e-3 from #272's mean, A and B differ by 1.8e-8), each with winding 1. This disagrees with
#272's reading of them as "not a zero" and is reported, not settled, under "Discrepancies".

| acceptance (issue #292) | verdict | numbers |
|---|---|---|
| both zeros to 1e-4 | **met** | 3.4e-6 (D = 5), 4.9e-6 (D = 4); ZERO-D5-even, ZERO-D4-even |
| Pöschl–Teller n = 0, 1, 2 to 1e-8 | **met** | PT-n0, n1, n2: 0 and 1.1e-15 at N = 60, 15 digits; ≤ 4.8e-35 at N = 120, 40 digits |
| a plant with a power-law tail beside a cut | **met** (1/l² tail; see "Limits") | TAIL: 1.3e-8 (N = 16000), 8.2e-12 (N = 32000), the exact zero 0.0883 from the cut |
| each zero at two settings | **met** | A (N = 4000, 15 digits) and B (N = 16000, 40 digits): differ by 9.6e-15 and 2.0e-8 |
| every check can fail | **met** | 10 mutations, each fires exactly its declared set (below) |
| no start from #272's value | **met** | BLIND-D5-even, BLIND-D4-even: the box holds one zero; bisection lands within 1.3e-5 and 1.1e-3 of the converged zero at N = 500 |

## Checks

`python3 ellis_qnm2.py run`: 31 checks, 31 pass, exit 0, 193 s on a slow 8-core machine (output of record; `conv` appended). Status words: SYM and BG are *checked symbolically* or by quadrature; everything else is *numerical evidence*.

| group | checks | verdict |
|---|---|---|
| SYM-BG (n = 2, 3, closed form), SYM-OP, SYM-CONS, SYM-X (n = 2, 3) | 9 | all pass: the operator derived from the linearized Ricci equations equals #272's p and q; the g term is −2(n−1)g/r₀ |
| BG (n = 2, 3) | 2 | pass: R_ab = 0 integrated from the throat, first integral to 5e-12, closed form √(1 + l²) to 3.2e-12, l(x) to 9e-13 |
| ENG-IND (n = 2, 3) | 2 | pass: exponents 0 and 3/2 at the throat |
| PT-n0, n1, n2 | 3 | pass |
| TAIL | 1 | pass |
| ANCHOR-D5, D4 | 2 | pass: unstable W² to 8.5e-17 and 2.3e-15 relative to #195's crate |
| ZERO (six zeros) | 6 | pass |
| BLIND-D5-even, D4-even | 2 | pass |
| WIND (four zeros) | 4 | pass: winding 1, largest phase step 0.23 rad |

### Controls on the runs of record

Each mutated run exits 1 and fires exactly the set declared in the design (`runs/mut/` in the raw folder).

| mutation | fired (record) |
|---|---|
| `wrong_p` | SYM-OP-n2, n3, SYM-CONS-n2, n3 |
| `bg_exponent` | SYM-BG-n2, n3, BG-n2, n3 |
| `engine_B` | SYM-X-n2, n3, ENG-IND-n2, n3 |
| `engine_q` | SYM-X-n2, n3, ANCHOR-D5, D4, ZERO-D5-even, D4-even, D4-even-2, D4-odd |
| `pt_V`, `pt_parity` | PT-n0, n1, n2 (each) |
| `tail_nu` | TAIL |
| `trunc` | PT-n0..2, TAIL, six ZERO, BLIND (2), WIND-D4-even, WIND-D5-odd-cand, WIND-D4-odd-cand (15) |
| `parity_swap` | ANCHOR (2), six ZERO, BLIND (2), WIND-D5-odd-cand, WIND-D4-odd-cand (12) |
| `wind_shift` | the four WIND checks |

## Convergence

From `python3 ellis_qnm2.py conv` (in the output file; the zero of F_N, each N started from the previous root, 15 digits):

| N | D = 5: \|W(N) − W(32000)\| | D = 4: \|W(N) − W(32000)\| |
|---|---|---|
| 500 | 1.3e-5 | 1.1e-3 |
| 1000 | 1.1e-7 | 9.3e-5 |
| 2000 | 1.3e-10 | 2.8e-6 |
| 4000 | 1.0e-14 | 2.0e-8 |
| 8000 | 3e-16 | 1.9e-11 |
| 16000 | 7e-16 | 6e-17 |

The log of the error falls linearly in √N: the slope is about −0.27 at D = 4 (1000 to 8000) and about −0.5 at D = 5 (500 to 2000). The zeros sit at π − 0.058 (D = 4) and π − 0.088 (D = 5) in arg W.
The coefficient is about twice the crude estimate 2√(2|W|) sin(δ/2) of the design (0.13 and 0.26); the form exp(−c√N) holds, the estimate's constant does not.
Precision at N = 4000, D = 5:
6 digits is off by 6.6e-7, 10 digits by 1.1e-10, 12 by 1.2e-12, 15 and 40 by 1e-14: the precision setting does not matter above 12 digits, and the two settings differ in N, not in the answer.

## Discrepancies and things to know

- **The two odd candidates.** #272 reports −6.781 + 0.467 i (D = 5 odd) and −7.218 + 0.266 i (D = 4 odd) as not zeros (S3 failed; spread 1.8e-1 and 1.8e-2). This code finds a converged zero 5.1e-4 and 4.5e-3 from #272's means (inside its spreads), with winding 1 on a circle of radius 0.05.
  Both codes rest on the same operator and sheet, so this is evidence that #272's S3 verdict was a limit of the ray method, not proof; it is not applied to #272's note here.
- D = 4 even, second zero: this code −5.66677967 + 0.24748733 i, #272 −5.66677 + 0.24749 i: they do not round to the same fifth decimal (1.0e-5 apart; #272's own spread 3.5e-5).
- The plant's tail is c/l², not Ellis's 1/l⁴ (in the canonical variable, V ≈ 3/l⁴ at D = 4). No closed-form potential with a 1/l⁴ tail and a known zero was found. What the plant tests is the engine's selection of the outgoing solution at an algebraic tail with a cut,
  at the same distance from the cut as #272's D = 5 zero. The Ellis tail itself is tested only through the zeros.
- The engine does not use r(l), so there is no background solver to plant. BG integrates R_ab = 0 for the check only. D = 4's closed form is the plant for that integrator.
- The design's bars marked *(dev)* (TAIL 1e-7 and 1e-9, the spread bars, BLIND 2e-3) were set after development numbers; none was changed after the run of record.
- A first BLIND (secant starts on a grid) failed in development: secant from 0.1 away lands on the real zeros of F_N (the discretized cut). It was replaced by the argument principle before the design was written.
- `conv` and the line in `ellis_spectrum.md` were added after the runs of record; the `run` code is unchanged from the design copy (the diff is the `conv` function, its dispatch and one docstring line).
- The truncation's convergence rate is *numerical evidence* (the table), not proved.
- The design says #272's D = 5 zero is 0.0873 from the cut; arctan(0.3743/4.2347) = 0.0882 (the tail plant's 0.0883 matches the latter). The design text is left as saved.

## Limits

- The operator, the throat conditions and the sheet are shared with #272 (table under Design). The operator was derived again (SYM-OP), not from a different gauge. A wrong physical model would pass both codes.
- The zeros confirmed are those #272 found, in Im W > 0; the second sheet, |W| < 0.2 and the full list of zeros are not scanned. BLIND covers boxes of 0.6 around the two required zeros only.
- The truncated residual F_N has real zeros on the negative axis (the cut). Zeros closer to the cut than about 0.04 rad would need N well above 10⁴.

## Recommended tasks

1. **Apply the result to #272's note.** What: record that the second-method criterion is met for the two near-cut zeros (and the two other confirmed zeros), with the candidates' status as the coordinator decides. Accept: the note's S3 row and "Limits" line match this note.
2. **Test the two odd candidates with the shooting code at the engine's positions.** What: run #272's Wronskian along rays at −6.78046 + 0.46754 i and −7.21379 + 0.26741 i with the zero polished from the engine as the start. Accept (can fail): the Wronskian root is within 1e-3 of the engine's at four ray angles, or the spread stays above 1e-2 and the engine's zero is an artifact of the shared operator.
3. **A different-gauge operator check.** What: derive the master equation in a gauge-invariant variable and put the same engine through it. Why: the operator is the one thing both codes share. Accept: the same zeros to 1e-6.
4. **Task 2 of #272 (the second sheet and |W| < 0.2) with this engine.** What: continue F_N across the cut with a Nollert-type remainder, with a plant of a known second-sheet pole (the Bessel plant at arg(Wz) beyond π). Accept: the plant to 1e-6.

## Files

`ellis_qnm2.py`, `ellis_qnm2_output.txt` (the run of record, exit 0, then `conv`), this note, one pointer line under recommended task 4 of `ellis_spectrum.md`. Raw: `negative-mass-raw/I292-negative-mass-sprite2` (README, `DESIGN.md` saved 2026-12-24 12:24 UTC before the runs, `dev/`, `runs/`, `runs/mut/`).

## Coordinator's review (#292)

Read: the saved design (raw `DESIGN.md`, saved at 12:24 UTC seconds before the runs of record, with the script as it stood then
in `DESIGN.script_at_design.py`), the report and the diff. The files are those the task names. The script imports neither
`ellis_spectrum.py` nor any of its code; it reads `ellis_spectrum_output.txt` only as the reference values.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, mpmath 1.3.0 without gmpy2, one thread, `nice -n 10`), from
this directory, into raw `I292-negative-mass-sprite2/mac_review`:

```
python ellis_qnm2.py run
python ellis_qnm2.py run --mutate=engine_q
```

- `run`: 31 of 31, exit 0, 131 s. Every line equals the sprite's except BG-n2 and BG-n3, whose quadrature residuals differ at the
  1e-12 level (bars 1e-9 and 1e-8). The zeros, at both settings, are equal to all printed digits.
- `engine_q`: 8 fail, exit 1: SYM-X (2), ANCHOR (2), ZERO-D5-even, ZERO-D4-even, ZERO-D4-even-2, ZERO-D4-odd, the declared set.

Remarks.
- The two acceptance bars (1e-4 for the zeros, 1e-8 for Pöschl–Teller) come from the issue. The bars marked *(dev)* in the design
  (the tail plant, the spreads, BLIND) were set after development numbers. None of them decides the acceptance.
- The tail plant has a c/l² tail, not Ellis's 1/l⁴. It tests the method beside a power-law cut, not beside this cut.
- The odd candidates. This code finds converged zeros, with winding 1, at both points #272 left as "not a zero". The two codes share
  the operator and the sheet, so the disagreement is about #272's ray method or this series, and it is open. It is recorded in
  `ellis_spectrum.md` beside #272's statement, which is not changed.

Status: both near-cut zeros confirmed to 1e-4 by a second method (*numerical evidence*); the background and the operator
*checked symbolically*.
