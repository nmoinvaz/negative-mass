# The conical ODE at η = 0 without a leading-power hypothesis, and across F² = η² + 1

November 2026, issue [#185](https://github.com/nmoinvaz/negative-mass/issues/185). Script [`conical_eta0.py`](conical_eta0.py), its stdout
[`conical_eta0_output.txt`](conical_eta0_output.txt); it imports [`det_classify.py`](det_classify.py) and calls the binary of the crate
[`conical_global/`](conical_global/) (#167) unchanged. It continues [`conical_global.md`](conical_global.md) §2 and §5. Status words as in AGENTS.md:
**proved** (by hand), **checked symbolically**, **numerical evidence**, **conditional**. Nothing here is certified: no enclosure is computed. Every number
quoted below is in the output file.

## Answer

**H₀ (a leading power cη^p) is replaced by a weaker hypothesis, and the exclusions it carried are now conditional on that one.** With t = ln η, the equation
N = 0 is, exactly, an autonomous second-order equation N₀(F, F_t, F_tt) = 0 that factors into two branches, perturbed by η² and η⁴. A Newton-polygon
table over exponential-logarithmic leading behaviors (powers of η times powers of |ln η|, and slower classes) lists every balance. Besides the powers of
#167 it holds one class #167 did not have: F − f ~ 2(1 − f²)/(f |ln η|), with F′ ~ 1/(η ln²η) (not C¹). The form F′ ≈ p₀/η, p₀ ≠ 0, is not a local
solution of any branch; the 15 inward walks that reach it are slow transients that end at a fold. At the curve F² = η² + 1 the three `a3->0` ends are not ends:
the solution crosses the curve analytically.

| question | answer | status |
|---|---|---|
| η⁴N in t = ln η | η⁴N = N₀ + η²N₂ + η⁴N₄ exactly, no odd powers; N₀ = −2AB, A = F(P − Q) − P² = −η²(FF″ + F′²), B = (F² − 1)Q² + 2FP²Q + 2FP³ + 2P⁴ (P = ηF′, Q = η²F″ + ηF′) | **checked symbolically** |
| F(0) = f ∉ {0, ±1}, F′(0) = g ≠ 0, F ∈ C¹ | F″ → −g²/f; the analytic two-parameter family is the only one. The other two roots of the cubic are a double root F″ ≈ −g/η at leading order, which makes F′ ~ −g ln η unbounded; closure fails on 0 < \|η\| < η₁ (#349: O₋ = −8g(f² − 1)/η + …, O₊ = −2g³(f² + 1)/(f² − 1) η³ + …) | **proved** (leading coefficients **checked symbolically**) |
| exponents of F − f = ce^{pt}Tʳ, f ∉ {0, ±1} | face g(p) = 2f(f² − 1)p⁵(p − 1): p = 1 (F′(0) ≠ 0, branch A) or p = 0 (slower, next row); no p > 1 with or without logarithms | **checked symbolically**; **conditional** on H_EL |
| slower approach F → f (f ∉ {0, ±1}) | F − f = cT⁻¹, c = 2(1 − f²)/f, T = −ln η; P = ηF′ = cT⁻²; exists for every such f (one root of B). Orbits start at t = −13.8 and reach T = 4·10⁵ with the balance to 0.3% | balance **checked symbolically**; orbits **numerical evidence** |
| f = 0 | p = ½ (F ~ √η, branch A) or an algebraic class F = ±(3/2)T^{−1/2}; no other p. The algebraic class is a saddle of the leading system (eigenvalues 3/4 and −1), one orbit per sign, the separatrix between F − f ~ c/\|ln η\| (f > 0) and the fold; shooting on P₀ gives F, P, Q within 0.55 % of the balance at T = 10⁵ (#346, [`conical_classes.md`](conical_classes.md)) | **checked symbolically**; **conditional** on H_EL; orbit of branch II **numerical evidence**, its existence **proved** (by hand, stable manifold; independent review pending) |
| f = ±1 | p = 1, and p = 2 with c = ±2/5 (the even solution of #167); no algebraic balance; closure fails on 0 < \|η\| < η₁ (#349: O₋ = −4(24g² + 1)/3 + …, O₊ = −g²η²/3 + … on F(0) = 1; −3712/125 η² and −288/3125 η⁶ on the even solution) | **checked symbolically**; **conditional** on H_EL |
| F → ∞ | F ~ cη^{−2/5} (g(p) = 2p⁴(2p + 1)(5p − 2)), c free (translation); an open set of orbits (a sink as t → −∞ with rates η^{1/2}, η^{4/5}); five starts reach T = 10⁵ with F/(cη^{−2/5}) = 1 to 1e-5 (#346); not regular | **checked symbolically**; orbits **numerical evidence** |
| P = ηF′ → p₀ ≠ 0 (F ~ p₀ ln η), and F ~ ln T, ln ln-type growth | no admissible balance: the only tie has Q ~ T^{−1/2}, which a bounded P cannot have; the dominant monomial F²P⁴ stands alone for Q ~ T^{−θ}, θ ≥ 1 and for P = aT^{−m}, 0 < m ≤ 1 | **checked symbolically**; **conditional** on H_EL |
| #167's 15 FLOOR flows | below η = 10⁻⁶ each stays on branch II (B = 0 to 4.7e-13 at the floor, neglected terms ≤ 1.3e-14), with P^{−1/2} linear in t at slope √κ/2 (κ = 2F/(1 − F²)) to 0.23%, and reaches the fold of B at t_fold from −16.4 (η = 7.6e-8) to −299.2 (η = 1e-130); none reaches η = 0 | **numerical evidence** |
| the three `a3->0` ends of #167 | the solution crosses F² = η² + 1 at η_κ = η* + 3.62e-9 (1.5, 3000), η* + 9.76e-9 (±2, ±3000), with F, F′, F″ finite (F″ = −5607.75, ∓4547.85) and F′ = η/(2F) + y_∞, y_∞ = 1.95e-5, ±4.39e-5. No log end | normal form **checked symbolically**; crossing **numerical evidence** |
| C¹ or C² across the curve | C^ω at the crossing: F″ finite, and the physical ODE integrated back from the crossing reproduces the crate's state at η* + 10⁻⁴ to 4.2e-9 and 3.0e-9. Not C¹-by-rule: F′ is above η/(2F) by y_∞ ≠ 0 | **numerical evidence** |

H_EL: F − f (or F, or P) has a leading behavior c e^{pt}Tʳ with p finite and r real, or an algebraic or logarithmic one (T^{−γ}, T^{1−m}, ln T). It replaces H₀ and
admits logarithms and the slower classes; it still excludes flat approaches (such as e^{−1/η}), oscillating ones, and orbits that do not tend to a leading monomial.
The linear part is real: the exponents of A = 0 at f ≠ 0 are {0, 1} and at f = 0 {0, ½}, so no spiral arises at the fixed line; periodic orbits of branch II are not excluded.

## 1. The reduction

With P = ηF′, Q = η²F″ + ηF′ and s = η², N = η⁻⁴(N₀ + sN₂ + s²N₄), where N₂ = F²P²Q² + 4FP⁴Q − 2FQ³ + 4P⁶ − 3P²Q², N₄ = P²(P⁴ − Q²) and N₀ = −2AB (`reduction`).
A = −η²(FF″ + F′²) = −(η²/2)(F²)″: A = 0 is F² = a + bη, the family of #167 §2 (F = √(a + bη), F ~ √η at a = 0). B = 0 is a quadratic in Q: branch II. At η = 0
the equation is the t → −∞ end of an asymptotically autonomous system whose perturbation is exponentially small.

## 2. The balance table

The code (in the script; Newton polygon, exact rationals) takes E(F, P, Q; s), a regime and the monomials' weights, and returns the exponents where two or more monomials tie,
the truncated equation and its roots. `planted` tests it on six equations with known local solutions, through the same code path:

| planted equation | exact solution | returned |
|---|---|---|
| Q = 0 | F = a + p₀ ln η | P → p₀, p₀ free |
| Q² − 2P³ = 0 | F = f₀ + 2/(t₀ − t) | γ = 1, c = 2 |
| Q − P² = 0 | F = −ln(t₀ − t) | m = 1, a = 1 |
| Q − P + 9.25F = 0 | F = e^{t/2} cos 3t | roots ½ ± 3i |
| Q − P + F/4 = 0 | F = e^{t/2}(1 + 2t) | root ½, multiplicity 2 |
| F(P − Q) − P² = 0 | F² = a + bη | p = 1 (f ≠ 0), p = ½ (f = 0) |

On N (`table`):

| regime | result |
|---|---|
| F = f + ce^{pt}, f generic | g(p) = 2f(f² − 1)p⁵(p − 1): the leading coefficient of #167 §2, now for every ansatz with logarithms (a factor Tʳ does not change g) |
| F = f + cT^{−γ}, f generic | tie of PQ² and P⁴ at γ = 1: (f² − 1)Q² + 2fP³ = 0 gives c = 2(1 − f²)/f |
| f = 0 | g(p) = −2p⁵(2p − 1); algebraic tie at γ = ½, c = ±3/2 |
| f = ±1 | tie at σ = 2/p = 1: 64c³(5c ∓ 2) = 0, c = ±2/5 at p = 2; for σ > 1 g(p) = 4p⁴(p − 1)(2p + 1) (p = 1) |
| P → p₀, Q ~ T^{−θ} | the only tie is at θ = ½ < 1; for θ ≥ 1 the face is F²P⁴ alone: p₀ = 0 |
| P = aT^{−m}, 0 < m ≤ 1 | no tie |
| F = ce^{−pt} large | g(p) = 2p⁴(2p + 1)(5p − 2): p = 2/5 |

A balance is a necessary condition. Existence is established only for p = 1 (the analytic family), p = ½ at f = 0 and p = 2 at f = ±1 (the series of #167, checked symbolically there)
and for the class F − f ~ cT⁻¹ (below). The classes at f = 0 (algebraic) and F ~ η^{−2/5} are integrated on branch II in #346; the log-type growth is a balance only.

## 3. A C¹ solution through η = 0

At η = 0, a₃ = a₂ = 0, a₁ = 2g²f(f² − 1), a₀ = 2g⁴(f² − 1), so N_{F″} ≠ 0 at the finite root F″ = −g²/f, and the part a₃F″² + a₂F″ + a₁ is 2f(f² − 1)(ηF″ + g)² at orders η², η, 1
(`ift_row1`). A real solution with F′ → g keeps F″ bounded, so it is on the finite root; Picard–Lindelöf on F″ = G(η, F, F′) gives the analytic family of #167 §2 as the only one. This
removes H₀ from the first row of §2 for C¹ solutions.

## 4. The 15 FLOOR flows and the class F − f ~ c/|ln η|

At the floor each of #167's 15 states has B = 0 (relative 4.7e-13) with Q < 0. Along B = 0 with Q = (FP² − √D)/(1 − F²), D = P³(F²P + 2(1 − F²)(F + P)), P grows as t falls:
P^{−1/2} is linear in t, with slope √κ/2 (κ = 2F/(1 − F²)), until the fold of B. F′ ≈ p₀/η read at η = 10⁻⁶ is P at that instant, not a limit. The other root, Q > 0, is the class
F − f = cT⁻¹: P^{−1/2} falls with slope √κ/2 toward t → −∞, P → 0 (`iia_exists`: three orbits to T = 4·10⁵, P T²κ/4 = 0.9995, 0.9979, 0.9997; c from F to 0.3%). Its F is continuous at η = 0
with F′ ~ 1/(η ln²η) and no C¹ crossing. The inward walks of the family on #167's grid all arrive on Q < 0.

| (F_∞, C) | P at 10⁻⁶ | t_fold | | (F_∞, C) | P at 10⁻⁶ | t_fold |
|---|---|---|---|---|---|---|
| (0.25, 30) | 1.73e-2 | −18.53 | | (0.5, 1000) | 1.81e-3 | −57.06 |
| (0.25, 100) | 4.03e-3 | −41.75 | | (0.5, 3000) | 4.66e-4 | −99.57 |
| (0.25, 300) | 1.11e-3 | −82.96 | | (0.75, 1000) | 1.20e-2 | −27.26 |
| (0.25, 1000) | 2.94e-4 | −165.79 | | (0.75, 3000) | 1.84e-3 | −45.43 |
| (0.25, 3000) | 9.17e-5 | −299.23 | | (−0.5, −C) | mirror of (0.5, C) | same |
| (0.5, 100) | 6.07e-2 | −16.39 | | (0.5, 300) | 1.01e-2 | −30.24 |

The continuation drops the terms η²N₂ + η⁴N₄ (at most 1.3e-14 of the leading terms along every path). #183's 188 floor points were not continued.

## 5. The curve κ = F² − η² − 1 = 0

a₃ = 2Fη²κ. On the escaping root F″ ≈ −a₂/a₃. With w = a₃F″ the cubic is monic, w³ + a₂w² + a₁a₃w + a₀a₃² = 0, regular at a₃ = 0, and (η, F, F′)′ = (a₃, F′a₃, w) is a regular flow in a
parameter τ with dη = a₃dτ. κ = 0 is invariant. On it a₂ = 2gη²(2g(η² + 1) − Fη) vanishes at g_e = η/(2F), where κ′ = −η, a₁ = η⁶(η² + 2)/(4F³) ≠ 0 and both eigenvalues are −β,
β = 2Fη³ (a 1:1 resonance). With κ = −ε², F′ − g_e = εY, w = εω the cubic is, to leading order, ω(ω² + βYω − a₁α) = 0 (α = 2Fη²) and on the
escaping root dY/dτ = ½√(β²Y² + 4a₁α), solved by Y = (2√(a₁α)/β) sinh(β(τ − τ₀)/2) (`kappa_symbolic`). Y rises through 0 and then to +∞: y = F′ − g_e tends to
y_∞ = c√κ_z, c = η√(η² + 2)/(2√2F²), where κ_z is |κ| when F′ = g_e. In this leading-order normal form no orbit reaches κ = 0 with y = 0, so the log end does not occur (**conditional** on the truncation).

| point | η_κ − η* (crate) | F | F′ − η/(2F) = y_∞ | y_∞ / (c√κ_z) | F″ at κ = 0 | \|η_κ − x*_ref\| |
|---|---|---|---|---|---|---|
| (1.5, 3000) | 3.62378e-9 | 1.48665314702 | 1.95064e-5 | 1.00017 | −5607.753422 | 3.52e-9 |
| (2, 3000) | 9.76452e-9 | 1.97967364866 | 4.39187e-5 | 1.00022 | −4547.849256 | 9.7e-9 |
| (−2, −3000) | 9.76452e-9 | −1.97967364866 | −4.39187e-5 | 1.00022 | +4547.849256 | 9.7e-9 |

Fifty digits; |κ| < 1e-28 at the end; the two step sizes (2% and 1% of 1/β) agree to 1e-8; the mirror is exact; N/scale ≤ 1e-51. At leading order y = y_∞(1 − |κ|/κ_z), so y is
linear in η through the crossing and F″ = −cη/√κ_z there; the integrated F″ equals it to 1.0001 and 1.00015 (printed, not a check). At the crossing state a₂ = βy_∞ ≠ 0 and the finite roots of
a₂x² + a₁x + a₀ = 0 are simple, so the solution is real-analytic there by the implicit function theorem. The large F″ is the plateau −cη/√κ_z (F″ = −693 at 10⁻⁴ above η*, −5301 at 10⁻⁶,
−5604 at 3e-8, −5607.75 at the crossing) and is what the locator reads as an exponent near 1. The crate's refined walk (R ≤ 1e-8) stops 3.5e-9 and 9.7e-9 from η_κ, so it read a
singularity of the Taylor series within 1e-8 of the crossing; the integration finds F, F′, F″ regular on the real axis at and below η_κ, which is what a complex pair near the real axis would give
(#207 found 10 of 126 ends of that kind). The location of that pair is not found here. The independent check integrates the physical ODE F″ = root of N in η, upward from the crossing state (κ = −1e-28,
F″ = −a₁/a₂, the finite root) to η* + 10⁻⁴: F, F′, F″ differ from the crate's state by 4.2e-9 and 3.0e-9, the same at both step sizes (`kappa_retrace`). Both integrations use N and the same root
tracking; the first has no division by a₃.

Below the crossing the continuation passes the discriminant of the cubic at Y = 2√(a₁α)/β: the orbit is tangent to it (Y = Y_f cosh), so the analytic continuation is the one that switches root there
and a singular solution Y ≡ Y_f also passes through the point. The tracked physical ODE at (1.5, 3000) gives F′ − F′_e = 2.5e-5, 7.6e-5, 5.8e-4 and F″ = −5607.7, −5613.0, −5638.8 at 1e-9, 1e-8, 1e-7
below the crossing (information, not a check: the tracker changes root at (2, 3000)). For #203: at these three points a C¹ rule is not needed to leave the log end; the solution is analytic at the crossing. Whether
every one of #183's 126 ends is of this kind is not decided here (the 10 of 126 that read as complex pairs in #207 are).

2026-12-24 (#345, numerical evidence): below the crossing the orbit passes the touching point as a near miss at all three points, with a least relative root gap of 1.7585e-4 (point 1) and 2.9051e-4 (points 2, 3), and F(η) is the continuity root to η_κ − 1e-3; see `conical_below.md` §3.

## 6. What `conical_global.md` should now say (proposed; not applied)

§2, table rows:

| local form at η = 0 | result | status |
|---|---|---|
| F′(0) ≠ 0, F(0) ∉ {0, ±1}, F ∈ C¹ | F″(0) = −F′(0)²/F(0); the analytic two-parameter family is the only C¹ solution | **proved** (#185) |
| F − f = ce^{pt}Tʳ, f ∉ {0, ±1} | p = 1 only (T = −ln η, any r); no p > 1 | **conditional** on H_EL (#185), not on H₀ |
| F − f ~ 2(1 − f²)/(f \|ln η\|), f ∉ {0, ±1} | local solutions with F′ ~ 1/(η ln²η); not C¹ | balance **checked symbolically**, orbits **numerical evidence** (#185) |
| F(0) = 0 | p = ½ (F ~ √η) or F ~ ±(3/2)T^{−1/2}; no other | **conditional** on H_EL |
| F(0) = ±1 | p = 1, or p = 2 with c = ±2/5; no algebraic class | **conditional** on H_EL |
| F′ = p₀/η, p₀ ≠ 0 | not a local solution of N₀ = 0 (no admissible balance); the 15 inward walks that read it are branch II transients and end at a fold | **checked symbolically**; flows **numerical evidence** |

§2, last paragraph (the κ curve): "At the three points ((1.5, 3000), (2, 3000), (−2, −3000)) the solution does not end: it crosses κ = 0 at η* + 3.6e-9 and η* + 9.8e-9 with F″ finite; the walk of record stopped on a
complex pair of the Taylor series within 1e-8 of the real axis (#185, **numerical evidence**)." §3, the FLOOR row: "15 flows reach η = 10⁻⁶ with p = ηF′ slowly varying: continued below the floor along branch II they end at a fold at
η_fold from 7.6e-8 to 1e-130 (#185)." §5, the last bullets: replace "solutions whose approach to η = 0 is not a leading power (H₀)" by "flat, oscillating, or non-monomial approaches (H_EL of #185)", and "solutions that are only C¹ or C² at the log
points" by "the continuation below the crossing past the discriminant of the cubic (#185 §5)".

The warp README: this checkout has no `notes/warp/README.md`; the line for the notes list, wherever it is kept: "conical_eta0.md: the conical ODE at η = 0 without a leading-power hypothesis (the classes, the 15 floor flows) and the
crossing of F² = η² + 1 at #167's three a3->0 points (#185)."

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `conical_eta0.py`, `.md` and `_output.txt`, the files the issue names.
- **Rerun on the Mac** (raw `I185-mac-review`): with the crate built in the review tree, 9 of 9 checks and 8 of 8 controls, each
  firing its targets only, with the record's verdict lines. Two earlier attempts failed on my side (crate not built; a log folder that
  did not exist).
- **Independent check** (`ind185.py`, own sympy, shares only N). The reduction η⁴N = N₀ + η²N₂ + η⁴N₄ with N₀ = −2AB, no odd powers.
  N(η = 0) = 2F′²(F² − 1)(FF″ + F′²), so row 1's F″(0) = −g²/f. The new class's balance: B's T⁻⁶ coefficient is 2c²(cf + 2f² − 2),
  zero at c = 2(1 − f²)/f, where N₀ = O(T⁻⁹). F′ ~ p₀/η gives A, B growing with F, so it is not a local solution. Mutations `c33`,
  `cfac` and `p0` fire; amendment A1 tightened my own K3, whose first order test could not fail.
- **Applied.** `conical_global.md`: §2 gains the #185 table and H_EL, the κ-curve paragraph and the FLOOR row are updated, and §5's
  bullets name H_EL and the continuation past the discriminant.
- **Follow-ups.** Task 1 is added to #203 and task 3 to #204, which already ask for those walks. Tasks 2 and 4 are #345 and #346.

## 7. Checks, controls, what is assumed

Nine checks pass in the run of record (`python3 notes/warp/conical_eta0.py` from the repository root with the project's Python (sympy, mpmath, numpy, scipy), after `cargo build --release` in `notes/warp/conical_global`; 43 s, then the eight controls, 119 s, exit 0; the first run, before one printed quantity was added, passed the same). Each control
changes one input and fires on its target check only:

| control `--mutate=` | change | target |
|---|---|---|
| `red-factor` | B with 3FP³ | `reduction` |
| `bal-weight` | the weight of Q in the algebraic regime is γ + 1 | `planted` |
| `n-c33` | `conical_N(c33=3)` | `table`, `kappa_symbolic` |
| `ift-sq` | the perfect square's coefficient 3f(f² − 1) | `ift_row1` |
| `floor-sign` | the Q > 0 root for the continuation below the floor | `floor15` |
| `iia-sign` | the Q < 0 root for the P → 0 orbits | `iia_exists` |
| `cross-root` | the flow follows the root −a₀a₃/a₁ | `kappa_cross` |
| `retrace-root` | the retrace takes the root −a₀/a₁ | `kappa_retrace` |

Checked symbolically (sympy): the reduction and factorization, the balance table, the leading coefficients of §3, the identities of §5. By hand, not coded: the Picard–Lindelöf step of §3; the exact solution of the
scaled flow's Y equation is checked symbolically, the statement that the truncation to leading order governs the crossing is **conditional** (errors are O(ε), not bounded here). Numerical evidence: every integration. Assumed:
N from #65's D as in #159; H_EL for the balance rows; the s-terms dropped in the floor continuation (bounded numerically). Not covered: periodic orbits of branch II, flat and oscillating approaches, the 188 floor points of #183 and the 126 κ-curve
ends of #183 (#203), the continuation below the crossing past the discriminant, their existence in the full N = 0 (with the η²N₂ + η⁴N₄ terms); closure at the middle interval (#374).

Raw folder `I185-mac` of negative-mass-raw: README with the criteria written before the run of record (and amendment A1), the dev logs and probe scripts, `record/run_01` and the run of record `record/run_02` with the controls' logs. The crate's libraries are used
as published; no library change was needed.
