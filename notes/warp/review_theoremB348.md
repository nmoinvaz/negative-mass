# Independent review of #348's Theorem B′ and the O± leading terms

December 2026, issue [#573](https://github.com/nmoinvaz/negative-mass/issues/573). Script
[`review_theoremB348.py`](review_theoremB348.py), its stdout [`review_theoremB348_output.txt`](review_theoremB348_output.txt).
It reviews [`theoremB_deriv348.md`](theoremB_deriv348.md) (#348), reading [`conical_attraction.md`](conical_attraction.md)
(#168, Theorem A and §1) and [`conical_closure.md`](conical_closure.md) (#172, §4–§5) first. Status words as in AGENTS.md:
**proved** (by hand), **certified** (computer-assisted, code named), **checked symbolically**, **numerical evidence**.
Each step of #348 is marked **confirmed**, **gap** or **error**. Gaps and errors are reported here and not fixed in #348.

## Answer

The review does not fail. Every step of #348 §1–§5 is **confirmed**; four of them carry a **gap** (a lemma stated more
narrowly than used, an unwritten trivial case, two undefined symbols, one loose enclosure). There is no **error**. None of
the gaps changes a statement, and none needs a hypothesis the note does not list.

| acceptance criterion | result |
|---|---|
| each step marked confirmed, gap or error | 24 steps: 20 confirmed, 4 confirmed with a gap (§3), 0 errors |
| no step needs an unlisted hypothesis | none found. What #348 leans on without re-proving is listed in §6 |
| own code reproduces the M₁ constants at one (F_∞, C, η₀) | at (1, 0, 45): M₁(F, p, q) = 9.403, 46.2, 197.5 against the note's 9.41, 46.3, 198 (0.08 to 0.25 %); at (1/3, −1, 34) 2.918, 13.71, 58.76 against 2.92, 13.8, 58.8. M₁(θq) is **not** reproduced: 859 against 1.55e3 (the note's enclosure of S₁ and its partials is looser than mine; with the note's printed enclosures my code gives 1548, §4) |
| own code reproduces route B's −64G³ and 64G | yes, through two derivations (§5) |
| a mutation fires for each | 12 controls, each fires on its target (§7) |
| gaps and errors reported on this issue, not fixed in the note | §3 and §6; the note is untouched |

What this supports: Theorem B′ (m = 1, 2, 3, for F, p, q, θq) and both routes to ρ³O₊ = −64F_∞³η⁻⁴ + … and
ρ³O₋ = 64F_∞η⁻⁴ + …, on top of #168 Theorem A and the closure-side facts of #172 §1 and §7. Moving #172's row
"closure fails on η > η₀ for an actual solution with a limit" from *conditional* to **proved** is supported, with the
standing assumptions of §6. The constants of #348 §4 are valid upper bounds (**certified**, now reproduced for F, p, q).

## 1. Order of work, and what the code shares

1. Read #168 (Theorem A, §1) and #172 (§4–§5). Did not open `theoremB_deriv348*` yet.
2. Wrote and ran an own check of every statement in the issue (§2), with own Ricci tensor, series solver, O pipeline
   and integrator. Scratch results fixed the targets: ν⁴ coefficients −64F³, 64F; least m; the reduction.
3. Read `theoremB_deriv348.md` and its stdout, which prints the constants and their intermediates. Then wrote the
   constants code (§4) from the formulas of its §3. Its first run gave the numbers reported in §4; no formula was
   changed afterwards (later edits added output and the θq comparison below). So the reproduction of the F, p, q constants
   is not blind to the note's numbers, but nothing was tuned to them.
4. Read `theoremB_deriv348.py` only after that, for one question (why the θq constant differs, §4). I ran it
   earlier (`--no-controls` and one control) without reading it.

`review_theoremB348.py` imports nothing from the repository. It shares with `theoremB_deriv348.py`:
- the typed θ-form A₀ + ν²A₁ + ν⁴A₂ of `conical_limit.md` §1, **as a comparison target only**: N is built here from an
  own 4D Ricci tensor (`ricci`), and the typed form is retyped in the script and compared;
- sympy 1.14.0 and mpmath 1.3.0 (`iv`, 40 digits);
- the numbers of #168 Theorem A's statement (1.14, 50, 58, 9/4, 1/1000), copied;
- #348's §3 procedure (the formulas of Steps 0–5), which the constants code implements. The code is own; the procedure
  is the object under review, so it is shared by construction. What the check adds is that the formulas, applied by
  other code, give the same numbers (§4), and that I rederived each formula by hand (§3).

Not shared: the series solver (own staged solver, symbolic and exact rational), the Laurent-series arithmetic, the
O pipeline (own Schur pivot, own coordinate components, own curl coefficient), the integrator, Lemma 3's sup and the
Lemma 4 box code.

## 2. Own check of the issue's statements (before opening #348)

All in `review_theoremB348.py`; results in the output file.

| item | what was done | result |
|---|---|---|
| N | 4D Ricci tensor of ds² = −dt² + (dx + F(x/ρ) dt)² + dρ² + ρ²dφ²; frame block on (n, ∂ₓ, e_ρ); N = 8 det(ρ²R₃) | equals the typed θ-form exactly; R(e_φ, ·) = 0; N(−G, −p, −q) = N; even in ν (**checked symbolically**) |
| series | own staged solver, F = F_∞ + Σ a_{n,j}ν^n(ln η)^j, odd n allowed | a_{2,0} = −2F_∞ from the edge polynomial −64c³(c + 2F_∞); a_{4,0} free; a_{4,1} = F_∞(F_∞² + 7) forced; odd coefficients 0; every stage system overdetermined and consistent at full rank; a_{n,j}(−F, −C) = −a_{n,j}(F, C); N(F^(8)) = O(ν¹⁶) with log degree 4 at four (F_∞, C) |
| O± | own null pair (Schur pivot at h), k = u_ρ(L₂ ± wL₁), coordinate components, coefficient of dt∧dx∧dρ, w > 0 | ρ³O₊ = −64F³ν⁴ + [8F²(28C − 11F³ − 85F) + 224F³(F² + 7)T]ν⁶, ρ³O₋ = 64Fν⁴ + [−24(4C + 3F³ − 3F) − 96F(F² + 7)T]ν⁶: #172's rows |
| least m | first-order response of ρ³O± to a perturbation of each jet, at (F_∞, C) = (1, 0) | ∂(ρ³O₊)/∂(p, q, θq) = O(ν⁰), ∂(ρ³O₊)/∂F = O(ν⁴); for ρ³O₋ O(ν²) and O(ν⁴). With errors ν^{2m+2}(1 + ln η)^m the least m is **2 for O₊ and 1 for O₋**. The m = 2 jets of the issue are the least that work for O₊ |
| numerics | own 45-digit integration of N = 0 on the huge root from (G₀, ζ₀, η₀) = (1, 1/5, 45), (F_∞, C) fitted at η = 10⁴ | F_∞ = 1.00101194680117416, C = −123.013983339 (#168 M11: 1.00101194680117415, −123.0139833). e_m(η) = \|X − X^(2m)\|/(η^(−2m−2)(1 + ln η)^m) is finite and decreasing in η for X = F, p, q, θq and m = 1, 2, 3 on η = 45…1600. Largest values (η = 45): m = 1: 19.9, 82.6, 346, 1466; m = 3: 3918, 3.27e4, 2.73e5, 2.29e6 |

## 3. Steps of #348, marked

| # | step (#348) | status | how |
|---|---|---|---|
| 1 | §1 variables, (1)–(3), base values ρ̂_e = −64, Ψ = 0, S₁ = 16 | confirmed | by hand; `reduce` checks (1), ẽ′ = Ψ + ε̂′/ρ̂_e and θq̃/σ = G̃S₁ + G̃ε̂′/(2ρ̂_e) exactly on the series at 4 rational points |
| 2 | §1 ρ̂ polynomial of degree 4 in σ, ρ̂(σ = 0) = −e(y² − e)²/4, ρ̂_y = −ey(y² − e) + σπ_y, ρ̂_{g₂} = σπ_g | confirmed | `reduce`; own e* to first order: −2y(g₂ + y − 1), −8(g₂ + 3) at y = 4 |
| 3 | H1 = #168 Theorem A, and the derived sup\|ζ\| ≤ 0.285, ‖ζ‖₁,₁ ≤ 1.14η₀²max(\|ζ₀\|, 50ū), ū = e^{9σ₀/2}σ₀(1 + F_∞²) | confirmed | by hand against the statement of Theorem A (c), (d), (e); (1 + τ) ≤ (1 + t); the bound decreases for \|ζ₀\| > 25ū; G₀ ≤ F_∞ gives u₀ ≤ σ₀(1 + F_∞²) |
| 4 | H2: series through ν⁸, N(F^(8)) = O(ν¹⁶), log degree 4 | confirmed | `series`, own solver |
| 5 | H3: N = 8ρ⁶D | confirmed | N comes out of the own Ricci tensor. #65's lemma and #172 §1 (R = aa − bb, the pair, the Frobenius test) are not reviewed here (§6) |
| 6 | §2 error equations (4): ℓ′ = σz, z′ = −2z + κz + d/2, d by the mean value theorem on ρ̂ | confirmed | the algebra of κ is an identity (`reduce`); the mean value theorem is applied to the scalar function t ↦ ρ̂ on the segment, which lies in the convex box |
| 7 | §2 θq − θq̃ identity | confirmed | by hand and by the exact check in step 1 |
| 8 | Lemma 1 (the constant C): λ(C) exists, λ(C) = λ(C₀) + 4(C − C₀)/F_∞, C = #168's C | confirmed | the integrand is O(e^{−2t}(1 + t)²) given (A1)–(A3), e = O(σ), ρ̂_y, ρ̂_{g₂} = O(σ), ρ̂_e → −64; the slope is the σ coefficient F_∞² + 15 − 4C/F_∞ of ζ̃ (**checked symbolically**). Proof read, not coded |
| 9 | (5): z = −e^{−2t}∫e^{2τ}(κz + d/2), ℓ = −∫σz | confirmed | follows from λ = 0 and ℓ → 0 |
| 10 | Lemma 2 (integrals) | confirmed | by hand; `lemmas` against quadrature at 18 points (tightest ratio 1.0) |
| 11 | Lemma 3 (sups, polynomials) | **gap** | stated for a > 0. It is used with a = 0 (terms n = k of ‖ζ̃‖₁,₁ and ‖ε̂‖₄,₄), where it needs i ≤ j. True in every use (my code raises otherwise); the statement should say so. Grid check passes |
| 12 | Lemma 4 (box) | confirmed | trivial from the triangle inequality; own code reproduces its enclosures |
| 13 | Step 0 (a priori, solution) | **gap** | as step 3. The note takes sup\|ζ\| ≤ 0.285 from "1.14\|ζ₀\|"; that is the sup only for \|ζ₀\| > 25ū. For \|ζ₀\| ≤ 25ū the sup of 1.14(\|ζ₀\| + 50ūτ)e^{−2τ} is at most 1.14·25ū ≈ 0.029 (maximum at τ = max(0, 1/2 − \|ζ₀\|/(50ū)); by hand), so 0.285 stands. The case is not written |
| 14 | Step 1 (a priori, series: G̃_min, ‖ζ̃‖₁,₁, ‖ẽ‖₁,₀, ‖ε̂‖_{k,k}, ‖ε̂′‖₄,₄) | confirmed | own code gives ‖z‖₁,₁ ≤ 613.21 (note 613.21) |
| 15 | Step 2 (box, c_y, c_g, m_e) | confirmed | m_e ≥ 42.493 (note 42.493); box \|y − 4\| ≤ 0.285, \|e\| ≤ 0.05741 |
| 16 | Step 3 (iteration on (5), Lemma 2) | **gap** | every inequality rederived by hand; ‖z‖₄,₄ ≤ 8.8395e8 and ‖d‖₄,₄ ≤ 1.4114e8 reproduced. The text uses G_max and ℓ_max without defining them. I took G_max = G̃_max (G̃ is the factor in every use) and ℓ_max = (9/4)σ₀ + max\|ln(G̃_{min,max}/F_∞)\|. All twelve constants move by at most 0.21 % if ℓ_max is doubled (`constants`) |
| 17 | Step 4 (B_F, B_p, B_q, B_θq) | confirmed | rederived; B_F = 9.6718e7 reproduced |
| 18 | Step 5 (truncation term) | confirmed | the ν^{2m+2} terms have log degree ≤ m: a_{n,j} = 0 for j > n/2 − 1, a_{8,3} = F(F² + 7)³/2, a_{8,4} = 0 at four pairs (`series`) |
| 19 | §4 constants | **gap** (looseness) | F, p, q reproduced to 0.3 %; the θq constants are valid but 1.8 times larger than they need to be (§4) |
| 20 | §4 `numeric` | confirmed | own integrator inward from the series at η = 1000 gives the 12 ratios of the note within 1 % (6.854, 29.86, 144.1 / 26.27, 168.9, 1078 / 100.5, 954.0, 8048 / 383.6, 5377, 6.0e4) |
| 21 | §5 route A | confirmed | §5 below |
| 22 | §5 route B | confirmed | §5 below |
| 23 | §5 Corollary (O± ≠ 0 on {x/ρ > η₁}, no χ on any open subset) | confirmed | given #168 Theorem C, Theorem A for the tail of the solution, and #172 §1 |
| 24 | §7 (the rows a₄,₁ = F(F² + 8), a₂,₀ = −F are declared mutations) | confirmed | `conical_closure.py` lines 62, 63, 65 list `ser-b8`, `ser-a2`, `trunc-b`; `conical_closure_output.txt` lines 94, 95, 97 record them FIRED |

The four gaps: #11 is a lemma stated more narrowly than used; #13 is an unwritten trivial case; #16 is two undefined
symbols; #19 is the looseness of one enclosure. None is a missing hypothesis, and none affects a number.

## 4. The certified constants, with own code

`constants()` in the script implements #348 §3, Steps 0–5, in exact rationals (Fraction and sympy rationals for the
series and polynomials) and mpmath `iv` (40 digits, outward rounding) for exp, log and powers. Own pieces: the polynomial
algebra in (σ, t), Lemma 3 sups, the Lemma 4 box expansion in centred variables, the quotient rule for S₁.

At (F_∞, C, η₀) = (1, 0, 45), own against the note's table (the note rounds up at the third digit):

| m | X | own M_m | note M_m | difference |
|---|---|---|---|---|
| 1 | F | 9.403 | 9.41 | 0.08 % |
| 1 | p | 46.2 | 46.3 | 0.21 % |
| 1 | q | 197.5 | 198 | 0.25 % |
| 1 | θq | 859 | 1.55e3 | −44.6 % |
| 2 | F, p, q | 591, 5283, 2.367e4 | 592, 5.29e3, 2.37e4 | 0.17, 0.13, 0.12 % |
| 3 | F, p, q | 2.299e5, 2.103e6, 9.19e6 | 2.30e5, 2.11e6, 9.20e6 | 0.06, 0.32, 0.11 % |

Intermediates agree to the printed digits: m_e ≥ 42.493, ‖z‖₁,₁ ≤ 613.21, ‖z‖₄,₄ ≤ 8.8395e8, ‖d‖₄,₄ ≤ 1.4114e8,
B_F ≤ 9.6718e7. At (1/3, −1, 34), M₁(F, p, q) = 2.918, 13.71, 58.76 against 2.92, 13.8, 58.8.

**θq.** My B_θq is 1.78e10, the note's 6.93e10. Same formula; the difference is the enclosure of S₁ = (σy(e − y²) + Ψ −
2yY − 2(e − y²))/2 and of ∂_yS₁, ∂_eS₁ on the box. Mine: 21.26, 19.40, 4.380 (and S_g₂ = 0.02341). The note prints 42.47,
76.5, 11.5, 0.02341. The sampled maxima on the box at 354 points are 21.19, 19.05, 3.18, 0.0058, below my enclosures.
`theoremB_deriv348.py` (line 95) builds S₁ as one fraction S1_NUM/(2ρ̂_e) with S1_NUM = ρ̂_e·(polynomial part) + Ψ's
numerator, and bounds the expanded numerator by the sum of absolute coefficients, which loses the cancellation between
the two parts; mine bounds the polynomial part and Ψ separately. With the note's four values in my formula, B_θq =
6.932e10 and M₁, M₂, M₃(θq) = 1548, 4.028e5, 1.647e8, equal to the note's 1548.1, 4.0282e5, 1.6472e8. So the θq discrepancy
is looseness of an enclosure, not a different formula and not an error: the note's constants are valid upper bounds. It
does not reach O±, which needs only that M_m is finite.

**Own constants against own solutions.** At the fitted (F_∞, C) = (1.00101195, −123.013983), η₀ = 45, the constants
are M₁ = 38.1, 172, 733, 3237 for F, p, q, θq, M₃(θq) = 1.06e8; the integrated solution has sups of e_m of 19.9, 82.6,
346, 1466 (m = 1) and 2.29e6 (m = 3, θq). No violation of \|X − X^(2m)\| ≤ M_m η^(−2m−2)(1 + ln η)^m on the 7-point grid,
12 jets. The slack is a factor 1.9 (m = 1, F) to 46 (m = 3, θq). The bound is not sharp for m = 3, as the note says.

The constants are built for the worst case |ζ₀| = 1/4, so `edge` also integrates two solutions on that boundary,
(G₀, ζ₀, η₀) = (0.9, −1/4, 45) and (2, 1/4, 71), both meeting Theorem A's hypotheses and σ₀(1 + F_∞²) ≤ 1/1000, with
(F_∞, C) = (0.900860520855, 98.3830797) and (2.00081773022, −677.814366). Own M_m(X) at those parameters against e_m on 5
radii and 12 jets: no violation; the smallest ratio M_m/sup e_m is 1.237 and 1.497, so for some jet the bound is within
a factor 1.24 of the observed value. The control `edge-c` (a comparison series with C + 1/10) makes it fail.

## 5. Both routes to the ν⁴ coefficients

**Route A** (from the m = 2 jets). Own sympy: ρ³O± = σ(A ± √c·b̃) with A, b̃ rational and even in ν, with denominators
at σ = 0 equal to G²rs² (A), G⁴s⁴ (b̃) and r⁴ (c), where (r, s, s₁) = (p/σ, q/σ, θq/σ) (the note's "G²rs², G⁴s⁴, r⁴"),
c(J₀, 0) = 1/4 and A(J₀, 0) = b̃(J₀, 0) = 0 at J₀ = (F, 4F, −8F, 16F). So Ω± is smooth near (J₀, 0) and vanishes there.
With the jets of F^(4) and a₄,₁ = B left free the ν⁴ coefficient is 16(B − 5F³ − 7F) for O₊ and 64F for O₋, no C and no
ln η; at B = F(F² + 7) this is −64F³ and 64F. The Taylor step of the note then gives the error O(η⁻⁶(1 + ln η)²).
The m = 2 jets are the least that work for O₊ (§2): m = 1 gives an error of the order of the term itself. **Confirmed.**

**Route B** (Theorem A alone). Own derivation of ρ³O± = σ²Ξ±(G, y, e₁, σ), e₁ = e/σ, from p = σGy, q = σG(e − y²)/2 and θq
from Ψ: ρ³O± = O(ν⁴) for generic (y, e₁), even in ν; Ξ₊(G, y, e₁, 0) equals the note's polynomial exactly, Ξ₋ = 2Gy(y + 4);
∂Ξ₊/∂e₁ = 3G(y − 4); at y = 4 −64G³ and 64G. Second derivation, through ζ = σz with e* from ρ̂ = 0 (own, to σ²): ν⁴
coefficients −64G³, 64G with no z; ν⁶ coefficients −8G³(7z + 4G² + 28) and 8G(3z − 12G² − 20), which with z = −4(G² + 7)T + c
reproduce #172's T-terms. **Confirmed.** The first-order term of e* is needed for O₊ (with e* = 0 the ν⁴ coefficient is
−16F(5F² + 3); O₋ does not need it), as the note's route B has it: the independence of e₁ is a property of Ξ at y = 4.

## 6. What #348 leans on, and what I did not review

Taken as given, and listed in #348 (H1–H3) or in the notes it cites:
- #168 Theorem A, including the analyticity of F on [η₀, ∞) (Step 4 there), and Theorem C (the classification). Reviewed
  elsewhere (coordinator's review, #484); not redone here.
- #65's lemma (R = aa − bb iff λ = 0 and D = 0) and #172 §1 (the null pair, closure ⟹ k∧dk = 0 = m∧dm, the mirror
  isometry), and #172 §7's assumptions (two minimally coupled scalars, G_ab = 8πT_ab). The real null pair needs w² = −S₁₁/h > 0; h = p²/2 ≥ 0, and ν²w² = c → 1/4 at J₀
  (`omega`), so it holds at large η once the jets are within the error of Theorem B′.
- Lemma 1 is read and checked at the slope, not coded; it has no constants.
- The statement of Theorem B′ is for F_∞ > 0, the other sign by F → −F, C → −C. Checked: N is invariant under
  (G, p, q) → (−G, −p, −q) and the series coefficients flip sign.

Not found: a hypothesis used and not listed. The closest is the real-analyticity of F (so that θq exists); it is a
conclusion of Theorem A, Step 4 and #348 names it.

## 7. Checks and controls

9 checks pass in the run of record (`review_theoremB348_output.txt`, the checks, then the controls); the 12 controls each
fire on their target and are listed there with exit codes.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `ricci` | own Ricci block, N against the typed form, symmetries | `ricci-y` | Y built as u u_xρ/2 − u_x u_ρ |
| `series` | own solver, residual order, a₄,₁, odd terms, edge polynomial, F → −F | `a20` | a₂,₀ = −F |
| `reduce` | ρ̂, e*, (1)–(3) on the series, (4), the C slope | `rho-sub` | q = σG(e + y²)/2 |
| `lemmas` | Lemmas 2 and 3 against quadrature and grids | `lemma2-den` | Lemma 2 divides by 2k + 40 |
| `omega` | structure of Ω, route A, least m | `a41`, `sens-m` | a₄,₁ = F(F² + 8); errors of order ν^{2m+1} |
| `routeB` | Ξ±, both derivations | `e1-drop`, `xi-sign` | e* = 0; Ξ₊ with its sign flipped |
| `numeric` | own integration, e_m(η), the note's 12 ratios | `num-c` | comparison series with C + 1/10 |
| `edge` | own constants against two boundary solutions (\|ζ₀\| = 1/4) | `edge-c` | comparison series with C + 1/10 |
| `constants` | M_m(X) of #348 §3 with own code | `lemma2-den`, `const-cy`, `const-lt` | as above; the c_y term of Δ_k dropped; weight W(m, m) in the truncation term |

An earlier version of the `const-cg` control (dropping the c_g term) could not fail: that term changes M by < 0.01 %.
It was replaced by `const-cy`, whose effect is 3.7 to 25 % on M₁, M₂.

Of #348's own script I ran, on this machine: `--no-controls` (all nine checks, exit 0, about 60 s) and one control,
`--mutate=box-c0` (exit 1, `bounds` fails and nothing else). I did not run its other ten controls.

From the repository root:

    python3 notes/warp/review_theoremB348.py --no-controls       # the 9 checks, 172 s on the Fly sprite
    python3 notes/warp/review_theoremB348.py --mutate=NAME --only=TARGETS   # one control
    python3 notes/warp/review_theoremB348.py --controls-only     # every control, 237 s
    python3 notes/warp/review_theoremB348.py                     # the checks, then every control (about 7 min)

The output file is the stdout of the first command followed by that of the third, both exit 0, nice 10, on a Fly sprite
(8 cores; at most two processes at a time).

## 8. What the code proves, and what it does not

The code establishes as exact identities (sympy, rationals): N from the Ricci tensor, the series and its residual order,
ρ̂ and the identities of #348 §1, the algebra of (4), the structure of O± and its ν⁴ coefficients by both routes.
It computes, as outward-rounded interval enclosures from exact rational coefficients (**certified**, own code): the
constants of #348 §3 at three parameter sets, and the two reproductions of §4. **Numerical evidence**: `numeric`, the
sampling inside `constants`. By hand, in §3: the mean value step, Lemmas 1–3, the iteration of Steps 3–4, the Taylor
steps of §5. The independent review that AGENTS.md asks for of #348's computer-assisted proof is this note, with the
limits of §6.

## 9. Follow-ups

- #348's Lemma 3: add the case a = 0 (b ≤ 0), and define G_max and ℓ_max in Step 3. Neither changes a number.
- #348's S₁ enclosures could be tightened as in `constants()` (θq constants 1.8 times smaller). Not needed for O±.
- An explicit η₁ for the closure failure (a gradient bound of Ξ± over Theorem A's box) is still open, as #348 says.
- Lemma 1 is the only step with no code and no constants; a coded check of the integrand's order on a planted case
  would complete the set.
