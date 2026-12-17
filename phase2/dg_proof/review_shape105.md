# Independent review of #105's Theorem 4 and Theorem 4L (#571)

Reviewer: the sprite2 runner of #571. Method: exact rationals (`fractions`), sympy 1.14.0 and mpmath 1.3.0 (`iv` for the
4L enclosures), written from `RESULTS.md` §1 to §4.5 and the statements of Theorems 4 and 4L in §4.6 **before**
`shape105.md` or any `shape105_*` file was opened. The code is `review_shape105.py`; its output is
`review_shape105_output.txt`. Run it from this directory as `python3 -u review_shape105.py > review_shape105_output.txt`
(about 4 minutes), and `python3 review_shape105.py --mutations` for the mutation matrix (§5).

## 1. Answer

**Theorem 4 and Theorem 4L are confirmed as stated.** No step is an error, and no step needs a hypothesis that
`shape105.md` does not list (§3). There are two wording gaps in the text of RESULTS.md §4.6 (§2, items 1 and 2), two
differences of method that are not disagreements (items 3 and 4), and a wording point for Paper I (item 5).
`shape105.md` is not changed by this review.

Independence, stated plainly:
- What is independent: all code, the polynomial expansions (from the closed forms of Lemma A and §4.1, not `chi_poly`
  and not `rescaled`), the Bernstein routine, the Descartes counts, and the whole 4L estimate.
- What is not: the proof strategy of 4.6 (the barrier W, the n ≥ 6 tail drop) was in the RESULTS.md §4.6 outline I read
  before coding. The review checks that outline step by step and finds the algebra correct. It does not search for a
  different proof.
- Shared with `shape105_*`: nothing from the repository. Libraries only (sympy, mpmath, `fractions`).

## 2. Verdicts

| # | step | `shape105.md` | my check (check text in the output) | verdict |
|---|---|---|---|---|
| 0 | definitions: c_n of Lemma A, a_n(ε) of §4.1, (Z), V = 8c⁴(2+ερ)N_Z/(ρ⁴(ρ−6)²) | inputs | c₃, c₄, signs, a_n(1/c) = c^{1−n}c_n for l = 2..40; (Z) and g′ = V − g² exact for l = 2..10; V identity symbolic in (ρ, c) | confirmed |
| 1 | W = 2V³ − V_x² > 0 on [5, 6) and (6, ∞), all ε ≥ 0 | W1, W2 | Q = 16(2+ερ)N_Z³ − D² divisible by (ρ−6)² exactly; W from the definition (central difference in exact rationals, 30 random points, relative agreement 1e-6) equals 2c¹²(2+ερ)²P_W/(ρ¹²(ρ−6)⁴); P_W(5+s, ε) has 35 monomials, all positive (smallest 1); P_W(ρ, 1/4) < 0 at 36 of the 40 points ρ = k/8, up to ρ = 9/2, so the cut at 5 is not far from the edge | confirmed |
| 2 | crossing lemma | Lemma (barrier) | derived by hand (same algebra: g′ = h² at a zero, W > 0 ⇔ 4h³ > \|V_x\|); planted toy V = 2/y² + 1, W = 2(y⁴+6y²+12)/y⁴, 9 solutions, 3 upward and 3 downward crossings, 0 wrong | confirmed |
| 3 | V̂ > 0 on (0, 2] | Step 1 | −N_Z > 0 on [0, 2] × [0, 1/4] (Bernstein, smallest coefficient 3/2); N_Z(2, ε) = 2ε − 2 | confirmed |
| 4 | V̂ > 0 on [2, 5]: identity N = Σ a_nρⁿk_n | A2 | exact coefficients, l = 2..40 | confirmed |
| 5 | same: V̂ = 2c⁴(2+ερ)Ψ/(ρ⁴(ρ−6)²X²) | §4.2 | equals g² − g′ from ψ₀ = χ/(cr−6) at 5 rational points, l = 2..6 | confirmed |
| 6 | same: n ≥ 6 tail drop, A k_n − B ≥ A k₁ − B > 0 | A3, A4 | 36(2+ερ) − 4N_Z = 4(6−ρ)[(36+ρ²)/8 + ερ(6+ρ)/4] (symbolic); 9(2+ερ) − N_Z > 0 on the box; control at 61 points, l up to 100 | confirmed |
| 7 | same: N₅ > 0 and Ψ₅ > 0 on [2, 5] × [0, 1/4] | B1, B2 | exact Bernstein coefficients: N₅ smallest 11573/3072 = 3.767, Ψ₅ smallest 844493525/75497472 = 11.186 (corner ρ = 5, ε = 0, equal to the grid minimum); one leaf, no subdivision; planted controls for the routine | confirmed |
| 8 | same: the case N_Z ≤ 0 | Step 2, first line | not in the RESULTS.md outline; my own proof is the same as the note's (Ψ ≥ ρ²(2+ερ)N² > 0 by T1) | confirmed in the note, **gap** in RESULTS.md (item 1) |
| 9 | V̂ > 0 on [5, 6) | Step 3 | N_Z(5+s, ε) has all coefficients positive; Ψ(5) > 0 gives g > h at 5; the lemma excludes a first zero | confirmed |
| 10 | V̂(r_s) = c³(c+4)/216 | R1, R2 | t⁰ and t¹ coefficients of Ψ at ρ = 6 vanish identically (symbolic in ε, X‴(6), X⁗(6)), t² coefficient 3(1+4ε)/(2(1+3ε)), so V̂/c⁴ = (1+4ε)/216; exact from my X, l = 2..30; L1's values X′(6)/X(6), X″(6) = 0 hold for l = 2..12; the Laurent form V = 2/y² + 0/y + b₀ with V̂(r_s) = 3b₀ holds for c = 4, 10, 18, 28 | confirmed |
| 11 | (r_s, r_*): one simple zero | Step 5 | by hand from the lemma. Exact check from the definitions, l = 2..100 (sympy isolation and, separately, my own Fraction code with Descartes): Ψ/(ρ−6)² is > 0 at 6, has no root in (0, 6], exactly two roots beyond, the first below r_*, the second above | confirmed |
| 12 | final sign count | Step 6 | follows from rows 3 to 11 and Theorem 3 | confirmed |
| 13 | Theorem 4L: ρ_low = 6.168809367332… | L1, L2 | Ψ_∞ changes sign on a width 10⁻²⁵ interval (series to n = 70, tail < 10⁻¹⁵⁰, `iv` at 80 digits); bisected to 3·10⁻³³: ρ_low = 6.16880936733214252527440675699822 | confirmed |
| 14 | Theorem 4L: \|c·r_low − ρ_low\| ≤ 12241/c for l ≥ 562 | Theorem 4L | my own constants give 115.3/c, which implies it (§4) | confirmed |

**Findings** (numbered so that they can be referenced):

1. **Wording gap in RESULTS.md §4.6, not in the note.** The [2, 5] bullet defines B = 2√N_Z. N_Z is negative on
   [2, ρ_z) with ρ_z ∈ (2.38, 2.66) (ρ_z = 2.655 at ε = 0 and 2.383 at ε = 1/4), so B is not real there. The note's
   Step 2 treats N_Z ≤ 0 first (Ψ ≥ ρ²(2+ερ)N² > 0 by T1) and only then uses A and B. RESULTS.md §4.6 should say so.
2. **Wording gap in RESULTS.md §4.6.** The bullets do not name the facts they use (T1, χ > 0, L1, the signs of κ_c, the
   identity V̂ ↔ Ψ). The note lists them. Suggest "(facts: see `shape105.md`, Proof)" in §4.6.
3. **Not a disagreement: 4L constants.** The note's η = 39910, μ = 3.2605 (for S) and D = (58.99, 42.89, 26.59) are for a
   different function and a coefficientwise bound. I did not reproduce them. I used Ψ_∞ and a second-order expansion in
   ε, and got η = 106.8, μ = 0.927, so K = η/μ = 115.3. The rate 12241/c follows from mine. The note's value is loose
   by the factor the note already states.
4. **Not a disagreement: sympy's role.** The note's S1 (Sturm sequences, l = 2..20) was not re-run. My exact counts use
   sympy's isolation (`intervals`, l = 2..100) and my own Descartes code, and they agree with the note's table and
   with the claim "none on (0, r_s], one in (r_s, r_*), one beyond".
5. **Wording of Paper I (known to me only from the issue text).** "V̂ is negative only on a thin shell just outside r_s"
   is half right. {V̂ < 0} = (r_low, r_neg) with c·r_low → 6.1688 and c·r_neg → 9.6360, so r_low → 1.028 r_s (just outside
   r_s), but r_neg → 1.606 r_s. The shell's width tends to 0.578 r_s and r_neg/r_low to 1.562. For l = 2 the shell is
   (1.545, 2.674) against r_s = 1.5. "Thin" is not supported by Theorem 4 in relative terms. Suggest "on a shell (r_low, r_neg)
   just outside r_s", with the limits, or drop "thin". (The limits and ratios are printed at the end of Step 7 from my own roots of Ψ_∞;
   ρ_neg is also checked there against RESULTS.md §4.4. The l = 2 value of r_neg is the §4.3 table's 10.696286/4.)

No **error** was found.

## 3. Hypotheses

What my own proof of Theorem 4 uses, and whether `shape105.md` lists it:

| fact | used for | listed in the note |
|---|---|---|
| (Z) ψ₀,ₓₓ = Vψ₀, hence g′ = V − g² | the Riccati step, V̂ = 2g² − V | yes |
| χ > 0 | g smooth off r_s; X > 0 in AN + BX > 0 | yes |
| L1: χ′/χ(r_s), χ″(r_s) = 0 | V̂ analytic at r_s; V̂(r_s) | yes |
| T1: N > 0 on [0, r_s] | g > 0 on (0, r_s); the case N_Z ≤ 0; AN + BX > 0 | yes |
| T2 and §3: g < 0 on (r_s, r_*), g(r_*) = 0 | Step 5 | yes ("signs of κ_c") |
| a_n ≥ 0 for n ≥ 4, the formula of §4.1 | the tail drop | yes |
| V̂ = 2c⁴(2+ερ)Ψ/(ρ⁴(ρ−6)²X²) | [2, 5] | yes (I re-checked it, row 5) |
| Theorem 3 | beyond r_* | yes |
| c ≥ 4, i.e. ε ∈ (0, 1/4] | the box of Bernstein | implicit (l ≥ 2) |

P1 (V > 0 beyond r_s) is listed but not needed: W > 0 gives V³ > V_x²/2 ≥ 0 wherever V is finite. For 4L the proof
needs Theorem 4's uniqueness (listed), that the window [6.13, 6.21] lies below r_* (the note cites c·r_* > 8.48; I use
N_l > 0 at 6.21 and T2's uniqueness), and a coefficient bound for a_n (listed, "§4.4's, beyond l = 120"). **The review
does not fail on the hypothesis criterion.**

Inputs I checked only on a finite range, as sanity and not as proof: T1 and χ > 0 (exact Sturm counts, l = 2..30), L1 (l = 2..12),
(Z) (l = 2..10). They are the inputs of RESULTS.md §1 to §3, reviewed in #138 and #142.

## 4. Theorem 4L, my own estimate

Notation: ε = 1/c, Ψ_l = ρ²(2+ερ)N_l² − 4N_Z(ε)X_l², Ψ_∞ = 2ρ²N_∞² − 4N_Z(0)X_∞² (sign V̂ = sign Ψ for ρ > 6).

- **Bracket.** The root of Ψ_∞ in (6, ρ_*) is 6.16880936733214252527440675699822 (width 3·10⁻³³), the note's
  6.168809367332142525274406757 to all digits printed there. So the root of Ψ_∞ and the root of the note's S_∞ agree.
- **Coefficients.** a_n = α_n + εα¹_n + ε²ω_n for 3 ≤ n ≤ l+2, with α_n = (n−2)(n−4)/(2ⁿ(n−1)!²),
  α¹_n = 3(n−2)(n−3)/(2ⁿ(n−1)!²) − α_n e₁(n), e₁(n) = (n−2)(n²−4n−3)/3. For n ≤ l+2 every factor 1 − q_aε with
  a ≥ 1 is in [0, 1] and the a = 0 factor is 1+2ε, so P_n = Π(1 − q_aε) has \|P_n″\| ≤ (Σ\|q_a\|)²(1+2ε) with
  Σ\|q_a\| = e₁ + 4, and Taylor gives \|ω_n\| ≤ pref·[3(n−3)\|e₁\| + \|n−4\|R + 3(n−3)εR], R = ½(e₁+4)²(1+2ε). The script
  checks the bound exactly at n = 3..39 and uses it to n = 70. Terms with n > 70 and the terms n ≥ l+3 (where a_n = 0 but
  α_n ≠ 0) total less than 10⁻⁸⁰ by a ratio test (ratio < ½ checked for n = 70..3000; beyond that the ratio is
  ≲ ρ(1+1/n)⁵/(2n²), by hand).
- **Window [6.13, 6.21], l ≥ 562 (ε ≤ 1/316404).** Ψ_∞′ ≤ −0.9266 on the whole window (interval Horner on 32 pieces of a
  Taylor series about ρ = 6.17). \|Ψ_l − Ψ_∞\|/ε ≤ η = 106.8, from an interval enclosure of the exact first-order term
  ρ³N² + 4ρ²NN¹ − ρ³X² − 8N_Z(0)XX¹ plus the second-order remainder. So Ψ_l changes sign within K/c of ρ_low, with
  K = η/μ = 115.3. The window is below r_* (N_l ≥ 3.98 > 0 there, and T2's root is unique), so by Theorem 4 the root is
  c·r_low. Since K/c(562) = 3.6·10⁻⁴ < 0.0388 (the distance to the window ends), the root is inside the window.
  **115.3 ≤ 12241, so \|c·r_low − ρ_low\| ≤ 12241/c for every l ≥ 562 follows.**
- **Controls.** At the exact roots (60-digit series, l = 562, 10³, 10⁴, 10⁵, 10⁶) the scaled error (c·r_low − ρ_low)·c is
  0.173556, 0.1735579, 0.1735588, 0.1735588, 0.1735588. The first-order coefficient −Ψ¹/Ψ′ at ρ_low is 0.17355880, the
  note's 0.173559 (*numerical evidence*).
- **Table of the note** (c·r_low, l = 2, 3, 4, 5, 10, 20, 50, 100) reproduced to 10 digits from my own root solve;
  c·r_low decreases strictly for l = 2..100 and stays above ρ_low (floating point at 40 digits, not a certificate); l²·r_low
  is smallest at l = 4 and increases from there to l = 100.
- **Recommended status lines.** Theorem 4: *proved* (by hand), polynomial positivity and identities *checked symbolically*,
  independent review done (#571). Theorem 4L: *certified* on the same reading as Theorem L (the hand-proved coefficient and tail bounds
  are assumed, and are tested here, not proved by code).

## 5. Mutations

`python3 review_shape105.py --mutations` runs the script unmutated (exit 0) and once per `--mutate=NAME`. Each mutation
must exit 1, and stops at the first check that fires.

| mutation | what it breaks | claim it targets | exit | first check that fires |
|---|---|---|---|---|
| `n5_box` | ε range of the box 1/4 → 1 | N₅ > 0 on [2, 5] × [0, 1/4] | 1 | N₅ Bernstein |
| `a5_sign` | sign of a₅ in X₅, N₅ | Ψ₅ > 0 on the box | 1 | Ψ₅ Bernstein |
| `k1_bound` | 9(2+ερ) − N_Z → 4(2+ερ) − N_Z | A k₁ > B | 1 | that check |
| `a3_coef` | coefficient ερ(6+ρ)/4 → ερ(6+ρ)/3 | the identity for (A k₁)² − B² | 1 | that identity |
| `box_eps` | ε range of the (0, 2] box → [0, 3/2] | N_Z < 0 on (0, 2] | 1 | −N_Z > 0 Bernstein |
| `barrier_thr` | W positivity from ρ = 3 instead of 5 | W > 0 (coefficients of P_W) | 1 | P_W(3+s, ε) coefficients |
| `w_vx_scale` | V_x² → 25 V_x² in W | W, the crossing lemma | 1 | exact divisibility by (ρ−6)² |
| `w_coeff` | N_Z linear coefficient 9/2 → −9/2 | W | 1 | exact divisibility by (ρ−6)² |
| `nz_const` | N_Z constant −9 → −5 | N_Z, W | 1 | exact divisibility by (ρ−6)² |
| `toy` | toy V = 2/y² + 1 → 3/(2y²) + 1 | planted toy for the lemma | 1 | toy W identity |
| `x1_ratio` | X′(6)/X(6) × 11/10 | V̂(r_s) | 1 | Ψ = O(t²) at ρ = 6 |
| `psi_sign` | sign of the N_Z X² term in Ψ | sign count, l = 2..100 (sympy) | 1 | Step 5 count |
| `sturm_nz` | ε → 3ε inside N_Z in Step 5 | sign count, l = 2..100 (sympy) | 1 | Step 5 count |
| `desc_x` | a₅ × 11/10 in Step 7 | sign count, l = 2..100 (Descartes) | 1 | Step 7 divisibility and count |
| `low_bracket` | N_Z(0) constant −9 → −8.999 in Ψ_∞ | ρ_low bracket | 1 | sign change on the bracket |
| `low_window` | window [6.13, 6.21] → [6.01, 6.21] | Ψ_∞′ < 0 on the window | 1 | slope check |
| `low_K` | claimed constant 12241 → 1/10 | K ≤ claimed constant | 1 | K check |
| `low_slope` | sign of α¹_n | first-order coefficients | 1 | α¹ = d a_n/dε identity |
| `low_lmin` | l ≥ 562 → l ≥ 50 | K/c < distance to the window ends | 1 | that check |

The unmutated script exits 0 (48 PASS lines, no FAIL). `w_vx_scale`, `w_coeff` and `nz_const` fire at the exact division
before the coefficient test is reached, so the coefficient positivity of P_W is exercised by `barrier_thr`. `low_slope`
fires at the α¹ identity before the Ψ¹ comparison is reached. The matrix was run in five shards for time (raw
`review_shape105_mutations.txt`); the code of each mutation is a few lines at the point where the claim is built.

## 6. What this review does not cover

- Theorem 3 (reviewed in #104), Lemma A(ii) and (iii), T1, T2 and L1 beyond the finite ranges above (reviewed in #138 and
  #142), and the derivation of V (#143, #145).
- The hand steps I rely on and no code proves: the Bernstein convex-hull property, the intermediate value argument, the
  second-order Taylor remainder for P_n, the tail ratio for n > 3000.
- sympy's `intervals` (root isolation) is a trusted library in the exact counts of Step 5; the Descartes counts of Step 7
  do not use it.
- The numbers 3.767, 11.186, 115.3, 0.9266 and 106.8 are in `review_shape105_output.txt`.

## 7. Recommended follow-ups

1. Apply wording points 1 and 2 to RESULTS.md §4.6. Then mark Theorem 4 "independent review done (#571)" in §4.6 and §6.
2. Paper I may cite Theorem 4 and 4L now with the status words above, after finding 5 is settled.
3. Optional: rerun my 4L estimate with ε₀ taken at smaller l; K = 115 would allow a much smaller threshold than 562
   (K/c < 0.0388 needs c > 2970, l ≳ 55, with the constants recomputed at that ε₀). Not run here.
4. Optional: a monotonicity proof for c·r_low beyond l = 100 along the lines of Theorem M. My first-order coefficient
   (α¹, Ψ¹) is the starting point.
