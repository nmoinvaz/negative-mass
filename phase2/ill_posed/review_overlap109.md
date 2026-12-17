# #574: independent review of #109's overlap lower bound (`overlap109.md`)

Reviewer's note for the issue. Nothing in `overlap109.md`, `RESULTS.md` or any `overlap109_*` file was changed. Gaps and
errors are listed in §7 for the issue. Status words follow AGENTS.md. Notation is that of `overlap109.md` §1.

## 0. Verdict

**Theorem O, Lemmas G, R, S, S′, E, Proposition P and Corollary U are confirmed. No step is wrong.** One proved fact the
steps need is missing from the note's list of facts (gap G1, §7). Two printed numbers are not reproduced exactly (D1, D2,
§7). The two sensitivity questions are answered in §5: the silent 0.99ω mutation was forced by the `--lmax 16` cut and not by
a blind check, and `K(6) ≤ 6` cannot see a dropped term.

| item | result |
|---|---|
| steps confirmed | 12 of 12 (table in §2) |
| steps with a gap | 3 (G1 unlisted proved fact; G2 one-line derivation missing; G3 stale text) |
| steps with an error | 0 |
| K(6) | **5.9737** on the note's grid (ratio 1.002 from ρ = 6.5), **5.9608** on ratio 1.001, 5.9394 on 1.0005 (own code) |
| mutations | 14 of 14 fire, the unmutated run exits 0; the 1.01ω run stays silent by design (§6) |

## 1. The reviewer's own derivation, written before `overlap109.md` was opened

`my_derivation_before_reading_note.md` (in the raw folder) holds the full text. Setting: ψ = unit-norm mode, ψ″ = (V̂ + ω²)ψ,
ψ > 0, w = −ψ′/ψ, so w′ = w² − ω² − V̂. V̂ > 0 on (0, x_low), < 0 on (x_low, x_neg), > 0 beyond (Theorems 3, 4).

- Shape. On (0, x_low) ψ is convex with ψ(0) = 0, so it increases. Beyond x_neg it is convex and tends to 0, so it decreases.
  At the global maximum ψ″ ≤ 0, so V̂ + ω² ≤ 0 there, so x_m ∈ (x_low, x_neg).
- Riccati comparison (*proved*, this note). Put S(z) = sup_{[z,∞)} V̂ ≥ 0 and q = √(ω² + S(z)). If w(z) > q then w′ ≥ w² − q²
  keeps w above q and increasing, and w′ ≥ δw² forces w to blow up at a finite x. But w is continuous on (0, ∞) since ψ > 0.
  So **w(z) ≤ √(ω² + sup_{[z,∞)} V̂) for every z > 0.** The maximum x_m is only needed to start the integral of w.
- ψ_max (*proved*, this note). On [x_neg, ∞), ψ″ ≥ ω²ψ. For u = ψ′ + ωψ, u′ ≥ ωu. If u(a) > 0 then u grows like e^{ω(x−a)},
  ψ′ + ωψ → ∞ and ψ cannot be in L². So ψ′ ≤ −ωψ, ψ(x) ≤ ψ_max e^{−ω(x−x_e)} for x ≥ x_e ≥ x_neg, and
  1 = ∫ψ² ≤ ψ_max²(x_e + 1/(2ω)).
- What I did not know before reading: that the integral of the bound over [x_m, x₁] has to pay for ½ ln(ωx_e + ½), which grows
  like ½ ln c. It is paid by ωx_s and the hump (K = ½ ln(ωx_e + ½) − ωx_s + C). The note does this, and my own K(6) below confirms
  the arithmetic.

## 2. Step by step

| # | step | verdict | evidence |
|---|---|---|---|
| 1 | Lemma G.1: ψ > 0 | confirmed | ground-state argument is standard; exact Π has every coefficient > 0 for l = 2..120 (B5) and no positive root for l = 6, 8, 12, 16 (B4); `check_modes.py` does l ≤ 40 |
| 2 | Lemma G.2: ψ increases on (0, x_low] | confirmed | same as my convexity argument; Theorem 4 and ψ ~ r³ (L6) |
| 3 | Lemma G.3: w ≥ ω on [x_neg, ∞) | confirmed | my u = ψ′ + ωψ argument is equivalent; sampled min w/ω = 1.0000 → 1⁺ at l = 6..16 (E4) |
| 4 | Lemma G.4: x_m ∈ (x_low, x_neg), ψ_max² ≥ 1/(x_e + 1/(2ω)) | confirmed | real mode: x_m at ρ = 8.086 .. 8.031, inside (6.17, 9.66); slack 0.883 nats at l = 6, 8, 12, 16 (E2, E3) |
| 5 | Lemma R: w ≤ √(ω² + R(z)) | confirmed | identical to my derivation; real w against the staircase R at l = 6..16, max w/Q ≤ 1 (E5) |
| 6 | Theorem O: assembly, C_l | confirmed | I redid it: x_low > x_s, x_neg − x_low ≤ x_e − x_s, Q non-increasing; gap decomposition adds up (G1, G2) |
| 7 | Lemma S: staircase g ≤ G_k | confirmed | Φ is the exact Riccati solution; real g ≤ G_k at 261 points, l = 6..16, tightest G_k/sup g = 1.001 (E6) |
| 8 | Lemma S′: R_k ≥ sup V̂⁺ | confirmed | real sup V̂⁺ ≤ R_k, tightest R_k/sup = 1.12 (E7) |
| 9 | Lemma E, Proposition P | confirmed | F3: max LHS/RHS 0.18 at 24 triples; F4: P(l) ≥ sup V̂ at 28 (l, x₁) pairs, P/sup = 16 .. 178 |
| 10 | Corollary U: reduction to hat units, ε-uniform worst case | confirmed | monotonicity re-derived; staircase at ε₀ = 1/40 bounds real g, V̂ at l = 8, 12, 16 where ε < ε₀ (E6, E7) |
| 11 | K(L₀) arithmetic | confirmed, digits differ | own K(6) = 5.9737 (note 5.972); K(8..100) within 0.01 below the note's table (D2, D5) |
| 12 | Corollaries D, G, N, upper bound a_l ≤ ‖h‖e^{−ω(x₁−x_e)} | confirmed | L(δ) = 15, 12, 10, 9, 8 reproduced from my own K(L₀) (G5); upper bound needs a shift argument (G2 below) |

Gaps found while confirming (none changes a claim):

- **G1 (listing).** Lemmas S, S′, E and Proposition P need g = ψ₀′/ψ₀ finite on (x_s, ∞), so ψ₀ = χ/(cr − 6) ≠ 0 there, so
  **χ > 0 on r > 0** (dg_proof Lemma A(iii), *proved*). §1 cites Lemma A(ii) only. By the letter of the acceptance rule this is
  a fact the note does not list. It is proved in the cited source and used by dg_proof Theorem 1 itself, so I mark the step
  confirmed with a listing gap. The coordinator decides whether the rule counts that as failing.
- **G2 (derivation).** "Lemma G.3 gives ∫_{x₁}^∞ψ² ≤ e^{−2ω(x₁−x_e)}" (§5, upper bound) does not follow from the displayed
  consequence ∫_{x_e}^∞ψ² ≤ ψ(x_e)²/(2ω), because ψ(x_e)² ≤ 2ω is not known. It follows from the shift argument: ψ(x + s) ≤
  ψ(x)e^{−ωs} for all x ≥ x_e gives ∫_{x₁}^∞ψ² = ∫_{x_e}^∞ψ(x + x₁ − x_e)² dx ≤ e^{−2ω(x₁−x_e)}∫_{x_e}^∞ψ² ≤ e^{−2ω(x₁−x_e)}.
  The claim is true.
- **G3 (stale text).** `overlap109.md` §1 says Theorem 4 is "independently reviewed in #571", while §8, §9 and §10 item 1 still
  say "review pending, #571". RESULTS.md at this commit already has the reviewed wording. No number depends on it.

Facts the proof uses, and where each is listed: Theorem 1 (§1), L2–L4, L6 (§1), (Z), P1, P2 (§1), g > 0 beyond r_* (§1, §3),
Theorem 3 (§1), Theorem 4 (§1), certified c·r_*, c·r_neg (§1), V̂ = 2g² − V (§1). Standard facts not listed and harmless:
q[|u|] = q[u] in G.1, comparison for scalar ODEs (cited), x ≤ r²/4 (checked, F1). Unlisted proved fact: χ > 0 (G1).

## 3. K(6) with the reviewer's own code

`review_overlap109.py` Part D builds everything from the statements, not from the note's code: χ from Lemma A in exact
rationals, V̂hat(ρ, ε) = 8(2 + ερ)N_Z/(ρ⁴(ρ−6)²) (checked equal to the physical V exactly, A3), the staircase of Lemma S in
mpmath `iv` (40 digits, grid points exact dyadic rationals, a_k rounded up, d_k rounded down, G_k rounded up), R_k by
suffix maxima of Lemma S′, ρ_e(6) from an exact sign of V̂, the hump width bound from x ≤ r²/4 and x ≥ (r²/4)/(1 + r/2), and
the tail T derived again (Lemma E with y at θρ, (a + b)² ≤ (1 + t)a² + (1 + 1/t)b²; it came out as the note's formula).

| quantity | note | reviewer, ratio 1.002 | ratio 1.001 | ratio 1.0005 |
|---|---|---|---|---|
| ρ_e(6) | 9.776720 | 9.776688 (exact sign) | same | same |
| ½ ln((1+2ε₀)ρ_e²/48 + ½) | 0.476 | 0.4760 | | |
| −3(1+2ε₀)/(4(1+3ε₀)) | −0.733 | −0.7326 | | |
| Ĉ_hump | 2.048 | 2.0489 | 2.0493 | 2.0405 |
| Ĉ_steps | 4.132 | 4.1324 | 4.1192 | 4.1066 |
| T | 0.049 | 0.0489 | 0.0489 | 0.0489 |
| R(x_neg)/ω² ≤ | 5.672 | 5.676 | 5.677 | |
| **K(6)** | **5.972** | **5.9737** | **5.9608** | **5.9394** |

Reading. The bound is reproduced to 0.0017 on the same grid, and a finer grid gives a stronger bound (5.9608 ≤ 5.972), which
meets the acceptance ("5.972 or a bound at least as strong"). I could not find why the note's value is 0.0017 lower on the
same grid. Two variants I tried (exact ε₀ step lengths; ρ_e = 9.77672) give 5.9731 and 5.9732. Every grid gives a valid
K, so the third decimal of "5.972" is a property of the grid and not of the bound. K(L₀) for L₀ = 8, 12, 24, 40, 100 on ratio
1.001 is 4.9959, 4.3215, 3.9166, 3.8289, 3.7868 against the note's 5.006, 4.331, 3.926, 3.838, 3.796. K(1000) with ρ_e = 9.635996 (from the listed Theorem M bound c·r_neg − ρ_neg ≤ 6.101/c) is 3.7788 against the note's 3.788.

Status: the K(6) values are *certified* in the sense of AGENTS.md given the trusted code (mpmath `iv`, `fractions`), Lemmas S,
S′, E as reviewed here, and the listed certified c·r_neg monotonicity (spot-checked, C3 to C5, l = 6..40, 60, 100, exact
bisection). They are not computed for l → ∞ one by one; the ε-uniform worst-case argument (S6, S8, S9 of the note) carries them,
and I confirmed it by hand and by E6, E7 at l = 8, 12, 16.

## 4. The real mode against every lemma (numerical evidence)

Own Ψ̂ = (r + 2)^k e^{−kr/2}Π(r)/(rχ(r)), Π = P/(cr − 6) from exact division (remainder 0 for l = 6, 8, 12, 16, which is L1 and
L6). Normalised in mp (50 digits). E1: w′ = w² − (V̂ + ω²) holds to 10⁻⁴⁵ (l = 6..16) and 10⁻⁴⁶ (l = 24, 32, 40) with V̂ = 2g² − V, so ω = k/2 is the eigenvalue
to that accuracy, independent of the note.

Where the slack of the proved bound sits, h = indicator of [0.02, 0.05], K(6) from the 1.001 grid (G, nats):

| l | ω_l | ln a_l (true) | bound | gap | ψ_max step | Riccati I_R − I | past x₁ | uniform-K relaxation |
|---|---|---|---|---|---|---|---|---|
| 6 | 140 | −4.424 | −11.713 | 7.29 | 0.441 | 1.435 | 0.231 | 5.182 |
| 8 | 420 | −11.194 | −17.455 | 6.26 | 0.441 | 1.924 | 0.029 | 3.866 |
| 12 | 2002 | −43.990 | −49.808 | 5.82 | 0.441 | 2.327 | 0.003 | 3.046 |
| 16 | 6120 | −127.016 | −132.722 | 5.71 | 0.441 | 2.542 | 0.001 | 2.721 |
| 24 | 29900 | −603.476 | −609.114 | 5.64 | 0.441 | 2.784 | 0.000 | 2.412 |
| 32 | 92752 | −1861.102 | −1866.720 | 5.62 | 0.441 | 2.927 | 0.000 | 2.248 |
| 40 | 223860 | −4483.712 | −4489.320 | 5.61 | 0.441 | 3.028 | 0.000 | 2.138 |

The four slack columns add to the gap. The note's 3.4 to 3.65 nats (per-l K) and 5.6 to 7.3 nats (K(6)) agree with this
table. The note's guess that most of the looseness is the envelope of V̂ at the hump is right in part: the sampled
sup_{x≥x_neg} V̂ is 1.102ω² to 1.103ω² against the staircase's R(x_neg) ≈ 5.2ω² to 5.7ω², and the Riccati column
(1.4 to 3.0 nats) is that envelope integrated. The rest is the ε-uniform relaxation (2.1 to 5.2 nats for K(6)), which the
note's per-l numbers avoid.

Term by term (G3, sampled true V̂ against each term of K(6), 1.001 grid): hump 2.049 vs true 0.533 to 0.558; steps + tail
4.168 vs 1.999 to 2.024; ½ ln(ωx_e + ½) 0.476 vs 0.445 to 0.456; ωx_s 0.733 vs 0.750. K_true = 2.23 to 2.29 against K(6) = 5.96.
Every term of K(6) is on the safe side at l = 6, 8, 12, 24, 40.

Tail beyond ρ = 2000 at l = 6: true ∫(Q − ω)dz = 0.0040 against T = 0.0489 (E8). The sampled maxima are *numerical evidence*, not
enclosures. The note's claims G.3 (E4) and Lemma R (E5) are checked at samples only.

## 5. The two sensitivity points

**The `omega` mutation (0.99ω silent, 0.9ω fires).** The bound-against-truth check can only see an error in ω if it moves
the bound by more than the gap. A 1% error moves ln a_l by 0.01ωx₁ = 0.03, 0.08, 0.40, 1.22 nats at l = 6, 8, 12, 16 (x₁ = 0.02)
against a gap of 3.4 to 7.3 nats. With `--lmax 16` it cannot fire. So the silence was forced by the cut, not by a defect.
Smallest relative error in ω the check detects (gap/(ωx₁), K(6)): 260%, 75%, 14.5%, 4.7%, 0.94%, 0.30%, 0.125% at l = 6, 8, 12, 16,
24, 32, 40. My `omega` mutation (0.99ω) fires, at l ≥ 24, because my script goes to l = 40. Changing the mutation to 0.9ω was a
change to the mutation, not to a threshold, and is acceptable, but it shows that the check at l ≤ 16 tests ω to about 5% to 15%
only. Two things the note should add: (a) run the 1% mutation to l = 40, or add the eigen-equation residual of E1, which
tests ω to 10⁻⁴⁵; (b) the comparison is one-sided. An ω too large by 1% lowers the bound and passes G1. Only a tightness check
(the note's B5, threshold 8 against 3.3 to 3.8 in its table) can see that direction, and at l ≤ 16 its slack of about 4.5 nats
also hides a 1% error (≤ 1.2 nats). My `omegaup` run (1.01ω) stays silent, as predicted.

**`K(6) ≤ 6` passing by 0.03.** The cap is a round number. It is not an estimate of an error bar: K(6) depends on the grid by
0.03 (5.9737, 5.9608, 5.9394 at ratios 1.002, 1.001, 1.0005), and it exceeds 6 at ratio 1.003 (6.017). So the margin is the grid
and not a rounding hazard. What the cap can do: detect a looser construction (ratio 1.003 or coarser). What it cannot do: detect
a dropped or shrunk term, because dropping a term lowers K. The bound-against-truth check U3 cannot either, since the uniform K
has 5.6 nats of slack. Component checks do. Mine are G3a to G3d. With them, shrinking the hump term to a hundredth, scaling
steps + tail by 0.3, dropping the sign of ωx_s, or dividing the ½ ln term by 3 each fires (§6). I recommend the note adds such
component references.

## 6. Mutations (`python3 -I review_overlap109.py --run-mutations`)

Unmutated run: exit 0 (105 checks pass). Each mutation runs the parts that contain its check and must exit non-zero with at
least one `FAIL` line (a crash without one does not count; the first version of `tail` crashed, was fixed, and now fires on E8).

| mutation | what is broken | exit | FAIL lines | first check that fired |
|---|---|---|---|---|
| Vcoef | V scaled by 1.01 | 1 | 11 | A1 |
| xe | ρ_e = 9.0 < c·r_neg(6) | 1 | 2 | C1 |
| phi | q inverted in Φ | 1 | 7 | D0 |
| ahalf | a_k halved in the staircase | 1 | 14 | D2, then E5 to E7 |
| eps0 | staircase built with ε₀ = 0 | 1 | 14 | D2, then E5 to E7 |
| hump | hump term from R_k0/100 | 1 | 3 | D2, G3a |
| steps | steps + tail × 0.3 | 1 | 1 | G3b |
| xs | ωx_s bound × 1.1 | 1 | 1 | G3d |
| xeterm | ½ ln(ωx_e + ½) term / 3 | 1 | 1 | G3c |
| tail | T / 6000 | 1 | 3 | D2, E8 |
| omega | 0.99ω in the bound | 1 | 3 | G1 at l = 24, 32, 40 |
| psimax | x_e / 10 in ψ_max² ≥ 1/(x_e + 1/(2ω)) | 1 | 4 | E3 |
| decay | 1.05ω in w ≥ ω beyond x_neg | 1 | 4 | E4 |
| Pl | P(l) / 60 | 1 | 1 | F4 |
| omegaup | 1.01ω in the bound | 0 | 0 | none expected: weaker bound still lies below the truth |

The first `xs` mutation flipped the sign of the term. It stayed silent, because a negative value only weakens K and the check is
one-sided. It was changed to overstating ωx_s by 10%, which fires. The mutation was changed, not a threshold.

## 7. Findings for the issue (not fixed in the note)

| # | kind | where | what |
|---|---|---|---|
| G1 | gap, listing | §1 | add dg_proof Lemma A(iii) (χ > 0): g finite on (x_s, ∞) is used by Lemmas S, S′, E, P |
| G2 | gap, derivation | §5 upper bound | state the shift argument; the displayed ψ(x_e)²/(2ω) bound alone does not give e^{−2ω(x₁−x_e)} |
| G3 | stale text | §8, §9, §10.1 | "review pending, #571" against §1 "independently reviewed in #571" |
| D1 | discrepancy | §5 U table | K(6) = 5.972 is 5.9737 on the stated grid (own code); a 1.001 grid gives 5.9608; state K(6) ≤ 5.98 or give the grid |
| D2 | discrepancy | §5 U table | R(x_neg)/ω² ≤ 5.672 against 5.676 on the same grid, same cause as D1 |
| S1 | sensitivity | §7 | the 0.99ω mutation needs l ≥ 24 to fire; the bound-against-truth check is one-sided |
| S2 | sensitivity | §7 | `K(6) ≤ 6` and U3 cannot see a dropped term of K; add component references (see G3a to G3d here) |

No error was found in Theorem O, Lemmas G, R, S, S′, E, Proposition P or Corollary U. The review does not check: the x₁ < x_neg(l)
case (#575); the all-l claims beyond the exact and sampled l ≤ 100 (they rest on Theorems 3, 4, M and L as listed); Theorem M
for L₀ = 1000; Corollaries G and N beyond reading their short proofs; the CA1 true overlaps of #3 (I computed my own, G).

## 8. What the code shares with the note

Shared: the static Zerilli potential V (dg_proof §4.2) and the polynomial χ (Lemma A) as formulas, and the statements of
Theorems 1, 3, 4 and of the certified monotone c·r_neg. Not shared: no import from `overlap109_*.py`, `modes.py`, `common.py`,
`causal.py`; own exact χ and Π, own V̂ (two ways, A2), own staircase, own ρ_e, own mode and normalisation, own overlaps. A1 and
A2 check χ and V̂ against each other exactly (ψ₀,ₓₓ = Vψ₀ at rational points, l = 3, 6, 12, 24), so a typo in the shared
formulas would be caught. Libraries: mpmath 1.3 (`iv`, `mp`), sympy (exact root counts), `fractions`.

## 9. Follow-ups

1. Add χ > 0 to the note's list of facts (G1), the shift argument (G2), and fix the stale text (G3). Reconcile K(6) (D1).
2. Add the component references (hump, steps, ½ ln, ωx_s) to `overlap109_uniform.py` and run the ω mutation to l = 40.
3. Recompute K(1000) with ρ_e from Theorem M; `review_overlap109.py` can do it with `K_uniform(1000, ρ_neg + 6.101/c)`.
4. The remaining 3.7 nats between K(6) and K_true are the staircase envelope (R(x_neg) ≈ 5ω² against 1.10ω²) and the ε-uniform
   worst case. A tighter envelope near the hump is the useful target, as the note's follow-up 3 says.
5. x₁ < x_neg(l): #575.
