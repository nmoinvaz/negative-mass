# #578: independent review of #575's leftward overlap bound (`overlap575.md`)

Reviewer's note for the issue. Nothing in `overlap575.*`, `overlap109.*`, `RESULTS.md` or any other existing file was
changed. Gaps and discrepancies are listed in §6 for the issue. Status words follow AGENTS.md. Notation is that of
`overlap109.md` §1.

## 0. Verdict

**Lemma L, Lemma V, Theorem O′ and the certificates are confirmed. No step is wrong.** Two small findings: an unstated
step in Lemma L (G1, a positivity the proof uses) and a mismatch between the printed data term at l = 5 and the formula
of Theorem O′ (D1; the printed bound is valid and 1.49 nats weaker than the theorem). No step needs a hypothesis that
`overlap109.md` §1 and the note do not list.

| item | result |
|---|---|
| steps confirmed | 11 of 11 (table in §2) |
| steps with a gap | 1 (G1, an unstated positivity, derivable in one line) |
| steps with an error | 0 |
| discrepancy note against its own code | 1 (D1: the printed `ln D′` at l = 5 uses x_c as the origin of the decay; l = 2, 3, 4 agree with the theorem) |
| reviewer's bound at l = 2 | **−8.3476**, note −9.920 (+1.57 nats, stronger) |
| reviewer's bound at l = 4 | **−2.8927**, note −4.573 (+1.68 nats, stronger) |
| reviewer's code in the note's form | Λ = 6.3006 (l = 2) and 1.7762 (l = 4), note 6.312 and 1.780: reproduced to 0.011 and 0.004, on the stronger side |
| mutations | 11 of 11 fire, unmutated run exits 0 (§5) |

The 1.6 nats gained over the note come from two changes. First, steps where P = V̂ + ω² ≤ 0 use the oscillatory form of
the same comparison instead of the clamp a ≥ 10⁻³ (the note does not list this). Second, the data term is taken cell by
cell with ψ(x) ≥ ψ_max e^{−Λ(y_j)} instead of ψ ≥ ψ(x₁) (the note's §6 lists this). Both are proved in §1. Neither is needed to
confirm the note.

## 1. The reviewer's own derivation, written before `overlap575.md` was opened

Inputs read first: `overlap109.md` §1, §2 and Theorem O, `review_overlap109.md` (#574), `RESULTS.md` §4,
`dg_proof/RESULTS.md` §4.2 and L1–L3. The checkout at the start of the run did not have `review_overlap109.md`,
`overlap575.*` (they were merged to `main` later). I read `review_overlap109.md` from `origin/main` after a read-only
`git fetch origin main`, and opened `overlap575.md` only after `review_overlap575.py` and this section were written
(§7).

Setting. ψ = ψ_l > 0 (Lemma G.1), ψ″ = Pψ with P = V̂ + ω², u = ψ′/ψ, so **u′ = P − u²**. ψ ~ x^{3/2} at 0, so u → +∞
there. x_m is the global maximum point, ψ_max = ψ(x_m).

**What is needed.** For x₁ ≤ x_m, ln ψ_max − ln ψ(x₁) = ∫_{x₁}^{x_m} u dx. An *upper* bound of u on [x₁, x_m] is the
whole problem, and an upper bound of P gives an upper bound of u′. So the comparison runs forward in x, from a point
left of x₁ where u is unbounded, to the right.

**Step.** Let a² ≥ sup_{[y, y+d]} P and u(y) ≤ G (G = +∞ allowed). Put z = u − Y with Y′ = a² − Y², Y(y) = G. Then
z′ ≤ −(u + Y)z, so (z e^{∫(u+Y)})′ ≤ 0 and z ≤ 0 on the step. For G = +∞ take Y = a coth(a(x − y)). Write Y = φ′/φ,
φ″ = a²φ, φ(y) = 1, φ′(y) = G:

  φ(t) = cosh(at) + (G/a) sinh(at),  Y(t) = a(G cosh(at) + a sinh(at))/(a cosh(at) + G sinh(at)).

Then ∫_y^{y+d} u ≤ ln φ(d) and u(y + d) ≤ Y(d). If a² is replaced by P_up < 0 the same argument gives Y′ = −b² − Y²,
b² = −P_up, φ = cos(bt) + (G/b) sin(bt), and Y = b(G cos − b sin)/(b cos + G sin). It needs bd < π/2 and G ≥ 0.
Y may cross 0 inside the step, so the integral up to an unknown x_m inside the step is bounded by the maximum of ln φ,
at t* = atan(G/b)/b, where it equals ½ ln(1 + (G/b)²). G_{k+1} is clamped at 0 from below, which only weakens it.

**Monotonicity (the note's S6).** For Y(d; a, G) with G ≥ 0: ∂Y/∂G = a²/(a cosh + G sinh)² > 0 (direct), and with z =
∂Y/∂a: z′ = 2a − 2Yz, z(0) = 0, so z = ∫ 2a e^{−2∫Y} > 0. For ln φ = ln(cosh(ad) + G d sinh(ad)/(ad)): both terms
increase in a and in d, and the second in G, for G ≥ 0. In d: Y moves toward a, so it decreases in d if G > a and
increases if G < a. **G_{k+1} therefore needs an enclosure of d_k (both ends), and the cost needs the upper end.**

**Where the staircase starts and ends.**
- Start at y₀ < x₁ with G₀ = +∞. Steps left of x₁ feed G and add nothing to the cost.
- End at any x_end ≥ x_m. G ≥ 0 gives Y ≥ 0 in the hyperbolic branch, so ∫_{x₁}^{x_m}u ≤ ∫_{x₁}^{x_end}Y.
- A valid x_end = x_e is any point with V̂ ≥ 0 on [x_e, ∞): then w = −u ≥ ω there (the comparison argument of Lemma G.3,
  which uses only V̂ ≥ 0 and ψ ∈ L²), so ψ decreases past x_e and x_m < x_e, and ψ_max² ≥ 1/(x_e + 1/(2ω)).
  For l = 2, 3, 4, 5 I certify this by exact root counts of the numerator of V̂ (§3), without Theorems 3, 4.
- Data in a cell [y_j, y_{j+1}] with x ≤ x_m: ln ψ_max − ln ψ(x) = ∫_x^{x_m}u ≤ Λ(y_j), the sum of the costs of the
  steps from y_j on (with the maximum over a partial last step). So **ψ(x) ≥ ψ_max e^{−Λ(y_j)}**.

**Maximum left of x₁.** Lemma R (rightward, every z > 0): w(z) ≤ Q(z) = √(ω² + R(z)), R(z) = sup_{x≥z} V̂⁺, Q
non-increasing. So for x₁ > x_m and any x_c ≤ x_m: ln ψ_max − ln ψ(x₁) = ∫_{x_m}^{x₁} w ≤ Q(x_c)(x₁ − x_c) =: Q_*(x₁ −
x_c). For data at x > x_m the same gives ψ(x) ≥ ψ_max e^{−Q_*(x − x_c)}. Since x_m is unknown, a bound valid in both
cases is the maximum of the two: **cost(x) = max(Λ_j, Q_*(x − x_c)⁺)**. Needs: x_c ≤ x_m known, Q_* ≥ Q(x_c). With V̂ ≤
0 on [x_low, x_neg] and x_c ≤ x_low, Q_*² = ω² + sup_{x ≥ x_neg} V̂ works.

**What I expected to be delicate.** (1) V̂ must be evaluated across r_s, where g and V have poles; a rational V̂ removes
this. (2) The sup of P on a step must be an outward-rounded enclosure. (3) d_k enters G_{k+1} and the cost with opposite
signs. (4) A step with P < 0 needs care: with a² clamped at a tiny positive number the bound is valid and loose (§3,
PL2). (5) Data past x_m need the rightward comparison.

## 2. Step by step

Hypotheses are those of `overlap109.md` §1 and Lemmas G, R, S′ of §2 there, as the note says.

| # | step | verdict | evidence |
|---|---|---|---|
| 1 | Lemma L: u ≤ Y_k on step k, u(y_k) ≤ G_k, ln ψ(y_{k+1}) − ln ψ(y_k) ≤ ln φ_k(d_k⁺), start from +∞ | confirmed (gap G1) | same as my §1. Planted ψ = x^{3/2}e^{−x}: Λ ≥ true (PL1), u ≤ G_k at every grid point (PL3a); real l = 2..5: G_k ≥ true u at every grid point (R1) |
| 2 | S6: Y increasing in a and G, ln φ increasing in a, G, d | confirmed | by hand in §1 (∂Y/∂G = a²/(a cosh + G sinh)², variational equation in a), and 4000 samples (S1, a·d ≤ 8) |
| 3 | G_{k+1} = max(Y_k(d⁻), Y_k(d⁺)), cost at d⁺ | confirmed | my §1: Y moves toward a, so the sign of ∂Y/∂d is the sign of a − G; the maximum over both ends is valid either way |
| 4 | Lemma V: V̂ = W/(r⁴χ²), (cr − 6)W = … | confirmed | the printed identity is equal to my V̂ = φ₀″/φ₀ in exact rationals at l = 2, 3, 4, 5 (V1); mutation `vcoef` fires |
| 5 | Theorem O′ step 1: ψ_max² ≥ 1/(x_e + 1/(2ω)) | confirmed | Lemma G.4 as reviewed in #574; my own argument needs only V̂ ≥ 0 beyond x_e (§1); true ψ_max against the bound: slack 0.44 nats at l = 2, 4 |
| 6 | Step 2, x_m ≥ x₁: ln ψ_max − ln ψ(x₁) ≤ Λ₀ | confirmed | Y > 0 and x_m < x_neg ≤ y_N; true Λ against Λ₀ at l = 2, 3, 4 (R2) |
| 7 | Step 2, x_m < x₁: ≤ Q_*(x₁ − x_c) | confirmed | Lemma R from x_m, R(x_m) = R(x_neg) since V̂ ≤ 0 on [x_low, x_neg], x_m > x_low ≥ x_c. l = 5 has x_m = 0.01916 < x₁ = 0.02; true w ≤ Q_* at samples (R4b); mutation `Qlow` fires |
| 8 | Λ_eff = max(Λ₀, Q_*(x₁ − x_c)⁺) | confirmed | it covers both cases; without the second term the bound fails at l = 4, 5 on data right of x_m (mutation `noQ`, R4c) |
| 9 | Step 3 and D′ = ∫h e^{−Q_*(x − max(x₁, x_c))⁺} | confirmed (D1) | three ranges re-derived (§4); the formula is valid. The code prints a different, weaker D′ at l = 5 (D1) |
| 10 | Certificates: x_e ≥ x_neg, x_c ≤ x_low, R_* from Lemma S′ at ρ = 9.6359 | confirmed | x_e: my exact root counts (F2c); x_c: my V̂ > 0 on (0, r_a] by exact counts (F2b) gives x_a ≈ x_c at every l (0.3995, 0.0794, 0.0264, 0.0113); R_*/ω² against my direct enclosure of sup V̂ beyond x_a: 1.24ω² at l = 4, the note's 5.34ω² is larger, so valid |
| 11 | CA1: l = 2, 4 bounds hold, gaps 2.04 and 2.50 | confirmed | reviewer's code in the note's form gives Λ within 0.011 and a bound at least as strong (§3); the true ln a_l from my own ψ and quadrature equals the note's −7.882, −2.070 |

**Hypotheses.** The proof of Theorem O′ uses: ψ > 0 (G.1), ψ increasing on (0, x_low] (G.2, Theorem 4), x_m ∈ (x_low,
x_neg) and ψ_max² ≥ … (G.4, Theorems 3, 4), Lemma R, Lemma S′ at y_{k0} ≥ x_*, the sign identity sign V̂ = sign Ψ on ρ >
6, the certified c·r_* ≤ 9.1152 and 9.6359 ≤ c·r_neg. All are in `overlap109.md` §1 or its lemmas. Not listed and used:
G_k > 0 (G1 below), which follows from G₀ = ∞, a_k > 0. Not used: χ > 0 beyond the per-step check R1 (the note works
with W/(r⁴χ²), where χ ≠ 0 is checked on each step), so the listing gap G1 of #574 does not recur.

## 3. The reviewer's code

`review_overlap575.py` (no import from `overlap575.py`, `overlap109_lib.py` or `modes.py`, except the one cross-check
X3, which imports `modes.psihat_unnorm` and compares). Own χ from the formula of dg_proof Lemma A; own V̂ from sympy
(φ₀″/φ₀, exact, `cancel`); own ψ from the closed form (−∂ₓ + g)Ψ_DG with the pole of g cancelled by sympy; own overlap
quadrature; own staircase in mpmath `iv` (40 digits) with rational grid points and enclosures of x(r); own exact root
counts (sympy `count_roots`).

Checks (every check can fail; `--mutate=NAME` breaks one input):

| check | what |
|---|---|
| PL1–PL3 | planted ψ = x^{3/2}e^{−x}, ω = 1 (P = 3/(4x²) − 3/x + 1, x_m = 3/2): Λ ≥ true, gap ≤ 0.25, u ≤ G_k, Lemma R at x₁ = 2 |
| S1 | Y, ln φ monotone in a, G, d (4000 samples) |
| F1 | ψ″ = (V̂ + ω²)ψ with ψ from the closed form: relative residual < 10⁻¹⁵ (observed 10⁻³⁹) at six points |
| F1s | the same identity as an exact rational identity (sympy `cancel` of u_x + u² − V̂ − ω², u = ψ_x/ψ), l = 2..5: it holds across r_s, so V̂'s identification there does not rest on dg_proof L1 |
| V1 | the note's Lemma V identity equals my V̂, exact |
| F2 | exact root counts: denominator > 0, numerator B has two roots, V̂ > 0 on (0, r_a] and on [r_e, ∞) |
| F3 | ψ > 0 on 800 points, x_a < x_m < x_e |
| R1 | G_k ≥ true u at every grid point |
| R2 | Λ(y_j) ≥ ln ψ_max − ln ψ(y_j) at sampled grid points |
| R3 | bound ≤ true ln a_l (mp quadrature) |
| R4 | R_a ≥ sampled sup V̂, w ≤ Q_*, ψ(x) ≥ ψ_max e^{−cost} on every data cell |
| N1, N2 | the note's form of the staircase reproduces the note's Λ and bound or is stronger (one-sided), and not more than 0.05 stronger |
| D1 | the note's printed ln D′ against the theorem's formula, from the numbers printed in the note |
| X3 | my ψ against `modes.psihat_unnorm` |

Thresholds written before the first run: PL2's 0.25, F1's 10⁻¹⁵, R3's `≤`. Written after reading the note: N1, N2 (0.001
one-sided, 0.05 guard) and D1 (0.002, 0.01).

Results (grid ratio 1.002 in r for r ≥ r(x₁), 1.02 below; data [0.02, 0.05]; `review_overlap575_output.txt`):

| l | ω | ln a_l (true) | reviewer's bound | gap | note's bound | gap (note) | Λ(x₁), mine | Λ, mine in the note's form | Λ, note |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 2 | −7.8820 | **−8.3476** | 0.466 | −9.920 | 2.038 | 5.6565 | 6.3006 | 6.312 |
| 3 | 10 | −4.3890 | −4.8498 | 0.461 | −6.497 | 2.108 | 3.0446 | 3.6889 | 3.696 |
| 4 | 30 | −2.0698 | **−2.8927** | 0.823 | −4.573 | 2.504 | 1.1351 | 1.7762 | 1.780 |
| 5 | 70 | −2.3086 | −4.4822 | 2.174 | −6.457 | 4.149 | 0.0062 | 0.4156 | 1.492 |

True ln ψ_max − ln ψ(x₁) (exact ψ): 5.630, 3.022, 1.112 and 0.0066 at l = 2..5. At l = 2 the gap 0.466 is the ψ_max step
(0.340 − (−0.102) = 0.442) and 0.024 from the staircase and the cell rounding. At l = 5 the maximum (x_m = 0.01916) lies
left of x₁ = 0.02: my Λ(x₁) = 0.0062 is then not a bound of that difference (it bounds ∫_{x₁}^{x_m} u for x_m ≥ x₁), and
the `cost` is the decay branch Q_*(x − x_a), which is why the case split is needed.

**l = 2 certified.** Λ(x₁) = 5.6565 (upper bound, enclosure), −½ ln(x_e + 1/(2ω)) = −0.10201 with x_e = 0.97632008
certified by exact root count (V̂ > 0 on [r_e, ∞), r_e = 2.67409822 against the root r_neg = 2.67407148), data term from
the 1254-step grid. The enclosures are `iv` enclosures, rounded outward, with rational grid points. ln a_l (true) is the
mp quadrature, not an enclosure.

The note's form, and the difference of 0.011 at l = 2. Same grid (ratio 1.002 from 0.1·r(x₁)), the clamp a ≥ 10⁻³ where
the enclosure is ≤ 0, hyperbolic form only, crude data term ψ ≥ ψ(x₁): Λ = 6.3006 and bound −9.909 at l = 2, against the
note's 6.312 and −9.920 (mine stronger by 0.011); Λ = 1.7762 at l = 4 against 1.780 (0.004). Probes (`--probe-shift`,
`--nsub`, `--start-div`; `review_overlap575_probes_output.txt`):

| change to my note-form run | Λ at l = 2 | Λ at l = 4 |
|---|---|---|
| as run (4 sub-intervals per step, start r(x₁)/10) | 6.3006 | 1.7762 |
| 1 enclosure per step | 6.3083 | 1.7805 |
| x₁'s grid point 0.1% lower in r | 6.3036 | 1.7797 |
| x₁'s grid point 0.2% lower in r | 6.3066 | 1.7831 |
| start r(x₁)/3 | 6.3115 | 1.7818 |
| start r(x₁)/5 | 6.3019 | 1.7768 |
| start r(x₁)/20 and /50 | 6.3005 | 1.7762 |
| the note | 6.312 | 1.780 |

One enclosure per step (+0.008) and a start rounded down by up to one grid step (+0.003 per 0.1%) account for most of
the 0.011. I did not reproduce the note's digit exactly and did not separate the two. The note's claim that the choice
of start is flat below 0.1·r(x₁) holds (6.3006, 6.3005, 6.3005 at /10, /20, /50).

**First-run events (for the record).**
- PL2 failed on the first run: gap 0.550 against the threshold 0.25. Cause: the planted P is negative on a stretch, and
  with a² clamped the comparison keeps Y′ ≈ −Y², far from the true decay. The threshold was kept. The method was changed
  to the oscillatory form (§1), and the gap is now 0.0056. The clamp form is kept as the note's form (N1, N2).
- S1: three violations of 4000 at a·d ≈ 37, where ∂Y/∂G ~ e^{−2ad} ≈ 10⁻³³ is below the resolution of the 40-digit
  difference. The sample is now restricted to a·d ≤ 8. The claim is not weakened: the derivative formula is exact.
- F3c failed at l = 4: the data [0.02, 0.05] reach past x_m = 0.0447. The rightward branch (Q_*) was added to the cost;
  before this the bound was not proved at l = 4.
- N1 and N2 were two-sided at 0.01 and failed by 0.0114 and 0.011 (mine stronger). Changed to one-sided (the acceptance
  reads "reproduces or stronger") with a 0.05 guard on the other side.
- A crash (complex root of ψ′ at l = 5, from a coarse scan) is now a FAIL line; the scan is geometric.

## 4. Theorem O′ step 3 and D′, in my words

For x ≥ x₁. (a) x₁ ≤ x ≤ x_low: ψ(x) ≥ ψ(x₁) (G.2). (b) x ≥ x_low ≥ x₁: ψ(x) ≥ ψ(x_low)e^{−Q_*(x − x_low)} ≥
ψ(x₁)e^{−Q_*(x − x_low)}, and x_low ≥ max(x₁, x_c) gives ≥ ψ(x₁)e^{−Q_*(x − max(x₁, x_c))}. (c) x₁ > x_low: Lemma R from
x₁, Q(x₁) ≤ Q(x_low) ≤ Q_* (V̂ ≤ 0 on [x_low, x_neg]). So ψ(x) ≥ ψ(x₁)e^{−Q_*(x − max(x₁, x_c))⁺} on x ≥ x₁, which is
the note's D′. It is correct. It is loose by the rise of ψ on [x₁, x_c], about 0.9 nats at l = 2, which the note's §6
names; the cell-by-cell form of §1 removes it.

## 5. Mutations

`python3 -I review_overlap575.py --l 2,4 --mutate=NAME`. Unmutated: exit 0. Mutation outputs are in the raw folder.

| mutation | what is broken | exit | FAIL lines | first check that fired |
|---|---|---|---|---|
| `sign` | sup P lowered by 2 (planted) and by 2ω² (real) in the staircase | 1 | 13 | PL1 (planted Λ below the truth) |
| `right` | a_k from V̂ at the right end of the step, not the sup | 1 | 11 | PL1 |
| `startfinite` | G₀ = 1 instead of +∞ | 1 | 5 | R1 (G_k < true u) |
| `xe` | r_e = 0.9 r_neg: x_e left of x_neg | 1 | 7 | F2c (V̂ > 0 beyond r_e fails) |
| `omega` | ω shifted by 0.1 | 1 | 11 | F1 (ψ″ ≠ (V̂ + ω²)ψ, residual 0.11) |
| `noS1` | the monotonicity test reversed | 1 | 2 | S1 (4000 of 4000 violate) |
| `Qlow` | Q_* = ω (no hump) | 1 | 5 | R4b (true w = 2.83 > Q_* = 2 at l = 2) |
| `noQ` | decay branch dropped from the cost | 1 | 2 | R4c at l = 4 (ψ below ψ_max e^{−cost} right of x_m) |
| `chi` | c₃ of χ scaled by 1.01 (l ≥ 3) | 1 | 7 | F1 at l = 4 (residual 10.8) |
| `vcoef` | last term of the note's W identity dropped | 1 | 5 | V1 |
| `xc2` | D1's formula with x_c as origin (the code's form) | 1 | 2 | D1 at l = 5 |

All 11 exit 1 with at least one `FAIL` line; none stops on a crash only. The unmutated run exits 0, 130 PASS lines for l
= 2..5. The first version of `omega` (0.99ω) was not tried: F1's residual is exact, so any shift fires. The first
version of `chi` crashed (a complex logarithm) before any check; F1 now runs first and crashes are recorded as `FAIL
CRASH` lines.

## 6. Findings for the issue (not fixed in the note)

| # | kind | where | what |
|---|---|---|---|
| G1 | gap, derivation | Lemma L | the proof uses G_k > 0 (ln φ increases in a_k only for G_k ≥ 0; Y > 0 lets Theorem O′ extend the integral to y_N). It follows from G₀ = ∞, a_k > 0: Y′ = a² > 0 at Y = 0, so G_k stays positive. Not stated. |
| D1 | discrepancy, note against its code | §3 table, column ln D′, l = 5 | `data_term` integrates e^{−Q_*(x − x_c)⁺}. Theorem O′ and its proof give e^{−Q_*(x − max(x₁, x_c))⁺}. They agree when x₁ ≤ x_c (l = 2, 3, 4). At l = 5, x₁ = 0.02 > x_c = 0.0113: printed ln D′ = −6.645, formula −5.153; the printed bound −6.457 would be −4.966 (gap 2.66, not 4.15). The printed bound is valid. The decay Q_*(x₁ − x_c) = 1.49 is counted twice. |
| I1 | confirmation | `overlap575.md` §3 | the "flat below 0.1" start claim holds (checked at /10, /20, /50) |
| I2 | possible improvement | §6 of the note | cell-by-cell data term and the oscillatory form for P < 0 give −8.348 (l = 2), −2.893 (l = 4): gaps 0.47 and 0.82. Not a defect. |

No error was found in Lemma L, Lemma V or Theorem O′. The review does not check: `overlap575.py` line by line (only
against its printed outputs, by an independent construction), the all-l claims of Theorems 3, 4 (listed facts; for l =
2..5 I counted roots exactly instead), `hat_stair`'s R_* beyond the comparison to my enclosure of sup V̂, and R8's 18
pairs.

## 7. What the code shares with the note

Shared as formulas: χ (Lemma A of dg_proof), V̂ = g² − g_x with g = ψ₀′/ψ₀ (dg_proof §4.2), the closed form ψ = (−∂ₓ +
g)Ψ_DG (modes.py docstring), and the facts of `overlap109.md` §1. Not shared: no import from `overlap575.py`,
`overlap109_lib.py`, `causal.py`; `modes.py` only in the cross-check X3 (my ψ equals `modes.psihat_unnorm` to 10⁻⁴⁰ at l
= 2..5). V̂ is built twice: sympy φ₀″/φ₀ (mine) and the note's W formula (V1, exact) and tested against ψ″/ψ − ω² (F1).
Libraries: mpmath 1.3 (`iv`, `mp`), sympy 1.14, `fractions`.

Reading order. I read `overlap109.md`, `review_overlap109.md`, `RESULTS.md` §4 and `dg_proof` first, wrote §1 and
`review_overlap575.py` (checks PL, S1, F, R, and a staircase that reached −8.348 at l = 2), and only then opened
`overlap575.md`, `overlap575.py` and `overlap575_output.txt`. The comparisons N1, N2, D1, V1, the symbolic F1s and the
probes of §3 were added after reading.

## 8. Follow-ups

1. Fix D1 in `overlap575.py`: `data_term` with origin max(x₁, x_c). That gains 1.49 nats at l = 5 and changes nothing at
   l = 2, 3, 4.
2. State G_k > 0 in Lemma L.
3. Use the cell-by-cell data term and the oscillatory step: a gain of 1.6 nats at l = 2, 4 for no new hypothesis.
4. Replace R_* of Lemma S′ by a direct enclosure of sup V̂ beyond x_neg (`sup_V_beyond` here): 1.24ω² against 5.34ω² at
   l = 4, which also shrinks the decay branch at l = 5.
5. A statement uniform in l remains open (note §6).

## 9. Commands

From `phase2/ill_posed`, Python 3.14.4 with sympy 1.14.0, mpmath 1.3.0 (`~/venv/bin/python`), one thread, `nice -n 10`:

```
OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -I -u review_overlap575.py --l 2,3,4,5 > review_overlap575_output.txt     # exit 0, 130 PASS, 57 s
OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -I -u review_overlap575.py --l 2,4 --mutate=NAME                         # each of §5, exit 1
OMP_NUM_THREADS=1 nice -n 10 ~/venv/bin/python -I -u review_overlap575.py --l 2,4 --nsub 1 --start-div 10 --probe-shift 0  # a probe of §3
```

The probe table of §3 is the output of the third form for the eight settings listed in
`review_overlap575_probes_output.txt` (raw folder `I578-negative-mass-sprite1`, with the mutation outputs). The numbers
quoted from the note are from `overlap575.md` §3 and `overlap575_output.txt` at `origin/main` 8fcc388.

