# Review of #180's certificate and Proposition 6 (#416)

Independent review of `conical_params.md` Theorem D (**certified**, "independent review pending") and Proposition 6, by
a hand re-derivation of the five bounds and a second implementation in exact rationals. Script
`conical_params_review.py`, output `conical_params_review_output.txt`, raw folder `I416-mac` of negative-mass-raw.

**Answer.** Proposition 6's five bounds re-derive by hand and equal `conical_params.md` §2's (**proved** by hand; no error
in §2). Theorem D's five conditions, reimplemented in exact rationals, give `eta_table.csv`'s η_R at 953 of 980 pairs and
one integer less at the other 27 (F_∞ = 1.5 and 3), because the reference search starts at `isqrt(1000(1 + f²)) + 1`
and skips a first integer one below it; the reference's own `certificate` holds at my η_R and fails one below at all
980 pairs, so nothing is unsound. The wording "first integer" is false at those 27 pairs, and the table cannot test
R_i, R_iv, R_v (breaking any of them moves 0 of 980 pairs).


## 1. What was used, what was shared

Used from #168 and #180, and nothing else: Theorem D's five conditions and Proposition 6 (`conical_params.md` §2–§3),
Theorem A's inequalities (a)–(e), Lemma 2 and the cubic's coefficients (`conical_attraction.md`), and the grid
(F_∞, C) read from `eta_table.csv` of raw `I180-rpi5` (two columns, before any comparison). `conical_params.py` and
`conical_attraction.py` were opened only after my own bounds and my own η_R table existed.

**Shared with #180, and what is not.** Opened only after my table and my bounds existed: `conical_params.py` (certificate,
`eta_R`, `ln_bounds`, `R_real`) and `conical_attraction.py` (`exp_upper`).

| item | shared? |
|---|---|
| Theorem D's five conditions, written in the note | shared (the statement; both implement it) |
| constants 1.14, 50, 7/4, 9/4, K_E = 1, a = 1/4, box 1/1000 | shared (read from the notes; K_E and the five integrals re-derived by hand, §2) |
| the grid (F_∞, C): 28 × 35 | shared (columns F_∞, C of `eta_table.csv`) |
| Fraction arithmetic | shared in kind: both use `fractions.Fraction` |
| ln n | not shared: mine is an incremental atanh sum and `ln_direct`, theirs `ln_bounds` (ln 2 plus atanh, N = 32, 2¹²⁰ fixed point) |
| exp upper bound | not shared in code; same method (Taylor sum plus geometric tail), separately written, checked against mpmath |
| ū | differs by a rounding-size amount: mine uses the square of a rigorous e_hi, theirs `exp_upper(9σ₀/2)` |
| search for η_R | not shared: mine is a linear scan from η₀ = 2, theirs a start at `isqrt(1000(1 + f²)) + 1`, growth ×1.3, bisection |
| R_i…R_v | derived by hand first (§2.3); the code's formulas equal the note's and `R_real` |
| the integrator, Newton, Φ, Theorem E | not used by me |


## 2. Hand re-derivation of Proposition 6

Notation of `conical_attraction.md`: σ = η⁻², τ = ln(η/η₀), g = G², b = gσ, a² = σb, u = σ(1 + g), y = η³F′/F,
ζ = y − 4, ω = 2/y, z = ζ/σ. System (1): (ln G)′ = σy, ζ′ = −2ζ + f, f = −ζ²/2 + ê/2 − σy², with ê = y²e and e
from the huge root x = (1 − e)/(2a) of the cubic.

### 2.1 The integrand

Define E := e + 2σ + (b − σ)ω. Since y²ω/2 = y and b − σ = σ(g − 1),

    y²E/2 = ê/2 + σy² + (g − 1)σy,

so −ζ²/2 − σy(2y + g − 1) + y²E/2 = −ζ²/2 + ê/2 − σy² − 2σy² − (g − 1)σy + σy² + (g − 1)σy ... = −ζ²/2 + ê/2 − σy²
= f (sympy `L5f`: the σy² and (g − 1)σy terms cancel in pairs). With y = 4 + ζ:
y(2y + g − 1) = 28 + 4g + 15ζ + gζ + 2ζ². Because σ′ = −2σ,

    z′ = (ζ′ + 2ζ)/σ = f/σ = −4(g + 7) − ζ(15 + g) − ζz/2 − 2ζ² + y²E/(2σ).

Put g = g_∞ + (g − g_∞) and φ₁ = −4(g_∞ + 7): z′ = φ₁ + ρ with ρ as in (6). Integrating, with t = ln η₀ + τ and
z(0) = η₀²ζ₀: z − φ₁t = η₀²ζ₀ − φ₁ ln η₀ + ∫₀^τ ρ, which is (6). The five terms of ρ are the five bounds. **Agree**
with §2's proof, line for line (sympy `L5f`, `L5z` confirm the algebra).

### 2.2 Inputs from Theorem A

(c) |ζ| ≤ 1.14(a + b̄τ)e^{−2τ}, b̄ = 50ū, ū = e^{9σ₀/2}σ₀(1 + G_b²); (b) y ∈ [7/2, 9/2]; (e) G increases to G_∞ ≤
G₀e^{9σ₀/4} and |ln(G/G_∞)| ≤ (9/4)σ; Lemma 4 below: |E| ≤ K_Eu². G₀ ≤ G_b gives G_∞ ≤ G_be^{9σ₀/4}, g ≤ g_∞ ≤
g_hi. The integrals, by sympy (`integrals`): ∫τ^k e^{−2τ} = 1/2, 1/4, 1/4 and ∫τ^k e^{−4τ} = 1/4, 1/16, 1/32 for
k = 0, 1, 2.

### 2.3 The five bounds

| | term | step | bound | vs §2 |
|---|---|---|---|---|
| i | 4(g_∞ − g) | g_∞ − g = g_∞(1 − e^{−2λ}) ≤ 2λg_∞, λ = ln(G_∞/G) ≤ 9σ/4; so ≤ 4·(9/2)σg_hi; ∫σ = σ₀/2 | 9g_hiσ₀ | agree |
| ii | \|ζ\|(15 + g) | ≤ 1.14(15 + g_hi)(a + b̄τ)e^{−2τ}; ∫ = a/2 + b̄/4 | 1.14(15 + g_hi)(a/2 + b̄/4) | agree |
| iii | ζ²/(2σ) | σ = σ₀e^{−2τ}: ≤ (1.14²/2)η₀²(a + b̄τ)²e^{−2τ}; ∫(a + b̄τ)²e^{−2τ} = a²/2 + ab̄/2 + b̄²/4 | (1.14²/2)η₀²(a²/2 + ab̄/2 + b̄²/4) | agree |
| iv | 2ζ² | ≤ 2·1.14²(a + b̄τ)²e^{−4τ}; ∫ = a²/4 + 2ab̄/16 + b̄²/32 | 2·1.14²(a²/4 + ab̄/8 + b̄²/32) | agree |
| v | y²E/(2σ) | y²/2 ≤ 81/8, \|E\|/σ ≤ K_Eu²/σ = K_Eσ(1 + g)² ≤ K_Eσ(1 + g_hi)²; ∫σ = σ₀/2 | (81/16)K_Eσ₀(1 + g_hi)² | agree |

Signs: in (i) g_∞ ≥ g, so the integrand is |·| = 4(g_∞ − g) and no cancellation is used; (ii)–(v) are bounded in
absolute value. The step in (iii) uses ζz/2 = ζ²/(2σ) ≥ 0, so there too the sign is irrelevant to the bound.
Every bound is increasing in G_b (through g_hi and b̄), in a and in g_hi, so R(η₀, G_b, 1/4) bounds I on the whole box
B; R_iii ≈ 0.0203η₀² (a = 1/4) is the only one that grows with η₀, and is 8 % of the leading η₀²/4.

**Weaker or stronger than §2: none.** In the code the only difference from the printed formulas is that ū uses a
rigorous upper bound `ehi²` ≥ e^{9σ₀/2} where §2 writes the exponential; that makes my R larger by a relative amount
~ 1e-16·σ₀ and cannot move an integer outside a window of that width.

### 2.4 Lemma 4 (K_E = 1) by hand

On the root, κE = 4a²(1 − Q/(1 − e)²) − (b − σ)²ω with κ = 1 − b + σ, Q = ω² + 2c_P(1 − e) − c_P², c_P = 1 + 2σ
(Lemma 3(d); off the root the left minus the right is −[(1 − e)²(κ(1 − e) − M) − 4a²Q]/(1 − e)², where M = μ + (b −
σ)ω, checked by sympy as `L3d` and by hand: the ω-terms give (b − σ)ω(κ + b − σ − 1) = 0 and the rest κ(1 + 2σ) − μ −
4σb = 0). With (1 − e)² − Q = (e + 2σ)² − ω² (`L3c`), θ = 1/(1 + g), ε = e/u, u(1 − 2θ) = b − σ:

    E/u² = [4θ(1 − θ)((u(ε + 2θ))² − ω²)/(1 − εu)² − (1 − 2θ)²ω] / (1 − u(1 − 2θ)).

Lemma 2 gives |ε| ≤ α + β/y ≤ 51/25 + (181/50)/(7/2) < 77/25, u ≤ 1/1000, ω ∈ [4/9, 4/7]. Then |u(ε + 2θ)| < 0.0051,
so (u(ε + 2θ))² < ω² and the first term of the bracket is ≤ 0; both terms are ≤ 0, and 4θ(1 − θ) + (1 − 2θ)² = 1,
so |bracket| is a convex combination of ω²/(1 − εu)² ≤ 0.329 and ω ≤ 4/7. Divided by 1 − u ≥ 0.999: |E|/u² ≤ 0.5726.
So K_E = 1 holds with a factor 1.7 to spare. **Agree** (the true supremum, at θ = 0, is 4/7).

### 2.5 The conditions of Theorem D

Reading of Proposition 6 into the five conditions: on ζ₀ = +1/4, c ≥ η₀²/4 + 4(g_∞ + 7)ln η₀ − R and g_∞ ≥ g_lo
because G_∞ ≥ G₀e^{7σ₀/4} ≥ G_ae_lo; on ζ₀ = −1/4, c ≤ −η₀²/4 + 4(g_hi + 7)ln η₀ + R. Both use ln η₀ > 0 and a
bracket t_lo ≤ ln η₀ ≤ t_hi. Conditions 2 and 3 are the G-faces. **Agree** with §3.

## 3. The second implementation

### 3.1 What ran

All from `notes/warp`, with `~/Source/negative-mass/.venv/bin/python -I`, nice 10, at most two processes. Logs, tables and
the grid are in raw folder `I416-mac` (`logs/`); `conical_params_review_output.txt` holds the output with each exit code.
`conical_params_review.py` has sha256 a2193e68…b42b541, frozen before the real run; the 27 mutations had fired in a
development run of that script.

| run | exit | result |
|---|---|---|
| `conical_params_review.py --grid=full --gridfile=grid_pairs.csv` (10 checks, my table) | 0 | 10 run, 0 failed; 695 s |
| `--compare` of my table with `eta_table.csv` | 1 | `eta_equal` FAIL: 953 of 980 equal, 27 differ (§3.3) |
| `--controls` | 0 | 27 mutations, 0 missed; the nominal run of the declared checks passed first |
| ten `--mutate=R-… --only=table --table-only` full-grid tables | 0 each | §3.4 |
| `conical_params_review_xcheck.py` (after the comparison; nominal, `--mutate=off1`, `--mutate=n0-ceil`) | 0, 1, 1 | X1–X3 pass; the two mutations fire X1 and X3 |
| `conical_params_review_rbreaks.py` | 0 | the table of §3.4 |

### 3.2 The ten checks (all PASS)

| check | what it showed |
|---|---|
| `ln_enclosure` | 166 values of ln n, two routes and mpmath; width ≤ 1.50e−53 (bar 2⁻¹⁵⁰ = 7.0e−46) |
| `exp_enclosure` | 155 values; u ≥ e^x, relative excess ≤ 1.46e−49 (bar 2⁻¹²⁰) |
| `integrals`, `hand_quad` | the J tables equal sympy's; R_i…R_v equal the quadrature of the integrand bounds, worst relative difference 3.5e−41 (bar 1e−25) |
| `algebra` | Lemma 3 (a)–(d), Lemma 2's identity, Lemma 5's f and z′: all True in sympy |
| `E_hand` | hand bound 0.5726; 20000 exact points, max 0.5709; true sup 4/7 = 0.5714; K_E = 1 holds |
| `planted` | 12 cases equal their hand-computed first integers (127, 179, 142, 190, 122, 183, 127, 178, 179, 4048, 127, 128) |
| `probe` | 20 planted windows: the first integer is n₀ + 1 = 701 at all 20 |
| `terms` | RK4 of system (1) on the huge root at 8 data: T_x/R_x ≤ 0.902, 0.883, 0.779, 0.782, 0.407 for x = i…v; \|I\|/R ≤ 0.774; \|E\|/u² ≤ 0.4999; (d) against the definition 6.5e−34; the two routes to c differ by 1.4e−7 at h, falling 16.3× when h doubles |
| `scan_equiv` | 980 pairs: the literal five conditions hold at η_R, fail at η_R − 1, hold at 44100 integers above |

R_i has the least slack against the true integrand (0.902); R_v has 2.5×. **Numerical evidence**, eight data.

### 3.3 The comparison with `eta_table.csv`

`eta_equal` **fails**. 953 of 980 η_R are equal; the 27 that differ are all one lower in mine:

| F_∞ | pairs | C range | mine | reference | search start n₀ of the reference | √(1000(1 + F_∞²)) |
|---|---|---|---|---|---|---|
| 1.5 | 12 | −300 … 100 | 57 | 58 | 58 | 57.0088 |
| 3 | 15 | −1000 … 1000 | 100 | 101 | 101 | 100.0000 |

Cause, read from `conical_params.py` after the comparison: `eta_R` begins at `n0 = max(3, isqrt(int(1000(1 + f²))) + 1)`,
returns n₀ if the certificate holds there, and otherwise grows by 1.3 and bisects; it never tests below n₀. The box
condition uses G_b = f(1 − 3σ₀/2) < f, so it can hold one integer below the first integer with σ₀(1 + f²) ≤ 1/1000. At
F_∞ = 1.5 it holds at 57 (1000(1 + G_b²) = 3247.9 ≤ 57²) and fails at 56; at F_∞ = 3 it holds at 100 (9997.3 ≤ 10⁴) and
fails at 99. At F_∞ = 3 the bound 1000(1 + 9) = 10⁴ is a perfect square, so `isqrt + 1` skips 100. The start
`isqrt(1000(1 + f²))` without the `+ 1` is a valid lower bound: G_b² ≥ f²(1 − 3σ₀) gives n² ≥ 1000(1 + f²) − 3.

Post hoc cross-check (`conical_params_review_xcheck.py`, not independent: it imports `conical_params.py`):

| check | result |
|---|---|
| X1 the reference `certificate` holds at my η_R | 980 of 980 |
| X2 it fails at my η_R − 1 | 980 of 980 |
| X3 the pairs with my η_R below n₀ are exactly the 27 pairs that differ | equal sets |

So the two implementations agree on the certificate at every integer tested and differ only in where the search starts.
Both η_R are certified; the reference's is not the first at 27 pairs. The counts quoted in `conical_params.md` §6 are
equal in both tables: η_R ≤ 200 for 263 and ≤ 1000 for 479 of 980; maximum 1319640 at F_∞ = 0.001, C = −10⁸. The
reference column `recheck_1.5_2` is a boolean (980 of 980 True); I did not recompute it.

### 3.4 What each break of R does to the 980 pairs

Each break is a `--mutate` of my script: one bound scaled by 1/2 (`R-half-x`) or dropped (`R-drop-x`). Pairs moved: η_R
differs from my unbroken table.

| break | pairs moved | max \|Δη_R\| | pairs differing from the reference |
|---|---|---|---|
| R-half-i | 0 | 0 | 27 |
| R-half-ii | 5 | 1 | 32 |
| R-half-iii | 637 | 28233 | 664 |
| R-half-iv | 0 | 0 | 27 |
| R-half-v | 0 | 0 | 27 |
| R-drop-i | 0 | 0 | 27 |
| R-drop-ii | 10 | 1 | 37 |
| R-drop-iii | 637 | 54728 | 664 |
| R-drop-iv | 0 | 0 | 27 |
| R-drop-v | 0 | 0 | 27 |

R_iii (≈ 0.0203η₀²) and, barely, R_ii change η_R. R_i, R_iv and R_v do not, in either direction, on the real grid: each is
below the step of about n/2 that one integer moves conditions 4 and 5 (README of `I416-mac`, table of R_x against the
step). They are therefore tested by the hand derivation (§2.3), by `terms` and `probe`, and not by the table. The same
holds for the reference's table: an error of a factor 2 in R_i, R_iv or R_v would not change any entry.

## 4. What I re-derived

| item | how | verdict | shared with #180 |
|---|---|---|---|
| integrand ρ and z′ (Proposition 6, step 1) | by hand, sympy `L5f`, `L5z` | agree | system (1), the definition of E |
| R_i | by hand §2.3 | agree | constants 9/4, g_hi |
| R_ii | by hand §2.3 | agree | 1.14, b̄ = 50ū, a |
| R_iii | by hand §2.3 | agree | same |
| R_iv | by hand §2.3 | agree | same |
| R_v and K_E = 1 | by hand §2.4 (0.5726), 20000 exact points | agree; margin 1.7 | Lemma 2's ε bound 77/25 |
| the five conditions of Theorem D | exact-rational code | agree on the certificate at 980 of 980 η_R | the statement, the box, G_a, G_b, e_lo, e_hi, c* |
| η_R table | linear scan | 953 equal, 27 one lower than the reference | the grid |
| size of R against the true I | RK4 on the huge root | \|I\|/R ≤ 0.774 (reference: 0.761 on eight data) | the reduced system and the cubic (#168) |

Assumed and not re-derived: Theorem A (a)–(e), Lemma 2, the cubic's coefficients and Theorem B (#168), N = 8ρ⁶D,
Poincaré–Miranda, the continuity of Φ, Theorem E, `realize`, `jacobian`. I did not review the 512-cell interval code of `E_bound`; K_E = 1 is
re-derived by hand instead.

## 5. Findings

1. `eta_table.csv`'s η_R is not the first integer at 27 pairs (F_∞ = 1.5, 12 pairs: 58 for 57; F_∞ = 3, 15 pairs: 101 for
   100). Cause: the search start `isqrt(1000(1 + f²)) + 1` (§3.3). Both values are certified. Affects the wording of
   `conical_params.md` §6 (line 232, the F_∞ = 3 remark), §10 ("Error bars") and the docstring of `eta_R`.
2. The table is blind to R_i, R_iv, R_v (§3.4). No error is implied; the evidence for them is the hand derivation and
   `terms` (R_i with the least slack, 0.902 of the bound).
3. The brief states 20 F_∞ × 49 C; the grid is 28 × 35 = 980.
4. A directory listing of `I180-rpi5` for the header of `eta_table.csv` showed file names of #180's own mutation controls
   (no file was read); my mutation names `E-sign`, `Gb-low`, `int-zeta` coincide with them in name only (README).

## 6. Proposed text (not applied)

**`conical_params.md`.**

(a) Lines 8–9, replace "it has not been done (§10)" with "it was done for Proposition 6 and Theorem D by #416
(`conical_params_review.md`): the five bounds re-derived by hand and equal to §2's, Theorem D's conditions reimplemented in
exact rationals and equal to the certificate's at every η_R of the table; the interval code of `E_bound` and #168's
constants are not covered".

(b) §6, line 232 and the table heading in the script's output: replace "is the first integer η₀ at which the five conditions
of Theorem D hold" with "is an integer at which the five conditions of Theorem D hold, and the first one except at the 27
pairs (F_∞ = 1.5, C ∈ [−300, 100]: 57; F_∞ = 3, C ∈ [−1000, 1000]: 100) where the box condition holds one integer below
the search's start".

(c) §6(a): replace "(F_∞ = 3: 101 against 100)" with "(F_∞ = 3: 101 against 100, because the search starts at
`isqrt(1000(1 + f²)) + 1`; the first integer is 100. At F_∞ = 1.5 the first integer is 57 and the table has 58)".

(d) §10, "Error bars", first sentence: replace "η_R is the first integer at which an exact-rational certificate holds" with
"η_R is an integer at which an exact-rational certificate holds (the first, except at 27 pairs, §6)".

(e) `conical_params.py`, `eta_R`: start at `n0 = max(3, math.isqrt(int(1000 * (1 + f * f))))`, or relabel the function and its
docstring. The first of these gives 57 and 100 at the 27 pairs; it makes the table a linear-scan-equal table if the
conditions are monotone in η₀, which the bisection assumes and `scan_equiv` checks on 45 integers above each η_R.

(f) §10, "What the proof assumes", item 6: append "Reviewed by #416: the five integrals re-derived by hand, K_E = 1
re-derived by hand with a margin of 1.7; the table is blind to R_i, R_iv, R_v (§3.4 of the review)".

**`conical_attraction.md`.** Lines 8–9, 29 and 33: replace "independent review pending (#416)" with "independent review of
Theorem D and Proposition 6 done (#416; second implementation in exact rationals agrees with the certificate at all 980
tabulated η_R; η_R is one higher than the first integer at 27 pairs)". Line 346: unchanged; it concerns #168's constants
M4, M5, M6, M13–M15, which #416 does not cover.

## 7. Reproduction

From `notes/warp`: `./conical_params_review_run.sh main` and `./conical_params_review_run.sh R` (two chains; set the paths at
the top of the file), then `conical_params_review_xcheck.py --mine=…/logs/eta_review.csv --ref=…/I180-rpi5/logs/eta_table.csv`
and `conical_params_review_rbreaks.py …/logs …/eta_table.csv R-half-i … R-drop-v`. Mutations: `conical_params_review.py
--mutate=NAME` for the 27 names of `DECLARED`; `--controls` runs all.

