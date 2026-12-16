# #105: the shape of V̂ on (0, r_*] for every l

Notation and every fact used are those of [RESULTS.md](RESULTS.md): ρ = c·r, ε = 1/c, X = cχ(ρ/c) = Σ aₙ(ε)ρⁿ (§4.1),
N = X − (ρ−6)X′, N_Z = (1+2ε)ρ³/8 − 3ρ²/4 + 9ρ/2 − 9, the Zerilli potential V = 8c⁴(2+ερ)N_Z/(ρ⁴(ρ−6)²) (§4.2),
d/dx = c²(2+ερ)/ρ · d/dρ, g = ψ₀,ₓ/ψ₀ and h = √(V/2) where V > 0.

Scripts (each writes `X_output.txt`, runs from this directory as `python3 -u X.py > X_output.txt`, exits non-zero on a
failed check):

| script | what it checks |
|---|---|
| `shape105_proof.py` | the inputs of Theorem 4: W1–W5 (the barrier quantity of V), R1–R2 (V̂ at r_s), A1–A4 and B0–B2 (V̂ > 0 on (0, 5]), T1 (a floating-point control), P1–P3 (planted toy). 7 s. |
| `shape105_sturm.py` | exact zero counts of V̂ for l = 2..100 (Descartes' rule and exact sign evaluations), sympy's own root isolation for l = 2..100, Sturm sequences for l = 2..20, exact brackets of c·r_low. 6 min on the Mac. |
| `shape105_limit.py` | ρ_low from the l → ∞ problem (closed form and series), a certified bracket, planted cases, the rate theorem for l ≥ 562, the next coefficient. 45 s. |
| `shape105_mutations.py` | runs each script unmutated (exit 0) and once per `--mutate=...` (exit 1), and prints which checks fired. |

## Theorem 4

**Theorem 4.** For every l ≥ 2:
- V̂ > 0 on (0, r_s], and V̂(r_s) = c³(c+4)/216.
- V̂ has exactly one zero r_low in (r_s, r_*). It is simple, V̂ > 0 on (0, r_low) and V̂ < 0 on (r_low, r_*].

With Theorem 3, V̂ has exactly two zeros on (0, ∞), r_s < r_low < r_* < r_neg, both simple, and {V̂ < 0} = (r_low, r_neg).
So V̂ has exactly two sign changes on (0, ∞) for every l ≥ 2.

## Proof

Facts used from RESULTS.md: (Z) ψ₀,ₓₓ = Vψ₀ (Lemma A(ii) and §4.2), χ > 0 (Lemma A(iii)), L1 (χ′/χ(r_s) =
−1/(r_s(r_s+2)), χ″(r_s) = 0), T1 (N > 0 on [0, r_s]), the signs of κ_c (§3), the coefficient formula of §4.1 with
aₙ ≥ 0 for n ≥ 4, the identity V̂ = 2c⁴(2+ερ)Ψ/(ρ⁴(ρ−6)²X²) with Ψ = ρ²(2+ερ)N² − 4N_Z X² (§4.2, `vhat_structure.py`
Psi3, generic X), P1 (V > 0 beyond r_s) and Theorem 3.

On (0, r_s) and on (r_s, ∞), ψ₀ = χ/(cr−6) is smooth and has no zero, so (Z) gives the Riccati equation g′ = V − g²
there, and V̂ = g² − g′ = 2g² − V. Since g = −κ_c, §3 gives g > 0 on (0, r_s), g < 0 on (r_s, r_*) and g(r_*) = 0.

**The barrier quantity.** Let W = 2V³ − V_x². It depends on V only:
W = 2c¹²(2+ερ)²P_W(ρ, ε)/(ρ¹²(ρ−6)⁴) with P_W a polynomial (W1), and P_W(5+s, ε) has 35 coefficients in (s, ε), all
positive (W2). So **W > 0 on [5, 6) and on (6, ∞), for every ε ≥ 0**. Near ρ = 6, 2V³ and V_x² both grow like
(ρ−6)⁻⁶, but their (ρ−6)⁻⁶ and (ρ−6)⁻⁵ parts cancel, so W has only a (ρ−6)⁻⁴ pole, with coefficient ∝ P_W(6, ε) > 0.

**Lemma (barrier).** Let J be an interval on which V > 0 and W > 0, and h = √(V/2).
- (up) If g > 0 on J, every zero of g − h in J is a strict upward crossing.
- (down) If g < 0 on J, every zero of −g − h in J is a strict downward crossing.

*Proof.* At a zero of g − h, g′ = V − g² = 2h² − h² = h², and h′ = V_x/(4h). W > 0 means 16h⁶ = 2V³ > V_x², so
4h³ > |V_x|. Hence (g − h)′ = (4h³ − V_x)/(4h) > 0. At a zero of −g − h, g² = h² again, so g′ = h² and
(−g − h)′ = −(4h³ + V_x)/(4h) < 0. ∎

In words: W > 0 says |(1/h)_x| < 1, so h cannot fall or rise faster than the Riccati flow moves g across it.
This is the barrier step (B) of Theorem 3, used on the other side of r_*. There V_x < 0 (P2) is enough for the
upward crossing. Here the sign of V_x does not help (V increases on (0, r_s)), and W > 0 is what replaces it.

**Step 1: ρ ∈ (0, 2].** N_Z′ = 3(1+2ε)ρ²/8 − 3ρ/2 + 9/2 has discriminant −(9/4)(2+6ε) < 0 (W4), so N_Z increases, and
N_Z(2) = 2ε − 2 < 0 (W5). So V < 0 on ρ ∈ (0, 2] and V̂ = 2g² − V > 0 there (g ≠ 0).

**Step 2: ρ ∈ [2, 5].** If N_Z ≤ 0, Ψ ≥ ρ²(2+ερ)N² > 0 by T1. If N_Z > 0, put A = ρ√(2+ερ), B = 2√N_Z, so
Ψ = (AN − BX)(AN + BX) and AN + BX > 0. Write wₙ = aₙρⁿ and kₙ = 1 + n(6/ρ − 1). Then the n-th term of N is wₙkₙ
(A2), so

  AN − BX = Σₙ wₙ (A kₙ − B).

kₙ increases in n on ρ < 6 (A2), so A kₙ − B ≥ A k₁ − B = 6√(2+ερ) − 2√N_Z, and
(A k₁)² − B² = 4(6−ρ)[(36+ρ²)/8 + ερ(6+ρ)/4] > 0 (A3). Every wₙ with n ≥ 4 is ≥ 0 (§4.1: for n ≤ l+2 every factor of
aₙ is positive, and aₙ = 0 for n ≥ l+3). Dropping the terms n ≥ 6 therefore gives AN − BX ≥ A N₅ − B X₅, with the
partial sums X₅ = Σ_{n≤5} aₙ(ε)ρⁿ and N₅ = X₅ − (ρ−6)X₅′ (A4). Here, with a₂ = 0 (A1),

  X₅ = (3/2)ρ − (1+2ε)ρ³/32 + ε(1+2ε)ρ⁴/96 + (1+2ε)(1−4ε)(1+6ε)ρ⁵/6144,

the same polynomial in (ρ, ε) for every l (A1 checks it against `rescaled.a_dict` for l = 2..40). On the box
[2, 5] × [0, 1/4], which contains every l ≥ 2 (ε ≤ 1/4), the Bernstein coefficients of N₅ are all positive (smallest
3.767) and those of Ψ₅ = ρ²(2+ερ)N₅² − 4N_Z X₅² are all positive (degree (13, 7), smallest 11.19, at the corner
ρ = 5, ε = 0) (B1, B2). A polynomial on a box is a convex combination of its Bernstein coefficients (the Bernstein basis
is non-negative and sums to 1), so N₅ > 0 and Ψ₅ > 0 on the box. Then A N₅ > B X₅ (trivial if X₅ ≤ 0, by squaring
otherwise), so AN − BX > 0, Ψ > 0 and V̂ > 0 on [2, 5].

**Step 3: ρ ∈ [5, 6).** N_Z(5+s, ε) has positive coefficients (W3), so V > 0 there; g > 0, so sign V̂ = sign(g − h).
g − h > 0 at ρ = 5 by Step 2. If g − h had a zero in (5, 6), at the first one it would cross downward or touch, which
the barrier lemma (up) excludes. So V̂ > 0 on [5, 6).

**Step 4: r_s.** V̂ is analytic at r_s (L1). For any X analytic at 6 with L1's X′(6)/X(6) = −1/(12(1+3ε)) and
X″(6) = 0, lim_{ρ→6} V̂ = c⁴(1+4ε)/216 = c³(c+4)/216, whatever X‴(6) and the higher derivatives are (R1, symbolic in ε
with X(6), X‴(6), X⁗(6), X⁽⁵⁾(6) free). The exact V̂ from `chi_poly` gives the same value for l = 2..12 (R2). So
V̂(r_s) > 0. (In the Laurent expansion V = 2/y² + b₀ + b₁y + … in y = x − x_s, the y⁻¹ term is absent and V̂(r_s) = 3b₀;
the free Frobenius coefficient of ψ₀ enters V̂ only at order y.)

**Step 5: (r_s, r_*).** V > 0 (P1) and g < 0, so V̂ = 2(−g − h)(h − g) with h − g > 0, and sign V̂ = sign(−g − h).
−g − h > 0 just right of r_s (Step 4 and continuity) and −g − h = −h < 0 at r_*. By the barrier lemma (down), every zero
of −g − h in (r_s, r_*) is a strict downward crossing, so there is at most one, and by the intermediate value theorem
exactly one, r_low. At r_low, V̂′ = 2(−g − h)′(h − g) ≠ 0, so the zero is simple.

**Step 6.** Theorem 3 gives V̂ < 0 on [r_*, r_neg), one simple zero r_neg and V̂ > 0 beyond. ∎

**Status.** *Proved* (by hand), with the polynomial positivity (W2, W3, B1, B2) and the identities (W1, W4, R1, A1–A4)
*checked symbolically*: exact rational arithmetic in sympy 1.14.0 and `fractions`, in `shape105_proof.py`. The Bernstein
coefficients of B1 and B2 are exact rationals (no floating point); B0 checks the routine on a positive polynomial and on
one with an interior negative value. This is the same reading as Theorem 3.

**What the code proves**, apart from the hand steps: the identities W1, W4, R1, A1–A4 (symbolic in ε, and in X(6),
X‴(6), … for R1); the coefficient positivity W2, W3; the Bernstein positivity B1, B2 on [2,5] × [0, 1/4]; R2 for
l = 2..12. **Assumed facts:** the RESULTS.md facts listed at the top of the proof, and elementary analysis (intermediate
value theorem, the Bernstein convex-hull property).

**Controls.** T1: with the exact X_l (l = 2..30, 50, 100, 300) at 31 points of [2, 5], A N − B X ≥ A N₅ − B X₅ > 0 in
50-digit floating point (smallest A N₅ − B X₅ = 0.2109, at ρ = 5). Planted toy for the barrier lemma (P1–P3):
V = 2/y² + 1 has W = 2(y⁴ + 6y² + 12)/y⁴ > 0; ψ_A = e^{−y}(1 + 1/y) has V̂ = 1 + 2/(1+y)² (no zero; V̂(0) = 3 = 3b₀), and
ψ_B = e^{y}(1 − 1/y) + 3e^{−y}(1 + 1/y) has a minimum at y_* = 1.09583 and exactly one sign change of V̂ on (0, y_*),
from + to −, as the lemma predicts.

**Mutations** (`shape105_mutations_output.txt`): `rho1` (cut at 4.7 instead of 5: W2 fires, P_W(4.7, 0) < 0), `vs`
(target c³(c+3)/216: R1, R2 fire), `nf` (partial sums to n = 4: B2 and T1 fire), `bern` (the routine's negative control
made positive: B0 fires), `toy` (2/y² → 1.8/y²: P1 fires).

## Exact counts, l = 2..100

`shape105_sturm.py` builds T = S/(ρ(ρ−6)) exactly from `rescaled.a_dict` (S of §4.3 has the sign of (ρ−6)V̂, and
S(0) = S(6) = 0, so T has the sign of V̂ on ρ > 0). For every l = 2..100:
- D1: Descartes' rule on (1+y)^d T(6/(1+y)) (the image of (0, 6)) gives 0 sign changes, and T(6) > 0: no zero of V̂ on
  (0, r_s].
- D2, D3: Descartes' rule on T(6+t) gives 2 sign changes, T < 0 at both ends of a certified bracket of c·r_*, and the
  leading coefficient is positive: exactly one zero in (r_s, r_*) and one beyond.
- D4: c·r_low bracketed to 2⁻⁴⁴ by exact bisection; it decreases strictly with l on 2..100.
- I1: sympy's `Poly.intervals` (its own continued-fraction code) isolates exactly two positive roots for every l, the
  first meeting the D4 bracket.
- S1: sympy's Sturm sequences (`count_roots`) give the same counts for l = 2..20. Beyond l = 20 they are slow in sympy
  (108 s for one count at l = 30, degree 63; degree 203 at l = 100), so l = 21..100 rest on D1–D3 and I1, which are
  exact but are not Sturm sequences.
- Control C1: a planted quartic with real roots 1, 7, 8, −1 gives Descartes counts 1 and 2; C2: a root at 4.5 with
  x² + 1 gives an odd count ≥ 1. Mutations `coef` (a₅ perturbed: S(6) ≠ 0, D1–D3 fire), `sign`, `planted` fire.

| l | c·r_low | l²·r_low |
|---|---|---|
| 2 | 6.1799768697 | 6.1799768697 |
| 3 | 6.1792215121 | 5.5612993609 |
| 4 | 6.1760793602 | 5.4898483202 |
| 5 | 6.1739796646 | 5.5124818434 |
| 10 | 6.1703425581 | 5.7132801464 |
| 20 | 6.1692195630 | 5.9035593905 |
| 50 | 6.1688773473 | 6.0526661571 |
| 100 | 6.1688265461 | 6.1089587504 |
| ∞ | 6.1688093673 | 6.1688093673 |

These agree with the roots of φ₀,ₓₓ printed in `large_l_limit_output.txt` for l = 2, 3, 5, 10, 20, 40, 80, to the
digits printed there. In the rows printed by `shape105_sturm.py` (every l ≤ 20, every tenth l to 100), l²·r_low is
smallest at l = 4 and increases after it.

## The limit

`shape105_limit.py`. The l → ∞ problem is S_∞ = 2[ρXN′ − N(X + 2ρX′)] with X = X_∞ = s[(s+3)I₀(2√s) − 4√s I₁(2√s)],
s = ρ/2 (§4.1); V~ = φ_yy/φ of `large_l_limit.py` is 2S_∞/(ρ³X³).
- L1: the root in (6.1, 6.25) is ρ_low = 6.168809367332142525274406757 from the Bessel closed form and from the ε = 0
  series (140 terms), equal to 10⁻³⁰.
- L2: certified bracket (exact rationals, 90 terms plus the tail enclosure of `rescaled.py`, l = None) of width
  5.6·10⁻³⁰ containing it. So **ρ_low = 6.168809367332…** to 12 digits, *certified*.
- Planted cases through the same root code `root_S`: X = e^{ρ/2} at ε = 0 has S/(2X²) = ρ²/4 − 2ρ − 4 (P0, symbolic in
  β for X = e^{βρ}), root 4 + 4√2, found to 10⁻⁴⁰ (P1); the exact polynomials X_l for l = 10, 50, 100 land inside
  certified brackets of the same root (P2).

**Theorem 4L (rate).** For every integer l ≥ 562, |c·r_low − ρ_low| ≤ 12241/c. Hence c·r_low → ρ_low, i.e.
**r_low ≈ 6.16881/((l+2)(l−1))** as a limit.

*Proof.* As Theorem L (RESULTS.md §4.4). |aₙ − αₙ| ≤ εβₙ for l ≥ 10 (§4.4's hand-proved bound; B1 re-checks it against
the exact aₙ for l = 10..120). So |X_l^{(j)} − X_∞^{(j)}| ≤ εD_j on ρ ≤ 6.21, with D = (58.99, 42.89, 26.59) for
j = 0, 1, 2. (S_l − S_∞)/ε is an explicit polynomial Q in (X, X′, X″, the differences, ε, ρ) (Q1: exact at 20 random
rational points), and interval arithmetic over 40 pieces of the window [6.13, 6.21] gives |Q| ≤ η = 39910 and
S_∞′ ≤ −μ = −3.2605 there (M1; S_∞′(ρ_low) = −8.4775 in floating point). If ηε/μ < δ = 0.0388 (the distance from the
bracket to the window's ends), S_l changes sign inside [ρ_low − ηε/μ, ρ_low + ηε/μ], since S_∞(ρ_low + τ) ≤ −μτ and
S_∞(ρ_low − τ) ≥ μτ for 0 < τ ≤ δ. That needs c > 315398, i.e. l ≥ 562, and η/μ = 12240.4 < 12241. The window lies in
(6, 8) and c·r_* > 8.48 (§4.3–4.5), so by Theorem 4 the root is c·r_low. ∎

Status: *certified*, with the same reading as Theorem L: it assumes §4.4's coefficient bound beyond l = 120 and
Theorem 4's uniqueness. M2 checks the bound against certified brackets at l = 500, 562, 563, 1124, 3000. The constant is
about 7·10⁴ times the true coefficient: (c·r_low − ρ_low)·c = 0.173559 at l = 10⁴, 10⁵, 10⁶ (L5, *numerical evidence*),
so c·r_low ≈ ρ_low + 0.1736/c. For l < 562 the brackets of D4 (l ≤ 100) and of M2 bound c·r_low directly; monotonicity
in l is exact for l ≤ 100 only. Mutations `planted`, `beta`, `window`, `eta` fire (P1, B1, M1, M2). The `eta`
mutation divides η by 10⁵: a smaller error would not be caught, since the bound is so loose.

## Proposed text for RESULTS.md (not applied)

**Script table**, add after `monotone_proof.py`:

| `shape105_proof.py` | #105: Theorem 4 (§4.6): the barrier quantity W of V, V̂(r_s), V̂ > 0 on (0, 5] (exact Bernstein coefficients), planted toy |
| `shape105_sturm.py` | #105: exact zero counts of V̂ for l = 2..100 (Descartes, sympy isolation; Sturm to l = 20), brackets of c·r_low |
| `shape105_limit.py` | #105: ρ_low = 6.168809367332… certified, planted cases, Theorem 4L (rate for l ≥ 562) |

**New §4.6** (the present §4.6 becomes §4.7):

> ### 4.6 Theorem 4: the shape of V̂ on (0, r_*]
>
> **Theorem 4.** For every l ≥ 2, V̂ > 0 on (0, r_s], V̂(r_s) = c³(c+4)/216, and V̂ has exactly one zero r_low in
> (r_s, r_*); it is simple, V̂ > 0 on (0, r_low) and V̂ < 0 on (r_low, r_*]. With Theorem 3, V̂ has exactly two zeros on
> (0, ∞), both simple, and {V̂ < 0} = (r_low, r_neg).
>
> *Proof* (details and checks in `shape105.md`). g′ = V − g² on (0, r_s) and (r_s, ∞), g > 0 on (0, r_s), g < 0 on
> (r_s, r_*) (§3).
> - (W) W = 2V³ − V_x² = 2c¹²(2+ερ)²P_W/(ρ¹²(ρ−6)⁴), and P_W(5+s, ε) has 35 positive coefficients, so W > 0 on [5, 6)
>   and (6, ∞) for every ε ≥ 0. With h = √(V/2): where V > 0 and W > 0, a zero of g − h (g > 0) crosses strictly upward
>   and a zero of −g − h (g < 0) strictly downward, since there g′ = h² and 4h³ > |V_x|.
> - (0, 2]: N_Z < 0, so V < 0 and V̂ = 2g² − V > 0.
> - [2, 5]: Ψ > 0. With A = ρ√(2+ερ), B = 2√N_Z, AN − BX = Σ aₙρⁿ(A kₙ − B), kₙ = 1 + n(6/ρ − 1). A kₙ − B ≥ A k₁ − B > 0
>   and aₙ ≥ 0 for n ≥ 4, so AN − BX ≥ A N₅ − B X₅ (sums to n = 5, the same polynomials in (ρ, ε) for every l), and
>   N₅ > 0, Ψ₅ = ρ²(2+ερ)N₅² − 4N_Z X₅² > 0 on [2, 5] × [0, 1/4] by their exact Bernstein coefficients.
> - [5, 6): V > 0, g − h > 0 at ρ = 5, and zeros of g − h cross upward, so V̂ > 0.
> - r_s: V̂(r_s) = c⁴(1+4ε)/216 for any X with L1's X′(6)/X(6) and X″(6) = 0 (symbolic, X‴(6) free; exact against
>   `chi_poly` for l = 2..12).
> - (r_s, r_*): sign V̂ = sign(−g − h), positive near r_s, −h < 0 at r_*, and every zero crosses downward: one zero,
>   simple. ∎
>
> Status: *proved* (by hand), with the polynomial positivity and the identities *checked symbolically*
> (`shape105_proof.py`; exact rationals, sympy 1.14.0). Controls: the tail step against the exact X_l in floating point
> (l = 2..30, 50, 100, 300); a planted toy V = 2/y² + 1. Exact counts (`shape105_sturm.py`) agree for l = 2..100: no zero
> on (0, r_s], one in (r_s, r_*), one beyond (Descartes' rule and exact signs; sympy's isolation for every l; Sturm
> sequences for l = 2..20). c·r_low decreases strictly for l = 2..100: 6.179977 (l = 2), 6.170343 (10), 6.168827 (100).
>
> **Theorem 4L.** ρ_low = 6.168809367332…, the root in (6, ρ_*) of S_∞ (certified bracket of width 6·10⁻³⁰), and for
> every l ≥ 562, |c·r_low − ρ_low| ≤ 12241/c. Proof as Theorem L, on the window [6.13, 6.21] (`shape105_limit.py`).
> Status: *certified*, with Theorem L's reading. (c·r_low − ρ_low)·c = 0.173559 at l = 10⁴..10⁶ (*numerical evidence*).

**§4.7 (old §4.6), first bullet**, replace by:

> - The shape of V̂ on (0, r_*] is Theorem 4 (§4.6). It was previously exact for l = 2..16 only.

**§5**, add under *Symbolic in l*: "Theorem 4's identities and polynomial positivity (W, V̂(r_s), Bernstein positivity of
N₅ and Ψ₅ on [2, 5] × [0, 1/4])", and a bullet "**Exact zero counts of V̂ for l = 2..100** (`shape105_sturm_output.txt`):
none on (0, r_s], one in (r_s, r_*), one beyond."

**§6**, in *Proved in §4*, add:

> - *proved*: for every l ≥ 2, V̂ > 0 on (0, r_s] and V̂ has exactly one zero in (r_s, r_*), so exactly two sign changes
>   on (0, ∞) (Theorem 4).
> - *certified*: c·r_low → ρ_low = 6.168809367… (Theorem 4L, rate 12241/c for l ≥ 562).

and replace the *Not proven* bullet by:

> - **Not proven:** monotonicity of c·r_low in l beyond l = 100 (exact for l = 2..100), and the coefficient 0.1736 of
>   c·r_low ≈ ρ_low + 0.1736/c (*numerical evidence*). The certified parts had an independent review in #104 (§4.7);
>   Theorem 4 has not had one yet.

## Follow-ups

1. An independent review of Theorem 4 and Theorem 4L (AGENTS.md: computer-assisted proofs are reviewed before they are
   relied on), written from this note alone, with its own Bernstein or interval code.
2. A Lean formalization of the barrier lemma (it is short and self-contained).
3. If Sturm sequences proper are wanted for l = 21..100, a faster subresultant sequence than sympy's.
4. A tighter rate constant (η is dominated by §4.4's Weierstrass coefficient bound) and a Theorem-M-style proof of
   monotone c·r_low for l > 100.
