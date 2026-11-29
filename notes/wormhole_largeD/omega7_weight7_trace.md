# #415: the two weight-7 masters the extended ring determines, traced by hand

A language model (Claude Code, run for the author) wrote the script and this note and ran them; no person has reviewed
either yet.

Status: ⟨lt³θK₂⟩ and ⟨lt⁴P₁₂⟩ are determined by ⟨lt⁴D₃⟩ and ⟨lt⁴θC⟩ through three relations, written out below by hand
and *checked symbolically* against the solver of #378 (exact) and as *numerical evidence* against `masters_145.json`
(residuals ≤ 1.2·10⁻¹¹⁷) and against a direct 36-digit quadrature of the four definitions (residuals ≤ 7.7·10⁻³⁵). The
relations rest on one pointwise identity, G = θC + P₁₂ − D₃/2 = ζ(3)/8 on [0, π/2], which is *proved* by hand from the
derivative table and the endpoint values (assumed facts listed in section 2). A ten-row certificate of the old ring,
found by linear programming and verified exactly, is the one step not derived by hand (section 4). No sentence here
claims novelty: the rows are #316's and #378's, and I have not searched the literature for the identity.
Raw folder `negative-mass-raw/I415-mac` (README first: 22 check ids, 13 mutations with declared firing sets,
amendment A1). Script `omega7_weight7_trace.py`; every number quoted is in `omega7_weight7_trace_output.txt`.

## 1. Result

Write f₀ = ⟨lt³θK₂⟩, f₁ = ⟨lt⁴P₁₂⟩, f₂ = ⟨lt⁴D₃⟩, f₃ = ⟨lt⁴θC⟩ with ⟨F⟩ = ∫₀^{π/2} F dθ and lt = ln(2 cos θ). The
extended ring of #378 leaves f₂, f₃ free and gives

| | relation |
|---|---|
| (B) | f₁ = ½ f₂ − f₃ + 19π⁵ζ(3)/3840 |
| (C) | f₀ = ¼ f₁ + ½ f₃ + 3π⁵ζ(3)/640 + π³ζ(5)/8 − 9πζ(7)/2 |
| (A) = (C) with (B) in f₁ | f₀ = ⅛ f₂ + ¼ f₃ + 91π⁵ζ(3)/15360 + π³ζ(5)/8 − 9πζ(7)/2 |

(A) is the form in `order9_reduce_output.txt`; (B) and (C) are its two halves. Which generators and rows give them:

- **Generators:** θ, C = Cl₂(π − 2θ), D₃ = Cl₃(π − 2θ) + ¾ζ(3) and P₁₂ = Re S₁,₂(−e^{2iθ}) enter G. The extended ring adds
  Q₁₄ = Im S₁,₄(−e^{2iθ}) and Q₂₃ = Im S₂,₃(−e^{2iθ}); P₁₃ = Re S₁,₃(−e^{2iθ}) appears as Q₂₃′/2.
- **Rows:** the six integration-by-parts (IBP) rows ⟨F′⟩ = F(π/2) with F = (θC | P₁₂ | D₃) · (Q₁₄ | Q₂₃) (section 5).
  No mean-value row is new for these two masters. The old ring supplies the Beta moments and a ten-row certificate
  (4 mean-value rows, 6 IBP rows; section 4).

## 2. The identity and the facts it uses

Derivative table (θ-derivatives; the solver's `DER`, compared exactly by check D1):

    θ′ = 1,  C′ = 2 lt,  D₃′ = 2C,  G₄′ = 2D₃,  K₂′ = lt²,  P₁₂′ = −2 lt θ,
    P₁₃′ = (3 lt²θ − θ³)/3,  Q₁₄′ = (lt⁴ − 6 lt²θ² + θ⁴)/12 = Re f⁴ /12,  Q₂₃′ = 2 P₁₃,    f = lt + iθ.

Values at π/2 (`VAL`, check D3a): θ = π/2, C = 0, D₃ = 7ζ(3)/4, P₁₂ = ζ(3), Q₁₄ = Q₂₃ = 0.

**Identity.** G = θC + P₁₂ − ½D₃ is constant on [0, π/2]:

    G′ = C + θ·2lt + (−2ltθ) − ½·2C = 0.

At θ = π/2: G = 0 + ζ(3) − ½·7ζ(3)/4 = ζ(3)/8. At θ = 0: θC = 0, D₃(0) = Cl₃(π) + ¾ζ(3) = 0, P₁₂(0) = S₁,₂(−1) =
ζ(3)/8. Hence **G ≡ ζ(3)/8**, and for every integrable h

    ⟨hG⟩ = (ζ(3)/8) ⟨h⟩.                                                                         (I)

Facts assumed, not derived here: the derivative table (the solver's, equal to the typed one), Cl₂(0) = 0,
Cl₃(π) = −¾ζ(3), S₁,₂(−1) = ζ(3)/8. Check D3b verifies the two endpoints from the typed values and D4 verifies G − ζ(3)/8
at θ = 0.3, 0.7, 1.1, 1.4 from the definitions (Clausen functions in mpmath; S₁,₂ by its Nielsen form, itself compared
with its integral definition) to 2.2·10⁻¹²¹ at 120 digits. Neither ring has (I) as a row. Both reach it only through
integrals ⟨hG⟩ for particular h.

## 3. Relation (B)

Take h = lt⁴ in (I). The left side is f₃ + f₁ − ½f₂ (G = θC + P₁₂ − ½D₃, each times lt⁴). The Beta moment is
⟨lt⁴⟩ = 19π⁵/480 (check B1 against the solver's table, B2 by `mp.quad`). So

    f₃ + f₁ − ½ f₂ = (ζ(3)/8)(19π⁵/480) = 19π⁵ζ(3)/3840,

which is (B).

## 4. Relations (C) and (A)

Take h = lt²θ² in (I): ⟨lt²θ²G⟩ = (ζ(3)/8)(11π⁵/1440) = 11π⁵ζ(3)/11520. The old ring (no new generators) expresses the
left side through f₀, f₁, f₃:

    ⟨lt²θ²G⟩ = c_E − ⅔ f₀ + ⅙ f₁ + ⅓ f₃,   c_E = −3πζ(7) + π³ζ(5)/12 + 47π⁵ζ(3)/11520.             (II)

(II) is the sum of ten rows of the old ring with the multipliers λ (rows in the output as `TRACE row`; Re H = 0 is the
mean-value row of a holomorphic monomial H of f = lt + iθ, L₂, L₄, S₁₂, and ⟨F′⟩ = F(π/2) the IBP row):

| row | λ |
|---|---|
| mean value, Re(f⁴ S₁₂) | −1/6 |
| mean value, Re(f³ L₄) | 1/6 |
| mean value, Re(L₄ S₁₂) | 1/2 |
| mean value, Re(f⁵ L₂) | −1/15 |
| IBP, F = θ G₄ K₂ | 1/2 |
| IBP, F = θ² D₃ K₂ | −1/2 |
| IBP, F = θ³ C K₂ | 1/3 |
| IBP, F = θ⁴ G₄ | −1/12 |
| IBP, F = θ⁵ P₁₂ | 1/15 |
| IBP, F = θ⁵ D₃ | 1/30 |

Check R2 verifies exactly that Σ λᵢ(⟨Lᵢ⟩ − rᵢ) = ⟨lt²θ²G⟩ + ⅔f₀ − ⅙f₁ − ⅓f₃ − c_E once the masters the old ring
knows (Beta family and weight ≤ 6) are replaced by the solver's values. **This certificate was not derived by hand.** I
found it by linear programming (minimal L1 support over the solver's old-ring weight-7 rows) and solved exactly on the
support. Check R1 compares the ten typed rows with the solver's, R6a compares them with `masters_145.json` (largest
residual 1.2·10⁻¹¹⁷), and R2 is exact.

Solving ⟨lt²θ²G⟩ = 11π⁵ζ(3)/11520 with (II) for f₀:

    ⅔ f₀ = c_E − 11π⁵ζ(3)/11520 + ⅙ f₁ + ⅓ f₃
    f₀ = ¼ f₁ + ½ f₃ + (3/2)(c_E − 11π⁵ζ(3)/11520),   (3/2)(47 − 11)/11520 = 3/640,

which is (C). Substituting (B) into (C): ¼f₁ = ⅛f₂ − ¼f₃ + 19π⁵ζ(3)/15360, so f₀ = ⅛f₂ + ¼f₃ + (19 + 72)π⁵ζ(3)/15360 + π³ζ(5)/8
− 9πζ(7)/2, and 3/640 = 72/15360, 19 + 72 = 91, which is (A). Check R3 does this algebra in sympy from the typed G identity, the typed
Beta moments and the typed certificate, and gets (A), (B), (C) with difference 0.

## 5. The extended ring's route

The extended ring has no row (I). It gets the two instances of (I) it needs from its two new primitives, by integration
by parts. The six IBP rows are F = (θC | P₁₂ | D₃) · Q for Q = Q₁₄ and Q = Q₂₃. All of them have F(π/2) = 0 (Q(π/2) = 0)
and F(0) = 0 (F is odd in θ: Q is odd, and θC, P₁₂, D₃ are even), so each row reads ⟨F′⟩ = 0. With weights (1, 1, −½) the three rows of one family sum to

    ⟨(Q·G)′⟩ = ⟨Q′G + Q G′⟩ = ⟨Q′ G⟩ = 0     (G′ = 0),

since θC + P₁₂ − ½D₃ = G (check N2, exact). Two relations follow:

    N₁:  Q = Q₁₄:  ⟨(lt⁴ − 6lt²θ² + θ⁴) G⟩ = 0,
    N₂:  Q = Q₂₃:  ⟨P₁₃ G⟩ = 0.

With the old ring's values for the left sides (output lines `TRACE N1`, `TRACE N2`):

    N₁ = 4f₀ − ½f₂ − f₃ − 91π⁵ζ(3)/3840 − π³ζ(5)/2 + 18πζ(7) = 0   gives (A) (f₁ drops out),
    N₂ = ⅔f₀ − ⅙f₁ − ⅓f₃ − π⁵ζ(3)/320 − π³ζ(5)/12 + 3πζ(7) = 0    gives (C).

Check N3 solves them with the old ring's values and compares with (A), (C): difference 0. N₁ is (I) at h = Re f⁴, and
N₂ is (I) at h = P₁₃. Both right sides vanish: ⟨Re f⁴⟩ = (19/480 − 11/240 + 1/160)π⁵ = 0 from the Beta moments, and
⟨P₁₃⟩ = 0 is a mean-value row (S₁,₃(−z) is holomorphic and vanishes at z = 0). Eliminating f₀ between (A) and (C) gives
(B). Check N5: the typed (A) and (B) are independent, so with them the old ring's four free masters f₀…f₃ reduce to
the two free in the extended ring (f₂, f₃). Check R4 compares (A), (B) with the solver's `S.known` for the two masters:
equal.

## 6. Checks

22 checks, all PASS in the run of record (`run_02`, rc 0). Bars as declared in the raw README.

| id | what | result |
|---|---|---|
| D1, D3a, H1, B1 | typed derivatives, π/2 values, holomorphic blocks, Beta moments = solver | exact |
| D2, D3b, D4 | G′ = 0; G(0) = G(π/2) = ζ(3)/8; G − ζ(3)/8 from the definitions | exact; 2.2·10⁻¹²¹ |
| B2 | Beta moments by `mp.quad`, 120 digits | 5.0·10⁻¹¹⁶ |
| R1, R2, R3 | ten typed rows = solver; certificate; hand algebra gives (A), (B), (C) | exact |
| R4 | extended ring's `S.known` for f₀, f₁ = (A), (B) | exact |
| R5 | #377's four closed forms make (A), (B), (C) identities | exact |
| R6a, R6b | ten rows; (A), (B), (C) and ⟨lt²θ²G⟩ against `masters_145.json` | 1.2·10⁻¹¹⁷; 1.4·10⁻¹¹⁹ |
| R7 | (A), (B), (C) by direct 36-digit quadrature of the definitions, no solver, no JSON | 7.7·10⁻³⁵ |
| N1, N2, N3, N5 | six rows = solver; rows sum to Q′G; N₁, N₂ give (A), (C); rank 2 | exact |
| N4, N6 | N₁, N₂ and the six rows against `masters_145.json` | 5.5·10⁻¹²⁰; 1.4·10⁻¹¹⁸ |

What the error bars are. The exact checks have none. R6 and N4/N6 residuals are bounds on the roundoff of the stored
quadrature: the two stored grids (`masters_145.json`, `masters_150.json`) agree to about 10⁻¹¹⁸ on the masters used
there, and the bar is 10⁻¹⁰⁰. R7 is a separate 36-digit quadrature (nested for K₂, Clausen functions for C, D₃, the
Nielsen form for P₁₂); its bar 10⁻²⁸ bounds that quadrature's error, and the observed residual 7.7·10⁻³⁵ is its roundoff.

#377's closed forms (`omega6_masters.md`) used in R5:

    ⟨lt⁴D₃⟩ = π(−43π⁴ζ(3) + 48π²ζ(5) + 7560ζ(7))/384,    ⟨lt⁴θC⟩ = π(−43π⁴ζ(3) − 20π²ζ(5) + 5400ζ(7))/320,
    ⟨lt³θK₂⟩ = π(−16π⁴ζ(3) + 48π²ζ(5) + 837ζ(7))/384,    ⟨lt⁴P₁₂⟩ = π(8π⁴ζ(3) + 12π²ζ(5) − 675ζ(7))/96.

(A), (B), (C) are identities in these (residuals 0). (A) and (B) give back #377's last two from its first two.

## 7. Mutations

Each changes one typed coefficient; its firing set was computed in development and declared first.

| mutation | change | fires (all as declared) |
|---|---|---|
| `der_C` | C′ = 3 lt | D1, D2, R1, R2, R6a, N1, N2, N6 |
| `G_coef` | ⅓D₃ in G | D2, D3b, D4, R2, R6b, N2, N3, N4 |
| `end_P12_0` | P₁₂(0) = ζ(3)/4 | D3b |
| `beta_lt4` | ⟨lt⁴⟩ = 17π⁵/480 | B1, B2, R3 |
| `beta_lt2th2` | ⟨lt²θ²⟩ = 13π⁵/1440 | B1, B2, R3, R6b |
| `row_scale` | θ⁵D₃ row doubled | R1, R2, R6a |
| `lam` | λ = 1/16 for θ⁵P₁₂ | R2 |
| `cE` | 46 for 47 in c_E | R2, R3 |
| `holo_L4` | π²θ²/5 for π²θ²/6 in L₄ | H1, R1, R2, R6a |
| `target_const` | 90 for 91 in (A) | R3, R4, R5, R6b, N3, R7 |
| `closed377` | 838 for 837 in #377's f₀ | R5 |
| `N1_coef` | −⅓ for −½ in the Q₁₄ combination | N2 |
| `der_Q23` | Q₂₃′ = 3 P₁₃ | D1, N1, N6 |

The base fires nothing. Two blind spots, as declared: `lam` and `cE` are seen only by the exact checks R2 and R3 (the
multipliers enter nowhere else); the numerics R6b sees (A), (B), (C) but not c_E separately.

## 8. What this does and does not show

- It traces the two relations by hand to one identity (I) and the Beta moments, plus one machine-found certificate (II).
  The six Q-rows are shown to be (I) integrated against Q′ (section 5), so they are why the extended ring determines
  the two masters and the old ring does not.
- The generator definitions, the derivative table and the endpoint values are the solver's; the typed copies agree
  with it (D1, D3a, H1) and with the definitions at 120 digits (D4), but a wrong definition shared by the solver and
  the script (for instance of Q₁₄) would be caught only by R6a, N6 and R7, which go back to quadrature of the
  definitions. R7 does so for A, B, C directly.
- The ten-row certificate is verified, not derived. A hand derivation of (II) from fewer rows is not attempted.
- The relation to #413 (independent review of #378): R7 and #377's closed forms (R5) share no code with the solver; the
  rest of the checks do share the relation tables. This is not that review.
