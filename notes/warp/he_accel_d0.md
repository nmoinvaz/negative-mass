# The Hawking–Ellis type on D = 0 of the accelerating bubble

December 2026, issue [#156](https://github.com/nmoinvaz/negative-mass/issues/156). Script [`he_accel_d0.py`](he_accel_d0.py),
its stdout [`he_accel_d0_output.txt`](he_accel_d0_output.txt). It extends [he_surface.md](he_surface.md) (#72) and
[he_type3.md](he_type3.md) (#102) to the block of [he_accel.md](he_accel.md) (#73). Nothing here claims novelty.

Status words are those of AGENTS.md.

## Design (written 2026-12-23, before any run of record)

### Variables

The block of he_accel.md, shifted by −R_00, is the symmetric matrix and its mixed form

    Σ(λ) = Rs − λη,   Rs = [[0, j₁, j_ρ], [j₁, −q, h], [j_ρ, h, p]],   M′ = ηRs,   η = diag(−1, 1, 1),

with (v, α, u, f, a = f′, b = f″, r, c, s) entering through

    j₁ = v[a(1 + c²) + r b s²]/(2r),   j_ρ = v c s (a − r b)/(2r),   q = v² s² a²,
    p = q/2 + T_x − A,   h = B − T_ρ/2,   T_x = −α c a + w (s² a/r + c² b),   T_ρ = −α s a + w c s (b − a/r),

where w = v u and A, B are he_accel.md's. Only T_x and T_ρ carry α and u, and they carry them through the pair (α, w).
(p, h) are affine in (α, w). So the five symbols (j₁, j_ρ, q, h, p) are the same for the planted blocks and the bubble, and
the same functions classify both.

Scope of the classification: s ≠ 0 (off the axis), v ≠ 0 (off the rest slice), r > 0. The set J = (j₁, j_ρ) = 0 is
treated separately. The equator c = 0 is inside the scope unless a statement says otherwise.

### The route

The rank test of the classification lemma of he_type.md, applied symbolically to Σ(λ):

1. **Type I on D = 0 is rank 1.** At D = 0 a real root λ repeats. The point is Type I iff rank Σ(λ) = 3 − m (m the
   algebraic multiplicity), so (rank 1, m = 2), or Σ(λ) = 0 (M′ scalar). Rank 1 with m = 3 is Type II.
2. **Rank ≤ 1 at λ ≠ 0.** All six 2×2 minors vanish iff the three that contain Σ₀₀ = λ do (the other three are λ⁻¹ times
   combinations of those, with explicit cofactors, checked symbolically):

       g₁ = λ² + qλ + j₁²,   g₂ = λ² − pλ + j_ρ²,   g₃ = λh − j₁ j_ρ .

   λ = 0 forces j = 0, which off the axis with v ≠ 0 is (a, b) = (0, 0), or c = 0 with (r a)′ = 0 (the equatorial circle,
   where M′ is block diagonal and symmetric, so Type I, D = 0 or not).
3. **Eliminate λ.** In block form Σ = λ⁻¹ (λ, j)(λ, j)ᵀ means S_p − λI = j jᵀ/λ, with S_p = [[−q, h], [h, p]]. So the
   conditions are (K1) j is an eigenvector of S_p, and (K2) the eigenvalue λ = e_⊥ on j⊥ and e_j on j satisfy
   e_⊥ (e_j − e_⊥) = |j|². In the five symbols,

       K1 = (p + q) j₁ j_ρ + h (j₁² − j_ρ²),
       K2 = e_⊥ (e_j − e_⊥) − |j|²,   e_j = jᵀS_p j/|j|²,   e_⊥ = j⊥ᵀS_p j⊥/|j|²,   j⊥ = (−j_ρ, j₁).

   The roots are M′'s λ (double) and μ = |j|²/λ. The point is Type I iff K1 = K2 = 0 and λ² ≠ |j|² (μ ≠ λ), the
   analogue of T3. K1 is linear in (p, h), hence in (α, w).
4. **λ is static.** g₁ = 0 gives λ as a root of λ² + qλ + j₁² = 0, which does not involve α or u. Then p = λ + j_ρ²/λ and
   h = j₁ j_ρ/λ, and the 2×2 linear system for (T_x, T_ρ) has determinant a² s/r ≠ 0, so (α, w) are determined, rationally
   in λ. So for fixed (v, point) with q² ≥ 4j₁² and a ≠ 0 there are at most two motions (α, u) whose Type I point on D = 0 is
   this one. This is the expected closed form, and it is also stated as polynomial conditions (K1 = K2 = 0) in
   (v, α, u, f, a, b, r, c).
5. **The reduction.** At α = 0, u = v the script checks, by exact factorization, that K1 = T × (units) with T = b + a/r, that
   K2 on T = 0 is a unit times P₂ = v²(ra + F)(ra + c²F) + c² (f = 1 − F), and that λ² ≠ |j|² is T3 on T1 ∩ T2. So {K1 = K2 = 0,
   λ² ≠ |j|²} is T1–T3 for c ≠ 0, s ≠ 0, v ≠ 0, (a, b) ≠ (0, 0).
6. **Type III.** E1 = c₂² − 3c₁ and E2 = 27c₀ − c₂³ in the five symbols and then in the bubble's variables (term counts).
   A triple root has rank ≤ 1 iff K1 = K2 = 0 there (step 3), so the Type III set is {E1 = E2 = 0} minus {K1 = K2 = 0}.
   At α = 0, u = v the script checks that this is #102's E1 = E2 = 0, T ≠ 0, by the same factorization of K1.
7. **Second route.** A Gröbner basis (λ eliminated) of the six minors in Q[λ, j₁, j_ρ, q, h, p], saturated by j, against
   (g₁, g₂, g₃), to compare with step 2 by a route that shares only the minors. Peak memory of every sympy elimination is
   reported from `resource.getrusage` (each runs in its own process).

### Planted blocks (before real data)

Through `classify_shifted(j₁, j_ρ, q, h, p)`, the function the bubble's exact points also use: exact D from he_accel's
`D_shift`, the type from `ht.he_type_exact` on the 4×4 block, and the rank by minors in `Fraction`. Planted tensors are
the cases of he_type.py `planted_cases` and further tensors of types I (boosted λη + σww^T, D = 0, rank 1), II (null
eigenvector, rank 2, double root; triple root rank 1) and III (Jordan 3×3), each boosted and rotated, shifted to
Rs₀₀ = 0 and read as (j₁, j_ρ, q, h, p). Each must get its type, and its deformed copy (R_00 + 1/7, or one entry moved) must
leave D = 0 and change the type. Pass criteria are written here: type and rank equal the planted ones at every case; the
closed criterion (K1, K2, λ² ≠ |j|²; E1, E2) gives the same Type I and Type III labels as the exact classifier on every
planted case and every exact bubble point.

### Exact points of the bubble

Rational (v, a, r, c, s) with c, s Pythagorean, λ = −q/(1 + k²) and j₁ = ± q k/(1 + k²), which makes λ² + qλ + j₁² = 0,
then b from j₁ (rational), j_ρ from b, p and h from λ, (α, w) from the 2×2 system, u = w/v. All rational, with α ≠ 0 and
u ≠ v at most points. Families: Type I (k ≠ 1 ± ...), the points that fail only λ² ≠ |j|² (Type II, rank 1, triple), the
points with K1 = 0 and K2 ≠ 0 (Type II or IV, per D), and with K2 = 0 and K1 ≠ 0. Each point goes through the closed block
of he_accel.py (`closed_pieces`), `classify_shifted`, and the independent end-to-end check below.

**Independent end-to-end check.** One Type I witness and one near miss are built on a rational profile
f = (2 + r²)/(3 + r⁴) with explicit rational v_s(t), x_s(t) whose jets at t = 0 equal the witness's (v, α, u). The 4×4 Ricci
tensor at the point is sympy's (`ps.ricci_at_point`, exact rationals, route E of he_accel.py), which shares with the closed
block only the metric's definition. The type of the 4×4 tensor comes from `ht.he_type_exact`.

### Controls (each runs once; its target checks must fail, exit non-zero)

| `--mutate=` | change | target checks |
|---|---|---|
| `no-rank` | every D = 0 block is labelled Type II | `planted`, `exact_points` |
| `rank-skip-minor` | the rank test ignores the minor g₃ | `planted`, `exact_points` |
| `disc-sign` | D → −D in `classify_shifted` | `planted`, `exact_points` |
| `drho-sign` | the sign of the ΔT_ρ term in h flipped | `const_limit`, `exact_points`, `end_to_end` |
| `dtx-sign` | the sign of the ΔT_x term in p flipped | `const_limit`, `exact_points`, `end_to_end` |
| `K2-scale` | |j|² → 2|j|² in K2 | `elimination`, `const_limit`, `exact_points` |
| `drop-T3` | the condition λ² ≠ |j|² dropped | `exact_points`, `const_limit` |
| `drop-K1` | K1 dropped from the Type I description | `exact_points` |
| `typeIII-drop` | the K-exclusion dropped from the Type III description | `type3` |
| `tanh-off` | the witness's α moved by 10⁻³ | `tanh_witness` |

### What "decided" means at Le's and Rodal's parameters

Le: σ = 8, R_b = 1, wall mask f ∈ [0.1, 0.9]. Rodal: σ = 4, R_b = 5, `ht.wall_radii` of he_type.py. "D = 0 has Type I
points for some (v, α, u)" is decided *yes* by a construction: a wall point with s ≠ 0 has a < 0 (the tanh profile's f′ < 0
for r > 0, proved by hand), so the determinant a² s/r is nonzero, so any point with q² > 4 j₁², that is
|v| s² a² r > |a(1 + c²) + r b s²|, has Type I motions (α, u), unless λ² = |j|² there (a closed condition in v, off at
large |v| by the asymptotics of the roots). The script gives (i) the smallest speed v_min over the wall at which the
condition holds, (ii) witnesses at 50 digits with their (α, u) at the paper speeds where they exist, with the singular values
of Σ(λ) and the third root, and (iii) the range of (α, u) the points of the wall fill at fixed v. A *no* would need a proof
that q² ≤ 4 j₁² on the whole wall at every v, which fails at large v, so only *yes* is reachable. Status: **proved**
(construction by hand, identities checked symbolically) for the existence; the witnesses' numbers are **numerical evidence**
at 50 digits, and an interval statement would be **certified** only with the code named. No search over (v, α, u) is
needed, so no coverage claim is made for one.

### Files and limits

Writes only `he_accel_d0.{py,md}`, `he_accel_d0_output.txt` and the dated pointer under he_accel.md's Answer. The script
exits 1 if a check fails or a control does not fire. At most 4 processes, `nice -n 10`, OMP_NUM_THREADS=1.

## Answer

Notation of the design: a = f′, b = f″, F = 1 − f, w = v u, s ≥ 0, and (j₁, j_ρ, q, h, p) the five symbols of the shifted
block (he_accel.md's j₁, j_ρ, q with p = q/2 + T_x − A and h = B − T_ρ/2). |j|² = j₁² + j_ρ².

Take a point off the axis (s ≠ 0) with v ≠ 0 and D = 0.

- **|j| = 0.** This is (a, b) = (0, 0), or c = 0 with (r f′)′ = 0, the equatorial circle. M′ is block diagonal and symmetric,
  D = (pq + h²)²[(p + q)² + 4h²] ≥ 0, and the point is Type I for every (α, u) (**proved**; `equator`).
- **|j| ≠ 0.** Let

      K1 = (p + q) j₁ j_ρ + h (j₁² − j_ρ²),
      K2 = e_⊥ (e_j − e_⊥) − |j|²,   e_j = (p j_ρ² + 2h j₁ j_ρ − q j₁²)/|j|²,   e_⊥ = (p j₁² − 2h j₁ j_ρ − q j_ρ²)/|j|²,

  and λ = e_⊥. The point is

      Type I    iff  K1 = 0,  K2 = 0,  λ² ≠ |j|²
      Type III  iff  E1 = 0,  E2 = 0,  and not (K1 = 0 and K2 = 0)
      Type II   otherwise

  (**proved**, section 1; every identity **checked symbolically**; a Gröbner elimination of λ gives the same ideal by a second
  route). Here E1 = c₂² − 3c₁ and E2 = 27c₀ − c₂³ (equal to the shift-invariant 2c₂³ − 9c₂c₁ + 27c₀ on E1 = 0) for the cubic
  of M′, c₂ = q − p, c₁ = |j|² − pq − h², c₀ = 2j₁j_ρh − pj₁² + qj_ρ².

**The Type I conditions in the bubble's variables.** K1 is linear in (α, w) and K2 is quadratic. With s² = 1 − c²,

    K1 = K_α α + K_w (v u) + K_0
    K_α = a s v² [(a + r b)² − c² (a − r b)²] / (8 r²)
    K_w = −c s v² (r b − a)(r b + a)[(3 + c²) a + s² r b] / (8 r³)
    K_0 = −c s v⁴ (a + r b){f (a − r b)[c²(a − r b) + 3a + r b] − 4 r a³} / (8 r³)

(**checked symbolically**, `closed_form`). Expanded, the numerator of K1 has 24 terms (degrees 4, 1, 1 in v, α, u) and |j|⁴ K2 has 214 terms
(degrees 8, 2, 2). E1 has 45 terms (degrees 4, 2, 2 in v, α, u) and E2 153 terms (6, 3, 3). K2 is in the form above, from
the same p, h, q, j₁, j_ρ, A, B and T_x, T_ρ of he_accel.md.

**The same set, solved for the motion.** λ is static: it is a root of λ² + qλ + j₁² = 0, which has no α or u, and it is real
iff Δ = q² − 4j₁² ≥ 0, with q ∓ 2j₁ = v[v s² a² ∓ (a(1 + c²) + r b s²)/r]. Then p = λ + j_ρ²/λ and h = j₁ j_ρ/λ, and

    T_x = p − q/2 + A,   T_ρ = 2 (B − h),
    [T_x, T_ρ]ᵀ = [[−c a, s² a/r + c² b], [−s a, c s (b − a/r)]] [α, v u]ᵀ,   det = a² s / r.

So for a ≠ 0 and s ≠ 0 each real root λ ≠ 0 gives exactly one motion (α, u) whose Type I point on D = 0 is this point
(**checked symbolically**: α(λ) and v u(λ) put p and h back, printed in he_accel_d0_output.txt §3). The roots of M′ are λ
(double) and μ = |j|²/λ, so λ² ≠ |j|² is "μ ≠ λ". If a = 0 then q = 0, g₁ = λ² + j₁² has no real root for j₁ = v b s²/2 ≠ 0,
and there is no Type I point.

**At α = 0, u = v the conditions are #72's T1–T3** for c ≠ 0, s ≠ 0, v ≠ 0 and (a, b) ≠ (0, 0) (**proved** from identities
**checked symbolically**, section 2). With T = b + a/r and P₂ = v²(r a + F)(r a + c²F) + c²:

    K1 = −c s v⁴ (r f″ + f′) W / (8 r³),    |j|⁴ K2 = −c⁴ a⁶ v⁶ P₂ / r⁶ on T = 0,    |j|⁴ (λ² − |j|²) = c⁴ a⁶ v⁶ Y / r⁶ on T = 0

with W = c²f(a − rb)² − c²(a − rb)² + f(3a + rb)(a − rb) − 4ra³ − 3a² + 2arb + r²b², Y = (v(ra + c²F))² − c², and
Y = v²(ra + c²F)(2ra + (1 + c²)F) − P₂. 144 exact points of #72's family (96 of Type I with rank 1 and a double root,
48 of the k = 1
family, Type II with rank 1 and a triple root) classify as #72 says.

**Type III.** E1 and E2 are as above. At α = 0, u = v the set is #102's E1 = E2 = 0, T ≠ 0 (section 2). 24 exact Type III
points of the accelerating bubble, all with α ≠ 0 and u ≠ v, come from a planted Jordan block, and 6 triple-root rank-1
points are Type II (**checked symbolically**, exact arithmetic).

**The tanh wall at Le's (σ = 8, R_b = 1) and Rodal's (σ = 4, R_b = 5) parameters.** D = 0 has Type I points for some
(v, α, u): yes, on both walls and at every speed tested. Status: **proved** as an existence statement (section 3), and
**certified** at the exact witness points by interval enclosures of the static conditions (mpmath's `iv`, trusted). Not
a search: the construction fixes (α, u) from the point. The constant-speed result is not contradicted. At α = 0, u = v the
set is empty off the equator (#132), and the script finds no solution at t = 0 of the journey.

| wall | v | exact point (r, cos θ) | root | α | u | rank of Σ(λ), 50 digits |
|---|---|---|---|---|---|---|
| Le | 1/2 | (1.009, −0.31) | λ₋ | +0.06446881 | +2.29786420 | 1 |
| Le | 1/2 | (1.009, −0.31) | λ₊ | +88.60321791 | +345.87440753 | 1 |
| Rodal | 1 | (5.006, −0.02) | λ₋ | −0.00157599 | +10.49423797 | 1 |
| Rodal | 1 | (5.006, −0.02) | λ₊ | −3.93695010 | +10.58648445 | 1 |

At both points the 4×4 mixed Ricci tensor of the explicit tanh metric (route N′ of he_accel.py, 50 digits) has R^a_b − λI of
nullity 2, so the eigenvalue is double with a 2-dimensional eigenspace, Type I (**numerical evidence**).

Along Alcubierre's journey (v_s = sech²(2t), x_s = tanh(2t)/2, u = v) on Le's wall, D = 0 has an off-equator Type I point at
t = ±0.1 and ±0.2 and none found at t = 0, ±0.05, ±0.3 (**numerical evidence**, section 4). So acceleration does create
Type I points on D = 0 where the constant-speed wall has none.

## 1. Proof of the Type I conditions

Σ(λ) = Rs − λη, so M′ − λ = ηΣ(λ) and rank(M′ − λ) = rank Σ(λ). By the lemma of he_type.md, at D = 0 a real root λ repeats,
with multiplicity m = 2 or 3, and the point is Type I iff rank Σ(λ) = 3 − m. So Type I is rank 1 with m = 2, or Σ = 0.

1. **Σ = 0** forces λ = Σ₀₀ = 0 and Rs = 0, so |j| = 0. The case |j| ≠ 0 is rank 1 with m = 2.
2. **λ ≠ 0 when |j| ≠ 0.** At λ = 0 the minors g₁ = λ² + qλ + j₁² and g₂ = λ² − pλ + j_ρ² below are j₁² and j_ρ².
3. **Rank ≤ 1 at λ ≠ 0 is g₁ = g₂ = g₃ = 0**, with g₃ = λh − j₁j_ρ. The three minors through Σ₀₀ are −g₁, −g₂ and g₃, and
   the other three satisfy λ m₀₁,₁₂ = j₁g₃ + j_ρg₁, λ m₀₂,₁₂ = −j₁g₂ − j_ρg₃ and λ² m₁₂,₁₂ = g₁g₂ − j_ρ²g₁ − j₁²g₂ − g₃² −
   2j₁j_ρg₃ (`elimination`, exact).
4. **Eliminate λ.** With S_p = [[−q, h], [h, p]] and j = (j₁, j_ρ), λ(S_p − λ) − j jᵀ = [[−g₁, g₃], [g₃, −g₂]]. In the basis
   (j, j⊥), j⊥ = (−j_ρ, j₁), the matrix is [[|j|²(λ(e_j − λ) − |j|²), λ K1], [λ K1, λ|j|²(e_⊥ − λ)]] (exact identity,
  `elimination`).
   So for λ ≠ 0 and |j| ≠ 0, g₁ = g₂ = g₃ = 0 iff K1 = 0, λ = e_⊥ and λ(e_j − λ) = |j|², and then K2 = 0 (λ = e_⊥).
   Geometrically: j is an eigenvector of S_p, and S_p = λI + j jᵀ/λ.
5. **The spectrum.** On S_p = λI + j jᵀ/λ, det(x − M′) = (x − λ)²(x − |j|²/λ) (exact). So m = 2 iff λ² ≠ |j|², and
   λ² = |j|² is a triple root with rank 1, Type II.

Conversely K1 = K2 = 0 with |j| ≠ 0 gives, with λ = e_⊥, rank Σ(λ) = 1 (steps 4 and 3), hence D = 0. Then it is Type I iff
λ² ≠ |j|². K2 = 0 forces e_⊥(e_j − e_⊥) = |j|² ≠ 0, so λ ≠ 0. ∎

**The Gröbner route.** The six minors with 1 − zλ and 1 − y|j|² have a lex Gröbner basis of 25 elements, 8 of them free of
(z, y, λ). K1 and K2 are in it, and each of the 8 is in (K1, K2, 1 − y|j|²). This shares with step 3 only the minors.

**Type III.** A triple root λ₀ has rank 2 (Type III), rank 1 (Type II) or rank 0 (scalar). Rank ≤ 1 at λ₀ is K1 = K2 =
0 by the
above, with λ = e_⊥ = λ₀ and |j|² = λ². For a double root λ and third root μ, E1 = (λ − μ)² and E2 = (λ − μ)²(8λ + μ), so
E1 = E2 = 0 is the triple root (a real cubic with E1 = 0 has D = −E2²/27, as #102 shows). Hence Type III is E1 = E2 =
0 with not
(K1 = K2 = 0). ∎ At α = 0, u = v, K1 = K2 = 0 forces T = 0 (below), and T = 0 with E1 = E2 = 0 forces K2 = 0 and K1 = 0, so
the exclusion is T ≠ 0, #102's.

## 2. The reduction to T1–T3

(⊇) T1 is T = 0, and K1 = −c s v⁴ (r f″ + f′) W r⁻³/8 vanishes. On T1, K2 is a unit times P₂, which is T2. On T1 ∩ T2,
λ² − |j|² is a unit times Y, and Y = v²(ra + c²F)·(2ra + (1 + c²)F) − P₂ = v²(ra + c²F)·T3. Here ra + c²F ≠ 0, since otherwise
P₂ = c² ≠ 0. So λ² ≠ |j|² iff T3.

(⊆) K1 = K2 = 0 gives rank 1 at λ = e_⊥ (section 1), so all six minors of R − λ′η vanish at λ′ = λ − R₀₀. #72's certificate,

    K̃ T = −cs m₀₁,₀₁ + (c² − s²) m₀₁,₀₂ + vF c² m₀₁,₁₂ + cs m₀₂,₀₂ + vF cs m₀₂,₁₂,   K̃ = v² a c s (1 + v²F²)/(2r),

holds for every λ′ on this block (re-verified here, `const_limit` (4)). With a ≠ 0, c s v ≠ 0 and 1 + v²F² > 0 it gives T = 0.
Then K2 = 0 is P₂ = 0, and λ² ≠ |j|² is T3. If a = 0 there is no Type I point (above). ∎

At c = 0, α = 0, u = v: h = 0, K1 = 0, and p² + pq + j₁² = v² Q_eq/(4r²), so Type I on D = 0 is Q_eq = 0, as #71 found
(`review_he.md`, gap 2). **Accelerated, on the equator** K1 = h j₁² and h = α a/2, so with j₁ ≠ 0 a Type I point on D = 0
needs α = 0, and then p² + pq + j₁² = 0 can be met by u, because p depends on u through T_x = w a/r. So the equator at
α = 0 and u ≠ v has Type I points of D = 0 too. This is outside the tanh claim above only in that the claim there is off
the equator.

## 3. The tanh wall

**Lemma (proved).** For r, σ, R_b > 0, f′(r) = −σ sinh(2σr) sinh(2σR_b) / [2 tanh(σR_b) cosh²σ(r + R_b) cosh²σ(r − R_b)] < 0.
From tanh(x + y) ∓ tanh(x − y) = sinh 2y (resp. sinh 2x) / [cosh(x + y) cosh(x − y)] (`tanh_lemma`, **checked symbolically**).
So a ≠ 0 off the centre, and the (T_x, T_ρ) system has determinant a² s/r ≠ 0 wherever s ≠ 0.

**Proposition (proved).** At a point of the wall with s ≠ 0, speed v ≠ 0, Δ > 0 and a root λ of λ² + qλ + j₁² with λ ≠ 0 and
λ² ≠ |j|², the motion (α, u) of section 1's solved form puts D = 0 and Σ(λ) at rank 1 with μ ≠ λ, Type I. Proof: the
construction, then steps 3 to 5 of section 1. ∎

**The static conditions at Le's and Rodal's walls** (`tanh`, **numerical evidence** for the grids, **certified** for
the points).
With v_min(r, c) = |a(1 + c²) + r b s²| / (r a² s²), Δ ≥ 0 iff |v| ≥ v_min. The percentages are the part of the wall's volume
with Δ ≥ 0, from a 600 × 600 grid in (r, cos θ) with weight r².

| |v| ≥ | 0.1 | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|---|
| Le (r ∈ [0.8627, 1.1373]), % | 2.15 | 5.36 | 10.66 | 20.79 | 38.38 | 63.36 |
| Rodal (band r ∈ [4.25, 5.75]), % | 0.81 | 2.04 | 4.02 | 7.83 | 14.39 | 23.73 |

v_min is below 1.1 × 10⁻⁵ at the best grid point of each wall: the curve j₁ = 0 (a(1 + c²) + r b s² = 0) crosses each
wall, and there
Δ = q² > 0 at every speed. So the Type I points of D = 0 exist at every speed v ≠ 0 once the other two conditions hold, which
`tanh_sweep` shows by interval enclosures at v = 1/100, 1/10, 1/2, 1, 2, 10 and 100 on both walls: at an exact point, f ∈
[0.1, 0.9], a < 0, Δ > 0 and λ₊² ≠ |j|² ≠ λ₋² (mpmath `iv`, 30 digits). Coverage: those seven speeds, one exact point each.
The statement for every v ≠ 0 needs λ² − |j|² not identically zero on the open set where Δ > 0, which is **not proved** here.

**Which motions.** At Le's v = 1/2 the 10.30 % of the f ∈ [0.1, 0.9] cells with Δ > 0 give α ∈ [−743.5, 743.5] and
u ∈ [1.234, 118.3] for λ₋, and larger ranges for λ₊ (`tanh`, 800 × 800 grid). At Rodal's v = 1, α ∈ [−591.5, 591.5] and
u ∈ [5.195, 94.09] for λ₋. The α = 0, u = v point is not in the set off the equator (#132).

**The journey.** For v_s = sech²(2t), x_s = tanh(2t)/2 (u = v), the points of the Le wall with u = v form a curve at each t.
D = 0 has a Type I point at t iff α(t) is a value of α on it. The curve's α-range is (the maximum over the curve; the minimum
is its negative):

| t | v | α(t) | max α on the u = v curve | Type I point |
|---|---|---|---|---|
| ±0.3 | 0.7116 | ∓1.5286 | 1.4947 | none found |
| ±0.2 | 0.8556 | ∓1.3004 | 2.1854 | r = 0.99466, cos θ = ∓0.19337 |
| ±0.1 | 0.9610 | ∓0.7587 | 2.7883 | r = 0.98959, cos θ = ∓0.11514 |
| ±0.05 | 0.9901 | ∓0.3947 | 2.9702 | none found |
| 0 | 1 | 0 | 3.0339 | none, as #132 |

At the solutions, Σ(λ) has rank 1 at 50 digits, and route N′ on the journey's own v_s(t) and x_s(t) gives R^a_b − λI
of nullity
2. The "none found" rows are a search of the curve on 401 radii and 6001 angles (the nearest α on the curve is 0.034 away at
t = ±0.3, 0.15 at ±0.05 and 0.46 at 0), **numerical evidence** and not a proof.

## 4. Checks and controls

All 20 checks pass and all 15 controls fire (`he_accel_d0_output.txt`). Planted truth runs first.

| check | what it tests | control `--mutate=` |
|---|---|---|
| `planted` | the nine planted tensors of he_type.py at three scales, shifted, get their type; closed labels, `he_type_exact` and float eigenvalues agree; deformed copies leave D = 0 | `no-rank`, `rank-loose`, `disc-sign` |
| `elimination` | section 1's identities in five free symbols, and the Gröbner route | `K2-scale` |
| `closed_form` | K1's factored form, Δ, the (α, u) solution, degrees, weight | `kalpha-typo` |
| `const_limit` | the reduction to T1–T3, #72's certificate, 144 exact points | `drho-sign`, `dtx-sign`, `K2-scale`, `drop-T3` |
| `equator` | c = 0, and the set |j| = 0 | `equator-typo` |
| `type3` | E1, E2, 24 exact Type III points and 6 triple-root rank-1 points | `typeIII-drop` |
| `exact_points` | 79 blocks, 152 realized bubble points (146 with α ≠ 0 and u ≠ v) | `no-rank`, `rank-loose`, `disc-sign`, `drho-sign`, `dtx-sign`, `K2-scale`, `drop-T3`, `drop-K1` |
| `end_to_end` | route E, sympy's Ricci tensor of explicit v_s, x_s, f, equals the closed block exactly at a Type I, a near-miss and a Type III point | `drho-sign`, `dtx-sign` |
| `tanh_lemma` | f′ < 0 | `lemma-sign` |
| `tanh_witness` | exact points, intervals, 50 digits, route N′ | `tanh-off` |
| `tanh_sweep` | seven speeds on both walls | `sweep-q` |
| `journey` | solutions at 50 digits, route N′ on the journey, none at t = 0 | `journey-off` |

The controls: `no-rank` labels every D = 0 block Type II. `rank-loose` counts a minor below 1/10 as zero (the design's
`rank-skip-minor` is not used: the five other minors still
detect g₃). `disc-sign` flips D.
`drho-sign` and `dtx-sign` flip the sign of the T_ρ term of h and of the T_x term of p, which breaks the reduction to T1–T3.
`K2-scale` doubles |j|² in K2, `drop-T3` drops λ² ≠ |j|², `drop-K1` drops K1, `typeIII-drop` drops the exclusion
K1 = K2 = 0, and `tanh-off` moves α of the witness by 10⁻³. `kalpha-typo` flips the sign of the c² term of K_α in the claimed
closed form, `equator-typo` halves the claimed v² Q_eq/(4r²), `lemma-sign` flips the sign of the claimed f′, `sweep-q`
halves q in the sweep's interval certificate, and `journey-off` shifts the journey's α(t) by 5.

**Runs.** The first full run of the controls had three silent: `disc-sign` (both `ht.disc` and `classify_shifted` flipped,
so the points agreed), `drop-K1` (no point had K2 = 0 and K1 ≠ 0) and `typeIII-drop` (no triple-root rank-1 point in the
section). The fix added a float64 eigenvalue cross-check off D = 0, points that break one of K1, K2, and the triple-root
points, and not a loosened threshold; the first log is in the raw folder (`run1_three_controls_silent.log`). Other
failures on the
way, all in this script: `sp.nsimplify` on exact rationals made D irrational and the exact sign slow (the case of
he_surface.md,
discrepancy 1, hit by my own call, replaced by `sp.cancel`); the route N′ check compared against λ where the eigenvalue of
R^a_b is λ − R₀₀ (M′ = M + R₀₀ I); a normalization in the printed identity (3) of section 2; a lex Gröbner basis in
one membership
test that ran over 3 minutes (grevlex takes 0.05 s).

**Cost.** The full run takes 74 s on this machine (checks 36 s, then the 15 controls, three at a time). Each section
runs in its own process,
so the peak resident size of each sympy elimination is its section's: `elimination` 114.3 MB, `closed_form` 126.7 MB (K1, K2,
E1, E2 in the bubble's variables), `const_limit` 120.0 MB, `type3` 116.4 MB, the others 115.7 to 119.3 MB, `tanh`
281.4 MB. The
interpreter and imports alone are about 113 MB.

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/he_accel_d0.py

It exits 1 if a check fails or a control does not fire. `--no-controls` runs the checks alone, `--mutate=NAME` one control and
`--only=SECTION` one section.

## Changes from the design

The design above is unchanged. What differs in the run of record:

- `rank-skip-minor` became `rank-loose`: dropping one minor does not fool the rank test, because the other five minors encode it.
- Sections and checks the design did not list: `equator` (the c = 0 case and |j| = 0), `tanh_sweep` (seven speeds) and `journey`
  (Alcubierre's journey on Le's wall, a search on the u = v curve), and five more controls (`kalpha-typo`, `equator-typo`,
  `lemma-sign`, `sweep-q`, `journey-off`) so that each of the 20 checks can fail. The design says no coverage claim is needed
  for existence, and none is made there. The journey and the sweep are searches, with the coverage stated in section 3.
- The design's "Exact points of the bubble" sentence "Type I (k ≠ 1 ± ...)" is garbled. The families run are those of
  `families()`: rank-1 (λ, j), triple root with rank 1, K1 broken, K2 broken, null eigenvector, and generic, plus the nine
  planted tensors, each realized in the bubble at two (v, c, f) settings.
- Planted tensors are the nine of `ht.planted_cases` at three scales, and not further tensors; the null-eigenvector and
  Jordan-block families supply more Type II and III points.

## What the code proves, and what is assumed

**Proved** by hand: section 1 (the Type I and Type III descriptions), section 2 (the reduction), the tanh lemma, and the
Proposition of section 3. **Checked symbolically**: every identity quoted, the five-symbol identities, K1's factored form, the
reduction's factorizations and #72's certificate on this block, the Gröbner membership, and 152 exact bubble points in
rational
arithmetic. **Certified**: the static conditions at the exact witness points, with interval enclosures. **Numerical
evidence**:
the 50-digit ranks, route N′, the grids, the journey search.

Trusted: sympy 1.14.0 (`groebner`, `gcd`, `Poly`, `cancel`, `rem`), mpmath 1.3.0 (`iv` for the certified part,
`svd_r`, `findroot`),
numpy, `he_accel.closed_pieces`, `closed_block` and `D_shift` (#73's entries, which `ind73.py` confirmed independently),
`he_type.he_type_exact`, `planted_cases`, `tanh_jets`, `wall_radii`, `ps.ricci_at_point` and `RouteN` of he_accel.py.

Shared between the claim and its check: the entries of #73 (the five symbols). `end_to_end` and route N′ do not share
them: they take
the Ricci tensor of the explicit metric, with only the metric's definition in common.

Assumed: unit lapse and flat slices, a straight path, v_s and x_s free functions, an axisymmetric C² profile, as in #73.

Not covered: other wall profiles, a lapse other than 1, a path that is not straight, the Type I set at the equator beyond the
statements above, the count of Type I points per instant (#133 did this for Type III), and a proof of the journey's
"none found"
rows. The statement for every speed v ≠ 0 is open as said in section 3. No independent review of this note has been done.

## Recommended tasks

1. **Independent review of #156.** What. Re-derive K1, K2 and the solved form from the metric with code that shares
nothing with
   he_accel.py (the method of `ind73.py`), and the reduction to T1–T3. Why. AGENTS.md asks for it before a computer-assisted
   claim is relied on. Acceptance. K1's three coefficients and the root-to-motion map reproduced, and a control for each.
2. **The Type I set on D = 0 of a journey.** What. Map, for the journeys of #73 (P1, P2) and for Le's and Rodal's
walls, the times
   at which D = 0 has a Type I or Type III point, by solving K1 = K2 = 0 on the u = v curve with interval arithmetic,
  as #133 did
   for Type III. Why. The "none found" rows are a search. Acceptance. A certified count per time, and a control.
3. **For every v ≠ 0.** What. Prove λ² − |j|² is not identically zero where Δ > 0, or find the speeds where it vanishes. Why.
   It is the gap in the "every speed" statement.
4. **Wording** for the coordinator: he_accel.md's "Not covered: the surface D = 0 off v = 0" is answered here, and
he_type.md's
   "Type II on equality, also where Q_eq = 0" is wrong, as review_he.md gap 2 says.

## Lemmas stated for Lean (#135)

Hypotheses: s ≠ 0, v ≠ 0, |j| ≠ 0, real j₁, j_ρ, q, h, p.

1. **(R)** For λ ≠ 0, Σ(λ) has rank ≤ 1 iff g₁ = g₂ = g₃ = 0. Status: proved, the six minors' identities.
2. **(K)** For |j| ≠ 0, g₁ = g₂ = g₃ = 0 with λ ≠ 0 iff K1 = 0, λ = e_⊥, λ(e_j − λ) = |j|². Status: proved, an
identity in a 2×2 basis.
3. **(S)** On S_p = λI + j jᵀ/λ, det(x − M′) = (x − λ)²(x − |j|²/λ). Status: proved.
4. **(I)** Type I on D = 0 iff K1 = K2 = 0 and λ² ≠ |j|². Status: proved from (R), (K), (S) and the lemma of he_type.md.
5. **(Sol)** If a s ≠ 0, the map (α, v u) ↦ (T_x, T_ρ) is invertible, with determinant a² s/r. Status: proved.
6. **(Ex)** The Proposition of section 3: Δ > 0, λ ≠ 0, λ² ≠ |j|² and (Sol) give a Type I point at some (α, u).
Status: proved.
7. **(T)** The tanh f′ < 0 for r > 0: a lemma of #134's file may already contain it. Status: proved.
8. **(III)** E1 = (λ − μ)², E2 = (λ − μ)²(8λ + μ) for a double root λ with third root μ. Status: proved.

## Coordinator's review (#156)

Lighter review, 2026-12-23, on the Mac (`~/Source/negative-mass/.venv`, Python 3.14.7, sympy 1.14.0, `nice -n 10`,
`OMP_NUM_THREADS=1`). The run of record was on a Fly sprite (raw `I156-negative-mass-sprite1`, with the design file saved
at 17:13 UTC before the runs, the report and the first run's log with the three silent controls).

- **Scope.** The branch adds this note, `he_accel_d0.py` and its output, a dated pointer under `he_accel.md`'s Answer, and
  one sentence of `he_type.md` (below). Nothing else.
- **Rerun.** `python notes/warp/he_accel_d0.py` exits 0: 20 checks pass and all 15 controls fire, each on the targets of the
  stored output. The stdout equals `he_accel_d0_output.txt` line for line once wall times, memory peaks and the Python patch
  version are removed (raw `mac_rerun_output.txt`). **Mutation.** `--mutate=no-rank` exits 1 with `planted` and
  `exact_points` failed, as stored.
- **The silent controls.** `disc-sign`, `drop-K1` and `typeIII-drop` were silent in the first run; the note's "Runs" paragraph
  and the raw log show that they were made to fire by adding points and an independent float check, with no threshold
  changed.
- **`he_type.md`, the equator.** Its sentence put "also where Q_eq = 0" after "Type II on equality", so it read as if the
  Q_eq = 0 points were Type II. The gap it cites (`review_he.md` gap 2) shows they are Type I, and this note agrees (§2).
  The sentence now places the clause with Type I; the content is gap 2's.
- **Status.** The existence on the tanh wall is a construction (**proved**) with witness points **certified** by mpmath
  `iv`; the journey's "none found" rows and the speeds other than the seven listed are not covered. As AGENTS.md asks
  of computer-assisted and hand proofs relied on later, an independent review is filed as a follow-up; until it
  reports, the closed forms of K1 and K2 rest on this script alone.
