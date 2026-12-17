# Lemma B for data that are not time-symmetric (issue #13)

Written 2026-12-17 on rpi5. Status words are those of AGENTS.md. Units G = c = 1. Conventions, the Witten identity and the
boundary term are those of `phase4/RESULTS.md` §1 and `notes/warp/mass_bounds.md`. Commands run from the repository root
with the project's Python (`~/Source/negative-mass-venv314/bin/python`).

## 1. Result

Let (Σ, g, K) be complete asymptotically flat spin initial data as in RESULTS §1 (g − δ = O(r^−q), K = O(r^−q−1),
q > ½, smooth). Put

- w := (|J|_g − μ)₊, the smallest weight with μ|ε|² − J·ξ⃗ ≥ −w|ε|² for every spinor (|ξ⃗| ≤ |ε|²),
- k := ½|K|_op, with |K|_op the largest |eigenvalue| of K_ij with respect to g,
- S_g > 0 the Sobolev constant, ∫|∇h|² ≥ S_g ‖h‖²_{L⁶(g)} (compactly supported h; all norms and integrals in g),
- A := 8π‖w‖_{L^{3/2}} / (3 S_g),  B := ‖k‖²_{L³} / S_g,
- κ(s) := A/(1−s) + B/s for 0 < s < 1, and κ_K := min_s κ(s) = (√A + √B)², attained at s* = √B / (√A + √B).

**Lemma B′ (K ≠ 0).** *Conditional* on the Fredholm statement of §3.8 (assumed, not proved here): if κ_K < 1, the Witten
spinor ε exists, and for every s ∈ (0,1) with κ(s) < 1

  **E − |P| ≥ − [ ∫w dV + (3(1−s)/(8π s)) ∫k² dV ] / (1 − κ(s)).**

The bound at s = s* has κ(s*) = κ_K. The best s is not s*: it maximizes the right side, not minimizes κ. With K = 0 (B = 0)
take s = 0: the bound is −∫w/(1 − A), which is Lemma B of RESULTS §1 with μ₋ replaced by w = (−μ)₊ ≤ μ₋. The
hypotheses are on w, k and S_g only. DEC for the two sectors is not used, beyond the splitting w ≤ μ₋ + |J₋|.

Everything other than §3.8 and the assumed facts listed in §8 is *proved* (by hand, §3) with each algebraic step also *checked
symbolically* or tested in `phase4/lemma_b_k13.py` (§8). The numerical tests on boosted stars (§7) are *numerical evidence*
that the bound is not violated and say how loose it is. They are not a proof.

## 2. Answers to the questions in the issue

| Question | Answer |
|---|---|
| Is the proposed route (plain Kato, split, K as an L^{3/2} potential joined with the matter weight) sound? | Sound, but plain Kato is not the best form. A refined Kato inequality exists in a shifted form (§3.4) and gives a smaller κ. The plain route is a remark (§5). |
| Does a refined Kato inequality hold for D̃ε = 0 when K ≠ 0? | Only shifted: \|∇̃ε\|² ≥ (3/2)\|∇\|ε\| − q\|², q_i = ½K_ij ξ^j/\|ε\|, \|q\| ≤ k\|ε\|. Both constants are sharp (§3.4). No unshifted form \|∇̃ε\|² ≥ c\|∇\|ε\|\|² with c > 0 follows from D̃ε = 0 alone (§3.4, last paragraph). |
| Expected shape E − \|P\| ≥ −∫(μ₋+\|J₋\|)/(1−κ_K)? | The shape is the same except for a second numerator term (3(1−s)/(8πs))∫k², with ∫k² = ¼∫\|K\|²_op. It is unavoidable in this route (§3.6). It vanishes with K. |
| Best constants | 3/2 (Kato, sharp), k = ½\|K\|_op (sharp), κ_K = (√A+√B)² (exact optimum over s), Sobolev S_g with S₀ = 3(π/2)^{4/3} on flat space. §4. |
| Control with κ_K ≥ 1 | Two real K ≠ 0 data: a boosted phantom star at v = 0.98 (κ_K = 1.68) and a scaled-K star (κ_K ≥ 1.79). The formula is empty there and its analytic continuation is positive, hence violated by E − \|P\| < 0 (§7.4). |

## 3. Proof

Notation: u = |ε|, ε̂ = ε/u on {u > 0}, T_i = ∇̃_i ε, A_i = ½K_ij γ^jγ⁰ so that ∇̃_i = ∇_i + A_i.

### 3.1 Identity (assumed)

For ε solving D̃ε = 0 with ε − ε₀ ∈ W^{1,2}_{−q}, |ε₀| = 1 and ξ⃗₀ along P,

  E − |P| = (1/4π) ∫|∇̃ε|² dV + ∫ T(ξ_ε, n) dV,  T(ξ_ε, n) = μ u² − J·ξ⃗.

This is RESULTS §1, with its boundary term checked at #100 (g − δ = O(r⁻¹), K = O(r⁻²)) and the wider class q > ½ resting
on the standard argument. It is assumed here.

### 3.2 The source term (proved)

|ξ⃗| ≤ u² (checked symbolically, §8, `alg`: u⁴ − |ξ⃗|² = (|a|²−|b|²)² + 4(Re a†b)² ≥ 0 for ε = (a, b)). Hence
μu² − J·ξ⃗ ≥ μu² − |J|u² ≥ −(|J| − μ)₊ u² = −w u². With a DEC sector split, w ≤ μ₋ + |J₋| (`split`: min over splits of
μ₋ + |J₋| = (|J| − μ)₊, 300 random points). So

  E − |P| ≥ (1/4π) ∫|∇̃ε|² − ∫ w u².                                                                    (3.2)

### 3.3 The algebra of A_i (checked symbolically)

For symmetric K: A_i is Hermitian; Σ_i |A_i ε|² = ¼|K|²_F u²; Re⟨ε, A_i ε⟩ = −½ K_ij ξ^j, with ξ^j = ⟨ε, γ⁰γ^j ε⟩ real.
Each is a sympy identity with symbolic K and ε in `alg` (the mutations `kfac`, `gsign` and `xisign` break them).

### 3.4 Refined Kato with the K shift (proved; checked symbolically and numerically)

*Step 1.* Since u ∂_i u = Re⟨ε, ∇_i ε⟩ = Re⟨ε, T_i⟩ − Re⟨ε, A_i ε⟩ = Re⟨ε, T_i⟩ + ½K_ij ξ^j, on {u > 0}

  ∂_i u − q_i = Re⟨ε̂, T_i⟩,  q_i := ½ K_ij ξ^j / u.

*Step 2.* D̃ε = γ^i T_i = 0. Put Γ: (C⁴)³ → C⁴, ΓT = γ^i T_i. Then T ∈ ker Γ, of complex dimension 8 (of 12; `kato`),
and ΓΓ† = 3·1 (`alg`). For c ∈ R³ let X_c = (c_1 ε̂, c_2 ε̂, c_3 ε̂), so |X_c|² = |c|². Then Σ_i c_i Re⟨ε̂, T_i⟩ =
Re⟨X_c, T⟩ = Re⟨P X_c, T⟩ for the orthogonal projection P onto ker Γ. Since Γ X_c = (c·γ) ε̂ and |(c·γ)ε̂|² = |c|²,
P X_c = X_c − Γ†(ΓΓ†)⁻¹ Γ X_c has |P X_c|² = |c|² − |ΓX_c|²/3 = (2/3)|c|². (Numerically: 400 random (ε, c), deviation
4.4×10⁻¹⁵.) By Cauchy–Schwarz Σ_i c_i Re⟨ε̂, T_i⟩ ≤ √(2/3) |c| |T|, so with c = ∇u − q:

  |∇̃ε|² ≥ (3/2) |∇u − q|².                                                                              (3.4a)

*The constant 3/2 is sharp:* T = P X_c attains it (`kato`: ratio 0.666666666666667 for T = P X_c, at most 0.527 for random
T ∈ ker Γ). For K = 0 this is the usual refined Kato inequality for harmonic spinors.

*Step 3.* |ξ⃗| ≤ u², so |q| ≤ ½|K|_op u = k u. *The factor k is sharp:* ε = (1, 0, i, 0) with K = e_z e_z has
|q| = k u exactly (`kato`, ratio 1.000000000000; 4000 random samples give at most 0.985).

*Step 4.* Young: |a − b|² ≥ (1−s)|a|² − ((1−s)/s)|b|² for 0 < s < 1, because the difference is (sa − b)²/s ≥ 0 (`opt`).
With a = ∇u and b = q:

  |∇̃ε|² ≥ (3/2)(1−s) [ |∇u|² − k² u²/s ].                                                              (3.4b)

(`kato`: 4000 random samples. The mutation `plainkato`, which drops the 3/2, and `qbig`, which doubles q, both fire.)

*Where ε = 0.* ε is smooth (first-order elliptic system with smooth coefficients), u is Lipschitz, ∇u = 0 a.e. on
{u = 0}, and q := 0 there, so (3.4a) and (3.4b) hold a.e. *Argued, not checked* (standard).

*No unshifted inequality.* The identity ∂_i u = Re⟨ε̂, T_i⟩ + q_i with T = 0 (which lies in ker Γ) gives ∇u = q ≠ 0
whenever K ξ⃗ ≠ 0. So at a point, D̃ε = 0 alone allows |∇̃ε|² = 0 with ∇u ≠ 0. A global example is a constant spinor of
Minkowski space on the hyperboloid slice t = √(1+r²): K = ±g, ∇̃ε = 0, and u² = −V·n for the constant causal vector V
of the spinor, which is not constant along the slice. *Argued, not checked*: the pointwise statement rests on the checked
identity of §3.3, and the hyperboloid example was not run.

### 3.5 The integral inequality (proved)

Insert (3.4b) in (3.2): with a_s := 3(1−s)/(8π),

  E − |P| ≥ a_s ∫|∇u|² − ∫ W u²,  W := w + (a_s/s) k².

### 3.6 Hölder, Sobolev and the split in t (proved; checked symbolically and against exact minima)

Put v = u − 1 ∈ L⁶ (|v| ≤ |ε − ε₀|), ∇v = ∇u ∈ L². For t > 0, (1+v)² ≤ (1 + 1/t) + (1+t) v²: the difference is
(tv − 1)²/t (`opt`). Hence

  E − |P| ≥ a_s ∫|∇v|² − (1+t) ∫ W v² − (1 + 1/t) ∫ W.

Hölder and Sobolev: ∫ W v² ≤ ‖W‖_{3/2} ‖v‖²₆ ≤ (‖W‖_{3/2}/S_g) ∫|∇v|², and ‖W‖_{3/2} ≤ ‖w‖_{3/2} + (a_s/s)‖k²‖_{3/2} =
‖w‖_{3/2} + (a_s/s)‖k‖²₃. Put κ(s) := (‖w‖_{3/2} + (a_s/s)‖k‖²₃)/(a_s S_g) = A/(1−s) + B/s. Choose 1 + t = 1/κ(s). The gradient
terms cancel and 1 + 1/t = 1/(1 − κ(s)) (`opt`: both identities symbolic). So

  E − |P| ≥ −(1/(1−κ(s))) ∫W = −[ ∫w + (3(1−s)/(8πs)) ∫k² ] / (1 − κ(s)).

*Why the K² numerator term is unavoidable in this route.* The K potential (a_s/s)k²u² enters W beside w, and it is paid
for where u ≈ 1, which is where there is no gradient of v to absorb it. The constant (1 + 1/t) in the split is what turns
it into ∫k², exactly as it turns w into ∫w. It is a weakness of the route and not a property of the data: for w = 0 and
B < 1 the bound tends to 0 as s → 1, so DEC data give E − |P| ≥ 0.

*The chain loses little when K is small.* `chain` compares the bound with the exact minimum of
F(u) = a_s[∫|∇u|² − (1/s)∫k²u²] − ∫wu² (u → 1, flat R³, S = S₀) for 4 shape pairs, four values of κ_K from 0.1 to 0.99
and 4 to 6 values of s each: the ratio (−F_min)/bound is at most 0.992 and at least 0.0054 (at κ_K = 0.99, a wide/narrow pair).
The planted minimum −4π a_s C is reproduced to 9.6×10⁻⁶ (finite elements).

### 3.7 The optimum over s (proved; checked symbolically and numerically)

κ(s) = A/(1−s) + B/s is convex on (0,1) with f′(s*) = 0 at s* = √B/(√A+√B), f(s*) = (√A+√B)² and (1−s*)/s* = √(A/B)
(`opt`). A random search over 300 (A, B) pairs agrees to 2.5×10⁻¹⁴. For B = 0 use s = 0.

### 3.8 Existence (conditional)

Injectivity: if D̃ε = 0 with ε ∈ W^{1,2}_{−q}, the identity of §3.1 holds with zero boundary term, and the chain above
(with v = u ∈ L⁶, no 1 + v) gives 0 ≥ a_s (1 − κ(s)) ∫|∇u|². So ∇u = 0, u ∈ L⁶ is constant, u = 0, ε = 0. *Proved* on the
same footing as §3.1.

Surjectivity: D̃ : W^{1,2}_{−q} → L²_{−q−1} is Fredholm of index 0 for the weights used. This is quoted from HKP
(arXiv:2612.03733, Prop. 3.5: Bartnik's index-0 result for the Dirac operator on an asymptotically flat manifold plus a
compact perturbation, because the zeroth-order term ½(tr K)γ⁰ of D̃ = γ^i∇_i + ½(tr K)γ⁰ decays faster than r⁻¹). I read
that proposition; I did not re-derive the Fredholm statement and did not read Bartnik's paper. **Assumed fact.** With it,
cut off ε₀ at a large radius, solve D̃ε₁ = −D̃(χ ε₀) ∈ L²_{−q−1}, and put ε = χ ε₀ + ε₁. The Lemma is *conditional* on this.

### 3.9 Limits

- K = 0: B = 0, s = 0, a_0 = 3/(8π): the bound is −∫w/(1 − 8π‖w‖_{3/2}/(3S_g)), i.e. Lemma B (RESULTS §1) with w in place
  of μ₋. At speed 0 the boosted phantom star reproduces RESULTS §3: bound −0.0145973, M = −0.0145805, κ = 3.6×10⁻³ (R0).
- w = 0 (DEC data) and B < 1: the bound tends to 0 as s → 1, so E − |P| ≥ 0, which is the Parker–Taubes
  positivity (cited in RESULTS §1).
- κ_K ≥ 1: no s has κ(s) < 1 and the statement is empty (§7.4).

## 4. Constants

| Constant | Value | Status |
|---|---|---|
| Projection onto ker Γ | 2/3 (Kato factor 3/2) | sharp (T = P X_c); checked, §3.4 |
| \|q\| ≤ k u, k = ½\|K\|_op | attained at ε = (1,0,i,0), K = e_z e_z | sharp pointwise |
| Young, (1−s)/s | free s, optimum s* | exact (§3.7) |
| (1+v)² ≤ (1+1/t) + (1+t)v² | equality at v = 1/t | exact |
| Sobolev, flat R³ | S₀ = 3(π/2)^{4/3} = 5.477904 | sharp (Aubin, Talenti; quoted) |
| Sobolev on the slice | S_g ≥ S₀ inf(√det g_X/λ_max(g_X)) / (sup √det g_X)^{1/3} | lower bound, §6 |
| κ_K | (√A + √B)², A = 8π‖w‖_{3/2}/(3S_g), B = ‖k‖²₃/S_g | follows from the above |

Frank and Loss (arXiv:2201.03610, `notes/literature.md`): a nonzero solution of |γ·∇ψ| ≤ |A||ψ| on R³ with ψ ∈ L³ needs
‖A‖²_{L³} ≥ 3S₀ (their Theorem 1 and Remark 4). For D̃ε = 0 on flat R³, |γ·∇ε| = ½|tr K||ε|, so a kernel needs
‖½ tr K‖²₃ ≥ 3S₀. For umbilic K = c g that is ‖c‖²₃ ≥ (4/3)S₀, while Lemma B′ with w = 0 needs ‖c‖²₃ ≥ 4S₀ (B ≥ 1, k = |c|/2).
Both are necessary conditions for a kernel and they are compatible; the second is stronger here. *Compared by hand*, not
run, and neither is used in the proof. It supports the L³ scale of the K condition.

## 5. Remark: the plain Kato route

With plain Kato (|∇u| ≤ |∇ε|), ∇ε = ∇̃ε − Aε and |Aε| = ½|K|_F u, one gets |∇̃ε|² ≥ (1−s)|∇u|² − ((1−s)/s)¼|K|²_F u².
The same chain gives κ_plain = (√A_p + √B_p)², A_p = 4π‖w‖_{3/2}/S_g, B_p = ‖½|K|_F‖²₃/S_g. Both constants are worse: 4π
against 8π/3, and |K|_F ≥ |K|_op. This route is dominated by Lemma B′, and the table says by how much.

| v | κ_K | κ_plain | ratio |
|---|---|---|---|
| 0.0 | 3.6008e-03 | 5.4012e-03 | 1.500 |
| 0.1 | 4.1023e-03 | 6.1473e-03 | 1.499 |
| 0.3 | 5.4246e-03 | 8.1121e-03 | 1.495 |
| 0.6 | 9.3727e-03 | 1.3937e-02 | 1.487 |
| 0.9 | 3.7079e-02 | 5.3071e-02 | 1.431 |
| 0.95 | 9.7538e-02 | 1.3331e-01 | 1.367 |
| 0.97 | 2.9894e-01 | 3.8598e-01 | 1.291 |
| 0.98 | 1.6807e+00 | 2.0154e+00 | 1.199 |

## 6. The Sobolev constant on a tilted slice (proved)

Let g_X be the metric of the slice in a global chart X with g_X → δ at infinity. For h ∈ C_c^∞:
∫|∇h|²_g dV_g ≥ ∫ λ_max(g_X)⁻¹ |∂h|² √det g_X d³X ≥ inf(√det/λ_max) ∫|∂h|² d³X ≥ inf(√det/λ_max) S₀ ‖h‖²_{L⁶(d³X)}, and
‖h‖⁶_{L⁶(g)} = ∫|h|⁶ √det g_X d³X ≤ sup√det · ‖h‖⁶_{L⁶(d³X)}, i.e. ‖h‖²_{L⁶(d³X)} ≥ (sup√det)^{−1/3} ‖h‖²_{L⁶(g)}. This is the
bound in §4. The first step uses |∇h|²_g = g^{ij}∂_i h ∂_j h ≥ λ_max(g_X)⁻¹ |∂h|².

For the slice t = vx of the static metric ds² = −h dt² + f dx² (f = ψ⁴, h = α²), γ_ij = diag(f − h v², f, f) in the
coordinates (x, y, z). Put x = Γ X, Γ = 1/√(1−v²); then g_X = diag(Γ²(f − hv²), f, f) → δ, √det = Γ f √(f − hv²). The
script uses the maximum of the two distinct eigenvalues (mutation `sobmin` takes the minimum).

Checks (`sob`, `slice`): for constant metrics diag(a, b, b) the sharp constant is S₀, the bound is ≤ S₀ with equality at
a = b (30 random, S4); at v = 0 the bound is S₀(ψ_min/ψ_max)² (S4); the Rayleigh quotient of h = (1+|X|²/s²)^(−1/2) is
≥ the bound on every real slice for s = 1, 3, 10, 30, 100 (S5).

## 7. Numerical tests on boosted stars (*numerical evidence*)

`python phase4/lemma_b_k13_boost.py --part=all`, output `phase4/lemma_b_k13_boost_output.txt`. The pass criteria were written
into the script's docstring before the first run (2026-12-17). Raw logs, including the failed first runs, are in
`negative-mass-raw/I13-rpi5/boost/`.

### 7.1 Data

Slice t = vx of the static Shirokov star of `phase2/boson_star.py` (isotropic radius, f = ψ⁴, h = α², cut at r_c ≈ 23.75),
phantom (ε = −1, ω_phys = 0.7603, M = −0.0145805) and canonical (ε = +1, ω_phys = 0.75, M = +0.0146260). Shift
β_i = −h v e_x, lapse N² = hf/(f − hv²), K_ij = (1/N) D_(i β_j) (stationary). Kinematics E = Γ M, P = Γ M v, so for the
phantom E − |P| = −Γ(1+v)|M|. The slice is spacelike for v < v_max = min ψ²/α = 0.983990.

### 7.2 Planted truth (before real data)

| Check | Result |
|---|---|
| G1 K from the 4D covariant derivative −e_i^a e_j^b ∇_a n_b equals the shift formula | 0 at 9 exact points (60 digits) |
| G2 n·n = −1, n_a e_i^a = 0, n^t = N/h, n^x = vN/f | exact |
| S1 boosted Schwarzschild, M = ±1, v = 0.1, 0.3, 0.6: E/(ΓM) = 1 and \|P_X\|/(Γ\|M\|v) = 1 from surface integrals at R = 10⁶\|M\| | all within 1.8×10⁻⁶ (criterion 10⁻⁵), P_⊥/P_X < 10⁻¹⁹, sign(P_X) = −sign(M) |
| S2 exact Schwarzschild exterior: Hamiltonian and momentum constraints | 1.6×10⁻¹², 2.7×10⁻¹⁵ relative |
| P3 constraints on the tilted star: route A (from γ, K) = route B (projected T), v = 0 to 0.6, both signs | ≤ 3.4×10⁻⁷ at v = 0, ≤ 6×10⁻¹¹ for v > 0 |
| P4 flux of ∂_t through the slice = static value | 2.2×10⁻¹⁶ relative at all 8 speeds |
| Q2 canonical star: w = 0 at every node | max w = 0 exactly |

Three planted checks (P2, P4, Q1) failed in earlier runs of the star part (`slice_run1.log`, `slice_run2.log` in the
raw folder) before they passed. Each was a defect of the test, not of the bound: P4 omitted the r² of the volume
element; Q1's operator-norm integrals have a kink (max of two eigenvalues) and changed 6×10⁻⁶ from 192 to 384 angular
nodes (9×10⁻⁵ at 96), so 192 is the grid of record; P2's finite-difference test had no valid premise below d = 0.0125
because the round-off of the ODE solution, amplified by 1/d², exceeds the truncation error, so it uses a 9-point
stencil at d = 0.1 with an order-8 rate test where the d = 0.2 error exceeds 10⁻⁶. The 10⁻⁶ threshold was never moved.

### 7.3 Real data: the boosted phantom star

Integrals are quadratures. The error bar on each is the change between the grid of record and a doubled grid (Q1: at most
6.2×10⁻⁶ relative). This is a discretization spread and not a rigorous enclosure.

| v | E − \|P\| (exact) | E₋ | ∫\|J₋\| | ∫w | ‖w‖₃/₂ | ‖\|K\|ₒₚ‖₃ | ∫\|K\|²ₒₚ | S bound | κ₀ | κ_K |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.0 | -0.0145805 | 0.0145447 | 0.000e+00 | 0.0145447 | 2.339e-03 | 0.000e+00 | 0.000e+00 | 5.44182 | 3.601e-03 | 3.601e-03 |
| 0.1 | -0.0161193 | 0.0146195 | 1.512e-03 | 0.0161319 | 2.621e-03 | 2.409e-03 | 7.193e-05 | 5.44092 | 4.036e-03 | 4.102e-03 |
| 0.3 | -0.0198699 | 0.0152630 | 4.728e-03 | 0.0199911 | 3.359e-03 | 7.827e-03 | 7.485e-04 | 5.43298 | 5.180e-03 | 5.425e-03 |
| 0.6 | -0.0291610 | 0.0182930 | 1.126e-02 | 0.0295546 | 5.453e-03 | 2.211e-02 | 5.608e-03 | 5.39138 | 8.474e-03 | 9.373e-03 |
| 0.9 | -0.0635549 | 0.0351008 | 3.206e-02 | 0.0671630 | 1.608e-02 | 1.312e-01 | 1.480e-01 | 5.04696 | 2.669e-02 | 3.708e-02 |
| 0.95 | -0.0910552 | 0.0524699 | 5.048e-02 | 0.1029466 | 2.866e-02 | 3.511e-01 | 8.302e-01 | 4.54102 | 5.287e-02 | 9.754e-02 |
| 0.97 | -0.1181530 | 0.0753660 | 7.396e-02 | 0.1493310 | 4.799e-02 | 8.527e-01 | 3.678e+00 | 3.76122 | 1.069e-01 | 2.989e-01 |
| 0.98 | -0.1450741 | 0.1127441 | 1.118e-01 | 0.2245018 | 8.703e-02 | 2.359e+00 | 1.803e+01 | 2.46013 | 2.964e-01 | 1.681e+00 |

| v | E − \|P\| (exact) | bound(s*) | s* | bound(best s) | bound(s*) / (E − \|P\|) | κ_K |
|---|---|---|---|---|---|---|
| 0.0 | -0.0145805 | -0.0145973 | 0.0000 | -0.0145973 | 1.001149 | 3.601e-03 |
| 0.1 | -0.0161193 | -0.0164635 | 0.0081 | -0.0162211 | 1.021351 | 4.102e-03 |
| 0.3 | -0.0198699 | -0.0210629 | 0.0228 | -0.0201925 | 1.060041 | 5.425e-03 |
| 0.6 | -0.0291610 | -0.0331010 | 0.0492 | -0.0302263 | 1.135111 | 9.373e-03 |
| 0.9 | -0.0635549 | -0.0954178 | 0.1516 | -0.0752341 | 1.501344 | 3.708e-02 |
| 0.95 | -0.0910552 | -0.1907005 | 0.2638 | -0.1386824 | 2.094340 | 9.754e-02 |
| 0.97 | -0.1181530 | -0.4458346 | 0.4021 | -0.3360175 | 3.773367 | 2.989e-01 |
| 0.98 | -0.1450741 | empty | 0.5801 | empty | - | 1.681e+00 |

R1 passes at every speed with κ_K < 1 (0 to 0.97), for s* and for the largest bound over a 10⁵-point grid of s. The bound
is within 0.12 % at v = 0 (this is Lemma B). At v = 0.9, 0.95 and 0.97 the bound at s* is 1.50, 2.09 and 3.77 times the
true value, and the best s gives 1.18, 1.52 and 2.84. Up to v = 0.95 the loss is the K² numerator term (at v = 0.9:
0.0247 of 0.0919, against a factor 1/(1 − κ) = 1.04). At v = 0.97, κ_K = 0.30 and both contribute. At v = 0.98,
κ_K = 1.68 and the bound is empty. R2 (κ_K < 1 at the four
listed speeds 0, 0.1, 0.3, 0.6) passes.

The weight ∫w is not the naive E₋: at v > 0 the phantom current J₋ is nonzero (∫|J₋| = 1.5×10⁻³ at v = 0.1).
Control C1 (the bound without 1/(1 − κ), E − |P| ≥ −∫w) is violated at v = 0 only (−0.0145447 against −0.0145805). At
the tested v ≥ 0.1 it holds: the boost makes E − |P| less negative than −∫w. It is not a bound the lemma claims.

### 7.4 Controls with κ_K ≥ 1

**C2 (real K ≠ 0 datum).** The boosted phantom star at v = 0.98 has κ_K = 1.681 (at 0.97, 0.299). The expression
−num(s*)/(1 − κ_K) = +0.90182 is positive, so it cannot lie below E − |P| = −0.14507. The lemma says nothing there. An earlier
note of mine in the run-1 output claimed κ_K never reaches 1 on this family; the extended speeds were added to test that
and it was false. The note is gone.

**K2 (scaled K).** On the v = 0 phantom star take g = ψ⁴δ and K_ij = c a₀(r) g_ij, a₀ = exp(−(r/4)²). Then 16πμ − R = 6a²
and 8πJ_i = −2∂_i a exactly (`K1`, sympy), so μ = μ₀ + 3a²/(8π), J_i = −∂_i a/(4π). |K|_op = |a| and P = 0, so E − |P| = M
(the c = 0 row equals the v = 0 row above, K2 check).

| c | ‖\|K\|ₒₚ‖₃ | κ₀ | κ_K | ∫w | numerator(s*) | bound(s*) | bound(best s) | −num/(1−κ_K) | status |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 | 0.0000e+00 | 3.601e-03 | 3.6008e-03 | 0.0145447 | 0.0145447 | -0.0145973 | -0.0145973 | -0.014597 | valid |
| 0.01 | 4.0730e-02 | 2.201e-02 | 2.4677e-02 | 0.1720905 | 0.1783952 | -0.1829089 | -0.1784912 | -0.182909 | valid |
| 0.03 | 1.2219e-01 | 5.931e-02 | 7.2753e-02 | 0.4782783 | 0.5093265 | -0.5492891 | -0.5318013 | -0.549289 | valid |
| 0.1 | 4.0730e-01 | 1.764e-01 | 2.5731e-01 | 1.4575341 | 1.6359982 | -2.2027924 | -2.1334326 | -2.202792 | valid |
| 0.3 | 1.2219e+00 | 4.231e-01 | 8.3239e-01 | 3.6052457 | 4.4345005 | -26.4579213 | -26.2476136 | -26.457921 | valid |
| 0.6 | 2.4438e+00 | 6.657e-01 | 1.7949e+00 | 5.7976870 | 7.8780928 | empty | empty | +9.911383 | empty |
| 1.0 | 4.0730e+00 | 8.853e-01 | 3.2902e+00 | 7.8356850 | 11.8341160 | empty | empty | +5.167254 | empty |
| 1.5 | 6.1095e+00 | 1.082e+00 | 5.5203e+00 | 9.6945132 | 16.3240545 | empty | empty | +3.611304 | empty |
| 3.0 | 1.2219e+01 | 1.458e+00 | 1.4641e+01 | 13.3380202 | 28.7303017 | empty | empty | +2.106180 | empty |

R1 holds at every c with κ_K < 1 (c ≤ 0.3). From c = 0.6, κ_K > 1 and the formal expression is positive, so M < 0 violates
it. This datum is far from DEC, so the large ∫w comes from J, not from a larger phantom mass.

**C3 (K = 0, dense shells).** From `ctrl`: conformally flat, time symmetric shells with M < 0 as in RESULTS §3(b).

| \|M\| | ψ_min | E₋ | \|M\|/E₋ | ‖μ₋‖₃/₂ | S bound | κ | −E₋/(1−κ) | M ≥ bound |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 0.95012 | 0.095153 | 1.0509 | 7.881e-02 | 4.9451 | 0.1335 | -0.109815 | True |
| 0.5 | 0.75062 | 0.378816 | 1.3199 | 4.953e-01 | 3.0864 | 1.3445 | +1.099766 | False |
| 1.0 | 0.50125 | 0.515264 | 1.9408 | 1.460e+00 | 1.3763 | 8.8861 | +0.065338 | False |
| 1.5 | 0.25187 | 0.409344 | 3.6644 | 4.169e+00 | 0.3475 | 100.4966 | +0.004114 | False |
| 1.8 | 0.10224 | 0.229455 | 7.8447 | 1.105e+01 | 0.0573 | 1616.8768 | +0.000142 | False |
| 1.9 | 0.05237 | 0.150102 | 12.6580 | 1.992e+01 | 0.0150 | 11109.2330 | +0.000014 | False |
| 1.95 | 0.02743 | 0.106791 | 18.2600 | 3.254e+01 | 0.0041 | 66139.0502 | +0.000002 | False |

What these controls show: the *formula* −num/(1−κ_K) cannot be continued to κ_K ≥ 1. They do not show that E − |P| is
unbounded below there: at v = 0.98 the true value is −0.145.

## 8. What the code proves, and what it does not

`phase4/lemma_b_k13.py` (34 PASS; `--selftest`: base exit 0, 14 mutations exit 1): the Clifford relations in the chosen
gammas, the three identities of §3.3, |ξ⃗| ≤ u², the dimension of ker Γ, the projection constant 2/3 and its sharpness,
|q| ≤ k u and its sharpness, the shifted inequality (3.4a) and (3.4b) on random samples, the optimization of s, the
algebraic identities of the t split, the chain against exact finite-element minima, and the minimal split w.
`phase4/lemma_b_k13_boost.py` (`--selftest`: base exit 0, 11 mutations exit 1): the geometry and kinematics of the
tilted data, planted Schwarzschild, the Sobolev bound, and the table and controls of §7.

Not proved by the code: the Witten identity and boundary term (§3.1, from #100), the Fredholm statement (§3.8), the
Sobolev inequality on the slice beyond the explicit bound of §6, and the regularity statements on {ε = 0}.

Assumed facts, in one list:
1. The Witten identity with boundary term E − |P| for the class of §1 (RESULTS §1, #100).
2. D̃ is Fredholm of index 0 between W^{1,2}_{−q} and L²_{−q−1} (HKP Prop. 3.5, quoting Bartnik; Bartnik not read).
3. The sharp Euclidean Sobolev constant S₀ = 3(π/2)^{4/3} (quoted).
4. ε is smooth, u is Lipschitz, ∇u = 0 a.e. on {u = 0}.
5. The numerical tests use one family (a boosted static star). The dense K ≠ 0 data without a boost are the scaled-K star
   of K2, which is a test construction with large J.

## 9. Prior work

Recorded in `notes/literature.md`, "Lower bounds on E − |P| without the DEC, and the K ≠ 0 Kato inequality (#13)", with what
each paper does and does not contain. Short form, from reading the full text:

- Shi–Tam (math/0406559) Thm 3.1: Riemannian case; plain Kato; an L^{n/2} condition on R₋; no K, no momentum.
- Cecchini–Lesourd–Zeidler (2307.05277) Lemma A.2: K ≠ 0; plain Kato; decay of the connection term; no quantitative
  DEC-violation bound.
- Hafemann–Kontou–Procter (2612.03733) Thm 3.1, Prop. 3.5: K ≠ 0; an averaged-DEC condition with abstract constants and
  the conclusion E − |P| ≥ 0; the Fredholm statement used in §3.8. No value for the constants, no bound when it fails.
- Feehan (math/9903021) Lemma 3.1: Kato–Yau for a unitary connection; ∇̃ is not unitary, so it does not apply.

I found no statement of the shifted inequality (3.4a) or of Lemma B′ in these papers or in my searches. This is a statement
about those papers and those searches; I make no claim about the wider literature.

## 10. Disagreements with repo text and the issue

1. The issue's expected shape has no K² numerator term. Lemma B′ has it (§3.6).
2. The issue proposes plain Kato. The refined shifted form gives a smaller κ by 1.2 to 1.5 times (§5).
3. The issue's planted datum is a boosted Schwarzschild slice. It is used for E, P and the constraints (S1, S2). It cannot
   test the bound: w = 0, and for M < 0 the exterior alone is not a complete datum. The bound is tested on the boosted
   phantom star, whose E − |P| = −Γ(1+v)|M| is known from kinematics.
4. `phase4/RESULTS.md` §4 item 2 says "Kato fails for ∇̃ when K ≠ 0, so |K| control is needed". That is right for the
   unshifted inequality. It does not say that a shifted inequality with the sharp 3/2 holds (§3.4). RESULTS gets a dated
   paragraph, and the old text is not edited.
5. Lemma B in RESULTS §1 uses μ₋ where the proof needs only w = (−μ)₊ ≤ μ₋ (§3.9). A sharpening, not an error.
6. The note "κ_K never reaches 1" in the first run of the boost script was wrong (§7.4). It is retracted there.

## 11. Reproduce

    python phase4/lemma_b_k13.py               # algebra, Kato, optimization, chain, split
    python phase4/lemma_b_k13.py --selftest    # base and 14 mutations
    python phase4/lemma_b_k13_boost.py --part=all
    python phase4/lemma_b_k13_boost.py --selftest

The boost script writes `boost_table.npz` to `--raw` (default `~/Source/negative-mass-raw/I13-rpi5/boost`).

## Review (coordinator, 2026-12-17)

Rerun on the Mac from `phase4`: `lemma_b_k13.py` exits 0 (34 PASS, same lines up to rounding at 1e-15 and 1e-9), and
`--mutate=plainkato` exits 1 on the kernel bound and both Kato lines. `lemma_b_k13_boost.py` exits 0 (90 PASS); its tables
equal the stored ones to 7 digits (K2 control columns differ in the 8th). The chain was re-derived by hand from the Witten
identity: ∂_i|ε|² = 2Re⟨ε, ∇̃_iε⟩ + K_ijξ^j gives ∇|ε| − q = Re⟨ε̂, ∇̃ε⟩; the refined-Kato algebra needs only γ^i∇̃_iε = 0
and unitary Clifford generators; Young with s, |q| ≤ k|ε|, u² ≤ (1 + 1/t) + (1 + t)v², Hölder and Sobolev give κ(s) and the
numerator as stated. Before Lemma B′ is relied on it needs an independent review and the existence step (Bartnik's
index-0 argument) read.
