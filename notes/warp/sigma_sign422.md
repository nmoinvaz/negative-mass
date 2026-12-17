# The sign of Σ on the analytic conical members: w² ≥ 0 everywhere, one tangential zero on the F → 0 sides

December 2026, issue [#422](https://github.com/nmoinvaz/negative-mass/issues/422). Script [`sigma_sign422.py`](sigma_sign422.py), its stdout
[`sigma_sign422_output.txt`](sigma_sign422_output.txt). It continues [`conical_degeneration.md`](conical_degeneration.md) (#374, its recommended
task 3), on the members of [`conical_closure_eta0.md`](conical_closure_eta0.md) (#349) and [`conical_eta0.md`](conical_eta0.md) (#185 §3). It imports
`flow`, `side_A`, `Chain`, `Eq`, `SIGMA` and `NCON` from `conical_degeneration.py` unchanged and calls the crate [`conical_global/`](conical_global/)
(#167) unchanged. New code: the symbolic checks, the planted tangent, the margin and φ₂ locators.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**, **conditional**.

## Answer

**Σ < 0 does not hold on the whole real-analytic interval of every member, but Σ ≤ 0 (w² ≥ 0) holds at every real point of N = 0 with
η ≠ 0, so the null pair is never complex.** Normalize a member-side by the symmetries of N to F(0) = f > 0 on η > 0, with g = F′(0) of the
normalized side. For g > 0 (class P) and for g < 0 with f > 1 (class B), Σ < 0 on the whole interval. For g < 0 with 0 < f < 1 (class A),
Σ < 0 except at one point η_z at most, the zero of φ₂ = ηF′/F + 2/((η² + 1)(η² + 2)). There Σ = 0, S₁₁ = 0 and w² = 0, and Σ has a zero of
even order, with no sign change. η_z exists if ηF′/F drops below −2/((η² + 1)(η² + 2)) before the end, in particular before every F → 0 end.
So the obstruction is exact: a tangential zero on the surface Z₂ of N = 0, at a simple zero of φ₂.

On #374's 376 sides, the 90 class A sides are its 90 F → 0 ends. Each has exactly one η_z, located by route A and route C within 1.5e-13.
At η_z, |Σ|/scale is at most 3.5e-15 on route A and 1.4e-27 on route C. On the 286 class P and B sides the margin max Σ/scale is
between −0.99994 and −1.70e-2. One declared check fails: `members_A` on 10 class A sides, where the place of the flat maximum of
Σ/scale lies 1.4e-8 to 2.1e-8 (relative) from the zero of φ₂, outside its 1e-8 bar (§4).

| question | answer | status |
|---|---|---|
| sign of Σ on N = 0 | Σ ≤ 0 at every real point with η ≠ 0, so w² = −Σ/(4h²) ≥ 0 wherever h ≠ 0 (Theorem 1) | **proved**; identities **checked symbolically** (`ident`, `ineq`); without the proof, at 481996 real roots of N = 0 over 200000 random (η, F, F′), max Σ/scale = −4.0e-15 (**numerical evidence**, `sample_n0`) |
| where Σ = 0 on N = 0 | at points with F, F′ ≠ 0 only on Z₁ = {p = −2F/(η² + 2), q = 0} and Z₂ = {p = −2F/((η² + 1)(η² + 2)), q = −4F/((η² + 1)²(η² + 2))}, regular points of N = 0 (p = ηF′, q = η²F″ + ηF′) | **proved**; **checked symbolically** (`zeros`) |
| F′ = 0 on a member | never on its real-analytic interval J: F′ = 0 forces N_F″ = 0 (sharpens #374 Lemma 1) | **proved**; **checked symbolically** (`zeros`) |
| Σ on J, class P (normalized g > 0) and B (g < 0, f > 1) | Σ < 0 on all of J (Theorem 2 (i), (ii)) | **proved** from `lead0` (**checked symbolically**) and #185 §3 |
| Σ on J, class A (g < 0, 0 < f < 1) | Σ < 0 on J except at most one point η_z = the zero of φ₂, where Σ has a zero of even order (Theorem 2 (iii)); η_z exists before every F → 0 end | **proved** (the F → 0 ends are #374's **numerical evidence**) |
| η_z on #374's 90 class A sides | one zero of φ₂ on each, route A (#374's scipy flow) and route C (the crate) within 1.5e-13; \|Σ\|/scale there ≤ 3.5e-15 (A, double), ≤ 1.4e-27 (C, 40 digits on double-double states); \|η_z\| from 3.3e-4 to 3.53, 0.18 to 0.67 of \|η_end\| | **numerical evidence** (`routes_z2` passes; `members_A` **FAILS** on 10 sides, the place of the flat maximum, §4) |
| margin max Σ/scale on 376 sides | class P −0.99994 to −1.88e-2, class B −0.977 to −1.70e-2; class A −3.5e-15 to +2.3e-15 (0 to roundoff) at η_z | **numerical evidence** (`members_A`) |
| planted tangential zero through the same margin code | found at 2.8e-16 within 9.2e-10 of the planted η = 1/2; the two near misses (±6.89e-7) match the 50-digit maxima to 2e-8 relative | **numerical evidence** against exact truth (`planted_tangent`) |

## 1. Variables and two identities

At ρ = 1 the jets are (η, F, F′, F″). With θ = η d/dη put p = ηF′ = θF and q = η²F″ + ηF′ = θp. Σ = 4hS₁₁ is #374's polynomial (`SIGMA`),
N is #374's `NCON` (= det_classify's N), and

    ℓ₁ = (η² + 2)p² + 2Fq − 2pF,      ℓ₂ = (η² + 1)ℓ₁ + 2η²pF.

**(I1)** η²Σ = −(Fq + p²)² − p³(2F + p(1 + η²)).

**(I2)** η²Σ ℓ₁ + q² ℓ₂ = −η⁴N, a polynomial identity in (η, F, p, q).

Both are **checked symbolically** (`ident`: expanded residuals zero). For F ≠ 0 put s = p/F, τ = (Fq + p²)/F² (so τ − s² = q/F), E = η².
Then η²Σ = −F⁴Q, ℓ₁ = F²L₁, ℓ₂ = F²L₂ and η⁴N = F⁴(F²L₁Q − (s² − τ)²L₂), with

    Q = τ² + s³(2 + (E + 1)s),   L₁ = Es² − 2s + 2τ,   L₂ = (E + 1)(Es² + 2τ) − 2s

(`ineq`, exact). N = 0 is linear in F² in these variables; that is how (I2) was found.

## 2. Theorem 1: Σ ≤ 0 on N = 0

**Theorem 1.** At every real point of N = 0 with η ≠ 0, Σ ≤ 0. Hence w² = −Σ/(4h²) ≥ 0 wherever h ≠ 0.

*Proof.* If pF ≥ 0, then p³(2F + p(1 + η²)) = 2p²(pF) + p⁴(1 + η²) ≥ 0 and (I1) gives Σ ≤ 0. Let pF < 0 and suppose Σ > 0. With a = −s > 0
and D = a³(2 − (E + 1)a), Σ > 0 is Q < 0, that is τ² < D. Two identities (`ineq`, exact):

    (Ea² + 2a)² − 4D = a²[((E + 2)a − 2)² + 8Ea],
    ((E + 1)Ea² + 2a)² − 4(E + 1)²D = a²((E + 1)(E + 2)a − 2)².

Both right sides are ≥ 0, and Ea² + 2a > 0, so Ea² + 2a ≥ 2√D > 2|τ| and (E + 1)Ea² + 2a ≥ 2(E + 1)√D > 2(E + 1)|τ|. Since L₁ = Ea² + 2a + 2τ and
L₂ = (E + 1)Ea² + 2a + 2(E + 1)τ, both are > 0, so ℓ₁, ℓ₂ > 0. Then the left side of (I2) is η²Σℓ₁ + q²ℓ₂ > 0, while N = 0 makes it 0. ∎

**Proposition (equality).** At a real point of N = 0 with η, F, F′ ≠ 0, Σ = 0 exactly on Z₁ ∪ Z₂ (the table above). Both surfaces lie in N = 0
with Σ = 0 for every (η, F), and N_q is 64F⁵/(η² + 2)³ on Z₁ and −32F³(F²η² + η² + 2)/((η² + 1)³(η² + 2)³) on Z₂, nonzero: they are regular
points of N = 0 (`zeros`, exact).

*Proof.* pF > 0 gives Σ < 0 (p ≠ 0). So pF < 0 and Q = 0, τ² = D, and (I2) gives q²ℓ₂ = 0. If q = 0, then τ = s², so a⁴ = D and a = 2/(E + 2):
Z₁. If ℓ₂ = 0, then L₂ ≥ (E + 1)Ea² + 2a − 2(E + 1)√D ≥ 0 holds with equality, so τ = −√D and (E + 1)(E + 2)a = 2: Z₂, where
q/F = τ − s² = −4/((E + 1)²(E + 2)). ∎

Points with F′ = 0 have Σ = −(FF″η)² ≤ 0 (#374 Lemma 1); they are not regular points of a member (Lemma A). Points with F = 0, F′ ≠ 0 have
η²Σ = −p⁴(η² + 2) < 0.

## 3. Theorem 2: the members

The member through (f, g), f ∉ {0, ±1}, g ≠ 0, is the analytic solution of #185 §3 with F″(0) = −g²/f, and J is its real-analytic interval
(#374 Lemma 2: the maximal interval containing 0 where F is real-analytic with N_F″ ≠ 0). N and Σ are invariant under (F, g) → (−F, −g)
and under (η, g) → (−η, −g) (#374 README), and so are s, ℓ₁ and φ₂, while q changes sign with F. So a side reduces to f > 0 on J⁺ = J ∩ (0, ∞).

**Lemma A.** F′ ≠ 0 on J. *Proof.* At F′ = 0, N = a₃F″³ and N_F″ = 3a₃F″² (`zeros`, exact), so N = 0 gives a₃F″ = 0 and N_F″ = 0. ∎

**Lemma B.** On N = 0, η⁴N(q = 0) = p⁴((η² + 2)²p² − 4F²), so q = 0 forces p = 0 or p = ±2F/(η² + 2). At Z₁, θq = −4F(η² + 1)/(η² + 2)²
by implicit differentiation of N = 0 (`zeros`, exact).

**Lemma C.** On the member, F = f + gη − (g²/2f)η² + a₃η³ + …, a₃ = g(3f²g² + f² − 3g²)/(6f²(f² − 1)), and ℓ₁ = 2fg/(f² − 1) η³ + O(η⁴),
ℓ₂ = 2f³g/(f² − 1) η³ + O(η⁴), q = gη + O(η²), φ₂ → 1 as η → 0 (`lead0`, exact in ℚ(f, g); a₄ does not enter).

**Theorem 2.** With f > 0 and J⁺ as above:
(i) g > 0 (class P): Σ < 0 on J⁺.
(ii) g < 0, f > 1 (class B): Σ < 0 on J⁺.
(iii) g < 0, 0 < f < 1 (class A): Σ < 0 on J⁺ except at most one point η_z, the zero of φ₂ on J⁺ ∩ {F > 0}. At η_z, Σ = S₁₁ = w² = 0 and Σ has a
zero of even order. η_z exists if and only if φ₂ < 0 somewhere on J⁺ ∩ {F > 0}, in particular if F → 0 at the end of J⁺ with ηF′/F → −∞
(an F → 0 end, F ~ c(η* − η)^α) or F has a zero in J⁺.

*Proof.* By Lemma A, F′ has the sign of g on J. (i) F increases from f > 0, so pF > 0 and Σ < 0 by (I1). (ii), (iii): F′ < 0 and F decreases;
let J₀ = J⁺ ∩ {F > 0} = (0, η₀). Past η₀ in J⁺, F < 0 and F′ < 0 give pF > 0 and Σ < 0. On J₀, p < 0 < F.

Step 1, q < 0 on J₀. Near 0, q = gη + O(η²) < 0 (Lemma C). If q had a first zero η₁ in J₀, then dq/dη(η₁) ≥ 0. By Lemma B with p < 0 < F the point
is on Z₁, where θq < 0. Contradiction.

Step 2, ℓ₁ ≠ 0 on J₀. If ℓ₁ = 0, (I2) gives q²ℓ₂ = 0, so ℓ₂ = 0 by Step 1, and then 2η²pF = ℓ₂ − (η² + 1)ℓ₁ = 0, which is false. So ℓ₁ keeps
the sign of 2fg/(f² − 1) (Lemma C): ℓ₁ < 0 in (ii), ℓ₁ > 0 in (iii).

Step 3. On N = 0, (I2) gives Σ = −q²ℓ₂/(η²ℓ₁). In (ii), ℓ₂ = (η² + 1)ℓ₁ + 2η²pF < 0, so Σ < 0. In (iii), Σ ≤ 0 (Theorem 1) forces ℓ₂ ≥ 0,
and Σ = 0 exactly where ℓ₂ = 0, that is (Proposition, Step 1 excludes Z₁) on Z₂, where φ₂ = 0. Conversely let φ₂ = 0 at a point of J₀:
s = s₂ := −2/((E + 1)(E + 2)), and there L₂ = 2(E + 1)(τ + √D(s₂)) with √D(s₂) = 4/((E + 1)(E + 2)²). L₂ ≥ 0 gives τ ≥ −√D(s₂); Q ≥ 0 gives
|τ| ≥ √D(s₂); q < 0 gives τ < s₂² = √D(s₂)/(E + 1) < √D(s₂). So τ = −√D(s₂): the point is on Z₂. Hence the zeros of Σ on J₀ are the zeros of
φ₂. At Z₂, θφ₂ = −4(2η⁴ + 4η² + 3)/((η² + 1)²(η² + 2)²) < 0 (`zeros`, exact), so every zero of φ₂ on J₀ is a simple downward crossing,
and there is at most one. φ₂(0⁺) = 1, so a zero exists if and only if φ₂ < 0 somewhere on J₀. Σ ≤ 0 on both sides of η_z, so its zero there
has even order. ∎

In the (s, τ) plane at fixed E the picture is this. The lens τ² < D (Σ > 0) and the band where ℓ₁ℓ₂ < 0 (N = 0 has no real point with F, q ≠ 0
there: F²L₁Q = (q/F)²L₂ there) are forbidden. The lens touches the band only at P₂ = (s₂, −√D(s₂)), the trace of Z₂, and touches the curve q = 0 only at the trace of Z₁.
A class A member starts at (0, 0) on the side ℓ₁ > 0 below q = 0 and can pass from s > s₂ to s < s₂ only through P₂.

## 4. The 376 sides

Classes on #374's sides (`side_class`): P 188, B 98, A 90. The class A sides are the 90 sides #374 ended at an F → 0 end.

**Route A** is #374's `side_A`: scipy DOP853 on the desingularized flow of N = 0 with the attracting term (rtol 1e-13), imported unchanged. The
margin is the maximum of Σ/scale, with scale the sum of the absolute values of Σ's 7 monomials in (η, F, F′, F″) (so Σ/scale ∈ [−1, 1]),
over every solver step and 16 points inside each, from η = 0 to the flow's end. The 4 largest local maxima are then refined by the zero of
dΣ/dη (F‴ from N) and by a bounded Brent search. φ₂'s sign changes on the same samples are refined by brentq on the dense output.
**Route C** is #374's `Chain` of the crate (double-double Taylor steps of the implicit cubic) on the grid |η| = 10⁻⁶·1.05ʲ to the crate's end.
φ₂'s sign changes are bisected with crate walks to 10⁻¹³ relative, and Σ/scale is evaluated at 40 digits on the crate's state there.
A and C share N, Σ, φ₂ and the start (f, g, −g²/f). They do not share the integrators or the locators.

Margins (`checks_02.log`, the stdout of record, has the 376 rows):

| class | end (route A, #374's labels) | sides | min margin | median | max margin |
|---|---|---|---|---|---|
| P | fold | 92 | −0.874 | −0.420 | −1.88e-2 |
| P | a₃ → 0 | 30 | −0.99994 | −0.9994 | −0.991 |
| P | none to 200 | 66 | −0.159 | −0.116 | −1.96e-2 |
| B | fold | 10 | −0.613 | −4.58e-2 | −1.70e-2 |
| B | a₃ → 0 | 80 | −0.977 | −0.661 | −0.103 |
| B | other | 8 | −0.209 | −0.152 | −5.66e-2 |
| A | F → 0 | 90 | −3.5e-15 | 4.4e-17 | 2.3e-15 |

The smallest P and B margins are at the fold ends of (0.5, ±0.01) and their mirrors (−1.88e-2, at the fold) and inside the fold sides of (8, ∓30)
(−1.70e-2 at 0.64 of η_end). Route A's N drift is at most 3.8e-13 on all sides. q·sign F(0) < 0 and the predicted sign of ℓ₁ hold on every class A and B
sample with |η| ≥ 1e-4 and |F″| ≤ 10⁶.

φ₂ zeros: every class A side has exactly one, before its F → 0 end, and route C finds the same one on all 90 sides (worst |η_A − η_C| = 1.5e-13).
The 98 class B sides also have one zero of φ₂ each, with Σ/scale between −0.9993 and −1.77e-2 there: where ℓ₁ < 0 a zero of φ₂ is not on Z₂.
No class P side has one (s > 0 there).
On (0.5, −1), plus side, route C gives Σ = −2.07e-8, −2.07e-10, −2.07e-12 at η_z(1 ± 10⁻⁴, 10⁻⁵, 10⁻⁶), so the zero has order 2 there
(`dev/S_near_z_dev.log`, numerical evidence).

**`members_A` fails as declared, on 10 of the 90 class A sides**: (0.5, −0.01), (−0.5, 0.01), (0.6, −0.03), (0.8, −0.03), (0.75, −0.01) on the plus
side and their mirrors. There the margin's place lies 4.0e-8 to 6.1e-8 (relative 1.4e-8 to 2.1e-8) from the zero of φ₂, against a bar of 1e-8.
The margin there is −2.3e-15 to +1.0e-15, and Σ/scale at the φ₂ zero is −2.5e-15 to +1.1e-15, both roundoff. These are the sides with |g| ≤ 0.03,
η_z ≈ 2.2 to 3.5, where Σ/scale is flattest. Near a double zero Σ/scale ≈ −C(η − η_z)², so its argmax is fixed only to about (ε/C)^½. The bar
asked of the margin's place what only the φ₂ locator gives, which agrees with route C to 1.5e-13. Every other criterion of `members_A` is met on
all 376 sides.

## 5. Planted truth and controls

`planted_tangent`: F = η^a exp(bη + cη²/2) has s = a + bη + cη² and τ = θs + 2s², so Q = −η²Σ/F⁴ is a polynomial in η. (a, b, c) =
(−5536/10125, 1024/10125, −8704/10125) solve s(1/2) = −32/45, τ(1/2) = 256/405, Q′(1/2) = 0, three linear equations. So Q(1/2) = Q′(1/2) = 0
exactly, Q″(1/2) = 5.349 > 0, and Σ has an exact tangential zero at η = 1/2 with Σ < 0 near it. Through route A's flow with N = F″ − F_pl″(η) and
the same margin code, the margin is 2.8e-16, placed at 0.4999999991 (9.2e-10 off). The near misses c(1 ± 1e-4) have Q(1/2) = ∓3.62e-6. Their
margins +6.887570e-7 and −6.888942e-7 equal the 50-digit maxima +6.887569839e-7 and −6.888941841e-7 to their 7 printed digits (2e-8 relative). `planted_phi2`:
F = 1/2 − η + η³/5, the zero of φ₂ located to 5.6e-17 of the exact root 0.245035263465444 of its numerator.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `ident` | (I1), (I2), ℓ₂ − (η² + 1)ℓ₁ = 2η²pF | `id-l2` | ℓ₂ with η² + 2 in place of η² + 1 |
| `ineq` | the change of variables, N linear in F², the two squares | `ineq-sq` | ((E + 1)(E + 3)a − 2)² in the second square |
| `zeros` | Z₁, Z₂ ⊂ {N = 0, Σ = 0}, N_q there, θq at Z₁, θφ₂ at Z₂, N(q = 0), N(F′ = 0) | `z2-q` | Z₂'s q with (η² + 1)³ |
| `lead0` | Taylor coefficients to a₃; leading terms of ℓ₁, ℓ₂, q | `lead-a2` | a₂ = −g²/f |
| `planted_tangent` | the margin code on the planted tangent and the two near misses | `margin-grid` | the margin from #374's 1.02 grid only, no refinement |
| `planted_phi2` | the φ₂ locator against an exact root | `phi2-loc` | the nearest sample in place of brentq |
| `members_A` | route A on 376 sides: margin ≤ 1e-12; class A: one φ₂ zero at most, Σ/scale ≥ −1e-12 there, margin place at it; P and B: margin < −1e-9; q < 0 and the sign of ℓ₁ on A and B | `margin-sigma` | the monomial −2F′⁴η² of Σ with −1.99 in the margin code |
| `routes_z2` | route C on the 90 class A sides: zero counts and places against A within 1e-8, \|Σ\|/scale ≤ 1e-12 | `crate-phi2` | route C's φ₂ with 2(1 + 10⁻⁶) |
| `sample_n0` (A4) | Theorem 1 without its proof: max Σ/scale ≤ 1e-9 over the real roots F″ of N = 0 at 200000 random (η, F, F′), at least 100 roots above −1e-3 | `samp-sig` | #374's SIGMA_BAD in place of Σ |

Each control ran once (`record/ctl_NAME.log`), with all 8 checks and the member checks on a control subset of 12 route A sides (4 P, 6 A, 2 B)
and 4 route C sides. All 9 exit 1:

| control | failed | the computed effect |
|---|---|---|
| `id-l2` | `ident` | (I2) leaves terms |
| `ineq-sq` | `ineq` | the second square is no longer an identity |
| `z2-q` | `zeros` | the shifted Z₂ is not on N = 0 |
| `lead-a2` | `lead0` | a₃ = g(4f²g² + f² + 2g²)/(6f²(f² − 1)), and ℓ₁'s η³ coefficient is no longer 2fg/(f² − 1) |
| `margin-grid` | `planted_tangent` | the 1.02 grid reads −5.9e-6 at 3.4e-3 from the planted zero. It reads −5.3e-6 on the near miss whose true maximum is +6.9e-7 |
| `phi2-loc` | `planted_phi2` | 1.1e-4 off the exact zero |
| `margin-sigma` | `members_A`, `planted_tangent` | margins up to +8.4e-4 on the class A control sides. The planted check shares the margin code |
| `crate-phi2` | `routes_z2` | route C's zeros move by up to 2.9e-7 from route A's on 3 of the 4 sides |
| `samp-sig` | `sample_n0` | max SIGMA_BAD/scale = 1.00 at the sampled roots |

The checks of record (`record/checks_02.log`, equal to the first part of `sigma_sign422_output.txt`): 8 of 9 pass, exit 1, with `members_A` failing as
described in §4. `checks_01.log` is the same run before `sample_n0` was added (amendment A4); its 8 check lines equal those of `checks_02.log`.
`sample_n0` reaches the boundary: 51156 roots have Σ/scale > −1e-3, and its maximum, at (η, F, F′, F″) = (0.9329, 22.43, −8.957, −0.6654), has
ηF′/F = −0.3725, which is s₂ at that η: a point near Z₂. Compute: route A 1080 s over 376 sides, route C 227 s over 90 sides, checks 1 min, controls about 1 min each. All ran on the Mac
at nice 10, at most 2 processes.

## 6. What is proved, and what is assumed

Checked symbolically (sympy, exact): `ident`, `ineq`, `zeros`, `lead0`. Proved by hand from them: Theorem 1, the Proposition, Lemmas A–C,
Theorem 2. Numerical evidence: every flow, every margin, every zero of φ₂, the classes of the ends, and `sample_n0`. The hand proofs have not had
an independent review.

Theorem 2 assumes the member is the analytic family of #185 §3 (F real-analytic near 0 with F″(0) = −g²/f), defines J as in #374 Lemma 2, and uses
the symmetries of N. Theorem 1 assumes only N = 8 det(ρ²R₃) of #374 (`NCON`, equal to det_classify's N by #374's `geom`) and Σ = 4hS₁₁ of #374's
pair. The pair is #172's; Σ and N are taken as given (#65's lemma, #159).

Not covered: (1) whether η_z exists on class A members whose J ends before φ₂ < 0. None of the 90 sides is such a member; Theorem 2 gives the test.
(2) Past the end of J: past an a₃ → 0 end (#420), past |η| = 200 (#421). Theorem 1 holds there too, but Theorem 2's steps use J.
(3) The F(0) = ±1 families and the even solution (#349). Theorem 1 covers any real solution, but the start of Theorem 2 (Lemma C) does not.
(4) What S = O₊ + O₋ does at η_z. L₁ = (S₀₁/S₁₁, 1, 0) has a pole where S₁₁ = 0 (#374 §1), so S may have a pole of even order there. #374's
`S_scan` classifies only sign changes and would not see it. On one side, (0.5, −1) plus, S at 40 digits on the crate's states is −173.54 at
η_z(1 ± 10⁻⁶) and −175.8, −171.4 at η_z(1 ± 10⁻²): finite, with no pole (`dev/S_near_z_dev.log`). The other 89 sides are not tested.

## 7. Proposed text for `conical_degeneration.md` (not applied)

#374's recommended task 3 is in its closing comment, not in the note. The note's cells that it changes:

1. **Answer**, first paragraph: replace "F′ = 0 and S₁₁ = 0 (so w² ≤ 0) occur on none of the 376 member-sides before it." with "F′ = 0 occurs at
   no point of a member's real-analytic interval (it forces ∂N/∂F″ = 0), w² < 0 occurs at no real point of N = 0, and S₁₁ = 0 occurs only as a
   tangential zero (w² = 0, no sign change), once on each of the 90 F → 0 sides and on no other side ([`sigma_sign422.md`](sigma_sign422.md), #422)."
2. **Answer table**, row "first η > 0 and η < 0 where a member degenerates": in the answer cell replace "F′ = 0 and S₁₁ = 0 never occur before it" with
   "F′ = 0 and w² < 0 never occur (#422, **proved**); S₁₁ = 0 occurs once before the end on each F → 0 side, as a zero of even order of Σ at the zero of
   φ₂ = ηF′/F + 2/((η² + 1)(η² + 2)) (#422: **proved** for the class, located on the 90 sides by two routes), and on no other side (**proved**)".
   In the status cell add "; the sign of Σ **proved** (#422)".
3. **Answer table**, row "where F′ = 0 can occur": replace the answer cell with "at no point of a member's real-analytic interval: N(η, F, 0, F″) =
   a₃F″³, so N = 0 gives a₃F″ = 0 and ∂N/∂F″ = 3a₃F″² = 0 (#422 Lemma A); Σ = −(FF″η)² there". The status stays **checked symbolically**, with
   **proved** for the consequence.
4. **§6 Not covered**, item (3): replace "a tangential zero of Σ (a double zero without a sign change) or of F′ between grid points: … (the planted
   window of Σ ≥ 0 is 0.021 wide at η = 0.1)" with "a tangential zero of Σ or of F′: settled by #422 ([`sigma_sign422.md`](sigma_sign422.md)). F′ has
   no zero on J, Σ ≤ 0 at every real point of N = 0, and Σ vanishes on J only at the zero of φ₂ on a side with F(0)F′(0)η < 0 near 0 and |F(0)| < 1:
   once on each of the 90 F → 0 sides, located there by two routes to 1.5e-13".
5. **Recommended task 3** (in #374's closing comment, for the record): "Done in #422. Σ ≤ 0 on N = 0 (**proved**). Σ < 0 on the whole interval
   except one tangential zero on each side with |F(0)| < 1 and F(0)F′(0)η < 0, which every F → 0 end has (**proved**). The margin is reported
   for all 376 sides, and a planted tangential zero is detected."
6. The row "S nonzero before η_a except at isolated points" needs no change for (0.5, −1), where S is finite through η_z. The other 89 F → 0
   sides are not tested (§6 (4)).

## 8. Record

Raw folder `I422-mac` of negative-mass-raw. Its README holds the criteria, written before any member run, with amendments A1–A4 (the planted
shift, the sample window, the near miss, `sample_n0`) and the scratch runs before them. `dev/` holds the first `planted_tangent` run (failed on the near miss's
sign, A3). `record/` holds the route A records `A_plus.jsonl`, `A_minus.jsonl` and route C's `C.jsonl`, the run logs, `run_record.sh`, the checks of
record `checks_02.log` (and `checks_01.log`, before `sample_n0`, A4) and the controls `ctl_*.log`.

From the repository root, in the environment of [`setup.md`](../../setup.md), after `cargo build --release -j 2` in `notes/warp/conical_global`:

    python3 notes/warp/sigma_sign422.py --run-a=plus --out=A_plus.jsonl       # 188 sides, about 5 min, resumable (--part=k/n splits)
    python3 notes/warp/sigma_sign422.py --run-a=minus --out=A_minus.jsonl
    python3 notes/warp/sigma_sign422.py --run-c --out=C.jsonl                 # the 90 class A sides, about 3 min
    python3 notes/warp/sigma_sign422.py --records=A_plus.jsonl,A_minus.jsonl --crecords=C.jsonl    # all checks, about 1 min
    python3 notes/warp/sigma_sign422.py --mutate=NAME                         # one control (member checks on 12 + 4 sides, about 1 min)

*Review (#581, [`review_sigma422.md`](review_sigma422.md)):* every step of Theorem 1, Lemmas A–C, the zero surfaces and Theorem 2
is confirmed (29 steps), with no error and no gap in the logic; both identities and both sum-of-squares identities were rederived
from a separately computed Ricci tensor with residual 0. Eleven hypotheses are used but not listed in §6; none is false. Two
matter: Σ is real-analytic along J (needed for "zero of even order"), and η_z exists on a side only given an F → 0 end, which is
#374's numerical evidence. The N_q values quoted here are ∂(η⁴N)/∂q, not ∂N/∂q. On N = 0, S₀₁² = S₀₀S₁₁ keeps the null covectors
finite at η_z, which bears on §6 item (4) (a remark, not a proof that S is finite).
