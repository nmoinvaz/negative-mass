# #109: the overlap lower bound behind statement D

Notation and setting are those of [RESULTS.md](RESULTS.md) §1 and [dg_proof/RESULTS.md](../dg_proof/RESULTS.md): units
|M| = 1, f = 1 + 2/r, x = r − 2 ln(1 + r/2), c = (l+2)(l−1), ε = 1/c, ρ = c·r, ω = ω_l = c(c+2)/12, r_s = 6/c.
Ĥ = −∂ₓ² + V̂ on L²((0, ∞), dx). ψ₀ = χ/(cr − 6), g = ψ₀′/ψ₀ (′ = d/dx), and V is the static Zerilli potential
(dg_proof §4.2), V/c⁴ = 8(2+ερ)N_Z/(ρ⁴(ρ−6)²), N_Z = (1+2ε)ρ³/8 − 3ρ²/4 + 9ρ/2 − 9. Status words follow AGENTS.md.

The overlap is a_l = ⟨ψ_l, h⟩ for data h ≥ 0 supported in [x₁, ∞). #3 calls the data g; here g is ψ₀′/ψ₀.

## 0. Result

| # | statement | status |
|---|---|---|
| O | for every l ≥ 2 with x₁ ≥ x_neg(l): ln a_l ≥ −½ ln(x_e + 1/(2ω)) − ω(x₁ − x_s) − C_l + ln ∫h e^{−Q₁(x−x₁)} dx | *proved*, given the facts of §1 (Theorem 4 among them) |
| S | Lemma S, S′: an explicit, computable majorant of sup_{[z,∞)} V̂ from V alone | *proved*; symbolic steps *checked symbolically* |
| P | sup_{x≥x₁} V̂_l ≤ P(l) = 16(l²+l)(2+s)/s³ + 16/x₁², s = √(2x₁), for every l with c·s ≥ 12 | *proved* |
| U | for l ≥ L₀ and c·r(x₁) ≥ ρ_e(L₀): ln a_l ≥ −ωx₁ − ½ ln ω − K(L₀) + ln(ω∫h e^{−Q₁(x−x₁)}dx), K(6) = 5.972, K(1000) = 3.788 | *proved*, K(L₀) *certified* |
| D | a_l ≥ e^{−ω(x₁+δ)} for every l ≥ L(δ), with L(δ) explicit (CA1 data: L = 15, 12, 10, 9, 8 at δ/x₁ = 0.1, 0.25, 0.5, 1, 2) | *proved*, L(δ) *certified* |
| G | for unit data, ω(t − x₁) − ½ ln ω − K − ln 2 + ln(ωD) ≤ ln G_l(t) and G_l(t) ≤ e^{ω(t − x₁ + x_e)} + 1 | *proved* |
| N | data Σ e^{−l²}h Y_{l0}, h smooth, h ≥ 0, inf supp h = x₁: no solution in C([0, t]; 𝓗^{−s}) for any t > x₁, any s | *proved* |
| CA1 | the per-l bound holds at every CA1 row it covers (l = 8..40), 3.40 to 3.53 nats below the true ln a_l | *certified* bound, real overlaps *numerical evidence* (mp quadrature) |

Not covered: the rows l = 2, 4 of CA1, where x₁ = 0.02 lies left of x_neg(l) (§6). Not proved: that m_l = −ln a_l/ω_l
approaches x₁ *from above*, and the value of the O(1) in ln a_l = −ωx₁ − ½ ln ω + O(1) (§8).

## 1. Facts used

From dg_proof (status there in brackets):
- Theorem 1 and L2–L4, L6 [*proved*; L2–L4 and L6 reviewed in #142]: −ω² is the only negative eigenvalue, simple, with
  eigenfunction Ψ̂ ∈ D(Ĥ), smooth on (0, ∞), ~ r³ at 0; Ĥ is limit point at both ends.
- (Z) ψ₀,ₓₓ = Vψ₀ (Lemma A(ii)) [*proved*, reviewed #138], so g′ = V − g² on (x_s, ∞), and V̂ = 2g² − V there (§4.2).
  Lemmas S, S′, E and Proposition P also need g = ψ₀′/ψ₀ finite on (x_s, ∞), that is χ > 0 (Lemma A(iii), *proved*); #574's
  review found this listing gap, added here by the coordinator.
- P1, P2 [*proved*, reviewed #104]: V > 0 and V_x < 0 on (r_s, ∞).
- §3 [*proved*; T1, T2 reviewed in #138]: g = −κ_c > 0 on (r_*, ∞).
- Theorem 3 [*proved*, reviewed #104]: V̂ < 0 on [r_*, r_neg), V̂ > 0 on (r_neg, ∞).
- **Theorem 4 [*proved*, independently reviewed in #571]: V̂ > 0 on (0, r_low), V̂ < 0 on (r_low, r_*], r_s < r_low.**
  For l = 2..100 the same sign pattern is also the exact count of `shape105_sturm.py` (no zero of V̂ on (0, r_s], one in
  (r_s, r_*), one beyond). So every per-l number below (l ≤ 40) rests on those exact counts, and only the all-l statements
  rest on the hand proof of Theorem 4.
- §4.3–4.5 [*certified*, reviewed #104]: c·r_* decreases strictly in l from 9.115122 (l = 2), so c·r_* ≤ 9.1152; c·r_neg
  decreases strictly to ρ_neg = 9.635989442…, so 9.6359 ≤ c·r_neg(l) ≤ c·r_neg(L₀) for l ≥ L₀; for l ≥ 500,
  c·r_neg − ρ_neg ≤ 6.101/c (Theorem M).
- The sign identity sign V̂ = sign Ψ on ρ > 6, Ψ = ρ²(2+ερ)N² − 4N_Z X² (§4.2, `vhat_structure.py`).

Normalisation: ψ_l = Ψ̂/‖Ψ̂‖ in L²(dx), with the sign that makes it positive near 0 (Ψ̂ = (2ᵏk²/192)r³ + … > 0, L6).
Write w = −ψ′/ψ and P = V̂ + ω², so ψ″ = Pψ and **w′ = w² − P** (S1). x_s = x(r_s), x_low = x(r_low),
x_* = x(r_*), x_neg = x(r_neg), and ψ_max = max ψ.

Standard results used: comparison for scalar first-order ODEs (Hartman, *Ordinary Differential Equations*, SIAM Classics
in Applied Mathematics 38, 2002, Ch. III; the section number is *(unverified)*), and the positivity of a ground state
(the argument is given in Lemma G; see also Lieb–Loss, *Analysis*, 2nd ed., AMS GSM 14, 2001, Ch. 11, *(unverified)* for
the theorem number). The method is the classical Riccati form of a WKB/Agmon comparison; Agmon's *Lectures on Exponential
Decay of Solutions of Second-Order Elliptic Equations* (Princeton Mathematical Notes 29, 1982) is the standard source for
the upper (decay) side. Nothing here is claimed to be new.

## 2. Lemmas

**Lemma G (shape of ψ).** For every l ≥ 2:
1. ψ > 0 on (0, ∞).
2. ψ is strictly increasing on (0, x_low]. (Theorem 4.)
3. w ≥ ω on [x_neg, ∞). Hence ψ(x + s) ≤ ψ(x)e^{−ωs} for x ≥ x_neg, s ≥ 0, and ∫_{x_e}^∞ ψ² ≤ ψ(x_e)²/(2ω) for x_e ≥ x_neg.
4. The maximum point x_m lies in (x_low, x_neg), and **ψ_max² ≥ 1/(x_e + 1/(2ω))** for every x_e ≥ x_neg.

*Proof.*
1. ψ minimises q[u]/‖u‖² (Theorem 1: −ω² is the bottom of the spectrum). |ψ| is in the form domain with q[|ψ|] = q[ψ], so
   |ψ| is a minimiser, hence an eigenfunction for −ω², so it solves the ODE and is C¹. If ψ(x₀) = 0 with x₀ > 0, then |ψ|
   has a minimum 0 at x₀, so |ψ|′(x₀) = 0 and |ψ| ≡ 0 by uniqueness for the ODE. So ψ has no zero, and ψ > 0 by the sign
   choice. (For l ≤ 40 this is also `check_modes.py` F: Π and χ/r have no positive root.)
2. Near 0, ψ ~ x^{3/2}, so ψ′ > 0. On (0, x_low), P > 0. At a first zero x_c ≤ x_low of ψ′, ψ″(x_c) = P(x_c)ψ(x_c) > 0, which
   is impossible after ψ′ > 0 on (0, x_c). So ψ′ > 0 on (0, x_low].
3. Let z₀ ≥ x_neg. On [z₀, ∞), V̂ ≥ 0 (Theorem 3), so w′ ≤ w² − ω². If w(z₀) < ω, the solution W of W′ = W² − ω², W(z₀) =
   w(z₀) tends to −ω, and w ≤ W (comparison), so w < −ω/2 eventually and ψ grows exponentially, against ψ ∈ L². So w ≥ ω.
   Integrating, ψ(x+s) ≤ ψ(x)e^{−ωs}, and ∫_{x_e}^∞ψ² ≤ ψ(x_e)²∫₀^∞e^{−2ωs}ds.
4. By 2 and 3, ψ increases on (0, x_low] and decreases on [x_neg, ∞), so x_m ∈ (x_low, x_neg). Then
   1 = ∫₀^{x_e}ψ² + ∫_{x_e}^∞ψ² ≤ ψ_max²x_e + ψ_max²/(2ω). ∎

**Lemma R (Riccati upper comparison).** Let R(z) = sup_{x≥z} V̂(x)⁺ (finite for z > 0, since V̂ → 0 at ∞) and
Q(z) = √(ω² + R(z)). Then **w(z) ≤ Q(z) for every z > 0.** R and Q are non-increasing.

*Proof.* On [z, ∞), P ≤ Q(z)², so w′ ≥ w² − Q(z)². If w(z) > Q(z), the solution of W′ = W² − Q(z)² from W(z) = w(z) is
Q(z)coth(Q(z)(x* − x)) and blows up at a finite x* > z, and w ≥ W (comparison) would blow up there too. But w = −ψ′/ψ is
continuous on (0, ∞) because ψ > 0 (Lemma G.1). ∎

So for x₁ ≥ x_m, ln ψ(x₁) = ln ψ_max − ∫_{x_m}^{x₁}w ≥ ln ψ_max − ∫_{x_low}^{x₁}Q (Q ≥ 0, x_m > x_low), and on
[x_low, x_neg], V̂ ≤ 0 (Theorems 3, 4), so R(z) = R(x_neg) there.

**Lemma S (staircase).** Let x_s < y₀ < y₁ < … < y_N, a_k ≥ √V(y_k), d_k ≤ y_{k+1} − y_k, and
G₁ = a₀coth(a₀d₀), G_{k+1} = Φ(a_k, d_k, G_k), Φ(a, d, G) = a(qe^{2ad} + 1)/(qe^{2ad} − 1), q = (G + a)/(G − a), and
suppose a_k < G_k for k ≥ 1 (it holds for a_k = √V(y_k), since G_k > a_{k−1} ≥ √V(y_{k−1}) > √V(y_k); the code checks it
for the rounded a_k). Then G_k decreases in k and **sup_{x ≥ y_k} g(x) ≤ G_k** for 1 ≤ k ≤ N.

*Proof.* Φ(a, ·, G) is the solution of Y′ = a² − Y², Y(0) = G; q = 1 gives the solution a·coth(at) that starts at +∞ (S2).
For G > a it decreases in t, increases in G and stays above a (S2). On step k, V ≤ V(y_k) ≤ a_k² (P2), so g′ ≤ a_k² − g²
there and g ≤ Y on the step (comparison; on step 0 against the solution from +∞, which dominates any finite g(y₀)). So g ≤ G_k
on step k and g(y_{k+1}) ≤ Y(d_k) ≤ G_{k+1}. Since G_{k+1} > a_k ≥ √V(y_{k+1}) ≥ √V on [y_{k+1}, ∞), the same argument on
[y_N, ∞) with V ≤ V(y_N) gives g ≤ G_N there. Induction gives the claim, and G_{k+1} < G_k. ∎

**Lemma S′.** If moreover y_k ≥ x_*, then sup_{x≥y_k} V̂ ≤ R_k := max(max_{k≤j<N}[2G_j² − V(y_{j+1})], 2G_N²).

*Proof.* On [x_*, ∞), g > 0 (§3), V̂ = 2g² − V, and on step j, g ≤ G_j and V ≥ V(y_{j+1}) (P2); beyond y_N, V̂ ≤ 2g² ≤ 2G_N². ∎

**Lemma E (closed form).** For x_s < y < z with z ≥ x_*: sup_{x≥z} g ≤ √V(y)·coth(√V(y)(z − y)) ≤ √V(y) + 1/(z − y), so
sup_{x≥z} V̂ ≤ 2(√V(y) + 1/(z − y))². Also V ≤ V⁺ := c²(c+2)(2+r)/(r(cr − 6)²) on r > r_s, and V⁺ decreases in r.

*Proof.* For x ≥ z put y′ = y + (x − z) ≥ y. The frozen comparison of Lemma S on [y′, x] gives g(x) ≤ a′coth(a′(z − y)),
a′ = √V(y′) ≤ √V(y), and u·coth u increases (S3), so a·coth(ad) increases in a. coth u ≤ 1 + 1/u (S3). V ≤ V⁺ is
N_Z ≤ (1+2ε)ρ³/8 (S5); V⁺ decreasing is S7. ∎

## 3. Theorem O

**Theorem O.** Let l ≥ 2, x_e ≥ x_neg, x₁ ≥ x_e, h ≥ 0 in L² with supp h ⊂ [x₁, ∞), and Q, R as in Lemma R. Then

  ln a_l ≥ −½ ln(x_e + 1/(2ω)) − ω(x₁ − x_s) − C_l + ln D,
  C_l = (Q(x_neg) − ω)(x_e − x_s) + ∫_{x_neg}^{x₁}(Q − ω) dz,  D = ∫ h(x) e^{−Q(x₁)(x − x₁)} dx.

*Proof.* a_l = ∫ψh (h vanishes left of x₁), and for x ≥ x₁, ψ(x) ≥ ψ(x₁)e^{−Q(x₁)(x−x₁)} (Lemma R, Q non-increasing), so
a_l ≥ ψ(x₁)D. By Lemma R and the remark after it, ln ψ(x₁) ≥ ln ψ_max − ω(x₁ − x_low) − ∫_{x_low}^{x₁}(Q − ω). Here
x_low > x_s (Theorem 4), and ∫_{x_low}^{x₁}(Q − ω) ≤ C_l since Q = Q(x_neg) on [x_low, x_neg] and x_neg − x_low ≤ x_e − x_s.
Lemma G.4 bounds ψ_max. ∎

C_l is bounded with Lemmas S, S′: R(z) ≤ R_k on [y_k, y_{k+1}] (R non-increasing), Q(x_neg) ≤ √(ω² + R_{k₀}) for any grid
point y_{k₀} ∈ [x_*, x_neg], and Q(x₁) ≤ √(ω² + R_k) for the last grid point y_k ≤ x₁. In hat units (R̂ = R/c⁴, ω̂ = ω/c²,
lengths c²·Δx) the cost is Σ(√(ω̂² + R̂_k) − ω̂)c²Δx_k, an upper Riemann sum. The algebra
−½ ln(x_e + 1/(2ω)) − ω(x₁ − x_s) − C + ln D = −ωx₁ − ½ ln ω − K + ln(ωD), K = ½ ln(ωx_e + ½) − ωx_s + C, is S12.

## 4. Proposition P

**Proposition P.** Let x₁ > 0, s = √(2x₁) and l with c(l)·s ≥ 12. Then

  sup_{x≥x₁} V̂_l ≤ P(l) = 16(l² + l)(2 + s)/s³ + 16/x₁².

*Proof.* Lemma E with z = x₁, y = x₁/2. r(x₁/2) ≥ s since x ≤ r²/4 (S8), so y > x_s and z > x_* (c·s ≥ 12 > 9.1152).
V(y) ≤ V⁺(s) ≤ 4(c+2)(2+s)/s³ (cs − 6 ≥ cs/2), 1/(z − y) = 2/x₁, and 2(√A + B)² ≤ 4A + 4B². c + 2 = l² + l. (S11) ∎

L₀ = min{l : c(l)s ≥ 12}; at x₁ = 0.02 (s = 0.2) it is 8. P(l) is 16 to 41 times the sup at l = 8..40 (U4). For
2 ≤ l < L₀ the sup is still finite and Lemmas S, S′ bound it for each l whenever x₁ ≥ x_* (the per-l tables use this);
for x₁ < x_* Lemma E does not apply, since g < 0 on (r_s, r_*) and ψ₀ has its pole at r_s.

P(l) enters only through Q(x₁) ≤ ω + P(l)/(2ω), the decay rate past x₁. The overlap bound needs the decay from x_m to x₁ as
well, which is where Lemmas S and S′ are used: a polynomial bound on {x ≥ x₁} alone does not control ψ(x₁) (#3 §4 argued
only that part).

## 5. Uniform constant, the δ-form and the growth

**Corollary U.** Let L₀ ≥ 2, ε₀ = 1/c(L₀), and ρ_e(L₀) ≥ c·r_neg(L₀) (so ρ_e ≥ c·r_neg(l) for l ≥ L₀). For every l ≥ L₀
with c(l)·r(x₁) ≥ ρ_e(L₀) and h as in Theorem O,

  ln a_l ≥ −ωx₁ − ½ ln ω − K(L₀) + ln(ω D),  D = ∫ h(x)e^{−Q₁(x−x₁)}dx,  Q₁² = ω² + R₁,

with R₁ any bound of sup_{x≥x₁} V̂, for example P(l), and

  K(L₀) = ½ ln((1+2ε₀)ρ_e²/48 + ½) − 3(1+2ε₀)/(4(1+3ε₀)) + Ĉ_hump + Ĉ_steps + T.

Ĉ_hump and Ĉ_steps are Lemma S, S′ on ρ_k = 6.5·1.002^k up to ρ_T = 2000 with a_k = √V(ρ_k, ε₀), step lengths
(ρ_{k+1}² − ρ_k²)/(2(2 + ε₀ρ_{k+1})) and V(ρ, 0) as the lower bound in S′, lengths (ρ_{k+1}² − ρ_k²)/4 in the sum and
ω̂ ≥ 1/12; T = 12(1+t)/(θ²(θρ_T − 6)) + 48(1 + 1/t)(1/ρ_T² + ε₀/ρ_T)/(1 − θ²)² (θ = 0.9, t = 1.5) is the tail beyond ρ_T from
Lemma E with y at θρ.

*Proof.* V/c⁴ increases in ε at fixed ρ (S6), c²dx/dρ = ρ/(2 + ερ) (S8), Φ increases in a and decreases in d, and
√(ω̂² + R̂) − ω̂ decreases in ω̂ (S9), so every term is the worst case over ε ∈ (0, ε₀]. ωx_e ≤ (1+2ε)ρ_e²/48 and
ωx_s ≥ 3(1+2ε)/(4(1+3ε)) (S8, S9). The tail integrals are S10. ∎

| L₀ | ρ_e(L₀) | R(x_neg)/ω² ≤ | Ĉ_hump | Ĉ_steps | T | K(L₀) |
|---|---|---|---|---|---|---|
| 6 | 9.776720 | 5.672 | 2.048 | 4.132 | 0.049 | 5.972 |
| 8 | 9.717680 | 5.132 | 1.843 | 3.403 | 0.037 | 5.006 |
| 12 | 9.673580 | 4.752 | 1.697 | 2.898 | 0.028 | 4.331 |
| 24 | 9.645770 | 4.522 | 1.609 | 2.596 | 0.023 | 3.926 |
| 40 | 9.639560 | 4.472 | 1.590 | 2.530 | 0.022 | 3.838 |
| 100 | 9.636590 | 4.448 | 1.581 | 2.499 | 0.021 | 3.796 |
| 1000 | 9.635996 | 4.443 | 1.579 | 2.493 | 0.021 | 3.788 |

(`overlap109_uniform_output.txt` U1; ρ_e exact signs for L₀ ≤ 100, Theorem M for L₀ = 1000.) The per-l K_l of the same
construction with the exact ε is 3.967 at l = 6 and 3.793 at l = 40, below K(6) at every l = 6..40 (U2). K(L₀) is larger
than K_l because each ingredient is taken at its own worst ε: Lemma S with V and the step lengths at ε₀, S′ with V at
ε = 0, the cost sum with the lengths at ε = 0, and ω̂ at its floor 1/12. The column R(x_neg)/ω² is 144R̂(x_neg), relative
to that floor.

**Corollary D (the δ-form).** Let h ≥ 0 be supported in [x₁, ∞) with H_η = ∫_{x₁}^{x₁+η}h > 0 for some η ∈ (0, δ]. Then
D ≥ e^{−Q₁η}H_η with Q₁ ≤ ω + P(l)/(2ω), and **a_l ≥ e^{−ω(x₁+δ)}** for every l ≥ L₀ with c·r(x₁) ≥ ρ_e(L₀),
c·√(2x₁) ≥ 12 and

  ω(δ − η) + ½ ln ω ≥ K(L₀) + P(l)η/(2ω) + ln(1/H_η).

P(l)/ω → 0, so the right side stays bounded, while the left side grows like l⁴ (η < δ) or 2 ln l (η = δ). So the condition
holds for all l ≥ some explicit L(δ). For the CA1 indicator (h = 1 on [0.02, 0.05]) the sharper form
ωδ ≥ ½ ln ω + K + ½ ln(1 + P/ω²) − ln(1 − e^{−0.03ω}) is used (D = (1 − e^{−0.03Q₁})/Q₁), with the smallest tabulated
K(L₀), L₀ ≤ l, in interval arithmetic for l = 8..10⁴. Beyond 10⁴ the right side is < ½ ln ω + 6.01 (K ≤ K(6) < 6,
P/ω² < 10⁻²), ωδ − ½ ln ω increases in ω for ω > 1/(2δ), and at l = 10⁴, ωδ > 10¹² for δ ≥ 0.002.

| δ/x₁ | 0.1 | 0.25 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| L(δ), proved | 15 | 12 | 10 | 9 | 8 |
| first l ≥ 6 where the real a_l satisfies it | 12 | 9 | 7 | 6 | 6 |

(U5; no real overlap violates the statement in [L(δ), 40].)

**Upper bound.** For x₁ ≥ x_e ≥ x_neg, Lemma G.3 gives ∫_{x₁}^∞ψ² ≤ e^{−2ω(x₁−x_e)}, so a_l ≤ ‖h‖e^{−ω(x₁ − x_e)}
(*proved*). With Corollary U: −ωx_e − ln‖h‖ ≤ ω(m_l − x₁) ≤ ½ ln ω + K − ln(ωD). So for fixed h with inf supp h = x₁,
**m_l → x₁** (ln D = o(ω), below), and **m_l − x₁ = O(ln ω/ω)** when h ≥ h₀ > 0 on some [x₁, x₁ + η₀] (then
ωD ≥ h₀(1 − e^{−Q₁η₀})ω/Q₁ → h₀). That m_l > x₁ (from above) is not proved.

**Corollary G (growth).** For unit h as above and data (h, 0), the spectral bracket of #3 (Theorem A's decomposition)
a_l cosh ωt ≤ G_l(t) ≤ √(a_l²cosh²ωt + 1) gives

  ln G_l(t) ≥ ω(t − x₁) − ½ ln ω − K − ln 2 + ln(ωD),  G_l(t) ≤ e^{ω(t − x₁ + x_e)} + 1.

If inf supp h = x₁, then H_η > 0 for every η > 0, so ln D ≥ −Q₁η + ln H_η gives ln D = o(ω); hence for t > x₁,
ln G_l(t) ≥ ω(t − x₁) − o(ω) and G_l(t) → ∞ as l → ∞. The onset m_l = −ln a_l/ω lies in
[x₁ − x_e, x₁ + (½ ln ω + K − ln(ωD))/ω], with ωx_e ≤ (1+2ε)ρ_e²/48 ≤ 2.1 for l ≥ 6. For a smooth bump vanishing to all
orders at x₁, −ln(ωD) grows with ω (the O(√ω) edge offset of #3 CA2), which is why Corollary D is stated with H_η.

**Corollary N (non-existence after x₁).** Let h ≥ 0 be smooth with compact support and inf supp h = x₁ > 0, and
u₀ = Σ_{l≥2} e^{−l²}h Y_{l0}, v₀ = 0 (in every 𝓗^s, since ‖u₀‖_s² = Σ(1+L_l)^s e^{−2l²}‖h‖²). For every t > x₁ and every
s there is no weak solution u ∈ C([0, t]; 𝓗^{−s}).

*Proof.* As B3 of #3: y(τ) = ⟨u(τ), ψ_lY_{l0}⟩ solves y″ = ω²y, y(0) = e^{−l²}a_l, y′(0) = 0, so y(t) = e^{−l²}a_l cosh ωt,
while |y(t)| ≤ ‖u(t)‖_{−s}(1+L_l)^{s/2}. Take δ = (t − x₁)/2 and η = δ in Corollary D (H_η > 0; L₀ = 6, and c(l)r(x₁) ≥
ρ_e(6) and c(l)√(2x₁) ≥ 12 for large l): for l ≥ L(δ), y(t) ≥ ½e^{−l² + ω_l(t − x₁ − δ)}, which is not O((1+l)^p) since
ω_l ~ l⁴/12. ∎ (*proved*, given Corollary D.)

## 6. Check against #3's CA1

`overlap109_bound.py` evaluates Theorem O for each l = 6..40 with Lemmas S, S′ on the exact V of that l (grid ratio
1.002 from ρ = 6.5, x_e certified by the exact sign of Ψ at ρ_e > 9.1152, Q(x₁) from S′), in interval arithmetic, and
compares with the CA1 overlaps recomputed by causal.py's code path (equal to `causal_output.txt` to ≤ 4.7·10⁻⁷ in m_l at
its eight rows). B_l = −bound − ωx₁ is the proved upper bound of ω(m_l − x₁).

| l | ω_l | ½ ln ω_l | ω(m_l − x₁), CA1 | B_l, proved | gap | m_l/x₁ − 1 | proved bound on it |
|---|---|---|---|---|---|---|---|
| 8 | 420 | 3.020 | 2.794 | 6.324 | 3.53 | 0.333 | 0.753 |
| 12 | 2002 | 3.801 | 3.950 | 7.408 | 3.46 | 0.0987 | 0.185 |
| 16 | 6120 | 4.360 | 4.616 | 8.051 | 3.43 | 0.0377 | 0.0658 |
| 24 | 29900 | 5.153 | 5.476 | 8.893 | 3.42 | 0.00916 | 0.0149 |
| 32 | 92752 | 5.719 | 6.075 | 9.473 | 3.40 | 0.00327 | 0.00511 |
| 40 | 223860 | 6.159 | 6.488 | 9.920 | 3.43 | 0.00145 | 0.00222 |

- The bound holds at every covered row, and at every l = 6..40 (B4). Its gap to the true value is 3.40 to 3.65 nats at
  every l = 6..40, so the bound reproduces the form ln a_l = −ωx₁ − ½ ln ω + O(1) of #3 with a constant about 3.4 too large.
- #3's own statement, ω(m_l − x₁) ≤ ln ω, follows from the proved bound for l ≥ 11 and not for l = 6..10 (table in the
  output).
- With the uniform K(6) instead of the per-l constant the gap is 5.6 to 7.3 nats (U3).
- **Rows l = 2 and 4 are not covered.** At x₁ = 0.02, c·r(x₁) = 1.19 and 5.33 lie left of c·r_neg ≈ 10.70 and 9.94, so
  x₁ < x_neg and Theorem O does not apply (l = 2..5; B1). Part of the support then lies left of the mode's maximum, and the
  rightward comparison from x_m does not reach it; a leftward comparison would be needed (§10). The true values there are
  ω(m_l − x₁) = 7.842, 4.189, 1.470, 0.909 at l = 2..5.
- Where the gap comes from. On the planted ground state with the exact R (PL3–PL5) Theorem O is within 1.34 to 1.39 nats
  of the truth. On the real problem Lemma S′ bounds R(x_neg) by 4.45ω² to 4.86ω² (l = 6..40), while the dense-sample
  maximum of V̂ beyond ρ = 9.6359 is 1.10ω² (`hump` in `overlap109_bound_output.txt`). The likely source of the extra
  2 nats is this envelope; the split was not measured.

## 7. Checks

From `phase2/ill_posed` (Python 3.14.7, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.4, scipy 1.18.1):

```
OMP_NUM_THREADS=1 ~/Source/negative-mass/.venv/bin/python -u overlap109_symbolic.py > overlap109_symbolic_output.txt
OMP_NUM_THREADS=1 ~/Source/negative-mass/.venv/bin/python -u overlap109_planted.py > overlap109_planted_output.txt
OMP_NUM_THREADS=1 ~/Source/negative-mass/.venv/bin/python -u overlap109_bound.py > overlap109_bound_output.txt
OMP_NUM_THREADS=1 ~/Source/negative-mass/.venv/bin/python -u overlap109_uniform.py > overlap109_uniform_output.txt
OMP_NUM_THREADS=1 ~/Source/negative-mass/.venv/bin/python -u overlap109_mutations.py > overlap109_mutations_output.txt 2>&1
```

Each script exits non-zero on a failed check. `overlap109_mutations.py` runs each script unmutated and once per mutation
(bound and uniform with `--lmax 16`) and exits non-zero unless every unmutated run passes and every mutation fires.
In the first pass (`overlap109_mutations_first_output.txt`) the two `omega` mutations, 0.99ω in the exponent, did not fire:
at l ≤ 16 they move the bound by 0.01ωx₁ ≤ 1.23 nats, less than the gap of 3.4. They were changed to 0.9ω (12.2 nats at
l = 16), which fires; no check was changed.

| script | checks | mutations | time (Mac) |
|---|---|---|---|
| `overlap109_symbolic.py` | S1–S12: Riccati forms, Φ and its monotonicity, coth bounds, V's form, V ≤ V⁺, ∂_εV > 0, V⁺ decreasing, x(r) bounds, ω-monotonicity and ωx_s, tail integrals, P(l), assembly | ric, phi, coth, vz, nz, deps, vplus, xlow, om, tail, P, asm | 5 s |
| `overlap109_planted.py` | PL1–PL2 Lemma S on g = k/x; PL3–PL5 Theorem O on ψ = ξ^{3/2}e^{−ξ}(1+ξ)^{−3} (valid, gap ≤ 4, gap constant in ωx₁) | frozen, restart, noR, loose | 5 s |
| `overlap109_bound.py` | B0 overlaps = CA1; B1 hypothesis x₁ ≥ x_e certified exactly for l ≥ 6; B2 G ≥ g; B3 R ≥ sup V̂; B4 bound ≤ ln a_l; B5 B_l − ½ ln ω ≤ 8 | x1, rneg, frozen, sup, omega, loose | 3.5 min |
| `overlap109_uniform.py` | U1 K(6) ≤ 6; U2 uniform ≥ per-l; U3 Corollary U ≤ ln a_l; U4 P(l) ≥ sup V̂; U5 L(δ) | loose, eps, omega, P, Ldelta | 2.7 min |

The planted controls (PL1–PL5) were written and run before the real-data scripts. Thresholds were written before each run:
PL2's 1.1, PL4's 4 nats, PL5's 1 nat, B5's 8, U1's 6. U1 passed with a margin of 0.03 (K(6) = 5.972); it is reported as
it is, and no threshold was changed.

What the code proves (trusted code `overlap109_lib.py`, mpmath `iv`, Python `fractions`): the per-l constants and the
K(L₀) table, as enclosures; the exact sign of Ψ at each ρ_e; the brackets of r(x₁). It assumes the facts of §1. The
comparison against CA1 (B0, B4, U3, U5) uses the mp quadrature of #3 for a_l, which is *numerical evidence*, not an
enclosure. B2 and B3 compare with float64 g and V̂ from `fastmodes.py`.

Independence: the bound uses only V (the Zerilli potential) and x(r); it never evaluates χ, Π or ψ, except for the
exact sign of Ψ at ρ_e (χ's exact coefficients). The real overlaps come from #3's `modes.py`. The two share `modes.chi_coeffs`
and the facts of §1.

## 8. What is not proved, and discrepancies

- That m_l approaches x₁ from above, and the constant in ln a_l = −ωx₁ − ½ ln ω + O(1): *numerical evidence* (CA1), with
  the proved bracket of §5.
- CA1 rows l = 2, 4: not covered (§6).
- All-l statements rely on the hand proof of Theorem 4 (review pending, #571). For l ≤ 100 its sign pattern is also the
  exact count of `shape105_sturm.py`.
- #3 §4 says the lower bound follows from w ≤ sup √(V̂ + ω²) on x ≥ x₁ with V̂ ≤ poly(l) there. That controls only the
  decay past x₁. The decay from the mode's maximum (x ~ 1/ω) to x₁ needs a bound on V̂ on all of [x_m, x₁], including
  the hump just beyond r_neg (height ~ω²), which is where Lemmas S, S′ come in. This is a gap in the argued step, not an
  error in #3's numbers.
- No number of #3 disagrees with this note.

## 9. Proposed text for RESULTS.md (not applied)

**§0, row D**, replace by:

> | D | after t = x₁ the growth is e^{ω_l(t−x₁)}, onset → x₁ | L²(dx) | overlap bound ln a_l ≥ −ω_l x₁ − ½ ln ω_l − K and the
> growth bracket *proved* for x₁ ≥ x_neg(l), given Theorems 1, 3 and 4 (4: review pending, #571) and the certified c·r_*, c·r_neg
> (`overlap109.md`); approach from above *numerical evidence* |

**§4, "Growth after x₁"**, replace the paragraph after the CA1 table ("so ln a_l = … as in B3.") by:

> so ln a_l = −ω_l x₁ − ½ ln ω_l + O(1). A smooth bump on [0.004, 0.006] at l = 12, 16, 20, 24 has G ≤ 0.78 for t ≤ 0.9x₁
> (G ≤ 1.05 required), the spectral bracket a_l cosh ω_l t ≤ G ≤ √(a_l² cosh² + 1) holds at all 20 times, the slope of ln G
> after 1.5x₁ equals ω_l to 1%, and the onset time −ln a_l/ω_l is 1.16, 1.16, 1.135, 1.106 x₁, decreasing toward x₁.
>
> **Overlap bound** (*proved*, `overlap109.md` Theorem O and Corollary U, given Theorems 1, 3 and 4 of dg_proof (Theorem 4's
> review is pending, #571; for l ≤ 100 its sign pattern is also the exact count of `shape105_sturm.py`) and the certified
> c·r_* ≤ 9.1152, 9.6359 ≤ c·r_neg ≤ c·r_neg(L₀)). Let h ≥ 0 be supported in [x₁, ∞), l ≥ L₀ and x₁ ≥ x(ρ_e(L₀)/c), where
> ρ_e(L₀) ≥ c·r_neg(L₀). Then ln a_l ≥ −ω_l x₁ − ½ ln ω_l − K(L₀) + ln(ω_l ∫h e^{−Q₁(x−x₁)}dx), with Q₁² = ω_l² + P(l),
> P(l) = 16(l²+l)(2+s)/s³ + 16/x₁² ≥ sup_{x≥x₁} V̂_l (s = √(2x₁), c·s ≥ 12), and K(6) = 5.972, K(40) = 3.838,
> K(1000) = 3.788 (*certified*). The proof is a Riccati comparison w = −ψ′/ψ ≤ √(ω² + sup_{[z,∞)} V̂) at every z, from the
> mode's maximum (which lies in (x_low, x_neg)) to x₁; sup V̂ is bounded through g = ψ₀′/ψ₀ by a staircase comparison for
> g′ = V − g². A bound on V̂ on {x ≥ x₁} alone controls only the decay past x₁. Consequences: a_l ≥ e^{−ω_l(x₁+δ)} for l ≥
> L(δ), explicit (L = 15, 12, 10, 9, 8 at δ/x₁ = 0.1, 0.25, 0.5, 1, 2 for the indicator above); a_l ≤ ‖h‖e^{−ω_l(x₁−x_e)};
> and for unit data ω(t−x₁) − ½ ln ω − K − ln 2 + ln(ωD) ≤ ln G_l(t) ≤ ln(e^{ω(t−x₁+x_e)} + 1), so the onset m_l tends to x₁
> when inf supp h = x₁, at the rate O(ln ω/ω) when h is bounded below near x₁. Per l, the bound is 3.40 to 3.65 nats below the CA1 values at every l = 6..40, and gives #3's
> ω(m_l − x₁) ≤ ln ω for l ≥ 11. It does not cover x₁ < x_neg(l) (the rows l = 2, 4 above). That m_l → x₁ from above
> remains *numerical evidence*. With the δ-form, the construction of B3 with e^{−l²}h Y_{l0} gives non-existence for every
> t > x₁ for smooth h ≥ 0 with compact support and inf supp h = x₁ (`overlap109.md` Corollary N).

**§7, bullet "Hypotheses beyond this note"**, replace by:

> - Hypotheses beyond this note. Theorem 1, Theorem 2 and the certified §4 results of dg_proof (independently reviewed in
>   #104) support C, D and E. D's overlap bound (`overlap109.md`) also uses Theorem 4 (dg_proof §4.6, *proved*, independent
>   review pending, #571), through the shape of ψ_l (increasing up to x_low, its maximum in (x_low, x_neg)); for l ≤ 100
>   the same sign pattern is the exact count of `shape105_sturm.py`. A and B use only Theorem 1.

**§10, item 2**, replace by:

> 2. Overlap lower bound (D). Done in `overlap109.md` (#109): ln a_l ≥ −ω_l x₁ − ½ ln ω_l − K, proved for x₁ ≥ x_neg(l) with
>    K certified (5.972 for l ≥ 6, 3.788 for l ≥ 1000) and checked against CA1 for l ≤ 40. Open: the case x₁ < x_neg(l) (a
>    leftward comparison from the maximum), a sharper envelope of V̂ (the bound is 3.4 nats loose, likely mostly from
>    R(x_neg) ≤ 4.45ω² against a sampled 1.10ω²), and m_l > x₁.

**§8 table**, add a row:

> | `overlap109_*.py` | #109: Theorem O per l and uniform, Lemma S, P(l), L(δ), planted controls (`overlap109.md` §7) | see `overlap109_mutations.py` | 7 min (Mac) |

## 10. Follow-ups

1. Independent review of this note (AGENTS.md: computer-assisted proofs get an independent review before they are relied on),
   after #571 reviews Theorem 4.
2. The case x₁ < x_neg(l) (CA1 rows l = 2, 4): a leftward comparison u = ψ′/ψ ≤ S coth(S(z − a)), S² ≥ sup_{[a,z]}(V̂ + ω²),
   needs certified enclosures of V̂ on (0, r_neg), including across r_s (use Ψ/(ρ − 6)², a polynomial).
3. A sharper envelope: replace Lemma S′ near the hump by certified enclosures of V̂ itself for each l (R(x_neg) ≤ 4.45ω²
   against a sampled 1.10ω²). The planted gap of 1.34 to 1.39 nats suggests up to about 2 nats to gain.
4. m_l > x₁ (approach from above). The proved upper bound a_l ≤ ‖h‖e^{−ω(x₁ − x_e)} only gives m_l ≥ x₁ − x_e; the sign of
   m_l − x₁ needs an upper bound on ψ near x₁ sharper by the factor e^{ωx_e}, for instance from a lower bound on w on
   [x_m, x_neg].
