# c₁ from one point of a slice that misses the bifurcation sphere (#303)

Code [c1_off_s.py](c1_off_s.py), output of record [c1_off_s_output.txt](c1_off_s_output.txt), assembled from negative-mass-raw `I303-negative-mass-sprite2/runs`. Builds on #259 ([static_c1.md](static_c1.md)),
#258 ([full_slice.md](full_slice.md)) and #232 ([linear.md](linear.md)). Status words as in AGENTS.md. No sentence here says a result is new (the closest literature, the
Noether-charge reading of Sec. 2, was not searched).

## 1. Design (written before the runs of record)

Machine: a Fly sprite (8 cores, 16 GB), at most 3 processes, `nice -n 10`, one thread each. Python `~/venv/bin/python`. The development runs that precede this section are in the raw folder `dev/`
(`d1.py` the symbolic derivation, `d2.py` a first reading of class G at h = 0.01, `d3.py`, `check_dev1*.log`, `mut_*.log`). They found the formula of Sec. 2 and set the points below; what they changed in
my own first draft of the checks is listed at the end of this section.

**Question.** #259's Θ_gen = −c₁ is constant on V + U = 0 only (time-symmetric slice, δr′ along the slice). On V + U = 2w ≠ 0 the slice is not a Killing time slice and the argument of #259 does not apply.

**Candidate (from the structure of Θ_gen, not assumed).** Θ_gen is, on V + U = 0, the dual-Killing derivative r (V ∂_V + U ∂_U) δr = r s δr′ plus zeroth-order terms. Its covariant extension to a point (V, U),
Π = −VU, ε = −1, chart of #248 (−2e^{−F} dV dU), is

```
Φ = r (V F_V − 1) δr + r (V δr_V + U δr_U) + ε r² V φ_V δφ + r V r_V δF
```

On the slice V = w + s, U = w − s: V δr_V + U δr_U = s δr′ + w n with δr′ = (∂_V − ∂_U) δr and n = (∂_V + ∂_U) δr. The term r w n is the normal-derivative (∂_N) term; it vanishes at w = 0, where Φ is
Θ_gen. The coefficients are those of Θ_gen at w = 0 (a = μP − μ_s = r (Π F_Π − 1)). The claim to test is d_V Φ = d_U Φ = 0 on every solution of the full linearized system, so that c₁ = δr(S) = −Φ at
any point of the domain (Φ(S) = −r_S δr(S) = −δr(S) at c = −1), not only on a slice.

**What the checks must establish.**

| id | what | type | pass rule |
|---|---|---|---|
| S1 | d_V Φ = d_U Φ = 0 modulo the three linearized evolution equations (`linear_derive.py`'s, in Kruskal V, U), both constraints C_VV, C_UU, and the background relations (r_ΠΠ, F_ΠΠ, φ_ΠΠ from the evolution equations; F_Π from constraint against evolution) | sympy | every coefficient of the jet reduces to exactly 0 |
| S2 | Φ of the pure gauge L_ξ(member), ξ^V(V), ξ^U(U) arbitrary, δF = ξ·∂F − ξ^V′ − ξ^U′ | sympy | reduces to exactly 0 |
| S3 | the chart form of #232, (V, U) = (e^{bp}, −Q(σ)), f = F − ln(bV(−Q′)): Φ = (r/b)[δr_p + f_p δr + r_p δf + ε r φ_p δφ] + r (Q/Q′) δr_σ | sympy | difference reduces to exactly 0 |
| S4 | slice form r (V δr_V + U δr_U) = r (s δr′ + w n); at w = 0 the coefficient a equals #259's μP − μ_s | sympy | exact |
| K0 | the background relation used by S1 (F_Π from constraint against evolution) on the member | numbers, 10 points of the Kruskal chart (`jetsK`) | relative 1e-8 |
| K1 | **planted:** the exact static mass mode r = √L R (#259 Sec. 3, c₁ = 1/2 per unit δL) on slices V + U = 2w, w = −1, −0.45, −0.25, −0.1, 0.1, 0.25, 0.45, 1, 2.5, at s = −30 … 1e4 (Π ∈ [−0.24, 1e11]; 90 points, through the interior for \|s\| < \|w\|), through the slice form with the w n term | numbers | \|Φ + 1/2\| ≤ 1e-9 |
| K2 | **planted:** exact pure gauge L_ξ(member) (ξ, η cubic/trigonometric, δF ≠ 0, second jets by 4th-order differences of `jetsK`, step 1e-3) at points of slices w = −0.6, −0.15, 0.15, 0.4, 1.5 | numbers | \|Φ\| ≤ 1e-8 of the largest of the five terms |
| K3 | chart coefficients of `linear.bg` (r f_p/b, −r²φ_p/b, r r_p/b, r/b, −r tanh/b; also the U-side α) against `jetsK` of the Kruskal chart, independent code, 40 points through the horizon and the interior | numbers | relative 1e-8 |
| K4 | **planted, through #232's solver:** the exact mode as ray data (amplitude 2e-3, c₁ = 1e-3) on p = 0 and σ = 0, marched at h = 0.01, 0.005, 0.0025; c₁ = −Φ at the five points and the 59-point lattice, and the horizon fit | numbers | Richardson of h = 0.005, 0.0025: relative error ≤ 1e-6 at the five points, the lattice and the fit; error ratio at the last halving in [3, 5] |
| P1, P2 | **the issue:** #232's classes L and G (pulse amplitude 1e-3, centre 3.5, width 0.5, c = −1, P = 7): c₁ from Φ at the five points (p, σ) = (1, 3.5), (3.5, 1), (3.5, 3.5), (2, 4), (5, 3), w = 1.21, 11.5, 11.7, 3.01, 45.0, against the horizon fit of T9 (`horizon_fit` of δr on H⁺ over p ∈ [0, 7]) | numbers | \|c₁pt − c₁fit\| ≤ 1e-9 (1e-6 of the pulse amplitude; c₁ is 0 in the continuum for the pulses, so a relative bar is not defined); ratio at the last halving of the largest raw difference in [3, 5] |
| P3 | corner classes A0, A1R, A1L of #232 (c₁ = 3.03e-4, −1.57e-3, 1.57e-3, nonzero): the same five points | numbers | relative to \|c₁\| ≤ 1e-6 |
| P4 | lattice of 59 points: p = 1 … 6, σ = 2, 6, 10, 14, 15.5, 16 (horizon node), 17, 18.5, 20 (interior), plus the five: classes L, G, R, A0, A1R, A1L | numbers | pulses ≤ 1e-9 absolute; corner classes ≤ 1e-6 relative |
| C1 | **the control of the issue:** Φ with the ∂_N terms dropped (r (V δr_V + U δr_U) → r s (δr_V − δr_U)) | numbers | it must fail: on every slice w of K1 by ≥ 1e-3 at its worst s; on K2 by ≥ 1e-3 of the largest term at every point; at ≥ 3 of the five points of L and of G by ≥ 1e-6 (1000 × the bar) |

Richardson is (4 v(h/2) − v(h))/3 of h = 0.005, 0.0025. The derivatives δr_p, δr_σ at a node are 4th-order central differences (`fd4`) of the solver's δr; δf and δφ are node values.
The "five points" are on five distinct slices V + U = 2w, all with w ≠ 0. `march` stores the readings at the lattice and the horizon fit per (class, h); `check` applies the functional to the stored readings,
so a mutation of the functional runs in seconds against the same data.

**What an error bar is here.** The comparisons are of two computations of one number, c₁: the point reading −Φ and the horizon fit (c₁ of c₁ + c₂ e^{bp} fitted to δr on H⁺, V ≥ 1, extended to V = 0
by the horizon law). Neither is an enclosure; the fit has its own truncation error (it falls by 4 per halving, seeds 1e-9 … 1e-13 for the pulses).

**Independent and shared.** S1–S3 are sympy and use the linearized equations as written in `linear_derive.py` (re-entered here, with the same ε = −1 and the same constraint C_pp = r_pp + f_p r_p +
(ε/2) r φ_p²). K1, K2 use the Kruskal chart's `jetsK` and #259's `StaticMode`; K3 compares `linear.bg` (chart of #232) with `jetsK`; K4, P1–P4 use #232's solver and the exact mode of #259 as ray
data (the same function of Π as the Kruskal chart's, which K4 tests). The horizon fit shares nothing with Φ except the solver's δr.

**Mutations**, each with the checks it must fire, computed in the development runs (`dev/mut_*.log` and the derive runs of `dev/`) and declared here before the runs of record. The effect is the largest deviation of the target check.

| name | change | fires | effect in development |
|---|---|---|---|
| s_alpha | α = r V F_V (the −r dropped) | S1 S2 S4 | nonzero coefficients |
| s_gam | sign of the δφ coefficient | S1 S2 | nonzero coefficients |
| s_zeta | δF coefficient dropped | S1 S2 | nonzero coefficients |
| s_noN | V δr_V + U δr_U → s (δr_V − δr_U) | S1 S2 S4 | nonzero coefficients |
| s_gsign | sign of ξ′, η′ in the gauge δF | S2 | nonzero |
| s_tanh | sign of the Q/Q′ term of the chart form | S3 | nonzero |
| n_noN | the control of the issue applied to the main functional | K1 K2 K4 P1 P2 P3 P4 | K1 3.5; K2 3.2; P1 0.52; P2 0.33; P3 relative 1.2e4 … 3e4 |
| n_noF | ζ δF dropped | K1 K2 K4 P1 P2 P3 P4 | K1 16; P1 6.7e-4; P2 2.4e-4; P3 relative 2.8 … 39 |
| n_nophi | γ δφ dropped | K1 K2 K4 P1 P2 P3 P4 | K1 0.95; P1 6.9e-4; P2 2.5e-3 |
| n_alpha | −r dropped from α | K1 K2 K4 P1 P2 P3 P4 | K1 143; P1 4.9e-4; P2 1.5e-3 |
| n_gam | sign of γ | K1 K2 K4 P1 P2 P3 P4 | K1 1.9; P1 1.4e-3; P2 4.9e-3 |
| n_tanh | sign of the Q/Q′ term in the chart form | K3 K4 P1 P2 P3 P4 | K3 2.0; P1 2.7e-3; P2 2.4e-3 |
| n_scale | Φ × 1.01 | K1 K4 P3 P4 | K1 5.0e-3; P3 relative 1.0e-2 (the pulses with c₁ = 0 do not fire) |
| n_bgrel | wrong sign of the potential term in K0 | K0 | 1.2 |

`mutations` compares the fired sets of the stored logs with these.

**What the development runs changed in my own first draft** (all before this section; none moves a bar of the issue): (i) K0's point list had a point outside the chart's table (Π = −0.6, r = 16); K0 failed
there with a relative 0.6, the point was replaced by one inside (the relation holds to 8.7e-15 at the other nine); (ii) C1 first required the control to miss at each of the five points, but where the pulse is absent
the dropped term is small (L at (3.5, 1): 3.8e-13) and for the mode at large s it is O(1e-9): the rule is now "every slice at its worst s" for the mode and "≥ 3 of five" for L and G; (iii) P4 first compared with
1e-6 of the largest term at the point, which is 0/0 where the field vanishes (L, R; 4.7e1 and 3.9e287); it is now the issue's bar, 1e-9 absolute for the pulses, 1e-6 relative for the corner classes. Raw errors at
h = 0.01, 0.005, 0.0025 in development: L 7.3e-8, 1.8e-8, 4.5e-9; G 5.9e-8, 1.5e-8, 3.7e-9; the mode 1.7e-9, 4.3e-10, 1.1e-10.

## 2. Answer

**A one-point reading exists, and it needs no slice.** The covariant extension of #259's Θ_gen,

```
Φ = r (V F_V − 1) δr + r (V δr_V + U δr_U) + ε r² V φ_V δφ + r V r_V δF          (Π = −VU, ε = −1, chart of #248)
```

has d_V Φ = d_U Φ = 0 on every solution of the linearized double-null system (S1, *checked symbolically*): it is constant on the whole domain, through both horizons and the interior, not only on a slice.
At S, Φ = −r_S δr(S); on H⁺ it is δr_p/b − δr, which is the horizon law (c₁ = δr − c₂ e^{bp}) read at one node. So **c₁ = −Φ at one point of any slice V + U = 2w**, with the slice form

```
Θ_w(s) = a δr + r s δr′ + r w n + c δφ + z δF,     a = r (Π F_Π − 1),  c = ε r² Π φ_Π,  z = r Π r_Π,   Π = s² − w²,   δr′ = (∂_V − ∂_U) δr,  n = (∂_V + ∂_U) δr
```

At w = 0 this is #259's Θ_gen term by term (S4). The new term is **r w n**, the normal-derivative term; it is the whole difference, and the control that drops it fails by 3.3e-1 (G) and 5.2e-1 (L) at the largest of the five points and by up to 3.9 on the exact
mode. In #232's chart, with b = √2 κ and Q(σ) = sinh(b(σ* − σ))/sinh(bσ*):

```
c₁ = −(r/b) [δr_p + f_p δr + r_p δf − r φ_p δφ] + (r tanh(b(σ* − σ))/b) δr_σ          (S3; five numbers of the solver at the point: δr, δf, δφ, δr_p, δr_σ)
```

| acceptance of the issue | result |
|---|---|
| c₁ from one point of the slice equals the horizon fit to 1e-6 on #232's L and G pulses, at five points | five points on five slices w = 1.21, 11.5, 11.7, 3.01, 45.0: \|c₁pt − c₁fit\| ≤ 2.15e-12 (L), 1.77e-12 (G); bar 1e-9 = 1e-6 of the pulse amplitude (c₁ = 0 in the continuum, the fits are −9.4e-13 and −5.7e-13); raw differences fall by 4.00 per halving (P1, P2) |
| the same over a lattice | 59 points (static region, horizon node, interior), classes L, G, R: ≤ 2.15e-12; corner classes A0, A1R, A1L (c₁ ≠ 0): ≤ 4.4e-8, 1.8e-8, 6.1e-9 relative (P4) |
| classes with c₁ ≠ 0 at the five points | A0, A1R, A1L: relative 3.7e-8, 1.3e-8, 5.1e-9 (bar 1e-6; P3) |
| a control that drops the ∂_N terms fails | on the exact mode by ≥ 4.0e-2 on every slice, on pure gauge by ≥ 2.0e-2 of the largest term, on L at 4 of 5 points (8.1e-3, 3.1e-2, 3.7e-1, 5.2e-1; at (3.5, 1) the pulse is absent and the term is 3.8e-13) and on G at 5 of 5 (3.3e-3 … 3.3e-1) (C1) |
| planted truth through the same code | exact mass mode: Φ = −1/2 to 1.2e-12 on 94 points of 9 slices w = −1 … 2.5 (K1); exact pure gauge: \|Φ\| ≤ 1.3e-9 of the largest term (K2); the exact mode as ray data through #232's solver: relative 8.8e-11 at the five points, 8.4e-12 for the fit (K4) |
| each check has a `--mutate=` with a computed effect | 14 of 14 fired sets equal the declared ones (Sec. 5) |

The corner classes show the point reading to be the more accurate of the two numbers: for A0 it is 3.034928278e-04 at every point, #259's closed form (T11) to 1e-11, while the horizon fit is 3.034928390e-04 (3.7e-8 relative): the 3.7e-8,
1.3e-8, 5.1e-9 of P3 are the fit's error, the same values T11 found against the closed form.

## 3. Derivation

**Where it comes from.** On V + U = 0, Θ_gen = a δr + μ δr′ + c δφ + μ s r_Π δF with μ = s r, and r s δr′ = r (V δr_V + U δr_U) there (V = s, U = −s). That operator, r (V∂_V + U∂_U), is the dual of the Killing field
∂_t = κ (V∂_V − U∂_U), and it is covariant. The coefficients of Θ_gen are functions of Π only (a = r (Π F_Π − 1), c = ε r² Π φ_Π, z = r Π r_Π, with V F_V = Π F_Π, V φ_V = Π φ_Π and V r_V = Π r_Π, because V (−U) = Π), so Φ above is the extension that keeps them. The term r w n appears when the slice moves off V + U = 0: V δr_V + U δr_U = s δr′ + w n.

**Why dΦ = 0.** d_VΦ contains δr_VV, δr_UV, δφ_V and δF_V. The constraint C_VV (δr_VV + F_V δr_V + δF_V r_V + (ε/2)(δr φ_V² + 2 r φ_V δφ_V) = 0) removes δr_VV: its δφ_V term, −ε r φ_V δφ_V times r V,
cancels the derivative of the δφ coefficient γ = ε r² V φ_V, and its δF_V term cancels that of ζ = r V r_V; the evolution equation for δr_VU removes the mixed derivative. What remains is a linear form in
(δr, δr_V, δr_U, δφ, δF) whose coefficients vanish by the member's own equations: r_ΠΠ, F_ΠΠ, φ_ΠΠ from the evolution equations, and F_Π from the constraint set against the evolution equation (K0 checks that relation on the member to 8.7e-15).
S1 does this reduction in sympy for both d_V and d_U, with a generic background (no member-specific function enters): every coefficient reduces to exactly 0. S2 gives Φ = 0 for L_ξ(member) with ξ(V), η(U) arbitrary.
Along a slice, d/ds = ∂_V − ∂_U, so Θ_w is constant on it (the first integral of the constraints on V + U = 2w); ∂_w = ∂_V + ∂_U gives the independence of the slice.

**The reading.** Φ(S) = α(0) δr(S) = −r_S δr(S), since V = U = 0 there. On H⁺ (U = 0, r_p = φ_p = 0, f_p = −b, Q = 0) the chart form reduces to Φ = δr_p/b − δr, and the horizon law δr = c₁ + c₂ e^{bp} gives Φ = −c₁
(c₂ e^{bp} = δr_p/b). So the horizon fit of #232 and the one-point reading at a point off the horizon are Φ at two points; the content of P1 to P4 is the conservation between them, in the solver's numbers.
In #232's chart the corner (p, σ) = (0, 0) is (V, U) = (1, −1); Φ there is T11's formula.

**Reading as a current.** In two dimensions a conserved current is the curl of a potential, and Φ is that potential: the flux of the linearized current through a slice from s₁ to s₂ is Φ(s₂) − Φ(s₁) = 0. Why the flux vanishes
on every slice, and not only on V + U = 0, is the covariance in V, U; the reading as the Noether-charge potential δQ_ξ − ξ·Θ(δg) of the Killing field ξ = ∂_t (whose value at the fixed points of ξ is the first law, κ δA/8π) was not checked against a source *(unverified)*.

*Update (#312, [literature.md](../literature.md), the section of #312): checked symbolically, 4π f = −κΦ, with Θ of Iyer–Wald's (62)
plus the scalar part, Q of their (64) and δξ = 0 ([first_law_lit.py](first_law_lit.py)). Independence of that choice is not shown.*

## 4. Results

Run of record: `derive` 4 of 4, `check` 10 of 10 (3 s on the stored readings), 14 of 14 mutation sets; marches of `linear.march_full` at h = 0.01, 0.005, 0.0025 (3, 8 and 32 s per class; 7 classes). Full output in
[c1_off_s_output.txt](c1_off_s_output.txt).

| id | check | result |
|---|---|---|
| S1 | d_V Φ = d_U Φ = 0 on the linearized system | 0 nonzero coefficients (both) |
| S2 | Φ(L_ξ(member)) = 0, ξ(V), η(U) arbitrary | 0 |
| S3 | chart form of #232 | 0 |
| S4 | slice form; w = 0 gives #259's coefficient | 0 |
| K0 | background relation of S1, 10 points | 8.7e-15 |
| K1 | exact mass mode, 9 slices w ≠ 0, 94 points, Φ + 1/2 | 1.2e-12 |
| K2 | pure gauge, 5 slices w ≠ 0, 21 points, \|Φ\| / largest term | 1.3e-9 |
| K3 | chart coefficients of `linear.bg` against `jetsK`, 40 points | 3.2e-15 |
| K4 | exact mode through #232's solver: five points, lattice, fit (relative); ratio | 8.8e-11, 9.3e-11, 8.4e-12; 4.00 |
| P1 | class L, five points | 2.15e-12 (bar 1e-9); ratio 4.00 |
| P2 | class G, five points | 1.77e-12 (bar 1e-9); ratio 4.00 |
| P3 | A0, A1R, A1L, five points, relative | 3.7e-8, 1.3e-8, 5.1e-9 |
| P4 | lattice of 59 points, L, G, R absolute; A0, A1R, A1L relative | 2.15e-12, 1.77e-12, 1.48e-12; 4.4e-8, 1.8e-8, 6.1e-9 |
| C1 | control without the ∂_N terms | fails: mode ≥ 4.0e-2, gauge ≥ 2.0e-2, L 4 of 5, G 5 of 5 |

Five points (class G; c₁ fit −5.708e-13), `table` of the output:

| (p, σ) | w | c₁ from Φ | \|c₁pt − c₁fit\| | control (no ∂_N term) |
|---|---|---|---|---|
| (1, 3.5) | 1.2088 | −2.639e-13 | 3.1e-13 | −8.07e-03 |
| (3.5, 1) | 11.4777 | −9.346e-13 | 3.6e-13 | 3.34e-03 |
| (3.5, 3.5) | 11.6596 | −2.109e-12 | 1.5e-12 | −3.29e-01 |
| (2, 4) | 3.0131 | 2.708e-13 | 8.4e-13 | −3.11e-02 |
| (5, 3) | 45.0462 | 1.198e-12 | 1.8e-12 | 1.17e-02 |

For class A0 (c₁ ≠ 0) the five points give 3.034928278e-04 to ten digits and the control 1.2e-2, 4.4e-2, 2.3, 1.5e-1, 9.3.

## 5. Mutations

14 of 14 fired sets equal the declared ones (Sec. 1; `mutations.log` in the output). Effects of the runs of record equal those of the development runs. Blind spots: the pulse classes (c₁ = 0) do not fire `n_scale`
(P1, P2, K2 are insensitive to a common factor; K1, K4, P3, P4 carry it); `n_tanh` does not fire K1, K2 (they use the Kruskal form, K3 ties the chart form to it).

**What is shared and what is not.** S1 to S3 are sympy and share no code with the numbers; they re-enter the linearized equations of `linear_derive.py` and the constraint with ε = −1. K1, K2 use `jetsK` and #259's `StaticMode`;
K3 compares `linear.bg` with `jetsK`. K4, P1 to P4 use #232's solver, whose equations are the same linearization (shared with S1, which tests Φ against them, not the solver against an independent solution); K4 is the one
case with an exact answer through the solver. The horizon fit (`hs.horizon_fit`, T9's) shares nothing with Φ except the solver's δr.

## 6. Discrepancies and changes made during the work

- The issue asks for "1e-6" at the L and G pulses. c₁ = 0 for them in the continuum (the fits are −9.4e-13, −5.7e-13), so a relative bar is not defined; the bar is 1e-6 of the pulse amplitude, 1e-9 absolute. The readings
  are 500 times below it.
- `static_c1.md` Sec. 8 says T11 is exact only because the corner lies on V + U = 0 and that for the pulses there is no single-point formula in #232's chart. That holds for Θ_gen; it does not for Φ. Not edited here; text in Sec. 8 below.
- Development changed my own first draft (before the design, listed in Sec. 1): a K0 point outside the table, the control rule C1, the scale of P4.
- After the design: the point filter of K1 was simplified, which added the four points at Π = 0 (s = ±|w|, w = ±1; V or U = 0) to K1: 94 points instead of the 90 of the design; they pass (the maximum is at w = 2.5, 1.2e-12).
- After the runs of record: the `mutations` command reads one directory (`mutd_*`, `mut_*`) instead of a prefix; a label of `table`. No check, bar or functional changed (`runs/INFO.txt`).
- The point reading is more accurate than the horizon fit for the corner classes (Sec. 2): the "to 1e-6" comparison is limited by the fit, not by Φ.

## 7. What this does not show

- Other members. S1 is symbolic with a generic background, but the numbers are at c = −1. At members with r_S ≠ 1, Φ(S) = −r_S δr(S); that, and the first law κ r_S c₁ = δM_ADM of #301, were not run through Φ.
- That c₁ is δr(S). #232's chart has no S (V ≥ 1). The fit c₁ is the horizon-law constant; Φ = −c₁ on H⁺ is that law, and the checks test the conservation from the bulk to the horizon. δr(S) = c₁ is the horizon law
  extended to V = 0 (#248, #259 T9).
- The deep interior. The lattice interior points lie within U ≲ 1e-5 of H⁺ (the chart squeezes the interior there); K1 and K2 reach Π = −0.24 and −0.2 (V, U both of order 1) with exact solutions only.
- The mass. Φ = −δM_ADM/κ at infinity is #259's result for w = 0 with tails cut; for w ≠ 0 only the exact mode (δM = 1/π, κ c₁ = 1/π) tests it. The ADM reading on a slice w ≠ 0 was not built.
- Anything nonlinear. Φ is a linear statement about a static background; the nonlinear codes (#217) carry no such functional here.
- The Noether-charge reading of Sec. 3 and any prior statement of Φ in the literature: not searched.

## 8. Proposed text (the files are not touched here, except the one pointer line)

**`static_c1.md`**, Sec. 8, replace the sentence "T11 is exact only because the corner lies on V + U = 0; for other data (the pulses) δφ ≠ 0 away from the corner and there is no single-point formula in #232's chart" by *(#303: with
the covariant Φ of [c1_off_s.md](c1_off_s.md) c₁ is read at one point of any slice, to 2e-12 for the pulses L, G at five points of #232's chart)*. Sec. 9, task 3: done in #303.

## 9. Recommended tasks

1. **Φ at the other members.** *What:* K1, K2, K3 and P-checks at c = −1.5, −0.3 and Schwarzschild (r_S ≠ 1). *Why:* Φ(S) = −r_S δr(S); with #301, κ r_S c₁ = δM_ADM would be read at one point. *Acceptance:* Φ = −c₁(exact family of #269)
   to 1e-9 on slices w ≠ 0; a wrong r_S fails. *Depends on:* #303, #301.
2. **The ADM mass from one slice w ≠ 0.** *What:* δm on V + U = 2w with the w-dependent mass formula, and δM_ADM = −κΦ read at large s. *Why:* closes the mass side of Sec. 7. *Acceptance:* κ c₁ = δM_ADM to 1e-6 for the exact mode on
   slices w ≠ 0. *Depends on:* #303, #259.
3. **The source of Φ.** *What:* derive Φ from the symplectic current with the Killing field and compare with the literature (#260). *Why:* Sec. 3 is a verification, not an origin. *Acceptance:* the Noether-charge potential
   δQ_ξ − ξ·Θ(δg) of the spherical theory equals Φ symbolically; the closest prior statement is read and recorded in notes/literature.md. *Depends on:* #303.

## 10. Reproduce

From this directory, `~/venv/bin/python`, one thread:

```
c1_off_s.py derive [--mutate=s_alpha|s_gam|s_zeta|s_noN|s_gsign|s_tanh]          # 4 checks, 1 s
c1_off_s.py march G L R A0 A1R A1L mode --cache=DIR [--h=0.01,0.005,0.0025]      # #232's solver, readings at the lattice; 43 s per class
c1_off_s.py check --cache=DIR [--only=K0,..] [--mutate=n_noN|n_noF|n_nophi|n_alpha|n_gam|n_tanh|n_scale|n_bgrel]      # 10 checks, 3 s on the caches
c1_off_s.py table --cache=DIR
c1_off_s.py mutations RUNS                                                       # fired sets of RUNS/mutd_*.log and RUNS/mut_*.log against the declared ones
```

`c1_off_s_output.txt` is `derive`, `check`, `table` and `mutations` of the runs of record (negative-mass-raw `I303-negative-mass-sprite2/runs`, caches in `cache/`). The field array at h = 0.0025 is about 440 MB (3 × 2801 × 6.5e3 doubles; not measured as a peak).

## Coordinator's review (#303)

Read: the saved design (raw `DESIGN.md`, 13:35 UTC, before the first run of record), the derivation, the results and the diff.
The files are those the task names. `static_c1.md` §8's sentence that no single-point formula exists for the pulses stays, and a
dated update after it points here (the coordinator's edit, not this note's §8 replacement).

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), the marches from scratch, into raw
`I303-negative-mass-sprite2/mac_review` (`run_review.sh` there), 1 min 24 s:

- `derive`: 4 of 4 (S1 to S4), exit 0.
- `check`: 10 of 10, exit 0. The lines of P1 to P4 equal the sprite's; K0, K1, K3 and K4 differ at roundoff (K4's five points
  9.78e-11 against 8.78e-11, bar 1e-6).
- `check --mutate=n_noN`: K1, K2, K4, P1, P2, P3 and P4 fail, the declared set.

Remarks.
- The closest prior statement is Iyer and Wald's: for a Killing field ξ of the background and δg solving the linearized equations,
  δQ_ξ − ξ·Θ(δg) is closed (V. Iyer and R. M. Wald, Phys. Rev. D 50 (1994) 846, arXiv gr-qc/9403028; checked at arXiv). A closed
  form on the spherically reduced quotient is a constant function, which is what Φ is. That Φ is this quantity, up to a factor,
  is not shown; it is #312's question. Until then Φ is a conserved quantity found and checked here, and the reading stays
  *(unverified)*.
  *Update (#312, [literature.md](../literature.md), the section of #312): checked symbolically, 4π f = −κΦ, with Θ of Iyer–Wald's (62)
  plus the scalar part, Q of their (64) and δξ = 0 ([first_law_lit.py](first_law_lit.py)). Independence of that choice is not shown.*
- The issue's 1e-6 is relative, and the pulses have c₁ = 0; the bar was read as 1e-6 of the pulse amplitude, stated before the
  runs.

Status: Φ's conservation *checked symbolically*; the one-point readings on #232's solver *numerical evidence*.
