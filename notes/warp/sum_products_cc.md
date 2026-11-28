# Two products with a constant-coefficient x-side: complex exponents and the double root

November 2026, issue [#181](https://github.com/nmoinvaz/negative-mass/issues/181). Script
[`sum_products_cc.py`](sum_products_cc.py), its stdout [`sum_products_cc_output.txt`](sum_products_cc_output.txt). It
follows [`sum_products.md`](sum_products.md) (#169) §5b. Imported read-only: `sum_products.py` (E = 8D, 376 terms, the
jet symbols, `blocks`, `D_of`) and `det_classify.py` (`E_add_poly`, only as a comparison target). Shared with them:
the formula for D (retyped there). Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**,
**numerical evidence**, **not decided**.

## Answer

**No solution, in every case of the x-side with constant ODE coefficients that #169 left open, except the additive
family of #80, which is an excluded form and fails closure.** On a box I × J with W_xW_ρ ≠ 0, for every real v, u =
X₁R₁ + X₂R₂ + v does not solve D = det R₃ = 0 when (X₁, X₂) spans the solutions of X″ = βX′ + αX with

| x-side | verdict | status |
|---|---|---|
| complex roots a ± ib, a ≠ 0, b ≠ 0: (e^{ax}cos bx, e^{ax}sin bx) | no solution (Theorem C) | **proved**, identities and unit ideals **checked symbolically** |
| trigonometric, a = 0: (cos bx, sin bx) | no solution (Theorem T) | **proved**, identities **checked symbolically** |
| double root k ≠ 0: (e^{kx}, xe^{kx}) | no solution (Theorem D) | **proved**, identities and a unit ideal **checked symbolically** |
| double root k = 0: (1, x) | R₂ is constant and u = cx + g(ρ) + v with g″ + g′/ρ = ε(g′² + 2c²): the additive family of #80, 1 ∈ V_R (excluded form); closure fails on every member (#162). No solution under (N3). | **proved** (Theorem D0); closure **proved** in #162 |
| real distinct roots | no solution | **proved** in #169 (Theorem E) |

With #169's Theorem E, every x-side with constant ODE coefficients is decided: either there is no solution, or u is
the additive family cx + g(ρ) + v, which does not pass closure. The five branches R̃₁′ = λR̃₁, λ ∈ {0, ±2ik₁, ±i√5k₁},
where the top coefficient c₆₀ of #169 vanishes, are decided as follows: λ = 0 has W_ρ = 0; the four others fail on the
classes (i, 0), i = 3..6, which carry the factor 1/ρ of the cylindrical Laplacian (unit ideal); and for a = 0 all five
exponents are real and W_ρ = 0. A planted planar analog of E (no 1/ρ term) has an exact solution on the branch R̃₁′ =
2ik₁R̃₁ and the same code finds it (§5), so the 1/ρ term is what closes that branch.

The issue's remark that "this step does not close" is right for the top class alone. The next classes close it.

## 1. The engine

E = 8D is a polynomial of degree 6 in the jets of u, with 376 terms in the 12 jets and v. On an x-side of exponentials
it is a finite sum of classes c_{ij}(ρ) z₁ⁱ z₂ʲ (z_j = e^{k_jx}), with the coefficient of z₁ⁱ z₂ʲ of degree i in the
jets (a₀, a₁, a₂) = (R̃₁, R̃₁′, R̃₁″ + R̃₁′/ρ) and j in those of R̃₂ (`pair_poly`). On the double root it is a sum of
classes c_{nm}(ρ) zⁿ xᵐ (`double_poly`). Functions e^{ωx} with distinct complex ω, times powers of x, are linearly
independent on an interval (standard, **by hand**), so every class coefficient vanishes, once the classes of equal
frequency are merged (`merge_classes`). Each coefficient is a polynomial in the jets, v and the exponents, and a set
of them is tested for the unit ideal (`is_unit`, sympy `groebner`, grevlex) and again with Singular 4.4.1 over ℚ
(`std`).

`engine` (**checked symbolically**, **numerical evidence**): E expanded on the x-jets of the double root (k = 3/7), of
(1, x) and of the conjugate pair (a = 1/3, b = 3/2) equals 8D computed from sympy derivatives of an explicit u, at
three points each and 60 digits. A change of one x-jet (B₁ = kxe^{kx}) gives a relative difference 0.81.

## 2. Complex exponents, a ≠ 0

**Theorem C (proved).** Let (X₁, X₂) = (e^{ax}cos bx, e^{ax}sin bx), a ≠ 0, b ≠ 0, and W_ρ ≠ 0 on J. Then D ≡ 0 on I ×
J is impossible, for every real v.

*Proof.* Write u − v = e^{ax}(P cos bx + Q sin bx) = ½[(P − iQ)z₁ + (P + iQ)z₂], z₁ = e^{k₁x}, k₁ = a + ib, z₂ = z̄₁.
So R̃₁ = (P − iQ)/2 and R̃₂ = R̃₁‾. E has 22 monomials z₁ⁱz₂ʲ with 3 ≤ i + j ≤ 6 (`cc_freq`). The frequency of z₁ⁱz₂ʲ
is (i + j)a + i(i − j)b, so the pairs (i + j, i − j) determine (i, j): all 22 frequencies are distinct, and every
coefficient c_{ij}(ρ) vanishes on J.

*Top class.* c₆₀ = a₁²(a₁ − 2ik₁a₀)(a₁ + 2ik₁a₀)(a₁ − i√5k₁a₀)(a₁ + i√5k₁a₀) (`cc_top`, the polynomial of #169 with
complex k₁). The six continuous factors have product 0 on J, their zero sets are closed and cover J, so one of them
contains a subinterval J′ (a finite union of nowhere dense closed sets is nowhere dense). On J′, R̃₁′ = λR̃₁ with λ ∈
{0, ±2ik₁, ±i√5k₁}, so R̃₁ = c e^{λρ}. If λ = 0 or c = 0, P and Q are constants or zero and W_ρ = 0.

*The classes (i, 0).* Let λ ≠ 0 and c ≠ 0. Only z₁ⁱ with i = 3..6 occur in the z₂-free part of E, each homogeneous of
degree i in (a₀, a₁, a₂) (`cc_branch`). With a₁ = λa₀ and a₂ = (λ² + λι)a₀, ι = 1/ρ, the class (i, 0) is (c e^{λρ})ⁱ
times a polynomial in ι whose coefficients are polynomials in λ, k₁, v. The powers ρ⁻ᵐ are independent, so every
coefficient is 0. These, with λ² + 4k₁² (or λ² + 5k₁²) and tλk₁ − 1 (k₁ ≠ 0 since b ≠ 0), generate the unit ideal of
ℚ[t, λ, k₁, v], in both cases (`cc_branch`; Singular `std` = 1 in `singular`). There is no (λ, k₁, v) over ℂ, a
contradiction. ∎

The proof uses only R̃₁ and the classes of R̃₁ alone. The ι² coefficient of E is −u_ρ⁴ (#169 `rho_const`), whose z₁⁴
part is −λ⁴a₀⁴ ≠ 0; this is the reason the ideal is the unit ideal. It is also Theorem K read on the branch: R̃₁ =
ce^{λρ}, λ ∉ ℝ, means that (P, Q) span the solutions of the real constant-coefficient ODE r″ = 2Re(λ)r′ − |λ|²r.

With ι dropped (the planar analog) the branch λ² = −4k₁² is not the unit ideal: its ideal is (4k₁³t + λ, k₁λt − 1,
4k₁² + λ², v), and the branch λ² = −5k₁² is (`s-ccbranch-iota`, `pl_planar`). Without the saturation by λk₁ the ideals
are (k₁⁴, λ² + 4k₁²) and (k₁⁴, λ² + 5k₁²) (`s-ccbranch-sat`).

## 3. Trigonometric, a = 0

**Theorem T (proved).** Let (X₁, X₂) = (cos bx, sin bx), b ≠ 0, and W_ρ ≠ 0 on J. Then D ≡ 0 is impossible, for every
real v.

*Proof.* Now k₁ = ib, and the frequency of z₁ⁱz₂ʲ is (i − j)ib: the classes merge by i − j. The class 6 is {(6, 0)}
alone (i + j ≤ 6), so c₆₀ = 0 on J, and the branches of §2 follow with λ ∈ {0, ±2b, ±√5b}, all real. For R̃₁ = ce^{λρ}
the pair (P, Q) = (2 Re R̃₁, −2 Im R̃₁) has W_ρ = −4 Im(λ)|c|²e^{2Re(λ)ρ} = 0 (`cc_wronskian`, **checked
symbolically**), against W_ρ ≠ 0. ∎

(The class 4 is {(4, 0), (5, 1)} here, which is why the unit ideal of §2 is not used.)

## 4. The double root

**Theorem D (proved).** Let (X₁, X₂) = (e^{kx}, xe^{kx}), k ≠ 0 real, and W_ρ ≠ 0 on J. Then D ≡ 0 on I × J is
impossible, for every real v.

*Proof.* With z = e^{kx}, E has 22 monomials zⁿxᵐ, m ≤ n ≤ 6 (`dr_top`); the functions e^{nkx}xᵐ are independent for k
≠ 0, so every coefficient c_{nm}(ρ) vanishes. The class (6, 6) is b₁²(b₁² + 4k²b₀²)(b₁² + 5k²b₀²), the top class of
the pair with R₂ in place of R₁. For real k and b it is a sum of nonnegative terms, zero only if b₁ = 0, so R₂ ≡ c is
constant. Then W_ρ = −cR₁′ ≠ 0 on J gives c ≠ 0 and a₁ = R₁′ ≠ 0 at every point. The class (6, 4) at b₀ = c, b₁ = b₂ =
0 is 20a₁²c⁴k⁴ ≠ 0. ∎

Not needed, but recorded: the 14 nonzero coefficients at b₀ = c, b₁ = b₂ = 0, with tcka₁ − 1, generate the unit ideal
of ℚ[t, a₀, a₁, a₂, c, v, k] (sympy and Singular); without the saturation they do not (`s-drtop-sat`).

**Theorem D0 (proved).** Let (X₁, X₂) = (1, x) and W_ρ ≠ 0 on J. Then D ≡ 0 on I × J forces R₂ = c ≠ 0 constant and
R₁″ + R₁′/ρ = ε(R₁′² + 2c²) with ε = ±1 constant on J, that is u = cx + g(ρ) + v with the ODE of #80 and #162. This is
the excluded form 1 ∈ V_X, 1 ∈ V_R of #169, so there is no solution under (N3).

*Proof.* E is a polynomial in x of degree 6 with x⁶ coefficient b₁⁶ (`dr_zero`), so b₁ ≡ 0 and R₂ = c; W_ρ ≠ 0 gives c
≠ 0. At b₀ = c, b₁ = b₂ = 0 only the x⁰ class survives, E = a₁²((a₁² + 2c²)² − a₂²) = 4a₁²E_add(cx + v, c, 0, a₀, a₁,
a₂) (the last with `det_classify.E_add_poly`), so a₂ = ε(a₁² + 2c²) with ε = ±1 pointwise; the sign is constant on J
by continuity since a₁² + 2c² > 0. ∎

**Closure.** These are exactly the members u = cx + g(ρ) of the Bessel family, g″ + g′/ρ = ε(g′² + 2c²), of
[`bessel_closure.md`](bessel_closure.md) (#162), whose Theorem 1 (**proved**) says closure fails on every nonempty
open set for every c ≠ 0, ε = ±1. The reference run of `bessel_closure.py --no-controls` on this machine, 10 of 10
checks, is in the raw folder (`logs/bessel_closure_ref_01.*`). Nothing in this note adds a solution to send through
closure.

## 5. Planted cases

Run first, through the same coefficient, class and unit-ideal code (`pl_real`, `pl_planar`, `pl_additive`).

1. **Theorem E recovered** (`pl_real`). On (e^{k₁x}, e^{k₂x}): the z₁⁶ coefficient a₁²(a₁² + 4k₁²a₀²)(a₁² + 5k₁²a₀²),
   the support i + j ≤ 6, E = z₂²b₁²E″ at R₁ = c₁, E = 0 at b₁ = 0 (the planar family), the generic unit ideal of the
   14 coefficients of E″, and the 7 resonant ratios −2, −1, 4/3, 3/2, 2, 3, 4 found by enumeration, each a unit ideal.
2. **A known solution on a branch** (`pl_planar`). The planar analog of E, without the u_ρ/ρ term, is solved exactly
   by the complex product u = ce^{k(x + 2iρ)} with v = 0: with u_x = ku, u_ρ = 2iku, u_xx = k²u, u_xρ = 2ik²u, u_ρρ =
   −4k²u, h = P = −2k²u², Q = 2k²u, Z = ik²u, Y = 3ik²u², and D = 0 (**checked symbolically**; by hand: h(h² − P² − Q²
   + Y² + Z²) = 10k⁶u⁴ + 18k⁶u⁶, −P(Y² − Z²) = 2k⁶u⁴ − 18k⁶u⁶, 2QYZ = −12k⁶u⁴). This is the branch R̃₁′ = 2ik₁R̃₁. The
   engine, given only E and the branch, returns the ideal (4k₁³t + λ, k₁λt − 1, 4k₁² + λ², v): v = 0 and λ² = −4k₁²;
   on λ² = −5k₁² it returns the unit ideal. The cylindrical D of the same u is nonzero. (A development probe, raw
   `dev/dev4.py`, not a check: for the real conjugate pair R̃₂ = R̃₁‾ the planar analog has no solution on the branch
   pair (2ik₁, −2ik₂), since k₁⁶ is in its ideal.)
3. **The additive family at k = 0** (`pl_additive`). The branch b₁ = 0 of (1, x) carries u = cx + R(ρ), R = −ε ln ψ,
   ψ″ + ψ′/ρ + 2c²ψ = 0: S = ε(R′² + 2c²) exactly, and the engine's E vanishes on the Bessel members c ∈ {3/10, 1/2,
   1, 3/2, 2}, ε = ±1, to below 1e-40 at 60 digits (**numerical evidence**).

## 6. Checks and controls

11 checks and 14 controls; each control makes exactly its target fail. In seconds on a Raspberry Pi 5 (one process at
nice 10), record run 1: `engine` 8.1 (it builds the expansions the others reuse), `pl_real` 3.6, `pl_planar` 0.3,
`pl_additive` 1.1, `cc_top` 0.1, `cc_freq` 0.0, `cc_branch` 0.0, `cc_wronskian` 0.1, `dr_top` 0.3, `dr_zero` 0.0,
`singular` 0.1: 14 s for the checks. The whole run with the 14 control runs took 3 min 49 s and 69 MB peak resident
(`/usr/bin/time -v`), exit 0 (raw `I181-rpi5/logs/run_01.*`). The criteria and the computed effect of each control
were declared before this run (raw README, commit ce0dc152; script frozen at `5837cc4`). The reference run of
`bessel_closure.py --no-controls` took 1 min 40 s and 71 MB, exit 0, 10 of 10 checks.

| check | what it tests | control `--mutate=` | the control's change and computed effect |
|---|---|---|---|
| `engine` | E on the x-jets against derivatives | `s-xjet` | B₁ = kxe^{kx}; difference 0.81 |
| `pl_real` | Theorem E recovered | `s-plreal-coef`, `s-plreal-planar` | 6k₁²a₀²; coefficients of E, not E″ (ideals not unit) |
| `pl_planar` | planar branch solution found | `s-plplanar-iota` | cylindrical branch ideal (both unit, not found) |
| `pl_additive` | additive family at k = 0 | `s-pladd-sign` | S = ε(R′² − 2c²) |
| `cc_top` | c₆₀ factors over ℂ | `s-cctop-coef` | 6k₁²a₀² |
| `cc_freq` | 22 distinct frequencies, trigonometric classes | `s-ccfreq-real` | exponent i + j (4 classes) |
| `cc_branch` | unit ideals on the two branches | `s-ccbranch-iota`, `s-ccbranch-sat` | no 1/ρ term (ideal (…, v)); no tλk₁ − 1 (ideal (k₁⁴, …)) |
| `cc_wronskian` | W_ρ = −4 Im(λ)\|c\|²e^{2Re(λ)ρ} | `s-ccwr-lam` | λ = ±2k₁ (imaginary parts ±2b at a = 0) |
| `dr_top` | b₁², 20a₁²c⁴k⁴, unit ideal | `s-drtop-coef`, `s-drtop-sat` | 6k²b₀²; no tcka₁ − 1 |
| `dr_zero` | k = 0: b₁⁶, additive E | `s-drzero-sign` | (a₁² − 2c²)² expected |
| `singular` | std = 1 over ℚ, independent of sympy | `s-singular-sat` | no tλk₁ − 1 (std = (λ² + 4k₁², …)) |

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/sum_products_cc.py --no-controls     # the 11 checks, about 15 s
    python3 notes/warp/sum_products_cc.py --mutate=NAME     # one control
    python3 notes/warp/sum_products_cc.py                   # the checks, then every control

## 7. What the code proves, and what is assumed

Exact identities (sympy): the expansions of E on the x-jets; the z₁⁶, z₂⁶ and z⁶x⁶ coefficients and the z⁶x⁴
coefficient at R₂ = c; the supports and frequency classes; the ι-coefficients of the classes (i, 0); the unit ideals
(sympy grevlex Gröbner bases = [1], and Singular 4.4.1 `std` = 1 over ℚ, no certificate exported); W_ρ of (Re, Im) of
ce^{λρ}; the k = 0 reduction and the comparison with `E_add_poly`; D_planar = 0 for ce^{k(x + 2iρ)}. **Numerical
evidence** (mpmath, 60 digits): `engine` and the Bessel members of `pl_additive`.

By hand: the independence of exponentials times powers of x on an interval; the shrinking to a subinterval on which
one branch factor vanishes; the integration of R̃₁′ = λR̃₁; the sign argument for real b₁; the pointwise nonvanishing
of 20a₁²c⁴k⁴; the homogeneity step a₀ = 1. Assumed: #65's lemma (D = 0 is the algebraic stage), the formula for D as
typed (shared with #80, #160, #169), real C² functions R on a box, sympy 1.14.0, Singular 4.4.1. Not tested:
complex-valued u, regularity beyond C², boxes touching ρ = 0.

## 8. Lemmas for Lean (#135)

Statements only; ℝ and ℂ as stated.

1. **Top class** (`ring`). The z₁⁶ coefficient of E at X₂ = 0 is a₁²(a₁² + 4k₁²a₀²)(a₁² + 5k₁²a₀²), for k₁ ∈ ℂ and a₀,
   a₁ ∈ ℂ, which factors as a₁²∏(a₁ − λa₀) over λ ∈ {±2ik₁, ±i√5k₁}.
2. **Distinct frequencies** (`decide`/`omega`). For k₁ = a + ib with a, b ≠ 0 and i, j, i′, j′ ∈ ℕ, ik₁ + jk̄₁ = i′k₁
   + j′k̄₁ ⟹ (i, j) = (i′, j′).
3. **Wronskian.** For c ∈ ℂ, λ ∈ ℂ, W(2 Re ce^{λρ}, −2 Im ce^{λρ}) = −4 Im(λ)|c|²e^{2Re(λ)ρ}.
4. **Double root top class** (`ring`, `nlinarith`). The z⁶x⁶ coefficient b₁²(b₁² + 4k²b₀²)(b₁² + 5k²b₀²) is zero for
   real arguments only if b₁ = 0; the z⁶x⁴ coefficient at b₀ = c, b₁ = b₂ = 0 is 20a₁²c⁴k⁴.
5. **Independence.** The functions x ↦ xᵐe^{ωx} for distinct (m, ω) ∈ ℕ × ℂ are linearly independent on an open
   interval.
6. **Unit ideals.** Gröbner certificates of the three unit ideals (two branches, one double root), not exported here.

## 9. What `sum_products.md` and the warp notes should now say

Proposed, not applied.

**`sum_products.md`, Answer table.** Replace the row "W_xW_ρ ≠ 0 otherwise: (b) …, in particular the x-side with
constant coefficients and complex exponents … or a double root …" by two rows:

> | case | verdict | status |
> |---|---|---|
> | W_xW_ρ ≠ 0 and the x-side has constant ODE coefficients with complex roots (e^{ax}cos bx, e^{ax}sin bx), or a double root k ≠ 0 (e^{kx}, xe^{kx}) | no solution, every v | **proved** ([`sum_products_cc.md`](sum_products_cc.md), #181; top class, then the classes (i, 0) as unit ideals) |
> | the double root k = 0, X = (1, x) | R₂ constant: the additive family (excluded form), closure fails (#162) | **proved** (#181) |

and in the row "W_xW_ρ ≠ 0 otherwise" delete "in particular …" (the x-sides with constant coefficients are all
decided; (b) with β constant is Theorem E (k₂ = 0) and D0).

**`sum_products.md` §5b, last paragraph.** Replace "What stays open on the x-side with constant coefficients: complex
exponents … and the double root" by "Complex exponents and the double root are decided in
[`sum_products_cc.md`](sum_products_cc.md) (#181): no solution, except the additive family at k = 0."

**`sum_products.md` §6, natural next steps (i).** Replace by "(i) done in #181. Open: x-sides of the form pᵢ(x)e^{kᵢx}
with polynomial pᵢ (for example (x, eˣ)), and ρ-sides that are not constant-coefficient (Bessel and power-law pairs)."

**`sum_products.md` §10, the sentence for `det_classify.md`.** "… with constant ODE coefficients on the ρ-side (#169),
or on the x-side (real or complex roots or a double root, #169 and #181), no solution (*proved*) except the additive
family at the double root k = 0 (excluded form) …".

**`two_scalars.md`, "Not covered" bullet on separable shifts.** Add: "x-sides with constant ODE coefficients are
decided, no solution except the additive family ([`sum_products_cc.md`](sum_products_cc.md), #181)."

## Recommended tasks

1. **Exponential-polynomial x-sides.** X_i = p_i(x)e^{k_ix} with polynomials p_i, W_x ≠ 0 (for example (x, eˣ), (x²,
   e^{x}), (1 + x, e^{x})): the class method of §2 with a polynomial grading. Acceptance: planted (the real case, the
   double root at k = 0 and a solution of a planted system on one branch found by the same code); every branch of the
   top class decided by a unit ideal or a Wronskian; (N3) as in #169. Depends on #181.
2. **Bessel and power-law ρ-sides.** R = (J₀(cρ), Y₀(cρ)) for the Bessel equation r″ + r′/ρ = δr (the pair Theorem K
   does not touch) and R = (ρ^μ, ρ^ν): the grading by the scaling (x, ρ, u) → (λx, λρ, u) of E. Acceptance: the
   additive family recovered through the same code; each stratum a unit ideal, or an explicit solution through
   closure. Depends on #169, #181.
3. **Case (c)** is #182.
