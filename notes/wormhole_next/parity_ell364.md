# The 1/n parity induction for test fields with ℓ ≥ 1 (#364)

Script: `parity_ell364.py`, output of record `parity_ell364_output.txt`. Raw output (every run, development runs, the
README with the declared criteria): `negative-mass-raw/I364-negative-mass-sprite1`. Follows #35
([`parity_test_field.md`](parity_test_field.md)), with the angular term of #36 and #350
([`ghost_l1.md`](ghost_l1.md), [`ghost_dd.md`](ghost_dd.md)).

## Result

**The parity structure is preserved.** For a massless test field ψ ∝ e^{μτ} f(θ) Y_ℓ, ℓ ≥ 1, regular at the centre, on the
D = ∞ critical solution, every order of the 1/n expansion is a polynomial in x with the structure

```
Q_k, S_k ∈ x^ℓ E        D_k ∈ x^{ℓ+1} E        (E = even polynomials in x, smooth periodic coefficients)
```

where q = ε^{1/2}Q is the field, S = P + M = x Q_x and D = P − M. The parity of each order is that of x^ℓ (S, Q) and of
x^{ℓ+1} (D). At ℓ = 0 it is #35's S ∈ x²E, D − xK ∈ x³·O. No solvability condition arises on μ, on the free functions
q_k(θ) or on the background: the expansion fixes no growth rate μ for any ℓ ≥ 1, as for ℓ = 0.

- **Checked symbolically** to N = 2 at ℓ = 1, 2, 3 and for symbolic ℓ (reg and con modes), and to N = 3 at ℓ = 1 and 2.
  Every order of every series is asserted, not assumed (C1 to C4).
- **Proved** by hand for all orders, below (not independently reviewed), given CLD's Proposition 1 for the background and
  the ansatz of integer powers of 1/n, as in #35.
- The ℓ = 0 limit reproduces #35's series term by term (C0, N = 2 and 3), and the ℓ → 0 limit of the symbolic series
  equals the ℓ = 0 series built the same way (C0b).

**What breaks, and why it is not the test field.** #35's setting taken literally adds the free solutions xK_k of the sum
equation to D_k. For ℓ ≥ 1 that breaks the structure at order 1, through K₀ = 2f: the Q equation at order 1 gets the
source 2(1 + μ₀ + ω₀∂θ) f · x², which is below x^ℓ or of the wrong parity for ℓ ≠ 2 (ℓ = 1, 3 run; ℓ ≥ 4 has the x² below x^ℓ) and is resonant
(a log x in Q, condition (1 + μ₀ + ω₀∂θ) f = 0) at ℓ = 2. These xK_k are not part of the ℓ ≥ 1 field. The constraint
T q + (p + m) = c (p − m)/x of #36 fixes them: for ℓ ≥ 1 it forces K_k = 0 (Φ₀ = 2f in the free run). So the free runs
are a finding about the extended setting, and the field's own structure is the one above.

## The equations

#35's E1 to E4 with ε = 1/n, S, D, c, b = 1 + B = a². The ℓ term is `−(L/2) c a² q` on the right of E3 and the opposite
sign on E4, L = ℓ(ℓ + n − 1), with

```
x q_x = p + m           T q + (p + m) = c (p − m) / x           T = ∂τ = μ + ω∂θ
```

(#36 §1, #350 §1; taken from them and not rederived, as E3 and E4 are in #35.) With q = ε^{1/2}Q, Λ = εL = ℓ + ε ℓ(ℓ − 1):

```
(A)  x c D_x − c D = x² S_x + x ∂τ S − ((1 − ε)/ε) c B D            (#35's sum equation, unchanged)
(B)  (1 − ε) S − Λ Q = ε [x² D_x − x c S_x + x ∂τ D] / (c b),        S = x Q_x
```

The ℓ term has opposite signs in E3 and E4, so it drops out of their sum. In the difference it enters as Λ c b Q and the
factor c b cancels against the one on the right. Order by order, with N = x²D_x − x c S_x + x ∂τ D:

```
(x∂x − ℓ) Q_k = S_{k−1} + ℓ(ℓ − 1) Q_{k−1} + [N/(c b)]_{k−1}                   Q_0 = x^ℓ q_0(θ)
(x∂x − 1) D_k = R_k = [x²S_x + x∂τ S]_k − [cBD]_{k+1} + [cBD]_k − Σ_{i≥1} c_i (x∂x − 1) D_{k−i}
```

The homogeneous solution of the first is x^ℓ q_k(θ), a free function at each order. The homogeneous solution of the second
is xK_k, the freedom of #35.

## The induction (ℓ ≥ 1, K_k = 0)

Background: CLD's Proposition 1 as used in #35: c_i = −G_i ∈ E (c₀ = 1), B_i ∈ x²E, B₀ = B₁ = 0. Hypothesis at order
k − 1: Q_j, S_j ∈ x^ℓE and D_j ∈ x^{ℓ+1}E for j < k.

0. **Order 0.** Q₀ = x^ℓ q₀, S₀ = ℓ x^ℓ q₀. R₀ = [x²S_x + x∂τ S]₀ = ℓ x^{ℓ+1}(ℓ + T₀) q₀, so
   D₀ = x^{ℓ+1}(ℓ + T₀) q₀ with T₀ = μ₀ + ω₀∂θ. No inverse of T₀ appears anywhere.
1. **Q_k.** N is a sum of x²D_x and x∂τD, both in x^{ℓ+2}E, and −x c S_x. Dividing by c b, the c cancels in the last:
   [N/(c b)]_{k−1} = −[x S_x / b]_{k−1} + x^{ℓ+2}E. Since 1/b = 1 + x²E, −[xS_x/b]_{k−1} = −x S_{k−1,x} + x^{ℓ+2}E. With
   S = x Q_x and s = x∂x the source is
   ```
   S_{k−1} − x S_{k−1,x} + ℓ(ℓ − 1) Q_{k−1} + x^{ℓ+2}E = −(s − ℓ)(s + ℓ − 1) Q_{k−1} + x^{ℓ+2}E ∈ x^{ℓ+2}E
   ```
   because s² − s − ℓ(ℓ − 1) = (s − ℓ)(s + ℓ − 1) and (s − ℓ) maps x^{ℓ+2j} to 2j x^{ℓ+2j}, so it kills the x^ℓ term of
   Q_{k−1}. The x^ℓ coefficient of the source, the only resonant one, vanishes identically. This is the exact centre
   exponent: at x = 0 the system has exponents ℓ and −(ℓ + n − 1), the roots of s² + (n − 1)s − L = (s − ℓ)(s + ℓ + n − 1).
   Inverting (s − ℓ) on x^{ℓ+2j}, j ≥ 1, divides by 2j. So Q_k ∈ x^ℓE with the free x^ℓ q_k, and S_k = x Q_{k,x} ∈ x^ℓE.
2. **D_k.** In R_k, x²S_x and x∂τS are in x^{ℓ+1}E. [cBD]_{k+1} needs D_j only for j ≤ k − 1 (B₁ = 0) and is in x^{ℓ+3}E, as
   is [cBD]_k. In the last term (x∂x − 1) keeps x^{ℓ+1}E and c_i ∈ E. So R_k ∈ x^{ℓ+1}E. It has no x¹ term (ℓ ≥ 1), and
   (x∂x − 1) on x^{ℓ+1+2j} divides by ℓ + 2j ≠ 0. So D_k ∈ x^{ℓ+1}E, with no free function.
3. **The constraint holds.** Let Φ = c D/x − T Q − S. Using (A) and S = x Q_x, x∂x(c D/x) = x S_x + T S = x∂x(T Q + S), so
   x∂xΦ = 0: Φ does not depend on x, order by order. For ℓ ≥ 1 Q, S ∈ x^ℓE and D ∈ x^{ℓ+1}E make Φ ∈ x^ℓE, which has no x⁰
   term, so Φ = 0. For ℓ = 0 the constant is the x⁰ term, c(0) × (x¹ coefficient of D) − T × (x⁰ coefficient of Q): the one relation
   between K_k and q_k that #35 leaves open (the free run at ℓ = 0 shows Φ₀ = 2f − T₀q₀).

Nothing uses the values of μ_k, ω_k, F, q_k. Step 1 holds because Λ = ℓ + ε ℓ(ℓ − 1) exactly: the mutations below that
change the ε coefficient break it at order 1.

## What the code checks, and what it does not

| | criterion | status |
|---|---|---|
| C0 | background equals #35's S, D, G, B term by term; at ℓ = 0 free the test field equals #35's; C0b: ℓ → 0 of the symbolic con series equals the ℓ = 0 con series | **checked symbolically** to N = 2 (3 at ℓ = 0) |
| C1 | no resonant term (x¹ in A, x^ℓ in B), orders ≤ N | **checked symbolically**, see Controls |
| C2 | Q_k, S_k ∈ x^ℓE, D_k ∈ x^{ℓ+1}E (ℓ = 0: #35's) | **checked symbolically** |
| C3 | the series solves E3, E4 with the ℓ term in raw form, E1, E2; S = x Q_x | **checked symbolically** |
| C4 | Φ = 0 (reg, free); (A) holds for the D built from the constraint (con) | **checked symbolically** |

C3 assembles E3 and E4 from the raw equations (P, M, not the sum and difference) and uses the true Λ whatever the
construction used, so it fails for every wrong ℓ term. C4 does not see the ℓ term: Φ is an integral of (A) alone (step 3).

Not covered:
- All orders k > N: that is the induction above, by hand.
- That E3, E4 with the ℓ term and the constraint are the test field's equations. They are #36's and #350's. The centre
  exponents ℓ and −(ℓ + n − 1) agree with the Laplacian on R^{n+1}, the flat limit, which is the only independent check
  here. #35's inner-limit check (its C5) and the CLD comparison (its C4) are not repeated: the inner heat system with the
  ℓ term is not derived here.
- The ansatz of integer powers of ε, and CLD's Proposition 1 for the background.
- Orders above N = 3 (N = 4 would run about 45 min here), ℓ ≥ 4 (the induction covers them), non-integer ℓ.
- Whether μ = −1 or any value is selected by terms smaller than every power of 1/n. The expansion is silent.

## First orders

With T = μ₀ + ω₀∂θ, any ℓ ≥ 1 (the symbolic run prints the same):

```
Q₀ = x^ℓ q₀                  S₀ = ℓ x^ℓ q₀                  D₀ = x^{ℓ+1} (ℓ + T) q₀
Q₁ = x^{ℓ+2} (ℓ + T)(ℓ + 1 + T) q₀ / 2 + x^ℓ q₁          S₁ = x Q₁,ₓ
```

D₁ also carries the background through F² (F is #35's background amplitude); the full series are in the raw logs.

## Controls

Every run is `parity_ell364.py --order 2 --quiet …`, the table by `--table`. The failed set of each run equals the one in
`CONFIGS`. Exit codes: 0 when nothing fails, 1 otherwise. The declared sets were written in the raw README. After the
development runs the sets of `mut_shift0`, `mut_signT_con`, `mut_signG` and `mut_shift_limit` were corrected to what the
runs showed, with the reason found: shift at ℓ = 0 does not make a resonance; the constraint with the wrong sign also
breaks the raw check, because D is built from it; a wrong sign of G breaks the constraint through c.

| run (N = 2 unless noted) | what is broken | failed | passed | first effect |
|---|---|---|---|---|
| ℓ = 1, 2, 3 reg; ℓ = 1, 2 con | nothing | none | C0 to C4 | |
| ℓ = 1, 2 reg, N = 3 | nothing | none | C0 to C4 | 350 s, 343 s |
| ℓ = sym reg, con | nothing | none | C1 to C4 (C0 not run) | 579 s, 160 s |
| ℓ = 0 free, N = 2 and 3 | nothing | none | C0 to C3 (C4 n/a) | #35's series, term by term |
| ℓ = 0 con (C0 run), and its limit against sym con (C0 not run) | nothing | none | C1 to C4, C0b | ℓ → 0 of the symbolic series equals the ℓ = 0 series |
| ℓ = 1 free | #35's free xK_k kept | C2, C4 | C0, C1, C3 | x² term in Q₁, coefficient 2(1 + T₀)f; Φ₀ = 2f |
| ℓ = 2 free | same | C1, C3, C4 | C0, C2 | log x in Q at order 1, condition (1 + T₀)f = 0 |
| ℓ = 3 free | same | C2, C4 | C0, C1, C3 | x² term in Q₁ |
| `signL` | Λ → −Λ | C1, C2, C3 | C0, C4 | Q₀ = x^{−ℓ}; resonance −2q₀ at x^{−1} |
| `halfL` | Λ → 2Λ (L/2 → L) | C1, C2, C3 | C0, C4 | Q₀ = x^{2ℓ}; resonance −2q₀ at x² |
| `shift` | ℓ → ℓ + 1 inside Λ | C2, C3 | C0, C1, C4 | Q₀ = x^{ℓ+1}, wrong parity |
| `shift` at ℓ = 0 free | same | C0, C2, C3 | C1 | S₀ = x q₀ ≠ #35's 0 |
| `coefL` | Λ₁ = ℓ(ℓ + 1) for ℓ(ℓ − 1) | C1, C3 | C0, C2, C4 | resonance 2ℓ q₀ x^ℓ at order 1 (ℓ = 1: 2q₀) |
| `noc` | ℓ term without its factor c | C1, C3 | C0, C2, C4 | resonance F²q₀ at order 1 |
| `noa2` | ℓ term without its factor a² | C3 | C0, C1, C2, C4 | E3, E4 residual at order 2, not 3 |
| `signT`, reg | T → −T in the constraint | C4 | C0 to C3 | Φ ≠ 0 |
| `signT`, con | same, D built from it | C3, C4 | C0 to C2 | (A) fails; raw E3, E4 fail |
| `signG` | c = 1 + Σε^kG_k | C0, C3, C4 | C1, C2 | background differs from #35 |
| `shift` at ℓ = 0 con against sym con | same | C0b, C2, C3 | C1, C4 | limit differs |

The ℓ term is tested by `signL`, `halfL`, `shift`, `coefL`, `noc` and `noa2`, each of which fires at least C3. C1 and C2 miss
`noa2`, which keeps the structure and the resonance cancellation (b = 1 + x²E); only the raw equations, which carry the true
a², see it. C4 does not fire on any ℓ-term mutation (step 3). One unseeded run of `shift` at ℓ = 0 against the symbolic
series took over 11 min of CPU and was stopped. It did not repeat under hash seeds 0 to 3 (29 s each) and the cause was not
found; the table now fixes PYTHONHASHSEED = 0.

## Proposed text for `wormhole_next.md` §2.6 (not applied)

Append to the non-spherical ghost-mode bullet:

> The 1/n parity induction of `wormhole_next/parity_ell364.md` carries over to ℓ ≥ 1 test fields: Q, S ∈ x^ℓE and
> D ∈ x^{ℓ+1}E at every order, no solvability condition on μ (**checked symbolically** to order 3 at ℓ = 1, 2 and to
> order 2 for symbolic ℓ, **proved** by hand for all orders within CLD's ansatz). The expansion fixes no ℓ ≥ 1 growth
> rate either. The free x K_k of #35 are not part of the ℓ ≥ 1 field: the constraint removes them, and kept they break
> the structure at order 1.

## Reproduce

From the repository root, with `PY` = a Python with sympy 1.14:

```
python3 notes/wormhole_next/parity_ell364.py --order 2 --ell 1 --mode reg               # 35 s
python3 notes/wormhole_next/parity_ell364.py --order 2 --ell sym --mode reg --no35      # 10 min
python3 notes/wormhole_next/parity_ell364.py --order 3 --ell 1 --mode reg --quiet       # 6 min
python3 notes/wormhole_next/parity_ell364.py --order 2 --ell 1 --mode reg --mutate coefL --quiet    # C1, C3 fire
python3 notes/wormhole_next/parity_ell364.py --table --raw RAWDIR                       # every run of record, about 35 min
```

`parity_test_field.py` is run unchanged from its text (not imported: it parses arguments and exits at module level), with
`--order N --quiet` and no CLD clone, so its C4 is not evaluated. No choptuik-large-d code is run. What the new script
copies from `parity_test_field.py`: the `Ser` class, the series helpers, `xcoef`, the background construction and the
raw-residual form of E1 to E4.

*Review (#586, [`review_parity364.md`](review_parity364.md)):* steps 0 to 3 are confirmed, with no error. Two gaps in the text,
none in the result: step 3's x-independence of Φ = cD/x − TQ − S also needs E1 (x c_x = G), which cancels the −GD term of (A)
(x · x∂ₓΦ = A_res + D · E1_res, checked symbolically); and "the constraint forces K_k = 0" needs the converse direction, a short
induction (if K_j = 0 for j < k, then Φ_k at x = 0 is K_k), written in the review and checked at k = 0, 1. With the constraint,
D_k = x[(TQ + S)/c]_k ∈ x^{ℓ+1}E directly, a shorter route to step 2.
