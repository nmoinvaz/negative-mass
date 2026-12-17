# Independent review of #364's parity induction for ℓ ≥ 1 test fields (#586)

Script: `review_parity364.py`, output of record `review_parity364_output.txt`. Raw output and the README with the
criteria declared before the runs: `negative-mass-raw/I586-negative-mass-sprite2`. Reviews steps 0 to 3 of
[`parity_ell364.md`](parity_ell364.md). The code was written without reading or running `parity_ell364.py` or
`parity_test_field.py`. What it shares with them is the equations E1, E3, E4 and the constraint of #35 and #36 (see
Hypotheses). No choptuik-large-d code is run.

## Result

**Every step of the hand induction is confirmed. No error found. Two gaps in what the text says, no gap in what is true.**

| step | claim | verdict | status |
|---|---|---|---|
| 0 | Q₀ = x^ℓ q₀, S₀ = ℓ x^ℓ q₀, D₀ = x^{ℓ+1}(ℓ + T₀) q₀ | confirmed | **checked symbolically** |
| 1 | Q_k, S_k ∈ x^ℓE, identity, no x^ℓ resonance | confirmed | identity **proved** by hand; supports **checked symbolically** to N = 3 |
| 2 | D_k ∈ x^{ℓ+1}E, no x¹ resonance, no free function | confirmed | **checked symbolically** to N = 3 |
| 3a | Φ = cD/x − TQ − S is independent of x | confirmed, with a gap: the proof also uses E1, which the text does not name | exact identity **checked symbolically** |
| 3b | with K_k = 0, Φ = 0 (ℓ ≥ 1) | confirmed | **checked symbolically** to N = 3 |
| 3c | the constraint forces K_k = 0 | gap: the converse is not argued in step 3, it needs the induction below | **checked symbolically** for k = 0 (ℓ = 1, 2, 3) and k = 1 |

"Confirmed" means the step follows from the equations as stated and agrees with code that does not use the note's recursion.
"Gap" means the claim is true on the evidence here and the text leaves a step out.

## The three items the issue names

**1. The identity.** On x^m, s² − s − ℓ(ℓ − 1) = m² − m − ℓ(ℓ − 1) = (m − ℓ)(m + ℓ − 1), and on x^{ℓ+2j} the factor
(s − ℓ) gives 2j. The code checks it for symbolic ℓ and m and as operators on a generic f(x). The centre exponents are
also right: s² + (n − 1)s − ℓ(ℓ + n − 1) = (s − ℓ)(s + ℓ + n − 1). In the induction the identity is used in the form
S_{k−1} − xS_{k−1,x} + ℓ(ℓ − 1)Q_{k−1} = −(s − ℓ)(s + ℓ − 1)Q_{k−1}, with S = sQ. At order 1 this piece is exactly zero
(the code's support list for it is empty), at order 2 it is in x^{ℓ+2}E.

**2. The support of each source piece.** The code splits every source into the pieces the induction uses and asserts the
support of each, on a generic background (below). Powers of x that occur at ℓ = 1 and 2, N = 2:

| source | claimed | ℓ = 1 | ℓ = 2 |
|---|---|---|---|
| Q₁ source: S₀ − xS₀,ₓ + ℓ(ℓ−1)Q₀ | empty | none | none |
| Q₁ source: (x²D₀,ₓ + xTD₀)/(cb) | x^{ℓ+2}E | 3 | 4 |
| Q₂ source, same two pieces and −(1/b − 1)xS,ₓ | x^{ℓ+2}E | 3, 5, 7 | 4, 6, 8 |
| D₁: x²S₁,ₓ + xTS₁ − [cBD]₂ + [cBD]₁ − c₁(s−1)D₀ | x^{ℓ+1}E, no x¹ | 2, 4, 6 | 3, 5, 7 |
| D₂, same | x^{ℓ+1}E, no x¹ | 2 to 10 even | 3 to 11 odd |
| Q_k, S_k (k = 0, 1, 2) | x^ℓE | 1; 1, 3; 1 to 7 odd | 2; 2, 4; 2 to 8 even |
| D_k (k = 0, 1, 2) | x^{ℓ+1}E | 2; 2 to 6; 2 to 10 | 3; 3 to 7; 3 to 11 |

Two points the text leaves implicit and which hold: [cBD]_{k+1} contains no D_k only because B₀ = B₁ = 0 (the mutation
`noB1` fires), and the θ-derivative in T does not change the x-support of a coefficient.

**3. The constraint.** For generic Q, D, c, B the code verifies the exact identity

```
x · x∂ₓΦ = A_res + D · E1_res        A_res = x c D_x − c D − (x²S_x + xTS − GD),   E1_res = x c_x − G
```

with S = xQ_x. So Φ is independent of x as soon as the sum equation (A) **and E1** hold. The note's step 3 says "Using (A)
and S = xQ_x"; the −GD term of (A) cancels against x c_x D only through E1, which is not named (gap 1). E2 and the
background P, M are not used.

For ℓ ≥ 1 and the structure, Φ ∈ x^ℓE has no x⁰ term, so Φ = 0: the D built from (A) with K_k = 0 satisfies the
constraint (checked in mode `reg`), and D built from the constraint, D = x(TQ + S)/c, satisfies (A) (mode `con`).

That the constraint *forces* K_k = 0 is an induction the text does not write (gap 2). If K_j = 0 for j < k, then Q_k, S_k ∈
x^ℓE, and the x⁰ coefficient of Φ_k is c₀ K_k = K_k, because the x¹ coefficient of D_{k−i}, i ≥ 1, is zero and TQ_k + S_k
has no x⁰ term. Φ_k = 0 then gives K_k = 0. The free-K run confirms the two ends of it: Φ₀ = K₀ at ℓ = 1, 2, 3, and
Φ₁(x = 0) = K₁ + c₁(0)K₀. Φ stays independent of x in the free run even where the structure of Q breaks (ℓ = 1, 3, and
ℓ = 2 with the log at order 1 left out), as the identity says it must.

A simpler route to step 2, which makes the induction shorter: with the constraint, D_k = x[(TQ + S)/c]_k ∈ x^{ℓ+1}E at
once, since 1/c ∈ E. Step 2's integration of (A) then only shows the two constructions agree, which step 3 does.

## Independent rederivation (orders 1 and 2, ℓ = 1, 2)

Three separately written routes, none using the note's code:

- **Recursion (A)/(B)** on a generic background: c₀ = 1; B₀ = B₁ = 0; B_j = x²(β_{j0}(θ) + β_{j1}(θ)x²) for j ≥ 2;
  c_i from E1 with free constants γ_i(θ). All of q_k, μ_k, ω_k and the background functions are symbolic. Not the critical
  solution: only the class of the induction's hypothesis. Run for ℓ = 1, 2, 3 at N = 2 and ℓ = 1, 2 at N = 3.
- **Raw residuals**: the series is substituted into E1, E3, E4 as written (ℓ term with the true Λ, c, b, G; not the sum
  and difference) and the residual is zero through ε^N. This is the check that sees every wrong coefficient.
- **Undetermined coefficients** (`--check ansatz`): Q_k and D_k are polynomials with every power x⁰ to x^J allowed, T = μ
  (no θ dependence), and E3, E4, the constraint and S = xQ_x are solved order by order with no use of (A), (B), the
  integral form of the constraint or the parity classes. The solution exists, is unique up to the x^ℓ coefficient of each Q_k,
  has the claimed classes and equals the recursion's series, at ℓ = 1, 2, 3 (N = 2) and ℓ = 1, 2 (N = 3).

Closed forms at order 1, any ℓ ≥ 1 (T₀ = μ₀ + ω₀∂θ), agreeing with the note's:

```
Q₀ = x^ℓ q₀     S₀ = ℓ x^ℓ q₀     D₀ = x^{ℓ+1}(ℓ + T₀) q₀
Q₁ = x^{ℓ+2}(ℓ + T₀)(ℓ + 1 + T₀) q₀ / 2 + x^ℓ q₁
```

In D₁ the generic background enters through B₂ and c₁(0) = γ₁ only (the term −γ₁(ℓ + T₀)q₀ shows at x^{ℓ+1}, and
(ℓ+T₀)q₁ from the free function). The note's F² is the critical solution's value of B₂ and is not tested here.

**Flat limit of E3, E4** (`--check flat`, c = 1, B = 0): with p, m, D defined from q by the constraint, E3 = (x²/2)W and
E4 = −(x²/2)W, with W the flat wave equation ψ_tt − ψ_rr − (n/r)ψ_r + L ψ/r² = 0 for ψ = (T − t)^{−μ}q(r/(T − t)),
L = ℓ(ℓ + n − 1). So the n/2 term, the sign and size of the ℓ term and the constraint are right in the flat case. The
factors c and a² multiplying the ℓ term are not tested by it.

## Controls

Each run exits 1 and the failed set is shown. The main runs exit 0. Declared before the runs in the raw README, except R6
and the free-K control's role, which I added during development, before the runs of record.

| run | what is broken | failed |
|---|---|---|
| `--check flat --mutate flatsign` | sign of L in E3, E4 | R0 |
| `--check ident --mutate coefL` | ℓ(ℓ + 1) for ℓ(ℓ − 1) | both identity checks |
| `--check derive --mutate signL` | sign of the ℓ term | difference equation (B) |
| `--check constraint --mutate signTphi` | sign of T in Φ | the Φ identity |
| series ℓ = 2 `--mutate coefL` | ℓ(ℓ + 1) in the recursion | resonance, support, raw E3 E4 |
| series ℓ = 2 `--mutate signL` | Λ → −Λ: root −ℓ, Q₀ = x^{−ℓ} | resonance (−2q₀ at ℓ = 1), classes, support, raw, Φ |
| series ℓ = 2 `--mutate dropS` | drop S_{k−1} from the Q source | resonance, support, raw |
| series ℓ = 2 `--mutate dropN` | drop x²D_x from the Q source | raw only |
| series ℓ = 2 `--mutate noB1` | background carries B₁ ≠ 0, ignored | E1, raw, Φ x-dependent, Φ ≠ 0 |
| ansatz ℓ = 2 `--mutate coefL`, `signL` | wrong Λ in the equations solved | equality with the recursion |
| series `--mode free`, ℓ = 1, 2, 3, N = 1 | free xK_k kept (control) | ℓ = 1, 3: classes, support. ℓ = 2: also resonance (1 + T₀)K₀ and raw |

At ℓ = 1 `signL` alone does not fire through the ℓ(ℓ − 1) term, which is 0 there. The sign of ℓ in the root does, and the
run at ℓ = 2 is the one of record. `dropN` keeps the structure and the resonance cancellation, so only the raw residual
sees it, as the note says of `noa2`. The ansatz mutations fire only by the comparison with the recursion built unmutated
(the polynomial system stays solvable); that is their purpose, not a test of solvability.

The free-K control reproduces the note's claims for ℓ = 1, 2, 3: the x² source (1 + T₀)K₀ at order 1, a resonance at ℓ = 2,
and Φ₀ = K₀. One wording point: the note's "(ℓ = 1, 3 run; ℓ ≥ 4 has the x² below x^ℓ)" reads as if ℓ = 3 differed from
ℓ ≥ 4. At ℓ = 3 the x² source is also below x³ (Q₁ has x², x³, x⁵ in the run). Not an error.

## Hypotheses used that the note does not list

1. **E1**, x c_x = G with G = (n − 1)cB, as an exact equation of the background, in step 3 (and in (A)'s G).
2. **T = μ + ω∂θ with μ, ω ε-series of numbers**, so T commutes with s = x∂x and does not change the x-support. The
   coefficients (background and q_k) are smooth in θ, so T keeps them in the same class.
3. **Invertibility**: 1/c and 1/b exist as ε-series with coefficients in E, since c₀ = 1 and b₀ = 1; every order is a
   polynomial in x because the background is (finite degree at each order, Proposition 1).
4. **The leading balance**: Q, S, D all O(ε⁰) with Q₀ ≠ 0 after q = ε^{1/2}Q. It is not #35's p + m = O(εp). It is
   consistent: the O(n) terms of E3, E4 force S₀ = ℓQ₀ (order ε⁰ of (B)), and the code finds no inconsistency. Other
   balances are excluded by the ansatz.
5. **Regular centre means a formal power series in x at each order.** This drops the second centre exponent
   −(ℓ + n − 1), which is not a power series in ε at fixed x. The proof is local at the centre. Behaviour at the light
   cone x = c, and the matching to the outer region, are not addressed (as in #35).
6. **The equations of #36 and #350**: the factor c a² of the ℓ term with a² = b, and the constraint as part of the field's
   definition, are taken from them. The flat limit above confirms the rest, not these two factors. A mutation that drops c
   or a² (the note's `noc`, `noa2`) tests only that the series is consistent with the equations as written.
7. The free functions q_k(θ) are a reparametrization of the free function q₀ at all orders (f = Σ ε^k q_k). The induction
   treats them as free, which is a superset. This does not affect the parity statement.
8. K_k = 0 is a choice in step 2 and forced only through the constraint (gap 2). A reader who keeps the xK_k of #35 gets
   the broken structure of the free-K control.

## Discrepancies

None between this review and the note's results. Two wording gaps (E1 not named in step 3; the converse of step 3 not
argued) and one confusing parenthetical, above. Nothing was changed in the note.

## Reproduce

From this directory, with `PY` = a Python with sympy 1.14:

```
PY -I review_parity364.py --check series --ell 1 --order 2          # 7 s
PY -I review_parity364.py --check series --ell 1 --order 3          # 52 s
PY -I review_parity364.py --check ansatz --ell 2 --order 3          # 26 s
PY -I review_parity364.py --check series --ell 2 --order 2 --mutate coefL    # exit 1
PY -I review_parity364.py --check series --ell 2 --order 1 --mode free       # exit 1
```

All runs of record (about 4.5 min): `review_parity364_output.txt`, produced by the driver `run_all.sh` kept in the raw folder.
