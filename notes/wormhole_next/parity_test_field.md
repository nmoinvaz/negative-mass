# The 1/n expansion fixes no ghost-sector rate: the parity induction for the test field (#35)

Script: `parity_test_field.py`, runner `parity_test_field.sh`, output of record `parity_test_field.log`. Raw output
(logs of every run, development runs, README with the declared criteria): `negative-mass-raw/I35-mac`.

## Result

For a massless test field on the D = ∞ critical solution, the 1/n expansion of a growing perturbation e^{μτ}f(θ) has no
solvability condition on μ, on f or on the free functions, through order 4 (CLD's own check, `expand_pert.py`, stops at
order 2). **Checked symbolically** to that order. Every order is a polynomial in x with the parity structure of CLD's
Proposition 1. The all-orders statement is the induction below (**proved** by hand, not independently reviewed, given Proposition 1's
structure for the background, within CLD's ansatz of integer powers of 1/n). So the expansion fixes no growth rate μ of the test
field: not μ = −1, and not any other value. The expansion cannot compute μ∞ or its 1/n corrections order by order. If μ(D)
is analytic in 1/n, they are fixed by terms smaller than every power of 1/n, as for Δ∞ and λ∞ in CLD. That selection has
not been examined for the test field.

The check does not depend on the cubic coefficient or on δc. The full linearization (δc ≠ 0, cubic 3/4), which is
CLD's Proposition 5, has no condition either, and the script reproduces CLD's series for it. What separates the test
field from the full linearization is the identification checks (C3, C5), and those fire as predicted.

## The equations

n = D − 2, ε = 1/n, x the self-similar radius, p = ε^{1/2}P, m = ε^{1/2}M, S = P + M, D = P − M, c = 1 − Σεᵏ Gₖ,
b − 1 = B = Σεᵏ Bₖ, ω = Σεᵏ ωₖ. CLD's equations (README, `hp/src/model.rs`), G = (n − 1)cB:

```
E1  x c_x = G                   E2  x B_x = (1 + B)(p² + m²) − (n − 1)(1 + B)B
E3  x(x − c) p_x = −x ∂τ p + G p − c p + (n/2) c (p + m)
E4  x(x + c) m_x = −x ∂τ m − G m + c m − (n/2) c (p + m)
```

A perturbation e^{μτ}f(θ) has ∂τ → μ + ω∂θ, with μ = Σεᵏμₖ. E3 and E4 are linear in (p, m) given (c, B). A second
massless field obeys the same wave equation on the same metric, and its stress tensor enters E1 and E2 only at second
order. So the test field is E3 and E4 with the background (c, B) (**argued**; E3 and E4 are CLD's and are not rederived
here). The full linearization adds δc and δB. The sum and difference of E3 and E4 at order εᵏ are

```
sum:  x c D_x − c D = x² S_x + x ∂τ S − ((1 − ε)/ε) c B D
diff: S = ε [x² D_x − x c S_x + x ∂τ D] / (c (1 − ε)(1 + B))
```

## The induction for the test field

Background: CLD's Proposition 1 gives, to all orders, Sₖ ∈ x²E, Dₖ − xKₖ ∈ x³·O (odd from x³), Gₖ ∈ E with Gₖ(1) = 0 and
Bₖ₊₁ ∈ x²E. Here E is the even polynomials in x with smooth periodic coefficients, and the background does not depend on
the test field. Test field: D̃₀ = 2xf, S̃₀ = 0, free functions f, K̃ₖ(θ) and numbers μₖ. Hypothesis at order k − 1:
S̃ⱼ ∈ x²E and D̃ⱼ − xK̃ⱼ ∈ x³·O for j < k. Then at order k:

1. S̃ₖ comes from the difference equation at order k − 1. Its numerator is x²D̃_x − xcS̃_x + x∂τD̃, with D̃ ∈ xE, so
   each term is in x²E. The denominator's inverse is a power series in ε with coefficients in E. So S̃ₖ ∈ x²E.
2. D̃ₖ comes from (x∂ₓ − 1)D̃ₖ = R̃ₖ, with R̃ₖ = [x²S̃_x + x∂τS̃]ₖ − [cBD̃]ₖ₊₁ + [cBD̃]ₖ + Σᵢ Gᵢ (x∂ₓ − 1)D̃ₖ₋ᵢ. The first
   two terms are in x³E because S̃ₖ ∈ x²E. The third and fourth are in x³E because B ∈ x²E, c ∈ E and D̃ ∈ xE. In the last
   term (x∂ₓ − 1) annihilates xK̃ⱼ and maps the rest of D̃ⱼ into x³E. So R̃ₖ ∈ x³E, it has no x¹ term, and
   D̃ₖ = x∫R̃ₖ x⁻² dx + xK̃ₖ is odd from x³ plus xK̃ₖ.

Nothing uses the values of μₖ, f or K̃ₖ. With δc ≠ 0 the steps for B̃ₖ₊₁ and G̃ₖ are added (CLD's Proposition 1 proof,
steps 1 and 2 for the perturbation), and they close the same way; the test field needs neither. The code runs the
steps for k ≤ N with every function and number symbolic and asserts the structure at each order (C2).

## What the code checks, and what it does not

| | criterion | status |
|---|---|---|
| C1 | no x⁰ term in the E1 forcing, no x¹ term in R̃ₖ, k ≤ N, background and perturbation | **checked symbolically** to N = 4 |
| C2 | the structure of the induction's hypothesis, asserted at every order | **checked symbolically** to N = 4 |
| C3 | the series solves E1 to E4 as written (not the recast) through ε^N and not at ε^{N+1}; the perturbation against the background (c, B) | **checked symbolically** to N = 4 |
| C4 | the same code in the full-linearization mode equals CLD's `largeD_expand.py` and `expand_pert.py` (sign of G restored) | planted truth: background against `largeD_expand.py` to N = 4, perturbation and `expand_pert.py` to N = 2 |
| C5 | the top-degree part of every order equals the inner heat-system series, test field with cubic 1/4 | **checked symbolically** to N = 4, independent code |

Not covered by the code:
- All orders k > N. That is the induction above, by hand.
- That E3 and E4 with a frozen (c, B) are the test field's equations. The inner limit (C5) agrees with
  `inner_test_field.py`'s reduction of Rozali and Way's system, which is a second route to the same equations, at the
  leading power of x of each order.
- The ansatz: integer powers of ε, p̃ + m̃ = O(ε p̃). The second is forced by the one O(n) term of E3, E4; the first is
  an assumption, as in CLD.
- Regularity at the light cone beyond each order (polynomials are analytic) and any statement about the value of μ∞.
  The expansion is silent on whether μ = −1 occurs.
- Harmonic content: f is any smooth periodic function. The Floquet classes (even or odd harmonics) are not separated.

## First orders (output of record)

With L = μ₀ + ω₀∂θ, the test field:

```
dS₁ = 2x²(L + 1)f
dD₁ = x³[(L + 1)(L + 2)f − 2F²f] + xK̃₁
```

and dG = dB = 0. The full linearization has −6F²f in place of −2F²f, which is the 3/4 against the 1/4 of §1.5.

## Controls

Each control is run once at N = 2 and breaks the check on purpose. The failed set of every run equals the one declared
before the runs (`negative-mass-raw/I35-mac/README.md`, written first), and exit codes are 0 for the test field and the
planted run, 1 for each mutation.

| run | what is broken | failed | passed | first effect |
|---|---|---|---|---|
| test field, N = 2, 3, 4 | nothing | none | C1 to C5 | |
| `--planted` | nothing: full linearization against CLD and the inner full linearization | none | C1 to C5 | |
| `--mutate=dc` | the full linearization (δc ≠ 0) read as the test field | C3, C5 | C1, C2, C4 | D₁: −6F²f against −2F²f |
| `--mutate=cubic34` | inner reference is the δc = 0 linearization, cubic 3/4 | C5 | C1 to C4 | D₁: −2F²f outer, −6F²f inner |
| `--mutate=mux` | μ loses its factor x in the perturbation's equations; the background is untouched | C1, C2, C3, C5 | C4 | condition 2μ₀²f at order 1 |
| `--mutate=taunox` | every ∂τ term loses its factor x, background included | C1 to C5 | | conditions 2ω₀²F'' and 2(μ₀ + ω₀∂θ)²f |

The issue expected the 3/4 coefficient or a δc ≠ 0 term to make the check fail. They do not fail C1: the full
linearization has no solvability condition, as in CLD, because the parity induction does not see those coefficients.
They fail the identification checks. A condition on μ appears only when the parity structure itself is broken, as in
`mux` (the condition is 2μ₀²f = 0 at order 1, and at order 2 μ₀(2μ₀F²f + μ₀K̃₁ + 4μ₁f) = 0).

## Discrepancy with CLD, reported and not fixed

`solver/inner_pert/expand_pert.py` lines 128–129 integrate `rhs / x` for Gₖ, where `solver/largeD_expand.py` line 92
integrates `-rhs / x`. E1 gives x Gₖ,ₓ = −[(1 − ε)cB]ₖ₊₁. So the Gₖ of `expand_pert.py` have the wrong sign, its
c = 1 − ΣεᵏGₖ breaks E1 at order 2, and its G₁, G₂, S₂ and D₂ differ from `largeD_expand.py`'s. Its result of no
conditions is unaffected, since parity does not depend on that sign, and `pert_check3.py` (the numerical λ = 2 check of
Proposition 5) is separate code that imports `pert.py`. The script runs `expand_pert.py` from its text with the sign
restored and also unedited, and prints the difference as a RECORD line. No action is taken in CLD.

## Proposed text for `wormhole_next.md` §1.5 (not applied)

Replace the third bullet by:

> - Proposition 5's argument that the 1/n expansion fixes no growth rate carries over to the test field. It is the same
>   parity induction with δc = 0 (`wormhole_next/parity_test_field.md`). **Checked symbolically** to order 4, two orders
>   beyond CLD's `expand_pert.py`: the formal series of e^{μτ}f(θ) exists at every order for all μ = Σεᵏμₖ, f and Kₖ with
>   no solvability condition, and the series matches the inner system's with the cubic coefficient 1/4 at the leading
>   power of x. The cubic coefficient 3/4 or a δc ≠ 0 term gives a series that fails that match, and also has no
>   condition, as in CLD. The all-orders statement is **proved** by hand within CLD's ansatz. So the expansion fixes no
>   μ, neither −1 nor any other value. If μ∞ is selected at all, it is by terms smaller than any power of 1/n at the
>   light cone, like Δ∞; that has not been computed for the test field.

## Reproduce

From the repository root, with sympy and CLD's clone at `~/Source/negative-mass-i34-cld` (82e991a0):

```
python3 notes/wormhole_next/parity_test_field.py --order 2          # the criterion at CLD's order, 20 s
python3 notes/wormhole_next/parity_test_field.py --order 3 --quiet  # N = 3, 118 s
python3 notes/wormhole_next/parity_test_field.py --order 4 --quiet  # N = 4, 15 min
python3 notes/wormhole_next/parity_test_field.py --order 2 --quiet --mutate=dc        # C3, C5 fail
python3 notes/wormhole_next/parity_test_field.py --order 2 --quiet --mutate=cubic34   # C5 fails
python3 notes/wormhole_next/parity_test_field.py --order 2 --quiet --mutate=mux       # C1 fires
python3 notes/wormhole_next/parity_test_field.py --order 2 --quiet --mutate=taunox    # all fail
python3 notes/wormhole_next/parity_test_field.py --order 2 --quiet --planted          # full linearization
notes/wormhole_next/parity_test_field.sh RAWDIR                                       # every run of record
```

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I35-mac-review`, 0c63ee5f), with criteria declared before any rerun:
- **Reruns.** `parity_test_field.sh` reran N = 2 and 3, the planted run and the four mutations. Every failed set equals the
  declared one, and every log equals the stored one except for its timing field.
- **The induction, read.** Steps 1 and 2 follow from the equations as stated. One point the text leaves implicit:
  [cBD̃]ₖ₊₁ needs D̃ only to order k − 1, because B₁ = 0 (the B equation at order 1 reads B₁ = 0). The code relies on the
  same. No gap. This reading is the independent review of the hand proof; no second code exists for orders above 4.
- **CLD.** The sign of G in `expand_pert.py` is as reported. CLD fixed it (01e45764, its #1113).
- **Follow-ups.** Recommended task 3 is applied (`wormhole_next.md` §1.5). Tasks 1 and 2 are filed as #363 and #364.
