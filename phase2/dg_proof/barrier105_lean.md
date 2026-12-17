# #572: #105's barrier lemma in Lean

The barrier lemma of Theorem 4 ([shape105.md](shape105.md), "Lemma (barrier)"; [RESULTS.md](RESULTS.md) §4.6, bullet
(W)) is formalized in [lean/NegativeMass/Barrier105.lean](../../lean/NegativeMass/Barrier105.lean). This note states
what the Lean proves, how it maps onto the lemma and onto Steps 3 and 5 of Theorem 4, and which hypotheses each side
names. Build and checks, from `lean/`:

    lake build                           # exit 0, with warningAsError (a sorry fails it)
    lake env lean scripts/Axioms.lean    # every theorem: propext, Classical.choice, Quot.sound
    python3 scripts/mutate.py            # 22 mutations, each must fail to build; RESULT PASS

## 1. What the Lean proves

All functions are ℝ → ℝ and x is a real variable. "F has derivative d at x" is Mathlib's two-sided `HasDerivAt F d x`.
h stands for √(V(x)/2) (Mathlib's `Real.sqrt`). An interval is a set J with `J.OrdConnected` (it contains [a, b]
whenever it contains a and b).

| theorem | hypotheses | conclusion |
|---|---|---|
| `abs_lt_four_h_cubed` | h > 0, h² = V/2, 2V³ − V′² > 0 (reals) | \|V′\| < 4h³ |
| `barrier_up_deriv` | at the point x: g has derivative V(x) − g(x)², V has derivative V′, V(x) > 0, 2V(x)³ − V′² > 0, g(x) = h | y ↦ g(y) − √(V(y)/2) has derivative (4h³ − V′)/(4h) at x, and it is > 0 |
| `barrier_down_deriv` | the same, with −g(x) = h | y ↦ −g(y) − √(V(y)/2) has derivative −(4h³ + V′)/(4h) at x, and it is < 0 |
| `cross_up` | F(x) = 0, F has derivative d > 0 at x | F < 0 on a left neighborhood (x − δ, x) and F > 0 on a right one (x, x + δ) |
| `cross_down` | F(x) = 0, F has derivative d < 0 at x | F > 0 just left of x, F < 0 just right |
| `barrier_up` | as `barrier_up_deriv` | g − h < 0 just left of x and g − h > 0 just right: a strict upward crossing |
| `barrier_down` | as `barrier_down_deriv` | −g − h > 0 just left of x and < 0 just right: a strict downward crossing |
| `pos_of_cross_up` | J an interval, F continuous on J, at every zero t ∈ J of F some derivative d > 0; a ∈ J, F(a) > 0 | F(t) > 0 for every t ∈ J with t ≥ a |
| `zero_unique_of_cross_down` | J an interval, F continuous on J, at every zero of F in J some derivative d < 0 | F has at most one zero in J |
| `barrier_up_interval` | J an interval; at every x ∈ J: g has derivative V(x) − g(x)², V has derivative V′(x), V(x) > 0, 2V(x)³ − V′(x)² > 0; a ∈ J, g(a) − h(a) > 0 | g − h > 0 at every t ∈ J with t ≥ a |
| `barrier_down_interval` | the same hypotheses on J | −g − h has at most one zero in J |

`pos_of_cross_up` is the "first zero" argument: if F(t) ≤ 0 for some t > a, the zeros of F in [a, t] form a nonempty
compact set (intermediate value theorem), its least element c has F > 0 on [a, c), and F′(c) > 0 puts F < 0 just left
of c. `zero_unique_of_cross_down` applies it to −F from a point just right of the first of two zeros. The interval
forms get the continuity of g − h on J from the derivatives of g and V and from V > 0.

**Trusted code:** the Lean v4.34.1 kernel and Mathlib v4.34.1 (its real numbers, `HasDerivAt`, `Real.sqrt`, filters,
and the theorems used: the derivative of √, the slope form of a derivative, the intermediate value theorem on [a, b],
the least element of a compact set). Axioms: `propext`, `Classical.choice`, `Quot.sound` only, for all 11 theorems.

## 2. How it maps onto the lemma

shape105.md: "Let J be an interval on which V > 0 and W > 0, and h = √(V/2). (up) If g > 0 on J, every zero of g − h
in J is a strict upward crossing. (down) If g < 0 on J, every zero of −g − h in J is a strict downward crossing."

| shape105.md | Lean |
|---|---|
| the coordinate x (d/dx = c²(2+ερ)/ρ · d/dρ) and ′ = d/dx | the real variable of g and V, and `HasDerivAt` in it |
| V_x | V′, with `HasDerivAt V V' x` |
| W = 2V³ − V_x² | `2 * V x ^ 3 - V' ^ 2` |
| h = √(V/2) | `√(V x / 2)` |
| g′ = V − g² | `HasDerivAt g (V x - g x ^ 2) x` |
| a zero of g − h (of −g − h) | `g x = √(V x / 2)` (`-g x = √(V x / 2)`) |
| strict upward crossing | the derivative of g − h is > 0 (`barrier_up_deriv`) and g − h changes sign from − to + (`barrier_up`) |
| strict downward crossing | the derivative of −g − h is < 0 (`barrier_down_deriv`) and −g − h changes sign from + to − (`barrier_down`) |

The algebra is the note's: at the zero g² = h², so g′ = V − h² = h², h′ = V_x/(4h), and (4h³)² = 16h⁶ = 2V³ > V_x²
gives 4h³ > |V_x|.

**Hypotheses the note leaves implicit, which the Lean names.** None of them is a gap in Theorem 4; each is supplied
there.
1. V is differentiable at the zero (V_x exists). Theorem 4: V = 8c⁴(2+ερ)N_Z/(ρ⁴(ρ−6)²) is rational in ρ and ρ is
   smooth in x, so V is differentiable on (0, r_s) and (r_s, ∞).
2. g is differentiable at the zero with g′ = V − g². The lemma does not list it; the proof says "g′ = V − g²" and
   Theorem 4's proof provides it on (0, r_s) and (r_s, ∞) from (Z), since ψ₀ is smooth with no zero there.
3. V > 0 at the zero, so that h > 0 and h is differentiable there. The lemma has it as "V > 0 on J".
4. The derivatives are two-sided, so every point of J must be interior to the set where g and V are differentiable.
   In Theorem 4, J lies in the open sets (0, r_s) or (r_s, ∞), so this holds at J's ends too (for example at ρ = 5).
5. For the interval forms: J is an interval in x, and g − h is continuous on J. Theorem 4's intervals are in ρ; x is
   a continuous, strictly increasing function of ρ (dρ/dx = c²(2+ερ)/ρ > 0), so the image of an interval is an interval
   and "right of" is the same in both. Continuity follows from 1 to 3.

**Hypotheses the note lists that the Lean does not use.** "g > 0 on J" in (up) and "g < 0 on J" in (down): at a zero of
g − h, g = h > 0 holds by itself, and at a zero of −g − h, g = −h < 0. Theorem 4 uses the sign of g outside the lemma,
for sign V̂ = sign(g − h) on [5, 6) and sign V̂ = sign(−g − h) on (r_s, r_*). Also, the pointwise statements need V > 0
and W > 0 only at the zero, not on J. This is a difference of wording, not of truth: the lemma as written is implied by
the Lean statements.

## 3. What Theorem 4 needs, and what of it the Lean covers

| step of Theorem 4 | what it takes from the lemma | Lean | outside the Lean |
|---|---|---|---|
| Step 3, [5, 6) | g − h > 0 at ρ = 5 and no zero in (5, 6), since "at the first one it would cross downward or touch" | `barrier_up_interval` with J the x-image of [5, 6) and a = x(ρ = 5) | g − h > 0 at ρ = 5 (Step 2); V > 0 on [5, 6) (W3); W > 0 on [5, 6) (W1, W2); (Z); sign V̂ = sign(g − h) from g > 0 |
| Step 5, (r_s, r_*) | at most one zero of −g − h | `barrier_down_interval` with J the x-image of (r_s, r_*) | existence of the zero (intermediate value theorem, from −g − h > 0 just right of r_s by Step 4 and −g − h = −h < 0 at r_*); V > 0 (P1); W > 0 on (6, ∞) (W1, W2); (Z) |
| Step 5, simplicity | (−g − h)′ ≠ 0 at r_low, in V̂′ = 2(−g − h)′(h − g) | `barrier_down_deriv`: (−g − h)′(r_low) < 0 | the product rule for V̂ = 2(−g − h)(h − g), and h − g > 0 |

The Lean does not prove W > 0 (that is the polynomial positivity W1, W2 of `shape105_proof.py`, *checked symbolically*),
V > 0, the Riccati equation, the change of variable ρ ↔ x, the signs of g (§3), or Steps 1, 2, 4 and 6. Its
statements are written from shape105.md's lemma and proof, so it checks the same argument; it is not an independent
proof strategy. #571's review confirmed the lemma by hand (`review_shape105.md`, row 2).

## 4. Controls

`python3 scripts/mutate.py` compiles each Lean file unmutated (exit 0), then once per mutation, and expects each copy to
fail. The 13 mutations below are new in #572; each makes a statement false, with the counterexample named. The run
also repeats the 9 earlier mutations of TanhWall.lean and MinimalSplit.lean.

| mutation | changed statement | why it is false | result |
|---|---|---|---|
| `four-to-two` | `abs_lt_four_h_cubed` with \|V′\| < 2h³ | h = 1, V = 2, V′ = 3: W = 7 > 0, 3 > 2 | fails, exit 1, first error at line 36 |
| `w-nonneg` | `barrier_up_deriv` with W ≥ 0 | V = 2 + 4(y − x), g = 1 + (y − x): W = 0, slope 0 | fails, exit 1, first error at line 49 |
| `w-neg` | `barrier_up_deriv` with W < 0 (the issue's control) | V = 2 + 5(y − x), g = 1 + (y − x): slope −1/4 | fails, exit 1, first error at line 49 |
| `riccati-plus` | `barrier_up_deriv` with g′ = V + g² | the slope is then 3h² − V′/(4h), not h² − V′/(4h) | fails, exit 1, first error at line 53 |
| `down-deriv-pos` | `barrier_down_deriv` claiming a positive slope | V = 2, g = −1 + (y − x): slope −1 | fails, exit 1, first error at line 65 |
| `cross-d0` | `cross_up` with d ≥ 0 | F = −(y − x)² touches from below | fails, exit 1, first error at line 77 |
| `up-flip` | `barrier_up` crossing downward (the issue's control) | V = 2, g = 1 + (y − x): g − h = y − x | fails, exit 1, first error at line 97 |
| `zero-off` | `barrier_up` at g = √V instead of g = h | V = 2, g = √2: g − h > 0 on both sides | fails, exit 1, first error at line 96 |
| `down-flip` | `barrier_down` crossing upward | V = 2, g = −1 + (y − x): −g − h = −(y − x) | fails, exit 1, first error at line 104 |
| `pos-left` | `pos_of_cross_up` to the left of a | F = y, J = ℝ, a = 1: F(−1) = −1 | fails, exit 1, first error at line 122 |
| `j-noconn` | `zero_unique_of_cross_down` without J an interval | F = −sin πy on (−1/2, 1/2) ∪ (3/2, 5/2): zeros 0 and 2, slope −π at both | fails, exit 1, first error at line 149 |
| `start-zero` | `barrier_up_interval` from g − h ≥ 0 at a | V = 2, g = √2 tanh(√2 y) (g′ = 2 − g² on ℝ), a where g = 1 | fails, exit 1, first error at line 171 |
| `down-lt` | `barrier_down_interval` claiming s < t | the same g, s = t where g = −1 | fails, exit 1, first error at line 184 |

Run of 2026-12-17 on the Mac: the three baselines compile, all 22 mutations fail (the 9 earlier ones as before), and
the script prints `RESULT PASS` and exits 0. Each first error above lies inside the mutated theorem (line numbers of
the unmutated file). Since each mutated statement is false, no proof of it exists, so the build must fail; where it
fails is incidental. `j-noconn`, for example, fails where the proof uses the interval property it lost.

## 5. Proposed status change for RESULTS.md §4.6

At the end of bullet (W), after "since there g′ = h² and 4h³ > |V_x|.", add:

> This crossing step, with the first-zero and at-most-one-zero arguments of Steps 3 and 5, is *certified* in Lean
> (`lean/NegativeMass/Barrier105.lean`, #572; trusted code: the Lean v4.34.1 kernel and Mathlib v4.34.1).

RESULTS.md is not changed by #572.
