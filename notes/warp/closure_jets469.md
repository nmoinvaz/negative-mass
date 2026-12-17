# Pointwise closure at #176's real λ ≠ 0 jets: the quotient is not flat for any u4

December 2026, issue [#469](https://github.com/nmoinvaz/negative-mass/issues/469). Script [`closure_jets469.py`](closure_jets469.py), its stdout
[`closure_jets469_output.txt`](closure_jets469_output.txt). It builds on [`three_scalars_lambda.md`](three_scalars_lambda.md) (#176, task 3
of its recommendations) and on [`three_scalars.md`](three_scalars.md) (#77, Lemma C and the four stages).

Status words: **checked symbolically** (sympy, exact rationals or high-precision numbers, with a control that fails), **numerical
evidence**, **conditional**. Nothing here is proved by hand except the two short arguments marked so.

## Answer

**No real (jets, u4) point passes all four stages.** At every real jet of #176's system that was found, 64 jets at 15 wall angles, the
algebraic stage passes, L_K M = 0 holds, the potential stage K(λ) = 0 passes, and the closure stage fails at its second sub-test: the 3D Ricci tensor of the
quotient block is nonzero for every real u4 (**numerical evidence**; the block is the slice of M at constant t, and at constant ξ).
The residual stage is not reached, since it needs the fields φ^I, which exist only if closure holds.

- At one jet the Ricci tensor of the block is affine in u4 = r⁴ w⁗, Ric = A + B u4, with four independent components
  (ξξ, ξρ, ρρ, ϕϕ; the others vanish by the symmetry). A u4 that makes the block flat exists iff the four numbers A_i + B_i u4 vanish together,
  that is iff A and B are parallel with the right ratio. The least-squares residual min over u4 of |A + B u4|₂ is at least 0.11 (units r = 1) over all 128 blocks,
  so no real u4 does it, and, since A and B are real, no complex u4 either.
- At the two jets that #176 lists at θ = (3/5, 4/5) the residual is 81.5 (jet A) and 18.1 (jet B) on the slice t = const. The four components vanish at
  four different u4: −126.6, −113.6, −126.0, −122.0 for jet A and −26.9, −6.33, −17.4, −18.7 for jet B.
- **Discrepancy with #176, reported and not fixed there.** #176 states that two of the 12 solutions at θ = (3/5, 4/5) are real. The exact elimination
  here finds **six** real solutions of the same 12 equations at that angle (all with residual below 1e-100 at 110 digits): #176's two, their images under
  (u, k0) → (−u, −k0), and a third pair with u = ±(−1.909, 9.493, 69.63, 1112.4), λ = −24.58. All six pass the independent `lie_numeric` test
  (L_K M = 0 to 1e-62). The count of 12 complex solutions per angle agrees with #176. Over the 15 angles the real counts are 2, 4 or 6, always in pairs.
  #176's sentence "two of them are real" is true of what its random starts found, not of the solution set.

So the answer to #176's task 3 is the first alternative of its acceptance criterion: a nonzero 3D Ricci tensor of the quotient for every u4.

## What was run

Reused unchanged from `three_scalars.py`: `form3` (algebraic stage), `lie_numeric` (the L_K M sub-test of closure, finite differences of M as a field at
120 digits), `ricci_pt` (the Ricci routine inside `closure3`), `wall_frame`, `D_jets`. From `three_scalars_lambda.py`: the 12 equations `eq_list`. Not called:
`closure3` itself, whose kernel step takes the adjugate of an exact rational M and needs exact zeros. Here λ is algebraic and the jets are rounded, so M
has rank 3 only to 1e-55. `ricci_pt` is the part of `closure3` that decides flatness, and it was fed the slice block directly.

1. **Jets, exactly.** At the angle (c, S), with K = (k0, 1, 0) in the frame (K^ρ = 0 and ∂_ξλ = 0, taken from #176, where they were computed
   modulo four primes), the equations are linear in λ (A1), u2 (A2), ly (Bxr) and u3 (Brr), and the A0 equation is linear in u1. That leaves
   polynomials in (u0, k0). A lex Gröbner basis over ℚ is in shape position, with a univariate polynomial in k0 whose genuine factor has degree 12.
   Its real roots are isolated exactly (`sympy.real_roots`) and evaluated at 110 digits. The factor 2k0² − 1 at (3/5, 4/5) is spurious: it sits at the pole k0 u0 = 1.
   The factors k0² + 1, k0 + u0 and k0 u0 − 1 are removed. k0 + u0 cannot vanish at a solution with u1 ≠ 0: A2 reads (k0 + u0)(u2 − u1) = −2u1² at every angle
   (**proved**, from the printed equation). At k0 u0 = 1 the cofactor of u1 in the A0 relation is a constant times (k0² + 1)²/k0, which has no real zero, so no real
   solution has k0 u0 = 1 (the script's `count12` checks this at all 15 angles, control `pole-bad`).
2. **Algebraic stage.** `form3` on the frame Ricci tensor at the jets rounded to 55 digits: λ is a real root, M has rank 3, and the inertia is
   (2,1) for λ < 0 (pattern A) and (1,2) for λ > 0 (pattern B), as Lemma A of #77 requires.
3. **Closure, part 1.** `lie_numeric` at the unrounded jets: L_K M = 0.
4. **Potential stage.** K(λ) = K^ξ ∂_ξλ + K^ρ ∂_ρλ with the gradient of λ from the implicit function theorem (the roots are simple at the 30 jets of `lam_derivs`, |∂F/∂λ| ≥ 1.3e-3),
   not from #176's unknowns; and the finite-difference K(λ) of `lie_numeric`.
5. **Closure, part 2.** The slice t = const (K^t = k0 ≠ 0 at every jet, so it is transverse) has the metric h = N₁₁ dξ² + 2N₁₂ dξ dρ + N₂₂ dρ² − λρ² dϕ²
   with N = R₃ − λη₃ the 3 × 3 block of the frame Ricci tensor and λ(ξ, ρ) the root. The slice ξ = const (K^ξ = 1 − w k0 ≠ 0) is used too.
   Two routes compute the Ricci tensor of the block. The exact route evaluates `ricci_pt` in rational arithmetic at the jets, ∂λ and ∂²λ rounded to 55 digits;
   ∂λ and ∂²λ come from F = det(R₃ − λη₃) = 0 by implicit differentiation. The finite-difference route differences M(ξ, ρ) at 150 digits (the root λ found at nine
   nearby points), shares only `wall_frame` with the first, and runs on all 128 blocks. The exact route runs on 10 blocks (all six jets at (3/5, 4/5), two at (4/5, 3/5), two at (5/13, 12/13)),
   where it agrees with the other to 1.6e-48.

If closure held on a neighborhood of the point, Lemma C of #77 says M descends to a flat quotient, so the induced metric on any transverse slice through the point has
zero Ricci tensor there. So a nonzero Ricci tensor on one transverse slice excludes closure near the point (**proved**, Lemma C). The converse is not claimed:
the test is one necessary condition at one point, with L_K M known to vanish only at the point.

Since the u4 dependence is affine, the six conditions in one unknown that #176 asked for need no scan and no resultant of higher degree: the check is the
rank of the 4 × 2 matrix [A B] together with A. That is exact once A and B are exact. The Ricci tensors are exact rationals at the rounded jets; the
distance of the rounded jets from the algebraic ones is below 1e-54, and the residuals are above 0.11.

## The jets and the residual per angle

At each angle the list has 12 complex solutions and the real ones below. λ < 0 is pattern A, λ > 0 pattern B. The last two columns are the smallest
residual min over u4 of |Ric|₂ over the jets of the angle, for the two slices.

| angle | (c, sin θ) | real jets | λ < 0 / λ > 0 | min residual, t = const | min residual, ξ = const |
|---|---|---|---|---|---|
| a | (3/5, 4/5) | 6 | 4 / 2 | 18.1 | 2.61 |
| b | (4/5, 3/5) | 2 | 2 / 0 | 1.16e+03 | 956 |
| f | (5/13, 12/13) | 4 | 2 / 2 | 8.86 | 20.1 |
| h | (8/17, 15/17) | 6 | 2 / 4 | 8.09 | 0.11 |
| i | (12/13, 5/13) | 2 | 2 / 0 | 1.31e+04 | 4.9e+03 |
| j | (7/25, 24/25) | 4 | 2 / 2 | 7.00 | 19.1 |
| k | (20/29, 21/29) | 2 | 2 / 0 | 515 | 517 |
| m | (9/41, 40/41) | 4 | 2 / 2 | 6.89 | 18.2 |
| n | (28/53, 45/53) | 6 | 2 / 4 | 3.88 | 0.48 |
| o | (11/61, 60/61) | 4 | 2 / 2 | 7.05 | 17.8 |
| q | (33/65, 56/65) | 6 | 2 / 4 | 5.61 | 0.343 |
| r | (16/65, 63/65) | 4 | 2 / 2 | 6.88 | 18.6 |
| v | (36/85, 77/85) | 4 | 2 / 2 | 10.5 | 19.7 |
| w | (13/85, 84/85) | 4 | 2 / 2 | 7.23 | 17.6 |
| g | (−3/5, 4/5) | 6 | 4 / 2 | 18.1 | 2.61 |

The mirror g of a (c → −c) has the same jets and residuals. The 64 jets form 32 pairs (u, k0) ↔ (−u, −k0) with equal λ and equal residuals; that is read from
`jets.jsonl` in the raw folder, not a check of the script. The six jets at (3/5, 4/5):

| k0 | u0 | u1 | u2 | u3 | λ | pattern | residual, t = const | residual, ξ = const |
|---|---|---|---|---|---|---|---|---|
| −1.08823 | −1.9091 | 9.4934 | 69.630 | 1112.4 | −24.577 | A | 307.0 | 365.7 |
| −0.301209 | 0.789401 | 0.67218 | −1.17883 | 3.80419 | 0.046716 | B | 18.1 | 2.61 |
| −0.0311538 | 1.37091 | 2.00957 | −4.01897 | 17.6896 | −0.0562645 | A | 81.5 | 8.38 |
| 0.0311538 | −1.37091 | −2.00957 | 4.01897 | −17.6896 | −0.0562645 | A | 81.5 | 8.38 |
| 0.301209 | −0.789401 | −0.67218 | 1.17883 | −3.80419 | 0.046716 | B | 18.1 | 2.61 |
| 1.08823 | 1.9091 | −9.4934 | −69.630 | −1112.4 | −24.577 | A | 307.0 | 365.7 |

The rows 3 and 2 are #176's jets (its u = (1.37091, 2.00957, −4.01897, 17.6896), λ = −0.0562645, and (0.789401, 0.67218, −1.17883, 3.80419), λ = 0.046716).

## Checks and controls

Each check has a control `--mutate=NAME` that breaks its input once; the script's `--controls` runs every control as its own process and confirms that its target
check fails (exit 1). The check `ricci_planted` is the planted truth for both Ricci routes: the metric dξ² + dρ² + P dϕ² has the closed-form Ricci tensor −f_ab/f
(f = √P), tested on a flat P, a curved P and P = −λρ² with a quadratic λ, which goes through the same `Dtot` and `ricci_pt` path as the wall.

| check | what it tests | control `--mutate=` | the control's change |
|---|---|---|---|
| `jets_exact` | the real solutions of the exact elimination satisfy all 12 equations of #176 to 1e-80, with u1 ≠ 0, λ ≠ 0, rank N = 2 | `jet-shift` | u3 + 1/1000 |
| `count12` | the genuine univariate factor has degree 12 at all 15 angles | `gb-drop` | two equations dropped from the Gröbner input |
| `count12` | the cofactor of u1 at the pole k0 u0 = 1 has no real zero at all 15 angles | `pole-bad` | that cofactor multiplied by (k0 − 1) |
| `ricci_planted` | both Ricci routes against the closed form on 3 planted blocks | `fd-gamma` | the sign of the ΓΓ terms of the finite-difference route |
| `lie_independent` | L_K M = 0 by `lie_numeric`, and not at u3 + 1/1000 | `lie-dk` | the dK terms of L_K M dropped (the control of `three_scalars.py`) |
| `algebraic` | `form3`: λ a root, rank 3, the pattern's inertia | `alg-eta` | a Euclidean g |
| `lam_derivs` | implicit ∂λ, ∂²λ against finite differences at two steps, against #176's unknowns, ∂F/∂λ ≠ 0 | `lam2-drop` | second derivatives set to 0 |
| `potential` | K(λ) = 0 with the implicit gradient, and by finite differences | `klam-shift` | K^ρ = 1/100 |
| `ric_affine` | Ric(u4) at u4 = 0, 1, 2 is affine | `u4-nonlin` | the u4 = 2 point has a shifted u3 |
| `wall_ricci` | the two routes agree, and min over u4 of |Ric|₂ > 1e-12 on all 128 blocks | `ric-flat-sub` | the block replaced by a flat one |
| `multistart` | random starts on the full 9-unknown system find nothing outside the exact list | `ms-drop` | the jet of smallest |k0| removed from the list |

Things to know about the record, none of which changed a result:

- `lam_derivs` first failed (`run1`): the first derivatives differ from finite differences by 3.1e-50, my threshold was 1e-50. The cause is the truncation of the
  central difference (h² f‴ with h = 1e-30 and large jets), not a disagreement: at h = 1e-33 the difference is 3.1e-56, the h² fall. The check now
  states that fall; the threshold 1e-50 stayed, applied to the smaller step.
- `ms-drop` first dropped the first jet of the list, which the multistart never reaches, so the check still passed (control not fired, exit 0). It now drops the jet of
  smallest |k0|, which the multistart reaches, and fires. The multistart's acceptance (at least half of the exact jets reached) was written after a probe
  that reached 4 of 6 at angle a; the final run reaches 12 of 18 at four angles and none of the two jets at (4/5, 3/5).
- `potential` as first coded took K^ξ·0 + K^ρ·ly from #176's unknowns, which is true by construction. It now uses the implicit gradient of the root.

## What the code proves, and what is assumed

Checked symbolically, with controls that fail: the real solutions of the 12 equations at each angle (exact roots, 110 digits); L_K M = 0 at them by a route that shares
no code with the equations; the Ricci tensors of the slice blocks by two routes that share only the frame Ricci tensor, both tested on planted blocks.

Assumed from #176, not re-derived: K^ρ = 0 and ∂_ξλ = 0 at every solution (computed modulo four primes there), and the chart K1 = 1. The numerical multistart on the full
system, with no such assumption, found 12 solutions at four angles, all in the exact list, and none outside it; it did not reach the other six, so it is not a proof
that no real solution has K^ρ ≠ 0. The word "all real jets at the angle" therefore means all real solutions with K^ρ = ∂_ξλ = 0, K1 ≠ 0.

The residual is a necessary condition at a point: closure on a neighborhood of the jet would force the slice Ricci tensor to vanish. A jet at which it does not vanish
is excluded, and no claim is made about jets where it does (none was found).

## Not covered

- Angles other than the 14 rational ones (c = cos θ with c ≠ 0, S ≠ 0), the equator c = 0 (positive dimensional in #176) and the axis. The jets of two angles with different c² are
  distinct (#176), so these 15 angles give 64 distinct points, not a family.
- The residual stage (G − 8πT with the fields substituted back): not reachable without closure.
- The stronger conditions that closure on a neighborhood imposes: ∂(L_K M) = 0 at the point, which involves u4 too. Not needed here, since the Ricci condition already fails.
- The exact route ran on 10 of the 128 blocks, the finite-difference route on all. The finite-difference route is 150-digit arithmetic with a step of 1e-30, not a certified enclosure.
- No exactness of the jets as algebraic numbers beyond the exact isolation of the roots of the degree-12 polynomial in k0; the other unknowns are rational functions of (u0, k0).

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/closure_jets469.py                       10 checks (exit 1 if one fails); 10 minutes on sprite3, nice 10, one process
    python3 notes/warp/closure_jets469.py --mutate=NAME         one control
    python3 notes/warp/closure_jets469.py --controls            the 11 controls, three processes at a time; about 5 minutes

Raw files: `negative-mass-raw/I469-negative-mass-sprite3` (`jets.jsonl`, `ricci.jsonl`, logs).
