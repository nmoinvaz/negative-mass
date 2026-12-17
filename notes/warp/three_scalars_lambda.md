# Three mixed-sign scalars on the wall at λ ≠ 0: the closure sub-test L_K M = 0 for an arbitrary profile

November 2026, issue [#176](https://github.com/nmoinvaz/negative-mass/issues/176). Script
[`three_scalars_lambda.py`](three_scalars_lambda.py), its stdout [`three_scalars_lambda_output.txt`](three_scalars_lambda_output.txt).
It builds on [`three_scalars.md`](three_scalars.md) (#77, "The λ ≠ 0 branches" and Lemma C) and on
[`three_scalars_ideal.md`](three_scalars_ideal.md) (#157, the same reduction at λ = 0).

Status words: **proved** (by hand), **checked symbolically** (sympy, exact or at 60 to 120 digits, with a control that fails),
**computed** (Singular `std` modulo a prime, no certificate), **numerical evidence**, **conditional**. Every computed result is
modulo four primes at most and is **numerical evidence**; no step was done over ℚ.

## Answer

**No, as numerical evidence.** On an open off-axis box of the wall, at a root λ ≠ 0 of det(R − λg) with rank M = 3 for M = R − λg, the
condition L_K M = 0 holds for no C³ profile with w′ ≠ 0. For a single jet (w, r w′, r² w″, r³ w‴) with r w′ ≠ 0 the evidence is weaker (the last
paragraph of this section): no jet satisfies L_K M = 0 at two of the tested angles.

- At one angle θ the condition is 12 polynomial equations in 9 unknowns (the four jets, λ, ∇λ, K in P²). The ideal has dimension 0 and degree 12,
  so at most 12 jets (with multiplicity), at 14 rational angles with c = cos θ ≠ 0 (and the mirror of one) and 4 primes (**computed**). All have
  K^ρ = 0 and ∂_ξ λ = 0.
- Two of them at θ = (3/5, 4/5) are real. They satisfy L_K M = 0 by #77's `lie_numeric`, which differences M as a field and shares no code with
  the system (**checked symbolically**, 1e-68). So the equations are not vacuous: L_K M = 0 holds at isolated jets at a single point.
- The jet sets of two angles with different c² are disjoint, for all 105 pairs of the 14 angles and the equator at all 4 primes (**computed**).
- With z = c² a ring variable the variety has dimension 1, so only finitely many angles have an infinite fiber (**computed**, 2 primes).
  By the weights, the jets u_k = r^k w^(k) of a profile stay in one finite set while r varies, so they are constant, so w′ = 0 (**proved**,
  given the computed finiteness).

What is not decided: the quotient flatness (not needed once L_K M ≠ 0), the exactness (no certificate over ℚ), the equator c = 0 itself
(the ideal there is positive dimensional, dim 3), and boxes that meet the axis.

**What the pair test shows and does not.** A jet u with u1 ≠ 0 that satisfies L_K M = 0 on an interval of θ lies in U_θ for every θ of the interval,
so, as an algebraic condition, in U_θ for all but finitely many θ. The tested angles are rational points, not in the interval; they are all but
finitely many only if none is one of the exceptional angles of that jet (where an auxiliary unknown, such as ∇λ at a null K, leaves every bounded
set). Fifteen angles with different c² were tested and all pairs are disjoint, so a jet that passes the interval condition would have to be
exceptional at 14 of 15 of them. That is not excluded here, since the number of exceptional angles of a jet is not bounded, so the jet-level statement is
evidence, not a proof. The profile-level statement does not use it.

## The reduction (proved)

M = R − λg has rank 3 with kernel line K, on a box where λ and K are C¹.

1. **L_K M from M and K alone.** M K = 0 gives M_cb ∂_a K^c = −K^c ∂_a M_cb, so in any coordinates
   (L_K M)_ab = K^c ∂_c M_ab + M_cb ∂_a K^c + M_ac ∂_b K^c = −K^c (∂_a M_bc + ∂_b M_ac − ∂_c M_ab).
   It has no ∂K, and ∂λ is not a function of the jets through the implicit function theorem: ∂_a λ is an unknown.
2. **The gradient of λ.** Contracting ∂_a (M K) = 0 with K gives K^b K^c ∂_a M_bc = 0. With ∂_a M = ∂_a R − (∂_a λ) g − λ ∂_a g it
   fixes ∂_a λ when g(K, K) ≠ 0 and constrains the jets when K is null. It is also (L_K M)(K, e_a) = 0, so it is part of L_K M = 0.
3. **The structure at λ ≠ 0.** On the wall R(e_ϕ, ·) = 0 and R_33 = 0 (`wall_identities` of #77), so M = N ⊕ (−λ) in the frame, with
   N = R₃ − λ diag(−1, 1, 1) on (e₀, e₁, e₂). Since λ ≠ 0, e₃ is not in the kernel, K = k⁰e₀ + k¹e₁ + k²e₂, N K = 0, and rank M = 3 iff
   rank N = 2. In the coordinates (t, ξ, ρ, ϕ) with e₀ = ∂_t − w ∂_ξ, e₁ = ∂_ξ, e₂ = ∂_ρ, M_ϕϕ = −λρ² and (L_K M)_ϕϕ = −K(λρ²).
4. **Weights.** The equations at r are r^m times themselves at r = 1 with W_k = u_k r^{−k}, λ = μ r^{−2}, ∂λ = ν r^{−3}
   (**checked symbolically**: exact at random points, r = 2, 3; `wall_weights`, m = −2 for N K = 0, −3 for the rest, −1 for ϕϕ). So
   r = 1 loses nothing and the solution set in (u, μ, ν, K) is the same at every r.
5. **The system.** At r = 1 and an angle (c, S): the 12 nonzero equations N K = 0 (3), K^b K^c ∂_a M_bc = 0 (2) and the L_K M components
   (7 of 10; the others vanish identically) in the unknowns u0..u3, λ, ∂_ξ λ, ∂_ρ λ, K ∈ P². The saturations are u1 ≠ 0, λ ≠ 0 and a
   principal 2 × 2 minor of N nonzero in the chart K_i = 1 (rank N = 2); charts i = 0, 1, 2 cover P².
6. **Profile.** If L_K M = 0 on a box and w′ ≠ 0 on a subinterval, then at every (r, θ) of the box the system holds with u(r). Fix an angle
   θ₁ of the box whose fiber is finite. By 4, u(r) lies in the same finite set for every r. It is continuous, so constant, so w′ = 0. ∎

Where the rank-3 and C¹ hypotheses fail the test does not apply: rank M ≤ 2 is #78, and a multiple root is a point of lower smoothness.

## What ran

All Singular runs: one process at nice 10 (transient systemd units with `OOMScoreAdjust=500`), Singular 4.4.1, raw files in
`negative-mass-raw/I176-rpi5` (logs, inputs, `summary.txt`). 217 runs, 41 min of Singular time in all, 84 MiB the largest peak, nothing near
a limit. The inputs are generated by the script; verify mode compares each input with the stored one by sha256 (check `sing_inputs`).

| case | what | result | wall time | peak |
|---|---|---|---|---|
| `one_<p>_<angle>_c<chart>` (192) | the ideal of one angle, chart K_i = 1, with the three saturations; p = 32003, 65521, 1000003, 2147483629; 14 generic angles, the mirror g, the equator e | chart 1: dim 0, 12 solutions at all 60 (p, angle) pairs with c ≠ 0, and dim 3 at the 4 equators; chart 2: unit ideal; chart 0: dim 0, 12; k2 and ∂_ξλ in the ideal at all 60 | 0.1 to 8 s | 35 MiB |
| `pairs_<p>` (4) | per angle, the elimination ideal in u0..u3 of charts 0 and 1, then all 136 pairs of the 16 tags | 119 pairs empty, 17 not (the 16 self pairs and (a, g)), chart 0 = chart 1 at all 16 tags, at each prime | 144 to 162 s | 39 MiB |
| `zvar_<p>_c<chart>` (6) | the z-system with z = c² a ring variable; p = 32003, 65521 | charts 0 and 1: dim 1 (Gröbner bases of 541 and 529 elements); chart 2: unit ideal | 1 s, 190 to 200 s, 440 to 450 s | 84 MiB |
| `zspec_<p>_<angle>_c<chart>` (12) | the z-system at z = c² of a, b, f | same dim and degree as the one-angle ideal (12 solutions, chart 2 unit) | 0.3 to 7.5 s | 35 MiB |
| `nosat_32003_a_<s>` (3) | the one-angle ideal at a without s u1, without the minor, without l λ | dim 3, 1, 1 (it is 0 with all three) | 0.5 to 5 s | 25 MiB |

Not records, in `dev/` and `logs/dev_*`: `std` of two angles together (14 variables) stopped at its own 600 s limit; the system with τ = tan(θ/2) as a
variable (degree 14) and with (c, S) as variables were stopped by me after a few minutes; over F_32003(z) and in a block order with z last
(leading monomials in the other variables) both stopped at the 30 min limit with 1.3 and 1.4 GB, no verdict; `std` of the one-angle ideal over ℚ
did not finish in 10 min. The z ring variable was what finished.

### The solutions

- 12 solutions per angle over F̄_p, with k2 = 0 and ∂_ξλ = 0 in all (K^ρ = 0, K in the (e₀, e₁) plane, and then K(λ) = 0: the potential stage
  holds at these jets too). Chart 2 is the unit ideal at all 60 pairs, as K^ρ = 0 requires.
- *Correction from #469 ([`closure_jets469.md`](closure_jets469.md)):* six of the 12 are real at θ = (3/5, 4/5), not two: the two
  below, their images under (u, k0) → (−u, −k0), and a third pair u = ±(−1.909, 9.493, 69.63, 1112.4), λ = −24.58, all with residual
  below 1e-100 and passing `lie_numeric`. Over the 15 angles the real counts are 2, 4 or 6, in pairs. The profile argument does not
  depend on the count. At every real jet the pointwise closure fails: the Ricci tensor of the quotient block is nonzero for every u4
  (min |Ric| ≥ 0.11, *numerical evidence*).
- Two are real at θ = (3/5, 4/5) (found by random starts in dev, refined at 80 digits in the script): u = (1.37091, 2.00957, −4.01897, 17.6896),
  λ = −0.0562645, inertia (2, 1), pattern A; and u = (0.789401, 0.67218, −1.17883, 3.80419), λ = 0.046716, inertia (1, 2), pattern B. Both have
  L_K M = 0 to 1e-68 by `lie_numeric` and 2e-4 and 1e-3 at u3 + 1/1000. None of #77's 27 roots is one of them (their L_K M relative
  sizes are 0.15 to 35, and 0.69 to 46 at the 21 roots of `wall_vs_fd`). So at a single point the algebraic stage and L_K M = 0 can both hold; what fails
  is that the point cannot move: the sets U_θ are finite and different at different c².
- The equator c = 0: the ideal is positive dimensional (dim 3, 278 elements at each prime). The equator is a line in the (r, θ)-plane and does not
  enter a box with θ in an open interval, only its neighborhood does. No claim is made for jets on the equator.

## Checks and controls

Each check has a control `--mutate=NAME`, whose effect was computed in a dev run and declared in the raw README before the runs of record. The
script runs every control after the checks and confirms that its targets fail. A control fails the check it targets and no other check beyond the ones
the changed object feeds.

| `--mutate=` | change | target checks | result | also failed (the changed object feeds them) |
|---|---|---|---|---|
| `lie-sign` | the last term of the L_K M form gets the opposite sign | `formula_direct`, `wall_vs_fd` | fired | `pointwise_solutions` |
| `p2-offshell` | the block that must pass is built from D2's warp factor | `planted_pass` | fired | none |
| `d2-onshell` | D2's warp factor is put on shell | `planted_reject` | fired | none |
| `wall-dE` | w is frozen in the coordinate frame, so d w is dropped from d M | `wall_vs_fd`, `pointwise_solutions` | fired | none |
| `weights-bad` | lam is given weight -1 instead of -2 in the homogeneity test | `wall_weights` | fired | none |
| `sys-drop` | the terms with u3 are dropped from the (t, t) equation | `pointwise_solutions`, `sing_inputs` | fired | `saturations_needed` |
| `sat-off` | the generated one-angle input has no saturation by u1 | `sing_inputs` | fired | `saturations_needed` |
| `one-equator` | the record of angle a is read from the equator's | `one_angle` | fired | none |
| `chart-read` | chart 2 is read from the record of chart 1 | `chart_cover` | fired | none |
| `mem-read` | the membership of k2 and lx is read from chart 2's (unit) record | `k2_lx` | fired | none |
| `pairs-self` | every pair is read as the pair (a, a) of one angle with itself | `pairs_disjoint` | fired | none |
| `zvar-swap` | chart 2 of the z-system is read from chart 1's record | `zvar_generic` | fired | none |
| `zspec-read` | the one-angle reference of the z-system check is the equator's record | `z_spec` | fired | none |
| `nosat-read` | the no-saturation records are read from the record with all three | `saturations_needed` | fired | none |

14 of 14 checks pass and 14 of 14 controls fire (`three_scalars_lambda_output.txt`, exit 0). `lie-sign` does not fail `planted_pass`: the terms of the form vanish one by one on P2, so that check cannot see the sign, which is why D2 and the wall carry it (computed in dev, declared in the raw README).

From the repository root, in the environment of [`setup.md`](../../setup.md):

    python3 notes/warp/three_scalars_lambda.py                      verify: 14 checks, then the 14 controls
    python3 notes/warp/three_scalars_lambda.py --mutate=NAME        one control
    python3 notes/warp/three_scalars_lambda.py --compute[=NAMES]    Singular on the cases (not the `zvar_*` ones by default)

It exits 1 if a check fails or a control does not fire. It needs the raw folder (default `~/Source/negative-mass-raw/I176-rpi5`, `--raw=DIR`).
Verify mode runs no Singular. On rpi5 (nice 10, one process) the checks took 124 s and the controls about 18 min (20 min in all).

## What the code proves, and what is assumed

The code proves, exactly or at 60 to 120 digits: the L_K M form equals the Lie derivative on the planted blocks and rejects D2, the system is
homogeneous, and it agrees with `lie_numeric` at 21 roots (relative difference 2e-60) and at two real solutions (L_K M = 0 to 1e-68).
Computed modulo primes (**numerical evidence**, no step over ℚ): the finiteness, the 12, the disjointness, the dimension 1 in z.

By hand: items 1 to 3 and 6 of the reduction above (the form of L_K M, the gradient of λ, the structure at λ ≠ 0, the profile argument). The passage from the stored finiteness to the profile uses that the
computed ideals are the ideals of the system, which `sing_inputs` and `z_spec` tie to the script and to each other.

Trusted: sympy 1.14.0, mpmath 1.3.0, Singular 4.4.1; `wall_frame`, `D_jets`, `lie_numeric`, `kernel`, `lie_K`, `planted_geometry` of `three_scalars.py`.
Shared between the system and `lie_numeric`: the frame Ricci tensor `wall_frame` and the coordinates, so a wrong Ricci tensor would not be caught
here; #77's `ind77.py` (raw `I77-mac`) checks it by code that shares nothing. Not shared: how M is differentiated, the kernel, λ and the L_K M
form.

Assumed: three real minimally coupled scalars with constant diagonal kinetic form, any V, G_ab = 8π T_ab; M = R − λg of rank 3 with λ ≠ 0, λ and the
kernel line K of class C¹ on the box; a profile w ∈ C³ with w′ ≠ 0 on a subinterval; unit lapse and flat slices; the setting of #77.

## Proposed text (not applied)

`three_scalars.md`, at the end of "The λ ≠ 0 branches", add:

> **Update from #176.** The sub-test L_K M = 0 is decided for an arbitrary profile in
> [`three_scalars_lambda.md`](three_scalars_lambda.md). At one angle the conditions are 12 equations in the 9 unknowns u0..u3, λ, ∇λ and the kernel K, and
> have at most 12 solutions modulo four primes, 2 of them real (*numerical evidence*); none is one of the 27 roots above. The solution sets of angles
> with different c² are disjoint, and by the weights the jets of a profile would have to stay in one finite set while r varies, so L_K M = 0 on
> an open off-axis box forces w′ = 0. So no C³ profile with w′ ≠ 0 closes at a root λ ≠ 0 with rank M = 3, as *numerical evidence* (modular, no
> certificate over ℚ, boxes that meet the axis or the equator not covered).

and in its "Answer" replace "What is not decided: **an arbitrary C⁴ profile.**" by the same sentence with "at λ = 0" inserted after "profile" and
the pointer "at λ ≠ 0 see #176". Replace the first "Not covered" bullet by: "An arbitrary C⁴ profile at λ = 0 (C5, #157, conditional); at λ ≠ 0 numerical
evidence (#176)."

`three_scalars_ideal.md`, replace "The λ ≠ 0 branches are not touched." (Answer) and the "Not covered" bullet "The λ ≠ 0 branches of #77 (task B there)"
by: "The λ ≠ 0 branches are [`three_scalars_lambda.md`](three_scalars_lambda.md) (#176): L_K M = 0 fails for every C³ profile with w′ ≠ 0, as
*numerical evidence* modulo four primes."

## Not covered

- Exactness: nothing here is over ℚ or certified. The one-angle `std` over ℚ did not finish in 10 min, and the F_p(z) computation did not finish in
  30 min. A proof that k2 = ∂_ξλ = 0 on every solution would cut the system to seven unknowns.
- The flatness of the quotient (the second half of Lemma C). It is not needed once L_K M = 0 fails, and it was not run at the 12 jets.
- Boxes that meet the axis or the equator (θ = π/2 has a 3-dimensional solution set), and rank M ≤ 2 (#78).
- Complex or real: all computations are over F̄_p. The real jets are a subset (two of the 12 at θ = (3/5, 4/5)).
- The accelerating bubble at λ ≠ 0 (#77, task E, declined).
- The finitely many angles with an infinite fiber: they are finitely many (dimension 1 in z), but not listed.
