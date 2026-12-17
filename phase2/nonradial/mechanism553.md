# A radiation-driven mechanism for the slow growing polar modes (#553)

Status: **numerical evidence** for E < 0 and for the energy balance at all 21 growing modes found (#557). The threshold predictions
P2 and P4 are untested, and the sign change above threshold remains a conjecture.

## The hypothesis

The compact phantom star's growing polar zeros found so far, ℓ = 2's s₁ (#512) and ℓ = 3's four at α₀ = 1.30 (#544 to #550),
all have tiny Re s, from 4.2×10⁻⁵ down to 2.4×10⁻⁹. At ℓ = 3 all four lie below the scalar threshold Im s = 1 − ω, where both
components of the scalar perturbation, at frequencies ω ± Im s, are bound. Below it only gravitational waves carry energy to
infinity.

**H.** These zeros are trapped modes whose energy near the star is negative, made possible by the phantom field's negative kinetic
term. Their total energy is zero, as for any unstable mode of a conservative system (#569).
Gravitational waves carry positive energy away, so a negative-energy mode that radiates grows. To leading order in Re s / Im s,
energy balance gives Re s = L_GW / (2|E|), with E the mode's canonical energy and L_GW ∝ g². Here g is the mode's coupling to
the outgoing ℓ-pole wave, which is real for a standing wave. Above 1 − ω the scalar channel opens. Its radiation carries negative
energy for a ghost and so damps the mode.

Three consequences follow:
- Below threshold, Re s has the sign of −E, so it cannot change sign unless E does. E changes sign only where the zero meets
  another zero.
- Where g passes through zero, Re s ∝ g² touches zero quadratically. Since g is real, that happens at isolated α₀ along a
  family, so a touch is generic, not fine-tuned.
- A sign change can happen only at or above threshold. There the zero reaches the cut Re s = 0 above the branch point and
  continues onto the other sheet, as s₁ does at Im s = 1.008 (1 − ω) (#520; #553's registration credited #512).

The same logic, negative energy trapped in a star and radiation that carries positive energy, drives the ergoregion and CFS
instabilities. The NLS analog, embedded eigenvalues of negative energy made unstable by a Fermi golden rule, is proved in CPV
(2005). See `notes/literature.md`, section "Radiation-driven instability of negative-energy modes", for what each paper does and
does not contain.

## Data the predictions use

`mechanism553_data.py` reads #512's ω, the snapshots, #518's tracks and #551's route-3 roots. Its output,
`mechanism553_output.txt`, gives:
- 1 − ω stays between 0.559 and 0.578 from α₀ = 1.08 to 1.30, then falls to 0.530 at 1.05 and 0.413 at 1.02.
- The upper ℓ = 3 zero's Im s rises from 0.259 (1.30) to 0.432 (1.10). A quadratic through its last three stars meets 1 − ω at
  α₀ ≈ 1.059. This is an extrapolation.
- c03's Im s is 0.471 to 0.486 at α₀ 1.1875 to 1.1750, well below 1 − ω ≈ 0.577.

A cubic through #551's four c03 roots has its minimum at α₀ = 1.18088, with value −2.3×10⁻¹⁴. The same cubic through the values
rounded to two digits gives +3.4×10⁻¹⁴, which is the number quoted in #553's registration. So the fit does not resolve the sign
of the minimum. Both values lie within the 7.8×10⁻¹⁴ spread over backgrounds (#550). The script's planted cubic is recovered
exactly, and `--mutate=quadratic` fails it.

## Predictions

These were registered on #553 before #552 reported. The comment is the record; this is a copy.

- **P1.** No zero changes the sign of Re s while Im s < 1 − ω(α₀), unless a second zero meets it (a box count of 2).
- **P2.** If #552's upper zero changes sign, Im s ≥ 1 − ω(α₀) at the bracket, near α₀ ≈ 1.06 to 1.07, not at #518's 1.08.
  Tested for c03 in #567.
- **P3.** c03 touches Re s = 0 near α₀ ≈ 1.181: a double zero with minimum exactly 0 (g = 0), and Re s ≥ 0 on both sides.
- **P4.** c03 below α₀ = 1.15 keeps Re s > 0 until Im s reaches 1 − ω ≈ 0.577. Tested for c03 in #567.

H itself is falsified by a growing zero below threshold whose real-axis resonance (#554) has the opposite time-delay sign, or
whose width disagrees with Re s beyond the leading-order error.

## Tests

Results so far are in `compact_polar.md`'s update paragraphs for #552 (P1 not falsified, P2 not triggered) and #554 (both
dips are touches with Re s ∝ g², which supports P3; the energy balance is untested) and #555 (negative-energy trapped modes match
the growing ℓ = 3 zeros one for one), #560 (the four predicted ℓ = 2 modes are growing zeros) and #556 (all nine predicted ℓ = 4, 5
modes grow; the (σR)^(2ℓ+2) scaling of #556's issue fails) and #557 (E from the action is negative at all 21 modes, mostly in the
phantom scalar, and Re s = L/(2|E|) holds to 0.8 %; #569 proved the total energy is zero, and that the negative E is the
energy inside spheres with outward flux or of the real-frequency standing wave, with the factor 4 from the mirror zero) and #558 (no sign change at either zero of g; Re s falls as g² to 2×10⁻¹⁶,
which supports P1 and P3) and #559 (c03 grows up to Im s = 0.96 (1 − ω), so P4 holds as far as tested; c04 has a third touch) and #565 (c03 grows up to
0.986 (1 − ω) at α₀ = 1.1281) and #567 (a k-plane chain carries c03 through the branch point at α₀ = 1.124788 with Re s > 0
on both sides, so P4 holds; Re s then changes sign by a flip of Re k at Im s = 1.043 (1 − ω), between α₀ = 1.11556 and
1.11557, above 1 − ω as P2 asks; numerical evidence for one zero of one determinant, and the delay sign cannot run above
1 − ω).


- #554 tests H on the real axis: resonance widths, time-delay signs, and the coupling's zero near α₀ = 1.181.
- #555 counts negative-energy trapped modes against the growing zeros found.
- #556 predicts the ℓ dependence of Re s.
- #557 tests whether the order of the four ℓ = 3 rates follows g²/|E|.
