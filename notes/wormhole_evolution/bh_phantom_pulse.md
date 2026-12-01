# A phantom scalar pulse into a black hole: the horizon mass (#508)

Script `bh_phantom_pulse.py` (coordinator), output of record `bh_phantom_pulse_output.txt`
(`python3 bh_phantom_pulse.py analyze --raw=$RAW/I508-win`). Runs: surface-laptop-4, raw `I508-win` (0b87a08a), 77 runs at h = 0.02, 0.01,
0.005 and 0.0025, criteria declared in its README before the runs. Status: *numerical evidence*, D = 4, spherical symmetry.

**A black hole that swallows a phantom (negative-energy) scalar pulse loses mass by 97 % of the pulse's energy, the mirror image of a normal
pulse of the same amplitude (antisymmetric to 3×10⁻⁵ for C ≤ 0.03). The rest of the pulse's energy scatters back out. For a phantom pulse
with C ≥ 0.15 (|E| ≥ 0.33 against M_AH ≈ 0.53) the reader loses the apparent horizon soon after the pulse falls in, but that is the reader's
view, not a removal: see "Correction" below. #513 (`bh_phantom_endstate.md`) follows the rays: the horizon survives every C ≤ 0.5, smaller.**

Setup: family G collapses (A = 0.95 p*_h, B = 0.3); the apparent horizon appears at x+ = 2.4 with M_AH ≈ 0.59 and falls as the wormhole's own
phantom field keeps falling in (to 0.51 by x+ = 7.5). A third field brings a Gaussian pulse of amplitude C at x+ = 5.5 (width 0.4): a ghost
(phantom) or a normal field. Each run is read against the run without the pulse at the same h and x+; E is the jump of the Misner–Sharp mass
across the pulse on the initial ray.

| C | E (phantom; normal) | dM_AH / E at x+ = 7.0, h = 0.0025: phantom | normal | last x+ with a horizon: phantom | normal |
|---|---|---|---|---|---|
| 0.01 | ∓0.00147 | 0.984 | 0.973 | 12.95 | 13.44 |
| 0.03 | ∓0.0132 | 0.973 | 0.976 | 13.38 | 16.00 |
| 0.05 | −0.0366; +0.0366 | 0.972 | 0.978 | 13.63 | 16.00 |
| 0.1 | −0.147; +0.146 | 0.955 | 0.985 | 10.12 | 16.00 |
| 0.15 | −0.332; +0.327 | horizon lost at 6.9 | 0.990 | 6.90 | 16.00 |
| 0.2 | −0.593; +0.579 | horizon lost at 6.0 | 0.992 | 5.99 | 16.00 |
| 0.3, 0.5 | −1.36, −3.95; +1.28, +3.38 | lost at 5.6, 5.2 | lost at 6.0, 5.3 | | |

- PL and AS pass at C ≤ 0.03. CONV passes for every C ≥ 0.02 (0.01 % to 0.72 %) and **fails at C = 0.01** (1.7 % and 3.7 %), where dM ≈
  1.4×10⁻³ and the h-difference (2 to 5×10⁻⁵) is the reading's floor. The mutation `no_base` (no C = 0 subtraction) fails PL.
- The absorbed share falls below 1 with growing C for the phantom (0.955 at C = 0.1) and rises toward 1 for the normal pulse (0.99 at 0.2).
- At C ≥ 0.3 both signs lose the horizon early.

**Correction (2026-12-01, the coordinator, before any use of the claim).** The first version of this note read the phantom-normal contrast at
C = 0.15, 0.2 as the phantom pulse removing the horizon. A per-column reading (`run --cols`, h = 0.01) shows instead that every run's live grid
ends at a frozen excision edge x− ≈ 2.1 to 2.3: cells excised early (r < rcut or e^-f > fcut) stay dead for all later x+, and the base run
with no third pulse also loses its horizon there at x+ = 12.2. A phantom pulse shrinks the hole, so its horizon moves inward past that edge
sooner; a normal pulse grows it outward and keeps it in the live region. So the horizon's loss is not shown to be physical. At C = 0.2 the
pulse's energy (−0.59) exceeds the hole's mass, so some change of the horizon is required; reading it needs an evolution that follows the
horizon past the excision edge, which is #513: read ray by ray with a zoom on the escape boundary, the horizon survives every phantom
C ≤ 0.5 (`bh_phantom_endstate.md`).

Prior work: Hayward & Koyama 2004 (PRD 70, 101502) turn a Schwarzschild black hole into a wormhole with impulsive phantom null dust
(`notes/bh_to_wormhole.md`); the steady phantom-accretion argument (Babichev et al.) predicts mass loss for a test fluid. This is the scalar
field with full gravity; its small-C share agrees with mass loss by the absorbed energy. No claim of priority is made.
