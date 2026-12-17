# Lean proofs for negative-mass

Lean 4 proofs of the project's lemmas, checked by the kernel. Toolchain and library are pinned as in choptuik-large-d's
`lean/`: Lean v4.34.1 (`lean-toolchain`) and Mathlib v4.34.1 (`lakefile.toml`, `lake-manifest.json`). The build sets
`warningAsError = true`, so a proof left as `sorry` fails it.

## Build

From this directory, with elan installed:

    lake exe cache get    # once, after a fresh clone: Mathlib's prebuilt files
    lake build            # exit 0: every theorem checked
    lake env lean scripts/Axioms.lean    # the axioms each theorem uses
    python3 scripts/mutate.py            # controls: each mutated statement must fail to build

## Contents

| file | theorem | status in the notes |
|---|---|---|
| `NegativeMass/TanhWall.lean` | #132's result (#134): for the tanh profile f with σ, R_b > 0, every r > 0 with (r f′)′ = 0 has r f′ < 0 and 1 − f + r f′ < 0 (`tanh_wall_no_typeI`); with `m_pos`, `sign_at_root` and `profile_cosh` | **certified** (Lean kernel, Mathlib v4.34.1), [notes/warp/he_tanh_bound.md](../notes/warp/he_tanh_bound.md) |
| `NegativeMass/MinimalSplit.lean` | #58's minimal split (#174): for J in a real normed space, the least μ₋ over splits μ = μ₊ − μ₋, J = J₊ − J₋ with ‖J±‖ ≤ μ± is max(0, −μ, (‖J‖ − μ)/2) (`minimal_split`), attained with μ₋ + ‖J₋‖ = max(0, ‖J‖ − μ) (`split_attained`); with `split_lower` and `minimal_split_R3` | **certified** (Lean kernel, Mathlib v4.34.1), [notes/warp/mass_bounds.md](../notes/warp/mass_bounds.md) item 3 |
| `NegativeMass/Barrier105.lean` | #105's barrier lemma (#572): where g′ = V − g², V > 0 and W = 2V³ − V′² > 0, with h = √(V/2), a zero of g − h has (g − h)′ = (4h³ − V′)/(4h) > 0 and crosses strictly upward (`barrier_up_deriv`, `barrier_up`), and a zero of −g − h has (−g − h)′ < 0 and crosses strictly downward (`barrier_down_deriv`, `barrier_down`); on an interval, g − h stays positive right of a point where it is positive (`barrier_up_interval`) and −g − h has at most one zero (`barrier_down_interval`) | **certified** (Lean kernel, Mathlib v4.34.1), [phase2/dg_proof/barrier105_lean.md](../phase2/dg_proof/barrier105_lean.md); proposed for RESULTS.md §4.6 (W) |

Each theorem depends only on `propext`, `Classical.choice` and `Quot.sound` (`scripts/Axioms.lean`). `scripts/mutate.py`
changes one statement at a time and expects the build of the copy to fail. 21 of its 22 mutations make a statement
false; `m-plus3` makes a true statement whose proof no longer fits. `python3 scripts/mutate.py split-58` runs one
mutation by name.
