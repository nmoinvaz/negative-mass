# #529: independent re-solve of the alpha_0 = 1.30 and 1.10 backgrounds

Status words: *numerical evidence* throughout; the derivation check is *checked symbolically*. Nothing here is proved or
certified. Proposed text only; no other file was changed. Every number below is in `indep_star529_output.txt`, produced by
`indep_star529_record.sh` from the logs of negative-mass-raw `I529-rpi5` (README there: bars and mutations written before
the runs, prediction, independence record, results). `indep_star529_graph.py` draws the gap graph from the same files.

## Result

An independently written static-star solver (`indep_star529.py`: sympy derivation of the field equations from the action,
global trapezoid collocation with Richardson extrapolation to order 6, analytic Jacobian, lapse closure) reproduces omega of
both stored stars to 4e-10 and M to 3e-8. The acceptance bar of 1e-8 is met for omega and **not met for M** at either star.

| star | own omega | own M | snapshot minus own, omega | snapshot minus own, M | C1 | C2 |
|---|---|---|---|---|---|---|
| alpha_0 = 1.10 | 0.4312526775443 | -0.9503982480637 | -3.7e-10 | -2.72e-8 (relative -2.9e-8) | pass | **fail** |
| alpha_0 = 1.30 | 0.4328271210967 | -6.501539941048 | +2.0e-10 | -4.95e-8 (relative -7.6e-9) | pass | **fail** |

The own values are converged: the order-4 and order-6 Richardson entries differ by at most 2.8e-13 (omega) and 1.0e-12
(M). They agree with the digits printed in `compact_polar_output.txt`. The snapshots are `solve_bvp` solutions at tol 1e-8
(1973 and 4492 nodes). Polishing a snapshot with `solve_bvp` at tol 1e-10 on my equations lands within 1.1e-10 and 2.3e-10 of my values
(D2), and polishing at 1e-8 leaves it in place (D1). The M gap is therefore the tolerance of the stored solve, not a
difference between the two sets of equations. The 1e-8 bar on M is below that tolerance.

The planted check came first and passed: an ordinary (eps = +1) and a phantom (eps = -1) star with Lam = 10240 against the
printed values of the isotropic-coordinate code in `phase2/mass_check` (phi_c to 8e-8, M to 3e-6 and 2e-7, Komar mass equal
to m(R) to 1e-15), and the flat-space limit against DOP853 shooting (9.2e-12). All five mutations of the planted run exit 1.

## Proposed text (not applied)

> The stored alpha_0 = 1.30 and 1.10 backgrounds were re-solved with a static-star solver written independently of the one
> that produced them. It reproduces omega to 4e-10 and M to 5e-8 (relative 8e-9 at 1.30, 3e-8 at 1.10). The M differences
> are the tolerance 10^-8 of the stored boundary-value solve: re-solving the stored star at tolerance 10^-10 moves it onto
> the new values within 3e-10. The two codes share the model, the first-order formulation and the boundary conventions.

## What the two codes share

Model and constants; the formulation (state (psi, psi', m, nu), lapse closure, omega as eigenvalue); the left and right
boundary conventions, read from the snapshot solver; the stored snapshots as the reference; `solve_bvp` in R8, D1 and D2
(the snapshot's method, on my equations). Not shared: the derivation (sympy from the action, compared with a hand form at
E1 and against the theta-theta equation at E2), the code, the discretization, the mesh, the Newton solve and the
observables. `background.py`, `boson_star.py` and the star solvers of #6 to #520 were not imported; their equations and
constants were read.

## Checks that failed or could not fire

- C2 fails at both stars (above). The pre-registered prediction missed: M at 1.10 was predicted to pass (gap 2.7e-8) and
  the gap at 1.30 was predicted at 5e-7 (3e-7 to 1e-6; found 4.95e-8). The gap of the development stars 1.15, 1.20, 1.25
  (3.7e-9, 3.5e-8, 1.3e-7) is not a monotone function of alpha_0 across the five stars. The 1.10 snapshot has 1973 nodes
  against 4492 to 5128 at the other four; whether the mesh explains the gap was not tested.
- `rich_odd` does not fire R1 at 1.10 (M spread 1.7e-10 against the 2e-10 bar, exit 0). It fires R1, R3 and R4 at 1.30. R1
  is therefore shown able to fire at one star only.
- `bgq` and `bglam` have no star near the clean one (Newton from the clean seed stops at max abs F 4e-3 to 6e-2;
  `solve_bvp` from the snapshot nodes returns status 2), so the shift of omega or M that the issue asks for cannot be
  measured for them. The 1e-6 relative mutations `qeps` and `lameps` shift omega, M by 3e-8 to 4e-5, above the bar.
- Development logs (`logs/dev`) were made with earlier script versions and are not evidence; the README lists what changed.

## Recommended tasks

1. **Refresh the two snapshots at `solve_bvp` tol 1e-10 or less.** What: store the tol-1e-10 star (or the own star's
   N = 8000 grid) for 1.10 and 1.30 and compare again. Why: the 1e-8 bar cannot be met by a tol-1e-8 reference.
   Criteria that can fail: omega and M of the refreshed snapshots within 1e-9 of the own values (D2 predicts 1.1e-10 and
   2.3e-10); the planted check passes first; `qeps` moves M beyond the bar. Depends on: #529.
2. **Rerun #501's two zeros on the re-solved backgrounds.** What: the zero at 1.30 and 1.10 with the own star as background.
   Why: it bounds the effect of the 5e-8 snapshot M error on s (the follow-on named in the issue; the M gap does not block
   it, the coordinator decides). Criteria: shift of Re s and Im s against #501's values reported with the 1e-10-class
   control of task 1; Re s stays above 0 at both stars or the sign change is reported. Depends on: #529, #501.
3. **Test whether the snapshot mesh sets the M gap.** What: solve_bvp at tol 1e-8 on the own equations from three mesh
   densities (1973, 3000, 5000 nodes at 1.10) and compare the M error with the node count. Why: the gap is not monotone in
   alpha_0 and the 1.10 snapshot is the coarsest. Criteria: a stated relation of gap to nodes with a prediction at 1.15 and
   1.30 within a factor 2; a mutation that removes the relation fails it. Depends on: #529.
