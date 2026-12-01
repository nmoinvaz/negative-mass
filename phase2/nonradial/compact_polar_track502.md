# #502: the two growing l = 2 zeros of the compact phantom star, followed from alpha_0 = 1.30 toward 1.25

Status words as in AGENTS.md. Everything below is **numerical evidence**; the determinant D is #6's `polar_solver`, shared with #6 and #366.
Output of record: `compact_polar_track502_output.txt` (commands at its top). Graph: `compact_polar_track502.svg`. Raw: `negative-mass-raw/I502-rpi5` (commit 397e190c).

## Answer

s1 (Re s = +9.93e-05 at 1.30) stays growing at all 8 variants at every star 1.29, 1.28, 1.27, 1.26, 1.25 and its Re s rises to +1.09e-04, so Re s
does not cross 0 on [1.25, 1.30]. s2 (Re s = +6.9e-07 at 1.30) cannot be followed: the secant is lost at 1.2975 (step 0.0025), and a damped Newton
run does not help; D near s2 is a plateau of about 4e-3 with a zero narrower than 1e-5. kappa_eff - kappa_c at gamma = 1e-4 first goes negative
between 1.29 and 1.30, so it does not mark the onset of s1.

## What ran

| part | what | result |
|---|---|---|
| record (step 0.05) | `track` s1, s2 to 1.25, boxes at 1.30 | both lost at 1.25 (T3 fails twice), 1.30 boxes T5 2 of 2, report 14 of 16 |
| (a) | winding2 near the axis at 1.25, Re s in [-1e-3, 1e-3], Im s in [0.005, 0.3], planted | N = 2 (plant difference 1.0000); halves R = 2, L = 0 undecided (a zero within a few 1e-6 of Re s = 0) |
| (b) stars | own stars 1.26 ... 1.29 (`stars502`) | S1: 5 of 5 rows reproduce #6 |
| (b) s1 | fine continuation, window rule | 6 stars, no halving, F3-F7 pass (9 of 9) |
| (b) s2 | fine continuation, window rule | lost at 1.2975, F4 fails (3 of 4) |
| (b) boxes | CB at 1.29 ... 1.25 for s1 | winding +1, planted difference +1 at 5 of 5 |
| kappa | gamma 1e-4 at 1.26 ... 1.29 | K1 4 of 4; K2 n/a (no stored table) |

## Acceptance

| id | check | result |
|---|---|---|
| T1 | 1.30 roots reproduce #366's full-digit s1, s2 (bar 1e-12) | pass, 5.3e-14 and 2.9e-14 |
| T4 | 8 variants at 1.30, spread <= 1e-8 | pass, 2.5e-10 (s1) and 4.2e-12 (s2) |
| S1 | own stars 1.10 ... 1.30 reproduce #6's rows (w to 1e-6, alpha_c to 1e-9) | 5 of 5, worst 2.9e-10 (`devG_stars.log`) |
| F1, F2 | planted P4: exact sequence, one rejected step, bracket (1.28, 1.275) | pass in dev, 8 of 8 mutations fire |
| F3 | window rule at every accepted step | pass, s1 5 steps, s2 0 steps |
| F4 | track reaches 1.25 | s1 pass, **s2 fail** (lost at 1.2975, nonconv) |
| F5, F6 | no star at the limit; star identity (T2) | pass |
| F7 | 8 variants at every accepted star (T4), spread <= 1e-8 | pass at 5 stars of s1 (2.6e-10 to 2.9e-10) |
| T5 | CB boxes | fine: 5 of 5 run pass; the two `fine_*_a1.3000_CB` rows say NOT RUN (the 1.30 stars' boxes are the record's `s1_a1.30_CB`, `s2_a1.30_CB`, T5 2 of 2) |
| K1 | s^2/(q_int - g) identity | 9 of 9 (bar 1e-7, worst 1.6e-15) |
| K2 | #6's stored table reproduced (1.10, 1.20, 1.30) | 3 of 3 (bar 1e-6, worst 2.4e-10) |

## Results

| alpha_0 | s1: Re s | Im s | class | spread | kappa_eff - kappa_c at gamma 1e-4 |
|---|---|---|---|---|---|
| 1.30 | +9.9268e-05 | 0.019068073 | growing | 2.5e-10 | -5.830e-08 (9 of 14 gamma negative) |
| 1.29 | +1.0124e-04 | 0.019753187 | growing | 2.6e-10 | +8.392e-09 |
| 1.28 | +1.0321e-04 | 0.020477915 | growing | 2.6e-10 | +7.727e-08 |
| 1.27 | +1.0516e-04 | 0.021246468 | growing | 2.7e-10 | +1.490e-07 |
| 1.26 | +1.0711e-04 | 0.022063683 | growing | 2.8e-10 | +2.233e-07 |
| 1.25 | +1.0906e-04 | 0.022935144 | growing | 2.9e-10 | +3.013e-07 |

s2: accepted at 1.30 only. Attempts from it: 1.29 NONCONV (moved 0.144), 1.295 WINDOW (iterate left |Im s| < 0.5), 1.2975 at HMIN NONCONV (moved 0.119).

Needle reading of s2 (diagnostic, `diag/` of the raw folder; the form is a reading, not a fit): at the 1.30 root |D| = 5.9e-10 and |D'| = 2.3e3, but
|D| = 3.9e-3 already at a distance of 1e-5 and stays within 2.6e-3 .. 7e-3 out to 1e-2. This is D = c (s - z) / (s - p) with |c| = 4e-3 and
|z - p| = |c| / |D'| = 1.8e-6. The basin of a secant or Newton step is then of order 1e-6 in s.

## Discrepancies and open points

- s2's track is lost; the failure is not tuned away. Part (a)'s halves cannot say on which side of Re s = 0 the second zero lies.
- `boxcheck --prefix=fine_` prints 5 of 7 because it expects a box at the 1.30 start star; this deviates from part 3 of the README ("CB at every
  accepted star") and is not hidden; the 1.30 boxes are the record's.
- `data_graphs.py` `host_specs()` returns "" on this aarch64 board (it reads only an x86 `model name` line); the graph script reads
  `/proc/device-tree/model` instead. The vendored copy is unchanged.
- The l = 3 near-axis search at 1.30 (outside the list, "if time allows") was not run: no protocol or planted control was declared for it.

## Proposed text (not applied)

For `compact_polar.md`, after the #366 update:

> *Update from #502 (numerical evidence, same solver):* s₁ is followed from α₀ = 1.30 to 1.25 in steps of 0.01 and is a growing oscillatory mode at
> every star (Re s from 9.93×10⁻⁵ to 1.09×10⁻⁴, Im s from 0.0191 to 0.0229, class growing at all 8 variants, spread ≤ 2.9×10⁻¹⁰; a winding2
> count with a planted zero finds exactly one zero in the box around it at each of 1.29 … 1.25). κ_eff − κ_c at γ = 10⁻⁴ is negative only at
> α₀ = 1.30 among these stars (+8.4×10⁻⁹ at 1.29, +3.0×10⁻⁷ at 1.25), so the sign of κ_eff − κ_c at small γ does not mark where s₁ grows. Re s
> does not reach 0 on this interval; where it does is not known. s₂ (Re s = 6.9×10⁻⁷ at 1.30) was not followed: its determinant has a zero narrower
> than 10⁻⁵ on a plateau of 4×10⁻³, and the secant is lost within a step of 0.0025.

## Recommended tasks

1. **Extend s1 beyond [1.25, 1.30].** What: the same continuation and boxes from 1.25 down to 1.10 (stars at 1.15, 1.20 exist; the others are built by
   `compact_polar.py stars`) and above 1.30 as far as the family reaches. Why: no sign change of Re s exists on [1.25, 1.30] and the onset of the mode
   is still unlocated; Re s falls by 2e-6 per 0.01 as alpha_0 rises, but no extrapolation is claimed. Acceptance: the declared bars and F3-F7 at every
   star; a bracket of Re s = 0 with a winding2 count on each side if |Re s| >= 1e-5, or the statement that none exists on the interval; the planted
   P4 passes first. Depends on: this branch's `compact_polar_track502_fine.py`.
2. **Follow s2 with a method that does not rely on a |D| basin.** What: scan D at 1e-7 .. 1e-5 around the 1.30 root to locate the pole p of the needle,
   with a planted D = c (s - z) / (s - p) of known z, p run through the same fit first; then track the zero with a smooth unnormalized determinant
   or with alpha_0 steps of order 1e-6. Why: s2 is untrackable by the secant and its Re s = 6.9e-07 sits below the box resolution of 1e-5. Acceptance:
   the planted needle is followed over ten steps of 1e-3 to 1e-9; s2 at 1.2999 is recovered from 1.30 and back to 1e-9; the decay or growth of s2 is
   decided at one star by a count that does not touch Re s = 0. Depends on: none.
3. **The l = 3 near-axis search at alpha_0 = 1.30.** What: the part (a) count (boxes plus planted zero) at l = 3 on the 1.30 star. Why: #366 and this
   issue found l = 2 zeros near the axis, and the l = 3 scans have the same 100-point grid. Acceptance: N from a box with a passing planted check and a
   passing `misplant` mutation; a zero found is polished with the bars of part 1. Depends on: none.

## Files

`compact_polar_track502.py` (record, boxes, kappa), `compact_polar_track502_fine.py` (fine continuation, midpoint stars, P4, F1-F7),
`compact_polar_track502_trace.py` (diagnostic: secant, damped Newton, scan), `compact_polar_track502_graph.py` and `.svg`,
`compact_polar_track502_output.txt`, this note.
