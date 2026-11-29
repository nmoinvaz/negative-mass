# Does the departure threshold ε below 1e-3 close the miss of the frozen refit at the held-out X members? (#344)

Code: [settled_mass_eps_below.py](settled_mass_eps_below.py), a driver that imports #323's `settled_mass_eps_scan.py` (the readings REF, WJ and
their V3 variants, the refit and the planted pairs) and through it #314's `settled_mass_speed.py` and #296's `settled_mass_eps.py`, unchanged.
Stored runs only; nothing is evolved.
Output of record: [settled_mass_eps_below_output.txt](settled_mass_eps_below_output.txt) (`python3 settled_mass_eps_below.py analyze --part=record` from this
directory, with the raw clone beside the checkout; exit 1: 82 checks, **50 gating fail, all of them outcome checks** (PX 16, PY 16, E12 6, XCLOSE 8, B0R and
B0V 4); the 14 controls and planted checks pass).
Raw output, with the criteria, the planted cases and the mutations declared before any real reading below 1e-3: negative-mass-raw `I344-mac`
(README stages 1 and 2, `dev/`, `record/`, `scripts/`, `ind344.py`). Figure:
[eps_below.svg](https://github.com/nmoinvaz/negative-mass-raw/blob/main/I344-mac/record/eps_below.svg) (raw `I344-mac/record/eps_below.svg`, drawn by `eps_below_graph.py`).
Status words as in AGENTS.md: every number is *numerical evidence*. No sentence here says a result is new. Units: a = 1 is the throat radius of the
initial static wormhole, 8πG = 1, D = 4, h = 0.005, δ = 1e-8, M₀ = 0.223086, bar 6e-5.

## Answer

**No. Below 1e-3 the frozen form does not converge to the nine: X's miss grows as ε falls, and Y, which was within the bar from 1e-3 to 5e-3, leaves it.**
With the fifteen in the fit (REF), X1–X3 miss by +4.8e-5, +2.7e-4, +4.1e-4 at ε = 3e-4 and by −6.5e-5, +5.9e-5, +4.1e-4 at 1e-4 (+9.0e-5, +2.1e-4, +2.0e-4 at 1e-3).
Without e12 (the fourteen) they miss by +3.9e-5, +2.4e-4, +3.6e-4 and −7.7e-5, +1.5e-5, +3.4e-4. The largest X miss rises from 2.13e-4 (1e-3) to 4.07e-4 at both
new ε (1.76e-4 to 3.63e-4 and 3.42e-4 without e12); X3 is beyond the bar at both ε under REF and REF-V3 in both fit sets (WJ at 3e-4 too; WJ at 1e-4 misses X1 and X2 by −3.0e-4 and −4.6e-4, where its joint fit of r_th at B0 reads 1.8e-6 off 1).
N1–N3 stay within the bar (largest 1.7e-5, WJ at 1e-4). Y1–Y3 do not: +6.3e-5, +2.0e-4, +2.7e-4 at 3e-4 and +4.3e-4, +1.6e-3, +2.0e-3 at 1e-4 (REF, fifteen; the fourteen's are within 8 % of these).
The stored rows show why the earlier departures are not comparable: the routes with the late pulse (Y, xc = 5; X, xc = 4) are still settling at t = 11.6 to 12.6, where the departures of 1e-4 and 3e-4 fall (below).
B0's second-order part does not follow −1.41 ε² and −3.24 ε² at the new ε: (r_th − 1)/ε² = −2.33 at 3e-4 and −7.45 at 1e-4, rdot_th/ε² = −3.50 and −5.65. The excess over the law scales as h² (post hoc: ratios 3.9 to 4.0 between h = 0.02, 0.01 and 0.005), so it is the truncation error of the stored runs, which hides the law below about 1e-3.

M − predicted after refitting P4 at the same ε (bar 6e-5; readings as in #323; V3 = B0's reading at the same ε subtracted; "e12" is its residual: in-sample under the fifteen,
predicted under the fourteen; the last column is the fit set's in-sample / leave-one-out maximum). The ε = 1e-3 rows are the control and reproduce #323's (CTRL323):

| ε | fit | reading | N1 | N2 | N3 | X1 | X2 | X3 | Y1 | Y2 | Y3 | e12 | in-sample / LOO |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3e-4 | fifteen | REF | -5.09e-06 | -6.10e-06 | -4.39e-06 | +4.76e-05 | +2.73e-04 | +4.07e-04 | +6.29e-05 | +2.03e-04 | +2.73e-04 | +4.15e-05 | 5.37e-05 / 8.46e-05 |
| 3e-4 | fifteen | WJ | -6.78e-06 | -6.78e-06 | -3.09e-06 | -8.68e-05 | +2.94e-05 | +3.03e-04 | +1.61e-05 | +1.22e-04 | +2.41e-04 | +3.98e-05 | 5.58e-05 / 9.15e-05 |
| 3e-4 | fifteen | REF-V3 | -5.24e-06 | -6.04e-06 | -4.42e-06 | +4.75e-05 | +2.73e-04 | +4.08e-04 | +6.27e-05 | +2.03e-04 | +2.73e-04 | +4.15e-05 | 5.38e-05 / 8.46e-05 |
| 3e-4 | fifteen | WJ-V3 | -6.82e-06 | -6.77e-06 | -3.10e-06 | -8.69e-05 | +2.94e-05 | +3.03e-04 | +1.61e-05 | +1.22e-04 | +2.41e-04 | +3.98e-05 | 5.58e-05 / 9.14e-05 |
| 3e-4 | fourteen | REF | -5.17e-06 | -6.84e-06 | -6.52e-06 | +3.87e-05 | +2.43e-04 | +3.63e-04 | +6.02e-05 | +1.92e-04 | +2.54e-04 | +6.01e-05 | 5.41e-05 / 7.91e-05 |
| 3e-4 | fourteen | WJ | -6.84e-06 | -7.50e-06 | -5.13e-06 | -9.54e-05 | +3.52e-07 | +2.61e-04 | +1.35e-05 | +1.11e-04 | +2.23e-04 | +5.76e-05 | 5.37e-05 / 8.36e-05 |
| 3e-4 | fourteen | REF-V3 | -5.32e-06 | -6.78e-06 | -6.55e-06 | +3.86e-05 | +2.43e-04 | +3.63e-04 | +6.00e-05 | +1.92e-04 | +2.54e-04 | +6.02e-05 | 5.42e-05 / 7.91e-05 |
| 3e-4 | fourteen | WJ-V3 | -6.87e-06 | -7.48e-06 | -5.13e-06 | -9.54e-05 | +3.80e-07 | +2.61e-04 | +1.35e-05 | +1.11e-04 | +2.23e-04 | +5.77e-05 | 5.37e-05 / 8.36e-05 |
| 1e-4 | fifteen | REF | -1.01e-05 | -4.84e-06 | +1.21e-05 | -6.51e-05 | +5.85e-05 | +4.07e-04 | +4.34e-04 | +1.59e-03 | +1.97e-03 | +5.90e-05 | 7.36e-05 / 1.01e-04 |
| 1e-4 | fifteen | WJ | -1.72e-05 | -1.07e-05 | +1.55e-05 | -2.98e-04 | -4.60e-04 | +2.96e-05 | +2.97e-04 | +1.35e-03 | +1.87e-03 | +5.53e-05 | 6.30e-05 / 9.20e-05 |
| 1e-4 | fifteen | REF-V3 | -1.01e-05 | -4.82e-06 | +1.21e-05 | -6.51e-05 | +5.85e-05 | +4.07e-04 | +4.34e-04 | +1.59e-03 | +1.97e-03 | +5.90e-05 | 7.36e-05 / 1.01e-04 |
| 1e-4 | fifteen | WJ-V3 | -1.70e-05 | -1.08e-05 | +1.55e-05 | -2.98e-04 | -4.60e-04 | +2.94e-05 | +2.98e-04 | +1.35e-03 | +1.87e-03 | +5.52e-05 | 6.29e-05 / 9.20e-05 |
| 1e-4 | fourteen | REF | -1.02e-05 | -5.83e-06 | +8.97e-06 | -7.73e-05 | +1.47e-05 | +3.42e-04 | +4.29e-04 | +1.57e-03 | +1.95e-03 | +8.52e-05 | 6.81e-05 / 9.40e-05 |
| 1e-4 | fourteen | WJ | -1.72e-05 | -1.17e-05 | +1.26e-05 | -3.09e-04 | -5.01e-04 | -3.08e-05 | +2.93e-04 | +1.33e-03 | +1.84e-03 | +7.99e-05 | 5.78e-05 / 8.51e-05 |
| 1e-4 | fourteen | REF-V3 | -1.02e-05 | -5.82e-06 | +8.96e-06 | -7.73e-05 | +1.47e-05 | +3.42e-04 | +4.29e-04 | +1.57e-03 | +1.95e-03 | +8.52e-05 | 6.81e-05 / 9.40e-05 |
| 1e-4 | fourteen | WJ-V3 | -1.70e-05 | -1.17e-05 | +1.26e-05 | -3.09e-04 | -5.01e-04 | -3.09e-05 | +2.93e-04 | +1.33e-03 | +1.84e-03 | +7.99e-05 | 5.78e-05 / 8.50e-05 |
| 1e-3 | fifteen | REF | -4.77e-07 | -2.15e-06 | +1.21e-06 | +9.00e-05 | +2.13e-04 | +1.98e-04 | +2.87e-05 | +5.28e-05 | +1.83e-05 | +5.51e-05 | 5.51e-05 / 7.90e-05 |
| 1e-3 | fifteen | WJ | -1.24e-06 | -2.56e-06 | +1.64e-06 | +3.92e-05 | +1.43e-04 | +1.83e-04 | +9.54e-06 | +2.51e-05 | +1.26e-05 | +5.16e-05 | 5.16e-05 / 7.84e-05 |
| 1e-3 | fifteen | REF-V3 | -1.86e-06 | -1.58e-06 | +9.17e-07 | +8.89e-05 | +2.14e-04 | +1.99e-04 | +2.74e-05 | +5.37e-05 | +1.85e-05 | +5.52e-05 | 5.52e-05 / 7.91e-05 |
| 1e-3 | fifteen | WJ-V3 | -2.41e-06 | -2.07e-06 | +1.39e-06 | +3.83e-05 | +1.44e-04 | +1.84e-04 | +8.42e-06 | +2.58e-05 | +1.28e-05 | +5.16e-05 | 5.16e-05 / 7.82e-05 |
| 1e-3 | fourteen | REF | -4.96e-07 | -2.93e-06 | -1.41e-06 | +7.89e-05 | +1.76e-04 | +1.43e-04 | +2.57e-05 | +3.96e-05 | -4.30e-06 | +7.90e-05 | 3.96e-05 / 6.31e-05 |
| 1e-3 | fourteen | WJ | -1.25e-06 | -3.30e-06 | -8.10e-07 | +2.88e-05 | +1.08e-04 | +1.32e-04 | +6.70e-06 | +1.28e-05 | -8.35e-06 | +7.40e-05 | 3.97e-05 / 6.73e-05 |
| 1e-3 | fourteen | REF-V3 | -1.85e-06 | -2.37e-06 | -1.70e-06 | +7.77e-05 | +1.77e-04 | +1.44e-04 | +2.44e-05 | +4.05e-05 | -4.15e-06 | +7.91e-05 | 3.99e-05 / 6.28e-05 |
| 1e-3 | fourteen | WJ-V3 | -2.39e-06 | -2.82e-06 | -1.06e-06 | +2.78e-05 | +1.09e-04 | +1.33e-04 | +5.60e-06 | +1.35e-05 | -8.22e-06 | +7.41e-05 | 3.99e-05 / 6.70e-05 |

| acceptance (issue #344, and the task's items) | verdict | numbers |
|---|---|---|
| the control: at ε = 1e-3 the code path reproduces #323's rows | **met** | CTRL323: 224 of 224 printed numbers (a, b, c, in-sample, LOO and the nine residuals of 16 rows: four readings at 1e-3, 2e-3, 5e-3, 1e-2) to half a unit of the last printed digit, which is #323's own reproduction (the coordinator's rerun equals its output of record apart from the header); CTRLIND: the coordinator's independent reader's fifteen and fourteen X rows to 9.5e-7 (bar 2e-6); FRZ 3.4e-11 |
| every departure lies inside the stored rows at both ε | **met** | DEPIN: earliest t_dep 9.602 (e7 at 1e-4); smallest margins: 3.60 to the t ≥ 6 clip, 6.60 to the first row (t = 3), 5.40 to the last row, 9.60 to the locus start; the readings are the same with and without e12 (e12 departs at 20.6 and 19.6) |
| X1–X3 residuals reported at both ε, with and without e12 | **met (reported)** | table above; PX: 0 of 16 pass (four readings × two fit sets × two ε); X3 +3.4e-4 to +4.1e-4 under REF and REF-V3 at both ε in both fit sets |
| N and Y within 6e-5 at both ε | **N met, Y not met** | PN: 16 of 16 pass (largest 1.7e-5); PY: 0 of 16 pass (REF: 2.7e-4 at 3e-4, 2.0e-3 at 1e-4; WJ 2.4e-4, 1.9e-3; the fourteen the same within 8 %) |
| B0's second-order part against −1.41 ε² and −3.24 ε² at both ε | **reported; B0R, B0V not met (4 of 4)** | r_th − 1 = −2.095e-7, −7.450e-8 (the ε² law gives −1.3e-7, −1.4e-8); rdot_th = −3.151e-7, −5.645e-8 (−2.9e-7, −3.2e-8); the excess over the law is −8.3e-8 and −6.0e-8 in r_th, −2.3e-8 and −2.4e-8 in rdot_th, and scales as h² (post hoc, `b0_floor.py`) |
| XCLOSE (declared): at some new ε all nine within 6e-5 and the fit set's in-sample error at most 6e-5 | **not met**, 8 of 8 | the in-sample errors are 5.4e-5 and 7.4e-5 (REF, fifteen) at 3e-4 and 1e-4; X and Y miss |
| the graph of the X, N and Y residuals against ε from 1e-4 to 2e-2, #323's ε with these, with and without e12 | **done** | `eps_below.svg` (raw), four panels (REF and REF-V3, each over the fifteen and the fourteen, e12's own miss drawn in the fourteen's); built by `/arriba:graph-data`'s primitives |

## What is read

The same readings as #323 (REF: #266's `member_at` and #267's `speed_at` at the departure of |odd|/r = ε; WJ: #314's joint fit of (r_th, s_th); each with B0's reading at the same ε subtracted),
the same form P4 of #295 with M₀ = 0.223086 fixed, plain least squares over the fifteen and, new here, over the fourteen (the fifteen without e12), predicting the nine and e12.
The departure moves earlier with 1.95 to 2.07 per decade of ε at every member (MONO): t_dep(1e-4) is 11.3 to 11.9 for the δ = 1e-8 members, 9.6 for e7 (δ = 1e-7) and 19.6 for e12.

## Where the earlier departures sit in the stored rows (post hoc, not declared in stage 1)

The reference reading's change from ε = 1e-3 to 1e-4, and the state in the rows (`I344-mac/route_state.py`, `record/route_state.2.log`):

| route | members | largest \|Δγ₁\|/γ₁ (1e-3 to 1e-4) | state in the rows of the middle member |
|---|---|---|---|
| B, δ, W, C, N | 18 | 0.3 to 0.9 % | γ₁ within 1 % of its late value from t = 10.5 (C2, N2, W2: 0.0475 to 0.0482 at 10.5 and 11.5) |
| X (xc = 4, w = 1.5) | X1–X3 | 5.1 %, 2.3 %, 0.7 % | X2: γ₁ = 0.0384, 0.0441, 0.0487, 0.0478 at t = 9.5, 10.5, 11.5, 12.5 (an overshoot at 11.5, where ε = 1e-4 departs, 11.65) |
| Y (xc = 5, w = 0.7) | Y1–Y3 | 13.8 %, 10.6 %, 7.2 % | Y2: γ₁ = 0.0314, 0.0350, 0.0418, 0.0478 at the same t (still rising; ε = 1e-4 departs at 11.60, 3e-4 at 12.56) |

At 3e-4 (t_dep 12.6) Y's γ₁ is within 0.6 % of its value at 1e-3 and the miss is still 2.7e-4, so the transient of γ₁ is not all of it: the speed of the throat also changes between the two departures
(X3: rdot_th −2.4e-3, −4.2e-3, −6.3e-3 at 1e-3, 3e-4, 1e-4, against 1.8e-3 in magnitude at most among the fifteen at 1e-4), which is the leverage of #305 (up to 3.06) growing as ε falls.
This is a description of the stored rows next to the misses. It does not separate the two causes; no new run was made.

## N, X and Y against ε, and the window (post hoc)

Largest |M − predicted| per group, REF, fifteen / fourteen (fine grid ε = 1e-4 × 10^(k/8), then #323's grid; the full table is in the output):

| ε | N | X | Y |
|---|---|---|---|
| 1.0e-4 | 1.2e-5 / 1.0e-5 | 4.07e-4 / 3.42e-4 | 1.97e-3 / 1.95e-3 |
| 1.78e-4 | 9.1e-6 / 9.9e-6 | 4.67e-4 / 4.17e-4 | 4.96e-4 / 4.75e-4 |
| 3.0e-4 | 6.1e-6 / 6.8e-6 | 4.07e-4 / 3.63e-4 | 2.73e-4 / 2.54e-4 |
| 5.6e-4 | 3.1e-6 / 3.9e-6 | 2.72e-4 / 2.28e-4 | 1.27e-4 / 1.15e-4 |
| 7.5e-4 | 2.5e-6 / 3.3e-6 | 2.36e-4 / 2.02e-4 | 8.35e-5 / 7.13e-5 |
| 1.0e-3 | 2.2e-6 / 2.9e-6 | 2.13e-4 / 1.76e-4 | 5.28e-5 / 3.96e-5 |
| 5.0e-3 | 2.5e-5 / 2.7e-5 | 2.02e-4 / 7.49e-5 | 3.52e-5 / 4.22e-5 |
| 1.0e-2 | 9.3e-5 / 7.9e-5 | 8.80e-5 / 1.17e-4 | 1.20e-4 / 1.04e-4 |

With the fifteen, Y crosses the bar between 7.5e-4 and 1e-3 going down, N and Y together are within it only for ε from about 1e-3 up to 7.5e-3 to 1e-2 (#323: N and Y exit between 7.5e-3 and 1e-2),
and X is beyond it at every ε of this table. Over the fourteen X's miss falls from 1.76e-4 at 1e-3 to 7.5e-5 at 5e-3 (REF) and rises as ε falls below 1e-3;
the two fit sets agree to within 5e-5 at both new ε (X3 4.07e-4 and 3.63e-4 at 3e-4), so e12 is not what holds the miss at the new ε.

## e12 and the first-order mode (post hoc)

e12's own miss under the fit that does not hold it is +7.9e-5 at 1e-3, +6.0e-5 at 3e-4 and +8.5e-5 at 1e-4 (REF; fine grid minimum +6.0e-5 at 3e-4 to 3.2e-4): it does not fall as ε falls, as a first-order-in-ε
contamination of its reading would (the README's prior). E12 passes in two of eight verdicts (WJ at 3e-4: +5.8e-5). The fifteen's in-sample error is 5.4e-5 at 3e-4 and 7.4e-5 at 1e-4.
The form over all 24 members (post hoc, #343's ALL): in-sample maximum 1.25e-4 at 3e-4 (e12; WJ: Y3) and 1.56e-3 at 1e-4 (Y3); over the 23 without e12, 1.11e-4 (e11) and 1.55e-3.
The fit over the 21 that are not X predicts X at 3e-4 to −2.1e-5, +6.2e-5, +1.33e-4 (20 without e12: −3.2e-5, +2.4e-5, +7.4e-5), nearer to the bar than the fifteen's (+4.8e-5, +2.7e-4, +4.1e-4), but no fit over all 24 (in-sample 1.25e-4) or over the 23 (1.11e-4) describes the members at 3e-4 within the bar.

## B0's second-order part

| ε | (r_th − 1)/ε² | rdot_th/ε² | r_th − 1 | ε² law | excess | rdot_th | ε² law | excess |
|---|---|---|---|---|---|---|---|---|
| 1e-4 | −7.45 | −5.65 | −7.450e-8 | −1.41e-8 | −6.0e-8 | −5.645e-8 | −3.24e-8 | −2.4e-8 |
| 3e-4 | −2.33 | −3.50 | −2.095e-7 | −1.27e-7 | −8.3e-8 | −3.151e-7 | −2.92e-7 | −2.3e-8 |
| 1e-3 | −1.50 | −3.26 | −1.496e-6 | −1.41e-6 | −8.6e-8 | −3.261e-6 | −3.24e-6 | −2.1e-8 |

The ε² law holds from 1e-3 to 1e-2 (#296: −1.41, −3.24 at 1e-2). The excess over it is −6.0e-8, −8.3e-8, −8.6e-8 in r_th and −2.4e-8, −2.3e-8, −2.1e-8 in rdot_th at 1e-4, 3e-4, 1e-3: it does not shrink with ε, and at 1e-4 it is 80 % of the r_th reading and 43 % of the rdot_th reading.
(At 2e-3 and above the interpolation wobble of the reader, ±8 %, hides an excess of this size.)
B0 does not enter the fifteen's refit; it enters V3, where at the new ε it subtracts mostly that excess: REF and REF-V3 rows agree to 1.5e-7 at 3e-4 and 1e-4. WJ's r_th − 1 at B0 is +8.4e-7 and +1.8e-6 there (noise of the joint fit).
`b0_floor.py` (post hoc, three stored h; `record/b0_floor.1.log`) reads whether the excess depends on h: it does, as h². The excess over −1.41 ε² in r_th is −9.5e-7, −2.4e-7, −6.0e-8 at ε = 1e-4 for h = 0.02, 0.01, 0.005 (ratios 3.9, 4.0), −1.31e-6, −3.29e-7, −8.26e-8 at 3e-4 (4.0, 4.0), and in rdot_th −3.81e-7, −9.54e-8, −2.41e-8 at 1e-4 (4.0, 4.0). The stored runs' own truncation error sets a floor on a static member's reading of about −6e-8 to −9e-8 in r_th at h = 0.005; the second-order part −1.41 ε² exceeds it by more than ten times only for ε ≳ 1e-3.

## Error bars and defects (kept separate)

| kind | what | size |
|---|---|---|
| reading, interpolation | planted B0 (B0PL): the reader's gain on (r_th − 1) from interpolating rows every 0.5 in t | 1.010 to 1.176, depending on where the departure falls between two slices |
| reading, speed window | the same: gain on rdot_th (the ±0.5 window) | 1.149 to 1.151 |
| independent reader | `ind344` (nothing shared with the repository) against this code, REF-V3, the nine under both fits and e12 | ≤ 3.6e-6 at 1e-4 (where Y reaches 2e-3), 7.6e-7 at 3e-4, 2.5e-7 at 1e-3 (bar 5e-6) |
| the refit | the fit set's in-sample / leave-one-out maximum, REF | 5.4e-5 / 8.5e-5 (3e-4), 7.4e-5 / 1.0e-4 (1e-4), fifteen; 5.4e-5 / 7.9e-5 and 6.8e-5 / 9.4e-5, fourteen |
| roundoff realization | M of the earlier members | ≤ 2.1e-6 (#283, #295; not remeasured) |

Defects, all mine, none changing a declared criterion:

- Stage 1's sentence about the development baseline says "PX 24 of 24"; its 32 failures are PX 16, E12 8 and XCLOSE 8 (the README of stage 1 is committed and was not edited; the correction is in stage 2).
- `ind344`'s mutation `no-sub` does not fire at the proxy ε or on the record (declared blind in stage 1: V3's subtraction is −1.4 ε² in r_th, 1.3e-7 and 1.4e-8 at the new ε). `one-eps` fires.
- The figure was drawn three times: the first had Y's 2e-3 set the y range and 5e-2 beyond the axis; the y range is ±5e-4 now, with the values beyond drawn at the frame and named in the footnote, and the axis ends at 2e-2.
- `route_state.py` stopped on its first run (`KeyError` on a row time of 9.5: the stored slices are not on round values); fixed before any number was read from it.
- Mutation runs skip the post hoc block (it reads ε × 10 beyond the stored rows under `dep_eps`): a code change after the record, in a path only mutated runs take (commit bce6735). The output of record is of 200864a.
- No declared mutation effect was wrong on the record (14 of 14 MATCH; #323's `wj_swap` had one). `route_state.py` and `b0_floor.py` have no mutations: they print stored numbers and gate nothing.

## Controls and mutations

82 checks: 14 controls and planted checks pass (CFG, RUNS, DEPIN, DEPX 1.8e-6, MONO 1.947 to 2.067 per decade, B0CTRL, CTRL323 224 numbers, CTRLIND 9.5e-7, FRZ 3.4e-11, PRD_REF, PRD_WJ, PL2 6.0e-7, B0PL, PL4), 68 outcome checks
(PN 16 pass; PX 0 of 16, PY 0 of 16, E12 2 of 8, XCLOSE 0 of 8, B0R and B0V 0 of 4).
Planted, at ε = 1e-3, 3e-4, 1e-4: PRD_REF (t_dep 7.2e-6, γ₁ 4.8e-10, r_th 8.9e-9, rdot_th 4.6e-7 against bars 2e-5, 1e-5, 1e-7, 5e-6), PRD_WJ, PL2 (24 planted members with drift: scan equals the analytic expectation to 6.0e-7, bar 1e-6,
where the expected misses reach 1.7e-3), B0PL (r_th 6.4e-10, rdot_th 0.45 % against 2e-9 and 1 %), PL4 (a planted ε-independent X offset and a first-order contamination of one fit member: over the fourteen the offsets are returned to 4e-17,
over the fifteen the deviation from the fourteen falls 1.57e-4, 4.17e-5, 1.33e-5 and X's miss moves).
Mutations: 14, effects computed on the proxy grid (ε = 1.778e-3, 1.334e-3) before any real reading below 1e-3 (`I344-mac/dev/mut/`). On the record all 14 newly fire exactly their declared sets (`record/mut/`, every exit 0). `ind344`'s `one-eps` fires K1, K2, K3 (1.95e-3, 1.95e-3, 1.9e-5 against 5e-6); its `no-sub` does not (declared blind).

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, δ = 1e-8, h = 0.005, refitting P4 over the fifteen or the fourteen at ε = 3e-4 and 1e-4, N1–N3 stay within 6e-5 (≤ 1.7e-5), Y1–Y3 and X3 do not (Y up to 2.0e-3, X3 +3.4e-4 to +4.1e-4),
  and the largest X miss rises from 2.1e-4 (1e-3) to 4.1e-4 as ε falls to 3e-4 and 1e-4. Two readers agree (≤ 3.6e-6).
- *Shown:* B0's reading at 3e-4 and 1e-4 is not −1.41 ε², −3.24 ε²; the excess over the law is about constant in ε from 1e-4 to 1e-3 and scales as h² (a truncation offset of the stored runs, h = 0.02, 0.01, 0.005).
- *Shown:* e12's miss under the fourteen's fit does not vanish as ε falls (+7.9e-5, +6.0e-5, +8.5e-5 at 1e-3, 3e-4, 1e-4).
- *Not shown:* where the departure state stops being the settled state. The rows next to the misses (above) point to the late-pulse routes still settling and to the speed's leverage growing; neither is separated.
  The relation was tested only for ε ≥ 1e-3 by #323 and the window ε ≈ 1e-3 to 7.5e-3 is where N and Y hold.
- *Not shown:* the form outside its data (X's speeds), h (0.005 only), other routes, D = 5, 6.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_eps_scan.md` ("Recommended tasks" 2, "Limits": "ε below 1e-3 (not read)") and `critical_ghost.md` §1.3's "Update from #323": the direction of ε below 1e-3 is now read and the miss does not converge to zero.
2. #323's answer "X's miss does not follow ε" holds from 1e-3 to 5e-3 with the fifteen; below 1e-3 it follows ε upward (2.1e-4 to 4.1e-4), and the readings at 3e-4 and 1e-4 of the late-pulse routes sit next to a state that is still settling (not separated from the speed's leverage).
3. #296's "−1.41 ε²" for the static member is readable at h = 0.005 only for ε ≥ 1e-3; at 3e-4 and 1e-4 the reading is dominated by the runs' h² truncation offset (−6e-8 to −9e-8 in r_th, −2.3e-8 in rdot_th at h = 0.005, four times larger at h = 0.01).

## Proposed text (for the coordinator; none applied)

**`settled_mass_eps_scan.md`**, "Limits", replace "ε below 1e-3 (not read)" and add to "What this says": "*Tested in #344* (`settled_mass_eps_below.md`): refitting the fifteen (and the fourteen without e12) at ε = 3e-4 and 1e-4 predicts N1–N3 within the
bar (≤ 1.7e-5) and misses Y1–Y3 (up to 2.7e-4 and 2.0e-3) and X3 (+4.1e-4 at both); the largest X miss rises from 2.13e-4 at 1e-3 to 4.07e-4. The relation holds, for N and Y, for ε from about 1e-3 to 7.5e-3."

**`critical_ghost.md` §1.3**, after the "Update from #323" bullet:

> - *Update from #344* (`wormhole_evolution/settled_mass_eps_below.md`; *numerical evidence*):
>   - Refitting the frozen form at ε = 3e-4 and 1e-4, with and without e12, N1–N3 stay within the bar (≤ 1.7e-5); Y1–Y3 leave it (2.7e-4 at 3e-4, 2.0e-3 at 1e-4) and the largest X miss rises from 2.1e-4 (1e-3) to 4.1e-4, X3 at +3.4e-4 to +4.1e-4.
>   - In the stored rows the late-pulse routes (X, Y) are still settling at the earlier departures (Y2: γ₁ = 0.031, 0.035, 0.042, 0.048 at t = 9.5 to 12.5); the speed of X3 at the departure triples.
>   - So lowering ε does not remove #305's miss; the relation holds for N and Y only from ε ≈ 1e-3 to 7.5e-3. B0's reading is −1.41 ε², −3.24 ε² only from 1e-3 up.

**Paper V**, after the sentence on the threshold scan: "Lowering the threshold to $3\\times10^{-4}$ and $10^{-4}$ does not remove the miss: the refit still predicts the third route and the route of width $0.7$ at the centre $5.0$ at $3\\times10^{-4}$ no better than the bar
(the latter misses by $2.7\\times10^{-4}$ and, at $10^{-4}$, $2.0\\times10^{-3}$), and the members of largest leverage of the route of width $1.5$ miss by $3.4\\times10^{-4}$ to $4.1\\times10^{-4}$, with or without the member $\\delta=10^{-12}$ in the fit (\\texttt{notes/wormhole\\_evolution/settled\\_mass\\_eps\\_below.md})."
(That sentence needs rewording to the paper's own routes before use: N holds at both thresholds, Y and X do not.)

## Limits

- D = 4, δ = 1e-8, family G with its ghost pulse unchanged, the stored points at h = 0.005 only; ε = 3e-4 and 1e-4 gate, the fine grid, the 24-member refit, the speed the miss needs and the B0 and route diagnostics are post hoc and gate nothing.
- The post hoc blocks (fine grid, e12 against ε, ALL24, X21, `route_state.py`, `b0_floor.py`) read all 24 members; `route_state.py` and `b0_floor.py` were added after the record was read and are not in the stage 1 list.
- The reader's interpolation and window gains (B0PL) are properties of the readers shared by every earlier note; at the new ε they do not change a conclusion (the misses are 5 to 30 times the bar).
- The "moves" rule (25 %): the largest X miss moves for all eight (reading, fit) pairs, upward (e.g. REF, fifteen: 2.13e-4, 4.07e-4, 4.07e-4 at 1e-3, 3e-4, 1e-4).

## Recommended tasks

1. *Where does each route's departure state settle?* What: for the 24 members, the first t after which γ₁(t) and r_th(t) of the stored rows stay within 1e-3 (relative) of their values at ε = 1e-3's departure, and the ε at which t_dep reaches it;
   the refit at that route-aware reading. Why: the misses at 3e-4 and 1e-4 sit next to a settling transient of the late-pulse routes; a departure defined by the member's own settling would separate it from the speed's leverage.
   Acceptance (can fail): the ε above which all 24 are settled to 1e-3 named, and N, X, Y within 6e-5 at the route-aware reading or the residuals reported; the planted data of #314's PPRED first. Stored runs only.
2. *Is the h² offset common to the members?* What: V3 subtracts B0's reading; B0's offset at h = 0.005 is −6e-8 to −9e-8 in r_th and −2.4e-8 in rdot_th. Read each member of the B family (stored at h = 0.02, 0.01, 0.005) at 3e-4 and 1e-4 and report its h² offset against B0's. Why: at the new ε V3 subtracts mostly this offset, assuming it equal for every member. Acceptance (can fail): the B-family members' offsets within 25 % of B0's, or the differences reported. Stored runs only.
3. *X's speeds outside the fifteen's range.* What: new members at xc = 4, w = 1.5 and at B between X1 and X3 with the larger speeds, or fifteen-sized members at xc = 4 (new runs). Why: X3's rdot_th at the departure is −2.4e-3 to −6.3e-3 against −1.8e-3 at most for the fifteen; the miss at 1e-3 may be the extrapolation of the form in the speed. Acceptance: members in X's speed range predicted within 6e-5 by the fifteen, or not. Dependencies: new runs.

## Files

`settled_mass_eps_below.py` (commands `analyze --part=dev|record [--mutate=NAME] [--baseline=LOG]`), `settled_mass_eps_below_output.txt` (the log of record: raw `I344-mac/record/analyze_record.1.log`), this note;
raw `negative-mass-raw/I344-mac` (`README.md`: stage 1 criteria, planted cases, 14 mutations with their development effects, the independent reader's mutations; stage 2 the record; `dev/` the development logs and `dev/mut/` the mutation runs on the proxy grid;
`record/analyze_record.1.log`, `record/mut/` the 14 mutations on the record, `record/ind344_*.log`, `record/route_state.2.log`, `record/b0_floor.1.log`, `record/graph.3.log`, `record/eps_below.svg`; `ind344.py`, `eps_below_graph.py`, `route_state.py`, `b0_floor.py`, `scripts/`).
