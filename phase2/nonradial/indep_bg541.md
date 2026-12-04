# #541: a mini-star background good to 1e-13, binary128 s_3a replicates on it, and #6's l = 3 reference with a spread

Status words: *numerical evidence* throughout. Nothing here is proved or certified. Proposed text only: no existing file was
changed (`indep_moment532_quad.py`, `polish_zero.py`, `polar_solver.py` and the #501, #532 scripts are unmodified). Every
number is in negative-mass-raw `I541-rpi5` (README there: every check, bar and `--mutate=` written before the runs of record;
the readings added afterwards are named in its "Disclosures"). New files: `indep_bg541.py` (star solver),
`indep_bg541_check.py`, `indep_bg541_shift.py`, `indep_bg541_s.py`, `indep_bg541_ref6.py`, `indep_bg541_ref6_spread.py`,
`indep_bg541_graph.py`, this note.

## Result

| acceptance | outcome |
|---|---|
| B13, two outer radii agree to 1e-13 in A, B, u, F2 on [0.01, 90] | met, 3.331e-16 (R = 120 against R = 150); a 1e-12 shift of A, B, u or F2 gives 1.0e-12 and fails |
| S80, S(80) < 1e-6 on that background, #532's recipe | met, S(80) = 1.508e-7 over 4 zeros (6 with the extension cells); S(70) = 9.6e-10 |
| REF with a spread, #6's solver on the faithful background | s_3a = -1.062289866282198e-07 + 0.133217383804247 i, spread 4.594e-12 (30 of 30 cells); s_3b = -8.968263233567586e-08 + 0.138146034155023 i, spread 2.925e-12 post hoc (22 of 24 converged cells; the declared rule gives 2.7e-3) |
| restated gate, G-b: \|z - REF\| <= spread_REF + S(L) | L = 80 met (6 of 6); **L = 70 not met (0 of 6)**: all six zeros lie 6.09e-7 from REF, with S = 9.6e-10 |
| G-a, the literal gate \|z - s_3a(#6)\| <= 1e-6 | met for all 12 cells (5.4e-8 to 6.1e-7) |

The old #532 backgrounds differ from the new ones by 7.8e-12 to 8.6e-12 (B and u near r = 2.6 to 2.9, A near r = 57 to 65) and
2.5e-13 to 2.7e-13 in M; B13 against them would be 78 to 86 times the bar. The new R = 120 and R = 150 agree to 3.3e-16.

## What was found

- **The background.** Multi-domain Chebyshev-Lobatto collocation, binary128 residual, double sparse LU, spectrally converged
  (R = 120, p = 16 and R = 150, p = 20 agree to 3.3e-16). Planted truth: the manufactured-solution run returns nodes 5.2e-17,
  Hermite midpoints 7.1e-15 and each of six mutations fails; E1 to E5 (ODE residual, interpolation bound, independent IVP,
  mass integral, #6's own star) pass and each mutation fires.
- **S80 passes by the replicate spread, and the spread is Re s.** At L = 80 the six zeros have Im s within 5.7e-9 and Re s from
  -5.2e-9 to -1.56e-7 (REF -1.06e-7). A and B at the same N differ in Re s by 2.7e-8 to 9.8e-8 although the backgrounds agree to
  3.3e-16. At L = 70 the six Re s span 2.3e-10. Cause not found.
- **The L = 70 offset is common to every replicate.** 6.09e-7 for all six cells (N 571 to 691, A and B). It is consistent with the
  box truncation #532 saw at L = 60 (5.913e-6 reproduced on the new background) and falls with L (Im s offsets 6.1e-7 at 70 and
  5.2e-8 to 5.8e-8 at 80, ratio 11 against P1t's 8). The attribution rests on that consistency; no run varied the truncation
  alone. S(L) and spread_REF cannot see a common offset, so G-b at L = 70 fails and was not loosened. L = 90 does not converge.
- **The old backgrounds caused #532's L = 80 offsets by substitution.** Same recipe and (L, N), only the background changed:
  the zeros move by +1.9e-6 to +5.8e-6 in Re s. A smooth 1e-11 shift of u or psi moves the zero by only 4.5e-12 or 9e-14, so
  the feature of the old backgrounds that does it is not isolated.
- **#6's method.** The 3a ladder (#6's own stars at R = 50 and 120, the part-1 backgrounds, rm 35.1 to 60, rtol 1e-8 and 1e-10) agrees
  to 4.6e-12. #6's s_3a and s_3b are reproduced to 4.1e-13 and 1.9e-13 by the driver, and to 2.5e-13 and 2.3e-14 by REF. This is a
  spread over fit choices of one method. It holds no estimate of #6's vacuum exterior, Riccati and DOP853 error.
- **The secant leaves the zero at some rungs, the zero stays.** From 0.1335j (3a) or 0.1385j (3b) the secant ended on a
  neighbouring zero at 0.140856 (3b, R = 50 star, rm = 48), did not converge (3b, rm = 50, three stars) or drifted (3a, rm = 80
  probe). Started from the converged zero the same rungs converge 2.2e-12 to 3.6e-12 from REF (`dev7`, `dev8`, `dev9`). The
  declared 3b spread (2.7e-3) is therefore an artifact of the starting pair, and the post hoc 2.9e-12 is the usable number.

## Proposed text (not applied)

For `indep_moment532.md`, in place of the sentence "Why: 1e-11 in the metric moves the zero by 5e-07 to 4e-06" of task 2 and as
a note under task 3:

"On the part-1 backgrounds (R = 120 and R = 150, agreeing to 3.3e-16 in A, B, u, F2) the same recipe gives S(70) = 9.6e-10 and
S(80) = 1.508e-07, below the 1e-6 bar, against 5.1e-07 and 4.13e-06 on R130 and R150 (#541). At L = 80 the new zeros are
1.9e-06 to 5.8e-06 from the old ones in Re s at the same (L, N), so the old backgrounds, which differ from the new ones by
7.8e-12 to 8.6e-12, caused the L = 80 offsets. A smooth 1e-11 shift of u or psi moves the zero by 5e-12 or less, so a shift of that
size alone does not. At L = 70 the six zeros lie 6.09e-07 from #6's s_3a with a spread of 9.6e-10: the offset is common to the
replicates, and it is consistent with the L = 60 truncation offset (5.913e-06) scaled by 8^(-(L-60)/10). The Re s of the L = 80
zeros scatters over 1.5e-07, the size of Re s."

For #6's reference (task 3 of #532): "#6's s_3a = -1.0622898663e-07 + 0.1332173838042 i and s_3b = -8.968263234e-08 + 0.1381460341550 i,
reproduced on #6's own stars and on the part-1 backgrounds with spreads of 4.6e-12 and 2.9e-12 over the star, the matching radius
rm (35.1 to 60) and rtol. The spread holds no estimate of the vacuum exterior and integrator error of the method."

## Diff proposed for an existing script (not applied, not run)

`polish_zero.py` builds its own star and has no matching radius option, so `indep_bg541_ref6.py` repeats its secant line for line
with a stored star (the control C1 shows the repeat gives #6's values to 4.1e-13). To remove the repeat:

```diff
-if mini:
+if 'bgfile' in opts:    # a stored background through the duck-typed star of indep_bg541_ref6
+    from indep_bg541_ref6 import FileStar
+    st = FileStar(opts['bgfile']); mk = dict(LAM=0., MU=0.); l = int(opts.get('l', 3))
+    guesses = [complex(*(float(v) for v in a.split(','))) for a in args]
+elif mini:
     import mini_bs as mb
...
-        P = PolarProblem(st, l, rtol=rt, **mk)
+        P = PolarProblem(st, l, rtol=rt, rm=float(opts['rm']) if 'rm' in opts else None, **mk)
```

Starting the secant from the previous rung's zero, not from the same guess, avoids the hop at rm = 48 and 50.

## Recommended tasks

1. **Why Re s scatters at L = 80.** Same N, A against B, differ by up to 9.8e-8 in Re s while the backgrounds agree to 3.3e-16
   and Im s agrees to 5.7e-9; at L = 70 Re s agrees to 2.3e-10. Vary one thing at a time (spline sampling of the background,
   N, L between 70 and 80, the outer closure). Criteria: a planted zero with Re s about -1e-7 returned to 1e-9 at L = 80, and the
   scatter at the real zero cut by 10. Why: S(80) is this scatter, and the sign of Re s decides whether the zero is damped or growing. Dependencies: none.
2. **Separate the truncation from other common offsets.** The L = 70 offset is common to all replicates and attributed to the
   box. Run L = 65, 75, 85 and a changed outer closure at L = 70. Criteria: the offset follows one law in L to within S, and
   falls by 10 under the changed closure; or the attribution fails. Why: the restated gate cannot see it. Dependencies: task 1 (L = 85 may not converge; L = 90 does not).
3. **Isolate what in the old backgrounds moved the zero by 1.9e-6 to 5.8e-6.** Swap the interior (r < 10) and exterior (r > 40)
   of old and new files in turn at (80, 721). Criteria: one region reproduces the shift to 10 %. Why: a smooth 1e-11 shift does not
   do it, so a 1e-13 background may still not be the requirement. Dependencies: none.
4. **Bound #6's method error independently.** The spread of 4.6e-12 omits the vacuum exterior, Riccati and DOP853. Part 2
   cannot test it below the truncation offset. After task 2, fit the truncation offset in L and compare the extrapolated zero
   with REF. Criteria: the difference stated with its own spread, and a planted zero through both paths. Dependencies: task 2.
5. **Run the 3b zero through part 2.** Only s_3a was run in binary128 here. Criteria: the same cells at L = 70 and 80 for s_3b
   from REF, G-b stated with the post hoc spread. Dependencies: tasks 1 and 2 for the bar.
