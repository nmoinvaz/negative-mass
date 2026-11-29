# Start-gain slopes of #382 and #395 at B = 0.175, h = 0.005 (#412)

Raw folder: `I412-mac` of negative-mass-raw. Script: `settled_mass_prompt_gain412.py`, output of record `settled_mass_prompt_gain412_output.txt`.
Stored records of `I382-mac` and `I395-mac` only; nothing is re-evolved. The start of the second trapped run is `stretches[1][0]` (#381's reader).

## Answer

The two slopes are not in conflict. #382's -0.9255 is the line over six reads with the edge at the midpoint of its bracket; the nearest read lies 1.5e-10 from
the edge, so the edge moves its ln d. With #395's edge (2.07e-11 higher) the same six reads give -0.9380, 0.0055 from #395's -0.9435. The remaining gap is an
estimator difference: #395's number is a secant of two records at 1e-8 and 1e-6, #382's a line over d <= 5.8e-7.

## What was checked

| check | result at h = 0.005 | at h = 0.01 |
|---|---|---|
| Z1: #382's fit reproduced by its code | s -0.9255, rms 0.0168, 6 reads: pass | -0.9430, rms 0.0238, 5 reads: pass |
| Z2: #395's gain reproduced | 4.345 (secant slope -0.9435): pass | 4.340: pass |
| Z3: #382's records predict #395's gain to 0.046 | 4.357 against 4.345: pass | fails: no #382 record between 8.7e-7 and 2e-6 brackets 1e-6 |
| Z4: a quadratic in ln d gives the secant within 0.01 | -0.9475 against -0.9431: pass | -0.9388 against -0.9426: pass |
| Z6: reference records of the two folders equal | pass | pass |
| ZP1 to ZP3: planted laws | pass | |
| Z7 (supplementary): edge inside the common bracket moves the six-read line by <= 0.01 | **fails**: range 0.0369 | **fails**: range 0.0419 |
| Z8 (supplementary, post hoc): reads closer than 10 widths dropped | range over edges 0.0071; -0.9239 to -0.9309; 0.012 to 0.019 above #395's secant: fails the 0.01 bar | range 0.0016, -0.9352 to -0.9368: pass |

Z3 at h = 0.01 is a failed declared gate: #382's records stop at d = 8.7e-7 in the window, so #395's upper point (1e-6) lies outside them. It is reported, not repaired.

## Decomposition at h = 0.005

| reading | s per e-fold |
|---|---|
| #382: six reads, edge #382 | -0.9255 |
| the same six reads, edge #395 | -0.9380 |
| six reads, edge at either end of the common bracket | -0.9064, -0.9432 |
| five reads with d >= 10 widths, four edges | -0.9239 to -0.9309 |
| the same seven records of #382 (adds `bis` at 1.56e-6), line | -0.9338 |
| the same seven records, quadratic secant 1e-8 to 1e-6 (q = -0.0038) | -0.9475 |
| #395: secant of the two records | -0.9431 (-0.9435 per ln 100) |

The 0.0180 gap splits into 0.0125 from the edge (six reads, edge #382 to #395) and 0.0055 from the estimator.

## Error bars

- The edge is known to the common bracket, 5.7e-11 wide. Over it the six-read slope spans 0.037 (h = 0.005) and 0.042 (h = 0.01), a spread over an edge choice that the
  data cannot narrow. It is larger than the rms of the line (0.017) and than the gap.
- The secant of #395 is edge-robust: its two distances are 1e-6 and 1e-8, known to 0.3 %.
- The quadratic's curvature is small (|q| = 0.004 per e-fold^2) and the line over the same seven records meets the 0.01 bar too (0.0093 from #395's secant), so the data
  do not resolve a curvature; Z4 is blind to `quad_off`.
- At h = 0.01 the edge is known to 5.6e-17 (#394's fine bracket). With it, #382's five reads give -0.9277 (four reads with d >= 10 widths: -0.9355), against -0.9430 with
  #382's midpoint. #382's h = 0.01 slope was shifted by the same effect, and SG2 passed there partly by the edge offset.

## Proposed text (not applied)

`settled_mass_prompt_fate.md`, after the edgescale table: "The slope of a line over reads that include the nearest one (1.5e-10, 2.5 bracket widths from the midpoint) depends on
the edge inside the bracket: the spread over the bracket is 0.037 at h = 0.005 and 0.042 at h = 0.01 (#412). With the edge of #395's bracket the h = 0.005 value is -0.938;
with #394's fine edge the h = 0.01 value is -0.928. Dropping reads closer than 10 widths gives -0.924 to -0.931 (h = 0.005) and -0.935 to -0.937 (h = 0.01)."

`settled_mass_prompt_edge.md`, SG2: "The SG2 failure at h = 0.005 is the edge convention (0.0125 of 0.018) and the estimator (0.0055), not a disagreement of records (#412). The bar 3 sqrt 2 rms
did not include the edge spread, 0.037 in s or 0.17 in the gain."

## Recommended task

Bisect the h = 0.005 ET edge at B = 0.175 and 0.2 to 1e-14 in A (#394's procedure at h = 0.01 reached 5.6e-17) and refit `edgescale` on the reads with d >= 10 widths. Acceptance:
the slope changes by less than 0.01 over the final bracket; the line meets the secant 1e-8 to 1e-6 within 0.01 or the curvature is reported with its bar. Depends on #394's bisection
code and the h = 0.005 reads of #382.
