# #539: the contour first moment of the cached D is biased by exp(Re G - lg + I~), and the corrected moment starts a fallback

Proposed text, not applied. Status words as in AGENTS.md. Everything below is **numerical evidence**; D is #6's `polar_solver` determinant
(l = 2, polar) continued with #520's complex-rotated exterior ray (theta = 0.6) and its projected Zerilli rows, as in #527 and #538.
Output of record: `compact_polar_moment539_output.txt` (made by `scripts/record539.sh` in the raw folder). Graph and its script:
`graph/ratios539.svg`, `graph/graph_ratios539.py` in the raw folder (the SVG parses as XML; it was not viewed, rpi5 has no renderer; the
`/arriba:graph-data` skill was not in this session's list, so the script uses the vendored `data_graphs.py` of #538's graph). Raw:
`negative-mass-raw/I539-rpi5` (its README holds every declaration, with the addendum that declared each later step before it ran).
Code: `compact_polar_moment539.py` (subcommands `planted`, `predict`, `real`, `planted_x`, `asym`, `jobs`),
`compact_polar_moment539_winding.py` (winding2.py with the raw D, the start R_s and the log of every QR normalization recorded),
`compact_polar_moment539_describe.py` (descriptive table), `compact_polar_moment539_fallback.py` (`starts`, `real`, `plant`, `compare`).

## Answer

#538's hypothesis is right in kind and wrong in size: the cached value is D_cached = h e^q with h holomorphic and q = Re G - lg + I~, where lg is the
log of the QR normalizations of one D, and I~ = -int_{R_c}^{R_s} (l1 + l2 + k+ + k-) dR is the transport of the scalar plane from R_c to its s-dependent
start R_s = R_c + T(s) e^(-i theta); e^(Re G) alone (P-B) overshoots the observed bias 48 to 456 times (48 to 412 on the nine boxes of run 0). The parameter-free prediction
D_cached e^(-q_X) gives |Delta_X| / observed bias = 0.995 to 1.000 on the six boxes holding the zero at alpha_0 = 1.01265 (0.981 to 1.003 on all eleven boxes, two of
them held out), removes the bias to 8.3e-8 to 7.5e-7 against bars 2.9e-6 to 4.9e-5, and moves locR-BA's moment from 1.06e-4 to 6.0e-7 from z0.
The fallback (secant alone from that corrected moment of a count-1 box) reaches #527's polished root in 6 evaluations (14 from the uncorrected moment) and
recovers a planted zero the scan misses in 6 evaluations on two geometries (each scan fails its acceptance, ending 1.5e-3 and 3.7e-3 from it).

## What ran

| what | result | rc | wall |
|---|---|---|---|
| `planted` (synthetic zero, analytic and times e^q), plain; 7 mutations | 10 of 10; each mutation fires (`change_h` 2, `drop_factor` 5, `corr_off` 2, `coarse_nodes` 1, `reverse` 7, `z_off` 6, `stride_off` 1 check) | 0; 1 each | seconds |
| 9 contours with (D, R_s, lg) recorded: locR, A, B, BA, BB, S2, strips 1.0125, 1.0122, 1.0119 | counts 1, 0, 1, 1, 0, 1, 0, 0, 0; planted difference +1 each | 0 each | 11 to 23 min each |
| `real` (P-B, P-N), plain; 9 mutations | 4 of 9 (R1, R2, R3c, R4, ACC fail as written); 8 mutations change the failing set, `z0_off` changes numbers only (R3c fails unmutated) | 1 each | about 2 min |
| `describe`, `asym` (post hoc, not checks) | tables below | 0 | seconds |
| N1, N2 (held-out boxes, declared before their counts) | counts 0 and 0; planted difference +1 each | 0 each | 11.5, 14.3 min |
| `planted_x` (X0), run 1 and run 2; `x_sign` | 1 of 1 each; `x_sign` fires (2.0) | 0; 1 | seconds |
| `real --px` run 1 (48 against 32 point rule), plain; 4 mutations | 6 of 7: **X0b FAIL 2.36e-6 (bar 1e-9)**; mutations fire X1, X2 or X5 | 1 each | about 2 min |
| `real --px --quad comp` run 2 (dyadic panels), plain; 5 mutations | **7 of 7**; `x_off`, `x_sign`, `x_c80` fail X1, X2; `corr_off` fails R5b, X5; `quad_coarse` fails X0b (1.4e-5) | 0; 1 each | about 2 min |
| step 4 `real`, F1 (secant alone from the corrected moment of locR-BA); `start_other` | 3 of 3, root = z0 to 6.1e-16, 6 evaluations; `start_other` 1 of 3 (F1a, F1b fail, 42 evaluations) | 0; 1 | 54 s; 310 s |
| step 4 `real --mutate start_raw` (the uncorrected moment, comparison arm) | 3 of 3, 14 evaluations (does not fire F1b; see Limits 6) | 0 | 124 s |
| step 4 `plant`, miss (0, -2.5e-3), plain; `fb_off`, `start_other`; arm `start_raw` | 4 of 4, p to 0, 6 evaluations; `fb_off` 2 of 4 (F2b, F2c), `start_other` 2 of 4 (42 evaluations, 8.9e-3 off); `start_raw` 4 of 4, 10 evaluations | 0; 1, 1; 0 | 1168 s (scan 98 evaluations), 0, 270, 71 s |
| step 4 `plant`, miss (0, +2.5e-3), plain | 4 of 4, p to 0, 6 evaluations (scan 114 evaluations, ends 3.66e-3 off) | 0 | 1195 s |
| step 4 `compare` (F3), plain; `same` | 2 of 2 (6 against 14, 6 against 10); `same` 0 of 2 | 0; 1 | seconds |
| `repro539.py` (run 0 against run 2 on the nine common boxes); `perturb` | max difference 0 (bar 0); `perturb` fires (1.0e-12) | 0; 1 | seconds |

Compute: 16:11 to about 20:10 (PST) on 2026-12-03, at most two processes at a time; the longest contour was 23 min, no evaluation approached 4 h, the 10 h limit was not reached.
Contour evaluations: 11 new contours (the nine, N1, N2) plus the development box; #527's cache was read for R3a only. Logs are never overwritten: `logs/*539*.log`, `done/*539*.rc`, `runs/*539*.json`.

## Acceptance

| id | check | result |
|---|---|---|
| step 1 | planted function, analytic and times e^q, bias predicted before the run; mutations drop the factor and change h | pass: 10 of 10, predicted -(1/2 pi i) closed form agrees to 1.4e-16 (P2b) and to 5.6e-7 (P2, bar 2e-6); `drop_factor`, `change_h` fire |
| step 2 | #538's factor on locR-BA and locR-B | **P-B rejected**: ratio 139 and 244 (R1: 0 of 9, factor 48 to 412); P-N (Re G - lg) gets the size (1.13 to 1.75 on 9 of 9) and not the direction (R3c 3 of 9) |
| step 3 | second contour S2 (own nodes, inside locR, holds z0) | pass: S2 P-X ratio 0.999, error 8.3e-8 (bar 7.0e-6); remainder per unit area \|rho\|/A 34.4 on S2, 34.5 on locR (descriptive) |
| named cause | P-X predicts the bias on two boxes within a factor 2 | pass on run 2 (X0, X0b, X5, X1 6 of 6, X2 2 of 2); run 1 failed X0b, see Limits 3 |
| fallback | F1 (real zero), F2 (planted zero the scan misses, two misses), F3 (corrected against raw start); each named mutation fires | pass: F1 3 of 3, F2 4 of 4 and 4 of 4, F3 2 of 2; `start_other`, `fb_off`, `same` fire |

## Results

Ratio of the predicted bias to the observed one, angle of the predicted bias against the observed one for P-X, and the error of the corrected moment against its
bar (bar_M = max(0.1 obs, 2 floor)); count-0 boxes compare the moment with 0. Printed by `graph/graph_ratios539.py` and the P-X lines of `logs/real539y_none.log`.

| box | count | P-B | P-N | P-X | angle X (deg) | corrected error / bar_M |
|---|---|---|---|---|---|---|
| locR | 1 | 145 | 1.28 | 1.000 | 0.1 | 7.5e-7 / 4.9e-5 |
| locR-A | 0 | 111 | 1.22 | 1.000 | -0.1 | 4.2e-7 / 4.0e-5 |
| locR-B | 1 | 244 | 1.26 | 0.996 | -0.2 | 5.8e-7 / 1.1e-5 |
| locR-BA | 1 | 139 | 1.13 | 0.995 | -0.2 | 6.0e-7 / 1.1e-5 |
| locR-BB | 0 | 412 | 1.27 | 0.995 | 0.1 | 1.6e-7 / 2.9e-6 |
| S2 | 1 | 115 | 1.26 | 0.999 | 0.0 | 8.3e-8 / 7.0e-6 |
| N1 (held out) | 0 | 456 | 2.76 | 1.003 | 0.5 | 1.9e-7 / 2.2e-6 |
| N2 (held out) | 0 | 174 | 1.37 | 1.000 | -0.2 | 6.4e-7 / 2.2e-5 |
| strip 1.0125 | 0 | 304 | 1.75 | 0.987 | 1.9 | 2.8e-6 / 1.2e-4 (floor-limited) |
| strip 1.0122 | 0 | 61 | 1.37 | 0.981 | 1.3 | 1.4e-6 / 1.2e-4 (floor-limited) |
| strip 1.0119 | 0 | 48 | 1.41 | 0.999 | 0.1 | 4.9e-8 / 6.6e-5 (floor-limited) |

Fallback (starts and evaluations of the secant, from `logs/fb539_*.log`):

| zero | start | distance to the root | evaluations | root |
|---|---|---|---|---|
| real, 1.01265 | corrected moment of locR-BA | 5.98e-7 | 6 | z0 to 6.1e-16 |
| real | uncorrected moment (`start_raw`) | 1.06e-4 | 14 | z0 to 5.0e-16 |
| real | `start_other` | 6.0e-3 | 42, not converged within the bars | 7.7e-3 off |
| planted, scan miss (0, -2.5e-3) | p + eps, eps = the correction's error | 5.98e-7 | 6 | p to 0 |
| planted, scan miss (0, -2.5e-3) | `start_raw` | 1.06e-4 | 10 | p to 0 |
| planted, scan miss (0, +2.5e-3) | p + eps | 5.98e-7 | 6 | p to 0 |

The scan-and-secant attempt on the planted zero ends 1.52e-3 (miss -2.5e-3 i) and 3.66e-3 (+2.5e-3 i) from p, on the grid's edge with the bars failing, as #527's real
restart did (edge, 42 evaluations, no convergence). The wrapper `with_fallback` takes the track's own acceptance (status, bars, edge, NP-scan, NP-fit) as the trigger.

Descriptive, written after the boxes were read, none of it a check (`compact_polar_moment539_describe.py`, `logs/describe539_v2.log`): the remainder rho = obs - Delta_N is
c Delta(ln R_s) with c = 2.03 - 0.24i on the six boxes of 1.01265 (largest deviation 1%), and the vacuum Jacobian's asymptote gives 1.98 - 0.20i. The exact I~ gives the local
value -R_s f(R_s), which is why P-X predicts to 0.5% where the asymptote predicts to 3%.

## Limits and discrepancies

1. **The declared first acceptance failed.** Run 0 (P-B and P-N, declared before any real reading) fails R1, R2, R3c, R4 and ACC: P-N got the size and not the direction, so no
   cause was named by it. P-X was declared (README addendum 2) after run 0 was read.
2. **P-X's form was suggested by data read before it was declared.** The fitted c = 2.03 - 0.24i and the vacuum Jacobian's -(a1 + a2) = 1.98 - 0.20i were read first; the
   integral I~ then has no fitted parameter, and N1 and N2 were evaluated after the declaration (counts not seen), the development box 1.0119 never entered the form. The status is
   numerical evidence for a derivation whose assumptions are named in the README (start eigenvector normalization adds no non-holomorphic factor beyond lg; Phi(s, R_c) holomorphic with
   no zero or pole beyond z0). It is not a proof.
3. **Run 1 failed X0b** (2.36e-6 against 1e-9, strip 1.0125, |R_s| = 1553 against R_c = 60: a 48-point straight-path rule is not converged; 48 against 96 points differ by 2.75e-8). By addendum 2's
   acceptance P-X was then not named. Addendum 3 changed the integrator (dyadic panels, bar unchanged, every box and bar unchanged) and run 2 passes X0b at 3.5e-13. X1, X2 and
   the P-X numbers are identical to run 1's. Both runs are in the raw folder.
4. **The strips are floor-limited** (floors 3.3e-5 to 6.1e-5, as large as the biases): their corrected errors pass a bar that anything passes, so X4 is reported and not acceptance. The
   acceptance rests on the six boxes of 1.01265 (one star) and N1, N2 (the same star, count 0). P-X has not been tested on a count-1 box of another star.
5. **Labels and a probe.** Before the real boxes were all read, the code's R4 (which printed the acceptance rule) was aligned to the README: R4 = R3c on S2 and the strips, ACC = the
   acceptance; no bar changed. A probe `real` run over the recorded boxes (rc 1) preceded the official one, after fixing the R3a comparison of S2 (no #527 cache) and the winding recorded for P-N; no bar,
   box or mutation changed between them. The nine boxes common to run 0 and run 2 are identical in M, obs, dN and wind (`repro539.py`, difference 0), so the later change of `mom` to accept a complex q (for P-X) moved no plain number. `stride_off` makes ACC pass
   by inflating the floor above the bias (3.8e-4); a floor above the bias passes anything.
6. **Step 4's declaration changed after development runs, before any official run** (README addendum 4). The original text declared `fb_off` as the start from the plain moment and
   `start_other` as 2.5e-5 away, and a planted miss of -2.1e-4 + 5e-5i with the scan off. In development: the plain-moment start reaches the root in 14 evaluations, which meets the
   declared bar (<= 14), so it cannot be a mutation that fires; it became the comparison arm `start_raw` (F3 asks for fewer evaluations than it: 6 against 14 and 6 against 10), and `fb_off` became
   "no fallback". The original miss lies inside the scan's reach (about 1.2e-3 plus a 2e-4 half-grid). A first geometry (2.5e-3, 0) failed the acceptance and still recovered p from the scan's end (32
   evaluations), a weak control; the two geometries in the Im direction end 1.5e-3 and 3.7e-3 off and are used.
7. **What F1 and F2 do not show.** The real root is #527's polished root of the same D by the same secant, so F1 is independent of it in the start only. The planted fallback start p + eps
   uses the real correction's error eps = 5.98e-7: a planted analog, not a moment of the planted function (no contour of it is run). The moment correction itself rests on X1 and X2.
8. **The cost of the fallback end to end is not measured.** The corrected moment needs a contour of a box that holds the zero (11 to 23 min per box here, the box built round the known root) and
   its count; locating such a box after a failed scan needs counts by bisection, which was not run. The secant stage costs 6 evaluations.
9. The SVG was not viewed. `asym539` and the `planted539x` runs were run in the foreground and have no `done/` file; their logs hold the numbers.

## Recommended tasks

1. Wire the wrapper into the track (diff below) and test the end-to-end cost, including a bisection on counts to find a count-1 box after a scan failure.
2. Test P-X on a count-1 box of another star (1.0125, root known), where the strips' floor does not hide it.
3. Test the assumptions of P-X directly: evaluate one box with another R_c and NSC and check that the same correction removes the bias.
4. Use the corrected moment as a locator: a count-1 box of a few 1e-6 gives the zero to 6e-7 without a scan.

## Proposed change to the track (not applied, not run)

`compact_polar_restart517.py`'s stepping loop gives up when `reason = "nonconv"`. The wrapper replaces that step; `g_fb` is the corrected moment of a count-1 box around the
predicted position, produced by `compact_polar_moment539.py real --px --quad comp` on a winding run of that box.

```diff
-        rec, P = attempt(l, al, s_guess, plant, a.mutate, limit, False)
+        rec, P = attempt(l, al, s_guess, plant, a.mutate, limit, False)
+        if not scan_ok(rec) and g_fb_of is not None:          # the track's own acceptance of a scanned star
+            rec, P = attempt(l, al, g_fb_of(al, s_guess), plant, a.mutate, limit, False, scan=False)
+            rec["fallback"] = True
```

`scan_ok` is `compact_polar_moment539_fallback.scan_ok`; `g_fb_of` (a box search, its winding run and the P-X correction) does not exist yet (Recommended task 1).
