# #401's formation split scanned toward the onset, and the onset's h dependence (#478)

Family G, D = 4, B = 0.1; #401's chain on the stored runs of #267, #387 and #400 (h = 0.01, 0.005). Stored runs only; nothing is evolved.
Status words as in AGENTS.md: every number is *numerical evidence*. Code `settled_mass_first_law_split.py` (commit 8d5c61a, on `settled_mass_first_law.py` unchanged), post hoc readings `settled_mass_first_law_split_onset.py`,
outputs of record `settled_mass_first_law_split_output.txt` and `settled_mass_first_law_split_onset_output.txt`, figure `settled_mass_first_law_split.svg`, raw `negative-mass-raw/I478-mac` (README with the criteria, committed before the records).

## Answer

- **The split at a horizon label F_ref = e^{-f} is h-stable from F_ref = 1.01 up.** M_ref and I_late of a member differ between h = 0.01 and 0.005 by at most 7.4e-5 and 5.2e-5 at F_ref = 1.01 (5.5e-5, 3.7e-5 at 2; 4.8e-5, 8.2e-6 at 10),
  against 4.4e-4 and 4.3e-4 at the first trapped cell (bar 3e-4). All nine labels pass; the scan did not reach a label where the split fails, so the smallest label where it can agree is not found (1.01 is the smallest scanned,
  F at the first stored column is 0.95 .. 0.99). A planted flux is recovered to 2.1e-6 (M_ref) and 2.6e-6 (I_late) at every label and h (bar 1e-5).
- **What carries the fall of M_end / r_th depends on the label, smoothly.** The formation share of the fall of ln (M_end / r_th) (t_dep = 30 .. 54, slope -5.9e-5 per unit t_dep) rises with the label; the flux share is its complement.
  Both h give the same numbers to 0.01 (VERDH passes at every label):

  | F_ref | 1.01 | 1.05 | 1.1 | 1.2 | 1.5 | 2 | 3 | 5 | 10 | first trapped cell |
  |---|---|---|---|---|---|---|---|---|---|---|
  | formation share, h = 0.005 | -0.40 | -0.38 | -0.35 | -0.28 | -0.13 | +0.04 | +0.25 | +0.46 | +0.69 | -0.21 [-0.38, -0.04] |
  | flux share, h = 0.005 | +1.41 | +1.38 | +1.35 | +1.29 | +1.13 | +0.96 | +0.76 | +0.54 | +0.32 | +1.21 [+1.04, +1.38] |
  | verdict | flux | flux | flux | flux | flux | flux | flux | both | formation | flux |

  (5 - 95 % bootstrap intervals are in the output; they are within +-0.15 at every label, against formation -0.14 [-0.62, +0.30] at the first trapped cell, h = 0.01.) The flux carries the fall for labels up to 3; formation carries it for labels from about 5 on.
  The statement "the flux carries the fall" is therefore a statement about a label at or below F = 3, not about the stall.
- **The falling dM_end / dr_th is formation at every label, down to F_ref = 1.01.** Formation share +2.69 [+2.56, +2.79] at 1.01 (h = 0.005), +2.29 at 2, +1.36 at 10; the later flux opposes it (-1.68 at 1.01, -1.28 at 2, -0.36 at 10);
  h = 0.01 agrees (+2.70 [+2.58, +3.21] at 1.01) and the verdict is the same at both h at every label. #401's "undetermined" at the first trapped cell (formation share -0.55 [-23, +14] and -3.05 [-6.1, +3.9]) is the quantization of M_start
  (the interval is the quantized M_start's, not a different physics): the label F_ref = 1.01 already gives formation.
- **The onset shift between h is not the difference of r_- between h.** The level model (both h start at one level of r_- on the horizon, so the shift is Delta / s, Delta the difference of r_- between h at the later start, s the crossing slope) **fails**:
  ONSET, 1 of the 5 pairs with |S| >= 0.05 within 20 % (worst 0.84); 13 of the 27 pairs are within one column of the coarser h. The three the issue names: #400 t_dep = 46: S = +0.0025, S_LV = -0.0022 (miss 0.0047, inside one column);
  #400 t_dep = 50: S = +0.0575, S_LV = +0.0093 (84 % miss); #387 t_dep = 32: S = +0.0325, S_LV = -0.0151 (146 % miss). r_+ near the onset cannot be read (it is 0 on the stored horizon and the grid is not stored); r_- on the horizon is the stored field that crosses zero there.
- **What the stored series do show** (post hoc, `..._onset_output.txt`; none of it declared before the records):
  - r_- on the horizon converges at second order: Delta(0.01 - 0.005) has a median of 2.2e-5 over 48 readings; for 15 readings of 8 members (#267 e = 3 .. 8, #400 t_dep = 36, 38) Delta(0.02 - 0.01) / Delta(0.01 - 0.005) = 3.95 .. 4.25.
    The slope along the horizon is s = 0.034 .. 0.040 per unit x+, so S = 0.03 would need Delta = 1.1e-3, thirty times the median |Delta| at the later start (3.7e-5, 27 pairs).
  - Eight of the 27 pairs have a horizon displaced in x+ between the h (|S_LV| >= 0.01: #267 e = 12 +0.074, #387 link +0.044, #387 t_dep = 28, 30, 32, 38 -0.011 .. -0.015, #400 t_dep = 52, 56 +0.015, +0.021). The displacement is the same at every label:
    S_LV (from r_-) equals the shift of x_ref(F) at F_ref = 1.01 and 10 to 4.4e-4 and 5.0e-4 over all 27 pairs, so M as a function of F agrees (HXF) while the curve is translated in x+.
  - The rest of S is the first stored column sitting at a different point of the same curve: |S - S_LV| >= 0.02 in 11 of the 27 pairs, and of the 12 pairs with |S| >= 0.02 the displacement carries at least half of S in two. The start level of r_- at the first column
    is -0.0228 +- 0.0006 (h = 0.01) and -0.0222 +- 0.0003 (h = 0.005), differing between the h by 5.6e-4 (median) and 1.8e-3 (max): 1e-3 is 0.027 in x+, three columns of 0.01. A slow crossing does turn a small difference into several columns,
    but the difference is in the level at which the cell test is first met, not in r_- on the horizon.
  - The first trapped cell needs r_+ and r_- below -1e-2 in a cell of the first row that has one (`settled_mass.chain`, `tol`); the horizon value at the first column is 2.2 times that, so the cell values near the onset set where the series starts, and they are not stored.
    The shift between the h does not scale as h from the three h (x+_0(0.02) - x+_0(0.01) over S ranges from -4.2 to 2.4 on the nine members with |S| >= 0.02 and a h = 0.02 run): grid quantization of the first row, not a smooth O(h) offset. Not diagnosed further.

## Acceptance (79 checks, 77 pass, 2 fail; exit 1)

| id | what | bar | value at the records |
|---|---|---|---|
| PX1, PX2 | planted narrow pulse at x_true(F_ref): M_ref, I_late against the exact solution, every label and h = 0.02, 0.01, 0.005 | 1e-5 | 2.1e-6, 2.6e-6 |
| PX3, PX4, PX5 | x_ref against the spline root; the same point at the three h; labels below the first stored F flagged undefined | 5e-5, 5e-4, exact | 2.4e-6, 1.9e-4, pass |
| PX6 .. PX9 | planted shares (four families) and verdicts at every label, the fall of dM/dr_th | 2e-3 / 5e-4 / 1.5e-4 by h, 1e-4 | 1.6e-3, 4.3e-4, 1.0e-4; 2.2e-5; pass |
| PP1 .. PP6 | planted horizon fields: S_LV recovers the planted shift (3.3e-4), the 20 % gate fires on a planted level difference | 1e-3, band 0.01 | pass |
| REPR | M_start, I_flux, plateau and the F = 2 split equal #401's output of record | 1e-12 | pass |
| HXF[F] | M_ref, I_late of a member at the two h (gating for F >= 2) | 3e-4 | 7.4e-5 (1.01) .. 4.8e-5 (10), pass at all nine |
| CLOSF | |plateau - M_ref - I_late| | 1.5e-4 | pass at every label and h |
| CLSH | the closure's share of the slopes | 0.2 | **fails at h = 0.01, F = 3: 0.325 (fall of dM/dr_th)**; 0.168 at F = 10, 0.104 at 5, <= 0.05 otherwise; h = 0.005 <= 0.046 |
| VERDH | the two h give no opposite determined verdicts, shares within 0.1 | 0.1 | pass at every label |
| **ONSET** | level model on r_-: S_LV within 20 % of S for every pair with |S| >= 0.05 | 20 % | **fails: 1 of 5 within 20 %, worst 0.84** |
| LVID | S_LV equals the root-finding shift | 0.02 S + 1e-4 | 1.9e-4 |

The closure share is the closure's change of slope against the fall of dM/dr_th (a difference of 0.0057): the closure is second order in h (0.325 at h = 0.01, 0.001 at 0.005 at F = 3) and the quantity is small, so the failure is a weak denominator,
and the closure itself is below 1.5e-4 everywhere (CLOSF). It is a failed check, reported, not changed.
ONSET fails by a large margin, not by quantization: the planted pairs of the same size miss by at most 12 % (PP6) and a planted level difference of 2e-3 is flagged (miss 0.42).

## Discrepancies and caveats (reported, nothing fixed quietly)

- The issue asks for r_+(x+) near the onset. r_+ is 0 on the stored horizon and the grid is not stored, so r_- on the horizon is read instead; the declared model could not have been run on r_+.
- The README's development numbers for PX6 (9.7e-4, 2.5e-4, 6.2e-5) were from the first form of the planted family D; with the final D the development values are 1.6e-3, 4.3e-4, 1.0e-4, which the bars (2e-3, 5e-4, 1.5e-4) cover; the records read 1.6e-3, 4.3e-4, 1.0e-4.
- ONSET was gated on |S| >= 0.05 (a 20 % test is below the grid's resolution for smaller shifts); the issue's literal 20 % on the named three is in the answer above, and all three miss it.
- The distance of the first column from the marginal point (a cubic through six columns of r_-, extrapolated) printed in the post hoc output is not trustworthy (it reads 1.0 where a linear extrapolation gives 0.6) and is not used.
- The pairs are #267 e = 7 .. 12, #387 (grid and link) and #400: 27, as in HX; #401's "15 of 31" counted #267 e = 3 .. 6 as well. Here 12 of the 27 have |S| >= 0.02.

## Proposed text (not applied)

`settled_mass_first_law.md`, in place of "Why the onset column depends on h this strongly is not diagnosed (a slow zero crossing of r_+ there is a candidate, untested)":
> The onset shift between h is not the difference of r_- on the horizon between the h (*numerical evidence*, `settled_mass_first_law_split.md`): r_- converges at second order and its difference is thirty times too small to move the first column by three columns.
> Eight of 27 pairs have the horizon translated in x+ between the h (up to 0.074), the same at every F; in the rest the first trapped cell sits at a different point of the same curve, a threshold effect of the cell test (r_+, r_- < -1e-2) whose cell values are not stored.

`settled_mass_first_law.md`, after the F = 2 sentence in the HX paragraph:
> The split at a horizon label F_ref >= 1.01 agrees between the h to 7.4e-5 (M_ref) and 5.2e-5 (I_late) (#478): the onset's quantization is not in it.

`settled_mass_member.md`, replacing the "Update from #401" sentence "Over t_dep = 30 .. 54 the falling M / r_th (...) is carried by that flux (share 0.96 ... at F = 2; 1.1 to 1.2 at the first trapped cell)":
> Update from #478 (`settled_mass_first_law_split.md`; *numerical evidence*): which part carries the fall of M / r_th depends on where formation is declared. With the label F_ref = e^{-f} on the horizon the flux share is +1.41 at 1.01, +0.96 at 2, +0.76 at 3, +0.54 at 5
> and +0.32 at 10 (formation -0.40, +0.04, +0.25, +0.46, +0.69), the same at both h; the flux carries the fall for labels up to 3 and formation from about 5 on. The fall of dM / dr_th is formation at every label from 1.01 to 10 (share +2.7 to +1.4, the later flux opposing),
> so the "undetermined" at the first trapped cell was the quantization of M_start.

Paper V and `critical_ghost.md` §1.3 carry the F = 2 shares (0.96): they stay true at that label and should name it.

## Recommended tasks

1. **Re-state M_start at a label that does not depend on h.** What: M_ref(F_ref = 1.01) against r_th over t_dep = 22 .. 56 (u_ref and its slope, M_ref - r_th / 2), both h, from `split_members.json`. Why: #401's M_start = r_th / 2 - 0.0052 (u = 0.4950) is read at the first trapped cell, which moves by 3 to 9 columns between h; Paper V quotes it. Acceptance (can fail): the two h agree on u_ref to 3e-4 per member and the slope of ln u_ref in t_dep agrees to 20 %. Depends on: this note. Stored runs only.
2. **Why the first trapped cell starts where it does.** What: re-evolve #400 t_dep = 50 and #387 t_dep = 32 at h = 0.01 and 0.005, keep the level-0 grid near the onset and read r_+, r_- of the first trapped row; also move `tol` (1e-2) to 5e-3 and 2e-2. Why: the stored runs cannot test the cell test (the grid is not stored); the shift between h is the level at which it is met. Acceptance: the shift between h of the first trapped column is predicted from the cell values to 20 % and scales with `tol` as predicted, or the failure is reported. Depends on: none. New evolution (about 1 h per member at h = 0.005 on the Mac).
3. **The translation of the horizon in x+ between h.** What: for the eight displaced pairs (#267 e = 12, #387 link, #387 t_dep = 28, 30, 32, 38, #400 t_dep = 52, 56), compare the restart corner, `xp0` and the departure time at the two h. Why: M(F) agrees but x+(F) is shifted by up to 0.074, so x+ at the horizon is not an h-stable label of the series. Acceptance: the shift of x_ref(F) between h equals the difference of the corners or the departure times to 1e-3, or the cause is reported. Depends on: none. Stored runs only.
4. **Apply the proposed text** after review (coordinator).

## Reproduce

From `notes/wormhole_evolution`, `~/Source/negative-mass/.venv/bin/python`, `NUMBA_NUM_THREADS=1`, with `<raw>` = `~/Source/negative-mass-raw/I478-mac` (the states files are #401's, copied to `<raw>/inputs`):

    python settled_mass_first_law_split.py analyze --states=<raw>/inputs/states_records.json --hs=0.01,0.005 --out=DIR --rich=<raw>/inputs/states_h0.02.json,<raw>/inputs/states_records.json    # exit 1: CLSH[0.01,3], ONSET
    python settled_mass_first_law_split.py planted [--mutate=NAME]                                                                                                                                # the planted block alone
    python settled_mass_first_law_split_onset.py --states=<raw>/inputs/states_records.json --dev-states=<raw>/inputs/states_h0.02.json --split-members=DIR/split_members.json                      # post hoc readings
    python plot_settled_mass_first_law_split.py DIR/split_scan.json settled_mass_first_law_split.svg                                                                                              # in <raw>, with data_graphs.py

Mutations: `ref_off flux_sign flux_scale share_swap pair_off label_shift late_tail undef_clamp hxf_scale slope_x2 delta_sign onset_second level_swap` (`<raw>/scripts/verify_muts.py`, declared sets in `<raw>/README.md`).
