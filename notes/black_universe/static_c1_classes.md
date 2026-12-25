# #248's classes A0, A1R, A1L and G through the solver at c = −10, −3, −0.5, −0.1, −0.01 (#338)

Code [static_c1_classes.py](static_c1_classes.py), output of record [static_c1_classes_output.txt](static_c1_classes_output.txt), assembled from negative-mass-raw `I338-negative-mass-sprite1/runs`.
Builds on #301 ([static_c1_members.md](static_c1_members.md): T7, T8) and #310 ([static_c1_all.md](static_c1_all.md): the members, the chart `KChartRc`, the anchor ρ_h + 1), and on #248 ([horizon_sector.md](horizon_sector.md)) for the classes.
Status words as in AGENTS.md; every number from the solver is *numerical evidence*. No sentence says a result is new.

## 1. Design (written before any run of record; copy in `~/out338/DESIGN.md`)

**Question.** #301's T8 reads three things off the classes of #248 evolved through the Kruskal solver: Θ_gen(s) = −r_S c₁ on the slice, δr(S) = c₁ of the horizon fit, and δM_ADM of the cut extensions = κ r_S c₁.
It ran at c = −1, −1.5, −0.3 and Schwarzschild. #310 ran the exact static mode through the solver (T7) at the five members c = −10, −3, −0.5, −0.1, −0.01 with the anchor ρ_c = ρ_h + 1, not the classes.
This task runs A0, A1R, A1L and G at the five.

**Acceptance of the issue, unchanged.** For each member and class, relative to max(|c₁|, 1e-5) (the scale of #301):

| id | quantity | bar |
|---|---|---|
| `T8th[c class]` | max over s = −0.03 … 1.9 of \|Θ_gen(s) + r_S c₁\| / (r_S · scale) | 1e-6 |
| `T8S[c class]` | \|δr(S) − c₁\| / scale | 1e-6 |
| `T8M[c class]` | max over the cuts s = 1.0, 1.9, −0.03 of \|δM − κ r_S c₁\| / (κ r_S · scale) | 1e-6 |

c₁ is the horizon fit, the readings are Richardson of h = 0.00125, 0.000625 (the ladder 0.005, 0.0025, 0.00125, 0.000625 is run), amplitude 1e-3, corner (V₀, U₀) = (−0.05, −2), rectangle V ∈ [−0.05, 3], U ∈ [−2, 0.06].
These are the formulas of `static_c1_members.check_T8`, which is also run as it stands (id `T8[c]`, all classes in one line). `T8agree[c]` requires the two verdicts to be equal.
No bar is changed. A (member, class) that fails stays failed in the run of record; a diagnostic run (ladder 0.0025 … 0.0003125) may follow and is reported apart.

**What is imported, unchanged** (no file is edited): `static_c1_members` (members, classes, `class_summary`, `check_T7`, `check_T8`, `kruskal_readings`), `static_c1_all` (`Ellis2`, `KChartRc`, `anchor_of`, `set_chart`, `check_C0`, `check_T7`).
The driver adds: the node cache, the controls, the node-range chart check, the per-quantity ids, the mutations.

**Anchor and the classes.** The classes are data on the rays U = U₀ and V = V₀ of the Kruskal chart, whose normalization Π(ρ_c) = 1 is the anchor. With ρ_c = ρ_h + 1 instead of 1 the data are another datum of the same family (Π → λΠ rescales V, U).
The values of c₁ at the five are therefore not comparable with #301's at other anchors; the identity is a statement about each run. The controls use #301's chart (anchor ρ = 1) so that they reproduce its numbers.

**Stages, in order; a failing stage stops the run** (`check` exits 2 at the first failing stage; `--keep-going` is for the mutation runs).

1. **`control`: #301's members through the driver.** T8 at c = −1.5, −0.3 and Schwarzschild with #301's stock chart (anchor ρ = 1, `hs.kchart`), the members of `static_c1_members.member`.
   `K8[c]` compares with the values printed in `static_c1_members_output.txt` (c₁, κ r_S c₁, the three deviations, G included) and in the table of `static_c1_members.md` (c₂ of A0, A1R, A1L). Pass rules, written now:
   - c₁ and κ r_S c₁ of A0, A1R, A1L: to the printed 8 digits (|Δ| ≤ one half unit of the last printed digit, relative 4.2e-8 at worst).
   - c₂: to its printed 4 digits when |c₂| ≥ 1e-6; otherwise |c₂| ≤ 1e-9 (the Schwarzschild A1L value 1e-15 is a roundoff).
   - G: c₁ and κ r_S c₁ within 2% (they are a truncation seed of 1e-12 … 1e-14).
   - The three deviations: when the printed value is ≥ 1e-8 (truncation-level), to the printed 2 digits (±1 in the last); when it is below 1e-8 (roundoff-level, machine dependent: #310's review found 1.9e-10 against 1.2e-10 between two machines), ≤ max(10 × printed, 1e-9).
   - `T8[c]` itself passes (the bars of #301).
   A control that fires on these data stops the work until the cause is known.
2. **`chart`: every node the classes reach is inside the table, and the table is right there.** The nodes have Π = −V U ∈ [−0.18, 6] (V U ≤ 0.18 for U > 0; V = 3, U = −2 gives 6), and the slice reads s ≤ 1.9 (Π = s² ≤ 3.61); the tail beyond a cut is an ODE in ρ, not the chart.
   - `C0[c]`: #310's C0 as it stands (ρ(Π) against the mpmath quadrature of d ln Π/dρ = 2κ/A at Π = 1e-4 … 1e12, bar 1e-9, relative in ρ − ρ_h).
   - `CN[c]` (added here): (i) the table range [ρ_lo, ρ_hi] of the chart, from its parameters, contains ρ(Π) at Π = −0.18 and Π = 6, each with a margin of at least 0.5 in ρ; (ii) ρ(Π) of the chart against mpmath at Π = −0.18, −0.1, −0.01, 0.003, 0.01, 0.1, 0.5, 1, 2, 3.61, 6,
     bar 1e-9 relative in |ρ − ρ_h|. The reference extends C0's: ln|Π| = ln|δ/δ_c| + ∫_{ρ_c}^{ρ}(2κ/A − 1/(r − ρ_h)) dr is regular through ρ_h, so Π < 0 (inside the horizon) is read with the same integral (40 digits, Newton in ρ).
   #310's `chart_short` is not used: it does not fire where the data lie at Π ≤ 6. The mutation here is `chart_clip` (below).
3. **`plant`: the exact static mode as ray data** (#310's T7, amplitude 2e-3) through the same driver at each of the five. `T7[c]` is #310's check as it stands (error/scale at the finest step ≤ 5e-2 with the last two ratios 4.0 ± 0.3; c₁ of the fit, δr(S), Θ_gen, δM of the cuts
   against the exact value and against κ r_S c₁, all ≤ 1e-6; c₂ ≤ 1e-6 c₁). `P7[c]` compares with the values printed in `static_c1_all_output.txt` (T7 lines): the four error/scale values within 1% each (truncation-level, ratio 4.00); the five relative errors ≤ max(10 × printed, 1e-9).
   The exact reference (c₁, δM per unit δL) is mpmath at 120 digits (#301 `exact_ref`); the mode, the chart and the solver are the code under test.
4. **`classes`: the new members.** For each of the five, with the chart `KChartRc`, ρ_c = ρ_h + 1, and each class A0, A1R, A1L, G: the ids of the acceptance table, `T8[c]`, `T8agree[c]`, and `CF[c]` (below). Members c = −10 and −3 have ρ_h > 1 (the stock chart cannot be built there: #337, not part of this task).
   For G, |c₁| < 1e-5, so the bars are absolute: 1e-6 × 1e-5 = 1e-11 (times r_S in Θ and κ r_S in δM).

**Node cache.** The readings of a march use U at a few nodes only: the horizon column U[0, :, i_h], and for each s of the slice list and the three cuts the five nodes (j + k, i − k), k = −2 … 2, of the three components (the 4th-order derivative along the slice).
The driver stores these in `cache/` (`.npz`, a few tens of kB per (member, class, h)) and the readings are made from them (`SparseU`, same indexing as the array). `CF[c]` requires the readings made from the cache of A0 at h = 0.005 to equal bit for bit
those made from the full array of a fresh march. Mutations that act on the readings (all of #301's `th_*`, `dm_noT`, `jump_off`, `xform_*`, `rs_one`, `kappa_off`) are run from the cache of the unmutated march; mutations that act on the march
(`mode_*`, `chart_clip`, `anchor1`) are run live. The cache of the runs of record is in the raw folder, so every mutation run can be reproduced from it.

**Mutations (`--mutate=NAME`), each run once at all five members and the controls; the declared fired set is written after its effect is computed in a development run (Sec. 1a), before the runs of record.**

| name | acts on | predicted to fire (before any run) |
|---|---|---|
| `rs_one` (#301) | r_S := 1 in κ r_S c₁ | `T8M`, `T8[c]`, `T8agree` silent, `K8`, `T7`, `P7`; `T8M` silent at G (c₁ ≈ 1e-12: the miss is 1e-7 of the scale) |
| `kappa_off` (#301) | κ → 1.01 κ in κ r_S c₁ | the same as `rs_one`, with G silent too |
| `th_noF`, `th_nophi`, `th_asign` (#301) | Θ_gen without the δF or δφ term, wrong sign | `T8th`, `T7`, `P7`, `K8`, `T8[c]`; `T8M` if the cut readings share the term |
| `dm_noT`, `jump_off`, `xform_p`, `xform_q` (#301) | the cut extension | `T8M`, `T8[c]`, `T7`, `P7`, `K8` |
| `mode_khat`, `mode_dF0` (#301) | the exact mode's ray data | `T7`, `P7` only (not `T8`, `K8`) |
| `s_shift` | δr(S) read one node (V = h) off the bifurcation surface in the classes | `T8S`, `T8[c]`; not `T7` (c₂ = 0 for the exact mode), not `T8th`, `T8M` |
| `row_nors` | the driver's own Θ row without r_S | `T8th` where r_S ≠ 1, `T8agree`; not `T8[c]` |
| `chart_clip` | the table of the chart ends at ρ_c (Π = 1) | `C0`, `CN` at the five; the classes may or may not fire (computed) |
| `anchor1` | anchor ρ_c = 1 as in #301 where ρ_h < 1 (c = −0.5, −0.1, −0.01; not buildable at −3, −10) | what #310's d1 run saw for T7: fails at c = −0.1 and −0.01; the classes are computed |
| `cf_nudge` | one cached node of the CF comparison + 1e-9 | `CF` only |
| `ctl_ref` | the printed reference of `K8` c₁ × (1 + 1e-6) | `K8` only |
| `plant_ref` | the printed `P7` errors × 1.03 | `P7` only |

`cf_nudge`, `ctl_ref`, `plant_ref` and `row_nors` are the mutations of the driver's own checks (`CF`, `K8`, `P7`, `T8agree`/`T8th`). The comparison of the fired sets of the stored logs with the declared ones is `static_c1_classes.py mutations DIR PREFIX`.

**What the checks share** (recorded, AGENTS.md). `T8`, `T8th`, `T8S`, `T8M` read three quantities of one march against each other and against κ, r_S of the member (closed forms checked at 40 digits in #310, T1x): they test the identity κ r_S c₁ = δM_ADM and Θ_gen(0) = −r_S c₁,
not a value of c₁. The slice code, the solver and the chart are shared by all three readings; `C0`, `CN` share only A(ρ) with the chart, and `K8`, `P7` compare with numbers printed by earlier runs of the same code on other machines (#301 on a Mac, #310 on a Pi).
`T7` and `P7` have an independent reference (mpmath at 120 digits).

**Process.** Control, then chart, then plant, then classes, one process per member in `run_all.sh` (raw folder), at most 4 processes, `nice -n 10`, `OMP_NUM_THREADS=1`, `NUMBA_CACHE_DIR` outside the worktree.

### 1a. Declared fired sets and development notes (written after development run d1, before the runs of record)

Development run d1 (raw `dev/`): the unmutated run passes all 19 checks at each of the five members (95 s each) and the three controls (15, 15, 12 checks). Each mutation was then run once at the three controls and the five members, all stages, `--keep-going`.
The fired sets of those logs are the `DECLARED` dictionary of `static_c1_classes.py` (`static_c1_classes.py mutations` compares a set of logs with it; 19 of 19 equal for d1 itself, which is a check of the bookkeeping only).
The effects, by id family (counts of ids), against the predictions of the table above:

| mutation | fired in d1 | against the prediction |
|---|---|---|
| `rs_one` | `T8M` 21 (A0, A1R, A1L at the five and at c = −1.5, −0.3), `T8` 7, `K8` 2, `T7` 5, `P7` 5 | as predicted; G and Schwarzschild silent (c₁ ≈ 1e-12; r_S = 1) |
| `kappa_off` | `T8M` 24 (the same and Schwarzschild), `T8` 8, `K8` 3, `T7` 5, `P7` 5 | as predicted; G silent |
| `th_noF`, `th_asign` | `T8th` 31 (all classes, G included), `T8` 8, `K8` 3, `T7` 5, `P7` 5 | `T8M` silent: the cut readings do not use the Θ term |
| `th_nophi` | the same without Schwarzschild: `T8th` 28, `T8` 7, `K8` 2 | Schwarzschild has no scalar |
| `dm_noT` | `T8M` 25, `T8` 8, `K8` 3, `T7` 5, `P7` 5 | G silent at all six members (c₁ ≈ 1e-12) |
| `jump_off`, `xform_p`, `xform_q` | `T8M` 31, `T8` 8, `K8` 3, `T7` 5, `P7` 5 | as predicted |
| `mode_khat`, `mode_dF0` | `T7` 5, `P7` 5 | as predicted: not `T8`, `K8` |
| `s_shift` | `T8S` 30, `T8` 8, `K8` 3 | as predicted; silent only at Schwarzschild A1L (c₂ = 1e-15: nothing changes along the horizon); `T7` silent |
| `row_nors` | `T8th` 21, `T8agree` 7, `K8` 2 | as predicted; `T8` of #301 silent |
| `chart_clip` | `C0` 5, `CN` 5, `T7` 5, `P7` 5, `T8` 5, `T8th`, `T8S`, `T8M` 20 each | the prediction left the classes open: all fire (CN: margin −2.43 at c = −10) |
| `anchor1` | c = −0.01: `T7`, `P7`, `T8`, and `T8th`, `T8S`, `T8M` at all four classes; c = −0.1: `T7`, `P7`; c = −0.5: `P7` | `T7` as #310's d1 saw (error/scale 7.1e+2, c₁ fit 0.71 at c = −0.01); the classes fail only at c = −0.01 (6.5e-2 of 1e-6 for A0) and pass at c = −0.1 (largest 9.8e-7, G, of 1e-6) and c = −0.5 |
| `cf_nudge` | `CF` 5 | as predicted |
| `ctl_ref` | `K8` 3 | as predicted |
| `plant_ref` | `P7` 5 | as predicted |

**Development discrepancy (a control that fired, and its cause).** In the first run of `CN` the chart's ρ(Π) at Π = −0.18, −0.1, −0.01 (inside the horizon) differed from the mpmath reference by 1.2e-5, 9.9e-6, 9.2e-6 at c = −0.5, while the exterior nodes agreed to 1e-13.
The work stopped there. The cause is the reference: g = 2κ/A − 1/(r − ρ_h) is regular at ρ_h, but the quadrature across ρ_h evaluates it at nodes within 1e-50 of ρ_h, where the two terms cancel to garbage (errors of order 1 times weights of the same order). Checked by putting the chart's ρ into the reference's own Π(ρ): −0.17986 against −0.18.
The reference now uses the Taylor series of A about ρ_h for |r − ρ_h| < 1e-3 (S2/S1, 24 terms, 60 digits); the same chart then agrees to 2.7e-14 at Π = −0.18. The chart was not changed and the bar (1e-9) was not touched. C0 (exterior only) was not affected.

## 2. Answer

**A0, A1R, A1L and G satisfy the three readings of the issue at all five members, at the anchor ρ_h + 1.** Over the 20 (member, class) pairs, Θ_gen + r_S c₁, δr(S) − c₁ and κ r_S c₁ − δM of the cuts are at most 2.4e-8 of the bar's scale
(bar 1e-6), all three at G, c = −0.5; the worst of A0, A1R, A1L is 4.9e-9 (A1R, c = −0.5). The controls at #301's members reproduce its printed values, and the exact mode (plant) reproduces #310's errors, before any class ran.
All checks of the run of record pass (137 lines; 0 FAIL) and each of the 18 mutations fires the set declared before the runs (Sec. 5).

```
5 members (c = −10 … −0.01, anchor ρ_c = ρ_h + 1)  ×  4 classes (A0, A1R, A1L, G)      amplitude 1e-3, corner (−0.05, −2), h = 0.005 … 0.000625
├── control   T8 at c = −1.5, −0.3, Schwarzschild, #301's chart       equals #301's printed values            (K8)
├── chart     C0 (Π up to 1e12), CN (the nodes, Π ∈ [−0.18, 6])      ≤ 2.6e-10, ≤ 1.1e-10 of 1e-9
├── plant     T7, the exact mode at the five                          error/scale equal #310's to 3 digits    (P7)
└── classes   T8th, T8S, T8M                                          ≤ 2.4e-8 of 1e-6
```

| acceptance of the issue | result |
|---|---|
| Θ_gen + r_S c₁ ≤ 1e-6 of max(\|c₁\|, 1e-5) | `T8th`: 1.1e-9 (c = −10), 1.4e-8 (−3), 2.4e-8 (−0.5), 1.9e-9 (−0.1), 5.9e-10 (−0.01), the largest of the four classes, at G in each case. Without G: 5.3e-10, 1.7e-9, 4.9e-9, 1.3e-9, 4.4e-10 |
| δr(S) − c₁ ≤ 1e-6 of max(\|c₁\|, 1e-5) | `T8S`: 9.4e-10, 1.3e-8, 2.2e-8, 1.2e-9, 3.8e-10 (largest of the four classes) |
| κ r_S c₁ − δM of the cuts ≤ 1e-6 of max(\|c₁\|, 1e-5) | `T8M`: 1.1e-9, 1.4e-8, 2.4e-8, 1.9e-9, 3.9e-10 (largest of the four classes) |
| each check has a `--mutate=` with a computed effect | 18 mutations, fired sets equal the declared ones (Sec. 5); `T8th`: `th_noF`; `T8S`: `s_shift`; `T8M`: `kappa_off`; `T8agree`: `row_nors`; `K8`: `ctl_ref`; `P7`: `plant_ref`; `CF`: `cf_nudge`; `C0`, `CN`: `chart_clip` |

The three quantities of a class are readings of one march and share its truncation error; they differ by up to a factor 50 (A0, c = −10: δr(S) 1.3e-12, Θ_gen 6.7e-11), so they are not independent confirmations of each other.
The G rows are bars on an absolute 1e-11 (scale 1e-5): c₁ of G is a truncation seed of 1e-13 … 1e-15, the identity there says that a class with δr(S) = 0 gives Θ_gen = 0 and no mass.

## 3. The numbers

Classes at the five members, ρ_c = ρ_h + 1, amplitude 1e-3, Richardson of h = 0.00125, 0.000625 (the table is `static_c1_classes.py table static_c1_classes_output.txt`; the deviations are relative to max(|c₁|, 1e-5), bar 1e-6):

| c | class | c1 | kappa r_S c1 | Theta_gen + r_S c1 | dr(S) - c1 | dM cuts - kappa r_S c1 | c2 (fit) |
|---|---|---|---|---|---|---|---|
| -10 | A0 | 1.0315285e-03 | 5.1859292e-04 | 6.665e-11 | 1.331e-12 | 6.662e-11 | 6.3004e-04 |
| -10 | A1R | 4.8538228e-05 | 2.4402217e-05 | 5.317e-10 | 1.420e-10 | 5.349e-10 | 9.7076e-04 |
| -10 | A1L | 1.9415291e-03 | 9.7608868e-04 | 1.989e-12 | 1.523e-13 | 1.048e-12 | 2.6465e-05 |
| -10 | G | -9.4404383e-15 | -4.7461069e-15 | 1.099e-09 | 9.401e-10 | 1.096e-09 | -1.1085e-04 |
| -3 | A0 | 1.1985298e-03 | 6.3191478e-04 | 2.453e-11 | 3.589e-12 | 2.436e-11 | 3.8428e-03 |
| -3 | A1R | 4.4818116e-05 | 2.3629975e-05 | 1.663e-09 | 1.545e-09 | 1.663e-09 | 8.9636e-04 |
| -3 | A1L | 1.7927246e-03 | 9.4519899e-04 | 5.632e-11 | 4.762e-11 | 5.523e-11 | 1.2382e-03 |
| -3 | G | -1.3470744e-13 | -7.1023367e-14 | 1.381e-08 | 1.347e-08 | 1.380e-08 | -4.9719e-04 |
| -0.5 | A0 | 1.4415976e-03 | 1.0756170e-03 | 1.635e-09 | 1.544e-09 | 1.544e-09 | 8.5695e-03 |
| -0.5 | A1R | 5.5643055e-05 | 4.1516869e-05 | 4.885e-09 | 4.511e-09 | 4.655e-09 | 1.1129e-03 |
| -0.5 | A1L | 2.2257222e-03 | 1.6606748e-03 | 6.840e-10 | 6.764e-10 | 6.784e-10 | 9.4294e-03 |
| -0.5 | G | -2.1787796e-13 | -1.6256495e-13 | 2.446e-08 | 2.179e-08 | 2.446e-08 | -6.9368e-04 |
| -0.1 | A0 | 1.1226039e-03 | 1.0381950e-03 | 1.193e-10 | 1.063e-10 | 1.140e-10 | 2.4459e-03 |
| -0.1 | A1R | 5.2706039e-05 | 4.8743056e-05 | 1.298e-09 | 1.200e-09 | 1.297e-09 | 1.0541e-03 |
| -0.1 | A1L | 2.1082415e-03 | 1.9497222e-03 | 5.510e-11 | 4.365e-11 | 4.309e-11 | 3.4186e-03 |
| -0.1 | G | 1.9153698e-15 | 1.7713526e-15 | 1.908e-09 | 1.876e-10 | 1.909e-09 | -2.1770e-04 |
| -0.01 | A0 | 1.0309088e-03 | 1.0214818e-03 | 3.585e-11 | 5.210e-13 | 3.562e-11 | 6.1813e-04 |
| -0.01 | A1R | 5.0759500e-05 | 5.0295336e-05 | 4.438e-10 | 2.095e-11 | 3.902e-10 | 1.0152e-03 |
| -0.01 | A1L | 2.0303800e-03 | 2.0118134e-03 | 9.122e-12 | 2.563e-14 | 8.090e-13 | 9.1486e-04 |
| -0.01 | G | -3.8260142e-15 | -3.7910278e-15 | 5.870e-10 | 3.826e-10 | 3.940e-10 | -5.7170e-05 |

c₂ is a gauge number at R′(ρ_h) ≠ 0 (#261): it is the data's, reported, not checked.

**The chart (C0, CN).** At each member the table of `KChartRc` ends at ρ_hi = 134.7, 52.4, 45.1, 43.7, 103.6 and starts at ρ_lo = ρ_h − 16 (−11.8 … −23.0); the nodes of the classes (Π ∈ [−0.18, 6]) lie at ρ = 3.96 … 7.62 (c = −10), 0.66 … 3.50 (−3), −1.01 … 1.57 (−0.5),
−2.28 … 0.82 (−0.1), −7.20 … −2.58 (−0.01), with margins to the table ends of at least 15.5 below and 42.9 above. ρ(Π) of the chart against mpmath at the 11 node values of Π: ≤ 1.1e-10 (c = −10, Π = −0.18; bar 1e-9), ≤ 3.7e-11 at the other four (3.7e-11 at c = −0.1, Π = −0.1).
C0 (Π = 1e-4 … 1e12): 2.6e-10 (c = −10), 1.2e-12, 5.4e-13, 3.4e-12, 8.2e-12 (−3, −0.5, −0.1, −0.01). The 1.1e-10 and 2.6e-10 at c = −10 are the largest relative errors of the double ρ_h of the chart against the 60-digit root at the smallest ρ − ρ_h
(#310 saw 2.5e-10 at the same node); this was not isolated further.

**The plant.** The exact mode through the driver at the five: error/scale 1.75e-06 … 2.73e-08 (c = −10), 2.38e-04 … 3.73e-06 (−3), 2.78e-03 … 4.34e-05 (−0.5), 1.10e-04 … 1.71e-06 (−0.1), 1.36e-06 … 2.13e-08 (−0.01) at h = 0.005 … 0.000625, ratio 4.00,
equal to #310's printed values in all 20 numbers (1% rule). The five relative errors are ≤ 6.1e-9 (Θ_gen at c = −0.01), below #301's 1e-6. They differ from #310's printed ones at the roundoff level (for example Θ_gen 3.3e-11 against 1.4e-10 at c = −10; 6.1e-9 against 8.4e-9 at c = −0.01), as #310's review found between machines.

**The controls.** c₁, κ r_S c₁ and c₂ of A0, A1R, A1L at c = −1.5, −0.3 and Schwarzschild equal #301's printed 8 (c₁, κ r_S c₁) and 4 (c₂) digits; G's c₁ within 2% (the c = −1.5 value is −7.8337e-14 against −7.8594e-14 printed: a roundoff-level seed).
The deviations at c = −0.3 (truncation-level, 1e-7) equal the printed ones to their 2 digits; at c = −1.5 and on Schwarzschild they are roundoff-level and differ from the printed ones by up to a factor 1.4 (Θ 1.0e-10 against 8.1e-11 for A0, 4.4e-11 against 3.6e-11 for A1L at c = −1.5), all below 1e-9.

## 4. Discrepancies, and what the classes do not show

- **The classes are not #301's data at another c.** Π(ρ_c) = 1 fixes the Kruskal normalization; ρ_c = ρ_h + 1 against 1 rescales V and U, so the classes at the two anchors are different data of one family. T8 at the new anchor at c = −1.5 and −0.3 was not run. `anchor1` (Sec. 1a) is not that comparison either: it fails at c = −0.01 and passes at −0.1 and −0.5 for the classes.
- **#310's anchor failure is not a failure of the classes at c = −0.1.** With the anchor at ρ = 1, T7 (exact mode) fails at c = −0.1 and −0.01 (error/scale at the finest step 7.5e-2 of 5e-2 and c₁ fit 8.6e-6 at −0.1; 7.1e+2 and 0.71 at −0.01: the numbers #310's d1 run reported), but the classes pass at c = −0.1 (largest 9.8e-7 of 1e-6, G) and fail at −0.01 (6.5e-2 for A0). The classes at −0.1 are at 98% of the bar there, so this is not a margin.
- **Roundoff-level values differ between machines** (control deviations, plant relative errors; Sec. 3); truncation-level values agree to the printed digits. The rules for this were written in Sec. 1 before the runs.
- **Development.** The first `CN` fired at Π < 0 and the cause was the reference, not the chart (Sec. 1a).
- Not shown: members other than the five; classes L and R of #248 (G is their sum); a finer h (not needed: no failure); T3 and T4 at the five were #310's and are not rerun; the evolved identity is a check of three readings against each other for each datum, not against a value of c₁ known otherwise.
  The exact mode, whose c₁ is known to 120 digits, is the plant: it is recovered to 6.1e-9.

## 5. Checks and mutations

All 137 checks of the run of record pass (`check` of the control members 69, 68 and 31 s; chart and plant 20–25 s; classes 69–82 s; every `.err` empty; every return code 0): 42 in the control stage (T8 of #301 and `K8`, `T8th`, `T8S`, `T8M`, `T8agree` at three members), 10 of the chart (`C0`, `CN`), 10 of the plant (`T7`, `P7`),
75 of the classes (per member `CF`, `T8`, `T8agree` and 12 ids `T8th`, `T8S`, `T8M` of the four classes).

Eighteen mutations, each run once at the three controls and the five members with the declared fired set written in Sec. 1a before the runs of record (the effects computed in development run d1). In the runs of record the fired sets equal the declared ones (19 of 19, the unmutated run included; `mutations` in the output).
Each mutation's runs exit 1 where it fires (95 of the 108 runs of the 18 mutations; the 13 that exit 0 are the members it does not touch: `mode_*` and `chart_clip`, `cf_nudge` and `plant_ref` at the controls, `ctl_ref` at the five, `anchor1` at c = −10, −3 where it is not buildable and the controls). Fired ids:

| mutation | check it is the mutation of | fired ids | declared = fired |
|---|---|---|---|
| `th_noF`, `th_asign` | `T8th` (Θ_gen) | 52 | yes |
| `th_nophi` | `T8th` | 47 | yes |
| `s_shift` | `T8S` (δr(S)) | 41 | yes |
| `kappa_off` | `T8M` (δM of the cuts) | 45 | yes |
| `rs_one` | `T8M` | 40 | yes |
| `dm_noT` | `T8M` | 46 | yes |
| `jump_off`, `xform_p`, `xform_q` | `T8M` | 52 | yes |
| `row_nors` | `T8agree` (and `T8th`) | 30 | yes |
| `ctl_ref` | `K8` | 3 | yes |
| `plant_ref` | `P7` | 5 | yes |
| `mode_khat`, `mode_dF0` | `T7` | 10 | yes |
| `cf_nudge` | `CF` | 5 | yes |
| `chart_clip` | `C0`, `CN` | 85 | yes |
| `anchor1` | `T7` at c = −0.1, −0.01; `T8` at −0.01 | 18 | yes |

Blind spots kept: `T8M` is silent at G under `rs_one`, `kappa_off`, `dm_noT` (c₁ ≈ 1e-13 … 1e-15: the mutated term is below the absolute bar 1e-11); `th_*` do not fire `T8M` (the cut readings do not use Θ_gen), `s_shift` does not fire at Schwarzschild A1L and not `T7` (c₂ = 0 for the exact mode);
`mode_*` do not fire `T8`. `chart_short` of #310 was not run: it does not fire here (Π ≤ 6). `anchor1` is not run at c = −10, −3 (ρ_h > 1: the stock anchor ρ = 1 is inside the horizon, and the chart cannot be built).

## 6. Reproduce

From `notes/black_universe/`, `~/venv/bin/python` (3.14.4), `nice -n 10`, `OMP_NUM_THREADS=1`, `NUMBA_CACHE_DIR` outside the worktree:

```
static_c1_classes.py check [--stage=control,chart,plant,classes] [--members=-10,..] [--cmembers=-1.5,-0.3,schw] [--cache=DIR] [--keep-going] [--mutate=NAME]    # exit 0, 1 (a check failed), 2 (stopped after a failing stage)
static_c1_classes.py mutations DIR PREFIX      # fired sets of DIR/PREFIX<name>.log against the declared ones
static_c1_classes.py table FILE                # the rows of Sec. 3
```

`static_c1_classes_output.txt` is the logs of `check` of the runs of record (control, chart, plant, classes), then `mutations`. The runs, their return codes and the node cache are in negative-mass-raw `I338-negative-mass-sprite1` (`run_record.sh`, `runs/`, `cache/`, `dev/`).
Wall time of the check on this machine (one process per member, 4 at a time): control 69 s, chart and plant 20 s, classes 70–82 s per member.

## Coordinator's review (#338)

Read: the design (raw `DESIGN_v1.md`, file time 19:47:19 UTC on the sprite), the declared fire sets (`DESIGN_v2.md`,
20:10:46), the results and the diff. The runs of record started at 20:10:53 and finished at 20:28:26 (raw `runs/started`,
`runs/finished`). The archived diff holds only the three new files the task names.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread per process, `nice -n 10`, a fresh cache), into raw
`I338-negative-mass-sprite1/mac_review` (`run_review.sh` there), 77 s: `check --stage=classes` at the five members, no FAIL
line at any, with the same checks and verdicts as the record. The deviations printed at c = −0.5 agree to two digits; G's
c₁, a truncation seed, is −2.1795e-13 against −2.1788e-13. `--mutate=s_shift` at c = −0.5 fires T8[−0.5] and T8S[−0.5] at
the four classes, which are the entries of its declared set at that member and stage. The other stages and mutations were
not rerun.

Remarks, from the note and the report:
- G carries no signal (|c₁| ≤ 1e-13), so its rows test only that nothing appears; they hold the largest deviations (2.4e-8).
- The three readings share one march and are not independent of each other. The independent reference is the plant (the exact
  mode, mpmath at 120 digits).
- At ρ_c = ρ_h + 1 the classes are not #301's data at another c, since the anchor rescales V and U. T8 at #301's members with
  the new anchor was not run.
- A control (CN) fired in development, inside the horizon at c = −0.5. Sec. 1a traces it to the mpmath reference's
  cancellation within 1e-50 of ρ_h; the reference was changed, not the chart or the bar. The coordinator did not rerun it.

Status: *numerical evidence*. The issue's acceptance is met at all 20 (member, class) pairs.
