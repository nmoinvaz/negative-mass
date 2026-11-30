# G's ET edge at h = 0.0025: its detachment at B = 0.155 to 0.158 (#411) and its h dependence at B = 0.175, 0.2 (#397)

Script: `settled_mass_prompt_edge0025.py` (imports #395's `settled_mass_prompt_edge.py` and #410's
`settled_mass_prompt_edge_grid.py` unchanged). Output: `settled_mass_prompt_edge0025_output.txt`. Raw:
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I397-dh610/` (README with the declared checks, bars, mutations
and their effects, the run history, the records, every step's log; `edge_vs_B_h.svg`, `e_vs_h.svg`). Status word throughout:
*numerical evidence*, family G at D = 4 on the square [0, 30]² (X = 28 for #286's T), h = 0.0025, `rcut` = 0.05. Every number
below is in the output file.

**Answer.** At h = 0.0025 the ET edge leaves p*ₕ between B = 0.156 and 0.157, the interval of #286's stall end at that h. It is
within 1.0e-9 of p*ₕ at B = 0.155 and 0.156, where the gains at p*ₕ read stall (4.47, 5.62 and 4.50, 5.65), and 1.09e-4 and
1.29e-4 below it at B = 0.157 and 0.158, where they read prompt (0.00, 0.25 and 0.01, 0.22). The gain class and the edge agree
in all four cells. At B = 0.175 and 0.2 an ET edge lies 5.51e-3 and 9.57e-3 below p*ₕ, and the h difference shrinks at each
refinement: |e(0.0025) − e(0.005)| is 1.50e-4 (2.60e-4 from the coarser pair) and 4.06e-5 (1.14e-4); the observed orders, from
two differences, are 0.79 and 1.49.

## Method

#395's ladder, bracket and bisection (`edge`) and #286's lifetime gains (`gain --center=ps`), run unchanged. Three things differ.

- **p*ₕ at h = 0.0025** is #286's stall scan (`I286-win`, hi − lo = 5.8e-13, not rebisected) at B = 0.155 to 0.158, and a scan of
  #286's own code (`settled_mass_b_stall_jobs.py`) at B = 0.175 and 0.2 (hi − lo = 5.82e-13, no stop, 6 to 7 min each). The
  script's `ps_rows` reads these. The same code reproduces #266's stored (B = 0.175, h = 0.02) row bit for bit (CTRL).
- **The bisection tolerance is 5e-11 in A**, not #395's 1e-10. From the reference pair (2e-8 apart) eight halvings end at
  7.81e-11, which is 2.01e-9 of p*ₕ = 0.0388 and above the RUNS bar of 2e-9 (the failure #410 reported). Declared and
  approved before any record.
- **A memory guard** that waits (MemAvailable ≥ 25 GB before a point starts). It could not see the ramp of a point's RSS; see
  the incident below.

A cell is detached when e < −2w (e = edge/p*ₕ − 1, w = bracket width / p*ₕ). DET is the 0.001 interval of B where the edge first
leaves p*ₕ with every larger tested B also detached (#410's `first_detached`), against #286's stall end (0.156, 0.157). CLS is
stall (both gains ≥ 2, #286's bands) with the edge at p*ₕ, prompt with it detached, no mixed cell. E3 is the strict inequality
|e(0.0025) − e(0.005)| < |e(0.005) − e(0.01)| with the last two from #382's bisections.

## Results

| B | p*ₕ | e | w | gains at p*ₕ (−, +) | class | edge |
|---|---|---|---|---|---|---|
| 0.155 | 0.038251503492 | +5.106e-10 | 1.02e-9 | 4.4742, 5.6215 | stall | at p*ₕ |
| 0.156 | 0.038800125208 | −5.034e-10 | 1.01e-9 | 4.4954, 5.6462 | stall | at p*ₕ |
| 0.157 | 0.039357719055 | −1.0929e-4 | 7.6e-10 | 0.0000, 0.2546 | prompt | detached |
| 0.158 | 0.039916544790 | −1.2914e-4 | 7.6e-10 | 0.0124, 0.2157 | prompt | detached |
| 0.175 | 0.050397384421 (new scan) | −5.5100e-3 | 9.5e-10 | 0.0000, 0.0035 (scan) | prompt | detached |
| 0.2 | 0.068269045065 (new scan) | −9.5720e-3 | 7.2e-10 | 0.0000, 0.0035 (scan) | prompt | detached |

- **DET passes.** e < −2w at B = 0.157 and 0.158 only: the edge leaves p*ₕ between 0.156 and 0.157, offset 0.000 from #286's
  stall end. At h = 0.005 the interval is the same (#410), and at h = 0.01 it is (0.160, 0.161), so the finest two h agree and
  the bracket is not monotone in h, as for #286's stall end.
- **CLS passes** in all four cells. At p*ₕ the T of `gain --center=ps` equal #286's laptop values bit for bit (GR1).
- **E3 passes** at both B. The e at three h (h = 0.0025, 0.005, 0.01):

  | B | e(0.0025) | e(0.005) | e(0.01) | \|Δ fine\| | \|Δ coarse\| | observed order |
  |---|---|---|---|---|---|---|
  | 0.175 | −5.50999e-3 | −5.35972e-3 | −5.10004e-3 | 1.503e-4 | 2.597e-4 | 0.789 |
  | 0.2 | −9.57203e-3 | −9.53144e-3 | −9.41732e-3 | 4.059e-5 | 1.141e-4 | 1.491 |

  e decreases at each refinement at both B. The order is log2 of the ratio of two differences and holds only for a power law
  in h; two differences do not test one. No limit h → 0 is taken.
- **Detached e at the block-1 cells against h** (reading, no bar): B = 0.157: −1.344e-4 (h = 0.005, #410), −1.093e-4 (0.0025);
  B = 0.158: −5.685e-4, −1.291e-4. The change from h = 0.005 to 0.0025 is 2.5e-5 at B = 0.157 and 4.4e-4 at B = 0.158.

## Checks

| check | result |
|---|---|
| analysis of record: 78 checks, 18 on planted inputs and 60 on the records (4 supplementary) | exit 0, every gate passes |
| RUNS | 6 of 6 edges ok, w 7.2e-10 to 1.02e-9 (bar 2e-9); 2 of 2 new scans rc 0, hi − lo 5.82e-13, no stop |
| PL: #395's planted edges at, det, nonmono at h = 0.02 | PE1 to PE3 pass (and DET1, DET2, GN1 to GN3, SG1, and the new PD1, PD2, PC1, PO1 to PO3, PR1, PR2) |
| CTRL, PS2, EP0, E1, EB1, EM1 | pass in every cell |
| GR1 (T at p*ₕ ∓ 1e-6, 1e-8 against #286's) | 4 of 4 bit for bit |
| PIL1 (the pilot point and the lane's record of the same A) | agree |
| mutations on the real records | each fires: `shift_e` DET, PD1; `det_one_h` and `det_noD` DET1, DET2; `e3_swap` E3 at both B; `runs_bar`, `cls_swap`, `gr1_T`, `ctrl_T`, `ps_next` fire theirs |

Every check has a `--mutate=` whose effect was computed in development at h = 0.02 before any record (raw README, "Mutation
effects") and again on the real records (output file). Blind cells are stated there: `gr1_T`, `ctrl_T` and `ps_next` have no
planted counterpart, and `em_off` is blind on real data by construction (PE3 carries it).

**Incident.** At 01:53:56 the kernel's OOM killer killed one lane's point (B = 0.156): two points at 22.5 GB each beside
choptuik-large-d's 16.9 GB exceeded the 62 GB, and the guard checks MemAvailable only at a point's start while a point's RSS
ramps over ~50 s. The step is marked killed in the raw run history and kept out of every series; the 19 points it had stored are
complete records, and the point in flight was rerun in full (`bise_008`, A = 0.03880012512980162). From then on one lane ran
at a time (76.8 s median per point beside the neighbor's load; 56.9 s alone in the pilot).

## What this does not show

- B = 0.159 and 0.16 are not run at h = 0.0025. The detachment is bracketed on the grid B = 0.155, 0.156, 0.157, 0.158.
- The coincidence of the edge's detachment with #286's stall end is again a bracket on one grid of B at each h, not a
  mechanism. The edge is a label boundary of #382's reader and p*ₕ the flip of a trapped test.
- E3 compares two h differences. The e at h = 0.02 from development records (not records of record) at B = 0.175 and 0.2
  (−3.62e-3, −9.09e-3) gives observed orders of 2.51 and 1.50 for the three coarser h, against 0.79 and 1.49 here, so the
  series is not a single power law at B = 0.175.
- The edge at the 1e-14 level is machine dependent (#481), far below w here (7e-10 to 1e-9).

*Update from #498* ([`settled_mass_prompt_edge_h5.md`](settled_mass_prompt_edge_h5.md)): at h = 0.02 and 0.0125 e is −3.62e-3, −4.38e-3
(B = 0.175) and −9.09e-3, −8.44e-3 (B = 0.2). One power law does not fit the five h, and at B = 0.2 e is not monotone in h; the three finest
h converge monotonically, so the coarse h are outside the asymptotic range and no order is quoted.

## Proposed text (not applied)

**`settled_mass_b_end.md`**, after the *Update from #410* sentence:

> *Update from #411* (`settled_mass_prompt_edge0025.md`; *numerical evidence*): at h = 0.0025 the ET edge of G (D = 4, X = 30)
> is within 1.0e-9 of p*ₕ at B = 0.155 and 0.156 (gains 4.47, 5.62 and 4.50, 5.65: stall) and 1.09e-4 and 1.29e-4 below it at
> B = 0.157 and 0.158 (gains 0.00, 0.25 and 0.01, 0.22: prompt). It leaves p*ₕ between B = 0.156 and 0.157, the interval of the
> stall end at that h, and the gain class agrees with the edge in every cell. *Update from #397*: at B = 0.175 and 0.2 the edge
> lies 5.51e-3 and 9.57e-3 below p*ₕ at h = 0.0025, and the change from h = 0.005 (1.50e-4, 4.06e-5) is smaller than from
> h = 0.01 to 0.005 (2.60e-4, 1.14e-4).

**`settled_mass_prompt_edge.md`**, recommended task 2 ("Run h = 0.0025 at B = 0.155 to 0.16 …"): append "Done in #411 for
B = 0.155 to 0.158 (`settled_mass_prompt_edge0025.md`): the detachment is between 0.156 and 0.157, as the stall end."

**Paper V** (`paper/5-ellis-threshold/main.tex`): no sentence names the B at which family G's stall ends, so none is proposed.

## Recommended tasks

- **h = 0.0025 at B = 0.159 and 0.16.** What: `edge --tol=5e-11` and `gain --center=ps` at the two cells, p*ₕ from #286's scans.
  Why: completes the 0.155 to 0.16 range of #411's title. Acceptance: both detached (e < −2w), prompt gains, DET over six cells
  still (0.156, 0.157), CLS with no disagreeing cell. Dependencies: this task; about 70 min on one lane.
- **The e(h) series at B = 0.175 and 0.2 at h = 0.02 and 0.0125 as records.** What: edges at h = 0.02 and 0.0125 with p*ₕ from
  stall scans. Why: development gave orders 2.51 and 1.50 at the coarser h against 0.79 and 1.49 at the finest, so the series
  needs more points before an order is quoted. Acceptance: e at five h (0.02, 0.0125, 0.01, 0.005, 0.0025), differences shrinking at each refinement or the break
  reported, with the fit and its residual declared first. Dependencies: this task; minutes per h.
- **A reservation-aware memory guard.** What: a guard in the driver that counts every running point at its peak (22.9 GB) and
  takes a file lock for the check. Why: the OOM kill above. Acceptance: two processes started together beside a 17 GB neighbor
  never exceed the available memory, tested with a dummy allocation, and a mutation that removes the lock lets both start.
  Dependencies: none.

## Reproduce

From the repository root, on branch `wip/i397-edge0025`, with `~/Source/negative-mass-venv314` and the raw repository cloned
at `~/Source/negative-mass-raw`:

    NUMBA_NUM_THREADS=1 ~/Source/negative-mass-venv314/bin/python notes/wormhole_evolution/settled_mass_prompt_edge0025.py analyze --raw=$HOME/Source/negative-mass-raw/I397-dh610
    ~/Source/negative-mass-raw/I397-dh610/run_output.sh OUT

The records are made by the lane scripts of the raw folder (`run_lane.sh`, `run_lane3.sh`, `run_lane4.sh`: `edge --tol=5e-11`,
`gain --center=ps`, the stall scans), the output file by `run_output.sh` (the analysis of record is
`I397-dh610/logs/analyze_record.log`), the graphs by `I397-dh610/graph_edge0025.py`.
