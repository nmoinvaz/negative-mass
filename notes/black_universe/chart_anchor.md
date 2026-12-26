# An anchor and a table sized by κ for `hs.KChart`, and a guard in `lin.Chart` (#337)

Code [chart_anchor.py](chart_anchor.py), output [chart_anchor_output.txt](chart_anchor_output.txt); the change is in [horizon_sector.py](horizon_sector.py) (`KChart`) and [linear.py](linear.py) (`_solve_delta`).
From #310's recommended task 1 ([static_c1_all.md](static_c1_all.md) Sec. 9). Status words as in AGENTS.md. No sentence says a result is new.

## 0. Design (written before any run of record, copy in negative-mass-raw `I337-negative-mass-sprite2/DESIGN.md`)

### 0.1 What changes

| piece | before (main 3a6fc45) | after |
|---|---|---|
| `lin._solve_delta(Pi, par, tab, guess)` | returns the extrapolated cubic when the root of δ = Π E(ρ_h + δ) lies outside the table [ρ_lo, ρ_hi] | raises `ValueError` when it does; same floats when it does not |
| `hs.KChart(c, pi_max=60, pi_min=2, mut=None)` | anchor Π = 1 at ρ_c = 1, table by `pi_max` alone | new keyword `rho_c=None`: `None` is the stock chart, bit for bit; a number anchors Π(ρ_c) = 1 there and sizes the table by κ so that it reaches Π = `pi_max` (the code of #310's `KChartRc`) |

"Beyond the table" means: G(δ) = δ − Π E(ρ_h + δ) is increasing in δ, so the root lies in [δ_lo, δ_hi] (the table ends) iff G(δ_lo) ≤ 0 ≤ G(δ_hi), with E from the cubic of the table.
The guard evaluates this at the ends only when the solver's answer is within 1e-6 of an end, so the cost is nil for queries inside.

### 0.2 Order of work

1. The users of the chart are listed (Sec. 0.6) from a grep of every import of `horizon_sector` and `linear`.
2. The reference outputs of main are dumped (`chart_anchor.py dump`), before any edit of the code.
3. **Instrument main**: a copy of main with counters in `lin._solve_delta` (queries, brute-force "beyond the table" test G(δ_lo) > 0 or G(δ_hi) < 0 at every call, the guard's own near-end test, min and max Π) is run on each user's check. If any user queries beyond its table, stop and report before the raise is made.
   Control of the instrument (planted): on the planted queries of G0 it must count exactly the planted beyond-table ones (mutation `instr_off`).
4. The change is made. Bit-identity against the reference dump comes first (B-series), per class and per member, before any other check of the new code.
5. The new checks, their mutations, then the reruns of the users' checks.

### 0.3 Planted cases and controls

Each check below can fail. The mutations are listed in 0.5; their effects are computed in the development runs (`dev/`) and written into `DECLARED` before the runs of record.

**G0, the guard on planted queries (known answer by construction).** Charts `lin.Chart(c)` with defaults at c = −1.5, −1, −0.5 and `hs.KChart(c)` at c = −1, −0.5 (the stock table). The table ends give Π_hi = δ_hi / E(ρ_hi) and Π_lo = δ_lo / E(ρ_lo) < 0, from the table's own lnE, in Python, not through `_solve_delta`.
The root is beyond the table exactly when Π > Π_hi or Π < Π_lo (G is monotone), so the answer is known without running the guard.
Queries Π_hi (1 + ε) and Π_lo (1 + ε) for ε = 1e-9, 1e-6, 1e-3, 1, 1e3 must raise (10 per chart); Π_hi (1 − 1e-9), Π_lo (1 − 1e-9), Π = 0, ±1e-30 must not (4 per chart).
The same queries go through `lin.bg`, `lin.rho_of_x`, `hs.jetsK` and `hs.gaugeK` (the last two from inside nested compiled code), so the exception is seen through every entry. Pass: raised set = predicted set, exception type `ValueError`, 14 queries × 5 charts × 4 entries.

**G1, `chart_short` (the issue).** For each of the 20 members of #212 (c = −10 … −0.01), the chart with #310's anchor ρ_c = ρ_h + 1 and the stock sizing `pi_max = 1e12` (`rho_c` given, the table sized by `pi_max` only: the mutation of #310) is queried at Π = 1e12.
The table's own Π_hi (as in G0) predicts raise iff Π_hi < 1e12; #310 reports the table short at c = −10 and −0.01 only. Pass: raised set = predicted set = {−10, −0.01}. A different set is reported as a discrepancy, not adjusted.
The reference (main) at the same two members returns without error and ρ(1e12) is wrong: C0 5.4e-1 at c = −10 and 5.3e-1 at c = −0.01 (#310). The dump of main reproduces both to within a factor of 2 (control that the old behavior was silent).

**S1, the table sized by κ.** `hs.KChart(c, pi_max=1e12, rho_c=ρ_h+1)` at the 20 members: Π_hi ≥ 1e12, ρ_hi equals `KChartRc`'s, and Π = 1e12 and −2 (the interior) do not raise. Pass: all 20.

**C0, the chart against mpmath (acceptance 2).** At the five members c = −10, −3, −0.5, −0.1, −0.01 with the stock class `hs.KChart(c, pi_max=1e12, rho_c=ρ_h+1)`:
- C0s: the check `check_C0` of `static_c1_all.py` (imported, read-only) on that class: relative error of ρ(Π) in ρ − ρ_h, bar 1e-9, Π = 1e-4, 1e-2, 0.25, 1, 4, 25, 1e3, 1e6, 1e8, 1e10, 1e12.
- C0i: an independent reference (own mpmath code, 40 digits, A written from the closed form, ρ_h by `findroot`, ρ(Π) from ln Π = ln((ρ − ρ_h)/(ρ_c − ρ_h)) + ∫(2κ/A − 1/(r − ρ_h)) dr), same Π, same bar. It shares with C0s the formula of A and the equation d ln Π/dρ = 2κ/A, nothing else.
- P0, planted truth for C0i: the same reference code run on A = 1 − ρ_h/ρ with ρ_h = 2 (κ = A′(ρ_h)/2 = 1/4) and anchor ρ_c = 3, where 2κ/A = (1/ρ_h)(1 + ρ_h/(ρ − ρ_h)) integrates in closed form to ln Π = (ρ − ρ_c)/ρ_h + ln((ρ − ρ_h)/(ρ_c − ρ_h)). Pass: ρ(Π) of the reference against the closed-form inverse (Lambert W) to 1e-30 at Π = 1e-4 … 1e12. Run before C0i is trusted.
- The other 15 members are run the same way (extension, not in the acceptance).
- A1 anchors: C0i at c = −1.5 with ρ_c = 1, 3 and ρ_h + 1; and R1: ρ(Π = 1) = ρ_c to 1e-13 at the 20 members.

**B, bit-identity of the default arguments (first check of the new code).** The reference dump of main and the dump of the new code are compared byte for byte (`tobytes`):
- B1, per class and per member: `lin.Chart(c)` defaults, `lin.Chart` as built by each user (c, ρ_c, σ*, p_max, q_int recorded by the instrument), `hs.KChart(c)` defaults, `hs.KChart(c, pi_max=1e12)`, `hs.KChart(c, pi_max=400)` at the 20 members of #212 (those that cannot be built raise on both, same message). `par` and `tab` equal.
- B2, evaluations on node sets: Π = 0, 80 values log-spaced between 1e-8 and 0.999 Π_hi, 40 negative values between −1e-8 and 0.999 Π_lo, and 40 values on [−1, 1] from a fixed seed; per chart the 15 outputs of `hs.jetsK(1, −Π)`, `lin.bg` at the (p, σ) with that Π, `lin.rho_of_x`, `hs.gaugeK`. Equal bytes.
- B3, `hs.KChart(c, pi_max=pm, rho_c=ρ_c)` against `KChartRc(c, ρ_c, pm)` of `static_c1_all.py` (imported): `par`, `tab` equal at 20 members; with `rho_c` given the table is sized as `KChartRc` with the `pi_eff` of #310.
- The comparison runs two processes (main code from `~/out337/ref`, the new code from the worktree): `chart_anchor.py dump DIR OUT.npz`, then `chart_anchor.py compare REF.npz NEW.npz`.
- Control: `--mutate=ulp` moves one table entry of the new dump by 1 ulp; B1 must fire.

**U, the users query inside their tables.** The instrument of 0.2 step 3 reports per user check the number of queries, the number beyond the table by the brute test, and Π_min, Π_max. Pass (for the change to leave verdicts alone): zero beyond at every user.
A user with a nonzero count stops the work and is reported.

### 0.4 Pass rules

| id | pass |
|---|---|
| G0 | raised set = predicted set at 5 charts × 4 entries |
| G1 | raised set = {−10, −0.01} = the set predicted from Π_hi < 1e12 |
| S1 | Π_hi ≥ 1e12 and no raise at 20 members |
| C0s, C0i | ≤ 1e-9 at the five |
| P0 | ≤ 1e-30 |
| A1, R1 | C0i ≤ 1e-9 at three anchors; R1 ≤ 1e-13 |
| B1, B2, B3 | byte equality, all members |
| U | 0 beyond-table queries at every user |
| each `--mutate=` | exit non-zero, fired set = `DECLARED` |

No threshold is changed to make a check pass; a control that fires on real data stops the work.

### 0.5 Mutations (changes of the code under test, or of the check's input)

| name | what | declared effect (to be computed in `dev/`) |
|---|---|---|
| `guard_off` | the new raise replaced by nothing (main's behavior) | G0 (all 10 raise cases per chart), G1, S1 not, U not |
| `guard_hi_off` | upper end not checked | G0 hi cases, G1 |
| `guard_lo_off` | lower end not checked | G0 lo cases |
| `guard_tol` | the guard raises only if G(δ_hi) < −1e-3 δ_hi (slack) | G0 at ε = 1e-9, 1e-6 |
| `chart_short` | `by_kappa` sizing replaced by the stock `pi_max = 1e12` table at the anchor | C0s and C0i raise at c = −10, −0.01 (issue), S1 |
| `anchor_off` | `rho_c` ignored (always 1) | R1, C0 at members with ρ_h + 1 ≠ 1, B3 |
| `default_shift` | the default `p_max` of `KChart` + 1 | B1, B2, B3 (nothing else) |
| `ulp` | one table entry of the new dump moved by 1 ulp | B1 |
| `c0_kappa` | the reference of C0i with κ → 1.01 κ | C0i, P0 not |
| `p0_wrong` | planted closed form with the log term dropped | P0 |
| `instr_off` | the counters of the instrument disabled | the instrument control (G0 under instrument) |

### 0.6 The users of the chart on main, and their checks

Filled in Sec. 1 from the grep. Reruns run cheapest first, each timed; if the full set projects past the budget, the rest rest on B2 on their node sets, and the table says which verdicts were rerun and which rest on bit-identity.

## 1. What changed

[linear.py](linear.py), `_solve_delta` (the one place where Π is turned into ρ; `bg`, `rho_of_x`, `hs.jetsK` and `hs.gaugeK` all call it, and every other call of `_lnE` takes its ρ from it):

```diff
+    lo0 = lo
+    hi0 = hi
 ...
+    if d > hi0 - 1e-6 or d < lo0 + 1e-6:
+        if hi0 - Pi * math.exp(_lnE(par[P_RH] + hi0, par, tab)) < 0.0:
+            raise ValueError("Pi is beyond the table of the chart: rho above its upper end")
+        if lo0 - Pi * math.exp(_lnE(par[P_RH] + lo0, par, tab)) > 0.0:
+            raise ValueError("Pi is beyond the table of the chart: rho below its lower end")
     return d
```

[horizon_sector.py](horizon_sector.py): `table_pi_max(rho_h, kappa, rho_c, pi_max)` (the sizing of #310's `KChartRc`), `KChart(c, pi_max=60, pi_min=2, mut=None, rho_c=None)`, and the attributes `rho_c` and `rho_hi`.
`rho_c=None` runs the old statements in the old order (B-series below); a number anchors Π(ρ_c) = 1 there and sizes the table by κ.
The stock refusal of an anchor at or inside the horizon ("the corner must lie in the static region") is kept (E1).

## 2. Where the work departed from Sec. 0

The design is unchanged above. What the development runs changed in the code of the checks, not in a bar:

- **S1 under `chart_short`.** Sec. 0.5 declares that `chart_short` fires S1. The first S1 built the real class and did not fire. S1 now builds `stock_class(tag)`, which `chart_short` replaces, as C0 does.
- **O1 and `old_on_new` (Sec. 0.3, last paragraph of G1).** The paragraph asks for a control that the old behavior was silent. It is `check --only=O1` run with `SRC` = the tree of main. `old_on_new` is the same check on the changed code, where it must fail. Not in the table of Sec. 0.5.
- **A hang under `anchor_off`.** With the anchor ignored, `static_c1_all.rho_ref` (read-only, #310) iterates Newton from the chart's ρ, steps across the horizon at c = −0.01, −0.1, −0.2, −0.3 and the quadrature does not return in 16 minutes. C0s now has a 30 s limit per member and reports "no answer in 30 s" as a failure (passing members take under 3 s). The first run left the mutation log at C0i[−0.5] for that reason and its declared set was never complete.
- **`anchor_off` fires more than Sec. 0.5 guessed.** S1, E1 and A1 fire as well, since a chart anchored at ρ = 1 cannot be built at ρ_h ≥ 1 (c = −10, −3) and the other anchors are wrong. The declared set is what the development run computed.
- Modes `reruns` and `caches` compare the logs and caches of the users' reruns (main against the change); each has a mutation (`rerun_flip`, `cache_ulp`).

## 3. Results

Code, logs and dumps are in `negative-mass-raw/I337-negative-mass-sprite2/` (`rec/` for the runs of record, `dev/` for the development runs, `base/` and `new/` for the users' reruns). Output of record: [chart_anchor_output.txt](chart_anchor_output.txt).
Status words: the checks below are *numerical evidence* on the stated queries and members; equality of bytes is exact for the outputs listed and says nothing about other arguments.

### 3.1 The issue's acceptance

| criterion | result |
|---|---|
| `chart_short` becomes an exception at c = −10 and −0.01 | G1: with the anchor at ρ_h + 1 and the stock table (`pi_max` = 1e12 alone), Π = 1e12 raises `ValueError` at c = −10 (table ends at Π = 1.46e6, ρ = 49.8) and c = −0.01 (6.5e5, ρ = 38.6), and returns at the other 18 members (their tables end at Π ≥ 1.4e15, the lowest being c = −3). The raised set equals the set predicted from the table ends. |
| main was silent there | O1 on main: `chart_short` returns without an error; the independent reference reads 5.44e-1 at c = −10 and 5.27e-1 at c = −0.01 (#310: 5.4e-1, 5.3e-1). On the changed code the same check fails (`old_on_new`, exit 1). |
| C0 ≤ 1e-9 with the stock class at the five members | `hs.KChart(c, pi_max=1e12, rho_c=ρ_h + 1)`, Π = 1e-4 … 1e12: C0s (#310's `check_C0`) and C0i (own reference) read 2.6e-10 (c = −10), 5.2e-13 (−3), 7.6e-14 (−0.5), 8.8e-14 (−0.1), 8.2e-12 (−0.01) and agree to the digits shown. The 15 other members also pass (largest 3.3e-12). |
| the class builds where the stock chart cannot | S1: all 20 members build with `rho_c` = ρ_h + 1, the table reaches Π = 1e12 and 0.999 Π_lo without a raise. B3: its `par` and `tab` equal #310's `KChartRc` byte for byte at 20 members. |
| every existing check that uses the chart reruns with unchanged verdicts | Sec. 3.5: 15 reruns and 8 `derive` reruns, same exit code, same verdict lines and the same log after timings; two users (#322, #279) were rerun in part and rest on byte equality of their caches. |

### 3.2 `chart_anchor.py check`: 54 checks, 0 failed (38 s)

| id | what | result |
|---|---|---|
| G0 (5 charts) | planted queries at Π_hi(1+ε), Π_lo(1+ε), ε = 1e-9 … 1e3, must raise; Π_hi(1−1e-9), Π_lo(1−1e-9), 0, ±1e-30 must not; through `_solve_delta`, `bg`, `rho_of_x`, `jetsK`, `gaugeK` | raised set = predicted set, every exception `ValueError` |
| G1, S1, B3, R1, E1 | as in Sec. 3.1; R1: ρ(Π = 1) = ρ_c to 1e-13 at 20 members and ρ = 1 for the stock class | pass |
| P0 | the reference of C0i on A = 1 − ρ_h/ρ against the Lambert-W closed form | 3.9e-38 (bar 1e-30) |
| C0s, C0i (5), C0Xs, C0Xi (15) | Sec. 3.1 | pass |
| A1 | c = −1.5, anchors ρ_c = 1, 3, ρ_h + 1 against the reference | 4.7e-13, 4.7e-12, 9.1e-13 (bar 1e-9) |

### 3.3 B-series: the default arguments are bit-identical to main

The dump of main (`git archive` of 3a6fc45, `~/out337/ref`) and of the change are compared with `tobytes` on `par`, `tab` and, at 161 values of Π per chart (Π = 0, 80 positive and 40 negative log-spaced up to 0.999 of the table ends, 40 uniform), `bg`, `rho_of_x`, the `_solve_delta` chain, `jetsK` and `gaugeK`.
Members: the 20 of #212 (c = −10 … −0.01). The charts the users build are the 58 distinct constructions the instrument recorded on their runs.

| class | charts | byte-identical | raised on both with the same message | differ |
|---|---|---|---|---|
| `lin.Chart(c)` defaults | 20 | 18 | 2 (c = −10, −3) | 0 |
| `hs.KChart(c)` defaults, `pi_max` = 1e12, `pi_max` = 400 | 60 | 54 | 6 (c = −10, −3, each of the three) | 0 |
| `KChartRc` of #310 | 20 | 20 | 0 | 0 |
| charts as built by the users (`lin.Chart` with their `rho_c`, `sig_star`, `p_max`, `q_int`, `mut`) | 58 | 58 | 0 | 0 |

Control: `--mutate=ulp` (one table entry moved by 1 ulp) fires B once; `default_shift` (the default `p_max` + 1) fires B on every `hs.KChart` default chart and B3.
These are the classes #335, #336 (dh610, dh170) and #338 (sprite1) rely on: `hs.KChart(c)` and `KChartRc` give the same bytes as before, at the members above.

### 3.4 U: the users query inside their tables

The instrument is a copy of main with counters in `_solve_delta` (queries, the brute-force test G(δ_lo) > 0 or G(δ_hi) < 0 at every call, Π_min and Π_max). Control `I0`: on planted queries it counts 14 queries, 5 beyond the upper end and 5 beyond the lower end at each of three charts; `instr_off` fires it.
Result over the 15 runs that build a chart (the table is `chart_anchor.py report`, in the output file): 2.77e9 queries, **0 beyond the table**. The largest Π/Π_hi is 0.019 (c1all_check) and the most negative Π/Π_lo is 0.827 (rem_warm). No user's verdict changes through the new raise.

### 3.5 The users of the chart and what was rerun

Found by grepping every import of `horizon_sector` and `linear` and the modules that import those. "Rerun" = the command ran on instrumented main and on the change, in this order of cost; the table is `chart_anchor.py reruns` (exit codes equal, [pass]/[FAIL] lines equal, log equal after timings and the cache directory name).

| user | owner | command | s main / change | verdicts |
|---|---|---|---|---|
| near0 `static_c1_near0_339.py` | #339 | `check` | 6 / 3 | rerun, 59/0 pass |
| `horizon_recount.py` | #249 | `planted`, `yinf` | 24 / 23, 27 / 26 | rerun, exit 0 |
| `first_law_lit.py` (through `c1_off_s`) | #312 | `planted --only=P2` | 5 / 5 | rerun, 1/0 |
| `full_slice.py` | #258 | `check` | 77 / 64 | rerun, 17/0 |
| `evolve_classr.py` | #250 (#217's law) | `check` | 86 / 81 | rerun, 7/0 |
| `horizon_sector.py` | #248 | `derive`, `check` | 47 / 45, 426 / 401 | rerun, 8/0 and 11/0 |
| `static_c1_all.py` | #310 | `check` | 156 / 148 | rerun, 146/0 |
| `static_c1.py` | #259 | `check` | 284 / 263 | rerun, 11/0 |
| `static_c1_members.py` | #301 | `check` | 398 / 365 | rerun, 8/0 |
| `horizon_basis.py` | #302 | `check` (cold cache) | 360 / 329 | rerun, 9/0; its 50 cache files byte-identical |
| `linear.py` | #232 | `check` | 333 / 326 | rerun, 18/0 |
| `c1_off_s.py` | #303, #312 | 7 marches at three h, then `check` | 324 / 316 | rerun, 10/0; its 21 cache files byte-identical |
| `eh_area.py` | #311 | 11 marches at three h, then `check` | 235 / 219 | rerun, 7 pass and 1 FAIL (T4) on both, see Sec. 4; 33 cache files byte-identical |
| `derive` of `static_c1`, `static_c1_members`, `static_c1_all`, `horizon_basis`, `c1_off_s`, `eh_area`, `remainder`, `horizon_recount` | | `derive` | 1 to 28 | rerun, same logs (only `horizon_basis derive` builds a chart) |
| `remainder.py` | #322 | `warm --items=A0` only | 634 / 602 | **rest on byte equality**: 3 cache files (h = 1.25e-3, 6.25e-4, 3.125e-4) identical; 0 beyond-table queries in 6.7e8 |
| `late_growth.py` | #279 | `warm --items=G,mode --hs=0.01,0.005` only | 39 / 39 | **rest on byte equality**: 4 cache files identical; 0 beyond-table queries |
| `remainder_graph.py` | #322 | draws figures from `remainder` data | not run | no chart of its own |
| `bounce`, `count`, `members`, `n2` of `horizon_recount.py` | #249 | | not run | they import neither module (grep) |

Not rerun, with the projected cost:

| not rerun | why | projected cost |
|---|---|---|
| `remainder.py check` (#322): 14 more warm items (A1R, A1L, L, G, R, exact_g, Lm, Rb, Gb, rand0 … rand3, exact_d) | A0 alone took 634 s | about 2.6 h per side if each item costs what A0 did (not measured), 5.3 h for both, one process |
| `late_growth.py check` (#279): items R, O1, gauge and h = 0.0025, 0.00125 | the finest h dominates | not measured; the stored runs of #279 go to h = 0.00125 |
| `c1_off_s.py` `--mutate`, mutation runs of every user | each user's own mutations are checks of the user, not of the chart | not run |

### 3.6 Mutations (each run once, exit 1, fired set equal to the declared one)

| mutation | declared and fired (check family: failing lines) |
|---|---|
| `guard_off` | G0: 5, G1: 1 |
| `guard_hi_off` | G0: 5, G1: 1 |
| `guard_lo_off` | G0: 5 |
| `guard_tol` | G0: 5 |
| `chart_short` | S1: 1, C0s: 2, C0i: 2 (c = −10, −0.01) |
| `anchor_off` | S1: 1, B3: 1, R1: 1, E1: 1, C0s: 5, C0i: 5, C0Xs: 14, C0Xi: 14, A1: 2 (C0X at c = −1 is unaffected: ρ_h + 1 = 1) |
| `default_shift` | B: 40 (the print limit), B3: 1 |
| `ulp` | B: 1 |
| `c0_kappa` | C0i: 5, C0Xi: 15; C0s and P0 do not fire |
| `p0_wrong` | P0: 1 |
| `instr_off` | I0: 3 |
| `old_on_new` | O1: 2 |
| `rerun_flip`, `cache_ulp` (the comparison modes) | `reruns` and `caches` exit 1 |

The unmutated run fires nothing (base: exit 0). `chart_anchor.py mutations DIR r_mut_` reports 12 of 12.

## 4. What disagrees

1. **C0 against #310's record.** The values here at #310's five members differ from the ones in `static_c1_all.md` Sec. 3 and the I310-rpi5 log (2.5e-10, 1.1e-12, 5.4e-13, 1.4e-13, 6.6e-13 at c = −10, −3, −0.5, −0.1, −0.01) at all five (c = −10 differs only in the second digit, 2.5e-10 against 2.6e-10). Main's own `static_c1_all.py check` on this machine prints the values of this run (2.6e-10, 5.2e-13, 7.6e-14, 8.8e-14, 8.2e-12) and the change prints the same, so the cause is not the change. All are far below 1e-9. The machine (x86_64 here, aarch64 for the record) is a candidate cause; not tested.
2. **`eh_area.py check` fails T4 on main and on the change**, with the same detail. [eh_area.md](eh_area.md) A3 reports T4's failure at the baseline. The verdict is unchanged.
3. **The first run's `base/linear_check.rc` was 1** (38 s, 20:12). Its log was overwritten by the next attempt, which was cut off by the restart, so the cause is not known. The rerun of this session exits 0 on main and on the change.
4. `hs_check_norc` of the first run is a duplicate of `hs_check` and was not used.

## 5. Recommended follow-ups

- Run `remainder.py warm` with the 14 remaining items and `late_growth.py` at its finest h on the change, on a machine that can take 3 to 5 hours, to turn the two byte-equality verdicts into reruns.
- #339's task 2 (the table at |c| ≪ 0.01) is not touched: the members here stop at c = −0.01. `table_pi_max` is the one place that sizes the table by κ.
- `KChartRc` of `static_c1_all.py` can be replaced by `hs.KChart(c, pi_max, rho_c=...)` (B3: equal bytes at 20 members). Not done; that file is read-only here.
- A user that wants the old extrapolation can no longer have it. None of the 15 runs above does.

## 6. Commands

Run from `notes/black_universe`, `OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nice -n 10 ~/venv/bin/python`:

```
chart_anchor.py check                                  # 54 checks, exit 0
chart_anchor.py check --mutate=NAME                    # NAME in Sec. 3.6, exit 1
chart_anchor.py dump OUT.npz --extra=F.json            # SRC=<dir of main> for the dump of main
chart_anchor.py compare REF.npz NEW.npz [--mutate=ulp]
chart_anchor.py instrument DEST ; chart_anchor.py instr_control [--mutate=instr_off]   # in DEST
chart_anchor.py report FILE.instr.jsonl...
chart_anchor.py check --only=O1                        # SRC=<dir of main>: passes; on the change: fails
chart_anchor.py reruns RAW LABEL... [--mutate=rerun_flip] ; chart_anchor.py caches DIRA DIRB... [--mutate=cache_ulp]
chart_anchor.py mutations DIR r_mut_
```

## Coordinator's review (#337)

Read: the design (raw `DESIGN.md`, 20:10 UTC, kept line for line through the sprite restart at 20:46), the resume note, the
results, the disclosures and the diff: `chart_anchor.{py,md,_output.txt}` new, `horizon_sector.py` (+27 −4) and `linear.py`
(+9 −1).

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), into raw
`I337-negative-mass-sprite2/mac_review` (`run_review.sh` there): `check`, 54 checks, 0 failed, the record's verdicts;
`check --mutate=guard_off`, exit 1, the record's fired set. The dumps, the instrument and the users' reruns were not
repeated. The raw folder keeps the nine byte-comparison dumps (29 to 46 MB each) as a sha256 manifest,
`npz_manifest.sha256`; `chart_anchor.py dump` regenerates them.

Remarks.
- The default arguments are byte-identical to main at every construction compared, and the instrument saw 0 of 2.77e9
  queries beyond a table, so the new raise changes no existing verdict. That is what keeps #335, #336 and #338 valid.
- #322 (`remainder.py`) and #279 (`late_growth.py`) rest on byte equality of their caches, not a full rerun; the issue's
  literal "reruns" is not met for those two.
- C0 differs from #310's record at all five members, far below the bar. Main's own check prints this run's values on the
  sprite, so the change is not the cause; the record was made on another machine.
- Check code changed after the design (S1, O1, `old_on_new`, the 30 s limit in C0s after `anchor_off` hung #310's
  `rho_ref`); the note lists each. No bar moved.

Status: *numerical evidence*.
