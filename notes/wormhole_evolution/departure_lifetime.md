# G's lifetime on the throat locus defined by the mode's departure time, D = 4, 5, 6 (#324, #225, #228)

Family G of #40 (ghost pulse A tuned to p*ₕ plus a normal pulse B = 0.1 on the same ray), read on the throat locus of #225 (the minimum of r on each
slice t = const, τ its proper time). The lifetime is the departure time τ_dep: the τ at which the run at p*ₕ + δ deviates from the tuned throat by ε r_th,
read from pairs at p*ₕ ∓ δ by linearity. Driver: [departure_lifetime.py](departure_lifetime.py), which imports `dn.py`, `threshold.py`, `throat_locus.py`, `throat_drift.py` and `g_d6.py`
unchanged. Output of record: [departure_lifetime_output.txt](departure_lifetime_output.txt) (`python3 departure_lifetime.py analyze --raw=<negative-mass-raw>/I324-dh610`
from this directory, exit 1: five of 28 checks fail, listed below); mutations: [departure_lifetime_mutate_output.txt](departure_lifetime_mutate_output.txt) (`python3 departure_lifetime.py mutate
--raw=<negative-mass-raw>/I324-dh610`); figure: [departure_lifetime.svg](departure_lifetime.svg) and its numbers [departure_lifetime_graph_output.txt](departure_lifetime_graph_output.txt) (`python3 departure_lifetime_graph.py`). Raw output, with the criteria written before the runs
of record: negative-mass-raw `I324-dh610`. Status words as in AGENTS.md: every number below is *numerical evidence*. No sentence says a result is new.

## Answer

**At D = 4 and 5 the departure time is a lifetime whose slope is the throat's e-fold; at D = 6 it is, to 2 % only for the absolute deviation and not for the deviation ε r_th that the issue states.**

- **D = 4.** The OLS slope of τ_dep over e = 3 to 11 is 0.84924 (REL, ε = 0.1; h = 0.01 and 0.005 agree to 2.7e-5), −0.03 % from #225's 0.8495 (D4 met). In windows of two decades it is
  0.8476 to 0.8531, r_th(τ_dep)/W to within −0.3 % … 0.0 % (MAIN4 met). #225's level lifetime of the same runs on the expansion side (r_min = 2) equals τ_dep + 2.046 over e = 3 to 11
  (the offset varies by ±0.003); on the collapse side (r_min = 0.5) it is τ_dep + 1.257 to 1.274. So the level and the departure are one lifetime up to a constant.
- **D = 5.** The windows' slopes are within +0.3 … +1.4 % (REL) and −0.8 … 0.0 % (ABS) of r_th(τ_dep)/W (MAIN5 and MAINa5 met). The offset to #225's levels is not constant here (expansion +1.44 → +1.30, collapse
  +0.88 → +1.22 over e = 3 to 11, h = 0.00177).
- **D = 6, the issue's definition (REL, ε r_th).** The slope is above r_th(τ_dep)/W in every window, by +3.4, +5.0, +5.5, +5.6, +5.5, +5.3, +5.5 % (e = 3–5 … 9–11, h = 0.00125): **MAIN6 not met**.
  With #228's rule (ABS, ε in units of a) it is −1.1, +0.4, +1.3, +1.8, +2.0, +2.1, +2.2 %: within 2 % in four of seven windows, **MAINa6 not met**.
  The REL excess is the growth of the threshold itself: dτ_dep/dln(1/δ) = 1/(λ − ṙ/r_th) for ε r_th and 1/λ for ε (checked by IDN to 9.0e-4), and ṙ = 0.084 to 0.091 at e = 3 to 5.
  Against the model r_th/(W − ṙ) the REL windows deviate by −0.95 … +2.5 %, the size of the ABS ones: the mode's rate λ is r_th/W within about 2 %, falling from 1.1 % above W/r_th to 2.2 % below it over e = 3 to 11.
- **ε.** In units of r_th(τ_dep)/W the three ε agree to 0.15, 0.67 and 1.35 % at D = 4, 5, 6 (EPSn met). The raw slope in the same window of e agrees to 0.12 and 1.84 % at D = 4, 5 (met) and to **6.25 % at
  D = 6 (EPSr6 not met)**: the departure at larger ε is later, where r_th has grown.
- **Planted.** #225's drifting throat (family S, v = 0.1 and 0.5, two h) gives 1/W in τ to 3e-4 through the same reader (read in t: +0.5 % and +15.4 … +15.5 %); a synthetic pair with a drifting radius
  (ṙ = 0.09) and the roundoff shifts of the real pairs is recovered to 2.3e-3 (PLX, PLR met).
- **Two more checks fail, both from the new pair's roundoff shift** (below): CAL6 (|c − 1| = 0.527 against 0.5 at h = 0.00125) and RA6 (1.3e-2 against 5e-3, from the window e = 9–11 only; the windows ending at e ≤ 10 agree to 2.0e-3).

| acceptance (issue #324) | verdict | numbers |
|---|---|---|
| D = 6: dτ_dep/dln(1/δ) = r_th(τ_dep)/W to 2 % in each window of two decades | **not met**, either definition | REL +3.4 … +5.6 % (MAIN6); ABS −1.1 … +2.2 %, four of seven windows inside (MAINa6) |
| D = 4: the slope reproduces #225's 0.8495 to 0.5 % | met | 0.84924 (REL), 0.84910 (ABS) over e = 3–11 (D4) |
| planted drifting throat (#225's) recovers its rate | met | 1/W to 3e-4 for v = 0.1, 0.5 at h = 0.02, 0.01 (PLX); synthetic ṙ = 0.09 to 2.3e-3 (PLR) |
| ε = 0.03, 0.1, 0.3 agree on the slope to 2 % | met in units of r_th/W; raw: met at D = 4, 5, **not at D = 6** | EPSn 0.15, 0.67, 1.35 %; EPSr 0.12, 1.84, 6.25 % at D = 4, 5, 6 |
| each check has a `--mutate=` whose effect is computed first | met | nine mutations, effects computed in the development record (below) |
| D = 5 (task) | met | MAIN5, MAINa5 |

## What was done

- **The pair and its response.** A pair is the two runs at A = p*ₕ ∓ δ (p*ₕ is #40's, bit for bit: PST). mean r is the tuned throat's radius r_th(τ); odd = (r₊ − r₋)/2 is the unstable mode, u = odd/δ its response.
  The run at p*ₕ + 10⁻ᵉ deviates from the tuned throat by 10⁻ᵉ u(τ) (linearity); τ_dep(e) is the first crossing of ln(u/r_th) = ln ε + e ln 10 (REL) or ln u = ln ε + e ln 10 (ABS), on a grid of
  e = 3 … 11 in steps of 0.5, windows [a, a + 2] for a = 3 … 9, the end-point slope per window against the window mean of r_th(τ_dep)/W.
- **Roundoff shifts the pair's amplitude.** The stored pairs at 1e-9 (#225, #228) and 1e-10 (#255, #228) differ in u by a constant (u_A/u_X = 0.99990 at D = 4, 0.99893 and 0.99693 at D = 5, 0.99893 and 0.99746 at D = 6): rounding in the first
  time units shifts the effective amplitude of a pair by a constant n (u → u (1 + n/δ)). A pair's own nonlinearity is 2.05, 4.3, 7.4 to 7.7 ρ² (D = 4, 5, 6; ρ = |odd|/r_th), so a reading is used only where
  ρ ≤ 0.04 (the linear gate; ≤ 1.2 % in u at D = 6). The pair at 1e-9 then reads to e ≈ 8.5 only. A new pair at 1e-12 per D reaches e = 11 but carries a larger shift (u_A/u_B = c below).
  The reading **splices** the two: u from pair A up to ρ_A = 1e-4 (t = 10.8 at D = 6), from pair B beyond, B scaled by c = u_A/u_B over ρ_A ∈ [1e-5, 3e-3], where the ratio is constant.
- **Pairs of record** (negative-mass-raw `I324-dh610/runs/pairs`, 16 runs plus eight of B2 below, each ≤ 6.2 min wall on one thread, 233 MB at most):

| D | h | c = u_A/u_B (spread) | ρ = 0.04 reached by pair B at t | stored pairs used |
|---|---|---|---|---|
| 4 | 0.01, 0.005 | 0.99554 (4.9e-05), 1.04249 (7.7e-05) | 24.87, 24.91 | A 1e-9 (#225), X 1e-10 (#255) |
| 5 | 0.00354, 0.00177 | 0.89502 (3.7e-04), 1.07964 (6.2e-04) | 20.59, 20.71 | A, X |
| 6 | 0.0025, 0.00125 | 1.44242 (1.0e-03), 0.47291 (1.1e-03) | 24.28, 23.21 | A 1e-9 (#228), X 1e-10 (#228) |

## Results (ε = 0.1, finest h of each D; all numbers are lines of the output)

Slope dτ_dep/dln(1/δ) in the window and its deviation from the window mean of r_th(τ_dep)/W:

| window e | D = 4 REL | D = 4 ABS | D = 5 REL | D = 5 ABS | D = 6 REL | D = 6 ABS |
|---|---|---|---|---|---|---|
| 3–5 | 0.8489 (−0.28 %) | 0.8503 (−0.12 %) | 0.6285 (+0.26 %) | 0.6215 (−0.78 %) | 0.6172 (+3.37 %) | 0.5840 (−1.12 %) |
| 4–6 | 0.8477 (−0.17 %) | 0.8482 (−0.11 %) | 0.6490 (+0.80 %) | 0.6399 (−0.47 %) | 0.6934 (+4.97 %) | 0.6534 (+0.41 %) |
| 5–7 | 0.8476 (−0.13 %) | 0.8476 (−0.13 %) | 0.6709 (+1.02 %) | 0.6603 (−0.38 %) | 0.7684 (+5.50 %) | 0.7243 (+1.25 %) |
| 6–8 | 0.8483 (−0.10 %) | 0.8479 (−0.14 %) | 0.6946 (+1.18 %) | 0.6828 (−0.29 %) | 0.8412 (+5.61 %) | 0.7948 (+1.76 %) |
| 7–9 | 0.8495 (−0.07 %) | 0.8490 (−0.14 %) | 0.7196 (+1.32 %) | 0.7068 (−0.18 %) | 0.9110 (+5.46 %) | 0.8633 (+2.00 %) |
| 8–10 | 0.8512 (−0.06 %) | 0.8504 (−0.14 %) | 0.7455 (+1.41 %) | 0.7319 (−0.09 %) | 0.9788 (+5.25 %) | 0.9297 (+2.10 %) |
| 9–11 | 0.8531 (−0.04 %) | 0.8523 (−0.14 %) | 0.7713 (+1.42 %) | 0.7573 (−0.03 %) | 1.0522 (+5.54 %) | 0.9966 (+2.24 %) |

τ_dep(e) (ε = 0.1, REL) and r_th(τ_dep)/W, D = 6, h = 0.00125: e = 3: 5.373, 0.5411; e = 5: 8.216, 0.6600; e = 7: 11.754, 0.7967; e = 9: 15.949, 0.9301 (the output has every e, D and h).
A departure at ε r_th is later than at ε by about ln(r_th)/λ, which is why the REL times are 0.7 above #228's `PH` times at e = 9.

- **Why REL is above r_th/W at D = 6.** At D = 6 r_th grows at ṙ = 0.084, 0.091, 0.076, 0.063, 0.046 at e = 3, 5, 7, 9, 11 (h = 0.0025; the h = 0.00125 value at e = 11 is the contaminated one, below). The threshold ε r_th
  moves with it, so dτ_dep/dln(1/δ) = 1/(λ − ṙ/r_th) = (1/λ)/(1 − ṙ/(r_th λ)); the REL slope is above the ABS one by 3.2 to 4.6 points. With the model r_th/(W − ṙ) the REL deviations are −0.95, +0.59, +1.43, +1.90, +2.11, +2.18, +2.48 %.
  What is left is the mode's own rate against W/r_th (the ABS column), the quantity #228 measured in the pair at 1e-9 (1/λ ÷ (r_th/W) = 0.969 … 1.031 over t = 6 … 14).
  At D = 4 and 5 the threshold's growth is negligible (|ṙ| ≤ 0.004) or small (0.012 … 0.027).
- **The ε dependence.** At D = 6 the REL slope of the same window for ε = 0.03 and 0.3 is 0.5786 and 0.6540 against 0.6172 (e = 3–5): the departure moves to larger r_th. Against r_th(τ_dep)/W of its own the
  three agree to 1.35 % (EPSn6): the slope is a function of where the departure happens, not of ε. This is the form of the issue's statement that can hold at D = 6.
- **D = 4's slope rises 0.6 % from e = 5 to 11** (0.8476 → 0.8531). It is r_th/W's rise (0.8486 → 0.8535 over the same windows; REL against the model: −0.11 … −0.14 % throughout): the stall radius leaves its
  plateau (#225, #267), ṙ = −0.0006 → 0.0013. The member's e-fold T(γ₁) r_th = 0.8472 (#225) lies 0.05 % below the smallest window.
- **Linear window.** The pair at 1e-9 reaches ρ = 0.01 at t = 14.95 (D = 6, h = 0.00125), 14.09 (D = 5), 17.62 (D = 4), and ρ = 0.04 at 16.31, 15.12, 18.83; the pair at 1e-12 at 23.21, 20.71, 24.91. The pair at 1e-10 at
  18.71, 16.91, 20.84. Below t = 4 the odd part is roundoff.

## Checks

`departure_lifetime_output.txt`: 28 checks, 23 pass, 5 fail. The failures are results and no criterion was moved:

| check | verdict | why |
|---|---|---|
| MAIN6, MAINa6 | fail | above (the issue's acceptance at D = 6) |
| EPSr6 | fail | the raw slope's ε dependence: 6.25 % |
| CAL6 | fail | h = 0.00125: c = 0.47291, |c − 1| = 0.527 against the declared 0.5 (the spread 1.1e-3 passes its bar 2e-3): the 1e-12 pair's amplitude is shifted by +111 % (n = 1.1e-12) |
| RA6 | fail | 1.3e-2 between h = 0.0025 and 0.00125, all of it in the window e = 9–11 (windows ending at e ≤ 10: 2.0e-3) |

Passing: CTL (the reader in #228's rule reproduces all 98 printed numbers of #228's `PH` lines, both h), PLR, PLX, LBL, PST, CAL4, CAL5, XPAIR4–6 (the stored 1e-10 pair alone gives the spliced τ_dep to
0.0020, 0.0055, 0.0137 at D = 4, 5, 6), IDN, RA4, RA5, MAIN4, MAIN5, MAINa4, MAINa5, D4, EPSn4–6, EPSr4, EPSr5.

**What an error bar is here.** Resolution: RA (D = 4: 2.7e-5; D = 5: 1.8e-3; D = 6: 2.0e-3 for windows ending at e ≤ 10). The choice of ε: EPSn (above). The calibration and the pair's δ: XPAIR (≤ 0.014 in τ_dep).
The linear gate: ≤ 1.2 % in u, ≤ 0.012 in τ_dep. No statistical error: the runs are deterministic.

**The window e = 9–11 at D = 6 is uncertain by 0.8 %.** A second new pair at 2e-12 (B2; another roundoff realization, run after the record, reported and not gated) gives the same REL windows as B for
windows starting at e ≤ 7 (≤ 1e-4 at D = 6; ≤ 3e-4 at D = 5 for e ≤ 8), 8e-4 at e = 8 (D = 6, h = 0.00125), and differs in the last: −0.82 % at h = 0.00125 (+0.32 % at h = 0.0025; D = 5: −0.03 % and −0.31 % at
h = 0.00354 and 0.00177). B2's own last windows are +0.0495 and +0.0491 (REL),
+0.0209 and +0.0208 (ABS) at h = 0.00125 and 0.0025 against B's +0.0554 and +0.0469, +0.0224 and +0.0201. The cause is the pair's mean radius: the two runs of B carry different shifts, so mean r = r_th + κ odd with
κ = +1.165 (B) and +0.769 (B2) at h = 0.00125 (u_A/u_B: 0.473 and 0.987), which moves ε r_th and the window's r_th at the end of the series where ρ is largest. At the other D and h κ is at most +0.50.
Neither the verdicts nor the conclusion change: the REL window stays at +5 %, the ABS window at +2.0 … +2.2 %.

## Mutations

Each mutation's effect (the checks whose verdict changes against the unmutated analysis of the same record) was computed in the development record, the two coarsest h of each D, before it was declared
(`MUTATIONS` in the script, negative-mass-raw `I324-dh610/README.md`); on the record each is recomputed (`departure_lifetime_mutate_output.txt`). Five agree exactly: `eps_abs` (IDN, PLR, RA6), `rw_const` (MAIN5, MAINa5),
`gate_off` (PLX, XPAIR4–6), `ra_scale` (RA4, RA5), `pstar_off` (PST). Four differ for reasons that are not the mutation's:

- `tau_t` and `delta_label` lose RA6, which fails in the record and cannot flip (it failed by 5.1e-3 in the development record only).
- `cal_off` fires more on the record (D4, EPSn4, EPSr4, MAIN4, MAINa4, RA4, XPAIR5, … ) because the record's calibration constants are larger (c = 0.47 … 1.44 against 0.9 … 1.1).
- `w_scale` loses MAINa5: it scales W twice (in the reader and in `windows`, 1.0201 in all), which put the dev record's MAINa5 at its bar and the record's just inside.

## Discrepancies and things that failed

1. #228's text says its departure is "the deviation reaches ε = 0.1 of r_th"; its code compares |odd| with ε δ₀/δ, ε in units of a. The two definitions give different slopes at D = 6 (above).
2. MAIN6, MAINa6, EPSr6, CAL6 and RA6 (above). CAL6's bar (|c − 1| ≤ 0.5) was sized from the development record (c up to 1.44); the record's 0.47 is a larger shift.
3. Bars sized in the development runs and declared before the record: CAL's spread 1e-3 → 2e-3 (D = 6 h = 0.0025: 1.0e-3 with c = 1.44) and PLR 2e-3 → 5e-3 (the planted case with a 30 % shift reads 2.3e-3).
   The calibration window began at ρ = 1e-6 and became 1e-5 (the 1e-12 pair's shift is not constant before t ≈ 9 at D = 6); δ_B = 1e-11 at D = 5, 6 became 1e-12. All in the README before the record.
4. The first launch of the two planted evolutions failed at once (a relative log directory in the launcher; no output). The launcher takes an absolute path since.
5. B2, the κ diagnostic, the lists of τ_dep, the comparison with #225's levels and the A-to-X shift were added after the first analysis of the record (`analyze_record1`, 28 checks, the same five failures);
   the gates did not change (`analyze_record1`–`5` in the raw folder have the same verdict on every check; `analyze_record5` is the output of record).
6. The mean radius of the new pair carries the roundoff shift (κ above); the splice calibrates u but not r_th. Not corrected here.

## What the other notes should now say (proposals; not applied)

**`throat_locus.md`**
- "Limits", first bullet and the section "The slope in the locus's proper time": for D = 6 the lifetime is defined by the departure time (`departure_lifetime.md`): the slope in windows of two decades is r_th(τ_dep)/W within
  −1.1 … +2.2 % for the deviation ε of the tuned throat and +3.4 … +5.6 % above it for ε r_th. At D = 4, #225's level lifetime on the expansion side is τ_dep + 2.046 (±0.003, e = 3 to 11), on the collapse side
  + 1.257 … 1.274; at D = 5 the offset drifts (expansion +1.44 → +1.30).
- Recommended task 4 is done in #228 and #324.

**`g_d6.md`**
- "What sets the slope of T", first sentence: "the deviation reaches ε = 0.1 of r_th" → "ε = 0.1 in units of a (|odd| = ε δ₀/δ)". The statement "dτ_dep/dln(1/δ) (which is 1/λ = r_th/W)" → 1/λ equals r_th(τ_dep)/W within −1.1 … +2.2 % in the windows
  (`departure_lifetime.md`). The sentence "slope per decade rises from 0.71 to 1.05 over e = 3 to 11" (not in the output) → the ABS slopes of τ_dep in windows e = 3–5 … 9–11 at h = 0.00125 are 0.584 … 0.997 against r_th/W 0.591 … 0.975.
- Recommended task 1 is done (#324).

**`critical_ghost.md` §1.3**, after the #225 update: *Update from #324:* G's lifetime is read as the departure time of its mode on the locus (deviation ε of the tuned throat, from pairs at two δ by linearity).
At D = 4 its slope over e = 3–11 is 0.8492 (#225: 0.8495) and the level lifetime is τ_dep + 2.046; at D = 5 the slope in windows of two decades is the throat's e-fold r_th(τ_dep)/W within −0.8 … 0.0 %; at D = 6
within −1.1 … +2.2 %, with r_th(τ_dep)/W growing from 0.54 to 1.05 over e = 3 to 11. With the deviation ε r_th the D = 6 slope is 3.4 … 5.6 % higher because the threshold grows with the throat.

**Paper V** (`paper/5-ellis-threshold/main.tex`), l. 586, "G in $D=6$ was not read on the locus" → "In $D=6$ the levels $a/2$ and $2a$ do not mark a lifetime (\#228); the departure time of the unstable mode does: the proper
time at which the run's deviation from the tuned throat reaches $\varepsilon=0.1$ (in units of $a$), obtained from a pair at two $\delta$ by linearity (\#324). Its slope in windows of two decades is $r_{\rm th}(\tau_{\rm dep})/W$
within $-1.1\%$ to $+2.2\%$ ($-0.8\%$ to $0.0\%$ in $D=5$, $-0.1\%$ in $D=4$)." and in Sec.~\ref{sec:locus}, after the $D=4$ slope: "The slope of the departure time over $e=3$ to $11$ is $0.8492$."

## Limits

- The departure time is a definition by linearity: the nonlinear stage between the departure and #225's levels is not part of it. At D = 4 it is a constant (2.046 and 1.26); at D = 5 it is not.
- The roundoff shift of the new pairs is calibrated, not removed. The window e = 9–11 at D = 6 carries 0.8 % from it (above); the larger-ε readings of that window are gated out (ρ > 0.04 at ε = 0.3).
- D = 6 at one B (0.1). The drift's B dependence (#325, #326) is not read with the departure time.
- p*ₕ is #40's, to the bisection's bracket (5.68e-15 at D = 6, h = 0.00125, #228); the pairs at 1e-12 are about 180 times larger.
- The planted drifts are gauge maps (#225), not physical boosts; PLR is a synthetic series, not an evolution.

*Update from #451* ([`departure_slope_b.md`](departure_slope_b.md)): where pairs separate, the departure slope matches r_th/(W − ṙ) and r_th/W to
1.4 % at B = 0.04 (h = 0.0025) and B = 0.07 (both h); B = 0.2 and the finest-h pairs at B = 0.04 did not separate (kit cap, cross-machine p*_h).
*Update from #493*: with thresholds bisected on the machine that runs the pairs, every pair separates. The model holds to 2 % up to B = 0.07
(worst window +0.4 % at B = 0.04, +1.3 % at 0.07) and misses by up to +2.9 % at B = 0.2, the same at h = 0.0025 and 0.00125; #324's B = 0.1
reached +2.5 %. The REL excess over r_th/(W − ṙ) grows with B.

## Recommended tasks

1. **The mode's rate on a drifting throat (the 2 % at D = 6).** What: λ(τ) of the unstable mode on a quasi-static throat whose radius grows at ṙ, as a function of r_th and ṙ, from a linearized evolution about a
   planted growing-radius background (or a WKB expansion), at D = 5 and 6. Why: the ABS slope at D = 6 is r_th/W within −1.1 … +2.2 % and the sign changes (λ r_th/W falls from 1.011 to 0.978 over e = 3 … 11); the origin is open.
   Acceptance (can fail): the model's λ r_th/W − 1 against the measured values of this note to 0.5 points in every window at D = 5 and 6. Depends on: this note, #254.
2. **The departure slope at B = 0.04, 0.07, 0.2, D = 6 (#325/#326).** What: pairs at p*ₕ ∓ 1e-11 and 1e-12 at B = 0.04, 0.07, 0.2 (h = 0.0025, 0.00125), the departure windows and ṙ(τ_dep) from the same pairs.
   Why: ṙ∞ ∝ B^2.4–2.7 below B = 0.07 and the REL excess is ṙ/(W − ṙ); the departure slope across B tests it. Acceptance: REL slope = r_th(τ_dep)/(W − ṙ(τ_dep)) to 2 % in each window where the pair is linear, ABS = r_th/W to 2 %.
   Depends on: this note, #325, #326.
3. **Remove the roundoff shift of a pair.** What: run the pair at 1e-12 with its two runs started from the same rounded data (A = p*ₕ ∓ δ written exactly, or the pulses in extended precision) and compare c with 1.
   Why: c = 0.47 … 1.44 at D = 6 and the mean radius of the pair carries κ odd. Acceptance: |c − 1| ≤ 0.05 at D = 6 and RA6 met in the window e = 9–11. Depends on: this note.

## Files

`departure_lifetime.py` (the reader and the jobs: `pilot`, `pair`, `planted`, `analyze`, `mutate`), `departure_lifetime_output.txt`, `departure_lifetime_mutate_output.txt`, `departure_lifetime_graph.py`,
`departure_lifetime.svg`, `departure_lifetime_graph_output.txt` (the plotted numbers), this note; raw `negative-mass-raw/I324-dh610` (README with the criteria and the mutation table, `dev/` the development pairs, planted runs, mutation and analysis logs, `runs/pairs` and `runs/plx` the runs
of record, `runs/analysis`, `runs/mut`, `scripts/run_unit.sh`).
