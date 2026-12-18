# Design: do faster ghost-sector modes explain the D = 5 rate difference? (#37)

Script (written after this note): `d5_faster_modes.py`. Raw output, with the MGM26 e-print and its hashes:
`negative-mass-raw/I37-rpi5`. This note is committed and pushed before any run. The controls, tolerances, grids and rules
below are fixed now; none changes after the first run.

## 1. The question

Our D = 5 least-damped real test-field rate is μ₁ = −0.4430361582119213 (`ghost_mu.jsonl` line 1, D = 5, M = 48; the
same 12 digits at M = 64, line 4; row `D5_M48_m1` of `ghost_mu_table.log`). MGM26 (arXiv:2609.17207) give the window
[−0.450, −0.446], midpoint −0.448. Our rate is 0.002964 above the window's upper edge. §1.4 of `wormhole_next.md` lists
four excluded causes on our side and one **conjecture**: faster-decaying ghost-sector modes in the early echoes inflate
early peaks, and equalizing the peaks then pulls the fitted μ down.

A synthetic test can show whether such modes could move a peak-equalizing fit that far, and for which amplitudes and
phases. It cannot show what is in MGM26's evolutions.

## 2. MGM26's criterion, quoted from the TeX

Source: `4p1chargedcollapse_submit.tex` from the arXiv e-print (sha256 `8a83bd1d…`, in the raw README). Line numbers are
the TeX file's.

| Lines | Text (verbatim) |
|---|---|
| 1232–1238 | "To extract the decay rate $\mu<0$, we look for the value that makes the scaled imaginary field $\chi_{\text{rot}} e^{-\mu\tau}$ most strictly periodic (with almost equal peaks) within the self-similar regime. We find that this periodicity holds well across the narrow window $\mu \in [-0.450, -0.446]$, from which we adopt the midpoint $\mu=-0.448$ as our best estimate." |
| 1173–1174 | $\psi_{\text{rot}} := \cos\alpha\,\psi + \sin\alpha\,\chi$, $\chi_{\text{rot}} := \cos\alpha\,\chi - \sin\alpha\,\psi$ |
| 1177–1179 | "We choose $\alpha$ such that $\psi_{\text{rot}}$ aligns with the real critical solution and $\chi_{\text{rot}}$ decays at large $\tau$." |
| 1437–1440 | "$\alpha$ is chosen so that $\psi_{\text{rot}}$ and $\chi_{\text{rot}} e^{-\mu\tau}$ show clear periodic behaviour, with $\chi_{\text{rot}}$ decaying at large $\tau$." |
| 1200–1202 | "[u_*] by selecting the value that produces the clearest periodic behavior (with almost equal peaks) in the scale invariant curvature scalar diagnostic $Te^{-2\tau}$ before dispersion occurs" |
| 1445 | "we plot for $-2\le\tau\le13.5$ and $0\le\hat R\le 1$" |
| 1468–1471 | "$e^{-\mu\tau}\chi_\text{rot}$ has a universal periodic structure. From the plot, we see that $e^{-\mu\tau}\chi_{\text{rot}}$ changes sign after a $\tau$ translation of $\Delta/2$, similar to $\psi_{\text{rot}}$." |
| 1126–1130 | $\Delta=2\gamma P \simeq 3.224$ (CLD's D = 5 value is 3.2217019, `ghost_mu.jsonl`) |

What the text fixes, and what it leaves open:

- The criterion is a visual one. It names two properties, "strictly periodic" and "almost equal peaks". It gives no
  objective, no norm, no peak definition and no error rule. The ±0.002 half-width of the window is the spread over which
  the eye still accepts the plot.
- The only τ range stated is the plotted one, −2 ≤ τ ≤ 13.5 (line 1445). "Within the self-similar regime" has no
  numbers. The fit is read along the τ axis at the plotted radii R̂ ∈ [0, 1]; a radius is not named.
- The −0.448 mode flips sign at Δ/2 (lines 1468–1471). That matches CLD's odd-harmonic sector, which holds our −0.4430.
- The phase α is tuned in the same pass, so a slow drift in α is not separated from a drift in μ (line 1438).
- u_* is itself fitted to "almost equal peaks" in T e^{−2τ} (lines 1200–1202). A shift of u_* changes τ and enters e^{−μτ}.
  This is a second route to a biased μ. It is not tested here.

Because the criterion is not precise enough to implement as one function, **six readings** are implemented, each named,
and all are reported (§5).

## 3. The synthetic signal

τ = −ln(u_* − u), Δ = 3.2217019446180597, ω = 2π/Δ = 1.9502689619304534 (`ghost_mu.jsonl` line 1). One scalar function of τ:

```
g(τ) = e^{μ₁τ} [ s₁(τ) + Σ_k r_k e^{(μ_k − μ₁)(τ − τ_ref)} s_k(τ; φ_k) ],   τ_ref = −2
```

The slowest mode has μ₁ = −0.4430361582119213. Each faster mode k has relative amplitude r_k at τ_ref (the left edge of
MGM26's plotted range, the only τ they state). Each shape is normalized to max|s| = 1. θ = ωτ. The faster mode's
phase φ_k is a shift of θ.

### Shapes and their Fourier content

| Name | Parity | s(τ) before normalization | Harmonics of ω |
|---|---|---|---|
| S-A | odd (flips at Δ/2, period Δ) | cos(θ + φ) | 1 |
| S-B | odd | cos(θ + φ) + 0.2 cos(3θ + 3φ + 0.6) | 1, 3 |
| E-A | even (no flip, period Δ/2) | cos(2θ + 2φ) | 2 |
| E-B | even | 0.5 + cos(2θ + 2φ) + 0.2 cos(4θ + 4φ + 0.6) | 0, 2, 4 |

The 0.2 and 0.6 are chosen so S-B and E-B have one maximum and one minimum per period (3·0.2 < 1, 4·0.2 < 2) and are not
symmetric about their peaks. The mode 1 shape is S-A or S-B with φ = 0. Nothing in the repository fixes the radial profile
or the harmonic content of the real shapes at a radius R̂, so two shapes are used as a sensitivity.

### The modes, and the file each value comes from

| Mode | μ_k | Parity | Source |
|---|---|---|---|
| M1, slowest | −0.4430361582119213 | odd | `ghost_mu.jsonl` line 1; `ghost_mu_table.log` row `D5_M48_m1` |
| M2, other-sector mode | −0.9499683487864483 (line Im μ = ω) | F: odd, or N: even (see below) | `modecount_test_axis.jsonl` line 1 (D = 5, M = 48, window −1.0 to −0.02); `wormhole_next.md` §6.2 |
| M3, real axis below −1 | −1.0, −1.2, −1.374303, −1.511039, −1.6 | odd | none measured at D = 5, whose scan stops at −1.0; −1.511039 is D = 8.25 and −1.374303 is D = 16.76, both in `ghost_mu_table.log`; −1.440113 (D = 30.07) and −1.535428 (D = 45.05) lie between them |
| G, generic probe | −0.70 | odd | no D = 5 mode is known there. Complex pairs between −0.95 and −0.443 are not excluded by the real-axis counts (they stop at −0.423). G stands for such a mode. It is a probe, not a measured mode. |

**Parity discrepancy for M2, run both ways.** The task and §1.4 of `wormhole_next.md` (lines 178–180) say the −0.950 + iω
mode "flips sign every half period". `mu_inf_stokes.md` (lines 43–45) and `ghost_dd.md` (lines 45–46) put the line
Im μ = ω in the other half-period parity, the even harmonics, whose shape f(θ) does not flip, while the real axis
(the boost, −0.4430) carries the odd harmonics. The repository does not settle what the mode's real signal does at Δ/2
once the factor e^{iωτ} of its exponent is counted. Both are run: **F** gives M2 an odd shape (S-A or S-B) and **N** gives
it an even shape (E-A or E-B, paired with the mode 1 shape family). The report names which one each number is for.

### Amplitude, phase and window grids (declared range)

| Item | Values |
|---|---|
| r₀ (each faster mode, at τ_ref = −2) | 0, 0.01, 0.03, 0.1, 0.3, 1.0 (the declared range). 3.0 is run for context and is not used in any verdict. |
| Faster-mode phase φ | kπ/4, k = 0…7 |
| Mode sets | M2-F; M2-N; M3 at each of its five rates; G; J = M2-F + M3(−1.511039), both at r₀ and the same φ |
| Shape family | S-A with E-A, and S-B with E-B |
| Window W1 (primary) | −2 ≤ τ ≤ 13.5, MGM26's plotted range |
| Window W2, W3 (sensitivity) | 0 ≤ τ ≤ 13.5, and 2 ≤ τ ≤ 13.5, in case the self-similar part starts later |

At r₀ = 1 the faster mode's amplitude relative to M1 falls to 0.36 at τ = 0 (M2), 0.13 at τ = 2 and 0.0063 at τ = 8, so
the range is wide: at its top the early peaks are doubled. The slowest mode carries 100% of the late peaks by
construction. The range is a bound on what the conjecture may assume, not an estimate.

## 4. The criterion readings

Every reading takes y_μ(τ) = e^{−μτ} g(τ) on the window [τ_a, τ_b] and returns the μ̂ that satisfies its condition.
The grid is h = 0.005. μ̂ is searched in [−0.60, −0.30]. Roots by Brent (xtol 1e-12); minima by bounded Brent (xtol 1e-12).
**Peaks** are the interior local maxima of |y_μ|, each refined by a three-point parabola; peak j has time τ_j and height h_j.

| Name | Condition | Reading of the text |
|---|---|---|
| R1 slope | the least-squares slope of ln h_j against τ_j is zero | "almost equal peaks", all peaks weighted alike |
| R2 end peaks | ln h_last = ln h_first | "almost equal peaks", the ends only |
| R3 spread | minimize max_j ln h_j − min_j ln h_j | "almost equal peaks", worst pair |
| R4 period defect | minimize ∫[y_μ(τ+Δ) − y_μ(τ)]² dτ / ∫ y_μ² dτ over τ_a ≤ τ ≤ τ_b − Δ | "strictly periodic" with period Δ |
| R5 flip defect | minimize ∫[y_μ(τ+Δ/2) + y_μ(τ)]² dτ / ∫ y_μ² dτ over τ_a ≤ τ ≤ τ_b − Δ/2 | "strictly periodic" with the flip at Δ/2 (lines 1468–1471) |
| R6 band RMS | the slope of ln RMS_j against the band centre is zero, with bands [τ_a + jΔ/2, τ_a + (j+1)Δ/2] fully inside the window | equal strength per half period |

Integrals are trapezoidal on the grid. R4 and R5 use the analytic g at τ + Δ and τ + Δ/2.

## 5. The checks, with pass criteria (fixed now)

Each check exits non-zero when it fails, and each has a `--mutate=` that makes it fire. If any of C1–C4, P1, P2 or Z
fails, the main run is not interpreted: it stops and the cause is found first.

| Check | What | Pass |
|---|---|---|
| C1 control | single mode M1 alone, S-A and S-B, windows W1–W3, readings R1–R6 (36 fits) | \|μ̂ − μ₁\| ≤ 1e-5 each |
| C2 control | single mode at −0.4480, same grid | \|μ̂ + 0.4480\| ≤ 1e-5 each. The answer follows the plant. |
| C3 parity | each shape's max\|s(τ+Δ/2) ± s(τ)\| (− for odd, + for even) and \|max\|s\| − 1\| | ≤ 1e-12 |
| C4 decay | the built signal's faster-mode amplitude ratio at τ_b over τ_a equals e^{(μ_k − μ₁)(τ_b − τ_a)} and is below 1 | to 1e-12 |
| P1 planted, R1 | M2 with the same shape and phase as M1 (a pure amplitude factor 1 + r(τ)), r₀ = 0.01 and 0.03, window W1. The prediction comes from separate code: μ₁ + LS slope of ln(1 + r(τ_j)) at the analytic extremum times τ_j of s₁. | \|μ̂ − pred\| ≤ 0.05\|pred − μ₁\| + 1e-5, and pred < μ₁ |
| P2 planted, R2 | same signal. pred = μ₁ + ln[(1 + r_last)/(1 + r_first)] / (τ_last − τ_first). | same tolerance |
| Z zero row | the r₀ = 0 rows of the main grid, all readings, windows, shapes and mode sets | \|μ̂ − μ₁\| ≤ 1e-5 |

1e-5 is 1/300 of the 0.003 difference being explained.

### Mutations (each must fire its named check, exit non-zero)

| `--mutate=` | Break | Fires |
|---|---|---|
| `mu_sign` | the criterion strips e^{+μτ} instead of e^{−μτ} | C1 |
| `plant_mu` | the plant uses −0.4500 | C1 |
| `coarse_peaks` | peak heights from a 0.1 grid without the parabola | C1 |
| `period_wrong` | R4 and R5 use 1.05Δ | C1 |
| `plant_even` | the odd plant shape is built even | C3 |
| `fast_grows` | the faster mode's exponent difference has the wrong sign | C4 |
| `pred_sign` | the closed form in P1 has its sign flipped | P1 |
| `r2_mid` | R2 uses the first and the middle peak | P2 |
| `amp_leak` | r₀ = 0 builds r = 0.01 | Z |

## 6. Outcome rules (fixed now)

Δμ̂ = μ̂ − μ₁. All numbers come from the log by script.

- **O, outcome.** For one (reading, window, shape family, mode set, r₀): "moves down" iff min over φ of Δμ̂ ≤ −0.003
  (some phase). "Moves down in the mean" iff the mean over the 8 phases ≤ −0.003.
- **E, explains.** The shift reaches the MGM26 window, μ̂ ∈ [−0.450, −0.446], i.e. −0.006964 ≤ Δμ̂ ≤ −0.002964.
  - E-aligned: for (reading, window, mode set), some shape family, some declared r₀ ≤ 1 and some φ reach the window.
  - E-robust: for (reading, window, mode set), some declared r₀ ≤ 1 puts the 8-phase mean of μ̂ in the window for both
    shape families.
- **Verdict on the conjecture, from W1 and the six readings, for the mode sets M2-F, M2-N, M3(−1.511039), J:**
  - A: E-robust for at least 4 of 6 readings for some mode set. Status: *numerical evidence* (synthetic) that such modes
    can explain the difference at any phase.
  - B: not A, and E-aligned for at least 1 reading for some mode set. Status: *conjecture*, still open. It holds only at an
    aligned phase. What matters is the faster modes' phase in MGM26's evolutions.
  - C: neither. Status: *numerical evidence* (synthetic) that these modes do not explain it at r₀ ≤ 1 for these shapes.
- **Also reported, not part of the verdict:** the smallest declared r₀ (log-interpolated in the grid) for which the
  best phase reaches Δμ̂ = −0.002964, per reading and mode set; the sign of the phase-mean shift; the readings that
  disagree with each other; r₀ = 3 rows; windows W2 and W3.
- **Flags.** A configuration is flagged when the peak count at μ̂ differs from the count at μ₁ (the peak set changes
  inside the search bracket and the reading's objective jumps). Flagged cells stay in the tables.

## 7. What this does not test

- MGM26's actual amplitudes, shapes or phases. Nothing here can fix the faster modes' content in their evolutions.
- A radial structure. The signal is a function of τ at one radius.
- The α rotation and the u_* fit (lines 1177 and 1200–1202), which are further ways the fitted μ can move.
- Nonlinear mixing of ψ and χ, and complex pairs other than the generic probe G.
- D = 5 modes below −1.0: none is measured at D = 5. The M3 rates are borrowed from other D, as the table says.
- Whether the real signal of M2 flips at Δ/2. Both parities are run.

## 8. Run plan

One process at a time, `nice -n 10`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`.

```
cd notes/wormhole_next
nice -n 10 ~/Source/negative-mass-venv314/bin/python d5_faster_modes.py checks      # C1–C4, P1, P2
nice -n 10 ~/Source/negative-mass-venv314/bin/python d5_faster_modes.py run         # Z, the grid, the tables
nice -n 10 ~/Source/negative-mass-venv314/bin/python d5_faster_modes.py checks --mutate=<name>   # nine mutations
```

The logs and the jsonl of every fit go to `negative-mass-raw/I37-rpi5`. The graph (fitted μ against r₀, one panel per
reading) is made from the jsonl by a script that is kept beside the raw data.

## 9. Outcome (2026-12-17)

Every number below is in `negative-mass-raw/I37-rpi5`: the declared grid in `logs/report.log` (from
`results/fits.jsonl`), the post hoc scan in `logs/scan.log` and `logs/graph.log` (from `results/scan.jsonl`), the graph in
`results/d5_faster_modes.svg`. All checks passed before the grid (`logs/checks.log`, exit 0). All nine mutations fire
(`logs/mutations_final.log`).

**Verdict B** by the rule of section 6: the best phase reaches the MGM26 window for every reading and every mode set,
and no mode set has its phase mean in the window for four or more of the six readings. Status: the conjecture stays a
**conjecture**. Two narrower statements are **numerical evidence** on the planted signals:

- A faster mode with a relative amplitude r₀ of 0.03 to 0.2 at τ = −2 moves the fitted μ to the window's upper edge at a
  favorable phase, for all six readings (table 1).
- The shift has both signs. At r₀ = 0.1, M2-F, family A, reading R2, the fitted μ over the 8 phases runs from −0.4485
  to −0.4371 around μ₁ = −0.4430, and its phase mean is −0.4430. The "inflates early peaks" of §1.4 holds for half of
  the phases. The other half push μ the opposite way by about the same amount.

Table 1. Smallest r₀ (declared grid, interpolated) at which the best of the 16 fits reaches −0.446, window W1.

| mode set | R1 | R2 | R3 | R4 | R5 | R6 |
|---|---|---|---|---|---|---|
| M2-F | 0.062 | 0.044 | 0.044 | 0.055 | 0.044 | 0.053 |
| M2-N | 0.141 | 0.045 | 0.045 | 0.162 | 0.048 | 0.172 |
| M3(−1.511039) | 0.106 | 0.052 | 0.052 | 0.093 | 0.052 | 0.096 |
| J | 0.038 | 0.027 | 0.027 | 0.035 | 0.028 | 0.035 |

Table 2. Declared grid, window W1: readings (of 6) with a fit in the window at some phase, and with the 8-phase mean
in the window for both families.

| mode set | at some phase | phase mean, both families |
|---|---|---|
| M2-F | 6 | 0 |
| M2-N | 6 | 0 |
| M3(−1.511039) | 6 | 1 (R5) |
| J | 6 | 1 (R4) |

The readings that measure the whole waveform (R4 period defect, R5 flip defect) shift μ at every phase, because the
faster mode is not periodic. The readings that measure peak heights or band amplitude (R1, R2, R3, R6) put the phase
mean in the window only near r₀ = 1, and only R6 for J (post hoc scan, table 3). The criterion as quoted asks for equal
peaks, which is the second group.

Table 3. Post hoc finer r₀ axis (51 values, ratio 1.122): r₀ range at which the 8-phase mean is in the window for both
families, window W1. The declared verdict does not use it, and no mode set has four readings in the window.

| mode set | R1 | R2 | R3 | R4 | R5 | R6 |
|---|---|---|---|---|---|---|
| M2-F | none | none | none | 0.562 to 0.631 | 0.355 to 0.447 | none |
| M2-N | none | none | none | none | none | none |
| M3(−1.511039) | none | none | none | 0.562 to 0.708 | 0.316 to 0.398 | none |
| J | none | none | none | 0.282 to 0.355 | 0.158 to 0.200 | 0.891 to 0.891 |

### Added after the grid (post hoc, not in sections 4 to 6)

- The report counts the 31 fits with no root in the bracket by side: all lie above −0.3, 26 at r₀ = 3 and 5 at r₀ = 1.
  None is in W1 for the four verdict sets. A cell with such a fit has no phase mean and does not count as in the window.
- The table of the share of the 16 fits inside the window, the finer r₀ scan (`scan`, `scanreport`) and a planted
  check of the verdict rule (`verdictcheck`: shifted copies of the grid give A, B and C as built, and with `--swap` the
  check fails).
- Window sensitivity, declared grid (`logs/report.log`, last table). Readings (of 6) with a fit in the window at some
  phase: W2 [0, 13.5] gives M2-F 6, M2-N 5, M3(−1.511039) 6, J 6. W3 [2, 13.5] gives 6, 2, 0, 6. The phase mean is in
  the window for at most 1 reading at either window. The effect needs the early echoes inside the fit window: at W3 the
  M3 mode has decayed by e^(−4.27) at τ = 2 and cannot reach the window for any r₀ ≤ 1.

### Discrepancies

- The first run of `checks` failed for R6 only (errors 1.9×10⁻⁵ to 1.2×10⁻⁴): the band edges were snapped to the 0.005
  grid. Fixed with Gauss–Legendre integration on the exact edges, tolerance unchanged (`logs/checks_dev1_R6_edges_snapped.log`).
- The repository's two statements about the other parity sector's real signal disagree (flips at Δ/2 in §1.4, a
  non-flipping shape in `mu_inf_stokes.md` 43–45 and `ghost_dd.md` 45–46). Both parities were run (M2-F, M2-N). They
  differ most in R1, R4 and R6 (table 1).
- R2 and R3 agree within 5×10⁻⁵ in 2570 of 2629 fits (97.8%), so they are one reading in practice.
- MGM26's criterion is not numeric, and its α and u_* fits are also visual. The six readings are our choices.
- No D = 5 mode below −1.0 is measured. The M3 rates are borrowed from other D.

### What would decide it

The amplitude and phase of the faster modes in the D = 5 evolution, that is, projecting the early echoes of MGM26's
ψ on the modes of the Floquet problem. Without them, the open question is whether r₀ near 0.03 to 0.2 is present, and at
which phase.

## 10. Review (coordinator, 2026-12-17)

Merged as 7e5e9a5 from `wip/i37-d5-faster-modes` bda6403: five commits under the project's usual author, three files
(this note, the script, the §1.4 update). The design commit 6eba512 precedes the script 6cf0c01 and every run.

- **Source.** The quote of section 2 equals lines 1232–1238 and 1445 of `4p1chargedcollapse_submit.tex` in RAW
  `I37-rpi5/src/eprint/`. The sha256 of the e-print archive and of the TeX file equal those in the raw README.
- **Rerun on the Mac** (`.venv`, Python run with `-I`, one thread), from this directory:

| command | exit | against RAW `I37-rpi5` |
|---|---|---|
| `d5_faster_modes.py run --out fits.jsonl` (11 s) | 0 | all 15,876 fits present; μ̂ within 7.6e-9 of `results/fits.jsonl` |
| `d5_faster_modes.py report fits.jsonl` | 0 | equal to `logs/report.log` but for its appended exit line |
| `d5_faster_modes.py checks --mutate=plant_mu` | 1 | C1 fires (μ̂ = −0.450, error −6.96e-3), as in `logs/mutations_final.log` |

- **The stored `logs/run.log` predates the final script.** It lacks the two summary lines that 6370c1f added, and prints
  nan for a cell's lowest and highest fit when any fit in the cell has no root. `logs/report.log`, from the final
  script, is the record; the verdict is the same in both.
- **Logs committed here.** Section 9 cites numbers that were only in RAW. Copies of `report.log`, `checks.log`,
  `mutations_final.log` and `scan.log` are committed beside the script as `d5_faster_modes_report.log`,
  `d5_faster_modes_checks.log`, `d5_faster_modes_mutations.log` and `d5_faster_modes_scan.log`.
- **§1.4 update** rewrapped (one short line); no wording changed. The title of bda6403 is 75 characters, over the limit.
- **Discrepancy, open:** §1.4 says the −0.950 + iω sector's real signal flips sign at Δ/2, while `mu_inf_stokes.md`
  (lines 43–45) and `ghost_dd.md` (lines 45–46) describe a shape that does not flip. This note ran both (M2-F, M2-N).
- **The authors.** Whether to raise the D = 5 difference with MGM26 stays the owner's decision. Verdict B does not change
  §1.4's statement of the difference; no contact has been made.
