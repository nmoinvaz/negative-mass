# Closing the unchecked items of the GRTeclyn review (#21)

Review base: GRTeclyn `09fbcd6` (`develop`; develop is 784 commits ahead and is not reviewed here). Pack:
`results/bondi-dipole-runaway/campaign`, read from a sparse partial clone outside this repository. Nothing from the
pack is built or run. The `.dat` files are read by `review/python/unchecked21_*.py` under `python -I`. Paper:
Shirokov–Nachevsky arXiv:2608.24577, v1 and v2 (sources and sha256 in raw `I21-rpi5/README.md`); #83 read both, see
`notes/novelty/shirokov_v2_83.md`. #19 and #20 own whether the N128 grid error depends on d (F1); not taken here.

Each item below is closed as **checked** (script and output named) or **not checkable** (reason named).

## Criteria, written before any run of the scripts

Status words: *numerical evidence* for recomputed numbers, *stated by <source>* for the paper's claims. A pass bound is
never loosened after a run. A control that fires on real data stops the work until its cause is known.

### Item 1. ψ₄ falloff (`unchecked21_psi4.py`)

Data: cell `wavezone_pair_d10_L128_N256_lev0`, `psi4_mode_l2m0.dat` and `psi4_mode_l2_all.dat`, shells R = 16, 24, 32,
40, time samples as in the files. The claims under test are *stated by* v1 §"Limits on gravitational radiation" (r^−4.8,
factor 31, 150 ≤ t ≤ 200), v2 §"Gravitational radiation" (R^−4.7, factor 30), pack `README.md` l.109–110 and l.281–283
(−4.8, factor 31) and `campaign/README.md` l.368–376 (t = 199: factor 16, r^−4.0).

- **Planted truth first.** Synthetic series c(R,t) = A(t) R^−q with q in {1, 3.76, 4.76, 6}, on the pack's radii and time
  samples, written in the file's convention (c is R·Ψ₄), then run through the same window/fit functions as the real
  data. PASS: recovered exponent within 1e-9 of the planted one with no noise (window mean, snapshot and sliding-window
  fits), and within 0.01 with 2 % multiplicative noise per sample (seeded) for the 150 ≤ t ≤ 200 window fit, for every q
  (the single-sample snapshot has a noise floor of about 0.03 at 2 % and is checked noise-free only). The fit functions
  are the only code path shared with the real run.
- **Conventions fitted**, all declared now: quantity X1 = |file| (this is R|Ψ₄|, the extraction multiplies by R), X2 =
  |file|/R (this is |Ψ₄|); ℓ=2 m=0 and the total ℓ=2 amplitude sqrt(Σ_m |c_m|²); window mean 150 ≤ t ≤ 200 then
  log–log OLS over the four shells, snapshot t = 199, and sliding 10-unit windows over 20 ≤ t ≤ 200; Re and Im parts
  separately.
- **A published number is reproduced** if some declared convention gives |p̂ − p_claimed| ≤ 0.05 (the claim carries two
  digits) or, for a factor, |ratio − claimed| ≤ 1. Reproducing means "the number is what that convention gives"; it does
  not mean the convention is the paper's.
- **Radiation test**: R|Ψ₄| must be flat across shells for an outgoing wave. The shell ratio R16/R40 of X1 is compared
  with 1 (wave) and 2.5^3.76… (near zone); the cross-correlation lag between shells must equal ΔR for a wave.
- F2 (zeroed matter term of Ψ₄, `Weyl4WithMatter.impl.hpp:123-125`) bears on the item only if the matter source on the
  R ≥ 16 shells is not negligible; judged from the phantom/canonical field amplitude on the shells where the pack
  records one (`shell_profiles.dat`), else not checkable.
- The pack's own flatness check `wavezone_std` in `psi4_directional.dat` is recomputed from `psi4_mode_l2_all.dat` with
  and without the extra factor of R that `worker.py` applies to modes that already carry R.
- **Amendment, 2026-12-17, made after the first run of the script and before any claim was judged.** (1) A claim is
  reproduced only if the stated procedure (mean over 150 ≤ t ≤ 200, then the four-shell fit) is within the bound; other
  conventions are listed as "also matched only by", because 10-unit sliding windows over 20 ≤ t ≤ 200 span exponents
  −1.5 to −5.1 and would match any number. Sliding windows used for that listing lie inside 150–200. (2) The luminosity
  comparison with L₃ is information, not a claim. (3) Exit code 3 means the script itself failed. No bound was changed.
- `--mutate=drop_r`: fit |file| × R instead (wrong convention) must make the planted check fire; `--mutate=radii`: use
  R = 14, 30, 40, 56 in the fit must make the planted check fire.

### Item 2. Quadrupole and luminosity budget (`unchecked21_psi4.py`)

- Radiated power implied by the pack if the extracted modes were radiation: for each shell, N_m(t) = ∫ c_m dt (c_m =
  R Ψ₄ of the file), L(t) = (1/16π) Σ_m |N_m(t)|². Compared with Phase 3's octupole L₃ = 24 m⁶/(35 d⁶) = 5.9e-18 at d = 10
  (`phase3/RESULTS.md` l.263) and with the README's quadrupole bound ~3.7e-17. Also `boundary_flux.dat`.
- The signal is **not radiation** if (a) R|Ψ₄| is not flat (item 1), (b) the shell lag is not ΔR, (c) the R = 16 mode
  tracks the near field of the accelerating mass quadrupole: corr(c₂₀(t), X(t)) ≥ 0.99 over 50 ≤ t ≤ 200 and c/X constant
  within 10 %, with X the midpoint drift from `sector_dynamics.dat`. Failing (c) leaves the signal unattributed and
  the report says so.
- **Planted**: c(t) = k X(t) must give corr ≥ 0.99 and constant ratio; a retarded wave c(t) = f(t − R) must give lag ΔR
  and flat R|Ψ₄|. `--mutate=shuffle` (shuffle time order of c) must make the near-field check fail.
- The t = 0 value of the modes is junk or initial-data content (the pack evolves from a constraint-solved start); it is
  reported next to the late value, not subtracted.

### Item 3. Constraint, energy-condition and curvature numbers (`unchecked21_diag.py`)

Files per cell: `constraint_norms.dat`, `energy_conditions.dat`, `curvature_invariants.dat`, `collapse_diagnostics.dat`,
`Ham_and_Mom_errors.txt`. Quoted values to recompute: v1 App. "Constraint behaviour" (solver residuals 8.6e-4 % / 8.0e-4 %
after 13 iterations; 8.7e-5 % / 5.1e-5 % after 16; t = 0 violation 2.02 → 2.00e-4 for the deep-solve twin; late-time L2(H)
1.0e-5, 6.3e-6, 5.4e-6 for the N = 128, 192, 256 ladder; min lapse 0.991, min χ 0.9889), v2 (lapse > 0.99, χ > 0.98, "the
isolated positive-mass star satisfies the NEC everywhere", solver residual near 1e-5), pack `README.md` l.128–133 (min
NEC −2.20e-4 in every phantom cell, flat; +7.5e-42 for the lone canonical star) and `campaign/README.md` (the
constraint rows). Curvature: every quoted number found by grep in v1, v2 and the READMEs.

- **A quoted number is reproduced** if rounding the recomputed value to the quoted digits gives the quoted value. Two
  units of the last digit is a "near miss", reported as a discrepancy of rounding. Anything else is a discrepancy.
- "Late-time" is not defined by the paper. Declared definitions: last row; mean over 150 ≤ t ≤ 200; maximum over
  t ≥ 10. A claim is reproduced if any one gives it, and the definition is named.
- Each quoted sign or inequality (NEC ≥ 0 for the lone canonical star; lapse, χ bounds) is checked as an inequality on
  every row, not on the extreme alone.
- `--mutate=scale_ham` (multiply the recomputed L2(H) by 1.5) and `--mutate=flip_nec` (negate the NEC column) must make
  the corresponding checks fire. Planted: a synthetic file with known min/late values, run through the same reader.

### Item 4. Merger times (`unchecked21_diag.py`)

Quoted: PP at t = 33.6 and MM at 32.8 (v1, pack README l.79–85, `campaign/README.md` l.281–344, from
`well_tracking.dat`/`track_wells.py`, PP N = 256 and MM N = 128 `_frames` only); PP10 at 34.4 and MM10 at 33.6 (v2, both
N = 128); "merge at t ≈ 35" (`campaign/README.md` l.287).

- **Estimator, fixed before looking at its outcome.** From `sector_barycenters.dat` the sector rms radius ρ(t) of a
  same-sign pair gives a pair gap g(t) = 2 sqrt(max(ρ² − ρ₀², 0)), with ρ₀(t) the rms radius of the lone-star cell of
  the same sign at the same time. The merger time is the first t ≥ 5 with g(t) ≤ 1.0. Thresholds 0.5 and 2.0 are
  sensitivity checks. Cross-check estimator: the time of the largest |d(min χ)/dt| or |d(max|K|)/dt| in
  `collapse_diagnostics.dat` over 20 ≤ t ≤ 60.
- **Reproduced** if |t_est − t_quoted| ≤ 0.5 (the diagnostics are downsampled to Δt = 0.5); **consistent** if ≤ 1.6
  (two frames of the well tracker, Δt = 0.8).
- **Calibration**: the same estimator on the two cells that have `well_tracking.dat` must give a time within 1.6 of the
  well tracker's first merged frame; if it does not, the estimator is not used for the N = 128 PP/MM cells.
- **Planted**: two Gaussian lumps closing at a known rate through the same ρ → g → t path recover the known merger time
  within 0.5. `--mutate=rho0_zero` (ρ₀ = 0) must make the planted check fire.
- A cell's separation-at-merger or time that differs between v1, v2 and the pack is reported, not reconciled.
- **Amendment, 2026-12-17, made while writing and running `unchecked21_diag.py`.**
  (1) Rows added to the Item 3 table beyond the list above, all quoted next to the listed numbers. In the first version of the
  script, before its first real-data output:  `campaign/README.md`
  l.156–159 and l.190 (the t = 0 ladder and its 1/Δx² cause), the lone-phantom t = 1000 numbers (l.60–64, l.84–90),
  v1's "peak flat to 0.3 %", "0.5 %" and "four times above the tagger threshold". Added after the first real-data output
  (the table then showed the README's two "t = 0" numbers for N = 128 differ, and v1 and v2 quote centroid bounds 9 orders
  apart): the second-row definition of "the t = 0 violation", v2's "solver residual near 1e-5" (the pack prints percent;
  the table converts), the lone-phantom peak at t = 1000, v1's same-sign centroid bound (8e-4) and v2's (4e-13, 3e-13),
  and the same-cell comparison of v2's MM10 time with the tracker. Their definitions: peak change = max |peak(t)/peak(0) − 1| over t ≤ 200 from `sector_dynamics.dat`; centroid displacement =
  max over t ≤ 200 and x, y, z of |b(t) − b(0)| from `sector_barycenters.dat`; "the t = 0 violation" = the first row of
  `constraint_norms.dat` (one step in), with the second row (t ≈ 0.5) shown as the alternative definition.
  (2) The first run of the script stopped on its own control: the planted comparator value 1.05e-5 against the quoted
  1.0e-5 is exactly half a unit of the last digit, a tie the comparator accepts (≤ 0.5 unit). The control was wrong, not
  the comparator; it now plants 1.15e-5 (near miss), 1.25e-5 (discrepancy) and 1.04e-5 (reproduced). No bound changed.
  (3) `--skip-controls` (valid only with `--mutate`) runs the real-data rows although the planted control fires, to show
  those rows fire too. (4) Calibration of the Item 4 estimator failed on both tracker cells, so by the rule above it is
  not used for the N = 128 cells; no replacement estimator was tried. The failure cause is recorded in the output.

### Item 5. GRTresna table reader (reading only; `unchecked21_reader.py`)

Four questions: units, sign convention of ε (canonical +1, phantom −1, the `exotic` flag), interpolation order, and the
behaviour beyond the table's last radius (the 1.9 % tail). Answers carry `file:line` in the pinned tree 09fbcd6 or in the
pack's `patches/*.diff`. A question is **checked** only if the line that answers it is in those files; otherwise it is
**not checkable** with the file that would answer it named. `unchecked21_reader.py` re-reads each quoted line from the
pinned git object and exits non-zero if the text is not at the quoted line. `--mutate=shift` (quote line + 1) must fail.

- **Amendment, 2026-12-17, written before the first run of `unchecked21_reader.py`.** Facts the quoted lines do not give
  are taken from the pack's data, each with a pass bound set here:
  - B1 (which reader the campaign uses): every `lump*_profile` in every cell's `grtresna_params.txt` is 3 (none 4), and
    in every lump `exotic = 1` holds exactly when `profile_path` names `qball_profile_exotic*`. PASS if both hold in all
    cells; a lump with profile 4 or a mismatch is reported as a discrepancy.
  - B2 (the tables in `stars/`): the header line `# columns: r  phi0  alpha`; `m=1.0`; the last radius is 80; the sign of
    the header `ADM_mass` follows the sector tag (`[canonical]` > 0, `[exotic]` < 0); α(0) < 1 for canonical and > 1 for
    exotic; the last row's α equals (1 − M/2r)/(1 + M/2r) with the header M within 2e-9. PASS if all six tables meet all.
  - B3 (is the last radius reached): the solve box has L = 128 (`grtresna_params.txt`), so its farthest point from a lump
    is at least L√3/2 = 110.85. PASS ("lookups beyond the table occur") if that exceeds the table's last radius.
  - B4 (what that could change): the largest |φ₀|/φ_c over r ≤ L√3 + 5 under three conceivable behaviours (clamp to the
    last row, zero, linear extension of the last two rows) is at most 1e-12. This bounds the effect; it does not show
    which behaviour the code has. A fourth behaviour (an out-of-range read) is not excluded by arithmetic.
  - B5 (linear interpolation error of the table): bound = max over intervals of h²/8 · |f''|, with f'' the second divided
    difference, relative to the local φ₀, over nodes with φ₀ ≥ 1e-6 φ_c. Planted control first: f = exp(−r²/2) on
    the same node layout; the bound must equal the measured maximum error of `numpy.interp` against the exact f within
    ±5 %. `--mutate=div2` (h²/2 instead of h²/8) must make the control fire; `--mutate=flip_sector` (swap the sign test
    in B2) must make B2 fire.

### Item 6. `phase2/mass_check` inferred items

- (a) "The paper calls these values ADM masses" is settled by #83 rows A8 and A11; cited, not redone.
- (b) "The evolved spacetime carries the true mass" (`unchecked21_tail.py`). Cell `control_lone_canonical_L64_N128_lev0`
  (and the lone phantom cell), `shell_profiles.dat` at t = 0, shells R = 8 and 16 (the star is at the box centre).
  With ψ = χ^(−1/4) (conformally flat data) and ψ(r) = a + M/(2r), the two-shell estimate M̂ = 32 (ψ(8) − ψ(16)) does not
  depend on the constant a that the finite elliptic-solve box adds. PASS "carries the true mass": |M̂ − M_true| ≤ 0.5 %
  of M_true and |M̂ − M_paper| ≥ 1.4 % of M_paper, with M_true = 0.0146265 (canonical) / 0.0145803 (phantom, as
  −M) from `phase2/mass_check`, M_paper = 0.01435 / 0.014295 (v1). Else if |M̂ − M_paper| is the smaller, FAIL. Else
  not decided. If the shells do not isolate the mass, the item is not checkable with that reason.
- **Planted**: a synthetic Schwarzschild ψ = a + M/(2r) with a box offset a ≠ 1 returns M within 1e-9 relative;
  `--mutate=one_shell` (M̂ = 2R(ψ(R) − 1), ignoring the offset) must make the planted check fire.

**Item 6(b) amendment, 2026-12-17.** Written after I had read the t = 0 canonical row (mean/min/max of χ at R = 8 and
16) and done a rough hand estimate M̂ ≈ 0.01469 (about +0.4 % from M_true), and before any script computed M̂. The
pre-written PASS/FAIL rule above is applied unchanged to M̂ from the shell means. What follows adds an error bar for
that M̂, because the shell statistics are not area means:

- The extractor (`extraction/shell.py:47-48, 101`) takes the plain mean over a 64 × 64 (θ, φ) lattice (poles included,
  so not area-weighted) of values that `yt` returns at points. The cell is uniform (`max_level = 0`, `L_full = 64`,
  `N_full = 128`, dx = 0.5) and the shell centre (32, 32, 32) is a cell corner, so lattice points fall on cell faces.
  The min/max spread of χ over a shell is 3.4e-4 at R = 8 and 8.8e-5 at R = 16 (from the t = 0 row), about 20 % and 6 %
  of the ψ difference the estimator uses. The spread is therefore not a bracket that can decide a 0.5 % band; it is read
  as sampling, not as physics.
- **Planted sampling control** (same lattice, same centre, same dx; ψ = a + M/(2r) with a ≠ 1 at the cell centres of a
  128³ grid on [0, 64]³; χ = ψ⁻⁴): three sampling models, "cell, tie up" (index = floor(x/dx)), "cell, tie down"
  (index = ceil(x/dx) − 1) and trilinear. PASS for the estimator: the planted M̂ is within 0.2 % of M under every cell
  model. If a cell model's planted bias exceeds 0.2 %, the 0.5 % band is not resolved by this estimator and the item is
  "not decided at 0.5 %", with the bias reported next to the PASS/FAIL line of the pre-written rule.
- **Is the sampling model right?** `yt` is not in the pinned tree, so what `find_field_values_at_points` returns (the
  containing cell's value, or an interpolation) is not checkable there. The data decide: the planted min/max spread of
  χ at R = 8 and R = 16 under a cell model must be within 25 % of the real t = 0 spread at both radii; trilinear gives
  a spread orders of magnitude smaller. If no cell model matches, the sampling model does not describe the data and the
  verdict is "not decided at 0.5 %".
- Reported next to the verdict, added after the first rough estimate: M̂_real against the planted M̂ at M_true and at
  M_paper under the matching cell model (a like-for-like comparison). It does not replace the pre-written rule.
- The same is run for the lone phantom cell. The phantom row is read for the first time by the script.

**Item 6(b) amendment 2, 2026-12-17.** Written after the first run of `unchecked21_tail.py`, which printed, for the lone
phantom cell, M̂ = −0.013479 (−7.6 % from M_true, so the pre-written rule gave FAIL), a real χ spread 24× the planted
one at R = 8, and "no cell model reproduces the real spread". A control fired on real data, so the work stopped for
the cause: the cell's `grtresna_params.txt` has `lump0_center = 5.0 0.0 0.0` (the cell's own comment calls it "the
off-centre star"), while the shells are centred at (32, 32, 32). The R = 8 shell then passes 3 from the star centre,
inside its matter, and a lattice mean that is not area-weighted does not return the monopole of an off-centre source.
The canonical cell has `lump0_center = 0 0 0` and its planted spread matched the real one within 9–13 %. Rules applied
from here, fixed before the next run:

- A shell pair isolates the mass only if the star sits at the shell centre (`lump0_center` of the cell's
  `grtresna_params.txt` is zero). Otherwise the pre-written clause applies: not checkable, with that reason. The
  phantom M̂ is still printed as information, with a point-mass-at-offset planted value for scale, and no verdict rule
  is applied to it. The pack has no concentric lone phantom cell.
- For the concentric canonical cell the verdict has three parts, none replaced by another: the pre-written rule (PASS /
  FAIL / not decided); the amendment's bias bound (planted bias ≤ 0.2 % under both cell models, else "not decided at
  0.5 %"); and the like-for-like comparison: the real M̂ is within 0.2 % of M_true of the planted M̂ at M_true under
  both cell models, and farther from the planted M̂ at M_paper. The 0.2 % in the last rule reuses the amendment's bound
  and was not tuned to the data.
- Each mutation names the check it must flip: `one_shell` and `swap_shells` the planted offset recovery, `swap_ref`
  the planted classifier, `coarse_dx` the spread match, `bump16` (the real outer-shell mean raised by 1e-4) the
  pre-written verdict and the like-for-like check. The baseline already has an unmet check (the bias bound), so a
  mutation counts as fired only if its named check flips.

### Develop

For each item the files and data it uses are listed with `git diff --stat 09fbcd6 origin/develop -- <paths>`. The new
code is not reviewed.

Develop is `62e84491` (`origin/develop`). Record: `unchecked21_develop.py`, run from `review/python` as
`python -I unchecked21_develop.py --materialize=$DEVPACK` (any empty directory), output in `unchecked21_develop_output.txt`.
It reads git objects only. It matches each old cell to a develop cell by parameters (L, N, lump centres, exotic flags,
omega to 1e-6, amplitude to 1e-4 relative), never by name. Two controls run first: every cell matches itself, and a
copy with omega + 3e-6 matches no cell (met). `--mutate=loose_tol` and `--mutate=id_only` both fire the second control
(exit 1; `unchecked21_develop_mutations.txt`). The script is a record, not a check, so it exits 0 whatever it finds.

Whole tree, `git diff -M --name-status 09fbcd6 origin/develop`: 3290 added, 1773 deleted, 351 modified, 632 renamed.
Every old campaign cell folder is deleted or moved. The pack now has 18 cells in six numbered folders (`02_lone_star`,
`03_same_sign`, `04_runaway`, `05_separation`, `06_mass`, `09_convergence`) against 34 flat cells. 12 old cells have a
develop cell with the same parameters and 22 do not (no develop cell with the same L, N, lumps, omega and amplitude).

| Item | Inputs at 09fbcd6 | In develop |
|---|---|---|
| 1, 2 | cell `wavezone_pair_d10_L128_N256_lev0`; `Weyl4.hpp`, `Weyl4.impl.hpp`, `Weyl4WithMatter.hpp` | the cell matches `04_runaway/PM10_L128_N256`; every line of its `psi4_*.dat` differs (median column change 0.68 for `psi4_mode_l2_all.dat`, 0.55 for `psi4_mode_l2m0.dat`, same 252 time rows); `Weyl4.hpp` 8, `Weyl4.impl.hpp` 8, `Weyl4WithMatter.hpp` 23 lines changed (13 files under `Source/CCZ4` and `Source/Matter`, +333 −326) |
| 3, 4 | the 34 flat cells (reference cell `runaway_pair_d10_L64_N128_lev0`); `campaign/README.md`, `README.md` | the reference cell has no develop match. Matched cells were rerun: first-row `L2_Ham` 6.93e-4 → 1.64e-5 (lone canonical), 1.41e-3 → 3.29e-5 (PP10); first-row `min_rho_req` −2.35e-4 → −2.69e-6 and −5.93e-4 → −5.82e-6; the wave-zone cell's `constraint_norms.dat` has 19 columns, was 17; `campaign/README.md` −561 lines, `README.md` −462 lines, `LAUNCH.md`, `MATTER_MODEL.md`, `runs_registry.tsv`, `trust_windows.tsv` changed or new |
| 5 | `patches/grtresna-matter.diff` and two wrapper patches; wrapper `grtresna/` | the three patches are unchanged; a fourth, `grtresna-solve-matches-painter.diff` (385 lines), is new and not read; `grtresna/` and `profiles/*_ode.py` moved to `grteclyn_workflows/grtresna/` and `packages/stationary/` (mostly 100 % renames); `grtresna_params.txt` gains `psi_robin_boundary = 0`; lone canonical omega 0.7499946564 → 0.7499946471 |
| 6 | `shell.py` (l.47, 48, 84, 101), `driver.py` l.86, `worker.py`; lone-star `shell_profiles.dat` | `shell.py` moved unchanged (R100) to `grteclyn_workflows/postprocessing/extraction/`; `driver.py` (R099) and `worker.py` (R098) differ only in import lines; the lone canonical cell matches `02_lone_star/P_L64_N128` and its two-shell M̂ at t = 0 is 0.0146860 against 0.0146871 (−0.0076 %) |

Two scripts were rerun on develop's data for the cells that have a match, with `unchecked21_develop.py --materialize`
writing develop's cell files under the old cell names (information only; the review base stays 09fbcd6):

- `python -I unchecked21_psi4.py --pack $DEVPACK --out $DEVPACK/out`, exit 2, output `unchecked21_psi4_develop_output.txt`,
  all 28 planted controls pass. On develop's `04_runaway/PM10_L128_N256` the stated procedure gives 4.697 (total ℓ = 2),
  4.700 (m = 0), factor 29.5 to 29.7. v1's r^−4.8 and factor 31 are not reproduced and v2's R^−4.7 and factor 30 are.
  The radiation test gives the same verdict (flat: max/min 29.7; lags −3.6, −5.6, −7.6 against 8, 16, 24; near-field
  criterion (c) not met). The campaign README's t = 199 table is not reproduced (worst deviation 0.17, factor 13.2).
- `python -I unchecked21_diag.py --pack $DEVROOT --out $DEVROOT/out` (`$DEVROOT/campaign` a link to `$DEVPACK`), exit 3:
  the reference cell is not in develop under any name (script failure, `FileNotFoundError`). Items 3 and 4 are not rerun.

## Results (2026-12-17)

Exit codes: 0 all met, 1 a planted control, quoted line or named mutation fired, 2 controls pass and a claim is not met,
3 script failure. Status words as above. Every error figure below is a spread over declared fit choices or a
recomputation from the pack's files; none is a statistical error.

| Item | Closed as | Script, output | Exit |
|---|---|---|---|
| 1 ψ₄ falloff | checked | `unchecked21_psi4.py`, `_output.txt` | 2 |
| 2 quadrupole / luminosity budget | checked | `unchecked21_psi4.py`, `_output.txt` | 2 |
| 3 constraint, NEC, curvature numbers | checked, 3 parts not checkable | `unchecked21_diag.py`, `_output.txt` | 2 |
| 4 merger times | tracker checked; independent estimator not checkable | `unchecked21_diag.py`, `_output.txt` | 2 |
| 5 GRTresna table reader | checked for what the patch shows; the C++ reader body not checkable | `unchecked21_reader.py`, `_output.txt` | 0 |
| 6a "paper calls these ADM masses" | settled by #83 (A8, A11), cited | none | n/a |
| 6b "evolved spacetime carries the true mass" | checked (concentric canonical star); phantom not checkable | `unchecked21_tail.py`, `_output.txt` | 2 |

### Item 1 and 2 (numerical evidence)

- The pack's Ψ₄ falls as r^−4.76 on 150 ≤ t ≤ 200 (m = 0 4.764, total ℓ = 2 4.758) with R16/R40 of R|Ψ₄| = 31.2 to 31.5.
  That is v1's r^−4.8 and factor 31, and the pack README l.109, l.281–282. v2's R^−4.7 and factor 30 are not reproduced
  on this cell (spread over the declared conventions 4.72 to 5.02, a spread over fit choices).
- The exponent is not settled: sliding 10-unit exponents of the m = 0 mode run from −4.42 (t = 90 to 100) to −4.78 (t = 190 to 200), and
  the local exponent between neighbouring shells is 4.84, 4.71, 4.66 (a pure ℓ = 2 Coulomb field outside its source
  gives 5).
- The extracted ℓ = 2 signal at R = 16 to 40 is not an outgoing wave: R|Ψ₄| is not flat (max/min 31.5 against 1), and the
  best shell delays are −5.2, −9.6, −13.2 against ΔR = 8, 16, 24. The near-field attribution (c) is not met either (corr
  0.9998 at R = 16, but c/X varies by 0.41 against the 0.10 bound), so the signal stays unattributed.
- Read as radiation the R = 16 modes would carry 0.21 of the pair's mass-energy by t = 200, at 8.2e7 times the octupole
  budget L₃ = 5.9e-18, and the power differs by a factor 799 between R = 16 and 40. These are not luminosities.
  `boundary_flux.dat` is 9.6e-10 at most, integral 3.0e-8 over the run.
- The campaign README's t = 199 rows are shifted by one power of R: its "psi4" row is |file| = R|Ψ₄|, its "r·psi4" row
  is R|file| = R²|Ψ₄|. The "r^−4.0" is the exponent of R|Ψ₄|, so Ψ₄ ~ r^−5.01 at t = 199 (single snapshot), and the factor 16
  is R²|Ψ₄|; R|Ψ₄| falls by 40.4 at that instant.
- `wavezone_std` (col. 6 of `psi4_directional.dat`) is the flatness of R²|Ψ₄| (deviation from my recomputation 4.4e-16),
  not of R|Ψ₄| (0.71). A perfect outgoing wave reads 0.32 on it, not 0, so it cannot show a wave.
- F2's zeroed matter term does not bear on R ≥ 16: a Yukawa-tail model (not a pack measurement; the pack records no
  field on the shells) puts the field on the R = 16 shell at 5.1e-4 of the peak and its energy density at 2.6e-7 of the
  central value.
- Not checked: whether the paper's Ψ₄ is the same quantity as the file's (the extraction is read, not run).

### Item 3 and 4 (numerical evidence; exit 2)

- Reproduced to the quoted digits: solver residuals (Ham 8.62e-4 %, Mom 8.0e-4 % at N = 128; 8.7e-5 %, 5.1e-5 % at
  N = 256), deep solve 1.94e-4 %, t = 0 first row 2.0225e-4 and 1.9991e-4, late-time L2(H) at all three N, lapse and χ
  minima, NEC −2.19e-4 at the reference cell and 7.5e-42 for the lone canonical star, lone phantom to t = 1000 (χ,
  L2(H) 7.5e-4 → 1.7e-5), merger times 33.6 (PP, N = 256) and 32.8 (MM, N = 128) and their 2.4 % difference (2.38 %).
- 6 discrepancies: (1) the campaign README's "t = 0" ladder 1.1e-4, 1.5e-4, 1.8e-4 is the second row (t ≈ 0.5), not the
  first (2.0e-4, 3.7e-4, 5.6e-4). (2) "NEC −2.20e-4 in every phantom cell" is false for 9 of 26 phantom cells (−5.1e-4 to −5.3e-4
  for the three MM cells, −1.9e-4 to −2.4e-4 for the others). (3) the phantom peak change over t ≤ 200 is 0.389 %, against "0.3 %". (4) the tagger
  margin is 1.80, not "four times". (5) v2's PP10 and MM10 merger times 34.4 and 33.6 are one tracker step (0.8) above
  the tracker's 33.6 and 32.8, and v2 states both at N = 128 while the PP tracker cell is N = 256. (6) v2's same-sign
  centroid displacement 4e-13 and 3e-13 against the pack's 5.8e-4 to 7.8e-4 (v1's "below 8e-4" is met on every grid).
- 1 near miss: "44-fold" is 43.4. Not reproduced and not a number: README "scales as 1/dx²" (slopes 1.48 and 0.76 over
  N = 128 to 256).
- Not checkable here (3): v2's regional constraint norms (the pack holds whole-domain norms only); v2's M-t1000 (+0.11 %)
  and PM10-rec at N = 192 (not in the pack; the N = 128 lone phantom changes by −5.39 %); an independent merger-time
  estimator (calibration against the tracker failed: it never crosses a threshold, so it is not used).
- No curvature number is quoted anywhere in the four texts, so there is nothing to compare for `curvature_invariants.dat`.

### Item 5 (checked in part, exit 0)

- From the patch: the 1D table reader interpolates linearly (`diff:29`, `BosonStarParams.hpp:204`); the 2D reader is
  bilinear (`diff:136`, formula `diff:163-164`) and returns 0 outside the table (`diff:137, 144-146`); `exotic` is read
  at `diff:216`; Π = −(ω_k/α_k)φ at `diff:261` and `diff:246`. B1 to B4 met; mutations `shift`, `div2`, `flip_sector` fire.
- The effect of table interpolation is bounded at 2.3e-4 to 3.1e-4 relative, in the tail only (B5, numerical evidence).
- Not checkable: the C++ reader body (not in the pinned tree or the pack), its behavior past the last row, the `exotic`
  use in the solve, `lump_alpha` and the rescale, and whether GRTresna re-solves ψ. The pack pins no GRTresna commit.
  Under clamp, zero or linear extension beyond the table the effect is at most 2.6e-22 relative.

### Item 6 (numerical evidence)

- 6a: #83 A8 and A11 settle it. The paper's §III.1 and Fig. 2 call 0.014350 and −0.014295 "ADM masses"; the rule that
  produced them (mass enclosed at φ = 5 % of φ_c) is in the author's code only. Not re-derived here.
- 6b, canonical lone star (`control_lone_canonical_L64_N128_lev0`, concentric): the two-shell estimator M̂ =
  32(ψ(8) − ψ(16)) gives +0.0146871 at t = 0. That is +0.414 % from M_true = 0.0146265 and +2.349 % from M_paper = 0.0143500.
  Pre-written rule (within 0.5 % of M_true, outside 1.4 % of M_paper): PASS. The planted sampling control through the
  same lattice shows the estimator's own bias is +0.36 to +0.39 %, over the 0.2 % bound written in the amendment, so
  by the amendment the verdict is "not decided at 0.5 %". The like-for-like comparison is met: the real M̂ is within
  +0.025 % / +0.050 % of the planted M̂ at M_true and 1.96 % from the planted M̂ at M_paper. The evolved star at t = 0
  carries the true mass (numerical evidence; the comparison is post hoc and disclosed in the amendment). M̂(t) drifts
  from +0.01469 at t = 0 to +0.01512 at t = 200 (gauge dependent, information only).
- 6b, lone phantom: `lump0_center = 5 0 0`, so concentric shells do not measure its mass. Not checkable. As information,
  the point-mass-at-offset prediction at M_true is −0.0134853 against the real M̂ −0.0134793 (−0.042 % of M_true);
  at M_paper it is −0.0132210 (+1.807 % of M_paper). The pack has no concentric lone phantom cell.
- Develop's lone canonical cell gives M̂ = 0.0146860 (−0.0076 %), so the 6b result holds there.

## Review (coordinator, 2026-12-17)

Scope: 16 files, all named by the task. Merged into main as 77bd2ae. The commit titles follow the conventional style.

Rerun on the Mac from `review/python/` (`.venv/bin/python -I`, Python 3.14, `OMP_NUM_THREADS=1`, `nice -n 10`). The data
come from a sparse partial clone of GRTeclyn at 09fbcd6, holding only the wave-zone cell:

| Command | Exit | Against `unchecked21_psi4_output.txt` |
|---|---|---|
| `unchecked21_psi4.py --pack <clone>/results/bondi-dipole-runaway/campaign` | 2 | equal except three planted "max dev" values (8.9e-16 vs 1.3e-15, 3.6e-15 vs 4.4e-15, 6.2e-15 vs 7.1e-15) |
| the same with `--mutate=shuffle` | 1 | fires |

Every real-data line is equal, so F10 stands on a second machine. The other scripts were not rerun.

Notes:
- 6(b) checks the t = 0 slice, which is the constraint-solved initial data. So "the evolved star carries the true mass"
  holds for that slice. M̂(t) at later times is gauge dependent and decides nothing.
- The 6(b) planted bias (+0.36 to +0.39 %) exceeds the bound set in advance. The verdict therefore rests on the
  like-for-like comparison, which was added after a rough hand estimate. The report discloses both, and the result is
  numerical evidence.
- The phantom 6(b) run fired a control on real data. The runner stopped and found the cause (the lump sits off-centre
  at +5) before going on. That is the rule working.
- Nothing outside `review/` cites the pack's Ψ₄ as a radiation bound or quotes its 09fbcd6 constraint numbers, so F10
  and F14 change no claim in the papers or RESULTS. Paper II's mass paragraph (l.98–101) agrees with 6(a) and 6(b).
