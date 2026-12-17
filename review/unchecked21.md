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
