# The expanding throat's exponent off the mirror symmetry (#281)

Driver: `asym_throat.py` (to be committed with the results), output of record `asym_throat_output.txt`. Raw output: negative-mass-raw `I281-dh170`. The evolution is
`dn.py` (`ellis_rays`, `row_step`) read through #225's throat locus (`throat_locus.py`), with the estimators of #230 (`throat_scaling.py`); all imported unchanged.
Status words as in AGENTS.md. No sentence here says a result is new.

## 0. Design (written and pushed before any run of record)

### 0.1 Question and prediction

#230 found, for the mirror-symmetric expanding throat, the closed form r^n = X⁺ + X⁻, φ = A arcsin((X⁺ − X⁻)/(X⁺ + X⁻)), e^f = C (X⁺X⁻)^{A²}((X⁺ + X⁻)/2)^{(n−1)/n − A²}
(n = D − 2), with H = k/(τ_s − τ), k = 2/(nA² − n − 1) and |ρ|/H² = c = n²A²/2 on the diagonal. #280 (`h1_amplitude.md`, §2 L3 and §6 item 5) derives, *conditional* on
(AF), (SP), (GR) at each edge, and with k and c from A *conditional* on (DC), that data with end values φ_R ≠ −φ_L give

φ = (φ_R + φ_L)/2 + ((φ_R − φ_L)/π) arcsin ξ,  so A = (φ_R − φ_L)/π plus a constant offset φ₀ = (φ_R + φ_L)/2.

(E3), the constraints and the metric equations contain φ only through its derivatives, so a constant offset is a symmetry (r and f do not change), and k and c depend on A alone.
This note tests that on one-sided data. For an Ellis tail with a step added to each end, φ_R = φ_∞ + b_R and φ_L = −φ_∞ − b_L (φ_∞ = (π/2)√(n/(n−1))), so

| quantity | prediction |
|---|---|
| A | (2/π)φ_∞ + (b_R + b_L)/π, the total step |
| offset φ₀ | (b_R − b_L)/2 |
| k | 2/(nA² − n − 1) |
| c on the diagonal | n²A²/2 |
| c at the throat locus (drift v) | (n²A²/2)(1 − v²) |
| φ at the locus, late | φ₀ + A arcsin v |

**The drift factor.** The locus of #225 (the minimum of r on a slice t = const) is not on the diagonal when b_R ≠ b_L: the dev runs measure a constant drift v = dl/dt ≠ 0 (v = −0.365 for D = 4, (0.4, 0)).
CF5 (sympy, below) shows that on the closed form an observer along u/v = m (u, v the closed-form null coordinates X⁺, X⁻) has the same k and c = (n²A²/2)(1 − ν²), ν = (m − 1)/(m + 1). That the
locus drift v equals ν is **not derived** here: it follows if the run's gauge maps P^±(x^±) are power laws of one exponent, which the dev runs support (below) and the checks PHI and JTC test. The prediction of c uses the measured v of the locus, so it tests the c formula and
the locus drift jointly with the amplitude; PHI reads the same v against the field.

**A gap in #280's form.** #280 builds u = P(x⁺), v = P(x⁻) with one P read off the diagonal. For one-sided data the dev runs show P⁺ ≠ P⁻ (the locus is off the diagonal; #230's spatial test, with one P, does not apply).
(E3) keeps its form under x^± → u(x⁺), v(x⁻) (#280 §2), so the closed form can hold in u = P⁺(x⁺), v = P⁻(x⁻) with two functions; L5 and L6 of #280 were written for one P and were not redone for two. SEP below tests the two-function form on the data.

**What is to be told apart.** A set by one end only: A_R = (2/π)(φ_∞ + b_R) (and A_L = (2/π)(φ_∞ + b_L) by parity), against the total step. For members with b_R ≠ b_L the two give k, c
that differ by the amounts in 0.2.

### 0.2 The data and the members

One-sided data: `dn.ellis_rays(n, N, h, pulses=p, symmetric=False)`, p = the S pulse of #230 (A = 0.05, centre 3, width 0.5, field 0, +A on the + ray, −A on the − ray), plus a `dphi` pulse of the
same centre and width on the + ray alone with amplitude b_R/(½√π), and on the − ray alone with amplitude −b_L/(½√π). The constraint is solved for the total, as in #230. For b_R = b_L = b it is bitwise the data of
`throat_scaling.jump_data(n, h, X, b)` (verified in dev; PL2 below checks it in the run). b_R raises φ_R = +φ_∞ + b_R; b_L raises |φ_L| (φ_L = −φ_∞ − b_L).

Members (predictions from the formulas of 0.1, before any run of record; c₀ = n²A²/2; "R-only" is A_R, "L-only" is A_L; Δk is the alternative's k over the prediction's, minus 1):

| id | D | (b_R, b_L) | total | φ₀ | A | k | c₀ | k, R-only (Δk) | k, L-only (Δk) | h | X | why |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| M0 | 4 | (0.2, 0.2) | 0.4 | 0 | 1.54154 | 1.14111 | 4.75268 | same | same | 0.02, 0.01 | 400 | mirror reference at the production X, for the splits of the same total |
| M1 | 4 | (0.4, 0) | 0.4 | 0.2 | 1.54154 | 1.14111 | 4.75268 | 0.77815 (−31.8%) | 2.00000 (+75.3%) | 0.02, 0.01 | 400 | one end only |
| M2 | 4 | (0, 0.4) | 0.4 | −0.2 | 1.54154 | 1.14111 | 4.75268 | 2.00000 (+75.3%) | 0.77815 (−31.8%) | 0.02, 0.01 | 400 | parity partner of M1: k equal, v and φ₀ change sign |
| M3 | 4 | (0.3, 0.1) | 0.4 | 0.1 | 1.54154 | 1.14111 | 4.75268 | 0.92879 (−18.6%) | 1.46174 (+28.1%) | 0.02, 0.01 | 400 | unequal nonzero shifts |
| M4 | 4 | (0.5, −0.1) | 0.4 | 0.3 | 1.54154 | 1.14111 | 4.75268 | 0.66594 (−41.6%) | 3.08652 (+170.5%) | 0.02, 0.01 | 400 | largest drift (|v| ≈ 0.50 in dev): the hardest for the locus reader; the pilot |
| M5 | 4 | (0.2, 0) | 0.2 | 0.1 | 1.47788 | 1.46174 | 4.36823 | 1.14111 (−21.9%) | 2.00000 (+36.8%) | 0.02, 0.01 | 400 | a smaller total |
| M6 | 4 | (0.2, −0.2) | 0 | 0.2 | 1.41421 | 2.00000 | 4.00000 | 1.14111 (−42.9%) | 6.40677 (+220.3%) | 0.02, 0.01 | 400 | zero total with an offset: k is the Ellis value |
| M7 | 4 | (0.05, −0.15) | −0.1 | 0.1 | 1.38238 | 2.43320 | 3.82196 | 1.69192 (−30.5%) | 4.18368 (+71.9%) | 0.02, 0.01 | 400 | a negative total (#230's D = 4 mirror collapses at total ≤ −0.2; this member did not in dev) |
| M8 | 5 | (0.4, 0) | 0.4 | 0.2 | 1.35207 | 1.34746 | 8.22641 | 0.77948 (−42.2%) | 4.00000 (+196.9%) | 0.01, 0.005 | 200 | one end, D = 5 |
| M9 | 5 | (0.3, 0.1) | 0.4 | 0.1 | 1.35207 | 1.34746 | 8.22641 | 0.99360 (−26.3%) | 2.04087 (+51.5%) | 0.01, 0.005 | 200 | split independence at D = 5 (same total as M8) |
| M10 | 5 | (0.3, −0.05) | 0.25 | 0.175 | 1.30432 | 1.81197 | 7.65566 | 0.99360 (−45.2%) | 7.43134 (+310.1%) | 0.01, 0.005 | 200 | an offset and a smaller total |
| M11 | 6 | (0.3, 0) | 0.3 | 0.15 | 1.25019 | 1.59753 | 12.50387 | 0.89147 (−44.2%) | 6.00000 (+275.6%) | 0.012, 0.006 | 200 | one end, D = 6 |
| M12 | 6 | (0.2, 0.1) | 0.3 | 0.05 | 1.25019 | 1.59753 | 12.50387 | 1.27037 (−20.5%) | 2.13304 (+33.5%) | 0.012, 0.006 | 200 | split independence at D = 6 (same total as M11) |
| M13 | 6 | (0.3, −0.05) | 0.25 | 0.175 | 1.23428 | 1.82854 | 12.18754 | 0.89147 (−51.2%) | 46.14 (+2422%) | 0.012, 0.006 | 200 | an offset at D = 6; A_L is near the critical nA² = n + 1 |

Why these: M1 to M4 share the total 0.4 with the mirror M0, so equal k and c (SPL) say that the split does not matter; M1 and M2 are parity partners (PAR); M3 and M4 have two nonzero shifts of different size, M4 with a negative b_L;
M5 to M7 move the total across 0.4, 0.2, 0, −0.1 (k from 1.14 to 2.43) with b_R ≠ b_L throughout; M8 to M13 repeat one-sided, split and offset members at D = 5 and 6. Every member's R-only and L-only
alternatives differ from the prediction in k by 18% to 2400% and in c by 5% to 26% (R-only), against bars of 1e-3, so the bars separate them by a factor of at least 180 (k) and 50 (c). M0 has no alternative to reject.
Members that collapse (a trapped region) are reported as such, gate nothing, and are not replaced.

### 0.3 The reader (unchanged estimators, stated before the runs)

- **Locus series.** `throat_locus.sweep(d, rect=True, stop=False, prof_s=...)` then `locus_series` and `locus_observer`, #225's observer on the locus, unchanged: H = d ln r/dτ, ρ = g²((1 + v²)T_tt + 2vT_tl), drift v = dl/dt.
  The last 2 points of the series are dropped (np.gradient's one-sided end), after the rectangle-edge slices that `sweep` already excludes. Without this the last point has k_loc ≈ 2.3 and `k_inf` goes to its bound
  (dev: D = 4 (0.2, 0), k_inf 1.58226 → 1.46148 on dropping 2). This is a reader choice stated now; it is `--mutate=no_last2`.
- **k.** `throat_scaling.k_inf(r, k_loc)`: #230's single power law k_loc = k − a r^{−g} on the last e-fold of r, g ∈ [0.05, 12] (JTK). Reported, not gated: `fit_k` (the τ_s fit), the last k_loc.
- **c.** `throat_scaling.c_at(r, ρ, H, 50)` with the prediction (n²A²/2)(1 − v²) at that point, v the locus drift there (JTC, #230's read at r = 50a); and `limit_fit` of c/(1 − v²) over the last e-fold against n²A²/2 (JTCX, #280's gated post hoc read).
  c at r = 0.8 r_end is reported. JTC's slow approach at large A² (#230 and #280: one member missed at 1.06e-3) is expected again at the large-drift members (dev, D = 4 (0.4, 0): −1.5e-3 at r = 50 and −2.1e-4 at r = 138, `dev/d4_a.log`; M4 at X = 100: −3.0e-3 and k_inf +1.8% with g at its bound, `dev/d9_0.5_-0.1.log`,
  so M4 may miss JTK and JTC at X = 400 too; it is run and reported either way). D = 4 (0.4, 0) at X = 400: k_inf +7.4e-5, c at r = 50 −1.5e-3 (`dev/d8_a.log`).
- **Spatial test (SEP), adapted to an offset field and two gauge maps.** #230's test reads P = r_diag^n/2 on the diagonal and needs P⁺ = P⁻, which one-sided data do not have. Parameter-free instead: given A and φ₀, put on a slice
  s (node c: x⁺ = c h, x⁻ = (s − c) h) P⁺ = (r^n/2)(1 + sin((φ − φ₀)/A)) and P⁻ = (r^n/2)(1 − sin((φ − φ₀)/A)). If the closed form holds with r^n = P⁺ + P⁻ and (φ − φ₀)/A = arcsin((P⁺ − P⁻)/(P⁺ + P⁻)), P⁺ is a function of x⁺ alone
  and P⁻ of x⁻ alone. SEP compares P⁺ at the same node c on two slices s₁ < s₂, and P⁻ at the same x⁻ (c₁ = s₁ − j, c₂ = s₂ − j), over nodes with x⁺ and x⁻ ≥ 20 on live cells, as max |ΔP|/(mean r^n) over the 6 pairs of the 4 stored slices
  s h = 0.7, 0.9, 1.1, 1.3 X (inside the rectangle). Bar 1e-3 (#230's `r_rel`).
  Dev: true members 4e-6 to 6.2e-4 (D = 4 at h = 0.02, X = 100 and 400; D = 5; D = 6), the mutations below 7.3e-3 and up (0.6).
- **Field at the locus (PHI).** φ at the locus end against φ₀ + A arcsin v with the measured drift v, absolute bar 1e-2 (#230's `phi_abs`). Dev: 1e-3.
- **Two h (HH).** Every member runs at two h (the second half the first); k_inf at the two must agree to 1e-3 (relative) and each is read against the prediction.

### 0.4 Planted controls (through the same locus code, run before the members)

- **CF5** (sympy, shares nothing with `dn.py`): on the closed form, along u = m v for symbolic m, with the observer's proper time dτ = √(2m) e^{−f/2} ds, H = (m r_u + r_v)/(r dτ/ds) and ρ = −e^f(m²φ_u² + φ_v²)/(2m), k = 2/(nA² − n − 1) and c = (n²A²/2)(1 − ν²), ν = (m − 1)/(m + 1), residual 0 for n = 2 to 6. (Dev: n = 2, 3, 4 zero.)
- **PL1.** #230's own planted jump member, D = 4, mirror b = 0.2 (h = 0.02, X = 100), run through `sweep` and the locus reader here; its k_inf must equal the stored `throat_scaling.summarize` value of `I230-dh610/runs/D4_S_b+0.2_h0.02_X100.npz`
  (1.141108050) to 1e-4 (relative). (Dev: 1.14111, a difference of about 2e-6; the two read different observers, diagonal and locus, over different ranges of r.)
- **PL2.** The same member written as one-sided data, (b_R, b_L) = (0.2, 0.2) through the builder of 0.2: the ray arrays equal `jump_data`'s exactly (max |ΔS| = 0), and the locus k_inf equals PL1's to 1e-12.
- **PL3.** SEP on the exact closed form (n = 2, A = 1.54154, φ₀ = 0.2) sampled on slices with P⁺ = 0.8 x⁺², P⁻ = 1.3 x⁻² (so P⁺ ≠ P⁻): the deviation must be ≤ 1e-10; with the offset left out, or with A_R, it must exceed 1e-3.
  The same code path as the members' SEP. PL3b, which must fire: P⁺ = 0.8 x⁺² + 0.002 x⁺x⁻ (P⁺ depends on x⁻ too); the deviation must exceed 1e-3.
- The estimator's own planted controls (`throat_scaling.py`'s PF, PX) are not repeated.

### 0.5 Checks and bars

| id | what | bar |
|---|---|---|
| CF5 | symbolic: k, and c with the drift factor, on the closed form along u/v = m | residual 0 |
| PL1, PL2, PL3, PL3b | the planted controls of 0.4 | 1e-4, 1e-12, 1e-10, fires above 1e-3 |
| JTK | k_inf of every member, at both h, against 2/(nA² − n − 1) with A the total step | 1e-3 (relative, #230's) |
| ALT | k_inf of every member with b_R ≠ b_L is closer to the total-step k than to the R-only and the L-only k | verdict |
| JTC | c at r = 50a (0.8 r_end if the run stops short) against (n²A²/2)(1 − v²) | 1e-3 (relative, #230's) |
| JTCX | c/(1 − v²) extrapolated against n²A²/2 | 1e-3 |
| HH | k_inf at the two h of each member | 1e-3 (relative) |
| SPL | k_inf of M0 to M4 at each h (the same total 0.4), and of M8, M9; of M11, M12: max − min over the group | 1e-3 (relative) |
| PAR | M1 and M2: k_inf equal, v and φ at the end of opposite sign | 1e-4 (relative); |v₁ + v₂| ≤ 1e-3 |
| SEP | the separability test of 0.3 on every member, at each h | 1e-3 |
| PHI | φ at the locus end against φ₀ + A arcsin v | 1e-2 (absolute) |

JTC is not expected to pass for every member (above); a miss is reported with its JTCX, not hidden. Error bars: JTK's tolerance is a bar on the single-power extrapolation's difference from the prediction, not an uncertainty of k;
HH is the discretization spread (two h); SPL and PAR compare members to one another.

### 0.6 Mutations (`--mutate=NAME` on every command), with the effects computed before they are declared

| mutation | what it changes | computed effect (formulas of 0.1 and 0.2, and the dev logs `dev/` in the raw folder) | fires |
|---|---|---|---|
| `A_one_end` | the predictions use A_R = (2/π)(φ_∞ + b_R) | k off by −18.6% to −51.2% (table 0.2), c by +5.2% to +26.3%; SEP 7.3e-3 or more, PHI by ΔA·arcsin v (M1: 4.8e-2; D = 6 (0.3, 0): 5.6e-3, below the bar) | JTK, JTCX, ALT and SEP on every member with b_R ≠ b_L; JTC likewise; PHI where ΔA arcsin v > 1e-2; none on M0 |
| `offset_in` | φ₀ = 0 in SEP and PHI | SEP 1.3e-2 or more (dev), PHI by \|φ₀\| = 0.05 to 0.3 | SEP and PHI on every member with b_R ≠ b_L; PL3; none on M0 |
| `mirror` | the data are built with b_L := b_R (the member's own prediction kept) | the data's A is A_R: the effects of `A_one_end` on k, c, SEP and PHI, from the run | JTK, JTC, JTCX, ALT, SEP (and PHI where above) on every member with b_R ≠ b_L; none on M0 |
| `c_no_drift` | c predicted as n²A²/2, without (1 − v²); the same in CF5's claim | c by 1/(1 − v²) − 1: 0.9% (M7) to 33% (M4, v = −0.50); 0.35% at D = 6 | JTC and JTCX on every member with \|v\| > 0.032; CF5; none on M0 |
| `no_last2` | the reader keeps the last 2 locus points | dev, (0.2, 0): k_inf +8.3% | JTK on the members of the reduced suite (confirmed by the computed set in addendum 1) |
| `pl_b` | PL1's run uses b = 0.19 | k +2.2% | PL1 |
| `pl_split` | PL2's one-sided member uses (0.21, 0.19) | the ray arrays differ | PL2 |

The reduced mutation suite runs D = 4, h = 0.02, X = 100 with the planted member and M1, M6 (and their `mirror` data); the fire sets it computes are recorded as addendum 1 before the runs of record. A mutation that does not fire its declared checks, or fires a check outside them, stops the work.

### 0.7 Runs, resources, the pilot

Predicted costs (`sweep` is ∝ N², N = X/h; dev: D = 4 at X = 400, h = 0.02, 230 s at load 8; D = 5, h = 0.01, X = 100, 74 s; D = 6, h = 0.012, X = 100, 69 s):

| D | runs | each at h, h/2 | total CPU |
|---|---|---|---|
| 4 | 8 members | ≈ 4 min, ≈ 16 min | ≈ 2.7 h |
| 5 | 3 | ≈ 5 min, ≈ 20 min | ≈ 1.3 h |
| 6 | 3 | ≈ 5 min, ≈ 20 min | ≈ 1.3 h |

About 5.5 h of CPU, about 3 h with 2 processes: under the 24 h limit, so no reduced plan. At most 2 processes while the 1-minute load average is below 18, 1 above it, `nice -n 19`, `OMP_NUM_THREADS=1`, started with `systemd-run --user` (units `nm-i281-*`), results written line by line.
**Pilot:** M4 (the largest drift), D = 4, h = 0.01, X = 400, timed, with a stop condition of 2 h wall (`RuntimeMaxSec=7200`); if it takes more than 45 min the projection is posted and the plan reduced before going on. A control that fires on real data stops the work until the cause is known. No bar is changed after a run of record has been seen.

## Addendum 1 (2026-12-24, before the pilot and the runs of record)

Script `asym_throat.py` at afe3b44. Logs and the reduced-suite runs: negative-mass-raw `I281-dh170/logs/`, `I281-dh170/runs/reduced/`, commit 7632e6361. No bar, member or prediction of section 0 is changed. Three things differ from the text of section 0 and are reported here (1.3 to 1.5).

### 1.1 The coordinator's two additions to the report

- **c.** The reader prints c against both n²A²/2 and (n²A²/2)(1 − v²) for every member, with v (at r = 50a, and extrapolated). JTK is the gate of the prediction. The verdicts of JTC and JTCX are *conditional* on v = ν = (m − 1)/(m + 1): CF5 proves c(m) on the closed form, and that the measured drift v of the locus equals ν is not derived.
- **Held out.** The reader choices (the last two locus points dropped, X = 400 at D = 4, the drift factor) were made after development runs on some members. Table 1.2 marks them. The verdicts of the members not run in development (M9, M12) are printed as their own row ("held out") beside the totals, with the same bars; the group checks (SPL) in that row are the groups that contain a held-out member, spread over the whole group.

### 1.2 Members run in development (negative-mass-raw `I281-dh170/dev/`; none was read as a gate)

| member | (D, b_R, b_L) | run in development | log |
|---|---|---|---|
| M0 | (4, 0.2, 0.2) | h = 0.02, X = 100 | d9_0.2_0.2 |
| M1 | (4, 0.4, 0) | h = 0.02, X = 100, 200 and 400 | d4_b, d4_a, d8_a |
| M2 | (4, 0, 0.4) | h = 0.02, X = 100 | d9_0_0.4 |
| M3 | (4, 0.3, 0.1) | h = 0.02, X = 100 | d9_0.3_0.1 |
| M4 | (4, 0.5, −0.1) | h = 0.02, X = 100 | d9_0.5_-0.1 |
| M5 | (4, 0.2, 0) | h = 0.02, X = 100 | d9_0.2_0 |
| M6 | (4, 0.2, −0.2) | h = 0.02, X = 100 | d9_0.2_-0.2 |
| M7 | (4, 0.05, −0.15) | h = 0.02, X = 100 | d8_b |
| M8 | (5, 0.4, 0) | h = 0.01, X = 100 | d5_a |
| M9 | (5, 0.3, 0.1) | **not run** (held out) | |
| M10 | (5, 0.3, −0.05) | h = 0.01, X = 100 | d7_a |
| M11 | (6, 0.3, 0) | h = 0.012, X = 100 | d5_b |
| M12 | (6, 0.2, 0.1) | **not run** (held out) | |
| M13 | (6, 0.3, −0.05) | h = 0.012, X = 100 | d7_b |

No member's second h was run in development. Of the runs of record only M1 at h = 0.02, X = 400 repeats a development run; the D = 5 and D = 6 runs of record are at X = 200, the development runs at X = 100.

### 1.3 PL3b as declared did not fire

PL3b (P⁺ = 0.8 x⁺² + 0.002 x⁺x⁻, must exceed 1e-3) reads **9.34e-4**: the control as declared failed. The cause is known: the amplitude was set without computing the response, which is linear in the amplitude (0.467 per unit). The bar (1e-3) is unchanged. PL3b is now run at the amplitude 0.004 (reads 1.87e-3, fires); the declared 0.002 is printed as a report-only line. Both readings are in `logs/dev_reduced.log`. Status of the change: made before any run of record, reported to the coordinator, who decides.

### 1.4 The reduced mutation suite

The declared suite (the planted member, M1 and M6 at D = 4, h = 0.02, X = 100) does not pass unmutated: JTK reads +2.5e-3 for M1 (d4_b) and +1.0e-3 for M6 (d9_0.2_-0.2) at X = 100, and a mutation cannot be read against a baseline that already fails. The suite is replaced by R0 (0.2, 0.2), R1 (0.2, 0), R2 (0, 0.2) and R3 (0.3, 0.1) at D = 4, h = 0.02, X = 100, with their `mirror` data. Unmutated it passes all 13 checks (HH skipped: one h): JTK 1.8e-4, JTC 6.5e-4, JTCX 9.5e-6, SEP 3.6e-4, PHI 1.1e-3 (worst over the four; bars 1e-3, 1e-3, 1e-3, 1e-3, 1e-2), SPL 1.3e-4, PAR dk 5.4e-8 (`logs/dev_reduced.log`).

### 1.5 The fire sets, computed

| mutation | fired (reduced suite + planted cases) | worst reading | against section 0.6 |
|---|---|---|---|
| `A_one_end` | ALT, JTC, JTCX, JTK, PHI, PL3, SEP | JTK 2.8e-1, JTC 9.2e-2, JTCX 9.2e-2, SEP 2.3e-2, PHI 1.13e-2, PL3 4.1e-2 | as declared, plus PL3, which 0.4 states for A_R and 0.6 omits; PHI reads 9.4e-3 (R1, below its bar), 1.11e-2 (R2) and 1.13e-2 (R3) |
| `offset_in` | PHI, PL3, SEP | PHI 9.9e-2, PL3 6.7e-2, SEP 3.7e-2 | as declared |
| `mirror` | ALT, JTC, JTCX, JTK, PAR, PHI, SEP, SPL | JTK 3.7e-1, JTC 8.8e-2, JTCX 8.8e-2, SEP 5.7e-2, PHI 1.0e-1, SPL 2.1e-1, PAR dk 4.3e-1 | as declared, plus PAR and SPL, which 0.6 omits: the mirrored data of R1 and R2, and of R0 and R3, differ while the checks compare them as equal-total or parity partners |
| `c_no_drift` | CF5, JTC, JTCX | JTC 3.8e-2, JTCX 3.7e-2 | as declared |
| `no_last2` | JTK | R1, R2 +8.2e-2; R0, R3 unchanged to 1.3e-4 | as declared |
| `pl_b` | PL1 | +2.29e-2 | as declared (PL2's reference is jump_data at b = 0.2, independent of PL1's run) |
| `pl_split` | PL2 | max \|ΔS\| 0.82 | as declared |

No mutation is silent. The extra checks in `A_one_end` and `mirror` are fired by the mechanism the mutation names, so they are omissions of 0.6, not unrelated firings; they are reported, not hidden.

### 1.6 What 1.3 and 1.4 show (the coordinator accepted addendum 1 on 2026-12-24 and kept PL3b at 0.004)

- **Resolution of the spatial test.** SEP does not detect a planted error of amplitude 0.002 (9.3e-4 against its bar 1e-3) and detects 0.004 (1.9e-3). Its resolution is between 0.002 and 0.004, in the units of PL3b. A member whose SEP value is within a factor of two of the bar (5e-4 to 2e-3) is read with that resolution in mind; the SEP verdict of such a member is not sharper than the bar.
- **X = 100 is too short for k_inf at one-sided data.** The declared reduced suite failing JTK unmutated at X = 100 (M1 +2.5e-3, M6 +1.0e-3) is a result, not only a defect of the suite: the single-power extrapolation has not converged on the last e-fold there, which agrees with the development reading +1.8% at (0.5, −0.1) (d9_0.5_-0.1: g at its lower bound 0.05). It is the reason for X = 400 at D = 4. The runs of record at D = 5 and D = 6 use X = 200; their development runs at X = 100 passed JTK (+1.5e-5 and −2e-6 at (0.3, −0.05)), but their larger-drift members (M8, M11) were not read at X = 200 in development, so a JTK miss there would be read as a short X, not as a failure of the prediction, and reported with its g.
