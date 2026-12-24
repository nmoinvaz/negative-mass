# The expanding throat's exponent off the mirror symmetry (#281)

Driver: `asym_throat.py` (the runs of record were made at afe3b44, 2.1), output of record `asym_throat_output.txt`. Raw output: negative-mass-raw `I281-dh170`. The evolution is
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

## 2. Results (runs of record, 2026-12-24)

Written after the runs. Sections 0 and 1 stand as committed before them; the only edit to them is the stale first paragraph's pointer to the driver. Status words as in AGENTS.md: the k, c, field and separability results are *numerical
evidence*; the c verdicts (JTC, JTCX) are *conditional* on v = ν (0.1). A bar is a bar on the difference from the prediction, not an uncertainty of the measured value.

### 2.1 What ran

- 28 runs, the 14 members at two h each, all with exit 0, read by `asym_throat.py all` (the runs themselves by `asym_throat.py job`, commit afe3b44). Between afe3b44 and the output of record the script gained the `noise` command (2.5) and
  report columns; `git diff afe3b44 d8084aa` changes two lines of `main` (the exit and mutation handling for that command) and no run or check.
- Output of record: `asym_throat_output.txt` (8a2e212). Commands, from this directory, with the raw repository cloned beside this one and `python3` an environment with numpy, scipy and numba:
  ```
  python3 asym_throat.py all --runs=../../../negative-mass-raw/I281-dh170/runs --i230=../../../negative-mass-raw/I230-dh610
  python3 asym_throat.py noise --runs=../../../negative-mass-raw/I281-dh170/runs
  ```
  `all` exits 1 (five gated checks fail, 2.2); `noise` exits 0. Raw output: negative-mass-raw `I281-dh170/`, commit f5d6b634a, with the graph of 2.4 (`graph/asym_throat_k_c.svg`).
- Cost, on a machine shared with other projects (load 9 to 10, 2 processes, `nice -n 19`, one thread each, 0.2 GB each): about 2 h of wall time for all 28 runs, the pilot included (02:34 to 04:33). Per run: D = 4, X = 400, h = 0.02 3.5 to 4 min and
  h = 0.01 about 14.6 min (the pilot, M4: 878 s, against the projected 16 min, −8.8%); D = 5 and 6, X = 200, 2.5 to 3.5 min at the coarser h and 10 to 14 min at the finer. No member collapsed. No reduced plan was needed.
- D = 5 and 6 are read at X = 200, D = 4 at X = 400 (1.6). The development columns of 1.2 mark which members and cells were seen before the runs; M9 and M12 are the held-out members.

### 2.2 Verdicts

| check | what | bar | worst reading | verdict |
|---|---|---|---|---|
| CF5 | symbolic, n = 2 to 6 | residual 0 | 0 | pass |
| PL1 | #230's planted member through the locus reader | 1e-4 | −2.1e-7 | pass |
| PL2 | the same member as one-sided data | 1e-12 | 0 | pass |
| PL3 | separability test on the exact closed form | 1e-10 | 5.3e-16 | pass |
| PL3b | the same test, P⁺ depends on x⁻ (must fire) | fires above 1e-3 | 1.9e-3 at amplitude 0.004 (9.3e-4 at the declared 0.002, 1.3) | pass |
| JTK | k_inf against 2/(nA² − n − 1), A the total step | 1e-3 | 1.72e-3 (M7, h/2) | **FAIL**: 3 of 28 runs (M0, M3, M7 at the finer h) |
| ALT | k_inf closer to the total-step k than to the R-only and L-only k | verdict | 26 runs, none failing | pass |
| JTC | c at r = 50a against (n²A²/2)(1 − v²) | 1e-3 | 3.03e-3 (M4, h) | **FAIL**: 6 runs (M1, M2, M4 at both h) |
| JTCX | c/(1 − v²) extrapolated against n²A²/2 | 1e-3 | 8.05e-6 | pass (conditional) |
| HH | k_inf at the two h | 1e-3 | 1.54e-3 (M7) | **FAIL**: M7, and M0 (1.4e-3 from the table of 2.3) |
| SPL | members of one total, max − min | 1e-3 | 2.73e-3 (M0 to M4, h/2) | **FAIL**: M0 (−1.4e-3) against M3 (+1.3e-3) |
| PAR | parity partners M1, M2 | 1e-4 relative | dk 2.4e-4 at h/2 (9.6e-6 at h) | **FAIL** at h/2 |
| SEP | separability on every run | 1e-3 | 2.08e-4 (M4, h/2) | pass |
| PHI | φ at the locus end against φ₀ + A arcsin v | 1e-2 | 5.76e-4 | pass |

9 of 14 checks pass. No bar was changed after a run of record was seen. Held out (M9, M12, 4 runs, the same bars, not counted twice): JTK 2.61e-4, JTC 2.74e-4, JTCX 2.0e-6, SEP 2.4e-5, PHI 4.6e-5,
ALT pass, HH 2.60e-4, SPL 2.41e-4, PAR skipped (no pair). All pass.

HH, SPL and PAR fail through the same three runs as JTK, or through the estimator's scatter (2.5); none is an independent failure of the prediction. SEP is 4.8 times below its bar at its worst, so no member's SEP value lies within a factor of two of the bar
and the resolution caveat of 1.6 applies to none.

### 2.3 k against the total step

The prediction is 2/(nA² − n − 1) with A = (2/π)φ_∞ + (b_R + b_L)/π. k_fit is the wide-range fit of `throat_scaling.fit_k`, reported at h/2 (it is the same at both h to the digits printed in the output), not gated.

| id | D | (b_R, b_L) | total | k predicted | h | k_inf / k − 1 | g | h/2 | k_inf / k − 1 | g | k_fit / k − 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| M0 | 4 | (+0.20, +0.20) | +0.40 | 1.14111 | 0.02 | -8.1e-06 | 1.72 | 0.01 | -1.4e-03 | 0.05 | +3.5e-05 |
| M1 | 4 | (+0.40, +0.00) | +0.40 | 1.14111 | 0.02 | +7.4e-05 | 1.05 | 0.01 | +2.1e-04 | 0.84 | -4.4e-04 |
| M2 | 4 | (+0.00, +0.40) | +0.40 | 1.14111 | 0.02 | +8.3e-05 | 1.02 | 0.01 | +4.5e-04 | 0.62 | -4.4e-04 |
| M3 | 4 | (+0.30, +0.10) | +0.40 | 1.14111 | 0.02 | +9.6e-04 | 0.05 | 0.01 | +1.3e-03 | 0.05 | -5.4e-05 |
| M4 | 4 | (+0.50, -0.10) | +0.40 | 1.14111 | 0.02 | +2.4e-04 | 0.98 | 0.01 | +6.8e-04 | 0.75 | -1.2e-03 |
| M5 | 4 | (+0.20, +0.00) | +0.20 | 1.46174 | 0.02 | -2.0e-05 | 1.64 | 0.01 | -3.7e-05 | 2.53 | -6.4e-05 |
| M6 | 4 | (+0.20, -0.20) | +0.00 | 2.00000 | 0.02 | +2.0e-05 | 1.37 | 0.01 | +8.0e-04 | 0.44 | -2.9e-04 |
| M7 | 4 | (+0.05, -0.15) | -0.10 | 2.43320 | 0.02 | +1.7e-04 | 0.40 | 0.01 | +1.7e-03 | 0.05 | -5.3e-05 |
| M8 | 5 | (+0.40, +0.00) | +0.40 | 1.34746 | 0.01 | -6.5e-07 | 2.03 | 0.005 | +6.8e-06 | 1.95 | -2.9e-04 |
| M9 | 5 | (+0.30, +0.10) | +0.40 | 1.34746 | 0.01 | +1.5e-05 | 1.88 | 0.005 | +4.7e-05 | 1.67 | -2.3e-04 |
| M10 | 5 | (+0.30, -0.05) | +0.25 | 1.81197 | 0.01 | +3.8e-06 | 1.98 | 0.005 | -8.1e-06 | 2.06 | -3.3e-04 |
| M11 | 6 | (+0.30, +0.00) | +0.30 | 1.59753 | 0.012 | +4.2e-07 | 2.64 | 0.006 | +2.0e-05 | 0.63 | -5.9e-06 |
| M12 | 6 | (+0.20, +0.10) | +0.30 | 1.59753 | 0.012 | +1.7e-06 | 1.88 | 0.006 | +2.6e-04 | 0.05 | -3.8e-06 |
| M13 | 6 | (+0.30, -0.05) | +0.25 | 1.82854 | 0.012 | -7.3e-07 | 3.01 | 0.006 | -5.5e-06 | 3.20 | -8.5e-06 |

- **The total step is the amplitude.** Every run is within 1.72e-3 of the total-step k, 25 of 28 within the 1e-3 bar. The nearest alternative (R-only at M3) is 18.6% away and the others 18.6% to 2422% (0.2), so the worst deviation is smaller than the
  nearest alternative's by a factor of about 100; ALT passes on all 26 runs with b_R ≠ b_L. Members of one total (M0 to M4; M8 and M9; M11 and M12) with the offset φ₀ from −0.2 to +0.3 and the drift v from 0 to ±0.50 give the same k within the same 1.72e-3.
- **Acceptance criterion** (k of the locus within 1e-3 of the prediction or the discrepancy named, at two h): met by 25 of 28 runs. The other three are the finer-h runs of M0 (−1.4e-3), M3 (+1.3e-3) and M7 (+1.7e-3), named in 2.5.
- **Not an asymmetry effect.** M0 is the mirror member (v = 0, #230's own case; PL1 reproduces #230's stored k_inf to 2.1e-7 at h = 0.02) and misses by as much as the one-sided members at h = 0.01. The wide-range k_fit is within 1.2e-3 of the prediction in every run (M4, −1.2e-3, is the
  largest, and not extrapolated) and within 3.5e-5 at M0.
- **The finer h reads worse, not better.** |k_inf/k − 1| is larger at the finer h in all 14 members (M5: 2.0e-5 to 3.7e-5; M0: 8.1e-6 to 1.4e-3), the opposite of how a truncation error behaves; 2.5 gives the reading.

### 2.4 c, φ and the separability test

| id | v at r = 50 | h | c / c₀ − 1 | c / (c₀(1 − v²)) − 1 | h/2 | c / c₀ − 1 | c / (c₀(1 − v²)) − 1 | extrapolated c/(1 − v²) vs c₀, h, h/2 |
|---|---|---|---|---|---|---|---|---|
| M0 | +0.0000 | 0.02 | -3.63e-04 | -3.63e-04 | 0.01 | -3.63e-04 | -3.63e-04 | +1.01e-08, +1.27e-08 |
| M1 | -0.3653 | 0.02 | -1.35e-01 | -1.45e-03 | 0.01 | -1.35e-01 | -1.39e-03 | +1.89e-06, +5.24e-06 |
| M2 | +0.3653 | 0.02 | -1.35e-01 | -1.45e-03 | 0.01 | -1.35e-01 | -1.39e-03 | +1.89e-06, +5.24e-06 |
| M3 | -0.1935 | 0.02 | -3.81e-02 | -6.49e-04 | 0.01 | -3.80e-02 | -5.54e-04 | -8.05e-06, -2.11e-06 |
| M4 | -0.5029 | 0.02 | -2.55e-01 | -3.03e-03 | 0.01 | -2.55e-01 | -2.72e-03 | +5.91e-06, +2.28e-06 |
| M5 | -0.1608 | 0.02 | -2.62e-02 | -3.44e-04 | 0.01 | -2.61e-02 | -2.73e-04 | +5.43e-07, -5.44e-07 |
| M6 | -0.2271 | 0.02 | -5.19e-02 | -3.58e-04 | 0.01 | -5.19e-02 | -3.58e-04 | -1.42e-06, +1.87e-07 |
| M7 | -0.0947 | 0.02 | -8.95e-03 | +1.97e-05 | 0.01 | -8.95e-03 | +1.64e-05 | -7.76e-08, -5.82e-08 |
| M8 | -0.1655 | 0.01 | -2.71e-02 | +2.59e-04 | 0.005 | -2.71e-02 | +2.81e-04 | -2.62e-06, -5.13e-07 |
| M9 | -0.0852 | 0.01 | -6.99e-03 | +2.74e-04 | 0.005 | -7.01e-03 | +2.54e-04 | -2.02e-06, +1.73e-06 |
| M10 | -0.1141 | 0.01 | -1.28e-02 | +2.37e-04 | 0.005 | -1.28e-02 | +2.51e-04 | -1.07e-06, +2.90e-07 |
| M11 | -0.0591 | 0.012 | -3.48e-03 | +7.88e-06 | 0.006 | -3.47e-03 | +2.17e-05 | -1.68e-06, -8.31e-08 |
| M12 | -0.0200 | 0.012 | -3.85e-04 | +1.50e-05 | 0.006 | -3.95e-04 | +4.40e-06 | +1.20e-07, -1.16e-08 |
| M13 | -0.0600 | 0.012 | -3.57e-03 | +3.60e-05 | 0.006 | -3.60e-03 | -8.78e-08 | -1.66e-06, +1.28e-08 |

- **The drift factor is needed.** Without it c is off by −0.04% (M12) to −25.5% (M4); with the measured drift of the locus at r = 50a it is within 6.5e-4 at every run except M1, M2 (−1.45e-3, −1.39e-3) and M4 (−3.03e-3, −2.72e-3). These three misses of JTC (|v| ≥ 0.365) are the finite-r approach: the same data
  extrapolated over the last e-fold (JTCX) reproduce n²A²/2 to 8.05e-6 at every run, and the D = 5 and 6 runs, which have |v| ≤ 0.17, read within 2.8e-4 at r = 50a. 0.3 expects this slow approach at large drift; #230 and #280 recorded it once (one member at 1.06e-3).
- **What JTC and JTCX test.** The prediction is (n²A²/2)(1 − v²) with v the measured drift of the locus; CF5 proves c = (n²A²/2)(1 − ν²) along u/v = m, and v = ν is not derived. The agreement therefore tests the c formula and the identification of the locus
  with an observer along u/v = m together: *conditional* on v = ν. It does not give ν independently.
- **Separability (SEP).** With A the total step and φ₀ = (b_R − b_L)/2, P⁺ = (r^n/2)(1 + sin((φ − φ₀)/A)) is a function of x⁺ alone and P⁻ of x⁻ alone to 2.08e-4 (relative to the mean r^n) on every run. The check does not use k_inf, so the total step is tested here without the
  extrapolation: with A_R instead, SEP reads 7.3e-3 or more (design, 0.3) and 2.3e-2 in the reduced suite (1.5), at least 35 times the worst measured value. The check tests the two-function form of 0.1 (P⁺ of x⁺ alone, P⁻ of x⁻ alone), which does not need P⁺ = P⁻; #280's L5 and L6 were written for one P and were not redone for two.
- **Field (PHI).** φ at the locus end equals φ₀ + A arcsin v to 5.76e-4 at every run (bar 1e-2), the same drift v as the c reading.

Graph: [`graph/asym_throat_k_c.svg`](https://github.com/nmoinvaz/negative-mass-raw/blob/f5d6b634a/I281-dh170/graph/asym_throat_k_c.svg) (negative-mass-raw `I281-dh170`, f5d6b634a), |k_inf/k − 1| and |c/c₀ − 1| of the 28 runs against the locus drift, with
the numbers it prints in `graph/asym_throat_graph_output.txt`.

### 2.5 The three JTK misses

What is measured, in the order it was found. The misses were seen first (2.2), the diagnostics after; the diagnostics are report only and change no bar or verdict.

1. **g is at its lower bound at every miss.** M0, M3 and M7 at the finer h all have g = 0.05, the lower bound of the fit k_loc = k_inf − a (r/r_end)^−g (0.3). So does M3 at h = 0.02 (+9.6e-4, inside the bar) and M12 at h/2 (+2.6e-4). No run with g > 0.05 misses; the
   worst of those is M6 at h/2, +8.0e-4 with g = 0.44. At the bound the fit extrapolates a nearly flat approach over an unbounded range of r, so a small slope in the window moves k_inf.
2. **The scatter of the local exponent grows by a factor of 2.2 to 5.2 when h is halved**, at every member (`noise` prints the rms of the fit residual in the window: 1.6e-5 to 1.3e-4 at the coarser h, 5.8e-5 to 3.3e-4 at the finer).
3. **The scatter is not a difference of the evolutions in r.** The parity partners M1 and M2 are mirror images, and their stored r series agree to 1.2e-12 (h) and 2.7e-12 (h/2) relative; yet the local exponent over the last e-fold differs by a median 1.8e-5 (h) and 5.4e-5 (h/2), at most 4.1e-4 and 1.5e-3,
   at r ≈ 336 and 345, the late end of the window (outside the window at most 1.2e-5 and 3.3e-5). PAR's dk of 2.4e-4 is this scatter read through the fit. k_loc is H² over `np.gradient(H, τ)` (`throat_scaling.local_exponent`), so a difference at the 1e-12 level reaching 1e-5 is what differencing does to a
   noisy input; H and τ of the partners were not compared one by one, so which input carries the difference is not separated here.
4. **Planted noise (post hoc, report only).** The question: is the observed shift of k_inf between h and h/2 the size that the finer h's extra scatter gives this estimator? Criteria NZ1 to NZ3 were written into `asym_throat.py` and committed (b21e1f8) before the command first ran, with a mutation
   (`--mutate=noise_off`, σ = 0) that must fail NZ2, and does (NZ2 fires as declared, NZ3 too, declared "maybe"). Each member's coarser-h series gets white noise of variance rms_f² − rms_c² (the finer h's residual beyond the coarser's), 200 seeds, read by the unchanged `ts.k_inf`.
   NZ1: the helper reproduces the stored k_inf of the coarser run, worst 0.0e+00. NZ2: the observed finer-h k_inf lies in the planted 2.5 to 97.5 percent band for 13 of 14 members (needed 12); M4 does not (observed +6.8e-4, band up to +5.1e-4). NZ3: the fraction of planted reads
   past 1e-3 is 13% at M0, 26% at M3, 49% at M7 (needed 5% each). All three criteria pass.

What it shows, and what it does not:

- **Shown** (numerical evidence): at M0 and M7 the misses are of the size that the finer h's scatter gives the single-power extrapolation with g at its bound (13% and 49% of the planted reads miss); the wide-range k_fit is stable
  and within 1.2e-3 at every run; the partners show that the scatter is not a difference of the evolutions in r.
- **Not shown**: that noise explains the count. Planted noise puts 1.12 of the 14 finer-h reads past the bar; 3 are.
- **Not shown**: M3. Its k_inf is +9.6e-4 at h = 0.02, where the scatter is 4.5e-5 and g is already at the bound; the control starts from that read, so it cannot account for it. The approach of M3 in the window is not one power law of the fitted kind. Cause not known.
- **Not shown**: M4. The shift from h to h/2 (+2.4e-4 to +6.8e-4) is above the planted band; part of the h-dependence is not white noise.

White noise is an assumption (the real scatter is correlated), the 2.5 to 97.5 percent band is the spread of the estimator under that assumption, not an error bar of any k, and the control cannot tell scatter from a systematic change of the approach with h. The reading
consistent with all four items is an extrapolation limited by the scatter of the local exponent at the finer h, with g at its bound; it is the same limit that #230 recorded for K6X and WS at D = 6, h = 0.003 and for which [throat_scaling.md](throat_scaling.md) lists recommended task 4. The 1e-3 bar was
set for the coarser grids of #230 and is not met by this estimator at D = 4, h = 0.01 on three members; it is not loosened.

### 2.6 Parity, splits and the two h

- **PAR.** M1 and M2: v at the end is opposite to 3.3e-8 and φ to 7e-13 at h/2 (3.5e-8 and 5.5e-13 at h), so the partners are mirror images; k_inf differs by 9.6e-6 at h (inside the bar) and 2.4e-4 at h/2 (outside it), through the scatter of 2.5 item 3.
- **SPL.** The spread of k_inf over M0 to M4 (one total, five splits, φ₀ from −0.2 to +0.3 and v from 0 to ±0.50) is 2.73e-3 at h/2 and inside 1e-3 at h = 0.02 (the largest difference there, M3 against M0, is 9.7e-4); at h/2 it is M0 (−1.4e-3) against M3 (+1.3e-3). M8 and M9 (D = 5) and M11
  and M12 (D = 6) agree within 2.4e-4 at both h.
- **HH.** k_inf at h and h/2 differs by 1.54e-3 (M7) and 1.4e-3 (M0), the two runs whose g reaches the bound at h/2 with a large shift; M6 shifts by 7.8e-4, M3 by 3.8e-4. At D = 5 and 6 the largest is 2.6e-4 (M12).

### 2.7 Controls and mutations

The planted case runs through the same locus code (PL1 and PL2, 2.2) and reproduces #230's stored k_inf of the mirror member to 2.1e-7 and the one-sided writing of it exactly. The fire sets of 1.5 hold: the reduced suite (R0 to R3, D = 4, h = 0.02, X = 100) passes unmutated, and each mutation
fires the checks computed there, none silent. PL3b fires only at the larger amplitude (1.3). Every check that fails on the runs of record failed on a real difference between the reads and the prediction, not on a control: the controls CF5, PL1 to PL3b all pass.

### 2.8 Bearing on #280

#280 ([h1_amplitude.md](h1_amplitude.md)) derives, *conditional* on (AF), (SP) and (GR) and with k and c from A conditional on (DC), A = (φ_R − φ_L)/π plus the offset (φ_R + φ_L)/2; it keeps A = (2/π)(φ_∞ + b_R) (one end) as the alternative to be told apart. These runs test the consequence off the mirror
symmetry on 14 members (D = 4, 5, 6; totals −0.1 to +0.4; offsets −0.2 to +0.3; drifts to ±0.50), and *numerical evidence* supports the total step: k within 1.72e-3 of 2/(nA² − n − 1) at all 28 runs (25 within 1e-3), the one-end amplitude excluded by two orders of magnitude (2.3), SEP and PHI (which do not use
the extrapolation) at 2.1e-4 and 5.8e-4, c after the drift factor within 8.05e-6, and the offset φ₀ a symmetry of k and c (M1, M2 and M0 at one total, offsets +0.2, −0.2, 0). It does not remove any condition of #280: (AF), (SP), (GR) and (DC) are not tested one by one, and v = ν is still not derived (2.4).
The six JTC misses here (M1, M2, M4) are of the kind #280 recorded for one member (1.06e-3): c at r = 50a still approaching its limit at large A² and drift, which JTCX removes.

### 2.9 Discrepancies, reported (the coordinator decides)

1. **JTK, HH, SPL: three runs** (M0, M3, M7 at the finer h) miss 1e-3 by 1.4e-3, 1.3e-3, 1.7e-3; g is at its bound; the cause is consistent with scatter-limited extrapolation (M0, M7) and not known for M3 (2.5).
2. **PAR** at h/2: dk 2.4e-4 between data that agree to 3.3e-8.
3. **JTC: M1, M2, M4** at both h (−1.45e-3, −1.39e-3, −3.03e-3, −2.72e-3); the extrapolated reading passes (2.4).
4. **M4** shifts with h by more than the planted noise allows (2.5); it stays inside the bar.
5. **PL3b** as declared did not fire (1.3), accepted by the coordinator; **X = 100** was too short for k_inf at M1 and M6 (1.6), the reason for X = 400. At X = 400 three D = 4 members still miss at h/2, so a short X is not the cause there; M3 has g at the bound at X = 400 at both h.

### 2.10 Recommended tasks

1. **A better-conditioned estimator of k at fine h** (carries #230's recommended task 4). What: take k from the throat-relation series (k = H²/Ḣ from ρ, no numerical derivative) as the extrapolation input, with a planted control at the observed scatter, correlated as well as white. Why: 2.5 item 3 suggests the
   scatter of the local exponent is made by differencing H, and limits the extrapolation. Acceptance (can fail): M1 and M2 at h = 0.01 agree to 1e-4 (PAR); M0, M3, M7 at h = 0.01 are within 1e-3 of the prediction; the planted case recovers its k to 1e-3 at the finer-h scatter of 2.5 item 2 (rms up to 3.3e-4). Depends on: #281, #230.
2. **The approach of M3 in the window.** What: M3 (0.3, 0.1) at X = 800, h = 0.02 (about 15 min), and the window read with two-term and three-term approaches. Why: M3's g is at the bound at both h with scatter of 4.5e-5, which the noise control cannot account for. Acceptance (can fail): k_inf within 1e-3 with g above 0.05, or the
   shape of the approach named. Depends on: #281.
3. **Derive v = ν.** What: from the closed form with P^± (power laws of one exponent each), show that the locus drift v of #225 equals ν = (m − 1)/(m + 1) with m from the ratio of the exponents, and read the two exponents from the stored P⁺ and P⁻ of M1, M3, M4. Why: it removes the condition on JTC and JTCX. Acceptance (can fail): the measured ν
   within 1e-3 of v at those members. Depends on: #281, #280.

## Coordinator's review (#281)

Read: the design (§0, pushed at 59f2c59 before any run of record), addendum 1 (d166802, accepted before the pilot), the results,
the discrepancies and the diff. The files are those the brief names.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, numba 0.68.1, one thread, `nice -n 10`), into raw
`I281-dh170/mac_review` (`run_review.sh` there):

- `all` on the stored runs: 9 of 14, exit 1, failing JTK, JTC, HH, SPL and PAR as recorded. Every line equals the output of
  record except PL1, whose planted run is integrated again (relative −2.55e-7 against −2.11e-7, bar 1e-4), and SPL held out
  (2.40e-4 against 2.41e-4).
- `all --mutate=offset_in`: PL3, SEP and PHI fail besides the five, the declared set.
- The held-out member M9 (D = 5, (0.3, 0.1), h = 0.01, X = 200) integrated from scratch, 53 s. Along the locus, r, f and the
  profiles agree with the stored run to 1e-12 relative and l, v to 2e-7. Where the throat's minimum sits on a cell boundary the
  two machines take neighbouring cells (`dk` differs by 1, `rp`, `rm` by one cell), and the reader's k_inf moves from 1.3474833 to
  1.3474737 (7e-6; prediction 1.34746, bar 1e-3). The extrapolation, not the data, carries the platform's roundoff, as §2.5 says
  of the scatter.

Remarks.
- The test separates the total step from either end alone by 18.6 % or more against a bar of 1e-3, and 25 of 28 runs meet the
  bar. The three misses (M0, M3, M7 at the finer h) are named, and M0 is the mirror member, so they are not an effect of the
  asymmetry. The planted-noise reading of §2.5 was done after the verdicts, with its criteria committed first; it is a
  diagnosis, and M3 stays unexplained.
- c is *conditional* on v = ν, as ruled (JTCX passes at 8e-6; JTC fails at the large-drift members).
- For #280: the result supports A = (φ_R − φ_L)/π plus an offset off the mirror symmetry. #280's hypotheses are not tested one by
  one, so H1 stays *conditional*.

Status: *numerical evidence*.
