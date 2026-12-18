# Asymmetric and charged ghost-scalar wormholes: results of `wip/wormhole-general`

Written 2026-12-17 for issue #28. This note collects what the scripts and logs in this directory establish, and what they do
not. All eigenvalues here are *numerical evidence*: a root of a shooting determinant at double precision, with no
enclosure. Status words follow AGENTS.md. Nothing here is claimed to be new; no comparison with the literature was done
beyond the two table entries quoted in section 4.

Every number below appears in a committed file of this directory. A fenced block under a `Log: <file>` line is a set
of verbatim lines of that file (`python3 check_results.py` checks this, and `--mutate=digit` shows that the check can
fail).

## 1. The system

A static wormhole in D = n + 2 dimensions supported by a ghost (phantom) scalar φ, with an optional radial electric
field of charge q. Units G_ab = κ T_ab with κ = 1. The metric is ds² = −e^{2ν} dt² + e^{2λ} dy² + r² dΩ_n², in a
harmonic radial coordinate y ∈ (−π/2, π/2), r = e^β, λ = ν + nβ + c, and η = ν + (n−1)β = −ln((n−1) e^c cos y).

| Quantity | Meaning |
|---|---|
| ν'' = ε₂ e^{2ν} | static equation, with ε₂ = ((n−1)/n) q² e^{2c} (the charge parameter) |
| ν = −ln[cosh(Λy) − γ₁ sinh(Λy)/Λ] | solution with ν(0) = 0, ν'(0) = γ₁; Λ² = γ₁² − ε₂ |
| P² = φ₀'² = n(1 + Λ²)/(n−1) | the xx constraint |
| γ₁ | asymmetry: the two asymptotic masses differ for γ₁ ≠ 0 |
| ε₂ | charge: ε₂ = 0 is the uncharged family |

γ₁ = 0 and ε₂ = 0 is the symmetric Ellis–Bronnikov wormhole of the parent note ([../README.md](../README.md)). Λ² < 0
(ε₂ > γ₁²) is the supercritical case of GGS09c; the symmetric charged family is supercritical for every ε₂ > 0.
Λ² ≤ 0 is handled by analytic continuation in `master_general.py`.

Perturbations are e^{Wt} times a radial profile, in the gauge δφ = 0. With L = (Y' − ν'Y)/r' and N = L − nY/r the
angular equation gives A₂Y'' + A₁Y' + A₀Y = 0, with coefficients derived symbolically in `derive_general.py` and
`master_general.py`. The throat y_th is a regular singular point with exponents 0 and 3. The log-free condition of the
order-3 resonance is evaluated and printed (the `Frobenius:` line of each `ggs_*.log`). The eigenvalue is quoted as
Ŵ = W_th·a, with a the throat radius factor, so that T = 1/Ŵ is the quantity tabulated by GGS09a.

## 2. Methods

| Script | What it does |
|---|---|
| `derive_general.py`, `bg_derive.py`, `master_general.py` | field equations, the background ODEs, the master equation; `derive_general.py check` compares the warped-product Einstein tensor with a direct one (n = 2, 3) |
| `modes_general.py`, `scan_general.py` | `Wormhole` class: determinant of the two inward solutions matched at the throat; `growth` takes the first sign change on a 24-point grid, `scan_general.py` on a 9-point grid with a larger-end convergence check |
| `fastcoef.py`, `fast_check.py` | numba coefficients and a double-precision Frobenius step (−96% to −98% in time per determinant against sympy/mpmath at 30 digits, `fast_check.log`), and its comparison with the slow path |
| `charged_scan.py` | every real root in a window, from sign changes on a grid refined by brentq |
| `modes_complex.py`, `charged_complex.py`, `charged_merge.py` | complex Ŵ by throat matching with mpmath's secant; the real pair followed in ε₂ through the merge; ε₂* from the linear law of (Ŵ₂ − Ŵ₁)² |
| `leading.py`, `largeD_roots.py`, `fit_largeD.py` | the large-D eigenproblem Ŵ ≈ (D−3)√ω; roots at D = 4 to 40; the fit in 1/(D−2) |
| `amp_check.py` | the amplitude form of the determinant against the older forms; `largeD_check.py`, `largeD_check2.py`, `conv_g1.py` convergence checks |
| `nearzone.py` | symbolic near-zone expansion |

The determinant is shot in log z with the phase of (Y, Y'/g) (`form="amp"`, `coord="z"`). The older `form="cos"` and
`coord="y"` are kept as controls in `amp_check.py`.

All commands run from `notes/wormhole_largeD/general` with `PY=~/Source/negative-mass-venv314/bin/python`, one at a
time, `nice -n 10`, `OMP_NUM_THREADS=1`. A rerun's output is in the raw repository folder `I28-rpi5/rerun/` (see
section 6).

## 3. Results

### 3.1 The equations (R1)

*checked symbolically* for n = 2 and n = 3: the Einstein tensor of the warped-product metric equals a direct
computation, component by component.

Command: `$PY derive_general.py check`

Log: `derive_check.log`
```
n = 2: G_00 direct - warped = 0
n = 2: G_01 direct - warped = 0
n = 2: G_11 direct - warped = 0
n = 2: G_th0th0 direct - warped = 0
n = 3: G_00 direct - warped = 0
n = 3: G_01 direct - warped = 0
n = 3: G_11 direct - warped = 0
n = 3: G_th0th0 direct - warped = 0
```

*numerical evidence* (symbolic expressions evaluated at one parameter set, n = 5, c = 1/3, γ₁ = 7/10, ε₂ = 3/10, at
y = −1/2, 1/5, 9/10, 30 digits): the background equations hold for ν, λ, r, P and the charge above, and the tt and xx
perturbation equations hold on solutions of the master equation. The largest residual is 1.9e-121 for the background and
3.8e-124 on shell. The check exits 1 if a residual exceeds 1e-12 (background) or 1e-10 (on shell).

Command: `$PY master_general.py verify`

Log: `verify.log`
```
background ang ['-1.48e-126+0.00e+00j', '1.94e-121+0.00e+00j', '7.56e-124+0.00e+00j']
on-shell (0, 0) ['-4.62e-128+0.00e+00j', '2.95e-126+0.00e+00j', '-5.91e-126+0.00e+00j']
on-shell (1, 1) ['9.45e-125+0.00e+00j', '-1.18e-125+0.00e+00j', '-3.78e-124+0.00e+00j']
```

The other five background rows of `verify.log` (tt, tx, xx, angR, scalar) are below 1e-123. The check has one parameter
set and no mutation (section 5).

### 3.2 Asymmetric family at D = 4, against GGS09a Table I (R2)

*numerical evidence.* Ŵ = W_th·a is the first sign change of the real determinant on a 24-point grid in [0.3, 3.0],
refined by brentq. The far end is pushed out in `conv_g1.log` as the convergence check. T = 1/Ŵ.

| γ₁ | Ŵ | T = 1/Ŵ | T to 3 digits | GGS09a Table I | Log |
|---|---|---|---|---|---|
| 0 | 1.1819697264835938 | 0.8460453576717563 | 0.846 | 0.846 | `ggs_table_I_check.log` |
| 0.5 | 1.3186399045950539 | 0.7583571500568943 | 0.758 | 0.758 | `ggs_g1_05.log` |
| 1.0 | 1.4820803161190685 | 0.6747272662108962 | 0.675 | 0.675 | `ggs_g1_1.log` |
| 3.0 | 1.6598323711405405 | 0.6024704767704091 | 0.602 | 0.602 | `ggs_g1_3.log` |

The GGS09a column is the printed Table I (`Tab:TimeScale`) of arXiv:0806.0608v2, read from its TeX source; T there is
τ_unstable/r_throat. The four entries agree to the three digits GGS print. GGS give no more digits, so the agreement
is to about 5e-4 in T. The same table has 28 more entries (γ₁ up to 10) that were not computed.

Commands: `$PY modes_general.py 4 <γ₁> 0.0` for γ₁ = 0.5, 1.0, 3.0 (committed logs, rerun in section 6) and
`$PY modes_general.py 4 <γ₁> 0.0 --ggs` for all four (`ggs_table_I_check.log`, which also compares T to three digits
with the table).

Log: `ggs_g1_1.log`
```
  W^2 = 25.414983779300726, What = W_th a = 1.4820803161190685, T = 1/What = 0.6747272662108962
```

Log: `ggs_g1_05.log`
```
  W^2 = 3.516103185722053, What = W_th a = 1.3186399045950539, T = 1/What = 0.7583571500568943
```

Log: `ggs_g1_3.log`
```
  W^2 = 890374.4716178705, What = W_th a = 1.6598323711405405, T = 1/What = 0.6024704767704091
```

Log: `ggs_table_I_check.log`
```
  W^2 = 1.3970524343237014, What = W_th a = 1.1819697264835938, T = 1/What = 0.8460453576717563
  GGS09a Table I: T = 0.846 against 0.846: ok
  GGS09a Table I: T = 0.758 against 0.758: ok
  GGS09a Table I: T = 0.675 against 0.675: ok
  GGS09a Table I: T = 0.602 against 0.602: ok
```

The γ₁ = 1 value is stable under the numerical choices. The slow path (sympy/mpmath at 30 digits, `fast=False`) gives
the same Ŵ to 2.4e-13 relative (`ggs_g1_1_slow.log`, 246 s), and pushing the far end out changes it by at most 3.9e-13
relative:

Log: `ggs_g1_1_slow.log`
```
  W^2 = 25.41498377931296, What = W_th a = 1.4820803161194254, T = 1/What = 0.6747272662107338
```

Log: `conv_g1.log`
```
   root What = 1.4820803161192733  T = 0.674727266210803
   root What = 1.4820803161196534  T = 0.67472726621063
```

Command: `$PY conv_g1.py`. The first line is rmax_factor 25 and the second rmax_factor 40 (both with the default z0).
The other two runs of `conv_g1.log` (z0 = 0.005, rmax_factor 25 and 60) move Ŵ by 1.5e-11 and 1.4e-11 (derived).
The cause was not studied; Ŵ is quoted to 10 digits.

The committed `ggs_g1_1.log` at be0c147 holds the corrected value above; section 10 says what the history of the file
shows.

### 3.3 Large D, asymmetric family (R3)

At large D the growth rate follows Ŵ ≈ (D−3)√ω + c₀ + c₁/(D−2) + …, where ω is the root of the leading large-D
eigenproblem of `leading.py` (near zone from `nearzone.py`, the two ends joined around the throat, with upper and lower
paths compared). *numerical evidence* throughout.

Leading order, with the determinant of the upper and lower path at the root as the no-logarithm check:

Command: `$PY leading.py <γ₁> 0`

Log: `leading_g1_1.log`
```
real roots: [1.0595030178195897]
  omega = 1.059503017820  -> W_th a ~ (D-3) sqrt(omega) = (D-3) * 1.0293216299+0.0000000000j
  upper/lower path determinant at the root: 5.5e-14, 5.5e-14
```

| γ₁ | ω | √ω | Log |
|---|---|---|---|
| 0.5 | 0.589045760439 | 0.7674931664 | `leading_g1_05.log` |
| 1.0 | 1.059503017820 | 1.0293216299 | `leading_g1_1.log` |
| 3.0 | 1.594087716200 | 1.2625718658 | `leading_g1_3.log` |

The exact Ŵ at D = 4 to 40 for γ₁ = 1, from `largeD_roots.py` (D odd in `largeD_roots_a`, D even in `largeD_roots_b`,
each root repeated with the far end pushed out) and fitted by `fit_largeD.py`:

Command: `$PY largeD_roots.py largeD_roots_a.csv 5 7 9 11 13 15 17 19 24 40 --far` and
`$PY largeD_roots.py largeD_roots_b.csv 4 6 8 10 12 14 16 18 20 28 32 --far`; then
`$PY fit_largeD.py largeD_roots_a.csv largeD_roots_b.csv`

Log: `fit_largeD.log`
```
    4  1.482080316119  1.482080316119 (+0.0e+00)  0.452758686219
    8  5.621141664046  5.621141664027 (-3.4e-12)  0.474533514546
   20  17.967319493478  17.967319493535 (+3.2e-12)  0.468851785178
   40  38.551521486323  38.551521483476 (-7.4e-11)  0.466621180023
fixed slope, 6 terms in 1/(D - 2) on D 8..20: c = 0.464417332, 0.08681247187, -0.1072781964, -0.3561295662, 0.4050439205, -0.2830364288
  max fit residual 3.8e-10
  held out D 24: data - fit -7.25e-09 (relative to What -3.3e-10)
  held out D 40: data - fit -9.88e-08 (relative to What -2.6e-09)
free slope, 6 more terms: s = 1.0293215865 (sqrt(omega) 1.0293216299, s - sqrt(omega) -4.3e-08), c0 = 0.464420
control, What + 1e-3 (D - 3): s = 1.0303218796 (+1.0e-03)
PASS
```

Columns of the first four lines: D, Ŵ, Ŵ with the far end pushed out (relative difference), and Ŵ − (D−3)√ω. With the
slope fixed at √ω, six terms in 1/(D−2) fit D = 8 to 20 to 3.8e-10 and predict the held-out D = 24, 28, 32, 40 to
7e-9 to 1e-7 absolute (the held-out residuals are printed, not asserted). With the slope free the fit returns it to
4.3e-8 of √ω, and the control shows it would notice a slope wrong by 1e-3. The pass limit is |s − √ω| ≤ 1e-5. The
constant term is c₀ = 0.46442.

The same fit for the other two γ₁, from roots that I regenerated (`largeD_roots_g05_regen.csv`,
`largeD_roots_g3_regen.csv`; the committed csv files for these two fits are not on the branch):

| γ₁ | s − √ω, committed log | c₀ | s − √ω, regenerated | c₀ regenerated | Logs |
|---|---|---|---|---|---|
| 0.5 | −3.4e-07 | 0.586470 | −3.4e-07 | 0.586470 | `fit_largeD_g05.log`, `fit_largeD_g05_regen.log` |
| 3.0 | −5.4e-06 | 0.407219 | +2.9e-08 | 0.406882 | `fit_largeD_g3.log`, `fit_largeD_g3_regen.log` |

Log: `fit_largeD_g05.log`
```
free slope, 6 more terms: s = 0.7674928273 (sqrt(omega) 0.7674931664, s - sqrt(omega) -3.4e-07), c0 = 0.586470
```

Log: `fit_largeD_g3.log`
```
free slope, 6 more terms: s = 1.2625664187 (sqrt(omega) 1.2625718658, s - sqrt(omega) -5.4e-06), c0 = 0.407219
```

Log: `fit_largeD_g3_regen.log`
```
free slope, 6 more terms: s = 1.2625718944 (sqrt(omega) 1.2625718658, s - sqrt(omega) +2.9e-08), c0 = 0.406882
```

For γ₁ = 3 the committed and regenerated fits differ by 5.4e-06 in the free slope, close to the 1e-5 pass limit. The two
data sets differ by 3.3e-8 in Ŵ at D = 40 (derived; the D = 40 lines of `fit_largeD_g3.log` and `fit_largeD_g3_regen.log` read
47.123348266792 and 47.123348299360), so the free slope for γ₁ = 3 is
confirmed to about 5e-6 only, not 1e-7 as for γ₁ = 1 and 0.5. Both PASS. `largeD_g1_1.log` (D = 6, from 9df51d5) is older
and noisier than `fit_largeD.log` at the same D (3.5631202493937866 against 3.563120249479 here and 3.563120249480396 in
`largeD_check_D6.log`).

### 3.4 Charged symmetric family: real growth rates (R4)

*numerical evidence.* γ₁ = 0. `charged_scan.py` lists every real root of the determinant in a window, from the sign on a
grid of step h (0.02 for D = 4 and 6, 0.05 for D = 10) refined by brentq. All roots found are in the even sector
(sector 0).

| D | ε₂ | real roots in the window | Log |
|---|---|---|---|
| 4 | 0.05 | 1.0870538237 (the window starts at 0.1) | `charged_scan_D4_e0.05.log` |
| 4 | 0.1 | 0.1727143301, 0.9754432695 | `charged_scan_D4_e0.1.log` |
| 4 | 0.2, 0.3 | none | `charged_scan_D4_e0.2.log`, `charged_scan_D4_e0.3.log` |
| 6 | 0.05 | 1.1875872251, 1.3027701451 | `charged_scan_D6_e0.05.log` |
| 6 | 0.1, 0.2, 0.3 | none | `charged_scan_D6_e0.1.log`, `_e0.2.log`, `_e0.3.log` |
| 10 | 0.05, 0.1, 0.2, 0.3 | none | `charged_scan_D10_e0.05.log` and the three others |

Command: `$PY charged_scan.py charged_scan_D<D>_e<ε₂>.csv 0.1 <hi> <h> "<D>,0.0,<ε₂>"` with hi = 3.0, 7.0, 15.0 for D = 4,
6, 10 (the exact lines are in the job lists `jobs_a.txt` to `jobs_d.txt` of the raw folder).

Log: `charged_scan_D4_e0.1.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.1: real roots in [0.1, 3.0] 0.1727143301 (sector 0), 0.9754432695 (sector 0), 725 s
```

Log: `charged_scan_D6_e0.05.log`
```
D = 6, gamma1 = 0.0, eps2 = 0.05: real roots in [0.1, 7.0] 1.1875872251 (sector 0), 1.3027701451 (sector 0), 1414 s
```

Log: `charged_scan_D4_e0.05.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.05: real roots in [0.1, 3.0] 1.0870538237 (sector 0), 622 s
```

Log: `charged_scan_D10_e0.05.log`
```
D = 10, gamma1 = 0.0, eps2 = 0.05: real roots in [0.1, 15.0] none, 1020 s
```

At D = 4 the two even roots of ε₂ = 0.1 move together as ε₂ grows and are gone by ε₂ = 0.2. The D = 4, ε₂ = 0.05 row
shows one root only: its partner, if it exists there, is below the window, and no scan below 0.1 was run. "None" means
no sign change on the grid of that step, which is evidence of absence only down to the grid (a pair closer than h
would be missed, the reason `charged_scan.py` exists).

`scan_general.py` takes the first sign change of a 9-point grid. Its charged runs agree where a root is the first
sign change, and print nan where there is none in the window:

Command: `$PY scan_general.py charged_cloud_D4.csv "4,0.0,0.05,0.5,1.5" "4,0.0,0.1,0.5,1.5" "4,0.0,0.2,0.5,1.5" "4,0.0,0.3,0.5,1.5"`

Log: `charged_cloud_D4.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.05: What = 1.0870538237 (larger end radius 1.0870538236), 765 s
D = 4, gamma1 = 0.0, eps2 = 0.1: What = 0.9754432695 (larger end radius 0.9754432695), 648 s
D = 4, gamma1 = 0.0, eps2 = 0.2: What = nan (larger end radius nan), 52 s
D = 4, gamma1 = 0.0, eps2 = 0.3: What = nan (larger end radius nan), 55 s
```

Log: `charged_cloud_D10.log`
```
D = 10, gamma1 = 0.0, eps2 = 0.05: What = nan (larger end radius nan), 64 s
```

The D = 10 run (window 1.0 to 12.0, ε₂ = 0.05, 0.1, 0.2, 0.3) is nan at all four ε₂, which is the same statement as the
scan's "none" and no stronger. The windows of the committed runs are not recorded in the logs; the commands above
are the ones I ran (job lists in the raw folder), and they reproduce the committed lines.

### 3.5 Charged symmetric family: the pair becomes complex (R5)

*numerical evidence.* `modes_complex.py` solves for complex Ŵ by throat matching with mpmath's secant. At D = 4 the
real pair of ε₂ = 0.19 is a complex pair, and an oscillating growth rate, from ε₂ = 0.195. The continuation to
ε₂ = 0.3025 (ν = 0.55 in GGS09c's variable, section 4) was run in this task; the rows below ε₂ = 0.21 were regenerated.

Commands, each from a real pair found by `charged_scan.py` (`start_D<D>_e<ε₂>.csv`, window 0.1 to 3.0, 7.0, 7.0, 9.0,
13.0, 19.0 for D = 4, 6, 8, 10, 14, 20; the job lists `jobs_a.txt` to `jobs_d.txt` in the raw folder have each line):

| Output | Command |
|---|---|
| `charged_complex_D4_far_regen.csv` | `$PY charged_complex.py charged_complex_D4_far_regen.csv 4 0.2956589603 0.8295517082 0.15 0.17 0.19 0.195 0.21 0.23 0.25 0.275 0.3025` |
| `charged_complex_D4_regen.csv` | `$PY charged_complex.py charged_complex_D4_regen.csv 4 0.2956589603 0.8295517082 0.15 0.17 0.19 0.195 0.2 0.21` |
| `charged_complex_D<D>_regen.csv`, D = 6 | `... 6 0.8119273593 1.6606793240 0.04 0.045 0.05 0.0502 0.0504 0.0506` |

The start pair 0.2956589603, 0.8295517082 is the real pair at ε₂ = 0.15 (`start_D4_e0.15.csv`). The log below is the
output of the first command; its first row is the real pair at ε₂ = 0.19.

Log: `charged_complex_D4_far_regen.log`
```
D = 4, eps2 = 0.19: 0.5294892197+0.0000000000i, 0.5753767530+0.0000000000i (17 s)
D = 4, eps2 = 0.195: 0.5511054854+0.0908850243i (18 s)
D = 4, eps2 = 0.25: 0.5357384000+0.3229311524i (5 s)
D = 4, eps2 = 0.3025: 0.5198220653+0.4417752420i (11 s)
```

Re Ŵ falls and Im Ŵ rises along the pair (0.5511054854 to 0.5198220653, and 0.0908850243 to 0.4417752420). The same
happens at D = 6, 8, 10, 14, 20 (`charged_complex_D<D>_regen.csv`): each starts from a real pair at ε₂ slightly below ε₂*
and ends on a complex pair above it.

Where the pair meets, ε₂*: near the meeting the mismatch is a(Ŵ − m)² + b(ε₂ − ε₂*), so (Ŵ₂ − Ŵ₁)² is linear in
ε₂ and ε₂* is its zero. `charged_merge.py` reads it from the quadratic through the three points nearest the sign
change and, beside it, from the linear fit through the two bracketing points. The difference of the two is the error
of the reading, here a spread over fit choices, not an enclosure.

| D | ε₂* (quadratic) | ε₂* (linear) | bracket | control (Im doubled) | moves |
|---|---|---|---|---|---|
| 4 | 0.190299 | 0.190300 | 0.19 to 0.195 | 0.190123 | −1.8e-04 |
| 6 | 0.050191 | 0.050191 | 0.05 to 0.0502 | 0.050184 | −7.1e-06 |
| 8 | 0.023609 | 0.023609 | 0.0235 to 0.024 | 0.023548 | −6.1e-05 |
| 10 | 0.013772 | 0.013772 | 0.0135 to 0.014 | 0.013653 | −1.2e-04 |
| 14 | 0.006375 | 0.006375 | 0.0062 to 0.0064 | 0.006365 | −1.0e-05 |
| 20 | 0.002916 | 0.002916 | 0.0029 to 0.00295 | 0.002906 | −9.7e-06 |

Command: `$PY charged_merge.py charged_complex_D4.csv charged_complex_D6.csv charged_complex_D8.csv
charged_complex_D10.csv charged_complex_D14.csv charged_complex_D20.csv`, with the `_regen` files in place of the
committed names, which are not on the branch (section 10). The table is `charged_merge.log` as committed (be0c147);
`charged_merge_regen.log` is the same run on my regenerated csv files.

Log: `charged_merge.log`
```
D  4: eps2* = 0.190299 (quadratic), 0.190300 (linear), bracket 0.19..0.195; control (Im doubled): 0.190123, moves -1.8e-04
D 20: eps2* = 0.002916 (quadratic), 0.002916 (linear), bracket 0.0029..0.00295; control (Im doubled): 0.002906, moves -9.7e-06
eps2* (D - 2)^2: D 4: 0.7612, D 6: 0.8031, D 8: 0.8499, D 10: 0.8814, D 14: 0.9180, D 20: 0.9447
quadratic in 1/(D - 2): eps2* (D - 2)^2 -> 1.0025 as D -> infinity (coefficients -1.1224, 1.2803); residual 1.2e-03
log-log slope of eps2* against D - 2: -1.897
held out D 20: predicted 0.9433, measured 0.9447; limit without it 1.0012
planted limit 0.9 (cubic term 0, +-1.28; noise 1e-4): recovered to -0.0104 ... +0.0104
PASS
```

Log: `charged_merge_regen.log`
```
D  4: eps2* = 0.190299 (quadratic), 0.190300 (linear), bracket 0.19..0.195; control (Im doubled): 0.190080, moves -2.2e-04
D 20: eps2* = 0.002916 (quadratic), 0.002916 (linear), bracket 0.0029..0.00295; control (Im doubled): 0.002906, moves -9.7e-06
planted limit 0.9 (cubic term 0, +-1.28; noise 1e-4): recovered to -0.0104 ... +0.0104
PASS
```

What the numbers say. ε₂*(D−2)² rises from 0.7612 (D = 4) to 0.9447 (D = 20) and the quadratic extrapolation in 1/(D−2)
gives 1.0025; without D = 20 it gives 1.0012, and D = 20 is predicted as 0.9433 against the measured 0.9447. The spread
of the limit over these choices is 1.3e-03. The log-log slope of ε₂* in D−2 is −1.897, not −2, so the scaling
ε₂* ≈ 1/(D−2)² holds only in the limit, if at all. The extrapolation uses six points and a quadratic; a different
form (a term in ln D, say) was not tried. The planted check (a synthetic series with limit 0.9, no cubic term, noise
1e-4, run through the same code) recovers it to ±0.0104, inside the pass limit PLANT_TOL = 0.02. That bounds the
fit's bias for a smooth series; it does not say the true series is of that form. The limit 1.0025 is *numerical
evidence* for a limit near 1, not a value to five digits.

At large D with ε₂ fixed (not scaled with 1/(D−2)²), `leading.py` finds no real ω, and a complex one:

Command: `$PY leading.py 0 0.05`

Log: `leading_g0_e005.log`
```
no real root; complex roots (Im omega > 0): [(-0.07492081259045122+0.22005340405899523j)]
  omega = -0.074920812590+0.220053404059j  -> W_th a ~ (D-3) sqrt(omega) = (D-3) * 0.2806572531+0.3920322771j (growth 0.2806572531, oscillation 0.3920322771)
```

That is the oscillating growth of the charged family at large D with the charge held fixed: *numerical evidence*, one
value of ε₂, found by the same shooting as the real roots.

2026-12-17 (#29): `merge_limit.md` derives ε₂*(D − 2)² = 1 − 1/(D − 2) + O(1/(D − 2)²) (*proved (by hand)*, conditional
on its hypothesis H) and compares it with new readings at D = 10 to 80 (0.8814 to 0.9872). The declared fit test failed, a
post hoc rereading fits only at degree 5, and the quadratic fit above has coefficients that are not stable against its
degree; see `merge_limit.md` sections 6 and 9.

### 3.6 The determinant forms and the fast path (R6)

*numerical evidence.* Two numerical choices could change a root: the form of the determinant, and the double-precision
fast path. Each is checked against a reference that shares less with it.

`amp_check.py` compares the amplitude form with the older cos form and, at D = 8 and 10, with the older shooting in y.
Each check has a control that must fail: the same five points with the y shooting (D = 8, 10) or with 1e-8 noise added
to ψ (D ≥ 12) must break the quadratic-in-Ŵ smoothness, and a shift of 1e-3 in one amplitude must move the root
(`psi_shift`).

Command: `$PY amp_check.py <D> <lo> <hi> --conv` (and `--y` for D = 8), with brackets 5.5 5.75, 7.55 7.8, 9.45 10.05,
13.55 14.15, 17.65 18.25.

| D | root, amp form | amp − cos, relative | quadratic residual, amp | control residual | ψ shift moves the root by | Log |
|---|---|---|---|---|---|---|
| 8 | 5.621141664044 | 1.1e-12 | 5.3e-12 | 3.5e-08 (y shooting) | −2.41e-04 | `amp_check_D8.log` |
| 10 | 7.678238762588 | 2.4e-13 | 1.0e-11 | 6.5e-05 (y shooting) | −3.74e-04 | `amp_check_D10.log` |
| 12 | 9.735602011056 | 1.6e-15 | 4.8e-12 | 6.9e-09 (noise 1e-8) | −5.10e-04 | `amp_check_D12.log` |
| 16 | 13.851132306224 | 2.3e-13 | 2.0e-12 | 6.9e-09 (noise 1e-8) | −7.86e-04 | `amp_check_D16.log` |
| 20 | 17.967319493483 | 2.0e-12 | 6.6e-12 | 6.9e-09 (noise 1e-8) | −1.06e-03 | `amp_check_D20.log` |

Log: `amp_check_D8.log`
```
D 8: root amp 5.621141664044, cos 5.621141664051, rel diff 1.1e-12
D 8: quadratic residual z 5.3e-12 (det -4.670773e-05 .. +4.670480e-05); control {'coord': 'y'} 3.5e-08 (det -4.671773e-05 .. +4.667349e-05)
D 8: control psi_shift 1e-3: root 5.620901042890, moved -2.41e-04
593 s; PASS
```

Log: `amp_check_D10.log`
```
D 10: root amp 7.678238762588, cos 7.678238762590, rel diff 2.4e-13
1125 s; PASS
```

The amp-form roots at D = 8, 10, 12, 16, 20 equal the roots of `largeD_roots_b.csv` at the same D to 5e-13 relative
or better (derived; D = 8: 5.6211416640460 there, 5.621141664044 here). The older y-shooting form (`--y`, D = 8) is
8.6e-10 relative off, and at D = 10 its determinant is not smooth (control residual 6.5e-05).

`fast_check.py` compares the numba coefficients and the double-precision Frobenius step with the sympy/mpmath path at
D = 7 and 13: coefficients to 3.8e-15, series terms to 2.1e-16, the determinant at two Ŵ to 8e-12 absolute, the root
to 2.6e-13 relative against `largeD_roots_a.csv`, and the complex determinant to 4.4e-12 relative, each against a
control (slow path at Ŵ(1 + 1e-7)) that differs by 1e-6.

Command: `$PY fast_check.py`

Log: `fast_check.log`
```
      control: slow at What (1 + 1e-7) differs by +1.3e-06
   4. root fast 4.5924835810095 (1.7 s), largeD_roots_a.csv 4.5924835810107: relative -2.6e-13
   4. root fast 10.7643974194374 (3.2 s), largeD_roots_a.csv 10.7643974194349: relative +2.4e-13
PASS
```

The fast path costs −96% to −98% of the time per determinant (0.2 s against 5.5 to 8.7 s in `fast_check.log`). The
committed charged scans and `amp_check` logs were produced before the fast path (9c3ea40) and took 8 to 24 minutes
each; the reruns of the scans take 26 to 55 s (section 6).

### 3.7 The complex determinant and its stopping rule (R7)

*numerical evidence.* `modes_complex.py` agrees with the real determinant where both apply, for a symmetric wormhole
and a charged one:

Command: `$PY modes_complex.py 4 0.0 0.0 1.18` and `$PY modes_complex.py 4 0.0 0.05 1.087`

Log: `modes_complex_D4_sym.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.0: What = 1.1819697265 +0.0000000000i (growth 1.181970, oscillation 0.000000 in throat units)
```

Log: `modes_complex_D4_e0.05.log`
```
D = 4, gamma1 = 0.0, eps2 = 0.05: What = 1.0870538237 +0.0000000000i (growth 1.087054, oscillation 0.000000 in throat units)
```

These equal 1.1819697264835938 (`ggs_table_I_check.log`) and 1.0870538237 (`charged_scan_D4_e0.05.log`). The two paths
share the Frobenius series, the coefficients and the ODE integrator, and differ in the matching.

At D = 8, γ₁ = 1 the fast path of `modes_complex.py` fails to converge, and the `--slow` path converges:

Command: `$PY modes_complex.py 8 1.0 0.0 5.62` (fast) and the same with `--slow`

Log: `modes_complex_D8_g1_fast.log`
```
ValueError: Could not find root within given tolerance. (1.46671177834282563341157615718786825e-24 > 1e-24)
exit 1, 20 s
```

Log: `modes_complex_D8_g1_slow.log`
```
D = 8, gamma1 = 1.0, eps2 = 0.0: What = 5.6211416640 +0.0000000000i (growth 5.621142, oscillation 0.000000 in throat units)
```

The cause is noise in the mismatch f, not the fast path. `mc_noise.py` evaluates f at 11 points 1e-10 apart around the
root and fits a line: the scatter about the line is 1.79e-12 (fast) and 1.97e-12 (slow), against the stopping rule
|f| < 1e-12 (|f|² < 1e-24) of `root_c`. The ODE integration at rtol = 1e-11 makes the noise on both paths. A stop below
the noise is a matter of luck: the slow run happened to stop, the fast run did not.

Command: `$PY mc_noise.py 8 1.0 0.0 5.62 9 1e-10` and the same with `--slow`

Log: `mc_noise_D8_fast.log`
```
Re f: slope +1.1228e+00, value at What0 +4.6999e-11, scatter about the line (rms) 1.79e-12
root of the line in Re f: What = 5.621141663958; stopping rule |f| < 1e-12; rms scatter of |f| 1.79e-12
```

Log: `mc_noise_D8_slow.log`
```
Re f: slope +1.1210e+00, value at What0 +4.7919e-11, scatter about the line (rms) 1.97e-12
root of the line in Re f: What = 5.621141663957; stopping rule |f| < 1e-12; rms scatter of |f| 1.97e-12
```

The straight-line root of f, 5.621141663958 (fast) and 5.621141663957 (slow), differs from the real-determinant root in
`largeD_roots_b.log` (5.6211416640460) by −8.8e-11, which is 1.6e-11 relative (derived from the two roots). The line-fit
scatter divided by the slope is 1.6e-12 (derived: 1.79e-12 / 1.12), 55 times smaller. So the complex mismatch and the
real determinant have zeros 1.6e-11 apart, at the level of the integrator tolerance (rtol 1e-11); the noise alone does
not explain it. I did not change the
threshold (AGENTS.md: never loosen one); `root_c` is unchanged and its claims in section 3.5 use the committed
root values only where the secant converged. A stopping rule matched to the noise is a recommended task.

### 3.8 Convergence checks of the large-D data, and the near-zone expansion (R8)

*numerical evidence* for the first two logs; `nearzone.log` is a symbolic print that nothing asserts on.

`largeD_check.py` solves for Ŵ at one D with two outer radii and prints Ŵ − (D−3)√ω for the leading prediction;
`largeD_check2.py` does the same near a guess, with a narrow bracket. At D = 6 the two outer radii differ by 1.8e-12
in Ŵ (derived from the two numbers of the first line), and at D = 8, γ₁ = 1 the value is that of `largeD_roots_b.log`:

Command: `$PY largeD_check.py 1.0 1.0293216299 6` and `$PY largeD_check2.py 8 1.0 0.0 5.62`

Log: `largeD_check_D6.log`
```
D =   6: What = 3.563120249480396  (larger end radius: 3.563120249478554)  What/(D-3) = 1.1877067498267986  What - (D-3) sqrt(om) = 0.4751553597803957
```

Log: `largeD_check2_D8.log`
```
D = 8, gamma1 = 1.0, eps2 = 0.0, rmax_factor 60.0: What = 5.6211416640, What/(D-3) = 1.12422833 (8 s; bracket values ['-1.00e+00', '-2.45e-01', '1.81e-01', '4.43e-01'])
```

`nearzone.py` (`nearzone.log`) prints the leading large-D form of the near-zone equation, L' = F(Y, L) at fixed y.
Nothing in `nearzone.log` is compared with `leading.py`'s equation by a script: the link between the two is by reading
only, and a check that does it is a recommended task.

## 4. Comparison with the literature

Both papers were read as data from their arXiv TeX sources, not recalled. Nothing here says a result is new. Only the
passages quoted below were read for this note. `notes/literature.md` has an entry for GGS09c (read: the subcritical and
critical sections, about the mode count) and a pointer for GGS09a/GGS09b; neither records the ν* passage or Table I
quoted here. That file was not changed (outside the files #28 allows).

### 4.1 GGS09a (arXiv:0806.0608, version v2)

Table I, label `Tab:TimeScale`, prints T := τ_unstable/r_throat at γ₁ = 0, 0.5, 1.0, 3.0 as 0.846, 0.758, 0.675, 0.602
(the table has 32 entries, γ₁ up to 10). Section 3.2 gives the four values computed here and `ggs_table_I_check.log`
compares each with the printed entry to three digits (`--ggs`); all four agree. The other 28 entries were not
computed. The definition of Ŵ = W_th·a and T = 1/Ŵ is mine, matched to the table's T by the agreement at four points,
not by reading GGS's definition of the time unit line by line.

### 4.2 GGS09c (arXiv:0906.0420, version v2)

Their charge variable is ν := √(κ₀(Q_e² + Q_m²)/(2B²)) (TeX line 324), and Λ = √(γ₁² − ν²) (the same TeX line, with
the relation at line 270 giving Λ² = γ₁² − κ₀(Q_e² + Q_m²)e^{2γ₀}/(2b²)). With B = b e^{−γ₀} this is
Λ² = γ₁² − ν², so ε₂ = ν² in the variable of section 1. That identification is mine; GGS do not state it.

They state (TeX line 783, Fig. 1, γ₁ = 0, from a Cauchy evolution):

> there is a threshold of ν around ν* = 0.55 above which the exponential growth is modulated by a harmonic component

and (TeX line 891):

> Based on a matching method we find a real eigenvalue for ν < ν*. Above that value the eigenvalue acquires a nontrivial
> imaginary part

Here, at D = 4, γ₁ = 0, the real pair of Ŵ merges at ε₂* = 0.190299 (`charged_merge.log`, section 3.5), which is
ν = 0.4362 (derived: √0.190299) under the identification above. Above it the continuation stays complex, to ε₂ = 0.3025
(ν = 0.55): Ŵ = 0.5198220653 + 0.4417752420i.

| | ν at the onset of an imaginary part | Source |
|---|---|---|
| GGS09c | "around ν* = 0.55" | their Fig. 1 and text (Cauchy evolution and a matching method) |
| This note | 0.4362 (derived) | `charged_merge.log`, D = 4 |

This is a discrepancy of 0.11 in ν (derived), 21% of 0.55. I make no claim of agreement. Three causes are open and
none was tested: the identification ε₂ = ν² may be off by a factor; the "threshold" read from a Cauchy evolution may be
where the modulation becomes visible, not where the pair merges (just above the merge, Im Ŵ is small: 0.0908850243 at
ε₂ = 0.195); or one of the two calculations is wrong. The data of their Fig. 1 were not extracted. Their figure's
other statements (growth rate falling below 1% of the uncharged rate by ν = 0.96, the asymmetric cases of Fig. 2) were
not compared.

## 5. Controls and mutations

Each check that can fail is listed with what makes it fail. `mutations.sh` runs every row that has a command, with the
expected exit code, and prints "ok" when the exit code is the expected one (`mutations.log`; 4 min on the Pi):
`PY=<python> bash mutations.sh > mutations.log`.

| Check | What makes it fail | Command | Exit expected |
|---|---|---|---|
| `fit_largeD.py`: free slope equals √ω to 1e-5; a control with Ŵ + 1e-3 (D−3) must miss √ω | the control; `--mutate=slope` (√ω moved by 1e-3, so the control passes) | `fit_largeD.py largeD_roots_a.csv largeD_roots_b.csv [--mutate=slope]` | 0, 1 |
| `charged_merge.py`: ε₂* by the linear law, Im-doubled control must differ, planted limit 0.9 recovered to 0.02 | `--mutate=nocontrol` (control made equal), `--mutate=plant` (planted limit moved) | `charged_merge.py charged_complex_D<D>_regen.csv ... [--mutate=...]` | 0, 1, 1 |
| `modes_general.py --ggs`: T to three digits against GGS09a Table I | `--mutate=ggs` (table entry changed) | `modes_general.py 4 <γ₁> 0.0 --ggs [--mutate=ggs]` | 0, 1 |
| `check_results.py`: quoted lines and numbers of this file | `--mutate=digit`, `--mutate=number` | `check_results.py [--mutate=...]` | 0, 1, 1 |

Checks with a control inside the script, which fires by design but has no `--mutate=` flag: `fast_check.py` (slow path
at Ŵ(1 + 1e-7) must differ by about 1e-6) and `amp_check.py` (the y-shooting or noise control must break the quadratic
smoothness, and the 1e-3 shift in ψ must move the root).

Checks with no control that can fail, added here as a recommended task: `master_general.py verify` (one parameter set),
`derive_general.py check` (n = 2, 3), `charged_scan.py` and `scan_general.py` (a root is a sign change; nothing plants a
known root), `largeD_roots.py`, `modes_complex.py` (`root_c`, whose stopping rule the noise in section 3.7 defeats at
D = 8), the held-out residuals of `fit_largeD.py` (printed, not asserted), `leading.py`, `largeD_check.py`,
`largeD_check2.py`, `conv_g1.py` and `nearzone.py`.

`mutations.sh` runs each control once as it stands and once with its mutation, and checks the exit code of each
(`PY=<python> bash mutations.sh > mutations.log`, from this directory, about 4 minutes). A row prints "ok" when the exit
code is the expected one and "NOT OK" when it is not.

Log: mutations.log
```
fit_largeD.py (wrong-slope control)                        expected exit 0, got 0: ok
fit_largeD.py --mutate=slope                               expected exit 1, got 1: ok
charged_merge.py (control and planted limit)               expected exit 0, got 0: ok
charged_merge.py --mutate=nocontrol                        expected exit 1, got 1: ok
charged_merge.py --mutate=plant                            expected exit 1, got 1: ok
modes_general.py 4 0.0 0 --ggs (GGS09a Table I)            expected exit 0, got 0: ok
modes_general.py 4 0.5 0 --ggs (GGS09a Table I)            expected exit 0, got 0: ok
modes_general.py 4 1.0 0 --ggs (GGS09a Table I)            expected exit 0, got 0: ok
modes_general.py 4 3.0 0 --ggs (GGS09a Table I)            expected exit 0, got 0: ok
modes_general.py 4 0.0 0 --mutate=ggs                      expected exit 1, got 1: ok
modes_general.py 4 1.0 0 --mutate=ggs                      expected exit 1, got 1: ok
```

The last three rows of the log run `check_results.py` on this file: exit 0 as it stands, exit 1 with `--mutate=digit`,
exit 1 with `--mutate=number`. They are not quoted, because the log is written while they run. Their lines are in
`mutations.log`. They fired for real once: a rewrap of one sentence of section 3.3 moved the "(derived" mark off the
line that held its numbers, and the first run of `mutations.sh` printed "NOT OK" for the row of the unmutated check.
The sentence was fixed, not the check. `mutations.log` is from the second run; the first is kept as
`mutations_first_run.log`.

Rows 1 to 5 are the two controls named in the task: the wrong-slope control of `fit_largeD.py` and the planted limit
of `charged_merge.py`. Both fire when their input is broken (`--mutate=slope` gives exit 1, and so do
`--mutate=nocontrol` and `--mutate=plant`) and pass on the real data. Rows 6 to 11 give the GGS09a Table I entries at
D = 4 for γ₁ = 0, 0.5, 1, 3 (exit 0) and exit 1 when the table entry is changed (γ₁ = 0, 1).

## 6. Reruns of 2026-12-17

Every imported script was run under the venv python, one at a time, at `nice -n 10`, `OMP_NUM_THREADS=1`. The outputs
are in the raw repository (`I28-rpi5/rerun/*.out`, with `exit` and seconds on the last line; csv in `I28-rpi5/csv/`).
`rerun_compare.sh` (inputs: the raw folder) compares each with the committed log number by number (`compare_logs.py`:
every number on every line, relative difference, with times removed and `--floor=1e-9` for noise entries). Its output is
`rerun_compare.log`.

| Rerun | Committed file | Largest relative difference | Where it is |
|---|---|---|---|
| ggs_g1_1 | `ggs_g1_1.log` | 1.5e-13 | W² |
| ggs_g1_05 | `ggs_g1_05.log` | 1.7e-13 | W² |
| ggs_g1_3 | `ggs_g1_3.log` | 1.6e-11 | W² (8.9e5) |
| verify | `verify.log` | 0.0e+00 | all 58 numbers equal |
| roots_a, roots_b | `largeD_roots_{a,b}.csv` | 4.1e-12, 7.4e-12 | roots at D = 40 and 14 |
| fit, committed csv | `fit_largeD.log` | 0.0e+00 | identical |
| fit, regenerated csv | `fit_largeD.log` | 2.3e-02 | a residual of −4.3e-08 that reads −4.4e-08 |
| charged_scan, 12 logs | `charged_scan_D{4,6,10}_e*.log` | 0, and 7.7e-11 at D6 e0.05 | 1.3027701452 against 1.3027701451 |
| clouds | `charged_cloud_D4.log`, `charged_cloud_D10.log` | 9.2e-11, 0.0e+00 | D10 is all nan |
| amp_check, root line only, D = 8, 10, 12, 16, 20 | `amp_check_D<D>.log` | 1.8e-13, 1.3e-13, 7.2e-13, 0.0e+00, 2.8e-13 | the amplitude-form root |
| amp_check D12, D16, D20, whole log | `amp_check_D{12,16,20}.log` | 8.9e-04, 7.6e-04, 6.3e-03 | residual entries of 1e-12 and below |
| amp_check D8, D10 | `amp_check_D{8,10}.log` | 1.5e+00, 1.3e+00 | the y-shooting control (see below) |
| `largeD_g1_1.log`, D6 line | `largeD_g1_1.log` | 1.8e-10 | an older run of the same D = 6 root |

The lines of `rerun_compare.log` for the largest and the least trivial rows:

Log: `rerun_compare.log`
```
ggs_g1_3.log                       2 lines, 15 numbers; largest relative difference 1.6e-11 at line 2: 890374.4716317239 vs 890374.4716178705
roots_b                  exit 0, 67 s
fit_largeD.log (regenerated csv)   32 lines, 146 numbers; largest relative difference 2.3e-02 at line 30: -4.4e-08 vs -4.3e-08
charged_scan_D6_e0.05.log          1 lines, 11 numbers; largest relative difference 7.7e-11 at line 1: 1.3027701452 vs 1.3027701451
charged_cloud_D4.log               4 lines, 24 numbers; largest relative difference 9.2e-11 at line 1: 1.0870538237 vs 1.0870538236
amp_check_D8.log (root amp line)   1 lines, 2 numbers; largest relative difference 1.8e-13 at line 1: 5.621141664045 vs 5.621141664044
amp_check_D12.log (root amp line)  1 lines, 2 numbers; largest relative difference 7.2e-13 at line 1: 9.735602011049 vs 9.735602011056
amp_check_D20.log (root amp line)  1 lines, 2 numbers; largest relative difference 2.8e-13 at line 1: 17.967319493488 vs 17.967319493483
amp_check_D8.log                   9 lines, 40 numbers; largest relative difference 1.5e+00 at line 7: -6.3e-10 vs +8.6e-10
amp_check_D10.log                  8 lines, 37 numbers; largest relative difference 1.3e+00 at line 5: -5.492892e-05 vs +2.049998e-04
```

Reading of the rows:

- The committed values are reproduced at 1e-10 relative or better for every logged root, growth rate, ε₂* line and
  fit, apart from the rows below.
- `amp_check_D8` and `amp_check_D10`: the large differences are in the control, which is a non-smooth form by design.
  The y-shooting root of D = 8 is +8.6e-10 from the amplitude root in the committed log and −6.3e-10 in the rerun.
  At D = 10 the y-shooting control's determinant starts at +2.049998e-04 in the committed log and at −5.492892e-05
  in the rerun. The amplitude-form roots agree with the committed ones (root lines, table above, 7.2e-13 at worst), and
  the quadratic residual of the main check stays at noise level (D = 20: 3.2e-13 against 6.6e-12, both far below the
  control's 6.9e-09). The control fires in both; both runs print `PASS`.
- `fit_largeD_g3`: the free slope is −5.4e-06 from √ω in the committed log and +2.9e-08 with the regenerated csv
  (section 3.3). The γ₁ = 0.5 and 3 roots csv files are missing from the branch (section 10), so these two were
  compared with regenerated roots (`largeD_roots_g05_regen.csv`, `largeD_roots_g3_regen.csv`). `fit_largeD.py` passes
  with them.
- `charged_merge.log` compares with `charged_merge_regen.log` (from `charged_complex_D*_regen.csv`): see section 3.5.
  The committed `charged_complex_D*.csv` are missing, so this is a regeneration, not a rerun.

Timings (rerun against the committed seconds of each log), from `rerun_times.py`, in `rerun_times.log`:

Log: `rerun_times.log`
```
charged_scan_D6_e0.05.log               1414       55   -96.1%
charged_cloud_D4.log                    1520       35   -97.7%
amp_check_D8.log                         593      175   -70.5%
amp_check_D10.log                       1125      765   -32.0%
largeD_roots_b.csv                      2361       67   -97.2%
fast_check.log                            99       92    -7.1%
```

The fast path (9c3ea40) is why the charged scans, clouds and roots change by −94.5% to −97.7% in time. `amp_check`
D8 and D10 cost less (−70.5%, −32.0%) because their y-shooting controls still use the slow path.

Slowest reruns: `roots_g3` 3066 s (the γ₁ = 3 roots csv, 51 minutes; run because no committed csv exists),
`amp_D10` 765 s, `leading_g1_3` 344 s, `verify` 316 s, `ggs_g1_1_slow` 246 s, `leading_g0_e005` 216 s.

Not rerun, or not compared:

| Item | Why |
|---|---|
| `bg_derive.py`, `derive_general.py master`, `master_general.py coeffs` | ran (exit 0, 3 s, 6 s, 6 s) but no committed log exists to diff |
| `leading_*`, `derive_check`, `nearzone`, `scan_general_D4`, `largeD_check*`, `modes_complex_*`, `mc_noise_*`, `ggs_g1_1_slow`, `ggs_table_I_check` | no committed log at be0c147; the new logs here are the output of record |
| `charged_complex_D*.csv`, `largeD_roots_g05.csv`, `largeD_roots_g3.csv` | missing on the branch; regenerated (`*_regen.csv`), so a regeneration, not a rerun |
| `modes_complex.py 8 1.0 0.0 5.62` (fast path) | ran and failed (exit 1), section 3.7; the claim is not failed, the stopping rule is below the noise |
| `wip/wormhole-mac` logs | not on `wip/wormhole-general`; left out (section 8) |


## 7. Provenance

Every imported file is the be0c147 version of a file of `wip/wormhole-general`, brought over by path (commit f372516 of
this branch, from be0c147). The commit that added each group on the old branch is below. Scripts changed since the
import: `fit_largeD.py`, `charged_merge.py`, `modes_general.py` (the `--mutate=` additions, 325e9f2) and
`modes_complex.py` (`--slow`, 280ecf7). Every other imported file equals its be0c147 version.

| Files | Added on `wip/wormhole-general` by | Notes |
|---|---|---|
| `bg_derive.py`, `conv_g1.py`, `derive_general.py`, `largeD_check.py`, `leading.py`, `master_general.py`, `modes_general.py`, `nearzone.py`, `scan_general.py`, `largeD_g1_1.log`, `verify.log` | 9df51d5 | first commit of the branch |
| `ggs_g1_05.log`, `ggs_g1_1.log`, `ggs_g1_3.log` | 9df51d5, rewritten in ac24d54 | the be0c147 content is ac24d54's (section 10) |
| `largeD_check2.py` | ffdcfc9 | |
| `amp_check.py` | 40bb449 | |
| `amp_check_D{8,10,12,16,20}.log` | bcc4952 | |
| `largeD_roots.py`, `fit_largeD.py` | 620eb11 | |
| `charged_scan.py` | 94757ac | |
| `fit_largeD.log`, `largeD_roots_a.{csv,log}`, `largeD_roots_b.{csv,log}` | 3714824 | |
| `charged_cloud_D4.{csv,log}`, `charged_cloud_D10.{csv,log}` | ac24d54 | |
| `charged_scan_D{4,6,10}_e{0.05,0.1,0.2,0.3}.{log,csv}` (24 files) | 4882a1d | imported there from `wip/wormhole-mac` 4067549 |
| `modes_complex.py` | d971eff | |
| `charged_complex.py` | a719b22 | |
| `fastcoef.py`, `fast_check.py`, `fast_check.log` | 9c3ea40 | `_fastcoef_gen.py` is generated by `fastcoef.py` and not committed |
| `fit_largeD_g05.log` | 7904dfc | |
| `charged_merge.py`, `charged_merge.log`, `fit_largeD_g3.log` | be0c147 | |

66 files were imported (be0c147 holds 68; two are left out, section 8).

Files made in this task (not on the old branch):

| Files | What | Made by |
|---|---|---|
| `RESULTS.md`, `check_results.py` | this note and its checker | this task |
| `compare_logs.py`, `rerun_compare.sh`, `rerun_compare.log`, `rerun_times.py`, `rerun_times.log` | the rerun comparison | this task |
| `mutations.sh`, `mutations.log` | the controls and mutations of section 5 | this task |
| `mc_noise.py`, `mc_noise_D8_{fast,slow}.log`, `modes_complex_D8_g1_{fast,slow}.log`, `modes_complex_D4_{sym,e0.05}.log` | noise of the complex determinant, section 3.7 | this task |
| `ggs_table_I_check.log`, `ggs_g1_1_slow.log`, `conv_g1.log`, `derive_check.log`, `leading_g1_{1,05,3}.log`, `leading_g0_e005.log`, `largeD_check_D6.log`, `largeD_check2_D8.log`, `nearzone.log`, `scan_general_D4.{csv,log}` | logs with no committed counterpart at be0c147 | rerun of the named script |
| `charged_complex_D{4,6,8,10,14,20}_regen.csv`, `charged_complex_D4_far_regen.{csv,log}`, `charged_merge_regen.log`, `largeD_roots_g05_regen.csv`, `largeD_roots_g3_regen.csv`, `fit_largeD_g05_regen.log`, `fit_largeD_g3_regen.log`, `start_D<D>_e<ε₂>.csv` (6 files) | regenerated inputs and their outputs; the committed ones are missing from the branch | rerun of the named script |

## 8. Files left out

| File | Source | Why |
|---|---|---|
| `largeD2_g1_1_D8.log` (blob 05aa4c2) | be0c147 | old form (y shooting, cos determinant): Ŵ = 5.6211416471 is 1.7e-8 from `amp_check_D8.log` (5.621141664044) (raw: leftout/) |
| `largeD2_g1_1_D10.log` (blob f3e23b2) | be0c147 | old form: Ŵ = 7.6781799141 is 5.9e-5 from `amp_check_D10.log` (7.678238762588) (raw: leftout/) |
| `largeD2_g1_1_D12.log`, `_D16.log`, `_D20.log` | `wip/wormhole-mac` only | old form; the roots are noise (compare `amp_check_D12.log`, `_D16.log`, `_D20.log`) |
| `largeD2_g1_1_D16_detscan.log`, `det_scan.py`, `charged_mac.csv`, `charged_mac_D4.log`, `charged_mac_D10.log`, `charged_mac_D10_eps0.05_detscan.log`, `charged_mac_D10_eps0.1_detscan.log`, `charged_mac_D10_eps0.1_fine_detscan.log` | `wip/wormhole-mac` only | old-form (cos) determinant scans; 4882a1d imported only the fine charged scans of 4067549, and none of these is on `wip/wormhole-general` |
| `paper/3-wormhole-largeD/main.tex` edit of 9df51d5 | `wip/wormhole-general` | superseded by #24 (section 11) |

The blob ids and the text of the mac logs are in the raw folder, `I28-rpi5/leftout/`. The old-form values differ from
the amplitude form at 1.7e-8 to 5.9e-5 in Ŵ (derived from the two rows above). They are controls (section 3.6),
not results.

## 9. Limits and what is not done

- *Sector.* Radial (spherically symmetric) perturbations, gauge δφ = 0, only. Nothing here counts the unstable modes:
  `growth` takes the first sign change on a 24-point grid, `scan_general.py` the first on a 9-point grid, and
  `charged_scan.py` every sign change on a grid of step 0.02 (two roots closer than that would be missed). Higher
  multipoles are not treated.
- *Roots.* Double-precision shooting roots, to about 1e-10 relative (section 6), with no enclosure and no interval
  arithmetic. The complex determinant has noise of about 2e-12 (section 3.7).
- *Charged family.* Only γ₁ = 0 was solved with ε₂ ≠ 0, at D = 4, 6, 8, 10, 14, 20 (`charged_*` logs). No log has both
  γ₁ and ε₂ nonzero, though `modes_general.py` and `charged_scan.py` take both. The complex branch beyond the merge was
  followed to ε₂ = 0.3025 at D = 4 only. The comparison with GGS09c's ν* is open (section 4.2).
- *Asymmetric family.* D = 4 at four values of γ₁ against GGS09a; large D at γ₁ = 0.5, 1, 3 for D = 4 to 40. The other
  28 entries of GGS09a's Table I were not computed.
- *Large D.* The expansion Ŵ ≈ (D−3)√ω + c₀ + … is a fit (six terms in 1/(D−2)); nothing here proves it, and the γ₁ = 3
  slope is confirmed to about 5e-6.
- *Massive potential* and any family beyond the two above: not done.
- *Merge law.* ε₂* is read from a linear law of (Ŵ₂ − Ŵ₁)² against ε₂ with a quadratic term as the check, not from a
  scan of the exact branch point. The limit 1.0025 comes from the six D values; without D = 20 it is 1.0012
  and D = 20 is predicted at 0.9433 against 0.9447 measured (section 3.5).
- *Not claimed:* anything about the nonlinear fate of the instability, or any novelty.

## 10. Discrepancies

| # | What | Where it stands |
|---|---|---|
| 1 | The task statement says the committed `ggs_g1_1.log` is the wrong 1.5014979916777107. At be0c147 it holds the corrected 1.4820803161190685 (section 3.2). 9df51d5 held the wrong W² = 26.085302022962154, Ŵ = 1.5014979916777107, T = 0.6660015568070404 (derived from `git show 9df51d5:notes/wormhole_largeD/general/ggs_g1_1.log`); ac24d54 rewrote it. Only the message of 3714824 still calls the committed log wrong. | resolved: the committed file is right, and agrees with a slow-path run and with GGS09a |
| 2 | `charged_merge.log` expects `charged_complex_D{4,6,8,10,14,20}.csv`; none is on the branch. | regenerated as `_regen.csv`; ε₂* agrees to six digits, the Im-doubled control column differs in the 4th digit |
| 3 | The γ₁ = 0.5 and 3 `largeD_roots` csv files that `fit_largeD_g05.log` and `fit_largeD_g3.log` read are missing. | regenerated; γ₁ = 0.5 equal to the noise of its residuals (1e-12), γ₁ = 3 within the pass limit (section 3.3) |
| 4 | The windows of the committed `charged_scan_*.log` and cloud runs are not recorded in the logs. `charged_cloud_D10.log` is all nan. | the commands of section 3.4 reproduce the committed lines; the cloud comparison is weak |
| 5 | The D = 4, ε₂ = 0.05 scan has one root, 1.0870538237; its partner lies below the window, which starts at 0.1. | no scan below 0.1 was run |
| 6 | `modes_complex.py 8 1.0 0.0 5.62` does not converge on the fast path (section 3.7): the stopping rule |f| < 1e-12 is below the noise 1.8e-12. | no threshold was changed; stopping rule matched to the noise is a recommended task |
| 7 | The γ₁ = 3 free slope is off √ω by −5.4e-06 (committed) and +2.9e-08 (regenerated); the pass limit is 1e-5. | confirmed to about 5e-6 only |
| 8 | The complex mismatch's zero at D = 8 is 1.6e-11 relative from the real determinant's (section 3.7). | not explained; at the integrator tolerance |
| 9 | ν* = 0.55 of GGS09c against ν = 0.4362 (derived) from our ε₂* (section 4.2). | open, no agreement claimed |
| 10 | `amp_check` D8 and D10: the y-shooting control's numbers differ between the committed log and the rerun (section 6). | the control is non-smooth by design; both runs print PASS |

## 11. Paper III edit of the old branch: superseded

9df51d5 edits `paper/3-wormhole-largeD/main.tex`: 7 lines differ (3 removed, 4 added) in the abstract and in the
sentence about the critical solution, saying the one unstable mode is "a theorem in four dimensions and a numerical
finding in higher ones" and "proved in four dimensions [GGS2009a] and found numerically in higher ones [TS2013]".
Main's wording from #24 (eb1451c) supersedes both, and the edit was not applied. `paper/` is untouched by this branch.

## 12. Review (coordinator, 2026-12-17)

Merged into main as ab1a8e7 (`--no-ff` of ce5d549). The branch has 7 commits under the normal identity and none carried
over from `wip/wormhole-general`. Its 116 files are all under `notes/wormhole_largeD/`: `general/` and the dated
"Limits" bullet of the README. `paper/` is untouched and no noise log is imported.

Discrepancy 1 checked separately with `git show <commit>:notes/wormhole_largeD/general/ggs_g1_1.log`:
Ŵ = 1.5015 at ac24d54~1 and 1.4821 at ac24d54 and be0c147 (derived from the git history, not a file here).
The task statement took the wrong value from an old commit message; the import is right.

Rerun on the Mac (`.venv` Python, `OMP_NUM_THREADS=1`, `nice -n 10`, from this directory):

| Command | Exit | Against the committed log |
|---|---|---|
| `fit_largeD.py largeD_roots_a.csv largeD_roots_b.csv` | 0 | equal except line 23: the last two coefficients of the 6-term fixed-slope fit differ in the 10th digit (not asserted; the Pi run is identical) |
| the same with `--mutate=slope` | 1 | fires |
| `charged_merge.py` on the six `charged_complex_D*_regen.csv` | 0 | equal to `charged_merge_regen.log`; against `charged_merge.log` (old csv files) ε₂* equal, the control column differs in the 4th digit (discrepancy 2) |
| the same with `--mutate=plant` | 1 | fires |
| `check_results.py` | 0 | 114 quoted lines, 231 numbers |

One process remark about the old branch's commit messages was removed from section 8; section 7 keeps the source
commit of every file. Status words unchanged: the large-D expansion and the merge law are numerical evidence.

Follow-ups: #609 (the `modes_complex` stopping rule, discrepancy 6), #610 (controls for the checks of section 5 that
cannot fail), #611 (ν* of GGS09c against the merge, discrepancies 5 and 9), #612 (the rest of GGS09a Table I). #29
derives the merge limit from `leading.py`.

<!-- end -->
