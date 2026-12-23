# Radial modes of the RN–Simpson–Visser source and of the p ≤ 0 members of [BBS12] (#238)

December 2026, #238. Code `bounce_members.py` (imports `bounce.py` of #223, which is not changed), output `bounce_members_output.txt`, raw
`I238-negative-mass-sprite2` in negative-mass-raw. Method, status words and template: #223 (`README.md`, "Sourced black bounce and magnetic
black universes (#223)") and #212. Every count below is *numerical evidence*; the algebra is *checked symbolically*.

## 0. Design (written before any run of record)

This section was saved as `~/out238/DESIGN.md` before the first run of record. Everything in it is declared before the runs; the results are
in the sections after it. Nothing in it is changed after the runs; changes would be listed as amendments at its end.

### 0.1 The members, the sources and what is derived

Units b = a = 1 (the throat radius), `ds² = A dt² − dx²/A − R² dΩ²`, `R = √(x²+1)`, phantom scalar φ = arctan x, `Λ = L/2` the NED energy density
as in #223 §2. Only `R Λ_R` enters the radial equation (#223 §2), so each source needs A, V(φ), Λ(R) and `R Λ_R`.

| family | metric | source |
|---|---|---|
| **R** (RN–SV, [BW22]) | `A = 1 − 2m/R + Q²/R²`, m = M/a, Q/a; one extra parameter over S | `L = 12 m/(5R⁵) + 2Q²(3x²−1)/(3R⁶)` ([BW22] (L-fin) as printed), `V = 2(6mR − 5Q²)/(15R⁶)`, `F = 2q²/R⁴`; so `Λ = 6m/(5R⁵) + Q²/R⁴ − 4Q²/(3R⁶)` and `R Λ_R = −6m/R⁵ − 4Q²/R⁴ + 8Q²/R⁶` |
| **P0** ([BBS12], symmetric) | `A = R²B`, `B` of #223 §1 with `p = 3m − πq² = 0`, so `m = πq²/3` | Maxwell, `Λ = q²/R⁴`, `R Λ_R = −4q²/R⁴`, V from (9) |
| **N** ([BBS12], p < 0) | the same B with p < 0; `B(−∞) = −πp > 0`, an AdS far end | the same |

[BW22] write the NED magnetic charge q separately from the metric charge Q; `Λ(R)` does not depend on q, and the radial equation does not
either. The metric charge Q is not a Maxwell charge: the source of [BW22] has no Maxwell field.

Discrepancy found while reading [BBS12] (reported, not fixed): their symmetric-configurations paragraph prints "`B(x)` is even if and only if
p = 0, hence m = (2/3)πq²". Their (p-m), `p = 3m − πq²`, gives `m = πq²/3`, and their own critical values (q ≈ 0.825, m ≈ 0.713) agree with the
latter, not with the printed formula (which gives m ≈ 1.43 at q = 0.825). This note uses `m = πq²/3`; control `sym_printed` shows the printed formula
fails the evenness check.

Checks declared (all `bounce_members.py check`, each must exit non-zero under its `--mutate=`):

| id | check | mutation that must make it fail |
|---|---|---|
| S1R | the closed forms (A, V, Λ) of R against the four background equations of #223's derivation (sympy, symbolic in m, Q, residual 0); [BW22] (T00), (T11), (T22), (L-fin), (V-fin), the NEC combination ρ + P⊥, against an independent Einstein tensor in their conventions (signature +−−−, `G^ν_μ = −T^ν_μ`, residual 0, symbolic in m, Q) | `rn_A` (sign of Q² in A), `rn_L` (Q² coefficient of L), `rn_V` (Q² coefficient of V) |
| S2R | float64 A, A′, A/z of R and of the P0 even form against mpmath, 40 digits, at the counted members | `rn_Ap` (wrong term in A′) |
| S3R | horizons: R `R₊ = m + √(m²−Q²)`, `x_h = √(R₊²−1)`, `A′(x_h)` against mpmath; P0, N: `x_h` against a bracketing and mpmath findroot, `p`, `B(−∞) = −πp`, the critical q_c | `rn_xh` (horizon formula) |
| S4R | #223's `derive_master` (generic A, R, φ₀, Λ(R), sympy) run once; the R family coefficients `Y″ = …` against it (mpmath 30 digits, 4 members); `V̂` of u = Y/x against the δR = 0 gauge, as S5 and S8 of #223 | `rn_RL` (the `8Q²/R⁶` term of `RΛ_R` is wrong), `family_ned` |
| S1P | P0 evenness: `B(x) − B(−x) = 0` at `p = 0`, `m = πq²/3`, symbolic; `B(−∞) = −πp` symbolic; #223's S1 background and printed-equation checks hold symbolically in (m, q), so they cover p ≤ 0; they are rerun by `check` at the counted (m, q) in mpmath | `sym_printed` (m = (2/3)πq²), `bbs_B0` (wrong B₀) |
| S10 | Electric Maxwell field on the perturbed metric: `F_tx = E(t,x)`, Gauss law `∂_x(√−g F^{xt}) = 0` forces `E = Q_e e^{ν+λ}/r²`, then `T^μ_ν = (Q_e²/r⁴) diag(1, 1, −1, −1)` for all radial perturbations and `T_tx = 0` (sympy). So a radial perturbation of an electric Maxwell member has the same equation as the magnetic one with `q² = q_e²` | `elec_T` (sign of the angular component) |

### 0.2 The members counted

Horizon classes (computed, not part of the counts): R: `R₊ > 1` (BH, outermost horizon `x_h = √(R₊²−1) > 0`, simple for Q < m); `R₊ < 1` or complex
(`Q > m`): A > 0 everywhere, a wormhole. P0: wormhole for `q < q_c`, BH with `x_h` = ± for `q > q_c`, where
`q_c = (π²/4 − 1)^(−1/2) = 0.825516…`, `m_c = π q_c²/3 = 0.713641…`; at `q_c` the double horizon sits at the throat.
N: horizons exist only for m ≳ 0.7136 and a thin range of p below 0 (computed on a grid; at m = 1 down to p ≈ −0.65); outside it the member is a wormhole with
an AdS end.

**Not counted, reported:** (i) every member with a horizon at the throat, `ρ_h = x_h = 0` (#249: the horizon condition `u = Y/ρ → 0` removes a regular
branch there): R at `Q² = 2m − 1` (outermost) and, as an inner horizon only, `R₋ = 1`; P0 at `q = q_c`. They are listed with their parameters.
(ii) double (extremal) outermost horizons off the throat (R at Q = m; P0/N at the edge of the horizon range): the start vector of #223 is for simple
horizons. (iii) Horizonless N members (AdS end at x → −∞, so a boundary condition at the AdS end is needed): `bounce.py` has none (`polar.py`'s Dirichlet start
for M-AdS wormholes is #218's); they are listed as class only. (iv) m < 0.

The 28 counted members, W in units 1/b (b = throat radius):

| id | (m, Q) or (m, q, p) | class |
|---|---|---|
| R_m1_Q0.3, R_m1_Q0.6, R_m1_Q0.9 | m = 1 | BH |
| R_m2_Q1, R_m2_Q1.7, R_m2_Q1.85, R_m2_Q1.95 | m = 2 (Q = 1.85, 1.95: four horizons, outermost counted; Q = 1.7: two) | BH |
| R_m0.3_Q0.1, R_m0.3_Q0.25, R_m0.3_Q0.6 | m = 0.3 | wormhole |
| R_m0_Q0.5, R_m0_Q1.5 | m = 0 | wormhole |
| P0_q0.3, 0.5, 0.7, 0.77, 0.82 | `m = πq²/3` | wormhole |
| P0_q0.85, 0.9, 1, 1.2 | `m = πq²/3` | BH |
| N_m1_p−0.02, −0.1, −0.25, −0.5 | m = 1, `q = √((3m−p)/π)` | BH, AdS far end |
| N_m2_p−0.1, −1 | m = 2 | BH, AdS far end |
| N_m0.725_p−0.004 | m = 0.725 | BH, AdS far end (counted only if `x_h ≥ 0.05`) |

### 0.3 Method, resolutions, ranges, pass rules

As #223 §3, same code (`count_member`, `mismatch`, `sturm_count`, `spectral_member`, `complex_command`); only the background class is new (`bounce_members.py`
sets `bounce.Bg` and `bounce.member_spec` to a dispatcher in its own process; `bounce.py` is not edited). R1 and R2 as `bounce.RES`: rtol 1e-9, 1e-12; 80, 200
points; main stage W ∈ [1e-3, 8]; low stage W ∈ [1e-5, 1e-3] (40, 100 points); Sturm count at `x_h ≥ 0`; S6 spectral S-A (N = 401) and S-B (N = 801) with
the tolerances of `bounce.SPEC`; complex-W shooting C1 at every spectral complex eigenvalue with Re λ > 1e-3 (throat members). The P0 wormholes use A(x) = A(|x|)
(even at p = 0), which keeps the large negative x accurate; this is checked in S2R against the closed form at moderate |x|.

| criterion | rule (declared; a failure is reported, no threshold is changed) |
|---|---|
| R | R1 and R2: same number of roots, `max |ΔW|/W ≤ 1e-6` (main), `1e-4` (low) |
| S9 | at `x_h ≥ 0`: Sturm count = shooting count in [1e-3, 8]; "NOT MET" reported as in #223 §6, and then the count is Sturm = main + low, or Sturm with rate < 1e-5 unresolved |
| S6 | both grids: same number of positive real eigenvalues as the shooting count, no complex eigenvalue with Re λ > 1e-3, rates within `tol_nothroat`/`tol_throat` of `bounce.SPEC` |
| C1 | R1 v R2 `≤ 1e-6`, λ against the spectral value `≤ 1e-3` |

### 0.4 Planted cases (run first; a member is counted only after they pass)

| id | what | expected (from `bounce_output.txt` of #223) | tolerance |
|---|---|---|---|
| PL1 | `bounce.py`'s own code, unmodified: S_m1 R1 and R2 main, R2 low, Sturm | 1 root `W = 0.1774535459` (R2), low root `1.055808e-04`, Sturm 2 | R2 `2e-9` relative; R1 `1e-6`; low `1e-5` |
| PL2 | the new dispatcher, R at Q = 0: m = 0 (Ellis, `W = 1.1819697265`), m = 0.3 (no real root), m = 0.4 (`0.0107401464`), m = 1 (as PL1, R1) | #223 S_m0, S_m0.3, S_m0.4, S_m1 | R1 `1e-6` relative; R2 `2e-9` at m = 0 |
| PL3 | the new horizonless-P0 class at `q = 0, m = 0` (Ellis) | `W = 1.1819697265` | R1 `1e-6`, R2 `2e-9` |
| PL4 | the original B class through the dispatcher: B1_q0.5 R1 (`0.0066584736`, `0.2860120306`, Sturm 2) | #223 | R1 `1e-6` |
| PL5 | #223's P1, P3, P4 (`bounce.py planted`, `planted_low`, `planted_complex`) once each | as #223 | as #223 |
| PL6 (continuity, not a truth) | N path at `m = 1`: `p = −0.02` against `p = +0.02` (R1, same code) | same count; `|ΔW|/W ≤ 5e-2` for each root of the strong mode | declared as stated |

A control that fires on real data (a planted case that fails, a check that fails at a member) stops the work until the cause is known.

### 0.5 Controls (mutations), each run once and must fire

`bounce_members.py controls` runs each `--mutate=` and asserts that it exits 1 on its target.

- Checks: `rn_A`, `rn_L`, `rn_V`, `rn_Ap`, `rn_xh`, `rn_RL`, `family_ned`, `sym_printed`, `bbs_B0`, `elec_T` (table in 0.1).
- Counts (the mutated R1 run against the unmutated R2 record fails R, as #223's agreement controls): `ned_off` on R_m1_Q0.6, on P0_q0.7 and on
  N_m1_p−0.1; `rn_RL_Q` (drops the Q² part of `RΛ_R`) on R_m1_Q0.6.
- Sturm and spectral: `sturm_sign` on R_m1_Q0.6 (Sturm ≠ shooting); `spec_sign` on R_m1_Q0.6 (S6 fails).
- #223's controls that bear on this path, once each, with its stored results as base: `eps`, `throat_wall`, `rmax` (P1), `scan_range`, `sturm_sign`, `spec_sign`,
  `hz_start`, `ned_off`, `rmax_low`.

### 0.6 What the answer to [BBS12]'s question will rest on

Only on the counts of the members in 0.2, through S10 (a Maxwell electric field gives the same radial equation as a magnetic field of the same
q² = q_e²). It does not cover non-radial modes, p < 0 wormholes with an AdS end (no count), m < 0, the regions beyond the outermost horizon, or electric
fields in the source of [BW22] (that source has none; [BW22] say an electric NED analogue loses analyticity).

### 0.7 References checked

[BW22] K. A. Bronnikov, R. K. Walia, "Field sources for Simpson–Visser space-times", PRD 105, 044039, arXiv:2112.13198 (arXiv abstract page: title, authors,
DOI 10.1103/PhysRevD.105.044039; the equations quoted are from the arXiv source (v1 TeX) Secs. II–III: RN-SV metric, (T00)–(T22), `ρ + P⊥`, (L-fin), (V-fin)). [BBS12] S. V. Bolokhov,
K. A. Bronnikov, M. V. Skvortsova, CQG 29, 245006, arXiv:1208.4619 (arXiv abstract page: title, authors, DOI 10.1088/0264-9381/29/24/245006; equations (B′x), (B), (B_0), (p-m), (V_x)
and the symmetric and asymmetric configurations read from the arXiv source). The code of neither paper was run.

### 0.8 Amendments (declared after the first runs of record; the sections above are unchanged)

- **A1, supplementary spectral grid S-C.** The declared grids S-A (N = 401) and S-B (N = 801) of #223 failed S6 at throat members with a mode of W ≳ 1 (R m = 0, Q = 0.5: shooting 1.809323,
  spectral 1.7556; Q = 1.5: 5.8687 against 2.4790) because the box X = 45 or 90 leaves about one grid point per decay length. A scratch run with X = 12 and 6 returned 5.8683 and 5.8687. `spectralx` adds the grid
  S-C (N = 1201, box X = max(6, 15/W_min), W_min = 0.3 where the shooting finds no real root) with the same pass rule. The S-A and S-B verdicts are reported as they came out; S-C is additional.
- **A2, throat arc.** The shooting of #223 continues Y through the throat on a half circle of radius `delta` (0.3 for a throat in the static region), which is only the continuation along the real axis
  if A has no zero in the upper half disk (A = 0 is a regular singular point of the equation with non-integer exponents). The S6 check found a mismatch at P0 q = 0.82 (spectral pair 0.160234, 0.160620; shooting
  one root at 0.0364); A has a zero near x = 0.196i there. `check` now computes the winding number of A on the boundary of the half disk for every throat member (S11); 0 for all but P0 q = 0.82 at `delta` = 0.3.
  The amended member `P0_q0.82@d0.1` uses `delta` = 0.1 (the class `BBSW` takes the radius from `at_throat`). The run at `delta` = 0.3 is kept and reported as invalid; its R2 run was stopped after 51 minutes.
- **A3, the horizon polish.** `bounce.Bg._taylor_setup` finds the mpmath horizon with a secant from one point, which diverges at N m = 2, p = −0.1; the class `BBSB` brackets it (±1e-6, Anderson). Same root, to 1e-15.
- **A4, harness slips before the counts of record** (first attempts kept in the raw logs, `*.firstattempt.log` and `check.*attempt.log`): the planted-case parser read the "count" column of `bounce_output.txt`
  as the Sturm column (PL2 m = 0, 0.3, 0.4 then failed on the Sturm field only; the roots agreed to 1e-9); the symbolic Einstein-tensor step of S1R was replaced by the rational
  substitution x = (z − 1/z)/2, R = (z + 1/z)/2 after the sympy simplification of the first version did not finish in 25 minutes; `S2R` compared P0 with a float m (p ~ 1e-16 gives a 1e-9 asymmetry at x = −3000), now exact in mpmath.
  The counts of record were started after PL1, PL2 R1, PL3 R1 and PL4 had passed; PL2 R2, PL3 R2 and PL6 finished while they ran and all passed.
- **A5, processes.** At most 4 count processes ran; for a few minutes a fifth process (a control or spectral run) ran beside them.
- **A6, fine scan.** The sign-change search on the declared log grid (80 and 200 points over [1e-3, 8], a cell is 9 % and 4.5 % wide) cannot separate two roots closer than a cell. At `P0_q0.82@d0.1` the
  shooting found none on the declared grid (R1; its R2 run was stopped after 2 minutes, it would have repeated the grid), while the spectral check found a pair 0.25 % apart. `count --wlo --whi --nW` scans a narrower
  range: W ∈ [0.15, 0.17], 121 points, R1 and R2.
- **A8, the R locus with ρ_h = 0.** Section 0.2 says "R at Q² = 2m − 1 (outermost)". The roots of R² − 2mR + Q² = 0 at Q² = 2m − 1 are 1 and 2m − 1, so the throat horizon is the outermost one only for 1/2 ≤ m ≤ 1; for m > 1 it is the inner horizon and the outer region is counted (no counted member is on the locus). `members` prints this.
- **A7, direct real-axis check.** `direct` integrates the even and the odd solution regular at x = 0 outward along the real axis (no arc, no spectral grid; it shares the coefficients and the decaying solution with `bounce.py`) and
  takes the Wronskian with the decaying solution. It is a diagnostic with no declared tolerance (start at x = 1e-3, R1 settings); it was run at P0 q = 0.82, 0.77 and R m = 0, Q = 1.5.

## Result (#238)

- **All 28 counted members have at least one growing radial mode** (*numerical evidence*): 12 RN–SV members of [BW22]'s source, 9 members of the symmetric p = 0 family of [BBS12] (q = 0.3 … 1.2; the near-critical q = 0.82 needed an amendment, A2) and 7 members with p < 0
  (m = 0.725, 1, 2; p = −0.004 … −1). None is stable. At the wormholes with no real root (R (0.3, 0.1), (0.3, 0.25); P0 q = 0.5, 0.7) there is a **complex-conjugate pair** (C1: 4 of 4 confirmed by complex shooting, R1 and R2, λ to 1e-9 of the spectral value).
- **Black holes, 18 members (x_h ≥ 0):** two real growing modes at 15 (a strong one, W = 0.092 … 0.19, and a weak one, W = 4.5e-4 … 1.0e-2) and one at 3 (R (2, 1.85), (2, 1.95): W = 0.0881, 0.0826; N (1, −0.5): 0.1594).
  Sturm = main stage + low stage at all 18; the shooting in W ∈ [1e-3, 8] alone misses the weak mode at 4 members (S9 as worded is **not met** there, as in #223; the low stage finds it).
- **p = 0 family, from the Ellis wormhole** (q = 0, one mode, W = 1.1820, #223) **to q = 1.2:** growing modes at every q tested; the mode count is not monotonic (2 real at 0.3, a complex pair at 0.5 and 0.7, 1 real at 0.77, a near-degenerate real pair 0.16023, 0.16062 at 0.82, two real above the critical charge q_c = 0.825516).
- **[BBS12]'s question** (do electric fields stabilize the unstable members?): on these members, no. A Maxwell electric field gives the same radial equation as a magnetic field with q² = q_e² (S10, *checked symbolically*), so the counts are those of electrically charged members of the same
  metrics. Coverage and limits are in Sec. 5.
- **Counts agree at two resolutions** at all 27 members that have both (R1 against R2, max relative difference 5.4e-8 in the main stage, 1.2e-7 in the low stage; declared 1e-6, 1e-4). P0 q = 0.82 has R1 and R2 only for the amended fine scan (2.6e-10).
- **S6 as declared is not met at 12 of 28 members** (Sec. 3: 4 complex pairs, 2 weak modes, 3 resolution failures of the declared boxes at W ≳ 0.2 with a throat, 1 invalid shooting count, 2 at S-B only); with the supplementary grid S-C of amendment A1 it is met at 22 of 28 and not at the 4 complex pairs, R (1, 0.9) (1.1e-4 against 1e-4 on a mode of W = 1.1e-3) and P0 q = 0.82 declared.
- **A discrepancy in the method of #223 was found:** the throat arc of radius 0.3 is not the real-axis continuation when A has a complex zero inside it. It happens at P0 q = 0.82 only (S11); the count there was 1 (wrong) and is 2. The other wormhole members have none (S11, winding number 0).
- **Printed equations that disagree with their derivation:** [BW22]'s (T11) evaluated form (r⁴ for r⁶; the general forms of T00 and T11 have a sign wrong) and [BBS12]'s "m = (2/3)πq²" for p = 0 (Sec. 4). Neither enters V, L or the counts.
- No member has ρ_h = 0 among those counted; the loci are P0 q = q_c = 0.825516 (m = 0.713641) and R at Q² = 2m − 1 with 1/2 ≤ m ≤ 1 (A8); they are listed, not counted (#249).

## 1. The counts

W in units 1/b (b = throat radius). R2 values, 6 digits; the 10-digit values, the R1 values and every verdict are in `bounce_members_output.txt`. "Sturm" is the number of nodes of the zero-energy solution (x_h ≥ 0 only). κ is the surface gravity A′(x_h)/2.

### R, black holes (the source of [BW22], metric charge Q)

| id | (m, Q) | x_h | κ | real modes, W ∈ [1e-3, 8] (R2) | real modes, W ∈ [1e-5, 1e-3] | Sturm | complex pair (Re W ± i Im W) | S6, S-A and S-B / S-C |
|---|---|---|---|---|---|---|---|---|
| R_m1_Q0.3 | (1, 0.3) | 1.67865 | 0.21466 | 0.177439 | 0.000445611 | 2 | - | met / met |
| R_m1_Q0.6 | (1, 0.6) | 1.49666 | 0.2053 | 0.00156964; 0.176067 | - | 2 | - | not met / met |
| R_m1_Q0.9 | (1, 0.9) | 1.03043 | 0.15172 | 0.00111422; 0.161108 | - | 2 | - | not met / not met |
| R_m2_Q1 | (2, 1) | 3.59558 | 0.11981 | 0.0944752 | 0.000454671 | 2 | - | met / met |
| R_m2_Q1.7 | (2, 1.7) | 2.88518 | 0.10676 | 0.0918329 | 0.000673814 | 2 | - | met / met |
| R_m2_Q1.85 | (2, 1.85) | 2.5724 | 0.092986 | 0.0881203 | - | 1 | - | met / met |
| R_m2_Q1.95 | (2, 1.95) | 2.2305 | 0.067868 | 0.0826463 | - | 1 | - | met / met |

### R, wormholes

| id | (m, Q) | x_h | κ | real modes, W ∈ [1e-3, 8] (R2) | real modes, W ∈ [1e-5, 1e-3] | Sturm | complex pair (Re W ± i Im W) | S6, S-A and S-B / S-C |
|---|---|---|---|---|---|---|---|---|
| R_m0.3_Q0.1 | (0.3, 0.1) | - | - | none | - | - | 0.402757 ± 0.384727i | not met / not met |
| R_m0.3_Q0.25 | (0.3, 0.25) | - | - | none | - | - | 0.422842 ± 0.359882i | not met / not met |
| R_m0.3_Q0.6 | (0.3, 0.6) | - | - | 1.04679 | - | - | - | met / met |
| R_m0_Q0.5 | (0, 0.5) | - | - | 1.80932 | - | - | - | not met / met |
| R_m0_Q1.5 | (0, 1.5) | - | - | 5.86874 | - | - | - | not met / met |

### P0, p = 0, m = πq²/3

| id | (q, m = πq²/3) | x_h | κ | real modes, W ∈ [1e-3, 8] (R2) | real modes, W ∈ [1e-5, 1e-3] | Sturm | complex pair (Re W ± i Im W) | S6, S-A and S-B / S-C |
|---|---|---|---|---|---|---|---|---|
| P0_q0.3 | (0.3, 0.09425) | - | - | 0.213137; 0.94438 | - | - | - | not met / met |
| P0_q0.5 | (0.5, 0.26180) | - | - | none | - | - | 0.492708 ± 0.232688i | not met / not met |
| P0_q0.7 | (0.7, 0.51313) | - | - | none | - | - | 0.291350 ± 0.284508i | not met / met |
| P0_q0.77 | (0.77, 0.62088) | - | - | 0.0647446 | - | - | - | met / met |
| P0_q0.82@d0.1 | (0.82, 0.70414) | - | - | 0.1602339811; 0.1606197347 (fine scan, R1 and R2 agree to 2.6e-10) | - | - | - | met / met (S-A, S-B and S-C against the fine-scan roots) |
| P0_q0.82 (declared, δ = 0.3) | (0.82, 0.70414) | - | - | 0.0364263 (R1 only; R2 stopped) **invalid, A2** | - | - | - | not met / not met |
| P0_q0.85 | (0.85, 0.75660) | 0.416045 | 0.13099 | 0.0105451; 0.189655 | - | 2 | - | met / met |
| P0_q0.9 | (0.9, 0.84823) | 0.768646 | 0.18417 | 0.00752078; 0.193651 | - | 2 | - | met / met |
| P0_q1 | (1, 1.04720) | 1.31397 | 0.19312 | 0.00416348; 0.172206 | - | 2 | - | met / met |
| P0_q1.2 | (1.2, 1.50796) | 2.35911 | 0.15385 | 0.00174443; 0.125592 | - | 2 | - | S-A only / met |

q = 0.82: the declared shooting (δ = 0.3) found one root at 0.0364263 and was wrong (Sec. 3). The count of 2 is from the amended arc δ = 0.1 with the fine scan, from the spectral check (S-A, S-B, S-C: 0.160234, 0.160620) and from `direct` (even 0.160232, odd 0.160620).
q_c = 0.825516, m_c = 0.713641 (ρ_h = 0, not counted). The wormholes q = 0.3 … 0.82 have no horizon; the black holes have x_h > 0.

### N, p < 0 (AdS far end, q = √((3m − p)/π))

| id | (m, p, q) | x_h | κ | real modes, W ∈ [1e-3, 8] (R2) | real modes, W ∈ [1e-5, 1e-3] | Sturm | complex pair (Re W ± i Im W) | S6, S-A and S-B / S-C |
|---|---|---|---|---|---|---|---|---|
| N_m1_p-0.02 | (1, -0.02, 0.98046) | 1.18685 | 0.1939 | 0.00464459; 0.177573 | - | 2 | - | met / met |
| N_m1_p-0.1 | (1, -0.1, 0.99336) | 1.15149 | 0.18799 | 0.00433024; 0.175714 | - | 2 | - | met / met |
| N_m1_p-0.25 | (1, -0.25, 1.01711) | 1.07645 | 0.17357 | 0.00303993; 0.171281 | - | 2 | - | met / met |
| N_m1_p-0.5 | (1, -0.5, 1.05550) | 0.902312 | 0.12864 | 0.159387 | - | 1 | - | met / met |
| N_m2_p-0.1 | (2, -0.1, 1.39345) | 3.38539 | 0.12031 | 0.095722 | 0.000948662 | 2 | - | met / met |
| N_m2_p-1 | (2, -1, 1.49271) | 3.28275 | 0.11884 | 0.00106312; 0.0954844 | - | 2 | - | S-A only / met |
| N_m0.725_p-0.004 | (0.725, -0.004, 0.83282) | 0.188211 | 0.063602 | 0.00622027; 0.176109 | - | 2 | - | met / met |

## 2. S9

At the 18 black holes: Sturm = shooting in [1e-3, 8] at 14. **S9 as worded is not met at 4:** R (1, 0.3), R (2, 1), R (2, 1.7) and N (2, −0.1): shooting in [1e-3, 8] finds one root, Sturm finds two, and the low stage finds the second at W = 4.45611e-4, 4.54671e-4, 6.73814e-4, 9.48662e-4 (R1 and R2 agree to 1.2e-7 at most). With it,
main + low = Sturm at all 18. At R (2, 1.85), (2, 1.95) and N (1, −0.5) Sturm = 1 = the root in range; at the other 11 members Sturm = 2 = the two roots in range. No mode with W < 1e-5 is needed at any member.

## 3. S6, the complex pairs and the throat contour

S6 as declared (S-A: N = 401; S-B: N = 801; the rule of `bounce.SPEC`) is met on both grids at 16 of 28 members, at S-A only at 2 (P0 q = 1.2 and N (2, −1): a weak mode of W = 1.7e-3, 1.06e-3 off by 6e-4, 9e-3 against 1e-4), and not met at 10. Causes:

| members | S-A, S-B | cause | S-C (amendment A1) |
|---|---|---|---|
| R (0.3, 0.1), R (0.3, 0.25), P0 q = 0.5, 0.7 | not met | **complex eigenvalues** with Re λ > 1e-3 and no real root; C1 refines each by shooting at complex W: W = 0.402757 ± 0.384727i, 0.422842 ± 0.359882i, 0.492708 ± 0.232688i, 0.291350 ± 0.284508i (R1 v R2 ≤ 4.1e-10; λ against the spectral value ≤ 7.1e-10) | not met (the pair is found, the count of real modes agrees) |
| R (1, 0.6), R (1, 0.9) | not met | weak real mode (W = 1.57e-3, 1.11e-3): the declared box X = 7.6e3 … 2.2e4 with N = 401, 801 is too coarse, the spectral W is off by 17 to 18 % and 170 to 182 % | met at (1, 0.6); not met at (1, 0.9) (1.1e-4 against 1e-4) |
| R (0, 0.5), R (0, 1.5), P0 q = 0.3 | not met | **resolution:** the mode has W = 1.81, 5.87, 0.2131 / 0.9444 and the box X = 45 or 90 has 1 to 3 grid points per decay length; a scratch run at X = 12 and 6 gave 5.8683, 5.8687 (shooting 5.868742) | met (7.7e-7 at worst) |
| P0 q = 0.82 (declared, δ = 0.3) | not met | the shooting count is invalid (below) | not met; met for the amended member |

**The throat contour.** `bounce.py` continues Y through a throat in the static region on the half circle |x| = 0.3 in the upper half plane. The equation is singular at the zeros of A (exponents ±W/A′ at a simple zero, not integers). The half circle is the continuation along the real axis only if A has no zero in the half disk between them.
S11 computes the winding number of A on that boundary at every throat member: 0 at all but P0 q = 0.82, where A(0) = 0.0133 and A has a zero near x = 0.196i (1 inside). At the declared δ = 0.3 the shooting found one root at 0.0364263, where the spectral check finds two (0.160234, 0.160620). With δ = 0.1 (no zero inside) the declared grid
finds none: the two roots are 0.24 % apart and lie in one 9 % cell, so the sign change cancels. The fine scan (121 points in [0.15, 0.17]) finds both, R1 and R2 to 2.6e-10 (even and odd Y, 2 and 0 nodes); `direct` finds 0.160232 (even) and 0.160620 (odd). The declared run at δ = 0.3 is kept in `results/`; its R2 run was stopped after 51 minutes.
S11 was run for this note's members only; #223's throat members were not checked for this (follow-up).

## 4. Printed equations that disagree with their derivation

Found by `check` (S1R) against an independent Einstein tensor; reported, not corrected, and without effect on V, L(F) or the counts, which pass S1R in full.

- [BW22] (T11), evaluated form: `(1/r⁴)[a⁴ + x²(a² + Q²)]` is dimensionally inconsistent; with `1/r⁶` it equals −G^x_x for the RN-SV metric (residual 0, symbolic in m, Q). (arXiv TeX v1; the published version was not read.)
- [BW22], the general forms printed before the evaluated ones: `T^t_t = −G^t_t = (1/r²)[1 − A(2rr″ + r′²)) + A′rr′]` and `T^x_x = −G^x_x = −(1/r²)[1 − A′rr′ − Ar′²]` do not agree with the Einstein tensor of the metric (T00: the sign of the A′rr′ term; T11: the overall sign; the parenthesis in T00 is also unbalanced). The form that agrees is `(1/r²)[1 − A(2rr″ + r′²) − A′rr′]` and `+(1/r²)[1 − A′rr′ − Ar′²]` (T = G of the routine used here, which has the opposite Ricci sign to theirs).
  The printed general (T22), the evaluated (T00) and (T22) and ρ + P⊥ agree.
- [BBS12], symmetric configurations: "B(x) is even if and only if p = 0, hence m = (2/3)πq²". (p-m) gives m = πq²/3 and their q ≈ 0.825, m ≈ 0.713 agree with that. The printed formula fails the evenness check (`sym_printed`).

## 5. [BBS12]'s question, from these counts only

**Question** ([BBS12], end of Sec. 5): can electric or magnetic fields stabilize the unstable scalar-vacuum wormholes and black universes?

**Answer from the counts.** Of the 16 members of [BBS12] counted here (p = 0: q = 0.3 … 1.2, 9 members, q = 0.82 with amendment A2; p < 0: 7) none is stable. The p = 0 family is continuous with the unstable Ellis wormhole at q = 0 (#223: one mode, W = 1.1820): a magnetic charge q > 0 keeps a growing mode at every q tested,
and so does a charge with a horizon (q > q_c). For a Maxwell *electric* field the radial equation is the same as for the magnetic field with q² = q_e² (S10: Gauss law, `T^μ_ν = (Q_e²/r⁴) diag(1, 1, −1, −1)` for all radial perturbations, `T_tx = 0`), so the electric analogue has the same counts. The 12 RN–SV members of [BW22] (source: phantom scalar plus a magnetic NED field; no electric field exists in it) are all unstable too.

**Not covered.** Non-radial perturbations; p < 0 members with no horizon (an AdS end and a wormhole: no count, a boundary condition at the AdS end is needed: #218); p > 0 beyond #223; m < 0; members between those listed (the mode count is not monotonic: complex pairs and a near-degenerate pair appear on the p = 0 line, so a stable member could sit between two listed ones);
the c = −1 stable member of #212, whose charged continuation (B2) was counted in #223; electric fields that are not Maxwell (no NED with an electric field is available for [BW22]'s metrics); complex modes at members where the spectral grids do not see them (the complex search is local to the spectral eigenvalues, no argument-principle count); and any statement about formation or about the region beyond the outermost horizon.

## 6. Checks and controls

| check | what | result |
|---|---|---|
| S1R | closed forms of the RN-SV source against the field equations; [BW22] (L-fin), (V-fin) both forms, (T-phi), (T-F), against G; printed forms | 81 PASS lines in `check`, 5 DISC lines (the discrepancies of Sec. 4 and S11 at q = 0.82) |
| S2R, S3R | float64 backgrounds of R, P0, N against mpmath 40 digits; horizons | 9.3e-13 (declared 1e-11); 8.3e-40 (declared 1e-30) |
| S4R, S8, S5 | `derive_master` run once; family coefficients and `V̂` of R (4 members) and of BBS at p < 0 (2 members) | ≤ 4.8e-28 (family and `V̂` of u, declared 1e-25); class `V̂` 1.2e-14 (declared 1e-11) |
| S1P | P0 even at p = 0, m = πq²/3; B(+∞) = 0, B(−∞) = −πp | 0 |
| S10 | electric Maxwell field on the perturbed metric | 0 |
| S11 | winding number of A in the throat half disk | 0 at every counted wormhole except P0 q = 0.82 at δ = 0.3 (1); 0 at δ = 0.1 |
| PL1 | S_m1 through unmodified `bounce.py`: R1, R2, low, Sturm | 0.17745354590 (R1), 0.17745354591 (R2) against 0.1774535459; low 1.0558084e-4 against 1.055808e-4; Sturm 2 |
| PL2 | R at Q = 0: m = 0, 0.3, 0.4, 1 (R1), m = 0 (R2) | all within 2e-9 (R2) or 1e-6 (R1) of #223's rows; m = 0.3 no real root |
| PL3, PL4 | horizonless P0 class at q = 0 (Ellis), R1 and R2; B1_q0.5 through the dispatcher | 1.1819697263 (R1), 1.1819697265 (R2); 0.0066584733, 0.2860120306 |
| PL6 | continuity at m = 1, p = ±0.02 | same count (2 real); W 0.004645 / 0.004742, 0.17757 / 0.17840 (2 %, 0.5 %, declared 5 %) |
| controls | 12 check mutations; `ned_off` on 3 members, `rn_RL_Q`, `sturm_sign`, `spec_sign` on count paths; 9 of #223's controls | all fire (log in the raw folder) |

The first attempts of PL2, S1R and S2R and the 25-minute symbolic run are in the raw `logs/` (Amendment A4).

## 7. What this does not show

- Only radial (ℓ = 0) perturbations in the static region outside the outermost horizon; counts of the members listed, nothing between them; no rigorous bound.
- A real-root count rests on the sign-change search (grid 9 %, 4.5 %), a range-free Sturm count at x_h ≥ 0 and the spectral check; the P0 q = 0.82 case shows that two roots closer than a grid cell can be missed by shooting alone. At the throat members the spectral check is the safeguard and it is not rigorous.
- Complex pairs are searched only near the spectral eigenvalues.
- The members with an AdS end and no horizon (p < 0 wormholes), the electric NED, m < 0 and the p > 0 members beyond #223 are not computed. Formation from collapse is not addressed.
- [BW22] note that the stability of the same geometry may depend on the source: these results hold for the sources above.

## Reproduce

From this directory, with `~/venv/bin/python` (OMP_NUM_THREADS=1, nice 10):

```
bounce_members.py members; bounce_members.py check; bounce_members.py planted [PL1_R1 ...]; bounce_members.py jobs
bounce_members.py count ID --res=R1|R2 [--stage=low] --out=...  (112 runs; P0_q0.82@d0.1 with --wlo=0.15 --whi=0.17 --nW=121)
bounce_members.py report DIR --complex=complex_1.json; bounce_members.py spectral DIR; bounce_members.py spectralx DIR; bounce_members.py complex ID ... --out=...
bounce_members.py direct P0_q0.82 0.14 0.18 41; bounce_members.py controls --base=DIR [--only=...]; bounce_members.py controls223 --base=I223 results
```

`bounce_members_output.txt` is these outputs assembled from negative-mass-raw `I238-negative-mass-sprite2`. Run times on this machine: a main-stage R2 count 1.5 to 11 minutes (P0 wormholes 10 to 11), R1 20 s to 80 s, low stage 20 s to 3 minutes, `check` 1 minute, S6 1 to 2 minutes per six members.

## References

- [BW22] K. A. Bronnikov, R. K. Walia, PRD 105, 044039, arXiv:2112.13198; [BBS12] S. V. Bolokhov, K. A. Bronnikov, M. V. Skvortsova, CQG 29, 245006, arXiv:1208.4619; [SV19], [BKZ12] as in #223. Title, authors and DOI of [BW22] and [BBS12] were checked on arxiv.org; the equations were read from the arXiv source (TeX).

## Coordinator's review (#238)

- **Scope.** The branch adds this note, `bounce_members.py` and its output, and one pointer line at the end of README §9, as
  the task allowed; `bounce.py` is unchanged. The design (§0.1 to §0.7) was saved at 18:06 UTC on 2026-12-23, before any run
  of record. §0.8's amendments were declared after the runs they concern, and each says so.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10): `check` exits 0 with 81 PASS and 5 DISC lines, each equal to a line
  of [bounce_members_output.txt](bounce_members_output.txt), in 60 s. `check --mutate=rn_A` exits 1 with S1R failing. The
  112 count runs were not rerun. Raw: `I238-negative-mass-sprite2/mac_review`.
- **Reading.** "No member is stable" needs one growing mode per member, so the S6 and S9 misses bear on the number of modes,
  not on that claim. At the four wormholes whose only growing modes are complex pairs (R (0.3, 0.1), (0.3, 0.25), P0 q = 0.5,
  0.7), the instability rests on the same continuation through the throat as #223's pairs, which is not self-adjoint and is
  not independently checked. #236 recounts S's pairs by the argument principle, and #237 evolves S at m = 0.3.
- **The method's miss at P0 q = 0.82** (the throat arc enclosing a zero of A, then a pair inside one grid cell) is a
  discrepancy in #223's method, found by S6 and reported, not fixed in `bounce.py`.
- **Printed equations.** The three disagreements of §4 are recorded here only; no author was contacted.
- **Status.** Every count is numerical evidence, and the algebra of `check` is checked symbolically.
