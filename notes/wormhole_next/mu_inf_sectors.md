# The even sector and complex μ of the D = ∞ inner Stokes problem (#362)

Status words as in [`../../AGENTS.md`](../../AGENTS.md): **numerical evidence**, **conjecture**, **conditional**. Raw data:
negative-mass-raw `I362-negative-mass-sprite1/` (README: machine and commands). Script:
[`mu_inf_sectors.py`](mu_inf_sectors.py) (imports [`mu_inf_stokes.py`](mu_inf_stokes.py) of #34, unchanged), output of record
[`mu_inf_sectors_output.txt`](mu_inf_sectors_output.txt). choptuik-large-d (CLD) at 4a0f3829b is imported read-only through #34
(`CLD_CLONE=~/cld360`), #34's refined backgrounds `bg_M3_run01.json`, `bg_M5_run01.json` are read from `RAW34` (a folder given
explicitly, no default).

## 1. Design (written and saved as `DESIGN.md` beside the raw output before any run of record)

### 1.1 Premise, checked before the design

- `mu_inf_stokes.md` solves the odd-harmonic sector on the real axis only; its "Not done" line lists complex μ and a winding
  count. **Confirmed.**
- The even sector was scanned once at M = 3 (`expl_even_M3`, zeros −1.0103, −1.99991 and −2.3169, step 0.1, no declared
  criterion). **Confirmed** (raw `I34-mac/expl_even_M3.log`).
- K2 (planted heat equation in the even class, zeros −1, −2, −3) is a check of `mu_inf_stokes.py check`; its lines are in
  `mu_inf_stokes_output.txt` (2×10⁻¹¹ at M = 3, 1.1×10⁻¹¹ at M = 5). **Confirmed.** It is repeated here through this code.

### 1.2 Pilots that precede this design (not runs of record; raw `pilot_*`)

| pilot | what it showed | what it changed |
|---|---|---|
| `pilot_time` (inline) | one #34 determinant takes 1.3 to 2.4 s here | the cost plan of 1.9 |
| `pilot_even_noise_M*_k*` | even class, #34's rule |k| ≤ M + 1: M = 3 (|k| ≤ 4) resolves; **M = 5 (|k| ≤ 6) does not**: the other part of det S is 0.14 to 6.4 times its value at six points. M = 5 with |k| ≤ 4 resolves except next to the zero near −1 | the even sector at M = 5 is run with |k| ≤ 4, and |k| ≤ 6 is run once to record its failure; M = 3 is run with |k| ≤ 4 and |k| ≤ 2 |
| `pilot_count_*` | a first count with 9 initial points per edge gave +3 (odd, M = 3) and −2 (even, M = 3); M = 5 odd hit the point cap on its top edge | the phase of f turns by 0.7 to 0.9 rad per 0.1 of Im μ (`pilot_phase_*`), so 9 points alias. These counts are not used. Initial spacing is 0.1 on every edge (1.5) |
| `pilot_edge_*`, `pilot_re_noise_*` | the conjugate mismatch (1.4) of the M = 5 odd determinant is 10⁻⁶ at Im μ = 0.6, 2×10⁻² at 3.6 and above 1 at Im μ = 5.7 (Re μ = −0.3 to 1); it falls with Re μ (4×10⁻⁷ at Re μ = 6). The even class at M = 5 with |k| ≤ 4 and both classes at M = 3 stay below 10⁻³ up to Im μ = 5.7 | the strip height is chosen by a declared probe (1.5), not fixed at 1.5ω |

### 1.3 Definitions

- **ω** is `Stokes.w` = W0·x[1], the θ = ωτ frequency of the background in #34's inner variables: 3.8818 (M = 3) and 3.8192
  (M = 5). Test-field harmonics ν enter as s_ν = μ + iνω. A shift of μ by 2iω relabels ν → ν + 2 and leaves a class
  unchanged; this is the repeat "μ + 2ikω" of `wormhole_next.md` §1.2, which fixes ω without Δ. The even class (ν even) at real μ is
  the line Im μ = ω of §6.2.
- **Sectors.** *odd*: ν = ±1, …, ±M (the sector of the boost). *even*: ν = 0, ±2, …, ±kmax (kmax in 1.2). Each sector is scanned
  in its own coordinate μ, |Im μ| < 1.5ω (3ω high against the repeat 2ω: exponents appear once or twice; the copies are not
  expected to agree, since the Galerkin set is not invariant under the shift).
- **Continuation of det S.** The equations are real in θ space and the background is real, so conjugating a solution at ξ̄ gives
  one at μ̄ with the harmonics reversed: Y⁻(μ) = conj(Y⁺(μ̄)) reversed. #34 uses μ̄ = μ. Here Y⁺ is integrated at μ and at μ̄,
  J(μ) = Y⁺(μ) − conj(Y⁺(μ̄) reversed), demixed as #34 does (the factor r₁^{2μ} analytic and the same for both parts), and
  f(μ) = det S, times −i when the number of harmonics is odd (the even sector), so that f is real for real μ. f is analytic;
  f(μ̄) = conj f(μ). The argument principle uses g = f / (|f| r₁^{2μ n}/|r₁^{2μ n}|) with n the number of harmonics: the
  removed factor is entire and zero-free, and its phase 2n Im μ ln r₁ has no net change on a contour that starts and ends on
  the real axis.
- **Conjugate mismatch** m(μ) = |f(μ̄)/f(μ) − 1| after the conjugation, i.e. |f(μ̄) − conj f(μ)|/|f(μ)| (zero in exact arithmetic;
  the two values come from separate integrations). It measures the noise of f at μ.

### 1.4 What each part computes

**(A) Even sector on the real axis.** Real value of f on μ ∈ [−4, 0.2], step 0.1; Brent (xtol 10⁻¹²) on every sign change. A sign
change counts as a zero when |value| > 3 |other part| at both bracket ends; otherwise it is listed as rejected (noise).
Cases: (M, kmax) = (3, 4), (3, 2), (5, 4), and (5, 6) once. Grid of #34: r₁ ∈ {0.18, 0.20, 0.22} × rtol ∈ {10⁻¹², 10⁻¹³}.
Per case: the zeros, μ_M the mean over the grid and S_M its half range, for each zero near −1 and near −2.

*Sign of the departure from −1.* D_M = μ_M + 1 for the zero near −1. Bar B₅ = E₅ + S₅ with E₅ = |μ₅ − μ₃|/(ρ_c − 1), the pair
(M = 3, kmax 4) → (M = 5, kmax 4), and ρ_c the contraction of #34's K4 error at λ = 2 between M = 3 and 5, read from
`RAW34/run_check.jsonl` (6.8×10⁻³ and 3.5×10⁻⁴: 19.5). ρ_c is borrowed from the odd sector: it is not calibrated for the even
one, and the note says so. The sign at M = 5 is **decided** when |D₅| > B₅ and **undecided** otherwise. At M = 3 there is no
M − 2 pair: D₃ and its sign are listed, with S₃, and not decided. The same rule applies to the zero near −2.

*Argument-principle count on the real window* (M = 3 and 5, kmax 4): rectangle [−4.1, 0.25] × [−0.3, 0.3]. Pass: N equals the
number of accepted real zeros (a complex pair near the axis, or a missed real pair, makes it differ; either is reported).

**(B) Complex μ.** Argument principle on the rectangle [a, R] × [−h, h], by the upper half contour (R, 0) → (R, h) → (a, h) →
(a, 0) and N = (phase change)/π, valid because f(μ̄) = conj f(μ) and f is real at a and R.
- **The boost** sits at μ = 0 on Re μ = 0. The left edge is at a = −0.3 (odd) and a = −0.5 (even); the contour never touches 0,
  and the nearest other known zero is 0.96 away (odd) and 0.5 away (even, −1.0103). Right edge R = 6.0 (as the finite-D counts,
  §1.3 of `wormhole_next.md`). Expected: odd N = 1 (the boost), even N = 0.
- **Height.** h = hf·ω with hf the largest of 1.5, 1.25, 1.0, 0.75, 0.5, 0.25 such that m ≤ 0.05 at the probe points
  μ = a + i·0.25 j ω, j = 1 … 6, for all j ≤ 6·hf/1.5·… (every probe point at or below h). hf < 1.5 is reported as a limit of the
  result, not as a result for the strip.
- **Valid count**, all of: N within 0.15 of an integer; m ≤ 0.2 at every contour point; no edge reaches 4000 points; the same
  N at initial spacing 0.05 (run at M = 3 for both sectors, and at M = 5 when time allows). Otherwise "not resolved": no claim.
- **Sampling.** Initial spacing 0.1 on every edge; any step above π/4 is bisected.
- **Reading.** N = expected: "no zero in the rectangle besides the boost". N above: extra zeros, localized by splitting the
  rectangle (counts on sub-rectangles) and polished by Müller's method on f; reported with their location. N below: not
  resolved, reported as a discrepancy. The result is **numerical evidence** for the rectangle, the truncation, the (r₁, rtol)
  used, and no more: it is not a statement about Re μ > 6.
- Left region [−3.5, a] × the same strip is counted if time remains (not an acceptance item).

### 1.5 Controls and planted cases (rules fixed now; a control that fires on real data stops the work until the cause is known)

| tag | what | known answer | pass rule |
|---|---|---|---|
| Q0a | f at real μ equals #34's `Stokes.det` (M = 3; odd and even; μ = −0.5, 0.2; both integrations forced through the pair path) | same number | relative difference < 10⁻¹² |
| Q0b | f(μ + 10⁻⁶ i) against f(μ) (a different pathway to the real axis) | analytic: ratio 1 + O(10⁻⁶ |f′/f|) | \|ratio − 1\| < 10⁻³ at μ = −0.5, 0.2, odd and even, M = 3 |
| Q1 | conjugate symmetry off the axis at μ = −0.7 + 1.0i, 0.3 + 2.5i, −0.5 + 5.0i (M = 3; odd, even, flat odd) | m = 0 | m < 10⁻² |
| Q2 | the counter on planted analytic functions: g₁ = z(z+1)(z − 0.4 − 1.3i)(z − 0.4 + 1.3i)e^{−1.7z} and g₂ = z(z+1)e^{−6z²}, rectangles [−0.3, 3] × [−2, 2] (3; 1), [−1.5, 3] × [−2, 2] (4; 2), [1, 3] × [−2, 2] (0; 0), and the generic [0.2, 0.6] × [0.9, 1.7] (1; 0) | the integers shown | \|N − exact\| < 10⁻⁶ |
| Q3a | planted heat equation, even class, through the pair path: real zeros in [−3.5, −0.5] | −3, −2, −1 | error < 10⁻⁶ (K2's rule); M = 3, 5 |
| Q3b | flat even, [−3.5, −0.5] × 1.5ω | 3 (−1, −2, −3; the ν = ±2 zeros −n ∓ 2iω are outside) | N = 3 within 0.15; M = 3, 5 |
| Q3c | flat even, [−1.5, −0.5] × 2.5ω | 3 (−1 and −1 ∓ 2iω) | N = 3 within 0.15; M = 3 |
| Q3d | flat odd, [−1.5, −0.5] × 1.5ω and [−2.5, −1.5] × 1.5ω; Müller from −0.8 + 3.5i | 2 and 2 (−n ∓ iω); the zero −1 + iω to 10⁻⁶ | counts within 0.15; error < 10⁻⁶; M = 3, 5 |
| Q4a | boost on the axis: sign change of the odd f in [−0.12, 0.12] (K3's rule) | 0 | \|zero\| < 10⁻⁴; M = 3, 5 |
| Q4b | boost off the axis: [−0.3, 0.3] × 0.5ω; Müller from 0.04 + 0.08i, −0.03 + 0.05i, 0.02 − 0.06i | 1; the zero 0 | N = 1 within 0.15; \|zero\| < 10⁻⁴; M = 3, 5 |
| Q5 | sampling: the main odd count at M = 3 with initial spacing 0.05 | same N as 0.1 | equal |

Checks of #34 that this note does not repeat: K1 (series), K4 (full linearization). Its odd-sector zeros −0.9652 and −2.0100 (M = 3)
are reproduced by the real path of this code at one grid point as a regression check (R0: |difference| < 10⁻⁷ from
`mu_inf_stokes_output.txt`; the even-sector code shares the path).

### 1.6 Mutations (`--mutate=`; fire sets declared now, effects computed in development runs and added as a revision before any run of record)

| `--mutate=` | change | declared fire set (not fired: the rest) |
|---|---|---|
| `nomubar` | conjugate part from Y⁺(μ) instead of Y⁺(μ̄) | Q1, Q3b to Q3d off the axis, Q4b; not Q0, Q3a, Q4a (μ̄ = μ there) |
| `scale_half` | demixing scale r₁^{μ} instead of r₁^{2μ} | Q0a only |
| `ph_part` | the real part for odd sizes, imaginary for even (the phase convention of f) | Q0a for the even sector |
| `jump_sum` (#34's) | J = Y⁺ + conj(Y⁺ reversed) | Q3, Q4 |
| `mu_sign` (#34's) | s = −μ + iνω | Q3a, Q3d; not Q4 (boost at 0) |
| `coef34` (#34's) | cubic coefficient 1/4 → 3/4 | Q4a, Q4b |
| `cnt_half` | N = phase change/2π on the half contour (the doubling forgotten) | Q2 and every count |
| `cnt_coarse` | initial 3 points per edge and bisection only above 3 rad | Q2 (g₂), and the Stokes counts if they alias |

### 1.7 Results rules (stated before the runs)

R-A: items of 1.4 (A) with the rule for the sign. R-B: counts valid per 1.4 (B); the claim "no zero with Re μ > 0 in the strip
other than the boost" holds for a sector only if its count at that (M, h) is valid and equals the expected N, and is limited to
that M, that h, R = 6. No threshold is changed after a run of record.

### 1.8 Cost plan

One integration takes 1.3 to 2.5 s; a complex point takes two. Real window scans: about 120 integrations per grid point. One half
contour at M = 3: about 170 points (right edge 58, top edge 63, left edge 58 at spacing 0.1 for R = 6, h = 5.8) = 340 integrations =
8 to 12 min; M = 5 about 1.3 times that, less when h is cut. At most 4 processes; the total is about 4 CPU hours, 1 to 1.5 h of wall
time, under the 2.5 h bar, so the complex scan stays at M = 3 and 5. Stop condition: a run over 25 minutes is stopped and
reported; if the plan projects past 2.5 h the complex scan is cut to M = 3 and the note says so.

### 1.9 Revision 1 (written after the development runs and the first runs of record; what changed against 1.1 to 1.8)

The text above is unchanged. The list below is every departure from it, with its cause. No pass threshold was changed.

1. **Expected count in the even sector.** 1.4 (B) says N = 0 for the even rectangle. That was wrong. The even class at μ is the
   odd class at μ ∓ iω with the harmonic labels shifted by one, and the condition (no jump of the regular solution) does not
   depend on the labels. So the zero set of the even sector is the odd sector's shifted by ±iω, and the boost (μ = 0) appears at
   μ = ±iω in the even sector, inside the strip. The expected even count is **2** (the pair ±iω), not 0. The first even count
   (N = 2, `run_count_M3_even`) was the control that fired on real data; the cause is this identity, checked by locating the zero
   (Mueller, `run_polish_M3_even_boostcopy`) and by finding the real even zero near −1 as a complex zero of the odd sector at
   −1 + iω (`run_polish_M3_odd_evencopy`). Both copies agree with the exact identity only up to the truncation of each Galerkin set.
2. **Even sector at M = 5.** #34's rule |k| ≤ M + 1 = 6 gives a determinant that is noise (1.2). The records use |k| ≤ 4 at M = 5 and
   M = 3, and |k| = 2 and 6 at M = 3 to show the dependence on k. At M = 5 the test field with |k| ≤ 4 is shorter than the
   background's M: the zeros it gives away from −1 are not stable (1.2 in the results).
3. **Grids.** The real-axis even scan starts at −3.963 (step 0.1, last point ≤ 0.2): with the grid of 1.4 (A), a grid point lay 2×10⁻⁴
   from the zero near −2, the value there was below the noise of its other part, and the bracket was rejected by the rule "|value| >
   3 |other|". The development records with the first grid are kept (`dev_evendefgrid_*`). Q4a's grid starts at −0.103 for the same
   reason (a grid point sat within 3×10⁻⁵ of the boost zero at M = 5). The rule itself is unchanged. M = 3 with |k| = 2 is run at 2
   grid points, not 6, and |k| = 6 at M = 3 at one.
4. **Q1 at M = 5** uses the points −0.7 + 1.0i, 0.3 + 1.0i, 1.0 + 2.0i, not the points of 1.5, because the M = 5 odd determinant has
   mismatch above the bar of 10⁻² at Im μ ≥ 2 for Re μ = −0.3 (pilot, 1.2). With the points of 1.5, Q1 fails at M = 5
   (`dev_base_M5_cheap`: 3.7; the even determinant with |k| ≤ 6 was in that run; `dev_base_M5_fix1`: odd with the old points). The bar 10⁻² is unchanged.
5. **Q5** is run on [−0.3, 1.0] × 1.0ω at M = 3 (spacings 0.1 and 0.05), not on the full R = 6 contour: the full one at spacing 0.05 costs 20 min.
6. **Q6** (a regression of #34's first odd zero, tolerance 10⁻⁷ at M = 3 and 1.9×10⁻³ = 3 S₅ at M = 5) was added. **Q0a** compares f with #34's unmutated
   code, so every mutation that changes the value of f fires it; the fire sets below list what else fires.
7. **ρ_c** is read from the zero values of #34's K4 records (6.80450×10⁻³ and 3.4880×10⁻⁴), 19.51, as #34 quotes it.
8. **Probe.** The probe ladder of 1.4 (B) reads: hf is the largest of the ladder such that m ≤ 0.05 at every point μ = a + 0.25 j ω i with 0.25 j ≤ hf.
   m is |f(μ̄) − conj f(μ)|/|f(μ)| after both are divided by the same entire factor.
9. `pilot_time` ran inline (a three-line script, timings only) and has no raw record; Q0a and the record runs repeat it.
10. **Commands added** after the even count showed N = 2: `polish` (Mueller's method on f) and `landscape` (log|f| on a grid; one run, stopped after its first
    Mueller start wandered, `run_landscape_M3_even`). Under `cnt_coarse` Q5 applies the coarse sampling to the spacing-0.1 count only, so the mutation compares coarse against
    dense sampling.
11. The validity test of a count took the maximum conjugate mismatch over all cached points, including the probe points above the contour; fixed to the points with
    Im μ ≤ h (2.4). A mutation of this test is not declared: it is a bug fix, shown by the rerun.

## 2. Results

Every number below is in [`mu_inf_sectors_output.txt`](mu_inf_sectors_output.txt), which is `python3 mu_inf_sectors.py table RAWDIR` on the raw
folder. Status words follow AGENTS.md: everything here is **numerical evidence** for the truncations named, except the shift identity of 2.2,
which is **argued** (a symmetry of the equations) and **checked numerically** at two zeros.

### 2.1 What was found

- **Even sector, real axis, M = 3** (|k| ≤ 4, six grid points): zeros at −1.01035 (S 8.7×10⁻⁵), −2.0035 (S 1.4×10⁻³), −2.3236 (S 9.6×10⁻³) and
  −3.654 (the sign rule accepts it at one grid point of six; the other five are noise-rejected). The argument principle on [−4.1, 0.25] × [−0.3, 0.3]
  gives N = 4.004, so there are four zeros in the window and the sign scan did not miss a pair. With |k| ≤ 2 the zero near −1 is at −1.00999 and
  the zeros near −2 and −2.32 are absent (one at −2.964): only the zero near −1 is stable under |k|. No sign change on [0.2, 6] (step 0.2, M = 3), so no real zero to the right.
- **Even sector, real axis, M = 5.** #34's rule |k| ≤ 6 gives a determinant that is noise (other part 0.14 to 6.4 times the value at the six pilot points; the
  one run of record was stopped at the 25 min limit, `dev_stopped_run_even_M5_k6*`). With |k| ≤ 4 the zero near −1 is at −1.00008 (S 1.2×10⁻³). Every other
  sign change at M = 5 appears at one to five of six grid points, with half ranges up to 4×10⁻² where it appears at more than one, and is noise. The count of the real window at M = 5 is
  undersampled (4000 points on one edge). The zero near −2 is not resolved at M = 5.
- **Sign of the departure from −1.** M = 3: D₃ = −1.035×10⁻² (S₃ 8.7×10⁻⁵), below −1, with no bar (no M − 2 pair). M = 5: D₅ = −8×10⁻⁵ against
  the bar B₅ = E₅ + S₅ = 1.7×10⁻³ (E₅ = 5.6×10⁻⁴ from ρ_c = 19.51, S₅ = 1.2×10⁻³): **undecided**. What the data show: the zero is below −1 at M = 3
  by 1×10⁻², and at M = 5 it is within 1.7×10⁻³ of −1 on either side. They do not contradict the finite-D approach from below (§6.2), and they do not
  show it. The |k| ≤ 4 truncation at M = 5 carries an error the bar does not include (2.3).
- **Complex μ, odd sector.** M = 3, [−0.3, 6] × [−1.5ω, 1.5ω]: N = 1, valid (mismatch 10⁻⁴): the boost, and nothing else with Re μ > −0.3 in the strip, at this
  truncation, (r₁, rtol) = (0.2, 10⁻¹²) and R = 6.
  M = 5: see 2.4.
- **Complex μ, even sector.** M = 3 and M = 5 (|k| ≤ 4), [−0.5, 6] × [−1.5ω, 1.5ω]: **N = 2**, valid. The two zeros are the conjugate pair near ±iω:
  Mueller's method gives −0.00887 + 3.88418i (M = 3; ω = 3.88177) and **+0.00856 + 3.82331i (M = 5; ω = 3.81919)**. The M = 5 zero has Re μ > 0. It is the
  boost's copy (2.2), displaced from iω by 9×10⁻³ in Re and 4×10⁻³ in Im, the size of the test-field truncation of the even set; the displacement has opposite
  signs at M = 3 and 5 and does not shrink, so the even-sector zeros carry a truncation error of 10⁻² that M = 3 to 5 does not reduce.

### 2.2 The shift identity (why the even count is 2)

The design expected N = 0 in the even rectangle. It was wrong, and the first even count (N = 2) was a control that fired on real data. Cause: the even
class at μ and the odd class at μ ∓ iω are the same linear system with the harmonic labels shifted by one, and the condition "no Stokes jump of the regular
solution" does not depend on the labels. So the zero set of the even sector is the odd sector's shifted by ±iω (modulo 2iω), and the odd sector's boost μ = 0 is at
±iω in the even sector. **Checked** at two zeros: the boost copy above, and the even sector's real zero near −1, which the odd sector (M = 3) has at
−1.00969 + 3.89562i (Mueller), against −1.01035 on the real axis of the even sector (difference 7×10⁻⁴; the two Galerkin sets are different truncations of the
same zero). The odd-sector zero at −1.0097 + iω is the zero of §6.2's line Im μ = ω seen from the odd coordinate.

### 2.3 What the bars cover

- E₅ is calibrated on #34's odd λ = 2 control, not on the even sector. S is a spread over (r₁, rtol), not a discretization error.
- The even set |k| ≤ 4 at M = 5 is shorter than the background (|k| ≤ 6 is the background's own range, and the determinant cannot resolve it). In the odd
  sector the same shortening (Mt < M) moved the boost zero by 0.1 (#34). Here the boost copy's displacement, 9×10⁻³ at both M, is the analogous measure.
  A verdict on the sign of D₅ that is smaller than that displacement would not be safe even if the declared rule had decided it.

### 2.4 The strip at M = 5

- **Odd sector.** The probe (conjugate mismatch at Re μ = −0.3) is 3×10⁻³, 3×10⁻², 0.22, 1.7, 3.6, 2.4 at Im μ = 0.25 j ω, j = 1…6. The rule allows hf = 0.5, so the
  count is on [−0.3, 6] × [−0.5ω, 0.5ω]: **N = 1** (the boost), valid, max mismatch 3.1×10⁻². The strip of the issue (1.5ω) is **not covered** at M = 5 in the
  odd coordinate: above Im μ ≈ 0.6ω the determinant is noise. By 2.2 the odd zeros with 0.5ω < |Im μ| < 1.5ω are the even sector's zeros with |Im μ| < 0.5ω shifted
  by iω, and the even strip is covered to 1.5ω (N = 2: the boost copies), so the union is covered **up to the truncation error of the shift**, about 10⁻² (2.1).
  This is an argument, not a count.
- **Even sector.** [−0.5, 6] × [−1.5ω, 1.5ω], |k| ≤ 4: N = 2, valid, max mismatch 5×10⁻².
- The first two counts of the M = 5 odd rectangle were flagged "not resolved" by a bug in the validity test: it took the maximum mismatch over every cached point,
  including the probe points above the contour (mismatch 3.6). Fixed (points with Im μ ≤ h only), rerun; the two records are kept as `dev_bug_run_count_M5_odd*`
  and `dev_count_probepoint_bug.jsonl`. The M = 3 counts are conservative under the bug (their probe points are below the bar) and were not rerun.

### 2.5 Controls and mutations

Checks of record are in section C of the output (M = 3: Q0 to Q4, Q6 in `run_check_M3_cheap`; Q2 once, it does not depend on M; Q3b to Q3d and Q5 in the development
baselines `dev_base_M3_*`, whose code path is unchanged since; M = 5: Q0, Q1, Q3a, Q4, Q6 in `run_check_M5_cheap`, Q3b and Q3d in `run_check_M5_Q3`). Planted cases
that carry the acceptance items:

| item | result |
|---|---|
| planted heat zeros −1, −2, −3 through the pair path | 2.3×10⁻¹¹ (M = 3), 1.4×10⁻¹¹ (M = 5) |
| planted complex heat zeros −1 ± iω (flat odd): counts 2 and 2, Mueller | 2.7×10⁻¹³ (M = 3); M = 5 in the output |
| flat even counts 3 ([−3.5, −0.5] × 1.5ω), and 3 with the ±2iω pair ([−1.5, −0.5] × 2.5ω) | exact (M = 3); the first also at M = 5 |
| boost, on the axis | 1.4×10⁻¹⁰ to 2×10⁻¹⁰ (M = 3), 7.6×10⁻⁵ (M = 5; #34: 6.5×10⁻⁷ on its machine, bar 10⁻⁴) |
| boost, off the axis: count 1 and Mueller from three starts | 3.5×10⁻¹⁰ (M = 3), 3.8×10⁻⁵ (M = 5) |
| counter on planted analytic functions (16 counts) | exact |
| conjugate symmetry | 8×10⁻⁴ (M = 3), 6.9×10⁻³ (M = 5) |
| regression of #34's first odd zero | 2×10⁻⁹ (M = 3), 1.2×10⁻⁴ (M = 5, bar 1.9×10⁻³) |

Mutations. Each effect below was computed in a development run (`dev_mut_*`) before the table was written; "fired" lists the checks that failed.
The fire sets declared in 1.6 are compared with the computed ones.

| `--mutate=` | declared (1.6) | computed fire set (M = 3) | held | against the declaration |
|---|---|---|---|---|
| `nomubar` | Q1, Q3b to Q3d off the axis, Q4b | Q0b, Q1, Q4b, Q3d | Q0a, Q2, Q3a, Q4a | Q0b also fires (the near-axis check sees the non-analytic f); Q3b, Q3c not run |
| `scale_half` | Q0a | Q0a | Q0b, Q1, Q2, Q3a, Q4 | as declared |
| `ph_part` | Q0a, even sector | Q0a, Q1, Q3a, Q4a | Q0b, Q2, Q4b | more than declared (the convention enters every sector) |
| `jump_sum` | Q3, Q4 | Q0a, Q1, Q3a, Q4a, Q4b | Q0b, Q2 | Q0a, Q1 also fire |
| `mu_sign` | Q3a, Q3d | Q0a, Q3a, Q3d | Q0b, Q1, Q2, Q4a, Q4b | as declared (+ Q0a) |
| `coef34` | Q4a, Q4b | Q0a, Q1, Q4a, Q4b | Q0b, Q2, Q3a | Q0a, Q1 also fire |
| `cnt_half` | Q2 and every count | Q2, Q3b, Q4b | the rest of the cheap set | counts only; Q3c, Q3d, Q5 not run |
| `cnt_coarse` | Q2 | Q2 | Q4b and the rest | as declared (the small boost contour does not alias) |
| `cnt_alias` (added after Q5 held under `cnt_coarse`) | not declared | Q2 (g₂: −30 and −16 against 2 and 0), Q5 holds (N = 1.0000 at both spacings, `dev_mut_cnt_alias_M3_Q5`) | | 9 initial points, bisection above π/4: the sampling of the first count of the real data |

Q0a fires for every mutation that changes the value of f, since it compares with #34's unmutated code. Q6 fires under `mu_sign` (no zero in the bracket, `dev_mut_mu_sign_M3_Q6`). Q5 **holds** under `cnt_coarse` and under `cnt_alias` (N = 1.0000 at both spacings, `dev_mut_cnt_coarse_M3_Q5`, `dev_mut_cnt_alias_M3_Q5`): neither aliases on the Q5 rectangle (1.0ω, 9 points are 0.5 apart and the phase turns 3.4 rad per step, below 2π). **No mutation fires Q5**, so Q5 does not meet the acceptance item; the aliasing it stands for was seen on the real data only, in the pilot (9 initial points on the 1.5ω rectangles: N = +3 and −2 against 1 and 2). Q3c has no mutation run of its own (it shares the code of Q3b, which `cnt_half` fires). Effects of every run are in section D of the output.
The first count of the real data with 9 initial points (N = +3 and −2 against 1 and 2; `pilot_count_M3_*`) is the effect the sampling mutations stand for.

### 2.6 What failed or disagrees with the design

1. **Even count 0 expected, 2 found** (2.2). The expectation was wrong; the zeros are the boost's copies. At M = 5 the copy has Re μ = +8.6×10⁻³ > 0 (truncation).
2. **Even sector at M = 5 with |k| ≤ 6 (#34's rule) is noise**; |k| ≤ 4 resolves the zero near −1 only, at S₅ = 1.2×10⁻³. The sign at M = 5 is undecided.
3. **The odd strip at M = 5 stops at 0.5ω** (probe rule).
4. **Q1 failed at M = 5 with the points of the design**, for the noise above (4 in 1.9).
5. **The even-coordinate copy of the odd sector's real zero** (`run_polish_M3_even_oddzerocopy`, `run_polish_M5_even_oddzerocopy`) sits at −1.0089 + 3.949i (M = 3) and
   −0.9448 + 3.880i (M = 5, |k| ≤ 4), against the odd sector's real zeros −0.9652 and −1.0020 (#34). They are 4×10⁻² and 6×10⁻² away in Re, with Im off by 7×10⁻² and
   6×10⁻². So the shift identity holds to about 5×10⁻² for this zero at |k| ≤ 4, and not 10⁻² as for the boost copy.
6. Process slips, no result changed: a launcher without a quoted variable (pilots failed at once, rerun); an even-sector request with |k| ≤ 6 at M = 3 that is |k| ≤ 4 (the
   background's harmonics stop at |k| = 4), removed as a duplicate (`dev_dup_*`); five processes at once on two occasions for a few minutes.
7. The real window at M = 5 could not be counted (undersampled edge at Im μ = 0.3, Re μ ≈ −3.1: noise).

### 2.7 Not done

- M = 5 with |k| ≤ 6 in the even sector (needs #360's Schur treatment, not imported here); M = 7.
- The sign of the departure from −1 is not decided; the decision needs a determinant that resolves the even set at M ≥ 5, or the mechanism.
- No count on the left half-strip Re μ < −0.3, no locate step (no extra zero beyond the boost copies was found, so none was needed).
- R = 6 only; (r₁, rtol) = (0.2, 10⁻¹²) for the counts, not the grid of the real-axis scans.

## 3. Reproduce

From `notes/wormhole_next`, with `CLD_CLONE` the read-only clone of choptuik-large-d and `RAW34` the folder with #34's `bg_M3_run01.json`, `bg_M5_run01.json`,
`run_check.jsonl`, `run_result.jsonl` (negative-mass-raw `I34-mac`); `PYTHONDONTWRITEBYTECODE=1`, `OMP_NUM_THREADS=1`:

```sh
python3 mu_inf_sectors.py check --M 3 --only Q0,Q1,Q2,Q3a,Q4,Q6            # exit 1 on a failure; add --mutate=NAME
python3 mu_inf_sectors.py even --M 5 --kmax 4 --parity even --lo -3.963 --hi 0.2 --step 0.1 --r1 0.2 --rtol 1e-12
python3 mu_inf_sectors.py count --M 3 --mode test --parity odd --lo -0.3 --hi 6 --hf auto
python3 mu_inf_sectors.py count --M 3 --kmax 4 --mode test --parity even --lo -0.5 --hi 6 --hf auto
python3 mu_inf_sectors.py polish --M 3 --kmax 4 --parity even --starts 0.05,3.9,-0.05,3.85,0.0,3.95
python3 mu_inf_sectors.py table RAWDIR > mu_inf_sectors_output.txt            # the output of record
```

The raw folder holds each run's command (`NAME.cmd`), output, error stream, exit code and wall time. The cost is 1.3 to 2.5 s per integration, 390 integrations
per half contour (7 to 13 min), 100 to 280 s per real-axis grid point.

## Coordinator's review (#362)

Lighter review on the Mac (aarch64, Python 3.14.7), CLD read only from a clone at 4a0f3829b, #34's backgrounds from raw
`I34-mac`. The sprite's files were committed unchanged.

| run | Mac | sprite |
|---|---|---|
| `check --M 3 --only Q0,Q1,Q2,Q3a,Q4,Q6` | exit 0, 8 of 8 pass, 10.6 min | exit 0, 8 of 8 |
| Q0b \|ratio − 1\| | 6.13e-5 | 1.02e-4 |
| Q1 conjugate mismatch (bar 1e-2) | 7.98e-3 | 8.12e-4 |
| Q3a planted heat modes, max error | 2.0e-11 | 2.3e-11 |
| Q6 #34's odd zero −0.9651545066 | difference 0.0 | 2.1e-9 |
| `--mutate=jump_sum` | exit 1; every PASS and FAIL line equals the sprite's | exit 1 |

The two machines agree on every verdict and differ in the low digits. Q6 is exact on the Mac, where #34 ran. Q1's
mismatch is ten times larger on the Mac and passes its bar by only 20 %. Its noise is set by the machine's
arithmetic, so Q1 sits near the determinant's noise even at M = 3.

**Verdict on the acceptance.**
- Planted zeros and the boost: met.
- Even-sector zeros: found at M = 3 and 5. The sign of the departure from −1 is below at M = 3, with no bar, and
  undecided at M = 5.
- No zero with Re μ > 0 besides the boost: met at M = 3. At M = 5 the odd count reaches only 0.5ω, and the even
  sector's copy of the boost sits at Re μ = +8.6e-3. That copy is reported, not a growing mode: its displacement from iω
  is of the truncation's size (item 4 of §2) and did not shrink from M = 3 to 5. Only a larger even test set can
  settle it.
- Each check has a firing mutation: not met for Q5 and Q3c, as §2.5 says.

Commands: raw `I362-negative-mass-sprite1/mac_review/run_review.sh WORKTREE CLD_CLONE`.
