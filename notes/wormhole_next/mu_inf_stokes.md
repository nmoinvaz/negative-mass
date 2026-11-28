# μ∞ from the D = ∞ inner Stokes problem (#34)

Status words as in [`../../AGENTS.md`](../../AGENTS.md): **numerical evidence**, **checked symbolically**, **conjecture**,
**argued**. Raw data: negative-mass-raw `I34-mac/` (README: method, criteria, mutations; commit in the closing comment of
#34). Script: [`mu_inf_stokes.py`](mu_inf_stokes.py) (solver and controls), [`mu_inf_stokes_bg.py`](mu_inf_stokes_bg.py)
(background refinement), [`mu_inf_stokes_table.py`](mu_inf_stokes_table.py) (the numbers below), output of record
[`mu_inf_stokes_output.txt`](mu_inf_stokes_output.txt). choptuik-large-d (CLD) at 82e991a0 is imported read-only.

## Result

**μ∞ = −1.0020 ± 0.0026** (**numerical evidence**; M = 5). The error bar is a truncation estimate (2.0×10⁻³, calibrated on
the λ = 2 control) plus an integration half range (6.1×10⁻⁴); it is not a fit spread and not an enclosure. By the rule
declared before the runs, this is **consistent with −1**, narrowly: |μ₅ + 1| = 2.0×10⁻³ is 3.3 times the integration half
range, so M = 5 alone does not reach −1 within the noise. What carries the verdict is the sequence: the error against −1
is +3.5×10⁻² at M = 3 and −2.0×10⁻³ at M = 5, alternating and contracting 17 times, like the λ = 2 control's 19.5. A
second zero sits at −2.0100 (M = 3) and −1.9996 (M = 5), the rates of ψ = t and ψ = t² + 2s without gravity. M = 7 was not
reached, so the truncation sequence has two terms. No mechanism is found: μ∞ = −1 stays a **conjecture** with this
evidence for it.

Scope: this is the D = ∞ *inner* problem's condition. That it equals lim μ(D) assumes the outer region adds only
invertible factors, as CLD assumes for ω and λ (its Proposition 5 and `notes/FIRST_ORDER.md`); the finite-D fits
(−1.057 to −0.995, §1.5) are the only check of that here.

## What was solved

[`../wormhole_next.md`](../wormhole_next.md) §1.5 reduces the ghost (test) field on the D = ∞ critical solution to the
inner system linearized with δc = 0 and the cubic coefficient 3/4 replaced by 1/4. In CLD's inner variables (ξ, θ = ωτ,
Dd = y, σ, c; L = ξ²∂_ξ + ωξ∂_θ) the background solves

    L y = c σ,   L σ = c ξ y_ξ + c (y²/2 − 1) y,   ξ c_ξ = c y²/2,

and a test field ψ ∝ e^{μτ} obeys the same two equations for (Dd, σ)_ψ = (Ψ, Σ) with c and y frozen and
L → ξ²∂_ξ + ξ(μ + ω∂_θ). The system does not see ψ = const: its μ = 0 is the boost, Ψ = Y, not the constant.

The condition on μ is CLD's selection rule applied to this linear problem: the solution regular at ξ = 0 has no Stokes jump
across the real ξ axis. For each harmonic seed e_κ the formal series at ξ = 0 is Borel-summed laterally (start on the ray
arg ξ² = 3π/4 where every fast mode is exponentially large, integrate with the background to |ξ| = r₁, then along the arc
to the real axis). The jump is J = Y⁺ − conj(Y⁺ with harmonics reversed). It is demixed as CLD's `residual_demixed` does,
and **det S(μ) = 0** (real for real μ) is the condition. Real zeros are sign changes refined by Brent. The test field's
fast-mode amplitude obeys ξ a_ξ + 2ω a_θ = (2F² − 2μ) a, so the demixing needs only the extra factor r₁^{2μ}; it is a
linear map and moves no zero.

- **Sector.** Odd harmonics ν = ±1, …, ±M, real μ: the sector of the boost (μ = 0) and of the finite-D zero μ(D) of
  [`ghost_mu_table.log`](ghost_mu_table.log). The other half-period parity (even harmonics, the line Im μ = ω at finite D)
  is used for the planted heat equation and scanned once at M = 3 (below).
- **Harmonics.** The background and the test field both keep M harmonics (Galerkin), M = 3, 5 (7 was planned, not reached):
  CLD's own truncation sequence (its ω*/ω∞ is 1.0156, 0.999228, 1.000022). The test field cannot be truncated below the background: at M = 5
  with Mt = 1 and 3 the boost zero sits at +0.21 and +0.096 instead of 0.
- **Background.** CLD's stored M-harmonic zeros have 10 to 12 digits. At M = 5 that leaves CLD's demixed r₁ at 4×10⁴
  (a relative change of 10⁻¹² in B₃ moves it by 70), and the boost zero of the test field at +0.067. Each background is
  therefore refined with CLD's own hierarchical solver (`hier.Hier`, fixed A and ω, Schur correction) to its double-precision
  floor, in 4 s (M = 3) and 54 s (M = 5). After that the boost zero is at 2×10⁻¹⁰ (M = 3) and 6.5×10⁻⁷ (M = 5).

## Controls (all pass at M = 3 and 5; every one has a mutation that fires)

| tag | what | result |
|---|---|---|
| C0 | `inner_test_field.py`: coefficient 1/4 gives residual 0, the control 3/4 leaves one (**checked symbolically**) | exit 0 |
| K1 | the background series of this code equals CLD's `Inner.series_at` | difference 0 |
| K2 | planted heat equation ψ_s = ψ_tt (c = 1, E = 0), even harmonics: zeros at μ = −1, −2, −3 (t, t² + 2s, t³ + 6st) | 2×10⁻¹¹ (M = 3), 1×10⁻¹¹ (M = 5) |
| K3 | boost: a zero of the test field at μ = 0, and (`boostjump`) its jump equals CLD's background jump | 2×10⁻¹⁰, 6.5×10⁻⁷; jumps differ by 5×10⁻¹⁴ (M = 3) and 1.2×10⁻⁷ (M = 5), against matrix entries up to 3×10² and 3×10⁹; the `coef34` mutation misses by 63 |
| K4 | CLD's Proposition 5 on the full linearization (δc dynamic, coefficient 3/4): growth rates λ = 0, 1 (exact) and 2 | M = 3: 2×10⁻¹⁰, 5×10⁻¹¹, 2.006805. M = 5: 1.6×10⁻⁴, 5.1×10⁻⁵, 1.999651 |

K4 is CLD's λ∞ = 2 (γ∞ = 1/2). Its error at λ = 2 falls from 6.8×10⁻³ to 3.5×10⁻⁴, 19.5 times per pair of harmonics,
which is the contraction CLD finds for its own truncation sequences. The mutations and their computed effects are in the
raw README: flipping the sign of μ moves the planted zeros to +1, +2, +3; the cubic coefficient 1/4 → 3/4 moves the boost
zero from 0 to +0.36; dropping δc from the full linearization leaves zeros at +0.36 and +1.21 only (no 0, 1, 2); dropping
the cE term, detuning A by 10⁻³, or summing instead of differencing the lateral sums, loses the boost zero; dropping a
term of the background series fails K1.

## The zeros of the boost sector

Mean over the 3 × 2 grid of (r₁, rtol); S is the half range over the grid. Every grid point passes R0 (boost zero within
10⁻⁴ of 0). Full records: [`mu_inf_stokes_output.txt`](mu_inf_stokes_output.txt).

| M | first zero μ_M | S | second zero | boost zero (largest \|·\| on the grid) | λ = 2 error (K4) |
|---|---|---|---|---|---|
| 3 | −0.9651545 | 3×10⁻⁹ | −2.0099732 | 4×10⁻¹⁰ | +6.8×10⁻³ |
| 5 | −1.0020146 | 6.1×10⁻⁴ | −1.99959 | 2.7×10⁻⁵ | −3.5×10⁻⁴ |
| 7 | not obtained | | | | |

The first zero's error against −1 is +3.5×10⁻² (M = 3) and −2.0×10⁻³ (M = 5): alternating in sign, contracting 17 times,
as the λ = 2 error does (+6.8×10⁻³, −3.5×10⁻⁴, 19.5 times). The second zero's errors against −2 are −1.0×10⁻² and
+4×10⁻⁴ (the latter inside its integration half range, 8×10⁻⁴).

## What the error bar is

- The **integration half range S_M** is the spread of the zero over r₁ ∈ {0.18, 0.20, 0.22} and rtol ∈ {10⁻¹², 10⁻¹³}.
  It is noise from the integrator through the e^{π(ν−1)ω/2} leakage of the high harmonics into the low rows, not a
  discretization error. At M = 3 it is 3×10⁻⁹; at M = 5 it is 6×10⁻⁴.
- The **truncation estimate E_M** = |μ_M − μ_{M−2}|/(ρ_c − 1) assumes the error of μ contracts like the error of the
  λ = 2 control (ρ_c = 19.5), whose answer is known. It is calibrated on a known case. It is not a bound, not an
  enclosure and not a fit-choice spread.
- Not done: any extrapolation in 1/n or in M, any rigorous enclosure.

## Independence and limits

- **What is shared with CLD:** the background equations, the formal-series recursion (equal to `Inner.series_at` bit for
  bit, K1), the integrator settings and the demixing. The test field's own series, right-hand side and jump matrix are
  new code. The controls K2 to K4 do not depend on that sharing: they have known answers.
- **Independent of this solver:** the finite-D zeros μ(D) of `ghost_mu_table.log` (CLD's multiple-shooting determinant on
  double-double states). The two agree within the finite-D fits' spread; they share no code.
- **Conditioning.** The high harmonics' fast modes leak into the low rows like e^{π(ν − 1)ω/2}, so the determinant is a
  difference of numbers up to 10¹⁵ apart at M = 5. This is why the stored 12-digit backgrounds fail, why Mt < M fails, and
  why S_M is 6×10⁻⁴ at M = 5 and not smaller: rtol 10⁻¹⁴ is below DOP853's floor (scipy clamps it to 2.2×10⁻¹⁴, and
  the determinant's imaginary part, which is zero in exact arithmetic, reaches the size of its real part:
  `expl_result_M5_rtol14`, not used). M = 7 raises the leak by another e^{π ω} ≈ 10⁵ and needs CLD's Schur-corrected
  hierarchical treatment of the test field, which is not written.
- **M = 7 not obtained.** Its background refinement (CLD's `hier.Hier` in pure Python, started from the stored 9-digit
  values, start residuals up to 8×10¹⁰) was stopped at the 2 h cap after 124 CPU minutes, before any level reported
  (`bg_M7_run01.stopped.*`). CLD's own M = 7 solves used numba (`hier_nb.py`), absent from its `.venv` here.
- **Not done:** complex μ and a winding count of the inner problem, the ℓ ≥ 1 modes, the first 1/n
  correction of μ (CLD's `notes/FIRST_ORDER.md` route for ω and λ), which would give the 45/n² coefficient of §1.5.

## What it says

- **Agreement with −1.** Stated as the pre-declared rule gives it (table above).
- **The mechanism is not found.** μ∞ = −1 stays a **conjecture** here in the sense that no argument is given; the
  computation says the D = ∞ inner Stokes problem has its first real zero in the boost's sector at −1 to the stated error,
  and a second at −2, the values of ψ = t and ψ = t² + 2s without gravity.
- **Both parities.** At M = 3 the even-harmonic sector (the line Im μ = ω at finite D) has zeros at −1.0103 and −1.99991
  (`expl_even_M3`, one scan, no declared criterion), and the boost sector at 0, −0.96515 and −2.00997 in [−4, 0.2]
  (`expl_odd_wide_M3`). At finite D the other sector approaches −1 from below (§6.2) and the real one from above; the
  D = ∞ values at this truncation do not separate them.
- **Against the finite-D data.** §1.5's fits (−1.057 to −0.995, a spread over fit choices) contain the D = ∞ value. The
  finite-D second real zero is −1.37 to −1.54 at D = 8 to 45; the D = ∞ one is −2.00. Whether they connect is untested.

## Proposed text for `wormhole_next.md` (not applied)

**§1.5, after "So μ∞ = −1 (conjecture) …", replace "There are two ways to test it:" and its two bullets by:**

> The second test, the linear Stokes problem for the test field on the D = ∞ inner background, was run (#34,
> [`mu_inf_stokes.md`](wormhole_next/mu_inf_stokes.md)). Condition: the solution regular at ξ = 0 has no Stokes jump across
> the real ξ axis, the selection rule of CLD applied to the test system, at M = 3 and 5 harmonics on CLD's own
> backgrounds refined to double precision. Controls, each with a mutation that fires: the planted heat equation returns
> μ = −1, −2, −3 to 10⁻¹¹; the boost μ = 0 is a zero to 3×10⁻⁵; CLD's Proposition 5 on the full linearization returns
> λ = 0, 1 and 2 (λ = 2 at 2.0068 and 1.9997). The least-damped real zero in the boost's sector is −0.96515 (M = 3) and
> −1.0020 (M = 5), the next −2.010 and −1.9996. So μ∞ = −1.0020 ± 0.0026: a truncation estimate calibrated on the λ = 2
> control plus the integration half range (6×10⁻⁴), consistent with −1 (**numerical evidence**, two truncation orders,
> M = 7 not reached). The other test, μ(D) beyond D = 70 with the planted-truth protocol, is not run.

**§3, row 5:** "5 | μ∞ from the inner problem's linear Stokes condition (§1.5) | **done (#34)**: −1.0020 ± 0.0026 at M = 5,
consistent with −1; its truncation sequence has two terms | new code `mu_inf_stokes.py` on CLD's `solver/inner_stokes` |
the refined inner background". **§6.4**, last paragraph: replace "A test that could fail needs one of two things" and its
bullets by "The inner Stokes problem (§1.5, #34) gives −1.0020 ± 0.0026; μ(D) from D ≥ 74 is the other test".
**Summary, "At D = ∞ no symmetry fixes μ" bullet:** add "the D = ∞ inner Stokes problem gives μ∞ = −1.0020 ± 0.0026".
**Files:** add `mu_inf_stokes.py`, `mu_inf_stokes_bg.py`, `mu_inf_stokes_table.py` and `mu_inf_stokes_output.txt`
(the first two run under CLD's `.venv`, the clone read only).

## Reproduce

```sh
CLD=~/Source/choptuik-large-d/.venv/bin/python        # CLD's Python 3.13, by path; PYTHONDONTWRITEBYTECODE=1
cd notes/wormhole_next
python3 inner_test_field.py                           # C0 (any Python with sympy)
$CLD mu_inf_stokes_bg.py 5 bg_M5.json                 # background refinement (54 s)
$CLD mu_inf_stokes.py check  --M 5 --bg bg_M5.json    # K1 to K4, exit 1 on a failure; --mutate=NAME fires them
$CLD mu_inf_stokes.py result --M 5 --bg bg_M5.json --r1s 0.18,0.2,0.22 --rtols 1e-12,1e-13 --npts 7 --out run_result.jsonl
python3 mu_inf_stokes_table.py RAW_DIR                # the table above, from the raw records
```

`CLD_CLONE` (default `~/Source/negative-mass-i34-cld`) names the read-only checkout of choptuik-large-d; the script refuses
to run when it has local changes. A relative `--bg` path breaks when a wrapper changes directory: use absolute paths.

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I34-mac-review`, 07cd800c), with criteria declared before any rerun:
- **Reruns.** The table script reproduces `mu_inf_stokes_output.txt` byte for byte. The M = 3 result grid reproduces the
  18 stored zeros bit for bit, and the M = 5 controls reproduce their six check lines.
- **Arithmetic.** `ind34.py` recomputes μ_M, S_M, ρ_c = 19.51, E₅ = 1.99×10⁻³, the bar and the verdict from the raw
  records alone. Each check has a mutation that fires.
- **Discrepancy, fixed.** "Reproduce" lacked `--npts 7`, which the runs of record used. With the default 11 points, Brent
  starts from other brackets, and the zeros move by up to 8×10⁻⁹ (zero1) and 1.9×10⁻⁷ (zero2). That is three times S₃ for
  zero1, and immaterial against E₅.
- **Two readings.** Every known-answer sequence alternates between M = 3 and 5 (λ = 2: +6.8×10⁻³, −3.5×10⁻⁴; zero2 about −2:
  −1.0×10⁻², +4.1×10⁻⁴), and zero1 does too. Read as alternating geometric, μ∞ = −1.0002 (ρ_c) or −1.0006 (zero2's ratio).
  Read as monotone, −1.0040 or −1.0036. The declared bar holds both. R1–R3 were written after the pilot showed the M = 5
  range, before any run of record, as the raw README says.
- **Follow-ups.** The closing comment's three tasks are filed as #360 (M = 7), #361 (μ₁) and #362 (even sector, complex μ).
