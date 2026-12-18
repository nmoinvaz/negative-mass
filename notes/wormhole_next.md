# The wormhole questions: what is tractable next

November 2026. Which open questions of [`critical_ghost.md`](critical_ghost.md) (CG), [`bh_to_wormhole.md`](bh_to_wormhole.md)
(BW), [`wormhole_largeD/`](wormhole_largeD/README.md) and Paper III can be moved now, with this repository's tools and those
of the sister project [choptuik-large-d](https://github.com/nmoinvaz/choptuik-large-d) (CLD), and what each costs. Pilot
scripts, logs and records are in [`wormhole_next/`](wormhole_next/).

Status words: **literature** (with a reference), **numerical evidence**, **checked symbolically** (sympy, with a control
that fails), **argued** (a derivation, not a proof), **conjecture**, *(unverified)* for a reference detail not confirmed.

## Summary

**Update, 2026-11-06: steps 1–3 done.**
- **Step 1.** BW, CG and PLAN now cite CLD's counts and this note (commits ce5bbe1 and later). The D = 5 discrepancy
  is kept open.
- **Step 2 (§6).**
  - Winding counts now run from just right of the real-axis zero to Re μ ≈ 6.2–6.7, |Im μ| < 1.5ω. At fourteen values of
    D from 4 to 67 (three added by #30) they find nothing but the boost (numerical evidence, each with a planted control).
  - The other parity sector's slowest mode is more damped at every D scanned, and tends to −1.
  - μ(D) is known from D = 4 to 70.5. At D ≥ 74 the double-double determinant cannot resolve its exact zero.
  - μ∞ is not quoted: the planted-truth test of the extrapolation fails at ±0.02. μ∞ = −1 stays a conjecture.
- **Step 3 (§7).** Exactly one unstable radial mode of the symmetric wormhole in every D ≥ 4 is now **proved**, with
  each identity checked symbolically.

The rest of this summary, and §§1–5, are the first report (2026-11-05).

- **The "untested escape" of BW §3 and §6.2 was tested in CLD after BW was written.** BW (2026-10-24) says the
  ghost-sector rates μ of Choptuik's solution are known only at D = 4 and 5. CLD's
  [`notes/GHOST_ADMIXTURE.md`](https://github.com/nmoinvaz/choptuik-large-d/blob/main/notes/GHOST_ADMIXTURE.md)
  (2026-10-25 to 27) counts the zeros of the test field's determinant by the argument principle. It finds only the boost
  μ = 0 at D = 8.25, 16.76, 30.07 and 45.05 for −0.1 ≲ Re μ ≲ 6.2, and near the imaginary axis at D = 4, each in two node
  layouts (**numerical evidence**). BW and CG are out of date here. §5 drafts the replacement text.
- **Pilot (§1.3): the least-damped real ghost-sector rate at 12 values of D from 4 to 67**, on CLD's stored
  double-double states with CLD's test-field determinant. Every value is negative, and μ falls steadily with D (table in
  §1.3). Resolution and layout changes move it by less than 10⁻¹¹. D = 4 reproduces CLD's −0.3651202372 and lies within
  Gundlach and Martín-García's −0.362 ± 0.012 [GMG96]. A planted zero is recovered and a wrong operator fails as it
  should.
- **One pre-stated check fails. At D = 5 the rate is −0.44304, outside the window −0.450 to −0.446 of Mittal, Gundlach and
  Martel [MGM26]** (a periodicity fit to evolutions, with no error bar). This is reported, not resolved (§1.4).
- **At D = ∞ no symmetry fixes μ (argued, §1.5), but the data approach −1.** Fits give μ∞ between −1.06 and −0.995 (a
  spread over fit choices), and μ + 1 ≈ 45/n² over n = 28–65; the D = ∞ inner Stokes problem gives μ∞ = −1.0020 ± 0.0026
  (#34). That μ∞ = −1, the rate of the flat-space mode ψ = t, is a **conjecture**. Then BW's fade-out exponent 2|μ|γ would tend to 1 (0.27 at D = 4, 0.95 at D = 45).
- **Recommended first step** (§4): finish the ghost-sector question on CLD's existing code and states. That means
  winding counts at D = 5–7 and 50–78, a box between the real zero and the origin at a few D, the line Im μ = ω at every
  pilot D, and a planted-truth extrapolation of μ∞. It needs about 10 h of CPU at 2–4 threads and no new code. It turns
  BW's argument into numerical evidence for every D in [4, 78]. Second (§2.1): a proof that the symmetric wormhole has
  exactly one unstable mode in every D, which Paper III's type I reading needs.

## 1. The ghost sector of Choptuik's solution

### 1.1 The problem (argued in CG §2.3, restated)

A second massless scalar ψ vanishes in the critical solution and enters the stress tensor quadratically, ghost or
normal. At linear order it does not act on the metric or on φ. It obeys □ψ = 0 on the fixed background, the same
equation for either sign. Its perturbations are ψ ∝ e^{μτ} × (periodic in τ), with τ = −ln(−t), regular at the centre
and at the past light cone. They are the imaginary-part perturbations of a complex scalar about the real solution, so the
ghost spectrum is the charge-mode spectrum of [GMG96, MGM26]. ψ = φ_Ch is an exact zero: the boost here, the U(1) phase
for the complex field.

In CLD's variables the test field is the p, m pair of the scalar's equations, with a and c held at the background
(GHOST_ADMIXTURE §1):

```math
x(x-c)\,p_x = -x\,(\partial_\tau + \mu)\,p + G p - c p + \tfrac{n}{2}\,c\,(p+m),\qquad
x(x+c)\,m_x = -x\,(\partial_\tau + \mu)\,m - G m + c m - \tfrac{n}{2}\,c\,(p+m),
```

with n = D − 2 and G = (n − 1)(c a² − c) taken from the background. CLD's crate `hp/modecount_cx` builds the
multiple-shooting matrix of exactly this system (`CSolver.test_det`, mode 1) and removes a's and c's tangents during the
integration. Its mode 2 (`TEST_MUT`) keeps a's response to p and m. That is a wrong operator, used here as the control.

So, to the task's question: the test field decouples, CLD's code already computes its modes, and double-double states at
M = 32–64 suffice. Real-axis zeros converge to 10⁻¹¹ (§1.3). One determinant evaluation takes 5–90 s at 2 threads on
this machine, depending on D and M.

### 1.2 What CLD has (literature: GHOST_ADMIXTURE §§2–4, CLD README, "A second scalar field adds no unstable mode")

| D | M | region counted | zeros of det M_ψ | layouts |
|---|---|---|---|---|
| 4 | 48, 64 | −0.114 < Re μ < 0.193, \|Im μ\| < 6.38 | 0 only (the 9-node layout's growing zeros are artifacts) | 2 |
| 4 | 64 | the lines Im μ = 0 and ω, −0.7 < Re μ < −0.02 | −0.3651202 on the real axis, none on Im μ = ω | 2 |
| 8.25 | 32 | −0.08 < Re μ < 6.70, \|Im μ\| < 1.5ω | 0 only | 2 |
| 16.76 | 32 | −0.06 < Re μ < 6.26, \|Im μ\| < 1.5ω | 0 only | 2 |
| 30.07 | 32 | −0.15 < Re μ < 6.18, \|Im μ\| < 1.5ω | 0 only | 2 |
| 45.05 | 32 | −0.13 < Re μ < 6.28, \|Im μ\| < 1.5ω | 0 only | 2 |

The determinant's zeros repeat at μ + 2ikω, with ω = 2π/Δ, in CLD's folded layout. So the strip |Im μ| ≤ ω holds every
Floquet exponent once, and the line Im μ = ω is the other half-period parity sector. Each count has a planted control.
Each also passes CLD's port and identity checks, each with a control that fires (GHOST_ADMIXTURE §2).

For BW, this settles that no ghost-sector mode grows inside those boxes, at five values of D from 4 to 45. It leaves
three things open:
- D between 4 and 8.25 and above 45, where nothing was counted;
- the region left of Re μ ≈ −0.1, off the two lines, which decides whether the real zero is the least-damped mode;
- the value of μ, which BW's exponent needs.

### 1.3 Pilot: the real-axis zero at D = 4–67

**Method.** `wormhole_next/ghost_mu.py` imports CLD's `hp/modecount_common.py` read-only and evaluates `test_det` on a
grid of real μ. It refines each sign change by the Illinois method, on the determinant with its exponential trend divided
out (det M_ψ grows like e^{~300μ}). The real axis carries no candidate poles: the horizon poles sit at odd multiples of
iω (CLD `hp/modecount_common.py`), so every sign change is a zero.
- **States.** From CLD's `hp/data` and from the raw repository's `T79-win/` (choptuik-large-d-raw at 3137102).
- **Environment.** CLD's `.venv` (hpkernel of 2026-10-28) with `hp/modecount_cx/build/modecount_cx.so` of 2026-10-25.
  That `.so` is byte-identical to the build CLD's T66 and T70 ghost runs used.
- **Load.** Two threads per job at nice 10, at most two jobs at once. About an hour of wall time for everything.
- **Output.** Logs in `wormhole_next/logs/`, records in `wormhole_next/ghost_mu.jsonl`. The table and checks come from
  `wormhole_next/ghost_mu_table.py`, with its output in `ghost_mu_table.log`. The D = 4 log has no closing "exit" line
  because its queue's wrapper was stopped early to move the controls to D = 5. Its record is complete.

**Pass criteria, written before the runs:**

1. D = 4 reproduces CLD's −0.3651202372 to 10⁻⁸. This checks this environment against CLD's own runs.
2. D = 4 lies within [GMG96]'s −0.362 ± 0.012 (perturbation theory, an independent code).
3. D = 5 lies within [MGM26]'s window −0.450 to −0.446 (evolutions, an independent method).
4. M = 48 and 64 agree to 10⁻⁶ at D = 5 and 6, as do M = 32 and 48 at D = 8.25 and a second node layout at D = 5.
5. A zero planted at −0.17 is returned to 10⁻⁹. It is planted by multiplying det by μ + 0.17, with the same evaluations
   and the same finder.
6. Control. With mode 2, the smallest pivot at μ = 0 must be more than 10³ times mode 1's, since the boost zero is lost.
   No real zero may lie within 0.012 of mode 1's, so that criterion 2 or 3 would fail with the wrong operator.

**Results.** Criteria 1, 2, 4, 5 and 6 pass and criterion 3 fails. The script exits 1 for that reason.
- Criterion 4: the zero moves by at most 2×10⁻¹² between M = 48 and 64. It does not move at all, at the printed 12
  digits, between the 10-node and 11-node layouts at D = 5 (the 11-node layout uses kc 80 and ks 200 and is the one that
  removed D = 4's artifacts). The second layout was made by CLD's `hp/relayout.py`, with Δ unchanged to the last digit.
- Criterion 5: the planted zero comes back at −0.1699999999998.
- Criterion 6: mode 2's pivot at μ = 0 is 2.2×10⁻³ against mode 1's 2.7×10⁻²⁶. Its real zeros are −0.4024 and −0.8707,
  and the nearer one is 0.041 from mode 1's.

| D | μ, least-damped real zero | other real zeros in the window | states (M) | 2\|μ\|γ | δ_Q = (D − 2 − μ)γ |
|---|---|---|---|---|---|
| 4 | −0.3651202372 | (window −0.40 to −0.30) | 64, 11 nodes | 0.2731 | 0.8845 |
| 5 | −0.4430361582 | none above −1.0 | 48, 64; 2 layouts | 0.3661 | 1.4224 |
| 6 | −0.5052240827 | none above −1.0 | 48, 64 | 0.4346 | 1.9376 |
| 7 | −0.5573230924 | none above −1.2 | 48 | 0.4904 | 2.4452 |
| 8.25 | −0.6124708660 | −1.5110 | 32, 48 | 0.5489 | 3.0750 |
| 10 | −0.6761242034 | none above −1.4 | 48 | 0.6161 | 3.9527 |
| 12 | −0.7345316442 | −1.3994 | 48 | 0.6778 | 4.9530 |
| 16.76 | −0.8312825960 | −1.3743 | 32 | 0.7814 | 7.3274 |
| 20.04 | −0.8743130935 | −1.3813 | 32 | 0.8284 | 8.9625 |
| 30.07 | −0.9423919782 | −1.4401 | 32 | 0.9063 | 13.9494 |
| 45.05 | −0.9755511996 | −1.5354 | 32 | 0.9486 | 21.4059 |
| 67.01 | −0.9895615865 | none above −1.4 | 32 | (no γ stored) | |

- Every window runs to −0.04, except D = 4's (CLD's scan already covers −0.7 to −0.02 there) and the M = 64 and second
  layout checks.
- γ is CLD's: `hp/data/local/gamma_dd.jsonl` for D ≥ 8.25 and `T79-win/gamma.jsonl` below.
- The exponent 2|μ|γ is BW §3's fade-out exponent. δ_Q is the charge exponent of a charged scalar in D dimensions
  ([MGM26], Eq. (66)). At D = 4, (2 + 0.36512)(0.37396) = 0.8845, against [GMG96]'s 0.883 ± 0.007.
- The other parity sector at D = 5 (CLD's `hp/modecount_test_axis.py`, line Im μ = ω, Re μ from −1.0 to −0.02) has
  one zero, at −0.94997 + iω, and nothing in (−0.92, −0.02). On both lines the least-damped rate at D = 5 is therefore
  the real one.

What the pilot does not cover:
- complex zeros between the real zero and Re μ ≈ −0.1 off the two lines;
- the line Im μ = ω at D ≠ 4, 5;
- winding counts at D = 5–7, 10, 12, 20 and 67.

So "least damped" in the table means least damped on the real axis.

### 1.4 The D = 5 discrepancy

Criterion 3 fails. The rate −0.44304 lies 0.003 beyond the edge of [MGM26]'s window −0.450 to −0.446, a difference of
1.1% of μ.

On this side, four things are excluded:
- the τ resolution (M = 48 and 64 agree to 2×10⁻¹²);
- the node layout and the centre and horizon series orders (second layout, same 12 digits);
- the zero finder (the planted zero comes back to 2×10⁻¹³);
- the operator (the wrong operator moves the zero by 0.04, so the comparison discriminates).

The same code at D = 4 lands within [GMG96]'s perturbative error and reproduces CLD's independent scan.

On MGM26's side, the number is μ chosen to make the scaled imaginary field "most strictly periodic (with almost equal
peaks)" over the self-similar part of an evolution. They give no error bar. Their Δ = 3.224 and γ = 0.41325 differ from
CLD's 3.2217019 and 0.4131269 by 7×10⁻⁴ and 3×10⁻⁴ relative.

A candidate cause (**conjecture**): faster-decaying ghost-sector modes in the early echoes. The other parity sector's
mode at −0.950 + iω flips sign every half period and still looks periodic over a full one, and any further real-axis
mode lies below −1.0. Either kind inflates early peaks, and equalizing the peaks then pulls the fitted μ downward, which
is the direction of the difference.

The consequence for the charge exponent is small: δ_Q(5) = 1.4224 here, against their 1.425 (0.2%). It is not raised
with the authors (owner's decision, 2026-12-17); the difference is recorded here only.

Update 2026-12-17 (#37, `wormhole_next/d5_faster_modes.md` section 9): the conjecture stays open. A planted test used six
readings of MGM26's visual criterion, the −0.950 + iω mode in both parities and real-axis modes below −1, with relative
amplitude r₀ at τ = −2 up to 1. A faster mode with r₀ of 0.03 to 0.2 moves the fitted μ to the window's upper edge at a
favorable phase, in all six readings (**numerical evidence**, synthetic signals). The shift has both signs. For the
readings that measure peaks the phase mean stays out of the window below r₀ = 0.89, so "inflates early peaks" holds for
half of the phases. A mode below −1 does not reach the window if the fit starts at τ = 2. Deciding it needs the faster
modes' amplitudes and phases in MGM26's evolution. Raw output: negative-mass-raw `I37-rpi5`.

### 1.5 Large D: is there a Proposition 5 for μ?

CLD's Proposition 5 derives λ∞ = 2 (γ∞ = 1/2) from a symmetry of the D = ∞ inner equations: an s-translation combined
with a time reparametrization. The ghost sector has no such mode (**argued**):

- The inner equations are Y_t = cS, S_t = c(Y_s + Y³/4) and c_s = cY²/4, with s = r²/(2n). A test field obeys
  ψ_s = c⁻¹(c⁻¹ψ_t)_t with c frozen. With Ψ = 2ψ_t/c and Σ = Ψ_t/c this becomes Ψ_t = cΣ and
  Σ_t = c(Ψ_s + Y²Ψ/4) = (cΨ)_s. That is the inner system linearized with δc = 0, with the cubic's coefficient 3/4
  replaced by 1/4 (**checked symbolically**, `wormhole_next/inner_test_field.py`; its control, the coefficient 3/4,
  leaves a residual).
- The two-field inner system has the target's symmetries (translations, and the rotation or boost) and the spacetime ones
  (s- and t-translation, scaling, reparametrization). The spacetime symmetries map ψ = 0 to ψ = 0, so their generators
  have δψ = 0. The target translation gives δψ = const, which is invisible in Ψ. Only the rotation gives a ghost mode,
  δψ = φ with μ = 0.
- Proposition 5's argument that the 1/n expansion fixes no growth rate carries over to the test field. It is the same
  parity induction with δc = 0 (`wormhole_next/parity_test_field.md`, #35). **Checked symbolically** to order 4, two orders
  beyond CLD's `expand_pert.py`: the formal series of e^{μτ}f(θ) exists at every order for all μ = Σεᵏμₖ, f and Kₖ with
  no solvability condition, and the series matches the inner system's with the cubic coefficient 1/4 at the leading
  power of x. The cubic coefficient 3/4 or a δc ≠ 0 term gives a series that fails that match, and also has no
  condition, as in CLD. The all-orders statement is **proved** by hand within CLD's ansatz (read and confirmed in the
  coordinator's review). So the expansion fixes no μ, neither −1 nor any other value. If μ∞ is selected at all, it is by
  terms smaller than any power of 1/n at the light cone, like Δ∞; that has not been computed for the test field.
  The induction carries over to ℓ ≥ 1 test fields ([`parity_ell364.md`](wormhole_next/parity_ell364.md), #364): Q, S ∈ x^ℓE and
  D ∈ x^{ℓ+1}E at every order, with no solvability condition on μ (**checked symbolically** to order 3 at ℓ = 1, 2 and to order 2
  for symbolic ℓ; **proved** by hand for all orders within CLD's ansatz, independently reviewed in #586). So the expansion fixes no
  ℓ ≥ 1 growth rate either. The free x K_k of #35 are not part of the ℓ ≥ 1 field: #36's constraint removes them, and kept they
  break the structure at order 1. The constraint is taken from #36 and #350, not rederived.

The data nonetheless point to a simple value:
- μ(D) falls from −0.365 to −0.990 between D = 4 and 67.
- n²(μ + 1) is 45.4, 45.3 and 44.1 at n = 28.1, 43.1 and 65.0.
- Least-squares fits in powers of 1/n on D ≥ 8.25 or D ≥ 16.76, with 2 to 4 terms, give μ∞ from −1.057 to −0.995
  (`ghost_mu_table.log`). That is a spread over fit choices, not checked against planted truth.

So μ∞ = −1 (**conjecture**), apparently with a vanishing 1/n term. Without gravity the inner test equation is the heat
equation ψ_s = ψ_tt, whose self-similar polynomial solutions 1, t, t² + 2s, … have μ = 0, −1, −2, …. The conjecture says
gravity's O(1) inner coupling leaves the rate of ψ = t unchanged at D = ∞. No mechanism for that was found. If it holds,
with γ∞ = 1/2, the fade-out exponent tends to 1 and δ_Q to (n + 1)/2.

The second test, the linear Stokes problem for the test field on the D = ∞ inner background, was run (#34,
[`mu_inf_stokes.md`](wormhole_next/mu_inf_stokes.md)). Condition: the solution regular at ξ = 0 has no Stokes jump across
the real ξ axis, the selection rule of CLD applied to the test system, at M = 3 and 5 harmonics on CLD's own
backgrounds refined to double precision. Controls, each with a mutation that fires: the planted heat equation returns
μ = −1, −2, −3 to 10⁻¹¹; the boost μ = 0 is a zero to 3×10⁻⁵; CLD's Proposition 5 on the full linearization returns
λ = 0, 1 and 2 (λ = 2 at 2.0068 and 1.9997). The least-damped real zero in the boost's sector is −0.96515 (M = 3) and
−1.0020 (M = 5), the next −2.010 and −1.9996. So μ∞ = −1.0020 ± 0.0026: a truncation estimate calibrated on the λ = 2
control plus the integration half range (6×10⁻⁴), consistent with −1 (**numerical evidence**, two truncation orders,
M = 7 not reached). The sequence alternates about −1 as the λ = 2 control alternates about 2; read that way it gives
−1.0002 to −1.0006, read as monotone −1.0036 to −1.0040, and the bar holds both (coordinator's review). The other test,
μ(D) beyond D = 70 with `hp/planted_dinf.py`'s planted-truth protocol, is not run.

CLD's `matter/LITERATURE.md` §8 already lists μ(D) as a "cheap side test".

## 2. Other avenues

### 2.1 Exactly one unstable mode in every D

*Done since: proved for the symmetric wormhole in every D ≥ 4, §7 and `wormhole_largeD/one_mode.md`.*

- **Known.** [GGS09a]'s abstract claims one growing mode for every member of the D = 4 static family. Their proof, read
  through a summarizing fetch, uses the zero mode 1/Ψ₀ and covers γ₁ ≠ 0. For the symmetric member (γ₁ = 0, Paper III's
  case) that zero mode is not normalizable, and uniqueness is asserted "by continuity". CG §1.1 says the whole family is
  proved. [CPS20] treat the symmetric case in D = 4, sketching γ₁ = 0 with a non-normalizable zero-energy solution
  (read for §7 and [one_mode.md](wormhole_largeD/one_mode.md)). [TS13] find one negative mode numerically in D = 4–11, 20, 50 and 100.
- **What it would add.** A proof for every D, carrying CPS20's Sturm count, or a nodal count of a static zero mode such as the
  family's dilation, over to Paper III's master equation. Two searches found no D-dimensional proof.
- **Cost.** About a day: the D-dimensional Schrödinger form, the node count, and sympy checks with controls.
- **Value.** Paper III's type I reading needs exactly one mode. That would become **proved** instead of numerical
  evidence, and the γ₁ = 0 gap would close in D = 4 as well.

### 2.2 Paper III's next order, and a derivation of the third term

- **Known (this repository).** W²a² = 2(D − 3) − 4 ln 2 + Ω₁/(2(D − 3)) + O(D⁻²). Ω₁ = 2π²/3 + 8 ln²2 is identified by
  PSLQ at 10⁻⁹. The remainder is about 73/(2(D − 3))².
- **What it would add.**
  - Ω₁ derived. The order-3 matching integral involves K(u) = ∫₀^u ln(1 + t²)/(1 + t²) dt, which reduces to
    polylogarithms.
  - Ω₂ computed from the order-4 integral to about 20 digits and identified against weight-3 constants (ζ(3), π² ln 2,
    ln³ 2, …).
- **Cost.** A day for each. `matched.py` and `order3.py` generate the near-zone orders mechanically.
- **Value.** Modest: the expansion already matches the numerics to 4×10⁻² at D = 20 (Paper III's table).

### 2.3 The type I lifetime law across D

- **Known.** Paper III's Table 3 compares the predicted slope 1/(√2 W) with [SH02] at D = 4 and with two-run slopes from
  [ST17] at D = 5 and 6, all consistent. No bisection exists in any D. The threshold mass is unsettled: 0.30 a [SH02]
  against 0.22 a [GGS09b].
- **What it would add.** A bisection with lifetime fits in D = 5 and 6, and the D-dependence of the threshold mass.
- **Cost.** High. Neither repository can evolve through a throat (CG §5.2: in an areal-radius gauge a minimal sphere
  shows up as a → ∞). It needs a two-ended 1+1 code in double-null or proper-radius form, days of work before the first
  run.

### 2.4 Charged and asymmetric wormholes (branch `wip/wormhole-general`)

- **State of that branch** (not on main):
  - asymmetric growth rates at D = 4–40, with a large-D fit whose free slope matches the leading √ω to 4×10⁻⁸ (γ₁ = 1)
    and 4×10⁻⁷ (γ₁ = 0.5);
  - GGS09a's Table I reproduced at D = 4;
  - for the symmetric charged wormhole, the pair of real rates merges into a complex, oscillating growing pair at ε₂*,
    with ε₂*(D − 2)² extrapolating to 1.00.
- **Next there, cheap.** Derive the merge point's leading-order limit, ε₂*(D − 2)² → 1, from `leading.py`'s leading
  equation (hours), then write it up. This belongs to that branch's session and is not duplicated here.

### 2.5 Hayward's statements in D dimensions

- **Known.** BW §1's slope formula holds in every D. For any warped product M² × Sⁿ the Einstein tensor's ++ component
  is G₊₊ = −(n/r)∇₊∇₊r, which with g₊₋ = −e^{−f} gives BW's expression for every n (BW checked n = 2, 3 and 4). Nozawa and
  Maeda prove the signature law in n dimensions for Einstein–Gauss–Bonnet gravity [NM08, Proposition 10]. In the GR
  branch, under the null energy condition, an outer trapping horizon is non-timelike.
- **What it would add.** Nothing to compute. BW §1 should cite [NM08] for D > 4.

### 2.6 Two-field and evolution tests (CG §4.4–4.5)

- **Boost-rotating self-similar solutions** (CG §5.3 item 3). These are the O(1,1) real form of Hirschmann–Eardley's
  equations, with CLD's `css_lateral.py`. Their existence is unknown and the search takes days. It is the only route
  found to a genuinely two-field critical solution.
- **A two-field 1+1 bisection.** This repository's `phase5/spherical` code with a second, ghost field. It is the direct
  nonlinear test that a ghost admixture leaves γ and Δ unchanged. It takes days and cannot follow throats.
- **Non-spherical ghost modes** (ψ ∝ Y_ℓ, ℓ ≥ 1). These are still test fields, with the ℓ(ℓ + n − 1)/r² term added to
  §1.1's equations.
  - [MGG99] show that all non-spherical perturbations of the coupled problem decay at D = 4. The ghost's ℓ ≥ 1 test
    field is a different operator.
  - It is expected to decay faster than ℓ = 0 (**conjecture**).
  - Done in double-double at D = 4, 5, 6, 10 ([`ghost_dd.md`](wormhole_next/ghost_dd.md), issue #350; the float64 run is
    [`ghost_l1.md`](wormhole_next/ghost_l1.md), #36), with the ℓ term added in a Rust copy of CLD's test field (CLD's kernel has
    none). The ℓ = 0 control reproduces §1.3 to 10⁻⁹ at all four D on the M 64 layout; at D = 4 the M 48 background misses by
    3.3e-8. ℓ = 1 and 2 have no zero with Re λ > μ₀ − 0.08 and |Im λ| < ω/2 at any of them (counts 0 at two layouts, planted
    pairs counted). In the other half of the period (ω/2 < |Im λ| < 3ω/2) there is none either at D = 5, 6, 10 (one layout);
    at D = 4 it holds the nearest ℓ ≥ 1 zero, the ℓ = 1 pair −0.37127 ± 1.41470 i, 0.0061 left of μ₀, then the ℓ = 2 pair
    −0.64069 ± 0.86358 i in the lower half. So the conjecture holds for Re λ from μ₀ − 0.08 up to aL (0.08 at D = 4, 5; 0.30 at D = 6;
    0.26 at D = 10) and, at D = 4, up to Re λ = 6.7 (**numerical evidence**, double-double, no bound). Rates located: `ghost_dd.md`
    §2.3. The image pairs left of μ₀ − 0.08 in the wide upper strip are located (`ghost_dd.md` §5, issue #486; Delves–Lyness at M 32,
    Newton at M 64): ℓ = 1, D = 5: −0.69753 ± 1.57759 i; ℓ = 1, D = 6: −0.84384 ± 1.27699 i; ℓ = 2, D = 6: −1.51859 ± 1.68122 i; ℓ = 2,
    D = 10: −1.89588 ± 1.50666 i, each 0.25 or more left of μ₀, so at D = 5, 6, 10 the least damped ℓ = 1, 2 zero with Re λ < aL in one
    period is located (**numerical evidence**, double-double). Not done: ℓ ≥ 3, D > 10 and other D. At D = 5 (ℓ = 1) the M 32 layout at
    Taylor order 36 holds one unpaired zero near a candidate pole that is absent at kt = 60 and at M 64; the wide-strip counts at D = 6 and
    10 that differed at CLD's M 48 states are not a property of that layout: the same states rebuilt from M 64 equal the native ones to
    1e-21, the Taylor segment plan of CLD's `setup` follows the state's last bits, the determinant at the production order kt = 36 follows
    the plan (ln|det| by up to 2.5, phase by 3 rad) and the counts with it, and at kt = 60 the native and the rebuilt M 48 states give M 32's
    and M 64's counts (`ghost_dd.md` §6, #485; **numerical evidence**); the D = 5 M 32 stray zero of #486 has the same cause. At D = 4 the M 48
    background is the M 48 solution but under-resolved (Δ 2.6e-7 off M 64, μ₀ −3.3e-8 off §1.3, a geometric law in M with ratio about 150
    per 16 modes): use M ≥ 64. #36's D = 4 brackets are not confirmed (its ℓ = 1 B pair
    lies at −2.398, outside (−2.0, −1.2)). The independent check is #365.
  - Independent check ([`ghost_indep.md`](wormhole_next/ghost_indep.md), issue #365): a second float64 solver sharing only CLD's
    stored background states reproduces #350's ℓ = 2 zeros at D = 4 and D = 5 to 2e-11 (−0.6406895506 ± 0.8635817733 i and
    −1.2503198463 ± 0.7846322750 i) and the ℓ = 0 rate at D = 4 to 6e-13; the ℓ-term mutation moves the D = 4 zero 7.6e5 times its
    spread. No ℓ = 1 zero is found in (−1.9, 0.1) × |Im| < 0.9118 at D = 4. Three declared checks of the solver fail
    (K2 at D = 5, 6 by 1.5× and 1.04×; K2b at D = 10 by 24×); #350's ℓ = 1 zeros (−0.37127 + 1.41470 i and −2.398 + 0.445 i) lie outside
    the boxes searched and were not reproduced (**numerical evidence**).
    *Update from #496* (raw `I496-win`): the same solver finds #350's ℓ = 1 zero nearest μ₀, −0.371265760050 + 1.414697757800 i, to 2e-13,
    the only zero in Re −0.8 … 0.1, Im 0.9118 … 1.9, with a spread of 3.5e-9 over nine solver choices. The ℓ = 2 box Re −2.0 … −1.2,
    |Im| < 0.9118 holds no zero, as #350 finds and against #36's pair. The ℓ = 1 zero at −2.398 + 0.445 i is beyond the float64 solver:
    there ln|det| ≈ −200 to −250 jumps by 2 to 4 between points 1e-4 apart, so the argument principle does not converge (both box-2 runs
    were stopped unfinished). So the two independent codes agree on every zero both resolve (**numerical evidence**).

## 3. Ranked list

| rank | step | what it settles | cost | what exists |
|---|---|---|---|---|
| 1 | Correct BW §3 and §6.2, CG §2.3, §4.3 and §5.3, and PLAN with CLD's counts and the pilot's μ (draft in §5) | the stale "untested" | an hour of editing, no CPU | §1.2, §1.3 |
| 2 | Finish the ghost sector on CLD's code (§4) | the escape, as numerical evidence on all of 4 ≤ D ≤ 78; BW's exponent and δ_Q as functions of D; a test of μ∞ = −1 | about 10 h of CPU at 2–4 threads; no new code | `ghost_mu.py`, CLD's `modecount_test.py` and `modecount_test_axis.py`, states at D = 4–67 in CLD's `hp/data` |
| 3 | One unstable mode in every D for the symmetric wormhole (§2.1) | Paper III's type I reading on a proof | about a day, analytic with sympy checks | Paper III's master equation, [CPS20]'s D = 4 argument |
| 4 | Non-spherical ghost modes, ℓ ≥ 1 (§2.6) | whether a non-spherical admixture also fades | double-double done (#350); independent check #365, #496: ℓ = 2 and the ℓ = 1 zero nearest μ₀ reproduced; Re < −1.9 beyond float64 | `ghost_dd/` (Rust, double-double) with `ghost_dd.py`; float64 `ghost_l1.py` superseded |
| 5 | μ∞ from the inner problem's linear Stokes condition (§1.5) | **done (#34)**: −1.0020 ± 0.0026 at M = 5, consistent with −1; its truncation sequence has two terms | new code `mu_inf_stokes.py` on CLD's `solver/inner_stokes` | the refined inner background |
| 6 | Paper III: Ω₁ derived, Ω₂ computed and identified (§2.2) | the next order | a day each | `matched.py`, `order3.py` |
| 7 | The charged pair's merge, ε₂*(D − 2)² → 1, at leading order (§2.4) | a closed form for the merge | hours | `wip/wormhole-general` (its session) |
| 8 | Two-field 1+1 bisection near Choptuik's threshold (§2.6) | γ and Δ unchanged by a ghost admixture, nonlinearly | days | `phase5/spherical` |
| 9 | Boost-rotating self-similar solutions (§2.6, CG §5.3) | a genuinely two-field critical solution, if one exists | days, existence unknown | CLD's `css_lateral.py` |
| 10 | Type I lifetime bisection in D = 5 and 6 (§2.3) | Paper III's lifetime law, properly | a week, with a two-ended evolution code first | nothing |
| 11 | Hayward in D dimensions (§2.5) | nothing new | a citation | [NM08] |

The D = 5 discrepancy (§1.4) is not a step of its own. Our side is checked, and step 2's other-sector scans and boxes at
D = 5 are the remaining diagnostics.

## 4. Recommendation

Start with step 2, after the one-hour step 1.

It is the question the escape argument actually rests on. It runs on code and states that exist, and the pilot has
validated the method against [GMG96], CLD's own runs, a planted zero and a wrong operator. It also gives the two numbers
BW and a charged-collapse reader want, 2|μ|γ and δ_Q, at every D. Concretely, from CLD's `hp/` with its `.venv`, with
2 threads per job, at most two jobs, nice 10:

1. Winding counts in the D gaps (about 100 to 350 evaluations each, 0.5–2 h at M 48):
   `python3 modecount_test.py <state> --threads=2 --data=<folder> --allow_unraw`, on D = 5, 6, 7 (`T79-win/down_D*`)
   and D = 52, 60 and 67 (`hp/data/states/up9_D52.0414.npz`, `up13_D60.0020.npz`, `hp/data/large_d/up70_D67.0115.npz`).
   Each run gets a `--plant` control.
2. The leading-mode boxes, from just right of the real zero to the origin, at D = 5, 16.76 and 45.05. Run the same script
   with `--boxes=B0,U0 --aLL=<μ + 0.03>` and a `--plant` inside.
3. The other parity sector: `modecount_test_axis.py <state> --s=1 --lo=-1.6 --hi=-0.02` at the pilot's D.
4. μ(D) at about 10 more D between 50 and 78 with `wormhole_next/ghost_mu.py`. Then extrapolate μ∞ with the
   planted-truth protocol (synthetic μ(n) with a known limit through the same fit code, criteria written first) and test
   μ∞ = −1.

Output belongs either here (logs beside the scripts, as in the pilot) or in a CLD raw-data folder if the coordinator
makes it a CLD task. CLD's writers need `--allow_unraw` for the first. Step 3 of the ranked list, the one-mode proof, is
the best next analytic task and can run in parallel, since it needs no CPU.

## 5. Proposed text for BW, CG and PLAN (for the coordinator)

*Applied on 2026-11-06 (commit ce5bbe1), and updated with §6's results.*

These are drafts. The numbers come from §1.3.

- **BW, Summary, fourth bullet.** Replace the last two sentences by: "Its energy at horizon formation, relative to the
  black hole's, falls like (p − p*)^{2|μ|γ}, with μ the least-damped ghost-sector rate: exponent 0.273 in D = 4, 0.366 in
  D = 5, rising to 0.95 at D = 45 (wormhole_next.md §1.3). So the first horizon is always a black-hole horizon. The escape,
  a ghost-sector mode that grows in some D, has been looked for and not found at D = 4, 8.25, 16.76, 30.07 and 45.05
  (choptuik-large-d, notes/GHOST_ADMIXTURE.md; numerical evidence)."
- **BW §3, the list of known values.** "μ = −0.3651 at D = 4 (choptuik-large-d; [GMG96]: −0.362 ± 0.012), −0.4430 at
  D = 5 ([MGM26]'s evolutions give −0.448; see wormhole_next.md §1.4), and the values at D = 6–67 in wormhole_next.md
  §1.3." In item 5, use the exponents from that table. The closing sentence becomes: "It rests on μ < 0 for every
  ghost-sector mode except the boost: numerical evidence from counts at five values of D and real-axis rates at 12 from
  D = 4 to 67."
- **BW §6.2.** "Tested since (numerical evidence). choptuik-large-d's argument-principle counts of the test field's
  determinant find only the boost for −0.1 ≲ Re μ ≲ 6.2 at D = 8.25, 16.76, 30.07 and 45.05, and near the imaginary axis
  at D = 4 (notes/GHOST_ADMIXTURE.md there). The least-damped real rates at D = 4–67 are in wormhole_next.md §1.3. Still
  open: counts for 4 < D < 8.25 and D > 45, and the region between the real zero and Re μ = −0.1, which decides whether
  the real zero is the least-damped mode." Also note that the computation used CLD's `hp/modecount_cx`
  (test = TEST_ON), not a frozen-metric `dss_ell.py`.
- **CG §2.3, item 3.** Replace "In D = 5 the leading imaginary-perturbation rate is μ = −0.448 [MGM26] … not re-read" by
  "In D = 5, [MGM26] fit μ = −0.448 to evolutions (window −0.450 to −0.446). The test-field determinant gives −0.4430
  (wormhole_next.md §1.4)."
- **CG §4, item 3.** Replace "Unknown in D > 5: whether the decay … persists" by "Tested at linear order in D = 4–67
  (choptuik-large-d GHOST_ADMIXTURE.md; wormhole_next.md §1.3): no growing ghost-sector mode in the regions counted. The
  nonlinear test (an evolution) and the counts listed in wormhole_next.md §1.2 remain."
- **CG §5.3, item 1.** Mark it done, with the pointer to CLD's GHOST_ADMIXTURE.md.
- **CG §1.1, first row** ("proven for the whole static family"). Say instead that GGS09a's proof covers γ₁ ≠ 0, that the
  symmetric member is argued by continuity there, and that it is treated by [CPS20]. Read CPS20 before fixing the wording.
- **PLAN.md, "Later", "Untested prediction".** "Tested at linear order (numerical evidence, D = 4–67): no ghost-sector
  mode other than the boost grows (choptuik-large-d notes/GHOST_ADMIXTURE.md; notes/wormhole_next.md). Next:
  wormhole_next.md §4."

## 6. Step 2: the ghost sector finished on CLD's code

Run on 2026-11-06 on this Mac, read-only on CLD as in §1.3, at 2 threads per job and at most two jobs, nice 10. Wall time
was about 3 h.

- **Queues.** `wormhole_next/step2.sh` (queues P, Q), `step2b.sh` (R), `step2c.sh` (S) and `step2d.sh` (T).
- **Output.** Logs in `logs2/`. The counts' evaluation caches and records are in `counts/`, written per evaluation, so a
  restart loses nothing. The other-sector scans are in `axis_s1.jsonl`, the real-axis zeros in `ghost_mu2.jsonl`.
- **Checks.** `step2_table.py` (log `step2_table.log`): C1–C3 all pass. `mu_inf.py` (log `mu_inf.log`) exits 1, because
  its planted-truth test fails (§6.4).

### 6.1 Winding counts: no other zero right of the real one

Each count is CLD's `hp/modecount_test.py` (edges refined until every phase step is below π/4) with the left edge aLL
just right of the real-axis zero μ. In every count the strip |Im μ| < 1.5ω holds every Floquet exponent once (§1.2).
Every count has a planted pair (μ_p, μ̄_p) inside B0, which B0 must count as 2 more (C2), and every plain count must
show winding 0 in every box (C1).

| D | state (M) | counted here | with CLD's | zeros besides μ = 0 | planted pair | evaluations |
|---|---|---|---|---|---|---|
| 4 | lowDn_D4 (48, 11 nodes) | −0.345 < Re μ < 6.70 (B0, U0, then full) | | 0 | −0.25 ± 0.5i in B0, 2.0 ± 1.0i in full: +2 each | 67 (one cache) |
| 5 | T79 down_D5 (48) | −0.423 < Re μ < 6.70 | | 0 | −0.30 ± 0.6i: +2 | 69 |
| 6 | T79 down_D6 (48) | −0.425 < Re μ < 6.70 | | 0 | −0.35 ± 0.6i: +2 | 69 |
| 7 | T79 down_D7 (48) | −0.477 < Re μ < 6.70 | | 0 | −0.40 ± 0.6i: +2 | 68 |
| 8.25 | modecount_state (32) | −0.532 < Re μ < 0.248 | to 6.70 | 0 | −0.45 ± 0.6i: +2 | 42 |
| 10 | up_D10 (48) | −0.596 < Re μ < 6.70 | | 0 | −0.45 ± 0.6i: +2 | 84 |
| 12 | up_D12 (48) | −0.715 < Re μ < 6.70 | | 0 | −0.55 ± 0.7i: +2 | 92 |
| 16.76 | up2 (32) | −0.751 < Re μ < 0.300 | to 6.26 | 0 | −0.60 ± 0.8i: +2 | 57 |
| 20.04 | up2_D20.0437 (32) | −0.794 < Re μ < 6.31 | | 0 | −0.65 ± 0.8i: +2 | 92 |
| 30.07 | up6 (32) | −0.922 < Re μ < 0.300 | to 6.18 | 0 | −0.70 ± 0.8i: +2 | 68 |
| 45.05 | up7 (32) | −0.896 < Re μ < 0.300 | to 6.28 | 0 | −0.70 ± 0.8i: +2 | 64 |
| 52.04 | up9 (32) | −0.962 < Re μ < 6.00 | | 0 | −0.70 ± 0.8i: +2 | 98 |
| 60.00 | up13 (32) | −0.967 < Re μ < 6.11 | | 0 | −0.70 ± 0.8i: +2 | 101 |
| 67.01 | up70 (32) | −0.910 < Re μ < 6.66 | | 0 | −0.70 ± 0.8i: +2 | 97 |

At these 14 values of D from 4 to 67 (D = 10, 12 and 20.04 added by #30, [`step3.md`](wormhole_next/step3.md)) the ghost sector has no growing mode, and the least-damped mode is the real-axis
zero of §1.3 and §6.3 (numerical evidence). Values of D between them are not counted. A mode would have to cross
Re μ = 0 and come back between counted D, against the smooth μ(D) below.

### 6.2 The other parity sector

The other parity sector is the line Im μ = ω, scanned with CLD's `hp/modecount_test_axis.py` for −1.6 < Re μ < −0.02.
A zero there appears as a phase jump between grid points.

| D | phase jump in | refined on the line |
|---|---|---|
| 5 | (−0.96, −0.92) | −0.949968 |
| 6 | (−1.00, −0.95) | −0.975829 |
| 7 | (−1.00, −0.95) | −0.988805 |
| 8.25 | (−1.00, −0.96) | −0.996904 |
| 10 | (−1.05, −1.00) | −1.001661 (#30) |
| 12 | (−1.05, −1.00) | −1.003390 (#30) |
| 16.76 | (−1.04, −1.00) | −1.003319 |
| 20.04 | (−1.04, −1.00) | −1.002664 |
| 30.07 | (−1.04, −1.00) | −1.001217 |
| 45.05 | (−1.04, −1.00) | −1.000398 |
| 52.04 | (−1.04, −1.00) | −1.000242 |
| 60.00 | (−1.04, −1.00) | −1.000135 |
| 67.01 | (−1.04, −1.00) | −1.000077 |

There is one zero per scan, always more damped than the real one (C3). *Update from #30:* it crosses −1 between D =
8.25 (−0.996904) and D = 10 (−1.001661). The departure below −1 is 0.00166 at D = 10, 0.00339 at D = 12, 0.00332 at
D = 16.76 and 0.00266 at D = 20.04, then falls: its maximum lies between D = 10 and 17 and is not located. The
refinements at D = 10 and 12 use a 0.005 grid, because the secant from the 0.05 grid left the line
([`step3.md`](wormhole_next/step3.md) §2). The claim that the departure falls faster than 1/n² at large D is not
tested there. D = 4 has none in (−0.7, −0.02) (CLD).

### 6.3 μ(D) beyond D = 67, and a conditioning wall at D ≥ 74

| D | state | μ | pivot(0)/pivot(−h) | 2\|μ\|γ | δ_Q |
|---|---|---|---|---|---|
| 30.07 | modecount_state M 48 | −0.9423919782 (M 32: same to 10⁻¹²) | 9×10⁻¹² | | |
| 52.04 | up9 | −0.9820679890 | 2×10⁻¹⁰ | 0.9581 | 24.889 |
| 55.04 | up10 | −0.9840968362 | 1×10⁻⁹ | 0.9612 | 26.381 |
| 58.01 | up12 | −0.9857920452 | 2×10⁻⁸ | 0.9639 | 27.862 |
| 60.00 | up13 | −0.9867848269 | 2×10⁻⁸ | 0.9655 | 28.857 |
| 68.50 | T84 pin7 (full) | −0.9900225636 | 4×10⁻⁵ | | |
| 70.50 | T84 pin7 (full) | −0.9906206434 | 4×10⁻⁵ | | |
| 72.00 | T75 pin7 | −0.9912815543 (marginal) | 7×10⁻⁴ | | |
| 73.27 | T75 pin7 | −0.9918991512 (marginal) | 2×10⁻³ | | |
| 74, 76, 78.10 | T85 pin7 x80 (nodes to 0.8) | rejected | 0.02–0.17 | | |
| 74, 76 | T85 pin7 x85 (nodes to 0.85) | rejected | 1–2 | | |

- **The ratio.** pivot(0)/pivot(−h) measures how far the exact zero μ = 0 stands out from its neighbourhood. It is
  10⁻²³ to 10⁻¹³ up to D = 45, 10⁻⁶ to 10⁻⁵ at D = 67–70.5, and of order 1 at D ≥ 74.
- **D ≥ 74.** The determinant is numerically singular at every μ there, so those zeros mean nothing. This is the
  double-double precision wall that CLD's large-D runs met at D ≈ 73, where they moved to pinned and quad-double
  solves. CLD lists "the pinned determinant for the mode scans at D ≥ 73" as open.
- **D = 72 and 73.27.** These are marginal. n²(μ + 1) drops there to 42.7 and 41.1, from a smooth 45.4 → 44.0 over
  D = 30–70.5, so they are treated as unreliable.
- **γ.** For the exponents, γ is CLD's (`hp/data/local/gamma_dd.jsonl`). None is stored above D = 61.
- **Result.** μ(D) is now known from D = 4 to 70.5. It falls monotonically, with n²(μ + 1) rising to about 45 by D ≈ 30
  and then slowly declining.

### 6.4 μ∞: the planted-truth test fails, so no value is quoted

`mu_inf.py`'s estimator and pass criteria were committed before it saw the step-2 data (commits 84cf3b8, 8f7261c). The
conditioning selection (ratio < 10⁻⁴) was added after the D ≥ 74 runs and before its first real run (49a9e78). The
estimator is the spread of 9 fits in 1/n, with 2–4 terms, starting from the three lowest D ≥ 16.

On synthetic data on the same D grid (D = 16.76 to 70.5):

| plant | estimate (midpoint ± half-range) | pass |
|---|---|---|
| T1, L0 = −1.00 | −1.0057 ± 0.0105 | yes |
| T1, L0 = −0.98 | −0.9988 ± 0.0173 | **no** |
| T1, L0 = −1.02 | −1.0064 ± 0.0112 | **no** |
| T2, (a + b ln n)/n² tail, L0 = −1 | −1.0060 ± 0.0103 | yes |
| T3 control, the −1.00 model shifted by −0.05 | −1.0557 ± 0.0105 (−1 excluded) | yes |
| T4, a pole at n = −8.3 | −1.0056 ± 0.0105 | yes |
| T5, t^{5/2} (informative) | −1.0056 ± 0.0105 | |

Models built to fit the data with limits −0.98 and −1.02 come back as −1.00 ± 0.01–0.02. The estimator cannot tell
limits within about ±0.02 of −1 apart on this D range, so by the protocol no μ∞ is quoted.

Two things are reported but not used:
- the free 1/n fit with 5 terms gives −1.0005;
- refits with the limit held at −0.98, −1.00 and −1.02 leave maximum residuals 1.8×10⁻⁴, 7×10⁻⁶ and 1.7×10⁻⁴.

μ∞ = −1 stays a conjecture, consistent with the data. The other sector's zero (§6.2) converging to −1 points the same
way. The inner Stokes problem (§1.5, #34) gives −1.0020 ± 0.0026; μ(D) from D ≥ 74, which needs a pinned or quad-double
test-field determinant, is the other test.

**Update 2026-12-17 (#33): a second estimator was designed and still fails.** The design, the pass rules and every
candidate with its planted results are in [`wormhole_next/mu_inf2.md`](wormhole_next/mu_inf2.md), written and committed
before any new estimator ran. The plants now include out-of-class forms (t² ln(1/t), a pole, t^{5/2}), each refitted to the
real records, and held-out forms (t^{3/2}, a second pole, a mixed set), with noise like the data's (10⁻⁷ below D = 62,
8×10⁻⁶ above). The limit for each plant is within ±0.01.

| round | candidates | outcome |
|---|---|---|
| 1 | 14: fixed-order fits, cross-validated order, stacking, Padé, empirical Bayes | none passes. Two (all records with 6 terms, D ≥ 20 with 5 terms) keep every limit within 0.0081 and 0.0096, but their error bars cover only 9 of 21 draws on some plant |
| 2 | 4: those two with two other bars | none passes. A fixed bar of 0.01 passes the first five rules, and the held-out plants then miss by 0.0115 and 0.0129 |

The errors are truncation bias, not noise. The real records were not used and no μ∞ is quoted. With added records out to
D = 150 both candidates meet every rule on the plants (the 6-term fit already at D = 100 if the added records are as smooth
as the D ≤ 60 ones); that is the range #32's D ≥ 75 states would have to supply. μ∞ = −1 stays a conjecture and §1's line stands.

### 6.5 What step 2 settles, and what remains

**Settled (numerical evidence).**
- At the 14 values of D counted from 4 to 67 (three added by #30), the ghost sector of Choptuik's solution has no growing mode.
- Its least-damped mode is the real-axis zero μ(D), negative and decreasing from −0.365 (D = 4) to −0.991 (D = 70.5).
- The other parity sector's slowest mode is more damped at every D scanned.
- BW's fade-out exponent 2|μ|γ rises from 0.27 (D = 4) to 0.97 (D = 60).

**Remaining.**
- Values of D between the counted ones.
- D > 73, where a new determinant is needed.
- μ∞.
- The D = 5 discrepancy with [MGM26] (§1.4, unchanged).
- Non-spherical ghost modes.
- An evolution, the nonlinear test.

## 7. Step 3: one unstable radial mode in every D (proved)

The proof is in [`wormhole_largeD/one_mode.md`](wormhole_largeD/one_mode.md), and its checks are in `one_mode.py`
(log `one_mode.log`: all pass, all controls fire).

- **What is proved.** The massless, reflection-symmetric Ellis wormhole has exactly one unstable spherically symmetric
  mode in every D ≥ 4. The mode is even across the throat, and there is no odd one.
- **What is assumed.**
  - Paper III's master equation in the gauge δφ = 0, checked symbolically there for symbolic n.
  - Standard spectral facts for −d²/dl² + U with U bounded and vanishing at infinity (refs. in one_mode.md): self-adjointness,
    σ_ess = [0, ∞), and exponential decay of bound states.
- **How the proof goes.**
  - With Y = rZ, q = Z′/w and χ = s q, where s = r′ r^{(n−2)/2} and w = s², Paper III's equation becomes
    −χ″ + Uχ = −W²χ with U = (n − 2)(n − 4)/(4r²) − 3n²/(4r^{2n}), regular at the throat. At D = 4 this is [CPS20]'s
    −3/r⁴.
  - The odd zero-energy solution s is positive for l > 0, so the odd sector has no unstable mode.
  - The even zero-energy solution s·H has exactly one positive zero. For D ≥ 6 this rests on the sign of a Beta function,
    H(∞) = −B(1/2 − 1/m, −1/2)/(2m) < 0 with m = D − 3. For D = 4 and 5, H diverges to −∞.
  - A Wronskian comparison lemma and a variational argument then give exactly one even negative eigenvalue.
- **Checks.**
  - Each identity is checked in sympy with a control: S1–S5.
  - Numerically (N1–N4): the Beta formula against the integrated ODE at m = 3–25; the zero counts at D = 4–50; and the
    bound state's −E against Paper III's W² to 3×10⁻⁹ (D = 4, 10, 20, 50). The control, a wrong potential, moves it by
    0.14–11%.
- **Relation to the literature** (read for this):
  - [GGS09a] prove D = 4 for γ₁ ≠ 0 and argue γ₁ = 0 by continuity.
  - [CPS20] sketch γ₁ = 0 with a non-normalizable zero-energy solution.
  - Two searches found no proof for D > 4.
  - critical_ghost §1.1 overstated GGS09a and is corrected.

## Files

All in `wormhole_next/`. `ghost_mu.py` runs under CLD's `.venv` (it needs hpkernel and `modecount_cx`), as the
queue scripts do. The other two need only this repository's setup (numpy, sympy).
`ghost_mu_graph.py` draws `ghost_mu.svg`, μ(D) from the two record files, with `mu_inf.py`'s selection (standard library only).
- `ghost_mu.py`: real-axis zeros of CLD's test-field determinant (mode 1) or its control (mode 2), with a planted zero
  (`--plant`).
- `ghost_mu_table.py`: the table of §1.3, its six checks and the μ∞ fits. Run it as
  `python3 ghost_mu_table.py [--cld=… --raw=…]`; it exits 1 because check 3 fails. Its output is in
  `ghost_mu_table.log`.
- `inner_test_field.py`: the D = ∞ test-field equations of §1.5 (sympy, with a control).
- `mu_inf_stokes.py`, `mu_inf_stokes_bg.py`, `mu_inf_stokes_table.py`, `mu_inf_stokes_output.txt`: μ∞ from the inner Stokes
  problem (#34, [`mu_inf_stokes.md`](wormhole_next/mu_inf_stokes.md)); the first two run under CLD's `.venv` on a read-only clone.
- `run_pilot.sh` (queues a and b), `run_pilot2.sh` (c and d), `run_pilot3.sh` (e, the second layout), `run_pilot4.sh`
  (f, the line Im μ = ω), `run_pilot5.sh` (g): the queues as run. Also `logs/`, `ghost_mu.jsonl` and
  `modecount_test_axis.jsonl`.
- The second-layout state is not kept, since `*.npz` is ignored here. `run_pilot3.sh` remakes it.

## References

- [GMG96] C. Gundlach, J. M. Martín-García, "Charge scaling and universality in critical collapse", PRD 54, 7353 (1996),
  arXiv:gr-qc/9606072 (as in BW). μ₁ = 0.362 ± 0.012 with τ = ln(t/r₀), that is μ = −0.362 here.
- [MGM26] S. Mittal, C. Gundlach, L. Martel, "Critical and extremal gravitational collapse of a spherical charged scalar
  field in 4+1 spacetime dimensions", arXiv:2609.17207 (2026; title from arXiv, journal none). Read for this note through
  the arXiv HTML page via a summarizing fetch, so the quotes are close but not guaranteed byte-exact.
  - μ is "the least negative λᵢ associated with χ", taken as the value that makes χ_rot e^{−μτ} "most strictly periodic";
    "μ ∈ [−0.450, −0.446]", "the midpoint μ = −0.448".
  - Eq. (66): δ_Q = (D − 2 − μ)γ. Also γ ≃ 0.41325, Δ ≃ 3.224, δ_Q ≃ 1.425.
  - No error bars; μ only at D = 5.
- [GGS09a], [GGS09b], [SH02], [ST17], [TS13]: see CG.
- [CPS20] F. Cremona, L. Pizzocchero, O. Sarbach, "Gauge-invariant spherical linear perturbations of wormholes in
  Einstein gravity minimally coupled to a self-interacting phantom scalar field", PRD 101, 104061 (2020),
  arXiv:1911.13103 (journal from the DOI on the arXiv page). Read for §7 and wormhole_largeD/one_mode.md.
- [NM08] M. Nozawa, H. Maeda, "Dynamical black holes with symmetry in Einstein–Gauss–Bonnet gravity", arXiv:0710.2709,
  CQG 25, 055009 (2008) (INSPIRE; #49). Proposition 10 read through ar5iv via a summarizing fetch.
- [MGG99] J. M. Martín-García, C. Gundlach, "All nonspherical perturbations of the Choptuik spacetime decay", PRD 59,
  064031 (1999), arXiv:gr-qc/9809059 (journal from a search summary of the arXiv listing).
- CLD: choptuik-large-d at main fece0ba, in particular notes/GHOST_ADMIXTURE.md, the README (Proposition 5) and
  matter/LITERATURE.md §8.
