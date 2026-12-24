# The linear throat response to #255's pulses at D = 5, B = 0.02 and 0.04, and D = 4 (#289)

Driver: [pulse_response.py](pulse_response.py) (imports `ellis_spectrum.py` (#272's `Evo`) and `dn.py` unchanged). Output of record: [pulse_response_output.txt](pulse_response_output.txt).
Raw output: negative-mass-raw `I289-negative-mass-sprite1` (README, `cache/` with the matched slice data, `logs/`, `logs/devmut/`).
Status words as in AGENTS.md: every number is *numerical evidence* unless marked *checked symbolically*. No sentence here says a result is new.
Units: throat radius a = 1, t the proper time of the static wormhole, 8πG = 1, n = D − 2.

## Design (written before the runs of record; copy in the raw folder as DESIGN.md)

**Order of work, stated honestly.** The derivation, the symbolic checks, the code, the planted cases, and one development pass of every stage (`logs/dev_*`, `logs/devmut/`) came first.
The development pass was read: it fixed the bars of NL-A and NL-N (a first window t in [4.5, 7] failed because the unstable mode amplifies the truncation error, and B = 0.1, 0.2 was too nonlinear), the estimator rule, and the effects of the mutations below.
The prediction of acceptance 2 (below) was formed from the structure before the sourced evolution was run; the development pass agreed with it (2.02), and no bar of an acceptance criterion was changed after it.
The runs of record are the same code, rerun after this section was saved (`~/out289/DESIGN.md`).

### What is evolved

The linear problem in #272's gauge and variable: Y(t, l) = δr − (r₀′/φ₀′) δφ_ghost (gauge invariant for the static background), Y_tt = D Y + S.

| piece | content | how it enters |
|---|---|---|
| ghost pulse A (first order) | Y = δr − (r₀′ r₀ⁿ / q) A g on the ray x⁻ = 0, with δr from the linearised Raychaudhuri constraint `δr'' = (φ₀ₛ²/n) δr + 2 r₀ φ₀ₛ A gₛ / n` (r(0) = 1, rₛ(0) = 0, f = 0, as `dn.ellis_rays`) | data only; no source (the cross term of the pulse with the background gradient) |
| normal pulse B (second order) | data Y = δ²r on the ray from `δr'' = (φ₀ₛ²/n) δr − (r₀/n) B² gₛ²`; the field χ = B g on the ray is a test field on the static wormhole, χ_tt = χ'' + n (r₀′/r₀) χ' | data plus the source `S = −2(n−1) G / r₀`, `G = M / (r₀ⁿ⁻¹ r₀′)`, `M′ = r₀ⁿ (χ_t² + χ_l²) / (2n)` (the stress symmetrised under l → −l) |
| what is dropped | A² g_s² (A*²/B² = 6.7e-4 at B = 0.02), the cross terms A B², B⁴, and the effect of the metric perturbation on χ | |

*Checked symbolically* (sympy, n = 2 and 3, `python3 pulse_response.py sym`, 12 checks): with L = Y′/r₀′ + G and N = L − nY/r₀ + c(t), E2 is Y_tt = DY − 2(n−1)G/r₀ for a time dependent G; E1tl is n (r₀′/r₀) G_t; E1tt + E1ll is (2n/r₀)(r₀′ G′ + (n−1) G/r₀) = (r₀ⁿ⁻¹ r₀′ G)′ · 2n/r₀ⁿ; and with G = M/(r₀ⁿ⁻¹ r₀′) and the M above, E1tl, E1tt and E1ll equal χ_t χ_l, χ_t², χ_l² once χ obeys its wave equation.
The integration "constant" of M is fixed by regularity at the throat (the even sector). The homogeneous solution of M is #272's translation mode. Only the even sector moves r_th at first order, so the evolution is the half line with Y even.

**Even sector from a one-sided family.** G is one sided (pulses on the + ray only). The solution is Y_even + Y_odd with Y(t, −t) = 0 on the left ray, so Y_even = Y_odd = ½ Y_ray on the right ray: the target is **half** the ray data (mutation `no_half` was dropped; the factor is tested through NL-A and NL-N). The stress is the mirror average, χ_even² + χ_odd².

**From null data to a slice, and what it costs.** The wedge solution depends only on the ray data, so the slice data are any data whose solution has the right values on the ray. They are found by an ingoing wave with the WKB amplitude (Y = r₀′ r₀^{n/2} u, χ = r₀^{-n/2} u), then a fixed-point iteration on the ray residual (Y(t, l = t) − target, t ≤ 20), to 1e-6 of the scale (the naive ingoing wave without the iteration misses the ray by 20 % at D = 5: `no_match`). The data outside the wedge carry a tail that is not a physical energy; the source in the wedge does not use it. The cost of the change is measured, not argued: PL-match (the cached data reproduce the ray to 2e-5 of the scale) and the comparison with the nonlinear solver below.

**The tuning.** #255's tuned member has no growing mode. The linear analogue, as in #272's code, is the removal of the growing component at every step (T1, the estimator of record). The removal is not unique with a source: T2 subtracts only the net growth Λ∞ e^{Wt} v (late-time subtraction; the early transient stays) and T3 is the exactly tuned member A = A_lin*, with Λ∞(A_lin*, B) = 0. T2 and T3 are reported, not gated. A_lin*/B² is a number of the linear theory; the nonlinear p*ₕ differs from it by its h² offset and O(B²) terms ("the linear projection and the nonlinear h-dependent tuning differ").

### Grids and readings

| item | declaration |
|---|---|
| linear grid | #272's `Evo`: staggered, RK4, dt = 0.4 h, h = 0.01 and 0.005, series are the Richardson combination; domain t + 40 |
| amplitudes | A = p*ₕ of #255 at h = 0.00354: 5.179191e-4 (B = 0.02), 1.662513e-3 (B = 0.04), D = 5; also h = 0.00707 (9.501365e-4, 2.092898e-3). D = 4, B = 0.02: #291's p*ₕ at h = 0.005, 5.6939539e-4 (0.01: 5.8719937e-4). Each number is checked against its file by the script |
| speed | v(t) = slope of a linear fit of Y(t, 0) over ±0.5 (#255's estimator, t for τ). Reading of record: #255's fit v = a + c e^{−k(t−6.5)} over t in [6.5, 12], a = ṙ∞, **if** it converges (k in [0.05, 5], se ≤ 25 % of a, a > 0); else the mean speed (Y(12) − Y(6.5))/5.5. Both are always printed |
| exponent | ln(v(0.04)/v(0.02))/ln 2 of the reading of record |
| D = 4 | rate × t = −d ln\|v\|/d ln t by the central difference of ln\|v\| over ±0.5 in t, at t = 10, 12, 15 |
| two h | the linear h = 0.01, 0.005 (their difference is a check, H-D5, H-D4); the nonlinear comparisons at h = 0.00707 and 0.00354 |

### Prediction of acceptance 2 (written before the sourced evolution was run)

The ghost part scales as A* = p*ₕ: 1.6625e-3/5.179e-4 = 3.210, an exponent 1.68 between B = 0.02 and 0.04. The normal part, data and source, scales as B²: ratio 4. If f is the ghost part's fraction of the speed at B = 0.02, the exponent is
**e = log₂(4 − 0.790 f)**: 1.68 for f = 1, 2.0 for f = 0, in [1.68, 2.0] when the two parts have one sign. For the exactly tuned A_lin*(B) ∝ B² it is exactly 2. To reach 2.24 (the bottom of the acceptance band) the parts would need f ≤ −0.92: the normal part larger than the total by a cancellation. So the linear response is predicted at exponent near 2 (declared bar for PRED-D5: 1.9 to 2.1), **not 2.8**, and acceptance 2 is predicted to fail. A miss is then a result; neither the window nor the source is changed to approach 2.8. #272's T6 (ṙ∞/E_net varies by a factor 5) says the same: a linear response has none of the |B|³ of #255's fit.

### Planted truth (same code path, written before the record)

| id | case | known answer | pass rule |
|---|---|---|---|
| PL-kick | #272's Gaussian kick (c = 3, w = 0.5), D = 5, through this driver | `ellis_spectrum_output.txt`: Y(t, 0) = 0.4088, 0.4687, 0.5258, 0.6077 at t = 8, 10, 12, 15 | relative 5e-4 |
| PL-ray-A, PL-ray-B | the linearised ray ODE against `dn.ellis_rays`' constraint solution (A = 1e-5; B = 0.01), D = 5 | the nonlinear data minus the background, with the gauge-invariant term | 2e-3 of max \|Y\|, s in [2, 60] |
| PL-static | the source of the static odd field χ = arctan l at D = 4 (χ′ = 1/r₀²) | S = −arctan l / (2 l √(1 + l²)) | 1e-3 and order in [1.7, 2.3] (h = 0.02, 0.01) |
| PL-match | the cached slice data against the half ray data, t ≤ 8 | the ray values | 2e-5 of the scale |
| PL-energy | a compact χ pulse, even and odd, t = 12 | energy ∫ r^n (χ_t² + χ_l²) conserved | 1e-3 |
| PL-tuned | the T2 series against a literal unprojected evolution of A_lin* y_A + y_N, t in [1, 8] | equal | 2e-3 |
| TUNE-D5, TUNE-D4 | A_lin*/B² of the linear problem against #255's p*ₕ/B² (Richardson in h, B² → 0 from B = 0.04, 0.1) and #291's (Richardson in h, B = 0.02) | the nonlinear tuned amplitude at small B | 2 % |
| NL-A | **small amplitude against `dn.py`**, ghost only, D = 5, A = ±2e-4, h = 0.00707107 and 0.00353553: the odd part of r_th(t) − 1 over 2A (`throat_locus.sweep`'s locus, no tuning) against the linear unprojected y_A, t in [4.0, 5.5] | equal to O(A²) (the odd part removes A²) | Richardson of the two h within 1 %, the finest h within 5 % and no worse than the coarse |
| NL-N | the same for the normal pulse alone, B = 0.02 and 0.04 extrapolated to B² → 0 from [r_th(B) − r_th(0)]/B² | y_N, the source and the second-order data | 5 % (Richardson), 10 % (finest) |

Cost of NL-A and NL-N, posted before they run: 5 `dn` runs per h and per check on one core, 3 to 10 s each at the t ≤ 9 triangle (measured in development); the first window in development was t in [4.5, 7] and failed (the unstable mode amplifies the h² error by e^{1.73 t}), so the window was set to [4.0, 5.5] and B to 0.02, 0.04 before the record.

### Acceptance criteria and controls

| id | rule | what must happen |
|---|---|---|
| ACC1-D5 | linear speed at B = 0.02 (reading of record) within 30 % of 2.1e-4 | can fail |
| ACC2-D5 | exponent between B = 0.02 and 0.04 within 20 % of 2.8 (2.24 to 3.36) | predicted to fail (above) |
| ACC4-D4 | D = 4, B = 0.02: rate × t within 0.1 of 2.13, 2.19, 2.29 at t = 10, 12, 15 | can fail |
| CTL-flip-source | S → −S (data unchanged): D = 5 must fail ACC1 and ACC2; D = 4 must fail ACC4 | the issue's control |
| flip relative | ghost part against normal part, reported (`--mutate=flip_relative` changes the sum of record) | reported |
| PRED-D5, H-D5, H-D4 | exponent in [1.9, 2.1]; the two linear h within 5 % (speed) and 0.05 (rate × t) | |

**Mutations** (`--mutate=NAME`), each effect computed in the development pass (`logs/devmut/`) and declared here before the runs of record:

| mutation | what it breaks | checks that fire in development |
|---|---|---|
| `coef_n` | (n−1) → n in the source | SYM-src_E1tl/E1tt/E1ll at n = 2 and 3 (6); PL-static, PL-match |
| `grad_sign` | sign of the (r₀′/φ₀′) A g term in the ray data | PL-ray-A, PL-match |
| `no_projection` | the growing mode kept | PL-kick |
| `no_match` | the ingoing WKB wave without the iteration | PL-match, PL-tuned |
| `t2_sign` | the sign of the late-time subtraction | PL-tuned |
| `flip_source` | S → −S in the sum of record and in NL-N | record: ACC1-D5, ACC2-D5, ACC4-D4; nonlin: NL-N |
| `flip_relative` | the normal part's sign against the ghost part's | record: ACC1-D5, ACC2-D5 |

The unmutated development record failed ACC2-D5 and ACC4-D4 and passed the rest; those two are results, not repaired.

## Answer

**The linear response to #255's pulses has a speed of 1.79e-4 at D = 5, B = 0.02 (ratio 0.85 to 2.1e-4: acceptance 1 met), and its B exponent is 2.02, not 2.8 (acceptance 2 not met, as the design predicted).
At D = 4 the response reproduces #291's rate × t to 0.03, 0.08 and 0.12 at t = 10, 12 and 15 (acceptance met at two of three times; not met as worded, by 0.02 at t = 15).
The flipped source fails every criterion it must fail.** The speed is the normal pulse's second-order effect: the ghost part is −7 % of the total at B = 0.02 after the unstable mode is removed (*numerical evidence*, *checked symbolically* for the source).

| acceptance (issue #289) | verdict | numbers |
|---|---|---|
| linear speed over t in [6.5, 12] within 30 % of 2.1e-4 (D = 5, B = 0.02) | **met** | #255's fit (k = 0.483 ± 0.02; se 8.1e-6): 1.790e-4, ratio 0.852; the mean speed over the window is 1.24e-4 (ratio 0.59); two linear h: 1.764e-4, 1.783e-4 (1.1 %); p*ₕ of h = 0.00707 instead: 1.664e-4; tuned by late-time subtraction (T2): 1.676e-4; exactly tuned A_lin*: 1.718e-4 |
| B scaling between 0.02 and 0.04 within 20 % of 2.8 | **not met** | exponent 2.024 (speeds 1.790e-4, 7.278e-4); the prediction was e = log₂(4 − 0.790 f) = 2.020 for the ghost fraction f = −0.070; for the exactly tuned member it is 2.000 |
| the source's sign flipped fails both | **met** | S → −S: speed −2.18e-4 (ratio −1.04), exponent 1.98; flipping the normal part's sign against the ghost part's (reported): −1.49e-4, 1.98 |
| D = 4, B = 0.02: rate × t within 0.1 of 2.13, 2.19, 2.29 at t = 10, 12, 15 | **not met at t = 15** | 2.103, 2.111, 2.170 (differences 0.027, 0.079, 0.120); the two linear h differ by 0.003; the Gaussian kick of #272 has 2.45, 2.59, 2.74; S → −S gives 3.59, 3.82, 4.63 (fails, as it must) |

What the numbers say:
- **The linear theory holds at B = 0.02 and not at B = 0.04.** The linear speed over #255's speed is 0.85 at B = 0.02 and 0.51 at B = 0.04 (7.28e-4 against 1.43e-3, #255's h = 0.00354 value). The nonlinear speed grows as B^2.8 where the linear response grows as B². The terms the linear theory drops (A B², B⁴) are what make #255's exponent 2.8.
- **The tuning amplitude is a check of the source.** The linear tuning A_lin* (the amplitude with no growing mode, Λ∞ = 0) is 0.9299 B² at D = 5 and 1.4054 B² at D = 4. #255's p*ₕ/B², Richardson in h and extrapolated to B² → 0 from B = 0.04, 0.1, is 0.9269 (0.3 % away); #291's at D = 4, B = 0.02, is 1.4087 (0.2 %). The relative weight and sign of the ghost data and the normal source, which nothing else in the problem fixes, are thereby tested against the nonlinear solver (TUNE-D5, TUNE-D4).
- **The parts.** At B = 0.02, D = 5: ghost −1.27e-5, normal +1.37e-4 (mean speed over [6.5, 12]; the fit gives 1.94e-4 for the normal part, 1.79e-4 for the sum). The normal part is −3.4e-5 from its second-order ray data alone and +1.7e-4 from the source. The ghost part scales as p*ₕ and the normal part as B² exactly (2.000).
- **The transient.** The fit's k is 0.483 for both B (#255: 0.497 at B = 0.04, 0.481 at B = 0.1, 0.651 at B = 0.02). It comes from the source's tail, not a pole of the resolvent (#272); it is the same for B = 0.02 and 0.04 by linearity.

## What was run

| stage | command (from `notes/wormhole_evolution`) | result |
|---|---|---|
| sym | `python3 pulse_response.py sym` | 12 of 12 |
| match | `python3 pulse_response.py match --D=5\|4 --h=0.01\|0.005 --cache=<raw>/cache` (h = 0.005 from h = 0.01's corrections) | residual of the ray 3e-7 to 9e-7 of the scale in 6 to 16 iterations; 54 to 333 s each |
| planted | `python3 pulse_response.py planted` | 7 of 7 |
| nonlin | `python3 pulse_response.py nonlin` | 2 of 2 |
| record | `python3 pulse_response.py record` | exit 1: 8 of 10 pass, ACC2-D5 and ACC4-D4 fail (results) |

## The comparison with the nonlinear solver (the source is tested)

| check | at t = 4.0, 4.5, 5.0, 5.5 | verdict |
|---|---|---|
| NL-A, ghost only, A = ±2e-4: odd part of r_th − 1 over 2A | h = 0.00707: 2.408, 8.820, 24.17, 63.03; h = 0.00354: 2.394, 8.697, 23.34, 57.62; Richardson 2.390, 8.656, 23.06, 55.82; linear 2.390, 8.657, 23.07, 56.01 | Richardson within 0.8 % (bar 1 %), finest 2.9 % (bar 5 %) |
| NL-N, normal only, B = 0.02, 0.04 extrapolated to B² → 0 | h = 0.00707: −1.407, −5.476, −18.22, −52.96; h = 0.00354: −1.402, −5.414, −17.68, −48.95; Richardson −1.400, −5.394, −17.50, −47.62; linear −1.400, −5.395, −17.52, −48.10 | Richardson within 1.2 % (bar 5 %), finest 1.8 % (bar 10 %) |

The window ends at t = 5.5 because the unstable mode multiplies the nonlinear solver's h² error by e^{1.73 t}; the coarse h is 12 % and 10 % off at the end and the finest 2.9 % and 1.8 %, second order.
These two checks are the cost of the change from #255's null data to the slice, and of the dropped terms, at t ≤ 5.5. The throat window of record, t in [6.5, 12], is beyond them: the nonlinear solver cannot be compared there without the tuning (the untuned run has left the linear regime), which is what the tuned amplitude check above stands in for.

## Checks and mutations

31 checks in the unmutated runs of record (sym 12, planted 7, nonlin 2, record 10): 29 pass, 2 fail (ACC2-D5 and ACC4-D4, results).
Each mutation of the design fired exactly its declared set (`logs/record/`, copied in `pulse_response_output.txt`): `coef_n` (SYM-src × 6, PL-static, PL-match), `grad_sign` (PL-ray-A, PL-match), `no_projection` (PL-kick), `no_match` (PL-match, PL-tuned), `t2_sign` (PL-tuned), `flip_source` (ACC1-D5, ACC2-D5, ACC4-D4; NL-N), `flip_relative` (ACC1-D5, ACC2-D5).

## Discrepancies and things to know

1. ACC2-D5 and ACC4-D4 fail; the first was predicted. No bar, window or source was changed after the development pass.
2. The reading of record is #255's fit; the mean speed over the same window is 41 % below 2.1e-4. #255's 2.1e-4 is the fit's asymptote, so the fit is the like-for-like number; the model-free mean speed of #255's nonlinear data at B = 0.02 is not in a committed file (R(8), R(10), R(12) = 0.00172, 0.00206, 0.00245 give 1.8e-4 over t = 8 to 12).
3. The development pass of NL-A and NL-N first used the window [4.5, 7] and B = 0.1, 0.2; both failed (the unstable mode and B⁴ terms). The windows and B were changed to the ones above before the runs of record. That first output was overwritten in `logs/dev_nonlin.log`; the numbers are in the design section.
4. The growing-mode amplitude Λ∞ printed per unit amplitude depends on the normalization and sign of the eigenvector ARPACK returns (9.1e-2 in one development run, 6.4e-2 in another, the sign of the record); A_lin*, the speeds and every series do not.
5. The data outside the wedge carry a tail (0.02 in χ at l = 30 to 60) that is not a physical energy; the energy check uses a compact pulse.
6. The planted case "a multiple of an eigenmode" was replaced by the Gaussian kick (stored output), the static-source assembly and the tuned-series check. The time stepping of a time dependent source is tested only through NL-N (second order in h, 1.2 %) and PL-tuned.
7. The linear evolution is the only implementation of the linear problem; independence comes from `dn.py` (no shared code but `ellis_dense` for the background) in NL-A, NL-N, PL-ray-A, PL-ray-B and TUNE.

## Limits

- First order in A, second in B, and no A B², B⁴, A² terms: at B = 0.04 these are a factor 2 of the speed.
- t ≤ 20 on the slice; the late-time subtraction T2 needs t_k well beyond t (e^{−1.18 (20 − 15)} = 3e-3 at D = 4, t = 15).
- Only the even sector (the throat radius) is evolved; the odd sector has no first-order effect on r_th.
- Window [6.5, 12] for D = 5 and rate × t at t = 10, 12, 15 for D = 4; t = 20, 25 not evaluated (the nonlinear data end at 18.2).
- The two linear h agree to 1.1 % (speed) and 0.003 (rate × t); the nonlinear comparisons use h = 0.00707 and 0.00354.

## Files

`pulse_response.py`, `pulse_response_output.txt`, this note; raw `negative-mass-raw/I289-negative-mass-sprite1` (README, DESIGN.md, `cache/`, `logs/`).

## Coordinator's review (#289)

Read: the saved design (raw `DESIGN.md`, saved 11:23:51 UTC, before the runs of record), the answer, the discrepancies and the
diff. The files are those the task names.

Rerun on the Mac (aarch64, `~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), from scratch, into raw
`I289-negative-mass-sprite1/mac_review` (`run_review.sh` there): `match` at D = 5 and 4, h = 0.01 then 0.005 from h = 0.01's
corrections, then `record` and `record --mutate=flip_source` (12 min 39 s wall).

- `record`: 8 of 10, exit 1, failing ACC2-D5 and ACC4-D4 as on the sprite. Every check line is equal character for character
  except TUNE-D4: A_lin*/B² = 1.40522 against the sprite's 1.40540 (1.3e-4 relative, bar 2 %).
- `flip_source` fails ACC1-D5, ACC2-D5 and ACC4-D4, the declared set.

Remarks.
- ACC1 is met with #255's own estimator, the fit on [6.5, 12] whose asymptote 2.1e-4 is. The mean speed over the same window
  (1.24e-4) misses the 30 % band. The like-for-like reading is the fit, as declared; both are printed.
- ACC2's miss (exponent 2.02 against 2.8) was predicted in the design from the two parts' amplitudes, before the sourced runs.
  The linear response is 85 % of #255's speed at B = 0.02 and 51 % at 0.04, so what carries 2.8 lies beyond first order in A and
  second order in B.
- The nonlinear comparison's window and B were changed after a failing development pass, and that output was overwritten
  (discrepancy 3). The reason (B⁴ terms at B = 0.1, 0.2) fits what a small-amplitude check needs. It is a control fitted after a
  look, and is read as such.
- How the growing mode is removed (T1, T2, the exactly tuned A_lin*) moves the speed by up to 6 %. That is inside ACC1's band,
  but it is an error of the method and not of the data.

Status: *numerical evidence*. Acceptance 1 met, acceptance 2 not met (as predicted), the sign control met, the D = 4 case not
met at t = 15 (0.12 against 0.1).
