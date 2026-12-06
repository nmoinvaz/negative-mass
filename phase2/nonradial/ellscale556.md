# #556: how the growth rate falls with ℓ

Proposed text for the notes. Nothing here has been applied to another file. Raw output, the method, every bar and every
amendment (A1 to A4) are in [negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I556-rpi5/README.md`;
the numbers below come from `ellscale556_output.txt` (`ellscale556_output.sh` regenerates it from the run files). Status
words follow AGENTS.md.

## Method in one paragraph

Under #553's hypothesis H the growth rate Re s is proportional to g², and a radiating ℓ-pole source of size R at
frequency σ couples as (σR)^(ℓ+1), so Re s should fall by about (σR)² per step in ℓ (law F1: ln Re s = c + (2ℓ + 2) ln
σR; F2 adds −2 ln (2ℓ + 1)!!; FR leaves R free; FS is a straight line in ℓ). The rate of each mode is |η| of #554's
real-axis estimator at the 1e-9 member of its width ladder, after the planted checks of the estimator at ℓ = 4 and 5 and
the checks of its output (R1, RV). Modes of neighboring ℓ are chained into series by nearest σ within 0.10 (five
series). The F1, FR and FS predictions for ℓ = 4 and 5 were fixed from the ℓ = 2, 3 members and posted on the issue
(comment 7447256130, sha256 of `runs/PRED.json` stored in `PRED.sha`) before any ℓ = 4 or 5 analysis. #6's determinant D
with #551's route 3 was run on the two ℓ = 4 modes at 1.30 with the largest η. The two codes share the two star
snapshots and the helper modules `ell2cand560_lib` and `ellscale556_lib`, and nothing else; the fit reads their json
(README, Codes and what they share).

## Result

*Numerical evidence.* The rate does not fall with ℓ. The step ratio Re s(ℓ + 1)/Re s(ℓ) is 0.19 to 6.1 at 12 of 13
steps, 108 at one (series C4, where the ℓ = 2 member has Re s 2.2e-11); the law expects (σR)² = 1.6 to 313.

| series | modes ℓ = 2 to 5 | Re s at ℓ = 2, 3, 4, 5 | F1 max | F2 max | FR max | R_eff | FS slope |
|---|---|---|---|---|---|---|---|
| 1.30-C1 | 130l2n1 … 130l5n1 | 9.9e-5, 4.2e-5, 2.2e-5, 1.3e-5 | 8.54 | 2.20 | 0.06 | 1.84 | −0.67 |
| 1.30-C2 | 130l2n2 … 130l5n2 | 6.9e-7, 1.4e-6, 1.8e-6, 2.0e-6 | 8.32 | 1.55 | 0.38 | 2.18 | +0.35 |
| 1.30-C3 | 130l2n3 … 130l5n3 | 2.2e-8, 3.1e-8, 2.1e-8, 5.7e-9 | 10.43 | 3.66 | 0.61 | 1.18 | −0.44 |
| 1.30-C4 | 130l2n4 … 130l4n4 | 2.2e-11, 2.4e-9, 1.5e-8 | 3.62 | 1.50 | 1.06 | 6.72 | +3.25 |
| 1.10-C1 | 110l2n2 … 110l4n1 | 3.2e-7, 2.7e-7, 5.2e-8 | 6.34 | 2.11 | 0.64 | 0.73 | −0.91 |

Columns F1 to FR are max |ln residual| over the series (bar ln 3 = 1.10); the pooled fit with one constant per star over
ℓ = 2, 3 misses by e^22.1 (F1) and e^20.1 (F2) at 1.30 and e^15.8, e^14.8 at 1.10 (bar ln 10 = 2.30). The registered ℓ =
4, 5 predictions land within a factor 3 at 0 of 8 modes (F1), 1 (F2), 4 (FR) and 5 (FS). All nine #555 modes at ℓ = 4
and 5 are found, growing, none below the 1e-11 floor.

| mode | σ_T | Re s | F1 predicted | FR predicted | FS predicted |
|---|---|---|---|---|---|
| 130l4n1 | 0.0622308 | 2.1911e-5 | 1.0e-1 | 1.9e-5 | 1.8e-5 |
| 130l4n2 | 0.3010179 | 1.8107e-6 | 4.1e-3 | 4.1e-6 | 2.7e-6 |
| 130l4n3 | 0.4344454 | 2.1399e-8 | 2.2e-4 | 6.1e-8 | 4.3e-8 |
| 130l4n4 | 0.5619226 | 1.4793e-8 | 3.4e-6 | 3.5e-7 | 2.6e-7 |
| 130l5n1 | 0.0861876 | 1.3196e-5 | 1.9e+1 | 1.2e-5 | 7.4e-6 |
| 130l5n2 | 0.3426170 | 2.0164e-6 | 1.7e+0 | 1.7e-5 | 5.3e-6 |
| 130l5n3 | 0.4800598 | 5.6855e-9 | 1.3e-1 | 1.6e-7 | 6.1e-8 |
| 110l4n1 | 0.5072332 | 5.1713e-8 | 6.9e-4 | 3.5e-7 | 2.3e-7 |
| 110l5n1 | 0.1998379 | 2.1692e-5 | none | none | none |

The F1 prediction at 130l5n1 exceeds 1, outside any weak-coupling model. 110l5n1 has no ℓ = 2, 3 partner within 0.10 and
no prediction.

*Precision.* float64 resolves every 1.30 ℓ = 4 mode: |η| ≥ 1.48e-8 with a variant range (RV) at most 5.45e-12. #6's D at
rtol 1e-12 finds the two largest roots, Re s 2.19112e-5 and 1.81066e-6, equal to the real-axis η within 3.9e-6 and
2.6e-6 relative, with floors 6.1e-11 and 1.0e-10. ℓ = 4 does not need binary128 from the start (PV1 to PV3,
`ellscale556_output.txt`).

## What did not hold

- *The law F1 and its factor of two per step.* The premise (σR < 1) holds for 2 of 21 modes (110l2n1, 130l2n1); for the
  others σR is 1.2 to 17.7 with R the stellar edge, where (σR)^(ℓ+1) has no reason to apply. Rates are set by something
  else, plausibly the exterior leakage rather than a multipole coupling at the edge. That is not tested here.
- *FR fits each series (two free parameters on three or four points) but not with one size*: R_eff is 0.73 to 6.72
  against r_edge 31.5 and 14.9.
- *Checks that failed* (bars unchanged): RP as declared (18 of 864 barred ladder cases, all at width 1e-13, `neighbor`,
  guess 1e-6; RP-L passes, A3), RC (130l2n1 fails R1 on the σ = 0 window; its known value is used, A1), and D1
  `p3_registered` at both modes (exit 0, the roots are found without route 3).
- *Mutation that did not fire:* `p3_registered` at the two D1 roots. The planted DP2 `p3_registered` fires.
- *Not run:* D at the two weakest ℓ = 4 modes at 1.30 (Re s 2.1e-8, 1.5e-8) and at the ℓ = 5 and 1.10 modes.

## Proposed text

> At α₀ = 1.30 and 1.10 the growth rates of the trapped modes do not fall with ℓ. For ℓ = 4 and 5 all nine modes
> registered in #555 are found growing, with rates 2.2e-5 to 5.7e-9, and the step ratio Re s(ℓ + 1)/Re s(ℓ) is between
> 0.19 and 6.1 at 12 of 13 steps in the five series (one step is 108). The law ln Re s = c + (2ℓ + 2) ln σR with σR at
> the stellar edge, registered before the search, is within a factor 3 at none of the eight registered modes (numerical
> evidence); a line in ℓ per series is within a factor 3 at five. The ℓ = 4 modes are resolved in float64 (|η| ≥
> 1.48e-8, variant range ≤ 5.45e-12), and #6's determinant gives the same roots for the two largest, so ℓ = 4 does not
> need extended precision.

