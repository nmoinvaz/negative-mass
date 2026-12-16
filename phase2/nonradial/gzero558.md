# Stars at g = 0 and in the upper zero's dip (#558): proposed text, not applied

Numbers come from `runs/` in negative-mass-raw `I558-rpi5` (scripts `gzero558*.py` of this directory; summary by
`gzero558_summary.py`). Status of every statement: numerical evidence.

## Proposed text

At alpha_0 = 1.18088, the interpolated zero of g on the c03 family, the S code (#554) resolves a growing mode with
Re s = +2.1731e-16 (ten numerical variants agree to 3.8e-20) and g = +2.43e-08. #6's D with #551's rules does not classify
it: Re s is below D's noise floor, so rules R2 and R4 fail and the star is undetermined for D. On the upper family the
star at alpha_0 = 1.0771, 3e-4 above the interpolated zero of g (1.07682), is the minimum of Re s over six stars, +7.97e-11,
with g = +1.51e-05. Two gap stars, 1.0781 and 1.0719, grow on both codes (Re s +1.7324e-09 and +3.5033e-08). No star decays,
no sign change occurs, and neither family has a bracket. The delay sign is -1 and valid at all four stars. At the three upper
stars the golden-rule rate 4 L_out / (2 |E|) from #557's code equals the measured Re s to four digits (E < 0).

| alpha_0 | D class | Re s (S) | g | eta / g^2 | E | L_out |
|---|---|---|---|---|---|---|
| 1.0719 | growing | +3.5033e-08 | -3.3227e-04 | -0.317 | -6.2343e-04 | +1.0920e-11 |
| 1.0771 | growing | +7.9701e-11 | +1.5076e-05 | -0.351 | -7.7773e-04 | +3.0993e-14 |
| 1.0781 | growing | +1.7324e-09 | +6.7585e-05 | -0.379 | -8.0649e-04 | +6.9860e-13 |
| 1.18088 | undetermined | +2.1731e-16 | +2.4322e-08 | -0.367 | -5.7909e-03 | +2.6422e-16 |

## What the text does not say

- The energy side at 1.18088 is not validated: #557's check R0 is 1.0156e-06 against its bar 1e-06. With that star
  4 L_out / (2 |E|) is 420 times the measured Re s, so the claim that the leading-order rate vanishes at g = 0 is not
  supported by the energy code here, and not refuted.
- eta / g^2 agrees with the registered value (-0.3666 at G0) to 0.2 %, but g and eta are both outputs of #554's S code, so the
  agreement is not independent of it.
- 1.0771 is not at g = 0; 7.97e-11 is an upper bound for the minimum of Re s on the upper family.
- The kappa check: the declared K failed (3 of 5 rows pass unmutated), K2 fires the Robin-sign mutation on 2 of 5 rows,
  and K3 (a contrast bar of 100 chosen after the K2 data) separates the mutated from the unmutated deviation on all 5 rows
  at r_far = 28 (contrast 135 to 3.7e04).
- Missed mutations and failed plants are listed in the raw README, "Results".
