# [ST17]'s own pulse through #246's chain at D = 5, 6 (#299)

Script `settled_mass_st17.py` (coordinator), output of record `settled_mass_st17_output.txt`; runs on surface-laptop-4, raw
`I299-win` (a3cb5f21), criteria declared there before the runs.

**[ST17]'s horizon coordinate is not reproduced in any of the three coordinate conventions tried. With the pulse's field scale fitted
to their injected energies, x⁻_H misses by 4.6 % to 29 %, and no convention is within 5 % for all four cases. The chain's energies are
converged in h to 1e-3; the horizon forms at E/E_throat = 0.99 to 1.00, which is [ST17]'s E_f, and settles at 0.23 to 0.33 of it.**

## Method

- [ST17] Table I: the static Ellis wormhole (a₀ = 1) plus a pulse in the normal field's momentum on Σ₊,
  δπ₊ = c₁ exp(−c₂(x⁺ − c₃)²), c₂ = 16, c₃ = 0.7, c₁ = 0.25 and 0.5, at n = 3, 4 (D = 5, 6).
- This code's '+' ray carries dψ/dx = k sx c₁ exp(−c₂(sx x − c₃)²)/r, with x⁺_ST = sx x and ψ = k ψ_ST. The ghost keeps dn's static
  profile, and r is integrated with both fields.
- sx ∈ {1, 1/√2, √2}. No discrete (sx, k) reproduces the four ΔE within 5 % (the best is 34 % off), because [ST17]'s ΔE grows faster
  with D than this code's for one k. So k is fitted per sx and n to their two ΔE (least squares in k²):

  | sx | k (n = 3) | k (n = 4) |
  |---|---|---|
  | 1 | 1.521 | 1.843 |
  | 1/√2 | 1.666 | 1.899 |
  | √2 | 1.384 | 1.735 |

- #246's chain (K = 28) with level 1 W1 = 0.8 wide; [ST17]'s horizons near x⁻ = 1 to 2 do not fit #246's 2.4.
- Control: #246's planted Tangherlini (PT1) through the chain at W1 = 0.8 passes 4 of 4 on the laptop and on the Mac.

## Results (finest h = 0.0025; h = 0.01, 0.005 agree to 1e-3)

| sx | n | c₁ | x⁻_H here × sx | [ST17] | relative | E_form | E settled | E_throat |
|---|---|---|---|---|---|---|---|---|
| 1 | 3 | 0.25 | 2.057 | 2.26 | −9.0 % | 6.247 | 1.896 | 6.283 |
| 1 | 3 | 0.5 | 1.469 | 1.66 | −11.5 % | 6.267 | 2.089 | 6.283 |
| 1 | 4 | 0.25 | 1.625 | 1.92 | −15.3 % | 9.804 | 2.318 | 9.870 |
| 1 | 4 | 0.5 | 1.168 | 1.46 | −20.0 % | 9.832 | 2.867 | 9.870 |
| 1/√2 | 3 | 0.25 | 1.658 | 2.26 | −26.7 % | 6.236 | 1.892 | 6.283 |
| 1/√2 | 3 | 0.5 | 1.247 | 1.66 | −24.9 % | 6.260 | 2.069 | 6.283 |
| 1/√2 | 4 | 0.25 | 1.363 | 1.92 | −29.0 % | 9.780 | 2.290 | 9.870 |
| 1/√2 | 4 | 0.5 | 1.045 | 1.46 | −28.4 % | 9.815 | 2.748 | 9.870 |
| √2 | 3 | 0.25 | 2.622 | 2.26 | +16.0 % | 6.257 | 1.897 | 6.283 |
| √2 | 3 | 0.5 | 1.779 | 1.66 | +7.2 % | 6.271 | 2.101 | 6.283 |
| √2 | 4 | 0.25 | 2.008 | 1.92 | +4.6 % | 9.823 | 2.332 | 9.870 |
| √2 | 4 | 0.5 | 1.350 | 1.46 | −7.5 % | 9.844 | 2.930 | 9.870 |

E = c_D M. E_form is at the first trapped cell, and E settled is the plateau over the last 1.0 of x⁺. E at x⁺_ST = 5 is within 2.3 %
of the settled value in every row (output file).

- **The issue's test fails.** The four misses spread over 11 points at sx = 1 and 24 points at √2, more than a ±5 % window holds. At
  1/√2 they spread over only 4 points (−24.9 % to −29.0 %): there x⁻_H here is about 0.73 of theirs in all four cases, a nearly common
  factor that an x⁻ scale or origin not tried here could absorb.
- **E at x⁺ = 5 against formation and settled.** [ST17]'s E_f (6.28, 9.87) equals this chain's formation value to 0.1 % to 0.9 %. The
  chain's horizon settles at 0.23 to 0.33 of it, and by x⁺_ST = 5 it has. This agrees with #246's reading (settled_mass_d56.md, "The
  comparison with [ST17]") on [ST17]'s own data.
- The coordinate map and the field normalization between [ST17] and this code are calibrated here, not derived. The x⁻_H test is only
  as good as that calibration, and it is the open part.

## Discrepancy

The planted errors at the finest h differ between the Mac and the laptop by 1 % to 10 % (D = 6 G-like: 8.10e-6 on the Mac, 7.37e-6 on
the laptop). Both are far inside #246's bars. Roundoff at the chain's deepest levels (e^{−f} to 4e8) carries a machine-dependent
part, as #285 found for the member.

## Recommended task

1. *[ST17]'s coordinates from their equations.* What: derive x± and the field normalization from [ST17]'s §II (their (2.1) to
   (2.22), the initial slice and the x⁻ origin) instead of calibrating them, then rerun `settled_mass_st17.py job` with the derived
   (sx, k), with x⁻'s scale and origin derived separately from x⁺'s. Why: x⁻_H misses by 5 % to 29 % under every calibrated
   convention, and at sx = 1/√2 by a nearly common factor 0.73. Accept: x⁻_H within 5 % for all four cases, or the
   derivation's mismatch reported. Depends: #299.
