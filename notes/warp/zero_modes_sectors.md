# The box-free s_min of the Alcubierre Witten operator to 40 v_c, per J_z sector (#97)

Issue #97. Script [zero_modes_sectors.py](zero_modes_sectors.py) (the coordinator's), output of record
[zero_modes_sectors_output.txt](zero_modes_sectors_output.txt), raw runs in
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) `I97-win/` at 81d150fc (surface-laptop-4, 12 scans,
`planted` and two mutation scans, 67 min on four lanes). The criteria were declared in `I97-win/README.md` before the runs.
The review's independent check is `I97-mac-review/`. Follows [zero_modes.md](zero_modes.md) (#69), whose review's box-free
check (`check69.py`, #69's closing comment) gave the assembly this reuses. Run from `notes/warp/`:

    python3 zero_modes_sectors.py report --raw=../../../negative-mass-raw/I97-win > zero_modes_sectors_output.txt

## Answer

On the cubic B-spline subspace of check69.py, s_min(v) > 10⁻³ for every real v with |v| ≤ 40 v_c, in each J_z sector
m = ½, 3/2, 5/2, at σR = 2 and 4 (*numerical evidence*, certified on the subspace). Every v, not only the samples, is
covered: from each sample the next is placed where the Lipschitz bound s_min(v′) ≥ s_min(v) − L|v′ − v| keeps s_min above
10⁻³, with L = √λ_max(G̃) exact on the subspace (the script's docstring).

The least value is 0.120113, at σR = 2, m = ½, v = −40 v_c, the last sample. In every scan s_min is still falling at
40 v_c. A value on the subspace bounds the continuum s_min from above, so this does not show the continuum operator has no
real zero mode; it shows the discretization that reproduces #69's box-free values has none to 40 v_c. That E is empty for
these data stays a *conjecture*. The decay beyond 10 v_c is #98's.

| σR | m | sign | L | samples | s at 1 v_c | 4 v_c | 10 v_c | 40 v_c |
|---|---|---|---|---|---|---|---|---|
| 2 | ½ | − | 0.2403 | 215 | 0.656817 | 0.347574 | 0.221724 | 0.120113 |
| 2 | ½ | + | 0.2403 | 100 | 0.778377 | 0.592808 | 0.453223 | 0.267109 |
| 2 | 3/2 | − | 0.1107 | 45 | 0.867676 | 0.657884 | 0.489499 | 0.279461 |
| 2 | 3/2 | + | 0.1107 | 34 | 0.907424 | 0.772719 | 0.638893 | 0.406843 |
| 2 | 5/2 | − | 0.0756 | 24 | 0.928874 | 0.794337 | 0.651334 | 0.411135 |
| 2 | 5/2 | + | 0.0756 | 21 | 0.945993 | 0.854503 | 0.744350 | 0.513719 |
| 4 | ½ | − | 0.3425 | 170 | 0.682542 | 0.377281 | 0.252738 | 0.145838 |
| 4 | ½ | + | 0.3425 | 93 | 0.753511 | 0.554227 | 0.446011 | 0.282931 |
| 4 | 3/2 | − | 0.1679 | 43 | 0.869871 | 0.668614 | 0.511422 | 0.306845 |
| 4 | 3/2 | + | 0.1679 | 33 | 0.891520 | 0.747285 | 0.632461 | 0.420866 |
| 4 | 5/2 | − | 0.1192 | 24 | 0.926172 | 0.794634 | 0.660750 | 0.430901 |
| 4 | 5/2 | + | 0.1192 | 21 | 0.932817 | 0.834214 | 0.737793 | 0.522264 |

v_c = 3.744900 (σR = 2) and 2.470971 (σR = 4). The discretization is check69.py's: h = 0.1 (σR = 2) or 0.05 (σR = 4) to
r = 4, then ×1.15 to r = 800, 24 θ intervals; n = 4600 to 7124.

## Checks declared before the runs

| check | result |
|---|---|
| PL, planted τ = 6/(1 + r²) | pass: s_min(±i) = 1.1e-4, real-axis s_min 0.7520, the quadratic certificate finds roots within 4e-4 of ±i and none real in [−3, 3] |
| CERT | pass: all 12 scans reach 40 v_c, every step inside its cone |
| LIP | pass: no measured slope exceeds the claimed L |
| LZ | pass: Lanczos equals the dense solver to 8.8e-13 at 58 samples |
| C69 | pass: the minimum over m and sign at 1, 4, 10 v_c is 0.65682, 0.34757, 0.22172 (σR = 2) and 0.68254, 0.37728, 0.25274 (σR = 4), check69's values to 5e-5 |
| SECT | **fails as declared** at both σR, least margin 0.0000 |
| `mut_half` (τ doubled) | fails C69, as it must: 0.48794, 0.24740, 0.15782 |
| `mut_lip` (L shrunk 20-fold) | fails LIP, as it must: measured slope 0.0916 against the claimed 0.0120 |

**SECT.** The declared check asked the top sector m = 5/2 to exceed the lower sectors' least s_min by 0.05 at every sampled
v. At v = 0 every sector has s_min = 1 exactly, so the check could not pass as written; the declaration should have
excluded small v. The README's rule for a failed SECT stands: sector 7/2 is computed before any statement about all
sectors (#526). Post hoc, not gated (the report's `SECT-POST` lines): over the sampled v ≥ v_c the margin of m = 5/2 is
at least 0.2721 (σR = 2) and 0.2436 (σR = 4), both at v = v_c, and s_min rises with m at every sampled v > 0 in each sign.

## Review (coordinator)

- The report and both mutation reports were rerun on the Mac from `I97-win`; the output of record is that rerun.
- Independent check (`I97-mac-review/ind97.py` at ca292b7b, criteria declared in its README before it ran). It shares
  the assembly (the subspace, C, G̃, the profile) and nothing else: own parse of the stored rows, the certificate
  inequality tested at points between samples, numpy's syevd against the run's ARPACK and syevr, and another machine.

| check | result | mutation, which must fail it |
|---|---|---|
| K1, own parse: every step inside its cone, s > 10⁻³, 0 to 40 v_c | pass, 12 scans | `step` (one step 1 % too long): fails |
| K2, s(v′) ≥ s(v_k) − L(v′ − v_k) at 8 points between samples (σR = 2, m = ½, −v) | pass, least slack 0.0445 | `lip20` (L/20 in the bound): fails at 2 points |
| K3, the Mac's dense s at 40 v_c against the laptop's | −5.1e-13 (σR = 2), −6.9e-14 (σR = 4) | `offset` (+1e-8): fails |

## Sectors 7/2 and 9/2, and m = ½ to 100 v_c (#526)

Raw `I526-win` at 1ad6149d (12 scans, all rc 0, none at the 14 h cap); output of record
[zero_modes_sectors_526_output.txt](zero_modes_sectors_526_output.txt) (`report526 --raw=<raw root>`); criteria declared in
`I526-win/README.md`. The coordinator's θ and h ladder at 10 and 40 v_c is `I526-mac-review` (criteria declared first).

| check | result |
|---|---|
| CERT | **fails as coded**: my report requires 16 scans and the kit has 12. All 12 reach their end and every step lies inside its cone; the count in the declaration was mine, and the check stays as declared |
| LIP, LZ | pass (161 dense samples, 2.3e-11) |
| ORDER | pass: s_min rises strictly with m = ½ to 9/2 at every sampled v in [v_c, 40 v_c], each σR and sign; `swap_m` fails it |
| MARG | pass: m = 7/2 and 9/2 exceed m = ½ by at least 0.2987, 0.1863, 0.2693, 0.2004 (σR 2 −, 2 +, 4 −, 4 +) |
| X40 | pass: the 100 v_c scans equal #97 at 40 v_c within 1e-9 |
| RES | **fails**: r_out 1600 moves s by at most 4.3e-4, but 32 θ intervals move it by −8.8e-5 at 10 v_c, −6.4 % at 40, −2.3 % at 70, −30 % at 100; `res_off` also fails it |

The θ ladder on the Mac (σR = 2, m = ½, −v; cross-checked against the laptop to 2e-12, `offset` fires):

| v/v_c | 24 | 32 | 48 | step 24→32 | step 32→48 | h 0.05 at 32 |
|---|---|---|---|---|---|---|
| 10 | 0.221724 | 0.221705 | 0.221702 | 2.0e-5 | 2.8e-6 | −2.6e-7 |
| 40 | 0.120113 | 0.112414 | 0.111029 | 7.7e-3 | 1.4e-3 | −2.6e-6 |

So the 24-interval subspace of #97 is accurate to about 1e-4 up to 10 v_c and not beyond: at 40 v_c it sits 8 % above the 48-interval
value, and its minimum at 76 v_c, with s rising to 0.124 at 100 v_c, is a θ artifact (32 intervals keep falling, to 0.0874 at 100 v_c).
A finer subspace can only lower s_min, so the continuum s_min is below these values. #97's certificate (s_min > 10⁻³ on its subspace)
stands as stated; the 1e-3 margin is wide (0.087 at 100 v_c with 32 intervals), but a converged value beyond 10 v_c is #536's. By the
kit's rule, #98's fit waits for #536.

## The θ ladder at 20 to 100 v_c (#536)

Raw `I536-win` at 5ac601d8 (9 steps, rc 0, 30 min); output of record [zero_modes_sectors_536_output.txt](zero_modes_sectors_536_output.txt)
(`report536 --raw=<raw root>`); criteria declared in `I536-win/README.md`. LZ, X (9 points equal #526's within 1e-9), XMUT and ORD48 pass;
the Mac reproduces two points to 9e-12 and 1.4e-13 (`I536-mac-review`). s_min of m = ½, −v by number of θ intervals:

| σR | v/v_c | 24 | 32 | 48 | 64 | reading (declared rule) |
|---|---|---|---|---|---|---|
| 2 | 20 | 0.157817 | 0.157314 | 0.157257 | 0.157254 | converged, last step 3.0e-6 |
| 2 | 40 | 0.120113 | 0.112414 | 0.111029 | 0.110975 | converged, 5.4e-5 |
| 2 | 70 | 0.097660 | 0.095382 | 0.084225 | 0.083563 | converged, 6.6e-4 |
| 2 | 100 | 0.124143 | 0.087381 | 0.073303 | 0.069959 | not converged, 3.3e-3 |
| 4 | 20 | 0.187774 | 0.187175 | 0.187111 | | converged, 6.4e-5 |
| 4 | 40 | 0.145838 | 0.139063 | 0.137168 | | not converged, 1.9e-3 |
| 4 | 70 | 0.126346 | 0.117353 | 0.106729 | | not converged, 1.1e-2 |
| 4 | 100 | 0.200136 | 0.102159 | 0.094506 | | not converged, 7.7e-3 |

At 48 intervals m = 3/2 exceeds m = ½ by 0.164 (40 v_c) and 0.107 (100 v_c), so the least sector stays m = ½ on the finer grid. The
θ intervals needed grow with v: the converged σR = 2 values give s_min √(v/v_c) = 0.703, 0.702, 0.699 at 20, 40, 70 v_c, so #69's slowly
rising s_min √(v/v_c) (0.67 to 0.75) was the coarse grid. The fit is #98's.

## More rungs (#537) and the decay (#98)

#537 (raw `I537-win` at b1e5d5df, 3 steps rc 0, peaks up to 20.4 GiB) adds σR = 2 at 100 v_c with 80 and 96 θ intervals (0.069644,
0.069591) and σR = 4 at 40, 70, 100 v_c with 64 intervals (0.137097, 0.105715, 0.089634). `report536 --also=I537-win`
([zero_modes_sectors_537_output.txt](zero_modes_sectors_537_output.txt)) passes, and the declared reading now calls σR = 2 converged at
20 to 100 v_c and σR = 4 at 20 to 70 v_c (σR = 4 at 100 v_c: last step 4.9e-3, not converged). No cross-machine recheck: these grids need
14 to 20 GB, more than the shared Mac can spare; the code path is #536's, rechecked there.

#98's fit, [zero_modes_decay98.py](zero_modes_decay98.py), output of record [zero_modes_decay98_output.txt](zero_modes_decay98_output.txt).
It uses only the converged speeds at v ≥ 10 v_c, forms s = c t^(−p) (A) and s = c t^(−p) + d (B), every window of three or more
consecutive speeds, weighted by the last θ step. The planted check (s = 0.70 t^(−1/2) with the real spread sizes as errors) failed its
first, fixed bars (v1: p within 0.02, c within 2 %, `zero_modes_decay98_planted_v1_output.txt`), because windows resting on the 1 to 4 %
spreads cannot pin p that well; v2, declared before any real fit, tests each fit against its own 2σ and passes, and the `p06` plant fails
it as it must.

| σR | converged speeds (v/v_c) | s_min √(v/v_c) | p over windows and forms | t* where a fit reaches 10⁻³ |
|---|---|---|---|---|
| 2 | 10, 20, 40, 70, 100 | 0.701, 0.703, 0.702, 0.699, 0.696 | 0.478 to 0.509 (9 fits) | 1.2×10⁴ to 5.4×10⁵ |
| 4 | 20, 40, 70 | 0.837, 0.867, 0.885 | 0.449 (1 fit) | 2.3×10⁶ |

So at σR = 2, s_min ≈ 0.70 (v/v_c)^(−1/2) from 10 to 100 v_c, which is #69's v^(−1/2) once the θ grid is converged; at σR = 4 the decay
over 20 to 70 v_c is slower (p ≈ 0.45). Nothing here shows s_min reaching zero: a pure power law never does, and the speeds at which the
fits would reach 10⁻³ (10⁴ to 10⁶ v_c) are arithmetic far beyond the data, which end at 100 v_c (σR = 2) and 70 v_c (σR = 4). Status:
*numerical evidence*, on the B-spline subspace (upper bounds on the continuum s_min).

## What this does and does not show

- It covers |v| ≤ 40 v_c and the sectors m = ½, 3/2, 5/2 only. Higher sectors are #526's; the claim for all m needs them.
- The certificate holds on the subspace. The continuum s_min is at most the subspace value; #69's grid study and check69's
  agreement bound the discretization error only empirically.
- s_min falls in every scan to the end: s_min √(v/v_c) rises from 0.66 at v_c to 0.70 at 10 v_c and 0.76 at 40 v_c
  (σR = 2, m = ½, −v). The fit and any extrapolation are #98's.
