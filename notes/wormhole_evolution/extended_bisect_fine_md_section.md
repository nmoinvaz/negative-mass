## The floor at the finest h (#329; proposed section for this note, not applied)

Driver: [extended_bisect_fine.py](extended_bisect_fine.py) (branch `wip/i329-floor-fine`), importing `extended_bisect.py` unchanged. Output of record:
[extended_bisect_fine_output.txt](extended_bisect_fine_output.txt). Raw output and the criteria written before the runs: negative-mass-raw `I329-rpi5`
(README, `runs/`, `analysis/`, `scripts/`, `floor_vs_h.svg`). Every number is *numerical evidence*, family S, one machine (rpi5-ubuntu, aarch64).

The finest h is 0.0017677669529663686 at D = 5 and 0.00125 at D = 6; #227's coarsest h is 0.00707 and 0.005. Each D has one binary128 bisection (variant F, float64
`dn.ellis_dense` data cast up, to hi − lo ≤ 1e-16, no stop), K = 8 float64 bisections from the brackets of `bracket_k(k)` (to hi − lo ≤ 1e-16, X = 20 and 16), and
8 binary128 stall pairs at p_c ∓ δ_k with the float64 noise of #227.

| rms of p*ₕ(float64) − p*ₕ(binary128), K = 8 | D = 5, h = 0.00177 | D = 5, h = 0.00707 | D = 6, h = 0.00125 | D = 6, h = 0.005 |
|---|---|---|---|---|
| measured (float64 bisections) | 6.14e-13 | 2.07e-13 | 1.08e-12 | 9.72e-13 |
| seed-predicted (binary128 stall pairs) | 9.73e-13 | 1.70e-13 | 1.73e-12 | 7.46e-13 |
| planted 2⁻⁵² noise per node | 8.53e-13 | 1.70e-13 | 5.89e-12 | 1.33e-12 |
| measured mean | −6.05e-13 | −2.02e-13 | +1.03e-12 | −9.69e-13 |

Exponent a = ln(rms_fine / rms_coarse) / ln(h_coarse / h_fine) (± the bootstrap sd over the eight brackets, a spread over bracket choices, not a bound):

| | measured | seed-predicted | planted noise |
|---|---|---|---|
| D = 5 | 0.79 ± 0.08 | 1.26 | 1.16 |
| D = 6 | 0.08 ± 0.09 | 0.61 | 1.07 |

What the data say.
- The seed prediction holds at the fine h within a factor 3 (1.58 at D = 5, 1.60 at D = 6; #227's coarse ratios were 0.82 and 0.77), with the measured mean's sign (S2, S3).
- The planted 2⁻⁵² noise reproduces the measured offset at the coarse h (1.39, 0.82 at D = 5; 1.37 at D = 6) and at the fine h at D = 5, and overshoots it by 5.45 at D = 6, h = 0.00125 (N1-D6 fails).
- The exponents of the seed-predicted and planted-noise offsets differ from the measured one by more than the bar 0.25 at both D (H2, H3 fail at D = 5 and 6).
- At every bracket the offset has one sign (D = 5 negative, D = 6 positive; `analysis/per_bracket.txt`): the mean is nearly the rms (D = 5 mean/rms 0.98, D = 6 0.95). At D = 6 the sign differs between the two h.
  At D = 6 the eight offsets are 0.75e-12 to 0.93e-12 for six brackets and 1.60e-12 for two (k = 3, 5).
- Hypothesis, not tested: float64 roundoff on the nodes is not independent across nodes at 2⁻⁵², so the offset at one h is a bias that varies irregularly with h, not a random walk in the number of nodes.
  A test is a second set of float64 bisections at a third h per D, to see whether the offset follows a smooth curve in h.

Against the cross-machine offsets (#451/#493, family G, D = 6, B = 0.04, h = 0.00125, up to 1.3e-11; 1e-12 to 2.5e-12 at other (B, h)): 1.3e-11 / 1.08e-12 = 12.0, and 8.5 times the
√2 × rms = 1.53e-12 expected of the difference of two independent machines (X1 fails). The one-machine floor does not account for 1.3e-11. The 1e-12 to 2.5e-12 offsets at other (B, h)
are of the size of the one-machine rms and of √2 rms; that is reported and not checked. Family G is not family S, so the comparison is of sizes, and a same-machine run of family G is what
would separate a G effect from a machine effect.

Discrepancies in `extended_bisect.py` met: its docstring names PL1 to PL4 and defines PL1 to PL3, and `main()` has no `point` command. `extended_bisect_fine.py` adds `point`, `f64point`, `fbisect`, `fstall`.
