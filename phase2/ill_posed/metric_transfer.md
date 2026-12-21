# Metric transfer of the exact modes (#108, statement F)

Design, fixed before any run of record (6c75013, 63c8035). The result section (§9) was added after the run. Commands run from this directory.
Units |M| = 1, M = −1, f = 1 + 2/r, x = r − 2 ln(1 + r/2), c = (l+2)(l−1), L = l(l+1) = c + 2, k = c(c+2)/6, ω = k/2,
λ = c/2 (DG06's λ), q_l(r) = 2^k e^{−ωx}.

**What is asked.** RESULTS §7 (F, *argued*) takes the map from Ψ̂ data to metric data to lose at most a power of l. This note
computes that map on the exact modes of dg_proof Theorem 1, the sequence of B2, and compares norms. It does not treat
general data. It does not touch B3, which needs the map on sums over l.

**What the transfer of B1 and B2 needs** (this is the claim tested, nothing wider). For the sequence u^{(l)} of B2, with data
ε_l ψ_l Y_{l0}, ε_l = 1/cosh(ω_l t₀):

- (T0) the metric h^{(l)} built from u^{(l)} solves the linearised Einstein equations;
- (U) the metric slice data at t = 0 have norm ≤ C(1+l)^p ε_l, so they tend to 0 faster than any power of l;
- (Lo) the metric at t₀ has norm ≥ c(1+l)^{−p}, since ‖u^{(l)}(t₀)‖ = 1.

Then no estimate ‖h(t₀)‖ ≤ C(‖h(0)‖_{s}) holds in any pair of metric Sobolev norms. (T0) and the pair (U), (Lo) are the
checks. A polynomial p is enough for F. An exponential ratio would break it.

## 1. The chain, with the source of every formula

| step | formula | source |
|---|---|---|
| S1 | Ψ̂_l = 2^k e^{−ωx} r⁴Π_l/χ_l, ‖Ψ̂_l‖ = 1 in L²(dx) | `modes.py` (`psihat_unnorm`, `norm_psihat`), dg_proof Thm 1, RESULTS H3 |
| S2 | g = ∂ₓ ln ψ₀, ψ₀ = χ/(cr−6); A = ∂ₓ + g, A* = −∂ₓ + g; Ĥ = A*A, H_Z = AA*; Ψ̂ = A*Ψ_Z | DG 2008 intertwiner; dg_proof L4; `modes.g_and_gr` |
| S3 | Ψ_Z := −AΨ̂/ω². Then A*Ψ_Z = −ĤΨ̂/ω² = Ψ̂, and Ψ_Z = Ψ_DG = r(r+2)^k e^{−kr/2}/(cr−6) | dg_proof L4 (ĤΨ̂ = −ω²Ψ̂); the equality with Ψ_DG is a check (C1) |
| S4 | time dependence e^{sₜ t}, sₜ = ±ω (T″ = ω²T, H_ZΨ_Z = −ω²Ψ_Z). The B2 solution is the cosh combination | RESULTS Thm A, B2 |
| S5 | Regge–Wheeler gauge, e^{st}Y_{lm}: K = F_D ψ + f ψ_r, H1 = s(hψ + rψ_r), H2 = H0 = ∂_r[f(hψ + rψ_r)] − K | DG06 (RW2) = (3), typed in `dg_proof/zerilli_derivation.py` E.6 (l. 436–500); TeX `I146-rpi5/dg06_src/nakedsingularity2.tex` l. 169–190 |
| S5′ | F_D = (λ(λ+1)r² + 3λMr + 6M²)/(r²(λr+3M)), h = (λr² − 3λMr − 3M²)/((r−2M)(λr+3M)) | same |
| S6 | metric: h_tt = f H0 P, h_tr = H1 P, h_rr = H2 P/f, h_AB = r² K P γ_AB, times e^{st}. All four are orthonormal-frame components | DG06; Zerilli 1970 convention as in `zerilli_gauge_rs.md` |
| S7 | inverse (9) = (RW3a): ψ = r(r−2M)/((λ+1)(λr+3M)) (H2 − rK′) + rK/(λ+1) | DG06 (RW3a); E.6b checks (9)∘(3) = id |
| S8 | cross-check of S5 in ζ = (2λr − 3μ)ψ, μ = −2M, the corrected (nv1): K = [(μ+r) r ζ′ + (λr−μ)ζ]/(r²(2λr−3μ)), H1 = s[2r(r+μ)ζ′ + μζ]/(2(r+μ)(2λr−3μ)), H2 = (r+μ)ζ″/(2λr−3μ) − (4λr²+6λμr−3μ²)ζ′/(2r(2λr−3μ)²) − (3μ²−6λμr+4λ²r²)ζ/(2r²(2λr−3μ)²) | `zerilli_gauge_rs.md` R.7 (not the arXiv TeX, which prints H1 2/r too large and the ζ term of H2 with + sign; #146, #149) |

Every function of r in the chain is e^{−ωx} times a rational function of r with rational coefficients (Ψ̂ and Ψ_Z by S1–S3,
and each map is a rational-coefficient differential operator, with ∂_r(e^{−ωx}R) = e^{−ωx}(R′ − ωR/f)). The script
does the chain in exact arithmetic over ℚ(r) (sympy), for each l, with no rounding.

Order of work, said plainly. Before this note was written I ran the chain in a scratch directory for l = 2..12 to see its
shape. It showed the components are closed forms, and that the independent residual below vanishes. Those runs are not
results of record. The pass rules in §5 and §7 are written to hold for any outcome, including an exponential one, and the
planted cases and mutations were fixed from the requirements of the issue, not from the scratch numbers.

## 2. The slice norm

For a mode with u(t) = cosh(ω t) ψ̂ the metric is the cosh combination of the e^{±ωt} solutions: K, H0, H2 ∝ cosh(ωt) and
H1 ∝ sinh(ωt). Write X̃_c(r) for the t = 0 radial profile of K, H0, H2 and H̃1(r) for the profile multiplying sinh(ωt) in H1.

- State s. N_s(t)² = (1+L)^s Σ_{c∈{K,H0,H1,H2}} ‖X_c(t)‖²_μ. The four frame components enter with weight 1 (the angular
  trace of h_AB would give K weight 2, which changes ρ by a constant factor and no exponent).
- Radial measure μ. Primary μ₁ = dx, the measure of Ψ̂'s own norm (RESULTS §1). Sensitivity μ₂ = r²√f dx (proper volume of the t-slice,
  g_rr = 1/f). Sensitivity μ₃ = dx with a radial derivative, ‖X‖² + ‖∂ₓX‖², against ‖Ψ̂‖² + ‖∂ₓΨ̂‖².
- Time derivatives. N^{(1)}_s(t)² = N_s(t)² + (1+L)^{s−1} Σ_c ‖∂_t X_c(t)‖²_μ (the H^s × H^{s−1} pair, a slice carries h and ∂_t h).
  A second variant N^{(1′)} uses index s for the velocities.
- Denominator. ‖Ψ̂(t)‖_s = (1+L)^{s/2} cosh(ωt) in L²(dx). Its velocity partner, (1+L)^{(s−1)/2} ω sinh(ωt), enters with N^{(1)}.

For one l the factor (1+L)^{s/2} multiplies both sides, so ρ does not depend on s. A shift of the Sobolev index between
the two sides, say metric at s − m against Ψ̂ at s, multiplies ρ by (1+L)^{−m/2} and shifts p by −m. I report p at equal index.

Two ratios, because ε_l is smaller than any power:

- upper, ρ_U(l) = N(0)/‖Ψ̂(0)‖, with N^{(1)} (data include the velocity) and with N (state only);
- lower, ρ_L(l, τ) = N(t₀)/‖Ψ̂(t₀)‖ at τ = ω_l t₀ ∈ {1, 3, ∞}. In closed form ρ_L² = Σ_{K,H0,H2}‖X̃‖² + tanh²τ ‖H̃1‖².

## 3. Planted cases (run first, same code path)

- **PL1, the residual routine.** The linearised Ricci tensor δR_μν of g₀ + εh is computed in coordinates (t, r, θ, φ) by
  expanding the Christoffel symbols and Ricci tensor to O(ε), with an explicit angular function P(θ) and the Legendre equation
  P″ = −cot θ P′ − L P. It shares no code with `zerilli_derivation_lib.py`; it shares only the background and the RW ansatz S6.
  θ is eliminated exactly with u = tan(θ/2) (sin θ = 2u/(1+u²), cos θ = (1−u²)/(1+u²)), so each component is a·P + b·P′ with a, b
  rational in u, and the nine radial equations are the u-independent parts (the components 22 and 33 give two each).
  Planted truth: h = L_ξ g₀ for ξ = e^{st}(T(r) P, R(r) P, S(r) ∂_θP, 0) with T, R, S arbitrary functions of r, s and M symbolic gives
  δR = 0 (the background is Ricci flat). Pass: the expanded numerator of every a and b is zero, for the seven components tt, tr, rr, tθ, rθ, θθ, φφ.
  PL1m: h = L_ξ g₀ plus an arbitrary non-gauge term, h_tt += f F(r) P e^{st}; at least one component must not vanish.
- **PL2, the tidal solution and the chain.** The static l = 2 solutions (s = 0, H1 = 0, H0 = H2) that are polynomial in r are
  found by solving the residual equations with a quadratic ansatz, for M ∈ {−1, 1}, normalized by a₂ = 1 (the coefficient of r² in H).
  Expected: one family, (H, K) = a(r(r−2M), r²−2M²), the static tidal field. Then S7 gives ψ from (K, H), S5 gives (K, H1, H2, H0) back. Pass: exact equality, and ψ
  solves the static Zerilli equation −ψ_xx + V_Zψ = 0 (`modes.Vzer`, exact). PL2n: a tidal pair with H0 ≠ H2 must fail the residual.
  PL2v: the typed V_Z equals `modes.Vzer` at l = 2, M = −1 at exact rational points.
- **PL3, the fit.** The fit and the verdict (§7) run on ρ = 2(1+l)^{1.7} (expect p = 1.7 to 10⁻⁹, verdict *polynomial*) and
  on ρ = ½e^{0.9 l} (expect *exponential*) before the real ratios. PL3a is the power-law fit, C8 the verdict on both sequences.

## 4. Checks

| id | what | rule | mutation that must fire it |
|---|---|---|---|
| C1 | Ψ_Z = −AΨ̂/ω² equals r/(cr−6) · e^{−ωx} exactly, l = 2..12 and 16, 20, 24, 32, 40 | exact equality | `vsign` (A = ∂ₓ − g), `omega` |
| C2 | chain output equals the closed forms found by the same chain with c symbolic (Ψ_Z = Ψ_DG from L4): K = −(L/12)q, H0 = H2 = (k/24)(Lr + 6)r/(r+2) q, H̃1 = ωH1o = −H2 (H1o the profile of H1/s from (3)) | exact equality, l = 2..12, and as an identity in c | `zmK` (drop F_Dψ in K), `zmH2` (drop −K in H2), `zmH1` (h → 0) |
| C3 | all nine radial equations of the independent δR vanish on the chain's metric, s = +ω and −ω, l = 2..12, then for all l with c symbolic | exact zero | `zmK`, `zmH2`, `zmH1`, `h1sign` (H1 → −H1), `vsign` |
| C4 | forward maps: S7 on (K, H2) gives Ψ_Z, and A*Ψ_Z gives Ψ̂ | exact equality | `inv9` (drop rK/(λ+1)), `vsign` |
| C5 | S8 equals S5 for K, H1, H2 | exact equality | `nv1h1` (the printed 2/r factor) |
| C6 | finiteness: every R_c is regular on [0, ∞) (no positive pole, denominators checked by root isolation), finite limits at 0, e^{−ωx}-decay at ∞; the integrals converge. The pole at r_s = 6/c cancels | exact | `pole` (6M² → 7M² in the numerator of F_D, so the poles of F_Dψ and fψ_r at r = r_s no longer cancel in K) |
| C7 | norms: with 2^k dropped on both sides, ‖K̃‖² = (L/12)²/(2ω) exactly (∫e^{−2ωx}dx), against quadrature; ‖Ψ̂‖ by `modes.norm_psihat` against an own quadrature | relative 10⁻²⁰ | `jac` (dr in place of dx) |
| C8 | verdict rule on the planted sequences (PL3) | as stated | `vrule` (the exponential rule with the residual comparison reversed) |
| C9 | ρ_L from the time-dependent profiles (K, H0, H2 ∝ cosh ωt, H1 ∝ sinh ωt, Ψ̂ ∝ cosh ωt) equals its closed form at τ = 1, 3; ρ_L at t₀ = 0 equals ρ_U; ρ_L increases with τ | relative 10⁻³⁰ | `nodiv` (lower ratio without the division by cosh) |

Exact checks have no tolerance. Quadrature agreement is relative 10⁻²⁰ at 40 digits.
Independence. C3 uses the δR code (own Christoffel/Ricci expansion, explicit θ); C1 uses `modes.py`'s Fractions and the DG intertwiner;
C2 and C4 reuse the maps S5 and S7, which are also the code under test, so they test the transcription, and C3 tests
that the transcribed maps solve the equations. What C3 shares with the maps: the RW-gauge ansatz S6 and the sign convention of h_tt.
The exponent p is a numerical output, not a check.

## 5. Mutations

`~/Source/negative-mass-venv314/bin/python metric_transfer.py --suite` runs the script unmutated and once per mutation, each as a separate process, and requires the unmutated run
to exit 0 and every mutation to exit 1 with the named check failing. `--mutate=NAME` runs one. Mutations: `vsign`, `omega`, `zmK`, `zmH2`, `zmH1`, `h1sign`,
`inv9`, `nv1h1`, `nv1h2` (H2 with + on the ζ term, as printed), `pole`, `jac`, `fitlog` (ln l in place of ln(1+l), fires PL3a), `vrule` (fires C8), `nodiv`,
and `gauge` (PL1 with the wrong Lie derivative sign), `tidal` (PL2 with K → r² − M²). The suite runs each as `--quick` (rows l = 2..12, no fit on real data).
`--jsonl PATH` writes the rows. The interpreter is `~/Source/negative-mass-venv314/bin/python`.

## 6. Scale

l = 2..12 are the rows of the task. l = 16, 20, 24, 32, 40 are extra rows for the out-of-sample test of the fit. Rows to l = 12 enter the fit.
Time: the chain per l is under a few seconds in sympy, the quadrature at 40 digits seconds per l. One process, `nice -n 10`, `OMP_NUM_THREADS=1`.

## 7. The fit and the verdict (rules fixed now)

ρ(l) = ρ_U^{μ₁, state} is the primary series. The others (N^{(1)}, N^{(1′)}, μ₂, μ₃, ρ_L at each τ, each component) are reported with the same fits.

Fit choices, each a fit of ln ρ = ln C + p ln(1+l):

| id | data | method |
|---|---|---|
| F1 | l = 2..12 | OLS |
| F2 | l = 4..12 | OLS |
| F3 | l = 6..12 | OLS |
| F4 | l = 8..12 | OLS |
| F5 | l = 2, 12 | two-point slope |
| F6 | l = 2..12 | weighted least squares, weight l |
| F7 | l = 2..12 | OLS of ln ρ = ln C + p ln(1+l) + a/(1+l) |

The range of p is the minimum and maximum over F1–F7. It is a spread over fit choices. It is not a confidence interval and not an enclosure.
The out-of-sample test: the extrapolation of F1–F4 and F7 to l = 16, 20, 24, 32, 40 against the computed ρ.

Verdict, in order:

1. *polynomial*: for F1–F4, F7, max over the extra rows of |ln(prediction/ρ)| ≤ ln 1.5;
2. *exponential*: ρ(40)/ρ(12) ≥ 10³ and the OLS of ln ρ against l on l = 12..40 has a smaller residual than OLS against ln(1+l);
3. *undetermined* otherwise. That is reported as such.

A ratio that is bounded and settles (so p fitted on l ≤ 12 is not zero, but the extra rows approach a constant) satisfies rule 1 if the extrapolated
power law stays within the 1.5 band. The local exponent d ln ρ / d ln(1+l) between consecutive rows is printed so the reader can see whether it tends to 0.
The status given is *numerical evidence* for the exponent. The identities of C2, C3 are *checked symbolically*.

## 8. Outputs

`metric_transfer.py` writes `metric_transfer_output.txt` (all checks, the ratio tables, the fits, the verdict) and a jsonl of rows.
Raw copies: `negative-mass-raw/I108-rpi5/`. Run, from `phase2/ill_posed`:
`OMP_NUM_THREADS=1 nice -n 10 ~/Source/negative-mass-venv314/bin/python -u metric_transfer.py --jsonl <raw>/run/rows.jsonl > metric_transfer_output.txt`,
suite: `OMP_NUM_THREADS=1 nice -n 10 ~/Source/negative-mass-venv314/bin/python -u metric_transfer.py --suite > metric_transfer_suite_output.txt`.

## 9. Result (2026-12-21)

**What ran.** `metric_transfer.py` at 661eb92, from this directory with `~/Source/negative-mass-venv314/bin/python`, on rpi5-ubuntu: exit 0, 133 of 133
checks, 108 s. Output: `metric_transfer_output.txt`; the rows are in the raw folder `I108-rpi5/run/rows.jsonl`
(https://github.com/nmoinvaz/negative-mass-raw). Three earlier runs of the same rows (70c51cd, db5e94b and 4206b00, in the raw folder) are
bit-identical to it. The suite (`--suite`, at 4206b00) is in §9.4.

Said plainly, in the order it happened:

- The table of local exponents for every series (the table printed after the fits) was added after the first run, once I saw that the
  velocity series did not settle. It is a post hoc display. The verdict rules of §7 were not changed.
- The first launch of the suite hung in `vsign`: the quadrature of a profile that has a pole on [0, ∞) never converges. C6 fires on that
  row, as required, and the fix (4206b00) skips the norms of a row where C6 has failed, and runs a mutation on l = 2 and 3 only. The clean
  run and the rows are unchanged by it.
- The C of every fit was added to the printout (661eb92) after the suite, because the issue asks for C(1+l)^p and not only p. It is a display in the
  full-run branch, which `--quick` and the mutated runs do not execute, so the suite of 4206b00 stands for the checks. The rows are bit-identical.
- ρ_L is computed with the measure dx only (§9.2).

### 9.1 The chain

| item | result | status |
|---|---|---|
| closed forms, K̃ = −L/12, H̃0 = H̃2 = (k/24)(Lr+6) r/(r+2), H̃1 = −H̃2 (all times q_l) | equal the chain output for l = 2..12, 16, 20, 24, 32, 40 (C2) and as an identity in c (C2s) | *checked symbolically* |
| (T0): the metric of the exact mode solves the linearised Einstein equations | all nine radial equations of the independent δR vanish for s = ±ω, l = 2..12 (C3) and for every l with c symbolic (C3s) | *checked symbolically* |
| Ψ_Z = −AΨ̂/ω² = r/(cr − 6) (e^{−ωx} dropped), (9) and (3) are inverse on the mode, the corrected ζ forms equal (3) | exact (C1, C4, C5) | *checked symbolically* |
| regularity | K, H0, H2, H̃1 and Ψ̂ have no pole on [0, ∞) (C6); Ψ_Z has one simple pole, at r_s = 6/c | *checked symbolically* |

The only infinite norm is ‖Ψ_Z‖: the simple pole at r_s is not square integrable. Every metric norm and ‖Ψ̂‖ is finite, and the ratios are
taken against Ψ̂, as the design says. The gauge component H̃1 and K, H0, H2 are free of the pole, so the pole of Ψ_Z is cancelled in the
map to the metric, as C6 requires.

### 9.2 The ratios

Norms are those of §2 at equal Sobolev index, with 2^k dropped on both sides. p is the exponent of ln ρ = ln C + p ln(1+l) fitted on l = 2..12;
the range is the minimum and maximum over F1–F7. **It is a spread over fit choices, not a confidence interval and not an enclosure.** The last
column is the local exponent d ln ρ / d ln(1+l) between l = 32 and 40.

| series | ρ(2) | ρ(12) | ρ(40) | p over F1–F7 | worst extrapolation (limit 0.405) | ρ(40)/ρ(12) | local exponent | verdict (§7) |
|---|---|---|---|---|---|---|---|---|
| ρ_U1, state, dx (primary) | 1.5895 | 1.8525 | 1.8641 | −0.1013 to +0.1044 | 0.116 | 1.006 | +0.0017 | *polynomial* |
| ρ_U5, dx plus ∂ₓ | 10.080 | 11.201 | 11.202 | −0.1571 to +0.0719 | 0.126 | 1 | +0.0000 | *polynomial* |
| ρ_U4, proper volume r²√f dx | 3.6678 | 0.2283 | 0.0388 | −1.8936 to −1.1654 | 0.403 | 0.170 | −1.52 | *polynomial* (marginal: 0.403 against 0.405) |
| ρ_U2, with velocity at s − 1 | 1.7754 | 201.76 | 7028.1 | 3.2278 to 3.6024 | 0.542 | 34.8 | +3.05 | *undetermined* |
| ρ_U3, with velocity at s | 2.6276 | 2528.0 | 284702 | 3.7940 to 4.6845 | 0.713 | 112.6 | +4.06 | *undetermined* |
| ρ_L(τ = 1) | 1.7780 | 2.0873 | 2.1007 | −0.1078 to +0.1094 | 0.122 | 1.006 | +0.0017 | *polynomial* |
| ρ_L(τ = 3) | 1.9001 | 2.2384 | 2.2531 | −0.1111 to +0.1118 | 0.124 | 1.007 | +0.0018 | *polynomial* |
| ρ_L(τ = ∞) | 1.9029 | 2.2420 | 2.2566 | −0.1111 to +0.1118 | 0.124 | 1.007 | +0.0018 | *polynomial* |

For the primary series the fit ρ_U1 = C(1+l)^p gives C = 1.417 to 2.616 over F1–F7 (F1: C = 1.502 with p = 0.0895; F7, which has the extra term
a/(1+l): C = 2.616 with p = −0.1013). C and p are correlated, so the two ranges are not independent; the table of C for every series is in the output.

Components against ‖Ψ̂‖: |K|/|Ψ̂| falls from 0.5810 (l = 2) to 0.4900 (l = 40); |H2|/|Ψ̂| = |H̃1|/|Ψ̂| rises from 1.0462 to 1.2718.

- **Upper ratio, state (U).** ρ_U1 settles at 1.864. It is bounded on all 16 rows, and its fitted p is zero within ±0.11, which is the spread of
  the fits (the fits of l ≤ 12 see a slowly flattening curve). No exponential loss, and no polynomial loss either.
- **Lower ratio (Lo).** ρ_L(τ) is at least 1.778 for every row and every τ ≥ 1 (it increases with τ, C9). The norm of the metric at t₀ is not
  smaller than that of Ψ̂ at t₀ at any l computed. In the measure dx only: the lower ratio was not computed in r²√f dx, where the upper ratio falls
  like (1+l)^−1.5.
- **Velocity series.** The fixed rule gives *undetermined*, and I report that. The cause is not super-polynomial growth. The exponential rule
  needs ρ(40)/ρ(12) ≥ 10³ and gets 34.8 and 112.6. The cause is the exact factor ω. H1 = s(hψ + rψ_r), so ∂ₜH1(0) = ωH̃1, while K, H0, H2 have
  zero velocity at t = 0 and Ψ̂ itself has none. Hence ρ_U3² = ρ_U1² + ω²‖H̃1‖²/‖Ψ̂‖² and ρ_U2² = ρ_U1² + ω²‖H̃1‖²/((1+L)‖Ψ̂‖²) (the definitions
  of §2), with ω = (l−1)l(l+1)(l+2)/12 exactly and ‖H̃1‖/‖Ψ̂‖ = 1.2627 at l = 12 and 1.2718 at l = 40. So ρ_U3 ≈ 1.27 ω ∝ l⁴ and ρ_U2 ≈ 1.27 ω/√(1+L) ∝ l³.
  The local exponents are 4.06 and 3.05 at l = 32→40 and are still falling to 4 and 3 (the (1+l)-power fit sees them at p ≈ 3.2–4.7 on l ≤ 12, from above).
  The 1.5 band of rule 1 is missed because of that slow fall, by the factors e^{0.542} = 1.7 and e^{0.713} = 2.0.
- **Marginal row.** ρ_U4 passes rule 1 at 0.403 against 0.405. The pass is not robust; I read it by the local exponent, which settles at −1.5. A ratio
  that falls by a power of l is not a loss.

### 9.3 Status

| claim | status |
|---|---|
| (T0): the metric of the exact mode solves the linearised Einstein equations, all l | *checked symbolically* |
| closed forms of K, H0, H2, H1 and the cancellation of the Ψ_Z pole, all l | *checked symbolically* |
| (U) for the state data: ratio bounded, l = 2..40 | *numerical evidence* |
| (U) for the velocity data: ratio ≈ 1.27 ω, a polynomial of degree 4 (3 at index s − 1), l = 2..40 | ω factor exact; the bounded factor 1.27, *numerical evidence* |
| (Lo): ratio bounded below by 1.778, l = 2..40 | *numerical evidence* |
| F for the sequence of B2: the loss in l of the map from Ψ̂ to the metric is polynomial, so B1 and B2 transfer to the metric in these norms | *numerical evidence* for (U), (Lo); *checked symbolically* for (T0) |
| F for general data at fixed r (the same operators acting on other data) and B3 (sums over l) | *argued*, not touched |

The norm is the L²(dx) sum of the four orthonormal-frame components with the weights of §2. Norms of the coordinate components (h_tt = fH0, h_rr = H2/f)
and of the angular trace were not computed. The closed forms of C2s make a proof of ρ_U1 and ρ_L bounded for all l a calculation with Laplace's method,
not done here.

### 9.4 Mutations

`~/Source/negative-mass-venv314/bin/python metric_transfer.py --suite` (4206b00, `metric_transfer_suite_output.txt`, exit 0, about 28 min): the unmutated `--quick` run exits 0 with
no failed check, and each of the 16 mutations exits 1 with every required check failing. 17 of 17 as required. Each mutation runs rows l = 2 and 3
and the planted cases.

| mutation | required to fire | time |
|---|---|---|
| (none) | exit 0, no failed check | 78 s |
| `vsign` | C1, C3, C4 | 80 s |
| `omega` | C1 | 71 s |
| `zmK`, `zmH2`, `zmH1`, `h1sign` | C2, C3 | 440, 45, 43, 44 s |
| `inv9` | C4 | 45 s |
| `nv1h1`, `nv1h2` | C5 | 45, 45 s |
| `pole` | C3, C6 | 451 s |
| `jac` | C7 | 45 s |
| `fitlog` | PL3a | 45 s |
| `vrule` | C8 | 45 s |
| `nodiv` | C9 | 45 s |
| `gauge` | PL1 | 50 s |
| `tidal` | PL2 | 45 s |

The line printed for a mutation lists the failing checks cut at six names, so for `pole` (seven failing: C2, C2s, C3, C3s, C4, C5, C6) the printed list ends
at C5; the pass rule uses the full list, and `missing` is empty. Two cases cost about 440 s instead of 45 s (`zmK`, `pole`), most likely the
symbolic-c checks C2s and C3s on a non-zero result competing for a core; I did not look into it.

## Coordinator's review (#108)

Reviewed on the Mac (2026-12-21) after merging `wip/i108-metric-transfer`.

- **Run of record, rerun.** From this directory, `OMP_NUM_THREADS=1 nice -n 10 ../../.venv/bin/python -u metric_transfer.py --jsonl <out>/rows.jsonl`:
  exit 0, 133 of 133 checks, 67 s. The rows are byte-identical to `I108-rpi5/run/rows.jsonl`. The output equals
  `metric_transfer_output.txt` except for timings and the float64 residuals of the planted fit (PL3a worst |p − 1.7| 2.7e-15 against
  3.1e-15, C8 rss 4.2e-28 against 1.2e-28).
- **Mutation.** `--mutate=vsign --quick` exits 1 and fails C1, C2, C3, C4 and C6 at l = 2 and 3 (C5 passes), the set the suite recorded.
- **Design before the runs.** Both design commits (6c75013, 63c8035) precede the runs of record (661eb92, 4206b00). 63c8035 changed
  checks C2, C6, C8 and C9, the planted cases and the mutation list. It did not change the norms of §2 or the verdict rules of §7.
- **The result.** The state ratio settles at 1.864 and the velocity ratio is the exact factor ω times a bounded factor. Either way the loss
  is polynomial in l. Because ε_l is smaller than any power (B1), that is enough for B1 and B2 to carry over to the metric on this sequence. The
  velocity series' *undetermined* verdict comes from the fixed rule, not from the data, and the note says so. The status of §9.3 stands.
- **Process.** The raw folder's README was first committed at 02:19, after the runs; AGENTS.md asks for it before the run. Nine of the 11
  commit titles do not follow the conventional form or exceed 72 characters (de8421d also lacks the issue number). They were merged unchanged,
  because the raw folder cites their hashes.
