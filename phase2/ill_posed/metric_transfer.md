# Metric transfer of the exact modes (#108, statement F)

Design, fixed before any run of record. The result section (§9) is added after the run. Commands run from this directory.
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

`python3 metric_transfer.py --suite` runs the script unmutated and once per mutation, each as a separate process, and requires the unmutated run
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
