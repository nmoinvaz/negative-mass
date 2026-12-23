# Where the conical flow stops following N₄'s regular solutions (#205)

Design, written and committed before any run of record. Results go in §9 after the runs. Raw output: `I205-rpi5` in
negative-mass-raw. Context: [conical_offgrid.md](conical_offgrid.md) §3 (#183) solves the F_∞ → 0 limit of the conical
flow in closed form. Notation there: N = N₄ + N₆, N₄ = −(ηF″+F′)²[(η²+1)(η²+2)F′² + 2F((η²+1)F″+ηF′)], c = C/F_∞,
c₀ = 9.60. This note takes #183's η = 1e-6 floor as a parameter and asks what is left of "c*" when it moves.

## 1. Step 1: the premise fails

#183 reports `F->0` ends up to c* and the floor η = 1e-6 beyond. `python conical_cstar.py step1` (output
[conical_cstar_step1_output.txt](conical_cstar_step1_output.txt)) moves the floor f from 1e-6 to 1e-14 at F_∞ = 0.01 and 0.1.

| f | c* at F_∞ = 0.01 | c* at F_∞ = 0.1 |
|---|---|---|
| 1e-6 | 49.2291 | 61.5078 |
| 1e-8 | 69.0995 | 89.2672 |
| 1e-10 | 86.7040 | 114.9428 |
| 1e-12 | 104.5379 | 141.8579 |
| 1e-14 | 122.5573 | 169.9224 |

Verdict (b): C* moves with the floor, η*(c) of the `F->0` end falls continuously through the floor (to 1.6e-12 at F_∞ = 0.01),
and #183's c* is the floor crossing η*(c) = 1e-6. There is no finite c* in the limit f → 0. The task's "true c*" does not
exist as a number. What exists is the law η*(c) (§3) and the onset c_t where the flow starts to depart from the closed
form (§3, conjecture).

## 2. Inner analysis

All steps in this section are *checked symbolically* by `python conical_cstar.py predict` (check K7, against
`det_classify.conical_N`), except where marked.

1. N has parts of degree 4 and 6 in (F, F′, F″). Write F″ = r_D + w with r_D = −F′/η (the log branch F = A + B ln η, p = ηF′
   constant). Then N₄ = −2Fη²(η²+1) w²(w − s), with s = r_Q − r_D = −Q₀/(2F(η²+1)),
   Q₀ = (η²+1)(η²+2)F′² − 2FF′/η. On the log branch s = p(2F − g p)/(2Fη²(η²+1)) with g = (η²+1)(η²+2).
2. Scaling F → tF, w → t²w, s → ts: the weight-6 part of N at F″ = r_D + t²w is 2Fη²(η²+1) s w² + N₆(r_D), and all lower
   weights vanish. So w²(w − s) = −μ with μ = −N₆(r_D)/(2Fη²(η²+1)) = F′⁴(2F − F′η³ − 2F′η)(2F + F′η³ + 2F′η)/(2Fη²(η²+1)),
   up to a w³ term of weight 7. With F ∝ F_∞: s ∝ F_∞, μ ∝ F_∞⁵, w ∝ F_∞² where s > 0.
3. The Q-branch F′/F = 1/(2χ), χ = √(η²+1)·h, h = K + (7/8) asinh η + η√(η²+1)/8, kills the second factor of N₄. c = 8K + 7 ln 2 + 19/4.
4. s = 0 on the log branch iff F = g p/2, i.e. F′/F = 2/(η g). On the Q-branch this is K = k(η) with
   k(η) = η√(η²+1)(η²+2)/4 − (7/8) asinh η − η√(η²+1)/8. k(0) = 0; k falls to k_min at η_tan, then rises. η_tan solves
   2η⁴ + 3η² = 1, and k′(η_tan) = 0 independently (two routes agree to 1e-20):
   η_tan = 0.52988338943999286, k_min = −0.17733455414891745, c_t = 8k_min + 7 ln 2 + 19/4 = 8.1833538307282775.
5. Where s > 0 the cubic has the roots w ≈ ±√(μ/s) beside the Q root; where s < 0 only the Q root is real. Near a coincidence
   s ~ w ~ μ^{1/3}, which sets the inner width.

*Conjecture* (the branch dynamics, supported by #183, step 1 and check T4 below): the flow passes from the Q-branch onto the
root w = −√(μ/s) of the log branch at the first coincidence η_b (the largest root of k(η) = K), follows F = F_b + p ln(η/η_b)
with p = 2F_b/g(η_b), and returns to the Q-branch at the second coincidence η_a, the root below η_tan of
ln(η_a/η_b) = (g(η_a) − g(η_b))/2, with the new constant K′ = k(η_a). The `F->0` end is the root of h(K′; η) = 0. For
K < k_min there is no coincidence and the end is the root of h(K; η) (K < 0). In the limit F_∞ → 0:

- η*(c) = root of h(K′), K′ = k(η_a(K)), is continuous at k_min (a power-law onset, not a corner), so c_t is where the
  departure from the closed form begins, not a threshold of any observable.
- For small η_a, η* ≈ η_a/2. The end exists at every finite c.
- A second feature: the return at η_a shows up in the flow as an inner crossing at x = 2η* that the locator cannot pass once
  η* ≲ 4e-9 (F_∞ = 0.01, c ≳ 70, step 1).

*Conditional* (first-order correction; assumes the conjecture and drops the inner zones, which enter at higher order in F_∞).
On the log branch p = ηF′ obeys dp/dη = ηw with w = −√(μ/s), that is

    dp/dη = −(p^{3/2}/η) √((4F² − (η²+2)²p²) / (2F − g p)).

Write P = p/p_b and Φ = F/p. At zeroth order P = 1 and Φ₀(η) = g(η_b)/2 + ln(η/η_b). At first order dP/dη = −ε u(η) with
u = (1/η) √((4Φ₀² − (η²+2)²) / (2Φ₀ − g)) and ε = p_b = 2F_b/g(η_b), where F_b = F_∞ exp(−∫_{η_b}^∞ dη/(2χ)). Integrating
inward to η_a gives ΔP = ε∫u dη and ΔΦ = −ε∫u ln(η/η_a) dη. The return point (F = g p/2) moves by
Δη = −(2ΔΦ − g ΔP)/(2/η_a − g′(η_a)), and K′ by k′(η_a) Δη. The F->0 end moves with d ln η*/dK′ = −1/(η* h′(η*)). So

    η*(c; F_∞) = η_pred(c) (1 + A(c) F_∞ + …),

and at fixed η* = f

    c*(F_∞; f) = c_pred(f) + a₁(f) F_∞ + O(F_∞²),   a₁ = −A(c_pred)/(d ln η_pred/dc).

The inner zones at η_a and η_b have relative width ~F_∞^{2/3} by the scaling of step 5 (not checked numerically).

## 3. Prediction

`python conical_cstar.py predict` (output [conical_cstar_predict_output.txt](conical_cstar_predict_output.txt)); c_pred(f) solves
η_pred(c) = f with the map of §2.

| f | c_pred(f) | a₁(f) | d ln η_pred/dc |
|---|---|---|---|
| 1e-5 | 39.849078337 | 90.73426 | −0.283342 |
| 1e-6 | 48.030313156 | 118.4524 | −0.279751 |
| 1e-7 | 56.302583337 | 148.4513 | −0.277072 |

Planted closed form: f = 0.5 lies below k_min, K = −0.490937471224, c_P = 5.67453049413, a₁ = 0.

The F_∞ → 0 limit of c* at a floor f is c_pred(f). It grows without bound as f falls: there is no floor-free c*.

## 4. What was seen before this note

Disclosed so the tests below are read for what they are.

- Step 1 (committed, raw a82778a41) and an unsaved exploratory pilot at F_∞ from 0.04 to 0.000625, floors 1e-4, 1e-6, 1e-8
  (bisection on η*(c) = f, the observable of §5), and an unsaved exploratory comparison of η* with the map at c = 45 … 70.
  c_pred and a₁ were formed after the pilot, and a₁(1e-6) agreed with the pilot's slope. They are not independent of it at f = 1e-6.
- A debug run of the record code at f = 1e-4 with the planted case and T4 (raw `debug_pre_commit/`, with the same run under `split-coeff`, where P1, P3 and T4 fail, and under `n6-scale`, where P2 fails). All of its checks
  passed. The tolerances below were in the code before that run.
- **Held out:** the floors 1e-5 and 1e-7. No run at either floor exists before this commit.

## 5. The bisection

- Observable: `offgrid walk --fi F_∞ --c c·F_∞ --to 1e-3 f --rstop min(1e-12, 1e-5 f) --rabs 1` in DD. A `Singular` stop with
  |F/F′| ≤ min(10·rstop, 1e-3 x) is an `F->0` end at η* = x − αF/F′, α = 2/(x²+4) (rstop falls by 100 down to 1e-18 until it
  is). The stop is **above** f when η* > f. An `End`, or an inner crossing at x ≤ f (the flow is regular down to x, so η* < x),
  is **below** f. Any other label, or an inner crossing at x > f, is an error and stops the run. Step 1's R/f stop bias is gone
  because rstop ≤ 1e-5 f.
- Per floor f ∈ {1e-5, 1e-6, 1e-7}: F_∞ ∈ {0.05, 0.02, 0.01, 0.005, 0.0025, 0.00125}, bracket [c_pred − 2, c_pred + 14], bisection to
  relative width 1e-8 in c, c* the midpoint, C* = c*·F_∞. The bracket is checked at both ends first.
- Limit: the quadratic c₀ + aF_∞ + bF_∞² through the three smallest F_∞ (exact for three points).

Pass rules, fixed now:

| rule | statement | tolerance |
|---|---|---|
| P1 | \|c₀ − c_pred(f)\| at each floor | ≤ 0.02 |
| P2 | \|a − a₁(f)\| / a₁(f) at each floor | ≤ 0.05 |
| P3 | each row, \|c* − (c_pred + a₁F_∞)\| | ≤ 0.02 + 0.10·a₁F_∞ |
| P0 | planted closed form f = 0.5: P1 and P3 with a₁ = 0 | ≤ 0.02 |
| T4 (conjecture) | extrapolated η* (quadratic through F_∞ = 0.005, 0.0025, 0.00125, floor 1e-14, rstop 1e-12) against the map at K = −0.50, −0.30, −0.25, −0.20, −0.17, −0.15, −0.10, 0, 0.3 | relative ≤ 1e-3 |

P3 allows for the F_∞² term the first-order prediction does not contain. T4 covers both sides of k_min.

## 6. Controls

`python conical_cstar.py controls`, all through the same code path as `record`. Each check exits non-zero when it fails.

| check | what | fails under |
|---|---|---|
| K1 | the crate's `bisect` reproduces #183's C* at F_∞ = 0.01 and 0.1 to #183's printed width | `eq-coeff`, `locator-side`, `series-coeff` |
| K1c | the walk-route C* at floor 1e-6 agrees with #183's within its own spread over rstop = 1e-11 … 1e-15 | `eq-coeff`, `locator-side`, `series-coeff`, `swap` |
| K2 | closed form K = −0.5: η* within 1e-4 of the root of h, ratio ≈ 4 per halving of F_∞ | `eq-coeff`, `locator-side`, `series-coeff`, `eta-scale` |
| K3 | η* unchanged to 1e-7 as the floor falls | `eq-coeff`, `locator-side`, `series-coeff` |
| K4 | η*(c) falls strictly along a grid of 25 values of c at F_∞ = 0.0025, f = 1e-6 | expected: `eq-coeff`, `locator-side`; recorded in §9 |
| K5 | planted driver: `bisect_c` on a synthetic η*(c) = f·exp(−(c − 47.3)/3.6) with an inner crossing above c₀ + 12 brackets 47.3 | `swap` |
| K7 | the algebra of §2, the two routes to η_tan, and two checks that tie the prediction to it (the coincidence K = k(η) gives s = 0 on the Q-branch, and the amplitude integrand u² = η²μ/s) | `split-coeff`, `n6-scale` |

K1b (the walk route against #183 to its printed width) is a non-gating note: it was NOT MET in step 1 because the label
depends on rstop at about 1e-8 relative. K1c is its gate.

Prediction mutations, run in `record` at f = 1e-6 only: `split-coeff` (the coincidence uses F = g p/(2·1.5), shifting c_pred
by −0.459 at f = 1e-6) fails P1 and T4; `n6-scale` (N₆ × 1.21, so a₁ × 1.1) fails P2. `eta-scale` (η* × 1.001), `swap` and the crate mutations are
run through `controls`.

## 7. Status words

| claim | status |
|---|---|
| §2 steps 1–4 | checked symbolically (K7) |
| the branch dynamics, K′ = k(η_a), c_t as the onset | conjecture, tested by T4 |
| a₁(f), c_pred(f) | conditional on the dynamics, tested by P1–P3 |
| any bisection result | numerical evidence |

## 8. Commands

From `notes/warp`, with the venv's Python and the release `offgrid` binary built in `conical_global` (`cargo build --release -j 1`).
Raw files go to `~/Source/negative-mass-raw/I205-rpi5` (`--raw=DIR` changes it).

    python conical_cstar.py step1 --out=conical_cstar_step1_output.txt
    python conical_cstar.py predict --out=conical_cstar_predict_output.txt
    python conical_cstar.py controls --out=conical_cstar_controls_output.txt
    python conical_cstar.py record --out=conical_cstar_record_output.txt --csv=conical_cstar_record.csv
    python conical_cstar.py record --floors=1e-6 --mutate=split-coeff

Each exits 1 when a check fails.

## 9. Results

(To be written after the runs.)
