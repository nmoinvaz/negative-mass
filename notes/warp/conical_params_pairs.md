# η_R of #372's three pairs off #180's grid

Issue [#434](https://github.com/nmoinvaz/negative-mass/issues/434). Script `conical_params_pairs.py`, output of record
`conical_params_pairs_output.txt`, raw `negative-mass-raw/I434-rpi5` (d7ac7bfa; README with every check, tolerance and
mutation, written before the run of record). It imports [`conical_params.py`](conical_params.py) (#180) unchanged.
Status words as in AGENTS.md. The five conditions of Theorem D are **certified** (exact rationals, trusted code
`certificate`, `ln_bounds`, `exp_upper` as in [`conical_params.md`](conical_params.md) §3 and §10); the realization
checks (integrator, direct integration) are **numerical evidence**.

## Answer

η_R = 45 for (−1, 2), 34 for (1/3, −1) and 71 for (2, 1/2), each far below the start η = 1000 of #372. For all three
the box condition σ₀(1 + G_b²) ≤ 1/1000 is the one that binds, so η_R equals ⌈√(1000(1 + F_∞²))⌉ (45, 34, 71); the
five integers below η_R fail by the box condition alone. A pair with η_R ≤ 1000 is realized by a solution of N = 0 on
[1000, ∞) with that (F_∞, C), by Theorem D, so #372's start at η = 1000 lies inside the certified range for all four
pairs. η_R is a sufficient integer (the first at which the certificate holds), not a threshold of existence.

| (F_∞, C) | computed as | η_R | box floor | η_* (Proposition 7) |
|---|---|---|---|---|
| (1, 0) | (1, 0), on #180's grid | 45 | 45 | 65 |
| (−1, 2) | (1, −2) by Theorem C | 45 | 45 | 65 |
| (1/3, −1) | (1/3, −1) | 34 | 34 | 49 |
| (2, 1/2) | (2, 1/2) | 71 | 71 | 101 |

Acceptance of #434, "η_R below 1000 for each, or report the value": met, the values are reported.

## 1. What was computed

`conical_params.eta_R(f, C)` is #180's bisection for the first integer η₀ at which `certificate(f, C, η₀)` holds, with
the five exact-rational conditions of §3 there (the box, the two a/b-corner conditions on F_∞, the two c-face
conditions with the remainder R). For F_∞ < 0 the pair is handed over as (−F_∞, −C) (Theorem C: c* is invariant). The new
script runs that driver on the three pairs and on the anchor (1, 0), and checks the result six ways:

- the driver reproduces all 252 values of #180's table (§6 there), parsed from the text;
- every integer from 3 to 3η_R through `certificate`: the first certified integer is η_R, and all of [η_R, 3η_R) is
  certified, so the bisection did not miss a non-monotone set; the five integers below η_R fail by the box condition
  alone;
- the five conditions retyped from §3 with `mpmath.iv` interval logarithms and an own exponential bound: the six truth
  values agree at 873 triples (every scanned integer and 300 random), and the numbers R, up, dn agree to 7.2e-32 for
  n ≥ 20 (limit 1e-20; below n = 20 the two valid exponential bounds differ at 1e-16, so only the truth values are
  compared there);
- Proposition 7's closed form η_* certifies at η_*, 2η_* and 10η_*, and η_R ≤ η_*;
- the integrator (float64, DOP853): at the four corners of the box (G₀ ∈ {G_a, G_b}, ζ₀ = ±1/4) at η_R and 2η_R the true
  remainder satisfies |I| ≤ R (largest |I|/R = 0.777, at (2, 1/2), η = 142), and Newton on the integrator finds a
  preimage in the box for the target (F_∞, c*) at η_R and at η = 1000, with a second start giving the same preimage and
  the twelve face signs as the certificate assumes;
- N = 0 integrated directly (RK4 on the printed a-form) from the preimage at η_R to η = 200 hits (F_∞, C) to 1e-13
  and 1e-7, and lies within 1.0e-14 of the order-9 series of the pair (worst, at (2, 1/2)).

| (F_∞, C) | η_R | (G₀, ζ₀) at η_R | (G₀, ζ₀) at η = 1000 |
|---|---|---|---|
| (1, 0) | 45 | (0.9990197038, −0.05158057) | (0.9999980001, −0.00020504) |
| (−1, 2), as (1, −2) | 45 | (0.9990192250, −0.04772743) | (0.9999980001, −0.00019704) |
| (1/3, −1) | 34 | (0.3327620772, −0.06235754) | (0.3333326667, −0.00016937) |
| (2, 1/2) | 71 | (1.9992101943, −0.03334409) | (1.9999960002, −0.00028592) |

## 2. Checks and controls

11 checks, all pass (34 s). 20 mutations, each run as its own process, each fires on exactly its declared checks: 11 are
#180's own (faces-swap, Gb-low, c-nozeta, R-drop3, KE-half, int-zeta, phi-noz, phi1-6, plant-const, plant-E1,
a-form-typo) and 9 are new (driver-nomirror, link-15, link-C-sign, c2-box-1100, eta-star-half, box-shift, mirror-C,
scan-hole, deps-mut). Each new check was broken once on purpose in a development run before its target set was
declared; two first-draft controls that stayed silent there were not kept: K1-low was dropped, and link-15 (silent because #180 applies
it only inside its own checks) was reimplemented on this script's own link, where it fires (raw README, `dev1/`).

What is shared. The retyped conditions share §3's formulas and constants with `certificate` and nothing else of its code.
The integrator and direct-integration checks share the box, the face targets and Theorems A–C with the certificate; they
test the numbers and do not prove them. The error bars: exact for the certificate (rational enclosures), a stated
float64 tolerance for the integrator checks.

## 3. Not claimed

- That η_R is where a solution stops existing. It is where Theorem D's proof applies; the box condition (u₀ ≤ 1/1000) is
  a hypothesis of Theorem A.
- Theorem D itself (by hand in `conical_params.md`, assumed facts in its §10) and the independent review that
  `conical_params.md` says is still due.
- Anything about η < η_R, or the continuation to the throat (#167, #183).

## 4. Proposed text (not applied)

For `conical_actual_ind.md` §1, the last bullet, replace "η_R: (1, 0) is on #180's grid with η_R = 45, below the start
η = 1000. The other three pairs are not on #180's grid." by: "η_R (#434, [`conical_params_pairs.md`](conical_params_pairs.md)):
45, 45, 34, 71 for (1, 0), (−1, 2), (1/3, −1), (2, 1/2), all below the start η = 1000 (*certified*, conditional on
`conical_params.md` §10)."

## 5. Commands

From `notes/warp`, the baseline (11 checks, 34 s, exit 0):

    ~/Source/negative-mass-venv314/bin/python conical_params_pairs.py --no-controls

The run of record adds the 20 controls (about 6 minutes, exit 0): `~/Source/negative-mass-venv314/bin/python
conical_params_pairs.py --logdir=DIR`. A rerun reproduces `conical_params_pairs_output.txt` apart from timings.
