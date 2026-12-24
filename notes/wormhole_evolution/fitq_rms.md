# What sets the static-member fit's rms at departure (#319)

Code: [fitq_rms.py](fitq_rms.py), a driver over #305's `settled_mass_route4.py` (which imports #295's, #283's, #267's and #266's scripts, and through them #225's `throat_locus.py` and #255's `throat_drift.py`), all unchanged.
Output of record: [fitq_rms_output.txt](fitq_rms_output.txt). Raw output: negative-mass-raw `I319-negative-mass-sprite2` (README, `DESIGN.md`, `dev/`, logs). Status words as in AGENTS.md. Units:
a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, δ = 1e-8, h = 0.005. This is analysis of stored runs only; no evolution is started.

## Design (written and saved before #313's members were read; frozen)

Saved to `~/out319/DESIGN.md` on 2026-12-24 (that file's modification time is the record), before `settled_mass_route5.md`, `settled_mass_route5.py`, its output, `I313-mac`, #320's and #342's notes and raw folders were opened. Their file names were
seen in directory listings; no content. One search of the repository for "rms" listed code lines of `settled_mass_fourth.py` (#306), among them a post hoc print of the rank correlation of the rms with \|quantity\| "over X, Y, Z, T";
its output file and note were not opened, and no value from it was read. Everything below was fixed from the 22 training members only.

### What FITQ's quantity is

`rms(fit)` in #283's control FITQ and #305's post hoc table: the rms residual of #225's fit of M₊ − M₋ at five radii (1.25, 1.5, 2, 3, 4 r_th) to the static member (r_th, s_th), with s_th the only free parameter
(`throat_locus.fit_asym`, called from `settled_mass_b.member_rows`). FITQ reads the largest value among the stored profile slices (every 0.5 in t) within 0.5 of the departure time t_dep (ε = 1e-3, #266's `member_at`).
The reader is `settled_mass_route4.rms_at`, imported. The 22 training members are those of #305's post hoc table (B0, B0.025, B0.05, B0.1, B0.125; e7, e9, e10, e11, e12; W1–W3; C1–C3; N1–N3; X1–X3) at h = 0.005,
read by the same loaders (`m.load266`, `r.load_point`, `r.read_point`).

### The quantity and its form (frozen)

For each stored slice i within the window of t_dep: κ_i = |ṙ_th(t_i)| |γ₁,i|, with ṙ_th = dr_th/dτ of the pair's mean (#267's `speed_at`, at the slice's own t_i) and γ₁,i the slice's fitted γ₁ (the pair's mean profile).
S_i = the rms over the five radii of the residual of M₊ + M₋ (the sum, which the fit of the difference does not use) against the static member (r_th,i, s_th,i) of `throat_locus.member_M`. Then

    rms_pred = max over the slices i of the window of  q_i,    q_i = sqrt( (c₁ κ_i)² + (c₂ S_i)² ).

The first term is the throat's speed times the asymmetry: the static family is mirror symmetric at γ₁ = 0, so a departure from it that is odd in the sides carries one power of γ₁, and a drifting throat is the departure that the
fit sees. The second is a profile mismatch of the symmetric part (a pulse remnant in the outer radii). Reading: "state at departure" means the slices the reader itself takes the maximum over.

**Parameters, fitted on the 21 asymmetric training members** (|γ₁| > 1e-3; B0 is the symmetric member and is kept apart, see below), minimizing Σ (ln rms_pred − ln rms)² over the members:
**(c₁, c₂) = (0.8485, 0.02167)**. Frozen. They are not refitted for the verdict on #313's members or any later member.

### How the form was chosen (development, training members only; `analyze` prints the table)

Before the design I looked at the 22 members' slices (scratch scripts in the raw folder's `dev/`). What the exploration showed: rms/(|ṙ_th| γ₁) is 0.7 to 2 at 20 of the 21 asymmetric members, so |ṙ_th| γ₁ alone sets the scale
(one parameter, in-sample factors up to 4.2, X1 the outlier). X1's slice at t = 13.0 has a residual that changes sign between r = 3 and 4 r_th (an outgoing remnant), which a speed does not carry. The sum's residual S tracks it.
Forms tried, with the largest factor max(pred/obs, obs/pred) in sample and leaving one member out (LOO), all on the 21:

| form | c | in sample | LOO |
|---|---|---|---|
| c₁ κ | (1.041) | 4.18 (X1) | 4.49 (X1) |
| **hypot(c₁ κ, c₂ S)** | (0.8485, 0.02167) | **1.81 (W3)** | **2.21 (X1)** |
| c₁ κ + c₂ S | (0.7549, 0.01234) | 1.93 (X1) | 2.94 (X1) |
| hypot(c₁ κ, c₂ S γ₁) | (1.025, 0.1787) | 4.12 (X1) | 4.49 (X1) |
| hypot(c₁ κ, c₂ S/γ₁) | (0.959, 1.17e-4) | 2.86 (X1) | 5.33 (B0.025) |
| c₁ S | (0.0606) | 9.53 (e12) | 10.67 (e12) |

The rule that picked the bold row: the smallest LOO factor, ties to fewer parameters. About ten other variants were tried in scratch before this table (the speed read a lag earlier, signed combinations with r̈_th, γ̇₁ or r_th − 1, windows of ṙ_th over the
previous 1 to 4 time units, a floor); none had a smaller LOO factor than the bold row at two parameters, and the ones with three parameters were not adopted. The selection is on the 21, so the in-sample factor of the bold row is not a test.

### The rule

- **Factor** f = max(pred/obs, obs/pred) of the predicted and the stored rms (`rms_at`). **Within the factor 1.5** means f ≤ 1.5.
- **Acceptance (the issue's).** The quantity predicts the rms of all 25 members within 1.5, with its form fixed before #313's members were read. Read as: the 21 asymmetric training members in sample, and #313's three
  members (Y1–Y3) blind, each f ≤ 1.5, with (c₁, c₂) as frozen. **B0 is outside the form's domain**: γ₁ = 0, M₊ = M₋ by mirror symmetry (*proved*, #213), the form gives ≈ 6e-8 and the stored rms is 3.6e-9, a roundoff floor.
  It is counted in the 25 and reported as a miss of the form (f ≈ 17). So the literal "all 25" cannot be met by this form, and the verdict is stated on the 24 asymmetric members and, separately, on the 25.
- **Known before any blind read: the in-sample acceptance is not met.** At the frozen (c₁, c₂) the factors at the training members are 1.81 (W3), 1.62 (W2), 1.57 (X1), 1.51 (B0.1) and at most 1.44 elsewhere (17 of 21 within 1.5).
  The threshold is not moved. What the blind members test is whether the form carries to a route it was not fitted on.
- **Blind (#313, Y1–Y3):** each f ≤ 1.5; no refit enters the verdict. A refit over the 24 is reported as a description (post hoc) if it is shown at all.
- **Post hoc, stated before reading them:** #320's route (`settled_mass_route_speed.md`, raw `I320-win`) and #342's blind route (raw `I342-mac`) were run after the issue's 25 members. Their members are scored with the frozen form
  in their own rows, f reported, nothing gated. No parameter is refitted on them for those rows.

### Controls, each able to fail (`python3 fitq_rms.py analyze`; `--mutate=NAME` runs one mutation, exit 1 when a check fires)

| check | what | bar | gating |
|---|---|---|---|
| RD | the reader reproduces #305's printed rms at all 22 members (the table of `settled_mass_route4_output.txt`) | relative 1e-2 | yes |
| CFG | the refit over the 21 equals the frozen (c₁, c₂) | relative 1e-3 | yes |
| TIN | in sample, the frozen form is within 2.0 at the 21 (a descriptive bar, from the development spread 1.81; not the issue's) | 2.0 | yes |
| TLO | leave one member out, refit on 20, predict the 21st | 2.5 | yes |
| PLP | 8 planted members whose rms follows the frozen law, through the same readers; recovered | 1.02 | yes |
| PLR | the fit on the planted members returns the planted (c₁, c₂) | relative 2e-2 | yes |
| PLRD | the planted γ₁ and ṙ_th at t_dep are read back (member_at, speed_at) | 1e-3 | yes |
| PLF | a planted law of another quantity (0.02 \|r_th − 1\|) must be flagged: at least one of 8 members outside 1.5 | fires | yes |
| PLS | the frozen law × 1.6 must be flagged on all 8 | fires | yes |
| ACC-TRAIN | acceptance, training part: the 21 within 1.5 in sample | 1.5 | yes (expected to fail) |
| B0 | the symmetric member against the law | 1.5 | post hoc (expected to fail) |

The planted members are synthetic runs in the formats of the stored ones: a pair locus whose r_th(τ) is quadratic with the planted speed and acceleration and whose odd part grows as 1e-3 r_th e^{t − 13} (so
`member_at` finds t_dep = 13.0 by the same code), and stored slices every 0.5 in t whose profile is the exact static member plus a perturbation of the difference (orthogonal to ∂ΔM/∂s_th, so the fit's s_th does not move)
and of the sum, with amplitudes set so that `fit_asym` itself returns the planted rms. The eight members span γ₁ = 0.003 to 0.075, ṙ_th = −2.7e-3 to +1.0e-3 with both signs of r̈_th, and S = 2e-5 to 6e-3.
PLF is a case where the form must fail; PLS shows the rule sees a factor 1.6.

Mutations, with the checks each newly fires (those that fail without a mutation, ACC-TRAIN and B0, are excluded); the sets were computed on the development runs (raw `dev/mut_*.log`) before being written here:

| mutation | what it breaks | fires |
|---|---|---|
| `time_shift` | ṙ_th read 1.0 later than the slice | CFG, PLP, PLR, PLS, TIN, TLO |
| `exp_off` | \|ṙ_th\| γ₁² (exponent off by one) | CFG, PLP, PLR, TIN |
| `no_gamma` | \|ṙ_th\| alone | CFG, PLP, PLR, TIN, TLO |
| `drop_S` | c₂ = 0 | CFG, PLP, PLR, TIN, TLO |
| `first_row` | the reader takes the first slice of the window, not the largest rms | CFG, PLP, PLR, PLS, RD, TIN, TLO |
| `win_wide` | the predictor's window 1.0 instead of 0.5 | CFG, PLP, PLR, PLS, TIN |
| `c_freeze` | the frozen c₂ doubled | CFG, TIN |
| `plant_c1` | the planted law uses 1.3 c₁ | PLP, PLR |
| `pf_same` | the "other law" plant follows the frozen law, so PLF must stop firing | PLF |

`python3 fitq_rms.py mutations --raw=<negative-mass-raw>` runs each as its own process and checks the exit code (non-zero) and the set (equal to the declared one).

### Stage 2, declared now, run only after this section is saved

Checks added after #313's members are read (the code is added to `fitq_rms.py` only then): RD313 (the reader reproduces the rms printed in #313's output of record, 1e-2), BLIND (Y1–Y3 each f ≤ 1.5; gating), ACC-24 (the 21 and Y1–Y3 within
1.5; gating), ACC-25 (the same with B0 counted; post hoc, expected to fail), and one post hoc row per member of #320 and #342. Mutation sets for these are computed after the read and are marked as such.

## Answer

**No. The quantity fixed in the design does not predict the rms within a factor of 1.5, in sample or blind.** The form rms_pred = max over the window of hypot(c₁ |ṙ_th| |γ₁|, c₂ S), (c₁, c₂) = (0.8485, 0.02167),
puts 17 of the 21 asymmetric training members within 1.5 (largest factor 1.81 at W3, then W2 1.62, X1 1.57, B0.1 1.51), and **misses #313's three members blind, all under-predicted: Y1 3.92, Y2 2.24, Y3 2.81**.
So the acceptance is not met, on the 24 asymmetric members (17 of 24 within 1.5) and a fortiori on the 25 (B0, the symmetric member, has an rms of 3.6e-9, a roundoff floor that the form puts at 6e-8: factor 17).
Post hoc, with nothing refitted, #320's route misses by 1.95, 2.97 and 3.62 and #342's by 2.42, 1.14 and 1.16 (also all under-predicted).

What the data do say (*numerical evidence*, in sample unless stated):

- **|ṙ_th| γ₁ sets the scale over the 22 training members.** The speed term alone (one parameter, c₁ = 1.04) puts 18 of the 21 asymmetric members within 1.5 (it misses X1 by 4.18, W3 by 2.02, N3 by 1.60); the design's two-parameter form puts 17.
  The ln-ln correlation of the form with the rms is +0.98 over the 21 and +0.95 over all 30 asymmetric members including the nine added later, so the form tracks the rms to a factor of a few, not to 1.5:
  24 of the 30 are within 2, 28 within 3 and all 30 within 4, and 28 of the 30 are on the same side of FITQ's bar 1e-4 as the stored rms (7 of the nine added).
- **The correlation of the rms with |ṙ_th| itself falls as routes are added: +0.952 (22), +0.669 (25), +0.547 (28 with #320's), +0.540 (31 with #342's)**, reproducing #305's and #313's printed values at 22 and 25. The form's prediction keeps +0.82, +0.77, +0.77.
- **What falls outside the form is a part of the rms that the throat's speed does not carry.** Subtracting the speed term in quadrature (table at the end of the output), the remainder at the three γ₁ targets is
  | γ₁ | B, e, W, C, N (x_c ≤ 3.5, or x_c = 4.0 with w = 0.5; 18 members) | X (4.0, 1.5), Z (4.0, 1.0), Y (5.0, 0.7), T (5.0, 1.0) |
  |---|---|---|
  | 0.012 | ≤ 6.6e-6 | 3.1e-5 (Z1) to 6.8e-5 (Y1, T1, X1: 6.3e-5) |
  | 0.048 | ≤ 4.2e-5 (W2) | 4.0e-5 (Z2) to 3.9e-4 (T2) |
  | 0.075 | ≤ 1.8e-5 | 5.7e-5 (Z3) to 7.3e-4 (T3) |

  So the remainder is larger on the routes whose normal pulse has x_c ≥ 4 and w ≥ 0.7: by one to two orders at γ₁ = 0.012 and 0.075, and at γ₁ = 0.048 from equal (Z2 against W2) to 9 times (T2). That is a description of the table, not a tested law: the pulse (x_c, w) is an input of the route,
  not a quantity of the state at departure.
- **Post hoc, the profile mismatch alone describes the added routes better than the speed does.** The S-only form (rms ≈ 0.0606 S, fitted on the 21) is within 1.5 at 6 of the nine added members and at 6 of 21 in sample; the speed-only form is within 1.5
  at 1 of the nine and at 18 of 21 (table at the end of the output). On the routes the form was fitted on the rms follows the speed; on the later routes it follows the mismatch. The quadrature form with the weights fitted on the 21 does neither to 1.5.
  This is a choice among forms made after the blind read, so it is a lead for the next test and not a result.
- **Why Y3 has the worst rms of the 25 yet a small miss** (#313): by this decomposition 2.3e-4 of Y3's rms is the remainder and 4.4e-5 the speed term. A reading of the miss in #313 and #305 is that it follows the speed
  (#305's post hoc c_eff); if so, the remainder is not what the settled-mass relation misses. That is a *conjecture*: this note does not test the settled mass.
- **A two-parameter refit over all 30 asymmetric members does not reach 1.5 either**: (c₁, c₂) = (0.7844, 0.03945), 19 of 30 within 1.5, largest factor 2.35 (T3), leave one out 2.46. The refit is a description (post hoc), and the form's S
  (the residual of the sum of the two sides) is only a proxy for the remnant: remnant/S ranges from 0 to 0.36.

| acceptance (issue #319) | verdict | numbers |
|---|---|---|
| the quantity predicts the rms of all 25 within 1.5, its form fixed before #313's members were read | **not met** | blind Y1–Y3: 3.92, 2.24, 2.81 (BLIND); 24 asymmetric members: 17 within 1.5, largest 3.92 (ACC-24); 25 with B0: B0 factor 1.7e1 (ACC-25) |
| the form is fixed before #313's members are read | **met** | design saved to `~/out319/DESIGN.md` (sha256 6859205b…) before `I313-mac` was added to the clone; the frozen (c₁, c₂) are recomputed from the 21 to 2.4e-5 (CFG) |
| training members, in sample | **not met** | 17 of 21 within 1.5, largest 1.81 (W3); within 2.0 at all (TIN), leave one out within 2.5 (TLO, 2.21 at X1) |
| planted members, recovered within 1.5 (plant first) | **met** | 8 members through the same readers recovered to 1.00000; the fit recovers (c₁, c₂) to 2.2e-8 (PLP, PLR, PLRD) |
| a case where it must fail | **met** | a law of 0.02 \|r_th − 1\| is flagged at 6 of 8 (largest factor 26); the frozen law × 1.6 at 8 of 8 (PLF, PLS) |
| each check has a `--mutate=` that is run once and fails | **met** | eleven mutations, each exit 1, each newly firing exactly its declared set (below) |
| post hoc rows for #320 and #342 | **reported** | T1–T3 1.95, 2.97, 3.62; Z1–Z3 2.42, 1.14, 1.16 (PH-#320, PH-#342; gate nothing) |

## What was read and run

Stored runs only, at h = 0.005: #266's five (B0 to B0.125), #267's five (e7, e9 to e12), #283's six (W, C), #295's three (N), #305's three (X), then #313's three (Y1–Y3, after the design), then #320's route (5.0, 1.0) and #342's route (4.0, 1.0)
(post hoc). The loaders are #305's own (`m.load266`, `r.load_point`, `r.read_point`), and the departure reading is `member_at` at ε = 1e-3. `fitq_rms.py` imports `settled_mass_route4`, and `settled_mass_route5` for the three (B, x_c, w) of Y only;
it copies none of their code. The reader reproduces the rms printed by #305 at its 22 members and by #313 at its 25, to 1.9e-3 and 2.2e-3 (RD, RD313).

Naming: #306's note calls #320's members T1–T3 (its own note calls them Z1–Z3) and #342's Z1–Z3; this note follows #306.

### Training members (frozen (c₁, c₂); in sample and leaving the member out)

| member | γ₁ | ṙ_th | rms (FITQ) | predicted | factor | leave one out |
|---|---|---|---|---|---|---|
| B0.025 | 0.00294 | −9.69e-5 | 4.33e-7 | 5.14e-7 | 1.19 | 1.24 |
| B0.05 | 0.01184 | −3.03e-4 | 3.47e-6 | 3.78e-6 | 1.09 | 1.09 |
| B0.1 | 0.04832 | +6.5e-5 | 6.42e-6 | 9.71e-6 | 1.51 | 1.58 |
| B0.125 | 0.07545 | +1.59e-3 | 1.07e-4 | 1.06e-4 | 1.01 | 1.01 |
| e7, e9, e10, e11, e12 | 0.0485 to 0.0477 | −6.3e-4 to +1.1e-3 | 2.3e-5 to 5.7e-5 | 2.4e-5 to 4.4e-5 | 1.18, 1.02, 1.14, 1.21, 1.27 | 1.19, 1.02, 1.16, 1.24, 1.31 |
| W1, W2, W3 | 0.0120, 0.0480, 0.0750 | −5.0e-4, −6.7e-4, +5.0e-4 | 8.6e-6, 5.0e-5, 2.5e-5 | 6.5e-6, 3.1e-5, 4.5e-5 | 1.33, **1.62**, **1.81** | 1.35, 1.67, 1.87 |
| C1, C2, C3 | 0.0120, 0.0480, 0.0748 | −3.9e-4, −2.9e-4, +9.9e-4 | 3.6e-6, 1.9e-5, 5.9e-5 | 5.2e-6, 1.8e-5, 6.9e-5 | 1.44, 1.07, 1.17 | 1.46, 1.07, 1.19 |
| N1, N2, N3 | 0.0120, 0.0480, 0.0750 | −4.3e-4, −4.2e-4, +8.6e-4 | 5.6e-6, 3.0e-5, 4.6e-5 | 5.7e-6, 2.2e-5, 6.2e-5 | 1.03, 1.34, 1.36 | 1.03, 1.36, 1.39 |
| X1, X2, X3 | 0.0120, 0.0476, 0.0749 | −1.13e-3, −2.73e-3, −2.44e-3 | 6.5e-5, 1.46e-4, 2.09e-4 | 4.1e-5, 1.5e-4, 2.5e-4 | **1.57**, 1.03, 1.18 | 2.21, 1.03, 1.19 |

The full table with every member is in [fitq_rms_output.txt](fitq_rms_output.txt). The candidate forms and their factors are in the design.

### Blind and post hoc members (frozen (c₁, c₂), nothing refitted)

| member | γ₁ | ṙ_th | rms (FITQ) | speed term c₁ κ | S | predicted | factor | |
|---|---|---|---|---|---|---|---|---|
| Y1 | 0.01197 | −6.2e-4 | 6.86e-5 | 6.9e-6 | 7.4e-4 | 1.75e-5 | 3.92 | blind |
| Y2 | 0.04798 | −1.18e-3 | 1.50e-4 | 5.1e-5 | 2.0e-3 | 6.67e-5 | 2.24 | blind |
| Y3 | 0.07439 | −4.0e-4 | 2.33e-4 | 4.4e-5 | 3.2e-3 | 8.29e-5 | 2.81 | blind |
| T1 | 0.01197 | −8.8e-4 | 6.88e-5 | 9.8e-6 | 1.6e-3 | 3.53e-5 | 1.95 | post hoc, #320 |
| T2 | 0.04783 | −2.03e-3 | 3.98e-4 | 8.6e-5 | 4.7e-3 | 1.34e-4 | 2.97 | post hoc, #320 |
| T3 | 0.07491 | −1.56e-3 | 7.39e-4 | 1.3e-4 | 7.4e-3 | 2.04e-4 | 3.62 | post hoc, #320 |
| Z1 | 0.01199 | −6.5e-4 | 3.15e-5 | 7.2e-6 | 5.0e-4 | 1.30e-5 | 2.42 | post hoc, #342 |
| Z2 | 0.04796 | −1.18e-3 | 6.50e-5 | 5.1e-5 | 1.2e-3 | 5.72e-5 | 1.14 | post hoc, #342 |
| Z3 | 0.07497 | −2.6e-4 | 6.74e-5 | 3.6e-5 | 2.1e-3 | 5.82e-5 | 1.16 | post hoc, #342 |

All nine are under-predicted.

## Controls and mutations

- **Planted (PLP, PLR, PLRD, PLF, PLS).** Eight synthetic runs in the stored formats (a pair locus with the planted ṙ_th(τ), slices every 0.5 in t whose static member is exact, perturbations of the difference (orthogonal to ∂ΔM/∂s_th) and of the sum with amplitudes
  set so that `fit_asym` itself returns the planted rms) go through `member_at`, `speed_at`, `fit_asym`, `member_M` and `rms_at`. Their γ₁ and ṙ_th at t_dep are read back to 5e-8; the frozen law is recovered to a factor of 1.00000
  and the fit recovers (c₁, c₂) to 2.2e-8; a law of another quantity is flagged at 6 of 8 and the frozen law × 1.6 at 8 of 8.
- **Mutations** (`python3 fitq_rms.py mutations --raw=<negative-mass-raw>`; output in the raw folder, `mutations_record.log`): the nine of the design's table plus two added after the read, each exits 1 and newly fires exactly its declared set on the runs of record.
  `plant_tau` (the planted locus's τ scaled by √2, so the speed read is not the planted one) fires PLP, PLR and PLRD; `interp_shift` (the interpolated rms read 0.5 after the departure) fires PH-RD320. Both were added because no design mutation fired PLRD or PH-RD320.
  The sets of the design were declared before #313 was read except for three checks added in stage 2: `first_row` also fires COR22, COR25 and RD313 (observed on the development run after the read, then declared).
  **A control was corrected:** PLRD's bar was written as an absolute error on the speed, which at speeds of 1e-4 to 3e-3 could not fire (`plant_tau` changed the speed by 29 % and PLRD stayed silent); it is now relative (1e-3). No result changed: PLRD passes at 5.2e-8. ACC-TRAIN, B0, BLIND, ACC-24, ACC-25, PH-#320 and PH-#342
  fail without a mutation, so no mutation can newly fire them; they show that they can fail by failing on the data.
- **Not a check of the physics.** The planted members test that the reader and the fit return what was planted, not that the stored state follows the form.

## What disagrees or was not as planned

1. **The in-sample acceptance fails before any blind read** (declared in the design): 17 of 21 within 1.5. The bar was not moved; TIN's bar of 2.0 and TLO's of 2.5 are descriptive bars set from the development spread and are not the issue's.
2. **FITQ is read two ways.** #305 and #313 read the largest rms among the slices within 0.5 of the departure (`rms_at`); #320's note prints the rms interpolated in t at the departure (6.4e-5, 3.6e-4, 4.7e-4, reproduced to 1.2e-2 by `np.interp`).
   `rms_at` gives 6.9e-5, 4.0e-4 and 7.4e-4 for the same members, 8 %, 12 % and 59 % larger. This note uses `rms_at` for every member. Against the interpolated reading the factors of T1–T3 are 1.80, 2.66, 2.28.
   The stored rms changes by up to a factor of 2 between adjacent slices (B0.1: 6.4e-6 and 3.1e-6), so the choice of reading is itself a spread of that size.
3. **#306's `settled_mass_fourth.py`** names a post hoc correlation "over X, Y, Z, T"; the design says it was not read. Its Z and T are #342's and #320's.
4. **B0 is outside the form** and is reported as a miss of the form, not as a pass at a floor chosen on it.
5. **The form's second term is a proxy.** S is the residual of M₊ + M₋; the field profile at departure (φ and its derivatives) is in the stored runs only for the throat locus, not for the member's slices, so the pulse remnant itself cannot be computed from them.

## Limits

D = 4, δ = 1e-8, h = 0.005 only; the member read at ε = 1e-3; thirty asymmetric members on eight routes; two parameters fitted on 21; the design chose among six listed forms (and about ten others in scratch) on those 21, so the in-sample factors are not a test;
the three blind members are one route; the window-maximum reading of the rms is two slices.

## Recommended tasks

1. *Test the mismatch-led form blind.* What: freeze the S-only reading (or a form that switches between the speed and the mismatch by a rule written first) on the 30, then predict the rms of a new route chosen by a rule fixed before it is run (for example (x_c, w) = (3.0, 2.0) or (6.0, 0.7)).
   Why: the added routes follow S where the training routes follow the speed; one route, three members, can say whether that is the pulse's position or chance. Acceptance (can fail): three members within 1.5 of the frozen form. Depends on: this note; new runs (#297's lane runner).
2. *Store the field state at the member's slices, then predict the remnant from it.* What: for Y1–Y3, T1–T3, X1 and W1 at h = 0.005 (no new tuning; p*ₕ is stored), rerun the pair's sweep to departure with the profile slices that carry φ, Φ± at the five radii
   (`save_run` has `prof` with `phi`, `php`, `phm`) and compute the energy of the normal pulse outside r_th at departure. Why: the part of the rms the speed does not carry (7e-5 to 7e-4 at Y and T) is not predicted by any quantity the stored members hold; the pulse is the
   candidate. Acceptance (can fail): the remnant is predicted within 1.5 at the eight members with a form frozen on four of them. Depends on: this note. Not analysis of stored runs only (a short rerun of the sweep, no chain).
3. *The time dependence of the remnant, from the stored rows.* What: the rms(t) series of the 31 stored members (slices every 0.5 from t ≈ 3 to past departure) against the time since the pulse centre reaches the throat (x_c/√2 up to the gauge). Why: X1's rms falls from 2.4e-4 at t = 12.5 to
   3.2e-5 at 13.5 while |ṙ_th| γ₁ changes by 20 %, so the remnant decays fast, and the routes differ in how long ago the pulse passed. Acceptance: a decay law fitted on route X and Y1–Y3 predicts T and Z within 1.5, or the failure is reported. Stored runs only.
4. *One reading of FITQ.* What: re-score the 31 members with the rms interpolated at t_dep (as #320 prints it) and with the window mean, with the form refitted on the 21 and frozen first. Why: the two readings differ by up to 59 % and adjacent slices by a factor of 2. Acceptance: say which reading the
   factor-1.5 criterion was meant for, or report both. Stored runs only.
5. *Ask whether 1.5 was the right bar.* FITQ is a pass/fail at 1e-4 (#283). The frozen form puts 24 of the 30 asymmetric members within 2, all 30 within 4, and 28 of 30 on the right side of 1e-4 (7 of the nine added; it misses Y2 and Y3, which it
   puts at 6.7e-5 and 8.3e-5 against 1.5e-4 and 2.3e-4). If the use is "which members exceed 1e-4", state that bar and test it blind; a factor of 1.5 on the value is a stronger claim than that use needs.

## Files

`fitq_rms.py` (commands `analyze`, `mutations`; `--mutate=`, `--baseline=`, `--raw=`), `fitq_rms_output.txt` (output of record, exit 1: ACC-TRAIN, BLIND and ACC-24 fail as declared), this note. Raw: negative-mass-raw `I319-negative-mass-sprite2`
(`README.md`, `DESIGN.md` (the design as saved before #313 was read), `dev/` (the scratch scripts, development logs and the first mutation runs), `analyze_record.log`, `mutations_record.log` and exit codes).

## Coordinator's review (#319)

Read: the saved design (raw `DESIGN.md`, 16:00:18 UTC, sha256 6859205b…, before `I313-mac` was added to the sprite's clone,
which the brief held back for that purpose), the results, the disclosures and the diff. The files are those the task names.

Rerun on the Mac (`~/Source/negative-mass/.venv/bin/python`, one thread, `nice -n 10`), on the full negative-mass-raw checkout,
into raw `I319-negative-mass-sprite2/mac_review` (`run_review.sh` there), 81 s:

- `analyze`: exit 1, the same 20 checks with the same verdicts (ACC-TRAIN, BLIND, ACC-24 gating; B0, ACC-25, PH-#320, PH-#342
  post hoc). The output equals the record except the raw path and two planted readings at roundoff (PLR 2.5e-8, PLRD 8.8e-8,
  against 2.2e-8 and 5.2e-8).
- `analyze --mutate=no_gamma`: the fire set equals the sprite's.

Remarks.
- The answer is negative and the blind held. The frozen form misses #313's members by 3.92, 2.24 and 2.81, and the in-sample
  failure (17 of 21 within 1.5) was declared in the design before the blind read.
- The form was chosen from about sixteen candidates by leave-one-out on the 21. The note says so; the in-sample factors are
  not a test.
- The speed-versus-mismatch split, where training routes follow |ṙ_th|γ₁ and the later routes the profile mismatch S, is post
  hoc and a lead only.
- FITQ is read two ways in the record: the window maximum (#305, #313, here) and the value interpolated at t_dep (#320). They
  differ by up to 59 %. This is reported and not ruled here; the follow-up fixes one reading.

Status: *numerical evidence*; the split is a *conjecture*.
