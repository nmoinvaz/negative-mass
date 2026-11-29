# Family G's settled mass against δ and the stall member's radius at departure, D = 5 and 6 (#298)

Code: [settled_mass_delta_d56.py](settled_mass_delta_d56.py), a thin driver that imports #246's `settled_mass_d56.py` (and through it #41's `settled_mass.py`,
#253's `settled_mass_g.py`, #40's `threshold.py`, #39's `dn.py`), #266's `settled_mass_b.py`, #267's `settled_mass_member.py`, #225's `throat_locus.py` and
#255's `throat_drift.py` unchanged. Output of record: [settled_mass_delta_d56_output.txt](settled_mass_delta_d56_output.txt)
(`python3 settled_mass_delta_d56.py analyze --root=<negative-mass-raw>/I298-dh610/runs --pstar=<negative-mass-raw>/I298-dh610/runs/pstar`, exit 1: 7 gating checks fail, listed
below) and [settled_mass_delta_d56_planted_output.txt](settled_mass_delta_d56_planted_output.txt) (`planted`, exit 0). Raw output, with the criteria written before the runs of
record (README at 25026f33, code 0e2a8ae; runs of record, analyses, mutations and figure at the commit named on the issue): negative-mass-raw `I298-dh610` (`README.md`, `runs/`,
`mut/`, `dev/`, `posts/`, `scripts/`, `figures/`). Status words as in AGENTS.md: every mass and member parameter below is *numerical evidence*; what is not shown is marked
*conjecture*. No sentence here says a result is new. Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = n + 2, M = r^(n−1)/2 on the apparent
horizon (r₊ = 0), t = (x⁺ + x⁻)/√2.

![G's settled mass against the member's throat radius at departure, D = 5 and 6, and the member along the stall (#298)](settled_mass_delta_d56.svg)

The figure is drawn by `scripts/plot_settled_mass_delta_d56.py` in the raw folder (with its table `figures/settled_mass_delta_d56_table.txt`), from the runs of record.

## Answer

**M_settled is a single-valued, smooth function of the member's throat radius at departure over six δ (1e-6 to 1e-11), at D = 5 and 6. It is not proportional to the member's scale
r_th^(n−1), and a quadratic in r_th^(n−1) describes it to the declared bar at D = 6 (by 2 %) and not at D = 5 (by a factor 1.4).** The member at departure does not agree at
two h to the declared 1e-4 relative: r_th differs by 0.8e-4 to 1.5e-4 at D = 5 and by about 1e-3 at D = 6 (second order in h, orders 2.0 to 2.3). From δ = 1e-6 to 1e-11 the throat
radius at departure rises from 1.0815 a to 1.2698 a (D = 5) and from 1.288 a to 2.018 a (D = 6), and the settled mass from 0.2350 a² to 0.3150 a² and from 0.5674 a³ to 1.4624 a³
(finest h). The pair's mean throat radius is the same curve in time for every δ (to 1e-7), so δ only sets when the data leave it.

| acceptance (issue #298) | verdict | numbers |
|---|---|---|
| M_settled is one function of the member's radius at departure for six δ, or the failure with the residuals | **single valued: met** (FUNC-a, both D, both h); **on one quadratic in r_th^(n−1): met at D = 6, not met at D = 5** (FUNC-b); **proportional to r_th^(n−1): not met** (PROP) | FUNC-b residual 4.45e-4 against its bar 3.24e-4 (D = 5), 4.64e-3 against 4.73e-3 (D = 6); the bar is 2 × the largest h difference of M (1.62e-4, 2.37e-3). M / r_th^(n−1) varies by 3.0 % (D = 5, 0.1954 to 0.2015) and 40 % (D = 6, 0.1779 to 0.2655) over the six δ |
| the member at departure agrees at two h to 1e-4 relative | **not met** (HST-r, HST-g, both D) | r_th: 0.8e-4 to 1.5e-4 (D = 5), 0.8e-3 to 1.2e-3 (D = 6); γ₁: 1.7e-5 to 1.1e-4 (D = 5), 1.1e-3 to 2.4e-3 (D = 6) |
| each check has a `--mutate=` whose effect is computed before it is declared | **met** | 20 mutations, 40 mutated runs match their declared sets on the record (below) |
| planted truth first | **met** | #246's exact Tangherlini through the chain at D = 5, 6, G-like and wide W-like cases: errors at the finest h 3.4e-6 to 7.0e-6, orders 1.92 to 2.08 |

Controls: 22 analysis checks, 6 of them post hoc: of the 16 gating checks 9 pass and 7 fail (HST-r-5, HST-g-5, HST-r-6, HST-g-6, FUNC-b-5, PROP-5, PROP-6), the 2 post hoc ORD-ph fail; 11 planted
checks pass. The failures were in the development set as the README says; no bar was moved.

## What was run

- G at B = 0.1, D = 5, 6, #246's finest two h for the relation (D = 5: 0.00354, 0.00177; D = 6: 0.0025, 0.00125) and its coarsest (0.00707; 0.005) for the order in h only,
  each with #246's own p*ₕ (D = 6, h = 0.00125: the one #246 bisected). δ = 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11: at least 10 times the roundoff floor of p*ₕ (#227). The coordinator's
  first list had 1e-4 instead of 1e-7; **1e-4 has no stall** (t_dep sits at the reading's floor t = 6.0; D = 5: M = 0.2116, D = 6: 0.3625 at the finest h, the member not defined) and
  was replaced (ruling 2026-11-28; the 1e-4 runs of pass 1 are a development record, `dev/pass1`).
- The chain: #246's `job_cmd` unchanged (K = 28, e^{−f} = 4.0e8, M = plateau mean of M_AH over the last 1.0 of x⁺), dxp = 14, **except D = 6, δ = 1e-11 with dxp = 18**
  (dxp = 14 ends it at "columns exhausted", e^{−f} = 3.4e8). Control: at D = 6, h = 0.0025, δ = 1e-8 (both reach the limit) dxp = 18 gives all 15 arrays of the chain bit for bit
  equal; at δ = 1e-11 the dxp = 14 series is a bit-identical prefix of the dxp = 18 one at both h.
- The member: #266's pair p*ₕ ∓ δ through `throat_locus.sweep` at ND = 3, 4 (slices every 0.5 in t), #267's departure (t_dep: the pair's odd part reaches 1e-3 of r_th) and
  `member_at` (r_th is the minimum of r on the slice, γ₁ from #225's fit of M(r) on the two sides of the pair's mean profile), the throat's speed dr_th/dτ as #255.
  The reading reproduces #267's printed D = 4 values (δ = 1e-8, h = 0.01) to half a unit of the last digit.
- 72 jobs of record (36 chains, 36 pairs), all rc 0, four lanes at nice 10, one D = 6, h = 0.00125 chain at a time. Chain: 7 s (D = 5, h = 0.0071) to 500 s (D = 6, h = 0.00125),
  0.4 to 15.1 GB; pair: 18 s to 864 s, 0.2 to 0.4 GB. They equal the development set's bit for bit (chains 36 of 36, pairs 36 of 36; the D = 6, δ = 1e-11 chains differ in dxp).
  The chain at δ = 1e-8 and 1e-6 equals #246's bit for bit at all three h and both D (REP).

## The member at departure and the settled mass (finest h)

h = 0.00177 (D = 5) and 0.00125 (D = 6); M the plateau mean over the last 1.0 of x⁺; ṙ = dr_th/dτ of the pair's mean at t_dep; rms the static member's fit residual of M(r)
(γ₁ comes from that fit); the exponent is d ln M / d ln r_th from the row above.

| D | δ | t_dep | r_th | γ₁ | ṙ_th | rms | M | M / r_th^(n−1) | exponent |
|---|---|---|---|---|---|---|---|---|---|
| 5 | 1e-6 | 7.626 | 1.08149 | 0.1498 | +0.0180 | 2.8e-2 | 0.234978 | 0.2009 | |
| 5 | 1e-7 | 9.173 | 1.11147 | 0.1724 | +0.0221 | 3.8e-3 | 0.248864 | 0.2015 | 2.10 |
| 5 | 1e-8 | 10.760 | 1.14676 | 0.1665 | +0.0241 | 3.0e-3 | 0.263924 | 0.2007 | 1.88 |
| 5 | 1e-9 | 12.396 | 1.18554 | 0.1565 | +0.0251 | 3.3e-3 | 0.280060 | 0.1993 | 1.78 |
| 5 | 1e-10 | 14.084 | 1.22673 | 0.1465 | +0.0255 | 3.5e-3 | 0.297161 | 0.1975 | 1.74 |
| 5 | 1e-11 | 15.833 | 1.26975 | 0.1369 | +0.0255 | 3.6e-3 | 0.315042 | 0.1954 | 1.70 |
| 6 | 1e-6 | 7.256 | 1.28811 | 0.2654 | +0.0933 | 6.8e-2 | 0.567448 | 0.2655 | |
| 6 | 1e-7 | 8.943 | 1.42884 | 0.2305 | +0.0913 | 7.8e-2 | 0.703889 | 0.2413 | 2.08 |
| 6 | 1e-8 | 10.784 | 1.57648 | 0.2026 | +0.0839 | 3.5e-2 | 0.862180 | 0.2201 | 2.06 |
| 6 | 1e-9 | 12.786 | 1.72458 | 0.1620 | +0.0760 | 3.1e-2 | 1.041861 | 0.2031 | 2.11 |
| 6 | 1e-10 | 14.946 | 1.87038 | 0.1275 | +0.0688 | 2.9e-2 | 1.240414 | 0.1896 | 2.15 |
| 6 | 1e-11 | 17.355 | 2.01832 | 0.1021 | +0.0621 | 2.7e-2 | 1.462421 | 0.1779 | 2.16 |

- **The member trajectory does not depend on δ.** The pair's mean r_th(t) at t = 9, 10, 11 agrees over every δ whose odd part is below 3e-4 to 1.9e-7 or better (TRAJ-ph, bar 2e-5,
  both D, both h). So M(δ) = F(t_dep(δ)) with t_dep rising by 1.64, 1.69, 1.75 per decade (D = 5, from 1e-8) and 2.00, 2.16, 2.41 (D = 6; ln 10 divided by the unstable mode's rate
  is 2.0 at D = 4), and, because r_th(t) is monotone at departure, M is a function of r_th(dep). That is why FUNC-a holds; the declared quadratic (FUNC-b) is the test with content.
- **The speed at departure** tends to the constant #255 measured at D = 5 (+0.0255 against ṙ∞ = 0.026) and falls from 0.093 to 0.062 at D = 6, where the radius reaches 2.0 a
  (the r = 2 level of #228's locus events is crossed during the stall).
- **The member is not static.** The static member's fit leaves rms 3.0e-3 to 3.8e-3 (D = 5, δ ≤ 1e-7) and 2.7e-2 to 7.8e-2 (D = 6), against 1e-5 to 6e-5 at D = 4 (#267): γ₁ is the
  parameter of a fit that does not describe the state, and r_th (the minimum of r) is the clean reading. γ₁ is not monotone in δ at D = 5 (maximum 0.172 at 1e-7).
- **Not proportional.** M / r_th^(n−1) is 0.2009, 0.2015, 0.2007, 0.1993, 0.1975, 0.1954 at D = 5 and 0.2655 to 0.1779 at D = 6; the exponent d ln M / d ln r_th is 1.70 to 2.10 (n − 1 = 2)
  and 2.06 to 2.16 (n − 1 = 3). M rises with r_th more slowly than the member's scale at D = 6, where γ₁ falls from 0.265 to 0.102.
- **The quadratic.** M = c₀ + c₁ x + c₂ x², x = r_th^(n−1), through both h: residual 4.45e-4 (D = 5, c = −0.0713, 0.3219, −0.0511) and 4.64e-3 (D = 6, c = 0.1940, 0.1840, −0.0036). The
  leave-one-δ-out errors (post hoc) are 2.6e-4 to 5.6e-4 and 3.3e-3 to 8.1e-3. Through the Richardson values of r_th and M (second order, two finest h) the quadratic leaves 4.27e-4 and
  3.48e-3: the misfit is not the h difference. The extrapolated M at δ = 1e-8 (0.26395, 0.86286) is #246's three-h Richardson value (0.263951, 0.862862).
- **Post hoc, not a test** (6 points, the form of #266 and #283): M / r_th^(n−1) − M_S = a γ₁ + b γ₁² (M_S = S's settled mass at δ = 1e-8, same h) leaves 2.3e-3 (D = 5) and 8.0e-3
  (D = 6); with the speed c ṙ_th it leaves 3.2e-4 and 2.8e-3 (coefficients (0.676, −1.748, −0.389) at D = 5; the D = 6 coefficients change sign, (−0.609, 2.132, 1.789): the six points
  do not fix three parameters there). A description, as at D = 4.

## Resolution in h

- **HST fails** (declared, not moved): r_th at the two h differs by 8.1e-5 (δ = 1e-11) to 1.5e-4 (1e-9) at D = 5 and 7.8e-4 to 1.2e-3 at D = 6; γ₁ by 1.7e-5 to 1.1e-4 and 1.1e-3 to 2.4e-3.
- **The differences are truncation.** With the coarsest h of #246 the observed order in h of r_th(dep) is 1.98 to 2.02 and of M 1.99 to 2.06 at D = 5 for δ = 1e-6 to 1e-9, and 2.08 to 2.15 (r_th),
  2.10 to 2.21 (M) at D = 6 for the same δ (ORD-ph). At δ = 1e-10, 1e-11 the orders leave the band (D = 5: r_th 2.31, 3.33, M 2.95, 1.75; D = 6: M 3.77, 2.99): the roundoff of p*ₕ and of the
  pair enters (p*ₕ at D = 5, h = 0.0071 has hi − lo = 2.9e-12, 29 % of δ = 1e-11). The finest-h reading differs from its Richardson value by up to 5.1e-5 (D = 5) and 4.0e-4 (D = 6) in
  r_th (relative) and 5.4e-5 and 7.9e-4 in M. At D = 5 the finest h is inside the declared 1e-4 of the Richardson value; at D = 6 it is not.
- The roundoff scatter of M is #246's (0.003 to 0.12 of the h difference), not remeasured.

## Planted cases and mutations

- **Planted** (`planted`, all pass): PT0, PT1 (#246's exact Tangherlini through the chain, four h, G-like cases λ = 0.73, 1.19 and W-like λ = 0.79 (D = 5), 1.43 (D = 6) at the horizon radius
  and stretching of the δ = 1e-11 runs, where M is largest: 0.31, 1.46): errors at the finest h 3.4e-6, 3.3e-6 (D = 5), 5.8e-6, 7.0e-6 (D = 6), bars 8e-5 to 4.4e-4; FLX; PMEM (planted static
  members of r_th 1.0 to 2.0 and γ₁ 0 to 0.3 recovered to 7e-7 in γ₁ and 7e-14 in r_th; the numerical static member stands in for GGS09a's D = 4 closed form, so the ODE is shared with the fit);
  PDEP (planted growing pair, 2e-7); PFUN, PHST, PPROP (the function, two-h and proportionality tests pass and fail where they should).
- **Mutations** (20; each effect computed on the development set before the declaration, then matched on the record: 40 of 40 mutated runs, plus the baseline). `e_swap` fires FUNC-a-5, -6
  and FUNC-b-6, `n_exp` and `eps_dep` FUNC-b-6, `t_floor` SIX, `short_limit` SETT, `rep_shift` REP, `rc_fake` RUNS, `pmem_sign` PMEM, `dep_eps` PDEP, `fa_nosign` PFUN, `flux_sign` FLX,
  `mass_exponent` PT1-5G, `tang_kappa` PT0 and PT1-5G, `hst_loose` PHST, `prop_loose` PPROP, `func_loose` PFUN. `h_off`, `g_off`, `prop_exp` and `rth_side` change no verdict: HST and PROP
  already fail without a mutation, and the collapse side's own throat radius gives the same gating verdicts. The loosened bars show that HST, PROP and FUNC-b-5 can stop failing.

## Disagreements and checks that did not pass

1. **HST** fails at both D (above); **FUNC-b-5** misses its bar by a factor 1.4; **PROP** fails by design of the question (3.0 %, 40 % against 0.5 %); **ORD-ph** fails at δ ≤ 1e-10 (roundoff).
2. **The first effect declared for `rth_side` was wrong.** The mutated analysis stopped at the post hoc relation (the collapse-side reading had no speed: a failed least-squares fit), in
   development and on the record, and the table read the checks printed before the stop; the stop also hid ORD-ph from the "effect". Fixed in 5d0e911 (the reading gets its speed and fit rms); the
   effect recomputed on the development set and the record: no gating verdict changes. The README's table was written from the stopped run and is corrected here.
3. **Report-only code after the declaration** (5d0e911): the Richardson block (printed, no check) and the `rth_side` fix. No check, bar, window or other mutation changed; the analysis of record is
   rerun with it (`runs/analysis_record_2.log`; `analysis_record_1.log` from 0e2a8ae has the same verdict lines).
4. **1e-4 replaced by 1e-7** (no stall at 1e-4), **dxp = 18 at D = 6, δ = 1e-11** (the chain ends at 84 % of the limit with 14), both by the coordinator's ruling and recorded in the README.
5. **Memory.** Two OOM kills on dh610 during the task (14:13 and 16:36 on 2026-11-28), both another project's processes (a rustc of 33 GB; a python of 26.8 GB), none of mine; recorded on the issue with
   the journal lines (`posts/02_oom.md`, `posts/05_oom2.md`). The D = 6, h = 0.00125 chains peak at 15.1 GB.

## Stale or conflicting text found (none edited)

- `settled_mass_d56.md`, "G against S per D, and the dependence on δ": "*Conjecture, not tested here:* the settled mass follows the stall member's size at departure" and Recommended task 1 (this issue).
- `critical_ghost.md` §1.3, "Update from #246": "That G's mass follows the stall member's size at departure is a *conjecture* at D = 5, 6."
- Paper V (`paper/5-ellis-threshold/main.tex`), the limits bullet "The threshold mass is finite and non-universal": it says no limit as δ → 0 is seen and quotes the D = 4 member; the D = 5, 6 sentence about the
  gap (0.118a², 0.755a³) has no statement about the member.

## Proposed text (for the coordinator; none applied)

**`settled_mass_d56.md`**, the conjecture sentence: replace by "*Tested in #298* (`settled_mass_delta_d56.md`): at δ = 1e-6 to 1e-11 G's settled mass is a single-valued, smooth function of the stall
member's throat radius at departure (0.2350 a² to 0.3150 a² as r_th goes from 1.0815 a to 1.2698 a at D = 5; 0.5674 a³ to 1.4624 a³ from 1.288 a to 2.018 a at D = 6), not proportional to r_th^(n−1)."
and mark Recommended task 1 "done in #298".

**`critical_ghost.md` §1.3**, after "Update from #246" (replacing its last bullet):

> *Update from #298* (`wormhole_evolution/settled_mass_delta_d56.md`; *numerical evidence*). Family G at D = 5 and 6, δ = 1e-6 to 1e-11, two h each (#246's chain; #267's pair and departure reading carried to D = 5, 6).
> The member the data stall near is one curve in time, the same for every δ (to 1e-7): its throat radius at departure rises from 1.08 a to 1.27 a at D = 5 and from 1.29 a to 2.02 a at D = 6 as δ falls from 1e-6 to 1e-11, at a
> throat speed that tends to 0.0255 (D = 5, as in #255) and falls from 0.093 to 0.062 (D = 6). The settled mass is a single-valued, smooth function of that radius (0.235 a² to 0.315 a² and 0.567 a³ to 1.462 a³) and is
> not proportional to r_th^(n−1): M / r_th^(n−1) varies by 3 % (D = 5) and 40 % (D = 6). The static member's fit leaves 3e-3 (D = 5) and 3e-2 (D = 6): the stall member drifts and γ₁ is not a good label. The two h differ in r_th at
> departure by 1.5e-4 (D = 5) and 1.2e-3 (D = 6), second order in h.

**Paper V**, the limits bullet on the threshold mass, after "$0.755a^{3}$ in $D=4$, $5$ and $6$.":

```latex
In $D=5$ and $6$ the settled mass of the one-sided family follows the throat radius of the member it leaves at departure as a single-valued, smooth function over $\delta=10^{-6}$ to $10^{-11}$
($0.235a^{2}$ to $0.315a^{2}$ and $0.567a^{3}$ to $1.462a^{3}$ as $r_{\rm th}$ goes from $1.08a$ to $1.27a$ and from $1.29a$ to $2.02a$), but it is not proportional to $r_{\rm th}^{D-3}$
(\texttt{notes/wormhole\_evolution/settled\_mass\_delta\_d56.md}).
```

`paper_numbers.py` would check 0.234978, 0.315042, 0.567448, 1.462421 and the radii 1.08149, 1.26975, 1.28811, 2.01832 from `settled_mass_delta_d56_output.txt`.

## Limits

- G at B = 0.1 only, δ = 1e-6 to 1e-11 (the stall's regime; 1e-4 has none), two h for the relation and a third for the order only; M at e^{−f} = 4.0e8 on the apparent horizon (no event horizon, no I⁺).
- "One function" rests on six δ along one curve in time: r_th(dep) is monotone in δ, so a single-valued M follows from the trajectory's δ independence; the quadratic's form is a declared
  choice (three parameters), not a derived law. No second family or route was run at D = 5, 6, so whether M depends on the member through r_th alone or through (r_th, γ₁, ṙ_th) is not separated here.
- The member is read at ε = 1e-3 as #267; at δ = 1e-6, 1e-7 it is read while the pulses are still leaving (fit rms 3e-2 to 8e-2 at D = 6). γ₁ comes from a static fit that does not describe the state.
- The error bars are kept apart: h terms are differences between two resolutions of this code (second order; the finest-h reading is within 5e-5 (D = 5) and 4e-4 (D = 6) of its Richardson value in r_th),
  the roundoff scatter is #246's, a δ term is physical. The planted members share the static-member ODE with the fit.
- All runs are on one machine (dh610); the member reading's D = 4 control against #267's Mac run agrees to 1.7e-6 in t_dep and 4e-9 in r_th.

## Recommended tasks

1. *A second route at D = 5, 6, blind* (#283 at D = 4). What: vary the normal pulse's width or centre at tuned amplitude so that r_th, γ₁ and ṙ_th at departure separate, with p*ₕ per route, at δ = 1e-8, the two finest h.
   Why: here B and δ trace one curve, so M(r_th) alone cannot be told from M(r_th, γ₁, ṙ_th). Acceptance (can fail): the three-parameter relation refitted on this note's points predicts every new member within 3 × the h difference of M.
   Depends on: this note, #283.
2. *The stall member as a drifting state.* What: fit the departure state with a throat that moves (r_th, ṙ_th, the lapse's gradient) instead of the static family, at D = 5, 6. Why: the static fit leaves 3e-3 and 3e-2. Acceptance: the fit residual
   at departure ≤ 1e-4 at both D, or the failure is reported. Depends on: this note, #255.
3. *The finest-h member at D = 6.* What: h/2 of the finest h (and its p*ₕ) for r_th(dep) at δ = 1e-8. Why: HST fails by 12 times at D = 6 with orders 2.1 and the finest reading is 4e-4 from its Richardson value. Acceptance: the observed order at
   three h and the h → 0 value stated; the two finest h agree to 1e-4. Depends on: #300 (the floor at finer h).
4. *δ = 1e-12 and below.* What: the pair and chain at δ = 1e-12, 1e-13 with the pair's odd part projected out (new method code, a ruling needed). Why: M rises by 0.22 per decade at D = 6 (r_th = 2.02 a at 1e-11) and no limit is seen; the pair is at the
   roundoff floor of p*ₕ (1e-12 at D = 6). Acceptance: r_th(dep) and M at 1e-12 against the quadratic's extrapolation within its leave-one-out error. Depends on: this note, #227.

## Files

`settled_mass_delta_d56.py` (commands `pstar`, `job`, `member`, `read`, `planted`, `analyze`; `--mutate=NAME`, 20 mutations), `settled_mass_delta_d56_output.txt`, `settled_mass_delta_d56_planted_output.txt`, `settled_mass_delta_d56.svg`, this note;
raw `negative-mass-raw/I298-dh610` (`README.md`: the declaration and its corrections; `runs/`: p*ₕ copies, the 72 jobs, `analysis_record_{1,2}.log`, `planted/`, `cmp_rec_dev.log`; `mut/`: the 42 mutated analyses and
planted runs of record and their table; `dev/`: the pilot, pass 1 and 1b, the controls, the development mutations; `posts/`: the issue posts; `scripts/`: lane scripts and queues, `mutlane.sh`, `mut_table.py`, `plot_settled_mass_delta_d56.py`
with the vendored `data_graphs.py`; `figures/`).
