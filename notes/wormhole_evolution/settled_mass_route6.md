# Do V3 and #343's three frozen triples predict a route at leverage 0.4 to 1.0, blind? (#342)

Code: [settled_mass_route6.py](settled_mass_route6.py), a driver over #313's `settled_mass_route5.py` (the chain, the member and the inherited checks), #317's `settled_mass_blind.py` (V3's reading, offsets and
prediction) and #343's `settled_mass_refit24.py` (the refits over the 24 members), and through them #305's, #295's, #283's, #266's, #267's, #323's, #314's and #296's scripts, all imported unchanged.
Output of record: [settled_mass_route6_output.txt](settled_mass_route6_output.txt) (`python3 settled_mass_route6.py analyze --part=record --raw=<negative-mass-raw>/I342-mac --rn=<negative-mass-raw>/I342-mac/runs_rn`,
exit 1: 52 checks, 1 post hoc, **1 gating check fails: FITQ**, below). Post hoc: [settled_mass_route6_post.py](settled_mass_route6_post.py), [settled_mass_route6_post_output.txt](settled_mass_route6_post_output.txt).
Figure: [settled_mass_route6.svg](settled_mass_route6.svg), drawn by [settled_mass_route6_graph.py](settled_mass_route6_graph.py).
Raw output, with the route rule, the bars, the checks and the mutations written before the route was run, and the frozen file committed and pushed before any member of the route was evolved:
negative-mass-raw `I342-mac` (README stages 1, 1b, 2; `frozen_342.json` in commit f132e58c; `runs/`, `runs_rep/`, `runs_rn/`, `mut/`, `dev/`, `scripts/`).
Status words as in AGENTS.md: every number is *numerical evidence*; what is not shown is marked *conjecture*. No sentence here says a result is new.
Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, δ = 1e-8, M = r/2 on the apparent horizon, h = 0.005, M₀ = 0.223086.

![Frozen V3's miss against leverage at the twelve held-out members, and the four frozen predictors at Y and the new route (#342)](settled_mass_route6.svg)

## Answer

**Yes, at the declared bar, on this route. V3 (#317's fit, frozen over fourteen members) predicts the settled mass of the three members of a route of leverage 0.110, 0.530 and 0.760 in its design to +8.7e-6, +1.46e-5 and +9.6e-6
(bar 6e-5; the largest is 0.24 of the bar). #343's ALL (24 members) and ALL-without-e12 (23) triples predict them to at most 1.8e-5; the fifteen's P4 to +2.6e-5, +5.2e-5, +4.5e-5.**
The route is a Gaussian normal pulse of width 1.0 at centre 4.0 (family G, ghost pulse unchanged), B = 0.06225, 0.1196, 0.1463, γ₁ = 0.012, 0.048, 0.075. A rule written before it was applied selected it from the stored h = 0.02 tunings
(every leverage at most 1.0 in V3's design, the largest at least 0.4, the largest summed leverage, no route already used). Everything that predicts was committed and pushed first.

| acceptance (issue #342) | verdict | numbers |
|---|---|---|
| V3, the three triples and the route frozen in a committed and pushed file before any member of the route is evolved | **met** | raw commit f132e58c; GIT6 and ORDER6 pass (the route's 90 files are from 14:46 to 14:53, the commit from 13:56) |
| every new member within 6e-5 of V3's frozen prediction (ε = 1e-2), or the residuals reported with the leverage | **met** | M − V3 = +8.66e-6, +1.456e-5, +9.61e-6 at leverage 0.110, 0.530, 0.760; max 1.46e-5 |
| the same for each of #343's three frozen triples | **met** | ALL (24): −2.6e-6, −1.78e-5, −1.51e-5; ALL (23): −3.1e-7, −1.46e-5, −1.78e-5; fifteen's P4: +2.64e-5, +5.22e-5, +4.50e-5 |
| leverage 0.4 to 1.0 (the title; LEV6, my reading as for #313's LEVB) | **met** | 0.110, 0.530, 0.760 in V3's design at h = 0.005 (training maximum 0.415); in P4's design 0.109, 0.517, 0.712 |
| #314's PPRED planted data through the analysis code first | **met** | PPRED passes with #314's criterion unchanged; PL6_EXACT, PL6_A, PL6_C, PL6_OFF, PBAND6 and #313's eight planted cases pass (`dev/planted_1.log`, before the freeze) |
| each check has a `--mutate=` whose effect is computed before it is declared | **met, 55 of 56 match at the record** | 56 mutations declared from the development part; `rdot_nolapse` differs (below); FITQ fails without a mutation, so no mutation can newly fire it |

**FITQ fails, and the cause is not the new route.** #283's bar (the static-profile fit's rms at departure at most 1e-4) is checked by #313's code over every run it reads, and that set includes the reproduction of #305's X2 (REP5), whose rms is 1.5e-4.
The new members' rms are 3.2e-5, 6.5e-5, 6.7e-5, inside the bar. FITQ is inherited and not changed; the same set made it fail on Y in the development part.

Controls: 52 checks, 51 pass. #313's chain checks (BR, STL, EVT, RC5, RC4, RC8, RH, HST, TGT), the separation checks (SEPB, SEPW, SEPC, SEPN, SEPX and the new SEPY: every member differs from each earlier route's curve at the same γ₁ by more than
5 times its own h difference) and REP5 (#305's X2 reproduced bit for bit from its stored bracket) pass; so do FRZ6 (the frozen file equals the fits recomputed from the stored runs, V3 equals `I317-mac/frozen_v3.json` bit for bit),
REP317 and REP343 (the frozen coefficients equal #317's and #343's printed numbers to half a unit of the last digit), RDREF (the reader returns #343's REF reading bit for bit for all 24 stored members) and CONS6 (two code paths agree on the new runs).

## The route and the rule

The candidates were the stored h = 0.02 tunings of #295 and #305 (no new tuning, none run). The leverage was read from the stored runs at ε = 1e-2 with V3's frozen offsets subtracted: it equals the leverage at h = 0.005 to 1 % for N, X and Y
(`dev/cal_lev_h.1.log`), and a proxy from the ε = 1e-3 readings does not (0.054 to 10.7 for the same members), which is why the rule reads ε = 1e-2. Of the sixteen stored routes, six count:

| (x_c, w) | leverage at γ₁ = 0.012, 0.048, 0.075 (stored h = 0.02, ε = 1e-2, V3's design) | S | counts |
|---|---|---|---|
| **(4.0, 1.0)** | 0.111, 0.532, 0.763 | **1.406** | yes, selected |
| (3.5, 1.0) | 0.095, 0.371, 0.522 | 0.987 | yes |
| (4.5, 0.7) | 0.085, 0.333, 0.518 | 0.935 | yes |
| (2.5, 0.25), (2.5, 0.35), (3.0, 0.25) | largest 0.542, 0.488, 0.454 | 0.740, 0.681, 0.641 | yes |
| (4.5, 1.0), (5.0, 1.0) | largest 1.200, 1.942 | 2.119, 3.281 | no: above 1.0 |
| (3.5, 0.35), (4.0, 0.35), (4.0, 0.7) | largest 0.368, 0.343, 0.367 | | no: below 0.4 |

N, X and Y are the used routes; W, C, B and δ are not in these logs. **I expected this pick** (README stage 1: #313's P4-design table had it as the runner-up after Y; the V3 design gives nearly the same leverages). The leverage of the realized
members at h = 0.005 is 0.110, 0.530, 0.760.

**The route sits close to Y.** At each target Z and Y differ in γ₁ by 0.04 % to 0.9 % and in ṙ_th' by −3.1e-5, −3.2e-5, +7.9e-5 (post hoc output), in r_th by −0.003, −0.011, −0.014: the two routes are separated in r_th (SEPY passes) but
nearly the same point in the design (γ₁, γ₁², ṙ_th'). The stored h = 0.02 table gave this in advance (Y was the first choice of #313's rule, this the second); the rule has no condition against it.

## The three members and the result (h = 0.005)

| point | B | p*ₕ | γ₁ | r_th (1e-3) | ṙ_th (1e-3) | r_th', ṙ_th' (1e-2) | leverage (V3) | M | static-fit rms |
|---|---|---|---|---|---|---|---|---|---|
| Z1 | 0.06225 | 1.07198e-3 | 0.011990 | 0.996582 | −6.491e-4 | 0.995574, −4.200e-4 | 0.110 | 0.224639 | 3.2e-5 |
| Z2 | 0.1196 | 4.10282e-3 | 0.047964 | 0.994527 | −1.1778e-3 | 0.993179, −2.993e-4 | 0.530 | 0.232623 | 6.5e-5 |
| Z3 | 0.1463 | 6.32199e-3 | 0.074969 | 1.000871 | −2.567e-4 | 1.001801, +1.0866e-3 | 0.760 | 0.241953 | 6.7e-5 |

M − predicted, bar 6e-5, each predictor frozen before any of these was evolved (the figure's lower panel):

| predictor | reading | (a, b, c) | Z1 | Z2 | Z3 |
|---|---|---|---|---|---|
| V3 | ε = 1e-2, B = 0's offsets subtracted | 0.229606, 0.131549, 0.558734 | +8.66e-06 | +1.456e-05 | +9.61e-06 |
| ALL, 24 members | ε = 1e-3 | 0.229170, 0.297983, 0.715650 | −2.62e-06 | −1.776e-05 | −1.511e-05 |
| ALL, 23 (no e12) | ε = 1e-3 | 0.228490, 0.307208, 0.708696 | −3.14e-07 | −1.458e-05 | −1.778e-05 |
| the fifteen's P4 | ε = 1e-3 | 0.229632, 0.283417, 0.765766 | +2.64e-05 | +5.22e-05 | +4.50e-05 |

- **Not an error of the chain.** The chain's checks, first law, settlement, the stall and the bit-for-bit reproduction of #305's X2 pass.
- **h and roundoff.** M at h = 0.01 against 0.005 differs by 1.2e-5, 1.7e-5, 7.1e-6. V3's margins to the bar (5.1e-5, 4.5e-5, 5.0e-5) are 2.6 to 7 times that. **The fifteen's P4 at Z2 is a pass inside the h change:** margin 7.8e-6 against 1.7e-5, and
  +5.99e-5 at h = 0.01 (post hoc, at the bar), as at #313's Y2. The second realization (p*ₕ bisected from another bracket) changes M by −6.1e-7, +6.9e-7, −2.0e-6 and every residual by at most that.
- **The fits' own errors.** In-sample and leave-one-out: V3 2.05e-5 and 2.97e-5 (the largest residual here is 0.5 of the second); ALL (24) 9.93e-5 and 1.18e-4; ALL (23) 5.99e-5 and 8.82e-5; the fifteen's 5.51e-5 and 7.90e-5.

## What the twelve held-out members say (post hoc; descriptions)

V3's residual M − predicted and the leverage in V3's design (stored members of N, X, Y; Z from this issue):

| route | members | leverage | M − V3 |
|---|---|---|---|
| N (#295) | N1–N3 | 0.070, 0.189, 0.328 | +7e-8, −2.1e-6, −1.8e-6 |
| Y (#313) | Y1–Y3 | 0.099, 0.498, 0.777 | +3.2e-6, −5.8e-6, −3.0e-5 |
| Z (this issue) | Z1–Z3 | 0.110, 0.530, 0.760 | +8.7e-6, +1.46e-5, +9.6e-6 |
| X (#305) | X1–X3 | 0.294, 2.201, 3.502 | +3.35e-5, +7.32e-5, +7.73e-5 |

- **V3 holds at every member of N, Y and Z, to at most 3.0e-5, up to leverage 0.78 and speeds ṙ_th' from −4.2e-4 to +1.8e-3.** The members beyond the bar are X2 and X3 at leverage 2.2 and 3.5; X1, at leverage 0.29, is at 0.56 of the bar.
  So with these routes V3 starts to fail between leverage 0.78 and 2.2 and not below; #333 tests above 1. The Spearman correlation of |M − V3| with leverage over the twelve is +0.78 (ALL (24) +0.48, ALL (23) +0.40, the fifteen's +0.62):
  a description of twelve points on four routes; X1's miss at leverage 0.29 is larger than any of N, Y and Z.
- **The ALL triples are tested weakly here.** Y is among their 24 (23) fit members and Z lies within 1 % of Y in γ₁ and within 1.5e-4 of it in ṙ_th, so Z's leverage in their own designs is 0.04, 0.11, 0.17 (post hoc output), as Y's (0.04, 0.11, 0.17), against 0.03 to 0.46
  over N, X and Y. V3 and the fifteen's P4 were not fitted on Y; Z is outside their fit sets, at 0.11, 0.53, 0.76 in V3's design.
- **At the other ε** (V3's procedure, post hoc; ε was fixed at 1e-2 beforehand): the largest miss at Z is 4.0e-5, 3.0e-5, 2.2e-5, **1.46e-5**, 1.2e-5, 6.6e-5 at ε = 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2; at 5e-2 it is beyond the bar (Z2).
- **The form along the trajectory.** The frozen V3 prediction from a member's ε = 1e-3 reading (V3 refitted at 1e-3) and from its ε = 1e-2 reading differ by +1.3e-5, +2.6e-5, +1.5e-5 at Z, against at most 2.0e-5 over the fourteen and
  4.4e-5 to 1.04e-4 at X (#317): at Z it is 1.3 times the fourteen's largest and 0.25 to 0.6 of X's.
- **Refits including Z** (descriptions on points that include the tested ones): V3 over the fourteen and Z (17): (a, b, c) = (0.2296, 0.1347, 0.5520), in-sample 2.15e-5; over the fourteen, X and Z (20): (0.2292, 0.1468, 0.5288), 2.18e-5;
  over the fourteen, N, X, Y and Z (26): (0.2292, 0.1445, 0.5318), 4.67e-5. The coefficients that describe X and Z together are close to the fourteen's (c 0.529 against 0.559) and keep the 20 within 2.2e-5.

## Error bars (kept separate, not mixed)

| kind | what | size | what it is |
|---|---|---|---|
| value | plateau mean over the last 1.0 of x⁺, h = 0.005, δ = 1e-8 | table above | |
| h | \|plat(0.01) − plat(0.005)\| | 1.2e-5, 1.7e-5, 7.1e-6 (RH bar 5e-5) | difference between two resolutions of this code |
| roundoff realization | M from p*ₕ bisected along another path | ≤ 2.0e-6 | measured on these three points |
| the fits | in-sample and leave-one-out of each predictor over its fit set | 2.05e-5 / 2.97e-5 (V3); 9.93e-5 / 1.18e-4; 5.99e-5 / 8.82e-5; 5.51e-5 / 7.90e-5 | residual of a three-parameter form over the fit choices; not a confidence interval of the prediction |
| reading, definition | V3 refitted at other ε | 1.2e-5 to 6.6e-5 at Z | the definition of departure (post hoc) |

## Controls and mutations

52 checks (1 post hoc), 51 pass. Planted cases, run before the freeze (`dev/planted_1.log`) and again in every analysis: #314's PPRED through #343's code (coefficients 5.6e-15, planted miss 0, c × 0.8 misses 4.09e-4, the displaced point's
leave-one-out error 1.00e-4); PL6_EXACT (members following V3's form with B = 0's offsets, and each triple's form, return 2.8e-17 through the analysis's prediction function), PL6_A (a × 1.05: 8.6e-4 to 8.7e-4), PL6_C (c × 0.8: 1.1e-4 to 1.8e-4),
PL6_OFF (V3 with a 1.5 times larger offset: 1.1e-4), PBAND6, and #313's PMEM, PDEP, PTD, PFIT, PPRED4, PSEP3, PLEV, PBAND.
**On the runs of record, 55 of 56 mutations newly fire exactly their declared sets** (`mut/`, baseline `analyze_record.1.log`; the declared sets were computed on the development part, on the stored Y route, `dev/mut_b/`, before the route was run).
The one that differs, `rdot_nolapse`, was declared to fire PA24 and PN23 as well as FRZ, FRZ6 and PTD; at the record it fires FRZ, FRZ6 and PTD only. The two are outcome checks: Y's residuals under the ALL triples sit at 4.9e-5 and 5.3e-5, so
the mutated reading crosses the bar there, and Z's (1.8e-5) do not. Three mutations fire nothing, as in #313 (`fitq_scale`: FITQ fails at baseline; `lev_rdot`; `normal_drop`: RC4 cannot see the normal field).
The independence the issue asks for is limited: the predictors and the readings share #296's reading code and #266's, #267's member and speed readers by design; what the reproductions show is that this driver reaches #317's, #343's and #313's printed numbers through them.

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, δ = 1e-8, h = 0.005, V3 frozen over fourteen members predicts the settled mass of the three members of a route of leverage 0.11 to 0.76 in its design (a Gaussian normal pulse of width 1.0 at centre 4.0) to
  1.5e-5 at most, with the readings at ε = 1e-2. #343's ALL (24) and ALL (23) triples predict them to 1.8e-5, and the fifteen's P4 to 5.2e-5 (inside the bar, within the h change at one member).
- *Shown:* over N, Y and Z, nine members up to leverage 0.78 and speed ṙ_th' +1.8e-3, V3's largest residual is 3.0e-5; X2 and X3 (leverage 2.2, 3.5) are the only members beyond the bar, and X1 (0.29) is at 0.56 of it.
- *Not shown:* where between leverage 0.78 and 2.2 V3 starts to fail (#333); that the ALL triples hold on a route that is not near a member they were fitted on (Z is close to Y); that V3 holds on a route with a different speed at the same γ₁
  (Z's ṙ_th' is within 8e-5 of Y's); any ε but 1e-3 and 1e-2 as a prediction; h other than 0.005; δ ≠ 1e-8; D = 5, 6; other pulse kinds; the miss at X2, X3, which a refit over X and the new members describes (2.2e-5) and no frozen predictor predicts.
- The conclusion of #317 (V3 misses X2, X3 by 1.2 and 1.3 times the bar) stands: this route does not lie where V3 misses.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_second.md`, "Recommended tasks" 3 (predict a route at leverage 0.4 to 1.0 blind with the V3 fit): done here (met).
2. `settled_mass_refit24.md`, "What this says, and does not", *Not shown* ("a blind route at leverage 0.4 to 1.0 (#342)") and "Recommended tasks" 1 (freeze the 23- and 24-member triples before #342's route and predict it): done here; the 23-member triple (c = 0.709) predicts the new route to 1.8e-5.
3. `critical_ghost.md` §1.3, "Update from #343": "So three parameters cannot take X and e12 together; with e12 out they take X at the cost of c, and still do not predict it." stands; add the update below.
4. Paper V, the paragraph after the refit over all 24 members: add the sentence below.

## Proposed text (for the coordinator; none applied)

**`critical_ghost.md` §1.3**, after the "Update from #343" bullet:

> - *Update from #342* (`wormhole_evolution/settled_mass_route6.md`; *numerical evidence*):
>   - A route of leverage 0.11, 0.53, 0.76 in V3's design (the normal pulse of width 1.0 at centre 4.0, chosen by a rule from the stored tunings and run after the fits were frozen) is predicted to +8.7e-6, +1.46e-5, +9.6e-6 by V3 (fourteen members, ε = 1e-2),
>     to at most 1.8e-5 by #343's refits over the 24 and 23 members, and to +2.6e-5, +5.2e-5, +4.5e-5 by the fifteen's P4 (bar 6e-5).
>   - With #313's and #295's routes, V3's largest residual over nine members up to leverage 0.78 is 3.0e-5; the members beyond the bar are X2, X3 (leverage 2.2, 3.5). The new route lies within 1 % of #313's in γ₁ and within 8e-5 in ṙ_th', so the 24-member refits, which hold #313's, are tested weakly.

**Paper V**, after the sentence ending "... (`notes/wormhole_evolution/settled_mass_refit24.md`).":

> A route chosen for leverage between $0.4$ and $1.0$ in the design of the fit that skips the route of width $1.5$, the normal pulse of width $1.0$ at the centre $4.0$, was run after the coefficients were frozen. The form with the static member's second-order part subtracted,
> fitted to fourteen members, predicts its three members to $8.7\times10^{-6}$, $1.5\times10^{-5}$ and $9.6\times10^{-6}$, and the refits over $24$ and $23$ members to at most $1.8\times10^{-5}$ (bar $6\times10^{-5}$;
> \texttt{notes/wormhole\_evolution/settled\_mass\_route6.md}).

`paper_numbers.py` would check +8.66e-06, +1.456e-05, +9.61e-06 (V3), the three ALL (24) and the three ALL (23) residuals, and the three leverages from `settled_mass_route6_output.txt`.

## Limits

- D = 4, δ = 1e-8, family G with its ghost pulse unchanged, h = 0.01 and 0.005; one route (a Gaussian normal pulse, three points) that lies near #313's in the design; the coefficients are those frozen in #317, #343 and #295.
- The rule was applied to stored data and the leverage is that of the stored h = 0.02 members at ε = 1e-2 (equal to h = 0.005's to 1 % on the used routes); the pick was expected. The development part used the stored Y route as a stand-in and showed the four predictors inside the bar on Y
  before the route was run (README stage 2); that changed no bar, rule or check.
- The post hoc blocks (other ε, refits including Z, the form along the trajectory, the held-out table, the design description) use points that include the tested ones; they are descriptions. The settled mass is the plateau at e^{−f} = 1.57e6 on the apparent horizon.
- Defects, all mine and none changing a declared criterion: the first development pass of the mutations (`dev/mut_a`) was run before the planted checks and ORDER6 were added to the analysis, so it was rerun in full (`dev/mut_b`); `pfit_break` was added
  after it for PFIT (`dev/mut_c`); the first README stage 2 text was lost to a Python without numpy and rewritten (commit 2eb5e92e holds it); a merge of the raw repository conflicted in the generated `INDEX.md` and was resolved by regenerating it.

## Recommended tasks

1. *A route near the middle of the gap: leverage 1.0 to 2.2 in V3's design, blind.* What: freeze V3 and the two ALL triples again (this note's frozen file stands) and predict a route chosen by the same rule with the largest leverage between 1.0 and 2.2 (the stored scan lists (4.5, 1.0): 0.14, 0.78, 1.2 and (5.0, 1.0): 0.17, 1.17, 1.94); #333 asks for above 1,
   so run it as #333's route if it qualifies. Why: V3 holds to 0.78 and misses at 2.2; where it stops is the one thing this issue left open. Acceptance (can fail): each member within 6e-5 or the residuals reported with the leverage; a route not near a stored one by the post hoc description above. Depends on: this note, #333.
2. *A route far from Y in (γ₁, ṙ_th') at leverage 0.4 to 1.0.* What: a tuned route whose speed at the same γ₁ differs from Y's by at least 5e-4 (the stored candidates' ṙ_th' at γ₁ = 0.075 run from +3.4e-4 to +2.5e-3), chosen by a rule written first, predicted by the same four frozen predictors.
   Why: Z is within 8e-5 of Y, so the ALL triples were tested near a fitted member. Acceptance: as here, plus the leverage of each member in the ALL designs reported (a member with leverage above 0.2 in them). Needs new tunings. Depends on: this note.
3. *Why FITQ's set includes the reproduction run.* What: a one-line change of #313's check (not made here) so that FITQ gates the new members only and prints the reproduction point's rms beside; the reproduction point's rms (1.5e-4) is X2's and cannot depend on the route. Why: it fails every time the reproduction point is X2.
   Acceptance: the check on #313's own runs reports Y2, Y3 beyond 1e-4 and X2 apart. Dependencies: #313.

## Files

`settled_mass_route6.py` (commands `select`, `freeze`, `planted`, `tag`, `bracket`, `pstar`, `job`, `member`, `analyze`; `--part=dev|record`, `--mutate=`, `--baseline=`, `--rn=`), `settled_mass_route6_output.txt`, `settled_mass_route6_post.py`, `settled_mass_route6_post_output.txt`,
`settled_mass_route6_graph.py`, `settled_mass_route6.svg`, this note; raw `negative-mass-raw/I342-mac` (`README.md` stages 1, 1b, 2 and the results; `frozen_342.json`; `dev/` the calibration, selection, freeze, planted and development logs, `ana_dev1.log` to `ana_dev3.log`, `mut_a/` to `mut_c/`;
`runs/<tag>/h<h>/{pstar,chain,member,logs}` the six runs of record, `runs_rep/` the X2 reproduction, `runs_rn/runs/` the second realization, `analyze_record.1.log`, `mut/` the 56 mutations of record, `post_hoc_1.log`, `graph_*.log`, `jobs_*.txt`, `scripts/`).
