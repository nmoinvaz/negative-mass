# G's settled mass on the route (5.0, 1.0): is the form's residual a multiple of the throat speed? (#320)

Issue [#320](https://github.com/nmoinvaz/negative-mass/issues/320). D = 4, family G, δ = 1e-8. The route is #313's stored candidate
(x_c, w) = (5.0, 1.0): B = 0.05128, 0.09842, 0.1202 (Z1 to Z3), at leverage 0.17, 1.19, 1.85 in #295's design. Runs at h = 0.005
and 0.01 on the Windows laptop, with #297's lane runner. The analysis is the coordinator's. Status words as in AGENTS.md: every
number is **numerical evidence**.

- **Script.** [`settled_mass_route_speed.py`](settled_mass_route_speed.py) reads as #283 does; output
  [`settled_mass_route_speed_output.txt`](settled_mass_route_speed_output.txt), exit 1 because RANGE fails.
- **Raw.** negative-mass-raw `I320-win`: the README with the route, the brackets, the declared range and A1 (the analysis, dry-run
  first); `coordinator_record/`.

## Answer

**No.** The declared range was [−0.085, −0.040], from #305's route (−0.080) and #313's (−0.045). On this route (M − P4)/ṙ_th
falls below it at every member and grows in size with leverage:

| member | γ₁ | ṙ_th | leverage | M − P4 | (M − P4)/ṙ_th | FITQ |
|---|---|---|---|---|---|---|
| Z1 | 0.01197 | −8.77e-4 | 0.17 | +7.89e-5 | −0.090 | 6.4e-5 |
| Z2 | 0.04783 | −2.03e-3 | 1.19 | +2.47e-4 | −0.122 | 3.6e-4 |
| Z3 | 0.07491 | −1.55e-3 | 1.85 | +2.61e-4 | −0.168 | 4.7e-4 |

(h = 0.005; P4 is #295's frozen fit.)
- **The residual is not a multiple of the speed beyond the fitted c.** The ratio is −0.090 to −0.168 here, against −0.080 and
  −0.045 on the two earlier routes.
- **P4 misses every member by more than the bar of 6e-5**, by up to 2.6e-4 at the high-leverage ones.
- **FITQ exceeds its bar of 1e-4 at Z2 and Z3.** The state at departure there is not well described by a static member, as on
  #305's route, where FITQ also failed.

## Checks

| check | result |
|---|---|
| RUNS | six groups, hi − lo 7.0e-15, no stop, every chain at its limit |
| RANGE | **fails**: −0.090, −0.122, −0.168 at h = 0.005 (at h = 0.01: −0.100, −0.129, −0.174) |
| the member at two h | γ₁ within 1.3e-6, r_th within 1.8e-6, ṙ_th within 1e-7 |
| mutations | runs_tol fails RUNS; range_up leaves RANGE failing (the values are outside the declared range) |

SEP, #283's separation test against family B, is not computed (declared in the raw README).

## Proposed text (coordinator)

`critical_ghost.md` §1.3, after the update from #343: "*Update from #320* (`wormhole_evolution/settled_mass_route_speed.md`): on the
route (5.0, 1.0), at leverage up to 1.85, P4 misses by 7.9e-5 to 2.6e-4, and (M − P4)/ṙ_th is −0.090, −0.122, −0.168. That is
outside the declared [−0.085, −0.040] and grows with leverage, so the residual is not a fixed multiple of the speed."
