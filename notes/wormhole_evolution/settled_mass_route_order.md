# The order in h of G's member at the small-γ₁ route points W1 and C1 (#297)

Issue [#297](https://github.com/nmoinvaz/negative-mass/issues/297). D = 4, family G, δ = 1e-8; W1 = (B, x_c, w) = (0.07905, 3.0,
1.0) and C1 = (0.0393, 4.0, 0.5) of #283 ([`settled_mass_route.md`](settled_mass_route.md)). Runs at h = 0.02, 0.01, 0.005 and 0.0025
on the Windows laptop. The scripts and analysis are the coordinator's. Status words as in AGENTS.md: every number is **numerical
evidence**.

- **Scripts.**
  - [`settled_mass_route_jobs.py`](settled_mass_route_jobs.py): #283's driver per (point, h), unchanged.
  - [`settled_mass_route_order.py`](settled_mass_route_order.py): the analysis; output
    [`settled_mass_route_order_output.txt`](settled_mass_route_order_output.txt), exit 1 because ORDER fails.
- **Raw.** negative-mass-raw `I297-win`: the README with the method, the criteria, amendments A1 (C1's bracket at h = 0.02) and A2
  (the analysis, dry-run first); `coordinator_record/` holds the record and the mutations.

## Answer

**The member's readings at W1 and C1 are not in a second-order regime. Their h-differences are 1e-7 to 1e-6 and do not follow a power
of h; the settled mass is cleanly second order.**
- **The declared test fails.** W1's γ₁ has observed order 3.16 from h = 0.01, 0.005, 0.0025 (band [1.5, 2.5]).
- **γ₁ at W1 is not monotone.** From h = 0.02 to 0.0025 it moves by +6.9e-7, then +1.27e-6, then +1.4e-7, so the coarse triple has
  no order.
- **r_th and ṙ_th scatter at 5e-8.** Both are non-monotone at both points, at the level the reading resolves (profile slices
  0.5 apart in t).
- **C1's γ₁** moves by +1.1e-6, then −1.8e-7, then −6e-9.
- **The plateau M is second order:** orders 1.86 and 2.14 at W1, 2.42 and 2.13 at C1.

#283's HST failure at W1 (γ₁ differs by 1.1e-4 *relative* between h = 0.01 and 0.005, 1.3e-6 absolute) is this non-power-law
movement, not a coarse h.

**P3 does not move.** #283's P3 with the Richardson values (order 2 where the observed order is undefined) against the h = 0.005
values: W1 +1.01e-5 against +1.35e-5, C1 −6.0e-6 against −3.2e-6. The changes, 3.4e-6 and 2.9e-6, are a twentieth of the bar
(6e-5).

## Checks

| check | result |
|---|---|
| RUNS | 8 groups: hi − lo ≤ 8.7e-15, no stop, every chain at its limit (C1 at h = 0.02 after A1's wider bracket) |
| CTRL: the laptop's h = 0.01, 0.005 members against #283's (Mac) | γ₁ 1.3e-10, r_th 1.1e-8, ṙ_th 1.4e-8 (bars 2e-6, 1e-6, 1e-7) |
| PLANT | a pure h² series: order 2 and q0 exact; with an h³ term, order 2.011 |
| ORDER | **fails**: 3.16 |
| mutations | ctrl_pt fails CTRL, runs_tol fails RUNS, h_swap makes ORDER undefined (all on the record) |

## What this does not show

- Whether the readings' h-dependence is the reader's resolution or the solution's. The member is read between profile slices
  0.5 apart in t, and its r_th scatter, 5e-8, is of that size.
- Other members: W1 and C1 are the two points of smallest γ₁ (0.012).

## #380: the other four route points (W2, W3, C2, C3)

Issue [#380](https://github.com/nmoinvaz/negative-mass/issues/380). The same runs and reading at #283's points of γ₁ = 0.048 and
0.075, at the same four h (`settled_mass_route_order.py --set=380`, output
[`settled_mass_route_order_380_output.txt`](settled_mass_route_order_380_output.txt), exit 1 because PLAT fails; raw `I380-win`,
A1 for the analysis).

- **γ₁ is second order at these points.** Its orders are 1.74 to 2.35 from both triples at all four. So the non-power-law movement
  at W1 and C1 is a small-γ₁ effect.
- **r_th and ṙ_th** are mostly near 2. C2's r_th and ṙ_th and C3's r_th are not, with steps of 1e-8 to 6e-8.
- **The plateau fails the declared test (PLAT).** Its order from h = 0.01, 0.005, 0.0025 is 1.53, 0.88, 2.37, 2.80 at W2, W3, C2,
  C3 (band [1.5, 2.5]). From the coarser triple it is 2.65, 2.58, 2.63, 1.26. The finest step is 2e-6 to 3e-6 in M, the size of
  the plateau's roundoff scatter: #253 measured 6.6e-6 at h = 0.005, and #285 measured 1.3e-6 to 2.3e-6 at δ = 1e-11. So the
  plateau's h-dependence at the finest h is at the roundoff floor; the declared band does not hold there.
- **P3 with Richardson values** moves by at most 5e-6 (W2 +4.3e-5, W3 +6.8e-5, C2 −1.7e-5, C3 −2.6e-5). W3 stays beyond the bar,
  as in #283.

Checks: RUNS (16 groups, hi − lo 5.8e-15), CTRL (γ₁ 3.0e-9, r_th 1.9e-8, ṙ_th 2.3e-8 from #283) and PLANT pass. ctrl_pt fails
CTRL, runs_tol fails RUNS, and h_swap leaves PLAT failing.
