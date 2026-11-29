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
