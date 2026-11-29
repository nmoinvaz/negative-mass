# The order in h of G's settled mass at #387's restart members (#399)

Script `settled_mass_restart_order.py` (coordinator), output of record `settled_mass_restart_order_output.txt`. Runs on surface-laptop-4,
raw `I399-win` (0691edbb): at h = 0.0025, #267's p*ₕ (hi − lo 5.68e-15) and member, then #284's restart and #387's member chain at
t_dep = 26 and 38; at h = 0.02 the same restart from #267's stored member. Code main b0e25b3 (`SETTLED_I267`, Windows stubs). The
h = 0.01 and 0.005 members are #387's (`I387-mac`). Criteria declared in `I399-win`'s README before the runs.

**From h = 0.01 down the settled mass at the restart members is converged to roundoff: the two finest differences of the plateau are
4.8e-6, 2.2e-6 (t_dep = 26) and 1.1e-6, 2.7e-6 (t_dep = 38), all below #253's roundoff scatter 6.6e-6, so ORDER passes by its second
branch and no order is read (the finest three give 1.10 and −1.24). h = 0.02 is far from that: 6.6e-5 above h = 0.01 at both members.**

| t_dep | h = 0.02 | 0.01 | 0.005 | 0.0025 | Richardson (0.005, 0.0025) |
|---|---|---|---|---|---|
| 26 | 0.2390757534 | 0.2390093622 | 0.2390045843 | 0.2390023595 | 0.2390016179 |
| 38 | 0.2430843968 | 0.2430187003 | 0.2430175642 | 0.2430148837 | 0.2430139902 |

- RUNS met: every departure within 0.05 of its target (the largest offset 0.027, t_dep = 38 at h = 0.0025); fates (−1, +1) at both new h.
- #387's "h-difference 1.3e-5 at two h" is the M_end column (1.1e-5 and 6.9e-6 between 0.01 and 0.005); the plateau's is 4.8e-6 and 1.1e-6.
- The Richardson column assumes second order, which the data do not show; it is reported, not quoted.
- Cost at h = 0.0025 on the laptop: 12.6 min for p*ₕ, 31 min for the restart and the two members; peak 3.3 GiB.
