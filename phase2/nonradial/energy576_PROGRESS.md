# #576 progress (one line per push, UTC)

- 2026-12-17 01:50 UTC: branch started; energy576_tail.py written with its checks and bars declared (TP, RR, DF, SH; SP and
  IN reported); the toy plant TP passes (tau 9.02e-3 to 8.76e-3 equal to energy569_toy's closed form to 2e-11) and the
  kappa mutation fires; no star tail computed yet.  energy569_star_mirror.py rerun started.
- 2026-12-17 01:41 UTC: first star run: tau_E <= 9.0e-6 at all 21 modes (0.8 % unchanged); RR fails at 110l2n3, 130l4n4 and SH at 10 modes, as declared; CP and per-sideband IN added (report only) to find the causes; mutations kappa, flat, swap, noderiv fire; energy569_star_mirror.py rerun equals its stored output.
- 2026-12-17 01:46 UTC: energy569_identity.py gains C6 (Ha on both snapshots: M < 0, omega < 1, a >= 1.0157 beyond the edge) with massflip, wone, and lowreg for C2; energy569_toy.py gains stripE (T0) and fluxJ (T1); every mutation exits 1, nominal runs exit 0.
- 2026-12-17 01:49 UTC: energy569.md: hypothesis Ha, the G1 sentence, the update from #576 (tau_E table, RR and SH not met as worded with causes, the 110l2n3 discrepancy, proposed Paper II wording); raw logs pushed to negative-mass-raw I576-mac.
- 2026-12-17 01:50 UTC: note rewrapped and one decay rate rounded (two pushes); closing comment posted on #576, issue left open for review.
- 2026-12-17 01:50 UTC: correction: the first line's push was at 01:35 UTC, not 01:50 (time typed by hand).
