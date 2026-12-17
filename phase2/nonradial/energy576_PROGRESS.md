# #576 progress (one line per push, UTC)

- 2026-12-17 01:50 UTC: branch started; energy576_tail.py written with its checks and bars declared (TP, RR, DF, SH; SP and
  IN reported); the toy plant TP passes (tau 9.02e-3 to 8.76e-3 equal to energy569_toy's closed form to 2e-11) and the
  kappa mutation fires; no star tail computed yet.  energy569_star_mirror.py rerun started.
- 2026-12-17 01:41 UTC: first star run: tau_E <= 9.0e-6 at all 21 modes (0.8 % unchanged); RR fails at 110l2n3, 130l4n4 and SH at 10 modes, as declared; CP and per-sideband IN added (report only) to find the causes; mutations kappa, flat, swap, noderiv fire; energy569_star_mirror.py rerun equals its stored output.
