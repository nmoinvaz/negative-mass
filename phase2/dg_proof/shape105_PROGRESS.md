# #105 progress (branch wip/i105-vhat-shape)

- 2026-12-16 22:14 UTC: shape105_proof.py: barrier quantity W > 0 on [5,6) and beyond 6, V^(r_s) = c^3(c+4)/216, V^ > 0 on (0,5] by Bernstein positivity; all checks pass, 5 mutations fire.
- 2026-12-16 22:21 UTC: shape105_sturm.py (exact counts l = 2..100, Descartes + sympy isolation + Sturm to l = 20) and shape105_limit.py (rho_low = 6.168809367332..., certified bracket, planted cases, rate K/c for l >= 562) added; outputs pending.
- 2026-12-16 22:27 UTC: shape105.md (Theorem 4 proof, Theorem 4L, proposed RESULTS.md text), sturm output (all l = 2..100 pass), mutation driver; limit output being regenerated.
- 2026-12-16 22:40 UTC: limit output regenerated (rate 12241/c for l >= 562), all 12 mutations fire; closing comment next.
- 2026-12-16 22:40 UTC: closing comment posted (issuecomment-7788137800), issue left open; work done at c3ec236.
