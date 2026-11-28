#!/usr/bin/env python3
"""POST HOC (#285): the scatter of the settled-mass form's residual over the roundoff realizations, gating nothing.

    python3 settled_mass_rn_post.py --raw=I285-win --raw267=I267-mac

Written after settled_mass_rn_analysis.py's output was read. For each realization of both sets and #267's own run at
δ = 1e-11, 1e-12: y = M/r_th − M₀ and the residual y − P4, with P4 = aγ₁ + bγ₁² + c·ṙ_th at #295's frozen coefficients
(the fifteen's refit, as #343's CFG line prints them) and M₀ = 0.223086; r_th, γ₁ and the plateau as in the analysis,
ṙ_th by #267's `speed_at` at t_dep. #343 found e12 (δ = 1e-12, h = 0.005, the Mac) pulling the refits by about 1.2e-4; this
says how much of a residual at e12 the roundoff realizations alone move.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass_rn_analysis as an                     # noqa: E402
import settled_mass_member as smm                         # noqa: E402
sys.argv = sys_argv

A, B, C, M0 = 0.2296318924, 0.2834170383, 0.7657657062, 0.223086


def resid(base, h):
    q = an.read_group(base, h)
    loc = dict(np.load(os.path.join(base, "member", "locus.npz")))
    rd = smm.speed_at(loc, q["t_dep"])
    y = q["plat"] / q["r_th"] - M0
    return y, y - (A * q["g1"] + B * q["g1"] ** 2 + C * rd), rd


def main():
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
    an.b.set_family("G", 0.1)
    print("POST HOC, gates nothing: y = M/r_th - M0 and its residual from #295's frozen P4, per realization")
    print("  set        h      e   #267 residual   mean residual   sd (8)     min .. max            sd of y    sd of c*rdot")
    for st in ("runs", "runs_self"):
        for h in an.HS:
            for e in an.ES:
                r267 = resid(os.path.join(o["raw267"], "runs", "G_B0.1", f"h{h:g}", f"e{e}"), h)[1]
                v = [resid(os.path.join(o["raw"], st, f"n64_s{s}", "G_B0.1", f"h{h:g}", f"e{e}"), h) for s in an.SEEDS]
                ys, rs, rds = (np.array([w[i] for w in v]) for i in range(3))
                print(f"  {st:<10} {h:<6g} {e:<3} {r267:+.3e}      {rs.mean():+.3e}      {rs.std(ddof=1):.2e}   "
                      f"{rs.min():+.2e} .. {rs.max():+.2e}   {ys.std(ddof=1):.2e}   {C * rds.std(ddof=1):.2e}")


if __name__ == "__main__":
    main()
