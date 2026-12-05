#!/usr/bin/env python3
"""
#551 X-phi (README amendment 7): where does the zero of a variant D lie when the secant from the base root stalls?

For a star record (runs/star_<alpha>.json) and a variant of CP.VARIANTS: rings of radius 1e-8, 1e-7, 1e-6 about the base root until the winding of the variant's D is +1,
the order-0 phase fit of that ring as the estimate of the variant's zero, one re-centered verify ring at 1e-8 (winding +1, shift <= 1e-9, as the compass), then route 3's secant from the
estimate.  Reports the variant's root, its distance from the base root, and whether R2's spread clause (spread < |Re s| / 10) could hold.  A diagnostic: no class, no R2 value.

  python3 compact_polar_touch551_vzero.py --record=runs/star_1.1812_r3.json [--variant="phi_cut 1e-12"] [--control] [--mutate=conj] [--out=O]

--control (variant base) checks the code on a known answer: located, converged, last step <= 1e-10, root within 1e-12 of the base root; exit 1 when one fails.  --mutate=conj
conjugates D on every ring: the winding is -1, the zero is not located, and --control exits 1.
Status: numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar_touch551_cls as C  # noqa: E402

M, F, T, CP, K, np, say = C.M, C.F, C.T, C.CP, C.K, C.np, C.say
RADII = (1e-8, 1e-7, 1e-6)
BAR_VERIFY = 1e-9


def ring(D, z, r, conj):
    pts = K.ring(z, r, M.RING_K, 0.1)
    d = [D(x) for x in pts]
    d = [x.conjugate() for x in d] if conj else d
    f0 = K.fit(np.array(pts), np.array(d), z, 0, scale=r)
    return dict(r=r, wind=float(K.winding(d)), est=f0["z"], shift=float(abs(f0["z"] - z)), rms=float(f0["rms"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--record", required=True)
    ap.add_argument("--variant", default="phi_cut 1e-12")
    ap.add_argument("--control", action="store_true", help="variant base: the code must return the base root")
    ap.add_argument("--mutate", choices=("conj",))
    ap.add_argument("--out")
    a = ap.parse_args()
    if os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(C.RAW, "stars551", "snap")):
        ap.error(f"CP_SNAP must be {C.RAW}/stars551/snap; it is {CP.SNAP}")
    rec = json.load(open(a.record))
    al, zb = round(rec["alpha"], 4), C.cx(rec["root"]["s"])
    var = "base" if a.control else a.variant
    F.ensure_star(al)
    T.FOLLOW = F.follow_of(al)
    P, st, v = T.new_problem(rec["spec"], C.L, v=CP.VARIANTS[var])
    conj = a.mutate == "conj"
    t0 = time.time()
    rows, z, located = [], zb, False
    for r in RADII:
        g = ring(P.D, zb, r, conj)
        rows.append(dict(g, est=[g["est"].real, g["est"].imag]))
        say(f"  alpha_0 {al:.4f} variant {var}: ring r {r:.0e} about the base root: winding {g['wind']:+.4f}  order-0 estimate {g['est'].real:+.10e} {g['est'].imag:+.13e}i  "
            f"({time.time() - t0:.0f} s)")
        if abs(g["wind"] - 1) < 1e-9:
            z, located = g["est"], True
            break
    out = dict(alpha=al, variant=var, mutate=a.mutate, base=[zb.real, zb.imag], rings=rows, located=located)
    ok = located
    if located:
        g = ring(P.D, z, 1e-8, conj)
        vok = bool(abs(g["wind"] - 1) < 1e-9 and g["shift"] <= BAR_VERIFY)
        out["verify"] = dict(wind=g["wind"], shift=g["shift"], ok=vok)
        say(f"  verify ring about the estimate: winding {g['wind']:+.4f}  order-0 shift {g['shift']:.2e}  {'ok' if vok else 'FAIL'}  ({time.time() - t0:.0f} s)")
        ok = ok and vok
        if vok:
            C.use_route3(True)
            r = F.secant_fine(P, g["est"], None, 40, F.LIMIT)
            zv = complex(r["s"]) if r["s"] is not None else complex("nan")
            conv = bool(r["status"] == "converged" and r["last"] <= C.BAR_LAST)
            d = abs(zv - zb)
            out["secant"] = dict(status=r["status"], s=[zv.real, zv.imag], last=float(r["last"]), n=r["n"], converged=conv, dist_from_base=float(d),
                                 dRe=float(zv.real - zb.real), base_re=zb.real, spread_ok=bool(conv and d < abs(zb.real) / C.SIGN_FRAC))
            say(f"  route-3 secant from the estimate: {'converged' if conv else 'NOT converged (last step > %g)' % C.BAR_LAST}  s = {zv.real:+.12e} {zv.imag:+.14e}i  last step {r['last']:.1e}  evals {r['n']}  "
                f"distance from the base root {d:.2e}  (base Re s {zb.real:+.3e}; R2's spread clause needs < {abs(zb.real) / C.SIGN_FRAC:.1e}: {'met' if out['secant']['spread_ok'] else 'not met'})")
            ok = ok and conv
            if a.control:
                cok = bool(conv and d <= 1e-12)
                out["control_ok"] = cok
                say(f"{'PASS' if cok else 'FAIL'}  control (variant base): root within {1e-12:g} of the base root, last step <= {C.BAR_LAST:g}: distance {d:.2e}")
                ok = ok and cok
    elif a.control:
        say("FAIL  control: the zero of the base D was not located by the rings")
    out["seconds"] = time.time() - t0
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    if a.mutate:
        say(f"mutation {a.mutate}: control {'did not fire' if ok else 'FAILS (fired)'}")
    return 0 if (ok or not a.control) else 1


if __name__ == "__main__":
    sys.exit(main())
