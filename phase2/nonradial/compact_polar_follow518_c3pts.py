"""
#518 C3 diagnosis, part 2 (information only, no check and no bar). c3diag found that neither integrator noise (X2) nor the second Taylor coefficient of arg h
(X4) explains the 0.32 deg residual of the stage-1 fit at the failing 1.25 attempt. This prints, for each of the 16 stored points of the rtol 1e-12 set of
`runs/c3diag.json`, the ring, the position, the distance to the planted p and the residual of the record's order-1 fit (z free) and of the order-2 fit of arg h
about p, so a residual that sits on one point or one side of Re s = 0 shows. No numbers of this output enter a claim without a check written first.
Usage: python compact_polar_follow518_c3pts.py --from=runs/c3diag.json --run=runs/p4a.json
"""
import json
import math
import sys

import numpy as np

HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_follow518_compass as K  # noqa: E402
import compact_polar_follow518_c3diag as C  # noqa: E402
sys.argv = _argv

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
st = json.load(open(opts["from"]))
tr = json.load(open(opts["run"]))
plant = C.M.F.PLANTS[tr["plant"]]
for name, al in (("failing", 1.25), ("passing", 1.2875)):
    x = next(x for x in tr["attempts"] if x["alpha"] == al and x.get("compass", {}).get("stages"))
    sg = x["compass"]["stages"]
    z0, r = complex(*sg[0]["z"]), sg[1]["r"]
    p = plant(al)
    d = st["cases"][name]["rtol1e-12"]
    pts, h = C.cx(d["pts"]), C.cx(d["h"])
    f = K.fit(pts, h * (pts - p), z0, 1, scale=r / 10)
    m1 = K.wrap(K._model([f["z"].real, f["z"].imag, f["phi0"], f["c"].real, f["c"].imag], pts, 1) - np.angle(h * (pts - p)))
    g = (pts - p) / r
    ph = np.angle(h)
    y = K.wrap(ph - float(np.angle(np.mean(np.exp(1j * ph)))))
    A = np.array([np.ones(len(g))] + [fn(g ** k) for k in (1, 2) for fn in (np.imag, np.real)]).T
    xx, *_ = np.linalg.lstsq(A, y, rcond=None)
    m2 = y - A @ xx
    print(f"{name} alpha {al}: p = {p.real:+.6e} {p.imag:+.6f}i, stage-0 z0 = {z0.real:+.6e} {z0.imag:+.6f}i, stage-1 r = {r:.2e}, record rms {math.degrees(f['rms']):.4f} deg")
    print("  ring  idx  Re s          Im s         |s - p|    resid order-1 (z free) deg   resid order-2 about p deg")
    for i in range(len(pts)):
        print(f"  {'outer' if i < 8 else 'inner'}  {i % 8}  {pts[i].real:+.4e}  {pts[i].imag:+.6f}  {abs(pts[i] - p):.2e}  {math.degrees(m1[i]):+10.4f}  {math.degrees(m2[i]):+10.4f}")
    print(f"  points with Re s < 0: {int(np.sum(pts.real < 0))} of {len(pts)}; the plant p has Re {p.real:+.3e}")
