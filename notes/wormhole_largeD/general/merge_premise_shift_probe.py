"""Premise check for merge_limit.md section 1: the shift of the even-sector What^2 when the charge eps2 = e / (D - 2)^2
is switched on (e fixed), against the uncharged rate, at several D.

    python3 merge_premise_shift_probe.py 0.1 6 10 14 20 30 40
"""
import sys, time
import numpy as np
import modes_general as mg
e = float(sys.argv[1])
for D in [int(v) for v in sys.argv[2:]]:
    n1 = D - 3
    t = time.time()
    w0 = mg.Wormhole(D, 0.0, 0.0)
    W20, Wh0 = w0.growth(0.5*np.sqrt(2*n1), 1.5*np.sqrt(2*n1), N=24)
    w = mg.Wormhole(D, 0.0, e / (D - 2) ** 2)
    W2, Wh = w.growth(0.5*np.sqrt(2*n1), 1.5*np.sqrt(2*n1), N=24)
    print(f"D={D} N1={n1} e={e}: What^2(0)={Wh0**2:.8f} What^2(e)={Wh**2:.8f} shift={Wh**2-Wh0**2:.6f} shift/N1={(Wh**2-Wh0**2)/n1:.6f} shift/(e N1)={(Wh**2-Wh0**2)/(e*n1):.6f} {time.time()-t:.0f}s", flush=True)
