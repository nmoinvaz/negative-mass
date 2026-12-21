"""Size of the Coulomb-type barrier outside the last bound phantom star, as a function of omega.

For omega > 1 the exterior of a star with m = M < 0 is f = 1 - 2M/r = 1 + 2|M|/r.  The radial equation
phi'' + (2/r + f'/f) phi' + (1/f)(omega^2/f - 1) phi = 0 has a classically forbidden zone rs < r < r_t,
r_t = 2|M|/(omega^2 - 1), and the field leaks through it with |Im omega| of order exp(-2 I),
I = integral of kappa dr over the zone, kappa = sqrt((1/f)(1 - omega^2/f)).

This is an estimate: M and rs are those of the last star of the follow file (a bound star near omega = 1), and
the WKB exponent has no prefactor.  The solver of #112 computes Im omega itself (RESULTS.md section 7).

usage: python phantom_barrier.py <follow.jsonl>
"""
import json
import sys

import numpy as np
from scipy.integrate import quad

OMEGAS = [1.001, 1.01, 1.05, 1.1, 1.2, 1.3, 1.5, 1.8, 2.0, 2.3, 2.6, 2.8, 3.0]


def last_star(path):
    rows = [json.loads(line) for line in open(path)]
    return [r for r in rows if not r.get("stop")][-1]


def barrier(w, mass, rs):
    f = lambda r: 1.0 + 2.0 * mass / r
    rt = 2.0 * mass / (w * w - 1.0)
    if rt <= rs:
        return rt, 0.0
    k = lambda r: np.sqrt(max((1.0 / f(r)) * (1.0 - w * w / f(r)), 0.0))
    return rt, quad(k, rs, rt, limit=400, epsabs=0, epsrel=1e-10)[0]


def main():
    st = last_star(sys.argv[1])
    mass, rs = -st["M"], st["rs"]
    print(f"star: alpha_c = {st['alpha_c']:.8f}, omega = {st['w']:.8f}, M = {st['M']:.4f}, rs = {rs:.3f}")
    print("omega, r_t, I, 2I, log10 exp(-2I)")
    for w in OMEGAS:
        rt, big_i = barrier(w, mass, rs)
        if big_i == 0.0:
            print(f"{w:.3f} {rt:.1f} 0 0 0")
        else:
            print(f"{w:.3f} {rt:.1f} {big_i:.3f} {2 * big_i:.3f} {-2 * big_i / np.log(10):.2f}")


if __name__ == "__main__":
    main()
