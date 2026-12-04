#!/usr/bin/env python
"""#539: compact_polar_branch520_winding_proj.py (winding2.py on #520's projected ray D), recording what the moment needs.

Same arguments and env as that wrapper.  Changes, made on a copy of winding2.py's text in memory (winding2.py is not touched; each replaced block must
occur exactly once):
  - star labels with four, five or six decimals (a1.0119, a1.01265, a1.012575);
  - the cache (file winding2raw539_cache_*.pkl, never mixed with the product caches of #520 and #527) holds, per node, the raw D, the start point R_s of
    its scalar plane and lg = sum of log|R_ii| over every QR normalisation of that D (the log of the factor the orthonormalisation removed);
    the value the contour sees is D exp(-i Im G), as in winding2.py, k- continued through the cut for Re s < 0 as in #538;
  - env OLD527_CACHE (a winding2 product cache pkl): on a fresh evaluation, a value that differs from the old one at the same node by more than 1e-6
    relative stops the run with exit 3 (the pilot's stop condition).
The `_qr` of the problem instance is replaced by a copy with the same numpy calls that also sums lg; the returned values are identical.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def tag6(a):
    """label of alpha_0 in star names: four, five or six decimals, the fewest that reproduce a to 1e-9"""
    for d in (4, 5, 6):
        lab = f"{a:.{d}f}"
        if abs(float(lab) - a) < 1e-9:
            return lab
    return f"{a:.6f}"


def snap_path(snapdir, alpha0):
    return os.path.join(snapdir, f"star_a{tag6(alpha0)}.npz")


OLD_CF = 'cf = os.path.join(cachedir, f"winding2_cache_{tag}.pkl")'
NEW_CF = 'cf = os.path.join(cachedir, f"winding2raw539_cache_{tag}.pkl")'
DC_START, DC_END = "def Dc(s):\n", "    return cache[s]\n"
NEW_DC = '''_lg = [0.0]


def _qr_lg(Y):
    Q, R = np.linalg.qr(Y)
    d = np.diag(R)
    _lg[0] += float(np.sum(np.log(np.abs(d))))
    return Q, np.prod(d / np.abs(d))


P._qr = _qr_lg
_old = pickle.load(open(os.environ['OLD527_CACHE'], 'rb')) if os.environ.get('OLD527_CACHE') else {}


def Dc(s):
    s = complex(round(s.real, 12), round(s.imag, 12))
    fresh = s not in cache
    if fresh:
        _lg[0] = 0.0
        d = P.D(s)
        cache[s] = (complex(d), complex(P.Rs_fixed), float(_lg[0]))    # raw D, start point of the scalar plane, lg: read right after the D
        pickle.dump(cache, open(cf, 'wb'))
    d, Rs, lg = cache[s]
    kp, km = ks(s)
    if s.real < 0:
        km = -km                                            # k- continued through the cut (as in #538)
    out = d * np.exp(-1j * ((kp + km) * (Rs - P.rm) + (kp + km + s) * P.rm).imag)
    if fresh and s in _old and abs(out / _old[s] - 1) > 1e-6:
        print(f"STOP: |new/old - 1| = {abs(out / _old[s] - 1):.3e} at s = {s}", flush=True)
        os._exit(3)
    return out
'''


def patched_source(src):
    assert src.count(OLD_CF) == 1, OLD_CF
    assert src.count(DC_START) == 1 and src.count(DC_END) == 1
    i, j = src.index(DC_START), src.index(DC_END) + len(DC_END)
    assert i < j
    src = src[:i] + NEW_DC + src[j:]
    return src.replace(OLD_CF, NEW_CF)


if __name__ == "__main__":
    import polar_solver
    import compact_polar as CP
    from compact_polar_branch520_ray2 import RayBoxProblem2, THETA0, NSC

    CP.snap_path = snap_path
    polar_solver.PolarProblem = lambda st, l, **kw: RayBoxProblem2(st, l, theta=THETA0, nsc=NSC, wrongpair=False, **kw)
    for a in sys.argv[1:]:
        if a.startswith("--cachedir="):
            os.makedirs(a.split("=", 1)[1], exist_ok=True)
    path = os.path.join(HERE, "winding2.py")
    sys.argv = [path] + sys.argv[1:]
    exec(compile(patched_source(open(path).read()), path, "exec"), {"__name__": "__main__", "__file__": path})
