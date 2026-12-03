#!/usr/bin/env python
"""#538: compact_polar_branch520_winding_proj.py (winding2.py on #520's projected ray D) for boxes that straddle the cut Re s = 0.

Same arguments and env as that wrapper.  Three changes, made on a copy of winding2.py's text in memory (winding2.py itself is not touched; each
replaced block must occur exactly once):
  - star labels with four, five or six decimals, the fewest that reproduce alpha_0 (a1.0119, a1.01265, a1.012575);
  - the cache holds the raw D and the start point R_s of its scalar plane (file winding2raw538_cache_*.pkl, never mixed with the product caches of #520
    and #527), so that the trivial factor is applied after the cache and the factor mutation below runs on one cache;
  - the trivial phase factor uses k- continued through the cut: k- = -(principal sqrt) for Re s < 0, so that the factor is continuous across Re s = 0.
    The principal branch jumps there, and the box would see a spurious phase step at each crossing of the cut by its top and bottom edges.
    --mutate=principal keeps the principal branch (the count must then break).
The other mutations of winding2.py (reverse, wrongdouble, misplant, onesided) are unchanged.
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


OLD_ASSERT = "assert mutate in (None, 'reverse', 'wrongdouble', 'misplant', 'onesided'), mutate"
NEW_ASSERT = "assert mutate in (None, 'reverse', 'wrongdouble', 'misplant', 'onesided', 'principal'), mutate"
OLD_CF = 'cf = os.path.join(cachedir, f"winding2_cache_{tag}.pkl")'
NEW_CF = 'cf = os.path.join(cachedir, f"winding2raw538_cache_{tag}.pkl")'
DC_START, DC_END = "def Dc(s):\n", "    return cache[s]\n"
NEW_DC = '''def Dc(s):
    s = complex(round(s.real, 12), round(s.imag, 12))
    if s not in cache:
        d = P.D(s)
        cache[s] = (complex(d), complex(P.Rs_fixed))        # the raw D and the start point of its scalar plane, read right after the D
        pickle.dump(cache, open(cf, 'wb'))
    d, Rs = cache[s]
    kp, km = ks(s)
    if mutate != 'principal' and s.real < 0:
        km = -km                                            # k- continued through the cut (the principal sqrt jumps at Re s = 0, Im s > 1 - w)
    return d * np.exp(-1j * ((kp + km) * (Rs - P.rm) + (kp + km + s) * P.rm).imag)
'''


def patched_source(src):
    for old in (OLD_ASSERT, OLD_CF):
        assert src.count(old) == 1, old
    assert src.count(DC_START) == 1 and src.count(DC_END) == 1
    i, j = src.index(DC_START), src.index(DC_END) + len(DC_END)
    assert i < j
    src = src[:i] + NEW_DC + src[j:]
    return src.replace(OLD_ASSERT, NEW_ASSERT).replace(OLD_CF, NEW_CF)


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
