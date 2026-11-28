#!/usr/bin/env python3
"""Where #285's noise-free runs part between two machines (#285).

    python3 settled_mass_rn_probe.py run --out=DIR --pstar=ROOT [--h=0.01] [--e=12]
    python3 settled_mass_rn_probe.py compare DIR_A DIR_B [--mutate=ulp]

`run` writes DIR/probe.json (hashes) and DIR/*.npz (arrays) for five stages, each independent of the ones before:
  P0  platform, Python, numpy, scipy and numba versions;
  P1  the hash of the input (1e5 fixed doubles), numpy ufuncs on it (exp, log, sqrt, sin, cos, tanh, x**1.5, expm1, log1p, arctan), a pairwise sum and a BLAS dot on 1e5 fixed
      doubles, and math.exp on 1e3 of them;
  P2  numba a*b + c against numpy's (a contraction to a fused multiply-add changes the last bit);
  P3  dn.ellis_dense(2, 30) on 1000 points (scipy's DOP853), and dn.ellis_rays(2, 200, 0.01), the static Ellis data, no pulse;
  P4  dn.evolve of P3's data with the numba kernel and with the numpy kernel;
  P5  #267's `member` stage at (h, e), noise-free, as the runs of record make it: the hash of every dn.ellis_rays data and of
      the row after each of the first 300 calls of dn.row_step (throat_locus's march), then the stage is stopped.
`compare` prints, per item, equal or not, and for arrays the first differing index and the largest relative difference.
It exits 1 when DIR_A and DIR_B differ anywhere. `--mutate=ulp` moves one element of A's P3 data by one ulp before comparing,
so a compare of a folder with itself must then report P3 (and only P3) as different.
"""
import hashlib
import json
import math
import os
import platform
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


class Stop(Exception):
    pass


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


def run(out, pstar, h, e):
    if os.name == "nt":                                   # the stage reads ru_maxrss; the probe does not need it
        sys.modules["resource"] = types.SimpleNamespace(RUSAGE_SELF=0, getrusage=lambda _w: types.SimpleNamespace(ru_maxrss=0.0))
    import scipy
    import dn
    os.makedirs(out, exist_ok=True)
    rec, arrays = {}, {}
    try:
        import numba
        nbv = numba.__version__
    except ImportError:
        nbv = None
    rec["P0"] = dict(platform=platform.platform(), machine=platform.machine(), python=platform.python_version(),
                     numpy=np.__version__, scipy=scipy.__version__, numba=nbv, have_numba=dn.HAVE_NUMBA)
    x = np.random.default_rng(285).uniform(0.1, 10.0, 100000)
    p1 = {"x": sha(x)}                                    # the input, so a ufunc's hash can be read as the library's
    p1.update({f: sha(getattr(np, f)(x)) for f in ("exp", "log", "sqrt", "sin", "cos", "tanh", "expm1", "log1p", "arctan")})
    p1["pow1.5"] = sha(x ** 1.5)
    p1["sum"] = float(np.sum(x)).hex()
    p1["dot"] = float(np.dot(x, x)).hex()
    p1["math.exp"] = sha(np.array([math.exp(v) for v in x[:1000]]))
    rec["P1"] = p1
    if dn.HAVE_NUMBA:
        import numba as nb

        @nb.njit(cache=False)
        def mad(a, b, c):
            o = np.empty_like(a)
            for i in range(a.size):
                o[i] = a[i] * b[i] + c[i]
            return o
        a, b, c = x[:10000], x[10000:20000][::-1].copy(), -x[20000:30000]
        rec["P2"] = dict(numba_vs_numpy_differ=int(np.count_nonzero(mad(a, b, c) != a * b + c)), n=10000)
    sol, _q = dn.ellis_dense(2, 30.0)
    arrays["P3_dense"] = sol(np.linspace(0.0, 30.0, 1000))
    d = dn.ellis_rays(2, 200, 0.01)
    arrays["P3_Sp"], arrays["P3_Sm"] = d.Sp, d.Sm
    rec["P3"] = dict(dense=sha(arrays["P3_dense"]), Sp=sha(d.Sp), Sm=sha(d.Sm))
    p4 = {}
    for k in ("numba", "numpy"):
        if k == "numba" and not dn.HAVE_NUMBA:
            continue
        r = dn.evolve(d, kernel=k)
        arrays[f"P4_G_{k}"] = r.G
        p4[k] = sha(r.G)
    p4["numba_eq_numpy"] = p4.get("numba") == p4.get("numpy")
    rec["P4"] = p4
    import settled_mass_member as smm
    orig_rays, orig_row = dn.ellis_rays, dn.row_step
    p5 = dict(data=[], rows=[])
    rows = []

    def rays(*a, **k):
        dd = orig_rays(*a, **k)
        p5["data"].append(dict(N=int(dd.N), Sp=sha(dd.Sp), Sm=sha(dd.Sm)))
        if len(p5["data"]) == 1:
            arrays["P5_Sp"], arrays["P5_Sm"] = dd.Sp, dd.Sm
        return dd

    def row_step(*a, **k):
        r = orig_row(*a, **k)
        rows.append(np.array(a[1], copy=True))
        p5["rows"].append(sha(a[1]))
        if len(rows) >= 300:
            raise Stop
        return r
    dn.ellis_rays, dn.row_step = rays, row_step
    sys.argv = [os.path.join(HERE, "settled_mass_member.py"), "member", f"--h={h}", f"--e={e}", f"--out={os.path.join(out, 'p5_member')}",
                f"--pstar={pstar}"]
    try:
        smm.main()
        p5["stopped"] = False
    except Stop:
        p5["stopped"] = True
    finally:
        dn.ellis_rays, dn.row_step = orig_rays, orig_row
    if rows:
        arrays["P5_rows"] = np.concatenate([r.ravel() for r in rows])              # the rows grow: flattened, with their sizes
        arrays["P5_row_sizes"] = np.array([r.size for r in rows])
    rec["P5"] = p5
    np.savez(os.path.join(out, "probe_arrays.npz"), **arrays)
    with open(os.path.join(out, "probe.json"), "w") as f:
        json.dump(rec, f, indent=1, sort_keys=True)
    print(json.dumps(rec, indent=1, sort_keys=True))


def flat(prefix, v, out):
    if isinstance(v, dict):
        for k in sorted(v):
            flat(f"{prefix}.{k}", v[k], out)
    elif isinstance(v, list):
        for i, w in enumerate(v):
            flat(f"{prefix}[{i}]", w, out)
    else:
        out[prefix] = v


def compare(da, db):
    A, B = json.load(open(os.path.join(da, "probe.json"))), json.load(open(os.path.join(db, "probe.json")))
    za, zb = dict(np.load(os.path.join(da, "probe_arrays.npz"))), dict(np.load(os.path.join(db, "probe_arrays.npz")))
    if MUT == "ulp":
        za["P3_Sp"] = za["P3_Sp"].copy()
        za["P3_Sp"][0, 7] = np.nextafter(za["P3_Sp"][0, 7], np.inf)
        A["P3"]["Sp"] = sha(za["P3_Sp"])
    fa, fb = {}, {}
    flat("", A, fa)
    flat("", B, fb)
    bad = []
    rk = sorted((k for k in set(fa) | set(fb) if k.startswith(".P5.rows[")), key=lambda k: int(k[9:-1]))
    for k in sorted(set(fa) | set(fb)):
        if k in rk:
            continue
        same = fa.get(k) == fb.get(k)
        print(f"  {'same' if same else 'DIFF'}  {k[1:]}: {fa.get(k)}  |  {fb.get(k)}")
        if not same and not k.startswith(".P0"):
            bad.append(k[1:])
    rd = [k for k in rk if fa.get(k) != fb.get(k)]
    print(f"  {'same' if not rd else 'DIFF'}  P5.rows: {len(rk)} rows, {len(rd)} differ" + (f"; first {rd[0][1:]}" if rd else ""))
    if rd:
        bad.append(rd[0][1:])
    print("\narrays:")
    for k in sorted(set(za) & set(zb)):
        a, b = za[k], zb[k]
        if a.shape != b.shape:
            print(f"  DIFF  {k}: shapes {a.shape} | {b.shape}")
            bad.append(k)
            continue
        ne = np.argwhere((a != b) & ~(np.isnan(a) & np.isnan(b)))
        if len(ne) == 0:
            print(f"  same  {k}: {a.shape}")
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.nanmax(np.abs(a - b) / np.maximum(np.abs(a), np.abs(b)))
        print(f"  DIFF  {k}: {len(ne)} of {a.size} elements; first at {tuple(int(i) for i in ne[0])}; largest relative difference {rel:.2e}")
        bad.append(k)
    print(f"\n{len(bad)} items differ (P0, the versions, not counted): {bad}; mutation {MUT}")
    sys.exit(1 if bad else 0)


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("run", "compare"):
        raise SystemExit(__doc__)
    if sys.argv[1] == "compare":
        dirs = [a for a in sys.argv[2:] if not a.startswith("--")]
        compare(dirs[0], dirs[1])
        return
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    run(o["out"], o["pstar"], float(o.get("h", 0.01)), int(o.get("e", 12)))


if __name__ == "__main__":
    main()
