#!/usr/bin/env python3
"""Issue #485: rebuild a background at M tau points from another M by CLD's `setup` (resample, fit, re-converge), write it to a folder
of this project's raw repository (never into CLD's data), and compare it with a native state of the same M.

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_m48.py SRC.npz --M=48 --out=DIR [--ref=NATIVE.npz] [--tag=T] [--threads=2]
                                                                    [--mutate=zshift|dshift]

`setup(SRC, M=48)` resamples SRC (Fourier, `resample_z`) to 48 tau points, adds nodes where a series does not converge (`fit_nodes`),
re-converges the state by Newton in double-double and saves it as DIR/modecount_state_D<D>_M48.npz (modecount_common.DATA is redirected
to DIR here: the extract's hp/data is not touched). A rerun finds that file and loads it (logged), so every route has its own DIR.

Checks (a `CHECK` line each; exit 1 if one fails):
  S1 state   the rebuilt state's |F| <= 1e-20 (setup's own bar) and, against --ref (a native state with the same M and layout):
             |Delta - Delta_ref| <= --dtol (default 1e-14 x Delta) and max |z - z_ref| <= --ztol (default 1e-14 x max |z|)
  --mutate=zshift   one component of the reference moved by 1e-10 x max |z|          (S1 must fire)
  --mutate=dshift   the reference's Delta moved by 1e-10 x Delta                     (S1 must fire)
"""
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402


def main():
    G.boot()
    args, opts, multi = G.parse(sys.argv[1:])
    src = args[0]
    out = os.path.abspath(opts["out"])
    os.makedirs(out, exist_ok=True)
    threads = int(opts.get("threads", 2))
    M = int(opts["M"])
    t0 = time.time()
    log = lambda m: print(m, flush=True)
    print("-- env: " + G.envline(src), flush=True)
    import modecount_common as mc
    from hpkernel.driver import load
    mc.DATA = out
    st = mc.setup(src, M=M, threads=threads, log=log)
    saved = os.path.join(out, f"modecount_state_D{st.D:.4f}_M{M}.npz")
    print(f"D {st.D} M {st.M} K {st.K} nodes {list(st.meta['nodes'])} kt {st.meta.get('kt')} kc {st.meta.get('kc')} ks {st.meta.get('ks')} "
          f"|F| {st.F:.1e} (start {st.F_in:.1e}) Delta {st.Delta:.15f} omega {st.omega:.12f} saved {os.path.exists(saved)} {saved} "
          f"sha1 {G.sha1(saved) if os.path.exists(saved) else '?'} (setup {time.time() - t0:.0f} s)", flush=True)
    rc = 0
    ok = st.F <= 1e-20
    log(f"CHECK S1 |F| {'PASS' if ok else 'FAIL'}: {st.F:.1e} (limit 1e-20)")
    rc |= 0 if ok else 1
    rec = dict(tag=opts.get("tag"), src=os.path.basename(src), src_sha1=G.sha1(src), D=st.D, M=st.M, Delta=st.Delta, omega=st.omega, F=st.F, F_in=st.F_in,
               nodes=list(st.meta["nodes"]), saved=os.path.basename(saved), saved_sha1=G.sha1(saved) if os.path.exists(saved) else None,
               time=time.strftime("%Y-%m-%d %H:%M:%S"))
    if "ref" in opts:
        zh, zl, meta = load(opts["ref"])
        refh, refl = np.array(zh, dtype=np.float64), np.array(zl, dtype=np.float64)
        if refh.shape != np.asarray(st.zh).shape:
            raise SystemExit(f"state sizes differ: {np.asarray(st.zh).shape} (rebuilt) against {refh.shape} (ref)")
        mut = opts.get("mutate")
        scale = float(np.abs(refh).max())
        if mut == "zshift":
            refh[int(np.argmax(np.abs(refh)))] += 1e-10 * scale
        if mut == "dshift":
            refh[-1] *= 1 + 1e-10
        dref = float(refh[-1] + refl[-1])
        # double-double difference: (hi - hi') + (lo - lo'), formed in float64 after the hi parts cancel
        diff = (np.asarray(st.zh, dtype=np.float64) - refh) + (np.asarray(st.zl, dtype=np.float64) - refl)
        dz = float(np.abs(diff).max())
        kmax = int(np.argmax(np.abs(diff)))
        dD = abs(st.Delta - dref)
        dtol, ztol = float(opts.get("dtol", 1e-14)) * st.Delta, float(opts.get("ztol", 1e-14)) * scale
        M0 = meta["M"]
        ok = dD <= dtol and dz <= ztol and meta["M"] == st.M and list(meta["nodes"]) == list(st.meta["nodes"])
        log(f"ref {os.path.basename(opts['ref'])} (M {M0}, sha1 {G.sha1(opts['ref'])}): |Delta - Delta_ref| {dD:.2e} (limit {dtol:.1e}); max |z - z_ref| {dz:.2e} at index {kmax} "
            f"of {len(diff)} (limit {ztol:.1e}, max |z| {scale:.3g}); layout equal: {list(meta['nodes']) == list(st.meta['nodes'])}; mutate {mut}")
        log(f"CHECK S1 equal to the reference {'PASS' if ok else 'FAIL'}")
        rc |= 0 if ok else 1
        rec.update(ref=os.path.basename(opts["ref"]), ref_sha1=G.sha1(opts["ref"]), dDelta=dD, dz=dz, dz_index=kmax, mutate=mut, equal=bool(ok))
    with open(os.path.join(out, "rebuild.jsonl"), "a") as fo:
        fo.write(json.dumps(rec) + "\n")
    print(f"exit {rc}  ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
