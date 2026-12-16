"""#558's S side (README of negative-mass-raw I558-rpi5, checks P2, C-S, REG): the four stars as modes of #556's driver and of #554's run script.

  plant [--keys=G0,U0,U1,U2] [--mutate=conj|rate2|noise] [--out=F]     #556's `plant` at each star's sigma start (PL1 of #554 at the widths of P2)
  cand --key=K [--mutate=ell|qsign|reg_missing] [--out=F]              #556's `cand`: the ladder (1e-6, 1e-9, 1e-12) and, unmutated, the ten variants (RV)
  run554 --key=K [--variant=V] [--mutate=M]                            #554's `realaxis554_run` at the star: the g / delay / residue fit of its T runs, written to
                                                                       runs554/res_T_a<label>_<family>[__v_V].json
The sigma start is the D root's Im s of the star when its R1 holds (kind `root`), else the Lagrange interpolation of the neighbors (kind `interp`); the kind is
written to the output.  Exit codes as #556's (0 pass, 1 fail, 2 crash, 3 prediction not registered).
"""
import json
import os
import sys
import traceback

import gzero558_lib as G


def eta_guess(key):
    """width guess of a T run: the accepted D root's |Re s| of the star, else the geometric middle of the registered range, never below 1e-18"""
    r = G.d_root(key)
    if r is not None and abs(r[0]) > G.D_FLOOR:
        return abs(r[0]), 'root'
    p = json.load(open(os.path.join(G.RUNS, 'PRED.json')))['stars'][key]
    lo, hi = max(p['lo'], 1e-18), max(p['hi'], 1e-18)
    return (lo * hi) ** 0.5, 'pred'


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    a = G.args(sys.argv[2:])
    if cmd == 'run554':
        key = a['key']
        sig, kind = G.start_sigma(key)
        eta, ekind = eta_guess(key)
        var = a.get('variant')
        label = f'T_a{G.tag(G.STARS[key])}_{G.FAM[key]}' + (f'__v_{var}' if var else '') + (f'__m_{a["mutate"]}' if a.get('mutate') else '')
        os.makedirs(G.RUNS554, exist_ok=True)
        argv = ['realaxis554_run.py', f'--snap={G.snap_path(G.STARS[key])}', f'--sig={sig!r}', f'--eta={eta!r}', f'--label={label}',
                f'--out={os.path.join(G.RUNS554, "res_" + label + ".json")}']
        if var:
            argv.append(f'--variant={var}')
        if a.get('mutate'):
            argv.append(f'--mutate={a["mutate"]}')
        print(f'run554 {key}: sigma {sig!r} ({kind}), eta guess {eta:.6e} ({ekind})', flush=True)
        sys.argv = argv
        import realaxis554_run as RR
        RR.main()
        return
    import ellscale556_real as R
    if cmd == 'plant':
        keys = a['keys'].split(',') if 'keys' in a else None
        G.register_modes(keys)
        R.E.modes_of = lambda ells=None, star=None: [m for m in R.E.MODE.values()]
        out, ok = R.plant(a)
    elif cmd == 'cand':
        key = a['key']
        G.register_modes([key])
        a['id'] = key
        kind = R.E.MODE[key]['kind']
        R.pbar = (lambda eta: G.PBAR_ROOT(eta)) if kind == 'root' else (lambda eta: G.PBAR_INTERP)     # P bar of the README: root start, else interpolated start
        out, ok = R.cand(a)
        out['kind'] = R.E.MODE[key]['kind']
    else:
        raise SystemExit(__doc__)
    if 'out' in a:
        G.dump(a['out'], out)
    print(f'gzero558_real {cmd}: {"PASS" if ok else "FAIL"} (mutation {a.get("mutate")})', flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    try:
        main()
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
