"""#558's D side: #551's star / verdict / synth / plant3 flow with five-decimal labels, and the real-D planted secant P4.

#551's `cmd_star`, `hist_from` and `cmd_verdict` are re-executed in its own namespace after the text substitutions SUBS (alpha rounded to
five decimals instead of four, and the labels printed with five); the unified diff is written to runs/cls_source_diff.txt.  Nothing else of
#6, #502, #518, #551 changes.

  star --key=G0|U0|U1|U2 [--parts=root,variants,ring,box] [--tols=1e-10,1e-12] [--record-in=F --mutate=M] [--out=F]
       (route 3 always; the history is the three nearest accepted roots of the family: neighbors of I551/I552 and this task's stars)
  verdict --records=F1,F2,...  [--mutate=M] [--out=F]
  p4 [--mutate=p3_shift] [--out=F]      planted secant on the real D of 1.1875 and 1.1750 from 1e-11 offsets
  guard [--mutate=ray_import] [--out=F]   G1: #6's D (not #520's ray D) is loaded and the labels equal #527's; star and p4 exit 3 when it is not
  synth [--mutate=M] [--out=F] | plant3 [--mutate=M] [--out=F]     #551's, unchanged (plant3 with P3a only)
Exit 0 / 1 as #551's commands (a mutation run exits 1 when the named check fires).
"""
import argparse
import difflib
import inspect
import json
import os
import sys
import time

import gzero558_lib as G
import compact_polar_touch551_cls as C

# #527's five-decimal labels, copied: importing compact_polar_cross527 loads compact_polar_branch520, which replaces
# CP.problem by the ray D and T.run_variants by an 11-variant list (README A6).
F, CP = C.F, C.CP

SUBS = (('round(a.alpha, 4)', 'round(a.alpha, 5)'), ('round(r["alpha"], 4)', 'round(r["alpha"], 5)'), ('al:.4f', 'al:.5f'),
        ('hist[-1][0]:.4f', 'hist[-1][0]:.5f'), ("r['alpha']:.4f", "r['alpha']:.5f"), ("b['lo']:.4f", "b['lo']:.5f"), ("b['hi']:.4f", "b['hi']:.5f"))


def _snap_path(snapdir, alpha0):
    return os.path.join(snapdir, f'star_a{G.tag(alpha0)}.npz')


def _spec_of(a, mutate=None):
    return f'a{G.tag(a)}'


def _follow_of(a):
    return os.path.join(F.STARS, 'follow.jsonl') if F.is_node(a) else os.path.join(F.MID, f'a{G.tag(a)}', 'follow.jsonl')


def _ensure_star(a, snap=None, mid=None):
    if not os.path.exists(_snap_path(snap or CP.SNAP, a)):
        raise RuntimeError(f'star alpha_0 = {a} is not built; gzero558_star.py build makes it')


CP.snap_path, F.spec_of, F.follow_of, F.ensure_star = _snap_path, _spec_of, _follow_of, _ensure_star


def guard(mutate=None):
    """G1: the D is #6's (CP.problem from compact_polar, #502's eight variants) and #520's ray D is not loaded"""
    if mutate == 'ray_import':
        import compact_polar_cross527   # noqa: F401
    T = C.T
    info = dict(problem=CP.problem.__module__, run_variants=T.run_variants.__module__, n_variants=len(T.VAR_LIST),
                branch520_loaded='compact_polar_branch520' in sys.modules)
    ok = bool(info['problem'] == CP.__name__ and info['run_variants'] == T.__name__ and info['n_variants'] == 8 and not info['branch520_loaded'])
    C.say(f'  G1 D method {info}: {"PASS" if ok else "FAIL"}')
    return ok, info


def cmd_guard(a):
    ok, info = guard(a.mutate)
    alphas = [1.18088, 1.0771, 1.0781, 1.0719, 1.1812, 1.1875, 1.0688]
    code = ('import json,sys\nimport compact_polar_cross527 as X\n'
            f'print(json.dumps([[a, X.tag(a), X.snap_path("S", a), X.spec_of(a), X.follow_of(a)] for a in {alphas}]))')
    import subprocess
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=os.path.dirname(os.path.abspath(__file__))))
    ref = json.loads(out.stdout.strip().splitlines()[-1])
    mine = [[x, G.tag(x), _snap_path('S', x), _spec_of(x), _follow_of(x)] for x in alphas]
    lab = ref == mine
    C.say(f'  G1 labels equal #527\'s on {len(alphas)} alphas: {"PASS" if lab else "FAIL"}')
    if a.out:
        json.dump(dict(mutate=a.mutate, info=info, ok=ok, labels_ok=lab), open(a.out, 'w'), indent=1)
    if a.mutate:
        C.say(f'mutation {a.mutate}: G1 {"FIRED" if not ok else "did not fire"}')
    return 0 if (ok and lab) else 1


def patch():
    diffs = []
    for fn in (C.cmd_star, C.hist_from, C.cmd_verdict):
        src = inspect.getsource(fn)
        new = src
        for a, b in SUBS:
            new = new.replace(a, b)
        if new != src:
            diffs += list(difflib.unified_diff(src.splitlines(), new.splitlines(), f'{fn.__name__} (#551)', f'{fn.__name__} (#558)', lineterm='', n=0))
            exec(compile(new, f'<gzero558 {fn.__name__}>', 'exec'), C.__dict__)
    os.makedirs(G.RUNS, exist_ok=True)
    open(os.path.join(G.RUNS, 'cls_source_diff.txt'), 'w').write('\n'.join(diffs) + '\n')


def hist_files(key):
    """the three accepted roots of the family nearest in alpha_0 (neighbors and this task's other stars), the nearest last"""
    a = G.STARS[key]
    cand = {}
    for b in G.NEIGH[G.FAM[key]]:
        cand[b] = G.hist_record(b)
    for k, b in G.STARS.items():
        if k != key and G.FAM[k] == G.FAM[key]:
            p = os.path.join(G.RUNS, f'star_{G.tag(b)}.json')
            if os.path.exists(p):
                r = json.load(open(p))
                if r['root']['status'] == 'converged' and r['root']['last'] <= G.BAR_LAST and r.get('mutate') is None:
                    cand[b] = p
    near = sorted(cand, key=lambda b: -abs(b - a))[-3:]
    return [cand[b] for b in near]


def cmd_p4(a):
    sec_mut = a.mutate
    C.use_route3(True)
    rows, ok_all = [], True
    for al in (1.1875, 1.1750):
        rec0 = json.load(open(G.hist_record(al)))
        z0 = C.cx(rec0['root']['s'])
        known = z0 + (1e-9 if sec_mut == 'p3_shift' else 0.0)
        P, _ = C.problem_of(al, 1e-12)
        for dl, u, nm in ((1e-11, 1.0, '+Re'), (1e-11, -1j, '-Im')):
            t0 = time.time()
            r = C.F.secant_fine(P, z0 + dl * u, None, 40, C.F.LIMIT)
            err = abs(r['s'] - known) if r['status'] == 'converged' else float('inf')
            ok = bool(r['status'] == 'converged' and err <= C.P3_BAR_ERR and r['last'] <= C.BAR_LAST)
            ok_all = ok_all and ok
            rows.append(dict(alpha=al, delta=dl, dir=nm, status=r['status'], err=float(err), last=float(r['last']), evals=r['n'], ok=ok, seconds=time.time() - t0))
            C.say(f'  P4 alpha_0 {al:.4f} offset {dl:.0e} {nm}: {r["status"]}  root error {err:.2e}  last step {r["last"]:.1e}  evals {r["n"]}  '
                  f'{"ok" if ok else "FAIL"}  ({time.time() - t0:.0f} s)')
    C.use_route3(False)
    C.say(f'{"PASS" if ok_all else "FAIL"}  P4 the needle secant returns the stored roots of the route from 1e-11 offsets within {C.P3_BAR_ERR:g}: {sum(r["ok"] for r in rows)} of {len(rows)}')
    if a.out:
        json.dump(dict(mutate=sec_mut, ok=ok_all, rows=rows), open(a.out, 'w'), indent=1)
    if sec_mut:
        C.say(f'mutation {sec_mut}: P4 {"FAILS (fired)" if not ok_all else "did not fire"}')
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('star')
    s.add_argument('--key', required=True, choices=list(G.STARS))
    s.add_argument('--parts', default='root,variants,ring,box')
    s.add_argument('--tols', default='1e-10,1e-12')
    s.add_argument('--record-in')
    s.add_argument('--mutate', choices=C.STAR_MUT)
    s.add_argument('--limit', type=float, default=3600.0)
    s.add_argument('--out')
    v = sub.add_parser('verdict')
    v.add_argument('--records', required=True)
    v.add_argument('--mutate', choices=C.VERD_MUT)
    v.add_argument('--out')
    p4 = sub.add_parser('p4')
    p4.add_argument('--mutate', choices=('p3_shift',))
    p4.add_argument('--out')
    y = sub.add_parser('synth')
    y.add_argument('--mutate', choices=list(C.SYNTH_TARGET))
    y.add_argument('--out')
    q3 = sub.add_parser('plant3')
    q3.add_argument('--mutate', choices=('p3_registered', 'p3_shift'))
    q3.add_argument('--out')
    g = sub.add_parser('guard')
    g.add_argument('--mutate', choices=('ray_import',))
    g.add_argument('--out')
    a = ap.parse_args()
    if a.cmd == 'guard':
        return cmd_guard(a)
    if a.cmd in ('star', 'p4') and not guard()[0]:
        return 3
    patch()
    if a.cmd == 'star':
        if not a.record_in:
            G.reg_gate()
        a.alpha = G.STARS[a.key]
        a.from518, a.prev_json, a.r1, a.route3 = False, None, None, True
        a.hist_from = ','.join(hist_files(a.key))
        a.out = a.out or os.path.join(G.RUNS, f'star_{G.tag(a.alpha)}.json')
        C.say(f'history files: {a.hist_from}')
        return C.cmd_star(a)
    if a.cmd == 'verdict':
        return C.cmd_verdict(a)
    if a.cmd == 'p4':
        return cmd_p4(a)
    if a.cmd == 'synth':
        return C.cmd_synth(a)
    a.skip_real = True
    return C.cmd_plant3(a)


if __name__ == '__main__':
    sys.exit(main())
