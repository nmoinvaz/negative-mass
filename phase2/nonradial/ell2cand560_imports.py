"""
Check I of the README of negative-mass-raw I560-rpi5: the transitive local imports of the three drivers, the modules they
share, and a test against each driver's forbidden set. A forbidden module in a closure, or a local import that cannot be
resolved, exits 1. `--plant NAME` adds NAME to the real-axis driver's imports and must exit 1.

  real  #554, forbids polar_solver, compact_polar*, indep_polar501 (the #501 solver itself)
  d6    #6, forbids indep_polar501*, realaxis554*
  ip    #501, forbids polar_solver, compact_polar*, realaxis554*
"""
import ast
import fnmatch
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVERS = {
    'real': ('ell2cand560_real.py', ['polar_solver', 'compact_polar*', 'indep_polar501']),
    'd6': ('ell2cand560_d6.py', ['indep_polar501*', 'realaxis554*']),
    'ip': ('ell2cand560_ip.py', ['polar_solver', 'compact_polar*', 'realaxis554*']),
}


def local_imports(path):
    names = set()
    for n in ast.walk(ast.parse(open(path).read())):
        if isinstance(n, ast.Import):
            names.update(a.name.split('.')[0] for a in n.names)
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            names.add(n.module.split('.')[0])
    return names


def closure(root, plant=None):
    seen, todo = {}, [root]
    while todo:
        f = todo.pop()
        if f in seen:
            continue
        imps = local_imports(os.path.join(HERE, f))
        if plant and f == root:
            imps = imps | {plant}
        seen[f] = sorted(i for i in imps if os.path.exists(os.path.join(HERE, i + '.py')) or i == plant)
        todo.extend(i + '.py' for i in seen[f] if os.path.exists(os.path.join(HERE, i + '.py')))
    return seen


def main():
    args = sys.argv[1:]
    plant = args[1] if args[:1] == ['--plant'] else None
    fail, mods = False, {}
    for name, (root, forbid) in DRIVERS.items():
        seen = closure(root, plant if name == 'real' else None)
        names = {os.path.splitext(f)[0] for f in seen} | ({plant} if plant and name == 'real' else set())
        mods[name] = names
        hits = sorted(n for n in names if any(fnmatch.fnmatch(n, p) for p in forbid))
        print(f'{name} ({root}): {len(names)} local modules: ' + ', '.join(sorted(names)))
        for h in hits:
            print(f'  FORBIDDEN in {name}: {h}')
        fail |= bool(hits)
    for a, b in (('real', 'd6'), ('real', 'ip'), ('d6', 'ip')):
        print(f'shared by {a} and {b}: ' + ', '.join(sorted(mods[a] & mods[b])))
    print('CHECK I ' + ('FAIL' if fail else 'PASS'))
    sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
