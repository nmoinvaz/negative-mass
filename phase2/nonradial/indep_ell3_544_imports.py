"""
#544 check I (independence): the transitive local imports of the scripts that located the zeros, listed, and tested
against the forbidden set (polar_solver.py, compact_polar*.py, winding2*.py, the #366 to #520 scripts of the
README's reading rule). A forbidden name in the closure, or a local import that cannot be resolved, exits 1.
--plant NAME adds a synthetic import of NAME to the closure's root: it must exit 1 (the check can fail).

Usage: python indep_ell3_544_imports.py [--plant polar_solver] [ROOTSCRIPT ...]
"""
import ast, fnmatch, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOTS = ["indep_ell3_544.py", "indep_moment532_quad.py"]
FORBIDDEN = ["polar_solver", "compact_polar*", "winding2*"]
# Scripts added by commits tagged (#366) to (#520), #501's own excluded (the task imports it), one name per line.
LATE = os.path.join(HERE, "indep_ell3_544_forbidden.txt")


def local_imports(path):
    tree = ast.parse(open(path).read())
    names = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            names.update(a.name.split(".")[0] for a in n.names)
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            names.add(n.module.split(".")[0])
    return names


def closure(roots, plant=None):
    seen, todo, bad = {}, list(roots), []
    while todo:
        f = todo.pop()
        if f in seen:
            continue
        p = os.path.join(HERE, f)
        if not os.path.exists(p):
            bad.append(f"unresolved {f}")
            continue
        imps = local_imports(p)
        if plant and f == roots[0]:
            imps = imps | {plant}
        seen[f] = sorted(i for i in imps if os.path.exists(os.path.join(HERE, i + ".py")))
        todo.extend(i + ".py" for i in seen[f])
    return seen, bad


def main():
    args = sys.argv[1:]
    plant = None
    if args[:1] == ["--plant"]:
        plant, args = args[1], args[2:]
    roots = args or ROOTS
    forbid = list(FORBIDDEN)
    forbid += [x for x in open(LATE).read().split() if x]
    seen, bad = closure(roots, plant)
    # a planted name has no file; the closure resolves it only if it exists, so test names directly
    names = set(os.path.splitext(f)[0] for f in seen) | ({plant} if plant else set())
    hits = sorted(n for n in names if any(fnmatch.fnmatch(n, pat) for pat in forbid))
    for f in sorted(seen):
        print(f"{f}: " + (", ".join(seen[f]) if seen[f] else "(no local imports)"))
    for b in bad:
        print("BAD " + b)
    for h in hits:
        print("FORBIDDEN " + h)
    print("CHECK I " + ("FAIL" if (hits or bad) else "PASS") + f" {len(seen)} local scripts in the closure")
    sys.exit(1 if (hits or bad) else 0)


if __name__ == "__main__":
    main()
