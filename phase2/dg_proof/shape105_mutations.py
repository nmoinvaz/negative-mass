"""
Mutation driver for the #105 scripts (same rule as check_mutations.py): each script runs unmutated (must exit 0) and
once per mutation (must exit non-zero), one process at a time, and the failing check names are printed.
Usage: python3 shape105_mutations.py [script ...]     (default: all)
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

PLAN = {
    'shape105_proof.py': ([], ['rho1', 'vs', 'nf', 'bern', 'toy']),
    'shape105_sturm.py': (['--lmax', '30', '--smax', '8'], ['coef', 'sign', 'planted']),
    'shape105_limit.py': ([], ['planted', 'beta', 'window', 'eta']),
}

want = sys.argv[1:] or list(PLAN)
bad = []
for script in want:
    extra, muts = PLAN[script]
    env = dict(os.environ, OMP_NUM_THREADS='1')
    pr = subprocess.run([PY, os.path.join(HERE, script)] + extra, capture_output=True, text=True, env=env)
    print(f"{script:20s} unmutated{' ' * 10}: exit {pr.returncode}  {'OK' if pr.returncode == 0 else 'UNEXPECTED'}", flush=True)
    if pr.returncode != 0:
        bad.append((script, 'unmutated'))
    for mu in muts:
        pr = subprocess.run([PY, os.path.join(HERE, script)] + extra + [f'--mutate={mu}'], capture_output=True, text=True, env=env)
        fired = [ln.split()[1].rstrip(':') for ln in pr.stdout.splitlines() if ln.startswith('FAIL')]
        crash = 'Traceback' in pr.stderr
        print(f"{script:20s} --mutate={mu:9s}: exit {pr.returncode}  {'fires' if pr.returncode != 0 else 'DOES NOT FIRE'}"
              f"  failed checks {fired}{'  (crashed)' if crash else ''}", flush=True)
        if pr.returncode == 0 or crash:
            bad.append((script, mu))
print("all mutations fire and every unmutated run passes" if not bad else f"PROBLEMS: {bad}")
sys.exit(1 if bad else 0)
