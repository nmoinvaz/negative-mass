"""
Mutation driver for the #109 scripts.  Each script runs unmutated (must exit 0) and once per mutation (must exit non-zero),
one process at a time, one thread.  The two long scripts run their mutations with --lmax 16, where each mutation acts.
Usage: python3 overlap109_mutations.py [script ...]     (default: all)
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

PLAN = {
    # script: (args for the unmutated run, args for the mutated runs, [mutations])
    'overlap109_symbolic.py': ([], [], ['ric', 'phi', 'coth', 'vz', 'nz', 'deps', 'vplus', 'xlow', 'om', 'tail', 'P', 'asm']),
    'overlap109_planted.py': ([], [], ['frozen', 'restart', 'noR', 'loose']),
    'overlap109_bound.py': (['--lmax', '16'], ['--lmax', '16'], ['x1', 'rneg', 'frozen', 'sup', 'omega', 'loose']),
    'overlap109_uniform.py': (['--lmax', '16'], ['--lmax', '16'], ['loose', 'eps', 'omega', 'P', 'Ldelta']),
}

want = sys.argv[1:] or list(PLAN)
bad = []
env = dict(os.environ, OMP_NUM_THREADS='1')
for script in want:
    base, extra, muts = PLAN[script]
    t0 = time.time()
    p = subprocess.run([PY, os.path.join(HERE, script)] + base, capture_output=True, text=True, env=env)
    print(f"{script:24s} unmutated{' ' + ' '.join(base) if base else ''}: exit {p.returncode}  "
          f"{'OK' if p.returncode == 0 else 'UNEXPECTED'}  ({time.time() - t0:.0f} s)", flush=True)
    if p.returncode != 0:
        bad.append((script, 'unmutated'))
    for mu in muts:
        t0 = time.time()
        p = subprocess.run([PY, os.path.join(HERE, script)] + extra + [f'--mutate={mu}'], capture_output=True, text=True, env=env)
        fired = [ln.split('  ')[1][:70] for ln in p.stdout.splitlines() if ln.startswith('FAIL')]
        print(f"{script:24s} --mutate={mu:8s}: exit {p.returncode}  {'fires' if p.returncode != 0 else 'DOES NOT FIRE'}"
              f"  ({time.time() - t0:.0f} s)  failed: {'; '.join(fired) if fired else (p.stderr.strip().splitlines() or [''])[-1][:80]}",
              flush=True)
        if p.returncode == 0:
            bad.append((script, mu))
print("all mutations fire and every unmutated run passes" if not bad else f"PROBLEMS: {bad}")
sys.exit(1 if bad else 0)
