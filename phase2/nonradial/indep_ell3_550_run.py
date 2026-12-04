"""
#550 runner: runs one of #549's scripts (vcell, eval, noise) unchanged with indep_ell3_549_lib replaced by indep_ell3_550_lib.

  python indep_ell3_550_run.py vcell|eval|noise [--bg snap|new] <that script's arguments>

--bg (or I550_BG) selects the star (see indep_ell3_550_lib). The module swap is the only change; #549's script files are not edited.
A `~` in the value of --variant stands for a space (the job files split arguments at spaces): `v:R~x1.25` is `v:R x1.25`.
"""
import os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_550_lib as L550

SCRIPTS = dict(vcell='indep_ell3_549_vcell.py', eval='indep_ell3_549_eval.py', noise='indep_ell3_549_noise.py')


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in SCRIPTS:
        sys.exit(__doc__)
    name = SCRIPTS[sys.argv[1]]
    rest = sys.argv[2:]
    if '--bg' in rest:
        i = rest.index('--bg')
        os.environ['I550_BG'] = rest[i + 1]
        del rest[i:i + 2]
    for i in range(1, len(rest)):
        if rest[i - 1] == '--variant':
            rest[i] = rest[i].replace('~', ' ')
    sys.modules['indep_ell3_549_lib'] = L550
    sys.argv = [name] + rest
    runpy.run_path(os.path.join(HERE, name), run_name='__main__')


if __name__ == '__main__':
    main()
