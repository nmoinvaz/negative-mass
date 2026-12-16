"""#558's E side (README of negative-mass-raw I558-rpi5, checks E0 and E1): #557's `energy557_real` at a star of this task.

  gzero558_energy.py --key=G0|U0|U1|U2 [--mutate=swapab|c2|noH0p|csign|noi|drop_H0F|Ecut3|noBW] [--out=PREFIX] [--blind=1]

The star is registered as a mode of #556's tables, and #557's reader of #556's R1 record is pointed at runs/R1_<key>.json of this task (written by
gzero558_real.py cand).  Exit 0 when the per-mode checks hold, 1 otherwise, 2 on a crash, 3 when the prediction is not registered.
"""
import os
import sys

import gzero558_lib as G


def main():
    a = G.args()
    key = a['key']
    G.reg_gate()
    G.register_modes([key])
    import energy557_real as ER
    ER.R556 = G.RUNS
    argv = [f'--id={key}', f'--out={a.get("out", os.path.join(G.RUNS, "E_" + key + (("__m_" + a["mutate"]) if a.get("mutate") else "")))}']
    for k in ('mutate', 'blind', 'profile'):
        if k in a:
            argv.append(f'--{k}={a[k]}')
    return ER.main(argv)


if __name__ == '__main__':
    sys.exit(main())
