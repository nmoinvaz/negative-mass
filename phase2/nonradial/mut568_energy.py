"""#568's star E job: #559's `chain559_energy` (#558's `gzero558_energy`, #557's `energy557_real` at a star of the c03 or c04 chain) with E1 and the
settled bar in the exit status.

  mut568_energy.py --key=c03_1.1281 [--mutate=swapab|c2|noH0p|noi|csign|Ecut3|noBW] [--out=PREFIX] [--e1=BAR|off] [--settled=BAR|off]

Exit 0 when E0 (the per-mode checks), E1 (E < 0 and |ratio - 1| <= 0.05, #558's GOLDEN_BAR) and the settled bar (E spread <= 0.10, #557's A1) hold;
1 when one fails, 2 on a crash, 3 when the mutation is refused.  The settled reading against 0.01 is printed beside it, report only.
--e1=off at a star where C-S is not resolved (G0: the ratio is reported without a bar).

mutation -> check that fires it:  swapab c2 noH0p noi csign -> E0;  noBW -> E1;  Ecut3 -> SETTLED.
drop_H0F is refused: at a star the H0-F cross term is about 5e-4 of E (ratio 1.0003, inside E1 and every other check of this job), so no bar here can
fail on it without failing the nominal.  It fires G1 (energy557_gate.py --mutate=drop_H0F) and E1 at the low-sigma modes (energy557_real.py --e1=0.05)."""
import sys

import chain559_lib  # noqa: F401  (first: repoints gzero558_lib)
import energy557_real as ER
import gzero558_energy as GE

E1_BAR = 0.05          # gzero558_lib.GOLDEN_BAR
SETTLED_BAR = 0.10     # energy557_summary.SPREAD, #557's A1
SETTLED_NOTE = 0.01
RETIRED = ('drop_H0F',)
FIRES = {'swapab': 'E0', 'c2': 'E0', 'noH0p': 'E0', 'noi': 'E0', 'csign': 'E0', 'noBW': 'E1', 'Ecut3': 'SETTLED'}


def main(argv):
    keep, bars = [], {'e1': E1_BAR, 'settled': SETTLED_BAR}
    for x in argv:
        k, _, v = x[2:].partition('=') if x.startswith('--') else ('', '', '')
        if k in bars:
            bars[k] = None if v == 'off' else float(v)
        else:
            keep.append(x)
    mut = next((x[len('--mutate='):] for x in keep if x.startswith('--mutate=')), None)
    if mut in RETIRED:
        print('mutation %s: refused (retired from the star E job; see the docstring of mut568_energy.py)' % mut)
        return 3
    ER.E1_BAR, ER.SETTLED_BAR, ER.SETTLED_NOTE = bars['e1'], bars['settled'], SETTLED_NOTE
    sys.argv[1:] = keep
    rc = GE.main()
    if mut in FIRES:
        c = ER.LAST_CHECKS
        failed = [k for k in ('E0', 'E1', 'SETTLED') if k in c and not c[k]]
        print('mutation %s: named check %s %s; failed checks %s; exit %d' % (
            mut, FIRES[mut], 'FAILS (fired)' if FIRES[mut] in failed else 'passes (NOT FIRED)', failed or 'none', rc))
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
