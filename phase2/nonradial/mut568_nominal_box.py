"""#568, the byte-identity check of the box part: box_part of #552 and of #551 on fixed analytic D, one line per (module, zero, mutation).

  python mut568_nominal_box.py [--only-old=1]   > FILE

Run before and after the edit that adds box_n4; the lines of the old mutations must be identical (diff).  --only-old=1 prints
the old mutations only (the default prints box_n4 too when the module has it).  D has two simple zeros: the root p (the box is
about it) and a second one 0.3 away.  Exit 0.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_touch551_cls as C551  # noqa: E402
import compact_polar_upper552 as U552  # noqa: E402
sys.argv = _argv

OLD = (None, "box_shift", "box_conj", "box_coarse", "box_w_fixed")
ZEROS = (3e-9 + 0.4j, -3e-9 + 0.4j, 2e-8 + 0.4j, -2e-8 + 0.4j, 3e-7 + 0.4j, -1e-12 + 0.4j)


def D_of(p):
    q = p + 0.3
    return lambda s: (s - p) * (s - q) * (1.0 + 0.2 * (s - p)) * 1e3


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    for name, mod in (("upper552", U552), ("touch551_cls", C551)):
        muts = list(OLD)
        if not arg.get("only-old") and "box_n4" in mod.STAR_MUT:
            muts.append("box_n4")
        for p in ZEROS:
            for m in muts:
                if m == "box_w_fixed" and name == "touch551_cls":
                    continue                                            # #551's box has a fixed half-width already and no such mutation
                out = mod.box_part(D_of(p), p, m)
                print(json.dumps(dict(module=name, p=[p.real, p.imag], mutate=m, box=out), sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
