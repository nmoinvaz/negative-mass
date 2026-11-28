#!/usr/bin/env python3
"""#291's throat_tail.py at another normal amplitude B (#304): sets its B0, TAG and bracket key, then calls its main() unchanged.

    python3 throat_tail_b.py --B=0.01 pstar  --h=0.01 --k=K --out=DIR
    python3 throat_tail_b.py --B=0.01 member --h=0.01 --e=12 --k=K --out=DIR --pstar=ROOT

The runs land where throat_tail.py puts them, under G_B<B> instead of G_B0.02. The brackets are #291's (the ±0.01 family);
p*_h scales as B^2 (#255), so they contain p*_h at B = 0.01 to 0.03.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def main():
    argv = sys.argv[1:]
    bs = [a for a in argv if a.startswith("--B=")]
    if len(bs) != 1:
        raise SystemExit(__doc__)
    bval = float(bs[0].split("=", 1)[1])
    import throat_tail as tt
    tt.B0 = bval
    tt.TAG = f"G_B{bval:g}"
    tt.b.BRACKET[(tt.FAM, bval)] = tt.BRACKETS[0]
    print(f"throat_tail_b.py: B = {bval:g}, TAG {tt.TAG}", flush=True)
    sys.argv = [os.path.join(HERE, "throat_tail.py")] + [a for a in argv if not a.startswith("--B=")]
    tt.main()


if __name__ == "__main__":
    main()
