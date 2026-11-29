"""Issue #378: the weight-8 double zeta values in the basis of order9_reduce_mzv.py, each against the iterated-integral evaluator.
python3 order9_reduce_zeta62.py
Prints zeta(s, 8 - s) for s = 2 .. 7 as a polynomial in Z2 = zeta(2), Z3, Z5, Z53 = zeta(5, 3), and the difference from the evaluator (60 digits).
At weight 8 the relations leave one value free modulo products; zeta(6, 2) = 2 Z3 Z5 - (42/125) Z2^4 - (2/5) Z53, so it is not an extra basis element."""
import sys

import mpmath as mp

import order9_reduce_mzv as M

mp.mp.dps = 70
M.setup(None)
VAL, infos = M.reduce_all(8)
C = M.numeric_consts(70)
bad = 0
for s in range(2, 8):
    p = VAL[(s, 8 - s)]
    terms = " ".join(f"{c:+}*" + "*".join(f"{n}^{e}" for n, e in zip(M.SYMS, ex) if e) for ex, c in sorted(p.d.items()))
    val = sum(mp.mpf(c.numerator) / c.denominator * mp.fprod(c0 ** e for c0, e in zip(C, ex)) for ex, c in p.d.items())
    diff = abs(val - M.mzv_numeric((s, 8 - s)))
    bad += diff > mp.mpf(10) ** -50
    print(f"zeta({s},{8 - s}) = {terms}   |difference from the evaluator| = {mp.nstr(diff, 3)}")
print("ZETA62", "PASS" if not bad else "FAIL")
sys.exit(1 if bad else 0)
