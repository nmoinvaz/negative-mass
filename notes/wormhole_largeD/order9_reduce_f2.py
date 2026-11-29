"""Issue #378, criterion F2: every derived master that carries zeta(5,3), its coefficient and the prime factors.
python3 order9_reduce_f2.py TABLE.json
TABLE.json is the --out file of order9_reduce.py table (master name -> closed form in pi_, z3, z5, z7, z53).
A listing, not a check, apart from two assertions: a master with zeta(5,3) has a closed form of weight 9
(pi_ 1, z3 3, z5 5, z7 7, z53 8; the value of a weight-8 master is pi x a weight-8 constant), and the
coefficient is a rational. Reads nothing else: no value of #315 enters here."""
import json
import sys

import sympy as sp

pi_, z3, z5, z7, z53 = sp.symbols("pi_ z3 z5 z7 z53", real=True)
W = {pi_: 1, z3: 3, z5: 5, z7: 7, z53: 8}
tab = json.load(open(sys.argv[1]))
rows = []
for name, ex in tab.items():
    e = sp.expand(sp.sympify(ex, locals={"pi_": pi_, "z3": z3, "z5": z5, "z7": z7, "z53": z53}))
    c = sp.expand(e / pi_).coeff(z53, 1)
    if c == 0:
        continue
    assert c.free_symbols == set(), (name, c)
    ws = {sum(W[s] * sp.degree(t, s) for s in W) for t in sp.Add.make_args(e)}
    assert ws == {9}, (name, ws)
    rows.append((name, sp.Rational(c)))
rows.sort(key=lambda r: (abs(r[1].p), r[1].q, r[0]))
print(f"{len(rows)} masters carry zeta(5,3); coefficient c of pi*zeta(5,3), sorted by |numerator|:")
for name, c in rows:
    print(f"  {name:26s} {str(c):>12s}  = {sp.factorrat(c)}")


def v(p, n):
    return sp.multiplicity(p, n) if n != 0 else 0


print("2-adic valuation of the coefficients: min", min(v(2, c.p) - v(2, c.q) for _, c in rows),
      "max", max(v(2, c.p) - v(2, c.q) for _, c in rows),
      "; largest power of 2 in a numerator", max(v(2, c.p) for _, c in rows),
      "in a denominator", max(v(2, c.q) for _, c in rows))
print("coefficients with an odd numerator prime above 41 :", sum(1 for _, c in rows if any(p > 41 for p in sp.factorint(c.p))))
print("coefficients divisible by 101 in the numerator:", sum(1 for _, c in rows if c.p % 101 == 0))
print("coefficients with the numerator a power of 2 times 101:", sum(1 for _, c in rows if c.p % 101 == 0 and (c.p // 101) & ((c.p // 101) - 1) == 0))
print("smallest coefficient", min(c for _, c in rows), "; largest", max(c for _, c in rows),
      "; negative:", sum(1 for _, c in rows if c < 0), "positive:", sum(1 for _, c in rows if c > 0))
