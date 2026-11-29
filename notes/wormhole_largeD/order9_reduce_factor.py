"""Issue #378: the zeta(5,3) coefficients of the derived weight-8 masters, with prime factorizations.
python3 order9_reduce_factor.py TABLE.json
TABLE.json is the --out file of order9_reduce.py table (master name -> closed form in pi_, z3, z5, z7, z53).
Reads nothing else: no value of #315 enters here."""
import json
import sys

import sympy as sp

pi_, z3, z5, z7, z53 = sp.symbols("pi_ z3 z5 z7 z53", real=True)
FREE = ["lt^2*th*C*P12", "lt^3*C*K2", "lt^3*th^3*C", "lt^4*th*K2", "lt^5*D3", "lt^5*th*C"]
tab = json.load(open(sys.argv[1]))
rows = []
for name, ex in tab.items():
    e = sp.sympify(ex, locals={"pi_": pi_, "z3": z3, "z5": z5, "z7": z7, "z53": z53})
    c = sp.expand(e / pi_).coeff(z53, 1)
    if c != 0:
        assert sp.expand(c).free_symbols == set(), (name, c)       # the coefficient of zeta(5,3) in master/pi is a rational
        rows.append((name, sp.Rational(c)))
print(f"zeta(5,3) enters {len(rows)} of {len(tab)} derived masters; its coefficient in master/pi (a rational):")
for name, c in rows:
    if name in FREE:
        print(f"  free  {name:16s} {str(c):>14s}  = {sp.factorrat(c)}")
primes = {}
for name, c in rows:
    for p in sp.factorint(abs(c.p)):
        primes[p] = primes.get(p, 0) + 1
    for p in sp.factorint(c.q):
        primes[p] = primes.get(p, 0) + 1
print("primes in the numerators and denominators of the", len(rows), "coefficients (count of coefficients each divides):", dict(sorted(primes.items())))
nums = sorted({abs(c.p) for _, c in rows})
print("distinct numerators:", len(nums), "; largest numerator:", nums[-1], "=", sp.factorint(nums[-1]))
print("denominators dividing 2^a 3^b 5^c only:", all(set(sp.factorint(c.q)) <= {2, 3, 5} for _, c in rows))
print("coefficients divisible by 101 in the numerator:", sum(1 for _, c in rows if c.p % 101 == 0))
