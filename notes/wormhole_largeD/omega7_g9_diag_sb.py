"""Post hoc diagnostic of the failed SB (issue #379): the 12 terms of the sum of the boundary terms, and the sum with Jmx at its closed form
Jmx = 2<C^2> - <lt^4> = -49 pi^5/1440. Not a declared check. Run from notes/wormhole_largeD: python omega7_g9_diag_sb.py"""
import sys

import sympy as sp

import omega7_g9 as D
import omega7_g9_red as red

red.D = sys.modules["omega7_g9"]
bc = red.BC()
tot = bc.Bsum.as_expr()
print(f"sum of the {len(bc.Bs)} boundary terms: {len(list(bc.Bsum.terms()))} terms")
for t in sp.Add.make_args(sp.expand(tot)):
    print("  ", t)
Jmx, pi_ = sp.symbols("Jmx pi_")
after = sp.expand(tot.subs(Jmx, -sp.Rational(49, 1440) * pi_**5))
print("with Jmx = -49 pi^5/1440:", after)
