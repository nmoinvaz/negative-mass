"""Step F, numeric side (#379): the reduction's Omega_7 (the closed form of the nominal run's log, zeta(5,3) from order9_reduce_mzv)
evaluated at DPS digits against #315's printed grid value of Omega_7 (the longest `Omega7 =` line of its order9_output.txt, read, not edited).
Usage: python omega7_g9_stepF_num.py RUN_LOG ORDER9_OUTPUT DPS [--mutate=NAME]
Exit 1 when the agreement is below min(DPS, printed decimals) - 5 digits. Mutations (each must fail the bar):
  shift   the evaluated value moved by 10^-(DPS - 60)
  z53conv zeta(5,3) evaluated as zeta(3,5) (the argument order of the double zeta value reversed)"""
import re
import sys

import mpmath as mp
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

import omega7_g9_mast as mast
import order9_reduce_mzv as mzv

MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)
if MUTATE == "z53conv":
    _orig = mzv.mzv_numeric
    mzv.mzv_numeric = lambda a, *r, **k: _orig(tuple(reversed(a)), *r, **k)

log, out315, dps = sys.argv[1], sys.argv[2], int(sys.argv[3])
loc = {"q": mast.Q_, "pi_": mast.PI_, "z3": mast.Z3_, "z5": mast.Z5_, "z7": mast.Z7_, "z53": mast.Z53_}
om7 = next(parse_expr(m.group(1), local_dict=loc) for l in open(log) if (m := re.match(r"\s+Omega_7 = (.*)$", l.rstrip("\n"))))
cand = [m.group(1) for l in open(out315) if (m := re.match(r"\s+Omega7 = (\d+\.\d+)\s*$", l))]
ref = max(cand, key=len)
n315 = len(ref.split(".")[1])
mp.mp.dps = dps + 20
v = mp.mpf(str(mast.num_consts(om7, dps)))
if MUTATE == "shift":
    v += mp.mpf(10) ** (-(dps - 60))
r = mp.mpf(ref)
d = -mp.log10(abs(v - r) / abs(r))
print(f"reduction's Omega_7 at {dps} digits: {mp.nstr(v, 60)}")
print(f"#315's printed Omega_7 ({n315} decimals):   {ref[:62]}")
print(f"digits of agreement: {float(d):.1f} (the printed value has {n315} decimals, the evaluation {dps} digits)")
bar = min(dps, n315) - 5
ok = d >= bar
print(f"RESULT: {'agrees' if ok else 'DOES NOT AGREE'} (bar {bar} digits)")
sys.exit(0 if ok else 1)
