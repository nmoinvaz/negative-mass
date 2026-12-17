"""X1 of #15: planted check of the Riemann-based news extraction c,uu = lim r R_{t th t th} (signature +---, g = eta + h)
on the TT field of a time-dependent axisymmetric quadrupole, whose news is known in closed form:
  Q_ij = q(t)(zz - delta/3),  h^{(-+++)}_ij = (2/r) Lambda_{ij,kl} Qddot_kl(t-r),  h^{(+---)} = -h^{(-+++)},
  c = Qddot^TT_{th th} = (1/2) qddot sin^2(th),  c,uu = (1/2) q'''' sin^2(th).
usage: python news_factor15_extract.py [--mutate=sign|factor2|wrong_e]   exit 0 pass, 1 fail, 2 mutation fires nothing
"""
import sys
import mpmath as mp
from news_factor15_lib import news_S

mutate = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        mutate = arg.split("=", 1)[1]
        assert mutate in ("sign", "factor2", "wrong_e"), mutate

r0 = mp.mpf(10)**10
q = lambda x: mp.e**(-x*x/2)
qdd = lambda x: (x*x - 1)*q(x)
q4 = lambda x: (x**4 - 6*x*x + 3)*q(x)


def make_h(th):
    sth, cth = mp.sin(th), mp.cos(th)
    def hfun(t, X, z):
        r = mp.sqrt(X*X + z*z)
        n = [X/r, mp.mpf(0), z/r]
        P = [[(1 if i == j else 0) - n[i]*n[j] for j in range(3)] for i in range(3)]
        zh = [0, 0, 1]
        Qdd = [[qdd(t - r)*(zh[i]*zh[j] - (mp.mpf(1)/3 if i == j else 0)) for j in range(3)] for i in range(3)]
        # TT projection: P_ik P_jl Q_kl - 1/2 P_ij P_kl Q_kl
        PQP = [[sum(P[i][k]*Qdd[k][l]*P[j][l] for k in range(3) for l in range(3)) for j in range(3)] for i in range(3)]
        trPQ = sum(P[k][l]*Qdd[k][l] for k in range(3) for l in range(3))
        h = mp.zeros(4, 4)
        idx = (1, 2, 3)
        for i in range(3):
            for j in range(3):
                h[idx[i], idx[j]] = -(2/r)*(PQP[i][j] - P[i][j]*trPQ/2)   # (+---): minus
        if mutate == "sign":
            h = -h
        if mutate == "factor2":
            h = 2*h
        return h
    return hfun


ok_all = True
print(f"mutation: {mutate}   r = {r0}")
worst = mp.mpf(0)
for u in (mp.mpf(x) for x in ("-1.5", "-0.4", "0.3", "1.1")):
    for th in (mp.mpf("0.6"), mp.mpf("1.3")):
        t = u + r0
        X, z = r0*mp.sin(th), r0*mp.cos(th)
        e = (mp.cos(th), -mp.sin(th))
        if mutate == "wrong_e":
            e = (mp.sin(th), mp.cos(th))     # radial, not transverse
        S = news_S(make_h(th), t, X, z, e)
        got = r0*S
        want = q4(u)*mp.sin(th)**2/2
        rel = abs(got - want)/abs(want)
        worst = max(worst, rel)
        print(f"  u={mp.nstr(u,3)} th={mp.nstr(th,3)}  c,uu from Riemann {mp.nstr(got,12)}  closed form {mp.nstr(want,12)}  rel {mp.nstr(rel,3)}")
ok = worst < mp.mpf(10)**-8
print(f"X1 worst rel error {mp.nstr(worst,4)}  {'PASS' if ok else 'FAIL'}")
if mutate is not None and ok:
    print("MUTATION FIRED NOTHING")
    sys.exit(2)
sys.exit(0 if ok else 1)
