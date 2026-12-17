#!/usr/bin/env python3
"""Check of a formula quoted from a source read in #17: Bicak 1968 eq. (26) as printed in the Pravda-Pravdova review
(gr-qc/0003067, sec. 3.3, "The news function")

    c,u = (1 - Bbar + alpha_bar,U sin^2 th) / (2 Bbar sin^2 th),    e^mu = 1 + alpha_bar/R + ...,  e^lam = Bbar + ...

at fixed flat retarded time U = t - R and angle th. Two inputs:

  C  planted control, known answer. The review prints alpha_bar, Bbar for the small-mass C-metric and, separately, the news
     (cup) for u > 0 and (cum) for u < 0. Formula (26) applied to the printed alpha_bar, Bbar must return those news.
  N  the Bonnor-Swaminarayan (BS) pair of the review (h2 = h, h1 = h + eps, a1, a2, k = 1). alpha_bar and Bbar are read off the
     exact BS metric functions at very large R; (26) gives c,u, compared with the review's printed O(eps^3) news (cuBSZ)
     eps^3 3u sin^2 th / (2h (u^2 + 2h sin^2 th)^(5/2)).

Declared before the run:
  C passes when |c,u/m - printed/m| <= 1e-9 relative at 8 points (4 values of U of both signs, 2 angles).
  N passes when the ratio (26)-news / printed news is constant over 8 points to 1e-8. The value of the ratio (+1 or -1)
  is the measurement. The script exits 1 when C or the constancy fails.

What the check shares with #15 (news_factor15_direct.py): the BS metric functions lam, mu as printed in gr-qc/9806114
(news_factor15_lib.lam_mu). What it does not share: the news extraction (here the quoted formula (26), there the Riemann
tensor of the exact metric).

  W  the review's two-branch form of the BS news (K,w with a sign change at u < 0, cuBSZ lines 2 and 3) equals the one-line
     form eps^3 3u sin^2 th / (2h (u^2 + 2h sin^2 th)^(5/2)) at 8 points of both signs, to 1e-30 relative.
  M  the review's total Bondi mass (mfree) is odd in u (to 1e-30) and satisfies dm/du = -(1/2) int_0^pi c,u^2 sin th dth on both
     branches, u = +-0.5, +-2 (the flux law the repo uses in bondi_mass_check.py), to 1e-12 relative. The derivative is a
     central difference of step 1e-12 at 60 digits.

Mutations (each must fail one of the checks): flip_dalpha (sign of the alpha_bar,U term), drop_B (Bbar set to 1),
swap_a (a1 and a2 exchanged in the BS metric), wrong_pow (the printed C-metric alpha_bar with an exponent 3/2),
w_nosign (no sign change of K,w at u < 0), m_flip (sign of the second term of mfree reversed).
"""
import argparse
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import news_factor15_lib as lib  # noqa: E402  (sets mp.dps = 150)

mp.mp.dps = 260
MUTATIONS = ("flip_dalpha", "drop_B", "swap_a", "wrong_pow", "w_nosign", "m_flip")


def news26(alpha_bar_fn, Bbar_fn, U, th, mutate=None, dU=mp.mpf(10)**-8):
    """c,u from formula (26): derivative of alpha_bar in U by a central difference of step dU."""
    s2 = mp.sin(th)**2
    dal = (alpha_bar_fn(U + dU, th) - alpha_bar_fn(U - dU, th))/(2*dU)
    if mutate == "flip_dalpha":
        dal = -dal
    B = Bbar_fn(U, th)
    if mutate == "drop_B":
        B = mp.mpf(1)
    return (1 - B + dal*s2)/(2*B*s2)


# ---------- C: C-metric of the review, small mass (printed alpha_bar, Bbar, and printed news) ----------
def c_alpha(m, A, mutate):
    p = mp.mpf(3)/2 if mutate == "wrong_pow" else mp.mpf(1)/2

    def f(U, th):
        return -2*m/(A*A*U*U + mp.sin(th)**2)**p
    return f


def c_B(m, A):
    def f(U, th):
        s2 = mp.sin(th)**2
        q = mp.sqrt(A*A*U*U + s2)
        return 1 - 4*m*A*s2*(s2 - U*A*q + A*A*U*U)/((A*A*U*U + s2)*(2*U*U*A*A - 2*U*A*q + s2))
    return f


def c_printed(m, A, u, th):
    """(cup) for u > 0, (cum) for u < 0, with w = sin(th)/u."""
    w = mp.sin(th)/u
    q = mp.sqrt(A*A + w*w)
    if u > 0:
        return -m*A*(A - 2*q)*w*w/(u*u*(A*A + w*w)**mp.mpf(1.5)*(2*A*A - 2*q*A + w*w))
    return m*A*(A + 2*q)*w*w/(u*u*(A*A + w*w)**mp.mpf(1.5)*(2*A*A + 2*q*A + w*w))


# ---------- N: BS pair, alpha_bar and Bbar read off the exact metric at large R ----------
def bs_limits(eps, h, mutate, Rs):
    a1, h1, a2, h2, k = lib.params20(eps, h, mutate="swap_a" if mutate == "swap_a" else None)

    def point(U, th):
        t = U + Rs
        return t, Rs*mp.sin(th), Rs*mp.cos(th)

    def alpha_bar(U, th):
        t, rho, z = point(U, th)
        lam, mu = lib.lam_mu(t, rho, z, a1, h1, a2, h2, k)
        return Rs*(mp.e**mu - 1)

    def Bbar(U, th):
        t, rho, z = point(U, th)
        lam, mu = lib.lam_mu(t, rho, z, a1, h1, a2, h2, k)
        return mp.e**lam
    return alpha_bar, Bbar


def bs_printed(eps, h, u, th):
    return eps**3*3*u*mp.sin(th)**2/(2*h*(u*u + 2*h*mp.sin(th)**2)**mp.mpf(2.5))


def news_wform(eps, h, u, th, mutate=None):
    """The review's K,w/u^2 with the sign change at u < 0."""
    w = mp.sin(th)/u
    v = eps**3*3*w*w/(2*h*(1 + 2*h*w*w)**mp.mpf(2.5))/(u*u)
    if u < 0 and mutate != "w_nosign":
        v = -v
    return v


def mfree(eps, h, u, mutate=None):
    """Total Bondi mass, review eq. (mfree); epsbar = 3 eps^3/(2^6 h)."""
    eb = 3*eps**3/(64*h)
    t1 = (eb**2*u**3*(5*u**4 + 32*u*u*h + 64*h*h)/(4*h**mp.mpf(3.5)*(u*u + 2*h)**mp.mpf(3.5))*mp.sqrt(2)
          * (-mp.log(u*u) + mp.log(abs(-2*mp.sqrt(2*h)*mp.sqrt(u*u + 2*h) + u*u + 4*h))))
    t2 = eb**2*(u*u + 4*h)*(15*u**4 + 16*u*u*h + 32*h*h)/(3*h**3*u*(u*u + 2*h)**3)
    if mutate == "m_flip":
        t2 = -t2
    return t1 + t2


def flux(eps, h, u):
    """(1/2) int_0^pi c,u^2 sin th dth with the one-line news."""
    return mp.quad(lambda th: bs_printed(eps, h, u, th)**2*mp.sin(th), [0, mp.pi/2, mp.pi])/2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", choices=MUTATIONS)
    a = ap.parse_args()
    mut = a.mutate
    pts = [(mp.mpf(u), mp.mpf(th)) for u in ("0.7", "2.3", "-0.7", "-2.3") for th in ("0.6", "1.3")]
    fails = []

    m = mp.mpf(10)**-40
    A = mp.mpf("0.9")
    al, B = c_alpha(m, A, mut), c_B(m, A)
    print("C  planted: formula (26) on the review's printed C-metric alpha_bar, Bbar vs printed news (cup)/(cum)")
    worst = mp.mpf(0)
    for u, th in pts:
        got = news26(al, B, u, th, mut)/m
        want = c_printed(m, A, u, th)/m
        rel = abs(got - want)/abs(want)
        worst = max(worst, rel)
        print(f"   u={mp.nstr(u, 3):>5} th={mp.nstr(th, 3)}  (26)/m={mp.nstr(got, 12):>20}  printed/m={mp.nstr(want, 12):>20}"
              f"  rel={mp.nstr(rel, 3)}")
    okC = worst <= mp.mpf(10)**-9
    print(f"   worst rel {mp.nstr(worst, 3)}  {'PASS' if okC else 'FAIL'}")
    if not okC:
        fails.append("C")

    eps, h, Rs = mp.mpf(10)**-15, mp.mpf("1.3"), mp.mpf(10)**60
    al, B = bs_limits(eps, h, mut, Rs)
    print("N  BS pair: formula (26) on alpha_bar, Bbar of the exact metric vs printed (cuBSZ); eps = 1e-15, R = 1e60")
    ratios = []
    for u, th in pts:
        got = news26(al, B, u, th, mut)
        want = bs_printed(eps, h, u, th)
        r = got/want
        ratios.append(r)
        print(f"   u={mp.nstr(u, 3):>5} th={mp.nstr(th, 3)}  (26)/eps^3={mp.nstr(got/eps**3, 12):>20}"
              f"  printed/eps^3={mp.nstr(want/eps**3, 12):>20}  ratio={mp.nstr(r, 12)}")
    spread = max(ratios) - min(ratios)
    okN = spread <= mp.mpf(10)**-8
    print(f"   ratio spread {mp.nstr(spread, 3)}  {'PASS (constant)' if okN else 'FAIL (not constant)'};"
          f" ratio = {mp.nstr(sum(ratios)/len(ratios), 10)}")
    if not okN:
        fails.append("N")

    h = mp.mpf("1.3")
    eps = mp.mpf("0.01")
    print("W  two-branch form of the review vs one-line form")
    worstW = mp.mpf(0)
    for u, th in pts:
        a = news_wform(eps, h, u, th, mut)
        b = bs_printed(eps, h, u, th)
        worstW = max(worstW, abs(a - b)/abs(b))
    okW = worstW <= mp.mpf(10)**-30
    print(f"   worst rel {mp.nstr(worstW, 3)}  {'PASS' if okW else 'FAIL'}")
    if not okW:
        fails.append("W")

    print("M  mfree: odd in u, and dm/du = -flux on both branches (eps = 0.01, h = 1.3)")
    mp.mp.dps = 60
    worstO = mp.mpf(0)
    worstD = mp.mpf(0)
    for u in (mp.mpf("0.5"), mp.mpf("2")):
        mo = mfree(eps, h, u, mut)
        worstO = max(worstO, abs(mfree(eps, h, -u, mut) + mo)/abs(mo))
        for uu in (u, -u):
            d = mp.mpf(10)**-12
            dm = (mfree(eps, h, uu + d, mut) - mfree(eps, h, uu - d, mut))/(2*d)
            fl = flux(eps, h, uu)
            rel = abs(dm + fl)/fl
            worstD = max(worstD, rel)
            print(f"   u={mp.nstr(uu, 3):>5}  m={mp.nstr(mfree(eps, h, uu, mut), 10):>16}  dm/du={mp.nstr(dm, 10):>16}"
                  f"  -flux={mp.nstr(-fl, 10):>16}  rel={mp.nstr(rel, 3)}")
    okM = worstO <= mp.mpf(10)**-30 and worstD <= mp.mpf(10)**-12
    print(f"   oddness worst rel {mp.nstr(worstO, 3)}, flux law worst rel {mp.nstr(worstD, 3)}  {'PASS' if okM else 'FAIL'}")
    if not okM:
        fails.append("M")
    if fails:
        print("FAIL:", ",".join(fails))
        sys.exit(1)
    print("all checks pass")


if __name__ == "__main__":
    main()
