#!/usr/bin/env python3
"""The closure obstruction near eta = 0 on #349's F(0) = +-1 family and on the even series, with #347's pair code (issue #428).

Metric ds^2 = -dt^2 + (dx + u dt)^2 + d rho^2 + rho^2 d phi^2, u = F(x/rho), eta = x/rho. Where det R_3 = 0 the Ricci
tensor is R = (k m + m k)/4 for two covectors, and rho^3 O+-, the coefficients of dt ^ dx ^ d rho in k ^ dk and m ^ dm
with k_rho = m_rho = u_rho, are evaluated at rho = 1, x = eta. conical_closure_eta0.md (#349) expands them around eta = 0
on three families through eta = 0: the analytic family F(0) = f not in {0, +-1} (checked in #376), the family F(0) = +-1,
F'(0) = g (one parameter), and one even solution F = 1 + 2/5 eta^2 + ... This script recomputes the last two with the
code of conical_closure_eta0_ind.py (#376) and conical_closure_ind.py (#347), never with conical_closure.py (#172) and never
with conical_closure_eta0.py (#349, not opened).

Own here: the Taylor recursions of N = 8 det R_3 = 0 at F(0) = +-1. There the slope of order j in a_{j+2} vanishes, order j is
linear in a_{j+1} (F(0) = +-1, F'(0) = g) and the even solution has b_1 from a cubic at order 4 and a_{2k} at order 2k + 2.
Everything is found by an order-by-order solve from trial values, with the dependence on the next coefficient asserted.
Imported read-only from #376: the series layer around eta = 0 (d/d eta, the Ricci block on series, the pair, the Frobenius
coefficient, N from #347's Ricci tensor) and #376's guard checks; from #347: Ricci tensor, chain-rule jets, `Ser`, `direct_functions`.
Shared with #349: the metric, the normalization k_rho = m_rho = u_rho of #162/#172, the cubic N = 0 (both come from det R_3),
sympy. Typed comparison targets, not inputs: #349's printed series of rho^3 O+-, h = R_rho,rho and S11 on pm1, pm1m and even
(the excerpt TARGETS_349 below, verbatim from its output at d8a9313), #167's N, the statements of conical_global.md section 2
(F''(0) = f (1/6 - g^2); b_1 from 64 b^3 (5 b - 2); the printed even coefficients 2/5, -22/125, 998/10625).

Checks (each can fail, each has a --mutate control):
  ricci_guard, conical_guard, homog_guard, planted_bessel_guard, planted_eta_guard   #347's and #376's checks of the code used
  own_n          8 det R_3 at rho = 1 from the Ricci tensor equals the typed N of #167
  targets        the typed excerpt of #349's output equals the lines of its output file, by sha256 and line by line
  plant_jets     the recursions on a planted source N(F) = r(eta) with a known F (F(0) = 1, F(0) = -1, even) return the planted F
  plant_pair     planted blocks R = (k m + m k)/4 in the valuation regimes of pm1 and even: the pair is recovered, O+- exact
  taylor_pm1, taylor_pm1m, taylor_even   the jets: F''(0), slopes, N(F) = 0, order 4 cubic, the b_1 = 0 branch
  pair_pm1, pair_pm1m, pair_even         Delta, sqrt Delta, R = (k m + m k)/4 on six entries, valuations of O+-
  obstruction_pm1, obstruction_pm1m, obstruction_even   O+, O-, h, S11 against #349's printed series, exact, at 3 values of g
  points_pm1     the same at two further values of g on pm1
  symbolic_g     the same with g a symbol (an element of Q(g)): exact equality with the printed polynomials, pm1 and pm1m
  mirror         O+- of F(0) = -1 at g equal minus O+- of F(0) = +1 at -g, from this script's own series
  truncation     the leading coefficients of O- and O+ are known and final at the orders of F #349 prints, and from the first order
                 this script's series layer reports them known; K and K + 3 (even: K + 4) agree on the common range
  direct         full coordinate differentiation of the explicit truncated function at 100 digits against the series
Usage: conical_closure_eta0_ind2.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--logdir=DIR].
Exit 1 if a check fails or a control does not fire on exactly its declared checks."""
import hashlib
import importlib.util
import os
import re
import subprocess
import sys
import time
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R_ = sp.Rational

# name: (checks that must fail, what the mutation does); the declared sets are the effects computed in development runs
MUTATIONS = {
    "ric-gamma": (
        ("ricci_guard", "conical_guard", "planted_bessel_guard", "own_n", "plant_jets", "taylor_pm1", "taylor_pm1m",
         "taylor_even", "pair_pm1", "pair_pm1m", "pair_even", "obstruction_pm1", "obstruction_pm1m", "obstruction_even",
         "points_pm1", "symbolic_g", "mirror", "truncation", "direct"),
        "#347's Ricci tensor with the sign of the last quadratic Christoffel term flipped"),
    "jets-urr": (
        ("conical_guard", "homog_guard", "own_n", "plant_jets", "taylor_pm1", "taylor_pm1m", "taylor_even", "pair_even",
         "obstruction_pm1", "obstruction_pm1m", "obstruction_even", "points_pm1", "symbolic_g", "truncation", "direct"),
        "u_rho,rho = (2 eta F' - eta^2 F'')/rho^2 in the chain rule (#347)"),
    "frob-rho": (
        ("homog_guard", "planted_eta_guard", "plant_pair", "pair_pm1", "pair_pm1m", "pair_even", "obstruction_pm1",
         "obstruction_pm1m", "obstruction_even", "points_pm1", "symbolic_g", "direct"),
        "d_rho f = -f - f' (the factor eta dropped) in the rho = 1 evaluation of O (#347)"),
    "dir-norm": (("direct",), "the direct path normalized by 2 u_rho in place of u_rho (#347)"),
    "typed-n": (("own_n", "taylor_pm1", "taylor_pm1m", "taylor_even", "symbolic_g"), "the typed N of #167 with 7 F^2 F' eta in place of 6 F^2 F' eta in a2 (#376)"),
    "plant-pass": (("planted_eta_guard",), "#376's planted closed pair spoiled: k_x + eta"),
    "plant-fail": (("planted_eta_guard",), "#376's planted non-integrable delta replaced by 0"),
    "pair-vieta": (
        ("planted_eta_guard", "plant_pair", "pair_pm1", "pair_pm1m", "pair_even", "obstruction_pm1", "obstruction_pm1m",
         "obstruction_even", "points_pm1", "symbolic_g", "direct"),
        "the small root taken as the product of the dominant root and R_xx/R_rho,rho (#376)"),
    "norm2": (
        ("planted_eta_guard", "plant_pair", "pair_pm1", "pair_pm1m", "pair_even", "obstruction_pm1", "obstruction_pm1m",
         "obstruction_even", "points_pm1", "symbolic_g", "direct"),
        "kappa_rho = 2 u_rho in the pair (#376)"),
    "deta-prec": (("taylor_pm1", "taylor_pm1m", "pair_pm1", "pair_pm1m", "symbolic_g", "truncation"), "d/d eta keeps the known order of its argument in place of lowering it by 1 (#376)"),
    "tgt-typo": (("targets", "obstruction_pm1", "points_pm1", "symbolic_g"), "one typed coefficient of #349's printed pm1 O+ (eta^3) with a flipped sign inside the excerpt"),
    "tgt-pm1": (("obstruction_pm1", "points_pm1", "symbolic_g"), "the typed eta^0 coefficient of #349's printed pm1 O- with the opposite sign"),
    "tgt-pm1m": (("obstruction_pm1m", "symbolic_g"), "the typed eta^-1 coefficient of #349's printed pm1m S11 with the opposite sign"),
    "tgt-even": (("obstruction_even",), "the typed eta^6 coefficient of #349's printed even h with the opposite sign"),
    "jets-pm1-solve": (
        ("plant_jets", "taylor_pm1", "taylor_pm1m", "pair_pm1", "pair_pm1m", "obstruction_pm1", "obstruction_pm1m",
         "points_pm1", "symbolic_g"),
        "pm1 recursion: at order 2 the slope of order 1 is used"),
    "jets-pm1-a3": (
        ("plant_jets", "taylor_pm1", "taylor_pm1m", "pair_pm1", "pair_pm1m", "obstruction_pm1", "obstruction_pm1m",
         "points_pm1", "symbolic_g", "mirror"),
        "pm1 and pm1m: a_3 + 1"),
    "jets-pm1-a5": (
        ("plant_jets", "taylor_pm1", "taylor_pm1m", "pair_pm1", "pair_pm1m", "obstruction_pm1", "obstruction_pm1m",
         "points_pm1", "symbolic_g", "mirror"),
        "pm1 and pm1m: a_5 + 1"),
    "jets-pm1m-a4": (("plant_jets", "taylor_pm1m", "pair_pm1m", "obstruction_pm1m", "symbolic_g", "mirror"), "pm1m only: a_4 + 1"),
    "jets-even-b1": (("plant_jets", "taylor_even", "pair_even", "obstruction_even"), "even: b_1 = 1/2 in place of the root 2/5 of the order-4 cubic"),
    "jets-even-solve": (("plant_jets", "taylor_even", "pair_even", "obstruction_even"), "even recursion: at k = 3 the slope of k = 2 is used"),
    "jets-even-a6": (("plant_jets", "taylor_even", "pair_even", "obstruction_even"), "even: a_6 + 1"),
    "plantj-src": (("plant_jets",), "the planted source of plant_jets with a stray eta^6"),
    "plantp-pass": (("plant_pair",), "the planted small covector spoiled by a k_x term"),
    "plantp-fail": (("plant_pair",), "the planted delta of the big covector changed, the typed O kept"),
    "slope-typo": (("taylor_pm1", "taylor_pm1m", "symbolic_g"), "the typed slope 13 j (j + 1) g^3 in place of 12 j (j + 1) g^3"),
    "even-slope": (("taylor_even",), "the typed even slope 128/125 ((n + 2)^2 + 5) in place of + 4"),
    "even-cubic": (("taylor_even",), "the typed order-4 polynomial 64 B^3 (5 B - 3) in place of (5 B - 2)"),
    "even-b0": (("taylor_even",), "the typed b_1 = 0 branch coefficient -8193 C^3 in place of -8192 C^3"),
    "mir-sign": (("mirror",), "the mirror expected with O equal in place of O opposite"),
    "trunc-lead": (("truncation",), "the order of F at which the leading coefficients are expected known lowered to 2 (pm1) and 4 (even)"),
}

# the mutations that act inside conical_closure_eta0_ind.py (#376) or, through it, conical_closure_ind.py (#347)
E376_MUTS = ("ric-gamma", "jets-urr", "frob-rho", "dir-norm", "pair-vieta", "norm2", "deta-prec", "typed-n", "plant-pass", "plant-fail")

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")
KMAIN = int(OPTS.get("K", "12"))  # F(0) = +-1: a_0 .. a_K
KEVEN = int(OPTS.get("Keven", "14"))  # even series: a_0 .. a_K
KDIR = int(OPTS.get("Kdir", "8"))


def load376():
    keep = sys.argv
    sys.argv = [keep[0]] + ([f"--mutate={MUT}"] if MUT in E376_MUTS else [])
    try:
        spec = importlib.util.spec_from_file_location("e376", os.path.join(HERE, "conical_closure_eta0_ind.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["e376"] = m
        spec.loader.exec_module(m)
    finally:
        sys.argv = keep
    return m


e = load376()
cci = e.cci
Ser, kf, INF, Z = e.Ser, e.kf, e.INF, e.Z

# ================================================================ #349's printed series (typed targets), verbatim
OUT349 = "conical_closure_eta0_output.txt"
OUT349_SHA = "d4554c14965da9ecbfdf9a142634f5306de6df7522439179190f700560d7f750"  # the file at d8a9313
TARGETS_SHA = "7160751885c5a147ed11aa01b26d082bcef30be3b5335070e7d7e06adb54e15c"  # of the excerpt below, one \n after each line
TARGETS_349 = r'''
  family pm1 (jets through a_11):
      h: known below eta^13
        eta^2: g**2/2
        eta^3: -g*(6*g**2 - 1)/6
        eta^4: (864*g**4 - 228*g**2 + 19)/432
        eta^5: -(139968*g**6 - 42984*g**4 + 6753*g**2 - 370)/(34992*g)
        eta^6: (17915904*g**8 - 6224256*g**6 + 1198320*g**4 - 133880*g**2 + 5381)/(2239488*g**2)
        eta^7: -(145118822400*g**10 - 55862161920*g**8 + 12253381920*g**6 - 1773874800*g**4 + 151808250*g**2 - 4738589)/(9069926400*g**3)
        eta^8: (94036996915200*g**12 - 39508330659840*g**10 + 9644332677120*g**8 - 1614524114880*g**6 + 187150077360*g**4 - 12800714268*g**2 + 320276171)/(2938656153600*g**4)
        eta^9: -(110587508372275200*g**14 - 50158679507435520*g**12 + 13394441844541440*g**10 - 2509675878251520*g**8 + 342990056927520*g**6 - 32872224840624*g**4 + 1845086512194*g**2 - 37557038995)/(1727929818316800*g**5)
        eta^10: (764380857869166182400*g**16 - 371325823862715187200*g**14 + 107077772976167485440*g**12 - 22027163571341107200*g**10 + 3398055338954545920*g**8 - 391619435308911360*g**6 + 31631464018711008*g**4 - 1480022795498832*g**2 + 24487042108375)/(5971725452102860800*g**6)
        eta^11: -(2228934581546488587878400*g**18 - 1153015460347334161858560*g**16 + 355484859948533812101120*g**14 - 79156747588160396943360*g**12 + 13476578811754761377280*g**10 - 1771505118556778771712*g**8 + 175301257594036692672*g**6 - 12070306761690831840*g**4 + 473828930225273070*g**2 - 6226306580453603)/(8706775709165971046400*g**7)
        eta^12: (668680374463946576363520000*g**20 - 366771371888248816140288000*g**18 + 119972752828451831572070400*g**16 - 28604794731769833180364800*g**14 + 5290926787695373094707200*g**12 - 772537907970600715353600*g**10 + 88207112645142067526400*g**8 - 7572881348201963056320*g**6 + 446835744727711935840*g**4 - 14652896931676017990*g**2 + 142509613651642181)/(1306016356374895656960000*g**8)
      S11: known below eta^9
        eta^-2: -1/2
        eta^-1: -(12*g**2 + 1)/(6*g)
        eta^0: -(6*g**2 + 1)*(9*g**2 + 5)/(108*g**2)
        eta^1: (1458*g**6 + 756*g**4 - 48*g**2 - 17)/(1458*g**3)
        eta^2: -(3359232*g**8 + 95904*g**6 - 426816*g**4 - 13290*g**2 + 4565)/(1679616*g**4)
        eta^3: (7255941120*g**10 - 37324800*g**8 - 316716480*g**6 + 138675600*g**4 + 10273692*g**2 - 1064219)/(1813985280*g**5)
        eta^4: -(3918208204800*g**12 - 177518615040*g**10 - 64679912640*g**8 + 49343683680*g**6 - 8481052980*g**4 - 1028608428*g**2 + 56499539)/(489776025600*g**6)
        eta^5: (3949553870438400*g**14 - 352186451435520*g**12 - 40267500295680*g**10 + 25394324256000*g**8 - 9386151631200*g**6 + 716022098496*g**4 + 151261452120*g**2 - 4855308815)/(246847116902400*g**7)
        eta^6: -(23886901808411443200*g**16 - 3221977377276887040*g**14 - 10812278610616320*g**12 + 133882564677050880*g**10 - 36246558973259520*g**8 + 8189172157545792*g**6 - 188303628470112*g**4 - 113104056054006*g**2 + 1831075711423)/(746465681512857600*g**8)
        eta^7: (61914849487402460774400*g**18 - 11208097102343637565440*g**16 + 772701638533241241600*g**14 + 290910115698428067840*g**12 - 95570685903000130560*g**10 + 16330234489611962112*g**8 - 2405118661081895808*g**6 - 44739558805232160*g**4 + 30570008665944780*g**2 + 7879915269751)/(967419523240663449600*g**9)
        eta^8: -(8358504680799332204544000*g**20 - 1893153857996438411673600*g**18 + 234675118060772585472000*g**16 + 22180386137080351334400*g**14 - 13861333530752359392000*g**12 + 2631019204309519584000*g**10 - 286088272379970179040*g**8 + 26724926768509089360*g**6 + 1814628694046477985*g**4 - 328390566563782104*g**2 - 9823043617919665)/(65300817818744782848000*g**10)
      Op: known below eta^9
        eta^2: -g**2/3
        eta^3: g*(12*g**2 - 1)/54
        eta^4: -(2808*g**4 + 120*g**2 - 7)/3888
        eta^5: (281232*g**6 + 16164*g**4 - 2172*g**2 + 95)/(104976*g)
        eta^6: -(732079296*g**8 + 23887872*g**6 - 4846896*g**4 + 567552*g**2 - 20801)/(90699264*g**2)
        eta^7: (1668614515200*g**10 - 5989230720*g**8 - 7303970880*g**6 + 1216324800*g**4 - 126848460*g**2 + 4103981)/(81629337600*g**3)
        eta^8: -(791487631180800*g**12 - 38783038878720*g**10 - 495165260160*g**8 + 361569156480*g**6 - 70253519040*g**4 + 6466025136*g**2 - 192347851)/(17631936921600*g**4)
      Om: known below eta^9
        eta^0: -4*(24*g**2 + 1)/3
        eta^1: 2*(702*g**4 - 150*g**2 - 7)/(27*g)
        eta^2: -(101088*g**6 - 34812*g**4 + 2832*g**2 + 143)/(972*g**2)
        eta^3: (11022480*g**8 - 4170528*g**6 + 876150*g**4 - 35925*g**2 - 1846)/(52488*g**3)
        eta^4: -(11904278400*g**10 - 5210775360*g**8 + 1237511520*g**6 - 176034960*g**4 + 4477902*g**2 + 203525)/(28343520*g**4)
        eta^5: (16927883884800*g**12 - 8519328679680*g**10 + 2247442498080*g**8 - 401800284000*g**6 + 41799581370*g**4 - 794903586*g**2 - 23703775)/(20407334400*g**5)
        eta^6: -(5543774833766400*g**14 - 3192988663964160*g**12 + 933169593461760*g**10 - 185530010526720*g**8 + 26518022156160*g**6 - 2157723762312*g**4 + 37069635680*g**2 + 314794221)/(3428432179200*g**6)
        eta^7: (72552965185167667200*g**16 - 47752533674374717440*g**14 + 15265488715079915520*g**12 - 3356904647978196480*g**10 + 543517312274209440*g**8 - 64212519633876288*g**6 + 4321559772834156*g**4 - 77803680984435*g**2 + 760513766194)/(23327052547276800*g**7)
        eta^8: -(9907232487353929728000*g**18 - 7454942286900685516800*g**16 + 2586716275480862883840*g**14 - 621381532980213181440*g**12 + 111449586384579801600*g**10 - 15247170480212841600*g**8 + 1528720489241693568*g**6 - 89197640742523500*g**4 + 1817652417185990*g**2 - 37927991618573)/(1679547783403929600*g**8)
  family pm1m (jets through a_11):
      h: known below eta^13
        eta^2: g**2/2
        eta^3: g*(6*g**2 - 1)/6
        eta^4: (864*g**4 - 228*g**2 + 19)/432
        eta^5: (139968*g**6 - 42984*g**4 + 6753*g**2 - 370)/(34992*g)
        eta^6: (17915904*g**8 - 6224256*g**6 + 1198320*g**4 - 133880*g**2 + 5381)/(2239488*g**2)
        eta^7: (145118822400*g**10 - 55862161920*g**8 + 12253381920*g**6 - 1773874800*g**4 + 151808250*g**2 - 4738589)/(9069926400*g**3)
        eta^8: (94036996915200*g**12 - 39508330659840*g**10 + 9644332677120*g**8 - 1614524114880*g**6 + 187150077360*g**4 - 12800714268*g**2 + 320276171)/(2938656153600*g**4)
        eta^9: (110587508372275200*g**14 - 50158679507435520*g**12 + 13394441844541440*g**10 - 2509675878251520*g**8 + 342990056927520*g**6 - 32872224840624*g**4 + 1845086512194*g**2 - 37557038995)/(1727929818316800*g**5)
        eta^10: (764380857869166182400*g**16 - 371325823862715187200*g**14 + 107077772976167485440*g**12 - 22027163571341107200*g**10 + 3398055338954545920*g**8 - 391619435308911360*g**6 + 31631464018711008*g**4 - 1480022795498832*g**2 + 24487042108375)/(5971725452102860800*g**6)
        eta^11: (2228934581546488587878400*g**18 - 1153015460347334161858560*g**16 + 355484859948533812101120*g**14 - 79156747588160396943360*g**12 + 13476578811754761377280*g**10 - 1771505118556778771712*g**8 + 175301257594036692672*g**6 - 12070306761690831840*g**4 + 473828930225273070*g**2 - 6226306580453603)/(8706775709165971046400*g**7)
        eta^12: (668680374463946576363520000*g**20 - 366771371888248816140288000*g**18 + 119972752828451831572070400*g**16 - 28604794731769833180364800*g**14 + 5290926787695373094707200*g**12 - 772537907970600715353600*g**10 + 88207112645142067526400*g**8 - 7572881348201963056320*g**6 + 446835744727711935840*g**4 - 14652896931676017990*g**2 + 142509613651642181)/(1306016356374895656960000*g**8)
      S11: known below eta^9
        eta^-2: -1/2
        eta^-1: (12*g**2 + 1)/(6*g)
        eta^0: -(6*g**2 + 1)*(9*g**2 + 5)/(108*g**2)
        eta^1: -(1458*g**6 + 756*g**4 - 48*g**2 - 17)/(1458*g**3)
        eta^2: -(3359232*g**8 + 95904*g**6 - 426816*g**4 - 13290*g**2 + 4565)/(1679616*g**4)
        eta^3: -(7255941120*g**10 - 37324800*g**8 - 316716480*g**6 + 138675600*g**4 + 10273692*g**2 - 1064219)/(1813985280*g**5)
        eta^4: -(3918208204800*g**12 - 177518615040*g**10 - 64679912640*g**8 + 49343683680*g**6 - 8481052980*g**4 - 1028608428*g**2 + 56499539)/(489776025600*g**6)
        eta^5: -(3949553870438400*g**14 - 352186451435520*g**12 - 40267500295680*g**10 + 25394324256000*g**8 - 9386151631200*g**6 + 716022098496*g**4 + 151261452120*g**2 - 4855308815)/(246847116902400*g**7)
        eta^6: -(23886901808411443200*g**16 - 3221977377276887040*g**14 - 10812278610616320*g**12 + 133882564677050880*g**10 - 36246558973259520*g**8 + 8189172157545792*g**6 - 188303628470112*g**4 - 113104056054006*g**2 + 1831075711423)/(746465681512857600*g**8)
        eta^7: -(61914849487402460774400*g**18 - 11208097102343637565440*g**16 + 772701638533241241600*g**14 + 290910115698428067840*g**12 - 95570685903000130560*g**10 + 16330234489611962112*g**8 - 2405118661081895808*g**6 - 44739558805232160*g**4 + 30570008665944780*g**2 + 7879915269751)/(967419523240663449600*g**9)
        eta^8: -(8358504680799332204544000*g**20 - 1893153857996438411673600*g**18 + 234675118060772585472000*g**16 + 22180386137080351334400*g**14 - 13861333530752359392000*g**12 + 2631019204309519584000*g**10 - 286088272379970179040*g**8 + 26724926768509089360*g**6 + 1814628694046477985*g**4 - 328390566563782104*g**2 - 9823043617919665)/(65300817818744782848000*g**10)
      Op: known below eta^9
        eta^2: g**2/3
        eta^3: g*(12*g**2 - 1)/54
        eta^4: (2808*g**4 + 120*g**2 - 7)/3888
        eta^5: (281232*g**6 + 16164*g**4 - 2172*g**2 + 95)/(104976*g)
        eta^6: (732079296*g**8 + 23887872*g**6 - 4846896*g**4 + 567552*g**2 - 20801)/(90699264*g**2)
        eta^7: (1668614515200*g**10 - 5989230720*g**8 - 7303970880*g**6 + 1216324800*g**4 - 126848460*g**2 + 4103981)/(81629337600*g**3)
        eta^8: (791487631180800*g**12 - 38783038878720*g**10 - 495165260160*g**8 + 361569156480*g**6 - 70253519040*g**4 + 6466025136*g**2 - 192347851)/(17631936921600*g**4)
      Om: known below eta^9
        eta^0: 4*(24*g**2 + 1)/3
        eta^1: 2*(702*g**4 - 150*g**2 - 7)/(27*g)
        eta^2: (101088*g**6 - 34812*g**4 + 2832*g**2 + 143)/(972*g**2)
        eta^3: (11022480*g**8 - 4170528*g**6 + 876150*g**4 - 35925*g**2 - 1846)/(52488*g**3)
        eta^4: (11904278400*g**10 - 5210775360*g**8 + 1237511520*g**6 - 176034960*g**4 + 4477902*g**2 + 203525)/(28343520*g**4)
        eta^5: (16927883884800*g**12 - 8519328679680*g**10 + 2247442498080*g**8 - 401800284000*g**6 + 41799581370*g**4 - 794903586*g**2 - 23703775)/(20407334400*g**5)
        eta^6: (5543774833766400*g**14 - 3192988663964160*g**12 + 933169593461760*g**10 - 185530010526720*g**8 + 26518022156160*g**6 - 2157723762312*g**4 + 37069635680*g**2 + 314794221)/(3428432179200*g**6)
        eta^7: (72552965185167667200*g**16 - 47752533674374717440*g**14 + 15265488715079915520*g**12 - 3356904647978196480*g**10 + 543517312274209440*g**8 - 64212519633876288*g**6 + 4321559772834156*g**4 - 77803680984435*g**2 + 760513766194)/(23327052547276800*g**7)
        eta^8: (9907232487353929728000*g**18 - 7454942286900685516800*g**16 + 2586716275480862883840*g**14 - 621381532980213181440*g**12 + 111449586384579801600*g**10 - 15247170480212841600*g**8 + 1528720489241693568*g**6 - 89197640742523500*g**4 + 1817652417185990*g**2 - 37927991618573)/(1679547783403929600*g**8)
  family even (jets through a_14):
      h: known below eta^17
        eta^4: 8/25
        eta^6: -352/625
        eta^8: 185584/265625
        eta^10: -68443552/86328125
        eta^12: 1198653719256/1357509765625
        eta^14: -822767896706752/848443603515625
        eta^16: 64193737878141089696/60939461822509765625
      S11: known below eta^11
        eta^-2: -2
        eta^0: -12/25
        eta^2: 10976/10625
        eta^4: -1385196/3453125
        eta^6: -4769475024/54300390625
        eta^8: -704841350652/6787548828125
        eta^10: 413695251201196352/2437578472900390625
      Op: known below eta^11
        eta^6: -288/3125
        eta^8: 172672/1328125
        eta^10: -46361672/431640625
      Om: known below eta^11
        eta^2: -3712/125
        eta^4: 3641344/53125
        eta^6: -327076448/3453125
        eta^8: 1254374873472/10860078125
        eta^10: -964981656137048/6787548828125
'''
if MUT == "tgt-typo":  # mutation: one typed coefficient of #349's printed pm1 O+ with a wrong sign
    _old = "        eta^3: g*(12*g**2 - 1)/54"
    assert _old in TARGETS_349
    TARGETS_349 = TARGETS_349.replace(_old, "        eta^3: g*(12*g**2 + 1)/54", 1)

FS, GS = sp.symbols("f g")
KEEP_FAM = ("pm1", "pm1m", "even")
KEEP_SER = ("h", "S11", "Op", "Om")


def excerpt_lines(lines):
    """The lines of #349's output that are typed here: families pm1, pm1m, even, series h, S11, Op, Om."""
    out, fam, ser = [], None, None
    for ln in lines:
        m = re.match(r"^  family (\w+) \(jets through a_(\d+)\):$", ln)
        if m:
            fam, ser = m.group(1), None
            if fam in KEEP_FAM:
                out.append(ln)
            continue
        if fam not in KEEP_FAM:
            continue
        m = re.match(r"^      (\w+): known below eta\^(-?\d+)", ln)
        if m:
            ser = m.group(1)
            if ser in KEEP_SER:
                out.append(ln)
            continue
        if re.match(r"^      \S", ln) or re.match(r"^    \S", ln):
            ser = None
            continue
        if ser in KEEP_SER and re.match(r"^        eta\^(-?\d+): ", ln):
            out.append(ln)
    return out


def parse_targets(text):
    """{family: {series: {"known": n, "c": {power: sympy expression in g}}}}"""
    out, fam, cur = {}, None, None
    for line in text.splitlines():
        m = re.match(r"^  family (\w+) \(", line)
        if m:
            fam, cur = m.group(1), None
            out[fam] = {}
            continue
        m = re.match(r"^      (\w+): known below eta\^(-?\d+)", line)
        if m:
            cur = m.group(1)
            out[fam][cur] = {"known": int(m.group(2)), "c": {}}
            continue
        m = re.match(r"^        eta\^(-?\d+): (.*)$", line)
        if m and cur:
            out[fam][cur]["c"][int(m.group(1))] = sp.sympify(m.group(2), locals={"g": GS})
    return out


TG = parse_targets(TARGETS_349)


def texpr(fam, name, n):
    """The printed coefficient of eta^n of the series `name` of the family `fam` as a sympy expression in g. A power inside the
    printed range that is not printed is a zero coefficient (the even series prints even powers only)."""
    ser = TG[fam][name]
    lo = min(ser["c"])
    if n in ser["c"]:
        v = ser["c"][n]
    else:
        assert lo <= n < ser["known"], (fam, name, n)
        v = sp.Integer(0)
    if MUT == "tgt-pm1" and (fam, name, n) == ("pm1", "Om", 0):
        v = -v  # mutation: a typo in one typed target
    if MUT == "tgt-pm1m" and (fam, name, n) == ("pm1m", "S11", -1):
        v = -v
    if MUT == "tgt-even" and (fam, name, n) == ("even", "h", 6):
        v = -v
    return v


def tval(fam, name, n, g=None):
    """texpr at the rational g (None: no g in the series)."""
    v = texpr(fam, name, n)
    return sp.Rational(v.subs(GS, g)) if g is not None else sp.Rational(v)


def tfield(fam, name, n):
    """texpr as an element of #347's field Q(F, C, B) with F standing for g."""
    v = texpr(fam, name, n)
    return kf(0) if v == 0 else cci.kfe(str(v).replace("g", "F"))


def printed_range(fam, name):
    ser = TG[fam][name]
    return min(ser["c"]), ser["known"] - 1


# ================================================================ own Taylor recursions of N = 0
def n_trial(coefs, prec, source=None):
    """N(F) (- source) for F = sum coefs[n] eta^n known below eta^prec (coefs: field elements)."""
    G = Ser({(n, 0): c for n, c in coefs.items()}, prec)
    S = e.n_ser(G)
    return S - source if source is not None else S


def jets_pm1(f, gk, K, source=None):
    """F(0) = f = +-1, F'(0) = g (gk: its field element). Order 0 of N vanishes for every a_2. Order j >= 1 is linear in a_{j+1}
    (linearity asserted from three trial values) and does not depend on a_{j+2} (asserted). Returns a_0 .. a_K and the
    slopes of a_{j+1} at order j = 1 .. K - 1. With `source`, N(F) = source (a planted right-hand side)."""
    a = {0: kf(f), 1: gk}
    for t in (0, 1, 2):
        S = n_trial({0: a[0], 1: a[1], 2: kf(t)}, 3, source)
        assert S.prec >= 1 and not S.c.get((0, 0)), f"order 0 of N is not zero for a_2 = {t}"
    slopes = []
    for j in range(1, K):
        v = {}
        for key, (t1, t2) in (("00", (0, 0)), ("10", (1, 0)), ("20", (2, 0)), ("01", (0, 1))):
            c = {n: a[n] for n in range(j + 1)}
            c[j + 1], c[j + 2] = kf(t1), kf(t2)
            S = n_trial(c, j + 3, source)
            assert S.prec >= j + 1, (j, S.prec)
            v[key] = S.c.get((j, 0), kf(0))
        slope = v["10"] - v["00"]
        assert v["20"] - v["10"] == slope, f"order {j} of N is not linear in a_{j + 1}"
        assert v["01"] == v["00"], f"order {j} of N depends on a_{j + 2}"
        if MUT == "jets-pm1-solve" and j == 2:
            slope = slopes[-1]  # mutation: the slope of the previous order
        slopes.append(slope)
        a[j + 1] = -v["00"] / slope
    if MUT == "jets-pm1-a3" and 3 in a:
        a[3] = a[3] + kf(1)
    if MUT == "jets-pm1-a5" and 5 in a:
        a[5] = a[5] + kf(1)
    if MUT == "jets-pm1m-a4" and f == -1 and 4 in a:
        a[4] = a[4] + kf(1)
    return a, slopes


def jets_even(K, source=None):
    """F(0) = 1, F'(0) = 0, F even. With a_2 = B a symbol, orders 0 .. 3 of N vanish and order 4 is a polynomial in B; its
    nonzero rational root is b_1 (it must be unique). Then a_{2k} is linear at order 2k + 2 (k >= 2) and a_{2k+2} does not
    enter there. Returns a_0, a_2 .. a_K, the order-4 polynomial in B and the slopes of a_{2k}."""
    SB = sp.Symbol("B")
    Bk = cci.kfe("B")
    S = n_trial({0: kf(1), 2: Bk}, 5, source)
    assert S.prec >= 5
    assert not any(n < 4 for (n, j) in S.c), "orders 0 .. 3 of N do not vanish for F = 1 + B eta^2"
    c4 = S.c.get((4, 0), kf(0)).as_expr()
    poly = sp.Poly(sp.expand(c4), SB)
    roots = sp.roots(poly, filter="Q")
    nz = [r for r in roots if r != 0]
    assert len(nz) == 1, f"order 4 of N has {len(nz)} nonzero rational roots: {roots}"
    b1 = nz[0]
    if MUT == "jets-even-b1":
        b1 = R_(1, 2)  # mutation: b_1 = 1/2 in place of 2/5
    a = {0: kf(1), 2: kf(b1)}
    slopes = {}
    for k in range(2, K // 2 + 1):
        j = 2 * k + 2
        v = {}
        for key, (t1, t2) in (("00", (0, 0)), ("10", (1, 0)), ("20", (2, 0)), ("01", (0, 1))):
            c = dict(a)
            c[2 * k], c[2 * k + 2] = kf(t1), kf(t2)
            S = n_trial(c, j + 1, source)
            assert S.prec >= j + 1, (j, S.prec)
            assert all(n % 2 == 0 for (n, jj) in S.c), "odd power in N"
            v[key] = S.c.get((j, 0), kf(0))
        slope = v["10"] - v["00"]
        assert v["20"] - v["10"] == slope, f"order {j} of N is not linear in a_{2 * k}"
        assert v["01"] == v["00"], f"order {j} of N depends on a_{2 * k + 2}"
        if MUT == "jets-even-solve" and k == 3:
            slope = slopes[2 * k - 2]  # mutation: the slope of the previous order
        slopes[2 * k] = slope
        a[2 * k] = -v["00"] / slope
    if MUT == "jets-even-a6" and 6 in a:
        a[6] = a[6] + kf(1)
    return a, poly, slopes


# ---------------------------------------------------------------- one point: jets, block, pair, obstruction
SYM = "g"  # run_fam's g for the symbolic run: F'(0) = the field generator F of #347's Q(F, C, B)


def family_f(fam):
    return -1 if fam == "pm1m" else 1


@lru_cache(None)
def run_fam(fam, g, K):
    """Everything on the family `fam` at F'(0) = g (None for even) with the jets through a_K."""
    if fam == "even":
        a, poly, slopes = jets_even(K)
    else:
        a, slopes = jets_pm1(family_f(fam), cci.kfe("F") if g == SYM else kf(g), K)
        poly = None
    G = Ser({(n, 0): c for n, c in a.items()}, K + 1)
    en, ur = e.eval_block_eta(G)
    kb, ks, Delta, sq = e.pair_eta(en, ur)
    Om, Op = e.frob(kb), e.frob(ks)
    return dict(fam=fam, g=g, K=K, a=a, slopes=slopes, poly=poly, G=G, e=en, ur=ur, kb=kb, ks=ks, Delta=Delta, sq=sq,
                Om=Om, Op=Op, h=en[(2, 2)], S11=-Delta / en[(2, 2)], D=cci.det_ser(en))


def rat(c):
    return e.rat(c)


def coef(S, n):
    return e.coef(S, n)


def fmt(S, lo, hi):
    return e.fmt(S, lo, hi)


# ================================================================ checks
RESULTS = []
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


# ---------------------------------------------------------------- 0. #347's and #376's checks of the code used here
@check
def ricci_guard():
    return cci.ricci()


@check
def conical_guard():
    return cci.conical()


@check
def homog_guard():
    return cci.homog()


@check
def planted_bessel_guard():
    return cci.planted_bessel()


@check
def planted_eta_guard():
    return e.planted_eta()


@check
def own_n():
    return e.own_n()


# ---------------------------------------------------------------- 1. the typed targets are the lines of #349's output
@check
def targets():
    text = TARGETS_349.strip("\n") + "\n"
    sha = hashlib.sha256(text.encode()).hexdigest()
    ok_sha = sha == TARGETS_SHA
    path = os.path.join(HERE, OUT349)
    if not os.path.exists(path):
        return False, f"{OUT349} not found beside the script"
    raw = open(path, "rb").read()
    ok_file = hashlib.sha256(raw).hexdigest() == OUT349_SHA
    want = excerpt_lines(raw.decode().splitlines())
    got = text.splitlines()
    ok_lines = want == got
    nser = sum(len(TG[fam]) for fam in TG)
    ncoef = sum(len(s["c"]) for fam in TG for s in TG[fam].values())
    return ok_sha and ok_file and ok_lines, (f"excerpt sha256 {sha[:12]} as recorded: {ok_sha}; {OUT349} sha256 as recorded: {ok_file}; "
                                             f"the {len(got)} typed lines equal the {len(want)} lines cut from the file: {ok_lines}; "
                                             f"{len(TG)} families, {nser} series, {ncoef} coefficients")


# ---------------------------------------------------------------- 2. planted: the recursions on a known F
def planted_F(f, g, b1, K):
    """F = f + g eta + ... (or f + b1 eta^2 + ... for the even case) with arbitrary rational coefficients through a_{K+2}."""
    p = {0: R_(f)}
    if b1 is None:
        p[1] = R_(g)
        for n in range(2, K + 3):
            p[n] = R_((-1) ** n * (n + 3), 2 * n + 1)
    else:
        p[2] = R_(b1)
        for n in range(4, K + 3, 2):
            p[n] = R_((-1) ** (n // 2) * (n + 3), 2 * n + 1)
    return p


@check
def plant_jets():
    """N(F_known) is a nonzero series r(eta); the recursion on N(F) = r must return F_known. F(0) = 1, F(0) = -1 and even."""
    msgs, ok = [], True
    cases = (("pm1", 1, R_(3, 2), None, 10), ("pm1m", -1, R_(-2, 3), None, 10), ("even", 1, None, R_(3, 7), 10))
    for fam, f, g, b1, K in cases:
        p = planted_F(f, g, b1, K)
        Fk = Ser({(n, 0): kf(c) for n, c in p.items()}, K + 3)
        src = e.n_ser(Fk)
        assert src.prec >= K + 1
        if MUT == "plantj-src":  # mutation: a stray eta^6 in the planted source
            src = src + Ser({(6, 0): kf(1)}, src.prec)
        nonzero = bool(src.c)
        if fam == "even":
            a, poly, slopes = jets_even(K, src)
        else:
            a, slopes = jets_pm1(f, kf(g), K, src)
        rec = all(rat(a[n]) == p[n] for n in a)
        full = set(a) == {n for n in p if n <= K}
        ok &= nonzero and rec and full
        msgs.append(f"{fam}: planted F through a_{K + 2} (a_1 = {g}, a_2 = {b1}), N(F) = r nonzero through eta^{src.prec - 1}: {nonzero}; "
                    f"the recursion on N = r returns a_0 .. a_{K} equal to the planted ones: {rec and full}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 3. planted: blocks in the valuation regimes of pm1 and even
def covector_O(k):
    """rho^3 O of a covector (k_t, k_x, k_rho)(eta) with sympy: k_a(x, rho) = k_a(x/rho)/rho differentiated in x and rho."""
    x, rho, eta = cci.x, cci.rho, cci.ETA_S
    ks = [sp.sympify(c).subs(eta, x / rho) / rho for c in k]
    return sp.simplify(cci.frob_xy(ks).subs({x: eta, rho: 1}))


PLANT_PAIRS = {
    # (k_big, k_small, u_rho, O of each as typed by hand, sqrt Delta as typed by hand), powers of eta as {power: coefficient}
    "pm1": dict(ur={1: -2},
                kb=({-1: 1}, {-1: 3, 0: 4, 1: 3}, {1: -2}),  # a (1, psi', psi - eta psi' + delta), a = 1/eta, psi = 3 eta + 2 eta^2 + eta^3, delta = 2 eta^3
                ks=({2: 1}, {1: 5, 2: 1}, {1: -2}),
                Ob={0: 6}, Os={2: 2, 3: -5}, sq={0: R_(3, 2), 1: 2, 2: -1, 3: R_(-1, 2)}),
    "even": dict(ur={2: -3, 4: 2},
                 kb=({-1: 1}, {-1: 2, 1: R_(9, 2), 3: 5}, {2: -3, 4: 2}),  # a = 1/eta, psi = 2 eta + 3/2 eta^3 + eta^5, delta = 6 eta^5
                 ks=({3: 1}, {1: R_(3, 2)}, {2: -3, 4: 2}),  # eta^3 (1, chi', chi - eta chi' + delta), chi = -3/(2 eta), delta = 2 eta
                 Ob={2: 30}, Os={6: 2}, sq={1: R_(3, 2), 3: R_(5, 4), 5: R_(9, 4), 7: R_(-5, 2)}),
}


@check
def plant_pair():
    msgs, ok = [], True
    PL = 16
    for name, d in PLANT_PAIRS.items():
        kb = tuple(e.ser_laurent(c, PL) for c in d["kb"])
        ks = tuple(e.ser_laurent(c, PL) for c in d["ks"])
        if MUT == "plantp-pass":  # mutation: the small covector spoiled by a k_x term
            ks = (ks[0], ks[1] + e.ser_laurent({1: 1}, PL), ks[2])
        if MUT == "plantp-fail":  # mutation: the planted delta of the big covector lost, the typed O stays
            kb = (kb[0], e.ser_laurent({-1: 3, 0: 4, 1: 3} if name == "pm1" else {-1: 2, 1: R_(9, 2), 3: 4}, PL), kb[2])
        ur = e.ser_laurent(d["ur"], PL)
        en = {(a, b): (kb[a] * ks[b] + ks[a] * kb[b]) * R_(1, 4) for a in range(3) for b in range(a, 3)}
        pb, ps, Delta, sq = e.pair_eta(en, ur)
        rec_b = all(e.same_through(c, dd) for c, dd in zip(pb, d["kb"]))
        rec_s = all(e.same_through(c, dd) for c, dd in zip(ps, d["ks"]))
        Ob, Os = e.frob(pb), e.frob(ps)
        o_ok = e.same_through(Ob, d["Ob"]) and e.same_through(Os, d["Os"]) and min(Ob.prec, Os.prec) >= 8
        sq_ok = e.same_through(sq, d["sq"]) and sq.prec >= 8
        # the typed O of each planted covector against sympy differentiation in (x, rho), independent of the series path
        eta = cci.ETA_S
        sy = [covector_O([sum(sp.Rational(v) * eta**n for n, v in comp.items()) for comp in d[key]]) for key in ("kb", "ks")]
        want = [sum(sp.Rational(v) * eta**n for n, v in d[key].items()) for key in ("Ob", "Os")]
        sy_ok = all(sp.simplify(s - w) == 0 for s, w in zip(sy, want))
        ok &= rec_b and rec_s and o_ok and sq_ok and sy_ok
        msgs.append(f"{name}: pair recovered ({rec_b}, {rec_s}); (rho^3 O of the big, of the small) = ({sy[0]}, {sy[1]}) typed and by "
                    f"sympy differentiation in (x, rho): {sy_ok}; through eta^{min(Ob.prec, Os.prec) - 1}: {o_ok}; "
                    f"sqrt Delta = {sum(sp.Rational(v) * eta**n for n, v in d['sq'].items())} exactly: {sq_ok}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 4. the jets
PM1_G = (R_(1, 3), R_(2), R_(-3, 2))  # three values of g, F(0) = +1
PM1_EXTRA = (R_(5, 4), R_(7, 3))  # two further values
PM1M_G = tuple(-g for g in PM1_G)  # F(0) = -1: the mirror points of PM1_G


def slope_typed(j):
    """The slope of a_{j+1} at order j on F(0) = +-1, printed by #349 as 12 j (j + 1) g^3 (here a typed claim; checked below)."""
    return (13 if MUT == "slope-typo" else 12) * j * (j + 1)


def taylor_one(fam, g):
    r = run_fam(fam, g, KMAIN)
    f = family_f(fam)
    a, K = r["a"], r["K"]
    a2 = rat(a[2]) == f * (R_(1, 6) - g**2) / 2
    sl = all(rat(s) == slope_typed(j) * g**3 for j, s in enumerate(r["slopes"], start=1))
    # known orders: a_K is solved at order K - 1, where F'' (known below eta^(K-1)) enters with the zero coefficient; the
    # series layer cannot see that, so the residual is known below eta^(K-1)
    res = e.n_ser(r["G"])
    typ = e.n_ser(r["G"], e.n_typed_poly())
    z1 = not res.c and res.prec >= K - 1
    z2 = not typ.c and typ.prec >= K - 1
    dz = not r["D"].c and r["D"].prec >= K - 1
    return a2 and sl and z1 and z2 and dz, (
        f"g = {g}: F''(0) = f (1/6 - g^2) i.e. a_2 = {rat(a[2])}: {a2}; slope of a_(j+1) at order j = 12 j (j + 1) g^3, j = 1 .. {K - 1}: {sl}; "
        f"N(F) = 0 through eta^{res.prec - 1}: {z1}; typed N: {z2}; det of the six entries 0 through eta^{r['D'].prec - 1}: {dz}; "
        f"a_3, a_4, a_5 = {[str(rat(a[n])) for n in (3, 4, 5)]}")


def taylor_family(fam):
    msgs, ok = [], True
    for g in (PM1_G if fam == "pm1" else PM1M_G):
        good, m = taylor_one(fam, g)
        ok &= good
        msgs.append(m)
    return ok, "\n  ".join(msgs)


@check
def taylor_pm1():
    return taylor_family("pm1")


@check
def taylor_pm1m():
    return taylor_family("pm1m")


# the slope of a_{2k} at order 2k + 2 on the even series, as found (not derived): 128/125 ((2k + 2)^2 + 4)
def even_slope_pattern(n):
    return R_(128, 125) * ((n + 2) ** 2 + (5 if MUT == "even-slope" else 4))


@check
def taylor_even():
    r = run_fam("even", None, KEVEN)
    a, K, poly = r["a"], r["K"], r["poly"]
    B = sp.Symbol("B")
    cubic = sp.expand(poly.as_expr() - 64 * B**3 * (5 * B - (3 if MUT == "even-cubic" else 2))) == 0
    roots = sp.roots(poly, filter="Q")
    printed = (rat(a[2]) == R_(2, 5) and rat(a[4]) == R_(-22, 125) and rat(a[6]) == R_(998, 10625))
    sl = all(rat(s) == even_slope_pattern(n) for n, s in r["slopes"].items())
    res = e.n_ser(r["G"])
    typ = e.n_ser(r["G"], e.n_typed_poly())
    z1 = not res.c and res.prec >= K + 1
    z2 = not typ.c and typ.prec >= K + 1
    dz = not r["D"].c and r["D"].prec >= K
    # the b_1 = 0 branch: F = 1 + C eta^4 + B eta^6 + ...: orders 0 .. 9 of N vanish and order 10 is -8192 C^3
    S = n_trial({0: kf(1), 4: cci.kfe("C"), 6: cci.kfe("B")}, 10)
    c10 = S.c.get((10, 0), kf(0)).as_expr()
    b0 = S.prec >= 11 and not any(n < 10 for (n, j) in S.c) and sp.expand(c10 + (8193 if MUT == "even-b0" else 8192) * sp.Symbol("C")**3) == 0
    return cubic and printed and sl and z1 and z2 and dz and b0, (
        f"order 4 of N at F = 1 + B eta^2 (orders 0 .. 3 vanish): {sp.factor(poly.as_expr())} = 64 B^3 (5 B - 2): {cubic}; its rational roots {roots}, "
        f"the nonzero one b_1 = {rat(a[2])}; a_2, a_4, a_6 = 2/5, -22/125, 998/10625 as printed in conical_global.md: {printed}; "
        f"slope of a_(2k) at order 2k + 2 = {', '.join(str(s) for s in r['slopes'].values())} (k = 2 .. {K // 2}) equals 128/125 ((2k + 2)^2 + 4): {sl}; "
        f"N(F) = 0 through eta^{res.prec - 1}: {z1}; typed N: {z2}; det of the six entries 0 through eta^{r['D'].prec - 1}: {dz}; "
        f"b_1 = 0 branch, F = 1 + C eta^4 + B eta^6: N = {sp.factor(c10)} eta^10 + ... (orders below 10 vanish): {b0}")


# ---------------------------------------------------------------- 5. the pair
def pair_one(fam, g):
    r = run_fam(fam, g, KEVEN if fam == "even" else KMAIN)
    en, ur, kb, ks = r["e"], r["ur"], r["kb"], r["ks"]
    if fam == "even":
        want = dict(dv=2, dl=R_(16, 25), sv=1, sl=R_(4, 5), om=2, op=6)
    else:
        want = dict(dv=0, dl=g**2 / 4, sv=0, sl=abs(g) / 2, om=0, op=2)
    Dv = (r["Delta"].val == want["dv"] and coef(r["Delta"], want["dv"]) == want["dl"] and r["sq"].val == want["sv"]
          and coef(r["sq"], want["sv"]) == want["sl"])
    fac = en[(2, 2)] * 2 / (ur * ur)
    rec_ok, prec_min = True, INF
    for (a, b), ent in en.items():
        diff = fac * (kb[a] * ks[b] + ks[a] * kb[b]) * R_(1, 4) - ent
        prec_min = min(prec_min, diff.prec)
        rec_ok &= not diff.c
    vals = r["Om"].val == want["om"] and r["Op"].val == want["op"]
    par = True
    if fam == "even":
        par = all(n % 2 == 0 for (n, j) in list(r["Om"].c) + list(r["Op"].c) + list(r["h"].c) + list(r["S11"].c))
    return Dv and rec_ok and vals and par and prec_min >= r["K"] - 4, (
        f"{'g = ' + str(g) + ': ' if g is not None else ''}Delta = {want['dl']} eta^{want['dv']} + ..., sqrt(Delta) = {want['sl']} eta^{want['sv']} + ...: {Dv}; "
        f"R = (k m + m k)/4 on six entries through eta^{prec_min - 1}: {rec_ok}; first powers of rho^3 O-, rho^3 O+ = eta^{r['Om'].val}, "
        f"eta^{r['Op'].val}: {vals}" + (f"; even exponents only in O-, O+, h, S11: {par}" if fam == "even" else ""))


def pair_family(fam):
    msgs, ok = [], True
    for g in ((None,) if fam == "even" else (PM1_G if fam == "pm1" else PM1M_G)):
        good, m = pair_one(fam, g)
        ok &= good
        msgs.append(m)
    return ok, "\n  ".join(msgs)


@check
def pair_pm1():
    return pair_family("pm1")


@check
def pair_pm1m():
    return pair_family("pm1m")


@check
def pair_even():
    return pair_family("even")


# ---------------------------------------------------------------- 6. against #349's printed series
def compare_point(fam, g):
    r = run_fam(fam, g, KEVEN if fam == "even" else KMAIN)
    msgs, ok = [], True
    for name, key in (("Op", "Op"), ("Om", "Om"), ("h", "h"), ("S11", "S11")):
        S = r[key]
        lo, hi = printed_range(fam, name)
        known = S.prec > hi and S.val == lo
        eq = known and all(coef(S, n) == tval(fam, name, n, g) for n in range(lo, hi + 1))
        ok &= eq
        msgs.append(f"{name} eta^{lo}..{hi}: {eq}")
    return ok, msgs


def obstruction_family(fam, gs):
    msgs, ok = [], True
    for g in gs:
        good, m = compare_point(fam, g)
        ok &= good
        r = run_fam(fam, g, KEVEN if fam == "even" else KMAIN)
        msgs.append((f"g = {g}: " if g is not None else "") + "; ".join(m) + f". rho^3 O- {fmt(r['Om'], r['Om'].val, r['Om'].val + 8)}; "
                    f"rho^3 O+ {fmt(r['Op'], r['Op'].val, r['Op'].val + 8)}")
    return ok, "\n  ".join(msgs)


@check
def obstruction_pm1():
    return obstruction_family("pm1", PM1_G)


@check
def obstruction_pm1m():
    return obstruction_family("pm1m", PM1M_G)


@check
def obstruction_even():
    return obstruction_family("even", (None,))


@check
def points_pm1():
    return obstruction_family("pm1", PM1_EXTRA)


# ---------------------------------------------------------------- 6b. g a symbol: the identity in Q(g)
@check
def symbolic_g():
    """F'(0) = F, the generator of #347's field Q(F, C, B): every coefficient of the jets, of N, of the pair and of O+-, h, S11 is an
    element of Q(g), compared with #349's printed polynomial in g by exact equality of field elements (an identity in g through the
    printed order, not at points)."""
    msgs, ok = [], True
    K = KMAIN
    for fam in ("pm1", "pm1m"):
        f = family_f(fam)
        r = run_fam(fam, SYM, K)
        a = r["a"]
        a2 = a[2] == cci.kfe(f"({f})*(1/6 - F**2)/2")
        sl = all(s == cci.kfe(f"{slope_typed(j)}*F**3") for j, s in enumerate(r["slopes"], start=1))
        res = e.n_ser(r["G"])
        typ = e.n_ser(r["G"], e.n_typed_poly())
        z = not res.c and res.prec >= K - 1 and not typ.c and typ.prec >= K - 1 and not r["D"].c
        en, ur, kb, ks = r["e"], r["ur"], r["kb"], r["ks"]
        fac = en[(2, 2)] * 2 / (ur * ur)
        fact = all(not (fac * (kb[x] * ks[y] + ks[x] * kb[y]) * R_(1, 4) - ent).c for (x, y), ent in en.items())
        row = []
        for name in ("Op", "Om", "h", "S11"):
            S = r[name]
            lo, hi = printed_range(fam, name)
            good = S.prec > hi and S.val == lo and all(S.c.get((n, 0), kf(0)) == tfield(fam, name, n) for n in range(lo, hi + 1))
            ok &= good
            row.append(f"{name} eta^{lo}..{hi}: {good}")
        ok &= a2 and sl and z and fact
        msgs.append(f"{fam}, g a symbol, jets through a_{K}: a_2 = f (1/6 - g^2)/2: {a2}; slopes 12 j (j + 1) g^3: {sl}; N(F) = 0 and the six-entry "
                    f"determinant 0: {z}; R = (k m + m k)/4 on six entries: {fact}; against the printed polynomials in g: " + "; ".join(row))
    return ok, "\n  ".join(msgs)


# ---------------------------------------------------------------- 7. the mirror, from this script's own series
@check
def mirror():
    msgs, ok = [], True
    sgn = 1 if MUT == "mir-sign" else -1  # mutation: expects +O
    for g in PM1M_G:
        m, p = run_fam("pm1m", g, KMAIN), run_fam("pm1", -g, KMAIN)
        row = []
        for name in ("Om", "Op"):
            lo = m[name].val
            same = m[name].val == p[name].val and m[name].prec == p[name].prec
            eq = same and all(coef(m[name], n) == sgn * coef(p[name], n) for n in range(lo, m[name].prec))
            row.append(eq)
        for name in ("h", "S11"):
            lo = m[name].val
            eq = m[name].val == p[name].val and all(coef(m[name], n) == coef(p[name], n) for n in range(lo, min(m[name].prec, p[name].prec)))
            row.append(eq)
        ok &= all(row)
        msgs.append(f"F(0) = -1 at g = {g} against F(0) = +1 at g = {-g}: O- = -O-, O+ = -O+ (every known coefficient), h and S11 equal: {row}")
    return ok, "\n  ".join(msgs)


# ---------------------------------------------------------------- 8. truncation
def known_at(fam, g, K, name, lead):
    """(known, value): is the coefficient of eta^lead of `name` known by the series layer with F through a_K, and its value.
    Too few jets for the pair (an assertion in the pair or the block) is unknown at that K."""
    try:
        S = run_fam(fam, g, K)[name]
    except AssertionError:
        return False, None
    return (S.prec > lead), (coef(S, lead) if S.prec > lead else None)


def first_known(fam, g, Ks, name, lead):
    for K in Ks:
        if known_at(fam, g, K, name, lead)[0]:
            return K
    return None


# #349 prints the order of F its leading coefficients need (conical_closure_eta0_output.txt, truncation): the leading coefficient
# of O- (pm1 eta^0, even eta^2) at m = 3, 6 and of O+ (pm1 eta^2, even eta^6) at m = 5, 10. This script's series layer
# reports them known at smaller m; both are tested as "known and final at #349's m", the first known m here is reported
TRUNC = (
    # family, values of g, Ks run, ((name, #349's m) ...)
    ("pm1", (R_(2),), tuple(range(2, 10)), (("Om", 3), ("Op", 5))),
    ("pm1m", (R_(-2),), tuple(range(2, 10)), (("Om", 3), ("Op", 5))),
    ("even", (None,), tuple(range(2, 15, 2)), (("Om", 6), ("Op", 10))),
)


@check
def truncation():
    msgs, ok = [], True
    for fam, gs, Ks, needs in TRUNC:
        for g in gs:
            ref = run_fam(fam, g, Ks[-1])
            row = []
            for name, m349 in needs:
                m = (2 if fam != "even" else 4) if MUT == "trunc-lead" else m349  # mutation: the order #349 prints, lowered below ours
                lead = ref[name].val
                known, val = known_at(fam, g, m, name, lead)
                first = first_known(fam, g, Ks, name, lead)
                final = known and val == coef(ref[name], lead)
                # final from the first known m on: every larger run has the same coefficient
                stable = first is not None and all(known_at(fam, g, K, name, lead) == (True, coef(ref[name], lead)) for K in Ks if K >= first)
                ok &= final and stable
                row.append(f"{name} eta^{lead}: known and equal to the K = {Ks[-1]} value at #349's m = {m}: {final}; first known here at m = {first}, "
                           f"final for every larger m up to {Ks[-1]}: {stable}")
            msgs.append((f"{fam} g = {g}: " if g is not None else f"{fam}: ") + "; ".join(row))
    # K and K + 3 (even: K and K + 4) agree on the common known range, and the known order grows with K
    for fam, g, K0, dK in (("pm1", R_(2), KMAIN, 3), ("even", None, KEVEN, 4)):
        a, b = run_fam(fam, g, K0), run_fam(fam, g, K0 + dK)
        row = []
        for name in ("Om", "Op", "h", "S11"):
            Sa, Sb = a[name], b[name]
            agree = Sa.val == Sb.val and all(coef(Sa, n) == coef(Sb, n) for n in range(Sa.val, Sa.prec))
            grow = Sb.prec == Sa.prec + dK
            ok &= agree and grow
            row.append(f"{name}: below eta^{Sa.prec} (K = {K0}) and eta^{Sb.prec} (K = {K0 + dK}), agree {agree}, grows by {dK}: {grow}")
        msgs.append(f"{fam}: " + "; ".join(row))
    return ok, "\n  ".join(msgs)


# ---------------------------------------------------------------- 9. direct: full coordinate differentiation
def ser_value(S, eta):
    return e.ser_value(S, eta)


@check
def direct():
    mp.mp.dps = 100
    msgs, ok = [], True
    e1, e2 = mp.mpf(10) ** -2, mp.mpf(10) ** -4
    for fam, g in (("pm1", R_(2)), ("pm1m", R_(-2)), ("even", None)):
        r = run_fam(fam, g, KDIR)
        Fe = sum((rat(c) * cci.ETA_S**n for n, c in r["a"].items()), sp.Integer(0))
        fa, fb, fd = cci.direct_functions(Fe)
        num = {}
        for eta in (e1, e2):
            va, vb = fa(eta, mp.mpf(1)), fb(eta, mp.mpf(1))
            num[eta] = sorted((va, vb), key=lambda v: -abs(v))  # O- (the larger) first, then O+
        row = []
        for idx, (name, S) in enumerate((("O-", r["Om"]), ("O+", r["Op"]))):
            rem = [abs(num[eta][idx] - ser_value(S, eta)) for eta in (e1, e2)]
            ratio = rem[1] / rem[0]
            bound = (e2 / e1) ** (S.prec - 1) / 10
            good = ratio < bound
            ok &= good
            row.append(f"{name}: known through eta^{S.prec - 1}, remainder {mp.nstr(rem[0], 3)} at eta = 1e-2 and {mp.nstr(rem[1], 3)} at 1e-4, "
                       f"ratio {mp.nstr(ratio, 3)} < {mp.nstr(bound, 3)}: {good}")
        msgs.append(f"{fam}{'' if g is None else ' g = ' + str(g)} (K = {KDIR}): " + "; ".join(row))
    return ok, "\n  ".join(msgs)


# ================================================================ runner
def run_checks(only):
    failed = []
    t_all = time.time()
    for fn in CHECKS:
        name = fn.__name__
        if only is not None and name not in only:
            continue
        t0 = time.time()
        try:
            ok, text = fn()
        except Exception as ex:  # a crash is a failure of the check
            ok, text = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}\n  ({time.time() - t0:.0f} s)", flush=True)
        RESULTS.append((name, ok))
        if not ok:
            failed.append(name)
    return failed, time.time() - t_all


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    only = ONLY.split(",") if ONLY else None
    failed, secs = run_checks(only)
    n = len([1 for fn in CHECKS if only is None or fn.__name__ in only])
    print(f"\nchecks: {n - len(failed)} passed, {len(failed)} failed {failed}. {secs:.0f} s")
    print("FAILED: " + ",".join(failed))
    if MUT is not None:
        declared = MUTATIONS[MUT][0]
        print(f"control {MUT}: declared {declared}, failed {sorted(failed)}")
        return 1 if failed else 0
    rc = 1 if failed else 0
    if "no-controls" not in OPTS and only is None:
        print("\n== Controls: each mutation must make exactly its declared checks fail ==")
        bad = 0
        logdir = OPTS.get("logdir")
        for name, (want, what) in MUTATIONS.items():
            t0 = time.time()
            p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}"], capture_output=True, text=True)
            if logdir:
                with open(os.path.join(logdir, f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
            got = []
            for line in p.stdout.splitlines():
                if line.startswith("FAILED: "):
                    got = [a for a in line[8:].split(",") if a]
            state = "FIRED" if want is not None and sorted(got) == sorted(want) else "SILENT" if not got else "EXTRA"
            if state != "FIRED":
                bad += 1
            print(f"[{state}] --mutate={name} ({what}): exit {p.returncode}, failed {got}, declared {want} ({time.time() - t0:.0f} s)",
                  flush=True)
        print(f"controls: {len(MUTATIONS) - bad} of {len(MUTATIONS)} fired as declared")
        rc = rc or (1 if bad else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
