"""Step F of #379 (made last): the reduction's Omega_7 and f_8 against #315's closed forms, coefficient by coefficient.
Usage: python omega7_g9_stepF.py RUN_LOG OMEGA7_MD [--mutate=NAME]   (RUN_LOG: the nominal run's log with its `Omega_7 =` and `f8 =` lines;
OMEGA7_MD: #315's omega7.md, read, never edited). The two #315 formulas are parsed out of the markdown, not retyped.
Mutations (in memory, the files are not touched; each must make the comparison report a difference):
  md_coeff   #315's zeta(5,3) coefficient 413696 -> 413697 in both displays
  md_drop    the first term - 3973120 zeta(5) removed from #315's text (it is in the Omega_7 display)
  log_coeff  the reduction's zeta(5,3) coefficient 413696 -> 413695 in the first display of the log (Omega_7)"""
import re
import sys

import sympy as sp
from sympy.parsing.sympy_parser import implicit_multiplication_application, parse_expr, standard_transformations

q, pi_, z3, z5, z7, z53 = sp.symbols("q pi_ z3 z5 z7 z53")
LOC = {"q": q, "pi_": pi_, "z3": z3, "z5": z5, "z7": z7, "z53": z53}
SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")
TR = standard_transformations + (implicit_multiplication_application,)


MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)


def read_mine(log):
    out = {}
    text = open(log).read()
    if MUTATE == "log_coeff":
        assert text.count("413696*z53") == 2
        text = text.replace("413696*z53", "413695*z53", 1)
    for line in text.split("\n"):
        m = re.match(r"\s+(Omega_7|f8) = (.*)$", line.rstrip("\n"))
        if m:
            out[m.group(1)] = parse_expr(m.group(2), local_dict=LOC)
    return out["Omega_7"], out["f8"]


def to_py(s):
    s = re.sub(r"ln([⁰¹²³⁴⁵⁶⁷⁸⁹]+)2", lambda m: " q**" + m.group(1).translate(SUP) + " ", s)
    s = s.replace("ln 2", " q ").replace("ζ(5,3)", " z53 ")
    for k, name in (("3", "z3"), ("5", "z5"), ("7", "z7")):
        s = s.replace(f"ζ({k})", f" {name} ")
    s = s.replace("π", " pi_ ").replace("−", "-")
    s = re.sub(r"([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "**" + m.group(1).translate(SUP) + " ", s)
    return parse_expr(re.sub(r"\s+", " ", s).strip(), local_dict=LOC, transformations=TR)


def block(lines, start_pat):
    """the lines of the display that starts with start_pat, up to the next blank line, as one string"""
    i = next(k for k, l in enumerate(lines) if re.match(start_pat, l.strip()))
    j = i
    while j < len(lines) and lines[j].strip():
        j += 1
    txt = " ".join(l.strip() for l in lines[i:j])
    return txt.split("=", 1)[1]


def main():
    log, md = [a for a in sys.argv[1:] if not a.startswith("--")][:2]
    mine_o7, mine_f8 = read_mine(log)
    mdtext = open(md, encoding="utf-8").read()
    if MUTATE == "md_coeff":
        assert mdtext.count("413696ζ(5,3)") == 2
        mdtext = mdtext.replace("413696ζ(5,3)", "413697ζ(5,3)")
    if MUTATE == "md_drop":
        assert mdtext.count(" - 3973120ζ(5)") >= 1
        mdtext = mdtext.replace(" - 3973120ζ(5)", "", 1)
    lines = mdtext.split("\n")
    # the first display after "The closed form of f₈ and Ω₇" starting "f₈ =", and the first one starting "Ω₇ ="
    start = next(k for k, l in enumerate(lines) if l.startswith("## The closed form"))
    sub = lines[start:]
    f8_315 = to_py(block(sub, r"f₈ ="))
    o7_315 = to_py(block(sub, r"Ω₇ = \("))
    print(f"#315's Omega_7: {len(sp.Add.make_args(sp.expand(o7_315)))} terms; mine: {len(sp.Add.make_args(sp.expand(mine_o7)))} terms")
    print(f"#315's f8: {len(sp.Add.make_args(sp.expand(f8_315)))} terms; mine: {len(sp.Add.make_args(sp.expand(mine_f8)))} terms")
    nbad = 0
    for name, a, b in (("Omega_7", mine_o7, o7_315), ("f8", mine_f8, f8_315)):
        d = sp.expand(a - b)
        pa, pb = sp.Poly(sp.expand(a), pi_, q, z3, z5, z7, z53), sp.Poly(sp.expand(b), pi_, q, z3, z5, z7, z53)
        da, db = dict(pa.terms()), dict(pb.terms())
        keys = sorted(set(da) | set(db))
        bad = [(k, da.get(k, 0), db.get(k, 0)) for k in keys if da.get(k, 0) != db.get(k, 0)]
        print(f"{name}: coefficients {len(keys)} (monomials), differing {len(bad)}; difference of the expressions: {d}")
        nbad += len(bad)
        for k, x, y in bad:
            print("   monomial (pi, q, z3, z5, z7, z53) =", k, "mine", x, "#315", y)
    c = sp.Poly(sp.expand(mine_f8), pi_, q, z3, z5, z7, z53).coeff_monomial(z53)
    print(f"coefficient of zeta(5,3) in f8: {c} = {sp.factorint(abs(c))} (#315: -413696 = -2^12 * 101)")
    ok = nbad == 0 and c == -(2**12) * 101
    print("RESULT:", "equal to #315's closed forms term by term" if ok else f"DIFFERS from #315's ({nbad} monomials differ, zeta(5,3) coefficient {c})")
    sys.exit(0 if ok else 1)


main()
