"""LaTeX to sympy for the Blanchet LRR 17, 2 equations used by pn_reaction12.py.

Nothing is typed from memory: each equation is cut from the arXiv TeX (RAW, hashed), converted by
the rules below, and checked for dimensions (dim_check) and against a second typesetting of the
same physics (the 2024 v6 TeX and the independent centre-of-mass equations; see pn_reaction12.py).
Usage:  python pn_reaction12_tex.py --extract   (re-cut the snippets in pn_reaction12_tex/)
        python pn_reaction12_tex.py --selftest  (parser checks, incl. a mutation that must fail)
"""
import hashlib
import os
import re
import sys

import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations

HERE = os.path.dirname(os.path.abspath(__file__))
SNIP = os.path.join(HERE, "pn_reaction12_tex")
RAW = os.environ.get("NM_RAW", os.path.expanduser("~/Source/negative-mass-raw/I12-rpi5/tex1310.1528"))

# (name, file, first line, last line) of the cut; lines are 1-based and inclusive.
SOURCES = {
    "v2_acc3PN": ("x_v2/article.tex", 6550, 6738),
    "v2_en3PN": ("x_v2/article.tex", 6793, 6872),
    "v2_calPQ": ("x_v2/article.tex", 7361, 7410),
    "v2_ABcoeff": ("x_v2/article.tex", 7437, 7527),
    "v6_acc3PN": ("x_v6/LRR_2024_v3.tex", 4477, 4659),
    "v6_en3PN": ("x_v6/LRR_2024_v3.tex", 4671, 4753),
}
FILE_SHA256 = {
    "x_v2/article.tex": "79cc3e19e64fb7d236818afbcadf6d3c712aa7cc5329fe21b191b4b77b6f8b6b",
    "x_v6/LRR_2024_v3.tex": "b6b0a18b1ceb77b2aec8efd98eed848ebfc8cea6459c4b8ef45cde14bd9ad453",
}


def extract():
    os.makedirs(SNIP, exist_ok=True)
    for f, want in FILE_SHA256.items():
        got = hashlib.sha256(open(os.path.join(RAW, f), "rb").read()).hexdigest()
        assert got == want, (f, got)
    for name, (f, a, b) in SOURCES.items():
        lines = open(os.path.join(RAW, f), encoding="utf-8").read().split("\n")[a - 1:b]
        open(os.path.join(SNIP, name + ".tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
        print(f"{name}: {f} lines {a}-{b} ({len(lines)} lines)")


def snippet(name):
    return open(os.path.join(SNIP, name + ".tex"), encoding="utf-8").read()


# ---------------------------------------------------------------------------------------------
def _match_brace(s, i):
    """Index of the brace closing the '{' at s[i]."""
    assert s[i] == "{"
    d = 0
    for j in range(i, len(s)):
        if s[j] == "{":
            d += 1
        elif s[j] == "}":
            d -= 1
            if d == 0:
                return j
    raise ValueError("unbalanced brace")


def _frac(s):
    """Replace every \\frac{a}{b} by ((a)/(b)), innermost first."""
    while True:
        i = s.find("\\frac")
        if i < 0:
            return s
        j = i + 5
        while s[j] == " ":
            j += 1
        e1 = _match_brace(s, j)
        k = e1 + 1
        while s[k] == " ":
            k += 1
        e2 = _match_brace(s, k)
        s = s[:i] + "((" + s[j + 1:e1] + ")/(" + s[k + 1:e2] + "))" + s[e2 + 1:]


def _strip_tex(s):
    s = re.sub(r"(?<!\\)%[^\n]*", "", s)
    s = re.sub(r"\\label\{[^}]*\}", "", s)
    s = re.sub(r"\\begin\{[^}]*\}|\\end\{[^}]*\}", "", s)
    s = re.sub(r"\\(nonumber|nn)(?![A-Za-z])", "", s)
    s = s.replace("\\\\", " ")
    s = re.sub(r"\\(qquad|quad|negthinspace)(?![A-Za-z])", " ", s)
    s = re.sub(r"\\[:;,! ]", " ", s)
    s = s.replace("&", " ").replace("~", " ")
    s = re.sub(r"\\(?:[Bb]ig+[lr]?|left|right)(?![A-Za-z])\.?", "", s)
    s = s.replace("\\{", "(").replace("\\}", ")").replace("[", "(").replace("]", ")")
    return s


def _implicit_mult(s):
    s = re.sub(r"(?<=[A-Za-z0-9_)])\s+(?=[A-Za-z0-9_(@])", "*", s)
    s = re.sub(r"\)(?=[A-Za-z0-9_(@])", ")*", s)
    s = re.sub(r"(?<![A-Za-z_\d.])(\d+)(?=[A-Za-z_@(])", r"\1*", s)
    return re.sub(r"\s+", "", s)


def tex_to_string(s, vocabulary):
    """vocabulary: list of (regex, replacement) applied after the generic cleanup, in order."""
    s = _strip_tex(s)
    s = _frac(s)
    for pat, rep in vocabulary:
        s = re.sub(pat, rep, s)
    s = s.replace("\\ln", "@").replace("\\pi", "pi")
    s = re.sub(r"\^\{([^{}]*)\}", r"**(\1)", s)
    s = re.sub(r"\^(-?[0-9]+)", r"**\1", s)
    s = _implicit_mult(s)
    s = s.replace("@", "log")
    bad = re.search(r"[\\{}]", s)
    assert not bad, s[max(0, bad.start() - 80):bad.start() + 40]
    return s


# general-frame two-body vocabulary: scalar products, masses, radius, gauge constants -----------
GEN_VOCAB = [
    (r"([nv])_\{([12])\}", r"\1_\2"),
    (r"\(\s*(n_\{12\}|v_1|v_2)\s*(v_1|v_2|v_\{12\})\s*\)", r"(\1\2)"),
    (r"\\bm\{n\}_\{12\}", " (NVEC) "),
    (r"\\bm\{v\}_\{12\}", " (VVEC) "),
    (r"\(n_\{12\}v_\{12\}\)", "(nv1-nv2)"),
    (r"\(n_\{12\}v_1\)", "(nv1)"),
    (r"\(n_\{12\}v_2\)", "(nv2)"),
    (r"\(v_1v_\{12\}\)", "(v1sq-v1v2)"),
    (r"\(v_2v_\{12\}\)", "(v1v2-v2sq)"),
    (r"\(v_1v_2\)", "(v1v2)"),
    (r"v_\{12\}\^2", "(v1sq-2*v1v2+v2sq)"),
    (r"v_\{12\}\^4", "(v1sq-2*v1v2+v2sq)**2"),
    (r"v_1\^(\d)", lambda m: "(v1sq**%d)" % (int(m.group(1)) // 2)),
    (r"v_2\^(\d)", lambda m: "(v2sq**%d)" % (int(m.group(1)) // 2)),
    (r"r_\{12\}", "(r)"),
    (r"r'_([012])", r"(rp\1)"),
    (r"m_([12])", r"(m\1)"),
    (r"(?<![A-Za-z_0-9.])G(?![A-Za-z_0-9])", "(G)"),
]
GEN_SYMS = "G m1 m2 r nv1 nv2 v1sq v2sq v1v2 c rp0 rp1 rp2 NVEC VVEC".split()


def parse_general(tex, vocabulary=GEN_VOCAB):
    cut = len(tex)
    for mark in ("\\mathcal{O}", "\\calO"):
        i = tex.find(mark)
        if 0 <= i < cut:
            cut = i
    tex = re.sub(r"\\begin\{[^}]*\}|\\end\{[^}]*\}", "", tex[:cut])
    swap = False
    if "\\leftrightarrow" in tex:
        tex = re.sub(r"\+\s*1\s*\\leftrightarrow\s*2\s*\+?\s*$", "", tex.strip())
        swap = True
    tex = re.sub(r"^\s*(\\bm\{a\}_1|\\dE|E)\s*&?\s*=", "", tex.strip())
    s = tex_to_string(tex, vocabulary).rstrip("+-*")
    loc = {n: sp.Symbol(n) for n in GEN_SYMS}
    return parse_expr(s, local_dict=loc, transformations=standard_transformations), swap


def swap_labels(expr):
    """The 1<->2 relabelling for scalar functions (n21 = -n12)."""
    S = sp.Symbol
    m = {S("m1"): S("m2"), S("m2"): S("m1"), S("nv1"): -S("nv2"), S("nv2"): -S("nv1"),
         S("v1sq"): S("v2sq"), S("v2sq"): S("v1sq"), S("rp1"): S("rp2"), S("rp2"): S("rp1")}
    return expr.xreplace(m)


def acc_coeffs(name):
    """Coefficients (A, B) of a_1 = A n12 + B v12 from a snippet."""
    expr, swap = parse_general(snippet(name))
    assert not swap
    NV, VV = sp.Symbol("NVEC"), sp.Symbol("VVEC")
    A, B = sp.diff(expr, NV), sp.diff(expr, VV)
    assert not (A.has(NV) or A.has(VV) or B.has(NV) or B.has(VV))
    return A, B


def energy_expr(name):
    expr, swap = parse_general(snippet(name))
    return expr + swap_labels(expr) if swap else expr


def dim_violations(expr, vec_power):
    """Monomials of an acceleration coefficient breaking G m / r^2 scaling.

    A monomial G^k m^k v^p / (r^rho c^n) must have rho = k + 1 and n = 2k + p - 2 + vec_power,
    where vec_power is 0 for the coefficient of n12 and 1 for that of v12 (the vector carries a v).
    Returns the offending monomials (with their exponents).
    """
    c, G, m1, m2, r = (sp.Symbol(x) for x in "c G m1 m2 r".split())
    sq = [sp.Symbol(x) for x in ("v1sq", "v2sq", "v1v2")]
    nv = [sp.Symbol(x) for x in ("nv1", "nv2")]
    bad = []
    for t in sp.Add.make_args(sp.expand(expr)):
        pw = t.as_powers_dict()
        k = pw.get(G, 0)
        mm = pw.get(m1, 0) + pw.get(m2, 0)
        p = 2 * sum(pw.get(x, 0) for x in sq) + sum(pw.get(x, 0) for x in nv)
        rho = -pw.get(r, 0)
        n = -pw.get(c, 0)
        if not (k == mm and rho == k + 1 and n == 2 * k + p - 2 + vec_power):
            bad.append((t, dict(k=k, m=mm, rho=rho, p=p, n=n)))
    return bad


def correct_printed_typos(expr, vec_power):
    """Repair the printed r^6 on G^4 terms, which dimensions force to r^5.

    Only the case rho = k + 2 with every other exponent consistent is repaired; anything else raises.
    Returns (expr, list of repaired monomials as printed).
    """
    r = sp.Symbol("r")
    fixed, out = [], []
    bad = {t for t, d in dim_violations(expr, vec_power)}
    for t in sp.Add.make_args(sp.expand(expr)):
        if t in bad:
            pw = t.as_powers_dict()
            assert pw.get(r, 0) == -6 and pw.get(sp.Symbol("G"), 0) == 4, t
            out.append(t)
            t = t * r
        fixed.append(t)
    res = sp.Add(*fixed)
    assert not dim_violations(res, vec_power)
    return res, out


CM_VOCAB = [
    (r"\{\\pi\s*\}", r"\\pi"),
    (r"\\dot\{r\}", "(rd)"),
    (r"\\nu(?![A-Za-z])", "(nu)"),
    (r"\\Delta(?![A-Za-z])", "(Delta)"),
    (r"r''_0", "(rpp0)"),
    (r"r'_0", "(rp0)"),
    (r"(?<![A-Za-z\\])v\^(\d)", lambda m: "(v2**%d)" % (int(m.group(1)) // 2)),
    (r"(?<![A-Za-z\\_(])G(?![A-Za-z_(])", "(G)"),
]
CM_SYMS = "G m r nu Delta rd v2 c rp0 rpp0".split()


def cm_block(tex, name, stop):
    """Text of \\mathcal{name} &= ... up to the first stop marker after it."""
    i = tex.index("\\mathcal{%s} &=" % name) + len("\\mathcal{%s} &=" % name)
    j = min(k for k in (tex.find(m, i) for m in stop) if k >= 0)
    return tex[i:j]


def parse_cm(tex, name, stop):
    s = tex_to_string(cm_block(tex, name, stop), CM_VOCAB).rstrip("+-*,.")
    loc = {n: sp.Symbol(n) for n in CM_SYMS}
    return sp.expand(parse_expr(s, local_dict=loc, transformations=standard_transformations))


def cm_final(version):
    """(P, Q, A, B) of the centre-of-mass relations as typed in the given version ('v2' or 'v6').

    The repository snippets cover v2 only; v6's CM text is read from RAW directly in pn_reaction12.py.
    """
    pq, ab = snippet(version + "_calPQ"), snippet(version + "_ABcoeff")
    P = parse_cm(pq, "P", ["\\\\\n%%%"])
    Q = parse_cm(pq, "Q", ["\\end{align}"])
    A = parse_cm(ab, "A", ["\\label{Acoeff}"])
    B = parse_cm(ab, "B", ["\\label{Bcoeff}", "\\end{align}"])
    return P, Q, A, B


def acc_final(name, equal_logs=True):
    """(A, B, repaired) for a_1 = A n12 + B v12 with the dimensional repairs applied.

    equal_logs sets r'_1 = r'_2 = r'_0, the choice the 2024 text makes explicit.
    """
    A, B = acc_coeffs(name)
    A, fa = correct_printed_typos(A, 0)
    B, fb = correct_printed_typos(B, 1)
    if equal_logs:
        S = sp.Symbol
        sub = {S("rp1"): S("rp0"), S("rp2"): S("rp0")}
        A, B = A.subs(sub), B.subs(sub)
    return sp.expand(A), sp.expand(B), fa + fb


def report():
    out = {}
    for nm in ("v2_acc3PN", "v6_acc3PN"):
        A, B, rep = acc_final(nm)
        out[nm] = (A, B)
        print(f"{nm}: {len(sp.Add.make_args(A))} terms in A, {len(sp.Add.make_args(B))} in B, "
              f"{len(rep)} printed r^6 -> r^5 repairs:")
        for t in rep:
            print("   ", t)
    dA = sp.expand(out["v2_acc3PN"][0] - out["v6_acc3PN"][0])
    dB = sp.expand(out["v2_acc3PN"][1] - out["v6_acc3PN"][1])
    print("v2 - v6 after repairs: A:", dA, " B:", dB)
    return dA == 0 and dB == 0


def selftest():
    ok = True
    # parser on a hand-checked string: \frac{G m_2}{r_{12}^2}(4 (n_{12}v_1) - 3 (n_{12}v_2))
    tx = r"\frac{G m_2}{r_{12}^2} \left( 4 (n_{12}v_1) - 3 (n_{12}v_2) \right) \bm{v}_{12}"
    e, _ = parse_general(tx)
    want = sp.Symbol("G") * sp.Symbol("m2") / sp.Symbol("r") ** 2 * (4 * sp.Symbol("nv1") - 3 * sp.Symbol("nv2")) * sp.Symbol("VVEC")
    ok &= sp.simplify(e - want) == 0
    print("parser hand check:", "ok" if ok else "FAIL")
    # mutation: a dropped factor must be caught
    bad = sp.simplify(e - want.subs(sp.Symbol("m2"), 2 * sp.Symbol("m2"))) == 0
    print("mutation caught:", not bad)
    ok &= not bad
    return ok


if __name__ == "__main__":
    if "--extract" in sys.argv:
        extract()
    elif "--report" in sys.argv:
        sys.exit(0 if report() else 1)
    elif "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    else:
        print(__doc__)
