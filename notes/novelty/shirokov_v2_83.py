#!/usr/bin/env python3
"""Checks for notes/novelty/shirokov_v2_83.md (#83): the table of every quote or number taken from
arXiv:2608.24577 in Papers I-II, notes/novelty/RESULTS.md and notes/references_check.md.

Run from the repository root:

    python3 notes/novelty/shirokov_v2_83.py [--arxiv DIR] [--mutate=droprow|needle|arith|trigger]

Checks (the exit code is 1 if any fails):
  T1  every line of the four files that names Shirokov, Nachevsky or 2608.24577 is cited in the table;
  T2  every cited line exists, and every number on a cited line or a Shirokov line is in the table text;
  A1  (with --arxiv) every needle of the table rows is present in, or absent from, the v1 and v2 texts
      as the row says; the texts come from the arXiv PDFs and HTML pages in DIR (downloaded there
      when missing), whose sha256 are recorded below;
  N1  the derived numbers (a d^2 / Mbar, mass offsets, 1PN contraction, flip ratio) recomputed from the
      quoted inputs match the table.

--mutate=droprow  deletes the table row B14 before T1 and T2: both must fail.
--mutate=needle   expects the v1-only number 0.995 in v2 (A1 must fail; needs --arxiv).
--mutate=arith    changes the v1 acceleration 1.549e-4 to 1.449e-4 (N1 must fail).
--mutate=trigger  adds a line that names Shirokov to RESULTS.md as read (T1 must fail).
Standard library only. The arXiv files are data: they are parsed, never executed.
"""
import hashlib
import html.parser
import os
import re
import subprocess
import sys
import urllib.request
import zlib

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
# The table cites lines of the four files as they were at this commit; --at=worktree reads the files on disk.
AT = "c441343"
NOTE = os.path.join(ROOT, "notes", "novelty", "shirokov_v2_83.md")
FILES = {
    "P1": "paper/1-thresholds/main.tex",
    "P2": "paper/2-boson-star/main.tex",
    "R": "notes/novelty/RESULTS.md",
    "C": "notes/references_check.md",
}
TRIGGER = re.compile(r"Shirokov|Nachevsky|2608\.24577")

# arXiv documents. The PDFs are fixed per version; the HTML renderings can change when arXiv
# regenerates them, so a changed HTML hash only switches off the HTML half of A1.
SOURCES = {
    "pdf1": ("2608.24577v1.pdf", "https://arxiv.org/pdf/2608.24577v1",
             "f22e3acdbca22e75882521b16d15df87c922452314f9cb73e4795e9059e90eec"),
    "pdf2": ("2608.24577v2.pdf", "https://arxiv.org/pdf/2608.24577v2",
             "be12c82d7d3c4b9c49d72365d1ea1636b9bc0ad3a896f68175c5e92c10f4ce26"),
    "htm1": ("htmlv1.html", "https://arxiv.org/html/2608.24577v1",
             "d4294bbab479bfeefeef40a411cf2674830053969f9bd650ce43ff6d90613a15"),
    "htm2": ("htmlv2.html", "https://arxiv.org/html/2608.24577v2",
             "f538ca8176170ca48ac10c77be600c2e710431d43c668b7a0c458042705281a6"),
    "abs1": ("absv1.html", "https://arxiv.org/abs/2608.24577v1",
             "a97f6b4ae161902ec35a7471b343cbe544555a3e8d30812dcd5ba588552a1955"),
    "abs2": ("absv2.html", "https://arxiv.org/abs/2608.24577v2",
             "816dd91502a016d9dcc452e28cefc15154ef48538aa1fc791a248dc409a20a9c"),
}

# Needles per table row. Strings are searched with all whitespace removed (numbers, phrases).
# Prefixes: "w:" regex with word boundaries on the spaced text (PDF or HTML); "h:" HTML only;
# "p:" PDF only; "a:" the arXiv abstract page. A plain needle must agree in PDF and HTML.
# has1/has2 must be present in v1/v2; no1/no2 must be absent.
NEEDLES = {
    "A1": dict(has1=["w:first asymptotically flat bod(?:y|ies)"], has2=["w:first asymptotically flat bod(?:y|ies)"]),
    "A2": dict(has1=["w:negative ADM mass"], has2=["w:negative ADM mass"]),
    "A3": dict(has1=["not asymptotic stability".replace(" ", "")], has2=["nosignofinstability"]),
    "A4": dict(has1=["10240", "2.18"], has2=["10240", "2.18"]),
    "A5": dict(has1=["w:negative ADM mass"], has2=["w:negative ADM mass"]),
    "A6": dict(has1=["h:inertialandpassivemassespositive"], has2=["h:positiveinertialandpassivemasses"]),
    "A7": dict(has1=["0.7603"], has2=["0.7603"]),
    "A8": dict(has1=["0.014295", "0.014350"], has2=["0.014293", "0.014350"], no2=["0.014295"]),
    "A9": dict(has1=["4.34", "4.41"], has2=["4.34"], no2=["4.41"]),
    "A10": dict(has1=["h:3\\times10^{-3}"], has2=["h:3\\times10^{-3}"]),
    "A11": dict(no1=["w:enclosed"], no2=["w:enclosed"], has2=["h:r\\approx5.2", "h:1.9\\%"]),
    "A12": dict(has2=["h:1.9\\%"]),
    "A14": dict(has1=["0.632", "0.604", "20.0"], has2=["+0.11", "0.12"], no2=["0.632", "0.604"]),
    "A15": dict(has1=["w:NIKITA M. SHIROKOV"], has2=["w:Ilya Nachevsky"]),
    "B2": dict(no1=["w:eigenvalue|quasinormal"], no2=["w:eigenvalue|quasinormal"]),
    "B3": dict(has1=["1.549", "h:lands8\\%above"], has2=["h:1.01\\pm0.01", "1.01", "1.45"], no2=["1.549", "1.55"]),
    "B4": dict(has1=["w:first asymptotically flat body"], has2=["w:first asymptotically flat bodies"]),
    "B5": dict(has1=["a:Submittedon25Aug2026", "p:August26,2026"],
               has2=["a:Submittedon25Aug2026(v1),lastrevised26Oct2026", "p:October27,2026"]),
    "B6": dict(has1=["0.632", "0.604", "0.648", "notasymptoticstability", "5.4"],
               no2=["0.632", "0.604", "0.648", "notasymptoticstability"]),
    "B7": dict(has2=["a:v2:fourth-ordertimeintegrationandcorrectedinitialdata,allsimulationsrerun"]),
    "B8": dict(has2=["AstarofnegativeADMmassthusshowsnosignofinstabilityovertheevolvedtime"],
               no1=["thusshowsnosignofinstability"]),
    "B9": dict(has1=["Stabilityagainstsidewaysperturbations"], has2=["h:stableagainstsidewaysperturbations"]),
    "B10": dict(no1=["w:Ivanov|Havas|Goldberg|Price|Cao"], no2=["w:Ivanov|Havas|Goldberg|Price|Cao"]),
    "B11": dict(has1=["w:field equations of both sectors keep their canonical form"],
                has2=["w:same Klein.Gordon equation for both"]),
    "B12": dict(has1=["a:latestversion26Oct2026(v2)"],
                has2=["a:lastrevised26Oct2026(thisversion,v2)", "2610.13206"]),
    "B13": dict(has1=["2604.00071"], has2=["2604.00071"]),
    "B14": dict(has1=["0.995", "0.597"], has2=["h:0.99\\pm0.02", "0.99", "R0.60", "R0.80", "R1.33"],
                no2=["0.995", "w:ladder"]),
    "C3": dict(has1=["thirty-fourevolutions", "0.056c"],
               has2=["24simulations", "0.042c", "thepairreachesatenthofit"], no2=["0.056c", "thirty-four"]),
    "C4": dict(has1=["0.632"], no2=["0.632"]),
}
NO_NEEDLE = {
    "A13": "profile tables are in the author's repository, not in either version",
    "B1": "INSPIRE record, not an arXiv text",
    "B15": "count of the #51 searches; the revision date is checked in B5",
    "B16": "recommendations, no number or source",
    "C1": "the abstract pages are checked by the a: needles of B5 and B12",
    "C2": "abstract pages and INSPIRE, see B1, B5 and A15",
    "C5": "INSPIRE record, see B1",
    "C6": "other papers' records",
}


# ---------------------------------------------------------------- table
def read_table(mutate=None):
    rows = {}
    on = False
    with open(NOTE, encoding="utf8") as fh:
        for ln in fh:
            if "<!-- table:begin -->" in ln:
                on = True
                continue
            if "<!-- table:end -->" in ln:
                on = False
            if not on or not ln.startswith("|"):
                continue
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if len(cells) < 6 or not re.fullmatch(r"[A-Z]\d+", cells[0]):
                continue
            rows[cells[0]] = cells
    if mutate == "droprow":
        rows.pop("B14", None)
    return rows


def expand(ref):
    """'P2:84-88' -> [('P2', 84) ... ('P2', 88)]; refs are separated by ', ' or '; '."""
    out = []
    for part in re.split(r"[,;]\s*", ref.strip()):
        m = re.fullmatch(r"(P1|P2|R|C):(\d+)(?:-(\d+))?", part.strip())
        if not m:
            continue
        a, b = int(m.group(2)), int(m.group(3) or m.group(2))
        out += [(m.group(1), n) for n in range(a, b + 1)]
    return out


def number_tokens(text):
    """Decimals, integers of 100 or more, and integers before a percent sign."""
    t = re.sub(r"\d{4}-\d{2}-\d{2}", " ", text)            # dates
    t = re.sub(r"\d{4}\.\d{4,5}(v\d)?", " ", t)             # arXiv ids
    t = re.sub(r"#\d+", " ", t)                             # issue numbers
    t = re.sub(r"\b(19|20)\d\d\b", " ", t)                  # years
    t = re.sub(r"\\cite\{[^}]*\}|\\ref\{[^}]*\}|\\label\{[^}]*\}", " ", t)
    out = set()
    for m in re.finditer(r"(?<![\w.])(\d+(?:\.\d+)?)(\s*(?:\\)?%)?(?!\w)", t):
        tok, pct = m.group(1), m.group(2)
        if "." in tok or int(tok) >= 100 or pct:
            out.add(tok)
    return out


def in_text(tok, text):
    return re.search(r"(?<![\d.])" + re.escape(tok) + r"(?!\d|\.\d)", text) is not None


def read_lines(key, mutate=None):
    if AT == "worktree":
        with open(os.path.join(ROOT, FILES[key]), encoding="utf8") as fh:
            text = fh.read()
    else:
        text = subprocess.run(["git", "-C", ROOT, "show", AT + ":" + FILES[key]], check=True,
                              capture_output=True).stdout.decode("utf8")
    lines = text.split("\n")
    if mutate == "trigger" and key == "R":
        lines.append("A planted sentence about Shirokov that the table does not cite.")
    return lines


def check_table(rows, mutate):
    fails = 0
    refs = {}
    for rid, c in rows.items():
        for k, n in expand(c[1]):
            refs.setdefault((k, n), []).append(rid)
    cache = {k: read_lines(k, mutate) for k in FILES}
    # T1: every trigger line is cited
    missing, total = [], 0
    for k, lines in cache.items():
        for i, ln in enumerate(lines, 1):
            if TRIGGER.search(ln):
                total += 1
                if (k, i) not in refs:
                    missing.append((k, i, ln.strip()[:80]))
    print(f"T1 trigger lines in the four files: {total}; cited by the table: {total - len(missing)}")
    for k, i, s in missing:
        print(f"   NOT CITED  {k}:{i}  {s}")
    fails += bool(missing)
    # T2: cited lines exist; the numbers on cited lines and on trigger lines are in the table text
    # (the cell of line refs is excluded)
    table_text = " ".join(" ".join(c[2:]) for c in rows.values())
    bad_ref, bad_num, ntok = [], [], 0
    trig = {(k, i) for k, lines in cache.items() for i, ln in enumerate(lines, 1) if TRIGGER.search(ln)}
    checked = {kn: refs.get(kn, []) for kn in set(refs) | trig}
    for (k, n), ids in sorted(checked.items()):
        if n > len(cache[k]) or not cache[k][n - 1].strip():
            bad_ref.append((k, n, ids))
            continue
        for tok in sorted(number_tokens(cache[k][n - 1])):
            ntok += 1
            if not in_text(tok, table_text):
                bad_num.append((k, n, tok))
    print(f"T2 lines checked (cited or naming Shirokov): {len(checked)}; number tokens checked: {ntok}")
    for k, n, ids in bad_ref:
        print(f"   NO SUCH LINE  {k}:{n}  (rows {ids})")
    for k, n, tok in bad_num:
        print(f"   NUMBER NOT IN TABLE  {k}:{n}  {tok}")
    fails += bool(bad_ref or bad_num)
    # every row has a needle entry or a stated reason
    if mutate != "droprow":
        unknown = (set(NEEDLES) | set(NO_NEEDLE)) - set(rows)
        unlisted = {i for i in rows if i not in NEEDLES and i not in NO_NEEDLE}
        if unknown or unlisted:
            print("   rows without a needle entry:", sorted(unlisted), "; entries without a row:", sorted(unknown))
            fails += 1
    return fails


# ---------------------------------------------------------------- arXiv texts
class Html2Text(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.o, self.skip, self.math = [], 0, 0

    def handle_starttag(self, t, a):
        a = dict(a)
        if t in ("script", "style"):
            self.skip += 1
        if t == "math":
            self.o.append(" " + a.get("alttext", "") + " ")
            self.math += 1
        if t in ("p", "div", "h1", "h2", "h3", "h4", "section", "tr", "li", "figcaption", "br", "table") \
                and not self.math:
            self.o.append("\n")
        if t in ("td", "th"):
            self.o.append(" | ")

    def handle_endtag(self, t):
        if t in ("script", "style"):
            self.skip -= 1
        if t == "math":
            self.math -= 1

    def handle_data(self, d):
        if not self.skip and not self.math:
            self.o.append(d)


def html_text(path):
    p = Html2Text()
    p.feed(open(path, encoding="utf8").read())
    return re.sub(r"[ \t]+", " ", "".join(p.o))


def pdf_text(path):
    d = open(path, "rb").read()
    out = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", d, re.S):
        try:
            t = zlib.decompress(m.group(1))
        except Exception:
            continue
        if b"TJ" not in t and b"Tj" not in t:
            continue
        for blk in re.finditer(rb"\[(.*?)\]\s*TJ|\((.*?)(?<!\\)\)\s*Tj", t, re.S):
            if blk.group(1) is not None:
                parts = []
                for it in re.finditer(rb"\(((?:\\.|[^\\)])*)\)|(-?\d+\.?\d*)", blk.group(1)):
                    if it.group(1) is not None:
                        parts.append(it.group(1).decode("latin1"))
                    elif float(it.group(2)) < -200:
                        parts.append(" ")
                out.append("".join(parts))
            else:
                out.append(blk.group(2).decode("latin1"))
    return "\n".join(out)


def load_texts(d):
    os.makedirs(d, exist_ok=True)
    texts, skip_html, fails = {}, {1: False, 2: False}, 0
    for key, (name, url, want) in SOURCES.items():
        path = os.path.join(d, name)
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "negative-mass-check"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as fh:
                fh.write(r.read())
        got = hashlib.sha256(open(path, "rb").read()).hexdigest()
        ok = got == want
        print(f"   {name}: sha256 {'matches' if ok else 'DIFFERS'} {got[:16]}")
        if not ok and key.startswith("pdf"):
            fails += 1
        if not ok and key.startswith("htm"):
            skip_html[int(key[-1])] = True
            continue
        texts[key] = pdf_text(path) if key.startswith("pdf") else html_text(path)
    return texts, skip_html, fails


def flat(s, pdf=False):
    s = re.sub(r"\s+", "", s)
    return s.replace(":", ".") if pdf else s


def found(needle, v, T, skip_html):
    """True, False, or 'split' when the PDF and the HTML disagree."""
    kind, body = "", needle
    m = re.match(r"([whpa]):(.*)", needle, re.S)
    if m:
        kind, body = m.group(1), m.group(2)
    if kind == "a":
        return body in flat(T[f"abs{v}"])
    if kind == "w":
        spaced = [re.sub(r"\s+", " ", T[k]) for k in (f"pdf{v}", f"htm{v}") if k in T]
        return any(re.search(r"\b(?:" + body + r")\b", s) for s in spaced)
    srcs = []
    if kind in ("", "p"):
        srcs.append(body in flat(T[f"pdf{v}"], True))
    if kind in ("", "h") and not skip_html[v]:
        srcs.append(body in flat(T[f"htm{v}"]))
    if all(srcs):
        return True
    return "split" if any(srcs) else False


def check_arxiv(rows, d, mutate):
    print("A1 arXiv texts (PDF, HTML and abstract page of v1 and v2)")
    T, skip_html, fails = load_texts(d)
    needles = {k: {kk: list(vv) for kk, vv in v.items()} for k, v in NEEDLES.items()}
    if mutate == "needle":
        needles["B14"]["has2"].append("0.995")
    n_ok = n_bad = 0
    for rid, spec in needles.items():
        if rid not in rows:
            continue
        for key, want in (("has1", True), ("has2", True), ("no1", False), ("no2", False)):
            v = int(key[-1])
            for nd in spec.get(key, []):
                got = found(nd, v, T, skip_html)
                if got == "split":
                    print(f"   PDF and HTML disagree: {rid} v{v} {nd!r}")
                    n_bad += 1
                elif got == want:
                    n_ok += 1
                else:
                    print(f"   FAIL {rid} v{v}: {nd!r} should be {'present' if want else 'absent'}")
                    n_bad += 1
    print(f"A1 needles as the table says: {n_ok}; failing: {n_bad}")
    return fails + bool(n_bad)


# ---------------------------------------------------------------- derived numbers
def derived(mutate):
    a_v1 = 1.449e-4 if mutate == "arith" else 1.549e-4
    a_v2 = 1.45e-4
    mbar = 0.014322
    d = 10.0
    e1 = 0.014350 - 0.014295 + 0.014350 * 0.014295 / d     # E_tot = mu+ + mu- - mu+ mu-/d, mu- < 0
    e2 = 0.014350 - 0.014293 + 0.014350 * 0.014293 / d
    return [
        ("v1 a d^2/Mbar, a = %.3e" % a_v1, a_v1 * d * d / mbar, 1.08, 0.005),
        ("v2 a d^2/Mbar, a = 1.45e-4 (quoted 1.01 +- 0.01)", a_v2 * d * d / mbar, 1.01, 0.005),
        ("Mbar from the v1 masses", (0.014350 + 0.014295) / 2, 0.014322, 1e-6),
        ("Mbar from the v2 masses", (0.014350 + 0.014293) / 2, 0.014322, 1e-6),
        ("mass offset, canonical (0.014626 against 0.014350), %", 100 * (0.014626 - 0.014350) / 0.014626, 1.9, 0.1),
        ("mass offset, phantom against v1 (0.014580 against 0.014295), %", 100 * (0.014580 - 0.014295) / 0.014580, 1.95, 0.05),
        ("mass offset, phantom against v2 (0.014580 against 0.014293), %", 100 * (0.014580 - 0.014293) / 0.014580, 1.97, 0.05),
        ("v1 |M-|/M+", 0.014295 / 0.014350, 0.996, 0.0005),
        ("v2 |M-|/M+", 0.014293 / 0.014350, 0.996, 0.0005),
        ("1PN rigid ratio 1 + mu+/d", 1 + 0.014350 / d, 1.0014, 0.0001),
        ("E_tot, v1 masses, x 1e-5", e1 * 1e5, 7.6, 0.1),
        ("E_tot, v2 masses, x 1e-5", e2 * 1e5, 7.75, 0.1),
        ("1PN change of d at t = 200, -E_tot t^2/(2 d^2), v2 masses", -e2 * 200 ** 2 / (2 * d * d), -0.0155, 0.0005),
        ("v1 flip 0.995 +- 0.03 against 1.0014, in sigma", (1.0014 - 0.995) / 0.03, 0.2, 0.05),
        ("v2 flip 0.99 +- 0.02 against 1.0014, in sigma", (1.0014 - 0.99) / 0.02, 0.57, 0.05),
        ("v2 change of d at t = 200 (cores, +0.05 % of 10)", 0.0005 * d, 0.005, 1e-6),
    ]


def check_derived(mutate):
    fails = 0
    print("N1 derived numbers")
    for name, got, want, tol in derived(mutate):
        ok = abs(got - want) <= tol
        print(f"   {'ok  ' if ok else 'FAIL'} {name}: {got:.6g} (table {want})")
        fails += not ok
    return fails


# ---------------------------------------------------------------- main
def main(argv):
    global AT
    mutate, arxiv = None, None
    for i, a in enumerate(argv[1:], 1):
        if a.startswith("--at="):
            AT = a.split("=", 1)[1]
        elif a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
        elif a == "--arxiv":
            arxiv = argv[i + 1]
        elif a.startswith("--arxiv="):
            arxiv = a.split("=", 1)[1]
    if mutate not in (None, "droprow", "needle", "arith", "trigger"):
        print("unknown mutation", mutate)
        return 2
    if mutate == "needle" and not arxiv:
        print("--mutate=needle needs --arxiv DIR")
        return 2
    print("mutation:", mutate or "none")
    print("files read at:", AT)
    rows = read_table(mutate)
    print(f"table rows: {len(rows)}")
    fails = check_table(rows, mutate)
    if arxiv:
        fails += check_arxiv(rows, arxiv, mutate)
    fails += check_derived(mutate)
    print("RESULT:", "FAIL" if fails else "PASS", f"({fails} failing check groups)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
