#!/usr/bin/env python3
"""Check every quote cited in notes/novelty/one_mode_prior23.md against the downloaded source it comes from (#23).

For each source: the sha256 of the downloaded file must equal the sum recorded when it was fetched, then each quote
must occur in the source text. TeX sources are matched after collapsing whitespace, and the location is the TeX line
where the quote starts. The thesis is a PDF read with `pdftotext -layout`; pdftotext drops the fi/fl/ff ligatures, so
both the quote and the page text lose those letter pairs before they are compared, and the location is the PDF page.
Each quote has a source form (what is in the file) and a shown form (what the record prints); the record must contain
every shown form and cite every quote id as [Qnn].

Controls run before the real data and must pass: a planted quote wrapped over lines is found at its line; the same quote with one
word changed is not; a ligature-stripped page matches its quote and a one-word change does not; a hyphen-split word is
found. A control that fails stops the run before any real source is read.

Usage (from the repository root):
  python3 -I notes/novelty/one_mode_prior23_quotes.py [--papers DIR] [--sums FILE] [--record FILE] [--greps FILE]
                                                      [--mutate=NAME]
Mutations (each must fire, exit 1): altersum, altertext, dropsource, swapsource, dropcite, alterrecord.
Exit codes: 0 all checks pass; 1 a check failed or a mutation fired; 2 a mutation fired nothing.
"""
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import unicodedata

HOME = os.path.expanduser("~")
PAPERS = os.path.join(HOME, "Source/negative-mass-i23-papers")
SUMS = os.path.join(HOME, "Source/negative-mass-raw/I23-rpi5/sha256_sources.txt")
RECORD = "notes/novelty/one_mode_prior23.md"

# key -> (sums id, directory, main TeX file or None for the thesis PDF)
SOURCES = {
    "GGS09a": ("0806.0608", "0806.0608", "tex/phantom_lin.tex"),
    "GGS09c": ("0906.0420", "0906.0420", "tex/phantom_charged.tex"),
    "CPS20": ("1911.13103", "1911.13103", "tex/GaugeInvariantWHPerturbations.tex"),
    "CPP19": ("1805.02602", "1805.02602", "tex/main.tex"),
    "TS13": ("1309.2058", "1309.2058", "tex/NdimWH_130910rev2.tex"),
    "BFZ11": ("1109.6576", "1109.6576", "tex/_STAB2K.TEX"),
    "BKZ12": ("1205.2224", "1205.2224", "tex/Stab1q.tex"),
    "KI03": ("hep-th/0305147", "hep-th_0305147", "tex/ZerilliEq.tex"),
    "GHI04": ("hep-th/0409307", "hep-th_0409307", "tex/negmass.tex"),
    "Kimura17": ("1706.01447", "1706.01447", "tex/2017_1018_no01_Sdeformation_re_submit.tex"),
    "Bron18": ("1802.00098", "1802.00098", "tex/_ye-wh-r.tex"),
    "S2610": ("2610.38659", "2610.38659", "tex/main.tex"),
    "S2611": ("2611.00541", "2611.00541", "tex/scalarization_ellis.tex"),
    "Dz13": ("1309.2448", "1309.2448", "tex/rotworm.tex"),
    "Cremona21": ("cremona-thesis", "cremona-thesis", None),
}

# (id, source, text as in the file, text as the record prints it)
QUOTES = [
    ("Q01", "GGS09a", "possess precisely one unstable, exponentially in time growing mode",
     "possess precisely one unstable, exponentially in time growing mode"),
    ("Q02", "GGS09a", "that $H$ possesses exactly one bound state", "that H possesses exactly one bound state"),
    ("Q03", "GGS09a",
     "Nevertheless, we may still expect the existence of a unique bound state with negative energy by continuity.",
     "Nevertheless, we may still expect the existence of a unique bound state with negative energy by continuity."),
    ("Q04", "GGS09c", "so the above argument based on the nodal theorem does not directly apply",
     "so the above argument based on the nodal theorem does not directly apply"),
    ("Q05", "GGS09c",
     "It then follows from the results in Ref. \\cite{hApQ95} that there is a unique bound state with negative energy, "
     "as in the subcritical case.",
     "It then follows from the results in Ref. [hApQ95] that there is a unique bound state with negative energy, "
     "as in the subcritical case."),
    ("Q06", "GGS09c", "(iii) $f_n$ has exactly one zero on the interval $x > n$",
     "(iii) f_n has exactly one zero on the interval x > n"),
    ("Q07", "GGS09c", "We prove that all subcritical and all critical solutions possess one exponentially in time "
     "growing mode.",
     "We prove that all subcritical and all critical solutions possess one exponentially in time growing mode."),
    ("Q08", "CPS20",
     "it follows that for each $\\gamma_1$ including $\\gamma_1 = 0$, the Schr\\\"odinger operator in the master "
     "equation possesses a single bound state with negative energy",
     "it follows that for each γ₁ including γ₁ = 0, the Schrödinger operator in the master equation possesses a "
     "single bound state with negative energy"),
    ("Q09", "CPS20", "which is not normalizable but still has a single zero",
     "which is not normalizable but still has a single zero"),
    ("Q10", "CPS20",
     "eventually showing that the wormhole under consideration is unstable in any dimension",
     "eventually showing that the wormhole under consideration is unstable in any dimension"),
    ("Q11", "CPS20", "Let us now sketch some spectral features", "Let us now sketch some spectral features"),
    ("Q12", "CPP19", "In \\cite{Gon} the linear instability of the general Bronnikov solution is derived",
     "In [Gon] the linear instability of the general Bronnikov solution is derived"),
    ("Q13", "TS13", "find them in any dimension $n$. There exists one negative eigenvalue",
     "find them in any dimension n. There exists one negative eigenvalue"),
    ("Q14", "TS13", "we showed that the solutions have one negative mode",
     "we showed that the solutions have one negative mode"),
    ("Q15", "BFZ11", "we prove the instability of all static solutions with",
     "we prove the instability of all static solutions with"),
    ("Q16", "S2610",
     "in four dimensions it possesses a single exponentially growing radial mode, as established by several "
     "complementary formulations",
     "in four dimensions it possesses a single exponentially growing radial mode, as established by several "
     "complementary formulations"),
    ("Q17", "S2610", "The instability persists for the higher-dimensional generalizations, which likewise possess a "
     "radial unstable mode",
     "The instability persists for the higher-dimensional generalizations, which likewise possess a radial unstable "
     "mode"),
    ("Q18", "S2611", "The inequality is strict because a threshold state does not itself grow.",
     "The inequality is strict because a threshold state does not itself grow."),
    ("Q19", "Cremona21", "In Appendix D.1 we prove the following facts which are valid for every",
     "In Appendix D.1 we prove the following facts which are valid for every"),
    ("Q20", "Cremona21", "Hereafter we will prove analytically that H actually possesses eigenvalues",
     "Hereafter we will prove analytically that H actually possesses eigenvalues"),
    ("Q21", "Cremona21", "there is numerical evidence that H has just one eigenvalue",
     "there is numerical evidence that H has just one eigenvalue"),
    ("Q22", "Cremona21", "and (D.7) cannot be applied", "and (D.7) cannot be applied"),
    ("Q23", "Cremona21", "is the number of zeroes of", "is the number of zeroes of"),
    ("Q24", "Cremona21", "for many values of d between 3 and 499", "for many values of d between 3 and 499"),
    ("Q25", "Cremona21", "Let us accept Eq. (D.17) in any dimension", "Let us accept Eq. (D.17) in any dimension"),
    ("Q26", "Cremona21", "from now on we accept this result as true", "from now on we accept this result as true"),
    ("Q27", "Cremona21", "and proved that it is linearly unstable, in any dimension, under spherically symmetric "
     "time-dependent perturbations.",
     "and proved that it is linearly unstable, in any dimension, under spherically symmetric time-dependent "
     "perturbations."),
    ("Q28", "Cremona21", "one can prove that the operator H has exactly one negative",
     "one can prove that the operator H has exactly one negative"),
    ("Q29", "Cremona21", "for all the tested values of d", "for all the tested values of d"),
    ("Q30", "Cremona21", "has just one zero (the point x = 0)", "has just one zero (the point x = 0)"),
    ("Q31", "Cremona21", "The forthcoming statements are extracted from Refs.",
     "The forthcoming statements are extracted from Refs."),
    ("Q32", "CPS20",
     "Due to general facts on Schr\\\"odinger operators~\\cite{Ber}, and to a specific analysis performed in~"
     "\\cite{jGfGoS09a} for the potential",
     "Due to general facts on Schrödinger operators [Ber], and to a specific analysis performed in [GGS09a] for the "
     "potential"),
    ("Q33", "Cremona21", "we can profit from the discussion in Appendices D.1 and E.1 on the spectra of this operator",
     "we can profit from the discussion in Appendices D.1 and E.1 on the spectra of this operator"),
    ("Q34", "S2610", "Besides the ordinary unstable mode of the static wormhole, rotation renders the descendant of its "
     "non-normalizable zero mode normalizable.",
     "Besides the ordinary unstable mode of the static wormhole, rotation renders the descendant of its "
     "non-normalizable zero mode normalizable."),
    ("Q35", "Dz13", "(a) the single unstable mode of the static wormhole,",
     "(a) the single unstable mode of the static wormhole,"),
    ("Q36", "Dz13", "as expected, there is a normalizable unstable mode in the static case",
     "as expected, there is a normalizable unstable mode in the static case"),
    ("Q37", "Dz13", "which is, however, not normalizable.", "which is, however, not normalizable."),
    ("Q38", "CPP19", "in \\cite{Gon} it is proved that the discrete spectrum of $\\Ha$ consists of exactly one eigenvalue",
     "in [Gon] it is proved that the discrete spectrum of H_a consists of exactly one eigenvalue"),
    ("Q39", "Kimura17", "if $h_1(x_2 - x_1) \\ge \\pi/2$, there exists at least one bound state",
     "if h₁(x₂ − x₁) ≥ π/2, there exists at least one bound state"),
]

# patterns for the negative statements: lines of each TeX source that speak about a count of unstable modes
GREP = re.compile(r"(exactly|precisely|only|single|unique|one)\s+(\w+\s+){0,3}(unstable|negative|growing|bound|mode|"
                  r"eigenvalue)|any dimension|higher.dimension|arbitrary dimension|D\s*>\s*4", re.I)


def skel(s):
    s = unicodedata.normalize("NFKC", s)
    s = re.sub(r"[\x1b-\x1f]", "", s)  # the thesis font puts ligatures at these codes; str.isspace() calls them blanks
    for lig in ("ffi", "ffl", "ff", "fi", "fl"):
        s = s.replace(lig, "")
    return re.sub(r"\s+", " ", s).strip()


def collapse(s):
    """Collapse whitespace and return (string, line number of each character, 1-based)."""
    out, lines = [], []
    line, prev_space = 1, True
    for ch in s:
        if ch.isspace():
            if not prev_space:
                out.append(" ")
                lines.append(line)
            prev_space = True
        else:
            out.append(ch)
            lines.append(line)
            prev_space = False
        if ch == "\n":
            line += 1
    return "".join(out), lines


def find_tex(text, quote):
    flat, lines = collapse(text)
    q = re.sub(r"\s+", " ", quote).strip()
    i = flat.find(q)
    return None if i < 0 else lines[i]


def find_pdf(pages, quote):
    """Return the 1-based page numbers whose text contains the quote, ligature letters ignored on both sides."""
    q = skel(quote)
    hits = []
    for n, p in enumerate(pages, 1):
        if q in skel(p) or q in skel(re.sub(r"-\n\s*", "", p)):
            hits.append(n)
    return hits


def printed_page(page):
    nums = [ln.strip() for ln in page.splitlines() if re.fullmatch(r"\s*\d{1,3}\s*", ln)]
    return nums[-1] if nums else "?"


def controls():
    ok = True
    t = "alpha beta\n   the operator has\n   exactly one bound state here\nomega\n"
    ok &= find_tex(t, "the operator has exactly one bound state") == 2
    ok &= find_tex(t, "the operator has exactly two bound state") is None
    pages = ["intro dened by the operator\n12\n", "the satised condition\n13\n"]
    ok &= find_pdf(pages, "defined by the operator") == [1]
    ok &= find_pdf(pages, "definite by the operator") == []
    ok &= find_pdf(["we pre-\nsume the case\n7\n"], "we presume the case") == [1]
    ok &= find_pdf(["we pre-\nsume the case\n7\n"], "we assume the case") == []
    ok &= printed_page(pages[1]) == "13"
    return ok


def load_sums(path):
    sums = {}
    for ln in open(path, encoding="utf-8"):
        f = ln.rstrip("\n").split("\t")
        if len(f) >= 6:
            sums[f[1]] = f[-1]
    return sums


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main():
    args = sys.argv[1:]
    papers, sums_path, record, greps_out, mutate = PAPERS, SUMS, RECORD, None, None
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--papers":
            papers = args[i + 1]; i += 1
        elif a == "--sums":
            sums_path = args[i + 1]; i += 1
        elif a == "--record":
            record = args[i + 1]; i += 1
        elif a == "--greps":
            greps_out = args[i + 1]; i += 1
        elif a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
        else:
            print("unknown argument", a)
            return 1
        i += 1

    if not controls():
        print("CONTROL FAIL: a planted quote check did not behave; real sources not read")
        return 1
    print("controls: planted quote found at its line, changed word not found, ligature page matched, hyphen joined")

    sources, quotes = dict(SOURCES), list(QUOTES)
    sums = load_sums(sums_path)
    if mutate == "altersum":
        sums["0806.0608"] = "0" * 64
    if mutate == "dropsource":
        sources.pop("Cremona21")
    if mutate == "swapsource":
        quotes = [(q, "GGS09a" if q == "Q13" else s, a, b) for q, s, a, b in quotes]

    bad = 0
    text, pages = {}, {}
    for key, (sid, d, tex) in sources.items():
        base = os.path.join(papers, d)
        blob = os.path.join(base, "thesis.pdf" if tex is None else "src.bin")
        got = sha256(blob)
        want = sums.get(sid)
        status = "ok" if got == want else "SUM MISMATCH"
        bad += got != want
        print(f"{key:10s} {sid:16s} sha256 {got[:16]}... {status}")
        if tex is None:
            raw = subprocess.run(["pdftotext", "-layout", blob, "-"], capture_output=True, check=True).stdout
            pages[key] = raw.decode("utf-8", "replace").split("\f")
        else:
            with open(os.path.join(base, tex), encoding="utf-8", errors="replace") as fh:
                text[key] = fh.read()
    if mutate == "altertext" and "GGS09a" in text:
        text["GGS09a"] = text["GGS09a"].replace("precisely", "roughly", 1)

    print()
    print("id   source     location          quote (leading 60 characters of the source form)")
    for qid, key, src, shown in quotes:
        if key in text:
            ln = find_tex(text[key], src)
            loc = "line %d" % ln if ln else None
        elif key in pages:
            hits = find_pdf(pages[key], src)
            loc = ("pdf page %s (printed %s)" % (hits[0], printed_page(pages[key][hits[0] - 1]))
                   + (" +%d more" % (len(hits) - 1) if len(hits) > 1 else "")) if hits else None
        else:
            loc = None
        if loc is None:
            bad += 1
        print(f"{qid} {key:10s} {loc or 'NOT FOUND':28s} {src[:60]}")

    if greps_out:
        with open(greps_out, "w", encoding="utf-8") as fh:
            for key in text:
                for n, ln in enumerate(text[key].splitlines(), 1):
                    if GREP.search(ln) and not ln.lstrip().startswith("%"):
                        fh.write(f"{key}\t{n}\t{ln.strip()[:200]}\n")

    if os.path.exists(record):
        with open(record, encoding="utf-8") as fh:
            rec = fh.read()
        if mutate == "dropcite":
            rec = rec.replace("[Q05]", "")
        if mutate == "alterrecord":
            rec = rec.replace("exactly one bound state", "exactly two bound states", 1)
        rec = "\n".join(re.sub(r"^\s*>\s?", "", ln) for ln in rec.splitlines())
        recflat = re.sub(r"\s+", " ", rec)
        ids = {q[0] for q in quotes}
        cited = set(re.findall(r"\[(Q\d\d)\]", rec))
        for qid, key, src, shown in quotes:
            miss = []
            if qid not in cited:
                miss.append("not cited")
            if re.sub(r"\s+", " ", shown) not in recflat:
                miss.append("shown form absent")
            if miss:
                bad += 1
                print(f"RECORD {qid}: {', '.join(miss)}")
        for qid in sorted(cited - ids):
            bad += 1
            print(f"RECORD cites {qid}, which is not in the quote list")
        print(f"record {record}: {len(cited & ids)} of {len(ids)} quote ids cited")
    else:
        print(f"record {record} not written yet; record checks skipped")

    print("\nFAILED: %d check(s)" % bad if bad else "\nall checks pass")
    if mutate:
        return 1 if bad else 2
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
