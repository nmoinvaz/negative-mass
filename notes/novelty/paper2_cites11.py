#!/usr/bin/env python3
"""Checks for notes/novelty/paper2_cites11.md (#11): the five references added to Paper II.

Run from the repository root:

    python3 notes/novelty/paper2_cites11.py [--raw DIR] [--mutate=dropbib|dropcite|unverified|badvol|badraw|badneedle|badhash]

Checks (the exit code is 1 if any fails):
  R1  every \\cite key of paper/2-boson-star/main.tex has a \\bibitem, and every \\bibitem is cited;
  R2  each of the five new entries has a row in the record's REFS block with an arXiv identifier, a DOI, volume, article
      number, year and a "verified in" entry naming arXiv, INSPIRE and Crossref (not "unverified"), and the \\bibitem
      prints that arXiv number, volume, article number and year;
With --raw (the raw folder I11-rpi5):
  R3  the arXiv, INSPIRE and Crossref responses in the folder agree with the row and the \\bibitem: arXiv title, INSPIRE
      title, volume, article number and year, Crossref title, authors in order, volume or issue, article number or first
      page, year, and the DOI; the arXiv response is dated the row's date;
  S1  each needle of the CLAIMS block occurs within two lines of its recorded line in the stated e-print TeX file;
  S2  the sha256 of each TeX file equals the HASHES block.

--mutate=dropbib   deletes the Dzh2014 \\bibitem in memory (R1 must fail).
--mutate=dropcite  deletes the Dzh2016 citation in memory (R1 must fail).
--mutate=unverified marks the Bernal2026 row unverified (R2 must fail).
--mutate=badvol    changes the volume of the Bernal2026 \\bibitem (R2 must fail, and R3 with --raw).
--mutate=badraw    changes the Bernal2026 article number in the \\bibitem and the row together (R2 passes, R3 must fail).
--mutate=badneedle changes the S14 needle (S1 must fail; needs --raw).
--mutate=badhash   changes the Dzh2008 TeX hash (S2 must fail; needs --raw).
Exit codes: 0 all checks pass, 1 a check fails, 2 a mutation fired no check.
Standard library only. Files from the web are data: they are parsed, never executed.
"""
import hashlib
import json
import os
import re
import sys
import unicodedata

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
NOTE = os.path.join(ROOT, "notes", "novelty", "paper2_cites11.md")
TEX = os.path.join(ROOT, "paper", "2-boson-star", "main.tex")
NEW = ["Dzh2008", "Dzh2014", "Dzh2016", "Bernal2026", "LP2023"]
MUTATIONS = ("dropbib", "dropcite", "unverified", "badvol", "badraw", "badneedle", "badhash")

FAILS = []


def check(name, ok, msg=""):
    print(("   ok   " if ok else "  FAIL  ") + name + (": " + msg if msg else ""))
    if not ok:
        FAILS.append(name)


def section(text, tag):
    m = re.search(r"<!-- %s -->\n(.*?)<!-- /%s -->" % (tag, tag), text, re.S)
    if not m:
        raise SystemExit("record has no <!-- %s --> block" % tag)
    return m.group(1)


def rows(block):
    out = []
    for line in block.strip().split("\n"):
        if not line.startswith("|") or set(line.replace("|", "").strip()) <= set("-: "):
            continue
        out.append([c.strip().replace("\\|", "|") for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]])
    return out[1:]  # header


def norm(s):
    """Lowercase letters and digits only, accents and TeX accent commands removed."""
    s = re.sub(r"\\['`^\"~=.]\s*\{?(\w)\}?", r"\1", s)
    s = unicodedata.normalize("NFKD", s)
    return re.sub(r"[^a-z0-9]", "", "".join(c for c in s if not unicodedata.combining(c)).lower())


def bib_parts(text):
    """Authors (surnames), title, and the tail of a \\bibitem body."""
    body = " ".join(text.split())
    m = re.match(r"(.*?)``(.*?),''(.*)$", body)
    if not m:
        return None
    authors = [a.strip() for a in re.split(r",| and ", m.group(1)) if a.strip()]
    return [a.split()[-1] for a in authors], m.group(2), m.group(3)


def load_json(path):
    with open(path, encoding="utf8") as f:
        return json.load(f)


def main():
    raw = None
    mutate = None
    argv = sys.argv[1:]
    for i, a in enumerate(argv):
        if a.startswith("--raw="):
            raw = a.split("=", 1)[1]
        elif a == "--raw" and i + 1 < len(argv):
            raw = argv[i + 1]
        elif a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
        elif i > 0 and argv[i - 1] == "--raw":
            pass
        else:
            raise SystemExit("unknown argument " + a)
    if mutate is not None and mutate not in MUTATIONS:
        raise SystemExit("unknown mutation " + mutate)
    if raw is not None and not os.path.isdir(raw):
        raise SystemExit("--raw: not a directory: " + raw)
    if mutate in ("badneedle", "badhash") and raw is None:
        raise SystemExit("--mutate=%s needs --raw" % mutate)
    note = open(NOTE, encoding="utf8").read()
    tex = open(TEX, encoding="utf8").read()
    refs_b, claims_b, hash_b = section(note, "REFS"), section(note, "CLAIMS"), section(note, "HASHES")

    # mutations act in memory only
    if mutate == "dropbib":
        n = len(re.findall(r"\\bibitem\{Dzh2014\}", tex))
        assert n == 1, "mutation target not found"
        tex = re.sub(r"\\bibitem\{Dzh2014\}.*?(?=\\bibitem|\\end\{thebibliography\})", "", tex, flags=re.S)
    elif mutate == "dropcite":
        assert tex.count("\\cite{Dzh2016}") == 1, "mutation target not found"
        tex = tex.replace("\\cite{Dzh2016}", "\\cite{}")
    elif mutate == "unverified":
        assert "| Bernal2026 |" in refs_b
        refs_b = "\n".join(l.replace("arXiv, INSPIRE, Crossref", "unverified") if l.startswith("| Bernal2026 |") else l
                           for l in refs_b.split("\n"))
    elif mutate == "badvol":
        assert "\\textbf{113}" in tex
        tex = tex.replace("\\textbf{113}", "\\textbf{114}")
    elif mutate == "badraw":
        assert "104041" in tex and "104041" in refs_b
        tex = tex.replace("104041", "104042")
        refs_b = refs_b.replace("104041", "104042")
    elif mutate == "badneedle":
        assert "\\lambda \\chi \\bar{\\chi}" in claims_b
        claims_b = claims_b.replace("\\lambda \\chi \\bar{\\chi}", "\\lambda \\chi \\bar{\\psi}")
    elif mutate == "badhash":
        assert "c56076339e5b" in hash_b
        hash_b = hash_b.replace("c56076339e5b", "c56076339e5c")

    # ---- R1 -------------------------------------------------------------------------------------------------
    print("R1  citations against the bibliography")
    bib = {}
    for m in re.finditer(r"\\bibitem\{(\w+)\}(.*?)(?=\\bibitem|\\end\{thebibliography\})", tex, re.S):
        bib[m.group(1)] = m.group(2)
    cites = set()
    for m in re.finditer(r"\\cite\w*\{([^}]*)\}", tex):
        cites.update(k.strip() for k in m.group(1).split(","))
    cites.discard("")
    check("R1.0 bibliography parsed", len(bib) >= 28, "%d bibitems" % len(bib))
    check("R1.1 every \\cite key is a \\bibitem", cites <= set(bib), str(sorted(cites - set(bib))))
    check("R1.2 every \\bibitem is cited", set(bib) <= cites, str(sorted(set(bib) - cites)))
    check("R1.3 the five new keys are cited", set(NEW) <= cites, str(sorted(set(NEW) - cites)))

    # ---- R2 -------------------------------------------------------------------------------------------------
    print("R2  new entries against the record")
    rec = {r[0]: r for r in rows(refs_b)}
    check("R2.0 the REFS block holds exactly the five new keys", sorted(rec) == sorted(NEW), str(sorted(rec)))
    for key in NEW:
        row = rec.get(key)
        text = bib.get(key)
        if row is None or text is None:
            check("R2 %s" % key, False, "row %s, bibitem %s" % (row is not None, text is not None))
            continue
        ident, vol, art, year, doi, recid, where, date = row[1:9]
        problems = []
        if not re.match(r"arXiv:(\d{4}\.\d{4,5})$", ident):
            problems.append("identifier %r" % ident)
        if not re.match(r"10\.\d{4,9}/\S+$", doi):
            problems.append("DOI %r" % doi)
        if not recid.isdigit():
            problems.append("INSPIRE recid %r" % recid)
        if not re.match(r"\d{4}-\d{2}-\d{2}$", date):
            problems.append("date %r" % date)
        low = where.lower()
        if "unverified" in low or not all(s in low for s in ("arxiv", "inspire", "crossref")):
            problems.append("verified in %r" % where)
        m = re.search(r"arXiv:(\d{4}\.\d{4,5})", text)
        if not m or "arXiv:" + m.group(1) != ident:
            problems.append("bibitem arXiv %s, record %s" % (m.group(1) if m else None, ident))
        if "\\textbf{%s}, %s (%s)" % (vol, art, year) not in text:
            problems.append("bibitem does not print \\textbf{%s}, %s (%s)" % (vol, art, year))
        check("R2 %-10s %s  %s %s (%s)" % (key, ident, vol, art, year), not problems, "; ".join(problems))

    if raw is None:
        print("R3, S1, S2  NOT RUN: no --raw folder given")
    else:
        # ---- R3 ---------------------------------------------------------------------------------------------
        print("R3  raw API responses against the record and the bibitems")
        for key in NEW:
            row = rec.get(key)
            text = bib.get(key)
            if row is None or text is None:
                check("R3 %s" % key, False, "no row or bibitem")
                continue
            ident, vol, art, year, doi, recid, where, date = row[1:9]
            aid = ident.split(":", 1)[1]
            problems = []
            parts = bib_parts(text)
            if parts is None:
                check("R3 %s" % key, False, "bibitem has no quoted title")
                continue
            surnames, title, _ = parts
            # arXiv
            ax = open(os.path.join(raw, "arxiv_" + aid, "resp.xml"), encoding="utf8").read()
            entry = ax.split("<entry>", 1)[1]
            at = re.search(r"<title>(.*?)</title>", entry, re.S).group(1)
            if norm(at) != norm(title):
                problems.append("arXiv title %r" % at)
            if "/abs/" + aid not in entry:
                problems.append("arXiv id")
            upd = re.search(r"<updated>(\d{4}-\d{2}-\d{2})", ax).group(1)
            if upd != date:
                problems.append("arXiv response dated %s, row %s" % (upd, date))
            # INSPIRE
            ij = load_json(os.path.join(raw, "inspire_" + aid, "resp.json"))["metadata"]
            if norm(ij["titles"][0]["title"]) != norm(title):
                problems.append("INSPIRE title")
            if str(ij["control_number"]) != recid:
                problems.append("INSPIRE recid %s" % ij["control_number"])
            if doi not in [d["value"] for d in ij.get("dois", [])]:
                problems.append("INSPIRE DOIs %s" % [d["value"] for d in ij.get("dois", [])])
            if [a["full_name"].split(",")[0] for a in ij["authors"]] and \
                    [norm(a["full_name"].split(",")[0]) for a in ij["authors"]] != [norm(s) for s in surnames]:
                problems.append("INSPIRE authors")
            pubs = [(str(p.get("journal_volume", "")), str(p.get("artid") or p.get("page_start") or ""),
                     str(p.get("year", ""))) for p in ij.get("publication_info", [])]
            if (vol, art, year) not in pubs:
                problems.append("INSPIRE publication_info %s" % pubs)
            # Crossref
            cr = load_json(os.path.join(raw, "crossref_" + doi.replace("/", "_"), "resp.json"))["message"]
            if cr["DOI"].lower() != doi.lower():
                problems.append("Crossref DOI %s" % cr["DOI"])
            if norm(cr["title"][0]) != norm(title):
                problems.append("Crossref title")
            if [norm(a["family"]) for a in cr["author"]] != [norm(s) for s in surnames]:
                problems.append("Crossref authors %s" % [a["family"] for a in cr["author"]])
            first_page = (cr.get("article-number") or cr.get("page") or "").split("-")[0]
            if vol not in (cr.get("volume"), cr.get("issue")):
                problems.append("Crossref volume %s issue %s" % (cr.get("volume"), cr.get("issue")))
            if first_page != art:
                problems.append("Crossref article %s" % first_page)
            if str(cr["issued"]["date-parts"][0][0]) != year:
                problems.append("Crossref year %s" % cr["issued"]["date-parts"][0][0])
            check("R3 %-10s arXiv, INSPIRE, Crossref" % key, not problems, "; ".join(problems))

        # ---- S1 ---------------------------------------------------------------------------------------------
        print("S1  quoted needles in the e-print TeX")
        for r in rows(claims_b):
            cid, key, fname, line, needle = r[0], r[1], r[2], int(r[3]), r[4].strip("`")
            aid = rec[key][1].split(":", 1)[1]
            path = os.path.join(raw, "eprint_" + aid, fname)
            lines = open(path, encoding="utf8", errors="replace").read().split("\n")
            hits = [i + 1 for i, l in enumerate(lines) if needle in l]
            near = [h for h in hits if abs(h - line) <= 2]
            check("S1 %s %-10s line %-4d" % (cid, key, line), bool(near),
                  "needle at lines %s" % hits if not near else "")

        # ---- S2 ---------------------------------------------------------------------------------------------
        print("S2  TeX sources against the recorded hashes")
        for r in rows(hash_b):
            h = hashlib.sha256(open(os.path.join(raw, r[0]), "rb").read()).hexdigest()
            check("S2 %s" % r[0], h == r[1], "" if h == r[1] else "sha256 %s" % h)

    print()
    if FAILS:
        print("FAILED: %d check(s): %s" % (len(FAILS), ", ".join(FAILS)))
        sys.exit(1)
    if mutate:
        print("MUTATION %s DID NOT FIRE" % mutate)
        sys.exit(2)
    print("all checks passed")


if __name__ == "__main__":
    main()
