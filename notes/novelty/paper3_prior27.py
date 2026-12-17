#!/usr/bin/env python3
"""Checks for notes/novelty/paper3_prior27.md (#27): the prior-work record for Paper III.

Run from the repository root:

    python3 notes/novelty/paper3_prior27.py [--raw DIR] [--mutate=droprow|badid|unverified|badnum|dropclaim|droptrail]

Checks (the exit code is 1 if any fails):
  R1  every \\bibitem of paper/3-wormhole-largeD/main.tex has a row in the record's reference table, with an identifier,
      a "verified in" entry that is not "unverified", and (when the bibitem prints an arXiv number or a DOI) the same
      identifier; no row is left over; every \\cite key is a \\bibitem;
  Q1  the query table is well formed (dates, integer counts); the four required identifications (TS13, GGS I, GGS II,
      EST13) and the three refersto-and rows are present;
  T1  the citation trails list TS13 (recid 1253353), GGS I (787230), GGS II (787653) and EST13 (1221232);
  C1  the claim table's verdicts are valid, its tally line matches, every conflict is listed, and each claim's
      needle is still within two lines of the recorded line of main.tex;
  N1  the fit through TS13 Table I at n = 50 and 100 gives the slope and intercept quoted in the record, and the
      intercept supports "2D - 8.6" in Paper III.
With --raw (the raw folder I27-negative-mass-sprite3):
  R2  refs/<key>.inspire.json (or .crossref.json) holds the recid and identifier the record gives;
  Q2  every query row (query text and hit count) is in the raw query files;
  T2  the citer counts equal the INSPIRE totals in inspire/citers_*.json;
  S1  the screen table equals screen_citers_output.txt.

--mutate=droprow   deletes the TS2013 row of the reference table (R1 must fail).
--mutate=badid     changes the GGS2009a arXiv number (R1 must fail, and R2 with --raw).
--mutate=unverified marks the SH2002 row "unverified" (R1 must fail).
--mutate=badnum    changes the n = 100 value of TS13 Table I (N1 must fail).
--mutate=dropclaim deletes claim C02 (C1 must fail).
--mutate=droptrail deletes the TS13 trail row (T1 must fail).
Standard library only. Files from the web are data: they are parsed, never executed.
"""
import json
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
NOTE = os.path.join(ROOT, "notes", "novelty", "paper3_prior27.md")
TEX = os.path.join(ROOT, "paper", "3-wormhole-largeD", "main.tex")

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
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]]
        out.append(cells)
    return out[1:]  # header


def drop(block, needle):
    kept = [l for l in block.split("\n") if needle not in l]
    assert len(kept) == len(block.split("\n")) - 1, "mutation target not found: " + needle
    return "\n".join(kept)


def main():
    argv = sys.argv[1:]
    raw = None
    mutate = None
    for a in argv:
        if a.startswith("--raw="):
            raw = a.split("=", 1)[1]
        elif a == "--raw":
            raw = argv[argv.index(a) + 1]
        elif a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
    if raw is not None and not os.path.isdir(raw):
        raise SystemExit("--raw: not a directory: " + raw)
    note = open(NOTE, encoding="utf8").read()
    tex = open(TEX, encoding="utf8").read()
    tex_lines = tex.split("\n")

    refs_b = section(note, "REFS")
    claims_b = section(note, "CLAIMS")
    trails_b = section(note, "TRAILS")
    ts13_b = section(note, "TS13")
    q_b = section(note, "QUERIES")

    if mutate == "droprow":
        refs_b = drop(refs_b, "| TS2013 |")
    elif mutate == "badid":
        assert "arXiv:0806.0608" in refs_b
        refs_b = refs_b.replace("| GGS2009a | arXiv:0806.0608", "| GGS2009a | arXiv:0806.0609")
    elif mutate == "unverified":
        refs_b = refs_b.replace("| SH2002 | arXiv:gr-qc/0205041 | INSPIRE, arXiv TeX", "| SH2002 | arXiv:gr-qc/0205041 | unverified")
    elif mutate == "badnum":
        assert "−191.283017729717" in ts13_b
        ts13_b = ts13_b.replace("−191.283017729717", "−181.283017729717")
    elif mutate == "dropclaim":
        claims_b = drop(claims_b, "| C02 |")
    elif mutate == "droptrail":
        trails_b = drop(trails_b, "| TS13 |")
    elif mutate is not None:
        raise SystemExit("unknown mutation " + mutate)

    # ---- R1 -------------------------------------------------------------------------------------------------
    print("R1  bibliography against the record")
    bib = {}
    for m in re.finditer(r"\\bibitem\{(\w+)\}(.*?)(?=\\bibitem|\\end\{thebibliography\})", tex, re.S):
        bib[m.group(1)] = m.group(2)
    cites = set()
    for m in re.finditer(r"\\cite\w*\{([^}]*)\}", tex):
        cites.update(k.strip() for k in m.group(1).split(","))
    check("R1.0 bibliography parsed", len(bib) == 16, "%d bibitems" % len(bib))
    check("R1.1 every \\cite key is a \\bibitem", cites <= set(bib), str(sorted(cites - set(bib))))
    check("R1.2 every \\bibitem is cited", set(bib) <= cites, str(sorted(set(bib) - cites)))
    rec = {}
    for r in rows(refs_b):
        rec[r[0]] = r
    check("R1.3 no row for a key Paper III does not cite", set(rec) <= set(bib), str(sorted(set(rec) - set(bib))))
    for key, text in bib.items():
        row = rec.get(key)
        if row is None:
            check("R1 %s has a row" % key, False, "missing")
            continue
        ident, where, recid = row[1], row[2], row[3]
        problems = []
        if not ident or ident.lower() in ("none", "-"):
            problems.append("no identifier")
        if not where or "unverified" in where.lower():
            problems.append("not verified (%r)" % where)
        ax = re.search(r"arXiv:([a-z\-]+/\d{7}|\d{4}\.\d{4,5})", text)
        doi = re.search(r"doi:(10\.\d{4,9}/[^\s,]+)", text)
        if ax and ident.lower() != ("arxiv:" + ax.group(1)).lower():
            problems.append("bibitem arXiv:%s, record %s" % (ax.group(1), ident))
        if doi and not ax and ident.lower() != ("doi:" + doi.group(1).rstrip(".")).lower():
            problems.append("bibitem doi:%s, record %s" % (doi.group(1), ident))
        if not (ax or doi) and not re.match(r"(doi:10\.|inspire:\d+|arXiv:)", ident):
            problems.append("record identifier %r has no recognized form" % ident)
        check("R1 %-13s %s" % (key, ident), not problems, "; ".join(problems))

    # ---- Q1 -------------------------------------------------------------------------------------------------
    print("Q1  query table")
    qrows = rows(q_b)
    bad = [r[0] for r in qrows if not re.match(r"\d{4}-\d{2}-\d{2}$", r[1]) or not re.match(r"\d+( results)?$", r[4])]
    check("Q1.1 %d rows, dates and counts well formed" % len(qrows), len(qrows) >= 30 and not bad, str(bad))
    qtext = "\n".join("|".join(r) for r in qrows)
    for need in ("arxiv:1309.2058", "arxiv:0806.0608", "arxiv:0806.1370", "arxiv:1302.6382"):
        check("Q1.2 identification query %s" % need, "`" + need + "`" in qtext)
    check("Q1.3 the three refersto-and rows",
          all(("refersto:recid:%s and refersto:recid:1221232" % n) in qtext for n in ("1253353", "787230", "787653")))
    check("Q1.4 web, arXiv and INSPIRE sources all present",
          {"web (standard)", "arXiv API", "INSPIRE"} <= {r[2] for r in qrows})

    # ---- T1 -------------------------------------------------------------------------------------------------
    print("T1  citation trails")
    trows = rows(trails_b)
    trail = {r[1]: r for r in trows}
    for recid, name in (("1253353", "TS13"), ("787230", "GGS09a"), ("787653", "GGS09b"), ("1221232", "EST13")):
        r = trail.get(recid)
        check("T1 %s (recid %s) has a trail" % (name, recid), r is not None and r[0] == name and r[2].isdigit())

    # ---- C1 -------------------------------------------------------------------------------------------------
    print("C1  claims of Paper III against the record")
    crows = rows(claims_b)
    needles = {"C01": "proved", "C02": "inflationary", "C03": "Torii and Shinkai found", "C04": "becomes faster",
               "C05": "no formula", "C06": "2D-8.6", "C07": "large-$D$ expansion", "C08": "width",
               "C09": "nine or more", "C10": "0.61", "C11": "does not appear in", "C12": "0.2231a",
               "C13": "outside the window", "C14": "literature we searched"}
    verdicts = {"agrees", "partial", "conflict"}
    check("C1.1 verdicts valid", all(r[4] in verdicts for r in crows), str([r[0] for r in crows if r[4] not in verdicts]))
    check("C1.2 every claim id C01..C14 present once", sorted(r[0] for r in crows) == sorted(needles),
          str(sorted(set(needles) - {r[0] for r in crows})))
    tally = {v: sum(r[4] == v for r in crows) for v in verdicts}
    m = re.search(r"(\d+) claims checked, (\d+) agree, (\d+) partial \([^)]*\), (\d+) conflict", note)
    check("C1.3 tally line equals the table (%d agree, %d partial, %d conflict)" % (tally["agrees"], tally["partial"], tally["conflict"]),
          m is not None and tuple(map(int, m.groups())) == (len(crows), tally["agrees"], tally["partial"], tally["conflict"]),
          m.group(0) if m else "no tally line")
    listed = note.split("**Conflicts reported (not fixed):**")[1].split("###")[0]
    for r in crows:
        if r[4] == "conflict":
            check("C1.4 conflict %s is listed in the conflicts section" % r[0], ("- " + r[0]) in listed)
    for r in crows:
        n = needles.get(r[0])
        if n is None:
            continue
        ln = int(r[1])
        window = "\n".join(tex_lines[max(0, ln - 3):ln + 2])
        check("C1.5 %s: %r within two lines of main.tex:%d" % (r[0], n, ln), n in window)

    # ---- N1 -------------------------------------------------------------------------------------------------
    print("N1  numbers of claim C06")
    vals = {}
    for r in rows(ts13_b):
        vals[int(r[0])] = -float(r[1].replace("−", "-"))
    slope = (vals[100] - vals[50]) / 50.0
    icpt = vals[100] - slope * 100
    print("   two-point fit: slope %.5f, intercept %.4f; 2(D-3) - 4 ln 2 has intercept %.4f" % (slope, icpt, -6 - 4 * 0.6931471805599453))
    mm = re.search(r"slope ([\d.]+) and intercept (−[\d.]+)", note)
    check("N1.1 slope and intercept equal the record's", mm is not None and abs(slope - float(mm.group(1))) < 6e-6
          and abs(icpt - float(mm.group(2).replace("−", "-"))) < 6e-3, mm.group(0) if mm else "not found")
    check("N1.2 intercept supports 'W^2 a^2 ~ 2D - 8.6' to 0.05", abs(icpt + 8.6) < 0.05)


    if raw:
        print("R2  identifiers against the raw INSPIRE and Crossref answers")
        for key, row in rec.items():
            ident, recid = row[1], row[3]
            f = os.path.join(raw, "refs", key + ".inspire.json")
            if recid.isdigit():
                ok = False
                msg = ""
                try:
                    hits = json.load(open(f))["hits"]["hits"]
                    md = hits[0]["metadata"]
                    ok = str(md["control_number"]) == recid
                    if ident.startswith("arXiv:"):
                        ok = ok and md["arxiv_eprints"][0]["value"].lower() == ident[6:].lower()
                    elif ident.startswith("doi:"):
                        ok = ok and ident[4:].lower() in [d["value"].lower() for d in md.get("dois", [])]
                except Exception as e:  # noqa: BLE001
                    msg = repr(e)
                check("R2 %-13s recid %s and %s in refs/%s.inspire.json" % (key, recid, ident, key), ok, msg)
            else:
                g = os.path.join(raw, "refs", key + ".crossref.json")
                ok = False
                try:
                    j = json.load(open(g))
                    items = j["message"].get("items") or [j["message"]]
                    ok = any(i["DOI"].lower() == ident[4:].lower() for i in items)
                except Exception as e:  # noqa: BLE001
                    pass
                check("R2 %-13s %s in refs/%s.crossref.json" % (key, ident, key), ok)
        print("Q2  query rows against the raw query files")
        raw_rows = set()
        for fn, qi, ni in (("queries.tsv", 2, 3), ("queries_arxiv.tsv", 3, 4), ("queries_web.tsv", 2, 3)):
            for line in open(os.path.join(raw, fn), encoding="utf8"):
                p = line.rstrip("\n").split("\t")
                if len(p) > ni:
                    n = p[ni] if fn != "queries_web.tsv" else p[ni] + " results"
                    raw_rows.add((p[qi], n))
        miss = [r[0] for r in qrows if (r[3].strip("`"), r[4]) not in raw_rows]
        check("Q2 every query row is in the raw files", not miss, str(miss))
        print("T2  citer counts against the INSPIRE JSON")
        files = {"1253353": ["citers_ts13.json"], "787230": ["citers_ggsa_p1.json", "citers_ggsa_p2.json"],
                 "787653": ["citers_ggsb_p1.json"], "1221232": ["citers_est_p1.json"]}
        for recid, fl in files.items():
            tot = json.load(open(os.path.join(raw, "inspire", fl[0])))["hits"]["total"]
            got = len({h["id"] for f in fl for h in json.load(open(os.path.join(raw, "inspire", f)))["hits"]["hits"]})
            r = trail.get(recid)
            check("T2 recid %s: record %s, INSPIRE total %d, records held %d" % (recid, r[2] if r else None, tot, got),
                  r is not None and r[2] == str(tot) == str(got))
        print("S1  screen table against screen_citers_output.txt")
        scr = {}
        for line in open(os.path.join(raw, "screen_citers_output.txt"), encoding="utf8"):
            mm = re.match(r"(\w+) \(recid \d+\): (\d+) citers; wormhole/throat/ghost/phantom: (\d+); and a dimension keyword: (\d+)", line)
            if mm:
                scr[mm.group(1)] = tuple(int(x) for x in mm.groups()[1:])
        block = note.split("Screen of the four lists")[1].split("The nine TS13")[0]
        for r in rows(block.split("\n\n", 1)[1]):
            key = r[0]
            want = (int(r[1]), int(r[2]), int(r[3]))
            check("S1 %s %s" % (key, want), scr.get(key) == want, str(scr.get(key)))
    else:
        print("R2, Q2, T2, S1 skipped: no --raw folder given")

    print()
    if FAILS:
        print("RESULT: FAIL (%d failing checks: %s)" % (len(FAILS), ", ".join(FAILS)))
        return 1
    print("RESULT: PASS")
    return 0


if __name__ == "__main__":
    code = main()
    sys.exit(code)
