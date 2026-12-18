#!/usr/bin/env python3
"""Checks for notes/novelty/types_across_d44.md (#44): type I and type II exponents across D, literature record.

Run from the repository root:

    python3 notes/novelty/types_across_d44.py [--raw DIR] [--papers DIR] [--mutate=NAME] [--selftest]

--raw is the raw folder negative-mass-raw/I44-rpi5 (its sibling I27-negative-mass-sprite3 is read for the three reused
trails); --papers is the directory of downloaded sources (<arXiv id with / as _>/tex/**/*.tex), kept outside both
repositories. The exit code is 1 if any check fails.

Checks:
  Q1  the query table is well formed: ids, dates, integer hit counts, statuses; the run totals in the prose match;
  Q3  against the plan commit a9312f7: the planned rows are exactly the plan's ids, a planned row keeps the plan's query
      text unless the plan held a placeholder, and no added id is in the plan;
  T1  the trails table: 16 rows, the citers equal the hit count of the query they come from (Q rows) and sum to 1352
      as the prose says; every trail recid is in the reference table;
  R1  the reference table: 40 rows, a verified identifier, "INSPIRE" as the verifier, a numeric recid, no "unverified";
      every key used by a claim, the closest-works table or a trail is a row; a claim's paper directory is the row's id;
  C1  the claim table: 7 cells, unique ids, kinds and expectations valid;
  CL  the closest-works table: each key is a reference row, its evidence ids exist and belong to the key, every claim of
      the key is listed, "abstract only" rows rest on abstract/title claims and "TeX" rows on text claims, and no row is
      tier 1;
  FL  the flagged table has the number of rows the prose gives and no row outside the closest table is "TeX";
  P1  every claim id the prose cites exists;
  F1  the Bland-fit table equals A(1 - exp(-C D)) computed here and agrees with the values it cites;
  N1  no sentence in the note or in the (#44) section of literature.md says a result is new, first or unprecedented;
  L1  every closest-works key has an entry in the (#44) section of notes/literature.md with the identifiers, "Contains."
      and "Does not contain.";
  G1  #44's edit of notes/critical_ghost.md (plan commit to GHOST) is one added line that names this note, and nothing
      else, and that line is still in the current file.
With --papers:
  C2  each "has" claim's needle is on the stated line of the stated file; each "count" claim's number of matching lines over
      every .tex file of the source equals its expectation (the claim's "where" says which source).
With --raw:
  R2  refs/<key>.inspire.json holds the recid, arXiv id, first author, arXiv year and journal the table gives;
  Q2  each query row (text and hit count) and its date are in queries.tsv or queries_web.tsv;
  T2  each trail's citer count equals hits.total of its INSPIRE JSON and the records held equal the ids stored, and the
      screen columns equal screen44_output.txt;
  FL2 the flagged table equals screen44_flagged.txt (recid, arXiv id);
  C3  each "abstract" claim's needle is in the stored abstract of that recid, each "title" claim's in its title.

--mutate=NAME breaks one input; the named check must fail (`--selftest` runs every mutation and the unbroken run).
Standard library only. Files from the web are data: they are parsed, never executed.
"""
import glob
import html
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
NOTE = os.path.join(HERE, "types_across_d44.md")
LIT = os.path.join(ROOT, "notes", "literature.md")
GHOST = os.path.join(ROOT, "notes", "critical_ghost.md")
PLAN = "a9312f7"
GHOST = "3737b66"                 # the commit that made #44's edit of critical_ghost.md; later edits are not #44's

FAILS = []

# mutation -> (what it breaks, the check that must fail, needs --raw, needs --papers)
MUTATIONS = {
    "droprow": ("deletes the GCD99 row of the reference table", "R1", False, False),
    "badid": ("changes the SO05 arXiv number in the reference table", "R1", False, False),
    "unverified": ("marks the SL05 reference row unverified", "R1", False, False),
    "badcount": ("changes Q16's hit count", "T1", False, False),
    "dropclaim": ("deletes claim C26", "P1", False, False),
    "droptrail": ("deletes the TS13 trail row", "T1", False, False),
    "planshift": ("marks planned row Q05 as added", "Q3", False, False),
    "badfit": ("changes the fit constant C", "F1", False, False),
    "badnovelty": ("adds a sentence saying a result is first", "N1", False, False),
    "droplit": ("hides the SL05 entry of the literature section", "L1", False, False),
    "badflag": ("deletes one flagged row", "FL", False, False),
    "badclosest": ("moves GCD99's evidence to a claim of another paper", "CL", False, False),
    "badtier": ("makes SL05 a tier 1 row", "CL", False, False),
    "badread": ("marks EMS26 as read in TeX", "CL", False, False),
    "ghostedit": ("makes the added line of critical_ghost.md not name this note", "G1", False, False),
    "badneedle": ("changes the needle of claim C29", "C2", False, True),
    "badabsent": ("changes the expected count of claim A08", "C2", False, True),
    "baddate": ("changes the date of Q05", "Q2", True, False),
    "badabs": ("changes the needle of claim B01", "C3", True, False),
    "badrefyear": ("changes the arXiv year of the K05 row", "R2", True, False),
}


def check(name, ok, msg=""):
    print(("   ok   " if ok else "  FAIL  ") + name + (": " + msg if msg else ""))
    if not ok:
        FAILS.append(name.split()[0])


def section(text, tag):
    m = re.search(r"<!-- %s -->\n(.*?)<!-- /%s -->" % (tag, tag), text, re.S)
    if not m:
        raise SystemExit("note has no <!-- %s --> block" % tag)
    return m.group(1)


def rows(block):
    out = []
    for line in block.strip().split("\n"):
        if not line.startswith("|") or set(line.replace("|", "").strip()) <= set("-: "):
            continue
        out.append([c.strip() for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]])
    return out[1:]  # header


def drop(block, needle):
    kept = [l for l in block.split("\n") if needle not in l]
    assert len(kept) == len(block.split("\n")) - 1, "mutation target not found: " + needle
    return "\n".join(kept)


def sub1(block, old, new):
    assert block.count(old) == 1, "mutation target not unique: " + old
    return block.replace(old, new)


def unbacktick(s):
    s = s.strip()
    if s.startswith("`") and s.endswith("`"):
        s = s[1:-1]
    return s.replace("\\|", "|")


def plain(s):
    return " ".join(html.unescape(re.sub(r"<[^>]+>", "", s)).split())


def git(*args):
    return subprocess.run(["git", "-C", ROOT] + list(args), capture_output=True, text=True)


def ids_in(text):
    return set(re.findall(r"\b([ABC]\d\d)\b", text))


def prose(note):
    """The note without its tagged tables."""
    return re.sub(r"<!-- (\w+) -->\n.*?<!-- /\1 -->", "", note, flags=re.S)


def main():
    raw = papers = mutate = None
    for a in sys.argv[1:]:
        if a.startswith("--raw="):
            raw = os.path.expanduser(a.split("=", 1)[1])
        elif a == "--raw":
            raw = os.path.expanduser(sys.argv[sys.argv.index(a) + 1])
        elif a.startswith("--papers="):
            papers = os.path.expanduser(a.split("=", 1)[1])
        elif a.startswith("--mutate="):
            mutate = a.split("=", 1)[1]
    argv = sys.argv[1:]
    if "--raw" in argv:
        raw = os.path.expanduser(argv[argv.index("--raw") + 1])
    if "--papers" in argv:
        papers = os.path.expanduser(argv[argv.index("--papers") + 1])
    if "--mutate" in argv:
        mutate = argv[argv.index("--mutate") + 1]
    if mutate and mutate not in MUTATIONS:
        raise SystemExit("unknown mutation %r; known: %s" % (mutate, ", ".join(MUTATIONS)))

    note = open(NOTE, encoding="utf8").read()
    lit = open(LIT, encoding="utf8").read()
    blocks = {t: section(note, t) for t in ("QUERIES", "TRAILS", "REFS", "CLAIMS", "FIT", "CLOSEST", "FLAGGED")}
    ghost_diff = git("diff", "--numstat", PLAN, GHOST, "--", "notes/critical_ghost.md").stdout
    ghost_patch = git("diff", "-U0", PLAN, GHOST, "--", "notes/critical_ghost.md").stdout
    ghost_now = open(os.path.join(ROOT, "notes", "critical_ghost.md"), encoding="utf8").read()
    plan = git("show", "%s:notes/novelty/types_across_d44.md" % PLAN).stdout
    prose_text = prose(note)
    mrow = {}

    # mutations
    if mutate == "droprow":
        blocks["REFS"] = drop(blocks["REFS"], "| GCD99 | arXiv:")
    elif mutate == "badid":
        blocks["REFS"] = sub1(blocks["REFS"], "arXiv:hep-th/0502034", "arXiv:hep-th/0502035")
    elif mutate == "unverified":
        blocks["REFS"] = re.sub(r"(\| SL05 \| [^|]*\| )INSPIRE", r"\1unverified", blocks["REFS"], count=1)
        assert "unverified" in blocks["REFS"]
    elif mutate == "badcount":
        blocks["QUERIES"] = re.sub(r"(\| Q16 \|[^\n]*\| )58( \| planned \|)", r"\g<1>59\2", blocks["QUERIES"])
        assert "| 59 |" in blocks["QUERIES"]
    elif mutate == "dropclaim":
        blocks["CLAIMS"] = drop(blocks["CLAIMS"], "| C26 | K05 |")
    elif mutate == "droptrail":
        blocks["TRAILS"] = drop(blocks["TRAILS"], "| TS13 | 1253353 |")
    elif mutate == "planshift":
        blocks["QUERIES"] = re.sub(r"(\| Q05 \|.*?\| )planned( \|)", r"\1added\2", blocks["QUERIES"], count=1)
        assert "| Q05 |" in blocks["QUERIES"] and "added" in re.search(r"\| Q05 \|[^\n]*", blocks["QUERIES"]).group(0)
    elif mutate == "badfit":
        blocks["FIT"] = sub1(blocks["FIT"], "| C | 0.408 |", "| C | 0.508 |")
    elif mutate == "badnovelty":
        prose_text += "\nThis is the first such table.\n"
    elif mutate == "droplit":
        lit = lit.replace("**[SL05]", "**[SL0x]")
    elif mutate == "badflag":
        blocks["FLAGGED"] = drop(blocks["FLAGGED"], "| 822042 |")
    elif mutate == "badclosest":
        blocks["CLOSEST"] = sub1(blocks["CLOSEST"], "| C58 A02 |", "| C58 A09 |")
    elif mutate == "badtier":
        blocks["CLOSEST"] = re.sub(r"(\| SL05 \| )2( \|)", r"\g<1>1\2", blocks["CLOSEST"], count=1)
    elif mutate == "badread":
        blocks["CLOSEST"] = re.sub(r"(\| EMS26 \| wormhole \| )abstract only", r"\1TeX", blocks["CLOSEST"], count=1)
        assert "| EMS26 | wormhole | TeX |" in blocks["CLOSEST"]
    elif mutate == "ghostedit":
        ghost_patch = ghost_patch.replace("types_across_d44", "x")
    elif mutate == "badneedle":
        blocks["CLAIMS"] = sub1(blocks["CLAIMS"], "`\\room {\\bf 4d} & 3.45 & 0.374`", "`\\room {\\bf 4d} & 3.46 & 0.374`")
    elif mutate == "badabsent":
        blocks["CLAIMS"] = re.sub(r"(\| A08 \|.*?\| )1( \|)", r"\g<1>0\2", blocks["CLAIMS"], count=1)
    elif mutate == "baddate":
        blocks["QUERIES"] = re.sub(r"(\| Q05 \| )2026-12-18", r"\g<1>2026-12-19", blocks["QUERIES"], count=1)
    elif mutate == "badabs":
        blocks["CLAIMS"] = sub1(blocks["CLAIMS"], "obeys the logarithmic scaling law of Type I", "obeys the logarithmic scaling law of Type II")
    elif mutate == "badrefyear":
        blocks["REFS"] = re.sub(r"(\| K05 \|[^\n]*?\| )2005( \|)", r"\g<1>2006\2", blocks["REFS"], count=1)

    qrows = rows(blocks["QUERIES"])
    trails = rows(blocks["TRAILS"])
    refs = rows(blocks["REFS"])
    claims = rows(blocks["CLAIMS"])
    closest = rows(blocks["CLOSEST"])
    flagged = rows(blocks["FLAGGED"])
    fit = rows(blocks["FIT"])
    refd = {r[0]: r for r in refs}
    claimd = {r[0]: r for r in claims}

    print("Q1  query table")
    ids = [r[0] for r in qrows]
    check("Q1 ids unique", len(ids) == len(set(ids)), str(len(ids)))
    bad = [r[0] for r in qrows if not (re.fullmatch(r"2026-12-1[78]", r[1]) and re.fullmatch(r"\d+", r[4])
                                       and r[5] in ("planned", "added") and r[2] in ("INSPIRE", "arXiv API", "web (standard)"))]
    check("Q1 dates, integer hits, statuses and sources well formed", not bad, str(bad))
    src = {s: sum(1 for r in qrows if r[2] == s) for s in ("INSPIRE", "arXiv API", "web (standard)")}
    stat = {s: sum(1 for r in qrows if r[5] == s) for s in ("planned", "added")}
    m = re.search(r"The run totals are (\d+) rows: (\d+) INSPIRE .*?, (\d+) arXiv API .*? and (\d+) web", prose_text, re.S)
    m2 = re.search(r"(\d+) rows are planned and (\d+) are added", prose_text)
    check("Q1 run totals in the prose equal the table (%d: %s)" % (len(qrows), src),
          bool(m and m2) and (int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))) ==
          (len(qrows), src["INSPIRE"], src["arXiv API"], src["web (standard)"]) and
          (int(m2.group(1)), int(m2.group(2))) == (stat["planned"], stat["added"]), str(stat))
    for qid in ("Q01", "Q02", "Q03", "Q20", "Q46"):
        check("Q1 row %s present" % qid, qid in ids)

    print("Q3  against the plan commit %s" % PLAN)
    plan_rows = {}
    for line in plan.split("\n"):
        mm = re.match(r"\| (Q\d+) \| planned \| [^|]* \| (`.*`) \| - \| planned \|$", line)
        if mm:
            plan_rows[mm.group(1)] = unbacktick(mm.group(2))
    check("Q3 plan commit readable and holds query rows", len(plan_rows) > 40, str(len(plan_rows)))
    planned = {r[0] for r in qrows if r[5] == "planned"}
    added = {r[0] for r in qrows if r[5] == "added"}
    check("Q3 planned rows are the plan's ids", planned == set(plan_rows), str(sorted(planned ^ set(plan_rows))))
    check("Q3 no added id is in the plan", not (added & set(plan_rows)), str(sorted(added & set(plan_rows))))
    qtext = {r[0]: unbacktick(r[3]) for r in qrows}
    moved = [q for q, t in plan_rows.items() if "<" not in t and q in qtext and qtext[q] != t]
    check("Q3 a planned row keeps the plan's query text", not moved, str(moved))

    print("T1  trails")
    check("T1 16 trail rows", len(trails) == 16, str(len(trails)))
    qh = {r[0]: int(r[4]) for r in qrows}
    for t in trails:
        key, recid, src_q, citers, held = t[0], t[1], t[2], t[3], t[4]
        if src_q in qh:
            check("T1 %s citers %s = hits of %s" % (key, citers, src_q), qh[src_q] == int(citers))
        else:
            check("T1 %s citers come from %s" % (key, src_q), src_q == "#27")
        check("T1 %s records held = citers" % key, citers == held)
        check("T1 %s recid %s is its reference row" % (key, recid), key in refd and refd[key][3] == recid)
    tot = sum(int(t[3]) for t in trails)
    check("T1 citers sum to the %s list entries the prose gives" % tot,
          re.search(r"\((\d+) list entries in all\)", prose_text) is not None and
          int(re.search(r"\((\d+) list entries in all\)", prose_text).group(1)) == tot, str(tot))

    print("R1  references")
    check("R1 40 reference rows", len(refs) == 40, str(len(refs)))
    for r in refs:
        key, ident, ver, recid = r[0], r[1], r[2], r[3]
        ok = (re.fullmatch(r"arXiv:(\d{4}\.\d{4,5}|[a-z-]+/\d{7})", ident) is not None and ver == "INSPIRE"
              and recid.isdigit() and "unverified" not in " ".join(r).lower() and len(r) == 8)
        check("R1 %-8s %s verified in %s, recid %s" % (key, ident, ver, recid), ok)
    used = {c[1] for c in claims} | {c[0] for c in closest} | {t[0] for t in trails}
    check("R1 every key used has a reference row", used <= set(refd), str(sorted(used - set(refd))))
    bad = []
    for c in claims:
        if c[2] in ("has", "count") and c[1] in refd:
            d = c[3].split("/")[0]
            if d != refd[c[1]][1][6:].replace("/", "_"):
                bad.append((c[0], d))
    check("R1 each text claim's source directory is its reference's arXiv id", not bad, str(bad))

    print("C1  claims")
    check("C1 every row has 7 cells and a unique id", all(len(c) == 7 for c in claims) and
          len({c[0] for c in claims}) == len(claims), str(len(claims)))
    check("C1 kinds and expectations valid", all(
        (c[2] == "has" and c[5] == "present") or (c[2] == "count" and c[5].isdigit()) or
        (c[2] in ("abstract", "title") and c[5] == "present") for c in claims))
    kinds = {k: sum(1 for c in claims if c[2] == k) for k in ("has", "count", "abstract", "title")}
    check("C1 counts by kind %s" % kinds, sum(kinds.values()) == len(claims))

    print("CL  closest works")
    for r in closest:
        key, tier, read, ev = r[0], r[1], r[2], r[5].split()
        mine = {c[0] for c in claims if c[1] == key}
        text_claims = {e for e in ev if e in claimd and claimd[e][2] in ("has", "count")}
        ok = (key in refd and tier in ("2", "3", "wormhole") and read in ("TeX", "abstract only") and
              set(ev) == mine and all(e in claimd and claimd[e][1] == key for e in ev) and
              (bool(text_claims) if read == "TeX" else not text_claims) and
              refd[key][7] == read and bool(r[3]) and bool(r[4]))
        check("CL %-8s tier %s, %s, evidence %s" % (key, tier, read, " ".join(ev)), ok,
              "" if ok else "claims of the key: %s" % sorted(mine))
    check("CL the table covers every claim's key", {c[1] for c in claims} == {r[0] for r in closest},
          str(sorted({c[1] for c in claims} ^ {r[0] for r in closest})))
    check("CL no tier 1 row (the prose says none was found)", not any(r[1] == "1" for r in closest))

    print("FL  flagged records")
    m = re.search(r"(\d+) distinct records were flagged", prose_text)
    check("FL the prose gives the number of rows (%d)" % len(flagged), bool(m) and int(m.group(1)) == len(flagged))
    ck = {r[0] for r in closest}
    bad = [r[0] for r in flagged if r[4] not in ("abstract only", "see above")]
    check("FL rows are 'abstract only' or 'see above'", not bad, str(bad))
    check("FL recids unique", len({r[0] for r in flagged}) == len(flagged))
    recs = {refd[k][3] for k in ck if k in refd}
    check("FL a 'see above' row is a closest work's recid", all((r[4] != "see above") or r[0] in recs for r in flagged))

    print("P1  claim ids cited in the prose")
    cited = ids_in(prose_text)
    check("P1 all %d ids cited exist" % len(cited), cited <= set(claimd), str(sorted(cited - set(claimd))))

    print("F1  Bland et al. fit")
    fv = {r[0]: r for r in fit}
    A, C = float(fv["A"][1]), float(fv["C"][1])
    c17 = claimd["C17"][4]
    check("F1 A and C are the numbers of claim C17", ("%g" % A) in c17 and ("%g" % C) in c17, c17)
    for d, name in ((4, "γ(4)"), (6, "γ(6)"), (5, "γ(5)")):
        r = fv[name]
        want, tol = float(r[1]), float(r[2])
        got = A * (1 - math.exp(-C * d))
        cid = re.match(r"C\d\d", r[3]).group(0)
        check("F1 %s: fit %.4f vs %s (tol %s)" % (name, got, r[1], r[2]), abs(got - want) <= tol and
              r[1] in claimd[cid][4], "needle of %s must hold %s" % (cid, r[1]))

    print("N1  no novelty claim")
    nov = re.compile(r"\bnovel\b|not found in print|\b(is|are|was|were) (the )?first\b|\bis new\b|unprecedented|"
                     r"\bfirst (to|time|ever)\b|\bno one has\b|\bnobody has\b", re.I)
    sec = re.search(r"^## [^\n]*\(#44\)\n.*?(?=^## |\Z)", lit, re.S | re.M)
    text_n = prose_text + "\n" + (sec.group(0) if sec else "")
    hits = [m.group(0) for m in nov.finditer(text_n)]
    check("N1 no sentence says a result is new, first or unprecedented", not hits, str(hits))

    print("L1  notes/literature.md")
    check("L1 the file has a '(#44)' section", sec is not None)
    body = sec.group(0) if sec else ""
    entries = {}
    for m in re.finditer(r"^- \*\*\[(\w+)\][^\n]*\n(?:(?!- \*\*\[)[^\n]*\n?)*", body, re.M):
        entries[m.group(1)] = m.group(0)
    for r in closest:
        key = r[0]
        e = re.sub(r"\s+", " ", entries.get(key, ""))
        ok = (e != "" and key in refd and refd[key][1][6:] in e and ("INSPIRE %s" % refd[key][3]) in e and "Contains." in e and
              "Does not contain." in e)
        check("L1 %-8s entry with arXiv id, INSPIRE number, Contains and Does not contain" % key, ok)

    print("G1  notes/critical_ghost.md")
    added_lines = [l for l in ghost_patch.split("\n") if l.startswith("+") and not l.startswith("+++")]
    removed_lines = [l for l in ghost_patch.split("\n") if l.startswith("-") and not l.startswith("---")]
    ok = (len(added_lines) == 1 and not removed_lines and "types_across_d44" in added_lines[0] and "#44" in added_lines[0]
          and re.match(r"1\s+0\s", ghost_diff) is not None and added_lines[0][1:] in ghost_now)
    check("G1 one added line, none removed, naming the note and #44, still present (numstat %r)" % ghost_diff.strip(), ok)

    # ---- files that need --papers
    if papers:
        print("C2  claims against the sources (%s)" % papers)
        cache = {}

        def texfiles(d):
            if d not in cache:
                cache[d] = sorted(glob.glob(os.path.join(papers, d, "tex", "**", "*.tex"), recursive=True))
            return cache[d]

        def lines_of(d, fname):
            for f in texfiles(d):
                if f.endswith("/" + fname) or os.path.basename(f) == fname:
                    return open(f, encoding="utf8", errors="replace").read().split("\n")
            return None

        for c in claims:
            if c[2] == "has":
                d, rest = c[3].split("/", 1)
                fname, ln = rest.rsplit(":", 1)
                lines = lines_of(d, fname)
                needle = unbacktick(c[4])
                ok = lines is not None and 1 <= int(ln) <= len(lines) and needle in lines[int(ln) - 1]
                check("C2 %s %s %s:%s" % (c[0], c[1], fname, ln), ok, "" if ok else "needle not on the line")
            elif c[2] == "count":
                d = c[3].split("/")[0]
                pat = re.compile(unbacktick(c[4]), re.I)
                n = sum(1 for f in texfiles(d) for x in open(f, encoding="utf8", errors="replace").read().split("\n")
                        if pat.search(x))
                check("C2 %s %s count %d, expected %s over %d files" % (c[0], c[1], n, c[5], len(texfiles(d))),
                      len(texfiles(d)) > 0 and n == int(c[5]))
    else:
        print("C2 skipped: no --papers directory given")

    # ---- files that need --raw
    if raw:
        print("R2  references against refs/*.inspire.json (%s)" % raw)
        for r in refs:
            key, ident, recid, au, yr, jr = r[0], r[1], r[3], r[4], r[5], r[6]
            ok, msg = False, ""
            try:
                md = json.load(open(os.path.join(raw, "refs", key + ".inspire.json")))["hits"]["hits"][0]["metadata"]
                pubs = [p for p in md.get("publication_info", []) if p.get("material") != "erratum" and "journal_title" in p]
                jt = "none"
                if pubs:
                    p = pubs[0]
                    jt = "%s %s %s (%s)" % (p["journal_title"], p.get("journal_volume", ""),
                                             p.get("artid", p.get("page_start", "")), p.get("year", ""))
                    jt = " ".join(jt.split())
                arx = md["arxiv_eprints"][0]["value"]
                m = re.match(r"(\d\d)(\d\d)\.", arx) or re.match(r"[a-z-]+/(\d\d)(\d\d)", arx)
                y = int(m.group(1))
                year = str(1900 + y if y >= 91 else 2000 + y)
                ok = (str(md["control_number"]) == recid and arx.lower() == ident[6:].lower() and
                      md["authors"][0]["full_name"].split(",")[0] == au and year == yr and
                      " ".join(jr.split()) == jt)
                msg = "" if ok else "%s %s %s %s %s" % (md["control_number"], arx, md["authors"][0]["full_name"], year, jt)
            except Exception as e:  # noqa: BLE001
                msg = repr(e)
            check("R2 %-8s recid %s %s in refs/%s.inspire.json" % (key, recid, ident, key), ok, msg)

        print("Q2  query rows against the raw query files")
        rawrows = {}
        for fn in ("queries.tsv", "queries_web.tsv"):
            for line in open(os.path.join(raw, fn), encoding="utf8"):
                p = line.rstrip("\n").split("\t")
                if len(p) >= 5:
                    rawrows[(p[3], p[4])] = p[0][:10]
        miss = []
        for r in qrows:
            k = (unbacktick(r[3]), r[4])
            if rawrows.get(k) != r[1]:
                miss.append((r[0], r[1], rawrows.get(k)))
        check("Q2 every query row (text, hits, date) is in the raw files", not miss, str(miss))

        print("T2  trails against the stored lists and screen44_output.txt")
        screen = {}
        for line in open(os.path.join(raw, "screen44_output.txt"), encoding="utf8"):
            mm = re.match(r"(\w+) \(recid list\): (\d+) records; typeI: (\d+); typeI and dim: (\d+); typeI and typeII: (\d+); "
                          r"wormhole/ghost and critical: (\d+); soliton/gap and critical and dim: (\d+)", line)
            if mm:
                screen[{"AGH12": "AGH11"}.get(mm.group(1), mm.group(1))] = tuple(int(x) for x in mm.groups()[1:])
        i27 = os.path.join(os.path.dirname(raw.rstrip("/")), "I27-negative-mass-sprite3", "inspire")
        files27 = {"TS13": ["citers_ts13.json"], "GGS09a": ["citers_ggsa_p1.json", "citers_ggsa_p2.json"],
                   "GGS09b": ["citers_ggsb_p1.json"]}
        for t in trails:
            key, citers, held = t[0], int(t[3]), int(t[4])
            if t[2] == "#27":
                fl = [os.path.join(i27, f) for f in files27[key]]
            else:
                fl = [os.path.join(raw, "inspire", t[2] + ".json")]
                p2 = os.path.join(raw, "inspire", t[2] + "_p2.json")
                if os.path.exists(p2):
                    fl.append(p2)
            js = [json.load(open(f)) for f in fl]
            total = js[0]["hits"]["total"]
            got = len({h["id"] for j in js for h in j["hits"]["hits"]})
            check("T2 %-8s citers %d, INSPIRE total %d, records held %d" % (key, citers, total, got),
                  citers == total and held == got)
            want = tuple(int(x) for x in t[3:4] + t[5:10])
            check("T2 %-8s screen columns %s equal screen44_output.txt" % (key, want[1:]), screen.get(key) == want,
                  str(screen.get(key)))

        print("FL2 flagged table against screen44_flagged.txt")
        rawfl = {}
        for line in open(os.path.join(raw, "screen44_flagged.txt"), encoding="utf8"):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5 and p[0].isdigit():
                rawfl[p[0]] = "none" if p[1].startswith("recid") else p[1]
        mine = {r[0]: r[1] for r in flagged}
        check("FL2 the flagged table has the raw file's records and arXiv ids", mine == rawfl,
              str(sorted(set(mine.items()) ^ set(rawfl.items()))))

        print("C3  abstract and title claims against the stored records")
        recs = {}
        pool = (glob.glob(os.path.join(raw, "inspire", "*.json")) + glob.glob(os.path.join(raw, "refs", "*.json")) +
                glob.glob(os.path.join(os.path.dirname(raw.rstrip("/")), "I27-negative-mass-sprite3", "inspire", "*.json")))
        for f in pool:
            try:
                j = json.load(open(f))
            except Exception:  # noqa: BLE001
                continue
            for h in (j.get("hits", {}).get("hits", []) if isinstance(j, dict) else []):
                md = h.get("metadata", {})
                rec = recs.setdefault(str(h.get("id", md.get("control_number"))), {"abs": "", "title": ""})
                rec["abs"] += " " + " ".join(a.get("value", "") for a in md.get("abstracts", []))
                rec["title"] += " " + " ".join(t.get("title", "") for t in md.get("titles", []))
        for c in claims:
            if c[2] in ("abstract", "title"):
                recid = c[3].split()[-1]
                field = "abs" if c[2] == "abstract" else "title"
                ok = plain(unbacktick(c[4])) in plain(recs.get(recid, {}).get(field, ""))
                check("C3 %s %s %s of recid %s" % (c[0], c[1], c[2], recid), ok)
    else:
        pass
    if not raw:
        print("R2, Q2, T2, FL2, C3 skipped: no --raw folder given")

    print()
    if FAILS:
        print("RESULT: FAIL (%d failing checks: %s)" % (len(FAILS), ", ".join(sorted(set(FAILS)))))
        return 1
    print("RESULT: PASS")
    return 0


def selftest():
    args = [a for a in sys.argv[1:] if a != "--selftest"]
    have_raw = any(a.startswith("--raw") for a in args)
    have_pap = any(a.startswith("--papers") for a in args)
    base = subprocess.run([sys.executable, __file__] + args, capture_output=True, text=True)
    print("unbroken run: exit %d" % base.returncode)
    bad = base.returncode != 0
    for name, (what, want, nraw, npap) in MUTATIONS.items():
        if (nraw and not have_raw) or (npap and not have_pap):
            print("  skip  --mutate=%s (needs %s)" % (name, "--raw" if nraw and not have_raw else "--papers"))
            continue
        p = subprocess.run([sys.executable, __file__] + args + ["--mutate=" + name], capture_output=True, text=True)
        m = re.search(r"failing checks: ([^)]*)\)", p.stdout)
        failed = set(m.group(1).replace(" ", "").split(",")) if m else set()
        ok = p.returncode == 1 and want in failed
        bad |= not ok
        print("  %s  --mutate=%s fires %s (%s): failed %s" % ("fires" if ok else "MISSED", name, want, what,
                                                                 ",".join(sorted(failed)) or "none"))
    print("SELFTEST: %s" % ("FAIL" if bad else "PASS"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(selftest() if "--selftest" in sys.argv else main())
