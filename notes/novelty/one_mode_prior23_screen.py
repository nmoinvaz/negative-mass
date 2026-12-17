#!/usr/bin/env python3
"""Mode-count re-screen of #27's stored INSPIRE JSON (#23). No query is sent; the JSON is read.

Run from the repository root:

    python3 -I notes/novelty/one_mode_prior23_screen.py [--raw27 DIR] [--extra DIR] [--mutate=NAME]

--extra DIR also screens every INSPIRE JSON in DIR/inspire (the #23 queries) and lists the records that are not among
#27's stored records, by tier. Without it the output is the #27 re-screen only.

DIR defaults to ~/Source/negative-mass-raw/I27-negative-mass-sprite3 (read only). Each record (INSPIRE id) is the
title plus the leading stored abstract. Four keyword groups are tested, as patterns on that text:

  WH      wormhole, throat, ghost, phantom, Ellis, Bronnikov, Morris-Thorne, black universe or bounce
  COUNT   a statement about the number of unstable/negative modes ("exactly one", "unique negative eigenvalue",
          "number of ... modes", "has an unstable mode", "absence of unstable modes", ...)
  METHOD  a mode-count method: nodal, Sturm, oscillation theorem, S-deformation, zero mode, supersymmetric
          partner, Darboux, Jacobi field, Morse index, min-max, intertwining, ...
  DIM     a dimension other than 3+1: higher-dimensional, n-dimensional, D-dimensional, arbitrary dimension, ...

Tiers (a record is in the highest tier it meets): T1 = WH and DIM and (COUNT or METHOD); T2 = WH and COUNT;
T3 = WH and METHOD; T4 = DIM and COUNT and STAB (no WH). The screen lists candidates for reading; it proves nothing
about records it does not match.

Checks (exit 1 if any fails):
  P  planted records through the same code path: five that must land in a named tier (P1-P5) and four negative
     controls (N1-N4). P5 repeats the wording of GGS09c's abstract ("one exponentially in time growing mode"), which
     an earlier COUNT pattern missed (a gap of four words); it must land in T2; N1, N3, N4 must land in none; N2 has WH and METHOD words and "dimensional" alone, so it must
     land in T3 and never in T1 (the word "dimensional" is not a DIM match);
  K  real records that must land where their stored abstracts put them: GGS09a (787230) in T2, Torii-Shinkai 2013
     (1253353) in T1, GGS09c (822042) in T2 (added after an earlier run missed it);
  S  the stored sets have the sizes #27 recorded: 65, 251, 163, 242 citers and 577 distinct records in all.
--mutate=NAME breaks one input; the matching check must fire (exit 1). Exit 2 means a mutation fired nothing.
  dropcount    empties the COUNT patterns (P, K)         dropmethod  empties the METHOD patterns (P)
  dropdim      empties the DIM patterns (P, K)           dropwh      empties the WH patterns (P, K)
  loosedim     makes DIM match "dimension" alone (P, a negative control)
  dropfile     skips citers_ts13.json (S)
  narrowcount  restores the earlier COUNT pattern "one + at most one word + growing" (P5, K 822042)
Standard library only. The JSON is data: it is parsed, never executed.
"""
import glob
import json
import os
import re
import sys

WH = [r"wormhole", r"throat", r"\bghosts?\b", r"phantom", r"\bellis\b", r"bronnikov", r"morris[- ]thorne",
      r"black universe", r"black[- ]bounce"]
COUNT = [
    r"\bnumber of (?:\w+[ ,-]+){0,3}(?:modes?|eigenvalues?|eigenstates?|bound states?)",
    r"\b(?:exactly|precisely|only|just|single|unique|uniquely|one and only)\b[^.;]{0,60}?"
    r"\b(?:modes?|eigenvalues?|eigenstates?|bound states?)\b",
    r"\bone\s+(?:[\w-]+\s+){0,4}(?:unstable|negative|growing|bound)",
    r"\bat (?:most|least) one\b",
    r"\b(?:no|absence of|without|lack of)\s+(?:\w+\s+)?(?:unstable|negative|growing|bound)\s+(?:modes?|eigen|states?)",
    r"\bnegative (?:eigenvalues?|modes?|spectrum|norm)",
    r"\b(?:have|has|possess\w*|admit\w*|with)\s+(?:an|one|a)\s+unstable mode",
]
METHOD = [
    r"\bnodal\b", r"\bnodes?\b", r"\bsturm", r"oscillation theorem", r"\bs[- ]deformation", r"zero[- ]modes?",
    r"zero[- ]energy", r"supersymmetr\w*\s+(?:partner|quantum)", r"\bsusy\s+(?:partner|quantum)", r"darboux",
    r"jacobi field", r"morse (?:index|theory)", r"intertwin", r"bargmann", r"min[- ]?max", r"minimax",
    r"comparison theorem", r"index theorem", r"\bfactori[sz]",
]
DIM = [
    r"higher[- ]dimension\w*", r"\bn[- ]dimension\w*", r"\bd[- ]dimension\w*", r"arbitrary (?:number of )?dimension",
    r"\bany dimension", r"\ball dimensions", r"general dimension", r"\b(?:d|n)\s*(?:>|≥|\\ge|\\geq)\s*[3-5]\b",
    r"\bfive[- ]dimension\w*", r"extra dimensions", r"dimension\w*\s+(?:d|n)\b",
]
STAB = [r"instab", r"stabil", r"unstable", r"perturbation", r"eigenvalue", r"bound state", r"spectrum"]
MUTATIONS = {"dropcount", "dropmethod", "dropdim", "dropwh", "loosedim", "dropfile", "narrowcount"}

PLANTS = [
    # (id, title, abstract, expected tier or None)
    ("P1", "Exactly one unstable mode of D-dimensional Ellis wormholes",
     "We prove, with a Sturm oscillation argument on the zero-energy solution, that the Ellis wormhole supported by a "
     "ghost scalar has exactly one unstable radial mode in every dimension D >= 4.", "T1"),
    ("P2", "S-deformation for phantom wormholes in higher dimensions",
     "We apply an S-deformation to the master equation of the static phantom wormhole in D dimensions, "
     "where the throat radius is a free parameter.", "T1"),
    ("P3", "A Darboux transformation of the radial master equation",
     "For the n-dimensional ghost scalar spacetime, a supersymmetric partner of the master operator is positive; "
     "hence there is a unique negative eigenvalue.", "T1"),
    ("P4", "Counting unstable modes of scalar-field spacetimes by the Morse index",
     "We count the number of negative eigenvalues of the radial perturbation operator in arbitrary dimension and "
     "study the stability of the static solution.", "T4"),
    ("P5", "On the instability of charged wormholes supported by a ghost scalar field",
     "We prove that all subcritical and all critical solutions possess one exponentially in time growing mode. "
     "It follows that all subcritical and critical wormholes are linearly unstable.", "T2"),
    ("N1", "Numerical evolution of a boson star in 3+1 dimensions",
     "We evolve a boson star with a quartic self-interaction and measure its frequency.", None),
    ("N2", "A ghost scalar with a nodal pattern under dimensional reduction",
     "The nodal lines of a ghost scalar are followed through a dimensional reduction.", "T3"),
    ("N3", "Traversability of the Ellis wormhole",
     "We compute the proper time of a traveller crossing the throat of an Ellis wormhole.", None),
    ("N4", "Nodal domains of a random wave",
     "We study the nodal sets of a random plane wave in three dimensions.", None),
]


def compile_groups(mut):
    g = {"WH": WH, "COUNT": COUNT, "METHOD": METHOD, "DIM": DIM, "STAB": STAB}
    g = {k: list(v) for k, v in g.items()}
    if mut == "dropcount":
        g["COUNT"] = []
    if mut == "dropmethod":
        g["METHOD"] = []
    if mut == "dropdim":
        g["DIM"] = []
    if mut == "dropwh":
        g["WH"] = []
    if mut == "loosedim":
        g["DIM"] = [r"dimension"]
    if mut == "narrowcount":
        g["COUNT"] = [r"\bone\s+(?:\w+\s+)?(?:unstable|negative|growing|bound)" if "{0,4}" in p else p
                      for p in g["COUNT"]]
    return {k: [re.compile(p, re.I) for p in v] for k, v in g.items()}


def classify(text, groups):
    text = text.replace("$", " ")
    flags = {k: [p.pattern for p in ps if p.search(text)] for k, ps in groups.items()}
    f = {k: bool(v) for k, v in flags.items()}
    if f["WH"] and f["DIM"] and (f["COUNT"] or f["METHOD"]):
        tier = "T1"
    elif f["WH"] and f["COUNT"]:
        tier = "T2"
    elif f["WH"] and f["METHOD"]:
        tier = "T3"
    elif f["DIM"] and f["COUNT"] and f["STAB"]:
        tier = "T4"
    else:
        tier = None
    return tier, f, flags


def record_text(m):
    ab = (m.get("abstracts") or [{"value": ""}])[0]["value"]
    return m["titles"][0]["title"] + " . " + ab


def hits_of(path):
    d = json.load(open(path))
    if "hits" in d:
        return d["hits"]["hits"]
    return [d] if "metadata" in d else []


def main():
    args = sys.argv[1:]
    raw27 = os.path.expanduser("~/Source/negative-mass-raw/I27-negative-mass-sprite3")
    mut = None
    newdir = None
    for a in args:
        if a.startswith("--extra="):
            newdir = os.path.expanduser(a.split("=", 1)[1])
        elif a == "--extra":
            newdir = os.path.expanduser(args[args.index(a) + 1])
        elif a.startswith("--raw27="):
            raw27 = os.path.expanduser(a.split("=", 1)[1])
        elif a == "--raw27":
            raw27 = os.path.expanduser(args[args.index(a) + 1])
        elif a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
            if mut not in MUTATIONS:
                sys.exit("unknown mutation " + mut)
    ins = os.path.join(raw27, "inspire")
    groups = compile_groups(mut)

    sets = {"TS13": ["citers_ts13.json"], "GGS09a": ["citers_ggsa_p1.json", "citers_ggsa_p2.json"],
            "GGS09b": ["citers_ggsb_p1.json"], "EST13": ["citers_est_p1.json"]}
    recs, where, setids = {}, {}, {}
    for name, files in sets.items():
        ids = set()
        for f in files:
            if mut == "dropfile" and f == "citers_ts13.json":
                continue
            for h in hits_of(os.path.join(ins, f)):
                recs.setdefault(h["id"], h["metadata"])
                where.setdefault(h["id"], set()).add(name)
                ids.add(h["id"])
        setids[name] = ids
    other = sorted(glob.glob(os.path.join(ins, "s*.json")) + glob.glob(os.path.join(ins, "meta", "*.json"))
                   + glob.glob(os.path.join(ins, "*_id.json")))
    for f in other:
        tag = "s" if os.path.basename(f).startswith("s") else ("meta" if "meta" in f else "id")
        for h in hits_of(f):
            recs.setdefault(h["id"], h["metadata"])
            where.setdefault(h["id"], set()).add(tag)

    fails = []

    def check(ok, msg):
        print(("ok    " if ok else "FAIL  ") + msg)
        if not ok:
            fails.append(msg)

    print("# Re-screen of #27's stored INSPIRE JSON for mode-count content (#23)")
    print("# raw27 =", os.path.basename(raw27.rstrip("/")), "; mutation =", mut)
    print()
    print("## Planted records (P) and negative controls (N)")
    for pid, title, abstract, want in PLANTS:
        tier, f, _ = classify(title + " . " + abstract, groups)
        check(tier == want, f"{pid} lands in {tier}, expected {want}  [{title[:60]}]")
    print()
    print("## Real records that must land where their abstracts put them")
    for rid, want in (("787230", "T2"), ("1253353", "T1"), ("822042", "T2")):
        m = recs.get(rid)
        if m is None:
            ok = False
            for h in hits_of(os.path.join(ins, "ggs_a_id.json" if rid == "787230" else "ts13_id.json")):
                if h["id"] == rid:
                    m = h["metadata"]
        if m is None:
            check(False, f"K record {rid} not found in the stored JSON")
            continue
        tier, f, fl = classify(record_text(m), groups)
        check(tier == want, f"K {rid} lands in {tier}, expected {want}  [{m['titles'][0]['title'][:70]}]")
    print()
    print("## Sizes of the stored sets (as recorded in #27)")
    for name, want in (("TS13", 65), ("GGS09a", 251), ("GGS09b", 163), ("EST13", 242)):
        check(len(setids[name]) == want, f"S {name}: {len(setids[name])} distinct records, expected {want}")
    wh_side = setids["TS13"] | setids["GGS09a"] | setids["GGS09b"]
    check(len(recs) == 577, f"S distinct records in all stored JSON: {len(recs)}, expected 577")
    print(f"     wormhole-side union {len(wh_side)}, EST13 {len(setids['EST13'])}, "
          f"overlap {len(wh_side & setids['EST13'])}")
    print()

    tiers = {"T1": [], "T2": [], "T3": [], "T4": []}
    nflag = {k: 0 for k in groups}
    for rid, m in recs.items():
        tier, f, fl = classify(record_text(m), groups)
        for k in f:
            nflag[k] += f[k]
        if tier:
            tiers[tier].append((rid, m, fl))
    print("## Counts over the", len(recs), "stored records (title + leading abstract)")
    print("flag counts:", ", ".join(f"{k} {v}" for k, v in nflag.items()))
    print("tiers:", ", ".join(f"{k} {len(v)}" for k, v in tiers.items()))
    for t in ("T1", "T2", "T3", "T4"):
        print()
        print(f"## {t}  ({len(tiers[t])} records)")
        for rid, m, fl in sorted(tiers[t], key=lambda x: x[1].get("earliest_date", "")):
            ax = (m.get("arxiv_eprints") or [{"value": "-"}])[0]["value"]
            src = ",".join(sorted(where.get(rid, [])))
            hit = "/".join(k for k in ("COUNT", "METHOD", "DIM") if fl[k])
            print(f"{rid:>8} {ax:<16} {m.get('earliest_date', '')[:10]:<10} [{hit}] {src}: {m['titles'][0]['title'][:105]}")
    print()
    if newdir:
        known = set(recs)
        extra, hitsin = {}, {}
        for f in sorted(glob.glob(os.path.join(newdir, "inspire", "*.json"))):
            if os.path.basename(f).startswith(("rec_", "I0", "mutated")):
                continue
            for h in hits_of(f):
                if h["id"] in known:
                    continue
                extra.setdefault(h["id"], h["metadata"])
                hitsin.setdefault(h["id"], set()).add(os.path.basename(f)[:-5])
        nt = {"T1": [], "T2": [], "T3": [], "T4": []}
        for rid, m in extra.items():
            tier, f, fl = classify(record_text(m), groups)
            if tier:
                nt[tier].append((rid, m, fl))
        print(f"## Additional records from #23's own queries, not in #27's {len(known)}: {len(extra)} distinct")
        print("tiers:", ", ".join(f"{k} {len(v)}" for k, v in nt.items()))
        for t in ("T1", "T2", "T3", "T4"):
            print()
            print(f"## additional {t}  ({len(nt[t])} records)")
            for rid, m, fl in sorted(nt[t], key=lambda x: x[1].get("earliest_date", "")):
                ax = (m.get("arxiv_eprints") or [{"value": "-"}])[0]["value"]
                hit = "/".join(k for k in ("COUNT", "METHOD", "DIM") if fl[k])
                print(f"{rid:>8} {ax:<16} {m.get('earliest_date', '')[:10]:<10} [{hit}] {','.join(sorted(hitsin[rid]))}: "
                      f"{m['titles'][0]['title'][:105]}")
        print()
    if mut:
        if not fails:
            print("MUTATION", mut, "FIRED NOTHING")
            sys.exit(2)
        print("MUTATION", mut, "fired:", len(fails), "check(s)")
        sys.exit(1)
    if fails:
        print(len(fails), "check(s) FAILED")
        sys.exit(1)
    print("all checks passed")


main()
