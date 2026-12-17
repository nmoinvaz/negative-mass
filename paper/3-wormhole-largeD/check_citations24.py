"""Citation check for Paper III (main.tex): every \\cite key has a \\bibitem, every \\bibitem is cited.

    python3 check_citations24.py                   all checks; exit 1 if any check fails
    python3 check_citations24.py --mutate=NAME     break the input on purpose (the targets of NAME must fire);
                                                   exit 1 if a check fired, 2 if nothing fired
    python3 check_citations24.py --mutate=all      run every mutation in a subprocess, compare with MUTATIONS
    python3 check_citations24.py --list            the mutations and their declared targets

Checks.
  C1  every key in a \\cite, \\citep, \\citet ... command has a \\bibitem (comments are ignored)
  C2  every \\bibitem key is cited at least once
  C3  no \\bibitem key is defined twice
  C4  the four references added for the one-mode attribution (#24) are defined and cited

No LaTeX engine is needed. The file is read as text: \\cite[App.~D.1]{key} and comma lists are handled,
a % that is not preceded by a backslash starts a comment.
"""
import argparse
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEX = HERE / "main.tex"
NEW_KEYS = ["GGS2009c", "CPS2020", "DFKKR2013", "Cremona2021"]

CITE = re.compile(r"\\cite[a-zA-Z]*\*?(?:\[[^\]]*\])*\{([^}]*)\}")
BIBITEM = re.compile(r"\\bibitem(?:\[[^\]]*\])?\{([^}]*)\}")

# name: (what it breaks, the checks that must fire)
MUTATIONS = {
    "drop_bibitem": ("remove the GGS2009c \\bibitem entry", ["C1", "C4"]),
    "drop_cites": ("remove Cremona2021 from every \\cite", ["C2", "C4"]),
    "dup_bibitem": ("define the CPS2020 \\bibitem twice", ["C3"]),
    "typo_cite": ("misspell GGS2009c in the first \\cite that holds it", ["C1"]),
}


def strip_comments(text):
    return "\n".join(re.sub(r"(?<!\\)%.*", "", line) for line in text.splitlines())


def mutate(text, name):
    if name == "drop_bibitem":
        out = re.sub(r"\\bibitem\{GGS2009c\}.*?(?=\\bibitem|\\end\{thebibliography\})", "", text, flags=re.S)
    elif name == "drop_cites":
        def drop(m):
            keys = [k.strip() for k in m.group(1).split(",") if k.strip() != "Cremona2021"]
            return m.group(0) if len(keys) == len(m.group(1).split(",")) else (
                m.group(0).replace("{" + m.group(1) + "}", "{" + ",".join(keys) + "}") if keys else "")
        out = CITE.sub(drop, text)
    elif name == "dup_bibitem":
        m = re.search(r"\\bibitem\{CPS2020\}.*?(?=\\bibitem)", text, flags=re.S)
        out = text[:m.end()] + m.group(0) + text[m.end():] if m else text
    elif name == "typo_cite":
        m = next((m for m in CITE.finditer(text) if "GGS2009c" in m.group(1)), None)
        out = text[:m.start(1)] + m.group(1).replace("GGS2009c", "GGS2009x", 1) + text[m.end(1):] if m else text
    else:
        sys.exit(f"unknown mutation {name}")
    if out == text:
        sys.exit(f"mutation {name} changed nothing: the input has no target for it")
    return out


def run_checks(text):
    body = strip_comments(text)
    cited = Counter()
    for m in CITE.finditer(body):
        for k in m.group(1).split(","):
            if k.strip():
                cited[k.strip()] += 1
    defined = Counter(k.strip() for k in BIBITEM.findall(body))
    fired = {}

    miss = sorted(set(cited) - set(defined))
    fired["C1"] = [f"cited, no bibitem: {k} ({cited[k]}x)" for k in miss]
    unused = sorted(set(defined) - set(cited))
    fired["C2"] = [f"bibitem, never cited: {k}" for k in unused]
    fired["C3"] = [f"bibitem defined {n}x: {k}" for k, n in sorted(defined.items()) if n > 1]
    fired["C4"] = [f"new key {k}: bibitem {'yes' if k in defined else 'NO'}, cites {cited[k]}"
                   for k in NEW_KEYS if k not in defined or cited[k] == 0]
    return cited, defined, {c: v for c, v in fired.items() if v}


def run_all():
    print("# --mutate=all: each mutation in a subprocess; targets must fire, any other check that fires is listed")
    bad = 0
    for name, (what, targets) in MUTATIONS.items():
        out = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
        line = [ln for ln in out.stdout.splitlines() if ln.startswith("MUTATION")]
        fired = set(line[0].split("FIRED")[1].split()) if line and "FIRED" in line[0] else set()
        miss = [t for t in targets if t not in fired]
        extra = sorted(fired - set(targets))
        status = "ON TARGET" if fired and not miss else ("SILENT" if not fired else "MISSED " + " ".join(miss))
        print(f"{name:13s} {status:10s} fired: {' '.join(sorted(fired)) or '-'}   extra: {' '.join(extra) or '-'}   [{what}]")
        if status != "ON TARGET":
            bad += 1
            if out.returncode not in (1, 2):
                print(out.stderr[-600:])
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--tex", default=str(TEX))
    args = ap.parse_args()
    if args.list:
        for k, (what, tg) in MUTATIONS.items():
            print(f"{k:13s} {what}\n{'':13s} targets: {' '.join(tg)}")
        return 0
    if args.mutate == "all":
        return run_all()
    if args.mutate and args.mutate not in MUTATIONS:
        sys.exit(f"unknown mutation {args.mutate}")
    text = Path(args.tex).read_text(encoding="utf-8")
    if args.mutate:
        text = mutate(text, args.mutate)
    cited, defined, fired = run_checks(text)
    print(f"# check_citations24.py, {args.tex}, mutation: {args.mutate}")
    print(f"{sum(cited.values())} cites of {len(cited)} keys, {sum(defined.values())} bibitems of {len(defined)} keys")
    for c, what in [("C1", "every cited key has a bibitem"), ("C2", "every bibitem is cited"),
                    ("C3", "no bibitem is defined twice"), ("C4", f"the #24 keys {' '.join(NEW_KEYS)} are defined and cited")]:
        print(f"{c} {'FAIL' if c in fired else 'ok  '} {what}")
        for msg in fired.get(c, []):
            print(f"      {msg}")
    if args.mutate:
        print(f"MUTATION {args.mutate} {'FIRED ' + ' '.join(sorted(fired)) if fired else 'FIRED nothing'}")
        return 1 if fired else 2
    print("RESULT", "FAIL" if fired else "PASS")
    return 1 if fired else 0


if __name__ == "__main__":
    sys.exit(main())
