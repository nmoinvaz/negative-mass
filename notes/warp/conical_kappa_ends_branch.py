"""Which root of N the continuation of conical_kappa_ends.py (#203) follows at 100 d0 below the crossing.

On the branch that continues the crossing, F'' = F''_lin sqrt(d0/d) (d the distance below the crossing, d0 = kz / eta_kappa), so the ratio of the
stored F'' at 100 d0 to that prediction is 1 up to the corrections that grow with d. The rows of the run of record hold the crate check's start
state there (`crate_in`, from the rtol 1e-12 pass).
  python3 conical_kappa_ends_branch.py ROWS_A.jsonl,ROWS_B.jsonl [DIR ...] > branch_check.md
With directories of rtolcheck outputs (`FI_C_RTOL_DPS[_capX].txt`) it also lists, per run, where the followed root first changes rank (a hop to
the other large root), in d0 below the crossing, and the end.
"""
import glob
import json
import os
import re
import sys

from mpmath import mp, mpf


def hl(s):
    hi, _, lo = s.partition(":")
    return mpf(hi) + (mpf(lo) if lo else 0)


def kind(o):
    return "vertical" if "eta_e" in o else "transversal"


def main(argv):
    mp.dps = 30
    rows = []
    for p in argv[0].split(","):
        rows += [json.loads(ln) for ln in open(p)]
    print("| F_inf | C | start, d0 below the crossing | F'' / prediction | end at rtol 1e-12 | end at rtol 1e-14 | the two agree |")
    print("|---|---|---|---|---|---|---|")
    have = []
    for r in sorted(rows, key=lambda r: (r["fi"], r["c"])):
        ci = r.get("crate_in")
        st = ci["starts"].get("100") if ci else None
        if not st:
            print(f"| {r['fi']:g} | {r['c']:g} | no stored start | | {kind(r['cont'])} | {kind(r['cont_rtol14'])} | {r['agree_rtol']} |")
            continue
        d0 = abs(mpf(r["kz"]) / mpf(r["eta_kappa"]))
        d = mpf(st["below"])
        ratio = float(hl(st["args"][3]) / (mpf(r["F2_lin"]) * mp.sqrt(d0 / d)))
        have.append((r, ratio))
        print(f"| {r['fi']:g} | {r['c']:g} | {float(d / d0):.2f} | {ratio:.4f} | {kind(r['cont'])} | {kind(r['cont_rtol14'])} | {r['agree_rtol']} |")
    lo, hi = min(x for _, x in have), max(x for _, x in have)
    off = sum(1 for _, x in have if abs(x - 1) > 0.2)
    ag = sum(1 for r, _ in have if r["agree_rtol"])
    print(f"\nrows with a stored start {len(have)} of {len(rows)}; F'' / prediction from {lo:.4f} to {hi:.4f}; farther than 0.2 from 1 on {off}; "
          f"the two tolerances agree on {ag} of them")
    for d in argv[1:]:
        print(f"\nrank changes of the followed root in {os.path.basename(d.rstrip('/'))}: first hop (d0 below the crossing, before to after), end")
        print("| run | first hop | end |")
        print("|---|---|---|")
        for p in sorted(glob.glob(os.path.join(d, "*.txt"))):
            t = open(p).read()
            hop = re.search(r"^root hop: rank (\d) to (\d), distance below the crossing (\S+) to (\S+) d0", t, re.M)
            end = re.search(r"^end (\S+ \S+): .*? accepted (\d+), rejected (\d+)", t, re.M)
            below = re.search(r"^end below the crossing by (\S+)", t, re.M)
            nch = re.search(r"^rank of the followed root among the three: changes at (\d+)", t, re.M)
            if not end:
                continue
            print(f"| {os.path.basename(p)[:-4]} | " + (f"rank {hop[1]} to {hop[2]} at {hop[3]} to {hop[4]}" if hop else "none" if nch and nch[1] == "0" else f"{nch[1] if nch else '?'} rank change(s), location not recorded") +
                  f" | {end[1]}, {below[1] if below else '?'} below, {end[2]} accepted, {end[3]} rejected |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
