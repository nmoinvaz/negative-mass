#!/usr/bin/env python3
"""The criteria of issue #350 (raw README section 5) from the raw folder's logs and count records.

    python3 ghost_dd_table.py [--raw=DIR]        DIR defaults to ../../../negative-mass-raw/I350-mac beside the checkout

It reads `logs/*.log` (one per job of ghost_dd.sh, ending in `== tag exit N`) and `counts/results.jsonl` (CLD's `count` records)
and prints one line per criterion and state. It exits 0 when every tier-1 criterion that has data passes and each declared mutation
fails its check; a criterion with no data is printed as `not run` and does not fail the exit status (tier 2 runs as time allows).
"""
import glob
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.abspath(os.path.join(HERE, "..", "..", "..", "negative-mass-raw", "I350-mac"))
for a in sys.argv[1:]:
    if a.startswith("--raw="):
        RAW = a[6:]
MU0 = {4: -0.365120237200696, 5: -0.4430361582119213, 6: -0.5052240827037351, 10: -0.676124203429}
OUT = []
FAILS = []


def say(tag, ok, text):
    line = f"{'PASS' if ok else ('FAIL' if ok is not None else 'n/a ')}  {tag}: {text}"
    if line in OUT:      # the same zero read from the rerun's record (shared cache)
        return
    OUT.append(line)
    if ok is False:
        FAILS.append(tag)


def log(name):
    """the job's log, None if it has not run or has not finished (a log without its closing `== tag exit N` line)"""
    p = os.path.join(RAW, "logs", name + ".log")
    t = open(p).read() if os.path.exists(p) else None
    return t if t is not None and exit_code(t) is not None else None


def exit_code(txt):
    m = re.findall(r"^== \S+ exit (\d+)", txt or "", re.M)
    return int(m[-1]) if m else None


def num(pat, txt, flags=0):
    m = re.search(pat, txt or "", flags)
    return float(m.group(1)) if m else None


def mutation(name, what, expect_fail=True):
    """a mutation job: its log must exist, end with exit 1, and the check's number is returned for the report"""
    t = log(name)
    if t is None:
        say(f"C9 {name}", None, "not run")
        return None
    rc = exit_code(t)
    say(f"C9 {name}", rc == 1, f"{what}: exit {rc} (the check must fail)")
    return t


def main():
    # ---- C0a, C0b: l = 0 against CLD
    t = log("ctl0_D4_M64")
    if t is None:
        say("C0a", None, "not run")
    else:
        n = len(re.findall(r"\| \(p,m\)[^|]*EQUAL", t))
        say("C0a (l = 0 (p,m) = CLD, D = 4 M 64, 4 rates)", n == 4, f"{n} of 4 rates equal bit for bit (exit {exit_code(t)}: the kt = 36 structure spread, amendment A1)")
    t = mutation("ctl0_D4_M64_shift", "CLD's rate moved by 1e-13")
    t = log("ctl0_D4_M48_kt60")
    if t is not None:
        sl = num(r"\(q,y\) / \(p,m\) / det T: ln\|\.\| = \S+ \(spread (\S+?)\)", t)
        sa = num(r"arg mod pi = \S+ \(spread (\S+?)\)", t)
        nd = num(r"det T left out\): ln\|\(q,y\) / \(p,m\)\| spread (\S+)", t)
        say("C0b (q,y)/(p,m) = det T x const, D = 4 M 48 kt 60", sl is not None and sl < 1e-9 and sa < 1e-9,
            f"spread of ln {sl:.1e}, of the phase {sa:.1e}; without det T {nd:.2e}")
    else:
        say("C0b", None, "not run")
    # ---- C0c flat
    for D in (4, 5, 6, 10):
        for l in (1, 2, 3):
            t = log(f"flat_D{D}_l{l}")
            if t is None:
                continue
            w = num(r"^flat: worst relative error (\S+)", t, re.M)
            say(f"C0c (flat r^l, D = {D}, l = {l})", w is not None and w < 1e-25, f"worst {w:.1e}")
    for name, what in (("flat_D4_l1_noL", "noL"), ("flat_D4_l1_signL", "signL"), ("flat_D4_l1_noqrec", "noqrec"),
                       ("flat_D4_l1_noterm", "noterm"), ("flat_D4_l2_signT", "signT l = 2"), ("flat_D4_l3_signT", "signT l = 3")):
        t = mutation(name, what)
        if t:
            w = num(r"^flat: worst relative error (\S+)", t, re.M)
            OUT[-1] += f" (worst {w:.2e})" if w is not None else ""
    # ---- C0d series orders
    for D in (4, 5, 6, 10):
        for l in (1, 2):
            t = log(f"serc_D{D}_l{l}")
            if t is None:
                continue
            w = num(r"^sercheck: worst change (\S+)", t, re.M)
            say(f"C0d (kc + 20, ks + 50, D = {D}, l = {l})", w is not None and w < 1e-10, f"worst change {w:.1e}")
    t = mutation("serc_D4_l1_kc8", "kc = 8")
    # ---- C0e cross-check
    for D in (4, 5, 6, 10):
        for l in (1, 2):
            t = log(f"xchk_D{D}_l{l}")
            if t is None:
                continue
            w = num(r"^worst (\S+) \(limit", t, re.M)
            say(f"C0e (against #36's float64 code, kt 60, D = {D}, l = {l})", w is not None and w < 1e-8, f"worst {w:.1e}")
    for name in ("xchk_D4_l1_noL", "xchk_D4_l1_signL", "xchk_D4_l1_noterm"):
        t = mutation(name, name.split("_l1_")[1])
        if t:
            w = num(r"^worst (\S+) \(limit", t, re.M)
            OUT[-1] += f" (worst {w:.2e})" if w is not None else ""
    # ---- C1 mu_0
    for D, layouts in ((4, ("M64", "M48")), (5, ("M48", "M64")), (6, ("M48", "M64")), (10, ("M48", "M32"))):
        for lay in layouts:
            t = log(f"mu0_D{D}_{lay}")
            if t is None:
                continue
            z = num(r"^zero (\S+) \(width", t, re.M)
            d = num(r"difference (\S+)", t)
            say(f"C1 (mu_0, D = {D}, {lay})", d is not None and abs(d) <= 1e-9, f"{z:.13f}, difference from section 1.3 {d:+.2e}")
    mutation("mu0_D4_M64_signT", "T -> -T at l = 0")
    t = log("mu0_D4_M64_zplant")
    if t is not None:
        d = num(r"difference (\S+)", t)
        say("C1b (planted real zero -0.17)", d is not None and abs(d) <= 1e-9, f"difference {d:+.1e}")
    mutation("mu0_D4_M64_zplant_tol", "the finder's tolerance 1e-3")
    # ---- counts
    recs = {}
    p = os.path.join(RAW, "counts", "results.jsonl")
    if os.path.exists(p):
        for line in open(p):
            r = json.loads(line)
            recs[r["tag"]] = r

    def count(tag, box, plant=""):
        r = recs.get(tag + plant)
        if r is None or box not in r["boxes"]:
            return None
        b = r["boxes"][box]
        return b["winding_g_int"], b["resolved"], b["winding_g"], r["evaluations"]

    TRUTH = {("B0", 0): 2, ("B0", 1): None, ("U0", 0): 1, ("full", 0): 0}
    PB0 = "_plant-0.15+0.5j"
    layouts = {4: ("M64", "M48"), 5: ("M48", "M64"), 6: ("M48", "M64"), 10: ("M48", "M32")}
    for D in (4, 5, 6, 10):
        for l in (0, 1, 2):
            c1 = count(f"cnt_D{D}_{layouts[D][0]}_l{l}", "B0")
            if c1 is None:
                continue
            ok = c1[1] and (l != 0 or c1[0] == 2)
            say(f"C2 (B0 count, l = {l}, D = {D}, {layouts[D][0]})" if l == 0 else f"count (B0, l = {l}, D = {D}, {layouts[D][0]})", ok if l == 0 else c1[1],
                f"{c1[0]} (winding {c1[2]:+.4f}), {'resolved' if c1[1] else 'UNRESOLVED'}, {c1[3]} determinants")
            cp = count(f"cnt_D{D}_{layouts[D][0]}_l{l}", "B0", PB0)
            if cp is not None:
                say(f"C3 (planted pair in B0, l = {l}, D = {D})", cp[1] and cp[0] - c1[0] == 2,
                    f"{c1[0]} -> {cp[0]} (winding {cp[2]:+.4f}), {'resolved' if cp[1] else 'UNRESOLVED'}")
            if len(layouts[D]) > 1:
                c2 = count(f"cnt_D{D}_{layouts[D][1]}_l{l}", "B0")
                if c2 is not None:
                    say(f"C4 (layouts {layouts[D][0]} and {layouts[D][1]}, B0 l = {l}, D = {D})", c2[1] and c2[0] == c1[0],
                        f"{c1[0]} and {c2[0]}")
    # ---- wide boxes (aLL = -2.5), the candidate box (C7), U0 and full
    def rec(tag, prefix=False):
        """the record of a tag, or with prefix the planted record whose key starts tag + "_plant" """
        if prefix:
            return next((recs[k] for k in recs if k.startswith(tag + "_plant")), None)
        return recs.get(tag)

    def cnum(r, box):
        b = r["boxes"][box]
        return b["winding_g_int"], b["resolved"], b["winding_g"], r["evaluations"]

    for D in (4, 5, 6, 10):
        for l in (1, 2):
            got = []
            for lay in layouts[D]:
                r = rec(f"cnt_D{D}_{lay}_wide_l{l}")
                if r is not None:
                    got.append((lay, cnum(r, "B0")))
            if got:
                same = len(got) == 2 and got[0][1][0] == got[1][1][0] and all(g[1][1] for g in got)
                say(f"count (B0 with aLL = -2.5, l = {l}, D = {D}; layouts " + " and ".join(g[0] for g in got) + ")",
                    same if len(got) == 2 else None,
                    " and ".join(f"{g[1][0]} (winding {g[1][2]:+.4f}, {g[1][3]} det.)" for g in got) + ("" if len(got) == 2 else " (one layout)"))
    for l in (1,):
        got = [(lay, cnum(rec(f"cnt_D4_{lay}_cand_l{l}"), "B0")) for lay in ("M64", "M48") if rec(f"cnt_D4_{lay}_cand_l{l}")]
        if got:
            say("C7 (candidate near 0.16 + 0.81 i, D = 4, l = 1: B0 type box (-0.4451, 0.30) x (-omega/2, omega/2); " + " and ".join(g[0] for g in got) + ")",
                len(got) == 2 and all(g[1][1] for g in got) and got[0][1][0] == got[1][1][0],
                " and ".join(f"count {g[1][0]} (winding {g[1][2]:+.4f})" for g in got) + (": absent" if all(g[1][0] == 0 for g in got) else ": PRESENT"))
    for key in sorted(k for k in recs if re.fullmatch(r"cnt_D\d+_M\d+_(U0|U0wide|full)_l\d", k)):
        m = re.fullmatch(r"cnt_D(\d+)_(M\d+)_(U0|U0wide|full)_l(\d)", key)
        D, lay, kind, l = int(m.group(1)), m.group(2), m.group(3), int(m.group(4))
        box = "full" if kind == "full" else "U0"
        r = recs[key]
        if box not in r["boxes"]:
            continue
        c = cnum(r, box)
        truth = {("U0", 0): 1, ("full", 0): 0}.get((box, l)) if kind != "U0wide" else None
        ok = c[1] and (truth is None or c[0] == truth)
        say(f"{'C2' if l == 0 else 'count'} ({kind}, l = {l}, D = {D}, {lay})", ok if truth is not None else (True if c[1] else False),
            f"{c[0]} (winding {c[2]:+.4f}), {'resolved' if c[1] else 'UNRESOLVED'}, {c[3]} determinants" + (f"; expected {truth}" if truth is not None else ""))
        rp = rec(key, prefix=True)
        if rp is not None and box in rp["boxes"]:
            cp = cnum(rp, box)
            say(f"C3 (planted in {kind}, l = {l}, D = {D}, {lay})", cp[1] and cp[0] - c[0] == 2, f"{c[0]} -> {cp[0]} (winding {cp[2]:+.4f}), {'resolved' if cp[1] else 'UNRESOLVED'}")
    for D in (4, 5, 6, 10):
        k1, k2 = (f"cnt_D{D}_{lay}_U0_l1" for lay in layouts[D][:2])
        for l in (1, 2):
            a, b = (recs.get(f"cnt_D{D}_{lay}_U0_l{l}") for lay in layouts[D][:2])
            if a is not None and b is not None and "U0" in a["boxes"] and "U0" in b["boxes"]:
                ca, cb = cnum(a, "U0"), cnum(b, "U0")
                say(f"C4 (layouts {layouts[D][0]} and {layouts[D][1]}, U0 l = {l}, D = {D})", ca[1] and cb[1] and ca[0] == cb[0], f"{ca[0]} and {cb[0]}")
    for D in (4, 5, 6, 10):
        for l in (1, 2):
            lays = sorted((m.group(1) for k in recs for m in [re.fullmatch(rf"cnt_D{D}_(M\d+)_U0wide_l{l}", k)] if m and "U0" in recs[k]["boxes"]),
                          key=lambda m: int(m[1:]))
            if len(lays) < 2:
                continue
            cs = [(lay, cnum(recs[f"cnt_D{D}_{lay}_U0wide_l{l}"], "U0")) for lay in lays]
            same = all(c[1][1] for c in cs) and len({c[1][0] for c in cs}) == 1
            say(f"C4 (layouts {', '.join(lays)}; U0 with aLL = -2.5, l = {l}, D = {D})", same,
                ", ".join(f"{lay}: {c[0]}" for lay, c in cs) + ("" if same else "; the layouts DISAGREE: not a count at this D"))
    # ---- line scans on Im = omega (ghost_dd_line.py): a zero or a pole is a jump of pi in the phase of the raw determinant
    LZ = {}                # (D, l) -> zeros on the line, from the layout-1 scan of the wide U0 box
    for name in sorted(glob.glob(os.path.join(RAW, "logs", "line_D*.log"))):
        n = os.path.basename(name)[:-4]
        t = log(n)
        mD = re.fullmatch(r"line_D(\d+)_(M\d+)_l(\d)(_\w+)?", n)
        if t is None or not mD:
            continue
        D, lay, l = int(mD.group(1)), mD.group(2), int(mD.group(3))
        zs = [(float(a), float(b)) for a, b in re.findall(r"a zero on the line at (\S+) \+ i omega \((\S+)\)", t)]
        mj = re.search(r"^(\d+) jumps of pi: (\d+) at candidate poles \((\d+) on the line in the range\), (\d+) zeros", t, re.M)
        ex = exit_code(t)
        mdr = re.search(r"phase drift (\S+) rad per unit Re \(mod pi\); largest deviation of a step from it (\S+) rad", t)
        info = (f"{mj.group(3)} poles and {mj.group(4)} zeros ({', '.join(f'{z[0]:.10f}' for z in zs) or 'none'}); drift {mdr.group(1)} rad per unit Re, "
                f"largest step deviation {mdr.group(2)} rad") if mj and mdr else "no summary line"
        if n == "line_D4_M64_l0_qy":
            say(f"line scan control ({n}, l = 0, (q,y) form, grid on the zero)", None, f"exit {ex}: the grid point Re = 0 is on the zero of det T, random phase, step test fails (declared; rerun shifted)")
        elif n == "line_D4_M64_l0_pm":
            say(f"C5 line control ({n}: CLD's (p,m) form, l = 0: the pole -0.2277 and no zero)", ex == 0 and mj is not None and mj.group(3) == "1" and mj.group(4) == "0", info)
        elif n == "line_D4_M64_l0_pm_poleshift":
            continue                                     # a mutation, read in the C9 rows below
        elif n == "line_D4_M64_l0_qy_shift":
            say(f"C5 line control ({n}: (q,y) form, l = 0: the pole -0.2277 and the zero of det T at 0 to 1e-9)",
                ex == 0 and mj is not None and mj.group(3) == "1" and mj.group(4) == "1" and abs(zs[0][0]) < 1e-9, info)
        else:
            say(f"line scan ({n}, D = {D}, l = {l}, {lay})", ex == 0 and mj is not None and mj.group(2) == mj.group(3), info)
            suffix = n[len(f"line_D{D}_{lay}_l{l}"):]
            if lay in ("M48", "M64") and ex == 0 and suffix in ("", "_h025") and not (suffix == "" and (D, l) in LZ):
                LZ[(D, l)] = [z[0] for z in zs]      # sorted order of the logs puts the finer scan (_h025) after the base one: it replaces it
    t = log("dev_line_D4_M64_l0_qy_signT")
    if t is not None:
        mj = re.search(r"^(\d+) jumps of pi: (\d+) at candidate poles .*, (\d+) zeros", t, re.M)
        say("C9 line scan, --mutate=signT (dev_line_D4_M64_l0_qy_signT)", None,
            f"exit {exit_code(t)}, {mj.group(2)} pole and {mj.group(3)} zero found as unmutated: the scan is BLIND to signT (jump positions do not depend on the sign of T)" if mj else "no summary")
    t = mutation("line_D4_M64_l0_pm_poleshift", "candidate list moved by +0.3")
    if t is not None:
        mm = re.search(r"poles without a jump: (\[.*\])", t)
        say("C9 line_D4_M64_l0_pm_poleshift reading", mm is not None and "a zero on the line" in t, f"candidate without a jump {mm.group(1) if mm else 'none'}; the unlisted jump read as a zero: {'a zero on the line' in t}")
    a, b = (log(f"line_D4_{lay}_l2") for lay in ("M64", "M48"))
    if a is not None and b is not None:
        ja, jb = (re.findall(r"jump of pi in \(\S+ \S+\): (a zero|the candidate pole)", t) for t in (a, b))
        say("C4 (layouts M64 and M48, line scan l = 2, D = 4)", ja == jb and len(ja) > 0, f"{len(ja)} jumps ({ja.count('a zero')} zero) at both")
    # accounting of the wide U0 counts: count = zeros on the line + an even number off it (a zero and its image under lambda -> conj(lambda) + 2 i omega)
    for key in sorted(k for k in recs if re.fullmatch(r"cnt_D\d+_M\d+_U0wide_l\d", k)):
        m = re.fullmatch(r"cnt_D(\d+)_(M\d+)_U0wide_l(\d)", key)
        D, lay, l = int(m.group(1)), m.group(2), int(m.group(3))
        if "U0" not in recs[key]["boxes"]:
            continue
        c = cnum(recs[key], "U0")
        zl = LZ.get((D, l))
        if zl is None:
            say(f"wide U0 accounting (D = {D}, l = {l}, {lay})", None if c[0] != 0 else True, f"count {c[0]}; line scan not available: {'odd, at least one zero on the line' if c[0] % 2 else 'even'}")
            continue
        left = c[0] - len(zl)
        bad = left < 0 or left % 2 == 1
        say(f"wide U0 accounting (D = {D}, l = {l}, {lay})", False if bad else (None if left > 0 else True),
            f"count {c[0]} = {len(zl)} on the line + {left} off it" + ("" if bad else f" ({left // 2} image pairs, " + ("not located)" if left > 0 else "none)"))
            + ("; parity VIOLATED: off-line zeros come in image pairs" if bad else "; parity ok"))
    # ---- the candidate poles on Im = omega (ghost_dd_poleprobe.py): S = -1 a pole, 0 regular
    for l in (1, 2):
        t = log(f"probe_D4_M64_l{l}")
        if t is None:
            continue
        for m in re.finditer(r"^\s+(pole|regular point[^:]*?) (\S+) \+ i omega: S = (\S+): (.*)$", t, re.M):
            say(f"probe (D = 4, l = {l}, {m.group(1)} {float(m.group(2)):+.4f} + i omega)", None, f"S = {m.group(3)}: {m.group(4)}")
        mc = re.search(r"^controls .*: (ok|FAIL)", t, re.M)
        say(f"probe controls (D = 4, l = {l})", mc is not None and mc.group(1) == "ok", mc.group(0) if mc else "no controls line")
    # ---- located zeros (C5), the same zero at other layouts (C5b) and at kt = 60 (C6)
    zp = os.path.join(RAW, "counts", "zeros.jsonl")
    if os.path.exists(zp):
        for line in open(zp):
            r = json.loads(line)
            pl = [complex(*q) for q in r["plants"]]
            for z in r["zeros"]:
                zc = complex(*z["z"])
                if any(abs(zc - q) < 1e-6 for q in pl):
                    q = min(pl, key=lambda q: abs(zc - q))
                    say(f"C5 control (planted {q}, l = {r['ell']}, D = {r['D']:g}, box {r['box']})", abs(zc - q) < 1e-8 and z["status"] == "converged",
                        f"found {zc.real:+.12f}{zc.imag:+.12f}i, estimate moved by {z['moved']:.1e}")
                else:
                    say(f"C5 (zero, l = {r['ell']}, D = {r['D']:g}, {r['state']}, box {r['box']}{', planted run' if pl else ''})",
                        z["status"] == "converged" and z["inside"] and z["moved"] < 1e-3,
                        f"{zc.real:+.12f}{zc.imag:+.12f}i, {z['status']} in {z['its']}, power-sum estimate moved by {z['moved']:.1e}, inside {z['inside']}")
    POLS = (("pol_D4_M48_l1_U", "layout 2 (M 48)", None), ("pol_D4_M80_l1_U", "layout 3 (M 80)", None),
            ("pol_D4_M64_kt60_l1_U", "kt = 60", 1e-9), ("pol_D4_M48_l1_B", "layout 2 (M 48)", None),
            ("pol_D4_M64_kt60_l1_B", "kt = 60", 1e-9),
            ("pol_D4_M48_l2", "layout 2 (M 48)", None), ("pol_D4_M80_l2", "layout 3 (M 80)", None), ("pol_D4_M64_kt60_l2", "kt = 60", 1e-9),
            ("pol_D5_M64_l2", "layout 2 (M 64)", None), ("pol_D5_M48_kt60_l2", "kt = 60", 1e-9),
            ("pol_D10_M32_l1", "layout 2 (M 32)", None), ("pol_D10_M48_kt60_l1", "kt = 60", 1e-9),
            ("pol_D4_M48_l2_line", "layout 2 (M 48)", None), ("pol_D4_M80_l2_line", "layout 3 (M 80)", None),
            ("pol_D4_M64_kt60_l2_line", "kt = 60", 1e-9),
            ("pol_D5_M48_kt60_l2_line", "kt = 60", 1e-9), ("pol_D5_M48_kt60_l1_line_a", "kt = 60", 1e-9), ("pol_D5_M48_kt60_l1_line_b", "kt = 60", 1e-9),
            ("pol_D6_M48_kt60_l1_line_a", "kt = 60", 1e-9), ("pol_D6_M48_kt60_l1_line_b", "kt = 60", 1e-9), ("pol_D6_M48_kt60_l2_line", "kt = 60", 1e-9),
            ("pol_D10_M48_kt60_l1_line_a", "kt = 60", 1e-9), ("pol_D10_M48_kt60_l1_line_b", "kt = 60", 1e-9), ("pol_D10_M48_kt60_l2_line", "kt = 60", 1e-9))
    WHICH = {"pol_D4_M48_l1_U": "U (l = 1, in U0)", "pol_D4_M80_l1_U": "U (l = 1, in U0)", "pol_D4_M64_kt60_l1_U": "U (l = 1, in U0)",
             "pol_D4_M48_l1_B": "B (l = 1, in B with aLL = -2.5)", "pol_D4_M64_kt60_l1_B": "B (l = 1, in B with aLL = -2.5)",
             "pol_D4_M48_l2_line": "L (l = 2, on Im = omega)", "pol_D4_M80_l2_line": "L (l = 2, on Im = omega)",
             "pol_D4_M64_kt60_l2_line": "L (l = 2, on Im = omega)"}
    for nm in ("pol_D5_M48_kt60_l2_line", "pol_D5_M48_kt60_l1_line_a", "pol_D5_M48_kt60_l1_line_b", "pol_D6_M48_kt60_l1_line_a", "pol_D6_M48_kt60_l1_line_b",
               "pol_D6_M48_kt60_l2_line", "pol_D10_M48_kt60_l1_line_a", "pol_D10_M48_kt60_l1_line_b", "pol_D10_M48_kt60_l2_line"):
        WHICH[nm] = f"L{nm[-1] if nm[-2] == '_' else ''} (l = {nm[nm.index('_l') + 2]}, on Im = omega)"
    for name, what, lim in POLS:
        t = log(name)
        if t is None:
            continue
        mm = re.search(r"polish from \((\S+?)([+-]\S+?)j\): zero (\S+) (\S+)i, (\w+) in (\d+) iterations \(last step (\S+)\), moved (\S+)", t)
        mD = re.match(r"pol_D(\d+)_", name)
        Dn, ln = int(mD.group(1)), re.search(r"_l(\d)", name).group(1)
        if not mm:
            say(f"C5b/C6 ({name})", False, "no polish line")
            continue
        which = WHICH.get(name, f"(l = {ln}, D = {Dn})")
        zz = f"{float(mm.group(3)):+.12f}{float(mm.group(4)):+.12f}i"
        mv = float(mm.group(8))
        if lim is None:
            say(f"C5b (zero {which}, {what}, D = {Dn})", mm.group(5) == "converged", f"{zz}, converged in {mm.group(6)}, differs from layout 1 by {mv:.2e} (an estimator range, not a bound)")
        else:
            say(f"C6 (zero {which}, {what}, D = {Dn})", mm.group(5) == "converged" and mv < lim, f"{zz}, shifted by {mv:.1e} (limit {lim:.0e})")
    # ---- floor
    for name in sorted(glob.glob(os.path.join(RAW, "logs", "floor_*.log"))):
        n = os.path.basename(name)[:-4]
        t = log(n)
        fl = num(r"^floor: (\d+) sign flips", t, re.M)
        dph = [float(v) for v in re.findall(r"max \|d arg\| (\S+),", t)]
        sens = re.findall(r"sensitivity \|d ln\|det\|\|/rel (\S+)", t)
        if "sens" in n:
            say(f"C8 sensitivity ({n})", None, f"sensitivity per unit relative change {', '.join(sens)}")
        else:
            say(f"C8 ({n})", fl == 0 and all(v < 1e-6 for v in dph), f"{fl:.0f} sign flips in all draws; largest phase change {max(dph) if dph else float('nan'):.1e}")
    print("\n".join(OUT))
    print(f"\n{len(FAILS)} FAIL" + (": " + "; ".join(FAILS) if FAILS else ""))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
