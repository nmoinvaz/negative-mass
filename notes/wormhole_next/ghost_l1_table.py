#!/usr/bin/env python3
"""Tables and criteria of the runs of record of issue #36 (RAW/README.md section 4), from the logs of `ghost_l1.sh`.

    python3 ghost_l1_table.py [--raw=DIR] [--mutate=ref|plant|window]

Reads RAW/logs (default: ../../../negative-mass-raw/I36-mac). Prints the l = 0 control, the real-axis windows, the B0 counts
and the verdict per D and l by the declared resolution rule. Exit 1 if a declared criterion other than C1 fails (C1 is
declared to be reported met or not met). Mutations, each of which must make its criterion fire:
  ref     the section 1.3 reference of D = 4 shifted by 1e-6 (C1 must fail at D = 4)
  plant   a planted log replaced by its plain log (C3 must fail)
  window  the xm = 0.55 scans replaced by their sign-flipped copy (the window must collapse to nothing)
"""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
RAW = opts.get("raw", os.path.join(HERE, "..", "..", "..", "negative-mass-raw", "I36-mac"))
LOG = os.path.join(RAW, "logs")
MUT = opts.get("mutate")
REF = {4: -0.365120237200696, 5: -0.4430361582119213, 6: -0.5052240827037351}  # wormhole_next.md section 1.3
if MUT == "ref":
    REF[4] += 1e-6
DS = (4, 5, 6)
STATE = {4: "lowDn_D4.0000_M64", 5: "down_D5.0000", 6: "down_D6.0000"}
fails = []


def lines(tag):
    p = os.path.join(LOG, tag + ".log")
    return open(p).read().splitlines() if os.path.exists(p) else []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        fails.append(msg)


# C0, C0m
print("== C0: standing checks (ghost_l1_check.py)")
for D in DS:
    L = lines(f"chk_D{D}")
    check(bool(L) and L[-1].startswith(f"== chk_D{D} exit 0") and any("all checks pass" in x for x in L), f"C0 D = {D}: all checks pass")
for m, what in (("noL", "F"), ("signT", "B"), ("noterm", "S")):
    L = lines(f"chk_D4_{m}")
    fired = [x for x in L if x.startswith(what) and x.rstrip().endswith("FAIL")] or [x for x in L if x.startswith("S") and "FAIL" in x]
    check(bool(L) and "exit 1 (expected)" in L[-1] and bool(fired), f"C0m mutation {m}: check {what} fails ({len(fired)} line(s))")

# C1
print("\n== C1: l = 0 real zero against section 1.3 (xm = 0.45, 0.5, 0.55; kf = 21, K = 48)")
E = {}
C1 = {}
for D in DS:
    z = []
    for xm in ("0.45", "0.5", "0.55"):
        for x in lines(f"ctl_D{D}_xm{xm}"):
            m = re.match(r"zero (\S+) fit residual (\S+)", x)
            if m:
                z.append(float(m.group(1)))
    if len(z) == 3:
        d = [v - REF[D] for v in z]
        spread = max(z) - min(z)
        E[D] = max(max(abs(v) for v in d), spread)
        C1[D] = max(abs(v) for v in d) <= 1e-9
        print(f"D = {D}: zeros {' '.join(f'{v:.12f}' for v in z)}; against {REF[D]:.12f}: differences "
              f"{' '.join(f'{v:+.1e}' for v in d)}; spread over xm {spread:.1e}; E(D) = {E[D]:.1e}; C1 {'MET' if C1[D] else 'NOT MET'} (1e-9)")
    else:
        E[D] = float("inf")
        C1[D] = False
        print(f"D = {D}: control not complete ({len(z)} of 3)")
if MUT == "ref":
    check(not C1[4], "ref mutation: C1 fires at D = 4")


# scans: reliable window
def scan(D, l, xm):
    out = {}
    for x in lines(f"scan_D{D}_l{l}_xm{xm}"):
        m = re.match(r"\s+(-?\d+\.\d+) ln\|det\| \S+ sign ([+-]1)", x)
        if m:
            out[round(float(m.group(1)), 3)] = int(m.group(2))
    return out


print("\n== C5 windows: real-axis scans of l = 1, 2 (sign of Re det at xm = 0.5 step 0.05, 0.45 and 0.55 step 0.1)")
WIN = {}
for D in DS:
    for l in (1, 2):
        a, b, c = scan(D, l, "0.5"), scan(D, l, "0.45"), scan(D, l, "0.55")
        if MUT == "window":
            c = {k: -v for k, v in c.items()}
        edge = None
        k = -0.1
        while k >= -3.0 - 1e-9:
            kk = round(k, 3)
            if kk in a and kk in b and kk in c and a[kk] == b[kk] == c[kk]:
                edge = kk
                k -= 0.1
            else:
                break
        win = [kk for kk in sorted(a) if edge is not None and kk >= edge]
        flips = [(x, y) for x, y in zip(win, win[1:]) if a[x] != a[y]]
        WIN[(D, l)] = (edge, flips, len(a))
        print(f"D = {D} l = {l}: {len(a)} points at xm 0.5; window [{'none' if edge is None else f'{edge:+.1f}'}, -0.1]; "
              f"sign changes inside: {flips if flips else 'none'}")
if MUT == "window":
    check(all(WIN[k][0] is None or WIN[k][0] > -0.5 for k in WIN), "window mutation: the windows collapse")


# counts
def b0(tag):
    L = [x for x in lines(tag) if x.startswith("  box B0")]
    if not L:
        return None
    m = re.search(r"winding of g (\S+) -> (-?\d+);", L[-1])
    return (int(m.group(2)), "UNRESOLVED" not in L[-1])


print("\n== C2, C3, C5: B0 windings (kf = 21 unless stated)")
CNT = {}
for D in DS:
    for l in (0, 1, 2):
        plain = b0(f"cnt_D{D}_l{l}_kf21")
        pl = b0(f"cnt_D{D}_l{l}_kf21_plant") if l else None
        if MUT == "plant" and l and plain is not None:
            pl = plain
        k41 = b0(f"cnt_D{D}_l{l}_kf41") if D == 4 and l else None
        CNT[(D, l)] = (plain, pl, k41)
        s = f"D = {D} l = {l}: B0 winding {plain}"
        if l:
            s += f"; planted {pl}"
        if k41:
            s += f"; kf = 41 {k41}"
        print(s)
for D in DS:
    p = CNT[(D, 0)][0]
    check(p is not None and p == (2, True), f"C2 D = {D}: l = 0 B0 winding 2, resolved (is {p})")
    for l in (1, 2):
        plain, pl, k41 = CNT[(D, l)]
        check(plain is not None and plain[1], f"C5 D = {D} l = {l}: plain count resolved")
        check(plain is not None and pl is not None and pl[0] - plain[0] == 2 and pl[1], f"C3 D = {D} l = {l}: planted pair counted +2 ({plain} -> {pl})")
        if D == 4:
            check(k41 is not None and k41[1] and plain is not None and k41[0] == plain[0], f"C5 D = 4 l = {l}: kf = 41 gives the same winding ({k41} against {plain})")

# verdict
print("\n== Verdict by the declared resolution rule (margin: aLL = mu_0 - 0.08, 10 E(D) must stay below it)")
for D in DS:
    for l in (1, 2):
        plain, pl, k41 = CNT[(D, l)]
        edge, flips, _ = WIN[(D, l)]
        ok_b = plain is not None and plain[1] and plain[0] == 0
        ok_r = edge is not None and not flips
        ok_c = plain is not None and pl is not None and pl[0] - plain[0] == 2 and CNT[(D, 0)][0] == (2, True)
        ok_k = (D != 4) or (k41 is not None and k41[0] == plain[0])
        marg = 0.08 > 10 * E[D]
        if ok_b and ok_r and ok_c and ok_k and marg:
            v = f"CONFIRMED in B0 (|Im| < omega/2, Re in (mu_0 - 0.08, aL)) and on the real axis down to {edge:+.1f}"
        elif plain is not None and plain[1] and plain[0] > 0:
            v = f"NOT RESOLVED: B0 holds {plain[0]} zero(s) of l = {l}; their location is not established in f64"
        else:
            v = "NOT RESOLVED"
        print(f"D = {D} l = {l}: {v}")
print(f"\n{len(fails)} criterion failure(s) other than C1" if fails else "\nall declared criteria other than C1 pass")
sys.exit(1 if fails else 0)
