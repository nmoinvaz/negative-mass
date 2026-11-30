#!/usr/bin/env python3
"""The checks of issue #485 (README sections 5, 6 of negative-mass-raw/I485-mac) read from the raw folder's logs and records.

    python3 ghost_dd_m48_table.py [--raw=DIR] [--i350=DIR] [--i486=DIR] [--mutate=NAME]

Prints one row per check (id, item, value, bar, verdict) and exits 1 if a row fails. Predicted failures (C1R, ZR) are rows that fail by design of the
declaration; the README lists them. --mutate: cr_m64 (CR compares with M 64's values), refshift (K1's M 80 references moved by 1e-6),
swap32 (W2 compares with M 32's stored counts), kt35 (W0 reads the kt 35 determinant).
"""
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
RAW = opts.get("raw", os.path.join(os.path.dirname(ROOT), "negative-mass-raw", "I485-mac"))
I350 = opts.get("i350", os.path.join(os.path.dirname(RAW), "I350-mac"))
MUT = opts.get("mutate")
MU0_13 = -0.365120237200696       # wormhole_next.md section 1.3
START = {"l1_U": (-0.371265760050, 1.414697757800), "l1_B": (-2.398026579562, 0.445420020347), "l2": (-0.640689550604, 0.863581773322),
         "l2_line": (-2.1159374776091, 1.8236169217554)}      # #350's table, M 64
REF = {("D6", 1): 4, ("D6", 2): 3, ("D10", 1): 2, ("D10", 2): 3}      # M 32 and M 64 wide U0 counts (#350, kt 36)
N48 = {("D6", 1): 6, ("D6", 2): 5, ("D10", 1): 3, ("D10", 2): 4}      # #350's M 48
rows, bad = [], [0]


def row(cid, item, value, bar, ok, note=""):
    v = "n/a" if ok is None else ("PASS" if ok else "FAIL")
    if ok is False:
        bad[0] += 1
    rows.append((cid, item, value, bar, v, note))


def read(path):
    return open(path).read() if os.path.exists(path) else None


def jsonl(path):
    return [json.loads(x) for x in open(path)] if os.path.exists(path) else []


def count_of(log):
    """the winding N of box U0 in a count log (last record), or None"""
    t = read(log)
    if t is None:
        return None
    m = re.findall(r"box U0 .*winding of g \+?(-?[\d.]+) -> (-?\d+)", t)
    return int(m[-1][1]) if m else None


def zero_of(log):
    t = read(log)
    m = re.findall(r"^zero (-?[\d.]+) \(width", t or "", re.M)
    return float(m[-1]) if m else None


def delta_of(log):
    m = re.findall(r"Delta ([\d.]+) omega", read(log) or "")
    return float(m[-1]) if m else None


def polish_rec(path, tag):
    r = [x for x in jsonl(path) if x["tag"] == tag]
    return complex(*r[-1]["zero"]) if r else None


L = os.path.join(RAW, "logs")
C = os.path.join(RAW, "counts")
# --- S1: the rebuilds equal the native M 48
for tag in ("D4_from64", "D4_from80", "D6_from64", "D6_from32", "D10_from64", "D10_from32"):
    recs = [x for x in jsonl(os.path.join(RAW, "states", tag, "rebuild.jsonl")) if x.get("ref") and not x.get("mutate")]
    if recs:
        r = recs[-1]
        row("S1", f"rebuild {tag}", f"|dDelta| {r['dDelta']:.1e}, max|dz| {r['dz']:.1e}, |F| {r['F']:.1e}", "1e-14 x scale", r["equal"] and r["F"] <= 1e-20)
    else:
        row("S1", f"rebuild {tag}", "not run", "", None)
# --- D = 4
mu0_r = zero_of(os.path.join(L, "mu0_D4_R48a.log"))
if mu0_r is not None:
    row("C1R", "mu_0 on the rebuilt M 48 against section 1.3", f"{mu0_r:.13f}, difference {mu0_r - MU0_13:+.2e}", "1e-9", abs(mu0_r - MU0_13) <= 1e-9, "predicted FAIL")
p350 = os.path.join(I350, "counts", "polish.jsonl")
nat = {"l1_U": polish_rec(p350, "pol_D4_M48_l1_U"), "l1_B": polish_rec(p350, "pol_D4_M48_l1_B"), "l2": polish_rec(p350, "pol_D4_M48_l2"),
       "l2_line": polish_rec(p350, "pol_D4_M48_l2_line")}
m64 = {"l1_U": polish_rec(p350, "pol_D4_M64_kt60_l1_U"), "l1_B": polish_rec(p350, "pol_D4_M64_kt60_l1_B"), "l2": polish_rec(p350, "pol_D4_M64_kt60_l2"),
       "l2_line": polish_rec(p350, "pol_D4_M64_kt60_l2_line")}
m80 = {"l1_U": polish_rec(p350, "pol_D4_M80_l1_U"), "l2": polish_rec(p350, "pol_D4_M80_l2"), "l2_line": polish_rec(p350, "pol_D4_M80_l2_line")}
r48 = {k: polish_rec(os.path.join(C, "polish.jsonl"), f"pol_D4_R48a_{k}") for k in START}
for k in START:
    if r48[k] is None:
        row("ZR", f"D = 4 zero {k} on the rebuilt M 48", "not run", "", None)
        continue
    s = complex(*START[k])
    d = abs(r48[k] - s)
    row("ZR", f"D = 4 zero {k} against M 64's", f"{d:.2e} ({r48[k]:.12f})", "1e-9", d <= 1e-9, "predicted FAIL")
    ref = m64[k] if MUT == "cr_m64" else nat[k]
    dn = abs(r48[k] - ref)
    row("CR", f"D = 4 zero {k}: rebuilt equals native M 48" + (" [mutation: M 64]" if MUT == "cr_m64" else ""), f"{dn:.2e}", "1e-10", dn <= 1e-10)
mu0_n = zero_of(os.path.join(I350, "logs", "mu0_D4_M48.log"))
if mu0_r is not None and mu0_n is not None:
    ref = zero_of(os.path.join(I350, "logs", "mu0_D4_M64.log")) if MUT == "cr_m64" else mu0_n
    row("CR", "mu_0: rebuilt equals native M 48" + (" [mutation: M 64]" if MUT == "cr_m64" else ""), f"{abs(mu0_r - ref):.2e}", "1e-10", abs(mu0_r - ref) <= 1e-10)
# K1: rho_Q = |Q(48) - Q(80)| / |Q(64) - Q(80)| over Delta, mu_0 and the zeros that have an M 80 value
sh = 1e-6 if MUT == "refshift" else 0.0
d48 = None
rb = jsonl(os.path.join(RAW, "states", "D4_from64", "rebuild.jsonl"))
if rb:
    d48 = rb[-1]["Delta"]
d64 = delta_of(os.path.join(I350, "logs", "mu0_D4_M64.log"))
d80 = delta_of(os.path.join(I350, "logs", "diag_mu0_D4_M80_qy.log"))
mu64, mu80 = zero_of(os.path.join(I350, "logs", "mu0_D4_M64.log")), zero_of(os.path.join(I350, "logs", "diag_mu0_D4_M80_qy.log"))
Q = []
if d48 is not None and d64 and d80:
    Q.append(("Delta", abs(d48 - d80 - sh), abs(d64 - d80 - sh)))
if mu0_r is not None and mu64 and mu80:
    Q.append(("mu_0", abs(mu0_r - mu80 - sh), abs(mu64 - mu80 - sh)))
for k in ("l1_U", "l2", "l2_line"):
    if r48.get(k) is not None and m64[k] is not None and m80.get(k) is not None:
        Q.append((f"zero {k}", abs(r48[k] - m80[k] - sh), abs(m64[k] - m80[k] - sh)))
for name, a, b in Q:
    rho = a / b if b else float("inf")
    row("K1", f"rho = |Q(48) - Q(80)| / |Q(64) - Q(80)|, Q = {name}" + (" [mutation: M 80 + 1e-6]" if sh else ""), f"{rho:.0f}", "[50, 500]", 50 <= rho <= 500)
# K2: the blind law at M 32
rb32 = jsonl(os.path.join(RAW, "states", "D4_M32_from64", "rebuild.jsonl"))
mu32 = zero_of(os.path.join(L, "mu0_D4_M32.log"))
if rb32 and d80:
    dd = abs(rb32[-1]["Delta"] - d80)
    row("K2", "|Delta(32) - Delta(80)|", f"{dd:.2e}", "[1e-5, 1e-4]", 1e-5 <= dd <= 1e-4, "blind")
else:
    row("K2", "|Delta(32) - Delta(80)|", "not run (the M 32 state was not built)", "", None)
if mu32 is not None and mu80:
    dm = abs(mu32 - mu80)
    row("K2", "|mu_0(32) - mu_0(80)|", f"{dm:.2e}", "[1.5e-6, 1.5e-5]", 1.5e-6 <= dm <= 1.5e-5, "blind")
# --- W0
w0 = read(os.path.join(L, "dev_repro_D6_M48_l1.log"))
if w0:
    m = re.findall(r"ln\|det\| (-?[\d.]+) arg", w0)
    if m:
        row("W0", "build reproduces #350's ln|det| at (1.0, 0)", f"{float(m[-1]):.12f} against -380.420604406350", "1e-10", abs(float(m[-1]) + 380.42060440635) <= 1e-10)
if MUT == "kt35":
    w = read(os.path.join(L, "dev_repro_kt35.log"))
    m = re.findall(r"ln\|det\| (-?[\d.]+) arg", w or "")
    if m:
        row("W0", "[mutation kt 35] ln|det| at (1.0, 0)", f"{float(m[-1]):.12f}", "1e-10", abs(float(m[-1]) + 380.42060440635) <= 1e-10)
# --- counts: W1 planted +2, W2 kt 36, W3 kt 60, W4 M 32 kt 60
for D in ("D10", "D6"):
    for l in (1, 2):
        for kind, tagfmt, kt in (("R48a kt 36", "m48_{D}_R48a_kt36_l{l}", 36), ("R48a kt 60", "m48_{D}_R48a_kt60_l{l}", 60), ("M 32 kt 60", "m48_{D}_M32_kt60_l{l}", 60),
                                 ("N48 kt 60", "m48_{D}_N48_kt60_l{l}", 60), ("R48b kt 36", "m48_{D}_R48b_kt36_l{l}", 36)):
            tag = tagfmt.format(D=D, l=l)
            n, npl = count_of(os.path.join(L, tag + ".log")), count_of(os.path.join(L, tag + "_plant.log"))
            if n is None and npl is None:
                continue
            if n is not None and npl is not None:
                row("W1", f"planted pair, {D} l = {l}, {kind}", f"N {n}, planted {npl}", "N + 2", npl == n + 2)
            if n is None:
                continue
            ref = REF[(D, l)]
            if kind == "R48a kt 36":
                exp = REF[(D, l)] if MUT == "swap32" else N48[(D, l)]
                row("W2", f"count {D} l = {l}, rebuilt M 48 (route a, plan C), kt 36" + (" [mutation: M 32's count]" if MUT == "swap32" else ""), f"N {n}", f"{exp} (#350's M 48)", n == exp, "predicted PASS (wrong: section 5a)")
            elif kind == "R48a kt 60":
                row("W3b", f"count {D} l = {l}, rebuilt M 48 (route a, plan C), kt 60", f"N {n}", f"{ref} (M 32 and M 64)", n == ref, "H_plan predicts PASS")
            elif kind == "N48 kt 60":
                row("W3a", f"count {D} l = {l}, native M 48 (plan A), kt 60", f"N {n}", f"{ref} (M 32 and M 64)", n == ref, "H_plan predicts PASS")
            elif kind == "R48b kt 36":
                row("W5", f"count {D} l = {l}, rebuilt M 48 (route b, plan D), kt 36", f"N {n}", f"no bar (reference {ref}, #350 native {N48[(D, l)]})", None, "third plan sample")
            else:
                row("W4", f"count {D} l = {l}, M 32, kt 60", f"N {n}", f"{ref} (its kt 36 count)", n == ref)
# --- D = 5, M 32 rebuilt from the M 64 state (queue E): W6 planted, W7 the plain count at kt 36 (#486's M 32 state of another plan: 5)
n5, p5 = count_of(os.path.join(L, "m48_D5_R32_kt36_l1.log")), count_of(os.path.join(L, "m48_D5_R32_kt36_l1_plant.log"))
rb5 = jsonl(os.path.join(RAW, "states", "D5_M32_from64", "rebuild.jsonl"))
if rb5:
    r = rb5[-1]
    row("S1d5", "rebuilt D = 5 M 32 equals #486's M 32 state", f"|dDelta| {r['dDelta']:.1e}, max|dz| {r['dz']:.1e}", "1e-14 x scale", r["equal"])
if n5 is not None and p5 is not None:
    row("W6", "planted pair, D5 l = 1, rebuilt M 32 kt 36", f"N {n5}, planted {p5}", "N + 2", p5 == n5 + 2)
if n5 is not None:
    row("W7", "count D5 l = 1, rebuilt M 32 (plan of the M 64 state), kt 36", f"N {n5}", "4 (#486's M 32 state: 5; M 48, M 64: 4)", n5 == 4, "not predicted")
# --- L1, E1, E2 (records of the locator)
for rec in jsonl(os.path.join(C, "pairs.jsonl")):
    if rec.get("tag", "").startswith("m48loc") or rec.get("tag", "").startswith("m48ext"):
        ck = rec["checks"]
        failed = [c[0] for c in ck if not c[1]]
        pl = "planted " if rec.get("plants") else ""
        row("L", f"{pl}{rec['tag']} kt {rec['kt']}: N {rec['N']}, {len(rec['zeros'])} zeros", ", ".join(f"{c[0].split()[0]}" for c in ck if c[1]) or "-",
            "P1-P8", not failed, ("fails: " + ", ".join(failed)) if failed else "")
w = max(len(r[1]) for r in rows) if rows else 10
for r in rows:
    print(f"| {r[0]:<4} | {r[1]:<{w}} | {r[2]} | {r[3]} | {r[4]} |" + (f" {r[5]}" if r[5] else ""))
print(f"{len(rows)} rows, {sum(1 for r in rows if r[4] == 'PASS')} PASS, {bad[0]} FAIL, {sum(1 for r in rows if r[4] == 'n/a')} n/a")
sys.exit(1 if bad[0] else 0)
