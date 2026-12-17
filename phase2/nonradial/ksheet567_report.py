"""#567's tables from the raw folder: the control (s1), the c03 track, the T / C / E jobs at each key and the P4 / P2 verdicts.  Every number in REPORT.md comes
from here.  Reads only; the numbers are files of RAW (runs/, runs554/, done/).

Usage: python ksheet567_report.py [--raw=DIR] [--out=FILE] [--tag=c03]
"""
import glob
import json
import math
import os
import sys

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I567-rpi5"))
OUT = opts.get("out", os.path.join(RAW, "REPORT_tables.md"))
TAG = opts.get("tag", "c03")
T_WINDOW = 3e-4          # 300 * width_scale(eta) with width_scale >= 1e-6 in realaxis554_est.localize: the half-width of T's first sigma scan
BAR_START = 1e-8         # ksheet567.BAR_START, the anchor's distance from the stored root
PLATEAU_OFFSET = None    # set from the passing E star below: R - r_edge of its registered reading
lines = []


def out(s=""):
    lines.append(s)
    print(s)


def load(p):
    return json.load(open(os.path.join(RAW, p)))


def rc(job):
    p = os.path.join(RAW, "done", job + ".rc")
    return int(open(p).read().split()[0]) if os.path.exists(p) else None


def below(r):
    return r["ratio"] < 1.0


def flt(v, f="%.3e"):
    return "-" if v is None else f % v


# ---- control -------------------------------------------------------------------------------------------------------------------------------------------
out("## Control: s1 through #520's crossing")
out()
ctrl = load("runs/ctrl_s1.json")
out("| check | bar | value | verdict |")
out("|---|---|---|---|")
for c in ctrl:
    v = c["value"]
    vs = ", ".join("%.6f" % x for x in v) if isinstance(v, list) else "%.3e" % v
    out(f"| {c['check']} | {c['bar']:g} | {vs} | {c['verdict']} |")
out()
for m in ("offset", "swapab"):
    p = f"runs/ctrl_s1_m_{m}.json"
    if os.path.exists(os.path.join(RAW, p)):
        mc = load(p)
        bad = [c["check"] for c in mc if c["verdict"] != "PASS"]
        out(f"- `--mutate=ctrl_{'offset' if m == 'offset' else 'swap_ab'}`: fires on {', '.join(bad) if bad else 'NOTHING (missed)'}")
out()
t1 = load("runs/track_s1.json")
out("| alpha_0 | a | b | Re s | Im s / (1-w) | class |")
out("|---|---|---|---|---|---|")
for r in sorted(t1["stars"], key=lambda r: -r["alpha"]):
    out(f"| {r['alpha']:.5f} | {r['a']:+.4e} | {r['b']:+.4e} | {r['re_s']:+.4e} | {r['ratio']:.7f} | {r['class']} |")
for b in t1["brackets"]:
    out()
    out(f"Bracket [{b['alpha_lo']:.5f}, {b['alpha_hi']:.5f}], width {b['width']:.1e}: {b['class_hi']} to {b['class_lo']}, flip of `{b['kind']}`, "
        f"Im s/(1-w) {b['hi']['ratio']:.6f} / {b['lo']['ratio']:.6f}; Re s {b['hi']['re_s']:+.3e} / {b['lo']['re_s']:+.3e}.")
out()

# ---- planted checks ------------------------------------------------------------------------------------------------------------------------------------
import re


def mut_table(pat, exits, title):
    out(f"| {title} | exit | failed checks | expected to fire | verdict |")
    out("|---|---|---|---|---|")
    for line in open(os.path.join(RAW, exits)).read().split("\n"):
        if not line.strip():
            continue
        name, code = line.split()
        lg = os.path.join(RAW, "runs", pat.format(name))
        txt = open(lg).read() if os.path.exists(lg) else ""
        m = re.search(r"mutation (\S+): failed (.*); expected to fire (.*): (FIRED|NOT FIRED)", txt)
        if m:
            out(f"| `{name}` | {code} | {m.group(2)} | {m.group(3)} | {m.group(4)} |")
        else:
            out(f"| clean | {code} | - | - | {'PASS' if code == '0' else 'FAIL'} |")


out("## Planted checks (no PDE)")
out()
out("Tracker selftest T1 to T8 (Amendment 4 added T8 and the mutation `no_retry`); `runs/selftest_*_v4.log`:")
out()
if os.path.exists(os.path.join(RAW, "runs/selftest_v4_exits.txt")):
    for o in load("runs/selftest_clean_v4.json"):
        out(f"- {o['id']} (case {o['case']}): {o['verdict']}, value {o['value'] if not isinstance(o['value'], float) else '%.2e' % o['value']}")
    out()
    mut_table("selftest_{}_v4.log", "runs/selftest_v4_exits.txt", "tracker selftest")
    out()
if os.path.exists(os.path.join(RAW, "runs/boxtest_exits.txt")):
    out("Box-count selftest (`ksheet567_box.py selftest`, Amendment 5):")
    out()
    for o in load("runs/boxtest_clean.json"):
        out(f"- {o['id']}: {o['verdict']}, count {o['value']:+.6f} (want {o['want']}, {o['nodes']} nodes)")
    out()
    mut_table("boxtest_{}.log", "runs/boxtest_exits.txt", "box selftest")
    out()

# ---- c03 track ------------------------------------------------------------------------------------------------------------------------------------------
out(f"## {TAG}: the track through the branch point")
out()
tr = load(f"runs/track_{TAG}.json")
for r in tr["stars"]:
    r["_run"] = "track"
ext_p = f"runs/track_{TAG}_ext.json"
anchor = None
if os.path.exists(os.path.join(RAW, ext_p)):      # Amendment 4: the extension re-solves the last star of `track` by the new route, then continues
    ex = load(ext_p)
    anchor = ex["stars"][0]
    for r in ex["stars"][1:]:
        r["_run"] = "ext"
    tr["stars"] = tr["stars"] + ex["stars"][1:]
    tr["brackets"] = tr["brackets"] + ex["brackets"]
    tr["lost_at"], tr["reason"] = ex["lost_at"], ex["reason"]
st = sorted((r for r in tr["stars"] if r.get("ok") and "a" in r), key=lambda r: -r["alpha"])
lostr = [r for r in tr["stars"] if not r.get("ok")]
out("| alpha_0 | a | b | x = a^2 - b^2 | Re s | Im s | Im s / (1-w) | spread | evals | class |")
out("|---|---|---|---|---|---|---|---|---|---|")
for r in st:
    out(f"| {r['alpha']:.5f} | {r['a']:+.3e} | {r['b']:+.3e} | {r['x']:+.3e} | {r['re_s']:+.4e} | {r['im_s']:.7f} | {r['ratio']:.7f} | {r.get('spread', 0.0):.1e} | "
        f"{r.get('nD', '-')} | {r['class']}{' (bisect)' if r.get('refine') else ''} |")
out()
lo = [r for r in st if below(r) and r["class"] in ("growing", "decaying")]
p4_bad = [r for r in lo if r["class"] == "decaying"]
und = [r for r in st if r["class"] == "undetermined"]
sign_flip = any(a["class"] != b["class"] and a["class"] in ("growing", "decaying") and b["class"] in ("growing", "decaying") for a, b in zip(st[:-1], st[1:]))
last = st[-1]
out(f"- Stars: {len(st)} accepted, {len(lo)} below 1-w (all determinate), {len(p4_bad)} decaying below 1-w, {len(und)} undetermined.")
out(f"- Re s over the track: min {min(r['re_s'] for r in st):+.4e}, max {max(r['re_s'] for r in st):+.4e}.")
out(f"- Last accepted star {last['alpha']:.5f}: Im s/(1-w) {last['ratio']:.7f}, Re s {last['re_s']:+.4e}; track stopped: {tr.get('lost_at')} ({tr.get('reason')}).")
if anchor is not None:
    out(f"- Extension anchor {anchor['alpha']:.5f} re-solved by the Amendment 4 route (stage {anchor.get('stage')}, {anchor['nD']} evaluations): |s - stored| = {anchor['d_stored']:.2e} "
        f"(bar {BAR_START:g}): {'PASS' if anchor.get('start_ok') else 'FAIL'}.")
for r in lostr:
    out(f"- Not a star: the attempt at {r['alpha']:.5f} ({'before Amendment 4' if r['_run'] == 'track' else 'extension'}) ended `{r.get('status')}` after {r.get('nD', '-')} "
        "evaluations (its Re s, Im s are the predictor's, not a root).")
out(f"- Class changes between neighboring stars: {'YES' if sign_flip else 'none'}; brackets: {len(tr['brackets'])}.")
x0 = None
for a, b in zip(st[:-1], st[1:]):
    if a["x"] > 0 > b["x"]:
        x0 = a["alpha"] + (b["alpha"] - a["alpha"]) * a["x"] / (a["x"] - b["x"])
        out(f"- x = 0 (a^2 = b^2, the branch point k = 0) between {a['alpha']:.5f} (x {a['x']:+.2e}) and {b['alpha']:.5f} (x {b['x']:+.2e}); linear in alpha_0: {x0:.6f}.")
        out(f"  Re s there: {a['re_s']:+.4e} and {b['re_s']:+.4e} (no sign change at the branch point).")
s1x = [b for b in t1["brackets"]]
if s1x:
    rr = 0.5 * (s1x[0]["hi"]["ratio"] + s1x[0]["lo"]["ratio"])
    out(f"- s1's crossing sat at Im s/(1-w) = {rr:.4f}; c03's last star is at {last['ratio']:.4f} ({'not yet' if last['ratio'] < rr else 'past it'}).")
out()
out("Scores, as registered on #553:")
out()
out(f"- **P4** (c03 below 1.15 has Re s > 0 until Im s reaches 1-w): {'FALSIFIED' if p4_bad else 'SUPPORTED' if lo else 'NOT SCORED'}. "
    f"{len(lo)} determinate stars below 1-w, {len(p4_bad)} with Re s < 0.")
if tr["brackets"]:
    for b in tr["brackets"]:
        rh, rl = b["hi"]["ratio"], b["lo"]["ratio"]
        out(f"- **P2** (a sign change occurs only at or above 1-w): bracket [{b['alpha_lo']:.5f}, {b['alpha_hi']:.5f}], ratios {rh:.6f} / {rl:.6f}: "
            + ("consistent (both ends above 1-w)" if rh > 1 and rl > 1 else "FALSIFIED (both ends below 1-w)" if rh < 1 and rl < 1 else "straddles 1-w"))
else:
    out(f"- **P2** (a sign change occurs only at or above 1-w): not tested. No sign change down to Im s/(1-w) = {last['ratio']:.4f}; "
        "P2 forbids a change below 1-w and none occurred there.")
out()

# ---- bracket and boxes ---------------------------------------------------------------------------------------------------------------------------------
if tr["brackets"]:
    out("## The sign change: bracket and box counts")
    out()
    out("| end | alpha_0 | class | a | b | x = a^2 - b^2 | eta = 2 a b | Re s | Im s/(1-w) |")
    out("|---|---|---|---|---|---|---|---|---|")
    for b in tr["brackets"]:
        for end, al, cl in (("hi", b["alpha_hi"], b["class_hi"]), ("lo", b["alpha_lo"], b["class_lo"])):
            e = b[end]
            out(f"| {end} | {al:.5f} | {cl} | {e['a']:+.4e} | {e['b']:.6f} | {e['x']:+.4e} | {e['eta']:+.4e} | {e['re_s']:+.4e} | {e['ratio']:.6f} |")
    out()
    out(f"Kind of the change: flip of `{tr['brackets'][0]['kind']}` (a = Re k) at b > 0, bracket width {tr['brackets'][0]['width']:.1e}.")
    out()
    bx = []
    for b in tr["brackets"]:
        for al in (b["alpha_hi"], b["alpha_lo"]):
            f = os.path.join(RAW, "runs", f"box_{TAG}_{al:.5f}.json")
            if os.path.exists(f):
                bx.append(json.load(open(f)))
    if bx:
        out("Box counts (Amendment 5): winding number of D on the boundary of the square |Re k - Re k_root|, |Im k - Im k_root| <= H about the root of the star (zeros minus poles inside).")
        out()
        out("| alpha_0 | count | nodes | max phase step (bar pi/3 = 1.0472) | passes | \\|D\\| on the ring | resolved | seconds |")
        out("|---|---|---|---|---|---|---|---|")
        good = True
        for r in bx:
            res = abs(r["count"] - round(r["count"])) <= 1e-6 and r["max_step"] <= math.pi / 3 + 1e-9
            good &= res and round(r["count"]) == 1
            out(f"| {r['alpha']:.5f} | {r['count']:+.6f} | {r['n']} | {r['max_step']:.4f} | {r['passes']} | {r['dmin']:.2e} .. {r['dmax']:.2e} | {'yes' if res else 'NO'} | {r['seconds']:.0f} |")
        out()
        out(f"- **B1** (count 1 at both ends, resolved): {'PASS' if good and len(bx) == 2 else 'FAIL'}. H = {bx[0]['H']:g}. The count is zeros minus poles: it excludes no zero-pole pair, "
            "and it says that no zero enters or leaves net across the sign change.")
    out()

# ---- per-key jobs --------------------------------------------------------------------------------------------------------------------------------------
out("## T, C and E at each key")
out()
keys = load("runs/keys_k567.json")
if os.path.exists(os.path.join(RAW, "runs/keys_k567_ext.json")):
    for k, v in load("runs/keys_k567_ext.json").items():
        keys.setdefault(k, v)
out("T: #554's delay sign (#501 code). Its first scan reaches sigma_root + %.0e, so it runs only where 1-w - Im s > %.0e (`gap`)." % (T_WINDOW, T_WINDOW))
out()
out("| alpha_0 | Im s/(1-w) | gap = 1-w-Im s | T exit | T eta | T spread | tau | T class | C (R1) | E exit | E E1 ratio | E settled |")
out("|---|---|---|---|---|---|---|---|---|---|---|---|")
Ek = {}
for k in sorted(keys, key=lambda k: -keys[k]["alpha"]):
    v = keys[k]
    al = f"{v['alpha']:.5f}"
    altag = f"{v['alpha']:g}"
    om1 = v["s"][1] / v["ratio"]
    gap = om1 - v["s"][1]
    trc = rc(f"T_{k}")
    tfile = os.path.join(RAW, "runs554", f"res_T_a{altag}_{TAG}.json")
    teta = tsp = tau = tcls = None
    if trc == 0 and os.path.exists(tfile):
        r = load(f"runs554/res_T_a{altag}_{TAG}.json")["res"]
        teta, tsp, tau = r["eta"], r["spread"], (r["delay"]["sign"] if r["delay"]["valid"] else 0)
        tcls = "growing" if teta < 0 and tau == -1 and abs(teta) > 3 * tsp else "decaying" if teta > 0 and tau == 1 and abs(teta) > 3 * tsp else "undetermined"
    crc, erc = rc(f"C_{k}"), rc(f"E_{k}")
    cs = "-" if crc is None else "PASS" if crc == 0 else f"exit {crc}"
    ej = os.path.join(RAW, "runs", f"E_{k}.json")
    eratio = esettled = None
    if os.path.exists(ej):
        e = load(f"runs/E_{k}.json")
        eratio = e["ratio"]
        esettled = e["E_spread_rel"]
        Ek[k] = e
    out(f"| {al} | {v['ratio']:.7f} | {gap:+.2e} | {'-' if trc is None else trc} | {flt(teta)} | {flt(tsp)} | {'-' if tau is None else tau} | {tcls or '-'} | {cs} | "
        f"{'-' if erc is None else erc} | {flt(eratio, '%.4f')} | {flt(esettled)} |")
out()
out("Exit codes: T 0 ran, 2 crash. C 0 pass, 1 fail. E 0 pass, 1 declared fail, 2 crash, 4 blocked (C did not pass).")
out()

# ---- can E be read -------------------------------------------------------------------------------------------------------------------------------------
rfar = None
for f in sorted(glob.glob(os.path.join(RAW, "runs554", f"res_T_*_{TAG}.json"))):
    rfar = json.load(open(f))["rfar"]
    break
out("Reach of the registered E reading: R_E = r_edge + max(12, ln(1e3)/(2 kappa)), kappa = sqrt(1 - (w + Im s)^2), against rfar = %s of the snapshots; "
    "the job needs R_E - 3 <= rend <= rfar." % rfar)
out()
out("| alpha_0 | kappa | R_E needed | fits rfar |")
out("|---|---|---|---|")
for k in sorted(keys, key=lambda k: -keys[k]["alpha"]):
    v = keys[k]
    if not v["below"] or not os.path.exists(os.path.join(RAW, "runs", f"R1_{k}.json")):
        continue
    om1 = v["s"][1] / v["ratio"]
    kap = math.sqrt(1 - (1 - om1 + v["s"][1]) ** 2)
    re_ = load(f"runs/R1_{k}.json")["r_edge"]
    need = re_ + max(12.0, math.log(1e3) / (2 * kap))
    out(f"| {v['alpha']:.5f} | {kap:.4f} | {need:.1f} | {'yes' if rfar and need - 3 <= rfar else 'no'} |")
out()

# ---- E detail -----------------------------------------------------------------------------------------------------------------------------------------
if Ek:
    out("E at the stars where it ran: the registered reading R_E = r_edge + max(12, ln(1e3)/(2 kappa)) and its checks.")
    out()
    out("| alpha_0 | kappa | r_edge | R_E | rend | E at R_E | R0 | R0 rows 5, 6 | E1 ratio | settled |")
    out("|---|---|---|---|---|---|---|---|---|---|")
    ref = None
    for k in sorted(Ek, key=lambda k: -keys[k]["alpha"]):
        e = Ek[k]
        r56 = e["R0_rows"][4:6]
        out(f"| {keys[k]['alpha']:.5f} | {e['kappa_tail']:.4f} | {e['r_edge']:.2f} | {e['R_E']:.2f} | {e['rend']:.2f} | {e['E']['E']:+.4e} | {e['R0']:.1e} | "
            f"{r56[0]:.1e}, {r56[1]:.1e} | {e['ratio']:.4f} | {e['E_spread_rel']:.1e} |")
        if e["ok_checks"] and ref is None:
            ref = e
    out()
    if ref is not None:
        try:
            import numpy as np
            off = ref["R_E"] - ref["r_edge"]
            out(f"Post hoc, not registered, not scored: E read at r_edge + {off:.2f} (the offset the passing star used) from the stored cumulative E(r), "
                "and the golden-rule ratio rescaled to it (ratio x E_R_E / E_plateau).")
            out()
            out("| alpha_0 | R | E(R) | E(R_E) | ratio at R |")
            out("|---|---|---|---|---|")
            for k in sorted(Ek, key=lambda k: -keys[k]["alpha"]):
                e = Ek[k]
                z = np.load(os.path.join(RAW, "runs", f"E_{k}.npz"))
                R = e["r_edge"] + off
                i = int(np.argmin(np.abs(z["edges"] - R)))
                out(f"| {keys[k]['alpha']:.5f} | {z['edges'][i]:.1f} | {z['E'][i]:+.4e} | {e['E']['E']:+.4e} | {e['ratio'] * e['E']['E'] / z['E'][i]:.4f} |")
            out()
        except ImportError:
            out("(numpy missing: post hoc plateau table skipped)")

open(OUT, "w").write("\n".join(lines) + "\n")
print(f"wrote {OUT}")
