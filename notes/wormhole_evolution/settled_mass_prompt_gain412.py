#!/usr/bin/env python3
"""Recompute #382's h = 0.005 start-gain fit at B = 0.175 (#412): why #382's slope (-0.9255) and #395's (-0.9435) differ.

    python3 settled_mass_prompt_gain412.py planted [--mutate=NAME]                    synthetic laws through the same functions (ZP1 to ZP3)
    python3 settled_mass_prompt_gain412.py analyze --raw=ROOT [--noplanted] [--mutate=NAME] [--hs=0.005,0.01]

Stored records only: ROOT/I382-mac/points and ROOT/I395-mac/points (read only), the ET-edge brackets of both folders. Nothing is re-evolved.
The start of the second trapped run of a record is stretches[1][0] (#381's reader, as in #382's `es_rows` and #395's `start2`).
Rules and bars are in the raw README (I412-mac), written before the checks on the records were run.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_edge as E                      # noqa: E402  (imports #382's fate, #381's late: read only)

np = E.np
pf = E.pf
MUT = None
RAW = os.path.expanduser("~/Source/negative-mass-raw")
B0 = 0.175
HS = (0.005, 0.01)
LN100 = math.log(100.0)
WIN_LO = 2.0                                              # bracket widths (#382's ES_MIN)
WIN_HI = 2e-6                                             # Z3, Z4: absolute upper limit of the distance; #382's es_rows has 1e-4 A (5e-6)
BAR_S = 0.01                                              # the brief: reconcile s to 0.01
BAR_GAIN = BAR_S * LN100                                  # = 0.0461: the same bar on the gain over two decades
REPR = dict(s382=dict(a=-0.9255, b=-0.943), rms382=dict(a=0.017, b=0.024), n382=dict(a=6, b=5),
            gain395=dict(a=4.345, b=4.34))                # the printed figures of #382's and #395's notes (a: h = 0.005, b: h = 0.01)
REPR_TOL = dict(s382=5e-4, rms382=5e-4, gain395=5e-4)
REPR_TOL_B = dict(s382=1e-3, rms382=5e-4, gain395=5e-3)   # 3 digits printed at h = 0.01 for the gain, -0.943 for s


def mut(name):
    return MUT == name


results = []


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# readings of the stored rows
# --------------------------------------------------------------------------------------------------------------------
def st2(row):
    """Start of the second trapped run. The mutation sg_end reads its end."""
    st = row.get("stretches") or []
    return None if len(st) < 2 else st[1][1 if mut("sg_end") else 0]


def edges(raw, B, h):
    """(e382, w382, e395, w395, a_non395, a_et395): the midpoints of the two folders' brackets and the bracket ends."""
    j2 = json.load(open(os.path.join(raw, "I382-mac", "bisect", f"B{B:g}_h{h:g}_dn_et.json")))
    j5 = json.load(open(os.path.join(raw, "I395-mac", "edge", f"B{B:g}_h{h:g}.json")))
    return (0.5 * (j2["lo"] + j2["hi"]), abs(j2["hi"] - j2["lo"]), j5["edge"], j5["width"], j5["a_non"], j5["a_et"], j2)


def rows_of(raw, folder, B, h, kinds):
    out = []
    for r in pf.load_pts(os.path.join(raw, folder), B, h):
        if r.get("kind") in kinds and r.get("mutation") is None and st2(r) is not None:
            out.append(r)
    return out


def reads(rows, edge, wmin, dmax):
    """(d, start, tag) of the records within wmin <= d <= dmax of the edge, sorted by decreasing d."""
    out = [(edge - r["A"], st2(r), r["tag"]) for r in rows]
    out = [x for x in out if wmin <= x[0] <= dmax]
    return sorted(out, reverse=True)


def lsfit(d, y):
    """Line start = c + s ln d: (s, c, rms) by #382's `es_fit`, shared with it."""
    return pf.es_fit(d, y)


def qfit(d, y):
    """start = c + s x + q x^2 with x = ln d - ln 1e-7: (c, s, q, rms). The mutation quad_off fits the line."""
    x = np.log(np.asarray(d, float)) - math.log(1e-7)
    y = np.asarray(y, float)
    if mut("quad_off"):
        s_, c_ = np.polyfit(x, y, 1)
        return float(c_), float(s_), 0.0, float(np.sqrt(np.mean((y - c_ - s_ * x) ** 2)))
    q_, s_, c_ = np.polyfit(x, y, 2)
    return float(c_), float(s_), float(q_), float(np.sqrt(np.mean((y - c_ - s_ * x - q_ * x * x) ** 2)))


def qval(p, d):
    c_, s_, q_, _ = p
    x = math.log(d) - math.log(1e-7)
    return c_ + s_ * x + q_ * x * x


def interp(rd, d):
    """Linear interpolation of start in ln d between the two reads that bracket d (None if d is outside them). The mutation interp_lin interpolates in d."""
    xs = sorted(rd, key=lambda r: r[0])
    lo = [r for r in xs if r[0] <= d]
    hi = [r for r in xs if r[0] >= d]
    if not lo or not hi:
        return None
    a, c = lo[-1], hi[0]
    if a[0] == c[0]:
        return a[1]
    f = (d - a[0]) / (c[0] - a[0]) if mut("interp_lin") else (math.log(d) - math.log(a[0])) / (math.log(c[0]) - math.log(a[0]))
    return a[1] + f * (c[1] - a[1])


def secant(f, d6, d8):
    """Gain f(d8) - f(d6) and the slope per e-fold of the secant."""
    g = f(d8) - f(d6)
    return g, g / (math.log(d8) - math.log(d6))


# --------------------------------------------------------------------------------------------------------------------
# planted laws
# --------------------------------------------------------------------------------------------------------------------
def planted_d():
    """The d layout of #382's six reads at h = 0.005, B = 0.175 (the bracket's midpoint as the edge)."""
    return np.array([5.7781e-07, 8.5693e-08, 2.4179e-08, 8.8006e-09, 1.1113e-09, 1.5018e-10])


def ls_explicit(x, y):
    """Least-squares slope by explicit sums (shares no code with polyfit)."""
    n = len(x)
    xb, yb = sum(x) / n, sum(y) / n
    return sum((a - xb) * (b - yb) for a, b in zip(x, y)) / sum((a - xb) ** 2 for a in x)


def planted_checks():
    d = planted_d()
    x = np.log(d)
    # ZP1: a linear law start = c + s ln d
    s0, c0 = -0.95, -3.0
    y = c0 + s0 * x
    s_, c_, r_ = lsfit(d, y)
    rd = [(float(a), float(b), "p") for a, b in zip(d, y)] + [(1.56e-6, c0 + s0 * math.log(1.56e-6), "p")]
    p = qfit([r[0] for r in rd], [r[1] for r in rd])
    d6, d8 = 1e-6, 1e-8
    gi = secant(lambda v: interp(rd, v), d6, d8)[0]
    gq = secant(lambda v: qval(p, v), d6, d8)[0]
    want = -s0 * math.log(d6 / d8)
    check("ZP1", f"planted line start = {c0:g} + ({s0:g}) ln d on the six reads: the fit returns s, the interpolation and the quadratic return the gain {want:.4f} from 1e-6 to 1e-8",
          abs(s_ - s0) < 1e-9 and abs(c_ - c0) < 1e-8 and r_ < 1e-9 and abs(gi - want) < 1e-8 and abs(gq - want) < 1e-8,
          f"s {s_:+.9f}, rms {r_:.1e}, gain by interpolation {gi:.9f}, by quadratic {gq:.9f}")
    # ZP2: a curved law start = c + s x + q x^2, x = ln(d / 1e-7); the straight line over the six reads has another slope
    q0, sl0, cc0 = 0.02, -0.95, 12.0
    xx = np.log(d / 1e-7)
    y2 = cc0 + sl0 * xx + q0 * xx * xx
    s2, c2, r2 = lsfit(d, y2)
    s2e = ls_explicit(list(xx), list(y2))
    ok_ls = abs(s2 - s2e) < 1e-9
    rd2 = [(float(a), float(b), "p") for a, b in zip(d, y2)]
    for dd in (1.56e-6, 2.5e-9, 4e-10):
        rd2.append((dd, cc0 + sl0 * math.log(dd / 1e-7) + q0 * math.log(dd / 1e-7) ** 2, "p"))
    p2 = qfit([r[0] for r in rd2], [r[1] for r in rd2])
    g2 = secant(lambda v: qval(p2, v), d6, d8)
    want2 = (cc0 + sl0 * math.log(d8 / 1e-7) + q0 * math.log(d8 / 1e-7) ** 2) - (cc0 + sl0 * math.log(d6 / 1e-7) + q0 * math.log(d6 / 1e-7) ** 2)
    gi2 = secant(lambda v: interp(rd2, v), d6, d8)[0]
    # linear interpolation error bound: q (ln gap)^2 / 4 per end
    lg = lambda v: max(math.log(b[0] / a[0]) for a, b in zip(sorted(rd2)[:-1], sorted(rd2)[1:]) if a[0] <= v <= b[0])
    bnd = q0 * (lg(d6) ** 2 + lg(d8) ** 2) / 4.0
    check("ZP2", f"planted curved law (slope {sl0:g}, curvature {q0:g} per e-fold^2): the line over the six reads has s = {s2:+.4f} (explicit sums {s2e:+.4f}); "
                 f"the quadratic returns the gain {want2:.4f}; the interpolation is within q x gap^2 / 4",
          ok_ls and abs(g2[0] - want2) < 1e-8 and abs(p2[2] - q0) < 1e-8 and abs(gi2 - want2) <= bnd + 1e-12 and abs(s2 - sl0) > 0.02,
          f"line {s2:+.4f}, quadratic gain {g2[0]:.6f} (want {want2:.6f}), q {p2[2]:+.5f}, interpolation error {abs(gi2 - want2):.5f} <= {bnd:.5f}")
    # ZP3: the edge enters: reading the line law with an edge shifted by 2.07e-11 changes the slope by the amount an independent refit gives
    de = 2.07e-11
    dsh = d if mut("edge_blind") else d + de
    s3, _, _ = lsfit(dsh, y)
    s3e = ls_explicit(list(np.log(dsh)), list(y))
    check("ZP3", f"planted line read with the edge moved by {de:.2e}: the slope moves by {s3 - s0:+.5f} (explicit sums {s3e - s0:+.5f}), more than 1e-3",
          abs(s3 - s3e) < 1e-9 and abs(s3 - s0) > 1e-3, f"slope {s3:+.5f}")


# --------------------------------------------------------------------------------------------------------------------
# the records
# --------------------------------------------------------------------------------------------------------------------
def sg_rows(raw, B, h):
    rr = {r["tag"]: r for r in pf.load_pts(os.path.join(raw, "I395-mac"), B, h) if r.get("kind") == "sg" and r.get("center") == "edge" and r.get("mutation") is None}
    return rr.get("sg_edge_m6"), rr.get("sg_edge_m8")


def real_checks(raw, B, h, ci):
    tag = f"B {B:g} h {h:g}"
    e2, w2, e5, w5, anon5, aet5, j2 = edges(raw, B, h)
    a = "a" if h == 0.005 else "b"
    tol = REPR_TOL if h == 0.005 else REPR_TOL_B
    print(f"\n{tag}: edge #382 {e2!r} (bracket width {w2:.2e}), edge #395 {e5!r} (width {w5:.2e}), difference {e5 - e2:+.3e}", flush=True)
    com_lo, com_hi = max(min(j2["lo"], j2["hi"]), anon5), min(max(j2["lo"], j2["hi"]), aet5)
    print(f"   common bracket {com_lo!r} to {com_hi!r}, width {com_hi - com_lo:.2e}, midpoint {0.5 * (com_lo + com_hi)!r}", flush=True)
    # Z1: #382's fit from its own code
    es = pf.es_rows(os.path.join(raw, "I382-mac"), B, h)
    ae, wd, rows = es
    s_, c_, rms = lsfit([x[0] for x in rows], [x[1] for x in rows])
    check(f"Z1{ci}", f"{tag}: #382's fit reproduced by its code: s = {REPR['s382'][a]:+.4f}, rms {REPR['rms382'][a]:.3f}, {REPR['n382'][a]} reads",
          abs(s_ - REPR["s382"][a]) <= tol["s382"] and abs(rms - REPR["rms382"][a]) <= tol["rms382"] and len(rows) == REPR["n382"][a] and abs(ae - e2) < 1e-15,
          f"s {s_:+.4f}, c {c_:.3f}, rms {rms:.4f}, {len(rows)} reads, dist {rows[0][0]:.3e} to {rows[-1][0]:.3e}")
    print("   #382's reads: " + ", ".join(f"{x[3]} d {x[0]:.3e} start {x[1]:.3f}" for x in rows), flush=True)
    # Z2: #395's gain
    m6, m8 = sg_rows(raw, B, h)
    if m6 is None or m8 is None:
        check(f"Z2{ci}", f"{tag}: #395's start gain from its two stored records", False, "sg records missing")
        return
    g = st2(m8) - st2(m6)
    check(f"Z2{ci}", f"{tag}: #395's start gain reproduced: {REPR['gain395'][a]:.3f} (implied s = gain / ln 100 = {-REPR['gain395'][a] / LN100:+.4f})",
          abs(g - REPR["gain395"][a]) <= tol["gain395"], f"gain {g:.4f}, starts {st2(m6):.3f} at {m6['A']!r}, {st2(m8):.3f} at {m8['A']!r}; implied s {-g / LN100:+.4f}")
    pred382 = s_ * LN100
    print(f"   SG2 as stored: line predicts {-pred382:.3f}, observed {g:.3f}, difference {g + pred382:+.3f}, bar 3 sqrt2 rms = {3 * math.sqrt(2) * rms:.3f}", flush=True)
    # the sg points in #382's convention
    d6, d8 = e2 - m6["A"], e2 - m8["A"]
    # Z3: #382's records, interpolated, predict #395's two starts
    all382 = rows_of(raw, "I382-mac", B, h, ("bis", "bise"))
    if mut("kind_bise"):
        all382 = [r for r in all382 if r["kind"] == "bise"]
    rd = reads(all382, e2, WIN_LO * w2, WIN_HI)
    p6, p8 = interp(rd, d6), interp(rd, d8)
    if p6 is None or p8 is None:
        check(f"Z3{ci}", f"{tag}: #382's records, interpolated in ln d, predict #395's starts at 1e-6 and 1e-8", False,
              f"no bracketing reads (the reads span {rd[-1][0]:.2e} to {rd[0][0]:.2e}; sg at {d6:.3e}, {d8:.3e})")
    else:
        gp = p8 - p6
        check(f"Z3{ci}", f"{tag}: #382's {len(rd)} records within {WIN_LO:g} widths <= d <= {WIN_HI:g}, interpolated in ln d, predict #395's gain within {BAR_GAIN:.3f} (0.01 in s)",
              abs(gp - g) <= BAR_GAIN, f"predicted starts {p6:.3f}, {p8:.3f} against {st2(m6):.3f}, {st2(m8):.3f}; gain {gp:.3f} against {g:.3f}, difference {gp - g:+.3f}")
    # Z4: the curvature: a quadratic over the same records
    pq = qfit([r[0] for r in rd], [r[1] for r in rd])
    gq, sq = secant(lambda v: qval(pq, v), d6, d8)
    sobs = g / (math.log(d8) - math.log(d6))
    check(f"Z4{ci}", f"{tag}: the quadratic in ln d over the same records gives the secant slope from 1e-6 to 1e-8 within {BAR_S:g} of #395's {sobs:+.4f}",
          abs(sq - sobs) <= BAR_S, f"quadratic: c {pq[0]:.3f}, s {pq[1]:+.4f}, q {pq[2]:+.4f} per e-fold^2, rms {pq[3]:.4f}; secant {sq:+.4f}, gain {gq:.3f}; the line over the six reads: {s_:+.4f}")
    # the line over the same records, for the decomposition (report)
    sl, cl, rl = lsfit([r[0] for r in rd], [r[1] for r in rd])
    print(f"   line over the same {len(rd)} records: s {sl:+.4f} (rms {rl:.3f}); over #382's six reads {s_:+.4f}; quadratic secant {sq:+.4f}; #395 {sobs:+.4f}", flush=True)
    # Z6: the reader and the runs where the folders overlap: the reference points p*_h -/+ 1e-8
    ok6, det6 = True, []
    for tg in ("ref_m", "ref_p"):
        r2 = [r for r in pf.load_pts(os.path.join(raw, "I382-mac"), B, h) if r.get("tag") == tg and r.get("mutation") is None]
        r5 = [r for r in pf.load_pts(os.path.join(raw, "I395-mac"), B, h) if r.get("tag") == tg and r.get("mutation") is None]
        if not r2 or not r5:
            ok6, _ = False, det6.append(f"{tg} missing")
            continue
        s2_, s5_ = [list(x) for x in r2[-1].get("stretches", [])], [list(x) for x in r5[-1].get("stretches", [])]
        if mut("ref_shift") and s5_:
            s5_[-1][0] += h
        same = r2[-1]["A"] == r5[-1]["A"] and s2_ == s5_ and r2[-1]["label"] == r5[-1]["label"]
        ok6 &= same
        det6.append(f"{tg}: A equal {r2[-1]['A'] == r5[-1]['A']}, label {r2[-1]['label']}/{r5[-1]['label']}, stretches equal {s2_ == s5_}")
    check(f"Z6{ci}", f"{tag}: at the two reference points the records of #382 and #395 are the same (A, label, every stretch)", ok6, "; ".join(det6))
    # edge sensitivity (supplementary): the line over #382's six reads with the other edges
    sens = []
    for nm, ev in (("e395", e5), ("common lo", com_lo), ("common hi", com_hi), ("common mid", 0.5 * (com_lo + com_hi))):
        rr2 = [(ev - r["A"], st2(r)) for r in rows_of(raw, "I382-mac", B, h, ("bise",)) if WIN_LO * w2 <= ev - r["A"] <= E.pf.ES_REL * ev and len(r["stretches"]) >= 2]
        if len(rr2) >= 3:
            ss, _, rs = lsfit([x[0] for x in rr2], [x[1] for x in rr2])
            sens.append((nm, ss, len(rr2)))
    smin, smax = min(x[1] for x in sens + [("e382", s_, 0)]), max(x[1] for x in sens + [("e382", s_, 0)])
    check(f"Z7{ci}", f"{tag}: the edge inside the common bracket moves the six-read line by at most {BAR_S:g} (#382's s {s_:+.4f}); the edge alone does not explain the gap",
          smax - smin <= BAR_S, ", ".join(f"{nm} {ss:+.4f} ({n} reads)" for nm, ss, n in sens) + f"; range {smax - smin:.4f}", gate=False)
    # post hoc (written after the first run of the checks above; supplementary): the edge budget of the six-read line
    far = [r for r in rows_of(raw, "I382-mac", B, h, ("bise",)) if len(r["stretches"]) >= 2]
    ev_list = [("e382", e2), ("e395", e5), ("common lo", com_lo), ("common hi", com_hi)]
    if h == 0.01:
        j4 = json.load(open(os.path.join(raw, "I394-mac", "bisect", f"X30_B{B:g}_h{h:g}_fine.json")))
        ev_list.append(("I394 fine", 0.5 * (j4["lo"] + j4["hi"]) if "lo" in j4 else j4["edge"]))
    sec = []
    for nm, ev in ev_list:
        sset = {}
        for lab, dmin in (("all", WIN_LO * w2), ("d >= 10 widths", 10.0 * w2)):
            rr2 = [(ev - r["A"], st2(r)) for r in far if dmin <= ev - r["A"] <= pf.ES_REL * ev]
            ss, _, rs = lsfit([x[0] for x in rr2], [x[1] for x in rr2])
            sset[lab] = (ss, len(rr2))
        sec.append((nm, sset))
    print("   post hoc, the line over #382's bise reads by edge: " + "; ".join(f"{nm}: all {v['all'][0]:+.4f} ({v['all'][1]}), d >= 10 widths {v['d >= 10 widths'][0]:+.4f} ({v['d >= 10 widths'][1]})" for nm, v in sec), flush=True)
    far_s = [v["d >= 10 widths"][0] for nm, v in sec]
    check(f"Z8{ci}", f"{tag}: post hoc: dropping the reads closer than 10 bracket widths, the line over #382's bise reads moves by at most {BAR_S:g} across the edges (and meets #395's secant {sobs:+.4f} to {BAR_S:g})",
          max(far_s) - min(far_s) <= BAR_S and all(abs(x - sobs) <= BAR_S for x in far_s), "range " + f"{max(far_s) - min(far_s):.4f}; " + ", ".join(f"{nm} {v['d >= 10 widths'][0]:+.4f}" for nm, v in sec), gate=False)
    # window of the quadratic (supplementary)
    sw = []
    for hi_ in (1.6e-6, 2e-6, 3e-6, 5e-6):
        rw = reads(all382, e2, WIN_LO * w2, hi_)
        if len(rw) >= 6:
            pw = qfit([r[0] for r in rw], [r[1] for r in rw])
            sw.append(f"d <= {hi_:.1e}: {len(rw)} reads, secant {secant(lambda v: qval(pw, v), d6, d8)[1]:+.4f}")
    print("   quadratic secant against the upper limit of the window: " + "; ".join(sw), flush=True)
    # the local slope by decade from the records (report)
    dec = {}
    for (da, ya, _), (db, yb, _) in zip(rd[:-1], rd[1:]):
        dec.setdefault(int(math.floor(math.log10(math.sqrt(da * db)))), []).append((ya - yb) / math.log(da / db) * -1.0)
    print("   secant slopes of adjacent records by decade of d: " + "; ".join(f"1e{k}: {np.mean(v):+.3f} (n {len(v)})" for k, v in sorted(dec.items())), flush=True)


def analyze_cmd(raw, planted, hs):
    if planted:
        planted_checks()
    for i, h in enumerate(hs):
        real_checks(raw, B0, h, "ab"[i] if len(hs) <= 2 else str(i))
    gates = [r for r in results if r[2]]
    nf = [r[0] for r in gates if not r[1]]
    print(f"\n{len(results)} checks ({len(gates)} gate): " + ("every gate passes" if not nf else "FAILED: " + ", ".join(nf)), flush=True)
    return 1 if nf else 0


def main():
    global MUT
    args = {}
    pos = []
    for a in sys.argv[1:]:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            args[k] = v if _ else True
        else:
            pos.append(a)
    MUT = args.get("mutate")
    if MUT == "es_lin":
        pf.MUT = "es_lin"                                  # #382's own mutation: the fit against d itself
    cmd = pos[0] if pos else "analyze"
    if cmd == "planted":
        planted_checks()
        return 1 if any(not r[1] for r in results) else 0
    if cmd == "analyze":
        hs = tuple(float(x) for x in args["hs"].split(",")) if "hs" in args else HS
        return analyze_cmd(os.path.expanduser(args.get("raw", RAW)), "noplanted" not in args, hs)
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    sys.exit(main())
