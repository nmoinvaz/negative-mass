#!/usr/bin/env python3
"""Where the ET edge of family G leaves p*_h, B = 0.155 to 0.17 (#395): the ladder, the bracket and the bisection of the ET edge, the lifetime gain at the edge.

    python3 settled_mass_prompt_edge.py edge        --raw=ROOT --B=0.16 --h=0.01 [--ps=382] [--tol=1e-10] [--mutate=NAME]  ladder below p*_h, bracket, bisection to tol
    python3 settled_mass_prompt_edge.py gain        --raw=ROOT --B=0.16 --h=0.01 --center=ps|edge|edge382     T at center -/+ 1e-6, 1e-8 (#286's measure, th.point)
    python3 settled_mass_prompt_edge.py second      --raw=ROOT --B=0.16 --h=0.01 --center=edge|edge382        start x+ of the second trapped run at the edge -/+ 1e-6, 1e-8 (reader)
    python3 settled_mass_prompt_edge.py planted_edge --kind=at|det|nonmono --h=0.02 --out=DIR [--mutate=NAME]  a planted edge through the ladder, bracket and bisection
    python3 settled_mass_prompt_edge.py planted     --kind=schw|roberts --h=0.01 --out=DIR [--L=4]            #381's planted solutions, unchanged
    python3 settled_mass_prompt_edge.py table       --raw=ROOT                                                 edge/p*_h - 1 per B and h, the h-difference, the detachment (no checks)
    python3 settled_mass_prompt_edge.py report      --raw=ROOT [--bs=B,...]                                    the rule at each h, the lifetime gains per center (stored records, no checks)
    python3 settled_mass_prompt_edge.py analyze     --raw=ROOT [--mutate=NAME] [--noplanted] [--bs=B,...] [--hs=h,...]

Member: family G of #287 (D = 4, a = 1; ghost pulse A, normal pulse B) on the square [0, X]^2 via dn.evolve, labels ET, RC, LTd, LT, U of #382's `settled_mass_prompt_fate`
(imported, read only; it imports #381's reader). p*_h is #266's stall-scan value (I266-mac). The ET edge is the highest A at which the label leaves ET going down from
p*_h + 1e-8; e = edge/p*_h - 1 with edge the midpoint of a bracket of width <= 1e-10. T is `threshold.point`'s first-event time as in #286's stall scan.
Rules and bars are in the raw README (I395-mac), written before the runs of record.
"""
import glob
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_fate as pf                     # noqa: E402

pl, np, th, b, dn = pf.pl, pf.np, pf.th, pf.b, pf.dn
MUT = None
RAWROOT = pl.RAWROOT
I266 = os.path.join(RAWROOT, "I266-mac", "runs")
I286 = os.path.join(RAWROOT, "I286-win", "runs")
I382 = os.path.join(RAWROOT, "I382-mac")

BS = (0.155, 0.16, 0.165, 0.17)                           # the new B
BS382 = (0.175, 0.2)                                      # #382's
HS = (0.01, 0.005)
LAD = (1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 5e-3, 7e-3, 1e-2)       # the ladder: A = p*_h (1 - d), below the references p*_h -/+ 1e-8
TOL = 1e-10                                               # bracket width in A
GE = 8                                                    # gains: T(c -/+ 10^-GE) - T(c -/+ 1e-6)
STALL_DT = 2.0                                            # #286's class threshold
GBAND = dict(stall=(4.4, 5.8), prompt=(0.0, 0.26))        # #286's gains of the two classes
PSTOL = 1e-11                                             # stored p*_h sources agree
SG_NRMS = 3.0                                             # SG2: the gain within 3 sqrt 2 rms of #382's fit residuals
HSV = HS                                                  # the h of the analysis (development: --hs=0.02)
RAWROOT = None                                            # --raw of the command: its stallscan/B*/ folders hold the p*_h of the refinement B


def mut(name):
    return MUT == name


jd = pl.jd


# --------------------------------------------------------------------------------------------------------------------
# p*_h
# --------------------------------------------------------------------------------------------------------------------
def ps_rows(B, h, root=I266):
    """The stall-scan rows of (B, h) in a raw runs folder: (file, row)."""
    out = []
    own = sorted(glob.glob(os.path.join(RAWROOT, "stallscan", "B*", f"stallscan_h{h:g}.json"))) if (RAWROOT and root == I266) else []   # this folder's refinement scans
    for rel in (f"stallscan_h{h:g}.json", os.path.join("stallscan_extra", f"stallscan_h{h:g}.json"), *own):
        p = os.path.join(root, rel)
        if os.path.exists(p):
            out += [(rel, r) for r in json.load(open(p)) if abs(r["B"] - B) < 1e-9 and abs(r["h"] - h) < 1e-12]
    return out


def ps_edge(B, h):
    """p*_h of #266's stall scan at (B, h) (mutation ps_src reads the next B)."""
    rows = ps_rows(B + (0.005 if mut("ps_src") else 0.0), h)
    if not rows:
        raise FileNotFoundError(f"no #266 stall-scan row for B = {B:g}, h = {h:g}")
    rel, r = rows[0]
    return r["ps"], dict(r, src=rel)


PSSRC = "266"                                             # --ps=382: #382's p*_h (I287-win and I286-win summaries) for the control at B = 0.175
PSTAR_382 = pf.pstar_any


def ps_dispatch(B, h):
    return PSTAR_382(B, h) if PSSRC == "382" else ps_edge(B, h)


pf.pstar_any = ps_dispatch


def ps_other(B, h):
    """Other stored p*_h of (B, h): I286-win stall scans and pstar summaries, I287-win pstar summaries; [(source, ps)]."""
    out = []
    p = os.path.join(I286, f"stallscan_B{B:g}_h{h:g}", f"stallscan_h{h:g}.json")
    if os.path.exists(p):
        out += [("I286 stallscan", r["ps"]) for r in json.load(open(p)) if abs(r["B"] - B) < 1e-9]
    for nm, p in (("I286 pstar", os.path.join(I286, f"G_B{B:g}", f"h{h:g}", "pstar", "summary.json")),
                  ("I287 pstar", os.path.join(pl.I287, f"G_B{B:g}_h{h:g}", f"G_B{B:g}", f"h{h:g}", "pstar", "summary.json"))):
        if os.path.exists(p):
            out.append((nm, json.load(open(p))["ps"]))
    return out


# --------------------------------------------------------------------------------------------------------------------
# the ladder, the bracket and the bisection of the ET edge (one code for the real member and the planted edges)
# --------------------------------------------------------------------------------------------------------------------
def ladder_monotone(rows):
    """True when the labels, taken downward in A, are ET, then not ET, with no ET after the first non-ET."""
    if mut("em_off"):
        return True
    o = sorted(rows, key=lambda r: r["A"], reverse=not mut("em_rev"))
    et = [r["label"] == "ET" for r in o]
    k = et.index(False) if False in et else len(et)
    return not any(et[k:])


def edge_bracket(rows):
    """(inner, outer): the last ET row before the first non-ET row going down from the highest A, and that non-ET row. None if the highest row is not ET or all are ET.
    The mutation drop_ref_p drops the reference above p*_h."""
    if mut("drop_ref_p"):
        rows = [r for r in rows if r["tag"] != "ref_p"]
    o = sorted(rows, key=lambda r: r["A"], reverse=True)
    if mut("walk_up"):
        o = o[::-1]
    if not o or o[0]["label"] != "ET":
        return None
    for k, r in enumerate(o):
        if r["label"] != "ET":
            return o[k - 1], r
    return None


def edge_procedure(get, ps, tol=TOL, log=print):
    """The ladder rows (references p*_h +/- 1e-8 and A = p*_h (1 - d), d in LAD), the monotone check, the bracket and the bisection of the ET edge.
    get(A, kind, tag, extra) -> a row with `label`. Returns the result dict."""
    rows = [get(pf.ref_A(ps, "p", 1e-8), "ref", "ref_p", dict(side="p", dlt=1e-8)), get(pf.ref_A(ps, "m", 1e-8), "ref", "ref_m", dict(side="m", dlt=1e-8))]
    for d in LAD:
        rows.append(get(ps * (1.0 - d), "lad", f"lad_{d:g}", dict(d=d)))
    res = dict(ps=ps, ladder=[dict(tag=r["tag"], A=r["A"], ratio=r["A"] / ps, label=r["label"]) for r in sorted(rows, key=lambda r: -r["A"])], monotone=ladder_monotone(rows))
    br = edge_bracket(rows)
    if br is None:
        res["status"] = "no bracket"
        return res
    inner, outer = br
    n = [0]

    def oracle(A):
        n[0] += 1
        return get(A, "bise", f"bise_{n[0]:03d}", dict(dirn="dn"))["label"]
    a_et, a_non, steps = pf.bisect_boundary(oracle, inner["A"], outer["A"], tol, edge=True)
    res.update(status="ok", inner0=inner["A"], outer0=outer["A"], inner_tag=inner["tag"], outer_tag=outer["tag"], a_et=a_et, a_non=a_non, width=abs(a_et - a_non), steps=len(steps),
               n_runs=n[0], labels_seen=sorted({s.get("label") for s in steps if "label" in s}), **edge_numbers(ps, a_et, a_non))
    return res


def edge_numbers(ps, a_et, a_non):
    """The edge (bracket midpoint), e = edge/p*_h - 1 and the relative width. The mutation e_sign reads p*_h/edge - 1."""
    ae = 0.5 * (a_et + a_non)
    e = (ps / ae - 1.0) if mut("e_sign") else (ae / ps - 1.0)
    return dict(edge=ae, e=e, w_rel=abs(a_et - a_non) / ps, e_et=a_et / ps - 1.0, e_non=a_non / ps - 1.0)


# --------------------------------------------------------------------------------------------------------------------
# the real member
# --------------------------------------------------------------------------------------------------------------------
def edge_path(raw, B, h):
    return os.path.join(raw, "edge", f"B{B:g}_h{h:g}.json")


def edge_cmd(raw, B, h, X=30.0, tol=TOL):
    S = pf.Store(raw, B, h, X)
    held = {}

    def get(A, kind, tag, extra):
        row, data = S.get(A, kind, tag, extra, save=(kind == "ref"))
        if data is not None:
            held[A] = data
        return row
    src = ps_edge(B, h)[1] if PSSRC != "382" else dict(src="I287/I286 pstar summary (#382's)", hi_lo=None)
    print(f"edge B {B:g} h {h:g} p*_h {S.ps!r} (source {src['src']}) X {X:g} mutation {MUT}", flush=True)
    res = edge_procedure(get, S.ps, tol)                 # #470: tol below TOL resumes a stored bisection from its points
    res.update(B=B, h=h, X=X, mutation=MUT, ps_src=src["src"], ps_hi_lo=src["hi_lo"], tol=tol)
    if res["status"] == "ok":
        for nm, A in (("et", res["a_et"]), ("non", res["a_non"])):
            if A not in held:                              # a resumed run: the end was stored without its tables, run it again for them
                held[A] = pf.evaluate(pf.member_at(B, h, A, X))[1:]
            cr, thr, info, fj = held[A]
            pf.save_point(os.path.join(raw, "runs", f"B{B:g}_h{h:g}", f"edge_{nm}"), S.byA[A], cr, thr, info, fj)
        res["ends"] = dict(et=S.byA[res["a_et"]]["label"], non=S.byA[res["a_non"]]["label"])
    p = edge_path(raw, B, h)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    json.dump(jd(res), open(p, "w"), indent=1)
    print("ladder (A descending): " + "; ".join(f"{r['tag']} {r['ratio']:.8f} {r['label']}" for r in res["ladder"]), flush=True)
    if res["status"] == "ok":
        print(f"edge B {B:g} h {h:g}: bracket [{res['a_non']!r}, {res['a_et']!r}] width {res['width']:.2e}, ends {res['ends']['non']} | {res['ends']['et']}, e = {res['e']:+.6e} "
              f"(ET end {res['e_et']:+.6e}, non-ET end {res['e_non']:+.6e}), ladder monotone {res['monotone']}, {res['n_runs']} bisection steps", flush=True)
    else:
        print(f"edge B {B:g} h {h:g}: {res['status']}", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# planted edges: the same ladder, bracket and bisection on #381's exact solutions switched at a known A (p*_h = 1)
# --------------------------------------------------------------------------------------------------------------------
PEDGE = dict(at=dict(ac=1.0 + 3.7e-9, ac2=None, e0=3.7e-9),                 # the edge between the two references, 3.7e-9 above p*
             det=dict(ac=1.0 - 3.21e-3, ac2=None, e0=-3.21e-3),             # the edge between the ladder points 3e-3 and 5e-3
             nonmono=dict(ac=1.0 - 3.21e-3, ac2=1.0 - 6.4e-3, e0=-3.21e-3))  # ET again below 1 - 6.4e-3: the ladder is not monotone


def planted_which(kind, A):
    P = PEDGE[kind]
    if A > P["ac"]:
        return "roberts"
    if P["ac2"] is not None and A <= P["ac2"]:
        return "roberts"
    return "schw"


def planted_edge_cmd(kind, h, out, X=30.0):
    """A planted family: the exact Roberts (ET) solution above ac, Schwarzschild r_h = 4 (LT) below, one record per solution through the real evolve and reader."""
    P = PEDGE[kind]
    cache = {}

    def get(A, k, tag, extra):
        w = planted_which(kind, A)
        if w not in cache:
            d = pf.pf_data(kind, w, h, X)
            rec = pf.evaluate(d)[0]
            cache[w] = rec
            print(f"  planted {kind} solution {w}: {rec['label']}", flush=True)
        return dict(A=A, kind=k, tag=tag, which=w, label=cache[w]["label"], **(extra or {}))
    res = edge_procedure(get, 1.0)
    res.update(kind=kind, h=h, ac=P["ac"], ac2=P["ac2"], e0=P["e0"], mutation=MUT)
    if res["status"] == "ok":
        res["ends"] = dict(et=get(res["a_et"], "end", "end_et", None)["label"], non=get(res["a_non"], "end", "end_non", None)["label"])
    os.makedirs(out, exist_ok=True)
    json.dump(jd(res), open(os.path.join(out, "edge.json"), "w"), indent=1)
    print(json.dumps(jd({k: v for k, v in res.items() if k != "ladder"})), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# lifetime gains (#286's measure) and the second trapped run
# --------------------------------------------------------------------------------------------------------------------
def gain_class(gm, gp):
    """#286's rule: stall when both gains are >= 2, prompt when both are below, mixed otherwise (the mutations cls_thr: 6, cls_lo: 0)."""
    thr = 6.0 if mut("cls_thr") else 0.0 if mut("cls_lo") else STALL_DT
    return "stall" if gm >= thr and gp >= thr else "prompt" if gm < thr and gp < thr else "mixed"


def gains(Tfun, A0):
    """T at A0 -/+ 1e-6 and 10^-GE and the gains T(-/+ 10^-GE) - T(-/+ 1e-6). Tfun(A) -> T (None when there is no event)."""
    ge = 7 if mut("gain_dlt") else GE
    T = {}
    for e in (6, ge):
        for sd, nm in ((-1, "m"), (1, "p")):
            T[f"{nm}{e}"] = Tfun(A0 + sd * 10.0 ** (-e))
    if any(v is None for v in T.values()):
        return dict(T=T, gain_m=None, gain_p=None, cls="none")
    gm, gp = T[f"m{ge}"] - T["m6"], T[f"p{ge}"] - T["p6"]
    if mut("gain_sign"):
        gm, gp = -gm, -gp
    return dict(T=T, gain_m=gm, gain_p=gp, cls=gain_class(gm, gp))


def T_real(B, h, A):
    """#286's first-event time at (B, h, A): threshold.point on family G with the normal amplitude B (the mutation family_B shifts B by 0.05)."""
    b.MUT = "b_offset" if mut("family_B") else None
    b.set_family("G", B)
    try:
        r = th.point(pf.ND, "G", h, th.CRIT["X"]["G"][pf.ND], A)
    finally:
        b.MUT = None
    return r


def gains_path(raw, B, h):
    return os.path.join(raw, "gains", f"B{B:g}_h{h:g}.jsonl")


def center_A(raw, B, h, center):
    """ps: #266's p*_h; edge: the midpoint of this folder's bracket; edge382: the midpoint of #382's ET-edge bracket."""
    ps = ps_edge(B, h)[0]
    if center == "ps":
        return ps
    if center == "edge":
        j = json.load(open(edge_path(raw, B, h)))
        return 0.5 * (j["a_et"] + j["a_non"])
    if center == "edge382":
        j = json.load(open(os.path.join(I382, "bisect", f"B{B:g}_h{h:g}_dn_et.json")))
        return 0.5 * (j["lo"] + j["hi"])
    raise ValueError(center)


def gain_cmd(raw, B, h, center):
    A0 = center_A(raw, B, h, center)
    p = gains_path(raw, B, h)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    have = {}
    if os.path.exists(p):
        have = {(r["center"], r["A"]): r for r in map(json.loads, filter(str.strip, open(p)))}

    def Tfun(A):
        r = have.get((center, A))
        if r is None:
            t0 = time.time()
            q = T_real(B, h, A)
            r = dict(center=center, A0=A0, A=A, T=q["T"], fate=q["fate"], secs=round(time.time() - t0, 1), mutation=MUT)
            with open(p, "a") as f:
                f.write(json.dumps(jd(r)) + "\n")
            have[(center, A)] = r
        print(f"  T B {B:g} h {h:g} {center} A {A!r}: T {r['T']} fate {r['fate']} in {r['secs']} s", flush=True)
        return r["T"]
    g = gains(Tfun, A0)
    print(f"gain B {B:g} h {h:g} {center} A0 {A0!r}: gain_m {g['gain_m']} gain_p {g['gain_p']} class {g['cls']}", flush=True)


def start2(row):
    """Start x+ of the second trapped run of a record (None with fewer than two runs). The mutation sg_first reads the first."""
    st = row.get("stretches") or []
    k = 0 if mut("sg_first") else 1
    return st[k][0] if len(st) > k else None


def start_gain(row_m8, row_m6):
    a, c = start2(row_m8), start2(row_m6)
    return None if a is None or c is None else a - c


def second_cmd(raw, B, h, center, X=30.0):
    """Records of the reader at the edge -/+ 1e-6 and 1e-8 (kind sg); no tables kept."""
    A0 = center_A(raw, B, h, center)
    S = pf.Store(raw, B, h, X)
    rows = {}
    for e in (6, GE):
        for sd, nm in ((-1, "m"), (1, "p")):
            A = A0 + sd * 10.0 ** (-e)
            rows[f"{nm}{e}"] = S.get(A, "sg", f"sg_{center}_{nm}{e}", dict(center=center, A0=A0), save=False)[0]
    g = start_gain(rows[f"m{GE}"], rows["m6"])
    print(f"second B {B:g} h {h:g} {center}: labels " + ", ".join(f"{k} {r['label']}" for k, r in rows.items()) + "; start of run 2 " +
          ", ".join(f"{k} {start2(r)}" for k, r in rows.items()) + f"; gain m {g}", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the detachment rule
# --------------------------------------------------------------------------------------------------------------------
def detect(tab):
    """tab[B][h] = (e, w): e = edge/p*_h - 1, w the bracket width over p*_h. D(B) = |e(0.01) - e(0.005)|. Detached at B: |e_h| > D(B) and |e_h| > 2 w_h at both h.
    Returns (flags per B, B_det = the first B from which every larger B is detached, or None, B_first = the lowest detached B, or None).
    The mutations: det_one_h reads only h = 0.005, det_noD takes D = 0."""
    Bs = sorted(tab)
    flags = {}
    for B in Bs:
        D = 0.0 if mut("det_noD") else abs(tab[B][HS[0]][0] - tab[B][HS[1]][0])
        hs = (HS[1],) if mut("det_one_h") else HS
        flags[B] = all(abs(tab[B][h][0]) > D and abs(tab[B][h][0]) > 2.0 * tab[B][h][1] for h in hs)
    bdet = None
    for k in range(len(Bs) - 1, -1, -1):
        if flags[Bs[k]]:
            bdet = Bs[k]
        else:
            break
    first = next((B for B in Bs if flags[B]), None)
    return flags, bdet, first


def edge_json_382(B, h):
    p = os.path.join(I382, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
    return json.load(open(p)) if os.path.exists(p) else None


def real_table(raw, bs=BS):
    """tab[B][h] = (e, w) from this folder's edge files (B in bs) and #382's ET-edge files (B = 0.175, 0.2)."""
    tab = {}
    for B in tuple(bs) + BS382:
        for h in HS:
            if B in BS382:
                j = edge_json_382(B, h)
                if j is None:
                    continue
                ae = 0.5 * (j["lo"] + j["hi"])
                v = (ae / j["ps"] - 1.0, abs(j["hi"] - j["lo"]) / j["ps"])
            else:
                p = edge_path(raw, B, h)
                if not os.path.exists(p):
                    continue
                j = json.load(open(p))
                if j.get("status") != "ok":
                    continue
                v = (j["e"], j["w_rel"])
            tab.setdefault(B, {})[h] = v
    return {B: t for B, t in tab.items() if all(h in t for h in HS)}


def table_cmd(raw, bs=BS):
    tab = real_table(raw, bs)
    print("e = edge/p*_h - 1 (the edge is the midpoint of the bracket), w = bracket width / p*_h, D = |e(h = 0.01) - e(h = 0.005)|")
    print("   B        e(0.01)        e(0.005)        w(0.01)    w(0.005)        D        detached")
    flags, bdet, first = detect(tab)
    for B in sorted(tab):
        (e1, w1), (e2, w2) = tab[B][HS[0]], tab[B][HS[1]]
        print(f"  {B:<6g} {e1:+.6e} {e2:+.6e}  {w1:.2e}  {w2:.2e}  {abs(e1 - e2):.3e}  {'yes' if flags[B] else 'no'}")
    print(f"B_det (first B from which every larger B is detached): {bdet}; lowest detached B: {first}")
    return 0


def report_cmd(raw, bs=BS):
    """Readings of the stored records, no checks: the rule at each h, then the lifetime gains at each center."""
    tab = real_table(raw, bs)
    flags, bdet, first = detect(tab)
    print("the rule at each h: |e_h| > D(B) and |e_h| > 2 w_h; a B is detached when both h are")
    print("   B        h        e_h           D(B)        2 w_h    |e_h|>D  |e_h|>2w  detached at h   detached at B")
    for B in sorted(tab):
        D = abs(tab[B][HS[0]][0] - tab[B][HS[1]][0])
        for h in HS:
            e, w = tab[B][h]
            a, c = abs(e) > D, abs(e) > 2.0 * w
            print(f"  {B:<7g} {h:<6g} {e:+.6e}  {D:.3e}  {2.0 * w:.2e}  {'yes' if a else 'no':<7}  {'yes' if c else 'no':<7}  {'yes' if a and c else 'no':<14}  {'yes' if flags[B] else 'no'}")
    print(f"B_det {bdet}; lowest detached B {first}")
    print("\nlifetime gains, T(c -/+ 1e-8) - T(c -/+ 1e-6) (#286's measure; stall bands 4.4-5.8, prompt 0.00-0.25), class stall when both >= 2")
    print("   B        h      center    gain_m   gain_p  class    T(m6)    T(m8)    T(p6)    T(p8)")
    for B in sorted(set(bs) | set(BS382)):
        for h in HS:
            p = gains_path(raw, B, h)
            if not os.path.exists(p):
                continue
            have = {(r["center"], r["A"]): r for r in map(json.loads, filter(str.strip, open(p)))}
            for center in ("ps", "edge", "edge382"):
                if not any(k[0] == center for k in have):
                    continue
                g = gains(lambda A: have[(center, A)]["T"], center_A(raw, B, h, center))
                t = g["T"]
                print(f"  {B:<7g} {h:<6g} {center:<8} {g['gain_m']:8.4f} {g['gain_p']:8.4f}  {g['cls']:<7} {t['m6']:8.4f} {t['m8']:8.4f} {t['p6']:8.4f} {t['p8']:8.4f}")
    return 0


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def planted_edge_checks(raw):
    """PE1 to PE3: the planted edges; DET1: a planted table; GN1 to GN3: planted gain laws; SG1: a planted law of the second run's start."""
    for kind, cid, text in (("at", "PE1", "planted edge between the two references (p*_h + 3.7e-9)"), ("det", "PE2", "planted edge between ladder points 3e-3 and 5e-3 (p*_h (1 - 3.21e-3))")):
        p = os.path.join(raw, "planted", f"edge_{kind}_h0.02", "edge.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        ok = (r["status"] == "ok" and r["width"] <= TOL * (1 + 1e-9) and r["a_non"] <= r["ac"] <= r["a_et"] and abs(r["e"] - r["e0"]) <= TOL and r["monotone"]
              and r["ends"]["et"] == "ET" and r["ends"]["non"] == "LT") if "ends" in r else False
        lab = {x["tag"]: x["label"] for x in r["ladder"]}
        check(cid, f"{text}: one bracket of width <= {TOL:g} holds the switch, e equals the planted value to {TOL:g}, ends ET | LT, ladder monotone", ok,
              f"status {r['status']}, width {r.get('width')}, e {r.get('e')} vs {r['e0']}, monotone {r['monotone']}, ref_m {lab.get('ref_m')}")
    p = os.path.join(raw, "planted", "edge_nonmono_h0.02", "edge.json")
    if os.path.exists(p):
        r = json.load(open(p))
        ok = r["status"] == "ok" and not r["monotone"] and r["a_non"] <= r["ac"] <= r["a_et"] and r["width"] <= TOL * (1 + 1e-9)
        check("PE3", "planted edge with ET again below 1 - 6.4e-3: the ladder is reported not monotone and the bracket is the topmost transition", ok,
              f"monotone {r['monotone']}, status {r['status']}, bracket [{r.get('a_non')}, {r.get('a_et')}] switch {r['ac']}")
    tab = {0.155: {0.01: (1.0e-7, 3e-9), 0.005: (-1.5e-7, 3e-9)}, 0.16: {0.01: (-2.0e-7, 3e-9), 0.005: (-6.0e-5, 3e-9)},
           0.165: {0.01: (-3.0e-4, 3e-9), 0.005: (-5.0e-4, 3e-9)}, 0.17: {0.01: (-2.0e-3, 3e-9), 0.005: (-2.3e-3, 3e-9)}}
    flags, bdet, first = detect(tab)
    check("DET1", "planted table (e at four B and two h): the detachment rule flags B = 0.165 and 0.17 only, and B_det = lowest detached B = 0.165",
          bdet == 0.165 and first == 0.165 and [B for B in sorted(flags) if flags[B]] == [0.165, 0.17], f"flags {flags}, B_det {bdet}, lowest {first}")
    tab2 = {0.155: {0.01: (1.0e-7, 3e-9), 0.005: (-1.5e-7, 3e-9)}, 0.16: {0.01: (-4.0e-4, 3e-9), 0.005: (-4.2e-4, 3e-9)},
            0.165: {0.01: (-3.0e-4, 3e-9), 0.005: (-8.0e-4, 3e-9)}, 0.17: {0.01: (-2.0e-3, 3e-9), 0.005: (-2.3e-3, 3e-9)}}
    flags2, bdet2, first2 = detect(tab2)
    check("DET2", "planted table with a gap (B = 0.16 detached, 0.165 not, 0.17 detached): the lowest detached B is 0.16 and B_det is 0.17", first2 == 0.16 and bdet2 == 0.17 and [B for B in sorted(flags2) if flags2[B]] == [0.16, 0.17],
          f"flags {flags2}, B_det {bdet2}, lowest {first2}")
    for cid, nm, f_m, f_p, want in (("GN1", "stall law T = 10 + ln(1/|dA|)", lambda d: 10.0 + math.log(1.0 / d), lambda d: 14.0 + math.log(1.0 / d), "stall"),
                                    ("GN2", "prompt law T = 5.4", lambda d: 5.4, lambda d: 13.0, "prompt"),
                                    ("GN3", "mixed law (stall below, flat above)", lambda d: 10.0 + math.log(1.0 / d), lambda d: 13.0, "mixed")):
        A0 = 0.5

        def Tf(A, f_m=f_m, f_p=f_p):
            return f_m(abs(A - A0)) if A < A0 else f_p(abs(A - A0))
        g = gains(Tf, A0)
        if want == "stall":
            ok = abs(g["gain_m"] - math.log(100.0)) < 1e-6 and abs(g["gain_p"] - math.log(100.0)) < 1e-6
        elif want == "prompt":
            ok = abs(g["gain_m"]) < 1e-6 and abs(g["gain_p"]) < 1e-6
        else:
            ok = abs(g["gain_m"] - math.log(100.0)) < 1e-6 and abs(g["gain_p"]) < 1e-6
        check(cid, f"planted {nm}: gains T(-/+ 1e-8) - T(-/+ 1e-6) = (ln 100, ln 100), (0, 0) or (ln 100, 0), and the class is {want}", ok and g["cls"] == want, f"gains {g['gain_m']}, {g['gain_p']}, class {g['cls']}")
    s = -0.95
    rm6 = dict(stretches=[[3.6, 5.0], [-3.0 + s * math.log(1e-6), 20.0]])
    rm8 = dict(stretches=[[3.6, 5.0], [-3.0 + s * math.log(1e-8), 24.0]])
    g = start_gain(rm8, rm6)
    check("SG1", "planted law start = -3 + s ln(dist), s = -0.95: the second run's start gain from 1e-6 to 1e-8 is |s| ln 100", g is not None and abs(g - 0.95 * math.log(100.0)) < 1e-9,
          f"gain {g}, expected {0.95 * math.log(100.0)}")


def i382_ref_A(B, h, sd):
    rows = [r for r in pf.load_pts(I382, B, h) if r["tag"] == f"ref_{sd}"]
    return rows[-1]["A"] if rows else None


def r1_checks(raw, B, h, strict=False):
    """R1: the p*_h -/+ 1e-8 record equals #382's tables bit for bit where the two runs have the same A (a different p*_h source gives another A: reported, not checked;
    at the control, strict, the same A is itself the check)."""
    for sd in ("m", "p"):
        d1 = os.path.join(I382, "runs", f"B{B:g}_h{h:g}", f"ref_{sd}")
        d2 = os.path.join(raw, "runs", f"B{B:g}_h{h:g}", f"ref_{sd}")
        if not (os.path.exists(os.path.join(d1, "run.json")) and os.path.exists(os.path.join(d2, "run.json"))):
            continue
        A1 = i382_ref_A(B, h, sd)
        A2 = [r for r in pf.load_pts(raw, B, h) if r["tag"] == f"ref_{sd}"][-1]["A"]
        if A1 != A2 and strict:
            check("R1", f"B {B:g} h {h:g} side {sd}: the control's p*_h -/+ 1e-8 point has #382's A bit for bit", False, f"A {A2!r} vs #382's {A1!r}, diff {A2 - A1:+.3e}")
            continue
        if A1 != A2:
            print(f"[note] R1 B {B:g} h {h:g} side {sd}: not compared, A differs from #382's by {A2 - A1:+.3e} (another p*_h source)", flush=True)
            continue
        c1, t1, i1 = pl.load_run(d1)
        c2, t2, i2 = pl.load_run(d2)
        same = bool(pf.bit_equal(c1, c2) and pf.bit_equal(t1, t2))
        check("R1", f"B {B:g} h {h:g} side {sd}: the p*_h -/+ 1e-8 record equals #382's crossings and throat tables bit for bit (same A)", same, f"tables equal {same}, A {A1!r}")


def real_checks(raw, bs, hs):
    """The checks on the stored real records: PS1, EP0, E1, EB1, EM1, R1, EB2, GR1, GC1, SG2 (SG2 is supplementary; the other gates gate)."""
    for B in bs + BS382:
        for h in hs:
            try:
                ps, row = ps_edge(B, h)
            except FileNotFoundError:
                continue
            others = ps_other(B, h)
            if others:
                ok = all(abs(v - ps) <= PSTOL for _, v in others)
                check("PS1", f"B {B:g} h {h:g}: p*_h of #266's stall scan equals the other stored p*_h to {PSTOL:g}", ok,
                      f"#266 {ps!r}; " + ", ".join(f"{nm} {v!r} (diff {v - ps:+.1e})" for nm, v in others))
    for B in bs:
        for h in hs:
            p = edge_path(raw, B, h)
            if not os.path.exists(p):
                continue
            j = json.load(open(p))
            lab = {r["tag"]: r["label"] for r in j["ladder"]}
            check("EP0", f"B {B:g} h {h:g}: the reference p*_h + 1e-8 reads ET (the edge lies below it)", lab.get("ref_p") == "ET", f"ref_p {lab.get('ref_p')}, ref_m {lab.get('ref_m')}")
            for r in pf.load_pts(raw, B, h):
                if r["kind"] == "ref":
                    want = "collapse" if r["side"] == "m" else "expand"
                    check("E1", f"B {B:g} h {h:g} side {r['side']}: the first event is {want}", list(r["events"].keys()) == [want], f"events {r['events']}")
            if j.get("status") != "ok":
                check("EB1", f"B {B:g} h {h:g}: the ET-edge bracket exists", False, f"status {j.get('status')}")
                continue
            by = {r["A"]: r["label"] for r in pf.load_pts(raw, B, h)}
            li, lo_ = by.get(j["a_et"]), by.get(j["a_non"])
            check("EB1", f"B {B:g} h {h:g}: the ET-edge bracket is at most {TOL:g} wide, ET on the upper end and RC, LTd, LT or U on the lower end",
                  j["width"] <= TOL * (1 + 1e-9) and li == "ET" and lo_ in ("RC", "LTd", "LT", "U"), f"[{j['a_non']!r}, {j['a_et']!r}] width {j['width']:.3e}, ends {lo_} | {li}, {j['n_runs']} steps")
            check("EM1", f"B {B:g} h {h:g}: the labels on the ladder (12 points, p*_h + 1e-8 to p*_h (1 - 1e-2)) are ET and then not ET, none ET below the first non-ET", j["monotone"],
                  "labels " + " ".join(r["label"] for r in j["ladder"]))
            r1_checks(raw, B, h)
    for B in BS382:                                       # EB2: the procedure reruns #382's bracket from #382's p*_h
        for h in hs:
            p = edge_path(raw, B, h)
            j2 = edge_json_382(B, h)
            if not os.path.exists(p) or j2 is None:
                continue
            j = json.load(open(p))
            if j.get("status") != "ok":
                check("EB2", f"B {B:g} h {h:g}: the procedure's bracket exists", False, f"status {j.get('status')}")
                continue
            m1, m2 = 0.5 * (j["a_et"] + j["a_non"]), 0.5 * (j2["lo"] + j2["hi"])
            e2 = m2 / j2["ps"] - 1.0                      # e from #382's bracket and p*_h, by this line's own arithmetic
            check("EB2", f"B {B:g} h {h:g}: the ET edge of this procedure equals #382's bracket midpoint to {TOL:g}, and its e equals e of that midpoint to {TOL / j2['ps']:.1e}",
                  abs(m1 - m2) <= TOL and abs(j["e"] - e2) <= TOL / j2["ps"], f"{m1!r} vs {m2!r}, diff {m1 - m2:+.3e}; e {j['e']:+.9e} vs {e2:+.9e}; widths {j['width']:.2e}, {abs(j2['hi'] - j2['lo']):.2e}")
            r1_checks(raw, B, h, strict=True)
    for B in bs + BS382:                                  # GR1, GC1
        for h in hs:
            p = gains_path(raw, B, h)
            if not os.path.exists(p):
                continue
            rows = [json.loads(ln) for ln in open(p) if ln.strip()]
            st = ps_rows(B, h)
            by_c = {}
            for r in rows:
                by_c.setdefault(r["center"], {})[r["A"]] = r
            if "ps" in by_c and st:
                ps0 = st[0][1]
                ok, det = True, []
                for key, (sd, e) in dict(m6=(-1, 6), m8=(-1, 8), p6=(1, 6), p8=(1, 8)).items():
                    A = ps0["ps"] + sd * 10.0 ** (-e)
                    r = by_c["ps"].get(A)
                    want = ps0["T"][key]["T"]
                    ok = ok and r is not None and r["T"] == want
                    det.append(f"{key} {None if r is None else r['T']} vs {want}")
                check("GR1", f"B {B:g} h {h:g}: T at p*_h -/+ 1e-6 and 1e-8 equals #266's stored stall-scan T bit for bit", ok, "; ".join(det))
            for c in ("edge", "edge382"):
                if c in by_c:
                    A0 = next(iter(by_c[c].values()))["A0"]
                    g = gains(lambda A, d=by_c[c]: d[A]["T"] if A in d else None, A0)
                    if g["cls"] == "none":
                        check("GC1", f"B {B:g} h {h:g} ({c}): the four T at the edge exist", False, f"T {g['T']}")
                        continue
                    lo_, hi_ = GBAND["stall"], GBAND["prompt"]
                    ok = (g["cls"] == "stall" and all(lo_[0] <= v <= lo_[1] for v in (g["gain_m"], g["gain_p"]))) or \
                         (g["cls"] == "prompt" and all(hi_[0] <= v <= hi_[1] for v in (g["gain_m"], g["gain_p"])))
                    check("GC1", f"B {B:g} h {h:g} ({c}): the gains at the edge are #286's stall (both in {lo_}) or prompt (both in {hi_})", ok,
                          f"gain_m {g['gain_m']:.4f}, gain_p {g['gain_p']:.4f}, class {g['cls']}, T " + ", ".join(f"{k} {v:.4f}" for k, v in g["T"].items()), gate=(B in (0.155, 0.175)))
    for B in bs + BS382:                                  # SG2: the second run's start from edge - 1e-6 to edge - 1e-8
        for h in hs:
            for c in ("edge", "edge382"):
                rows = {r["tag"]: r for r in pf.load_pts(raw, B, h) if r["kind"] == "sg" and r.get("center") == c}
                if len(rows) < 4:
                    continue
                g = start_gain(rows[f"sg_{c}_m{GE}"], rows[f"sg_{c}_m6"])
                es = pf.es_rows(I382, B, h) if B in BS382 else None
                det = f"gain {g}, labels m6 {rows[f'sg_{c}_m6']['label']}, m8 {rows[f'sg_{c}_m{GE}']['label']}, starts {start2(rows[f'sg_{c}_m6'])}, {start2(rows[f'sg_{c}_m{GE}'])}"
                if es is None or len(es[2]) < 3:
                    print(f"[reading] SG B {B:g} h {h:g} ({c}): " + det, flush=True)
                    continue
                s_, c_, rms = pf.es_fit([x[0] for x in es[2]], [x[1] for x in es[2]])
                pred, bar = s_ * math.log(10.0 ** (6 - GE)), SG_NRMS * math.sqrt(2.0) * rms
                check("SG2", f"B {B:g} h {h:g} ({c}): the second run's start moves out from edge - 1e-6 to edge - 1e-8 by -s ln 100 = {pred:.3f} (#382's fit s = {s_:+.4f}), within {SG_NRMS:g} sqrt 2 rms = {bar:.3f}",
                      g is not None and abs(g - pred) <= bar, det, gate=False)


def analyze_cmd(raw, planted=True, bs=BS):
    global results
    results = []
    pl.results = []
    print(f"settled_mass_prompt_edge.py analyze {raw}: numpy {np.__version__}, mutation {MUT}", flush=True)
    if planted:
        pl.planted_checks(raw)                            # P1 to P4 (#381's, the same reader)
        results.extend((c, ok, True) for c, ok, *_ in pl.results)
        pf.results = []
        pf.planted_P4d(raw)
        results.extend(pf.results)
        planted_edge_checks(raw)
    real_checks(raw, bs, HSV)
    bad = [r for r in results if not r[1] and r[2]]
    print(f"\n{len(results)} checks, failed {sorted({r[0] for r in bad})}; mutation {MUT}", flush=True)
    return 1 if bad else 0


# --------------------------------------------------------------------------------------------------------------------
def main():
    global MUT, PSSRC, HSV, RAWROOT
    if os.name == "nt":                                    # no `resource` on Windows: #285's peak-working-set stub
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    pf.MUT = MUT
    pl.MUT = MUT
    b.MUT = None
    bs = tuple(float(v) for v in o["bs"].split(",")) if "bs" in o else BS
    PSSRC = o.get("ps", "266")
    RAWROOT = o.get("raw")
    HSV = tuple(float(v) for v in o["hs"].split(",")) if "hs" in o else HS
    if cmd == "edge":
        edge_cmd(o["raw"], float(o["B"]), float(o["h"]), float(o.get("X", 30.0)), float(o.get("tol", TOL)))
    elif cmd == "gain":
        gain_cmd(o["raw"], float(o["B"]), float(o["h"]), o["center"])
    elif cmd == "second":
        second_cmd(o["raw"], float(o["B"]), float(o["h"]), o["center"], float(o.get("X", 30.0)))
    elif cmd == "planted_edge":
        planted_edge_cmd(o["kind"], float(o["h"]), o["out"], float(o.get("X", 30.0)))
    elif cmd == "planted":
        pl.planted_cmd(o["kind"], float(o["h"]), o["out"], float(o.get("X", 30.0)), float(o["L"]) if "L" in o else None)
    elif cmd == "table":
        sys.exit(table_cmd(o["raw"], bs))
    elif cmd == "report":
        sys.exit(report_cmd(o["raw"], bs))
    elif cmd == "analyze":
        sys.exit(analyze_cmd(o["raw"], "noplanted" not in o, bs))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
