#!/usr/bin/env python
"""#116, part 2: the counter's blind spot and the dense recount of the strip boxes.

    python near_axis_dense_i116.py --raw=RAW --alias [--mutate=nowindow]       planted control: a double zero just outside a box edge, synthetic F
    python near_axis_dense_i116.py --raw=RAW --plan=BOX                        the slabs and window nodes of BOX (no crate)
    python near_axis_dense_i116.py --raw=RAW --dense=BOX[,BOX] [--grids=24,37] [--mutate=NAME]
                                                                              count BOX again in Im slabs with a dense window around each branch point
    python near_axis_dense_i116.py --raw=RAW --rules [--mutate=ignorethin]    planted control of the grid rule (synthetic grids), exit 1 when it fails
    python near_axis_dense_i116.py --raw=RAW --snapshot                       store the vertical-edge totals of the plain counts (never overwritten)
    python near_axis_dense_i116.py --raw=RAW --edges [--mutate=lose2pi]       the vertical-edge phase totals of every counted box and the EDGE check
    python near_axis_dense_i116.py --raw=RAW --dcollect > OUT                 the tables of both; exit 1 on a check failed or a control not fired
    python near_axis_dense_i116.py --raw=RAW --summary > OUT                  the count of record of each strip, rung by rung; exit 1 while a rung is missing or failing

taylor_polar.count_winding bisects a step while the principal phase step is over 0.4 rad, and with --guard=all checks the midpoint of every
step. A phase that turns by 2 pi inside one step whose two halves agree escapes both. The turn sits next to a branch point of k+- on the cut
Re s = 0 (Im s = 1 - omega for k-, 1 + omega for k+), its width on the line Re s = x is a few times x (7.5 x measured at x = 1.6e-3, A3_r4 right
edge), so at the strips' left edges (x down to 1e-4) it is narrower than the first steps (0.23 in Im s). #116's A3_r4 left edge lost one turn.

The dense recount cuts an upper box [x0, x1] x [y0, y1] at the ends of a window [y_b - 8 x1, y_b + 4 x1] around each branch point y_b inside it.
Each slab is counted by the same count_winding (a closed contour, plant (s - s0) inside it), the window slabs with GRID segments per edge (24 and
then 37, so the window nodes differ), the others with 10. The slabs' windings add (the shared horizontal edges cancel in the sum of closed
contours; every slab's winding is an integer by itself). D is evaluated at the original box's R_s and kept in its jsonl file.

Checks of a dense recount (each can fail; --mutate shows it failing):
  DCOUNT  every slab's winding is within 0.05 of an integer, its planted difference within 0.05 of 1, every phase step under 0.45 rad
  DAGREE  the totals of all completed grids agree to 0.05 (a grid under margin must agree too)
  DMARGIN at least one grid has its smallest margin of any slab, with and without the plant, at least 10 E of the box (E from near_axis_i116's E
          files); a grid under that is reported and does not count (the grids run later with --grids=N are added to the stored ones)
  DSETUP  every evaluation started the scalar plane at the box's R_s
  EDGE    the vertical-edge phase totals (in turns) of the points a count used: (E1) a shared edge of two rungs agrees to 0.1 turns, (E2) the
          totals of one strip change by under 0.25 turns between neighbouring x. A lost 2 pi changes a total by 1 turn.
Controls: --alias (synthetic, expected 0): the plain count at 40 segments returns +1 (the blind spot), the dense recount returns 0 and, with a
double zero inside the window, +2; --mutate=nowindow makes the dense recount the plain count again, and the alias control must then fail;
--mutate=lose2pi adds one turn to a stored edge total and EDGE must fail; reverse, wrongdouble, misplant fail DCOUNT on a box.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
import taylor_polar as TP  # noqa: E402
import near_axis_i116 as N  # noqa: E402

CRIT = dict(WIND=0.05, STEP=0.45, FACTOR=10.0, WLO=8.0, WHI=4.0, BASE=10, GRIDS=(24, 37), E1=0.1, E2=0.25, TIME_LIMIT=48 * 3600.0)
COUNTER_MUTS = ("reverse", "wrongdouble", "misplant")
DENSE_MUTS = COUNTER_MUTS + ("nowindow",)


def branch_points(w):
    return (1.0 - w, 1.0 + w)


def pieces(y0, y1, ybs, x1, window=True):
    """[(a, b, in_window)] covering [y0, y1]: a window [y_b - WLO x1, y_b + WHI x1] around each branch point that meets the box"""
    wins = []
    if window:
        for yb in sorted(ybs):
            a, b = max(y0, yb - CRIT["WLO"] * x1), min(y1, yb + CRIT["WHI"] * x1)
            if b > a:
                if wins and a <= wins[-1][1]:
                    wins[-1] = (wins[-1][0], max(wins[-1][1], b))
                else:
                    wins.append((a, b))
    out, y = [], y0
    for a, b in wins:
        if a > y:
            out.append((y, a, False))
        out.append((a, b, True))
        y = b
    if y < y1:
        out.append((y, y1, False))
    return out


def count_slabs(F, x0, x1, y0, y1, ybs, px, grid, window=True, mutate=None):
    """the box counted in slabs with taylor_polar.count_winding; the points asked are returned (for the edge totals)"""
    asked = set()
    Fa = lambda s: (asked.add(N.ckey(s)), F(s))[1]
    rows = []
    for a, b, win in pieces(y0, y1, ybs, x1, window):
        rc = TP.count_winding(Fa, x0, x1, b, y0=a, nseg=(grid if win else CRIT["BASE"]), guard="all", plant=(px, 0.5 * (a + b)), mutate=mutate)
        rows.append(dict(a=a, b=b, window=win, nseg=(grid if win else CRIT["BASE"]), winding=rc["winding"], maxstep=rc["maxstep"], nmin=rc["nmin"], margin=rc["margin"],
                         plant_diff=rc["plant_diff"], plant_maxstep=rc["plant_maxstep"], plant_margin=rc["plant_margin"], plant_ok=rc["plant_ok"]))
    return rows, asked


def dcount_ok(rows):
    near = all(abs(r["winding"] - round(r["winding"])) < CRIT["WIND"] for r in rows)
    plant = all(r["plant_ok"] and abs(r["plant_diff"] - 1) < CRIT["WIND"] for r in rows)
    steps = all(r["maxstep"] < CRIT["STEP"] and r["plant_maxstep"] < CRIT["STEP"] for r in rows)
    return bool(near and plant and steps)


def grid_checks(grids, E, mut=None):
    """DCOUNT, DAGREE, DMARGIN over the grids of one box, and the grids that count. A grid whose smallest margin is under 10 E is reported and does not
    count; a box counts when at least one grid meets its margin and passes DCOUNT. Every completed grid's total must be an integer and all totals agree,
    thin margin or not, so a grid that is under margin still has to agree."""
    gl = list(grids.values())
    tots = [g["total"] for g in gl]
    bar = CRIT["FACTOR"] * E
    counted = [k for k, g in grids.items() if g["dcount"] and (g["margin"] >= bar or mut == "ignorethin")]
    return dict(DCOUNT=bool(gl) and all(g["dcount"] for g in gl) and all(abs(t - round(t)) < CRIT["WIND"] for t in tots),
                DAGREE=(max(tots) - min(tots) < CRIT["WIND"]) if len(tots) > 1 else None,
                DMARGIN=bool(counted)), counted


def rules_test(mut):
    """planted control of grid_checks on synthetic grids with known answers (exit 1 when an expectation is not met)"""
    E = 3.1e-6
    mk = lambda total, margin, ok=True: dict(total=total, margin=margin, dcount=ok)
    cases = [("both grids meet the margin", {"24": mk(0.0, 1e-3), "37": mk(0.0, 2e-3)}, dict(DCOUNT=True, DAGREE=True, DMARGIN=True), ["24", "37"]),
             ("grid 24 under margin, grid 37 meets it and agrees", {"24": mk(0.0, 1.28e-6), "37": mk(0.0, 1e-3)}, dict(DCOUNT=True, DAGREE=True, DMARGIN=True), ["37"]),
             ("both grids under margin", {"24": mk(0.0, 1.28e-6), "37": mk(0.0, 2.5e-5)}, dict(DCOUNT=True, DAGREE=True, DMARGIN=False), []),
             ("one grid under margin, the other disagrees", {"24": mk(0.0, 1.28e-6), "37": mk(1.0, 1e-3)}, dict(DCOUNT=True, DAGREE=False, DMARGIN=True), ["37"]),
             ("one grid only, under margin", {"24": mk(0.0, 1.28e-6)}, dict(DCOUNT=True, DAGREE=None, DMARGIN=False), []),
             ("one grid only, total 0.3", {"24": mk(0.3, 1e-3)}, dict(DCOUNT=False, DAGREE=None, DMARGIN=True), ["24"])]
    bad = 0
    for name, grids, want, want_counted in cases:
        got, counted = grid_checks(grids, E, mut)
        ok = got == want and counted == want_counted
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}: checks {got}, counted grids {counted}" + ("" if ok else f"  (expected {want}, {want_counted})"))
    if mut:
        print(f"CONTROL {mut}: " + ("fired" if bad else "NOT FIRED"))
    return 1 if bad else 0


def edge_turns(F, asked, x):
    """the sum of the principal phase steps along the points asked on the line Re s = x, from the lowest, in turns"""
    ks = sorted((k for k in asked if abs(k.real - x) < 1e-12), key=lambda k: k.imag)
    tot = 0.0
    for a, b in zip(ks, ks[1:]):
        tot += float(np.angle(F(b) / F(a)))
    return tot / (2 * np.pi), len(ks)


# ---------------------------------------------------------------------------------------------------------------
# planted control
# ---------------------------------------------------------------------------------------------------------------
def alias_control(mut):
    """F = (s - s1)^2 with s1 left of the box by 2e-4 (0.31 x0, as in the scratch run that first showed the blind spot): the box holds no zero and the left
    edge turns by 2 pi within a few times 2e-4. The plain counter must be fooled at 40 segments (at 10 the nodes miss the turn by luck and it counts 0), the dense recount must count 0 on both grids,
    and 2 with a double zero inside the window."""
    x0, x1, y0, y1, w = 6.4e-4, 1.6e-3, 0.23, 2.5, TP.OMEGA
    yb = branch_points(w)[1]
    s1 = complex(x0 - 2.0e-4, yb - 0.4 * x1)
    s2 = complex(1.0e-3, yb + 0.002)
    fails, out = [], {}
    for tag, F, truth in (("outside", lambda s: (s - s1) ** 2, 0), ("inside", lambda s: (s - s1) ** 2 * (s - s2) ** 2, 2)):
        plain = TP.count_winding(F, x0, x1, y1, y0=y0, nseg=40, guard="all", plant=(1.0e-3, 1.2))
        plain10 = TP.count_winding(F, x0, x1, y1, y0=y0, nseg=10, guard="all", plant=(1.0e-3, 1.2))
        rec = dict(truth=truth, plain40=plain["winding"], plain40_maxstep=plain["maxstep"], plain10=plain10["winding"])
        for g in CRIT["GRIDS"]:
            rows, _ = count_slabs(F, x0, x1, y0, y1, branch_points(w), 1.0e-3, g, window=(mut != "nowindow"))
            tot = sum(r["winding"] for r in rows)
            rec[f"dense{g}"] = tot
            rec[f"dense{g}_ok"] = dcount_ok(rows) and abs(tot - truth) < CRIT["WIND"]
            if not rec[f"dense{g}_ok"]:
                fails.append(f"{tag} dense{g}: {tot:+.4f}, truth {truth}")
        out[tag] = rec
        print(f"alias {tag}: truth {truth}, plain 10 segments {plain10['winding']:+.4f}, 40 segments {plain['winding']:+.4f} (max step {plain['maxstep']:.2f}), dense " +
              ", ".join(f"{g}: {rec[f'dense{g}']:+.4f}" for g in CRIT["GRIDS"]), flush=True)
    fooled = abs(out["outside"]["plain40"]) > 0.5
    print(f"alias: the plain counter is {'fooled (blind spot reproduced)' if fooled else 'NOT fooled: the control does not reproduce the blind spot'}")
    ok = fooled and not fails
    if mut:
        print(f"CONTROL {mut}: " + ("fired" if not ok else "NOT FIRED"), flush=True)
        return 1 if not ok else 0
    print("alias control " + ("PASS" if ok else "FAIL: " + "; ".join(fails)), flush=True)
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# dense recount of one box
# ---------------------------------------------------------------------------------------------------------------
def run_dense(bx, stars, outdir, grids, mut, t0):
    snapshot(outdir, stars)
    rs = N.box_rs(bx, stars)
    st = stars[bx["star"]]
    jsonl = os.path.join(outdir, "jsonl_rec", f"{bx['name']}_f64.jsonl")
    F, srv = N.crate_F(bx, stars, "f64", jsonl, rs, t0, limit=CRIT["TIME_LIMIT"])
    ybs = branch_points(st["w"])
    window = mut != "nowindow"
    cm = mut if mut in COUNTER_MUTS else None
    res = dict(box=bx["name"], l=bx["l"], x0=bx["x0"], x1=bx["x1"], y0=bx["y0"], y1=bx["y1"], rs=rs, rs_design=bx["rs_design"], mutate=mut, grids={}, window=window,
               pieces=[dict(a=a, b=b, window=w_) for a, b, w_ in pieces(bx["y0"], bx["y1"], ybs, bx["x1"], window)])
    t_box = time.time()
    prior = {}
    pf = os.path.join(outdir, "results", "dense", bx["name"] + ".json")
    if mut is None and os.path.exists(pf):
        old = json.load(open(pf))
        prior = {k: v for k, v in old["grids"].items() if int(k) not in grids}
        res["grids"].update(prior)
        res["prior_wall"] = old.get("wall_total", 0.0)
        print(f"{bx['name']}: keeping the stored grids {sorted(prior)} and counting {list(grids)} now", flush=True)
    try:
        for g in grids:
            n0 = srv.n
            rows, asked = count_slabs(F, bx["x0"], bx["x1"], bx["y0"], bx["y1"], ybs, bx["plant"][0], g, window=window, mutate=cm)
            tl, nl = edge_turns(F, asked, bx["x0"])
            tr, nr = edge_turns(F, asked, bx["x1"])
            margin = min(min(r["margin"], r["plant_margin"]) for r in rows)
            res["grids"][str(g)] = dict(total=sum(r["winding"] for r in rows), rows=rows, dcount=dcount_ok(rows), margin=margin, phi_left=tl, n_left=nl, phi_right=tr, n_right=nr,
                                        asked=len(asked), n_evaluated=srv.n - n0, wall=time.time() - t_box)
            print(f"{bx['name']} grid {g}: total {res['grids'][str(g)]['total']:+.4f} over {len(rows)} slabs ({sum(r['window'] for r in rows)} window), windings "
                  f"{[round(r['winding'], 4) for r in rows]}, plant diffs {[round(r['plant_diff'], 4) for r in rows]}, max step {max(r['maxstep'] for r in rows):.2f}, "
                  f"margin {margin:.2e}, left edge {tl:+.4f} turns ({nl} pts), right edge {tr:+.4f} turns ({nr} pts), asked {len(asked)}, evaluated now {srv.n - n0}", flush=True)
    except N.BoxTimeout:
        res["stopped"] = "stopped at the wall limit"
    finally:
        rs_seen = list(F.rs_seen.values())
        srv.close()
    res["setup"] = bool(rs_seen) and all(abs(v - rs) <= 1e-9 * rs for v in rs_seen)
    E, parts = N.e_of(outdir, bx["name"])
    res["E"], res["E_parts"] = E, parts
    plain = os.path.join(outdir, "results", "record", bx["name"] + ".json")
    res["plain"] = json.load(open(plain))["crate"]["winding"] if os.path.exists(plain) else None
    res["grids"] = {k: res["grids"][k] for k in sorted(res["grids"], key=int)}
    tots = [g["total"] for g in res["grids"].values()]
    g0 = next(iter(res["grids"].values()), None)
    strip = "".join(bx["group"].split(":")[1:])
    if g0 is not None:
        rows = edge_rows(outdir, stars, force=(bx["name"], g0["phi_left"], g0["phi_right"]))[strip]
        res["edge_fails"] = edge_check(rows, "dense")
    gc, res["counted_grids"] = grid_checks(res["grids"], E)
    res["checks"] = dict(gc, DSETUP=res["setup"], EDGE=not res.get("edge_fails", ["no grid"]))
    res["wall_total"] = res.get("prior_wall", 0.0) + time.time() - t_box
    res["verdict"] = "STOPPED" if res.get("stopped") else ("OK" if all(v is not False for v in res["checks"].values()) and res["grids"] else
                                                          "REPORT " + ",".join(k for k, v in res["checks"].items() if v is False))
    d = os.path.join(outdir, "results", "dense" + (f"_{mut}" if mut else ""))
    os.makedirs(d, exist_ok=True)
    json.dump(res, open(os.path.join(d, bx["name"] + ".json"), "w"), indent=1)
    print(f"{bx['name']} dense: winding {tots}, plain {res['plain']}, E {E:.2e}; checks {res['checks']}  [{res['verdict']}]", flush=True)
    return res


# ---------------------------------------------------------------------------------------------------------------
# EDGE: vertical-edge phase totals of the boxes of a strip
# ---------------------------------------------------------------------------------------------------------------
def stored_edges(outdir, name, stars):
    """(phi_left, phi_right, n_left, n_right) in turns from every point the box's jsonl file holds, or None"""
    bx = next(b for b in N.BOXES if b["name"] == name)
    path = os.path.join(outdir, "jsonl_rec", f"{name}_f64.jsonl")
    if not os.path.exists(path) or not os.path.exists(os.path.join(outdir, "results", "record", name + ".json")):
        return None
    mem = N.stored_F(bx, stars, path, N.box_rs(bx, stars))
    F = lambda s: mem[N.ckey(s)]
    (tl, nl), (tr, nr) = edge_turns(F, set(mem), bx["x0"]), edge_turns(F, set(mem), bx["x1"])
    return tl, tr, nl, nr


def snapshot(outdir, stars):
    """the vertical-edge totals of the plain counts, written once per box and never overwritten (before any dense recount adds points to the jsonl file)"""
    f = os.path.join(outdir, "results", "edges_plain.json")
    cur = json.load(open(f)) if os.path.exists(f) else {}
    for bx in N.BOXES:
        if bx["name"] in cur or bx["group"] not in ("strip:A2", "strip:A3", "strip:B2", "strip:B3"):
            continue
        e = stored_edges(outdir, bx["name"], stars)
        if e is not None:
            cur[bx["name"]] = dict(phi_left=e[0], phi_right=e[1], n_left=e[2], n_right=e[3], taken=time.strftime("%Y-%m-%d %H:%M:%S"))
            print(f"snapshot {bx['name']}: left {e[0]:+.4f} turns ({e[2]} pts), right {e[1]:+.4f} turns ({e[3]} pts)", flush=True)
    json.dump(cur, open(f, "w"), indent=1)
    return cur


def edge_rows(outdir, stars, force=None):
    """per strip, per rung: the totals of the plain count (snapshot) and of the dense recount (first grid); `force` = (box, left, right) replaces the dense totals of one box"""
    out = {}
    f = os.path.join(outdir, "results", "edges_plain.json")
    snap = json.load(open(f)) if os.path.exists(f) else {}
    for strip in N.TOP:
        rows = []
        for bx in N.STRIPS[strip]:
            p = snap.get(bx["name"])
            plain = None if p is None else (p["phi_left"], p["phi_right"])
            f = os.path.join(outdir, "results", "dense", bx["name"] + ".json")
            dense = None
            if os.path.exists(f):
                gs = list(json.load(open(f))["grids"].values())
                if gs:
                    dense = (gs[0]["phi_left"], gs[0]["phi_right"])
            if force and force[0] == bx["name"]:
                dense = (force[1], force[2])
            if plain is None and dense is None:
                continue
            rows.append(dict(box=bx["name"], x0=bx["x0"], x1=bx["x1"], plain=plain, dense=dense))
        out[strip] = rows
    return out


def edge_check(rows, use, mut=None):
    """E1 and E2 on one strip; `use` is 'plain' or 'dense' (dense where it exists, else plain). Returns the list of failures"""
    fails, pts = [], []
    prev = None
    for i, r in enumerate(rows):
        v = r["dense"] if (use == "dense" and r["dense"] is not None) else r["plain"]
        if v is None:
            prev = None
            continue
        pl, pr = v
        if mut == "lose2pi" and r["box"] == (rows[1]["box"] if len(rows) > 1 else rows[0]["box"]):
            pl = pl + 1.0
        if prev is not None and abs(pr - prev[1]) > CRIT["E1"]:
            fails.append(f"E1 {r['box']} right {pr:+.4f} vs {prev[0]} left {prev[1]:+.4f}")
        pts += [(r["x0"], pl), (r["x1"], pr)]
        prev = (r["box"], pl)
    byx = {}
    for x, p in pts:
        byx.setdefault(x, []).append(p)
    xs = sorted(byx)
    mean = [sum(byx[x]) / len(byx[x]) for x in xs]
    for (xa, pa), (xb, pb) in zip(zip(xs, mean), zip(xs[1:], mean[1:])):
        if abs(pb - pa) > CRIT["E2"]:
            fails.append(f"E2 x {xa:g} -> {xb:g}: total {pa:+.4f} -> {pb:+.4f}")
    return fails


def run_edges(outdir, stars, mut):
    rows = edge_rows(outdir, stars)
    base = {use: {strip: edge_check(rs, use) for strip, rs in rows.items()} for use in ("plain", "dense")}
    bad = 0
    print("| box | x0 | x1 | left (turns, stored plain) | right (plain) | left (dense) | right (dense) |")
    print("|---|---|---|---|---|---|---|")
    for strip, rs in rows.items():
        for r in rs:
            f = lambda v, i: "" if v is None else f"{v[i]:+.4f}"
            print(f"| {r['box']} | {r['x0']:g} | {r['x1']:g} | {f(r['plain'], 0)} | {f(r['plain'], 1)} | {f(r['dense'], 0)} | {f(r['dense'], 1)} |")
    fired_any = False
    for use in ("plain", "dense"):
        for strip, rs in rows.items():
            fails = edge_check(rs, use, mut)
            new = [f for f in fails if f not in base[use][strip]]
            if mut and new:
                fired_any = True
            print(f"EDGE {use} {strip}: " + ("ok" if not fails else "FAIL " + "; ".join(fails)) + (f"; new under {mut}: {len(new)}" if mut else ""))
            if fails and not mut and use == "dense":
                bad += 1
    if mut:
        print(f"CONTROL {mut}: " + ("fired" if fired_any else "NOT FIRED"))
        return 1 if fired_any else 0
    return 1 if bad else 0


def plan(bx, stars):
    st = stars[bx["star"]]
    ps = pieces(bx["y0"], bx["y1"], branch_points(st["w"]), bx["x1"])
    print(f"{bx['name']}: Re {bx['x0']}..{bx['x1']}, Im {bx['y0']}..{bx['y1']}, R_s {N.box_rs(bx, stars):.1f}, branch points {branch_points(st['w'])}")
    for a, b, w_ in ps:
        print(f"  Im {a:.6f}..{b:.6f}  {'window' if w_ else 'plain '}  spacing at grids {', '.join(f'{(b - a) / g:.2e}' for g in CRIT['GRIDS']) if w_ else (b - a) / CRIT['BASE']}")


def dcollect(outdir, stars):
    print("# #116 part 2: dense recount of the strip boxes (slabs with a dense window at each branch point), f64, --guard=all, plant (s - s0) in every slab")
    print("| box | l | R_s | plain winding | dense winding (grids) | slab windings (first grid) | max step | margin by grid | E | margin / 10 E (counted grids) | evaluations | wall (h, all runs) | checks (EDGE: the whole strip's totals now) | verdict |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    bad = 0
    d = os.path.join(outdir, "results", "dense")
    erows = edge_rows(outdir, stars)
    for bx in N.BOXES:
        f = os.path.join(d, bx["name"] + ".json")
        if not os.path.exists(f):
            continue
        r = json.load(open(f))
        r["E"], _ = N.e_of(outdir, bx["name"])
        gs = r["grids"]
        if gs and not r.get("stopped") and not r["mutate"]:
            gc, counted = grid_checks(gs, r["E"])
            r["checks"].update(gc)
            r["checks"]["EDGE"] = not edge_check(erows["".join(bx["group"].split(":")[1:])], "dense")
            r["verdict"] = "OK" if all(v is not False for v in r["checks"].values()) else "REPORT " + ",".join(k for k, v in r["checks"].items() if v is False)
        tot = ", ".join(f"{g}: {v['total']:+.4f}" for g, v in gs.items())
        g0 = next(iter(gs.values())) if gs else None
        counted = counted if (gs and not r.get("stopped") and not r["mutate"]) else list(gs)
        gm = min((gs[k]["margin"] for k in counted), default=max((v["margin"] for v in gs.values()), default=float("nan")))
        ms = max((max(x["maxstep"] for x in v["rows"]) for v in gs.values()), default=float("nan"))
        ev = sum(v["n_evaluated"] for v in gs.values())
        print(f"| {r['box']} | {r['l']} | {r['rs']:.1f} | {'' if r['plain'] is None else format(r['plain'], '+.4f')} | {tot} | "
              f"{[round(x['winding'], 3) for x in g0['rows']] if g0 else ''} | {ms:.2f} | {', '.join(f"{k}: {v['margin']:.2e}" for k, v in gs.items())} | {r['E']:.2e} | {gm / (10 * r['E']):.1f} | {ev} | {r.get('wall_total', max(v['wall'] for v in gs.values())) / 3600:.2f} | "
              f"{' '.join(k + '=' + ('n/a' if v is None else 'ok' if v else 'FAIL') for k, v in r['checks'].items())} | {r['verdict']} |")
        bad += r["verdict"] != "OK"
    return 1 if bad else 0


def summary(outdir, stars):
    """per strip, the count of record of each rung (A boxes: the dense recount; B boxes: the plain count) and the strip's sum; a rung counts only when its checks hold,
    its margin is at least 10 E and the strip's EDGE holds. Exit 1 when any rung of a strip is not counted."""
    erows = edge_rows(outdir, stars)
    print("# #116: the count of record per strip (zeros minus poles of D, upper half plane; the lower half mirrors it), the sliver Re s < 1e-4 not covered")
    print("| strip | l | Im s | rung | Re s | R_s | count | from | margin / 10 E | state |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    bad = 0
    walls = []
    for strip in N.TOP:
        edge_ok = not edge_check(erows[strip], "dense")
        tot, allc = 0, True
        pw = dw = 0.0
        for bx in N.STRIPS[strip]:
            rung = bx["name"].split("_")[1]
            reg = f"{bx['x0']:g}-{bx['x1']:g}"
            dpath = os.path.join(outdir, "results", "dense", bx["name"] + ".json")
            ppath = os.path.join(outdir, "results", "record", bx["name"] + ".json")
            E, _ = N.e_of(outdir, bx["name"])
            w, src, ratio, note = None, "", float("nan"), ""
            if os.path.exists(ppath):
                pw += (json.load(open(ppath)).get("crate") or {}).get("wall_sum", 0.0) / 3600
            if os.path.exists(dpath):
                r = json.load(open(dpath))
                dw += r.get("wall_total", 0.0) / 3600
                gs = r["grids"]
                if gs and not r.get("stopped"):
                    gc, counted = grid_checks(gs, E)
                    ratio = min((gs[k]["margin"] for k in counted), default=max(g["margin"] for g in gs.values())) / (CRIT["FACTOR"] * E)
                    ck = dict(r["checks"], EDGE=edge_ok, **gc)
                    note = "ok" if all(v is not False for v in ck.values()) else "FAIL " + ",".join(k for k, v in ck.items() if v is False)
                    w = round(gs[counted[0] if counted else next(iter(gs))]["total"])
                    src = f"dense, {len(gs)} grid" + ("s" if len(gs) > 1 else "") + ("" if len(counted) == len(gs) else f" (counted: {', '.join(counted) or 'none'})")
            if w is None and bx["name"].startswith("B") and os.path.exists(ppath):
                r = json.load(open(ppath))
                if r.get("crate"):
                    ratio = r["margin_used"] / (CRIT["FACTOR"] * E)
                    ok = r["verdict"] == "OK" and ratio >= 1.0 and edge_ok
                    note = "ok" if ok else f"FAIL {r['verdict']}" + ("" if ratio >= 1.0 else " MARGIN") + ("" if edge_ok else " EDGE")
                    w, src = round(r["crate"]["winding"]), "plain"
            counted = w is not None and note == "ok"
            allc &= counted
            tot += w if counted else 0
            print(f"| {strip} | {bx['l']} | {bx['y0']}-{bx['y1']} | {rung} | {reg} | {N.box_rs(bx, stars):.0f} | {'' if w is None else w} | {src} | {ratio:.1f} | {note or 'not run'} |")
        print(f"| **{strip}** | | | | 1e-4-{N.TOP[strip]:g} | | **{tot if allc else 'not counted'}** | | | {'all six rungs counted' if allc else 'rungs missing or failing'} |")
        bad += not allc
        walls.append((strip, pw, dw))
    print()
    print("| strip | plain count wall (h) | dense recount wall (h) | both |")
    print("|---|---|---|---|")
    for strip, pw, dw in walls:
        print(f"| {strip} | {pw:.1f} | {dw:.1f} | {pw + dw:.1f} |")
    print(f"| **all** | {sum(x[1] for x in walls):.1f} | {sum(x[2] for x in walls):.1f} | **{sum(x[1] + x[2] for x in walls):.1f}** |")
    return 1 if bad else 0


def main():
    args = sys.argv[1:]
    opt = dict(a[2:].split("=", 1) for a in args if a.startswith("--") and "=" in a)
    raw = opt.get("raw", os.path.join(HERE, "..", "..", "..", "negative-mass-raw"))
    outdir = opt.get("out-dir", os.path.join(raw, "I116-rpi5"))
    mut = opt.get("mutate")
    N.TP.CBIN = opt.get("bin", N.DEFAULT_BIN)
    grids = tuple(int(g) for g in opt.get("grids", ",".join(map(str, CRIT["GRIDS"]))).split(","))
    if "--alias" in args:
        return alias_control(mut)
    if "--rules" in args:
        return rules_test(mut)
    stars = json.load(open(os.path.join(outdir, "stars.json")))
    if "plan" in opt:
        for nm in opt["plan"].split(","):
            plan(next(b for b in N.BOXES if b["name"] == nm), stars)
        return 0
    if "--snapshot" in args:
        snapshot(outdir, stars)
        return 0
    if "--edges" in args:
        return run_edges(outdir, stars, mut)
    if "--dcollect" in args:
        return dcollect(outdir, stars)
    if "--summary" in args:
        return summary(outdir, stars)
    if "dense" in opt:
        if not os.path.exists(TP.CBIN):
            sys.exit(f"no crate binary {TP.CBIN}")
        TP.print_features(TP.CBIN, args)
        t0 = time.time()
        print(f"# near_axis_dense_i116.py: start {time.strftime('%Y-%m-%d %H:%M:%S')}, load average {os.getloadavg()[0]:.2f}, grids {grids}, mutate = {mut}, crate {TP.CBIN}", flush=True)
        bad = fired = 0
        for nm in opt["dense"].split(","):
            bx = next(b for b in N.BOXES if b["name"] == nm)
            r = run_dense(bx, stars, outdir, grids, mut, t0)
            bad += r["verdict"] != "OK"
        if mut:
            bad_any = bad > 0
            print(f"CONTROL {mut}: " + ("fired" if bad_any else "NOT FIRED"))
            return 1 if bad_any else 0
        return 1 if bad else 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
