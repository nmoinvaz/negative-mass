#!/usr/bin/env python
"""#116: the zeros of D in the strips next to the imaginary axis that #5's boxes could not reach, counted with the crate's complex lane.

    python near_axis_i116.py --raw=RAW --stars                   the stars by the crate and by the scipy path -> RAW/I116-rpi5/stars.json
    python near_axis_i116.py --raw=RAW --list                    the boxes (region, plant, expected count, R_s)
    python near_axis_i116.py --raw=RAW --boxes=a,b [--lane=f64]  count the boxes -> results/record/<box>.json (evaluations kept in jsonl_rec/)
    python near_axis_i116.py --raw=RAW --boxes=a --mutate=NAME   a control on the boxes: every targeted check must fail (exit 1)
    python near_axis_i116.py --raw=RAW --boxes=a --evalcmp=dd|zf the box's points again in dd, or with the Zerilli start radius x ZFAC -> results/E/
    python near_axis_i116.py --raw=RAW --cmp=NAME                the crate against scipy at points of a strip (control b: c274_5000, c274_10000; c116_10000_e12 at rtol 1e-12) -> results/cmp/
    python near_axis_i116.py --raw=RAW --c188=scipy|compare      control c: winding2.py at rtol 1e-12 on one short strip, then its count against the crate's f64 and dd -> results/c188/
    python near_axis_i116.py --raw=RAW --mirror [--mutate=noconj]  D(conj s) = conj D(s) at 9 points of three boxes -> results/mirror/
    python near_axis_i116.py --raw=RAW --collect > OUT           the tables; exit 1 on a check failed, a box missing or a control not fired (a box held only by a dense recount is not missing here)
    (add --sub=dev to a counting or control run: its results and evaluations go to results_dev/, jsonl_dev/;
     --bin=PATH is the crate binary, --features=NAME exits 1 unless it reports exactly NAME)

A box is counted as winding2.py counts it (upper box, not doubled): D from the crate's `dserve` at the fixed scalar start radius
R_s = r_m + 40 / (min Re k on the contour), winding2's phase strip applied in double precision, the counter of taylor_polar.py at
--guard=all with a plant (s - s0) in the same evaluations. The crate integrates along real r with s on the principal sheet of k±;
the cut Re s = 0 above Im s = 1 - omega is not crossed, so a strip box has x0 > 0.

Checks per box (each can fail; --mutate shows each failing):
  INPUT   R_s of the design (rs_design) equals the one computed here, to 0.051.
  SETUP   every evaluation of the box started the scalar plane at R_s (the crate's r_s field).
  COUNT   the winding is within 0.05 of an integer (and of `expect` when the box has one), the planted difference within 0.05 of 1,
          every phase step under 0.45 rad.
  MARGIN  the smallest distance of a compared quantity from its threshold (0.4, 0.4, 0.1 rad), without and with the plant, is at least
          10 E, E = max(3.1e-6 rad, f64 against dd, Zerilli start radius x 3, crate against scipy where measured). Decided in --collect.
Controls (each must fail the check it targets; exit 1 when one does not):
  reverse, wrongdouble, misplant, onesided   the counter's own, on the stored evaluations of a box (the count or the plant check fails)
  conj_s     evaluate D(conj s): the count flips sign or breaks (the COUNT control; run as a full count on the Mini boxes and the c188 box)
  jsign, star_eps, rs_shift, strip_off   the crate's evaluation at eight stored points per box; they fail the stored-value (E) check.
             strip_off cannot change a count: the strip is single valued on a closed contour, it only sets the phase steps. Its full
             count is reported on the Mini boxes and is not required to fail.
  kmin_shift R_s one percent off the frozen design value: INPUT fails.
"""
import json
import subprocess
import os
import statistics
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import taylor_polar as TP  # noqa: E402

CRIT = dict(WIND=0.05, STEP=0.45, PH_FLOOR=3.1e-6, FACTOR=10.0, TIME_LIMIT=48 * 3600.0, FULL_LIMIT=900.0, NCTL=8, RS_TOL=0.051, ZFAC=3.0, NE=6, AGREE=1e-3)
COUNTER_MUTS = ("reverse", "wrongdouble", "misplant", "onesided")
EVAL_MUTS = ("jsign", "star_eps", "rs_shift", "strip_off", "conj_s")
FULL_MUTS = ("conj_s", "strip_off")
COUNT_MUTS = ("conj_s",)
ALL_MUTS = COUNTER_MUTS + EVAL_MUTS + ("kmin_shift",)
DEFAULT_BIN = os.path.join(TP.CRATE, "target", "i116", "release", "taylor_polar")

STARS = {
    "campaign": dict(w=TP.OMEGA, eps=TP.EPS, lam=TP.LAM, mu=TP.MU, rm=TP.R_M["base"], extra={}),
    "mini": dict(w=0.853087, eps=1.0, lam=0.0, mu=0.0, rm=None, extra=dict(phiclo=0.05, phichi=0.1, flip=1, zguess=2.1, rnorm=60, rclass=100)),
}


def B(name, star, l, x0, x1, y0, y1, plant, expect=None, rs_design=None, group="strip", rsmult=40.0):
    return dict(name=name, star=star, l=l, x0=x0, x1=x1, y0=y0, y1=y1, plant=tuple(plant), expect=expect, rs_design=rs_design, group=group, rsmult=rsmult)


# Mini BS I (omega 0.853087, l = 2), boxes below the cut threshold 1 - omega = 0.1469, straddling Re s = 0; plants at Re s = 1e-3.
# The four zeros of #5 are at Im s 0.119519, 0.131605, 0.137308, 0.140372. A development run of this driver found more in the same series:
# the edges 0.1412, 0.1428 and 0.1438 and the extra boxes (z5, z6, all6) were set after it, from scipy polishes of zeros 5 and 6 (polish_zero.py --mini). The first three boxes are #5's.
MINI = [
    B("mini_a", "mini", 2, -2e-4, 0.1, 0.09, 0.125, (1e-3, 0.105), 1, group="mini"),
    B("mini_b", "mini", 2, -2e-4, 0.1, 0.09, 0.14, (1e-3, 0.105), 3, group="mini"),
    B("mini_c", "mini", 2, -2e-4, 0.1, 0.1225, 0.14, (1e-3, 0.1345), 2, group="mini"),
    B("mini_d", "mini", 2, -2e-4, 0.1, 0.1225, 0.1285, (1e-3, 0.125), 0, group="mini"),
    B("mini_z2", "mini", 2, -2e-4, 0.1, 0.1285, 0.1345, (1e-3, 0.1325), 1, group="mini"),
    B("mini_z3", "mini", 2, -2e-4, 0.1, 0.1345, 0.139, (1e-3, 0.137), 1, group="mini"),
    B("mini_z4", "mini", 2, -2e-4, 0.1, 0.139, 0.1412, (1e-3, 0.1401), 1, group="mini"),
    B("mini_all4", "mini", 2, -2e-4, 0.1, 0.09, 0.1412, (1e-3, 0.105), 4, group="mini"),
    B("mini_z5", "mini", 2, -2e-4, 0.1, 0.1412, 0.1428, (1e-3, 0.1420), 1, group="mini5"),
    B("mini_z6", "mini", 2, -2e-4, 0.1, 0.1428, 0.1438, (1e-3, 0.1433), 1, group="mini5"),
    B("mini_all6", "mini", 2, -2e-4, 0.1, 0.09, 0.1438, (1e-3, 0.105), 6, group="mini5"),
]
PILOT = [B("pilot_a2", "campaign", 2, 0.005, 0.01, 0.23, 2.5, (0.007, 1.2), None, group="pilot")]

# the ladder: rung 1 is the top one; each rung is an upper box counted at its own R_s from its lower edge, and the counts add
EDGES = [0.008, 0.004, 0.0016, 6.4e-4, 2.56e-4, 1e-4]    # lower edges of rungs 2 .. 7 below the first rung's 0.008
TOP = {"A2": 0.01, "A3": 0.03, "B2": 0.03, "B3": 0.03}
STRIP_IM = {"A": (0.23, 2.5), "B": (2.5, 6.0)}
PLANT_IM = {"A": 1.2, "B": 4.1}


def ladder(strip):
    """boxes of one strip: rung i spans [lo_i, hi_i]; the plant is at Re s = 1e-3 in the rung that contains it, else at the geometric mean"""
    tag, l = strip[0], int(strip[1])
    y0, y1 = STRIP_IM[tag]
    his = [TOP[strip]] + EDGES[:-1]
    los = EDGES
    out = []
    for i, (lo, hi) in enumerate(zip(los, his), start=1):
        px = 1e-3 if lo < 1e-3 < hi else float(f"{(lo * hi) ** 0.5:.2g}")
        out.append(B(f"{strip}_r{i}", "campaign", l, lo, hi, y0, y1, (px, PLANT_IM[tag]), None, group="strip:" + strip))
    return out


STRIPS = {k: ladder(k) for k in TOP}
C188 = B("c188_short", "campaign", 2, 0.03, 0.034, 1.1, 1.3, (0.032, 1.2), group="c188")
BOXES = MINI + PILOT + [C188] + [b for k in TOP for b in STRIPS[k]]

# R_s of every box, frozen at the design commit from `--list` (r_m + 40 / min Re k, rounded to 0.1); INPUT compares the computed R_s with it
RS_DESIGN = {
    "mini_a": 227.2,
    "mini_b": 375.8,
    "mini_c": 375.8,
    "mini_d": 244.5,
    "mini_z2": 289.8,
    "mini_z3": 353.7,
    "mini_z4": 409.8,
    "mini_all4": 409.8,
    "mini_z5": 476.5,
    "mini_z6": 542.2,
    "mini_all6": 542.2,
    "pilot_a2": 7638.5,
    "c188_short": 1189.9,
    "A2_r1": 4783.1,
    "A2_r2": 9542.1,
    "A2_r3": 23819.1,
    "A2_r4": 59511.6,
    "A2_r5": 148742.8,
    "A2_r6": 380744.0,
    "A3_r1": 4783.1,
    "A3_r2": 9542.1,
    "A3_r3": 23819.1,
    "A3_r4": 59511.6,
    "A3_r5": 148742.8,
    "A3_r6": 380744.0,
    "B2_r1": 4969.1,
    "B2_r2": 9914.1,
    "B2_r3": 24749.1,
    "B2_r4": 61836.5,
    "B2_r5": 154555.2,
    "B2_r6": 395623.7,
    "B3_r1": 4969.1,
    "B3_r2": 9914.1,
    "B3_r3": 24749.1,
    "B3_r4": 61836.5,
    "B3_r5": 154555.2,
    "B3_r6": 395623.7,
}
for _b in BOXES:
    _b["rs_design"] = RS_DESIGN[_b["name"]]
assert len(RS_DESIGN) == len(BOXES)


class BoxTimeout(Exception):
    pass


class CrateStopped(Exception):
    """the mutated crate itself failed to return a D"""


def ckey(s):
    return TP.ckey(s)


def kmin_of(bx, w, mut=None):
    ks = lambda s: (np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2))
    x0, x1, y0, y1 = bx["x0"], bx["x1"], bx["y0"], bx["y1"]
    c = [x0 + 1j * y for y in np.linspace(y0, y1, 200)] + [x + 1j * y1 for x in np.linspace(x0, x1, 200)]
    c += [x1 + 1j * y for y in np.linspace(y0, y1, 200)] + [x + 1j * y0 for x in np.linspace(x0, x1, 200)]
    k = float(min(min(k.real for k in ks(z)) for z in c))
    return k * 1.01 if mut == "kmin_shift" else k


def strip_phase(s, rs, rm, w, mut=None):
    if mut == "strip_off":
        return complex(1.0)
    kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
    return complex(np.exp(-1j * ((kp + km) * (rs - rm) + (kp + km + s) * rm).imag))


# ---------------------------------------------------------------------------------------------------------------
# stars
# ---------------------------------------------------------------------------------------------------------------
def crate_star(name):
    import subprocess
    st = STARS[name]
    kw = [f"omega={st['w']!r}", f"eps={float(st['eps'])!r}", f"lam={st['lam']!r}", f"mu={st['mu']!r}"] + [f"{k}={v}" for k, v in st["extra"].items()]
    p = subprocess.run(["nice", "-n", "10", TP.CBIN, "star"] + kw, capture_output=True, text=True, check=True)
    return json.loads(p.stdout.splitlines()[0])


def scipy_star(name):
    import background as B_
    from polar_solver import PolarProblem
    if name == "campaign":
        st = B_.solve_star(TP.OMEGA, TP.EPS)
        P = PolarProblem(st, 2)
    else:
        import mini_bs as mb
        st = mb.star_from_shoot(0.08)
        for _ in range(3):
            st = B_.solve_star(0.853087, +1, guess=st, R=st.R)
        P = PolarProblem(st, 2, LAM=0.0, MU=0.0)
    return st, P


def make_stars(outdir, names):
    out = {}
    for name in names:
        t = time.time()
        o = crate_star(name)
        t_crate = time.time() - t
        t = time.time()
        st, P = scipy_star(name)
        rm = float(P.rm)
        out[name] = dict(w=STARS[name]["w"], eps=STARS[name]["eps"], lam=STARS[name]["lam"], mu=STARS[name]["mu"], pc=o["pc"], zc=o["zc"], rm=rm, crate_phic=o["phic"], crate_alpha_c=o["alpha_c"],
                         scipy_phic=st.phic, scipy_alpha_c=st.alpha_c, scipy_M=st.M, scipy_R=st.R, scipy_r0=st.r0, t_scipy=time.time() - t, t_crate=t_crate)
        print(f"star {name}: r_m {rm!r}, crate phi_c {o['phic']:.12e} alpha_c {o['alpha_c']:.12e}, scipy phi_c {st.phic:.12e} alpha_c {st.alpha_c:.12e} M {st.M:.6f}", flush=True)
    json.dump(out, open(os.path.join(outdir, "stars.json"), "w"), indent=1)


# ---------------------------------------------------------------------------------------------------------------
# evaluation
# ---------------------------------------------------------------------------------------------------------------
class Lazy:
    """the crate's `dserve`, started at the first point the jsonl file does not hold; a new evaluation is appended to the file"""

    def __init__(self, make, jsonl):
        self.make, self.jsonl, self.srv, self.n, self.mem = make, jsonl, None, 0, {}
        if jsonl and os.path.exists(jsonl):
            for line in open(jsonl):
                o = json.loads(line)
                self.mem[(o["re"], o["im"])] = o

    @property
    def setup(self):
        return self.srv.setup if self.srv else {}

    def eval(self, s):
        k = (s.real, s.imag)
        if k not in self.mem:
            if self.srv is None:
                self.srv = self.make()
            self.mem[k] = self.srv.eval(s)
            self.n += 1
        return self.mem[k]

    def close(self):
        if self.srv:
            self.srv.close()


def box_rs(bx, stars, mut=None):
    st = stars[bx["star"]]
    return st["rm"] + bx["rsmult"] / kmin_of(bx, st["w"], mut)


def crate_F(bx, stars, lane, jsonl, rs, t0, mut=None, zfac=1.0, limit=None):
    """F(s) = D(s) of the crate with winding2's phase strip; F.walls and F.rs_seen record each evaluation"""
    st = stars[bx["star"]]
    rs_int = rs + (1.0 if mut == "rs_shift" else 0.0)
    TP.MUTATE = mut if mut in ("jsign", "star_eps") else None
    mk = lambda: TP.Server("dserve", jsonl, lane=lane, l=bx["l"], rsfix=repr(rs_int), zfac=repr(zfac), rm=repr(st["rm"]), omega=repr(st["w"]),
                           eps=repr(float(st["eps"])), lam=repr(st["lam"]), mu=repr(st["mu"]), pc=st["pc"], zc=st["zc"])
    srv = Lazy(mk, jsonl)
    walls, rs_seen = {}, {}

    def F(s):
        if limit is not None and time.time() - t0 > limit:
            raise BoxTimeout()
        s = ckey(s)
        o = srv.eval(s.conjugate() if mut == "conj_s" else s)
        walls[s] = o["wall"]
        rs_seen[s] = o["r_s"]
        return complex(o["d_f64"][0], o["d_f64"][1]) * strip_phase(s, rs, st["rm"], st["w"], mut)
    F.walls, F.rs_seen = walls, rs_seen
    return F, srv


def phase_diff(a, b):
    return abs(float(np.angle(a / b)))


def stored_F(bx, stars, jsonl, rs):
    """the evaluations of a jsonl file as a function of s (None where the file lacks the point)"""
    st = stars[bx["star"]]
    mem = {}
    for line in open(jsonl):
        o = json.loads(line)
        s = ckey(complex(o["re"], o["im"]))
        mem[s] = complex(o["d_f64"][0], o["d_f64"][1]) * strip_phase(s, rs, st["rm"], st["w"])
    return mem


def pick_points(mem, n):
    ks = sorted((k for k in mem if abs(k.imag) > 1e-9), key=lambda c: (c.real, c.imag))
    step = max(1, len(ks) // n)
    return ks[::step][:n]


# ---------------------------------------------------------------------------------------------------------------
# one box
# ---------------------------------------------------------------------------------------------------------------
def count_args(bx):
    return dict(x0=bx["x0"], x1=bx["x1"], y1=bx["y1"], y0=bx["y0"], guard="all", plant=bx["plant"])


def finish(res, checks, t_box, stopped=False):
    res["wall_total"] = time.time() - t_box
    res["verdict"] = "NOT RUN" if stopped else ("OK" if all(checks.values()) else "REPORT " + ",".join(k for k, v in checks.items() if not v))
    return res


def count_checks(bx, rc, rs, F):
    near = abs(rc["winding"] - round(rc["winding"])) < CRIT["WIND"]
    ok_exp = bx["expect"] is None or abs(rc["winding"] - bx["expect"]) < CRIT["WIND"]
    count = bool(near and ok_exp and rc["plant_ok"] and abs(rc["plant_diff"] - 1) < CRIT["WIND"] and rc["maxstep"] < CRIT["STEP"] and rc["plant_maxstep"] < CRIT["STEP"])
    setup = bool(F.rs_seen) and all(abs(v - rs) <= 1e-9 * rs for v in F.rs_seen.values())
    return count, setup


def run_box(bx, stars, lane, jdir, mut, t_global):
    t_box = time.time()
    st = stars[bx["star"]]
    rs_ok = box_rs(bx, stars)
    rs = box_rs(bx, stars, mut)
    checks = {}
    res = dict(box=bx["name"], star=bx["star"], l=bx["l"], x0=bx["x0"], x1=bx["x1"], y0=bx["y0"], y1=bx["y1"], plant=list(bx["plant"]), expect=bx["expect"],
               rs=rs, rm=st["rm"], rs_design=bx["rs_design"], mutate=mut, lane=lane, group=bx["group"])
    checks["INPUT"] = bx["rs_design"] is None or abs(rs - bx["rs_design"]) <= CRIT["RS_TOL"]
    if mut == "kmin_shift":
        res.update(checks=checks, fired=not checks["INPUT"], effect=f"R_s {rs:.1f} against the design's {bx['rs_design']}")
        return finish(res, checks, t_box)
    jsonl = os.path.join(jdir, f"{bx['name']}_{lane}.jsonl")
    cm = mut if mut in COUNTER_MUTS else None
    args = dict(count_args(bx), mutate=cm)
    if mut in EVAL_MUTS:
        return eval_mut(bx, stars, lane, jsonl, rs_ok, rs, mut, res, checks, t_box)
    F, srv = crate_F(bx, stars, lane, jsonl, rs, t_box, limit=CRIT["TIME_LIMIT"])
    asked = set()
    Fa = lambda s: (asked.add(ckey(s)), F(s))[1]
    try:
        try:
            rc = TP.count_winding(Fa, **args)
        except BoxTimeout:
            res.update(stopped="stopped at the wall limit", checks=checks, evaluated=srv.n)
            return finish(res, checks, t_box, stopped=True)
    finally:
        srv.close()
    walls = sorted(F.walls.values())
    margin = min(rc["margin"], rc["plant_margin"])
    count, setup = count_checks(bx, rc, rs, F)
    checks["COUNT"], checks["SETUP"] = count, setup
    res.update(crate=dict(rc, asked=len(asked), n_evaluated_now=srv.n, wall_sum=sum(walls), wall_median=statistics.median(walls), wall_max=walls[-1],
                          t_star=srv.setup.get("t_star", 0.0), t_table=srv.setup.get("t_table", 0.0)),
               margin_used=margin, checks=checks)
    if cm:
        res["fired"] = not checks["COUNT"]
        res["effect"] = f"plant difference {rc['plant_diff']:+.4f}, winding {rc['winding']:+.4f}, expected {bx['expect']}"
        if cm == "onesided":
            res["fired"] = None
    return finish(res, checks, t_box)


def eval_mut(bx, stars, lane, jsonl, rs_ok, rs, mut, res, checks, t_box):
    """a control that mutates the crate's evaluation: eight stored points, and on the Mini boxes the full count of conj_s and strip_off"""
    if not os.path.exists(jsonl):
        raise RuntimeError(f"{bx['name']}: no stored evaluations {jsonl}; count the box first")
    mem = stored_F(bx, stars, jsonl, rs_ok)
    jd = os.path.dirname(jsonl)
    tag = os.path.basename(jd)[len("jsonl_"):]
    rec = os.path.join(os.path.dirname(jd), "results" + ("" if tag == "rec" else "_" + tag), "record", bx["name"] + ".json")
    if not os.path.exists(rec):
        raise RuntimeError(f"{bx['name']}: no counted record {rec}; count the box first")
    keys = pick_points(mem, CRIT["NCTL"])
    F, srv = crate_F(bx, stars, lane, None, rs, t_box, mut=mut, limit=CRIT["FULL_LIMIT"])
    try:
        try:
            ph = [phase_diff(F(k), mem[k]) for k in keys]
        except (RuntimeError, ValueError, EOFError, OSError) as e:
            raise CrateStopped(f"{type(e).__name__}: {str(e)[:160]}")
        full = None
        if mut in FULL_MUTS and bx["group"] in ("mini", "c188"):
            try:
                rc = TP.count_winding(F, **count_args(bx))
                count, _ = count_checks(bx, rc, rs, F)
                full = dict(winding=rc["winding"], plant_diff=rc["plant_diff"], maxstep=rc["maxstep"], count_ok=count)
            except BoxTimeout:
                full = dict(stopped=True)
    finally:
        srv.close()
    E = max(CRIT["PH_FLOOR"], max(ph))
    margin = json.load(open(rec))["margin_used"]
    checks["MARGIN"] = margin >= CRIT["FACTOR"] * E
    fired = not checks["MARGIN"]
    if full is not None and mut in COUNT_MUTS:
        checks["COUNT"] = bool(full.get("count_ok", False))
        fired = fired and not checks["COUNT"]
    res.update(agree=dict(n=len(keys), ph_max=max(ph)), E=E, margin_used=margin, full=full, checks=checks, fired=fired,
               effect=f"{len(keys)} stored points: phase {max(ph):.2e} rad (max); margin {margin} against 10 E = {CRIT['FACTOR'] * E:.2e}"
                      + (f"; full count {full}" if full else ""))
    return finish(res, checks, t_box)


def box_line(r):
    if "crate" not in r:
        return f"{r['box']}: {r.get('effect', r.get('stopped', ''))}  [{r['verdict']}]"
    c = r["crate"]
    return (f"{r['box']} (l={r['l']}, Re {r['x0']}..{r['x1']}, Im {r['y0']}..{r['y1']}, R_s {r['rs']:.1f}): winding {c['winding']:+.4f}, max step {c['maxstep']:.2f}, min|D| {c['nmin']:.2e}, "
            f"plant {c['plant_diff']:+.4f} (step {c['plant_maxstep']:.2f}); margin {c['margin']:.2e}, with plant {c['plant_margin']:.2e}; asked {c['asked']}, evaluated now "
            f"{c['n_evaluated_now']}, crate wall {c['wall_sum']:.1f} s; checks {' '.join(k + '=' + ('ok' if v else 'FAIL') for k, v in r['checks'].items())}  [{r['verdict']}]")


# ---------------------------------------------------------------------------------------------------------------
# E: dd and Zerilli start radius, at points of a counted box
# ---------------------------------------------------------------------------------------------------------------
def choose_points(mem, n):
    """the smallest |F|, then spread over the sorted points (not on the real axis)"""
    ks = [k for k in mem if abs(k.imag) > 1e-9]
    small = sorted(ks, key=lambda k: abs(mem[k]))[:max(1, n // 2)]
    spread = pick_points({k: mem[k] for k in ks}, n - len(small))
    out = []
    for k in small + spread:
        if k not in out:
            out.append(k)
    return out


def run_evalcmp(bx, stars, kind, jdir, edir, t_global, npts):
    t_box = time.time()
    rs = box_rs(bx, stars)
    jsonl = os.path.join(jdir, f"{bx['name']}_f64.jsonl")
    mem = stored_F(bx, stars, jsonl, rs)
    keys = choose_points(mem, npts)
    lane, zfac = ("dd", 1.0) if kind == "dd" else ("f64", CRIT["ZFAC"])
    j2 = os.path.join(edir, f"{bx['name']}__{kind}.jsonl")
    F, srv = crate_F(bx, stars, lane, j2, rs, t_box, zfac=zfac)
    rows = []
    try:
        for k in keys:
            d = F(k)
            rows.append(dict(re=k.real, im=k.imag, phase=phase_diff(d, mem[k]), modulus=abs(abs(d) / abs(mem[k]) - 1), abs_f=abs(mem[k]), wall=F.walls[k]))
            print(f"{bx['name']} {kind}: s = {k.real:.6g} + {k.imag:.6g}i  phase {rows[-1]['phase']:.3e}  modulus {rows[-1]['modulus']:.3e}  wall {rows[-1]['wall']:.1f} s", flush=True)
    finally:
        srv.close()
    res = dict(box=bx["name"], kind=kind, rs=rs, lane=lane, zfac=zfac, ph_max=max(r["phase"] for r in rows), mod_max=max(r["modulus"] for r in rows), points=rows,
               wall_total=time.time() - t_box)
    json.dump(res, open(os.path.join(edir, f"{bx['name']}__{kind}.json"), "w"), indent=1)
    return res


# ---------------------------------------------------------------------------------------------------------------
# the crate against scipy (controls b and c)
# ---------------------------------------------------------------------------------------------------------------
# #274's comparison: five points at l = 2 and three at l = 3 near the left edges of the strips, at the R_s of the rungs
# (rung 1 is 4783 (A) and 4969 (B), rung 2 is 9542 and 9914; 5000 and 10000 are #274's round numbers)
CMP = {
    "c274_5000": dict(rs=5000.0, rtol=1e-8, covers=["A2_r1", "A3_r1", "B2_r1", "B3_r1"],
                      pts=[(2, 0.0082, 0.5), (2, 0.0095, 1.2), (2, 0.0150, 1.9), (2, 0.0100, 3.0), (2, 0.0200, 5.0), (3, 0.0082, 0.8), (3, 0.0120, 2.2), (3, 0.0200, 4.0)]),
    "c274_10000": dict(rs=10000.0, rtol=1e-8, covers=["A2_r2", "A3_r2", "B2_r2", "B3_r2"],
                       pts=[(2, 0.0042, 0.5), (2, 0.0055, 1.2), (2, 0.0070, 1.9), (2, 0.0048, 3.0), (2, 0.0060, 5.0), (3, 0.0042, 0.8), (3, 0.0058, 2.2), (3, 0.0050, 4.0)]),
    "c116_10000_e12": dict(rs=10000.0, rtol=1e-12, covers=[], pts=[(2, 0.0048, 3.0), (3, 0.0058, 2.2)]),
}


def scipy_D(l, rs, rtol):
    import background as B_
    from polar_solver import PolarProblem
    st = B_.solve_star(TP.OMEGA, TP.EPS)
    P = PolarProblem(st, l, rtol=rtol)
    P.Rs_fixed = rs
    return P


def run_cmp(name, stars, jdir, edir, mut=None):
    spec = CMP[name]
    st = stars["campaign"]
    t0 = time.time()
    rows = []
    path = os.path.join(jdir, f"cmp_{name}_scipy.jsonl")
    mem = {}
    if os.path.exists(path):
        for line in open(path):
            o = json.loads(line)
            mem[(o["l"], o["re"], o["im"])] = o
    Ps = {}
    for l, x, y in spec["pts"]:
        s = complex(x, y)
        if (l, x, y) not in mem:
            if l not in Ps:
                Ps[l] = scipy_D(l, spec["rs"], spec["rtol"])
            t = time.time()
            d = Ps[l].D(s) * strip_phase(s, spec["rs"], Ps[l].rm, st["w"])
            mem[(l, x, y)] = dict(l=l, re=x, im=y, d=[d.real, d.imag], wall=time.time() - t, rm=float(Ps[l].rm))
            open(path, "a").write(json.dumps(mem[(l, x, y)]) + "\n")
            print(f"{name}: scipy l={l} s={x}+{y}i  {mem[(l, x, y)]['wall']:.0f} s", flush=True)
    for l in sorted({p[0] for p in spec["pts"]}):
        bx = dict(name=f"cmp_{name}_l{l}", star="campaign", l=l, rsmult=40.0)
        F, srv = crate_F(bx, stars, "f64", os.path.join(jdir, f"cmp_{name}_l{l}_f64{'_' + mut if mut else ''}.jsonl"), spec["rs"], t0, mut=mut)
        try:
            for (ll, x, y), o in sorted(mem.items()):
                if ll != l:
                    continue
                s = complex(x, y)
                dc = F(s)
                ds = complex(*o["d"])
                rows.append(dict(l=l, re=x, im=y, phase=phase_diff(dc, ds), modulus=abs(abs(dc) / abs(ds) - 1), abs_d=abs(dc), wall_scipy=o["wall"], wall_crate=F.walls[ckey(s)]))
        finally:
            srv.close()
    res = dict(name=name, rs=spec["rs"], rtol=spec["rtol"], covers=spec["covers"], points=rows, ph_max=max(r["phase"] for r in rows), mod_max=max(r["modulus"] for r in rows),
               wall_total=time.time() - t0, mutate=mut)
    res["agree"] = res["ph_max"] < CRIT["AGREE"] and res["mod_max"] < CRIT["AGREE"]
    for r in rows:
        print(f"{name}: l={r['l']} s = {r['re']} + {r['im']}i  phase {r['phase']:.3e}  modulus {r['modulus']:.3e}  scipy {r['wall_scipy']:.0f} s  crate {r['wall_crate']:.1f} s", flush=True)
    print(f"{name}: crate against scipy {'AGREE' if res['agree'] else 'DISAGREE'} (bar {CRIT['AGREE']:g} in phase and modulus), largest phase {res['ph_max']:.3e}, modulus {res['mod_max']:.3e}", flush=True)
    json.dump(res, open(os.path.join(edir, f"{name}{'__' + mut if mut else ''}.json"), "w"), indent=1)
    return res


# ---------------------------------------------------------------------------------------------------------------
# the collector and the driver
# ---------------------------------------------------------------------------------------------------------------
def e_of(outdir, name, base="results"):
    E, parts = CRIT["PH_FLOOR"], {}
    for kind in ("dd", "zf"):
        f = os.path.join(outdir, base, "E", f"{name}__{kind}.json")
        if os.path.exists(f):
            parts[kind] = json.load(open(f))["ph_max"]
            E = max(E, parts[kind])
    for f in sorted(os.listdir(os.path.join(outdir, base, "cmp"))) if os.path.isdir(os.path.join(outdir, base, "cmp")) else []:
        r = json.load(open(os.path.join(outdir, base, "cmp", f)))
        if name in r.get("covers", []) and not r.get("mutate"):
            parts["scipy:" + r["name"]] = r["ph_max"]
            E = max(E, r["ph_max"])
    return E, parts


def collect(outdir, boxes, base="results"):
    rec = {}
    d = os.path.join(outdir, base, "record")
    for bx in boxes:
        f = os.path.join(d, bx["name"] + ".json")
        if os.path.exists(f):
            rec[bx["name"]] = json.load(open(f))
    boxes = [bx for bx in boxes if bx["group"] != "pilot" or bx["name"] in rec]
    bad = 0
    print("# #116: the near-axis strips counted with the crate's complex lane (f64), --guard=all, upper boxes, plant (s - s0)")
    print("| box | star | l | region | R_s | winding | expected | plant diff | max step | min abs D | margin | margin with plant | E | margin / 10 E | evaluations | wall (h) | checks | verdict |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for bx in boxes:
        r = rec.get(bx["name"])
        if r is None and os.path.exists(os.path.join(outdir, base, "dense", bx["name"] + ".json")):
            print(f"| {bx['name']} | {bx['star']} | {bx['l']} | Re [{bx['x0']}, {bx['x1']}], Im [{bx['y0']}, {bx['y1']}] | | | | | | | | | | | | | | no plain count, dense recount only (`near_axis_dense_i116.py --dcollect` decides) |")
            continue
        if r is None:
            print(f"| {bx['name']} | {bx['star']} | {bx['l']} | | | | | | | | | | | | | | | **not run: no record** |")
            bad += 1
            continue
        c = r.get("crate")
        reg = f"Re [{r['x0']}, {r['x1']}], Im [{r['y0']}, {r['y1']}]"
        if c is None:
            print(f"| {r['box']} | {r['star']} | {r['l']} | {reg} | {r['rs']:.1f} | | | | | | | | | | | | | **{r['verdict']}** {r.get('stopped', '')} |")
            bad += 1
            continue
        E, parts = e_of(outdir, bx["name"], base)
        ratio = r["margin_used"] / (CRIT["FACTOR"] * E)
        checks = dict(r["checks"], MARGIN=ratio >= 1.0)
        ok = all(checks.values())
        bad += not ok
        print(f"| {r['box']} | {r['star']} | {r['l']} | {reg} | {r['rs']:.1f} | {c['winding']:+.4f} | {r['expect']} | {c['plant_diff']:+.4f} | {c['maxstep']:.2f} | {c['nmin']:.2e} | "
              f"{c['margin']:.2e} | {c['plant_margin']:.2e} | {E:.2e} | {ratio:.1f} | {c['asked']} | {c['wall_sum'] / 3600:.2f} | "
              f"{' '.join(k + '=' + ('ok' if v else 'FAIL') for k, v in checks.items())} | {'OK' if ok else 'REPORT ' + ','.join(k for k, v in checks.items() if not v)} |")
    print()
    dd = [(bx["name"], json.load(open(os.path.join(d, bx["name"] + "_dd.json")))) for bx in boxes if os.path.exists(os.path.join(d, bx["name"] + "_dd.json"))]
    if dd:
        print("| box | f64 winding | dd winding | f64 plant diff | dd plant diff | f64 margin | dd margin | dd evaluations | dd wall (h) | counts equal |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for n, r in dd:
            a, c = rec[n]["crate"], r["crate"]
            eq = abs(a["winding"] - c["winding"]) < CRIT["WIND"] and abs(a["plant_diff"] - c["plant_diff"]) < CRIT["WIND"]
            bad += not eq
            print(f"| {n} | {a['winding']:+.4f} | {c['winding']:+.4f} | {a['plant_diff']:+.4f} | {c['plant_diff']:+.4f} | {a['margin']:.2e} | {c['margin']:.2e} | {c['asked']} | {c['wall_sum'] / 3600:.2f} | {'yes' if eq else 'NO'} |")
        print()
    strips = {}
    for bx in boxes:
        if bx["group"] == "strip":
            strips.setdefault(bx["name"].split("_")[0], []).append(bx)
    if strips:
        print("| strip | l | Im s | rung (Re s from-to) | winding | verdict | margin / 10 E |")
        print("|---|---|---|---|---|---|---|")
        for sn, bl in strips.items():
            tot, contiguous = 0, True
            for bx in sorted(bl, key=lambda b: b["name"]):
                r = rec.get(bx["name"])
                if r is None or r.get("crate") is None:
                    contiguous = False
                    print(f"| {sn} | {bx['l']} | {bx['y0']}-{bx['y1']} | {bx['name'].split('_')[1]} ({bx['x0']}-{bx['x1']}) | not run | | |")
                    continue
                E, _ = e_of(outdir, bx["name"], base)
                ratio = r["margin_used"] / (CRIT["FACTOR"] * E)
                ok = r["verdict"] == "OK" and ratio >= 1.0
                w = round(r["crate"]["winding"]) if ok else None
                contiguous = contiguous and ok
                if contiguous:
                    tot += w
                print(f"| {sn} | {bx['l']} | {bx['y0']}-{bx['y1']} | {bx['name'].split('_')[1]} ({bx['x0']}-{bx['x1']}) | {r['crate']['winding']:+.4f} | {'OK' if ok else 'REPORT'} | {ratio:.1f} |")
            lo = min((b["x0"] for b in sorted(bl, key=lambda b: b["name"]) if rec.get(b["name"]) and rec[b["name"]].get("crate") and rec[b["name"]]["verdict"] == "OK"), default=None)
            print(f"| **{sn}** | | | zeros minus poles over the contiguous counted rungs, Re s from {lo} | **{tot}** | | |")
        print()
    cdir = os.path.join(outdir, base, "cmp")
    if os.path.isdir(cdir):
        print("| comparison | l | Re s | Im s | abs D (crate) | phase difference (rad) | modulus difference | scipy wall (s) | crate wall (s) |")
        print("|---|---|---|---|---|---|---|---|---|")
        for n in sorted(os.listdir(cdir)):
            r = json.load(open(os.path.join(cdir, n)))
            if r.get("mutate"):
                continue
            for q in r["points"]:
                print(f"| {r['name']} (R_s {r['rs']:g}, rtol {r['rtol']:g}) | {q['l']} | {q['re']} | {q['im']} | {q['abs_d']:.3e} | {q['phase']:.2e} | {q['modulus']:.2e} | {q['wall_scipy']:.0f} | {q['wall_crate']:.1f} |")
        print()
        cm = [json.load(open(os.path.join(cdir, n))) for n in sorted(os.listdir(cdir))]
        for r in cm:
            print(f"cmp {r['name']}" + (f" mutate {r['mutate']}" if r.get("mutate") else "") + f": {'AGREE' if r['agree'] else 'DISAGREE'}, largest phase {r['ph_max']:.3e}, modulus {r['mod_max']:.3e}" +
                  (f"; control {'NOT FIRED' if r['agree'] else 'fired'}" if r.get("mutate") else ""))
            if r.get("mutate") and r["agree"] or (not r.get("mutate") and not r["agree"]):
                bad += 1
        print()
    for nm in ("mirror", "mirror_noconj"):
        f = os.path.join(outdir, base, "mirror", nm + ".json")
        if os.path.exists(f):
            r = json.load(open(f))
            print(f"mirror {r.get('mutate') or ''}: {len(r['points'])} points, {r['failed']} outside {r['tol']:g}")
    cc = os.path.join(outdir, base, "c188")
    if os.path.isdir(cc):
        for n in sorted(os.listdir(cc)):
            r = json.load(open(os.path.join(cc, n)))
            print(f"c188 {r.get('mutate') or 'record'}: scipy winding {r['scipy']['winding']:+.4f} plant {r['scipy']['plant_diff']:+.4f} margin {r['scipy']['margin']:.2e} ({r['n_scipy']} points); " +
                  "; ".join(f"{k}: winding {v['winding']:+.4f} plant {v['plant_diff']:+.4f} margin {v['margin']:.2e} phase max {v['phase_max']:.2e} median {v['phase_median']:.2e} modulus max {v['modulus_max']:.2e} ({v['n_common']} common)"
                            for k, v in r["lanes"].items()) + f"; verdict {r['verdict']}")
            if not r.get("mutate") and r["verdict"] != "OK":
                bad += 1
    ctl = {}
    for m in ALL_MUTS:
        dm = os.path.join(outdir, base, m)
        if os.path.isdir(dm):
            ctl[m] = {n[:-5]: json.load(open(os.path.join(dm, n))) for n in os.listdir(dm) if n.endswith(".json")}
    bad_ctl = []
    if ctl:
        print("| control | boxes fired | not fired | n/a | checks that failed (boxes) |")
        print("|---|---|---|---|---|")
        for m, rs_ in ctl.items():
            fired = [n for n, r in rs_.items() if r.get("fired") is True]
            na = [n for n, r in rs_.items() if r.get("fired") is None]
            nf = [n for n, r in rs_.items() if r.get("fired") is False]
            bad_ctl += [f"{m} on {n}" for n in nf]
            by = {}
            for n in fired:
                for k, v in rs_[n].get("checks", {}).items():
                    if v is False:
                        by[k] = by.get(k, 0) + 1
            print(f"| `{m}` | {len(fired)} of {len(rs_) - len(na)} | {', '.join(nf) if nf else 'none'} | {len(na)} | {', '.join(f'{k} {v}' for k, v in sorted(by.items())) or 'n/a'} |")
    print()
    print(f"RESULT: {len(boxes) - bad} of {len(boxes)} boxes OK" + ("" if not bad_ctl else f"; controls NOT fired: {', '.join(bad_ctl)}"))
    return 1 if (bad or bad_ctl) else 0


def c188_dir(outdir):
    d = os.path.join(outdir, "c188")
    os.makedirs(d, exist_ok=True)
    return d


def run_c188_scipy(bx, stars, outdir):
    """winding2.py itself on the box at rtol 1e-12, its pickle cache and log kept in RAW/c188"""
    st = stars[bx["star"]]
    d = c188_dir(outdir)
    cmd = [sys.executable, "-u", os.path.join(HERE, "winding2.py"), str(int(st["eps"])), repr(st["w"]), str(bx["l"]), repr(bx["x0"]), repr(bx["x1"]), repr(bx["y1"]),
           f"--y0={bx['y0']!r}", f"--plant={bx['plant'][0]!r},{bx['plant'][1]!r}", f"--cachedir={d}"]
    env = dict(os.environ, RTOL="1e-12", OMP_NUM_THREADS="1")
    log = os.path.join(d, f"winding2_{bx['name']}.log")
    with open(log, "a") as f:
        f.write("# " + " ".join(cmd) + "  RTOL=1e-12\n")
        f.flush()
        rc = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
        f.write(f"# exit {rc}\n")
    open(os.path.join(d, f"winding2_{bx['name']}.rc"), "w").write(str(rc))
    return rc


def run_c188_compare(bx, stars, outdir, jdir, rroot, mut=None):
    """control (c): equal counts of winding2.py (rtol 1e-12) and the crate in f64 and dd, and the phase difference at the common points"""
    import glob
    import pickle
    import re
    st = stars[bx["star"]]
    d = c188_dir(outdir)
    log = open(os.path.join(d, f"winding2_{bx['name']}.log")).read()
    m = re.search(r"RESULT .*winding = ([+-][0-9.]+) .*margin ([0-9.e+-]+) rad", log)
    q = re.search(r"PLANTED .*difference ([+-][0-9.]+).*(PASS|FAIL).*margin ([0-9.e+-]+) rad", log)
    if not (m and q):
        raise RuntimeError("the scipy count has not finished: no RESULT and PLANTED line in its log")
    sc = dict(winding=float(m.group(1)), margin=float(m.group(2)), plant_diff=float(q.group(1)), plant=q.group(2), plant_margin=float(q.group(3)))
    pk = glob.glob(os.path.join(d, "winding2_cache_*.pkl"))
    assert len(pk) == 1, pk
    cache = {ckey(k): v for k, v in pickle.load(open(pk[0], "rb")).items()}
    rs = box_rs(bx, stars)
    out = dict(box=bx["name"], rs=rs, scipy=sc, n_scipy=len(cache), lanes={}, mutate=mut)
    ok = allcnt = allph = True
    for lane in ("f64", "dd"):
        rec = os.path.join(rroot, "record", bx["name"] + ("" if lane == "f64" else "_dd") + ".json")
        r = json.load(open(rec))
        c = r["crate"]
        mem = stored_F(bx, stars, os.path.join(jdir, f"{bx['name']}_{lane}.jsonl"), rs)
        common = sorted(set(mem) & set(cache), key=lambda z: (z.real, z.imag))
        ph = [phase_diff(mem[k].conjugate() if mut == "cmp_conj" else mem[k], cache[k]) for k in common]
        mod = [abs(abs(mem[k]) / abs(cache[k]) - 1) for k in common]
        cnt = abs(c["winding"] - sc["winding"]) < CRIT["WIND"] and abs(c["plant_diff"] - sc["plant_diff"]) < CRIT["WIND"]
        mg = min(c["margin"], c["plant_margin"])
        pok = bool(ph) and mg >= CRIT["FACTOR"] * max(max(ph), CRIT["PH_FLOOR"])
        out["lanes"][lane] = dict(winding=c["winding"], plant_diff=c["plant_diff"], margin=mg, n_crate=len(mem), n_common=len(common),
                                  phase_max=max(ph) if ph else None, phase_median=statistics.median(ph) if ph else None,
                                  modulus_max=max(mod) if mod else None, counts_equal=cnt, margin_over_10_phase=pok)
        ok = ok and cnt and pok
        allcnt = allcnt and cnt
        allph = allph and pok
    out["checks"] = dict(COUNTS_EQUAL=allcnt, PHASE=allph)
    out["verdict"] = "OK" if ok else ("REPORT COUNT" if not allcnt else "REPORT PHASE")
    os.makedirs(os.path.join(rroot, "c188"), exist_ok=True)
    json.dump(out, open(os.path.join(rroot, "c188", bx["name"] + (f"__{mut}" if mut else "") + ".json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    return out




def run_mirror(bxs, stars, rroot, mut=None, tol=1e-12):
    """D(conj s) = conj D(s) at points of a box, both evaluated by the crate (the lower strips are counted as the mirror of the upper ones).
    --mutate=noconj compares D(conj s) with D(s): it must fail."""
    pts = {"mini_z4": [complex(-4e-6, 0.1405), complex(1e-3, 0.14), complex(0.05, 0.1398), complex(-1e-4, 0.1410)],
           "A2_r1": [complex(0.009, 1.2), complex(0.0085, 0.5), complex(0.0095, 2.3)],
           "B2_r1": [complex(0.012, 4.1), complex(0.009, 5.5)]}
    out, bad = [], 0
    for bx in bxs:
        rs = box_rs(bx, stars)
        F, srv = crate_F(bx, stars, "f64", None, rs, time.time())
        try:
            for z in pts[bx["name"]]:
                a, b = F(z), F(z.conjugate())
                ref = a if mut == "noconj" else a.conjugate()
                rel = abs(b - ref) / abs(a)
                out.append(dict(box=bx["name"], s=[z.real, z.imag], rel=rel, ok=rel <= tol))
                bad += rel > tol
                print(f"{bx['name']} s = {z}: D(s) {a:.6e}, D(conj s) {b:.6e}, relative |D(conj s) - conj D(s)| {rel:.3e}  {'ok' if rel <= tol else 'FAIL'}", flush=True)
        finally:
            srv.close()
    d = os.path.join(rroot, "mirror")
    os.makedirs(d, exist_ok=True)
    json.dump(dict(mutate=mut, tol=tol, points=out, failed=bad), open(os.path.join(d, f"mirror{'_' + mut if mut else ''}.json"), "w"), indent=1)
    if mut:
        print(f"CONTROL {mut}: " + ("fired" if bad else "NOT FIRED"))
        return 1 if bad else 0
    print(f"MIRROR: {len(out) - bad} of {len(out)} points within {tol:g}")
    return 1 if bad else 0


def main():
    args = sys.argv[1:]
    opt = dict(a[2:].split("=", 1) for a in args if a.startswith("--") and "=" in a)
    raw = opt.get("raw", os.path.join(HERE, "..", "..", "..", "negative-mass-raw"))
    outdir = opt.get("out-dir", os.path.join(raw, "I116-rpi5"))
    lane = opt.get("lane", "f64")
    mut = opt.get("mutate")
    sub = opt.get("sub")
    TP.CBIN = opt.get("bin", DEFAULT_BIN)
    boxes = BOXES
    if "boxes" in opt:
        want = opt["boxes"].split(",")
        assert all(w in [b["name"] for b in BOXES] for w in want), want
        boxes = [b for b in BOXES if b["name"] in want]
    if "--list" in args:
        stars = json.load(open(os.path.join(outdir, "stars.json")))
        for b in boxes:
            print(f"{b['name']}|{b['star']}|l={b['l']}|Re [{b['x0']}, {b['x1']}] Im [{b['y0']}, {b['y1']}]|plant {b['plant']}|expect {b['expect']}|R_s {box_rs(b, stars):.1f}|design {b['rs_design']}")
        print(f"{len(boxes)} boxes")
        return 0
    if "--stars" in args:
        make_stars(outdir, opt.get("names", "campaign,mini").split(","))
        return 0
    if "--collect" in args:
        return collect(outdir, BOXES if "boxes" not in opt else boxes, "results" + (f"_{sub}" if sub else ""))
    if not os.path.exists(TP.CBIN):
        sys.exit(f"no crate binary {TP.CBIN}")
    TP.print_features(TP.CBIN, args)
    stars = json.load(open(os.path.join(outdir, "stars.json")))
    jdir = os.path.join(outdir, "jsonl_" + (sub or "rec"))
    rroot = os.path.join(outdir, "results" + (f"_{sub}" if sub else ""))
    os.makedirs(jdir, exist_ok=True)
    t0 = time.time()
    if "c188" in opt:
        bx = next(b for b in BOXES if b["name"] == "c188_short")
        if opt["c188"] == "scipy":
            return run_c188_scipy(bx, stars, outdir)
        r = run_c188_compare(bx, stars, outdir, jdir, rroot, mut)
        if mut:
            print(f"CONTROL {mut}: " + ("NOT FIRED" if r["verdict"] == "OK" else "fired"))
            return 0 if r["verdict"] == "OK" else 1
        return 0 if r["verdict"] == "OK" else 1
    if "--mirror" in args:
        return run_mirror([b for b in BOXES if b["name"] in ("mini_z4", "A2_r1", "B2_r1")], stars, rroot, mut)
    if "cmp" in opt:
        edir = os.path.join(rroot, "cmp")
        os.makedirs(edir, exist_ok=True)
        bad = 0
        for nm in opt["cmp"].split(","):
            r = run_cmp(nm, stars, jdir, edir, mut)
            bad += (not r["agree"]) if not mut else r["agree"]
        if mut:
            print(f"CONTROL {mut}: " + ("fired" if not bad else "NOT FIRED"))
        return 1 if bad and not mut else (0 if bad else 1) if mut else 0
    if "evalcmp" in opt:
        edir = os.path.join(rroot, "E")
        os.makedirs(edir, exist_ok=True)
        for bx in boxes:
            run_evalcmp(bx, stars, opt["evalcmp"], jdir, edir, t0, int(opt.get("npts", CRIT["NE"])))
        return 0
    CRIT["TIME_LIMIT"] = float(opt.get("limit", CRIT["TIME_LIMIT"]))
    print(f"# near_axis_i116.py: start {time.strftime('%Y-%m-%d %H:%M:%S')}, load average {os.getloadavg()[0]:.2f}, lane {lane}, boxes {[b['name'] for b in boxes]}, mutate = {mut}, "
          f"crate {TP.CBIN}", flush=True)
    rdir = os.path.join(rroot, mut or "record")
    os.makedirs(rdir, exist_ok=True)
    bad = na = 0
    for bx in boxes:
        try:
            r = run_box(bx, stars, lane, jdir, mut, t0)
        except Exception as e:
            if mut in EVAL_MUTS and isinstance(e, CrateStopped):
                r = dict(box=bx["name"], verdict=f"REPORT MARGIN (the mutated crate stopped: {type(e).__name__})", checks={"MARGIN": False}, mutate=mut, fired=True,
                         effect=f"the mutated crate stopped ({e}), no D")
            else:
                r = dict(box=bx["name"], verdict=f"NOT RUN: {type(e).__name__}: {str(e)[:200]}", checks={"RUN": False}, mutate=mut)
        json.dump(r, open(os.path.join(rdir, bx["name"] + ("" if lane == "f64" or mut else "_" + lane) + ".json"), "w"), indent=1)
        print(box_line(r) + (f"  FIRED={r.get('fired')}  {r.get('effect', '')}" if mut and "fired" in r else ""), flush=True)
        if mut:
            bad += r.get("fired") is False or "RUN" in r.get("checks", {})
            na += r.get("fired") is None
        else:
            bad += r["verdict"] != "OK"
    if mut:
        if na == len(boxes):
            print(f"CONTROL {mut}: NOT APPLICABLE to these boxes (it changes the planted factor of a symmetric box only; no strip here is symmetric), not counted as a control")
            return 0
        print(f"CONTROL {mut}: " + ("fired on every box it applies to, as it must" if not bad else f"NOT FIRED or not run on {bad} box rows") + (f" ({na} boxes not applicable)" if na else ""))
        return 0 if bad else 1
    print(f"SUMMARY: {len(boxes) - bad} of {len(boxes)} boxes OK, {bad} not OK or not run; {time.time() - t0:.0f} s")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
