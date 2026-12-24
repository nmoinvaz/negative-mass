#!/usr/bin/env python
"""#293: the 30 Z boxes of #126's list (zerilli_zeros.py --guard=all) recounted with the crate's f64 complex lane as a second evaluator.

    python recount_i293.py --raw=RAW --list                       the box list (job, source, region, stored result)
    python recount_i293.py --raw=RAW [--boxes=a,b] [--sub=dev]    count the boxes (default: all 30, the pilot first) -> OUT/results/record/<box>.json (resumes: a box with a record is kept)
    python recount_i293.py --raw=RAW --flat [--boxes=a,b]         the planted truth: Mext = 0 on every box -> OUT/results/flat/<box>.json
    python recount_i293.py --raw=RAW --dd [--boxes=a,b]           the dd lane at eight stored points per box, against the f64 records and the stored values -> OUT/results/dd/<box>.json
    python recount_i293.py --raw=RAW --mutate=NAME[,NAME]         a control on every box (or --boxes): exit 1, every targeted check must fire
    python recount_i293.py --raw=RAW --collect > OUT              the tables of the records, the flat runs and the controls; exit 1 on a box not OK, not run, or a control not fired

RAW is a checkout of negative-mass-raw (I126-rpi5 holds jobs.txt, the logs and the caches of zerilli_zeros.py's runs at --guard=all; I274-mac holds
stars.json, the crate's star for each (omega, eps) and r_m). OUT (--out-dir, default RAW/I293-negative-mass-sprite2) holds the results.
Each box is counted as zerilli_zeros.py counts it: its eps, omega, l, region, --y0, --zfac, --plant and --guard=all, R_z = r_m + zfac (40 + 20 l)/|s|_min + 50
with its 401-point rule, F(s) = y1(r_m) from the crate's `zserve` (no phase strip: the counted function is y1), the counter of taylor_polar.py
(count_winding, a copy of winding2's count() with the margins).

Per box (each check can fail; --mutate shows each failing):
  INPUT   R_z and r_m computed here equal the log's (1 and 2 decimals), the crate's M_ext equals the log's Mext (6 decimals).
  STORED  the counter on the stored cache alone (no crate) reproduces the log's winding, max steps and min|Z| as printed and the planted check, and asks no point the cache lacks.
  REAL    for a symmetric box, y1 at the two real corners is real with one sign (zerilli_zeros.py's count check).
  VALUE   the crate's y1 against the stored one at every stored point: modulus within 1e-6.
  COUNT   the counter with the crate: winding within 0.05 of the stored one, the planted difference within 0.05 of the stored expectation, every phase step under 0.45 rad.
  MARGIN  the smallest distance of any compared quantity from its threshold (0.4, 0.4, 0.1 rad), without the plant and with it, is at least 10 E,
          E = max(1e-9 rad, the largest |arg(crate / stored)| over the stored points).
Flat (--flat): Mext = 0 on every box: the count must be 0 and the plant returned, q at three contour points equal to 1/r_m + s k_l'(s r_m)/k_l(s r_m) to 1e-8 (FLATQ).
Controls: reverse, wrongdouble, misplant, onesided (the counter's own): COUNT and STORED must fail (onesided is the identity in an upper box);
zlshift, zksign, znonorm, zrz_near, zstart_sign, mext0, star_eps (the crate's, eight stored points per box): VALUE or MARGIN must fail; rz_scale (R_z 1 percent off), mext_shift (M_ext 1 percent off): INPUT must fail; real_flip (the sign of y1 at x1 flipped): REAL must fail;
flat_zlshift, flat_reverse (on --flat): FLATQ, COUNT must fail.
"""
import json
import os
import pickle
import re
import statistics
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
from scipy.special import spherical_kn  # noqa: E402
import taylor_polar as TP  # noqa: E402

CRIT = dict(WIND=0.05, STEP=0.45, MOD=1e-6, PH_FLOOR=1e-9, FACTOR=10.0, TIME_LIMIT=1200.0, NCTL=8, RZ_TOL=0.051, RM_TOL=0.0051, M_TOL=5.1e-7, FLATQ=1e-8)
COUNTER_MUTS = ("reverse", "wrongdouble", "misplant", "onesided")
EVAL_MUTS = ("zlshift", "zksign", "znonorm", "zrz_near", "zstart_sign", "mext0", "star_eps")
FLAT_MUTS = ("flat_zlshift", "flat_reverse")
ALL_MUTS = COUNTER_MUTS + EVAL_MUTS + ("rz_scale", "mext_shift", "real_flip") + FLAT_MUTS
# controls declared in the design not to fire on a box (their effect there is below the bar); any other non-fire is a discrepancy
EXPECT_NO = {("onesided", "s2_l2"), ("zrz_near", "h2_l2"), ("mext0", "h1_l2"), ("mext0", "h2_l2"), ("mext0", "s3_l2")}
FOLDER = "I126-rpi5"
PILOT = "n1_l6"
SRC_NOTE = {"I121-win": "#121", "I124-rpi5": "#124"}

RESULT_RE = re.compile(r"RESULT (\S+): zeros of Z\(r_m; s\) in Re s∈\[(\S+),(\S+)\], (?:\|Im s\|≤(\S+)|Im s∈\[(\S+),(\S+)\]): winding = ([+-]\d+\.\d+)  "
                       r"\(max phase step ([\d.]+) rad, min\|Z\| (\S+), (\d+) evaluations")
HEAD_RE = re.compile(r"(\S+): r_m = ([\d.]+), Mext = ([+-][\d.]+), R_z = ([\d.]+) \(\|s\|_min = (\S+)\)")
PLANT_RE = re.compile(r"\[(PASS|FAIL)\] plant: s0 = \((\S+)\), expected (\d), counted ([+-]\d+\.\d+) \(max step ([\d.]+) rad\)")
COUNT_RE = re.compile(r"\[(PASS|FAIL)\] count: winding ([+-]\d+\.\d+), max step ([\d.]+) rad")


class BoxTimeout(Exception):
    pass


def ckey(s):
    return TP.ckey(s)


# ---------------------------------------------------------------------------------------------------------------
# the boxes: #126's job list and logs
# ---------------------------------------------------------------------------------------------------------------
def parse_args(argstr):
    tok = argstr.split()
    pos = [t for t in tok if not t.startswith("--")]
    opt = dict(t[2:].split("=", 1) for t in tok if t.startswith("--") and "=" in t)
    flag = {t[2:] for t in tok if t.startswith("--") and "=" not in t}
    eps, w, l = int(pos[0]), float(pos[1]), int(pos[2])
    x0, x1, y1 = (float(a) for a in pos[3:6])
    y0 = float(opt.get("y0", 0.0))
    zfac = float(opt.get("zfac", 1.0))
    plant = tuple(float(a) for a in opt["plant"].split(","))
    assert opt.get("guard") == "all", argstr
    assert not (flag & {"flat", "axis"}) and "mutate" not in opt, argstr
    sym = (y0 == 0.0)
    tag = (f"eps{eps:+d}_w{w}_l{l}_{x0}_{x1}_{y1}" + ("" if sym else f"_y0{y0}") + ("" if zfac == 1.0 else f"_z{zfac:g}"))
    return dict(eps=eps, w=w, l=l, x0=x0, x1=x1, y1=y1, y0=y0, zfac=zfac, plant=plant, sym=sym, tag=tag)


def load_boxes(raw):
    """the 30 `z_*` lines of I126-rpi5/jobs.txt that are boxes (not z_flat, z_mut_*)"""
    boxes = []
    for line in open(os.path.join(raw, FOLDER, "jobs.txt")):
        f = line.rstrip("\n").split("|")
        if len(f) < 4 or f[1] != "zerilli_zeros.py":
            continue
        if "--flat" in f[2] or "--mutate=" in f[2]:
            continue
        bx = parse_args(f[2])
        bx.update(name=f[0][2:], source=f[3], job=f[0], argstr=f[2], log=os.path.join(raw, FOLDER, f[0] + ".log"),
                  cache_file=os.path.join(raw, FOLDER, "cache", f"zerilli_zeros_cache_{bx['tag']}.pkl"))
        boxes.append(bx)
    order = [PILOT] + [b["name"] for b in boxes if b["name"] != PILOT]
    return sorted(boxes, key=lambda b: order.index(b["name"]))


def stored_log(bx):
    text = open(bx["log"], encoding="utf-8").read()
    head, res, pl, cnt = HEAD_RE.findall(text), RESULT_RE.findall(text), PLANT_RE.findall(text), COUNT_RE.findall(text)
    assert len(head) == 1 and len(res) == 1 and len(pl) == 1 and len(cnt) == 1, (bx["name"], len(head), len(res), len(pl), len(cnt))
    assert "all checks passed" in text, (bx["name"], "the stored run did not pass its checks")
    h, r, p, c = head[0], res[0], pl[0], cnt[0]
    assert p[0] == "PASS" and c[0] == "PASS" and h[0] == bx["tag"] and r[0] == bx["tag"], (bx["name"], h[0], bx["tag"])
    return dict(rm=float(h[1]), mext=float(h[2]), rz=float(h[3]), smin=float(h[4]), wind=float(r[6]), step=r[7], nmin=r[8], nevals=int(r[9]), expected=int(p[2]),
                plant_diff=float(p[3]), plant_step=p[4])


def smin_rz(bx, rm):
    """zerilli_zeros.py's |s|_min over the contour (401 points per edge) and R_z"""
    if bx["sym"]:
        corners = [complex(bx["x1"], 0), complex(bx["x1"], bx["y1"]), complex(bx["x0"], bx["y1"]), complex(bx["x0"], 0)]
    else:
        corners = [complex(bx["x1"], bx["y0"]), complex(bx["x1"], bx["y1"]), complex(bx["x0"], bx["y1"]), complex(bx["x0"], bx["y0"]), complex(bx["x1"], bx["y0"])]
    smin = min(abs(a + (b - a) * t) for a, b in zip(corners[:-1], corners[1:]) for t in np.linspace(0, 1, 401))
    rz = rm + bx["zfac"] * (40.0 + 20.0 * bx["l"]) / smin + 50.0
    if MUT == "rz_scale":
        rz = rm + (rz - rm) * 1.01
    return smin, rz


def star_key(bx):
    return f"{bx['eps']:+d}_{bx['w']}"


# ---------------------------------------------------------------------------------------------------------------
# one box
# ---------------------------------------------------------------------------------------------------------------
MUT = None


def counter_mut():
    return MUT[5:] if (MUT or "").startswith("flat_") and MUT[5:] in COUNTER_MUTS else (MUT if MUT in COUNTER_MUTS else None)


class Lazy:
    """the crate's `zserve` for one box, started at the first point the jsonl file does not hold; a new evaluation is appended to the file"""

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


def crate_F(bx, star, jsonl, rz, t0, flat=False):
    TP.MUTATE = {"flat_zlshift": "zlshift"}.get(MUT, MUT) if (MUT in EVAL_MUTS or MUT == "flat_zlshift") else None
    kw = dict(l=bx["l"], rm=repr(star["rm"]), rz=repr(rz), zfac=repr(bx["zfac"]))
    if flat:
        kw["flat"] = 1
    else:
        kw.update(omega=repr(bx["w"]), eps=repr(float(bx["eps"])), lam=repr(TP.LAM), mu=repr(TP.MU), pc=star["pc"], zc=star["zc"])
    srv = Lazy(lambda: TP.Server("zserve", jsonl, lane="f64", **kw), jsonl)
    walls, steps = {}, {}

    def F(s):
        if time.time() - t0 > CRIT["TIME_LIMIT"]:
            raise BoxTimeout()
        s = ckey(s)
        o = srv.eval(s)
        walls[s], steps[s] = o["wall"], o["steps"]
        return complex(o["y1"][0], o["y1"][1])
    F.walls, F.steps = walls, steps
    return F, srv


def pick_points(cache, n):
    ks = sorted((k for k in cache if abs(k.imag) > 1e-9), key=lambda c: (c.real, c.imag))
    step = max(1, len(ks) // n)
    return ks[::step][:n]


def phase_diff(a, b):
    return abs(float(np.angle(a / b)))


def contour_points(bx):
    """three contour points at 10, 50 and 90 percent of the perimeter, as zerilli_zeros.py's column check"""
    if bx["sym"]:
        corners = [complex(bx["x1"], 0), complex(bx["x1"], bx["y1"]), complex(bx["x0"], bx["y1"]), complex(bx["x0"], 0)]
    else:
        corners = [complex(bx["x1"], bx["y0"]), complex(bx["x1"], bx["y1"]), complex(bx["x0"], bx["y1"]), complex(bx["x0"], bx["y0"]), complex(bx["x1"], bx["y0"])]
    L = [abs(b - a) for a, b in zip(corners[:-1], corners[1:])]
    pts = []
    for frac in (0.1, 0.5, 0.9):
        t = frac * sum(L)
        for (a, b), Le in zip(zip(corners[:-1], corners[1:]), L):
            if t <= Le:
                pts.append(a + (b - a) * t / Le)
                break
            t -= Le
    return pts


def run_box(bx, stars, lane_dir):
    t_box = time.time()
    star = stars[star_key(bx)]
    log = stored_log(bx)
    cache = pickle.load(open(bx["cache_file"], "rb"))
    rm = star["rm"]
    smin, rz = smin_rz(bx, rm)
    checks = {}
    res = dict(box=bx["name"], source=bx["source"], job=bx["job"], l=bx["l"], eps=bx["eps"], w=bx["w"], x0=bx["x0"], x1=bx["x1"], y0=bx["y0"], y1=bx["y1"],
               plant=list(bx["plant"]), zfac=bx["zfac"], sym=bx["sym"], rm=rm, rz=rz, smin=smin, log=log, n_cache=len(cache), mutate=MUT)
    cm = counter_mut()
    args = dict(x0=bx["x0"], x1=bx["x1"], y1=bx["y1"], y0=bx["y0"], guard="all", plant=bx["plant"], mutate=cm)
    checks["INPUT"] = abs(rz - log["rz"]) <= CRIT["RZ_TOL"] and abs(rm - log["rm"]) <= CRIT["RM_TOL"]

    asked_s, missing_s = set(), set()
    rst = TP.count_winding(TP._stored_F(cache, asked_s, missing_s), **args)
    res["stored_run"] = dict(rst, asked=len(asked_s), missing=len(missing_s))
    checks["STORED"] = (abs(rst["winding"] - log["wind"]) < CRIT["WIND"] and rst["plant_ok"] and not missing_s and f"{rst['maxstep']:.2f}" == log["step"]
                        and f"{rst['plant_maxstep']:.2f}" == log["plant_step"] and f"{rst['nmin']:.2e}" == log["nmin"]
                        and abs(rst["plant_diff"] - log["plant_diff"]) < CRIT["WIND"] and len(cache) >= log["nevals"])
    if MUT == "rz_scale":
        res.update(checks=checks, fired=not checks["INPUT"], effect=f"R_z {rz:.1f} against the log's {log['rz']:.1f}")
        return finish(res, checks, t_box)

    if MUT == "mext_shift":
        TP.MUTATE = None
        kw = dict(l=bx["l"], rm=repr(rm), rz=repr(rz), zfac=repr(bx["zfac"]), omega=repr(bx["w"]), eps=repr(float(bx["eps"])), lam=repr(TP.LAM), mu=repr(TP.MU),
                  pc=star["pc"], zc=star["zc"], mext=repr(star["scipy_M"] * 1.01))
        srv = TP.Server("zserve", None, lane="f64", **kw)
        mx = srv.setup["mext_f64"]
        srv.close()
        checks["INPUT"] = abs(mx - log["mext"]) <= CRIT["M_TOL"]
        res.update(checks=checks, fired=not checks["INPUT"], effect=f"M_ext {mx:+.6f} against the log's {log['mext']:+.6f}", delta=abs(mx - log["mext"]))
        return finish(res, checks, t_box)
    if MUT == "real_flip":
        if not bx["sym"]:
            res.update(checks=checks, fired=None, effect="identity in an upper box")
            return finish(res, checks, t_box)
        TP.MUTATE = None
        F, srv = crate_F(bx, star, None, rz, t_box)
        try:
            ya, yb = F(complex(bx["x0"], 0)), -F(complex(bx["x1"], 0))
        finally:
            srv.close()
        checks["REAL"] = ya.imag == 0.0 and yb.imag == 0.0 and ya.real * yb.real > 0
        res.update(checks=checks, fired=not checks["REAL"], effect=f"y1 at the two real corners {ya.real:+.4e}, {yb.real:+.4e}")
        return finish(res, checks, t_box)
    if MUT in EVAL_MUTS:
        keys = pick_points(cache, CRIT["NCTL"])
        F, srv = crate_F(bx, star, None, rz, t_box)
        try:
            ph, md = [], []
            for k in keys:
                y = F(k)
                ph.append(phase_diff(y, cache[k]))
                md.append(abs(abs(y) / abs(cache[k]) - 1))
        finally:
            srv.close()
        E = max(CRIT["PH_FLOOR"], max(ph))
        margin = min(rst["margin"], rst["plant_margin"])
        checks["VALUE"] = max(md) <= CRIT["MOD"]
        checks["MARGIN"] = margin >= CRIT["FACTOR"] * E
        res.update(agree=dict(n=len(keys), ph_max=max(ph), mod_max=max(md)), E=E, margin_used=margin, checks=checks)
        res["fired"] = not (checks["VALUE"] and checks["MARGIN"])
        res["effect"] = f"{len(keys)} stored points: phase {max(ph):.2e} rad (max), modulus {max(md):.2e}; margin {margin:.2e} against 10 E = {CRIT['FACTOR'] * E:.2e}"
        return finish(res, checks, t_box)

    jsonl = os.path.join(lane_dir, f"{bx['name']}.jsonl")
    F, srv = crate_F(bx, star, jsonl, rz, t_box)
    asked = set()
    Fa = lambda s: (asked.add(ckey(s)), F(s))[1]
    try:
        rc = TP.count_winding(Fa, **args)
        common = sorted(cache, key=lambda c: (c.real, c.imag))
        ycr = {k: F(k) for k in common}
        if bx["sym"]:
            ya, yb = F(complex(bx["x0"], 0)), F(complex(bx["x1"], 0))
            checks["REAL"] = ya.imag == 0.0 and yb.imag == 0.0 and ya.real * yb.real > 0
        else:
            checks["REAL"] = True
        res["setup"] = dict(srv.setup)
    finally:
        srv.close()
    n_new = srv.n
    ph = [phase_diff(ycr[k], cache[k]) for k in common]
    md = [abs(abs(ycr[k]) / abs(cache[k]) - 1) for k in common]
    walls, stp = sorted(F.walls.values()), sorted(F.steps.values())
    E = max(CRIT["PH_FLOOR"], max(ph))
    margin = min(rc["margin"], rc["plant_margin"])
    checks["VALUE"] = max(md) <= CRIT["MOD"]
    checks["COUNT"] = (abs(rc["winding"] - log["wind"]) < CRIT["WIND"] and abs(rc["plant_diff"] - log["expected"]) < CRIT["WIND"] and rc["plant_ok"]
                       and rc["maxstep"] < CRIT["STEP"] and rc["plant_maxstep"] < CRIT["STEP"])
    checks["MARGIN"] = margin >= CRIT["FACTOR"] * E
    if not cm:
        mx = srv.setup.get("mext_f64", float("nan"))
        checks["INPUT"] = checks["INPUT"] and abs(mx - log["mext"]) <= CRIT["M_TOL"]
        res["mext_crate"] = mx
    res.update(crate=dict(rc, asked=len(asked), n_evaluated_now=n_new, wall_sum=sum(walls), wall_median=statistics.median(walls), wall_max=walls[-1],
                          steps_min=stp[0], steps_max=stp[-1], t_star=srv.setup.get("t_star", 0.0)),
               points=dict(asked=len(asked), stored=len(cache), asked_not_stored=len(asked - set(cache)), stored_not_asked=len(set(cache) - asked)),
               agree=dict(n=len(common), ph_max=max(ph), ph_median=statistics.median(ph), mod_max=max(md), mod_median=statistics.median(md),
                          worst_ph_at=repr(common[int(np.argmax(ph))]), worst_mod_at=repr(common[int(np.argmax(md))])),
               E=E, margin_used=margin, checks=checks)
    if cm:
        res["fired"] = (not checks["COUNT"]) and (not checks["STORED"])
        res["effect"] = (f"plant difference {rc['plant_diff']:+.4f} (crate), {rst['plant_diff']:+.4f} (stored) against {log['expected']}; winding {rc['winding']:+.4f}"
                         if not (cm == "onesided" and bx["sym"] is False) else "identity in an upper box")
        if cm == "onesided" and not bx["sym"]:
            res["fired"] = None
    return finish(res, checks, t_box)


def flat_exact_q(l, s, rm):
    x = s * rm
    return 1 / rm + s * spherical_kn(l, x, derivative=True) / spherical_kn(l, x)


def run_flat(bx, stars, lane_dir, raw):
    """Mext = 0: Z is r k_l(s r), no zero with Re s > 0; q at r_m is known exactly"""
    t_box = time.time()
    star = stars[star_key(bx)]
    log = stored_log(bx)
    rm = star["rm"]
    smin, rz = smin_rz(bx, rm)
    res = dict(box=bx["name"], source=bx["source"], l=bx["l"], x0=bx["x0"], x1=bx["x1"], y0=bx["y0"], y1=bx["y1"], plant=list(bx["plant"]), sym=bx["sym"], rm=rm, rz=rz,
               log=log, mutate=MUT, flat=True)
    cm = "reverse" if MUT == "flat_reverse" else None
    jsonl = os.path.join(lane_dir, f"{bx['name']}_flat.jsonl")
    F, srv = crate_F(bx, star, jsonl, rz, t_box, flat=True)
    asked = set()
    Fa = lambda s: (asked.add(ckey(s)), F(s))[1]
    checks = {}
    try:
        rc = TP.count_winding(Fa, bx["x0"], bx["x1"], bx["y1"], bx["y0"], guard="all", plant=bx["plant"], mutate=cm)
        qs, dq = [], []
        for s in contour_points(bx):
            q = complex(*srv.eval(ckey(s))["q"])
            qe = flat_exact_q(bx["l"], s, rm)
            dq.append(abs(q - qe) / abs(qe))
            qs.append(s)
        if bx["sym"]:
            ya, yb = F(complex(bx["x0"], 0)), F(complex(bx["x1"], 0))
            checks["REAL"] = ya.imag == 0.0 and yb.imag == 0.0 and ya.real * yb.real > 0
        stored_flat = None
        fcache = os.path.join(raw, FOLDER, "cache", f"zerilli_zeros_cache_{bx['tag']}_flat.pkl")
        if os.path.exists(fcache):
            fc = pickle.load(open(fcache, "rb"))
            common = [k for k in fc]
            stored_flat = dict(n=len(common), ph_max=max(phase_diff(F(k), fc[k]) for k in common), mod_max=max(abs(abs(F(k)) / abs(fc[k]) - 1) for k in common))
            checks["VALUE"] = stored_flat["mod_max"] <= CRIT["MOD"]
    finally:
        srv.close()
    margin = min(rc["margin"], rc["plant_margin"])
    checks["COUNT"] = abs(rc["winding"]) < CRIT["WIND"] and abs(rc["plant_diff"] - log["expected"]) < CRIT["WIND"] and rc["plant_ok"] and rc["maxstep"] < CRIT["STEP"] and rc["plant_maxstep"] < CRIT["STEP"]
    checks["FLATQ"] = max(dq) <= CRIT["FLATQ"]
    walls = sorted(F.walls.values())
    res.update(crate=dict(rc, asked=len(asked), wall_sum=sum(walls), wall_max=walls[-1]), margin=margin, flatq=dict(points=[repr(s) for s in qs], err=dq), stored_flat=stored_flat, checks=checks)
    if MUT:
        res["fired"] = (not checks["FLATQ"]) if MUT == "flat_zlshift" else (not checks["COUNT"])
        res["effect"] = f"q off by {max(dq):.2e} (bar {CRIT['FLATQ']}); winding {rc['winding']:+.4f}, plant {rc['plant_diff']:+.4f} of {log['expected']}"
    return finish(res, checks, t_box)


def run_dd(bx, stars, ddir, rdir_rec):
    """the crate's dd lane at NCTL stored points: which of the f64 lane and the stored Radau values carries the disagreement between them"""
    import mpmath as mp
    mp.mp.dps = 34
    t_box = time.time()
    star = stars[star_key(bx)]
    cache = pickle.load(open(bx["cache_file"], "rb"))
    smin, rz = smin_rz(bx, star["rm"])
    keys = pick_points(cache, CRIT["NCTL"])
    TP.MUTATE = None
    kw = dict(l=bx["l"], rm=repr(star["rm"]), rz=repr(rz), zfac=repr(bx["zfac"]), omega=repr(bx["w"]), eps=repr(float(bx["eps"])), lam=repr(TP.LAM), mu=repr(TP.MU),
              pc=star["pc"], zc=star["zc"])
    srv = Lazy(lambda: TP.Server("zserve", os.path.join(ddir, bx["name"] + "_dd.jsonl"), lane="dd", **kw), os.path.join(ddir, bx["name"] + "_dd.jsonl"))
    f64 = json.load(open(os.path.join(rdir_rec, bx["name"] + ".json")))
    f64jsonl = {}
    for line in open(os.path.join(os.path.dirname(ddir), "jsonl_rec", bx["name"] + ".jsonl")):
        o = json.loads(line)
        f64jsonl[(o["re"], o["im"])] = o
    rows = []
    try:
        for k in keys:
            if time.time() - t_box > CRIT["TIME_LIMIT"]:
                raise BoxTimeout()
            o = srv.eval(ckey(k))
            yd = mp.mpc(mp.mpf(o["y1_s"][0]), mp.mpf(o["y1_s"][1]))
            y6 = f64jsonl[(ckey(k).real, ckey(k).imag)]["y1"]
            y6 = mp.mpc(y6[0], y6[1])
            ys = mp.mpc(cache[k].real, cache[k].imag)
            rows.append(dict(s=repr(k), f64_mod=float(abs(y6 / yd - 1)), f64_ph=float(abs(mp.arg(y6 / yd))), st_mod=float(abs(ys / yd - 1)), st_ph=float(abs(mp.arg(ys / yd))),
                             steps_dd=o["steps"], wall_dd=o["wall"]))
    finally:
        srv.close()
    res = dict(box=bx["name"], n=len(rows), f64_mod=max(r["f64_mod"] for r in rows), f64_ph=max(r["f64_ph"] for r in rows), st_mod=max(r["st_mod"] for r in rows),
               st_ph=max(r["st_ph"] for r in rows), wall_dd=sum(r["wall_dd"] for r in rows), steps_dd=max(r["steps_dd"] for r in rows), rows=rows, checks={})
    return finish(res, {}, t_box)


def finish(res, checks, t_box, stopped=None):
    res["wall_total"] = time.time() - t_box
    checks = {k: bool(v) for k, v in checks.items()}
    res["checks"] = checks
    res["verdict"] = "OK" if all(checks.values()) else "REPORT " + ",".join(k for k, v in checks.items() if not v)
    return res


def box_line(r):
    if "crate" not in r:
        return f"{r['box']}: {r.get('effect', r.get('verdict', ''))}  [{r['verdict']}]"
    c = r["crate"]
    base = f"{r['box']} (l={r['l']}, {r['x0']}..{r['x1']}, Im {r['y0']}..{r['y1']}, R_z {r['rz']:.1f}): winding {c['winding']:+.4f}, max step {c['maxstep']:.2f}, "
    if r.get("flat"):
        return base + f"FLAT plant {c['plant_diff']:+.4f} of {r['log']['expected']}, margin {r['margin']:.2e}, q error {max(r['flatq']['err']):.1e}, wall {c['wall_sum']:.2f} s; checks " \
            + " ".join(k + "=" + ("ok" if v else "FAIL") for k, v in r["checks"].items()) + f"  [{r['verdict']}]"
    a, p = r["agree"], r["points"]
    return (base + f"min|Z| {c['nmin']:.2e}, plant {c['plant_diff']:+.4f} of {r['log']['expected']} (step {c['plant_maxstep']:.2f}); margin {c['margin']:.2e}, with plant {c['plant_margin']:.2e}; "
            f"points asked {p['asked']}, stored {p['stored']}, asked not stored {p['asked_not_stored']}, stored not asked {p['stored_not_asked']}; crate against stored over {a['n']} points: "
            f"phase {a['ph_max']:.2e} rad, modulus {a['mod_max']:.2e}; {c['n_evaluated_now']} evaluated now, crate wall {c['wall_sum']:.2f} s (steps {c['steps_min']}..{c['steps_max']}); "
            f"checks {' '.join(k + '=' + ('ok' if v else 'FAIL') for k, v in r['checks'].items())}  [{r['verdict']}]")


# ---------------------------------------------------------------------------------------------------------------
# the collector
# ---------------------------------------------------------------------------------------------------------------
def load_dir(d, boxes):
    rec = {}
    for bx in boxes:
        f = os.path.join(d, bx["name"] + ".json")
        if os.path.exists(f):
            rec[bx["name"]] = json.load(open(f))
    return rec


def collect(raw, outdir, boxes):
    rec = load_dir(os.path.join(outdir, "results", "record"), boxes)
    flat = load_dir(os.path.join(outdir, "results", "flat"), boxes)
    print("# #293: the 30 Z boxes of #126's list (zerilli_zeros.py --guard=all) counted with the crate's `zserve` (f64 complex lane) as the evaluator")
    print(f"{sum(b['name'] in rec for b in boxes)} of {len(boxes)} boxes have a record")
    print("| box | source | l | eps, omega | region | R_z | stored winding | crate winding | planted (stored) | planted (crate) | max step (stored, crate) | min abs Z (stored, crate) | verdict |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    bad, notrun_time, notrun_eval = 0, [], []
    for bx in boxes:
        r = rec.get(bx["name"])
        if r is None:
            print(f"| {bx['name']} | {SRC_NOTE.get(bx['source'], bx['source'])} | {bx['l']} | | | | | | | | | | **not run: time** (no record) |")
            notrun_time.append(bx["name"])
            bad += 1
            continue
        lg, c = r["log"], r.get("crate")
        reg = f"Re [{r['x0']}, {r['x1']}], " + (f"abs(Im) ≤ {r['y1']}" if r["sym"] else f"Im [{r['y0']}, {r['y1']}]")
        if c is None:
            print(f"| {r['box']} | {SRC_NOTE.get(r['source'], r['source'])} | {r['l']} | {r['eps']:+d}, {r['w']} | {reg} | {r['rz']:.1f} | {lg['wind']:+.4f} | | | | | | **{r['verdict']}** |")
            (notrun_time if "time" in r["verdict"] else notrun_eval).append(r["box"])
            bad += 1
            continue
        bad += r["verdict"] != "OK"
        print(f"| {r['box']} | {SRC_NOTE.get(r['source'], r['source'])} | {r['l']} | {r['eps']:+d}, {r['w']} | {reg} | {r['rz']:.1f} | {lg['wind']:+.4f} | {c['winding']:+.4f} | "
              f"{lg['plant_diff']:+.4f} of {lg['expected']} | {c['plant_diff']:+.4f} of {lg['expected']} | {lg['step']}, {c['maxstep']:.2f} | {lg['nmin']}, {c['nmin']:.2e} | {r['verdict']} |")
    print()
    print("| box | margin | margin with plant | E (phase error used) | crate against stored: phase max | phase median | modulus max | margin / 10 E | asked | stored | asked not stored | stored not asked | evaluations now | crate wall (s) | median / max per Z (s) | steps min..max |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for bx in boxes:
        r = rec.get(bx["name"])
        if r is None or "crate" not in r:
            continue
        c, a, p = r["crate"], r["agree"], r["points"]
        print(f"| {r['box']} | {c['margin']:.2e} | {c['plant_margin']:.2e} | {r['E']:.2e} | {a['ph_max']:.2e} | {a['ph_median']:.2e} | {a['mod_max']:.2e} | {r['margin_used'] / (CRIT['FACTOR'] * r['E']):.3g} | "
              f"{p['asked']} | {p['stored']} | {p['asked_not_stored']} | {p['stored_not_asked']} | {c['n_evaluated_now']} | {c['wall_sum']:.2f} | {c['wall_median']:.4f} / {c['wall_max']:.4f} | {c['steps_min']}..{c['steps_max']} |")
    print()
    print("| box | STORED (counter on the stored cache) | checks |")
    print("|---|---|---|")
    for bx in boxes:
        r = rec.get(bx["name"])
        if r is None or "stored_run" not in r:
            continue
        s = r["stored_run"]
        print(f"| {r['box']} | winding {s['winding']:+.4f}, max step {s['maxstep']:.2f}, min abs Z {s['nmin']:.2e}, plant {s['plant_diff']:+.4f}, asked {s['asked']}, missing {s['missing']}, "
              f"margin {s['margin']:.2e} ({s['plant_margin']:.2e} with plant) | {' '.join(k + '=' + ('ok' if v else 'FAIL') for k, v in r['checks'].items())} |")
    print()
    print("Flat space (Mext = 0, planted truth): every box must count 0, return the plant, and give q at three contour points to 1e-8")
    print("| box | winding | planted (expected) | max step | margin (with plant) | q error (3 points) | stored flat cache: modulus, phase | verdict |")
    print("|---|---|---|---|---|---|---|---|")
    for bx in boxes:
        r = flat.get(bx["name"])
        if r is None:
            print(f"| {bx['name']} | | | | | | | **not run: no flat record** |")
            bad += 1
            continue
        c = r["crate"]
        sf = r.get("stored_flat")
        bad += r["verdict"] != "OK"
        print(f"| {r['box']} | {c['winding']:+.4f} | {c['plant_diff']:+.4f} ({r['log']['expected']}) | {c['maxstep']:.2f} | {c['margin']:.2e} ({c['plant_margin']:.2e}) | {max(r['flatq']['err']):.1e} | "
              f"{'%.1e, %.1e rad (%d points)' % (sf['mod_max'], sf['ph_max'], sf['n']) if sf else 'no stored flat cache'} | {r['verdict']} |")
    print()
    dd = load_dir(os.path.join(outdir, "results", "dd"), boxes)
    if dd:
        print("The crate's dd lane at eight stored points per box (recorded, not checked): which of the f64 lane and the stored Radau values carries the disagreement between them")
        print("| box | points | f64 against dd: modulus, phase (rad) | stored against dd: modulus, phase (rad) | dd wall (s) | dd steps (max) |")
        print("|---|---|---|---|---|---|")
        for bx in boxes:
            r = dd.get(bx["name"])
            if r is None or "n" not in r:
                print(f"| {bx['name']} | | | | | {'not run: ' + r['verdict'] if r else 'not run'} |")
                continue
            print(f"| {r['box']} | {r['n']} | {r['f64_mod']:.2e}, {r['f64_ph']:.2e} | {r['st_mod']:.2e}, {r['st_ph']:.2e} | {r['wall_dd']:.1f} | {r['steps_dd']} |")
        print()
    ctl, bad_ctl = {}, []
    for m in ALL_MUTS:
        dm = os.path.join(outdir, "results", m)
        if os.path.isdir(dm):
            ctl[m] = {n[:-5]: json.load(open(os.path.join(dm, n))) for n in os.listdir(dm) if n.endswith(".json")}
    print("| control | target | boxes fired | not fired | effect over the boxes (smallest … largest) |")
    print("|---|---|---|---|---|")
    tgt = {m: "COUNT, STORED" for m in COUNTER_MUTS}
    tgt.update({m: "VALUE or MARGIN" for m in EVAL_MUTS})
    tgt["rz_scale"] = "INPUT"
    tgt["mext_shift"] = "INPUT"
    tgt["real_flip"] = "REAL"
    tgt["flat_zlshift"] = "FLATQ"
    tgt["flat_reverse"] = "COUNT"

    def effect(m, rs_):
        if m in COUNTER_MUTS:
            v = [abs(r["crate"]["plant_diff"] - r["log"]["expected"]) for r in rs_.values() if "crate" in r and r.get("fired") is not None]
            return f"planted difference off the expectation by {min(v):.4f} … {max(v):.4f} (tolerance {CRIT['WIND']})" if v else "n/a"
        if m == "rz_scale":
            v = [abs(r["rz"] - r["log"]["rz"]) for r in rs_.values() if "log" in r]
            return f"R_z off the log's by {min(v):.1f} … {max(v):.1f} (tolerance {CRIT['RZ_TOL']})"
        if m == "mext_shift":
            v = [r["delta"] for r in rs_.values() if "delta" in r]
            return f"M_ext off the log's by {min(v):.2e} … {max(v):.2e} (tolerance {CRIT['M_TOL']})"
        if m == "real_flip":
            return "the sign of y1 at x1 flipped"
        if m in FLAT_MUTS:
            v = [max(r["flatq"]["err"]) for r in rs_.values() if "flatq" in r]
            w = [abs(r["crate"]["plant_diff"] - r["log"]["expected"]) for r in rs_.values() if "crate" in r]
            return f"q error {min(v):.1e} … {max(v):.1e} (bar {CRIT['FLATQ']}); planted difference off by {min(w):.4f} … {max(w):.4f}"
        mods = [r["agree"]["mod_max"] for r in rs_.values() if "agree" in r]
        phs = [r["agree"]["ph_max"] for r in rs_.values() if "agree" in r]
        stopped = sum(1 for r in rs_.values() if "agree" not in r)
        return (f"modulus against the stored values {min(mods):.2e} … {max(mods):.2e} (bar {CRIT['MOD']}), phase {min(phs):.2e} … {max(phs):.2e} rad"
                + (f"; the mutated crate stopped in {stopped}" if stopped else "")) if mods else f"the mutated crate stopped in {stopped}"
    names = [b["name"] for b in boxes]
    for m, rs_ in ctl.items():
        fired = [n for n, r in rs_.items() if r.get("fired") is True]
        na = [n for n, r in rs_.items() if r.get("fired") is None]
        nf_all = [n for n, r in rs_.items() if r.get("fired") is False] + [n for n in names if n not in rs_]
        nf = [n for n in nf_all if (m, n) not in EXPECT_NO]
        decl = [n for n in nf_all if (m, n) in EXPECT_NO]
        declared_fired = [n for (mm, n) in EXPECT_NO if mm == m and rs_.get(n, {}).get("fired") is True]
        bad_ctl += [f"{m} on {n}" for n in nf]
        print(f"| `{m}` | {tgt[m]} | {len(fired)} of {len(names) - len(na)}{f' ({len(na)} n/a)' if na else ''} | "
              f"{('**' + ', '.join(nf) + '**') if nf else 'none'}{('; declared not to fire and did not: ' + ', '.join(decl)) if decl else ''}"
              f"{('; declared not to fire but fired: ' + ', '.join(declared_fired)) if declared_fired else ''} | {effect(m, rs_)} |")
    print()
    print(f"RESULT: {len(boxes) - len([b for b in boxes if rec.get(b['name'], {}).get('verdict') != 'OK'])} of {len(boxes)} boxes OK; not run (time): {', '.join(notrun_time) or 'none'}; "
          f"not run (cannot evaluate): {', '.join(notrun_eval) or 'none'}" + ("" if not bad_ctl else f"; controls NOT fired: {', '.join(bad_ctl)}")
          + ("; every control fired on every box it applies to, but the declared non-fires" if not bad_ctl else ""))
    return 1 if (bad or bad_ctl) else 0


# ---------------------------------------------------------------------------------------------------------------
def main():
    global MUT
    args = sys.argv[1:]
    opt = dict(a[2:].split("=", 1) for a in args if a.startswith("--") and "=" in a)
    raw = os.path.expanduser(opt.get("raw", os.path.join(HERE, "..", "..", "..", "negative-mass-raw")))
    outdir = os.path.expanduser(opt.get("out-dir", os.path.join(raw, "I293-negative-mass-sprite2")))
    MUT = opt.get("mutate")
    muts = MUT.split(",") if MUT else [None]
    assert all(m in ALL_MUTS + ("missing", None) for m in muts), muts
    boxes = load_boxes(raw)
    if "boxes" in opt:
        want = opt["boxes"].split(",")
        assert all(w in [b["name"] for b in boxes] for w in want), want
        boxes = [b for b in boxes if b["name"] in want]
    if "--list" in args:
        for b in boxes:
            lg = stored_log(b)
            print(f"{b['name']}|{SRC_NOTE.get(b['source'], b['source'])}|{b['argstr']}|winding {lg['wind']:+.4f}, max step {lg['step']}, min|Z| {lg['nmin']}, planted {lg['plant_diff']:+.4f} of {lg['expected']}, "
                  f"{lg['nevals']} points|R_z {lg['rz']}")
        print(f"{len(boxes)} boxes")
        return 0
    if "--collect" in args:
        return collect(raw, outdir, load_boxes(raw))
    if not os.path.exists(TP.CBIN):
        sys.exit("build first: cargo build --release --locked -j 2 --features complex --target-dir target/complex in taylor_polar/")
    stars = json.load(open(os.path.join(outdir, "stars.json")))
    sub = opt.get("sub")
    flat = "--flat" in args
    if "--dd" in args:
        ddir = os.path.join(outdir, "jsonl_dd" if not sub else "jsonl_dd_" + sub)
        rdir = os.path.join(outdir, "results" + (f"_{sub}" if sub else ""), "dd")
        os.makedirs(ddir, exist_ok=True)
        os.makedirs(rdir, exist_ok=True)
        for bx in boxes:
            fpath = os.path.join(rdir, bx["name"] + ".json")
            if os.path.exists(fpath) and "--force" not in args:
                continue
            try:
                r = run_dd(bx, stars, ddir, os.path.join(outdir, "results" + (f"_{sub}" if sub else ""), "record"))
            except BoxTimeout:
                r = dict(box=bx["name"], verdict="NOT RUN: time", checks={"RUN": False})
            except Exception as e:
                r = dict(box=bx["name"], verdict=f"NOT RUN: cannot evaluate: {type(e).__name__}: {str(e)[:200]}", checks={"RUN": False})
            open(fpath, "w").write(json.dumps(r, indent=1))
            print(f"{r['box']}: " + (f"{r['n']} points, dd against f64: modulus {r['f64_mod']:.2e}, phase {r['f64_ph']:.2e}; dd against stored: modulus {r['st_mod']:.2e}, phase {r['st_ph']:.2e}; "
                                     f"dd wall {r['wall_dd']:.1f} s, steps up to {r['steps_dd']}" if "n" in r else r["verdict"]), flush=True)
        return 0
    jdir = os.path.join(outdir, "jsonl_" + (sub or "rec"))
    os.makedirs(jdir, exist_ok=True)
    print(f"# recount_i293.py: start {time.strftime('%Y-%m-%d %H:%M:%S')}, load average {os.getloadavg()[0]:.2f}, boxes {len(boxes)}, flat {flat}, mutate = {MUT}", flush=True)
    bad, t0 = 0, time.time()
    for m in muts:
        MUT = m
        kind = "flat" if (flat and not m) else (m or "record")
        rdir = os.path.join(outdir, "results" + (f"_{sub}" if sub else ""), kind)
        os.makedirs(rdir, exist_ok=True)
        # jsonl of a mutated crate must not mix with the unmutated one's
        ldir = os.path.join(jdir, m) if m in EVAL_MUTS + ("flat_zlshift",) else jdir
        os.makedirs(ldir, exist_ok=True)
        for bx in boxes:
            fpath = os.path.join(rdir, bx["name"] + ".json")
            if os.path.exists(fpath) and "--force" not in args:
                r = json.load(open(fpath))
                print(f"(kept) {box_line(r)}", flush=True)
                bad += (r["verdict"] != "OK") if not m else (r.get("fired") is False and (m, bx["name"]) not in EXPECT_NO)
                continue
            try:
                r = run_flat(bx, stars, ldir, raw) if (flat or (m or "").startswith("flat_")) else run_box(bx, stars, ldir)
            except BoxTimeout:
                r = dict(box=bx["name"], verdict=f"NOT RUN: time (over {CRIT['TIME_LIMIT']:.0f} s of box time)", checks={"RUN": False}, mutate=m, log=stored_log(bx), x0=bx["x0"], x1=bx["x1"],
                         y0=bx["y0"], y1=bx["y1"], l=bx["l"], eps=bx["eps"], w=bx["w"], sym=bx["sym"], source=bx["source"], rz=smin_rz(bx, stars[star_key(bx)]["rm"])[1])
            except Exception as e:
                if m in EVAL_MUTS:
                    r = dict(box=bx["name"], verdict=f"REPORT VALUE (the mutated crate stopped: {type(e).__name__})", checks={"VALUE": False}, mutate=m, fired=True,
                             effect=f"the mutated crate stopped ({type(e).__name__}), no Z")
                else:
                    r = dict(box=bx["name"], verdict=f"NOT RUN: cannot evaluate: {type(e).__name__}: {str(e)[:200]}", checks={"RUN": False}, mutate=m, log=stored_log(bx), x0=bx["x0"],
                             x1=bx["x1"], y0=bx["y0"], y1=bx["y1"], l=bx["l"], eps=bx["eps"], w=bx["w"], sym=bx["sym"], source=bx["source"],
                             rz=smin_rz(bx, stars[star_key(bx)]["rm"])[1])
            txt = json.dumps(r, indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
            open(fpath, "w").write(txt)
            print(box_line(r) + (f"  FIRED={r.get('fired')}  {r.get('effect', '')}" if m and "fired" in r else ""), flush=True)
            if m:
                bad += (r.get("fired") is False and (m, bx["name"]) not in EXPECT_NO) or "RUN" in r.get("checks", {})
            else:
                bad += r["verdict"] != "OK"
    if muts != [None]:
        print(f"CONTROL {','.join(muts)}: " + ("fired on every box it applies to, as it must" if not bad else f"NOT FIRED or not run on {bad} box rows"))
        print(f"SUMMARY: {len(boxes)} boxes; {time.time() - t0:.0f} s")
        return 0 if bad else 1
    print(f"SUMMARY: {len(boxes) - bad} of {len(boxes)} boxes OK, {bad} not OK or not run; {time.time() - t0:.0f} s")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
