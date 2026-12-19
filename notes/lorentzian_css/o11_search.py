#!/usr/bin/env python3
"""Search driver for the O(1,1) boost-rotating CSS solutions (issue #47, o11_css.md section 4 and 5).

    python3 o11_search.py pilot D OUT                  200 timed shots, projects the time of the map
    python3 o11_search.py map D OUT                    stage S1: shoot every grid point (resumes from OUT)
    python3 o11_search.py search D MAP OUT             stage S2: Newton from every start, one JSON line per start
    python3 o11_search.py accept D SEARCH OUT          tests S1-S8 on every distinct converged end
    python3 o11_search.py accept-he D [--shift=X] [--mutate=s5_noswap|s6_rank1]   planted check on the HE solution
    python3 o11_search.py accept-pt D NU P             S1-S8 at one point; exit 1 if any fails
Every line of OUT is one record; nothing is discarded.
"""
import sys, os, math, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import o11_lateral as ol

NUS = [round(0.05 * k, 2) for k in range(1, 121)]
LP = [-2 + 3.5 * k / 60 for k in range(61)]                  # log10 |P|
BOX = lambda p: 0.01 < p[0] <= 12 and 1e-4 <= abs(p[1]) <= 1e3
FRAC = 0.3
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


def pt(nu, lp, sg):
    return [nu, sg * 10 ** lp]


def shoot(n, nu, P, R1=FRAC):
    """One map point: status, x_h estimate, residual, horizon quantities."""
    t = time.time()
    nuc, f0p, f0m = ol.params([nu, P], "o11")
    st, xh, xl, yl = ol.real_axis(n, nuc, f0p, f0m)
    rec = dict(nu=nu, P=P, status=st)
    if st == "OK":
        uh = ol.u_of(xl, yl, n, nuc).real
        ks = 1 - (n - 1) * uh
        rec.update(xh=xh, uh=uh, mu_p=1 + (n - 2 + 2 * (n - 1) * uh + 2 * nu) / (2 * ks),
                   mu_m=1 + (n - 2 + 2 * (n - 1) * uh - 2 * nu) / (2 * ks), u2sign=int(-np.sign(P)))
        r, _, st2 = ol.residual([nu, P], n, R1 * xh, "o11", xh=xh)
        rec["jump_status"] = st2
        rec["res"] = None if r is None else [float(r[0]), float(r[1])]
    else:
        rec["xl"] = None if xl is None else float(xl)
    rec["t"] = round(time.time() - t, 4)
    return rec


def cmd_pilot(n, out):
    rng = np.random.default_rng(47)
    coarse = [(nu, sg * 10 ** lp) for nu in np.linspace(0.25, 6.0, 12) for sg in (1, -1) for lp in np.linspace(-2, 1.5, 6)]
    recs = [shoot(n, nu, P) for nu, P in coarse]
    slow = sorted(recs, key=lambda r: -r["t"])[:40]
    rand = [shoot(n, *pt(NUS[rng.integers(120)], LP[rng.integers(61)], int(rng.choice([1, -1])))) for _ in range(160)]
    allr = slow + rand
    tt = sum(r["t"] for r in rand) / len(rand)
    proj = tt * 120 * 61 * 2
    with open(out, "w") as fo:
        for r in recs + rand:
            fo.write(json.dumps(r) + "\n")
    print("pilot: %d coarse + %d random shots; slowest %.2f s; mean of the random %.3f s; projected map time %.0f s "
          "(%.2f h)" % (len(recs), len(rand), max(r["t"] for r in recs + rand), tt, proj, proj / 3600))
    from collections import Counter
    print("status:", dict(Counter(r["status"] for r in recs + rand)))


def cmd_map(n, out):
    done = set()
    if os.path.exists(out):
        for ln in open(out):
            r = json.loads(ln); done.add((r["nu"], r["P"]))
    t0 = time.time(); cnt = 0
    with open(out, "a") as fo:
        for sg in (1, -1):
            for lp in LP:
                for nu in NUS:
                    nu_, P = pt(nu, lp, sg)
                    if (nu_, P) in done:
                        continue
                    fo.write(json.dumps(shoot(n, nu_, P)) + "\n"); fo.flush(); cnt += 1
                    if cnt % 500 == 0:
                        print("map: %d shots, %.0f s" % (cnt, time.time() - t0), flush=True)
    print("map done: %d new shots in %.0f s" % (cnt, time.time() - t0))


def starts_from_map(mapfile):
    """The (a) fixed grid and (b) centres of the map cells whose four corners all have a finite jump with both
    components changing sign among them."""
    S = [("a", [0.25 * j, sg * P]) for j in range(1, 25) for sg in (1, -1) for P in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30)]
    M = {}
    for ln in open(mapfile):
        r = json.loads(ln)
        if r.get("res") is not None:
            M[(r["nu"], round(math.log10(abs(r["P"])), 6), 1 if r["P"] > 0 else -1)] = r["res"]
    for sg in (1, -1):
        for a in range(60):
            for k in range(119):
                c = [(NUS[k], round(LP[a], 6), sg), (NUS[k + 1], round(LP[a], 6), sg),
                     (NUS[k], round(LP[a + 1], 6), sg), (NUS[k + 1], round(LP[a + 1], 6), sg)]
                if all(q in M for q in c):
                    v = np.array([M[q] for q in c])
                    if all(v[:, j].min() < 0 < v[:, j].max() for j in (0, 1)):
                        S.append(("b", [0.5 * (NUS[k] + NUS[k + 1]), sg * 10 ** (0.5 * (LP[a] + LP[a + 1]))]))
    return S


def starts_all_ok(mapfile):
    """Pass 2 (kind c): every map shot with a finite jump."""
    S = []
    for ln in open(mapfile):
        r = json.loads(ln)
        if r.get("res") is not None:
            S.append(("c", [r["nu"], r["P"]]))
    return S


def cmd_search(n, mapfile, out, pass2=False, maxn=None):
    S = starts_all_ok(mapfile) if pass2 else starts_from_map(mapfile)
    done = 0
    if os.path.exists(out):
        done = sum(1 for _ in open(out))
    print("starts: %d (a: %d, b: %d); %d already done" % (len(S), sum(1 for k, _ in S if k == "a"),
                                                         sum(1 for k, _ in S if k == "b"), done), flush=True)
    t0 = time.time(); done_start = done
    with open(out, "a") as fo:
        for i, (kind, p0) in enumerate(S):
            if i < done:
                continue
            if maxn is not None and i >= done_start + maxn:
                break
            t = time.time(); Rn = None
            try:
                nuc, f0p, f0m = ol.params(p0, "o11")
                st, xh, _, _ = ol.real_axis(n, nuc, f0p, f0m)
                if st != "OK":
                    e = dict(status="NO_HORIZON" if st == "NOHORIZON" else "DEGENERATE", shot=st, p=np.array(p0),
                             res=None, xh=None, it=0, path=[p0])
                else:
                    Rn = FRAC * xh
                    e = ol.newton(p0, n, Rn, "o11", box=BOX)
            except Exception as ex:
                e = dict(status="EXCEPTION", shot=repr(ex), p=np.array(p0), res=None, xh=None, it=0, path=[p0])
            rec = dict(i=i, kind=kind, start=p0, status=e["status"], shot=e.get("shot"), end=[float(z) for z in e["p"]],
                       res=None if e["res"] is None else [float(z) for z in e["res"]], xh=e["xh"], it=e["it"], R=Rn,
                       path=[[float(z) for z in q] for q in e["path"]], t=round(time.time() - t, 2))
            fo.write(json.dumps(rec) + "\n"); fo.flush()
            if i % 25 == 0:
                print("start %d/%d %s -> %s (%.0f s)" % (i, len(S), p0, e["status"], time.time() - t0), flush=True)
    print("search %s in %.0f s" % ("paused at the --max limit" if maxn is not None else "done", time.time() - t0))


def cmd_accept(n, searchfile, out):
    recs = [json.loads(ln) for ln in open(searchfile)]
    conv = [r for r in recs if r["status"] == "CONVERGED"]
    roots = []
    for r in conv:
        for q in roots:
            if abs(q["end"][0] - r["end"][0]) < 1e-6 and abs(q["end"][1] - r["end"][1]) < 1e-6 * max(1, abs(r["end"][1])):
                q["starts"].append(r["i"]); break
        else:
            end = r["end"]; pol = None
            Rn = r.get("R")
            if Rn is None:
                Rn = FRAC * ol.real_axis(n, *ol.params(r["start"], "o11"))[1]
            e = ol.newton(end, n, Rn, "o11", tol=1e-13, maxit=10, box=BOX)
            if e["res"] is not None and np.max(np.abs(e["res"])) <= np.max(np.abs(r["res"])):
                end = [float(z) for z in e["p"]]; pol = float(np.max(np.abs(e["res"])))
            roots.append(dict(end=end, starts=[r["i"]], xh=r["xh"], polished=pol))
    print("%d starts, %d converged, %d distinct roots" % (len(recs), len(conv), len(roots)))
    with open(out, "w") as fo:
        for q in roots:
            fo.write(json.dumps(accept_one(n, q)) + "\n")


def accept_one(n, q, form="o11"):
    """S1 to S8 at a converged end q = dict(end, starts, xh).  form he is the planted check on the HE solution:
    S5 compares the lower arc with the conjugate-swapped upper arc, and S7 and S8 are not defined."""
    p = list(q["end"])
    nuc, f0p, f0m = ol.params(p, form)
    st, xh, _, _ = ol.real_axis(n, nuc, f0p, f0m)
    R1, R2 = FRAC * xh, 0.6 * xh
    box = BOX if form == "o11" else None
    tests = {}
    r1, _, _ = ol.residual(p, n, R1, form, xh=xh)
    tests["S1"] = float(np.max(np.abs(r1)))
    r2, _, _ = ol.residual(p, n, R2, form, xh=xh, rtol=1e-10, atol=1e-12)
    tests["S2"] = float(np.max(np.abs(r2)))
    e2 = ol.newton(p, n, R2, form, tol=1e-9, box=box, rtol=1e-10, atol=1e-12)
    tests["S3"] = [abs(e2["p"][0] - p[0]), abs(e2["p"][1] - p[1]) / max(1.0, abs(p[1])), e2["status"]]
    J, xh_, _, d = ol.jump(n, nuc, f0p, f0m, R1, xh=xh, form=form, lower="direct", full=True)
    tests["S4"] = float(np.max(np.abs(d["extra"])))
    lo_expected = np.conj(d["up"]) if form == "o11" or MUT == "s5_noswap" else np.conj(d["up"][[1, 0, 3, 2, 4]])
    tests["S5"] = float(np.max(np.abs(d["lo"] - lo_expected)))
    Jm = np.empty((2, 2))
    for k in range(2):
        e = 1e-7 * max(1.0, abs(p[k])); pp = list(p); pp[k] += e
        r_, _, _ = ol.residual(pp, n, R1, form, xh=xh)
        Jm[:, k] = (r_ - r1) / e
    if MUT == "s6_rank1":
        Jm[:, 1] = Jm[:, 0]
    sv = np.linalg.svd(Jm, compute_uv=False)
    tests["S6"] = float(sv[-1] / sv[0])
    hd = ol.horizon_data(n, nuc, f0p, f0m, R1, xh, form=form)
    if form == "o11":
        tests["S7"] = [abs(p[1]), abs(hd["uh"])]
        tests["S8"] = [abs(math.sin(math.pi * hd["mu_p"].real)), abs(math.sin(math.pi * hd["mu_m"].real))]
    return dict(nu=p[0], P=p[1], starts=q.get("starts"), xh=hd["xh"], uh=hd["uh"], mu_p=hd["mu_p"].real,
                mu_m=hd["mu_m"].real, u2sign=int(-np.sign(p[1])), polished=q.get("polished"), tests=tests)


def failed_tests(t):
    """Names of the tests of section 5 that fail; a NaN fails."""
    f = []
    if not t["S1"] <= 1e-10: f.append("S1")
    if not t["S2"] <= 1e-8: f.append("S2")
    if not (t["S3"][0] <= 1e-8 and t["S3"][1] <= 1e-8 and t["S3"][2] == "CONVERGED"): f.append("S3")
    if not t["S4"] <= 1e-8: f.append("S4")
    if not t["S5"] <= 1e-9: f.append("S5")
    if not t["S6"] >= 1e-6: f.append("S6")
    if "S7" in t and not (t["S7"][0] >= 1e-3 and t["S7"][1] >= 1e-3): f.append("S7")
    if "S8" in t and not min(t["S8"]) >= 1e-3: f.append("S8")
    return f


def cmd_accept_pt(n, nu, P):
    t = accept_one(n, dict(end=[nu, P], starts=None, xh=None))["tests"]
    bad = failed_tests(t)
    print("accept-pt nu %.12g P %.12g: failed [%s]  tests %s" % (nu, P, ",".join(bad), json.dumps(t)))
    return 1 if bad else 0


def cmd_accept_he(n, shift):
    """Planted acceptance check: the HE kappa = 0 solution through the same tests, in the he form."""
    p0 = [1.915444689894, 1.243987924897]
    st, xh, _, _ = ol.real_axis(n, *ol.params(p0, "he"))
    R = FRAC * xh
    if shift == 0.0:
        e = ol.newton(p0, n, R, "he", tol=1e-13, maxit=10)
        p = [float(z) for z in e["p"]]
        print("polish: %s in %d it, |res| %.2e" % (e["status"], e["it"], np.max(np.abs(e["res"]))))
    else:
        p = [p0[0] + shift, p0[1]]
    t = accept_one(n, dict(end=p, starts=None, xh=xh), form="he")["tests"]
    ok = (t["S1"] <= 1e-10 and t["S2"] <= 1e-8 and t["S3"][0] <= 1e-8 and t["S3"][1] <= 1e-8
          and t["S3"][2] == "CONVERGED" and t["S4"] <= 1e-8 and t["S5"] <= 1e-9 and t["S6"] >= 1e-6)
    print("PA he at omega %.12f f0 %.12f: %s  tests %s" % (p[0], p[1], "PASS" if ok else "FAIL", json.dumps(t)))
    return 0 if ok else 1


if __name__ == "__main__":
    cmd, D = sys.argv[1], int(sys.argv[2])
    n = D - 2
    if cmd == "accept-pt":
        sys.exit(cmd_accept_pt(n, float(sys.argv[3]), float(sys.argv[4])))
    if cmd == "accept-he":
        sh = [float(a.split("=")[1]) for a in sys.argv[3:] if a.startswith("--shift=")]
        sys.exit(cmd_accept_he(n, sh[0] if sh else 0.0))
    {"pilot": lambda: cmd_pilot(n, sys.argv[3]), "map": lambda: cmd_map(n, sys.argv[3]),
     "search": lambda: cmd_search(n, sys.argv[3], sys.argv[4]),
     "search2": lambda: cmd_search(n, sys.argv[3], sys.argv[4], pass2=True,
                                   maxn=next((int(a.split("=")[1]) for a in sys.argv[5:] if a.startswith("--max=")), None)),
     "accept": lambda: cmd_accept(n, sys.argv[3], sys.argv[4])}[cmd]()
