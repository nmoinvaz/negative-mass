#!/usr/bin/env python3
"""G's prompt collapse above the end of the stall (#287): #41's chain with a horizon finder that holds for e^-f < 1 on the horizon.

    python3 settled_mass_prompt.py job     --B=0.2 --h=0.01 --out=DIR --pstar=ROOT       #266's job (settled_mass_b.py) with track_prompt
    python3 settled_mass_prompt.py map     --B=0.2 --h=0.01 --out=DIR --raw266=I266     every r_+ = 0 crossing of level 0, with r_- and e^-f
    python3 settled_mass_prompt.py mapall  --raw=ROOT --raw266=I266                    map at B = 0.165, 0.175, 0.2 and h = 0.02, 0.01, 0.005
    python3 settled_mass_prompt.py summary --raw=ROOT [--mutate=h_mix]                 #287's table and its checks TS, UT from the maps
    python3 settled_mass_prompt.py planted                                               #41's planted Schwarzschild with track_prompt
    python3 settled_mass_prompt.py lanes   --raw=ROOT --jobs=FILE --lane=L --nlanes=N    groups "B H": job into ROOT/runs/G_B<B>/h<H>/chain

#41's tracker (settled_mass.track) follows the zero of r_+ with r_- < -tol (tol = 1e-2). Above B = 0.16 the horizon of G's prompt
collapse has e^-f < 1 (0.77 where #266's chain stops, B = 0.2, h = 0.005), and the coordinate r_- there is about -0.011 to -0.015, so
the interpolated crossing fails the bar and the chain reports "horizon lost" with the zero still present in the next columns (#287's
diagnosis at h = 0.01: rows 384, 384, 385 of columns 452 to 454). track_prompt is #41's tracker with the bar r_- < -tol min(1, e^-f),
which is #41's wherever e^-f >= 1. Everything else is #266's and #41's, unchanged. p*_h: #266's stored bisections (B = 0.2) or its
stall scans (B = 0.175, hi - lo <= 1e-12).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass as sm                                 # noqa: E402
from settled_mass import cell_window, mut                 # noqa: E402,F401
sys.argv = sys_argv


def track_prompt(L, n, c_start, jguess, stop_F=None, tol=1e-2, win=60, require_trapped=True, c_end=None, stop_xp=None):
    """Follow the zero of r_+ (+ to - along x-, with r_- < -tol) down the cell columns of L from c_start. jguess: fractional row of the
    crossing at c_start (cell centres are at j + 1/2). Stops at the first column whose e^{-f} on the horizon is >= stop_F; that column is
    the last one returned and its index is `stop`. Per column: x+ (cell centre), x-, r, F = e^{-f}, r_-, the scalar derivatives phi_+,
    phi_-, the interpolated cell Misner-Sharp mass (identity check), the row and its distance to the box edges."""
    keys = ("c", "xp", "xm", "r", "F", "rm", "phip", "phim", "Mcell", "row", "edge")
    out = {k: [] for k in keys}
    stop = None
    jg = jguess
    c_end = L.Np if c_end is None else c_end
    ex = n if mut("mass_exponent") else n - 1
    sgn = -1.0 if mut("finder_sign") else 1.0
    exhausted = True
    for c in range(c_start, c_end):
        jlo = max(0, int(jg) - win)
        jhi = min(L.Nm - 2, int(jg) + win)
        cc, up, um, al = cell_window(L, c, jlo, jhi)
        rp = up[0]
        idx = np.where(al[:-1] & al[1:] & (sgn * rp[:-1] > 0) & (sgn * rp[1:] <= 0))[0]
        cand = []
        for jj in idx:
            fr = rp[jj] / (rp[jj] - rp[jj + 1])
            rmi = um[0][jj] + fr * (um[0][jj + 1] - um[0][jj])
            fmi = cc[1][jj] + fr * (cc[1][jj + 1] - cc[1][jj])
            if require_trapped and not rmi < -tol * min(1.0, math.exp(-fmi)):      # #287: the bar scales with e^-f below 1
                continue
            cand.append((abs(jlo + jj + 0.5 + fr - jg), jj, fr))
        if not cand:
            exhausted = False
            break
        _, jj, fr = min(cand)

        def lin(a):
            return a[jj] + fr * (a[jj + 1] - a[jj])
        r, f = lin(cc[0]), lin(cc[1])
        row = jlo + jj + 0.5 + fr
        out["c"].append(c)
        out["xp"].append(L.xp0 + (c if mut("col_shift") else c + 0.5) * L.hp)
        out["xm"].append(L.xm0 + row * L.hm)
        out["r"].append(r)
        out["F"].append(math.exp(-f))
        out["rm"].append(lin(um[0]))
        out["phip"].append(lin(up[2]) if L.nf > 2 else 0.0)
        out["phim"].append(lin(um[2]) if L.nf > 2 else 0.0)
        out["Mcell"].append(lin(cc[0] ** ex * (1 + 2 * np.exp(cc[1]) * up[0] * um[0]) / 2))
        out["row"].append(row)
        out["edge"].append(min(row, L.Nm - row))
        jg = row
        if (stop_F is not None and math.exp(-f) >= stop_F) or (stop_xp is not None and out["xp"][-1] >= stop_xp):
            stop = c
            exhausted = False
            break
    out = {k: np.array(v) for k, v in out.items()}
    out["M"] = out["r"] ** ex / 2
    return out, stop, exhausted


#


def patch():
    sm.track = track_prompt


def pstar_for(raw266, B, h, out):
    """A pstar folder for settled_mass_b's loader: #266's own bisection where it ran one, else its stall-scan row."""
    tag = f"G_B{B:g}"
    src = os.path.join(raw266, "runs", tag, f"h{h:g}", "pstar", "summary.json")
    d = os.path.join(out, tag, f"h{h:g}", "pstar")
    os.makedirs(d, exist_ok=True)
    if os.path.exists(src):
        s = json.load(open(src))
        s["source"] = "#266 bisection"
    else:
        rows = []
        for f in ("stallscan_h{:g}.json".format(h),):
            for p in (os.path.join(raw266, "runs", f), os.path.join(raw266, "runs", "stallscan_extra", f)):
                if os.path.exists(p):
                    rows += json.load(open(p))
        r = [x for x in rows if abs(x["B"] - B) < 1e-12][0]
        s = dict(fam="G", B=B, h=h, lo=r["ps"] - r["hi_lo"] / 2, hi=r["ps"] + r["hi_lo"] / 2, ps=r["ps"], stopped=r["stopped"], source="#266 stall scan")
    json.dump(s, open(os.path.join(d, "summary.json"), "w"), indent=1)
    return s


def map_cmd(B, h, out, raw266):
    """Level 0 of #41's chain on G's prompt member (p*_h - 1e-8): every zero of r_+ (+ to -) in every column, with r_-, e^-f and r there,
    and where the tracked horizon's r_- reaches 0. Answers whether the prompt branch's trapped region ends or another one appears."""
    import settled_mass_b as b
    os.makedirs(out, exist_ok=True)
    ps = pstar_for(raw266, B, h, out)["ps"]
    b.set_family("G", B)
    t0 = time.time()
    r = b.g.run_real_g(h, 1e-8, ps)
    L = r["levels"][0]
    rows = []
    for c in range(L.Np):
        try:
            cc, up, um, al = sm.cell_window(L, c, 0, L.Nm - 2)
        except Exception:
            continue
        rp, rm = up[0], um[0]
        for j in np.where(al[:-1] & al[1:] & (rp[:-1] > 0) & (rp[1:] <= 0))[0]:
            fr = rp[j] / (rp[j] - rp[j + 1])
            lin = lambda a: float(a[j] + fr * (a[j + 1] - a[j]))       # noqa: E731
            rows.append((c, L.xp0 + (c + 0.5) * L.hp, L.xm0 + (j + 0.5 + fr) * L.hm, lin(cc[0]), lin(rm), math.exp(-lin(cc[1]))))
    a = np.array(rows) if rows else np.zeros((0, 6))
    np.savez(os.path.join(out, "zeros.npz"), c=a[:, 0], xp=a[:, 1], xm=a[:, 2], r=a[:, 3], rm=a[:, 4], F=a[:, 5])
    s = r["ser"]
    trapped = a[a[:, 4] < 0] if len(a) else a
    summ = dict(B=B, h=h, ps=ps, status=r["status"], tracked_cols=int(len(s["c"])), tracked_xp_end=float(s["xp"][-1]) if len(s["xp"]) else None,
                tracked_rm_end=float(s["rm"][-1]) if len(s["rm"]) else None, zeros=int(len(a)), columns_with_zeros=int(len(set(a[:, 0]))) if len(a) else 0,
                last_trapped_xp=float(trapped[:, 1].max()) if len(trapped) else None, untrapped_zeros=int((a[:, 4] >= 0).sum()) if len(a) else 0,
                Np=int(L.Np), Nm=int(L.Nm), secs=round(time.time() - t0, 1))
    json.dump(summ, open(os.path.join(out, "map.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)


def summary_cmd(root, mutate=None):
    """#287's table from the maps of `mapall`: per (B, h) the trapped stretch of the r_+ = 0 crossings after x+ = 2 (r_- < -1e-3), the
    largest r on it, and r_- at the last crossing of level 0. Check TS (declared in I287-win's README): the stretch's ends within 2 %
    between h = 0.01 and 0.005 at each B. Check UT: r_- > 0 at every crossing from the stretch's end + 0.5 to the end of level 0.
    Mutation h_mix: B = 0.2's h = 0.005 map read for B = 0.165 (TS fails)."""
    print(f"settled_mass_prompt.py summary {root}: numpy {np.__version__}, mutation {mutate}")
    print("  B      h       crossings  trapped stretch x+      max r on it  r_- at the last crossing (x+)   status of #41's tracker")
    st, bad = {}, []
    for B in (0.165, 0.175, 0.2):
        for h in (0.02, 0.01, 0.005):
            src = (0.2 if (mutate == "h_mix" and B == 0.165 and h == 0.005) else B)
            d = os.path.join(root, "runs", f"G_B{src:g}_h{h:g}")
            z, m = np.load(os.path.join(d, "zeros.npz")), json.load(open(os.path.join(d, "map.json")))
            t = (z["xp"] > 2.0) & (z["rm"] < -1e-3)
            a, b_ = float(z["xp"][t].min()), float(z["xp"][t].max())
            st[(B, h)] = (a, b_)
            after = z["xp"] >= b_ + 0.5
            ut = bool(after.any() and (z["rm"][after] > 0).all())
            if not ut:
                bad.append(f"UT B{B:g} h{h:g}")
            print(f"  {B:<6g} {h:<7g} {len(z['xp']):<10d} {a:.4f} to {b_:.4f}      {float(z['r'][t].max()):.4f}       {float(z['rm'][-1]):+.4f} ({float(z['xp'][-1]):.2f})"
                  f"              {m['status']}")
    for B in (0.165, 0.175, 0.2):
        rel = max(abs(x / y - 1) for x, y in zip(st[(B, 0.01)], st[(B, 0.005)]))
        ok = rel <= 0.02
        print(f"[{'pass' if ok else 'FAIL'}] TS B = {B:g}: the stretch's ends at h = 0.01 against 0.005 differ by {rel:.2%} at most (bar 2 %)")
        if not ok:
            bad.append(f"TS B{B:g}")
    print(f"[{'pass' if not any(x.startswith('UT') for x in bad) else 'FAIL'}] UT: r_- > 0 at every crossing from the stretch's end + 0.5 to the end of level 0, all nine maps")
    print(f"\nfailed {bad}; mutation {mutate}")
    return 1 if bad else 0


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    patch()
    if cmd == "job":
        import settled_mass_b as b
        B, h = float(o["B"]), float(o["h"])
        if "raw266" in o:
            pstar_for(o["raw266"], B, h, o["pstar"])
        b.job_cmd("G", B, h, o["out"], o["pstar"])
    elif cmd == "mapall":
        for B in (0.165, 0.175, 0.2):
            for h in (0.02, 0.01, 0.005):
                d = os.path.join(o["raw"], "runs", f"G_B{B:g}_h{h:g}")
                if os.path.exists(os.path.join(d, "map.json")):
                    continue
                try:
                    map_cmd(B, h, d, o["raw266"])
                except Exception as e:
                    os.makedirs(d, exist_ok=True)
                    json.dump(dict(error=repr(e)), open(os.path.join(d, "error.json"), "w"))
                    print(f"B {B:g} h {h:g}: {e!r}", flush=True)
    elif cmd == "summary":
        sys.exit(summary_cmd(o["raw"], o.get("mutate")))
    elif cmd == "map":
        map_cmd(float(o["B"]), float(o["h"]), o["out"], o["raw266"])
    elif cmd == "planted":
        F1, K = sm.CRIT["F1"], sm.CRIT["K"]
        for h in (0.02, 0.01, 0.005):
            out, e = sm.schw_planted(h, F1, K, sm.nc_of(h))
            s = out["ser"]
            print(f"h {h:g}: status {out['status']}, errors {e}, F_end {s['F'][-1]:.4g}", flush=True)
    elif cmd == "lanes":
        import settled_mass_rn_jobs as rj
        root, lane, nl = o["raw"], int(o["lane"]), int(o["nlanes"])
        runs = os.path.join(root, "runs")
        groups = [ln.split() for ln in open(o["jobs"]) if ln.strip() and not ln.startswith("#")]
        for i, (B, H) in enumerate(groups):
            if i % nl != lane:
                continue
            d = os.path.join(runs, f"G_B{float(B):g}", f"h{float(H):g}")
            logs = os.path.join(d, "logs")
            if rj.rc_ok(logs, "job"):
                continue
            t0 = time.time()
            rc = rj.run([sys.executable, os.path.abspath(__file__), "job", f"--B={B}", f"--h={H}", f"--out={os.path.join(d, 'chain')}",
                         f"--pstar={runs}", f"--raw266={o['raw266']}"], logs, "job", "dry" in o)
            print(f"{time.strftime('%F %T')} lane {lane}: B {B} h {H} job rc={rc} {time.time() - t0:.0f} s", flush=True)
        print(f"{time.strftime('%F %T')} lane {lane}: finished", flush=True)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
