#!/usr/bin/env python3
"""Family G's settled mass against delta and its stall member at D = 5 and 6 (#298).

#246's apparent-horizon chain at D = 5, 6 (settled_mass_d56.py: #41's chain, K = 28, M = r^(n-1)/2 on the horizon) for family G at A = p*_h - delta, and the static
member the data stall near (throat radius r_th, asymmetry gamma_1, speed dr_th/dtau) at departure, measured by #267's reading (settled_mass_b.py's pair, slices and
`member_at`, #225's throat_locus.py) carried to ND = 3, 4. The settled mass is set against the member's radius at departure.

A thin driver. It imports settled_mass_d56.py (#246; and through it settled_mass.py, settled_mass_g.py, threshold.py, dn.py), settled_mass_b.py (#266),
settled_mass_member.py (#267), throat_locus.py (#225) and throat_drift.py (#255), all unchanged.

    python3 settled_mass_delta_d56.py pstar   --n=N --k=K --out=DIR                 copy #246's p*_h of G (D = N + 2, h index K) into DIR, in both layouts
    python3 settled_mass_delta_d56.py job     --n=N --k=K --e=E --out=DIR            #246's chain at p*_h - 10^-E (series of M_AH)
    python3 settled_mass_delta_d56.py member  --n=N --k=K --e=E --out=DIR            the pair p*_h -/+ 10^-E kept whole: locus, profile slices, member rows
    python3 settled_mass_delta_d56.py read    --n=N --root=DIR --pstar=DIR [--k=K --e=E]   the member at departure and the plateau of the stored runs (development)

Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = n + 2, M = r^(n-1)/2 on the apparent horizon (r_+ = 0), t = (x+ + x-)/sqrt2.
Status words as in AGENTS.md: every mass and every member parameter is numerical evidence.
"""
import json
import math
import os
import resource
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_d56 as d56     # noqa: E402  (#246's driver: the chain at D = 5, 6, the planted Tangherlini)
import settled_mass_b as b         # noqa: E402  (#266's pair, slices, departure time, member_at)
import settled_mass_member as mem  # noqa: E402  (#267's pair arrays and speed reading)
dn, sm, smg, th, tl = d56.dn, d56.sm, d56.smg, d56.th, b.tl

SQ2 = math.sqrt(2.0)
MUT = None
FAM, B0 = "G", 0.1
NS = (3, 4)                                                  # D = 5, 6
KS = (1, 2)                                                  # #246's finest two h per D (k = 0, 1, 2 coarse to fine)
E_ALL = (11, 10, 9, 8, 6, 4)                                 # delta = 10^-e: the coordinator's six (>= 10 x the roundoff floor of p*_h, #227), fine to coarse
I246 = os.path.expanduser("~/Source/negative-mass-raw/I246-dh610")
I267 = os.path.expanduser("~/Source/negative-mass-raw/I267-mac")
EPS_DEP, EPS_ALT = 1e-3, 1e-2                                # #267's departure definition and its post hoc alternative


def mut(name):
    return MUT == name


def delta_of(e):
    return 10.0 ** (-float(e))                               # the chain and the pair use the same double, as #267's `delta_of`


def set_nd(n):
    """Select the dimension in the imported modules; the fit cache of #266's `refit` is keyed without n, so it is emptied."""
    b.ND = n
    b._FIT.clear()


def tag_of(n, k):
    return f"D{n + 2}_G_k{k}"


# --------------------------------------------------------------------------------------------------------------------
# p*_h (#246's, read) and the runs
# --------------------------------------------------------------------------------------------------------------------
def pstar_cmd(n, k, out):
    """#246's p*_h of G at (n, k) copied into `out`: as #246's own json (the layout of settled_mass_d56.job_cmd) and as the summary #266's `member_cmd` reads."""
    src = os.path.join(I246, "runs", f"pstar_D{n + 2}_G_k{k}.json")
    pj = json.load(open(src))
    os.makedirs(out, exist_ok=True)
    json.dump(pj, open(os.path.join(out, os.path.basename(src)), "w"), indent=1)
    h = pj["h"]
    pb = os.path.join(out, "G_B0.1", f"h{h:g}", "pstar")
    os.makedirs(pb, exist_ok=True)
    json.dump(dict(fam=FAM, B=B0, h=h, ps=pj["ps"], lo=pj["lo"], hi=pj["hi"], source=src.replace(os.path.expanduser("~"), "~"), n=n, k=k), open(os.path.join(pb, "summary.json"), "w"), indent=1)
    print(json.dumps(dict(n=n, k=k, h=h, ps=pj["ps"], hi_lo=pj["hi"] - pj["lo"])), flush=True)


def pstar_of(pdir, n, k):
    return json.load(open(os.path.join(pdir, f"pstar_D{n + 2}_G_k{k}.json")))


def job_cmd(n, k, e, out, pdir):
    """The chain at A = p*_h - 10^-e: #246's `job_cmd` unchanged (fates at p*_h -/+ delta, then #41's chain to e^{-f} = 4.0e8 on the horizon)."""
    d56.job_cmd(n, FAM, k, delta_of(e), out, pdir)


def member_cmd(n, k, e, out, pdir):
    """#266's `member_cmd` at the pair p*_h -/+ 10^-e at D = n + 2: whole runs through throat_locus.sweep, the locus, profile slices every 0.5 in t, the member fitted on each."""
    set_nd(n)
    pj = pstar_of(pdir, n, k)
    t0 = time.time()
    b.member_cmd(FAM, B0, pj["h"], out, os.path.join(pdir), e=float(e))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    json.dump(dict(n=n, D=n + 2, k=k, e=e, h=pj["h"], ps=pj["ps"], secs=round(time.time() - t0, 1), maxrss_MB=round(rss, 1)), open(os.path.join(out, "summary.json"), "w"), indent=1)


# --------------------------------------------------------------------------------------------------------------------
# readings from the stored runs
# --------------------------------------------------------------------------------------------------------------------
def load_member(base, h):
    return dict(h=h, loc=dict(np.load(base + "/locus.npz")), m=json.load(open(base + "/member.json")))


def member_reading(base, h, n, eps=EPS_DEP):
    """#267's reading at departure (the unstable mode's part of the pair reaches eps of r_th; the member fitted on the pair's mean profile by #225's fit_asym) at D = n + 2:
    t_dep, r_th, s_th, gamma_1, the fit's rms residual at the two slices around it, and dr_th/dtau of the pair's mean at t_dep (#255's local slope)."""
    set_nd(n)
    e = load_member(base, h)
    m = b.member_at(e, eps, "m")
    rows = e["m"]["rows"]
    ts = np.array([r["t"] for r in rows])
    if np.isfinite(m["t_dep"]) and ts[0] <= m["t_dep"] <= ts[-1]:
        k = min(max(int(np.searchsorted(ts, m["t_dep"])), 1), len(rows) - 1)
        m["rms"] = float(max(rows[k - 1]["rms_m"], rows[k]["rms_m"]))
        m["speed"] = mem.speed_at(e["loc"], m["t_dep"])
    else:
        m["rms"], m["speed"] = float("nan"), float("nan")
    m["eps"] = eps
    return m


def load_chain(base, n, h):
    s = dict(np.load(base + "/series.npz"))
    i = json.load(open(base + "/summary.json"))
    return s, i, d56.summary_n(s, h, n)


def read_cmd(n, root, pdir, ks=KS, es=E_ALL):
    """Development listing: for each (k, e) with stored runs under `root`: the plateau of M_AH and the member at departure (eps = 1e-3 and 1e-2)."""
    print(f"D = {n + 2}: h, e, T40(-), T40(+), M plateau (last 1.0 of x+), flux05, t_dep, r_th, gamma_1, speed, rms | eps = 1e-2: t_dep, r_th, gamma_1")
    for k in ks:
        pj = pstar_of(pdir, n, k)
        h = pj["h"]
        for e in es:
            base = os.path.join(root, tag_of(n, k), f"e{e}")
            try:
                s, i, q = load_chain(base + "/chain", n, h)
            except Exception as ex:
                print(f"  k = {k} e = {e}: no chain ({ex!r})")
                continue
            line = f"  h = {h:.6g} e = {e:>2}: T {i['point']['T']:.3f}/{i['up']['T']:.3f} plat {q['plat1']:.6f} flux {q['flux05']:.1e} F_end {s['F'][-1]:.3g} {i['secs']:.0f}s {i['maxrss_MB']:.0f}MB"
            try:
                m3 = member_reading(base + "/member", h, n, EPS_DEP)
                m2 = member_reading(base + "/member", h, n, EPS_ALT)
                line += (f" | t_dep {m3['t_dep']:.3f} r_th {m3['r_th']:.6f} g1 {m3['g1']:.6f} rdot {m3['speed']:+.5f} rms {m3['rms']:.1e}"
                         f" | eps 1e-2: {m2['t_dep']:.3f} {m2['r_th']:.6f} {m2['g1']:.6f}")
            except Exception as ex:
                line += f" | no member ({ex!r})"
            print(line, flush=True)


def main():
    global MUT
    argv = sys.argv[1:]
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    cmd = argv[0] if argv else "help"
    if "mutate" in opts:
        MUT = opts["mutate"]
    import platform
    import numba as nb
    la = open("/proc/loadavg").read().split()[:3] if platform.system() == "Linux" else ["?"]
    print(f"settled_mass_delta_d56.py {cmd} {opts}: numba {nb.__version__}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, "
          f"load average at start {' '.join(la)}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "pstar":
        pstar_cmd(int(opts["n"]), int(opts["k"]), opts["out"])
    elif cmd == "job":
        job_cmd(int(opts["n"]), int(opts["k"]), int(opts["e"]), opts["out"], opts["pstar"])
    elif cmd == "member":
        member_cmd(int(opts["n"]), int(opts["k"]), int(opts["e"]), opts["out"], opts["pstar"])
    elif cmd == "read":
        read_cmd(int(opts["n"]), opts["root"], opts["pstar"], ks=(int(opts["k"]),) if "k" in opts else KS, es=(int(opts["e"]),) if "e" in opts else E_ALL)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
