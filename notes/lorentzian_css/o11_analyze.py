"""Summaries of a D search for #47: end classes, where the box was left, the sign-change cells, and for each
converged end the residual against the circle radius.

usage: o11_analyze.py D MAPFILE SEARCHFILE ACCEPTFILE
A report, not a check: it prints and exits 0."""
import sys, json, collections, numpy as np
import o11_lateral as ol
import o11_search as s

LIM = dict(S1=1e-10, S2=1e-8, S4=1e-8, S5=1e-9, S6=1e-6)   # the design's limits (section 5)


def passed(t):
    return (t["S1"] <= LIM["S1"] and t["S2"] <= LIM["S2"] and t["S3"][0] <= 1e-8 and t["S3"][1] <= 1e-8
            and t["S3"][2] == "CONVERGED" and t["S4"] <= LIM["S4"] and t["S5"] <= LIM["S5"] and t["S6"] >= LIM["S6"]
            and t["S7"][0] >= 1e-3 and t["S7"][1] >= 1e-3 and min(t["S8"]) >= 1e-3)


def edge(end):
    nu, P = end
    e = []
    if nu <= 0.01: e.append("nu<=0.01")
    if nu > 12: e.append("nu>12")
    if abs(P) < 1e-4: e.append("|P|<1e-4")
    if abs(P) > 1e3: e.append("|P|>1e3")
    return "+".join(e) or "other"


def main(D, mapf, searchf, accf):
    n = D - 2
    M = [json.loads(l) for l in open(mapf)]
    R = [json.loads(l) for l in open(searchf)]
    A = [json.loads(l) for l in open(accf)]
    print("map: %d shots" % len(M))
    c = collections.Counter(("P>0" if r["P"] > 0 else "P<0", r["status"]) for r in M)
    for k in sorted(c): print("  %-4s %-10s %6d" % (k[0], k[1], c[k]))
    print("search: %d starts" % len(R))
    c = collections.Counter((r["kind"], r["status"]) for r in R)
    for k in sorted(c): print("  start kind %s  %-10s %4d" % (k[0], k[1], c[k]))
    print("LEFT_BOX ends by the edge reached")
    c = collections.Counter(edge(r["end"]) for r in R if r["status"] == "LEFT_BOX")
    for k in sorted(c): print("  %-22s %4d" % (k, c[k]))
    print("STALLED ends (start -> end, residual norm)")
    for r in R:
        if r["status"] == "STALLED":
            print("  %s -> nu %.5f P %.5g  |res| %.2e  it %d" % (r["start"], r["end"][0], r["end"][1],
                                                                  np.hypot(*r["res"]), r["it"]))
    print("sign-change cell starts (kind b)")
    for r in R:
        if r["kind"] == "b":
            print("  start nu %.3f P %.4g -> %s at nu %.5g P %.5g, %d it" % (r["start"][0], r["start"][1], r["status"],
                                                                         r["end"][0], r["end"][1], r["it"]))
    for q in A:
        t = q["tests"]
        print("converged end nu %.8f P %.8g (starts %s): %s" % (q["nu"], q["P"], q["starts"],
                                                                  "ACCEPTED" if passed(t) else "rejected"))
        print("  tests " + json.dumps(t))
        rec = R[q["starts"][0]]
        nuc, f0p, f0m = ol.params(rec["end"], "o11")
        st, xh, _, _ = ol.real_axis(n, nuc, f0p, f0m)
        st0, xh0, _, _ = ol.real_axis(n, *ol.params(rec["start"], "o11"))
        RN = s.FRAC * xh0
        print("  Newton radius %.5f (0.3 x x_h at the start %.5f); real-axis x_h at the end %.5f, Cauchy x_h %.5f"
              % (RN, xh0, xh, q["xh"]))
        print("  residual of the end point against the circle radius (centre = real-axis x_h)")
        for Rr in [RN] + [f * xh for f in (0.1, 0.2, 0.3, 0.45, 0.6, 0.75)]:
            r, _, st = ol.residual(rec["end"], n, Rr, "o11", xh=xh)
            print("    R %.5f  %s" % (Rr, "n/a (" + str(st) + ")" if r is None else "|res| %.3e" % np.max(np.abs(r))))



if __name__ == "__main__":
    main(int(sys.argv[1]), *sys.argv[2:5])
