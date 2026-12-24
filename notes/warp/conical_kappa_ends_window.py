"""The continuation of one record of conical_kappa_ends.py (#203) step by step between LO and HI d0 below the start state: at each
accepted step the followed F'', the three roots of the cubic (real parts, imaginary part when it is not zero), the rank of the followed root
and its relative distance to the nearest other root.  Same crossing state, same code path as the run of record.
  python3 conical_kappa_ends_window.py FI:C RTOL DIGITS CAP LO HI > out.txt
"""
import sys

_argv, sys.argv = sys.argv, [sys.argv[0]]
import conical_kappa_ends as ke  # noqa: E402

sys.argv = _argv


def main(argv):
    fi, c = (float(v) for v in argv[0].split(":"))
    rtol, dps, cap, lo, hi = argv[1], int(argv[2]), float(argv[3]), float(argv[4]), float(argv[5])
    mpm = ke.mp()
    co = ke.coef_fns()
    rec = [r for r in ke.load_records() if r["fi"] == fi and (r["c"][0] if isinstance(r["c"], list) else r["c"]) == c][0]
    j, x, st = ke.approach(fi, c, rec["xstar"])
    r1, r2, s1, s2 = ke.classify_flow(co, mpm.mpf(rec["xstar"]), x, st)
    d0 = s2["kz"] / s2["eta_kappa"]
    end = r2["end"]
    mpm.mp.dps = dps
    eta0 = mpm.mpf(end[0])
    print(f"record F_inf={fi:g} C={c:g}: d0 {mpm.nstr(d0, 6)}, eta_kappa {mpm.nstr(s2['eta_kappa'], 17)}, start {mpm.nstr(eta0, 17)}; rtol {rtol}, {dps} digits, step cap {cap}")
    print("distance below the start in d0 | followed F'' | the three roots, ascending | rank | gap to the nearest other root")
    prev = []

    def observe(kind, eta, Y, xx, rts):
        z = (eta0 - eta) / d0
        if rts is None or not lo <= z <= hi:
            return
        order = sorted(range(len(rts)), key=lambda i: mpm.re(rts[i]))
        f = min(range(len(rts)), key=lambda i: abs(rts[i] - xx))
        rank = order.index(f)
        gap = min(abs(rts[f] - rts[i]) for i in range(len(rts)) if i != f) / abs(rts[f])
        roots = ", ".join(mpm.nstr(mpm.re(rts[i]), 12) + ("" if abs(mpm.im(rts[i])) == 0 else f"{mpm.nstr(mpm.im(rts[i]), 3):+}i") for i in order)
        flag = "  <- rank changes" if prev and prev[0] != rank else ""
        prev[:] = [rank]
        print(f"{mpm.nstr(z, 10):>14} | {mpm.nstr(xx, 12)} | {roots} | {rank} | {mpm.nstr(gap, 3)}{flag}")

    ke_cont = ke.continue_below

    def watched(*a, **k):
        k["cap"] = cap
        inner = k["observe"]
        k["observe"] = lambda *v: (inner(*v), observe(*v))[0]
        return ke_cont(*a, **k)
    ke.continue_below = watched
    try:
        ke.run_continuation(co, end, s2["F2"], d0, rtol=rtol, dps=dps, marks=(), eta_stop=mpm.nstr(eta0 - (hi + 0.05) * d0, dps))
    finally:
        ke.continue_below = ke_cont
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
