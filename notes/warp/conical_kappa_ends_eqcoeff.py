"""What the crate's mutation `eq-coeff` does to the end check of conical_kappa_ends.py, and whether the check can see it (#203).

`eq-coeff` (conical_global/src/model.rs, conical_poly) changes the coefficient of the term F F'^2 F'' eta^2 of N from -6 to -5, that is
  N -> N + D,  D = F F'^2 eta^2 F'',   a1 -> a1 + F F'^2 eta^2   (a1 the coefficient of F'' in N = a3 F''^3 + a2 F''^2 + a1 F'' + a0).
walkstate takes F'' with the start state and uses N only through its derivatives, so with the mutation N_mut stays at the value D0 it has at the
start and the walk follows the root of N_mut - D0 (model A). Model B, N_mut re-rooted at the start (F'' jumps by -D0/N_F''), is printed for contrast.
For each record, from the crate check's start state stored in the run's row (crate_in),
  - the module's DP5 (rtol 1e-12) continues the ODE below the curve with N, with N_mut - D0 (A) and with N_mut (B); the baseline end must equal the
    run's stored end, and the shift of the end under A is the prediction of the crate's shift;
  - the prediction and its ratio to the bar END_TOL max(1, eta_e) are printed before the crate is called;
  - the crate's walkstate (order 30) runs unmutated and with --mutate=eq-coeff from the same state; the check fails when the mutated end is not an
    a3->0 within the bar of the continuation's end.
From this directory, with the crate built and the rows of the run:
  python3 conical_kappa_ends_eqcoeff.py ROWS_A.jsonl,ROWS_B.jsonl [FI:C ...] > conical_kappa_ends_eqcoeff_output.txt
Without FI:C it takes the records of RECORDS.
"""
import sys

_argv, sys.argv = sys.argv, [sys.argv[0]]
import conical_kappa_ends as ke  # noqa: E402

sys.argv = _argv

RECORDS = ((1.5, 30000.0), (128.0, 3000.0), (128.0, 300.0), (128.0, 30.0))


def unhl(s):
    mpm = ke.mp()
    hi, lo = s.split(":")
    return mpm.mpf(hi) + mpm.mpf(lo)


def mutated(co, offset=0):
    co2 = list(co)
    a1, a0 = co[2], co[3]
    co2[2] = lambda F, g, e: a1(F, g, e) + F * g * g * e * e
    co2[3] = lambda F, g, e: a0(F, g, e) - offset
    return co2


def check_term():
    """the coefficient of F F'^2 F'' eta^2 in N is -6"""
    import sympy as sp
    ce = ke.eta0()
    return sp.Poly(ce.N_expr(2), ce.F0, ce.F1, ce.F2, ce.ETA).coeff_monomial(ce.F0 * ce.F1**2 * ce.F2 * ce.ETA**2)


def one(row):
    mpm = ke.mp()
    mpm.mp.dps = 34
    co = ke.coef_fns()
    fi, c = row["fi"], row["c"]
    print(f"record F_inf={fi:g} C={c:g}")
    cin = row.get("crate_in")
    if (row.get("cont") or {}).get("end_label") != "a3->0" or not cin:
        print("   not used: no a3->0 end or no stored start")
        return None
    z = max(cin["starts"], key=int)
    args = cin["starts"][z]["args"]
    eta, F, g, x2 = mpm.mpf(args[0]), unhl(args[1]), unhl(args[2]), unhl(args[3])
    eta_e = mpm.mpf(row["cont"]["eta_e"])
    below = mpm.mpf(cin["starts"][z]["below"])
    bar = ke.END_TOL * max(1, eta_e)
    a = [cc(F, g, eta) for cc in co]
    dN = F * g * g * eta**2 * x2
    NF = 3 * a[0] * x2**2 + 2 * a[1] * x2 + a[2]
    print(f"   start {z} d0 = {mpm.nstr(below, 5)} below the crossing, the end {cin['end_dist']} below it; at the start D0 = {mpm.nstr(dN, 4)}, "
          f"N_F'' F'' = {mpm.nstr(NF * x2, 4)}, so F'' changes by {mpm.nstr(-dN / NF / x2, 3)} of itself if N_mut is re-rooted")
    ends = {}
    for tag, cc in (("N", co), ("A", mutated(co, dN)), ("B", mutated(co))):
        o, _ = ke.run_continuation(cc, (eta, F, g), x2, below, rtol="1e-12")
        ends[tag] = (o["end_label"], ke.end_eta(o) if o["end_label"] == "a3->0" else None)
    base = ends["N"][1]
    print(f"   baseline continuation from the start: {ends['N'][0]} at {mpm.nstr(base, 17) if base is not None else None}; the run's end {mpm.nstr(eta_e, 17)}; "
          f"difference {mpm.nstr(base - eta_e, 3) if base is not None else None}")
    preds = {}
    for tag, what in (("A", "N held at its start value, as walkstate does"), ("B", "re-rooted at the start")):
        if ends[tag][1] is None or base is None:
            print(f"   prediction {tag} ({what}): the continuation ends {ends[tag][0]}")
        else:
            preds[tag] = ends[tag][1] - base
            print(f"   prediction {tag} ({what}): shift of the end {mpm.nstr(preds[tag], 4)}, {mpm.nstr(abs(preds[tag]) / bar, 3)} of the bar {mpm.nstr(bar, 3)}")
    tgt = float(eta_e) * (1 - 1e-6)
    u = ke.crate_end(args, tgt)
    m = ke.crate_end(args, tgt, mutate="eq-coeff")
    shift = mpm.mpf(m[2]) - mpm.mpf(u[2]) if m[2] is not None and u[2] is not None else None
    fires = not ke.crate_agrees(m, eta_e)
    print(f"   crate (order 30): unmutated end {u[2]!r} ({u[1]}), mutated end {m[2]!r} ({m[1]}), shift {mpm.nstr(shift, 4) if shift is not None else None}, "
          f"|mutated end - run's end| {mpm.nstr(abs(mpm.mpf(m[2]) - eta_e), 4) if m[2] is not None else None} = "
          f"{mpm.nstr(abs(mpm.mpf(m[2]) - eta_e) / bar, 3) if m[2] is not None else None} of the bar: the check {'FAILS' if fires else 'passes'} with the mutation")
    if shift is not None and "A" in preds and preds["A"] != 0:
        print(f"   crate shift / prediction A = {mpm.nstr(shift / preds['A'], 4)}")
    return preds.get("A"), shift, fires, bar


def main(argv):
    print(f"coefficient of F F'^2 F'' eta^2 in N: {check_term()}")
    rows = ke.read_rows([p for p in argv[0].split(",") if p])
    keys = [tuple(float(v) for v in a.split(":")) for a in argv[1:]] or list(RECORDS)
    res = [one(rows[k]) for k in keys if k in rows]
    res = [r for r in res if r and r[0] is not None and r[1] is not None]
    over = [r for r in res if abs(r[0]) > r[3]]
    print(f"\nrecords used {len(res)}; predicted shift above the bar on {len(over)}; the check fails with the mutation on {sum(1 for r in res if r[2])}, "
          f"on {sum(1 for r in over if r[2])} of those above the bar")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
