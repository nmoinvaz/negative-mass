"""#437 stage 1: where does RD6 of #379 lose its digits at cutoff V >= 18 (README of negative-mass-raw/I437-mac).

Rebuilds #379's chain, Laurent integrand I, the 190 integrations by parts (Phi = sum F) and the boundary terms (omega7_g9_red.BC, imported unmodified), then checks

  H0     the harness reproduces #379's RD6 scan over the cutoff V (N 40, w 1/2, 140 digits, the smaller of Omega_7 = 0, 1/2)
  ID     I - I_final = d(Phi) as an identity of polynomials in the generators
  PLANT  planted antiderivatives F = u g through the same node values and quadrature as the real I: e_g = quad(dF) - [F(theta_V) - F(0)]
  SP     diff = quad(I) - (sum B + quad(I_final)) = E1 + E2, E1 = quad(I - I_final) - [Phi(theta_V) - FP_0 Phi], E2 = Phi(theta_V) - FP_{pi/2} Phi
  LOC    reading of the shares |E1|/|diff|, |E2|/|diff| (printed, no bar)

    python omega7_g9_followups_437.py [--mutate=NAME] [--chain-cache=PATH]

Run from notes/wormhole_largeD with the repository venv. Exit status 1 when a check fails.
Values at the cutoff theta_V (v = V) are not nodes of the Chebyshev grid: the closed-form generators are evaluated at v = V, the
cumulative ones are the grid's own end integrals (the constants Jn2, Jn3, Jnl, Jmx of Nodes8, and sums with the same weights)."""
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_fp as fpm  # noqa: E402
import omega7_g9_ibp as ibp  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import omega7_g9_red as red  # noqa: E402

MUTATIONS = ("id_step", "plant_pert", "split_swap")
MUTATE = None
RESULTS = []
DPS, N_PAN, W_PAN = 140, 40, (1, 2)
SCAN = (8, 10, 12, 14, 16, 18, 20, 24)                  # the scan of #379
SCAN_EXPECT = {8: 5.8, 10: 12.0, 12: 20.3, 14: 30.5, 16: 41.5, 18: 28.4, 20: 11.7, 24: 0.0}
V_PLANT = (14, 16, 18, 20)
V_SP = (14, 16, 18, 20, 22)
V_BAR = (18, 20, 22)
GS = ("1", "lt", "lt^2", "lt^3", "lt^4", "th", "C", "lt*C", "D3", "K2", "K3", "N2", "N3", "MX", "NL")


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def gmono(spec):
    """the generator monomial named like 'lt^3' or 'lt*C' as an X (the polynomial in the generators); '1' is the constant"""
    if spec == "1":
        return ibp.X.const(1)
    kw = {}
    for part in spec.split("*"):
        name, _, e = part.partition("^")
        kw[name] = kw.get(name, 0) + (int(e) if e else 1)
    return ibp.X({ibp.mono(**kw): fpm.PR.one})


def sigma_F(steps):
    tot = ibp.X()
    for _, F in steps:
        tot = tot + F
    return tot


def fp_phi(Phi, kit, which):
    """FP_{pi/2} or FP_0 of Phi as a parameter-ring element, and the sum of the divergent parts {(n, k): PR}"""
    tot, div = fpm.PR.zero, {}
    for ge, c in Phi.d.items():
        a, d = kit.fp(ge, which)
        tot = tot + c * a
        for k, v in d.items():
            div[k] = div.get(k, fpm.PR.zero) + c * v
    return tot, {k: v for k, v in div.items() if v != 0}


def end_values(B, nd):
    """the generators at theta_V (v = V): closed forms at v = V, the cumulative ones as the grid's end integrals"""
    q = mp.ln2
    V = mp.mpf(B.P) * B.w                                                       # the end of the last panel
    l = V * V
    cs = mp.exp(-l / 2)
    u = mp.sqrt(mp.expm1(l))
    th = mp.acos(cs)
    a2 = 2 * mp.asin(cs)
    C = mp.clsin(2, a2)
    D3 = mp.clcos(3, a2) + 3 * mp.zeta(3) / 4
    lt = -l / 2 + q
    Wf = nd.Wf
    Lc2 = mp.fdot(Wf, [e * e for e in nd.flat(nd.ell)])
    ev = {"lt": lt, "u": u, "ui": 1 / u, "th": th, "C": C, "D3": D3,
          "K2": Lc2 + q * C - q**2 * th,
          "K3": mp.fdot(Wf, [x**3 for x in nd.gen["lt"]]),
          "N2": nd.Jn2, "N3": nd.Jn3, "NL": nd.Jnl, "MX": nd.Jmx,
          "D4": mp.fdot(Wf, [2 * x for x in nd.gen["D3"]])}
    return ev


def value_end(nd, ev, x):
    """the value of an X at theta_V from the end values of the generators"""
    tot = mp.mpf(0)
    for ge, c in x.d.items():
        cf = nd.pr_value(c)
        if cf == 0:
            continue
        t = cf
        for name, e in zip(fpm.GN, ge):
            if e:
                t *= ev[name] ** e
        tot += t
    return tot


def build(V):
    B = nm.PanelK(N_PAN, mp.mpf(W_PAN[0]) / W_PAN[1], V)
    nd = nm.Nodes8(B)
    if MUTATE == "plant_pert":
        n = B.N
        tail = nd.gen["N2"]
        for i in range(len(tail) - n, len(tail)):
            tail[i] = tail[i] * (1 + mp.mpf(10) ** -95)
    return B, nd


def setw7(nd, o7):
    pv = nd.params()
    pv["w7"] = o7
    nd.pvals = pv


def main():
    global MUTATE
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--chain-cache="):
            red.CACHE = a.split("=", 1)[1]
    D.MUTATE = None
    red.D = D
    mast.D = D
    t0 = time.time()
    bc = red.BC()
    mp.mp.dps = DPS
    steps = list(bc.R.steps)
    if MUTATE == "id_step":
        name, F = steps[7]
        steps[7] = (name, F.scale(2))
    Phi = sigma_F(steps)
    print(f"control: {MUTATE}; I {len(bc.I.d)} monomials, I_final {len(bc.If.d)}, Phi {len(Phi.d)} monomials over {len(steps)} steps ({time.time() - t0:.0f} s)", flush=True)

    # ID: I - I_final - d(Phi) has no monomial
    resid = (bc.I - bc.If) - ibp.deriv(Phi)
    report("ID", len(resid.d) == 0, f"I - I_final - d(sum of the {len(steps)} recorded F): {len(resid.d)} monomials left")

    kit = bc.kit
    fp_pi2, div_pi2 = fp_phi(Phi, kit, "pi2")
    fp_zero, div_zero = fp_phi(Phi, kit, "zero")
    same = (fp_pi2 - fp_zero) - bc.Bsum
    print(f"  INFO FP_pi/2 Phi - FP_0 Phi - sum B[F] in the parameter ring: {len(same.terms())} terms left; divergent parts of Phi at pi/2: {len(div_pi2)} "
          f"entries (x^n L^k), at 0: {len(div_zero)} entries", flush=True)

    Fs = {g: ibp.X.gen("u") * gmono(g) for g in GS}
    Is = {g: ibp.deriv(Fs[g]) for g in GS}

    h0, plant, sp_rows = {}, {}, {}
    for V in sorted(set(SCAN) | set(V_PLANT) | set(V_SP)):
        t1 = time.time()
        B, nd = build(V)
        u = nd.flat(nd.u)
        uV = mp.sqrt(mp.expm1(mp.mpf(B.P) * B.w * mp.mpf(B.P) * B.w))
        if V in SCAN or V in V_SP:
            digs, quads = [], {}
            for lab, o7 in (("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
                setw7(nd, o7)
                vI = nd.valuesX(bc.I)
                vF = nd.valuesX(bc.If)
                q1 = nd.integral(vI)
                q2 = nd.integral(vF) + nd.pr_value(bc.Bsum)
                digs.append(float(nm.digits(q1, q2)))
                quads[lab] = (q1, q2, q1 - nd.integral(vF))
            h0[V] = min(digs)
            if V in V_SP:
                setw7(nd, mp.mpf(0))
                ev = end_values(B, nd)
                q1, q2, qd = quads["0"]
                diff = q1 - q2
                phiV = value_end(nd, ev, Phi)
                f0 = nd.pr_value(fp_zero)
                fpi = nd.pr_value(fp_pi2)
                E1 = qd - (phiV - f0)
                E2 = phiV - (f0 if MUTATE == "split_swap" else fpi)
                sp_rows[V] = (diff, E1, E2, phiV, fpi)
        if V in V_PLANT:
            setw7(nd, mp.mpf(0))
            ev = end_values(B, nd)
            row = {}
            for g in GS:
                qv = nd.integral(nd.valuesX(Is[g]))
                row[g] = (qv - value_end(nd, ev, Fs[g])) / ev["u"]
            plant[V] = row
        print(f"  V {V}: u_V {mp.nstr(uV, 5)}, RD6 digits {h0.get(V)} ({time.time() - t1:.0f} s)", flush=True)
        del B, nd

    # H0
    bad = {V: (h0[V], SCAN_EXPECT[V]) for V in SCAN if abs(h0[V] - SCAN_EXPECT[V]) > 0.15}
    report("H0", not bad, "RD6 digits (smaller of Omega_7 = 0, 1/2) at V " + ", ".join(f"{V}: {h0[V]:.1f}" for V in SCAN)
           + "; #379: " + ", ".join(f"{SCAN_EXPECT[V]}" for V in SCAN) + f"; outside 0.15: {bad or 'none'}")

    # PLANT
    print("  planted e_g / u_V (quad(dF) - F(theta_V)) / u_V, F = u g:")
    print("  | g | " + " | ".join(f"V {V}" for V in V_PLANT) + " |")
    for g in GS:
        print(f"  | {g} | " + " | ".join(mp.nstr(plant[V][g], 4) for V in V_PLANT) + " |")
    worst = {V: max(abs(plant[V][g]) for g in GS) for V in V_BAR if V in plant}
    ok = all(w <= mp.mpf(10) ** -100 for w in worst.values())
    report("PLANT", ok, "max over g of |e_g/u_V| " + ", ".join(f"V {V}: {mp.nstr(w, 4)}" for V, w in worst.items()) + " (bar 1e-100; the real defect is 5.6e-91 at V 18)")

    # SP and LOC
    ok = True
    parts = []
    for V in V_SP:
        diff, E1, E2, phiV, fpi = sp_rows[V]
        err = abs(E1 + E2 - diff)
        rel = err / abs(diff) if diff != 0 else mp.mpf(0)
        if V in V_BAR and not rel <= mp.mpf(10) ** -6:
            ok = False
        parts.append(f"V {V}: diff {mp.nstr(diff, 5)}, E1 {mp.nstr(E1, 5)}, E2 {mp.nstr(E2, 5)}, |E1+E2-diff|/|diff| {mp.nstr(rel, 3)}")
    report("SP", ok, "; ".join(parts) + " (bar 1e-6 at V 18, 20, 22)")
    for V in V_BAR:
        diff, E1, E2, phiV, fpi = sp_rows[V]
        s1, s2 = abs(E1) / abs(diff), abs(E2) / abs(diff)
        verdict = "E1 (node values or quadrature)" if s1 >= mp.mpf("0.9") else ("E2 (tail treatment)" if s2 >= mp.mpf("0.9") else "both")
        print(f"  LOC V {V}: |E1|/|diff| {mp.nstr(s1, 5)}, |E2|/|diff| {mp.nstr(s2, 5)}; Phi(theta_V) {mp.nstr(phiV, 8)}, FP_pi/2 Phi {mp.nstr(fpi, 8)}; reading: {verdict}", flush=True)

    bads = [c for c, ok_ in RESULTS if not ok_]
    print(f"\n{len(RESULTS)} checks, {len(bads)} failed{': ' + ', '.join(bads) if bads else ''} ({time.time() - t0:.0f} s)")
    return 1 if bads else 0


if __name__ == "__main__":
    sys.exit(main())
