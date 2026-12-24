#!/usr/bin/env python3
"""The area of the perturbed event horizon at c = -1.5, where c2 is pure gauge (#311).

Chart of #248: ds^2 = -2 e^{-F} dV dU + r^2 dOmega^2, the member depends on Pi = -V U. The outgoing null lines of a double-null perturbed spacetime are the lines U = eps u; to first order
r(V, eps u) = r_S + eps [dr(V, 0) - u V r_Pi0], and the line r_V = 0 (the event horizon under the late-time condition H, a stationary end state) is u = d_V dr / r_Pi0, with area
dr - V d_V dr = c1 at every V. The gauge xi = xi(V) d_V + eta(U) d_U of #301's T6 shifts c2 by -eta(0) r_Pi0 and u by -eta(0), and leaves the area alone.

    eh_area.py derive [--mutate=NAME]                    sympy checks S1-S4; exit 1 when one fails
    eh_area.py march NAME... --cache=DIR [--h=..]        marches of #248's solver; stores the readings (NAME: mode, gam, mode+gam, A0, A0+gam, A1R, ..., G+gam)
    eh_area.py check --cache=DIR [--only=T0,..] [--mutate=NAME]   numerical checks on the stored readings; exit 1 when one fails
    eh_area.py table --cache=DIR                         the numbers of the note
    eh_area.py mutations DIR                             fired sets of the logs DIR/mut_<name>.log against the declared ones

Reads horizon_sector.py, full_slice.py and static_c1_members.py (read-only imports). Python: ~/venv/bin/python.
"""
import math
import os
import pickle
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
import full_slice as fs  # noqa: E402
import static_c1_members as scm  # noqa: E402
sys.argv = _ARGV

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
CACHE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--cache=")), None)
HARG = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--h=")), None)
KNOWN_D = ("s_flux", "s_sign", "s_gauge", "s_bgV")
KNOWN_N = ("n_nodisp", "n_rpi", "n_usign", "n_eta", "n_gzero", "n_c1ref", "n_lim", "n_ctl", "n_fd", "n_shoot", "n_scale")
KNOWN = KNOWN_D + KNOWN_N
assert MUT is None or MUT in KNOWN, MUT

C = -1.5
TAG = "-1.5"
AMP = 2e-3                                   # amplitude of the exact mode (#301's T7)
HL = (0.0025, 0.00125, 0.000625)
if HARG:
    HL = tuple(float(x) for x in HARG.split(","))
RECT = hs.RECT
V0R, V1R, U0R, U1R = RECT
BAR = 1e-6
VK = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 2.9)
VSHOOT = (0.5, 1.0, 2.0, 2.9)
EPSL = (1.0, 0.25, 0.0625, 0.015625, 0.00390625)
SLIST = (0.1, 0.5, 1.0)
WIN = 0.06                                   # half width of the stored window about the horizon, for the shooting
CLASSES = ("A0", "A1R", "A1L", "G")
ETA0 = 0.03 * (0.031 / 0.03 if MUT == "n_eta" else 1.0)     # the reference eta(0) (the data's is fs.ETA(0)[0] = 0.03)
GSCALE = 0.0 if MUT == "n_gzero" else 1.0
RESULTS = []


def sci(x):
    return f"{x:.2e}"


def check(cid, text, ok, detail=""):
    if ONLY and cid not in ONLY:
        return
    if re.search(r"(?<![a-z])(nan|-?inf)(?![a-z])", str(detail).lower()):
        ok = False
    RESULTS.append((cid, ok))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# derive: sympy
# ----------------------------------------------------------------------------------------------------------------------
def run_derive():
    import sympy as sp
    V, U, e, u, c1, c2, eta0, rS, rpi, r2, f1, p1, p2, w0, w1, a0, a1 = sp.symbols("V U epsilon u c1 c2 eta0 r_S rpi r2 f1 p1 p2 w0 w1 a0 a1", real=True)
    P = -V * U                                                       # Pi
    r0 = rS + rpi * P + r2 * P ** 2 / 2                              # background radius, r_Pi(0) = rpi
    F0 = f1 * P
    p0 = p1 * P + p2 * P ** 2 / 2
    d0 = c1 + c2 * V                                                 # dr(V, 0) = c1 + c2 V (#261, item 1)
    dr = d0 + U * (a0 + a1 * V)                                      # the O(U) terms are free
    dF = sp.Function("dF")(V, U)
    dp = sp.Function("dp")(V, U)

    def line(expr, uu):
        return sp.expand(expr.subs(U, e * uu))

    def coeff(expr, k):
        return sp.simplify(sp.series(sp.expand(expr), e, 0, k + 1).removeO().coeff(e, k)) if k > 0 else sp.simplify(sp.series(sp.expand(expr), e, 0, 1).removeO())

    # S1: the matter term e^F r phi_V^2 on the line U = eps u has no O(1), O(eps) part when the background depends on Pi only
    phi_bg = p0 + (V ** 2 * w0 if MUT == "s_flux" else 0)
    phi = phi_bg + e * dp
    term = sp.exp(F0 + e * dF) * (r0 + e * dr) * sp.diff(phi, V) ** 2
    tl = term.subs(U, e * u)
    cs = [sp.simplify(sp.diff(tl, e, k).subs(e, 0)) for k in (0, 1)]
    check("S1", "the matter flux e^F r phi_V^2 on U = eps u has no O(1), O(eps) part (static background), so d_V(e^F r_V) = O(eps^2) there", all(x == 0 for x in cs), f"coefficients {cs}")

    # S4 (control): a background with a V-dependence beyond Pi has an O(1) flux on the line
    phi4 = p0 + V ** 2 * w0 + e * dp
    term4 = sp.exp(F0 + e * dF) * (r0 + e * dr) * sp.diff(phi4, V) ** 2
    c40 = sp.simplify(term4.subs(U, e * u).subs(e, 0))
    check("S4", "control: a background phi = p0(Pi) + w0 V^2 has a nonzero O(1) flux on the line (S1 can fail)", c40 != 0, f"O(1) coefficient {c40}")

    # S2: area of the line, first order
    sg = -1 if MUT == "s_sign" else 1
    claim = lambda cc2, uu: c1 + (cc2 - sg * uu * rpi) * V
    a_line = sp.simplify(sp.diff((r0 + e * dr).subs(U, e * u), e).subs(e, 0))
    d_area = sp.simplify(a_line - claim(c2, u))
    rV_line = sp.diff(r0 + e * dr, V).subs(U, e * u)
    rV1 = sp.simplify(sp.diff(rV_line, e).subs(e, 0))               # O(eps) coefficient of r_V on the line
    u_ah = sp.solve(sp.Eq(rV1, 0), u)
    area_ah = sp.simplify(claim(c2, u_ah[0])) if u_ah else None
    check("S2", "r(V, eps u) = r_S + eps [c1 + (c2 - u r_Pi0) V] (first order); the line r_V = 0 is u = c2 / r_Pi0 and has area c1", d_area == 0 and u_ah == [c2 / rpi] and area_ah == c1,
          f"formula residual {d_area}; u_AH {u_ah}; area on it {area_ah}")

    # S3: gauge xi^V(V) d_V + eta(U) d_U; c2 -> c2 - eta0 r_Pi0; the same physical line has u_old = u_new + eta0
    xiV = sp.Function("xiV")(V)
    et = eta0 + sp.Symbol("eta1") * U + sp.Symbol("eta2") * U ** 2
    rb = r0 + (V ** 2 * (w0 + w1 * U) if MUT == "s_bgV" else 0)
    dr_new = dr + xiV * sp.diff(rb, V) + et * sp.diff(rb, U)
    a_new = sp.simplify(sp.diff((rb + e * dr_new).subs(U, e * u), e).subs(e, 0))   # area coefficient of the line u (new coordinates)
    old_shift = eta0 if MUT != "s_gauge" else -eta0
    d3 = sp.simplify(a_new - claim(c2, u + old_shift))
    a_new0 = sp.expand(sp.simplify(a_new.subs(u, 0)))
    d_c2 = sp.simplify(a_new0 - (c1 + (c2 - eta0 * rpi) * V))
    check("S3", "gauge xi^V(V) d_V + eta(U) d_U (arbitrary): c1 unchanged, c2 -> c2 - eta(0) r_Pi0, the physical line u_old = u_new + eta(0): the area is the same", d3 == 0 and d_c2 == 0,
          f"area residual {d3}; c2 shift residual {d_c2}")


# ----------------------------------------------------------------------------------------------------------------------
# references and the extraction
# ----------------------------------------------------------------------------------------------------------------------
_REF = {}


def refs():
    if not _REF:
        m = scm.member(TAG)
        c1u = scm.exact_ref(m)[0] if MUT != "n_c1ref" else m.rS / 2.0
        c2g = scm.gauge_c2_mp(m.c, 1.0)                       # = -R'(rho_h) G(0) per unit eta(0), mpmath
        _REF.update(m=m, c1_mode=AMP * c1u, rpi_mp=-c2g, eta0=ETA0, kappa=m.kappa, rS=m.rS)
    return _REF


def chart_rpi(ch):
    """r_Pi0 = -r_U/V on U = 0 and r_S from the chart (V = 1)."""
    t = hs.jetsK(1.0, 0.0, ch.par, ch.tab, 0.0)
    return -t[4], t[2]


def gauge_rays(ch, h, scale):
    Nv = int(round((V1R - V0R) / h))
    Nu = int(round((U1R - U0R) / h))
    UL = np.zeros((3, Nu + 1))
    UR = np.zeros((3, Nv + 1))
    for i in range(Nu + 1):
        U = U0R + i * h
        UL[:, i] = scale * hs.gaugeK(ch.par, ch.tab, V0R, U, *fs.XI(V0R), *fs.ETA(U))
    for j in range(Nv + 1):
        V = V0R + j * h
        UR[:, j] = scale * hs.gaugeK(ch.par, ch.tab, V, U0R, *fs.XI(V), *fs.ETA(U0R))
    return UL, UR


def exact_fields(name, ch, V, U, md):
    """exact (dr, dF, dphi) of the planted cases at (V, U) (None for a class)."""
    base = name.split("+")[0]
    out = np.zeros(3)
    if base == "mode":
        f = md.fields(-V * U, ch.par, ch.tab)
        out += AMP * np.array([f[0], f[3], f[2]])
    elif base != "gam" and base not in CLASSES:
        return None
    if base == "gam" or name.endswith("+gam"):
        out += GSCALE * hs.gaugeK(ch.par, ch.tab, V, U, *fs.XI(V), *fs.ETA(U))
    return out


def run_case(name, h):
    m = scm.member(TAG)
    ch = scm.solver_chart(m)
    base = name.split("+")[0]
    withg = name.endswith("+gam") or base == "gam"
    Nv = int(round((V1R - V0R) / h))
    Nu = int(round((U1R - U0R) / h))
    if base == "mode":
        UL, UR = scm.mode_arrays(m, h, AMP, ch)
    elif base == "gam":
        UL, UR = np.zeros((3, Nu + 1)), np.zeros((3, Nv + 1))
    else:
        su = hs.KSetup(m.c, h, *RECT, hs.CLASSES[base], kc=ch)
        UL, UR = su.UL.copy(), su.UR.copy()
    if withg:
        gl, gr = gauge_rays(ch, h, GSCALE)
        UL = UL + gl
        UR = UR + gr
    t0 = time.time()
    Uarr = hs.march_K(UL, UR, V0R, U0R, ch.par, ch.tab, h, h)
    wall = time.time() - t0
    ih = int(round(-U0R / h))
    rpi, rS = chart_rpi(ch)
    out = dict(name=name, h=h, wall=wall, rpi=rpi, rS_chart=rS)
    jk = [int(round((V - V0R) / h)) for V in VK]
    col = Uarr[0, :, ih]
    out["dr_k"] = np.array([col[j] for j in jk])
    out["drV_k"] = np.array([hs.fd4(Uarr[0], j, ih, 1, 0, h) for j in jk])
    out["drU_k"] = np.array([hs.fd4(Uarr[0], j, ih, 0, 1, h) for j in jk])      # for the mutation n_fd (the wrong axis)
    V = V0R + h * np.arange(Uarr.shape[1])
    c1f, c2f, res = hs.horizon_fit(col, V)
    out.update(c1fit=c1f, c2fit=c2f, res=res)
    sel = V >= 1.0 - 1e-9
    co = np.polyfit(V[sel], col[sel], 1)
    out["icpt"], out["slope13"] = co[1], co[0]
    sl = scm.slice_of(m)
    out["c1th"] = {}
    for s in SLIST:
        dr, drs, dphi, dF = scm.slice_vals(Uarr, h, s)
        out["c1th"][s] = -scm.theta_gen(sl, s, dr, drs, dphi, dF) / m.rS
    nw = int(round(WIN / h))
    iw = np.arange(ih - nw, ih + nw + 1)
    out["Uw"] = U0R + h * iw
    out["win"] = {}
    for Vs in VSHOOT:
        j = int(round((Vs - V0R) / h))
        out["win"][Vs] = (Uarr[0, j, iw].copy(), np.array([hs.fd4(Uarr[0], j, i, 1, 0, h) for i in iw]))
    if base in ("mode", "gam"):
        md = scm.mode_of(m) if base == "mode" else None
        st = max(1, int(round(0.05 / h)))
        err = scale = 0.0
        for j in range(0, Nv + 1, st):
            for i in range(0, Nu + 1, st):
                Vv, Uu = V0R + j * h, U0R + i * h
                Pi = -Vv * Uu
                if Pi < -0.24 or Pi > 1e9:
                    continue
                ex = exact_fields(name, ch, Vv, Uu, md)
                err = max(err, float(np.max(np.abs(Uarr[:, j, i] - ex))))
                scale = max(scale, float(np.max(np.abs(ex))))
        out["err"], out["scale"] = err, scale
    del Uarr
    return out


def cpath(name, h):
    return os.path.join(CACHE, f"{name.replace('+', '_')}_h{h:g}.pkl")


def march_cmd(names):
    os.makedirs(CACHE, exist_ok=True)
    for name in names:
        for h in HL:
            t0 = time.time()
            rd = run_case(name, h)
            with open(cpath(name, h), "wb") as f:
                pickle.dump(rd, f)
            print(f"march {name} h={h:g}: {time.time() - t0:.1f} s (solver {rd['wall']:.1f} s); c1fit {rd['c1fit']:.9e} c2fit {rd['c2fit']:.9e} res {rd['res']:.1e}", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# readings from the stored marches
# ----------------------------------------------------------------------------------------------------------------------
_RD = {}


def rd(name, h):
    if name == "gam" and MUT == "n_gzero":
        name = "gam"
    key = (name, h)
    if key not in _RD:
        with open(cpath(name, h), "rb") as f:
            _RD[key] = pickle.load(f)
    return _RD[key]


def rich(a, b):
    return (4.0 * b - a) / 3.0


def reading(name):
    """Richardson value of the stored arrays of the two finest steps, as a dict of derived quantities per V_k."""
    n = name
    if MUT == "n_gzero" and name.endswith("+gam"):
        n = name[:-4]                                                  # the pair is trivial: X + 0 is X
    if MUT == "n_gzero" and name == "gam":
        h1, h2 = HL[-2], HL[-1]
        z = rd("gam", h1)
        o = dict(dr_k=np.zeros(len(VK)), drV_k=np.zeros(len(VK)), drU_k=np.zeros(len(VK)), c1fit=0.0, c2fit=0.0, icpt=0.0, c1th={s: 0.0 for s in SLIST}, rpi=z["rpi"])
    else:
        h1, h2 = HL[-2], HL[-1]
        a, b = rd(n, h1), rd(n, h2)
        o = dict(dr_k=rich(a["dr_k"], b["dr_k"]), drV_k=rich(a["drV_k"], b["drV_k"]), drU_k=rich(a["drU_k"], b["drU_k"]),
                 c1fit=rich(a["c1fit"], b["c1fit"]), c2fit=rich(a["c2fit"], b["c2fit"]), icpt=rich(a["icpt"], b["icpt"]),
                 c1th={s: rich(a["c1th"][s], b["c1th"][s]) for s in SLIST}, rpi=b["rpi"])
    drV = o["drU_k"] if MUT == "n_fd" else o["drV_k"]
    Vk = np.array(VK)
    rpi = o["rpi"]
    u = drV / rpi * (-1.0 if MUT == "n_usign" else 1.0)
    rpi_area = rpi * (1.01 if MUT == "n_rpi" else 1.0)
    if MUT == "n_nodisp":
        u = np.zeros_like(u)
    area = o["dr_k"] - u * Vk * rpi_area
    if MUT == "n_scale":
        area = area * 1.0001
    o.update(u=u, area=area, c2loc=drV)
    return o


def sc_of(c1):
    return max(abs(c1), 1e-5)


# ----------------------------------------------------------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------------------------------------------------------
def ratios(vals):
    return [abs(vals[k]) / max(abs(vals[k + 1]), 1e-300) for k in range(len(vals) - 1)]


def check_G0():
    rf = refs()
    g, z = reading("gam"), reading("mode")
    dchg = abs(g["dr_k"][-1])                                  # displacement-free reading of the gauge at V = 2.9
    check("G0", "guard: the pure gauge changes the displacement-free reading dr(V, 0) at V = 2.9 by >= 1e-3", dchg >= 1e-3, f"|dr_Gamma(2.9, 0)| = {dchg:.4e} (expected eta(0) r_Pi0 2.9 = {rf['eta0'] * rf['rpi_mp'] * 2.9:.4e})")


def exact_hor(name, ch):
    """exact dr(V_k, 0), d_V dr(V_k, 0) of a planted case from the exact functions at the nodes, d_V by the 4th-order difference of step 6.25e-4."""
    md = scm.mode_of(scm.member(TAG)) if name.split("+")[0] == "mode" else None
    h = 0.000625
    col = lambda V: exact_fields(name, ch, V, 0.0, md)[0]
    dr = np.array([col(V) for V in VK])
    drV = np.array([(-col(V + 2 * h) + 8 * col(V + h) - 8 * col(V - h) + col(V - 2 * h)) / (12 * h) for V in VK])
    if MUT == "n_fd":
        drV = np.array([(-exact_fields(name, ch, V, 2 * h, md)[0] + 8 * exact_fields(name, ch, V, h, md)[0] - 8 * exact_fields(name, ch, V, -h, md)[0] + exact_fields(name, ch, V, -2 * h, md)[0]) / (12 * h) for V in VK])
    return dr, drV


def area_from(dr, drV, rpi):
    Vk = np.array(VK)
    u = drV / rpi * (-1.0 if MUT == "n_usign" else 1.0)
    if MUT == "n_nodisp":
        u = np.zeros_like(u)
    rpi_area = rpi * (1.01 if MUT == "n_rpi" else 1.0)
    a = dr - u * Vk * rpi_area
    return (a * 1.0001 if MUT == "n_scale" else a), u


def check_T0():
    rf = refs()
    m = rf["m"]
    ch = scm.solver_chart(m)
    rpi, rS = chart_rpi(ch)
    e_rpi = abs(rpi - rf["rpi_mp"]) / rf["rpi_mp"]
    e_rS = abs(rS - rf["rS"]) / rf["rS"]
    det, ok = [f"r_Pi0 chart {rpi:.12f} mpmath {rf['rpi_mp']:.12f} ({e_rpi:.1e}); r_S ({e_rS:.1e})"], e_rpi <= 1e-9 and e_rS <= 1e-9
    c1m = rf["c1_mode"]
    eta0 = rf["eta0"]
    res = {}
    for nm in ("mode", "gam", "mode+gam"):
        dr, drV = exact_hor(nm, ch)
        a, u = area_from(dr, drV, rpi)
        res[nm] = (dr, drV, a, u)
    a_m, a_g, a_mg = res["mode"][2], res["gam"][2], res["mode+gam"][2]
    e_m = float(np.max(np.abs(a_m - c1m))) / c1m
    e_g = float(np.max(np.abs(a_g)))
    e_mg = float(np.max(np.abs(a_mg - c1m))) / c1m
    u_m, u_g, u_mg = res["mode"][3], res["gam"][3], res["mode+gam"][3]
    e_um = float(np.max(np.abs(u_m)))
    e_ug = float(np.max(np.abs(u_g + eta0)))
    e_umg = float(np.max(np.abs(u_mg + eta0)))
    c2sh = res["mode+gam"][1] - res["mode"][1]
    e_c2 = float(np.max(np.abs(c2sh + eta0 * rf["rpi_mp"]))) / (eta0 * rf["rpi_mp"])
    det.append(f"a(mode) {e_m:.1e} rel, a(Gamma) {e_g:.1e}, a(mode+Gamma) {e_mg:.1e} rel; u {e_um:.1e}, {e_ug:.1e}, {e_umg:.1e}; c2 shift {e_c2:.1e} rel")
    ok = ok and e_m <= 1e-9 and e_g <= 1e-9 and e_mg <= 1e-9 and e_um <= 1e-9 and e_ug <= 1e-9 and e_umg <= 1e-9 and e_c2 <= 1e-8
    # control C0: the line displaced by Delta = 0.01 off the horizon changes the area by -rpi Delta V
    Dl = 0.01
    dr, drV = res["mode+gam"][0], res["mode+gam"][1]
    a0, u0 = area_from(dr, drV, rpi)
    Vk = np.array(VK)
    aD = dr - (u0 + Dl) * Vk * rpi
    chg = aD - a0
    e_c0 = float(np.max(np.abs(chg + Dl * rpi * Vk)))
    big = abs(chg[-1]) >= 1e-3 * (1.0 if MUT != "n_nodisp" else 1.0)
    det.append(f"control C0: displaced line changes a(2.9) by {chg[-1]:.4e} (= -rpi Delta V to {e_c0:.1e}; must be >= 1e-3)")
    ok = ok and e_c0 <= 1e-9 and big
    check("T0", "planted, exact functions (no solver): r_Pi0 of the chart against mpmath (1e-9); a(V_k) = c1 of the mode for mode and mode + Gamma, 0 for Gamma (1e-9); u = 0, -eta(0), -eta(0) (1e-9); c2 shift = -eta(0) r_Pi0 (1e-8); control C0", ok, "; ".join(det))


def check_T1():
    rf = refs()
    c1m = rf["c1_mode"]
    r = reading("mode")
    errs = [rd("mode", h)["err"] / rd("mode", h)["scale"] for h in HL]
    rt = ratios(errs)
    e_a = float(np.max(np.abs(r["area"] - c1m))) / c1m
    e_c2 = float(np.max(np.abs(r["c2loc"]))) / c1m
    e_u = float(np.max(np.abs(r["u"])))
    e_fit = abs(r["c1fit"] - c1m) / c1m
    ok = abs(rt[-1] - 4.0) <= 0.3 and e_a <= BAR and e_c2 <= BAR and e_u <= BAR * rf["eta0"]
    check("T1", "planted through the solver: the exact mode (amplitude 2e-3): error ratio 4.0 +- 0.3; a(V_k) = c1 (rel 1e-6); c2 (1e-6 c1); u (1e-6 eta(0))", ok,
          f"errors/scale {', '.join(sci(x) for x in errs)}, ratios {', '.join(f'{x:.2f}' for x in rt)}; a - c1 {e_a:.1e}; c2 {e_c2:.1e}; u {e_u:.1e}; c1 of the fit {e_fit:.1e}; c1 = {c1m:.9e}")


def check_T2():
    rf = refs()
    c1m, eta0, rpi = rf["c1_mode"], rf["eta0"], rf["rpi_mp"]
    g = reading("gam")
    mg = reading("mode+gam")
    errg = [rd("gam", h)["err"] / rd("gam", h)["scale"] for h in HL]
    errmg = [rd("mode+gam", h)["err"] / rd("mode+gam", h)["scale"] for h in HL]
    rtg, rtmg = ratios(errg), ratios(errmg)
    e_a = float(np.max(np.abs(g["area"])))
    c2g = g["c2fit"]
    e_c2 = abs(c2g + eta0 * rpi) / (eta0 * rpi)
    e_u = float(np.max(np.abs(g["u"] + eta0)))
    e_amg = float(np.max(np.abs(mg["area"] - c1m)))
    ok = abs(rtg[-1] - 4.0) <= 0.3 and abs(rtmg[-1] - 4.0) <= 0.3 and e_a <= BAR and e_c2 <= BAR and e_u <= BAR * eta0 and e_amg <= BAR
    check("T2", "planted through the solver: Gamma and mode + Gamma (eta(0) = 0.03): error ratios 4.0 +- 0.3; |a(V_k)| <= 1e-6 for Gamma; c2 = -eta(0) r_Pi0 (rel 1e-6); u = -eta(0) (1e-6 eta(0)); mode + Gamma: |a - c1| <= 1e-6", ok,
          f"Gamma errors/scale {', '.join(sci(x) for x in errg)}, ratios {', '.join(f'{x:.2f}' for x in rtg)}; mode+Gamma ratios {', '.join(f'{x:.2f}' for x in rtmg)}; |a(Gamma)| {e_a:.1e}; c2 {c2g:.6e} vs {-eta0 * rpi:.6e} ({e_c2:.1e}); u {e_u:.1e}; |a(mode+Gamma) - c1| {e_amg:.1e}")


def check_T3():
    rf = refs()
    eta0, rpi = rf["eta0"], rf["rpi_mp"]
    det, ok = [], True
    for X in CLASSES:
        a, b = reading(X), reading(X + "+gam")
        c1 = a["c1th"][0.5]
        d_area = float(np.max(np.abs(b["area"] - a["area"])))
        dc2 = b["c2fit"] - a["c2fit"]
        e_c2 = abs(dc2 + eta0 * rpi) / (eta0 * rpi)
        du = b["u"] - a["u"]
        e_u = float(np.max(np.abs(du + eta0)))
        free = np.abs(b["dr_k"] - a["dr_k"])
        need = 1e-3 * eta0 * rpi * np.array(VK)
        ctl_ok = bool(np.all(free[-3:] >= need[-3:])) if MUT != "n_ctl" else bool(np.all(free[-3:] < need[-3:]))
        ok_x = d_area <= BAR and e_c2 <= BAR and e_u <= BAR * eta0 and ctl_ok
        ok = ok and ok_x
        det.append(f"{X}: max|a(X+G) - a(X)| {d_area:.1e} ({d_area / (eta0 * rpi):.1e} of eta r_Pi0, {d_area / sc_of(c1):.1e} of s_c); c2 shift {dc2:.6e} ({e_c2:.1e} rel); u shift {e_u:.1e}; displacement-free reading changes by {free[-1]:.3e} at V = 2.9 (C1 {'fires' if ctl_ok else 'DOES NOT FIRE'})")
    check("T3", "acceptance 1 and 3: X vs X + Gamma (separate marches), X in A0, A1R, A1L, G: max |a(X+G) - a(X)| <= 1e-6 over V_k; c2 shift = -eta(0) r_Pi0 (rel 1e-6); u shift = -eta(0) (1e-6 eta(0)); control C1: the displacement-free reading changes by >= 1e-3 eta r_Pi0 V at V = 1, 2, 2.9", ok, "; ".join(det))


def check_T4():
    det, ok, bad = [], True, []
    cases = ["mode"] + list(CLASSES) + [X + "+gam" for X in CLASSES]
    for nm in cases:
        r = reading(nm)
        th = np.array([r["c1th"][s] for s in SLIST])
        c1 = float(np.mean(th))
        scl = sc_of(c1) if nm != "mode" else refs()["c1_mode"]
        spread = float(np.max(np.abs(th - c1))) / scl
        if MUT == "n_lim":
            e_lim = abs(r["dr_k"][VK.index(1.0)] - c1) / scl
            e_small = e_lim
            e_all = e_lim
        else:
            e_small = float(np.max(np.abs(r["area"][:4] - c1))) / scl
            e_all = float(np.max(np.abs(r["area"] - c1))) / scl
        e_int = abs(r["icpt"] - c1) / scl
        ok_x = spread <= BAR and e_small <= BAR and e_all <= BAR and e_int <= BAR
        ok = ok and ok_x
        if not ok_x:
            bad.append(nm)
        det.append(f"{nm}: c1^Theta {c1:.7e}, spread {spread:.1e}, a(V -> 0) {e_small:.1e}, all V_k {e_all:.1e}, intercept (V in [1,3]) {e_int:.1e}")
    check("T4", "acceptance 2: a(V) -> c1 as V -> 0+ (v -> -inf): |a(V) - c1^Theta| <= 1e-6 s_c at V = 0, 0.05, 0.1, 0.25 and at all V_k; the three c1^Theta agree (1e-6 s_c); the intercept of the fit of dr(V, 0) over V in [1, 3] equals c1^Theta (1e-6 s_c); mode and the four classes, each with and without Gamma", ok, "; ".join(det) + f"; T4 failing cases: {','.join(bad) if bad else 'none'}")


def check_T5():
    rf = refs()
    det, ok = [], True
    Vk = np.array(VK)
    for nm in ["mode", "mode+gam"] + list(CLASSES) + [X + "+gam" for X in CLASSES]:
        r = reading(nm)
        sel = Vk >= 0.05 - 1e-12
        spread = float(np.max(r["u"][sel]) - np.min(r["u"][sel]))
        c1 = r["c1th"][0.5]
        e_d = 0.0
        for Dl in (0.01, -0.01):
            aD = r["dr_k"] - (r["u"] + Dl) * Vk * r["rpi"]
            e_d = max(e_d, float(np.max(np.abs((aD - r["area"]) + Dl * r["rpi"] * Vk))))
        ok_x = spread <= BAR * rf["eta0"] and e_d <= BAR
        ok = ok and ok_x
        det.append(f"{nm}: u(V) spread {spread:.1e}, displaced-line law {e_d:.1e}")
    check("T5", "the line is null and the displacement law holds: u_AH(V) = d_V dr / r_Pi0 constant over V_k in [0.05, 2.9] (1e-6 eta(0)); the area of the line u_AH + Delta is a - Delta r_Pi0 V (Delta = +-0.01, 1e-6)", ok, "; ".join(det))


def shoot(name, h, eps, Vs, sign=1.0):
    """The marginal line of the first-order truncation r_bg + eps dr at V = Vs: the zero of r_V,bg + eps dr_V between nodes, and c1 = (r_bg + eps dr - r_S)/eps there."""
    m = scm.member(TAG)
    ch = scm.solver_chart(m)
    rec = rd(name, h)
    drw, drVw = rec["win"][Vs]
    Uw = rec["Uw"]
    rbV = np.array([hs.jetsK(Vs, Un, ch.par, ch.tab, 0.0)[3] for Un in Uw])
    f = sign * rbV + eps * drVw
    idx = np.where(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
    if len(idx) == 0:
        return float("nan")
    i0 = idx[np.argmin(np.abs(Uw[idx]))]
    sl = slice(max(i0 - 1, 0), i0 + 3)
    x = Uw[sl] - Uw[i0]
    cf = np.polyfit(x, f[sl], 3)
    rts = [t.real for t in np.roots(cf) if abs(t.imag) < 1e-12 and -1e-12 <= t.real <= (Uw[1] - Uw[0]) * 1.0000001]
    if not rts:
        return float("nan")
    xs = min(rts, key=abs)
    Us = Uw[i0] + xs
    cd = np.polyfit(x, drw[sl], 3)
    t = hs.jetsK(Vs, Us, ch.par, ch.tab, 0.0)
    t0 = hs.jetsK(Vs, 0.0, ch.par, ch.tab, 0.0)
    return (t[2] - t0[2] + eps * np.polyval(cd, xs)) / eps


def check_T6():
    det, ok = [], True
    h = HL[-1]
    for nm in list(CLASSES) + [X + "+gam" for X in CLASSES]:
        r = reading(nm)
        c1 = r["c1th"][0.5]
        row = []
        for Vs in VSHOOT:
            c = [shoot(nm, h, ep, Vs, -1.0 if MUT == "n_shoot" else 1.0) for ep in EPSL]
            e = [abs(x - c1) for x in c]
            rt = e[-2] / max(e[-1], 1e-300)
            e1 = [(4.0 * c[k + 1] - c[k]) / 3.0 for k in range(len(c) - 1)]          # the O(eps) term removed
            e2 = [(16.0 * e1[k + 1] - e1[k]) / 15.0 for k in range(len(e1) - 1)]       # the O(eps^2) term removed
            ext = e2[-1]
            scl = abs(c1) + abs(r["c2fit"]) * Vs
            okv = 3.0 <= rt <= 5.0 and abs(ext - c1) <= 1e-3 * scl
            ok = ok and okv
            row.append(f"V={Vs:g}: e(1)={e[0]:.1e}, e(1/256)={e[-1]:.1e}, ratio {rt:.2f}, extrapolated - c1 {abs(ext - c1):.1e} (bar {1e-3 * scl:.1e})")
        det.append(f"{nm}: " + "; ".join(row))
    check("T6", "null-ray shooting at finite amplitude (eps = 1, 1/4, ..., 1/256, finest step) from the node data off the horizon, V = 0.5, 1, 2, 2.9, X and X + Gamma: |c1^shoot - c1| falls by 4 +- 1 per factor 4 in eps at the last step; the reading extrapolated to eps = 0 (two Richardson steps in eps) equals c1 to 1e-3 (|c1| + |c2| V)", ok, "; ".join(det))


def run_checks():
    for fn in (check_G0, check_T0, check_T1, check_T2, check_T3, check_T4, check_T5, check_T6):
        fn()
    nfail = sum(1 for _, ok in RESULTS if not ok)
    print(f"checks: {len(RESULTS) - nfail} of {len(RESULTS)} pass", flush=True)
    return nfail


# ----------------------------------------------------------------------------------------------------------------------
# table and mutation report
# ----------------------------------------------------------------------------------------------------------------------
DECLARED = {
    "s_flux": {"S1"}, "s_sign": {"S2", "S3"}, "s_gauge": {"S3"}, "s_bgV": {"S3"},
    "n_nodisp": {"T0", "T2", "T3", "T4"}, "n_rpi": {"T0", "T2", "T3", "T4"}, "n_usign": {"T0", "T2", "T3", "T4"},
    "n_eta": {"T0", "T2", "T3"}, "n_gzero": {"G0", "T0", "T2", "T3"}, "n_c1ref": {"T0", "T1", "T2"}, "n_lim": {"T4"}, "n_ctl": {"T3"},
    "n_fd": {"T0", "T1", "T2", "T3", "T4", "T5"}, "n_shoot": {"T6"}, "n_scale": {"T1", "T4"},
}


def report_mutations(d):
    ok_all = True
    for name in KNOWN:
        p = os.path.join(d, f"mut_{name}.log")
        if not os.path.exists(p):
            print(f"mutation {name}: NO LOG")
            ok_all = False
            continue
        txt = open(p).read()
        fired = set(re.findall(r"\[FAIL\] (\w+):", txt))
        raw = set(fired)
        if name in KNOWN_N and "T4" in fired:
            base = os.path.join(d, "check.log")
            bt = open(base).read() if os.path.exists(base) else ""
            mb = re.search(r"T4 failing cases: ([^)\n]*)\)", bt)
            mm = re.search(r"T4 failing cases: ([^)\n]*)\)", txt)
            if mb and mm and mb.group(1) == mm.group(1):
                fired.discard("T4")                                     # T4 failed at the baseline with the same cases: it cannot show a new fire
        ex = re.findall(r"exit=(\d+)", txt)
        code = int(ex[-1]) if ex else -1
        same = fired == DECLARED[name]
        ok_all = ok_all and same and code != 0
        print(f"mutation {name}: exit {code}, failed {sorted(raw)}, read as fired {sorted(fired)}, declared {sorted(DECLARED[name])}: {'equal' if same else 'DIFFERENT'}")
    print(f"mutations: {'all fired sets equal the declared ones' if ok_all else 'DIFFERENCES'}")
    return 0 if ok_all else 1


def report_table():
    rf = refs()
    eta0, rpi = rf["eta0"], rf["rpi_mp"]
    print(f"c = {C}: r_S {rf['rS']:.9f}, kappa {rf['kappa']:.9f}, r_Pi0 (mpmath) {rpi:.9f}, eta(0) {eta0}, c1 of the mode (amplitude {AMP:g}) {rf['c1_mode']:.9e}")
    print("| case | c1^Theta | c1 (fit) | c2 (fit) | u_AH = c2 / r_Pi0 | a(V = 0) | a(0.1) | a(2.9) | dr(2.9, 0) (displacement-free) |")
    for nm in ["mode", "gam", "mode+gam"] + [y for X in CLASSES for y in (X, X + "+gam")]:
        r = reading(nm)
        c1 = np.mean([r["c1th"][s] for s in SLIST])
        print(f"| {nm} | {c1:.7e} | {r['c1fit']:.7e} | {r['c2fit']:.7e} | {r['c2fit'] / rpi:.7f} | {r['area'][0]:.7e} | {r['area'][2]:.7e} | {r['area'][-1]:.7e} | {r['dr_k'][-1]:.7e} |")
    print("area growth coefficient g = c2 - u r_Pi0 of the line u = 0 (displacement-free) and of the line u_AH (0):")
    for X in CLASSES:
        a, b = reading(X), reading(X + "+gam")
        print(f"  {X}: g(u = 0) {a['c2fit']:.6e} -> {b['c2fit']:.6e} (shift {b['c2fit'] - a['c2fit']:.6e}, -eta(0) r_Pi0 = {-eta0 * rpi:.6e}); a(2.9): {a['area'][-1]:.9e} -> {b['area'][-1]:.9e}")
    print("largest |a(V_k) - c1^Theta| over V_k, per Richardson pair of steps (absolute, and over the design's s_c = max(|c1|, 1e-5)):")
    for nm in ["mode"] + list(CLASSES) + [X + "+gam" for X in CLASSES]:
        row = []
        for k in range(len(HL) - 1):
            a, b = rd(nm, HL[k]), rd(nm, HL[k + 1])
            dr = rich(a["dr_k"], b["dr_k"])
            dv = rich(a["drV_k"], b["drV_k"])
            c1t = np.mean([rich(a["c1th"][s], b["c1th"][s]) for s in SLIST])
            err = float(np.max(np.abs(dr - np.array(VK) * dv - c1t)))
            row.append((err, err / sc_of(c1t)))
        print(f"  {nm}: " + "; ".join(f"pair ({HL[k]:g}, {HL[k + 1]:g}): {e:.2e} abs, {r:.2e} of s_c" for k, (e, r) in enumerate(row)) + (f"; ratio {row[0][0] / max(row[1][0], 1e-300):.1f}" if len(row) > 1 else ""))
    return 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "derive":
        run_derive()
        nf = sum(1 for _, ok in RESULTS if not ok)
        print(f"derive: {len(RESULTS) - nf} of {len(RESULTS)} pass")
        sys.exit(1 if nf else 0)
    if cmd == "march":
        names = [a for a in sys.argv[2:] if not a.startswith("--")]
        march_cmd(names)
        return
    if cmd == "check":
        sys.exit(1 if run_checks() else 0)
    if cmd == "table":
        sys.exit(report_table())
    if cmd == "mutations":
        sys.exit(report_mutations(sys.argv[2]))
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    main()
