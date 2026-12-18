#!/usr/bin/env python3
"""O(1,1) boost-rotating CSS shooter (issue #47): complex-path shooting for the normal + ghost pair, kappa = 0.

Adapted from choptuik-large-d's css_lateral.py / css_bg.py (commit a69777e, copies in cld/).  Fields
phi_+ = s^nu f_+(x), phi_- = s^-nu f_-(x), s = -t, x = r/s; p_+ = (nu f_+ - x q_+)/b, p_- = (-nu f_- - x q_-)/b.
The HE case is nu = i omega with f_- = conj(f_+).  See o11_css.md for the design and o11_equations.py for the
symbolic check of every formula below.

    python3 o11_lateral.py --selftest [--mutate=NAME]      controls; exit non-zero if any fails
    python3 o11_lateral.py eval  D NU P [R]                jump of the O(1,1) shot (R as a fraction of x_h)
    python3 o11_lateral.py newton D NU P [R]               Newton on the O(1,1) jump from (NU, P)
"""
import sys, os, math, json, time
import numpy as np
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
from scipy.integrate import solve_ivp

MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]


class Budget(Exception):
    pass


_NEV = [0, 400000]
XMAX = 40.0


def rhs(x, y, n, nu):
    """d/dx of (f_+, f_-, q_+, q_-, b); x and y may be complex, nu complex (HE: nu = i omega)."""
    _NEV[0] += 1
    if _NEV[0] > _NEV[1]:
        raise Budget("integration budget exceeded")
    f, g, q, qg, b = y.tolist()
    p = (nu * f - x * q) / b
    pg = (-nu * g - x * qg) / b
    cross = (p * qg + pg * q) if MUT != "u_cross_sign" else -(p * qg + pg * q)
    u = 2 * x / (n * (n - 1)) * (x * (p * pg + q * qg) + b * cross)
    if MUT == "u_sign":
        u = -u
    Dl = b * b - x * x
    A = 2 * x - (n - 1) * u * x - b * b / x * (n + (n - 1) * u)
    sg = -1 if MUT == "nu_ghost" else 1
    rf = q * (A - 2 * nu * x) - f * (-nu ** 2 + nu * (1 - (n - 1) * u))
    rg = qg * (A + 2 * sg * nu * x) - g * (-nu ** 2 - sg * nu * (1 - (n - 1) * u))
    return np.array([q, qg, rf / Dl, rg / Dl, (n - 1) * b * u / x], dtype=complex)


def u_of(x, y, n, nu):
    f, g, q, qg, b = [complex(z) for z in y]
    p = (nu * f - x * q) / b
    pg = (-nu * g - x * qg) / b
    return 2 * x / (n * (n - 1)) * (x * (p * pg + q * qg) + b * (p * qg + pg * q))


def centre_start(n, nu, f0p, f0m, x0):
    """Series f = f0 + f2 x^2, b = 1 + b2 x^2 at x0 (o11_equations.py, part B)."""
    f2p = -f0p * nu * (1 - nu) / (2 * (n + 1))
    f2m = f0m * nu * (1 + nu) / (2 * (n + 1))
    u2 = 2 / (n * (n - 1)) * (-nu ** 2 * f0p * f0m + 2 * nu * (f0p * f2m - f0m * f2p))
    b2 = (n - 1) * u2 / 2
    return np.array([f0p + f2p * x0 ** 2, f0m + f2m * x0 ** 2, 2 * f2p * x0, 2 * f2m * x0, 1 + b2 * x0 ** 2 + 0j])


def real_axis(n, nu, f0p, f0m, x0=1e-4, frac=0.02, rtol=1e-10, atol=1e-12):
    """Shoot along the real axis to the horizon b = x.  Returns (status, x_h estimate, last x, last y).
    status: OK, NOHORIZON (no crossing before XMAX), DEGEN_A (1 + u -> 0, a -> 0), DEGEN_B (b -> 0 or < 0),
    BLOWUP (|f| or |q| > 1e8), BUDGET."""
    _NEV[0] = 0
    y0 = centre_start(n, nu, f0p, f0m, x0)
    ev_h = lambda x, y, *a: y[4].real - x * (1 + frac)
    ev_h.terminal = True; ev_h.direction = -1
    ev_a = lambda x, y, *a: 1 + u_of(x, y, n, nu).real - 1e-6
    ev_a.terminal = True; ev_a.direction = -1
    ev_b = lambda x, y, *a: y[4].real - 1e-6
    ev_b.terminal = True; ev_b.direction = -1
    ev_k = lambda x, y, *a: 1e8 - max(abs(y[0]), abs(y[1]), abs(y[2]), abs(y[3]))
    ev_k.terminal = True; ev_k.direction = -1
    try:
        sol = solve_ivp(lambda x, y: rhs(x, y, n, nu), (x0, XMAX), y0, method='DOP853', rtol=rtol, atol=atol,
                        events=[ev_h, ev_a, ev_b, ev_k])
    except Budget:
        return "BUDGET", None, None, None
    except (FloatingPointError, ZeroDivisionError):
        return "BLOWUP", None, None, None
    names = ("OK", "DEGEN_A", "DEGEN_B", "BLOWUP")
    for k in range(4):
        if len(sol.t_events[k]):
            x = sol.t_events[k][0]; y = sol.y_events[k][0]
            if k == 0:
                bp = rhs(x, y, n, nu)[4].real
                return "OK", x + (y[4].real - x) / (1 - bp), x, y
            return names[k], None, x, y
    return "NOHORIZON", None, sol.t[-1], sol.y[:, -1]


def jump(n, nu, f0p, f0m, R, xh=None, form="o11", lower="conj", x0=1e-4, rtol=1e-12, atol=1e-14, full=False):
    """Upper-half-circle shot to x_h + R and the jump across the horizon.
    form o11: f_+- real on the real axis, lower path = componentwise conjugate: J = (f_+ - conj f_+, f_- - conj f_-).
    form he : lower path = conjugate with f_+ <-> f_- : J = (f_+ - conj f_-, f_- - conj f_+) (one complex number twice).
    lower = direct integrates the lower arc too (no reality assumption).  R is absolute here.
    Returns (J complex 2-vector, x_h, status) or with full=True the end states too."""
    _NEV[0] = 0
    if xh is None:
        st, xh, _, _ = real_axis(n, nu, f0p, f0m, x0)
        if st != "OK":
            return None, None, st
    y0 = centre_start(n, nu, f0p, f0m, x0)
    xa = xh - R
    if xa <= x0:
        return None, xh, "R_TOO_BIG"
    try:
        s1 = solve_ivp(lambda s, y: rhs(s, y, n, nu), (x0, xa), y0, method='DOP853', rtol=rtol, atol=atol)
        ya = s1.y[:, -1]

        def arc(sgn):
            def F(phi, y):
                e = np.exp(sgn * 1j * (np.pi - phi))
                return rhs(xh + R * e, y, n, nu) * (-sgn * 1j * R * e)
            return solve_ivp(F, (0.0, np.pi), ya.astype(complex), method='DOP853', rtol=rtol, atol=atol).y[:, -1]
        up = arc(+1)
        lo = arc(-1) if lower == "direct" else None
    except Budget:
        return None, xh, "BUDGET"
    if not np.all(np.isfinite(up)):
        return None, xh, "NONFINITE"
    if lower == "direct":
        J = np.array([up[0] - lo[0], up[1] - lo[1]])
        ex = np.array([up[2] - lo[2], up[3] - lo[3], up[4] - lo[4]])
    elif form == "o11":
        if MUT == "he_conj":
            J = np.array([up[0] - np.conj(up[1]), up[1] - np.conj(up[0])])
        else:
            J = np.array([up[0] - np.conj(up[0]), up[1] - np.conj(up[1])])
        ex = np.array([up[2] - np.conj(up[2]), up[3] - np.conj(up[3]), up[4] - np.conj(up[4])])
    else:
        J = np.array([up[0] - np.conj(up[1]), up[1] - np.conj(up[0])])
        ex = np.array([up[2] - np.conj(up[3]), up[3] - np.conj(up[2]), up[4] - np.conj(up[4])])
    if full:
        return J, xh, "OK", dict(up=up, lo=lo, extra=ex)
    return J, xh, "OK"


def horizon_data(n, nu, f0p, f0m, R, xc, form="o11", K=256, x0=1e-4, rtol=1e-12, atol=1e-14):
    """x_h, u_h and the horizon exponents from Taylor coefficients of b(x) and f(x) around the circle centre xc
    (Cauchy integrals over the full circle; the lower half is the conjugate of the upper half)."""
    y0 = centre_start(n, nu, f0p, f0m, x0)
    xa = xc - R
    s1 = solve_ivp(lambda x, y: rhs(x, y, n, nu), (x0, xa), y0, method='DOP853', rtol=rtol, atol=atol)

    def arc(phi, y):
        e = np.exp(1j * (np.pi - phi))
        return rhs(xc + R * e, y, n, nu) * (-1j * R * e)
    phis = np.linspace(0, np.pi, K // 2 + 1)
    up = solve_ivp(arc, (0.0, np.pi), s1.y[:, -1].astype(complex), method='DOP853', rtol=rtol, atol=atol,
                   t_eval=phis).y
    th_up = np.pi - phis
    th = np.concatenate([th_up[::-1], -th_up[1:-1]])
    i0, i1 = (0, 1) if form == "o11" else (1, 0)
    F = np.concatenate([up[0][::-1], np.conj(up[i0][1:-1])])
    G = np.concatenate([up[1][::-1], np.conj(up[i1][1:-1])])
    Bv = np.concatenate([up[4][::-1], np.conj(up[4][1:-1])])
    order = np.argsort(th); th = th[order]; F = F[order]; G = G[order]; Bv = Bv[order]
    m = len(th)
    coeffs = lambda vals: np.array([np.mean(vals * np.exp(-1j * k * th)) / R ** k for k in range(m // 2)])
    cF, cG, cB = coeffs(F), coeffs(G), coeffs(Bv)
    ev = lambda c, dx, d=0: sum(c[k] * (math.perm(k, d) if d else 1) * dx ** (k - d) for k in range(d, len(c)))
    dx = 0.0
    for _ in range(50):
        step = (ev(cB, dx) - (xc + dx)) / (ev(cB, dx, 1) - 1)
        dx -= step
        if abs(step) < 1e-15:
            break
    uh = (ev(cB, dx, 1) / (n - 1)).real
    ks = 1 - (n - 1) * uh
    return dict(xh=(xc + dx).real, fh=ev(cF, dx), gh=ev(cG, dx), uh=uh, kappa_s=ks,
                mu_p=1 + (n - 2 + 2 * (n - 1) * uh + 2 * nu) / (2 * ks),
                mu_m=1 + (n - 2 + 2 * (n - 1) * uh - 2 * nu) / (2 * ks))


def params(p, form):
    """(nu, f0p, f0m) from the Newton unknowns: o11 (nu, P) with the boost gauge, he (omega, f0)."""
    if form == "he":
        return 1j * p[0], p[1] + 0j, p[1] + 0j
    c = math.sqrt(abs(p[1]))
    return p[0] + 0j, c + 0j, math.copysign(c, p[1]) + 0j


def residual(p, n, R, form="o11", xh=None, target=None, **kw):
    """Real 2-vector of the jump (o11: Im of the two components; he: Re and Im of the one complex jump), minus
    `target` when given (a planted root for the Newton control)."""
    nu, f0p, f0m = params(p, form)
    J, xh_, st = jump(n, nu, f0p, f0m, R, xh=xh, form=form, **kw)
    if J is None:
        return None, xh_, st
    r = np.array([J[0].real, J[0].imag]) if form == "he" else np.array([J[0].imag, J[1].imag])
    return (r if target is None else r - target), xh_, st


def newton(p0, n, R, form="o11", tol=1e-10, maxit=40, box=None, verbose=False, **kw):
    """Newton with a forward-difference Jacobian and backtracking on |res| (o11_css.md section 4).
    R is absolute.  Returns dict(status, p, res, xh, it, path); status is CONVERGED, STALLED, LEFT_BOX, NO_HORIZON,
    DEGENERATE (the shot status of the failing point) or MAXIT."""
    p = np.array(p0, float)
    path = [list(p)]
    r, xh_, st = residual(p, n, R, form, **kw)
    if r is None:
        return dict(status="NO_HORIZON" if st == "NOHORIZON" else "DEGENERATE", shot=st, p=p, res=None, xh=xh_,
                    it=0, path=path)
    for it in range(maxit + 1):
        if verbose:
            print("  it %d  p %s  x_h %.10f  |res| %.2e" % (it, p, xh_, np.max(np.abs(r))), flush=True)
        if np.max(np.abs(r)) <= tol:
            return dict(status="CONVERGED", p=p, res=r, xh=xh_, it=it, path=path)
        if it == maxit:
            break
        Jm = np.empty((2, 2))
        for k in range(2):
            e = 1e-7 * max(1.0, abs(p[k]))
            pp = p.copy(); pp[k] += e
            r2, _, _ = residual(pp, n, R, form, xh=xh_, **kw)
            if r2 is None:
                return dict(status="DEGENERATE", shot="JACOBIAN", p=p, res=r, xh=xh_, it=it, path=path)
            Jm[:, k] = (r2 - r) / e * (-1 if MUT == "jac_sign" else 1)
        try:
            dp = np.linalg.solve(Jm, -r)
        except np.linalg.LinAlgError:
            return dict(status="STALLED", p=p, res=r, xh=xh_, it=it, path=path)
        t = 1.0
        for _ in range(12):
            pt = p + t * dp
            if box is not None and not box(pt):
                t *= 0.5
                if t < 0.2:
                    return dict(status="LEFT_BOX", p=pt, res=r, xh=xh_, it=it, path=path)
                continue
            rt, xht, stt = residual(pt, n, R, form, **kw)
            if rt is not None and np.max(np.abs(rt)) < np.max(np.abs(r)) * (1 - 1e-3 * t):
                break
            t *= 0.5
        else:
            return dict(status="STALLED", p=p, res=r, xh=xh_, it=it, path=path)
        p, r, xh_ = pt, rt, xht
        path.append(list(p))
    return dict(status="MAXIT", p=p, res=r, xh=xh_, it=maxit, path=path)


# ---------------------------------------------------------------------------------------------------------------
# controls (o11_css.md section 6)

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
RES = []


def check(name, ok, detail):
    RES.append((name, bool(ok)))
    print("%-5s %-4s %s" % (name, "PASS" if ok else "FAIL", detail), flush=True)


def hyp_cont(a, b, c, x):
    import mpmath as mp
    mp.mp.dps = 30
    return complex(mp.hyp2f1(a, b, c, mp.mpc(x * x, mp.mpf(10) ** -25)))


def control_E():
    import subprocess
    rc = subprocess.run([PY, os.path.join(HERE, "o11_equations.py")], capture_output=True, text=True).returncode
    check("E", rc == 0, "o11_equations.py exit %d" % rc)


def control_E2():
    import subprocess, tempfile, sympy as sp
    path = os.path.join(tempfile.mkdtemp(), "dump.json")
    rc = subprocess.run([PY, os.path.join(HERE, "o11_equations.py"), "--dump=" + path], capture_output=True).returncode
    if rc != 0:
        check("E2", False, "o11_equations.py --dump exit %d" % rc)
        return
    d = json.load(open(path))
    S = sp.symbols("A b f fm q qm nu n x")
    fh = sp.lambdify(S, sp.sympify(d["ap_h"], locals={s.name: s for s in S}), "numpy")
    fm_ = sp.lambdify(S, sp.sympify(d["ap_m"], locals={s.name: s for s in S}), "numpy")
    worst = 0.0
    for (n, nu, P) in ((2, 1.0, 0.3), (2, 0.5, -1.0), (3, 1.3, 0.2)):
        c = math.sqrt(abs(P)); f0m = math.copysign(c, P)
        _NEV[0] = 0
        y0 = centre_start(n, nu, c, f0m, 1e-4)
        sol = solve_ivp(lambda x, y: rhs(x, y, n, nu), (1e-4, 0.8), y0, method='DOP853', rtol=1e-13, atol=1e-15,
                        dense_output=True)
        aof = lambda x: math.sqrt(1 + u_of(x, sol.sol(x), n, nu).real)
        for x in (0.1, 0.25, 0.4, 0.55, 0.7):
            y = sol.sol(x).real
            h = 1e-4
            num = (aof(x + h) - aof(x - h)) / (2 * h)
            args = (aof(x), y[4], y[0], y[1], y[2], y[3], nu, n, x)
            for ap in (fh(*args), fm_(*args)):
                worst = max(worst, abs(num - ap) / max(abs(ap), 1e-3))
    check("E2", worst <= 1e-6, "a' from the Hamiltonian and momentum constraints vs the integrated a, worst relative "
          "difference %.2e (limit 1e-6)" % worst)


def control_P1():
    worst = 0.0
    for n in (2, 3):
        for nu in (0.5, 1.5, 2.5, 3.3, 5.7):
            for sg, a in ((1, (-nu / 2, (1 - nu) / 2)), (-1, (nu / 2, (1 + nu) / 2))):
                f0p, f0m = (1.0, 0.0) if sg == 1 else (0.0, 1.0)
                J, xh, st, d = jump(n, nu + 0j, f0p + 0j, f0m + 0j, 0.3, xh=1.0, full=True)
                got = d["up"][0 if sg == 1 else 1]
                ex = hyp_cont(a[0], a[1], (n + 1) / 2, 1.3)
                worst = max(worst, abs(got - ex))
    check("P1", worst <= 1e-9, "flat-space f_+ and f_- on the upper arc vs hyp2f1, D = 4, 5, five nu, worst abs "
          "difference %.2e (limit 1e-9)" % worst)


def control_P2():
    worst = 0.0
    wx = 0.0
    for n in (2, 3):
        for nu, fex in ((1.0, lambda x: 1.0), (2.0, lambda x: 1 + x * x / (n + 1))):
            _NEV[0] = 0
            y0 = centre_start(n, nu, 1.0, 0.0, 1e-4)
            sol = solve_ivp(lambda x, y: rhs(x, y, n, nu), (1e-4, 0.9), y0, method='DOP853', rtol=1e-12,
                            atol=1e-14, dense_output=True)
            for x in (0.5, 0.9):
                worst = max(worst, abs(sol.sol(x)[0] - fex(x)))
            st, xh, _, _ = real_axis(n, nu, 1.0 + 0j, 0j)
            wx = max(wx, abs(xh - 1.0))
    check("P2", worst <= 1e-10 and wx <= 1e-9, "flat polynomials: worst value difference %.2e (limit 1e-10), "
          "worst |x_h - 1| %.2e (limit 1e-9)" % (worst, wx))


def control_P3_P4_P5():
    n = 2
    w3 = w4 = w5 = w5b = 0.0
    for nu, P in ((1.0, -0.3), (0.5, 0.1)):
        c = math.sqrt(abs(P)); f0p = c; f0m = math.copysign(c, P)
        st, xh, _, _ = real_axis(n, nu + 0j, f0p + 0j, f0m + 0j)
        R = 0.3 * xh
        J0, xh0, _ = jump(n, nu + 0j, f0p + 0j, f0m + 0j, R, xh=xh)
        k = 2.5
        J1, xh1, _ = jump(n, nu + 0j, k * f0p + 0j, f0m / k + 0j, R, xh=xh)
        w3 = max(w3, abs(J1[0] - k * J0[0]) / abs(k * J0[0]), abs(J1[1] - J0[1] / k) / abs(J0[1] / k))
        J2, xh2, _ = jump(n, -nu + 0j, f0m + 0j, f0p + 0j, R, xh=xh)
        w4 = max(w4, abs(J2[0] - J0[1]) / abs(J0[1]), abs(J2[1] - J0[0]) / abs(J0[0]))
        Jd, _, _, d = jump(n, nu + 0j, f0p + 0j, f0m + 0j, R, xh=xh, lower="direct", full=True)
        w5 = max(w5, np.max(np.abs(d["lo"] - np.conj(d["up"]))))
        w5b = max(w5b, np.max(np.abs(Jd - J0)))
    check("P3", w3 <= 1e-9, "boost k = 2.5: J_+ -> k J_+, J_- -> J_-/k, worst relative difference %.2e (limit 1e-9)" % w3)
    check("P4", w4 <= 1e-9, "reflection (nu, f_+, f_-) -> (-nu, f_-, f_+) swaps J_+ and J_-, worst relative "
          "difference %.2e (limit 1e-9)" % w4)
    check("P5b", w5b <= 1e-9, "jump with the o11 conjugation vs jump with the lower arc integrated directly, worst abs "
          "difference %.2e (limit 1e-9)" % w5b)
    check("P5", w5 <= 1e-9, "lower arc integrated directly vs conjugate of the upper arc, worst abs difference "
          "%.2e (limit 1e-9)" % w5)


def control_H():
    sys.path.insert(0, os.path.join(HERE, "cld"))
    import css_lateral as cl
    n = 2
    om0 = 1.915444689893; f00 = math.sqrt(4 * math.pi) * 0.6721726675 / om0
    w = 0.0
    for om, f in ((om0 * 1.001, f00), (om0, f00 * 0.998), (om0 * 0.995, f00 * 1.003)):
        J1, _, _ = cl.jump(n, 0.0, om, f, 0.3 * 5.0035)
        J2, _, _ = jump(n, 1j * om, f + 0j, f + 0j, 0.3 * 5.0035, form="he")
        w = max(w, abs(J1 - J2[0]))
    check("H1", w <= 1e-10, "he form vs the unchanged CLD css_lateral.jump at three points, worst abs difference "
          "%.2e (limit 1e-10)" % w)
    R = 0.3 * 5.0035
    out = newton([1.9, 1.24], n, R, form="he", tol=1e-12)
    om, f0 = out["p"]
    hd = horizon_data(n, 1j * om, f0 + 0j, f0 + 0j, R, out["xh"], form="he")
    errs = dict(omega_coll=abs(om - 1.9154446900), omega_shoot=abs(om - 1.915444689893),
                xh=abs(hd["xh"] - 5.0035382599), P0=abs(om * f0 / math.sqrt(4 * math.pi) - 0.6721726675),
                uh=abs(hd["uh"] - 0.3970720442))
    lim = dict(omega_coll=1e-8, omega_shoot=1e-8, xh=1e-7, P0=1e-8, uh=1e-7)
    ok = out["status"] == "CONVERGED" and all(errs[k] <= lim[k] for k in errs)
    check("H2", ok, "HE Newton %s in %d it: omega %.12f f0 %.12f x_h %.10f u_h %.10f; errors %s" % (
        out["status"], out["it"], om, f0, hd["xh"], hd["uh"],
        " ".join("%s %.1e/%.0e" % (k, errs[k], lim[k]) for k in errs)))


def control_N1():
    n = 2
    ps = np.array([1.0, 0.3])
    tgt, xh, _ = residual(ps, n, 0.3 * 1.0, "o11")
    st, xh0, _, _ = real_axis(n, *params(ps, "o11"))
    R = 0.3 * xh0
    tgt, _, _ = residual(ps, n, R, "o11")
    out = newton([1.2, 0.4], n, R, "o11", tol=1e-12, target=tgt)
    e = max(abs(out["p"][0] - ps[0]), abs(out["p"][1] - ps[1]))
    check("N1", out["status"] == "CONVERGED" and e <= 1e-8, "o11 Newton on the jump shifted to a planted root (1.0, 0.3) "
          "from (1.2, 0.4): %s in %d it, error %.2e (limit 1e-8)" % (out["status"], out["it"], e))


def selftest():
    t0 = time.time()
    print("mutation: %s" % MUT)
    for fn in (control_E, control_E2, control_P1, control_P2, control_P3_P4_P5, control_H, control_N1):
        try:
            fn()
        except Exception as e:
            lab = {"control_P3_P4_P5": "P3-P5", "control_H": "H1-H2"}.get(fn.__name__, fn.__name__.replace("control_", ""))
            check(lab, False, "exception %s: %s" % (type(e).__name__, e))
    bad = [k for k, ok in RES if not ok]
    print("selftest %s (%.1f s); failed: %s" % ("FAILED" if bad else "ok", time.time() - t0, ",".join(bad) or "-"))
    return 1 if bad else 0


def mutation_table():
    import subprocess
    allok = True
    for m in ("u_sign", "u_cross_sign", "nu_ghost", "he_conj", "jac_sign"):
        r = subprocess.run([PY, os.path.join(HERE, "o11_lateral.py"), "--selftest", "--mutate=" + m],
                           capture_output=True, text=True)
        fired = [ln.split()[0] for ln in r.stdout.splitlines() if " FAIL " in ln]
        print("%-14s exit %d  controls that fired: %s" % (m, r.returncode, ",".join(fired) or "-"), flush=True)
        allok &= (r.returncode != 0 and bool(fired))
    return 0 if allok else 1


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if "--selftest" in args:
        sys.exit(selftest())
    if "--mutation-table" in args:
        sys.exit(mutation_table())
    cmd = args[0]
    n = int(args[1]) - 2
    if cmd in ("eval", "newton"):
        nu, P = float(args[2]), float(args[3])
        fr = float(args[4]) if len(args) > 4 else 0.3
        st, xh, _, _ = real_axis(n, nu + 0j, *[z + 0j for z in params([nu, P], "o11")[1:]])
        print("real axis:", st, "x_h estimate", xh)
        if st == "OK":
            if cmd == "eval":
                r, xh_, st = residual([nu, P], n, fr * xh, "o11")
                print("res", r, st)
            else:
                out = newton([nu, P], n, fr * xh, "o11", verbose=True)
                print({k: v for k, v in out.items() if k != "path"})
