#!/usr/bin/env python3
"""Linear perturbations of the O(1,1) boost-rotating CSS solutions by complex-path shooting (issue #47).

Adapted from choptuik-large-d's css_pert.py (commit a69777e, copy in cld/): kappa = 0, i omega -> nu in the psi_+
equations and -i omega -> -nu in the psi_- equations, background from o11_lateral.rhs.  See o11_css.md section 7.

    python3 o11_pert.py --selftest [--mutate=pert_nu]                       controls PH1, PH2, PF1, PF2; exit non-zero on failure
    python3 o11_pert.py root  D FORM P1 P2 LAM_RE [LAM_IM] [RFRAC]           root of det M from the given start
    python3 o11_pert.py count D FORM P1 P2 RE0 RE1 IM1 [RFRAC]               zeros of det M in the box RE0 < Re lam < RE1, |Im lam| < IM1
FORM is o11 (P1, P2 = nu, P) or he (P1, P2 = omega, f0).
"""
import sys, os, math, json, time
import numpy as np
import sympy as sp
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import o11_lateral as ol

MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]


def build():
    x, lam, nu, n, eps = sp.symbols('x lam nu n eps')
    f, g, q, qg, f2, g2, b0, b1, u0, P0, Pg0, P0x, Pg0x = sp.symbols('f g q qg f2 g2 b0 b1 u0 P0 Pg0 P0x Pg0x')
    A, A1, B, B1, db, du = sp.symbols('A A1 B B1 db du')
    unk = sp.symbols('Pa Pb db1 du1 Pa1 Pb1 A2 B2')
    Pa, Pb, db1, du1, Pa1, Pb1, A2, B2 = unk
    nb = -nu if MUT != "pert_nu" else nu                    # nu in the psi_- sector
    psi, psib = f + eps * A, g + eps * B
    psx, psbx = q + eps * A1, qg + eps * B1
    psxx, psbxx = f2 + eps * A2, g2 + eps * B2
    P, Pbar = P0 + eps * Pa, Pg0 + eps * Pb
    Px, Pbx = P0x + eps * Pa1, Pg0x + eps * Pb1
    u, b, bx = u0 + eps * du, b0 + eps * db, b1 + eps * db1
    lin = lambda e: sp.diff(e, eps).subs(eps, 0)
    eqs = []
    eqs.append(lin(b * P + nu * psi - x * psx) - lam * A)
    eqs.append(lin(b * Pbar + nb * psib - x * psbx) - lam * B)
    eqs.append(lin(bx * P + b * Px + nu * psx - psx - x * psxx) - lam * A1)
    eqs.append(lin(bx * Pbar + b * Pbx + nb * psbx - psbx - x * psbxx) - lam * B1)
    e2 = (nu - 1) * P - x * Px + b * psxx + (n * b / x + bx) * psx
    e2b = (nb - 1) * Pbar - x * Pbx + b * psbxx + (n * b / x + bx) * psbx
    eqs.append(lin(e2) - lam * Pa)
    eqs.append(lin(e2b) - lam * Pb)
    eqs.append(lin((n - 1) * b * u / x) - db1)
    ham = (1 + u) * ((2 * x / n) * (P * Pbar + psx * psbx) - (n - 1) * u / x)
    eqs.append(lin(ham) - du1)
    Mx, rhs = sp.linear_eq_to_matrix(eqs, list(unk))
    mom = (4 * x * (1 + u) / n) * b * (P * psbx + Pbar * psx) / 2
    momres = lam * du + x * du1 - lin(mom)
    args = (x, lam, nu, n, f, g, q, qg, f2, g2, b0, b1, u0, P0, Pg0, P0x, Pg0x, A, A1, B, B1, db, du)
    return (sp.lambdify(args, Mx, 'numpy'), sp.lambdify(args, rhs, 'numpy'),
            sp.lambdify(args + tuple(unk), momres, 'numpy'))


_FM = _FR = _FMOM = None
NP = 6


def funcs():
    global _FM, _FR, _FMOM
    if _FM is None:
        _FM, _FR, _FMOM = build()
    return _FM, _FR


def background_derived(x, Z, n, nu):
    f, g, q, qg, b = Z[:5]
    d = ol.rhs(x, Z[:5], n, nu)
    f2, g2, b1 = d[2], d[3], d[4]
    u0 = b1 * x / ((n - 1) * b)
    P0 = -(nu * f - x * q) / b
    Pg0 = -(-nu * g - x * qg) / b
    P0x = (-(nu * q - q - x * f2) - b1 * P0) / b
    Pg0x = (-(-nu * qg - qg - x * g2) - b1 * Pg0) / b
    return f, g, q, qg, f2, g2, b, b1, u0, P0, Pg0, P0x, Pg0x


def _solve(x, Z, n, nu, lam, o):
    fM, fr = funcs()
    bg = background_derived(x, Z, n, nu)
    st = Z[o:o + NP]
    Mx = np.array(fM(x, lam, nu, n, *bg, *st), dtype=complex)
    r = np.array(fr(x, lam, nu, n, *bg, *st), dtype=complex).ravel()
    return bg, st, np.linalg.solve(Mx, r)


def pert_rhs(x, Z, n, nu, lam, npert):
    out = np.empty_like(Z)
    out[:5] = ol.rhs(x, Z[:5], n, nu)
    for k in range(npert):
        o = 5 + NP * k
        bg, st, s = _solve(x, Z, n, nu, lam, o)
        out[o:o + NP] = [st[1], s[6], st[3], s[7], s[2], s[3]]
    return out


def momentum_residual(x, Z, n, nu, lam, k=0):
    """Linearized momentum constraint (not imposed) for perturbation k."""
    funcs()
    o = 5 + NP * k
    bg, st, s = _solve(x, Z, n, nu, lam, o)
    return _FMOM(x, lam, nu, n, *bg, *st, *s)


def start_vector(n, nu, f0p, f0m, lam, x0, datas):
    Zb = ol.centre_start(n, nu, f0p, f0m, x0)
    fM, fr = funcs()
    bg = background_derived(x0, Zb, n, nu)
    Z = [Zb]
    for (A0, B0) in datas:
        def state(p):
            a2, b2, be, ga = p
            return [A0 + a2 * x0 ** 2, 2 * a2 * x0, B0 + b2 * x0 ** 2, 2 * b2 * x0, be * x0 ** 2, ga * x0 ** 2]

        def resid(p):
            a2, b2, be, ga = p
            stt = state(p)
            Mx = np.array(fM(x0, lam, nu, n, *bg, *stt), dtype=complex)
            r = np.array(fr(x0, lam, nu, n, *bg, *stt), dtype=complex).ravel()
            s = np.linalg.solve(Mx, r)
            return np.array([s[6] - 2 * a2, s[7] - 2 * b2, s[2] - 2 * be * x0, s[3] - 2 * ga * x0])
        r0 = resid(np.zeros(4, complex))
        Mj = np.empty((4, 4), complex)
        for k in range(4):
            e = np.zeros(4, complex); e[k] = 1.0
            Mj[:, k] = resid(e) - r0
        Z.append(np.array(state(np.linalg.solve(Mj, -r0))))
    return np.concatenate(Z)


def detM(n, nu, f0p, f0m, lam, xh, R, x0=1e-3, rtol=1e-11, atol=1e-13, return_M=False):
    ol._NEV[0] = 0
    datas = [(1.0, 0.0), (0.0, 1.0)]
    Z0 = start_vector(n, nu, f0p, f0m, lam, x0, datas)
    F = lambda s, Z: pert_rhs(s, Z, n, nu, lam, 2)
    Za = solve_ivp(F, (x0, xh - R), Z0, method='DOP853', rtol=rtol, atol=atol).y[:, -1]
    ends = []
    for sgn in (+1, -1):
        def arc(phi, Z):
            xx = xh + R * np.exp(sgn * 1j * (np.pi - phi))
            return pert_rhs(xx, Z, n, nu, lam, 2) * (-sgn * 1j * R * np.exp(sgn * 1j * (np.pi - phi)))
        ends.append(solve_ivp(arc, (0.0, np.pi), Za, method='DOP853', rtol=rtol, atol=atol).y[:, -1])
    up, lo = ends
    M = np.empty((2, 2), complex)
    for k in range(2):
        o = 5 + NP * k
        M[0, k] = up[o] - lo[o]
        M[1, k] = up[o + 2] - lo[o + 2]
    d = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    return (d, M) if return_M else d


def find_root(bgargs, lam0, xh, R, tol=1e-11, maxit=30, verbose=False):
    """Secant iteration on det M(lambda); bgargs = (n, nu, f0p, f0m)."""
    l0 = complex(lam0); l1 = l0 * (1 + 1e-4) + 1e-5
    d0 = detM(*bgargs, l0, xh, R); d1 = detM(*bgargs, l1, xh, R)
    for it in range(maxit):
        l2 = l1 - d1 * (l1 - l0) / (d1 - d0)
        if verbose:
            print("   secant %d: lam = %.12f %+.12fi  |det| = %.2e" % (it, l2.real, l2.imag, abs(d1)), flush=True)
        if abs(l2 - l1) < tol * max(1, abs(l2)):
            return l2
        l0, d0 = l1, d1
        l1, d1 = l2, detM(*bgargs, l2, xh, R)
    return l2


def winding_path(F, corners, K=None, h=0.25, tol=0.5, maxdepth=30):
    """(1/2 pi) x the change of arg F around the closed polygon `corners` (as css_pert.winding_path)."""
    total = 0.0
    pts = list(corners) + [corners[0]]
    for a, c in zip(pts[:-1], pts[1:]):
        m = K if K else max(1, int(np.ceil(abs(c - a) / h - 1e-9)))

        def incr(t0, t1, depth=0):
            za, zb, zm = a + (c - a) * t0, a + (c - a) * t1, a + (c - a) * 0.5 * (t0 + t1)
            d = np.angle(F(zb) / F(za))
            d1 = np.angle(F(zm) / F(za)); d2 = np.angle(F(zb) / F(zm))
            if (abs(d1 + d2 - d) > 1e-6 or abs(d) > tol) and depth < maxdepth:
                tm = 0.5 * (t0 + t1)
                return incr(t0, tm, depth + 1) + incr(tm, t1, depth + 1)
            return d1 + d2
        ts = np.linspace(0, 1, m + 1)
        for t0, t1 in zip(ts[:-1], ts[1:]):
            total += incr(t0, t1)
    return total / (2 * np.pi)


def winding(bgargs, xh, R, re0, re1, im1, K=None, h=0.25):
    vals = {}

    def F(z):
        key = (round(z.real, 14), round(z.imag, 14))
        if key not in vals:
            vals[key] = detM(*bgargs, z, xh, R)
        return vals[key]
    corners = [complex(re0, -im1), complex(re1, -im1), complex(re1, im1), complex(re0, im1)]
    return winding_path(F, corners, K, h), len(vals)


def background(form, p1, p2, n):
    """(bgargs, x_h, nu) for the family: he (omega, f0) or o11 (nu, P)."""
    nu, f0p, f0m = ol.params([p1, p2], form)
    st, xh, _, _ = ol.real_axis(n, nu, f0p, f0m)
    if st != "OK":
        raise SystemExit("no horizon: %s" % st)
    xh = ol.horizon_data(n, nu, f0p, f0m, 0.3 * xh, xh, form=form)["xh"]
    return (n, nu, f0p, f0m), xh


# ---------------------------------------------------------------------------------------------------------------
RES = []


def check(name, ok, detail):
    RES.append((name, bool(ok)))
    print("%-5s %-4s %s" % (name, "PASS" if ok else "FAIL", detail), flush=True)


def selftest():
    t0 = time.time()
    print("mutation: %s" % MUT)
    n = 2
    om = 1.915444689894; f0 = 1.243987924897
    bg, xh = background("he", om, f0, n)
    R = 0.85 * xh
    # PH1
    targets = [("1", 1.0, 1e-8), ("0", 0.0, 1e-8), ("+i omega", 1j * om, 1e-8), ("-i omega", -1j * om, 1e-8),
               ("2.5832752", 2.5832752, 1e-6), ("0.2586698+3.5022488i", 0.2586698 + 3.5022488j, 1e-6)]
    ok = True; det = []
    for name, lam0, tol in targets:
        try:
            lam = find_root(bg, lam0 * (1 + 3e-3) + 3e-3, xh, R)
        except Exception as e:
            lam = complex("nan"); print("  exception", e)
        e = abs(lam - lam0)
        ok &= bool(e <= tol)
        det.append("%s: %.10f%+.10fi (err %.1e, limit %.0e)" % (name, lam.real, lam.imag, e, tol))
    check("PH1", ok, "HE kappa = 0, D = 4 spectrum from the adapted code: " + "; ".join(det))
    # PH2
    w, nev = winding(bg, xh, R, 0.02, 6.0, 8.0)
    check("PH2", abs(w - 4) < 0.05, "winding of det M in 0.02 < Re < 6, |Im| < 8 on the HE background: %.4f (expect 4), "
          "%d evaluations" % (w, nev))
    # PF1, PF2: flat background f_- = 0
    okf = True; detf = []
    for nuf in (2.0, 1.0):
        bgf, xhf = (n, nuf + 0j, 1.0 + 0j, 0j), 1.0
        for name, lam0 in (("1", 1.0), ("0", 0.0), ("nu", nuf)):
            try:
                lam = find_root(bgf, lam0 * (1 + 3e-3) + 3e-3, xhf, 0.6 * xhf)
            except Exception as e:
                lam = complex("nan")
            err = abs(lam - lam0)
            okf &= bool(err <= 1e-8)
            detf.append("nu=%g %s: err %.1e" % (nuf, name, err))
    check("PF1", okf, "flat background, roots at 1, 0, nu (limit 1e-8): " + "; ".join(detf))
    bgf = (n, 2.0 + 0j, 1.0 + 0j, 0j)
    wf, nevf = winding(bgf, 1.0, 0.6, 0.5, 3.5, 3.0)
    check("PF2", abs(wf - 2) < 0.05, "flat nu = 2 winding in 0.5 < Re < 3.5, |Im| < 3: %.4f (expect 2), %d evaluations"
          % (wf, nevf))
    bad = [k for k, ok_ in RES if not ok_]
    print("selftest %s (%.1f s); failed: %s" % ("FAILED" if bad else "ok", time.time() - t0, ",".join(bad) or "-"))
    return 1 if bad else 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if "--selftest" in args:
        sys.exit(selftest())
    cmd = args[0]
    n = int(args[1]) - 2
    form = args[2]
    p1, p2 = float(args[3]), float(args[4])
    bg, xh = background(form, p1, p2, n)
    if cmd == "root":
        lre = float(args[5]); lim = float(args[6]) if len(args) > 6 else 0.0
        Rf = float(args[7]) if len(args) > 7 else 0.85
        lam = find_root(bg, complex(lre, lim), xh, Rf * xh, verbose=True)
        print("lambda = %.12f %+.12fi" % (lam.real, lam.imag))
    elif cmd == "count":
        re0, re1, im1 = [float(s) for s in args[5:8]]
        Rf = float(args[8]) if len(args) > 8 else 0.85
        w, nev = winding(bg, xh, Rf * xh, re0, re1, im1)
        print("zeros of det M in %.3f < Re lam < %.3f, |Im lam| < %.3f: %.4f (%d evaluations)" % (re0, re1, im1, w, nev))
