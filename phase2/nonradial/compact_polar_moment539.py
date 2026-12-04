#!/usr/bin/env python
"""#539: why the first moment of the cached contour misplaces s1 by 1e-4 (#527), and a moment start for the track.

Subcommands (env as scripts/env539.sh of the raw folder: R527 and R539 point at the raw folder, which holds the cached contours):
  planted   synthetic functions through #527's `moment`: analytic, times exp(Re h) for a known h, count-0 box, correction, stride.
            Prediction written first (closed form for linear h, Gauss-Legendre for any real q), then compared.  --mutate= drop_factor,
            change_h, reverse, z_off, corr_off, coarse_nodes, stride_off.
  predict   the bias that exp(Re G) alone puts on the moment of each box (#538's hypothesis), from G rebuilt from the star: no D is read.
  jobs      name|command of the winding runs of this task (compact_polar_moment539_winding.py records D, R_s and lg per node).
  real      the recorded boxes: R0 (G against the recorded start points), R3a (against #527's cache), R5/R5b (planted on the real nodes), R1/R2
            (G alone), R3/R3c (G minus lg), R4.  --mutate= rate_off, g_const, old_off, lg_off, lg_90, z0_off, reverse, stride_off, corr_off.
Everything printed is numerical evidence; a check that fails is reported, not changed.
"""
import argparse
import json
import re
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar_cross527 as X                    # noqa: E402  (the moment code under test, unchanged)

say = lambda *a, **k: print(*a, **k, flush=True)

# ---------------------------------------------------------------------------------------------------- the factor of the cached values
# winding2's Dc caches D * exp(-i Im G), G = (kp + km)(Rs - rm) + (kp + km + s) rm, Rs = Rc + T(s) e^{-i theta} (#520's ray start), T = NSC / rate(s) real.
# exp(-i Im G) = exp(-G) exp(Re G); T(s) is not holomorphic, so exp(Re G) is a real nonholomorphic factor of the cached values.
S2_BOX = dict(x0=4.0e-5, x1=9.0e-4, y0=0.3205, y1=0.3218)       # second contour: an offset rectangle inside locR holding the same zero
LOCR_BOXES = ("locR:", "locR:A", "locR:B", "locR:BA", "locR:BB")
NEW_BOXES = dict(                                                # held-out boxes of addendum 2 (fixed before any count of them)
    N1=dict(x0=1.0e-6, x1=2.0e-3, y0=0.3235, y1=0.32475),
    N2=dict(x0=1.0e-6, x1=2.0e-3, y0=0.31725, y1=0.3185))
A0 = X.A0


class Gfac:
    """G(s) at a star, rebuilt from the star and #520's ray problem (cheap: eigenvalues only, no D)"""

    def __init__(self, alpha, mutate=None):
        from compact_polar_branch520_ray2 import RayBoxProblem2, THETA0, NSC
        self.mutate = mutate
        st = X.CP.make_star(f"a{X.tag(alpha)}", 1e-10)[0]
        self.w = float(st.w)
        self.P = RayBoxProblem2(st, 2, theta=THETA0, nsc=NSC, wrongpair=False, rtol=1e-10, phi_cut=X.CP.PHICUT)
        self.T0 = None

    def T(self, s):
        P = self.P
        lam0 = np.linalg.eigvals(P._Jvac(P.Rc + 0j, s)[2:, 2:])
        dec = np.sort((P.e * lam0).real)
        rate = -dec[0 if self.mutate == "rate_off" else 1]
        T = P.nsc / rate
        if self.mutate == "g_const":
            if self.T0 is None:
                self.T0 = T
            return self.T0
        return T

    def G(self, s, T=None):
        P, w = self.P, self.w
        T = self.T(s) if T is None else T
        kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
        Rs = P.Rc + T * P.e
        return (kp + km) * (Rs - P.rm) + (kp + km + s) * P.rm

    def reG(self, s):
        return float(self.G(s).real)

    def f_int(self, s, R, kp, km):
        """lam1 + lam2 + kp + km at R: lam are the two decaying eigenvalues (most negative Re(e lam)) of the exterior Jacobian"""
        P = self.P
        lam = np.linalg.eigvals(P._Jvac(R + 0j, s)[2:, 2:])
        return lam[np.argsort((P.e * lam).real)[:2]].sum() + kp + km

    def Itil(self, s, Rs, kp, km, n=48, sign=1.0, comp=False):
        """(I, max |f R|) of gl_integral for the integrand f_int along the ray from R_c to R_s"""
        return gl_integral(lambda R: self.f_int(s, R, kp, km), self.P.Rc, Rs, n, sign, comp)


COMP_BREAKS = [0.0] + [2.0 ** -k for k in range(8, -1, -1)]   # dyadic panels towards R_c: f R varies on the scale of R_c there


def gl_integral(f, Rc, Rs, n=48, sign=1.0, comp=False):
    """(I, max |f R|): I = -sign int_{Rc}^{Rs} f(R) dR on the straight path, n-point Gauss-Legendre (comp: on each dyadic panel of COMP_BREAKS in u)"""
    t, w = np.polynomial.legendre.leggauss(n)
    t, w = 0.5 * (t + 1), 0.5 * w
    br = COMP_BREAKS if comp else [0.0, 1.0]
    tot, mx = 0j, 0.0
    for a, b in zip(br[:-1], br[1:]):
        Rp = Rc + (a + t * (b - a)) * (Rs - Rc)
        v = np.array([f(R) for R in Rp])
        tot += (b - a) * complex(w @ v)
        mx = max(mx, float(np.max(np.abs(v * Rp))))
    return -sign * (Rs - Rc) * tot, mx


def box_geom(spec):
    """(name, alpha, x0, x1, y0, y1) of a box named S2 | dev | strip:ALPHA | locR:LETTERS"""
    if spec == "S2" or spec in NEW_BOXES:
        b = S2_BOX if spec == "S2" else NEW_BOXES[spec]
        return f"{spec}_a" + X.tag(A0), A0, b["x0"], b["x1"], b["y0"], b["y1"]
    name, _, al, x0, x1, y0, y1 = X.box_spec(spec)
    return name, al, x0, x1, y0, y1


def bias_of(q, b, n=24):
    """-(1/2 pi i) closed integral of (q - q(centre)) ds along the box, Gauss-Legendre with n points per edge"""
    t, w = np.polynomial.legendre.leggauss(n)
    t, w = 0.5 * (t + 1), 0.5 * w
    cs = [complex(b["x1"], b["y0"]), complex(b["x1"], b["y1"]), complex(b["x0"], b["y1"]), complex(b["x0"], b["y0"]), complex(b["x1"], b["y0"])]
    q0 = q(complex(0.5 * (b["x0"] + b["x1"]), 0.5 * (b["y0"] + b["y1"])))
    tot = 0j
    for a, c in zip(cs[:-1], cs[1:]):
        tot += sum(wi * (q(a + (c - a) * ti) - q0) for ti, wi in zip(t, w)) * (c - a)
    return -tot / (2j * np.pi)


WINW = "timeout 14400 $PY -u $NR/compact_polar_moment539_winding.py"


def job_lines(new=False):
    """name|command of every evaluation of the real part: this task's wrapper, its own cache folder per box, #527's cache of the same box as OLD527_CACHE.
    new: only the held-out boxes N1, N2 (own contours, a planted zero at the S2 recipe's position)"""
    out = []
    specs = list(NEW_BOXES) if new else ["dev"] + [f"locR:{L}" for L in ("", "A", "B", "BA", "BB")] + ["S2"] + [f"strip:{al}" for al in X.STRIP_ALPHAS]
    for spec in specs:
        name, al, x0, x1, y0, y1 = box_geom(spec)
        if spec == "S2" or spec in NEW_BOXES:
            cmd = (f"{WINW} 2 {x0:.9e} {x1:.9e} {y1:.9f} --y0={y0:.9f} --star=a{X.tag(al)} --plant={x0 + 0.25 * (x1 - x0):.9e},{y1 - 0.25 * (y1 - y0):.9f}")
            old = ""
        else:
            if spec == "dev":
                cmd = X.dev_job()[1]
            elif spec == "locR:":
                cmd = X.loc_jobs()[0][1]
            elif spec.startswith("locR:"):
                cmd = X.box_job("locR", spec[5:])[1]
            else:
                cmd = next(c_ for n_, c_, _ in X.strip_jobs() if n_ == name)
            cmd = re.sub(r"--cachedir=\S+", "", cmd.replace(X.WIN5, WINW).replace(X.WIN, WINW)).rstrip()
            cf = X.find_cache(X.box_spec(spec)[1], al, x0, x1, y0, y1)
            old = f"env OLD527_CACHE={cf} " if cf else ""
        out.append((name, f"{old}{cmd} --cachedir=$R539/rec539/{name}"))
    return out


def cmd_jobs(a):
    for n, c in job_lines(a.new):
        print(f"{n}|{c}")
    return 0


# ---------------------------------------------------------------------------------------------------- real boxes
import glob
import pickle

C_AN = 0.4 + 0.2j                    # analytic exponent of the planted function of R5 / R5b
BAR_FAC = (0.5, 2.0)
BAR_R0, BAR_R3A = 1e-9, 1e-8
BAR_X0B = 1e-9
Z0_REAL = complex(1.3568958792009093e-4, 0.3210888257195005)
REAL_MUT = ("rate_off", "g_const", "old_off", "lg_off", "lg_90", "z0_off", "reverse", "stride_off", "corr_off")
PX_MUT = ("x_off", "x_sign", "x_c80", "quad_coarse")                             # mutations of P-X (with --px; corr_off also applies to X5)
SIX = ("locR:", "locR:A", "locR:B", "locR:BA", "locR:BB", "S2")   # the boxes of the zero at 1.01265 that X1 reads


def mom(z, d, q=None, stride=1, reverse=False):
    """X.moment of d * exp(q), computed in log space (exp(q) over- or underflows: Re G is of order 1e3): (winding, moment, max |Im dlog|)"""
    q = np.zeros(len(z)) if q is None else np.asarray(q, complex)
    z, d, q = z[::stride], d[::stride], q[::stride]
    if abs(z[-1] - z[0]) > 1e-12:
        z, d, q = np.append(z, z[0]), np.append(d, d[0]), np.append(q, q[0])
    if reverse:
        z, d, q = z[::-1], d[::-1], q[::-1]
    dl = np.log(d[1:] / d[:-1]) + (q[1:] - q[:-1])
    return float(dl.imag.sum() / (2 * np.pi)), complex((0.5 * (z[1:] + z[:-1]) * dl).sum() / (2j * np.pi)), float(np.abs(dl.imag).max())


def delta_nodes(z, q):
    """-(1/2 pi i) closed integral of q ds by the chord rule on the nodes: what exp(q) adds to the moment, exactly (summation by parts)"""
    if abs(z[-1] - z[0]) > 1e-12:
        z, q = np.append(z, z[0]), np.append(q, q[0])
    return complex(-(0.5 * (q[1:] + q[:-1]) * np.diff(z)).sum() / (2j * np.pi))


def load_rec(name, x0, x1, y0, y1):
    fs = sorted(glob.glob(os.path.join(os.environ["R539"], "rec539", name, "winding2raw539_cache_*.pkl")))
    assert len(fs) == 1, (name, fs)
    z, V = X.contour_values(pickle.load(open(fs[0], "rb")), x0, x1, y0, y1)
    return z, V[:, 0], V[:, 1], V[:, 2].real


def real_box(spec, mut, gf, px=False, quad="gl"):
    name, al, x0, x1, y0, y1 = box_geom(spec)
    z, D, Rs, lg = load_rec(name, x0, x1, y0, y1)
    z0 = Z0_REAL + (5e-5 if mut == "z0_off" else 0)
    inside = x0 < z0.real < x1 and y0 < z0.imag < y1
    ref = z0 if inside else 0j
    g = gf[al]
    P, w = g.P, g.w
    kp, km = np.sqrt(1 + (z - 1j * w) ** 2), np.sqrt(1 + (z + 1j * w) ** 2)
    km = np.where(z.real < 0, -km, km)
    G = (kp + km) * (Rs - P.rm) + (kp + km + z) * P.rm
    Dc = D * np.exp(-1j * G.imag)
    lgm = {"lg_off": 0.0, "lg_90": 0.9}.get(mut, 1.0) * lg
    qB, qN = G.real, G.real - lgm
    rev = mut == "reverse"
    stride = 24 if mut == "stride_off" else 1
    r = dict(name=name, spec=spec, alpha=al, box=[x0, x1, y0, y1], n=len(z), inside=bool(inside))
    # R0: G rebuilt from the star alone against the recorded start points
    Rs_g = np.array([P.Rc + g.T(s) * P.e for s in z])
    r["R0"] = float(np.max(np.abs(Rs_g - Rs) / np.abs(Rs)))
    # R3a: the re-evaluation against #527's cache at the common nodes
    r["R3a"], r["R3a_n"], r["R3a_nold"] = None, 0, 0
    if spec != "S2" and spec not in NEW_BOXES and X.box_spec(spec)[1:2]:       # S2, N1, N2 are this task's own contours: no #527 cache to compare
        cf = X.find_cache(X.box_spec(spec)[1], al, x0, x1, y0, y1)
        if cf:
            old = pickle.load(open(cf, "rb"))
            sc = (1 + 1e-6) if mut == "old_off" else 1.0
            new = {complex(round(a.real, 12), round(a.imag, 12)): v for a, v in zip(z, Dc)}
            com = [k for k in old if k in new]
            r["R3a"] = max(abs(new[k] / (sc * old[k]) - 1) for k in com) if com else None
            r["R3a_n"], r["R3a_nold"] = len(com), len(old)
    # plain, planted floor, planted with the real residual
    wnd, M, mx = mom(z, Dc, None, stride, rev)
    r["wind"], r["maxstep"], r["M"] = wnd, mx, [M.real, M.imag]
    r["obs"] = abs(M - ref)
    r["obs_c"] = [(M - ref).real, (M - ref).imag]
    fa = lambda s: (s - z0) * np.exp(C_AN * s)
    _, Mf, _ = mom(z, fa(z), None, stride, rev)
    r["floor"] = abs(Mf - ref)
    DN = delta_nodes(z, qN)
    DB = delta_nodes(z, qB)
    sgn = -1.0 if mut == "corr_off" else 1.0
    _, Mp, _ = mom(z, fa(z), qN, stride, rev)
    _, Mpc, _ = mom(z, fa(z), qN - sgn * qN, stride, rev)      # the planted factor exp(qN) times the correction exp(-sgn qN)
    r["R5b_plain"] = abs(Mp - (ref + DN))
    r["R5b_corr"] = abs(Mpc - ref)
    # P-B: Delta from G alone (Gauss-Legendre over the box) against the observed bias; the correction exp(-Re G)
    b = dict(x0=x0, x1=x1, y0=y0, y1=y1)
    dBg = bias_of(g.reG, b, 48)
    r["dB_G"] = [dBg.real, dBg.imag]
    r["ratioB"] = abs(dBg) / r["obs"] if r["obs"] > 0 else float("inf")
    _, MB, _ = mom(z, Dc, -qB, stride, rev)
    r["errB"] = abs(MB - ref)
    # P-N: Delta from (G, lg) at the nodes, and the correction exp(lg - Re G)
    r["dN"] = [DN.real, DN.imag]
    obs = M - ref
    r["ratioN"] = abs(DN) / abs(obs) if abs(obs) > 0 else float("inf")
    r["angleN"] = float(np.degrees(np.angle(DN / obs))) if abs(obs) > 0 and abs(DN) > 0 else None
    _, MN, mxN = mom(z, Dc, -qN, stride, rev)
    r["MN"] = [MN.real, MN.imag]
    r["errN"] = abs(MN - ref)
    r["wind_N"] = mxN
    r["barM"] = max(0.1 * r["obs"], 2 * r["floor"])
    r["q_range"] = [float(qN.min() - qN[0]), float(qN.max() - qN[0])]
    r["lg_range"] = [float(lg.min()), float(lg.max())]
    r["reG_range"] = [float(qB.min()), float(qB.max())]
    if px:
        # P-X: q_X = Re G - lg + Itil, Itil = -int_{R_c}^{R_s} (lam1 + lam2 + k+ + k-) dR, lam the decaying eigenvalues of the exterior Jacobian
        sg = -1.0 if mut == "x_sign" else 1.0
        I48, I32, mxf = np.empty(len(z), complex), np.empty(len(z), complex), 0.0
        n1, n2 = (48, 32) if quad == "gl" else (16, 12)
        if mut == "quad_coarse":
            n1, n2 = 4, 3
        r["quad"], r["quad_n"] = quad, [n1, n2]
        for i, s_ in enumerate(z):
            I48[i], m1 = g.Itil(s_, Rs[i], kp[i], km[i], n1, sg, quad == "comp")
            I32[i], _ = g.Itil(s_, Rs[i], kp[i], km[i], n2, sg, quad == "comp")
            mxf = max(mxf, m1)
        r["X0b"] = float(np.max(np.abs(I48 - I32) / np.maximum(np.abs(I48), 1e-300)))
        r["itil_max_fR"] = mxf
        r["itil_re_range"] = [float(I48.real.min()), float(I48.real.max())]
        r["itil_im_range"] = [float(I48.imag.min()), float(I48.imag.max())]
        if mut == "x_off":
            I48 = 0 * I48
        if mut == "x_c80":
            I48 = 0.8 * I48
        qX = qN + I48
        DX = delta_nodes(z, qX)
        r["dX"] = [DX.real, DX.imag]
        r["ratioX"] = abs(DX) / abs(obs) if abs(obs) > 0 else float("inf")
        r["angleX"] = float(np.degrees(np.angle(DX / obs))) if abs(obs) > 0 and abs(DX) > 0 else None
        _, MX, _ = mom(z, Dc, -qX, stride, rev)
        r["MX"] = [MX.real, MX.imag]
        r["errX"] = abs(MX - ref)
        _, MpX, _ = mom(z, fa(z), qX, stride, rev)
        _, McX, _ = mom(z, fa(z), qX - sgn * qX, stride, rev)
        r["X5_plain"], r["X5_corr"] = abs(MpX - (ref + DX)), abs(McX - ref)
        dTil = delta_nodes(z, I48)
        r["dItil"] = [dTil.real, dTil.imag]
        cf = (obs - DN) / delta_nodes(z, np.log(Rs))                # descriptive: the c that P-N's remainder would need (unused by any check)
        r["c_fit"] = [cf.real, cf.imag]
    return r


def cmd_real(a):
    dev, px = a.dev, a.px
    if a.mutate in PX_MUT and not px:
        sys.exit(f"--mutate={a.mutate} needs --px")
    allb = [f"locR:{L}" for L in ("", "A", "B", "BA", "BB")] + ["S2"] + (list(NEW_BOXES) if px else []) + [f"strip:{al}" for al in X.STRIP_ALPHAS]
    specs = a.box or (["dev"] if dev else allb)
    gf = {}
    for sp_ in specs:
        al = box_geom(sp_)[1]
        if al not in gf:
            gf[al] = Gfac(al, a.mutate if a.mutate in ("rate_off", "g_const") else None)
    res = [real_box(sp_, a.mutate, gf, px, a.quad) for sp_ in specs]
    say(f"{'dev' if dev else 'real'} boxes, mutation {a.mutate}")
    for r in res:
        say(f"{r['name']:22s} n {r['n']:4d} count {r['wind']:+.4f} inside {int(r['inside'])} maxstep {r['maxstep']:.2f}  floor {r['floor']:.2e}  R0 {r['R0']:.1e}  "
            f"R3a {('%.1e (%d of %d)' % (r['R3a'], r['R3a_n'], r['R3a_nold'])) if r['R3a'] is not None else '-'}")
        say(f"{'':22s} obs {r['obs']:.4e} ({r['obs_c'][0]:+.3e}{r['obs_c'][1]:+.3e}i)  P-B: |dB_G| {abs(complex(*r['dB_G'])):.3e} ratio {r['ratioB']:.1f}, correction error {r['errB']:.3e}")
        say(f"{'':22s} P-N: dN ({r['dN'][0]:+.3e}{r['dN'][1]:+.3e}i) ratio {r['ratioN']:.3f} angle {r['angleN'] if r['angleN'] is None else round(r['angleN'], 1)} deg, "
            f"correction error {r['errN']:.3e} (bar {r['barM']:.3e}); q_N range {r['q_range'][0]:+.2e}..{r['q_range'][1]:+.2e} (Re G {r['reG_range'][0]:.0f}..{r['reG_range'][1]:.0f}, lg {r['lg_range'][0]:.0f}..{r['lg_range'][1]:.0f})")
    if px:
        for r in res:
            say(f"{r['name']:22s} P-X: dX ({r['dX'][0]:+.3e}{r['dX'][1]:+.3e}i) ratio {r['ratioX']:.3f} angle {r['angleX'] if r['angleX'] is None else round(r['angleX'], 1)} deg, "
                f"correction error {r['errX']:.3e} (bar {r['barM']:.3e}); Itil Re {r['itil_re_range'][0]:.4f}..{r['itil_re_range'][1]:.4f} Im {r['itil_im_range'][0]:.4f}..{r['itil_im_range'][1]:.4f}, "
                f"max |f R| {r['itil_max_fR']:.3f}, {r['quad_n'][1]} vs {r['quad_n'][0]} points ({r['quad']}) {r['X0b']:.1e}; c_fit {r['c_fit'][0]:+.3f}{r['c_fit'][1]:+.3f}i")
    checks = []
    checks.append(("R0 G from the star equals the recorded start points", all(r["R0"] <= BAR_R0 for r in res), f"max {max(r['R0'] for r in res):.2e} (bar {BAR_R0:g})"))
    r3a = [r for r in res if r["R3a"] is not None]
    if r3a:
        checks.append(("R3a the re-evaluation reproduces #527's cached values", all(r["R3a"] <= BAR_R3A for r in r3a), f"max {max(r['R3a'] for r in r3a):.2e} (bar {BAR_R3A:g}), common nodes " + ", ".join(f"{r['R3a_n']}/{r['R3a_nold']}" for r in r3a)))
    checks.append(("R5b planted with the real residual: M = z0 + Delta_N, corrected M = z0", all(r["R5b_plain"] <= r["floor"] * (1 + 1e-6) + 1e-12 and r["R5b_corr"] <= r["floor"] * (1 + 1e-6) + 1e-12 for r in res),
                   "max |M - (ref + dN)| " + f"{max(r['R5b_plain'] for r in res):.2e}, max |corrected - ref| {max(r['R5b_corr'] for r in res):.2e}, vs floor " + ", ".join(f"{r['floor']:.1e}" for r in res)))
    if px:
        checks.append((f"X0b Itil: {res[0]['quad_n'][1]} against {res[0]['quad_n'][0]} Gauss-Legendre points ({a.quad}) on every node", max(r["X0b"] for r in res) <= BAR_X0B, f"max {max(r['X0b'] for r in res):.2e} (bar {BAR_X0B:g})"))
        checks.append(("X5 planted on the real nodes: M = z0 + Delta_X, corrected M = z0", all(r["X5_plain"] <= r["floor"] * (1 + 1e-6) + 1e-12 and r["X5_corr"] <= r["floor"] * (1 + 1e-6) + 1e-12 for r in res),
                       f"max |M - (ref + dX)| {max(r['X5_plain'] for r in res):.2e}, max |corrected - ref| {max(r['X5_corr'] for r in res):.2e}"))
        six = [r for r in res if r["spec"] in SIX]
        if six:
            ok = [r for r in six if r["errX"] <= r["barM"]]
            checks.append(("X1 P-X correction within bar_M on every box of the zero at 1.01265", len(ok) == len(six), f"{len(ok)} of {len(six)}: " + ", ".join(f"{r['name']} {r['errX']:.1e}/{r['barM']:.1e}" for r in six)))
        ho = [r for r in res if r["spec"] in NEW_BOXES]
        if ho:
            hz = [r for r in ho if abs(r["wind"]) < 0.5]
            ok = [r for r in hz if r["errX"] <= r["barM"]]
            checks.append(("X2 P-X correction within bar_M on every held-out box with count 0 (at least one)", bool(hz) and len(ok) == len(hz),
                           f"{len(ok)} of {len(hz)} count-0 boxes: " + ", ".join(f"{r['name']} {r['errX']:.1e}/{r['barM']:.1e} (count {r['wind']:+.3f}, obs {r['obs']:.2e})" for r in ho)))
        st = [r for r in res if r["spec"].startswith("strip:")]
        for r in st:
            say(f"X4 (reported, not acceptance) {r['name']}: errX {r['errX']:.2e} vs bar {r['barM']:.2e}, floor {r['floor']:.2e}, obs {r['obs']:.2e}")
    if not dev and not px:
        okB = [r["name"] for r in res if BAR_FAC[0] <= r["ratioB"] <= BAR_FAC[1]]
        okN = [r["name"] for r in res if BAR_FAC[0] <= r["ratioN"] <= BAR_FAC[1]]
        c3 = [r["name"] for r in res if r["errN"] <= r["barM"]]
        c2 = [r["name"] for r in res if r["errB"] <= r["barM"]]
        checks.append(("R1 P-B: |Delta_B| / obs in [0.5, 2] on 2 or more boxes", len(okB) >= 2, f"{len(okB)} of {len(res)}: ratios " + ", ".join(f"{r['ratioB']:.3g}" for r in res)))
        checks.append(("R2 P-B correction within bar_M", len(c2) == len(res), f"{len(c2)} of {len(res)}"))
        checks.append(("R3 P-N: |Delta_N| / obs in [0.5, 2] on 2 or more boxes", len(okN) >= 2, f"{len(okN)} of {len(res)}: ratios " + ", ".join(f"{r['ratioN']:.3g}" for r in res)))
        checks.append(("R3c P-N correction within bar_M", len(c3) == len(res), f"{len(c3)} of {len(res)}: " + ", ".join(f"{r['errN']:.1e}/{r['barM']:.1e}" for r in res)))
        both = [r["name"] for r in res if r["inside"] and BAR_FAC[0] <= r["ratioN"] <= BAR_FAC[1] and r["errN"] <= r["barM"]]
        sec = [r for r in res if r["spec"] == "S2" or r["spec"].startswith("strip:")]
        checks.append(("R4 second contour: R3c on S2 and on the strips", bool(sec) and all(r["errN"] <= r["barM"] for r in sec),
                       f"{sum(r['errN'] <= r['barM'] for r in sec)} of {len(sec)}: " + ", ".join(f"{r['name']} {r['errN']:.1e}/{r['barM']:.1e}" for r in sec)))
        checks.append(("ACC cause named: R3 and R3c on 2 or more boxes holding the zero", len(both) >= 2, ", ".join(both) or "none"))
    for n, ok, m in checks:
        say(f"{'PASS' if ok else 'FAIL'}  {n}: {m}")
    bad = sum(not ok for _, ok, _ in checks)
    say(f"{len(checks) - bad} of {len(checks)} real checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.json:
        json.dump(dict(mutate=a.mutate, boxes=res, checks=[dict(name=n, ok=bool(o), msg=m) for n, o, m in checks]), open(a.json, "w"), indent=1)
    return 1 if bad else 0


A_SYN = (-0.98 + 0j, -1.0 + 0.2j)     # synthetic a_j of X0: lam_j = -k_j + a_j / R


def cmd_planted_x(a):
    """X0: the Itil routine (gl_integral, the one the real boxes use) on synthetic lam_j = -k_j + a_j / R against (1.98 - 0.2i) ln(R_s / R_c)"""
    Rc, sg = 60.0, (-1.0 if a.mutate == "x_sign" else 1.0)
    asum = A_SYN[0] + A_SYN[1]
    rows, worst = [], 0.0
    for Rs in (Rc + 580.0 * np.exp(-0.6j), Rc + 400.0 * np.exp(-0.6j), Rc + 760.0 * np.exp(-0.6j), Rc + 300.0 * np.exp(-0.9j), Rc + 50.0 * np.exp(0.3j)):
        I, _ = gl_integral(lambda R: asum / R, Rc, Rs, 16 if a.quad == "comp" else 48, sg, a.quad == "comp")
        ex = -asum * np.log(Rs / Rc)
        rows.append((Rs, I, ex, abs(I - ex) / abs(ex)))
        worst = max(worst, rows[-1][3])
        say(f"R_s {Rs.real:9.3f}{Rs.imag:+9.3f}i  Itil {I.real:+.12f}{I.imag:+.12f}i  exact {ex.real:+.12f}{ex.imag:+.12f}i  relative difference {rows[-1][3]:.2e}")
    ok = worst <= 1e-10
    say(f"{'PASS' if ok else 'FAIL'}  X0 Itil routine on synthetic lam_j = -k_j + a_j/R equals (1.98 - 0.2i) ln(R_s/R_c): worst relative difference {worst:.2e} (bar 1e-10)")
    if a.json:
        json.dump(dict(mutate=a.mutate, worst=worst, ok=bool(ok), rows=[dict(Rs=[x[0].real, x[0].imag], I=[x[1].real, x[1].imag], exact=[x[2].real, x[2].imag], rel=x[3]) for x in rows]), open(a.json, "w"), indent=1)
    return 0 if ok else 1


def cmd_asym(a):
    """descriptive, not a check: the decaying eigenvalues of the exterior Jacobian at s = the polished root, lam_j = -k_j + a_j / r + ...; a_j = r (lam_j + k_j) and c = -(a_1 + a_2)"""
    g = Gfac(A0)
    P, w, s = g.P, g.w, Z0_REAL
    kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
    say(f"alpha_0 {A0}, s = {s.real:.6e}{s.imag:+.6f}i, k+ = {kp.real:.6f}{kp.imag:+.3e}i, k- = {km.real:.6f}{km.imag:+.6f}i")
    out = []
    for r in (60.0, 240.0, 960.0, 3840.0, 15360.0, 61440.0):
        lam = np.linalg.eigvals(P._Jvac(r + 0j, s)[2:, 2:])
        l1 = lam[np.argmin(abs(lam + kp))]
        l2 = lam[np.argmin(abs(lam + km))]
        a1, a2 = r * (l1 + kp), r * (l2 + km)
        out.append((r, a1, a2))
        say(f"r {r:9.0f}  a1 = r (lam1 + k+) = {a1.real:+.5f}{a1.imag:+.5f}i   a2 = r (lam2 + k-) = {a2.real:+.5f}{a2.imag:+.5f}i   c = -(a1 + a2) = {-(a1 + a2).real:+.5f}{-(a1 + a2).imag:+.5f}i")
    r, a1, a2 = out[-1]
    say(f"at the largest r: a1 {a1.real:+.5f}{a1.imag:+.5f}i, a2 {a2.real:+.5f}{a2.imag:+.5f}i, c_asym = {-(a1 + a2).real:+.5f}{-(a1 + a2).imag:+.5f}i")
    T = g.T(s)
    Rs = P.Rc + T * P.e
    I, mx = g.Itil(s, Rs, kp, km, 48)
    say(f"exact Itil at s = z0: R_s = {Rs.real:.3f}{Rs.imag:+.3f}i, Itil = {I.real:+.6f}{I.imag:+.6f}i, Itil / ln(R_s/R_c) = {(I / np.log(Rs / P.Rc)).real:+.5f}{(I / np.log(Rs / P.Rc)).imag:+.5f}i, max |f R| {mx:.4f}")
    if a.json:
        json.dump(dict(rows=[dict(r=r_, a1=[x.real, x.imag], a2=[y.real, y.imag]) for r_, x, y in out], c_asym=[-(a1 + a2).real, -(a1 + a2).imag]), open(a.json, "w"), indent=1)
    return 0


def cmd_predict(a):
    """the bias Delta = -(1/2 pi i) closed integral of Re G ds that exp(Re G) puts on the first moment, per box, from G alone (no cached D value is read)"""
    boxes = a.box or list(LOCR_BOXES) + ["S2"]
    gf, res = {}, {}
    for spec in boxes:
        name, al, x0, x1, y0, y1 = box_geom(spec)
        if al not in gf:
            gf[al] = Gfac(al, a.mutate)
        g = gf[al]
        b = dict(x0=x0, x1=x1, y0=y0, y1=y1)
        d24, d48 = bias_of(g.reG, b, 24), bias_of(g.reG, b, 48)
        res[spec] = dict(name=name, alpha=al, box=[x0, x1, y0, y1], delta24=[d24.real, d24.imag], delta48=[d48.real, d48.imag], area=(x1 - x0) * (y1 - y0))
        say(f"{spec:12s} {name:24s} Delta(H538) = {d48.real:+.5e} {d48.imag:+.5e}i  |Delta| {abs(d48):.4e}  (24 vs 48 points: {abs(d24 - d48) / abs(d48):.1e})")
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)
    bad = [k for k, v in res.items() if abs(complex(*v["delta24"]) - complex(*v["delta48"])) > 1e-3 * abs(complex(*v["delta48"]))]
    say("predictor converged (24 vs 48 points within 1e-3) on every box" if not bad else f"NOT converged: {bad}")
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------- planted
BOX = dict(x0=1.0e-6, x1=2.0e-3, y0=0.321, y1=0.32225)        # the size of locR-BA (a geometry, not a reading)
Z0 = complex(1.3569e-4, 0.32109)                              # planted zero, placed like the polished root in that box
ZC = complex(0.5 * (BOX["x0"] + BOX["x1"]), 0.5 * (BOX["y0"] + BOX["y1"]))
Z_OUT = complex(1.0e-3, 0.32225 + 1.0e-3)                     # planted zero above the box (count-0 box)
CU = 6000.0 * (1 + 0.4j)                                      # analytic non-vanishing factor exp(CU (s - ZC)): ~100 nodes at 0.4 rad, as the real contours
CU_FLOOR = (3000.0, 6000.0, 8000.0)                           # P7: the quadrature floor at the real node density, for three analytic factors
TOL_FINE, TOL_REAL = 0.1, 0.4                                 # phase step of the nodes: P1-P6 use TOL_FINE (floor below BAR_P), P7 the real 0.4 rad
B_LIN = 250.0 - 125.0j                                        # h(s) = B_LIN (s - ZC): Re h linear, |Delta| ~ 1e-4
Q_COEF = (260.0, 1.2e5, 90.0)                                # q(x, y) real, not harmonic
BAR_P = 2.0e-6                                                # = BAR_M of #527 (1e-3 of the longer side)
MUTATIONS = ("drop_factor", "change_h", "reverse", "z_off", "corr_off", "coarse_nodes", "stride_off")


def area(b=BOX):
    return (b["x1"] - b["x0"]) * (b["y1"] - b["y0"])


def q_fun(s):
    c1, c2, c3 = Q_COEF
    x, y = s.real - ZC.real, s.imag - ZC.imag
    return c1 * x + c2 * y * y + c3 * x * y


def q_grad(x, y):
    c1, c2, c3 = Q_COEF
    xx, yy = x - ZC.real, y - ZC.imag
    return c1 + c3 * yy, 2 * c2 * yy + c3 * xx


def corners(b=BOX):
    return [complex(b["x1"], b["y0"]), complex(b["x1"], b["y1"]), complex(b["x0"], b["y1"]), complex(b["x0"], b["y0"]), complex(b["x1"], b["y0"])]


def adaptive_nodes(f, cs, nseg=4, tol=TOL_FINE, guard=12):
    """the nodes of winding2's adaptive stepping (phase step <= tol, the half steps small and adding up), counterclockwise, closed"""
    out = [cs[0]]
    for a, b in zip(cs[:-1], cs[1:]):
        def step(t0, t1, depth):
            za, zb = a + (b - a) * t0, a + (b - a) * t1
            da, db = f(za), f(zb)
            dph = np.angle(db / da)
            fine = t1 - t0 <= 1e-5
            tm = 0.5 * (t0 + t1)
            if abs(dph) <= tol and depth <= guard and not fine:
                dm = f(a + (b - a) * tm)
                h1, h2 = np.angle(dm / da), np.angle(db / dm)
                if max(abs(h1), abs(h2)) > tol or abs(h1 + h2 - dph) > 0.1:
                    step(t0, tm, depth + 1)
                    step(tm, t1, depth + 1)
                    return
            elif abs(dph) > tol and not fine:
                step(t0, tm, depth + 1)
                step(tm, t1, depth + 1)
                return
            out.append(zb)
        ts = np.linspace(0, 1, nseg + 1)
        for t0, t1 in zip(ts[:-1], ts[1:]):
            step(t0, t1, 0)
    return np.array(out)


def gl_pts(n=24):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def bias_contour(q, b=BOX):
    """-(1/2 pi i) closed integral of q ds, Gauss-Legendre per edge (shares only q with the moment code)"""
    t, w = gl_pts()
    cs, tot = corners(b), 0j
    for a, c in zip(cs[:-1], cs[1:]):
        tot += (w * q(a + (c - a) * t)).sum() * (c - a)
    return -tot / (2j * np.pi)


def bias_area(qx, qy, b=BOX):
    """-(1/pi) integral over the box of d_sbar q dA, d_sbar q = (q_x + i q_y)/2, Gauss-Legendre in x and y"""
    t, w = gl_pts()
    xs, ys = b["x0"] + (b["x1"] - b["x0"]) * t, b["y0"] + (b["y1"] - b["y0"]) * t
    tot = 0j
    for xi, wx in zip(xs, w):
        for yi, wy in zip(ys, w):
            gx, gy = qx(xi, yi), qy(xi, yi)
            tot += wx * wy * 0.5 * (gx + 1j * gy)
    return -tot * area(b) / np.pi


def planted_cases(mut):
    """[(name, zero, kind, q-callable or None)] kind: analytic | lin | gen"""
    z0 = Z0 + (10 * (BOX["x1"] - BOX["x0"]) if mut == "z_off" else 0)
    return z0


def run_planted(mut, dev=False):
    z0exp = Z0
    z0real = Z0
    if mut == "z_off":
        z0real = Z0 + 10 * (BOX["x1"] - BOX["x0"])                 # the data's zero is moved, the expectation is not
    h_lin = lambda s: B_LIN * (s - ZC)
    b_pred = B_LIN * (2.0 if mut == "change_h" else 1.0)           # the prediction's h
    pfac = 0.0 if mut == "drop_factor" else 1.0                     # drop_factor: the data lack the factor, the prediction keeps it
    u = lambda s: np.exp(CU * (s - ZC))
    f_an = lambda zz: (lambda s: (s - zz) * u(s))
    f_lin = lambda zz: (lambda s: (s - zz) * u(s) * np.exp(pfac * h_lin(s).real))
    f_gen = lambda zz: (lambda s: (s - zz) * u(s) * np.exp(pfac * q_fun(s)))
    cs = corners()
    if mut == "reverse":
        cs = cs[::-1]
    A = area()
    d_lin_form = -np.conj(b_pred) * A / (2 * np.pi)                 # hand-derived: -conj(h') A / (2 pi)
    d_lin_gl = bias_contour(lambda s: (b_pred * (s - ZC)).real)
    d_gen_con = bias_contour(q_fun)
    d_gen_area = bias_area(lambda x, y: q_grad(x, y)[0], lambda x, y: q_grad(x, y)[1])
    out, rec = [], {}

    def mom(f, z0_in_box=True, stride=1, pf=None):
        n = adaptive_nodes(f, cs)
        w, m, ms = X.moment(n, f(n), stride, pf=pf)
        return w, m, ms, len(n)

    # P1 analytic, zero inside: winding 1, moment = z0
    w, m, ms, n = mom(f_an(z0real))
    rec["P1"] = dict(w=w, m=[m.real, m.imag], n=n, err=abs(m - z0exp), maxstep=ms)
    out.append(("P1 analytic: winding 1 and moment = the planted zero", abs(w - 1) < 1e-9 and abs(m - z0exp) <= BAR_P,
                f"winding {w:+.6f}, |moment - z0| {abs(m - z0exp):.2e} (bar {BAR_P:g}), {n} nodes"))
    # P2 linear h
    w, m, ms, n = mom(f_lin(z0real))
    pred = z0exp + d_lin_form
    rec["P2"] = dict(w=w, m=[m.real, m.imag], pred=[pred.real, pred.imag], delta=[d_lin_form.real, d_lin_form.imag], err=abs(m - pred), n=n, maxstep=ms)
    out.append(("P2 exp(Re h), h linear: moment = z0 - conj(h') A / 2 pi", abs(w - 1) < 1e-9 and abs(m - pred) <= BAR_P,
                f"|Delta| {abs(d_lin_form):.3e}, |moment - prediction| {abs(m - pred):.2e} (bar {BAR_P:g}), measured shift {abs(m - z0exp):.3e}"))
    out.append(("P2b the contour and the closed form of the predictor agree", abs(d_lin_gl - d_lin_form) <= 1e-9 * abs(d_lin_form),
                f"|GL - closed form| / |Delta| {abs(d_lin_gl - d_lin_form) / abs(d_lin_form):.1e}"))
    # P3 general real q, prediction by the area integral and the contour integral
    w, m, ms, n = mom(f_gen(z0real))
    pred3 = z0exp + d_gen_area
    rec["P3"] = dict(w=w, m=[m.real, m.imag], delta_area=[d_gen_area.real, d_gen_area.imag], delta_contour=[d_gen_con.real, d_gen_con.imag], err=abs(m - pred3), n=n)
    out.append(("P3 exp(q), q real and not harmonic: moment = z0 - (1/pi) area integral of d_sbar q", abs(w - 1) < 1e-9 and abs(m - pred3) <= BAR_P,
                f"|Delta| {abs(d_gen_area):.3e}, |moment - prediction| {abs(m - pred3):.2e} (bar {BAR_P:g}), measured shift {abs(m - z0exp):.3e}"))
    out.append(("P3b the area and the contour predictors agree", abs(d_gen_area - d_gen_con) <= 1e-9 * abs(d_gen_area),
                f"|area - contour| / |Delta| {abs(d_gen_area - d_gen_con) / abs(d_gen_area):.1e}"))
    # P4 the correction: multiply by exp(-q) (and exp(-Re h)) and the moment returns to z0
    qq = lambda s: np.exp(-(0.9 if mut == "corr_off" else 1.0) * q_fun(s))
    w, m, ms, n = mom(f_gen(z0real), pf=qq)
    rec["P4q"] = dict(w=w, m=[m.real, m.imag], err=abs(m - z0exp))
    out.append(("P4 the factor removed (times exp(-q)): moment = z0", abs(w - 1) < 1e-9 and abs(m - z0exp) <= BAR_P,
                f"|moment - z0| {abs(m - z0exp):.2e} (bar {BAR_P:g})"))
    ql = lambda s: np.exp(-(0.9 if mut == "corr_off" else 1.0) * h_lin(s).real)
    w, m, ms, n = mom(f_lin(z0real), pf=ql)
    rec["P4h"] = dict(w=w, m=[m.real, m.imag], err=abs(m - z0exp))
    out.append(("P4b the factor removed (times exp(-Re h)): moment = z0", abs(w - 1) < 1e-9 and abs(m - z0exp) <= BAR_P,
                f"|moment - z0| {abs(m - z0exp):.2e} (bar {BAR_P:g})"))
    # P5 count-0 box: the moment is the bias alone
    w, m, ms, n = mom(f_lin(Z_OUT))
    rec["P5"] = dict(w=w, m=[m.real, m.imag], err=abs(m - d_lin_form), n=n)
    out.append(("P5 count-0 box (zero outside): winding 0 and moment = the bias alone", abs(w) < 1e-9 and abs(m - d_lin_form) <= BAR_P,
                f"winding {w:+.6f}, |moment - Delta| {abs(m - d_lin_form):.2e} (bar {BAR_P:g}), |Delta| {abs(d_lin_form):.3e}"))
    # P6 stride 2 on the same nodes
    nn = adaptive_nodes(f_lin(z0real), cs)
    w1, m1, _ = X.moment(nn, f_lin(z0real)(nn), 1)
    w2, m2, _ = X.moment(nn, f_lin(z0real)(nn), 24 if mut == "stride_off" else 2)
    rec["P6"] = dict(diff=abs(m1 - m2))
    out.append(("P6 half-sampled nodes give the same moment to 0.1 |Delta| (the bias is not a step artifact)", abs(m1 - m2) <= 0.1 * abs(d_lin_form),
                f"|stride 1 - stride 2| {abs(m1 - m2):.2e} (bar {0.1 * abs(d_lin_form):.2e})"))
    # P7 the floor of the rule on analytic data at the real node density (0.4 rad), three analytic factors, against the bias size
    tol = 3.0 if mut == "coarse_nodes" else TOL_REAL
    fl = []
    for cu in CU_FLOOR:
        fz = lambda s, cu=cu: (s - z0real) * np.exp(cu * (1 + 0.4j) * (s - ZC))
        nn = adaptive_nodes(fz, cs, tol=tol)
        _, mf, _ = X.moment(nn, fz(nn), 1)
        fl.append((cu, len(nn), abs(mf - z0exp)))
    rec["P7"] = [dict(cu=c, n=n, floor=e) for c, n, e in fl]
    out.append(("P7 the rule's floor on analytic data at 0.4 rad per step is below 0.2 |Delta|", max(e for _, _, e in fl) <= 0.2 * abs(d_lin_form),
                "floor " + ", ".join(f"{e:.2e} ({n} nodes)" for _, n, e in fl) + f" (bar {0.2 * abs(d_lin_form):.2e})"))
    return out, rec


def cmd_planted(a):
    out, rec = run_planted(a.mutate)
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} planted checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.json:
        json.dump(dict(mutate=a.mutate, checks=[dict(name=n, ok=bool(o), msg=m) for n, o, m in out], rec=rec), open(a.json, "w"), indent=1)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("planted")
    p.add_argument("--mutate", choices=MUTATIONS)
    p.add_argument("--json")
    p.set_defaults(fn=cmd_planted)
    p = sp.add_parser("jobs")
    p.add_argument("--new", action="store_true", help="only the held-out boxes N1, N2")
    p.set_defaults(fn=cmd_jobs)
    p = sp.add_parser("real")
    p.add_argument("--box", nargs="*")
    p.add_argument("--dev", action="store_true")
    p.add_argument("--quad", choices=("gl", "comp"), default="gl", help="Itil integrator: gl = 48/32-point Gauss-Legendre on the straight path (run 1), comp = dyadic panels, 16/12 points each (run 2)")
    p.add_argument("--px", action="store_true", help="add P-X (checks X0b, X5, X1, X2, X4); the default box list then includes N1, N2")
    p.add_argument("--mutate", choices=REAL_MUT + PX_MUT)
    p.add_argument("--json")
    p.set_defaults(fn=cmd_real)
    p = sp.add_parser("planted_x")
    p.add_argument("--quad", choices=("gl", "comp"), default="gl")
    p.add_argument("--mutate", choices=("x_sign",))
    p.add_argument("--json")
    p.set_defaults(fn=cmd_planted_x)
    p = sp.add_parser("asym")
    p.add_argument("--json")
    p.set_defaults(fn=cmd_asym)
    p = sp.add_parser("predict")
    p.add_argument("--box", nargs="*")
    p.add_argument("--mutate", choices=("g_const", "rate_off"))
    p.add_argument("--json")
    p.set_defaults(fn=cmd_predict)
    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
