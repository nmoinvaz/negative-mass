#!/usr/bin/env python3
"""Radial (l = 0) modes of the RN-Simpson-Visser source of [BW22] (arXiv:2112.13198) and of the p <= 0 members of [BBS12] (arXiv:1208.4619),
with the code of #223 (bounce.py, imported, not changed). See bounce_members.md (#238), section 0 for the design.

    bounce_members.py members                       classes, horizons, the members not counted
    bounce_members.py check [--mutate=M]            S1R, S2R, S3R, S4R, S1P, S10 (symbolic and mpmath)
    bounce_members.py planted [CASE ...]            PL1 .. PL6 (cases: PL1_R1 PL1_R2 PL1_low PL2_m0_R1 ... see PLANTED)
    bounce_members.py count ID [--res=R1|R2] [--stage=main|low] [--out=FILE.json] [--wlo=W --whi=W --nW=N] [--mutate=M]   (--wlo/--whi/--nW: amendment A6, fine scan)
    bounce_members.py jobs [DIR]                    the count runs of record, one per line: ID RES STAGE
    bounce_members.py report DIR [--complex=FILE]   table, R1 v R2, Sturm, low stage (bounce.report_command)
    bounce_members.py spectral DIR                  S6 (bounce.spectral_command)
    bounce_members.py direct ID WLO WHI N           real-axis integration through the throat (even and odd Y) for throat members, no arc
    bounce_members.py spectralx DIR                 S6x, amendment A1: grid S-C (N = 1201, X = max(6, 15/W_min))
    bounce_members.py complex ID [ID ...] [--out=FILE.json]   C1 (bounce.complex_command)
    bounce_members.py controls [--base=DIR] [--only=M1,M2]   every --mutate=M must fire on its target
    bounce_members.py controls223 [--base=DIR]     the controls of bounce.py that bear on this path, once each

Units: b = min R = 1. Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import glob
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounce as B  # noqa: E402

_Bg_orig = B.Bg
MUT = B.MUT
mutating = B.mutating
OUTPUT_223 = HERE + "/bounce_output.txt"
QC = (math.pi**2 / 4 - 1) ** -0.5                          # P0: the double horizon sits at the throat
MC = math.pi * QC**2 / 3
X_H_MIN = 0.05                                             # N members with a horizon closer to the throat than this are not counted

# ------------------------------------------------------------------------------------------------ members
R_MEM = [(1, 0.3), (1, 0.6), (1, 0.9), (2, 1.0), (2, 1.7), (2, 1.85), (2, 1.95), (0.3, 0.1), (0.3, 0.25), (0.3, 0.6), (0, 0.5), (0, 1.5)]
P0_Q = [0.3, 0.5, 0.7, 0.77, 0.82, 0.85, 0.9, 1.0, 1.2]
N_MEM = [(1, -0.02), (1, -0.1), (1, -0.25), (1, -0.5), (2, -0.1), (2, -1.0), (0.725, -0.004)]


def rid(m, Q):
    return "R_m%g_Q%g" % (m, Q)


def pid(q):
    return "P0_q%g" % q


def nid(m, p):
    return "N_m%g_p%g" % (m, p)


def member_ids():
    return [rid(*a) for a in R_MEM] + [pid(q) for q in P0_Q] + [nid(*a) for a in N_MEM]


_ms_orig = B.member_spec


def member_spec(mid):
    mt = re.fullmatch(r"R_m([-\d.e]+)_Q([-\d.e]+)", mid)
    if mt:
        return dict(fam="rnsv", m=float(mt.group(1)), q=float(mt.group(2)), at_throat=False)
    mt = re.fullmatch(r"P0_q([-\d.e]+)(?:@d([\d.]+))?", mid)
    if mt:
        q = float(mt.group(1))
        return dict(fam="bbsn" if q > QC else "bbsw", m=math.pi * q * q / 3, q=q, at_throat=(float(mt.group(2)) if mt.group(2) else False))
    mt = re.fullmatch(r"N_m([-\d.e]+)_p([-+\d.e]+)", mid)
    if mt:
        m = float(mt.group(1)); p = float(mt.group(2))
        return dict(fam="bbsn", m=m, q=math.sqrt((3 * m - p) / math.pi), at_throat=False)
    return _ms_orig(mid)


# ------------------------------------------------------------------------------------------------ backgrounds
def common_init(self, res, stage):
    """as bounce.Bg.__init__ up to the family-dependent part"""
    self.res = dict(B.RES[res])
    if stage == "low":
        self.res.update(rmaxW=B.LOW[res]["rmaxL"], nW=B.LOW[res]["nW"])
        if mutating("rmax_low"):
            self.res.update(rmax0=4.0, rmaxW=0.0)
    if mutating("rmax"):
        self.res.update(rmax0=4.0, rmaxW=0.0)
    if mutating("hz_start"):
        self.res.update(z0=0.05)
    self.ned = 0.0 if (mutating("ned_off") or mutating("cplx_ned")) else 1.0
    self.xh = self.A1 = None
    self.taylor = None
    self.series = None


def rn_RL_expr(R, m, Q):
    """R dLambda/dR for Lambda = 6m/(5R^5) + Q^2/R^4 - 4Q^2/(3R^6) (L/2 of [BW22] (L-fin))"""
    c6 = 4 if mutating("rn_RL") else 8
    if mutating("rn_RL_Q"):
        return -6 * m / R**5
    return -6 * m / R**5 - 4 * Q**2 / R**4 + c6 * Q**2 / R**6


class RN(_Bg_orig):
    """RN-SV: A = 1 - 2m/R + Q^2/R^2 (R = sqrt(x^2+1)); the source of [BW22] with RL = rn_RL_expr"""

    def __init__(self, fam, m, q, res="R2", at_throat=False, stage="main"):
        self.fam, self.m, self.q = "rnsv", float(m), float(q)
        common_init(self, res, stage)
        self.p = None
        m, Q = self.m, self.q
        self.Rh = None
        if m > 0 and m * m >= Q * Q:
            Rp = m + math.sqrt(m * m - Q * Q)
            if Rp > 1.0 - 1e-12:
                if abs(Rp - 1.0) < 1e-12 or m == Q:
                    raise ValueError("rho_h = 0 or a double horizon: not counted (design 0.2)")
                self.Rh = Rp
        if self.Rh is not None:
            Rh = self.Rh
            if mutating("rn_xh"):
                Rh = m + math.sqrt(m * m - Q * Q) * 1.01
            self.xh = math.sqrt(Rh * Rh - 1)
            self.Ro = Q * Q / self.Rh
            self.A1 = self.xh * (2 * m * self.Rh - 2 * Q * Q) / self.Rh**4
            self.kind = "simple"
        else:
            self.kind = "twoend"

    def A(self, x):
        R = np.sqrt(x * x + 1)
        return 1 - 2 * self.m / R + self.q**2 / R**2

    def Ap(self, x):
        R = np.sqrt(x * x + 1)
        if mutating("rn_Ap"):
            return x * (2 * self.m * R) / R**4
        return x * (2 * self.m * R - 2 * self.q**2) / R**4

    def RL(self, x):
        return rn_RL_expr(np.sqrt(x * x + 1), self.m, self.q)

    def a_over_z(self, z):
        """A(x_h + z)/z without cancellation: A = (R - R_h)(R - R_o)/R^2, R - R_h = z (2 x_h + z)/(R + R_h), R_o = Q^2/R_h"""
        R = np.sqrt((self.xh + z)**2 + 1)
        return (2 * self.xh + z) * (R - self.Ro) / ((R + self.Rh) * R * R)


class BBSW(_Bg_orig):
    """[BBS12] at p = 0 without a horizon (wormhole with two flat ends): B is even, A(x) = A(|x|)"""

    def __init__(self, fam, m, q, res="R2", at_throat=False, stage="main"):
        self.fam, self.m, self.q = "bbs", float(m), float(q)
        common_init(self, res, stage)
        if abs(3 * self.m - math.pi * self.q**2) > 1e-12:
            raise ValueError("BBSW is for p = 0")
        self.p = 0.0
        self.kind = "twoend"
        if at_throat:                                                  # amendment A2: a float here is the radius of the throat arc (res["delta"]), default 0.2/0.3
            self.res["delta"] = float(at_throat)
        if stage == "low":
            self._series_setup()

    def A(self, x):
        return _Bg_orig.A(self, np.abs(x) if np.isrealobj(x) else x)

    def Ap(self, x):
        if np.isrealobj(x):
            return np.sign(x) * _Bg_orig.Ap(self, np.abs(x))
        return _Bg_orig.Ap(self, x)


class BBSB(_Bg_orig):
    """[BBS12] with a horizon: bounce.Bg, with the mpmath polish of the horizon bracketed (the secant start of #223 diverges at m = 2, p = -0.1)"""

    def __init__(self, fam, m, q, res="R2", at_throat=False, stage="main"):
        _Bg_orig.__init__(self, "bbs", m, q, res, at_throat, stage)

    def _taylor_setup(self, at_throat):
        import mpmath as mp
        mp.mp.dps = 60
        A = B.mp_A("bbs", mp.mpf(self.m), mp.mpf(self.q))
        x0 = mp.mpf(self.xh)
        xh = mp.findroot(A, (x0 - mp.mpf("1e-6"), x0 + mp.mpf("1e-6")), solver="anderson", tol=1e-50)
        self.xh = float(xh)
        self.taylor = [float(c) for c in mp.taylor(A, xh, 14)]
        if mutating("az_series"):
            self.taylor[2] *= 1.01
        self.A1 = self.taylor[1]




def Bg_factory(fam, m, q=0.0, res="R2", at_throat=False, stage="main"):
    if fam == "rnsv":
        return RN(fam, m, q, res, at_throat, stage)
    if fam == "bbsw":
        return BBSW(fam, m, q, res, at_throat, stage)
    if fam == "bbsn":
        return BBSB(fam, m, q, res, at_throat, stage)
    return _Bg_orig(fam, m, q, res, at_throat, stage)


B.Bg = Bg_factory
B.member_spec = member_spec
B.member_ids = member_ids


# ------------------------------------------------------------------------------------------------ members listing
def members_command():
    print("Counted members (design 0.2): id, class, x_h, kappa = A'(x_h)/2, p, B(-inf) = -pi p (BBS)")
    bad = 0
    for mid in member_ids():
        sp = member_spec(mid)
        try:
            bg = B.Bg(sp["fam"], sp["m"], sp["q"], "R2", False, "main")
        except Exception as e:
            print(f"{mid:16s} NOT COUNTED: {e}")
            bad += 1
            continue
        cls = "wormhole (no horizon, throat in the static region)" if bg.kind == "twoend" else "black hole, outermost horizon"
        extra = ""
        if sp["fam"] in ("bbsn", "bbsw"):
            extra = f"  p = {bg.p:+.5f}  B(-inf) = {-math.pi * bg.p:+.5f}  m = {sp['m']:.6f}  q = {sp['q']:.6f}"
        else:
            extra = f"  m = {sp['m']:g}  Q = {sp['q']:g}  R_+ = {bg.Rh if bg.Rh else float('nan'):.6f}"
        note = ""
        if bg.xh is not None and bg.xh < X_H_MIN:
            note = f"  x_h < {X_H_MIN}: NOT COUNTED (declared rule)"
            bad += 1
        print(f"{mid:16s} {cls}; x_h = {'-' if bg.xh is None else '%.6f' % bg.xh}; kappa = {'-' if bg.A1 is None else '%.6f' % (bg.A1 / 2)}{extra}{note}")
    print(f"P0 critical charge: q_c = (pi^2/4 - 1)^(-1/2) = {QC:.10f}, m_c = pi q_c^2/3 = {MC:.10f}: horizon at the throat (rho_h = 0), NOT COUNTED")
    print("RN-SV rho_h = 0 at Q^2 = 2m - 1 (A(0) = 0): the outermost horizon is at the throat for 1/2 <= m <= 1 (R_+ = 1; double at m = 1, Q = 1); for m > 1 it is the inner horizon R_- = 1 and the outer region is counted")
    print(f"members not counted / flagged: {bad}")
    return bad == 0


# ------------------------------------------------------------------------------------------------ symbolic and high-precision checks
def sym_rn(mut=()):
    import sympy as sp
    x = sp.Symbol("x", real=True)
    m, Q = sp.symbols("m Q", positive=True)
    R = sp.sqrt(x**2 + 1)
    sQ = -1 if "rn_A" in mut else 1
    A = 1 - 2 * m / R + sQ * Q**2 / R**2
    cL = sp.Rational(1, 3) if "rn_L" in mut else sp.Rational(2, 3)
    cV = 4 if "rn_V" in mut else 5
    Lam = 6 * m / (5 * R**5) + cL * Q**2 * (3 * x**2 - 1) / R**6 / 2
    V = 2 * (6 * m * R - cV * Q**2) / (15 * R**6)
    return dict(sp=sp, x=x, m=m, Q=Q, R=R, P0=sp.sqrt(2) * sp.atan(x), A=A, V=V, Lam=Lam)


def check_background_rn(mut=()):
    F = sym_rn(mut)
    sp, x, R, P0, A, V, Lam = (F[k] for k in ("sp", "x", "R", "P0", "A", "V", "Lam"))
    eps = -1
    Rp, Rpp = sp.diff(R, x), sp.diff(R, x, 2)
    Ap, App = sp.diff(A, x), sp.diff(A, x, 2)
    Pp = sp.diff(P0, x)
    LamR = sp.diff(Lam, x) / Rp
    Vp = sp.diff(V, x) / Pp
    eqs = {
        "R'' + eps phi'^2 R/2": Rpp + eps * Pp**2 * R / 2,
        "A'' - [(A (R^2)'' - 2)/R^2 - R Lam_R]": App - ((A * (2 * Rp**2 + 2 * R * Rpp) - 2) / R**2 - R * LamR),
        "V + Lam + (R/2) Lam_R + (A' R^2)'/(2 R^2)": V + Lam + R * LamR / 2 + sp.diff(Ap * R**2, x) / (2 * R**2),
        "V_phi - eps (A phi'' + 2 A phi' R'/R + A' phi')": Vp - eps * (A * sp.diff(P0, x, 2) + 2 * A * Pp * Rp / R + Ap * Pp),
    }
    return {"RN " + k: sp.simplify(e) for k, e in eqs.items()}


def check_bw_printed_rn(mut=()):
    """[BW22] Secs. II-III against an independent Einstein tensor (own Christoffel routine, signature +---, a = 1; their G^nu_mu = -T^nu_mu with the
    opposite sign of the Ricci tensor, i.e. T^mu_nu = G^mu_nu of this routine).
    (i) generic A(x), r(x): the printed general forms of T^t_t, T^x_x, T^th_th and T^t_t - T^x_x = -2 A r''/r; the forms with the signs that follow from G are checked,
        the printed ones are reported where they differ.
    (ii) RN-SV (x = (z - 1/z)/2, r = (z + 1/z)/2, rational in z): the printed evaluated T00, T11, T22 and rho + P_perp.
    (iii) the sources: (L-fin) and (V-fin) (both forms) with T[phi] (T-phi) and T[F] (T-F) of [BW22] against G, all components, symbolic in m, Q, q."""
    import sympy as sp
    t, xs, th, ph = sp.symbols("t x theta varphi", real=True)
    Af = sp.Function("A")(xs); rf = sp.Function("r")(xs)
    X = [t, xs, th, ph]
    g = sp.diag(Af, -1 / Af, -rf**2, -rf**2 * sp.sin(th)**2)
    gi = g.inv()
    Gm = [[[sum(gi[i, d] * (sp.diff(g[d, j], X[k]) + sp.diff(g[d, k], X[j]) - sp.diff(g[j, k], X[d])) for d in range(4)) / 2
            for k in range(4)] for j in range(4)] for i in range(4)]

    def Ric(j, k):
        s_ = 0
        for i in range(4):
            s_ += sp.diff(Gm[i][j][k], X[i]) - sp.diff(Gm[i][j][i], X[k])
            for d in range(4):
                s_ += Gm[i][i][d] * Gm[d][j][k] - Gm[i][k][d] * Gm[d][j][i]
        return s_
    Rl = sp.Matrix(4, 4, lambda j, k: Ric(j, k))
    Rs_ = sum(gi[j, k] * Rl[j, k] for j in range(4) for k in range(4))
    Gd = [sp.simplify((gi * Rl - sp.eye(4) * Rs_ / 2)[i, i]) for i in range(4)]
    r, A = rf, Af
    rp, rpp, Ap, App = sp.diff(r, xs), sp.diff(r, xs, 2), sp.diff(A, xs), sp.diff(A, xs, 2)
    sA = -1 if "gen_T00" in mut else 1
    corr = {"T00": (1 - A * (2 * r * rpp + rp**2) - sA * Ap * r * rp) / r**2, "T11": (1 - Ap * r * rp - A * rp**2) / r**2,
            "T22": -(A * rpp + r * App / 2 + Ap * rp) / r}
    printed = {"T00": (1 - A * (2 * r * rpp + rp**2) + Ap * r * rp) / r**2, "T11": -(1 - Ap * r * rp - A * rp**2) / r**2, "T22": corr["T22"]}
    out = {}
    for k, i in (("T00", 0), ("T11", 1), ("T22", 2)):
        out[f"(i) {k} = G (sign of the A' r r' term / overall sign as derived)"] = sp.simplify(corr[k] - Gd[i])
        d = sp.simplify(printed[k] - Gd[i])
        out["DISCREPANCY (reported, not a failure) (i) " + k + " general form as printed minus G"] = d
    out["(i) T^t_t - T^x_x = -2 A r''/r"] = sp.simplify(Gd[0] - Gd[1] + 2 * A * rpp / r)
    z = sp.Symbol("z", positive=True)
    m, Q, q = sp.symbols("m Q q", positive=True)
    xz = (z - 1 / z) / 2; Rz = (z + 1 / z) / 2
    dx = lambda f: sp.diff(f, z) / sp.diff(xz, z)
    out["(ii) dR/dx = x/R in z"] = sp.simplify(dx(Rz) - xz / Rz)
    sQ = -1 if "rn_A" in mut else 1
    Az = 1 - 2 * m / Rz + sQ * Q**2 / Rz**2
    Rp, Rpp, Apz = dx(Rz), dx(dx(Rz)), dx(Az)
    App_ = dx(Apz)
    Gz = {"T00": (1 - Az * (2 * Rz * Rpp + Rp**2) - Apz * Rz * Rp) / Rz**2, "T11": (1 - Apz * Rz * Rp - Az * Rp**2) / Rz**2,
          "T22": -(Az * Rpp + Rz * App_ / 2 + Apz * Rp) / Rz}
    P00 = -(1 / Rz**7) * ((Rz * (2 * Q**2 + xz**2) - 4 * m * xz**2) - Q**2 * xz**2 * Rz + (Rz - 4 * m))
    P11n = 1 + xz**2 * (1 + Q**2)
    P22 = -(1 / Rz**7) * (xz**2 * (Rz - m) + Q**2 * xz**2 * Rz + (Rz - m))
    f = lambda e: sp.simplify(sp.together(e))
    out["(ii) (T00) printed evaluated = G^t_t"] = f(P00 - Gz["T00"])
    out["(ii) (T22) printed evaluated = G^th_th"] = f(P22 - Gz["T22"])
    out["(ii) rho + P_perp = 3 m/r^5 - 2 Q^2 (1 - x^2)/r^6 = T^t_t - T^th_th"] = f(3 * m / Rz**5 - 2 * Q**2 * (1 - xz**2) / Rz**6 - (Gz["T00"] - Gz["T22"]))
    out["(ii) (T11) evaluated with 1/r^6 = G^x_x"] = f(P11n / Rz**6 - Gz["T11"])
    out["DISCREPANCY (reported, not a failure) (ii) (T11) evaluated as printed (1/r^4) minus G^x_x"] = f(P11n / Rz**4 - Gz["T11"])
    rho = sp.Symbol("rho", positive=True)
    cL = sp.Rational(1, 3) if "rn_L" in mut else sp.Rational(2, 3)
    cV = 4 if "rn_V" in mut else 5
    Fs = sp.Symbol("Fs", positive=True)
    r2 = 2 * q**2 / Fs
    Lf_F = 12 * m / (5 * r2**sp.Rational(5, 4)) + cL * Q**2 * (3 * sp.sqrt(r2) - 4) / r2**sp.Rational(3, 2)            # (L-fin), F form, a = 1
    Lf_x = 12 * m / (5 * rho**5) + cL * Q**2 * (3 * rho**2 - 4) / rho**6                                               # (L-fin), x form: 3x^2 - a^2 = 3 rho^2 - 4
    Fv = 2 * q**2 / rho**4
    out["(iii) (L-fin) F form at F = 2 q^2/r^4 equals the x form"] = sp.simplify(Lf_F.subs(Fs, Fv) - Lf_x)
    LF = (sp.diff(Lf_F, Fs)).subs(Fs, Fv)
    LF = sp.simplify(LF)
    phi = sp.Symbol("phi", real=True)
    V_phi = 2 * sp.cos(phi)**6 * (6 * m / sp.cos(phi) - cV * Q**2) / 15                                                  # (V-fin), phi form, a = 1
    xx_ = sp.Symbol("xx", real=True)
    V_x = lambda Rr: 2 * (6 * m * Rr - cV * Q**2) / (15 * Rr**6)
    out["(iii) (V-fin) phi form (cos(arctan x)) equals the x form"] = sp.simplify(V_phi.subs(phi, sp.atan(xx_)) - V_x(sp.sqrt(xx_**2 + 1)))
    Vz = V_x(Rz)
    ph1 = 1 / (1 + xz**2)                                                                                                 # phi' for phi = arctan x
    eps = -1
    sub = {rho: Rz}
    Lz = Lf_x.subs(sub); LFz = LF.subs(sub)
    Tt = eps * Az * ph1**2 + Vz + Lz / 2                                                                                   # (T-phi), (T-F)
    Tx = -eps * Az * ph1**2 + Vz + Lz / 2
    Tth = eps * Az * ph1**2 + Vz + Lz / 2 - 2 * q**2 * LFz / Rz**4
    out["(iii) T^t_t[phi] + T^t_t[F] = G^t_t"] = f(Tt - Gz["T00"])
    out["(iii) T^x_x[phi] + T^x_x[F] = G^x_x"] = f(Tx - Gz["T11"])
    out["(iii) T^th_th[phi] + T^th_th[F] = G^th_th"] = f(Tth - Gz["T22"])
    return out


def check_electric(mut=()):
    """S10: electric Maxwell field F_tx = E(t,x) on the perturbed metric, Gauss law, stress tensor"""
    import sympy as sp
    t, x, th, ph = sp.symbols("t x theta varphi", real=True)
    Qe = sp.Symbol("Qe", positive=True)
    X = [t, x, th, ph]
    nu = sp.Function("nu")(t, x); lam = sp.Function("lam")(t, x); r = sp.Function("r")(t, x)
    E = sp.Function("E")(t, x)
    g = sp.diag(-sp.exp(2 * nu), sp.exp(2 * lam), r**2, r**2 * sp.sin(th)**2)
    gi = g.inv()
    Fl = sp.zeros(4, 4); Fl[0, 1] = E; Fl[1, 0] = -E
    Fu = gi * Fl * gi
    sq = sp.exp(nu + lam) * r**2 * sp.sin(th)
    out = {}
    mx = [sp.simplify(sum(sp.diff(sq * Fu[mu, nu_], X[mu]) for mu in range(4))) for nu_ in range(4)]
    Es = -Qe * sp.exp(nu + lam) / r**2                                              # solution of e^{-nu-lam} r^2 E = -Qe (t- and x-independent)
    for k, e in enumerate(mx):
        out["Maxwell eq nu = %d on E = -Qe e^{nu+lam}/r^2" % k] = sp.simplify(e.subs(E, Es).doit())
    out["Gauss law: the nu = t component is sin(th) d_x(e^{-nu-lam} r^2 E)"] = sp.simplify(mx[0] - sp.sin(th) * sp.diff(sp.exp(-nu - lam) * r**2 * E, x))
    out["the nu = x component is -sin(th) d_t(e^{-nu-lam} r^2 E)"] = sp.simplify(mx[1] + sp.sin(th) * sp.diff(sp.exp(-nu - lam) * r**2 * E, t))
    Fin = sp.simplify(sum(Fl[a, b] * Fu[a, b] for a in range(4) for b in range(4)))
    Tm = sp.Matrix(4, 4, lambda mu, nu_: 2 * sum(Fl[mu, s] * Fu[nu_, s] for s in range(4)) - sp.KroneckerDelta(mu, nu_) * Fin / 2)     # L = F, L_F = 1
    sg = -1 if "elec_T" in mut else 1
    Tm = Tm.subs(E, Es).doit()
    out["T^t_t + Qe^2/r^4"] = sp.simplify(Tm[0, 0] + Qe**2 / r**4)
    out["T^x_x + Qe^2/r^4"] = sp.simplify(Tm[1, 1] + Qe**2 / r**4)
    out["T^th_th - Qe^2/r^4"] = sp.simplify(Tm[2, 2] - sg * Qe**2 / r**4)
    out["T^ph_ph - Qe^2/r^4"] = sp.simplify(Tm[3, 3] - sg * Qe**2 / r**4)
    out["T^t_x"] = sp.simplify(Tm[0, 1])
    out["T^x_t"] = sp.simplify(Tm[1, 0])
    return out


def check_bbs_symmetry(mut=()):
    """S1P: B even at p = 0 with m = pi q^2/3 ([BBS12] (p-m)); B(+inf) = 0 and B(-inf) = -pi p"""
    import sympy as sp
    x = sp.Symbol("x", real=True)
    q, p = sp.symbols("q p", positive=True)
    m = (sp.Rational(2, 3) * sp.pi * q**2) if "sym_printed" in mut else sp.pi * q**2 / 3
    pp = 3 * m - sp.pi * q**2
    B0 = -sp.pi * pp / 2 - (0 if "bbs_B0" in mut else 1) * sp.pi**2 * q**2 / 4
    Bx = lambda xx: B0 + (1 + q**2 + pp * xx) / (1 + xx**2) + (pp + 2 * q**2 * xx / (1 + xx**2)) * sp.atan(xx) + q**2 * sp.atan(xx)**2
    out = {}
    out["B(x) - B(-x) at p = 0, m = pi q^2/3 (printed (2/3) pi q^2 under sym_printed)"] = sp.simplify(Bx(x) - Bx(-x))
    out["B(+inf)"] = sp.simplify(sp.limit(Bx(x), x, sp.oo))
    pg = sp.Symbol("pg", real=True)
    Bg_ = lambda xx: -sp.pi * pg / 2 - sp.pi**2 * q**2 / 4 + (1 + q**2 + pg * xx) / (1 + xx**2) + (pg + 2 * q**2 * xx / (1 + xx**2)) * sp.atan(xx) + q**2 * sp.atan(xx)**2
    out["B(-inf) + pi p (general p)"] = sp.simplify(sp.limit(Bg_(x), x, -sp.oo) + sp.pi * pg)
    return out


def mp_A_any(fam, m, q):
    import mpmath as mp
    if fam == "rnsv":
        mm = mp.mpf(m); QQ = mp.mpf(q)
        return lambda x: 1 - 2 * mm / mp.sqrt(x * x + 1) + QQ**2 / (x * x + 1)
    return B.mp_A("bbs", m, q)


def check_numerics_members(mut=()):
    """float64 backgrounds of the new classes against mpmath 40 digits (A, A', A/z at the horizon; low stage series; the even form of P0 at negative x)"""
    import mpmath as mp
    mp.mp.dps = 40
    worst = 0.0
    cases = [("rnsv", 1.0, 0.6), ("rnsv", 2.0, 1.85), ("rnsv", 0.3, 0.25), ("rnsv", 0.0, 1.5), ("bbsw", math.pi * 0.7**2 / 3, 0.7),
             ("bbsn", math.pi * 1.0 / 3, 1.0), ("bbsn", 1.0, math.sqrt((3 + 0.1) / math.pi)), ("bbsn", 2.0, math.sqrt((6 + 0.1) / math.pi)), ("bbsn", 2.0, math.sqrt((6 + 1.0) / math.pi))]
    for fam, m, q in cases:
        bg = B.Bg(fam, m, q, "R2", False)
        sym_p0 = abs(3 * m - math.pi * q * q) < 1e-9                                  # p = 0: the exact m = pi q^2/3 in mpmath (the float m leaves p ~ 1e-16)
        Am = mp_A_any("rnsv" if fam == "rnsv" else "bbs", mp.pi * mp.mpf(q)**2 / 3 if sym_p0 else m, q)
        for x in (-3.0, -0.4, 0.3, 1.0, 2.5, 40.0, 3000.0) + ((-3000.0,) if fam in ("rnsv", "bbsw") else ()):
            a = float(Am(mp.mpf(x)))
            worst = max(worst, abs(float(bg.A(x)) - a) / abs(a) if abs(a) > 1e-3 else abs(float(bg.A(x)) - a))
            ap = float(mp.diff(Am, mp.mpf(x)))
            worst = max(worst, abs(float(bg.Ap(x)) - ap))
        if bg.xh is not None:
            xh = mp.findroot(Am, (mp.mpf(bg.xh) - mp.mpf("1e-6"), mp.mpf(bg.xh) + mp.mpf("1e-6")), solver="anderson", tol=1e-50)
            for z in (1e-9, 1e-5, 1e-3, 0.02, 0.049, 0.06, 0.3):
                a = float(Am(xh + mp.mpf(z)) / mp.mpf(z))
                worst = max(worst, abs(bg.a_over_z(z) - a) / abs(a))
            worst = max(worst, abs(float(xh) - bg.xh))
            worst = max(worst, abs(float(mp.diff(Am, xh)) - bg.A1) / abs(bg.A1))
        if fam in ("bbsn", "bbsw"):
            bgl = B.Bg(fam, m, q, "R2", False, "low")
            for x in (30.0, 100.0, 1e3, 1e4, 1e5, 2e6):
                a = float(Am(mp.mpf(x)))
                ap = float(mp.diff(Am, mp.mpf(x), h=mp.mpf(x) * mp.mpf("1e-20")))
                worst = max(worst, abs(float(bgl.A(x)) - a) / 1e-3, abs(float(bgl.Ap(x)) - ap) / abs(ap) / 1e-1)
    return worst


def check_horizons_members(mut=()):
    """R: R_+ = m + sqrt(m^2 - Q^2), A(x_h) = 0, A'(x_h); P0: q_c: A(0) = 0 and A'(0) = 0; B(-inf) = -pi p at the N members (mpmath 40 digits)"""
    import mpmath as mp
    mp.mp.dps = 40
    worst = mp.mpf(0)
    for m, Q in ((1.0, 0.6), (2.0, 1.85), (2.0, 1.0)):
        Am = mp_A_any("rnsv", m, Q)
        Rp = mp.mpf(m) + mp.sqrt(mp.mpf(m)**2 - mp.mpf(Q)**2)
        xh = mp.sqrt(Rp**2 - 1)
        if mutating("rn_xh"):
            xh = mp.sqrt((mp.mpf(m) + 1.01 * mp.sqrt(mp.mpf(m)**2 - mp.mpf(Q)**2))**2 - 1)
        worst = max(worst, abs(Am(xh)))
        bg = B.Bg("rnsv", m, Q, "R2", False)
        worst = max(worst, abs(float(mp.diff(Am, xh)) - bg.A1), abs(float(xh) - bg.xh))
    qc = (mp.pi**2 / 4 - 1) ** mp.mpf(-0.5)
    Am = B.mp_A("bbs", mp.pi * qc**2 / 3, qc)
    worst = max(worst, abs(Am(mp.mpf(0))), abs(mp.diff(Am, 0)))
    for m, p in N_MEM:
        q = mp.sqrt((3 * mp.mpf(m) - mp.mpf(p)) / mp.pi)
        Am = B.mp_A("bbs", mp.mpf(m), q)
        xx = mp.mpf(10)**35
        worst = max(worst, abs(Am(-xx) / (1 + xx**2) - (-mp.pi * mp.mpf(p))))          # B(-x) = A/(1+x^2) -> -pi p
    return worst


def family_coeffs_generic_rn(D, mval, Qval, mut=()):
    """(generic derived Y'' coefficients - family form with rn_RL_expr), mpmath 30 digits, at several x"""
    import sympy as sp
    import mpmath as mp
    mp.mp.dps = 30
    rho = D["rho"]; A = D["A"]; R = D["R"]; P0 = D["P0"]; W = D["W"]; Yy = D["Yy"]
    F = sym_rn(())
    xs, Rx = F["x"], F["R"]
    sub = {F["m"]: sp.Rational(mval), F["Q"]: sp.Rational(Qval)}
    Rf = sp.sqrt(rho**2 + 1); Pf = sp.sqrt(2) * sp.atan(rho)
    Af = F["A"].subs(sub).subs(xs, rho)
    LamRf = (sp.diff(F["Lam"], xs) / sp.diff(Rx, xs)).subs(sub).subs(xs, rho)
    Ypp = D["Ypp"].subs(D["eps"], -1)
    Y0, Y1 = sp.symbols("Y0 Y1")
    ex = Ypp.subs(sp.diff(Yy, rho), Y1).subs(Yy, Y0)
    ex = ex.subs({D["LamR"]: LamRf}).subs({A: Af, R: Rf, P0: Pf}).doit()
    ned = 0 if "family_ned" in mut else 1
    mm, QQ = sp.Rational(mval), sp.Rational(Qval)
    RLf = rn_RL_expr(Rf, mm, QQ)
    fam_e = (2 / rho - sp.diff(Af, rho) / Af) * Y1 + (1 / Rf**4 - sp.diff(Af, rho) / (Af * rho * Rf**2) - 2 / (Af * Rf**2) - ned * RLf / Af + W**2 / Af**2) * Y0
    d = sp.lambdify((rho, Y0, Y1, W), ex - fam_e, "mpmath")
    return max(abs(d(mp.mpf(r), mp.mpf("0.37"), mp.mpf("-0.81"), mp.mpf("0.7"))) for r in ("-2.3", "-0.6", "0.35", "1.4", "5.0"))


def check_vhat_rn(mval, Qval, mut=()):
    """class Vhat (float64) against A*Ut + R_x*x*/R of the delta R = 0 gauge from the closed-form V, Lambda (mpmath 30 digits), relative"""
    import sympy as sp
    import mpmath as mp
    mp.mp.dps = 30
    F = sym_rn(())
    x, R, P0, A, V, Lam = F["x"], F["R"], F["P0"], F["A"], F["V"], F["Lam"]
    sub = {F["m"]: sp.Rational(mval), F["Q"]: sp.Rational(Qval)}
    Pp = sp.diff(P0, x); Vp = sp.diff(V, x) / Pp; Vpp = sp.diff(Vp, x) / Pp; Rp = sp.diff(R, x)
    AUt = -Pp**2 / Rp**2 * (R**2 * (V + Lam) - 1) + 2 * Pp * R * Vp / Rp - Vpp
    Rxx = (A * sp.diff(A, x) * Rp + A**2 * sp.diff(Rp, x)) / R
    Veff = sp.lambdify(x, (A * AUt + Rxx).subs(sub), "mpmath")
    bg = B.Bg("rnsv", float(sp.Rational(mval)), float(sp.Rational(Qval)), "R2", False)
    w = 0.0
    for v in ("-1.3", "-0.4", "0.7", "2.4"):
        a = Veff(mp.mpf(v))
        w = max(w, float(abs(a - mp.mpf(float(bg.Vhat(float(v)))))) / max(abs(float(a)), 1e-3))
    return w


def check_contours(mut=()):
    """S11 (amendment A2): zeros of A inside the upper half disk bounded by the real segment [-d, d] and the throat arc of radius d (winding number of A along the boundary),
    for every member whose static region contains the throat. The declared id P0_q0.82 (d = 0.3) is reported, not failed; the amended ids must have none."""
    import numpy as np
    out = {}
    for mid in member_ids() + ["P0_q0.82@d0.1"]:
        sp = member_spec(mid)
        bg = B.Bg(sp["fam"], sp["m"], sp["q"], "R1", sp["at_throat"])
        if bg.kind != "twoend":
            continue
        d = bg.res["delta"] * (3.0 if "arc_big" in mut and "@d" in mid else 1.0)
        th = np.linspace(0, np.pi, 4001)
        path = np.concatenate([np.linspace(-d, d, 2001) + 0j, d * np.exp(1j * th)[1:]])
        A = bg.A(path.astype(complex))
        w = (np.unwrap(np.angle(A))[-1] - np.unwrap(np.angle(A))[0]) / (2 * np.pi)
        out[mid] = (round(w), d, float(np.min(np.abs(A))))
    return out


def check_command():
    ok_all = True
    t0 = time.time()

    def line(tag, ok, msg):
        nonlocal ok_all
        ok_all &= ok
        print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)
    for k, e in check_background_rn(MUT).items():
        line("S1R background (sympy, closed form of the RN-SV source)", e == 0, f"{k}: residual {e}")
    for k, e in check_bw_printed_rn(MUT).items():
        if k.startswith("DISCREPANCY"):
            print(f"DISC  S1R [BW22] printed form against the Einstein tensor: {k[len('DISCREPANCY (reported, not a failure) '):]}: {'agrees' if e == 0 else 'differs, residual ' + str(e)}", flush=True)
            continue
        line("S1R [BW22] printed source against the Einstein tensor (sympy, symbolic in m, Q)", e == 0, f"{k}: residual {e}")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)
    w = check_numerics_members(MUT)
    line("S2R float64 backgrounds of R, P0, N (A, A', A/z, low-stage series, P0 even form) against mpmath 40 digits", w < 1e-11, f"max scaled difference {w:.3e} (declared <= 1e-11)")
    w = check_horizons_members(MUT)
    line("S3R horizons: R R_+, x_h, A'(x_h); P0 q_c double zero at the throat; B(-inf) = -pi p", w < 1e-30, f"max abs difference {float(w):.3e} (declared <= 1e-30)")
    for k, e in check_bbs_symmetry(MUT).items():
        line("S1P P0 evenness and B at infinity (sympy)", e == 0, f"{k}: {e}")
    for k, e in check_electric(MUT).items():
        line("S10 electric Maxwell field on the perturbed metric (sympy)", e == 0, f"{k}: residual {e}")
    for mid, (w, d, mn) in check_contours(MUT).items():
        if mid == "P0_q0.82" and w != 0:
            print(f"DISC  S11 throat contour: {mid}: {w} zero(s) of A inside the upper half disk of radius {d:g} (min |A| on the boundary {mn:.4f}): the shooting count of the declared run is not valid", flush=True)
            continue
        line("S11 throat contour: no zero of A inside the upper half disk bounded by [-d, d] and the arc", w == 0, f"{mid}: radius {d:g}, zeros inside {w}, min |A| on the boundary {mn:.4f}")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)
    res, D = B.derive_master(MUT)
    for k, e in res.items():
        line("S4R linearized equations (bounce.derive_master, generic A, R, phi0, Lambda(R))", e == 0, f"{k}: {e if e != 0 else 0}")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)
    for mv, qv in (("1", "3/5"), ("2", "37/20"), ("3/10", "1/4"), ("0", "3/2")):
        w = family_coeffs_generic_rn(D, mv, qv, MUT)
        line(f"S4R family coefficients vs generic derived equation (mpmath 30 digits, R m = {mv}, Q = {qv})", w < 1e-25, f"max abs difference {float(w):.3e} (declared <= 1e-25)")
    for mv, qv in (("1", "3/5"), ("2", "37/20"), ("3/10", "1/4"), ("0", "3/2")):
        w = check_vhat_rn(mv, qv, MUT)
        line(f"S4R class Vhat against A Ut + R_x*x*/R of the delta R = 0 gauge (R m = {mv}, Q = {qv})", w < 1e-11, f"max relative difference {w:.3e} (declared <= 1e-11)")
    # the #223 checks that carry over unchanged (bbs at any p): S1 background and printed equations are symbolic in (m, q); rerun the generic S1, S8
    for k, e in B.check_background_symbolic(MUT).items():
        if k.startswith("BBS"):
            line("S1 [bounce.py] BBS closed forms, symbolic in (m, q), hence valid at p <= 0", e == 0, f"{k}: residual {e}")
    for mv, qv in ((1.0, "1"), (2.0, "3/2")):
        w = B.check_vhat_vs_bk(D, "bbs", mv, qv, MUT)
        line(f"S8 [bounce.py] Vhat of u = Y/x against the delta R = 0 gauge, BBS m = {mv}, q = {qv} (p < 0)", w < 1e-25, f"max abs difference {float(w):.3e} (declared <= 1e-25)")
        w = B.family_coeffs_generic(D, "bbs", (int(mv), 1), qv, MUT)
        line(f"S5 [bounce.py] family coefficients against the generic equation, BBS m = {mv}, q = {qv} (p < 0)", w < 1e-25, f"max abs difference {float(w):.3e} (declared <= 1e-25)")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)
    return ok_all


# ------------------------------------------------------------------------------------------------ planted
def parse_223(mid):
    """row of the report table of record in bounce_output.txt: (W main list, W low list, Sturm)"""
    for ln in open(OUTPUT_223):
        if ln.startswith(mid + " "):
            parts = ln.split("|")
            cols = [p.strip() for p in parts]
            Wmain = [float(s) for s in cols[2].split(";") if s.strip() not in ("none", "")]
            low = []
            rest = cols[3:]
            if rest and rest[0].startswith("low"):
                low = [float(s) for s in rest[0].replace("low", "").split(";")]
                rest = rest[1:]
            st = rest[1]
            return Wmain, low, (None if st == "-" else int(st))
    raise KeyError(mid)


PLANTED = {}


def planted_case(name):
    """returns (ok, message)"""
    if name == "PL6":
        return planted_pl6()
    if name.startswith("PL1_"):
        res = name.split("_")[1]
        spec = _ms_orig("S_m1")
        stage = "low" if name.endswith("_low") else "main"
        res = "R2" if name.endswith("_low") else res
        o = B.count_member(spec, res, stage=stage)
        Wm, Wl, st = parse_223("S_m1")
        exp = Wl if stage == "low" else Wm
        tol = 1e-5 if stage == "low" else {"R1": 1e-6, "R2": 2e-9}[res]
        got = [r["W"] for r in o["roots"]]
        ok = len(got) == len(exp) and all(abs(a - b) / b <= tol for a, b in zip(got, exp))
        if stage == "main":
            ok &= (o["sturm"] == st)
        return ok, f"{name}: S_m1 {res} {stage}: roots {got} expected {exp} (bounce_output.txt), Sturm {o['sturm']} expected {st}, tolerance {tol:g}"
    if name.startswith("PL2_"):
        _, mtxt, res = name.split("_")
        mval = float(mtxt[1:])
        stored = "S_m%g" % mval
        o = B.count_member(member_spec("R_m%g_Q0" % mval), res)
        Wm, Wl, st = parse_223(stored)
        tol = {"R1": 1e-6, "R2": 2e-9}[res]
        got = [r["W"] for r in o["roots"]]
        ok = len(got) == len(Wm) and all(abs(a - b) / b <= tol for a, b in zip(got, Wm))
        if st is not None and mval != 1.0:
            ok &= o["sturm"] == st
        return ok, f"{name}: R (Q = 0) m = {mval:g} {res}: roots {got} expected {Wm} from S_m{mval:g} (bounce_output.txt), tolerance {tol:g}, Sturm {o['sturm']} (stored {st})"
    if name.startswith("PL3_"):
        res = name.split("_")[1]
        o = B.count_member(member_spec("P0_q0"), res)
        Wm, _, _ = parse_223("S_m0")
        tol = {"R1": 1e-6, "R2": 2e-9}[res]
        got = [r["W"] for r in o["roots"]]
        ok = len(got) == 1 and abs(got[0] - Wm[0]) / Wm[0] <= tol
        return ok, f"{name}: horizonless P0 class at q = 0 (Ellis) {res}: roots {got} expected {Wm} (S_m0), tolerance {tol:g}, kind {o['kind']}"
    if name.startswith("PL4_"):
        res = name.split("_")[1]
        o = B.count_member(_ms_orig("B1_q0.5"), res)
        Wm, _, st = parse_223("B1_q0.5")
        tol = {"R1": 1e-6, "R2": 2e-9}[res]
        got = [r["W"] for r in o["roots"]]
        ok = len(got) == len(Wm) and all(abs(a - b) / b <= tol for a, b in zip(got, Wm)) and o["sturm"] == st
        return ok, f"{name}: B1_q0.5 through the dispatcher {res}: roots {got} expected {Wm}, Sturm {o['sturm']} expected {st}, tolerance {tol:g}"
    raise ValueError(name)


def planted_pl6():
    if True:
        got = {}
        for p in (-0.02, 0.02):
            o = B.count_member(member_spec("N_m1_p%+g" % p if p > 0 else nid(1, p)), "R1")
            got[p] = [r["W"] for r in o["roots"]] + [("sturm", o["sturm"])]
        a, b = got[-0.02], got[0.02]
        ra = [x for x in a if not isinstance(x, tuple)]; rb = [x for x in b if not isinstance(x, tuple)]
        ok = len(ra) == len(rb) and all(abs(x - y) / y <= 5e-2 for x, y in zip(ra, rb))
        return ok, f"PL6: continuity in p at m = 1, R1: p = -0.02: {a}; p = +0.02: {b}; declared: same count, |dW|/W <= 5e-2"


PLANTED_DEFAULT = ["PL1_R1", "PL1_R2", "PL1_low", "PL2_m0_R1", "PL2_m0.3_R1", "PL2_m0.4_R1", "PL2_m1_R1", "PL2_m0_R2", "PL3_R1", "PL3_R2", "PL4_R1", "PL6"]


def planted_command(cases):
    ok_all = True
    for c in cases or PLANTED_DEFAULT:
        t0 = time.time()
        ok, msg = planted_case(c)
        ok_all &= ok
        print(("PASS  " if ok else "FAIL  ") + msg + f"; {time.time() - t0:.0f} s", flush=True)
    return ok_all


SPEC_C = dict(N=1201, X0=6.0, kX=15.0, tol_nothroat=1e-4, tol_throat=2e-2)      # amendment A1: finer, smaller boxes (declared after S-A, S-B failed by resolution)


def spectralx_command(d):
    """S6x (amendment A1): the spectral check of `bounce.spectral_command` with the grid S-C: N = 1201, box X = max(6, 15/W_min). Same pass rule
    (same number of positive real eigenvalues, no complex eigenvalue with Re > 1e-3, rates within tol of the shooting)"""
    B.SPEC["S-C"] = SPEC_C
    ok_all = True
    rows = B.load_results(d)
    for mid in sorted(rows, key=lambda s_: member_ids().index(s_) if s_ in member_ids() else 0):
        o = rows[mid].get("R2") or rows[mid].get("R1")
        spec = member_spec(mid)
        ref = [r["W"] for r in o["roots"]]
        form, ev, X, bg = B.spectral_member(spec, "S-C", min(ref) if ref else 0.3)
        realpos = [e.real for e in ev if abs(e.imag) < 1e-6 * abs(e)]
        cplx = [e for e in ev if abs(e.imag) >= 1e-6 * abs(e) and e.real > 1e-3]
        cplx_txt = "".join(f" {e.real:.8f}{e.imag:+.8f}i" for e in cplx if e.imag > 0)
        tol = SPEC_C["tol_throat" if B.has_throat(bg) else "tol_nothroat"]
        ok = len(realpos) == len(ref) and not cplx and all(abs(math.sqrt(a) - b) / b <= tol for a, b in zip(sorted(realpos), sorted(ref)))
        ok_all &= ok
        rel = [abs(math.sqrt(a) - b) / b for a, b in zip(sorted(realpos), sorted(ref))]
        print(("PASS  " if ok else "FAIL  ") + f"S6x spectral S-C ({form}-form, X = {X:.0f}, N = {SPEC_C['N']}) {mid}: positive real eigenvalues {len(realpos)} "
              f"(shooting {len(ref)}), complex with Re > 1e-3: {len(cplx)}{(' (lambda,' + cplx_txt + ' and conjugates)') if cplx else ''}, W = {[round(math.sqrt(a), 9) for a in sorted(realpos)]}, "
              f"|dW|/W = {['%.2e' % r for r in rel]} (declared <= {tol:g})", flush=True)
    return ok_all


# ------------------------------------------------------------------------------------------------ jobs, reports
def jobs_command():
    ok = []
    for mid in member_ids():
        sp = member_spec(mid)
        try:
            bg = B.Bg(sp["fam"], sp["m"], sp["q"], "R2", False)
        except Exception:
            continue
        if bg.xh is not None and bg.xh < X_H_MIN:
            continue
        ok.append(mid)
    for res, stage in (("R2", "main"), ("R1", "main"), ("R2", "low"), ("R1", "low")):
        for mid in ok:
            print(mid, res, stage)


def controls_command(basedir=None, only=None):
    ok_all = True
    me = os.path.abspath(__file__)
    CTL = [
        ("rn_A", ["check"], "S1R"), ("gen_T00", ["check"], "S1R"), ("rn_L", ["check"], "S1R"), ("rn_V", ["check"], "S1R"), ("rn_Ap", ["check"], "S2R"), ("rn_xh", ["check"], "S3R"),
        ("rn_RL", ["check"], "S4R"), ("family_ned", ["check"], "S4R"), ("sym_printed", ["check"], "S1P"), ("bbs_B0", ["check"], "S1P"), ("elec_T", ["check"], "S10"), ("arc_big", ["check"], "S11"),
    ]
    for m, args, target in CTL:
        if only and m not in only:
            continue
        r = subprocess.run([sys.executable, me] + args + ["--mutate=" + m], capture_output=True, text=True)
        txt = r.stdout + r.stderr
        fired = r.returncode == 1 and any(target in l and l.startswith("FAIL") for l in txt.splitlines())
        print(("fires   " if fired else "SILENT  ") + f"--mutate={m} (target {target}): exit {r.returncode}; " + "; ".join(l[:150] for l in txt.splitlines() if l.startswith("FAIL"))[:260], flush=True)
        ok_all &= fired
    CNT = [("ned_off", "R_m1_Q0.6"), ("ned_off", "P0_q0.7"), ("ned_off", nid(1, -0.1)), ("rn_RL_Q", "R_m1_Q0.6")]
    for m, mid in CNT:
        if only and m not in only:
            continue
        r = subprocess.run([sys.executable, me, "count", mid, "--res=R1", "--mutate=" + m], capture_output=True, text=True)
        o = json.loads(r.stdout[r.stdout.index("{"):])
        fn = (basedir or "") + "/%s_R2.json" % mid
        base = json.load(open(fn))
        good, rel = B.agree_resolutions(o, base)
        fired = not good
        print(("fires   " if fired else "SILENT  ") + f"--mutate={m} on {mid}: n_roots {o['n_roots']} against {base['n_roots']}; max |dW|/W = {rel:.3e} (declared agreement <= {B.ROOT_AGREE:g})", flush=True)
        ok_all &= fired
    for m, kind in (("sturm_sign", "sturm"), ("spec_sign", "spectral")):
        if only and m not in only:
            continue
        mid = "R_m1_Q0.6"
        if kind == "sturm":
            r = subprocess.run([sys.executable, me, "count", mid, "--res=R1", "--mutate=" + m], capture_output=True, text=True)
            o = json.loads(r.stdout[r.stdout.index("{"):])
            fired = o["n_roots"] != o["sturm"]
            print(("fires   " if fired else "SILENT  ") + f"--mutate={m} on {mid}: shooting n_roots {o['n_roots']}, Sturm {o['sturm']}", flush=True)
        else:
            import tempfile
            tmp = tempfile.mkdtemp(prefix="nm_i238_ctl_")
            for res in ("R2",):
                json.dump(json.load(open((basedir or "") + "/%s_R2.json" % mid)), open(tmp + "/%s_R2.json" % mid, "w"))
            r = subprocess.run([sys.executable, me, "spectral", tmp, "--mutate=" + m], capture_output=True, text=True)
            txt = r.stdout + r.stderr
            fired = r.returncode == 1 and any("S6 spectral" in l and l.startswith("FAIL") for l in txt.splitlines())
            print(("fires   " if fired else "SILENT  ") + f"--mutate={m} on {mid}: exit {r.returncode}; " + "; ".join(l[:150] for l in txt.splitlines() if l.startswith("FAIL"))[:260], flush=True)
        ok_all &= fired
    return ok_all


def controls223_command(basedir):
    only = "eps,throat_wall,rmax,scan_range,sturm_sign,spec_sign,hz_start,ned_off,rmax_low"
    r = subprocess.run([sys.executable, HERE + "/bounce.py", "controls", "--base=" + basedir, "--only=" + only], capture_output=True, text=True)
    print(r.stdout, end="")
    print(r.stderr, end="")
    return r.returncode == 0


def direct_command(mid, wlo, whi, n):
    """independent of the throat arc and of the spectral grid: for a symmetric member (A even, throat in the static region) the solutions regular at x = 0 are even (Y = 1 + c x^2)
    and odd (Y = x^3 ...); integrate each outward along the real axis from x0 = 1e-3 to the match point and take the Wronskian with the solution that decays at infinity
    (`bounce.right_solution`, shared). Roots of that mismatch on a grid of n points in [wlo, whi] by sign change and Brent; R1 settings."""
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    sp = member_spec(mid)
    bg = B.Bg(sp["fam"], sp["m"], sp["q"], "R1", sp["at_throat"])
    if bg.kind != "twoend":
        raise SystemExit("direct: throat members only")
    rm = 1.0
    x0 = 1e-3

    def D0(W):
        A0 = bg.A(0.0); App = (bg.Ap(1e-4) - bg.Ap(-1e-4)) / 2e-4
        return 1.0 - 2.0 / A0 - bg.ned * bg.RL(0.0) / A0 + W * W / A0**2 - App / A0

    def f(r, s_, W):
        Y, Yr = s_; A = bg.A(r); Ap = bg.Ap(r); R2 = r * r + 1
        return [Yr, (2 / r - Ap / A) * Yr + (1 / R2**2 - Ap / (A * r * R2) - 2 / (A * R2) - bg.ned * bg.RL(r) / A + W * W / A**2) * Y]

    def mism(W, par):
        if par == "even":
            c = -D0(W) / 2.0; Y = 1 + c * x0**2; Yr = 2 * c * x0
        else:
            Y = x0**3; Yr = 3 * x0**2
        sol = solve_ivp(f, [x0, rm], [Y, Yr], args=(W,), method="DOP853", rtol=1e-12, atol=1e-30)
        Y, Yr = sol.y[:, -1]; nrm = math.hypot(Y, Yr); Y /= nrm; Yr /= nrm
        _, Yr_, Yrx_, _ = B.right_solution(bg, W, rm)
        return Y * Yrx_ - Yr * bg.A(rm) * Yr_
    Ws = np.exp(np.linspace(math.log(wlo), math.log(whi), n))
    for par in ("even", "odd"):
        D = [mism(W, par) for W in Ws]
        roots = [brentq(lambda w: mism(w, par), Ws[i], Ws[i + 1], xtol=1e-12) for i in range(n - 1) if np.sign(D[i]) != np.sign(D[i + 1])]
        print(f"direct (real axis, no arc, R1) {mid} {par}: W in [{wlo:g}, {whi:g}], {n} points: roots {['%.9f' % r for r in roots]}", flush=True)
    return True


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT.update(a.split("=", 1)[1].split(","))
    opts = {a.split("=")[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    pos = [a for a in argv if not a.startswith("--")]
    cmd = pos[0] if pos else ""
    if cmd == "members":
        sys.exit(0 if members_command() else 1)
    if cmd == "check":
        sys.exit(0 if check_command() else 1)
    if cmd == "planted":
        sys.exit(0 if planted_command(pos[1:]) else 1)
    if cmd == "count":
        o = B.count_member(member_spec(pos[1]), opts.get("--res", "R2"), float(opts.get("--wlo", B.W_LO)), float(opts.get("--whi", B.W_HI)),
                           int(opts["--nW"]) if "--nW" in opts else None, opts.get("--stage", "main"))
        o["id"] = pos[1]
        s = json.dumps(o, indent=1)
        if "--out" in opts:
            open(opts["--out"], "w").write(s)
        print(s)
        sys.exit(0)
    if cmd == "jobs":
        jobs_command()
        sys.exit(0)
    if cmd == "report":
        sys.exit(0 if B.report_command(pos[1], opts.get("--complex")) else 1)
    if cmd == "spectral":
        sys.exit(0 if B.spectral_command(pos[1]) else 1)
    if cmd == "direct":
        sys.exit(0 if direct_command(pos[1], float(pos[2]), float(pos[3]), int(pos[4])) else 1)
    if cmd == "spectralx":
        sys.exit(0 if spectralx_command(pos[1]) else 1)
    if cmd == "complex":
        sys.exit(0 if B.complex_command(pos[1:], out=opts.get("--out")) else 1)
    if cmd == "controls":
        sys.exit(0 if controls_command(opts.get("--base"), opts["--only"].split(",") if "--only" in opts else None) else 1)
    if cmd == "controls223":
        sys.exit(0 if controls223_command(opts["--base"]) else 1)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
