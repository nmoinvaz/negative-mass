#!/usr/bin/env python3
"""Sector bound on the leading eigenvalue of T1 for the tanh profile (#95).

For every eigenvalue mu of S^-1 M in the sector J_z = m (so every eigenvalue of T1 there, up to sign), with
S = sigma.grad, M = tau_1/2, tau_1 = -f'(r) cos(theta):

    |mu| <= beta(m) = min( 1/(sqrt(3) v_c), A / (4 (|m| - 1/2)) ),   A = max_r r |f'(r)|,

the second term for |m| >= 3/2. The proof is in tanh_sector_bound.md. This script checks its identities in sympy, encloses
A by interval arithmetic, recomputes v_c by quadrature, checks the planted extremal of the Hardy step, reads every stored
leading |mu| v_c from the three output files of #75, #96, #120 and #125 and compares it with beta, and finds m0 for the
four lines.

    python notes/warp/tanh_sector_bound.py                    exit 0 iff every check passes
    python notes/warp/tanh_sector_bound.py --mutate=<name>    one broken input or proof step, exit 1
    python notes/warp/tanh_sector_bound.py --controls         every mutation, exit 0 iff each fails as predicted

Mutations: half shift sin8 vc m0down bump dropdata Acoarse gprime.
"""
import argparse
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv, mp
from scipy import integrate

HERE = Path(__file__).resolve().parent
SIGMAS = (2, 4, 8, 16)
LINES = {2: 0.0830, 4: 0.0969, 8: 0.1045, 16: 0.1128}
M_LAST = 20.5
SQRT3_INV = 1 / math.sqrt(3)
FILES = {
    "main": "tanh_spectrum_output.txt",
    "thin": "tanh_spectrum_thin_output.txt",
    "highm120": "tanh_spectrum_check_high_m_output.txt",
    "highm125": "tanh_spectrum_highm_output.txt",
}
EXPECT_ROWS = {"main": 22, "thin": 22, "highm120": 20, "highm125": 8}
EXPECT_DISTINCT = {2: 21, 4: 21, 8: 11, 16: 11}

MUTATIONS = {
    "half": ["data_2", "data_4", "data_8", "data_16"],
    "shift": ["hardy_planted_1.5", "hardy_planted_2.5", "hardy_planted_10.5", "hardy_planted_-1.5",
              "m0_2", "m0_4", "m0_8", "m0_16"],
    "sin8": ["sym_trig", "pointwise_2", "pointwise_4", "pointwise_8", "pointwise_16", "data_2", "data_4"],
    "vc": ["vc_2", "vc_4", "vc_8", "vc_16"],
    "m0down": ["m0_2", "m0_4", "m0_8", "m0_16"],
    "bump": ["data_2"],
    "dropdata": ["parse_counts"],
    "Acoarse": ["cert_A_2", "cert_A_4", "cert_A_8", "cert_A_16"],
    "gprime": ["sym_dsech2", "cert_A_2", "cert_A_4", "cert_A_8", "cert_A_16"],
}

MUT = None
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    return bool(ok)


def dsech_coef():
    return 2 if MUT == "gprime" else -2


def sc_const():
    return 1 / 8 if MUT == "sin8" else 1 / 4


def hardy_ell(m):
    """The centrifugal number: the smaller |orbital number| of the two components in the sector m."""
    return abs(m) + 0.5 if MUT == "shift" else abs(m) - 0.5


# ---------------------------------------------------------------------------------------------------------------------
# sympy identities
# ---------------------------------------------------------------------------------------------------------------------
def part_sym():
    print("== sym: the identities of the proof, checked symbolically")
    r, sg, R = sp.symbols("r sigma R", positive=True)
    f = (sp.tanh(sg * (r + R)) - sp.tanh(sg * (r - R))) / (2 * sp.tanh(sg * R))
    fp = sg * (sp.sech(sg * (r + R)) ** 2 - sp.sech(sg * (r - R)) ** 2) / (2 * sp.tanh(sg * R))
    d = sp.simplify((sp.diff(f, r) - fp).rewrite(sp.exp))
    check("sym_derivative", d == 0, f"f' - sigma (sech^2 sigma(r+R) - sech^2 sigma(r-R)) / (2 tanh sigma R) simplifies to {d}")

    xs = sp.symbols("x", real=True)
    tanh_exp = (sp.exp(2 * xs) - 1) / (sp.exp(2 * xs) + 1)
    d = sp.simplify((sp.diff(sp.sech(xs) ** 2, xs) - dsech_coef() * sp.sech(xs) ** 2 * tanh_exp).rewrite(sp.exp))
    check("sym_dsech2", d == 0, f"d/dx sech^2 x + 2 sech^2 x (e^2x - 1)/(e^2x + 1) simplifies to {d}, the form in the interval derivative")

    a, b, c = sp.symbols("a b c", real=True)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    sxi = a * sx + b * sy + c * sz
    d = sp.simplify(sxi.H * sxi - (a**2 + b**2 + c**2) * sp.eye(2))
    check("sym_pauli", d == sp.zeros(2, 2), "(sigma.xi)^dagger (sigma.xi) - |xi|^2 I = 0, so |S psi|_2 = |grad psi|_2 by Plancherel")

    x, y, z = sp.symbols("x y z", real=True)
    u1 = sp.Function("u1")(x, y, z)
    u2 = sp.Function("u2")(x, y, z)
    psi = sp.Matrix([u1, u2])

    def S(p):
        return sx * p.diff(x) + sy * p.diff(y) + sz * p.diff(z)

    def Jz(p):
        return -sp.I * (x * p.diff(y) - y * p.diff(x)) + sz * p / 2

    d = sp.simplify(Jz(S(psi)) - S(Jz(psi)))
    check("sym_jz_commutes", d == sp.zeros(2, 1), "J_z (sigma.grad psi) - sigma.grad (J_z psi) = 0 on a generic spinor")

    phi, m, l1, l2 = sp.symbols("phi m l1 l2", real=True)
    e1 = sp.exp(sp.I * l1 * phi)
    e2 = sp.exp(sp.I * l2 * phi)
    jz1 = sp.simplify((-sp.I * sp.diff(e1, phi) + e1 / 2) / e1)
    jz2 = sp.simplify((-sp.I * sp.diff(e2, phi) - e2 / 2) / e2)
    s1 = sp.solve(sp.Eq(jz1, m), l1)
    s2 = sp.solve(sp.Eq(jz2, m), l2)
    check("sym_orbital", s1 == [m - sp.Rational(1, 2)] and s2 == [m + sp.Rational(1, 2)],
          f"J_z = m puts orbital number {s1[0]} on the upper and {s2[0]} on the lower component")

    xa, xb, ya, yb, X, Y = sp.symbols("xa xb ya yb X Y", real=True)
    A_ = xa + sp.I * ya
    B_ = xb + sp.I * yb

    def ab2(w):
        return sp.expand(w * sp.conjugate(w))

    lhs = (X**2 + Y**2) * (ab2(A_) + ab2(B_)) - ab2(X * B_ - Y * A_)
    rhs = ab2(X * A_ + Y * B_)
    check("sym_lagrange", sp.expand(lhs - rhs) == 0, "(x^2+y^2)(|a|^2+|b|^2) - |x b - y a|^2 = |x a + y b|^2 for complex a, b")

    th = sp.symbols("theta", real=True)
    cst = sp.Rational(1, 8) if MUT == "sin8" else sp.Rational(1, 4)
    ident = sp.simplify(cst - sp.sin(th) ** 2 * sp.cos(th) ** 2 - sp.cos(2 * th) ** 2 / 4)
    at_q = sp.simplify((sp.sin(th) ** 2 * sp.cos(th) ** 2).subs(th, sp.pi / 4))
    check("sym_trig", ident == 0 and at_q == cst,
          f"{cst} - sin^2 cos^2 - cos^2(2 theta)/4 simplifies to {ident}, and sin^2 cos^2 at pi/4 is {at_q}")

    rs, ts = sp.symbols("r theta", positive=True)
    fpf = sp.Function("fp")(rs)
    tau1 = -fpf * sp.cos(ts)
    rho = rs * sp.sin(ts)
    d = sp.simplify(tau1**2 * rho**2 - fpf**2 * rs**2 * sp.cos(ts) ** 2 * sp.sin(ts) ** 2)
    check("sym_tau_rho", d == 0, "tau_1^2 rho^2 = f'^2 r^2 cos^2 sin^2 with tau_1 = -f' cos theta, rho = r sin theta")


# ---------------------------------------------------------------------------------------------------------------------
# A = max r |f'|, by interval arithmetic
# ---------------------------------------------------------------------------------------------------------------------
iv.dps = 25
mp.dps = 30


def endpoint(x):
    return mp.mpf(x._mpi_[0])


def sech2_iv(x):
    return 4 / (iv.exp(x) + iv.exp(-x)) ** 2


def dsech2_iv(x):
    e2 = iv.exp(2 * x)
    return dsech_coef() * sech2_iv(x) * (e2 - 1) / (e2 + 1)


def tanhR_iv(sig):
    s = iv.mpf(sig)
    return (iv.exp(2 * s) - 1) / (iv.exp(2 * s) + 1)


def g_iv(rI, sig):
    s = iv.mpf(sig)
    fp = s * (sech2_iv(s * (rI + 1)) - sech2_iv(s * (rI - 1))) / (2 * tanhR_iv(sig))
    return rI * (-fp)


def gp_iv(rI, sig):
    s = iv.mpf(sig)
    t = 2 * tanhR_iv(sig)
    fp = s * (sech2_iv(s * (rI + 1)) - sech2_iv(s * (rI - 1))) / t
    fpp = s * s * (dsech2_iv(s * (rI + 1)) - dsech2_iv(s * (rI - 1))) / t
    return -fp - rI * fpp


def enclose_A(sig, reltol, rmax=6.0, max_nodes=5000):
    """Branch and bound with the mean-value form g(I) in g(c) + g'(I) (I - c): returns (A_lo, A_hi) with
    A_lo <= max r|f'| <= A_hi on [0, rmax]. A box ends when its value width is below reltol times the best lower bound."""
    stack = [(mp.mpf(0), mp.mpf(rmax))]
    best_lo = mp.mpf(0)
    terminal_hi = mp.mpf(0)
    nodes = 0
    while stack:
        a, b = stack.pop()
        nodes += 1
        if nodes > max_nodes:
            return best_lo, mp.inf, nodes
        mid = (a + b) / 2
        c = iv.mpf(mid)
        gc = g_iv(c, sig)
        lo_m = endpoint(gc.a)
        if lo_m > best_lo:
            best_lo = lo_m
        I = iv.mpf([a, b])
        G = gc + gp_iv(I, sig) * (I - c)
        hi_g = endpoint(G.b)
        if hi_g < best_lo:
            continue
        if hi_g - endpoint(G.a) < reltol * best_lo or b - a < mp.mpf(10) ** -14:
            if hi_g > terminal_hi:
                terminal_hi = hi_g
            continue
        stack.append((a, mid))
        stack.append((mid, b))
    return best_lo, terminal_hi, nodes


def tail_bound(sig, rmax=6.0):
    """Upper bound of r |f'| for r >= rmax: 2 sigma r e^(-2 sigma (r - 1)) / tanh(sigma), decreasing past 1/(2 sigma)."""
    s = iv.mpf(sig)
    return endpoint((2 * s * rmax * iv.exp(-2 * s * (rmax - 1)) / tanhR_iv(sig)).b)


def fp_np(r, sig):
    s = float(sig)
    return s * (1 / np.cosh(s * (r + 1)) ** 2 - 1 / np.cosh(s * (r - 1)) ** 2) / (2 * math.tanh(s))


def part_A():
    print("== cert_A: A = max r |f'(r)| enclosed by interval branch and bound (mpmath.iv, 25 digits, mean-value form)")
    out = {}
    tol = 0.25 if MUT == "Acoarse" else 1e-8
    rg = np.linspace(0.0, 4.0, 400001)
    for sig in SIGMAS:
        lo, hi, nodes = enclose_A(sig, tol)
        gv = rg * np.abs(fp_np(rg, sig))
        gmax = float(np.max(gv))
        r_at = float(rg[int(np.argmax(gv))])
        tail = tail_bound(sig)
        rel = float((hi - lo) / lo)
        ok = rel <= 1e-6 and gmax <= float(hi) and gmax >= float(lo) * (1 - rel) and tail < lo
        check(f"cert_A_{sig}", ok,
              f"A in [{mp.nstr(lo, 12)}, {mp.nstr(hi, 12)}], relative width {rel:.1e} ({nodes} boxes), grid max {gmax:.9f} at r = {r_at:.4f}, "
              f"tail r > 6 below {mp.nstr(tail, 3)}")
        out[sig] = (lo, hi)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# v_c by two quadratures
# ---------------------------------------------------------------------------------------------------------------------
def vc_mp(sig):
    s = mp.mpf(sig)

    def mfp(r):
        return s * (mp.sech(s * (r - 1)) ** 2 - mp.sech(s * (r + 1)) ** 2) / (2 * mp.tanh(s))

    pts = sorted({0.0, 0.5, 1 - 3 / sig, 1 - 1 / sig, 1.0, 1 + 1 / sig, 1 + 3 / sig, 2.0, 4.0, 12.0})
    pts = [mp.mpf(p) for p in pts if p >= 0]
    I3 = mp.quad(lambda r: mfp(r) ** 3 * r**2, pts)
    S = 3 * (mp.pi / 2) ** (mp.mpf(4) / 3)
    return 2 * mp.sqrt(S) / (mp.pi * I3) ** (mp.mpf(1) / 3)


def vc_scipy(sig):
    pts = sorted({0.5, 1 - 1 / sig, 1.0, 1 + 1 / sig, 2.0, 4.0})
    I3, _ = integrate.quad(lambda r: (-fp_np(r, sig)) ** 3 * r**2, 0, 12, points=[p for p in pts if p > 0],
                           epsabs=1e-15, epsrel=1e-13, limit=500)
    S = 3 * (math.pi / 2) ** (4 / 3)
    return 2 * math.sqrt(S) / (math.pi * I3) ** (1 / 3)


def part_vc(vc_file):
    print("== vc: v_c = 2 sqrt(S) / ||tau_1||_3 with ||tau_1||_3^3 = pi int |f'|^3 r^2 dr, S = 3 (pi/2)^(4/3), two quadratures")
    out = {}
    for sig in SIGMAS:
        a = vc_mp(sig)
        b = vc_scipy(sig)
        if MUT == "vc":
            a = a * mp.mpf("0.6")
            b = b * 0.6
        d_ab = abs(float(a) - b) / b
        d_file = abs(float(a) - vc_file[sig]) / vc_file[sig]
        check(f"vc_{sig}", d_ab <= 1e-10 and d_file <= 2e-6,
              f"mpmath {mp.nstr(a, 12)}, scipy {b:.12f} (differ {d_ab:.1e}), file {vc_file[sig]:.6f} (differ {d_file:.1e})")
        out[sig] = a
    return out


# ---------------------------------------------------------------------------------------------------------------------
# pointwise step and planted Hardy step
# ---------------------------------------------------------------------------------------------------------------------
def part_pointwise(Aenc):
    print("== pointwise: max over (r, theta) of tau_1^2 rho^2 = f'^2 r^2 cos^2 sin^2 against the claimed constant times A^2")
    c = sc_const()
    th = np.linspace(0.0, math.pi, 4001)
    cs = float(np.max((np.cos(th) * np.sin(th)) ** 2))
    rg = np.linspace(0.0, 4.0, 400001)
    for sig in SIGMAS:
        lo, hi = Aenc[sig]
        gm = float(np.max((rg * fp_np(rg, sig)) ** 2)) * cs
        up = c * float(hi) ** 2
        low = c * float(lo) ** 2 * (1 - 1e-6)
        check(f"pointwise_{sig}", low <= gm <= up,
              f"grid max {gm:.9f} in [{low:.9f}, {up:.9f}] (constant {c} times A_lo^2, A_hi^2)")


def hardy_planted(m, s=4.0, a=16.0, L=1.0):
    ell = min(abs(m - 0.5), abs(m + 0.5))
    t = np.linspace(-a - 9 * s, -a + 9 * s, 400001)
    u = np.exp(-((t + a) ** 2) / (2 * s * s))
    ut = -(t + a) / (s * s) * u
    tr = np.trapezoid
    Z0 = L * math.sqrt(math.pi)
    Z1 = math.sqrt(math.pi) / (2 * L)
    H = Z0 * tr(u**2, t)
    grad = Z0 * tr(ut**2, t) + Z1 * tr(u**2 * np.exp(2 * t), t) + ell**2 * H
    return ell, grad / H


def part_hardy():
    print("== hardy: planted extremal trial psi = (u e^{i l phi}, 0), u = exp(-(ln rho + 16)^2/32) exp(-z^2/2): "
          "grad energy over (const^2 int |psi|^2/rho^2)")
    s = 4.0
    for m in (1.5, 2.5, 10.5, -1.5):
        ell, gh = hardy_planted(m)
        const = hardy_ell(m)
        ratio = gh / const**2
        top = 1 + 1 / (2 * s * s * ell**2) + 1e-6
        check(f"hardy_planted_{m:g}", 1.0 <= ratio <= top,
              f"l = {ell:g}, const = {const:g}, ratio {ratio:.6f} in [1, {top:.6f}]")


# ---------------------------------------------------------------------------------------------------------------------
# stored data
# ---------------------------------------------------------------------------------------------------------------------
def read_lines(key):
    return (HERE / FILES[key]).read_text().splitlines()


def parse_tables():
    """Returns (data, vc_file, rows): data[(sig, m)] = list of (source, value); rows[source] = count."""
    data = {}
    vc_file = {}
    rows = {k: 0 for k in FILES}

    def add(key, sig, m, vals, drop=False):
        if drop and sig == 16 and abs(m - 10.5) < 1e-9 and key == "thin":
            return
        rows[key] += 1
        for v in vals:
            data.setdefault((sig, m), []).append((key, v))

    hdr = re.compile(r"^-- sigma R = (\d+), v_c = ([\d.]+);")
    row = re.compile(r"^\s+(\d+\.5)\s+\|.*?\|\s+(\d\.\d{8}) / (\d\.\d{8})\s+\|")
    for key in ("main", "thin"):
        sig = None
        for ln in read_lines(key):
            h = hdr.match(ln)
            if h:
                sig = int(h.group(1))
                vc_file.setdefault(sig, float(h.group(2)))
                assert abs(vc_file[sig] - float(h.group(2))) < 1e-12
                continue
            if ln.lstrip().startswith("rho(T1)"):
                sig = None
                continue
            r = row.match(ln)
            if r and sig is not None:
                add(key, sig, float(r.group(1)), [float(r.group(2)), float(r.group(3))], MUT == "dropdata")

    hdr = re.compile(r"^== sigma R = (\d+), v_c = ([\d.]+),")
    row = re.compile(r"^\s+(\d+\.5)\s+\|\s+\d+ / \d+\s+\|\s+(\d\.\d{6})\s+\|\s+(\d\.\d{6})\s+\|")
    sig = None
    for ln in read_lines("highm120"):
        h = hdr.match(ln)
        if h:
            sig = int(h.group(1))
            assert abs(vc_file[sig] - float(h.group(2))) < 1e-12
            continue
        r = row.match(ln)
        if r and sig is not None:
            add("highm120", sig, float(r.group(1)), [float(r.group(2)), float(r.group(3))])

    hdr = re.compile(r"^== sigma R = (\d+)\s*$")
    row = re.compile(r"^\s+(\d+\.5)\s+\|\s+(\d\.\d{8})\s+\|\s+(\d\.\d{8})\s+\|\s+[\d.e+-]+\s+\|\s+(\d\.\d{8})\s+\|\s+(\d\.\d{8})\s+\|")
    sig = None
    for ln in read_lines("highm125"):
        h = hdr.match(ln)
        if h:
            sig = int(h.group(1))
            continue
        r = row.match(ln)
        if r and sig is not None:
            add("highm125", sig, float(r.group(1)), [float(r.group(i)) for i in (2, 3, 4, 5)])

    if MUT == "bump":
        data[(2, M_LAST)] = [(k, v * 1.3) for k, v in data[(2, M_LAST)]]
    return data, vc_file, rows


def part_parse(data, rows):
    print("== parse: the stored leading |mu| v_c read from the output files")
    distinct = {s: sum(1 for (sg, _) in data if sg == s) for s in SIGMAS}
    ok = rows == EXPECT_ROWS and distinct == EXPECT_DISTINCT
    check("parse_counts", ok,
          f"rows {rows} (expected {EXPECT_ROWS}), distinct (sigma R, m) {distinct} (expected {EXPECT_DISTINCT})")


def beta_scale():
    return 0.5 if MUT == "half" else 1.0


def beta_vc(m, vc, A):
    """beta(m) v_c for the centrifugal term with the given A (float) and v_c, and the Frank-Loss cap."""
    cap = SQRT3_INV
    scale = beta_scale()
    if abs(m) < 1.5:
        return scale * cap
    cent = 0.5 * math.sqrt(sc_const()) * A * vc / hardy_ell(m)
    return scale * min(cap, cent)


def part_data(data, vc_file, Aenc):
    print("== data: beta(m) v_c against every stored leading |mu| v_c (max of the discretisations A and B and of every source)")
    for sig in SIGMAS:
        A_hi = float(Aenc[sig][1])
        vc = vc_file[sig]
        print(f"-- sigma R = {sig}: A <= {A_hi:.9f}, v_c = {vc:.6f}, (A/4) v_c = {A_hi * vc / 4:.6f}")
        print("   m    | sources | stored | beta v_c | stored / beta | margin beta / stored")
        worst = (1e9, None)
        ok = True
        for (sg, m) in sorted(k for k in data if k[0] == sig):
            vals = data[(sg, m)]
            stored = max(v for _, v in vals)
            b = beta_vc(m, vc, A_hi)
            margin = b / stored
            srcs = ",".join(sorted({k for k, _ in vals}))
            print(f"  {m:5.1f} | {srcs:<18} | {stored:.6f} | {b:.6f} | {stored / b:.4f} | {margin:.4f}")
            if margin <= 1:
                ok = False
            if margin < worst[0]:
                worst = (margin, m)
        check(f"data_{sig}", ok, f"smallest margin beta/stored = {worst[0]:.4f} at m = {worst[1]}")


def half_ints_above(x):
    return math.floor(x - 0.5) + 1.5


def part_m0(vc_mp_, Aenc, data):
    print("== m0: the smallest half-integer beyond which beta(m) v_c < line")
    print("  sigma R | line   | (A/4) v_c | m* = 1/2 + (A/4) v_c / line | m0   | beta(m0) v_c | beta(m0-1) v_c | stored sectors beyond 21/2")
    out = {}
    for sig in SIGMAS:
        A_hi = float(Aenc[sig][1])
        vc = float(vc_mp_[sig])
        line = LINES[sig]
        cvc = beta_scale() * 0.5 * math.sqrt(sc_const()) * A_hi * vc
        mstar = 0.5 + cvc / line
        m0 = math.floor(mstar - 0.5) + 0.5 if MUT == "m0down" else half_ints_above(mstar)
        b0 = beta_vc(m0, vc, A_hi)
        b1 = beta_vc(m0 - 1, vc, A_hi)
        ok = b0 < line <= b1
        stored_beyond = sorted(m for (s, m) in data if s == sig and m > 10.5)
        sb = f"{stored_beyond[0]:g}..{stored_beyond[-1]:g}" if stored_beyond else "none"
        print(f"  {sig:7d} | {line:.4f} | {cvc:9.6f} | {mstar:27.4f} | {m0:4.1f} | {b0:12.6f} | {b1:14.6f} | {sb}")
        check(f"m0_{sig}", ok, f"beta({m0:g}) v_c = {b0:.6f} < {line} <= beta({m0 - 1:g}) v_c = {b1:.6f}")
        out[sig] = (mstar, m0)
    print("== closure: the acceptance, m0 <= 41/2 at sigma R = 2 and 4, and the sectors left over at 8 and 16")
    for sig in (2, 4):
        m0 = out[sig][1]
        check(f"closure_{sig}", m0 <= M_LAST, f"m0 = {m0:g} against 41/2 = {M_LAST:g}")
    for sig in SIGMAS:
        m0 = out[sig][1]
        have = {m for (s, m) in data if s == sig}
        left = [m for m in np.arange(0.5, m0, 1.0) if m not in have]
        txt = ", ".join(f"{m:g}" for m in left) if left else "none"
        print(f"  sigma R = {sig}: sectors below m0 = {m0:g} with no stored value: {txt}")
    return out


# ---------------------------------------------------------------------------------------------------------------------
def run():
    import mpmath
    import scipy
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}, scipy {scipy.__version__}, sympy {sp.__version__}, "
          f"mpmath {mpmath.__version__}" + (f", mutation {MUT}" if MUT else ""))
    part_sym()
    Aenc = part_A()
    if not all(math.isfinite(float(Aenc[sig][1])) for sig in SIGMAS):
        print("== stopped: no finite enclosure of A, so the checks that use A are not run")
        return 1
    data, vc_file, rows = parse_tables()
    vcs = part_vc(vc_file)
    part_pointwise(Aenc)
    part_hardy()
    part_parse(data, rows)
    part_data(data, vc_file, Aenc)
    part_m0(vcs, Aenc, data)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"== {len(RESULTS) - len(bad)} of {len(RESULTS)} checks passed" + ("" if not bad else "; FAILED: " + " ".join(bad)))
    return 1 if bad else 0


def controls():
    print("== controls: each mutation must fail exactly the checks named")
    allok = True
    for name, want in MUTATIONS.items():
        p = subprocess.run([sys.executable, str(Path(__file__).resolve()), f"--mutate={name}"],
                           capture_output=True, text=True)
        got = [ln.split("]")[1].split(":")[0].strip() for ln in p.stdout.splitlines() if ln.startswith("  [FAIL]")]
        ok = p.returncode == 1 and sorted(got) == sorted(want)
        allok &= ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}: exit {p.returncode}, failed {' '.join(got) or '-'}; "
              f"predicted {' '.join(want)}")
    return 0 if allok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", choices=sorted(MUTATIONS))
    ap.add_argument("--controls", action="store_true")
    args = ap.parse_args()
    MUT = args.mutate
    sys.exit(controls() if args.controls else run())
