#!/usr/bin/env python3
"""Independent checks for notes/warp/review_fl_gaps.md, issue #92.  Shares no code with fl_gaps.py.

Written from FL21 section 2 and FL22 remark 4 / section 2 (arXiv sources read first), not from the note.

    review_fl_gaps_check.py                 every check, then every control (exit 1 on any failure or silent control)
    review_fl_gaps_check.py --no-controls   checks only
    review_fl_gaps_check.py --mutate=NAME   one control: its target check must fail (exit 1)
    review_fl_gaps_check.py --only=a,b      selected checks, no controls

Checks
  clifford   gamma matrices for d = 3, 4, 5 (Hermitian, anticommuting)           [planted, before any use]
  exp3       exponent bookkeeping of the d = 3 duality proof, exact fractions     [G1 steps 1-3]
  adjoint    int<phi, Gamma*(G psi)> = int<G^+(Gamma*phi), psi>, complex G       [G1 step 2]
  pointwise  FL22 (penrose), (comp1), (comp2) at random (psi, grad psi), d=3,4,5 [Prop 7, steps 1,2,5]
  step5      the collection of terms in step 5 with (comp3), symbolic in d         [Prop 7, step 5]
  contbounds the pointwise bounds on the coefficients in the continuity estimate  [G2 part 2]
  gradfLd    int |grad f|^3 diverges for T4-type psi, f = |psi|_eps^(-2/(d-1))     [G2, the gap itself]
  grid       Prop 7, (S3) and (comp3) on smooth psi by a Cartesian trapezoid sum, d=3,4,5  [G2 part 1]
"""
import os
import subprocess
import sys
from fractions import Fraction
from functools import reduce

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import sympy as sp

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate", "")

# control name -> (what it breaks, target check)
CONTROLS = {
    "gamma_bad": ("gamma_1 -> gamma_1 + 0.3 i gamma_2", "clifford"),
    "hls_half": ("1/s = 1/r + 1/2 in place of 1/r + 1/3", "exp3"),
    "adjoint_drop": ("chi := G (Gamma*phi) in place of G^+ (Gamma*phi)", "adjoint"),
    "comp1coef": ("2d(d-1) -> 2d(d-2) in (comp1)", "pointwise"),
    "comp3cross": ("cross coefficient 2/(d-1) -> 2/d in (comp3)", "step5"),
    "bnd_eps": ("claims |B(psi)| <= eps^((d-3)/(d-1)) in place of s^((d-3)/(d-1))", "contbounds"),
    "gradf_flat": ("b_j = 0, so psi is smooth at the origin", "gradfLd"),
    "prop7coef": ("d -> d + 0.1 in the bracket of Prop 7", "grid"),
    "dropcut": ("drops the sum over j != k of ... d_j chi in (S3)", "grid"),
}
if MUT and MUT not in CONTROLS:
    sys.exit(f"unknown mutation {MUT}")

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ------------------------------------------------------------------------------------------------ gamma matrices
S1 = np.array([[0, 1], [1, 0]], complex)
S2 = np.array([[0, -1j], [1j, 0]], complex)
S3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(L):
    return reduce(np.kron, L)


def gammas(d):
    nu = d // 2
    G = []
    for k in range(nu):
        for s in (S1, S2):
            G.append(kron([S3] * k + [s] + [I2] * (nu - k - 1)))
    if d % 2 == 1:
        G.append(kron([S3] * nu))
    G = np.array(G)
    if MUT == "gamma_bad":
        G[0] = G[0] + 0.3j * G[1]
    return G


def clifford_defect(G):
    d, N = G.shape[0], G.shape[1]
    herm = max(np.abs(g - g.conj().T).max() for g in G)
    anti = max(np.abs(G[j] @ G[k] + G[k] @ G[j] - 2 * (j == k) * np.eye(N)).max() for j in range(d) for k in range(d))
    return herm, anti


def sec_clifford():
    print("\n== clifford: Hermitian, anticommuting gamma matrices for d = 3, 4, 5 ==")
    out = []
    for d in (3, 4, 5):
        h, a = clifford_defect(gammas(d))
        out.append((d, gammas(d).shape[1], h, a))
    check("clifford", all(h < 1e-14 and a < 1e-14 for _, _, h, a in out),
          "; ".join(f"d={d} N={N} herm {h:.1e} clifford {a:.1e}" for d, N, h, a in out))


# ------------------------------------------------------------------------------------------------ exponents
def exp_ok(dim, r, gain):
    """The exponent identities of the duality proof in R^dim for p = 2 dim/(dim-1) (dim = 3: p = 3), at one r.
    HLS for Gamma* (kernel |x|^-(dim-1)): L^q -> L^t, 1/t = 1/q - 1/dim, 1 < q < dim. 1/s = 1/r + gain, gain = 1/dim."""
    d_ = Fraction(dim)
    inv_s = 1 / r + gain
    s = 1 / inv_s
    if not (1 < s < d_) or not (r > 1):
        return False
    rp, sp_ = r / (r - 1), s / (s - 1)  # dual exponents r', s'
    ok = 1 < rp < d_
    ok &= 1 / r == 1 / s - 1 / d_                     # Gamma*: L^s -> L^r (first term)
    ok &= 1 / sp_ == 1 / rp - 1 / d_                  # Gamma*: L^{r'} -> L^{s'} (second term)
    ok &= 1 / d_ + 1 / sp_ == 1 / rp                  # Holder: |G||Gamma*phi| in L^{r'}, G in L^dim
    ok &= (1 / r + 1 / d_) == 1 / s                   # Holder: |F||psi| in L^s, psi in L^p, F in L^r  (p = dim here only for dim = 3)
    return ok


def sec_exp3():
    print("\n== exp3: exponent bookkeeping of the duality proof, p = 3 (d = 3) and p = 2d/(d-1) (d = 4..12), exact fractions ==")
    bad = []
    n = 0
    for k in range(13, 400):
        r = Fraction(k, 8)  # 13/8 ... 49.9: 3/2 < r < infinity
        n += 1
        if not exp_ok(3, r, Fraction(1, 2) if MUT == "hls_half" else Fraction(1, 3)):
            bad.append(r)
    one3 = Fraction(1, 3)
    fixed = (Fraction(2, 3) == one3 + one3                 # |A||psi| in L^{3/2}
             and 1 / Fraction(3, 2) - one3 == one3         # Gamma*: L^{3/2} -> L^3
             and one3 + one3 == 1 / Fraction(3, 2)         # Holder: chi in L^{3/2} from G in L^3, Gamma*phi in L^3
             and Fraction(2, 3) * 3 == 2                   # bilinear HLS: 2/3 + 2/3 + lambda/n = 2, lambda/n = 2/3
             and Fraction(1, 2) == one3 + Fraction(1, 6))  # r = 6: g in L^2
    # general d: start at p = 2d/(d-1). One stage with psi in L^p, G in L^d, kernel |x|^-(d-1): admissible r satisfy
    # d/(d-1) < r < inf and s <= p with 1/s = 1/r + 1/d, i.e. r <= dp/(d-p) when p < d. Take the largest r, repeat.
    gen_bad = []
    stages = {}
    for dim in range(3, 13):
        D = Fraction(dim)
        gain = Fraction(1, 2) if MUT == "hls_half" else 1 / D
        pcur = 2 * D / (D - 1)
        q = 1 / (1 / D + 1 / pcur)                          # |A||psi| in L^q; Gamma*: L^q -> L^p
        ok = (1 < q < D and 1 / pcur == 1 / q - gain
              and 2 / q + (D - 1) / D == 2                  # bilinear HLS, lambda = d-1, n = d
              and 1 / D + (D - 2) / (2 * D) == Fraction(1, 2))  # psi in L^{2d/(d-2)} and A in L^d: g in L^2
        n_st = 0
        while pcur < D and ok:
            n_st += 1
            rmax = D * pcur / (D - pcur)
            for r in (D / (D - 1) + Fraction(1, 7), rmax / 2 + D / (2 * (D - 1)), rmax):
                s = 1 / (1 / r + gain)
                rp, sp_ = r / (r - 1), s / (s - 1) if s != 1 else None
                ok &= (1 < s <= pcur and s < D and sp_ is not None and 1 < rp < D and 1 / sp_ == 1 / rp - 1 / D
                       and 1 / D + 1 / sp_ == 1 / rp and 1 / r == 1 / s - 1 / D
                       and 1 < pcur / (pcur - 1) < D)            # HLS on L^{p'} for the Lambda-bound of chi
            pcur = rmax
            if n_st > 20:
                ok = False
        stages[dim] = n_st
        if not ok:
            gen_bad.append(dim)
    check("exp3", not bad and fixed and not gen_bad,
          f"d=3: {n} values r in (3/2, 50), violations {len(bad)}; fixed exponents (3/2, 3, 6, 2) ok: {fixed}; d = 3..12: failing d {gen_bad}, "
          f"stages of the iteration p -> dp/(d-p) from 2d/(d-1) to p >= d: {stages}")


# ------------------------------------------------------------------------------------------------ adjoint
def sec_adjoint():
    print("\n== adjoint: int <phi, Gamma*(G psi)> = int <G^+(Gamma*phi), psi>, G complex 2x2 ==")
    rng = np.random.default_rng(92)
    n = 60
    X = rng.normal(size=(n, 3))
    W = rng.uniform(0.5, 1.5, n)
    cx = lambda *sh: rng.normal(size=sh) + 1j * rng.normal(size=sh)
    phi, psi, Gm = cx(n, 2), cx(n, 2), cx(n, 2, 2)
    pauli = np.array([S1, S2, S3])
    Gam = np.zeros((n, n, 2, 2), complex)
    for i in range(n):
        for j in range(n):
            if i != j:
                z = X[i] - X[j]
                Gam[i, j] = (1j / (4 * np.pi)) * np.einsum("a,aij->ij", z, pauli) / np.linalg.norm(z) ** 3
    Gpsi = np.einsum("jab,jb->ja", Gm, psi)
    conv = lambda f: np.einsum("ijab,jb,j->ia", Gam, f, W)          # (Gamma * f)(x_i)
    lhs = np.sum(W * np.einsum("ia,ia->i", phi.conj(), conv(Gpsi)))
    Gphi = conv(phi)
    Gm_used = Gm if MUT == "adjoint_drop" else np.conj(np.transpose(Gm, (0, 2, 1)))
    chi = np.einsum("jab,jb->ja", Gm_used, Gphi)
    rhs = np.sum(W * np.einsum("ia,ia->i", chi.conj(), psi))
    # Hermitian G: both forms agree, so the difference only shows for complex G
    Gh = Gm + np.conj(np.transpose(Gm, (0, 2, 1)))
    lh = np.sum(W * np.einsum("ia,ia->i", phi.conj(), conv(np.einsum("jab,jb->ja", Gh, psi))))
    rh = np.sum(W * np.einsum("ia,ia->i", np.einsum("jab,jb->ja", Gh, Gphi).conj(), psi))
    d_gen, d_herm = abs(lhs - rhs) / abs(lhs), abs(lh - rh) / abs(lh)
    check("adjoint", d_gen < 1e-13 and d_herm < 1e-13, f"general G: {d_gen:.1e}; Hermitian G: {d_herm:.1e}; |lhs| = {abs(lhs):.3f}")


# ------------------------------------------------------------------------------------------------ pointwise
def pointwise_defect(d, rng, trials=300):
    G = gammas(d)
    N = G.shape[1]
    beta = (d - 2) / (d - 1)
    worst = 0.0
    c1 = 2 * d * (d - 2) if MUT == "comp1coef" else 2 * d * (d - 1)
    for _ in range(trials):
        psi = rng.normal(size=N) + 1j * rng.normal(size=N)
        psi *= 10 ** rng.uniform(-1.5, 1.0)
        P = rng.normal(size=(d, N)) + 1j * rng.normal(size=(d, N))      # P[j] = d_j psi
        eps = 10 ** rng.uniform(-1.5, 0.3)
        s = np.sqrt(np.vdot(psi, psi).real + eps**2)
        ds = np.array([np.vdot(psi, P[j]).real for j in range(d)]) / s   # grad s
        dsb2 = beta**2 * s ** (-2 / (d - 1)) * np.dot(ds, ds)             # |grad s^beta|^2
        # left side: sum_j |(-i d_j - (1/d) gamma_j gamma.(-i grad)) phi|^2 s^2, phi = psi s^(-d/(d-1))
        dphi = s ** (-d / (d - 1)) * P - (d / (d - 1)) * s ** (-d / (d - 1) - 1) * np.outer(ds, psi)
        Dphi = sum(G[k] @ (-1j * dphi[k]) for k in range(d))
        lhs = sum(np.linalg.norm(-1j * dphi[j] - G[j] @ Dphi / d) ** 2 for j in range(d)) * s**2
        # right side from (comp1) and (comp2)
        gP = sum(G[k] @ P[k] for k in range(d))
        gdspsi = sum(ds[k] * (G[k] @ psi) for k in range(d))
        t = np.vdot(psi, psi).real / s**2
        comp1 = s ** (-2 / (d - 1)) * np.sum(np.abs(P) ** 2) + dsb2 * ((d / (d - 2)) ** 2 * t - c1 / (d - 2) ** 2)
        comp2 = (s ** (-2 / (d - 1)) * np.linalg.norm(gP) ** 2 + (d / (d - 2)) ** 2 * dsb2 * t
                 - (2 * d / (d - 1)) * s ** (-2 / (d - 1) - 1) * np.vdot(gdspsi, gP).real)
        rhs = comp1 - comp2 / d
        worst = max(worst, abs(lhs - rhs) / (abs(lhs) + abs(rhs) + 1e-300))
    return worst


def sec_pointwise():
    print("\n== pointwise: (penrose) with (comp1) and (comp2) at random (psi, grad psi), d = 3, 4, 5 ==")
    rng = np.random.default_rng(1992)
    res = {d: pointwise_defect(d, rng) for d in (3, 4, 5)}
    check("pointwise", all(v < 1e-12 for v in res.values()), "worst relative defect " + ", ".join(f"d={d}: {v:.1e}" for d, v in res.items()))


# ------------------------------------------------------------------------------------------------ step 5, symbolic
def sec_step5():
    print("\n== step5: collection of terms in step 5 using (comp3), symbolic in d ==")
    d = sp.symbols("d", positive=True)
    Y, Za, Zb, C = sp.symbols("Y Za Zb C")      # int s^-2/(d-1)|gamma.grad psi|^2, int|grad s^b|^2, same times |psi|^2/s^2, cross integral
    cross = 2 / d if MUT == "comp3cross" else 2 / (d - 1)
    X = 2 * (d - 1) / (d - 2) ** 2 * Za + Y - cross * C                               # (comp3)
    lhs = X + (d / (d - 2)) ** 2 * Zb - 2 * d * (d - 1) / (d - 2) ** 2 * Za \
        - Y / d - (d / (d - 2)) ** 2 * Zb / d + 2 / (d - 1) * C                       # integrated (comp1) - (1/d)(comp2)
    rhs = (d - 1) / d * Y - (d - 1) / (d - 2) ** 2 * (2 * (d - 1) * Za - d * Zb)       # Proposition 7
    diff = sp.simplify(lhs - rhs)
    check("step5", diff == 0, f"lhs - rhs = {diff}")


# ------------------------------------------------------------------------------------------------ continuity bounds
def sec_contbounds():
    print("\n== contbounds: pointwise bounds on the coefficients of the continuity estimate ==")
    rng = np.random.default_rng(792)
    worst = {k: 0.0 for k in ("t1", "t2", "t3", "t4", "t5")}
    for d in (3, 4, 5):
        G = gammas(d)
        N = G.shape[1]
        beta = (d - 2) / (d - 1)
        for _ in range(4000):
            psi = (rng.normal(size=N) + 1j * rng.normal(size=N)) * 10 ** rng.uniform(-3, 3)
            P = rng.normal(size=(d, N)) + 1j * rng.normal(size=(d, N))
            eps = 10 ** rng.uniform(-2, 0)
            s = np.sqrt(np.vdot(psi, psi).real + eps**2)
            ds = np.array([np.vdot(psi, P[j]).real for j in range(d)]) / s
            p2 = np.sum(np.abs(P) ** 2)
            gP = sum(G[k] @ P[k] for k in range(d))
            gdspsi = sum(ds[k] * (G[k] @ psi) for k in range(d))
            e = -2 / (d - 1)
            # the four quadratic terms, each against C eps^e |grad psi|^2 with the constants of the hand proof
            worst["t1"] = max(worst["t1"], s**e * p2 / (eps**e * p2))
            worst["t2"] = max(worst["t2"], beta**2 * s**e * np.dot(ds, ds) / (beta**2 * eps**e * p2))
            worst["t3"] = max(worst["t3"], s**e * np.linalg.norm(gP) ** 2 / (d * eps**e * p2))
            worst["t4"] = max(worst["t4"], s ** (e - 1) * abs(np.vdot(gdspsi, gP).real) / (np.sqrt(d) * eps**e * p2))
            # the cut-off term: for each j, |s^e sum_{k != j} Re<gamma_j psi, gamma_k d_k psi>| <= sqrt(d-1) s^((d-3)/(d-1)) |grad psi|
            Bj = max(abs(s**e * sum(np.vdot(G[j] @ psi, G[k] @ P[k]).real for k in range(d) if k != j)) for j in range(d))
            bound = eps ** ((d - 3) / (d - 1)) if MUT == "bnd_eps" else s ** ((d - 3) / (d - 1))
            worst["t5"] = max(worst["t5"], Bj / (np.sqrt(d - 1) * bound * np.sqrt(p2)))
    check("contbounds", all(v <= 1 + 1e-12 for v in worst.values()),
          "largest ratio of term to claimed bound over 12000 samples: " + ", ".join(f"{k} {v:.3f}" for k, v in worst.items()))


# ------------------------------------------------------------------------------------------------ grad f not in L^d
def sec_gradf():
    print("\n== gradfLd: int |grad f|^3 over shells diverges like ln(1/s) for psi = w(r)(a + xhat.b), f = |psi|_eps^-1 ==")
    # sphere rule
    x, w = np.polynomial.legendre.leggauss(40)
    ph = 2 * np.pi * (np.arange(64) + 0.5) / 64
    C, PH = np.meshgrid(x, ph, indexing="ij")
    st = np.sqrt(1 - C * C)
    om = np.stack([st * np.cos(PH), st * np.sin(PH), C], -1).reshape(-1, 3)
    Wt = (w[:, None] * np.full(64, 2 * np.pi / 64)[None, :]).reshape(-1)
    rng = np.random.default_rng(7474)           # the seed of the note's T4, read as data
    a = rng.normal(size=2) + 1j * rng.normal(size=2)
    b = 0.8 * (rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2)))
    if MUT == "gradf_flat":
        b = 0 * b
    sig = np.array([S1, S2, S3])
    phi0 = np.array([0.6, 0.8j])
    b_ext = np.array([1j * sig[j] @ phi0 for j in range(3)])   # planted: psi_0 = (1 + i sigma.omega) phi_0, |psi_0|^2 = 2

    def shell(aa, bb, eps, lo, hi, w_of_r=True):
        """int_{lo<r<hi} |grad f|^3 dx for psi = (1+r^2)^(-3/2)(aa + xhat.bb); exact gradient of psi."""
        tg, wg = np.polynomial.legendre.leggauss(24)
        t = (np.log(lo) + np.log(hi)) / 2 + (np.log(hi) - np.log(lo)) / 2 * tg
        wt = (np.log(hi) - np.log(lo)) / 2 * wg
        tot = 0.0
        for ti, wi in zip(t, wt):
            r = np.exp(ti)
            wr = (1 + r * r) ** -1.5
            dwr = -3 * r * (1 + r * r) ** -2.5
            B = om @ bb                              # (n, 2) = xhat.b
            psi = wr * (aa[None, :] + B)
            # d_k psi = w' xhat_k (a + B) + w (b_k - xhat_k B)/r
            dpsi = (dwr * om.T[:, :, None] * (aa[None, None, :] + B[None, :, :])
                    + wr * (bb[:, None, :] - om.T[:, :, None] * B[None, :, :]) / r)       # (3, n, 2)
            s = np.sqrt(np.sum(np.abs(psi) ** 2, 1) + eps**2)
            ds = np.einsum("na,kna->kn", psi.conj(), dpsi).real / s                       # grad s
            gf = -ds / s**2                                                               # f = 1/s
            tot += wi * r**3 * np.sum(Wt * np.sum(gf**2, 0) ** 1.5)
        return tot

    eps = 0.5
    dec = [shell(a, b, eps, 10.0 ** -(i + 1), 10.0 ** -i) for i in (1, 2, 3, 4, 5)]
    coef = dec[-1] / np.log(10)
    # planted truth: |psi_0| constant on the sphere, so the leading part of grad f vanishes, although grad psi is not in L^3
    dec_ext = [shell(phi0, b_ext, eps, 10.0 ** -(i + 1), 10.0 ** -i) for i in (3, 4, 5)]
    # its gradient at the shell is O(1), so the decade integrals shrink like 10^(-3 i) (the volume): no log divergence
    ok_ext = dec_ext[2] < 1e-3 * dec_ext[0] + 1e-30 and dec_ext[2] < 1e-12
    ok = (abs(dec[-1] / dec[-2] - 1) < 1e-3 and coef > 0.05 and ok_ext)
    check("gradfLd", ok,
          "decades 10^-2..10^-6 of int|grad f|^3: " + ", ".join(f"{v:.5f}" for v in dec)
          + f"; log coefficient {coef:.4f} per unit ln(1/s); planted |psi_0| = const: " + ", ".join(f"{v:.1e}" for v in dec_ext))


# ------------------------------------------------------------------------------------------------ grid test
def sec_grid():
    print("\n== grid: Prop 7, (S3) and (comp3) on smooth psi = exp(-|x|^2)(a + x.b), Cartesian trapezoid sum, d = 3, 4, 5 ==")
    cfg = {3: (0.2, 5.0), 4: (0.25, 4.5), 5: (0.4, 4.4)}
    eps = 0.7
    results = []
    for d, (h, L) in cfg.items():
        G = gammas(d)
        N = G.shape[1]
        beta = (d - 2) / (d - 1)
        rng = np.random.default_rng(100 + d)
        cxs = lambda *sh: rng.normal(size=sh) + 1j * rng.normal(size=sh)
        a, b = 0.7 * cxs(N), 0.5 * cxs(d, N)
        x0 = rng.normal(size=d) * 0.4
        wchi = 1.5
        ax = np.arange(-L, L + h / 2, h)
        n1 = len(ax)
        hfd = 1e-3

        def psi_of(X):
            return np.exp(-np.sum(X * X, 1))[:, None] * (a[None, :] + X @ b)

        def dpsi_of(X):
            E = np.exp(-np.sum(X * X, 1))
            lin = a[None, :] + X @ b
            return E[None, :, None] * (-2 * X.T[:, :, None] * lin[None, :, :] + b[:, None, :])        # (d, n, N)

        def s_of(ps):
            return np.sqrt(np.sum(np.abs(ps) ** 2, 1) + eps**2)

        fd = lambda f0, fp, fm, fp2, fm2: (-fp2 + 8 * fp - 8 * fm + fm2) / (12 * hfd)
        acc = dict(lhs7=0.0, rhs7=0.0, S3l=0.0, S3r=0.0, C3l=0.0, C3r=0.0, norm=0.0)
        dbracket = d + 0.1 if MUT == "prop7coef" else d
        def slabs():
            for i0 in range(n1):                                      # one slab of the first coordinate at a time
                grids = np.meshgrid(*([ax] * (d - 1)), indexing="ij")
                Xs_ = np.stack([np.full(grids[0].size, ax[i0])] + [g.ravel() for g in grids], 1)
                for c0 in range(0, len(Xs_), 60000):
                    yield Xs_[c0:c0 + 60000]

        for X in slabs():
            ps = psi_of(X)
            s = s_of(ps)
            dps = dpsi_of(X)                                          # (d, n, N)
            # derivatives of phi = psi s^(-d/(d-1)) and s^beta by 4th order differences of the exact functions
            dphi = np.empty((d,) + ps.shape, complex)
            dsb = np.empty((d, len(s)))
            for j in range(d):
                ev = {}
                for m in (-2, -1, 1, 2):
                    Xs = X.copy()
                    Xs[:, j] += m * hfd
                    p_ = psi_of(Xs)
                    s_ = s_of(p_)
                    ev[m] = (p_ * (s_ ** (-d / (d - 1)))[:, None], s_**beta)
                dphi[j] = fd(None, ev[1][0], ev[-1][0], ev[2][0], ev[-2][0])
                dsb[j] = fd(None, ev[1][1], ev[-1][1], ev[2][1], ev[-2][1])
            Dphi = sum(G[k] @ (-1j * dphi[k]).T for k in range(d)).T          # (n, N)
            pen = sum(np.sum(np.abs(-1j * dphi[j] - (Dphi @ G[j].T) / d) ** 2, 1) for j in range(d)) * s**2
            gP = sum(dps[k] @ G[k].T for k in range(d))                       # gamma.grad psi, (n, N)
            gP2 = np.sum(np.abs(gP) ** 2, 1)
            sb2 = np.sum(dsb**2, 0)
            t = np.sum(np.abs(ps) ** 2, 1) / s**2
            e = -2 / (d - 1)
            gradpsi2 = np.sum(np.abs(dps) ** 2, (0, 2))
            ds = np.einsum("na,kna->kn", ps.conj(), dps).real / s            # grad s
            gdspsi = sum(ds[k][:, None] * (ps @ G[k].T) for k in range(d))   # gamma.(grad s) psi
            cross = s ** (e - 1) * np.sum((gdspsi.conj() * gP).real, 1)
            chi = np.exp(-np.sum((X - x0) ** 2, 1) / (2 * wchi**2))
            dchi = -(X - x0).T / wchi**2 * chi[None, :]                       # (d, n)
            cut = 0.0 if MUT == "dropcut" else sum(
                np.sum((s**e * np.einsum("na,na->n", (ps @ G[j].T).conj(), sum(dps[k] @ G[k].T for k in range(d) if k != j)).real) * dchi[j])
                for j in range(d))
            acc["lhs7"] += pen.sum()
            acc["rhs7"] += ((d - 1) / d * s**e * gP2 - (d - 1) / (d - 2) ** 2 * sb2 * (2 * (d - 1) - dbracket * t)).sum()
            acc["S3l"] += (s**e * gradpsi2 * chi).sum()
            acc["S3r"] += (2 * (d - 1) / (d - 2) ** 2 * sb2 * chi + s**e * gP2 * chi - 2 / (d - 1) * cross * chi).sum() + cut
            acc["C3l"] += (s**e * gradpsi2).sum()
            acc["C3r"] += (2 * (d - 1) / (d - 2) ** 2 * sb2 + s**e * gP2 - 2 / (d - 1) * cross).sum()
            acc["norm"] += np.exp(-2 * np.sum(X * X, 1)).sum()
        hd = h**d
        vals = {k: v * hd for k, v in acc.items()}
        norm_err = abs(vals["norm"] / (np.pi / 2) ** (d / 2) - 1)
        rel = lambda u, v: abs(vals[u] - vals[v]) / max(abs(vals[u]), abs(vals[v]))
        results.append((d, N, norm_err, rel("lhs7", "rhs7"), rel("S3l", "S3r"), rel("C3l", "C3r"), vals["lhs7"], vals["S3l"]))
        print(f"   d={d} N={N} h={h} L={L} grid {n1}^{d}: planted int exp(-2x^2) rel err {norm_err:.1e}; Prop7 {vals['lhs7']:.8f} vs "
              f"{vals['rhs7']:.8f}; S3 {vals['S3l']:.8f} vs {vals['S3r']:.8f}; comp3 {vals['C3l']:.8f} vs {vals['C3r']:.8f}", flush=True)
    tol = {3: 1e-7, 4: 1e-7, 5: 1e-5}
    ok = all(nerr < 1e-8 and p7 < tol[d] and s3 < tol[d] and c3 < tol[d] for d, _, nerr, p7, s3, c3, _, _ in results)
    check("grid", ok, "relative differences (Prop 7, S3, comp3): " + "; ".join(f"d={d}: {p7:.1e}, {s3:.1e}, {c3:.1e}" for d, _, _, p7, s3, c3, _, _ in results))


SECTIONS = dict(clifford=sec_clifford, exp3=sec_exp3, adjoint=sec_adjoint, pointwise=sec_pointwise, step5=sec_step5,
                contbounds=sec_contbounds, gradfLd=sec_gradf, grid=sec_grid)


def run_controls():
    ok_all = True
    for name, (what, target) in CONTROLS.items():
        p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}"], capture_output=True, text=True)
        failed = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
        fired = p.returncode == 1 and target in failed
        ok_all &= fired
        print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} ({what}): exit {p.returncode}, failed checks {failed}, target {target}", flush=True)
    return ok_all


if __name__ == "__main__":
    only = OPTS.get("only")
    if MUT:
        names = [CONTROLS[MUT][1]]
    elif only:
        names = only.split(",")
    else:
        names = list(SECTIONS)
    import platform
    print(f"# review_fl_gaps_check.py, issue #92. {platform.node()}, python {platform.python_version()}, numpy {np.__version__}, "
          f"sympy {sp.__version__}. mutation: {MUT or 'none'}")
    for n in names:
        SECTIONS[n]()
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed: {bad}")
    ctl_ok = True
    if not MUT and not only and "no-controls" not in OPTS:
        ctl_ok = run_controls()
    sys.exit(0 if (not bad and ctl_ok) else 1)
