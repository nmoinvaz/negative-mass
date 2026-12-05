"""#555: the #554 star with the gravitational wave closed by a reflecting wall, and its open S from the same pass.

The star-side columns (three regular interior solutions, two decaying scalar columns, two Zerilli wave columns) are those of
realaxis554_star.Star.scatter, rebuilt here so that the accumulated triangular factor of the inward integration is kept.  With
it the wave column of any wall (Z = 0 or Z' = 0 at r = R_w, i.e. cc, cs proportional to (Zs, -Zc) or (Zs', -Zc') there) is
propagated from r_far to r_m without a second integration.  The closed problem has an eigenfrequency where the 7 x 6 matrix
[Yint (3), scalars (2), wall column (1)] loses rank; its smallest singular value mu is the mismatch.  No determinant and no
complex root finder are formed.

wall_pass(st, sigma, walls) returns S (the open scattering amplitude, identical to st.scatter) and mu, fw per wall.
Mutations are those of realaxis554_star (passed to Star) plus the `tau` of count555_run (applied there).
"""
import numpy as np

import realaxis554_star as rs

# (R_w, 'D' | 'N'): Z = 0 or Z' = 0 at r = R_w.  R_w <= 1400 < 1500 = the smallest Zerilli start radius.
WALLS = ((400.0, 'D'), (530.0, 'N'), (700.0, 'D'), (950.0, 'N'), (1300.0, 'D'))


def zerilli_chain(st, sigma, radii):
    """((Zc, Zc'), (Zs, Zs')) at each radius of `radii` from one inward integration from the series radius.

    Same recipe as Star.zerilli_out (series start at max(1500, 90 / sigma), Gauss panels of width <= 2), with the radii as
    panel edges, so one pass serves every wall.  Checked against st.zerilli_out in count555_check.py (ZR)."""
    M, lam = st.M, (st.ell - 1) * (st.ell + 2) / 2.0
    s = (-1j if st.mut == 'outgoing' else 1j) * sigma
    rZ = max(1500.0, 90.0 / sigma)
    g, gu = st._series(s, M, lam, rZ)
    f = 1 - 2 * M / rZ
    rs_ = rZ + 2 * M * np.log(rZ - 2 * M)
    ph = np.exp(-s * rs_)
    Z = ph * g
    Zp = ph * (-(gu) / rZ**2 - s / f * g)
    pts = sorted(set(float(r) for r in radii)) + [rZ]
    edges = [pts[0]]
    at = {pts[0]: 0}
    for a, b in zip(pts[:-1], pts[1:]):
        n = int(np.ceil((b - a) / 2.0))
        edges.extend(np.linspace(a, b, n + 1)[1:])
        at[b] = len(edges) - 1
    edges = np.array(edges)
    h = np.diff(edges)
    r = edges[:-1, None] + h[:, None] * st.gx[None, :]
    Vv = st._V(r, M, lam)
    f = 1 - 2 * M / r
    T = np.zeros(r.shape + (2, 2))
    T[..., 0, 1] = 1.0
    T[..., 1, 0] = (-sigma**2 + Vv) / f**2
    T[..., 1, 1] = -(2 * M / r**2) / f
    Phi = rs.propagators(T, h, st.gx, st.gw, st.GA)
    Y = np.array([[Z.real, Z.imag], [Zp.real, Zp.imag]])
    want = {v: k for k, v in at.items()}
    out = {}
    for k in range(len(h) - 1, -1, -1):
        Y = np.linalg.solve(Phi[k], Y)
        if k in want:
            out[want[k]] = ((Y[0, 0], Y[1, 0]), (-Y[0, 1], -Y[1, 1]))
    return out


def wall_vector(chain, R, kind, mut=None):
    """(a, b) with Z = a Zc + b Zs = 0 (D) or Z' = 0 (N) at r = R."""
    (Zc, Zcp), (Zs, Zsp) = chain[float(R)]
    if kind == 'D':
        a, b = Zs, -Zc
    else:
        a, b = Zsp, -Zcp
    n = np.hypot(a, b)
    return a / n, b / n


def wall_pass(st, sigma, walls=WALLS):
    """Open S and the closed mismatch of every wall at one sigma (one interior pass, one exterior pass)."""
    # interior: three regular solutions, orthonormalised per panel
    Y, _ = np.linalg.qr(st.regular_start(sigma))
    Pint = st._prop(sigma, st._edges_int)
    for k in range(len(Pint)):
        Y, _ = np.linalg.qr(Pint[k] @ Y)
    Yint = Y
    rf = st.rfar
    ch = zerilli_chain(st, sigma, [rf] + [R for R, _ in walls])
    (Zc, Zcp), (Zs, Zsp) = ch[float(rf)]
    gc = st.gw_vector(sigma, rf, Zc, Zcp)
    gs = st.gw_vector(sigma, rf, Zs, Zsp)
    w = st.w
    kp = np.sqrt(1 - (w - sigma) ** 2)
    kq = np.sqrt(1 - (w + sigma) ** 2)
    if st.mut == 'kappa':
        kp, kq = -kp, -kq
    A, B, u, F2 = st.bgx(np.array([rf]))
    u = u[0]
    c1p, c2p = rs.bgm.tail_coef(st.M, kp, st.ell, 'true2')
    c1q, c2q = rs.bgm.tail_coef(st.M, kq, st.ell, 'true2')
    rho_p = -kp + c1p / rf + c2p / rf**2
    rho_q = -kq + c1q / rf + c2q / rf**2
    sa = np.zeros(7); sa[3] = 1.0; sa[4] = rho_p - u
    sb = np.zeros(7); sb[5] = 1.0; sb[6] = rho_q - u
    gnorm = np.linalg.norm(np.stack([gc, gs], axis=1), axis=0)
    sc = np.array([np.linalg.norm(sb), np.linalg.norm(sa), gnorm[0], gnorm[1]])
    Yx = np.stack([sb, sa, gc, gs], axis=1) / sc
    Pext = st._prop(sigma, st._edges_ext)
    Rgg = np.eye(2)
    for k in range(len(Pext) - 1, -1, -1):
        Yx = np.linalg.solve(Pext[k], Yx)
        Q, R = np.linalg.qr(Yx)
        Yx = Q
        Rgg = R[2:, 2:] @ Rgg
    # open S, as Star.scatter
    Mx = np.hstack([Yint, Yx])
    rsc = np.abs(Mx).max(axis=1)
    _, sv, Vt = np.linalg.svd(Mx / rsc[:, None])
    c_q = Vt[-1][3:]
    cc, cs_ = np.linalg.solve(Rgg, c_q[2:]) / sc[2:]
    if st.mut == 'swap':
        cs_ = -cs_
    S = (cc + 1j * cs_) / (cc - 1j * cs_)
    # closed: the wall column is a combination of the two propagated wave columns
    mu = np.empty(len(walls))
    fw = np.empty(len(walls))
    for i, (R, kind) in enumerate(walls):
        a, b = wall_vector(ch, R, kind)
        vw = Yx[:, 2:4] @ (Rgg @ (sc[2:] * np.array([a, b])))
        vw = vw / np.linalg.norm(vw)
        Mw = np.hstack([Yint, Yx[:, :2], vw[:, None]])
        rw = np.abs(Mw).max(axis=1)
        _, svw, Vtw = np.linalg.svd(Mw / rw[:, None])
        mu[i] = svw[-1]
        fw[i] = Vtw[-1][5] ** 2
    return dict(S=S, mu=mu, fw=fw, sv_open=sv[-1] / sv[0])
