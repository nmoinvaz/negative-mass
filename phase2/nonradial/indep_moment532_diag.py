"""
#532 development diagnostic: how good is the double LU of the bordered Jacobian as a solver for the binary128 Newton step?

At a start s0 the bordered system  B dz = rhs,  B = [[M(s0), M'(s0) z], [c^H, 0]],  rhs = -(M z, c^H z - 1)  is solved
with the double LU of round(B) (as indep_moment532_quad.mixed_newton does).  Each solve's residual rhs - B dz is formed
in binary128 (the structured apply and the binary128 central difference column), and the solve is repeated on that
residual (iterative refinement).  Prints the relative residual after each refinement and the ratio of successive ones
(the contraction factor; refinement converges only if it is below 1).  With --svd the singular values of the scaled
double B are printed as well.

Usage: python indep_moment532_diag.py --N 631 --L 70 --s 0.1335j [--svd] [--refine 8] [--noequil]
"""
import argparse, time
import numpy as np
import scipy.linalg as sla
import indep_polar501 as ip
import indep_moment532 as im
import indep_moment532_quad as q

LD, CLD = q.LD, q.CLD


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=631)
    ap.add_argument('--L', type=float, default=70.0)
    ap.add_argument('--s', default='0.1335j')
    ap.add_argument('--refine', type=int, default=8)
    ap.add_argument('--svd', action='store_true')
    ap.add_argument('--noequil', action='store_true')
    ap.add_argument('--cseed', type=int, default=1)
    ap.add_argument('--bgfile', default=None)
    ap.add_argument('--scan', default=None, help='deltas d1,d2,..: sigma_min, sigma_2 of the scaled double M(s + d) for d real and imaginary, then stop')
    ap.add_argument('--sens', action='store_true', help='at s: singular triple, d sigma_min / ds and the zero shift per 1e-12 perturbation, then stop')
    a = ap.parse_args()
    t0 = time.time()
    bg = im.load_bgfile(a.bgfile) if a.bgfile else im.ExtBG(ip.load_bg(a.case))
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=2000.0, drop=(3, 5, 1))
    Qp = q.QuadProblem(P)
    n = Qp.n
    sd = complex(a.s.replace(' ', ''))
    s = CLD(sd.real + 1j * sd.imag)
    Qp.recenter(sd)
    rng = np.random.default_rng(a.cseed)
    cvec = rng.normal(size=n) + 1j * rng.normal(size=n)
    equil = not a.noequil
    if a.scan:
        _, c0, _ = None, None, None
        rs0, cs0 = ip.equilibration(Qp.dense_d(s))
        for d in [float(x) for x in a.scan.split(',')]:
            for lab, dirn in (('re', 1.0), ('im', 1j)):
                for sg in (1, -1):
                    st = sd + sg * d * dirn
                    Mt = Qp.dense_d(CLD(st.real + 1j * st.imag))
                    sv3 = sla.svdvals((rs0[:, None] * Mt) * cs0[None, :])
                    print(f"scan d = {sg * d:+.1e} {lab}: sigma_min = {sv3[-1]:.4e}, sigma_2 = {sv3[-2]:.4e}, sigma_1 = {sv3[0]:.3e}", flush=True)
        return
    Md = Qp.dense_d(s)
    rs, cs = ip.equilibration(Md) if equil else (np.ones(n), np.ones(n))
    _, sv, Vh = sla.svd((rs[:, None] * Md) * cs[None, :])
    print(f"M(s0) scaled singular values: sigma_1 = {sv[0]:.3e}, last five / sigma_1 = "
          + " ".join(f"{x / sv[0]:.2e}" for x in sv[-5:]), flush=True)
    if a.sens:
        U, sv2, Vh2 = sla.svd((rs[:, None] * Md) * cs[None, :])
        u, v = U[:, -1], Vh2[-1].conj()
        zz = cs * v
        zzq = zz.astype(CLD)
        hq = LD(1e-12)
        colq = (Qp.apply_flat(s + hq, zzq) - Qp.apply_flat(s - hq, zzq)) / (2 * hq)
        sc = rs * colq.astype(complex)
        dsig = abs(np.vdot(u, sc))
        print(f"sigma_min = {sv2[-1]:.3e}, next = {sv2[-2]:.3e}, sigma_1 = {sv2[0]:.3e}")
        print(f"|Rs M' z| = {np.linalg.norm(sc):.3e}, |u^H Rs M' z| = d sigma_min / ds = {dsig:.3e}, cos = {dsig / np.linalg.norm(sc):.3e}")
        print(f"zero shift for a scaled perturbation of 1e-12 sigma_1: {1e-12 * sv2[0] / dsig:.3e}")
        return
    z = cs * Vh[-1].conj()
    z = z / (cvec.conj() @ z)
    zq = z.astype(CLD)
    FM = Qp.apply_flat(s, zq)
    Fc = cvec.astype(CLD).conj() @ zq - 1
    hq = LD(1e-12)
    col = (Qp.apply_flat(s + hq, zq) - Qp.apply_flat(s - hq, zq)) / (2 * hq)
    print(f"|F| = {float(np.max(np.abs(FM))):.3e}  |M'z| = {float(np.max(np.abs(col))):.3e}  |z| = {float(np.max(np.abs(zq))):.3e}", flush=True)
    B = np.zeros((n + 1, n + 1), dtype=complex)
    B[:n, :n] = Md
    B[:n, n] = col.astype(complex)
    B[n, :n] = cvec.conj()
    if equil:
        rs, cs = ip.equilibration(B)
    else:
        rs = cs = np.ones(n + 1)
    Bs = (rs[:, None] * B) * cs[None, :]
    lu = sla.lu_factor(Bs)
    print(f"LU done [{time.time() - t0:.0f}s]", flush=True)
    if a.svd:
        svB = sla.svdvals(Bs)
        print(f"scaled B singular values: sigma_1 = {svB[0]:.3e}, last five / sigma_1 = "
              + " ".join(f"{x / svB[0]:.2e}" for x in svB[-5:]) + f"  kappa = {svB[0] / svB[-1]:.2e} [{time.time() - t0:.0f}s]", flush=True)
    rhs = np.concatenate([FM, [Fc]])
    f = float(np.max(np.abs(rhs)))
    cq = cvec.astype(CLD)

    def Bq(dz):
        out = np.empty(n + 1, dtype=CLD)
        out[:n] = Qp.apply_flat(s, dz[:n]) + col * dz[n]
        out[n] = cq.conj() @ dz[:n]
        return out

    def solve(v):
        """B^-1 v by the double LU, v scaled by the residual size before it is rounded to double"""
        d = cs * sla.lu_solve(lu, rs * (v / LD(f)).astype(complex))
        return d.astype(CLD) * LD(f)

    dz = solve(-rhs)
    for k in range(a.refine + 1):
        r = -rhs - Bq(dz)
        rel = float(np.max(np.abs(r))) / f
        print(f"refine {k}: |ds| = {float(abs(dz[n])):.3e}  relative linear residual = {rel:.3e}  [{time.time() - t0:.0f}s]", flush=True)
        dz = dz + solve(r)


if __name__ == '__main__':
    main()
