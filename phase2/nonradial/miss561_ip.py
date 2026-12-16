"""
#501's bordered Newton at l = 2 on L2d (alpha_0 = 1.10, Im s 0.56332), README of negative-mass-raw I561-rpi5, task 2.

  --mode=plant [--mutate=grid|kappa|offp]     PD: a planted pole at s* = 2e-8 + 0.563323264 i on #501's half Gauss-Lobatto grid
  --mode=cand [--mutate=ell] [--nstart=N]     I1: the real operator from #6's L2d root at (60,541) and (70,641), N <= 6 starts per cell
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import json
import os
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L
import ell2cand560_ip as IPD
import miss561_lib as M

CID = 'L2d'
CELLS = ((50.0, 451), (60.0, 541), (70.0, 641))      # PD: all three; I1: the last two
REAL_CELLS = CELLS[1:]
A_PT = 2.0                                            # width of the planted well, r in units of the code
P_STAR = complex(2e-8, 0.563323264)                   # the planted pole: L2d's #554 Re s and sigma_T
PD_OFFS = (1e-7, 1e-9)                                # start offsets from the pole, along +Re and -Im
PD_BAR_ERR = 1e-12                                    # |s - p|
PD_BAR_LAST = 1e-12                                   # last Newton step
GRID_N = 101                                          # the mutated grid: nh = 51 nodes of the half grid
R_START = (0.0, 1e-8, -1e-8, 1e-8j, -1e-8j, 1e-9 + 1e-9j)   # offsets of the real starts from #6's root
BAR_LAST = IPD.BAR_LAST
MOVE = IPD.MOVE
BAR_RE_RANGE = 10.0                                   # Re s range under a tenth of Re s


def kq_of(s, w, flip=False):
    """#501's q-channel decay constant"""
    k = np.sqrt(1 - (w - 1j * s) ** 2 + 0j)
    k = -k if k.real < 0 else k
    return -k if flip else k


def make_planted(ip, w, N, L_, mut=None):
    """Radial s-wave of  psi'' + 2 psi'/r = (kq(s)^2 + V) psi,  V = -lam (lam + 1) sech^2(r/a)/a^2, as the two fields
    (psi, chi = psi'/r) on #501's half grid, the Yukawa Robin row at node 0 in place of chi's equation, the other five fields of the
    7 unknowns the identity.  u = r psi = sinh(r/a)/cosh(r/a)^lam is the odd bound state with kappa = (lam - 1)/a, so with
    lam = 1 + kq(p) a the matrix has a zero at s = p whose exact location is a property of the problem, not of the grid.
    solve() sees only nh, mut and assemble, as with the real operator."""
    lam = 1 + kq_of(P_STAR, w) * A_PT
    x, De = ip.cheb_half(N)

    class Planted(ip.Problem):
        def __init__(self):
            self.nh, self.mut, self.N, self.L = len(x), None, N, L_
            self.r, self.D = L_ * x, De / L_
            self.lam, self.flip = lam, mut == 'kappa'

        def assemble(self, s):
            nh, r, Lc = self.nh, self.r, self.L
            k = kq_of(s, w, self.flip)
            V = -self.lam * (self.lam + 1) / A_PT ** 2 / np.cosh(r / A_PT) ** 2
            Mx = np.eye(7 * nh, dtype=complex)
            Mx[:2 * nh, :2 * nh] = 0
            Mx[0:nh, 0:nh] = self.D
            Mx[0:nh, nh:2 * nh] = -np.diag(r)
            Mx[nh:2 * nh, nh:2 * nh] = self.D + np.diag(3.0 / r)
            Mx[nh:2 * nh, 0:nh] = -np.diag((k * k + V) / r)
            Mx[nh, :] = 0
            Mx[nh, 0] = -(-k - 1.0 / Lc)
            Mx[nh, nh] = Lc
            return Mx

    return Planted()


def plant(a):
    mut = a.get('mutate')
    if mut not in (None, 'grid', 'kappa', 'offp'):
        raise SystemExit(f'unknown mutation {mut}')
    star = L.CANDS[CID][0]
    L.setenv(star)
    ip = IPD.import_ip()
    w = float(ip.load_bg('t10').par['w'])
    pdecl = P_STAR + (1e-9 if mut == 'offp' else 0)
    cells = CELLS if mut is None else CELLS[1:2]       # a mutated run needs one cell to fire
    rows, nbad = [], 0
    t0 = time.time()
    for Lc, N in cells:
        P = make_planted(ip, w, GRID_N if mut == 'grid' else N, Lc, mut)
        for d in PD_OFFS:
            for u, nm in ((1.0, '+Re'), (-1j, '-Im')):
                s0 = P_STAR + d * u
                try:
                    s, z, hist = P.solve(s0, tol=IPD.TOL, maxit=IPD.MAXIT, verbose=False)
                    last = abs(hist[-1] - hist[-2]) if len(hist) > 1 else abs(hist[0] - s0)
                    err = abs(s - pdecl)
                except (np.linalg.LinAlgError, ValueError, FloatingPointError):
                    s, last, err, hist = complex('nan+nanj'), float('inf'), float('inf'), []
                ok = bool(np.isfinite(err) and err <= PD_BAR_ERR and last <= PD_BAR_LAST)
                nbad += not ok
                rows.append(dict(L=Lc, N=P.N, d=d, dir=nm, s=L.cx(s), err=float(err), last=float(last), its=len(hist), ok=ok))
                print('PD (%g,%d) d %.0e %s err %.2e last %.1e its %d %s (%.0fs)' % (
                    Lc, P.N, d, nm, err, last, len(hist), 'ok' if ok else 'FAIL', time.time() - t0), flush=True)
    print('PD: %d of %d runs fail (mutation %s)' % (nbad, len(rows), mut), flush=True)
    return dict(mode='plant', mutate=mut, omega=w, p=L.cx(P_STAR), a=A_PT, lam=L.cx(1 + kq_of(P_STAR, w) * A_PT), kq=L.cx(kq_of(P_STAR, w)),
                rows=rows, n=len(rows), nbad=int(nbad), ok=nbad == 0), nbad == 0


def cand(a):
    mut = a.get('mutate')
    if mut not in (None, 'ell'):
        raise SystemExit(f'unknown mutation {mut}')
    star, spec, sig, wp = L.CANDS[CID]
    r1 = L.load_r1(CID)
    w554 = abs(r1['eta'])
    d6 = json.load(open(os.path.join(L.RAW, 'runs', 'D1_L2d.json')))
    z6 = complex(*d6['root']['s'])
    out = dict(mode='cand', cand=CID, mutate=mut, star=star, sigma_T=sig, eta554=r1['eta'], box=L.box(CID), z6=L.cx(z6), ends=[])
    try:
        out['pd_ok'] = bool(json.load(open(os.path.join(M.RAW, 'runs', 'PD.json')))['ok'])
    except FileNotFoundError:
        out['pd_ok'] = None
    b_stab2, msg = IPD.gate_ic()
    out['b_stab2'] = b_stab2
    t0 = time.time()
    probs = {c: IPD.make(star, *c, mut) for c in REAL_CELLS}
    nstart = int(a.get('nstart', len(R_START)))
    for cell in REAL_CELLS:
        for k, off in enumerate(R_START[:nstart]):
            s0 = z6 + off
            e = IPD.run_start(probs[cell], s0)
            z = complex(*e['s'])
            e['cell'] = list(cell)
            e['start'] = 'Z%d' % k
            e['in_box'] = bool(e['ok'] and L.in_box(CID, z))
            out['ends'].append(e)
            print('I1 %s (%g,%d) %s s0 %.4e %.12f -> s %.10e %.14f last %.1e its %d ok %s in_box %s (%.0fs)' % (
                CID, cell[0], cell[1], e['start'], s0.real, s0.imag, z.real, z.imag, e['last'], e['its'], e['ok'], e['in_box'], e['sec']),
                flush=True)
            if 'out' in a:
                L.dump(a['out'] + '.part', out)
    c = dict(starts=len(out['ends']), converged=sum(e['ok'] for e in out['ends']), in_box=sum(e['in_box'] for e in out['ends']),
             outside=sum(e['ok'] and not e['in_box'] for e in out['ends']), not_converged=sum(not e['ok'] for e in out['ends']))
    out['counts'] = c
    reasons = []
    if c['converged'] < c['starts']:
        reasons.append('%d of %d starts did not reach last step <= %g' % (c['not_converged'], c['starts'], BAR_LAST))
    if c['in_box'] < c['converged']:
        reasons.append('%d converged ends outside B' % c['outside'])
    cv = [complex(*e['s']) for e in out['ends'] if e['ok']]
    if cv:
        res = [q.real for q in cv]
        out['re_range'] = float(max(res) - min(res))
        out['re_mean'] = float(np.mean(res))
        out['spread'] = float(max(abs(q - cv[0]) for q in cv))
        out['re_diff'] = float(abs(out['re_mean'] - w554))
        if not (out['re_mean'] > 0 and out['re_range'] < out['re_mean'] / BAR_RE_RANGE):
            reasons.append('Re s range %.2e not under a tenth of Re s %.2e' % (out['re_range'], out['re_mean']))
    else:
        reasons.append('no start converged')
    if not mut:
        if cv:
            z0 = cv[0]
            em = IPD.run_start(IPD.make(star, REAL_CELLS[0][0], REAL_CELLS[0][1], 'ell'), z0)
            sm = complex(*em['s'])
            moved = (not em['ok']) or abs(sm - z0) > MOVE
            out['ell'] = dict(e=em, moved=bool(moved), shift=float(abs(sm - z0)) if em['ok'] else None)
            print('I1 ell mutation from the root: ok %s, moves %s (%s)' % (
                em['ok'], 'yes' if moved else 'NO', '%.2e' % abs(sm - z0) if em['ok'] else 'not converged'), flush=True)
            if not moved:
                reasons.append('the ell mutation does not move the root')
        else:
            reasons.append('the ell mutation was not run: no converged root')
    cls = 'FOUND' if not reasons else 'NOT FOUND' if not cv else 'FOUND-UNRESOLVED'
    out['class'], out['reasons'], out['sec'] = cls, reasons, time.time() - t0
    print('I1 %s: %s %s counts %s (mutation %s) %.0fs' % (CID, cls, '; '.join(reasons), c, mut, out['sec']), flush=True)
    return out, cls == 'FOUND'


def main():
    a = L.args()
    try:
        out, ok = {'plant': plant, 'cand': cand}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('miss561_ip %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
