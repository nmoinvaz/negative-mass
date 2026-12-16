"""
#557: the energy and flux code shared by the identity gate, the planted toy and the 21-mode measurement.

x = (u, u_t, u_r) is the 3 n-vector of complex amplitudes of the fields u(t, r) = Re(u^ e^{s t}), u_t = s u^.  The quadratic forms
e_H = x^+ E x and j_H = x^+ J x (E, J real symmetric, from energy557_current.py) give the time-averaged density and flux as
e = e_H / 2, j = j_H / 2.  For complex s = eta + i sigma the identity of the Noether pair reads  2 eta e_H + j_H' = 0  at every r,
so with E(<R) = 1/2 int_{r0}^R e_H dr and F(R) = 1/2 (j_H(R) - j_H(r0)):  2 eta E(<R) + F(R) = 0.
"""
import numpy as np
import pickle
import sympy as sp

GN = 8     # Gauss nodes per panel


class EJ:
    """E and J as arrays over r.  The pickle holds sympy matrices over x with symbols (r, a, b, P0, P1, w, eps, LAM, MU, LL)."""

    def __init__(self, path, names=None):
        d = pickle.load(open(path, 'rb'))
        self.mut, self.names = d['mut'], d.get('names')
        self.nf = len(self.names)
        self.nx = 3 * self.nf
        self.syms = d['syms']
        self.args = list(self.syms.values())
        self.keys = list(self.syms)
        ent = []
        for tag, M in (('E', d['E']), ('J', d['J'])):
            for i in range(self.nx):
                for j in range(i, self.nx):
                    if M[i, j] != 0:
                        assert sp.simplify(M[i, j] - M[j, i]) == 0
                        ent.append((tag, i, j, M[i, j]))
        self.ent = [(t, i, j) for t, i, j, _ in ent]
        self.fun = sp.lambdify(self.args, [x for *_, x in ent], 'numpy', cse=True)

    def mats(self, **val):
        """val: one value or array per symbol name; returns E, J of shape (N, nx, nx)."""
        arrs = [np.asarray(val[k], float) for k in self.keys]
        N = max(a.size for a in arrs)
        out = self.fun(*[np.broadcast_to(a.ravel(), (N,)) if a.size == 1 else a.ravel() for a in arrs])
        E = np.zeros((N, self.nx, self.nx))
        J = np.zeros((N, self.nx, self.nx))
        for (t, i, j), v in zip(self.ent, out):
            M = E if t == 'E' else J
            M[:, i, j] = v
            M[:, j, i] = v
        return E, J


def form(x, M):
    """x^+ M x for x (N, nx) complex and M (N, nx, nx) real symmetric: real."""
    return np.einsum('ni,nij,nj->n', x.conj(), M, x).real


PARTS = ('kin', 'grad', 'metric', 'cross', 'other')


def part_masks(nf, scal):
    """masks (nx, nx) of the four categories of pairs (i, j): block = i // nf (0 u, 1 u_t, 2 u_r), field = i % nf; scal: indices
    of the scalar fields.  kin: both factors u_t of scalar fields; grad: any other scalar pair; metric: both metric fields;
    cross: one of each; other: pairs of the form (u, u_t) etc. that e must not contain (asserted empty by the callers)."""
    nx = 3 * nf
    blk = np.arange(nx) // nf
    fld = np.arange(nx) % nf
    sc = np.isin(fld, scal)
    II, JJ = np.meshgrid(np.arange(nx), np.arange(nx), indexing='ij')
    s1, s2 = sc[II], sc[JJ]
    b1, b2 = blk[II], blk[JJ]
    kin = s1 & s2 & (b1 == 1) & (b2 == 1)
    grad = s1 & s2 & ~kin
    metric = ~s1 & ~s2
    cross = s1 ^ s2
    return dict(kin=kin, grad=grad, metric=metric, cross=cross)


def split(x, E, masks):
    """e_H summed over the pairs of each category: dict name -> (N,)"""
    out = {}
    for k, m in masks.items():
        out[k] = np.einsum('ni,nij,nj->n', x.conj(), E * m[None], x).real
    return out


def gauss(h_edges, n=GN):
    """nodes and weights of n-point Gauss-Legendre on each panel [edges[i], edges[i+1]]"""
    gx, gw = np.polynomial.legendre.leggauss(n)
    gx, gw = (gx + 1) / 2, gw / 2
    h = np.diff(h_edges)
    return h_edges[:-1, None] + h[:, None]*gx[None, :], h[:, None]*gw[None, :]


def cumulative(edges_pan_w, f):
    """int over panels of f at the Gauss nodes: edges_pan_w = weights (P, n), f (P, n) -> cumulative at panel ends (P + 1,)"""
    return np.concatenate([[0.0], np.cumsum(np.sum(edges_pan_w*f, axis=1))])


class Rows:
    """The Euler-Lagrange rows (P u)_I = sum c[I,J,m,n] d_t^m d_r^n u_J of energy557_current.py as numeric coefficients, so the
    residual of a harmonic mode u = Re(u^ e^{st}) can be evaluated: (P u)_I = sum c s^m u^_J^{(n)}."""

    def __init__(self, path):
        d = pickle.load(open(path, 'rb'))
        self.names, self.syms = d['names'], d['syms']
        self.keys = list(self.syms)
        self.nf = len(self.names)
        self.idx = list(d['c'])
        self.fun = sp.lambdify(list(self.syms.values()), [d['c'][k] for k in self.idx], 'numpy', cse=True)

    def residual(self, s, U, **val):
        """U = (u^, u^_r, u^_rr), each (N, nf) complex; returns (res, scale), each (N, nf): res_I = sum c s^m U_n[J],
        scale_I = sum |c s^m U_n[J]|"""
        arrs = [np.asarray(val[k], float).ravel() for k in self.keys]
        N = U[0].shape[0]
        out = self.fun(*[np.broadcast_to(a, (N,)) if a.size == 1 else a for a in arrs])
        res = np.zeros((N, self.nf), complex)
        scale = np.zeros((N, self.nf))
        for (I, J, m, n), cv in zip(self.idx, out):
            term = cv*s**m*U[n][:, J]
            res[:, I] += term
            scale[:, I] += np.abs(term)
        return res, scale
