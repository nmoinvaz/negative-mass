"""Pole, delay-sign and residue estimators for a unimodular scattering amplitude on the real axis (#554).

Time dependence exp(i sigma t). A pole p = sigma0 + i eta of S gives the delay tau = -d arg S / d sigma = 2 eta / (u^2 + eta^2) + tau_bg,
u = sigma - sigma0. eta > 0 decays, eta < 0 grows. Declarations: raw folder I554-rpi5/README.md.
"""
import numpy as np
from numpy.polynomial import polynomial as P
from scipy.optimize import least_squares

OFFS = np.array([0.0] + [s * 10.0 ** k for k in range(-9, -3) for s in (1, -1)])


def offsets(umin, umax, per_decade=8):
    n = int(np.ceil(np.log10(umax / umin) * per_decade)) + 1
    u = umin * (umax / umin) ** np.linspace(0.0, 1.0, n)
    return np.concatenate([-u[::-1], u])


def width_scale(eta):
    return max(abs(eta), 1e-6)


def model(sig, sig0, eta, c, sref, U):
    ph = P.polyval((sig - sref) / U, c)
    return np.exp(1j * ph) * (sig - (sig0 - 1j * eta)) / (sig - (sig0 + 1j * eta))


def _vp_resid(th, sig, S, deg, sref, U, w):
    p = sref + th[0] * w + 1j * th[1] * w
    x = (sig - sref) / U
    A = np.stack([x ** j for j in range(deg + 2)] + [1.0 / (sig - p)], axis=1)
    nrm = np.linalg.norm(A, axis=0)
    coef = np.linalg.lstsq(A / nrm, S, rcond=None)[0]
    r = S - (A / nrm) @ coef
    return np.concatenate([r.real, r.imag])


def vp_fit(sig, S, sref, sig_start, eta_start, deg, U, w, offs=OFFS):
    """Variable projection start: S ~ poly + C / (sigma - p). Returns the lowest-cost (sigma0, eta, B-phase poly)."""
    best = None
    for o in offs:
        for sgn in (1.0, -1.0):
            th0 = np.array([(sig_start + o - sref) / w, sgn * abs(eta_start) / w])
            try:
                r = least_squares(_vp_resid, th0, args=(sig, S, deg, sref, U, w), x_scale=1.0, xtol=1e-14, ftol=1e-14, gtol=1e-14,
                                  max_nfev=200)
            except Exception:
                continue
            if best is None or r.cost < best[0]:
                best = (r.cost, sref + r.x[0] * w, r.x[1] * w)
    return best


def fit_pole(sig, S, sref, sig_start, eta_start, deg, U, w, offs=OFFS):
    """Full unimodular fit. Starts both signs of eta from the variable-projection solution; keeps the lower cost."""
    vp = vp_fit(sig, S, sref, sig_start, eta_start, deg, U, w, offs)
    if vp is None:
        return None
    _, s0v, etav = vp
    x = (sig - sref) / U
    best = None
    for sgn in (1.0, -1.0):
        et0 = sgn * abs(etav)
        # phase polynomial from the argument of S away from the pole
        far = np.abs(sig - s0v) > 10 * max(abs(et0), 1e-12)
        ph = np.unwrap(np.angle(S[far] * (sig[far] - (s0v + 1j * et0)) / (sig[far] - (s0v - 1j * et0))))
        xs = x[far]
        c0 = P.polyfit(xs, ph, deg) if far.sum() > deg + 1 else np.zeros(deg + 1)
        th0 = np.concatenate([[(s0v - sref) / w, et0 / w], c0])

        def res(th):
            m = model(sig, sref + th[0] * w, th[1] * w, th[2:], sref, U)
            r = S - m
            return np.concatenate([r.real, r.imag])

        try:
            r = least_squares(res, th0, x_scale=1.0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        except Exception:
            continue
        if best is None or r.cost < best['cost']:
            best = dict(cost=r.cost, sig0=sref + r.x[0] * w, eta=r.x[1] * w, c=r.x[2:].copy(), sref=sref, U=U,
                        rms=np.sqrt(2 * r.cost / (2 * len(sig))))
    return best


def localize(Sfun, sig_c, eta_g, deg=2, rounds=4, offs=OFFS):
    """Move the sampling center onto the pole. Returns (center, fit, samples)."""
    w = width_scale(eta_g)
    ulo = max(0.5 * abs(eta_g), 1e-9)
    for _ in range(rounds):
        u = offsets(ulo, 300 * w)
        sig = sig_c + u
        S = Sfun(sig)
        f = fit_pole(sig, S, sig_c, sig_c, eta_g, deg, 100 * w, w, offs)
        if f is None:
            raise RuntimeError('localize: no fit')
        shift = f['sig0'] - sig_c
        sig_c = f['sig0']
        eta_g = max(abs(f['eta']), 1e-12) if abs(f['eta']) > 1e-3 * abs(eta_g) else abs(eta_g)
        if abs(shift) < 0.1 * ulo:
            break
    return sig_c, f


def ensemble(Sfun, sig_c, f0, Ffuns=(), degs=(1, 2, 3), umaxs=(30, 100, 300), umins=(0.5, 3, 10), per_decade=8, window_mut=0.0):
    """E1.3: median eta over fit choices; spread = half the range. One sample set, subsets per fit.
    window_mut > 0 replaces every u_max by that absolute value (mutation)."""
    eta_p = f0['eta']
    w = width_scale(eta_p)
    ulo = max(0.5 * abs(eta_p), 1e-9)
    u = offsets(ulo, 300 * w, per_decade)
    sig = sig_c + u
    S = Sfun(sig)
    Fs = [F(sig) for F in Ffuns]
    rows = []
    for d in degs:
        for um in umaxs:
            for un in umins:
                um_eff = float(window_mut) if window_mut else um * w
                if window_mut and um_eff > 300 * w:
                    # the mutation widens the window beyond the sampled range: resample on demand
                    uu = offsets(ulo, um_eff, per_decade)
                    sg = sig_c + uu
                    SS = Sfun(sg)
                else:
                    sg, SS = sig, S
                lo = max(un * abs(eta_p), 1e-9)
                m = (np.abs(sg - sig_c) >= lo) & (np.abs(sg - sig_c) <= um_eff)
                f = fit_pole(sg[m], SS[m], sig_c, f0['sig0'], eta_p, d, um_eff, w, offs=np.array([0.0]))
                if f is not None:
                    rows.append((d, um, un, f['sig0'], f['eta'], f['rms'], f))
    etas = np.array([r[4] for r in rows])
    s0s = np.array([r[3] for r in rows])
    out = dict(eta=float(np.median(etas)), eta_lo=float(etas.min()), eta_hi=float(etas.max()), spread=float(0.5 * (etas.max() - etas.min())),
               sig0=float(np.median(s0s)), sig0_spread=float(0.5 * (s0s.max() - s0s.min())), n=len(rows), rows=rows,
               sig=sig, S=S, Fs=Fs, w=w, ulo=ulo)
    # central fit (d = 2, u_max = 100 w): the one used for the residue
    cen = [r for r in rows if r[0] == 2 and r[1] == 100 and r[2] == 0.5]
    out['central'] = cen[0][6] if cen else rows[0][6]
    return out


def delay(Sfun, sig, h):
    return -np.angle(Sfun(sig + h) / Sfun(sig - h)) / (2 * h)


def delay_sign(Sfun, sig0, eta):
    """E2: pole part of the delay from two near and two far points."""
    w = width_scale(eta)
    u1 = max(1e-9, 10 * abs(eta))
    uf = 30 * w
    t1 = np.mean([delay(Sfun, np.array([sig0 + s * u1]), 0.1 * u1)[0] for s in (1, -1)])
    tf = [delay(Sfun, np.array([sig0 + s * uf]), 0.1 * uf)[0] for s in (1, -1)]
    pole = t1 - np.mean(tf)
    valid = abs(pole) > 10 * abs(tf[0] - tf[1])
    return dict(pole=float(pole), sign=int(np.sign(pole)), valid=bool(valid), t_near=float(t1), t_far=[float(x) for x in tf])


def fit_residue(sig, F, p, sig0, ulo, uhi):
    """E3: F = R / (sigma - p) + b0 + b1 (sigma - sigma0) by linear least squares."""
    m = (np.abs(sig - sig0) >= ulo) & (np.abs(sig - sig0) <= uhi)
    s, f = sig[m], F[m]
    A = np.stack([1.0 / (s - p), np.ones_like(s), s - sig0], axis=1).astype(complex)
    nrm = np.linalg.norm(A, axis=0)
    coef = np.linalg.lstsq(A / nrm, f, rcond=None)[0] / nrm
    r = f - A @ coef
    return coef[0], float(np.linalg.norm(r) / np.linalg.norm(f))


def phase0(fit):
    return float(P.polyval((fit['sig0'] - fit['sref']) / fit['U'], fit['c']))


def analyze(Sfun, Ffuns, sig_guess, eta_guess, window_mut=0.0, deg=2):
    """Localize, ensemble, delay sign and residues for each F. Returns a dict (floats and arrays, no samples)."""
    sig_c, f0 = localize(Sfun, sig_guess, eta_guess, deg=deg)
    ens = ensemble(Sfun, sig_c, f0, Ffuns, window_mut=window_mut)
    cen = ens['central']
    p = cen['sig0'] + 1j * cen['eta']
    ds = delay_sign(Sfun, ens['sig0'], ens['eta'])
    w = ens['w']
    Rs = [fit_residue(ens['sig'], F, p, cen['sig0'], ens['ulo'], 100 * w) for F in ens['Fs']]
    return dict(sig0=ens['sig0'], sig0_spread=ens['sig0_spread'], eta=ens['eta'], eta_lo=ens['eta_lo'], eta_hi=ens['eta_hi'],
                spread=ens['spread'], n=ens['n'], eta_central=cen['eta'], phi0=phase0(cen), delay=ds,
                R=[complex(r[0]) for r in Rs], Rres=[r[1] for r in Rs], rms=cen['rms'], sig_center=sig_c)


def classify_family(members, unwrap=True, tol_im=0.1):
    """Outcome O1..O4 of #554's README for a family of members (dicts from analyze, with key `ref` for the residue index).
    Returns (outcome, table rows)."""
    ph = np.array([m['phi0'] for m in members])
    if unwrap:
        ph = np.unwrap(ph)
    else:
        ph = np.angle(np.exp(1j * ph))
    ij = []
    z = [m['R'][m.get('ref', 0)] * np.exp(-0.5j * p) for m, p in zip(members, ph)]
    # i^k frozen at member 0: minimize |Im|/|Re|, global sign fixed by Re > 0 at member 0
    ks = [(abs((z[0] * 1j ** k).imag) / max(abs((z[0] * 1j ** k).real), 1e-300), k) for k in range(4)]
    kbest = min(ks)[1]
    if (z[0] * 1j ** kbest).real < 0:
        kbest = (kbest + 2) % 4
    g = np.array([(zz * 1j ** kbest).real for zz in z])
    imr = np.array([abs((zz * 1j ** kbest).imag) / max(abs(zz), 1e-300) for zz in z])
    rows = []
    ok = True
    for m, gg, ir, p in zip(members, g, imr, ph):
        good = abs(m['eta']) > 3 * m['spread'] and ir < tol_im and m['delay']['valid']
        ok &= good
        rows.append(dict(eta=m['eta'], spread=m['spread'], tau_sign=m['delay']['sign'], g=float(gg), im_over=float(ir), phi=float(p),
                         good=bool(good)))
    if not ok:
        return 'O4 UNDECIDED', rows, kbest
    signs = np.sign(g)
    tau = np.array([m['delay']['sign'] for m in members])
    eta_s = np.sign([m['eta'] for m in members])
    if not (np.all(tau == tau[0]) and np.all(eta_s == tau[0])):
        return 'O3 CROSSING', rows, kbest
    if np.any(signs[1:] != signs[:-1]):
        return 'O1 TOUCH', rows, kbest
    return 'O2 NO SIGN CHANGE', rows, kbest
