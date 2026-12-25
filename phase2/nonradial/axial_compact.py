"""
#367: the axial potential of axial.py on the compact phantom stars of ../radial/phantom_family.txt.

    V_ax = e^nu [l(l+1)/r^2 - 6 m/r^3 + 4 pi eps (rho - p_r)],   rho - p_r = 2 V(phi^2)
    ratio = r^2 V_ax / (alpha^2 l(l+1)) = 1 + B/(l(l+1)),        B = -6 m/r + 8 pi eps V r^2

The issue's bar is min ratio >= 1 - 1e-6. No growing axial mode needs only V_ax > 0, that is min ratio > 0.
The stars are BVP snapshots saved by `compact_polar.py stars`. Planted cases and pass criteria are listed in
I367-rpi5/README.md of negative-mass-raw.

Run from this directory, with DIR holding the 35 snapshots:

    python axial_compact.py --snap DIR
    python axial_compact.py --snap DIR --mutate=eps_sign     (also m_sign, stale; each must exit 1)
    python axial_compact.py --planted-only
"""
import argparse
import glob
import os
import sys

import numpy as np
import scipy
from scipy.integrate import cumulative_simpson

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.append(os.path.join(HERE, "..", "radial"))
import background as B          # noqa: E402
import phantom_follow as PF     # noqa: E402

EPS = -1
LS = (2, 3)
BAR = 1 - 1e-6
G_TOL = 1e-8
I_TOL = 1e-4
FAMILY = os.path.join(HERE, "..", "radial", "phantom_family.txt")
AXIAL_OUTPUT = os.path.join(HERE, "axial_output.txt")

failures = {}


def fail(name, what):
    failures.setdefault(name, []).append(what)


def axial(r, al, m, phi, eps, l, mutate):
    """V_ax, its ratio to the centrifugal term, and B = l(l+1) (ratio - 1)."""
    sm = -1 if mutate == "m_sign" else 1
    se = -1 if mutate == "eps_sign" else 1
    LL = l * (l + 1)
    Vpot = B.V(phi**2)
    Vax = al**2 * (LL / r**2 - sm * 6 * m / r**3 + se * 8 * np.pi * eps * Vpot)
    ratio = Vax * r**2 / (al**2 * LL)
    Bf = -sm * 6 * m / r + se * 8 * np.pi * eps * Vpot * r**2
    assert np.max(np.abs(ratio - 1 - Bf / LL)) < 1e-9
    return Vax, ratio, Bf


def region(f):
    return "inside" if f > 0.99 else "outside" if f < 0.01 else "wall"


def minima(r, al, m, phi, f, eps, mutate):
    """f is phi/phi_c, used only to name the region of each minimum."""
    out = {}
    for l in LS:
        _, ratio, Bf = axial(r, al, m, phi, eps, l, mutate)
        i = int(np.argmin(ratio))
        out[l] = (ratio[i], r[i], region(f[i]))
    j = int(np.argmin(Bf))
    out["B"] = (Bf[j], r[j], region(f[j]))
    wall, outside = (f >= 0.01) & (f <= 0.99), f < 0.01
    out["B_wall"] = Bf[wall].min() if wall.any() else np.nan
    out["B_out"] = Bf[outside].min() if outside.any() else np.nan
    d = np.diff(Bf)
    dips = np.where((d[:-1] < 0) & (d[1:] >= 0))[0] + 1     # interior local minima of B
    out["ndips"] = dips.size
    k = dips[np.argmin(Bf[dips])] if dips.size else None
    out["dip"] = (Bf[k], r[k], f[k]) if dips.size else (np.nan, np.nan, np.nan)
    return out


def refine(x, k):
    """k[i] equal subintervals of [x[i], x[i+1]]; every node of x is kept."""
    i = np.repeat(np.arange(x.size - 1), k)
    j = np.arange(i.size) - np.repeat(np.cumsum(k) - k, k)
    return np.append(x[i] + (x[i + 1] - x[i]) * j / k[i], x[-1])


def bar_ok(res, l):
    return res[l][0] >= BAR


def pos_ok(res, l):
    return res[l][0] > 0


def grid_gap(mesh, dense):
    return max(abs(mesh[k][0] - dense[k][0]) for k in (*LS, "B"))


# ---------------------------------------------------------------- planted truth

def planted(mutate):
    print("\nPlanted truth")
    r = np.linspace(21, 400, 100001)
    for M, want_bar in ((-10.0, True), (10.0, False)):
        al, m, phi = np.sqrt(1 - 2 * M / r), np.full(r.size, M), np.zeros(r.size)
        err = max(np.max(np.abs(axial(r, al, m, phi, EPS, l, mutate)[1] - (1 - 6 * M / (r * l * (l + 1)))))
                  for l in LS)
        res = minima(r, al, m, phi, np.zeros(r.size), EPS, mutate)
        ok = err <= 1e-12 and all(bar_ok(res, l) == want_bar and pos_ok(res, l) for l in LS)
        report("P1", ok, f"M={M:+.0f}: max |ratio - exact| = {err:.2e}; min ratio l=2,3 = "
                         f"{res[2][0]:.6f}, {res[3][0]:.6f}")

    s_b = (B.LAM - np.sqrt(B.LAM**2 - 4 * B.MU)) / (2 * B.MU)
    r = np.linspace(1, 200, 100001)
    one, zero = np.ones(r.size), np.zeros(r.size)
    res = minima(r, one, zero, np.full(r.size, np.sqrt(s_b)), one, EPS, mutate)
    want = [1 - 8 * np.pi * B.V(s_b) * 200.0**2 / (l * (l + 1)) for l in LS]
    err = max(abs(res[l][0] / w - 1) for l, w in zip(LS, want))
    ok = err <= 1e-12 and not any(bar_ok(res, l) or pos_ok(res, l) for l in LS)
    report("P1b", ok, f"min ratio l=2,3 = {res[2][0]:.6f}, {res[3][0]:.6f}; expected {want[0]:.6f}, {want[1]:.6f}")

    lines, boson = [], None
    for eps, w in [(-1, 0.7603), (+1, 0.75), (-1, 0.70), (-1, 0.85), (-1, 0.90)]:
        st = B.solve_star(w, eps)
        r = np.linspace(st.r0, st.R, 200001)
        al, a, phi, u = st.bg(r)
        m = r * (1 - 1 / a**2) / 2
        for l in LS:
            LL = l * (l + 1)
            Vax, ratio, _ = axial(r, al, m, phi, eps, l, mutate)
            i = np.argmin(ratio)
            Vpot = B.V(phi**2)
            lines.append(f"eps={eps:+d} w={w} M={st.M:+.6f} l={l}: min V_ax={Vax.min():.4e} (r={r[np.argmin(Vax)]:.2f}); "
                         f"min r^2 V_ax/(alpha^2 l(l+1)) = {ratio[i]:.6f} at r={r[i]:.3f};  "
                         f"max |6m/r^3|/(l(l+1)/r^2) = {np.max(np.abs(6*m/r)/LL):.2e}, "
                         f"max |8 pi V| r^2/(l(l+1)) = {np.max(np.abs(8*np.pi*Vpot)*r**2/LL):.2e}")
        if eps > 0:
            boson = minima(r, al, m, phi, phi / phi[0], eps, mutate)
    stored = open(AXIAL_OUTPUT).read().splitlines()
    same = sum(a == b for a, b in zip(lines, stored))
    report("P2", lines == stored, f"{same} of {len(stored)} lines of axial_output.txt reproduced")
    for a, b in zip(lines, stored):
        if a != b:
            print(f"      got    {a}\n      stored {b}")
    ok = not any(bar_ok(boson, l) for l in LS) and all(pos_ok(boson, l) for l in LS)
    report("P3", ok, f"eps=+1 w=0.75: min ratio l=2,3 = {boson[2][0]:.6f}, {boson[3][0]:.6f}; bar "
                     f"{'passes' if all(bar_ok(boson, l) for l in LS) else 'fails'}")

    x = np.linspace(21, 400, 380)

    def bumped(r):
        return (np.sqrt(1 + 20 / r), -10 + 100.5 / 6 * np.exp(-((r - 100.5) / 0.1)**2), np.zeros(r.size),
                np.zeros(r.size))

    mesh = minima(x, *bumped(x), EPS, mutate)
    dense = minima(refine(x, np.full(x.size - 1, 10)), *bumped(refine(x, np.full(x.size - 1, 10))), EPS, mutate)
    want = 60 / 100.5 - 1
    ok = grid_gap(mesh, dense) > G_TOL and abs(dense["B"][0] - want) <= 1e-9
    report("P4", ok, f"min B: mesh {mesh['B'][0]:.6f} at r={mesh['B'][1]:.1f}, dense {dense['B'][0]:.6f} at "
                     f"r={dense['B'][1]:.1f}; expected dense {want:.6f}")


def report(name, ok, text):
    print(f"  {name:4s} {'ok  ' if ok else 'FAIL'} {text}")
    if not ok:
        fail(name, text)


# ---------------------------------------------------------------- the stars

def family_rows():
    rows = []
    for line in open(FAMILY):
        f = line.split()
        if f and not f[0].startswith("#"):
            rows.append(dict(alpha=f[0], w=f[1], N=f[3], M=f[4], max2mr=f[5]))
    return rows


def snapshot_for(row, snaps):
    hits = [p for a, p in snaps if abs(a - float(row["alpha"])) <= 5e-7]
    if not hits:
        sys.exit(f"no snapshot for alpha_0 = {row['alpha']}")
    return hits[0]


def load(path):
    guess, _ = PF.load_checkpoint(path)
    z = np.load(path)
    return guess.sol, z["y"], guess.w, guess.R


def stored_quantities(sol, y, w, R):
    """omega, N, M, max |2m/r| as background.Star and phantom_follow.row_of compute them."""
    r0 = sol.x[0]
    r = np.linspace(r0, R, 20001)
    psi, _, m, nu = sol.sol(r)
    a, al = 1.0 / np.sqrt(1.0 - 2 * m / r), np.exp(nu / 2)
    N = np.trapezoid(4 * np.pi * r**2 * w * np.exp(2 * psi) * a / al, r)
    r = np.linspace(r0, R, 6000)
    max2mr = np.max(np.abs(2 * sol.sol(r)[2] / r))
    return dict(w=w, N=float(N), M=float(y[2, -1]), max2mr=float(max2mr))


def star(row, path, mutate):
    sol, y, w, R = load(path)
    x = sol.x
    got = stored_quantities(sol, y, w, R)
    bad = [f"{k} {got[k]:.{len(row[k].split('.')[1])}f} != {row[k]}" for k in got
           if abs(got[k] - float(row[k])) > 0.5 * 10.0**-len(row[k].split(".")[1])]

    phic = np.exp(sol.sol(x[0])[0])
    f_nodes = np.exp(sol.sol(x)[0]) / phic
    in_wall = (np.maximum(f_nodes[1:], f_nodes[:-1]) >= 0.01) & (np.minimum(f_nodes[1:], f_nodes[:-1]) <= 0.99)

    def on(r):
        psi, u, m, nu = sol.sol(r)
        phi = np.exp(psi)
        return (np.exp(nu / 2), m, phi, phi / phic), u

    mesh = minima(x, *on(x)[0], EPS, mutate)
    rd = refine(x, np.where(in_wall, 100, 10))
    (al, m, phi, f), u = on(rd)
    dense = minima(rd, al, m, phi, f, EPS, mutate)

    a2, phi2 = 1 / (1 - 2 * m / rd), phi**2
    kin = 0.5 * (w * w * phi2 / al**2 + u * u * phi2 / a2)
    integrand = rd**3 * B.dV2(phi2) * phi2 * u - 3 * rd**2 * kin
    integral = cumulative_simpson(integrand, x=rd, initial=0) - kin[0] * rd[0]**3
    Bf = axial(rd, al, m, phi, EPS, 2, mutate)[2]
    i_gap = float(np.max(np.abs(Bf - 8 * np.pi * EPS * integral / rd)))

    g_gap = grid_gap(mesh, dense)
    both = {k: min(mesh[k], dense[k], key=lambda t: t[0]) for k in (*LS, "B")}
    return dict(alpha=row["alpha"], R=R, nmesh=x.size, ndense=rd.size, rwall=float(rd[np.argmax(f < 0.5)]),
                bad=bad, g_gap=g_gap, i_gap=i_gap, wall_gap=abs(mesh["B_wall"] - dense["B_wall"]),
                dip=dense["dip"], ndips=dense["ndips"], B_wall=dense["B_wall"], B_out=dense["B_out"],
                **{f"min{k}": v for k, v in both.items()})


def stars(snapdir, mutate):
    rows = family_rows()
    snaps = [(float(np.load(p)["alpha_c"]), p) for p in sorted(glob.glob(os.path.join(snapdir, "star_a*.npz")))]
    paths = [snapshot_for(row, snaps) for row in rows]
    if mutate == "stale":
        paths = paths[1:] + paths[:1]
    out = [star(row, path, mutate) for row, path in zip(rows, paths)]

    print(f"\nChecks on the {len(out)} stars")
    print("  alpha_0   mesh  dense      R   r_wall  S    G: |mesh-dense|  wall B |mesh-dense|  I: |B-integral|")
    for s in out:
        S = "ok" if not s["bad"] else "FAIL"
        print(f"  {s['alpha']}  {s['nmesh']:5d} {s['ndense']:6d} {s['R']:6.1f} {s['rwall']:7.2f}  {S:4s} "
              f"{s['g_gap']:14.1e}  {s['wall_gap']:19.1e}  {s['i_gap']:15.1e}")
        if s["bad"]:
            fail("S", f"{s['alpha']}: " + "; ".join(s["bad"]))
        if not s["g_gap"] <= G_TOL:
            fail("G", f"{s['alpha']}: {s['g_gap']:.2e}")
        if not s["i_gap"] <= I_TOL:
            fail("I", f"{s['alpha']}: {s['i_gap']:.2e}")

    print("\nAxial potential on the stars (min over the BVP mesh and the dense grid)")
    print("  alpha_0   min ratio l=2  at r      region   min ratio l=3   min B       at r      region   "
          "bar l=2,3  positive l=2,3")
    for s in out:
        bar = [s[f"min{l}"][0] >= BAR for l in LS]
        pos = [s[f"min{l}"][0] > 0 for l in LS]
        print(f"  {s['alpha']}  {s['min2'][0]:14.10f}  {s['min2'][1]:8.3f}  {s['min2'][2]:7s} "
              f"{s['min3'][0]:14.10f}  {s['minB'][0]:10.3e}  {s['minB'][1]:8.3f}  {s['minB'][2]:7s} "
              f"{'/'.join('pass' if v else 'FAIL' for v in bar):9s}  {'/'.join('yes' if v else 'NO' for v in pos)}")
        for l, ok_bar, ok_pos in zip(LS, bar, pos):
            if not ok_bar:
                fail(f"bar l={l}", s["alpha"])
            if not ok_pos:
                fail(f"positivity l={l}", s["alpha"])

    print("\nAway from the centre (dense grid). dip: the lowest interior local minimum of B")
    print("  alpha_0   dips   dip B       r        phi/phi_c  ratio l=2 at dip  min B wall   min B outside")
    for s in out:
        B_dip, r_dip, f_dip = s["dip"]
        print(f"  {s['alpha']}  {s['ndips']:4d}  {B_dip:10.3e}  {r_dip:7.2f}  {f_dip:9.3f}  {1 + B_dip / 6:16.8f}  "
              f"{s['B_wall']:10.3e}  {s['B_out']:13.3e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snap", help="folder with the star_a*.npz snapshots")
    ap.add_argument("--mutate", choices=["eps_sign", "m_sign", "stale"])
    ap.add_argument("--planted-only", action="store_true")
    a = ap.parse_args()
    if not a.planted_only and not a.snap:
        ap.error("--snap is required unless --planted-only")
    print(f"axial_compact.py (#367), mutate={a.mutate}; Python {sys.version.split()[0]}, numpy {np.__version__}, "
          f"scipy {scipy.__version__}")
    planted(a.mutate)
    if not a.planted_only:
        stars(a.snap, a.mutate)
    print("\nFailed: " + ("none" if not failures else ""))
    for name, what in failures.items():
        print(f"  {name}: {len(what)}" + ("" if name.startswith("P") else f" [{what[0]} ... {what[-1]}]"))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
