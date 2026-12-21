"""
kappa_eff(l, gamma) of the phantom star (omega 0.7603) against kappa_c(R, l) and 0, l = 2..40 (#110).

Reads the per-l CSVs of kappa_eff_run.py (columns gamma, s_absM, q_int, q_ext, kappa_eff, kappa_ext, kappa_c, svratio; 31 gamma
in [1e-4, 150], units |M| = 1) and tabulates, per l: kappa_c(R, l), -(l+1)/R, min over gamma of kappa_eff - kappa_c (and gamma),
min of kappa_eff (and gamma), kappa_eff at gamma = 150, and the gamma where kappa_eff or kappa_eff - kappa_c changes sign.

    python kappa_eff_l.py --table DIR[,DIR2,...] [--ls=2,3,4,...] [--out=kappa_eff_l_table.csv]
    python kappa_eff_l.py --reproduce DIR [--ls=2,4,5,6] [--mutated]   exit 1 if DIR's CSVs differ from the stored ones
    python kappa_eff_l.py --planted [--mutate=lininterp|argmax]        planted tables with known crossings, exit 1 on a miss
    python kappa_eff_l.py --selftest                                    --planted, then --planted under each mutation (must fail)

Reproduction criterion (fixed in the raw README before any run): every row of q_int, q_ext, kappa_eff, kappa_ext and kappa_c agrees with
the stored CSV within 1e-6 relative, all 31 gamma present (with --mutated, every gamma present in DIR's CSV). The header line of the
output text (R, kappa_c(R), -(l+1)/R) is compared as text by reproduce_header.sh-style diff in the run script, not here.
Planted criterion: crossings within 1e-9 relative of the planted gamma, minima exact in value (1e-12) and in position, counts exact.
"""
import sys, os, math, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STORED = os.path.join(HERE, '..', 'nonradial')
W = 0.7603
COLS = ('gamma', 's_absM', 'q_int', 'q_ext', 'kappa_eff', 'kappa_ext', 'kappa_c', 'svratio')
GRID = np.logspace(-4, np.log10(150), 31)
MUT = None


def csv_path(d, l):
    """d is one folder or several joined by commas (the first holding the file wins)."""
    for x in d.split(','):
        p = os.path.join(x, f'kappa_eff_l{l}_w{W}.csv')
        if os.path.exists(p):
            return p
    return os.path.join(d.split(',')[0], f'kappa_eff_l{l}_w{W}.csv')


def read_csv(path):
    a = np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2)
    return {c: a[:, j] for j, c in enumerate(COLS)}


def crossings(gam, y):
    """(gamma, direction, lo, hi) where y changes sign between neighbouring rows lo, hi: gamma is interpolated linearly in ln gamma
    (an estimate; only the bracket [lo, hi] is a statement about the grid), direction is +1 for rising."""
    out = []
    for i in range(len(y) - 1):
        if y[i] == 0.0:
            out.append((float(gam[i]), 1 if y[i + 1] > 0 else -1, float(gam[i]), float(gam[i + 1])))
        elif y[i] * y[i + 1] < 0:
            t = y[i] / (y[i] - y[i + 1])
            if MUT == 'lininterp':
                g = gam[i] + t * (gam[i + 1] - gam[i])
            else:
                g = math.exp(math.log(gam[i]) + t * (math.log(gam[i + 1]) - math.log(gam[i])))
            out.append((float(g), 1 if y[i + 1] > 0 else -1, float(gam[i]), float(gam[i + 1])))
    return out


def argmin(y):
    return int(np.argmax(y)) if MUT == 'argmax' else int(np.argmin(y))


def summarize(d, R, l):
    g, ke, kx, kc = d['gamma'], d['kappa_eff'], d['kappa_ext'], d['kappa_c']
    diff = ke - kc
    i1, i2 = argmin(diff), argmin(ke)
    dlnd = diff[1] - diff[0] if MUT == 'slopediff' else math.log(diff[1] / diff[0])
    slope = float(dlnd / math.log(g[1] / g[0])) if diff[0] > 0 and diff[1] > 0 else float('nan')
    return dict(slope_lo=slope, l=l, R=R, kc=float(kc[0]), kl=-(l + 1) / R, dmin=float(diff[i1]), dmin_g=float(g[i1]),
                kmin=float(ke[i2]), kmin_g=float(g[i2]), k_top=float(ke[-1]), g_top=float(g[-1]), d_lo=float(diff[0]),
                ext_max=float(np.max(kx - kc)), cross0=crossings(g, ke), crossc=crossings(g, diff), n=len(g))


def R_from_kc(l, kc):
    """R = r_m/|M| from kappa_c(R, l) = -g(R) (exact coefficients of chi); the same R for every l is a check."""
    import mpmath as mp
    from kappa_eff_run import background_functions
    f = lambda R: -background_functions(l, R)[0] - mp.mpf(kc)
    return float(mp.findroot(f, (1600.0, 1700.0), solver='secant', tol=1e-30, maxsteps=100))


def fmt_cross(c):
    return ';'.join(f"{g:.4e}({'+' if s > 0 else '-'})[{lo:.3e},{hi:.3e}]" if lo is not None else f"{g:.4e}({'+' if s > 0 else '-'})"
                    for g, s, lo, hi in c) if c else 'none'


def table(d, ls, out):
    rows, Rs = [], []
    for l in ls:
        p = csv_path(d, l)
        if not os.path.exists(p):
            print(f"l={l}: no CSV"); continue
        dd = read_csv(p)
        Rs.append((l, R_from_kc(l, dd['kappa_c'][0])))
    Rm = float(np.median([r for _, r in Rs]))
    spread = max(abs(r - Rm) / Rm for _, r in Rs)
    print(f"R = r_m/|M| from kappa_c(R, l) of each l: median {Rm:.6f}, max relative spread over l {spread:.2e} (must be < 1e-6)")
    ok = spread < 1e-6
    print(f"{'l':>3} {'kappa_c(R,l)':>13} {'-(l+1)/R':>13} {'min(ke-kc)':>12} {'at gamma':>9} {'min ke':>12} {'at gamma':>9} "
          f"{'ke(150)':>11} {'ke(1e-4)-kc':>12} {'max(kext-kc)':>12}  ke=0 crossing  ke=kc crossing  rows  slope_lo")
    res = []
    for l in ls:
        p = csv_path(d, l)
        if not os.path.exists(p):
            continue
        s = summarize(read_csv(p), Rm, l)
        res.append(s)
        print(f"{l:>3} {s['kc']:>13.6e} {s['kl']:>13.6e} {s['dmin']:>+12.4e} {s['dmin_g']:>9.2e} {s['kmin']:>+12.4e} {s['kmin_g']:>9.2e} "
              f"{s['k_top']:>+11.5e} {s['d_lo']:>+12.4e} {s['ext_max']:>+12.3e}  {fmt_cross(s['cross0'])}  {fmt_cross(s['crossc'])}  {s['n']}  {s['slope_lo']:.4f}")
    if out:
        with open(out, 'w', newline='') as f:
            w = (type('Raw', (), {'writerow': lambda self, r: f.write(','.join(map(str, r)) + '\n')})() if MUT == 'rawcsv'
                 else csv.writer(f, lineterminator='\n'))
            w.writerow('l,R,kappa_c,minus_lp1_over_R,min_ke_minus_kc,gamma_at_min,min_ke,gamma_at_min_ke,ke_at_150,ke_minus_kc_at_1e-4,'
                       'max_kext_minus_kc,ke_zero_crossings,ke_kc_crossings,rows,slope_lo'.split(','))
            for s in res:
                w.writerow([s['l'], f"{s['R']:.6f}", f"{s['kc']:.9e}", f"{s['kl']:.9e}", f"{s['dmin']:.9e}", f"{s['dmin_g']:.4e}", f"{s['kmin']:.9e}",
                            f"{s['kmin_g']:.4e}", f"{s['k_top']:.9e}", f"{s['d_lo']:.9e}", f"{s['ext_max']:.4e}", fmt_cross(s['cross0']),
                            fmt_cross(s['crossc']), s['n'], f"{s['slope_lo']:.6e}"])
        print(f"wrote {out}")
        with open(out, newline='') as f:
            back = list(csv.reader(f))
        wide = [r[0] for r in back[1:] if len(r) != len(back[0])]
        rb = len(back) - 1 == len(res) and not wide
        print(f"csv read-back: {len(back) - 1} rows, {len(back[0])} columns, "
              + ("ok" if rb else f"FAIL (rows of l = {','.join(wide)} have a different column count)"))
        ok &= rb
    return ok, res


def header_line(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        for line in f:
            if line.startswith('phantom'):
                return line.rstrip('\n')
    return None


def reproduce(d, ls, mutated=False):
    ok = True
    for l in ls:
        pn, ps = csv_path(d, l), csv_path(STORED, l)
        if not os.path.exists(pn):
            print(f"l={l}: FAIL no CSV in {d}"); ok = False; continue
        new, old = read_csv(pn), read_csv(ps)
        hn, hs = header_line(os.path.join(d, f'kappa_eff_l{l}_output.txt')), header_line(os.path.join(STORED, f'kappa_eff_l{l}_output.txt'))
        if hn != hs:
            print(f"l={l}: FAIL header text\n   new    {hn}\n   stored {hs}"); ok = False
        idx = [int(np.argmin(abs(np.log(old['gamma']) - math.log(g)))) for g in new['gamma']]
        if not mutated and (len(new['gamma']) != 31 or idx != list(range(31))):
            print(f"l={l}: FAIL rows {len(new['gamma'])} of 31"); ok = False; continue
        if max(abs(new['gamma'] / old['gamma'][idx] - 1)) > 1e-9:
            print(f"l={l}: FAIL gamma grid differs"); ok = False; continue
        line = []
        for c in ('q_int', 'q_ext', 'kappa_eff', 'kappa_ext', 'kappa_c'):
            rel = np.abs(new[c] / old[c][idx] - 1)
            bad = int(np.sum(~(rel <= 1e-6)))
            line.append(f"{c} max rel {np.max(rel):.2e} ({bad} rows beyond 1e-6)")
            ok &= bad == 0
        print(f"l={l}: {len(new['gamma'])} rows; " + '; '.join(line))
    print("reproduction", "PASS" if ok else "FAIL")
    return ok


def plant(kind):
    """(table, expected) with known crossings; expected = (cross0, crossc, dmin, idx of dmin)."""
    g = GRID
    L = np.log(g)
    if kind == 'P1':        # kappa_eff = a ln(g/g0): zero at g0; kappa_c = +2e-3: kappa_eff - kappa_c = a (ln(g/g0) - 2): zero at g0 e^2
        a, g0, kc = 1e-3, 2.4e-4, 2e-3
        ke = a * np.log(g / g0)
        return ke, kc, dict(cross0=[(g0, 1)], crossc=[(g0 * math.exp(2), 1)], dmin=float(ke[0] - kc), idx=0, slope=float('nan'))
    if kind == 'P2':        # no crossing: kappa_eff > 0 and > kappa_c everywhere
        ke = 1e-3 + 1e-4 * L
        ke = ke - ke.min() + 5e-4
        D = L[1] - L[0]
        return ke, -1e-3, dict(cross0=[], crossc=[], dmin=float(ke[0] + 1e-3), idx=0, slope=math.log(1 + 1e-4 * D / 1.5e-3) / D)
    if kind == 'P3':        # dip at grid point 12: kappa_eff - kappa_c = b |ln g - ln g_12| - h; kappa_eff dips below 0 as well (kc < 0)
        b, h, i = 2e-3, 3e-3, 12
        kc = -1e-3
        ke = kc + b * np.abs(L - L[i]) - h
        t, t0 = h / b, (h - kc) / b
        return ke, kc, dict(cross0=[(math.exp(L[i] - t0), -1), (math.exp(L[i] + t0), 1)],
                            crossc=[(math.exp(L[i] - t), -1), (math.exp(L[i] + t), 1)], dmin=-h, idx=i,
                            slope=math.log((b * (L[i] - L[1]) - h) / (b * (L[i] - L[0]) - h)) / (L[1] - L[0]))
    raise ValueError(kind)


def planted():
    ok = True
    for kind in ('P1', 'P2', 'P3'):
        ke, kc, exp = plant(kind)
        d = dict(gamma=GRID, kappa_eff=ke, kappa_ext=ke - 1.0, kappa_c=np.full(31, kc))
        s = summarize(d, 1.0, 5)
        for name in ('cross0', 'crossc'):
            got, want = s[name], exp[name]
            want = [(wg, ws, None, None) for wg, ws in want]
            good = len(got) == len(want) and all(gs == ws and abs(gg / wg - 1) <= 1e-9 and lo <= wg <= hi
                                                 for (gg, gs, lo, hi), (wg, ws, _, _) in zip(got, want))
            print(f"  {kind} {name}: planted {fmt_cross(want)} read {fmt_cross(got)} {'ok' if good else 'MISS'}")
            ok &= good
        good = abs(s['dmin'] - exp['dmin']) <= 1e-12 and abs(s['dmin_g'] / GRID[exp['idx']] - 1) <= 1e-12
        print(f"  {kind} min(ke-kc): planted {exp['dmin']:+.6e} at {GRID[exp['idx']]:.4e}, read {s['dmin']:+.6e} at {s['dmin_g']:.4e} {'ok' if good else 'MISS'}")
        ok &= good
        want, got = exp['slope'], s['slope_lo']
        good = (math.isnan(want) and math.isnan(got)) or abs(got - want) <= 1e-9 * max(1.0, abs(want))
        print(f"  {kind} slope_lo: planted {want:.9f} read {got:.9f} {'ok' if good else 'MISS'}")
        ok &= good
    print("planted", "PASS" if ok else "FAIL")
    return ok


def main(argv):
    global MUT
    pos = [a for a in argv if not a.startswith('--') or '=' not in a]
    opt = dict(a[2:].split('=', 1) for a in argv if a.startswith('--') and '=' in a)
    MUT = opt.get('mutate')
    sys.path.insert(0, HERE)
    if '--planted' in argv:
        sys.exit(0 if planted() else 1)
    if '--selftest' in argv:
        ok = planted()
        for m in ('lininterp', 'argmax', 'slopediff'):
            MUT = m
            print(f"-- mutation {m} (must FAIL)")
            fired = not planted()
            print(f"mutation {m}:", "fires" if fired else "SILENT")
            ok &= fired
        MUT = None
        sys.exit(0 if ok else 1)
    if '--table' in argv:
        d = argv[argv.index('--table') + 1]
        ls = [int(x) for x in opt['ls'].split(',')] if 'ls' in opt else list(range(2, 41))
        ok, _ = table(d, ls, opt.get('out'))
        sys.exit(0 if ok else 1)
    if '--reproduce' in argv:
        d = argv[argv.index('--reproduce') + 1]
        ls = [int(x) for x in opt['ls'].split(',')] if 'ls' in opt else [2, 4, 5, 6]
        sys.exit(0 if reproduce(d, ls, '--mutated' in argv) else 1)
    print(__doc__)
    sys.exit(2)


if __name__ == '__main__':
    main(sys.argv[1:])
