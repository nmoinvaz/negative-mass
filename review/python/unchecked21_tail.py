#!/usr/bin/env python3
"""Item 6(b) of #21: does the evolved spacetime carry the true star mass (about 1.9 % above the 5%-radius "ADM_mass"
the paper quotes), or the paper's mass?  Pass criteria, and the sampling amendment, are in review/unchecked21.md
(Item 6), written before this script computed anything.

  python -I unchecked21_tail.py [--pack DIR] [--mutate=one_shell|swap_ref|swap_shells|coarse_dx|bump16]

Method.  The pack's lone-star cells write, at every frame, the mean/min/max of chi on spheres of radius 8 and 16
about the box centre (`shell_profiles.dat`).  For conformally flat data psi = chi^(-1/4), and outside the matter
psi = a + M/(2 r), so M_hat = 2 R1 R2 / (R2 - R1) * (psi(R1) - psi(R2)) does not depend on the constant a that the
finite elliptic-solve box adds.  The shell mean is a plain (not area-weighted) mean over a 64 x 64 (theta, phi)
lattice of values `yt` returns at points; the planted control below runs the same lattice, centre and grid on a
synthetic Schwarzschild psi under three sampling models, to put an error bar on M_hat.

Exit codes: 0 all met; 1 a quoted line is not where quoted, or a planted control fires, or (with --mutate) the
mutation flipped the check it names; 2 the controls pass and a check is not met (a verdict that is not PASS, an
estimator bias above its bound, a like-for-like residual above its bound); 3 the script failed, or a mutation did not
flip the check it names.  Each mutation names its check: one_shell, swap_shells -> planted_offset; swap_ref ->
planted_classifier; coarse_dx -> spread_canonical; bump16 -> verdict_canonical and like_canonical.
Nothing in the pinned tree is executed; `git show` and file reads only.
"""
import argparse
import math
import os
import re
import subprocess
import sys

import numpy as np

REPO = os.path.expanduser("~/Source/GRTeclyn-review")
PIN = "09fbcd6029fe9f36223c8ee08aba748989bf1e33"
PACK_REL = "results/bondi-dipole-runaway"
WRAP = "grteclyn-wrapper/src/grteclyn_wrapper/visualisation/process_wave/consume_plotfiles"
MASS_CHECK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "phase2", "mass_check",
                          "RESULTS.md")
CELLS = {"canonical": "control_lone_canonical_L64_N128_lev0", "phantom": "control_lone_phantom_L64_N128_lev0"}
R1, R2 = 8.0, 16.0
N_PTS = 64                      # the extractor's default --n-points
BIAS_BOUND = 0.002              # planted estimator bias, relative (amendment)
SPREAD_TOL = 0.25               # planted spread against real spread (amendment)
PASS_TRUE, PASS_PAPER = 0.005, 0.014   # pre-written Item 6(b) rule
MUT = ""

CHECKS = {}     # name -> (ok, text); names starting quotes / planted_ are controls, the rest are checks on real data
MUT_TARGETS = {"one_shell": ["planted_offset"], "swap_shells": ["planted_offset"], "swap_ref": ["planted_classifier"],
               "coarse_dx": ["spread_canonical"], "bump16": ["verdict_canonical", "like_canonical"]}


def git_show(path):
    env = dict(os.environ, GIT_NO_LAZY_FETCH="1")
    r = subprocess.run(["git", "-C", REPO, "show", f"{PIN}:{path}"], capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"git show {PIN[:7]}:{path}: {r.stderr.strip()[:200]}")
    return r.stdout.split("\n")


def say(msg=""):
    print(msg, flush=True)


def chk(name, ok, text):
    CHECKS[name] = (bool(ok), text)
    return ok


# ---------------------------------------------------------------------------------------------------------------
# estimator and classifier
def psi_of(chi):
    return chi ** -0.25


def mhat(chi1, chi2, r1=R1, r2=R2):
    if MUT == "swap_shells":
        chi1, chi2 = chi2, chi1
    if MUT == "one_shell":
        return 2.0 * r1 * (psi_of(chi1) - 1.0)
    return 2.0 * r1 * r2 / (r2 - r1) * (psi_of(chi1) - psi_of(chi2))


def classify(m_hat, m_true, m_paper):
    """pre-written Item 6(b) rule, on magnitudes"""
    if MUT == "swap_ref":
        m_true, m_paper = m_paper, m_true
    d_true, d_paper = abs(m_hat - m_true), abs(m_hat - m_paper)
    if d_true <= PASS_TRUE * m_true and d_paper >= PASS_PAPER * m_paper:
        return "PASS"
    if d_paper < d_true:
        return "FAIL"
    return "NOT DECIDED"


# ---------------------------------------------------------------------------------------------------------------
# the extractor's lattice and the three sampling models
def lattice(radius, centre):
    theta = np.linspace(0.0, np.pi, N_PTS)
    phi = np.linspace(0.0, 2.0 * np.pi, N_PTS, endpoint=False)
    T, P = np.meshgrid(theta, phi, indexing="ij")
    x = (radius * np.sin(T) * np.cos(P)).ravel() + centre[0]
    y = (radius * np.sin(T) * np.sin(P)).ravel() + centre[1]
    z = (radius * np.cos(T)).ravel() + centre[2]
    return np.column_stack((x, y, z))


def psi_at(c, centre, a, m):
    r = np.sqrt(((c - np.asarray(centre)) ** 2).sum(axis=1))
    return a + m / (2.0 * r)


def sample_chi(pts, centre, a, m, model, dx, n):
    """chi = psi^-4 at the points, from a grid whose cell centres carry psi = a + m/(2 r)"""
    u = pts / dx
    if model == "tie_up":
        i = np.clip(np.floor(u).astype(int), 0, n - 1)
        c = (i + 0.5) * dx
        return psi_at(c, centre, a, m) ** -4
    if model == "tie_down":
        i = np.clip(np.ceil(u).astype(int) - 1, 0, n - 1)
        c = (i + 0.5) * dx
        return psi_at(c, centre, a, m) ** -4
    if model == "trilinear":
        v = u - 0.5
        i0 = np.floor(v).astype(int)
        w = v - i0
        acc = np.zeros(len(pts))
        for dxi in (0, 1):
            for dyi in (0, 1):
                for dzi in (0, 1):
                    i = np.stack((i0[:, 0] + dxi, i0[:, 1] + dyi, i0[:, 2] + dzi), axis=1)
                    wt = (np.where(dxi, w[:, 0], 1 - w[:, 0]) * np.where(dyi, w[:, 1], 1 - w[:, 1])
                          * np.where(dzi, w[:, 2], 1 - w[:, 2]))
                    acc += wt * psi_at((i + 0.5) * dx, centre, a, m)
        return acc ** -4
    raise ValueError(model)


def planted_shell(model, centre, a, m, dx, n):
    out = {}
    for R in (R1, R2):
        chi = sample_chi(lattice(R, centre), centre, a, m, model, dx, n)
        out[R] = (float(chi.mean()), float(chi.min()), float(chi.max()))
    return out


# ---------------------------------------------------------------------------------------------------------------
# inputs
def read_masses():
    """M_paper and M_true of the two stars from phase2/mass_check/RESULTS.md (the table at l.40-41)"""
    txt = open(MASS_CHECK).read().split("\n")
    out = {}
    for ln in txt:
        if ln.startswith("| canonical") or ln.startswith("| phantom"):
            cols = [c.strip() for c in ln.strip("|").split("|")]
            if len(cols) >= 6 and re.fullmatch(r"[+−-]?\d\.\d+", cols[4].replace("−", "-")):
                key = "canonical" if ln.startswith("| canonical") else "phantom"
                if "ω=0.750" in ln or "ω=0.7603" in ln:
                    out[key] = (abs(float(cols[4].replace("−", "-"))), abs(float(cols[5].replace("−", "-"))))
    if set(out) != {"canonical", "phantom"}:
        raise RuntimeError("could not read M_paper / M_true for both stars from RESULTS.md: %r" % (out,))
    return out


def read_shell(path):
    with open(path) as fh:
        header = None
        rows = []
        for ln in fh:
            if ln.startswith("#"):
                if header is None and "chi_mean_R8" in ln:
                    header = ln[1:].split()
                continue
            if ln.strip():
                rows.append([float(v) for v in ln.split()])
    if header is None:
        raise RuntimeError(f"{path}: no header with chi_mean_R8")
    arr = np.array(rows)
    return {h: arr[:, k] for k, h in enumerate(header)}


# ---------------------------------------------------------------------------------------------------------------
def quoted_lines():
    say("Part A: quoted lines re-read from the pinned object %s and the pack" % PIN[:7])
    sh = git_show(f"{WRAP}/extraction/shell.py")
    dr = git_show(f"{WRAP}/driver.py")
    claims = [
        ("shell lattice theta, 0..pi with the poles", sh, 47, "theta = np.linspace(0.0, np.pi, n_points)"),
        ("shell lattice phi, uniform", sh, 48, "phi = np.linspace(0.0, 2.0 * np.pi, n_points, endpoint=False)"),
        ("shell value is a plain mean over the sampled values", sh, 101, "float(np.mean(arr))"),
        ("values come from find_field_values_at_points", sh, 84, "ds.find_field_values_at_points(yt_fields, pts)"),
        ("n_points default is 64", dr, 86, '"--n-points", type=int, default=64'),
    ]
    ok_all = True
    for what, lines, n, needle in claims:
        text = lines[n - 1] if n - 1 < len(lines) else ""
        ok = needle in text
        ok_all &= ok
        say(f"  {'ok ' if ok else 'BAD'} {what}: line {n}: {text.strip()[:90]!r}")
    chk("quotes", ok_all, "a quoted extractor line is not at its line")


def read_pack_facts(pack):
    say("\nPack facts (cells are read as data, not run):")
    facts = {}
    ok_all = True
    for sector, cell in CELLS.items():
        d = os.path.join(pack, "campaign", cell)
        ev = open(os.path.join(d, "evolution_params.txt")).read()
        md = open(os.path.join(d, "metadata.json")).read()
        gp = open(os.path.join(d, "grtresna_params.txt")).read()
        L = float(re.search(r"^L_full\s*=\s*([0-9.]+)", ev, re.M).group(1))
        N = int(re.search(r"^N_full\s*=\s*(\d+)", ev, re.M).group(1))
        lev = int(re.search(r"^max_level\s*=\s*(\d+)", ev, re.M).group(1))
        ctr = re.search(r'"center":\s*"([0-9.\- ]+)"', md)
        centre = [float(v) for v in ctr.group(1).split()] if ctr else None
        lump = [float(v) for v in re.search(r"^lump0_center\s*=\s*(.+)$", gp, re.M).group(1).split()]
        nl = int(re.search(r"^num_lumps\s*=\s*(\d+)", gp, re.M).group(1))
        facts[sector] = dict(L=L, N=N, lev=lev, centre=centre, dx=L / N, lump=lump, num_lumps=nl,
                             concentric=all(abs(v) == 0.0 for v in lump))
        say(f"  {sector:9s} {cell}: L = {L:g}, N = {N}, max_level = {lev}, dx = {L / N:g}, shell centre = {centre}, "
            f"num_lumps = {nl}, lump0_center = {lump}")
        ok_all &= (lev == 0 and nl == 1 and centre is not None and all(abs(c - L / 2) < 1e-12 for c in centre))
    chk("planted_facts", ok_all, "a cell is not one star on a uniform grid with the shell centre at the box centre")
    return facts


def planted_checks():
    say("\nPlanted checks on a synthetic Schwarzschild psi = a + M/(2 r) (the same estimator and classifier):")
    ok_off = True
    for a, m in ((1.0037, 0.0146265), (0.9921, 0.0146265), (1.0003, -0.0145803)):
        chi1, chi2 = (a + m / (2 * R1)) ** -4, (a + m / (2 * R2)) ** -4
        got = mhat(chi1, chi2)
        rel = abs(got - m) / abs(m)
        ok = rel <= 1e-9
        ok_off &= ok
        say(f"  offset a = {a}: M = {m:+.7f}, M_hat = {got:+.9f}, relative error {rel:.2e} (<= 1e-9)  "
            f"{'ok' if ok else 'FIRES'}")
    chk("planted_offset", ok_off, "the estimator does not recover M for a box offset a != 1")
    mt, mp = 0.0146265, 0.01435
    ok_cls = True
    for label, val, want in (("M_hat = M_true", mt, "PASS"), ("M_hat = M_paper", mp, "FAIL"),
                             ("M_hat = 1.008 M_true", 1.008 * mt, "NOT DECIDED")):
        got = classify(val, mt, mp)
        ok = got == want
        ok_cls &= ok
        say(f"  classifier, {label}: {got} (want {want})  {'ok' if ok else 'FIRES'}")
    chk("planted_classifier", ok_cls, "the PASS / FAIL / NOT DECIDED rule misclassifies a planted M_hat")


def sampling_control(sector, fact, m_true, real):
    """planted M_hat and spreads under the three sampling models, against the real t = 0 row"""
    dx = 2.0 if MUT == "coarse_dx" else fact["dx"]
    n = int(round(fact["L"] / dx))
    centre = fact["centre"]
    sgn = 1.0 if sector == "canonical" else -1.0
    a = psi_of(real["m8"]) - sgn * m_true / (2 * R1)    # box offset from the real inner shell and M_true
    say(f"\nSampling control, {sector} (a = {a:.6f} from the real inner shell and M_true; dx = {dx:g}):")
    say(f"  {'model':10s} {'M_hat/M_true-1':>15s} {'spread R8':>11s} {'real':>10s} {'ratio':>6s} "
        f"{'spread R16':>11s} {'real':>10s} {'ratio':>6s}")
    res = {}
    for model in ("tie_up", "tie_down", "trilinear"):
        pl = planted_shell(model, centre, a, sgn * m_true, dx, n)
        mh = mhat(pl[R1][0], pl[R2][0])
        sp = {R: pl[R][2] - pl[R][1] for R in (R1, R2)}
        r1, r2 = sp[R1] / real["sp8"], sp[R2] / real["sp16"]
        res[model] = dict(bias=abs(mh) / m_true - 1.0, ratios=(r1, r2))
        say(f"  {model:10s} {res[model]['bias']:+15.3e} {sp[R1]:11.3e} {real['sp8']:10.3e} {r1:6.2f} {sp[R2]:11.3e} "
            f"{real['sp16']:10.3e} {r2:6.2f}")
    cells = ("tie_up", "tie_down")
    ok_bias = True
    for model in cells:
        ok = abs(res[model]["bias"]) <= BIAS_BOUND
        ok_bias &= ok
        say(f"  planted bias, {model}: {res[model]['bias']:+.3e} (bound {BIAS_BOUND:g})  {'met' if ok else 'NOT MET'}")
    chk(f"bias_{sector}", ok_bias, f"{sector}: planted estimator bias above {BIAS_BOUND:g} under a cell model")
    match = [m for m in cells if all(abs(r - 1.0) <= SPREAD_TOL for r in res[m]["ratios"])]
    say(f"  planted spread within {SPREAD_TOL:.0%} of the real spread at both radii: "
        f"{', '.join(match) if match else 'NO cell model'}")
    chk(f"spread_{sector}", len(match) == len(cells), f"{sector}: a cell sampling model does not reproduce the real "
        f"shell spread within {SPREAD_TOL:.0%}")
    return dict(a=a, dx=dx, n=n, centre=centre)


def real_canonical(sector, m_true, m_paper, shell, ctx):
    row0 = int(np.argmin(np.abs(shell["time"])))
    chi8, chi16 = shell["chi_mean_R8"][row0], shell["chi_mean_R16"][row0]
    mh = mhat(chi8, chi16)
    verdict = classify(abs(mh), m_true, m_paper)
    say(f"\nReal data, {sector}, t = {shell['time'][row0]:g} (chi mean R8 = {chi8:.12f}, R16 = {chi16:.12f}):")
    say(f"  M_hat = {mh:+.7f}   M_true = {m_true:+.7f}   M_paper = {m_paper:+.7f}")
    say(f"  |M_hat| / M_true - 1 = {abs(mh) / m_true - 1:+.3%} (PASS needs |.| <= {PASS_TRUE:.1%});  "
        f"|M_hat| / M_paper - 1 = {abs(mh) / m_paper - 1:+.3%} (PASS needs >= {PASS_PAPER:.1%})")
    say(f"  VERDICT by the pre-written rule: {verdict}")
    chk(f"verdict_{sector}", verdict == "PASS", f"{sector}: the pre-written Item 6(b) verdict is {verdict}")
    ok_like = True
    for model in ("tie_up", "tie_down"):
        pt = planted_shell(model, ctx["centre"], ctx["a"], m_true, ctx["dx"], ctx["n"])
        pp = planted_shell(model, ctx["centre"], ctx["a"], m_paper, ctx["dx"], ctx["n"])
        mt_pl, mp_pl = mhat(pt[R1][0], pt[R2][0]), mhat(pp[R1][0], pp[R2][0])
        r_true, r_paper = (abs(mh) - abs(mt_pl)) / m_true, (abs(mh) - abs(mp_pl)) / m_paper
        ok = abs(r_true) <= BIAS_BOUND and abs(r_true) * m_true < abs(r_paper) * m_paper
        ok_like &= ok
        say(f"  like-for-like ({model}): planted M_hat at M_true = {mt_pl:+.7f}, at M_paper = {mp_pl:+.7f}; "
            f"real - planted(M_true) = {r_true:+.3%} of M_true (bound {BIAS_BOUND:.1%}), "
            f"real - planted(M_paper) = {r_paper:+.3%} of M_paper  {'met' if ok else 'NOT MET'}")
    chk(f"like_{sector}", ok_like, f"{sector}: the real M_hat is not like-for-like with the planted true-mass M_hat")
    series(shell)
    return verdict, mh


def series(shell):
    ms = np.array([mhat(c1, c2) for c1, c2 in zip(shell["chi_mean_R8"], shell["chi_mean_R16"])])
    t = shell["time"]
    idx = [0, len(t) // 4, len(t) // 2, 3 * len(t) // 4, len(t) - 1]
    say("  info (gauge-dependent, not in the verdict): M_hat(t) = " +
        ", ".join(f"{ms[i]:+.5f}@t={t[i]:g}" for i in idx))


def real_not_isolated(sector, fact, m_true, m_paper, shell, real):
    row0 = int(np.argmin(np.abs(shell["time"])))
    chi8, chi16 = shell["chi_mean_R8"][row0], shell["chi_mean_R16"][row0]
    mh = mhat(chi8, chi16)
    s = math.sqrt(sum(v * v for v in fact["lump"]))
    say(f"\nReal data, {sector}, t = {shell['time'][row0]:g}: NOT CHECKABLE with these shells. The star is {s:g} from the "
        f"shell centre (lump0_center = {fact['lump']}), so the R = {R1:g} shell passes {R1 - s:g} from its centre, inside "
        "its matter, and a lattice mean that is not area-weighted is not the monopole of an off-centre source.")
    say(f"  info, no rule applied: M_hat = {mh:+.7f} ({abs(mh) / m_true - 1:+.2%} from M_true, "
        f"{abs(mh) / m_paper - 1:+.2%} from M_paper); shell spread of chi {real['sp8']:.3e} at R = {R1:g}, "
        f"{real['sp16']:.3e} at R = {R2:g}")
    src = np.array(fact["centre"]) + np.array(fact["lump"])
    a = psi_of(real["m8"]) + m_true / (2 * R1)
    pl = {}
    for R in (R1, R2):
        pts = lattice(R, fact["centre"])
        r = np.sqrt(((pts - src) ** 2).sum(axis=1))      # exact point values, no grid
        chi = (a - m_true / (2.0 * r)) ** -4
        pl[R] = (float(chi.mean()), float(chi.min()), float(chi.max()))
    mp_ = mhat(pl[R1][0], pl[R2][0])
    say(f"  scale only (a point mass of M_true at the offset, exact values on the lattice, not a model of the star): "
        f"M_hat = {mp_:+.7f} ({abs(mp_) / m_true - 1:+.2%} from M_true); spread of chi "
        f"{pl[R1][2] - pl[R1][1]:.3e} at R = {R1:g}, {pl[R2][2] - pl[R2][1]:.3e} at R = {R2:g}")
    pl2 = {}
    a2 = psi_of(real["m8"]) + m_paper / (2 * R1)
    for R in (R1, R2):
        pts = lattice(R, fact["centre"])
        r = np.sqrt(((pts - src) ** 2).sum(axis=1))
        chi = (a2 - m_paper / (2.0 * r)) ** -4
        pl2[R] = float(chi.mean())
    mp2 = mhat(pl2[R1], pl2[R2])
    say(f"  same with M_paper: M_hat = {mp2:+.7f}.  Real M_hat minus the point-mass value: "
        f"{(abs(mh) - abs(mp_)) / m_true:+.3%} of M_true at M_true, {(abs(mh) - abs(mp2)) / m_paper:+.3%} of M_paper "
        f"at M_paper (post hoc, no bound fixed)")
    series(shell)
    return "NOT CHECKABLE", mh


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default=os.path.join(REPO, PACK_REL))
    ap.add_argument("--mutate", default="")
    args = ap.parse_args()
    MUT = args.mutate
    if MUT and MUT not in MUT_TARGETS:
        say(f"unknown mutation {MUT!r}")
        return 3
    if MUT:
        say(f"MUTATION: {MUT}")
    masses = read_masses()
    say("M_paper, M_true (magnitudes) from phase2/mass_check/RESULTS.md: " +
        ", ".join(f"{k}: {v[0]:.7f}, {v[1]:.7f}" for k, v in masses.items()))
    quoted_lines()
    facts = read_pack_facts(args.pack)
    planted_checks()
    verdicts = {}
    for sector, cell in CELLS.items():
        shell = read_shell(os.path.join(args.pack, "campaign", cell, "shell_profiles.dat"))
        if MUT == "bump16":     # raise the real outer-shell mean by 1e-4: the verdict on real data must be able to move
            shell["chi_mean_R16"] = shell["chi_mean_R16"] * (1.0 + 1e-4)
        row0 = int(np.argmin(np.abs(shell["time"])))
        real = dict(m8=shell["chi_mean_R8"][row0], m16=shell["chi_mean_R16"][row0],
                    sp8=shell["chi_max_R8"][row0] - shell["chi_min_R8"][row0],
                    sp16=shell["chi_max_R16"][row0] - shell["chi_min_R16"][row0])
        m_paper, m_true = masses[sector]
        if facts[sector]["concentric"]:
            ctx = sampling_control(sector, facts[sector], m_true, real)
            verdicts[sector] = real_canonical(sector, m_true, m_paper, shell, ctx)
        else:
            verdicts[sector] = real_not_isolated(sector, facts[sector], m_true, m_paper, shell, real)
    say("\nNot checkable in the pinned tree: what `yt` returns at a point (cell value or interpolation); decided here "
        "only through the match of the planted spread to the real spread.")
    say("Cited, not redone: (a) \"the paper calls these ADM masses\" is settled by #83 rows A8 and A11.")
    say("\nSummary: " + "; ".join(f"{k}: {v[0]} (M_hat {v[1]:+.7f})" for k, v in verdicts.items()))
    controls = [k for k in CHECKS if k.startswith(("quotes", "planted_"))]
    bad = [k for k in controls if not CHECKS[k][0]]
    miss = [k for k in CHECKS if k not in controls and not CHECKS[k][0]]
    if MUT:
        flipped = [k for k in MUT_TARGETS[MUT] if not CHECKS[k][0]]
        if len(flipped) == len(MUT_TARGETS[MUT]):
            say(f"MUTATION {MUT} FIRED: {', '.join(flipped)} flipped")
            return 1
        say(f"MUTATION {MUT} DID NOT FLIP {', '.join(set(MUT_TARGETS[MUT]) - set(flipped))}: a check cannot fail")
        return 3
    for k in bad:
        say("FIRES: " + CHECKS[k][1])
    if bad:
        return 1
    for k in miss:
        say("NOT MET: " + CHECKS[k][1])
    if miss:
        return 2
    say("all met")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:  # noqa: BLE001
        print(f"script failure: {type(exc).__name__}: {exc}")
        sys.exit(3)
