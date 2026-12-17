#!/usr/bin/env python3
"""Item 5 of #21: the GRTresna star-table reader (units, sign of epsilon, interpolation order, behavior past the
table's last radius).  Pass criteria are in review/unchecked21.md (Item 5 and its amendment), written before this ran.

  python -I unchecked21_reader.py [--pack DIR] [--mutate=shift|div2|flip_sector]

Part A re-reads every quoted line from the pinned git object (09fbcd6) and from the pack's patch, and exits 1 if the
quoted text is not at the quoted line.  Part B checks facts the lines do not give, from the pack's data files.
Exit codes: 0 all met; 1 a quoted line is not where quoted, or a planted control or mutation fires; 2 the controls
pass and a Part B check is not met (a discrepancy to report); 3 the script failed.  Nothing in the pinned tree is
executed or built; `git show` and file reads only.
"""
import argparse
import glob
import math
import os
import re
import subprocess
import sys

import numpy as np

REPO = os.path.expanduser("~/Source/GRTeclyn-review")
PIN = "09fbcd6029fe9f36223c8ee08aba748989bf1e33"
PACK_REL = "results/bondi-dipole-runaway"
PATCH = f"{PACK_REL}/patches/grtresna-matter.diff"
W = "grteclyn-wrapper/src/grteclyn_wrapper/grtresna"
CELL = f"{PACK_REL}/campaign/amrcheck_pair_d10_L64_N128_lev1/grtresna_params.txt"
MUT = ""

BAD = []        # Part A claims not at their line, and failed controls
MISS = []       # Part B checks not met
NOTCHK = []     # questions the pinned tree cannot answer

# (question, what the line says, path, first line, last line, needles that must all appear in those lines, kind)
CLAIMS = [
    ("Q3 order", "1D table: the hunk opens inside qball_table_interp", PATCH, 28, 28,
     ["@@ -195,6 +204,142 @@ inline Real qball_table_interp"], "hunk"),
    ("Q3 order", "1D table: the last statement of qball_table_interp is a linear blend", PATCH, 29, 29,
     ["return table.phi0[lo] + t * (table.phi0[hi] - table.phi0[lo]);"], "ctx"),
    ("Q3 order", "2D table: bilinear, announced in the comment", PATCH, 136, 136, ["Bilinear interpolation"], "add"),
    ("Q3 order", "2D table: bilinear formula", PATCH, 163, 164,
     ["(1.0 - tx) * ((1.0 - ty) * f00 + ty * f01)", "tx * ((1.0 - ty) * f10 + ty * f11)"], "add"),
    ("Q4 past the end", "2D table: returns 0 outside the table (comment)", PATCH, 137, 137, ["Returns 0"], "add"),
    ("Q4 past the end", "2D table: returns 0 outside the table (code)", PATCH, 144, 146,
     ["rho >= table.rho.back()", "zz >= table.z.back())", "return 0.0;"], "add"),
    ("Q4 past the end", "profile 3 is the 1D table, profile 4 the 2D one", PATCH, 20, 22,
     ["3 = tabulated 1D", "Q-ball ODE profile phi0(r) (see qball_load_table), 4 = tabulated 2D"], "add"),
    ("Q2 sign", "the C++ reads a per-lump `exotic` flag, default 0", PATCH, 216, 216,
     ['pp.load((prefix + "exotic").c_str(), L.exotic, 0);'], "ctx"),
    ("Q2 sign", "wrapper: a lump's sign is -1 when exotic is set", f"{W}/fields/lump.py", 112, 113,
     ["def lump_sign", "return -1 if int(lump.get(\"exotic\", 0)) else 1"], None),
    ("Q2 sign", "wrapper: one table and one star solve per sector, sign +1 / -1", f"{W}/solver/params.py", 159, 159,
     ['for sector, sign in (("canonical", 1.0), ("exotic", -1.0)):'], None),
    ("Q2 sign", "wrapper: a lump goes to the sector whose sign matches its exotic flag", f"{W}/solver/params.py", 162,
     162, ['if bool(int(lump.get("exotic", 0))) == (sign < 0)'], None),
    ("Q2 sign", "wrapper: the exotic table is a separate file", f"{W}/solver/params.py", 172, 172,
     ['base = "qball_profile.dat" if sign > 0 else "qball_profile_exotic.dat"'], None),
    ("Q2 sign", "wrapper: the star solve receives the sign", f"{W}/solver/params.py", 174, 174,
     ["cached_selfgrav_at_omega(mass, lam, mu, omega_k, sign)"], None),
    ("Q2 sign", "star solve: the table's ADM mass is clamped to the sector's sign", f"{W}/profiles/boson_star_ode.py",
     419, 420, ["adm_raw = 2.0 * r_m_phys * (psi_m - 1.0)", "min(adm_raw, 0.0)"], None),
    ("Q1 units", "the table has three columns r, phi0, alpha", f"{W}/solver/params.py", 115, 115,
     ['fh.write("# columns: r  phi0  alpha\\n")'], None),
    ("Q1 units", "the table's alpha is the star's own lapse, used in the stationary momentum", f"{W}/solver/params.py",
     110, 112, ["Three columns: r  phi0(r)  alpha(r)", "stationary momentum Pi_im = -(omega/alpha) phi0"], None),
    ("Q1 units", "C++ momentum uses the per-lump omega over the table's lapse (evolution seed)", PATCH, 261, 261,
     ["pi2_k = -(omega_k / alpha_k) * phi1_k;"], "add"),
    ("Q1 units", "C++ momentum uses the per-lump omega over the table's lapse (solve seed)", PATCH, 246, 246,
     ["pi2 += -(omega_k / alpha_k) * f;"], "add"),
    ("Q1 units", "painters rescale the table by amp / phi_c", f"{W}/solver/params.py", 183, 186,
     ["rescale the table by amp/phi_c", 'lump["amp"] = float(profile.phi_c)'], None),
    ("Q1 units", "table radius is the physical isotropic radius (r scaled by psi_inf^2, alpha_inf -> 1)",
     f"{W}/profiles/boson_star_ode.py", 401, 405,
     ["Rescale to the physical (asymptotically flat) isotropic frame", "r -> psi_inf^2 r",
      "omega_phys = omega_int / alpha_inf", "r_scale = psi_inf * psi_inf"], None),
    ("Q1 units", "table ends at max(r_max, r_m + 20/kappa) with a Yukawa tail and Schwarzschild lapse",
     f"{W}/profiles/boson_star_ode.py", 426, 432,
     ["tail_end = max(r_max, r_m_phys + 20.0 / max(kappa, 1.0e-6))", "phi_tail = phi_m * (r_m_phys / r_tail)",
      "alpha_tail = (1.0 - half_m_over_r) / (1.0 + half_m_over_r)"], None),
    ("Q1 units", "r_max default is max(80, 30/m)", f"{W}/profiles/boson_star_ode.py", 510, 510,
     ["max(80.0, 30.0 / mass)"], None),
    ("Q1 units", "solve box: G = 1", CELL, 20, 20, ["G_Newton = 1.0"], None),
    ("Q1 units", "solve box: m = 1", CELL, 27, 27, ["scalar_mass = 1.0"], None),
    ("Q1 units", "solve box: L = 128", CELL, 7, 7, ["L = 128.0"], None),
]


def git_show(path):
    env = dict(os.environ, GIT_NO_LAZY_FETCH="1")
    r = subprocess.run(["git", "-C", REPO, "show", f"{PIN}:{path}"], capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"git show {PIN[:7]}:{path}: {r.stderr.strip()[:200]}")
    return r.stdout.split("\n")


def parse_patch(lines):
    """Map each diff line number (1-based) to (target file, new-file line or None, kind), and list the hunks."""
    info, hunks, cur, new_ln = {}, [], None, None
    for n, ln in enumerate(lines, 1):
        if ln.startswith("+++ b/"):
            cur = ln[6:]
            continue
        m = re.match(r"@@ -(\d+),?(\d*) \+(\d+),?(\d*) @@", ln)
        if m:
            old_s, old_c = int(m.group(1)), int(m.group(2) or 1)
            new_ln = int(m.group(3))
            hunks.append((cur, old_s, old_s + old_c - 1, new_ln))
            info[n] = (cur, None, "hunk")
            continue
        if cur is None or new_ln is None or ln.startswith("\\") or ln.startswith("diff "):
            continue
        if ln.startswith("+"):
            info[n] = (cur, new_ln, "add")
            new_ln += 1
        elif ln.startswith("-"):
            info[n] = (cur, None, "del")
        elif ln.startswith(" ") or ln == "":
            info[n] = (cur, new_ln, "ctx")
            new_ln += 1
    return info, hunks


def part_a():
    print("Part A: quoted lines re-read from the pinned object %s" % PIN[:7])
    cache = {}
    shift = 1 if MUT == "shift" else 0
    patch_info = None
    for q, what, path, a, b, needles, kind in CLAIMS:
        if path not in cache:
            cache[path] = git_show(path)
        lines = cache[path]
        if path == PATCH and patch_info is None:
            patch_info = parse_patch(lines)
        a2, b2 = a + shift, b + shift
        text = "\n".join(lines[a2 - 1:b2]) if b2 <= len(lines) else ""
        ok = all(nd in text for nd in needles)
        where = f"{path.split('/')[-1]}:{a}" + (f"-{b}" if b != a else "")
        extra = ""
        if path == PATCH and ok:
            tgt, nl, k = patch_info[0].get(a, (None, None, None))
            if kind and k != kind:
                ok = False
                extra = f"  (line is '{k}', quoted as '{kind}')"
            elif nl is not None:
                extra = f"  -> {tgt.split('/')[-1]} line {nl} after the patch ({k})"
            elif k == "ctx" or k == "add":
                extra = f"  -> {tgt.split('/')[-1]}"
        print(f"  {'ok  ' if ok else 'MISS'} {q:15s} {where:42s} {what}{extra}")
        if not ok:
            BAD.append(f"{where}: quoted text not at the quoted line ({what})")
    hunks = [h for h in patch_info[1] if h[0].endswith("BosonStarParams.hpp")]
    print("  hunks of BosonStarParams.hpp in the patch (old-file line ranges): "
          + ", ".join(f"{s}-{e}" for _, s, e, _ in hunks))
    return hunks


def read_star(path):
    hdr, rows = [], []
    for ln in open(path):
        if ln.startswith("#"):
            hdr.append(ln.rstrip("\n"))
        elif ln.strip():
            rows.append([float(x) for x in ln.split()])
    return hdr, np.array(rows)


def interp_bound(r, f, floor):
    """Largest relative linear-interpolation error bound h^2/8 |f''| / f over nodes with f >= floor.
    f'' is the second divided difference at each interior node and h the larger neighboring spacing."""
    h1, h2 = np.diff(r)[:-1], np.diff(r)[1:]
    d2 = 2.0 * ((f[2:] - f[1:-1]) / h2 - (f[1:-1] - f[:-2]) / h1) / (h1 + h2)
    h = np.maximum(h1, h2)
    den = 8.0 if MUT != "div2" else 2.0
    err = h * h / den * np.abs(d2)
    ok = f[1:-1] >= floor
    return float(np.max(err[ok] / f[1:-1][ok])), float(np.max(err[ok]))


def planted_interp_control():
    print("Planted control for B5: f = exp(-r^2/2) on the node layout of the canonical 0.750 table")
    hdr, rows = read_star(os.path.join(REPO, PACK_REL, "stars/canonical_omega0.750.dat"))
    r = rows[:, 0]
    r = r[r <= 6.0]
    f = np.exp(-r * r / 2.0)
    rel, ab = interp_bound(r, f, 1e-6)
    # measured: dense exact f against numpy.interp on the same nodes, same node range as the bound uses
    dense = np.linspace(r[1], r[-2], 400001)
    meas_abs = float(np.max(np.abs(np.interp(dense, r, f) - np.exp(-dense * dense / 2.0))))
    ratio = ab / meas_abs
    ok = abs(ratio - 1.0) <= 0.05
    print(f"  bound / measured maximum absolute error = {ratio:.4f} (pass: within 5 % of 1)  "
          f"{'PASS' if ok else 'FAIL'}")
    if not ok:
        BAD.append(f"planted interpolation control: bound/measured = {ratio:.4f}")


def part_b(hunks):
    print("\nPart B: facts from the pack's data")
    cells = sorted(glob.glob(os.path.join(REPO, PACK_REL, "campaign", "*", "grtresna_params.txt")))
    # ---- B1
    prof = {}
    mism = []
    Ls = set()
    nlump = 0
    for p in cells:
        d = dict(re.findall(r"^(\w+)\s*=\s*(.*?)\s*$", open(p).read(), re.M))
        Ls.add(float(d.get("L", "nan")))
        for k in range(int(d.get("num_lumps", "0"))):
            nlump += 1
            pr = int(d.get(f"lump{k}_profile", "0"))
            prof[pr] = prof.get(pr, 0) + 1
            if pr == 3:
                ex = int(d.get(f"lump{k}_exotic", "0"))
                name = os.path.basename(d.get(f"lump{k}_profile_path", ""))
                if (ex == 1) != ("exotic" in name):
                    mism.append(f"{os.path.basename(os.path.dirname(p))} lump{k}: exotic={ex}, table {name}")
    print(f"  B1 {len(cells)} cells with grtresna_params.txt, {nlump} lumps; lumps per profile value: {prof}")
    b1 = (set(prof) == {3}) and not mism
    print(f"     every lump profile 3: {set(prof) == {3}}; exotic flag matches the table name in every profile-3 lump: "
          f"{not mism}  -> {'MET' if b1 else 'NOT MET'}")
    for m in mism[:5]:
        print("       mismatch:", m)
    if not b1:
        MISS.append(f"B1: profiles {prof}, mismatches {len(mism)}")
    if 4 in prof:
        MISS.append("B1: a lump uses the 2D reader (profile 4)")
    # ---- B2
    print("  B2 the six star tables in stars/")
    tabs = sorted(glob.glob(os.path.join(REPO, PACK_REL, "stars", "*_omega*.dat")))
    b2 = True
    data = {}
    for t in tabs:
        hdr, rows = read_star(t)
        data[os.path.basename(t)] = rows
        h0 = hdr[0]
        sector = re.search(r"\[(\w+)\]", h0).group(1)
        mass = float(re.search(r"ADM_mass=(\S+)", h0).group(1))
        m_in = float(re.search(r" m=(\S+)", h0).group(1))
        cols = hdr[2] == "# columns: r  phi0  alpha"
        want_pos = (sector == "canonical") if MUT != "flip_sector" else (sector == "exotic")
        sign_ok = (mass > 0) if want_pos else (mass < 0)
        a0 = rows[0, 2]
        alpha0_ok = (a0 < 1) if want_pos else (a0 > 1)
        r_last = rows[-1, 0]
        half = 0.5 * mass / r_last
        a_formula = (1 - half) / (1 + half)
        da = abs(rows[-1, 2] - a_formula)
        ok = cols and m_in == 1.0 and sign_ok and alpha0_ok and r_last == 80.0 and da <= 2e-9
        b2 &= ok
        print(f"     {os.path.basename(t):26s} [{sector:9s}] M={mass:+.7f} m={m_in} alpha(0)={a0:.6f} r_last={r_last:g} "
              f"|alpha_last - Schwarzschild|={da:.1e} columns={cols}  {'ok' if ok else 'NOT MET'}")
    print(f"     -> {'MET' if b2 else 'NOT MET'}")
    if not b2:
        MISS.append("B2: a star table does not meet the header, sign, lapse or last-radius criteria")
    # ---- B3
    Lmin = min(Ls)
    r_last = 80.0
    far = Lmin * math.sqrt(3.0) / 2.0
    b3 = far > r_last
    print(f"  B3 solve box edge L = {sorted(Ls)} (smallest {Lmin:g}); farthest point from any lump >= L sqrt(3)/2 = "
          f"{far:.2f} against the table's last radius {r_last:g}  -> {'lookups beyond the table occur' if b3 else 'NOT MET'}")
    if not b3:
        MISS.append("B3: the solve box does not reach beyond the table")
    # ---- B4
    rmax = Lmin * math.sqrt(3.0) + 5.0
    worst = 0.0
    for nm, rows in data.items():
        phic = rows[0, 1]
        r1, f1 = rows[-2, 0], rows[-2, 1]
        r2, f2 = rows[-1, 0], rows[-1, 1]
        slope = (f2 - f1) / (r2 - r1)
        clamp = abs(f2) / phic
        lin = max(abs(f2 + slope * (r - r2)) for r in (r2, rmax)) / phic
        worst = max(worst, clamp, lin)
    b4 = worst <= 1e-12
    print(f"  B4 largest |phi0|/phi_c past the table (clamp, zero, linear extension to r = {rmax:.1f}) over the six "
          f"tables: {worst:.2e} (pass <= 1e-12)  -> {'MET' if b4 else 'NOT MET'}")
    if not b4:
        MISS.append(f"B4: effect of the unknown past-the-end behavior {worst:.2e} exceeds 1e-12")
    # ---- B5
    print("  B5 linear-interpolation error of the table nodes (relative to the local phi0, nodes with phi0 >= 1e-6 phi_c)")
    for nm, rows in data.items():
        floor = 1e-6 * rows[0, 1]
        rel, _ = interp_bound(rows[1:, 0], rows[1:, 1], floor)
        print(f"     {nm:26s} max relative bound {rel:.2e}")
    # not checkable
    first_hunk_start = min(s for _, s, _, _ in hunks)
    NOTCHK.extend([
        "Q4 past the end (1D table, the one the campaign uses): the body of qball_table_interp before its last "
        "statement (index search, clamp or not) and qball_load_table are not in the pinned tree or the pack; the "
        f"patch shows old lines 195-200 of BosonStarParams.hpp only (hunks start at {first_hunk_start}); the file would "
        "be GRTresna Source/Matter/BosonStarParams.hpp at the patch's parent blob 4db2120; the pack pins no GRTresna commit",
        "Q2 sign (C++ side): how L.exotic enters the GRTresna constraint solve is not in the tree or the pack; the file "
        "would be GRTresna's solver source (the source terms of the elliptic solve)",
        "Q1 units (C++ side): the amp / phi_c rescale of the 1D table and the lump_alpha lookup are not in the patch "
        "context (qball_envelope, lump_alpha); only the Python writer's side and the Pi formula are visible",
        "that GRTresna re-solves psi (the table has no psi column): the solver source is not in the tree or the pack",
    ])


def main():
    global REPO, MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default=REPO)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    REPO, MUT = os.path.expanduser(a.pack), a.mutate
    if MUT not in ("", "shift", "div2", "flip_sector"):
        print(f"unknown mutation {MUT}")
        sys.exit(3)
    try:
        head = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        print(f"pinned commit {PIN[:7]}; checkout HEAD {head[:7]}" + ("" if head == PIN else "  (DIFFERENT)"))
        hunks = part_a()
        print()
        planted_interp_control()
        if BAD:
            print(f"\nFAIL ({len(BAD)}): " + "; ".join(BAD[:4]))
            sys.exit(1)
        part_b(hunks)
    except Exception as e:  # noqa: BLE001
        print(f"SCRIPT FAILED: {type(e).__name__}: {e}")
        sys.exit(3)
    if BAD:
        print(f"\nFAIL ({len(BAD)}): " + "; ".join(BAD[:4]))
        sys.exit(1)
    print(f"\nNOT CHECKABLE with the pinned tree ({len(NOTCHK)}; not counted in the exit code):")
    for n in NOTCHK:
        print("  -", n)
    if MISS:
        print(f"\nNOT MET ({len(MISS)}):")
        for m in MISS:
            print("  -", m)
        sys.exit(1 if MUT else 2)
    print("\nevery quoted line is where quoted; every Part B check is met")
    sys.exit(0)


if __name__ == "__main__":
    main()
