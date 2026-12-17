#!/usr/bin/env python3
"""#21: what origin/develop changed in the files and data each of the six items used.  A record, not a check: the new
code is not reviewed, only counted.  Reads git objects only (`git diff`, `git show`, `git ls-tree`); nothing in
GRTeclyn is executed.

  python -I unchecked21_develop.py [--materialize DIR] [--mutate=loose_tol|id_only]

--materialize DIR writes each matched develop cell's files (not its `frames` folder) to DIR/<old cell name>/, so a
script that reads old cell names (unchecked21_psi4.py --pack DIR) runs on develop's data.  Two controls run first:
every old cell must match itself, and a copy with omega shifted by 3e-6 (over the 1e-6 tolerance) must match nothing
at the base.  Exit 1 if a control fails.  `--mutate=loose_tol` widens the omega tolerance to 1 and `--mutate=id_only`
matches on L and N only; both must fire the second control.

Old cells (review base 09fbcd6) are matched to develop cells by parameters read from `grtresna_params.txt` and
`evolution_params.txt` (L, N, number of lumps, lump centres, exotic flags, omega to 1e-6, amplitude to 1e-4 relative),
never by name, because develop moved every cell into numbered folders.  Exit 0 always; exit 3 if a git call fails.
"""
import os
import re
import subprocess
import sys

import numpy as np

REPO = os.path.expanduser("~/Source/GRTeclyn-review")
OLD = "09fbcd6029fe9f36223c8ee08aba748989bf1e33"
NEW = "62e84491658668b1ba3ce41efec39ff84384499e"
PACK = "results/bondi-dipole-runaway"
C = f"{PACK}/campaign"
W = "grteclyn-wrapper/src/grteclyn_wrapper"
GROUPS = ["02_lone_star", "03_same_sign", "04_runaway", "05_separation", "06_mass", "09_convergence"]
ITEM_FILES = {
    "1-2 psi4 falloff, luminosity": ["psi4_mode_l2_all.dat", "psi4_mode_l2m0.dat", "psi4_mode_higher_l.dat",
                                     "psi4_directional.dat"],
    "3-4 constraints, NEC, curvature, merger times": ["constraint_norms.dat", "energy_conditions.dat",
                                                      "curvature_invariants.dat", "sector_dynamics.dat",
                                                      "sector_barycenters.dat"],
    "6b lone-star shells": ["shell_profiles.dat"],
}


def git(*a, check=True):
    r = subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True)
    if check and r.returncode != 0:
        raise RuntimeError(f"git {' '.join(a)[:100]}: {r.stderr.strip()[:200]}")
    return r.stdout


def blob(rev, path):
    return git("show", f"{rev}:{path}", check=False)


def ls(rev, path):
    return [ln.split("\t")[1] for ln in git("ls-tree", rev, path.rstrip("/") + "/").splitlines() if ln]


def params(rev, cell):
    gp = blob(rev, f"{C}/{cell}/grtresna_params.txt")
    ev = blob(rev, f"{C}/{cell}/evolution_params.txt")
    if not gp or not ev:
        return None

    def f(rx, txt, cast=float):
        m = re.search(rx, txt, re.M)
        return cast(m.group(1)) if m else None

    nl = f(r"^num_lumps\s*=\s*(\d+)", gp, int)
    lumps = []
    for k in range(nl or 0):
        cen = re.search(rf"^lump{k}_center\s*=\s*(.+)$", gp, re.M).group(1).split()
        lumps.append((tuple(float(c) for c in cen), f(rf"^lump{k}_exotic\s*=\s*(\d+)", gp, int),
                      f(rf"^lump{k}_omega\s*=\s*([0-9.eE+-]+)", gp), f(rf"^lump{k}_amp\s*=\s*([0-9.eE+-]+)", gp)))
    return dict(L=f(r"^L_full\s*=\s*([0-9.]+)", ev), N=f(r"^N_full\s*=\s*(\d+)", ev, int),
                lev=f(r"^max_level\s*=\s*(\d+)", ev, int), lumps=lumps)


OMEGA_TOL = 1e-6
ID_ONLY = False


def same(a, b):
    if a is None or b is None or a["L"] != b["L"] or a["N"] != b["N"] or len(a["lumps"]) != len(b["lumps"]):
        return False
    if ID_ONLY:
        return True
    for (ca, ea, wa, aa), (cb, eb, wb, ab) in zip(a["lumps"], b["lumps"]):
        if ca != cb or ea != eb or abs(wa - wb) > OMEGA_TOL or abs(aa - ab) > 1e-4 * abs(aa):
            return False
    return True


def controls(old_cells):
    """Each cell matches itself; a copy with omega moved by 3e-6 matches no other cell at the base."""
    bad = 0
    for o in old_cells:
        po = params(OLD, o)
        if po is None:
            continue
        if not same(po, po):
            print(f"  control FAIL: {o} does not match itself")
            bad += 1
        if not po["lumps"]:
            continue
        sh = dict(po, lumps=[(c, e, w + 3e-6, a) for c, e, w, a in po["lumps"]])
        others = [x for x in old_cells if x != o and same(sh, params(OLD, x))]
        if others:
            print(f"  control FAIL: omega + 3e-6 copy of {o} still matches {', '.join(others)}")
            bad += 1
    print(f"  controls: {'all met' if not bad else str(bad) + ' failed'} over {len(old_cells)} cells")
    return bad


def table(rev, cell, name):
    txt = blob(rev, f"{C}/{cell}/{name}")
    if not txt:
        return None, None
    hdr, rows = None, []
    for ln in txt.splitlines():
        if ln.startswith("#"):
            if "time" in ln and hdr is None and not ln.startswith("# downsampled"):
                hdr = ln[1:].split()
            continue
        if ln.strip():
            try:
                rows.append([float(v) for v in ln.split()])
            except ValueError:
                pass
    return hdr, np.array(rows) if rows else None


def mhat(chi8, chi16):
    return 32.0 * (chi8 ** -0.25 - chi16 ** -0.25)


def main():
    print(f"review base {OLD[:7]}  develop {NEW[:8]}")
    print("\nWhole tree: git diff --name-status 09fbcd6 origin/develop (renames not detected beyond exact matches)")
    ns = git("-c", "diff.renameLimit=6000", "diff", "-M", "--name-status", "-l6000", OLD, NEW).splitlines()
    kinds = {}
    for ln in ns:
        k = ln.split("\t")[0][0]
        kinds[k] = kinds.get(k, 0) + 1
    print("  " + ", ".join(f"{k}: {v}" for k, v in sorted(kinds.items())))

    global OMEGA_TOL, ID_ONLY
    mat = None
    for a in sys.argv[1:]:
        if a == "--mutate=loose_tol":
            OMEGA_TOL = 1.0
        elif a == "--mutate=id_only":
            ID_ONLY = True
        elif a.startswith("--materialize="):
            mat = os.path.expanduser(a.split("=", 1)[1])
        elif a.startswith("--mutate="):
            print(f"unknown mutation {a}")
            return 3
    old_cells = [p.split("/")[-1] for p in ls(OLD, C) if "." not in p.split("/")[-1]]
    new_cells = [f"{g}/{p.split('/')[-1]}" for g in GROUPS for p in ls(NEW, f"{C}/{g}") if "." not in p.split("/")[-1]]
    pn = {n: params(NEW, n) for n in new_cells}
    print("\nControls on the matcher:")
    if controls(old_cells):
        return 1
    print(f"\nCells: {len(old_cells)} at the review base, {len(new_cells)} in develop (in {len(GROUPS)} numbered "
          "folders); every old cell folder is deleted or moved.")
    print("\nMatching old cells to develop cells by parameters (L, N, lumps' centre/exotic/omega 1e-6/amp 1e-4):")
    match = {}
    for o in old_cells:
        po = params(OLD, o)
        m = [n for n, p in pn.items() if same(po, p)]
        match[o] = m
        print(f"  {o:45s} -> {', '.join(m) if m else 'no develop cell with these parameters'}")

    if mat:
        for o, m in match.items():
            if not m:
                continue
            os.makedirs(os.path.join(mat, o), exist_ok=True)
            for p in ls(NEW, f"{C}/{m[0]}"):
                fn = p.split("/")[-1]
                if "." not in fn:
                    continue
                with open(os.path.join(mat, o, fn), "w") as fh:
                    fh.write(blob(NEW, p))
        print(f"\nMaterialized {sum(1 for m in match.values() if m)} matched develop cells under {mat}/<old name>/")
    print("\nKey data files of the reviewed cells: lines changed / lines in the old file, old cell -> first match")
    for item, files in ITEM_FILES.items():
        print(f"  [{item}]")
        for o, m in match.items():
            if not m:
                continue
            if item.startswith("1-2") and not o.startswith(("wavezone", "runaway_pair_d10_L64_N256")):
                continue
            if item.startswith("6b") and not o.startswith("control_lone"):
                continue
            if item.startswith("3-4") and not o.startswith(("control_lone_canonical", "control_pair_pp_d10_L64_N128")):
                continue
            for fn in files:
                po, pnw = f"{C}/{o}/{fn}", f"{C}/{m[0]}/{fn}"
                if not blob(OLD, po):
                    continue
                if not blob(NEW, pnw):
                    print(f"    {o}/{fn}: absent in {m[0]}")
                    continue
                st = git("diff", "--numstat", f"{OLD}:{po}", f"{NEW}:{pnw}").split()
                n_old = len(blob(OLD, po).splitlines())
                print(f"    {o}/{fn} -> {m[0]}: {st[0]} added, {st[1]} deleted of {n_old} old lines")

    print("\nQuoted numbers, old cell against its develop cell (first data row):")
    for o in ("control_lone_canonical_L64_N128_lev0", "control_pair_pp_d10_L64_N128_lev0"):
        if not match.get(o):
            continue
        n = match[o][0]
        for fn, cols in (("constraint_norms.dat", ("L2_Ham", "L2_Mom", "min_rho_req")),):
            ho, ro = table(OLD, o, fn)
            hn, rn = table(NEW, n, fn)
            if ro is None or rn is None:
                continue
            for c in cols:
                if c in ho and c in hn:
                    print(f"  {o} {fn} {c} at t = {ro[0, 0]:g} / {rn[0, 0]:g}: {ro[0, ho.index(c)]:.4e} -> "
                          f"{rn[0, hn.index(c)]:.4e}")
    o = "control_lone_canonical_L64_N128_lev0"
    if match.get(o):
        ho, ro = table(OLD, o, "shell_profiles.dat")
        hn, rn = table(NEW, match[o][0], "shell_profiles.dat")
        mo = mhat(ro[0, ho.index("chi_mean_R8")], ro[0, ho.index("chi_mean_R16")])
        mn = mhat(rn[0, hn.index("chi_mean_R8")], rn[0, hn.index("chi_mean_R16")])
        print(f"  {o} two-shell M_hat at t = 0: {mo:.7f} -> {mn:.7f} ({(mn - mo) / mo:+.4%})")
        po, pnw = params(OLD, o), params(NEW, match[o][0])
        print(f"  {o} omega {po['lumps'][0][2]:.10f} -> {pnw['lumps'][0][2]:.10f}, amp {po['lumps'][0][3]:.10f} -> "
              f"{pnw['lumps'][0][3]:.10f}")
        gp_old = blob(OLD, f"{C}/{o}/grtresna_params.txt")
        gp_new = blob(NEW, f"{C}/{match[o][0]}/grtresna_params.txt")
        new_keys = sorted(set(re.findall(r"^(\w+)\s*=", gp_new, re.M)) - set(re.findall(r"^(\w+)\s*=", gp_old, re.M)))
        print(f"  grtresna_params keys new in develop: {', '.join(new_keys) or 'none'}")

    o = "wavezone_pair_d10_L128_N256_lev0"
    if match.get(o):
        n = match[o][0]
        print(f"\nWave-zone cell {o} against {n}: max relative change of each data column, same time rows")
        for fn in ("psi4_mode_l2_all.dat", "psi4_mode_l2m0.dat", "constraint_norms.dat", "energy_conditions.dat",
                   "sector_dynamics.dat"):
            ho, ro = table(OLD, o, fn)
            hn, rn = table(NEW, n, fn)
            if ro is None or rn is None:
                print(f"  {fn}: not in both")
                continue
            k = min(len(ro), len(rn))
            same_t = np.allclose(ro[:k, 0], rn[:k, 0], atol=1e-9)
            names = [c for c in (ho or []) if c in (hn or []) and c != "time"]
            io_ = [ho.index(c) for c in names if ho.index(c) < ro.shape[1] and hn.index(c) < rn.shape[1]]
            names = [c for c in names if ho.index(c) in io_]
            if not names:
                print(f"  {fn}: no common named columns (old {ro.shape[1]} columns, new {rn.shape[1]})")
                continue
            ci = [ho.index(c) for c in names]
            cj = [hn.index(c) for c in names]
            a, b = ro[:k][:, ci], rn[:k][:, cj]
            rel = np.abs(b - a) / np.maximum(np.abs(a), 1e-300)
            print(f"  {fn}: rows {len(ro)} / {len(rn)}, times equal {same_t}, columns old {ro.shape[1]} new "
                  f"{rn.shape[1]}, {len(names)} common by name, median column change "
                  f"{np.median(np.median(rel, axis=0)):.2e}, max {np.max(rel):.2e}")

    print("\nCode and patches the items rest on: git diff --stat 09fbcd6 origin/develop -- <paths>")
    WF = "grteclyn-wrapper/src/grteclyn_workflows"
    for label, paths in (
        ("item 1-2: Weyl4 matter term", ["Source/CCZ4/Weyl4.hpp", "Source/CCZ4/Weyl4.impl.hpp",
                                         "Source/Matter"]),
        ("item 5: patch files", [f"{PACK}/patches"]),
        ("item 5: wrapper grtresna (old and new location, renames on)",
         [f"{W}/grtresna", f"{WF}/grtresna", "grteclyn-wrapper/packages/stationary"]),
        ("item 3-4, 6: pack READMEs, registry, trust windows", [f"{PACK}/README.md", f"{PACK}/MATTER_MODEL.md",
                                                                  f"{PACK}/LAUNCH.md", f"{C}/README.md",
                                                                  f"{PACK}/runs_registry.tsv",
                                                                  f"{PACK}/trust_windows.tsv"]),
        ("item 6: shell extractor (old and new location, renames on)",
         [f"{W}/visualisation/process_wave/consume_plotfiles/extraction/shell.py",
          f"{WF}/postprocessing/extraction/shell.py"]),
    ):
        out = git("-c", "diff.renameLimit=6000", "diff", "-M", "-l6000", "--stat", OLD, NEW, "--",
                  *paths).strip().splitlines()
        print(f"  [{label}] " + (out[-1].strip() if out else "no change"))
        for ln in out[:-1][:12]:
            print("    " + ln.strip()[:150])
        if len(out) > 13:
            print(f"    ... {len(out) - 13} more files")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:  # noqa: BLE001
        print(f"script failure: {type(exc).__name__}: {exc}")
        sys.exit(3)
