"""Acceptance and control tables of issue #12, generated from the logs in RAW I12-rpi5/checks.

usage: python pn_reaction12_table.py <path to I12-rpi5/checks>   (prints markdown; output kept in pn_reaction12_table_output.txt)
"""
import re
import sys
from pathlib import Path

CH = Path(sys.argv[1])
CTL = CH / "ctl"


def txt(p):
    return Path(p).read_text()


def rcs(path):
    out = {}
    for ln in txt(path).splitlines():
        m = re.match(r"(\S+)\s+rc=(\d+)", ln)
        if m:
            out[m.group(1)] = int(m.group(2))
    return out


rc = rcs(CH / "exit_codes.txt")
rc.update(rcs(CTL / "exit_codes_ctl.txt"))


def muts(prefix, names):
    return ", ".join(f"`{n}` {rc[prefix + n]}" for n in names)


p1 = re.search(r"P1 (\w+): min fine slope ([\d.]+).*max rho\(1/256\) ([\d.e+-]+)", txt(CH / "p1_base.txt"))
p2 = txt(CH / "p2_as_written.txt")
rx = {(nu, g): float(v) for nu, g, v in re.findall(r"nu (0\.25|0\.1) m/r\s+(0\.0[12])\s.*R/x\^2 ([\d.]+)", p2)}
sl2 = re.findall(r"log-slope of R over m/r in \[0.005, 0.04\] = ([\d.]+)", p2)
p2n = txt(CH / "p2n_base.txt")
n_rel = re.findall(r"rel ([\d.e+-]+) / ([\d.e+-]+); residual log-slope in x ([\d.]+)", p2n)
p2s = txt(CH / "p2s_base.txt")
f2 = re.search(r"nu = 1/4: balance (-?[\d.]+)\s+published (-?[\d.]+)", p2s)
pt1 = txt(CTL / "pt1_base.txt")
pt1a = re.search(r"PT1a .* = ([\d.e+-]+) \(need <= ([\d.e+-]+)\)", pt1)
pt1b = re.search(r"\|ratio - 1\| ([\d.e+-]+) \(need <= ([\d.e+-]+)\)", pt1)
sch = re.search(r"^SCHOTT (PASS|FAIL)", txt(CTL / "schott_base.txt"), re.M)

print("| check | written | result | status | mutations (exit code) |")
print("|---|---|---|---|---|")
print(f"| P1 general frame = CM frame | before runs | {p1.group(1)}: min slope {p1.group(2)} (need 7.5), max rho {p1.group(3)} "
      f"| numerical evidence | {muts('p1_', ['acc1pn', 'acc25', 'acc35', 'cmq', 'cmA35', 'drop_repair'])}; "
      f"`acc35_tiny` {rc['p1_acc35_tiny']} (resolution probe, 0 by design) |")
print(f"| P2 as written | before runs | **FAIL**: R/x^2 {rx[('0.25', '0.01')]:.1f}, {rx[('0.25', '0.02')]:.1f} (nu 1/4), "
      f"{rx[('0.1', '0.01')]:.1f}, {rx[('0.1', '0.02')]:.1f} (nu 0.1) against 30; slope {sl2[0]}, {sl2[1]} | | exit {rc['p2_as_written']} |")
print(f"| P2s exact CM balance, 1PN-relative | post hoc, 02:00-02:15 PST | PASS; typed 2PN-relative coefficient {f2.group(1)} "
      f"against published {f2.group(2)} (nu 1/4) | checked symbolically | "
      f"{muts('p2s_', ['cmB25', 'cmB35', 'cmB1pn', 'cmA2', 'cmP2', 'energy1pn', 'energy2pn'])} |")
print(f"| P2n numeric 1PN coefficient + residual slope | post hoc, 02:00-02:15 PST | {'PASS' if rc['p2n_base'] == 0 else 'FAIL'}: "
      f"a1 rel {n_rel[0][0]} (nu 1/4), {n_rel[1][0]} (nu 0.1); residual slope {n_rel[0][2]}, {n_rel[1][2]} (need 2 +- 0.2) "
      f"| numerical evidence | {muts('p2n_', ['acc1pn', 'acc25v', 'acc35b', 'energy_v', 'resid_flux'])}; "
      f"`acc25` {rc['p2n_acc25']}, `energy1pn` {rc['p2n_energy1pn']} (cannot fire on a circular orbit, by design) |")
print(f"| PT1 planted reboost chain (positive masses, m/r 0.01) | before the control | PASS: PT1a {pt1a.group(1)} (need {pt1a.group(2)}), "
      f"PT1b abs(ratio - 1) {pt1b.group(1)} (need {pt1b.group(2)}) | numerical evidence | "
      f"`boost_nosim` {rc['pt1_boost_nosim']}, `boost_galilean` {rc['pt1_boost_galilean']}, `react_zero` {rc['pt1_react_zero']} |")
print(f"| Schott derivative at v = 0 (-(8/5) m1^2 m2^2 (m1-m2)^2 / r^6) | after the control | {sch.group(1)} | checked symbolically "
      f"| `schott_coef` {rc['schott_schott_coef']} |")
print(f"| rigid-pair control N, C, H | before the run (5.2) | **FAIL** (exit {rc['ctl_base']}) | numerical evidence "
      f"| `react_zero` {rc['ctl_react_zero']} (uninformative while the base fails) |")
print("| from-rest runs, toy comparison, Shirokov scaling | | not run (t1 ruling) | | |")
print()

ctl = txt(CTL / "ctl_base.txt")
rows = re.findall(r"eps ([\d.]+):.*?\n((?:    f .*\n)+)", ctl)
print("Control (V_thr = 0.02; Lambda = -dE_rest/(L0 dtau); f = dtau/T):")
print()
print("| eps | f | Lambda_on | Lambda_off | d/d0 (on) | eta (on) |")
print("|---|---|---|---|---|---|")
for eps, block in rows:
    for ln in block.splitlines():
        m = re.match(r"    f ([\d.]+) vthr 0\.02: tau .* d/d0 ([\d.]+) eta ([\d.]+)\s+Lambda_on (\S+) Lambda_off (\S+)", ln)
        if m:
            f, dd, eta, lon, loff = m.groups()
            print(f"| {eps} | {f} | {float(lon):.3g} | {float(loff):.3g} | {float(dd):.4f} | {float(eta):.3f} |")
for ln in ctl.splitlines():
    if ln.startswith("  C f 0.05") or ln.startswith("  N ("):
        print()
        print(ln.strip())
