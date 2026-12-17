"""Table I of Dzhunushaliev et al. 2008 (arXiv:0805.3211 v3), the numbers quoted in notes/literature.md (#18).
V = -phi^2/2 + Lambda phi^4/4 in units m = 1, so V(phi(0)) > 0 iff Lambda phi(0)^2 > 2, and V < 0 as phi -> 0.
Exit 1 if any row has V(phi(0)) <= 0 or a non-negative mass.   usage: python3 scalar_shell18_lit.py [--mutate=flip]
"""
import sys

ROWS = [(7.1312051565, 0.1, -23.8587), (5.09014118325, 0.3, -3.68446), (4.35754, 0.5, -1.85183),
        (3.478853, 1, -0.821492), (2.697266, 2, -0.391964), (2.288345, 3, -0.256198),
        (1.3326834, 10, -0.0755891), (0.6098228, 50, -0.0152216), (0.4324704, 100, -0.00756343),
        (0.1371201, 1000, -0.000753043)]
MUT = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0
vals = []
for phi0, lam, mass in ROWS:
    x = lam * phi0**2 * (0.01 if MUT == "flip" else 1.0)
    v0 = -phi0**2 / 2 + lam * phi0**4 / 4
    vals.append(x)
    ok = v0 > 0 and mass < 0 and x > 2
    bad += not ok
    print(f"Lambda {lam:7g}  phi(0) {phi0:.6g}  Lambda phi(0)^2 {x:8.3f}  V(phi(0)) {v0:+.4e}  M {mass:+.4e}  {'ok' if ok else 'FAIL'}")
print(f"Lambda phi(0)^2 in [{min(vals):.2f}, {max(vals):.2f}]")
print("mutation:", MUT)
sys.exit(1 if bad else 0)
