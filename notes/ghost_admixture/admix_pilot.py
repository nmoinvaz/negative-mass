#!/usr/bin/env python3
"""Cost projection from the pilot (design §7).

    python3 admix_pilot.py PILOT.jsonl [--dx=1e-4] [--limit=48]

Reads the pilot's evaluations (B = 0 bisection at dx), takes the mean wall time of its last ten evaluations separately
for collapsing (status 1, 2) and non-collapsing ones, and applies

    t(dx')  = t_pilot * dx / dx'
    wall    = (1/2) * sum over (family, dx') of [ n_c t_c(dx') + n_s t_s(dx') ],   n_c = n_s = 18 + (jmax + 1)

for four families and dx' in {2e-4, 1e-4, 5e-5} (jmax 12, 16, 16), then adds the planted check at dx (11 bisections of
the pilot's length: 7 for the check, 4 for its two mutations). Exit 0 when the projected wall is within the limit
(hours, default 48), 3 when it is above.
"""
import json
import sys


def parse(argv):
    return dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)


def main():
    o = parse(sys.argv[1:])
    path = [a for a in sys.argv[1:] if not a.startswith("--")][0]
    dx0, limit = float(o.get("dx", 1e-4)), float(o.get("limit", 48))
    recs = [json.loads(x) for x in open(path) if x.strip()]
    ev = [r for r in recs if r.get("kind") == "eval"]
    last = ev[-10:]
    col = [r["wall"] for r in last if r["status"] in (1, 2)]
    sub = [r["wall"] for r in last if r["status"] == 0]
    if not col or not sub:
        col = [r["wall"] for r in ev if r["status"] in (1, 2)]
        sub = [r["wall"] for r in ev if r["status"] == 0]
        print("last ten evaluations lack one class; all evaluations used for the means")
    tc, ts = sum(col) / len(col), sum(sub) / len(sub)
    tot = sum(r["wall"] for r in ev)
    print(f"pilot: {len(ev)} evaluations, {tot:.0f} s of evaluation wall ({tot / 3600:.2f} h)")
    print(f"mean wall at dx {dx0:g}: collapsing {tc:.1f} s ({len(col)} runs), non-collapsing {ts:.1f} s ({len(sub)} runs)")
    cpu = 0.0
    print(f"{'dx':>8} {'jmax':>5} {'n_c = n_s':>10} {'t_c (s)':>9} {'t_s (s)':>9} {'CPU per family (h)':>19}")
    for dx, jmax in ((2e-4, 12), (1e-4, 16), (5e-5, 16)):
        n = 18 + jmax + 1
        c, s = tc * dx0 / dx, ts * dx0 / dx
        h = n * (c + s) / 3600
        cpu += 4 * h
        print(f"{dx:>8g} {jmax:>5d} {n:>10d} {c:>9.1f} {s:>9.1f} {h:>19.2f}")
    plant = 11 * tot / 3600
    print(f"families: {cpu:.1f} CPU h for 4 families; planted check at dx {dx0:g}: {plant:.1f} CPU h")
    wall = 0.5 * (cpu + plant)
    print(f"projected wall with two processes: {wall:.1f} h; limit {limit:g} h; D = 5 not included")
    sys.exit(0 if wall <= limit else 3)


if __name__ == "__main__":
    main()
