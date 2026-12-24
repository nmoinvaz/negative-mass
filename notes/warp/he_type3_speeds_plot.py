#!/usr/bin/env python3
"""Graph of the certified Type III count along the speed (issue #137).

    he_type3_speeds_plot.py --jsonl F1 F2 ... --brackets brackets.json --out he_type3_speeds.svg

Reads the records written by he_type3_speeds.py --run and --bisect, draws one panel per wall (certified count against the
speed v, log axis; unresolved speeds as crosses on the bottom row), marks each section 5 turning point, and prints the same
numbers as a table. Drawing primitives are the vendored data_graphs.py.
"""
import json
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, marker  # noqa: E402
import he_type3_speeds as S  # noqa: E402

WIDTH, PANEL_H, LEFT, PLOT_W = 900, 190, 78, 770
REPO_URL = "https://github.com/nmoinvaz/negative-mass"
SLOT = {"Le": 0, "Rodal": 1}
UNRESOLVED_SLOT = 7


def decade_label(v):
    return ("%g" % v) if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else ""


def load(paths):
    return S.read_records(paths)


def commit():
    try:
        return subprocess.check_output(["git", "-C", S.HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
    except (subprocess.SubprocessError, OSError):
        return "unknown"


def panel(svg, top, name, recs, brs):
    rs = sorted((r_ for r_ in recs if r_["wall"] == name), key=lambda r_: float(r_["v_dec"]))
    counts = [r_["count"] for r_ in rs if r_["status"] == "certified"]
    ymax = max(counts + [3]) + 1
    vlo = 10 ** math.floor(math.log10(min(float(r_["v_dec"]) for r_ in rs)))
    vhi = 10 ** math.ceil(math.log10(max(float(r_["v_dec"]) for r_ in rs)))
    sig, rb = S.WALLS[name]
    y0 = caption(svg, LEFT, top, "%s wall (sigma = %d, R_b = %d, sigma R_b = %d)" % (name, sig, rb, sig * rb),
                 "certified count of Type III points along the speed v; crosses are speeds the cover did not resolve")
    xmap, ymap = axes(svg, LEFT, y0, PLOT_W, PANEL_H, (vlo, vhi, "log"), (0, ymax), "speed v (units of c)",
                      "Type III points", xfmt=decade_label, yfmt=lambda v: "%d" % v)
    turn = float(S.TURN[name])
    svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="4 3"/>' % (
        xmap(turn), y0, xmap(turn), y0 + PANEL_H, INK))
    for r_ in rs:
        v = float(r_["v_dec"])
        if r_["status"] == "certified":
            tip = "%s v = %s: count %d, certified (%.0f s)" % (name, r_["v_dec"], r_["count"], r_["secs"])
            marker(svg, "circle", xmap(v), ymap(r_["count"]), SERIES[SLOT[name]], tip)
        else:
            tip = "%s v = %s: %s" % (name, r_["v_dec"], r_["status"])
            marker(svg, "cross", xmap(v), ymap(0.0), SERIES[UNRESOLVED_SLOT], tip)
    for b in brs.get(name, []):
        mid = math.sqrt(float(b["lo"]) * float(b["hi"]))
        callout(svg, xmap(mid), ymap((b["n_lo"] + b["n_hi"]) / 2), "count %d to %d in [%s, %s]" % (b["n_lo"], b["n_hi"], b["lo"], b["hi"]),
                dx=-28, dy=-34)
    svg.text(xmap(turn) + 6, y0 + 12, "section 5: end of branch A at v = %s" % S.TURN[name], size=10, fill=INK_SOFT)
    return y0 + PANEL_H + 56


def table(recs, brs):
    out = []
    for name in S.WALLS:
        rs = sorted((r_ for r_ in recs if r_["wall"] == name), key=lambda r_: float(r_["v_dec"]))
        out.append("%s: %d speeds" % (name, len(rs)))
        out.append("| v | status | count |")
        out.append("|---|---|---|")
        for r_ in rs:
            out.append("| %s | %s | %s |" % (r_["v_dec"], r_["status"], r_["count"] if r_["count"] is not None else "-"))
        for b in brs.get(name, []):
            out.append("bracket: count %d at v = %s, count %d at v = %s; section 5 turning point %s" % (
                b["n_lo"], b["lo"], b["n_hi"], b["hi"], S.TURN[name]))
    return "\n".join(out)


def main():
    args = sys.argv[1:]
    jsonl, out, brp = [], "he_type3_speeds.svg", None
    mode = None
    for a in args:
        if a in ("--jsonl", "--out", "--brackets"):
            mode = a
        elif mode == "--jsonl":
            jsonl.append(a)
        elif mode == "--out":
            out = a
        elif mode == "--brackets":
            brp = a
    recs = load(jsonl)
    brs = json.load(open(brp)) if brp else {}
    svg = Svg(WIDTH)
    top = 24
    for name in S.WALLS:
        top = panel(svg, top, name, recs, brs)
    unresolved = sum(1 for r_ in recs if r_["status"] != "certified")
    warnings = ["%d speeds unresolved" % unresolved] if unresolved else []
    hosts = {r_.get("host") for r_ in recs} - {None}
    sources = ["he_type3_speeds.py %s" % commit(), "he_type3_count.py (interval cover, mpmath iv)"]
    height = footnote(svg, sources, "%s, %s" % (", ".join(sorted(hosts)), host_specs()), warnings, top, repo_url=REPO_URL)
    with open(out, "w") as fh:
        fh.write(svg.finish(height))
    print(table(recs, brs))


if __name__ == "__main__":
    main()
