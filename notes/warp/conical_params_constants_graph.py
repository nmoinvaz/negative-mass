#!/usr/bin/env python3
"""Graph of the contraction eps(eta) of Theorem E for the eight cases of #418.

usage: python3 -I conical_params_constants_graph.py <main log of the run of record> <output.svg>

Reads the eight "F_inf ... k' ... k'' ... eta1" lines that conical_params_constants.py prints (five digits) and draws
eps(eta) = k' sigma (2 ln eta + 3)/4 + k'' sigma^2/16 with sigma = eta^-2. The curve is a plot of the declared
constants; the certified claim is the log's eps(eta1) <= 1/2, not this picture.
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))  # in-repo copy, identical to the skill's
import data_graphs as dg  # noqa: E402

LINE = re.compile(r"F_inf (\S+)\s+C (\S+)\s+eta0 (\d+)\s+g_hi (\S+)\s+k_zeta (\S+)\s+k_g (\S+)\s+k1 (\S+)\s+"
                  r"k' (\S+)\s+k'' (\S+)\s+eps\(eta0\) (\S+)\s+eta1 (\d+)\s+\(declared (\d+)\) eps\(eta1\) (\S+)")


def load(path):
    rows, sha = [], ""
    for ln in open(path):
        if ln.startswith("conical_params_constants.py sha256"):
            sha = ln.split()[-1]
        m = LINE.search(ln)
        if m:
            f, C, eta0, ghi, kz, kg, k1, kp, kpp, e0, eta1, decl, e1 = m.groups()
            rows.append(dict(f=f, C=C, eta0=int(eta0), kz=float(kz), k1=float(k1), kp=float(kp), kpp=float(kpp),
                             e0=float(e0), eta1=int(eta1), e1=float(e1)))
    if len(rows) != 8:
        sys.exit("expected 8 case lines, found %d" % len(rows))
    return rows, sha


def short(v):
    """Tick label: plain below 1e4, 1e5 or 2e6 above."""
    if v < 1e4:
        return "%g" % v
    m, e = ("%.0e" % v).split("e")
    return "%se%d" % (m, int(e))


def eps(r, eta):
    s = eta ** -2.0
    return r["kp"] * s * (2 * math.log(eta) + 3) / 4 + r["kpp"] * s * s / 16


def main():
    rows, sha = load(sys.argv[1])
    rows.sort(key=lambda r: r["eta1"])
    W, H = 960, 520
    svg = dg.Svg(W)
    px, py, pw, ph = 86, 78, 740, 340
    lo_x, hi_x = 10, 1e7
    lo_y, hi_y = 1e-2, 1e4
    svg.text(16, 24, "Theorem E contraction eps(eta) = k' sigma (2 ln eta + 3)/4 + k'' sigma^2/16, eight cases", size=14,
             fill=dg.INK, weight="bold")
    svg.text(16, 42, "From the declared constants of the run of record; eta1 is the least integer with eps <= 1/2 "
             "(circle), eta0 = eta_R of section 6 (square)", size=11)
    xmap, ymap = dg.axes(svg, px, py, pw, ph, (lo_x, hi_x, "log"), (lo_y, hi_y, "log"), "eta = e^t",
                         "eps(eta), the factor in Xi <= eps Xi (lower is better)",
                         xfmt=short, yfmt=short)
    dg.better_hint(svg, px, py, pw, ph, "right", label="smaller eps", reverse=True)
    half = ymap(0.5)
    svg.line(px, half, px + pw, half, dg.INK, 1.5)
    svg.text(px + pw - 4, half - 5, "eps = 1/2", size=11, fill=dg.INK, anchor="end", weight="bold")
    items = []
    for i, r in enumerate(rows):
        col = dg.SERIES[i]
        x0, x1 = r["eta0"], min(hi_x, max(r["eta1"] * 8, r["eta0"] * 2))
        n = 120
        pts = []
        for k in range(n + 1):
            eta = x0 * (x1 / x0) ** (k / n)
            e = eps(r, eta)
            if lo_y <= e <= hi_y:
                pts.append((xmap(eta), ymap(e)))
        svg.add('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>'
                % (col, " ".join("%.1f,%.1f" % p for p in pts)))
        label = "F=%s C=%s" % (r["f"], r["C"])
        e0 = eps(r, r["eta0"])
        if lo_y <= e0 <= hi_y:
            dg.marker(svg, "square", xmap(r["eta0"]), ymap(e0), col,
                      "%s: eps(eta0 = %d) = %.4g" % (label, r["eta0"], e0))
        dg.marker(svg, "circle", xmap(r["eta1"]), ymap(r["e1"]), col,
                  "%s: eta1 = %d, eps(eta1) = %.4g" % (label, r["eta1"], r["e1"]))
        items.append((label, col))
    big = rows[-1]
    dg.callout(svg, xmap(big["eta1"]), ymap(big["e1"]), "eta1 = %d (eta_R %d)" % (big["eta1"], big["eta0"]),
               dx=-20, dy=-72)
    dg.legend(svg, px + pw, py + ph + 58, items[:4])
    dg.legend(svg, px + pw, py + ph + 76, items[4:])
    height = dg.footnote(svg, ["conical_params_constants.py sha256 %s" % sha[:16]], dg.host_specs(),
                         ["curves plot the declared constants printed to 5 digits; the certificate is the log's "
                          "eps(eta1) <= 1/2"], py + ph + 84, repo_url="https://github.com/nmoinvaz/negative-mass")
    with open(sys.argv[2], "w") as fh:
        fh.write(svg.finish(height))
    print("%-22s %9s %9s %11s %11s %11s %9s" % ("case", "eta0", "eta1", "k'", "k''", "eps(eta0)", "eta1/eta0"))
    for r in rows:
        print("%-22s %9d %9d %11.5g %11.5g %11.5g %9.2f" % ("F=%s C=%s" % (r["f"], r["C"]), r["eta0"], r["eta1"],
                                                            r["kp"], r["kpp"], r["e0"], r["eta1"] / r["eta0"]))


if __name__ == "__main__":
    main()
