#!/usr/bin/env python3
"""Issue #486: the image pairs of the wide upper strip (Re in (-2.5, aL), Im in (omega/2, 3 omega/2)) of the l = 1, 2 ghost test field,
located by Delves-Lyness in the whole box, with the accounting count = zeros on the line Im = omega + 2 x pairs.

The determinant, the layouts and CLD's finder are those of ghost_dd.py (#350); this script only drives them. The odd sector has period
2 i omega in lambda, and zeros come in orbits under lambda -> conj(lambda) and lambda -> lambda + 2 i omega, so a zero off the line
Im = omega has an image conj(z) + 2 i omega in the same box (the pair) and a zero on the line is its own image. Run it with CLD's
interpreter from CLD's hp/ (as ghost_dd.sh's jobs):

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_pairs.py STATE [--M=N] --ell=L [--threads=2] [--kt=N] COMMAND

COMMANDS
  --locate --re=LO,HI --im=LO,HI | --imw=LO,HI (in units of omega) --data=DIR --tag=T      Delves-Lyness in the box (modecount_test_zeros.find, panels <= --panel, --gl nodes,
        --tol), the zeros polished by Newton, then the checks below. Evaluations of the determinant are cached in DIR/T_raw.jsonl (a
        record carries its layout and is refused by a run in another). Options:
        --plantpair=RE+IMj   plants the zero p and its image conj(p) + 2 i omega (each with its conjugate, as ghost_dd.py --plant), p in the
                             lower half (omega/2 < Im p < omega): +2 zeros in the box. May be repeated.
        --plantline=RE       plants a zero at RE + i omega (+1). May be repeated.
        --expectN=N          the winding of g the box must give (P2)
        --ref=RE+IMj         a zero the box must contain to --reftol (default 1e-9) (P8); may be repeated
        --lines=RE,RE        the zeros on the line (to --linetol, default 1e-8), real parts (P4)
        --npairs=N           the number of off-line pairs (P5)
        --ptol=1e-9          the planted zeros' tolerance (P3); --symtol=1e-9 the image tolerance (P5)
        --mutate=NAME        noimage | wrongimage | shiftref | lineshift | coarse | fakepole (README section 6)
  --refine=TAG --data=DIR --tag=T [--which=pairs|unpaired|all] [--pairtol=1e-6] [--samebar=1e-8] [--half=0.02] [--kt60] [--kt60bar=1e-9] [--symtol=1e-9]
        the zeros of the plain run TAG (an M 32 record in DIR/pairs.jsonl) at this layout: H1 polish (same zero within --samebar), H2 a small box around each
        (N = 1, the box's zero equals the polish to 1e-9), H3 the image offset of the pair, H4 the polish at kt 60
  --period=RE,IM                 polishes z = RE + IM i and its image conj(z) + 2 i omega at this layout (--data, --tag) and prints the offset
                                 of the second from conj(first) + 2 i omega: how well the numerical determinant keeps the symmetry

Checks (a `CHECK` line each; the exit status is 1 if one fails):
  P1 find     the argument resolved, every zero converged, inside the box, distinct, within 1e-3 of its estimate
  P2 count    the box's winding of g is --expectN
  P3 planted  every planted zero in the box is among the found zeros to --ptol
  P4 lines    the zeros on the line (|Im - omega| <= 1e-7): their number is len(--lines), each equals one of --lines to --linetol
  P5 pairs    the zeros off the line are --npairs pairs, each member the image of the other to --symtol
  P6 poles    no zero within 1e-3 of a candidate pole (a cancelled pole, not a zero of det)
  P7 account  N = zeros on the line + 2 x pairs (skipped with --noaccount, as in the small boxes of --refine)
"""
import cmath
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402

MUTS = ("noimage", "wrongimage", "shiftref", "lineshift", "coarse", "fakepole")


def load_cache(path, layout):
    raw = {}
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            if r.get("layout") != layout:
                raise SystemExit(f"{path} holds evaluations of layout {r.get('layout')}, not this run's {layout}")
            raw[(r["re"], r["im"])] = r
    return raw


def analyse(rec, om, plants_in_box, opts, log, refs=()):
    """the checks P1 .. P7 on the record of find; returns (list of (id, ok, detail), summary dict)"""
    mut = opts.get("mutate")
    ptol, symtol, linetol = float(opts.get("ptol", 1e-9)), float(opts.get("symtol", 1e-9)), float(opts.get("linetol", 1e-8))
    zs = [complex(*q["z"]) for q in rec["zeros"]]
    out = []
    # P1
    out.append(("P1 find", not rec["fails"], "; ".join(rec["fails"]) if rec["fails"] else f"{len(zs)} zeros, N = {rec['N']}, max step {rec['max_step']:.3f} rad"))
    # P2
    if "expectN" in opts:
        out.append(("P2 count", rec["N"] == int(opts["expectN"]), f"N = {rec['N']}, expected {opts['expectN']}"))
    # P3
    if plants_in_box:
        det_ = []
        for p in plants_in_box:
            ref = p + (1e-6 if mut == "shiftref" else 0.0)
            d = min([abs(z - ref) for z in zs] + [9.0])
            det_.append((p, d))
        ok = all(d <= ptol for _, d in det_)
        out.append(("P3 planted", ok, "; ".join(f"{p:.6f}: {d:.1e}" for p, d in det_) + f" (limit {ptol:.0e})"))
    # P8: reference zeros (the polished zero a small box is drawn around)
    if refs:
        rt = float(opts.get("reftol", 1e-9))
        dd = [(r, min([abs(complex(*q["z"]) - (r + (1e-6 if mut == "shiftref" else 0.0))) for q in rec["zeros"]] + [9.0])) for r in refs]
        out.append(("P8 ref", all(d <= rt for _, d in dd), "; ".join(f"{r:.12f}: {d:.1e}" for r, d in dd) + f" (limit {rt:.0e})"))
    # P4, P5 (the classes)
    line = [z for z in zs if abs(z.imag - om) <= 1e-7]
    off = [z for z in zs if abs(z.imag - om) > 1e-7]
    if "lines" in opts:
        exp = [float(v) + (1e-3 if mut == "lineshift" else 0.0) for v in opts["lines"].split(",") if v]
        errs = [min([abs(z - complex(e, om)) for z in line] + [9.0]) for e in exp]
        ok = len(line) == len(exp) and all(e <= linetol for e in errs)
        out.append(("P4 lines", ok, f"{len(line)} on the line (expected {len(exp)}), Im - omega {', '.join(f'{z.imag - om:+.1e}' for z in line)}; "
                    f"distance to the expected {', '.join(f'{e:.1e}' for e in errs)} (limit {linetol:.0e})"))
    lo = sorted([z for z in off if z.imag < om], key=lambda z: z.real)
    hi = sorted([z for z in off if z.imag > om], key=lambda z: z.real)
    offs, used = [], set()
    for z in lo:
        best = min(((abs(w - (z.conjugate() + 2j * om)), j) for j, w in enumerate(hi) if j not in used), default=(9.0, None))
        if best[1] is not None:
            used.add(best[1])
        offs.append(best[0])
    npairs = len(lo) if len(lo) == len(hi) else -1
    if "npairs" in opts:
        ok = npairs == int(opts["npairs"]) and all(o <= symtol for o in offs) and (npairs >= 0)
        out.append(("P5 pairs", ok, f"{len(lo)} below and {len(hi)} above the line (expected {opts['npairs']} pairs); image offsets "
                    f"{', '.join(f'{o:.1e}' for o in offs) or '-'} (limit {symtol:.0e})"))
    # P6
    near = [(complex(*q["z"]), q["nearest_candidate_pole"]) for q in rec["zeros"] if q["nearest_candidate_pole"] < 1e-3]
    out.append(("P6 poles", not near, "none within 1e-3 of a candidate pole" if not near else f"within 1e-3 of a candidate pole: {near}"))
    # P7 (not for the small boxes of --refine, which hold one member of a pair)
    acc = len(line) + 2 * max(npairs, 0)
    if "noaccount" not in opts:
        out.append(("P7 account", rec["N"] == acc and npairs >= 0, f"N = {rec['N']} = {len(line)} on the line + 2 x {max(npairs, 0)} pairs = {acc}"))
    summary = dict(line=[[z.real, z.imag] for z in sorted(line, key=lambda z: z.real)],
                   lower=[[z.real, z.imag] for z in lo], upper=[[z.real, z.imag] for z in hi], image_offsets=offs, npairs=npairs)
    return out, summary


def cmd_locate(st, det, opts, multi, log, refs=()):
    from modecount_test_zeros import find, wrap
    from modecount_common import horizon_poles
    mut = opts.get("mutate")
    if mut is not None and mut not in MUTS:
        raise SystemExit(f"unknown mutation {mut}")
    om = st.omega
    refs = list(refs) + [complex(s_.replace(" ", "")) for s_ in multi.get("ref", [])]
    r0, r1 = (float(v) for v in opts["re"].split(","))
    i0, i1 = ((float(v) * om for v in opts["imw"].split(",")) if "imw" in opts else (float(v) for v in opts["im"].split(",")))
    box = (r0, r1, i0, i1)
    panel, ng, tol = float(opts.get("panel", 0.5)), int(opts.get("gl", 8)), float(opts.get("tol", math.pi / 4))
    if mut == "coarse":
        panel, ng, tol = 3.0, 3, 1e9      # one panel of three nodes per edge, no halving: the self-test's control
    plants, plants_in_box = [], []
    for s in multi.get("plantpair", []):
        p = complex(s.replace(" ", ""))
        if not (om / 2 < p.imag < om):
            raise SystemExit(f"plantpair {p}: Im must lie in (omega/2, omega) = ({om / 2:.4f}, {om:.4f})")
        img = complex(p.real, 2 * om - p.imag)
        plants += [p] if mut == "noimage" else [p, img + (1e-6 if mut == "wrongimage" else 0.0)]
        plants_in_box += [p, img]
    for s in multi.get("plantline", []):
        q = complex(float(s), om)
        plants.append(q)
        plants_in_box.append(q)
    for q in plants_in_box:
        if not (r0 < q.real < r1 and i0 < q.imag < i1):
            log(f"warning: planted zero {q} is not in the box")
    data, tag = opts["data"], opts["tag"]
    os.makedirs(data, exist_ok=True)
    kt = int(opts["kt"]) if "kt" in opts else st.meta.get("kt", 36)
    layout = f"{G.sha1(st.path)}_M{st.M}_l{det.ell}_kt{kt}"
    raw_path = os.path.join(data, f"{tag}_raw.jsonl")
    raw = load_cache(raw_path, layout)
    rf = open(raw_path, "a")
    ymax = max(abs(i0), abs(i1))
    Q = [p for _, p in horizon_poles(st) if abs(p.imag) < ymax + 3 * om]
    if mut == "fakepole":
        Q = Q + [complex(0.5 * (r0 + r1), 0.5 * (i0 + i1) + 0.1234)]    # a factor (lambda - q) that is no pole of det: a spurious zero of g inside the box
    Qset = set(Q)
    nev = [0, 0.0]
    t0 = time.time()

    def lng(lam):
        key = (float(lam.real), float(lam.imag))
        if key not in raw:
            t = time.time()
            la, arg, pmin, pmax = det(key[0], key[1])
            r = dict(re=key[0], im=key[1], lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(time.time() - t, 2), layout=layout)
            raw[key] = r
            rf.write(json.dumps(r) + "\n")
            rf.flush()
            nev[0] += 1
            nev[1] += time.time() - t
            if nev[0] % 20 == 0:
                log(f"    {nev[0]} evaluations, {nev[1] / nev[0]:.1f} s each")
        r = raw[key]
        for pz in plants:
            if lam in (pz, pz.conjugate()):
                return complex(-math.inf, 0.0)
        if lam in Qset:         # on a factor multiplied out (only the `fakepole` mutation: Newton can land on it): g = 0
            return complex(-math.inf, 0.0)
        v = complex(r["lnabs"], r["arg"]) + sum(cmath.log(lam - p) for p in Q)
        for pz in plants:
            v += cmath.log(lam - pz) + cmath.log(lam - pz.conjugate())
        return complex(v.real, wrap(v.imag))

    log(f"box Re {r0} .. {r1}, Im {i0} .. {i1} (omega {om:.9f}); panels <= {panel}, {ng} nodes, tol {tol:.3f}; layout {layout}; mutate {mut}; "
        f"planted {[f'{p:.6f}' for p in plants_in_box]}; {len(Q)} candidate poles multiplied out")
    rec, fails = find(lng, box, panel, ng, tol, log=log, poles=Q)
    rec["fails"] = fails
    checks, summary = analyse(rec, om, plants_in_box, opts, log, refs)
    bad = 0
    for name, ok, detail in checks:
        log(f"CHECK {name} {'PASS' if ok else 'FAIL'}: {detail}")
        bad += 0 if ok else 1
    out = dict(tag=tag, state=os.path.basename(opts["state"]), D=st.D, M=st.M, ell=det.ell, kt=kt, omega=om, box=list(box), panel=panel, gl=ng, tol=tol,
               mutate=mut, plants=[[p.real, p.imag] for p in plants_in_box], refs=[[r.real, r.imag] for r in refs], N=rec["N"], max_step=rec["max_step"], panels=rec["panels"],
               zeros=rec["zeros"], summary=summary, checks=[[n, bool(o), d] for n, o, d in checks], evaluations=nev[0], sec=round(time.time() - t0, 1),
               time=time.strftime("%Y-%m-%d %H:%M:%S"))
    with open(os.path.join(data, "pairs.jsonl"), "a") as fo:
        fo.write(json.dumps(out) + "\n")
    log(f"{nev[0]} new evaluations, {time.time() - t0:.0f} s; {'PASS' if not bad else f'FAIL ({bad} checks)'}")
    return 1 if bad else 0


def cmd_period(st, det, opts, log):
    om = st.omega
    re_, im_ = (float(v) for v in opts["period"].split(","))
    z = complex(re_, im_)
    zi = complex(re_, 2 * om - im_)
    base = dict(opts, state=os.path.basename(opts["state"]))
    za, sa = G.cmd_polish(st, det, z, dict(base, tag=opts["tag"] + "_a"), log)
    zb, sb = G.cmd_polish(st, det, zi, dict(base, tag=opts["tag"] + "_b"), log)
    off = abs(zb - (za.conjugate() + 2j * om))
    log(f"PERIOD z {za.real:+.13f} {za.imag:+.13f}i ({sa}); image start conj(z) + 2 i omega polished to {zb.real:+.13f} {zb.imag:+.13f}i ({sb}); "
        f"offset from conj(z) + 2 i omega = {off:.2e}; omega {om:.12f}")
    return 0 if sa == sb == "converged" else 1


def last_record(path, tag):
    """the last record of pairs.jsonl with this cache tag, no mutation, no planted zero (the plain run of record)"""
    rec = None
    for line in open(path):
        r = json.loads(line)
        if r["tag"] == tag and r["mutate"] is None and not r["plants"]:
            rec = r
    if rec is None:
        raise SystemExit(f"no plain record of tag {tag} in {path}")
    return rec


def cmd_refine(st, det, opts, log):
    """The zeros of a plain M 32 record (--refine=TAG; the members of its image pairs, matched to --pairtol; --which=unpaired adds the unmatched off-line zeros, all the line zeros) at this layout:
      H1 the polish of each from its M 32 value converges and stays within --samebar of it (the same zero);
      H2 a box of half-width --half around the polished zero: N = 1 and its own Delves-Lyness + Newton zero equals the polish to --reftol (P8);
      H3 each member of an off-line pair is the image of the other, conj(z) + 2 i omega, to --symtol;
      H4 the polish at --kt60 = 60 moves the first zero by at most --kt60bar."""
    rec = last_record(os.path.join(opts["data"], "pairs.jsonl"), opts["refine"])
    sm = rec["summary"]
    lo0, hi0 = [complex(*z) for z in sm["lower"]], [complex(*z) for z in sm["upper"]]
    om0 = rec["omega"]
    ptol = float(opts.get("pairtol", 1e-6))
    pairs, unpaired, used = [], [], set()
    for z in lo0:      # the members of a pair: z below the line and a zero within --pairtol of conj(z) + 2 i omega above it
        best = min(((abs(w - (z.conjugate() + 2j * om0)), j) for j, w in enumerate(hi0) if j not in used), default=(9.0, None))
        if best[1] is not None and best[0] <= ptol:
            used.add(best[1])
            pairs += [z, hi0[best[1]]]
        else:
            unpaired.append(z)
    unpaired += [w for j, w in enumerate(hi0) if j not in used]
    if unpaired:
        log(f"unpaired off-line zeros of the M {rec['M']} record (not refined; --which=unpaired adds them): {[f'{z:.9f}' for z in unpaired]}")
    zs0 = pairs + (unpaired if opts.get("which") == "unpaired" else []) + ([complex(*z) for z in sm["line"]] if opts.get("which") == "all" else [])
    om = st.omega
    samebar, symtol = float(opts.get("samebar", 1e-8)), float(opts.get("symtol", 1e-9))
    half, kt60bar = float(opts.get("half", 0.02)), float(opts.get("kt60bar", 1e-9))
    mut = opts.get("mutate")
    base = dict(opts, state=os.path.basename(opts["state"]))
    checks, zs = [], []
    for k, z0 in enumerate(zs0):
        z, status = G.cmd_polish(st, det, z0, dict(base, tag=f"{opts['tag']}_z{k}"), log)
        zs.append(z)
        checks.append((f"H1 polish z{k}", status == "converged" and abs(z - z0) <= samebar,
                       f"{status}; from the M {rec['M']} zero {z0:.12f}: moved {abs(z - z0):.2e} (limit {samebar:.0e}); {z:.13f}"))
    for k, z in enumerate(zs):
        o = dict(opts, re=f"{z.real - half},{z.real + half}", im=f"{z.imag - half},{z.imag + half}", tag=f"{opts['tag']}_box{k}", expectN="1",
                 panel=str(opts.get("boxpanel", 0.5)))
        o.pop("imw", None)
        for key in ("lines", "npairs", "plantpair", "plantline"):
            o.pop(key, None)
        o["ptol"] = "1e-9"
        o["noaccount"] = "1"
        sub = G_box(st, det, o, log, [z])
        checks.append((f"H2 box z{k}", sub == 0, f"half-width {half}: N = 1, the zero within {opts.get('reftol', 1e-9)} of the polish (the run's CHECK lines above)"))
    if len(zs) >= 2 and opts.get("which") not in ("all", "unpaired"):
        lo = [z for z in zs if z.imag < om]
        hi = [z for z in zs if z.imag > om]
        offs = [min([abs(w - (z.conjugate() + 2j * om)) for w in hi] + [9.0]) for z in lo]
        checks.append(("H3 image", len(lo) == len(hi) and all(o <= symtol for o in offs), f"offsets {', '.join(f'{o:.1e}' for o in offs)} (limit {symtol:.0e})"))
    if "kt60" in opts and zs:
        det60 = G.Det(st, G.make_gd(st, int(opts.get("threads", 2)), kt=60), det.ell, det.qy, 0)
        z60, s60 = G.cmd_polish(st, det60, zs[0], dict(base, kt="60", tag=f"{opts['tag']}_kt60"), log)
        checks.append(("H4 kt60", s60 == "converged" and abs(z60 - zs[0]) <= kt60bar, f"{s60}; kt 60 moves z0 by {abs(z60 - zs[0]):.2e} (limit {kt60bar:.0e})"))
    bad = 0
    for name, ok, detail in checks:
        log(f"CHECK {name} {'PASS' if ok else 'FAIL'}: {detail}")
        bad += 0 if ok else 1
    with open(os.path.join(opts["data"], "refine.jsonl"), "a") as fo:
        fo.write(json.dumps(dict(tag=opts["tag"], from_tag=opts["refine"], state=os.path.basename(opts["state"]), D=st.D, M=st.M, ell=det.ell, omega=om,
                                 mutate=mut, start=[[z.real, z.imag] for z in zs0], zeros=[[z.real, z.imag] for z in zs],
                                 checks=[[n, bool(o), d] for n, o, d in checks], time=time.strftime("%Y-%m-%d %H:%M:%S"))) + "\n")
    return 1 if bad else 0


def G_box(st, det, o, log, refs):
    """one small-box run of cmd_locate; the quiet rc"""
    return cmd_locate(st, det, o, {}, log, refs=refs)


def main():
    G.boot()
    args, opts, multi = G.parse(sys.argv[1:])
    state = args[0]
    threads = int(opts.get("threads", 2))
    ell = int(opts.get("ell", 1))
    t0 = time.time()
    log = lambda m: print(m, flush=True)
    print("-- env: " + G.envline(state), flush=True)
    from modecount_common import setup
    st = setup(state, M=int(opts["M"]) if "M" in opts else None, threads=threads, log=log)
    kt = int(opts["kt"]) if "kt" in opts else None
    gd = G.make_gd(st, threads, kt=kt)
    print(f"D {st.D} M {st.M} K {st.K} |F| {st.F:.1e} Delta {st.Delta:.12f} omega {st.omega:.9f} ell {ell} kt {kt or st.meta.get('kt', 36)} threads {threads} "
          f"(setup {time.time() - t0:.0f} s)", flush=True)
    det = G.Det(st, gd, ell, True if "qy" in opts else None, 0)
    rc = 0
    o = dict(opts, state=state)
    if "locate" in opts:
        rc |= cmd_locate(st, det, o, multi, log)
    if "period" in opts:
        rc |= cmd_period(st, det, o, log)
    if "refine" in opts:
        rc |= cmd_refine(st, det, o, log)
    print(f"exit {rc}  ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
