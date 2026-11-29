#!/usr/bin/env python3
"""Modular cofactors, CRT and rational reconstruction of a unit certificate for #157's numerator ideals (issue #175).

The ideals live in Q[s, u0..u4] (three_scalars_ideal.py, read only): R2 (the numerators at theta_0 = pi/2 and at
(c, S) = (3/5, 4/5), with 1 - s u1), R3 = J_all (every coefficient of c^k and S c^k of every N'_ab, with 1 - s u1) and
K22 = I22 (the five N'_22 coefficients, with 1 - s u1). Modulo a prime Singular's `liftstd` gives cofactors T_i with
sum_i T_i f_i = kappa_p, a nonzero constant. The steps:

  emit     regenerate the generators from three_scalars_ideal.py; write one Singular input per (case, prime)
  (runs)   Singular 4.4.1 at nice 10, one run per input (run_one.sh in the raw folder): .out, .err, .time, .rc
  check    read the finished runs; divide each run's cofactors by kappa_p; keep the runs whose cofactors have the same
           supports; CRT; rational reconstruction; stabilization (the reconstruction from K - 1 primes equals the one
           from K primes); write the certificate; parse it back from its text and check sum c_i f_i = kappa != 0 exactly
           over Q in sympy, with the generators regenerated again

Planted cases, run through the same code before the wall:
  PLANT   four generators with a hand-written certificate (60-bit constants, mixed by a unitriangular matrix)
  PLANT2  five random small generators with a nontrivial Groebner path; Singular's own liftstd over Q is the reference

    python3 three_scalars_cert.py emit  --case=PLANT2 --primes=24 [--first=0] [--qlift]
    python3 three_scalars_cert.py check [--case=PLANT,PLANT2,R2] [--raw=DIR]          (checks, no Singular needed)
    python3 three_scalars_cert.py check --mutate=NAME [--case=...]                    (one control; exit 1 if it fires)
    python3 three_scalars_cert.py controls [--case=...]                                (every control, FIRED / SILENT)
"""
import hashlib
import itertools
import json
import os
import random
import re
import subprocess
import sys
import time
from fractions import Fraction
from math import gcd, isqrt

import sympy as sp
from sympy import QQ

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import three_scalars_ideal as t157  # noqa: E402  (read only: numerators, ideals, Singular syntax, parser)

RAW = os.path.expanduser("~/Source/negative-mass-raw/I175-rpi5")
NAMES = ["s"] + t157.JV
Rs = t157.Rs
T0 = time.time()


def prime_list(n, start=2147483647):
    """The n largest primes below `start` (default 2^31 - 1, itself prime and excluded): 2147483629, 2147483587, ...
    Singular 4.4.1 takes characteristics up to 2^31 - 1."""
    out, q = [], start
    while len(out) < n:
        q = int(sp.prevprime(q))
        out.append(q)
    return out


# ---------------------------------------------------------------------------------------------------------------
# The cases
# ---------------------------------------------------------------------------------------------------------------
def plant_gens():
    """PLANT: base generators g1 = 1 - s u1, g2 = Q u1 - P, g3 = u0 - B, g4 = u0 u1 - A with 60-bit odd P, Q, B, A and the
    hand-written certificate g4 - u1 g3 - (B/Q) g2 = B P / Q - A =: kappa. They are mixed by f = L U g (L, U random
    unitriangular matrices with entries of degree <= 1, integer coefficients in [-3, 3]); the certificate transforms by
    the exact inverse. Returns (gens, known cofactors, kappa)."""
    rnd = random.Random(175)
    P, Q, B, A = (rnd.getrandbits(60) | 1 for _ in range(4))
    g = [1 - t157.s_ * t157.u1, Q * t157.u1 - P, t157.u0 - B, t157.u0 * t157.u1 - A]
    base = [Rs.zero, -QQ(B, Q), -t157.u1, Rs.one]
    kappa = QQ(B * P, Q) - A
    assert sum((c * f for c, f in zip(base, g)), Rs.zero) == kappa and kappa != 0
    atoms = [Rs.one, t157.s_, t157.u0, t157.u1, t157.u2, t157.u3, t157.u4]

    def entry():
        return sum((rnd.randint(-3, 3) * m for m in atoms if rnd.random() < 0.4), Rs.zero)

    n = 4
    L = [[Rs.one if i == j else (entry() if i > j else Rs.zero) for j in range(n)] for i in range(n)]
    U = [[Rs.one if i == j else (entry() if i < j else Rs.zero) for j in range(n)] for i in range(n)]
    M = [[sum((L[i][k] * U[k][j] for k in range(n)), Rs.zero) for j in range(n)] for i in range(n)]
    f = [sum((M[i][j] * g[j] for j in range(n)), Rs.zero) for i in range(n)]
    Mi = sp.Matrix(n, n, lambda i, j: M[i][j].as_expr()).inv().applyfunc(sp.expand)
    Minv = [[Rs.from_expr(Mi[i, j]) if Mi[i, j] != 0 else Rs.zero for j in range(n)] for i in range(n)]
    known = [sum((base[j] * Minv[j][i] for j in range(n)), Rs.zero) for i in range(n)]
    assert sum((c * x for c, x in zip(known, f)), Rs.zero) == kappa
    return [(f"p{i + 1}", x) for i, x in enumerate(f)], known, kappa


def plant2_gens():
    """PLANT2: five random polynomials in (s, u0, u1, u2) of degree <= 2, four monomials each plus a constant in [1, 9],
    coefficients in [-9, 9] (seed 1). A unit ideal (checked by Singular over Q, 0.1 s): kappa has 186 digits, so the
    modular reconstruction needs about 40 primes. Its Groebner path is nontrivial."""
    rnd = random.Random(1)
    mons = [m for m in itertools.product(range(3), repeat=4) if 0 < sum(m) <= 2]
    out = []
    for i in range(5):
        p = Rs.zero
        for m in rnd.sample(mons, 4):
            term = Rs.one
            for v, e in zip(Rs.gens[:4], m):
                term = term * v**e
            p += rnd.randint(-9, 9) * term
        p += rnd.randint(1, 9)
        out.append((f"q{i + 1}", p))
    return out


def regen(case):
    """[(label, poly in Rs)]: the generators of a case, the saturation 1 - s u1 last for the wall cases."""
    if case == "PLANT":
        return plant_gens()[0]
    if case == "PLANT2":
        return plant2_gens()
    t157.MUT = None
    Q = t157.load_numerators()
    rung = {"R2": "R2", "R3": "R3", "K22": "Rk22"}[case]
    return t157.rung_gens(Q, rung) + [("sat", t157.SAT)]


def gens_sha(gens):
    return hashlib.sha256(t157.gens_text(gens).encode()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------
# Singular inputs
# ---------------------------------------------------------------------------------------------------------------
def sing_program(gens, p, kind="lift"):
    """liftstd in characteristic p (p = 0: over Q). Prints the elapsed time, G[1], kappa = sum I[i] T[i,1], the term counts
    and the cofactors, one per line. kind "std": only `std` (G[1], size, dim), the unit-ideal test modulo p."""
    src = f"short = 0;\nring R = {p},(" + ",".join(NAMES) + "),dp;\noption(redSB);\n"
    src += "ideal I = " + ",\n  ".join(t157.sing_poly(g) for _, g in gens) + ";\n"
    if kind == "std":
        return src + """
int t0 = rtimer;
ideal G = std(I);
print("STD_SECONDS " + string(rtimer - t0));
print("G1 " + string(G[1]) + " size " + string(size(G)) + " dim " + string(dim(G)));
quit;
"""
    src += """
int t0 = rtimer;
matrix T;
ideal G = liftstd(I, T);
print("LIFTSTD_SECONDS " + string(rtimer - t0));
print("G1 " + string(G[1]) + " size " + string(size(G)));
poly chk = 0;
int i;
for (i = 1; i <= ncols(I); i++) { chk = chk + I[i] * T[i, 1]; }
print("KAPPA " + string(chk));
for (i = 1; i <= ncols(I); i++) { print("TERMS " + string(i) + " " + string(size(T[i, 1]))); }
for (i = 1; i <= ncols(I); i++) { print("COF " + string(i) + " " + string(T[i, 1])); }
quit;
"""
    return src


def emit(case, nprimes, first=0, qlift=False, kind="lift"):
    gens = regen(case)
    os.makedirs(os.path.join(RAW, "lifts"), exist_ok=True)
    os.makedirs(os.path.join(RAW, "gens"), exist_ok=True)
    meta = {"case": case, "n_gens": len(gens), "labels": [l for l, _ in gens], "gen_sha256": gens_sha(gens),
            "terms": [len(g) for _, g in gens]}
    json.dump(meta, open(os.path.join(RAW, "gens", f"{case}.json"), "w"), indent=1)
    open(os.path.join(RAW, "gens", f"{case}.txt"), "w").write(t157.gens_text(gens) + "\n")
    names = []
    for p in ([0] if qlift else []) + prime_list(first + nprimes)[first:]:
        base = f"{case}_p{p}" + ("_std" if kind == "std" else "")
        path = os.path.join(RAW, "lifts", base + ".sing")
        if os.path.exists(path):
            print(f"  {base}.sing exists, kept")
        else:
            open(path, "w").write(sing_program(gens, p, kind))
        names.append(base)
    print(f"{case}: {len(gens)} generators, terms {meta['terms']}, sha256 {meta['gen_sha256'][:16]}; {len(names)} inputs")
    return names


# ---------------------------------------------------------------------------------------------------------------
# Singular output
# ---------------------------------------------------------------------------------------------------------------
TERM = re.compile(r"([+-]?)([^+-]+)")
IDX = {n: i for i, n in enumerate(NAMES)}


def parse_modp(txt, p):
    """A polynomial printed by Singular (short = 0) in characteristic p: {exponent tuple: residue in [1, p)}."""
    txt = txt.replace(" ", "").strip()
    d = {}
    if txt in ("", "0"):
        return d
    for m in TERM.finditer(txt):
        sign, body = m.groups()
        co, mon = 1, [0] * 6
        for fac in body.split("*"):
            if fac.isdigit():
                co *= int(fac)
            else:
                nm, _, e = fac.partition("^")
                mon[IDX[nm]] += int(e) if e else 1
        mon = tuple(mon)
        assert mon not in d, ("duplicate monomial", mon)
        d[mon] = (-co if sign == "-" else co) % p
    return {k: v for k, v in d.items() if v}


def load_run(case, p, n_gens):
    """The stored run of (case, p) as a dict (seconds, peak kB, kappa, G[1], term counts, cofactor texts), or None if it has
    not finished with all outputs."""
    base = os.path.join(RAW, "lifts", f"{case}_p{p}")
    try:
        out = open(base + ".out").read()
    except OSError:
        return None
    rec = {"p": p, "cof": {}, "terms": {}}
    for ln in out.splitlines():
        if ln.startswith("LIFTSTD_SECONDS"):
            rec["seconds"] = int(ln.split()[1])
        elif ln.startswith("G1 "):
            rec["g1"] = ln.split(None, 1)[1]
        elif ln.startswith("KAPPA "):
            rec["kappa"] = ln.split()[1]
        elif ln.startswith("TERMS "):
            _, i, k = ln.split()
            rec["terms"][int(i)] = int(k)
        elif ln.startswith("COF "):
            _, i, txt = ln.split(" ", 2)
            rec["cof"][int(i)] = txt
    if len(rec["cof"]) != n_gens or "kappa" not in rec:
        return None
    try:
        m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", open(base + ".time").read())
        rec["peak_kb"] = int(m.group(1)) if m else None
    except OSError:
        rec["peak_kb"] = None
    return rec


def residues(rec, n_gens, mut=None):
    """A run's cofactors as {mon: residue}, divided by kappa_p so that sum T_i f_i = 1 (mod p)."""
    p = rec["p"]
    inv = pow(int(rec["kappa"]) % p, -1, p)
    if mut == "run-scaled" and rec.get("scaled"):
        inv = inv * 2 % p  # the control: this run's cofactors are off by a factor 2 and nobody noticed
    return [{m: (v * inv) % p for m, v in parse_modp(rec["cof"][i + 1], p).items()} for i in range(n_gens)]


def support_hash(cof):
    h = hashlib.sha256()
    for d in cof:
        h.update(repr(sorted(d)).encode())
    return h.hexdigest()[:16]


# ---------------------------------------------------------------------------------------------------------------
# CRT and rational reconstruction
# ---------------------------------------------------------------------------------------------------------------
def ratrec(r, M):
    """Rational reconstruction of r mod M (Wang): the Fraction a/b with |a|, b <= sqrt(M / 2) and a = b r (mod M), or
    None if there is none."""
    B = isqrt(M // 2)
    r0, r1, t0, t1 = M, r % M, 0, 1
    while r1 > B:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 == 0 or abs(t1) > B:
        return None
    if t1 < 0:
        r1, t1 = -r1, -t1
    if gcd(abs(r1), t1) != 1:
        return None
    return Fraction(r1, t1)


class Crt:
    """Incremental CRT of the normalized cofactors of runs with equal supports."""

    def __init__(self, n_gens, mut=None):
        self.n, self.M, self.res, self.k, self.mut = n_gens, 1, None, 0, mut

    def add(self, rec):
        cof = residues(rec, self.n, self.mut)
        p = rec["p"]
        if self.res is None:
            self.res, self.M = cof, p
        else:
            inv = pow(self.M, -1, p)
            for i in range(self.n):
                r = self.res[i]
                c = cof[i]
                for mon in r:
                    r[mon] += self.M * (((c.get(mon, 0) - r[mon]) * inv) % p)
            self.M *= p
        self.k += 1

    def reconstruct(self):
        """([ {mon: Fraction} per generator ], number of coefficients without a reconstruction)."""
        out, bad = [], 0
        for d in self.res:
            e = {}
            for mon, r in d.items():
                q = ratrec(r, self.M)
                if q is None:
                    bad += 1
                else:
                    e[mon] = q
            out.append(e)
        return out, bad


def digits(cofs):
    nd = max((len(str(abs(q.numerator))) for e in cofs for q in e.values()), default=0)
    dd = max((len(str(q.denominator)) for e in cofs for q in e.values()), default=0)
    return nd, dd


def to_poly(e):
    return Rs.from_dict({m: QQ(q.numerator, q.denominator) for m, q in e.items()})


def poly_to_dict(p):
    return {m: Fraction(int(c.numerator), int(c.denominator)) for m, c in p.terms()}


# ---------------------------------------------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------------------------------------------
RESULTS = []
MUT = None
PLANTED = ("PLANT", "PLANT2")
CONTROLS = {
    "cert-corrupt": (["cert_verify"], "1 is added to the last coefficient of the first nonzero cofactor"),
    "cert-satoff": (["cert_verify"], "the verification drops the last generator (1 - s u1 for the wall cases)"),
    "gen-corrupt": (["gens_hash", "cert_verify"], "the constant term of the first regenerated generator is shifted by 1"),
    "run-scaled": (["stabilize", "cert_verify"], "one run's cofactors are off by a factor 2 (kappa_p mis-normalized)"),
    "wrong-prime": (["stabilize", "cert_verify"], "the last run is filed under another prime: its output is read modulo it"),
    "few-primes": (["stabilize", "cert_verify"], "the reconstruction uses a third of the primes"),
    "support-mix": (["support_agree"], "one run in the group has a changed support (one cofactor gets an extra term)"),
    "ref-corrupt": (["plant_ref"], "the char 0 reference cofactor has 1 added to its last coefficient"),
    "std-wrongcase": (["modp_std"], "the mod-p std evidence is read from another case's file (K22's, or R2's for K22)"),
    "known-corrupt": (["plant_known"], "the hand-written certificate has 1 added to the last coefficient"),
}


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    return ok


def verify_total(gens, cofs, drop_last=False):
    """sum c_i f_i over Q in sympy (cofs: [{mon: Fraction}]). Returns (ok, kappa, number of terms of the sum)."""
    n = len(gens) - (1 if drop_last else 0)
    tot = Rs.zero
    for i in range(n):
        tot += to_poly(cofs[i]) * gens[i][1]
    ok = tot != 0 and all(sum(m) == 0 for m in tot.monoms())
    return ok, (tot.coeff(1) if ok else None), len(tot)


def cert_dict(case, gens, cofs, primes, stable, extra=None):
    nd, dd = digits(cofs)
    rec = {"case": case, "ring": NAMES, "labels": [l for l, _ in gens], "gen_sha256": gens_sha(gens),
           "primes": primes, "stable": stable, "terms": [len(e) for e in cofs], "max_num_digits": nd, "max_den_digits": dd,
           "cofactors": [t157.sing_poly(to_poly(e)) for e in cofs]}
    rec.update(extra or {})
    return rec


def modp_std(case, mut=None):
    """Evidence modulo the first prime, from the stored `std` run: R2 and R3 (with 1 - s u1) are the unit ideal there;
    K22 is not (its variety contains L, #157). Modular evidence only, never a certificate."""
    p = prime_list(1)[0]
    use = case if mut != "std-wrongcase" else ("R2" if case == "K22" else "K22")
    try:
        out = open(os.path.join(RAW, "lifts", f"{use}_p{p}_std.out")).read()
    except OSError:
        return check("modp_std", False, "no stored std run")
    sec = next((ln.split()[1] for ln in out.splitlines() if ln.startswith("STD_SECONDS")), "?")
    g1 = next((ln for ln in out.splitlines() if ln.startswith("G1 ")), "")
    unit = g1.split()[1:2] == ["1"] and "size 1" in g1
    want = case in ("R2", "R3")
    return check("modp_std", unit == want, f"std modulo {p}: {g1[:70]} in {sec} s; the ideal is "
                 f"{'the unit ideal' if unit else 'not the unit ideal'} there (expected: {'unit' if want else 'not unit'}). "
                 f"Numerical evidence")


def pipeline(case, mut=None, write=True):
    """The whole chain for one case from the stored runs. Returns True if every check passed."""
    t = time.time()
    n_before = len(RESULTS)
    gens0 = regen(case)
    n = len(gens0)
    assert n == NGENS[case], (case, n)
    gens = gens0
    if mut == "gen-corrupt":
        gens = [(gens0[0][0], gens0[0][1] + 1)] + gens0[1:]
    meta_path = os.path.join(RAW, "gens", f"{case}.json")
    meta = json.load(open(meta_path)) if os.path.exists(meta_path) else {}
    check("gens_hash", meta.get("gen_sha256") == gens_sha(gens),
          f"regenerated generators ({n}; terms {[len(g) for _, g in gens]}) sha256 {gens_sha(gens)[:16]}, the ones given to "
          f"Singular {str(meta.get('gen_sha256'))[:16]}")
    if case not in PLANTED:
        modp_std(case, mut)
    runs = [r for p in prime_list(600) if (r := load_run(case, p, n)) is not None]
    check("runs", len(runs) > 0,
          f"{len(runs)} finished runs; liftstd seconds min/med/max "
          f"{min(r['seconds'] for r in runs)}/{sorted(r['seconds'] for r in runs)[len(runs) // 2]}/"
          f"{max(r['seconds'] for r in runs)}; peak MB max {max((r['peak_kb'] or 0) for r in runs) // 1024}; "
          f"kappa_p values {sorted({r['kappa'] for r in runs})[:4]}; G[1] {sorted({r['g1'].split()[0] for r in runs})[:3]}"
          if runs else "no finished liftstd run (`status` lists every run with its exit status)")
    if not runs:
        return False
    sig = {}
    for r in runs:
        sig.setdefault(support_hash(residues(r, n)), []).append(r)
    groups = sorted(sig.values(), key=len, reverse=True)
    best = groups[0]
    if mut == "support-mix" and len(best) > 1:
        r = dict(best[-1])
        r["cof"] = dict(r["cof"])
        r["cof"][1] = r["cof"][1] + "+s^7*u4^9"
        best = best[:-1] + [r]
    ok_sup = len({support_hash(residues(r, n)) for r in best}) == 1
    check("support_agree", ok_sup and len(groups) == 1,
          f"{len(runs)} runs fall into {len(groups)} support group(s) of sizes {[len(g) for g in groups]}; "
          f"the cofactor term counts of the largest group's first run: {[best[0]['terms'][i + 1] for i in range(n)]}")
    if len(best) < 3:
        check("stabilize", False, f"only {len(best)} runs in the largest group")
        return False
    if mut == "run-scaled":
        best[-1] = dict(best[-1], scaled=True)
    if mut == "wrong-prime":
        best[-1] = dict(best[-1], p=prime_list(len(runs) + 5)[-1])
    K = len(best)
    if mut == "few-primes":
        K = max(3, K // 3)
    crt = Crt(n, mut)
    for r in best[:K - 1]:
        crt.add(r)
    prev, bad_prev = crt.reconstruct()
    crt.add(best[K - 1])
    cofs, bad = crt.reconstruct()
    stab = bad == 0 and bad_prev == 0 and prev == cofs
    nd, dd = digits(cofs)
    check("stabilize", stab,
          f"{K} primes ({K - 1} to {K}): reconstruction from {K - 1} primes {'equals' if prev == cofs else 'differs from'} "
          f"the one from {K}; coefficients without a reconstruction {bad_prev} and {bad}; cofactor terms "
          f"{[len(e) for e in cofs]}; max digits numerator {nd}, denominator {dd}; modulus {len(str(crt.M))} digits")
    if case in PLANTED and mut is None:
        # Too few primes: R(k) for k = 2..K. k0 = the first k from which R(k) equals R(K). Every R(k), k < k0, must differ
        # from R(K) and fail the exact verification (or have coefficients without a reconstruction).
        scan = Crt(n)
        recs, k0, rows = [], None, []
        for k, r in enumerate(best, 1):
            scan.add(r)
            if k < 2:
                continue
            ck, badk = scan.reconstruct()
            recs.append((k, ck, badk))
        final = recs[-1][1]
        for k, ck, badk in recs:
            if ck == final and badk == 0:
                k0 = k if k0 is None else k0
            else:
                k0 = None
        early = [(k, ck, badk) for k, ck, badk in recs if k0 is not None and k < k0]
        undetected = [k for k, ck, badk in early if ck == final or (badk == 0 and verify_total(gens, ck)[0])]
        check("too_few", k0 is not None and len(early) > 0 and not undetected,
              f"R(k) equals R({K}) from k0 = {k0} primes on; the {len(early)} reconstructions from fewer primes all differ from "
              f"it, and none of them verifies (undetected: {undetected}); coefficients without a reconstruction at k = 2, "
              f"k0 - 1: {recs[0][2]}, {early[-1][2] if early else None}")
    cert = cert_dict(case, gens0, cofs, [r["p"] for r in best[:K]], stab,
                     {"seconds_wall": round(time.time() - t, 1)})
    path = os.path.join(RAW, "certs", f"{case}.json")
    if write and mut is None and stab:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(cert, open(path, "w"))
    # Verification from the certificate's text, parsed exactly, against the generators as regenerated.
    parsed = [poly_to_dict(t157.parse_poly(x)) for x in cert["cofactors"]]
    if mut == "cert-corrupt":
        k = next(i for i, e in enumerate(parsed) if e)
        last = sorted(parsed[k])[-1]
        parsed[k][last] += 1
    t1 = time.time()
    ok, kappa, nterms = verify_total(gens, parsed, drop_last=(mut == "cert-satoff"))
    check("cert_verify", ok,
          (f"sum c_i f_i = kappa = {kappa} over Q in sympy, {sum(len(e) for e in parsed)} cofactor terms, generators "
           f"regenerated ({time.time() - t1:.1f} s)") if ok else f"sum c_i f_i is not a nonzero constant ({nterms} terms)")
    if case == "PLANT":
        known = plant_gens()[1]
        kn = [poly_to_dict(x) for x in known]
        if mut == "known-corrupt":
            kn[0][sorted(kn[0])[-1]] += 1
        ok2, kap2, _ = verify_total(gens, kn)
        kap2 = Fraction(int(kap2.numerator), int(kap2.denominator)) if ok2 else None
        check("plant_known", ok2, f"the hand-written certificate gives kappa = {kap2}; the reconstructed one gives kappa = 1 "
              f"after normalization, so reconstructed_i = known_i / kappa: "
              f"{all(parsed[i] == {m: q / kap2 for m, q in kn[i].items()} for i in range(n)) if ok2 else 'n/a'}")
    if case == "PLANT2":
        ref = load_ref(case, n)
        if ref is not None:
            kref, cref = ref
            if mut == "ref-corrupt":
                cref[0][sorted(cref[0])[-1]] += 1
            same = all(parsed[i] == {m: q / kref for m, q in cref[i].items()} for i in range(n))
            check("plant_ref", same, f"Singular's liftstd over Q (kappa = {str(kref)[:30]}...) divided by kappa equals the "
                  f"reconstruction from {K} primes, coefficient for coefficient")
    print(f"  ({case}: {time.time() - t:.1f} s)", flush=True)
    return all(ok for _, ok in RESULTS[n_before:])


def load_ref(case, n):
    """Singular's liftstd over Q (the stored run `case_p0`): (kappa, cofactors as {mon: Fraction}), or None."""
    try:
        out = open(os.path.join(RAW, "lifts", f"{case}_p0.out")).read()
    except OSError:
        return None
    kappa, cof = None, {}
    for ln in out.splitlines():
        if ln.startswith("KAPPA "):
            kappa = Fraction(ln.split()[1])
        elif ln.startswith("COF "):
            _, i, txt = ln.split(" ", 2)
            cof[int(i)] = poly_to_dict(t157.parse_poly(txt))
    return (kappa, [cof[i + 1] for i in range(n)]) if len(cof) == n and kappa else None


def status():
    """One line per stored Singular run in RAW/lifts: exit status, wall time, peak resident size, first output lines."""
    d = os.path.join(RAW, "lifts")
    for f in sorted(x for x in os.listdir(d) if x.endswith(".sing")):
        base = os.path.join(d, f[:-5])
        if not (os.path.exists(base + ".rc") or os.path.exists(base + ".time")):
            continue  # an input that was never started
        rc = open(base + ".rc").read().strip() if os.path.exists(base + ".rc") else "none"  # none: killed (OOM) or running
        wall = peak = None
        try:
            tm = open(base + ".time").read()
            m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", tm)
            wall = m.group(1) if m else None
            m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", tm)
            peak = int(m.group(1)) // 1024 if m else None
        except OSError:
            pass
        head = ""
        try:
            lines = [ln[:60] for ln in open(base + ".out").read().splitlines() if ln.startswith(("STD_", "LIFTSTD", "G1 "))]
            head = " | ".join(lines)
        except OSError:
            pass
        print(f"{f[:-5]:34s} rc {rc:12s} wall {str(wall):10s} peak {str(peak):>6s} MB  {head}")


NGENS = {"PLANT": 4, "PLANT2": 5, "R2": 11, "R3": 34, "K22": 6}  # the generator counts (README), asserted in `pipeline`


def run_controls(cases):
    """Every control on the given cases, in subprocesses. FIRED: its declared targets fail and the exit status is 1."""
    ok_all = True
    for name, (want, what) in CONTROLS.items():
        for case in cases:
            wall = case not in PLANTED
            if name == "std-wrongcase" and not wall:
                continue
            if wall and name != "std-wrongcase" and not any(
                    load_run(case, q, NGENS[case]) for q in prime_list(600)):
                continue  # no certificate to corrupt: the controls of the certificate steps ran on the planted cases
            if name == "ref-corrupt" and case != "PLANT2":
                continue
            if name == "known-corrupt" and case != "PLANT":
                continue
            p = subprocess.run([sys.executable, os.path.abspath(__file__), "check", f"--case={case}", f"--mutate={name}",
                                f"--raw={RAW}"], capture_output=True, text=True)
            fails = [ln.split(":")[0][7:].split(":")[-1] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            ok_all &= fired
            print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} on {case} ({what}): exit {p.returncode}, failed {fails}",
                  flush=True)
    print(f"controls: {'all fired' if ok_all else 'SOME DID NOT FIRE'}")
    return ok_all


def main():
    global RAW, MUT
    args = sys.argv[1:]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in args if a.startswith("--"))
    RAW = os.path.expanduser(opts.get("raw", RAW))
    mode = next((a for a in args if not a.startswith("--")), "check")
    cases = opts.get("case", "PLANT,PLANT2").split(",")
    if mode == "emit":
        for c in cases:
            emit(c, int(opts.get("primes", 1)), int(opts.get("first", 0)), "qlift" in opts, opts.get("kind", "lift"))
        return 0
    if mode == "status":
        status()
        return 0
    if mode == "controls":
        return 0 if run_controls(cases) else 1
    MUT = opts.get("mutate")
    if MUT is not None and MUT not in CONTROLS:
        sys.exit(f"unknown mutation {MUT!r}. Known: {', '.join(CONTROLS)}")
    print(f"three_scalars_cert.py, issue #175. sympy {sp.__version__}, python {sys.version.split()[0]}, mutation: "
          f"{MUT or 'none'}" + (f" ({CONTROLS[MUT][1]})" if MUT else "") + f". raw: {RAW}")
    ok = True
    for c in cases:
        print(f"\n== {c} ==")
        ok &= pipeline(c, MUT)
    fails = [n for n, o in RESULTS if not o]
    print(f"\n{len(RESULTS) - len(fails)} of {len(RESULTS)} checks pass" + (f"; failed: {fails}" if fails else "")
          + f" ({time.time() - T0:.0f} s)")
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
