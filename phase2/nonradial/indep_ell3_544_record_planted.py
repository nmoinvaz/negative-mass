"""
#544: planted logs for indep_ell3_544_record.py. Writes a raw tree of logs with known zeros (offsets from #6's zeros
that fall with L, a known replicate spread, the controls at their references plus 1e-10, mutated runs far away), runs the
record script on it and checks its exit status: 0 on the planted tree, 1 on each broken variant and on each --mutate.

Usage: python indep_ell3_544_record_planted.py [--raw=DIR_OF_THE_REAL_RAW_TREE] [--work=DIR]
Exit 0 if every planted expectation holds.
"""
import os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from indep_ell3_544_record import S6, LADDER, KN, BGS, TLS, result_of  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
REAL = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw"))
WORK = os.path.expanduser(opts.get("work", "/tmp/i544_planted"))
PY = sys.executable


def cellline(tag, ell, L, N, s, s0, conv=True, mutate=None, tail='yukawa'):
    d = abs(s - s0)
    return (f"CELL {tag} ell={ell} L={L:g} N={N} bg=x.npz tail={tail} tmut=None mutate={mutate} equil=no "
            f"start={s0.real:.6e}{s0.imag:+.6e}i converged={'yes' if conv else 'no'} its=3 "
            f"s = {s.real:.12e} {s.imag:+.12e}i |ds|={1e-12 if conv else 1e-3:.1e} dist_start={d:.2e} "
            f"near={'yes' if d <= 5e-3 else 'no'} [1s]\n")


def write(root, sub, tag, lines, rc=0):
    os.makedirs(f"{root}/I544-rpi5/logs/{sub}", exist_ok=True)
    with open(f"{root}/I544-rpi5/logs/{sub}/{tag}.log", "w") as f:
        f.write("# planted\n" + "".join(lines) + f"exit {rc}\n")


STARTS = {'lo': complex(4.2e-5, 0.0397), 'up': complex(1.4e-6, 0.2587)}


def build(root, drop=None, swing=None, m3_dead=False, quad_bad=False):
    if os.path.exists(root):
        shutil.move(root, root + ".old." + str(os.getpid()))
    os.makedirs(root + "/I544-rpi5/logs")
    for d in ("I501-rpi5", "I533-rpi5", "I535-rpi5"):
        os.symlink(f"{REAL}/{d}", f"{root}/{d}")
    s0 = complex(9.9e-5, 0.01907)
    for L, N in ((50, 451), (50, 601), (60, 541), (60, 721), (70, 631), (70, 841)):
        ref = result_of(f"{REAL}/I501-rpi5/logs/t10/G_L{L}_N{N}.log")
        write(root, 'a', f"c1_L{L}_N{N}", [cellline('c1', 2, L, N, ref + 1e-10, s0)])
    for cid, refdir, name in (('c2', 'I533-rpi5/logs/stage2', 'z130_L{L}_N{N}.log'),
                              ('c3', 'I535-rpi5/logs/stage2', 'z130_L{L}_N{N}_tt.log')):
        for L, N in ((50, 451), (60, 541)):
            ref = result_of(f"{REAL}/{refdir}/" + name.format(L=L, N=N))
            write(root, 'a', f"{cid}_L{L}_N{N}", [cellline(cid, 2, L, N, ref + 1e-10, s0)])
    ref = result_of(f"{REAL}/I501-rpi5/logs/t10/G_L60_N541.log")
    write(root, 'a', "cm_qsign_L60_N541", [cellline('cm', 2, 60, 541, complex(1.5e-4, -0.209), s0, mutate='qsign')])
    write(root, 'a', "cm_ell_L60_N541", [cellline('cm', 2, 60, 541, ref, s0, conv=False, mutate='ell')])
    for L, N in ((30, 271), (30, 361), (40, 361), (40, 481)):
        write(root, 'a', f"i_L{L}_N{N}", [cellline('i', 2, L, N, ref + 2e-6, s0)])
    # l = 3 ladder: truncation offset 1e-6 * 2^(-(L - 30) / 10) in s, replicate scatter 3e-11 per cell index
    for L in LADDER:
        for k in KN:
            N = k * L + 1
            for bg in BGS:
                for tl in TLS:
                    i = (k == 12) + 2 * (bg == 'own') + 4 * (tl == 't')
                    lines = []
                    for z in ('lo', 'up'):
                        s = S6[z] + 1e-6 * 2 ** (-(L - 30) / 10) * (1 + 1j) + 3e-11 * i * (1 + 1j)
                        if swing and z == 'up':
                            s = complex(-s.real, s.imag)       # Re s of the planted upper zero changes sign
                        lines.append(cellline(f"{bg}_{tl}", 3, L, N, s, STARTS[z]))
                    if drop and (L, k, bg, tl) == drop:
                        lines = [cellline('x', 3, L, N, STARTS['lo'] + 1e-3, STARTS['lo'], conv=False),
                                 cellline('x', 3, L, N, STARTS['up'] + 1e-3, STARTS['up'], conv=False)]
                    write(root, 'c', f"{bg}_{tl}_L{L}_N{N}", lines)
    base = {z: S6[z] + 1e-6 * 2 ** (-(60 - 30) / 10) * (1 + 1j) for z in ('lo', 'up')}
    for m in ('qsign', 'ell'):
        if m3_dead:
            ss = {z: base[z] + 1e-9 for z in base}
        else:
            ss = {'lo': base['lo'] + 3e-2, 'up': base['up'] + 4.8e-3}
        write(root, 'b', f"m3_{m}_L60_N541", [cellline('m3', 3, 60, 541, ss['lo'], STARTS['lo'], mutate=m, tail='true1'),
                                              cellline('m3', 3, 60, 541, ss['up'], STARTS['up'], mutate=m, tail='true1')])
    q = {z: S6[z] + 1e-6 * 2 ** (-(50 - 30) / 10) * (1 + 1j) + (1e-6 if quad_bad else 1e-13) for z in ('lo', 'up')}
    write(root, 'd', "q_L50_N451", [cellline('q', 3, 50, 451, q['lo'], STARTS['lo']), cellline('q', 3, 50, 451, q['up'], STARTS['up'])])
    write(root, 'd', "qm_qsign_L50_N451", [cellline('q', 3, 50, 451, q['lo'] + 3e-2, STARTS['lo'], mutate='qsign'),
                                           cellline('q', 3, 50, 451, q['up'] + 4.8e-3, STARTS['up'], mutate='qsign')])


def run(root, *extra):
    p = subprocess.run([PY, os.path.join(HERE, "indep_ell3_544_record.py"), "--raw", root, *extra],
                       capture_output=True, text=True)
    return p.returncode, p.stdout


fails = []


def expect(name, rc, want, out, key=None):
    ok = rc == want and (key is None or key in out)
    print(f"{'ok  ' if ok else 'FAIL'} {name}: exit {rc} (want {want})" + (f", expects '{key}'" if key else ""))
    if not ok:
        fails.append(name)
        print(out[-1500:])


root = os.path.join(WORK, "good")
build(root)
rc, out = run(root)
expect("planted tree passes every check", rc, 0, out, "SUMMARY all checks pass")
rc, out = run(root, "--mutate", "z_shift")
expect("z_shift mutation (s6 moved by 10 (S + T) + 1e-6) fails Z", rc, 1, out, "CHECK Z_lo FAIL")
rc, out = run(root, "--mutate", "sign_neg")
expect("sign_neg mutation fails SIGN or Z", rc, 1, out, "CHECK SIGN_lo FAIL")
rc, out = run(root, "--mutate", "m3_zero")
expect("m3_zero mutation (the ell zero fed as s*) fails Z", rc, 1, out, "CHECK Z_lo FAIL")
build(os.path.join(WORK, "drop"), drop=(60, 12, 'own', 't'))
rc, out = run(os.path.join(WORK, "drop"))
expect("one cell not converged removes L = 60 from L*", rc, 0, out, "L* = 50")
build(os.path.join(WORK, "m3dead"), m3_dead=True)
rc, out = run(os.path.join(WORK, "m3dead"))
expect("mutations that do not move the zeros fail M3", rc, 1, out, "CHECK M3 FAIL")
build(os.path.join(WORK, "qbad"), quad_bad=True)
rc, out = run(os.path.join(WORK, "qbad"))
expect("binary128 1e-6 from double fails Q", rc, 1, out, "CHECK Q FAIL")
build(os.path.join(WORK, "swing"), swing=True)
rc, out = run(os.path.join(WORK, "swing"))
expect("negative Re s of the upper zero fails SIGN_up", rc, 1, out, "CHECK SIGN_up FAIL")
print("planted: " + ("all expectations hold" if not fails else "FAILED: " + ", ".join(fails)))
sys.exit(1 if fails else 0)
