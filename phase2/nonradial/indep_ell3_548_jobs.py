"""
#548: job lists for the runs of negative-mass-raw I548-rpi5. Line: dir|tag|script|args (run_stage.sh).

  A    the 58 starts of #547's declared grid that its compute cap left out, rows 103..131, one job per row, (50, 451), true1
  C    c03 and c04 at (40, 361), (50, 451), (60, 631), both tails, and the own star at (60, 631): 12 one-start jobs
  S3   #6's solver (indep_ell3_548_ref6.py, logs of ref6/): the known zeros and the candidates, then the `ell` mutation
  P3   planted controls of step 3's secant (no star)
  N    #547's two confirmation runs for each new distinct end point of stage A (reads data/clusters548.json)
  B    step 3 route B (README, contingent on route A failing X): #6's needle polish from the candidates, planted cone controls
       first, then the known upper zero (positive control), the candidates, and the `ell` mutation at c04 (needle.py of this folder)

Usage: python indep_ell3_548_jobs.py A|C|S3|P3|N|B --out DIR     (refuses to overwrite)
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402

SCR, REF, NDL = 'indep_ell3_544.py', 'indep_ell3_548_ref6.py', 'indep_ell3_548_needle.py'
BASE = '--L 50 --N 451 --tail true1'
OWN = os.path.expanduser('~/Source/negative-mass-raw/I533-rpi5/data/real/own130.npz')
FIRST_ROW = 103
# #547's cluster means (I547-rpi5/data/clusters.json), 13 digits: the start of every step 2 and step 3 run
CAND = {'c03': complex(3.053872822979e-08, 3.877696002731e-01), 'c04': complex(2.424469434673e-09, 5.126371315003e-01)}
# #544's (60, 541) cells of the known zeros (snapshot, true1): the control starts of step 3
KNOWN = {'lo': complex(4.180438667497e-05, 3.969344332555e-02), 'up': complex(1.360886585414e-06, 2.587111369220e-01)}


def fmt(s):
    return f'{s.real:.6e}{s.imag:+.6e}j'


def fmt12(s):
    return f'{s.real:.12e}{s.imag:+.12e}j'


def fmt13(s):
    return f'{s.real:.12e}{s.imag:+.12e}j'


def jl(ss):
    return ';'.join(fmt(s) for s in ss)


def jobs(stage, raw):
    L = []
    if stage == 'A':
        order = [len(G.IM_ROWS) - 1] + list(range(FIRST_ROW, len(G.IM_ROWS) - 1))     # the hardest row first (the pilot)
        for i in order:
            L.append(f'a|g_row{i:02d}|{SCR}|--ell 3 {BASE} --starts {jl(G.row(i))} --tag a')
    elif stage == 'C':
        for cid, s in CAND.items():
            st = fmt13(s)
            for L_, N_, tail, bg in ((60, 631, 'true1', None), (50, 451, 'true1', None), (40, 361, 'true1', None),
                                     (60, 631, 'yukawa', None), (40, 361, 'yukawa', None), (60, 631, 'true1', OWN)):
                name = f'L{L_}_N{N_}_{tail}{"_own" if bg else ""}_{cid}'
                L.append(f'c|{name}|{SCR}|--ell 3 --L {L_} --N {N_} --tail {tail} --starts {st} --tag c'
                         + (f' --bgfile {bg}' if bg else ''))
    elif stage == 'S3':
        for z, s in KNOWN.items():
            L.append(f'k|kn_{z}|{REF}|--ell 3 --starts {fmt13(s)} --tag kn_{z}')
        for cid, s in CAND.items():
            L.append(f'c|{cid}|{REF}|--ell 3 --starts {fmt13(s)} --tag {cid}')
        for name, s in list(KNOWN.items()) + list(CAND.items()):
            L.append(f'm|x_ell_{name}|{REF}|--ell 3 --mutate ell --rtol 1e-10 --rm default --starts {fmt13(s)} --tag x_ell_{name}')
    elif stage == 'P3':
        for name, pl in (('grow', '2.4e-09,0.5126'), ('damp', '-2.4e-09,0.5126'), ('nores', '1e-16,0.5126')):
            L.append(f'p|plant_{name}|{REF}|--plant {pl} --tag plant_{name}')
        L.append(f'p|plant_shift|{REF}|--plant 2.4e-09,0.5126 --plant-shift --tag plant_shift')
    elif stage == 'N':
        p = os.path.join(raw, 'data', 'clusters548.json')
        if not os.path.exists(p):
            raise SystemExit(f'{p} missing')
        for c in json.load(open(p)):
            st = fmt12(complex(c['re'], c['im']))
            L.append(f"b|c60_{c['id']}|{SCR}|--ell 3 --L 60 --N 541 --tail true1 --starts {st} --tag c60")
            L.append(f"b|cell_{c['id']}|{SCR}|--ell 3 {BASE} --mutate ell --starts {st} --tag cell")
    elif stage == 'B':
        outd = os.path.join(raw, 'needle', 'out')
        c = lambda z: f'{z.real:.12e},{z.imag:.12e}'                                              # noqa: E731
        for cid, z in CAND.items():                                                                # planted cone controls (XBP), no star
            L.append(f'n|plant_{cid}|{NDL}|--tag plant_{cid} --plant {c(z)} --cone --out {outd}/plant_{cid}.json')
        L.append(f'n|plant_c04_wim05|{NDL}|--tag plant_c04_wim05 --plant {c(CAND["c04"])} --cone --wim 0.5 --out {outd}/plant_c04_wim05.json')
        L.append(f'n|plant_c04_shift|{NDL}|--tag plant_c04_shift --plant {c(CAND["c04"])} --cone --needle-mutate plant_shift '
                 f'--out {outd}/plant_c04_shift.json')
        L.append(f'n|kn_up|{NDL}|--tag kn_up --start {c(KNOWN["up"])} --out {outd}/kn_up.json')
        for cid, z in CAND.items():
            L.append(f'n|{cid}|{NDL}|--tag {cid} --start {c(z)} --out {outd}/{cid}.json')
        L.append(f'n|x_ell_c04|{NDL}|--tag x_ell_c04 --start {c(CAND["c04"])} --mutate ell --out {outd}/x_ell_c04.json')
    else:
        raise SystemExit('stage A|C|S3|P3|N|B')
    return L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('stage')
    ap.add_argument('--out', required=True, help='the scripts folder of the raw folder')
    a = ap.parse_args()
    raw = os.path.dirname(os.path.abspath(a.out))
    L = jobs(a.stage, raw)
    out = os.path.join(a.out, f'jobs_{a.stage}.txt')
    if os.path.exists(out):
        raise SystemExit(f'{out} exists, not overwriting')
    open(out, 'w').write('\n'.join(L) + '\n')
    print(f'{out}: {len(L)} jobs')


if __name__ == '__main__':
    main()
