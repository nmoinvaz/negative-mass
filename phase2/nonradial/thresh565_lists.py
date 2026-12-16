#!/usr/bin/env python3
"""thresh565_lists.py STAGE OUT: the job lists of I565-rpi5 (README Part A), `name|command` lines for scripts/launch_I565.sh.

  static   lists/A.txt (lane A: controls, gate, anchor, chain, stages), lists/B.txt (lane B: the box-count mutations on the 1.1344 anchor),
           lists/expected_fast.json, expected.json, expected_mut.json, expected_s.json (copied from #559) (the exit codes the controls must end with)
  pass2    keys, `parts` per accepted new star (box stars first), the verdict                         (written after the chain ended)
  s1       S0 build and the T run of every new star                                                  (after pass2)
  s2       ladder stars: C and ten T variants; E stars: E; the lowest star: the eight E mutations    (after s1)

Run from phase2/nonradial with scripts/env565.sh sourced.  Stars of #559 (INHERITED) are not run again: their records are in runs/ and runs554/."""
import json
import os
import subprocess
import sys

R = os.environ['R565']
NR = os.environ['NR']
PY = os.environ['PY']
INHERITED = ('c03_1.1500', 'c03_1.1375', 'c03_1.1344')
ANCHOR = 1.1344
VARS = ('rm20', 'rm28', 'rm44', 'rfar80', 'rfar150', 'gauss6', 'gauss10', 'mesh_half', 'r00_1e-3', 'r00_5e-3')
E_MUT = ('swapab', 'c2', 'noH0p', 'noi', 'csign', 'drop_H0F', 'Ecut3', 'noBW')
BOX_MUT = ('box_shift', 'box_conj', 'box_coarse', 'box_w_fixed', 'box_w_tight')
SYNTH_MUT = ('synth_mirror', 'synth_jitter', 'synth_nospread', 'synth_offsetroot') + BOX_MUT
T = '$PY -u thresh565.py'
RC = '$PY -u chain559_real.py'
SUM = [PY, os.path.join(NR, 'chain559_summary.py')]
OUT = '$R565/runs'
H = '0.0015625'
GUARD = ''                                                  # the declared guard is thresh565's default (0.994 / 0.60 / 0.994)
TRACK = (f'--zero=c03_1344 --ref0=0.0232 --r1-first=0.0043 --hmax={H} --h0={H} --ring-fit=0.8 --compass-a5 --a6')   # ref0, r1: #559's stars at 1.1344
SEED = '--seed=1.15,1.1375'


def static():
    j, fast, ok = [], {}, {}

    def add(name, cmd, rc=None, dep=None, into=None):
        j.append(f'{name}|{"after:" + dep + " " if dep else ""}{cmd}')
        if rc is not None:
            (into if into is not None else ok)[name] = rc
    for nm, cmd, rcs in (('selftest', f'{T} selftest', (('', 0), ('waive_all', 1), ('no_waive', 1))),
                         ('guard', f'{T} guard', (('', 0), ('win_old', 1), ('no_progress', 1), ('ab_swap', 1))),
                         ('qcheck_1344', f'{T} qcheck --alpha=1.1344', (('', 0), ('q_short', 1), ('no_V', 1)))):
        for m, rc in rcs:
            name = f'{nm}_{m}' if m else nm
            extra = f' --mutate={m}' if m else ''
            out = f' --out={OUT}/{name}.json' if nm == 'qcheck_1344' else ''
            add(name, f'{cmd}{extra}{out}', rc, into=fast)
    add('sgate_inherited', f'{T} sgate --expect=$R565/lists/expected_s.json', 0, into=fast)
    add('sgate_inherited_flip', f'{T} sgate --expect=$R565/lists/expected_s.json --mutate=flip', 1, into=fast)
    add('synth', f'{T} synth --out={OUT}/synth.json', 0, into=fast)
    for m in SYNTH_MUT:
        add(f'synth_{m}', f'{T} synth --mutate={m} --out={OUT}/synth_{m}.json', 1, into=fast)
    j.append(f'gate_fast|after:{",".join(fast)} {T} gate --expect=$R565/lists/expected_fast.json')
    p3 = {}
    add('p3_c03', f'{T} p3 --alphas=1.1375,1.1344 --out={OUT}/p3_c03.json', 0, into=p3)
    add('p3_c03_shift', f'{T} p3 --alphas=1.1344 --mutate=p3_shift --out={OUT}/p3_c03_shift.json', 1, into=p3)
    plant = f'bash $R565/scripts/run_track.sh'
    base = f'--zero=c03_1344 --plant=P10 --dir=down --start-alpha=1.1344 --ref0=0.0232 --r1-first=0.0043 --hmax={H} --h0={H} --variants=none --refine --ring-fit=0.8 --compass-a5 --a6'
    pl = {}
    add('p10', 'bash $R565/scripts/import_dev.sh p10 1.1281', 0, into=pl)               # README A2: the dev run of this call
    add('p10_old_guard', f'{plant} p10_old_guard {base} --end=1.1313 --win-frac=0.97 --win-cap=0.58 --win-ring=0.97', 1, into=pl)
    add('p10_hmin_default', f'{plant} p10_hmin_default {base} --end=1.1328 --amut=a6_hmin_default', 1, into=pl)
    add('p10_stop', 'bash $R565/scripts/import_dev.sh p10_stop 1.1250', 1, into=pl)     # README A2
    add('start_offset_c03', f'bash $R565/scripts/run_track.sh start_offset_c03 --zero=c03_1344 --dir=down --start-alpha=1.1344 --end=1.1344 {SEED} --ref0=0.0232 --r1-first=0.0043 '
        f'--variants=none --mutate=start_offset', 1, into=pl)
    ok.update(fast), ok.update(p3), ok.update(pl)
    deps = ','.join(list(fast) + list(p3) + list(pl))
    j.append(f'gate|after:{deps} {T} gate --expect=$R565/lists/expected.json')
    anchor = f'bash $R565/scripts/run_track.sh c03_anchor {TRACK} --dir=down --start-alpha=1.1344 --end=1.1344 {SEED}'
    down = (f'bash $R565/scripts/run_track.sh c03_down {TRACK} --dir=down --start-alpha=1.1344 --end=1.10 {SEED} --start-json=$R565/runs/c03_anchor.json --refine')
    j.append(f'c03_anchor|afterok:gate {anchor}')
    j.append(f'c03_down|afterok:c03_anchor {down}')
    j.append(f'c03_pass2|after:c03_down,gate_mut bash $R565/scripts/stage.sh pass2')
    j.append(f'c03_s1|after:c03_pass2 bash $R565/scripts/stage.sh s1')
    j.append(f'c03_s2|after:c03_s1 bash $R565/scripts/stage.sh s2')
    b, mut = [], {}
    for m in BOX_MUT:
        name = f'M_c03_1.1344_{m}'
        b.append(f'{name}|afterok:gate_fast {T} parts --track=$R565/hist/c03_down_559.json --alpha=1.1344 --box=yes --record-in=$R565/runs/star_c03_1.1344.json '
                 f'--mutate={m} --out={OUT}/star_c03_1.1344__m_{m}.json')
        mut[name] = 0 if m == 'box_w_fixed' else 1                  # box_w_fixed: W = 1.04e-7 against the floor 1.0e-7, predicted not to fire at this anchor
    b.append(f'gate_mut|after:{",".join(mut)} {T} gate --expect=$R565/lists/expected_mut.json')
    return j, b, dict(expected_fast=fast, expected=ok, expected_mut=mut)


def run(cmd):
    r = subprocess.run(cmd, cwd=NR, capture_output=True, text=True)
    sys.stdout.write(r.stdout)
    sys.stderr.write(r.stderr)
    if r.returncode:
        raise SystemExit(f'{" ".join(cmd)} exit {r.returncode}')
    return r.stdout


def load(p):
    return json.load(open(p)) if os.path.exists(p) else None


def keys_of():
    ks = load(f'{R}/runs/keys_c03.json') or {}
    return sorted(ks, key=lambda k: ks[k]['alpha']), ks            # ascending alpha


def stage_pass2():
    trk, old = f'{R}/runs/c03_down.json', f'{R}/hist/c03_down_559.json'
    run([PY, 'thresh565.py', 'keys', f'--tracks={trk},{old}', f'--out={R}/runs/keys_c03.json'])
    plan = f'{R}/runs/plan_c03.txt'
    run([PY, 'thresh565.py', 'plan', f'--tracks={trk}', f'--anchor={ANCHOR}', f'--out={plan}'])
    lines = [l.rstrip('\n').replace('chain559.py', 'thresh565.py').replace('$R559', '$R565') for l in open(plan) if l.strip()]
    lines = [l for l in lines if l.split('|')[0] != f'parts_c03_{ANCHOR:.4f}']          # the anchor's record is #559's (hist/FROM_I559.sha256)
    box = [l for l in lines if '--box=yes' in l]
    ring = [l for l in lines if '--box=no' in l]
    jobs = box + ring
    names = [l.split('|')[0] for l in jobs]
    jobs.append(f'verdict_c03|after:{",".join(names)} bash $R565/scripts/run_verdict.sh c03')
    return jobs


def stage_s1():
    ks, kd = keys_of()
    new = [k for k in ks if k not in INHERITED]
    if not new:
        raise SystemExit('no new star')
    first = [new[0]] + sorted(new[1:], key=lambda k: kd[k]['alpha'])
    jobs = [f'S0_c03|afterok:gate $PY chain559_star.py build --keys={",".join(first)} --out={OUT}/S0_c03.json']
    jobs += [f'T_{k}|afterok:S0_c03 {RC} run554 --key={k}' for k in first]
    return jobs


def stage_s2():
    info = json.loads(run(SUM + ['ladder_keys', '--fam=c03']).strip().splitlines()[-1])
    lad, estars = info['ladder'], info['energy']
    jobs = []
    for k in lad:
        if k not in INHERITED:
            jobs.append(f'C_{k}|afterok:gate {RC} cand --key={k} --out={OUT}/R1_{k}.json')
        for v in VARS:
            if k not in INHERITED:
                jobs.append(f'T_{k}_{v}|after:C_{k} {RC} run554 --key={k} --variant={v}')
        if k in estars and k not in INHERITED:
            jobs.append(f'E_{k}|after:C_{k} $PY -u chain559_energy.py --key={k}')
    k0 = estars[0]
    for m in E_MUT:
        jobs.append(f'E_{k0}_{m}|after:E_{k0} $PY -u chain559_energy.py --key={k0} --mutate={m}')
    # declared before any job of this stage runs: every E mutation must fire (README, Part B)
    json.dump({f'E_{k0}_{m}': 1 for m in E_MUT}, open(f'{R}/lists/expected_s2_mut.json', 'w'), indent=1)
    return jobs


if __name__ == '__main__':
    stage, out = sys.argv[1:3]
    if stage == 'static':
        a, b, ex = static()
        for name, lines in (('A.txt', a), ('B.txt', b)):
            open(os.path.join(out, name), 'w').write('\n'.join(lines) + '\n')
        for name, d in ex.items():
            json.dump(d, open(os.path.join(out, name + '.json'), 'w'), indent=1)
        print(f'{out}: A {len(a)} jobs, B {len(b)} jobs')
        sys.exit(0)
    jobs = {'pass2': stage_pass2, 's1': stage_s1, 's2': stage_s2}[stage]()
    tmp = out + '.tmp'
    open(tmp, 'w').write('\n'.join(jobs) + '\n')
    os.replace(tmp, out)
    print(f'{out}: {len(jobs)} jobs')
    for l in jobs:
        print('  ' + l.split('|')[0])
