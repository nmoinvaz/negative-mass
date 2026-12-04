"""
#549 check R: #6's |D| at #548's eight stored c03 variant roots (I548-rpi5/needle/out/c03.json, rec.variants), recomputed by this task's
code at the rtol #548 ran (1e-10; the variant that sets its own keeps it). Bar: | |D|_now - |D|_stored | <= BAR_R = 1e-9 for all 8
(a tenth of #512's |D| bar and a tenth of the floor measured below it).
--mutate ell     the l = 4 problem (every |D| must miss the bar)
--mutate shift   s + 1e-12 (|D| moves by D' 1e-12 = 1.6e-7, every |D| must miss the bar)
"""
import argparse, json, os, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep_ell3_549_lib as L

BAR_R = 1e-9
STORED = os.path.join(L.RAW, 'I548-rpi5', 'needle', 'out', 'c03.json')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mutate', choices=('ell', 'shift'), default=None)
    a = ap.parse_args()
    t0 = time.time()
    vs = json.load(open(STORED))['rec']['variants']
    n_ok, worst = 0, 0.0
    for v in vs:
        P, st = L.problem(1e-10, v['name'], l=4 if a.mutate == 'ell' else 3)
        s = complex(*v['s']) + (1e-12 if a.mutate == 'shift' else 0)
        d = abs(P.D(s))
        diff = abs(d - v['absD'])
        worst = max(worst, diff)
        n_ok += diff <= BAR_R
        print(f"R549 {v['name']:16s}: |D| now {d:.6e} stored {v['absD']:.6e} diff {diff:.2e} (bar {BAR_R:g}): {'PASS' if diff <= BAR_R else 'FAIL'}", flush=True)
    ok = n_ok == len(vs)
    print(f"RESULT R: {n_ok}/{len(vs)} reproduced, worst difference {worst:.2e}: {'PASS' if ok else 'FAIL'} (mutation {a.mutate})")
    print(f"REPRO549 mutate={a.mutate} [{time.time() - t0:.0f}s]", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
