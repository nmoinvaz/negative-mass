"""
#547: the declared grid of Newton starts, and the planted and K-mutation subsets, as functions. The values are fixed in
the raw README (negative-mass-raw I547-rpi5) before any run of record, from the basin table of the development run
(indep_ell3_547_dev.py). Nothing here reads #6's zeros except `check_far`, which asserts that no start lies within 1e-3
of them (K counts only starts that far away); no start is placed from them.

Usage: python indep_ell3_547_grid.py            prints the declared starts and the asserts
"""
import sys

# --- declared values (set from the development run, see the README) ---
RE_COLS = (0.0025, 0.0075)                                          # Re s of the columns: centers of two bins of [0, 0.01]
IM_ROWS = tuple(round(0.01 + (k + 0.5) * 0.0075, 6) for k in range(132))   # centers of 132 bins of [0.01, 1], width 0.0075
PLANTED_IM = IM_ROWS[:4]                                            # rows of the planted l = 2 window, Im 0.01375 to 0.03625
K_PER_ZERO = 4        # K-mutation starts per known zero: the nearest grid starts

S6 = {'lo': complex(4.180442908036e-05, 3.96934436269914e-02), 'up': complex(1.360884921062253e-06, 0.2587111372965832)}
FAR = 1e-3


def starts():
    """All starts of the grid, row by row (increasing Im), left to right (increasing Re)."""
    return [complex(re, im) for im in IM_ROWS for re in RE_COLS]


def row(i):
    return [complex(re, IM_ROWS[i]) for re in RE_COLS]


def planted():
    return [complex(re, im) for im in PLANTED_IM for re in RE_COLS]


def kstarts():
    """The K_PER_ZERO grid starts nearest to each known zero (geometry only)."""
    out = []
    for z in ('lo', 'up'):
        out += sorted(starts(), key=lambda s: abs(s - S6[z]))[:K_PER_ZERO]
    return out


def check_far():
    bad = [(z, s) for z in S6 for s in starts() if abs(s - S6[z]) <= FAR]
    assert not bad, f'starts within 1e-3 of a known zero: {bad}'


if __name__ == '__main__':
    check_far()
    print(f'{len(RE_COLS)} columns x {len(IM_ROWS)} rows = {len(starts())} starts; planted {len(planted())}; K {len(kstarts())}')
    for s in kstarts():
        print(f'K start {s.real:.6e}{s.imag:+.6e}j, distances {abs(s - S6["lo"]):.4f} (lo) {abs(s - S6["up"]):.4f} (up)')
    sys.exit(0)
