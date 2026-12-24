# The static amplitude y₁ of smooth c = −1 data from the slice at S (#335)

Status: design fixed 2026-12-24, before any run of record. Results are in Sec. 2 (not yet written).
Script `static_amplitude.py`, output `static_amplitude_output.txt`, raw folder `I335-dh610/` of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw). Issue: #335. Related: #248, #302, #321, #322, #258, #279.

## 1. Design

**Question.** #322 found that Y_rem of smooth c = −1 data is, apart from the growing part, a V-independent term y₁f₀(ρ),
where f₀ is the W = 0 solution of #262's equation that vanishes at the horizon, and read y₁ = bR/f₀ from fixed-Π series
at V ≤ 24. The free coefficient y₁₁ of the VU term of Y at S (D6 of #248, `horizon_sector.md`) is a number of the data.
Read it from the slice at S and compare it with #322's y₁.

**Acceptance (each can fail).**

1. y₁ from the slice equals #322's y₁ to 1e-3 (relative) on its 11 data. From #279: the same for #258's datum R against
   the constant b = −1.510e-3 of #279's class R (b/f₀ = −1.363e-3 … −1.357e-3 at ρ = 0.7055 … 1.708).
2. A wrong f₀ (#322's mutation `f0_W`) fails.

### 1.1 What is read

Kruskal chart of #248 (V, U), S = (0, 0), κ = 2/π, G₀ = 2.472545959352149 (`rem.G0()`), Y = δr − gδφ with
g = ρR/√2, R = √(1 + ρ²), ρ = G₀Π + …, Π = −VU, so ρ = −G₀VU + O((VU)²). Write Y = Σ y_mn Vᵐ Uⁿ; y₀₀ = c₁,
y₁₀ = c₂, y₀₁ = c₂′, and y₁₁ is the VU coefficient. D6: at c = −1, M = 0 the free coefficients of the Y equation are
the y_mn with m = 1 or n = 1, and y₂₀ = y₀₂ = 0 (the horizon law). The slice is V + U = 0 (T = ∂_V − ∂_U, parameter s,
point (s, −s)); the line V = U has N = ∂_V + ∂_U (parameter t).

Five readings of y₁₁ from the evolved arrays (`hs.KSetup(...).run()`, three h = 0.00125, 0.000625, 0.0003125, second
order, Richardson of the two finest), by central differences of half-width 4 (3 and 5 for the error):

| route | formula | uses |
|---|---|---|
| A | y₁₁ = −½ Y_TT, from Y(s, −s) = c₁ + (c₂ − c₂′)s − y₁₁s² + … | slice; y₂₀ = y₀₂ = 0 |
| B | y₁₁ = ½ Y_NN, from Y(t, t) = c₁ + (c₂ + c₂′)t + y₁₁t² + … | line V = U; y₂₀ = y₀₂ = 0 |
| C | y₁₁ = Y_VU = ¼(Y_NN − Y_TT) | both lines; no horizon law |
| D | Y_VU = δr_VU + (G₀/√2)δφ(S), since g = g_V = g_U = 0 and g_VU = −G₀/√2 at S | both lines for δr; δφ(S) |
| E | y₁₁ = E(S)c₁ + β δφ(S) (below) | c₁ and δφ(S) only |

Route E. The slice constraint at S has P = 0 and Q = 2E (V₀ = 1, r = 1), so Y_TT = δr_TT − g_TT δφ(S) with
δr_TT = −2E c₁ − E V₁ δφ(S) and g_TT = √2 G₀. Hence y₁₁ = E c₁ + β δφ(S), β = (E V₁ + √2 G₀)/2, with E(S), V₁ from the
background table (`consts_S()` of the script; c₁ = δr(S) because g(S) = 0). The table gives E(S) = G₀/κ and
β = −G₀/√2 (3.5e-12 and 7.0e-12 relative; the check P6 below). So, with y₁₁ = −G₀y₁ˢ (Sec. 1.2):

    y₁ˢ = δφ(S)/√2 − c₁/κ.

This is *numerical evidence* for the closed forms of E(S) and β, and a derivation of the identity from the constraint.
It does not contradict D6: y₁₁ is free in the Y equation, which has no δφ(S); in the full system it is fixed by
(c₁, δφ(S)). So y₁₁ is a function of the local data at S, and #322's y₁ is a late-time constant over V ∈ [8, 24].
Whether the two are equal is what acceptance 1 asks.

### 1.2 The relation to #322's y₁ (derived before any comparison)

f₀ = ρ + 0·ρ² + ρ³/6 + … (the ODE Y″ = PY′ + QY of #262 at W = 0, P = 2/r − A′/A,
Q = 1/R⁴ − A′/(A r R²) − 2/(A R²), vanishing linearly at ρ = 0; `f0_fn`). The static solution y₁f₀(ρ(V, U)) has the VU
coefficient −G₀y₁, so

    y₁₁ = −G₀ y₁ˢ,    y₁ˢ := −y₁₁/G₀.

This is a definition of y₁ˢ. The conditional hypothesis **H335** (*conditional*): y₁ˢ equals #322's y₁. P2 below tests
the normalization on a plant, with δφ ≠ 0. R = √(1 + ρ²) is not a solution of the W = 0 equation (residual 1.41 at
ρ = 1); the c₁R term of Y_ref is not a static solution and is not used.

### 1.3 The reference and its error

#322's y₁ is refit from its stored series `I322-mac/runs/r1/series/series_<name>.npz` (no new evolution): w = Y_rem/R at
Π = −0.1, 0.5, 1 over V, fitted by aV + b + d/V on V ∈ [8, 24], y₁ = bR/f₀(ρ(Π)), ȳ₁ the mean over the three Π
(E0: this reproduces #322's table to 2e-3). Its error e_ref is the largest |y₁ − ȳ₁| over the four windows
{[6, 24], [8, 24], [10, 24], [12, 24]}, the two models (aV + b + d/V, and with e/V²) and the three Π: a spread over fit
choices and Π, not an enclosure. The 1e-3 bar stands. For #279's class R: Y(t) at four observers x = −0.5, 0, 0.5, 1
from `I279-…/cache/R_<h>.npz` (Richardson of h = 0.0025, 0.00125), fitted by a e^{κt} + b + d e^{−κt} with weights 1/|Y|
over (6, 20), (8, 20), (10, 20), (12, 20), y₁ = b/f₀(ρ_x); ȳ₁ the mean over x at (8, 20), e_ref the largest deviation
(E5: b(x = 0) = −1.510e-3 to 1e-3).

### 1.4 The verdict

e_S is the reading error of y₁ˢ: the largest difference of route A from B, C, D, E and from A and C at half-widths
3 and 5, and from the previous Richardson (h = 0.00125/0.000625 → 0.000625/0.0003125), over G₀. With Δ = |y₁ˢ − ȳ₁|:

- *met* iff (Δ + e_S + e_ref)/|ȳ₁| ≤ 1e-3;
- *not met (decided)* iff (Δ − e_S − e_ref)/|ȳ₁| > 1e-3;
- otherwise *undecided at the bar, not met*.

Where e_ref exceeds the bar (the refit gives 2–7 % of |ȳ₁| in the dev run, Sec. 1.9), no datum can be *met*:
the comparison is at best undecided, and is *not met (decided)* only where Δ exceeds the bar by more than both error
sets. Both are spreads, not rigorous bounds; a decided verdict holds within the declared choices.

### 1.5 Planted truth, through the same code path (written down before the real data)

| id | plant | passes iff |
|---|---|---|
| P0 | synthetic Y with known y₁₁ (polynomial + bump, width 0.03) and δφ(S) = 0.3, as raw lines (δr = Y + gδφ), (i) horizon law kept, (ii) y₂₀ = y₀₂ = 0.17 | (i) A–D recover y₁₁ to 1e-8; (ii) C and D recover it, A and B are off by −2·0.17 and +2·0.17 to 1e-8 |
| P1 | exact pure-gauge solutions (y₁₁ = 0), amplitude ε = 1e-3, evolved from their rays at two h | exact array ≤ 1e-12 G₀ε; evolved reading falls by 4 ± 0.3 per halving; Richardson ≤ 1e-5 G₀ε |
| P2 | array Y = εf₀(ρ(V, U)) with δφ ≠ 0 | A–D give y₁₁ = −G₀ε and −y₁₁/G₀ = ε, to 1e-7 |
| P3 | series w = aV + εf₀(ρ)/R + d/V at the three Π | the reference reader returns ε at every Π and fit choice to 1e-8 |
| P4 | P2's slice against P3's series, same ε | verdict *met* |
| P5 | #258's datum R (Y = 0 near S) on its exact slice values (`full_slice.py`, spacing 0.005); datum G as the control | R: \|y₁₁\| ≤ 1e-8. G: \|y₁₁\| ≥ 1e-6 and y₁₁ = E dr(S) + β δφ(S) to 1e-8 |
| P6 | the closed forms of Sec. 1.1 | E(S) = G₀/κ and β = −G₀/√2 to 1e-9 |

A control that fails on real data stops the work until the cause is known.

### 1.6 Checks on the data

Controls (a FAIL stops): E0, E5 (refits reproduce #322's and #279's numbers); E1 (routes A–E and the half-widths agree
to 1e-5 of \|y₁₁\|); E2 (Cauchy ratio of route A over the three h is 4 ± 0.3); E4 (the reference y₁ agrees at the three Π
to 0.10, #322's D2); E7 (c₁, c₂, c₂′ read from the lines agree with #322's to 1e-6 of the largest).
Questions (printed *NOT MET*, not FAIL): E3 (acceptance 1 per datum), E6 (datum R of #258 against #279), E8 (diagnostic:
L and G have the same local data (y₁₁, c₂, δφ(S)) to 1e-4, yet #322's y₁ differ by more than 3 e_ref; it passes iff
that is so). The 11 data are A0, A1R, A1L, L, G, Lm, Gb, rand0–rand3 of #322 (c₂ ≠ 0). Rb and R (class R of #248,
c₂ = 0) are extra rows, not in acceptance 1. Note that `rem.data_items()` "R" is #248's class R; #258's datum R is
`fs.datum("R")`.

### 1.7 Mutations

Each mutation changes one thing; the runs read the stored lines, so a mutation differs from the baseline in the reading
only. Expected effect (from the mechanism; the sizes are from the dev run, `I335-dh610/dev/`) and the declared fired
set (`DECLARED` in the script: the ids of the FAIL lines; `mutations` exits 1 on any difference):

| mutation | change | expected effect | fires |
|---|---|---|---|
| `s2_sign` | route A with the sign of Y_TT/2 reversed | A = −y₁₁: relative error 2 in P0(i), P2, P4 and against B–E on all 13 data | E1 P0 P2 P4 |
| `fd_w1` | half-width 1 | truncation h²Y⁗/12: 7e-4 on the P0 bump, 3e-6 on P2, 5e-11 on the exact gauge array; the h-Richardson hides it on real data | P0 P1 P2 |
| `no_gphi` | Y = δr, no gδφ | A–C lose g_TTδφ/2: 0.71 relative in P2; route D is intact, so A ≠ D by 0.05 … 0.5 on the data | E1 P0 P2 P4 |
| `g_off` | g × 1.01 | A–C off by 1 % of the g term: 7e-3 in P2, 5e-4 … 1e-2 against D on the data | E1 P0 P2 P4 |
| `G0_off` | G₀ × 1.01 | routes D and E and −y₁₁/G₀: 7e-3 (D), 1e-2 (y₁) in P2, 1e-2 in P5, β off by 1e-2 in P6 | E1 P0 P2 P4 P5 P6 |
| `f0_W` | f₀ from the ODE at W² = 0.09 (#322's) | profile off: P3 0.8, E0 fails; y₁ spread over Π 0.5 on the 11 data (#322 recorded 0.5) | E0 E4 P3 P4 |
| `pi_off` | ρ(Π) at 1.05 Π in the reference | f₀(ρ) off by a few %: P3 2.2e-2, E0 fails; E4 stays under 0.10 | E0 P3 P4 |
| `plant_dphi` | δφ = 0 on the exact gauge rays | evolution is no longer pure gauge; the reading does not fall with h (ratio 1.00) | P1 |
| `ref_aVb` | reference model aV + b without d/V | b biased by the d/V term: P3 error 14, E0 fails | E0 P3 P4 |
| `R_G` | datum G in place of #258's datum R in P5 | y₁₁ = 3.4e-4 ≠ 0 | P5 |

Acceptance 2: `f0_W` fails E0, E4, P3 and P4. It cannot fail E3 on the data, which is *not met* with and without it
(Sec. 1.9); the checks that carry it are the planted P3 and P4 and #322's own D2 (E4).

### 1.8 Order, commands, versions

Plants (P0–P6), refs (E0, E5), the 11 data and Rb, R at three h (E1–E4, E7, E8), datum R (E6), then the ten mutations on
the stored lines, then `mutations`. One process at `nice -n 19`, `OMP_NUM_THREADS=1`, detached with
`systemd-run --user`. From `notes/black_universe/`:

    RAW=~/Source/negative-mass-raw/I335-dh610
    PY=~/Source/negative-mass-venv314/bin/python
    $PY -u static_amplitude.py check --cache=$RAW/runs/lines > $RAW/runs/check.log
    for m in s2_sign fd_w1 no_gphi g_off G0_off f0_W pi_off plant_dphi ref_aVb R_G; do
        $PY -u static_amplitude.py check --cache=$RAW/runs/lines --mutate=$m > $RAW/runs/mut/$m.log; done
    $PY static_amplitude.py mutations $RAW/runs/mut ""

Python 3.14.10, numpy 2.5.4, scipy 1.18.1, mpmath 1.3.0, sympy 1.14.0, numba 0.68.1, matplotlib 3.11.2.
`horizon_sector.py`, `remainder.py`, `full_slice.py` are imported unchanged.

### 1.9 What the development runs showed (not of record)

A development run of the same code (logs `I335-dh610/dev/dev_base.log` and `dev_<mutation>.log`) was made before this
design was written. All controls passed. Acceptance 1 was *not met (decided)* on all 13 rows: \|Δy₁\|/\|y₁\| from 0.061
(G) to 0.686 (rand2) on the 11 data, 0.151 (Rb), 1.0 (R); e_ref was 2.2 to 6.5 % of \|ȳ₁\|; e_S ≤ 1.2e-6 of \|y₁\|. L and G
have the same y₁₁, c₂ and δφ(S) to 1.6e-5, and #322's y₁ differ by 28 %. #258's datum R has Y = 0 near S, y₁ˢ = 0,
against b/f₀ = −1.36e-3 in #279. Together these say H335 is false and that y₁ is not a function of the local data at S.
The bars below were set with this knowledge; none was loosened after a result:

- Route E and the bars E1 (1e-5) and E7 (1e-6) were added or tightened after the first dev runs.
- P1 first required the evolved reading at h = 0.00125 to be ≤ 1e-4 G₀ε and failed at 2.7e-3 G₀ε. The cause is
  truncation (the reading falls by 4.00 per halving, Richardson 1.3e-7), so P1 now tests the exact array, the rate and
  the Richardson value. That is a change of the check after a failure, with the cause found; it is flagged for review.
- P5 first used datum O1 as the control (y₁₁ = 0, so it cannot fire) with spacing 0.05 (1.1 % off on datum G); it now
  uses datum G at spacing 0.005.
- E8 and P6 were added after the dev run.
