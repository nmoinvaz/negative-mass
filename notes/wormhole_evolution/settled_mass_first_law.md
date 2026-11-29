# G's settled mass along the stall by the first law (#401)

Family G, D = 4, B = 0.1, #41's chain on the stored runs of #267, #387 and #400 (h = 0.01 and 0.005). Stored runs only; nothing is evolved.
Status words as in AGENTS.md: every number is *numerical evidence*. Code `settled_mass_first_law.py` (commit 8659fd0), output of record
`settled_mass_first_law_output.txt`, raw `negative-mass-raw/I401-mac` (README with the criteria, committed before the records; dev runs, mutation logs).

## Answer

- **The falling M / r_th is carried by the flux the horizon accretes after formation**, not by the mass at formation. Over t_dep = 30 .. 54 (#387 and #400) ln (M_end / r_th)
  falls at −5.9e-5 per unit t_dep (σ 1.7e-6). Split at the first trapped cell, the flux share is +1.14 [+0.71, +1.62] (h = 0.01) and +1.21 [+1.04, +1.38] (h = 0.005); split at
  F = e^{−f} = 2 it is +0.96 [+0.89, +1.08] and +0.96 [+0.88, +1.07]. The formation share is −0.14 .. −0.21 (cell) and +0.04 [−0.07, +0.12] (F = 2). Verdict flux, both splits, both h.
- **The mass at formation is a constant fraction of r_th**: M_start = r_th / 2 − 0.0052 ± 0.0001 for t_dep = 22 .. 56, that is u = M_start / r_th = 0.4950 ± 0.0001, flat. The member's mass at its
  throat, r_th / 2, is 1.0 % above it (r_0 / r_th = 0.990: the first trapped cell sits just inside the throat radius).
- **The falling dM_end / dr_th is not resolved at the first trapped cell and is on the mass at F = 2 in the smooth split.** The slope falls from 0.2296 ± 0.0005 (t_dep 30 .. 38) to 0.2241 ± 0.0001
  (46 .. 54) at h = 0.005 (0.2292 → 0.2235 at 0.01). At the first trapped cell the verdict is undetermined at both h (formation share −0.55 [−23, +14] and −3.05 [−6.1, +3.9]). At F = 2 the formation
  share is +2.26 [+2.16, +2.79] and +2.29 [+2.18, +2.37] and the late flux opposes it (−1.28 [−1.61, −1.22], −1.28 [−1.33, −1.21]). So the two falls are not carried by the same part, and the second
  depends on where formation is declared: by F = 2 the horizon has accreted 45 % of its flux (M_start − M_ref = 0.124 of the 0.274 at t_dep = 54).
- **The first law holds** from the first trapped cell to F = 20 and over the whole series, every member, to 1.3e-4 (h = 0.01) and 3.1e-5 (0.005) against the bar 2e-2 (#41's RC4). The settled mass is M_start + I_flux
  to 3.0e-5 and 6.9e-6 (second order in h).
- **One check fails: HX** (the two h agree on M_start and I_flux member by member, bar 3e-4): max 4.4e-4 and 4.3e-4. It is the grid's quantization of the first trapped cell, not the first law (below).

## Acceptance (36 checks, 35 pass, 1 fails; exit 1)

| id | what | bar | value at the records |
|---|---|---|---|
| FL20 | first law, first trapped cell to F = 20, every member | 2e-2 | 1.25e-4 (h = 0.01), 3.07e-5 (0.005) |
| FLALL | first law, whole series, every member | 2e-2 | 2.09e-4, 4.9e-5 |
| CLOS | plateau − M_start − I_flux | 1.5e-4 | 3.0e-5, 6.9e-6 |
| MCELL | M_start against the cell-centered mass of the first cell | 1e-4 | 1.0e-5, 3.0e-6 |
| TH | `tl.member_M` at r_th equals r_th / 2 | 1e-4 | 1e-9 |
| REPL, XFL | the plateau and the flux integral against #253's and the stored | 1e-12, 1e-9 | 0, 0 |
| CLSH | the closure's share of the slopes | 0.15 | ≤ 0.02 |
| VERDDEC, VERDH | the two splits and the two h agree where determined | as stated | pass; F = 2 shares differ by 0.003 between the h |
| PLF0 .. PLF5 | planted exact Schwarzschild and planted flux (before and after F = 20, a pulse at F = 2) through the same code | 1e-4 .. 1e-6 | pass (6.7e-11 for the integral, 7.5e-5 for PLF0) |
| PLS-A .. N2, -SH, PLD | planted shares and verdicts (formation, flux, both; jitter 1e-4, 3e-4) | exact | pass |
| **HX** | M_start and I_flux of the same member at the two h | 3e-4 | **fails: 4.4e-4, 4.3e-4 (27 members)** |

HX is a result, not changed. Six members exceed the bar: #387 t_dep = 32 (4.4e-4), #400 t_dep = 50, 52, 56 (4.35e-4, 3.8e-4, 3.1e-4) and #267 e = 4, 5 (supplementary; 3.0e-4, 6.3e-4).
In each, M_start and I_flux move by the same amount in opposite directions (M_start + I_flux differs by ≤ 2.0e-5, the plateau by ≤ 4.5e-5). The cause is where the first trapped column is:
for 15 of 31 members it is 0.03 .. 0.09 in x+ (3 to 9 columns of h = 0.01) away at the other h (median over the 31: 0.0075; #400 t_dep = 50, 52, 56: 0.0575 = 5.8 columns; #387 t_dep = 32: 3.3 columns),
and M_start changes by the flux density there (0.0088 .. 0.0096 per unit x+) times that shift. The bar allowed 3.5 columns of h = 0.01 (density 8.5e-3 × 0.01 × 3.5); the shifts were up to 9. The README's
reading that the grid flags the first trapped cell within one cell is wrong at the records. *Update from #478* ([`settled_mass_first_law_split.md`](settled_mass_first_law_split.md); *numerical evidence*): the onset shift between h is
not the difference of r_- on the horizon between the h: r_- converges at second order and its difference is thirty times too small to move
the first column by three columns. Eight of 27 pairs have the horizon translated in x+ between the h (up to 0.074), the same at every F; in the
rest the first trapped cell sits at a different point of the same curve, a threshold effect of the cell test (r_+, r_- < −1e-2) whose cell
values are not stored (ONSET, the level model on r_-, fails: 1 of 5 within 20 %).
The F = 2 split, which does not use the onset, agrees between the h to 5.5e-5 (M_ref) and 3.7e-5 (I_late) (post hoc). The split at a horizon
label F_ref ≥ 1.01 agrees between the h to 7.4e-5 (M_ref) and 5.2e-5 (I_late) (#478): the onset's quantization is not in it.

## What the two splits are

| | cell (the issue's) | F = 2 |
|---|---|---|
| formation = | M at the first trapped cell, r_+ = 0 | M at the column where F = e^{−f} reaches 2 (interpolated in ln F) |
| flux = | integral after it | integral from there |
| value at t_dep = 54, h = 0.005 | 0.5227, −0.2742 | 0.3985, −0.1500 |
| h-dependence | the onset column moves 3 to 9 columns between h: M_start up to 4.4e-4 | M_ref up to 5.5e-5 (second order on a planted case, PLF4) |

Shares are slopes in t_dep (least squares) over the total slope, intervals from 1000 bootstrap resamples of the members (the declared verdict rule is in the README). The answer is the cell
verdict if determined, else the F = 2 verdict.

## Mass at formation against the member's mass at departure (h = 0.005)

`M_th` = r_th / 2 is the static member's mass function at its throat (p = 0) for the departure state (r_th, γ₁); the asymptotic masses m₊, m₋ of the member are +0.0447, −0.0516 (#225), far from M_start.

| t_dep | r_th | M_th = r_th/2 | M_start | M_start − M_th | I_flux | M_end | u = M_start/r_th | 1 + φ | M_end / r_th |
|---|---|---|---|---|---|---|---|---|---|
| 22 | 1.009120 | 0.504560 | 0.499316 | −0.005244 | −0.261574 | 0.237748 | 0.494804 | 0.476136 | 0.235599 |
| 30 | 1.019603 | 0.509801 | 0.504584 | −0.005217 | −0.264275 | 0.240316 | 0.494883 | 0.476252 | 0.235695 |
| 38 | 1.031325 | 0.515662 | 0.510470 | −0.005193 | −0.267459 | 0.243016 | 0.494965 | 0.476053 | 0.235635 |
| 46 | 1.043439 | 0.521720 | 0.516605 | −0.005114 | −0.270857 | 0.245753 | 0.495099 | 0.475697 | 0.235522 |
| 54 | 1.055615 | 0.527807 | 0.522670 | −0.005137 | −0.274195 | 0.248481 | 0.495133 | 0.475395 | 0.235390 |
| 56 | 1.058643 | 0.529321 | 0.524099 | −0.005222 | −0.274949 | 0.249156 | 0.495067 | 0.475388 | 0.235354 |

(u (1 + φ) = M_end / r_th up to the closure.) The full table at both h and the figure `settled_mass_first_law.svg` (first-law terms against t_dep) are in the output of record and raw.

## Other ranges (post hoc, reported)

| range | h | total slope of ln (M_end / r_th) | cell | F = 2 |
|---|---|---|---|---|
| #267 e = 7 .. 12 (t_dep 11.6 .. 21.7, rising) | 0.005 | +4.84e-4 ± 7.2e-5 | both (0.45 / 0.55) | formation (+1.32 [+1.27, +1.44]) |
| #387 t_dep = 22 .. 38 | 0.005 | +1.1e-6 ± 7.5e-6 | none | none |
| #400 t_dep = 38 .. 54 | 0.005 | −6.7e-5 ± 9.6e-7 | flux (+1.25 [+1.04, +1.37]) | flux (+0.80 [+0.74, +0.85]) |

On #267's rising range the F = 2 formation carries the rise and the late flux opposes it; on #400's falling range the flux carries the fall. The turnover is between t_dep ≈ 30 and 38.

## Discrepancies and caveats (reported, nothing fixed quietly)

- "#267 (nine)" cannot be mapped to the ten stored chains e = 3 .. 12. FL20 gates e = 7 .. 12 (the six of #267's gates); e = 3 .. 6 are read before the stall has settled (t_dep at the floor 6.0 for e = 3, 4) and are supplementary.
- HX fails (above). The first trapped column depends on h by up to 9 columns; the F = 2 split was added in development, before the records, because M_start and I_flux of neighbouring members jitter oppositely at one h; both splits are reported.
- CLOS and CLSH bars came from the development set at h = 0.02 (closure 1.2e-4, share 0.10 .. 0.11); at the records the closure is 4 .. 17 times smaller (second order in h).
- I read two members' `member.json` at h = 0.005 (#387 t_dep = 26, #400 t_dep = 42) and printed #267's M_start before the README; no decomposition or share was computed on a record before the README was committed.
- Mutations were run in development (h = 0.02, the members as their own twin h for HX): ten, each fires a declared set (README); `ref_off` fired nothing until PLF5 was added in development.
- The first commit's title is 76 characters (limit 72); it is pushed and not amended.

## Proposed text (not applied)

`settled_mass_member.md`, after the #387 paragraph:
> *Update from #401* (`settled_mass_first_law.md`; *numerical evidence*): the first law along the horizon closes to 1.3e-4 (h = 0.01) and 3.1e-5 (0.005) for every member of #267, #387 and #400 (bar 2e-2).
> The settled mass is the mass at the first trapped cell, M_start = r_th / 2 − 0.0052, plus the flux accreted after it. Over t_dep = 30 .. 54 the falling M / r_th (−5.9e-5 per unit t_dep) is carried by that flux
> (share 0.96 [0.89, 1.08] at F = e^{−f} = 2; 1.1 to 1.2 at the first trapped cell), while M_start / r_th = 0.4950 is flat. The falling dM / dr_th is undetermined at the first trapped cell (M_start moves by up to
> 4.4e-4 between h) and sits on the mass at F = 2 (share 2.3) with the later flux opposing it.

`critical_ghost.md` §1.3, as a sub-bullet of the #387 update:
> - *Update from #401*: along t_dep = 30 .. 54 the part of the settled mass that falls relative to r_th is the flux after formation; the mass at the first trapped cell is r_th / 2 − 0.0052 (u = 0.4950 flat). The first law closes to 1.3e-4.

Paper V, §"The settled black-hole mass", after the sentence on the member at departure:
> Along the stall the horizon's mass at the first trapped cell is $r_{\rm th}/2-0.0052a$, a constant fraction $0.4950$ of the throat radius, and the fall of $M/r_{\rm th}$ with the departure time is the flux
> accreted after formation (first law closing to $10^{-4}$).

Stale text (checked against the records, not edited): `settled_mass_member.md` and `critical_ghost.md` say "M / r_th stays at 0.2357 to 1e-4" (#387, t_dep ≤ 38). That holds to t_dep = 38 (0.23560 .. 0.23570 at h = 0.005)
and fails beyond: it is 0.23535 at t_dep = 56 (−2.8e-4).

## Recommended tasks

1. **Scan the split label toward the onset.** What: shares of the fall of dM / dr_th and of ln (M / r_th), and the h-agreement of M_ref and I_late, at F_ref = 1.01, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 10 (`F_refs` in `CRIT`, same code). Why: the onset column moves 3 to 9 columns between h, so the cell split's M_start is not an h-stable quantity,
   and the dM / dr_th answer changes from undetermined (onset) to formation (F = 2). Acceptance (can fail): a planted flux recovered to 1e-5 at every F_ref; M_ref(F_ref) agrees between the two h within 3e-4 down to the smallest F_ref where it can; a verdict for each F_ref with intervals.
   Depends on: this note. Stored runs only.
2. **Why the onset column depends on h.** What: r_+(x+) near the onset at the two h for #400 t_dep = 46, 50 and #387 t_dep = 32 (0.0025 and 0.0575 shifts), its crossing slope. Why: a slow zero crossing would turn a small difference in r_+ into several columns, and M_start would then be defined by the grid. Acceptance: the shift in x+ is
   predicted from the difference of r_+ and the crossing slope to 20 %, or the failure is reported. Depends on: none. Stored runs only.
3. **Apply the proposed text** to the three places above after review (coordinator).

## Reproduce

From `notes/wormhole_evolution`, `~/Source/negative-mass/.venv/bin/python`, `NUMBA_NUM_THREADS=1`:

    python settled_mass_first_law.py states --hs=0.01,0.005 --out=states_records.json
    python settled_mass_first_law.py analyze --states=states_records.json --hs=0.01,0.005 --out=DIR --cache=masses_cache.json   # exit 1: HX fails
    python settled_mass_first_law.py planted [--mutate=NAME]                                                                     # the planted block alone
    python plot_settled_mass_first_law.py DIR/first_law_members.json settled_mass_first_law.svg                                  # in negative-mass-raw/I401-mac, with data_graphs.py

Mutations: `flux_sign flux_scale start_shift cut_off plat_window pair_off share_swap ref_off th_off hdiff_scale` (`raw I401-mac/scripts/verify_muts.py`, declared sets in the README).
