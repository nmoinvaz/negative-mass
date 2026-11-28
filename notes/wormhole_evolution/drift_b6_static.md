# The h² part of the D = 6 throat speed on the static wormhole (#352)

The planted null of #325's recommended task 2. Family G of #40 at D = 6 with the normal pulse B = 0: a ghost pulse A tuned to p*ₕ(0, h) on the static wormhole, at h = 0.005, 0.0025, 0.00125, read as #325 reads B > 0
(`g_d6.rdot_at`, the pair's mean, τ ± 0.5). The runs are #228's drivers unchanged except one replaced function: `throat_drift.job_bisect` takes its bracket from `bracket_of`, which is empty at B = 0, so
[drift_b6_static.py](drift_b6_static.py) `bisect` substitutes the hand bracket (0.3, 3) × 89 h² and calls `job_bisect` itself; the pairs are `g_d6.py drift stall --B=0`. The analysis is the same file
(`analyze`; it imports `g_d6.py`, `throat_drift.py`, `threshold.py` and `drift_b6.py` unchanged).
Output of record: [drift_b6_static_output.txt](drift_b6_static_output.txt) (`python3 drift_b6_static.py analyze`, exit 0, 27 of 27 checks pass).
Raw output, with the criteria written before the runs of record: negative-mass-raw `I352-dh610` (README parts 1 to 3). Status words as in AGENTS.md: every number below is *numerical evidence*.
No sentence says a result is new.

## Answer

**The static wormhole carries the h² part: ṙ(8) at B = 0 is −5.833e-4, −1.3335e-4, −3.249e-5 at h = 0.005, 0.0025, 0.00125, within 0.6, 2.6 and 12 % of the issue's −5.8e-4, −1.3e-4, −2.9e-5 (bar 30 %), and what B = 0.01
adds to it is the same at the three h to 0.5 %.**

| h | p*ₕ(0, h) | p*ₕ / h² | r_th − 1 at t = 8 | ṙ(8) at B = 0 (δ = 1e-10, τ ± 0.5) | the issue's target | ratio | ṙ(8)(B = 0.01) − ṙ(8)(B = 0) |
|---|---|---|---|---|---|---|---|
| 0.005 | 2.232927e-3 | 89.317 | −5.355e-3 | −5.8330e-4 | −5.8e-4 | 1.006 | +3.7222e-4 |
| 0.0025 | 5.557915e-4 | 88.927 | −1.272e-3 | −1.3335e-4 | −1.3e-4 | 1.026 | +3.7377e-4 |
| 0.00125 | 1.387981e-4 | 88.831 | −3.14e-4 | −3.2488e-5 | −2.9e-5 | 1.120 | +3.7401e-4 |

- **Order.** The observed order log₂((x₀ − x₁)/(x₁ − x₂)) of ṙ(8) at B = 0 is 2.157 (B = 0.01: 2.159, B = 0.014: 2.159, B = 0.03: 2.193 in #325's record); p*ₕ(0, h) has order 2.008. ṙ(8) = −d h² with d = 23.3, 21.3, 20.8.
- **The limit is zero.** ṙ(8) at B = 0 extrapolated to h = 0 is −3.3e-6 (observed order) or +1.1e-6 (second-order Richardson), against −3.2e-5 at the finest h; p*(0) is +8.1e-7 or −2.0e-7
  (against 1.39e-4 at the finest h). The pair around the static wormhole's own threshold drifts only by the scheme.
- **The h² part is additive in B.** The ṙ(8) of #325's B = 0.01, 0.014, 0.03 minus the B = 0 value at the same h is +3.7222e-4, +3.7377e-4, +3.7401e-4; +7.5747e-4, +7.6019e-4, +7.6069e-4; +4.3905e-3, +4.3941e-3, +4.3924e-3
  (h = 0.005, 0.0025, 0.00125): h-independent to 0.5, 0.4 and 0.08 %, while the raw values at B = 0.01 change by 5.5e-4 (from −2.1e-4 to +3.4e-4). The resolution part of the exponent vanishes:

  | B | raw, h = 0.005, 0.0025, 0.00125 | raw second-order Richardson | B = 0 subtracted, the same three h |
  |---|---|---|---|
  | 0.01 → 0.014 | n/a (ṙ < 0 at 0.005), 2.848, 2.250 | 2.105 | 2.112, 2.110, 2.110 |
  | 0.014 → 0.03 | 4.047, 2.515, 2.348 | 2.299 | 2.306, 2.302, 2.301 |

  One h is enough after the subtraction. The extrapolation #325 used for B = 0.01 (3.7069e-4, observed order) is 0.4 to 0.9 % below the subtracted values (3.7222e-4 … 3.7401e-4); the second-order Richardson value (3.7522e-4) is 0.3 to 0.8 % above them.
- **Why the finest target is 12 % off.** The issue's −2.9e-5 is B = 0.01's ṙ(8) at h = 0.00125 (3.415e-4) minus its extrapolation (3.707e-4). The subtracted value 3.740e-4 differs from that extrapolation by 3.3e-6, which is 11 % of 2.9e-5:
  the miss at the finest h is the extrapolation's, not the null's.

| acceptance (issue #352) | verdict | numbers |
|---|---|---|
| the pair around A = p*ₕ(0, h) on the static wormhole at D = 6, h = 0.005, 0.0025, 0.00125, bisected from the hand bracket (0.3, 3) × 89 h², ṙ(8) read as #325 does | **met** | 3 bisections to hi − lo = 7.0e-13 (37, 35, 33 runs), the hand bracket unmoved at every h; pairs at δ = 1e-10 and 1e-11 |
| ṙ(8) at B = 0 equal to −5.8e-4, −1.3e-4, −2.9e-5 within 30 % | **met** at all three h | ratios 1.006, 1.026, 1.120 |
| each check has a `--mutate=` whose effect is computed before it is declared | **met** | README part 2 (development data), the record below |

## What ran

dh610-fedora, one thread per run, `nice -n 10`, three processes (one chain per h), systemd units `nm-i352-*`, 2026-11-28 10:54 to 11:29 (load 1 to 9 of 20 threads, shared with choptuik-large-d).

| run | h | cost (wall, one thread) |
|---|---|---|
| pilot, B = 0 bisection (development, then rerun as the record) | 0.005 | 78 s (37 runs, 213 MB); the record 177 s under load 5, same p*ₕ bit for bit |
| bisections of record | 0.005, 0.0025, 0.00125 | 177, 401, 1182 s (37, 35, 33 runs; 187, 196, 221 MB) |
| pairs p*ₕ ∓ 1e-10 | 0.005, 0.0025, 0.00125 | 27, 55, 197 s (213, 243, 301 MB) |
| pairs p*ₕ ∓ 1e-11 | 0.005, 0.0025, 0.00125 | 28, 58, 204 s |

The hand bracket (0.3, 3) × 89 h² held at every h (p*ₕ / h² = 89.3, 88.9, 88.8: inside (26.7, 267)). Costs and exit codes of every run (9 of 9 rc 0, empty stderr): raw `runs/SUMMARY.txt`.

## The drift of the tuned static wormhole

ṙ = dr_th/dτ of the pair's mean (local linear fit over τ ± 0.5), at t = 6 … 11, in brackets where the pair leaves its window (|odd| ≤ 3e-4) over the fit:

| h, δ | t = 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| 0.005, 1e-10 | −5.390e-4 | −5.766e-4 | −5.833e-4 | −5.892e-4 | (−5.968e-4) | (−8.047e-4) |
| 0.0025, 1e-10 | −1.232e-4 | −1.321e-4 | −1.334e-4 | −1.332e-4 | (−1.236e-4) | (−1.854e-4) |
| 0.00125, 1e-10 | −3.009e-5 | −3.227e-5 | −3.249e-5 | −3.167e-5 | (−2.387e-5) | (−1.003e-4) |
| 0.005, 1e-11 | −5.390e-4 | −5.766e-4 | −5.833e-4 | −5.891e-4 | −5.934e-4 | (−5.912e-4) |
| 0.0025, 1e-11 | −1.232e-4 | −1.321e-4 | −1.335e-4 | −1.347e-4 | −1.341e-4 | (−1.217e-4) |
| 0.00125, 1e-11 | −3.009e-5 | −3.226e-5 | −3.242e-5 | −3.108e-5 | (−1.685e-5) | (+1.078e-4) |

- The pair at δ = 1e-10 is linear at t = 8 at every h (t_L = 9.85, 9.88, 9.89; the windows ±0.25, ±0.5, ±1 give ṙ(8) within 1.4e-7, 1.2e-7, 7.8e-8 of each other), and the two δ agree to 1.8e-5, 1.2e-3, 2.0e-3 (bar 2 %).
- The drift is nearly flat between t = 7 and 9 (ṙ(9)/ṙ(7) = 1.022, 1.008, 0.981 at the three h, δ = 1e-10 rows); by arithmetic on the δ = 1e-11 rows ṙ(10)/ṙ(8) − 1 is +1.7 % at h = 0.005 and +0.4 % at 0.0025
  (not inside the window at 0.00125). So the h² part does not rise by 5 to 15 % between t = 8 and 10 as #325's ṙ does at B = 0.01 (ρ = 0.078); the transient there is not this part.
- ṙ is negative: the tuned static throat shrinks, r_th − 1 = −5.4e-3, −1.3e-3, −3.1e-4 at t = 8 (−d h² with d = 214, 204, 201).
- The planted exact static throat of PL1_6 (radius 1.2, t ≤ 2.7, another radius and time window, so not the same quantity) has max |ṙ| = 4.3e-5 at h = 0.00125, the size of ṙ(8) at B = 0 there (3.2e-5). The reader alone
  is exact to 2.1e-10 (PLS), so the h² part belongs to the scheme, not to the estimator.

## Checks of record and mutations

`drift_b6_static_output.txt`: 27 checks, 27 pass, none skipped. Planted controls written before the data (README part 2): PLS (the reader at the scale of the targets: worst error 2.1e-10 against the bar 3e-6) and PLN (NUL and ORD
on planted triples: −d h² passes both; zeros, B = 0.01's own ṙ(8) and −k h fail NUL; zeros and −k h fail ORD); #228's PL1_6, PL2_6, PL3_6 pass unchanged.

| check | verdict | numbers |
|---|---|---|
| BIS (3), BRK (3) | pass | hi − lo 7.0e-13; bracket = the hand bracket to 1e-12, no end moved |
| JOB0 (6) | pass | fates (−1, +1) at δ = 1e-10 and 1e-11, every h |
| WIN8 (3), DLT (3) | pass | t_L = 9.85, 9.88, 9.89; δ agreement 1.8e-5, 1.2e-3, 2.0e-3 |
| NUL (3), ORD | pass | ratios 1.006, 1.026, 1.120; order 2.157 in [1.7, 2.3] |
| PLS, PLN, PL1_6, PL2_6, PL3_6 | pass | |

Mutations (`drift_b6_static.py mutate-all` on the frozen record, `runs/mut/`; the verdicts that change against the unmutated analysis, compared with README part 2):

| mutation | changes on the record | declared in README part 2 |
|---|---|---|
| `bis_tol` (hi − lo × 1000) | BIS at the 3 h | BIS at every h |
| `brk_scale` (declared bracket × 10) | BRK at the 3 h | BRK at every h |
| `fate_swap` | JOB0 at all 6 (3 h, 2 δ) | JOB0 at every h and δ |
| `dl_scale` (× 1.05) | DLT at the 3 h | DLT at every h |
| `rd_scale` (ṙ(8) × 2) | NUL at the 3 h | NUL at every h |
| `tgt_swap` (targets reversed) | NUL at h = 0.005, 0.00125 (the middle target is unchanged), PLN | PLN, and NUL where the value is outside 30 % of the swapped target |
| `ord_swap` (h reversed) | ORD, PLN | PLN, ORD |
| `nul_tol` (bar × 10) | PLN | PLN |
| `odd_scale` (\|odd\| × 100) | WIN8, NUL, DLT at the 3 h, **and ORD** (skipped: no value inside the window) | WIN8, NUL, DLT at every h |
| `tau_unit` | PLS, PL3_6 | PLS, PL3_6 |
| `rth_diag` | PL2_6 | PL2_6 |

Each fires its declared set; `odd_scale` also changes ORD, which reads the same windowed values (a superset the declaration did not list). With `rd_scale` and `tgt_swap` the NUL fails are the mutated inputs' fails, not the data's.

## What the other notes should now say (proposals; not applied)

**`drift_b6.md`**
- "Answer", after the resolution sentence: *The resolution part of ṙ(8) at B ≤ 0.03 is the static wormhole's own (#352, `drift_b6_static.md`): at B = 0, tuned to p*ₕ(0, h), ṙ(8) = −5.83e-4, −1.33e-4, −3.25e-5 at h = 0.005, 0.0025, 0.00125
  (order 2.16; extrapolated to h = 0: −3e-6), and ṙ(8) of B = 0.01, 0.014, 0.03 minus it is h-independent to 0.5 %, 0.4 %, 0.08 %. With it subtracted the exponent is 2.11 (0.01 to 0.014) and 2.30 (0.014 to 0.03) at each of the three h
  (Richardson without it: 2.105, 2.299).*
- Discrepancy 8 (the Richardson exponents assume second order): the order of the B = 0 null is 2.157, in the same range as B = 0.01, 0.014, 0.03 (2.16, 2.16, 2.19).
- Recommended task 2 is done (#352).
- The sentence on "the h² part of p*ₕ ... its scale-mode momentum is the h² part of ṙ" (the p*ₕ paragraph) becomes a measurement: p*ₕ(0, h) = 89.3, 88.9, 88.8 h², and the ṙ(8) it leaves on the static wormhole is −21 h² to −23 h².

**`g_d6.md`**, "The drift": at B ≤ 0.03 the resolution part can be removed by subtracting the B = 0 value at the same h (#352); B = 0.04 and above are not tested.

**`throat_drift.md`**, "Limits", the D = 6 bullet: "At h = 0.0025 ṙ(8) is low by 1.0e-4 at B ≤ 0.04 (an h² part, second order), so exponents below B = 0.04 need the second h" gets: *the part is the static wormhole's
own (−1.3e-4 at B = 0, h = 0.0025, #352) and is additive in B for B ≤ 0.03*.

**Paper V** (`paper/5-ellis-threshold/main.tex`), the drift paragraph, after the D = 6 exponent sentence (l. 385 to 387):
In $D=6$ the part of the speed that depends on the spacing is the static wormhole's own: tuned to $\pst(0,h)$ with no normal pulse, the throat radius drifts at $\dot r=-5.8\times10^{-4}$, $-1.3\times10^{-4}$, $-3.2\times10^{-5}$ at $t=8$ for
$h=0.005$, $0.0025$, $0.00125$ (order $2.16$, zero in the limit), and the speed at $B=0.01$, $0.014$, $0.03$ minus it does not depend on $h$ to $0.5\,\%$, so the exponents $2.11$ ($0.01$ to $0.014$) and $2.30$ ($0.014$ to $0.03$) are not resolution artifacts (\#352).
`paper_numbers.py` has no entry for these; they would need one.

## Discrepancies and things that failed

1. **Nothing failed.** 27 of 27 checks pass; no criterion was moved.
2. **NUL at h = 0.005 was not blind.** The pilot's ṙ(8) = −5.8330e-4 was seen before README part 2 was written (README says so). The criteria are the issue's. h = 0.0025 and 0.00125 were run only after part 2.
3. **The finest target misses by 12 %, inside the bar**, because the issue's −2.9e-5 is a difference of 3.4e-4 and an extrapolation that is 0.9 % low (above); the bar was not changed.
4. **Reported lines added after the runs of record** (analysis only, the runs are unchanged): `PHADD`'s mean and spread, `PHSUB`, and `PHREF` at B = 0.014 and 0.03 (README part 2 declared `PHREF` at B = 0.01). `analyze2.log` and `analyze3.log`
   differ from `analyze.log` in these lines only (`diff`, README part 3); the output of record is `analyze3.log`. A first mutation sweep on the record was stopped when the script changed (`runs/mut/partial1/`) and rerun on the final script.
5. **`rd_scale`** was × 1.4 in the first development sweep and × 2 from the declaration (README part 2): × 1.4 fires NUL only where the ratio exceeds 0.93.
6. The subtraction is tested at B = 0.01, 0.014, 0.03 only; whether it holds at B ≥ 0.04 (where the h² part is a smaller fraction of ṙ) is not measured here.
7. `threshold.py`'s hash differs from #325's (task 4 of #228 landed on main); the code of the runs is the worktree at 756d063 plus `drift_b6_static.py`.

## Recommended tasks

1. **The subtraction on the whole nine-B table.** What: recompute `drift_b6.py`'s exponent table with ṙ(8) of each B minus the B = 0 value at the same h (analysis of stored runs: B = 0.04, 0.07 at h = 0.0025, 0.00125 from #228, B = 0.1, 0.2 at one h).
   Why: this note removes the resolution part at B ≤ 0.03; the table has 0.04 → 0.07 at −0.016 and the rest unresolved. Acceptance (can fail): the spread over h of each subtracted exponent at B ≤ 0.07 is at most 0.02, and the subtracted exponents at B ≥ 0.07 equal #325's to 0.01. Depends on: this note.
2. **LIN3 with the h² part removed.** What: ρ = ṙ(10)/ṙ(8) − 1 of #325's δ = 1e-11 pairs at B = 0.01 … 0.04 with the B = 0 series of this record (the δ = 1e-11 pairs at h = 0.005, 0.0025) subtracted at the same h. Why: at B = 0 ṙ is flat in t (ρ = +1.7 %, +0.4 %),
   while #325's ρ at B = 0.01 is 0.078 (h = 0.0025) and failed its bar 0.05; the subtraction changes ρ by the null's own ṙ(8) − ṙ(10). Acceptance (can fail): ρ at B = 0.01 after the subtraction against the declared bar 0.05, at h = 0.0025 (h = 0.00125 has no δ = 1e-11 B = 0 value at t = 10 inside the window). Depends on: this note, #325.
3. **The same null at D = 5.** What: the pair around p*ₕ(0, h) at D = 5 at #255's three h, ṙ(8) as here. Why: #255's ṙ∞ ∝ B^3.16 at D = 5 was read at h without a null. Acceptance (can fail): the observed order of ṙ(8) at B = 0 in [1.7, 2.3] and ṙ(8)(B = 0.04) minus ṙ(8)(B = 0)
   h-independent to 5 % over the three h. Depends on: this note, #255.

## Files

`drift_b6_static.py` (`bisect`, `analyze`, `mutate`, `mutate-all`), `drift_b6_static_output.txt`, this note; raw `negative-mass-raw/I352-dh610` (README with the criteria, `runs/` bisections, pairs, `runs/analysis/`, `runs/mut/`, `dev/` the pilot and the
development mutations, `scripts/`).
