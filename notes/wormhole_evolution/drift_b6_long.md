# G at D = 6, B = 0.2 and 0.15: p*ₕ to 1e-12 and the pair p*ₕ ∓ 1e-10 on a triangle to t = 70 (#326)

The runs that #228 (B = 0.2) and #325 (B = 0.15) could not judge: their pairs at p*ₕ ∓ 1e-10 had no #40 event for the + side inside the
triangle t ≤ 34 (JOB6 failed), and B = 0.2's bisection had stopped at its 2 h limit (bracket 7.0e-12). Driver and analysis:
[drift_b6_long.py](drift_b6_long.py), which imports `g_d6.py`, `throat_drift.py`, `threshold.py` and `throat_locus.py` unchanged and changes the size
of the triangle only. Output of record: [drift_b6_long_output.txt](drift_b6_long_output.txt) (`python3 drift_b6_long.py analyze`, exit 1: two checks of the
resolution part fail, listed below). Raw output, with the criteria written before the runs of record and the post hoc runs declared as such:
negative-mass-raw `I326-dh610` (README parts 1, 2, 3, 3a, 4). Status words as in AGENTS.md: every number below is *numerical evidence*.
No sentence says a result is new.

## Answer

**JOB6 is met at B = 0.2 and 0.15 on a triangle that reaches t = 70, and the speeds do not change.** At δ = 1e-10 the events of #40 lie at

| B | h | p*ₕ | hi − lo | T (collapse side) | T (expansion side) | X | ṙ(8), ṙ(10), ṙ(12) against the stored pair |
|---|---|---|---|---|---|---|---|
| 0.2 | 0.0025 | 7.681202535064943e-02 | 8.71e-13 | 33.67 | 50.03 | 70 | −1.5e-9, −7.0e-9, −2.8e-8 (#228's pair, p* shifted by −3.05e-12) |
| 0.15 | 0.0025 | 3.412239114915812e-02 (#325's) | 9.80e-13 | 27.12 | 38.80 | 70 | 0, 0, 0 (the same amplitudes) |

The 6 stored points that were re-run on the longer triangle reproduce fate, T and cell bit for bit (RP). ṙ(8, 10, 12) = 0.202887, 0.175240, 0.151396 (B = 0.2)
and 0.163174, 0.141387, 0.122990 (B = 0.15), as in #228 and #325. **B = 0.15 now has a second h** (the cheaper form, README part 3): the local
ṙ at t = 8, 10, 12 agrees between h = 0.0025 and 0.00125 to 1.4e-5, 6.4e-6, 1.3e-5 (bar 1e-4), and the exponent of ṙ between B = 0.1 and 0.15 has the resolution part
−0.0001, +0.0001, 0.0000 (1.3649, 1.1909, 1.0913 at the finest h). B = 0.2 still has one h. After t = 12 the speed keeps falling: ṙ(16) = 0.1195 at B = 0.2
and ṙ(20) = 0.0826 at B = 0.15 (post hoc: ṙ ∝ t^−0.76 over t = 8 to 16 and t^−0.74 over t = 8 to 20 between the end points).

| acceptance (issue #326 and the coordinator's comment) | verdict | numbers |
|---|---|---|
| p*ₕ at B = 0.2 to hi − lo ≤ 1e-12 within 3 h (BIS) | **met** | 8.71e-13, 36 stored points and 3 new runs, 7918 s = #228's 6748 s + 1171 s |
| p*ₕ at B = 0.15 to ≤ 1e-12 within 3 h (BIS) | **met**, #325's bisection | 9.80e-13, 3848 s |
| pair p*ₕ ∓ 1e-10 to t = 70, JOB6 met at both B (JOB6L) | **met** | fates (−1, +1), events inside X = 70 (table above) |
| ṙ(8, 10, 12) of the new pairs equal the stored values to 1e-6 (RDOT) | **met** | largest difference 2.8e-8 (B = 0.2), 0 (B = 0.15) |
| h = 0.00125 at one B, ṙ(8, 10, 12) agreeing to 1e-4 (HC) | **met** in the cheaper form; two of its supporting checks fail | HC 1.4e-5, 6.4e-6, 1.3e-5 at B = 0.15; HCNO and HCOFF fail (below) |
| each check has a `--mutate=` whose effect was computed before it was declared | **met** | README parts 2 and 3a; effect on the record below |

## What ran

dh610-fedora, one thread per run, `nice -n 10`, at most 4 compute processes, systemd units `nm-i326-*`, 2026-11-28 08:17 to 10:39 (load 12 to 23 of 20 threads,
shared with choptuik-large-d). Costs and exit codes of every run (all rc 0): raw `runs/SUMMARY.txt`.

| run | h | X | cost (wall, one thread, peak memory) |
|---|---|---|---|
| pilot: fate run, B = 0.2, p* + 1e-10 (T = 49.94) | 0.0025 | 70 | 354 s, 230 MB |
| bisection B = 0.2, 3 new runs (T = 60.06, 62.71, 66.80) | 0.0025 | 72 each | 460, 387, 323 s (1171 s with the start), 216 MB |
| controls RP: B = 0.2 (4 points, T = 37.2 … 57.9), B = 0.15 (2 points, T = 38.9, 49.8) | 0.0025 | T + 2 | 74 … 342 s; 147, 260 s |
| pairs ∓ 1e-10, B = 0.15, B = 0.2 | 0.0025 | 70 | 615 s (312 + 295), 658 s (252 + 394); 409 MB |
| HC bisection B = 0.15 to 2e-9 (29 runs; 11 of them fate 0, 2317 s) | 0.00125 | the job's own cap | 5867 s, 243 MB |
| HC pairs ∓ 1e-8: centered, offset by +1e-9 (h = 0.0025); centered (h = 0.00125) | 0.0025; 0.00125 | 45 | 374, 406 s; 1171 s (539 + 630), 385 MB |

The run cost is about 0.8 to 1.2 µs per cell (s_max·j − j²/2 cells for an event at row j), under this machine's load. The cost of a run is set by where the event lies and by the triangle the run was
given: the pair at B = 0.2 stops at the events (T = 33.7 and 50.0) long before t = 70, so the longer triangle cost 10 min, not the 4 times #228's 2 to 4 min that the issue estimated.

## The bisection of B = 0.2

#228's stopped bisection (36 runs, 6748 s, bracket 6.97e-12) is continued by the same `job_bisect` from the same declared bracket: an amplitude that #228 already ran is returned from its stored
point (marked `memo`), a new one is run. The new runs, all at X = 72 (see the discrepancies):

| amplitude | fate | T | cost | bracket after |
|---|---|---|---|---|
| 7.681202535369897e-02 (= #228's stopped midpoint) | +1 | 60.06 | 460 s | 3.49e-12 |
| 7.681202535195637e-02 | +1 | 62.71 | 387 s | 1.74e-12 |
| 7.681202535108508e-02 | +1 | 66.80 | 323 s | 8.71e-13 |

p*ₕ = 7.681202535064943e-02 against #228's stopped midpoint 7.681202535369897e-02: shift −3.05e-12, 3.1 % of 1e-10 (the stored pair straddled either way). The new events lie at T = 60.1, 62.7 and 66.8 against #228's last stored 57.9.

## The checks (`drift_b6_long_output.txt`: 16 checks, 14 pass, 2 fail)

| check | verdict | numbers |
|---|---|---|
| BIS (B = 0.2, 0.15) | pass | 8.71e-13, 7918 s; 9.80e-13, 3848 s |
| RP (B = 0.2: 4 of 36 stored points; B = 0.15: the 2 ends) | pass | fate, T and cell equal bit for bit, 6 of 6 |
| JOB6L (both B) | pass | above |
| RDOT (both B) | pass | above |
| NO6L (both B) | pass | max \|odd\| over t ∈ [6.5, 12]: 9.3e-7 (B = 0.2), 3.2e-6 (B = 0.15) |
| HCBIS | pass | 1.94e-9, 29 runs, 5867 s (limit 7200 s) |
| HCJOB | pass | fates (−1, +1), T = 19.75, 29.52 (h = 0.0025), 19.69, 29.63 (h = 0.00125), X = 45 |
| HCDEL (the pair ∓ 1e-8 against the pair of record, h = 0.0025) | pass | ṙ differs by 9.6e-10, −1.8e-9, −2.3e-7 at t = 8, 10, 12 (bar 1e-5) |
| HC (h = 0.00125 against 0.0025, both ∓ 1e-8) | pass | −1.4e-5, −6.4e-6, −1.3e-5 (bar 1e-4) |
| **HCNO** | **fail** | max \|odd\| over t ∈ [6.5, 12] at δ = 1e-8: 3.24e-4 (h = 0.0025) and 3.21e-4 (h = 0.00125), both at t = 12.00, against 3e-4 |
| **HCOFF** (the pair at p*ₕ + 1e-9 ∓ 1e-8 against the centered pair, h = 0.0025) | **fail** | +1.1e-6, +6.8e-6, +3.6e-5 at t = 8, 10, 12 (bar 1e-5): the t = 12 value fails |

Both failures are results and no bar was moved. HCNO: README part 3 estimated max |odd| at δ = 1e-8 as 100 times B = 0.2's 9.3e-7; B = 0.15's is 3.2e-6 (so 3.2e-4), and the pair's mean is "the
tuned member" by #228's bar only to t = 11.9. HCDEL is the direct test that this does not move ṙ: the pair at δ = 1e-8 reproduces the pair of record at t = 12 to 2.3e-7. HCOFF: a center
off p*ₕ by 1e-9 moves ṙ(12) by 3.6e-5 (ṙ(10) by 6.8e-6, ṙ(8) by 1.1e-6), independent of δ (the mean carries the offset's unstable mode). The h = 0.00125 pair's center is the midpoint of a 1.94e-9 bracket,
so it is off p*ₕ by at most 9.7e-10: its ṙ(12) carries up to 3.5e-5, ṙ(10) up to 6.6e-6 and ṙ(8) up to 1.1e-6 from that. HC's differences at t = 8, 10, 12 (1.4e-5, 6.4e-6, 1.3e-5) are within the bar by 7 to 16
times and, at t = 10 and 12, within this offset: the resolution part of ṙ at B = 0.15 is about 1.4e-5 at t = 8 (9e-5 relative).

Mutations (`drift_b6_long.py analyze --mutate=NAME`, on the frozen record, `runs/mut/` in the raw folder; the verdicts that change against the unmutated analysis, with the sets computed on the development case
in README parts 2 and 3a):

| mutation | changes on the record | computed in development |
|---|---|---|
| `bis_tol` | BIS (both B) | BIS |
| `rp_shift` | RP (both B) | RP |
| `fate_swap` | JOB6L (both B), HCJOB | JOB6L, HCJOB |
| `rdot_off` | RDOT (both B) | RDOT |
| `odd_scale` | NO6L (both B) | NO6L, HCNO: **HCNO already fails on the record, so its verdict cannot change** |
| `hc_off` | HC | HC |
| `hcd_off` | HCDEL | HCDEL, HCOFF: **HCOFF already fails on the record** |

Each fires its declared set minus the checks that fail without it; nothing else changes.

## The pairs' later series (post hoc, gates nothing)

The pair's mean series ends where the + side stops (when #40's event and both locus levels r_min = 2, 3 are found): t = 16.89 at B = 0.2 and 21.49 at B = 0.15. Local ṙ (±0.5 in τ) and r_th − 1:

| t | B = 0.2 r_th − 1 | ṙ | B = 0.15 r_th − 1 | ṙ |
|---|---|---|---|---|
| 8 | 0.886255 | 0.202887 | 0.686942 | 0.163174 |
| 10 | 1.181789 | 0.175240 | 0.941988 | 0.141387 |
| 12 | 1.450199 | 0.151396 | 1.170860 | 0.122990 |
| 14 | 1.691350 | 0.133296 | 1.375930 | 0.108909 |
| 16 | 1.909239 | 0.119457 | 1.561225 | 0.098064 |
| 18 | | | 1.730709 | 0.089503 |
| 20 | | | 1.887404 | 0.082558 |

max |odd| reaches 1.4e-5 (B = 0.2, t = 16) and 3.3e-4 (B = 0.15, t = 18), so the pair is linear to the end of the series (t = 16.9) at B = 0.2 and to t = 17.8 at B = 0.15 (#325's t_L). The new and the stored pair agree on every common slice for r, l, f and t
(B = 0.15: bit for bit; B = 0.2: |Δr| ≤ 7.3e-7 from the p* shift) up to the last 283 slices of B = 0.15's series (t ≥ 20.99), where |Δτ| reaches 7.6e-6 and |Δv| 8e-4: the stored + side had no event and ran the
whole X = 34 triangle, the new one stops at its event, and the series' last window depends on where the run stops.

## What the other notes should now say (proposals; not applied)

**`g_d6.md`**
- "What ran", the B = 0.2 row of the drift bisections: add "finished in #326: 3 more runs at X = 72, hi − lo = 8.71e-13, p*ₕ = 0.07681202535064943 (the stopped midpoint was 0.07681202535369897)".
- The checks table: JOB6 at B = 0.2 "fail" → "met in #326: fates (−1, +1), T = 33.67, 50.03 on X = 70 (ṙ(8, 10, 12) unchanged to 2.8e-8)"; "12 of 41 checks fail" → 11 of 41 with that row.
- Discrepancy 5: B = 0.2's p*ₕ is now to 8.71e-13; its pair is the one of #326. Recommended task 3 is done (#326); discrepancy 9: B = 0.2 still has one h.

**`drift_b6.md`**
- The JOB6 row and discrepancy 2: B = 0.15 and 0.2 are met in #326 (fates (−1, +1), T = 27.12, 38.80 and 33.67, 50.03; the pairs reach t = 70); "Not repaired" → repaired by #326, ṙ(8, 10, 12) of both equal to 2.8e-8 or better.
- The exponent table's "resolution part": 0.1 → 0.15 is now −0.0001 (h = 0.00125 minus 0.0025; ṙ(8) at B = 0.15 is 0.163159 at h = 0.00125, 0.163174 at 0.0025, both ∓ 1e-8); 0.15 → 0.2 stays "none". *Update from #444, #445* ([`drift_b6_h2.md`](drift_b6_h2.md)): +0.0000 at t = 8.
  Discrepancy 9: B = 0.15 has two h (the second from a bisection to 2e-9 and a pair at ∓ 1e-8). Recommended task 3 is done (#326).

**`throat_drift.md`**
- "Limits", the D = 6 bullet (after #228's and #325's proposals): add that the speed at B = 0.15 and 0.2 keeps falling to the end of the pair's linear window (ṙ(16) = 0.0981 and 0.1195; ṙ(20) = 0.0826 at B = 0.15;
  post hoc ṙ ∝ t^−0.74 to −0.76 over t = 8 to 16 and 20), and that the B = 0.15 value of ṙ(8) has a resolution part of 1.4e-5 (h = 0.00125 against 0.0025).

**Paper V** (`paper/5-ellis-threshold/main.tex`): no change; its D = 6 drift numbers (#325's proposals: ṙ(8) = 0.094, 0.163, 0.203, the exponents) are those reproduced here, and no sentence depends on JOB6.

## Discrepancies and things that failed

1. **The cap wrapper did not update its bracket from new results** (`install_cap`, `drift_b6_long.py`): the three new runs of B = 0.2 all ran at X = 72.0 (README part 1 declared 63 … 72), and the HC bisection (no stored points, so no bracket) ran at the job's own cap
   (14 + ln(1/(hi − lo))/W, repeated at 1.4 on fate 0) instead of README part 3's 2.0 ln(2/(hi − lo)) + 1.8: 11 of its 41 runs found no event, 2317 s of its 5867 s. Fates, T and cells do not depend on X, so no result changes; only the cost. The code is fixed
   in the commit after the runs (the runs of record ran the code of commits a8d42a9 and 1cfc8df).
2. **HCNO and HCOFF fail** (above). README part 3 estimated max |odd| at δ = 1e-8 from B = 0.2 instead of B = 0.15.
3. **The mutations `odd_scale` and `hcd_off` fire one check less on the record** than on the development case, because HCNO and HCOFF already fail on it.
4. **B = 0.2's bisection is a continuation, not a rerun**: the first 36 runs are #228's stored points. Four of them (T = 37.2, 45.9, 51.4, 57.9) were re-run and reproduce bit for bit; the other 32 are read, not re-run. B = 0.15's bisection is #325's (two ends re-run).
5. **The HC pairs are at δ = 1e-8, not 1e-10**, and HC at B = 0.15 compares pairs whose centers are off p*ₕ by up to 9.7e-10 (h = 0.00125) and 0 (h = 0.0025): README part 3 declared it before the runs. A statement at δ = 1e-10 and 1e-12 needs the bisection to 1e-12 at h = 0.00125.
6. The progress post at 08:45 said "Commit 4 of `wip/i326-b02-long`"; the branch had two commits then (a8d42a9, 1cfc8df).
7. The end of B = 0.15's mean series differs by 7.6e-6 in τ and 8e-4 in v over the last 283 slices between the X = 34 and the X = 70 runs (above); t ≤ 12 is not affected (0 difference).
8. README part 1's cost estimate for the pair at X = 70 (about 4 times #228's pair) was wrong: 10 min, as the events lie at t ≤ 50.

## Recommended tasks

1. **B = 0.2 at h = 0.00125, as HC.** What: bisection of B = 0.2 at h = 0.00125 to 5e-10, the pairs at p_mid ∓ 3e-9 at both h, X = 60, the corrected cap rule. Why: the exponent 0.15 → 0.2 (0.757) has no resolution part. Estimate: about 1.5 to 3 h (B = 0.15 took 5867 s with
   40 % wasted on fate-0 runs; T is about 1.25 times larger at B = 0.2, so the cost is about 1.6 times), needs a waiver of the 2 h stop. Acceptance (can fail): ṙ(8, 10, 12) agree to 1e-4; max |odd| ≤ 3e-4 at δ = 3e-9 over t ≤ 12; the center's offset effect (3.6e-5 per 1e-9 at t = 12 at B = 0.15) measured at h = 0.0025.
   Depends on: this note.
2. **p*ₕ at B = 0.15, h = 0.00125, to 1e-12.** What: continue the HC bisection (bracket 1.94e-9, points in `runs/bisect_hc`) by 11 halvings at T = 36 … 50 (about 3 h at 1 µs per cell under this load), then the pair at ∓ 1e-10, X = 60. Why: removes HCNO and HCOFF, and turns HC into a statement at the declared δ.
   Acceptance: hi − lo ≤ 1e-12; JOB6L met; ṙ(8, 10, 12) at the two h within 1e-4. Depends on: this note; waiver of the 2 h stop.
3. **ṙ(τ) beyond t = 12 at B = 0.1 … 0.2.** What: read the speed of the stored pairs (B = 0.1, 0.15, 0.2) to the end of their linear windows (t = 16 … 20, above) and test the post hoc ṙ ∝ t^−0.75 against #272's linear response and the quasi-static throat. Why: the local ṙ does not saturate,
   and "the speed" at B ≥ 0.1 depends on t. Acceptance (can fail): a planted ṙ ∝ t^−α series recovers α to 1e-3 through the same code path; the α of the three B agree or differ by more than their window parts. Depends on: this note, #273.

## Files

`drift_b6_long.py` (the driver: `fate`, `bisect`, `pair`, `analyze`; the cap model and the analysis), `drift_b6_long_output.txt`, this note; raw `negative-mass-raw/I326-dh610` (README parts 1 to 4, `runs/`: pilot, bisection, controls, pairs,
HC runs, `runs/mut/`, `runs/SUMMARY.txt`; `dev/`: the development case's baseline and mutations; `scripts/`).
