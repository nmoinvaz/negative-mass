# Is there a second collapse window on the expanding side? Design (#42)

Question (the second bullet of #42): does the double-null code at D = 4 have a collapse window inside the expanding
side, like [GGS09b]'s ε_c ∈ [−0.09, −0.05]? If it has, is the window's edge the stable manifold of another static
member, or not static at all? The first bullet of #42 (which static wormhole near-threshold data approach) is answered
by #225 and #255 and is not redone here. This note is the design: it is committed and pushed before any run of record.
Driver: `second_window.py` (not yet written when this note is committed). Raw output and the README with the criteria:
negative-mass-raw `I42-rpi5`. Status words as in AGENTS.md. Nothing here says a result is new.

## 1. What [GGS09b] says (read from the TeX, not recalled)

Source: arXiv:0806.1370 e-print, kept in negative-mass-raw `I42-rpi5/src/ggs09b/` (not in this repository). sha256 of
the e-print `0c116b67de14283aefd972835bb801944aaf3f19fcc0c4342ac44a6dd7e6a3e3`, of its `phantom_num.tex`
`25a1d0099e022740a2c142c351516d645b14285a133e87b1abbc5fb5d7a1c541`. Line numbers below are that file's.

| item | quote (TeX) | line |
|---|---|---|
| what c̄ is | "c = c̄ + ½ log(x² + b²)", "the areal radius r = e^c", b = 1 after rescaling | 232–238, 486 |
| the data | "we perturb it with a Gaussian pulse: c̄_pert = c̄_static + ε_c e^{−(x−x_c)²/σ_c²}", a_pert = a_static | 445–454 |
| width | "w = 2√(log 2) σ_c" | 457–458 |
| sign that collapses | "We start with positive values of the amplitude ε_c and find that such perturbations induce a collapse of the throat" | 700–702 |
| sign that expands | "Once the values of the amplitude become negative the behaviour of the evolution changes. In the interval ε_c = [−0.04, 0.00) the wormhole expands instead of collapsing and no apparent horizon is found" | 1146–1149 |
| the second window | "Nevertheless, if we keep decreasing the value of the amplitude we find that for values in the interval ε_c = [−0.09, −0.05] the system collapses again into a black hole. In this range, the radius of the black hole increases from r_AH = 0.49 to r_AH = 0.53" | 1149–1154 |
| how it was found | σ_c = 0.5, x_0 = 0, ε_c from about +0.1 to about −0.1 in steps of 0.01 (r_AH = 0.51 at ε_c = 0.07, 0.45 at ε_c = 0) | 1138–1145 |
| the figure | "three regions … iii) … collapse"; "The four points with r_AH = 0 correspond to expanding wormholes" | 1161–1169 |
| the conclusion | "By exploring a wide region of negative values for the initial amplitude we also found a second threshold below which the wormholes collapse again into a black hole" | 1229–1231 |
| the abstract | "a second threshold for the amplitude is found on the negative real axis below which the wormholes collapse to a black hole" | 180–183 |

What the TeX does not contain: the number of members scanned beyond ε_c = −0.09 or where the collapse region ends, the
gauge of the scan (λ), any statement on whether the second threshold is a static member's stable manifold, and any
evolution inside the window beyond r_AH. The window's edge reading is therefore a single printed pair of numbers on a
step of 0.01: the edge lies in (−0.05, −0.04) and the text says "below which", so the collapse region may extend to the
end of the scan and not be a bounded window. The design below allows a half-open window.

**The data differ from ours.** [GGS09b]'s data are time-symmetric Cauchy data with an areal-radius (c̄) perturbation and
a gauge d = a + 2λc̄. Ours are characteristic data: a Gaussian φ pulse on the ray x⁻ = 0 (S mirrors it with odd parity
onto x⁺ = 0). Positive ε_c collapses in [GGS09b]; positive A expands in ours (S(+0.01, +0.05, +0.2) expand at D = 4,
S(−0.05) collapses at t = 3.147, #213). **No sign map between ε_c and A is claimed.** A window here is a statement about
these families. Finding none does not refute [GGS09b], and finding one does not reproduce it.

## 2. Families

All at D = 4 (n = 2), a = 1, 8πG = 1, field 0 the ghost, Gaussian pulses in φ (`dn._pulse`, kind 'phi': φ = A (g −
g(0)), g = exp(−((s − x_c)/w)²), w = 0.5) on the ray x⁻ = 0:

| family | data | x_c |
|---|---|---|
| S | ghost pulse mirrored with odd parity onto both rays (`threshold.family("S", A)`) | 3 |
| O | one-sided ghost pulse (`threshold.family("O", A)`) | 3 |
| S1.5 | S with the pulse centred at 1.5 (a custom pulse list; `threshold.family` fixes x_c = 3) | 1.5 |

At x_c = 1.5 the pulse's derivative on the ray at s = 0 is 12 e^{−9} A = 1.5e-3 A: the data start close to, but not at,
zero derivative. The pulse is `dn._pulse`'s, which subtracts g(0) so that φ = 0 at the corner. `second_window.py` builds
the three families itself (`family_sw(fam, A, xc)`) from `dn.ellis_rays` and checks that it equals `threshold.family` at
x_c = 3 to the bit (control C5).

## 3. Numerics

- h = 0.01 for the whole scan, h = 0.005 for the whole scan again (the confirmation). X = 28
  (`threshold.CRIT["X"]["S"][2]`, a rectangle of side X in x⁺, x⁻). N = X/h = 2800 and 5600 cells.
- Events, excision and thresholds are `threshold.CRIT`'s: trap_tol 1e-2, rexp 2, rcut 0.05, fcut 25. A collapse event is
  the first row with a cell with r₊, r₋ < −1e-2. An expansion event is the first row whose diagonal cell has r₊, r₋ >
  1e-2 and r ≥ 2. A tie goes to the collapse. `threshold.point` stops at the first event.
- E₀ is [SH02] (3.3), as `settled_mass.py` computes it (read-only import; quoted here from the file):

  ```python
  def initial_energy(Sp, h):
      """[SH02] (3.3): E(x+ = X, x- = 0) from the ray data (D = 4, f = 0): E = r/2 + r r_+ r_-, with r_- integrated along the ray from
      r_{+-} = -(r_+ r_- + 1/2)/r, r_-(0) = 0 (Heun). Returns the array E(x+) at the nodes."""
  def e0_of_family(h, A):
      """[SH02] (3.3) for family S at amplitude A: E(20, 0) minus the static value, from the ray data."""
      ...
      return float(initial_energy(d.Sp, h)[-1] - initial_energy(d0.Sp, h)[-1])      # N = round(20/h) nodes
  ```

For O and S1.5 the same function runs on that family's own '+' ray data (`dn.ellis_rays` at N = round(20/h)). E₀ is
reported for every member of the map. It does not set the fate in this family (S(±0.05) have E₀ = −0.012 and opposite
fates, #213), so it is a label, not a classifier.

## 4. The amplitude grid (fixed now)

For each family, both signs, |A| from 1e-3 to 1 in 20 points per decade: A = ± 10^(−3 + k/20), k = 0 … 60, rounded to
six significant digits (61 per sign; the brief asks for at least 10 per decade). On the expanding side (A > 0) in
addition A = 0.01 × m, m = 1 … 30 (0.01 to 0.30), duplicates dropped (0.01 and 0.1 are on both). Per family: 61 negative
+ 89 positive = 150 members, 450 in all, sorted by A. The grid is printed by `python3 second_window.py grid`. A window
narrower than the grid step (relative 12 % per step of the log grid, 0.01 on the linear part) can be missed; the
lifetime T(A) is reported as a diagnostic (a point close to an edge has a long T) and is not a test.

## 5. The late-collapse check

`threshold.point` stops at the first event, so a later collapse after an expansion event (or growth after a collapse) is
invisible. The late check reruns a member with `dn.evolve(store=True, stop=False)` to the edge of the rectangle and
scans the stored grid in chunks of 200 columns (`dn.cell_fields`, `dn.cell_class`, unchanged; 188 MB at h = 0.01 and 750
MB at h = 0.005 for the grid itself). It reports, per member:

- the first trapped cell (row, column) and the first diagonal anti-trapped cell with r ≥ 2, which must equal
  `threshold.point`'s event (check C7);
- `late_trap`: the number of alive trapped cells in rows after the expansion event (reported for expansion-first
  members);
- `late_anti`: the number of alive anti-trapped cells with r ≥ 2 in rows after the collapse event (collapse-first
  members);
- the number of non-finite entries in the stored data.

Which members get it: every fifth member of each family at h = 0.01 (sorted-A positions 0, 5, 10, …), both neighbors of
every first-event fate change in the sorted list, and every window candidate (section 6), at h = 0.01 and again at h =
0.005. In a development run (declared development, not a run of record) S(0.05) had no trapped cell anywhere and
S(−0.05) had 7366 trapped cells and no anti-trapped cell with r ≥ 2 (h = 0.01, 6.1 s and 3.2 s).

## 6. Classes and what counts as a window

Per member and h, from the first event and the late check:

| class | rule |
|---|---|
| E | first event is an expansion, `late_trap` = 0 (or not checked) |
| C | first event is a collapse, `late_anti` = 0 (or not checked) |
| E→C | first event is an expansion and `late_trap` > 0 |
| C→E | first event is a collapse and `late_anti` > 0 |
| none | no event through X |
| nonfinite | non-finite initial data, event time or stored value |
| failed | an exception in the run |

**Runs that end in none, nonfinite or failed are listed as such and are never classified** (as E or C).

The first threshold of a family is the first member of class E, scanning upward in A, that follows a member of class C.
The **expanding side** is every member above it. A **window member** is a member on the expanding side with class C at h
= 0.01 and class C at h = 0.005 (both with the late check done). A **window** is a maximal run of consecutive window
members; its edges are bracketed by the neighbor grid values (and it is **half-open** when it reaches A = 1). A
candidate with class C at h = 0.01 and E at h = 0.005 (or the reverse) is listed as a resolution disagreement, not a
window. E→C members on the expanding side are listed separately as late-collapse members (they are not window members by
this definition); they are reported with their location, and any would be a follow-up. No window means no window member
in 450 members on this grid.

## 7. Controls, run before the scan (criteria fixed here)

Every check prints `[pass]` or `[FAIL]`; `second_window.py controls` exits 1 if any check fails; `--mutate=<name>`
applies the named break, and `second_window.py selftest` runs every mutation and requires the listed checks to fire (the
exit is 1 if one does not). A control that fires on the unmutated code stops the work until the cause is known; no
threshold is changed to make it pass.

| id | check | pass criterion | mutations that must fire it |
|---|---|---|---|
| C1 | fates of #213's members, S, D = 4, h = 0.01, X = 28 | A = 0.01, 0.05, 0.2 expand; A = −0.05 collapses; T(−0.05) = 3.147 ± 5e-4 (#213, `expansion_output.txt` line 549) | `fate_flip` |
| C2 | E₀ by (3.3) at those four amplitudes | (a) h = 0.01 and 0.005 agree to 1e-4 relative; (b) all four < 0; (c) E₀(−0.05) = −0.01212 ± 2e-5 (#213, same line); (d) E₀(0.01, 0.05, 0.2) within 25 % of #213's −0.000494, −0.012236, −0.198737 (`expansion_output.txt` lines 126, 212, 298) | `e0_static` (no static subtraction) |
| C3 | p*ₕ of S at h = 0.01 by bisection of (−0.01, 0.01) to 1e-14 | lo and hi within 1e-13 of the stored 1.1884163359354716e-05 and 1.1884163368449663e-05 (negative-mass-raw `I40-dh610/runs/D4_S_h0.01/summary.json`); rounded to 5 digits 1.1884e-05 (`threshold.md`) | `parity` (S built with the wrong mirror parity), `fate_flip` |
| C4 | the stored points of that job | S(±0.01): fates −1, +1 and T within 1e-9 of the stored 3.528462838120872 and 7.884240610230004 (`points.jsonl`) | `fate_flip` |
| C5 | `family_sw` equals `threshold.family` at x_c = 3, and x_c matters | ray data identical to the bit; the x_c = 1.5 data differ from x_c = 3 by more than 1e-3 | `xc_ignored` |
| C7 | the chunked scan reproduces `threshold.point` | first event (row, column) equal and fate equal for the four C1 members at h = 0.01; `late_trap` = 0 for A = 0.01, 0.05, 0.2 and `late_anti` = 0 for A = −0.05 | `late_blind` |
| P1 | planted late events | in the stored grid of S(0.05) one trapped cell is planted after the expansion row (added to r at the four corners of one cell: S 0, E −g, W −g, N −2g, g = h, which gives r₊ = r₋ = −1): the scan reports `late_trap` ≥ 1 at that row. In S(−0.05) one anti-trapped cell with r ≥ 2 is planted after the collapse row (the opposite signs, r₊ = r₋ = +1, at a cell with r ≥ 2): `late_anti` ≥ 1 at that row | `late_blind` |
| P2 | the classifier on synthetic fate maps | map without a window: no window; a window with both h confirmed: found with its bracket; the same with h = 0.005 disagreeing: resolution disagreement, no window; late check fires: C→E, no window; half-open window to A = 1: found, flagged half-open | `window_blind`, `confirm_ignore`, `late_ignore` |
| P3 | unclassified runs | synthetic none, nonfinite, failed records are listed with those classes and no class E or C; they never form a window | `none_as_collapse` |
| P4 | the grid | ≥ 10 points per decade per sign over [1e-3, 1], 0.01 steps present on the expanding side, sorted, no duplicates | `grid_sparse` (5 per decade) |
| P5 | selection of late-check members | positions 0, 5, 10, … present, and both neighbors of each fate change on a synthetic list | `select_skip` |

C2(d): a development run (not a run of record) gave (3.3) values −0.000416, −0.011587, −0.192276 (smaller in magnitude
than #213's by 16 %, 5.3 %, 3.3 %) and −0.012122 for A = −0.05, identical at h = 0.02, 0.01, 0.005.
#213's E₀ is the mass at the edge x⁺ = X (200 in that run) minus the static 1/(2r). (3.3) is the same Misner–Sharp
expression on the ray at x⁺ = 20 minus the same static function evaluated there. The two are different quantities. They
are not required to agree beyond the 25 % band, which is set to catch a gross error (a sign or a factor), not to
certify #213. The difference is reported.

## 8. After the controls

1. Pilot of the hardest case with a stop condition: S, A = 1e-3 (longest lifetime), h = 0.005, `stop=False`, with a
   wall-time stop of 20 min. Memory is reported, nothing stops on it.
2. The scan: the three families at h = 0.01, then h = 0.005, each launched detached with `nice -n 10`,
   `OMP_NUM_THREADS=1`, one process at a time, one `points.jsonl` line per member written as it finishes.
3. The late check on the selected members (section 5), then `analyze`, which prints the fate map with E₀ and T, the
   classes, windows, disagreements and unclassified runs, and exits 1 if a check fails.

Cost from the development runs (h = 0.01, stop=True): 0.2 s to 2.2 s per member; full grid with `stop=False`: 3 s to 6 s
plus 1.2 s of scan. About 450 members at each h, roughly 10 min at h = 0.01 and 40 min at h = 0.005, and about 100 late
checks.

## 9. If a window is found

- Bisect both edges at h = 0.01 and h = 0.005 (0.0025 if one bisection takes under an hour) to hi − lo ≤ 1e-10 (class at
  the two ends confirmed, late check on the final pair), and give the order in h.
- Near each edge measure T against ln(1/|A − A*|) over at least 6 decades with `threshold.series` and `fit_set`, and
  compare the slope with 1/W = 0.846045 (the symmetric member's).
- Fit the state the near-edge members stall at with `throat_locus.py`'s member fit (`sweep`, `slice_masses`, `fit_asym`;
  r_th, γ₁ and their spread over h and |A − A*|), as #225 did.
- Verdict: a named static member (its r_th and γ₁, compared with the first threshold's 1.0028 and 0.048), or not static,
  with the evidence.

## 10. If no window is found

Report the families, the range of |A| and the step on each side, the h used, the number of members per class, the
unclassified runs, and what a test of [GGS09b]'s data would need (time-symmetric Cauchy data with a perturbed c̄, a
slicing that crosses the throat, their λ = 0 and 1 gauges, steps of 0.01 in ε_c from +0.1 to −0.1 and a scan below −0.09
to find the end of the region). The note then adds the dated update under the [GGS09b] bullet of
`notes/critical_ghost.md` §1.2 and a pointer at §4 item 2, and nothing else there.

## 11. Limits stated before the runs

- The three families differ from [GGS09b]'s data; no window here is their window and no absence here refutes it.
- The grid has finite steps (section 4); the late check covers one member in five at h = 0.01.
- X = 28 bounds the time of the late check; a collapse after the end of the rectangle (diagonal t = 39.6) is not seen.
- All numbers will be *numerical evidence*. A window's edge, if found, is a bracket until the bisection is run.

## 12. Results (2026-12-17, rpi5-ubuntu; *numerical evidence*)

**No second collapse window in any of the three families, at either h.** Every member with A < 0 collapses and every member
with A > 0 expands. The only change of first-event fate lies between A = −1e−3 and A = +1e−3 (the static member A = 0 and
the threshold p*ₕ = 1.19e−5 at h = 0.01, 2.97e−6 at h = 0.005 for S). Code: `second_window.py` (commit b0f39d2, design
5ad02d4). Raw data and logs: negative-mass-raw `I42-rpi5/`. The numbers below are in `second_window_output.txt` and
`second_window_map.csv`; the figure is `second_window.svg`.

Reproduce the output file and the figure from this directory (`notes/wormhole_evolution`). Here `python3` is the
project's Python with numpy, scipy and numba (`~/Source/negative-mass-venv314/bin/python`) and RAW is the raw clone:

```
RAW=~/Source/negative-mass-raw/I42-rpi5
python3 second_window.py analyze --raw=$RAW --csv=second_window_map.csv > $RAW/analyze.log
for m in drop_point drop_late shift_event flip_first; do echo "--- $m"
  python3 second_window.py analyze --raw=$RAW --mutate=$m 2>&1 | grep -E '^(\[FAIL\]|analyze:|mutation)'
done > $RAW/analyze_mutations.log
{ echo "# controls (second_window.py controls)"; cat $RAW/controls/controls.log
  echo "# mutations of the controls (second_window.py selftest)"; grep -E '^(===|selftest:)' $RAW/controls/selftest.log
  echo "# analysis (second_window.py analyze)"; cat $RAW/analyze.log
  echo "# mutations of the analysis (second_window.py analyze --mutate=NAME)"; cat $RAW/analyze_mutations.log
} > second_window_output.txt
python3 second_window_graph.py
```

`controls/controls.log` and `controls/selftest.log` are the logs of the runs of record in the raw folder (`controls`
and `selftest`; the `controls` command is quoted in section 7); the commands above regenerate everything else from the
stored scan and late records. The block was run as written and reproduces `analyze_mutations.log` byte for byte.

### 12.1 Controls and mutations

| set | checks | result |
|---|---|---|
| controls C1–C5, C7, P1–P5 (unmutated) | 11 | all pass |
| `selftest`: 12 mutations on the controls | 12 | each fires the checks it targets |
| `analyze`: A1–A4 per family (12) and A5 once, on S (1) | 13 | all pass |
| `analyze --mutate=` drop_point, drop_late, shift_event, flip_first | 4 | each fires A1, A2, A3, A5 |

### 12.2 Fate map (h = 0.005; the h = 0.01 rows differ by one cell in t at most, section 12.5)

E = expansion first event, C = collapse first event; t is the time of the event cell (`threshold.point`'s T). E₀ is
[SH02] (3.3) at x⁺ = 20 (section 3) and is h-independent; S and O have equal E₀ at equal A. All 150 members of each
family are in `second_window_map.csv`.

| A | E₀ (S, O) | S | O | E₀ (S1.5) | S1.5 |
|---|---|---|---|---|---|
| −1 | −6.098 | C, 2.627 | C, 2.733 | −2 | C, 0.598 |
| −0.1 | −0.04791 | C, 3.002 | C, 3.150 | −0.01799 | C, 1.001 |
| −0.01 | −0.000532 | C, 3.532 | C, 3.769 | −0.0003186 | C, 1.609 |
| −0.001 | −1.057e−05 | C, 4.982 | C, 5.646 | −1.69e−05 | C, 3.483 |
| +0.001 | 1.095e−06 | E, 9.868 | E, 10.462 | 1.356e−05 | E, 8.312 |
| +0.01 | −0.0004157 | E, 7.881 | E, 8.482 | −1.447e−05 | E, 6.332 |
| +0.05 | −0.01159 | E, 6.360 | E, 7.018 | −0.003435 | E, 4.819 |
| +0.1 | −0.04714 | E, 5.618 | E, 6.297 | −0.01543 | E, 4.062 |
| +0.3 | −0.4419 | E, 4.536 | E, 5.045 | −0.1564 | E, 2.761 |
| +1 | −6.546 | E, 3.822 | E, 4.027 | −2.533 | E, 1.863 |

E₀ does not set the fate; at the first threshold the sign of A separates the fates, not the sign of E₀. E₀ is negative at
all 61 collapsing members of each family, and it is positive at only 2 of the 89 expanding members of S and O (A = 0.001,
0.00112) and 20 of S1.5 (A up to 0.0089). E₀ is negative at every member with |A| ≥ 0.01. On the
expanding side t falls with A at all 88 steps of each family (no bump near an edge); the diagnostic of section 6 (t above
its neighbors' median by more than 0.5) found no member.

### 12.3 Counts per family and h

| family, h | members | C (A < 0) | E (A > 0) | window | h disagreement | late-collapse | unclassified |
|---|---|---|---|---|---|---|---|
| S, 0.01 and 0.005 | 150 | 61 | 89 | none | none | none | none |
| O, 0.01 and 0.005 | 150 | 61 | 89 | none | none | none | none |
| S1.5, 0.01 and 0.005 | 150 | 61 | 89 | none | none | none | none |

Range scanned: |A| from 1e−3 to 1, 20 per decade on both signs, plus 0.01 steps from 0.01 to 0.30 on A > 0 (section 4).

### 12.4 Late check

Each family and h: 31 members (13 collapse-first, 18 expansion-first), chosen as in section 5 and checked at both h by the
analysis (A2). No expansion-first member has a trapped cell after its expansion row, no collapse-first member has an
anti-trapped cell with r ≥ 2 after its collapse row, and no stored value is non-finite.

| h | trapped cells of a collapse-first member (min, max over the 13) | late trapped cells after an expansion (max) |
|---|---|---|
| 0.01 | 3192 (O) … 8620 (S1.5) | 0 |
| 0.005 | 12838 (O) … 34700 (S1.5) | 0 |

Time and memory: the summed per-member compute time is 44–67 s per family at h = 0.01 and 146–229 s at h = 0.005 for the
scans, and 152–157 s and 641–657 s for the late checks (wall clock in section 12.8). Peak resident memory of the h = 0.005 late check
was 3.9 GB, read from `ps` in the pilot and not recorded in a file (reported only; nothing stops on memory). One process, `nice -n 10`, load about 1.

### 12.5 Discrepancies and observations

1. **E₀ against #213.** [SH02] (3.3) at x⁺ = 20 gives −0.012122 at A = −0.05 (#213: −0.01212, the C2(c) bar ± 2e−5) and
   −0.000416, −0.011587, −0.192276 at A = 0.01, 0.05, 0.2, against #213's −0.000494, −0.012236, −0.198737: smaller in
   magnitude by 16 %, 5.3 % and 3.3 %. The two are not the same quantity (edge mass at x⁺ = 200 minus 1/(2r) against (3.3) at
   x⁺ = 20), and C2(d) allowed 25 %. #213's "S(±0.05) have the same E₀" holds only approximately under (3.3): −0.011587
   against −0.012122 (4.4 %).
2. **p*ₕ across machines.** The bisection of S at h = 0.01 (control C3) gives lo = 1.1884163296e−05, hi = 1.1884163305e−05,
   against #40's stored (dh610) 1.1884163359e−05 and 1.1884163368e−05: 6.4e−14 apart at both ends, inside the declared
   1e−13 bar. Probably a cross-machine difference (rpi5 against dh610); not investigated.
3. **Family O's collapse time between the two h.** In S and S1.5 t differs between h = 0.01 and 0.005 by at most one cell
   (0.0106) at every member. In O it differs by more at 20 of 150 members: 19 on the collapse side from A = −0.0251 to
   −0.00112 (up to 0.085 for A in [−0.0071, −0.0056]) and 0.0247 at A = +0.001. The two largest are 0.19 at A = −0.00251 and
   0.18 at A = −0.00282, where the first trapped cell is at (j, i) = (348, 348) and (342, 343) at h = 0.01 and (669, 670) and
   (659, 660) at h = 0.005. Fate and class agree at both h at every member and t is monotone in A at both. Cause not
   investigated; the quantity is the time of the first trapped cell, not the class.
4. **Design table against code.** `fate_flip` also fires C7 (the scan is compared with the flipped fate), so its row in
   section 7 should read C1, C3, C4, C7. The checks A1–A5 and the mutations `drop_point`, `drop_late`, `shift_event`,
   `flip_first` are in the code and not in section 7.
5. **Non-finite detection.** The solver excises non-finite cells as dead cells, so the non-finite count (A4) is of stored
   entries and a dead cell counts as neither trapped nor anti-trapped.

### 12.6 Limits that stay

- The three families are not [GGS09b]'s data (time-symmetric Cauchy data with a perturbed areal radius, section 1). The
  absence of a window here neither confirms nor refutes theirs.
- Not scanned: |A| < 1e−3 (the range between p*ₕ and 1e−3 included) and |A| > 1. A window narrower than the grid step
  (12 % on the log grid, 0.01 on the linear part) would be missed.
- The late check covers 31 of 150 members per family and h. A collapse after the end of the rectangle (diagonal t = 39.6) is
  not seen; the longest first event is t = 10.5.
- The identification question of the task (stable manifold of another static member, or not static) does not arise: no
  window, so no edge, no stall state to fit. Bisections and `throat_locus.py` fits were not run.

### 12.7 What a test of [GGS09b]'s own data needs

- Their data: time-symmetric Cauchy data with c̄_pert = c̄_static + ε_c e^{−(x−x_c)²/σ_c²}, σ_c = 0.5, x_c = 0 (TeX lines
  445–458, 1138–1145), solved for the constraint, in the same gauge (their λ = 0 and 1) or converted to characteristic data
  on a slice that crosses the throat.
- Steps of 0.01 in ε_c from +0.1 to −0.1, to reproduce the three regions of their figure (collapse above 0, expansion in
  [−0.04, 0), collapse in [−0.09, −0.05]), then a scan below −0.09 to find where the collapse region ends.
- A bisection of the edge near −0.05 and the lifetime against ln(1/|ε_c − ε*|), which they did not do (line 1146 on).

### 12.8 The runs of record

The scans and the late checks ran as twelve jobs of one queue, one process at a time (`nice -n 10`, `OMP_NUM_THREADS=1`), from this
directory, with the launcher `launch_I42.sh` in the raw folder. One job is, for each family F in S, O, S15 and each h in
0.01, 0.005:

```
python3 second_window.py scan --fam=F --h=h --raw=$RAW
python3 second_window.py late --fam=F --h=h --raw=$RAW
```

Wall clock on rpi5-ubuntu, 2026-12-17 19:36 to 20:31 (`logs/queue.log`), per family: scans 59 to 81 s at h = 0.01 and 169 to
253 s at h = 0.005; late checks 153 to 158 s at h = 0.01 and 641 to 659 s at h = 0.005.

## 13. Review (coordinator, 2026-12-17)

Merged as 42bff28 from `wip/i42-second-window` 6644839: four commits under the project's usual author, the files this
task names. The design commit 5ad02d4 precedes the code (b0f39d2) and every run of record (from 19:36).

Rerun on the Mac (`.venv`, one thread, `nice -n 10`), from this directory, against RAW `I42-rpi5` at 85d38cc10:

| command | exit | against the stored output |
|---|---|---|
| `second_window.py controls` (34 s) | 0, 11 of 11 pass | equal but for C3's bracket: lo = 1.188416331388e-05 here, 1.188416329569e-05 on the Pi, #40's stored 1.188416335935e-05 (all within the declared 1e-13) |
| `second_window.py analyze --raw=<RAW>/I42-rpi5` | 0, 13 of 13 pass | equal; the 450-row map equals `second_window_map.csv` byte for byte |
| `second_window.py analyze --raw=<RAW>/I42-rpi5 --mutate=flip_first` | 0 | A5 fails and the run reports the mutation as fired, as in `analyze_mutations.log` |

- C3's bracket moves by 2e-14 between machines, which is §12.5 item 2's cross-machine difference.
- A mutated `analyze` exits 0 when its named checks fire, although a check failed. The unmutated run exits 1 on any
  failure, so the gate holds; the convention differs from scripts whose mutated run exits 1.
- Two commit titles do not follow the conventional form (b0f39d2 and e59a7af use a `second_window:` prefix), and
  e59a7af's is 81 characters.
- §12.5 item 1 (E₀ against #213) is now pointed to from `expansion.md`'s E₀ paragraph.
