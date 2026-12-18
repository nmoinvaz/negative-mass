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
