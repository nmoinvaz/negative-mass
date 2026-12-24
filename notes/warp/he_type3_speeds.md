# The number of Type III points of the tanh wall along the speed: design

November 2026, issue [#137](https://github.com/nmoinvaz/negative-mass/issues/137). Script
[`he_type3_speeds.py`](he_type3_speeds.py). It builds on [he_type3_count.md](he_type3_count.md) (#133), which certified
three Type III points at each wall at one speed, and on the curve of [he_type3.md](he_type3.md) section 5, whose turning
points this note brackets. Nothing here claims novelty. This file is the design, fixed before the run of record; the
results are added below it after the run.

Status words are those of AGENTS.md. **Certified** means a computer-assisted proof whose trusted code is named in
section 7. **Numerical evidence** means a computation with no enclosure.

## 0. Question

At a speed v, the Type III points of a wall are the admissible pairs (r, w) of he_type3_count.md section 0: r > 0, 0 < w
< 1, E1 = E2 = 0, T ≠ 0. At v = 1/2 (Le, σR_b = 8) and v = 1 (Rodal, σR_b = 20) there are three. Section 5 of
he_type3.md maps the curve of such points in the (r, v) plane and finds two branches. A runs from large v inside the
wall, through v = 0 at r_T, to an end on the equator, and B starts at v = ∞ and falls with r. The count at fixed v is
the number of crossings of the curve, so it changes only at a turning point of the curve in v or at an end of a branch.
The only finite one is the equator end of A:

| wall | σR_b | end of A: r | end of A: v |
|---|---|---|---|
| Le, σ = 8, R_b = 1 | 8 | 1.130295 | 7.35585 |
| Rodal, σ = 4, R_b = 5 | 20 | 5.377617 | 19.9373 |

The other ends are at v = 0 (A at r_T) and v = ∞ (B), outside every grid. The task is to certify the count at at least
40 speeds per wall, spanning v = 0.002 to 1000 (Le) and 0.005 to 1000 (Rodal), to bracket each change of count between
two certified speeds, and to compare the brackets with the table above.

## 1. What is reused

`he_type3_speeds.py` imports `he_type3_count` as `H` and does not change it, so its stored behavior at the two paper
speeds is unchanged. It uses `H.Wall`, `H.jets_real`, `H.g_fun`, `H.yn_fun` (the interval functions g = P/t⁹ and Yn of
section 3 there), `H.cover`, `H.tiles`, `H.newton_shrink`, `H.real_prob`, `H.classify_cell` (Krawczyk boxes of the
common roots, with 0 < w < 1 and T ≠ 0 decided on the boxes), `H.T_phys`, the lemma functions `H.small_P_lemma`,
`H.tail_P_lemma`, `H.tail_Y_lemma`, `H.tanh_values`, the tanh-form sign checks `H.sign_agreement`, `H.root_cells`,
`H.cells_are_sign_changes`, the planted problem builder `H.planted_prob` and its mutations (`H.set_mut`). The speed
enters only through `wl.v0`, a `Fraction`, which becomes an interval of width 0 in `Wall.v`. Every grid speed is a
decimal string, so it is an exact rational.

New code: the choice of z_s and z_t at each speed, the covers of [z_s, z_t] in pieces, the assembly of a count from the
leaves, a tanh-form check at adaptive precision, two planted families, the grids, the bisection of a bracket and the
summary.

## 2. The proof at a general speed

At speed v the points of the wall are the roots in z = 2σr ∈ (0, ∞) of P and of the spurious factor y, as in
he_type3_count.md section 1. The range is split into three.

1. **(0, z_s]**: `small_P_lemma`, which is Lemma 3 and covers both P ≠ 0 and y ≠ 0. z_s is the first of 1/4, 1/8, 1/16,
   1/32 at which the lemma holds. It holds at 1/4 at every speed tried (0.001 to 1000 at both walls).
2. **[z_t, ∞)**: `tail_P_lemma` and `tail_Y_lemma`, which are Lemma 4 at the wall's v, give P > 0 and y > 0. The lemma
   needs z_t large enough that s_t = 2v(1 + C) z_t² e^(−z_t) is small. At a general speed z_t is the first of 40 · 2^m,
   m = 0, 1, 2, … 60, at which both lemmas hold (L ≥ 0 with an interval enclosure). The value of m grows with v, since
   s_t is proportional to v(1 + C):

   | v | 1/1000 | 1/100 | 1 | 10 | 100 | 1000 | |---|---|---|---|---|---|---| | z_t at Le and at Rodal | 10240 | 640 |
   80 | 81920 | 1.3 × 10⁹ | 1.1 × 10¹³ |

   (A probe of the lemmas at each speed, in the raw folder as `pilot/lemmas_probe.txt`; `--checks=lemmas` prints z_s and z_t
   at eight speeds.) A speed whose lemmas fail at m = 60 is *unresolved* with the message of the lemma.
3. **[z_s, z_t]**: the cover of g and Yn of section 3, run on the pieces [z_s, 40], [40, 80], [80, 160], …, [z_t/2,
   z_t], each with `H.cover` to depth 64, the leaves concatenated. The pieces keep each leaf's relative width above 2⁻⁶⁴
   as z grows. A leaf is excluded, holds exactly one root, or is unresolved, as there. `newton_shrink` then narrows each
   root leaf and `classify_cell` finds the common roots of E1 and E2 on each cell, with the radius and w enclosed in a
   Krawczyk box.

**The precision of the classification.** E1 and E2 are written in A′ and B′, which are of order e⁻ᶻ, and in φ, which is of
order 1. At a root cell that ends at z the common root w is pinned by terms of order 1 and the root z by terms of order e⁻ᶻ, so
the box needs about z / ln 10 digits more than the base precision. At the base 50 digits `classify_cell` fails for a cell
beyond z ≈ 40 (the first test, at Le v = 1/100 and z = 511.7: 87 unresolved boxes of width 10⁻³⁵ after 224 s; at 235 digits
one box in 2 s). So a root cell that ends at z is classified at max(base, ⌊0.4343 z⌋ + 1 + ⌊base / 2⌋ + 5) digits, with the
problem rebuilt at that precision, and the cover and the tail lemmas stay at the base precision. The rule changes nothing
for a cell that ends at z ≤ 40 (the two paper speeds have cells to z = 43.5 and the paper check gives the same radii).
The root that needs it is branch B at small v. It is a root of P near z = 5.2 / v with w = 1 − O(v²) and T of order e⁻ᶻ:
Le v = 1/100 has it at z = 511.7 (r = 31.98, w = 0.99988) and v = 1/500 at z = 2590.10 (r = 161.88, w = 0.9999953, T =
3.1 × 10⁻¹¹¹⁶). `--mutate=cls-fixed` removes the rule. For z > 2000 the tanh-form check does not reach the cell (`ZCHECK`),
so the far check of section 5 puts a sign change of the tanh-form P across it by hand.

A speed is **certified** with a count N when all of these hold. The leaves of g and of Yn tile [z_s, z_t] with no gap
and none is unresolved. Every root leaf shrinks to a cell with exactly one root, and the cells of g and of Yn are
disjoint. Every common root on a cell has a Krawczyk box that is wholly inside 0 < w < 1 and has T ≠ 0 (an admissible
point), or wholly outside the interval (not admissible), and the boxes are disjoint. Then N is the number of admissible
boxes, and the points are the admissible (r, w) pairs, each enclosed. Otherwise the speed is **unresolved**, and the
record names where the proof stopped: the leaf (its z range and the radius), the cell, or the box.

Two mechanisms leave a speed unresolved, and both are expected where the count changes.

- **A merge of two roots of P.** At the speed where two roots of P in z merge, the point is a double root, g keeps a
  sign through it, and the cover leaves a cluster of unresolved leaves at depth 64 around it. Speeds near a
  merge need not be unresolved; only an exact merge or one within the precision of the interval arithmetic is. The retry
  at 90 digits (`--dps=50,90`) removes the cases of insufficient precision.
- **A common root crossing 0 or 1 in w.** At the equator end of A the common root has w → 0, so a Krawczyk box straddles
  0 and `classify_cell` reports it unresolved. The same happens at w = 1. This is the mechanism that leaves the speed of
  the end itself unresolved. At speeds near the end w is small, but a box can exclude 0. At Le the common root at the P
  root nearest the equator is w = 5.0 × 10⁻¹⁵ at v = 7.355, 1.0 × 10⁻¹⁸ at 7.3558 and −2.8 × 10⁻¹⁷ at 7.356, which is w
  = 8.2 × 10⁻⁶ (v_end − v)³ to three digits at each (raw folder, `pilot/`). The root leaves (0, 1) through 0 and the
  count drops from 3 to 2 there. The boxes need widths well below 10⁻¹⁷ near the end, so the 90-digit retry matters.

**Brackets.** A change of count between two certified speeds v₁ < v₂ with N(v₁) ≠ N(v₂) guarantees at least one change
of count in (v₁, v₂]. It does not give the speed of the change. Equal counts at two certified speeds do not exclude two
changes between them, and the grid statement "no change" is **numerical evidence** between grid speeds; it is certified
only at the speeds themselves. Where the curve could change count more than once between two grid speeds, a change is
hidden. The bisection (`--bisect`) halves a bracket until its relative width is below 2 × 10⁻⁵ or the midpoint speeds
are unresolved.

The tanh-form check is as in section 3 of he_type3_count.md: P (100 + z/2 digits, from `jets_mp` through the identity of
section 0 there) has the sign of g at every leaf end and midpoint with z ≤ 2000, and changes sign across every root
cell. It is **numerical evidence**, not part of the proof, and a disagreement stops the run: a control that fails on
real data is not to be explained away. For z > 2000 the tanh form needs more than 1000 digits, so the check stops at
2000 (`ZCHECK`), and the proof there rests on the interval code alone.

## 3. The speed grids

Each wall has at least 40 speeds, listed in `GRIDS` of the script and in the table of the results. They are decimal
strings, spaced about evenly in log v, with extra speeds near the turning point of section 0.

| wall | speeds | range | near the end of A |
|---|---|---|---|
| Le | 55 | 0.002 to 1000 | 7, 7.2, 7.3, 7.34, 7.35, 7.355, 7.3558, 7.356, 7.358, 7.36, 7.37, 7.4, 7.5, 7.7 |
| Rodal | 50 | 0.005 to 1000 | 19, 19.5, 19.8, 19.9, 19.93, 19.935, 19.937, 19.9374, 19.938, 19.94, 19.95, 20, 20.5, 21, 22 |

The ends of A are 7.35585 and 19.93733, so the speeds up to 7.3558 and 19.937 lie below and give three points, those
from 7.356 and 19.9374 above and give two. The grids keep clear of 1.043 (Le) and 5.01 (Rodal), where a loop of
non-admissible P roots was seen in a scratch scan (**numerical evidence**), and a grid speed that falls on a merge of P
roots is reported unresolved with its leaf, not removed.

## 4. The planted families

A planted problem has a known answer and runs through the same `core` function as the wall: the pieces, `H.cover`,
`newton_shrink`, `classify_cell` and the assembly. It uses the path (φ, A′, B′) = (z, z², z³), α = 5/6 − z/3 + λ, and as
in he_type3_count.md section 6

    κ₁ = 2((z − 1/3)² − μ)(z − 3/2),   κ₂ = (z − 5/7)(z − 11/5)(z − 13/3),   κ₃ = z³ + z + 1,
    E1 = (w − α)(w − α − 1),   E2 = Π_j (w − α + κ_j),   T = (z − 5/7)(z + 7),

P_pl is Π κ_j(1 + κ_j) with the factor z − 11/5 removed, carried by y_pl = (z − 11/5)(z² + 1). The exact count is that
of sympy's real roots and exact evaluation of α and T. The leaves are covered over [0, Z_C] with the smallest Z_C that
satisfies the Cauchy-type bound of section 6 there.

**The merge family M(μ).** λ = 0. For μ < 0 the factor (z − 1/3)² − μ has no real root, for μ > 0 two, a distance 2√μ
apart, which merge at μ = 0. The control is that the cover certifies the exact count at μ = ±10⁻², ±10⁻⁶, ±10⁻¹⁰, ±10⁻¹⁴
(4 admissible points below, 6 above), and refuses to certify at μ = 0, with the unresolved leaves of g around z = 1/3.
The pairs at 10⁻¹⁴ are 2 × 10⁻⁷ apart.

**The crossing family X(λ).** μ = 10⁻². The root z = 3/2 of κ₁ has w = 1/3 + λ and leaves (0, 1) at λ = 2/3, while P
does not depend on λ. The control is that the cover certifies the exact count at λ = 2/3 ± 3 × 10⁻², ±10⁻⁸, ±10⁻¹⁴ (3
below, 2 above) and reports a box straddling w = 1 at λ = 2/3.

The two families give the two refusals of section 2 on a problem whose answer is known, and the counts on either side.

## 5. Controls and pass rules

Frozen before the first run of record (the same list is in the raw README). A control is a mutation of the code path
(`--mutate=NAME`); it **fires** when at least one of its target checks fails, and the silent targets are printed. The
checks run on the walls at 50 digits.

| check | what it tests |
|---|---|
| `planted-merge` | M(μ): exact counts on either side, refusal at μ = 0 with a leaf holding z = 1/3 |
| `planted-cross` | X(λ): exact counts on either side, a straddling box at λ = 2/3 |
| `lemmas` | z_s and z_t exist at Le v = 1/1000, 1/2, 10, 1000 and Rodal v = 1/100, 1, 20, 1000 |
| `paper` | count 3 at Le v = 1/2 and Rodal v = 1; the six radii and cos θ to 5 × 10⁻⁷ against the table of he_type3.md and to 10⁻¹¹ against he_type3_output.txt; the w of the other P roots; the tanh-form check; the identity of (0.1) at three radii |
| `far` | Le v = 1/100 and 1/500: count 3, the far point of branch B at z = 511.7372032340272 and 2590.100796434194 with T > 0, and the tanh-form P changes sign across each z |
| `bracket` | the ends of each recorded final bracket re-certify to their recorded counts (run after the grids) |

| control | targets | the mutation |
|---|---|---|
| `sigma-1e-3` | `paper`, `bracket` | σ + 10⁻³ at both walls |
| `drop-P-term` | `paper` | the first term of P's table (degree 18) is dropped |
| `drop-P-term-low` | `lemmas`, `paper` | the last term (degree 10) is dropped |
| `no-tail-large` | `lemmas`, `paper`, `planted-merge`, `planted-cross` | the proof on [z_t, ∞) is removed |
| `no-tail-small` | `lemmas`, `paper` | the proof on (0, z_s] is removed |
| `zt-fixed` | `lemmas`, `paper` | z_t is fixed at 40 at every speed |
| `cell-gap` | `paper`, `planted-merge`, `planted-cross` | one leaf is removed from the tiling of g |
| `eps-typo` | `paper` | D = 1 + 2Cε + ε² becomes 1 + Cε + ε² |
| `w-range` | `paper`, `planted-merge`, `planted-cross` | 0 < w < 1 becomes |w| < 10⁴ |
| `T-off` | `planted-merge`, `planted-cross` | T ≠ 0 is dropped from admissibility |
| `krawczyk-nocorr` | `paper`, `planted-merge`, `planted-cross` | the Krawczyk operator drops its correction term |
| `skip-y` | `planted-merge`, `planted-cross` | the roots of y are not classified |
| `family-nomerge` | `planted-merge` | the double root at μ = 0 becomes a pair 10⁻⁵ apart |
| `family-nocross` | `planted-cross` | the member at w = 1 moves to w = 1 + 3.3 × 10⁻⁷ |
| `cls-fixed` | `far` | every root cell is classified at the base precision |

The `sigma-1e-3` control is the one on which the brackets rest. At Le the end of A moves by +1.09 × 10⁻³ in v (+1.5 ×
10⁻⁴ relative) and at Rodal by +5.14 × 10⁻³ (+2.6 × 10⁻⁴) when σ goes up by 10⁻³ (`--eqend`, Newton on `he_type3.eq_end`
at 60 digits). So a recorded bracket narrower than that changes its count at one end when σ moves, and the `bracket`
check fails. A bracket wider than the shift would not, so the bisection runs to a relative width of 2 × 10⁻⁵, five times
narrower than the smaller shift.

**Pass rules.** A check passes when every line of its description holds. A speed's result is rejected, and the run
stops, if the tanh-form check disagrees with the interval cover, or if a control that must pass at a paper speed fails.
No tolerance is loosened to make a check pass. A control that is silent on every target is a failure of the check set
and is reported.

## 6. Cost

The pilots are the speeds nearest the end of A, one process at `nice -n 19` on dh170-fedora (8 cores, shared):

| wall | v | z_t | leaves of g, of Yn | seconds |
|---|---|---|---|---|
| Le | 7.355 | 40960 | 3426, 36 | 239 |
| Le | 7.3558 | 40960 | 3423, 36 | 169 |
| Le | 7.356 | 40960 | 3425, 36 | 213 |
| Le | 7.36 | 40960 | 3428, 36 | 166 |
| Rodal | 19.94 | 1310720 | 3830, 46 | 270 |

Each is certified, with counts 3, 3, 2, 2 and 2 and the tanh-form check in agreement, so the count at Le drops from 3 to
2 between 7.3558 and 7.356, which contains the end of A at 7.35585. These are pilots, not the run of record. The grid is
55 + 50 speeds at about 3 to 8 minutes, that is about 6 to 13 hours on one process and half that on two, within the
24-hour limit. Speeds above v = 100, where z_t exceeds 10⁹, take more pieces and are measured, not projected, by the
run. One JSON line is written per speed as it finishes, so the run is resumable.

## 7. Trusted code and assumptions

Trusted: that of he_type3_count.md (mpmath `iv` at 50 and 90 digits, and at the raised precision of section 2 for root
cells beyond z = 40, sympy, `Fraction`, and `he_type3.shadow()`'s table
of E1, E2 and P), and the assembly code of `he_type3_speeds.py`, which is checked only by the controls above. The
tanh-form values at 100 or more digits are not trusted for the proof.

Assumed: the theorem of he_type3.md, constant v, the Alcubierre metric of he_type.md, and that the table of
`he_type3.shadow()` is right at every v (it is a polynomial identity in φ, A′, B′ and does not depend on v).

Not covered: speeds off the grids (except as brackets), v < 0.002 or > 1000, other walls, and the accelerating bubble
(#73).

## 8. Commands

From the repository root, in the environment of [`setup.md`](../../setup.md), with the raw repository cloned beside it
(`git clone git@github.com:nmoinvaz/negative-mass-raw.git ../negative-mass-raw`):

    python3 notes/warp/he_type3_speeds.py --checks=planted-merge,planted-cross,lemmas,paper,far
    python3 notes/warp/he_type3_speeds.py --eqend
    python3 notes/warp/he_type3_speeds.py --speed=Le:7.36
    python3 notes/warp/he_type3_speeds.py --run=Le --out=le.jsonl --dps=50,90
    python3 notes/warp/he_type3_speeds.py --bisect=Le --out=le.jsonl --dps=50,90
    python3 notes/warp/he_type3_speeds.py --summary ../negative-mass-raw/I137-dh170/jsonl/le.jsonl ../negative-mass-raw/I137-dh170/jsonl/rodal.jsonl --text=notes/warp/he_type3_speeds_output.txt --brackets=notes/warp/he_type3_speeds_brackets.json
    python3 notes/warp/he_type3_speeds.py --checks=bracket --brackets=notes/warp/he_type3_speeds_brackets.json
    python3 notes/warp/he_type3_speeds.py --mutate=sigma-1e-3 --brackets=notes/warp/he_type3_speeds_brackets.json
    python3 notes/warp/he_type3_speeds_plot.py --jsonl ../negative-mass-raw/I137-dh170/jsonl/le.jsonl ../negative-mass-raw/I137-dh170/jsonl/rodal.jsonl --brackets notes/warp/he_type3_speeds_brackets.json --out notes/warp/he_type3_speeds.svg

`--mutate=NAME` runs the target checks of one control and exits 0 when it fires. One speed takes 1 to 15 minutes (the
slowest are v ≥ 500, whose z_t is above 10¹²), a planted family 3 to 10 minutes, the table build 14 seconds per process.
The `--summary` command takes 2 seconds and reproduces `he_type3_speeds_output.txt` and
`he_type3_speeds_brackets.json` byte for byte from the raw records. `--run` and `--bisect` append to their output file and
skip the speeds already in it.

## 9. Results

December 2026. The run of record is `he_type3_speeds.py` at commit 8478029 on dh170-fedora (Intel Core i7-7700, 8
threads, shared with other jobs). Per-speed records, logs and the control logs are in the raw folder `I137-dh170/` of
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) at commit a102d47ec, and are not copied here. The
full table is [he_type3_speeds_output.txt](he_type3_speeds_output.txt), the brackets are in
[he_type3_speeds_brackets.json](he_type3_speeds_brackets.json) and the graph is
[he_type3_speeds.svg](he_type3_speeds.svg).

![count along the speed](he_type3_speeds.svg)

**Answer.** All 56 speeds at Le and all 51 at Rodal are **certified**; none is unresolved. The count is 3 below one
speed and 2 above it at each wall, and changes once.

| wall | speeds | count 3 | count 2 | bracket of the change | relative width | end of A, section 5 |
|---|---|---|---|---|---|---|
| Le (σR_b = 8) | 56, 0.002 to 1000 | v ≤ 7.3558 | v ≥ 7.3559 | [7.3558, 7.3559] | 1.36 × 10⁻⁵ | 7.35585, inside |
| Rodal (σR_b = 20) | 51, 0.005 to 1000 | v ≤ 19.9372 | v ≥ 19.9374 | [19.9372, 19.9374] | 1.0 × 10⁻⁵ | 19.9373, inside |

A bracket means that the count differs at its two ends, so the count changes at least once in it. That it changes
exactly once is **numerical evidence**, from section 5: the curve has no other turning point in v, and the grid has no
ratio between neighbors above 2. The brackets are narrower than the shift of the end of A when σ moves by 10⁻³
(1.48 × 10⁻⁴ at Le and 2.58 × 10⁻⁴ at Rodal, relative), which is what the `bracket` check and the `sigma-1e-3` control
rest on. The bisection added one speed per wall to the grid: 7.3559 at Le and 19.9372 at Rodal. Every speed was
certified at 50 digits; the 90-digit retry was never needed.

**Against section 5.** The brackets contain the ends of A. The certified boxes also match the radii of its table, which
come from a different route (Newton on the quartic in v²). The two share the polynomial table of `he_type3.shadow()`.

| point | certified box | section 5 |
|---|---|---|
| Le, third A point at v = 7.3558 | r = 1.130294790, w = 1.0 × 10⁻¹⁸ | A ends at r = 1.130295 |
| Le, B at v = 1000 | r = 1.043321748 | B starts at r = 1.043322 |
| Rodal, third A point at v = 19.9372 | r = 5.377616086, w = 2.0 × 10⁻¹⁹ | A ends at r = 5.377617 |
| Rodal, B at v = 1000 | r = 5.086643422 | B starts at r = 5.086643 |

Below the bracket both walls have the pattern of section 5, A twice and B once. At Le v = 0.002 the two A points are at
r = 1.007697 and 1.007828, on either side of r_T = 1.007762 with T of opposite signs, and B is at r = 161.88 with w =
0.9999953. Above the bracket A has one point and B one. No count differs from section 5's and no speed is unresolved,
so there is no discrepancy to report.

**Small v: B goes to infinity.** Branch B at small v is a root of P at z = 2σr near 5.18 / v (Le v = 0.002: z = 2590.1;
Rodal v = 0.005: z = 1031.3). It has T of order e⁻ᶻ and w = 1 − O(v²), and classifying it needs the raised precision of
section 2. The independent tanh-form check reaches z = 2000, so the root at Le v = 0.002 is covered by the `far` check
instead: it evaluates the tanh-form P, at 100 + z/2 digits, at z = 2590.100796434194 ∓ 10⁻⁸ and finds opposite signs (a scan
of its sign over z ≤ 2800 is in the raw folder, `pilot/far_scan_Le_0.002.txt`).

**Controls.** All ran on the code of record, except where noted.

| check | verdict |
|---|---|
| `planted-merge` | pass: counts 4 and 6 on either side of the double root, exact; refused at μ = 0 with the leaf holding z = 1/3 |
| `planted-cross` | pass: counts 3 and 2 on either side, exact; refused at λ = 2/3 |
| `lemmas` | pass at the eight speeds |
| `paper` | pass: count 3 at Le v = 1/2 and Rodal v = 1, radii within 3.6 × 10⁻¹² of he_type3_output.txt |
| `far` | pass: Le v = 1/100 and 1/500, count 3, far point at z = 511.7372032340272 and 2590.100796434194 |
| `bracket` | pass: both ends of both brackets re-certify to 3 and 2 (1428 s) |

The 15 mutation controls all fire: `zt-fixed`, `no-tail-small`, `drop-P-term-low`, `drop-P-term`, `eps-typo`,
`no-tail-large`, `cell-gap`, `skip-y`, `family-nomerge`, `family-nocross`, `w-range`, `T-off`, `krawczyk-nocorr`,
`cls-fixed` and `sigma-1e-3`. Two are silent on one target: `T-off` on `planted-cross` and `krawczyk-nocorr` on `paper`
(the other targets fire). `sigma-1e-3` fires on both targets at the code of record: with σ + 10⁻³ the upper end of each bracket certifies to 3
instead of 2, and the `paper` radii move by 4.2 × 10⁻⁵ and 7.9 × 10⁻⁵ (1206 s for `bracket`). The first 14 ran at commit 0c5f995, before the precision rule of section 2. The
paper, planted and lemma checks were rerun at the code of record and give the same numbers. `cls-fixed` fires because the far
check leaves both speeds unresolved at the base precision (340 s and 214 s).

**Cost.** Process time was 4.68 h at Le and 4.25 h at Rodal, 4.6 h of wall time on two processes at `nice -n 19`
with a load of 5 to 12 from other jobs. A speed near the paper's takes 35 to 140 s and a speed at v ≥ 100 takes 9 to 58
minutes, because z_t grows as v (1.1 × 10¹³ at v = 1000) and the cover is run on a piece per doubling. The time
depends on the load of the machine and is not monotone in v: Le v = 500 took 3499 s and v = 1000 took 2050 s.

**What is certified.** The count at each of the 107 speeds, in the sense of section 2 and with the trusted code of
section 7. The tanh-form check agreed with the cover at every speed (`agree_g`, `agree_y` and `cells` true in all 107
records). Not certified: the count at speeds off the grid, which is evidence between the grid speeds; and v < 0.002 or
v > 1000.

## Coordinator's review (#137)

- **Scope.** The branch adds this note, `he_type3_speeds.py`, its plot script, output, brackets and graph, and one dated
  paragraph in `he_type3.md`. `he_type3_count.py` and `he_type3.py` are imported unchanged. The design (sections 0–8)
  was committed (cbf43b7, e6c8a45) before the run of record at 8478029.
- **Rerun on the Mac** (`OMP_NUM_THREADS=1`, nice 10, raw `I137-dh170/mac_review`). `--summary` gives the stored table
  and brackets byte for byte. `--checks=bracket` re-certifies both ends of both brackets to 3 and 2 (1328 s).
  `--mutate=sigma-1e-3` fires on `paper` and `bracket`, as declared and as stored: the upper end of each bracket
  certifies to 3, and the paper radii move by 4.22e-5 and 7.87e-5.
- **Reading.** The count is certified at each of the 107 grid speeds. It is 3 up to v = 7.3558 and 2 from 7.3559 at Le,
  and 3 up to 19.9372 and 2 from 19.9374 at Rodal. Each bracket holds the end of branch A from section 5's map.
  That the count changes exactly once, and the count between grid speeds, are *numerical evidence*, as section 2 says.
- **Not yet independent.** #136 checked #133's cover with code that shares no interval machinery, at the two paper
  speeds. The parts this branch adds are checked only by the controls and by the tanh-form agreement, which stops at
  z = 2000. Those parts are: z_t chosen at a general speed, the cover run piece by piece, and the raised precision for
  far root cells. No independent code has re-certified a speed away from the paper's, so the brackets wait on the
  follow-up before they are relied on.
- **Status.** The counts at the grid speeds are *certified*, with the trusted code of section 7. The brackets are
  certified as changes of count. The single change is *numerical evidence*.
