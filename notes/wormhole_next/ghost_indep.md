# Non-spherical ghost modes, l = 1 and 2: an independent solver

Issue [#365](https://github.com/nmoinvaz/negative-mass/issues/365), run on 2026-11-29 and 2026-11-30 on the coordinator's Mac.
Status of every result below: **numerical evidence**, float64, own code, at D = 4 and 5 (controls also at D = 6 and 10). The
note is proposed text; nothing in `wormhole_next.md` or `ghost_l1.md` is changed.

**Answer.** The independent solver reproduces the l = 0 rate at D = 4 (5.7e-13 from §1.3's −0.3651202372, bar 1e-8) and finds the
same l = 2 zero as #350 at D = 4 and D = 5 (differences 1.1e-12 and 1.8e-11, bar 1e-6). Scaling the l term by 1.001 moves the D = 4
zero by 2.8e-3, which is 7.6e5 times the spread over solver choices. Three declared checks of the solver fail (K2 at D = 5 and 6 by 1.5× and 1.04×,
K2b at D = 10 by 24×). No l = 1 zero is located, and #350's zero nearest μ₀ (l = 1, D = 4, −0.3713 + 1.4147 i, Im > ω/2) lies
outside every region searched here, so the conclusion that l ≥ 1 decays faster is not independently checked at that zero (§3).

- **Scripts** (`notes/wormhole_next/`): `ghost_indep.py` (solver), `ghost_indep_check.py` (K1, K2, K2b, K4, K5, K6, K9 and their
  mutations), `ghost_indep_search.py` (real-axis scan, box search, K7, K8), `ghost_indep_sym.py` (K3, sympy),
  `ghost_indep_runs.sh` (queues), `ghost_indep_table.py` (acceptance table; output `ghost_indep_output.txt`),
  `ghost_indep_graph.py` (with `data_graphs.py`; output `ghost_indep_zero_map.svg`, `ghost_indep_graph_output.txt`). Run the
  table and the graph as `cd notes/wormhole_next && python3 ghost_indep_table.py` and `python3 ghost_indep_graph.py` with the
  raw clone beside the checkout (`--raw=DIR` otherwise). The table exits 1 while the three failing rows of §2 stand.
- **Raw.** [`negative-mass-raw/I365-mac`](https://github.com/nmoinvaz/negative-mass-raw/tree/main/I365-mac): the README holds
  the method, every check with its bar and mutation (written before any l >= 1 reading), the development runs, the runs of
  record and amendments A1–A8; `logs/`, `zeros/`, `ref/`, `zero_map.svg`.
- **Environment.** Python 3.14.7, numpy 2.5.4, scipy 1.18.1 (DOP853, float64); the background states are listed in §3.

## 1. What was computed

The test field psi ∝ e^{mu tau} q(theta, x) Y_l on the critical background, in divergence form derived from the covariant wave
equation (K3, sympy, difference exactly 0; the l-doubled form leaves L a² c psi / x²). First-order system in (psi, s = x psi_x) on
the theta grid, odd harmonics |k| <= kf (63 at D = 4, 47 at D = 5), own Frobenius series at the centre (x0 = 1e-6) and at the past
light cone (u0 = 0.1, K = 40), own background integrator, matching at x_m = 0.5. A zero of the matching determinant is a
growth rate. Boxes are counted by the winding of the determinant around the box edge with the computed horizon poles added, and
refined by Muller; the real axis is scanned with the signed smallest singular value. The README §2 and §4a give the method.

## 2. Results

| check | result | bar | verdict |
|---|---|---|---|
| 1. l = 0 at D = 4 against §1.3 (K4) | 5.7e-13 (box count 2, planted zero 0.0, mu_0 in the planted run 7.0e-13) | 1e-8 | pass |
| 2. l = 2 zero, D = 4, against #350 | −0.640689550605 + 0.863581773323 i; difference 1.07e-12 | 1e-6 | pass |
| 2. l = 2 zero, D = 5, against #350 | −1.250319846359 + 0.784632275009 i; difference 1.83e-11 | 1e-6 | pass |
| 3. l term × 1.001 (K8), D = 4 | zero moves 2.78e-3 = 7.6e5 × the K7 spread 3.7e-9 | 10 × | fires |
| K7 spread over solver choices, D = 4 / D = 5 | 3.7e-9 (9 of 10 variations used) / 1.4e-10 (10 of 10) | 1e-7 | pass |
| K6 flat spectrum, l = 1, 2, 3 | 1.1e-12, 1.3e-11, 5.1e-11 | 1e-9 | pass |
| K2 boost solves the system, D = 4 / 5 / 6 / 10 | 8.2e-12 / **1.49e-11** / **1.04e-11** / 8.0e-12 | 1e-11 | D = 5, 6 **fail** |
| K2b boost in span(Y_c), span(Y_h), D = 4 / 5 / 6 / 10 | 7.9e-14 / 9.0e-13 / 5.3e-12 / **2.4e-9** | 1e-10 | D = 10 **fails** at the declared u0 = 0.1, K = 40 |
| K4 l = 0 zero, D = 5 / 6 / 10 | 1.2e-11 / 9.7e-12 / 9.7e-9 | 1e-8 | pass |

Mutations: all 12 valid runs fire (gap, noh, omega, pf, pshift, signT, lscale at their checks). The l-term mutation of K6
(`lscale = 1.01`, rerun without a preload) moves the flat-spectrum error from 1.1e-12 to 7.5e-3 against the bar 1e-9; on the real
problem the l-term mutation is K8. One earlier `lscale` run read an unmutated cache and is not counted (README section 8).

**The failing rows.** K2 at D = 5 and 6 misses its bar by 1.5× and 1.04×; the node-to-node integration of the stored background
disagrees with its own nodes at 4.4e-11 and 3.8e-11 (K1), so the stored state itself sits at that level. K2b at D = 10 passes (9.5e-12) at u0 = 0.2, K = 60, a setting chosen after the failure (A6), so it does not
count as a pass of the declared check. No bar was changed; the cause of the K2 misses is read as the data floor and is not proved.
K4 at D = 5, 6, 10 passes at both horizon starts.

**The searches** (Re range × |Im| < 0.9118, upper half; the lower half is the conjugate):

| search | zeros | cells unresolved |
|---|---|---|
| D = 4, l = 0, (−0.5, −0.2) | −0.3651202372 (real) | 0 |
| D = 4, l = 2, (−0.70, −0.40) | −0.6406895506 ± 0.8635817733 i | 0 |
| D = 4, l = 1, (−1.9, 0.1) | none | 0 |
| D = 5, l = 2, (−2.0, −0.5) | −1.2503198463 ± 0.7846322750 i | 0 |

On the real axis the signed smallest singular value is resolved (≥ 1e-10) down to −1.90 at D = 4 for l = 1 and 2, with no sign change
at a resolved bracket. Against #36's brackets at D = 4: the l = 2 zero lies in its (−0.65, −0.445); its l = 1 bracket
(−2.0, −1.2) holds no zero in (−1.9, −1.2) here at kf = 63, which agrees with #350, whose l = 1 zero at D = 4 is
−2.398 + 0.445 i, outside that bracket.

![zero map and K7](ghost_indep_zero_map.svg)

## 3. What these results do not show

- **Not searched, with #350's zeros that lie there** (its table was read after my two l = 2 zeros existed): at D = 4, l = 1 left of
  Re = −1.9 (#350: −2.398026579562 + 0.445420020347 i) and l = 1 with Im > ω/2 (#350: −0.371265760050 + 1.414697757800 i, the
  zero nearest μ₀, 0.006 left of it); l = 2 outside (−0.70, −0.40), which leaves #36's second pair in (−2.0, −1.2) and #350's
  "none" untested; the zeros #350 puts on the line Im = ω at D = 4, 5, 6, 10; l = 1 at D = 5; D = 6 and 10, including #350's
  D = 10 l = 1 zero −1.065425807770 + 0.788066258198 i; the band 0.9118 < |Im| < 0.9751 at D = 5 (the D = 5 box used the D = 4
  half-height, README A8); the l = 0 kf sweep. "No zero" above holds for the boxes of §2 only.
- **The box at D = 4 was chosen from #36's bracket**, not blind to it. The D = 5 box (−2.0, −0.5) was chosen wide.
- **K7 is a spread over solver choices**, not an enclosure. One variation (u0 = 0.3, K = 80 at D = 4) is not used: its horizon tail
  is 4.0e-7.
- **The failing checks of the solver** (K2 at D = 5, 6; K2b at D = 10 declared) stand with their cause open.
- **What the three solvers share.** The background states (CLD's stored f64 sums of its double-double solves; `lowDn_D4.0000_M64`,
  `down_D5.0000`, `down_D6.0000`, `up_D10.0000`), the background equations as written in CLD's README, the half-period grid
  convention, and the l = 0 reference values of §1.3. A systematic error in the stored states would pass all three solvers; it is
  tested only by K2 (the background solves its own system at the nodes, 1e-11) and by the l = 0 reference. Not shared: the code,
  the derivation of the l term (K3), the first-order (psi, s) system, the series, the integrator (DOP853 in float64 against
  #350's double-double Taylor orders, code not read), the matching and the zero finder.
- **Disclosure.** I read `ghost_l1.md`, the notes §1.1–1.3 and CLD's README before the runs; #350's zero table was read after both
  l = 2 zeros existed (README §1 and A8).

## 4. Proposed text (not applied)

**`wormhole_next.md` §2.6, after the #350 bullet**, add:

> - Independent check ([`ghost_indep.md`](wormhole_next/ghost_indep.md), issue #365): a second float64 solver sharing only CLD's
>   stored background states reproduces #350's l = 2 zeros at D = 4 and D = 5 to 2e-11 (−0.6406895506 ± 0.8635817733 i and
>   −1.2503198463 ± 0.7846322750 i) and the l = 0 rate at D = 4 to 6e-13; the l-term mutation moves the D = 4 zero 7.6e5 times its
>   spread. No l = 1 zero is found in (−1.9, 0.1) × |Im| < 0.9118 at D = 4. Three declared checks of the solver fail
>   (K2 at D = 5, 6 by 1.5× and 1.04×; K2b at D = 10 by 24×); #350's l = 1 zero at −2.398 + 0.445 i lies outside the box searched and was not
>   reproduced (**numerical evidence**).

## 5. Recommended tasks

Each acceptance fails if its comparison is missed. The targets are #350's table values (`ref/350_closing_comments.txt` in the
raw folder), so none of these is blind. Run the commands from `notes/wormhole_next`, with `python` a Python that has numpy and
scipy (the runs used `~/Source/negative-mass/.venv/bin/python`). Each command was started and printed its pole count; none was run
to completion. Output goes to `<raw>/zeros/`, and `k7 --zero RE IM` on a zero found gives its spread over solver choices.

| title | what | why | failable acceptance | depends on |
|---|---|---|---|---|
| l = 1 at D = 4, Im > ω/2 | `python ghost_indep_search.py find --D 4 --ell 1 --rect -0.8 0.1 0.9118 1.9` | #350's zero nearest μ₀ is there, outside every box here | finds −0.371265760050 + 1.414697757800 i to 1e-6 with K7 spread ≤ 1e-7, and no zero with a larger real part in the box | none |
| l = 1 at D = 4, left of −1.9 | `python ghost_indep_search.py find --D 4 --ell 1 --rect -3.0 -1.9 -0.9118 0.9118` | #350 has a zero at −2.398, outside #36's bracket; the scan here is empty to −1.9 | finds −2.398026579562 + 0.445420020347 i to 1e-6, K7 spread ≤ 1e-7 | none |
| l = 2 at D = 4 in (−2.0, −1.2) | `python ghost_indep_search.py find --D 4 --ell 2 --rect -2.0 -1.2 -0.9118 0.9118` | #36 counts a pair there at kf 21, #350 none | count 0 at kf 63 (agrees with #350), or a zero with K7 spread ≤ 1e-7 (then #350 missed it) | none |
| Zeros on the line Im = ω | D = 4 l = 2: `find --D 4 --ell 2 --rect -2.4 -1.8 1.7 1.95`; D = 5 l = 2: `find --D 5 --kf 47 --u0 0.2 --K 60 --ell 2 --rect -2.3 -1.8 1.85 2.05`; D = 5 l = 1: same options, `--ell 1 --rect -2.2 -0.8 1.85 2.05` | K6 already finds flat zeros on that line with this machinery | −2.1159374776091, −2.0281069587249, and −1.0095223058198, −1.9283364989936 (each + iω) to 1e-6 | none |
| l = 1 at D = 10 | `python ghost_indep_search.py find --D 10 --kf 47 --u0 0.2 --K 60 --ell 1 --rect -1.3 -0.8 0.6 1.0` | a third D; #350's layout spread there is 3.9e-13 | −1.065425807770 + 0.788066258198 i to 1e-6, K7 spread ≤ 1e-7 | a decision on the D = 10 start: K2b passes there only at u0 = 0.2, K = 60 (README A6, post hoc) |
| K2 at D = 5, 6 | rebuild the stored sums from the double-double solves, rerun K1 and K2 | K2 is 1.5e-11 and 1.04e-11 against 1e-11, with K1's node integration at 4e-11 | K2 ≤ 1e-11 on the rebuilt states, or the floor shown in the stored data | none |
| l = 0 kf sweep | box counts at kf = 21, 31, 41, 51, 63 with this solver | #36's kf = 41 zeros at D = 4 are read as truncation artifacts | the count at each kf equals #36's, or the zeros are absent here | none |
