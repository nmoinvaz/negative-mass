# #549: #6's |D| at c03 (noise floor, variant roots) and along c04 (profile), alpha_0 = 1.30, l = 3

Status of every result below: *numerical evidence*. Issue: #549. Code: `phase2/nonradial/indep_ell3_549*` on
`wip/i549-c03` (base 1a73fcb, #548's merge). Raw output: `negative-mass-raw/I549-rpi5` (README written before any run of
record). Every number below is a line of `indep_ell3_549_output.txt`, which `./indep_ell3_549_record.sh >
indep_ell3_549_output.txt` regenerates from `phase2/nonradial` (it reads the raw folder's logs and data). #6's and
#548's scripts are imported unchanged. Everything here is #6's solver on the snapshot star, so nothing is independent of
#6.

## Result

c03 = 3.05e-8 + 0.3877696 i. The noise of #6's |D| at the needle root is 1.07e-8 at #6's default rtol 1e-10, which is
1.07 times #512's |D| bar of 1e-8. A tighter secant tolerance cannot go under it: at tol 1e-16 two of the eight variant
roots still miss (1.6e-8 and 1.3e-8). At rtol 1e-12 the noise is 1.92e-9 (0.19 bar) and all eight variant roots meet the
bar, with spread 1.89e-13 against Re s / 10 = 3.05e-9. #548's four misses at rtol 1e-10 are what a noise of this size
gives: P(at least 4 of 7) = 0.20.

c04 = 2.42e-9 + 0.5126371 i. Along Re s and Im s through it, #6's |D| has a minimum 2.85e-5 times its surroundings (bar
0.01), in the finest stage (h 1e-12), at the fitted zero, which is 6.04e-10 above c04 in Im s. A secant from there
converges to a root of #6's D with |D| 1.96e-9. All eight variant roots of it meet the bar, with Re s > 0 (+2.42e-9) and
spread 1.05e-13. #548's routes found nothing there. The first step of its ladder secant (5.1e-7) and the scan step of
its needle polish (4e-7) are 40 to 50 times the needle's width in the design runs (about 1e-8); that cause is not tested
here (below).

## Acceptance

| id | claim | bar | result |
|---|---|---|---|
| V | c03's 8 variant roots all meet #512's \|D\| bar, spread < Re s / 10 | 1e-8; 3.05e-9 | **met at VB** (rtol 1e-12): 8/8, max 7.44e-9, spread 1.89e-13 |
| VA | the same at rtol 1e-10, tol 1e-16 (#548's rtol, tighter tol) | 1e-8; 3.05e-9 | **FAIL**: 6/8, max 1.60e-8, spread 2.04e-13; the floor is 1.07 bar |
| P | c04's profile shows a minimum with \|D\| at least 100 times below its surroundings, or none | 0.01 S | **minimum found**: 2.85e-5 S in stage G, S 3.18e-3 |
| Z | secant polish from zfit(G): \|D\|, last step, distance from c04 | 1e-8, 1e-10, 1e-8 | PASS: 1.96e-9, 2.2e-16, 6.04e-10 |
| C4V | the 8 variant roots of c04 (rtol 1e-12, tol 1e-14) | V's | PASS: 8/8, max 8.56e-9, spread 1.05e-13 (bar 2.4e-10), min Re s +2.42e-9 |
| C1 | noise estimator on planted data (zero noise, known noise); `--mutate nolin`, `--mutate double` fire | written in the README | PASS; both mutations exit 1 |
| C2 | profile finder on planted needle, no-root and plateau; `--mutate shift`, `--mutate inject` fire | written in the README | PASS; both exit 1 |
| R | #6's \|D\| reproduces #548's 8 stored c03 variant roots; `--mutate ell`, `--mutate shift` fire | 1e-9 | PASS; both exit 1 |
| N1 | segment slope against #548's stored evals; `--mutate nolin` fires | 4 sigma_b + 5 % | PASS at rtol 1e-12, 1e-13; not informative at 1e-10 (floor too large) |
| V, P, Z mutations | `vcell --mutate ell`, the l = 4 profile chain, `vcell --mutate ell` from zfit(G) | must FAIL | all fire; the l = 4 chain finds none |
| record | `--mutate exits` makes C1, C2, R, N1 and the V and P mutation checks FAIL, exit 1 | | PASS |

The record's summary: 13 checks, 12 PASS, 1 FAIL (VA), no control misbehaving.

Noise floor of #6's |D| at c03 (v:base, 21 points 1e-14 apart in Im s, residual about a fitted line) and at c04's root
(N4):

| rtol | sigma_re | sigma_im | floor | floor / bar | floor / \|D'\| |
|---|---|---|---|---|---|
| c03 1e-10 | 1.15e-10 | 1.07e-8 | 1.07e-8 | 1.07 | 8.0e-14 |
| c03 1e-12 | 2.08e-11 | 1.92e-9 | 1.92e-9 | 0.19 | 1.3e-14 |
| c03 1e-13 | 1.79e-11 | 1.67e-9 | 1.67e-9 | 0.17 | 1.2e-14 |
| c04 1e-12 | 5.71e-9 | 2.75e-10 | 5.72e-9 | 0.57 | 9.0e-15 |

The figure `indep_ell3_549.svg` (c04's four stages against the distance from zfit(G); c03's residuals at the three
rtols) is in the raw folder's `graph/`.

## What it shows and does not show

Shows:

* The c03 variant misses at rtol 1e-10 come from the noise of |D|, not from the secant's tolerance or from the root. The
  noise is consistent with a position error in Im s of about 1e-14: floor / \|D'\| (D' the fitted slope, 1.5e5 at c03
  and 6.4e5 at c04) is 1.2e-14 to 1.3e-14 at c03 and 9.0e-15 at c04 at rtol 1e-12 and 1e-13, and the noise lies along i
  D' at both (sigma_re / sigma_im 0.0108 against \|Im b\| / \|Re b\| 0.0097 at c03, 20.8 against 20.6 at c04). At rtol
  1e-10 the floor in position is 8.0e-14.
* At rtol 1e-12 c03 passes #512's variant bars; the roots of the eight variants agree to 1.89e-13 and all have Re s > 0.
* c04 is not "no root": #6's |D| goes to zero along a line through the profile and a secant from the fitted zero
  converges to a root with Re s > 0 in 8 of 8 variants. The root lies 6.04e-10 from #548's start (#501's value) in Im s
  and 1.6e-14 in Re s, the size of the offsets #548 gives at c03 (5.6e-10) and at the known zeros (3.7e-10).

Does not show:

* That either is a zero of the star's problem. #6's solver, #501's and every variant read the same a1.3000 snapshot, the
  same equations and the same integrator. The spreads (1.89e-13 at c03, 1.05e-13 at c04) are spreads over solver choices
  on that star, not enclosures. The own star moves Im s by 6.1e-10 and 7.7e-10 (#548); that is not tested again here.
* That rtol 1e-12 is a fair repair of c03's bar. V is met at VB with a margin of 0.74 bar (max 7.44e-9), which is 3.9
  times the floor of v:base (1.92e-9). The floor was measured for v:base only, and each variant's root is one draw;
  nothing here repeats VB.
* Anything sharp at c04 from a single |D| <= 1e-8. Its floor is 0.57 bar at rtol 1e-12, so the bar is only weakly
  informative there. Z's 1.96e-9 and C4V's 8/8 are consistent with noise alone (P(no variant misses) = 0.51 at that
  floor); the evidence for the root is the profile (2.85e-5 S) and the linear fall of |D| through the finest stages, not
  the bar.
* The cause of the floor. The floor in position (1.2e-14 to 1.3e-14 at c03) does not change between rtol 1e-12 and
  1e-13, so rtol is not the limit there. A rounding of the phase s r at large r is a conjecture and was not tested.
* The cause of #548's miss at c04. The step sizes of #548's routes (5.1e-7 and 4e-7) against a needle width of about
  1e-8 (the zero and pole 1e-8 apart, D = A (s - z) / (s - q), A about 3e-3) rest on the design runs; the pole was never
  located, and no run here uses #548's routes with smaller steps. Stage W's flat |D| (3.2e-3 median) and stage N's
  (7.2e-4 median at h 2e-10) are consistent with that model, not a test of it.
* A count of growing l = 3 modes. #548's SIGN check for c04 fails as declared (Re s +2.42e-9 against 10 S(60) = 7.7e-9,
  S(60) set by Im s); this task does not change it. Re s of c04 here agrees between #501's solver and #6's to 1.6e-14,
  and #548's star changes moved it by less than 5e-13.

## Failed or unmet

* VA fails (6 of 8, max 1.6e-8): a result, predicted in the README. The tolerance is not the lever.
* A script error: the first run of the c04 chain wrote stage points with a numpy repr (`np.float64(...)`) once the
  centre came from `pick()`; stages F and G, the analysis, Z, the Z mutation and N4 failed or ran on empty files. Fixed
  (bd2a457), rerun from stage F (`scripts/chain_B2.sh`), logs kept in `logs/failed1/` and `data/failed1/`. No bar or
  criterion changed; stages W and N of the first run stand.
* VC (rtol 1e-13) was not needed and not run; C4V ran (Z passed, compute under the gate).
* The variants' floors other than v:base's are unmeasured (above). #548's seven rtol-1e-10 roots were compared with the
  v:base floor.
* The graph was rendered with headless Firefox on rpi5 and looked at; it was not opened (rpi5 is not the coordinator's
  machine). It carries the warning badge "noise floor above a third of the bar at some rtol", for rtol 1e-10.

Predictions in the README against the result:

| quantity | predicted | result |
|---|---|---|
| floor at rtol 1e-10 | about 1.2e-8 | 1.07e-8 |
| floor at rtol 1e-12 | about 2.3e-9 | 1.92e-9 |
| floor at rtol 1e-13 | not known | 1.67e-9 (no gain over 1e-12) |
| VA | fails, about 3 of 8 miss | fails, 2 of 8 miss |
| VB | passes | passes |
| P | found in stage G near C04 + (-3e-11 + 6.2e-10 i) | found in G; zfit(G) = C04 + (1.71e-14 + 6.04e-10 i) |
| compute | under the 14400 s gate | 4818 s of logged time, VC not run |

## Proposed text (not applied)

For the update paragraph of Paper II's l = 3 discussion that #548 extended:

> *Update from #549 (numerical evidence; `indep_ell3_549.md`):* the determinant of the polar solver scatters by
> 1.1×10⁻⁸ near c03 = 3.0539×10⁻⁸ + 0.387770 i at integrator tolerance 10⁻¹⁰, which is the |D| bar of 10⁻⁸ and
> accounts for the four variant roots that missed it; at tolerance 10⁻¹² it scatters by 1.9×10⁻⁹ and all eight variant
> roots meet the bar, agreeing to 1.9×10⁻¹³ with Re s > 0. Along c04 = 2.4×10⁻⁹ + 0.512637 i the determinant has a
> minimum 3×10⁻⁵ times its surroundings, and a root of it lies 6×10⁻¹⁰ above c04 in Im s, with Re s = +2.42×10⁻⁹ in
> all eight variants. The two solvers share the star snapshot and the equations, and the agreement between variants is
> a spread, not an enclosure. If c03 holds, the count of growing l = 3 modes at α₀ = 1.30 is three; c04 would make it
> four, and its sign is still unresolved by the stability criterion of #548.

## Recommended tasks

1. A second background for both candidates, one that is neither the snapshot star nor #533's own star (#548's task 3).
   It is what stands between "a root of #6's D and of #501's" and "a zero of the star's problem".
2. Decide whether #548's SIGN for c04 stays in terms of the complex S(60), which Im s sets, or is stated for Re s alone.
   Here Re s agrees to 1.6e-14 between solvers; the criterion was declared before and is not changed by this task.
3. #548's ladder secant and needle polish at c04 with the first step and the scan step cut to 1e-9, to test the
   step-size explanation of their miss. A pole-zero fit through stages N and F would also locate the pole.
4. The source of the 1e-14 position floor, and the floors of the other seven variants, before rtol 1e-12 is called a
   repair of the |D| bar rather than a way under it. A repeat of VB from two other starting offsets would show the
   draw-to-draw margin.

Bearing on the named issues: #518 (growing l = 3 modes): c03 meets #512's variant bars at rtol 1e-12 (not at 1e-10); c04
has a root of #6's D with Re s > 0 in 8 of 8 variants; neither is a count. #506 (l = 2, s₂ near Im 0.215): none. #511
(boxes away from the axis): none.

