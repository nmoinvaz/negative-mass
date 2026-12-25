# Axial potential on the compact phantom stars (#367)

The question of #6's recommended task 2 (compact_polar.md): does the axial potential stay positive on the compact
phantom stars of ../radial/RESULTS.md §7, α₀ = 1.10 to 4.017906?

**Answer.** On the grids used, V_ax > 0 at l = 2 and 3 on all 35 stars, and the issue's bar
r²V_ax/(α² l(l+1)) ≥ 1 − 10⁻⁶ passes too. min B > 0 on every grid, so both hold there at every l ≥ 2. This is
*numerical evidence*: positivity between grid points is not proved.
If V_ax > 0 everywhere, there is no growing axial mode.

## Method

With ε = −1, V_ax = α² (l(l+1) + B)/r² and B(r) = −6m/r − 8π V(φ²) r², so the ratio is 1 + B/(l(l+1)). B ≥ 0 gives the
bar at every l ≥ 2.

The stars are BVP snapshots only (#6: the initial value background cannot carry them). B is evaluated on the BVP mesh
and on a grid with 10 points per mesh interval, 100 in the wall, through the solver's own cubic Hermite interpolant.

## Run

From this directory, with negative-mass-raw cloned beside the checkout:

```
python axial_compact.py --snap ../../../negative-mass-raw/I367-rpi5/stars/snap > axial_compact_output.txt
python axial_compact.py --snap ../../../negative-mass-raw/I367-rpi5/stars/snap --mutate=eps_sign   # exits 1
python axial_compact.py --snap ../../../negative-mass-raw/I367-rpi5/stars/snap --mutate=m_sign     # exits 1
python axial_compact.py --snap ../../../negative-mass-raw/I367-rpi5/stars/snap --mutate=stale      # exits 1
python axial_compact.py --planted-only
```

The snapshots come from `compact_polar.py stars --out OUT --targets ...` at the 35 central lapses of
../radial/phantom_family.txt, the last being 4.01790625.

## Planted truth and checks

The pass criteria were written in the raw folder's README before the runs.

| id | case | result |
|---|---|---|
| P1 | vacuum, M = ∓10: ratio = 1 − 6M/(r l(l+1)) | error 6.7e-16 and 4.4e-16 |
| P1b | φ² at the local maximum of V: bar and positivity must fail | ratio −3.996 (l = 2), −1.498 (l = 3) |
| P2 | the five stars of axial.py | the 10 lines of axial_output.txt, exactly |
| P3 | ε = +1 boson star, ω = 0.75: the bar must fail | 0.996929, 0.998465 |
| P4 | a dip planted between two mesh nodes: check G must fire | mesh 0.150, dense −0.403 |
| S | each snapshot against its stored ω, N, M, max 2m/r | 35 of 35 to the printed digits |
| G | global minima, mesh against dense | equal on 35 of 35 (see below) |
| I | B against (8π/r)∫(3s² kin − s³ dV/ds) ds, which does not use m | at most 3.8e-8 |

Check I and case P4 go beyond the issue.

## Result

B rises from zero at the centre like r², has one local minimum inside the wall (φ/φ_c from 0.645 to 0.661), and falls
like 6|M|/r outside. So the global minimum on the grid is at the first point r = 10⁻³, B between 2.7·10⁻¹⁰ and
7.0·10⁻¹⁰, ratio 1.0000000001 or less. The margin that says something is the dip in the wall:

| α₀ | B at the dip | r | ratio, l = 2 | ratio, l = 3 |
|---|---|---|---|---|
| 1.10 | 0.1099 | 15.16 | 1.0183 | 1.0092 |
| 1.50 | 0.4334 | 44.26 | 1.0722 | 1.0361 |
| 2.00 | 0.8054 | 70.28 | 1.1342 | 1.0671 |
| 3.00 | 1.650 | 114.79 | 1.2750 | 1.1375 |
| 4.00 | 2.711 | 155.98 | 1.4518 | 1.2259 |
| 4.017906 | 2.732 | 156.70 | 1.4553 | 1.2277 |

The dip rises with α₀ over the 35 rows. All rows are in axial_compact_output.txt.

**Mesh against dense.** G agrees exactly only because both grids contain the point r = 10⁻³ where the minimum is. At
the wall dip the two grids differ by 2.6·10⁻⁹ to 7.7·10⁻⁵, above 10⁻⁸ on 34 of 35 stars. The difference is sampling
on the mesh: a continuous minimization of the interpolant agrees with the dense value to 8.4·10⁻⁹ (raw `dip/`).

## Mutations

| mutation | exit | fired | not predicted |
|---|---|---|---|
| `eps_sign` | 1 | P1b, 2 lines of P2, I on 35 | nothing |
| `m_sign` | 1 | P1, 10 lines of P2, P3, P4, I on 35, bar on 35, positivity on 25 (l = 2) and 19 (l = 3) | G on 34 |
| `stale` | 1 | S on 35 | nothing |

Every control predicted to fire did. G under `m_sign` was not predicted: the flipped sign moves the global minimum
into the wall, where the mesh and dense values differ as above.

`eps_sign` cannot change a verdict on the stars, since it only adds 16πVr² ≥ 0 to B.

## Discrepancies

- **Box radius.** phantom_follow.py states R − r_s ≥ 30/k at every star, but it sizes each step's box from the previous
  star. (R − r_s)k is below 30 on 34 of 35 snapshots, mostly by under 4%. The last three have 24.1, 18.7 and 8.75; the
  stored rows have 24.1, 18.7 and 19.0. At 4.017906, re-solving at R = 1919 gives the same ω, N, M, and moves the dip
  value by under 10⁻⁷ (raw `rbox/`).
- **max 2m/r at 4.017906.** The table has 7.4989. A fine grid gives 7.49896, which rounds to 7.4990: the value is
  sampled on 6000 points (raw `rbox/max2mr_rows.txt`). The other 34 rows round alike. Check S samples as the table does:
  it passes at R = 981 and 1919 and fails at 1100 and 1600.
- **derive_axial_output.txt** holds 191 NUL bytes and an IndexError traceback after its valid lines.

## Cost

Raspberry Pi 5, one thread.

| step | wall | peak memory |
|---|---|---|
| pilot, α₀ = 1.10 and 1.50 | 158 s | 816 MB |
| 35 snapshots | 237 s | 780 MB |
| evaluation with planted truth | 101 s | 156 MB |

Raw output: `I367-rpi5/` in negative-mass-raw.

## Coordinator's review (#367)

Lighter review on the Mac (Python 3.14.7, numpy 2.5.4, scipy 1.18.1), on the 35 snapshots in raw `I367-rpi5/stars/snap`:

| run | result |
|---|---|
| `axial_compact.py --snap ...` | exit 0; output equal to `axial_compact_output.txt` except the Python version in line 1 |
| `--mutate=m_sign` | exit 1, as declared |

**Verdict.** The bar and positivity hold on all 35 stars at l = 2, 3, on the grid (numerical evidence). The binding
margin is the wall dip (ratio 1.0183 at α₀ = 1.10, l = 2), not the trivial minimum at r = 10⁻³. `eps_sign` cannot move
a verdict on these stars, because it only adds 16πVr² ≥ 0 to B; the bar on the stars is guarded by `m_sign`.
The mesh and the dense grid differ by up to 7.7e-5 at the dip, above the brief's 10⁻⁸; that is reported above and is
sampling on the mesh. The snapshots were not regenerated, so the box sizes flagged above stand as recorded.

I checked the runner's report that `derive_axial_output.txt` is damaged: it holds 191 NUL bytes and an `IndexError`
traceback, as committed in 81cc13d.

Commands: raw `I367-rpi5/mac_review/run_review.sh`.
