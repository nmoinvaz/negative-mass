# Ghost modes ℓ = 0, 1, 2 in double-double: control, counts, located zeros

Issue [#350](https://github.com/nmoinvaz/negative-mass/issues/350), run on 2026-11-28 and 29 on the coordinator's Mac, read-only on
choptuik-large-d (CLD) as in [`wormhole_next.md`](../wormhole_next.md) §1.3 and §6; the float64 run it follows is
[`ghost_l1.md`](ghost_l1.md) (#36). Status of every result below: **numerical evidence**, double-double, at D = 4, 5, 6, 10, ℓ = 0, 1, 2. An error
bar here is the spread of the same estimator over layouts and Taylor orders, never a bound.

**Answer.**

ℓ = 1 and 2 decay faster than the ℓ = 0 ghost wherever this run looked: no zero with Re λ > μ₀ − 0.08 … μ₀ − 0.03 in |Im λ| < ω/2 at D = 4, 5, 6, 10 (count 0 at two layouts, planted
pairs counted); none in the other half-period at D = 5, 6, 10 (one layout), and at D = 4 the nearest is the ℓ = 1 pair −0.37127 ± 1.41470 i, 0.0061 left of μ₀, then the ℓ = 2 pair
−0.64069 ± 0.86358 i. Fifteen zeros are located (§2.3). Two of #36's D = 4 brackets are contradicted (ℓ = 1: its pair is at −2.398; ℓ = 2: none in (−2.0, −1.2)) and #36's candidate near
0.16 + 0.81 i is absent at two layouts (§2.6). Seven table rows fail and stand (`ghost_dd_output.txt`): the ℓ = 0 control at D = 4 M 48 (−3.3e-8 against 1e-9; that state's background
differs), the wide U0 counts at D = 6 and D = 10 (M 48 differs from M 32 and M 64: four C4 rows, two parity rows), and "least damped" stays open where an image pair is counted but not located
(D = 5 ℓ = 1, D = 6 ℓ = 1 and 2, D = 10 ℓ = 2).

- **Scripts** (all in `notes/wormhole_next/`). `ghost_dd/` (the Rust crate: CLD's `modecount_cx` test field with the angular term and the (q, y) unknowns),
  `ghost_dd.py` (driver: determinant, counts, zero location, polish, floor, flat and series checks, `--mutate=`), `ghost_dd.sh`, `ghost_dd_zeros.sh`,
  `ghost_dd_polish.sh`, `ghost_dd_polish2.sh`, `ghost_dd_more.sh`, `ghost_dd_diag.sh`, `ghost_dd_split.sh`, `ghost_dd_probe.sh`, `ghost_dd_wide2.sh`,
  `ghost_dd_wide3.sh`, `ghost_dd_wide4.sh`, `ghost_dd_wide5.sh`, `ghost_dd_line.sh`, `ghost_dd_line2.sh` … `ghost_dd_line7.sh` (queues, one file each; a queue is never edited while it runs),
  `ghost_dd_line.py` (line scan on Im λ = ω), `ghost_dd_poleprobe.py`, `ghost_dd_kt.py`, `ghost_dd_xcheck.py`, `ghost_dd_table.py` (criteria; output
  `ghost_dd_output.txt`). Run the table as `cd notes/wormhole_next && python3 ghost_dd_table.py` with the raw clone beside the checkout (`--raw=DIR`
  otherwise). It exits 1 on a failed criterion, as below.
- **Raw.** [`negative-mass-raw/I350-mac`](https://github.com/nmoinvaz/negative-mass-raw/tree/main/I350-mac): the README holds the method, the declared
  criteria C0a–C9, the computed effect of every mutation, the development runs and, in order, each queue's declaration before its run and its result
  after; `logs/`, `counts/` (evaluation caches, `results.jsonl`, `zeros.jsonl`, `polish.jsonl`), `results/`, and the graph script with its SVGs.
- **Environment.** CLD pin 794247c8 (`hp/` clean, extracted with `git archive` to a side directory; nothing written in CLD or its raw repository), multidouble
  =5.1.0, multishoot =4.1.0, Python 3.13.15 (CLD's), numpy 2.5.4; Apple M5, two processes at 2 threads, nice 10. The `-- env:` line of every log has the digests.

## 1. What was computed

A second massless scalar ψ = e^{λτ} q(τ, x) Y_ℓ on the fixed background obeys CLD's test-field equations plus −(L/2) c a² q in the p equation (and
the opposite sign in m), L = ℓ(ℓ + n − 1), n = D − 2, with x q_x = p + m and T q + y = c (p − m)/x, y = p + m, T = ωD + λ on the odd-k sector. The crate
(`ghost_dd/src/test_field.rs`) is a copy of CLD's test field with q carried through the centre series, the Taylor steps and the horizon series, the
unknowns (q, y) at the nodes, q_ℓ (coefficient of x^ℓ) at the centre and q_h at the horizon; its multiple-shooting matrix is CLD's `test_matrix_c`, its
determinant the multidouble complex LU. Zeros are counted by `modecount_wind.count` (argument principle with the horizon poles multiplied out), located by
Delves–Lyness power sums (`modecount_test_zeros.find`) and polished by Newton. Shared with CLD and #36: the states, series gate, layouts, horizon solves,
count and finder. New: the q recursions, the angular term, the (q, y) unknowns, the centre series for ℓ ≥ 1. At ℓ = 0 the (p, m) form is CLD's bit for
bit (C0a); the (q, y) form differs from it by det T(λ) times a constant, so it has the extra zero of det T at λ = iω (U0 count 1 at ℓ = 0, none at
ℓ ≥ 1).

Boxes (CLD's `far` rule, README §4): B0 = (aLL, aL) × (−ω/2, ω/2) with aLL in (μ₀ − 0.08, μ₀ − 0.03), the point farthest from the candidate poles' real parts (D = 4: −0.4451, 5: −0.5230, 6: −0.5852, 10: −0.7061), and
aL = 0.08, 0.08, 0.30, 0.2593 (D = 4, 5, 6, 10); U0 is the same Re range with Im in (ω/2, 3ω/2), `full` = (aL, 6.7) × (−3ω/2, 3ω/2). "Wide" boxes have aLL = −2.5.

**The symmetries, which the accounting uses.** The odd sector has period 2iω in λ, and zeros come in orbits under λ → λ̄ and λ → λ + 2iω. B0 ∪ U0 is one
full period (Im from −ω/2 to 3ω/2). The map λ → λ̄ + 2iω fixes the line Im λ = ω and sends U0 to itself: a zero off the line counts together with its image (an even
count), a zero on the line counts once. The (q, y) determinant is smooth in phase along the line, so a simple zero or pole there is a jump of π in arg det
(`ghost_dd_line.py`). The candidate horizon poles on the line (D = 4: Re λ = −2.0693, −1.4554, −0.8416, −0.2277, spacing 0.614; four or five in each wide box) are verified as poles at D = 4 by the
slope of ln|det| (S = −1.00 against 0 at a regular point, `ghost_dd_poleprobe.py`) and, at the other D, by each showing its jump in the line scan.

**Checks, each with a mutation that fires** (README §5 criteria, §6 computed effects):

| check | what it tests | passes at | mutation → effect |
|---|---|---|---|
| C0a | ℓ = 0 (p, m) determinant = CLD's own | 4 of 4 rates equal bit for bit | CLD's rate moved by 1e-13 → differs, exit 1 |
| C0b | (q, y) / (p, m) = det T × const at kt = 60 | spread 6.2e-13 (ln), 1.0e-10 (phase) | without det T: 0.193 |
| C0c | flat static solution r^ℓ, centre, Taylor, horizon blocks, ℓ = 1, 2, 3 at D = 4, 5, 6, 10 | worst 1.8e-27 | `noL` 1.00, `signL` 7.05, `noqrec` 0.15, `noterm` 0.99, `signT` 5.5 (ℓ = 2) |
| C0d | series orders kc + 20, ks + 50 | change 0.0 | kc = 8: 81 (blind to the operator) |
| C0e | against #36's float64 code, no shared code | worst 7.1e-10 (limit 1e-8) | `noL` 0.16, `signL` 0.28, `noterm` 0.99 |
| C1 | ℓ = 0 μ₀ within 1e-9 of §1.3 | table below | `signT`: the zero is lost, exit 1 |
| C3 | planted zeros raise a count by exactly 2 | every box | pair outside the box: no change |
| C5 | located zeros, planted control found to 1e-8 | table below | finder tolerance 1e-3: −0.1695 against −0.17, exit 1 |
| C8 | floor (CLD #838): moving every matrix entry by a relative 2⁻¹⁰⁶ | no sign flip, no phase change | relative 1e-6: 4 of 10 flips |
| line scan | phase steps within 0.2 rad of the drift; each candidate pole shows its jump; zeros by Illinois | controls below | `signT`: **not seen** (jump positions do not depend on the sign of T); candidate list moved by 0.3: **fires**: the real pole is read as an invented zero at −0.22783, the moved candidate (+0.0723) shows no jump, exit 1 |

The line scan's controls: at ℓ = 0 in CLD's (p, m) form it finds the pole −0.2277 and no zero; in the (q, y) form the pole and the zero of det T at Re λ = 0
(bracket 9e-22). The first (q, y) run put a grid point exactly on that zero, where the phase is random: exit 1, declared inconclusive and rerun on a shifted grid.

## 2. Results

### 2.1 The control (ℓ = 0)

μ₀, the real zero of the (q, y) determinant at ℓ = 0, against §1.3 of `wormhole_next.md` (criterion C1: within 1e-9; Illinois to 1e-12 in μ₀ ± 0.01):

| D | layout | μ₀ found | difference from §1.3 | verdict |
|---|---|---|---|---|
| 4 | M 64 | −0.3651202372007 | −1.3e-15 | pass |
| 4 | M 48 | −0.3651202704690 | −3.3e-8 | **fail** |
| 5 | M 48 | −0.4430361582119 | −1.7e-16 | pass |
| 5 | M 64 | −0.4430361582136 | −1.6e-12 | pass |
| 6 | M 48 | −0.5052240827037 | −8.9e-16 | pass |
| 6 | M 64 | −0.5052240827037 | +4.9e-15 | pass |
| 10 | M 48 | −0.6761242034300 | −1.0e-12 | pass |
| 10 | M 32 | −0.6761242034300 | −9.9e-13 | pass |

The one miss, D = 4 at M 48, is reported, not fixed: that state's background is not the M 64 one. Its Δ is 3.445452661587 against 3.445452404078 (M 64) and
3.445452402241 (M 80), a difference of 2.6e-7 against 1.8e-9 between M 64 and M 80; ω is 1.823616785 against 1.823616922 and 1.823616923. Every D = 4 zero at M 48
below differs from M 64 by 7e-8 to 2e-7 and at M 80 by 1e-9. That fits a difference of the background, not of the determinant; the M 48 background was not regenerated and
the cause is not otherwise tested. At D = 5, 6 and 10 the second layouts agree with the first to 5.5e-12 or
better (limited by the 12 digits the polish started from).

ℓ = 0 counts (layout 1, D = 4, 5, 6, 10): B0 = **2** at every D (λ = 0 and μ₀; 84, 94, 67, 69 determinants), 2 → 4 with a planted pair; at D = 4 also at M 48.
At D = 4: U0 = **1** (the zero of det T at λ = iω, 62 determinants; 1 → 3 with two planted zeros) and `full` = **0** (0 → 2 planted). C4 (layouts): 2 and 2.
The line-scan controls and the structure check C0b are in §1.

### 2.2 Counts at ℓ = 1, 2

Counts are the windings of g, which has the candidate horizon poles multiplied out; a planted pair raised each of them by exactly 2 (C3), every box, D = 4 layout 1
for U0 and `full`, layout 1 for B0 at each D. "L1/L2" are the two layouts (D = 4: M 64/M 48; 5: M 48/M 64; 6: M 48/M 64; 10: M 48/M 32).

| box | D = 4 | D = 5 | D = 6 | D = 10 |
|---|---|---|---|---|
| B0, ℓ = 1 (L1/L2) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| B0, ℓ = 2 (L1/L2) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| wide B0 (aLL = −2.5), ℓ = 1 | 2 / 2 | 0 / 0 | 0 / 0 | 2 / 2 |
| wide B0, ℓ = 2 | 2 / 2 | 2 / 2 | 0 / 0 | 0 / 0 |
| U0, ℓ = 1 | 2 / 2 | 0 | 0 | 0 |
| U0, ℓ = 2 | 0 | 0 | 0 | 0 |
| `full` (aL, 6.7), ℓ = 1, 2 | 0, 0 | not run | not run | not run |
| wide U0 (aLL = −2.5), ℓ = 1 | not run | 4 / 4 | 4 (M 32), 6 (M 48), 4 (M 64) | 2 (M 32), 3 (M 48), 2 (M 64) |
| wide U0, ℓ = 2 | 1 / 1 | 1 / 1 | 3 (M 32), 5 (M 48), 3 (M 64) | 3 (M 32), 4 (M 48), 3 (M 64) |

The narrow B0 counts are the answer #36's float64 code could not give at D = 4 (its counts there depended on the truncation, kf 21: 0, 0; kf 41: 2, 4). Narrow U0 at D = 5, 6, 10 has one layout. The wide U0 counts have two layouts at D = 4, 5 (equal) and three at D = 6, 10, where
M 48 differs from M 32 and M 64 (§2.4). The candidate near 0.16 + 0.81 i of #36 (D = 4, ℓ = 1; B0-type box (−0.4451, 0.30) × (−ω/2, ω/2)):
count 0 at both layouts, **absent**.

### 2.3 Located zeros

Zeros come from Delves–Lyness in the half boxes the counts bracket (planted control at −0.15 + 0.5 i found to 1e-8 or better in every box), or from the line scan, then Newton to
converged values. Layout spread: the same zero polished at the second layout (an estimator range, not a bound); kt: the polish at Taylor order 60 (CLD's production order is 36);
every line zero and every Delves–Lyness zero converged in 1 or 2 Newton steps, inside its box, the power-sum estimate moved by 2e-7 at most (limit 1e-3).

| D | ℓ | zero λ (Im > 0 member) | where | layout spread | kt = 60 shift |
|---|---|---|---|---|---|
| 4 | 1 | −0.371265760050 + 1.414697757800 i (image −0.371265760051 + 2.232536085703 i) | U0 | M 48 1.8e-7, M 80 1.3e-9 | 2.3e-13 |
| 4 | 1 | −2.398026579562 + 0.445420020347 i | wide B0 | M 48 7.2e-8 | 5.5e-13 |
| 4 | 2 | −0.640689550604 + 0.863581773322 i | wide B0 | M 48 1.6e-7, M 80 1.0e-9 | 5.6e-13 |
| 4 | 2 | −2.1159374776091 + iω (ω = 1.823616922) | on the line | M 48 1.4e-7, M 80 9.7e-10 | 3.3e-14 |
| 5 | 2 | −1.250319846341 + 0.784632275012 i | wide B0 | M 64 5.5e-12 | 3.6e-13 |
| 5 | 2 | −2.0281069587249 + iω (1.950268962) | on the line | not run | 7.0e-11 (the start's Im) |
| 5 | 1 | −1.0095223058198 + iω, −1.9283364989936 + iω | on the line | not run | 7.0e-11 |
| 6 | 1 | −1.0023984723947 + iω, −1.9541094600971 + iω (ω = 2.087795428) | on the line | not run | 4.0e-10 |
| 6 | 2 | −2.0091659889236 + iω | on the line | not run | 4.0e-10 |
| 10 | 1 | −1.065425807770 + 0.788066258198 i | wide B0 | M 32 3.9e-13 | 3.9e-13 |
| 10 | 1 | −0.9997960374704 + iω, −1.9935644961723 + iω (ω = 2.492260460) | on the line | not run | 2.3e-10 |
| 10 | 2 | −1.9999913964834 + iω | on the line | not run | 2.3e-10 |

Every zero's orbit is the zero, its conjugate, and their translates by 2iω (the line zeros are their own image under λ → λ̄ + 2iω). The floor test (C8, every entry moved by a
random relative 2⁻¹⁰⁶, 10 draws, at neighbours of μ₀ and of the zeros offset by 1e-4): no sign flip and no change of arg det at any point; the effect is below the output's
resolution (ln|det| changes by less than 2e-13), the sensitivity measured at relative 1e-6 is 2.5e6–3.6e6 per unit, so a 2⁻¹⁰⁶ move shifts ln|det| by about 3e-26.
D = 4's layout spreads are the M 48 background's (§2.1): M 80 agrees with M 64 to 1e-9 and the kt = 60 polish to 5.6e-13.

**Least-damped located zero.** "Accounted" means the located zeros are all the zeros of the wide boxes; "open" means a wide U0 box holds unlocated image pairs, which lie left of aLL.

| D | ℓ = 1 | ℓ = 2 |
|---|---|---|
| 4 | −0.37127 ± 1.41470 i (in U0, 0.0061 left of μ₀ = −0.36512): accounted to Re > −0.4451 (narrow boxes), the B0 pair is −2.398 | −0.64069 ± 0.86358 i: accounted (wide B0 holds exactly this pair, wide U0 exactly the line zero) |
| 5 | −1.0095 + iω; open (one pair, Re < −0.523) | −1.25032 ± 0.78463 i: accounted (wide U0 count 1 = the line zero −2.0281) |
| 6 | −1.0024 + iω; open (one pair, Re < −0.585); wide B0: none | −2.0092 + iω; open (one pair, Re < −0.585); wide B0: none |
| 10 | −0.99980 + iω: accounted at M 32 and M 64 (wide U0 count 2 = the two line zeros; the wide B0 pair is −1.0654); M 48's count is one more | −1.99999 + iω; open (one pair, Re < −0.706); wide B0: none |

For every (D, ℓ) in this table and D = 4 U0 included, the narrow boxes bound the unlocated zeros: none has Re λ in (aLL, aL) with |Im λ| < 3ω/2 (the narrow B0 at two layouts; the narrow U0 at one layout for
D = 5, 6, 10), so they are left of aLL = μ₀ − 0.08 … μ₀ − 0.03.

### 2.4 The wide U0 boxes: counts against the line scan

A wide U0 count is the zeros on the line Im λ = ω (each once) plus an even number of off-line zeros (each with its image). The line scans (step 0.1, Re from −2.5 to aL; every candidate
pole shows its jump; phase steps within 0.2 rad of the drift) give:

| D | ℓ | count (layout 1) | zeros on the line | left, off the line | parity |
|---|---|---|---|---|---|
| 4 | 2 | 1 (M 48), 1 (M 64) | 1 (−2.1159; M 48 scan: the same 3 poles and 1 zero) | 0 | ok, accounted |
| 5 | 2 | 1, 1 | 1 | 0 | ok, accounted |
| 5 | 1 | 4, 4 | 2 | 2 (one pair) | ok, open |
| 6 | 1 | 4 (M 32), **6 (M 48)**, 4 (M 64) | 2 | 2 (one pair) at M 32, M 64 | ok at all three; M 48 disagrees |
| 6 | 2 | 3 (M 32), **5 (M 48)**, 3 (M 64) | 1 | 2 (one pair) at M 32, M 64 | ok at all three; M 48 disagrees |
| 10 | 1 | 2 (M 32), **3 (M 48)**, 2 (M 64) | 2 | 0 at M 32, M 64 | accounted; **violated** at M 48 |
| 10 | 2 | 3 (M 32), **4 (M 48)**, 3 (M 64) | 1 | 2 (one pair) at M 32, M 64 | open; **violated** at M 48 |

At D = 6 and D = 10 the three layouts do not agree, so by criterion C4 these are not counts at those D, and the table keeps C4 failed (four rows). M 32 and M 64, two layouts re-converged from
CLD's production states, agree at both D; M 48 (the production states `down_D6`, `up_D10`) has extra zeros in the wide U0 box: two in each at D = 6, one in each at D = 10, where the parity
rule is violated (one or three off-line zeros cannot be image pairs). The cause is not found and was not tested. At D = 6 the parity rule did not catch M 48's extra zeros (6, 5 are
2 + 4 and 1 + 4, even). The accounting above uses the counts M 32 and M 64 agree on, the line zeros from the M 48 scans; the D = 10 line scan at h = 0.025 saw the same zeros as at h = 0.1.

The pairs "open" in the table are not located: Delves–Lyness in a wide U0 box was 1.7 h at D = 4 (narrow box, M 64) and was left as a recommended task.
The line zeros of the ℓ = 1 rows approach −1 and −2 as D grows (−1.0095, −1.0024, −0.9998 and −1.9283, −1.9541, −1.9936 at D = 5, 6, 10), the ℓ = 2 line zero approaches −2
(−2.0281, −2.0092, −1.99999): an observation, not tested.

### 2.5 Taylor order, and the one claim made about it

At CLD's kt = 36 the high harmonics of a random unit-vector column are not integrated exactly: the constraint T q + y − c (p − m)/x of the (q, y) flow is violated by up to 4.1e-4 over a
block at D = 4 (block 10), against 7.1e-10 at kt = 48 and 1.9e-15 at kt = 60 (`ghost_dd_kt.py`). It moves ln|det| smoothly in λ by about 2e-4 and does not move zeros: every located zero polished
at kt = 60 shifts by 5.6e-13 or less (D = 4, 5, 10 Delves–Lyness zeros) and the rest by the rounding of their start.

### 2.6 Against #36's float64 results

| item | #36 (float64) | here |
|---|---|---|
| D = 4 B0 counts, ℓ = 1, 2 | depended on kf (21: 0, 0; 41: 2, 4): not resolved | 0, 0 at two layouts: **resolved**, none right of μ₀ − 0.08 |
| D = 5, 6: none in B0 | none | none (two layouts), agrees |
| D = 4, ℓ = 1: Re in (−2.0, −1.2) | bracket from counts at aLL = −2.0 (2 at kf 21) | the B0 pair is **−2.398**, outside the bracket: the count of 2 at aLL = −2.0 was not this pair; **disagrees** |
| D = 4, ℓ = 2: pairs in (−0.65, −0.4451) and (−2.0, −1.2) | two pairs | one pair, **−0.6407**, in the first bracket (agrees); none in (−2.0, −1.2) (wide B0 holds exactly one pair): **disagrees** |
| candidate near 0.16 + 0.81 i, D = 4, ℓ = 1 | present at kf 21 and 41, not converged | absent at two layouts |
| D = 10 | not computed | ℓ = 1 pair −1.0654 ± 0.7881 i; ℓ = 2 none in wide B0 |

The disagreements are those #36 itself named as truncation-dependent; this run's checks that bear on it: the kt series (2.5) and C0e (the crate against #36's code, same equations, worst 7.1e-10 at kt = 60).
That the kf = 21 and 41 counts were truncation artifacts is consistent with these results; it was not tested here.

## 3. What these results do not show

- **The unlocated zeros.** The wide U0 boxes at D = 5 (ℓ = 1), D = 6 (ℓ = 1 and 2) and D = 10 (ℓ = 2) each hold one image pair off the line that is counted, not located. Where
  they are the "least-damped" claim is open; the narrow boxes bound them to Re λ < μ₀ − 0.03 … μ₀ − 0.08.
- **The wide U0 counts at D = 6 and 10 are not layout-independent.** M 32 and M 64 agree, M 48 does not (§2.4); the accounting uses the first two. Why M 48 differs is not known. The D = 4 M 48 state's background
  also differs (§2.1); whether the two are related was not tested.
- **The rest of the plane.** |Im λ| < 3ω/2 only (one period; the zero set repeats). Re λ > aL (0.08, 0.30, 0.26) only at D = 4 (`full`, ℓ = 0, 1, 2: counts 0). ℓ ≥ 3. D other than 4, 5, 6, 10 (D = 20.04, where the float64
  code failed, and D ≥ 8.25 in general, are untouched). The other parity sector (even k).
- **Shared machinery.** The background, the series gate, the count (`modecount_wind.count`) and the finder (`modecount_test_zeros.find`) and the horizon poles are CLD's. At ℓ = 0 the (p, m) determinant is
  CLD's own (C0a); for ℓ ≥ 1 there is no independent determinant. The checks that bear on it are the flat static solution r^ℓ (C0c, 1.8e-27), the ℓ = 0 control through the same machinery (C1) and #36's float64
  code, which solves the same equations by a different integrator and start (C0e, worst 7.1e-10). A planted zero tests the winding code and the box, not the determinant. The line scan is blind to the operator
  (it does not see `signT`); its zeros are confirmed by Newton on the determinant and by the counts, not by the scan alone.
- **Error bars** are the spread of one estimator over layouts and Taylor orders. No enclosure, no interval arithmetic. The layout spread at D = 4 (M 48) is that state's background (§2.1).
- **Production Taylor order.** kt = 36 (CLD's) is used for the counts and locations; kt = 60 was run on each located zero (shift 5.6e-13 or less, line zeros: the start's rounding, below 4.1e-10) and not for the counts.
- **Incidents.** (1) C1 at D = 4 M 48 misses by 3.3e-8 (§2.1); reported, not fixed. (2) `line_D4_M64_l2` first exited 1: `ghost_dd_line.py` formed exp(ln g) with ln|g| near 1e3 (my bug); I
  killed the second attempt by PID after five grid points when the phase of g was found to drift (the pole set in the window is not symmetric), and the rerun works on the raw determinant (declared in the
  README first). (3) The (q, y) ℓ = 0 line control first put a grid point on the zero of det T, exit 1, declared inconclusive and rerun on a shifted grid. (4) `zer_D4_M64_l1` hit the 2 h limit (exit 124) and was
  completed from its cache by the planted rerun. (5) From 08:23 to 10:35 UTC on 2026-11-29 two chains (`queue_G_E.out`, `queue_P_E.out`) ran queues P and E in lock-step, up to three processes of two threads where two
  are allowed; the results are the same as one copy's (deterministic, shared caches), the cost was load. Recorded in the README; the coordinator was told. (6) Queue B2 was stopped twice by PID (own jobs) to free
  a slot. (7) `ghost_dd.py --control0` exits 1 at kt = 36 (the spread of the high harmonics, 4.5e-4): amendment A1, the criterion C0a is the four bit-for-bit equalities. (8) The first D = 10 M 40 resample was
  refused by the kernel (sizes 8, 16, 32, 48, 64, …); M 64 was made instead. (9) The line scan does not see `--mutate=signT` (dev run, exit 0); its mutation is the candidate list moved by 0.3 (Y2, fires).

## 4. Proposed text (not applied)

Supersedes the text proposed in [`ghost_l1.md`](ghost_l1.md) §4 (also not applied).

**`wormhole_next.md` §2.6, third bullet**, replace its three sub-bullets by:

> - Done in double-double at D = 4, 5, 6, 10 ([`ghost_dd.md`](wormhole_next/ghost_dd.md), issue #350; the float64 run is [`ghost_l1.md`](wormhole_next/ghost_l1.md), #36), with the ℓ term added in a Rust copy of
>   CLD's test field (CLD's kernel has none). The ℓ = 0 control reproduces §1.3 to 1e-9 at all four D. ℓ = 1 and 2 have no zero with Re λ > μ₀ − 0.08 and |Im λ| < ω/2 at any of them (counts 0 at two
>   layouts, planted pairs counted). In the other half of the period (ω/2 < |Im λ| < 3ω/2) there is none either at D = 5, 6, 10 (one layout); at D = 4 it holds the nearest ℓ ≥ 1 zero, the ℓ = 1 pair
>   −0.37127 ± 1.41470 i, 0.0061 left of μ₀, then the ℓ = 2 pair −0.64069 ± 0.86358 i in the lower half. So the conjecture (ℓ ≥ 1 decays faster than ℓ = 0) holds in Re λ < aL (0.08 at D = 4, 5; 0.30
>   at D = 6; 0.26 at D = 10), and at D = 4 up to 6.7 (**numerical evidence**, double-double, no bound). Rates located: `ghost_dd.md` §2.3. Not done: ℓ ≥ 3, other D, and the one unlocated image pair left of μ₀ − 0.08 in the wide upper strip at D = 5 (ℓ = 1), D = 6 (ℓ = 1, 2)
>   and D = 10 (ℓ = 2), which blocks a "least damped" statement there. The wide-strip counts at D = 6 and 10 differ at CLD's M 48 layout from M 32 and M 64.

**§3 table, rank 4**, "what exists": `ghost_dd/` (Rust, double-double) with `ghost_dd.py`; the float64 `ghost_l1.py` is superseded.

**`bh_to_wormhole.md` §6 item 2**, replace "and non-spherical ghost modes" by:

> and, for non-spherical ghost modes (ℓ = 1, 2 in double-double at D = 4, 5, 6, 10: no zero right of μ₀ in |Im λ| < 3ω/2, Re λ < 0.08 or more; the nearest, at D = 4, is 0.0061 left of μ₀;
> `wormhole_next/ghost_dd.md`), the region above that Re λ away from D = 4, ℓ ≥ 3 and the other D.

## 5. The image pairs of the wide upper strip (issue #486)

Issue [#486](https://github.com/nmoinvaz/negative-mass/issues/486), 2026-11-29 on the coordinator's Mac, after #350's last recommended task 3: the one image pair that #350 counted in the wide upper strip
U0 = (−2.5, aL) × (ω/2, 3ω/2) and did not locate, at D = 5 (ℓ = 1), D = 6 (ℓ = 1, 2) and D = 10 (ℓ = 2), is located by Delves–Lyness in the whole box at M 32 and polished at M 64. Status: **numerical evidence**, double-double,
no bounds; an error bar is a spread over layouts, contours and Taylor orders. The crate, `ghost_dd.py` and `ghost_dd.sh` are #350's, unchanged.

- **Scripts** (`notes/wormhole_next/`). `ghost_dd_pairs.py` (driver: `--locate` Delves–Lyness in a box with the checks P1–P8, planted pairs, `--mutate=`; `--refine` the M 64 chain H1–H4; `--period`), `ghost_dd_pairs_lib.sh` (queue helpers),
  `ghost_dd_pairs_poles.py`, queues `ghost_dd_pairs_dev0.sh` … `_dev8.sh` (development) and `ghost_dd_pairs_run1.sh` … `_run5.sh` (runs of record), `ghost_dd_pairs_table.py` (the criteria; output `ghost_dd_pairs_output.txt`; exits 1 on a FAIL).
- **Raw.** [`negative-mass-raw/I486-mac`](https://github.com/nmoinvaz/negative-mass-raw/tree/main/I486-mac): the README (method, the declared checks and bars, the computed effect of every mutation, each queue's declaration before its run and its result after),
  `logs/`, `counts/` (evaluation caches, `pairs.jsonl`, `refine.jsonl`, `polish.jsonl`), the graph script and `wide_strip_zeros.svg`.
- **Environment.** As in §1 and #350's README: CLD pin 794247c8, M 32 states `modecount_state_D{5,6,10}.0000_M32` (the D = 5 one new, CLD's resampling of `down_D5.0000`), M 64 states `m64_D5.0000`, `m64_D6.0000`, `modecount_state_D10.0000_M64`; M 48 not used (#485).

### 5.1 Result

Each pair is located at M 32 (one Delves–Lyness run on the whole wide box, a planted pair found to the bit beside the real zeros first) and polished at M 64. The zero shown is the member below the line Im λ = ω; its image is conj(z) + 2iω.

| D | ℓ | zero z at M 64 | image Im at M 64 | Re z vs μ₀ | z at M 32 moved by | zeros on the line (#350) |
|---|---|---|---|---|---|---|
| 5 | 1 | −0.6975336918325 + 1.5775863082412 i | 2.3229516156092 | 0.2545 left | 9.0e-8, 1.3e-7 | −1.0095223058, −1.9283364990 |
| 6 | 1 | −0.8438356623930 + 1.2769862379828 i | 2.8986046172142 | 0.3386 left | 8.7e-11, 1.6e-10 | −1.0023984724, −1.9541094601 |
| 6 | 2 | −1.5185874225310 + 1.6812159111900 i | 2.4943749440069 | 1.0134 left | 1.0e-10, 1.6e-10 | −2.0091659889 |
| 10 | 2 | −1.8958808635935 + 1.5066584195641 i | 3.4778624999725 | 1.2198 left | 3.7e-15, 3.0e-15 | −1.9999913965 |

The wide counts are accounted, line zeros + 2 × pairs, at both layouts: N = 4, 4, 3, 3 at M 64 (#350's stored counts), and at M 32 N = 4 (D = 6, ℓ = 1), 3 (D = 6, ℓ = 2), 3 (D = 10, ℓ = 2), each with the line zeros of #350
recovered to 1.3e-11 or better (D = 5: 5.4e-9, from the M 32 background's Δ) and the image offset at 8e-12 or less; D = 5 ℓ = 1 at M 32 only at Taylor order kt = 60 (§5.2).

Checks (README §5; each has a computed mutation that fires, README §6): the planted control at every box (N + 2, both planted zeros to the bit); P1 to P7 at M 32; at M 64 the M 32 zero moved by at most the bar (1e-9 at D = 6, 10; 1e-6 at D = 5), a box
of half-width 0.02 around each polished zero holds N = 1 and its own Delves–Lyness zero equals the polish to the bit (H2), the image relation holds to 9e-16 (H3), and kt = 60 moves the zero by 0.0 (H4).
The table `ghost_dd_pairs_output.txt`: 86 PASS, 7 FAIL (all failing rows are the D = 5, ℓ = 1 box at M 32 and kt = 36, §5.2).

### 5.2 The D = 5, ℓ = 1 box at M 32 and kt = 36 holds one zero more

The wide box at M 32 and CLD's production Taylor order kt = 36 holds 5 zeros, not 4: the two line zeros, the pair above and one unpaired zero, −1.548422915828 + 1.993254752359 i, 0.043 above the line and 0.053 from the candidate pole
−1.579501 + iω (its image conj(z) + 2iω has no zero). The checks P2, P5, P7 and A1 fail there and stand failed. A box of half-width 0.1 around the pole has N = 1 at M 32, kt 36 (the same zero to 5e-13), **N = 0 at M 32, kt 60** and **N = 0 at M 64, kt 36**;
the series orders do not move it (change 2.8e-12); Newton from it at M 64 does not converge. At kt = 60 the whole box at M 32 has N = 4 = 2 + 2 × 1 and the pair equals the kt = 36 pair to the bit (a planted pair found as well). So it is a Taylor-order
artifact of the M 32 layout, at a zero–pole dipole, where a smooth change of ln|det| of the size of #350's kt = 36 constraint error (§2.5) can create a zero. Not tested: whether #350's extra zeros of the M 48 layout at D = 6 and 10 (§2.4) are the same artifact
(the cheap test is the box around them at kt = 60; #485).

### 5.3 Least damped, closed

The "open" entries of the §2.3 table are located (the pair is the less damped member against the line zero of the same row in every case):

| D | ℓ = 1 | ℓ = 2 |
|---|---|---|
| 5 | −0.69753 ± 1.57759 i (the pair), accounted: 0.2545 left of μ₀ = −0.44304 | −1.25032 ± 0.78463 i, accounted |
| 6 | −0.84384 ± 1.27699 i (the pair): 0.3386 left of μ₀ = −0.50522 | −1.51859 ± 1.68122 i (the pair): 1.0134 left |
| 10 | −0.99980 + iω (a line zero; the B0 pair is −1.0654), accounted: 0.3237 left of μ₀ = −0.67612 | −1.89588 ± 1.50666 i (the pair): 1.2198 left |

So at D = 5, 6, 10 every ℓ = 1, 2 zero in one period (|Im λ| < 3ω/2) with −2.5 < Re λ < aL is located, and the least damped lies at least 0.25 left of μ₀ (D = 4: 0.0061, §2.3).

### 5.4 What this does not show

- D = 5, ℓ = 1 at kt = 36 and M 32 is not accounted (§5.2); the accounting at M 64 and at kt = 60 is. The M 48 layout is not used here (#485), nor ℓ ≥ 3 and D > 10 (#487).
- The line zeros are #350's values, recovered here, not independent ones. The independent check of #350's solver is #365 (not read).
- Zeros left of −2.5 (more damped than everything above), Re λ > aL except at D = 4 and the other parity sector are as in §3. An error bar is a spread, not a bound.
- The unpaired zero is explained by the kt order only to the extent of the box tests above; the mechanism (the pole's residue) was not computed.

### 5.5 Proposed text (applied by the coordinator's review of #486)

**`wormhole_next.md` §2.6, third bullet**, replace "Not done: ℓ ≥ 3, other D, and the one unlocated image pair … at M 32 and M 64." by:

> The image pairs left of μ₀ − 0.08 in the wide upper strip are located (`ghost_dd.md` §5, issue #486; Delves–Lyness at M 32, Newton at M 64): ℓ = 1, D = 5: −0.69753 ± 1.57759 i; ℓ = 1, D = 6: −0.84384 ± 1.27699 i;
> ℓ = 2, D = 6: −1.51859 ± 1.68122 i; ℓ = 2, D = 10: −1.89588 ± 1.50666 i, each 0.25 or more left of μ₀, so at D = 5, 6, 10 the least damped ℓ = 1, 2 zero with Re λ < aL in one period is located
> (**numerical evidence**, double-double). Not done: ℓ ≥ 3, D > 10 and other D. At D = 5 (ℓ = 1) the M 32 layout at Taylor order 36 holds one unpaired zero near a candidate pole that is absent at kt = 60 and at M 64; the wide-strip counts at D = 6 and 10
> differ at CLD's M 48 layout from M 32 and M 64 (cause open, #485).

## 6. The M 48 layout: the D = 4 background and the wide counts at D = 6, 10 (issue #485)

Issue [#485](https://github.com/nmoinvaz/negative-mass/issues/485), 2026-11-29 and 30 on the coordinator's Mac, after #350's recommended tasks 1 and 2: why CLD's M 48 layout differs in §2.1 (D = 4: μ₀ misses §1.3 by −3.3e-8,
the zeros sit 7e-8 to 2e-7 from M 64's) and in §2.4 (D = 6, 10: the wide U0 counts are 6, 5 and 3, 4 against 4, 3 and 2, 3 at M 32 and M 64). Status: **numerical evidence**, double-double. The crate, `ghost_dd.py` and `ghost_dd.sh` are
#350's, unchanged; the box location script is #486's `ghost_dd_pairs.py` (byte copy `ghost_dd_m48_locate.py`, not run for a result).

- **Scripts** (`notes/wormhole_next/`). `ghost_dd_m48.py` (rebuild of a background at another M by CLD's `setup`, written to the raw folder, compared with a native state), `ghost_dd_m48_plan.py` (the Taylor segment plan:
  `--sens`, `--swap`), `ghost_dd_m48_lib.sh`, queues `ghost_dd_m48_dev0.sh` … `_dev6.sh` (development) and `ghost_dd_m48_run1.sh` … `_run6.sh` (runs of record), `ghost_dd_m48_table.py` (the checks, exit 1 on a FAIL;
  output `ghost_dd_m48_output.txt`; run it as `cd notes/wormhole_next && python3 ghost_dd_m48_table.py` with the raw clone beside the checkout, `--mutate=cr_m64|refshift|kt35` for the mutations).
- **Raw.** [`negative-mass-raw/I485-mac`](https://github.com/nmoinvaz/negative-mass-raw/tree/main/I485-mac): README (the declared checks, bars, predictions and the computed effect of every mutation, before the runs of record), `logs/`,
  `counts/` (evaluation caches), `states/` (the rebuilt backgrounds: nothing is written in CLD's data), `results/`, the graph script and `plan_sensitivity.svg`.
- **Environment.** As in §1: CLD pin 794247c8 read-only, crate rebuilt in this checkout (digests in each log's `-- env:` line; the build reproduces #350's ln|det| at (1.0, 0) to 1e-12), Python 3.13.15, Apple M5, two processes at nice 10.

### 6.1 D = 4: the M 48 background is the M 48 solution; the miss is the truncation in M

The M 48 state rebuilt by `setup(M=48)` from the M 64 state and, independently, from the M 80 state equals CLD's native `lowDn_D4.0000_M48` to 3.2e-26 and 1.5e-26 (max |z − z_native|; Δ identical, same nodes, |F| < 6e-30). Nothing was wrong
with that state. On it the declared checks come out as predicted, and fail:

| quantity | rebuilt M 48 | M 64 | M 80 | M 48 − M 80 over M 64 − M 80 |
|---|---|---|---|---|
| Δ | 3.445452661587 | 3.445452404078 | 3.445452402241 | 141 |
| μ₀ | −0.3651202704690 (−3.33e-8 from §1.3) | −0.3651202372007 | −0.3651202369891 | 158 |
| ℓ = 1 pair (U0) −0.37127 + 1.41470 i | moved 1.84e-7 | | | 141 |
| ℓ = 1 pair (wide B0) −2.39803 + 0.44542 i | moved 7.2e-8 | | | no M 80 value |
| ℓ = 2 pair (wide B0) −0.64069 + 0.86358 i | moved 1.55e-7 | | | 150 |
| ℓ = 2 line zero −2.11594 + iω | moved 1.36e-7 | | | 141 |

Acceptance (a) (μ₀ within 1e-9 of §1.3) and (b) (every zero within 1e-9 of M 64's) are **not met**: the rebuilt state gives the native state's μ₀ and zeros to the last printed digit (CR: 0.0). The cause: every quantity converges
geometrically in M with a ratio of 141 to 158 per 16 modes (K1; the bar [50, 500] was set after reading #350's numbers, so K1 restates them with the rebuilt state), and the blind M 32 background follows the same law: |Δ(32) − Δ(80)| = 3.85e-5
(declared range [1e-5, 1e-4]), |μ₀(32) − μ₀(80)| = 5.45e-6 ([1.5e-6, 1.5e-5]). M 48 is under-resolved at D = 4 by 2.6e-7 in Δ; M 64 differs from M 80 by 1.8e-9 in Δ and 2.1e-10 in μ₀ (the §1.3 value is M 64's, 1.3e-15 from it).

### 6.2 D = 6, 10: not the state; the kt = 36 determinant follows the Taylor segment plan

The M 48 states rebuilt from M 64 and from M 32 equal the native ones to 1.3e-21 or better at D = 6 and 10 (Δ identical). The count of the rebuilt D = 10, ℓ = 1 box at kt 36 is nevertheless 2, not #350's 3 (my prediction that
it reproduces #350's counts failed, as at D = 6: 4, not 6), and its determinants differ from #350's at every shared point of the box by up to 2.46 in ln|det| and 3.1 rad. What differs is the Taylor segment plan that CLD's `setup`
computes (`Solver.plan(zh, zl, 1e-32, 0.05)`): native steps per block [2 2 2 2 3 4 4 5 6], rebuilt [2 2 2 3 3 4 5 5 6], segment points moved by up to 2.7e-3. Development results (`ghost_dd_m48_plan.py`):

- re-planning the same state repeats the plan; a relative perturbation of the state's low parts by 1e-30 already changes it (total steps 30 → 31), by 1e-26 → 35 or 36, 1e-24 → 41, 1e-22 → 47, 1e-20 → 51 or 52 (`plan_sensitivity.svg`, left): the plan follows
  the noise floor of the stored state, the tolerance 1e-32 being double-double's rounding level. CLD's `plan_floor.py` (#945) asks the same question of the background's residual floor (read the docstring only).
- the native plan set on the rebuilt state reproduces the native ln|det| and phase **to 0.0** at kt 36 at two points (the rebuilt state's own plan differs by 0.80 and 2.46); at kt 60 the two plans agree to 0.0 and 2.3e-13.
- over the 105 shared points of the D = 10, ℓ = 1 box, the native and the rebuilt determinant differ by 2.46 at most (median 0.92) at kt 36 and by 1.4e-12 at most (median 4.6e-13) at kt 60 (`plan_sensitivity.svg`, right).

So at kt 36 the determinant, and the winding count of a box, depend on the plan, i.e. on the last bits of the state; at kt 60 they do not. Wide U0 counts (all with a planted pair counted +2, same path; N from the box's winding):

| D, ℓ | #350 native M 48, kt 36 (plan A) | rebuilt M 48, kt 36 | native M 48, kt 60 | rebuilt M 48, kt 60 | M 32 kt 36 / kt 60 | M 64 kt 36 |
|---|---|---|---|---|---|---|
| 10, 1 | **3** | 2 (route a), 2 (route b) | 2 | 2 | 2 / 2 | 2 |
| 10, 2 | **4** | not run | 3 | 3 | 3 / 3 | 3 |
| 6, 1 | **6** | 4 | 4 | 4 | 4 / 4 | 4 |
| 6, 2 | **5** | not run | 3 | 3 | 3 / not run | 3 |

Acceptance (c): the wide counts of the M 48 states, native and rebuilt, equal M 32's and M 64's at kt 60 at D = 6 and 10 for ℓ = 1, 2 (eight counts, each with its planted pair counted +2; table: 47 PASS, 7 FAIL, 1 n/a, `ghost_dd_m48_output.txt`; the seven FAIL rows are the declared C1R and four ZR of §6.1 and the two W2 of this section); the extra zeros of §2.4 are not a property of the M 48 layout but of kt = 36 on one realization of the plan.
The same holds for #486's D = 5, ℓ = 1 box at M 32 (§5.2): the M 32 background rebuilt from the M 64 state (equal to #486's M 32 state to 1.5e-25, another plan) counts 4 at kt 36, not 5.

### 6.3 What these results do not show

- The extra zeros were not located (L1 was not run): that they are artifacts rests on the counts (3 → 2, 6 → 4 at kt 36 from one plan to another; the same state at kt 60 gives the reference) and on the plan swap, not on a zero at a place. Why a plan error makes a zero (a zero–pole dipole, as in §5.2) was not tested.
- M 64 at kt 60 was not counted, nor was M 32 at ℓ = 2, D = 6; the references are M 32 and M 64 at kt 36 (#350) and M 32 at kt 60 where listed. The smallest kt at which the determinant is plan-independent was not searched (kt 60 is: 1.4e-12).
- The plan effect was shown on states of D = 5, 6, 10 only; #350's other kt 36 counts (the narrow boxes, the D = 4 boxes) were not rerun at kt 60. #350's located zeros are unaffected to 5.6e-13 (the kt 60 polish, §2.3), and the narrow B0 counts agree at two layouts.
- D = 4 beyond M 80, ℓ ≥ 3, other D: as in §3. An error bar is a spread over states, plans and Taylor orders, never a bound.

### 6.4 Proposed text (applied by the coordinator's review of #485)

**`wormhole_next.md` §2.6, third bullet**, replace "The wide-strip counts at D = 6 and 10 differ at CLD's M 48 layout from M 32 and M 64." by:

> The wide-strip counts at D = 6 and 10 that differed at CLD's M 48 states are not a property of that layout: the same states rebuilt from M 64 equal the native ones to 1e-21, the Taylor segment plan of CLD's `setup` follows the state's last bits, the
> determinant at the production order kt = 36 follows the plan (ln|det| by up to 2.5, phase by 3 rad) and the counts with it, and at kt = 60 the native and the rebuilt M 48 states give M 32's and M 64's counts (`ghost_dd.md` §6, #485;
> **numerical evidence**). At D = 4 the M 48 background is the M 48 solution but under-resolved (Δ 2.6e-7 off M 64, μ₀ −3.3e-8 off §1.3, a geometric law in M with ratio about 150 per 16 modes): use M ≥ 64.

**Recommended for CLD** (not applied): a determinant at kt ≥ 60 for counts, or a plan that does not depend on the state's last bits.

## Coordinator's review

Accepted (#350's closing review). The proposed text was applied with two changes: the ℓ = 0 control is stated per layout
(at D = 4 the M 48 background misses by 3.3e-8), and only the float64 sub-bullet of §2.6 was replaced.
