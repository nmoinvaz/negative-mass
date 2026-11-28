# Non-spherical ghost modes, l = 1 and 2: what float64 reaches

Issue [#36](https://github.com/nmoinvaz/negative-mass/issues/36), run on 2026-11-28 on the coordinator's Mac, read-only on
choptuik-large-d (CLD) as in [`wormhole_next.md`](../wormhole_next.md) §1.3 and §6. Status of every result below:
**numerical evidence**, float64, at D = 4, 5, 6 only.

**Answer.** The l = 0 control (1e-9) is **met at D = 4 and not met at D = 5 and 6**, so the l ≥ 1 numbers are not
established to the control's accuracy. Within the region the f64 code can count, no l = 1 or 2 mode lies right of the l = 0
rate: at D = 5 and 6 (l = 1, 2) the count is 0 in the box B0 with its left edge 0.08 left of μ₀, and on the real axis down
to −1.7 … −2.4 there is no zero. At D = 4 the same count depends on the harmonic truncation, so the verdict there is **not
resolved**. The slowest l ≥ 1 rates themselves are not located: only brackets exist (D = 4: l = 1 Re ∈ (−2.0, −1.2), l = 2 a pair
in Re ∈ (−0.65, −0.445) and another in (−2.0, −1.2)). Nothing is said about |Im λ| > ω/2 or Re λ > 0.08. The double-double
port (coordinator's follow-up) is needed for the rest.

- **Scripts.** `ghost_l1_export.py` (CLD's interpreter, writes the background tables), `ghost_l1.py` (the solver),
  `ghost_l1_check.py` (checks and mutations), `ghost_l1.sh A…G` (queues), `ghost_l1_table.py` (criteria and verdict; output
  `ghost_l1_output.txt`, its three mutations in `ghost_l1_output_mutations.txt`). Run the table as `cd notes/wormhole_next &&
  python3 ghost_l1_table.py` with the raw clone beside the checkout (`--raw=DIR` otherwise). It exits 0 when every criterion
  but C1 passes.
- **Raw.** [`negative-mass-raw/I36-mac`](https://github.com/nmoinvaz/negative-mass-raw/tree/main/I36-mac): the README holds
  the method, criteria, amendments A1–A3, mutations and the development runs, written before the runs of record; `logs/`,
  `counts/`, `bg/`.
- **Environment.** CLD at 82e991a0 at the start (the jobs log the commit they ran on; CLD moved to 293c23fc during the work),
  `hp/` clean, kernel sha1 3b1a9a22 for the exports. Python 3.14.7, numpy 2.5.4, scipy 1.18.1.

## 1. What was computed

A second massless scalar ψ ∝ e^{λτ} q(τ, x) Y_l on the fixed background obeys CLD's test-field equations plus
−(L/2) c a² q in the p and m equations, L = l(l + n − 1), with x q_x = p + m and T q + (p + m) = c (p − m)/x
(README §2). That is a first-order system of dimension 2M in (q, p + m). Its determinant [Y_c | Y_h] at x = 0.5 vanishes at the
growth rates. The code is not CLD's kernel, which has no l term; it uses CLD's background states, series and τ-matrix, and
CLD's winding-count machinery (`modecount_wind.count`), read-only. The equations at l = 0 are CLD's; for l ≥ 1 there is no
independent code.

**Checks (each with a mutation that fires).** The flat static solution ψ = r^l solves the system to 4e-16 (n = 2, 3, 8,
l = 0…3; dropping L: 9.3). CLD's exact boost solves it at l = 0 to 4.6e-9 (D = 4), 3.5e-10, 4.1e-10, against a finite
difference limit of 1e-8 (T → −T: 42). The Frobenius starts satisfy their leading order to 1e-11 and agree with six more terms
to 1e-12 (K = 48; centre exponent l + 1: residual 4 to 6). The pole structure is CLD's: the determinant has simple poles at the
horizon poles (winding −1 around two of them at D = 4).

## 2. Results

**The control, l = 0** (kf = 21, K = 48, xm = 0.45, 0.5, 0.55; against §1.3):

| D | state (M) | differences from §1.3 | E(D) | bar 1e-9 |
|---|---|---|---|---|
| 4 | lowDn_D4.0000 (64) | +2.6e-10, −6.2e-10, −5.9e-10 | 8.8e-10 | **met** |
| 5 | down_D5.0000 (48) | +2.9e-9, +2.9e-9, +2.8e-9 | 2.9e-9 | **not met** |
| 6 | down_D6.0000 (48) | −1.5e-7, −1.6e-7, −1.6e-7 | 1.6e-7 | **not met** |

E(D) is the largest of the differences and of the spread over xm. It grows by a factor of about 50 per unit D. In the development
runs D = 8.25 and 10 were off by 1e-3 and D = 20.04 had no sign change (README §8). At D = 8.25 without the harmonic
restriction the smallest singular value of the matching matrix has slope 5e-6 per unit λ against a floor of 3e-11, so the zero
is located to 1e-5 at best: that is the float64 limit, and the reason for the double-double port.

**Real axis, l = 1 and 2** (sign of Re det at three xm; window = from −0.1 leftward while the signs agree):

| D | l = 1 | l = 2 |
|---|---|---|
| 4 | none in [−2.3, −0.1] | none in [−2.4, −0.1] |
| 5 | none in [−2.0, −0.1] | none in [−2.1, −0.1] |
| 6 | none in [−1.7, −0.1] | a sign change at −1.661, −1.675, −1.675 (xm 0.45, 0.5, 0.55: spread 0.014, fit residual 0.6–1), at the window's edge |

**Counts, box B0** = (aLL, aL) × (−ω/2, ω/2), aLL = μ₀ − 0.08 (aLL = −0.4451, −0.5230, −0.5852):

| | D = 4 | D = 5 | D = 6 |
|---|---|---|---|
| l = 0 (truth: λ = 0 and μ₀) | 2 | 2 | 2 |
| l = 1, kf = 21 (planted pair: +2) | 0 (2) | 0 (2) | 0 (2) |
| l = 2, kf = 21 (planted pair: +2) | 0 (2) | 0 (2) | 0 (2) |
| l = 1 / l = 2 at kf = 41 | **2 / 4** | 0 / 0 | 0 / 0 |
| l = 1 / l = 2 untruncated (all 64 harmonics; planted pair +2) | 0 / 0 (2, 2) | | |

Every edge is resolved. At D = 4 the counts at kf = 21 and without truncation are 0, and kf = 41 gives 2 and 4, so the kf = 41
zeros are artifacts of that truncation (the truncation is a Galerkin truncation of the matching, and its zeros are not monotone
in kf). By the rule declared before the runs, a count that changes with kf is withdrawn, so D = 4 is 'not resolved'.

**Brackets at D = 4** (kf = 21, B0 by left edge): l = 1: 2 zeros with aLL = −2.0, 0 with aLL = −1.2, −0.65, −0.4451; l = 2:
4, 2, 2, 0. So at l = 1 the pair with |Im| < ω/2 lies in Re ∈ (−2.0, −1.2); at l = 2 one pair lies in (−2.0, −1.2) and one in
(−0.65, −0.4451), against μ₀ = −0.365. These come from kf = 21 counts and carry the truncation caveat.

**Verdict on the conjecture** (l ≥ 1 decays faster than l = 0) by the declared rule (the l ≥ 1 B0 count is 0 at every
truncation run, the real axis has no sign change, the planted pairs and the l = 0 count pass, and the margin 0.08 exceeds
10 E(D)):

| D | l = 1 | l = 2 |
|---|---|---|
| 4 | not resolved (kf dependence) | not resolved (kf dependence) |
| 5 | confirmed in B0 and on the real axis to −2.0 | confirmed in B0 and on the real axis to −2.1 |
| 6 | confirmed in B0 and on the real axis to −1.7 | not resolved by the letter of the rule: its real-axis window holds the flip at about −1.67, left of aLL, so it does not contradict the conjecture |

"Confirmed" means: no zero with Re λ in (μ₀ − 0.08, 0.08) and |Im λ| < ω/2, and none on the real axis in the window. It does
not cover |Im λ| > ω/2, Re λ > 0.08, other D, or l ≥ 3.

## 3. What these results do not show

- **The rates.** No l = 1 or 2 rate is located. At D = 5 and 6 the answer is a bound (below μ₀ − 0.08); at D = 4 a bracket from
  truncation-dependent counts.
- **The rest of the plane.** U0, `full` and the line Im λ = ω are not used: at l = 0 the same code counts 2 in U0 (one expected:
  λ = iω, the constant ψ) and 6 in `full` (none expected), and near the exact boost zero the determinant has a noise region of
  radius about 0.1 in which secant iterations find zeros. At D = 4, l = 1, a zero near 0.16 + 0.81i at kf = 21 moves to 0.03, 0.08
  (kf = 31, 41) and 0.06 untruncated without converging; the circle of radius 0.15 about it has winding 1 at kf = 21 and 41. It is
  neither a result nor excluded; the double-double port should settle it.
- **Shared machinery.** The background, the counts' machinery and its pole formula are CLD's. The planted pair tests the
  winding code and the box, not the determinant.
- **Incidents.** The first start of `ghost_l1.sh A` failed C0 at D = 4 (series radius 0.06: boost points outside it, K = 30 not
  converged); fixed as amendment A1 with the limits unchanged, the logs kept as `*_attempt1`. I extended `ghost_l1.sh` while two
  of its queues were running, and the shells read the appended text: queue C's jobs ran in three copies for a while (identical
  results, interleaved logs `cntA2_*`, their evaluation caches shared); the extra copies and shells were stopped by PID.

## 4. Proposed text (not applied)

**`wormhole_next.md` §2.6, third bullet**, replace its last two sub-bullets by:

> - Done in float64 at D = 4, 5, 6 ([`ghost_l1.md`](wormhole_next/ghost_l1.md), issue #36), on CLD's background with the l term added
>   in new code (CLD's kernel has none). The l = 0 control to 10⁻⁹ is met at D = 4 only. At D = 5 and 6 no l = 1 or 2 mode with
>   |Im λ| < ω/2 has Re λ > μ₀ − 0.08, and the real axis has none down to about −2; at D = 4 the count depends on the
>   truncation, so the conjecture is not resolved there (**numerical evidence**). The rates are not located. The double-double port is
>   needed.

**§3 table, rank 4:** "what exists": `ghost_l1.py` (float64; a double-double port is the open step).

**`bh_to_wormhole.md` §6 item 2**, replace "and non-spherical ghost modes" by:

> and non-spherical ghost modes (float64 at D = 4, 5, 6: no l = 1 or 2 mode right of the l = 0 rate in |Im λ| < ω/2 at D = 5, 6;
> not resolved at D = 4; `wormhole_next/ghost_l1.md`).

## Coordinator's review (2026-11-28)

Reviewed on the Mac (raw `I36-mac-review`, 32836cbc), with criteria declared before any rerun:
- **Reruns.** `ghost_l1_table.py` reproduces `ghost_l1_output.txt` byte for byte, and its three mutations reproduce their
  stored key lines. The D = 4 control job reproduces its zero to the 12 printed digits.
- **Own parse.** `ind36.py` reads the nine control logs against `ghost_mu.jsonl` and every B0 count log. It gets the note's
  differences (control met at D = 4 only) and all 25 counts. Each mutation fires.
- **Applied.** The proposed text is in `wormhole_next.md` §2.6 and §3 and in `bh_to_wormhole.md` §6.
- **Follow-ups.** Recommended tasks 1 to 3 are #350, running. Task 4, an independent check of ℓ ≥ 1, is #365.
