# The floor of p*ₕ split into the data's rounding and the evolution's (#330)

The float64 threshold of the Ellis wormhole, family S, sits off the binary128 one of its own inputs
([extended_bisect.md](extended_bisect.md), #227). This note splits that offset into the part made while computing the
initial data and the part made while evolving them.

## Design (2026-12-25, written before any run of record)

Script: `floor_split.py`. It imports `extended_bisect.py` (below `eb`), `dn.py` and `threshold.py` unchanged. Raw
output: `negative-mass-raw/I330-rpi5`. aarch64 Linux only, where `np.longdouble` is binary128. Python 3.14.10, numpy
2.5.4, numba 0.68.1, scipy 1.18.1.

### The four combinations of arithmetic

| name | data arithmetic | evolution arithmetic | what it is |
|---|---|---|---|
| qq | binary128 | binary128 | variant F of #227, the reference p*_F (record) |
| dd | float64 | float64 | the float64 run of record, p*_dd (record) |
| dq | float64 | binary128 | the data's rounding alone |
| qd | binary128, rounded once | float64 | the evolution's rounding (plus one rounding of each data value) |

All four read the same static solution, `dn.ellis_dense` (SciPy DOP853 in float64), so its own error is common to all
and is not part of any offset here.

### Cast points, by function

- **qq.** `eb.rays_ld(dense=True)`: the values of `dn.ellis_dense` are cast to binary128 once; the pulses
  (`eb.pulse_ld`) and the RK4 solve of the constraint on the two initial rays are in binary128. `eb.sweep(d, Jcap, LD)`
  evolves in binary128. Run through `eb.Runner`.
- **dd.** `dn.ellis_rays` (`dn._pulse`, `phi_s`, `phi_val` and the RK4 loop, all float64) and `dn.evolve` (numba,
  float64), as `threshold.point` calls them, on N = round(X/h) nodes.
- **dq.** The data are `dn.ellis_rays` with p a float64, exactly dd's. The cast is in `eb.sweep`:
  `d.Sp.astype(LD)` and `d.Sm.astype(LD)`, an exact widening. The evolution is binary128.
- **qd.** The data are `eb.rays_ld(dense=True)` in binary128. The cast is one `astype(np.float64)` of `Sp` and `Sm`
  after the constraint solve. The evolution is `dn.evolve` with dd's grid N and events (`threshold.CRIT`).

"The data's rounding" is therefore everything float64 does in `dn.ellis_rays` that `eb.rays_ld` does in binary128: the
grid coordinates, the pulses and the RK4 recurrence, and the RK4 midpoints at which the static solution is read
(`nodes + 0.5 h` against `(2i + 1) h/2`, which can differ by one ulp).

### What is reused

No float64 or binary128 threshold is recomputed for the comparison. From raw `I227-rpi5`:

- p*_F: `runs/F/bisect.json` (D = 4), `runs/D5F`, `runs/D6F`;
- p*_dd,k: `runs/f64` (k = 0..15), `runs/f64_D5` and `runs/f64_D6` (k = 0..7), tolerance 1e-16, X = 34, 18, 15;
- the brackets `eb.bracket_k(k)`.

| D | h | K | mean of p*_dd,k − p*_F | rms | sd |
|---|---|---|---|---|---|
| 4 | 0.02 | 16 | +1.703e-14 | 1.854e-14 | 7.6e-15 |
| 5 | 0.0070710678118654745 | 8 | −2.024e-13 | 2.067e-13 | 4.5e-14 |
| 6 | 0.005 | 8 | −9.689e-13 | 9.716e-13 | 7.7e-14 |

At D = 5 the record's k = 3 stopped "static through X" at width 2.7e-13. It stays in, as #227 quotes it.

### Offsets and acceptance

For each bracket k, `dq` and `qd` are bisected from `eb.bracket_k(k)` to hi − lo ≤ 1e-16 with float64 midpoints, so
they visit dd's amplitudes until their fates differ. Define

- d_k = p*_dq,k − p*_F (the data's offset),
- e_k = p*_qd,k − p*_F (the evolution's offset),
- m_k = p*_dd,k − p*_F (the measured offset, from the record).

**A (acceptance), at each D run:** |mean d + mean e − mean m| ≤ 0.3 |mean m|.

Reported with it, as numbers and not checks: rms, sd and median of each, and the standard error of the paired residual
d_k + e_k − m_k. These are spreads over brackets, not rigorous bounds. A result is *numerical evidence*.

**Diagnostic rq, D = 4, k = 0..7** (data rounded once, binary128 evolution): p*_rq,k − p*_F is the effect of the one
rounding that qd carries and dd does not. Reported, not a check.

### Controls, in this order

| id | control | pass |
|---|---|---|
| R | `python extended_bisect.py bisect --D=4 --h=0.02 --variant=F --lo=-0.01 --hi=0.01 --tol=1e-24 --out=DIR` | `lo` and `hi` equal to `I227-rpi5/runs/F/bisect.json` as strings |
| D1 | dq's data against dd's (N = round(X/h)), at each D | bit for bit on the common nodes |
| D2 | qd's data against `eb.rays_ld` rounded once, at each D | bit for bit; the count and size of the differences from dd's data are reported |
| Cd | `floor_split.py`'s float64 engine on dd's data | stored `lo`, `hi` bit for bit: k = 0, 1 at D = 4; k = 0 at D = 5, 6 |
| Cq | its binary128 engine on qq's data | D = 4: p* within 1e-16 of p*_F at k = 0, 1. D = 5, 6: fate and T at the stored ends of variant F equal the stored points |
| Ca | the analysis on a planted set: d = +1.0e-14, e = +0.8e-14, m = d + e; then m = 2 (d + e) | A passes on the first and fails on the second |

R runs before any new variant.

### The planted case, before the real split

qq with uniform relative noise of 2⁻⁵² on every node of the binary128 evolution (`eb.sweep(noise=2**-52)`), D = 4,
16 brackets `bracket_k(k)`, seed 100000 (k + 1) plus the run's index.

**P1:** rms over k of (p*_plant,k − p*_F) is within a factor 3 of 1.85e-14, so in [6.2e-15, 5.6e-14].

The measured 1.854e-14 is mostly a mean (1.70e-14) with sd 7.6e-15. Zero-mean noise is not expected to make a mean.
The planted mean and sd are reported beside the rms. A dev run of #329 at D = 4 found 1.33e-14 for this noise through
a different estimator (the stall projection), so P1 is not blind.

If R, D1, D2, Cd, Cq, Ca or P1 fails, no split is reported until the cause is known. No bar changes.

### Mutations (`--mutate=`), with the effects computed now

| name | what it does | expected effect | fires |
|---|---|---|---|
| `data_b128` | dq's data computed in binary128 and never rounded (the cast moved past the data) | dq becomes qq: \|d_0\| ≤ 1e-16 | D1 |
| `data_f64` | qd's data computed in float64 (the cast moved before the data) | qd becomes dd: p*_qd,0 and p*_qd,1 equal the stored p*_dd bit for bit | D2 |
| `noise_2m48` | plant noise 2⁻⁴⁸, K = 4 | response linear in the noise, so rms about 16 times the 2⁻⁵² rms; from #329's 1.33e-14, about 2.1e-13 > 5.6e-14 | P1 |
| `noise_off` | plant noise 0, K = 2 | \|p*_plant,k − p*_F\| ≤ 1e-16, so rms < 6.2e-15 | P1 |
| `drop_data` | the analysis omits d | on the planted set \|0.8 − 1.8\| / 1.8 = 0.56 > 0.3 | A on the planted set |
| `evol_sign` | the analysis negates e | on the planted set \|1.0 − 0.8 − 1.8\| / 1.8 = 0.89 > 0.3 | A on the planted set |

The two analysis mutations are also shown on the real numbers, with no prediction.

### Which D, and the cost

From the stored points of #227: the runs a tolerance of 1e-16 needs take 256 s per bracket at D = 4, about 36 s per
run near the threshold at D = 5 and 50 s at D = 6. float64 bisections take 25 to 90 s.

| D | binary128 bisections | projected process time |
|---|---|---|
| 4 | dq 16, plant 16, rq 8, controls and mutations about 13 | 3.9 h |
| 5 | dq 8 | 2.7 h |
| 6 | dq 8 | 3.5 h |

About 10 h of process time, 5 h at two processes, under the 24 h limit. So D = 4, 5 and 6 are all planned. D = 4 is the
pilot: dq k = 0 and plant k = 0 are timed, the projection is posted again, and D = 5 and 6 are dropped if it passes
24 h.

## Diagnostic U (declared 2026-12-25, after the D = 4 result and before its own runs)

At D = 4 the parts do not add: d + e = −5.2e-15 against m = +1.70e-14, so A fails. The float64 evolution moves p* by
m − d = +2.2e-14 on dd's data and by e = −3.5e-16 on the rounded binary128 data. U asks whether that shift is set by the
last bits of the data. It is not part of the acceptance, and no bar changes.

**Runs, D = 4.** The data are qd's (binary128, rounded once) with r and φ at every node moved by one ulp, up or down, by
a random pattern that depends on a seed and not on p. Node 0 is not moved. Both rays get the same pattern in magnitude,
so the data stay mirror-symmetric bit for bit. Seeds s = 1..4:

- `u64`: float64 evolution, k = 0..7;
- `u128`: binary128 evolution of the same perturbed data, k = 0 only.

**Quantity.** u_s = mean_k p*_u64,s,k − p*_u128,s: the float64 evolution's shift on data set s.

**Reading, written before the runs.** s_w is the pooled sd of p*_u64 within a seed and se = s_w/√8. If
max u_s − min u_s > 4 se, the shift depends on the data's bits. "The evolution's share" is then not a property of the
evolution alone, and d and e need not add. Otherwise this is not supported and the cause stays open. The prediction is
that it is supported. A second prediction: |p*_u128,s − p*_F| ≤ 1e-14 for every s, the direct effect of a one-ulp
change of the data.

| id | control | pass |
|---|---|---|
| U0 | seed 0 (no perturbation) | the data equal qd's bit for bit |
| U1 | seeds 1..4 | every nonzero value past node 0 moved by exactly one ulp, mirror symmetry bit for bit |
| U2 | the reading on planted sets: four equal shifts, then one shift raised by 2e-14 | "no" on the first, "yes" on the second |

`--mutate=unmirrored` gives the two rays independent patterns: the mirror test of U1 then fails at about half of the
values, so U1 fires.

**U, result** (`floor_split.py ulp`; *numerical evidence*). U0, U1 and U2 pass, and `unmirrored` fires U1. The shifts
are u_s = +2.8e-15, +6.0e-15, −9.0e-15, +9.2e-15: spread 1.82e-14 against 4 se = 8.4e-15, so **the float64 shift
depends on the data's bits**. The binary128 threshold of the same data sets moves by at most 1.1e-16.

## Diagnostic V (declared 2026-12-25, after U and before its own runs)

dd's own shift, m − d = +2.2e-14, lies above the four shifts of U and the unperturbed one (−3.6e-16 over k = 0..15).
It could be one more draw of the bit-to-bit spread, or a bias that data built in float64 carry. V is U with dd's data
(`dn.ellis_rays`) as the base: seeds 1..4, `v64` k = 0..7, `v128` k = 0, v_s = mean_k p*_v64,s,k − p*_v128,s. Not
part of the acceptance.

**Reading, written before the runs.** Let u_0 = mean_k p*_qd,k − p*_rq,0 over k = 0..7. If every v_s exceeds every one
of u_0..u_4, data built in float64 carry a bias of their own. (If all nine came from one distribution, the chance of
this is 1 in 126.) Otherwise a bias is not shown. The prediction is that it is not shown.

U1 is run on V's four data sets as well. Planted (U3): v = u + 2.5e-14 must read yes, and v = u's own values must read
no.

**V, result** (*numerical evidence*). U1 and U3 pass. v_s = −7.0e-15, +8.4e-15, +7.9e-15, +9.7e-15, against
max u = +9.2e-15: **a bias of float64-built data is not shown**, as predicted. Moved by one ulp, dd's own data lose the
+2.05e-14 (k = 0..7) of the unmoved set, which stays the largest of the ten data sets. Whether that is a chance draw, or
comes from exact relations of the float64 recurrence that a one-ulp move destroys, is not decided. Their binary128
thresholds lie −4.6e-15 to −5.1e-15 from p*_F, as d does.

## Results (2026-12-25)

All numbers here are in [floor_split_output.txt](floor_split_output.txt). Spreads and standard errors are over
brackets, not rigorous bounds.

**Answer** (*numerical evidence*). The data's rounding is small and steady: |d| is 28 %, 5 % and 7 % of |m| at
D = 4, 5, 6, with sd at most 1e-16 over brackets, and its sign is opposite to m at D = 4 and 6. The rest is made in the
float64 evolution, and it is not a number belonging to the evolution alone: it depends on the data's bits. So the
acceptance fails at D = 4 and D = 6, and no two-part split holds there.

| D | K | mean m | mean d | mean e | \|d + e − m\| / \|m\| | A |
|---|---|---|---|---|---|---|
| 4 | 16 | +1.703e-14 | −4.80e-15 | −3.5e-16 | 1.303 ± 0.12 | **fails** |
| 5 | 8 | −2.024e-13 | −1.049e-14 | −2.479e-13 | 0.277 ± 0.085 | passes |
| 6 | 8 | −9.689e-13 | +6.74e-14 | −2.522e-12 | 1.534 ± 0.04 | **fails** |

The ± is the standard error of the paired residual divided by |mean m|.

**The D = 5 pass does not show that d and e add.** A also passes there with d left out (0.225), and the bar is within
one standard error of the ratio. It says only that the float64 evolution shifts the two data sets by similar amounts.

**The float64 shift of two data sets.** The residual d + e − m is e − (m − d): the difference between what the float64
evolution does to the rounded binary128 data (e) and to dd's data (m − d).

| D | on dd's data, m − d | on rounded binary128 data, e | difference in standard errors |
|---|---|---|---|
| 4 | +2.18e-14 | −3.5e-16 | 11 |
| 5 | −1.92e-13 | −2.48e-13 | 3.3 |
| 6 | −1.04e-12 | −2.52e-12 | 41 |

The two data sets differ in about a third of their values, by at most 4.4e-15 relative (D2). At D = 4 one-ulp moves of
the data alone spread the shift over 1.8e-14 (diagnostic U). No one-ulp ensemble was run at D = 5 or 6.

**Controls and planted case.** R reproduces the stored binary128 bracket at D = 4 digit for digit (77 runs). D1, D2,
Cd, Cq and Ca pass at every D. P1 passes: 2⁻⁵² noise gives rms 9.70e-15 over 16 brackets, inside [6.2e-15, 5.6e-14].
It reproduces the scatter (sd 9.6e-15 against 7.6e-15), not the mean (+2.7e-15 against +1.70e-14). The rounding that qd
carries and dd does not is negligible in binary128 (rq: rms 2.5e-17).

**Mutations.** Every one fired as declared.

| mutation | result |
|---|---|
| `data_b128` | d_0 = −3.0e-17; D1 fails 4 of 4 |
| `data_f64` | p*_qd,0 and p*_qd,1 equal the stored float64 brackets; D2 fails 2 of 2 |
| `noise_2m48` | rms 1.21e-13, P1 fails (16 times the 2⁻⁵² rms would be 1.55e-13) |
| `noise_off` | rms 2.2e-17, P1 fails |
| `drop_data` | A fails on the planted set (0.556). Real data: 1.021, 0.225 (passes), 1.603 at D = 4, 5, 6 |
| `evol_sign` | A fails on the planted set (0.889). Real data: 1.261, 2.173, 3.673 |
| `unmirrored` | U1 fails 8 of 8 |

**What this means for the floor.** Computing the data in binary128 and rounding once does not remove the float64
offset. |e| is smaller than |m| at D = 4 and larger at D = 5 and 6.

**Run it,** from `notes/wormhole_evolution`, on aarch64 Linux with the raw repository beside the checkout:

```
python floor_split.py analyze   # exit 1: A fails at D = 4 and 6, 33 of 35 checks pass
python floor_split.py ulp       # exit 0: diagnostics U and V, 13 of 13 checks pass
```

`bisect` runs one job; the job lists are in raw `I330-rpi5/lists/`. Cost: 129 jobs, 12.7 h of process time, 6.6 h at
two processes. No bisection stopped before its tolerance. The first tries of the float64 and binary128 engine controls
crashed on a missing output folder, were fixed (977320c) and were run again.

## Coordinator's review (#330)

Lighter review: the declared check once and one mutation, plus an independent reading of the acceptance table. The
script, its output and the raw files are unchanged.

| step | where | result |
|---|---|---|
| `floor_split.py analyze` | rpi5, the one aarch64 Linux machine (binary128 `longdouble`). Fresh worktree at fb02142; raw taken from `dfd6d57a5` with `git archive` | exit 1, 33 of 35; output equal to `floor_split_output.txt` line for line (98 lines) |
| `analyze --mutate=drop_data` | same | the planted control fails at 0.556, as declared; every line is in the record |
| independent reading of m, d, e and A | Mac, `ind330.py`: exact decimals from the stored `lo`, `hi` and `pstar` strings, with no numpy and no code from `floor_split.py` | ratios 1.303, 0.277 and 1.534 at D = 4, 5, 6; means equal to the table's to four digits |
| engine on a machine without binary128 | Mac (52-bit `longdouble`) | refuses and exits 1 |

The rpi5 rerun used the machine that made the runs. It shows that the committed script and raw files give the
committed output, not that another machine agrees. The independent reading shares only the JSON files and the issue's
definitions of m, d and e with the script.

**Verdict.** A fails at D = 4 and 6 as reported, and no bar was moved. m − d is the float64 evolution's shift on the
float64 run's own data, so m = d + e would hold by construction if e were taken on that data. The issue's e is taken on
the binary128 data rounded once. The failure therefore measures how the float64 evolution's shift depends on the
data's last bits, and that is the result (numerical evidence). Paper V's D = 6 figure of 10⁻¹² is left as is until the
spread over data sets is measured.

Commands: raw `I330-rpi5/mac_review/run_review.sh`.
