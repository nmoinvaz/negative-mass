# Is e12's first-order mode roundoff, or a common offset of p*ₕ? (#340)

Code: [settled_mass_mode1.py](settled_mass_mode1.py), #318's LIFE relation reimplemented from its formula (nothing imported from `settled_mass_second.py`;
its printed numbers are parsed from [settled_mass_second_output.txt](settled_mass_second_output.txt) as check R318). The pairs of part 2 are made by
`settled_mass_rn.py --noise=0 --seed=0 member` (#285's no-op wrapper of #267's `member`), unchanged. Output of record:
[settled_mass_mode1_output.txt](settled_mass_mode1_output.txt) (`python3 settled_mass_mode1.py analyze --raw=<negative-mass-raw>/I340-mac --runs=<raw>/I340-mac/runs
--devref=<raw>/I340-mac/dev/runs_dev`, run from `notes/wormhole_evolution`; exit 1: 23 checks, 12 reported, **2 gating checks fail: S1 and P2**).
Raw output, with the method, criteria and mutations written before the runs of record: negative-mass-raw `I340-mac` (README stages 0 to 2; `runs/`, `dev/`,
`record/`, `scripts/`, `pstore/`). Figure: `I340-mac/mode1.svg`, drawn by `I340-mac/scripts/graph_mode1.py` from the same functions. Status words as in AGENTS.md:
every number below is *numerical evidence*. No sentence here says a result is new. Units: a = 1, 8πG = 1, D = 4, family G, B = 0.1, h = 0.005 unless stated.

## Answer

**e12's first-order mode, m1 = −4.5 % to −4.9 % in #318, is roundoff of the pair, not a common offset of p*ₕ.** Eight ulp-noise realizations of #285, each centred on its own bisected
p*ₕ, scatter in m1 by 0.0875 at δ = 1e-12, h = 0.005 (σ_D = 8.8e-14), and the Mac's −0.0446 and −0.0492 sit 0.5 sd from 0 (V12 met). On the Mac, ten other centres (shifts up to ±2e-13)
give a common offset of −0.010 ± 0.011, against −0.047 at the unshifted centre (OFF reads roundoff). Two of the declared gating checks fail, S1 and P2, because the roundoff scatter of m1
(0.03 to 0.09) is larger than the offsets they test; the relation m1 = D/δ itself is met where the data can resolve it (P2S: slope 0.856 ± 0.095 over 11 centres).

| acceptance (issue #340) | verdict | numbers |
|---|---|---|
| PL3: the planted first-order mode is recovered to 5 % | **met** | m1 = −0.14, −0.045, 0, +0.045, +0.14 at e12 recovered to ≤ 7e-4 (worst error 0.30 of the tolerance), scatter over 16 sub-step phases ≤ 0.0025; R318 reproduces #318's λ, m1(e11), m1(e12) to 5e-5 |
| S1: in `runs/` (h = 0.005, δ = 1e-12) the slope of m1 on D_k/δ is in [0.8, 1.2] | **not met (not resolved)** | −0.051 ± 0.868, intercept −0.097 ± 0.129 (nine realizations). The window holds with probability 0.21 if the true slope is 1 (0.09 if 0); PL4 shows the code passes a planted slope 1 |
| P2: at the four shifted centres, m1(s) − m1(0) is within 20 % of s/δ | **not met** | 0 of 4 at δ = 1e-12: off by 0.020, 0.039, 0.009, 0.093 against 0.002, 0.002, 0.008, 0.008; with the roundoff noise (P2n, reported) all four pass |
| P2S (mine): the slope over the 11 centres, δ = 1e-12 | **met** | +0.856 ± 0.095 (rms residual 0.032); at δ = 1e-11 +0.814 ± 0.070 (reported) |
| V12: e12's m1 within 2 sd of the `runs_self/` scatter | **met: roundoff** | |m1|/sd = 0.51, 0.56 (m1 −0.0446, −0.0492; sd₈ 0.0875, 0.0876) |
| REP0, DEVREC, DATA, PL4 | met | the pair at s = 0 equals the Mac's stored e12 and e11 bit for bit; the 22 pairs of record equal the development pairs bit for bit |

The issue's first acceptance, read literally, also says roundoff: m1(s) differs from −0.045 by more than 0.02 at three of the four shifted centres (0.012, 0.028, 0.047, 0.051; after
subtracting s/δ 0.022, 0.038, 0.007, 0.091), and by less than 0.01 at none.

## What was run

- **Part 1** (stored runs only): #285's `runs/` (pairs centred on the Mac's p*ₕ) and `runs_self/` (each realization on its own bisected p*ₕ), eight ulp-noise realizations (U = 64, S = 1…8) and the
  noise-free laptop run, h = 0.005, 0.01, δ = 1e-11, 1e-12. m1 of each pair from `member.json`'s `cross_a`, `cross_b` by #318's relation with the Mac's λ and c(δ) at the same h
  (λ = 1.1466 at h = 0.005, 1.1474 at h = 0.01; in-fit scatter of dT 0.0000, 0.0014 and 0.0000, 0.0028). D_k = p*ₕ(Mac) − p*ₕ(realization k), x_k = D_k/δ.
- **Part 2** (22 pairs, 42 s each under load, exit 0, `scripts/run_centres.sh`): the Mac's p*ₕ (0.014860254854166324) + s, s = 0, ±1e-14, ±4e-14, ±7e-14, ±1e-13, ±2e-13, at δ = 1e-12 and 1e-11.
  The issue's list has four distinct centres (0, −4e-14, ±1e-14) where it counts five; +4e-14 is mine, and so is the extended set. The pair at s = 0 equals the stored I267 pair bit for bit.

## Part 1: #285's realizations

h = 0.005, δ = 1e-12 (x = D_k/δ with D_k = −(own p*ₕ − Mac's); m1 the mean of the two crossing pairs):

| realization | own p*ₕ − Mac's | x | m1 at the Mac's p*ₕ (`runs`) | m1 at its own p*ₕ (`runs_self`) |
|---|---|---|---|---|
| n0_s0 (noise-free) | +1.137e-13 | −0.1137 | −0.0752 | −0.0054 |
| n64_s1 | +1.307e-13 | −0.1307 | −0.2785 | −0.0832 |
| n64_s2 | +9.66e-14 | −0.0966 | −0.1521 | −0.0347 |
| n64_s3 | +1.478e-13 | −0.1478 | +0.0037 | +0.1287 |
| n64_s4 | +1.933e-13 | −0.1933 | −0.0560 | +0.1703 |
| n64_s5 | +9.66e-14 | −0.0966 | +0.0402 | +0.0866 |
| n64_s6 | +1.933e-13 | −0.1933 | −0.1263 | +0.0159 |
| n64_s7 | +1.307e-13 | −0.1307 | −0.0993 | +0.0443 |
| n64_s8 | +1.933e-13 | −0.1933 | −0.0600 | +0.1267 |

| (h, δ) | S1 slope (`runs`, nine) | `runs_self`: mean m1 | sd₈ | σ_D = sd₈ δ | paired slope (post hoc) | r of D_eff, 1e-12 against 1e-11 |
|---|---|---|---|---|---|---|
| 0.005, 1e-12 | −0.051 ± 0.868 | +0.057 | 0.0875 | 8.75e-14 | +1.031 ± 0.381 | +0.914 (slope 0.983 ± 0.165) |
| 0.005, 1e-11 | +0.116 ± 0.575 | +0.0068 | 0.0083 | 8.28e-14 | +0.911 ± 0.454 | |
| 0.01, 1e-12 | −0.031 ± 0.282 | +0.021 | 0.0590 | 5.90e-14 | +1.548 ± 0.115 | +0.936 (slope 1.000 ± 0.142) |
| 0.01, 1e-11 | −0.195 ± 0.528 | +0.0048 | 0.0055 | 5.52e-14 | +1.094 ± 0.267 | |

- **The roundoff is a shift of the pair's centre from its critical value.** sd(m1) × δ is the same at δ = 1e-11 and 1e-12 (ratio 0.95, SCAL), so the scatter is a fixed σ_D in the parameter, 8.8e-14 at
  h = 0.005 and 5.9e-14 at h = 0.01. A realization's offset D_eff = m1 δ is the same at both δ (r = 0.91 and 0.94; slopes 0.98 ± 0.17 and 1.00 ± 0.14): it is set by the realization's data
  and does not depend on δ. The eight realizations' mean m1 is +0.057 ± 0.031 at δ = 1e-12 and +0.0068 ± 0.0029 at 1e-11 (D = +5.7e-14 ± 3.1e-14 and +6.8e-14 ± 2.9e-14; ZERO met narrowly at 1.8 se at 1e-12).
- **S1 is not resolved.** The offsets x_k span −0.10 to −0.19 (sd 0.040), the scatter 0.0875 (the `runs` residual 0.099): the slope's standard error is 0.87 against a window of 0.2.
  The check can pass (PL4: a planted slope 1 with noise 0.005 gives +0.958 ± 0.060, inside), and with this noise it passes with probability 0.21 if the slope is 1.
- **Post hoc (not declared; gates nothing): paired by realization.** The pair at the Mac's p*ₕ and the pair at its own share the realization's data, so Δ_k = m1(`runs`) − m1(`runs_self`) = x_k plus a
  smaller scatter (rms of Δ − x 0.039 against 0.12 for independent pairs). At h = 0.005, δ = 1e-12 the slope of Δ on x is +1.031 ± 0.381 and the mean of Δ −0.139 against the mean of x −0.144. At h = 0.01
  the offsets (sd 0.03) are below the quantization of a crossing time (0.004 to 0.007 in m1); δ = 1e-12 gives 1.548 ± 0.115, 1.094 ± 0.267 at 1e-11.

## Part 2: shifted centres on the Mac

δ = 1e-12 (m1 the mean of the two crossing pairs; s the realized shift, the float centre minus the Mac's ps):

| centre | s/δ | m1 | m1 − s/δ |
|---|---|---|---|
| −2e-13 | −0.2000 | −0.1886 | +0.0114 |
| −1e-13 | −0.1000 | −0.0772 | +0.0228 |
| −7e-14 | −0.0700 | −0.0832 | −0.0132 |
| −4e-14 | −0.0400 | +0.0058 | +0.0458 |
| −1e-14 | −0.0100 | −0.0175 | −0.0075 |
| 0 | 0 | −0.0469 | −0.0469 |
| +1e-14 | +0.0100 | −0.0570 | −0.0670 |
| +4e-14 | +0.0400 | +0.0017 | −0.0383 |
| +7e-14 | +0.0700 | +0.0422 | −0.0278 |
| +1e-13 | +0.1000 | +0.1117 | +0.0117 |
| +2e-13 | +0.2000 | +0.1605 | −0.0395 |

- **m1 follows s/δ.** The OLS slope over the 11 centres is +0.856 ± 0.095 at δ = 1e-12 and +0.814 ± 0.070 at 1e-11 (intercepts −0.0135 ± 0.0097 and −0.0024 ± 0.0007). The slope is inside the declared window
  at both, and below 1 at both; see the discrepancies below.
- **The common offset is small.** The mean of m1 − s/δ over the ten shifted centres is −0.0102 ± 0.0107 at δ = 1e-12 (D = −1.0e-14 ± 1.1e-14; sd 0.034), against m1(0) = −0.0469. A common offset
  of −0.047 repeated at every centre would give −0.047: it is 3.4 se away. The pair at s = 0 is 1.1 sd (of 0.034) below the others' mean: a draw of the roundoff. At δ = 1e-11 the mean is −0.0027 ± 0.0009
  (D = −2.7e-14 ± 0.9e-14) and m1(0) = +0.0010; that offset is inside the extrapolation error of the Mac's const c(δ) at e11 (about 0.0015 in m1, from the in-fit scatter of dT, an estimate not computed here).
  A common offset of the Mac's centre of −1e-14 to −3e-14 is not excluded and accounts for at most half of −4.7e-14.
- **The Mac's own roundoff at fixed data is smaller than the laptop's between realizations**: the centres scatter by 0.032 to 0.034 about their line (3.3e-14) against 0.0875 (8.8e-14).
- **P2 fails for a stated reason.** The four issue shifts are 0.01 and 0.04 in m1, the 20 % window 0.002 and 0.008; the centre-to-centre scatter is 0.03. At δ = 1e-11 the shifts (0.001 to 0.004) are below the quantization of one pair (about 0.002).

## Controls and mutations

23 checks in the analysis (12 reported, 11 gating or planted). Planted: PL3 (the exact solution of x′ = λx + βx² + γx³ for the four levels' crossing times, with a planted drift of dT per decade, random sub-step phases and integer
indices, through the same `times` → `fit_scan` → `m1_of` as the real data) and PL4 (S1's code on planted slopes +1, 0, −1 with the real offsets). A planted curvature of dT in log₁₀δ of 0.002 per decade² moves m1(e12) by −0.0127 (the
linear trend of e7–e10 is extrapolated two decades); #318's in-fit scatter (0.0000, 0.0014) bounds the curvature to about 0.0003, so the bias to about 0.002. 13 mutations, each newly firing exactly its declared set, on the development pairs
and on the runs of record (13 of 13 MATCH both times; `dev/mut/`, `record/mut/`): `m1_sign`, `lam_off`, `trend_off`, `dt_swap`, `plant_scale`, `d_sign`, `own_perm`, `self_as_runs`, `run_miss`, `v12_sd`, `rep_off`, `centre_x2`, `s_sign`.
S1 and P2 fail on the baseline, so no mutation can newly fire them (PL4 is S1's control; P2S, the slope over the same pairs, is fired by `m1_sign`, `lam_off`, `centre_x2` and `s_sign`). Not independent of #318: the relation and
the Mac's λ and c(δ) are #318's; the measurement is reimplemented and reproduces its printed numbers, the planted case shares nothing with it.

## Error bars (kept separate, not mixed)

| kind | what | size | what it is |
|---|---|---|---|
| value | each pair is one deterministic run; REP0 and DEVREC | bit for bit | |
| quantization | a crossing index is an integer | 0.0008 per crossing pair in m1 at h = 0.005 (planted scatter 0.0015 to 0.0025 with the trend) | per pair, random phase |
| roundoff, between realizations | sd of m1 at the realizations' own p*ₕ | 0.0875 (8.8e-14), h = 0.01: 0.059 (5.9e-14) | eight realizations fix an sd to about 25 % |
| roundoff, at fixed data (the Mac) | rms of m1 − s/δ over 11 centres | 0.032 (3.3e-14) | one machine |
| extrapolation | the linear c(δ) of e7–e10 to e11, e12 | ≈ 0.002 (planted curvature bound) | an assumption, checked by e11's m1 ≈ 0 |
| fit | slopes: ± are OLS standard errors | S1 0.87, P2S 0.095 | not a bound |

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, B = 0.1, h = 0.005, the pair's first-order mode at δ = 1e-12 scatters with σ_D = 8.8e-14 over eight roundoff realizations (5.9e-14 at h = 0.01), the same σ_D at δ = 1e-11, and
  the Mac's e12 value (−4.7e-14, −0.047) is 0.5 of it. On the Mac the shift of the centre moves m1 by s/δ to within the fitted slope 0.86 ± 0.10, and the other ten centres' common offset is −0.010 ± 0.011.
- *Shown:* the offset is a property of a realization's data and does not change with δ (r = 0.91, 0.94).
- *Post hoc:* paired by realization, the relation m1 = D/δ holds on the laptop's runs (slope 1.03 ± 0.38).
- *Not shown:* why the slope on the Mac is 0.81 to 0.86 and not 1 (below); that the Mac's data offset is exactly what a second machine's would be; any h other than 0.005 and 0.01; any D, B other than 4, 0.1;
  whether the effect on the settled-mass form's residual follows (that is #341).
- *Discrepancies, reported:* (a) the slope of m1 on s/δ is 0.856 ± 0.095 (δ = 1e-12) and 0.814 ± 0.070 (1e-11), inside the declared window and 1.5 and 2.7 standard errors under 1; the planted recovery has no such bias (error ≤ 7e-4 at
  m1 = 0.14), and the two δ share their centres, so they are not independent. The cause is not known. (b) σ_D = 8.8e-14 is four times #227's floor of 2e-14 for p*ₕ, which is a different quantity (the scatter of a bisected value);
  the pair's offset from its own bisected p*ₕ is larger than the bisected values' own spread (sd 4.0e-14 of the nine own thresholds). (c) The issue's "five centres" are four.

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_second.md`, "Part 1" last bullet and "What this says": "*Conjecture*: it is the roundoff of the two runs … Not tested here" and "why e12's mode is −4.5e-14 (the roundoff *conjecture*)": tested here, roundoff.
2. `settled_mass_second.md`, "Error bars", row "roundoff realization": "≤ 5e-5 and 5e-6 of the odd part" at δ = 1e-9, 1e-8 (from 5.3e-14): the realizations' sd of the offset is 8.8e-14, so 8.8e-5 and 8.8e-6 (6e-8 → 1e-7 in ṙ_th).
3. `settled_mass_second.md`, "Stale or conflicting text" 4 ("so it is the pair's, not p*ₕ's"): the offset is the realization's (its data), fixed in δ (r = 0.91 on the laptop); on the Mac the part that does not change with the centre is −1e-14 ± 1e-14.
4. `settled_mass_rn.md`: the realizations "at their own p*ₕ" are not at their pair-symmetric centre: their pairs carry an offset of sd 8.8e-14, so the scatter listed there includes it.

## Proposed text (for the coordinator; none applied)

**`settled_mass_second.md`**, "Part 1" last bullet, replace "*Conjecture*: it is the roundoff … Not tested here (a rerun with another centre or realization would)." by: "*Tested in #340* (`settled_mass_mode1.md`): it is roundoff. Over eight ulp-noise
realizations of #285, each centred on its own p*ₕ, m1 at δ = 1e-12 has a standard deviation of 0.0875 (σ_D = 8.8e-14), the same σ_D at δ = 1e-11, and e12's −0.0446 and −0.0492 are 0.5 sd from 0; on the Mac, ten other centres give a common offset of −0.010 ± 0.011."

**`critical_ghost.md` §1.3**, after the e12 bullet of "Update from #318":

> - *Update from #340* (`wormhole_evolution/settled_mass_mode1.md`; *numerical evidence*): e12's first-order mode is roundoff of the pair. The offset of a pair's centre from its critical value scatters with σ = 8.8e-14 over eight
>   ulp-noise realizations (m1 = 0.0875 at δ = 1e-12, 0.0083 at 1e-11; 5.9e-14 at h = 0.01), is fixed by the realization's data (r = 0.91 between δ = 1e-12 and 1e-11), and e12's −0.045 is 0.5 σ. Shifting the Mac's centre by ±1e-14 to ±2e-13 moves m1 by s/δ
>   (slope 0.86 ± 0.10); the other ten centres' common offset is −0.010 ± 0.011, not −0.047.

**Paper V**, after "(one standard deviation over eight ulp-noise realizations, `settled_mass_rn.md`)":

> The mode in that pair's mean that produces it is an offset of the pair's centre from its critical value, with a standard deviation of $8.8\times10^{-14}$ over the same eight realizations ($|m_1|=0.09$ at $\delta=10^{-12}$);
> the member's measured $m_1=-0.045$ is half a standard deviation from zero, and ten other centres on the same machine give a common offset of $-0.010\pm0.011$ (\texttt{notes/wormhole\_evolution/settled\_mass\_mode1.md}).

`paper_numbers.py` would check 0.0875, −0.0446, −0.0492 (V12), +0.856 (P2S slope) and −0.0102 (OFF) from `settled_mass_mode1_output.txt`.

## Limits

- One point (B = 0.1, D = 4), one machine for part 2 (the Mac), one other for part 1 (the laptop, whose realizations differ from the Mac's by libm, not only by the injected noise: #285). Eight realizations give an sd to about 25 %.
- m1 is read through #318's relation (the trend of e7–e10 extrapolated to e11, e12, λ from the gain of T); LIFE's slope is 0.81 to 0.86 here, not 1, so an absolute m1 may be 15 % low; the verdict (0.5 sd) does not depend on it.
- The two criteria that fail (S1, P2) are not loosened; the declared 20 % windows are below the noise they test (stage 2 of the raw README says so before the runs of record).

## Recommended tasks

1. *Calibrate LIFE over its full range.* What: pairs at δ = 1e-11 and 1e-10 of B = 0.1 (h = 0.005) centred on the Mac's p*ₕ + s, s/δ = ±0.3, ±0.6, ±0.9 (twelve runs, about 25 s each), m1 by the crossing times.
   Why: the slope is 0.81 to 0.86 here at |m1| ≤ 0.2; at m1 of order 1 the ln((δ+D)/(δ−D)) form is tested where it is far from linear. Acceptance (can fail): the OLS slope of m1 on s/δ over |s/δ| ≤ 0.3 is within 5 % of 1, or the shortfall is reported with its form. Dependencies: this note.
2. *Recentre e12's pair by its own m1.* What: for each of the 11 centres at δ = 1e-12 rerun the pair at p₀ − m1 δ / (slope of task 1 or 0.86); one extra run each (about 5 min). Why: #341 projects m1 out of the reading; recentring removes it before the reading and tests the relation as a correction.
   Acceptance (can fail): the rms of m1 after recentring is ≤ half of the 0.087 roundoff scatter, and ≤ 0.04. Dependencies: task 1 for the slope; this note.
3. *Is the Mac's data offset a fixed property of its libm?* What: the pair at p*ₕ (δ = 1e-12) on a second Mac or Linux build of the same code, centred on this Mac's p*ₕ (ten centres), common offset as OFF. Why: #285 found each machine one more realization of the data noise (σ_D = 8.8e-14); the Mac's common offset
   (−1e-14 ± 1e-14) is one draw of it. Acceptance (can fail): the second machine's common offset differs from the Mac's by at most 2 σ_D = 1.8e-13, or the difference is reported. Dependencies: a second machine (rpi5 or dh610).

## Files

`settled_mass_mode1.py` (commands `planted`, `analyze`, `prep`; `--raw=`, `--runs=`, `--devref=`, `--part=`, `--mutate=`, `--baseline=`), `settled_mass_mode1_output.txt`, this note; raw `negative-mass-raw/I340-mac`: `README.md` (stages 0 to 2), `runs/<centre>/h0.005/e12|e11/member/`
the 22 pairs of record with `logs/`, `pstore/` the shifted p*ₕ folders and `centres.json`, `dev/` (the development pairs `runs_dev/`, `analyze_dev.*.log`, `analyze_part1.1.log`, `mut/`, `planted_mut_*`), `record/` (`analyze_record.1.log`, `mut/`, `graph.*.log`),
`logs/planted.1.log`, `scripts/` (`run_centres.sh`, `graph_mode1.py`, `data_graphs.py`), `mode1.svg`.
