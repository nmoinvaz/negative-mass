# Is the second-order part of the departure reading the same at every member, and where does e12's first-order part come from? (#318)

Code: [settled_mass_second.py](settled_mass_second.py), a driver over #296's `settled_mass_eps.py` (its `entry`, `read`, `fit_pred`, `readall`, `TRAIN9`, `SIX`; through it #266's `member_at`, #267's `speed_at` and everything below them) and #305's
`settled_mass_route4.py` (the X members), imported unchanged. Output of record: [settled_mass_second_output.txt](settled_mass_second_output.txt) (`python3 settled_mass_second.py analyze --raw=<negative-mass-raw>/I318-mac`, run from
`notes/wormhole_evolution`; exit 1: 18 checks, 14 gating, 4 non-gating; **2 gating checks fail: PD2 and P1G**). The seven new pairs are made by `settled_mass_second.py pair` (a thin call of #266's `member`).
Raw output, with the method, predictors, criteria and mutations written before the runs of record: negative-mass-raw `I318-mac` (README in stages 1, 1b, 2; `runs/`, `dev/`, `record/`, `scripts/`, `pstar_store/`). Status words as in AGENTS.md:
every number below is *numerical evidence*; what is not shown is marked *conjecture*. No sentence here says a result is new. Units: a = 1 is the throat radius of the initial static wormhole, 8πG = 1, D = 4, δ = 1e-8, h = 0.005 unless stated.

![Ratio of each member's second-order part to B = 0's; the ratios that would close #317's miss; the predicted shift of e12's residual (#318)](settled_mass_second.svg)

The figure is drawn by [settled_mass_second_graph.py](settled_mass_second_graph.py) (the repository's `phase2/nonradial/data_graphs.py`, unchanged) from the same functions as the analysis.

## Answer

**The second-order part of the reading is B = 0's at every member tested: in ṙ_th it is 1.002 to 1.009 times B = 0's at seven members (γ₁ = 0.012 to 0.075, five routes), in r_th 0.975 to 1.029 times on the locus's own grid; the reader's r_th gives
0.89 to 0.97 because it interpolates the stored rows linearly (X3's 0.891 is outside the 10 % bar, PD2 not met as worded, on r_th only). It does not close #317's miss: the ṙ_th ratios that would are 1.19, 1.41, 1.44, the measured ones 1.002, 1.006, 1.009,
and X's own part in place of B = 0's moves V3's residuals by +1.1e-6, +0.3e-6, +2.1e-6.** The first-order mode of the pair's mean predicted from the stored bisections misses e12's offset (P1G not met): the signed centre of the two machines' brackets predicts
−173e-6 against +374e-6 (the sign is the opposite) and the Mac bracket's hi − lo predicts −25e-6. Post hoc, the crossing times of the pair's two runs measure the mode in e12's mean as −4.5 % to −4.9 % of its odd part, which gives +387e-6 and +427e-6; the same measure at e11 is +0.2 % and 0.0 %, so the offset belongs to the pair, not to a common offset of p*ₕ.

| acceptance (issue #318) | verdict | numbers |
|---|---|---|
| P1G: the predicted y shift at e12 is within a factor 2 of +374e-6 (signed centre of the stored brackets, PA2s) | **not met** | S = −172.6e-6, ratio −0.46 (sign). PA1 (Mac hi − lo, magnitude): −24.7e-6, 0.07. PA2b (the zone's half-width bound, magnitude): −370.0e-6, 0.99. The model's m1* for exactly +374e-6 is −0.043 (D* = −4.3e-14, 15 times PA1's, 2.2 times PA2s's with the opposite sign) |
| PD2: r_th and ṙ_th differences within 10 % of B = 0's at every γ₁ | **not met at X3 on r_th (A)**; met elsewhere | ρ_ṙ 1.002, 1.006, 1.009 (X1–X3), 1.009, 1.002, 1.005, 1.003 (W3, C3, N3, B0.125); ρ_r (A) 0.954, 0.960, **0.891**, 0.965, 0.905, 0.920, 0.920; ρ_r (B) 0.988, 0.975, 0.979, 1.001, 1.029, 1.018, 1.028 |
| at X1–X3: ρ_ṙ against the 1.19, 1.41, 1.44 that would close the miss (reported) | **reported** | 1.002, 1.006, 1.009: 0.84, 0.71, 0.70 of the needed (r_th: measured 0.954, 0.960, 0.891 (A) against 2.05, 3.2, 3.3 needed) |
| X's own part subtracted in place of B = 0's, change of the residual against V3's (reported) | **reported** | +3.459e-5, +7.342e-5, +7.945e-5 against +3.346e-5, +7.317e-5, +7.733e-5 (+1.1e-6, +2.5e-7, +2.1e-6) |
| SAME: the two readings are at the same moment to 0.01 | **met** | t_dep differences ≤ 0.0003 at all seven |

Controls: 18 checks, 14 gating. The gating checks that fail are PD2 and P1G; the other 12 pass (B0REF, REP296, RUNS, CFG, SAME, REPV3, NEED, BIS, NINE, PL1, PL2, REP318), as do PD2B and P1B, and LIFE (post hoc); P1A (non-gating) fails.
The bars were not moved. Two mistakes of mine in the planted check were corrected before the runs of record, and stated in the raw README stage 2: PL1's expectation lacked the throat radius at the moment (7.2e-3 against 2e-3 before, the bar unchanged) and its independent
departure time ignored the planted part in the mean's throat radius.

## What was run

- **Seven pairs** (`scripts/run_pairs.sh`, 25 s each at h = 0.005, exit 0): W3, C3, N3, B0.125, X1, X2, X3 at δ/10 = 1e-9, centred on the stored p*ₕ (copied under `pstar_store/`, sha256 in the raw folder; re-bisecting from the stored bracket reproduces it bit for bit
  by #305's REP4, so the stored value is used). Each is read at ε = 1e-3 and compared with the stored δ = 1e-8 pair of the same member read at ε = 1e-2: the two reach the same moment (e^{λt} δ = ε), so the member's own drift cancels
  and the difference is the second-order part at 1e-2 less its value at 1e-3. B = 0's d0 is the difference of the two readings of its own stored pair. The development set (the same seven pairs, run earlier into `dev/runs_dev`) equals the runs of record bit for bit.
- **The reproductions**: the stored δ = 1e-8 pairs of X1 and B0.125 rerun through `pair` equal the stored locus arrays bit for bit and the stored rows (REP318); the same code gives #296's four printed delta-scan differences (REP296) and B = 0's (B0REF);
  the fifteen's fit at ε = 1e-2 and e12's +374e-6 (NINE); V3's frozen fit with B = 0's offsets gives #317's printed +3.346e-5, +7.317e-5, +7.733e-5 and the ratios 1.19, 1.41, 1.44 (REPV3, NEED).
- **Part 1** (stored runs only): the first-order mode in the pair's mean has amplitude m1 = D/δ (D = p*ₕ − p_c) in units of the odd part; its effect on the reading is m1 odd(t_dep) in r_th, m1 times the local slope of odd in proper time in ṙ_th and
  m1 (γ₁ of the mean − γ₁ of the collapse side alone) in γ₁, and on the residual S = −[(M₀ + a γ₁ + b γ₁² + c ṙ_th) δr_th + r_th (a + 2bγ₁) δγ₁ + r_th c δṙ_th] with the fifteen's fit at ε = 1e-2. The model of the effect is validated on a planted pair against the real reader (PL2: r_th to
  1.5e-3, ṙ_th to 1.1e-4 of the shift at m1 = ±0.05); γ₁ is not planted, so δγ₁ (−3.8e-4 per unit m1 at e12) is not validated; it enters S at 1 %.

## Part 2: the same moment from two pairs (h = 0.005)

ρ = (new pair at 1e-3 − stored pair at 1e-2) / (B = 0's difference of its two readings); A is `member_at`'s r_th, B the mean locus's throat radius on its own grid at the same t_dep. d0 = +1.3966e-4 (A), +1.1807e-4 (B), +3.2071e-4 (ṙ_th).

| member | γ₁ | t_dep | d r_th (A) | ρ_r (A) | ρ_r (B) | d ṙ_th | ρ_ṙ | d γ₁ | A's interpolation factor / B = 0's |
|---|---|---|---|---|---|---|---|---|---|
| W3 | 0.0746 | 15.810 | +1.347e-4 | 0.965 | 1.001 | +3.236e-4 | 1.009 | −8.7e-6 | 0.965 |
| C3 | 0.0742 | 15.951 | +1.264e-4 | 0.905 | 1.029 | +3.213e-4 | 1.002 | −7.1e-6 | 0.881 |
| N3 | 0.0745 | 15.916 | +1.285e-4 | 0.920 | 1.018 | +3.223e-4 | 1.005 | −7.6e-6 | 0.905 |
| B0.125 | 0.0749 | 15.929 | +1.284e-4 | 0.920 | 1.028 | +3.217e-4 | 1.003 | −7.8e-6 | 0.895 |
| X1 | 0.0121 | 15.329 | +1.332e-4 | 0.954 | 0.988 | +3.213e-4 | 1.002 | −1.6e-6 | 0.965 |
| X2 | 0.0476 | 15.636 | +1.341e-4 | 0.960 | 0.975 | +3.226e-4 | 1.006 | −6.0e-6 | 0.984 |
| X3 | 0.0745 | 15.908 | +1.245e-4 | **0.891** | 0.979 | +3.235e-4 | 1.009 | −8.5e-6 | 0.911 |
| the delta scan, γ₁ = 0.048 (#296's four pairs) | 0.048 | 13.6 to 19.6 | +1.36e-4 to +1.42e-4 | 0.975 to 1.017 | 1.002 to 1.041 | +3.21e-4 to +3.28e-4 | 1.001 to 1.023 | −5.3e-6 to −5.8e-6 | 0.970 to 0.978 |

- **ṙ_th**: the part is B = 0's to 1 % at all seven members and to 2.3 % in the scan (whose last pair, e10 vs e11, is near the floor). It shows no dependence on γ₁ (0.012 to 0.075) or on the route (normal pulses of widths 0.5 to 1.5 at centres 3.0 to 4.0).
- **r_th**: the reader's number is B = 0's times the interpolation factor of the row grid. The second-order term grows as e^{2λt} (a factor 3.2 per 0.5 in t), so linear interpolation between rows overestimates it by up to 17 % in the middle of a cell and 0 on a row (for λ = 1.15).
  The cell position of t_dep differs from member to member, and ρ_r (A) = ρ_r (B) times the ratio of the factors to 0.2 % at all seven (last column; computed for the law K e^{2λt}, a description). B = 0's own reading at 1e-2 (position 0.47) is inflated by 18 %:
  the mean locus's r_th − 1 is −1.19 ε² (−1.19e-4 at 1e-2), the reader's −1.41 ε². The artifact moves V3's residual at X1–X3 by at most 3e-6 (own part from B against A: +3.351e-5 against +3.459e-5, +7.293e-5 against +7.342e-5, +7.647e-5 against +7.945e-5).
- **γ₁** moves by −1.6e-6 to −8.7e-6 (the part is ε² of order 1e-4 × 0.05 to 0.1); with it subtracted too (ε² law, `x_report`) the residuals are +3.496e-5, +7.486e-5, +8.154e-5.

## X1–X3 against #317's miss

V3's frozen fit (#317, `I317-mac/frozen_v3.json`: (a, b, c) = (0.229606, 0.131549, 0.558734), M₀ = 0.223086, B = 0's part −1.4116e-4 in r_th and −3.2397e-4 in ṙ_th at ε = 1e-2) leaves X1–X3 at +3.346e-5, +7.317e-5, +7.733e-5. The ratio of X's part to B = 0's that would close each miss alone:

| | X1 | X2 | X3 |
|---|---|---|---|
| ṙ_th: needed / measured ρ_ṙ | 1.186 / 1.002 | 1.412 / 1.006 | 1.435 / 1.009 |
| r_th: needed / measured ρ_r (A), (B) | 2.051 / 0.954, 0.988 | 3.219 / 0.960, 0.975 | 3.276 / 0.891, 0.979 |
| residual with X's own part (A) in place of B = 0's | +3.459e-5 | +7.342e-5 | +7.945e-5 |

So the second-order part's member dependence, as measured here at the same moment, is not what is left of #317's miss: the parts are B = 0's to 1 % in ṙ_th and to 3 % in r_th (B), against the 19 to 44 % in ṙ_th (and a factor 2 to 3 in r_th) the miss would need.
The remainder belongs to something this measurement does not touch: the form (X2, X3 are extrapolations at leverage 2.2 and 3.5), a third-order part of the mean, or the state function. These are *conjectures*, not tested here.

## Part 1: the first-order mode in e12's mean

The pair p*ₕ ∓ δ carries the mode with amplitudes k (δ ± D); D = p*ₕ − p_c. The odd part is insensitive to D to first order, the mean carries m1 = D/δ of it. All the pairs of the scan share the Mac p*ₕ of B = 0.1 (h = 0.005), so a common D gives m1 ∝ 1/δ:
0.2 % at e11, 2 % at e12 for D = +2e-14. Stored bisections of this point: the Mac (#266, #267, #283's REP, and I40-mac-review's rerun, bit for bit the same bracket [0.014860254854163483, 0.014860254854169168], width 5.7e-15) and dh610 (#253:
[0.014860254854123693, 0.014860254854129378], also 5.7e-15). The brackets do not overlap (gap 3.4e-14; p*_Mac − p*_dh610 = +3.98e-14): the fate sign changes inside a zone of 4.5e-14.

| predictor of D | D | m1 at e12 | S at e12 (ε = 1e-2) | ratio to +374e-6 |
|---|---|---|---|---|
| PA1: (hi − lo)/2 of the Mac bracket (magnitude) | ≤ 2.8e-15 | 0.003 | −24.7e-6 | 0.07 |
| PA2s: p*_Mac − the zone's centre (signed, gating) | +1.99e-14 | +0.020 | −172.6e-6 | −0.46 |
| PA2b: the zone's bound (magnitude) | ≤ 4.26e-14 | 0.043 | −370.0e-6 | 0.99 |
| what the readings need (the model's m1*) | −4.31e-14 | −0.043 | +374e-6 | 1 |
| post hoc: crossing times, r = 2.0 and 0.75 | −4.46e-14 | −0.045 | +387e-6 | 1.03 |
| post hoc: crossing times, r = 3.0 and 0.5 | −4.92e-14 | −0.049 | +427e-6 | 1.14 |

Per unit m1 at e12 and ε = 1e-2: δr_th = +1.04e-2, δṙ_th = +1.23e-2, δγ₁ = −3.8e-4, S = −8.68e-3 (the shift of M − predicted); of the 8.68e-3 in S the speed gives 6.3e-3 (73 %), r_th 2.5e-3 (28 %) and γ₁ −0.1e-3 (−1 %).
At e9–e11 the PA2s prediction is −0.2e-6, −1.7e-6, −17.2e-6, below the fifteen's in-sample errors there (−62e-6, −45e-6, −41e-6).

- **P1G fails on the sign and the size.** The centre of the two machines' brackets lies on the other side of p*_Mac from where the reading needs p_c. A bound on |D| from the zone (PA2b) has the size and not the sign; the bracket of one machine is 15 times too small.
- **Post hoc (check LIFE, added after the first run on the seven pairs, scan only):** the two runs' later crossing times differ by T_b − T_a = const − (1/λ) ln((δ + D)/(δ − D)), so the deviation of that difference from its trend over e7 to e10 (+0.0071 and +0.0046 per decade) measures m1 without
  the departure reading: +0.0778 and +0.0859 at e12 (λ = 1.147 from the gain of T per decade, 2.012 and 2.005), m1 = −tanh(λ dev/2) = −0.0446 and −0.0492, and the model's S is +387e-6 and +427e-6. The reading's own m1* is −0.0431. At e11 the same measure gives +0.0020 and 0.0000 (a common
  D = −4.5e-14 would give −0.0045): the mode in e12's mean is not a common offset of the scan's p*ₕ. *Conjecture*: it is the roundoff of the two runs, whose size at δ = 1e-12 is the scatter of p*ₕ between machines (4e-14); at δ = 1e-9 it is ≤ 5e-5 of the odd part (the second realizations of #283, #295 and #305 differ by ≤ 5.3e-14), 6e-8 in ṙ_th at ε = 1e-3.
  Not tested here (a rerun with another centre or realization would).

## Error bars (kept separate, not mixed)

| kind | what | size | what it is |
|---|---|---|---|
| value | each pair is one deterministic run; REP318 and the equality of the development set with the record show the reproduction | bit for bit | |
| roundoff realization | the first-order mode of the new pairs (δ = 1e-9) and the stored ones (1e-8) | ≤ 5e-5 and 5e-6 of the odd part (D ≤ 5.3e-14, from the second realizations of #283, #295, #305) → ≤ 6e-8 in ṙ_th | an upper estimate, not remeasured |
| reading, r_th | the row grid's linear interpolation | +4 % to +16 % of the part at the members (+18 % at B = 0), factors in the table; 3e-6 of V3's residual | a property of `member_at`; B reads the locus's grid |
| reading, ṙ_th | `rdot_local`'s window ±0.5 in proper time | the part is read about 9.5 % high at every member (common) | cancels in ρ_ṙ; not removed from the parts themselves |
| ε² law | difference of the two readings is 0.99 of the part at 1e-2 | 1 % | used for the γ₁ part only |
| h | h = 0.005 only | not measured | |

## Controls and mutations

18 checks, 14 gating. Planted: PL1 (planted second-order parts of ratios 1.0, 0.7, 1.3, 1.15, 1.05 times B = 0's through the part 2 code: B and ṙ_th recover them times r_t at the moment to 2e-3, A's r_th equals an independent interpolation of the two bracketing planted rows
to 1e-8, and the 10 % test flags 1.15 and not 1.05) and PL2 (a first-order mode of ±0.05 through the real reader). Development ran on the seven development pairs (equal to the record bit for bit), 16 mutations, each newly firing exactly its declared set on the second pass (16 of 16 MATCH; README stage 2),
and on the runs of record (**16 of 16 MATCH**, `record/mut/`, exit 0). PD2, P1G and P1A fail on the baseline, so no mutation can newly fire them; PL1's flags show that the 10 % test can fire, P1B (the same code, magnitude) that the factor 2 can pass. Mutations: `eps_swap`, `d_sign`, `b0_scale`, `same_moment_off`, `plant_ratio`, `m1_sign`, `dv_scale`,
`rep_off`, `m0_shift`, `bis_off`, `zone_one_path`, `run_miss`, `cfg_e`, `v3_coef`, `dep_eps`, `lam_off`. The README's stage 2 table lists their effects. Not independent: the readings are #296's and the V3 fit #317's by design, so the checks reproduce theirs (REP296, REPV3) rather than test them.

## What this says, and does not

- *Shown (numerical evidence):* at D = 4, δ = 1e-8, h = 0.005, the second-order part of the reading, at the same moment from the pairs at δ/10 and δ, is B = 0's in ṙ_th to 1.002–1.009 at seven members on five routes (γ₁ 0.012 to 0.075) and in r_th to 0.975–1.029 (mean locus). V3's assumption holds at those members, and member
  dependence is not the cause of #317's miss at X2, X3.
- *Shown:* the reader's r_th (rows linearly interpolated) carries a position-dependent part of up to 17 % of the second-order term; it moves V3's residuals by ≤ 3e-6 and puts X3's ρ_r (A) at 0.891.
- *Shown:* the first-order mode of e12's mean predicted from the stored bisections (the signed centre of two machines' brackets, or one machine's bracket) does not give +374e-6; the zone's half-width bound has the size and not the sign.
- *Post hoc, scan only:* the crossing-time asymmetry of the two runs measures the mode in e12's mean at −4.5 % to −4.9 % and reproduces +374e-6 to +3 % and +14 %; at e11 the same measure is ≈ 0.
- *Not shown:* where the remaining miss at X2, X3 belongs (the form's extrapolation, third order, the state function: *conjectures*); why e12's mode is −4.5e-14 (the roundoff *conjecture*); that the parts are equal at h other than 0.005, δ other than 1e-8, D = 5, 6, other pulses, other members than the seven;
  the A reading's interpolation is a description, the coefficient −1.19 ε² of the mean locus is read at one ε-pair (1e-3, 1e-2).

## Stale or conflicting text found (for the coordinator; none was edited)

1. `settled_mass_eps.md`, "Where the ε dependence comes from" (and `critical_ghost.md` §1.3 "Update from #296", Paper V's sentence "the static member reads r_th − 1 = −1.41 ε²"): the −1.41 ε² and the scatter in (r_th − 1)/ε² (−1.50, −1.36, −1.41, −1.41, −1.37, −1.35) are
   the reader's, with its row interpolation (up to 17 %, position dependent). On the mean locus's own grid B = 0's r_th − 1 is −1.19 ε² at 1e-2 (−1.30 at 1e-3). The ṙ_th part (−3.24 ε², to 1 % over a factor 50 in ε) is not affected.
2. `settled_mass_eps.md`, "Not shown": "the member dependence of the part is measured only on the δ scan at γ₁ = 0.048": measured here at seven members.
3. `settled_mass_blind.md` (#317, branch `wip/i317-corrected-blind`), "Post hoc 2", last sentence ("a 20 to 44 % member dependence at X is not excluded and not tested"): tested here, excluded in ṙ_th to 1 % and in r_th (B) to 3 % at X1–X3.
4. `settled_mass_eps.md`, "e12": "the conjecture is that the pair's centre p*ₕ is defined to 4.3e-14 ... so the mean carries a first-order mode of that fraction": a mode of that size is measured (−4.5 % to −4.9 %), but at e11 the same measure is ≈ 0, so it is the pair's, not p*ₕ's.

## Proposed text (for the coordinator; none applied)

**`settled_mass_eps.md`**, "What this says, and does not", *Not shown*, replace "and the member dependence of the part is measured only on the δ scan at γ₁ = 0.048" by: "*Tested in #318* (`settled_mass_second.md`): at seven members on five routes the part is B = 0's
in ṙ_th to 1.002–1.009 and in r_th (mean locus) to 0.975–1.029; the reader's r_th interpolates the stored rows and reads the part 0.89 to 0.97 times B = 0's (its own −1.41 ε² is −1.19 ε² on the locus's grid)." Recommended tasks 1 and 3: "done in #318".

**`critical_ghost.md` §1.3**, after the newest update bullet:

> - *Update from #318* (`wormhole_evolution/settled_mass_second.md`; *numerical evidence*):
>   - A pair at δ/10 read at ε = 1e-3 and the stored pair at δ read at ε = 1e-2 reach the same moment; their difference is the second-order part of the reading. At seven members (γ₁ = 0.012 to 0.075, five routes) it is B = 0's in ṙ_th to 1.002–1.009 and in r_th to 0.975–1.029
>     (the throat radius on the mean locus's grid; the stored rows' linear interpolation reads it 0.89 to 0.97 times). It is 1.2 to 1.4 times short of what #317's remaining miss at X2, X3 needs in ṙ_th, so that miss is not a member dependence of the part.
>   - The first-order mode in e12's mean, −4.5 % to −4.9 % of the odd part by the crossing times of the pair's two runs (post hoc), gives its +374e-6; the stored bisections do not predict it (the signed centre of two machines' brackets: −173e-6).

**Paper V**, after the paragraph on the second-order part:

> The second-order part is not specific to the static member. A pair at $\delta/10$ read at $\epsilon=10^{-3}$ and the pair at $\delta$ read at $10^{-2}$ reach the same moment, and their difference is that part: at seven members, $\gamma_1=0.012$ to $0.075$ on five routes, it equals the static member's in $\dot r_{\rm th}$ to $1.002$--$1.009$ and in $r_{\rm th}$ to $0.975$--$1.029$ (\texttt{notes/wormhole\_evolution/settled\_mass\_second.md}).

`paper_numbers.py` would check 1.0018, 1.0091 (the extreme ρ_ṙ), 0.9749, 1.0285 (the extreme ρ_r (B)) and +3.459e-5, +7.342e-5, +7.945e-5 from `settled_mass_second_output.txt`.

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `settled_mass_second.py`, `.md`, `.svg`, `_graph.py` and `_output.txt`, the files the issue names plus
  a figure.
- **Rerun on the Mac** (raw `I318-mac-review`): `analyze` (exit 1, PD2 and P1G fail as stored) equals the output of record apart from
  the header and the timing.
- **Independent check** (`ind318.py`, the coordinator's reader from ind317, shares the raw runs only). At the seven members the two
  readings are at the same moment to 3.4e-4. ρ_ṙ is 1.001 to 1.008, within 0.002 of this note's and far below the 1.19, 1.41, 1.44
  needed at X1–X3, and ρ_r by row interpolation (this note's reader A) agrees to 0.001, X3's 0.891 included. The mutations `swap` and
  `same-eps` fire. My first `no-b0` mutation could not fire and was replaced before the first run (README A0).
- **Discrepancy accepted.** #296's −1.41 ε² in r_th is the reader's. On the mean locus's grid the same part is −1.19 ε². V3 subtracts
  the reader's own B = 0 value from the reader's members, so it is consistent as used. `settled_mass_eps.md` now says so.
- **Applied.** `settled_mass_eps.md` (Not shown, tasks 1 and 3), `settled_mass_blind.md` (Not shown), `critical_ghost.md` §1.3 and
  Paper V, a sentence after the blind V3 numbers. `paper_numbers.py` passes 296 of 296 and has the mutation `second_W3`.
- **Follow-ups.** Recommended tasks 1 to 3 are #340, #341 (waits for #340) and #342.

## Limits

- D = 4, family G, δ = 1e-8 and 1e-9 (the pairs at 1e-9 centred on the stored p*ₕ), h = 0.005, ε = 1e-3 and 1e-2; seven members and the scan; M and the form only through V3's frozen fit and the fifteen's fit.
- The development set showed the Part 1 and Part 2 results before README stage 2 was written; the criteria of stages 1 and 1b were not changed (README stage 2 says so). Part 1 used one point (B = 0.1); the stored bisections of the other members (second realizations) differ by ≤ 5.3e-14 and have no pair at δ ≲ 1e-11.
- LIFE and the interpolation factors are descriptions on the data they describe (post hoc). The crossing times of e12 sit at r = 0.5 to 3 (t ≈ 26 to 30), well past the mode's linear range; that the mode amplitude enters them as ln((δ + D)/(δ − D)) is the assumption, checked only by the 2.01 per decade gain of T and by the agreement with the reading's m1*.

## Recommended tasks

1. *Is e12's first-order mode the pair's roundoff, or a common offset?* What: the pairs at δ = 1e-12 and 1e-11 of B = 0.1 (h = 0.005) centred on p*ₕ, p*ₕ − 4e-14 (the dh610 value) and p*ₕ ± 1e-14 (five centres, ten runs, ≈ 25 s each),
   m1 by the crossing times as here. Why: LIFE measures −4.5 % at e12 and ≈ 0 at e11 for the same p*ₕ; a common offset would repeat, roundoff would not. Acceptance (can fail): m1(e12) at the four other centres differs from −0.045 by more than 0.02 at at least two of them (roundoff),
   or stays within 0.01 of −0.045 at all (a common offset of the critical value); report which. Dependencies: this note.
2. *A reading with the pair's first-order mode projected out.* What: (new method code) remove m1 × odd from the mean locus and profile, m1 from the crossing times of each pair, in the reading of e11 and e12, and refit the fifteen. Why: it would bring e12 back into the fit
   (V1 or V3 without e12 passes T1, T2 at 2e-5; with it 8e-5). Acceptance (can fail): the in-sample error of e12 at ε = 1e-2 is ≤ 6e-5 under V3 and the other fourteen change by ≤ 5e-6; the planted m1 is recovered to 5 % first. Dependencies: task 1.
3. *V3 on a route at leverage 0.4 to 1.0* (#305's recommended task 1, with V3's frozen fit). Why: the member dependence of the part is excluded as the source of X2, X3's remaining +7e-5 (this note), so the miss is the form's extrapolation or higher order; a route inside the data to leverage 1.0 says where V3 starts to fail.
   Acceptance (can fail): every new member within 6e-5 of the frozen V3 prediction, or the residuals reported with the leverage. Dependencies: #317, #305's rule.

## Files

`settled_mass_second.py` (commands `pair`, `analyze`; `--runs=`, `--mutate=`, `--baseline=`), `settled_mass_second_output.txt`, `settled_mass_second_graph.py`, `settled_mass_second.svg`, this note; raw `negative-mass-raw/I318-mac` (`README.md` in stages 1, 1b, 2; `runs/<member>/h0.005/e9/member/`
the seven pairs of record, `logs/`; `pstar_store/` the stored p*ₕ; `dev/rep/` the reproductions of X1 and B0.125, `dev/runs_dev/` the development pairs, `dev/analyze_dev.*.log`, `dev/mut/`, `dev/mut_run1_stopped/` (a sweep stopped when the script changed, kept);
`record/analyze_record.1.log` (the output of record), `record/mut/` the 16 mutations of record, `record/graph.*.log`; `scripts/run_pairs.sh`, `run_muts.sh`, `dev_all.sh`).
