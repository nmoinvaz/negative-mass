# The D = 6 departure slope at B = 0.04, 0.07 and 0.2 (#451)

Script `departure_slope_b.py` (coordinator; #324's reader imported unchanged), output of record `departure_slope_b_output.txt`. Runs on
surface-laptop-4, raw `I451-win` (f7d6097b): #324's pair driver with `--B --bis` (bdbc02d) at δ = 1e-11 and 1e-12, h = 0.0025 and 0.00125;
p*_h from #228's bisections (B = 0.04, 0.07), #326's (B = 0.2, h = 0.0025) and B = 0.2 at h = 0.00125 bisected here to 8.4e-13.

**Where a pair separates, #324's model holds at B = 0.04 and 0.07: in every window of two decades the departure slope matches
r_th/(W − ṙ) (REL) and r_th/W (ABS) to 1.4 % or better (bar 2 %), at B = 0.04 (h = 0.0025) and B = 0.07 (both h). RUNS fails as declared:
4 of 12 pairs separate. B = 0.2 has none, because the kit's t ≤ 28 (#324's value at B = 0.1) is shorter than its events (t ≈ 44 to 66),
the coordinator's error. B = 0.04 at h = 0.00125 (both δ) and B = 0.07 at h = 0.00125, δ = 1e-12, give (−1, −1), and B = 0.04 at h = 0.0025,
δ = 1e-12, gives (+1, +1): #228's p*_h, bisected on dh610, is off by more than δ on the laptop. At B = 0.04, h = 0.00125 the laptop's
threshold lies above p*_h + 1e-11 (the plus side at δ = 1e-11, 9.7e-12 above #228's hi, collapses), ten times #227's roundoff floor of about
1e-12, which was measured on one machine. The cross-machine offset grows from h = 0.0025 to 0.00125; its cause is open.**

| B | h | pairs used | REL, worst window | ABS, worst window |
|---|---|---|---|---|
| 0.04 | 0.0025 | 1e-11 | +0.0039 | +0.0038 |
| 0.04 | 0.00125 | none (both (−1, −1)) | — | — |
| 0.07 | 0.0025 | 1e-11 spliced with 1e-12 | +0.0134 | +0.0131 |
| 0.07 | 0.00125 | 1e-11 | +0.0123 | +0.0121 |
| 0.2 | both | none (no event by t = 28) | — | — |

- The windows' relative differences grow from about 0 (e = 3 … 5) to +1.3 % (e = 9 … 11) at B = 0.07, at both h: a slope slightly above the
  model at large e, inside the bar.
- PLR (#324's planted pairs through the same splice and reader) passes; the mutation `w_scale` (W + 1 %) fails SLOPE at B = 0.07 and PLR.

## Machine or triangle (`cross_machine_fate.py`, output `cross_machine_fate_output.txt`)

On the Mac, #228's last two stored points at B = 0.04, h = 0.00125 (p*_h − 2.7e-13 and − 8.1e-13, at their own triangles) keep dh610's fate
(−1), though T differs (13.40 against 13.96: the realization differs), and p*_h + 1e-11 expands (+1) at X = 27 and 28 with T equal to the last
bit at both. The laptop's run at the same amplitude and X = 28 collapsed. So the triangle does not set the fate and the machine does: the Mac
agrees with dh610 to within 1e-11 here and the laptop does not. CHK (the replay of the bisection) fails under `--mutate=fate_flip`.

## #493: the pairs again, on thresholds bisected on the laptop

Runs: surface-laptop-4, raw `I493-win` (3d165d6f), kit and criteria declared before the runs (`I493-win/README.md`). Output of record
`departure_slope_b_493_output.txt` (`python3 departure_slope_b.py --folder=I493-win --tcap=0.2:75`); post hoc `departure_slope_b_493_tlo5_output.txt`
(the same with `--tlo=5`).

**As declared: RUNS and XS pass, SLOPE fails at B = 0.2 and has no window at h = 0.00125 for B = 0.04 and 0.2. Post hoc, a reading from
t = 5 gives those windows, equal to h = 0.0025's to about 1e-4, so the step size is not the cause. The model r_th/(W − ṙ) holds to 2 % up to
B = 0.07 and misses by up to 2.9 % at B = 0.2, converged in h.**

- RUNS: four bisections on the laptop, hi − lo 5.4e-13 to 8.7e-13, each ending on the laptop's own runs. All 12 pairs (10 new, B = 0.07 at
  h = 0.0025 from #451) separate, with events inside their caps (T40 13.2 to 63.7).
- XS: every #451 run at a bisected (B, h) has the fate the laptop's new bracket gives it (4 of 4 bisections). One machine is self-consistent.
- XM (reported): the laptop's p*_h minus dh610's is +1.345e-11 (B = 0.04, h = 0.00125), −1.115e-12 (B = 0.04, h = 0.0025), +2.471e-12
  (B = 0.07, h = 0.00125) and +8.71e-13 (B = 0.2, h = 0.0025), against brackets of 5.4e-13 to 8.7e-13. In each bisection one amplitude dh610 also
  ran has the opposite fate on the laptop.
- No window: at h = 0.00125, B = 0.04 and 0.2, ln u dips once at t ≈ 4.01, just after the reader's start t = 4, and #324's growth branch
  ends at the first slice where ln u stops rising. The declared reader keeps no slice there.

| B | worst REL window, h = 0.0025 | h = 0.00125 (post hoc, t ≥ 5) | source |
|---|---|---|---|
| 0.04 | +0.36 % | +0.43 % | #493 |
| 0.07 | +1.34 % | +1.26 % | #451, #493 |
| 0.1 | — | +2.48 % | #324 |
| 0.2 | +2.89 % | +2.89 % | #493 |

At B = 0.2 the h = 0.0025 and 0.00125 windows agree to 1e-4 (e = 4 … 11: +1.18 … +2.89 % against +1.20 … +2.89 %), and the first window
(e = 3 … 5) is −3.3 % at both h. The excess over the model grows with B and is not discretization.

*Update from #329* ([`extended_bisect.md`](extended_bisect.md), the finest-h section): on one machine the float64 floor of p*ₕ (family S) is
1.08e-12 at D = 6, h = 0.00125 (rms over 8 brackets, all of one sign). The cross-machine offset found here, up to 1.3e-11, is 12 times that
(8.5 times the √2 of two independent machines), so one machine's roundoff does not account for it. Whether it is the machines or family G
is #503's question.

## What it changes

`departure_lifetime.md`'s model is confirmed at B = 0.04 and 0.07 where pairs separate. B = 0.2 needs the pairs again with t ≤ 70, and the
finest-h pairs need p*_h from the same machine (or δ above the cross-machine offset): #493.
