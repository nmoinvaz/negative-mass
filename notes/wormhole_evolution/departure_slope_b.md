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

## What it changes

`departure_lifetime.md`'s model is confirmed at B = 0.04 and 0.07 where pairs separate. B = 0.2 needs the pairs again with t ≤ 70, and the
finest-h pairs need p*_h from the same machine (or δ above the cross-machine offset): #493.
