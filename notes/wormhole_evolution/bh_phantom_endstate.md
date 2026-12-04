# What a phantom pulse leaves of a black hole (#513)

Script `bh_phantom_endstate.py` (coordinator), output of record `bh_phantom_endstate_output.txt`
(`python3 bh_phantom_endstate.py analyze --raw=$RAW/I513-win --raw508=$RAW/I508-win`). Runs: surface-laptop-4, raw `I513-win`
(696bea78), 53 steps at h = 0.000625, 0.0003125 and a subset at 0.00015625, criteria declared in its README before the runs. Independent
check: `bh_endstate_second.py` (a second double-null code), output `bh_endstate_second_output.txt`
(`python3 bh_endstate_second.py compare --c1=$RAW/I513-win/runs --c2=$RAW/I513-mac-review/runs`), raw `I513-mac-review`, criteria
declared there before its runs. Status: *numerical evidence*, D = 4, spherical symmetry.

**No phantom pulse with C ≤ 0.5 removes the black hole's horizon, though its energy reaches −3.95 against a hole of mass 0.59. The pulse
shrinks the hole: the horizon's least radius falls from 0.99 with no pulse to 0.41 at C = 0.15 and 0.12 at C = 0.2, then stays at 0.07 to
0.10 for C = 0.25 to 0.5. A second code with a different discretization reads a horizon in every case it ran. The least radius of the
small holes (C ≥ 0.19) is known only to within about 15 % (#514, below).**

Setup: #508's black hole and pulses (family G, A = 0.95 p*_h, B = 0.3; a third field with a Gaussian of amplitude C at x+ = 5.5, width
0.4). The run marches the rectangle x+ ∈ [0, 14], x− ∈ [0, 3] and reads each outgoing ray x− = const whole: it escapes (alive at x+ = 14,
r_+ > 0), stays trapped (alive, r_+ ≤ 0) or crashes (r < rcut on it or in its past) at x+ = T. Six boxes, each 16× finer in x− only, zoom
on the boundary x_c between escaping and non-escaping rays, to a gap of h/16⁶. With a horizon, T diverges there as T = a − b ln(x− − x_c),
or the rays next to it stay trapped to the box's end; without one, T stays finite. The escaping rays' least r tends to the event horizon's
least radius r_min; there r_+ = 0, so the Misner–Sharp mass on it is r_min/2. #508's reader lost the horizon because the uniform grid
excises the whole causal future of every r < rcut cell (`fcut` does not matter); following rays avoids that.

| C (phantom) | class | r_min, h = 0.000625 | 0.0003125 | 0.00015625 | b, h = 0.0003125 |
|---|---|---|---|---|---|
| 0 | H | 0.99365 | 0.99357 | 0.99352 | (trapped to the end) |
| 0.10 | H | 0.72950 | 0.72938 | | 1.33 |
| 0.12 | H | 0.61588 | 0.61514 | | 1.08 |
| 0.14 | H | 0.48263 | 0.48239 | | 0.85 |
| 0.15 | H | 0.41112 | 0.41038 | 0.41292 | 0.69 |
| 0.16 | H | 0.33761 | 0.33749 | | 0.56 |
| 0.17 | H | 0.26779 | 0.27114 | | 0.47 |
| 0.18 | H | 0.20386 | 0.20394 | | 0.40 |
| 0.19 | H | 0.18594 | 0.16521 | | 0.23 |
| 0.20 | H | 0.12409 | 0.12348 | 0.12274 | 0.14 |
| 0.22 | H | 0.09880 | 0.10023 | | 0.090 |
| 0.25 | H | 0.07914 | 0.08890 | | 0.054 |
| 0.30 | H | 0.07157 | 0.07175 | 0.07135 | 0.032 |
| 0.35 | H | 0.07023 | 0.07082 | | 0.027 |
| 0.40 | H | 0.07786 | 0.07759 | | 0.027 |
| 0.50 | H | 0.09271 | 0.09377 | 0.09661 | 0.029 |

H: a horizon remains, by the rule declared in the raw README. The normal controls C = 0.15 and 0.2 are H with the escaping rays never
dipping below the initial throat (r_min = 1.0); the hole grows.

- **The energy budget** (reported, from #508's pulse energies at h = 0.0025). The hole has M_AH = 0.588 before the pulse and keeps shrinking
  from its own phantom field to r_min/2 = 0.497 with no pulse. For C ≤ 0.15, r_min/2 lies between these two bases less 0.97 |E|, #508's
  small-C absorbed share: 0.365 against 0.354 and 0.445 at C = 0.1, 0.205 against 0.175 and 0.266 at C = 0.15. At C = 0.2 the budget
  leaves 0.012 or −0.079 and the hole keeps r_min/2 = 0.062; for C = 0.3 and 0.5 the budget is negative by 0.7 to 3.3 and r_min/2 stays
  at 0.036 and 0.047. So a strong pulse is mostly not absorbed. That the share falls as the hole shrinks below the pulse's width is a
  *conjecture* here (follow-up below).
- **The log coefficient** b falls with C from 1.33 to about 0.03 and stays there for C ≥ 0.3: the rays just inside the boundary crash
  sooner as the hole gets smaller.
- **r_min is not monotone in C** past C = 0.35 (0.070 to 0.097 up to C = 0.5). Within the uncertainty below this is not a firm reading.

Checks (declared before the runs):
- PL passes: exact Schwarzschild through the same march and zoom recovers the horizon (first order in h: −2.7×10⁻⁵, −1.5×10⁻⁵ at
  h = 0.005, 0.0025), the radius to 10⁻⁶ and b = 0.508 against 1/κ = 0.5. The mutations `hm_coarse`, `row_off` and `cls_flip` each fail it,
  and `analyze --mutate=rmin_scale` fails CONV. b's +1.6 % bias is the same at three h; its cause is open.
- CTL passes (C = 0 is H at three h, r_min 0.9935). RCUT passes (rcut 0.01 against 0.02: class and r_min unchanged).
- **NRM fails** at the normal control C = 0.3: it reads U at both h because every ray in the box, from x− = 0.000625 on, is trapped at
  x+ = 14. The pulse (E = +1.28) makes a hole whose horizon lies at x− < 0, outside the box. That is consistent with a hole larger than
  the box, not a smaller one, but the declared check fails.
- **CONV fails** for r_min alone: between consecutive h it moves −11 % at C = 0.19, +12 % at 0.25 and +3 % at 0.5. The class never changes.
- Independent check (I513-mac-review, h = 0.000625, five cases): the class agrees in all five (IC1), and so do the boundary to 8×10⁻⁵
  (IC3) and the least r of the coarse rays to 4×10⁻⁴ (IC4). **IC2 fails**: r_min is +20 % (0.149 against 0.124) at C = 0.2 and +5 % at
  C = 0.3, within 2 % at C = 0 and 0.15. **IC5 fails** at C = 0 (crash x+ 0.116 apart) and C = 0.15 (0.054, bar 0.05) for rays that crash
  near x+ = 14, where a small difference in the data grows exponentially. A diagnostic run of the second code at h = 0.0003125 moves
  r_min to 0.135 at C = 0.2 (toward the first code) and to 0.078 at C = 0.3 (away from it).

What this does not settle: r_min of the small holes better than about 20 %; the hole's mass after x+ = 14 (the late horizon of a small
hole is exponentially thin in x− and is not resolved); whether a pulse narrower than the hole, or C > 0.5, removes the horizon.

Prior work: Hayward & Koyama 2004 (PRD 70, 101502) turn a Schwarzschild black hole into a wormhole with impulsive phantom null dust, a shell
of zero width whose energy all falls in (`notes/bh_to_wormhole.md`). Here the pulse is a scalar wave of width 0.4 that partly scatters. No
claim of priority is made.

## #514: the least radius of the small holes, in both codes

Output of record `bh_endstate_converge_output.txt` (`python3 bh_endstate_second.py converge --raw=$RAW`). Runs: surface-laptop-4, raw
`I514-win` (63b954ec), code 1 at h = 0.00015625 and 0.000078125, code 2 at h = 0.0003125 and 0.00015625, phantom C = 0.19, 0.2, 0.25, 0.3,
0.5; criteria declared in its README before the runs.

- **The class is H in all 32 runs** of both codes, down to h = 0.000078125: the horizon's survival stands.
- **r_min is not converged to 2 %.** Code 1 moves −2.6 % (C = 0.19) and −3.0 % (0.5) between its two finest h. At C = 0.2 it drifts
  0.1241, 0.1235, 0.1227, 0.1217 over four h, and the steps do not shrink. Code 2 moves up to 17.5 % between its two h and sits 3 to 15 %
  above code 1 at their finest h. CONV1, CONV2 and XC fail; CLS passes. The mutation `analyze --mutate=rmin_scale` adds two CONV failures.
- Both codes converge in zoom depth at fixed h (code 1 to 10⁻⁵, code 2 to 0.7 %). So the spread lies in each code's solution near the
  horizon at that h, not in the zoom.
- As declared, r_min is quoted with the spread over the finest h and both codes as its error bar:

| C | r_min range | of which code 1 (two finest h) | code 2 (finest h) |
|---|---|---|---|
| 0.19 | 0.153 to 0.159 | 0.1575, 0.1534 | 0.1586 |
| 0.20 | 0.122 to 0.140 | 0.1227, 0.1217 | 0.1395 |
| 0.25 | 0.088 to 0.097 | 0.0875, 0.0890 | 0.0968 |
| 0.30 | 0.071 to 0.078 | 0.0714, 0.0713 | 0.0785 |
| 0.50 | 0.094 to 0.105 | 0.0966, 0.0937 | 0.1048 |

  In both codes the least radius levels off near 0.07 to 0.1 for C ≥ 0.25. Why it converges slowly, and why the codes differ, is open
  (#516).
- *#516, part 1* (raw `I516-win` 8d705e54; same output of record; criteria in its README). One more h at C = 0.2 and 0.3: code 1 at
  h = 0.0000390625 reads 0.12351 and 0.07379 (from 0.12167 and 0.07125: +1.5 %, +3.6 %, so code 1's sequence over five h is not monotone);
  code 2 at h = 0.000078125 reads 0.13945 (−0.1 %, settled) and 0.08370 (+6.7 %). At their finest h the codes are 13 % apart at both C.
  CONV1 and XC fail at both C, CONV2 at C = 0.3; every run reads H. So r_min of a small hole scatters by a few per cent with h in each
  code and differs by about 13 % between the codes; the class does not change. The cause is open (#516, part 2).
- *#516, part 2* (raw `I516b-win` 21d24648; output `bh_endstate_rays516_output.txt` from `python3 bh_endstate_rays516.py
  --raw=$RAW/I516b-win`; D1 and D2 pass, `--mutate=same_ray` fails). Both codes dumped the ray r_min is read from (the deepest last
  escaping ray) over x+ in [4.5, 9] at the same two h. They agree to 1×10⁻⁴ at x+ = 5.0 and 5×10⁻⁴ at 5.5, and part beyond 1 % at
  x+ = 5.9 (C = 0.2) and 5.55 (C = 0.3), where the ray dives to r ≲ 0.17 just after the pulse and e^−f there is 10⁴ to 7×10⁴. Code 1 agrees
  with itself between h to 4×10⁻⁴ at x+ = 6.0 (C = 0.2). Code 2's carried r_+ field matches the x+ derivative of its own r to 10⁻⁵ before
  the pulse and departs from it by 0.04 to 0.11 at the least r, more at the finer h. So the 13 % gap is code 2's: its two-route update loses
  consistency in that strong-field region, and its r_min there is not used. r_min is read from code 1, with its own scatter over its
  finest three h (1 to 4 %) as the error bar; the second code's checks of the class (horizon or not) stand, since they rest on the
  boundary and the cut test, not on r_min. That scatter does not bound code 1's bias on a hole that shrinks tenfold: see #522 below.

## #515: pulses narrower than the hole

Output of record `bh_phantom_endstate_515_output.txt` (`python3 bh_phantom_endstate.py analyze515 --raw=$RAW/I515-win`). Runs:
surface-laptop-4, raw `I515-win` (e35e2f58), 52 steps: widths w3 = 0.2, 0.1, 0.05 at E = −0.3, −0.6, −1.2, −2.4 and a normal control at
+0.6, two h each, rcut 0.01 and 0.005 repeats at E = −1.2, −2.4; criteria declared in its README before the runs. Each pulse's E is measured
on the initial ray (`energy`; −0.1469 at w3 = 0.4, C = 0.1, equal to #508's).

**No pulse down to width 0.05 and energy −2.4 (four times the hole's mass) removes the horizon. A narrower pulse shrinks the hole further,
and the strongest pulses leave holes whose least radius, 0.02 to 0.05, does not move when the excision radius is cut fourfold: a horizon
too small for the log slope to show.**

The final class (H: the slope shows a horizon; S: no slope, but the escaping rays' least r stays put when rcut is lowered, so a small
horizon; E: the least r follows the cut, no horizon; U otherwise) and r_min at each width's finer h:

| E | w3 = 0.4 (#513's nearest run: E −0.29, −0.59, −1.36, −2.36) | w3 = 0.2 | w3 = 0.1 | w3 = 0.05 |
|---|---|---|---|---|
| −0.3 | H, 0.48 (C = 0.14) | H, 0.461 | H, 0.453 | H, 0.452 |
| −0.6 | H, 0.123 (C = 0.2) | H, 0.068 | H, 0.039 | U, 0.020 (no cut repeats) |
| −1.2 | H, 0.072 (C = 0.3) | S, 0.038 | S, 0.019 | U: 0.0200, 0.0100, 0.00999 at rcut 0.02, 0.01, 0.005 |
| −2.4 | H, 0.078 (C = 0.4) | S, 0.049 | S, 0.029 | S, 0.021 |

- At E = −0.3 the width does not matter (0.45 to 0.48): a weak pulse is absorbed whatever its width.
- At E ≤ −0.6 the hole's least radius falls with the width, and for E ≤ −1.2 below 0.05. At w3 = 0.05, E = −1.2 the least r follows the
  cut from 0.02 to 0.01, then stops at 0.00999, 0.1 % under the declared S floor of 0.01, so the rule reads U; the reading is a floor
  near 0.010.
- r_min is larger at E = −2.4 than at −1.2 for every width, as at w3 = 0.4 beyond C = 0.35: the stronger pulse is absorbed less.

Checks: PL (`planted`, its three mutations fail), CTL, NRM, ENERGY (each E within 10 % of its target), RCUT-H and RULE pass. **CONV fails** at
w3 = 0.1, E = −0.6: class H at both h, r_min 0.0408 and 0.0390 (−4.5 %), the convergence of small holes' r_min that #514 found and #516
takes up. `analyze515 --mutate=rmin_scale` fails CONV on ten pairs.

Independent check (`I515-mac-review`, criteria declared in 791a4bd0 before its runs): the second code at w3 = 0.05, E = −2.4 reads S too
(least r 0.0323 at all three cuts; IC1 passes). Its least radius is 52 % above the first code's (IC2 fails, bar 20 %) and still drifts with
zoom depth, as in #514. So both codes agree that a small horizon survives; its size is not settled.

What this does not settle: the width at which a pulse of given energy first removes the horizon, if any; the zero-width limit, where
Hayward & Koyama's null dust opens a wormhole; and the least radius of these small holes (#516).

## #519: toward zero width

Output of record `bh_phantom_endstate_519_output.txt` (the two `analyze515` commands of the raw README and
`python3 bh_phantom_width_scaling.py --raw=$RAW`). Runs: surface-laptop-4, raw `I519-win` (46842098), 29 steps: w3 = 0.025 at two h with
cuts down to 0.00125, and w3 = 0.0125 at one h with cuts down to 0.000625 (reported only); criteria and a prediction declared in its README
before the runs.

**The prediction holds: at E = −1.2 and w3 = 0.025 a horizon survives with least radius 0.00526, inside the declared 0.0038 to 0.0058
(0.19 w3 ± 20 %). Over a factor of 32 in width, from 0.4 to 0.0125, that radius follows r_min = 0.190 w3 + 0.0003 to within 8 %.** A
pulse of fixed energy shrinks the hole in proportion to its width; no finite width tested removes the horizon. The offset (0.0003, four
grid steps at the finest h) is not resolved from zero, and r_min/w3 rises from 0.19 to 0.23 at the two narrowest widths; a line through
the origin leaves an 18.5 % residual there (`--mutate=drop_offset`). Whether the horizon vanishes only at zero width, where Hayward &
Koyama's null dust opens a wormhole, or keeps a finite floor, is not settled.

| w3 | 0.4 | 0.2 | 0.1 | 0.05 | 0.025 | 0.0125 |
|---|---|---|---|---|---|---|
| r_min at E = −1.2 | 0.0766 (interpolated) | 0.0379 | 0.0189 | 0.0100 | 0.00526 | 0.00293 |
| r_min/w3 | 0.192 | 0.189 | 0.189 | 0.200 | 0.210 | 0.235 |

- At w3 = 0.025 all three phantom energies read S, with floors 0.0114 (E = −0.6), 0.0053 (−1.2) and 0.0133 (−2.4), each the same at rcut
  0.005, 0.0025 and 0.00125. At w3 = 0.2, 0.1 and 0.025 the least radius is smallest at E = −1.2 of the three energies, about twice the
  hole's mass, and larger for the stronger pulse (at w3 = 0.05 the E = −0.6 floor was not cut-tested).
- Checks at w3 = 0.025: PRED, PL, CTL, NRM, ENERGY, CONV (class at both h), RCUT-H and RULE pass; the PRED mutation (band 0.006 to 0.008)
  fails. At w3 = 0.0125 (one h, reported): E = −1.2 reads S with floor 0.00293 at all three cuts; NRM fails there for want of a normal
  control, as declared.
- Independent check (`I519-mac-review`, declared in 9fabad93 before its runs): the second code at w3 = 0.025, E = −1.2 reads S too, floor
  0.00668 at rcut 0.005 and 0.0025 (IC1 passes); its radius is 27 % above the first code's, the small-hole offset of #514 (#516).

## #523: width 0.00625, and whether the floor keeps an offset

Output of record `bh_phantom_endstate_523_output.txt` (the README's two `analyze515` commands and `bh_phantom_width_scaling.py`, with its
`drop_offset` mutation). Runs: surface-laptop-4, raw `I523-win` (6db3a7b6), code 1 at h = 0.0000390625; criteria and a decision rule
declared in its README before the runs.

**Strict proportionality, r_min ∝ w3, is ruled out at small widths. At E = −1.2 and w3 = 0.00625 a horizon survives with least radius
0.00176, above the declared decision line 0.00135 (no-offset prediction 0.00119, offset-line prediction 0.00151).** The ratio r_min/w3
climbs as the pulse narrows:

| w3 | 0.4 | 0.2 | 0.1 | 0.05 | 0.025 | 0.0125 | 0.00625 |
|---|---|---|---|---|---|---|---|
| r_min | 0.0766 | 0.0379 | 0.0189 | 0.0100 | 0.00526 | 0.00300 | 0.00176 |
| r_min/w3 | 0.19 | 0.19 | 0.19 | 0.20 | 0.21 | 0.24 | 0.28 |

- Both pulses read S (the least r is the same at the two smallest cuts, 0.000625 and 0.0003125 at w3 = 0.00625). At w3 = 0.0125 the floor at
  this h is 0.00300, 2.4 % above #519's 0.00293 at twice the h (CONV12 passes, bar 4 %): the floors are not a grid effect at that level.
- The line fit over all seven widths is r_min = 0.190 w3 + 0.0004 with residuals up to 10 % (largest at the narrowest); a line through the
  origin leaves 32 %. The last three widths fit either a line with offset 0.0005 (a horizon that survives a zero-width pulse) or a power
  law r_min ∝ w3^0.8 (a horizon that vanishes at zero width, more slowly than linearly). This range does not separate them: they differ
  by a third only at w3 ≈ 0.0016, which needs h ≈ 10⁻⁵ (about 37 h per run on the laptop with this code).
- CTL, ENERGY and RULE pass; NRM fails for want of a normal control, as declared (not gated); CONV has one h here and is vacuous.

So the zero-width limit, where Hayward & Koyama's null dust opens a wormhole, is not reached by this scaling: what is shown is that a
phantom pulse of energy about twice the hole's mass leaves a horizon at every width down to 0.00625, and that its size falls more slowly
than the width there. *Caveat from #522 and #546 (below):* code 1 reads shrinking horizons high. Planted holes matched to this
floor's size and shrink duration read 17 to 25 % high at this h, below the 30 % that would bring 0.00176 down to the decision line
0.00135. So the ruling-out stands, with a thin margin and an unconverged bias. A floor corrected by those biases would be 0.0014 to
0.0015.

## #524: the pulse energy at width 0.0125

Output of record `bh_phantom_endstate_524_output.txt` (the README's `analyze515` command). Runs: surface-laptop-4, raw `I524-win` (041ee7af),
code 1 at w3 = 0.0125, h = 0.000078125; criteria and a prediction declared in its README before the runs.

**No pulse removes the horizon at this width, up to E = −9.6, sixteen times the hole's mass. The surviving horizon is smallest at
E = −1.2, as declared (PRED-MIN passes).**

| E | −0.6 | −1.2 (#519) | −2.4 | −4.8 | −9.6 |
|---|---|---|---|---|---|
| floor r_min (class S) | 0.00702 | 0.00293 | 0.00898 | 0.01248 | 0.01116 |

- Each floor is the same at rcut 0.00125 and 0.000625; CTL, ENERGY and RULE pass; NRM fails for want of a normal control, as declared.
- A pulse of about twice the hole's mass shrinks it most. A stronger one leaves a larger hole, as at widths 0.2, 0.1 and 0.025: the
  hole takes up a smaller share of a stronger pulse. Between E = −4.8 and −9.6 the floor no longer grows.

## #522: a planted horizon that shrinks to a known least radius

Planted data `bh_vaidya_planted.py` (criteria in its docstring, declared before any march). Ingoing negative-energy null dust on
x+ in [2.5, 3.5] shrinks a hole of radius 0.6 to 2 M1 = 0.3 (`mid`) or 0.06 (`small`). The dust enters only the constraint on the
initial ray, so code 1 runs unchanged, and after the dust the spacetime is Schwarzschild of mass M1: the planted least radius is
2 M1. Runs: surface-laptop-4, raw `I522-win` (2a858403), h = 0.000625 to 0.0000390625. Output of record: `python3
bh_vaidya_planted.py check --raw=$RAW/I522-win`; the coordinator's rechecks are in `I522-mac-review` (*numerical evidence*).

| h | 0.000625 | 0.0003125 | 0.00015625 | 0.000078125 | 0.0000390625 |
|---|---|---|---|---|---|
| mid, (r_min − 2 M1)/2 M1 | +1.95e-4 | +2.40e-4 | +7.76e-5 | +2.04e-5 | +1.37e-5 |
| small, (r_min − 2 M1)/2 M1 | +5.03e-2 | +3.01e-2 | +2.44e-2 | +8.53e-2 | +3.84e-2 |

- **A hole that halves is read to 1.4×10⁻⁵ (V1 passes). A hole that shrinks tenfold is read 2.4 to 8.5 % high at every h, and the
  reading does not converge (V1 fails, bar 1 %).** Neither case shrinks monotonically with h. The `shift` and `sign` mutations fail as
  declared.
- The zoom has converged on the march's own boundary ray: its last level moves r_min by at most 6×10⁻⁴ of the bias. Doubling the
  outer extent (XP 10 to 14) or quartering rcut changes no digit. So the bias is the march's.
- The small case's boundary ray reaches its least radius at x+ = 3.33 to 3.40, before the dust ends at 3.5. The exact event horizon
  shrinks until the dust ends. The mid case's moves toward 3.5 as h falls (3.43 to 3.46). The cause is open.
- The coordinator's Mac reproduces the h = 0.000625 runs to 9.6×10⁻¹⁰ (mid) and 1.8×10⁻⁷ (small) of 2 M1.

Consequences. #516's error bar for r_min (code 1's scatter over its finest three h) is of the size of this bias at a tenfold
shrink, and all five readings here lie above the truth. The last three floors of #523's width table (w3 = 0.025 to 0.00625) come
from holes that shrink 110 to 340 times, where the bias is not measured; the claim that strict proportionality fails there is
conditional on it; #546 measures it (below).

## #546: why code 1 reads a shrinking horizon high, and the bias at #523's sizes

Code `bh_vaidya_horizon.py`; raw `I546-mac` (criteria, controls, readings) and `I546-win` (aafd467f, the laptop's tiny-hole runs).
Output of record: `python3 bh_vaidya_horizon.py checkB --raw=$RAW/I546-win`. *Numerical evidence.*

- **The cause.** The exact event horizon of #522's planted spacetime is computed in ingoing Vaidya form by code that shares only the
  planted reference ray. Code 1's boundary ray sits 3×10⁻⁷ to 1.3×10⁻⁶ above it early on. Rays outside a horizon leave it at a rate
  of about (dv/dx+)/(4m), which grows as the hole shrinks, so that offset is amplified into the least-radius bias. Carried by the exact
  ray equation, it gives the bias of the hole that halves to 1 %. For the tenfold shrink it gives 2.1 to 2.4 times code 1's bias, so
  code 1 also errs, in the opposite direction, in the strong-field phase (the declared factor-2 test is not met).
- **The bias at #523's sizes.** Planted holes matched to #523's two smallest floors in shrink (2 M1 = 0.00107, 0.00182 from 0.6) and
  in shrink duration (dust half-width 0.0056, 0.0112, each halved and doubled) read high at #523's h, 0.0000390625:

| 2 M1 | half the matched width | matched width | twice the matched width |
|---|---|---|---|
| 0.00107 | +16.6 % | +24.7 % | +22.1 % |
| 0.00182 | +14.5 % | +11.4 % | +20.5 % |

  At h = 0.000078125 the same cases read +7.9 to +47.5 %, so the bias changes by up to 27 points between the two h and has not
  converged. By the rule declared before the runs (below +30 % at all three widths of the smaller hole), #523's ruling-out of
  strict proportionality stands. The matching of a Vaidya dust to the phantom pulse is an estimate: #523's spacetime is not Vaidya.
