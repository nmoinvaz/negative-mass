# G's prompt branch past level 0, to x⁺ = x⁻ = 30 (#381)

Script `settled_mass_prompt_late.py` (runner `negative-mass-mac-i381-me`), output of record
`settled_mass_prompt_late_output.txt` (`analyze`, then the two post hoc readings `depth` and `sides`). Raw `I381-mac`
(negative-mass-raw): the README declares the class rules, the checks, their bars and every `--mutate=` before any record
run (commit e5a7d22a); the post hoc readings are declared in it after the eight records were read, and are marked so
below. Follows #287 (`settled_mass_prompt.md`).

**Family G at B = 0.175 and 0.2 is an expanding throat to x⁺ = x⁻ = 30 on both sides of p*ₕ (δ = 1e-8) and at both h
(numerical evidence): one short trapped stretch (x⁺ 3.65 to 5.06 and 3.68 to 4.75), r₋ > 0 on r₊ = 0 from there to where
that curve leaves the top of the grid at x⁺ ≈ 10.1 to 10.3 (r₋ = +0.705), and a throat radius that grows to 17.2 to 17.9
at the corner of the grid, with no dead cell. The m and p tables agree to 2e-5 in r₋: dn's collapse/expansion split at
p*ₕ is one cell crossing the trapped tolerance 1e-2 by 6e-8, so at B = 0.175, 0.2 p*ₕ marks the depth of a transient
trapped region, not a change of fate.**

## Method

- #287's member (family G, D = 4, a = 1, nf = 4) at B = 0.175, 0.2 and A = p*ₕ ∓ 1e-8 (#266's bisections), on the square
  [0, 30]² at h = 0.01 (N = 3000) and 0.005 (N = 6000), `dn.evolve(store=True, stop=False, rcut=0.05, fcut=1e300)`. Side
  m is the collapse side, side p the expansion side; dn's first event is a collapse on m and an expansion on p at all
  four (B, h) (E1).
- Every + to − zero of r₊ along x⁻ between alive nodes is recorded with r, r₋ and e^{−f} (node differences, as
  `ind287.py`). The throat locus is the minimum of r on each slice i + j = s with no dead node.
- Classes, rules declared first: LT (one stretch, trapped to the last crossing, the end `reaches` or `top`), ET (at most
  one stretch, r₋ > 0 on every crossing from its end + 0.5, the end not `dead`, throat growing and reaching the grid),
  RC (two or more stretches), U (anything else, with the reason). A stretch is r₋ < −1e-3 at x⁺ > 2, gaps ≤ 0.5 merged,
  length ≥ 0.1.

## Results

| B | h | side | class | trapped stretch (x⁺) | crossings end (x⁺, cause) | r₋ at the end | throat r at the corner (t) | dead cells |
|---|---|---|---|---|---|---|---|---|
| 0.175 | 0.01 | m | ET | 3.650 to 5.060 | 10.310, top | +0.7051 | 17.846 (37.2) | 0 |
| 0.175 | 0.01 | p | ET | 3.650 to 5.060 | 10.310, top | +0.7051 | 17.846 (37.2) | 0 |
| 0.175 | 0.005 | m | ET | 3.645 to 5.040 | 10.270, top | +0.7051 | 17.885 (37.2) | 0 |
| 0.175 | 0.005 | p | ET | 3.645 to 5.040 | 10.270, top | +0.7051 | 17.885 (37.2) | 0 |
| 0.2 | 0.01 | m | ET | 3.680 to 4.750 | 10.060, top | +0.7052 | 17.222 (36.1) | 0 |
| 0.2 | 0.01 | p | ET | 3.680 to 4.750 | 10.060, top | +0.7052 | 17.222 (36.1) | 0 |
| 0.2 | 0.005 | m | ET | 3.675 to 4.750 | 10.055, top | +0.7052 | 17.235 (36.1) | 0 |
| 0.2 | 0.005 | p | ET | 3.675 to 4.750 | 10.055, top | +0.7052 | 17.235 (36.1) | 0 |

- **Where the information ends.** Not at dead cells: no record has one (r never falls below 0.05). The r₊ = 0 curve
  leaves through the top edge x⁻ = 30 (its last crossing has x⁻ = 29.77 to 29.96), so r₋ on r₊ = 0 is read to x⁺ = 10.06
  to 10.31, not to 30. No column x⁺ > 10.31 has a + to − zero of r₊ on x⁻ ∈ [0, 30], so no second trapped stretch (RC)
  on that rectangle. Beyond x⁻ = 30 the curve is not measured. To x⁺ = 30 the evidence is the throat radius, which grows
  over the last 5 units of t at slope 0.65 (B = 0.2) and 0.66 (B = 0.175) and reaches the corner.
- **Against #287 (C1, C2).** The stretch agrees with #287's map within 2h + 1 % at all four (B, h); r₋ > 0 on every
  crossing from the stretch's end + 0.5 to x⁺ = 8 (minimum +0.0150 at B = 0.175 h = 0.01, +0.0219 at B = 0.2).
- **The two h agree (bar declared first).** HA1 same class in all four pairs. HA2 stretch ends within 0.20 (B = 0.175)
  and 0.07 (B = 0.2) of the bar max(2 %, 0.03). HA3 the end of the crossings, `top` at both h (x⁺ 10.31 and 10.27; 10.06
  and 10.055). HA4 the throat radius at the last common t, relative 1.78e-3 (B = 0.175) and 4.56e-4 (B = 0.2) against 2
  %. HA5 the t at which the throat radius first exceeds 1.5 is 11.13 and 11.08 (B = 0.175), 10.356 and 10.344 (B = 0.2)
  against max(2 %, 0.1).
- **Cost.** Each record took 7 to 44 s wall. Peak resident set size (`/usr/bin/time -l`, GiB): 1.69 at h = 0.01, 5.3 to
  6.3 at h = 0.005 (6.27 for the pilot; the issue's 6.73 GB is the same number in decimal GB). The pilot's 120 min stop
  condition was not reached.

## Checks and controls

46 checks, none failed (`analyze`). Each has a mutation that fails it in development (README table).

| id | what | reading | mutation that fails it |
|---|---|---|---|
| P1 | planted Schwarzschild r_h = 4, x⁺ to 30, is LT | LT, X_end 29.99 (h = 0.01), 29.995 (0.005) | `rm_sign`, `rp_sign` |
| P2 | its r₋, r, x⁻ against the exact horizon | r₋ 7.2e-4 and 1.8e-4 relative | `rm_sign`, `xp_scale`, `rm_onesided`, `rm_order1` |
| P3, P3b, P3c | planted Roberts, r₋ = 0.308957, is ET, second order | ET, 6.6e-3 and 1.65e-3, ratio 3.97 | `rm_sign`, `rm_order1` |
| P4 | planted Schwarzschild r_h = 1 loses its horizon to dead cells | U, X_end 22.29, end `dead`, 3 cells | `alive_off` |
| E1, D1, TH1 | first events; member rays equal #287's bit for bit; throat reader equals `dn.throat_min` | pass | `side_swap`, `family_B`, `throat_nodead` |

`rm_sign` turns P1's verdict from LT and fails P2 to P3c, C1 and C2 as well (acceptance 3). A mutation that fires no
check would have been reported; none was left (`dev/logs/`).

## Post hoc: what p*ₕ is at B = 0.175, 0.2 (declared after the records were read)

Not in the declared table. The records show the same outcome and nearly the same tables on both sides, yet dn's first
event differs.

- **`sides`.** Largest difference between the m and p tables, same columns: 2.0e-3 (B = 0.175) and 8.7e-4 (B = 0.2) in
  x⁻, 2.1e-5 and 8.7e-6 in r₋, 5.0e-5 and 2.1e-5 in the throat radius. The same reader's h = 0.01 against h = 0.005
  differs by 1.4e-2 and 3.3e-3 in r₋ on x⁺ ∈ [2, 9]: the sides differ by two to three orders less than the grids do.
- **`depth` (DP, passes at all 8, fails under `tol_off` and `side_swap`).** dn's collapse event needs a cell with r₊ <
  −tol and r₋ < −tol, tol = 1e-2. With q the minimum over alive cells of max(r₊, r₋): q = −0.010000056 to −0.010000064
  on every side m (one cell below −tol) and −0.009999936 to −0.009999944 on every side p (none), the same deepest cell
  on both sides. Both sides have the same trapped region (463 to 1799 cells, by B and h). The bisected p*ₕ is the flip
  of that depth test.

Status: *numerical evidence*, at B = 0.175, 0.2, δ = 1e-8 only. It does not say what happens at larger δ.

## What it changes

- #287's "no lasting apparent horizon" stands and is extended: past level 0 the collapse side stays without one to x⁻ =
  30, and the expansion side has the same trapped stretch.
- #286's end of the stall is bracketed by dn's fate test, which at B ≥ 0.16 reads the depth of a transient trapped
  region. Whether it marks a change of fate is open (task 1).
- Paper V's "above B ≈ 0.16 the threshold has no stall" holds as a statement about the stall. "Prompt collapse" there is
  the first trapped cell.

## Proposed text (not applied)

**`settled_mass_prompt.md`**, replace "Level 0 ends at x⁺ ≈ 8.3 to 9.2. Whether a trapped region forms again later is
not measured." by:

> Past level 0 (#381, `settled_mass_prompt_late.md`; *numerical evidence*): at B = 0.175, 0.2, h = 0.01 and 0.005, p*ₕ ∓
> 1e-8, the grid to x⁺ = x⁻ = 30 has one trapped stretch, then r₋ = +0.705 on r₊ = 0 up to the top of the grid (x⁺ ≈
> 10.1 to 10.3), and a throat radius that grows to 17.2 to 17.9. Both sides are an expanding throat; their tables agree
> to 2e-5 in r₋.

and mark recommended task 1 done (#381). Rewrite task 2: "classify p*ₕ ∓ δ for δ up to 1e-2 by the lasting fate (this
note's reader); p*ₕ ∓ 1e-8 do not differ".

**`settled_mass_b.md`**, after the "*Update from #287*" sentence (line 127) and in its task 4:

> *Update from #381*: both sides at B = 0.175, 0.2 are an expanding throat to x⁺ = x⁻ = 30 and differ by 2e-5 in r₋ on
> r₊ = 0. dn's collapse event there is one cell with r₊, r₋ < −1e-2 at p*ₕ − 1e-8 (q = −1e-2 − 6e-8) and none at p*ₕ +
> 1e-8: p*ₕ is the depth threshold of a transient trapped region.

**`critical_ghost.md` §1.3**, after the "*Update from #287*" bullet (line 323):

> *Update from #381* (`wormhole_evolution/settled_mass_prompt_late.md`; *numerical evidence*): both sides at B = 0.175,
> 0.2 expand to x⁺ = x⁻ = 30. The threshold p*ₕ above the stall is where dn's trapped-cell test (|r±| > 1e-2) first
> fires, not a change of fate.

**Paper V** (`main.tex` line 482), after "Above $B\approx0.16$ the threshold has no stall, and the chain does not
apply.":

> There the collapse side forms a trapped region that ends at $x^+\approx5$, and both sides at $B=0.175$ and $0.2$
> expand to $x^+=x^-=30$ with a throat radius of $17$ to $18a$
> (\texttt{notes/wormhole\_evolution/settled\_mass\_prompt\_late.md}). The bisected threshold there is the depth at
> which a trapped cell passes $|\partial_\pm r|>10^{-2}$, not a change of fate.

## Wider squares (#386)

Script `settled_mass_prompt_wide.py` (coordinator), output `settled_mass_prompt_wide_output.txt`; runs on surface-laptop-4, raw
`I386-win` (215914ea). At h = 0.02, the squares X = 30, 60, 100 for B = 0.175, 0.2 and both sides:

| B | curve end x⁺ (X = 30, 60, 100) | r₋ at the end (X = 100) | class |
|---|---|---|---|
| 0.175 | 10.60, 11.28, 11.80 | +0.7068 | ET at every X and side |
| 0.2 | 10.08, 10.80, 11.36 | +0.7068 | ET at every X and side |

- The r₊ = 0 curve runs nearly along x⁻ and leaves every square through its top edge, with r₋ ≈ +0.705 and no dead cell.
- On the common square the X = 60 and 100 crossings equal X = 30's exactly (OV, 8 of 8). The planted Schwarzschild at X = 100 is LT.
  The mutation `ov_shift` fails OV.
- Coordinator's independent check (`I381-mac-review/ind381.py`, dn's numpy kernel): the X = 30, h = 0.02 crossings agree with
  #386's to 1.1e-11 to 4.6e-11 in r₋, and every run has one trapped stretch, then r₋ > 0.

## Discrepancies and limits

- The r₊ = 0 curve leaves the grid at x⁺ ≈ 10.1 to 10.3, so the acceptance wording "the outcome at x⁺ = 30" is carried
  by the throat radius there and by the absence of any + to − zero of r₊ on x⁻ ≤ 30 beyond; r₋ on r₊ = 0 past x⁻ = 30 is
  not measured.
- The post hoc `depth` and `sides` readings are not declared checks. `depth` reproduces dn's own event rule from the
  cell fields.
- Only δ = 1e-8, B = 0.175, 0.2, D = 4. The other recommended B (0.165) was not run.
- Peak memory is quoted in GiB here and GB in the issue's first post.

## Recommended tasks

1. *The fate against δ above the stall.* What: at B = 0.175, 0.2 classify A = p*ₕ ∓ δ for δ = 1e-6, 1e-4, 1e-2 with this
   reader (`run` takes the side and the p*ₕ offset from `member_data`; a δ option is the one change). Why: at 1e-8 both
   sides are the same, so the fate boundary, if there is one, is elsewhere. Accept: class per δ and side at two h, a
   planted LT among them. Depends: #381.
2. *The r₊ = 0 curve past x⁻ = 30.* What: squares X = 60 and 100 at h = 0.02 (N = 3000, 5000; the N² scaling gives about
   2 and 5 GiB), reading r₋ on the curve to its end. Why: r₋ = +0.705 is read where the curve leaves the grid; whether
   it stays positive is not measured. Accept: the curve's end cause and r₋ to it, and agreement with this note's X = 30
   values on the common part. Depends: #381.
