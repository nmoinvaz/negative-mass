# κ r_S c₁ = −c/π at all 20 black universes of #212 (#310)

Code [static_c1_all.py](static_c1_all.py), output of record [static_c1_all_output.txt](static_c1_all_output.txt), assembled from negative-mass-raw `I310-rpi5/runs` (code commit b54e1f5); the criteria, written before the
runs of record, are in `I310-rpi5/README.md`. Builds on #301 ([static_c1_members.md](static_c1_members.md)), whose checks T1, T3, T4 and T7 are imported unchanged (T2 is its recipe, one member at a time), and on #212 ([README.md](README.md)) for the members.
Status words as in AGENTS.md: the identity is *proved* for the exact family (#301, Sec. 1 and S3) and every number here is *numerical evidence* or *checked symbolically* where stated. No sentence says a result is new.

**Conventions** as in #301: G = c = 1, r_S = R(ρ_h), κ = A′(ρ_h)/2 for the Killing field with A → 1, c₁ = δr(S) per unit δL of r = √L R, F = A + 1/L − 1 (#269), δM_ADM the Misner–Sharp mass at infinity.

## Answer

**κ r_S c₁ = −c/π holds at all 20 members of #212, and the slice code reads it at the five members it was asked to.** Closed forms at 40 digits: 7.4e-35 at worst (T1x). The double-precision constants of the slice code against
mpmath: 1.7e-15 at worst, except 6.0e-13 at c = −0.01 (T1; bar 1e-12). The first law dM = κ_ξ dA/(8π): 1.6e-18 at worst (T2). Θ_gen + r_S c₁ ≤ 1.5e-10 at c = −10, −3, −0.5, −0.1, −0.01 (T4; bar 1e-9). `rs_one` fails at every
c ≠ −1, by 3.1e-9 (c = −1.0001) to 0.86 (c = −0.01), and the miss equals 1 − 1/r_S.

```
20 members of #212 (c = −10 … −0.01; r_S = 1 at c = −1, 7.07 at c = −0.01)
├── all 20            S0 (symbolic), T0, T1, T1x, T2, T5
├── five              C0 (chart), T3 (not c = −10), T4, T7
│   └── c = −10, −3 (ρ_h > 1), c = −0.5, −0.1, −0.01 (c > −1)
└── the other 15      C0, T3, T4                      (extension, not in the issue)
```

| acceptance of the issue | result |
|---|---|
| κ r_S c₁ = −c/π to 1e-12 at all 20 | T1x (closed forms, 40 digits) ≤ 7.4e-35; T1 (double constants against mpmath) ≤ 1.7e-15 at 19 members, 6.0e-13 at c = −0.01; all 20 pass |
| dM = κ_ξ dA/(8π) to 1e-12 at all 20 | T2: \|ratio − 1\| ≤ 1.6e-18 at six L per member; M_MS against K L^{3/2}/3 the same |
| Θ_gen + r_S c₁ ≤ 1e-9 at the five | 1.5e-10 (c = −10), 7.6e-12 (−3), 1.1e-12 (−0.5), 4.5e-12 (−0.1), 1.2e-10 (−0.01); the other 15: ≤ 1.1e-11 |
| `rs_one` fails at every c ≠ −1 | T5: r_S := 1 misses by 1 − 1/r_S at 19 of 19 (3.084e-9 … 0.859), holds at c = −1; `--mutate=rs_one` fires T1 and T1x at all 19 and neither at c = −1 |
| each check has a `--mutate=` with a computed effect | 19 mutations, fired sets equal the declared ones, 20 of 20 with the unmutated run |

## 1. The members

Every row is computed from A(ρ) alone in mpmath (40 digits); the members agree with #212's table (Sec. 4) in ρ_h and κ at its six printed digits, 20 of 20. c₁ is per unit δL.

| c | ρ_h | κ | r_S | R′(ρ_h) | c₁ per δL | κ r_S c₁ = −c/π | T1x | T1 | T2 | r_S = 1 misses by |
|---|---|---|---|---|---|---|---|---|---|---|
| −10 | 4.197082126 | 0.116522027 | 4.314568156 | 0.9727699 | 6.3314730676 | 3.1830988618 | 1.6e-40 | 1.1e-15 | 1.6e-21 | 7.68e-01 |
| −3 | 1.118725239 | 0.351373688 | 1.500515299 | 0.7455607 | 1.8111804336 | 0.9549296586 | 1.7e-40 | 0.0e+00 | 5.2e-21 | 3.34e-01 |
| −2 | 0.621184460 | 0.470502300 | 1.177229856 | 0.5276662 | 1.1493627153 | 0.6366197724 | 4.2e-39 | 0.0e+00 | 7.9e-21 | 1.51e-01 |
| −1.5 | 0.339617129 | 0.551681679 | 1.056096489 | 0.3215777 | 0.8195005061 | 0.4774648293 | 9.5e-39 | 1.2e-16 | 1.0e-20 | 5.31e-02 |
| −1.1 | 0.075763281 | 0.620954146 | 1.002865931 | 0.0755468 | 0.5622641633 | 0.3501408748 | 2.6e-39 | 1.6e-16 | 1.4e-20 | 2.86e-03 |
| −1.01 | 0.007824140 | 0.635122950 | 1.000030608 | 0.0078239 | 0.5061746628 | 0.3214929850 | 2.3e-40 | 3.5e-16 | 1.6e-20 | 3.06e-05 |
| −1.001 | 0.000785097 | 0.636470902 | 1.000000308 | 0.0007851 | 0.5006169123 | 0.3186281961 | 0.0e+00 | 1.7e-16 | 1.6e-20 | 3.08e-07 |
| −1.0001 | 0.000078537 | 0.636604894 | 1.000000003 | 0.0000785 | 0.5000616856 | 0.3183417172 | 0.0e+00 | 0.0e+00 | 1.6e-20 | 3.08e-09 |
| −1 | 0.000000000 | 0.636619772 | 1.000000000 | 0.0000000 | 0.5000000000 | 0.3183098862 | 1.8e-41 | 0.0e+00 | 1.6e-20 | 0.00e+00 |
| −0.9999 | −0.000078543 | 0.636634649 | 1.000000003 | −0.0000785 | 0.4999383156 | 0.3182780552 | 0.0e+00 | 1.7e-16 | 1.6e-20 | 3.08e-09 |
| −0.999 | −0.000785699 | 0.636768459 | 1.000000309 | −0.0007857 | 0.4993832118 | 0.3179915763 | 1.8e-41 | 3.5e-16 | 1.6e-20 | 3.09e-07 |
| −0.99 | −0.007884329 | 0.638098238 | 1.000031081 | −0.0078841 | 0.4938377425 | 0.3151267873 | 2.0e-40 | 1.8e-16 | 1.6e-20 | 3.11e-05 |
| −0.95 | −0.040055221 | 0.643811061 | 1.000801889 | −0.0400231 | 0.4693179686 | 0.3023943919 | 9.5e-40 | 5.5e-16 | 1.7e-20 | 8.01e-04 |
| −0.9 | −0.081825521 | 0.650428427 | 1.003342123 | −0.0815530 | 0.4389793362 | 0.2864788976 | 1.6e-39 | 3.9e-16 | 1.7e-20 | 3.33e-03 |
| −0.7 | −0.271920411 | 0.668150714 | 1.036311107 | −0.2623926 | 0.3217981758 | 0.2228169203 | 1.5e-39 | 2.5e-16 | 2.2e-20 | 3.50e-02 |
| −0.5 | −0.524072973 | 0.660872569 | 1.129005084 | −0.4641901 | 0.2133076879 | 0.1591549431 | 2.2e-40 | 0.0e+00 | 3.1e-20 | 1.14e-01 |
| −0.3 | −0.926753836 | 0.601299801 | 1.363404809 | −0.6797349 | 0.1164811100 | 0.0954929659 | 6.0e-41 | 5.8e-16 | 5.2e-20 | 2.67e-01 |
| −0.2 | −1.284187864 | 0.532819192 | 1.627617421 | −0.7889986 | 0.0734087677 | 0.0636619772 | 4.5e-41 | 1.7e-15 | 7.9e-20 | 3.86e-01 |
| −0.1 | −2.024884917 | 0.409506238 | 2.258353145 | −0.8966201 | 0.0344189606 | 0.0318309886 | 3.2e-40 | 1.1e-15 | 1.6e-19 | 5.57e-01 |
| −0.01 | −7.002155621 | 0.140085871 | 7.073201774 | −0.9899556 | 0.0032124749 | 0.0031830989 | 7.4e-35 | 6.0e-13 | 1.6e-18 | 8.59e-01 |

T1x is |κ r_S c₁ + c/π|/(−c/π) from the closed forms (ρ_h by findroot, κ = A′(ρ_h)/2, c₁ = R_h/2 + R′_h/(2κ)); T1 is κ r_S c₁ from the double-precision class `Ellis2` against the 120-digit derivative of lim m_L; T2 is
max |ratio − 1| of κ_ξ dA/(8π)/dM over L = 0.5, 0.9, 1, 1.5, 2, 4, and it equals the deviation of M_MS(ρ = 1e20) from its limit K L^{3/2}/3 (the same figure at every member: 1.6e-18 at c = −0.01, where K/3 is small), so it measures the truncation at ρ = 1e20, not the law. T1 and T1x also hold K at the horizon,
κ R_h² + ρ_h = −2c/π, to the same figures. S0 (sympy) gives residual 0 for R²A″ = 2(A − 1) with c symbolic, and T0 finds A′ > 0 on [−30, 30] at the 20 members (smallest 4.7e-6 at c = −0.01, ρ = 30), so each has one simple horizon.

**The floor of T1 at small |c|.** c₁ = R_h/2 + R′_h/(2κ) is a difference of two terms, 3.54 and −3.53 at c = −0.01, and equals 3.2e-3: roundoff in the double constants is amplified 1.1e3 times, so T1 reads 6.0e-13 of its bar 1e-12 there
(1.7e-15 at c = −0.2). The identity at 40 digits holds to 7.4e-35. At c = −1e-3 and −1e-4 it holds in closed form to
6.3e-47 and 2.5e-45 (#339, [`static_c1_near0_339.md`](static_c1_near0_339.md)); the double constants read 1.5e-12 and 5.5e-11,
with a floor of 4.7e-15 |c|^−1.48 (largest over ±8 ulp of ρ_h), not 1/|c|. The 6.0e-13 at c = −0.01 is one sample of
4e-14 … 2e-12 over those last bits, so T1's bar 1e-12 is met there only by the last bit of ρ_h. A member with |c| ≲ 1e-2 needs
the closed-form check.

## 2. T4 at the five, and the other 15

The exact mode through the slice code (#301 Sec. 3), per unit δL; bars of #301 unchanged (1e-9 on c₁(S), Θ_gen + r_S c₁, c₁ = −Θ_gen/r_S and dm; 1e-6 on κ r_S c₁ and the cut extensions at ρ = 1e8). s from 0.05 to 1e5, 7 cuts.

| c | ρ_c | c₁(S) vs exact | Θ_gen + r_S c₁ | dm slice vs exact | dM exact | cut extensions vs κ r_S c₁ | C0 (chart) |
|---|---|---|---|---|---|---|---|
| −10 | 5.19708 | 4.8e-14 | 1.5e-10 | 3.2e-10 | 3.183098861838 | 7.1e-13 | 2.5e-10 |
| −3 | 2.11873 | 1.2e-16 | 7.6e-12 | 4.5e-12 | 0.954929658551 | 1.4e-13 | 1.1e-12 |
| −0.5 | 0.475927 | 0.0e+00 | 1.1e-12 | 3.2e-13 | 0.159154943092 | 2.5e-13 | 5.4e-13 |
| −0.1 | −1.02488 | 1.0e-15 | 4.5e-12 | 1.5e-13 | 0.031830988618 | 6.4e-13 | 1.4e-13 |
| −0.01 | −6.00216 | 4.6e-13 | 1.2e-10 | 8.0e-12 | 0.003183098862 | 6.7e-12 | 6.6e-13 |

The other 15 members (X): Θ_gen + r_S c₁ ≤ 1.1e-11 (c = −0.95), c₁(S) ≤ 1.4e-15, dm ≤ 1.6e-12, cut extensions ≤ 3.1e-13, chart ≤ 2.0e-12. T3 (ρ-form of the constraint, a(0) = −r_S, closed-form tail) passes at the 19 members where it runs, worst 5.1e-9
for the coefficient a at c = −0.01 (bar 1e-8; 1.6e-9 with the anchor at ρ = 1). T3 is not run at c = −10: its closed-form tail probes ρ = 3, inside the horizon (ρ_h = 4.197).
Θ_gen + r_S c₁ is largest at c = −10 (1.5e-10) and c = −0.01 (1.2e-10), the two members with the smallest κ (0.117, 0.140); the cause was not isolated.

## 3. The chart (what had to change to reach ρ_h > 1 and small κ)

`hs.KChart` anchors Π = 1 at ρ = 1 and sizes its lnE table by `pi_max` alone. Two consequences, both found in development:

- **ρ_h > 1.** At c = −3 and −10 the point ρ = 1 is inside the horizon: `lin.Chart` stops with "the corner must lie in the static region". The anchor Π = 1 is a gauge (Π → λΠ; E = A/(2κ²Π) and ρ_Π = A/(2κΠ) do not depend on it).
  `KChartRc` anchors at ρ_c = ρ_h + 1 at every member.
- **Small κ.** The table ends at ρ_hi = ρ_c + 1.25 p_max/√2 + 3 whatever κ is, and Π ≈ e^{2κ(ρ − ρ_h)} outside, so Π = 1e12 needs ρ_h + 27.6/(2κ). At c = −10 the table ends at 49.8 and the point sits at 104.1; at c = −0.01 38.6 and 89.5.
  Past its end `_solve_delta` returns the extrapolated cubic without an error. `KChartRc` sizes the table by κ (ρ_hi = 134.7 and 103.6), and C0 compares ρ(Π) with an mpmath quadrature of d ln Π/dρ = 2κ/A at Π = 1e-4 … 1e12 (21 charts, worst 2.5e-10 of 1e-9 at c = −10, Π = 1e-4;
  the double ρ_h of the chart is off by 8.0e-14 there and δ = ρ − ρ_h is 1.26e-4, a ratio of 6.3e-10: the same order, not isolated further).
- **The mutation `chart_short`** puts back `hs.KChart`'s table: C0 reads 5.4e-1 and 5.3e-1 at c = −10 and −0.01, T4 reads Θ_gen + r_S c₁ = 8.7e5 at c = −10, and nothing fires at the other 18 members, whose table is long enough.
- **Anchor independence (C1).** T4 at c = −1.5 with ρ_c = 3 gives Θ_gen + r_S c₁ = 2.6e-12; with ρ_c = 1.34 (the default here) 9.0e-12; #301 (ρ_c = 1) 4.5e-12.

## 4. Through the solver (T7), and the step

T4 has no step: the mode is closed form in Π. The step belongs to T7 (the exact mode as ray data through the Kruskal solver, amplitude 2e-3, Richardson of the last two steps). With the anchor at ρ_h + 1 the ladder of #301,
h = 0.005, 0.0025, 0.00125, 0.000625, suffices at all five; no member runs with a finer h. Error/scale falls by 4.00 at each halving at every member, and every bar of #301 holds (error/scale at the finest step ≤ 5e-2, the rest ≤ 1e-6):

| c | error/scale, h = 0.005 … 0.000625 | c₁ of the fit | δr(S) | Θ_gen | δM of the cuts vs exact | κ r_S c₁ vs δM of the cuts |
|---|---|---|---|---|---|---|
| −10 | 1.75e-06 … 2.73e-08 | 4.6e-14 | 4.5e-14 | 1.4e-10 | 1.4e-10 | 1.4e-10 |
| −3 | 2.38e-04 … 3.73e-06 | 3.5e-11 | 3.3e-12 | 9.3e-11 | 5.3e-11 | 3.8e-11 |
| −0.5 | 2.78e-03 … 4.34e-05 | 4.7e-10 | 4.8e-11 | 1.8e-10 | 5.4e-11 | 5.1e-10 |
| −0.1 | 1.10e-04 … 1.71e-06 | 1.3e-10 | 2.9e-11 | 2.3e-10 | 9.5e-11 | 2.3e-10 |
| −0.01 | 1.36e-06 … 2.13e-08 | 2.2e-11 | 2.7e-12 | 8.4e-09 | 5.2e-09 | 5.2e-09 |

**The finer h of #301 at c = −0.3 was the anchor.** In development run d1 (anchor at ρ = 1 for ρ_h < 0, as #301) T7 failed at c = −0.1 (error/scale 7.5e-2 of 5e-2, c₁ fit 8.6e-6) and at c = −0.01 (7.1e+2, c₁ fit 0.71), with ratio 4.00 at every halving: a
second-order error with a large constant, which scales with e^{−F} at S (10.9 at c = −0.3). With the anchor at ρ_h + 1, e^{−F}(S) is O(1) and the same ladder gives 1.7e-6 and 2.1e-8. This was shown at the five members, not at c = −0.3 itself.
Peak memory 0.55 GB (one T7 member); one T7 member takes 27 s.

## 5. Checks and mutations

All 146 checks of the run of record pass (`check` 184 s on one process, exit 0), `derive` 21 of 21 (3 s), `table` exit 0, every `.err` empty. The development baseline (d3) and the run of record give equal check lines apart from timings.
Nineteen mutations (17 of `check`, 2 of `derive`), each with the fired set declared in the raw README from development run d3 before the runs of record; in the runs of record the fired sets equal the declared ones (20 of 20 with the unmutated run).

| mutation | fires | note |
|---|---|---|
| `rs_one` | T1, T1x at the 19 with c ≠ −1; T4 at 15 members and C1; T7 at the five | not T4 at \|c + 1\| ≤ 1e-3 (miss ≤ 3.1e-7, under T4's 1e-6); T1 reads 3.1e-9 at c = −1.0001 |
| `ctl_true` | T5 at the 19 | the wrong-r_S arm holds when r_S is true: T5 can fail |
| `c1_noshift` | T1, T1x at the 19 with c ≠ −1 | silent at c = −1 (R′_h = 0); 6.6e-1 at c = −10, 1.2e-4 at c = −1.0001 |
| `cpi_off` | T1x at the 20 | −c/π with π truncated to 3.14159: 8.4e-7 |
| `kappa_off` | T1, T1x, T5 at the 20; T4 at the 20 and C1; T7 at the five | κ → 1.01 κ: 1.0e-2 everywhere |
| `law_norm`, `law_mass` | T2 at the 20 | ratio 1.4142 at L = 0.5; M_MS 6.2e-1 |
| `th_noF`, `th_nophi`, `dm_noT`, `jump_off`, `mode_khat`, `mode_dF0` | T4 at the 20 and C1, T7 at the five | all fire at c = −10 and −0.01 too |
| `th_asign`, `xform_p`, `xform_q` | the same, and T3 at the 19 | |
| `chart_short` | C0, T4 at c = −10, −0.01; T3 at −0.01 | Sec. 3 |
| `s_ode`, `a_flip` | S0; T0 at the 20 | `derive` |

Blind spots kept: `rs_one` is silent in T4's Θ_gen (a(0) = −r_S is in the chart) and in T5 (its wrong arm is r_S := 1); `chart_short` does not fire T7 (its data lie at Π ≤ 6).

## 6. Proposed text (the files are not touched here)

**`static_c1_members.md`.** Sec. 8, first bullet ("Any member but the four run. …"), replace by: *Done in #310 ([static_c1_all.md](static_c1_all.md)): κ r_S c₁ = −c/π holds at all 20 members of #212 (closed forms to 7.4e-35, the double constants of the slice
code to 6.0e-13, the first law to 1.6e-18) and through the slice code at c = −10, −3, −0.5, −0.1, −0.01 to 1.5e-10 (Θ_gen + r_S c₁), at the other 15 to 1.1e-11; r_S := 1 misses by 1 − 1/r_S at every c ≠ −1.* Sec. 9, task 1: done in #310.
In the Answer, "checked at c = −1, −1.5, −0.3 and on Schwarzschild" gains "and, in #310, at the other 17 members".

**`README.md`** (this directory), Result, the bullet ending "… (numerical evidence).": after "and c₁ = δM_ADM/κ (numerical evidence)" insert: *At c = −1; at every one of the 20 members κ r_S c₁ = δM_ADM = −c/π per unit δL of the exact static family r = √L R
(proved, #301; checked at the 20 members in #310, with r_S = R(ρ_h) from 1 to 7.07).*

**Paper IV, `paper/4-black-universes/main.tex`** (read only), "The static coefficient": replace "At $c=-3/2$ and $-3/10$, where $r_S\ne1$, the identity misses by $5.31\times10^{-2}$ and $2.67\times10^{-1}$ if $r_S$ is set to
$1$." by

```
The identity holds at all 20 members of Table~\ref{tab:members}, with $r_S=R(\rho_h)$ from $1$ to $7.07$ (closed forms at 40 digits; the slice code at
$c=-10$, $-3$, $-1/2$, $-1/10$ and $-1/100$ to $1.5\times10^{-10}$). If $r_S$ is set to $1$ it misses by $5.31\times10^{-2}$ at
$c=-3/2$, $2.67\times10^{-1}$ at $c=-3/10$ and $8.6\times10^{-1}$ at $c=-1/100$.
```

(`paper_numbers.py` has 144 strings from #301; the new numbers 7.4e-35, 1.5e-10, 8.6e-1 are not among them.)

## 7. Discrepancies and changes made during the work

- #301's raw README says "The chart of #248 has Π = 1 at ρ = 1 for every Ellis member". It cannot be built at ρ_h ≥ 1 (c = −3, −10), and its table is too short for Π = 1e12 at c = −10 and −0.01 (Sec. 3). The stock charts were not changed; `KChartRc` is in this script.
- The task text said T4 may need a finer h at members with c nearer 0 or larger ρ_h. T4 has no step; T7 does, and the failures I saw were the anchor's (Sec. 4).
- T5 of #301 asks for a miss above 1e-3, which cannot hold at |c + 1| ≤ 1e-3 (r_S − 1 < 1e-3). Here the bar is the exact prediction 1 − 1/r_S (to 1e-9 relative) and a miss above 1e-12.
- T2 of #301 prints |ratio − 1| rounded to double (0.0); here it is taken from the 120-digit value.
- T3 is not run at c = −10. T7, X and C1 are not in the issue; they are reported and held to #301's bars.
- The d3 `check` runs used the working file before the `derive`, `DECLARED` and `mutations` additions; the check code is the same and the run of record equals d3's baseline.

## 8. What this does not show

- Members between the 20 values. The identity is proved for the closed form at every c < 0 with a simple horizon (S0, S3 of #301); T0 checks A′ > 0 only at the 20.
- The double-precision constants at |c| ≪ 0.01 (Sec. 1); a member there needs T1x.
- T4 is the exact mode, not evolved data. T7 runs the exact mode through the solver at five members; the classes A0, A1R, A1L (#248, T8 of #301) were not run at the new members.
- That c₁ is the whole story where c₂ is pure gauge: the area growth of the event horizon at R′(ρ_h) ≠ 0 is #301's task 2 and was not touched.
- The literature reading of the first law (#301's task 3).

## 9. Recommended tasks

1. **A guard in `hs.KChart` and an anchor argument.** *What:* raise when Π is beyond the table of `lin.Chart`, and give `hs.KChart` the anchor ρ_c and a table sized by κ (the code of `KChartRc`). *Why:* the stock chart returns an extrapolated cubic
   without an error past its table (C0: 5.4e-1 at c = −10) and cannot be built at ρ_h ≥ 1. *Acceptance:* `chart_short` becomes an exception at c = −10 and −0.01; C0 ≤ 1e-9 with the stock class at the five. *Depends on:* #310.
2. **#248's classes at the five.** *What:* T8 (A0, A1R, A1L, G through the solver) at c = −10, −3, −0.5, −0.1, −0.01 with the anchor ρ_h + 1. *Why:* T7 ran the exact mode only. *Acceptance:* Θ_gen + r_S c₁, δr(S) − c₁ and κ r_S c₁ − δM of the cuts ≤ 1e-6 of max(|c₁|, 1e-5)
   as in #301. *Depends on:* #310.
3. *Done in #339.* **The first-law identity at |c| ≪ 0.01.** *What:* T1x at c = −1e-3, −1e-4 and the double-constant floor of T1. *Why:* Sec. 1: the floor rises as 1/|c|. *Acceptance:* T1x ≤ 1e-12 and T1's measured floor reported. *Depends on:* #310.

## Coordinator's review (2026-11-28)

- **Scope.** The branch writes `static_c1_all.py`, `.md` and `_output.txt`, the files the issue names.
- **Rerun on the Mac** (raw `I310-mac-review`): `derive` 21 of 21, `check` 146 of 146 and `table`, all exit 0, with the same verdicts
  as the output of record, check for check. Roundoff-level values differ between the Mac and rpi5 (Θ_gen + r_S c₁ at c = −0.01: 1.9e-10
  against 1.2e-10, bar 1e-9). Float64 ODE runs are expected to differ that way, and the conclusions are equal.
- **Independent check** (`ind310.py`, the coordinator's ind301 taken to the 20 members, closed forms at 30 digits): κ r_S c₁ = −c/π to
  1.5e-28, the first law to 3.9e-31, and r_S := 1 misses by |1 − 1/r_S| at every c ≠ −1 (3.08e-9 at c = −1.0001, 0.859 at c = −0.01).
  The mutations `no-shift` and `rs-one` fire.
- **Applied.** `static_c1_members.md` (Sec. 8 and task 1), the black-universe README, and Paper IV's "The static coefficient", with
  `paper_numbers.py` at 151 strings and the mutation `t4_10`.
- **Follow-ups.** Recommended tasks 1 to 3 are #337, #338 and #339.

## 10. Reproduce

From this directory, `~/Source/negative-mass-venv314/bin/python`, one thread:

```
static_c1_all.py derive [--mutate=s_ode|a_flip]                                             # S0 and T0, 3 s
static_c1_all.py check [--only=T1,T1x,T2,T5,C0,T3,T4,T7,X,C1] [--members=-10,-3,..] [--mutate=NAME]     # 146 checks, 3 min
static_c1_all.py table [--members=..]                                                         # the numbers of Sec. 1, 2 and 4, 3 min
static_c1_all.py mutations DIR PREFIX                                                         # fired sets of DIR/PREFIX<name>.log against the declared ones
```

`NAME` is one of `rs_one ctl_true c1_noshift cpi_off kappa_off law_norm law_mass th_noF th_nophi th_asign dm_noT jump_off xform_p xform_q mode_khat mode_dF0 chart_short`.
`static_c1_all_output.txt` is `derive`, `check`, `table` and `mutations` of the runs of record (`I310-rpi5/runs`, code commit b54e1f5), in that order.
