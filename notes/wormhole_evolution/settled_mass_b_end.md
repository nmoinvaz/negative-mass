# The end of family G's stall in B, and the settled mass up to it (#286)

Issue [#286](https://github.com/nmoinvaz/negative-mass/issues/286). D = 4, family G. It extends [`settled_mass_b.md`](settled_mass_b.md)
(#266) in two directions. The runs were made on the Windows laptop (surface-laptop-4), and the scripts and analysis are the
coordinator's. Status words as in AGENTS.md: every number is **numerical evidence**.

- **Scripts.**
  - [`settled_mass_b_stall_jobs.py`](settled_mass_b_stall_jobs.py): #266's `stallscan`, one (h, B) per group.
  - [`settled_mass_b_x40.py`](settled_mass_b_x40.py) and [`settled_mass_b_x40_jobs.py`](settled_mass_b_x40_jobs.py): #266's
    driver with X = 40 and dxp = 18.
  - [`settled_mass_b_x40_analysis.py`](settled_mass_b_x40_analysis.py): output
    [`settled_mass_b_x40_analysis_output.txt`](settled_mass_b_x40_analysis_output.txt), exit 0.
  - The stall-scan tables: [`settled_mass_b_end_gains.txt`](settled_mass_b_end_gains.txt), stages 1 and 2, written by the raw
    folder's `gains_table.py`.
- **Raw.** negative-mass-raw `I286-win`: the README with the method, the criteria and the stages, each written before its runs;
  `runs/`; `coordinator_dry/`.

## Answer

**The stall ends between B = 0.156 and 0.157 at the two finest h (0.005 and 0.0025), and #266's relation holds up to it.**
- **Part 2.** The lifetime gain T(∓1e-8) − T(∓1e-6) is 4.4 to 5.8 (a stall) or 0.00 to 0.25 (prompt), with nothing between.
  The last stall and first prompt B on a 0.001 grid:

  | h | last stall | first prompt |
  |---|---|---|
  | 0.02 | 0.159 | 0.160 |
  | 0.01 | 0.160 | 0.161 |
  | 0.005 | 0.156 | 0.157 |
  | 0.0025 | 0.156 | 0.157 |

  The bracket is not monotone in h: it moves up by 0.001 from h = 0.02 to 0.01, then down by 0.004, and the two finest agree.
  Nothing is extrapolated to h → 0.
- **Part 1.** With X = 40 and dxp = 18, B = 0.15 and 0.155 bisect to hi − lo ≤ 5.7e-15, and the chain reaches its limit.
  #266's relation M/r_th − M₀ = aγ₁ + bγ₁², refitted at each h on its four B, predicts them within the bar of 6e-5:

  | h | a, b | B = 0.15 (γ₁ = 0.1067) | B = 0.155 (γ₁ = 0.1132) |
  |---|---|---|---|
  | 0.01 | 0.20291, 0.85021 | −2.12e-5 | −3.99e-5 |
  | 0.005 | 0.20270, 0.85339 | −9.60e-6 | −1.97e-5 |

  The fit ended at γ₁ = 0.075 (B = 0.125), so this extrapolates by a factor of 1.5. The error is negative (the relation
  predicts low), it grows with B, and it is smaller at the finer h.

## Checks

| check | result |
|---|---|
| part 2 control: classification at the six B #266 also ran | equal at all six (five bit for bit; h = 0.005, B = 0.155 has equal T and gains, and p*ₕ one bisection step from #266's row) |
| part 2: every bisection hi − lo ≤ 1e-12 | 26 of 27; h = 0.01, B = 0.160 stops "static through X" at 2.3e-12, bit for bit #266's stored row, and is a stall either way |
| part 1 RUNS | five groups: hi − lo ≤ 5.7e-15, no stop, every chain at its limit |
| part 1 CTRL: the laptop's B = 0.1, h = 0.01 against #266's | plateau +2.2e-6, r_th −2.3e-9, γ₁ +3.6e-10 (bars 2e-5, 1e-5, 1e-6) |
| part 1, the wrapper at a stalling B (Mac) | X = 40 and dxp = 18 reproduce #266's B = 0.1, h = 0.01 bisection, chain and member bit for bit |
| PLANT, REL | pass; the mutations ctrl_h, b11 and runs_tol each fail their own check (dry folder of #266's runs) |

## What this does not show

- The relation is a one-parameter family in B (#266). B = 0.15 and 0.155 test its extrapolation along that curve, not its
  dependence on γ₁ and r_th separately.
- Above the end the threshold is prompt: a horizon forms at T ≈ 5.4 on the collapse side. #266 noted that this is a different
  kind of threshold, and it is not studied here. *Update from #287* (`settled_mass_prompt.md`): the trapped region there does not
  last at δ = 1e-8, so whether the bisected p*ₕ above the end separates black-hole formation from expansion is open.
  *Update from #382* (`settled_mass_prompt_fate.md`; *numerical evidence*): above the end p*ₕ is not the fate threshold. The ET
  edge is 0.5 % (B = 0.175) and 0.9 % (B = 0.2) below it, and below the edge a trapped region lasts to the dead cells on X = 30
  (RC, then LTd).
  *Update from #395* (`settled_mass_prompt_edge.md`; *numerical evidence*): the ET edge of G (D = 4, X = 30) is within the
  bisection's width (2e-9) of p*ₕ where the gains at the edge read the stall (B = 0.155 at both h, 0.16 at h = 0.01) and 7.6e-4
  to 9.5e-3 below it where they read prompt (B = 0.16 at h = 0.005, B ≥ 0.1625). By the declared rule it first exceeds its
  h-difference at B = 0.1625; per h it leaves p*ₕ between 0.16 and 0.1625 (h = 0.01) and between 0.155 and 0.16 (h = 0.005),
  the grid intervals of #286's stall end. *Update from #410* (`settled_mass_prompt_edge_grid.md`): on #286's 0.001 grid it leaves p*ₕ
  between B = 0.156 and 0.157 (h = 0.005) and between 0.160 and 0.161 (h = 0.01), the same intervals as the stall's end, and the gains
  agree with the edge in every cell.
  *Update from #411* (`settled_mass_prompt_edge0025.md`; *numerical evidence*): at h = 0.0025 the ET edge of G (D = 4, X = 30) is within
  1.0e-9 of p*ₕ at B = 0.155 and 0.156 (gains 4.47, 5.62 and 4.50, 5.65: stall) and 1.09e-4 and 1.29e-4 below it at B = 0.157 and 0.158
  (gains 0.00, 0.25 and 0.01, 0.22: prompt). It leaves p*ₕ between B = 0.156 and 0.157, the interval of the stall end at that h, and the
  gain class agrees with the edge in every cell. *Update from #397*: at B = 0.175 and 0.2 the edge lies 5.51e-3 and 9.57e-3 below p*ₕ at
  h = 0.0025, and the change from h = 0.005 (1.50e-4, 4.06e-5) is smaller than from h = 0.01 to 0.005 (2.60e-4, 1.14e-4).
  *Update from #394* (`settled_mass_prompt_x60.md`; *numerical evidence*): the ET edge of G at B = 0.175 and 0.2 is unchanged by
  doubling the square (X = 60, h = 0.01) to 1e-10 in A, and no ET point shows a trapped stretch after x⁺ = 30.
  *Update from #396* (`settled_mass_prompt_gap.md`; *numerical evidence*): below the ET edge the mass of the last trapped stretch is not
  a settled mass: it rises toward the edge (M = 0.61 at d = 1e-13, B = 0.175; 0.69 at B = 0.2; a logarithm and a small negative power fit
  equally) and is at least 0.52 everywhere. At the stall edge B = 0.155 it reads 0.529 over 6 decades, a slope not told from zero.
  *Update from #470* (`settled_mass_prompt_gap470.md`): read to d = 1.9e-13 at B = 0.155 it is still LIMIT by the declared bar, but at
  0.551, 0.022 above the earlier window; at B = 0.175 and 0.2 the two h give the same M_gap to 1.1e-3 and 2e-4 in the edge's last decades.

## Proposed text (coordinator)

`settled_mass_b.md`, "Where the stall ends": add "Bracketed to 0.001 at four h in #286 (`settled_mass_b_end.md`): (0.159, 0.160),
(0.160, 0.161), (0.156, 0.157), (0.156, 0.157) at h = 0.02, 0.01, 0.005, 0.0025. B = 0.15 and 0.155, run to the chain's limit with
X = 40, are predicted by the relation within 4.0e-5."
