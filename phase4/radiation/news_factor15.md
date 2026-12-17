# #15: the factor −2 between the linearized and Bonnor–Swaminarayan news

Status: done, 2026-12-17 (branch wip/i15-news-factor). The result section is at the end; the pass criteria below are as
written before the runs, with the changes after the first linear run listed under "Changes after the first linear run".

## Pass criteria (written before any of the scripts ran)

All scripts use mpmath at 150 digits, exit 0 when every check holds and 1 when any fails, and have `--mutate=NAME`
options that must make the named check fail (exit 1). A mutation that fires nothing exits 2.

| ID | Script | Check | Pass |
|----|--------|-------|------|
| V1 | `news_factor15_vacuum.py` | The BS metric as printed, eqs. (18)–(20) of gr-qc/9806114, has Ricci = 0 at 6 random events (3 with z² > t², 3 with z² < t²), ε = 0.3 and h = 1 | max abs Ricci component < 1e-40 |
| V2 | same | Elementary flatness on the axis, λ + μ = 0 at ρ → 0, in the three axis segments (inside the inner hyperbola, in the gap, outside) | each < 1e-30 |
| V3 | same | Asymptotic flatness: μ and λ → 0 as R → ∞ | each < 1e-10 at R = 1e12 |
| V4 | same | Planted: Curzon metric (ψ = −m/R) has Ricci = 0 and Komar mass m | Ricci < 1e-40, Komar within 1e-8 of m |
| X1 | `news_factor15_extract.py` | Planted: the Riemann-based extraction c,uu = lim r R_{tθ̂tθ̂} on the TT field of a time-dependent quadrupole returns the known news c = Q̈^{TT}_{θ̂θ̂} (signature +−−−, g = η + h) | relative error < 1e-8 at 8 (u, θ) points |
| N1 | `news_factor15_direct.py` | c,uu from the O(ε³) part of the exact BS metric vs ∂_u of PP's printed c,u | ratio constant over 12 (u, θ) points to 1e-8; the value of the ratio is the measurement |
| N2 | same | O(ε²) part of the metric vanishes, and the O(ε⁴) part is smaller than the O(ε³) part by ε | at ε = 1e-20 and 1e-21 the coefficient c,uu/ε³ agrees to 1e-15 |
| N3 | same | news of one BS ring (a₂ = 0) per unit ring charge, n(A; u, θ), and the decomposition of the BS news into ring charge Q = Σ aᵢ and ring dipole P = a₁(A₁ − A₂) | decomposition reproduces N1 to 1e-8 |
| L1 | `news_factor15_source.py` | The pair of point masses with PP's m⁽ⁱ⁾ expanded about one worldline: monopole M′ = M + D/a and dipole D, against the ring charge Q and ring dipole P of N3 | identities hold exactly (sympy) |

If N1 gives a constant ratio r₁ ≠ 1, the printed PP news does not follow from the printed PP metric with Bondi's
definition of c, and that is the cause. If N1 gives 1, the cause is on the linearized side and L1 and the comparison of
the two source descriptions decide it. N1 and N3 are measurements, not tests of a prediction.

## Follow-up criteria (added after N0–N3 ran, before the scripts below ran)

N0–N3 were run first. Result of that run: the news read from the printed BS metric is −1 × PP's printed news, a constant
ratio with spread 1e-17 over 12 points (`news_factor15_direct_output.txt`). So PP's printed news follows from PP's
printed metric, and the factor 2 is not in that step. The linearized single branch is also −1 × printed, and the
linearized sum of both branches is −2 × printed. The checks below test the linearized side by a route that shares nothing
with the repo's pole-dipole code or with the Weyl metric: retarded integrals of T^{zz} over explicit sources.

| ID | Script | Check | Pass |
|----|--------|-------|------|
| P1 | `news_factor15_linear.py` | Planted: one Weyl ring of charge a (N3b's n(A; u, θ)) against the retarded-integral news of its linear source: a point mass m = a/A on each branch plus a string of tension m/A running outward from each particle along the axis | relative difference < 1e-8 at 12 (u, θ) points; if it fails the ring-to-source dictionary is wrong and nothing below is used |
| P2 | same | Free dumbbell with PP's masses m⁽¹⁾, m⁽²⁾ on both branches plus the strut between the two particles (tension fixed by force balance, `m1/A1 = −m2/A2` checked) against the exact BS news from N1 | relative difference < 1e-8 at 12 points |
| P3 | same | Measurement: one branch of the dumbbell against the repo's single pole-dipole pair (`linearized_news.py` formula), pointwise ratio, and the boost charge of the dumbbell (points, strut) against D = m d | values reported; no pass bar |

Mutations: `string_sign`, `drop_strut`, `m_swap`, `mirror_off`. Each must make P1 or P2 fail (exit 1).

## Changes after the first linear run

The first run of `news_factor15_linear.py` returned P1 and P2 with relative difference 1.0 (retarded news of both
branches = 2 × exact). The declared P1 and P2 are **NOT MET**. The script kept them as reported lines
(`declared P1`, `declared P2`) and its exit status now follows checks written after that result:

| ID | Check | Pass | Status of the criterion |
|----|-------|------|-------------------------|
| P1b, P2b | retarded news of both branches / exact news, for the ring and for the dumbbell | ratio 2 within 1e-8, spread < 1e-8 | post hoc |
| P3 | one branch of the dumbbell against the exact BS news | relative < 1e-8 | measurement made pre hoc, bar set post hoc |
| P6 | P2b and P3 repeated at 20 random (u, θ) from `random.Random(15)`, u ∈ (−3, 3), θ ∈ (0.2, π − 0.2) | both/exact = 2 and one/exact = 1 within 1e-8 | post hoc; the grid in P1b–P3 is the fixed 12 points u ∈ {−2, −0.7, 0.5, 1.5} × θ ∈ {0.5, 1, 1.5} |
| P5 | one branch of the dumbbell against the repo's own `c1u` from `linearized_news.py` (D = ε³/(2h)², a = √(2h)) | relative < 1e-8 | post hoc |
| P4 | one branch is mirror symmetric (θ against π − θ) | relative < 1e-10 | post hoc |
| M1 | particle mass from the exact μ near the ring, −μ·dist/2 against a/A | within 1e-6 | post hoc; separates "the ring's particle has half of a/A" from "the field is time symmetric" |
| D1 | at 12 scri⁺ points the advanced field of the sources has no support and the retarded field has | max (t′ − t) − \|x′ − x\| < 0 and max (t − t′) − \|x − x′\| ≥ 0 | post hoc; the retarded half is the control that the scan can see support |
| S1 | the dumbbell with PP's masses: monopole of points + strut, boost charge, force balance | within 1e-12 | post hoc |
| T1 | PP's three printed news lines agree; PP's printed masses = a_i/A_i | within 1e-30 | post hoc |

L1 as declared (a monopole M′ = M + D/a and dipole D against Q and P) was replaced by `news_factor15_source.py`
(R1–R4: the same charges, with the strut counted in the monopole, as exact series in ε). The declared L1 left the strut
out of the monopole, and the strut is what makes the monopole vanish.

Mutations: `news_factor15_linear.py`: `string_sign`, `drop_strut`, `m_swap`, `mirror_off`, `wedge_point`, `mass_half`,
`asym_branch`, `printed_exp`, `repo_mirror` (adds `c1u_mirror` to the repo's expression; fails P5). `news_factor15_source.py`: `swap_masses`, `drop_strut_energy`, `wrong_dipole`, `plus_a2`.
`news_factor15_direct.py`: `lam_linear_sign`, `swap_a`, `wrong_e`, `drop_mu` (`drop_f` and `mu_const` change nothing in
this news: the f term and a constant in μ do not reach the O(ε³) news, so they are tested in V1–V3 instead).

## Result

**The factor is the boundary condition, not a normalization.** PP's printed news follows from PP's printed metric and
masses (N1, up to the sign of c). The BS field is boost-symmetric, mirror-symmetric and regular across the horizons, so
it is the time-symmetric ½(retarded + advanced) field of the four worldlines; the advanced field vanishes at 𝒥⁺, so the
BS news is ½ of the retarded news of both branches, which is the retarded news of one branch (one pair's worth of D).
`linearized_news.py` adds the retarded news of the mirror branch, and that is the −2.

| Step | Value | Script | Status |
|------|-------|--------|--------|
| BS metric as printed is vacuum, axis-regular, flat at infinity; Curzon planted case | Ricci ≤ 1e-51 | `_vacuum` V1–V4 | numerical evidence |
| Riemann extraction of c,uu on a planted quadrupole | 5.7e-25 | `_extract` X1 | numerical evidence |
| c,uu of the exact O(ε³) BS metric / ∂ᵤ of PP's printed c,u | −1.0, spread 1.2e-17, 12 points | `_direct` N1 | numerical evidence |
| the O(ε³) news is linear in the ring charges; Q = 2D, P = D·A | 8.4e-17 | `_direct` N3 | numerical evidence |
| particle mass m = a/A on each ring (near-particle μ) | 1 − 2e-7 at 1e-7 distance, falling with distance | `_linear` M1 | numerical evidence |
| PP's masses m⁽ⁱ⁾ = a_i/A_i, PP's news lines mutually consistent | 5e-121 | `_linear` T1 | numerical evidence |
| retarded news of both branches / exact news, ring and dumbbell | 2.0, spread 3e-18 and 6e-19 | `_linear` P1b, P2b | numerical evidence (post hoc) |
| the same ratios, 2 and 1, at 20 random (u, θ) | both/exact in [2, 2], one/exact in [1, 1] to 12 digits | `_linear` P6 | numerical evidence (post hoc) |
| one branch / exact BS news | 3e-19 | `_linear` P3 | numerical evidence |
| one branch is mirror symmetric | 4e-110 | `_linear` P4 | numerical evidence |
| the repo's single pole-dipole pair (`linearized_news.py` `c1u`, run unmodified) = one branch of the dumbbell; with its `c1u_mirror` it is 2 × | 3e-19 | `_linear` P5 | numerical evidence (post hoc) |
| advanced field has no support at 𝒥⁺ (direction θ ∈ (0, π)) | max gap < 0 at 12 points; retarded ≥ 0 | `_linear` D1 | numerical evidence |
| BS = ½(retarded + advanced) of the two branches | | | argued |
| charges: m1/A1 + m2/A2 = 0, Q = ε³/(2h1h2), Q = 2D, m1 + m2 = D/A, strut energy −D/A, boost charge D | | `_source` R1–R4 | checked symbolically |

The "argued" step: in the right wedge the retarded and the advanced field of the right branch both equal the boost-symmetric
field of the BS ring, and the left branch is spacelike separated; in the future wedge the retarded field of each branch
equals the same analytic expression and the advanced field is zero, so the sum of the two retarded fields is twice the BS
field there. D1 checks the support statement. It is not shown here from the field equations that the BS metric is the
½(ret + adv) solution everywhere (that needs the boost-symmetric solution to be unique given the sources and the
regularity on the horizons, not computed). The ratio 2 was found first and the reading second, so P1b and P2b alone do
not test it; M1 (the other reading, half the mass) and D1 do.

Sign: reading the printed metric with γ = c/r (h_θ̂θ̂ = −2c/r in signature +−−−) gives c,u = −(PP's printed c,u). The
repo's linearized single pair has the same sign as the exact metric. Whether PP follow another sign convention for c
(Bičák–Schmidt 1989 is not read; #17) or print the opposite sign is not decided here. The Bondi mass loss uses c,u²,
so the sign does not enter any luminosity.

**Candidates in the task, answered.**

| Candidate | Result |
|-----------|--------|
| PP's ε-masses | not the cause: they equal a_i/A_i (T1), the exact μ has mass a/A at each ring particle (M1), and the pair with the strut is the conserved p = 0 dipole with D = m d (S1, R1–R4) |
| news normalization (c, u, BS potential) | not the cause of the magnitude: the exact metric gives ±1 × PP's printed news (N1). The sign of c is a convention not settled |
| pair count | the cause, through the boundary condition: BS has four worldlines but its news is one pair's worth, because it is the time-symmetric field and the other pair's retarded field is cancelled by the missing advanced field |

## What changes downstream (files not edited here)

- `RESULTS.md` §3: "Adding the mirror pair gives exactly −2 × BS" is the retarded sum for a source that has both pairs
  present for all time. That is not the BS field. Option (ii) of "Unresolved: overall factor −2" ("the BS news belongs to one
  pair's worth of D") is the one that holds. Option (i) is excluded by T1, M1, S1.
- L₀ = (24/35)m⁶/d⁶ (`RESULTS.md` §1, §3, §4, §5), the Phase 3 octupole comparison and `pn_reaction12*`: **unchanged.**
  They use the single-pair luminosity, and the exact BS luminosity at turnaround equals it (P3, `bondi_mass_check.py`).
- `linearized_news.py`: the `c1u_mirror` line is the retarded news of a source with both pairs present. Compared with
  BS it gives −2 in amplitude. A physical two-pair retarded source would radiate 4 × L₀ in the same directions.

## Bearing on #16 and #17 (not settled here)

- #16: the point masses sum to m1 + m2 = +D/A = +m²/d and the strut between them carries −D/A, so the monopole of the
  conserved source is 0 (R3, R4). The Phase 3 rigid pair also has total energy 0 (E_tot = 0) with point sum −m²/d and
  interaction energy +m²/d. The two descriptions agree on the total and differ in the sign of the split. A map for #16 should
  compare totals, or identify the strut energy with minus the interaction energy.
- #17: the exact metric's news at u < 0 (u = −2, −0.7; θ = 0.5, 1, 1.5) follows PP's odd-in-u printed formula (N1), and the
  support argument holds for every direction θ ∈ (0, π) at either sign of u. The points of the sphere u = const < 0 near the
  axis (θ → 0, π) lie in the right wedge for finite r, so the question of regular sections is about those caps. Not decided.


## Review (coordinator, 2026-12-17)

Merged into main from `wip/i15-news-factor` (ec4238f). Rerun on the Mac (`.venv`, Python 3.14, one thread, nice 10, from
`phase4/radiation`): `news_factor15_linear.py` and `news_factor15_direct.py` exit 0, and their output equals the output of
record line for line. `news_factor15_linear.py --mutate=mass_half` exits 1 on M1. The argued step agrees with the
Born-field picture of a uniformly accelerated source: in the right wedge the retarded and advanced fields of the right
branch coincide, and in the future wedge each branch's retarded field equals the boost-symmetric expression, so the sum of
the two is twice it. That BS is ½(retarded + advanced) everywhere stays *argued* until the boost-symmetric solution is
shown unique given its sources and horizon regularity (#596).

Changes in review: RESULTS §1 item 2 and the §3 heading no longer call the factor unresolved; they point to the §3 update.
`linearized_news.py` is left as it is: its "both pairs" ratio is a retarded two-pair source, as the §3 update says.

Discrepancy: two branch commits (f0f4731, ec4238f) have titles in the old `script: Capitalized` form, not the
conventional-commit form AGENTS.md asks for since 2026-12-16. They are pushed, so they stay.
