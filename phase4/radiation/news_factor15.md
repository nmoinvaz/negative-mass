# #15: the factor −2 between the linearized and Bonnor–Swaminarayan news

Status: in progress. Sections below are filled in as the checks run.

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

