# A bound on the leading eigenvalue of T₁ in each J_z sector, tanh profile

Issue #95. Script [tanh_sector_bound.py](tanh_sector_bound.py), output
[tanh_sector_bound_output.txt](tanh_sector_bound_output.txt), raw output in
[negative-mass-raw](https://github.com/nmoinvaz/negative-mass-raw) folder `I95-rpi5`. Run from the repository root, the
commands that wrote the output are at its top. `python notes/warp/tanh_sector_bound.py --controls` runs every
`--mutate=` control (`half`, `shift`, `sin8`, `vc`, `m0down`, `bump`, `dropdata`, `Acoarse`, `gprime`) and exits 1
unless each fails exactly the checks declared for it. The unmutated run passes 35 checks. Every number below is printed
in the output file.

## Answer

In the sector J_z = m, every eigenvalue μ of S⁻¹M, and so every eigenvalue of T₁ there up to sign, obeys

    |μ| ≤ A / (4(|m| − ½))   for |m| ≥ 3/2,      |μ| ≤ 1/(√3 v_c)   for every m,

with A = max_r r|f′(r)|. The first bound is *proved* by hand (§2) and holds for any radial profile f with A finite. The
second is [frank_loss.md](frank_loss.md) §7, *proved* by hand from [FL22], which is cited. A is *certified* (§3). v_c is
a quadrature, not certified, and enters only in converting to the units of the tables (§3).

m₀ is the smallest half-integer such that β(m)v_c is below the window line for every m ≥ m₀, where β(m) = min( 1/(√3
v_c), A/(4(|m| − ½)) ):

| σR | line | A | v_c | (A/4) v_c | m* = ½ + (A/4) v_c / line | m₀ | β(m₀)v_c | β(m₀−1)v_c |
|---|---|---|---|---|---|---|---|---|
| 2 | 0.0830 | 1.0965383 | 3.744900 | 1.026606 | 12.8688 | 13.5 | 0.078970 | 0.085551 |
| 4 | 0.0969 | 2.0319881 | 2.470971 | 1.255246 | 13.4540 | 13.5 | 0.096557 | 0.104604 |
| 8 | 0.1045 | 4.0155454 | 1.562434 | 1.568506 | 15.5096 | 16.5 | 0.098032 | 0.104567 |
| 16 | 0.1128 | 8.0078024 | 0.985030 | 1.971981 | 17.9821 | 18.5 | 0.109555 | 0.115999 |

The tables of [tanh_spectrum.md](tanh_spectrum.md) cover m = ½ to 21/2, and #120 and #125 m = 23/2 to 41/2 for σR = 2
and 4 ([tanh_spectrum_check.md](tanh_spectrum_check.md)). So for σR = 2 and 4, m₀ = 27/2 ≤ 41/2 closes the gap: the
leading |μ|v_c is below 0.0830 and 0.0969 for every m ≥ 27/2, so a real eigenvalue there has |v| = 1/|μ| above 12.05 v_c
(σR = 2) and 10.32 v_c (σR = 4). The stored sectors 23/2 and 25/2 are below the lines by #120's numbers. The condition
"the leading eigenvalue keeps falling beyond m = 21/2" is no longer assumed at σR = 2 and 4, and the limit 41/2 no
longer matters. What remains is *numerical evidence* for the stored sectors m ≤ 25/2 (Galerkin eigenvalues).

It does not close the gap at σR = 8 and 16. The bound covers m ≥ 33/2 and m ≥ 37/2, and the tables stop at 21/2, so the
sectors 23/2 to 31/2 (five) at σR = 8 and 23/2 to 35/2 (seven) at σR = 16 have neither a computed eigenvalue nor a
bound. The thin-wall statement of [tanh_spectrum.md](tanh_spectrum.md) §7 keeps its assumption for those sectors. The
reason is that (A/4) v_c grows with σR, from 1.03 to 1.97, while the lines rise only from 0.083 to 0.113.

Two of the four m₀ rest on thin margins. At σR = 8, m* = 15.5096, so β(31/2)v_c = 0.104567 exceeds the line 0.1045 by
6×10⁻⁴ (relative), and m₀ = 33/2 follows only because the line is the rounded 0.1045. At σR = 4, β(27/2)v_c = 0.096557
is 3.5×10⁻³ below 0.0969. The line is a window boundary quoted to three or four digits, so m* is the number to carry:
any other line L gives m* = ½ + (A/4) v_c / L.

## 1. Setting

τ₁ = −f′(r) cos θ with θ the polar angle from the profile's axis, ρ = r sin θ the distance to it, and for the tanh
profile f = [tanh σ(r+R) − tanh σ(r−R)] / (2 tanh σR) at R = 1, so f′ = σ(sech² σ(r+R) − sech² σ(r−R)) / (2 tanh σR)
(`sym_derivative`) and f′ < 0 for r > 0. S = σ·∇ and M = τ₁/2. As in [tanh_spectrum.md](tanh_spectrum.md) §1, spec(T₁) =
Σ ∪ −Σ with Σ = spec(S⁻¹M), and J_z = −i∂_φ + σ_z/2 commutes with S (`sym_jz_commutes`) and M, so Σ splits into one set
Σ_m per half-integer m. An eigenvalue μ ≠ 0 of S⁻¹M has an eigenvector ψ ∈ Ḣ¹ in one sector with Mψ = μSψ (S is an
isomorphism Ḣ¹ → L²). T₁ on the sector has the moduli of Σ_m, whatever the signs.

## 2. Proof of |μ| ≤ A/(4(|m| − ½)) (*proved* by hand)

Let |m| ≥ 3/2, ψ ≠ 0 in the sector m with Mψ = μSψ, and ℓ = |m| − ½ ≥ 1.

```
|μ| ‖Sψ‖₂ = ‖Mψ‖₂                                   (the eigen equation)
‖Mψ‖₂²   = ¼ ∫ τ₁² |ψ|²                             (M = τ₁/2, τ₁ real)
          ≤ (A²/16) ∫ |ψ|² / ρ²                     (step 3)
          ≤ (A²/16) ℓ⁻² ∫ |∇ψ|²                     (step 2)
          = (A/(4ℓ))² ‖Sψ‖₂²                        (step 1)
```

1. **‖Sψ‖₂ = ‖∇ψ‖₂.** For real ξ, σ·ξ is Hermitian and (σ·ξ)² = |ξ|², so |σ·ξ ψ̂| = |ξ||ψ̂| pointwise in Fourier space.
   Plancherel gives the claim. ψ ∈ Ḣ¹ ⊂ L⁶ and ∇ψ ∈ L². Pauli identity *checked symbolically* (`sym_pauli`), the rest
   standard.
2. **Centrifugal term.** The upper component u₁ has ∂_φu₁ = i(m − ½)u₁ and the lower u₂ has ∂_φu₂ = i(m + ½)u₂
   (`sym_orbital`), as distributions, and ψ ∈ H¹_loc, so ∂_φ = x∂_y − y∂_x holds a.e. with no density argument. For
   complex a, b and real x, y: (x² + y²)(|a|² + |b|²) = |xb − ya|² + |xa + yb|² (`sym_lagrange`), so with a = ∂_xu, b =
   ∂_yu we get ρ²|∇u|² ≥ |∂_φu|². Hence |∇ψ|² ≥ ((m−½)²|u₁|² + (m+½)²|u₂|²)/ρ² ≥ ℓ²|ψ|²/ρ² a.e., since both |m ∓ ½| ≥
   |m| − ½ for either sign of m. The ∂_z terms are dropped. The planted check of §5 shows the constant ℓ² cannot be
   improved (`hardy_planted`).
3. **Pointwise bound on τ₁.** τ₁²ρ² = f′²r² cos²θ sin²θ ≤ A²/4, since cos²θ sin²θ = ¼ − ¼cos²2θ ≤ ¼ (`sym_trig`) and
   r|f′| ≤ A. Divide by ρ².
4. Sψ ≠ 0 since ‖Sψ‖₂ = ‖∇ψ‖₂ > 0, so |μ| ≤ A/(4ℓ). ∎

For m = ½ the upper component has ℓ = 0 and the step gives nothing. There, and as a cap at every m, the bound is ρ(T₁) ≤
1/(√3 v_c) of [frank_loss.md](frank_loss.md) §7, which holds for every eigenvalue of T₁. So

    β(m) v_c = min( 1/√3,  (A v_c / 4) / (|m| − ½) )   (|m| ≥ 3/2),     β(½) v_c = 1/√3.

A/(4ℓ) does not contain v_c: the first bound is the same for any rescaling of τ₁ when A is taken for that τ₁. v_c enters
only as the table's unit and through the cap, whose √3 comes from [FL22].

**Spectral radius or norm.** Step 1 gives ‖S⁻¹Mψ‖_{Ḣ¹} = ‖Mψ‖₂, so the chain bounds ‖S⁻¹M‖ on the sector in Ḣ¹, and the
eigenvalue bound follows because the spectral radius is at most the norm. They need not agree: the spectrum of S⁻¹M has
complex eigenvalues ([tanh_spectrum.md](tanh_spectrum.md)), so it is not self-adjoint, and for a non-normal operator the
norm can exceed the spectral radius. This note does not compute the norm. The stored leading |μ| is 0.89 (σR = 2) and
0.86 (σR = 4) of β at m = 41/2, so β exceeds it by 12 and 16 percent there. The ratio rises with m (0.81 and 0.75 at m =
21/2). This is an observation on the stored data, not a claim about the limit. The cap is a bound on the spectral radius
of T₁ over all sectors, not on a norm.

## 3. A and v_c

A is enclosed by branch and bound with the mean-value form g(I) ⊂ g(c) + g′(I)(I − c) on (0, 6], g = r|f′|, in
`mpmath.iv` with 25 digits (there is no `iv.cosh`, so sech² = 4/(eˣ + e⁻ˣ)²). The lower end is a midpoint value and the
upper end the largest box bound. Beyond r = 6, |f′| ≤ 2σ e^{−2σ(r−1)} / tanh σR and r|f′| decreases for r ≥ 1/(2σ), so
the tail is below 5.2×10⁻⁸ at σR = 2 and far lower at larger σR, against A ≥ 1.09. The relative width is below 3.2×10⁻⁹
in all four cases, and the grid maximum (4×10⁵ points on [0, 4]) lies inside the enclosure, at r = 1.1145, 1.0305,
1.0078 and 1.0020 for σR = 2, 4, 8 and 16. g′ is derived by hand from d/dx sech²x = −2 sech²x tanh x, which `sym_dsech2`
checks symbolically. Status: *certified*, trusted code `mpmath.iv`. The enclosure covers A for every r ≤ 6 and the tail
bound the rest.

v_c = 2√S / ‖τ₁‖₃ with ‖τ₁‖₃³ = π ∫|f′|³ r² dr and S = 3(π/2)^{4/3} (the sharp Sobolev constant, cited as in
[mass_bounds.md](mass_bounds.md) item 5). It is computed twice, by `mpmath.quad` at 30 digits and by
`scipy.integrate.quad`, which agree to 2×10⁻¹⁶ relative, and both match the file's 6-digit v_c to 1.7×10⁻⁷. Status:
*numerical quadrature*, not certified. The thinnest margins to a line, 6×10⁻⁴ at σR = 8 (where it decides m₀) and
3.5×10⁻³ at σR = 4, are far above the quadrature error.

## 4. Check against the stored sectors

The script reads the leading |μ|v_c from [tanh_spectrum_output.txt](tanh_spectrum_output.txt) (#75),
[tanh_spectrum_thin_output.txt](tanh_spectrum_thin_output.txt) (#96),
[tanh_spectrum_check_high_m_output.txt](tanh_spectrum_check_high_m_output.txt) (#120) and
[tanh_spectrum_highm_output.txt](tanh_spectrum_highm_output.txt) (#125), 72 rows over 64 distinct (σR, m), and takes the
largest value of every discretisation in every source for a sector. β(m)v_c uses the file's v_c and the upper end of A.
The margin β/stored is above 1 in all 64.

| σR | sectors | smallest margin β/stored | at m | largest stored/β |
|---|---|---|---|---|
| 2 | 21 (½ to 41/2) | 1.1179 | 41/2 | 0.8945 |
| 4 | 21 (½ to 41/2) | 1.1647 | 41/2 | 0.8586 |
| 8 | 11 (½ to 21/2) | 1.5261 | 21/2 | 0.6553 |
| 16 | 11 (½ to 21/2) | 1.9161 | 21/2 | 0.5219 |

The stored values are Galerkin eigenvalues, *numerical evidence*. The comparison does not test the proof, since the
bound holds for the exact eigenvalues, and a stored value above β would have meant an error in one of them. The smallest
margins sit at the top of the stored range, so the check is tightest at the sectors nearest to m₀.

## 5. Controls

Each mutation must fail exactly the checks declared for it in the raw folder's `I95-rpi5/README.md` before the first
run. All nine failed exactly those, after two corrections of the declared sets (§6). `gprime` was added after the first
run.

| mutation | what it breaks | fails |
|---|---|---|
| `half` | β × 0.5 | `data` at all four σR |
| `shift` | centrifugal constant (\|m\| + ½)² instead of (\|m\| − ½)² | the four `hardy_planted`, and the four `m0` |
| `sin8` | cos²θ sin²θ ≤ ⅛ instead of ¼ | `sym_trig`, four `pointwise`, `data` at σR = 2 and 4 |
| `vc` | v_c × 0.6 | the four `vc` |
| `m0down` | m₀ one half-integer too small | the four `m0` |
| `bump` | stored value at (2, 41/2) × 1.3 | `data` at σR = 2 |
| `dropdata` | one stored row deleted | `parse_counts` |
| `Acoarse` | enclosure stopped at relative width 0.25 | the four `cert_A` |
| `gprime` | sign of d/dx sech² in the enclosure and in `sym_dsech2` | `sym_dsech2` and the four `cert_A` (box cap, run stops) |

`shift` is silent on the stored data (the `data` checks pass), so only the planted Hardy extremal and the m₀ consistency
catch it. The planted trial ψ = (e^{iℓφ} u, 0), u = exp(−(ln ρ + 16)²/32) e^{−z²/2}, has ∫|∇ψ|² / ∫|ψ|²/ρ² = ℓ² + 1/32
to 6 digits, so the ratio to ℓ² is 1 + 1/(32ℓ²) = 1.031250, 1.007813 and 1.000313 at ℓ = 1, 2, 10, and 1.031250 for m =
−3/2 (ℓ = 1). The constant ℓ² is therefore sharp as the trial widens, and the shifted constant (|m| + ½)² is violated.

## 6. Discrepancies

- The declared prediction for `shift` was the four `hardy_planted` checks only. The mutation also fails the four `m0`
  checks, because m* is computed from the unshifted constant while β(m₀ − 1) uses the shifted one, so β(m₀−1)v_c < line.
  The script's set for `shift` now lists all eight, and the raw README keeps the declared set as written.
- `gprime`, added after the first run (its row was written before it was run, allowing `cert_A`), also fails the four
  `cert_A` checks: with the sign wrong the branch and bound passes its cap of 5000 boxes, A has no finite upper bound
  and the run stops. The script's set lists all five.
- The first version of `cert_A` required the lower enclosure end to be at least the grid maximum, which a midpoint lower
  bound cannot satisfy. The run of record requires the grid maximum to lie in [A_lo(1 − relative width), A_hi]. No data
  was involved.
- The first interval enclosure used the plain interval extension and did not finish within 100 s, so the mean-value form
  replaced it. The enclosures it returns are the ones in the output.

## 7. What this does and does not show

- |μ| ≤ A/(4(|m|−½)) for |m| ≥ 3/2 is *proved* by hand for every radial profile with finite A, and A is *certified* for
  the tanh profile at σR = 2, 4, 8 and 16. The cap is *proved* from [FL22].
- It closes the m-range condition of [tanh_spectrum.md](tanh_spectrum.md) §5 at σR = 2 and 4 for m ≥ 27/2. The stored
  sectors below stay *numerical evidence*, so the conclusion "no real zero mode with |v| ≤ 12.05 v_c and 10.32 v_c"
  keeps that status, and E empty for the tanh profile stays a *conjecture*.
- It does not close σR = 8 and 16. The gap sectors are 23/2 to 31/2 and 23/2 to 35/2.
- For m below m₀ the bound is above the line, so it says nothing there about a real eigenvalue between the line and
  β(m)v_c. Those sectors rest on the stored values.

## References

- [FL22] R. L. Frank, M. Loss, "A sharp criterion for zero modes of the Dirac equation", arXiv:2201.03610 (2022), as
  cited in [frank_loss.md](frank_loss.md) (references there). Used for the cap 1/(√3 v_c) only.

## Coordinator's review (#95)

- Branch `wip/i95-sector-bound` (a05d7fa … 0fa755e), raw `I95-rpi5` (d4d31c4b4, 782deeb5e). Four commits with the
  normal identity. They write the three new files and the two dated updates of step 4. The raw README with the
  predicted mutation sets (d4d31c4b4, 23:30) precedes the code and the runs of record (a05d7fa, 23:42).
- None of the four commit titles follows the project's commit style (`tanh_sector_bound: Capitalized …`), and two exceed
  72 characters. They are pushed and the raw README cites a05d7fa and 0fa755e, so they were merged unchanged.
- §2 was read step by step and holds. The Pauli identity gives ‖Sψ‖₂ = ‖∇ψ‖₂. In the sector the components carry
  ∂_φ = i(m ∓ ½), and |x∂_yu − y∂_xu|² ≤ ρ²|∇u|² gives ∫|∇ψ|² ≥ ℓ²∫|ψ|²/ρ² with ℓ = |m| − ½. Then τ₁²ρ² ≤ (r|f′|)²/4,
  and the eigen equation closes the chain. The bound is on ‖S⁻¹M‖ in Ḣ¹, and so on the spectral radius, as the note
  says.
- A was recomputed on the Mac by separate code, a 40-digit mpmath maximisation of r|f′| that is not an enclosure. It
  gives 1.09653826767, 2.03198806258, 4.01554540134 and 8.00780235519 at σR = 2, 4, 8 and 16, at r = 1.11447, 1.03048,
  1.00776 and 1.00195. All four lie inside the certified enclosures of §3 at the stated digits.
- Rerun on the Mac (Apple M5, the repository venv, `OMP_NUM_THREADS=1`, `nice -n 10`):
  `python notes/warp/tanh_sector_bound.py` exits 0 in 2 s with 35 of 35 checks. Its check lines equal the output
  file's except `vc_2`, where scipy and mpmath differ by 1.2e-16 against 0.0 on the Pi. `--mutate=half` exits 1 with
  `data_2`, `data_4`, `data_8` and `data_16` failing, as declared.
- The window at σR = 2 and 4 is now *proved* for m ≥ 27/2 in the units of v_c, which is a quadrature. It rests on
  Galerkin eigenvalues (*numerical evidence*) for m ≤ 25/2. The σR = 4 margin at m₀ is 3.5×10⁻³, so m* is the number
  to carry, as the note says.
