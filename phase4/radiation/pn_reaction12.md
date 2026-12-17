# Radiation reaction on the ± pair from the 3.5PN equations of motion (issue #12)

Status words follow AGENTS.md. Numbers quoted here come from the `*_output.txt` files beside this note, produced by
`pn_reaction12.py` (checks) and its helpers. Criteria are written before the check that uses them runs; a criterion is
never loosened after a run.

## 1. Sources and equation numbers

| Quantity | Source (arXiv:1310.1528) | Label | Where typed |
|---|---|---|---|
| general-frame acceleration through 3.5PN | v2 (the 2014 article), printed Eq. (203) | `acc3PN` | `pn_reaction12_tex/v2_acc3PN.tex` |
| same, second typesetting | v6 (2024), same label | `acc3PN` | `pn_reaction12_tex/v6_acc3PN.tex` |
| general-frame conserved energy, 3PN | v2 `en3PN` (no 2.5PN term), v6 `en3PN` (= v2 + 2.5PN Schott term) | `en3PN` | `v2_en3PN.tex`, `v6_en3PN.tex` |
| centre-of-mass relations | v2 `CMrel`, `calPQ` (P, Q through c^-6, Q has a 2.5PN term) | `calPQ` | `v2_calPQ.tex` |
| relative acceleration in the CM frame | v2 `eomstruct`, `ABcoeff` (A, B through c^-7) | `ABcoeff` | `v2_ABcoeff.tex` |

The .tex files are in RAW `I12-rpi5/tex1310.1528/`; their SHA-256 is recorded in `pn_reaction12_tex.py`. Each snippet is
cut by line range (`SOURCES` there). The conversion from TeX to sympy is mechanical (`pn_reaction12_tex.py`), so no
coefficient is retyped by hand. Two printed-text findings (both reported, neither fixed quietly):

- Six monomials of v2 (203) and four of v6 (203) carry `r_{12}^6` where dimensions force `r_{12}^5` (all G^4 m^4 terms
  at 3.5PN). The parser repairs exactly this case, lists every repaired monomial (`pn_reaction12_tex_output.txt`) and
  nothing else. After the repair v2 and v6 agree term by term in A and B. The repair is *argued* (dimensional analysis);
  P1 tests it against an independently typed equation.
- v2 and v6 `en3PN` differ by exactly the 2.5PN Schott term `E^2.5PN - E` of v2's `Etilde`; v2 prints it in the text
  below the equation, v6 inside it.

Gauge constants: r'_1 = r'_2 = r'_0 throughout, so r''_0 = r'_0 (Δ ln r''_0 = X_1² ln r'_1 − X_2² ln r'_2 and
X_1² − X_2² = Δ). Every result is repeated with r'_0 changed by a factor 3; none may move beyond the stated bound.

## 2. Orders (what the coordinator's note says, checked)

- The 2.5PN reaction is the quadrupole reaction; the 3.5PN reaction contains the 1PN correction of the quadrupole, the
  mass octupole and the current quadrupole. L_0 = (24/35) m^6/d^6 is the octupole-plus-current-quadrupole luminosity, so
  a 2.5PN-only treatment cannot contain it. Agreed.
- Disagreement to be tested, not assumed: every reaction term in (203) is odd in the velocities (T-odd). At an instant
  with v_1 = v_2 = 0 each one vanishes. On a rigid pair the comoving velocities vanish at every instant, so the
  reaction force on the relative motion is zero and the "rest-frame energy loss" cannot appear as −L_0 in the
  conservative energy E of `en3PN`; it must sit in a Schott term. The control in section 5 measures this directly.

## 3. P1: general frame reduces to the CM frame

For random positive m_1, m_2 (ratio 0.2 to 5), random geometry (3D x and v), G = c = 1, G m/r = ε² g, |v| = ε u, ε in
{1/16, 1/32, 1/64, 1/128, 1/256}, mpmath at 60 digits:

- y_1, y_2 velocities come from `CMrel` with P, Q of `calPQ`, time derivatives by the chain rule through the typed
  relative acceleration (A, B).
- LHS = a_1 − a_2 from typed (203) at those velocities; RHS = −(G m/r²)[(1+A) n + B v] from typed `ABcoeff`.
- Residual ρ(ε) = |LHS − RHS| / (G m/r²). Both sides are truncated at c^-7, so ρ ∝ ε^8.

Pass: 12 random trials; in each, the log2-slope of ρ between consecutive ε values is ≥ 7.5 for the three finest
pairs, and ρ(1/256) ≤ 1e-13. Mutations (`--mutate=`, each must
exit 1 with slope < 7.5): `acc1pn` (one 1PN coefficient 5 → 6), `acc25` (one 2.5PN coefficient +1/15), `acc35` (the 3992/105
coefficient doubled), `cmq` (Q's 2.5PN 4/5 → 5/5), `cmA35` (A's 366/35 → 367/35), `drop_repair` (leave one r^6 term as printed).
`acc35_tiny` (a 1/105 change of that coefficient) is a resolution probe: it exits 0, so P1 does not resolve a 3.5PN
coefficient error of 1/105. Corrected 2026-12-17: an earlier text of this paragraph described `acc35` as 3992/105 → 3993/105.

## 4. P2: positive-mass circular binary loses energy at the 1PN-corrected quadrupole rate

### 4.1 P2 as written (pre-registered): FAIL

Circular CM data from the typed A at m/r = 0.01 and 0.02 (and 0.005, 0.04 for the scaling), ν = 1/4 and 0.1; the rate
dE/dt of the typed `en3PN` (v2 form, no Schott term) along the typed (203) with data from `CMrel`; x = (G m ω/c³)^{2/3}
with ω = |v|/r; F(x) = (32/5) ν² x^5 [1 − (1247/336 + 35ν/12) x]; R = |(−dE/dt)/F − 1|.

Pass: R(x) ≤ 30 x² at x of m/r = 0.01 and 0.02, and the log-slope of R against m/r over the four values ≥ 1.7. The
typed EOM has no c^-8 tail, so the next error is the unmatched 2PN relative term, order x². Mutations: `acc25`
(2.5PN coefficient) and `acc35b` (a 3.5PN v-dependent B coefficient × 1.5) must each exit 1.

Result (`pn_reaction12_output.txt`, `python pn_reaction12.py --check=p2`, exit 1): R/x² = 38.9 and 42.6 at
m/r = 0.01 and 0.02 for ν = 1/4 (38.6 and 42.5 for ν = 0.1), against the bound 30. The log-slope is 2.12 and 2.13, which
passes. **P2 as written fails on the absolute bound.** The bound was not loosened. Two further defects of the pre-registered
check: `acc25` is ∝ n·v, does no work on a circular orbit and cannot fire; `acc35b` is small against the x² background.

### 4.2 Cause

The bound 30 was a guess for the unmatched 2PN-relative coefficient. That coefficient is not small and is not controlled:
(203) stops at 3.5PN, so the 2PN-relative correction to the 2.5PN reaction (4.5PN) is missing. `pn_reaction12_circ.py`
reduces the typed CM equations on circular orbits symbolically (series in g = Gm/r, exact rationals, ν as a symbol) and
runs the balance with the published E(x). Its x² coefficient of −dE/dt/F_N is the number below. The numeric R/x² of 4.1
extrapolated to x → 0 (`pn_reaction12_c2.py`, reported, not a check) gives the same number at ν = 1/4.

| ν | symbolic x² coefficient (typed) | numeric R/x², x → 0 | published 2PN coefficient |
|---|---|---|---|
| 1/4 | −35.505 | −35.507 | −0.104 |
| 1/10 | −34.806 | −35.151 | −3.053 |

The two reductions differ by 1 % at ν = 0.1 (they truncate the missing 4.5PN terms differently). The x² coefficient is
therefore a property of the truncation and is not used as a check. The 1PN coefficient is the controlled quantity.

### 4.3 Replacement checks (post hoc: written 2026-12-17 02:00-02:15 PST after 4.1 had failed; accepted by t1 the same day)

The residual-slope test was added to P2n at 02:25 PST on t1's instruction (term 3 of the ruling).

**P2s** (`pn_reaction12_circ.py`, exact). From the typed CM A, B, P, Q and the typed general-frame E: Kepler's law
(`kepler3PN`) through 3PN, E(γ) (`Ecircgam`) through 3PN, γ(x) through 3PN, the tangential coefficient in `aieom` (1PN
relative), ṙ and Ω̇ (`rOmdot`, 1PN relative) and the flux (`F`, 1PN relative) must equal the published rational numbers
(and ln, π² terms) identically in ν. The ṙ-linear part of B at 3.5PN is included (first run without it gave a spurious
mismatch of 4ν − 8; the cause was this omitted term in my reduction, not the typed B). Mutations that must exit 1:
`cmB25`, `cmB35`, `cmB1pn`, `cmA2`, `cmP2`, `energy1pn`, `energy2pn`. The published flux uses E(x), so the flux line
tests B, not the typed E; the typed E is tested by the `Ecg` line.

**P2n** (`pn_reaction12.py --check=p2n`, numeric, general frame). a1 = lim_{x→0} (−dE/dt/F_N − 1)/x, by Neville
extrapolation in x on two grids (m/r = 5e-4…8e-3 and 1e-3…1.6e-2), mp dps 60, from the typed (203) and typed E along
CM circular data. Pass: |a1/a1_pub − 1| ≤ 1e-3 on both grids at ν = 1/4 and 0.1, a1_pub = −(1247/336 + 35ν/12), the
two grids within 1e-4, and the residual R = |−dE/dt/F_1PN − 1| at m/r = 0.005, 0.01, 0.02, 0.04 with log-slope in x of
2 ± 0.2. Mutations that must exit 1: `acc1pn`, `acc25v` (a v12-directed 2.5PN term), `acc35b`, `energy_v`
(a velocity-dependent 1PN energy term), and `resid_flux` (drops the 1PN term of the flux in the residual only; it leaves the a1
fit untouched and fires only the slope test: slope 1.13 and 1.15, a1 rel 3e-7 and 1e-7; added 2026-12-17 after the P2n
write-up, with the P2n slope test it serves). `acc25` (n-directed) and `energy1pn` (velocity independent) do no work on a
circular orbit and cannot fire; they are listed as exit 0 by design.

Result: P2n passes at 3e-7 (ν = 1/4) and 1e-7 (ν = 0.1), residual slopes 2.15 and 2.16; P2s passes. All listed mutations exit 1. See
`pn_reaction12_output.txt` (all mutation logs in RAW `I12-rpi5/checks/`).

Status after these checks: *checked symbolically* (CM, 1PN-relative, exact) and *numerical evidence* (general frame) for
the typed 3.5PN reaction at positive masses. The 2PN-relative flux coefficient is not reproduced (missing 4.5PN terms).

## 5. Rigid-pair control: criteria written 2026-12-17 before any control run

Units G = c = 1. Pair on the z axis, μ1 = +m at z = d₀, μ2 = −m(1+δ) at z = 0, both at rest, ε = m/d₀ ∈ {0.2, 0.1, 0.05},
d₀ = 1, gauge constant r'₀ = d₀ (repeated with 3 d₀ in the from-rest runs). Typed equations: (203) through c^-7 with the
typed v6 energy (3PN plus the 2.5PN Schott term), E_rest = μ1 + μ2 + E_typed.

### 5.1 Definitions

- **Rigid δ (amended 2026-12-17 02:33 PST, after the first control run).** δ_rig solves E_rest(0) = μ₁ + μ₂ + E_typed = 0 at
  v = 0, r = d₀ (the rigid pair, E_tot = 0, as t1 stated). The first control run took "rigid" to mean a₁ = a₂ at v = 0, which
  is a Bell pair (equal lab accelerations, proper separation growing as d₀(1 + A²τ²/2)); it gave δ ≈ 2ε instead of ε,
  d/d₀ = 1.18 at τ = 5.8 for ε = 0.1, and Λ ~ 10²–10³. That run is an error of mine in the definition, not a result of the
  control; its output is kept in RAW as `checks/ctl_run1_bell.txt` (`--rigid=bell`). N, C and H are unchanged.
  Phase 3's δ = ε/(1 − ε) is printed beside the typed root.
- **Rest frame and E_rest.** At each sample the data are boosted exactly to V = (v1 + v2)/2, per-body simultaneity solved
  on the dense output (t'_a = γ(t − V z_a), common t'), velocities composed relativistically. E_rest = E evaluated on the
  boosted data. τ = ∫ (√(1−v1²) + √(1−v2²))/2 dt in the near-rest segment frames; η = Σ atanh V_k over the reboosts.
- **Runs.** On: (203) complete. Off: the c^-5 and c^-7 parts of A and B removed (3PN conservative). Both use the same E.
- L₀ = (24/35) m⁶/d₀⁶. T = d₀³/(24m⁶/35)^{1/3}. Δτ = f T with f = 0.05 and 0.5.
- Λ = −[E_rest(Δτ) − E_rest(0)]/(L₀ Δτ), for the On run (Λ_on) and the Off run (Λ_off).

### 5.2 Criteria

- **N (null run).** |Λ_off| ≤ 0.1 at each ε and f. If it fails, the conservative order is too low: add the next
  conservative order and say so. The bound is not loosened.
- **C (control, the form t1 accepted).** The leading loss matches −L₀ and the residual scales as m/d: R_c = |Λ_on − 1|
  satisfies R_c ≤ 5ε at each ε and f, and the log-slope of R_c against ε over the three values lies in [0.8, 1.2].
- **H (reboost).** The reboost threshold V_thr = 0.02 against 0.01: |Λ_on(V_thr) − Λ_on(V_thr/2)| ≤ 0.02 at each ε and f.
- **PT1 (planted truth for the reboost chain, before any ± data; amended 2026-12-17 02:29 PST, before any run of the chain
  code).** The first draft boosted the data to lab speed 0.6. That is void: the typed equations are a PN series, valid only
  near rest, and the chain never boosts by more than V_thr. The test instead forces many small reboosts. Positive masses 0.6
  and 0.4, orbit in the x–z plane (boosts along z mix simultaneity), circular in the CM frame at G m/r = 0.01 from the typed
  CM relations (positions from P, Q), r'₀ = r(0), 5 orbits, frame velocity V = (m₁v₁ + m₂v₂)/(m₁ + m₂) (the mean
  (v₁ + v₂)/2 is not the CM frame for unequal masses; the ± pair has m₁ + m₂ ≈ 0 and uses the mean). Legs end at T_orb/8 and
  after each leg the frame is kicked by w = ±0.03 (alternating) beyond the pair's frame, so the pair moves at ∓0.03 in the
  integration frame. E_rest is evaluated on the data boosted to V.
  - PT1a (Off run, reaction off): |E_rest(τ_k) − E_rest(0)| ≤ 1e-5 |E_rest(0) − m₁ − m₂| at every reboost event.
  - PT1b (On run): over the 5 orbits the least-squares slope of E_rest against τ equals −F(x) of the 1PN-corrected flux,
    F = (32/5)ν² x⁵ [1 − (1247/336 + 35ν/12) x], x from the rest-frame orbital frequency, with |slope/(−F) − 1| ≤ 60 x².
  - Mutations (each must exit 1): `boost_nosim` and `boost_galilean` fail PT1a; `react_zero` (reaction scaled by 0) fails PT1b.
- **Control mutation** (must exit 1): `react_zero` for C (On = Off).

### 5.3 Prediction, written before the run

Every reaction term in (203) is odd in the velocities, and the rest-frame velocities of a rigid pair vanish for all τ. I
expect Λ_on = Λ_off = 0 to rounding, so N passes and **C fails with R_c = 1**. If that happens the cause is: the loss L₀ of a
pair released from rest sits in a 3.5PN Schott-type energy term that is not part of the typed energy; the particle equations
do no work on it. A failed C stops the from-rest runs; I post and ask t1 how to proceed. This prediction does not change a
criterion.

## 6. Rigid-pair control: result (written 2026-12-17, 02:40-02:57 PST, after the run)

**The control fails** (`pn_reaction12_run.py --check=ctl`, exit 1; output in `pn_reaction12_run_output.txt`). N, C and H, as
written in 5.2, all fail. No criterion was changed. PT1 passes (`--check=pt1`, exit 0: PT1a 2.2e-6 against 1e-5, PT1b
|ratio − 1| = 1.7e-3 against 5.9e-3); `boost_nosim`, `boost_galilean` and `react_zero` each exit 1 there. The control
mutation `react_zero` also exits 1, but it carries no information while the base run fails.

### 6.1 Numbers

Typed rigid δ (E_rest(0) = 0, to 1e-17): 0.190827, 0.106354, 0.052149 at ε = 0.2, 0.1, 0.05 (Phase 3: 0.25, 0.1111,
0.0526). V_thr = 0.02. Λ = −ΔE_rest/(L₀Δτ).

| ε | f | Λ_on | Λ_off | d/d₀ at Δτ (on) |
|---|---|---|---|---|
| 0.2 | 0.05 | −0.805 | −0.794 | 0.9916 |
| 0.2 | 0.5 | −2.27 | −1.47 | 0.897 |
| 0.1 | 0.05 | −11.8 | −11.9 | 0.9951 |
| 0.1 | 0.5 | −210 | −15.0 | 0.460 |
| 0.05 | 0.05 | −12.7 | −12.8 | 0.9988 |
| 0.05 | 0.5 | −2768 | −1349 | 0.220 |

C: R_c = |Λ_on − 1| = 1.8, 12.8, 13.7 (f = 0.05), log-slope in ε −1.46; the bound is 5ε. H: |Λ_on(0.02) − Λ_on(0.01)| is
0.016, 0.14, 0.33 at f = 0.05 and 0.05, 0.2, 1.2 at f = 0.5 (ε = 0.2, 0.1, 0.05), against 0.02. Λ_on equals Λ_off to 1.5 % at
f = 0.05 for every ε: the reaction does nothing at first order, as 5.3 predicted. 5.3 also predicted Λ_off = 0 and that N would pass. **That half of the prediction was wrong**:
Λ_off is −12, not 0.

### 6.2 What the diagnostics show (`pn_reaction12_ctl_diag.py`, output `pn_reaction12_ctl_diag_output.txt`)

Written after the failure, so post hoc. They find causes and relax nothing.

1. **The typed energy has a conservative derivative of −(28/3) L₀ at rest, from the Schott term** (D1, `--check=schott`).
   Every reaction term is odd in v, so the reaction does no work at v = 0 and dE_typed/dt(v = 0) is the same with the reaction
   on and off. The typed E contains the 2.5PN Schott term E_S, linear in v, whose derivative is not zero at rest. With the
   typed 1PN accelerations, dE_S/dt(v = 0) = −(8/5) m₁² m₂² (m₁ − m₂)² / r⁶ (G = c = 1) exactly (*checked symbolically*; the c⁻⁵
   coefficient is 0; mutation `schott_coef` exits 1). For the rigid pair this is −(32/5) ε⁶ (1 + O(ε)) = −(28/3) L₀. The numerical
   central difference along the typed flow gives −5.2, −10.9, −10.5 L₀ at ε = 0.2, 0.1, 0.05, and the lab-frame drift of E_typed
   over the first leg gives −5.0, −10.6, −10.4 L₀ t (D2). So the typed balance at rest is −(28/3) L₀ where RESULTS.md has
   −L₀. Either the typed energy lacks a 3.5PN Schott term or the flux of the typed pair at rest is not L₀ (L₀ is the
   pole-dipole value at zero monopole; the typed pair has μ₁ + μ₂ = −mδ). I have not decided which, and I did not check
   whether (203)'s source paper types a 3.5PN energy. The chain evaluates E on boosted data, where the typed and even-in-c
   energies differ by +0.7, +0.4, +0.3 L₀ per leg (D2b, boosted columns), so the Schott term affects Λ but is not the
   whole story: Λ_cons (below) differs from Λ_off at ε = 0.2 (−2.0 against −0.79) and agrees at ε ≤ 0.1.
2. **The conservative part alone does not rescue N** (D4, D6). With the even part of E only (Schott term removed) the Off chain
   gives Λ_cons = −2.0, −12.0, −12.8 at f = 0.05 (ε = 0.2, 0.1, 0.05). Inside one leg in the lab frame E_cons is conserved to
   0.03-0.26 L₀ t (D5, V = 0.005-0.02, growing ∝ V) and the pair is Born rigid: d/d₀ follows 1/γ(V) to 1.5e-4 (ε = 0.1) and
   8e-7 (ε = 0.05). The loss of N comes from the chain: after each reboost the pair keeps a small relative velocity
   (|v₁₂| = 4e-5, 2e-5, 8e-5, 1.4e-4, 1.9e-4, 2.5e-4 after legs 1-6 at ε = 0.1) and the increment of E_cons per leg grows by
   0.8 L₀Δτ_leg each leg (+0.44, +1.24, +2.05, +2.85, +3.66, +4.46, D6); Λ_cons of the whole f = 0.05 run is −12.0 at ε = 0.1.
3. **The E_rest = 0 pair is not an equilibrium of the typed equations at the order of L₀.** The proper separation of the Off
   run falls as −½ a τ², with −2(d/d₀ − 1)/(τ² ε⁶) = 292 (ε = 0.1) and 300 (ε = 0.05), 115 at ε = 0.2 (D4, f = 0.05): an
   effective E_tot of +300 ε⁶ ≈ 430 L₀ in d̈ = −E_tot/d² (assuming a constant a over the run). E_rest(0) = 0 fixes the energy at 3PN, not d̈. That offset equals 3.8 L₀T at
   ε = 0.1 and 1.0 L₀T at ε = 0.05 (it falls ∝ ε² against L₀T; the arithmetic is mine from the D4 column). The collapse of d at f = 0.5 (0.46 and 0.22 on, 0.94 and 0.42
   off) is this offset, grown by the instability of d̈ = −E/d².
4. Order dependence (D3, Off, f = 0.05): keeping the conservative part to 2PN gives Λ_off = −204 (ε = 0.1) and −859 (0.05); 3PN
   gives −11.9 and −12.8. The 3PN value does not shrink with ε, so the residual is a fixed multiple of L₀ (≈ −12) and an
   ε⁶ effect. This fits a missing next order (4PN conservative, 3.5PN Schott and momentum terms) but does not prove it:
   I have not typed those terms, and I have not shown that a particular order removes the residual.

### 6.3 Status

*Numerical evidence* that the typed 3PN conservative + 2.5PN/3.5PN reaction system does not reproduce L₀ for the rigid ± pair
at m/d = 0.2, 0.1, 0.05: at rest the reaction does no work, the energy's Schott derivative is (28/3) L₀ and the
conservative error of the E = 0 start is ~430 L₀ in d̈. The from-rest runs are not run (section 7).

## 7. Verdict (written 2026-12-17 02:57 PST, after t1's ruling to close with this result)

t1 ruled: close with this result; do not type the 4PN equations; do not start the from-rest runs, because the conservative
offset of 6.2 item 3 (~430 L₀ in d̈) would dominate them. "Not run" is not "passed": the from-rest table, η(τ), the radiated
energy against `backreaction_toy.py` and the scaling to Shirokov's m/d = 1.43e-3 do not exist.

Acceptance and control tables of the closing comment: `pn_reaction12_table_output.txt`, from `pn_reaction12_table.py
<RAW>/I12-rpi5/checks` (P2n logs regenerated 2026-12-17 with the slope test; the first P2n logs predate it).

### 7.1 Verdict

Within the typed system (3PN conservative + the 2.5PN and 3.5PN reaction of (203)) the reaction does no work on a rigid pair.
Each reaction term is odd in the velocities, so it vanishes at v = 0, and Λ_on = Λ_off to 0.6-1.5 % at f = 0.05 and V_thr = 0.02 (6.1). This
is the situation of the ALD force on hyperbolic motion, where the reaction force is zero although the charge radiates; the
analogy is t1's and I have not checked it here. The toy's assumption that the mechanical E_tot falls at −L₀ is therefore not
what these equations give. At this order the loss L₀ has to sit in field (Schott-type) terms that the typed equations do not
carry: *numerical evidence* for the control (N, C, H all fail; PT1 passes), *checked symbolically* for the Schott coefficient
(6.2 item 1). The toy's mechanism is not supported by the local reaction at this order. It is not refuted either: the control
cannot resolve L₀ (7.2). The verdict on M_B stays open; no finite-limit and no −∞ claim follows.

One caveat on "does no work": at f = 0.5 the On and Off runs differ (ε = 0.1: d/d₀ 0.46 against 0.94). By then the conservative
offset has given the pair a relative velocity and the reaction acts on it. I have not separated the two shares; the clean
statement is for f = 0.05.

### 7.2 Why no truncation short of 4PN conservative + 3.5PN energy can settle it

Units G = c = d₀ = 1, μ₁ = ε, μ₂ = −ε(1 + δ), and the typed rigid δ is 0.95ε, 1.06ε, 1.04ε at ε = 0.2, 0.1, 0.05. The relative
Newtonian acceleration is (μ₁ + μ₂)/d² = −εδ ~ ε². An nPN conservative term is ε^n times that.

| quantity | order in ε | where |
|---|---|---|
| Newtonian acceleration, rigid pair | ε² | counting |
| 3PN conservative acceleration (last order typed) | ε⁵ | counting |
| 4PN conservative acceleration (not typed) | ε⁶ | counting |
| measured offset of the E_rest = 0 start, −2(d/d₀ − 1)/τ² | 292 ε⁶ (ε = 0.1), 300 ε⁶ (0.05); 115 ε⁶ at 0.2 | D4, 6.2 item 3 |
| dE_S/dt at rest, typed Schott term (3.5PN) | (32/5) ε⁶ = (28/3) L₀ | symbolic, 6.2 item 1 |
| L₀ = (24/35) m⁶/d⁶ | 0.686 ε⁶ | RESULTS.md §2 |
| E_cons drift of the Off chain | −12 L₀ at ε = 0.1 and 0.05 | D4 |

The missing conservative terms and the missing 3.5PN energy term are of the same order, ε⁶, as L₀. A control that tests
Ė = −L₀ needs a conserved energy whose own non-conservation is well below L₀, so it needs the conservative dynamics through
4PN and the energy through 3.5PN. Truncating at 2PN gives Λ_off = −204 and −859 (ε = 0.1, 0.05); at 3PN it is −11.9 and −12.8
(D3), a 17-fold and 67-fold drop, and then it stops falling with ε. That fits an error at ε⁶ with a fixed coefficient.
*Argued* (order counting plus D3); I have not typed 4PN and have not shown that it removes the residual.

### 7.3 Reported discrepancy, cause open

The typed Schott derivative at rest is −(28/3) L₀ and the loss to be matched is −L₀. Two causes are open, and I did not pick one:

1. The typed energy lacks a 3.5PN Schott energy, so the typed dE_S/dt at rest is not the whole conservative derivative.
2. L₀ is the pole-dipole luminosity for a source with zero monopole and zero total momentum (RESULTS.md §2); the typed pair has
   μ₁ + μ₂ = −mδ ≠ 0, so its flux at rest is not L₀.

A test that separates them (not run): the instantaneous 3.5PN flux of a general-mass pair at v = 0, from the octupole and
current-quadrupole formulas with the typed accelerations, compared with −(8/5) m₁² m₂² (m₁ − m₂)² / r⁶.

### 7.4 Other disagreements with repo text and with my own earlier text

- RESULTS.md §4 assumes Ė_tot = −L₀ as the only loss of the mechanical energy; 7.1 says the typed equations do not give that.
- Phase 3 rigid δ = 0.25, 0.1111, 0.0526 against the typed-energy rigid δ = 0.1908, 0.1064, 0.0521 (the 1PN formula against
  the 3PN energy); it enters 6.1 only through the starting data.
- P2 as written fails (4.1, 4.2): the typed balance's 2PN-relative coefficient is −35.5 (ν = 1/4) against the published
  −0.104, and the 4.5PN reaction is absent. P2s and P2n are post hoc (4.3, written 02:00-02:15 PST) and were accepted by t1.
- My 5.3 prediction "N passes with Λ_off = 0" was wrong: the typed E contains a Schott term with a conservative derivative at
  rest, and the reboost chain is not covariant at ε⁶ (6.2 items 1-2). The first rigid definition (a₁ = a₂) was also wrong and
  is kept as `ctl_run1_bell.txt`.

### 7.5 Not done

C0 (the typed E and (203) at 2.5PN against v2 `dEdt3PN` and `Etilde`, with a mutation) was not run. The from-rest runs, the
4PN equations and the Shirokov scaling were not run (see the head of this section).

## Review (coordinator, 2026-12-17)

Rerun on the Mac from `phase4/radiation`: `pn_reaction12_run.py --check=ctl` exits 1 with the stored control table
unchanged, and `pn_reaction12_ctl_diag.py --check=schott` exits 0 with the coefficient −(8/5) m₁² m₂² (m₁ − m₂)² / r⁶;
`--mutate=schott_coef` exits 1. P2 as written failed; P2s and P2n replace it post hoc, with the coordinator's agreement and
the residual-slope test kept. The coordinator ruled against typing 4PN and against the from-rest runs once the control
failed, since the E_rest = 0 start's conservative offset (≈ 430 L₀ in d̈) would dominate them. The summary of
`RESULTS.md` (item 4 and the verdict) now says the toy's first step is unsupported at 3.5PN and the question is open.
