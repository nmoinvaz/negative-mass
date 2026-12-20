# E₋ for a zero-vorticity flat-slice warp drive (#91)

Status: **design, committed before any run.** The script is [`irrotational.py`](irrotational.py) and its stdout will be
[`irrotational_output.txt`](irrotational_output.txt). Raw logs go to negative-mass-raw `I91-rpi5/`. Numbers appear in this
note only after the runs of record, in a section added at the end.

The question is the one #66 left open. Natário's drive has tr K = 0 and E₋ ∝ v there, and that O(v) comes from ½∫|J|. Does
the O(v) term need vorticity? For X = ∇φ the vorticity and J both vanish, so [`mass_bounds.md`](mass_bounds.md) item 3 gives
E₋ = ∫(−μ)₊ and E₋ = C v² exactly. That is a hand consequence ([`natario.md`](natario.md), last section). This work computes
it, and computes C.

## 1. The drive

Flat slice, lapse 1, shift β = −X, K_ij = −(∂_iX_j + ∂_jX_i)/2 (#58's sign). X = ∇φ with φ = v x g(r), r = |x|, x the
coordinate along the motion (in 4D, x → x − v t).

    X = v [ g e_x + x g′ x⃗ / r ],      K_ij = −∂_i∂_jφ,      tr K = −∇²φ = −v x (g″ + 4 g′/r).

**The join.** R = 1. For a step s(r) = S((r − R₁)/(R₂ − R₁)) with S(t) = h(t) / (h(t) + h(1−t)), h(t) = exp(−1/t) for t > 0
and 0 otherwise (C^∞, S = 0 for t ≤ 0, S = 1 for t ≥ 1, S′(½) = 2),

    g(r) = 1 − s(r) + s(r) c / r³,       c = R³ = 1.

So g = 1 exactly for r ≤ R₁ (X = v e_x there) and g = c/r³ exactly for r ≥ R₂ (X = ∇(c v x / r³), a dipole field with
∇·X = 0 and tr K = 0 outside). g is C^∞, so the third derivatives that J needs and the second derivatives that μ needs are
continuous. c is free. c = R³ makes φ continuous at the centre of the wall, as for a uniformly polarized ball whose boundary
layer is smoothed. Other c are not computed (recommended task).

**The wall width.** #90 measures a wall by Δ_w = √(12 var), the variance of the density |s′|. The tanh wall of #58 has
Δ_w = π/σ. The step has Δ_w = k_S Δ with k_S = √(12 var S′) = 0.568352 (computed once, in the script, and checked there).
The join is centred at R: R₁ = R − Δ/2, R₂ = R + Δ/2 with Δ = π/(σ k_S). This is the definition of σ here.

| σR | Δ | R₁ | R₂ | allowed |
|---|---|---|---|---|
| 2 | 2.764 | −0.382 | 2.382 | no (R₁ < 0) |
| 4 | 1.382 | 0.309 | 1.691 | yes |
| 8 | 0.691 | 0.655 | 1.345 | yes |
| 16 | 0.345 | 0.827 | 1.173 | yes |
| 32 | 0.173 | 0.914 | 1.086 | yes |

σR = 2 is not run. The table of record has four widths, not five. (These values are the hand preview; the script prints
them and a check compares them.)

## 2. What follows by hand (each is checked, none is assumed)

Write u = cos θ = x/r, and 16πμ = (tr K)² − K_ijK^ij = (tr H)² − |H|² for H = Hess φ.

1. **J = 0 and curl X = 0** identically, since X = ∇φ. The momentum constraint gives J_i = (1/8π)(∂_jK_ij − ∂_i tr K) = 0.
2. **Closed form.** 16π μ = 2v² g′ [ 2u² (r g″ + 3 g′) − g′ ]. The (g″)² terms cancel because K ∝ n nᵀ is rank 1 there.
   Outside the wall (g = c/r³) this is −18 v² c² r⁻⁸ (1 + 2u²), which is −|K|²/16π.
3. **E = 0 and P = 0.** The slice is flat, so E_ADM = 0. P(r) = ∮(K_ij − δ_ij tr K) n_j dS = 0 at every radius, wall included,
   by the divergence theorem, since ∂_jK_ij = ∂_i tr K = −∂_i∇²φ and the integrand of P_i is their difference. With the
   tr K term dropped, P_x(r) = −∮∇²φ n_x dS, which is nonzero at a radius inside the wall and zero elsewhere.
4. **E_Eulerian = ∫μ dV = 0.** For any X, 16πμ = ∂_i(X_i ∂_jX_j − X_j ∂_jX_i) − ½|∇×X|². For ∇×X = 0 the integral is a boundary
   term that vanishes (X ~ r⁻³). For Natário's X the same identity gives E_Eul = −(1/32π)∫|∇×X|² dV, which is a planted check
   on his table. In the radial form of item 2, r² ∫μ dΩ = (v²/6)(r³ g′²)′, so ∫μ dV = (v²/6)[r³g′²]₀^∞ = 0.
5. **Corollary of 4: E₋ = ∫(−μ)₊ = ∫μ₊.** The positive and negative parts of μ have equal integrals. So **E₋ is unchanged
   when μ → −μ.**
6. **E₋ = C(σR) v² for every v**, by homogeneity (K ∝ v, J = 0). The local exponent is 2 at every v, not only at small v.
7. **Angular integral.** With α = g′(r g″ + 3g′), β = g′²: 16πμ = 2v²(2αu² − β), so ∫(−μ)₊ dΩ = (v²/4) ∫₋₁¹(β − 2αu²)₊ du, and
   ∫₋₁¹(β − 2αu²)₊ du = 2β − 4α/3 if α ≤ 0, else 2(β u₀ − 2α u₀³/3) with u₀ = min(1, √(β/2α)). So E₋ = ∫ r² dr (that)
   is a 1D radial integral.
8. **Tail.** For r ≥ R₂, α = −β = −9c²r⁻⁸, and E₋(r ≥ R₂) = (3/2) v² c² R₂⁻⁵.
9. **First order spinor (expected, tested by C_FIRST).** At O(v) the solution of D̃ε = 0 with ε₀ constant is a gauge term,
   ε − ε₀ = ½X_jγ^jγ⁰ε₀ (pure shift, no curvature at this order) and ∇̃ε = O(v²). Then G = (1/4π)∫|∇̃ε|² = O(v⁴), and
   ∫μ|ε|² = ∫μ(|ε|² − |ε₀|²) = O(v⁴) as well, since ∫μ = 0. The Witten identity here is a balance of two O(v⁴) terms,
   not the pointwise cancellation of #66. The residual is measured relative to G.
10. **tr K is odd in x**, so it takes both signs for every v, and ∫tr K = 0. The set E of #63 is not excluded by one-signedness.

The claim in the issue that "a sign mutation of μ breaks the exponent check" cannot hold: by 5 and 6 neither E₋ nor its
exponent changes under μ → −μ. The sign of μ is checked symbolically (two routes) and by the identity, and
the J = 0 energy checks are required to stay silent under that mutation (section 4). The exponent check is made able to fail in
another way: it runs a numerical J (finite differences of K), so a drive with vorticity gives p → 1 (section 4).

## 3. Routes

**Symbolic (exact, sympy).** X from φ with jets g, g′, g″, g‴ at r_s as symbols and natario.py's hand chain rule
(`d(e, c) = ∂_c e + ∂_r e · x_c/r + Σ ∂_{G_k} e · G_{k+1} x_c/r`, `is_zero` by remainder modulo z² − (r² − x² − y²)).

- Route 1, 3+1 constraints at t = 0: K from X, 16πμ = (tr K)² − K_ijK^ij, 8πJ_i = ∂_jK_ij − ∂_i tr K.
- Route 2, 4D: Einstein tensor of g = [[−1 + |X|², −X_j], [−X_i, δ_ij]] with X = X(x − vt, y, z); μ = G_ab ν^aν^b/8π, J_i = −ν^a G_ai/8π,
  ν = (1, X).

The routes share sympy and the form of X, and share nothing else (route 2 builds Γ and Ric from the 4-metric).

**Numerical, in (r, u) at azimuth 0.** K from the lambdified symbolic Cartesian K (route 1). μ = ((tr K)² − K_ijK^ij)/16π
from that K, so a vorticity in K shows up in ∫μ. J from fourth-order central differences of that K (step 1e-3 Δ, scaled
by r/2 beyond r = 2), checked against Natário's closed-form J, which is nonzero. The closed form of item 2 is not in this
path: it enters only the cross-checks (C_NUM at random points, C_ANG, C_QUADT, κ_K). The pointwise minimal split is
natario.py's `minus_density`.

**Quadrature.** Radial: Gauss–Legendre panels on [R₁, R₂] (npan × nper) and on the tail by s = R₂/r (ntail nodes). Inside r ≤ R₁,
μ = 0 exactly. Angular: Gauss–Legendre in u (nu nodes). Weight 2π r² w_r w_u. Reported nodes (npan, nper, ntail, nu) =
(40, 16, 64, 96), doubled (80, 32, 128, 192). The table of record is the 2D quadrature, as in #66, so that it sits beside
Natário's like with like. The closed-form angular integral (item 7) is the cross-check. A cut datum has no tail and has
panels (npan/2, nper) on [R₂, r_b] instead.

**Spinor solve.** natario.py's `solve_spinor(fields, L, N, eps0s, shift=0.5)` with `fields(X)` returning (K, μ, J), called
read-only. The module is loaded by importlib with `sys.argv = [path, "--part=none"]`, stdout redirected, SystemExit caught. Its
mutation switch is the module variable `MUT`, which my `--mutate` sets for the mutations that live in its code.

**The identity datum is a tail-cut copy of the drive.** The identity is exact on a torus only for data that are smooth and
periodic. The dipole tail has K ~ r⁻⁴, odd in x, so K jumps at the faces of a box, and the periodic data carry a sheet of J at
the faces that the closed forms leave out. (The size of that term is about L⁻⁵ and falls too slowly to reach by growing L on
this machine.) The identity is therefore run on g_id = g · (1 − S((r − r_a)/(r_b − r_a))) with r_a = L/2, r_b = 0.9 L, which is
the same drive inside r_a and compactly supported in the box. It is still irrotational, so items 1 to 6 hold for it, and the
closed forms apply with g_id's jets (Leibniz, from sympy-lambdified S derivatives). The note reports E₋(g_id)/E₋(g) from
quadrature, and the grid E₋ of g_id against its quadrature. The identity is not run on the infinite-tail datum.

## 4. Checks, mutations, pass criteria

Thresholds sit at least three orders above the expected quadrature or rounding error and at least three orders below the
effect of the mutation that targets them; the margins are logged at the run. Every check has a name `C_…` in the script and a `--mutate=` that makes it fail. `--controls` runs the table below in
subprocesses. It requires each named check to fail, each "silent" check to still pass, every unmutated quick run to pass, and
every check to be named by a mutation. Thresholds are fixed here, before any run. A miss is reported as a miss.

| part | check | what it tests | pass |
|---|---|---|---|
| sym | C_CURL | ∂_iX_j − ∂_jX_i = 0 | symbolic zero |
| sym | C_TRK | tr K = −v x (g″ + 4g′/r) | symbolic zero |
| sym | C_MU3, C_MU4 | μ by 3+1 and by G_ab equals item 2 | symbolic zero |
| sym | C_J3, C_J4 | J = 0 by 3+1 and by G_ab | symbolic zero |
| sym | C_NUM | numeric (r, u) forms = lambdified Cartesian forms, wall and tail points | 1e-12 relative |
| sym | C_PROF | g, g′, g″, g‴ against 30-digit differentiation, three widths | 1e-9 relative |
| sym | C_JOIN | g = 1 below R₁, c/r³ above R₂, jets 0 to 3 at R₁ ± ε and R₂ ± ε against the exact values [1, 0, 0, 0] and the tail's analytic jets, ε = 1e-9 Δ | 1e-12 absolute below, 1e-12 relative above |
| sym | C_WIDTH | k_S, R₁, R₂ against the table above; Δ_w of s′ by quadrature | 1e-9 |
| adm | C_ADM | E = 0, max P(r) at r = 0.5, 0.9, 1.0, 1.1, 2, 8 (v = 1), against max\|K\| r² | 1e-9 relative |
| adm | C_SCHW, C_BY | Schwarzschild E = m ψ(R)³, Bowen–York P (as in #66) | 1e-6, 1e-10 |
| energy | C_QUADT | tail quadrature against item 8 (planted, exact) | 1e-8 relative |
| energy | C_REPRO | this quadrature on Natário's fields reproduces `natario_output.txt` E₋, E_Eul | 1e-5 relative, 28 rows |
| energy | C_OMEGA | Natário E_Eul = −(1/32π)∫|∇×X|² dV, ∇×X by sympy from his X (planted, item 4) | 1e-6 relative |
| energy | C_SPL0 | at J = 0, μ₋ = (−μ)₊ at every node (1e-14), and E₋ with the finite-difference J differs from E₋ with (−μ)₊ by no more than the Lipschitz bound ½∫\|J_fd\| dV / E₋ (item 5) | 1e-14, and the bound |
| energy | C_FDJN | finite-difference J of Natário's K = his closed-form J (planted J ≠ 0) | 1e-6 of max\|J\| |
| energy | C_FDJ0 | finite-difference J of this drive vanishes, all σ | 1e-6 of max\|∂K\| |
| energy | C_ENUL | ∫μ dV = 0 (item 4) | 1e-7 of ∫\|μ\| dV |
| energy | C_ANG | closed-form angular integral (item 7) = 2D quadrature | 1e-4 relative |
| energy | C_CONV | E₋ converged under node doubling | 1e-4 relative |
| energy | C_EXP | local exponent p = d ln E₋/d ln v, every pair of v (0.001 … 5) | \|p − 2\| < 0.005 |
| energy | C_EXPNAT | the same code on Natário's fields (his closed-form J) gives p at v ≤ 0.01 | \|p − 1\| < 0.02 |
| kappa | C_KAP | κ_K by the radial formula and by 3D quadrature of ‖tr K‖_{L³} | 1e-8 relative |
| kappa | C_L3 | the L³ routine on tr K = a exp(−r²), exact ‖·‖₃³ = a³ π^{3/2}/3^{3/2} (planted) | 1e-10 relative |
| identity | C_PORT | ported solver reproduces #58's (Alcubierre, σR = 2, v = 0.5, L = 8, N = 64) | 1e-9, same iterations |
| identity | C_NATID | #66's identity on Natário (σR = 4, v = 0.5, L = 5, N = 128 in every mode; e₁, e₊, e₋), \|G + ∫T\| over G + \|ξ₀\|∫\|J\| | 1e-8 |
| identity | C_ITER | ε ≠ ε₀: iterations ≥ 3 and ‖ε − ε₀‖_rms > 1e-3 ‖K‖_rms | strict |
| identity | C_RES | \|D̃ε\| at the solver's tolerance, relative to \|B(ε₀)\| (the solver's `res`) | 1e-8 |
| identity | C_WIT | \|G + ∫T\| / G at the finest grid of each case (G ~ v⁴, so this is a strict scale; the same residual over G + ∫\|μ\| dV is printed beside it), e₁ and, where run, e₊, e₋ | 1e-3 |
| identity | C_FIRST | ‖ψ‖ / ‖½X_jγ^jγ⁰ε₀‖ − 1 at v = 0.01 and v = 0.005, σR = 4, L = 4, N = 128 (96 in `--quick`) (item 9; the unit norm of γ^jγ⁰ε₀ is tested in the script first) | < 0.1 at 0.01, and the miss at 0.005 is below 0.6 times the miss at 0.01 |
| identity | C_GEUL | grid ∑μ dV = 0 (g_id), finest grid | 1e-5 of ∑\|μ\| dV |
| identity | C_GEM | grid E₋ of g_id = its quadrature | 1e-3 relative |

**Mutations.** Each runs in a subprocess. "Fails" are checks that must fail, "silent" are checks that must still pass.

| mutation | what it does | must fail | must stay silent |
|---|---|---|---|
| `curl` | doubles X_y (X is no longer a gradient) | C_CURL, C_J3, C_J4, C_FDJ0, C_ENUL, C_EXP, C_ANG | |
| `beta2` | K × 2 in route 1 | C_MU3, C_TRK | |
| `Jsign` | sign of J in route 1 | none (J = 0 is sign blind) | C_J3 |
| `nusign` | ν = (1, −X) in route 2 | C_MU4 | |
| `prof3` | negates g‴ (g‴ enters no field of this drive, only the continuity and profile checks) | C_PROF | |
| `join` | replaces S by the cubic 3t² − 2t³ (only C¹) | C_JOIN | |
| `width` | Δ_w = Δ instead of k_S Δ | C_WIDTH | |
| `adm_notr` | drops tr K δ_ij from P | C_ADM | |
| `adm_m`, `adm_p` | as #66 | C_SCHW, C_BY | |
| `quad` | skews the u weights | C_QUADT, C_REPRO, C_ANG, C_ENUL | |
| `coarse` | nodes (4, 4, 8, 8) | C_CONV | |
| `musign` | μ → −μ in the energy part, in the symbolic route 1 and in the solver | C_MU3, C_QUADT (the tail alone is one-signed), C_REPRO (Natário has J ≠ 0, so its split is not sign blind), C_WIT | C_ENUL, C_EXP, C_CONV, C_ANG, C_SPL0 (item 5: the total E₋ and p do not see the sign) |
| `natJ0` | J set to 0 on Natário's fields | C_EXPNAT, C_REPRO | |
| `fdj` | drops the ∂_i tr K term of J in the finite-difference route | C_FDJN, C_FDJ0 | |
| `omega` | 1/16π for 1/32π | C_OMEGA | |
| `kap` | ‖tr K‖_{L²} for L³ | C_KAP, C_L3 | |
| `port` | natario's (sign of tr K in D̃) | C_PORT, C_WIT | C_NATID (tr K = 0 there) |
| `norm` | natario's (norm of G, 2π for 4π) | C_PORT, C_WIT, C_NATID | |
| `split_old` | natario's old split (no −μ branch) | C_SPL0 | |
| `notrk` | removes tr K from K in the solver call | C_ITER | |
| `loose` | solver tolerance 1e-4 | C_RES | |
| `kx2` | K → 2K in the identity datum (μ from it), the comparison X unchanged | C_FIRST | C_WIT |
| `mucoef` | 3 g′ → 2 g′ in the numeric closed form of μ | C_NUM | |
| `mugrid` | skews μ on the identity grid by 1 + 0.1 r | C_GEM, C_GEUL | |

The `musign` row has a prediction that can fail: if a silent check fires, or a named check stays silent, item 5 is wrong or
the check is blind, and the note says so. In `curl`, C_ANG fires because item 7 assumes J = 0.

## 5. What is reported

For each σR ∈ {4, 8, 16, 32} and v ∈ {0.001, 0.01, 0.1, 0.5, 1, 2, 5} (Natário's list):

- E₋, E_Eulerian, E₋/v², κ_K, and Natário's E₋ and E_Eul at the same (σR, v) from `natario_output.txt` (σR = 4, 8, 16, 32 rows),
  with the ratio. The local exponent table.
- κ_K against 1 and √3, and the v where κ_K = 1 and √3 for each σR (κ_K is linear in v).
- E and P(r) with their values.
- The identity (amended, section 8): σR = 4, v = a v₁ with a = 0.25, 0.5, 0.9 (v₁ the κ_K = 1 value of g_id), L = 4, N = 64, 96, 128
  (e₁, and e₊, e₋ at a = 0.9), and σR = 8, a = 0.5, L = 3, N = 128, 160. One diagnostic row, σR = 4, a = 0.5, L = 6, N = 96, has the
  grid spacing h = 0.125 of (L = 4, N = 64) and is shown and not judged. σR = 16 and 32 are not run: Δ = 0.345 and 0.173 need
  h of about 0.015 and 0.008, N of about 270 and 500 in the smallest box that holds the join, and N = 160 already peaks at 4 GB
  here. The table says "not run" there, with the reason.
- The half-width at which E₋(g_id)/E₋(g) is within 1e-3 of 1, from quadrature at r_a = 3, 4, 6, 12.

## 6. What this does not show

- It does not show that E₋ is small for a physical warp drive. The drive here is a particular irrotational family with c = R³,
  and its tr K carries both signs.
- C is a number for this family. It does not bound E₋ over all X = ∇φ.
- The identity is checked on the tail-cut datum, not on the infinite-tail drive.
- The exponent 2 is exact by homogeneity once J = 0. The check that can fail is that nothing in the code path puts an O(v) term
  in, and it is shown to fail on a rotational mutation.
- κ_K between 1 and √3, and the set E of #63, are not run.

## 7. Runs

Pilots first (amended, section 8): σR = 8, a = 0.5, L = 3, N = 160 (`--idcase=8:0.5:160`, the largest grid) and σR = 4, a = 0.9,
L = 4, N = 128 with e₁, e₊, e₋ (`--idcase=4:0.9:128:full`, the most iterations), to time one solve and read memory. Detached,
`nice -n 10`, `OMP_NUM_THREADS=1`, one process at a time. The pilots are not results of record. Then
`python notes/warp/irrotational.py --part=all` and `python notes/warp/irrotational.py --controls` from the repository root,
each with its HEAD recorded in the raw folder's README.

## 8. Amendments after the first quick runs and before any run of record (2026-12-19)

Nothing below changes a threshold. Each item says what missed, the cause that was found, and what changed. The logs are in the
raw folder `I91-rpi5` (`quick/`, `probes/`); `probes/probe_output_transcribed.txt` was copied by hand from the terminal, and
the run of record reproduces its L = 4 rows and the diagnostic row.

**8.1 The first `--part=identity --quick` run missed six checks** (σR = 4, κ_K = 0.5, L = 6, N = 96, h = 2L/N = 0.125;
`quick/identity_quick1_L6_N96_discrepancies.log`): C_NATID 2.6e-8 (needs 1e-8), C_FIRST 0.0021 at both v, C_RES 1.7e-7, C_WIT
7.2e-2, C_GEUL 2.9e-4, C_GEM 1.4e-3. The solver port reproduces #58 bit for bit (C_PORT passes), so the solver is not the cause.

**8.2 Cause: the grid spacing h, and nothing else that was varied.**

- C_NATID. `natario_output.txt` prints |G + ∫T|/(G + |ξ₀|∫|J|) = 2.57e-8 for e₊ and e₋ at N = 96 and 8.40e-12 at N = 128 (σR = 4, v = 0.5, L = 5). The
  control at N = 96 reproduces that number. The design wrote N = 96 in `--quick` against a threshold that only N = 128 meets.
  The control now runs N = 128 in every mode (8.4e-12).
- The identity miss depends on h alone. (L = 4, N = 64) and (L = 6, N = 96) have the same h = 0.125 and give |G + ∫T|/G =
  7.23e-2 and 7.19e-2, and grid ∫μ/∫|μ| = −2.80e-4 and −2.86e-4. It then falls geometrically with h:

| L | N | h | \|G + ∫T\|/G | grid ∫μ / ∫\|μ\| | \|D̃ε\| / \|B(ε₀)\| |
|---|---|---|---|---|---|
| 4 | 64 | 0.1250 | 7.23e-2 | −2.80e-4 | 5.1e-7 |
| 4 | 96 | 0.0833 | 4.50e-3 | −8.1e-6 | 2.1e-8 |
| 4 | 128 | 0.0625 | 3.24e-4 | −8.2e-7 | 1.2e-9 |
| 4 | 160 | 0.0500 | 5.39e-5 | +2.0e-7 | 8.8e-11 |
| 6 | 96 | 0.1250 | 7.19e-2 | −2.86e-4 | 1.75e-7 |
| 6 | 128 | 0.0938 | 1.35e-2 | +3.6e-5 | 2.8e-8 |
| 6 | 160 | 0.0750 | 2.55e-3 | +6.7e-6 | 2.4e-9 |

  The join is C^∞ and not analytic, and the wall (Δ = 1.38 at σR = 4) carries K on a width of a fraction of Δ. The grid
  ∫μ dV = 0 is a quadrature of a quantity that is exactly zero, and G ~ v⁴ is about 1.5 % of ∫|μ| dV here, so the strict
  scale of C_WIT (relative to G) reads the quadrature error of the O(v²) terms at 1.5 % of its size. The residual of the solve
  is not at the iteration tolerance 1e-11 of the design's wording: it falls with h in step with the other terms, and its
  cause was not isolated further (a candidate, untested, is the zero mode of B(ε) that each Picard step drops).
- C_FIRST. At L = 6, N = 64 (h = 0.1875) ratio − 1 is −2.10e-3 at v = 0.01 and −2.08e-3 at v = 0.005: a floor that does not
  depend on v, so the design's second criterion (miss at 0.005 below 0.6 times the miss at 0.01) could not hold; the design
  had no floor. At L = 4 the misses at N = 64, 96, 128 are 6e-5, 2e-5, 2e-5 at v = 0.01 and the floor is below the v-dependent part.

**8.3 What changed.** The identity cases move to h ≤ 0.0625 for σR = 4: L = 4 with N = 64, 96, 128 (the finest grid is judged),
ra = 2 and rb = 3.6. The datum is still g_id with ra > R₂ = 1.691. σR = 8 runs at L = 3 (ra = 1.5 > R₂ = 1.345) with N = 128, 160.
The quick identity case is σR = 4, κ_K = 0.5, L = 4, N = 128 (`quick/identity_quick2_L4_N128.log`: C_WIT 3.2e-4, C_RES 1.2e-9,
C_GEUL 8.2e-7, C_GEM 2.2e-5, C_FIRST 2.4e-5 and 7.7e-6 at N = 96, C_NATID 8.4e-12, all within the declared thresholds). C_FIRST
uses L = 4. One diagnostic row (L = 6, N = 96) is run and not judged. C_RES, C_WIT, C_GEUL and C_GEM are judged at the finest
grid of each judged case only. σR = 16 and 32 identities are not run (section 5).

**8.4 Other misses found while writing the script, all before a run of record.**

- C_JOIN compared jets at R₁ ± 1e-9 Δ for a jump below 1e-10, and the smooth tail's own g⁗ variation (2.5e-8 to 8e-8) is above that.
  The test was mis-specified. It now compares the jets with the exact values on both sides (row above).
  The `join` mutation (cubic smoothstep) also fires C_PROF and C_WIDTH, not only C_JOIN.
- C_ADM gave nan for σR = 32 inside the bubble (K ≡ 0, scale 0) and `max()` dropped it silently. It uses a global K scale there and
  a non-finite value now fails the check.
- C_SPL0 compared E₋ with the finite-difference J to E₋ with (−μ)₊ at 1e-9; the finite-difference J carries noise of about 1e-9
  relative, so the two differ by 2.3e-9 at the first run. The split is ½-Lipschitz in |J| (item 5), so the difference is bounded
  by ½∫|J_fd| dV / E₋ (4.2e-8 at the quick run, difference 2.3e-9). The 1e-14 node-wise equality at J = 0 is unchanged.
- C_KAP failed at 1.1e-8 against 1e-8 because |tr K|³ has a kink at u = 0 under one Gauss–Legendre rule. The L³ routine uses two
  half-interval rules (4.2e-16 now). `--mutate=kap` still fires C_L3 and C_KAP.
