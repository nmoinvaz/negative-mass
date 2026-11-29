# Follow-ups of #379 (G₉ reduction toward Ω₇): #438, #439, #437

Runner `negative-mass-mac-i437-me`, branch `wip/i437-g9-followups` (from main e56e5c7, which carries #379). Raw output in
`negative-mass-raw`: `I438-mac`, `I439-mac`, `I437-mac`. Each section below gives the result, the checks that stand behind it
and proposed text for `omega7_g9.md` and Paper III. The proposals were applied by the coordinator's review. Outputs of record
(the runs of record copied from the raw folders): `omega7_g9_followups_438_output.txt`, `omega7_g9_followups_439_output.txt`,
`omega7_g9_followups_437_output.txt` (stage 1) and `omega7_g9_followups_437_s2_output.txt` (stages 2 and 3).

## #438. SB and C0 with the constants at their closed forms

Script `omega7_g9_followups_438.py` (commit b64d8e9), raw `I438-mac`. Run from this directory:
`python omega7_g9_followups_438.py` (3 min 44 s, fresh chain, exit 0, 9 of 9). Controls: `--mutate=NAME`, optional
`--chain-cache=<pickle>`; nine controls, each fires exactly the set declared in A1 of the raw README (`ctl_summary_01.txt`).

**Result.** With Jmx = −49π⁵/1440, Jn2 = π⁴/240 − c₀, Jn3 = −c₃ − π²ζ(3)/16 + 105ζ(5)/128 declared, ΣB of the 190 boundary
terms is 0 exactly in sympy (12 terms before the substitution, no free symbol). ΣB = (Jmx − Jmx*)·P with
P = −512 q(−16π²q − 16π² − 121q³ − 288q² − 384q + 480ζ(3))/3 ≠ 0, so the sum vanishes at that value of Jmx and at no other. A
perturbed or sign-flipped Jmx fires SB1, SBS, JT, PL1, K1 and LN2r.

The constants in the total ΣB + const + Σ red⟨·⟩: Jn2 carries −100352π⁵/45, Jn3 and Jnl carry 0, Jmx carries a nonzero
polynomial in q, π, ζ(3). C0 as declared in #379 (all four coefficients 0) is therefore false as written, and its restated form
is C0r: after the closed forms are substituted no Jn symbol is left, the coefficients of c₀ and c₃ are 0, and the free symbols
are q, π, ζ(3), ζ(5), ζ(7), ζ(5,3), w7. The slope in w7 is −4π and f₈'s ζ(5,3) coefficient is −413696. LN2r: ∂f₈/∂ln 2 = 0.

**Blind spots (declared).** C0r and LN2r do not fire when Jn2 or Jn3 is shifted: a shift of Jn2 by π⁴/480 moves only the π⁹
coefficient of f₈, and Jn3 does not enter the total. The values of Jn2, Jn3 are guarded by JT2 (translation of N₂, N₃) and K1
(quadrature, 60 digits: Jmx 53.7, Jn2 61.0, Jn3 59.9). C0r tests which symbols remain, not their values; the value of Jmx is
guarded by JT, K1, SB1, SBS.

### Proposed text for `omega7_g9.md`

Rows of the table:

| boundary terms | ΣB[F] = 0 with Jn2, Jn3, Jmx at their closed forms | SB1, SBS | 0 exactly (sympy), no free symbol; ΣB = (Jmx − Jmx\*)P, P ≠ 0 (#438) |
| constants | no Jn symbol, coefficients of c₀, c₃ zero in the total | C0r | exact (#438); #379's C0 (coefficients of Jn2, Jmx zero) stays failed |

Paragraph "SB and C0": replace the last two sentences by: "#438 restated both with the constants declared at their closed forms
(Jn2 = π⁴/240 − c₀, Jn3 = −c₃ − π²ζ(3)/16 + 105ζ(5)/128, Jmx = −49π⁵/1440, checked against `mp.quad` to 53.7, 61.0, 59.9 digits).
ΣB is then 0 exactly and C0r holds; ΣB = (Jmx − Jmx\*)P shows that ΣB = 0 holds at that value of Jmx only. The failed forms stay failed."

### Proposed text for Paper III

"The boundary terms of the 190 integrations by parts sum to zero exactly (checked symbolically) once the three constants
N₂(π/2), N₃(π/2), MX(π/2) are given their closed forms; the sum is linear in the last, with a nonzero slope, so it vanishes at that value only."

## #439. Which masters carry ζ(5,3) into f₈'s coefficient −2¹²·101

Script `omega7_g9_followups_439.py` (commit 01296ba), raw `I439-mac`. Run from this directory:
`python omega7_g9_followups_439.py --out=<folder>` (144 s, fresh chain, exit 1 because T0 fails as declared, 9 of 10 pass).
Controls: `--mutate=NAME`, optional `--chain-cache=<pickle>`; eleven controls, each fires exactly the set declared in A1 of the
raw README (`ctl_summary_01.txt`).

**Result.** The coefficient of ζ(5,3) is −413696 = −2¹²·101 by three routes that share the table and the 190 recorded
integrations by parts and differ in where the sum is cut: layer A (the 38 monomials of I_final after #378's odd relations; 10
carry ζ(5,3)), layer B (the 45 even masters of the translation; 18 carry ζ(5,3) in the table, 17 with a nonzero net), and the
assembled total. All three equal −413696 exactly, with q-part 0 (T1–T4). ζ(5,3) enters only through weight-8 masters: 98 of
the 124 weight-8 entries of #378's table, none below weight 8 (T5: all 18 carriers used are of weight 8). The 101 does not
sit in any row. Each contribution is 2¹² times a rational whose denominator divides 10, and no numerator is divisible by 101;
the factor 101 appears only in the sum of the rationals, −101 (checked from `contrib_A.csv`, `contrib_B.csv`).

Layer A, monomials of I_final; `a_m` is the contribution to the coefficient, `share` is `a_m` over −413696
(`contrib_A.csv`):

| monomial of I_final | a_m | share |
|---|---|---|
| `lt^4*C^2` | 9732096/5 | −2376/505 |
| `lt^3*C*K2` | −1769472 | 432/101 |
| `lt^3*th*K3` | −460800 | 225/202 |
| `lt^5*D3` | −940032/5 | 459/1010 |
| `lt^4*N2` | 331776/5 | −81/505 |
| `lt*th*C^3` | −98304/5 | 24/505 |
| `lt*th*C*N2` | 16384 | −4/101 |
| `lt^2*th^2*C^2` | −49152/5 | 12/505 |
| `lt^2*D3^2` | 45056/5 | −11/505 |
| `lt*th^2*C*K2` | −4096 | 1/101 |
| sum | −413696 | 1 |

Layer B, even masters used by the translation; `[ζ(5,3)]` is the table's coefficient, `b_n` the contribution
(`contrib_B.csv`):

| master | [ζ(5,3)] in the table | b_n | share |
|---|---|---|---|
| `lt^4*C^2` | 81π/5 | 9732096/5 | −2376/505 |
| `lt^3*C*K2` | 81π/16 | −1769472 | 432/101 |
| `lt^3*th^3*C` | 9π/4 | −614400 | 150/101 |
| `lt^2*th^2*C^2` | 3π/5 | −2015232/5 | 492/505 |
| `lt^2*C*Q13` | π/4 | 327680 | −80/101 |
| `lt^3*th^2*D3` | 9π/10 | 245760 | −60/101 |
| `lt^5*D3` | 27π/4 | −940032/5 | 459/1010 |
| `lt^3*th*Q13` | −9π/40 | −122880 | 30/101 |
| `lt^2*th*C*D3` | 7π/40 | 114688 | −28/101 |
| `lt^2*C*G4` | 3π/20 | −49152 | 12/101 |
| `lt^4*P22` | −81π/10 | 165888/5 | −81/1010 |
| `lt^4*th*K2` | 81π/20 | 165888/5 | −81/1010 |
| `lt^3*th*G4` | −9π/40 | 30720 | −15/202 |
| `lt*th*C^3` | 9π/20 | −98304/5 | 24/505 |
| `lt^2*D3^2` | 11π/10 | 45056/5 | −11/505 |
| `lt*th*C*P13` | −π/8 | 8192 | −2/101 |
| `lt*th*C*P22` | −π/8 | 4096 | −1/101 |
| sum | | −413696 | 1 |

The two layers split the same total differently. `lt^4*C^2` carries the most in both (9732096/5, share −2376/505), and single
shares exceed 1 in size and cancel against others. Six names occur in both layers; five have equal contributions (`lt^4*C^2`,
`lt^3*C*K2`, `lt^5*D3`, `lt*th*C^3`, `lt^2*D3^2`) and `lt^2*th^2*C^2` does not (−49152/5 in A, −2015232/5 in B). Four monomials of
layer A are not masters (`lt^3*th*K3`, `lt^4*N2`, `lt*th*C*N2`, `lt*th^2*C*K2`); eleven masters of layer B are not monomials of I_final.

**Declared clause that failed (T0).** #439's premise read "98 of 124 weight-8 masters carry ζ(5,3) with rational
coefficients". The counts hold (98 of 124, none below weight 8). The coefficients do not: each is α·π with α rational and
nonzero (−81/10 … 81/5, T0b, 98 of 98), as Ω₇ = total/(4π) turns α·π into the rational contribution a = α/4 times the
rational weight of the master. T0 is kept as declared and fails in every run, including the controls; T0b states the
corrected form.

**Blind spots (declared).** T0 separates no control (it fails in every run). `red_coef` (a changed reduction coefficient) is seen
only by T3, because it changes the layers and not the assembled total. `item_dup` (a layer-A item duplicated) is not seen by T2,
and `drop_master` (a layer-B master removed) is not seen by T1. PL1 and PL2 run on planted inputs and fire only under `agg_dup`.
The tables are exact listings of what the three routes sum; they do not say why the total has the prime factor 101.

### Proposed text for `omega7_g9.md`

Replace the last sentence of the f₈ bullet by: "The coefficient of ζ(5, 3) is −413696 = −2¹²·101. It is the sum of 10
contributions of the monomials of I_final (and of 17 of the masters of the translation); ζ(5, 3) enters through weight-8 masters
only, 98 of the 124 of #378's table, with coefficients α·π, α rational; no single contribution carries the factor 101 (#439)."

Add to the table of checks: | ζ(5,3) coefficient | −413696 by three routes (I_final, masters, assembled total) | T1–T3 | exact (#439); T0's
clause "rational coefficients" failed as declared, the coefficients are α·π |

### Proposed text for Paper III

"The coefficient of ζ(5, 3) in f₈, −2¹²·101, was recomputed three ways from the reduction (from the monomials of the reduced
integrand, from the masters, and from the assembled total) and agrees exactly; ζ(5, 3) enters only through weight-8 masters."

## #437. The cause of #379's RD6 shortfall at cutoff V ≥ 18

Scripts `omega7_g9_followups_437.py` (stage 1, b812046) and `omega7_g9_followups_437_s2.py` (stages 2 and 3, 40b1944), graph
`omega7_g9_followups_437_graph.py` (`omega7_g9_followups_437_rd6.svg`), raw `I437-mac`. Run from this directory:
`python omega7_g9_followups_437.py` (219 s, fresh chain, exit 1: PLANT fails as declared, 3 of 4 pass) and
`python omega7_g9_followups_437_s2.py` (643 s, fresh chain, exit 0, 11 of 11). Controls: `--mutate=NAME`, optional
`--chain-cache=<pickle>`; 11 controls, each fires exactly the set declared in A1 and A3 of the raw README. The post hoc looks
`omega7_g9_followups_437_explore*.py` (no bars) are in the same folder.

**Result.** The shortfall is the quadrature error of the grid's own cumulative end integrals, which enter Φ(θ_V) and are
amplified at second order by u_V ≈ e^{V²/2}; it is not the treatment of the tail. With independent end values the tail
Φ(θ_V) − FP_{π/2}Φ is 1.19e-48 at V 18 (2.2e-64 at V 20), against −1.27e-20 from the grid's end values at N 40. Raising the
rule's order removes the shortfall: RD6 at V 18 is 28.40, 47.02, 56.43 at N 40, 48, 56 (140 digits). A planted antiderivative with the same
u-growth does produce an error ∝ u_V on this grid, but the plants do not reproduce the scan to a digit (PLANT fails by its bar).

![RD6 and the floor against V](omega7_g9_followups_437_rd6.svg)

| acceptance clause | result |
|---|---|
| a planted case reproduces the V scan to a digit | **not met**: PLANT fails (1.3e-37 to 1.9e-28 of u_V at V 18 for g = 1 … lt⁴, 2.7e-120 and 4.1e-120 for g = C, lt·C; the real floor at N 40 is 5.6e-91) |
| RD6 ≥ 30 on a grid at V 18 after the cause is removed | met, NS2: 47.02 (N 48), 56.43 (N 56), and 49.17 at V 20 (N 56) |
| a mutation that reintroduces the cause fires | met: `n_low` (N 48, 56 replaced by 40) fires NS1 and NS2 |

**Decomposition** (exact algebra, SP in stage 1): diff = E1 + E2 with E1 = quad(I − I_final) − [Φ(θ_V) − FP₀Φ], the rule's error
on dΦ, and E2 = Φ(θ_V) − FP_{π/2}Φ. At N 40: E1 + E2 = diff to 3.6e-100 relative at V 14, 16, 18 (E1 = −4.9e-41 at V 14–18, −3.6e-39 at V 20).
E2 uses the grid's end integrals of K2, K3, N2, N3, NL, MX, D4. K2 alone carries it (E2 with only K2 at its grid value:
−1.12e-20 of −1.27e-20 at N 40, V 18; K3 5.6e-34; with any other single generator E2 stays at the tail, 1.19e-48). The J symbols of the parameter ring follow the end
values of N2, N3, NL, MX; K2 and K3 have none.

Stage 2 and 3 checks, run of record (`run_02_stage2.log`; V = 18, 20 and N as stated; bars from A2, A2b):

| check | bar | reading | |
|---|---|---|---|
| NS0 | RD6 of #379 at N 40, V 14…24 within 0.15 | 30.5, 41.5, 28.4, 11.7, −0.0 | pass |
| NS1 | per step N → N + 8 the floor falls ≥ 1e6 | ratios 7.2e-15, 2.4e-19, 3.9e-10 (V 18); worst 3.88e-10 | pass |
| NS2 | RD6 ≥ 30 at (48, 18), (56, 18), (56, 20) | 47.02, 56.43, 49.17 | pass |
| NS3 | N 48, 56 agree within 0.15 digit (V 14, 16) | 30.47 / 30.47, 42.53 / 42.53 | pass |
| DPS | 140 against 200 digits at N 40 | 1.0e-41, 1.1e-41 | pass |
| IND0 | g_ind against nested `mp.quad`, ≥ 50 digits | 77.2 to 80.7 | pass |
| IND0g | grid end integrals against the same, ≥ 25 digits | 48.6 to 50.5 | pass |
| INDA | \|E2_ind\| ≤ 1e-6 \|E2_grid\| at N 40 | 9.4e-29 (V 18), 3.7e-61 (V 20) | pass |
| INDB | E2_ind from N 40 (200 digits) and N 48 (260), ≤ 1e-6 | 2.6e-73 | pass |
| INDC | E2_ind against diff(N 56, V 18), ≤ 1e-3 | 5.18e-4 | pass, thin |
| QLAW | E2(½), E2(2) over E2(1) = ¼, 4 within 1e-3 | 0.25, 4.0 at V 18, 20 | pass |

Stage 1: ID 0 monomials left (pass), H0 reproduces #379's RD6 at V 8…24 (pass), SP (pass), **PLANT fail**.

**Disagreements and blind spots, kept.**

1. **#379's "nearly independent of N" (29.4 at N 60) is not the end-integral floor.** That run used 100 working digits
   (`diag_02`), where RD6 cannot exceed dps − log10 u_V = 29.6. `explore_05` (post hoc, no bar), V 18: N 48, 56, 60 at 100
   digits give 29.04, 29.35, 29.45; at 140 digits N 48 gives 47.02 and N 60 gives 56.43. At N 40 the end-integral floor lies above both,
   so #379's independence of the precision (100 to 300 digits) at N 40 stands.
2. **The second-order law holds at N 40 and 48 only.** `explore_04`: at N 48 E2(½), E2(2) are 0.2499 and 4.0011 of E2(1) (quadratic); at
   N 56 they are 0.50000018 and 1.9999985 (linear), and K2 and K3 at their grid end values (−2.4e-69 and 1.5e-68) account for the whole
   6.16e-52 gap to E2_ind, the INDC margin. QLAW tests N 40 only. The first-order response to K2 and K3 is not cancelled by a J symbol.
3. **NS1 at V 18, N 48 → 56 is 3.88e-10**, not 1e-19: the floor there is the tail and the K2, K3 response, not the end-integral error.
4. **Stage-1 controls are blind.** `plant_pert` and `split_swap` fire only PLANT, which fails anyway; H0 fires under no control; `id_step` is
   seen by ID, PLANT, SP. Stage-2 blind spots are listed per control in A3 (e.g. `ind_nl` is seen by IND0 only, `ind_hi` by INDB only).
5. **E2_ind shares with the grid** the algebra Φ (190 steps), `value_end` and `pr_value`, the closed forms of #438 and
   `mast.constants_zero`; it shares no node value and no `cum_left`. IND0g ties `direct()` to `Nodes8`.
6. **What is not shown:** RD6 itself with independent end values in the production quadrature (no grid run); the exponent of the second-order
   law rests on three points (2.2e6, 2.3e6, 4.2e6 times the square of the largest end error at V 24, N 40, 48, 56, whose largest
   error is MX's, not K2's).

### Proposed text for `omega7_g9.md`

Status line: replace "The cause of RD6's shortfall is **not established**." by "The shortfall of RD6 is the quadrature error of the grid's
cumulative end integrals amplified by u at the cutoff (#437); it is gone at 48 and 56 nodes per panel (47.0, 56.4 digits at V 18)."

Paragraph "RD6 (28.5 < 30), not repaired": replace the last four sentences (from "The rise to V = 16 …" to "The cause is not established.") by:
"The rise to V = 16 is consistent with the neglected tail beyond the cutoff. From V = 18 the difference is the grid's end-integral
error, which enters Φ(θ_V) at second order and is multiplied by u ≈ e^{V²/2}; it falls with the order of the rule (RD6 at V 18:
28.4, 47.0, 56.4 at N 40, 48, 56, 140 digits) and is independent of the working precision only where it lies above the roundoff
floor dps − log10 u (29.6 at 100 digits, which is why N 60 read 29.4 at 100 digits). The independent tail is 1.2e-48 at V 18
(#437, E2_ind). The nominal grid is unchanged and RD6 on it stays failed."

Table of checks, RD6 row: append "; cause and removal by N ≥ 48: #437 (NS2: 47.02, 56.43)".

### Proposed text for Paper III

"On the nominal quadrature grid the numerical identity ∫I = ΣB + ∫I_final holds to 28.4 digits at cutoff V = 18, short of the 30
digits asked. The shortfall comes from the cumulative end integrals of the grid, whose error enters the antiderivative at second
order and is multiplied by e^{V²/2}; with 48 and 56 nodes per panel the identity holds to 47.0 and 56.4 digits (numerical evidence)."
