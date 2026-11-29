# Follow-ups of #379 (G₉ reduction toward Ω₇): #438, #439, #437

Runner `negative-mass-mac-i437-me`, branch `wip/i437-g9-followups` (from main e56e5c7, which carries #379). Raw output in
`negative-mass-raw`: `I438-mac`, `I439-mac`, `I437-mac`. Each section below gives the result, the checks that stand behind it
and proposed text for `omega7_g9.md` and Paper III. The proposals are not applied.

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
