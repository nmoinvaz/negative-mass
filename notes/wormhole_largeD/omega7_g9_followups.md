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
