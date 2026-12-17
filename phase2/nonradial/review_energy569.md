# #570: independent review of #569's two energy theorems

Reviewer: a session that had not seen `energy569.md`.  Raw output: negative-mass-raw `I570-negative-mass-sprite1`.

This file has two parts.  Part 1 is the reviewer's own reading of each claim, written from the issue's statements,
#557's `energy557_current.py` and `energy557.md`, FS1978a and KM2014, **before** `energy569.md`, `energy569_PROGRESS.md`
and `energy569_*_output.txt` were opened.  Part 2 (the verdicts) was written after.

## Sources read

* **FS1978a**, ApJ 221, 937 (ADS page scan, 21 pages, text layer; `~/out570/papers/FS1978a/`).  Read §III b: Eq. (41)
  the conserved symmetric product, Eqs. (42), (43) (the scan is garbled there; I relied on Eq. (50) and the text after
  it), and Eq. (50) E_c = σ[(Re σ)⟨ξ₁, Aξ₁⟩ − ½⟨ξ₁, iBξ₁⟩] for ξ = ξ₁ e^{iσt}.  Text, p. 943: "since W is Hermitian ...
  and since E_c is real by equation (43), it follows that either σ is real or E_c vanishes.  This simply confirms the
  fact that if E_c is to be conserved for a mode which grows (or dies) exponentially, it must vanish."  Eq. (52) E_c/J_c
  = −σ/m.  The setting is a fluid star with operators symmetric on a closed domain.  Nothing in the text I read is
  addressed to an automated reader.
* **KM2014**, SIAM Rev. 56, 73, arXiv:1209.3185v2 (43 pages; `~/out570/papers/KM2014/`).  Read §1.1 to §1.3 and the
  closing remarks.  Eq. (7): JLu = νu gives 0 = Re ν (Ku, u) and (Lu, u) = −Im ν (Ku, u); "if ν lies in the unstable
  spectrum ... E[u] = (Lu, u) = 0". The Krein signature κ = −sign(Ku, u) is defined for purely imaginary ν; "the
  (traditional) Krein signature of non-imaginary points of σ(JL) ... is equal to zero".  The setting is a Hermitian L
  and a skew J on a space in which u lies, with no boundary term. Nothing in it is addressed to an automated reader.
* #557: `energy557_current.py` and `energy557.md` (the Noether pair and the claim 2 Re s E(<R) + F(R) = 0).

Both papers treat a closed system (a star, or a finite or periodic domain).  In the parts I read neither contains a flux through a sphere, a
mode that radiates, a pole or zero of an amplitude, or a rate formula.  So the radiating part of both theorems rests on
the reviewer's own reading below, not on these papers.

## Part 1: the reviewer's own reading (before opening the note)

### Setting taken from #557

Real fields u_I(t, r), rows P u = δS₂/δu with time-independent coefficients and P = P⁺ (formal self-adjoint).  Then L₀ =
½ uᵀPu is an action whose Euler-Lagrange rows are P u; integrating the second-derivative terms by parts gives a
first-derivative form L₁ with the same rows.  Noether for t-translation gives e = π^t·u_t − L₁ and j = π^r·u_t with ∂_t
e + ∂_r j + u_t·(P u) = 0 for arbitrary u(t, r) (I rederived this from the Euler-Lagrange equation of L₁: ∂_t e =
(∂_tπ^t − ∂L₁/∂u)u_t − π^r ∂_r u_t = −u_t·Pu − ∂_r(π^r u_t)).  On solutions, ∂_t e + ∂_r j = 0.

### My reading of Lemma 1 (the balance on a mode)

Take a solution u = Re(U(r) e^{st}), s = η + iσ.  Then e and j are quadratic.  Write each as a part that carries no
oscillation, e^{2ηt} e_H(r) = ½ Re Q(U, Ū) e^{2ηt}, and a part that oscillates as e^{2st} and its conjugate.  The
functions e^{2ηt}, e^{2st}, e^{2s̄t} are linearly independent for σ ≠ 0, so ∂_t e + ∂_r j = 0 holds for each:
* H part: 2η e_H + ∂_r j_H = 0.  Integrate over (0, R): 2η E_H(<R) + F_H(R) − j_H(0) = 0, with E_H(<R) = ∫₀^R e_H dr,
  F_H = j_H.
* oscillating part: 2s e_B + ∂_r j_B = 0, the same with 2s.

Hypotheses I need beyond the equations: (L1a) the pair (e, j) is the Noether pair of one chosen L₁ (E(<R) depends on
that choice by a boundary term k(R) − k(0): if e' = e + ∂_r k, j' = j − ∂_t k then both still balance, so "the energy
inside R" is defined only once L₁ is fixed.  On the H part E' = E + k_H(R) and F' = F − 2η k_H(R), so 2ηE' + F' = 0
still holds, but both E(<R) and F(R) change: the sign statement of Theorem A holds for the chosen (e, j), not for every
pair); (L1b) j_H(0) = 0, i.e. regularity at the centre; (L1c) time-independent coefficients, so the identity holds
without a source; (L1d) the field is in RW gauge and the six rows are the full set: the Noether pair is that of the
gauge-fixed action (FS1978a §III c: E_c is not invariant under trivial displacements, so the energy is the RW-gauge
canonical energy).

### My reading of Theorem A

(i) *Total energy zero.*  For an outgoing mode with Re s = η > 0 every component of U decays as e^{−ηr}·(power), so
F_H(R) → 0 and E_H(<R) → E_H(total), finite.  Then 2η E_H(total) = −lim F_H(R) + j_H(0) = 0, so E_H(total) = 0.  The
same for the oscillating part with 2s ≠ 0.  This is FS1978a's Eq. (50) argument and KM2014's Eq. (7), with the new input
that the boundary term at infinity is zero because the growing mode decays outward.  Hypotheses: η > 0 (needed to
divide, and for the decay); **an outgoing-only mode at the pole decays in r in every field**, including the scalar tail
and every metric component, with the products in e and j integrable; a single regular centre. (ii) *Sign.*  E_H(<R) =
−F_H(R)/(2η), so for η > 0: E_H(<R) < 0 exactly where F_H(R) > 0, where F_H = j_H is the time-averaged flux in the +r
direction.  This is an equivalence including zero.  It holds for every R, not only large R; it needs no hypothesis
beyond (i).  The picture: the negative cavity energy cancels the positive energy of the outgoing field outside R, which
is ∫_R^∞ e_H = F_H(R)/(2η) when the outer field is a single outgoing wave.

### My reading of Theorem B

Let ψ(r; s) be the solution regular at the centre and ψ → A_in(s) e^{s(t+r)} + A_out(s) e^{s(t−r)} at large r (one open
channel).
* Reality of the rows: ψ(r; s̄) = conj ψ(r; s), so A_in(s̄) = conj A_in(s), A_out(s̄) = conj A_out(s).
* Time reversal: the background is static.  If the rows are invariant under t → −t with a parity assigned to each field
  (my guess: H1 odd, the others even; the note also flips G, see Part 2), then ψ(r; −s) is the parity-flipped ψ(r; s),
  and A_out(−s) = ± A_in(s).
* The growing mode is a pole of the scattering matrix: A_in(s₀) = 0, Re s₀ > 0.  Then A_in(s̄₀) = 0 and A_out(−s̄₀) = ±
  A_in(s̄₀) = 0. So A_out vanishes at −s̄₀, the mirror of s₀ in the imaginary axis (Re −s̄₀ = −Re s₀).
* Alternative derivation, which does not use time reversal: if the flux on the real axis satisfies |A_out|² = |A_in|²
  (one open channel, positive flux form), then S = A_out/A_in has S(s) conj S(−s̄) = 1 on iℝ and by continuation
  everywhere; a pole at s₀ forces a zero at −s̄₀.  Hypotheses: one open channel with a positive-definite asymptotic flux
  form (no second channel with the opposite flux sign, no sign-changed phantom channel above its mass threshold); A_in,
  A_out analytic near iℝ and s₀; the growing mode is a simple pole.
* Rate.  A_in(s) ≈ a(s − s₀), A_out(s) ≈ b(s + s̄₀) near the pair, so on the real axis |A_in(iσ₀)| = |A_out(iσ₀)| =
  |a|η·(same) and A_out(s₀) ≈ 2 A_out(iσ₀): the growing mode radiates 4 × the flux that the outgoing component of the
  real-axis solution carries.  With Lemma 1: 2η E(<R) + F = 0 and F = L_e = 4 L_out, E(<R) ≈ E_res: η = 4
  L_out/(2|E_res|) [1 + O(η)].  Hypotheses: (B-a) the cavity function of the growing mode equals that of the real-axis
  solution up to a relative O(η); (B-b) E_res is the energy of the real-axis solution inside a radius R_E beyond the
  cavity and before the outgoing field's energy matters, and is negative; (B-c) A_out is smooth on the scale η, so
  interpolating between its zero at −s̄₀ and s₀ gives the factor 2 to relative O(η); (B-d) narrow: η ≪ σ₀ and η ≪ the
  distance to other poles and zeros.
* A point to check in the note: the energy stored in the standing wave outside the cavity grows like R, so E_res depends
  on R_E at relative O(g² R_E) — an extra hypothesis if not listed.

### Planted check (written and run before the note was read)

`review_energy569_check.py` (closed form, shares no code with `energy569_*.py`): a negative-energy oscillator x coupled
at r = 0 to a string.  Growing mode: s³ + ω₀²s + g² = 0; zero of the outgoing amplitude: s³ + ω₀²s − g² = 0, whose roots
are minus the roots of the first. Results (`review_energy569_check_output.txt`): C1 (pole-zero) exact; C2 balance
residual 9e-16 at five radii, sign rule holds, total energy −2.3e-14 against e_x = −12.5; C3 L_e/L_out = 4.000000 and
the rate formula error 1.0e-4, 6.3e-6, 3.9e-7, 2.4e-8 at g = 0.1, 0.05, 0.025, 0.0125; C4 the positive-energy twin damps
with E > 0.  Mutations mirror, dropint, noBW, kinsign all exit 1. **One of my own pre-written criteria was wrong**: I
predicted err ~ g² (ratio on halving in [0.2, 0.3]) and the first run gave 0.0625 (err ~ g⁴).  The cause is known: on
the real axis a = −b, so φ(0) = 0 and the interaction term drops out of e_x.  I changed the window to [0.03, 0.3] and
recorded that in the script's docstring; the claim in the note is a bound O(Re s), which the model satisfies. The toy
shows the theorems are right in a case where every hypothesis holds; it cannot show that the star meets them.

## Part 2: verdicts on the note's steps (after opening `energy569.md`)

Key: **confirmed** = I followed the step and it holds under the hypotheses the note lists; **gap** = true or plausible
but not shown, or rests on something the note does not carry through; **error** = wrong.  No step is an error.
Comparing Part 1 with the note: the note's Lemma 1, Lemma 2, Theorem A and the exact rate (3) agree with my reading; the
hypotheses I wrote down in Part 1 (regular centre, decay of every field including the scalar tail, one open channel with
positive flux, analytic family, simple use of the pole) are each in the note's list (Hc, H-inf, B1 to B5).  The note
needs one further premise (a > w outside the star), stated inside the proof of A.4 and not in the list, see G3.

| # | step | verdict | notes |
|---|---|---|---|
| L1.1 | (N) polarizes to the sesquilinear identity (2), (conj s1 + s2) e(x1, x2) + j(x1, x2)' = 0 | confirmed | I derived it from the Euler-Lagrange equation of L₁ and by the jets argument; C1 holds on all 9 blocks for the toy and the star; kinE, dropNr, twoq exit 1 |
| L1.2 | (1) 2 Re s E(<R) + F(R) = 0 by integrating (2) from the centre | confirmed | needs Hc (listed) and constant real coefficients; η = 0 branch (F ≡ 0) also right |
| L1.3 | Hc: û = O(r²), û' = O(r), so j = O(r⁵), e = O(r⁴) | confirmed, as conditional | the orders are an assumed fact (the note says so); C2 checks only the arithmetic and no listed mutation exercises it (G4; my probe makes it fire) |
| L2 | j(x(−conj s), x(s)) is constant in r; 2s xᵀEx + (xᵀJx)' = 0 | confirmed | special cases of (2) |
| A1 | E_tot = 0 and the oscillating part vanishes | confirmed | the FS1978a Eq. (50) and KM2014 Eq. (7) argument, with the boundary term at infinity killed by H-inf; I checked both papers say what the note says and treat closed systems only, as the note states |
| A2 | E(<R) = −F(R)/(2η), E(<R) < 0 exactly where F(R) > 0, E(>R) = F/(2η) | confirmed | an equivalence at every R, for the chosen (e, j) |
| A3 | positive energy outside R equals the energy that has crossed R since t = −∞ | confirmed | cycle-averaged statement |
| A4 | the scalar density is negative definite outside, so all positive energy is in the open channel; E_open(>R) = \|E(<R)\| + \|E_cl(>R)\| | confirmed, one unlisted premise | needs a > w beyond R_d (negative exterior mass, ω < 1); inline only, G3.  C3 checks the block symbolically, epsign exits 1 |
| A5 | decaying outgoing mode: E(<R) = F/(2\|η\|) at finite R | confirmed | |
| A-cur | "Choice of current": E_tot unaffected; sign of E(<R) tied to #557's current; the shift is small | gap | the first two parts are right, but F(R) moves too (F' = F − 2η A_H), which the note does not say, and "small for a narrow resonance" is asserted for a general A with no bound (G1) |
| B(a) | W_out(−conj s*) = 0 | confirmed | identity-theorem argument checked term by term (cross terms e^{∓2sr*}, closed-closed, open-closed by B1); needs B3, B4 and nothing about a simple pole.  My closed-form model: exact |
| B(a)-star | time reversal gives (a) for the star | confirmed | C5 YES, noGflip exits 1.  The G flip is needed (my Part 1 guessed H1 only); for the star this makes the numerical mirror check a consequence of the symmetry, as the note says |
| B(b) | exact rate (3) at every R ≥ R_d, and the factorization (4) | confirmed | algebra checked by hand; the closed-channel flux F_cl = 2ηE_cl is the term #557 left out |
| B(c) | \|ln q_b\|, \|q_X − 1\|, \|1/q_E − 1\| bounds | confirmed | mean-value arguments; "narrow" is defined only through these bounds, so the O(η) constant is uncontrolled; for the star it is not derived (note agrees) |
| B(d) | #557's estimate = Re s (1 + τ_E)/Q | confirmed | exact when E_res and E_cl,res are both negative |
| Factor 4 | (2η/η)² | confirmed | my model: L_e/L_out = 4.000000 |
| Toy rows | T0 to T5 and the table | confirmed | reproduced, see below |
| Star 21 modes vs theorem B | ratio − 1 table | not rechecked | from raw `I557-rpi5` records, which I cannot reach; the note says it is consistency, not a test |
| Paper II text | proposed paragraph | gap | G2 below; everything else in it matches the theorems |

### Gaps and errors (to post on the issue; nothing was fixed in the note)

* **G1 (gap, small).**  The "Choice of current" paragraph says E(<R) moves by A_H(R) and that the shift is "small
  against the cavity energy for a narrow resonance".  Under (e, j) → (e + ∂_rA, j − ∂_tA) the flux moves too, F → F −
  2ηA_H(R), so "negative where the flux is outward" is a statement about one pair.  The size of A_H(R) near the cavity
  is not bounded.  Paper II's sentence "where the flux is outward the energy inside R is negative" does not say it is
  for #557's L₁ in RW gauge.  Cost to fix: one sentence in the paper.
* **G2 (gap).**  τ_E (the scalar tail beyond R_E, relative to |E_res|) was not computed for any of the 21 star modes.
  Paper II says the formula uses E "inside a radius R_E beyond the scalar tail" and "reproduces the growth rates to
  0.8%".  The 0.8% is #557's estimate without the tail.  In the toy that omission is 0.9% (τ = 8.8e-3).  Two modes are
  close to the scalar threshold 1 − ω (mechanism553_output.txt: 0.56875 at α₀ = 1.10, 0.56717 at 1.30): 110l2n3 has σ =
  0.56332 and 130l4n4 has σ = 0.56192, margins 0.0054 and 0.0053, so the slowest sideband decays at κ ≈ 0.10 and the
  tail is longest there.  The note does not say that all 21 modes are below threshold (they are, by those margins),
  which B2 and H-inf need.  Fix: compute τ_E from #557's raw npz for the 21 modes.
* **G3 (gap, label).**  A.4's sign argument uses a > w outside the star, which needs a negative exterior mass and ω < 1.
  The note writes it in the proof ("so a > 1 > w") but not among H0 to H-inf, and no script checks a > 1 on the two
  snapshots.  Not a hidden hypothesis in the sense of the acceptance rule, since it is named where used, but it should
  carry a label.
* **G4 (gap, scripts).**  AGENTS.md asks that every check be shown to fail.  No listed mutation exercises the toy's T0
  and T1 or the identity's C2 (the logs show them passing under every mutation).  C4 is pure algebra on the note's own
  definitions (the mirror mutation changes only s_m), and the toy's `rate_factored` in T4 is an identity once the zero
  is assumed, since q_b is defined with it; the evidence for the zero itself is T3 and the star's time reversal.  I
  broke one input of each unexercised check with `review_energy569_check.py --probe` (E scaled by 1.01 fires T0 and T1;
  field orders lowered by 6 fires C2).
* **R1 (remark).**  The theorems are proved for the snapshot background of #6 and #557, where the scalar is zero beyond
  the snapshot radius (H0).  For the star with its true scalar tail B1 holds up to e^{−2κr}.  Paper II speaks of "the
  phantom star".
* **R2 (remark).**  The energy is the Noether energy of the frame in which the background is static.  If the background
  scalar rotates as e^{iωt}, as the (F, G) variables and the ω in the rows suggest, the generator is E − ωQ (FS1978a
  §III d: the canonical energy is "not the full energy at second order").  The note says "Noether (canonical) energy",
  which is right; Paper II should say which energy is negative.
* **R3 (remark).**  `energy569_star_mirror.py` was not run: it needs the snapshots `star_a1.1000.npz` and
  `star_a1.3000.npz` from negative-mass-raw `I560-rpi5`, which this machine has no access to.  The star's mirror-zero
  evidence in the note (two modes) is also a consequence of C5, as the note says.
* **Errors: none found.**

## Independent evidence

* **Closed-form model** (`review_energy569_check.py`, written before the note was read; output
  `review_energy569_check_output.txt`): C1 pole-zero exact; C2 balance residual 9e-16 at five radii, total E = −2.3e-14
  against e_x = −12.5; C3 L_e/L_out = 4.000000, rate error 1.0e-4 to 2.4e-8 at g = 0.1 to 0.0125; C4 control damps; C5
  err(R) = ηR (1 + O(η)) to 0.2%.  Four mutations of C1 to C3, one of C5, all exit 1; the probe fires on the toy's T0,
  T1 and the star's C2.
* **The O(Re s) coefficient.**  The note says it is not derived for the star and equals the cut radius R in the toy (4
  and 7 in units of Re s). C5 gives a reason that needs no model detail: the real-axis standing wave stores about 2
  L_out R of energy in the exterior out to R, against |E_res| ≈ L_e/(2η) = 2 L_out/η, a ratio ηR.  In the closed-form
  model this is exact to 0.2%.  I did not test it on the star.
* **One of my pre-written criteria was wrong** (C3's ratio window; see Part 1).  The cause is exact in the model, and
  the change and the reason are in the script's docstring.

## Scripts run (this machine, `~/venv/bin/python`, `nice -n 10`, from `phase2/nonradial`)

| command | exit |
|---|---|
| `energy569_identity.py --cache=/tmp` | 0 |
| `energy569_identity.py --cache=/tmp --mutate=kinE` / `dropNr` / `twoq` | 1 / 1 / 1 (C1 fails) |
| `energy569_identity.py --cache=/tmp --mutate=epsign` | 1 (C3 fails) |
| `energy569_identity.py --cache=/tmp --mutate=mirror` | 1 (C4 fails) |
| `energy569_identity.py --cache=/tmp --mutate=noGflip` | 1 (C5 fails) |
| `energy569_toy.py` | 0 |
| `energy569_toy.py --mutate=kinsign` | 1 (T2, T4, T5 fail) |
| `energy569_toy.py --mutate=mirror` | 1 (T3 fails) |
| `energy569_toy.py --mutate=noclosed` | 1 (T4 fails) |
| `energy569_star_mirror.py` | not run (R3) |

The nominal outputs reproduce `energy569_identity_output.txt` and `energy569_toy_output.txt`: every number the note
quotes agrees; the only differences are the 1e-14 to 1e-12 residuals, which vary with the machine.  The mutation lists
in the docstrings equal the `MUTS` tuples.  The runs wrote nothing into the repository.

## References checked

* FS1978a: Crossref (doi 10.1086/156098): ApJ 221, 937, May 1978, "Lagrangian perturbation theory of nonrelativistic
  fluids", Friedman and Schutz; text read from the ADS page scan.  Eq. (50) and the sentence after it say what the note
  and `notes/literature.md` quote; §III c (gauge dependence) and §III d (E_c is not the full second-order energy) are as
  the note cites.
* KM2014: Crossref (doi 10.1137/120891423): SIAM Rev. 56(1), 73–123, Kollár and Miller; arXiv:1209.3185v2 read.  Eq. (7)
  and the zero Krein signature of non-imaginary points are as quoted.  The arXiv abstract page lists no journal
  reference; Crossref supplies it.
* Neither paper has text addressed to an automated reader.  Saved under `~/out570/papers/`.

