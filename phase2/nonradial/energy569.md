# #569: what is negative, the zero total energy, and the factor 4 (proposed text, not applied)

Code: `energy569_identity.py` (symbolic, output `energy569_identity_output.txt`), `energy569_toy.py` (planted toy, output
`energy569_toy_output.txt`) and `energy569_star_mirror.py` (two star modes, output `energy569_star_mirror_output.txt`) in this
directory.  They reuse #557's current (`energy557_current.py`), rows (`energy557_linearize.py`), toy (`energy557_plant.py`) and
integration code (`energy557_lib.py`), and #6's complex-s solver (`polar_solver.py`), unchanged.

## Result

- **Lemma 1** (*proved*, algebra *checked symbolically* on the star's and the toy's current): for a mode e^{st},
  2 Re s E(<R) + F(R) = 0 at every R, with E(<R) and F(R) defined whenever the centre is regular.
- **Theorem A** (*proved*, *conditional* on the exterior decay H-inf): a growing mode's total energy exists and is **zero**,
  at every time, including the oscillating part.  The energy inside R is negative exactly where the flux through R is outward,
  and then the energy outside R is positive and equal to the energy that has crossed R since the mode began.  Outside the star
  the phantom scalar's energy density is negative definite (*checked symbolically*), so all the positive energy is in the
  gravitational waves.
- **Theorem B** (*proved*, *conditional* on B1 to B5): the outgoing amplitude W_out has a zero at the mirror image -conj(s)
  of the mode (unitarity, derived from the current).  This gives an exact rate formula and, for a narrow resonance,
  Re s = 4 L_out / (2 |E_res|) (1 + O(Re s)).  The factor 4 is (2 eta / eta)^2: the mode sits at distance 2 eta from the mirror
  zero, the real-frequency standing wave at distance eta.  E_res must include the closed-channel (scalar) tail beyond R.
- **Toy** (planted, exact mode): every statement holds to 1e-12 or better; the error of the golden rule is O(Re s) once the
  closed tail is included.  The toy's 1 % floor that #557 left unexplained is the phi tail beyond a + 3 (tau = 0.88 %).
- **Star, mirror zero** (*numerical evidence*, two modes, `energy569_star_mirror.py`): |W_out/W_in| is 1 on the real axis,
  below 2e-4 at the mirror point (the root's polish limit) and 0.4486, 0.4474 at -conj(s_*) + i eta against the Breit-Wigner
  value 1/sqrt(5) = 0.4472.
- **Paper II**: "These slowly growing modes have negative energy" is wrong as worded: their total energy is zero.  What is
  negative is the energy near the star (inside any sphere through which the flux is outward), and the E that #557 measured is
  that of the real-frequency standing wave inside R_E.  Proposed wording below.

## Setting

Real fields u(t, r) (star: u = (H0, H1, H2, K, F, G), RW gauge; toy: u = (phi, chi)).  The rows (P u)_I = sum c[I,J,m,n](r)
d_t^m d_r^n u_J are real, time-independent and formally self-adjoint.  The Noether pair of `energy557_current.py` is
e = x^T E x, j = x^T J x, x = (u, u_t, u_r), with E, J real symmetric, and the identity

    d_t e + d_r j + u_t . (P u) = 0                                                                   (N)

holds for all fields (checked exactly by #557, reproduced by C1 here).  A mode is u = Re(u^(r) e^{st}) with P(s) u^ = 0,
P(s) = sum c s^m d_r^n; write x^ = (u^, s u^, u^'), eta = Re s, and for two amplitudes e(x1, x2) = x1^+ E x2,
j(x1, x2) = x1^+ J x2, e_H = e(x^, x^), j_H = j(x^, x^).  With #557's normalization

    E(<R) = 1/2 int_0^R e_H dr,      F(R) = 1/2 j_H(R),      E(>R) = 1/2 int_R^inf e_H dr.

For the real field, int_0^R e(u) dr = e^{2 eta t} [E(<R) + Re(e^{2 i sigma t} B(<R))], B(<R) = 1/2 int_0^R x^T E x dr: E(<R) is
the cycle-averaged energy.  "Energy" throughout is this Noether (canonical) energy of the second-order action, not the
second-order change of the ADM mass; Friedman and Schutz (1978a, section III d) distinguish the two.

Hypotheses used below (each named where it is used):
- **H0** (coefficients): the coefficients are smooth on (0, inf) except at finitely many radii, across which u^ and the
  fluxes j(., .) are continuous.  Toy: the jump of V and g at x = a enters C only; J is constant.  Star (#557's background):
  the scalar is set to zero beyond the snapshot radius.
- **Hc** (regular centre): u^ = O(r^2) and u^' = O(r) as r -> 0, locally uniformly in s.  This is the standard regular
  solution at l >= 2 (H0, H2, K, F, G ~ r^l, H1 ~ r^(l+1)); it is an assumed fact here.  C2 checks symbolically that it
  gives j = O(r^5) and e = O(r^4) for the star's E and J, on a regular background with generic constants (a lower bound on
  the order).  Toy: phi = chi = 0 at x = 0, so j = 0 there.
- **H-inf** (exterior decay for Re s > 0): the outgoing solution and its derivative are O(r^m e^{-delta r}), delta > 0, and
  E, J grow at most polynomially.  For the star this is the standard exterior asymptotics: the outgoing Zerilli solution is
  e^{-s r*}(1 + O(1/r)) with H0, H1, K linear in Z, Z' with polynomial coefficients, and the scalar sidebands decay as
  e^{-k r} with Re k > 0 when Re s > 0.  #6's zeros are matched to the decaying plane, so they are of this kind.  Assumed, not
  reproved here.  Toy: chi = Do e^{i w (x-a)} decays as e^{-eta (x-a)}, phi as e^{-kappa (x-a)}.
- **Ha** (lapse above the frequency outside the star): a = e^{nu/2} > w wherever the channels decouple.  For the star this
  follows from a negative exterior mass and w < 1: a = (1 - 2M/r)^{1/2} > 1 > w beyond the snapshot radius.  C6 checks it on
  both snapshots (M = -0.9504 and -6.5015, w = 0.4313 and 0.4328, A continuous with 1 - 2M/r at the snapshot radius, and
  a > 1 at every node beyond the edge, so a - w >= 0.58 there).  Toy: no lapse; its closed block is negative for sg = +1 alone.

## Lemma 1 (balance)

*Statement.* Under H0, for any s and any solution u^ of P(s) u^ = 0 on (0, R]: 2 eta e_H + j_H' = 0 on (0, R].  Under Hc in
addition, E(<R) and F(R) exist for every R > 0 and

    2 Re s E(<R) + F(R) = 0.                                                                          (1)

*Existence.*  F(R) exists at every R (j_H is continuous by H0).  For 0 < r0 < R the identity integrates to
2 eta (1/2) int_{r0}^R e_H = -(j_H(R) - j_H(r0))/2; if eta != 0 the improper integral at 0 exists exactly when j_H has a limit
at 0, which is 0 under Hc (and e_H = O(r^4) is then absolutely integrable).  If eta = 0, E(<R) exists by Hc and F is constant,
equal to its value 0 at the centre: a real-frequency solution regular at the centre carries no net flux.

*Proof.*  (N) is a polynomial identity in the jets.  Replace u by u + lambda v and take the coefficient of lambda:
2 d_t e(u, v) + 2 d_r j(u, v) + u_t . P v + v_t . P u = 0 for all fields u, v, real or complex (complex-bilinear).  Put
u = conj(u1^) e^{conj(s1) t}, v = u2^ e^{s2 t}: d_t acts as conj(s1) + s2 and P v = e^{s2 t} P(s2) u2^, and since P is real,
P(conj(s1)) conj(u1^) = conj(P(s1) u1^).  For two solutions this leaves

    (conj(s1) + s2) e(x1^, x2^) + j(x1^, x2^)' = 0.                                                   (2)

s1 = s2 = s gives 2 eta e_H + j_H' = 0, and integration with Hc gives (1).  C1 checks (2), with conj(s1), s2 replaced by
independent symbols p, q and conj(u1^), u2^ by independent jets, on every coefficient of every product of jets, for the star's
E, J, P and the toy's.  The mutations kinE (sign of the kinetic block of E), dropNr (the N^r part of j) and twoq (p + q -> 2q)
make it fail.

## Lemma 2 (cross flux)

*Statement.* For s1 = -conj(s2), (2) has conj(s1) + s2 = 0, so j(x1^, x2^) is independent of r for any two solutions at s
and -conj(s) (the mirror image of s in the imaginary axis, i.e. the conjugate frequency).  With s1 = s2 = s and no conjugation
(u = u^ e^{st} in the polarization), (2) gives 2 s x^T E x + (x^T J x)' = 0.  *Proved* (special cases of
(2)).

## Theorem A (a growing mode)

*Hypotheses.*  eta = Re s > 0, H0, Hc, H-inf; item 4 also uses Ha.

*Statement.*
1. E(<R) converges as R -> inf to E_tot, F(R) -> 0, and **E_tot = 0**.  The oscillating part also vanishes, so the energy
   of the real perturbation u = Re(u^ e^{st}) is zero at every time.
2. For every R: E(<R) = -F(R)/(2 eta).  Hence E(<R) < 0 exactly where F(R) > 0, and then E(>R) = F(R)/(2 eta) > 0.
3. E(>R) e^{2 eta t} = int_{-inf}^t F(R) e^{2 eta t'} dt': the positive energy outside R is all the energy that has crossed R
   since t = -inf, when the mode was zero.
4. Where the open and closed channels decouple (star: r beyond the snapshot radius, background scalar zero; toy: x > a),
   E(>R) = E_open(>R) + E_cl(>R) and F(R) = F_open(R) + F_cl(R) with F_open = 2 eta E_open(>R), F_cl = 2 eta E_cl(>R).  The
   closed (scalar) channel's density is negative definite there (C3), so E_cl(>R) <= 0 and, where E(<R) < 0,
   E_open(>R) = |E(<R)| + |E_cl(>R)|: all the positive energy is in the open (gravitational-wave) channel.
5. (Contrast.) For a decaying mode (eta < 0) with the outgoing condition the solution grows at large r, E(<R) diverges as
   R -> inf and the total energy is not defined.  (1) still holds at every finite R, and gives E(<R) = F(R)/(2|eta|) > 0 where
   F(R) > 0.

*Proof.*  1: by H-inf, e_H and j_H are O(r^{2m} e^{-2 delta r}), so E(<R) converges and F(R) -> 0; (1) at R -> inf gives
2 eta E_tot = 0.  Lemma 2's bilinear identity gives 2 s B(<R) + x^T J x (R)/2 = 0 likewise, so B(<inf) = 0 (s != 0).
2: (1) divided by 2 eta, and E(>R) = E_tot - E(<R).  3: integrate the cycle-averaged flux F(R) e^{2 eta t'} over t' < t.
4: in the decoupled region the open and closed parts of u^ are separately exact solutions there, so Lemma 1 applies to
each on (R, inf), with the decay of H-inf; the cross terms of e and j vanish (C3).  C3: at P0 = P1 = 0 the metric-scalar
entries of E and J are zero and the scalar block of E is eps/2 [(b r^2/a)(F_t^2 + G_t^2) + (a r^2/b)(F_r^2 + G_r^2) +
(b/a)(l(l+1) a^2 + (a^2 - w^2) r^2)(F^2 + G^2)], negative definite for eps = -1 when a = e^{nu/2} > w, which is Ha.
For the toy at x > a the phi block is -(sg/2)(phi_t^2 + phi_x^2 + V1 phi^2).  5: outgoing with eta < 0 grows as e^{|eta| r*}; the rest is (1).  The mutation epsign (eps -> -eps) breaks C3's
sign.

This is the infinite-domain form of a standard fact: a conserved quadratic energy vanishes on a mode with Re s != 0
(Friedman and Schutz 1978a, Eq. (50) and the paragraph after it; Kollar and Miller 2014, Eq. (7): zero Krein signature of
unstable eigenvalues).  Those statements are for a conserved form on a closed system; here the conservation of the total needs
the flux at infinity to vanish, which is where Re s > 0 and the outgoing condition enter.

**What is negative.**  Not the mode's total energy.  The mode's energy is negative inside every sphere through which its
flux is outward.  That includes every sphere in the wave zone: given B3's positive outgoing wave, F(R) = F_open(R) +
F_cl(R) > 0 as soon as the gravitational-wave train's energy beyond R exceeds the scalar tail's |E_cl(>R)|, which decays
like e^{-2 k r} against e^{-2 eta r}.  The negative energy near the star equals minus the positive energy of the waves
it has emitted.

**Choice of current.**  (e, j) -> (e + d_r A, j - d_t A) for a quadratic A leaves (N) intact and moves E(<R) by A_H(R).
The flux moves with it, F(R) -> F(R) - 2 eta A_H(R), so (1) holds for every such pair while "E(<R) < 0 exactly where F(R) > 0"
is a statement about one pair, #557's.
E_tot = 0 is unaffected (A_H vanishes at 0 and at inf for a growing mode).  The sign of E(<R) at a given R is a statement about
#557's current (from its L1, RW gauge); beyond the star, where A would be built from the decaying wave amplitude, the shift is
of the order of the wave energy near R, small against the cavity energy for a narrow resonance.  Friedman and Schutz (1978a,
section III c) note the same kind of non-uniqueness for E_c (gauge freedom of trivial displacements).

## Theorem B (narrow resonance: the mirror zero, an exact rate, and the factor 4)

*Hypotheses.*
- **B1** (decoupled exterior): for r >= R_d the rows and E, J are block-diagonal between the open channel (star: metric
  fields; toy: chi) and the closed channel (star: F, G; toy: phi).  C3 checks this for the star at P0 = P1 = 0 and the toy at
  g = 0.
- **B2** (analytic family): an open disk D centred at s0 = i sigma0 on the imaginary axis (so -conj(D) = D) that contains no
  branch point (s = 0, the scalar thresholds), and an analytic family u^(s), s in D, of solutions regular at the centre (Hc)
  with, for r >= R_d,  u^(s) = W_in(s) X_in(s) + W_out(s) X_out(s) + Y(s).  X_out, X_in are open-channel solutions, analytic
  in D, with X_out ~ e^{-s r*} and X_in ~ e^{+s r*} times polynomially bounded factors; Y(s) is a closed-channel solution
  decaying at least like e^{-k0 r}, k0 > 0, on D.  W_in, W_out and Y are analytic.
- **B3** (positive open channel): phi_out(s) := j(X_out(-conj s), X_out(s)) (independent of r by Lemma 2) is positive at
  s0, where it is j_H(X_out(s0)), and nonzero at s_*; j_H(X_out(s_*))(R) > 0 at the radii R used.
- **B4** (the mode): s_* = eta + i sigma0 in D with eta > 0, W_in(s_*) = 0 (outgoing), W_out(s_*) != 0.
- **B5**: W_out has no zero on the segment [s0, s_*].

*Statement.*
- **(a) Mirror zero.**  W_out(s_m) = 0 at s_m = -conj(s_*) = -eta + i sigma0.  On the imaginary axis,
  |W_out|^2 phi_out = -|W_in|^2 phi_in (the standing wave's in and out fluxes balance).
- **(b) Exact rate.**  For every R >= R_d,

      Re s_* = F_open,*(R) / (2 |E_*(<R) + E_cl,*(>R)|),                                              (3)

  F_open,*(R) = 1/2 |W_out(s_*)|^2 j_H(X_out(s_*))(R) the mode's gravitational-wave flux through R and E_cl,*(>R) the energy of
  its closed-channel tail beyond R.  With b(s) = W_out(s)/(s - s_m) (analytic and nonzero on the segment),
  L_out = 1/2 |W_out(s0)|^2 phi_out(s0) (the luminosity of the outgoing part of the standing wave at s0, #557's L_out) and
  Ecal(R; s) = E(<R; s) + E_cl(>R; s):

      Re s_* = 4 L_out / (2 |Ecal(R; s0)|) * Q(R),   Q = q_b q_X q_E,                                (4)
      q_b = |b(s_*)/b(s0)|^2,  q_X = j_H(X_out(s_*))(R) / phi_out(s0),  q_E = Ecal(R; s0) / Ecal(R; s_*).

  Q does not depend on the normalization of the family or of X_out (each factor does).
- **(c) Error.**  Along the segment s = s0 + tau, 0 <= tau <= eta,

      |ln q_b| <= 2 eta max |b'/b|,
      |q_X - 1| <= 2 eta max |X_out^+ J d_s X_out|(R) / phi_out(s0),
      |1/q_E - 1| <= eta max |int_0^R Re(x^+ E d_s x^) dr + int_R^inf Re(Y^+ E d_s Y) dr| / |Ecal(R; s0)|,

  for any analytic normalization.  So Re s_* = 4 L_out / (2 |Ecal(R; s0)|) (1 + O(eta)), the O(eta) constant set by the
  s-scales of b, X_out and the family (and q_X - 1 = O(eta R) from the e^{-2 eta r*} of X_out).  A narrow resonance means
  these products are small.
- **(d) #557's estimate.**  #557 used E_res(<R_E) = E(<R_E; s0) without the tail.  If E_res(<R_E) and E_cl,res(>R_E) are both
  negative, 4 L_out / (2 |E_res(<R_E)|) = Re s_* (1 + tau_E) / Q(R_E), tau_E = |E_cl,res(>R_E)| / |E_res(<R_E)|.

*Proof.*  (a) Let Phi(s) = j(x^(-conj s), x^(s)).  By (2) with s1 = -conj s, s2 = s it is independent of r; it is analytic in s
(conj(x^(-conj s)) is analytic), and it tends to 0 at the centre by Hc, so Phi = 0 on D.  For r >= R_d expand both factors.
Open-closed terms vanish pointwise (B1).  Closed-closed terms are r-independent (Lemma 2 on the decoupled exterior) and decay,
so they vanish.  The in-out term chi(s) = j(X_in(-conj s), X_out(s)) is r-independent and analytic; its factors give
e^{-s r*} e^{-s r*}, which tends to 0 for Re s > 0, so chi = 0 on D (identity theorem); likewise
j(X_out(-conj s), X_in(s)) (e^{2 s r*}, zero for Re s < 0).  What is left is

    0 = Phi(s) = conj(W_out(-conj s)) W_out(s) phi_out(s) + conj(W_in(-conj s)) W_in(s) phi_in(s).

At s = s_*, W_in(s_*) = 0 and W_out(s_*) phi_out(s_*) != 0, so W_out(-conj s_*) = 0.  On the axis -conj s = s.
(b) For r >= R_d, x^_* = W_out(s_*) X_out(s_*) + Y(s_*) (W_in(s_*) = 0).  By B1, j_H(x^_*) = |W_out|^2 j_H(X_out) + j_H(Y).
Y(s_*) is an exact closed-channel solution there and decays, so Lemma 1 on (R, inf) gives j_H(Y(s_*))(R) = 4 eta E_cl,*(>R),
i.e. F_*(R) = F_open,*(R) + 2 eta E_cl,*(>R).  (1) at the mode, -2 eta E_*(<R) = F_*(R), then gives
-2 eta (E_*(<R) + E_cl,*(>R)) = F_open,*(R) > 0 (B3), which is (3).  For (4): W_out(s) = b(s)(s - s_m), |s_* - s_m| = 2 eta,
|s0 - s_m| = eta, so |W_out(s_*)|^2 = 4 eta^2 |b(s_*)|^2 and |W_out(s0)|^2 = eta^2 |b(s0)|^2, hence
F_open,*(R) = 4 L_out q_b q_X; substitute in (3).  Under u^ -> n(s) u^, q_b gains |n(s_*)/n(s0)|^2 and q_E its inverse; under
X_out -> m(s) X_out, b gains 1/m and q_X gains |m(s_*)/m(s0)|^2.
(c) Mean value theorem along the segment: b has no zero there (B5 and s_m off the segment), so ln b is analytic and
|ln b(s_*) - ln b(s0)| <= eta max |b'/b|.  d/dtau of x^+ M x is 2 Re(x^+ M d_s x) for real symmetric M and analytic x.
(d) |E_res(<R_E) + E_cl,res(>R_E)| = |E_res(<R_E)| (1 + tau_E) when both are negative; insert in (4).  C4 checks the algebra
of (3), (4) and of S(s0) = W_out/W_in = -b(s0)/a(s0) (the "S = -S_bg at the centre" of #557's comment) symbolically; the
mutation mirror (zero at conj(s_*)) breaks the factor 4.

*The factor 4 in words.*  At the same interior field, the growing mode radiates twice the outgoing amplitude of the
real-frequency standing wave, because the outgoing amplitude, as an analytic function of s, vanishes at the mirror point
-conj(s_*), which is at distance eta from the standing wave's s0 and 2 eta from the mode.  Equivalently, at equal outgoing
amplitude the standing wave's interior field is twice the mode's: the incoming partner contributes as much as the outgoing
wave.  #557's Breit-Wigner argument is the same statement written through S = W_out / W_in.  The pole-zero symmetry of a
unitary S-matrix is standard in potential scattering; here it is derived from the Noether current (Lemma 2), which needs no
time-reversal symmetry.  The star has one all the same: t -> -t with H1 -> -H1 and G -> -G maps its rows to themselves (C5,
*checked symbolically*; #6's variables (H1/s, K, F, F', G/s, G'/s) see s only through s^2).  Combined with complex
conjugation it maps the solution at s to the one at -conj(s) and swaps incoming and outgoing, so for the star (a) also follows
from the symmetry: W_out(-conj s) is conj(W_in(s)) up to a nonvanishing factor.

## Planted toy (`energy569_toy.py`)

The mode of #557's toy (a = 4, V1 = 2, phi energy sign -sg) is the exact root of a 4 x 4 determinant; the family is the
null vector of the 4 x 5 matching matrix, normalized A+ = 1.  Bars declared in the script before the first run.

| g0 | Re s | E_tot / E(<a) | mirror: Do(conj w_*)/Do(Re w_*) | (3) at R = a, a+3 | Q(a) - 1 | err557 | tau | err_corr |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 4.817e-3 | 0 | 1.4e-14 | 0, 4e-16 | -1.903e-2 | +4.398e-2 | 9.03e-3 | +3.464e-2 |
| 0.05 | 1.219e-3 | 9e-16 | 1.7e-14 | 7e-16, 7e-16 | -4.862e-3 | +1.749e-2 | 8.82e-3 | +8.593e-3 |
| 0.025 | 3.058e-4 | 2e-14 | 3.0e-13 | 1.4e-14, 1.4e-14 | -1.222e-3 | +1.093e-2 | 8.77e-3 | +2.144e-3 |
| 0.0125 | 7.651e-5 | 2e-14 | 2.1e-12 | 1.2e-14, 1.2e-14 | -3.060e-4 | +9.296e-3 | 8.76e-3 | +5.358e-4 |

err557 is #557's estimate 4 L_out / (2 |E_res(<a+3)|) relative to Re s (it reproduces #557's 4.4 %, 1.75 %, 1.09 %); err_corr
adds the phi tail beyond a + 3.  All checks pass (T0 to T5), and every mutation fires (`energy569_toy_output.txt`):
- Theorem A: E(<a) + E_cl(>a) + E_open(>a) = 0 to 2e-14; E(<R) < 0 and F(R) > 0 at a, a + 3, a + 40; the positive energy is
  the chi wave train, E_open(>a) = 13.4, 11.2, 10.2, 9.8 against E(<a) = -9.2 to -6.9 and E_cl(>a) = -4.1 to -2.9.
- Theorem B: the mirror zero holds to 2e-12; (3) holds to 1.4e-14.  Q(a) - 1 = -3.95, -3.99, -4.00, -4.00 times Re s and
  err_corr = 7.19, 7.05, 7.01, 7.00 times Re s: the error is O(Re s), and in this toy its coefficient is the cut radius R
  (4 and 7) to 1 %.
- #557's open item "the toy's golden-rule error floor (1 % at g0 = 0.025) is unexplained" is closed: 1 + err557 =
  (1 + err_corr)(1 + tau) exactly, and the floor is tau = 0.88 %, the phi tail beyond a + 3 (kappa = 0.59, too slow for
  a 3-unit margin).
- With A+ = 1 the separate factors are O(g0) (q_b - 1 = 0.38 to 0.042, q_E - 1 = -0.29 to -0.041) while their product is
  O(g0^2): only Q is normalization-free, as stated in (b).
- kinsign (sg = -1, positive-energy cavity): the root decays (Re s = -4.98e-3 to -7.65e-5), E(<R) > 0, E_open is not defined,
  and T2 fails as theorem A(5) says.  mirror: the zero test at -conj(w_*) fails (1.7 to 2.0).  noclosed: (3) without the tail
  misses by 44 % at R = a and 0.9 % at a + 3.

## The star: mirror zero and Breit-Wigner scale (*numerical evidence*, `energy569_star_mirror.py`)

#6's complex-s solver gives, at r_m, the Zerilli data of the family (regular at the centre, scalar sidebands decaying), and
rho = |W_out/W_in| follows from its log-derivative against the outgoing and incoming Zerilli solutions.  s_* is polished on #6's
D first.  Bars declared in the script before the run.

| mode | s_* (polished) | rho(s0) - 1 | 1/rho(s_*) | rho(-conj s_*) | rho(-conj s_* + i eta) |
|---|---|---|---|---|---|
| 110l2n1 | 1.441470e-4 + 0.0528309i | 0 | 1.87e-4 | 1.87e-4 | 0.4486 |
| 130l3n1 | 4.180443e-5 + 0.0396934i | 0 | 8.19e-5 | 8.19e-5 | 0.4474 |

rho(s0) = 1 and rho(-conj s_*) = 1/rho(s_*) hold to all printed digits because of time reversal (C5), so the zero at the mirror
point is located as well as the root is (|D| 2e-9, 8e-10 after polishing).  The last column tests the narrow-resonance
geometry: with rho(s0) = 1, Breit-Wigner gives rho = |s - s_m|/|s - s_*| = 1/sqrt(5) = 0.4472 there; the star gives 0.4486
and 0.4474 (0.3 % and 0.05 %).  The mutation offset (zero sought at -conj(s_*) + i eta) fails.

## The star's 21 modes against theorem B (*numerical evidence*, #557's raw records `I557-rpi5/real/none/*.json`)

The theorem predicts ratio - 1 = O(eta l) + tau_E + numerical error, with l a length or delay of the mode.  The six fastest
modes have ratio - 1 between 7.4e-4 and 7.9e-3, all positive, with (ratio - 1)/Re s = 23 (130l2n1), 168 (130l3n1),
150 (130l4n1), 117 (130l5n1), 55 (110l2n1), 34 (110l5n1).  These are lengths of the order of R_E (43.5 and 26.9) and the
sidebands' delays.  The other fifteen have |ratio - 1| <= 1.1e-4 with both signs (110l2n3, unsettled, -2.6e-5), of the size
of #557's spread of E.  The O(eta) coefficient for the star is not derived here (in the toy it is R); this is consistency, not
a test.  #557 read E at R_E without the tail beyond it; its rule puts R_E where the slowest sideband's energy density has
fallen by 1e-3.  tau_E is computed in the update from #576 below: at most 9.0e-6.

## What changes in Paper II's paragraph

1. "These slowly growing modes have negative energy." contradicts theorem A: the total energy of a growing mode is zero.
2. "E is negative at all 21 growing modes" is about the real-frequency standing wave's energy inside R_E, not the growing
   mode's energy; by theorem B it equals the mode's E(<R) + E_cl(>R) to O(Re s).
3. "a radiating mode of negative energy grows" is circular as worded; what is proved is (1) with F > 0 outside the star, so
   the mode grows exactly when its energy near the star is negative.
4. "To leading order Re s = L/(2|E|), with L the gravitational-wave luminosity": correct if L is the mode's luminosity at the
   standing wave's interior amplitude, which is 4 L_out (theorem B); the error is O(Re s), and E must include the scalar tail.

## Proposed text (replaces the paragraph's first five sentences, through "(\texttt{energy557.md})."; the rest is unchanged)

> The energy of the perturbation is the Noether charge of the second-order action. For a mode $e^{st}$ it satisfies
> $2\,\Re s\,E(<R)+F(R)=0$ for the energy $E(<R)$ inside radius $R$ and the flux $F(R)$ through it; the current is conserved
> symbolically, and the balance holds at three of the zeros to $3\times10^{-5}$. A growing mode decays at large $r$, so its
> total energy is defined, and it is zero, as for any unstable mode of a conservative system~\cite{FS1978a,KM2014}. Where the
> flux is outward the energy inside $R$ is negative: the mode's negative energy near the star equals minus the positive energy
> of the gravitational waves it has already emitted. Outside the star the phantom scalar's energy density is negative
> definite, so that positive energy is all in the waves, and below the scalar threshold $\Im s=1-\omega$ only gravitational
> waves leave the star. For a narrow resonance the outgoing amplitude, continued in $s$, vanishes at the mirror image
> $-\bar s$ of the mode, so the mode radiates twice the outgoing amplitude of the real-frequency standing wave with the same
> field inside the star. This gives $\Re s=4L_{\rm out}/(2|E|)\,[1+O(\Re s)]$, with $E<0$ the standing wave's energy inside
> $R$ together with its scalar tail beyond $R$, and $L_{\rm out}$ the luminosity of its outgoing part
> (\texttt{energy569.md}). At all $21$ growing modes at $\alpha_0=1.30$ and $1.10$, $\ell=2$ to $5$, the standing wave's
> energy inside a radius $R_E$ beyond the scalar tail is negative, $75$ to $100\%$ of it in the phantom scalar, and the formula
> reproduces the growth rates to $0.8\%$; the six largest deviations are at the six fastest modes (\texttt{energy557.md}).

New bibliography entries (verified, see `notes/literature.md`):
`\bibitem{FS1978a} J. L. Friedman and B. F. Schutz, ``Lagrangian perturbation theory of nonrelativistic fluids,'' Astrophys. J.
\textbf{221}, 937 (1978).` and `\bibitem{KM2014} R. Koll\'ar and P. D. Miller, ``Graphical Krein signature theory and
Evans--Krein functions,'' SIAM Rev. \textbf{56}, 73 (2014).`

The Discussion's "modes of negative energy made to grow by the gravitational waves they emit" would read "modes whose energy
near the star is negative, made to grow by the gravitational waves they emit".  `mechanism553.md`'s H ("trapped modes of
negative canonical energy") would read the same way.

## Not done

- The mirror zero is tested on the star at two modes only, and there it is also a consequence of time reversal (C5); the
  Breit-Wigner scale check (BW) is the part that is not.
- The O(Re s) coefficient for the star is not derived; in the toy it equals the cut radius.  A derivation through the
  s-derivative of the family (a time-delay identity from (2) with s2 -> s1) is the natural next step.
- H-inf and the regular-centre powers are assumed from standard asymptotics, not reproved.  Gauge dependence of E(<R) under
  metric gauge changes (RW gauge is fixed here) is not analysed.
- Modes continued through the scalar cut (#520's s1 above threshold) are outside theorem A: they do not decay at infinity.

## Update from #576 (gaps G1 to G4 of #570's review)

Code: `energy576_tail.py` (new, output `energy576_tail_output.txt`), and new checks in `energy569_identity.py` and
`energy569_toy.py`.  Logs: negative-mass-raw `I576-mac`.

- **G1.**  One sentence under "Choice of current": the flux moves with the energy, F(R) -> F(R) - 2 eta A_H(R), so the sign
  statement belongs to #557's pair.  Paper II already says "the sign statements below are for this current".  The size of
  A_H(R) near the cavity is still not bounded.
- **G3.**  The premise a > w is now hypothesis Ha (Setting), named in theorem A.  C6 checks it on both snapshots
  (*numerical evidence*, on the stored nodes): M = -0.9504 and -6.5015, w = 0.4313 and 0.4328, A at the snapshot radius equal
  to 1 - 2M/R to 2e-16, and the smallest a beyond the edge 1.0157 and 1.0861 (at the snapshot radius), so a - w >= 0.58.  The
  smallest a over all nodes is the same, so a > 1 holds inside the star too.  massflip and wone make C6 fail.
- **G4.**  New mutations, each exiting 1 with only its own check failing: lowreg (C2: j = O(r^-1)), stripE (T0 = 9.9e-3
  against 1e-10), fluxJ (T1 = 9.9e-3 against 1e-8).
- **Star mirror rerun.**  On the Mac, `energy569_star_mirror.py` exits 0 and prints the stored numbers digit for digit
  (`--mutate=offset` exits 1, also equal).  `energy569_star_mirror_output.txt` is unchanged.
- **G2: tau_E** (*numerical evidence*).  #557's standing wave is rerun with `energy557_real.measure` unchanged and its fields
  are read at every node.  Outside the star the scalar pair splits into two sidebands, alpha at w - sigma and beta at
  w + sigma, with no cross term in the energy.  Each is continued beyond r_c = r_edge + 12 by the decaying solution of the
  free Klein-Gordon equation on Schwarzschild of mass M (own code, Riccati form, integrated inward).  Planted first on
  #557's toy, the same code gives tau = 9.02e-3 to 8.76e-3, equal to the closed form to 2e-11.

| mode | sigma0 | R_E - r_edge | kappa (#557) | -v(R_E) | tau_E | spread | ratio - 1 | with tail |
|---|---|---|---|---|---|---|---|---|
| 130l2n1 | 0.01907 | 12.00 | 0.8921 | 0.8283 | 3.37e-06 | 5e-03 | +2.319e-03 | +2.316e-03 |
| 130l2n2 | 0.21547 | 12.00 | 0.7614 | 0.7443 | 9.89e-08 | 2e-03 | -1.089e-04 | -1.090e-04 |
| 130l2n3 | 0.33974 | 12.00 | 0.6349 | 0.6674 | 1.51e-07 | 1e-03 | -2.375e-05 | -2.390e-05 |
| 130l2n4 | 0.46189 | 12.00 | 0.4466 | 0.5653 | 5.58e-07 | 1e-05 | -5.480e-06 | -6.038e-06 |
| 130l3n1 | 0.03969 | 12.00 | 0.8813 | 0.8228 | 1.15e-06 | 2e-03 | +7.039e-03 | +7.038e-03 |
| 130l3n2 | 0.25871 | 12.00 | 0.7223 | 0.7217 | 1.08e-07 | 2e-03 | -9.649e-05 | -9.660e-05 |
| 130l3n3 | 0.38777 | 12.00 | 0.5715 | 0.6330 | 2.32e-07 | 5e-04 | -7.033e-06 | -7.265e-06 |
| 130l3n4 | 0.51264 | 12.00 | 0.3257 | 0.5136 | 1.31e-06 | 1e-05 | +2.316e-06 | +1.010e-06 |
| 130l4n1 | 0.06223 | 12.00 | 0.8689 | 0.8166 | 6.24e-07 | 1e-03 | +3.296e-03 | +3.295e-03 |
| 130l4n2 | 0.30102 | 12.00 | 0.6793 | 0.6979 | 1.31e-07 | 2e-03 | -9.357e-05 | -9.370e-05 |
| 130l4n3 | 0.43445 | 12.00 | 0.4978 | 0.5960 | 3.96e-07 | 2e-04 | -7.277e-07 | -1.123e-06 |
| 130l4n4 | 0.56192 | 33.75 | 0.1023 | 0.3985 | 8.09e-14 | 2e-05 | +1.219e-05 | +1.219e-05 |
| 130l5n1 | 0.08618 | 12.00 | 0.8548 | 0.8100 | 4.16e-07 | 5e-04 | +1.542e-03 | +1.542e-03 |
| 130l5n2 | 0.34262 | 12.00 | 0.6314 | 0.6727 | 1.72e-07 | 2e-03 | -8.343e-05 | -8.360e-05 |
| 130l5n3 | 0.48006 | 12.00 | 0.4082 | 0.5558 | 7.48e-07 | 3e-05 | +9.225e-07 | +1.742e-07 |
| 110l2n1 | 0.05283 | 12.00 | 0.8750 | 0.8949 | 1.44e-07 | 5e-04 | +7.929e-03 | +7.929e-03 |
| 110l2n2 | 0.35508 | 12.00 | 0.6178 | 0.6698 | 2.65e-07 | 3e-04 | +4.554e-05 | +4.528e-05 |
| 110l2n3 | 0.56332 | 33.21 | 0.1040 | 0.2380 | 8.76e-09 | 8e-06 | -2.648e-05 | -2.649e-05 |
| 110l3n1 | 0.43237 | 12.00 | 0.5041 | 0.5811 | 1.17e-06 | 2e-05 | +4.677e-05 | +4.559e-05 |
| 110l4n1 | 0.50723 | 12.00 | 0.3453 | 0.4696 | 9.01e-06 | 1e-05 | +1.408e-05 | +5.068e-06 |
| 110l5n1 | 0.19983 | 12.00 | 0.7757 | 0.8260 | 6.34e-08 | 3e-04 | +7.446e-04 | +7.445e-04 |

-v(R_E) is the slower sideband's decay rate at R_E; spread is the relative change of tau_E when r_c moves to r_edge + 15 (a
spread over one choice, not a bound); "with tail" is ratio / (1 + tau_E) - 1, from theorem B(d).

1. tau_E <= 9.0e-6 at every mode (largest at 110l4n1), far below 1 %.  The 0.8 % survives with the tail included: the
   largest deviation is 7.929e-3 before and after, and no deviation moves by more than 9e-6.
2. At 110l2n3 and 130l4n4 the slow sideband decays at 0.238 and 0.399 at R_E, not at #557's asymptotic kappa = 0.104 and
   0.102: the negative mass steepens the decay (to first order in 1/r it adds M (1 - 2 kappa^2) / (kappa r) to the
   log-derivative, large when kappa is small).  #557's rule for R_E is therefore conservative there.
3. **Not met as worded.**  RR (the rerun reproduces E(<R_E) to 1e-8) fails at 110l2n3 (3.1e-6) and 130l4n4 (1.2e-8).  At
   those two modes E(<R_E) holds energy of the faster sideband alpha that a decaying solution cannot have: between r_c and
   R_E it is 2.12e-7 against 1.9e-13 for the continuation at 110l2n3 (1.45e-4 of E), and 3.97e-9 against 1.4e-11 at
   130l4n4 (2.1e-7 of E).  This is the outward carry's growing solution seeded by roundoff: on the fast sidebands of three
   other modes it leaves the decaying solution near r_edge + 16 and dominates from about r_edge + 20, where the
   log-derivative turns positive (`I576-mac/logs/energy576_tail_dev_*.log`), so the amount differs between machines.  It is
   #557's "outward carry degrades" in numbers, and fits #557's probable cause of 110l2n3's settled-test failure.
   **Discrepancy:** at 110l2n3 the spurious part is larger than its |ratio - 1| = 2.6e-5; without it the ratio would read
   about +1.2e-4.  The 0.8 % is not affected.
4. **Not met as worded.**  SH (the sidebands' log-derivative at r_c equals the free continuation's to 1e-3) fails at 10 of
   21 modes, at most 3.2e-3, nine times on alpha.  The free continuation leaves out the metric perturbation's source in the
   scalar rows: its share of the row at r_c (CP) is 4e-3 to 0.12 in the 10 failing rows and 1e-8 to 3e-2 in the 32 passing
   ones, so SH follows it only loosely.  The metric is Schwarzschild to 1e-10 and LAM F2 is at most 1e-8 there.  This is
   the probable cause, not shown: a continuation that carries the source was not built.  The bar was not changed.  The effect on tau_E is
   of the size of the spread column, at most 5e-3 of tau_E.
5. Beyond the snapshot radius (60 and 72.43) the background scalar is zero and `energy557_real`'s map F = c f (a + b) gives
   zero scalar energy there.  Every R_E and r_end lies inside it (R_E at most 48.1 and 65.3, r_end at most 54.1 and 71.2), so
   #557's E(<R_E) is not affected; the continuation uses the free field.

Proposed Paper II wording: replace "The scalar tail beyond $R_E$, which enters at $O(\Re s)$, was not computed
(\texttt{energy557.md}, \texttt{energy569.md})." with

> The scalar tail beyond $R_E$ adds at most $9\times10^{-6}$ of $|E|$ at any of the $21$ modes, so the agreement is the same
> with it included (\texttt{energy569.md}).

Follow-ups: re-read 110l2n3's E with the faster sideband continued by its decaying solution beyond r_c, to resolve its ratio
below 1e-4; a continuation that carries the metric source, for SH; a bound on A_H(R) for G1.

## Update from #577 (the causes of SH and RR, and tau_E with the metric source)

Code: `energy577_sourced.py` (new, output `energy577_sourced_output.txt`).  `energy576_tail.py` is unchanged, so its RR and SH
still fail as worded; their causes are shown here.  Logs: negative-mass-raw `I577-mac`.  Run from `phase2/nonradial`:

```
python energy577_sourced.py            # PM, MZ, PI, SH, DX, RC, RD; exits 1 (MZ, item 2); about 13 min on a loaded Mac
python energy577_sourced.py --plant    # PM only; --mutate=nosource exits 1
# --mutate=nosource|zsign|noderiv|keepcarry|rcend exit 1; --mutate=rcfar exits 0 (item 5)
```

**Method.**  #557's scalar rows (F, G), combined as R_F + i R_G and R_F - i R_G, give each sideband's equation
c2 psi'' + c1 psi' + c0 psi + S = 0.  c0, c1, c2 are the free Klein-Gordon operator (alpha and beta decouple; equal to
#576's to 5e-10 at r_c).  S is the metric perturbation (H0, H1, H2, K and their r-derivatives) times the background scalar f
and f'.  The metric is the standing wave's vacuum Zerilli solution.  The continuation is psi_p + C phi_d: psi_p is driven by
S and integrated inward from the snapshot radius, beyond which f = 0 and S = 0; phi_d is the decaying solution, and C
matches the data at r_c.  The reference is #554's full exterior system integrated inward from r = 110, fitted to the data on
the first exterior panel (residual at most 9e-12).  It has no outward-growing solution, so it is the standing wave without
the outward carry's roundoff growth.  The two share the background, Zerilli's columns and the wave coefficients.  They share
nothing in the scalar rows (#557's pickle against #554's coefficients) or the integrators.

Planted first (PM): flat space, l = 0, with source G0 e^{-k0 r}/r and the closed-form decaying solution.  The same solver
class gives psi'/psi at r_c to 8e-15 and the tail to 7e-13 and 1.2e-13 (alpha-like k0 < kappa, beta-like k0 > kappa).
nosource makes it fail.

1. **SH: cause shown.**  The free continuation is as far from the inward solution as from the data: at each of the 42
   sidebands its distance from the inward solution (PI_free) and #576's SH differ by at most 1.4e-5, while both reach
   3.1e-3 and 3.2e-3 (130l2n2 alpha).  So #576's SH failure is the free continuation's, not the data's.  The metric source's
   share of the row at r_c (3e-8 to 3.1e-3) is 0.36 to 1.4 times SH_free at the 30 sidebands where SH_free > 1e-4.  Against
   the sourced continuation, SH holds at all 21 modes: largest 1.2e-5 (bar 1e-3, unchanged).  The sourced continuation
   equals the inward solution to 3.8e-7 (PI, bar 1e-4).  What is left of SH is the data's own distance from the inward
   solution at r_c, at most 1.2e-5 (110l2n2 alpha): the outward carry's growing solution, which starts from the fit
   residual at r_m (at most 9e-12) and grows outward.
2. **Not met as worded: MZ** (Zerilli metric = recorded metric at r_c, bar 1e-6) fails at 130l2n4, 1.1e-6.  The vacuum
   Zerilli metric leaves out the scalar's back-reaction on the metric.  At r_c its share of the metric rows of #554's T
   (BR) is 6.9e-5 at 130l2n4, the largest of the 21 modes, and the inward solution, which carries it, equals the recorded
   metric to 5.0e-9 (MI, at most 5.0e-9 at every mode).  The metric enters the continuation only through S, whose share of
   the row is at most 3.1e-3, so the effect on psi'/psi is about 1.1e-6 x 3.1e-3 = 3e-9 (an estimate).  PI, against the
   inward solution, bounds the whole effect by 3.8e-7.  The bar was not changed.
3. **tau_E with the source** (*numerical evidence*).  tau_src is #576's definition (scalar block of e_H beyond R_E) with
   the sourced continuation.  tau_sx adds the metric-scalar cross terms of e_H beyond R_E, which vanish with the scalar.
   The metric block beyond R_E is the open channel and is not part of tau_E.  This code's free continuation reproduces
   #576's stored tau_E to 3e-8 or better.

| mode | tau_E (#576) | tau_src | tau_src change | tau_cross | tau_sx | tau_sx change | spread (r_c + 3) |
|---|---|---|---|---|---|---|---|
| 130l2n1 | 3.369e-06 | 3.369e-06 | +2.4e-05 | -1.4e-08 | 3.355e-06 | -4.3e-03 | 4e-04 |
| 130l2n2 | 9.895e-08 | 9.896e-08 | +8.8e-05 | -1.6e-11 | 9.894e-08 | -7.1e-05 | 2e-06 |
| 130l2n3 | 1.505e-07 | 1.505e-07 | +8.1e-05 | -5.1e-12 | 1.505e-07 | +4.8e-05 | 1e-06 |
| 130l2n4 | 5.578e-07 | 5.578e-07 | -2.4e-06 | +3.8e-13 | 5.578e-07 | -1.7e-06 | 2e-07 |
| 130l3n1 | 1.155e-06 | 1.155e-06 | +1.9e-05 | -3.2e-09 | 1.151e-06 | -2.7e-03 | 2e-04 |
| 130l3n2 | 1.082e-07 | 1.083e-07 | +1.2e-04 | -1.2e-11 | 1.082e-07 | +3.1e-06 | 8e-06 |
| 130l3n3 | 2.318e-07 | 2.318e-07 | +5.0e-05 | -3.3e-12 | 2.318e-07 | +3.6e-05 | 4e-07 |
| 130l3n4 | 1.306e-06 | 1.306e-06 | -5.3e-06 | +2.2e-12 | 1.306e-06 | -3.6e-06 | 1e-08 |
| 130l4n1 | 6.236e-07 | 6.236e-07 | +1.6e-05 | -1.2e-09 | 6.224e-07 | -1.9e-03 | 1e-04 |
| 130l4n2 | 1.310e-07 | 1.310e-07 | +1.3e-04 | -9.0e-12 | 1.310e-07 | +5.9e-05 | 3e-06 |
| 130l4n3 | 3.957e-07 | 3.957e-07 | +2.3e-05 | -1.9e-12 | 3.957e-07 | +1.8e-05 | 6e-07 |
| 130l4n4 | 8.087e-14 | 8.087e-14 | +4.0e-05 | +1.9e-23 | 8.087e-14 | +4.0e-05 | 3e-08 |
| 130l5n1 | 4.165e-07 | 4.165e-07 | +1.2e-05 | -5.5e-10 | 4.159e-07 | -1.3e-03 | 8e-05 |
| 130l5n2 | 1.718e-07 | 1.718e-07 | +1.2e-04 | -5.8e-12 | 1.718e-07 | +8.6e-05 | 3e-06 |
| 130l5n3 | 7.483e-07 | 7.483e-07 | +5.8e-06 | -7.1e-13 | 7.483e-07 | +4.9e-06 | 3e-07 |
| 110l2n1 | 1.439e-07 | 1.439e-07 | +1.4e-06 | -3.1e-10 | 1.436e-07 | -2.2e-03 | 1e-03 |
| 110l2n2 | 2.647e-07 | 2.647e-07 | +4.2e-05 | +3.2e-13 | 2.647e-07 | +4.3e-05 | 4e-07 |
| 110l2n3 | 8.765e-09 | 8.765e-09 | +8.2e-06 | +2.3e-21 | 8.765e-09 | +8.2e-06 | 1e-07 |
| 110l3n1 | 1.174e-06 | 1.174e-06 | +3.9e-07 | +4.2e-12 | 1.174e-06 | +4.0e-06 | 7e-08 |
| 110l4n1 | 9.013e-06 | 9.013e-06 | -2.6e-06 | +6.3e-12 | 9.013e-06 | -1.9e-06 | 3e-08 |
| 110l5n1 | 6.337e-08 | 6.337e-08 | -8.0e-06 | -1.8e-11 | 6.335e-08 | -3.0e-04 | 2e-05 |

   Changes are relative to #576's tau_E.  Spread is the relative change of tau_src when r_c moves to r_edge + 15 (a spread
   over one fit choice, not a bound).  The source changes tau_E by at most 1.3e-4 of itself (scalar block) and the cross
   terms by at most 4.3e-3 (130l2n1).  #576's spread was up to 4.9e-3; with the source it is at most 1.1e-3 (110l2n1).  The
   largest tau_E is still 9.013e-6 (110l4n1) on either definition.  With the tail, the largest |ratio - 1| is 7.929e-3 as
   before.
4. **RR: cause shown and 110l2n3 re-read.**  E(<R_E) is re-read with the recorded scalar fields beyond r_c replaced by the
   sourced continuation (r_c = r_edge + 9, 12, 15), and by the inward solution (all fields, r_c = r_edge + 12).

| mode | stored ratio - 1 | rerun ratio - 1 | re-read ratio - 1 | spread of the four | change from stored | RC |
|---|---|---|---|---|---|---|
| 110l2n3 | -2.6477e-05 | -2.3373e-05 | +1.21959e-04 | 1.6e-10 | +1.4844e-04 | 4.5e-11 |
| 130l4n4 | +1.2192e-05 | +1.2180e-05 | +1.23863e-05 | 1.8e-11 | +1.948e-07 | 7.3e-11 |

   RC is the relative difference between the stored (rpi5) and rerun (Mac) cumulative E at the re-read edges, at most 7.3e-11
   (bar 1e-8).  So the two records agree up to r_c, and RR's 3.1e-6 and 1.2e-8 come from beyond r_c, where the carry's
   growing solution dominates.  Re-read from either record, E and the ratio agree to the digits shown.  110l2n3's
   ratio - 1 is **+1.2196e-4**, resolved to 2e-10 (spread over the matching radius and the two continuations), and
   +1.2195e-4 with its tail.  The spurious energy is 1.45e-4 of E in the Mac rerun and 1.48e-4 in the stored record there,
   and 1.9e-7 at 130l4n4.  RD (spread at most 1e-5) holds.
   **Discrepancy:** #557's stored E(<R_E) at 110l2n3 is 1.48e-4 too large in magnitude, which moves its ratio - 1 from
   -2.6e-5 to +1.22e-4.  #557's table is not changed here.  The 0.8 % is not affected.
5. **Mutations.**  nosource fails PM, PI (20 of 21 modes) and SH (the same 10 modes as #576); zsign fails MZ, PI and SH;
   noderiv fails DX; keepcarry (one re-read keeps the recorded fields) fails RD (1.5e-4); rcend (RC at the R_E edge, #576's
   RR) fails RC at both modes.  **Not met as worded:** rcfar, declared first as the mutation of RD and RC (radii r_edge +
   12, 15, 20), did not fire.  The re-read and the cumulative E are unchanged to 1e-10 at r_edge + 20, because the growing
   solution's energy accumulates within a few units of R_E.  keepcarry and rcend replace it; rcfar is kept as a report.
6. The first plant run failed PM at 7.0e-5 on the alpha-like tail.  Its reference was mpmath.quad on [R, R + 20, R + 60,
   inf], which depends on the split by that much.  The reference is now the closed form (exponential integrals); the bar is
   unchanged.

Proposed Paper II wording (`main.tex` not edited): replace "The scalar tail beyond $R_E$, which enters at $O(\Re s)$, was
not computed (\texttt{energy557.md}, \texttt{energy569.md})." with

> The scalar tail beyond $R_E$ adds at most $9\times10^{-6}$ of $|E|$ at any of the $21$ modes, so the agreement is the same
> with it included (\texttt{energy569.md}).

This is #576's sentence; the sourced continuation leaves its number unchanged.  Nothing in Paper II quotes 110l2n3's ratio
alone, so the re-read does not change the paragraph.

Follow-ups: correct #557's stored E and ratio at 110l2n3 in `energy557_table.txt` (or note the re-read there); a bound on
A_H(R) for G1 (still open).

## Commands (from `phase2/nonradial`, with `~/Source/negative-mass/.venv/bin/python`)

```
python energy569_identity.py --cache=/tmp                      # C1 to C6; --mutate=kinE|dropNr|twoq|epsign|mirror|noGflip|lowreg|massflip|wone exit 1
python energy569_toy.py --cache=/tmp                           # T0 to T5; --mutate=kinsign|mirror|noclosed|stripE|fluxJ exit 1
python energy569_star_mirror.py --snap=DIR                     # U, M, Z, BW at 110l2n1, 130l3n1; --mutate=offset exits 1
python energy576_tail.py                                       # TP, RR, DF, SH and the tau_E table; --mutate=kappa|flat|swap|noderiv exit 1
```

C6 and `energy576_tail.py` read the snapshots from negative-mass-raw `I560-rpi5/needle/stars/snap` (C6: `--snap=DIR`; without
them C6 is reported as not run); `energy576_tail.py` also reads `I557-rpi5` and `I556-rpi5`, takes about 25 s, and exits 1
because RR and SH fail as described in the update above.

The first regenerates the star's rows with `energy557_linearize.py` into the cache (about 25 s) if they are not there.  DIR
holds `star_a1.1000.npz` and `star_a1.3000.npz` from negative-mass-raw `I560-rpi5/needle/stars/snap` (sha256 checked by
`ell2cand560_lib.setenv`); the run takes about 2.5 minutes.
