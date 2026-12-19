# Boost-rotating self-similar solutions of the normal plus ghost pair: design (#47)

Fixed on 2026-12-18, before any run of record. Machine: rpi5-ubuntu. Code: `o11_equations.py`, `o11_lateral.py`,
`o11_pert.py` in this folder. The choptuik-large-d (CLD) sources they adapt are copied unchanged into `cld/` from commit
`a69777e54575320da885e967c45710c72664df13` (`cld/PROVENANCE.md`, `cld_SHA256.txt`). Raw output: negative-mass-raw,
folder `I47-rpi5`.

Status words are those of AGENTS.md. A formula marked *checked symbolically* is reproduced by `o11_equations.py` from
the covariant equations; a hand derivation not yet so checked says so.

## 1. The problem

Real scalars phi_+ and phi_- with the action S = int sqrt(-g) [R - 2 grad phi_+ . grad phi_-], kappa = 0. With
phi_+- = phi_1 +- phi_2 this is a normal scalar phi_1 plus a ghost phi_2 (*checked symbolically*, `o11_equations.py` A0:
d phi_+ . d phi_- = (d phi_1)^2 - (d phi_2)^2). It is the HE kappa = 0 action with F -> phi_+, Fbar -> phi_-: the
same complexified equations, on the real slice where both fields are real and independent. The HE slice has
Fbar = conj(F).

The ansatz is the CSS one of CLD with the rotation of the target replaced by a boost:

    phi_+ = (-t)^nu f_+(x),   phi_- = (-t)^(-nu) f_-(x),   x = r/(-t),
    ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2,

alpha = alpha(x), a = a(x), nu real, D = n + 2. HE's i omega is nu: omega -> -i nu, omega^2 -> -nu^2.

## 2. The equations (*checked symbolically*)

With b = alpha/a, u = a^2 - 1, q_+- = f_+-', Delta = b^2 - x^2, and

    p_+ = (nu f_+ - x q_+)/b,   p_- = (-nu f_- - x q_-)/b,

the ODEs are

    x b'/b = (n-1) u,      u = 2x/(n(n-1)) [ x (p_+ p_- + q_+ q_-) + b (p_+ q_- + p_- q_+) ],
    A = 2x - (n-1) u x - (b^2/x) (n + (n-1) u),
    Delta f_+'' = q_+ (A - 2 nu x) - f_+ (-nu^2 + nu (1 - (n-1) u)),
    Delta f_-'' = q_- (A + 2 nu x) - f_- (-nu^2 - nu (1 - (n-1) u)).

They are CLD's kappa = 0 equations (CSS.md section 1, `css_lateral.py` `rhs_c`) with i omega -> nu in the f_+
equation and -i omega -> -nu in the f_- equation. `o11_equations.py` derives them from the PDE reduction (wave equation, Hamiltonian,
slicing and momentum constraints, n general) and checks: the slicing equation gives b'; the Hamiltonian and momentum
constraints combine to the algebraic u (their difference is -(n-1) a/(2x) times (u - u_alg)); both wave equations equal
Delta f'' - rhs with no use of a'. Four mutations (`nu_ghost`, `u_sign`, `stress_sign`, `rhs_minus`) each make it exit
non-zero.

Centre: f_+- = f_+-(0) + f2_+- x^2, b = 1 + b2 x^2, with (*checked symbolically*)

    f2_+ = -f_+(0) nu (1 - nu)/(2(n+1)),   f2_- = f_-(0) nu (1 + nu)/(2(n+1)),
    u2 = -2 nu^2 P/(n (n+1)),   b2 = (n-1) u2/2,   P = f_+(0) f_-(0).

Sign of P. P = phi_+ phi_- = phi_1^2 - phi_2^2 at the centre, so P > 0 is normal-dominated in field value and P < 0
ghost-dominated, as the issue words it. The central energy goes the other way: u2 has the sign of -P (formula above,
*checked symbolically*). P > 0 has u2 < 0 (a < 1 near the centre); P < 0 has u2 > 0, as for HE.
Both signs are searched and every record carries sign(P) and sign(u2).

## 3. Reality condition, jump, counting

Horizon. b = x at x = x_h (the past light cone of the singularity). The f_+- equations have an irregular solution
c_+- (x_h - x)^mu_+- with (n = D - 2, kappa_s = 1 - (n-1) u_h)

    mu_+ = 1 + (n - 2 + 2(n-1) u_h + 2 nu)/(2 kappa_s),    mu_- = 1 + (n - 2 + 2(n-1) u_h - 2 nu)/(2 kappa_s)

(hand derivation, from the leading terms at b = x; for flat space, u_h = 0, mu_+ = nu + n/2, which matches the exact
hypergeometric solution in section 5, P1). Both exponents are real, so analyticity at x_h is two real conditions
c_+ = c_- = 0.

Complex-path shooting, as CLD. Shoot from the centre along the real axis to x_h - R, then along the upper half circle
|x - x_h| = R to x_h + R. An analytic solution arrives with the value of the lower path. The jump of the component k is
c_k (e^(i pi mu_k) - e^(-i pi mu_k)) R^mu_k (1 + ...), zero when c_k = 0 or when mu_k is an integer. At an integer mu
a generic solution has a logarithm instead and the jump stays finite; for the flat polynomial solutions (nu a whole
number) it vanishes (section 5).

New reality condition. On the real axis left of x_h, f_+ and f_- are real. The ODEs have real coefficients, so the lower
path is the componentwise complex conjugate of the upper path: f_k,lower(conj x) = conj(f_k,upper(x)). The jump is

    J_+ = f_+,up(x_h + R) - conj(f_+,up(x_h + R)),   J_- = f_-,up - conj(f_-,up),     both purely imaginary.

HE's condition is different: there the lower path is the conjugate with f_+ <-> f_-, and J = f_+,up - conj(f_-,up). The
code carries both (`form = o11` and `form = he`) so that the same integrator is run on both. The lower arc can also be
integrated directly (`lower = direct`), which assumes nothing about reality; section 5 P5 compares the two.
Mutation `he_conj` takes the HE conjugation in the O(1,1) branch and must fail the controls.

Counting. The shot from the centre has the parameters nu, f_+(0), f_-(0). The equations are invariant under the boost
f_+ -> k f_+, f_- -> f_-/k (non-compact), which moves c_+ -> k c_+ and c_- -> c_-/k. The orbit is fixed by the gauge

    f_+(0) = sqrt|P|,   f_-(0) = sign(P) sqrt|P|,

so the unknowns are (nu, P), two real numbers. The conditions are Im f_+,up = Im f_-,up = 0 at x_h + R, two real
numbers. HE has the same count (omega, |f(0)|; the phase fixed by Im f(0) = 0; one complex condition). A solution is
therefore expected to be isolated if it exists. The reflection (phi_+ <-> phi_-, nu -> -nu) is a symmetry, so nu > 0 is
no loss. phi -> -phi is another.

## 4. Search

Fixed now.

Region. D = 4 (n = 2). nu in (0, 6]: the map has nu = 0.05, 0.10, ..., 6.00 (120 values), |P| = 10^(-2 + 3.5 k/60),
k = 0..60 (0.01 to 31.6), both signs: 120 x 122 = 14640 shots. D = 5 (n = 3) only if D = 4 produces an accepted
solution; the same region and grid, run as a second stage.

Stage S1, the map. At every grid point shoot along the real axis (rtol 1e-10, atol 1e-12) for the horizon, then the
jump at R = 0.3 x_h (rtol 1e-12, atol 1e-14). Record status, x_h, the jump, u_h, mu_+-, sign(u2).

Stage S2, Newton. Start points: (a) the 24 x 16 grid nu = 0.25 j (j = 1..24), P = +-{0.01, 0.03, 0.1, 0.3, 1, 3, 10,
30}; (b) the centre of every map cell (four corners all with a horizon and a finite jump) in which both Im f_+,up and
Im f_-,up change sign among the four corners. Newton on (nu, P): forward-difference Jacobian, step 1e-7 max(1, |.|),
backtracking up to 12 halvings on |J|, R = 0.3 x_h, at most 40 iterations. It ends as CONVERGED (max|J_k| <= 1e-10),
STALLED (no backtracking step decreases |J|), LEFT_BOX (nu outside (0.01, 12] or |P| outside [1e-4, 1e3]), NO_HORIZON,
DEGENERATE, or MAXIT. Every start and its end go to the raw folder, one JSON line each, with the iterates.

Pilot. Before the map: 200 shots, the 40 slowest of a 12 x 12 coarse survey and 160 drawn at random from the map. A
shot is stopped at 4e5 right-hand-side evaluations (status BUDGET). The map is launched if the projected time is at
most 3 hours at one process under `nice -n 10`; otherwise the nu step is doubled and the note updated first.

Degenerate shots are reported, not discarded. A shot has status

- NOHORIZON: b stays above x up to x = 40 (the gauge b(0) = 1 has no light cone),
- DEGEN_A: 1 + u falls to 1e-6 (a -> 0, the metric degenerates),
- DEGEN_B: b falls to 1e-6,
- BLOWUP: |f| or |q| exceeds 1e8,
- BUDGET: the evaluation limit.

The map table and the final report give the count of each status per sign of P and per range of nu. They are a
finding about the region (where a horizon forms), not a failure of the search.

## 5. What counts as a solution

A Newton end is accepted as a solution only if all of the following hold. The raw record has the numbers.

| id | test | threshold |
|---|---|---|
| S1 | max over k of abs(J_k) at R_1 = 0.3 x_h, rtol 1e-12, atol 1e-14 | <= 1e-10 |
| S2 | same point at R_2 = 0.6 x_h, rtol 1e-10, atol 1e-12 | <= 1e-8 |
| S3 | Newton restarted at R_2 ends at (nu', P') with | abs(nu'-nu) <= 1e-8, abs(P'-P) <= 1e-8 max(1, abs(P)) |
| S4 | extra residuals Im q_+-, Im b at the end of the arc (R_1) | <= 1e-8 |
| S5 | lower arc integrated directly against the conjugate of the upper arc | <= 1e-9 |
| S6 | smallest over largest singular value of the 2 x 2 Jacobian of J in (nu, P) | >= 1e-6 |
| S7 | abs(P) >= 1e-3 (not the flat family f_- = 0) | and abs(u_h) >= 1e-3 |
| S8 | abs(sin(pi mu_+-)) at the root | >= 1e-3 |

A root that fails S6, S7 or S8 but passes S1 to S5 is reported as FLAGGED with the failing test; it is not called a
solution. A root that fails S1 to S5 is reported as not converged. No threshold is changed after a run.

## 6. Controls and planted truths (run before the search; tolerances fixed now)

Every control is a function in `o11_lateral.py --selftest` that returns pass or fail; the self-test exits non-zero
when any fails. `--mutate=NAME` breaks one input and the self-test must exit non-zero; the table lists which control
catches which mutation.

| id | what | pass criterion |
|---|---|---|
| E | `o11_equations.py` (section 2) | exit 0; each of its 4 mutations exits non-zero |
| E2 | `rhs` against the right-hand side solved from the PDE reduction at 20 random complex points | relative difference <= 1e-12 |
| P1 | flat space, f_- = 0, D = 4 and 5, nu in {0.5, 1.5, 2.5, 3.3, 5.7}: f_+ on the upper arc end x_h + R, against mpmath hyp2f1(-nu/2, (1-nu)/2; (n+1)/2; x^2) continued above the cut; likewise f_- with f_+ = 0 against hyp2f1(nu/2, (1+nu)/2; (n+1)/2; x^2) | abs difference <= 1e-9 |
| P2 | flat polynomial solutions: nu = 1: f_+ = 1; nu = 2: f_+ = 1 + x^2/(D-1), D = 4 and 5, at x = 0.5 and x = 0.9; x_h = 1 | <= 1e-10; abs(x_h - 1) <= 1e-9 |
| P3 | boost: (f_+(0), f_-(0)) -> (k f_+(0), f_-(0)/k), k = 2.5, at (nu, P) = (1, -0.3) and (0.5, 0.1) | x_h same to 1e-9; J_+ -> k J_+, J_- -> J_-/k to 1e-9 relative |
| P4 | reflection: (nu, f_+, f_-) -> (-nu, f_-, f_+) | J_+ and J_- swap to 1e-9 relative |
| P5 | lower arc integrated directly equals the componentwise conjugate of the upper arc (o11 form) | <= 1e-9 |
| H1 | `form = he`, nu = i omega, f_+ = f_- = f_0 real, against the unchanged CLD `css_lateral.jump` at three points near the kappa = 0 solution | abs difference <= 1e-10 |
| H2 | HE Newton from (omega, f_0) = (1.9, 1.2), `form = he`; targets from CSS.md section 4 (lines 232 to 235): omega = 1.9154446900 (collocation) and 1.915444689893 (CLD shooting); x_h = 5.0035382599 (collocation; CLD shooting 5.0035382522); omega f_0/sqrt(4 pi) = 0.6721726675; u(x_h) = 0.3970720442; x_h and u(x_h) by the Cauchy integrals of `horizon_data` | omega 1e-8 of both; x_h 1e-7; p(0)/sqrt(4 pi) 1e-8; u(x_h) 1e-7 |
| X1 | `mutate=he_conj`: o11-form shots with the HE conjugation | P3, P4 and P5 must fail |

P1 can fail by a wrong n, a wrong sign of nu, a wrong branch of the continuation, or a wrong centre series. P2 is
exact (a terminating series). In flat space with D = 4 and whole nu, mu = nu + 1 is an integer and the jump
vanishes whether or not the solution is analytic: P1 uses non-integer nu for that reason and P2 checks the value, not
the jump. H1 shares nothing with `o11_lateral.jump` but the ODE; H2 shares nothing with CLD's Newton but the ODE.

Mutations of `o11_lateral.py` (each must make the self-test exit non-zero, and the table in the report gives the
control that fired): `u_sign` (sign of u), `u_cross_sign` (sign of the b(p_+ q_- + p_- q_+) term), `nu_ghost`
(sign of nu in the f_- equation), `he_conj`.

## 7. Perturbations

Perturbations are psi_+ = f_+ + eps e^(lam tau) A(x), psi_- = f_- + eps e^(lam tau) B(x), tau = -ln(-t), with b and u
perturbed and the gauge db(0) = 0, as in CSS.md section 1. The linearization is CLD's `css_pert.py` `build()` with
i omega -> nu in the psi_+ equations, -i omega -> -nu in the psi_- equations, kappa = 0 (`o11_pert.py`; the sympy
linearization is generated, not typed). A and B are independent and the problem is complex-linear in them, so the
jump matrix M(lambda) (columns: the two regular centre data (A(0), B(0)); rows: the jumps of A and B between the
upper and lower arcs, both arcs integrated) needs no reality condition; the real form enters through the background
and through nu. The growth rates are the zeros of det M(lambda), an entire function; the number in a box is its
winding number (CLD `winding_path`).

Exact zeros of det M (hand derivation from the symmetries of the equations, not yet checked symbolically; the
controls below test them and a miss is reported, not explained away):

| lambda | mode |
|---|---|
| 1 | time translation |
| 0 | boost, (A, B) = (f_+, -f_-); the analogue of the HE phase mode |
| nu | shift phi_+ -> phi_+ + c, (A, B) = (c, 0); the analogue of +i omega |
| -nu | shift phi_- -> phi_- + c, (A, B) = (0, c); the analogue of -i omega |

The shifts are modes of the equations because the action depends on the fields through their gradients only. They
count as analytic modes at the horizon for every background. The count for a solution is the number of zeros of det M
with Re lambda > 0 in the box 0.02 < Re lambda < 12, abs(Im lambda) < 12 (det M must have no zero on the box edge),
minus the exact modes lambda = 1 and lambda = nu (shown as such), which leaves the nontrivial unstable modes. The box
size is a stated choice; the report says zeros beyond it were not searched.

Controls (fixed now). A background in the flat family has f_- = 0, nu = 1 or 2, x_h = 1 (section 6, P2).

| id | what | pass criterion |
|---|---|---|
| PH1 | HE kappa = 0, D = 4, nu = i omega (omega, f_0 from H2): roots of det M near 1, 2.5, 0.26 + 3.5i, 0, i omega | lambda = 1, 0 and +- i omega each to 1e-8; 2.5832752 to 1e-6; 0.2586698 + 3.5022488i to 1e-6 (CSS.md lines 236, 237) |
| PH2 | winding number of det M on the box 0.02 < Re < 6, abs(Im) < 8, same background | 4 (the roots 1, 2.5833, 0.2587 +- 3.5022i) |
| PF1 | flat background, f_- = 0, D = 4, nu = 2 and nu = 1: roots of det M near lambda = 1, 0, nu | each to 1e-8, or reported with the miss |
| PF2 | winding number of det M on the box 0.5 < Re < nu + 1.5, abs(Im) < 3 for nu = 2 | 2 (lambda = 1 and 2) |
| XP | `mutate=pert_nu` (sign of nu in the psi_- equations) | PH1 fails |

PH1 and PH2 are the quantitative controls: they test the adapted `css_pert.py` against the published spectrum under
the original reality condition, which is the control the task names. PF1 and PF2 test the O(1,1) change of the
equations (the sign of nu in the psi_- equations), not the reality condition.

## 8. Outputs and reporting

Per solution: nu, f_+(0) f_-(0), sign(u2), x_h, u_h, mu_+-, the residuals S1 to S8, the unstable-mode count. If none
is found: the region searched, the number of starts and their end classes, the map's status table, and the sign-box
cells (with the reason Newton did not end in a root in each).

Whatever the result, nothing here is a claim of novelty: the Lorentzian-target case is "not studied" only in the sense
of what `critical_ghost.md` section 2.5 records as read. The Brans-Dicke omega < -3/2 case is issue #48.

## 9. Changes after the design commit (2026-12-18; design commit e2460b8)

Nothing in sections 1 to 8 is edited. The tolerances of every control stay as committed.

**Corrections to the design (discrepancies, not quiet fixes)**

- H2: the committed start (1.9, 1.2) does not converge. `o11_lateral.newton` stalls there, and so does CLD's own
  `newton` (`cld/css_lateral.py`, unchanged), which ends at omega = 1.63 with abs(J) = 2.5. The start is a design
  error, not a code error. H2 now starts at (1.9, 1.24); both Newton codes converge from it. Targets and tolerances are
  as committed.
- X1: the design predicted that `he_conj` fails P3, P4 and P5. It fails P3 and P5b (below), and N1 (below). P4 is
  symmetric under the swap, and P5 compares the directly integrated lower arc with the conjugate of the upper arc
  without going through the line the mutation changes. The prediction was wrong; the mutation is caught.
- Added controls, each with a mutation that fires. P5b: the o11 jump with the conjugate lower path equals the jump with
  the lower arc integrated directly, abs difference <= 1e-9 (fires: `he_conj`). N1: the o11 Newton, started at
  (1.2, 0.4) on the jump shifted to a planted root (1.0, 0.3) at D = 4, returns the root to 1e-8 (fires: `u_sign`,
  `nu_ghost`, `he_conj`, `jac_sign`; `jac_sign` flips the sign of the Newton Jacobian).
- `o11_equations.py --dump=FILE` writes the symbolic right-hand sides (section 2) that E2 compares against. It
  changes no check.
- `o11_search.py` is the driver for section 4 (`pilot`, `map`, `search`, `accept`). S1 to S8 are as committed.

**PH2 and PF2 failed.** Both are firing controls, so the work stopped on them until the cause was known.

| control | declared | measured | seen |
|---|---|---|---|
| PH2 | 4 | 20.0000 (1776 evaluations) | `I47-rpi5/controls_pert_selftest_first.log` |
| PF2 | 2 | 5.0000 at R = 0.3, 0.6 and 0.9 | `I47-rpi5/diag_pf2_flat.log` |

What the flat case shows (observed before this addendum was written). The count does not change with R. The zeros
located by `find_root` at the three radii lie on the real axis at lambda = 1, 2 and 3, with scatter near 1 and 2 of
1e-4 to 1e-3 that is the mark of a multiple zero. At nu = 2, D = 4 the perturbation exponent is mu(lambda) = nu - lambda + 1,
which is an integer at every integer lambda, and the jump carries a factor sin(pi mu) (section 6, on P1). The design
used this for P1 and did not carry it to PF2. The design's expectation (zeros only at the exact modes 1 and 2) did
not allow for the trivial zeros of that factor, which are real, at integer lambda, and independent of R. Hypothesis
for PF2: the five zeros are lambda = 1, 2, 3 with multiplicities that add to 5.

Hypothesis for PH2: the box has abs(Im) < 8, far outside the boxes CSS.md section 6 validates (abs(Im) < 1.2 to 2.9),
and holds artefact zeros on the resonance lines that move with R. If so, the unchanged CLD code gives the same number.

Checks declared now, run after this commit. A failure of one of them is a result and is reported.

| id | what | criterion |
|---|---|---|
| PF3 | flat nu = 2, D = 4, R = 0.6, abs(Im) < 3: windings in 0.5 < Re < 1.5, 1.5 < Re < 2.5, 2.5 < Re < 3.5 | each a whole number to 0.05, and the three add to 5 |
| PH4 | the unchanged CLD `css_pert.py count 4 0 1.915444689894 1.243987924897 0.02 6 8 0 0.85` | equal to the adapted code's 20; any other number means the adaptation changed det M, and the work stops |
| PH3 | adapted code, HE background, 0.2 < Re < 5, abs(Im) < 1.2, R = 0.85 x_h and R = 0.6 x_h (the box CSS.md section 6 says holds exactly lambda = 1 and 2.5833) | 2 at both radii, to 0.05 |

PH3 replaces PH2 as the quantitative count control. PH2 is kept and reported as failed with its cause.

**Consequence for the unstable-mode counts of section 7.** A count in a box is an upper bound on the growth rates in it
(CSS.md section 6). A solution's count is the smaller of the counts at R = 0.85 x_h and R = 0.6 x_h, in the box
0.2 < Re < 6, abs(Im) < 3, with every located zero tested for motion with R. The exact modes lambda = 1, nu and -nu
are shown as such. Growth rates outside that box were not searched, and the report says so. The wider box of
section 7 (0.02 < Re < 12, abs(Im) < 12) is not used.

**Results of the checks declared above** (raw `I47-rpi5/check_pf3.log`, `check_ph4_cld_unchanged.log`, `check_ph3.log`)

| id | result | status |
|---|---|---|
| PF3 | box counts 2, 2, 1 (0.5 to 1.5, 1.5 to 2.5, 2.5 to 3.5), sum 5.0000 | pass |
| PH4 | unchanged CLD `count` in the PH2 box: 20.0000 (1772 evaluations); adapted code 20.0000 (1776) | equal |
| PH3 | 2.0000 at R = 0.85 x_h (232 evaluations) and 2.0000 at R = 0.6 x_h (260) | pass |

- PH4 shows the adaptation did not change the winding in the PH2 box: CLD's own code also counts 20 there. The
  declared 4 was a wrong expectation for the method in a box this large. PH2 stays failed in the report.
- PF2: the five zeros are lambda = 1 (twice), 2 (twice) and 3 (once), all on the real axis, independent of R. That is
  consistent with the sin(pi mu) factor at integer mu. A direct test that isolates the factor was not made, so the
  mechanism is *consistent with*, not shown. The doubled order at the exact modes 1 and 2 was not predicted.
- PH5, declared before it runs: the adapted code in the PH2 box at R = 0.6 x_h. A count other than 20 supports "the
  extra zeros move with R" (artefacts, as CSS.md section 6 reports for smaller boxes). A count of 20 means those
  zeros do not move with R, and they are located and examined before any count in a larger box is quoted.
- PH2 and PF2 do not enter the search (section 4 uses `o11_lateral.py` only). They bound what the unstable-mode counts
  can claim: only the boxes validated by PH3 and the two-radius rule above.

## 10. First search result and the second pass (2026-12-18, declared before the second pass runs)

First pass, D = 4 (`I47-rpi5/search_D4.jsonl`, `accept_D4.jsonl`, `analysis_D4.txt`; `o11_analyze.py`): 389 starts, of
which 288 had no horizon at the start point (165 NO_HORIZON, 123 DEGENERATE) and so never began. The other 101 ended:
1 CONVERGED, 11 STALLED, 89 LEFT_BOX (83 of them at abs(P) < 1e-4, the flat family). All five sign-change cells ended
LEFT_BOX. The one converged end, (nu, P) = (2.2690525, 0.0480361), has abs(J) = 7.3e-11 at the Newton radius
R = 0.237 and 0.14 to 2.4 at every other radius tried; it fails S1, S2, S3 and S4 and is not a solution.

The first pass started Newton at about 100 points. The map has 3898 shots with a horizon. The claim "none found"
needs more coverage than that, so the second pass is declared here, before it runs.

- **Pass 2, starts of kind c:** Newton from every map shot with a finite jump (3898 for D = 4), with the same box,
  radius rule (R = 0.3 x_h at the start) and tolerance as pass 1. Every end is recorded in
  `search2_D4.jsonl`, with R. A pilot of the first 100 starts is timed first; the run stops if the projected time
  exceeds 4 h.
- **Polish:** each converged end is polished by Newton at the same R to abs(res) <= 1e-13 before S1 to S8. This
  tightens the Newton tolerance only. S1 to S8 and their thresholds are as in section 5.
- **PA, planted acceptance (`o11_search.py accept-he`):** S1 to S6 in the `he` form at the polished H2 solution
  (omega, f_0) = (1.915444689894, 1.243987924897). S5 compares the lower arc with the conjugate-swapped upper arc.
  Must pass: S1 <= 1e-10, S2 <= 1e-8, S3 restart at R_2 within 1e-8, S4 <= 1e-8, S5 <= 1e-9, S6 >= 1e-6. Mutation
  `--shift=1e-4` moves omega by 1e-4 without polishing; S1 must fail.
- If pass 2 ends nowhere in a root, the statement is: the region 0.01 < nu <= 12, 1e-4 <= abs(P) <= 1e3 at D = 4 was
  searched from the starts above; no solution was found. It is numerical evidence, not a proof of nonexistence.

## 11. Gap in the acceptance checks, and PA2 (2026-12-18, declared before PA2 runs)

Pass 2, the XP mutation and PH5 have run; their results are in section 12. Checking S1 to S8 against the rule that
every check has a mutation that fires found a gap. The PA mutation `--shift` fires S1 to S4 only (raw
`I47-rpi5/pa_he_D4_shift.log`: S1 1.2e-3, S2 3.1e-3, S3 displacement 1.0e-4, S4 2.9e-3; S5 0 and S6 0.177 unchanged).
On the 57 real roots of pass 2, S8 failed at 8, but S5 (0.0 at all 57), S6 (smallest 2.4e-5) and S7 never failed
(`accept_pass2_D4.jsonl`). So S5, S6 and S7 have not been shown able to fail. That departs from the project rule
(AGENTS.md: every check must be able to fail) and is reported as a discrepancy. Declared now, run after this commit;
the code changes touch only the test driver `o11_search.py` (new `--mutate=` flags and one new command, `accept-pt`),
not the shooter.

| id | command (from `notes/lorentzian_css/`, `python` = the project venv) | passes if |
|---|---|---|
| PA2-base | `python o11_search.py accept-he 4` | output identical to `I47-rpi5/pa_he_D4.log`; exit 0 |
| PA2a | `python o11_search.py accept-he 4 --mutate=s5_noswap` (S5 without the f_+ f_- swap) | exit 1, S5 > 1e-9 |
| PA2b | `python o11_search.py accept-he 4 --mutate=s6_rank1` (second Jacobian column set to the first) | exit 1, S6 < 1e-6 |
| PA2c | `python o11_search.py accept-pt 4 2.0 5e-4` (a point of the flat family) | exit 1, S7 in the failed list |
| PA2d | `python o11_search.py accept-pt 4 0.25 -14.12537544622754` (pass-2 end 3876, sin(pi mu) = 0) | exit 1, S8 in the failed list |

`accept-pt D NU P` runs `accept_one` at the point, prints S1 to S8, lists the tests that fail, and exits 1 if any does.
It is a check only for the named test in the last two rows; the other tests it lists are reported, not judged.
No threshold changes. If a mutation does not fire, that test is reported as unproven and the search statement stays
as written in section 10 with that qualification.

## 12. Results (2026-12-18)

Raw files are in `negative-mass-raw/I47-rpi5/` (pass 2 and the report: commit 126073f90; XP and PH5: 2cdeb45ce; PA2:
74ca48531). Numbers below are copied from those files. Where a report is regenerated, the command below was run as
written from `notes/lorentzian_css/`, with `python` the project venv (numpy, scipy, sympy) and `RAW` the folder above,
and its output is byte-identical to the stored file:

```
python o11_analyze.py 4 $RAW/map_D4.jsonl $RAW/search_D4.jsonl $RAW/accept_D4.jsonl     # = analysis_D4.txt
python o11_analyze.py 4 $RAW/map_D4.jsonl $RAW/search2_D4.jsonl $RAW/accept_pass2_D4.jsonl   # = analysis2_D4.txt
```

**The map, D = 4** (14640 shots, `map_D4.jsonl`, `analysis2_D4.txt`)

| sign of P | OK (horizon and finite jump) | no horizon | DEGEN_A (a -> 0) |
|---|---|---|---|
| P < 0 | 1125 | 6195 | 0 |
| P > 0 | 2773 | 0 | 4547 |

**Newton, D = 4**

| pass | starts | CONVERGED | STALLED | MAXIT | LEFT_BOX | no horizon or degenerate |
|---|---|---|---|---|---|---|
| 1 (`search_D4.jsonl`) | 389 | 1 | 11 | 0 | 89 | 288 |
| 2 (`search2_D4.jsonl`) | 3898 | 57 | 462 | 48 | 3331 | 0 |

The 3331 pass-2 LEFT_BOX ends left by |P| < 1e-4 (3154), nu <= 0.01 (157), nu > 12 (18) or nu > 12 with |P| > 1e3
(2). The 3154 ends at |P| < 1e-4 have nu from 0.0101 to 4.12 and pile up near nu = 1, 2 and 3 (145, 501 and 137 within
0.125), where the flat solutions with f_- = 0 exist. That is consistent with Newton running into the flat family; it says
nothing about P != 0.

**Acceptance of the 57 pass-2 ends** (57 distinct roots after the polish, `accept_pass2_D4.jsonl`)

| test | roots that pass | spread among those that fail |
|---|---|---|
| S1 | 16 | 0.096 to 1.9 (41 roots) |
| S2 | 0 | 0.128 to 3.27 (all 57) |
| S3 | 0 | restart at R_2 ends LEFT_BOX at 45, STALLED at 10 and CONVERGED at 2 (displaced by 8.2e-4 and 0.11 in nu) |
| S4 | 16 | 0.24 to 11.1 (41 roots) |
| S5 | 57 | none (0.0 at all 57) |
| S6 | 57 | none (smallest 2.4e-5) |
| S7 | 57 | none |
| S8 | 49 | sin(pi mu) at most 7e-16 at 7 roots and 3.9e-4 at one |

No root passes S1 to S5, so none is accepted and none is flagged. Two groups:

- 31 roots with P > 0: nu 2.23 to 2.75, P 0.0446 to 0.0532, Newton radius R 0.167 to 0.243, Cauchy x_h 0.960 to 0.972.
  The residual of each is below 1e-10 at its own Newton radius and 0.097 to 3.05 at the 186 other radii the report
  tries (`analysis2_D4.txt`). The ends differ with the Newton radius (R 0.167 ends at nu 2.75, R 0.243 at nu 2.23); a
  solution is the same point at every R. The pass-1 end (2.2690525, 0.0480361) is the same kind.
- 26 roots with P < 0: nu 0.236 to 1.55. Twenty have |P| 0.048 to 0.093 and nu 1.36 to 1.55, with |u_h| from 0.022 to
  1e46; six ended after 0 or 1 iterations at nu 0.236 to 0.7, four of them with sin(pi mu) at most 7e-16. In the last
  of these (nu 0.25, P -14.1) the residual is 1e-16 up to R = 0.73 and 3.1 from R = 1.1, while the real-axis x_h is 2.44
  and the Cauchy x_h is 4.47. That is consistent with a circle that does not enclose the singular point, where the jump
  vanishes trivially; the reading was not isolated. S2 catches these (|J| 0.13 to 3.27 at R_2).

**Sign-change cells** (kind b of pass 1, `analysis_D4.txt`; the design asked for the reason in each)

| cell centre (nu, P) | end | reason |
|---|---|---|
| (3.525, 0.016) | LEFT_BOX, nu -1395, 0 iterations | the first step is huge: at the cell corners u_h = -0.99999 (a -> 0) and the second component of J is 7.4, 26 and 215 at three corners and -99 at the fourth (`map_D4.jsonl`), a sign flip at a near-degenerate metric, not a zero |
| (3.475, 0.0183) | LEFT_BOX, nu 2.0002, P 9.3e-5, 20 it | Newton runs to the flat nu = 2 solution; its corners were not examined |
| (0.475, -2.635), (0.275, -8.827), (0.225, -13.21) | LEFT_BOX at P 5.8e-5 to 7.5e-5, nu 0.083 to 0.22 | Newton runs to the flat limit |

These readings are from the stored corner values and ends; a direct study of J near the first cell was not made.

**Controls and planted truths** (every file in `I47-rpi5/`)

| id | result | file |
|---|---|---|
| E, E2 and the four `o11_equations.py` mutations | E exit 0; `nu_ghost`, `u_sign`, `stress_sign`, `rhs_minus` exit 1; E2 8.05e-8 | `controls_equations*.log`, `controls_lateral_selftest.log` |
| P1 to P5, P5b, H1, H2, N1 | 11 of 11 pass in 14.1 s; H2 recovers omega 1.915444689894, x_h 5.0035382522 (CSS.md: 1.9154446900, 5.0035382599 collocation, 5.0035382522 shooting) | `controls_lateral_selftest.log` |
| mutations `u_sign`, `u_cross_sign`, `nu_ghost`, `he_conj`, `jac_sign` | each fires the controls listed in section 9 | `controls_lateral_mutations.log` |
| PH1, PF1 | pass: roots 1, 0, +-i omega, 2.5832752, 0.2586698 +- 3.5022488i and the flat roots 1, 0, nu | `controls_pert_selftest_first.log` |
| XP (`--mutate=pert_nu`) | PH1 fails (errors about 2 at lambda = 1, 0, -i omega, 2.58 and the complex mode), exit 1. PF1 still passes: the flat background has f_- = 0. PF2 gives 4 instead of 5 and PH2 stays 20 | `controls_pert_selftest_mutate_pert_nu.log` |
| PH2 | FAIL: 20.0000 against the declared 4 (section 9) | `controls_pert_selftest_first.log` |
| PF2 | FAIL: 5.0000 against the declared 2 (section 9) | `controls_pert_selftest_first.log`, `diag_pf2_flat.log` |
| PF3, PH4, PH3 | pass (section 9) | `check_pf3.log`, `check_ph4_cld_unchanged.log`, `check_ph3.log` |
| PH5 | 20.0000 at R = 0.6 x_h (1840 evaluations), the same as at R = 0.85 x_h | `check_ph5.log` |
| PA (`accept-he 4`) | PASS: S1 8.9e-14, S2 2.3e-9, S3 6.4e-11, S4 2.0e-13, S5 0, S6 0.177; with `--shift=1e-4` FAIL (S1 1.2e-3) | `pa_he_D4.log`, `pa_he_D4_shift.log` |
| PA2-base, PA2a to PA2d | base identical to PA; PA2a S5 0.49; PA2b S6 1.6e-17; PA2c S7 fails (P 5e-4); PA2d S8 fails (sin(pi mu) 0); each exit 1 | `pa2_*.log` |

What PH5 and XP change. PH5 gives 20 at both radii, so the extra zeros of the PH2 box do not change in number with R;
section 9 said they would then be located and examined before any count in a larger box is quoted. They were not
located. No solution was found, so no unstable-mode count is quoted, and nothing in a box beyond PH3's is claimed.
PH2 and PF2 stay failed and their causes stay open. PH4 shows the cause is not the adaptation. For PF2, XP changes the
count from 5 to 4, so at least one of the five zeros depends on the sign of nu in the ghost sector; the zeros were not
split by sector.

**Statement.** At D = 4, kappa = 0, for the O(1,1) real form, the region 0.01 < nu <= 12, 1e-4 <= |P| <= 1e3 (both
signs of P, P = f_+(0) f_-(0)) was searched by Newton from 389 starts (pass 1: a fixed grid and the sign-change cells)
and 3898 starts (pass 2: every map shot with a horizon and a finite jump). Every end is in `search_D4.jsonl` and
`search2_D4.jsonl`. No end passes
S1 to S5. So no regular boost-rotating self-similar solution was found there and there is no unstable-mode count to
report. This is *numerical evidence* about the starts and the region, not a proof of nonexistence. Not searched: D = 5
(the design runs it only if D = 4 gives a solution), nu <= 0.01, nu > 12, |P| < 1e-4 or > 1e3, and negative nu (the
reflection (nu, f_+, f_-) -> (-nu, f_-, f_+) maps it onto nu > 0, a control, P4). Newton at a fixed circle radius was
the only root finder; a different method (collocation) was not tried.

**Discrepancies** (reported, not fixed)

- Two commit titles are longer than 72 characters: 36ca2f9 (73) and 5dd66b1 (74). Both were pushed before the count.
- Section 10 was written before pass 2 ran but committed (36ca2f9) a few minutes after the pass-2 pilot and launch.
- S5, S6 and S7 had no firing mutation until PA2 (section 11); they were added after the search, with no change to
  a threshold or to any stored result.
- PH2 and PF2 fired and are unresolved beyond section 9; the H2 start and the X1 prediction were corrected in section 9.

## Coordinator's review

Under review: `wip/i47-o11-css` at f040ed3, raw `I47-rpi5` at 6175c5ff2. Every commit is the project's normal identity.
The branch changes only `notes/lorentzian_css/` (the copied choptuik-large-d modules carry their provenance and sha256)
and the dated update in `notes/critical_ghost.md`. The design commit e2460b8 (13:44) precedes the first control run
(raw 7195a9252 at 14:18).

- **Rerun on the Mac.** `python3 o11_lateral.py --selftest` exits 0, 11 of 11, with the Pi's values to roundoff (largest
  difference 3.7e-15 in P4, 1e-13 relative in H1, H2 and N1). `--mutate=nu_ghost` exits 1 and fires the same six
  controls as on the Pi (E2, P1, P4, H1, H2, N1).
- **The failed counter controls reproduce.** `python3 o11_pert.py --selftest` exits 1 on the Mac (290 s) with PH2 =
  20.0000 (expected 4) and PF2 = 5.0000 (expected 2), as on the Pi. PH1 and PF1 pass with the Pi's errors.
- **Ruling on going on after PH2 and PF2.** Acceptable. The rule stops the work that depends on a failed control. The
  search and its acceptance tests S1–S8 do not call the counter, and their own controls (the lateral selftest, H2, PA,
  PA2) pass. The counter stays untrusted until its cause is known: no mode count from it is quoted, and #48, which needs
  it, waits on the follow-up that settles it. PH4 (the unchanged choptuik-large-d code also winds 20) points at the
  declaration of 4 for that box rather than the adaptation, but that is not shown.
- **Order of record.** §10 (pass 2) was committed after the pass-2 pilot and launch, so pass 2 is not a pre-declared run.
  S5–S7 got firing mutations only after the search (PA2), with no threshold or stored result changed. Neither changes
  the verdict: no end passes S2, and S2 is shown able to fail (PA's `--shift` gives S2 = 3.1e-3, declared in §10 and
  run with pass 2).
- **Commit titles.** 36ca2f9 (73 characters) and 5dd66b1 (74) are over the 72-character limit.
- Follow-ups: recommended tasks 1 to 3 are filed; task 4 is #48, now depending on task 1; task 5 is not needed.
