# The conical ODE below its crossing of F² = η² + 1

December 2026, issue [#345](https://github.com/nmoinvaz/negative-mass/issues/345). Script [`conical_below.py`](conical_below.py), its stdout
[`conical_below_output.txt`](conical_below_output.txt). It imports [`conical_eta0.py`](conical_eta0.py) (#185) and [`det_classify.py`](det_classify.py)
unchanged and uses the binary of [`conical_global/`](conical_global/) (#167) only for the crossing states. Status words as in AGENTS.md. Raw
output is in `negative-mass-raw/I345-dh610/`. Python 3.14.10, mpmath 1.3.0 (python backend), sympy 1.14.0, numpy 2.5.4; cargo/rustc 1.100.1.

## 1. Design (fixed before the first run of record)

### 1.1 The question and what is known

Write N = a₃F″³ + a₂F″² + a₁F″ + a₀ = 0 (coefficients in η, F, F′), κ = F² − η² − 1, a₃ = 2Fη²κ. #185 §5 gives, at the three states
(F(0), c) = (1.5, 3000), (2, 3000), (−2, −3000), a solution that is real-analytic at κ = 0, with F″ finite there. With y = F′ − η/(2F) and
c₁ = η√(η²+2)/(2√2 F²), the leading order of the cubic near κ = 0 is, with p = dy/dκ,

    κp² − yp + c₁² = 0        (Clairaut)

Its solutions are the lines y = Cκ + c₁²/C and the envelope y = 2c₁√κ (the discriminant, Y ≡ Y_f of #185). The crossing orbit is the line with
C = c₁²/y_∞. It touches the envelope at κ_z = c₁²/C², that is at η_t = η_κ − κ_z/η, and the roots p₋ = C, p₊ = c₁²/(Cκ) cross there.
Through that touching point pass, at this order, the line (the roots switch), the envelope, and for every κ₂ ≥ κ_z a path that follows the
envelope to κ₂ and leaves along the tangent line at κ₂. So at leading order F(η) is not unique below η_t. The leading order has T ≡ 0, where for
a lifted state (η, F, F′, F″) on N = 0

    T = N_η + F′N_F + F″N_{F′}.

The exact equation has T ≠ 0 in general. That decides everything below, because the solutions of N = 0 are the orbits of the lifted field

    X = (N_{F″}, F′N_{F″}, F″N_{F″}, −T)   in (η, F, F′, F″).

X is regular wherever it does not vanish. Three cases follow, and the plants of §1.4 show each.

| case | exact equation near the touching point | F(η) below η_t |
|---|---|---|
| **U** | the orbit stays off N_{F″} = 0 (real, distinct roots, a near miss); the lifted orbit has η monotone | unique (Picard on a regular implicit ODE); the rank-preserving root is the solution |
| **C** | the orbit reaches N_{F″} = 0 with T ≠ 0 (a fold); η turns at η_f and the orbit comes back | none: the solution ends at η_f |
| **N** | N_{F″} = 0 and T = 0 on the orbit (X vanishes there) | not unique: a family as at leading order |

U and C differ by the sign of a small term of the order of the next correction; the leading order cannot tell them apart. #207 reads the
a₃ → 0 ends as a complex pair x* ± iδ (U), #203 sees a plateau of relative root gap 3e-6 to 4e-4 (U). A real x* with F ~ (η − x*)^{5/2} would be C.
Neither is taken as given here.

### 1.2 The computations

Each is run at 60 digits (crossing states at the dps of #185 and refined at 60) and starts from the same crossing state s₀ = (η, F, F′, F″) that
`kappa_cross` returns (|κ| < 10⁻²⁸, F″ from `wroot`). `kappa_cross` is called as imported.

| name | what | shares with the others |
|---|---|---|
| **J** | jet of F at s₀ to order 40 (order n of N is linear in the new coefficient; one division by N_{F″}); seeds at κ₀ = +κ_z·10⁻⁶ below the crossing | state s₀ |
| **A** | τ-flow of #185 (η, F, F′)′ = (a₃, F′a₃, w) with w a root of the monic cubic from `wroot`, RK4 with step halving, continuing from the seed of J down to d = 1e-3. Root chosen by continuity: the root nearest the quadratic extrapolation of w | `coef_lambdas`, `wroot`, seed |
| **R** | the same flow, the root chosen by rank (the rank the seed has) | as A |
| **S** | the same flow, continuity up to the minimum of the relative root gap g = \|w − w′\|/(\|w\| + \|w′\|) against the nearest other root, then the neighbor root | as A |
| **L** | the lifted flow X in (η, F, F′, F″) from s₀, RK4 with step halving, parameter s; no root is chosen | N and its four partials only |
| **W** | Taylor walk from s₀: series of F in η − z at 60 digits, order 40, step 0.25 of the radius estimated from the last coefficients (ratio and root tests); stops if the step falls below 10⁻³⁰ | the ODE N, state s₀ |

L and W do not use `wroot` or the τ-flow. W and L are the references. W is real-analytic on the real axis, so where two continuations
differ it equals the analytic one; it cannot see a non-analytic path, and it fails at a real singularity. L sees every case: it passes a near
miss, turns at a fold, and stops where X vanishes. At a point where two continuations meet (the touching point) W decides which of them is the
analytic function; L decides whether the touching point is regular.

Each of A, R, S and L is compared with W on the grid d = η_κ − η ∈ {1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3} (hit by a final partial step),
on F and F′, relative error. At each grid point the roots of the cubic are computed (`mp.polyroots`, then polished with `wroot`), and
g(η) = relative gap of the followed root to its nearest neighbor, N_{F″}, and T̃ = |T|/(|N_η| + |F′N_F| + |F″N_{F′}|) are recorded, plus
\|N\| along every path (must be below 1e-40·scale).

### 1.3 The rule

Evaluated on L (and repeated on W). With g_floor = 1e-20 (the roots are good to better than 1e-45):

* **U** when L and W reach d = 1e-3 with η strictly monotone along L, g ≥ g_floor everywhere on the way, and L agrees with W to 1e-12.
  Then F is unique on [η_κ − 1e-3, η_κ] and equals the rank-preserving branch if A and R agree with it.
* **C** when η along L has a minimum η_f > η_κ − 1e-3 (dη/ds changes sign), or W's step falls below 1e-30. Reported: η_f, κ_f, T̃ and g at
  the turn. No continuation to d = 1e-3 exists.
* **N** when g < 1e-30 and T̃ < 1e-30 at the point of least g on W and L (in a plant, at the touching point from the closed form).
* anything else is reported as a discrepancy and the thresholds are not changed.

F(η) is unique past η_κ − κ_z/η exactly in case U. The status is **numerical evidence**: g_floor is a floor on a computed gap, not an enclosure.

### 1.4 Plants (run first)

One equation of the same structure with all branches known in closed form. State (η, F, F′) with κ = η₀ − η, y = F′ (so F″ = −p), and

    (F″ − R)(aκF″² + yF″ + c²) = 0,   η₀ = 1, c = 0.3, C = 3000 (κ_z = c²/C² = 1e-8), R = +3.

It goes through `wroot` and the τ-flow with the coefficient lambdas replaced (a₃ = κ, as in #185). T = (a − 1)p² here, exactly. Orbits through
(κ = 0, p = C) have the closed form (p is the parameter, r = (2−a)/(1−a))

    κ(p) = c²(1 − (p/C)^r) / ((2 − a)p²),    y(p) = aκp + c²/p,    F(κ) = F₀ − ∫₀^κ y dκ.

| plant | a | exact behavior (computed from the closed form before any run) |
|---|---|---|
| P1 | 1 | Clairaut, T ≡ 0. Branches: line y = Cκ + c²/C; envelope y = 2c√κ (y(1e-3) = 0.0189736660); hybrids leaving at κ₂ along y = cκ/√κ₂ + c√κ₂ (κ₂ = 1e-6: y(1e-3) = 0.3003); line y(1e-3) = 3.00003. Roots cross at κ_z, g = 0 there |
| P2n | 1 − ε | near miss, T = −εp². The orbit follows the line to κ_z, then hugs the envelope at constant relative gap g = ε (y(1e-3) = 0.018964186, y/envelope = 0.99950 at ε = 1e-3); no fold; case U |
| P2c | 1 + ε | fold, T = +εp². Cusp at p_f = C(2ε/(1+ε))^{1/r}, κ_f = c²/(a p_f²): κ_f/κ_z = 0.98665 (ε = 1e-3), 0.91468 (ε = 1e-2); case C |

ε ∈ {1e-2, 1e-3}. P2n shows that the rank-preserving root, not the root-switching line, is the solution when the orbit misses the envelope. Pass
criteria: A, R, S, L, W each agree with their closed form to 1e-12 (F and F′ on the grid, in κ), or are reported as stopped where the closed
form says they stop; the classes of §1.3 come out U/C/N as in the table; every branch of P1 is classified by closed-form comparison (LINE, ENV,
HYB(κ₂)); two different branches differ by at least 1e-6 at d = 1e-3, so the classification can fail.

### 1.5 Real runs

After the plants: A, R, S, L, W at the three points of #185 §5, the grid above, and `T̃` and g along the way. The pilot is one point with all of
them, timed, with stop conditions: 6 h wall clock per computation, W step below 1e-30, L steps above 2·10⁶. If the three points project past
24 h at my parallelism the projection and a reduced plan are posted first. One process at `nice -n 19`, `OMP_NUM_THREADS=1`, started with
`systemd-run --user --unit=nm-i345-...`, output line by line to a file; a second process only while the 1-minute load average is below 18.

### 1.6 Mutations (`--mutate=NAME`) and their predicted effects

| name | what it breaks | predicted effect (computed before the runs) | check that must fire |
|---|---|---|---|
| `rank-A` | A picks the root by rank instead of continuity | P1: A runs on the envelope, y(1e-3) = 0.0189737 against the line 3.00003; P2n: no change (rank = continuity there) | A = LINE on P1 |
| `c-sign` | plant c² → −c² | no touching point: the discriminant y² + 4κc² > 0, so the roots never meet and there is no envelope | touching point at κ_z within 1e-6 (P1) |
| `lift-sign` | −T → +T in X | dN/ds = 2N_{F″}T along L instead of 0. P1 unaffected (T ≡ 0); P2n, P2c: \|N\| leaves 1e-40 within the first steps | \|N\| ≤ 1e-40 along L (P2n, P2c) |
| `walk-order` | W order 40 → 6 at the same step | local error (h/ρ)⁷ = 0.25⁷ = 6e-5 per step | W vs closed form 1e-12 |
| `seed-root` | seed on the other finite root (F″ = R) | smooth branch away from the touching point, y = c²/C − Rκ = −0.00297 against the line 3.00003 at κ = 1e-3 | A vs closed form 1e-12 |
| `euler` | RK4 replaced by Euler in A and L | first order: error of order h per unit τ, at h = 1e-3 about 1e-3 | A, L vs closed form 1e-12 |
| `floor-up` | g_floor = 1e-2 | P2n (ε = 1e-3) leaves U | class U on P2n |

Real-run mutations are the `rank-A` and `lift-sign` rows applied at point 1: with `rank-A` A moves off W by more than 1e-12 if and only if the
rank-preserving root differs from the continuity root; with `lift-sign` L must leave N = 0.

### 1.7 What each outcome means for #203

* **U**, A and R equal W: rank continuity is the solution past η_κ; #203's rank follower is right.
* **U**, A equals W, R does not (or the reverse): the solution changes rank at the touching point; #203 must label by continuity, not rank.
* **C**: there is no solution below η_f; labels below η_f are labels of a non-solution.
* **N**: the continuation is a family; #203's labels hold for the member that is followed and for no other.

### 1.8 Acceptance

| | criterion (each can fail) |
|---|---|
| A1 | plants: every branch of P1, P2n, P2c classified as in §1.4; A, R, S, L, W agree with the closed form to 1e-12 on the grid |
| A2 | real points: A and S continue to d = 1e-3 and agree with W to 1e-12 on F and F′, or the disagreement is reported with the d where it starts; L agrees with W to 1e-12 |
| A3 | the class U, C or N of §1.3 is declared at each point with its measured g_min, κ at g_min and T̃ |
| A4 | every mutation of §1.6 fires its named check |
| A5 | \|N\| ≤ 1e-40·scale along every path; the crossing state reproduces #185 §5 (F″ to 7 digits: −5607.753422, −4547.849256, +4547.849256) |

## 2. Results

Not run yet.
