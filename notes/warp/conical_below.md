# The conical ODE below its crossing of F² = η² + 1

December 2026, issue [#345](https://github.com/nmoinvaz/negative-mass/issues/345). Script [`conical_below.py`](conical_below.py), the check lines of its runs
[`conical_below_output.txt`](conical_below_output.txt) (made by the command in §3). It imports [`conical_eta0.py`](conical_eta0.py) (#185) and [`det_classify.py`](det_classify.py)
unchanged. Status words as in AGENTS.md. Raw output is in `negative-mass-raw/I345-dh610/`. Python 3.14.10, mpmath 1.3.0 (python backend),
sympy 1.14.0, numpy 2.5.4.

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

## 2. Changes after the design

Made while testing the engine on P2n (ε = 1e-2) and at the pilot. Each is a change of method, not of a threshold or an acceptance. The
last five rows (W projection, `--maxl/--maxt`, crossing states, output, `rank-A`) came after the plants and controls of record (commits 4c6595bb and
73265406); the plants were rerun in full at commit 2d1a1357 (§3.4).

| design | as run | why |
|---|---|---|
| A, R, S, L integrated with RK4 and step halving | Gragg–Bulirsch–Stoer (modified midpoint, Aitken–Neville in h², 16 columns at most), tolerance 1e-24 for A, R, S and 1e-40 for L, landing exactly on a grid value by taking d as the independent variable | a high-order extrapolation needs fewer evaluations than RK4 at 60 digits for a tolerance this small (not measured against RK4) |
| W: order 40, step 0.25 × radius | order 70, step 0.2 × radius, and a step is accepted only if \|N\|/scale ≤ 1e-44 at its end point, else h is halved | order 40 left an error of 1e-33 near the tangency on P2n, where the 12-coefficient root test overestimates the radius |
| L: X scaled by a constant | X scaled by √(d² + (d_t/10)²)/\|N_{F″}\|, with \|N_{F″}\| taken at the start of each BS step | the constant scale made N_{F″}/m₀ huge on P2n (5579 steps against 1430) |
| A, R, S state | (d, ΔF, ΔF′) with d = η_κ − η, root of the monic cubic by Newton from the last root, the other two by deflation, each polished; a step whose midpoints leave the real domain (a complex pair) is rejected | the cubic's roots are complex on one side of a fold; the real-domain restriction forces H ∼ √g near a near miss (P2n: H ≈ 0.01) |
| comparisons on F and F′ | on y = F′ − η/(2F), ΔF = F − F(s₀) and F″, all to 1e-12 relative | F and F′ carry the crossing value and hide the part that changes below it; y, ΔF and F″ are stricter than F and F′ |
| plants seeded at the crossing | the plant seed is the exact crossing state (κ = 0, p = C, y = c²/C); a real point is seeded at its `kappa_cross` state, stored in JSON beside the raw output | the closed forms start at the crossing |
| class N at the touching point | N_{F″} relative to its terms, ν = \|N_{F″}\|/(\|a₁\| + 2\|a₂F″\| + 3\|a₃\|F″²), replaces g in the test: ν < 1e-30 and T̃ < 1e-30. L stops as an equilibrium at ν < 1e-32 | two roots that differ by g are resolved only for g above √ε ≈ 1e-30 at 60 digits (their conditioning is ε/g), so g < 1e-30 cannot be measured; ν is good to 1e-58. g stays the measure in the U test (g ≥ 1e-20) |
| `walk-order` 40 → 6 at the same step | 70 → 6 with the residual test off | with the residual test on, a low order shows as a stall or the step cap, not as an error |
| `euler` replaces RK4 | Euler replaces BS in A and L | RK4 is no longer used |
| controls | each mutation runs with `--only` and `--methods` on the plant that §1.6 names; the control passes when every named check prints `[FAIL]`; other checks that fail are listed | |
| root of A, R, S at a step | the root nearest the value extrapolated (quadratic, through the last three accepted states) to the step's d, not nearest the last root | the last root is a step behind when the roots are 1e-8 apart at the touching point of P1 |
| a pair of roots closer than 1e-8 (relative) | read as its mean, real or complex (a complex pair whose imaginary part is below 1e-8\|x\| is read as a double root); each use is counted (`nwin`, `dead`) and reported | the BS state error of 1e-24 puts the roots of an exact double root on both sides of the discriminant within a window ∼3e-20 wide in d; without the reading A and R stop at P1's touching point. A near miss with g ≥ 1e-8 is unaffected |
| root solver | Newton from the extrapolated root, then a critical-point fallback (the critical point of the cubic nearest the hint, the pair at its distance √(−2G/G″)) when Newton does not meet the step or residual test | Newton does not converge at a double root |
| L step floor | `hmin` 1e-45, not 1e-20 | the approach to an equilibrium has H ∝ the distance to it; at 1e-20 L stopped at d = 1e-8 − 3e-27 on P1 |
| stop of a computation | `--slow` accepted steps without reaching the next grid point (default 4000, 250 for P1) or `--wall` seconds (default 6 h) ends it as `slow`, reported with its d | R and S past P1's touching point crawl: the envelope is a singular solution (field ∝ √(y² − 4κc²), not Lipschitz at g = 0), so R reached only d = κ_z(1 + 3.3e-6) in 250 steps (H ∼ 1e-8 in τ, where dd/dτ ∼ 4e-8) |
| `P1:R-branch` | R passes if it ends on the envelope or stops as `slow` at the touching point (within 1e-3 of κ_z) after following the line to it; `P1:A-branch` still needs the line to d = 1e-3 | the prediction in §1.4 (R on the envelope) cannot be measured at g = 0. Rank-following switches off the line there (the rank root is the line's root before κ_z and the other root after), and the check fails if R stays on the line past κ_z, so it can fail |
| W state after an accepted step | F″ is projected onto N = 0 by one Newton step when \|N/N_{F″}/F″\| < 1e-30 (the residual before the projection is the one tested and reported) | the series seeded at the previous end point carries that point's residual forward, so the accepted residuals climbed to the 1e-44 cap and W stalled at d = 1.5e-4 at point 1 (raw: `real/real1_W_stall_before_projection.txt`) |
| stop of L and A, R, S | `--maxl` (default 40000 steps, 2·10⁶ for the real points) and `--maxt` (60000, 2·10⁶) | the pilot needed 36030 L steps and 16877 A and R steps |
| crossing states from the binary of #167 | the crossing states come from `kappa_cross` of `conical_eta0.py`, as imported; the binary of `conical_global/` and cargo are not used | the design header said the binary would give the crossing states; `kappa_cross` already returns them at 60 digits and matches #185 §5 |
| output of a real point | each method's result is written as JSON as soon as it ends; W and L also write the least g, a thinned trace (d, g, κ, y, T̃) and the last state; from commit 9ac99b0a on, and for S and WS from the commit of the end-state change | a run of hours should not lose a finished method |
| `rank-A` | observed as a stall of A at κ_z on P1 (label \`LINE (to d = ...)\`), not as a run along the envelope | §1.6 predicted a run on the envelope; the envelope is a singular solution (row above) and a rank-following root pick reaches it only at g = 0, where the rank root switches. The check named in §1.6 (A = LINE on P1) fires either way |

Real points: findings (agreement of A, R, S, L with W, the class) print as `[RESULT]` and are not counted as failed checks; the checks
(crossing state, \|N\| along W and L, L against W) print `[PASS]` or `[FAIL]`.

## 3. Results

Status word for every statement below: *numerical evidence* (60-digit computations; a floor on a computed gap is not an
enclosure). The check lines and the d-grid lines of the raw outputs, and the end states of the S and WS runs, are
collected by

    RAW=~/Source/negative-mass-raw/I345-dh610
    for f in plants_final/P1 plants_final/P2 controls_final/controls real/real1_WLARS real/real1_WAS real/real2_WLARS real/real2_AS \
             real/real3_WLARS real/mut_rank-A_real1 real/mut_lift-sign_real1; do
      echo "### $f.txt"; grep -E '^(==|\[|[0-9]+ of |exit|    [A-Z]+ d +[0-9.e-]+ y |    [A-Z]+ d = 0.001:)' $RAW/$f.txt; done > conical_below_output.txt
    for f in real1_S real1_WS real2_S real2_WS; do echo "### $f.json"; jq -c '{reason,end}' $RAW/real/$f.json; done >> conical_below_output.txt

run from `notes/warp`; the complete outputs, the JSON per computation and the logs are in the raw folder. Code commits:
plants and controls at 2d1a1357 (the final code); real point 1 (W, L, A, R, S) at ff09a3fc and points 2 and 3 at
9ac99b0a. These differ from 2d1a1357 only in what is written to the JSON (the commit diffs add the trace, `gmin` and
`end` fields, nothing in the methods). `real1_WAS` (W, A, S) and `real2_AS` (A, S) were rerun at 2d1a1357 for the traces
and the end states of S and WS. Point 3 has no `end` for S and WS and no rerun: it is point 2 with F → −F (§3.2). The
plants of record (4c6595bb, 9 of 9 and 30 of 30) and controls of record (73265406, all 7 fire) are in the raw folder
too. The code between them and 2d1a1357 differs in W (the projection of §2) and in the dumps.

### 3.1 Answer

At each of the three points of #185 §5 the exact orbit passes the touching point of the leading-order reduction as a
**near miss, class U**: the two roots of the cubic in F″ that meet at leading order stay apart by a relative gap whose
least value is g_min = 1.7585e-4 (point 1) and 2.9051e-4 (points 2 and 3), with T̃ = 4.4e-5 and 7.3e-5 there, and L
never meets N_{F″} = 0. L, W, A and R all reach d = 1e-3 and agree to 1.7e-22 or better (L to 1.6e-42). So F(η) is
unique on [η_κ − 1e-3, η_κ] among solutions with continuous F″, and it is the rank-preserving root, which is also the
continuity root. A switch to the neighboring root at the least gap gives a C¹ path, not a continuation of F: it stops at
d = 3.30e-5 (point 1) and 4.74e-5 (points 2, 3), where κ is again near 0 (§3.3).

### 3.2 The three points

| | point 1 | point 2 | point 3 |
|---|---|---|---|
| (F(0), c) | (1.5, 3000) | (2, 3000) | (−2, −3000) |
| crossing η_κ | 1.1000625343815712793 | 1.7085396557320796262 | 1.7085396557320796262 |
| F″ at the crossing (#185) | −5607.75342219 | −4547.84925631 | +4547.84925631 |
| touching point d_t = κ_z/η | 3.47942e-9 | 9.66057e-9 | 9.66057e-9 |
| **class** | **U** | **U** | **U** |
| g_min (W; L) at d | 1.7585e-4 at d = 3.4989e-9; L 1.758e-4 | 2.9051e-4 at d = 9.7412e-9; L the same to 6 digits | as point 2 |
| κ and T̃ at g_min (W) | 3.8487e-9, 4.396e-5 | 1.6641e-8, 7.261e-5 | as point 2 |
| g at d = 1e-3 | 0.0873 | 0.0870 | as point 2 |
| max \|N\|/scale along W; L | 7.0e-45; 1.3e-43 | 1.6e-45; 6.2e-45 | as point 2 |
| L against W, 8 grid points | 4.7e-43 | 1.6e-42 | as point 2 |
| A against W; R against W | 3.7e-23; 3.7e-23 | 3.9e-23; 1.7e-22 | as point 2 |
| S stops at | d = 3.298e-5 | d = 4.744e-5 | as point 2 |
| S against a walk from its switch state, to S's stop | 6.1e-22 | 3.4e-22 | as point 2 |
| steps (time): W | 329 (123 s) | 239 (64 s) | 239 (63 s) |
| L | 36030 (4697 s) | 19818 (2745 s) | 19818 (2846 s) |
| A; R | 16877 (883 s); 16877 (802 s) | 11686 (781 s); 11326 (536 s) | 11686 (589 s); 11326 (594 s) |

Point 3 is point 2 with F → −F; the walk gives the same numbers with the signs of F, F′, F″, y flipped, and every number
above agrees with point 2. The crossing states reproduce #185 §5 to the digits of its table. A and R have different step
counts at point 2 and the same at point 1, and agree with W in all three.

Point 1 along the orbit (W; L and A and R print the same columns to the digits shown, `conical_below_output.txt`). The
orbit follows the line y = Cκ + c₁²/C until the touching point, and the envelope y = 2c₁√κ after it:

| d | 1e-10 | 1e-9 | 1e-8 | 1e-7 | 1e-6 | 1e-5 | 1e-4 | 1e-3 |
|---|---|---|---|---|---|---|---|---|
| y / line | 1.0000103 | 1.000083 | 0.875458 | 0.360873 | 0.117933 | 0.0376661 | 0.0121762 | 0.00413217 |
| y / envelope | 3.0342 | 1.2008 | 1.000254 | 1.0008036 | 1.0025442 | 1.0080775 | 1.0258696 | 1.0853038 |
| g | 1.0 | 1.0 | 2.972e-4 | 9.394e-4 | 2.965e-3 | 9.325e-3 | 2.899e-2 | 0.0873 |
| T̃ | 5.43e-6 | 1.57e-5 | 7.43e-5 | 2.35e-4 | 7.42e-4 | 2.34e-3 | 7.29e-3 | 2.20e-2 |

From the touching point on, g ≈ 2.97√d at point 1: g/√d is 2.97 at d = 3.5e-9, 2.97 at 1e-8 and 1e-7, 2.96 at 1e-6, then
2.95, 2.90 and 2.76 at 1e-5, 1e-4 and 1e-3. At point 2 it is 2.94 at d = 1e-8. g_min is this curve's value at the
touching point: g_min/√d_t = 2.98 and 2.96. Two points, no derivation (§3.7).

Graph of g against d, points 1 and 2 (point 3 coincides with 2):
[gap_scan.svg](https://github.com/nmoinvaz/negative-mass-raw/blob/main/I345-dh610/graph/gap_scan.svg), script and data
beside it in the raw folder.

### 3.3 The root-switched path S

S follows A up to the least root gap, then takes the neighboring root. It starts from a state of the solution with F″
changed by the gap (g = 1.76e-4 at point 1), so F is C¹ and F″ jumps there. It differs from W by 90.3 (point 1) and 44.5
(points 2, 3) in relative terms at d = 1e-8, and a walk started from its switch state (WS) agrees with it to 6.1e-22 and
3.4e-22 up to S's stop. S and WS stop at the same d. The state at the stop (`end` in `real{1,2}_S.json`,
`real{1,2}_WS.json`; point 3 has none):

| | d at the stop | κ, S | κ, WS | \|F″\|, S | \|F″\|, WS | a₃, S |
|---|---|---|---|---|---|---|
| point 1 | 3.2984e-5 | 3.1e-22 | 2.8e-17 | 7.4e55 | 9.6e40 | 1.1e-21 |
| point 2 | 4.7436e-5 | 4.5e-22 | 5.1e-17 | 2.0e56 | 1.5e41 | 5.3e-21 |

κ and a₃ go to 0 again while F′ and F″ diverge. That fits a turning point of η on the switched orbit, which the
d-parametrized runs cannot pass; it was not followed further. So the switched path gives no F(η) past these d, while the
continuity root reaches d = 1e-3.

### 3.4 Plants and controls

| | commit 2d1a1357 | commit of record (4c6595bb, 73265406) |
|---|---|---|
| P1 (Clairaut, class N) | 9 of 9 checks pass, 69 s | 9 of 9, 89 s |
| P2n, P2c at ε = 1e-2, 1e-3 | 30 of 30, 2588 s | 30 of 30, 3107 s |
| controls (7 mutations) | all 7 fire, 739 s for the slowest (`floor-up`) | all 7 fire |

P2n: A and R equal the closed form to 5.2e-24 (ε = 1e-2) and 1.7e-22 (ε = 1e-3), W to 2.7e-44 and 1.5e-42, L to 1.7e-42
and 6.3e-42; class U with g_min = ε. P2c: L folds and W stalls at the closed-form d_f (9.14678981254437e-9,
9.86646796527536e-9), A and R stall there; class C. P1: W and A follow the line, R, S and WS stop at d = 1.0e-8, the
touching point (§2), L stops there as an equilibrium (N_F″ relative 5.8e-35, T̃ = 0), class N. The real-run mutations at
point 1: `lift-sign` makes L fold at d = 3.47e-9 (class C), \|N\|/scale 4.8e-5 and L against W 2.8e-5, so `L-Nres` and
`L-vs-W` fail; `rank-A` leaves A equal to W (3.7e-23, 16877 steps as in the unmutated run), because the rank root and
the continuity root coincide on a near miss. The same mutation stops A on P1, so `A = R` at the real points is a
statement that could have failed.

### 3.5 What it means for #203

Case U with A and R equal to W (§1.7): rank continuity is the solution on [η_κ − 1e-3, η_κ] at the three points, so
#203's rank follower is right there, and its labels on that stretch are labels of the solution. Past d = 1e-3 (toward η
= 0) nothing here applies. #203's plateau of relative root gap 3e-6 to 4e-4 contains the g_min found here.

### 3.6 Cost

One process at `nice -n 19` per computation, load 15 to 25 on the host. Real points: 6721 s (point 1, five
computations), 4311 s (point 2), 4287 s (point 3). L dominates (36030 steps at point 1: the step is limited by the width
of the near-miss feature, which narrows as g falls). The pilot projected about 6 h for three points; the three runs took
15319 s (4.3 h) of process time together. Plants rerun: 2657 s; controls rerun: about 800 s.

### 3.7 Discrepancies and limits

* **#185 reads the orbit as tangent to the discriminant at the touching point.** At leading order it is. The exact orbit
  misses it by g_min = 1.76e-4 and 2.91e-4. Not a contradiction; the word "tangent" is the leading-order reading.
* **§1.6 predicted `rank-A` on P1 as a run on the envelope.** It is a stall at the touching point (§2). The check named
  there fires.
* **All computations share the equation.** W, L, A, R and S use the cubic N and its partials from
  `det_classify.conical_N(c33=2)` through `conical_eta0.py`; the plants replace only the coefficients. An error in N is
  in all of them, and the reproduction of #185's F″ at the crossing uses the same N. No check here is independent of N.
* **Uniqueness is among solutions with continuous F″.** At a state with distinct roots there are C¹ solutions that
  switch root anywhere (S is one); they are not C² and are not counted.
* **g is a computed gap**, sampled at every accepted step of L and W; the step size follows the feature, but this is not
  an enclosure.
* d is measured from the crossing to 1e-3 only. §3.1 says nothing below that.
* The S/WS label `differ` in the output is the line's wording for "S stops before the last grid point"; the values agree
  to the numbers in §3.3.
* The g/√d law is read off two points (point 3 is point 2).

### 3.8 Acceptance (§1.8)

| | verdict | where |
|---|---|---|
| A1 | met | plants of record and at 2d1a1357: P1 9 of 9 (class N), P2 30 of 30. Against the closed form: W to 1.5e-42, L to 6.3e-42, A and R to 1.7e-22, S against a walk to 1.5e-22 |
| A2 | met for A, R and L; S reported | A, R and L reach d = 1e-3 and agree with W to 1.7e-22 and 1.6e-42. S differs from W from d = 1e-8 (relative 90.3, 44.5) and stops at d = 3.30e-5, 4.74e-5 (§3.3) |
| A3 | met | class U at all three points, with g_min, κ and T̃ in §3.2 |
| A4 | met | all 7 controls fire at 73265406 and at 2d1a1357. At point 1, `lift-sign` fires `L-Nres` and `L-vs-W`; `rank-A` does not change A (§3.4) |
| A5 | met | max \|N\|/scale 1.33e-43 (L) and 6.96e-45 (W) at point 1, smaller at point 2; crossing F″ −5607.75342219, −4547.84925631, +4547.84925631 |

### 3.9 Recommended tasks

Filed by the coordinator, not by this run; the closing comment on #345 lists them with their acceptance criteria.

## Coordinator's review (#345)

Lighter review on the Mac (Python 3.14.7, mpmath 1.3.0 with the Python backend, as on dh610): the declared plant once,
one mutation, and the W walk at point 1, which carries the class and g_min. The script, its output and the raw files
are unchanged.

| run | result |
|---|---|
| `--only=P1` | exit 0, 9 of 9 pass, as in the record |
| `--mutate=c-sign --only=P1 --methods=L` | exit 1: `P1:L-touch` fails (L done at d = 1e-3, touching point −1e-8), as declared in §1.6 |
| `--only=real1 --methods=W` from raw `s0/` | exit 0, 329 steps, max \|N\|/scale 6.96e-45. Every field of `real1_W.json` equals the stored file except the wall time (101 s against 100 s): all records, g_min = 1.75853e-4 at d = 3.49890e-9, and the end state at d = 1e-3 |

**Verdict.** The class U result at point 1 and the reproduction of #185's F″ hold on a second machine, digit for digit.
Points 2 and 3, and A, R, L and S, were not rerun. All six computations share the cubic N, as §3 says, so this
review does not check N either; recommended task 4 does.

Commands: raw `I345-dh610/mac_review/run_review.sh`.
