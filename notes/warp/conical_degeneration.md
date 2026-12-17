# Where the analytic conical members degenerate, and why closure cannot hold beyond

November 2026, issue [#374](https://github.com/nmoinvaz/negative-mass/issues/374). Script
[`conical_degeneration.py`](conical_degeneration.py), its stdout [`conical_degeneration_output.txt`](conical_degeneration_output.txt). It
continues [`conical_closure_eta0.md`](conical_closure_eta0.md) (#349: S = O₊ + O₋ is a nonzero real-analytic function near η = 0 on every
analytic member), [`conical_closure.md`](conical_closure.md) (#172) and [`conical_global.md`](conical_global.md) (#167, the forward map). It
imports `hats`, `pair`, `EB`, `printed_block` and `coord_O` from `conical_closure.py` unchanged and calls the binary of the crate
[`conical_global/`](conical_global/) (#167) unchanged. New code: a desingularized flow of N = 0 with the degenerations as events, the
scan of S, the checks.

Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**, **numerical evidence**, **conditional** (hypothesis named).

## Answer

**On all 188 members tested (#167's 100 and a grid of 88 (f, g)), on both sides of η = 0, the first degeneration is the end of the
real member itself: F′ = 0 occurs at no point of a member's real-analytic interval (it forces ∂N/∂F″ = 0), w² < 0 occurs at no real point of
N = 0 (**proved**), and S₁₁ = 0 occurs only as a tangential zero (w² = 0, no sign change), once on each of the 90 F → 0 sides
(**proved** given that these ends are F → 0 ends, which is **numerical evidence**) and on no other side
([`sigma_sign422.md`](sigma_sign422.md), #422, independently reviewed in #581).** The end is a fold of N
(∂N/∂F″ = 0: 102 sides), an F → 0 end (90), an a₃ → 0 end (F² = η² + 1: 112), another pole of F″ (6), or there is none up to |η| = 200 (66).
η_a was located by two routes that share no integrator: to 2.6e-12 at the 198 fold, F → 0 and other ends; to 7.0e-9 at the a₃ → 0 ends,
where the crate's own x* is the last step before its Taylor series overflows (not a locator output).

**Closure cannot hold beyond η_a on the real-analytic interval of a member, because S is meromorphic there and F′ = 0, S₁₁ = 0 are not
ends.** S = 4hE is a rational function of (η, F, F′, F″, F‴), F‴ is analytic where ∂N/∂F″ ≠ 0, so S is meromorphic on a complex
neighborhood of the interval where F is real-analytic; it is not identically zero near η = 0 (#349); hence its zeros are isolated and
closure fails on every open subset of the interval where the null pair is real (**proved**, §2). On the 376 sides S has 320 simple
zeros (one on every F → 0 and a₃ → 0 end, none on 46 of 51 fold ends, two on 25 of the 33 members that reach 200), no pole, and
vanishes on no interval (smallest |S|/scale away from a sign change 1.2e-2). The task's failure condition (S vanishing on an interval) did
not occur.

| question | answer | status |
|---|---|---|
| first η > 0 and η < 0 where a member degenerates (F′ = 0, S₁₁ = 0, w² ≤ 0, ∂N/∂F″ = 0), 188 members | the end of the member: fold 51, F → 0 45, a₃ → 0 56, other 3, none to 200 33 on each side; η_end from 5.0e-4 to 19.4; F′ = 0 and w² < 0 never occur (#422, **proved**); S₁₁ = 0 occurs once before the end on each F → 0 side, as a zero of even order of Σ at the zero of φ₂ = ηF′/F + 2/((η² + 1)(η² + 2)) (#422: **proved** for the class given an F → 0 end, located on the 90 sides by two routes), and on no other side (**proved**) | **numerical evidence** (two routes, §3); the sign of Σ **proved** (#422, independently reviewed in #581) |
| η_a to 1e-8 with an independent evaluation | fold, F → 0, other: 198 sides within 2.6e-12; a₃ → 0: 112 sides within 7.0e-9 (median 8.1e-14; 2 of them, one member and its mirror, (4, ∓30), the routes label differently, 7.5e-14 apart in η) | **numerical evidence**; `members_C` FAILS on those 2 labels |
| where F′ = 0 can occur | at no point of a member's real-analytic interval: N(η, F, 0, F″) = a₃F″³, so N = 0 gives a₃F″ = 0 and ∂N/∂F″ = 3a₃F″² = 0 (#422 Lemma A); Σ = −(FF″η)² there | **checked symbolically** (`f1_locus`); the consequence **proved** (#422, independently reviewed in #581) |
| S nonzero before η_a except at isolated points | 320 simple zeros on 376 sides, none on an interval, no pole; consistent with S meromorphic | **numerical evidence**; meromorphy **proved** (§2) |
| closure beyond η_a | fails on every open subset of the real-analytic interval of each member (F′ = 0, S₁₁ = 0 are not ends); beyond a fold the real curve turns back, beyond an F → 0 end F is not C¹; not decided past an a₃ → 0 end (a continuation exists at 3 points, #185) and past |η| = 200 | **proved** on the interval; the rest not covered |
| S near η = 0 on the 188 members | S = −8g(f² − 1)/η − 4g²(3f² + 5)/f to 5.7e-8 relative at η = 10⁻⁵/(1 + |g|), #349's series | **checked** (independent derivation, `near0`) |

[`eta_end.svg`](https://github.com/nmoinvaz/negative-mass-raw/blob/main/I374-mac/graphs/eta_end.svg): the end of each member against F(0) for g > 0
and g < 0 (f < 1 ends at folds for g > 0 and at F → 0 for g < 0; f > 1 at a₃ → 0 or none to 200).
[`S_along.svg`](https://github.com/nmoinvaz/negative-mass-raw/blob/main/I374-mac/graphs/S_along.svg): S η/(−8g(f² − 1)) along six members, with the zeros.

## 1. Definitions

At ρ = 1, with the own-Ricci hats of #172: h = η²F′²/2, S₁₁ = Σ/(4h) with the polynomial Σ = F′²η²(2FF″ − F′²η² + 2F′²) − (FF′ + FF″η + 2F′²η)²,
w² = −S₁₁/h = −Σ/(4h²). The pair of null covectors k, m = u_ρ(L₂ ± wL₁) is real where w² > 0, that is where Σ < 0 and h ≠ 0. The degenerations of
the issue:

| name | condition | effect |
|---|---|---|
| `F'=0` | F′ = 0 | h = 0, L₂ = (Z/h, Y/h, 1) has a pole |
| `S11=0` | Σ changes sign | L₁ = (S₀₁/S₁₁, 1, 0) has a pole; w² ≤ 0 where Σ ≥ 0 |
| `fold` | ∂N/∂F″ = 0 | F″ has a square-root branch point; the real member ends |
| `F->0` | F → 0, F′ → ∞, F ~ c(η* − η)^α, α = 2/(η*² + 4) (#167 §3) | F is not analytic; the real member ends |
| `a3->0` | F² − η² − 1 = 0 | a₃ = 2Fη²(F² − η² − 1) = 0: not a degeneration if F″ stays finite (#185 §5); here an end of the walks |

η_a is the smallest |η| of these; η_F is the end of the real-analytic domain (fold, F → 0, other pole of F″). The data say η_a = η_F on every side.

## 2. Closure beyond η_a (by hand)

**Lemma 1 (F′ = 0).** The coefficients a₂, a₁, a₀ of N = a₃F″³ + a₂F″² + a₁F″ + a₀ (#167 §1) carry the factors F′, F′², F′³. So
N(η, F, 0, F″) = a₃F″³ with a₃ = 2Fη²(F² − η² − 1), ∂N/∂F″ = 3a₃F″² there, and Σ(F′ = 0) = −(FF″η)² (`f1_locus`, **checked symbolically**).
Hence F′ = 0 at a point of a member with F″ ≠ 0 forces F = 0 or F² = η² + 1; with F″ = 0 it forces ∂N/∂F″ = 3a₃F″² = 0, a fold (or a constant solution). At a regular point
F′ ≠ 0, and where F″ ≠ 0 the pair is real on both sides of a zero of F′ (Σ < 0, w² → +∞). **Proved** (the identities are checked).

**Lemma 2 (S is meromorphic).** S = O₊ + O₋ = 4hE with E = Wd(L₂, L₂) + w² Wd(L₁, L₁) (#172 §1): w enters E only as w² = −S₁₁/h, and B (the
only place with w) is not in S. So S is a rational function of (η, F, F′, F″, F‴) with denominators h and S₁₁ (powers). F‴ = −(N_η + F′N_F + F″N_F′)/N_F″.
On the maximal interval J ∋ 0 where F is real-analytic with N_F″ ≠ 0 (the analytic member through (f, g), f ∉ {0, ±1}, g ≠ 0, #185 §3: N_F″(η = 0) = 2g²f(f² − 1) ≠ 0),
F extends holomorphically to a neighborhood U of J in ℂ with N_F″ ≠ 0, and S is meromorphic on U. **Proved.**

**Proposition.** Closure fails on every open subset V ⊂ J on which the pair is real (Σ < 0, h ≠ 0). *Proof.* Closure on V needs k ∧ dk = 0 and
m ∧ dm = 0 there (#162 §1), that is O₊ = O₋ = 0, so S = 0 on V. S is meromorphic on the connected set U and not identically zero (#349: ρ³S = −8g(f² − 1)/η + … near η = 0,
nonzero since f ∉ {±1}, g ≠ 0). A meromorphic function that vanishes on an open real interval vanishes identically. Contradiction. ∎
On an interval with Σ > 0 the pair is not real: R₃ is positive semidefinite of rank 2, not the difference of squares of two real covectors that
two real scalars with a Lorentzian kinetic form give. So F′ = 0 and S₁₁ = 0 are poles of S (or removable), and the argument crosses them; it stops where
F stops being real-analytic: at a fold, at an F → 0 end, at a pole of F″. η = 0 itself is a pole of S (#349), and the argument joins the two sides. **Proved**; it uses #349's
leading term (**checked symbolically**, `near0` is a numerical check of it on the 188 members).

Conditional corollary: a member with no end for η > 0 (the 33 members that reach 200, if their real-analytic interval is all of (0, ∞), which needs global
existence in the regime of [`conical_loglog.md`](conical_loglog.md)) has closure failing on every open subset of (0, ∞), with no limit F_∞ needed.

## 3. Routes

**A (own flow).** N = 0 is a curve in (η, F, F′, F″). The flow dη/ds = N₂, dF/ds = F′N₂, dF′/ds = F″N₂, dF″/ds = −(N_η + F′N_F + F″N_F′), N₂ = ∂N/∂F″, keeps N constant,
is the member's ODE up to the factor N₂, and is regular at N₂ = 0, so a fold is passed as a turning point, with no root tracking (the crate and #185 track roots).
It is normalized to unit speed in the weights max(1, |y|), integrated by scipy DOP853 (rtol 1e-13, atol 1e-16, step ≤ 0.01) with an attracting term
−20 N ∇N/|∇N|² (zero on the member): without it the flow is neutrally stable transversally to N = 0, and N drifted to 4e-4 and the states to 4e-3 at |g| ≥ 10 (run 01, README A3).
Events: F′ = 0 and Σ = 0 (non-terminal, all recorded), F = 0 and F² = η² + 1 (non-terminal), N₂ = 0 (fold), max(|F′|, |F″|) > 10¹², |η| = 200 (terminal), and
a κ end (|F² − η² − 1| relatively below 10⁻⁷ with |F″| > 100: F″ grows like ln there and the normalized flow slows; η_κ is the zero of κ(η) by a linear fit). A pole of F″ or F′ is located
by the zero of X/X′ (X = F, or F″ with F‴ from N): linear in η for any power law X ~ c(η* − η)^a; it is classified F → 0 if δ|F′|/F at that zero equals 2/(η*² + 4) to 10%.

**C (the crate).** `walkstate` chained on |η| = 10⁻⁶·1.02ʲ to 200 or the crate's singular end (Taylor steps of the implicit cubic, double-double, its Domb–Sykes locator, R ≤ 10⁻⁸): sign
changes of F′ and Σ bracketed on the grid and bisected to 10⁻¹³; S at 40 digits on the states by `pair` and `EB`; `scan_S` classifies each sign change of S by bisection as a zero (|S|/scale ≤ 10⁻⁶) or a pole.
What A and C share: N (the hats, equal to det_classify's N in `geom`), Σ, and the formula of S. What they do not: the integrators, the event detection, the end locators.

## 4. Planted truth and controls

The planted cases run first, through the same flow, locator and `scan_S` (`planted_*`): polynomial shifts F = f₀ + g₀η + a₂η² + a₃η³ with N = F″ − F″(η) whose zeros of F′ and
Σ, and S itself, are exact in sympy (a window of w² < 0 between two zeros of Σ; zeros and poles of S before and after it); a fold N = F″² − c²(η* − η) at 7/5; an F → 0 end F ~ c(13/10 − η)^{7/20};
a crossing of F² = η² + 1 by N = (F″ − G)(κF″² + 100) that is not an end; constructed arrays for the flat-interval detector.

| planted | exact | found |
|---|---|---|
| zeros of F′ (3 shifts) | 1/3, 1, … | ≤ 8.9e-16 |
| zeros of Σ, a window of w² < 0 | 0.098527436870268, 0.11955603070084 | 5.6e-17 |
| fold | 7/5 | 1.3e-15 |
| F → 0 end | 13/10 | 1.3e-14 |
| crossings of F² = η² + 1 (not ends) | 0.19091…, 1.41934…, 2.82518… | 2.1e-15 |
| S against sympy derivatives of u(x, ρ), 3 shifts × 8 points; zeros and poles of S through the window | numerator and denominator roots | 1.3e-14 of the scale; all matched |

20 controls, all exit 1 with their target checks failing and no other check failing (the planted and symbolic ones run all checks; the member ones the control subset of 12
member-sides, (2, ±1), (3, ±0.1), (0.6, ±3), (3, ±100) with the mirror partners, and the other checks; logs `ctl_01/`, `ctl_02/` in the raw folder). The computed effect of each, in its development run:

| control `--mutate=` | target | the change and its computed effect |
|---|---|---|
| `geom-sig`, `geom-n`, `f1l-coef` | `geom`, `geom`, `f1_locus` | Σ with a coefficient 1 for 2; N against `conical_N(c33=3)`; a₃ with 3/2 of its coefficient: the identities are false |
| `ev-f1`, `ev-sig`, `ev-fold`, `ev-kappa` | `planted_f1`, `planted_sig`, `planted_fold`, `planted_kappa` | the event functions F′ − 10⁻³, a wrong Σ, N₂ − 0.05, F² − η² − 1.01: places off by 1.0e-3, 1.1e-3, 2.8e-4, 2.2e-3 |
| `loc-q` | `planted_f0` | the F → 0 locator extrapolates F in place of F/F′: 3.7e-8 off (the bar is 1e-9) |
| `s-f3` | `planted_S` | the sign of F‴ in S: 2.2 of the scale off the exact S, the zeros at 0.1577, 0.2642, 0.5363 … in place of the exact ones |
| `an-run` | `planted_analyzer` | flat-run length infinite: the planted interval of zeros and the noise are not flagged |
| `real-state` | `members_C` | route A's F′ times 1 + 10⁻⁵: states differ by 1.0e-5 on all 12 sides (the bar is 1e-7) |
| `real-end` | `members_C` | route A's end shifted by 1e-6: 7 failures on 12 sides, 1.0e-6 off at the fold, F → 0 and other ends (bar 1e-8) |
| `real-f1`, `crate-f1` | `members_C` | an event |F′| − 0.05 in route A or in route C: a crossing at η = 9.8245 and 17.568 (members reaching η ~ 10) that the other route does not have |
| `real-stab` | `members_A`, `members_C` | route A without the attracting term: N drift 2.3e-4 and states 3.2e-3 off at (3, ±100) |
| `sym-mirror` | `members_A` | the minus side of (f, g) against the plus side of (f, g): all three mirror pairs differ |
| `scan-zero` | `S_scan` | S = 0 for |η| > 1: a flat run of 269 and 61 points on the members that pass η = 1 |
| `scan-pole` | `S_scan` | S changes sign at |η| = 1: a pole found there, at no F′ = 0 or S₁₁ = 0 event |
| `near0-term` | `near0` | the second term of #349's series with the other sign: 5.0e-6 to 5.0e-4 off (the bar is 1e-6) |
| `coord-u` | `coord_s` | k_t = α − βu: 4.2 of the scale off |

Three controls were replaced or retargeted after a development run and before being declared (raw README A4): `real-f1` as first written (F′ − 0.05) also broke the mirror pairs, `crate-sig` (a wrong Σ in
route C) was silent on the subset since Σ has no sign change on any member, and `real-stab` fires both route checks. Every control's development verdict is in the raw folder.

## 5. Checks of record

`conical_degeneration_output.txt` is the stdout of the run of record (raw `I374-mac/record/run_checks_02.log`) and of the controls. 14 checks, 13 pass; `members_C` FAILS.

| check | what it tests | result |
|---|---|---|
| `geom`, `f1_locus` | N of the hats = det_classify's; Σ polynomial; N(F′ = 0) = a₃F″³, Σ(F′ = 0) = −(FF″η)² | pass |
| `planted_f1`, `planted_sig`, `planted_fold`, `planted_f0`, `planted_kappa`, `planted_S`, `planted_analyzer` | §4 | pass |
| `members_A` | route A on 376 member-sides ends at a terminal event, N drift ≤ 1e-9, 208 symmetry pairs equal to 1e-9 | pass: worst drift 3.8e-13 |
| `members_C` | C against A: events, end kind, end η within 1e-8 + 3 bar (1e-6 + 3 bar at a₃ → 0), states at 20 points | **FAIL**: 2 sides, (4, −30) and its mirror (4, 30): C labels the end a₃ → 0, A labels it `other`; the ends agree to 7.5e-14. Events none, ends within 2.6e-12, states within (1.7e-12, 2.6e-12, 9.0e-12) |
| `S_scan` | no flat run on 376 sides; every sign change located and classified; poles at events | pass: 320 zeros, 0 poles |
| `near0` | S at η = 10⁻⁵/(1 + |g|) against #349's series on 188 members | pass: worst 5.7e-8 |
| `coord_s` | S from numerical derivatives of u(x, ρ) at 40 digits (no E, no B) at 36 points of 12 members | pass: worst 1.6e-38 of the scale |

The `members_C` failure is a label, not a location. A labels an end a₃ → 0 if F² − η² − 1 is relatively below 10⁻³ at its last state (|F″| = 10¹²), the crate if it is below 10⁻³ at its
last Taylor step (R ~ 10⁻⁸); at (4, ∓30) κ is on the other side of the threshold at one of them. Run 01 (the code of README A2) failed `members_A` and `members_C` on route A's accuracy; both
are in the raw folder (README A3), not hidden.

From the repository root, in the environment of [`setup.md`](../../setup.md), after `cargo build --release -j 2` in `notes/warp/conical_global`:

    python3 notes/warp/conical_degeneration.py --run-sides=plus  --out=plus.jsonl      # 188 member-sides, about 45 min, resumable
    python3 notes/warp/conical_degeneration.py --run-sides=minus --out=minus.jsonl
    python3 notes/warp/conical_degeneration.py --no-controls --records=plus.jsonl,minus.jsonl   # the checks, about 4 min
    python3 notes/warp/conical_degeneration.py --mutate=NAME      # one control, on the control subset of 12 member-sides

## 6. What the code proves, and what is assumed

Checked symbolically (sympy, exact): `geom` and `f1_locus`. The planted comparisons are against exact references. By hand: §2 (Lemma 2 and the Proposition rest on #349's leading term,
on #185 §3 for the analytic member, and on the identity theorem for meromorphic functions). Numerical evidence: every flow, every end, every zero of S.

Assumed: two real minimally coupled scalars with a Lorentzian kinetic form and any potential (#65's lemma); N from #65's D as in #159; a shift u = F(x/ρ) of class C³ with F‴ by implicit differentiation;
the members are the analytic family through (f, g), f ∉ {0, ±1}, g ≠ 0 (#185 §3); scipy 1.x, sympy 1.14.0, mpmath 1.3.0, the crate (multishoot 5.0.0, multisolver 0.3.0, multidouble 6.1.0).

Not covered: (1) beyond an a₃ → 0 end (112 sides): the member may continue analytically (#185 at 3 points); neither route continues, and η_F there is "not below η_κ"; (2) beyond |η| = 200 on the 66 sides without an end;
(3) a tangential zero of Σ or of F′: settled by #422 ([`sigma_sign422.md`](sigma_sign422.md)). F′ has no zero on J, Σ ≤ 0 at every real point of N = 0, and Σ vanishes on J only at the zero of φ₂ on a side with F(0)F′(0)η < 0 near 0 and |F(0)| < 1: once on each of the 90 F → 0 sides, located there by two routes to 1.5e-13. This corrects the Answer as first written, which said S₁₁ = 0 occurs on none of the 376 sides: sign-change events cannot see a zero of even order; (4) members off the grid and the F(0) = ±1 families
and the even solution (#349, conditional); (5) the F → 0 end with F″ not reaching 10¹² before the crate stops; (6) the shifts that are only C¹ at the ends; (7) closure beyond a fold on the other root of the cubic (a different member).

## 7. What `conical_closure_eta0.md`, `conical_closure.md` and `two_scalars.md` should now say

There is no separate warp README. Proposed text, not applied.

**`conical_closure_eta0.md`**, Answer table, the row "closure beyond η₁, analytic family": replace "η_a is where F, h or S₁₁ degenerate (not computed here)" with "S is meromorphic on the real-analytic interval of the member
(a rational function of η, F, F′, F″, F‴; F‴ analytic where ∂N/∂F″ ≠ 0), so F′ = 0 and S₁₁ = 0 are poles of S, not ends of the identity-theorem argument; the argument stops at the end of the real member
(a fold, an F → 0 end, a pole of F″), which on 188 members and both sides is also the first degeneration (#374, [`conical_degeneration.md`](conical_degeneration.md), **proved**; the ends **numerical evidence**)".
§5, "Not tested: the middle interval between |η| < η₁ and |η| > η₀" becomes "decided on the real-analytic interval of each member by #374; not covered beyond an a₃ → 0 end and beyond |η| = 200".

**`conical_closure.md`**, Answer table, add the row "closure on a member between η₁ and η₀ | fails on every open subset of its real-analytic interval, up to a fold, an F → 0 end or a pole of F″ (the first degeneration of
188 members and both sides) | **proved** from #349's leading term (#374)". §7, "Not tested: … the region η < η₁ on a member" becomes "…the continuation of a member past an a₃ → 0 end".

**`two_scalars.md`**, "Not covered", the conical bullet: after "closure fails on η > η₀ of every member (…)" add "and, on 0 < |η| < η_end of every analytic member through η = 0, up to its first degeneration (a fold, an F → 0 end, an a₃ → 0 end),
for the 188 members of #167's forward map and a grid, by the meromorphy of S ([`conical_degeneration.md`](conical_degeneration.md), #374, *proved* on the real-analytic interval, the ends *numerical evidence*);".

## 8. Record

Raw folder `I374-mac` of negative-mass-raw: README with the criteria written before any member run (amendments A1 to A3 and the failures of run 01 in it), `dev/` (planted baseline and controls, the control-subset records), `record/` (the member-side records of run 01 and run 02, the logs,
`run_checks_01.log`, `run_checks_02.log`, the controls in `ctl_01/`), `graphs/` (the plotting script, its vendored `data_graphs.py`, the two SVGs).
