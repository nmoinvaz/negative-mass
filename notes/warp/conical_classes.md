# The conical ODE's algebraic class at F(0) = 0 and its F ~ η^(−2/5) class, integrated

November 2026, issue [#346](https://github.com/nmoinvaz/negative-mass/issues/346). Script [`conical_classes.py`](conical_classes.py), its stdout
[`conical_classes_output.txt`](conical_classes_output.txt); it imports [`conical_eta0.py`](conical_eta0.py) (#185) unchanged. It integrates two of the
balances of [`conical_eta0.md`](conical_eta0.md) §2 that #185 left as balances. Status words as in AGENTS.md: **proved** (by hand), **checked symbolically**,
**numerical evidence**, **conditional**. Nothing here is certified. Every number below is in the output file.

## Answer

**Both classes are integrated and agree with their balances. The algebraic class at f = 0 is a saddle, so it is one isolated orbit per sign, found by shooting; the F → ∞ class is an open set of orbits.**
On branch II (B = 0, the terms η²N₂ + η⁴N₄ dropped), shooting on P₀ at F₀ = 0.5, 0.25, 0.1 and −0.25 gives orbits whose F, P, Q are within 0.55 % of (3/2)T^(−1/2), (3/4)T^(−3/2) and (9/8)T^(−5/2)
at T = 10⁵, and five starts with F → ∞ have F/(cη^(−2/5)) = 1 to 1e-5 at T = 10⁵. A balance with the exponent −1/3 in place of −1/2 (−2/5) misses by a factor of 7 (and by e^(6.7·10³)).

| question | answer | status |
|---|---|---|
| class 1 (f = 0), the leading system φ_σ = φ/2 − π, π_σ = (3/2)π − √(2φπ³) (F = φT^(−1/2), P = πT^(−3/2), σ = ln T) | fixed point (3/2, 3/4), Jacobian eigenvalues 3/4 and −1: a saddle; c and γ equal `conical_eta0.regime_alg` | **checked symbolically** |
| one orbit per sign | with ρ = 1/T the exact branch II is a smooth autonomous system in (φ, π, ρ) near (3/2, 3/4, 0) with eigenvalues (3/4, −1, −1); the stable manifold theorem gives a 2-dimensional stable manifold, which is the one orbit of the (F, P) plane up to the shift of T | **proved** (by hand; independently reviewed in #459, [`review_conical_classes459.md`](review_conical_classes459.md)), for B = 0 only |
| class 1 orbits, F₀ = 0.5, 0.25, 0.1, −0.25 at t₀ = −13.8 | F, P, Q over the balance at T = 10⁵: 0.99994, 0.99984, 0.99974; 0.99982, 0.99947, 0.99913; 0.99889, 0.99669, 0.99451; −0.25 is the mirror of 0.25 to the last bit. Worst 0.55 % (F₀ = 0.1, Q). The deviation falls as 1/T (table below) | **numerical evidence** |
| the two sides of the separatrix (F₀ = 0.25) | small P₀ (I = F³/P = 15): #185's class F − f ~ c/\|ln η\|, f_∞ = 0.1505, P T²κ/4 = 1.0000 at T = 10⁸; large P₀ (I = 1.5): the fold D = 0 at T = 91.0 (information line, not a check) | **numerical evidence** |
| class 2, F → ∞, in (u, ε) = (P/F, F^(−2)) | fixed point u* = −2/5, ε = 0; u_t has slope +1/2 there and ε_t = (4/5)ε; p = 2/5 is the root of `regime_big` | **checked symbolically** |
| an open set of orbits | the fixed point is a source in t (eigenvalues 1/2, 4/5 > 0) of a smooth system, so it is a sink as t → −∞ and every nearby orbit approaches it | **proved** (by hand; independently reviewed in #459), for B = 0 only |
| class 2 orbits, five starts (F₀, u₀) at t₀ = −13.8 | all five reach T = 10⁵; u = −0.400000000, v = 0.160000000; F/(cη^(−2/5)) − 1 = 6.0e-8, −1.9e-6, 4.9e-7, 2.4e-7, −9.6e-6 at T = 10⁵ (c read at T = 40) | **numerical evidence** |
| c in class 2 | the balance fixes p only; c is the translation constant of the autonomous system, so it is free (ln c from −2.9 to −5.3 over the five starts) | by autonomy |
| dropped terms | \|E(F, P, Q; s = e^(2t))\| over the sum of its monomials is at most 3.0e-13 at 12 sampled states with T ≥ 13.8 | **numerical evidence** |

The orbits are orbits of the autonomous branch II. The η²N₂ + η⁴N₄ terms are measured (≤ 3e-13 of the leading terms at T ≥ 13.8, and e^(−2T) below), not carried; that they do not change the classes in the full equation N = 0
is not shown (**conditional** on that smallness, and on H_EL of #185 for the completeness of the table). Nothing here says that an orbit of #167's family reaches either class: #185 found that its inward walks arrive on the other root of B
(Q < 0), and class 1 lives on Q > 0.

## 1. What is integrated

t = ln η, T = −t, P = F_t, Q = F_tt; branch II is B = (F² − 1)Q² + 2FP²Q + 2FP³ + 2P⁴ = 0, Q = (FP² + sr √D)/(1 − F²), D = P³(F²P + 2(1 − F²)(F + P)). `symbolic` derives B from N itself (N₀/(−2A), equal to #185's B) and the leading
systems from it: the x⁰ part of Bx¹⁰ for F = φ/x, P = π/x³, Q = q/x⁵ (x = √T) is 2φπ³ − q²; B/F⁴ = (1 − ε)v² + 2u²v + 2u³ + 2u⁴ for class 2.

Class 1 uses sr = +1 for F > 0 (Q > 0) and sr = −1 for F < 0. The saddle is found by bisection on P₀ at fixed (F₀, t₀ = −13.8) between I = F³/P = 15 and I = 1.5; a shot ends at the first of the fold D = 0, I leaving (1, 20), or T = 10²⁰
(atol 1e-50). The bracket ends fall on different sides and leave the band at T ≥ 7·10¹⁸, so P₀ is resolved to the depth of the shooter (46, 44, 43, 44 bisections). Two integrators share only the formula for Q: `walk_t` (DOP853 in t) and `walk_sigma`
(Radau in σ = ln T on X = FT^(1/2), Y = PT^(3/2)); they agree on F at T = 10⁵ to 5.8e-12, 9.8e-13, 1.5e-13 and 9.8e-13.

Class 2 uses sr = −1 (the root continuous through F = 1) and the coordinates λ = ln F + (2/5)t, δ = u + 2/5, because ln F reaches 4·10⁴ at T = 10⁵ and F itself would be e^(4·10⁴). δ_t is evaluated without the cancellation of v − u² (the plain form has a 1e-17
floor that collapses the step size past T ≈ 40). The (F, P) orbit to T = 30 agrees with the (λ, δ) orbit to 4.6e-13, 6.8e-13, 5.6e-13, 1.5e-13 and 3.1e-13.

## 2. Class 1: the ratios to the balance

Ratio of F, P, Q to (3/2)T^(−1/2), (3/4)T^(−3/2), (9/8)T^(−5/2) along the shot orbits (the sign flipped for F₀ = −0.25, which equals F₀ = 0.25):

| F₀ | P₀ | T = 10³ | T = 10⁴ | T = 10⁵ | T = 10⁶ | T = 10⁷ |
|---|---|---|---|---|---|---|
| 0.5 | 3.50628099825e-2 | 0.99809, 0.99609, 0.99530 | 0.99960, 0.99898, 0.99848 | 0.99994, 0.99984, 0.99974 | 0.99999, 0.99998, 0.99996 | 1.00000, 1.00000, 1.00000 |
| 0.25 | 3.65842548959e-3 | 0.98614, 0.96068, 0.93700 | 0.99838, 0.99533, 0.99241 | 0.99982, 0.99947, 0.99913 | 0.99998, 0.99994, 0.99990 | 1.00000, 0.99999, 0.99999 |
| 0.1 | 2.24037543134e-4 | 0.90749, 0.74848, 0.61794 | 0.98927, 0.96832, 0.94793 | 0.99889, 0.99669, 0.99451 | 0.99989, 0.99966, 0.99944 | 0.99999, 0.99997, 0.99994 |

Each triple is F, P, Q. #459's review found that the two −1 eigenvalues form a Jordan block (q_ρ = 153/64 ≠ 0), so the
deviation has a (ln T)/T term, with coefficient −153/112 on φ (−0.9107 on the F ratio). The printed F₀ = 0.5 ratios fall by
4.8 and 6.7 per decade, and their slope matches −0.9107. The sentence that follows, kept as written, misreads this as 1/T.
The deviation shrinks by a factor of 10 per decade of T (the graph has slope −1, [`conical_classes_convergence.svg`](https://github.com/nmoinvaz/negative-mass-raw/blob/main/I346-rpi5/graph/conical_classes_convergence.svg) in the raw folder). The T-translation of the autonomous system gives a term of that form;
the other O(1/T) terms of the balance are not computed here, so the coefficient is not compared.

## 3. Class 2: the five starts

| (F₀, u₀) | ln c at T = 40 | F/(cη^(−2/5)) − 1 at T = 10⁵ | v/(4/25) − 1 | p from F over [10⁴, 10⁵] | decay of δ over T ∈ [20, 30] |
|---|---|---|---|---|---|
| (3, −0.4) | −4.410104841 | 6.0e-8 | 2.2e-16 | 0.400000000 | e^(0.4843 t) |
| (3, −0.2) | −5.016661183 | −1.9e-6 | 2.2e-16 | 0.400000000 | e^(0.4948 t) |
| (10, −0.6) | −2.912095388 | 4.9e-7 | 2.2e-16 | 0.400000000 | e^(0.5017 t) |
| (1.5, −0.4) | −5.067012297 | 2.4e-7 | 2.2e-16 | 0.400000000 | e^(0.4858 t) |
| (5, −0.1) | −5.296577643 | −9.6e-6 | 2.2e-16 | 0.400000000 | e^(0.4712 t) |

c(T) = Fη^(2/5) is constant to the same amount at T = 10², 10³, 10⁴, 10⁵. The decay of δ is close to the η^(1/2) of the linearization (0.47 to 0.50); the spread is not analyzed. What is compared is the exponent, u → −2/5; the ratio at T = 10⁵ is then constant by
construction once δ has died, so it is not an independent test of c, which the balance does not predict.

## 4. Checks and controls

Seven checks pass in the run of record (`python3 notes/warp/conical_classes.py` from the repository root with the project's Python; 39 s, then the ten controls, 63 s, exit 0). The planted cases ran first:

| planted | what | result |
|---|---|---|
| `planted_iia` | #185's class F − f ~ c/\|ln η\| through `walk_t` and `walk_sigma`, T = 4·10⁵ | the nine printed ratios of #185 agree to 4.2e-5 (P T²κ/4 = 0.9995, 0.9979, 0.9997; c ratio 0.9992, 0.9969, 0.9996; worst deviation 0.0031); the integrators agree to 2.5e-13 |
| `planted_selfsim` | the shooter on F_tt = √(2FP³), exact orbits F = (3/2)(T + T₀)^(−1/2) | P₀ equals (2/9)F₀³ to 2.0e-14 and 4.4e-16; F at T = 10⁵ to 1.8e-12 and 6.9e-13 |
| `planted_big` | the class-2 extraction on δ_t = δ/2 | ln c to 1.8e-15, rate 0.500000000 |

The first development run of `planted_selfsim` failed its declared thresholds (P₀ off by 1.5e-8, F by 1.6e-6) because the shooter stopped when the midpoint survived T = 10¹²; the saddle then leaves P₀ unresolved at that level. The shooter depth was raised (T = 10²⁰), the thresholds
were not changed (raw `I346-rpi5`, README A2).

Each control changes one input and fires on its target only:

| control `--mutate=` | change | effect | target |
|---|---|---|---|
| `sym-b` | B with 3FP³ | fixed point (√6/2, √6/4) against c = 3/2 | `symbolic` |
| `pl-root` | sr = −1 in the planted class | all three orbits stop at F = −1, T = 57 to 443 | `planted_iia` |
| `pl-coef` | F_tt = √(3FP³) | P₀ off by 0.5 | `planted_selfsim` |
| `pl-exp` | fit exponent 1/3 | ln c off by 6.7e3 | `planted_big` |
| `alg-exp` | balance cT^(−1/3) | F ratio 0.147 at T = 10⁵ | `alg_class` |
| `alg-coef` | c = 1 in place of 3/2 | ratios 1.4999 | `alg_class` |
| `alg-root` | the other root sr | no separatrix: both bracket ends fold-side | `alg_class` |
| `big-exp` | balance cη^(−1/3) | ln ratio 6.7e3 | `big_class` |
| `big-root` | sr = +1 | u → 0, ratio −1.000 | `big_class` |
| `drop-s` | s = e^t in place of e^(2t) | residual 2.9e-7 | `dropped` |

Assumed: N from #65's D as in #159 (through #185); H_EL for the completeness of the table; the dropped terms being small (measured). Not covered: whether either class occurs in the full N = 0 solution with the η² and η⁴ terms; whether any orbit of #167's family reaches
a class; periodic orbits and flat or oscillating approaches (H_EL); the log-type growth balances of #185.

Raw folder `I346-rpi5` of negative-mass-raw: README with the criteria written before the runs of record (and amendments A1 to A3), the development runs `dev/`, the runs of record `record/run_01` to `run_03`, and `graph/`.

## 5. What `conical_eta0.md` should now say (proposed; not applied)

Answer table, row "f = 0": "p = ½ (F ~ √η, branch A) or an algebraic class F = ±(3/2)T^(−1/2); no other p. The algebraic class is a saddle of the leading system (eigenvalues 3/4 and −1), one orbit per sign, the separatrix between F − f ~ c/\|ln η\| (f > 0) and the fold; shooting
on P₀ gives F, P, Q within 0.55 % of the balance at T = 10⁵ (#346)" with status "**checked symbolically**; **conditional** on H_EL; orbit of branch II **numerical evidence**, its existence **proved** (by hand, stable manifold)".

Answer table, row "F → ∞": "F ~ cη^(−2/5), c free (translation); an open set of orbits (a sink as t → −∞ with rates η^(1/2), η^(4/5)); five starts reach T = 10⁵ with F/(cη^(−2/5)) = 1 to 1e-5 (#346); not regular" with status "**checked symbolically**; orbits **numerical evidence**".

§2, last paragraph: replace "The classes at f = 0 (algebraic), F ~ η^(−2/5) and the log-type growth are balances, not integrated solutions" by "The classes at f = 0 (algebraic) and F ~ η^(−2/5) are integrated on branch II in #346; the log-type growth is a balance only". §7, "Not covered": replace "existence of the classes at f = 0 (algebraic) and F ~ η^(−2/5)"
by "their existence in the full N = 0 (with the η²N₂ + η⁴N₄ terms)".
