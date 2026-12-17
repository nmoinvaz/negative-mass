import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Compact

/-!
# The barrier lemma of #105's Theorem 4 (#572)

phase2/dg_proof/shape105.md, Lemma (barrier): on an interval J where V > 0 and W = 2V³ − V_x² > 0, with h = √(V/2)
and g′ = V − g², a zero of g − h crosses strictly upward and a zero of −g − h strictly downward. At such a zero g² = h²,
so g′ = h², and W > 0 says 16h⁶ = 2V³ > V_x², i.e. 4h³ > |V_x|; then (g − h)′ = (4h³ − V_x)/(4h) > 0 and
(−g − h)′ = −(4h³ + V_x)/(4h) < 0.

Here x is a real variable, g and V are functions of x, and every hypothesis is at the point x, not on J:
* `abs_lt_four_h_cubed`: h > 0, h² = V/2 and 2V³ − V′² > 0 give |V′| < 4h³.
* `barrier_up_deriv`, `barrier_down_deriv`: the derivative of g − h (of −g − h) at its zero, and its sign.
* `cross_up`, `cross_down`: a zero with a positive (negative) derivative is a strict upward (downward) crossing.
* `barrier_up`, `barrier_down`: the lemma as worded, a local sign change at each zero.
* `pos_of_cross_up`, `zero_unique_of_cross_down`: on an interval, upward crossings keep a positive function positive to
  the right, and downward crossings allow at most one zero.
* `barrier_up_interval`, `barrier_down_interval`: the forms Steps 3 and 5 of Theorem 4 use.
-/

open Real Filter Topology Set

namespace NegativeMass.Barrier105

/-- The algebra of W > 0: with h > 0 and h² = V/2, 2V³ − V′² > 0 gives |V′| < 4h³, since (4h³)² = 16h⁶ = 2V³. -/
theorem abs_lt_four_h_cubed {V V' h : ℝ} (hh : 0 < h) (hsq : h ^ 2 = V / 2) (hW : 0 < 2 * V ^ 3 - V' ^ 2) :
    |V'| < 4 * h ^ 3 := by
  have h6 : (4 * h ^ 3) ^ 2 = 2 * V ^ 3 := by
    rw [show V = 2 * h ^ 2 by linarith]
    ring
  apply abs_lt_of_sq_lt_sq _ (by positivity)
  rw [h6]
  linarith

/-- (up) At a zero of g − h, with g′ = V − g², V > 0 and W = 2V³ − V′² > 0 at x, the derivative of g − h is
(4h³ − V′)/(4h) and it is positive. -/
theorem barrier_up_deriv {g V : ℝ → ℝ} {x V' : ℝ} (hg : HasDerivAt g (V x - g x ^ 2) x)
    (hV : HasDerivAt V V' x) (hpos : 0 < V x) (hW : 0 < 2 * V x ^ 3 - V' ^ 2) (hzero : g x = √(V x / 2)) :
    HasDerivAt (fun y => g y - √(V y / 2)) ((4 * √(V x / 2) ^ 3 - V') / (4 * √(V x / 2))) x ∧
      0 < (4 * √(V x / 2) ^ 3 - V') / (4 * √(V x / 2)) := by
  set h := √(V x / 2) with hdef
  have hh : 0 < h := sqrt_pos.mpr (by linarith)
  have hsq : h ^ 2 = V x / 2 := sq_sqrt (by linarith)
  have hd := hg.sub ((hV.div_const 2).sqrt (by positivity))
  refine ⟨?_, div_pos (by linarith [le_abs_self V', abs_lt_four_h_cubed hh hsq hW]) (by positivity)⟩
  convert hd using 1
  rw [hzero]
  field_simp
  linear_combination (32 : ℝ) * h ^ 2 * hsq

/-- (down) At a zero of −g − h, with g′ = V − g², V > 0 and W = 2V³ − V′² > 0 at x, the derivative of −g − h is
−(4h³ + V′)/(4h) and it is negative. -/
theorem barrier_down_deriv {g V : ℝ → ℝ} {x V' : ℝ} (hg : HasDerivAt g (V x - g x ^ 2) x)
    (hV : HasDerivAt V V' x) (hpos : 0 < V x) (hW : 0 < 2 * V x ^ 3 - V' ^ 2) (hzero : -g x = √(V x / 2)) :
    HasDerivAt (fun y => -g y - √(V y / 2)) (-(4 * √(V x / 2) ^ 3 + V') / (4 * √(V x / 2))) x ∧
      -(4 * √(V x / 2) ^ 3 + V') / (4 * √(V x / 2)) < 0 := by
  set h := √(V x / 2) with hdef
  have hh : 0 < h := sqrt_pos.mpr (by linarith)
  have hsq : h ^ 2 = V x / 2 := sq_sqrt (by linarith)
  have hd := hg.neg.sub ((hV.div_const 2).sqrt (by positivity))
  refine ⟨?_, div_neg_of_neg_of_pos (by linarith [neg_abs_le V', abs_lt_four_h_cubed hh hsq hW])
    (by positivity)⟩
  convert hd using 1
  rw [show g x = -h by linarith]
  field_simp
  linear_combination (-32 : ℝ) * h ^ 2 * hsq

/-- A zero of F with F′ > 0 is a strict upward crossing: F < 0 just left of it and F > 0 just right. -/
theorem cross_up {F : ℝ → ℝ} {x d : ℝ} (hF : HasDerivAt F d x) (hd : 0 < d) (hx : F x = 0) :
    (∀ᶠ y in 𝓝[<] x, F y < 0) ∧ ∀ᶠ y in 𝓝[>] x, 0 < F y := by
  obtain ⟨hl, hr⟩ := hasDerivAt_iff_tendsto_slope_left_right.mp hF
  constructor
  · filter_upwards [hl.eventually (lt_mem_nhds hd), self_mem_nhdsWithin] with y hy hyx
    rw [slope_def_field, hx, sub_zero] at hy
    rcases div_pos_iff.mp hy with ⟨-, h⟩ | ⟨h, -⟩
    · linarith [sub_neg.mpr (mem_Iio.mp hyx)]
    · exact h
  · filter_upwards [hr.eventually (lt_mem_nhds hd), self_mem_nhdsWithin] with y hy hyx
    rw [slope_def_field, hx, sub_zero] at hy
    exact (div_pos_iff_of_pos_right (sub_pos.mpr (mem_Ioi.mp hyx))).mp hy

/-- A zero of F with F′ < 0 is a strict downward crossing: F > 0 just left of it and F < 0 just right. -/
theorem cross_down {F : ℝ → ℝ} {x d : ℝ} (hF : HasDerivAt F d x) (hd : d < 0) (hx : F x = 0) :
    (∀ᶠ y in 𝓝[<] x, 0 < F y) ∧ ∀ᶠ y in 𝓝[>] x, F y < 0 := by
  obtain ⟨hl, hr⟩ := cross_up hF.neg (neg_pos.mpr hd) (by simp [hx])
  exact ⟨hl.mono fun y hy => by simpa using hy, hr.mono fun y hy => by simpa using hy⟩

/-- The lemma (up), as worded in shape105.md: a zero of g − h is a strict upward crossing. -/
theorem barrier_up {g V : ℝ → ℝ} {x V' : ℝ} (hg : HasDerivAt g (V x - g x ^ 2) x)
    (hV : HasDerivAt V V' x) (hpos : 0 < V x) (hW : 0 < 2 * V x ^ 3 - V' ^ 2) (hzero : g x = √(V x / 2)) :
    (∀ᶠ y in 𝓝[<] x, g y - √(V y / 2) < 0) ∧ ∀ᶠ y in 𝓝[>] x, 0 < g y - √(V y / 2) := by
  obtain ⟨hd, hpos'⟩ := barrier_up_deriv hg hV hpos hW hzero
  exact cross_up hd hpos' (by rw [hzero, sub_self])

/-- The lemma (down), as worded in shape105.md: a zero of −g − h is a strict downward crossing. -/
theorem barrier_down {g V : ℝ → ℝ} {x V' : ℝ} (hg : HasDerivAt g (V x - g x ^ 2) x)
    (hV : HasDerivAt V V' x) (hpos : 0 < V x) (hW : 0 < 2 * V x ^ 3 - V' ^ 2) (hzero : -g x = √(V x / 2)) :
    (∀ᶠ y in 𝓝[<] x, 0 < -g y - √(V y / 2)) ∧ ∀ᶠ y in 𝓝[>] x, -g y - √(V y / 2) < 0 := by
  obtain ⟨hd, hneg⟩ := barrier_down_deriv hg hV hpos hW hzero
  exact cross_down hd hneg (by rw [hzero, sub_self])

/-- On an interval J where F is continuous and every zero is an upward crossing, F > 0 at a ∈ J gives F > 0 on J to
the right of a. A first zero c > a would have F > 0 on [a, c), against F < 0 just left of c. -/
theorem pos_of_cross_up {F : ℝ → ℝ} {J : Set ℝ} (hJ : J.OrdConnected) (hc : ContinuousOn F J)
    (hcross : ∀ t ∈ J, F t = 0 → ∃ d, 0 < d ∧ HasDerivAt F d t) {a : ℝ} (ha : a ∈ J) (hFa : 0 < F a) :
    ∀ t ∈ J, a ≤ t → 0 < F t := by
  intro t ht hat
  by_contra hneg
  rw [not_lt] at hneg
  have hsub : Icc a t ⊆ J := hJ.out ha ht
  have hcI : ContinuousOn F (Icc a t) := hc.mono hsub
  -- the zeros of F in [a, t] are a nonempty compact set; c is the least
  set Z := Icc a t ∩ F ⁻¹' {0} with hZ
  have hZc : IsCompact Z :=
    isCompact_Icc.of_isClosed_subset (hcI.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton)
      inter_subset_left
  have hZne : Z.Nonempty := by
    obtain ⟨s, hs, hFs⟩ := intermediate_value_Icc' hat hcI ⟨hneg, hFa.le⟩
    exact ⟨s, hs, hFs⟩
  obtain ⟨c, ⟨hcIcc, hFc⟩, hcmin⟩ := hZc.exists_isLeast hZne
  have hFc0 : F c = 0 := hFc
  have hac : a < c := lt_of_le_of_ne hcIcc.1 (by rintro rfl; linarith)
  -- F > 0 on [a, c): a point of [a, c) with F ≤ 0 would give a zero below c
  have hleft : ∀ s ∈ Ico a c, 0 < F s := by
    intro s hs
    by_contra hs0
    rw [not_lt] at hs0
    obtain ⟨u, hu, hFu⟩ :=
      intermediate_value_Icc' hs.1 (hcI.mono (Icc_subset_Icc_right (hs.2.le.trans hcIcc.2))) ⟨hs0, hFa.le⟩
    have := hcmin ⟨⟨hu.1, hu.2.trans (hs.2.le.trans hcIcc.2)⟩, hFu⟩
    linarith [hu.2, hs.2]
  obtain ⟨d, hd, hFd⟩ := hcross c (hsub hcIcc) hFc0
  obtain ⟨y, hy, hyI⟩ := ((cross_up hFd hd hFc0).1.and (Ioo_mem_nhdsLT hac)).exists
  linarith [hleft y ⟨hyI.1.le, hyI.2⟩]

/-- On an interval J where F is continuous and every zero is a downward crossing, F has at most one zero. Right of a
zero s, F < 0 at some y < t, and `pos_of_cross_up` for −F from y gives F t < 0 at any t > s. -/
theorem zero_unique_of_cross_down {F : ℝ → ℝ} {J : Set ℝ} (hJ : J.OrdConnected) (hc : ContinuousOn F J)
    (hcross : ∀ t ∈ J, F t = 0 → ∃ d, d < 0 ∧ HasDerivAt F d t) :
    ∀ s ∈ J, ∀ t ∈ J, F s = 0 → F t = 0 → s = t := by
  have key : ∀ s ∈ J, ∀ t ∈ J, F s = 0 → F t = 0 → ¬ s < t := by
    intro s hs t ht hFs hFt hst
    obtain ⟨d, hd, hFd⟩ := hcross s hs hFs
    obtain ⟨y, hy, hyI⟩ := ((cross_down hFd hd hFs).2.and (Ioo_mem_nhdsGT hst)).exists
    have hyJ : y ∈ J := hJ.out hs ht ⟨hyI.1.le, hyI.2.le⟩
    have hcross' : ∀ u ∈ J, (fun z => -F z) u = 0 → ∃ e, 0 < e ∧ HasDerivAt (fun z => -F z) e u := by
      intro u hu hFu
      obtain ⟨e, he, hFe⟩ := hcross u hu (neg_eq_zero.mp hFu)
      exact ⟨-e, neg_pos.mpr he, hFe.neg⟩
    have := pos_of_cross_up hJ hc.neg hcross' hyJ (neg_pos.mpr hy) t ht hyI.2.le
    simp [hFt] at this
  intro s hs t ht hFs hFt
  rcases lt_trichotomy s t with h | h | h
  · exact absurd h (key s hs t ht hFs hFt)
  · exact h
  · exact absurd h (key t ht s hs hFt hFs)

/-- Step 3's form: on an interval J where g′ = V − g², V > 0 and W > 0 at every point, g − h > 0 at a ∈ J gives
g − h > 0 on J to the right of a. -/
theorem barrier_up_interval {g V V' : ℝ → ℝ} {J : Set ℝ} (hJ : J.OrdConnected)
    (hg : ∀ x ∈ J, HasDerivAt g (V x - g x ^ 2) x) (hV : ∀ x ∈ J, HasDerivAt V (V' x) x)
    (hpos : ∀ x ∈ J, 0 < V x) (hW : ∀ x ∈ J, 0 < 2 * V x ^ 3 - V' x ^ 2) {a : ℝ} (ha : a ∈ J)
    (hga : 0 < g a - √(V a / 2)) : ∀ t ∈ J, a ≤ t → 0 < g t - √(V t / 2) := by
  have hd : ∀ x ∈ J, HasDerivAt (fun y => g y - √(V y / 2))
      ((V x - g x ^ 2) - V' x / 2 / (2 * √(V x / 2))) x := fun x hx =>
    (hg x hx).sub (((hV x hx).div_const 2).sqrt (by linarith [hpos x hx]))
  refine pos_of_cross_up hJ (fun x hx => (hd x hx).continuousAt.continuousWithinAt) ?_ ha hga
  intro t ht hFt
  obtain ⟨hdt, hpt⟩ := barrier_up_deriv (hg t ht) (hV t ht) (hpos t ht) (hW t ht) (by linarith)
  exact ⟨_, hpt, hdt⟩

/-- Step 5's form: on an interval J where g′ = V − g², V > 0 and W > 0 at every point, −g − h has at most one zero. -/
theorem barrier_down_interval {g V V' : ℝ → ℝ} {J : Set ℝ} (hJ : J.OrdConnected)
    (hg : ∀ x ∈ J, HasDerivAt g (V x - g x ^ 2) x) (hV : ∀ x ∈ J, HasDerivAt V (V' x) x)
    (hpos : ∀ x ∈ J, 0 < V x) (hW : ∀ x ∈ J, 0 < 2 * V x ^ 3 - V' x ^ 2) :
    ∀ s ∈ J, ∀ t ∈ J, -g s - √(V s / 2) = 0 → -g t - √(V t / 2) = 0 → s = t := by
  have hd : ∀ x ∈ J, HasDerivAt (fun y => -g y - √(V y / 2))
      (-(V x - g x ^ 2) - V' x / 2 / (2 * √(V x / 2))) x := fun x hx =>
    (hg x hx).neg.sub (((hV x hx).div_const 2).sqrt (by linarith [hpos x hx]))
  refine zero_unique_of_cross_down (F := fun y => -g y - √(V y / 2)) hJ
    (fun x hx => (hd x hx).continuousAt.continuousWithinAt) ?_
  intro t ht hFt
  obtain ⟨hdt, hnt⟩ := barrier_down_deriv (hg t ht) (hV t ht) (hpos t ht) (hW t ht) (by have : -g t - √(V t / 2) = 0 := hFt; linarith)
  exact ⟨_, hnt, hdt⟩

end NegativeMass.Barrier105
