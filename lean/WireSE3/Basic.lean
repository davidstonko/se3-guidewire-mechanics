/-
Basic vector calculus on `Fin 3 → ℝ` used in the rest of the development.
-/
import Mathlib

open Set

namespace WireSE3

/-- Vectors in ℝ³. -/
abbrev V3 := Fin 3 → ℝ

/-- Cross product in ℝ³ (Mathlib's `crossProduct`). -/
notation:74 a:74 " ×ᶜ " b:75 => crossProduct a b

lemma dot3 (u v : V3) : u ⬝ᵥ v = u 0 * v 0 + u 1 * v 1 + u 2 * v 2 := by
  simp [dotProduct, Fin.sum_univ_three]

/-- Product rule for the dot product of two vector-valued functions. -/
lemma hasDerivAt_dot {u v : ℝ → V3} {u' v' : V3} {s : ℝ}
    (hu : HasDerivAt u u' s) (hv : HasDerivAt v v' s) :
    HasDerivAt (fun x => u x ⬝ᵥ v x) (u' ⬝ᵥ v s + u s ⬝ᵥ v') s := by
  have hu' := hasDerivAt_pi.1 hu
  have hv' := hasDerivAt_pi.1 hv
  have h : ∀ i ∈ (Finset.univ : Finset (Fin 3)),
      HasDerivAt (fun x => u x i * v x i) (u' i * v s i + u s i * v' i) s :=
    fun i _ => (hu' i).mul (hv' i)
  have := HasDerivAt.sum h
  convert this using 1
  · funext x; simp [dotProduct]
  · simp [dotProduct, Finset.sum_add_distrib]

/-- Product rule for a scalar function times a vector function. -/
lemma hasDerivAt_smul' {c : ℝ → ℝ} {v : ℝ → V3} {c' : ℝ} {v' : V3} {s : ℝ}
    (hc : HasDerivAt c c' s) (hv : HasDerivAt v v' s) :
    HasDerivAt (fun x => c x • v x) (c' • v s + c s • v') s := by
  have := hc.smul hv
  convert this using 1
  abel

/-- If `|t| = 1` and `t × v = 0` then `v` is parallel to `t`. -/
lemma eq_smul_of_cross_eq_zero {t v : V3} (ht : t ⬝ᵥ t = 1) (h : t ×ᶜ v = 0) :
    v = (t ⬝ᵥ v) • t := by
  have h0 := congrFun h 0
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  simp [cross_apply] at h0 h1 h2
  rw [dot3] at ht
  funext i
  fin_cases i <;> simp [dot3]
  · linear_combination (-(t 1)) * h2 + (t 2) * h1 - (v 0) * ht
  · linear_combination (-(t 2)) * h0 + (t 0) * h2 - (v 1) * ht
  · linear_combination (-(t 0)) * h1 + (t 1) * h0 - (v 2) * ht

/-- A function with zero derivative on a closed interval is constant there. -/
lemma eq_of_hasDerivAt_zero {f : ℝ → ℝ} {a b : ℝ}
    (hf : ∀ x ∈ Icc a b, HasDerivAt f 0 x) : ∀ x ∈ Icc a b, f x = f b := by
  have hc : ContinuousOn f (Icc a b) := fun x hx => (hf x hx).continuousAt.continuousWithinAt
  have key := constant_of_has_deriv_right_zero hc
    (fun x hx => (hf x (Ico_subset_Icc_self hx)).hasDerivWithinAt)
  intro x hx
  by_cases hab : a ≤ b
  · rw [key x hx, key b ⟨hab, le_rfl⟩]
  · exact absurd (hx.1.trans hx.2) hab

/-- If `f` is constant on `[a, b]` with `a < b`, its derivative vanishes at every point of
`[a, b]`, including the endpoints. -/
lemma hasDerivAt_eq_zero_of_const_on {f : ℝ → ℝ} {a b c f' s : ℝ} (hab : a < b)
    (hc : ∀ x ∈ Icc a b, f x = c) (hs : s ∈ Icc a b) (hf : HasDerivAt f f' s) : f' = 0 :=
  (uniqueDiffOn_Icc hab s hs).eq_deriv _ hf.hasDerivWithinAt
    ((hasDerivWithinAt_const s _ c).congr (fun x hx => hc x hx) (hc s hs))

/-- Two derivatives of functions that agree on `[a, b]`, `a < b`, agree at every point of
`[a, b]`, including the endpoints. -/
lemma hasDerivAt_unique_of_eqOn {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {f g : ℝ → E} {f' g' : E} {a b s : ℝ} (hab : a < b)
    (hfg : ∀ x ∈ Icc a b, f x = g x) (hs : s ∈ Icc a b)
    (hf : HasDerivAt f f' s) (hg : HasDerivAt g g' s) : f' = g' :=
  (uniqueDiffOn_Icc hab s hs).eq_deriv _ hf.hasDerivWithinAt
    (hg.hasDerivWithinAt.congr (fun x hx => hfg x hx) (hfg s hs))

end WireSE3
