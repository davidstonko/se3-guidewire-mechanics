/-
# Adapted frames, the Bishop frame and the clock position of a target

Smooth setting of Lemma 2.1(ii) and of Proposition 2.2 (i), (ii), (iv).

An adapted frame along a unit-speed curve has columns `(t, d₂, d₃)`. Its first strain component
(the twist rate about the tangent) is `ω₁ = d₃ · d₂'`. A Bishop frame is an adapted frame with
`ω₁ ≡ 0`.
-/
import WireSE3.Basic

open Set Real

namespace WireSE3.Clock

/-! ### Lemma 2.1(ii): rotating an adapted frame about the tangent adds `α'` to `ω₁` -/

/-- Two unit normal fields `d₂, d₃` that stay orthonormal on `[a, b]`. -/
structure NormalPair (a b : ℝ) where
  d₂ : ℝ → V3
  d₃ : ℝ → V3
  d₂' : ℝ → V3
  d₃' : ℝ → V3
  hab : a < b
  h₂ : ∀ s ∈ Icc a b, HasDerivAt d₂ (d₂' s) s
  h₃ : ∀ s ∈ Icc a b, HasDerivAt d₃ (d₃' s) s
  n₂ : ∀ s ∈ Icc a b, d₂ s ⬝ᵥ d₂ s = 1
  n₃ : ∀ s ∈ Icc a b, d₃ s ⬝ᵥ d₃ s = 1
  o₂₃ : ∀ s ∈ Icc a b, d₂ s ⬝ᵥ d₃ s = 0

noncomputable section

namespace NormalPair

variable {a b : ℝ} (P : NormalPair a b)

/-- The first strain component `ω₁ = d₃ · d₂'`. -/
def ω₁ (s : ℝ) : ℝ := P.d₃ s ⬝ᵥ P.d₂' s

lemma d₂_d₂' (s : ℝ) (hs : s ∈ Icc a b) : P.d₂ s ⬝ᵥ P.d₂' s = 0 := by
  have h := hasDerivAt_eq_zero_of_const_on P.hab P.n₂ hs (hasDerivAt_dot (P.h₂ s hs) (P.h₂ s hs))
  rw [dotProduct_comm] at h; linarith

lemma d₃_d₃' (s : ℝ) (hs : s ∈ Icc a b) : P.d₃ s ⬝ᵥ P.d₃' s = 0 := by
  have h := hasDerivAt_eq_zero_of_const_on P.hab P.n₃ hs (hasDerivAt_dot (P.h₃ s hs) (P.h₃ s hs))
  rw [dotProduct_comm] at h; linarith

lemma d₂_d₃' (s : ℝ) (hs : s ∈ Icc a b) : P.d₂ s ⬝ᵥ P.d₃' s = -P.ω₁ s := by
  have h := hasDerivAt_eq_zero_of_const_on P.hab P.o₂₃ hs (hasDerivAt_dot (P.h₂ s hs) (P.h₃ s hs))
  unfold ω₁; rw [dotProduct_comm] at h; linarith

/-- The pair rotated about the tangent by the angle `α(s)`, that is, the frame `Q R_{e₁}(α)`. -/
def rotate (α dα : ℝ → ℝ) (hα : ∀ s ∈ Icc a b, HasDerivAt α (dα s) s) : NormalPair a b where
  d₂ := fun s => cos (α s) • P.d₂ s + sin (α s) • P.d₃ s
  d₃ := fun s => -sin (α s) • P.d₂ s + cos (α s) • P.d₃ s
  d₂' := fun s => (-sin (α s) * dα s) • P.d₂ s + cos (α s) • P.d₂' s
    + ((cos (α s) * dα s) • P.d₃ s + sin (α s) • P.d₃' s)
  d₃' := fun s => (-(cos (α s) * dα s)) • P.d₂ s + (-sin (α s)) • P.d₂' s
    + ((-sin (α s) * dα s) • P.d₃ s + cos (α s) • P.d₃' s)
  hab := P.hab
  h₂ := fun s hs => by
    have h := (hasDerivAt_smul' (hα s hs).cos (P.h₂ s hs)).add
      (hasDerivAt_smul' (hα s hs).sin (P.h₃ s hs))
    convert h using 1
  h₃ := fun s hs => by
    have h := (hasDerivAt_smul' (hα s hs).sin.neg (P.h₂ s hs)).add
      (hasDerivAt_smul' (hα s hs).cos (P.h₃ s hs))
    convert h using 1
  n₂ := fun s hs => by
    simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, P.n₂ s hs,
      P.n₃ s hs, P.o₂₃ s hs, dotProduct_comm (P.d₃ s) (P.d₂ s), smul_eq_mul]
    linear_combination sin_sq_add_cos_sq (α s)
  n₃ := fun s hs => by
    simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, P.n₂ s hs,
      P.n₃ s hs, P.o₂₃ s hs, dotProduct_comm (P.d₃ s) (P.d₂ s), smul_eq_mul]
    linear_combination sin_sq_add_cos_sq (α s)
  o₂₃ := fun s hs => by
    simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, P.n₂ s hs,
      P.n₃ s hs, P.o₂₃ s hs, dotProduct_comm (P.d₃ s) (P.d₂ s), smul_eq_mul]
    ring

/-- **Lemma 2.1(ii).** Rotating an adapted frame about the tangent by `α` adds `α'` to the
first strain component: `ω̃₁ = ω₁ + α'`. -/
theorem ω₁_rotate (α dα : ℝ → ℝ) (hα : ∀ s ∈ Icc a b, HasDerivAt α (dα s) s)
    (s : ℝ) (hs : s ∈ Icc a b) : (P.rotate α dα hα).ω₁ s = P.ω₁ s + dα s := by
  have e1 := P.d₂_d₂' s hs
  have e2 := P.d₃_d₃' s hs
  have e3 := P.d₂_d₃' s hs
  have hn2 := P.n₂ s hs
  have hn3 := P.n₃ s hs
  have ho := P.o₂₃ s hs
  have ho' : P.d₃ s ⬝ᵥ P.d₂ s = 0 := by rw [dotProduct_comm]; exact ho
  simp only [ω₁, rotate, add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul,
    hn2, hn3, ho, ho', e1, e2, e3, smul_eq_mul]
  linear_combination (dα s + P.d₃ s ⬝ᵥ P.d₂' s) * sin_sq_add_cos_sq (α s)

/-- **Bishop frame (Prop. 2.3(ii)).** The rotated frame has `ω̃₁ ≡ 0` exactly when
`α' = -ω₁`. -/
theorem bishop_iff (α dα : ℝ → ℝ) (hα : ∀ s ∈ Icc a b, HasDerivAt α (dα s) s)
    (s : ℝ) (hs : s ∈ Icc a b) : (P.rotate α dα hα).ω₁ s = 0 ↔ dα s = -P.ω₁ s := by
  rw [P.ω₁_rotate α dα hα s hs]
  constructor <;> intro h <;> linarith

/-- **Prop. 2.3(ii), angle.** If `α' = -r` with `α(a) = 0` and `r` continuous, then
`α(s) = -∫ₐˢ r`. -/
theorem bishop_angle (r α : ℝ → ℝ) (hr : ContinuousOn r (Icc a b))
    (hα : ∀ s ∈ Icc a b, HasDerivAt α (-r s) s) (hα0 : α a = 0) (s : ℝ) (hs : s ∈ Icc a b) :
    α s = -∫ x in a..s, r x := by
  have hsub : uIcc a s ⊆ Icc a b := by
    rw [uIcc_of_le hs.1]; exact Icc_subset_Icc le_rfl hs.2
  have hint : IntervalIntegrable (fun x => -r x) MeasureTheory.volume a s :=
    ((hr.mono hsub).neg).intervalIntegrable
  have := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => hα x (hsub hx)) hint
  rw [intervalIntegral.integral_neg, hα0, sub_zero] at this
  linarith

/-- **Prop. 2.3(ii), clock position.** A direction fixed in the rotated frame at the angle `θ`
from its second axis is seen at the angle `θ + α` in the original frame. -/
theorem clock_position (α dα : ℝ → ℝ) (hα : ∀ s ∈ Icc a b, HasDerivAt α (dα s) s)
    (θ s : ℝ) :
    cos θ • (P.rotate α dα hα).d₂ s + sin θ • (P.rotate α dα hα).d₃ s
      = cos (θ + α s) • P.d₂ s + sin (θ + α s) • P.d₃ s := by
  simp only [rotate, cos_add, sin_add, smul_add, smul_smul]
  module

end NormalPair

/-! ### Proposition 2.2(i): the twist rate of the frame that follows a fixed direction -/

/-- **Prop. 2.3(i).** Let `t` be a unit tangent field and `a` a fixed direction with
`(a · t)² < 1`. The adapted frame `A = (t, f, t × f)` with
`f = (a - (a · t) t) / √(1 - (a · t)²)` has first strain component
`r = (t × f) · f' = (a · t) (a · (t × t')) / (1 - (a · t)²)`. -/
theorem clock_rate (t : ℝ → V3) (t₁ : V3) (a : V3) (s : ℝ) (ht : HasDerivAt t t₁ s)
    (hc : (a ⬝ᵥ t s) ^ 2 < 1) :
    ∃ f' : V3,
      HasDerivAt (fun x => (√(1 - (a ⬝ᵥ t x) ^ 2))⁻¹ • (a - (a ⬝ᵥ t x) • t x)) f' s ∧
      (t s ×ᶜ ((√(1 - (a ⬝ᵥ t s) ^ 2))⁻¹ • (a - (a ⬝ᵥ t s) • t s))) ⬝ᵥ f'
        = (a ⬝ᵥ t s) * (a ⬝ᵥ (t s ×ᶜ t₁)) / (1 - (a ⬝ᵥ t s) ^ 2) := by
  have hp : 0 < 1 - (a ⬝ᵥ t s) ^ 2 := by linarith
  have hat : HasDerivAt (fun x => a ⬝ᵥ t x) (a ⬝ᵥ t₁) s := by
    have := hasDerivAt_dot (hasDerivAt_const s a) ht
    simpa using this
  have hq : HasDerivAt (fun x => 1 - (a ⬝ᵥ t x) ^ 2) _ s := (hat.pow 2).const_sub 1
  have hsq : HasDerivAt (fun x => √(1 - (a ⬝ᵥ t x) ^ 2)) _ s := hq.sqrt hp.ne'
  have hcpos : 0 < √(1 - (a ⬝ᵥ t s) ^ 2) := Real.sqrt_pos.mpr hp
  have hinv : HasDerivAt (fun x => (√(1 - (a ⬝ᵥ t x) ^ 2))⁻¹) _ s := hsq.inv hcpos.ne'
  have hperp : HasDerivAt (fun x => a - (a ⬝ᵥ t x) • t x) _ s :=
    (hasDerivAt_const s a).sub (hasDerivAt_smul' hat ht)
  refine ⟨_, hasDerivAt_smul' hinv hperp, ?_⟩
  set c := √(1 - (a ⬝ᵥ t s) ^ 2) with hc_def
  have hc2 : c ^ 2 = 1 - (a ⬝ᵥ t s) ^ 2 := Real.sq_sqrt hp.le
  -- the cross product `t × (a - (a·t) t) = t × a`
  have hcr : t s ×ᶜ (a - (a ⬝ᵥ t s) • t s) = t s ×ᶜ a := by
    rw [map_sub, map_smul, cross_self, smul_zero, sub_zero]
  have hcr' : t s ×ᶜ (c⁻¹ • (a - (a ⬝ᵥ t s) • t s)) = c⁻¹ • (t s ×ᶜ a) := by
    rw [map_smul, hcr]
  rw [hcr']
  -- `(t × a) · a = 0`, `(t × a) · t = 0`, `(t × a) · t₁ = -a · (t × t₁)`
  have z1 : (t s ×ᶜ a) ⬝ᵥ a = 0 := by rw [dotProduct_comm]; exact dot_cross_self _ _
  have z2 : (t s ×ᶜ a) ⬝ᵥ t s = 0 := by rw [dotProduct_comm]; exact dot_self_cross _ _
  have z3 : (t s ×ᶜ a) ⬝ᵥ t₁ = -(a ⬝ᵥ (t s ×ᶜ t₁)) := by
    rw [dot3, dot3]; simp [cross_apply]; ring
  have hcinv : c⁻¹ * c⁻¹ = (1 - (a ⬝ᵥ t s) ^ 2)⁻¹ := by rw [← mul_inv, ← sq, hc2]
  simp only [smul_dotProduct, dotProduct_add, dotProduct_sub, dotProduct_smul, dotProduct_zero,
    z1, z2, z3, smul_eq_mul]
  rw [div_eq_mul_inv ((a ⬝ᵥ t s) * (a ⬝ᵥ (t s ×ᶜ t₁))) (1 - (a ⬝ᵥ t s) ^ 2), ← hcinv]
  ring

/-- The second axis `f` of the frame `A` of Prop. 2.3(i) is a unit vector normal to `t` when
`a` and `t` are unit vectors, so `A = (t, f, t × f)` is an adapted orthonormal frame. -/
theorem clock_frame_unit (a t : V3) (ha : a ⬝ᵥ a = 1) (ht : t ⬝ᵥ t = 1)
    (hc : (a ⬝ᵥ t) ^ 2 < 1) :
    let f := (√(1 - (a ⬝ᵥ t) ^ 2))⁻¹ • (a - (a ⬝ᵥ t) • t)
    f ⬝ᵥ t = 0 ∧ f ⬝ᵥ f = 1 := by
  intro f
  have hp : 0 < 1 - (a ⬝ᵥ t) ^ 2 := by linarith
  have hc2 : √(1 - (a ⬝ᵥ t) ^ 2) ^ 2 = 1 - (a ⬝ᵥ t) ^ 2 := Real.sq_sqrt hp.le
  have hcpos : 0 < √(1 - (a ⬝ᵥ t) ^ 2) := Real.sqrt_pos.mpr hp
  have hta : t ⬝ᵥ a = a ⬝ᵥ t := dotProduct_comm _ _
  constructor
  · simp only [f, smul_dotProduct, sub_dotProduct, ht, smul_eq_mul]; ring
  · simp only [f, smul_dotProduct, dotProduct_smul, sub_dotProduct, dotProduct_sub, ht, ha, hta,
      smul_eq_mul]
    field_simp
    rw [hc2]; ring

/-- **Prop. 2.3(iii).** If in each state the wall carries the Bishop frame that agrees with `A`
at the anchored level `s₀`, the clock shift of a target is
`Δθ = α₂ - α₁ = ∫ r₁ - ∫ r₂`, each integral along that state's centerline. -/
theorem clock_shift {s₀ s₁ : ℝ} (r₁ r₂ α₁ α₂ : ℝ → ℝ)
    (hr₁ : ContinuousOn r₁ (Icc s₀ s₁)) (hr₂ : ContinuousOn r₂ (Icc s₀ s₁))
    (hα₁ : ∀ s ∈ Icc s₀ s₁, HasDerivAt α₁ (-r₁ s) s)
    (hα₂ : ∀ s ∈ Icc s₀ s₁, HasDerivAt α₂ (-r₂ s) s)
    (h₁ : α₁ s₀ = 0) (h₂ : α₂ s₀ = 0) (s : ℝ) (hs : s ∈ Icc s₀ s₁) :
    α₂ s - α₁ s = (∫ x in s₀..s, r₁ x) - ∫ x in s₀..s, r₂ x := by
  have hsub : uIcc s₀ s ⊆ Icc s₀ s₁ := by
    rw [uIcc_of_le hs.1]; exact Icc_subset_Icc le_rfl hs.2
  have e : ∀ (r α : ℝ → ℝ), ContinuousOn r (Icc s₀ s₁) →
      (∀ s ∈ Icc s₀ s₁, HasDerivAt α (-r s) s) → α s₀ = 0 → α s = -∫ x in s₀..s, r x := by
    intro r α hr hα h0
    have hint : IntervalIntegrable (fun x => -r x) MeasureTheory.volume s₀ s :=
      ((hr.mono hsub).neg).intervalIntegrable
    have := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => hα x (hsub hx)) hint
    rw [intervalIntegral.integral_neg, h0, sub_zero] at this
    linarith
  rw [e r₁ α₁ hr₁ hα₁ h₁, e r₂ α₂ hr₂ hα₂ h₂]
  ring

/-! ### Proposition 2.2(iv): plane curves -/

/-- **Prop. 2.3(iv).** For a plane curve with unit normal `z`, `t × t' = κₛ z`, and the rate is
`r = κₛ (a · t) (a · z) / (1 - (a · t)²)`. It vanishes if `a` lies in the plane (`a · z = 0`)
or is perpendicular to it (then `a · t = 0`). -/
theorem planar_rate (a t t₁ z : V3) (κs : ℝ) (hplane : t ×ᶜ t₁ = κs • z) :
    (a ⬝ᵥ t) * (a ⬝ᵥ (t ×ᶜ t₁)) / (1 - (a ⬝ᵥ t) ^ 2)
      = κs * (a ⬝ᵥ t) * (a ⬝ᵥ z) / (1 - (a ⬝ᵥ t) ^ 2) := by
  rw [hplane, dotProduct_smul, smul_eq_mul]; ring

theorem planar_rate_zero_in_plane (a t t₁ z : V3) (κs : ℝ) (hplane : t ×ᶜ t₁ = κs • z)
    (haz : a ⬝ᵥ z = 0) : (a ⬝ᵥ t) * (a ⬝ᵥ (t ×ᶜ t₁)) / (1 - (a ⬝ᵥ t) ^ 2) = 0 := by
  rw [planar_rate a t t₁ z κs hplane, haz]; simp

theorem planar_rate_zero_perp (a t t₁ z : V3) (c : ℝ) (ha : a = c • z) (htz : t ⬝ᵥ z = 0) :
    (a ⬝ᵥ t) * (a ⬝ᵥ (t ×ᶜ t₁)) / (1 - (a ⬝ᵥ t) ^ 2) = 0 := by
  have : a ⬝ᵥ t = 0 := by rw [ha, smul_dotProduct, dotProduct_comm, htz, smul_zero]
  rw [this]; simp

end
end WireSE3.Clock
