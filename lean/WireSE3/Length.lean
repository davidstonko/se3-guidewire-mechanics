/-
# Proposition 5.6: the length of wire beyond the last contact

Abstract form. Configurations of the wire of length `ℓ₂` restrict to configurations of length
`ℓ₁ < ℓ₂`. The constraints act pointwise and the boundary conditions only at `s = 0`, so the
restriction of an admissible configuration is admissible, and the energy splits as
`E₂(x) = E₁(res x) + tail(x)` with `tail(x) = ∫_{ℓ₁}^{ℓ₂} W(ω) ≥ 0`. The straight continuation
`ext y` of a configuration `y` adds no energy and restricts back to `y`. Whether it is admissible
(stays in the lumen) is the hypothesis of the proposition.
-/
import WireSE3.Basic

open Set MeasureTheory

namespace WireSE3.Length

/-- The abstract restriction/continuation structure of §5.4. -/
structure Setting (X₁ X₂ : Type*) where
  A₁ : Set X₁
  A₂ : Set X₂
  E₁ : X₁ → ℝ
  E₂ : X₂ → ℝ
  res : X₂ → X₁
  ext : X₁ → X₂
  tail : X₂ → ℝ
  res_mem : ∀ x ∈ A₂, res x ∈ A₁
  split : ∀ x, E₂ x = E₁ (res x) + tail x
  tail_nonneg : ∀ x, 0 ≤ tail x
  res_ext : ∀ y, res (ext y) = y
  tail_ext : ∀ y, tail (ext y) = 0

namespace Setting

variable {X₁ X₂ : Type*} (S : Setting X₁ X₂)

/-- **Prop. 5.7(i).** `m₁ ≤ m₂`. -/
theorem min_le {y₁ : X₁} {x₂ : X₂} (h₁ : IsMinOn S.E₁ S.A₁ y₁) (hx₂ : x₂ ∈ S.A₂) :
    S.E₁ y₁ ≤ S.E₂ x₂ := by
  have := h₁ (S.res_mem x₂ hx₂)
  rw [S.split x₂]
  linarith [S.tail_nonneg x₂, show S.E₁ y₁ ≤ S.E₁ (S.res x₂) from this]

/-- **Prop. 5.7(ii).** If `y₁` minimizes on `A₁` and its straight continuation is admissible,
then `m₁ = m₂`, the continuation minimizes on `A₂`, and every minimizer on `A₂` has zero energy
beyond `ℓ₁` and restricts to a minimizer on `A₁`. -/
theorem continuation_minimizes {y₁ : X₁} (h₁ : IsMinOn S.E₁ S.A₁ y₁) (hext : S.ext y₁ ∈ S.A₂) :
    S.E₂ (S.ext y₁) = S.E₁ y₁ ∧ IsMinOn S.E₂ S.A₂ (S.ext y₁) ∧
      ∀ x ∈ S.A₂, IsMinOn S.E₂ S.A₂ x → S.tail x = 0 ∧ IsMinOn S.E₁ S.A₁ (S.res x) := by
  have hE : S.E₂ (S.ext y₁) = S.E₁ y₁ := by rw [S.split, S.res_ext, S.tail_ext, add_zero]
  have hmin : IsMinOn S.E₂ S.A₂ (S.ext y₁) := fun x hx => by
    show S.E₂ (S.ext y₁) ≤ S.E₂ x
    rw [hE]; exact S.min_le h₁ hx
  refine ⟨hE, hmin, fun x hx hxmin => ?_⟩
  have hle : S.E₂ x ≤ S.E₂ (S.ext y₁) := hxmin hext
  have hge : S.E₁ y₁ ≤ S.E₁ (S.res x) := h₁ (S.res_mem x hx)
  rw [S.split x, hE] at hle
  have htail : S.tail x = 0 := le_antisymm (by linarith) (S.tail_nonneg x)
  refine ⟨htail, fun y hy => ?_⟩
  show S.E₁ (S.res x) ≤ S.E₁ y
  have : S.E₁ (S.res x) ≤ S.E₁ y₁ := by linarith
  exact this.trans (h₁ hy)

/-- **Prop. 5.7(iii).** If restriction does not increase distances, the straight continuation of
a local minimizer is a local minimizer, in a ball of the same radius. -/
theorem continuation_local_min [PseudoMetricSpace X₁] [PseudoMetricSpace X₂]
    (hlip : ∀ x x', dist (S.res x) (S.res x') ≤ dist x x') {y₁ : X₁} {ε : ℝ}
    (h₁ : ∀ y ∈ S.A₁, dist y y₁ < ε → S.E₁ y₁ ≤ S.E₁ y) (hext : S.ext y₁ ∈ S.A₂) :
    S.ext y₁ ∈ S.A₂ ∧ ∀ x ∈ S.A₂, dist x (S.ext y₁) < ε → S.E₂ (S.ext y₁) ≤ S.E₂ x := by
  refine ⟨hext, fun x hx hd => ?_⟩
  have hres : dist (S.res x) y₁ < ε := by
    have := hlip x (S.ext y₁); rw [S.res_ext] at this; linarith
  have := h₁ (S.res x) (S.res_mem x hx) hres
  rw [S.split, S.res_ext, S.tail_ext, S.split x]
  linarith [S.tail_nonneg x]

end Setting

/-- Zero bending energy beyond `ℓ₁` means the wire is straight there: if `κ` is continuous on
`[ℓ₁, ℓ₂]`, `B > 0` and `∫_{ℓ₁}^{ℓ₂} ½ B κ² = 0`, then `κ ≡ 0` on `[ℓ₁, ℓ₂]`. -/
theorem straight_of_tail_zero {ℓ₁ ℓ₂ B : ℝ} (h12 : ℓ₁ < ℓ₂) (hB : 0 < B) (κ : ℝ → ℝ)
    (hκ : ContinuousOn κ (Icc ℓ₁ ℓ₂)) (h0 : ∫ s in ℓ₁..ℓ₂, 1 / 2 * B * κ s ^ 2 = 0) :
    ∀ s ∈ Icc ℓ₁ ℓ₂, κ s = 0 := by
  intro s hs
  by_contra hne
  have hpos : 0 < ∫ s in ℓ₁..ℓ₂, 1 / 2 * B * κ s ^ 2 :=
    intervalIntegral.integral_pos h12 ((hκ.pow 2).const_smul (1 / 2 * B) |>.congr
      (fun x _ => by simp [smul_eq_mul]))
      (fun x _ => by positivity) ⟨s, hs, by have := pow_pos (abs_pos.mpr hne) 2; rw [sq_abs] at this; positivity⟩
  linarith

end WireSE3.Length
