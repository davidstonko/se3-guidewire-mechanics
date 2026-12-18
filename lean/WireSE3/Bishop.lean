/-
# Lemma 2.1(ii) and §2.3: for the isotropic wire the Bishop frame minimizes the rod energy

Smooth setting. For an adapted frame `Q = (w', d₂, d₃)` along a unit-speed centerline `w`,
`w'' = Q (ω × e₁) = ω₃ d₂ - ω₂ d₃`, so `ω₂² + ω₃² = |w''|²` whatever `ω₁` is, and the energy
density `½ (C ω₁² + B ω₂² + B ω₃²)` equals `½ C ω₁² + ½ B |w''|²`. Every adapted frame is the
Bishop frame rotated about the tangent by an angle `α` with `ω₁ = α'` (Lemma 2.1(ii), proved in
`WireSE3.Clock`). The Bishop frame is the unique minimizer with the given initial frame.

The existence of the Bishop frame (a linear ODE with skew coefficient) is not formalized here:
we take a Bishop frame as given.
-/
import WireSE3.Clock

open Set Real MeasureTheory

namespace WireSE3.Bishop

/-- `|w''|² = ω₂² + ω₃²` for any orthonormal normal pair `(d₂, d₃)`. -/
theorem curvature_sq (d₂ d₃ w₂ : V3) (ω₂ ω₃ : ℝ) (h₂ : d₂ ⬝ᵥ d₂ = 1) (h₃ : d₃ ⬝ᵥ d₃ = 1)
    (h₂₃ : d₂ ⬝ᵥ d₃ = 0) (hw : w₂ = ω₃ • d₂ - ω₂ • d₃) :
    w₂ ⬝ᵥ w₂ = ω₂ ^ 2 + ω₃ ^ 2 := by
  have h₃₂ : d₃ ⬝ᵥ d₂ = 0 := by rw [dotProduct_comm]; exact h₂₃
  rw [hw]
  simp only [sub_dotProduct, dotProduct_sub, smul_dotProduct, dotProduct_smul, h₂, h₃, h₂₃, h₃₂,
    smul_eq_mul]
  ring

/-- The energy density of the isotropic rod splits into twist and bending. -/
theorem energy_density (C B ω₁ ω₂ ω₃ : ℝ) (d₂ d₃ w₂ : V3) (h₂ : d₂ ⬝ᵥ d₂ = 1)
    (h₃ : d₃ ⬝ᵥ d₃ = 1) (h₂₃ : d₂ ⬝ᵥ d₃ = 0) (hw : w₂ = ω₃ • d₂ - ω₂ • d₃) :
    1 / 2 * (C * ω₁ ^ 2 + B * ω₂ ^ 2 + B * ω₃ ^ 2) = 1 / 2 * C * ω₁ ^ 2 + 1 / 2 * B * (w₂ ⬝ᵥ w₂) := by
  rw [curvature_sq d₂ d₃ w₂ ω₂ ω₃ h₂ h₃ h₂₃ hw]; ring

/-- **Energy reduction of §2.3.** Let `P` be a Bishop frame on `[0, L]` (`ω₁ ≡ 0`), and let the frame `P.rotate α`
be any adapted frame with the same initial value (`α(0) = 0`) and continuous twist rate `α'`.
With `k = ½ B |w''|²` the common bending energy density, the rod energy of the rotated frame,
`∫ ½ C ω̃₁² + k`, is at least that of the Bishop frame, `∫ k`, with equality only if `α ≡ 0`. -/
theorem bishop_minimizes {L C : ℝ} (hL : 0 < L) (hC : 0 < C) (P : Clock.NormalPair 0 L)
    (hbishop : ∀ s ∈ Icc 0 L, P.ω₁ s = 0) (α dα : ℝ → ℝ)
    (hα : ∀ s ∈ Icc 0 L, HasDerivAt α (dα s) s) (hdα : ContinuousOn dα (Icc 0 L))
    (hα0 : α 0 = 0) (k : ℝ → ℝ) (hk : IntervalIntegrable k volume 0 L) :
    (∫ s in (0)..L, k s) ≤ ∫ s in (0)..L, (1 / 2 * C * ((P.rotate α dα hα).ω₁ s) ^ 2 + k s) ∧
    ((∫ s in (0)..L, (1 / 2 * C * ((P.rotate α dα hα).ω₁ s) ^ 2 + k s)) = ∫ s in (0)..L, k s →
      ∀ s ∈ Icc 0 L, α s = 0) := by
  have hω : ∀ s ∈ Icc 0 L, (P.rotate α dα hα).ω₁ s = dα s := fun s hs => by
    rw [P.ω₁_rotate α dα hα s hs, hbishop s hs, zero_add]
  have hU : uIcc 0 L = Icc 0 L := uIcc_of_le hL.le
  have hcongr : (∫ s in (0)..L, (1 / 2 * C * ((P.rotate α dα hα).ω₁ s) ^ 2 + k s))
      = ∫ s in (0)..L, (1 / 2 * C * dα s ^ 2 + k s) :=
    intervalIntegral.integral_congr (fun s hs => by rw [hU] at hs; simp only [hω s hs])
  have hi : IntervalIntegrable (fun s => 1 / 2 * C * dα s ^ 2) volume 0 L :=
    ((hdα.pow 2).const_smul (1 / 2 * C)).intervalIntegrable_of_Icc hL.le
  have hsplit : (∫ s in (0)..L, (1 / 2 * C * dα s ^ 2 + k s))
      = (∫ s in (0)..L, 1 / 2 * C * dα s ^ 2) + ∫ s in (0)..L, k s :=
    intervalIntegral.integral_add hi hk
  have hnn : 0 ≤ ∫ s in (0)..L, 1 / 2 * C * dα s ^ 2 :=
    intervalIntegral.integral_nonneg hL.le (fun s _ => by positivity)
  rw [hcongr, hsplit]
  refine ⟨by linarith, fun heq => ?_⟩
  have hzero : (∫ s in (0)..L, 1 / 2 * C * dα s ^ 2) = 0 := by linarith
  -- the twist rate vanishes, otherwise the twist energy would be positive
  have hdα0 : ∀ s ∈ Icc 0 L, dα s = 0 := by
    intro s hs
    by_contra hne
    have hpos : 0 < ∫ s in (0)..L, 1 / 2 * C * dα s ^ 2 :=
      intervalIntegral.integral_pos hL ((hdα.pow 2).const_smul (1 / 2 * C) |>.congr
        (fun x _ => by simp [smul_eq_mul]))
        (fun x _ => by positivity) ⟨s, hs, by have := pow_pos (abs_pos.mpr hne) 2; rw [sq_abs] at this; positivity⟩
    linarith
  -- hence `α` is constant, equal to `α(0) = 0`
  have hconst := eq_of_hasDerivAt_zero (fun x hx => (hdα0 x hx) ▸ hα x hx)
  intro s hs
  rw [hconst s hs, ← hconst 0 ⟨le_rfl, hL.le⟩, hα0]

end WireSE3.Bishop
