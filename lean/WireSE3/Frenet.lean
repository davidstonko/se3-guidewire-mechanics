/-
# The spatial line load in the Frenet frame and helical contact

Smooth setting. These forms are not in the current text of the paper.

Along a contact arc where `κ > 0` the wire has a Frenet frame `(t, 𝒩, b)` with curvature `κ` and
torsion `τ`: `t' = κ 𝒩`, `𝒩' = -κ t + τ b`, `b' = -τ 𝒩`. The wall normal is
`n̂ = cos ψ 𝒩 + sin ψ b`. Equation (14) is

  `λ cos ψ = H κ - B (κ'' + ½ κ³ - κ τ²)`,   `λ sin ψ = -B (2 κ' τ + κ τ')`.
-/
import WireSE3.Spatial

open Set

namespace WireSE3.Spatial

/-- A Frenet frame along a shape `σ` on `[0, ℓ]`. `dκ`, `ddκ` and `dτ` are the derivatives
of the curvature and of the torsion. -/
structure Frenet {ℓ : ℝ} (σ : Shape ℓ) where
  κ : ℝ → ℝ
  dκ : ℝ → ℝ
  ddκ : ℝ → ℝ
  τ : ℝ → ℝ
  dτ : ℝ → ℝ
  nn : ℝ → V3
  bb : ℝ → V3
  hκ : ∀ s ∈ Icc 0 ℓ, HasDerivAt κ (dκ s) s
  hdκ : ∀ s ∈ Icc 0 ℓ, HasDerivAt dκ (ddκ s) s
  hτ : ∀ s ∈ Icc 0 ℓ, HasDerivAt τ (dτ s) s
  /-- `𝒩' = -κ t + τ b` -/
  hnn : ∀ s ∈ Icc 0 ℓ, HasDerivAt nn (-(κ s) • σ.t s + τ s • bb s) s
  /-- `b' = -τ 𝒩` -/
  hbb : ∀ s ∈ Icc 0 ℓ, HasDerivAt bb (-(τ s) • nn s) s
  /-- `t' = κ 𝒩` -/
  t₁_eq : ∀ s ∈ Icc 0 ℓ, σ.t₁ s = κ s • nn s
  tn : ∀ s ∈ Icc 0 ℓ, σ.t s ⬝ᵥ nn s = 0
  tb : ∀ s ∈ Icc 0 ℓ, σ.t s ⬝ᵥ bb s = 0
  nn1 : ∀ s ∈ Icc 0 ℓ, nn s ⬝ᵥ nn s = 1
  bb1 : ∀ s ∈ Icc 0 ℓ, bb s ⬝ᵥ bb s = 1
  nb : ∀ s ∈ Icc 0 ℓ, nn s ⬝ᵥ bb s = 0

noncomputable section

namespace Frenet

variable {ℓ : ℝ} {σ : Shape ℓ} (F : Frenet σ)

/-- `t'' = κ' 𝒩 + κ (-κ t + τ b)`. -/
lemma t₂_eq (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    σ.t₂ s = F.dκ s • F.nn s + F.κ s • (-(F.κ s) • σ.t s + F.τ s • F.bb s) := by
  have h : HasDerivAt (fun x => F.κ x • F.nn x) _ s := hasDerivAt_smul' (F.hκ s hs) (F.hnn s hs)
  exact hasDerivAt_unique_of_eqOn σ.hℓ F.t₁_eq hs (σ.ht₁ s hs) h

lemma κsq_eq (s : ℝ) (hs : s ∈ Icc 0 ℓ) : σ.κsq s = F.κ s ^ 2 := by
  simp only [Shape.κsq, F.t₁_eq s hs, smul_dotProduct, dotProduct_smul, F.nn1 s hs, smul_eq_mul]
  ring

end Frenet

namespace Equilibrium

variable {B ℓ : ℝ} {σ : Shape ℓ} (E : Equilibrium B ℓ σ) (F : Frenet σ)

/-- The internal force in the Frenet frame: `n = (H - ½ B κ²) t - B κ' 𝒩 - B κ τ b`. -/
lemma n_frenet (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    E.n s = (E.H ℓ - B / 2 * F.κ s ^ 2) • σ.t s - (B * F.dκ s) • F.nn s
      - (B * F.κ s * F.τ s) • F.bb s := by
  have hN : E.N s = E.H ℓ - B / 2 * F.κ s ^ 2 := by
    have h1 := E.H_eq_H_tip s hs
    have h2 : E.H s = E.N s + B / 2 * F.κ s ^ 2 := by simp only [H, F.κsq_eq s hs]
    linarith
  rw [E.n_eq s hs, hN, F.κsq_eq s hs, F.t₂_eq s hs]
  module

/-- **Line load in the Frenet frame.** On a contact arc with wall normal `n̂ = cos ψ 𝒩 + sin ψ b`,
`λ cos ψ = H κ - B (κ'' + ½ κ³ - κ τ²)` and `λ sin ψ = -B (2 κ' τ + κ τ')`. -/
theorem lineLoad_frenet (s : ℝ) (hs : s ∈ Icc 0 ℓ) (ψ : ℝ)
    (hnhat : E.nhat s = Real.cos ψ • F.nn s + Real.sin ψ • F.bb s) :
    E.lam s * Real.cos ψ = E.H ℓ * F.κ s - B * (F.ddκ s + 1 / 2 * F.κ s ^ 3 - F.κ s * F.τ s ^ 2)
    ∧ E.lam s * Real.sin ψ = -B * (2 * F.dκ s * F.τ s + F.κ s * F.dτ s) := by
  -- differentiate the Frenet form of `n`
  have hA : HasDerivAt (fun x => E.H ℓ - B / 2 * F.κ x ^ 2) _ s :=
    (((F.hκ s hs).pow 2).const_mul (B / 2)).const_sub (E.H ℓ)
  have hC : HasDerivAt (fun x => B * F.dκ x) _ s := (F.hdκ s hs).const_mul B
  have hD : HasDerivAt (fun x => B * F.κ x * F.τ x) _ s :=
    ((F.hκ s hs).const_mul B).mul (F.hτ s hs)
  have hF : HasDerivAt (fun x => (E.H ℓ - B / 2 * F.κ x ^ 2) • σ.t x - (B * F.dκ x) • F.nn x
      - (B * F.κ x * F.τ x) • F.bb x) _ s :=
    ((hasDerivAt_smul' hA (σ.ht s hs)).sub (hasDerivAt_smul' hC (F.hnn s hs))).sub
      (hasDerivAt_smul' hD (F.hbb s hs))
  have heq := hasDerivAt_unique_of_eqOn σ.hℓ (fun x hx => E.n_frenet F x hx) hs (E.hn s hs) hF
  rw [hnhat, F.t₁_eq s hs] at heq
  -- take components along `𝒩` and `b`
  have tn := F.tn s hs
  have tb := F.tb s hs
  have nn1 := F.nn1 s hs
  have bb1 := F.bb1 s hs
  have nb := F.nb s hs
  have bn : F.bb s ⬝ᵥ F.nn s = 0 := by rw [dotProduct_comm]; exact nb
  have h1 := congrArg (fun v => v ⬝ᵥ F.nn s) heq
  have h2 := congrArg (fun v => v ⬝ᵥ F.bb s) heq
  simp only [add_dotProduct, sub_dotProduct, smul_dotProduct, tn, tb, nn1, bb1,
    nb, bn, smul_eq_mul] at h1 h2
  constructor
  · linear_combination h1
  · linear_combination h2

end Equilibrium

/-! ### Helical contact

For a helix `κ` and `τ` are constant, so `κ' = κ'' = τ' = 0`, and (14) reduces to algebra. -/

/-- Inner side, `ψ = 0`, floating tip `H = 0`: the line load is `λ = B κ (τ² - ½ κ²)`, and
contact (`λ ≥ 0`) is possible exactly when `τ² ≥ ½ κ²`. -/
theorem helix_inner {B κ τ lam : ℝ} (hB : 0 < B) (hκ : 0 < κ)
    (h14 : lam * Real.cos 0 = 0 * κ - B * (0 + 1 / 2 * κ ^ 3 - κ * τ ^ 2)) :
    lam = B * κ * (τ ^ 2 - 1 / 2 * κ ^ 2) ∧ (0 ≤ lam ↔ 1 / 2 * κ ^ 2 ≤ τ ^ 2) := by
  rw [Real.cos_zero, mul_one] at h14
  have hl : lam = B * κ * (τ ^ 2 - 1 / 2 * κ ^ 2) := by linear_combination h14
  refine ⟨hl, ?_⟩
  rw [hl]
  have hBκ : 0 < B * κ := mul_pos hB hκ
  constructor
  · intro h; by_contra hc; push Not at hc; nlinarith
  · intro h; nlinarith

/-- Outer side, `ψ = π`: `λ = κ (-H + ½ B κ² - B τ²)`, and contact needs
`-H ≥ B (τ² - ½ κ²)`. With `H = 0` this is `τ² ≤ ½ κ²`. -/
theorem helix_outer {B κ τ lam H : ℝ} (hκ : 0 < κ)
    (h14 : lam * Real.cos Real.pi = H * κ - B * (0 + 1 / 2 * κ ^ 3 - κ * τ ^ 2)) :
    lam = κ * (-H + 1 / 2 * B * κ ^ 2 - B * τ ^ 2) ∧
      (0 ≤ lam ↔ B * (τ ^ 2 - 1 / 2 * κ ^ 2) ≤ -H) := by
  rw [Real.cos_pi] at h14
  have hl : lam = κ * (-H + 1 / 2 * B * κ ^ 2 - B * τ ^ 2) := by linear_combination -h14
  refine ⟨hl, ?_⟩
  rw [hl]
  constructor
  · intro h; by_contra hc; push Not at hc; nlinarith
  · intro h; nlinarith

/-- Helical buckling in a cylinder. On the outer side of a helix of radius `r` under the axial
compression `F = -H`, with `τ² = F / (2B)`, the contact load is `λ = κ (F/2 + ½ B κ²)`.
A helix of radius `r` has `κ = r (κ² + τ²)`, so `κ = O(r)`, and the exact identity
`λ = r F² / (4B) + ½ κ² (r F + B κ)` shows that the load is `r F² / (4B)` to leading order
in `r`, the classical result of Mitchell [26,47]. -/
theorem helix_buckling {B κ τ lam F r : ℝ} (hB : 0 < B)
    (h14 : lam * Real.cos Real.pi = (-F) * κ - B * (0 + 1 / 2 * κ ^ 3 - κ * τ ^ 2))
    (hτ : τ ^ 2 = F / (2 * B)) (hhelix : κ = r * (κ ^ 2 + τ ^ 2)) :
    lam = κ * (F / 2 + 1 / 2 * B * κ ^ 2) ∧
      lam = r * F ^ 2 / (4 * B) + 1 / 2 * κ ^ 2 * (r * F + B * κ) := by
  rw [Real.cos_pi] at h14
  have hB' : B ≠ 0 := hB.ne'
  have hBτ : B * τ ^ 2 = F / 2 := by rw [hτ]; field_simp
  have hl : lam = κ * (F / 2 + 1 / 2 * B * κ ^ 2) := by
    linear_combination -h14 - κ * hBτ
  refine ⟨hl, ?_⟩
  rw [hl]
  have hrτ : r * τ ^ 2 * F / 2 = r * F ^ 2 / (4 * B) := by rw [hτ]; field_simp; ring
  linear_combination (F / 2) * hhelix + hrτ

end
end WireSE3.Spatial
