/-
# The spatial wire: material force, floating tip, and the contact force from the shape

Smooth setting of Theorem 5.4(i) and Corollary 5.5 for the isotropic straight wire in ℝ³.

The centerline of the wire is parameterized by arc length on `[0, ℓ]`, with unit tangent `t`,
`t' = t₁` and `t'' = t₂`, so `κ² = |t'|²`. The internal force is `n`. The wall pushes with a
line load of density `λ ≥ 0` along the unit wall normal `n̂`, which is normal to the wire
because the wall is frictionless. The moment of the isotropic straight wire is
`m = B t × t'` (the twisting moment `C ω₁` vanishes, see the remark after Theorem 5.2), so the
balance laws are

* force balance `n' = λ n̂` with `n̂ · t = 0`,
* moment balance `m' + t × n = 0`, that is `t × (B t'' + n) = 0`.
-/
import WireSE3.Basic

open Set

namespace WireSE3.Spatial

/-- A smooth unit-speed curve on `[0, ℓ]`, given by its tangent and its first two
derivatives. -/
structure Shape (ℓ : ℝ) where
  t : ℝ → V3
  t₁ : ℝ → V3
  t₂ : ℝ → V3
  hℓ : 0 < ℓ
  ht : ∀ s ∈ Icc 0 ℓ, HasDerivAt t (t₁ s) s
  ht₁ : ∀ s ∈ Icc 0 ℓ, HasDerivAt t₁ (t₂ s) s
  unit : ∀ s ∈ Icc 0 ℓ, t s ⬝ᵥ t s = 1

/-- A smooth equilibrium of an isotropic straight wire of bending stiffness `B` with shape `σ`
against a frictionless wall. -/
structure Equilibrium (B ℓ : ℝ) (σ : Shape ℓ) where
  n : ℝ → V3
  lam : ℝ → ℝ
  nhat : ℝ → V3
  hn : ∀ s ∈ Icc 0 ℓ, HasDerivAt n (lam s • nhat s) s
  /-- frictionless wall: the contact force is normal to the wire -/
  tangency : ∀ s ∈ Icc 0 ℓ, nhat s ⬝ᵥ σ.t s = 0
  /-- moment balance `m' + t × n = 0` with `m = B t × t'` -/
  moment : ∀ s ∈ Icc 0 ℓ, σ.t s ×ᶜ (B • σ.t₂ s + n s) = 0

noncomputable section

namespace Shape

variable {ℓ : ℝ} (σ : Shape ℓ)

/-- Squared curvature `κ² = |t'|²`. -/
def κsq (s : ℝ) : ℝ := σ.t₁ s ⬝ᵥ σ.t₁ s

/-- `t · t' = 0`, from `|t| = 1`. -/
lemma t_dot_t₁ (s : ℝ) (hs : s ∈ Icc 0 ℓ) : σ.t s ⬝ᵥ σ.t₁ s = 0 := by
  have h := hasDerivAt_dot (σ.ht s hs) (σ.ht s hs)
  have := hasDerivAt_eq_zero_of_const_on σ.hℓ σ.unit hs h
  rw [dotProduct_comm] at this
  linarith

/-- `t · t'' = -κ²`, from `|t| = 1`. -/
lemma t_dot_t₂ (s : ℝ) (hs : s ∈ Icc 0 ℓ) : σ.t s ⬝ᵥ σ.t₂ s = -σ.κsq s := by
  have h := hasDerivAt_dot (σ.ht s hs) (σ.ht₁ s hs)
  have := hasDerivAt_eq_zero_of_const_on σ.hℓ σ.t_dot_t₁ hs h
  unfold κsq; linarith

end Shape

namespace Equilibrium

variable {B ℓ : ℝ} {σ : Shape ℓ} (E : Equilibrium B ℓ σ)

/-- Axial force `N = n · t`. -/
def N (s : ℝ) : ℝ := E.n s ⬝ᵥ σ.t s

/-- The material force `H = N + ½ B κ²` of the isotropic straight wire, eq. (13). -/
def H (s : ℝ) : ℝ := E.N s + B / 2 * σ.κsq s

/-- The moment balance determines the transverse part of the force:
`n = (N - B κ²) t - B t''`, that is `n = N t - B (t'' + κ² t)`. -/
theorem n_eq (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    E.n s = (E.N s - B * σ.κsq s) • σ.t s - B • σ.t₂ s := by
  have hv := eq_smul_of_cross_eq_zero (σ.unit s hs) (E.moment s hs)
  have hdot : σ.t s ⬝ᵥ (B • σ.t₂ s + E.n s) = E.N s - B * σ.κsq s := by
    rw [dotProduct_add, dotProduct_smul, σ.t_dot_t₂ s hs, N, dotProduct_comm, smul_eq_mul]
    ring
  rw [hdot] at hv
  rw [← hv]; abel

/-- **Theorem 5.4 (smooth, isotropic straight wire): conservation of the material force.**
`H' = 0` along the wire, across frictionless contact. -/
theorem hasDerivAt_H (s : ℝ) (hs : s ∈ Icc 0 ℓ) : HasDerivAt E.H 0 s := by
  have h1 := hasDerivAt_dot (E.hn s hs) (σ.ht s hs)
  have h2 := (hasDerivAt_dot (σ.ht₁ s hs) (σ.ht₁ s hs)).const_mul (B / 2)
  have h : HasDerivAt (fun x => E.n x ⬝ᵥ σ.t x + B / 2 * (σ.t₁ x ⬝ᵥ σ.t₁ x)) _ s := h1.add h2
  refine h.congr_deriv ?_
  rw [smul_dotProduct, E.tangency s hs, E.n_eq s hs, sub_dotProduct, smul_dotProduct,
    smul_dotProduct, σ.t_dot_t₁ s hs, dotProduct_comm (σ.t₂ s) (σ.t₁ s)]
  simp only [smul_eq_mul]
  ring

/-- `H` is constant on `[0, ℓ]`. -/
theorem H_eq_H_tip (s : ℝ) (hs : s ∈ Icc 0 ℓ) : E.H s = E.H ℓ :=
  eq_of_hasDerivAt_zero (fun x hx => E.hasDerivAt_H x hx) s hs

/-- A floating tip carries no force, `n(ℓ) = 0`, and no moment, `m(ℓ) = B t × t' = 0`. -/
def FloatingTip : Prop := E.n ℓ = 0 ∧ B • (σ.t ℓ ×ᶜ σ.t₁ ℓ) = 0

/-- A floating tip has zero curvature at the tip (if `B ≠ 0`). -/
lemma t₁_tip (hB : B ≠ 0) (hf : E.FloatingTip) : σ.t₁ ℓ = 0 := by
  have hℓ : ℓ ∈ Icc 0 ℓ := ⟨σ.hℓ.le, le_rfl⟩
  have hc : σ.t ℓ ×ᶜ σ.t₁ ℓ = 0 := (smul_eq_zero.mp hf.2).resolve_left hB
  have := eq_smul_of_cross_eq_zero (σ.unit ℓ hℓ) hc
  rw [σ.t_dot_t₁ ℓ hℓ, zero_smul] at this
  exact this

/-- **Theorem 5.4(i), floating tip, in space.** If the tip floats, `H ≡ 0` and
`N = -½ B κ²`: the wire is compressed wherever it is bent. -/
theorem floating_tip (hB : B ≠ 0) (hf : E.FloatingTip) (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    E.H s = 0 ∧ E.N s = -(B / 2) * σ.κsq s := by
  have hHl : E.H ℓ = 0 := by
    simp [H, N, Shape.κsq, hf.1, E.t₁_tip hB hf]
  have hH : E.H s = 0 := (E.H_eq_H_tip s hs).trans hHl
  refine ⟨hH, ?_⟩
  unfold H at hH; linarith

/-- **Corollary 5.5, shape formula.** If the tip floats, the internal force is determined by
the shape of the wire alone: `n = -½ B κ² t - B (t'' + κ² t)`. -/
theorem n_of_floating (hB : B ≠ 0) (hf : E.FloatingTip) (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    E.n s = (-(B / 2) * σ.κsq s) • σ.t s - B • (σ.t₂ s + σ.κsq s • σ.t s) := by
  rw [E.n_eq s hs, (E.floating_tip hB hf s hs).2, smul_add, smul_smul]
  module

end Equilibrium

/-- **Corollary 5.5 (uniqueness of the contact force), floating tip.** Two equilibria with the
same shape and a floating tip have the same internal force, and the same line load wherever
their wall normals agree. -/
theorem contact_unique_floating {B ℓ : ℝ} {σ : Shape ℓ} (hB : B ≠ 0)
    (E₁ E₂ : Equilibrium B ℓ σ) (hf₁ : E₁.FloatingTip) (hf₂ : E₂.FloatingTip)
    (s : ℝ) (hs : s ∈ Icc 0 ℓ) (hnhat : E₁.nhat s = E₂.nhat s)
    (hunit : E₁.nhat s ⬝ᵥ E₁.nhat s = 1) :
    E₁.n s = E₂.n s ∧ E₁.lam s = E₂.lam s := by
  have hn : ∀ x ∈ Icc 0 ℓ, E₁.n x = E₂.n x := fun x hx => by
    rw [E₁.n_of_floating hB hf₁ x hx, E₂.n_of_floating hB hf₂ x hx]
  refine ⟨hn s hs, ?_⟩
  have h := hasDerivAt_unique_of_eqOn σ.hℓ hn hs (E₁.hn s hs) (E₂.hn s hs)
  rw [← hnhat] at h
  have := congrArg (fun v => v ⬝ᵥ E₁.nhat s) h
  simp only [smul_dotProduct, hunit, smul_eq_mul, mul_one] at this
  exact this

/-- **Corollary 5.5 (uniqueness of the contact force), bent free arc.** For two equilibria with
the same shape, the difference of the axial forces is constant, and it vanishes if at some
point both line loads are zero (the point is off the contact set) and the wire is bent there.
Then the internal forces agree everywhere. -/
theorem contact_unique_of_bent {B ℓ : ℝ} {σ : Shape ℓ} (E₁ E₂ : Equilibrium B ℓ σ)
    (s₀ : ℝ) (hs₀ : s₀ ∈ Icc 0 ℓ) (hl₁ : E₁.lam s₀ = 0) (hl₂ : E₂.lam s₀ = 0)
    (hbent : σ.t₁ s₀ ≠ 0) (s : ℝ) (hs : s ∈ Icc 0 ℓ) : E₁.n s = E₂.n s := by
  -- `n₁ - n₂ = φ t` with `φ = (n₁ - n₂) · t`
  have hpar : ∀ x ∈ Icc 0 ℓ, E₁.n x - E₂.n x = (E₁.N x - E₂.N x) • σ.t x := by
    intro x hx
    rw [E₁.n_eq x hx, E₂.n_eq x hx]
    module
  -- `φ' = 0`
  have hφ : ∀ x ∈ Icc 0 ℓ, HasDerivAt (fun y => E₁.N y - E₂.N y) 0 x := by
    intro x hx
    have h1 := hasDerivAt_dot (E₁.hn x hx) (σ.ht x hx)
    have h2 := hasDerivAt_dot (E₂.hn x hx) (σ.ht x hx)
    refine (h1.sub h2).congr_deriv ?_
    rw [smul_dotProduct, smul_dotProduct, E₁.tangency x hx, E₂.tangency x hx]
    simp only [smul_zero, zero_add]
    rw [← sub_dotProduct, hpar x hx, smul_dotProduct, σ.t_dot_t₁ x hx, smul_zero]
  have hconst := eq_of_hasDerivAt_zero hφ
  set c := E₁.N ℓ - E₂.N ℓ with hc
  -- differentiate `n₁ - n₂ = c t` at `s₀`
  have hd1 : HasDerivAt (fun y => E₁.n y - E₂.n y) (E₁.lam s₀ • E₁.nhat s₀ - E₂.lam s₀ • E₂.nhat s₀) s₀ :=
    (E₁.hn s₀ hs₀).sub (E₂.hn s₀ hs₀)
  have hd2 : HasDerivAt (fun y => c • σ.t y) (c • σ.t₁ s₀) s₀ := (σ.ht s₀ hs₀).const_smul c
  have heq : ∀ x ∈ Icc 0 ℓ, E₁.n x - E₂.n x = c • σ.t x := fun x hx => by
    rw [hpar x hx, hconst x hx]
  have := hasDerivAt_unique_of_eqOn σ.hℓ heq hs₀ hd1 hd2
  rw [hl₁, hl₂, zero_smul, zero_smul, sub_zero] at this
  have hc0 : c = 0 := by
    by_contra hc0
    exact hbent ((smul_eq_zero.mp this.symm).resolve_left hc0)
  have := heq s hs
  rw [hc0, zero_smul, sub_eq_zero] at this
  exact this

end
end WireSE3.Spatial
