/-
# The planar wire: material force, line load and inner-wall concavity

Smooth setting of Theorem 5.4(i), Corollary 5.5 (planar case, eq. (15)) and the
remark on contact arcs of constant curvature (not in the current text of the paper).

The wire is parameterized by arc length `s ∈ [0, ℓ]`. Its tangent is `t = (cos θ, sin θ)` and
its normal is `ν = (-sin θ, cos θ)`, so `t' = κ ν` with `κ = θ'` the signed curvature.
The internal force is `n = (n₁, n₂)`. The bending moment of the isotropic straight wire is
`m = B κ` (out of the plane). The balance laws of a Kirchhoff rod loaded by a frictionless
wall are

* force balance `n' = λ ν` (the wall pushes normal to the wire, with signed density `λ`),
* moment balance `m' + t × n = 0`, that is `B κ' + (cos θ · n₂ - sin θ · n₁) = 0`.

On a contact arc where the wall normal is `ν`, `κ = t' · n̂` is the curvature toward the wall,
`λ ≥ 0` is the line load, `κ > 0` on an inner wall and `κ < 0` on an outer wall.
-/
import WireSE3.Basic

open Set Real

namespace WireSE3.Planar

/-- A smooth planar equilibrium of an isotropic straight wire of bending stiffness `B` and
length `ℓ` against a frictionless wall. `dκ` and `ddκ` are the first two derivatives of the
curvature. -/
structure Equilibrium (B ℓ : ℝ) where
  θ : ℝ → ℝ
  κ : ℝ → ℝ
  dκ : ℝ → ℝ
  ddκ : ℝ → ℝ
  n₁ : ℝ → ℝ
  n₂ : ℝ → ℝ
  lam : ℝ → ℝ
  hθ : ∀ s ∈ Icc 0 ℓ, HasDerivAt θ (κ s) s
  hκ : ∀ s ∈ Icc 0 ℓ, HasDerivAt κ (dκ s) s
  hdκ : ∀ s ∈ Icc 0 ℓ, HasDerivAt dκ (ddκ s) s
  /-- force balance, first component of `n' = λ ν` -/
  hn₁ : ∀ s ∈ Icc 0 ℓ, HasDerivAt n₁ (-(lam s) * sin (θ s)) s
  /-- force balance, second component of `n' = λ ν` -/
  hn₂ : ∀ s ∈ Icc 0 ℓ, HasDerivAt n₂ (lam s * cos (θ s)) s
  /-- moment balance `m' + t × n = 0` with `m = B κ` -/
  moment : ∀ s ∈ Icc 0 ℓ, B * dκ s + (cos (θ s) * n₂ s - sin (θ s) * n₁ s) = 0

variable {B ℓ : ℝ} (E : Equilibrium B ℓ)

noncomputable section
namespace Equilibrium

/-- Axial force `N = n · t`. -/
def N (s : ℝ) : ℝ := E.n₁ s * cos (E.θ s) + E.n₂ s * sin (E.θ s)

/-- Shear force `S = n · ν`. -/
def S (s : ℝ) : ℝ := -(E.n₁ s) * sin (E.θ s) + E.n₂ s * cos (E.θ s)

/-- The material force `H = N + ½ B κ²` of the isotropic straight wire (eq. (13)). -/
def H (s : ℝ) : ℝ := E.N s + B / 2 * E.κ s ^ 2

/-- The moment balance says `S = -B κ'`. -/
lemma S_eq (s : ℝ) (hs : s ∈ Icc 0 ℓ) : E.S s = -B * E.dκ s := by
  have := E.moment s hs
  unfold S; linarith

/-- Tangential force balance in the moving frame: `N' = κ S`. -/
lemma hasDerivAt_N (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    HasDerivAt E.N (E.κ s * E.S s) s := by
  have h : HasDerivAt (fun x => E.n₁ x * cos (E.θ x) + E.n₂ x * sin (E.θ x)) _ s :=
    ((E.hn₁ s hs).mul (E.hθ s hs).cos).add ((E.hn₂ s hs).mul (E.hθ s hs).sin)
  refine h.congr_deriv ?_
  simp only [S]; ring

/-- Normal force balance in the moving frame: `S' + κ N = λ`. -/
lemma hasDerivAt_S (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    HasDerivAt E.S (E.lam s - E.κ s * E.N s) s := by
  have h : HasDerivAt (fun x => -(E.n₁ x) * sin (E.θ x) + E.n₂ x * cos (E.θ x)) _ s :=
    (((E.hn₁ s hs).neg).mul (E.hθ s hs).sin).add ((E.hn₂ s hs).mul (E.hθ s hs).cos)
  refine h.congr_deriv ?_
  simp only [N, Pi.neg_apply]
  have := sin_sq_add_cos_sq (E.θ s)
  linear_combination (E.lam s) * this

/-- **Theorem 5.4 (planar, smooth): conservation of the material force.**
`H' = 0` along the wire, across frictionless contact. -/
theorem hasDerivAt_H (s : ℝ) (hs : s ∈ Icc 0 ℓ) : HasDerivAt E.H 0 s := by
  have h : HasDerivAt (fun x => E.N x + B / 2 * E.κ x ^ 2) _ s :=
    (E.hasDerivAt_N s hs).add (((E.hκ s hs).pow 2).const_mul (B / 2))
  refine h.congr_deriv ?_
  rw [E.S_eq s hs]
  push_cast
  ring

/-- `H` is constant on `[0, ℓ]`. -/
theorem H_eq_H_tip (s : ℝ) (hs : s ∈ Icc 0 ℓ) : E.H s = E.H ℓ :=
  eq_of_hasDerivAt_zero (fun x hx => E.hasDerivAt_H x hx) s hs

/-- A floating tip carries no force and no moment: `n(ℓ) = 0` and `m(ℓ) = B κ(ℓ) = 0`. -/
def FloatingTip : Prop := E.n₁ ℓ = 0 ∧ E.n₂ ℓ = 0 ∧ E.κ ℓ = 0

/-- **Theorem 5.4(i), floating tip.** If the tip floats, `H ≡ 0` and the wire is compressed by
`½ B κ²`: `N = -½ B κ²`. -/
theorem floating_tip (hf : E.FloatingTip) (s : ℝ) (hs : s ∈ Icc 0 ℓ) :
    E.H s = 0 ∧ E.N s = -(B / 2) * E.κ s ^ 2 := by
  obtain ⟨h1, h2, h3⟩ := hf
  have hHl : E.H ℓ = 0 := by simp [H, N, h1, h2, h3]
  have hH : E.H s = 0 := (E.H_eq_H_tip s hs).trans hHl
  refine ⟨hH, ?_⟩
  unfold H at hH; linarith

/-- In general `N = H - ½ B κ²` along the whole wire, in contact and out of it. -/
theorem N_eq (s : ℝ) (hs : s ∈ Icc 0 ℓ) : E.N s = E.H ℓ - B / 2 * E.κ s ^ 2 := by
  have := E.H_eq_H_tip s hs
  simp only [H] at this ⊢; linarith

/-- **Corollary 5.5, eq. (15), pointwise.** At an interior point of the wire the line load is
`λ = H κ - B (κ'' + ½ κ³)`, with `H` the constant material force. -/
theorem lineLoad (s : ℝ) (hs : s ∈ Ioo 0 ℓ) :
    E.lam s = E.H ℓ * E.κ s - B * (E.ddκ s + 1 / 2 * E.κ s ^ 3) := by
  have hs' : s ∈ Icc 0 ℓ := Ioo_subset_Icc_self hs
  have hS := E.hasDerivAt_S s hs'
  -- `S = -B κ'` on the neighbourhood `(0, ℓ)` of `s`, so `S' = -B κ''` at `s`
  have heq : E.S =ᶠ[nhds s] fun y => -B * E.dκ y :=
    Filter.eventually_of_mem (Ioo_mem_nhds hs.1 hs.2)
      (fun y hy => E.S_eq y (Ioo_subset_Icc_self hy))
  have hS' : HasDerivAt E.S (-B * E.ddκ s) s :=
    ((E.hdκ s hs').const_mul (-B)).congr_of_eventuallyEq heq
  have := hS.unique hS'
  rw [E.N_eq s hs'] at this
  linear_combination this

/-- **Eq. (16): inner-wall concavity.** If the tip floats, `B > 0`, and the line load is
nonnegative at an interior point, then `κ'' ≤ -½ κ³` there. -/
theorem concavity (hf : E.FloatingTip) (hB : 0 < B) (s : ℝ) (hs : s ∈ Ioo 0 ℓ)
    (hlam : 0 ≤ E.lam s) : E.ddκ s ≤ -(1 / 2) * E.κ s ^ 3 := by
  have hL := E.lineLoad s hs
  have hH : E.H ℓ = 0 :=
    (E.floating_tip hf ℓ ⟨(hs.1.trans hs.2).le, le_rfl⟩).1
  rw [hH, zero_mul, zero_sub] at hL
  have : 0 ≤ -B * (E.ddκ s + 1 / 2 * E.κ s ^ 3) := by linarith
  have h2 : E.ddκ s + 1 / 2 * E.κ s ^ 3 ≤ 0 := by
    by_contra hc
    have hc' := not_le.mp hc
    nlinarith
  linarith

/-- On an inner wall, `κ > 0`, the curvature is strictly concave: `κ'' < 0`. -/
theorem concavity_strict (hf : E.FloatingTip) (hB : 0 < B) (s : ℝ) (hs : s ∈ Ioo 0 ℓ)
    (hlam : 0 ≤ E.lam s) (hκ : 0 < E.κ s) : E.ddκ s < 0 := by
  have := E.concavity hf hB s hs hlam
  have : 0 < E.κ s ^ 3 := pow_pos hκ 3
  linarith

/-- **No inner-wall arc of constant curvature.** If the tip floats and `B > 0`, the wire
cannot press on the wall (`λ ≥ 0`) along an interval `(a, b) ⊆ (0, ℓ)` on which its curvature
is a positive constant. -/
theorem no_constant_curvature_contact (hf : E.FloatingTip) (hB : 0 < B)
    {a b c : ℝ} (hab : a < b) (h0 : 0 ≤ a) (hbℓ : b ≤ ℓ) (hc : 0 < c)
    (hκ : ∀ s ∈ Ioo a b, E.κ s = c) (hlam : ∀ s ∈ Ioo a b, 0 ≤ E.lam s) : False := by
  set s := (a + b) / 2 with hs_def
  have hs : s ∈ Ioo a b := ⟨by linarith, by linarith⟩
  have hs0 : s ∈ Ioo 0 ℓ := ⟨by linarith [hs.1], by linarith [hs.2]⟩
  -- `κ' = 0` on `(a, b)`, hence `κ'' = 0` at `s`
  have hdk : ∀ y ∈ Ioo a b, E.dκ y = 0 := by
    intro y hy
    have hy0 : y ∈ Icc 0 ℓ := ⟨by linarith [hy.1], by linarith [hy.2]⟩
    have h1 := E.hκ y hy0
    have heq : E.κ =ᶠ[nhds y] fun _ => c :=
      Filter.eventually_of_mem (Ioo_mem_nhds hy.1 hy.2) (fun z hz => hκ z hz)
    exact h1.unique ((hasDerivAt_const y c).congr_of_eventuallyEq heq)
  have hddk : E.ddκ s = 0 := by
    have h1 := E.hdκ s (Ioo_subset_Icc_self hs0)
    have heq : E.dκ =ᶠ[nhds s] fun _ => (0 : ℝ) :=
      Filter.eventually_of_mem (Ioo_mem_nhds hs.1 hs.2) (fun z hz => hdk z hz)
    exact h1.unique ((hasDerivAt_const s (0 : ℝ)).congr_of_eventuallyEq heq)
  have h := E.concavity hf hB s hs0 (hlam s hs)
  rw [hddk, hκ s hs] at h
  have : 0 < c ^ 3 := pow_pos hc 3
  linarith

/-- **Corollary 5.5, eq. (15), integrated.** Over an arc `[a, b] ⊆ (0, ℓ)`,
`∫ λ = H Δθ - B [κ'] - ½ B ∫ κ³`, where `Δθ = θ(b) - θ(a)` is the turning of the tangent. -/
theorem lineLoad_integral (hcont : ContinuousOn E.ddκ (Icc 0 ℓ)) {a b : ℝ}
    (ha : 0 < a) (hab : a ≤ b) (hb : b < ℓ) :
    ∫ s in a..b, E.lam s =
      E.H ℓ * (E.θ b - E.θ a) - B * (E.dκ b - E.dκ a) - B / 2 * ∫ s in a..b, E.κ s ^ 3 := by
  have hsub : uIcc a b ⊆ Ioo 0 ℓ := by
    rw [uIcc_of_le hab]; exact fun x hx => ⟨ha.trans_le hx.1, hx.2.trans_lt hb⟩
  have hsubI : uIcc a b ⊆ Icc 0 ℓ := hsub.trans Ioo_subset_Icc_self
  have hκc : ContinuousOn E.κ (uIcc a b) :=
    fun x hx => (E.hκ x (hsubI hx)).continuousAt.continuousWithinAt
  have i1 : IntervalIntegrable E.κ MeasureTheory.volume a b := hκc.intervalIntegrable
  have i2 : IntervalIntegrable E.ddκ MeasureTheory.volume a b :=
    (hcont.mono hsubI).intervalIntegrable
  have i3 : IntervalIntegrable (fun s => E.κ s ^ 3) MeasureTheory.volume a b :=
    (hκc.pow 3).intervalIntegrable
  have hθ : ∫ s in a..b, E.κ s = E.θ b - E.θ a :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => E.hθ x (hsubI hx)) i1
  have hk : ∫ s in a..b, E.ddκ s = E.dκ b - E.dκ a :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => E.hdκ x (hsubI hx)) i2
  have hc : ∫ s in a..b, E.lam s =
      ∫ s in a..b, (E.H ℓ * E.κ s - B * E.ddκ s - B / 2 * E.κ s ^ 3) :=
    intervalIntegral.integral_congr (fun x hx => by rw [E.lineLoad x (hsub hx)]; ring)
  rw [hc, intervalIntegral.integral_sub ((i1.const_mul _).sub (i2.const_mul _)) (i3.const_mul _),
    intervalIntegral.integral_sub (i1.const_mul _) (i2.const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, hθ, hk]

end Equilibrium
end
end WireSE3.Planar
