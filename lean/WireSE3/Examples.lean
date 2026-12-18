/-
# The hypotheses are satisfiable

A straight, unloaded wire satisfies every structure used in the development, so none of the
theorems holds vacuously.
-/
import WireSE3.Planar
import WireSE3.Spatial

open Set

namespace WireSE3.Examples

/-- A straight planar wire with no force and no load. -/
def straightPlanar (B ℓ : ℝ) : Planar.Equilibrium B ℓ where
  θ := fun _ => 0
  κ := fun _ => 0
  dκ := fun _ => 0
  ddκ := fun _ => 0
  n₁ := fun _ => 0
  n₂ := fun _ => 0
  lam := fun _ => 0
  hθ := fun s _ => hasDerivAt_const s 0
  hκ := fun s _ => hasDerivAt_const s 0
  hdκ := fun s _ => hasDerivAt_const s 0
  hn₁ := fun s _ => by simpa using hasDerivAt_const s (0 : ℝ)
  hn₂ := fun s _ => by simpa using hasDerivAt_const s (0 : ℝ)
  moment := fun s _ => by simp

example (B ℓ : ℝ) : (straightPlanar B ℓ).FloatingTip := by
  simp [Planar.Equilibrium.FloatingTip, straightPlanar]

/-- The unit vector `e₁`. -/
def e₁ : V3 := ![1, 0, 0]

/-- A straight spatial wire along `e₁`. -/
def straightShape (ℓ : ℝ) (hℓ : 0 < ℓ) : Spatial.Shape ℓ where
  t := fun _ => e₁
  t₁ := fun _ => 0
  t₂ := fun _ => 0
  hℓ := hℓ
  ht := fun s _ => hasDerivAt_const s e₁
  ht₁ := fun s _ => hasDerivAt_const s 0
  unit := fun _ _ => by simp [e₁]

/-- The straight spatial wire with no force and no load. -/
def straightSpatial (B ℓ : ℝ) (hℓ : 0 < ℓ) : Spatial.Equilibrium B ℓ (straightShape ℓ hℓ) where
  n := fun _ => 0
  lam := fun _ => 0
  nhat := fun _ => ![0, 1, 0]
  hn := fun s _ => by simpa using hasDerivAt_const s (0 : V3)
  tangency := fun _ _ => by simp [straightShape, e₁]
  moment := fun _ _ => by simp [straightShape]

example (B ℓ : ℝ) (hℓ : 0 < ℓ) : (straightSpatial B ℓ hℓ).FloatingTip := by
  simp [Spatial.Equilibrium.FloatingTip, straightSpatial, straightShape]

end WireSE3.Examples
