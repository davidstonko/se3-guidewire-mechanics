# WireSE3: a Lean 4 formalization of the core proofs

This is a Lean 4 / Mathlib formalization of the core results of
"Stiff Guidewire-Blood Vessel Mechanics on SE(3)" (numbered as in draft v28),
in the smooth setting.

It builds with no `sorry`. Every theorem depends only on Lean's three standard axioms
(`propext`, `Classical.choice`, `Quot.sound`).

## Build

```
lake exe cache get   # downloads the compiled Mathlib
lake build
```

Versions: toolchain `leanprover/lean4:v4.37.0-rc2`, Mathlib commit `d7869cba2319` (pinned in
`lake-manifest.json`).

## What "smooth setting" means

The paper proves its results at a constrained minimizer. There the contact force is a Radon
measure and the moment is only Lipschitz. Here every field is differentiable on `[0, ℓ]`, and
the contact force has a density `λ`.

- The balance laws of the wire, `n' = λ n̂` and `m' + t × n = 0`, are hypotheses (fields of a
  structure). They are not derived from the multiplier rule of Theorem 5.2.
- Frictionless contact is the hypothesis `n̂ · t = 0` (the tangency of Theorem 5.2(ii)).
- For the isotropic straight wire the moment is `m = B t × t'` (proof of Theorem 5.4).

What is proved is the algebra and calculus from those balance laws to the paper's conclusions.

## Map from the paper to the code

| Paper | Lean (namespace `WireSE3`) | File |
|---|---|---|
| Theorem 5.4: H is constant, planar | `Planar.Equilibrium.hasDerivAt_H`, `H_eq_H_tip` | Planar.lean |
| Theorem 5.4(i): floating tip gives H = 0 and N = −½Bκ², planar | `Planar.Equilibrium.floating_tip`, `N_eq` | Planar.lean |
| Corollary 5.5, eq. (15), pointwise: λ = Hκ − B(κ'' + ½κ³) | `Planar.Equilibrium.lineLoad` | Planar.lean |
| Not in the paper: eq. (15) integrated: ∫λ = HΔθ − B[κ'] − ½B∫κ³ | `Planar.Equilibrium.lineLoad_integral` | Planar.lean |
| Not in the paper: κ'' ≤ −½κ³, and κ'' < 0 on an inner wall | `Planar.Equilibrium.concavity`, `concavity_strict` | Planar.lean |
| Not in the paper: no inner-wall contact arc of constant curvature | `Planar.Equilibrium.no_constant_curvature_contact` | Planar.lean |
| Theorem 5.4: H is constant, in space (isotropic straight wire) | `Spatial.Equilibrium.hasDerivAt_H`, `H_eq_H_tip` | Spatial.lean |
| Theorem 5.4(i): floating tip, in space | `Spatial.Equilibrium.floating_tip` | Spatial.lean |
| Corollary 5.5, eq. (14): n = −½Bκ²t − B(t'' + κ²t) | `Spatial.Equilibrium.n_eq`, `n_of_floating` | Spatial.lean |
| Corollary 5.5: uniqueness of the contact force, floating tip | `Spatial.contact_unique_floating` | Spatial.lean |
| Not in the paper: uniqueness when the wire is bent off contact | `Spatial.contact_unique_of_bent` | Spatial.lean |
| Not in the paper: the line load in the Frenet frame | `Spatial.Equilibrium.lineLoad_frenet` | Frenet.lean |
| Not in the paper: helix, inner side: τ² ≥ ½κ² | `Spatial.helix_inner` | Frenet.lean |
| Not in the paper: helix, outer side: −H ≥ B(τ² − ½κ²) | `Spatial.helix_outer` | Frenet.lean |
| Not in the paper: helical buckling, load rF²/(4B) to leading order | `Spatial.helix_buckling` | Frenet.lean |
| Lemma 2.1(ii): rotating a frame by α adds α' to ω₁ | `Clock.NormalPair.ω₁_rotate` | Clock.lean |
| Proposition 2.2(i): the rate r | `Clock.clock_rate`, `Clock.clock_frame_unit` | Clock.lean |
| Proposition 2.2(ii): Bishop angle α = −∫r, clock position θ + α | `Clock.NormalPair.bishop_iff`, `bishop_angle`, `clock_position` | Clock.lean |
| Proposition 2.2(iii): Δθ = ∫r₁ − ∫r₂ | `Clock.clock_shift` | Clock.lean |
| Proposition 2.2(iv): r = 0 in a plane containing a or perpendicular to it | `Clock.planar_rate`, `planar_rate_zero_in_plane`, `planar_rate_zero_perp` | Clock.lean |
| Lemma 2.1(ii) and §2.3: ω₂² + ω₃² = \|w''\|², and the Bishop frame is the unique minimizer | `Bishop.curvature_sq`, `energy_density`, `bishop_minimizes` | Bishop.lean |
| Proposition 5.6(i), (ii), (iii) | `Length.Setting.min_le`, `continuation_minimizes`, `continuation_local_min` | Length.lean |
| Proposition 5.6(ii): zero energy beyond ℓ₁ means straight | `Length.straight_of_tail_zero` | Length.lean |
| The hypotheses are satisfiable (straight wire) | `Examples.straightPlanar`, `straightSpatial` | Examples.lean |

`Basic.lean` holds shared calculus lemmas: product rules for dot products, constancy from a zero
derivative, uniqueness of derivatives up to the endpoints of `[a, b]`, and "`t × v = 0` with
`|t| = 1` implies `v = (t · v) t`".

## Scope notes

- **Proposition 5.6** is formalized in abstract form. Restriction keeps a configuration
  admissible, the energy splits as `E₂ = E₁ ∘ res + tail` with `tail ≥ 0`, and the straight
  continuation restricts back and adds no energy. The proof uses only these properties.
  In part (iii), "restriction does not increase the norm" is stated as a 1-Lipschitz hypothesis.
- **The Bishop-frame result (§2.3)** takes the Bishop frame as given. Its existence and uniqueness (a linear ODE with
  skew coefficient) are not formalized.
- **The Frenet form** assumes a Frenet frame on the contact arc, where κ > 0.
- **The helical-buckling statement** is the exact identity λ = rF²/(4B) + ½κ²(rF + Bκ) for a
  helix (κ = r(κ² + τ²)). The leading-order reading is in the docstring.

## Not formalized

- Existence of a minimizer (Theorem 4.1).
- The multiplier rule and its constraint qualification (Theorem 5.2, Proposition 5.3).
- The reach results (Lemma 3.1, Lemma S1, Proposition S2).
- The measure-valued and Lipschitz regularity of the paper's setting.
- The tip-contact sign H = −μ({ℓ}) t·n̂ ≤ 0.
- Lemma 2.1(i).

Rebuilt from a clean checkout on 18 December 2026 with the pinned toolchain. The build completed with no errors and no `sorry`.
