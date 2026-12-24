import Mathlib

/-!
# Spherical reduction of co-located near-field shading

`E` is the ambient Euclidean space, `u` a unit viewing direction, `d > 0` the depth and `g`
the spherical gradient of the depth (hence `⟪u, g⟫ = 0`).  The visible point is `d • u`.
Statements correspond to Section 1 of `docs/THEORY.md`.
-/

open scoped RealInnerProductSpace

namespace EndoGauge

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Outward (unnormalised) normal of the radial graph `u ↦ d u • u`. -/
def outwardNormal (d : ℝ) (u g : E) : E := d • u - g

/-- Unit normal oriented towards the camera. -/
noncomputable def unitNormal (d : ℝ) (u g : E) : E :=
  -((‖outwardNormal d u g‖)⁻¹ • outwardNormal d u g)

/-- Lambertian irradiance at the surface point `X` with unit normal `n` and source at `s`.
`A` collects power, gain and albedo. -/
noncomputable def irradiance (A : ℝ) (n s X : E) : ℝ := A * ⟪n, s - X⟫ / ‖s - X‖ ^ 3

/-- The vector `d • u - g` is orthogonal to every curve drawn on the radial graph. -/
theorem outwardNormal_orthogonal_curve
    {u : ℝ → E} {u' g : E} {depth : ℝ → ℝ} {t : ℝ}
    (hunit : ∀ s, ‖u s‖ = 1) (hu : HasDerivAt u u' t)
    (hd : HasDerivAt depth ⟪g, u'⟫ t) (hg : ⟪u t, g⟫ = 0) :
    ∃ X' : E, HasDerivAt (fun s => depth s • u s) X' t ∧
      ⟪outwardNormal (depth t) (u t) g, X'⟫ = 0 := by
  refine ⟨_, hd.smul hu, ?_⟩
  have h1 : ⟪u t, u t⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hunit t]; norm_num
  have h2 : ⟪u t, u'⟫ = 0 := by
    have hc : HasDerivAt (fun s => ⟪u s, u s⟫) (⟪u t, u'⟫ + ⟪u', u t⟫) t := hu.inner ℝ hu
    have hk : (fun s => ⟪u s, u s⟫) = fun _ => (1 : ℝ) := by
      funext s; rw [real_inner_self_eq_norm_sq, hunit s]; norm_num
    rw [hk] at hc
    have := hc.unique (hasDerivAt_const t (1 : ℝ))
    rw [real_inner_comm (u t) u'] at this
    linarith [real_inner_comm (u t) u']
  have h3 : ⟪g, u t⟫ = 0 := by rw [real_inner_comm]; exact hg
  simp only [outwardNormal, inner_sub_left, inner_add_right, inner_smul_left, inner_smul_right,
    RCLike.conj_to_real, h1, h2, h3]
  ring

theorem norm_outwardNormal_sq {d : ℝ} {u g : E} (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    ‖outwardNormal d u g‖ ^ 2 = d ^ 2 + ‖g‖ ^ 2 := by
  rw [outwardNormal, norm_sub_sq_real, norm_smul, inner_smul_left, hg, hu]
  simp

theorem norm_outwardNormal_pos {d : ℝ} {u g : E} (hd : 0 < d) (hu : ‖u‖ = 1)
    (hg : ⟪u, g⟫ = 0) : 0 < ‖outwardNormal d u g‖ := by
  have h := norm_outwardNormal_sq (d := d) hu hg
  have : 0 < ‖outwardNormal d u g‖ ^ 2 := by rw [h]; positivity
  rcases (norm_nonneg (outwardNormal d u g)).eq_or_lt with h0 | h0
  · rw [← h0] at this; norm_num at this
  · exact h0

theorem norm_unitNormal {d : ℝ} {u g : E} (hd : 0 < d) (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    ‖unitNormal d u g‖ = 1 := by
  have h := norm_outwardNormal_pos hd hu hg
  rw [unitNormal, norm_neg, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ h.ne']

/-- **Spherical normal identity** `n·(-u) = (1 + |∇ log d|²)^(-1/2)`. -/
theorem cos_incidence {d : ℝ} {u g : E} (hd : 0 < d) (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    ⟪unitNormal d u g, -u⟫ = (Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2))⁻¹ := by
  have hN := norm_outwardNormal_pos hd hu hg
  have hsq := norm_outwardNormal_sq (d := d) hu hg
  have huu : ⟪u, u⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hu]; norm_num
  have hgu : ⟪g, u⟫ = 0 := by rw [real_inner_comm]; exact hg
  have hin : ⟪outwardNormal d u g, u⟫ = d := by
    rw [outwardNormal, inner_sub_left, inner_smul_left, huu, hgu]; simp
  have h1 : ⟪unitNormal d u g, -u⟫ = d / ‖outwardNormal d u g‖ := by
    rw [unitNormal, inner_neg_neg, inner_smul_left, hin]; simp [div_eq_inv_mul]
  have h2 : Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) = ‖outwardNormal d u g‖ / d := by
    rw [Real.sqrt_eq_iff_mul_self_eq (by positivity) (by positivity), norm_smul, norm_inv,
      Real.norm_of_nonneg hd.le]
    field_simp
    nlinarith [hsq]
  rw [h1, h2, inv_div]

/-- Image of a radial graph with the source at the camera centre. -/
noncomputable def colocatedImage (A d : ℝ) (u g : E) : ℝ :=
  irradiance A (unitNormal d u g) 0 (d • u)

theorem colocatedImage_eq {A d : ℝ} {u g : E} (hd : 0 < d) (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    colocatedImage A d u g = A / (d ^ 2 * Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2)) := by
  have hc := cos_incidence hd hu hg
  have hin : ⟪unitNormal d u g, 0 - d • u⟫ = d * (Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2))⁻¹ := by
    rw [zero_sub, ← smul_neg, inner_smul_right, hc]
  have hn : ‖(0 : E) - d • u‖ = d := by
    rw [zero_sub, norm_neg, norm_smul, hu, Real.norm_of_nonneg hd.le, mul_one]
  rw [colocatedImage, irradiance, hin, hn]
  have : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  field_simp
  ring

/-- **Exact reduction** (Lemma 1.1): with `v = d²/2`, `∇v = d • g`, the image equation is
`|∇v|² + 4 v² = (A / I)²`. -/
theorem hamilton_jacobi {A d : ℝ} {u g : E} (hA : A ≠ 0) (hd : 0 < d) (hu : ‖u‖ = 1)
    (hg : ⟪u, g⟫ = 0) :
    ‖d • g‖ ^ 2 + 4 * (d ^ 2 / 2) ^ 2 = (A / colocatedImage A d u g) ^ 2 := by
  have hs : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hsq : Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) ^ 2 = 1 + ‖d⁻¹ • g‖ ^ 2 := Real.sq_sqrt (by positivity)
  have h : A / colocatedImage A d u g = d ^ 2 * Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := by
    rw [colocatedImage_eq hd hu hg]; field_simp
  rw [h, mul_pow, hsq, norm_smul, norm_smul, norm_inv, Real.norm_of_nonneg hd.le]
  field_simp
  ring

/-- Same radiometric constant and same `|∇v|² + 4v²` give the same image, and conversely. -/
theorem same_image_iff {A d₁ d₂ : ℝ} {u g₁ g₂ : E} (hA : 0 < A) (h₁ : 0 < d₁) (h₂ : 0 < d₂)
    (hu : ‖u‖ = 1) (hg₁ : ⟪u, g₁⟫ = 0) (hg₂ : ⟪u, g₂⟫ = 0) :
    colocatedImage A d₁ u g₁ = colocatedImage A d₂ u g₂ ↔
      ‖d₁ • g₁‖ ^ 2 + 4 * (d₁ ^ 2 / 2) ^ 2 = ‖d₂ • g₂‖ ^ 2 + 4 * (d₂ ^ 2 / 2) ^ 2 := by
  have pos : ∀ {d : ℝ} {g : E}, 0 < d → ⟪u, g⟫ = 0 → 0 < colocatedImage A d u g := by
    intro d g hd hg
    rw [colocatedImage_eq hd hu hg]
    have : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
    positivity
  rw [hamilton_jacobi hA.ne' h₁ hu hg₁, hamilton_jacobi hA.ne' h₂ hu hg₂]
  have p₁ := pos h₁ hg₁
  have p₂ := pos h₂ hg₂
  constructor
  · intro h; rw [h]
  · intro h
    have h' := (sq_eq_sq₀ (by positivity) (by positivity)).1 h
    rwa [div_eq_div_iff p₁.ne' p₂.ne', mul_right_inj' hA.ne', eq_comm] at h'

/-- Known radiometry bounds every compatible depth (Proposition 3.5):
`d'² ≤ d² / cos α`. -/
theorem depth_sq_le {A d d' : ℝ} {u g g' : E} (hA : 0 < A) (hd : 0 < d) (hd' : 0 < d')
    (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) (hg' : ⟪u, g'⟫ = 0)
    (h : colocatedImage A d u g = colocatedImage A d' u g') :
    d' ^ 2 ≤ d ^ 2 / ⟪unitNormal d u g, -u⟫ := by
  have e := (same_image_iff hA hd hd' hu hg hg').1 h
  have hs : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hsq : Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) ^ 2 = 1 + ‖d⁻¹ • g‖ ^ 2 := Real.sq_sqrt (by positivity)
  rw [cos_incidence hd hu hg, div_inv_eq_mul]
  refine (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 ?_
  have : (d ^ 2 * Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2)) ^ 2 = ‖d • g‖ ^ 2 + 4 * (d ^ 2 / 2) ^ 2 := by
    rw [mul_pow, hsq, norm_smul, norm_smul, norm_inv, Real.norm_of_nonneg hd.le]
    field_simp; ring
  rw [this, e]
  nlinarith [sq_nonneg ‖d' • g'‖]

end EndoGauge
