import EndoGauge.Shading

/-!
# Closed-form ghost colons

For every `C¹` profile `γ` the surfaces `R²/(x²+y²) ± γ(φ)/z² = 1` have the same co-located
image with the same constant radiometric factor (Theorems 2.1 and 2.2 of `docs/THEORY.md`).
-/

open scoped RealInnerProductSpace
open Real

namespace EndoGauge

/-- Polarisation (Theorem 2.1): `a + b` and `a - b` share `|∇v|² + 4v²` iff
`⟪∇a, ∇b⟫ + 4ab = 0`. -/
theorem polarization {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (a b : ℝ) (p q : E) :
    ‖p + q‖ ^ 2 + 4 * (a + b) ^ 2 = ‖p - q‖ ^ 2 + 4 * (a - b) ^ 2 ↔ ⟪p, q⟫ + 4 * a * b = 0 := by
  rw [norm_add_sq_real, norm_sub_sq_real]
  constructor <;> intro h <;> linarith

/-- `v = d²/2` for the two members (`σ = 1` and `σ = -1`) of the closed-form pair. -/
noncomputable def ghostV (R : ℝ) (γ : ℝ → ℝ) (σ θ φ : ℝ) : ℝ :=
  R ^ 2 / (2 * sin θ ^ 2) + σ * γ φ / (2 * cos θ ^ 2)

/-- Polar derivative of `ghostV`. -/
noncomputable def ghostVθ (R : ℝ) (γ : ℝ → ℝ) (σ θ φ : ℝ) : ℝ :=
  -(R ^ 2 * cos θ / sin θ ^ 3) + σ * γ φ * sin θ / cos θ ^ 3

/-- Azimuthal derivative of `ghostV`, with `γ'` the derivative of the profile. -/
noncomputable def ghostVφ (γ' : ℝ → ℝ) (σ θ φ : ℝ) : ℝ := σ * γ' φ / (2 * cos θ ^ 2)

theorem hasDerivAt_ghostV_θ (R : ℝ) (γ : ℝ → ℝ) (σ θ φ : ℝ) (hs : sin θ ≠ 0) (hc : cos θ ≠ 0) :
    HasDerivAt (fun t => ghostV R γ σ t φ) (ghostVθ R γ σ θ φ) θ := by
  have h1 : HasDerivAt (fun t => 2 * sin t ^ 2) (2 * (2 * sin θ ^ 1 * cos θ)) θ := by
    simpa using ((hasDerivAt_sin θ).pow 2).const_mul 2
  have h2 : HasDerivAt (fun t => 2 * cos t ^ 2) (2 * (2 * cos θ ^ 1 * -sin θ)) θ := by
    simpa using ((hasDerivAt_cos θ).pow 2).const_mul 2
  have h := ((hasDerivAt_const θ (R ^ 2)).div h1 (by positivity)).add
    ((hasDerivAt_const θ (σ * γ φ)).div h2 (by positivity))
  refine h.congr_deriv ?_
  unfold ghostVθ
  field_simp
  ring

theorem hasDerivAt_ghostV_φ (R : ℝ) {γ γ' : ℝ → ℝ} (σ θ φ : ℝ) (hγ : HasDerivAt γ (γ' φ) φ) :
    HasDerivAt (fun p => ghostV R γ σ θ p) (ghostVφ γ' σ θ φ) φ := by
  have h := ((hγ.const_mul σ).div_const (2 * cos θ ^ 2)).const_add (R ^ 2 / (2 * sin θ ^ 2))
  simpa [ghostV, ghostVφ] using h

/-- The common value of `Q² = (A/I)²`, formula (2.3). -/
noncomputable def ghostQsq (R : ℝ) (γ γ' : ℝ → ℝ) (θ φ : ℝ) : ℝ :=
  R ^ 4 / sin θ ^ 6 + γ φ ^ 2 / cos θ ^ 6 + γ' φ ^ 2 / (4 * sin θ ^ 2 * cos θ ^ 4)

theorem ghost_energy (R : ℝ) (γ γ' : ℝ → ℝ) (σ θ φ : ℝ) (hσ : σ ^ 2 = 1) (hs : sin θ ≠ 0)
    (hc : cos θ ≠ 0) :
    ghostVθ R γ σ θ φ ^ 2 + (ghostVφ γ' σ θ φ / sin θ) ^ 2 + 4 * ghostV R γ σ θ φ ^ 2 =
      ghostQsq R γ γ' θ φ := by
  have hid := sin_sq_add_cos_sq θ
  unfold ghostVθ ghostVφ ghostV ghostQsq
  generalize sin θ = s at *
  generalize cos θ = c at *
  have key : (-(R ^ 2 * c / s ^ 3) + σ * γ φ * s / c ^ 3) ^ 2 + (σ * γ' φ / (2 * c ^ 2) / s) ^ 2
      + 4 * (R ^ 2 / (2 * s ^ 2) + σ * γ φ / (2 * c ^ 2)) ^ 2 =
      R ^ 4 * (s ^ 2 + c ^ 2) / s ^ 6 + σ ^ 2 * γ φ ^ 2 * (s ^ 2 + c ^ 2) / c ^ 6
        + σ ^ 2 * γ' φ ^ 2 / (4 * s ^ 2 * c ^ 4) := by
    field_simp
    ring
  rw [key, hid, hσ]
  ring

/-! ### Realisation in three-dimensional space -/

/-- Ambient space. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- Viewing direction at colatitude `θ` and azimuth `φ`. -/
noncomputable def dir (θ φ : ℝ) : Space := !₂[sin θ * cos φ, sin θ * sin φ, cos θ]
/-- Polar unit tangent vector. -/
noncomputable def eθ (θ φ : ℝ) : Space := !₂[cos θ * cos φ, cos θ * sin φ, -sin θ]
/-- Azimuthal unit tangent vector. -/
noncomputable def eφ (φ : ℝ) : Space := !₂[-sin φ, cos φ, 0]

theorem inner3 (x y : Space) : ⟪x, y⟫ = x 0 * y 0 + x 1 * y 1 + x 2 * y 2 := by
  rw [PiLp.inner_apply, Fin.sum_univ_three]
  simp [mul_comm]

theorem inner_dir_dir (θ φ : ℝ) : ⟪dir θ φ, dir θ φ⟫ = 1 := by
  rw [inner3]; simp [dir]
  nlinarith [sin_sq_add_cos_sq θ, sin_sq_add_cos_sq φ, sq_nonneg (sin θ)]

theorem norm_dir (θ φ : ℝ) : ‖dir θ φ‖ = 1 := by
  have h : ‖dir θ φ‖ ^ 2 = 1 := by rw [← real_inner_self_eq_norm_sq, inner_dir_dir]
  nlinarith [norm_nonneg (dir θ φ)]

/-- Spherical gradient with polar derivative `a` and azimuthal derivative `b`. -/
noncomputable def sphGrad (θ φ a b : ℝ) : Space := a • eθ θ φ + (b / sin θ) • eφ φ

theorem inner_dir_sphGrad (θ φ a b : ℝ) : ⟪dir θ φ, sphGrad θ φ a b⟫ = 0 := by
  rw [inner3]; simp [dir, sphGrad, eθ, eφ]
  linear_combination a * sin θ * cos θ * sin_sq_add_cos_sq φ

theorem norm_sphGrad_sq (θ φ a b : ℝ) : ‖sphGrad θ φ a b‖ ^ 2 = a ^ 2 + (b / sin θ) ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner3]; simp [sphGrad, eθ, eφ]
  linear_combination (a ^ 2 * cos θ ^ 2 + (b / sin θ) ^ 2) * sin_sq_add_cos_sq φ +
    a ^ 2 * sin_sq_add_cos_sq θ

/-- `sphGrad` is the spherical gradient: it represents the derivative of a scalar field along
the two coordinate curves of the sphere. -/
theorem sphGrad_represents (θ φ a b : ℝ) (hs : sin θ ≠ 0) :
    ⟪sphGrad θ φ a b, eθ θ φ⟫ = a ∧ ⟪sphGrad θ φ a b, sin θ • eφ φ⟫ = b := by
  constructor
  · rw [inner3]; simp [sphGrad, eθ, eφ]
    linear_combination a * cos θ ^ 2 * sin_sq_add_cos_sq φ + a * sin_sq_add_cos_sq θ
  · rw [inner3]; simp [sphGrad, eθ, eφ]
    have : b / sin θ * sin θ = b := div_mul_cancel₀ b hs
    linear_combination (b / sin θ * sin θ) * sin_sq_add_cos_sq φ + this

/-- Depth of a member of the pair. -/
noncomputable def ghostDepth (R : ℝ) (γ : ℝ → ℝ) (σ θ φ : ℝ) : ℝ := sqrt (2 * ghostV R γ σ θ φ)

/-- Spherical gradient of the depth, `∇d = ∇v / d`. -/
noncomputable def ghostGrad (R : ℝ) (γ γ' : ℝ → ℝ) (σ θ φ : ℝ) : Space :=
  (ghostDepth R γ σ θ φ)⁻¹ • sphGrad θ φ (ghostVθ R γ σ θ φ) (ghostVφ γ' σ θ φ)

/-- Admissibility `|γ| < R² cot² θ` makes both depths positive. -/
theorem ghostV_pos {R : ℝ} {γ : ℝ → ℝ} {σ θ φ : ℝ} (hσ : σ = 1 ∨ σ = -1) (hs : 0 < sin θ)
    (hc : 0 < cos θ) (hγ : |γ φ| * sin θ ^ 2 < R ^ 2 * cos θ ^ 2) : 0 < ghostV R γ σ θ φ := by
  have h : ghostV R γ σ θ φ =
      (R ^ 2 * cos θ ^ 2 + σ * γ φ * sin θ ^ 2) / (2 * sin θ ^ 2 * cos θ ^ 2) := by
    unfold ghostV; field_simp; ring
  rw [h]
  refine div_pos ?_ (by positivity)
  have hs2 : 0 < sin θ ^ 2 := by positivity
  rcases hσ with rfl | rfl
  · nlinarith [neg_abs_le (γ φ)]
  · nlinarith [le_abs_self (γ φ)]

/-- The depths are the derivatives claimed: `∂θ d = ∂θ v / d`. -/
theorem hasDerivAt_ghostDepth_θ {R : ℝ} {γ : ℝ → ℝ} {σ θ φ : ℝ} (hs : sin θ ≠ 0) (hc : cos θ ≠ 0)
    (hv : 0 < ghostV R γ σ θ φ) :
    HasDerivAt (fun t => ghostDepth R γ σ t φ)
      ((ghostDepth R γ σ θ φ)⁻¹ * ghostVθ R γ σ θ φ) θ := by
  have h := ((hasDerivAt_ghostV_θ R γ σ θ φ hs hc).const_mul 2).sqrt (by positivity)
  refine h.congr_deriv ?_
  unfold ghostDepth
  have : sqrt (2 * ghostV R γ σ θ φ) ≠ 0 := (sqrt_pos.2 (by positivity)).ne'
  field_simp
  ring

theorem hasDerivAt_ghostDepth_φ {R : ℝ} {γ γ' : ℝ → ℝ} {σ θ φ : ℝ} (hγ : HasDerivAt γ (γ' φ) φ)
    (hv : 0 < ghostV R γ σ θ φ) :
    HasDerivAt (fun p => ghostDepth R γ σ θ p)
      ((ghostDepth R γ σ θ φ)⁻¹ * ghostVφ γ' σ θ φ) φ := by
  have h := ((hasDerivAt_ghostV_φ R (γ' := γ') σ θ φ hγ).const_mul 2).sqrt (by positivity)
  refine h.congr_deriv ?_
  unfold ghostDepth
  have : sqrt (2 * ghostV R γ σ θ φ) ≠ 0 := (sqrt_pos.2 (by positivity)).ne'
  field_simp
  ring

/-- The surface point satisfies the quadric-like equation `R²/(x²+y²) + σ γ/z² = 1`. -/
theorem ghost_implicit {R : ℝ} {γ : ℝ → ℝ} {σ θ φ : ℝ} (hs : sin θ ≠ 0) (hc : cos θ ≠ 0)
    (hv : 0 < ghostV R γ σ θ φ) :
    let X := ghostDepth R γ σ θ φ • dir θ φ
    R ^ 2 / (X 0 ^ 2 + X 1 ^ 2) + σ * γ φ / X 2 ^ 2 = 1 := by
  intro X
  have hd : ghostDepth R γ σ θ φ ^ 2 = 2 * ghostV R γ σ θ φ := sq_sqrt (by positivity)
  have h01 : X 0 ^ 2 + X 1 ^ 2 = 2 * ghostV R γ σ θ φ * sin θ ^ 2 := by
    rw [← hd]; simp [X, dir]
    linear_combination ghostDepth R γ σ θ φ ^ 2 * sin θ ^ 2 * sin_sq_add_cos_sq φ
  have h2 : X 2 ^ 2 = 2 * ghostV R γ σ θ φ * cos θ ^ 2 := by
    rw [← hd]; simp [X, dir]; ring
  have hv' : 2 * ghostV R γ σ θ φ = R ^ 2 / sin θ ^ 2 + σ * γ φ / cos θ ^ 2 := by
    unfold ghostV; field_simp; ring
  have hne : 2 * ghostV R γ σ θ φ ≠ 0 := by positivity
  rw [h01, h2]
  have : R ^ 2 / (2 * ghostV R γ σ θ φ * sin θ ^ 2) + σ * γ φ / (2 * ghostV R γ σ θ φ * cos θ ^ 2)
      = (R ^ 2 / sin θ ^ 2 + σ * γ φ / cos θ ^ 2) / (2 * ghostV R γ σ θ φ) := by
    field_simp
    ring
  rw [this, ← hv', div_self hne]

/-- **Ghost-colon witness.** For every profile `γ`, at every admissible direction, the two
surfaces have the same co-located image with the same radiometric constant `A`. -/
theorem ghost_colon_same_image {A R : ℝ} {γ γ' : ℝ → ℝ} {θ φ : ℝ} (hA : 0 < A) (hs : 0 < sin θ)
    (hc : 0 < cos θ) (hγ : |γ φ| * sin θ ^ 2 < R ^ 2 * cos θ ^ 2) :
    colocatedImage A (ghostDepth R γ 1 θ φ) (dir θ φ) (ghostGrad R γ γ' 1 θ φ) =
      colocatedImage A (ghostDepth R γ (-1) θ φ) (dir θ φ) (ghostGrad R γ γ' (-1) θ φ) := by
  have energy : ∀ σ : ℝ, σ = 1 ∨ σ = -1 → 0 < ghostDepth R γ σ θ φ ∧
      ‖ghostDepth R γ σ θ φ • ghostGrad R γ γ' σ θ φ‖ ^ 2 +
        4 * (ghostDepth R γ σ θ φ ^ 2 / 2) ^ 2 = ghostQsq R γ γ' θ φ := by
    intro σ hσ
    have hv := ghostV_pos hσ hs hc hγ
    have hd : 0 < ghostDepth R γ σ θ φ := sqrt_pos.2 (by positivity)
    refine ⟨hd, ?_⟩
    rw [ghostGrad, smul_smul, mul_inv_cancel₀ hd.ne', one_smul, norm_sphGrad_sq, ghostDepth,
      sq_sqrt (by positivity), ← ghost_energy R γ γ' σ θ φ (by rcases hσ with rfl | rfl <;> norm_num)
        hs.ne' hc.ne']
    ring
  have tangent : ∀ σ : ℝ, ⟪dir θ φ, ghostGrad R γ γ' σ θ φ⟫ = 0 := by
    intro σ; rw [ghostGrad, inner_smul_right, inner_dir_sphGrad, mul_zero]
  obtain ⟨d1, e1⟩ := energy 1 (Or.inl rfl)
  obtain ⟨d2, e2⟩ := energy (-1) (Or.inr rfl)
  exact (same_image_iff hA d1 d2 (norm_dir θ φ) (tangent _) (tangent _)).2 (e1.trans e2.symm)

/-- The two surfaces differ wherever the profile does not vanish. -/
theorem ghost_colon_distinct {R : ℝ} {γ : ℝ → ℝ} {θ φ : ℝ} (hs : 0 < sin θ) (hc : 0 < cos θ)
    (hγ : |γ φ| * sin θ ^ 2 < R ^ 2 * cos θ ^ 2) (h0 : γ φ ≠ 0) :
    ghostDepth R γ 1 θ φ ≠ ghostDepth R γ (-1) θ φ := by
  intro h
  have h1 := ghostV_pos (Or.inl rfl) hs hc hγ
  have h2 := ghostV_pos (Or.inr rfl) hs hc hγ
  have h3 := (sqrt_inj (by positivity) (by positivity)).1 h
  have hd : ghostV R γ 1 θ φ - ghostV R γ (-1) θ φ = γ φ / cos θ ^ 2 := by
    unfold ghostV; field_simp; ring
  have : γ φ / cos θ ^ 2 = 0 := by rw [← hd]; linarith
  rcases div_eq_zero_iff.1 this with h | h
  · exact h0 h
  · exact (pow_pos hc 2).ne' h

/-- The profile is recovered from the pair, so the family is parametrised injectively by an
arbitrary function `γ`: the ambiguity is infinite-dimensional. -/
theorem profile_recovered (R : ℝ) (γ : ℝ → ℝ) {θ φ : ℝ} (hc : cos θ ≠ 0) :
    (ghostV R γ 1 θ φ - ghostV R γ (-1) θ φ) * cos θ ^ 2 = γ φ := by
  unfold ghostV; field_simp; ring

end EndoGauge
