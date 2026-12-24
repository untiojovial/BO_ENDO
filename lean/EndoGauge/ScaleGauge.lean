import EndoGauge.Shading

/-!
# Exact multi-view scale gauge

Theorem 4.1 of `docs/THEORY.md`: for any family of rigid poses, a co-located source leaves the
global scale unobservable; an offset source enters only through offset over depth.
-/

open scoped RealInnerProductSpace

namespace EndoGauge

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Rigid pose: orientation and centre of the camera. -/
structure Pose (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E] where
  rot : E ≃ₗᵢ[ℝ] E
  center : E

/-- Scaling of the camera trajectory. -/
def Pose.scale (l : ℝ) (P : Pose E) : Pose E := ⟨P.rot, l • P.center⟩

/-- Viewing direction of the world point `X` in the camera frame. -/
noncomputable def bearing (P : Pose E) (X : E) : E :=
  P.rot.symm (‖X - P.center‖⁻¹ • (X - P.center))

/-- Signal of the world point `X` (normal `n`, albedo `ρ`) under a source mounted at `ℓ` in the
camera frame, with frame gain `g`. -/
noncomputable def signal (g ρ : ℝ) (ℓ : E) (P : Pose E) (n X : E) : ℝ :=
  irradiance (g * ρ) n (P.center + P.rot ℓ) X

theorem bearing_scale {l : ℝ} (hl : 0 < l) (P : Pose E) (X : E) :
    bearing (P.scale l) (l • X) = bearing P X := by
  have h : l • X - l • P.center = l • (X - P.center) := (smul_sub l X P.center).symm
  have h' : (l * ‖X - P.center‖)⁻¹ * l = ‖X - P.center‖⁻¹ := by
    rw [mul_inv, mul_assoc, mul_comm _ l, ← mul_assoc, inv_mul_cancel₀ hl.ne', one_mul]
  simp only [bearing, Pose.scale, h, norm_smul, Real.norm_of_nonneg hl.le, smul_smul, h']

/-- Scaling the scene, the trajectory **and** the source offset is compensated by `ρ ↦ l² ρ`. -/
theorem signal_scale {l : ℝ} (hl : 0 < l) (g ρ : ℝ) (ℓ : E) (P : Pose E) (n X : E) :
    signal g (l ^ 2 * ρ) (l • ℓ) (P.scale l) n (l • X) = signal g ρ ℓ P n X := by
  have h : l • P.center + P.rot (l • ℓ) - l • X = l • (P.center + P.rot ℓ - X) := by
    rw [map_smul, smul_sub, smul_add]
  simp only [signal, irradiance, Pose.scale, h, inner_smul_right, norm_smul,
    Real.norm_of_nonneg hl.le, mul_pow]
  rcases eq_or_ne ‖P.center + P.rot ℓ - X‖ 0 with h0 | h0
  · simp [h0]
  · field_simp; ring

/-- **Exact multi-view gauge** `G_λ`: with a co-located source, for every family of poses and
every set of surface points, the scaled scene has the same bearings and the same signals. -/
theorem multiview_scale_gauge {ι κ : Type*} {l : ℝ} (hl : 0 < l) (poses : ι → Pose E)
    (gain : ι → ℝ) (X n : κ → E) (ρ : κ → ℝ) :
    ∀ i k, bearing ((poses i).scale l) (l • X k) = bearing (poses i) (X k) ∧
      signal (gain i) (l ^ 2 * ρ k) 0 ((poses i).scale l) (n k) (l • X k) =
        signal (gain i) (ρ k) 0 (poses i) (n k) (X k) := by
  intro i k
  refine ⟨bearing_scale hl _ _, ?_⟩
  simpa using signal_scale hl (gain i) (ρ k) 0 (poses i) (n k) (X k)

/-- The gauge is effective: it changes every distance between distinct points. -/
theorem scale_changes_lengths {l : ℝ} (hl : 0 < l) (hl1 : l ≠ 1) {X Y : E} (h : X ≠ Y) :
    ‖l • X - l • Y‖ ≠ ‖X - Y‖ := by
  rw [← smul_sub, norm_smul, Real.norm_of_nonneg hl.le]
  intro h'
  have : ‖X - Y‖ ≠ 0 := norm_ne_zero_iff.2 (sub_ne_zero.2 h)
  exact hl1 (mul_right_cancel₀ this (by rw [h', one_mul]))

/-- Near-light factorisation (4.1): the offset enters only through `e = offset / depth`. -/
theorem irradiance_offset {A d : ℝ} (hd : 0 < d) (n u e : E) :
    irradiance A n (d • e) (d • u) = A * (⟪n, -u⟫ + ⟪n, e⟫) / (d ^ 2 * ‖u - e‖ ^ 3) := by
  have h : d • e - d • u = d • (e - u) := (smul_sub d e u).symm
  rw [irradiance, h, inner_smul_right, norm_smul, Real.norm_of_nonneg hd.le, norm_sub_rev e u,
    inner_sub_right, inner_neg_right]
  rcases eq_or_ne ‖u - e‖ 0 with h0 | h0
  · simp [h0]
  · field_simp; ring

/-! ### Albedo–depth map with zero loss -/

/-- Radiometric factor that makes an arbitrary depth reproduce the datum `I`. -/
noncomputable def matchingAlbedo (I d : ℝ) (g : E) : ℝ :=
  I * (d ^ 2 * Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2))

/-- **Zero-loss map** (3.3): every positive differentiable depth explains any image. -/
theorem zero_loss {I d : ℝ} {u g : E} (hd : 0 < d) (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    colocatedImage (matchingAlbedo I d g) d u g = I := by
  rw [colocatedImage_eq hd hu hg, matchingAlbedo]
  have : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  field_simp

theorem matchingAlbedo_pos {I d : ℝ} (hI : 0 < I) (hd : 0 < d) (g : E) :
    0 < matchingAlbedo I d g := by
  have : 0 < Real.sqrt (1 + ‖d⁻¹ • g‖ ^ 2) := Real.sqrt_pos.2 (by positivity)
  unfold matchingAlbedo; positivity

/-- The photometric loss over any finite set of pixels vanishes for every depth map. -/
theorem photometric_loss_zero {κ : Type*} [Fintype κ] (I d : κ → ℝ) (u g : κ → E)
    (hd : ∀ k, 0 < d k) (hu : ∀ k, ‖u k‖ = 1) (hg : ∀ k, ⟪u k, g k⟫ = 0) :
    ∑ k, (colocatedImage (matchingAlbedo (I k) (d k) (g k)) (d k) (u k) (g k) - I k) ^ 2 = 0 := by
  refine Finset.sum_eq_zero fun k _ => ?_
  rw [zero_loss (hd k) (hu k) (hg k)]; ring

end EndoGauge
