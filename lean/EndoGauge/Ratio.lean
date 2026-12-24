import EndoGauge.Shading

/-!
# LED ratios: cancellation, residual gauge and planar design

Section 5 of `docs/THEORY.md`.
-/

open scoped RealInnerProductSpace

namespace EndoGauge

/-- **Exact cancellation** of albedo and common gain in the ratio of two emissions. -/
theorem ratio_cancels {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {g ρ P : ℝ} (hg : g ≠ 0) (hρ : ρ ≠ 0) (hP : P ≠ 0) (n s₁ s₂ X : E) :
    irradiance (P * g * ρ) n s₁ X / irradiance (P * g * ρ) n s₂ X =
      irradiance 1 n s₁ X / irradiance 1 n s₂ X := by
  have h : ∀ s : E, irradiance (P * g * ρ) n s X = (P * g * ρ) * irradiance 1 n s X := by
    intro s; simp only [irradiance]; ring
  rw [h, h, mul_div_mul_left _ _ (mul_ne_zero (mul_ne_zero hP hg) hρ)]

/-- Non-coplanar sources: the first-order datum `q = 2 s u - ∇s` determines `s` pointwise. -/
theorem inverse_depth_from_datum {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {s : ℝ} {u g : E} (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) :
    ⟪u, (2 * s) • u - g⟫ / 2 = s := by
  rw [inner_sub_right, inner_smul_right, hg, real_inner_self_eq_norm_sq, hu]; ring

/-- Two different fields with the same first-order datum in every direction coincide. -/
theorem noncoplanar_no_gauge {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {s s' : ℝ} {u g g' : E} (hu : ‖u‖ = 1) (hg : ⟪u, g⟫ = 0) (hg' : ⟪u, g'⟫ = 0)
    (h : (2 * s) • u - g = (2 * s') • u - g') : s = s' := by
  rw [← inverse_depth_from_datum (s := s) hu hg, h, inverse_depth_from_datum hu hg']

section Gauge

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- **Coplanar gauge** (Theorem 5.2 (b)). Let `C` be `(-2)`-homogeneous (Euler's relation) on an
open connected cone `U` and let its differential vanish on the plane `m^⊥` spanned by the LED
differences.  Then `⟪m, x⟫² C x` is constant: exactly one free parameter remains. -/
theorem coplanar_gauge {U : Set E} (hU : IsOpen U) (hc : IsPreconnected U) {m : E} (hm : ‖m‖ = 1)
    {C : E → ℝ} (hd : DifferentiableOn ℝ C U)
    (euler : ∀ x ∈ U, fderiv ℝ C x x = -2 * C x)
    (flat : ∀ x ∈ U, ∀ w, ⟪m, w⟫ = 0 → fderiv ℝ C x w = 0) :
    ∃ C₀ : ℝ, ∀ x ∈ U, ⟪m, x⟫ ^ 2 * C x = C₀ := by
  have hmm : ⟪m, m⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hm]; norm_num
  have split : ∀ x ∈ U, ∀ w, fderiv ℝ C x w = ⟪m, w⟫ * fderiv ℝ C x m := by
    intro x hx w
    have h := flat x hx (w - ⟪m, w⟫ • m) (by rw [inner_sub_right, inner_smul_right, hmm]; ring)
    rw [map_sub, map_smul, smul_eq_mul, sub_eq_zero] at h
    exact h
  have hl : ∀ x : E, HasFDerivAt (fun y => ⟪m, y⟫) (innerSL ℝ m) x := fun x =>
    (innerSL ℝ m).hasFDerivAt
  have hder : ∀ x ∈ U, HasFDerivAt (fun y => ⟪m, y⟫ * ⟪m, y⟫ * C y) (0 : E →L[ℝ] ℝ) x := by
    intro x hx
    have hC := ((hd x hx).differentiableAt (hU.mem_nhds hx)).hasFDerivAt
    refine (((hl x).mul (hl x)).mul hC).congr_fderiv ?_
    ext w
    have e := euler x hx
    rw [split x hx x] at e
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, innerSL_apply,
      smul_eq_mul, ContinuousLinearMap.zero_apply, split x hx w]
    linear_combination ⟪m, x⟫ * ⟪m, w⟫ * e
  rcases U.eq_empty_or_nonempty with rfl | ⟨x₀, hx₀⟩
  · exact ⟨0, by simp⟩
  · refine ⟨⟪m, x₀⟫ ^ 2 * C x₀, fun x hx => ?_⟩
    rw [pow_two, pow_two]
    exact hU.is_const_of_fderiv_eq_zero hc
      (fun y hy => (hder y hy).differentiableAt.differentiableWithinAt)
      (fun y hy => (hder y hy).fderiv) hx hx₀

/-- If the field of view meets the plane `m^⊥`, the coplanar gauge disappears off that plane. -/
theorem coplanar_gauge_trivial {U : Set E} (hU : IsOpen U) (hc : IsPreconnected U) {m : E}
    (hm : ‖m‖ = 1) {C : E → ℝ} (hd : DifferentiableOn ℝ C U)
    (euler : ∀ x ∈ U, fderiv ℝ C x x = -2 * C x)
    (flat : ∀ x ∈ U, ∀ w, ⟪m, w⟫ = 0 → fderiv ℝ C x w = 0)
    {x₀ : E} (hx₀ : x₀ ∈ U) (h0 : ⟪m, x₀⟫ = 0) :
    ∀ x ∈ U, ⟪m, x⟫ ≠ 0 → C x = 0 := by
  obtain ⟨C₀, h⟩ := coplanar_gauge hU hc hm hd euler flat
  have : C₀ = 0 := by rw [← h x₀ hx₀, h0]; ring
  intro x hx hne
  have := h x hx
  rw [‹C₀ = 0›] at this
  exact (mul_eq_zero.1 this).resolve_left (pow_ne_zero 2 hne)

/-- Conversely the one-parameter family is invisible: `C₀ / ⟪m, x⟫²` has zero derivative along
every LED difference, and it is `(-2)`-homogeneous. -/
theorem coplanar_gauge_realised {m x w : E} (C₀ : ℝ) (hw : ⟪m, w⟫ = 0) :
    HasDerivAt (fun t : ℝ => C₀ / ⟪m, x + t • w⟫ ^ 2) 0 0 ∧
      ∀ r : ℝ, r ≠ 0 → C₀ / ⟪m, r • x⟫ ^ 2 = (r ^ 2)⁻¹ * (C₀ / ⟪m, x⟫ ^ 2) := by
  constructor
  · have : (fun t : ℝ => C₀ / ⟪m, x + t • w⟫ ^ 2) = fun _ => C₀ / ⟪m, x⟫ ^ 2 := by
      funext t; rw [inner_add_right, inner_smul_right, hw]; simp
    rw [this]; exact hasDerivAt_const _ _
  · intro r hr; rw [inner_smul_right, mul_pow, div_mul_eq_div_div, div_right_comm, inv_mul_eq_div]

end Gauge

section Design

variable {ι : Type*} [Fintype ι]

/-- Exposure-weighted second central moment of the planar constellation along `(c, s)`. -/
def moment (w x y : ι → ℝ) (c s : ℝ) : ℝ :=
  ∑ i, w i * (c * (x i - ∑ j, w j * x j) + s * (y i - ∑ j, w j * y j)) ^ 2

/-- **Planar design bound** (Theorem 5.6): inside the unit disc, with total exposure one, some
direction has information at most `1/2`, for any number of LEDs. -/
theorem planar_design_bound {w x y : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (h1 : ∑ i, w i = 1)
    (hdisc : ∀ i, x i ^ 2 + y i ^ 2 ≤ 1) : moment w x y 1 0 ≤ 1 / 2 ∨ moment w x y 0 1 ≤ 1 / 2 := by
  set mx := ∑ j, w j * x j with hmx
  set my := ∑ j, w j * y j with hmy
  have key : moment w x y 1 0 + moment w x y 0 1 =
      (∑ i, w i * (x i ^ 2 + y i ^ 2)) - mx ^ 2 - my ^ 2 := by
    have e : moment w x y 1 0 + moment w x y 0 1 =
        ∑ i, (w i * (x i ^ 2 + y i ^ 2) - 2 * mx * (w i * x i) - 2 * my * (w i * y i)
          + (mx ^ 2 + my ^ 2) * w i) := by
      simp only [moment, ← Finset.sum_add_distrib, ← hmx, ← hmy]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, h1, ← hmx, ← hmy]
    ring
  have hle : ∑ i, w i * (x i ^ 2 + y i ^ 2) ≤ 1 := by
    calc ∑ i, w i * (x i ^ 2 + y i ^ 2) ≤ ∑ i, w i * 1 :=
          Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hdisc i) (hw i)
      _ = 1 := by simp [h1]
  by_contra hcon
  push_neg at hcon
  nlinarith [hcon.1, hcon.2, sq_nonneg mx, sq_nonneg my]

/-- Two LEDs leave a direction without any first-order information. -/
theorem two_led_blind_direction (w x y : Fin 2 → ℝ) (h1 : w 0 + w 1 = 1) :
    moment w x y (y 1 - y 0) (-(x 1 - x 0)) = 0 := by
  have h0 : w 0 = 1 - w 1 := by linarith
  simp only [moment, Fin.sum_univ_two, h0]
  ring

/-- The equilateral triangle attains the bound in every direction. -/
theorem equilateral_optimal (c s : ℝ) (h : c ^ 2 + s ^ 2 = 1) :
    moment (fun _ : Fin 3 => 1 / 3) ![1, -1 / 2, -1 / 2]
      ![0, Real.sqrt 3 / 2, -(Real.sqrt 3 / 2)] c s = 1 / 2 := by
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  simp [moment, Fin.sum_univ_three]
  linear_combination (1 / 6 : ℝ) * s ^ 2 * h3 + (1 / 2 : ℝ) * h

end Design

end EndoGauge
