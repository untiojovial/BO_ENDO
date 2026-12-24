import EndoGauge.Shading

/-!
# Ambiguity band and selection by smoothness

Theorems 3.2 (a), 3.4 and 3.6 (b) of `docs/THEORY.md`.  The meridian variable is
`s = θ_max - θ`; the Hamiltonian enters through `𝒢 s v = √(Q(s)² - 4 v²)`.
-/

open Set

namespace EndoGauge

/-- Meridian slope allowed by the image. -/
noncomputable def slope (Q : ℝ → ℝ) (s v : ℝ) : ℝ := Real.sqrt (Q s ^ 2 - 4 * v ^ 2)

theorem slope_antitone (Q : ℝ → ℝ) (s : ℝ) {v w : ℝ} (hv : 0 ≤ v) (h : v ≤ w) :
    slope Q s w ≤ slope Q s v :=
  Real.sqrt_le_sqrt (by nlinarith [pow_le_pow_left₀ hv h 2])

/-- **Upper end of the band** (Theorem 3.2 (a)), along one meridian. `v` is any depth profile
compatible with the image (the azimuthal derivative only strengthens the hypothesis) and `w`
solves the extremal equation with a larger rim value. -/
theorem band_upper {Q v w v' w' : ℝ → ℝ} {S : ℝ}
    (hv : ContinuousOn v (Icc 0 S)) (hw : ContinuousOn w (Icc 0 S))
    (hv' : ∀ s ∈ Ico 0 S, HasDerivWithinAt v (v' s) (Ici s) s)
    (hw' : ∀ s ∈ Ico 0 S, HasDerivWithinAt w (w' s) (Ici s) s)
    (hsub : ∀ s ∈ Ico 0 S, v' s ≤ slope Q s (v s))
    (hsol : ∀ s ∈ Ico 0 S, w' s = slope Q s (w s))
    (hw0 : ∀ s ∈ Icc 0 S, 0 ≤ w s) (hrim : v 0 ≤ w 0) :
    ∀ s ∈ Icc 0 S, v s ≤ w s := by
  intro s hs
  refine le_of_forall_pos_le_add fun ε hε => ?_
  -- compare with the strict supersolution `w + ε (1 + s) / (1 + S)`
  have hS : 0 ≤ S := hs.1.trans hs.2
  set c := ε / (1 + S) with hc
  have hcpos : 0 < c := by positivity
  have hB : ContinuousOn (fun t => w t + c * (1 + t)) (Icc 0 S) := by fun_prop
  have hB' : ∀ t ∈ Ico 0 S, HasDerivWithinAt (fun t => w t + c * (1 + t)) (w' t + c) (Ici t) t := by
    intro t ht
    have h1 : HasDerivWithinAt (fun t : ℝ => c * (1 + t)) c (Ici t) t := by
      simpa using ((hasDerivWithinAt_id t (Ici t)).const_add 1).const_mul c
    exact (hw' t ht).add h1
  have main := image_le_of_deriv_right_lt_deriv_boundary' hv hv'
    (B := fun t => w t + c * (1 + t)) (B' := fun t => w' t + c)
    (by simpa using hrim.trans (by linarith)) hB hB' (by
      intro t ht heq
      have hwt := hw0 t ⟨ht.1, ht.2.le⟩
      have hle : w t ≤ v t := by
        have : 0 ≤ c * (1 + t) := by have := ht.1; positivity
        simp only at heq; linarith
      calc v' t ≤ slope Q t (v t) := hsub t ht
        _ ≤ slope Q t (w t) := slope_antitone Q t hwt hle
        _ = w' t := (hsol t ht).symm
        _ < w' t + c := by linarith)
  have h := main hs
  have : c * (1 + s) ≤ ε := by
    rw [hc, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    exact mul_le_mul_of_nonneg_left (by linarith [hs.2]) hε.le
  simp only at h; linarith

/-- On the zero-loss set `|∇d|² = (Q² - 4v²) / (2v)`: farther ghosts are strictly smoother. -/
theorem gradient_strictAnti {Q v w : ℝ} (hv : 0 < v) (h : v < w) :
    (Q ^ 2 - 4 * w ^ 2) / (2 * w) < (Q ^ 2 - 4 * v ^ 2) / (2 * v) := by
  have hw : 0 < w := hv.trans h
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have : 0 < (w - v) * (Q ^ 2 + 4 * v * w) := by
    have : 0 < 4 * v * w := by positivity
    exact mul_pos (sub_pos.2 h) (by nlinarith [sq_nonneg Q])
  nlinarith

/-- Same statement for `|∇ log d|² = (Q² - 4v²) / (4v²)`. -/
theorem log_gradient_strictAnti {Q v w : ℝ} (hQ : Q ≠ 0) (hv : 0 < v) (h : v < w) :
    (Q ^ 2 - 4 * w ^ 2) / (4 * w ^ 2) < (Q ^ 2 - 4 * v ^ 2) / (4 * v ^ 2) := by
  have hw : 0 < w := hv.trans h
  have h2 : v ^ 2 < w ^ 2 := pow_lt_pow_left₀ h hv.le two_ne_zero
  have hQ2 : 0 < Q ^ 2 := by positivity
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith

/-- **Selection** (finite-dimensional form of Theorem 3.6 (b)): among samples of ghosts, any
increasing penalty of the squared depth gradient is minimised by the maximal one. -/
theorem maximal_minimises_smoothness {κ : Type*} [Fintype κ] {Q v vmax ω : κ → ℝ} {Φ : ℝ → ℝ}
    (hω : ∀ k, 0 ≤ ω k) (hΦ : Monotone Φ) (hv : ∀ k, 0 < v k) (hle : ∀ k, v k ≤ vmax k) :
    ∑ k, ω k * Φ ((Q k ^ 2 - 4 * vmax k ^ 2) / (2 * vmax k)) ≤
      ∑ k, ω k * Φ ((Q k ^ 2 - 4 * v k ^ 2) / (2 * v k)) := by
  refine Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hΦ ?_) (hω k)
  rcases (hle k).eq_or_lt with h | h
  · rw [h]
  · exact (gradient_strictAnti (hv k) h).le

/-- Contraction identity (3.2) for two decreasing solutions of the same image equation. -/
theorem contraction_identity {Q v w p q : ℝ} (h1 : p ^ 2 + 4 * v ^ 2 = Q ^ 2)
    (h2 : q ^ 2 + 4 * w ^ 2 = Q ^ 2) (hp : p ≤ 0) (hq : q < 0) :
    p - q = 4 * (v + w) / (|p| + |q|) * (v - w) := by
  rw [abs_of_nonpos hp, abs_of_neg hq]
  have : -p + -q ≠ 0 := by linarith
  field_simp
  linear_combination h2 - h1

end EndoGauge
