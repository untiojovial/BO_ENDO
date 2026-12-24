import Mathlib

/-!
# Ground-truth-free certificates with a deformation budget

Proposition 6.3 of `docs/THEORY.md`.  Bounded-energy deformations are not closed under
composition, so the budget `r` is tracked explicitly and adds up.
-/

open scoped NNReal

namespace EndoGauge

/-- Deformations of bounded budget, with their Lipschitz constants. -/
structure BudgetAction (X : Type*) [PseudoMetricSpace X] where
  maps : ℝ≥0 → Set (Equiv.Perm X)
  one_mem : ∀ r, 1 ∈ maps r
  mul_mem : ∀ {r s g h}, g ∈ maps r → h ∈ maps s → g * h ∈ maps (r + s)
  inv_mem : ∀ {r g}, g ∈ maps r → g⁻¹ ∈ maps r
  kappa : ℝ≥0 → ℝ
  kappa_pos : ∀ r, 0 < kappa r
  dist_le : ∀ {r g}, g ∈ maps r → ∀ x y, dist (g x) (g y) ≤ kappa r * dist x y

namespace BudgetAction

variable {X : Type*} [PseudoMetricSpace X] (G : BudgetAction X)

/-- Discrepancy after the best admissible deformation of budget `r`. -/
noncomputable def bdist (r : ℝ≥0) (x y : X) : ℝ := ⨅ g : G.maps r, dist x (g.1 y)

theorem bddBelow (r : ℝ≥0) (x y : X) : BddBelow (Set.range fun g : G.maps r => dist x (g.1 y)) :=
  ⟨0, by rintro _ ⟨g, rfl⟩; exact dist_nonneg⟩

instance (r : ℝ≥0) : Nonempty (G.maps r) := ⟨⟨1, G.one_mem r⟩⟩

theorem bdist_le {r : ℝ≥0} {g : Equiv.Perm X} (hg : g ∈ G.maps r) (x y : X) :
    G.bdist r x y ≤ dist x (g y) := ciInf_le (G.bddBelow r x y) ⟨g, hg⟩

theorem bdist_nonneg (r : ℝ≥0) (x y : X) : 0 ≤ G.bdist r x y := le_ciInf fun _ => dist_nonneg

theorem bdist_le_dist (r : ℝ≥0) (x y : X) : G.bdist r x y ≤ dist x y := by
  simpa using G.bdist_le (G.one_mem r) x y

theorem exists_near (r : ℝ≥0) (x y : X) {ε : ℝ} (hε : 0 < ε) :
    ∃ g ∈ G.maps r, dist x (g y) < G.bdist r x y + ε := by
  obtain ⟨g, hg⟩ := exists_lt_of_ciInf_lt (lt_add_of_pos_right (G.bdist r x y) hε)
  exact ⟨g.1, g.2, hg⟩

/-- **Budgeted triangle inequality.** -/
theorem bdist_triangle (r s : ℝ≥0) (x y z : X) :
    G.bdist (r + s) x z ≤ G.bdist r x y + G.kappa r * G.bdist s y z := by
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have hk := G.kappa_pos r
  obtain ⟨g, hg, h1⟩ := G.exists_near r x y (half_pos hε)
  obtain ⟨h, hh, h2⟩ := G.exists_near s y z (div_pos (half_pos hε) hk)
  calc G.bdist (r + s) x z ≤ dist x ((g * h) z) := G.bdist_le (G.mul_mem hg hh) x z
    _ ≤ dist x (g y) + dist (g y) (g (h z)) := dist_triangle _ _ _
    _ ≤ (G.bdist r x y + ε / 2) + G.kappa r * (G.bdist s y z + ε / 2 / G.kappa r) :=
        add_le_add h1.le ((G.dist_le hg _ _).trans (mul_le_mul_of_nonneg_left h2.le hk.le))
    _ = G.bdist r x y + G.kappa r * G.bdist s y z + ε := by field_simp; ring

/-- Quasi-symmetry. -/
theorem bdist_symm_le (r : ℝ≥0) (x y : X) : G.bdist r y x ≤ G.kappa r * G.bdist r x y := by
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have hk := G.kappa_pos r
  obtain ⟨g, hg, h1⟩ := G.exists_near r x y (div_pos hε hk)
  calc G.bdist r y x ≤ dist y (g⁻¹ x) := G.bdist_le (G.inv_mem hg) y x
    _ = dist (g⁻¹ (g y)) (g⁻¹ x) := by rw [Equiv.Perm.inv_apply_self]
    _ ≤ G.kappa r * dist (g y) x := G.dist_le (G.inv_mem hg) _ _
    _ ≤ G.kappa r * (G.bdist r x y + ε / G.kappa r) := by
        rw [dist_comm]; exact mul_le_mul_of_nonneg_left h1.le hk.le
    _ = G.kappa r * G.bdist r x y + ε := by field_simp; ring

/-- **Forward–backward certificate.** If a forward and a backward estimate disagree by `2δ`
after every deformation of the joint budget, one of them is wrong by `δ`, whatever the truth. -/
theorem cycle_certificate (r s : ℝ≥0) (f b z : X) {δ : ℝ} (h : 2 * δ ≤ G.bdist (r + s) f b) :
    δ ≤ G.bdist r f z ∨ δ ≤ G.kappa r * G.kappa s * G.bdist s b z := by
  by_contra hcon
  push_neg at hcon
  have h1 := G.bdist_triangle r s f z b
  have h2 := mul_le_mul_of_nonneg_left (G.bdist_symm_le s b z) (G.kappa_pos r).le
  rw [← mul_assoc] at h2
  linarith [hcon.1, hcon.2]

/-- A computable lower bound that needs no optimisation over deformations. -/
theorem dist_sub_le_bdist {r : ℝ≥0} {ϱ : ℝ} (hϱ : ∀ g ∈ G.maps r, ∀ y, dist (g y) y ≤ ϱ) (x y : X) :
    dist x y - ϱ ≤ G.bdist r x y := by
  refine le_ciInf fun g => ?_
  have := dist_triangle x (g.1 y) y
  linarith [hϱ g.1 g.2 y]

end BudgetAction

/-- Linearised elasticity: translations by displacements of elastic length at most `r`. -/
noncomputable def linearBudget {V : Type*} [SeminormedAddCommGroup V] [NormedSpace ℝ V] (N : Seminorm ℝ V) :
    BudgetAction V where
  maps r := {g | ∃ w, N w ≤ r ∧ g = Equiv.addRight w}
  one_mem r := ⟨0, by simp, by ext; simp⟩
  mul_mem := by
    rintro r s _ _ ⟨w, hw, rfl⟩ ⟨w', hw', rfl⟩
    refine ⟨w' + w, ?_, by ext; simp [add_assoc]⟩
    push_cast
    exact (map_add_le_add N w' w).trans (by linarith)
  inv_mem := by
    rintro r _ ⟨w, hw, rfl⟩
    exact ⟨-w, by simpa using hw, by ext; simp [Equiv.Perm.inv_def]⟩
  kappa _ := 1
  kappa_pos _ := one_pos
  dist_le := by
    rintro r _ ⟨w, _, rfl⟩ x y
    simp

end EndoGauge
