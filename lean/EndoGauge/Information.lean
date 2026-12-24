import Mathlib

/-!
# Scale information with free gains and albedos, and bounded-error radius

Theorems 4.4 and 4.6 (c) of `docs/THEORY.md`.
-/

open Finset

namespace EndoGauge

variable {τ ι : Type*} [Fintype τ] [Fintype ι] [Nonempty τ] [Nonempty ι]

/-- Two-way interaction of a sensitivity matrix (frames `t`, points `i`). -/
noncomputable def interaction (S : τ → ι → ℝ) (t : τ) (i : ι) : ℝ :=
  S t i - (∑ j, S t j) / Fintype.card ι - (∑ r, S r i) / Fintype.card τ
    + (∑ r, ∑ j, S r j) / (Fintype.card τ * Fintype.card ι)

theorem interaction_row_sum (S : τ → ι → ℝ) (t : τ) : ∑ i, interaction S t i = 0 := by
  have hτ : (Fintype.card τ : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hι : (Fintype.card ι : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  simp only [interaction, sum_add_distrib, sum_sub_distrib, sum_const, card_univ, nsmul_eq_mul,
    ← sum_div]
  rw [sum_comm (f := fun i r => S r i)]
  field_simp; ring

theorem interaction_col_sum (S : τ → ι → ℝ) (i : ι) : ∑ t, interaction S t i = 0 := by
  have hτ : (Fintype.card τ : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have hι : (Fintype.card ι : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  simp only [interaction, sum_add_distrib, sum_sub_distrib, sum_const, card_univ, nsmul_eq_mul,
    ← sum_div]
  field_simp; ring

/-- **Profiled information**: `‖ΠS‖²` is the least residual over free per-point log-albedos `a`
and per-frame log-gains `b` ... -/
theorem interaction_energy_le (S : τ → ι → ℝ) (a : ι → ℝ) (b : τ → ℝ) :
    ∑ t, ∑ i, interaction S t i ^ 2 ≤ ∑ t, ∑ i, (S t i - a i - b t) ^ 2 := by
  set α : ι → ℝ := fun i => (∑ r, S r i) / Fintype.card τ - a i with hα
  set β : τ → ℝ := fun t => (∑ j, S t j) / Fintype.card ι
    - (∑ r, ∑ j, S r j) / (Fintype.card τ * Fintype.card ι) - b t with hβ
  have h : ∀ t i, S t i - a i - b t = interaction S t i + (α i + β t) := by
    intro t i; simp only [hα, hβ, interaction]; ring
  have c1 : ∑ t, ∑ i, interaction S t i * α i = 0 := by
    rw [sum_comm]
    refine sum_eq_zero fun i _ => ?_
    rw [← sum_mul, interaction_col_sum, zero_mul]
  have c2 : ∑ t, ∑ i, interaction S t i * β t = 0 := by
    refine sum_eq_zero fun t _ => ?_
    rw [← sum_mul, interaction_row_sum, zero_mul]
  have e : ∑ t, ∑ i, (S t i - a i - b t) ^ 2 = ∑ t, ∑ i, interaction S t i ^ 2
      + 2 * (∑ t, ∑ i, interaction S t i * α i) + 2 * (∑ t, ∑ i, interaction S t i * β t)
      + ∑ t, ∑ i, (α i + β t) ^ 2 := by
    simp only [mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun t _ => sum_congr rfl fun i _ => by rw [h]; ring
  rw [e, c1, c2]
  have : 0 ≤ ∑ t, ∑ i, (α i + β t) ^ 2 := sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  linarith

omit [Nonempty τ] [Nonempty ι] in
/-- ... and the bound is attained. -/
theorem interaction_energy_attained (S : τ → ι → ℝ) :
    ∃ (a : ι → ℝ) (b : τ → ℝ),
      ∑ t, ∑ i, (S t i - a i - b t) ^ 2 = ∑ t, ∑ i, interaction S t i ^ 2 := by
  refine ⟨fun i => (∑ r, S r i) / Fintype.card τ, fun t => (∑ j, S t j) / Fintype.card ι
    - (∑ r, ∑ j, S r j) / (Fintype.card τ * Fintype.card ι), ?_⟩
  exact sum_congr rfl fun t _ => sum_congr rfl fun i _ => by simp only [interaction]; ring

/-- Zero information as soon as the sensitivity splits into albedo and gain parts: one frame,
one point, or a co-located source (constant sensitivity). -/
theorem no_information_of_additive {S : τ → ι → ℝ} {a : ι → ℝ} {b : τ → ℝ}
    (h : ∀ t i, S t i = a i + b t) : ∑ t, ∑ i, interaction S t i ^ 2 = 0 := by
  refine le_antisymm ?_ (sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _)
  refine (interaction_energy_le S a b).trans (le_of_eq ?_)
  exact sum_eq_zero fun t _ => sum_eq_zero fun i _ => by rw [h]; ring

theorem no_information_single_frame [Subsingleton τ] (S : τ → ι → ℝ) :
    ∑ t, ∑ i, interaction S t i ^ 2 = 0 :=
  no_information_of_additive (a := fun i => S (Classical.arbitrary τ) i) (b := fun _ => 0)
    fun t i => by rw [Subsingleton.elim t (Classical.arbitrary τ)]; simp

theorem no_information_colocated (k : ℝ) : ∑ t : τ, ∑ i : ι, interaction (fun _ _ => k) t i ^ 2 = 0 :=
  no_information_of_additive (a := fun _ => k) (b := fun _ => 0) fun _ _ => by simp

omit [Fintype τ] [Nonempty τ] in
/-- **Finite McShane duality**, the core of (4.4): `h` is within `r` of an `L`-Lipschitz function
iff all its increments satisfy `|h i - h j| ≤ L D i j + 2 r`. -/
theorem lipschitz_approx_iff {D : ι → ι → ℝ} {L r : ℝ} (hL : 0 ≤ L) (h0 : ∀ i, D i i = 0)
    (hsymm : ∀ i j, D i j = D j i) (htri : ∀ i j k, D i k ≤ D i j + D j k) (h : ι → ℝ) :
    (∃ a : ι → ℝ, (∀ i j, |a i - a j| ≤ L * D i j) ∧ ∀ i, |h i - a i| ≤ r) ↔
      ∀ i j, |h i - h j| ≤ L * D i j + 2 * r := by
  constructor
  · rintro ⟨a, ha, hr⟩ i j
    have h1 := abs_le.1 (ha i j)
    have h2 := abs_le.1 (hr i)
    have h3 := abs_le.1 (hr j)
    exact abs_le.2 ⟨by linarith [h1.1, h2.1, h3.2], by linarith [h1.2, h2.2, h3.1]⟩
  · intro H
    let m : ι → ℝ := fun i => univ.inf' univ_nonempty fun j => h j + L * D i j
    have mle : ∀ i j, m i ≤ h j + L * D i j := fun i j =>
      inf'_le (fun j => h j + L * D i j) (mem_univ j)
    have lem : ∀ i c, (∀ j, c ≤ h j + L * D i j) → c ≤ m i := fun i c hc =>
      le_inf' _ _ fun j _ => hc j
    have half : ∀ i j, m i ≤ m j + L * D i j := by
      intro i j
      have : m i - L * D i j ≤ m j := lem j _ fun k => by
        have h1 := mle i k
        have h2 := mul_le_mul_of_nonneg_left (htri i j k) hL
        rw [mul_add] at h2; linarith
      linarith
    refine ⟨fun i => m i + r, fun i j => ?_, fun i => ?_⟩
    · have h1 := half i j
      have h2 := half j i
      rw [hsymm j i] at h2
      show |m i + r - (m j + r)| ≤ L * D i j
      exact abs_le.2 ⟨by linarith, by linarith⟩
    · have h1 : m i ≤ h i := by simpa [h0] using mle i i
      have h2 : h i - 2 * r ≤ m i := lem i _ fun j => by
        have := (abs_le.1 (H i j)).2; linarith
      show |h i - (m i + r)| ≤ r
      exact abs_le.2 ⟨by linarith, by linarith⟩

omit [Fintype τ] [Nonempty τ] in
/-- **Exact feasible scale interval** (Theorem 4.6 (c)): a log-scale change `T` is
indistinguishable, under noise `ε` and `η`-Lipschitz log-albedo, iff
`|T| |S i - S j| ≤ 2 η D i j + 4 ε` for all pairs of points. -/
theorem scale_indistinguishable_iff {D : ι → ι → ℝ} {η ε T : ℝ} (hη : 0 ≤ η) (h0 : ∀ i, D i i = 0)
    (hsymm : ∀ i j, D i j = D j i) (htri : ∀ i j k, D i k ≤ D i j + D j k) (S : ι → ℝ) :
    (∃ a : ι → ℝ, (∀ i j, |a i - a j| ≤ 2 * η * D i j) ∧ ∀ i, |T * S i - a i| ≤ 2 * ε) ↔
      ∀ i j, |T| * |S i - S j| ≤ 2 * η * D i j + 4 * ε := by
  rw [lipschitz_approx_iff (by positivity) h0 hsymm htri fun i => T * S i]
  refine forall₂_congr fun i j => ?_
  rw [← mul_sub, abs_mul]
  constructor <;> intro h <;> linarith

end EndoGauge
