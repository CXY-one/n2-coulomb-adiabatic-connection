import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A row bound on a matrix with nonpositive off-diagonal entries gives a
quadratic-form bound on *all* real vectors. Apply separately to the real and
imaginary parts for a complex Hermitian expectation. -/
namespace WuCurvature
open scoped BigOperators
noncomputable section
variable {ι : Type*} [Fintype ι]

def action (D : ι → ℝ) (J : ι → ι → ℝ) (x : ι → ℝ) (i : ι) : ℝ :=
  D i * x i - ∑ j, J i j * x j

def form (D : ι → ℝ) (J : ι → ι → ℝ) (x : ι → ℝ) : ℝ :=
  ∑ i, x i * action D J x i

private theorem weighted_young {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (u v : ℝ) :
    2*u*v ≤ b/a*u^2 + a/b*v^2 := by
  apply (le_of_mul_le_mul_right _ (mul_pos ha hb) : _)
  field_simp
  nlinarith [sq_nonneg (b*u-a*v)]

/-- Lower energy certificate (symmetric discrete ground-state transform). -/
theorem form_lower (D : ι → ℝ) (J : ι → ι → ℝ) (hs : ∀ i j, J i j = J j i)
    (hj : ∀ i j, 0 ≤ J i j) (f : ι → ℝ) (hf : ∀ i, 0 < f i) (L : ℝ)
    (hr : ∀ i, L*f i ≤ action D J f i) (x : ι → ℝ) :
    L * (∑ i, x i ^ 2) ≤ form D J x := by
  let A := fun i j => J i j * (f j / f i * x i ^ 2)
  have hswap : (∑ i, ∑ j, A j i) = ∑ i, ∑ j, A i j := Finset.sum_comm
  have hedge (i j : ι) : 2 * (x i * (J i j * x j)) ≤ A i j + A j i := by
    have h := mul_le_mul_of_nonneg_left (weighted_young (hf i) (hf j) (x i) (x j)) (hj i j)
    dsimp [A]
    rw [← hs i j]
    linarith only [h]
  have hedges := Finset.sum_le_sum (s := Finset.univ) (fun i _ =>
    Finset.sum_le_sum (s := Finset.univ) (fun j _ => hedge i j))
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, hswap] at hedges
  have hdiag (i : ι) : L * x i ^ 2 ≤ x i * (D i * x i) - ∑ j, A i j := by
    have h := mul_le_mul_of_nonneg_right (hr i) (div_nonneg (sq_nonneg (x i)) (hf i).le)
    simp only [action, sub_mul, Finset.sum_mul] at h
    have eq1 : L * f i * (x i ^ 2 / f i) = L*x i^2 := by field_simp [(hf i).ne']; ring
    have eq2 : D i * f i * (x i ^ 2 / f i) = x i*(D i*x i) := by field_simp [(hf i).ne']; ring
    have eq3 (j : ι) : J i j * f j * (x i ^ 2 / f i) = A i j := by dsimp [A]; ring
    simpa only [eq1, eq2, eq3] using h
  have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => hdiag i)
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum] at h
  simp only [form, action, mul_sub, Finset.sum_sub_distrib]
  linarith only [hedges, h]

#print axioms form_lower
end
end WuCurvature
