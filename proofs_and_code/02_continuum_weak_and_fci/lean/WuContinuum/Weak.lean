import Mathlib.Data.Real.StarOrdered
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite-dimensional sign of the third-order fixed-density coefficient of a
real two-electron closed shell, in its explicit excited-orbital representation. -/
namespace WuContinuum.Weak
open Matrix
open scoped BigOperators Matrix
noncomputable section
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The conditional quadratic form is required only for charges of total zero. -/
def ConditionalPSD (U : Matrix ι ι ℝ) : Prop := U.IsHermitian ∧
  ∀ v : ι → ℝ, ∑ i, v i = 0 → 0 ≤ dotProduct (star v) (U *ᵥ v)

/-- Maps a charge `v` to `v - p * ∑ v`. -/
def chargeProjection [DecidableEq ι] (p : ι → ℝ) : Matrix ι ι ℝ :=
  fun i j => (if i = j then 1 else 0) - p i

def centered [DecidableEq ι] (p : ι → ℝ) (U : Matrix ι ι ℝ) :=
  (chargeProjection p)ᴴ * U * chargeProjection p

private theorem charge_apply [DecidableEq ι] (p v : ι → ℝ) (i : ι) :
    (chargeProjection p *ᵥ v) i = v i - p i * ∑ j, v j := by
  classical
  simp [chargeProjection, mulVec, dotProduct, sub_mul, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ite_mul]

theorem centered_psd [DecidableEq ι] {U : Matrix ι ι ℝ} (hu : ConditionalPSD U)
    (p : ι → ℝ) (hp : ∑ i, p i = 1) : (centered p U).PosSemidef := by
  refine ⟨isHermitian_conjTranspose_mul_mul _ hu.1, fun v => ?_⟩
  have hz : ∑ i, (chargeProjection p *ᵥ v) i = 0 := by
    simp only [charge_apply, Finset.sum_sub_distrib, ← Finset.sum_mul, hp, one_mul, sub_self]
  simpa only [centered, star_mulVec, dotProduct_mulVec, vecMul_vecMul] using
    hu.2 (chargeProjection p *ᵥ v) hz

omit [Fintype ι] in
private theorem entry_sym {Y : Matrix ι ι ℝ} (h : Y.IsHermitian) (i j : ι) :
    Y j i = Y i j := by simpa only [conjTranspose_apply, star_trivial] using congrFun (congrFun h i) j

private theorem left_center_entry [DecidableEq ι] (p : ι → ℝ) (U : Matrix ι ι ℝ) (i j : ι) :
    ((chargeProjection p)ᴴ * U) i j = U i j - ∑ k, p k * U k j := by
  classical
  simp [Matrix.mul_apply, conjTranspose_apply, chargeProjection, sub_mul,
    Finset.sum_sub_distrib, ite_mul]

private theorem right_center_entry [DecidableEq ι] (p : ι → ℝ) (A : Matrix ι ι ℝ) (i j : ι) :
    (A * chargeProjection p) i j = A i j - ∑ k, A i k * p k := by
  classical
  simp [Matrix.mul_apply, chargeProjection, mul_sub, Finset.sum_sub_distrib, mul_ite]

def hartree (U : Matrix ι ι ℝ) (p : ι → ℝ) (i : ι) := ∑ k, U i k * p k

/-- The charge-space compression is exactly the centered multiplicative interaction. -/
theorem centered_entry [DecidableEq ι] (p : ι → ℝ) {U : Matrix ι ι ℝ}
    (hu : U.IsHermitian) (i j : ι) : centered p U i j =
    U i j - hartree U p i - hartree U p j + ∑ k, p k * hartree U p k := by
  have eq (k : ι) : (∑ a, p a * U a k) = hartree U p k := by
    unfold hartree; apply Finset.sum_congr rfl; intro a _
    rw [entry_sym hu k a, mul_comm]
  rw [centered, right_center_entry]
  simp only [left_center_entry, eq, sub_mul, Finset.sum_sub_distrib]
  have swap : (∑ k, hartree U p k * p k) = ∑ k, p k * hartree U p k := by
    apply Finset.sum_congr rfl; intro k _; exact mul_comm _ _
  rw [swap]; unfold hartree; ring

/-- `C p = 0`: centering removes the single excitations from the source. -/
theorem centered_mul_density [DecidableEq ι] (U : Matrix ι ι ℝ) (p : ι → ℝ)
    (hp : ∑ i, p i = 1) : centered p U *ᵥ p = 0 := by
  have hz : chargeProjection p *ᵥ p = 0 := by
    funext i; simp [charge_apply, hp]
  simp [centered, ← mulVec_mulVec, hz]

omit [Fintype κ] in
/-- Proof by successive Cauchy pivots, valid even for repeated gaps. -/
private theorem cauchy_sum (d : κ → ℝ) (hd : ∀ i, 0 < d i) (s : Finset κ) :
    ∀ v : κ → ℝ, 0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i * v j / (d i + d j) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert k s hk ih =>
    intro v
    let S := insert k s
    let w := fun i => v i * (d i - d k) / (d i + d k)
    let z := fun i => v i / (d i + d k)
    have wk : w k = 0 := by simp [w]
    have splitEntry (i j : κ) : v i * v j / (d i + d j) =
        w i * w j / (d i + d j) + (2*d k) * (z i*z j) := by
      dsimp [w,z]
      field_simp [(add_pos (hd i) (hd j)).ne', (add_pos (hd i) (hd k)).ne',
        (add_pos (hd j) (hd k)).ne']
      ring
    have rest : (∑ i ∈ S, ∑ j ∈ S, w i*w j/(d i+d j)) =
        ∑ i ∈ s, ∑ j ∈ s, w i*w j/(d i+d j) := by simp [S, hk, wk]
    have sqpart : (∑ i ∈ S, ∑ j ∈ S, (2*d k)*(z i*z j)) =
        (2*d k) * ((∑ i ∈ S, z i)^2) := by
      simp only [← Finset.mul_sum, ← Finset.sum_mul, pow_two]
    change 0 ≤ ∑ i ∈ S, ∑ j ∈ S, v i*v j/(d i+d j)
    simp only [splitEntry, Finset.sum_add_distrib, rest, sqpart]
    exact add_nonneg (ih w) (mul_nonneg (by linarith [hd k]) (sq_nonneg _))

def cauchy (d : κ → ℝ) : Matrix κ κ ℝ := fun i j => 1/(d i+d j)

theorem cauchy_psd (d : κ → ℝ) (hd : ∀ i, 0 < d i) : (cauchy d).PosSemidef := by
  constructor
  · ext i j; simp [cauchy, conjTranspose_apply, add_comm]
  · intro v
    simpa only [cauchy, dotProduct, mulVec, Pi.star_apply, star_trivial, Finset.mul_sum,
      div_eq_mul_inv, one_mul, mul_one, mul_left_comm, mul_comm, mul_assoc] using cauchy_sum d hd Finset.univ v

/-- Real Schur product theorem, via tensor products of Gram vectors. -/
def schur (A B : Matrix ι ι ℝ) : Matrix ι ι ℝ := fun i j => A i j * B i j

theorem schur_psd {A B : Matrix ι ι ℝ} (ha : A.PosSemidef) (hb : B.PosSemidef) :
    (schur A B).PosSemidef := by
  obtain ⟨X,rfl⟩ := posSemidef_iff_eq_transpose_mul_self.mp ha
  obtain ⟨Y,rfl⟩ := posSemidef_iff_eq_transpose_mul_self.mp hb
  let Z : Matrix (ι × ι) ι ℝ := fun q i => X q.2 i * Y q.1 i
  have h : schur (Xᴴ*X) (Yᴴ*Y) = Zᴴ*Z := by
    ext i j
    simp only [schur, Matrix.mul_apply, conjTranspose_apply, star_trivial, Z,
      Fintype.sum_prod_type, Finset.sum_mul, Finset.mul_sum]
    apply Finset.sum_congr rfl; intro a _
    apply Finset.sum_congr rfl; intro b _; ring
  rw [h]; exact posSemidef_conjTranspose_mul_self Z

omit [Fintype κ] in
/-- In excited tensor coordinates the reduced-resolvent denominators solve the
Sylvester equation `(dₐ + dᵦ) Zₐᵦ = Sₐᵦ`. -/
theorem resolvent_entry (S : Matrix κ κ ℝ) (d : κ → ℝ) (hd : ∀ a, 0 < d a) (a b : κ) :
    (d a+d b) * schur S (cauchy d) a b = S a b := by
  dsimp [schur, cauchy]; field_simp [(add_pos (hd a) (hd b)).ne']

/-- Reduced-resolvent response in the ordered tensor-product convention. -/
def response [DecidableEq ι] (C : Matrix ι ι ℝ) (φ : ι → ℝ) (B : Matrix ι κ ℝ)
    (d : κ → ℝ) : Matrix ι ι ℝ :=
  let E := diagonal φ * B
  B * schur (Eᴴ * C * E) (cauchy d) * Bᴴ

theorem response_psd [DecidableEq ι] {C : Matrix ι ι ℝ} (hc : C.PosSemidef)
    (φ : ι → ℝ) (B : Matrix ι κ ℝ) (d : κ → ℝ) (hd : ∀ i, 0 < d i) :
    (response C φ B d).PosSemidef :=
  (schur_psd (hc.conjTranspose_mul_mul_same (diagonal φ * B)) (cauchy_psd d hd)).mul_mul_conjTranspose_same B

/-- Source `Sᵢⱼ = φᵢ Cᵢⱼ φⱼ` of the first-order two-electron response. -/
def source [DecidableEq ι] (C : Matrix ι ι ℝ) (φ : ι → ℝ) := diagonal φ * C * diagonal φ

theorem source_entry [DecidableEq ι] (C : Matrix ι ι ℝ) (φ : ι → ℝ) (i j : ι) :
    source C φ i j = φ i * C i j * φ j := by rw [source, mul_diagonal, diagonal_mul]

theorem source_ground_zero [DecidableEq ι] (U : Matrix ι ι ℝ) (φ : ι → ℝ)
    (hp : ∑ i, φ i ^ 2 = 1) : source (centered (fun i => φ i^2) U) φ *ᵥ φ = 0 := by
  have hz : diagonal φ *ᵥ φ = fun i => φ i^2 := by funext i; rw [mulVec_diagonal, pow_two]
  rw [source, ← mulVec_mulVec, hz, ← mulVec_mulVec, centered_mul_density U _ hp, mulVec_zero]

/-- The returned site response starts from the explicit source rotated into
excited orbitals, divides by every two-particle gap, then rotates back. -/
theorem response_from_source [DecidableEq ι] (C : Matrix ι ι ℝ) (φ : ι → ℝ)
    (B : Matrix ι κ ℝ) (d : κ → ℝ) : response C φ B d =
      B * schur (Bᴴ * source C φ * B) (cauchy d) * Bᴴ := by
  simp [response, source, Matrix.mul_assoc, conjTranspose_mul]

/-- Third coefficient in the explicit closed-shell orbital perturbation formula. -/
def a3 (C Y : Matrix ι ι ℝ) : ℝ := ∑ i, ∑ j, C i j * Y i j ^ 2

/-- Trace identity and nonnegativity for a positive response. -/
theorem coefficient_trace {C Y : Matrix ι ι ℝ} (hc : C.PosSemidef) (hy : Y.PosSemidef) :
    a3 C Y = (C * schur Y Y).trace ∧ 0 ≤ a3 C Y := by
  constructor
  · unfold a3 Matrix.trace
    apply Finset.sum_congr rfl; intro i _
    simp only [diag_apply, Matrix.mul_apply, schur]
    apply Finset.sum_congr rfl; intro j _
    rw [entry_sym hy.1 i j, pow_two]
  · have h := (schur_psd hc (schur_psd hy hy)).2 (fun _ => 1)
    simpa [a3, dotProduct, mulVec, schur, pow_two] using h

/-- Conditional positive semidefiniteness of the interaction, normalization of
`φ`, and positive excitation gaps suffice for the explicit orbital formula. This
also applies to every full-support simple closed shell and any orthonormal real
excited-orbital basis; no sign assumptions on individual orbitals are needed. -/
theorem weak_coefficient [DecidableEq ι] (U : Matrix ι ι ℝ) (hu : ConditionalPSD U)
    (φ : ι → ℝ) (hφ : ∑ i, φ i ^ 2 = 1) (B : Matrix ι κ ℝ) (d : κ → ℝ)
    (hd : ∀ a, 0 < d a) :
    let C := centered (fun i => φ i ^ 2) U
    let Y := response C φ B d
    a3 C Y = (C * schur Y Y).trace ∧ 0 ≤ a3 C Y := by
  exact coefficient_trace (centered_psd hu _ hφ) (response_psd (centered_psd hu _ hφ) φ B d hd)

#print axioms source_entry
#print axioms source_ground_zero
#print axioms response_from_source
#print axioms centered_entry
#print axioms centered_mul_density
#print axioms resolvent_entry
#print axioms centered_psd
#print axioms cauchy_psd
#print axioms schur_psd
#print axioms response_psd
#print axioms coefficient_trace
#print axioms weak_coefficient
end
end WuContinuum.Weak

