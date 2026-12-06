import Mathlib.Data.Real.Sqrt
import Mathlib.Data.Real.Pi.Bounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebraic curvature certificates for the two separated dumbbells. The
continuous variational estimates producing the envelope are proved in the
accompanying research report. `cell` uses coupling origin zero. -/
namespace WuDumbbell
noncomputable section

/-- In particular the apparently singular gradient multiplier is uniformly
bounded whenever its denominator is positive. The cross-multiplied identity
is valid also at contact. -/
theorem gradient_numerator_bound (a b : ℝ) (hb : b^2 ≤ 1) :
    b^2*(1-a^2) ≤ 2*(1-a*b) := by
  nlinarith only [sq_nonneg (1-a*b), hb]

theorem gradient_quotient_bound (a b : ℝ) (hb : b^2 ≤ 1) (hab : 0 ≤ 1-a*b) :
    b^2*(1-a^2)/(1-a*b) ≤ 2 := by
  rcases hab.eq_or_lt with h|h
  · rw [← h]; norm_num
  · exact (div_le_iff₀ h).2 (by linarith only [gradient_numerator_bound a b hb])

/-- For symmetric endpoint charge, averaging the two signs removes the
factor of two from the preceding estimate. At a zero denominator Lean uses
zero for `0 / 0`; on the analytic side that endpoint is handled by a cutoff or
the Lipschitz embedding in the manuscript. -/
theorem paired_gradient_bound (a b : ℝ) (ha : a^2 ≤ 1) (hb : b^2 ≤ 1) :
    (b^2*(1-a^2)/(1-a*b) + b^2*(1-a^2)/(1+a*b))/2 ≤ 1 := by
  have hab : (a*b)^2 ≤ 1 := by
    calc (a*b)^2 = a^2*b^2 := by ring
         _ ≤ 1*1 := mul_le_mul ha hb (sq_nonneg _) (by norm_num)
         _ = 1 := by ring
  have hm : 0 ≤ 1-a*b := by nlinarith only [hab, sq_nonneg (a*b-1)]
  have hp : 0 ≤ 1+a*b := by nlinarith only [hab, sq_nonneg (a*b+1)]
  rcases hm.eq_or_lt with hm|hm
  · have h1 : a*b = 1 := by linarith
    have ha1 : a^2 = 1 := by
      have hv := mul_le_mul_of_nonneg_left hb (sq_nonneg a)
      nlinarith only [hv, ha, congrArg (fun t : ℝ => t^2) h1]
    rw [ha1]; norm_num
  rcases hp.eq_or_lt with hp|hp
  · have h1 : a*b = -1 := by linarith
    have ha1 : a^2 = 1 := by
      have hv := mul_le_mul_of_nonneg_left hb (sq_nonneg a)
      nlinarith only [hv, ha, congrArg (fun t : ℝ => t^2) h1]
    rw [ha1]; norm_num
  have hmul : 0 < (1-a*b)*(1+a*b) := mul_pos hm hp
  have hid : (b^2*(1-a^2)/(1-a*b) + b^2*(1-a^2)/(1+a*b))/2 =
      b^2*(1-a^2)/((1-a*b)*(1+a*b)) := by
    field_simp [hm.ne', hp.ne']; ring
  rw [hid]; apply (div_le_iff₀ hmul).2
  nlinarith only [hb]

/-- The written bridge estimate uses at most 1.001 times the ideal cost. -/
theorem bridge_pi_budget : (1001/1000 : ℝ)*Real.pi^2/8 < 5/4 := by
  have hx := Real.pi_lt_d2
  have h := mul_pos (sub_pos.mpr hx) (by positivity : 0 < 3.15 + Real.pi)
  nlinarith only [h]

/-- Elimination of the same-lobe leakage probability by a quadratic penalty.
`a = λ(M-m)` is the interaction energy penalty per unit of leakage. -/
theorem leakage_penalty (E K base eta q a : ℝ) (hq : 0 ≤ q) (ha : 0 < a)
    (hE : K*(1-2*Real.sqrt eta-5*Real.sqrt q) + base + a*q ≤ E) :
    K+base-2*K*Real.sqrt eta-25*K^2/(4*a) ≤ E := by
  have hp : 0 ≤ (2*a*Real.sqrt q-5*K)^2 := sq_nonneg _
  have hsq : (Real.sqrt q)^2 = q := Real.sq_sqrt hq
  have hl : 5*K*Real.sqrt q ≤ a*q + 25*K^2/(4*a) := by
    have h0 : (5*K*Real.sqrt q-a*q)*(4*a) ≤ 25*K^2 := by
      have h1 : a^2*(Real.sqrt q)^2 = a^2*q := by rw [hsq]
      nlinarith only [hp, h1]
    have h := (le_div_iff₀ (by positivity : 0 < 4*a)).2 h0
    linarith only [h]
  linarith only [hE, hl]

/-- The alternative to completing the square: a state below a cross-sector
threshold has at most `(D-m)/(M-m)` same-lobe probability. The kinetic
contribution is nonnegative in the ground-state-transform variables. -/
theorem localization_below_crossing (E l D m M q : ℝ) (hl : 0 < l) (hm : m < M)
    (hin : l*m+l*(M-m)*q ≤ E) (hout : E ≤ l*D) : q ≤ (D-m)/(M-m) := by
  apply (le_div_iff₀ (sub_pos.mpr hm)).2
  apply (le_of_mul_le_mul_left _ hl : _)
  linarith only [hin,hout]

/-- Arithmetic budgets at the radii of the strict proof. The inputs to the
arithmetic expressions (mass tail, capacity and Coulomb estimates) are
established in the written Sobolev and geometry proof. -/
theorem geometric_budgets :
    let r : ℝ := 1/100000000
    let η := 3*r^2
    (1+2*r)^2/(1-2*r) ≤ 1001/1000 ∧ 8*r ≤ (3/10000 : ℝ)^2 ∧
    42*(3*r) ≤ 1/100 ∧ 4*r+5*(3/10000)+42*(2*r) ≤ 1/100 ∧
    42*(3*r+4*η) ≤ 1/100 ∧ 42*(2*r+4*(14*r)) ≤ 1/100 := by norm_num

def cell (F : ℝ → ℝ) (h : ℝ) := F (3*h)-3*F (2*h)+3*F h-F 0

def envelopeAt (G : ℝ → ℝ) (c e x : ℝ) : Prop :=
  min x 1-e ≤ G x ∧ G x ≤ min x c+e

/-- A sectorwise lower bound on the infimum and two admissible upper
trials suffice to derive the energy envelope, without fixing individual
sector densities in the lower bound. `cross` and `same` are lower bounds
for the corresponding support sectors after subtraction of the background. -/
theorem envelope_from_sectors (G : ℝ → ℝ) (c e z cross same : ℝ)
    (hcross : z-e ≤ cross) (hsame : 1-e ≤ same) (hlo : min cross same ≤ G z)
    (huc : G z ≤ z+e) (hus : G z ≤ c+e) : envelopeAt G c e z := by
  constructor
  · apply le_trans _ hlo
    apply le_min
    · exact le_trans (sub_le_sub_right (min_le_left z 1) e) hcross
    · exact le_trans (sub_le_sub_right (min_le_right z 1) e) hsame
  · rcases le_total z c with hz|hz
    · simpa only [min_eq_left hz] using huc
    · simpa only [min_eq_right hz] using hus

/-- Directly compose the physical two-sector bounds with the geometry
estimates, preserving the common background at the actual coupling. `sep`
is the kinetic trial cost, `iS` its interaction expectation and `p` the
normalized kinetic deficit. This is the physical-input version of the
abstract node budget. -/
theorem envelope_from_physical_bounds (G : ℝ → ℝ)
    (F T K l I X z mX m D iS sep p c e : ℝ) (hK : 0 < K)
    (hz : l*(X-I) = K*z) (hg : F = T+l*I+K*G z)
    (hl : T+min (l*mX) (l*m+(1-p)*K) ≤ F)
    (ht1 : F ≤ T+l*D) (ht2 : F ≤ T+sep+l*iS)
    (hX : l*(X-mX) ≤ K*e) (hI : l*(I-m)+p*K ≤ K*e)
    (hD : l*(D-X) ≤ K*e) (hS : sep+l*(iS-I) ≤ K*(c+e)) : envelopeAt G c e z := by
  constructor
  · apply (le_of_mul_le_mul_left _ hK : _)
    have hv := mul_le_mul_of_nonneg_left (min_le_left z 1) hK.le
    have hc := mul_le_mul_of_nonneg_left (min_le_right z 1) hK.le
    rcases le_total (l*mX) (l*m+(1-p)*K) with h|h
    · rw [min_eq_left h] at hl; linarith only [hg, hz, hl, hX, hv]
    · rw [min_eq_right h] at hl; linarith only [hg, hl, hI, hc]
  · apply (le_of_mul_le_mul_left _ hK : _)
    rcases le_total z c with h|h
    · rw [min_eq_left h]; linarith only [hg, hz, ht1, hD]
    · rw [min_eq_right h]; linarith only [hg, ht2, hS]

/-- Only the six explicitly sampled nodes are used. -/
theorem envelope_cells (G : ℝ → ℝ) (c e : ℝ)
    (h0 : envelopeAt G c e 0) (hh : envelopeAt G c e (1/2))
    (h1 : envelopeAt G c e 1) (h3h : envelopeAt G c e (3/2))
    (h2 : envelopeAt G c e 2) (h3 : envelopeAt G c e 3) :
    cell G (1/2) ≤ c-3/2+8*e ∧ 4-3*c-8*e ≤ cell G 1 := by
  have h0lo := h0.1
  have h0up := (h0.2).trans (add_le_add_right (min_le_left 0 c) e)
  have hhup := (hh.2).trans (add_le_add_right (min_le_left (1/2) c) e)
  have h1lo := h1.1
  have h3hup := (h3h.2).trans (add_le_add_right (min_le_right (3/2) c) e)
  have h2up := (h2.2).trans (add_le_add_right (min_le_right 2 c) e)
  have h3lo := h3.1
  norm_num at h0lo h1lo h3lo
  constructor <;> norm_num [cell] <;> linarith

theorem certified_signs (G : ℝ → ℝ) (c e : ℝ) (hc : c ≤ 5/4) (he : e ≤ 1/100)
    (h0 : envelopeAt G c e 0) (hh : envelopeAt G c e (1/2))
    (h1 : envelopeAt G c e 1) (h3h : envelopeAt G c e (3/2))
    (h2 : envelopeAt G c e 2) (h3 : envelopeAt G c e 3) :
    cell G (1/2) ≤ -17/100 ∧ 17/100 ≤ cell G 1 := by
  obtain ⟨hn,hp⟩ := envelope_cells G c e h0 hh h1 h3h h2 h3
  constructor <;> linarith

/-- An alternative budget also covers normalization by a conservative
kinetic lower scale of about 0.973 times the estimated one-body gap. -/
theorem relaxed_signs (G : ℝ → ℝ) (c e : ℝ) (hc : c ≤ 13/10) (he : e ≤ 1/100)
    (h0 : envelopeAt G c e 0) (hh : envelopeAt G c e (1/2))
    (h1 : envelopeAt G c e 1) (h3h : envelopeAt G c e (3/2))
    (h2 : envelopeAt G c e 2) (h3 : envelopeAt G c e 3) :
    cell G (1/2) ≤ -12/100 ∧ 2/100 ≤ cell G 1 := by
  obtain ⟨hn,hp⟩ := envelope_cells G c e h0 hh h1 h3h h2 h3
  constructor <;> linarith

/-- Rescale normalized coupling and restore the common kinetic and linear
Hartree background. The third difference annihilates both terms. -/
theorem restore_units (F G : ℝ → ℝ) (r K offset slope h : ℝ)
    (hf : ∀ z, F (r*z) = offset+slope*z+K*G z) : cell F (r*h) = K*cell G h := by
  unfold cell
  rw [show 3*(r*h)=r*(3*h) by ring, show 2*(r*h)=r*(2*h) by ring]
  have z := hf 0
  simp only [mul_zero] at z
  rw [hf, hf, hf, z]; ring

/-- Physical coordinate scaling, applied to an energy satisfying the scaled
Levy identity. The change of density itself is a written H¹ argument. -/
def scaled (γ : ℝ) (F : ℝ → ℝ) (l : ℝ) : ℝ := γ^2*F (l/γ)

theorem scaled_cell (F : ℝ → ℝ) (γ h : ℝ) (hg : 0 < γ) :
    cell (scaled γ F) (γ*h) = γ^2*cell F h := by
  unfold cell scaled
  have a (x : ℝ) : x*(γ*h)/γ=x*h := by field_simp [hg.ne']; ring
  rw [a,a,show γ*h/γ=h by field_simp [hg.ne'],zero_div]; ring

/-- A single compression parameter brings both cells into [0,1]. -/
theorem physical_cells (F : ℝ → ℝ) (r : ℝ) (hr : 0 < r)
    (hn : cell F (r/2) < 0) (hp : 0 < cell F r) :
    ∃ γ : ℝ, 0 < γ ∧ 0 < γ*(r/2) ∧ 3*(γ*(r/2)) ≤ 1 ∧ 3*(γ*r) ≤ 1 ∧
      cell (scaled γ F) (γ*(r/2)) < 0 ∧ 0 < cell (scaled γ F) (γ*r) := by
  let γ : ℝ := 1/(1+3*r)
  have hg : 0 < γ := by dsimp [γ]; positivity
  have hh : 3*(γ*r) ≤ 1 := by
    dsimp [γ]; rw [div_mul_eq_mul_div, mul_div_assoc']
    apply (div_le_iff₀ (by positivity)).2; linarith
  refine ⟨γ,hg,by positivity,by nlinarith [mul_pos hg hr],hh,?_,?_⟩
  · rw [scaled_cell _ _ _ hg]; exact mul_neg_of_pos_of_neg (sq_pos_of_pos hg) hn
  · rw [scaled_cell _ _ _ hg]; exact mul_pos (sq_pos_of_pos hg) hp

/-- Complete chain from the six variational enclosures through restoration
of physical units to two strict signs for one scaled energy in [0,1]. -/
theorem scaled_mixed_from_envelope (F G : ℝ → ℝ) (r K offset slope c e : ℝ)
    (hr : 0 < r) (hK : 0 < K) (hc : c ≤ 13/10) (he : e ≤ 1/100)
    (hf : ∀ z, F (r*z) = offset+slope*z+K*G z)
    (h0 : envelopeAt G c e 0) (hh : envelopeAt G c e (1/2))
    (h1 : envelopeAt G c e 1) (h3h : envelopeAt G c e (3/2))
    (h2 : envelopeAt G c e 2) (h3 : envelopeAt G c e 3) :
    ∃ γ : ℝ, 0 < γ ∧ 0 < γ*(r/2) ∧ 3*(γ*(r/2)) ≤ 1 ∧ 3*(γ*r) ≤ 1 ∧
      cell (scaled γ F) (γ*(r/2)) < 0 ∧ 0 < cell (scaled γ F) (γ*r) := by
  obtain ⟨hn,hp⟩ := relaxed_signs G c e hc he h0 hh h1 h3h h2 h3
  apply physical_cells _ _ hr
  · rw [show r/2=r*(1/2) by ring,restore_units F G r K offset slope (1/2) hf]
    exact mul_neg_of_pos_of_neg hK (lt_of_le_of_lt hn (by norm_num))
  · have h := restore_units F G r K offset slope 1 hf
    rw [mul_one] at h
    rw [h]; exact mul_pos hK (lt_of_lt_of_le (by norm_num) hp)

#print axioms localization_below_crossing
#print axioms geometric_budgets
#print axioms bridge_pi_budget
#print axioms envelope_from_physical_bounds
#print axioms envelope_from_sectors
#print axioms relaxed_signs
#print axioms scaled_mixed_from_envelope
#print axioms gradient_numerator_bound
#print axioms gradient_quotient_bound
#print axioms paired_gradient_bound
#print axioms leakage_penalty
#print axioms envelope_cells
#print axioms certified_signs
#print axioms restore_units
#print axioms scaled_cell
#print axioms physical_cells
end
end WuDumbbell
