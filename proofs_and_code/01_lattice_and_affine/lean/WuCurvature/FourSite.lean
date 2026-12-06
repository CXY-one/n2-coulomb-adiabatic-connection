import WuCurvature.Ground
import Mathlib.Data.Real.Archimedean
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! All sixteen ordered configurations and both real components of a complex
singlet are present throughout the constrained search. Nonzero homogeneous
coordinates implement normalization by division by the squared norm. -/
namespace WuCurvature.FourSite
open scoped BigOperators
noncomputable section
abbrev Site := Fin 4
abbrev Config := Site × Site

def orbit (d i x : ℝ) (p : Config) : ℝ :=
  if p.1 = p.2 then d else if p.1.val / 2 = p.2.val / 2 then i else x

def U := orbit 9 3 4
/-- Magnitudes of the nonpositive one-particle hoppings. -/
def t := orbit 0 (1/4) (1/1024)
def J (p q : Config) : ℝ :=
  (if p.2 = q.2 then t (p.1,q.1) else 0) + (if p.1 = q.1 then t (p.2,q.2) else 0)
def diag (l : ℝ) (p : Config) : ℝ := l * U p

def orbit_symm (d i x : ℝ) (a b : Site) : orbit d i x (a,b) = orbit d i x (b,a) := by
  simp only [orbit, @eq_comm _ b a, @eq_comm _ (b.val/2) (a.val/2)]

/-- Rational coordinates in units of 1/12. -/
def xyz (s : Site) : ℝ × ℝ × ℝ :=
  if s = 0 then (2,0,0) else if s = 1 then (-2,0,0) else
    if s = 2 then (0,2,1) else (0,-2,1)

def distSq (a b : Site) : ℝ :=
  (( (xyz a).1 - (xyz b).1 )^2 + ((xyz a).2.1-(xyz b).2.1)^2
    + ((xyz a).2.2-(xyz b).2.2)^2) / 144

/-- The positive off-site entries satisfy exactly the reciprocal-distance law. -/
theorem offsite_coulomb (a b : Site) (h : a ≠ b) :
    0 < U (a,b) ∧ distSq a b * U (a,b)^2 = 1 := by
  fin_cases a <;> fin_cases b <;> first | exact (h rfl).elim |
    norm_num (config := { decide := true }) [U, orbit, distSq, xyz]

/-- Explicit strictly positive diagonal remainder, besides squares of sums. -/
theorem repulsion_lower (v : Site → ℝ) :
    4*(∑ a, v a ^ 2) ≤ ∑ a, ∑ b, U (a,b)*v a*v b := by
  have factor : (∑ a, ∑ b, U (a,b)*v a*v b) =
      4*(∑ a, v a ^ 2) + 4*(v 0+v 1+v 2+v 3)^2 +
      (v 0-v 1)^2 + (v 2-v 3)^2 := by
    simp (config := {decide := true}) only [Fin.sum_univ_four, U, orbit, Prod.fst,
      Prod.snd, if_true, if_false]
    ring
  rw [factor]; linarith [sq_nonneg (v 0+v 1+v 2+v 3), sq_nonneg (v 0-v 1), sq_nonneg (v 2-v 3)]

private theorem J_symm (p q : Config) : J p q = J q p := by
  simp only [J, t, orbit_symm (0:ℝ) (1/4) (1/1024) q.1 p.1,
    orbit_symm (0:ℝ) (1/4) (1/1024) q.2 p.2, @eq_comm _ q.1 p.1, @eq_comm _ q.2 p.2]

private theorem J_nonneg (p q : Config) : 0 ≤ J p q := by
  have ht (a b : Site) : 0 ≤ t (a,b) := by dsimp [t, orbit]; split_ifs <;> norm_num
  dsimp [J]
  exact add_nonneg (by split <;> simp [ht]) (by split <;> simp [ht])

structure Wave where
  re : Config → ℝ
  im : Config → ℝ

def mass (z : Wave) : ℝ := (∑ p, z.re p ^ 2) + ∑ p, z.im p ^ 2

def adm (z : Wave) : Prop := 0 < mass z ∧
  (∀ a b, z.re (a,b) = z.re (b,a) ∧ z.im (a,b) = z.im (b,a)) ∧
  ∀ a, 4*(∑ b, (z.re (a,b)^2 + z.im (a,b)^2)) = mass z

def energy (l : ℝ) (z : Wave) : ℝ := (form (diag l) J z.re + form (diag l) J z.im) / mass z

def values (l : ℝ) : Set ℝ := {e | ∃ z : Wave, adm z ∧ e = energy l z}
def F (l : ℝ) : ℝ := sInf (values l)
def trial (d i x : ℝ) : Wave := ⟨orbit d i x, fun _ => 0⟩

set_option maxHeartbeats 2000000 in
private theorem row_formula (l d i x : ℝ) (p : Config) :
    action (diag l) J (orbit d i x) p = orbit
      (9*l*d-i/2-x/256) (3*l*i-d/2-x/256) ((4*l-1/2)*x-(d+i)/512) p := by
  obtain ⟨a,b⟩ := p
  fin_cases a <;> fin_cases b <;>
    simp (config := {decide := true}) only [action, diag, J, U, t, orbit, Fintype.sum_prod_type, Fin.sum_univ_four,
      Prod.fst, Prod.snd, if_true, if_false] <;> ring

private theorem row_mass (d i x : ℝ) (a : Site) :
    ∑ b, orbit d i x (a,b)^2 = d^2+i^2+2*x^2 := by
  fin_cases a <;> simp (config := {decide := true}) only [orbit, Fin.sum_univ_four, Prod.fst, Prod.snd, if_true, if_false] <;> ring

private theorem trial_adm (d i x : ℝ) (hd : 0 < d) : adm (trial d i x) := by
  have m : mass (trial d i x) = 4*(d^2+i^2+2*x^2) := by
    simp [mass, trial, Fintype.sum_prod_type, row_mass]
  refine ⟨m ▸ (by positivity), fun a b => ⟨orbit_symm _ _ _ a b,rfl⟩, fun a => ?_⟩
  rw [m]
  simp [trial, row_mass]

private theorem row_enclose (l L B d i x : ℝ) (hd : 0 < d) (hi : 0 < i) (hx : 0 < x)
    (hD : L*d ≤ 9*l*d-i/2-x/256 ∧ 9*l*d-i/2-x/256 ≤ B*d)
    (hI : L*i ≤ 3*l*i-d/2-x/256 ∧ 3*l*i-d/2-x/256 ≤ B*i)
    (hX : L*x ≤ (4*l-1/2)*x-(d+i)/512 ∧ (4*l-1/2)*x-(d+i)/512 ≤ B*x) :
    L ≤ F l ∧ F l ≤ B := by
  let f := orbit d i x
  have hf (p : Config) : 0 < f p := by dsimp [f, orbit]; split_ifs <;> assumption
  have hr (p : Config) : L*f p ≤ action (diag l) J f p ∧ action (diag l) J f p ≤ B*f p := by
    dsimp only [f]; rw [row_formula]; unfold orbit; split_ifs <;> assumption
  have low (z : Wave) (hz : adm z) : L ≤ energy l z := by
    apply (le_div_iff₀ hz.1).2
    rw [mass, mul_add]
    exact add_le_add (form_lower (diag l) J J_symm J_nonneg f hf L (fun p => (hr p).1) z.re)
      (form_lower (diag l) J J_symm J_nonneg f hf L (fun p => (hr p).1) z.im)
  let z := trial d i x
  have hz : adm z := trial_adm _ _ _ hd
  have hm : energy l z ∈ values l := ⟨z,hz,rfl⟩
  have hl : ∀ e ∈ values l, L ≤ e := by rintro e ⟨w,hw,rfl⟩; exact low w hw
  refine ⟨le_csInf ⟨_,hm⟩ hl, (csInf_le ⟨L,hl⟩ hm).trans ?_⟩
  apply (div_le_iff₀ hz.1).2
  have hu := Finset.sum_le_sum (s := Finset.univ) (fun p _ =>
    mul_le_mul_of_nonneg_left (hr p).2 (hf p).le)
  change form (diag l) J f + form (diag l) J (fun _ => 0) ≤ B * mass z
  have hmz : mass z = ∑ p, f p ^ 2 := by simp [z, mass, trial, f]
  simp only [hmz, form, zero_mul, Finset.sum_const_zero, add_zero, Finset.mul_sum]
  have rearr (u : ℝ) : u*(B*u) = B*u^2 := by ring
  simpa only [rearr] using hu

private theorem box1 : -1/1000 ≤ F (1/8) ∧ F (1/8) ≤ 0 := by
  apply row_enclose _ _ _ 198697 368986 10000000 <;> norm_num
private theorem box2 : 499/1000 ≤ F (2/8) ∧ F (2/8) ≤ 500/1000 := by
  apply row_enclose _ _ _ 156072 468167 10000000 <;> norm_num
private theorem box3 : 999/1000 ≤ F (3/8) ∧ F (3/8) ≤ 1000/1000 := by
  apply row_enclose _ _ _ 506344 2327570 10000000 <;> norm_num
private theorem box4 : 1418/1000 ≤ F (4/8) ∧ F (4/8) ≤ 1419/1000 := by
  apply row_enclose _ _ _ 1623066 10000000 279358 <;> norm_num
private theorem box5 : 1809/1000 ≤ F (5/8) ∧ F (5/8) ≤ 1810/1000 := by
  apply row_enclose _ _ _ 1310538 10000000 115919 <;> norm_num

def cell (a h : ℝ) := F (a+3*h) - 3*F (a+2*h) + 3*F (a+h) - F a

/-- Opposite curvature certificates at one and the same fixed two-electron density. -/
theorem mixed_certificate : cell (1/8) (1/8) ≤ -77/1000 ∧ 49/1000 ≤ cell (1/4) (1/8) := by
  obtain ⟨h1,_⟩ := box1
  obtain ⟨h2,h2'⟩ := box2
  obtain ⟨h3,h3'⟩ := box3
  obtain ⟨_,h4⟩ := box4
  obtain ⟨h5,_⟩ := box5
  norm_num [cell] at *
  constructor <;> linarith

#print axioms offsite_coulomb
#print axioms repulsion_lower
#print axioms mixed_certificate
end
end WuCurvature.FourSite
