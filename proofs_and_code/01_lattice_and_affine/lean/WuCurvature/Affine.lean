import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Three-site, two-electron spin singlet with positive pair transfer. Orbitals are
`c=0`, `a=(1-2)/√2`, `b=(1+2)/√2`, with the digits denoting site kets. Each mixed
pair is the normalized symmetric orbital product. The six complex amplitudes span
the entire singlet sector. Every density constraint is imposed in the site basis. -/
namespace WuCurvature.Affine

open Filter Set
open scoped Topology

noncomputable section

structure Singlet where
  cc : ℂ
  aa : ℂ
  bb : ℂ
  ca : ℂ
  cb : ℂ
  ab : ℂ

/-- Absolute square and real part of a Hermitian cross term, in real coordinates. -/
def sq (z : ℂ) : ℝ := z.re^2 + z.im^2
def cross (z w : ℂ) : ℝ := z.re * w.re + z.im * w.im

theorem sq_nonneg (z : ℂ) : 0 ≤ sq z := by unfold sq; positivity

def mass (s : Singlet) := sq s.cc + sq s.aa + sq s.bb + sq s.ca + sq s.cb + sq s.ab

def nC (s : Singlet) := 2 * sq s.cc + sq s.ca + sq s.cb

/-- Occupation difference between sites 1 and 2, the expectation of a†b+b†a. -/
def imbalance (s : Singlet) := 2 * (cross s.ca s.cb +
    Real.sqrt 2 * (cross s.aa s.ab + cross s.ab s.bb))

def nLeft (s : Singlet) := (2 * mass s - nC s + imbalance s) / 2
def nRight (s : Singlet) := (2 * mass s - nC s - imbalance s) / 2

def Admissible (s : Singlet) : Prop :=
  mass s = 1 ∧ nC s = 1 ∧ nLeft s = 1/2 ∧ nRight s = 1/2

/-- One-body Hamiltonian dΓ(|a⟩⟨a|). -/
def kinetic (s : Singlet) := 2 * sq s.aa + sq s.ca + sq s.ab

/-- Two-body operator I - |cc⟩⟨aa| - |aa⟩⟨cc|. -/
def interaction (s : Singlet) := mass s - 2 * cross s.cc s.aa

theorem interaction_psd (s : Singlet) : 0 ≤ interaction s := by
  unfold interaction mass cross
  have h : 0 ≤ (s.cc.re - s.aa.re)^2 + (s.cc.im - s.aa.im)^2 := by positivity
  unfold sq
  nlinarith [_root_.sq_nonneg s.bb.re, _root_.sq_nonneg s.bb.im, _root_.sq_nonneg s.ca.re, _root_.sq_nonneg s.ca.im,
    _root_.sq_nonneg s.cb.re, _root_.sq_nonneg s.cb.im, _root_.sq_nonneg s.ab.re, _root_.sq_nonneg s.ab.im]

def energy (t : ℝ) (s : Singlet) := kinetic s + t * interaction s

/-- The exact ground-state lower bound with the representing site potential t²/4. -/
theorem ground_bound (t : ℝ) (s : Singlet) :
    t * mass s ≤ energy t s + t^2 / 4 * nC s := by
  have hr := sq_nonneg s.ca
  have hi := sq_nonneg s.ab
  have hv : 0 ≤ t^2 * (sq s.ca + sq s.cb) :=
    mul_nonneg (_root_.sq_nonneg t) (add_nonneg (sq_nonneg _) (sq_nonneg _))
  have hw : 0 ≤ 2 * ((s.aa.re - t * s.cc.re / 2)^2 +
                       (s.aa.im - t * s.cc.im / 2)^2) := by positivity
  unfold energy kinetic interaction nC cross
  simp only [sq] at *
  nlinarith only [hr, hi, hv, hw]

/-- A normalized state saturating the supporting Hamiltonian. -/
def trial (t : ℝ) : Singlet :=
  ⟨↑(Real.sqrt (1/2)), ↑(t/2 * Real.sqrt (1/2)), ↑(Real.sqrt (1/2 - t^2/8)), 0, 0, 0⟩

private theorem trial_squares (t : ℝ) (ht : t^2 ≤ 4) :
    sq (trial t).cc = 1/2 ∧ sq (trial t).aa = t^2/8 ∧ sq (trial t).bb = 1/2-t^2/8 := by
  have hr := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 1/2)
  have hw := Real.sq_sqrt (by linarith : 0 ≤ 1/2-t^2/8)
  simp only [sq, trial, Complex.ofReal_re, Complex.ofReal_im, zero_pow (by decide : 2 ≠ 0),
    add_zero, mul_pow, hr, hw]
  exact ⟨trivial, by ring, trivial⟩

theorem trial_admissible (t : ℝ) (ht : t^2 ≤ 4) : Admissible (trial t) := by
  obtain ⟨hc, ha, hb⟩ := trial_squares t ht
  have hm : mass (trial t) = 1 := by
    unfold mass
    rw [hc, ha, hb]
    simp [trial, sq]
    ring
  have hn : nC (trial t) = 1 := by
    unfold nC
    rw [hc]
    norm_num [trial, sq]
  have hz : imbalance (trial t) = 0 := by simp [imbalance, cross, trial]
  exact ⟨hm, hn, by norm_num [nLeft, hm, hn, hz], by norm_num [nRight, hm, hn, hz]⟩

private theorem trial_energy (t : ℝ) (ht : t^2 ≤ 4) : energy t (trial t) = t - t^2/4 := by
  obtain ⟨_, ha, _⟩ := trial_squares t ht
  have hm := (trial_admissible t ht).1
  have hr := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 1/2)
  unfold energy kinetic interaction
  rw [hm, ha]
  simp only [trial, sq, cross, Complex.ofReal_re, Complex.ofReal_im, Complex.zero_re,
    Complex.zero_im, zero_pow (by decide : 2 ≠ 0), add_zero, mul_zero]
  linear_combination (-t^2) * hr

def energyValues (t : ℝ) : Set ℝ := {e | ∃ s : Singlet, Admissible s ∧ e = energy t s}

def levy (t : ℝ) : ℝ := sInf (energyValues t)

theorem levy_exact (t : ℝ) (ht : t^2 ≤ 4) : levy t = t - t^2/4 := by
  apply IsLeast.csInf_eq
  constructor
  · exact ⟨trial t, trial_admissible t ht, (trial_energy t ht).symm⟩
  · rintro e ⟨s, hs, rfl⟩
    have h := ground_bound t s
    rw [hs.1, hs.2.1] at h
    linarith

private theorem near_parabola (t : ℝ) (ht : t^2 < 4) :
    levy =ᶠ[𝓝 t] (fun x : ℝ => x - x^2/4) := by
  have h : ∀ᶠ x : ℝ in 𝓝 t, x^2 < 4 :=
    (continuousAt_id.pow 2).eventually_lt continuousAt_const ht
  exact h.mono (fun x hx => levy_exact x hx.le)

/-- The Hartree subtraction `u` can be any fixed real constant. -/
def integrand (u t : ℝ) : ℝ := deriv levy t - u

theorem integrand_exact (u t : ℝ) (ht : t^2 < 4) : integrand u t = 1 - t/2 - u := by
  have hd' : HasDerivAt (fun x : ℝ => x - x^2/4) (1-t/2) t := by
    have hd : HasDerivAt (fun x : ℝ => x - x^2/4) (1 - (2 * t^(2-1) * 1)/4) t :=
      HasDerivAt.sub (hasDerivAt_id t) (((hasDerivAt_id t).pow 2).div_const 4)
    convert hd using 1
    ring
  rw [integrand, (hd'.congr_of_eventuallyEq (near_parabola t ht)).deriv]

theorem integrand_deriv (u t : ℝ) (ht : t^2 < 4) : deriv (integrand u) t = -(1/2 : ℝ) := by
  have h : ∀ᶠ x : ℝ in 𝓝 t, x^2 < 4 :=
    (continuousAt_id.pow 2).eventually_lt continuousAt_const ht
  have hder : HasDerivAt (fun x : ℝ => 1 - x/2 - u) (-(1/2)) t := by
    have hd : HasDerivAt (fun x : ℝ => 1 - x/2) (0-1/2) t :=
      HasDerivAt.sub (hasDerivAt_const t (1:ℝ)) ((hasDerivAt_id t).div_const 2)
    have hdc : HasDerivAt (fun x : ℝ => 1-x/2-u) (0-1/2) t := hd.sub_const u
    convert hdc using 1
    ring
  exact (hder.congr_of_eventuallyEq (h.mono (fun x hx => integrand_exact u x hx))).deriv

theorem affine_nontrivial (u t : ℝ) (hl : 0 ≤ t) (hr : t ≤ 1) :
    integrand u t = 1-t/2-u ∧ deriv (integrand u) t = -(1/2 : ℝ) ∧
    deriv (deriv (integrand u)) t = 0 := by
  have ht : t^2 < 4 := by nlinarith [mul_nonneg hl (sub_nonneg.mpr hr)]
  have h : ∀ᶠ x : ℝ in 𝓝 t, x^2 < 4 :=
    (continuousAt_id.pow 2).eventually_lt continuousAt_const ht
  exact ⟨integrand_exact u t ht, integrand_deriv u t ht,
    ((hasDerivAt_const t (-(1/2):ℝ)).congr_of_eventuallyEq
      (h.mono (fun x hx => integrand_deriv u x hx))).deriv⟩

#print axioms interaction_psd
#print axioms ground_bound
#print axioms trial_admissible
#print axioms levy_exact
#print axioms integrand_exact
#print axioms integrand_deriv
#print axioms affine_nontrivial

end
end WuCurvature.Affine
