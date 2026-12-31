module

public import PadeTaylor.Approximants.MontessusJet
public import Mathlib.Analysis.Complex.Polynomial.Basic
public import Mathlib.Analysis.Normed.Module.FiniteDimension
public import Mathlib.LinearAlgebra.Basis.VectorSpace

/-!
# Hermite interpolation at the poles

Writing a meromorphic function as `g / D`, the jets of `qg` at the roots of `D`
through one less than their multiplicities determine `q` modulo `D`. The finite
dimensional inverse gives a bound independent of the numerator degree of a
Padé pair. All multiplicities, and the empty set of poles, are allowed.
-/

@[expose] public section
noncomputable section

open Polynomial PowerSeries

namespace PadeTaylor.Approximants.Pade

namespace Montessus

variable {g : ℂ → ℂ} {n : ℕ} {p q D : ℂ[X]}

/-- Coefficients through degree `n` with the sup norm on the target. -/
def coeffs (n : ℕ) : ℂ[X] →ₗ[ℂ] (Fin (n + 1) → ℂ) where
  toFun p i := p.coeff i.val
  map_add' _ _ := by ext; simp
  map_smul' _ _ := by ext; simp

theorem norm_coeff_le (hq : q.natDegree ≤ n) (i : ℕ) : ‖q.coeff i‖ ≤ ‖coeffs n q‖ := by
  by_cases hi : i ≤ n
  · exact norm_le_pi_norm (coeffs n q) ⟨i, by omega⟩
  · rw [coeff_eq_zero_of_natDegree_lt (by omega), norm_zero]
    exact norm_nonneg _

theorem coeffs_ne_zero (hq : q.natDegree ≤ n) (hn : q ≠ 0) : coeffs n q ≠ 0 := by
  intro h
  have e := norm_coeff_le hq q.natDegree
  rw [coeff_natDegree, h, norm_zero] at e
  exact (norm_pos_iff.mpr (leadingCoeff_ne_zero.mpr hn)).not_ge e

theorem eval_le (hq : q.natDegree ≤ n) {z : ℂ} {r : ℝ} (hz : ‖z‖ ≤ r) :
    ‖q.eval z‖ ≤ ‖coeffs n q‖ * ∑ i ∈ Finset.range (n + 1), r ^ i := by
  rw [eval_eq_sum_range' (hn := Nat.lt_succ_of_le hq), Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ ↦ ?_)
  rw [norm_mul, norm_pow]
  exact mul_le_mul (norm_coeff_le hq i) (pow_le_pow_left₀ (norm_nonneg _) hz i)
    (by positivity) (norm_nonneg _)

/-- Taylor coefficients of `qg` at all roots of `D`, through the order killed by `D`. -/
def poleJets (D : ℂ[X]) (g : ℂ → ℂ) : ℂ[X] →ₗ[ℂ]
    ((a : D.roots.toFinset) → Fin (rootMultiplicity a.val D) → ℂ) where
  toFun q a i := PowerSeries.coeff i.val ((q.taylor a.val : ℂ⟦X⟧) * jet g a.val)
  map_add' _ _ := by
    funext a i
    simp [add_mul]
  map_smul' _ _ := by
    funext a i
    simp

theorem poleJets_apply (q : ℂ[X]) (a : D.roots.toFinset)
    (i : Fin (rootMultiplicity a.val D)) (ha : AnalyticAt ℂ g a.val) :
    poleJets D g q a i = PowerSeries.coeff i.val (jet (q.eval * g) a.val) := by
  rw [jet_mul (polynomial_analytic _ _) ha, jet_polynomial]
  rfl

theorem taylor_dvd_iff {a : ℂ} :
    (PowerSeries.X : ℂ⟦X⟧) ^ n ∣ (q.taylor a : ℂ⟦X⟧) ↔
      (Polynomial.X - Polynomial.C a) ^ n ∣ q := by
  rw [PowerSeries.X_pow_dvd_iff]
  simp only [Polynomial.coeff_coe]
  rw [← Polynomial.X_pow_dvd_iff]
  constructor
  · rintro ⟨b, hb⟩
    refine ⟨taylor (-a) b, ?_⟩
    apply taylor_injective a
    rw [hb, taylor_mul, taylor_pow, taylor_X_sub_C, taylor_taylor, add_neg_cancel, taylor_zero]
  · rintro ⟨b, rfl⟩
    rw [taylor_mul, taylor_pow, taylor_X_sub_C]
    exact dvd_mul_right _ _

theorem poleJets_self (D : ℂ[X]) (g : ℂ → ℂ) : poleJets D g D = 0 := by
  funext a i
  exact PowerSeries.X_pow_dvd_iff.mp
    (dvd_mul_of_dvd_left (taylor_dvd_iff.mpr (pow_rootMultiplicity_dvd D a.val))
      (jet g a.val)) i.val i.isLt

/-- The Hermite data of a polynomial, with a weight nonzero at every root, vanish
exactly on multiples of the pole polynomial. -/
theorem poleJets_eq_zero_iff (hD : D ≠ 0) (hg : ∀ a ∈ D.roots, g a ≠ 0) :
    poleJets D g q = 0 ↔ D ∣ q := by
  constructor
  · intro h
    by_cases hq : q = 0
    · rw [hq]
      exact dvd_zero D
    apply (IsAlgClosed.splits D).dvd_of_roots_le_roots hD
    apply Multiset.le_iff_count.mpr
    intro a
    by_cases ha : a ∈ D.roots
    · rw [count_roots, count_roots, le_rootMultiplicity_iff hq, ← taylor_dvd_iff]
      have hu : IsUnit (jet g a) := by
        rw [PowerSeries.isUnit_iff_constantCoeff, constantCoeff_jet, isUnit_iff_ne_zero]
        exact hg a ha
      apply hu.dvd_mul_right.mp
      apply PowerSeries.X_pow_dvd_iff.mpr
      intro i hi
      exact congrFun (congrFun h ⟨a, Multiset.mem_toFinset.mpr ha⟩) ⟨i, hi⟩
    · rw [Multiset.count_eq_zero_of_notMem ha]
      exact Nat.zero_le _
  · rintro ⟨b, rfl⟩
    funext a i
    change PowerSeries.coeff _ (((D * b).taylor a.val : ℂ⟦X⟧) * jet g a.val) = 0
    rw [taylor_mul, coe_mul, mul_assoc]
    exact PowerSeries.X_pow_dvd_iff.mp
      (dvd_mul_of_dvd_left (taylor_dvd_iff.mpr (pow_rootMultiplicity_dvd D a.val)) _)
      i.val i.isLt

/-- Stability of weighted Hermite interpolation, in coefficient sup norm.
The constant depends only on the pole polynomial and the analytic numerator. -/
theorem hermite_bound (hD : D.Monic) (hd : D.natDegree = n)
    (hg : ∀ a ∈ D.roots, g a ≠ 0) :
    ∃ C : ℝ, 0 < C ∧ ∀ q : ℂ[X], q.natDegree ≤ n →
      ‖coeffs n (q - q.coeff n • D)‖ ≤ C * ‖poleJets D g q‖ := by
  let V := degreeLT ℂ n
  let A := (poleJets D g).comp V.subtype
  have hi : LinearMap.ker A = ⊥ := by
    apply LinearMap.ker_eq_bot'.mpr
    intro x hx
    apply Subtype.ext
    by_contra hn
    have dv : D ∣ x.val := (poleJets_eq_zero_iff hD.ne_zero hg).mp hx
    have hlt : x.val.natDegree < n :=
      (natDegree_lt_iff_degree_lt hn).mpr (mem_degreeLT.mp x.property)
    have hle := natDegree_le_of_dvd dv hn
    omega
  let B := ((coeffs n).comp V.subtype).comp A.leftInverse
  obtain ⟨C, hC, hB⟩ := B.toContinuousLinearMap.bound
  refine ⟨C, hC, fun q hq ↦ ?_⟩
  have hm : q - q.coeff n • D ∈ V := by
    apply mem_degreeLT.mpr
    apply (degree_lt_iff_coeff_zero _ _).mpr
    intro k hk
    rw [coeff_sub, AddMonoidAlgebra.coeff_smul_apply, smul_eq_mul]
    rcases hk.eq_or_lt with rfl | hlt
    · rw [← hd, coeff_natDegree, hD.leadingCoeff, mul_one, sub_self]
    · rw [coeff_eq_zero_of_natDegree_lt (hq.trans_lt hlt),
        coeff_eq_zero_of_natDegree_lt (hd.trans_lt hlt), mul_zero, sub_zero]
  let x : V := ⟨_, hm⟩
  have he : A x = poleJets D g q := by
    change poleJets D g (q - q.coeff n • D) = _
    rw [map_sub, map_smul, poleJets_self, smul_zero, sub_zero]
  have hb : ‖B (A x)‖ ≤ C * ‖A x‖ := hB (A x)
  change ‖coeffs n (A.leftInverse (A x)).val‖ ≤ _ at hb
  rw [LinearMap.leftInverse_apply_of_inj hi, he] at hb
  exact hb

end Montessus
end PadeTaylor.Approximants.Pade
