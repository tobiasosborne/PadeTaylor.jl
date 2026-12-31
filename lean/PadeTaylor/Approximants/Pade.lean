module

public import Mathlib.RingTheory.PowerSeries.Trunc
public import Mathlib.RingTheory.PowerSeries.Inverse
public import Mathlib.RingTheory.Polynomial.Basic
public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.Algebra.Polynomial.FieldDivision
public import Mathlib.Tactic.Ring

/-! The Padé table, including non-normal entries. Degree bounds apply to the
Frobenius pair. Dividing out a power of X can lose that many orders. -/
noncomputable section
public section
namespace PadeTaylor.Approximants.Pade
open PowerSeries Polynomial
variable {K : Type*} [Field K] {f : K⟦X⟧} {m n : ℕ} {p q a b : K[X]}

/-- Rows m+1 through m+n of the convolution with the jet. -/
def rows (f : K⟦X⟧) (m n : ℕ) : K[X] →ₗ[K] (Fin n → K) where
  toFun q i := PowerSeries.coeff (m + 1 + i.val) ((q : K⟦X⟧) * f)
  map_add' := by
    intro x y
    funext i
    simp [add_mul]
  map_smul' := by
    intro r x
    funext i
    simp

/-- Julia column j+1 before elimination. Negative subscripts give zero. -/
theorem column (j : ℕ) (i : Fin n) :
    rows f m n (Polynomial.X ^ j) i = if j ≤ m+1+i.val then
      PowerSeries.coeff (m+1+i.val-j) f else 0 := by
  change PowerSeries.coeff _ (((Polynomial.X ^ j : K[X]) : K⟦X⟧) * f) = _
  rw [coe_pow, coe_X, PowerSeries.coeff_X_pow_mul']

structure Pair (f : K⟦X⟧) (m n : ℕ) (p q : K[X]) : Prop where
  left : p.natDegree ≤ m
  right : q.natDegree ≤ n
  ne : q ≠ 0
  contact : (PowerSeries.X : K⟦X⟧) ^ (m + n + 1) ∣ (q : K⟦X⟧) * f - p

/-- Elimination updates the column and its witness by the very same operation. -/
theorem eliminate {u v : Fin n → K} (hu : rows f m n q = u) (hv : rows f m n b = v)
    (i : Fin n) (hi : v i ≠ 0) :
    rows f m n (q - (u i / v i) • b) = u - (u i / v i) • v ∧
    (u - (u i / v i) • v) i = 0 := by
  constructor
  · rw [map_sub, map_smul, hu, hv]
  · simp [div_mul_cancel₀ _ hi]

theorem linear_system (hq : q ≠ 0) (hd : q.natDegree ≤ n) (h : rows f m n q = 0) :
    Pair f m n (trunc (m + 1) ((q : K⟦X⟧) * f)) q := by
  refine ⟨Nat.lt_succ_iff.mp (natDegree_trunc_lt _ _), hd, hq,
    PowerSeries.X_pow_dvd_iff.mpr ?_⟩
  intro k hk
  rw [map_sub, Polynomial.coeff_coe, coeff_trunc, sub_eq_zero]
  split
  · rfl
  · let i : Fin n := ⟨k - (m + 1), by omega⟩
    have e := congrFun h i
    change PowerSeries.coeff (m + 1 + (k - (m + 1))) ((q : K⟦X⟧) * f) = 0 at e
    rwa [Nat.add_sub_of_le (by omega)] at e

theorem exists_pair (f : K⟦X⟧) (m n : ℕ) :
    ∃ p q, Pair f m n p q := by
  let e := (degreeLTEquiv K (n + 1)).symm
  let A := (rows f m n).comp ((degreeLT K (n + 1)).subtype.comp e.toLinearMap)
  obtain ⟨v,hv,hne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot
    (LinearMap.ker_ne_bot_of_finrank_lt (f := A) (by simp))
  let q := e v
  have hn : q.val ≠ 0 := fun h => hne (e.injective (by rw [map_zero]; exact Subtype.ext h))
  have hd := (natDegree_lt_iff_degree_lt hn).mpr (mem_degreeLT.mp q.property)
  exact ⟨_,_,linear_system hn (Nat.lt_succ_iff.mp hd) (LinearMap.mem_ker.mp hv)⟩

theorem unique (h : Pair f m n p q) (g : Pair f m n a b) :
    p * b = a * q := by
  have hd : (p * b - a * q).natDegree ≤ m + n :=
    (natDegree_sub_le _ _).trans (max_le
      (natDegree_mul_le.trans (Nat.add_le_add h.left g.right))
      (natDegree_mul_le.trans (Nat.add_le_add g.left h.right)))
  have ht : (PowerSeries.X : K⟦X⟧) ^ (m + n + 1) ∣ ((p * b - a * q : K[X]) : K⟦X⟧) := by
    convert dvd_sub (dvd_mul_of_dvd_right g.contact (q : K⟦X⟧))
      (dvd_mul_of_dvd_right h.contact (b : K⟦X⟧)) using 1
    simp only [coe_sub, coe_mul]
    ring
  apply sub_eq_zero.mp
  ext i
  rw [Polynomial.coeff_zero]
  by_cases hi : i ≤ m+n
  · rw [← Polynomial.coeff_coe]
    exact PowerSeries.X_pow_dvd_iff.mp ht i (by omega)
  · exact coeff_eq_zero_of_natDegree_lt (by omega)

/-- Adjacent entries on a fixed antidiagonal agree through m+n+1. Their
cross difference therefore has just the top monomial. This is the identity
before division by the two denominators, including at a defective entry. -/
theorem adjacent (h : Pair f m (n+1) p q) (g : Pair f (m+1) n a b) :
    p*b - a*q = Polynomial.C ((p*b-a*q).coeff (m+n+2)) * Polynomial.X^(m+n+2) := by
  have hd : (p*b-a*q).natDegree ≤ m+n+2 :=
    (natDegree_sub_le _ _).trans (max_le
      (natDegree_mul_le.trans ((Nat.add_le_add h.left g.right).trans (by omega)))
      (natDegree_mul_le.trans ((Nat.add_le_add g.left h.right).trans (by omega))))
  have e := h.contact
  have d := g.contact
  rw [show m + (n+1) + 1 = m+n+2 by omega] at e
  rw [show m + 1 + n + 1 = m+n+2 by omega] at d
  have ht : (PowerSeries.X : K⟦X⟧) ^ (m+n+2) ∣ ((p*b-a*q : K[X]) : K⟦X⟧) := by
    convert dvd_sub (dvd_mul_of_dvd_right d (q : K⟦X⟧))
      (dvd_mul_of_dvd_right e (b : K⟦X⟧)) using 1
    simp only [coe_sub, coe_mul]
    ring
  ext i
  rw [Polynomial.coeff_C_mul_X_pow]
  split
  · subst i
    rfl
  · by_cases hi : i < m+n+2
    · rw [← Polynomial.coeff_coe]
      exact PowerSeries.X_pow_dvd_iff.mp ht i hi
    · exact coeff_eq_zero_of_natDegree_lt (by omega)

theorem reproduce (h : Pair f m n p q) (ha : a.natDegree ≤ m) (hb : b.natDegree ≤ n)
    (hne : b ≠ 0) (hf : (b : K⟦X⟧) * f = a) : p * b = a * q := by
  exact unique h ⟨ha, hb, hne, by rw [hf, sub_self]; exact dvd_zero _⟩

theorem reduced_unique (h : p * b = a * q) (h₁ : IsCoprime p q) (h₂ : IsCoprime a b)
    (hq : q.coeff 0 = 1) (hb : b.coeff 0 = 1) : p = a ∧ q = b := by
  have dn : q ≠ 0 := by intro e; simp [e] at hq
  have en : b ≠ 0 := by intro e; simp [e] at hb
  have hqb : q ∣ b := h₁.symm.dvd_of_dvd_mul_left (by rw [h]; exact dvd_mul_left _ _)
  have hbq : b ∣ q := h₂.symm.dvd_of_dvd_mul_left (by rw [← h]; exact dvd_mul_left _ _)
  have hdeg := natDegree_le_of_dvd hbq dn
  obtain ⟨c,hc⟩ := hqb
  have nz : c ≠ 0 := right_ne_zero_of_mul (hc ▸ en : q * c ≠ 0)
  rw [hc, natDegree_mul dn nz] at hdeg
  have hd : c.natDegree = 0 := by omega
  have he : b = q := by
    rw [hc, eq_C_of_natDegree_eq_zero hd] at hb ⊢
    simp [hq] at hb
    simp [hb]
  rw [he] at h
  exact ⟨mul_right_cancel₀ dn h,he.symm⟩

/-- First dependent column. Earlier columns admit no nonzero relation. -/
def First (f : K⟦X⟧) (m n : ℕ) (q : K[X]) : Prop :=
  ∀ a b, Pair f m n a b → q.natDegree ≤ b.natDegree

/-- Pivot certificate left by the completed columns. The witness is monic
of the current degree, its earlier pivot entries are zero, and this pivot
is nonzero. No constraint on the choice among nonzero pivots is needed. -/
def Pivots (f : K⟦X⟧) (m n d : ℕ) (row : Fin d → Fin n) : Prop :=
  ∀ i : Fin d, ∃ w : K[X], w.coeff i = 1 ∧ w.natDegree ≤ i.val ∧
    rows f m n w (row i) ≠ 0 ∧ ∀ j : Fin d, j < i → rows f m n w (row j) = 0

private theorem pivot_injective {d : ℕ} {row : Fin d → Fin n} (h : Pivots f m n d row)
    (k : ℕ) (hk : k ≤ d) (v : K[X]) (low : ∀ i, k ≤ i → v.coeff i = 0)
    (hv : ∀ i : Fin d, i.val < k → rows f m n v (row i) = 0) : v = 0 := by
  induction k generalizing v with
  | zero =>
    ext i
    exact (low i (Nat.zero_le _)).trans (Polynomial.coeff_zero i).symm
  | succ k ih =>
    let i : Fin d := ⟨k,hk⟩
    obtain ⟨w, hw, hd, hn, hz⟩ := h i
    have e : v - v.coeff k • w = 0 := by
      apply ih (by omega)
      · intro j hj
        rw [Polynomial.coeff_sub, AddMonoidAlgebra.coeff_smul_apply, smul_eq_mul]
        rcases hj.eq_or_lt with rfl|hgt
        · rw [show w.coeff _ = 1 from hw, mul_one, sub_self]
        · rw [low j hgt, coeff_eq_zero_of_natDegree_lt (hd.trans_lt hgt), mul_zero, sub_zero]
      · intro j hj
        rw [map_sub, map_smul, Pi.sub_apply, Pi.smul_apply, hz j hj, smul_zero, sub_zero]
        exact hv j (by omega)
    have hrow := hv i (Nat.lt_succ_self k)
    rw [sub_eq_zero.mp e, map_smul, Pi.smul_apply, smul_eq_mul] at hrow
    rw [sub_eq_zero.mp e, (mul_eq_zero.mp hrow).resolve_right hn, zero_smul]

theorem first_relation {row : Fin q.natDegree → Fin n}
    (h : Pivots f m n q.natDegree row) : First f m n q := by
  intro a b g
  by_contra! hlt
  apply g.ne
  apply pivot_injective h q.natDegree le_rfl b
  · intro j hj
    exact coeff_eq_zero_of_natDegree_lt (hlt.trans_le hj)
  · intro i _
    have e := PowerSeries.X_pow_dvd_iff.mp g.contact (m + 1 + (row i).val) (by omega)
    rw [map_sub, coeff_coe, coeff_eq_zero_of_natDegree_lt (g.left.trans_lt (by omega)),
      sub_zero] at e
    exact e

theorem first_exists (f : K⟦X⟧) (m n : ℕ) :
    ∃ p q, Pair f m n p q ∧ First f m n q := by
  classical
  have h : ∃ k, ∃ p q, Pair f m n p q ∧ q.natDegree = k := by
    obtain ⟨p,q,h⟩ := exists_pair f m n
    exact ⟨_, p, q, h, rfl⟩
  obtain ⟨p,q,hp,he⟩ := Nat.find_spec h
  exact ⟨p,q,hp,fun a b g => he.symm ▸ Nat.find_min' h ⟨a,b,g,rfl⟩⟩

private theorem cancel_unit (h : Pair f m n p q)
    {c : K[X]} (hp : p = c * a) (hq : q = c * b) (hc : c.coeff 0 ≠ 0) :
    Pair f m n a b := by
  have hn := h.ne
  rw [hq] at hn
  have cn := left_ne_zero_of_mul hn
  have bn := right_ne_zero_of_mul hn
  have deg : ∀ z : K[X], z.natDegree ≤ (c*z).natDegree := by
    intro z
    by_cases hz : z = 0
    · simp [hz]
    rw [natDegree_mul cn hz]
    omega
  have unit : IsUnit (c : K⟦X⟧) := by
    rw [PowerSeries.isUnit_iff_constantCoeff, ← coeff_zero_eq_constantCoeff_apply, coeff_coe]
    exact isUnit_iff_ne_zero.mpr hc
  refine ⟨(deg a).trans (hp ▸ h.left), (deg b).trans (hq ▸ h.right), bn,
    unit.dvd_mul_left.mp ?_⟩
  rw [mul_sub, ← mul_assoc, ← coe_mul, ← coe_mul, ← hp, ← hq]
  exact h.contact

theorem strip_numerator (h : Pair f m n p q) {d : ℕ} (hq : q = Polynomial.X ^ d * b) :
    Polynomial.X ^ d ∣ p := by
  have hne := h.ne
  rw [hq] at hne
  have hd := h.right
  rw [hq, natDegree_mul (left_ne_zero_of_mul hne) (right_ne_zero_of_mul hne),
    natDegree_X_pow] at hd
  have hqf : (PowerSeries.X : K⟦X⟧) ^ d ∣ (q : K⟦X⟧) * f := by
    rw [hq, coe_mul, coe_pow, coe_X, mul_assoc]
    exact dvd_mul_right _ _
  apply Polynomial.X_pow_dvd_iff.mpr
  intro i hi
  have e := PowerSeries.X_pow_dvd_iff.mp h.contact i (by omega)
  rwa [map_sub, PowerSeries.X_pow_dvd_iff.mp hqf i hi, zero_sub, neg_eq_zero,
    coeff_coe] at e

theorem strip (h : Pair f m n p q) (hf : First f m n q)
    {d : ℕ} (hp : p = Polynomial.X ^ d * a) (hq : q = Polynomial.X ^ d * b)
    (hb : b.coeff 0 ≠ 0) :
    IsCoprime a b ∧ (PowerSeries.X : K⟦X⟧) ^ (m + n + 1 - d) ∣ (b : K⟦X⟧) * f - a := by
  have hn := h.ne
  rw [hq] at hn
  have hb' := right_ne_zero_of_mul hn
  have hd := h.right
  rw [hq, natDegree_mul (left_ne_zero_of_mul hn) hb', natDegree_X_pow] at hd
  constructor
  · apply EuclideanDomain.isCoprime_of_dvd (fun e => hb' e.2)
    intro c hnu hc hca hcb
    obtain ⟨u,hu⟩ := hca
    obtain ⟨v,hv⟩ := hcb
    have hc0 : c.coeff 0 ≠ 0 := by
      intro hz
      apply hb
      rw [hv, coeff_zero_eq_eval_zero, eval_mul, ← coeff_zero_eq_eval_zero, hz, zero_mul]
    have hq' : q = c * (Polynomial.X ^ d * v) := by rw [hq, hv, mul_left_comm]
    have hp' : p = c * (Polynomial.X ^ d * u) := by rw [hp, hu, mul_left_comm]
    have le := hf _ _ (cancel_unit h hp' hq' hc0)
    have nz := h.ne
    rw [hq'] at nz
    rw [hq', natDegree_mul hc (right_ne_zero_of_mul nz)] at le
    apply hnu
    rw [isUnit_iff_degree_eq_zero, degree_eq_natDegree hc, show c.natDegree = 0 by omega]
    rfl
  · have e := h.contact
    rw [hp, hq, coe_mul, coe_mul, coe_pow, coe_X, mul_assoc, ← mul_sub] at e
    have hx : (PowerSeries.X : K⟦X⟧) ^ d ≠ 0 := pow_ne_zero _ PowerSeries.X_ne_zero
    apply (mul_dvd_mul_iff_left hx).mp
    rwa [← pow_add, Nat.add_sub_of_le (by omega)]

/-- A positive defect of the first relation rules out every Baker pair. -/
theorem no_baker (h : Pair f m n p q) (hf : First f m n q)
    {d : ℕ} (hd : 0 < d) (hq : q = Polynomial.X ^ d * b) (hb : b.coeff 0 ≠ 0)
    {u v : K[X]} (g : Pair f m n u v) : v.coeff 0 = 0 := by
  obtain ⟨a,hp⟩ := strip_numerator h hq
  have cop := (strip h hf hp hq hb).1
  have e := unique h g
  rw [hp, hq, mul_assoc, mul_left_comm u] at e
  have hx : (Polynomial.X : K[X]) ^ d ≠ 0 := pow_ne_zero _ Polynomial.X_ne_zero
  have r := mul_left_cancel₀ hx e
  obtain ⟨c,hc⟩ : b ∣ v :=
    cop.symm.dvd_of_dvd_mul_left (by rw [r]; exact dvd_mul_left _ _)
  have hn := h.ne
  rw [hq] at hn
  have bn := right_ne_zero_of_mul hn
  have hu : u = c * a := by
    apply mul_right_cancel₀ bn
    rw [← r, hc]
    ring
  by_contra hv
  have cn : c.coeff 0 ≠ 0 := by
    intro hz
    apply hv
    rw [hc, coeff_zero_eq_eval_zero, eval_mul, ← coeff_zero_eq_eval_zero c, hz, mul_zero]
  have le := hf _ _ (cancel_unit g hu (hc.trans (mul_comm _ _)) cn)
  rw [hq, natDegree_mul hx bn, natDegree_X_pow] at le
  omega

theorem covariance (h : Pair f m n p q) {r : K} (hr : r ≠ 0) :
    Pair (PowerSeries.rescale r f) m n (p.comp (Polynomial.C r * Polynomial.X))
      (q.comp (Polynomial.C r * Polynomial.X)) := by
  have deg (p : K[X]) : (p.comp (Polynomial.C r * Polynomial.X)).natDegree ≤ p.natDegree :=
    natDegree_le_iff_coeff_eq_zero.mpr fun i hi => by
      rw [comp_C_mul_X_coeff, coeff_eq_zero_of_natDegree_lt hi, zero_mul]
  have scale (p : K[X]) : (p.comp (Polynomial.C r * Polynomial.X) : K⟦X⟧) =
      PowerSeries.rescale r (p : K⟦X⟧) := by
    ext i
    rw [coeff_coe, comp_C_mul_X_coeff, coeff_rescale, coeff_coe, mul_comm]
  refine ⟨(deg p).trans h.left, (deg q).trans h.right, ?_, ?_⟩
  · intro hz
    apply h.ne
    ext i
    have he := congrArg (fun z : K[X] => z.coeff i) hz
    simp only [comp_C_mul_X_coeff, Polynomial.coeff_zero] at he
    exact (mul_eq_zero.mp he).resolve_right (pow_ne_zero i hr) |>.trans
      (Polynomial.coeff_zero i).symm
  · rw [scale, scale, ← map_mul, ← map_sub]
    apply PowerSeries.X_pow_dvd_iff.mpr
    intro i hi
    rw [coeff_rescale, PowerSeries.X_pow_dvd_iff.mp h.contact i hi, mul_zero]

end PadeTaylor.Approximants.Pade
