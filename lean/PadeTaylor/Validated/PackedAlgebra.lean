module

public import PadeTaylor.Validated.PackedBasic
public import Mathlib.Algebra.Order.BigOperators.Ring.Finset
public import Mathlib.Algebra.Polynomial.Eval.Degree

/-!
# Arithmetic on the two evaluations

The coefficient norm is submultiplicative even when the polynomial is evaluated
far outside the unit disc. The reflection always uses the same degree bound as
the integer computation. Raising this bound by `k` multiplies the reflected value
by `B^k`.
-/

public section

namespace PadeTaylor.Validated.Packed

open Polynomial Finset

lemma mass_range (P : ℤ[X]) {n : ℕ} (h : P.natDegree < n) :
    mass P = ∑ i ∈ range n, (P.coeff i).natAbs :=
  P.sum_over_range' (f := fun _ c ↦ c.natAbs) (fun _ ↦ rfl) n h

lemma mass_add (P Q : ℤ[X]) : mass (P + Q) ≤ mass P + mass Q := by
  let d := max P.natDegree Q.natDegree
  rw [mass_range _ (Nat.lt_succ.mpr (natDegree_add_le P Q)),
    mass_range P (Nat.lt_succ.mpr (show P.natDegree ≤ d from le_max_left _ _)),
    mass_range Q (Nat.lt_succ.mpr (show Q.natDegree ≤ d from le_max_right _ _)),
    ← sum_add_distrib]
  exact sum_le_sum fun i _ ↦ by rw [coeff_add]; exact Int.natAbs_add_le _ _

lemma mass_sum_le {ι : Type*} (s : Finset ι) (f : ι → ℤ[X]) :
    mass (∑ i ∈ s, f i) ≤ ∑ i ∈ s, mass (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [mass]
  | @insert x s hx ih =>
    rw [sum_insert hx, sum_insert hx]
    exact (mass_add _ _).trans (Nat.add_le_add_left ih _)

lemma mass_mul (P Q : ℤ[X]) : mass (P * Q) ≤ mass P * mass Q := by
  rw [mul_eq_sum_sum]
  refine (mass_sum_le _ _).trans ?_
  rw [mass.eq_def P, Polynomial.sum_def, Finset.sum_mul]
  refine sum_le_sum fun i _ ↦ ?_
  rw [Polynomial.sum_def]
  refine (mass_sum_le _ _).trans ?_
  rw [mass.eq_def Q, Polynomial.sum_def, Finset.mul_sum]
  refine sum_le_sum fun j _ ↦ ?_
  rw [mass, sum_monomial_index _ _ (by rfl), Int.natAbs_mul]

@[simp] lemma mass_neg (P : ℤ[X]) : mass (-P) = mass P := by
  simp [mass, Polynomial.sum_def]

@[simp] lemma mass_reflect (P : ℤ[X]) (n : ℕ) : mass (P.reflect n) = mass P := by
  rw [mass, Polynomial.sum_def, reflect_support, sum_image (revAt n).injective.injOn]
  simp [mass, Polynomial.sum_def]

lemma mass_coeff (P : ℤ[X]) (n : ℕ) : (P.coeff n).natAbs ≤ mass P := by
  by_cases hn : n ∈ P.support
  · exact single_le_sum (f := fun i ↦ (P.coeff i).natAbs) (fun _ _ ↦ Nat.zero_le _) hn
  · simp [notMem_support_iff.mp hn]

lemma reflect_pad {P : ℤ[X]} {m n : ℕ} (h : P.natDegree ≤ m) (hm : m ≤ n) :
    P.reflect n = P.reflect m * Polynomial.X ^ (n - m) := by
  simpa only [mul_one, Nat.add_sub_of_le hm, reflect_one] using
    reflect_mul P (1 : ℤ[X]) h (show (1 : ℤ[X]).natDegree ≤ n - m by simp)

namespace Pack

variable {B : ℕ}

theorem jet_degree (cs : List ℤ) :
    (ofList (B := B) cs).degree = cs.length ∧ (derivList (B := B) cs).degree = cs.length := by
  induction cs with
  | nil => exact ⟨rfl, rfl⟩
  | cons c cs ih =>
    change max 0 (1 + (ofList (B := B) cs).degree) = cs.length + 1 ∧
      max (ofList (B := B) cs).degree (1 + (derivList (B := B) cs).degree) = cs.length + 1
    rw [ih.1, ih.2]
    omega

@[simp] theorem ofList_degree (cs : List ℤ) : (ofList (B := B) cs).degree = cs.length :=
  (jet_degree cs).1

@[simp] theorem derivList_degree (cs : List ℤ) : (derivList (B := B) cs).degree = cs.length :=
  (jet_degree cs).2

theorem ofList_weight (cs : List ℤ) :
    (ofList (B := B) cs).weight = (cs.map Int.natAbs).sum := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    change c.natAbs + 1 * (ofList (B := B) cs).weight = _
    simp [ih]

end Pack

namespace Represents

variable {B : ℕ} {p q : Pack B} {P Q : ℤ[X]}

theorem C (a : ℤ) : Represents (B := B) (Pack.C a) (Polynomial.C a) := by
  constructor
  · simp [Pack.C]
  · change mass (Polynomial.C a) ≤ a.natAbs
    rw [mass.eq_def, Polynomial.sum_C_index]
    exact Int.natAbs_zero
  · simp [Pack.C]
  · change a = (reflect 0 (Polynomial.C a)).eval (B : ℤ)
    rw [reflect_C, pow_zero, mul_one, eval_C]

theorem X : Represents (B := B) Pack.X Polynomial.X := by
  constructor
  · simp [Pack.X]
  · simp [Pack.X, mass]
  · simp [Pack.X]
  · simp [Pack.X]

theorem add (h : Represents p P) (h' : Represents q Q) : Represents (p + q) (P + Q) := by
  refine ⟨natDegree_add_le_of_le h.degree h'.degree,
    (mass_add P Q).trans (add_le_add h.weight h'.weight), ?_, ?_⟩
  · change p.forward + q.forward = _
    rw [h.forward, h'.forward, eval_add]
  · let n := max p.degree q.degree
    change p.reverse * (B : ℤ) ^ (n - p.degree) + q.reverse * (B : ℤ) ^ (n - q.degree) =
      ((P + Q).reflect n).eval _
    rw [h.reverse, h'.reverse, reflect_add, reflect_pad h.degree (le_max_left _ _),
      reflect_pad h'.degree (le_max_right _ _)]
    simp only [eval_add, eval_mul, eval_pow, eval_X]
    rfl

theorem neg (h : Represents p P) : Represents (-p) (-P) := by
  refine ⟨(natDegree_neg P).le.trans h.degree, (mass_neg P).le.trans h.weight, ?_, ?_⟩
  · change -p.forward = _
    rw [h.forward, eval_neg]
  · change -p.reverse = ((-P).reflect p.degree).eval _
    rw [h.reverse, reflect_neg, eval_neg]

theorem sub (h : Represents p P) (h' : Represents q Q) : Represents (p - q) (P - Q) := by
  rw [sub_eq_add_neg P Q]
  exact h.add h'.neg

theorem mul (h : Represents p P) (h' : Represents q Q) : Represents (p * q) (P * Q) := by
  refine ⟨natDegree_mul_le_of_le h.degree h'.degree,
    (mass_mul P Q).trans (Nat.mul_le_mul h.weight h'.weight), ?_, ?_⟩
  · change p.forward * q.forward = _
    rw [h.forward, h'.forward, eval_mul]
  · change p.reverse * q.reverse = ((P * Q).reflect (p.degree + q.degree)).eval _
    rw [h.reverse, h'.reverse, reflect_mul P Q h.degree h'.degree, eval_mul]

theorem pow (h : Represents p P) (n : ℕ) : Represents (p ^ n) (P ^ n) := by
  induction n with
  | zero =>
    have e : p ^ 0 = Pack.C 1 := by
      change Pack.mk (B := B) (p.degree * 0) (p.weight ^ 0) (p.forward ^ 0)
        (p.reverse ^ 0) = Pack.C 1
      simp [Pack.C]
    rw [e, pow_zero]
    simpa using C (B := B) 1
  | succ n ih =>
    have e : p ^ (n+1) = p ^ n * p := by
      change Pack.mk (B := B) (p.degree * (n + 1)) (p.weight ^ (n + 1))
        (p.forward ^ (n + 1)) (p.reverse ^ (n + 1)) =
          Pack.mk (p.degree * n + p.degree) (p.weight ^ n * p.weight)
            (p.forward ^ n * p.forward) (p.reverse ^ n * p.reverse)
      simp only [Nat.mul_succ, pow_succ]
    rw [e, pow_succ]
    exact ih.mul h

theorem jet (a : List ℤ) :
    Represents (B := B) (Pack.jet a).1 (poly a) ∧
    Represents (B := B) (Pack.jet a).2 (derivative (poly a)) := by
  induction a with
  | nil => simp [Pack.jet, poly, show Represents (B := B) (Pack.C 0) 0 by simpa using C (B := B) 0]
  | cons c cs ih =>
    refine ⟨(C c).add (X.mul ih.1), ?_⟩
    rw [poly, derivative_add, derivative_C, zero_add, derivative_mul, derivative_X, one_mul]
    exact ih.1.add (X.mul ih.2)

theorem ofList (a : List ℤ) : Represents (B := B) (Pack.ofList a) (poly a) := (jet a).1

theorem derivList (a : List ℤ) :
    Represents (B := B) (Pack.derivList a) (derivative (poly a)) := (jet a).2

end Represents
end PadeTaylor.Validated.Packed
